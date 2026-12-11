"""Protein clustering with MMseqs2 (operation O-CLUSTER).

NR90 clusters all distinct proteins of one gene-calling version; NR50 clusters
the NR90 representatives, and `mergeclusters` maps every protein to its NR50
representative. Each member is then re-aligned to its representative at each
level (`mmseqs align`, thresholds off) so `cluster_member_aln` has one row per
protein per level, representatives included as self rows.

Writes under `<root>/`:

    l2/cluster_member/release=<R>/part-<k>.parquet
    l2/cluster_member_aln/release=<R>/part-<k>.parquet
    l2/member_cluster/release=<R>/part-<k>.parquet
    ledger/release=<R>/step=cluster/part-0.parquet

Two ways to cluster a release, with byte-identical files (card B-41): `run`, the two `cluster`
workflow calls each one process; or in parts (`plan`, `step`, `finish`, `run_split`; section
"clustering in parts" below), each module call its own process and every per-query one in parts,
which also writes its steps' records, `l2/cluster_plan/release=<R>/<step>.json`.

The tables go through `biobox.io.write_parts`, cut at `max_file_bytes` of estimated size (card
B-19). `member_cluster` (card B-27) is `cluster_member` sorted by (level, member_uid), for readers
that look a protein's clusters up by member (`cluster_member` is sorted by cluster, so such a lookup
cannot prune it): a member reads one row group per level, and a lookup at one level reads only that
level's rows; `write_member_cluster` makes it from the `cluster_member` files just written, with
one DuckDB sort that spills.

The proteins are those of the release's stages only (card B-25), so a stage written later or
while the release is built never enters its clusters.

Inputs are written to FASTA sorted by protein_uid and MMseqs2 runs with
`--shuffle 0` and explicit `--threads`, so output does not depend on input order
or on the host's core count.

Bounded memory (card B-24; AGENTS §4.1). No list or dict of proteins, members or alignments is
held; the Python side holds a batch of rows and one cluster's members at a time.

- Each stage's `protein_seq` files are one run sorted by protein_uid; the runs are merged into the
  FASTA `SCRATCH_ROWS` proteins at a time, so the sequences are never sorted or held.
- MMseqs2's two TSV outputs per level are converted to flat Parquet a block at a time; an alignment
  row carries its line number.
- Every other step is a plain DuckDB sort of those flat files (`DUCK_MEMORY_LIMIT`, one thread,
  spilling into the private working directory; no join, window or hash aggregate, whose state does
  not spill as a sort does) followed by a merge in Python: the members sorted by uid against the
  proteins (every protein is a member exactly once), and against the alignment lines sorted by
  (member, line), which keeps each member's first line whose query is its representative; the
  members sorted by (representative, member), whose cluster uid is hashed one cluster at a time.
  The rows found go to flat Parquet, and one more sort per table gives the writer its sort order.

The MMseqs2 command lines, parameters and thread counts are those of the builder before card B-24,
so cluster membership is unchanged. Before the card the Python side held every row in lists: 9.57 GB
at 2.05 M proteins (measured, planning/measurements/2026-11-10_cluster_memory.md).

Reuse of an earlier release's clustering (card B-49, DEC-45 (2); `reuse`, `reuse_source`, section at the end). A release
R2 takes the clustering of an earlier release R1 of the same root, without any MMseqs2 call, when R1's clustering is
finished and R1's plan record equals the plan record R2's own clustering would write but for the release's name:

- "Finished", from files alone: R1 has a plan record (`cluster.plan`), a record for every step of its `sequence`, which
  ends at the last call (what `finish` requires), and the run record of its step `cluster` (`runs/stage=<R1>/cluster.json`,
  exit 0), whose outputs list R1's `cluster_member`, `cluster_member_aln`, `member_cluster` files and its clustering
  ledger, each in the root at its recorded size. That list is the explicit list of the files copied (AGENTS §3.9). A
  release clustered in one process (`run`) writes no plan record, so it is never a source: its inputs were not recorded.
- "The same proteins", in what the plan records: every field of the plan record must be equal but `release`. Its inputs
  (`_INPUT_KEYS`, `plan_inputs`, read without opening a file): `format`, `stages` (in order), `gene_call_version`,
  `mmseqs2` (the version), `cut` (the cut policy, and so every cut record), and `files`, the stages' `protein_seq`
  files by path and size. Its outputs, by content: `proteins` (their number), `release_cpu_min`, and the digests of
  `db`, `db_h` and `prot.parquet`. R2's `prot.parquet` (the distinct protein uids in uid order, a uid being the BLAKE3
  of its sequence, `ids.protein_uid`) is made for R2 from its files' uid column alone, the bytes the plan step writes
  (`_write_fasta` without the FASTA), so a changed or added protein compares different; `db` and `db_h` (createdb of
  those sequences in that order) are then the same database at the same MMseqs2 version, and are taken from R1's
  record rather than built (the plan step's FASTA and createdb would need about 30 GB of scratch at `rM.2`'s 45.8 M
  proteins, *estimate*). Equal paths and sizes with other uids mean a stage file was rewritten (AGENTS §3.10): refused.
  Fields that may differ: `release`, and in every other record `plan_sha256` (the sha256 of the plan record, which
  covers the release's name). `inputs_sha256` is the sha256 of a plan record without `release`: equal for both.
  Measured 2026-11-15 on the pod (`scripts/stress/build_stage_pod/b49_compare_plans.py`): `rM.2` and `rM.1` differ
  beyond the name in the plan's `cut` (`rM.2`'s holds `one_process_cpu_min_max`) and in the `cpu_min` estimates of
  their 16 cut records (made by another cost model), so `rM.1` is not a source for a release planned today; `rM.2` is.
- Also checked on R1's records, since they become R2's: R1's clustering ledger names the tools a clustering would name
  now (`provenance.tool_versions("mmseqs2", "pyarrow")`: pyarrow wrote the tables' bytes); every call record's `argv`
  is this code's (`calls()`, `_part_argv`, `index_argv`: the MMseqs2 parameters); every cut record's `cpu_min` is this
  code's estimate of its call (`call_cpu_min`). What `finish` writes from the same databases is this code's as long as
  `PLAN_FORMAT` is: a change to it must raise `PLAN_FORMAT`.
- Several qualifying sources: the first by release name (code point order), named in the record and the ledger.
- What R2 gets, under `out`: copies of R1's table files at the same names under `release=<R2>` (the tables' bytes
  name no release: `rM.1`'s and `rM.2`'s were byte-identical, measured 2026-11-14), each streamed in blocks
  (`_COPY_BLOCK`) to a temporary name beside its destination, its sha256 and size checked against R1's run record,
  then all renamed into place (a mismatch removes every copy: nothing is written); never a link, and R1's files are
  only read. R2's plan records: R1's, each with `release` and `plan_sha256` made R2's (equal to a clustering's on the
  fixture, test). R2's `release_def` as `finish` writes it. R2's clustering ledger: R1's rows of the clustering
  (reason `ok`: the counts per level and the tools), the rows of its clustering mode as a clustering writes them
  (`method_rows`: none for `cascade`), and one more row per level with the same counts and the reason
  `reused:<R1>:<inputs_sha256>` (its n_rejected 0, so L-01 and L-03 hold; tool versions as the provenance check wants).
  The record `cluster.reuse` (`REUSE_RECORD`): the source, both plans' `plan_sha256` and `inputs_sha256`, the records
  rewritten, every file copied with its sha256, the candidates. Under `run-step` (build-stage) the run record of the step
  `cluster` names R1 in its argv (`release cluster reuse --from R1`) and lists the reuse record among its outputs.
  `release verify` checks the copies as R2's files like any other; the provenance check reads the ledger's tools.
- Not reused: a release with any cluster plan record or cluster table of its own (a clustering stopped half way is
  finished as before); a release over other stages, a superset of R1's included (partial reuse would need the
  clusters of R1's proteins to be those R2's clustering gives them, which DEC-24 does not promise: MMseqs2's greedy
  clustering of a superset can move members; it is a later question, with a measurement of how many move).
"""

from __future__ import annotations

import bisect
import contextlib
import hashlib
import heapq
import itertools
import json
import math
import mmap
import os
import re
import shlex
import shutil
import subprocess
import tempfile
import time
from collections.abc import Callable, Iterable, Iterator, Sequence
from dataclasses import dataclass
from pathlib import Path

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as pacsv
import pyarrow.parquet as pq
from blake3 import blake3

from biobox import catalog, ids, io, layout, ledger, provenance
from biobox.registry.schemas import ARTIFACTS, table

# Estimated zstd bytes per row; they only cut parts. Measured on the golden set 36.5 (`cluster_member`)
# and 26.2 (`cluster_member_aln`) bytes per protein and level, 31.0 and 31.0 on the S1 pilot
# (planning/measurements/2026-11-09_design_stress_test.md §3, §6a).
EST_MEMBER_ROW = 37
EST_ALN_ROW = 31
# member_cluster: 40.5 bytes per row, measured on wilkcomp02, 2026-11-10, rL.3's 21,241,368 rows
# (planning/measurements/2026-11-10_label_and_membership_lookups.md)
EST_MEMBER_CLUSTER_ROW = 40

# UniRef-style: member covered >= 80% by the alignment to its representative (cov-mode 1,
# coverage of the target = member), greedy by length (cluster-mode 2, CD-HIT-like).
LEVELS = {
    "nr90": {"min_seq_id": 0.9, "coverage": 0.8},
    "nr50": {"min_seq_id": 0.5, "coverage": 0.8},
}
COMMON = ["--cov-mode", "1", "--cluster-mode", "2"]
CLUSTERING_MODES = ("cascade", "hybrid-a", "hybrid-b1", "linclust")
DEFAULT_CLUSTERING_MODE = "cascade"


def _check_mode(mode: str) -> str:
    if mode not in CLUSTERING_MODES:
        raise ValueError(f"clustering mode {mode!r}: must be one of {', '.join(CLUSTERING_MODES)}")
    return mode


def plan_method(plan_: dict) -> str:
    """Clustering mode of a plan record (`PLAN_FORMAT == 1` defaults to `'cascade'`, card B-71)."""
    return _check_mode(plan_.get("method", DEFAULT_CLUSTERING_MODE))

DUCK_MEMORY_LIMIT = "2GB"  # the sorting connection's cap, as genecall's and postings'; larger sorts spill
SCRATCH_ROWS = 16_384  # rows per batch read, written or handed on by the Python side
_CSV_BLOCK = 1 << 22  # bytes per block when converting an MMseqs2 TSV
_ALN_COLUMNS = {"query": pa.string(), "target": pa.string(), "qstart": pa.int64(), "qend": pa.int64(),
                "tstart": pa.int64(), "tend": pa.int64(), "fident": pa.float64(), "alnlen": pa.int64(),
                "cigar": pa.string()}
_ALN_FORMAT = ",".join(_ALN_COLUMNS)


def params_hash(level: str) -> str:
    p = {"level": level, **LEVELS[level], "common": COMMON, "tool": "mmseqs2"}
    return hashlib.sha256(json.dumps(p, sort_keys=True).encode()).hexdigest()[:16]


def cluster_uid(member_uids: list[bytes], phash: str) -> bytes:
    return blake3(b"".join(sorted(member_uids)) + phash.encode()).digest(length=16)


class MMseqs:
    def __init__(self, workdir: Path, threads: int, exe: str = "mmseqs"):
        if shutil.which(exe) is None:
            raise FileNotFoundError(f"{exe} not on PATH")
        self.exe, self.threads, self.workdir = exe, threads, Path(workdir)
        self.log = open(self.workdir / "mmseqs.log", "a")

    def __call__(self, *args: str, threaded: bool = True) -> None:
        cmd = [self.exe, *args, "-v", "1"]
        if threaded:
            cmd += ["--threads", str(self.threads)]
        self.log.write(" ".join(cmd) + "\n")
        self.log.flush()
        subprocess.run(cmd, check=True, stdout=self.log, stderr=subprocess.STDOUT, cwd=self.workdir)


def _protein_files(root: Path, gene_call_version: str, stages: list[str]) -> list[list[Path]]:
    """The `protein_seq` files of each of `stages`, in bucket and part order (card B-25: no other stage
    is read; a listed stage without `protein_seq` files raises FileNotFoundError)."""
    out = []
    for s in stages:
        found = catalog.stage_part_files(
            Path(root),
            f"l0seq/protein_seq/gene_call_version={gene_call_version}/stage={s}",
            "protein_prefix=*/part-*.parquet",
        )
        if not found:
            raise FileNotFoundError(f"stage {s}: no protein_seq files for gene_call_version={gene_call_version}")
        out.append(found)
    return out


def _stage_proteins(files: list[Path], seq: bool = True) -> Iterator[tuple[bytes, str | None]]:
    """(protein_uid, seq) of one stage's `protein_seq` files, in protein_uid order, `SCRATCH_ROWS` at a
    time. The files are sorted by protein_uid and bucketed by its prefix (`protein_seq`'s sort key), so in
    bucket and part order they are one sorted run; a uid that does not follow the one before is a
    RuntimeError, so no unsorted input is ever written as if it were sorted. Without `seq` the sequences
    are not read (each is None): the uids alone (card B-49)."""
    last = None
    for f in files:
        for b in pq.ParquetFile(f).iter_batches(batch_size=SCRATCH_ROWS,
                                                columns=["protein_uid", "seq"] if seq else ["protein_uid"]):
            uids = b.column(0).to_pylist()
            if uids and last is not None and uids[0] <= last or any(x >= y for x, y in zip(uids, uids[1:])):
                raise RuntimeError(f"{f}: protein_seq rows are not in strictly increasing protein_uid order")
            if uids:
                last = uids[-1]
            yield from (zip(uids, b.column(1).to_pylist()) if seq else ((u, None) for u in uids))


def _sql_path(p: Path) -> str:
    return "'" + str(p).replace("'", "''") + "'"


class _Flat:
    """Rows appended one at a time and written to a flat Parquet file `SCRATCH_ROWS` at a time."""

    def __init__(self, path: Path, schema: pa.Schema):
        self.schema = schema
        self.cols: list[list] = [[] for _ in schema]
        self.w = pq.ParquetWriter(path, schema, compression="zstd", compression_level=1)

    def add(self, *row) -> None:
        for c, v in zip(self.cols, row):
            c.append(v)
        if len(self.cols[0]) >= SCRATCH_ROWS:
            self.flush()

    def flush(self) -> None:
        if self.cols[0]:
            self.w.write_table(pa.table([pa.array(c, f.type) for c, f in zip(self.cols, self.schema)],
                                        schema=self.schema))
            for c in self.cols:
                c.clear()

    def close(self) -> None:
        self.flush()
        self.w.close()


def _schema(**cols: pa.DataType) -> pa.Schema:
    return pa.schema([pa.field(n, t, nullable=False) for n, t in cols.items()])


def _write_fasta(stage_files: list[list[Path]], faa: Path | None, uids: Path) -> int:
    """The distinct proteins of the stages' files as FASTA records `>{uid hex}` sorted by protein_uid:
    each stage's files are one sorted run (`_stage_proteins`) and the runs are merged, so no sort holds
    the sequences. A protein in two stages is written once (its uid is the hash of its sequence). The
    uids, as hex in the same order, go to the flat file `uids`. Returns their number. With `faa` None no
    FASTA is written and no sequence read: the flat file of uids alone, the same bytes (card B-49)."""
    n, last = 0, None
    lines: list[str] = []
    out = _Flat(uids, _schema(uid=pa.string()))
    fh = None if faa is None else open(faa, "w")
    try:
        for u, s in heapq.merge(*(_stage_proteins(f, seq=fh is not None) for f in stage_files), key=lambda r: r[0]):
            if u == last:
                continue
            last, h = u, u.hex()
            out.add(h)
            n += 1
            if fh is not None:
                lines.append(f">{h}\n{s}\n")
                if len(lines) == SCRATCH_ROWS:
                    fh.write("".join(lines))
                    lines.clear()
        if fh is not None:
            fh.write("".join(lines))
    finally:
        out.close()
        if fh is not None:
            fh.close()
    return n


def _tsv_to_parquet(src: Path, dst: Path, columns: dict[str, pa.DataType], line_numbers: bool = False) -> None:
    """An MMseqs2 TSV (no header, no quoting) as flat Parquet, read a block at a time in file order; with
    `line_numbers`, a column `ln` holds each row's 0-based line number among the non-empty lines. An empty TSV (a
    bucket without entries, card B-78b) gives a file without rows."""
    names = list(columns)
    if Path(src).stat().st_size == 0:
        schema = _schema(**columns, **({"ln": pa.int64()} if line_numbers else {}))
        pq.ParquetWriter(dst, schema, compression="zstd", compression_level=1).close()
        return
    reader = pacsv.open_csv(src, read_options=pacsv.ReadOptions(column_names=names, use_threads=False,
                                                                  block_size=_CSV_BLOCK),
                            parse_options=pacsv.ParseOptions(delimiter="\t", quote_char=False, escape_char=False),
                            convert_options=pacsv.ConvertOptions(column_types=columns, null_values=[],
                                                                 strings_can_be_null=False))
    schema = _schema(**columns, **({"ln": pa.int64()} if line_numbers else {}))
    n = 0
    with pq.ParquetWriter(dst, schema, compression="zstd", compression_level=1) as w:
        for b in reader:
            cols = [b.column(c) for c in names]
            if line_numbers:
                cols.append(pa.array(np.arange(n, n + b.num_rows, dtype=np.int64)))
            n += b.num_rows
            w.write_batch(pa.RecordBatch.from_arrays(cols, schema=schema))


def _sorted(con, sql: str, path: Path) -> Path:
    """The result of `sql` (which ends in its ORDER BY) as a flat Parquet file in that order, in row groups of at
    most `SCRATCH_ROWS` rows: one sort at a time, so a sort never shares the memory limit with another one being read.
    The rows are fetched through DuckDB's Arrow reader and written by pyarrow, never by `COPY ... TO`: DuckDB 2.0.0's
    `COPY` did not keep the ORDER BY of a 187 M-row sort, nor of a 20 M-row one in a test (card B-98,
    planning/measurements/2026-12-11_b98_duckdb_copy_order.md)."""
    reader = con.sql(sql).to_arrow_reader(SCRATCH_ROWS)
    try:
        with pq.ParquetWriter(path, reader.schema, compression="zstd", compression_level=1) as w:
            for b in reader:
                if b.num_rows:
                    w.write_batch(b, row_group_size=SCRATCH_ROWS)
    finally:
        reader.close()
    return path


def _flat_rows(path: Path, key: int = 0) -> Iterator[tuple]:
    """The rows of a flat Parquet file, `SCRATCH_ROWS` at a time; with `key`, a row whose first `key`
    values sort before the row above's is a RuntimeError (a merge must never see unsorted input)."""
    last = None
    for b in pq.ParquetFile(path).iter_batches(batch_size=SCRATCH_ROWS):
        for row in zip(*(b.column(i).to_pylist() for i in range(b.num_columns))):
            if key:
                k = row[:key]
                if last is not None and k < last:
                    raise RuntimeError(f"{path.name}: rows are not sorted on their first {key} columns")
                last = k
            yield row


def _pick_alignments(con, w: Path, level: str, prot: Path | None = None) -> int:
    """Check that every protein is a member of exactly one cluster at `level`, and write to
    `pick_<level>.parquet` each member's first alignment line whose query is the member's representative
    (as the builder before card B-24 kept it: lines in file order, a line of another query passed over).
    Returns the number of members with an alignment. Three sorted streams are merged: the proteins
    (`prot`, default `w/prot.parquet`, uid order), the members (by uid) and the alignment lines (by target,
    then line)."""
    prot = w / "prot.parquet" if prot is None else prot
    clu, aln = _sql_path(w / f"clu_{level}.parquet"), _sql_path(w / f"aln_{level}.parquet")
    members = _flat_rows(_sorted(con, f"SELECT member, rep FROM read_parquet({clu}) ORDER BY member",
                                 w / f"by_member_{level}.parquet"), key=1)
    lines = _flat_rows(_sorted(con, "SELECT target, ln, query, qstart, qend, tstart, tend, fident, alnlen, cigar "
                                    f"FROM read_parquet({aln}) ORDER BY target, ln", w / f"by_target_{level}.parquet"),
                       key=2)
    out = _Flat(w / f"pick_{level}.parquet", _schema(**{c: t for c, t in _ALN_COLUMNS.items()}))
    picked = 0
    try:
        head = next(lines, None)
        uids = (u for (u,) in _flat_rows(prot, key=1))
        for mr, u in itertools.zip_longest(members, uids, fillvalue=None):
            m, r = (None, None) if mr is None else mr
            if m != u:
                lost = m is None or (u is not None and u < m)
                raise RuntimeError(f"{level}: clustering does not cover every protein once: "
                                   + (f"protein {u} is in no cluster" if lost else
                                      f"member {m} is listed twice or is not a protein"))
            while head is not None and head[0] < m:  # a line whose target is no member: passed over
                head = next(lines, None)
            got = False
            while head is not None and head[0] == m:
                if not got and head[2] == r:
                    out.add(head[2], head[0], *head[3:])
                    got = True
                    picked += 1
                head = next(lines, None)
    finally:
        members.close()
        lines.close()
        out.close()
    return picked


def _cluster_members(con, w: Path, level: str, phash: str) -> int:
    """Write `mem_<level>.parquet`, every member with its representative and cluster uid; returns the
    number of clusters. The members arrive sorted by (rep, member), so each cluster's sorted members are
    hashed when its last one has passed (the digest of `cluster_uid`)."""
    rows = _flat_rows(_sorted(con, f"SELECT rep, member FROM read_parquet({_sql_path(w / f'clu_{level}.parquet')}) "
                                   "ORDER BY rep, member", w / f"by_rep_{level}.parquet"), key=2)
    out = _Flat(w / f"mem_{level}.parquet", _schema(member=pa.string(), rep=pa.string(), cluster_uid=pa.binary(16)))
    tail = phash.encode()
    n, cur, ms = 0, None, []

    def close() -> None:
        h = blake3()
        for m in ms:
            h.update(bytes.fromhex(m))
        h.update(tail)
        cu = h.digest(length=16)
        for m in ms:
            out.add(m, cur, cu)

    try:
        for r, m in rows:
            if r != cur:
                if ms:
                    close()
                    n += 1
                cur, ms = r, []
            ms.append(m)
        if ms:
            close()
            n += 1
    finally:
        rows.close()
        out.close()
    return n


def write_member_cluster(member_files: list[Path], dest: Path, *, tmp: Path | None = None,
                         max_file_bytes: int = layout.MAX_FILE_BYTES, memory_limit: str | None = None) -> dict:
    """Write `member_cluster` (card B-27) under `dest` (`l2/member_cluster/release=<R>`): the rows of the
    release's `cluster_member` files `member_files` (member_uid, level, cluster_uid, rep_uid), sorted by
    (level, member_uid) with one DuckDB sort on one thread, capped at `memory_limit` (default
    `DUCK_MEMORY_LIMIT`) and spilling into a private directory under `tmp` (system temp by default), streamed
    to the writer a batch at a time. Refuses (FileExistsError) when `dest` already holds parts, as every
    writer does. Returns rows and parts."""
    spec = table("member_cluster")
    if not member_files:
        raise FileNotFoundError(f"{dest}: no cluster_member files to sort into member_cluster")
    have = io.part_files(dest)
    if have:
        raise FileExistsError(f"{have[0]}: member_cluster is written once; refusing to overwrite")
    listing = "[" + ", ".join(_sql_path(Path(f)) for f in member_files) + "]"
    with tempfile.TemporaryDirectory(dir=tmp) as d:
        con = duckdb.connect(config={"threads": 1, "temp_directory": str(Path(d) / "duckdb"),
                                     "memory_limit": io.duck_memory_limit(
                                         DUCK_MEMORY_LIMIT if memory_limit is None else memory_limit)})
        try:
            sql = (f"SELECT {', '.join(spec.schema.names)} FROM read_parquet({listing}, hive_partitioning = false) "
                   "ORDER BY level, member_uid")
            paths = io.write_parts(io.duck_batches(con, sql, spec), spec, dest, EST_MEMBER_CLUSTER_ROW, max_file_bytes)
        finally:
            con.close()
    return {"rows": sum(pq.read_metadata(p).num_rows for p in paths), "parts": len(paths)}


def run(root: Path, release: str, gene_call_version: str, stages: list[str], threads: int = 1,
        tmp: Path | None = None, max_file_bytes: int = layout.MAX_FILE_BYTES, out: Path | None = None,
        memory_limit: str | None = None, mode: str = DEFAULT_CLUSTERING_MODE) -> dict:
    """Cluster the distinct proteins of `stages`, the release's stages (card B-25), and write the
    release's cluster tables; the release's `release_def` is written, or checked to list the same
    stages (`catalog.define_release`).

    The proteins are read from `root`; the cluster tables, the release's clustering ledger and (when
    the root has none) its `release_def` are written under `out` (default `root`; card C-08). Refuses,
    before any work, when those tables or that ledger already hold a file in `root` or `out`; with
    `out` given, `tmp` may lie under neither. `memory_limit` is DuckDB's cap (default
    `DUCK_MEMORY_LIMIT`, read when called). `mode` selects the clustering workflow (`CLUSTERING_MODES`,
    card B-71; default `'cascade'`)."""
    _check_mode(mode)
    root = Path(root)
    if out is not None:
        ledger.check_scratch(tmp, root, out)
    out = root if out is None else Path(out)
    stages = catalog.check_stages(stages)
    catalog.verify_release_def(root, release, stages)  # a disagreeing definition is named before a refusal
    ledger.refuse_written(root, out, [f"l2/cluster_member/release={release}", f"l2/cluster_member_aln/release={release}",
                                      f"l2/member_cluster/release={release}",
                                      ledger.release_path("", release, "cluster").parent.as_posix()],
                          f"clustering of release {release}")
    files = _protein_files(root, gene_call_version, stages)
    limit = DUCK_MEMORY_LIMIT if memory_limit is None else memory_limit
    with tempfile.TemporaryDirectory(dir=tmp) as d:
        w = Path(d)
        n_prot = _write_fasta(files, w / "in.faa", w / "prot.parquet")
        if not n_prot:
            raise FileNotFoundError(f"release {release}: no proteins in stages {stages}")
        catalog.define_release(root, release, stages, out=out)
        mm = MMseqs(w, threads)
        mm("createdb", "in.faa", "db", "--dbtype", "1", "--shuffle", "0", "--write-lookup", "1", threaded=False)
        if mode == "cascade":
            mm("cluster", "db", "clu90", "tmp90", "--min-seq-id", str(LEVELS["nr90"]["min_seq_id"]),
               "-c", str(LEVELS["nr90"]["coverage"]), *COMMON)
            mm("createsubdb", "clu90", "db", "rep90", threaded=False)
            mm("cluster", "rep90", "clu50r", "tmp50", "--min-seq-id", str(LEVELS["nr50"]["min_seq_id"]),
               "-c", str(LEVELS["nr50"]["coverage"]), *COMMON)
        else:
            _run_workflow_calls(mm, w, "nr90", mode)
            mm("createsubdb", "clu90", "db", "rep90", threaded=False)
            _run_workflow_calls(mm, w, "nr50", mode)
        mm("mergeclusters", "db", "clu50", "clu90", "clu50r")
        return _write_tables(mm, w, w, out, release, n_prot, limit, max_file_bytes, member_align=True, mode=mode)


def _run_workflow_calls(mm: MMseqs, w: Path, level: str, mode: str) -> None:
    """Run `workflow(level, mode)` unsplit in one process (used by `run` for non-cascade modes, card B-71)."""
    for argv in workflow(level, mode):
        c = Call(argv[0], argv)
        (w / c.output).parent.mkdir(parents=True, exist_ok=True)
        mm(*argv, threaded=c.module not in UNTHREADED)
        if c.order_file:
            with open(w / f"{c.output}.index") as src, open(w / c.order_file, "w") as dst:
                for line in src:
                    dst.write(line.split(None, 1)[0] + "\n" if line.strip() else "\n")


_LEVEL_CLU = {"nr90": "clu90", "nr50": "clu50"}


def _write_sorted_parquet(con, sql: str, spec, path: Path) -> None:
    """Stream `sql` through `io.duck_batches` into a flat Parquet file with `spec.schema`."""
    with pq.ParquetWriter(path, spec.schema, compression="zstd", compression_level=1) as w:
        for b in io.duck_batches(con, sql, spec):
            w.write_batch(b)


def _cm_sql(src: str, level: str, where: str = "") -> str:
    """`cluster_member`'s rows of the member rows `src` (`read_parquet`'s argument), in its sort order."""
    return (f"SELECT unhex(member) AS member_uid, '{level}' AS level, cluster_uid, unhex(rep) AS rep_uid, "
            f"'{params_hash(level)}' AS cluster_params_hash FROM read_parquet({src}){where} "
            "ORDER BY cluster_uid, member_uid")


def _mc_sql(src: str, level: str, where: str = "") -> str:
    """`member_cluster`'s rows of the member rows `src`, in its sort order."""
    return (f"SELECT unhex(member) AS member_uid, '{level}' AS level, cluster_uid, unhex(rep) AS rep_uid "
            f"FROM read_parquet({src}){where} ORDER BY member_uid")


# convertalis: query = representative, target = member; coordinates 1-based inclusive. When Smith-Waterman finds no
# positive-scoring local alignment, MMseqs2 emits 0M with raw -1 starts (convertalis qstart=0, qend=1, tstart=0,
# tend=0, alnlen=0, cigar='0M' and uninitialized fident); normalize to canonical empty 0-based half-open values (B-70).
_EMPTY_ALN = "alnlen <= 0 OR cigar = '0M' OR qstart <= 0 OR tstart <= 0"


def _aln_sql(src: str, level: str) -> str:
    """`cluster_member_aln`'s rows of the picked alignments `src`, in its sort order."""
    e = _EMPTY_ALN
    return (f"SELECT unhex(target) AS member_uid, '{level}' AS level, unhex(query) AS rep_uid, "
            f"CASE WHEN {e} THEN 0 ELSE tstart - 1 END AS qstart, "
            f"CASE WHEN {e} THEN 0 ELSE tend END AS qend, "
            f"CASE WHEN {e} THEN 0 ELSE qstart - 1 END AS tstart, "
            f"CASE WHEN {e} THEN 0 ELSE qend END AS tend, "
            f"CASE WHEN {e} THEN CAST(0.0 AS DOUBLE) ELSE fident END AS pident, "
            f"CASE WHEN {e} THEN 0 ELSE alnlen END AS alnlen, "
            f"encode(CASE WHEN {e} THEN '' ELSE cigar END) AS cigar "
            f"FROM read_parquet({src}) ORDER BY rep_uid, member_uid")


def _prepare_level(mm: MMseqs, w: Path, f: Path, level: str, limit: str, member_align: bool) -> tuple[int, int]:
    """Prepare one clustering level (`nr90` or `nr50`) under `f / level`: run `createtsv`, optional
    member `align`, `convertalis`, `_pick_alignments`, `_cluster_members`, and pre-sort all three
    output tables (`cluster_member`, `cluster_member_aln`, `member_cluster`) into `f / level / *.parquet`.
    All temporary TSVs, intermediate Parquets, and DuckDB spill files live under `f / tmp_<level>`
    and are removed before returning (card B-72, DEC-77). Returns `(n_clusters, n_aligned)`."""
    clu = _LEVEL_CLU[level]
    level_dir = f / level
    stage_dir = f / f"tmp_{level}"
    shutil.rmtree(stage_dir, ignore_errors=True)
    shutil.rmtree(level_dir, ignore_errors=True)
    stage_dir.mkdir(parents=True, exist_ok=True)
    level_dir.mkdir(parents=True, exist_ok=True)
    rel_stage = stage_dir.relative_to(w).as_posix() + "/"
    try:
        mm("createtsv", "db", "db", clu, f"{rel_stage}{clu}.tsv")
        _tsv_to_parquet(stage_dir / f"{clu}.tsv", stage_dir / f"clu_{level}.parquet",
                        {"rep": pa.string(), "member": pa.string()})
        (stage_dir / f"{clu}.tsv").unlink(missing_ok=True)
        if member_align:
            mm("align", "db", "db", clu, f"aln_{level}", "-a", "-e", "inf", "--min-seq-id", "0", "-c", "0",
               "--alignment-mode", "3")
        mm("convertalis", "db", "db", f"aln_{level}", f"{rel_stage}aln_{level}.tsv", "--format-output", _ALN_FORMAT)
        _tsv_to_parquet(stage_dir / f"aln_{level}.tsv", stage_dir / f"aln_{level}.parquet",
                        _ALN_COLUMNS, line_numbers=True)
        (stage_dir / f"aln_{level}.tsv").unlink(missing_ok=True)

        con = duckdb.connect(config={"threads": 1, "memory_limit": io.duck_memory_limit(limit),
                                     "temp_directory": str(stage_dir / "duckdb"),
                                     "preserve_insertion_order": True})
        try:
            aligned = _pick_alignments(con, stage_dir, level, prot=w / "prot.parquet")
            for p in (f"aln_{level}.parquet", f"by_member_{level}.parquet", f"by_target_{level}.parquet"):
                (stage_dir / p).unlink(missing_ok=True)
            clusters = _cluster_members(con, stage_dir, level, params_hash(level))
            for p in (f"clu_{level}.parquet", f"by_rep_{level}.parquet"):
                (stage_dir / p).unlink(missing_ok=True)

            mem_src = _sql_path(stage_dir / f"mem_{level}.parquet")
            pick_src = _sql_path(stage_dir / f"pick_{level}.parquet")

            _write_sorted_parquet(con, _cm_sql(mem_src, level), table("cluster_member"),
                                  level_dir / "cluster_member.parquet")
            _write_sorted_parquet(con, _mc_sql(mem_src, level), table("member_cluster"),
                                  level_dir / "member_cluster.parquet")
            (stage_dir / f"mem_{level}.parquet").unlink(missing_ok=True)
            _write_sorted_parquet(con, _aln_sql(pick_src, level), table("cluster_member_aln"),
                                  level_dir / "cluster_member_aln.parquet")
            (stage_dir / f"pick_{level}.parquet").unlink(missing_ok=True)
        finally:
            con.close()
        return clusters, aligned
    finally:
        shutil.rmtree(stage_dir, ignore_errors=True)


METHOD_REASON = "method"  # the clustering ledger's reason of the rows that name a mode other than the default (R-02)


def method_rows(ok_rows: Iterable[dict], mode: str) -> list[dict]:
    """The clustering ledger's rows that record the clustering mode (DEC-77 (2), card R-02): for a mode other than
    `DEFAULT_CLUSTERING_MODE`, one more row per level, a copy of its row of the clustering (`ok_rows`, reason `ok`)
    with the reason `method:<mode>` (its n_rejected 0, so L-01 and L-03 hold, as the rows of a reuse). None for
    `'cascade'`, so the ledger of a cascade clustering is the ledger of before card B-71, byte for byte, and a
    ledger without such rows was made by `'cascade'` (`ledger_method`)."""
    _check_mode(mode)
    if mode == DEFAULT_CLUSTERING_MODE:
        return []
    return [{**r, "reason_code": f"{METHOD_REASON}:{mode}"} for r in ok_rows]


def ledger_method(rows: Iterable[dict]) -> str:
    """The clustering mode a release's clustering ledger `rows` records (`method_rows`): `'cascade'` when no row
    names one; ValueError when rows name two."""
    got = {r["reason_code"].removeprefix(f"{METHOD_REASON}:") for r in rows
           if r["reason_code"].startswith(f"{METHOD_REASON}:")}
    if len(got) > 1:
        raise ValueError(f"the clustering ledger names {len(got)} clustering methods: {sorted(got)}")
    return _check_mode(got.pop()) if got else DEFAULT_CLUSTERING_MODE


def _cluster_ledger_rows(n_prot: int, counts: dict[str, int], mode: str) -> list[dict]:
    """The release's clustering ledger (ledger/release=<R>/step=cluster, card B-28): NR90 sees every protein, NR50
    the NR90 representatives; one row per level (reason `ok`), and the method's rows (`method_rows`)."""
    n_in = {"nr90": n_prot, "nr50": counts["nr90"]}
    tools = provenance.tool_versions("mmseqs2", "pyarrow")
    ok = [ledger.row(lvl.encode(), "level", n_in[lvl], counts[lvl], n_in[lvl] - counts[lvl], tools=tools)
          for lvl in LEVELS]
    return sorted(ok + method_rows(ok, mode), key=lambda r: (r["object_key"], r["reason_code"]))


def _publish_prepared(f: Path, out: Path, release: str, n_prot: int, counts: dict[str, int],
                      aligned: dict[str, int], max_file_bytes: int, mode: str = DEFAULT_CLUSTERING_MODE,
                      files: dict[str, dict[str, list[Path]]] | None = None) -> dict:
    """Stream the pre-sorted per-level Parquet files under `f / <level>` into the release's published
    `cluster_member`, `cluster_member_aln`, `member_cluster` tables and clustering ledger (zero DuckDB
    sorting; byte-identical to unsplit `_write_tables`, card B-72). The ledger records `mode` (`method_rows`).
    `files` (card B-78b): for a level, each table's files in order (a level finished in buckets: one file per
    bucket, the buckets being consecutive ranges of the table's sort key); default `f / <level> / <table>.parquet`.
    `io.write_parts` cuts parts from the rows alone, never from how they were batched, so the published files are
    the same whatever the files of a level."""
    order = sorted(LEVELS)  # `level` leads every sort key: ("nr50", "nr90")

    def stream(filename: str) -> Iterator[pa.RecordBatch]:
        for lvl in order:
            paths = (files or {}).get(lvl, {}).get(filename.removesuffix(".parquet"), [f / lvl / filename])
            for p in paths:
                yield from pq.ParquetFile(p).iter_batches(batch_size=io.ROW_GROUP_ROWS)

    io.write_parts(stream("cluster_member.parquet"), table("cluster_member"),
                   out / f"l2/cluster_member/release={release}", EST_MEMBER_ROW, max_file_bytes)
    io.write_parts(stream("cluster_member_aln.parquet"), table("cluster_member_aln"),
                   out / f"l2/cluster_member_aln/release={release}", EST_ALN_ROW, max_file_bytes)
    io.write_parts(stream("member_cluster.parquet"), table("member_cluster"),
                   out / f"l2/member_cluster/release={release}", EST_MEMBER_CLUSTER_ROW, max_file_bytes)

    ledger.write_release(out, release, "cluster", _cluster_ledger_rows(n_prot, counts, mode))
    return {"proteins": n_prot, "clusters": counts, "aligned": aligned}


def _write_tables(mm: MMseqs, w: Path, f: Path, out: Path, release: str, n_prot: int, limit: str,
                  max_file_bytes: int, member_align: bool, mode: str = DEFAULT_CLUSTERING_MODE) -> dict:
    """From the clusterings `clu90` and `clu50` in the MMseqs2 working directory `w` (and `w/prot.parquet`): each
    level's members' TSV, the members aligned to their representatives (`aln_<level>`, made here when
    `member_align`, else made before, in parts, card B-41) and that alignment's TSV; then the release's cluster
    tables, its `member_cluster` and its ledger under `out`. Processed sequentially (`nr90` then `nr50`, cleaning
    per-level scratch before `nr50`, card B-72). Closes `mm`'s log. Returns `run`'s report. The ledger records
    `mode` (`method_rows`, card R-02)."""
    counts: dict[str, int] = {}
    aligned: dict[str, int] = {}
    try:
        for level in ("nr90", "nr50"):
            counts[level], aligned[level] = _prepare_level(mm, w, f, level, limit, member_align)
    finally:
        mm.log.close()
    return _publish_prepared(f, out, release, n_prot, counts, aligned, max_file_bytes, mode)


# --- clustering in parts (card B-41; design planning/design/B-37_split_clustering.md) -------------------------
#
# `run` makes two `cluster` workflow calls, each one process. In parts, the module calls those workflow calls
# make (`workflow`, from their `-v 3` log: 15 at NR90, 23 at NR50; a test checks the list against the image's
# MMseqs2) are replayed one process each, with the logged arguments, and so are `run`'s own calls between and
# after them (`calls`). Every per-query module (`prefilter`, `rescorediagonal`, `align`, the member `align`) can
# run as N processes, each over a consecutive range of the sorted keys of its split input (prefilter's query
# database, the others' result database; the other databases whole), joined in key order (`join_dbs`). The
# parts of a prefilter ask for the self hit (`--add-self-matches 1`): a part's query is not the target by path,
# so MMseqs2 does not search it as a database against itself, and the self hit of a short or masked protein is
# lost otherwise (measured in the design). The target is never split, and a prefilter process whose log does
# not say `Process prefiltering step 1 of 1` is refused (`check_prefilter_log`): MMseqs2's own target split
# changes results. With these, every database of the pipeline and the published tables equal `run`'s at any N.
# (Card B-97, DEC-116 (2): a plan with `nr50_prefilter_split` gives NR50 step 0, run as one process, a fixed target
# split set by its cut; its log must then say exactly `step 1 of N` to `step N of N`; section below `_one_process_doc`.)
#
# Steps, each its own process (build-stage runs each as a `run-step`; `run_split` runs them in this process):
#
#   cluster.plan                   the FASTA and `createdb` (`plan`), into the work directory
#   <call>                         a call that runs whole: one-process modules, and a per-query call in one part
#   <call>.cut                     a per-query call's parts (`cut`): from its input's keys and the budget; for a
#                                  prefilter call that shares an index (`INDEX_SETTINGS`, card B-43) cut into more
#                                  than one part, also that index of its target (`createindex`, one process)
#   <call>.part-<p>, <call>        its parts, then their join under the call's own name
#   cluster                        `finish`: TSVs, the Python side and the tables, as `run` writes them
#
# Each step but the last writes one record, `l2/cluster_plan/release=<R>/<step>.json` (the `cluster_plan`
# artifact): the digests of its inputs (from their producers' records) and of its outputs, each a sha256 over
# the database's type and (key, entry) pairs in key order (`db_digest`), not over files (the `.0`, `.1` layout
# depends on the thread count). The MMseqs2 databases stay in the work directory, `<tmp>/biobox-cluster/<R>-<key>`
# (`work_dir`, `key` from the root and the plan's inputs); the published files are `run`'s only. A part's files
# and its call's shared index (`parts/<call>/target.idx`, made by the cut) stay until its join is published
# (`clean_parts`); the work directory is removed after `cluster` publishes.
#
# The parts are a pure function of the input's sorted keys, their sizes and the plan's cut, never of threads or
# the hour: a forced count (`parts`, for tests and trials), or what fits `part_cpu_min` (80% of the budget in
# build-stage) at the call's estimate (`call_cpu_min`, from the call's own input, card C-22). Lost scratch: `lost` names every recorded step whose
# outputs are missing or are not its record's, and `redo` makes each again, which must reproduce its record. Each
# publish keeps the digests it took beside the work (`<work_dir>/.digests/`, card B-80), so `lost` hashes only files
# whose stat keys moved since.

PLAN_FORMAT = 2
WORK_DIR = "biobox-cluster"  # under the scratch directory: one work directory per root, release and plan
PLAN_STEP = "cluster.plan"
FINISH_LEVEL_STEPS = ("cluster.finish.nr90", "cluster.finish.nr50")
LEVELS_IN_ORDER = ("nr90", "nr50")  # the levels of FINISH_LEVEL_STEPS, in their order
_FINISH_LEVEL_MAP = {"cluster.finish.nr90": "nr90", "cluster.finish.nr50": "nr50"}
_PRUNED_FILE = ".pruned.json"
FINAL_STEP = "cluster"
PLAN_DIR = ARTIFACTS["cluster_plan"].location
# per-query modules: the positional argument that is split (prefilter's query database; the result database of
# the others), consecutive key ranges of it, one part per process
PER_QUERY = {"prefilter": 0, "rescorediagonal": 2, "align": 2}
UNTHREADED = {"createsubdb"}  # as `run` calls it and as the B-37 replay did
PREFILTER_ONE_STEP = "Process prefiltering step 1 of 1"
FINISH_INPUTS = ("db", "db_h", "prot.parquet", "clu90", "clu50", "aln_nr90", "aln_nr50")
_SUB_MAT = "aa:blosum62.out,nucl:nucleotide.out"
_PCA, _PCB = "substitution:1.100,context:1.400", "substitution:4.100,context:5.800"
_INDEX_BLOCK = 1 << 22  # bytes per block when reading an MMseqs2 index

# What one per-query call costs (card C-22; `call_cpu_min`). The earlier model (cards B-37, B-41) gave each call a
# fixed share of the release's one-process estimate (`biobox.stage.cluster_cpu_min`, card B-36): CPU-seconds measured
# on wilkcomp02, 2026-11-11, MMseqs2 18.8cc5c, 2 threads per process, for 100,000 proteins of stage S1 replayed one
# module call per process (B-37 design §2, run `s1_100k_s1`), of 489.8 in all:
#   NR90: 01 rescorediagonal 0.297, 06 rescorediagonal 0.334, 07 align 9.495, 11 prefilter 26.062, 12 align 139.51,
#         members 13.856;  NR50: 01 0.256, 06 0.315, 07 align 14.593, 11 prefilter 19.9, 12 align 51.403,
#         15 prefilter 28.588, 16 align 42.644, 19 prefilter 58.334, 20 align 51.046, members 23.167.
# At 10.6 M proteins (clustering of `rN.3`) the measured CPU-minutes were 24% to 36% above the estimate on three
# `align` calls and 33% to 67% below it on four prefilter calls (planning/measurements/2026-11-11_build_r50.md): a
# call's CPU does not follow the release's protein count, it follows its own input (its queries and, for a prefilter,
# its targets), which the cut knows when it cuts.
#
# The model (*derived* from the measured table `tests/r1/c22_cluster_calls_measured.tsv`: every per-query call and
# part of the clustering of `rN.3`, 10,620,684 proteins, and of `rC.1b`, 2,053,075, both wilkcomp02, 2026-11-11, run
# records under /tmp/if2453/r10/root and /tmp/if2453/r50/compat/root):
#
#     work(call, n, u) = r_call * u * (n / N0) ** g_call            CPU-minutes, the call's own work
#     part estimate    = work * (part's units / the call's units) + o                      (`cut`)
#
# u is the units of the call's own input as the cut splits it (residues of the query sequences for a prefilter,
# bytes of the result entries for the others); n is the release's proteins; N0 = 10,620,684; o is what every part
# pays whatever its size (`part_overhead_cpu_min`: the target's table, rebuilt or loaded). r_call is the measured
# CPU-minutes per 10^9 units at N0 (for a prefilter, less the one table build the call's own process makes, at the
# rebuild rate below), and g_call = ln(r(N0) / r(2,053,075)) / ln(N0 / 2,053,075) from the two samples, kept at 0 when
# negative (the call got no dearer per unit with size): 0.12 to 0.21 for the `align` calls that grew (0.09 for the NR50
# member alignment), 0.37 to 0.65 for the prefilters (their cost grows with the targets as well as the queries), 0 for
# the rest. Simpler forms fail on the sample: one rate per module is 1.8 times wide for the `align` calls (2.0e-7 to
# 3.7e-7 CPU-minutes per entry byte at N0), one rate per query is 1.4 times wide for the four cascade `align` calls
# (6.7e-5 to 9.4e-5), and the share of a release total is the model above. Against the sample: every `rN.3` part is
# within 1% of its record (one sample per call: a calibration, `tests/r1/test_cluster_call_estimates.py`), and in
# `rC.1b`, a fifth of the size, every call of 2 CPU-minutes or more is within 10%; that is a check only for the calls
# whose g is 0 (`nr90.12.align` -4%, `nr50.12.align` -9%, `nr90.members` -7%), since g is fitted from that sample.
# Extrapolation: above 10.6 M proteins both the input sizes (below) and g are extrapolated from two samples, a factor
# of 5 apart in n; nothing at 46.6 M or 95 M has been measured (no run record of the 50 Gbp build's clustering,
# `runs/stage=rM.1/cluster.*`, existed on 2026-11-11 when this was fitted).
#
# Per call: (r, g), r in CPU-minutes per 10^9 units at CALL_T0[call], g = exponent on targets / CALL_T0[call].
# Refitted in card B-54 (DEC-55; planning/measurements/2026-11-19_cluster_survivor_estimates.md) across rC.1b
# (2,053,075 proteins), rN.3 (10,620,684), rM.1 (45,815,843), rM.2 (45,815,843) and r26.11.1 (49,102,041) so
# intermediate cascade steps (`input_step_redundancy`, `input_step1`, `input_step2`) scale by their surviving
# target/query sequence count (`CALL_T0`) rather than release-total `proteins` (`CALL_N0`). The four tiny
# `rescorediagonal` calls (< 3 CPU-min per part, never judged under DEC-43) keep their rN.3 calibration.
CALL_N0 = 10_620_684
CALL_T0 = {
    "cluster.nr90.01.rescorediagonal": 10_620_684, "cluster.nr90.06.rescorediagonal": 8_546_571,
    "cluster.nr90.07.align": 8_546_571, "cluster.nr90.11.prefilter": 8_363_309,
    "cluster.nr90.12.align": 8_363_309,
    "cluster.nr50.01.rescorediagonal": 8_278_537, "cluster.nr50.06.rescorediagonal": 5_196_591,
    "cluster.nr50.07.align": 5_196_591, "cluster.nr50.11.prefilter": 4_210_724,
    "cluster.nr50.12.align": 4_210_724, "cluster.nr50.15.prefilter": 3_141_911,
    "cluster.nr50.16.align": 3_141_911, "cluster.nr50.19.prefilter": 2_999_008,
    "cluster.nr50.20.align": 2_999_008,
    "cluster.nr90.members": 8_278_537, "cluster.nr50.members": 2_966_200,
}
CALL_FIT = {
    "cluster.nr90.01.rescorediagonal": (5.47, 0.0), "cluster.nr90.06.rescorediagonal": (8.02, 0.0),
    "cluster.nr90.07.align": (206.35, 0.14), "cluster.nr90.11.prefilter": (30.24, 0.83),
    "cluster.nr90.12.align": (384.94, 0.03),
    "cluster.nr50.01.rescorediagonal": (2.94, 0.0), "cluster.nr50.06.rescorediagonal": (4.20, 0.0),
    "cluster.nr50.07.align": (354.32, 0.07), "cluster.nr50.11.prefilter": (16.83, 0.63),
    "cluster.nr50.12.align": (361.73, 0.07), "cluster.nr50.15.prefilter": (75.14, 0.63),
    "cluster.nr50.16.align": (237.95, 0.06), "cluster.nr50.19.prefilter": (194.50, 0.73),
    "cluster.nr50.20.align": (225.85, 0.13),
    "cluster.nr90.members": (324.95, 0.02), "cluster.nr50.members": (764.81, 0.03),
}
# Pre-B-54 (card C-22) release-protein-scaled table, retained only so B-49 reuse (`_source_problem`) keeps
# accepting published `.cut.json` records written before card B-54 (`rM.2`, `r26.11.1`).
_LEGACY_CALL_FIT = {
    "cluster.nr90.01.rescorediagonal": (5.47, 0.0), "cluster.nr90.06.rescorediagonal": (8.02, 0.0),
    "cluster.nr90.07.align": (204.09, 0.19), "cluster.nr90.11.prefilter": (26.20, 0.65),
    "cluster.nr90.12.align": (366.92, 0.0),
    "cluster.nr50.01.rescorediagonal": (2.94, 0.0), "cluster.nr50.06.rescorediagonal": (4.20, 0.0),
    "cluster.nr50.07.align": (360.72, 0.14), "cluster.nr50.11.prefilter": (15.27, 0.42),
    "cluster.nr50.12.align": (326.53, 0.0), "cluster.nr50.15.prefilter": (66.72, 0.37),
    "cluster.nr50.16.align": (242.64, 0.12), "cluster.nr50.19.prefilter": (163.11, 0.39),
    "cluster.nr50.20.align": (247.90, 0.21),
    "cluster.nr90.members": (306.82, 0.0), "cluster.nr50.members": (773.02, 0.09),
}
# `kmermatcher` (card B-54, DEC-53; *derived* from all 8 measured records of rN.3, rM.1, rM.2 and r26.11.1 on
# wilkcomp02, planning/measurements/2026-11-19_cluster_survivor_estimates.md): 5.58 to 6.35 CPU-min per 10M input
# sequences at 16 to 32 threads (`KMERMATCHER_CPU_MIN_PER_10M = 6.00`), rising linearly above 32 threads from
# OpenMP/NUMA contention (rM.2 nr50 at 48 threads: 29.305 vs rM.1 at 32 threads: 19.362 on the same 31.18M inputs).
KMERMATCHER_CPU_MIN_PER_10M = 6.00
KMERMATCHER_THREAD_KNEE = 32
KMERMATCHER_OVERHEAD_PER_THREAD_ABOVE_32 = 0.035
# Each prefilter part builds the k-mer index of the whole target again: 12.44 CPU-seconds per extra part at 59,000
# to 78,316 targets (*derived* in the B-37 design §3 from the 4-part run: (282.2 - 132.9) / 12, measured, same
# host and day), taken per target at the smaller count (the larger rate, *derived*: 12.44 / 59,000).
PREFILTER_INDEX_CPU_S_PER_TARGET = 12.44 / 59_000
# Card B-43, the shared index (measured, wilkcomp02, MMseqs2 18.8cc5c, 2026-11-11, B-37 design §7, one thread unless
# said): `createindex` with the NR50 step-1 settings took 39.58, 78.05 and 136.40 CPU-s over the first 250,000,
# 500,000 and 1,000,000 proteins of stage S1 (15.0 to 16.8 at 58,787 to 78,316 targets, 1 and 2 threads); the rate is
# the largest at 250,000 targets or more, *derived*: 39.58 / 250,000. A part searching the index pays only its load:
# 0.28 CPU-s per extra part at 59,338 targets, 2 threads ((22.57 - 21.73) / 3, the 4 parts against the whole query)
# and 1.29 CPU-s for a 1,000-query part at 1,000,000 targets (load and its work); the rate is the larger, *derived*:
# 0.28 / 59,338. (A rebuilding part of the same 1,000 queries took 46.0, 72.9 and 147.7 CPU-s at 250,000, 500,000
# and 1,000,000 targets: 1.5e-4 to 1.8e-4 per target, so the rate above, 2.1e-4, is on the safe side.)
CREATEINDEX_CPU_S_PER_TARGET = 39.58 / 250_000
PREFILTER_INDEX_LOAD_CPU_S_PER_TARGET = 0.28 / 59_338
# Card B-68 / B-71: super-linear shared-index `mmseqs createindex` model fitted across r26.11.1, r26.11.2, and
# r26.11.3 (CPU-min per 10^9 residues at 10M targets, shared with `train_est.py`).
CREATEINDEX_T0 = 10_000_000
CREATEINDEX_GROWTH = 0.48
CREATEINDEX_RATE_BY_SENS: dict[str, float] = {"2": 11.80, "3": 15.75}
#
# Budget (card C-22; *derived* from the model above, 300 CPU-minutes per process, parts cut at 80% of it, 240; the
# per-call input sizes at 10.0 M, 50 M and 95 M are *extrapolated* from the two samples as u(n) = u(N0) (n / N0)^b, b the
# call's growth between 2.05 M and 10.6 M proteins, 0.9 to 1.6 for the units, 0.8 to 1.1 for the targets; every
# figure below 10.6 M is thus an interpolation and every figure above it an extrapolation, no clustering that large
# has been measured). A part's overhead o is the table's rebuild (t x 2.108e-4 CPU-s, t targets), or the shared index's
# load (t x 4.72e-6) for the two NR50 calls that share one (`INDEX_SETTINGS`) in more than one part; a call that is
# one part builds its own table, and is one part only when work + rebuild fits 240. Parts p = ceil(work / (240 - o));
# the index I = t x 1.583e-4 CPU-s, one process. The one-process steps (the plan, kmermatcher, clust, the tables) are
# `rest`, 12.2 and 55.4 CPU-min at 2.05 M and 10.6 M, grown as n^0.92. B-36's one-process estimate T(n) =
# 284.10 (n / 2,053,075)^1.244 (`biobox.stage.cluster_cpu_min`, which decides whether a release clusters in parts) is beside it.
#
#   parts          NR90: 07 align | 11 prefilter | 12 align     NR50: 07 | 11 pf | 12 | 15 pf | 16 | 19 pf | 20    members
#   10.0 M         1 | 1 (o 27.5) | 4                           1 | 1 (14.0) | 2 | 1 | 1 | 1 | 1                       1, 1
#   10.6 M (rN.3)  1 | 1 (29.4) | 4 (was 3, 260 each)       1 | 1 (14.8) | 2 (was 1, 313.8) | 1 | 1 | 1 (was 2) | 1   1, 1
#   50 M           3 | 14 (157.7) | 26                          2 | 1 (62.0) | 11 | 2 (0.9) | 6 | 5 (0.9) | 6        1, 2
#   95 M           6 | 1, one process (DEC-29) | 61              5 | 4 (112.2) | 24 | 5 (1.6) | 12 | 11 (1.5) | 11     2, 4
#
#   n        total in parts   of which: work + rest + indexes + overheads     one process T(n)
#   10.0 M   2,004            see the parts above (no index is built)           2,036
#   50 M     18,107           15,540 + 231 + 59 + 2,276                         15,079
#   95 M     37,963           34,018 for the rest of the calls (as before card B-45, which left this call out as
#                             refused) + 3,945 for the NR90 step's prefilter as one process: 3,629 of work and 316.4
#                             for its own table, under the profile's cluster_cpu_min_max of 20,000 (card B-45)  33,506
#
# Card B-45 (DEC-29): the call the cut refused at 95 M now runs unsplit, one process of about 3,945 CPU-minutes
# (*derived*: 3,629 + 316.4), the only process over the 300 of AGENTS §7.2 at that size; one process instead of more
# parts because every part would pay the 316.4 again. The total in parts is 13% above T(95 M) (*derived*: 37,963 /
# 33,506), all of it extrapolated (above).
#
# The work without the overheads, 15,772 CPU-min at 50 M, is 4.6% above T(50 M): the two estimates agree where both
# are fitted (`test_c22_the_whole_release_estimate_agrees_with_the_sum_of_the_calls`: the calls and the one-process
# rest sum to -1.0% and -3.1% of T at 10.6 M and 2.05 M) and differ by that much outside. The cost of cutting finely is
# the overheads: 2,276 CPU-min at 50 M, 2,208 of them in the NR90 step's 14 rebuilt tables. Above about 74 M proteins the NR90 step's rebuilt table alone reaches 240
# CPU-min a part (o = 240 at t = 68.3 M targets, *derived*, extrapolating t as above; B-43 estimated 87 M with t linear
# in n) and no number of parts fits it: the call then runs as one process under the plan's one-process cap (DEC-29,
# card B-45, `_one_process_doc`), and is refused without that cap, until an MMseqs2 whose `prefilter` does not abort on
# a shared index with `--diag-score 0` is pinned (B-37 design §7, card B-44). NR50 step 0 reaches the same case at
# about 108 M proteins (*derived*, DEC-29). The one-process `createindex` of the shared index
# passes 240 CPU-min at 153.3 M proteins and 300 at 191.6 M (*derived*, B-43's rate).

# The shared index (card B-43). A prefilter uses a prebuilt index only when the index itself (`<db>.idx`) is its
# target. At the settings below a part searching the index of its call's target, built with the call's own settings
# (`index_argv`), asking for the self hit, gives the rebuilt call's entries exactly (measured, B-37 design §7: on the
# fixture and the constructed set as query and as half of the keys, at 100,000 S1 proteins in 4 parts, at 1,000,000
# targets; tests at 2 and 4 parts); its call's cut step builds that index once (one process) when the call is cut
# into more than one part. With `--diag-score 0` (the NR90 step and NR50 step 0: `-s 1 --comp-bias-corr 0
# --diag-score 0`) MMseqs2 18.8cc5c aborts (`munmap_chunk(): invalid pointer`) whenever the target is an index, at
# any -s, -k, bias, thread count, load mode, index split, subset or compatibility check, so their parts keep building
# the table themselves. The choice is this table, keyed by `prefilter_settings` and checked against `calls()` by a
# test, never a try and a caught crash.
INDEX_SETTINGS = frozenset({("2", "1", "1", "15"), ("3", "1", "1", "15")})
# createindex takes these from the call's own argv (`createindex -h`: the k-mer table's settings) ...
_INDEX_FLAGS = ("--seed-sub-mat", "-k", "--alph-size", "--comp-bias-corr", "--comp-bias-corr-scale", "--max-seq-len",
                "--max-seqs", "--mask", "--mask-prob", "--mask-lower-case", "--mask-n-repeat", "--spaced-kmer-mode",
                "-s", "--k-score", "--split", "--split-memory-limit")
# ... and these are its own: the whole index (sequences, headers, k-mer table), never an old one reused
_INDEX_OWN = ("--index-subset", "0", "--check-compatible", "0")


def _kmermatcher(db: str, out: str, min_id: str) -> tuple[str, ...]:
    return ("kmermatcher", db, out, "--sub-mat", _SUB_MAT, "--alph-size", "aa:13,nucl:5", "--min-seq-id", min_id,
            "--kmer-per-seq", "21", "--spaced-kmer-mode", "1", "--kmer-per-seq-scale", "aa:0.000,nucl:0.200",
            "--adjust-kmer-len", "0", "--mask", "0", "--mask-prob", "0.9", "--mask-lower-case", "0",
            "--mask-n-repeat", "0", "--cov-mode", "1", "-k", "0", "-c", "0.8", "--max-seq-len", "65535",
            "--hash-shift", "67", "--split-memory-limit", "0", "--include-only-extendable", "0",
            "--ignore-multi-kmer", "0", "--compressed", "0", "--cluster-weight-threshold", "0.9")


def _rescore(q: str, res: str, out: str, mode: str, filter_hits: str, min_id: str) -> tuple[str, ...]:
    return ("rescorediagonal", q, q, res, out, "--sub-mat", _SUB_MAT, "--rescore-mode", mode, "--wrapped-scoring",
            "0", "--filter-hits", filter_hits, "-e", "0.001", "-c", "0.8", "-a", "0", "--cov-mode", "1",
            "--min-seq-id", min_id, "--min-aln-len", "0", "--seq-id-mode", "0", "--add-self-matches", "0",
            "--sort-results", "0", "--db-load-mode", "0", "--compressed", "0")


def _clust(db: str, res: str, out: str) -> tuple[str, ...]:
    return ("clust", db, res, out, "--cluster-mode", "2", "--max-iterations", "1000", "--similarity-type", "2",
            "--compressed", "0", "--cluster-weight-threshold", "0.9")


def _subdb(ids_: str, db: str, out: str) -> tuple[str, ...]:
    return ("createsubdb", ids_, db, out, "--subdb-mode", "1")


def _align(q: str, res: str, out: str, min_id: str, comp_bias: str) -> tuple[str, ...]:
    return ("align", q, q, res, out, "--sub-mat", _SUB_MAT, "-a", "0", "--alignment-mode", "3",
            "--alignment-output-mode", "0", "--wrapped-scoring", "0", "-e", "0.001", "--min-seq-id", min_id,
            "--min-aln-len", "0", "--seq-id-mode", "0", "--alt-ali", "0", "-c", "0.8", "--cov-mode", "1",
            "--max-seq-len", "65535", "--comp-bias-corr", comp_bias, "--comp-bias-corr-scale", "1",
            "--max-rejected", "2147483647", "--max-accept", "2147483647", "--add-self-matches", "0",
            "--db-load-mode", "0", "--pca", _PCA, "--pcb", _PCB, "--score-bias", "0", "--realign", "0",
            "--realign-score-bias", "-0.2", "--realign-max-seqs", "2147483647", "--corr-score-weight", "0",
            "--gap-open", "aa:11,nucl:5", "--gap-extend", "aa:1,nucl:2", "--zdrop", "40", "--compressed", "0")


def _prefilter(q: str, out: str, s: str, comp_bias: str, diag: str, min_ungapped: str) -> tuple[str, ...]:
    return ("prefilter", q, q, out, "--sub-mat", _SUB_MAT, "--seed-sub-mat", "aa:VTML80.out,nucl:nucleotide.out",
            "-s", s, "-k", "0", "--target-search-mode", "0", "--k-score", "seq:2147483647,prof:2147483647",
            "--alph-size", "aa:21,nucl:5", "--max-seq-len", "65535", "--max-seqs", "20", "--split", "0",
            "--split-mode", "2", "--split-memory-limit", "0", "-c", "0.8", "--cov-mode", "1", "--comp-bias-corr",
            comp_bias, "--comp-bias-corr-scale", "1", "--diag-score", diag, "--exact-kmer-matching", "0", "--mask",
            "1", "--mask-prob", "0.9", "--mask-lower-case", "0", "--mask-n-repeat", "0", "--min-ungapped-score",
            min_ungapped, "--add-self-matches", "0", "--spaced-kmer-mode", "1", "--db-load-mode", "0", "--pca", _PCA,
            "--pcb", _PCB, "--compressed", "0")


def workflow(level: str, mode: str = DEFAULT_CLUSTERING_MODE) -> list[tuple[str, ...]]:
    """The module calls of `run`'s `cluster` / `linclust` workflow call at `level` under `mode` (`CLUSTERING_MODES`,
    card B-71), as MMseqs2 18.8cc5c makes them (its `-v 3` log on the fixture, B-37 design §1), without `--threads`
    and `-v`; paths are relative to the work directory, the workflow's temporary directory being `tmp90/w` or
    `tmp50/w` and its linclust directory `.../linclust/l`."""
    _check_mode(mode)
    if level == "nr90":
        db, out, min_id, w, lin_bias = "db", "clu90", "0.9", "tmp90/w", "0"
        steps = [("1", "0", "0", "0")] if mode == "cascade" else []
    elif level == "nr50":
        db, out, min_id, w, lin_bias = "rep90", "clu50r", "0.5", "tmp50/w", "1"
        if mode in ("cascade", "hybrid-a"):
            steps = [("1", "0", "0", "0"), ("2", "1", "1", "15"), ("3", "1", "1", "15")]
        elif mode == "hybrid-b1":
            steps = [("1", "0", "0", "0"), ("2", "1", "1", "15")]
        else:
            steps = []
    else:
        raise ValueError(f"level {level!r}: one of {sorted(LEVELS)}")
    lin = f"{w}/linclust/l"
    red = f"{lin}/input_step_redundancy"
    calls_ = [
        _kmermatcher(db, f"{lin}/pref", min_id),
        _rescore(db, f"{lin}/pref", f"{lin}/pref_rescore1", "0", "0", min_id),
        _clust(db, f"{lin}/pref_rescore1", f"{lin}/pre_clust"),
        _subdb(f"{lin}/order_redundancy", db, red),
        _subdb(f"{lin}/order_redundancy", f"{lin}/pref", f"{lin}/pref_filter1"),
        ("filterdb", f"{lin}/pref_filter1", f"{lin}/pref_filter2", "--filter-file", f"{lin}/order_redundancy",
         "--compressed", "0"),
        _rescore(red, f"{lin}/pref_filter2", f"{lin}/pref_rescore2", "1", "1", min_id),
        _align(red, f"{lin}/pref_rescore2", f"{lin}/aln", min_id, lin_bias),
        _clust(red, f"{lin}/aln", f"{lin}/clust"),
        ("mergeclusters", db, out if not steps else f"{w}/clu_redundancy", f"{lin}/pre_clust", f"{lin}/clust",
         "--compressed", "0"),
    ]
    if not steps:
        return calls_
    calls_.append(_subdb(f"{w}/clu_redundancy", db, f"{w}/input_step_redundancy"))
    inp = f"{w}/input_step_redundancy"
    for k, (s, bias, diag, ungapped) in enumerate(steps):
        if k:
            nxt = f"{w}/input_step{k}"
            calls_.append(_subdb(f"{w}/clu_step{k - 1}", inp, nxt))
            inp = nxt
        calls_ += [_prefilter(inp, f"{w}/pref_step{k}", s, bias, diag, ungapped),
                   _align(inp, f"{w}/pref_step{k}", f"{w}/aln_step{k}", min_id, bias),
                   _clust(inp, f"{w}/aln_step{k}", f"{w}/clu_step{k}")]
    calls_.append(("mergeclusters", db, out, f"{w}/clu_redundancy", *(f"{w}/clu_step{k}" for k in range(len(steps))),
                   "--compressed", "0"))
    return calls_


@dataclass(frozen=True)
class Call:
    """One module call of clustering in parts: its step name and its MMseqs2 arguments (paths relative to the work
    directory; no `--threads` or `-v`)."""
    name: str
    argv: tuple[str, ...]

    @property
    def module(self) -> str:
        return self.argv[0]

    @property
    def split(self) -> bool:
        """A per-query call: it can run in parts."""
        return self.module in PER_QUERY

    @property
    def positional(self) -> list[str]:
        return list(itertools.takewhile(lambda a: not a.startswith("-"), self.argv[1:]))

    @property
    def out_index(self) -> int:
        """The output's index among the positional arguments (mergeclusters: its second; else its last)."""
        return 1 if self.module == "mergeclusters" else len(self.positional) - 1

    @property
    def output(self) -> str:
        return self.positional[self.out_index]

    @property
    def order_file(self) -> str | None:
        """The linclust `clust` call's companion: `linclust.sh` writes the first column of `pre_clust.index` to
        `order_redundancy` (awk) right after it; here the same step writes it."""
        return f"{Path(self.output).parent.as_posix()}/order_redundancy" if self.output.endswith("/pre_clust") else None

    @property
    def inputs(self) -> list[str]:
        p = self.positional
        flagged = [self.argv[i + 1] for i, a in enumerate(self.argv) if a == "--filter-file"]
        return list(dict.fromkeys(p[:self.out_index] + p[self.out_index + 1:] + flagged))

    @property
    def shares_index(self) -> bool:
        """A prefilter call whose parts search one shared index of its target (card B-43, `INDEX_SETTINGS`)."""
        return self.module == "prefilter" and prefilter_settings(self) in INDEX_SETTINGS


def _opt(argv: Sequence[str], flag: str) -> str:
    return argv[list(argv).index(flag) + 1]


def prefilter_settings(c: Call) -> tuple[str, str, str, str]:
    """A prefilter call's (`-s`, `--comp-bias-corr`, `--diag-score`, `--min-ungapped-score`), as in its argv."""
    return tuple(_opt(c.argv, f) for f in ("-s", "--comp-bias-corr", "--diag-score", "--min-ungapped-score"))


def calls(mode: str = DEFAULT_CLUSTERING_MODE) -> list[Call]:
    """Every module call after the plan, in order (module docstring): the NR90 workflow call's, the NR90
    representatives, the NR50 workflow call's, the merge of the two levels, and each level's member alignment."""
    _check_mode(mode)
    out = []
    for level in ("nr90", "nr50"):
        out += [Call(f"cluster.{level}.{i:02d}.{a[0]}", a) for i, a in enumerate(workflow(level, mode))]
        if level == "nr90":
            out.append(Call("cluster.rep90", ("createsubdb", "clu90", "db", "rep90")))
    out.append(Call("cluster.merge", ("mergeclusters", "db", "clu50", "clu90", "clu50r")))
    for level, clu in (("nr90", "clu90"), ("nr50", "clu50")):
        out.append(Call(f"cluster.{level}.members", ("align", "db", "db", clu, f"aln_{level}", "-a", "-e", "inf",
                                                     "--min-seq-id", "0", "-c", "0", "--alignment-mode", "3")))
    return out


def part_name(call: str, k: int) -> str:
    return f"{call}.part-{k:05d}"


_PART = re.compile(r"(?P<call>.+)\.part-(?P<k>\d{5})")


def _parse(name: str, mode: str = DEFAULT_CLUSTERING_MODE) -> tuple[Call, str, int | None]:
    """(the call, "call" | "cut" | "part", the part) of a step name; ValueError for a name of no step."""
    by = {c.name: c for c in calls(mode)}
    if name.endswith(".cut") and name[:-4] in by and by[name[:-4]].split:
        return by[name[:-4]], "cut", None
    m = _PART.fullmatch(name)
    if m and m["call"] in by and by[m["call"]].split:
        return by[m["call"]], "part", int(m["k"])
    if name in by:
        return by[name], "call", None
    raise ValueError(f"{name}: not a step of clustering in parts (cluster.calls({mode!r}), a .cut or .part-<p> of a "
                     f"per-query call, or {PLAN_STEP})")


# --- MMseqs2 databases: read, digest, join -------------------------------------------------------------------


def _data_files(base: Path) -> list[Path]:
    """The data file of database `base`, or its numbered files `.0`, `.1`, ... (one per thread that wrote it)."""
    base = Path(base)
    if base.is_file():
        return [base]
    out = []
    while (p := base.with_name(f"{base.name}.{len(out)}")).is_file():
        out.append(p)
    if not out:
        raise FileNotFoundError(f"{base}: no MMseqs2 data file (neither it nor {base.name}.0 exists)")
    return out


def _index_blocks(index: Path) -> Iterator[tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """(keys, offsets, lengths) of an MMseqs2 `.index` file, a block at a time, in file order."""
    if index.stat().st_size == 0:
        return
    cols = {"k": pa.uint64(), "o": pa.uint64(), "n": pa.uint64()}
    reader = pacsv.open_csv(index, read_options=pacsv.ReadOptions(column_names=list(cols), use_threads=False,
                                                                    block_size=_INDEX_BLOCK),
                            parse_options=pacsv.ParseOptions(delimiter="\t", quote_char=False, escape_char=False),
                            convert_options=pacsv.ConvertOptions(column_types=cols))
    for b in reader:
        yield tuple(b.column(i).to_numpy() for i in range(3))


def _index_sorted(index: Path) -> bool:
    last = None
    for k, _, _ in _index_blocks(index):
        if len(k) and ((last is not None and k[0] <= last) or bool(np.any(k[1:] <= k[:-1]))):
            return False
        if len(k):
            last = k[-1]
    return True


def index_rows(base: Path) -> Iterator[tuple[int, int, int]]:
    """(key, offset, length) of every entry of database `base` in key order, streamed: in file order when its
    index is sorted (as MMseqs2 writes it), else through one DuckDB sort that spills to a private directory."""
    index = Path(f"{base}.index")
    if _index_sorted(index):
        for k, o, n in _index_blocks(index):
            yield from zip(k.tolist(), o.tolist(), n.tolist())
        return
    with tempfile.TemporaryDirectory(prefix=".sort-", dir=index.parent) as d:
        con = duckdb.connect(config={"threads": 1, "memory_limit": io.duck_memory_limit(DUCK_MEMORY_LIMIT),
                                     "temp_directory": d})
        try:
            res = con.execute(f"SELECT k, o, n FROM read_csv({_sql_path(index)}, delim = '\t', header = false, "
                              "columns = {'k': 'UBIGINT', 'o': 'UBIGINT', 'n': 'UBIGINT'}) ORDER BY k")
            while rows := res.fetchmany(SCRATCH_ROWS):
                yield from rows
        finally:
            con.close()


class _Data:
    """The data files of a database as one run of bytes (MMseqs2's offsets run across `.0`, `.1`, ...), mapped."""

    def __init__(self, base: Path):
        self.starts, self.maps, self.files, pos = [], [], [], 0
        for f in _data_files(base):
            fh = open(f, "rb")
            size = os.fstat(fh.fileno()).st_size
            self.files.append(fh)
            self.maps.append(mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ) if size else None)
            self.starts.append(pos)
            pos += size

    def read(self, off: int, n: int) -> bytes:
        i = bisect.bisect_right(self.starts, off) - 1
        m = self.maps[i] if i >= 0 else None
        lo = off - self.starts[i] if i >= 0 else 0
        if m is None or lo + n > len(m):
            return b""
        return m[lo:lo + n]

    def close(self) -> None:
        for m in self.maps:
            if m is not None:
                m.close()
        for fh in self.files:
            fh.close()


def db_entries(base: Path) -> Iterator[tuple[int, bytes]]:
    """(key, entry) of every entry of database `base`, in key order, each entry with its closing NUL; an entry
    that does not end in a NUL where its index says is a ValueError."""
    data = _Data(base)
    try:
        for k, o, n in index_rows(base):
            e = data.read(o, n)
            if len(e) != n or not e.endswith(b"\0"):
                raise ValueError(f"{base}: entry {k} at {o}+{n} is not a NUL-terminated entry of its data")
            yield k, e
    finally:
        data.close()


def db_digest(base: Path) -> str:
    """sha256 over the database's type (its `.dbtype` file) and its (key, entry) pairs in key order: what its
    readers see, whatever data files and index order it was written with."""
    h = hashlib.sha256(b"dbtype\0" + Path(f"{base}.dbtype").read_bytes())
    for k, e in db_entries(base):
        h.update(k.to_bytes(8, "little"))
        h.update(len(e).to_bytes(8, "little"))
        h.update(e)
    return h.hexdigest()


def _digest(path: Path) -> str | None:
    """A database's `db_digest`, a plain file's sha256, or None when it is not there. A digest taken over files whose
    stat keys did not move while it ran is remembered in this process (`_SEEN`), so the step's publish can keep it
    (`_keep_digests`, card B-80)."""
    path = Path(path)
    before = _stat_key(path)
    try:
        if Path(f"{path}.dbtype").is_file():
            d = db_digest(path)
        else:
            d = ids.sha256_file(path).hex() if path.is_file() else None
    except (FileNotFoundError, ValueError):
        return None
    if d is not None and before is not None and _stat_key(path) == before:
        _SEEN[os.path.abspath(path)] = (d, before, time.time_ns())
    return d


# --- digests kept at publish (card B-80) ---------------------------------------------------------------------------
#
# A resume of `r26.11.4`'s clustering spent about an hour in `lost()` before any step ran (`c46-train-rel-2.log`
# 17:42:34 -> 18:43:12, `rel-3.log` 20:18:12 -> 21:15:04; measured, wilkcomp02): it digested every recorded step's
# outputs again, `db_digest` being a Python loop over every entry of a database. So each publish of a step's scratch
# (`plan`, `step`, `redo`) keeps the digests it took in `<work_dir>/.digests/<step>.json` (`DIGEST_DIR`), each with
# the stat key of every file the digest reads (`_stat_key`: the `.dbtype`, `.index` and data files of a database, or
# the plain file; by name in its directory, with st_dev, st_ino, st_size, st_mtime_ns, st_ctime_ns), and `lost()`
# trusts a kept digest only while every one of those keys is as kept; otherwise it hashes the file, as before. A
# write, truncation, rename over it or a set-back mtime moves the ctime (which no call sets) or another key, so it is
# hashed and found. A digest is kept only when the files' keys did not move while it ran, and when every file was last
# changed at least `DIGEST_RACY_NS` before it ended ("racy git": a later write within the same timestamp tick would
# leave every key as it was); a file that young took less than that to digest, so hashing it again costs little. The
# keys are this host's and the files are named relative to the work directory: the kept records stay in scratch and
# reach no record, table or manifest (AGENTS §4.3); a published record is the same byte for byte with or without them.
# `lost()` only reads them; one that is missing or unreadable is hashing, as before this card.
DIGEST_DIR = ".digests"
DIGEST_FORMAT = 1
DIGEST_RACY_NS = 2_000_000_000  # ext4 stamps in ns at the kernel's tick; 2 s covers file systems that stamp seconds
_SEEN: dict[str, tuple[str, list[list], int]] = {}  # this process's digests: abs path -> (digest, key, ended ns)


def _digest_files(path: Path) -> list[Path] | None:
    """The files `_digest` reads for `path`, or None when it is not there (FileNotFoundError: a database without data)."""
    if Path(f"{path}.dbtype").is_file():
        return [Path(f"{path}.dbtype"), Path(f"{path}.index"), *_data_files(path)]
    return [path] if path.is_file() else None


def _stat_key(path: Path) -> list[list] | None:
    """`[name, st_dev, st_ino, st_size, st_mtime_ns, st_ctime_ns]` of each file `_digest` reads for `path` (a link
    followed: its target's), or None when one is not there."""
    try:
        files = _digest_files(Path(path))
        if files is None:
            return None
        key = []
        for f in files:
            st = os.stat(f)
            key.append([f.name, st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns])
        return key
    except OSError:
        return None


def _keep_digests(w: Path, name: str, outputs: dict[str, str]) -> None:
    """After step `name`'s record is published: keep each output digest this process took (`_SEEN`) while its files'
    keys are still those it was taken over and none is racy (`DIGEST_RACY_NS`), in `<w>/.digests/<name>.json`, written
    to a temporary name and renamed; the file is written for every published step, with or without entries. Never
    raises: a digest not kept is hashed again by `lost()`."""
    w = Path(w)
    entries = {}
    for rel, d in sorted(outputs.items()):
        seen = _SEEN.get(os.path.abspath(w / rel))
        if seen is None or seen[0] != d:
            continue
        _, key, ended = seen
        if any(max(f[4], f[5]) > ended - DIGEST_RACY_NS for f in key) or _stat_key(w / rel) != key:
            continue
        entries[rel] = {"digest": d, "stat": key}
    path = w / DIGEST_DIR / f"{name}.json"
    tmp = path.with_name(f".{path.name}.tmp-{os.getpid()}")
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp.write_bytes(_json_bytes({"format": DIGEST_FORMAT, "step": name, "entries": entries}))
        os.replace(tmp, path)
    except OSError:
        pass
    finally:
        with contextlib.suppress(OSError):
            tmp.unlink(missing_ok=True)


def _kept_digests(w: Path) -> dict[str, list[dict]]:
    """Every kept digest of the work directory, by output path (an output may be kept by more than one step: a level's
    last step keeps its parts' files)."""
    d = Path(w) / DIGEST_DIR
    got: dict[str, list[dict]] = {}
    if not d.is_dir():
        return got
    for f in sorted(d.glob("*.json")):
        try:
            doc = json.loads(f.read_bytes())
        except (OSError, ValueError):
            continue
        if not isinstance(doc, dict) or doc.get("format") != DIGEST_FORMAT or not isinstance(doc.get("entries"), dict):
            continue
        for rel, e in doc["entries"].items():
            if isinstance(e, dict):
                got.setdefault(rel, []).append(e)
    return got


def _output_ok(w: Path, rel: str, want: str, kept: dict[str, list[dict]] | None, stats: dict | None) -> bool:
    """Whether output `rel` of the work directory has digest `want`: by a kept digest whose every key is the file's
    now (`kept`, `_kept_digests`), else by hashing it. `stats` counts each way, and the bytes hashed."""
    key = _stat_key(Path(w) / rel) if kept is not None and rel in kept else None
    if key is not None and any(e.get("stat") == key and e.get("digest") == want for e in kept[rel]):
        if stats is not None:
            stats["kept"] = stats.get("kept", 0) + 1
        return True
    if stats is not None:
        key = key if key is not None else _stat_key(Path(w) / rel)
        stats["hashed"] = stats.get("hashed", 0) + 1
        stats["hashed_bytes"] = stats.get("hashed_bytes", 0) + sum(f[3] for f in key or ())
    return _digest(Path(w) / rel) == want


_DB_FILE = r"(_h)?(\.(\d+|index|dbtype|lookup|source))?"


def _clear(w: Path, rel: str) -> None:
    """Remove database `rel` of the work directory (data, numbered data, index, type, lookup, source, headers),
    as links where they are links, before a step writes it again; nothing else."""
    base = Path(w) / rel
    if not base.parent.is_dir():
        base.parent.mkdir(parents=True)
        return
    pat = re.compile(re.escape(base.name) + _DB_FILE)
    for p in base.parent.iterdir():
        if pat.fullmatch(p.name) and (p.is_symlink() or p.is_file()):
            p.unlink()


def join_dbs(parts: Sequence[Path], out: Path) -> None:
    """Write database `out` from `parts`, each a consecutive key range after the one before: their entries in key
    order, one data file. ValueError when a part's key does not follow the one before or their types differ."""
    out = Path(out)
    types = {Path(f"{p}.dbtype").read_bytes() for p in parts}
    if len(types) != 1:
        raise ValueError(f"{out}: the parts are of {len(types)} database types")
    data, index = out.with_name(f".{out.name}.join-{os.getpid()}"), out.with_name(f".{out.name}.join-{os.getpid()}.index")
    try:
        last, off = None, 0
        with open(data, "wb") as d, open(index, "w") as ix:
            for p in parts:
                for k, e in db_entries(p):
                    if last is not None and k <= last:
                        raise ValueError(f"{p}: key {k} does not follow key {last} of the part before; the parts are "
                                         "not consecutive key ranges in order")
                    d.write(e)
                    ix.write(f"{k}\t{off}\t{len(e)}\n")
                    off, last = off + len(e), k
        _clear(out.parent, out.name)
        os.replace(data, out)
        os.replace(index, Path(f"{out}.index"))
        Path(f"{out}.dbtype").write_bytes(types.pop())
    finally:
        data.unlink(missing_ok=True)
        index.unlink(missing_ok=True)


def check_prefilter_log(text: str, where: str, splits: int = 1) -> None:
    """ValueError unless the prefilter log `text` says `Process prefiltering step 1 of 1` and no other step: with
    `--split 0` MMseqs2 picks its own split from the memory it sees, and a target split changes results (B-37
    design §3: 3,081 of 78,316 entries). With `splits` N > 1 (the plan's fixed target split of NR50 step 0, card
    B-97, DEC-116): exactly `step 1 of N` to `step N of N`, each once and in order; any other split is refused."""
    steps = re.findall(r"Process prefiltering step (\d+) of (\d+)", text)
    said = ['step %s of %s' % s for s in steps] or 'no step'
    if splits == 1:
        if steps != [("1", "1")]:
            raise ValueError(f"{where}: its prefilter log must say `{PREFILTER_ONE_STEP}` once, but says {said}: "
                             "MMseqs2 split the search by its own memory estimate, which changes results when it "
                             "splits the target; refused")
        return
    if steps != [(str(k), str(splits)) for k in range(1, splits + 1)]:
        raise ValueError(f"{where}: its prefilter log must say `Process prefiltering step 1 of {splits}` to "
                         f"`step {splits} of {splits}`, each once and in order (the plan's fixed target split, "
                         f"--split {splits} --split-mode 0, card B-97, DEC-116), but says {said}: another split "
                         "changes results; refused")


# --- the cut ------------------------------------------------------------------------------------------------


def cut(rows: Callable[[], Iterable[tuple[int, int]]], est_cpu_min: float, *, part_cpu_min: float | None = None,
        overhead_cpu_min: float = 0.0, parts: int | None = None) -> list[dict]:
    """A per-query call's parts: consecutive ranges of `rows()` (key, units: residues or entry bytes; strictly
    increasing keys, read twice), each part the keys whose units before them fall in its share of the total, so
    the parts are about equal in work (a key larger than a share moves the next cut on, but every part gets at
    least one key). Their number is `parts` when given (forced), else the least that keeps
    each part's estimate, its share of `est_cpu_min` plus `overhead_cpu_min` (what every part pays whatever its
    size), within `part_cpu_min`; never more than the keys. A pure function of the rows and these numbers. Each
    part: first and last key, keys, units, and its estimate `cpu_min`. No rows: one empty part."""
    n = total = 0
    last = None
    for k, u in rows():
        if last is not None and k <= last:
            raise ValueError(f"key {k} after {last}: the keys are not in strictly increasing order")
        last, n, total = k, n + 1, total + u
    if parts is not None:
        if isinstance(parts, bool) or not isinstance(parts, int) or parts < 1:
            raise ValueError(f"parts {parts!r}: must be a positive integer")
        want = parts
    else:
        if part_cpu_min is None or part_cpu_min <= 0:
            raise ValueError(f"part_cpu_min {part_cpu_min!r}: must be positive (or give parts)")
        room = part_cpu_min - overhead_cpu_min
        if room <= 0:
            raise ValueError(f"the per-part overhead of {overhead_cpu_min:.3f} CPU-minutes alone fills the part budget "
                             f"of {part_cpu_min:.3f}: no number of parts fits it")
        want = math.ceil(est_cpu_min / room)
    if not n:
        return [{"first": None, "last": None, "keys": 0, "units": 0, "cpu_min": round(est_cpu_min + overhead_cpu_min, 6)}]
    m = max(1, min(want, n))
    out: list[dict] = []
    cum = prev = 0
    for i, (k, u) in enumerate(rows()):
        p = min(m - 1, cum * m // total) if total else min(m - 1, i * m // n)
        # every part gets a key: no part is passed over, and the keys left can fill the parts left
        p = 0 if i == 0 else min(prev + 1, max(p, prev, m - (n - i)))
        prev = p
        if not out or out[-1]["p"] != p:
            out.append({"p": p, "first": k, "last": k, "keys": 0, "units": 0})
        cur = out[-1]
        cur["last"], cur["keys"], cur["units"] = k, cur["keys"] + 1, cur["units"] + u
        cum += u
    for d in out:
        del d["p"]
        share = d["units"] / total if total else d["keys"] / n
        d["cpu_min"] = round(est_cpu_min * share + overhead_cpu_min, 6)
    return out


# --- records and the work directory ----------------------------------------------------------------------------


def plan_dir(release: str) -> str:
    """The root-relative directory of the release's `cluster_plan` records."""
    return f"{PLAN_DIR}/release={release}"


def _rel(release: str, name: str) -> str:
    return f"{plan_dir(release)}/{name}.json"


def _json_bytes(doc: dict) -> bytes:
    return json.dumps(doc, sort_keys=True, indent=1).encode() + b"\n"


def _find(root: Path, out: Path | None, rel: str) -> Path | None:
    """`rel` in the root, else in `out` (written by a direct call into another output root)."""
    for base in [Path(root)] + ([] if out is None else [Path(out)]):
        if (base / rel).is_file():
            return base / rel
    return None


def _record_raw(root: Path, release: str, name: str, out: Path | None = None) -> bytes | None:
    p = _find(root, out, _rel(release, name))
    return None if p is None else p.read_bytes()


def read_record(root: Path, release: str, name: str, out: Path | None = None) -> dict | None:
    """Step `name`'s published record (from the root, else from `out`), or None."""
    raw = _record_raw(root, release, name, out)
    return None if raw is None else json.loads(raw)


def _write_record(root: Path, out: Path, release: str, name: str, doc: dict) -> None:
    rel = _rel(release, name)
    for base in dict.fromkeys([Path(root).resolve(), Path(out).resolve()]):
        if (base / rel).exists():
            raise FileExistsError(f"{base / rel}: the record of {name} is written once; refusing to overwrite")
    path = Path(out) / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp-{os.getpid()}")
    tmp.write_bytes(_json_bytes(doc))
    os.replace(tmp, path)


def _table_dirs(release: str) -> list[str]:
    return [f"l2/cluster_member/release={release}", f"l2/cluster_member_aln/release={release}",
            f"l2/member_cluster/release={release}", ledger.release_path("", release, "cluster").parent.as_posix()]


_INPUT_KEYS_V1 = ("format", "release", "stages", "gene_call_version", "mmseqs2", "files", "cut")
_INPUT_KEYS = (*_INPUT_KEYS_V1, "method")


def _format_1(plan_: dict) -> bool:
    """A plan record of `PLAN_FORMAT == 1` (before card B-71): cascade, no `'method'`, and its cut records without
    the DEC-77 `createindex` estimate (card R-02)."""
    return plan_.get("format") == 1


def _plan_input_dict(plan_: dict) -> dict:
    """The input fields of `plan_` used to hash its work directory (`PLAN_FORMAT == 1` has no `'method'`)."""
    keys = _INPUT_KEYS_V1 if _format_1(plan_) else _INPUT_KEYS
    return {k: plan_[k] for k in keys}


def _work_dir(tmp: Path, root: Path, inputs: dict) -> Path:
    key = hashlib.sha256(f"{Path(root).resolve()}\n".encode() + _json_bytes(inputs)).hexdigest()[:16]
    return Path(tmp) / WORK_DIR / f"{inputs['release']}-{key}"


def work_dir(tmp: Path, root: Path, release: str, out: Path | None = None) -> Path:
    """The release's MMseqs2 work directory under the scratch directory `tmp`: named by the root and the plan's
    inputs, so the work of another plan, release or root never mixes in."""
    plan_ = read_record(root, release, PLAN_STEP, out)
    if plan_ is None:
        raise FileNotFoundError(f"release {release}: no plan of clustering in parts ({_rel(release, PLAN_STEP)}); "
                                "write it with bio-box release cluster plan")
    return _work_dir(tmp, root, _plan_input_dict(plan_))


def _mm(w: Path, log: Path, argv: Sequence[str], threads: int | None) -> None:
    """One MMseqs2 module call in the work directory at `-v 3`, its output appended to `log`."""
    exe = shutil.which("mmseqs")
    if exe is None:
        raise FileNotFoundError("mmseqs not on PATH")
    cmd = [exe, *argv, "-v", "3", *(["--threads", str(threads)] if threads is not None else [])]
    with open(log, "a") as fh:
        fh.write("### " + shlex.join(cmd[1:]) + "\n")
        fh.flush()
        subprocess.run(cmd, check=True, cwd=w, stdout=fh, stderr=subprocess.STDOUT)


def _make_db(root: Path, w: Path, plan_: dict) -> tuple[int, dict[str, str]]:
    """The plan's work: the proteins of its files as FASTA sorted by protein_uid (`_write_fasta`, as `run`) and
    `createdb` (as `run`), into the work directory; the FASTA is removed after. Returns the proteins and the
    outputs' digests."""
    groups = []
    for group in plan_["files"]:
        paths = []
        for f in group:
            p = catalog.resolve_stage_file(Path(root), f["path"])
            if p.stat().st_size != f["bytes"]:
                raise ValueError(f"{p}: {p.stat().st_size} bytes, the plan of release {plan_['release']} lists "
                                 f"{f['bytes']}")
            paths.append(p)
        groups.append(paths)
    for rel in ("db", "db_h"):
        _clear(w, rel)
    (w / "logs").mkdir(parents=True, exist_ok=True)
    n = _write_fasta(groups, w / "in.faa", w / "prot.parquet")
    log = w / "logs" / f"{PLAN_STEP}.log"
    log.write_text("")
    _mm(w, log, ("createdb", "in.faa", "db", "--dbtype", "1", "--shuffle", "0", "--write-lookup", "1"), None)
    (w / "in.faa").unlink()
    return n, {p: _digest(w / p) for p in ("db", "db_h", "prot.parquet")}


def _plan_cut(parts: int | None, part_cpu_min: float | None, one_process_cpu_min_max: float | None,
              rebuild_cpu_min: float | None, finish_buckets: int | None = None,
              nr50_prefilter_split: bool = False) -> dict:
    """The plan's `cut` (`plan`): ValueError for a bad value. The optional keys are written only when given, so a
    plan without them is the plan of before card B-45 (and B-78b's `finish_buckets`, B-97's `nr50_prefilter_split`),
    byte for byte."""
    if not isinstance(nr50_prefilter_split, bool):
        raise ValueError(f"nr50_prefilter_split {nr50_prefilter_split!r}: must be true or false")
    if (parts is None) == (part_cpu_min is None):
        raise ValueError("give exactly one of parts (a forced count) and part_cpu_min (the budget of a part)")
    if parts is not None and (isinstance(parts, bool) or not isinstance(parts, int) or parts < 1):
        raise ValueError(f"parts {parts!r}: must be a positive integer")
    if part_cpu_min is not None and not part_cpu_min > 0:
        raise ValueError(f"part_cpu_min {part_cpu_min!r}: must be positive")
    doc: dict = {"parts": parts} if parts is not None else {"part_cpu_min": part_cpu_min}
    for key, v in (("one_process_cpu_min_max", one_process_cpu_min_max), ("rebuild_cpu_min", rebuild_cpu_min)):
        if v is None:
            continue
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) or v < 0:
            raise ValueError(f"{key} {v!r}: must be a finite number of CPU-minutes, at least 0")
        doc[key] = float(v)
    if finish_buckets is not None:  # card B-78b: written only when given, so a plan without it is byte for byte as before
        if isinstance(finish_buckets, bool) or not isinstance(finish_buckets, int) or not \
                1 <= finish_buckets <= FINISH_MAX_BUCKETS:
            raise ValueError(f"finish_buckets {finish_buckets!r}: must be an integer from 1 to {FINISH_MAX_BUCKETS}")
        doc["finish_buckets"] = finish_buckets
    if nr50_prefilter_split:  # card B-97 (DEC-116 (2)): written only when given; N is set at NR50 step 0's cut
        doc[NR50_SPLIT_KEY] = True
    return doc


def plan_inputs(root: Path, release: str, gene_call_version: str, stages: list[str], cut_: dict, *,
                mode: str = DEFAULT_CLUSTERING_MODE) -> dict:
    """The plan record's inputs (`_INPUT_KEYS`) for `release` over `stages` with the cut `cut_` (`cut_of`) and
    clustering mode `mode` (`CLUSTERING_MODES`, card B-71): the `protein_seq` files of the stages by path and size,
    the MMseqs2 version, the format. Reads no file's content (card B-49 compares them before any work);
    FileNotFoundError for a stage without `protein_seq` files."""
    _check_mode(mode)
    root = Path(root)
    files = _protein_files(root, gene_call_version, stages)
    return {"format": PLAN_FORMAT, "release": release, "stages": list(stages), "gene_call_version": gene_call_version,
            "mmseqs2": provenance.tool_versions("mmseqs2")["mmseqs2"],
            "files": [[{"path": catalog.root_rel_path(root, p), "bytes": p.stat().st_size} for p in g] for g in files],
            "cut": cut_, "method": mode}


def plan(root: Path, release: str, gene_call_version: str, stages: list[str], tmp: Path, *,
         parts: int | None = None, part_cpu_min: float | None = None, one_process_cpu_min_max: float | None = None,
         rebuild_cpu_min: float | None = None, out: Path | None = None, mode: str = DEFAULT_CLUSTERING_MODE,
         finish_buckets: int | None = None, nr50_prefilter_split: bool = False) -> dict:
    """Step `cluster.plan`: the release's proteins (the `protein_seq` files of `stages`, card B-25) into the MMseqs2
    database of a fresh work directory, and the plan record under `out` (default `root`): the files, the MMseqs2
    version, the cut (`parts`, a forced count, or `part_cpu_min`, the CPU-minutes a part may be estimated at), the
    clustering method (`mode`, card B-71), the protein count, the release's estimate in one process and the outputs'
    digests. Refuses when the release's cluster tables or the plan exist in `root` or `out`.

    Card B-45 (DEC-29), both recorded in the plan's `cut` when given, so every cut is a function of the plan:
    `one_process_cpu_min_max`, the cap under which a call that cannot be split (`_cut_doc`) runs as one process
    (build-stage gives the profile's `cluster_cpu_min_max`; without it such a call is refused); `rebuild_cpu_min`
    (tests and trials) forces the estimate of a prefilter part's own k-mer table to that many CPU-minutes. The result
    shows which calls may run as one process and why (`one_process_outlook`). `finish_buckets` (card B-78b; tests and
    trials, recorded in the `cut` when given): the bucket count of each level's finish, else `finish_buckets`'s rule.
    `nr50_prefilter_split` (card B-97, DEC-116 (2); recorded in the `cut` when true): NR50 step 0, when it runs as one
    process (DEC-29), takes the fixed target split its cut sets from its target residues (`prefilter_split`)."""
    _check_mode(mode)
    root = Path(root)
    out_root = root if out is None else Path(out)
    if tmp is None:
        raise ValueError("clustering in parts needs a scratch directory (--tmp)")
    ledger.check_scratch(tmp, root, out_root)
    cut_ = _plan_cut(parts, part_cpu_min, one_process_cpu_min_max, rebuild_cpu_min, finish_buckets,
                     nr50_prefilter_split)
    stages = catalog.check_stages(stages)
    catalog.verify_release_def(root, release, stages)
    ledger.refuse_written(root, out_root, _table_dirs(release), f"clustering of release {release}")
    if _find(root, out, _rel(release, PLAN_STEP)) is not None:
        raise FileExistsError(f"{_rel(release, PLAN_STEP)}: the plan of release {release} is written once")
    inputs = plan_inputs(root, release, gene_call_version, stages, cut_, mode=mode)
    w = _work_dir(tmp, root, inputs)
    if w.exists():
        shutil.rmtree(w)  # an earlier attempt of this plan that left no record
    w.mkdir(parents=True)
    n, outputs = _make_db(root, w, inputs)
    if not n:
        raise FileNotFoundError(f"release {release}: no proteins in stages {stages}")
    from biobox.stage import cluster_cpu_min  # the release's estimate in one process (card B-36)

    doc = {**inputs, "proteins": n, "release_cpu_min": round(cluster_cpu_min(n), 6), "outputs": outputs}
    _write_record(root, out_root, release, PLAN_STEP, doc)
    _keep_digests(w, PLAN_STEP, outputs)  # card B-80
    return {"proteins": n, "release_cpu_min": doc["release_cpu_min"], "cut": doc["cut"], "method": mode,
            "one_process": one_process_outlook(n, doc["cut"], mode=mode)}


@dataclass(frozen=True)
class _Ctx:
    root: Path
    out: Path | None
    release: str
    plan: dict
    plan_sha256: str
    w: Path
    threads: int
    shared_index: bool = True  # False (tests only): every prefilter part builds its table, as before card B-43


def _ctx(root: Path, release: str, tmp: Path, out: Path | None, threads: int, shared_index: bool = True) -> _Ctx:
    raw = _record_raw(root, release, PLAN_STEP, out)
    if raw is None:
        raise FileNotFoundError(f"release {release}: no plan of clustering in parts; run {PLAN_STEP} first")
    p = json.loads(raw)
    plan_method(p)  # validate method on load (format 1 defaults to cascade)
    have = provenance.tool_versions("mmseqs2")["mmseqs2"]
    if have != p["mmseqs2"]:
        raise ValueError(f"release {release}: MMseqs2 is {have}, the plan was made with {p['mmseqs2']}; a build "
                         "is made with one version")
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError(f"threads {threads!r}: give the thread count explicitly (at least 1)")
    ledger.check_scratch(tmp, root, out)
    w = _work_dir(tmp, root, _plan_input_dict(p))
    return _Ctx(Path(root), None if out is None else Path(out), release, p, hashlib.sha256(raw).hexdigest(), w, threads,
                shared_index)


def _producers(mode: str = DEFAULT_CLUSTERING_MODE) -> dict[str, str]:
    """Which step writes each path of the work directory."""
    out = {p: PLAN_STEP for p in ("db", "db_h", "prot.parquet")}
    for c in calls(mode):
        out[c.output] = c.name
        if c.order_file:
            out[c.order_file] = c.name
    return out


def _input_digests(ctx: _Ctx, paths: Iterable[str]) -> dict[str, str]:
    """The digests of `paths` as their producers' records hold them (no input is read again)."""
    prods, got = _producers(plan_method(ctx.plan)), {}
    for p in paths:
        rec = read_record(ctx.root, ctx.release, prods[p], ctx.out)
        if rec is None or p not in rec.get("outputs", {}):
            raise FileNotFoundError(f"release {ctx.release}: {p} has no record yet; run {prods[p]} first")
        got[p] = rec["outputs"][p]
    return got


def _outputs(w: Path, paths: Iterable[str]) -> dict[str, str]:
    got = {}
    for p in paths:
        d = _digest(w / p)
        if d is None:
            raise FileNotFoundError(f"{w / p}: the step wrote no such database or file")
        got[p] = d
    return got


def call_cpu_min(name: str, proteins: int, units: int, *, targets: int | None = None) -> float:
    """The estimate of per-query call `name`'s own work, CPU-minutes, over `units` (residues of the queries for a
    prefilter, entry bytes for the others) at `targets` surviving sequences in the call's target/input database
    (falling back to `proteins / CALL_N0` when `targets` is None, e.g. for pre-cut projections): the model above
    `CALL_FIT`, without the per-part overhead (`part_overhead_cpu_min`)."""
    rate, growth = CALL_FIT[name]
    scale = (proteins / CALL_N0) if targets is None else (targets / CALL_T0[name])
    return rate * 1e-9 * units * scale ** growth


def _legacy_call_cpu_min(name: str, proteins: int, units: int) -> float:
    """Pre-B-54 (card C-22) release-protein-scaled estimate, used only by `_source_problem` to keep published
    releases (`rM.2`, `r26.11.1`) reusable under card B-49."""
    rate, growth = _LEGACY_CALL_FIT[name]
    return rate * 1e-9 * units * (proteins / CALL_N0) ** growth


def kmermatcher_cpu_min(sequences: int, threads: int = 18) -> float:
    """The estimate of `cluster.nr*.00.kmermatcher` in CPU-minutes over `sequences` input sequences at `threads`
    MMseqs2 threads (card B-54, DEC-53): flat per-sequence rate up to `KMERMATCHER_THREAD_KNEE` (32) threads,
    rising linearly above 32 threads."""
    factor = 1.0 + KMERMATCHER_OVERHEAD_PER_THREAD_ABOVE_32 * max(0, threads - KMERMATCHER_THREAD_KNEE)
    return KMERMATCHER_CPU_MIN_PER_10M * (sequences / 1e7) * factor


def _cut_doc(ctx: _Ctx, c: Call) -> dict:
    src = c.positional[PER_QUERY[c.module]]
    seq = c.module == "prefilter"

    def rows() -> Iterator[tuple[int, int]]:
        for k, _, n in index_rows(ctx.w / src):
            yield k, (max(0, n - 2) if seq else n)  # a sequence entry is its residues, a newline and a NUL

    n_keys, total_units = 0, 0
    for _, u in rows():
        n_keys += 1
        total_units += u
    plan_cut = ctx.plan["cut"]
    kw = {k: plan_cut[k] for k in ("parts", "part_cpu_min") if k in plan_cut}  # how `cut` cuts
    shared = seq and c.shares_index and ctx.shared_index
    overhead, targets = 0.0, 0
    if seq:  # every part builds the k-mer index of the whole target, or loads the shared one
        with open(ctx.w / f"{c.positional[1]}.index", "rb") as fh:
            targets = sum(1 for line in fh if line.strip())
        overhead = part_overhead_cpu_min(c, targets, True) if shared else _rebuild_cpu_min(plan_cut, c, targets)
    est = call_cpu_min(c.name, ctx.plan["proteins"], total_units, targets=targets if seq else n_keys)
    budget = plan_cut.get("part_cpu_min")
    units = "residues" if seq else "entry_bytes"
    if seq and not shared and budget is not None and overhead >= budget:
        doc = _one_process_doc(c, plan_cut, rows, src, units, est, overhead, targets, budget)
        if plan_cut.get(NR50_SPLIT_KEY) and c.name == NR50_STEP0:  # card B-97: its query is its target
            if src != c.positional[1]:
                raise ValueError(f"{c.name}: its query {src} is not its target {c.positional[1]}")
            doc["prefilter_split"] = prefilter_split_doc(total_units)
        return doc
    got = cut(rows, est, overhead_cpu_min=overhead, **kw)
    if shared and len(got) == 1:
        # no shared index is made for one part (below): it builds its own table, and is one part only if that fits
        # the budget; else it is two, which share the index (card C-22)
        rebuilt = _rebuild_cpu_min(plan_cut, c, targets)
        if budget is None or est + rebuilt <= budget:
            overhead = rebuilt
            got = cut(rows, est, overhead_cpu_min=rebuilt, **kw)
        else:
            got = cut(rows, est, overhead_cpu_min=overhead, parts=2)
    doc = {"split": src, "units": units, "cpu_min": round(est, 6), "overhead_cpu_min": round(overhead, 6),
           "parts": got}
    if seq and c.shares_index and ctx.shared_index and len(got) > 1:
        doc["index_cpu_min"] = round(index_cpu_min(targets), 6)
        if _format_1(ctx.plan):
            # PLAN_FORMAT 1: the cut record and refusal of that format, as before card B-71, so a format-1 clustering
            # whose scratch is lost is made again to its records (`redo`, card R-02)
            if budget is not None and doc["index_cpu_min"] > budget:
                raise ValueError(f"{c.name}: the shared index of its {targets:,} targets is estimated at "
                                 f"{doc['index_cpu_min']:,.1f} CPU-minutes in one process, over the part budget of "
                                 f"{budget:g} (and every part building the table itself would cost more); refused")
            return doc
        sens = _opt(c.argv, "-s")
        ci_est = createindex_cpu_min(total_units, targets, sens)
        doc["createindex_cpu_min"] = round(ci_est, 6)
        if budget is not None and ci_est > budget:
            why = (f"{c.name}.cut: the shared index of its {targets:,} targets ({total_units:,} residues, -s {sens}) "
                   f"is estimated at {ci_est:,.3f} CPU-minutes in one process, over the part budget of {budget:g} "
                   "(and every part building the table itself would cost more)")
            cap = plan_cut.get("one_process_cpu_min_max")
            if cap is None:
                raise ValueError(f"{why}. {DEC77} runs such a createindex step under the profile's "
                                 "cluster_cpu_min_max (build-stage gives it to the plan as "
                                 "--one-process-cpu-min-max), and this plan has none; refused")
            if ci_est > cap:
                raise ValueError(f"{why}, over the one-process cap of {cap:g} ({DEC77}, the profile's "
                                 "cluster_cpu_min_max); refused")
            doc["one_process"] = {"decision": DEC77, "cpu_min": round(ci_est, 6), "cpu_min_max": cap, "why": why}
    return doc


def part_dir(c: Call) -> str:
    """The work directory's directory of call `c`'s parts (and its shared index), removed after its join."""
    return f"parts/{c.name}"


def index_path(c: Call) -> str:
    """The shared index of call `c`'s target, the target of its parts (card B-43)."""
    return f"{part_dir(c)}/target.idx"


def index_argv(c: Call) -> tuple[str, ...]:
    """`createindex` of call `c`'s target (linked in as `<part dir>/target`) with the call's own k-mer table
    settings; ValueError for a call that does not share an index."""
    if not c.shares_index:
        raise ValueError(f"{c.name}: not a call whose parts search a shared index (INDEX_SETTINGS)")
    d = part_dir(c)
    return ("createindex", f"{d}/target", f"{d}/index-tmp", *(x for f in _INDEX_FLAGS for x in (f, _opt(c.argv, f))),
            *_INDEX_OWN)


def part_overhead_cpu_min(c: Call, targets: int, shared: bool = True) -> float:
    """What every part of prefilter call `c` pays whatever its size, at `targets` targets: the load of the shared
    index where the call has one (`shared`), else building the target's k-mer table itself."""
    rate = PREFILTER_INDEX_LOAD_CPU_S_PER_TARGET if shared and c.shares_index else PREFILTER_INDEX_CPU_S_PER_TARGET
    return rate * targets / 60


def index_cpu_min(targets: int) -> float:
    """The linear B-43 estimate of one `createindex` process over `targets` targets."""
    return CREATEINDEX_CPU_S_PER_TARGET * targets / 60


def createindex_cpu_min(residues: int, targets: int, sensitivity: str = "2") -> float:
    """Estimated CPU-minutes for one shared-index `mmseqs createindex` `.cut` step (card B-68 / B-71)."""
    if residues <= 0 or targets <= 0:
        return 0.0
    s = str(sensitivity)
    rate = CREATEINDEX_RATE_BY_SENS.get(s)
    if rate is None:
        try:
            s_val = float(s)
            rate = CREATEINDEX_RATE_BY_SENS["2"] * (s_val / 2.0) if s_val > 0 else CREATEINDEX_RATE_BY_SENS["2"]
        except ValueError:
            rate = CREATEINDEX_RATE_BY_SENS["2"]
    return rate * 1e-9 * residues * (targets / CREATEINDEX_T0) ** CREATEINDEX_GROWTH


def cut_createindex_estimate(root: Path, release: str, c: Call, tmp: Path, out: Path | None = None) -> float | None:
    """For `stage.py` before launching `<call>.cut` on a shared-index prefilter: if the plan uses `part_cpu_min` and
    `createindex_cpu_min` over `c`'s target in scratch exceeds `part_cpu_min`, return that estimate (so `stage.py` can
    check `cluster_cpu_min_max` and pass `budget_reason="exempt: DEC-77"`); else None. None for a plan of
    `PLAN_FORMAT == 1`, whose cut has no such exemption (card R-02)."""
    if not c.shares_index:
        return None
    plan_ = read_record(root, release, PLAN_STEP, out)
    if plan_ is None or _format_1(plan_):
        return None
    budget = plan_["cut"].get("part_cpu_min")
    if budget is None:
        return None
    w = _work_dir(tmp, root, _plan_input_dict(plan_))
    target = c.positional[1]
    if not Path(f"{w / target}.index").is_file():
        return None
    targets, total_units = 0, 0
    for _, _, n in index_rows(w / target):
        targets += 1
        total_units += max(0, n - 2)
    est = createindex_cpu_min(total_units, targets, _opt(c.argv, "-s"))
    return est if est > budget else None


# --- one process for a call that cannot be split (card B-45, DEC-29; card B-71, DEC-77) --------------------------
#
# A prefilter whose parts cannot share an index (`--diag-score 0`: the NR90 step and NR50 step 0, card B-44) has every
# part rebuild the k-mer table of the whole target. Once that table alone reaches the part budget no number of parts
# fits it. DEC-29: such a call runs unsplit, as the workflow runs it (its own table, the workflow's own
# `--add-self-matches 0`, the query database being the target), when the plan holds a one-process cap (the profile's
# `cluster_cpu_min_max`, which build-stage passes to the plan), and is refused when its estimate (work plus table) is
# over that cap; without the cap it is refused as before card B-45. build-stage checks the estimate against the
# profile again before the call's launch and runs it with the run-step reason `exempt: DEC-29`.
# DEC-77 extends the same `cluster_cpu_min_max` cap to shared-index `createindex` (`.cut` steps estimated above
# `part_cpu_min`), with reason `exempt: DEC-77`.

DEC29 = "DEC-29"
DEC77 = "DEC-77"


def _rebuild_cpu_min(plan_cut: dict, c: Call, targets: int) -> float:
    """What a part of prefilter call `c` pays to build the k-mer table of its `targets` targets itself: the plan's
    forced `rebuild_cpu_min` (tests and trials), else the measured rate (`part_overhead_cpu_min`, not shared)."""
    forced = plan_cut.get("rebuild_cpu_min")
    return part_overhead_cpu_min(c, targets, False) if forced is None else float(forced)


def _one_process_doc(c: Call, plan_cut: dict, rows: Callable[[], Iterable[tuple[int, int]]], src: str, units: str,
                     est: float, table: float, targets: int, budget: float) -> dict:
    """The cut record of call `c`, whose part's own table (`table` CPU-minutes) alone fills the part budget: one part
    under the plan's one-process cap, its `one_process` saying why and its estimate; else a ValueError (above the cap,
    or no cap: the refusal of before card B-45, naming DEC-29)."""
    why = (f"{c.name}: the per-part overhead of {table:.3f} CPU-minutes alone fills the part budget of {budget:.3f}: "
           f"no number of parts fits it (each part would rebuild the k-mer table of all {targets:,} targets: the call "
           "has no shared index, card B-44)")
    cap = plan_cut.get("one_process_cpu_min_max")
    if cap is None:
        raise ValueError(f"{why}. {DEC29} runs such a call as one process only under the profile's "
                         "cluster_cpu_min_max (build-stage gives it to the plan as --one-process-cpu-min-max), and this "
                         "plan has none; refused")
    one = est + table
    if one > cap:
        raise ValueError(f"{why}. As one process ({DEC29}) it is estimated at {one:,.3f} CPU-minutes (its work "
                         f"{est:,.3f} and its own table {table:,.3f}), over the one-process cap of {cap:g} (the "
                         "profile's cluster_cpu_min_max); refused")
    return {"split": src, "units": units, "cpu_min": round(est, 6), "overhead_cpu_min": round(table, 6),
            "parts": cut(rows, est, overhead_cpu_min=table, parts=1),
            "one_process": {"decision": DEC29, "cpu_min": round(one, 6), "cpu_min_max": cap, "why": why}}


# --- NR50 step 0's fixed target split (card B-97, DEC-116 (2); planning/design/B-92_nr50_prefilter_memory.md) ------
#
# With the plan's `nr50_prefilter_split` (build-stage `--nr50-prefilter-split`), NR50 step 0 (`NR50_STEP0`, `-s 1
# --diag-score 0`), when its cut runs it as one process (DEC-29), runs `--split N --split-mode 0` instead of today's
# `--split 0 --split-mode 2` (`--split-memory-limit 0` kept, as B-92's probe ran it). N is set at that cut from the
# call's target residues alone (`prefilter_split`), never from the host, the threads or the profile, and recorded in
# the cut record (`prefilter_split`); the call (and a resume, and a redo) runs the recorded N (`call_argv`), and its log
# must say exactly `step 1 of N` to `step N of N` (`check_prefilter_log`). A fixed N gives byte-identical files at any
# thread count (B-92 §2.1, measured; tests/r2/test_b97_prefilter_split_mmseqs.py). N is never in `params_hash`, so a
# cluster whose member set does not move keeps its uid; NR50 membership moves against the unsplit search by B-92 §2.2's
# amounts. Without the plan's key every record and argv is as before the card.
#
# The ladder: N is the smallest power of two from 2 whose projected peak at 18 threads (the train's `--threads`, which
# this call keeps, card B-91b), `U x (q + (1 - q) / N)`, is at most `PREFILTER_SPLIT_PEAK_GB_MAX`:
# - `U = PREFILTER_SPLIT_BYTES_PER_RESIDUE x residues`, the unsplit peak, in proportion to the target's residues. The
#   release records in hand with both the peak and the residues of this call (card B-97b; the rule: the larger rate,
#   on the safe side, since a larger rate chooses a larger N, never a smaller one):
#   - r26.11.2: 39.57 GB (rates.json, peak RSS, 18 threads, wilkcomp02, measured) over 4,633,835,937 residues and
#     16,085,986 targets (its cut record, planning/measurements/2026-11-21_b64_cluster_factors.md, measured):
#     8.539 B per residue (*derived*). The larger: the anchor.
#   - r26.12.1: 212.5 GB (its run record, peak RSS, 18 threads, OCI BM.Optimized3.36, 2026-12-10, measured; DEC-115)
#     over 31,809,611,959 residues (its cut record, measured): 6.680 B per residue (*derived*), recorded beside it.
#   The rate falls as releases grow (DEC-115: the peak as G^0.797), as the two points show; the chain's `nr50_peak`
#   gate (scripts/oci/r26122_pipeline.sh) writes both points' figures.
# - `q = 0.37`, the share of the call's variable memory a target split does not cut (B-92 §2.3, *derived*: a least-
#   squares fit `q + s/N` of the 1,000,000-protein runs at N = 2, 4, 8, within 4.4% of every point).
# - `PREFILTER_SPLIT_PEAK_GB_MAX = 380` GB (1e9 B): the note's headroom under the `460G` scope of BM.Optimized3.36
#   (DEC-116; the card's proposal, *estimate* of a safe margin for the rest of the process tree).
# - At most `PREFILTER_SPLIT_MAX = 8`, the largest N B-92's probe measured; above it no N is chosen and the cut is
#   refused: the call then needs query parts as well (B-92 §3(a), §6.3), a later card.
# Thresholds (*derived*, `380e9 / (8.539 x (0.37 + 0.63/N))`): N = 2 up to 64.96 G target residues, 4 up to 84.36 G,
# 8 up to 99.16 G; refused above (planning/measurements/2026-12-11_b97_prefilter_split.md).

NR50_STEP0 = "cluster.nr50.11.prefilter"
NR50_SPLIT_KEY = "nr50_prefilter_split"  # the plan's `cut` key (build-stage `--nr50-prefilter-split`)
DEC116 = "DEC-116"
PREFILTER_SPLIT_BYTES_PER_RESIDUE_R26112 = 39.57e9 / 4_633_835_937  # r26.11.2's call, 18 threads: 8.539 (above)
PREFILTER_SPLIT_BYTES_PER_RESIDUE_R26121 = 212.5e9 / 31_809_611_959  # r26.12.1's call, 18 threads: 6.680 (above)
PREFILTER_SPLIT_BYTES_PER_RESIDUE = max(PREFILTER_SPLIT_BYTES_PER_RESIDUE_R26112,
                                        PREFILTER_SPLIT_BYTES_PER_RESIDUE_R26121)  # card B-97b: the larger
PREFILTER_SPLIT_THREADS = 18
PREFILTER_SPLIT_Q = 0.37
PREFILTER_SPLIT_PEAK_GB_MAX = 380.0
PREFILTER_SPLIT_MAX = 8


def prefilter_split_peak_gb(residues: int, n: int) -> float:
    """The projected peak, GB, of NR50 step 0 over `residues` target residues at `PREFILTER_SPLIT_THREADS` threads with
    a target split of `n` (the note's fit, above)."""
    u = PREFILTER_SPLIT_BYTES_PER_RESIDUE * residues
    return u * (PREFILTER_SPLIT_Q + (1 - PREFILTER_SPLIT_Q) / n) / 1e9


def prefilter_split(residues: int) -> int:
    """N of NR50 step 0's fixed target split at `residues` target residues: the smallest power of two from 2 whose
    projected peak (`prefilter_split_peak_gb`) is at most `PREFILTER_SPLIT_PEAK_GB_MAX`; ValueError above
    `PREFILTER_SPLIT_MAX`. A pure function of the residues."""
    if isinstance(residues, bool) or not isinstance(residues, int) or residues < 0:
        raise ValueError(f"residues {residues!r}: must be a whole number, at least 0")
    n = 2
    while n <= PREFILTER_SPLIT_MAX:
        if prefilter_split_peak_gb(residues, n) <= PREFILTER_SPLIT_PEAK_GB_MAX:
            return n
        n *= 2
    raise ValueError(f"{NR50_STEP0}: at {residues:,} target residues no split up to {PREFILTER_SPLIT_MAX} keeps its "
                     f"projected peak at {PREFILTER_SPLIT_THREADS} threads within {PREFILTER_SPLIT_PEAK_GB_MAX:g} GB "
                     f"({prefilter_split_peak_gb(residues, PREFILTER_SPLIT_MAX):,.1f} GB at {PREFILTER_SPLIT_MAX}; "
                     f"card B-97, {DEC116}): the call needs query parts as well "
                     "(planning/design/B-92_nr50_prefilter_memory.md §3(a), §6.3), a later card; refused")


def prefilter_split_doc(residues: int) -> dict:
    """The cut record's `prefilter_split` of NR50 step 0 over `residues` target residues (`prefilter_split`)."""
    n = prefilter_split(residues)
    return {"decision": DEC116, "n": n, "target_residues": residues, "threads": PREFILTER_SPLIT_THREADS,
            "peak_gb": round(prefilter_split_peak_gb(residues, n), 3), "peak_gb_max": PREFILTER_SPLIT_PEAK_GB_MAX}


def prefilter_splits(cut_doc: dict | None) -> int:
    """N of the fixed target split a call's cut record sets (card B-97); 1 without one."""
    return 1 if not cut_doc or "prefilter_split" not in cut_doc else int(cut_doc["prefilter_split"]["n"])


def call_argv(c: Call, cut_doc: dict | None = None) -> tuple[str, ...]:
    """The argv call `c` runs whole: its own (`c.argv`), or with the fixed target split of its cut record `cut_doc`,
    `--split N --split-mode 0` (card B-97); nothing else changes."""
    n = prefilter_splits(cut_doc)
    if n == 1:
        return c.argv
    if c.module != "prefilter":
        raise ValueError(f"{c.name}: a target split is a prefilter's")
    a = list(c.argv)
    a[a.index("--split") + 1] = str(n)
    a[a.index("--split-mode") + 1] = "0"
    return tuple(a)


def one_process_outlook(proteins: int, plan_cut: dict, *, mode: str = DEFAULT_CLUSTERING_MODE) -> dict:
    """What `release cluster plan` shows of DEC-29 for a plan's `cut` over `proteins` proteins: the calls whose parts
    rebuild their table (the prefilters that cannot share an index), for each the targets from which a part's table
    alone fills the part budget (`from_targets`; 0 when the table is forced over it, None when it never is) and
    whether this release can reach it (`possible`: a call's targets are a subset of the release's proteins). Which
    calls do run as one process is known at their cuts (each cut record's `one_process`). A forced count is never
    DEC-29's case."""
    budget = plan_cut.get("part_cpu_min")
    cap = plan_cut.get("one_process_cpu_min_max")
    calls_ = {}
    if budget is not None:
        forced = plan_cut.get("rebuild_cpu_min")
        if forced is None:
            start = math.ceil(budget * 60 / PREFILTER_INDEX_CPU_S_PER_TARGET)
        else:
            start = 0 if forced >= budget else None
        for c in calls(mode):
            if c.module == "prefilter" and not c.shares_index:
                calls_[c.name] = {"from_targets": start, "possible": start is not None and proteins >= start}
    why = (f"each part of these prefilters rebuilds the k-mer table of its whole target (MMseqs2 cannot share an index "
           f"with --diag-score 0, card B-44); from `from_targets` targets that table alone fills the part budget, and "
           f"the call then runs as one process ({DEC29}) "
           + (f"if its estimate (work plus table) is at most {cap:g} CPU-minutes" if cap is not None else
              "only under the profile's cluster_cpu_min_max, which this plan does not have: it is refused"))
    return {"calls": calls_, "cpu_min_max": cap, "why": why}


def one_process_calls(root: Path, release: str, out: Path | None = None) -> list[tuple[str, float]]:
    """(call, its one-process estimate) of every published cut that runs its call as one process (DEC-29) and whose
    call is not yet done (no record of its own), in call order: what build-stage checks against the profile's cap
    before it launches anything."""
    plan_ = read_record(root, release, PLAN_STEP, out)
    mode = plan_method(plan_) if plan_ is not None else DEFAULT_CLUSTERING_MODE
    got = []
    for c in calls(mode):
        if c.module == "prefilter":
            rec = read_record(root, release, f"{c.name}.cut", out)
            if (rec is not None and "one_process" in rec and rec["one_process"].get("decision") == DEC29
                    and read_record(root, release, c.name, out) is None):
                got.append((c.name, rec["one_process"]["cpu_min"]))
    return got


def _make_index(ctx: _Ctx, c: Call, log: Path, target_digest: str) -> dict:
    """The shared index of call `c`'s target (whose recorded digest is `target_digest`): the target linked in under
    the part directory (`createsubdb` of all its keys, so no module finds an index beside the target itself), then
    `index_argv`. Returns the cut record's `index` (`index_doc`)."""
    d, target = part_dir(c), c.positional[1]
    (ctx.w / d).mkdir(parents=True, exist_ok=True)
    with open(ctx.w / d / "target.ids", "w") as fh:
        for key, _, _ in index_rows(ctx.w / target):
            fh.write(f"{key}\n")
    for rel in (f"{d}/target", index_path(c)):
        _clear(ctx.w, rel)
    _mm(ctx.w, log, ("createsubdb", f"{d}/target.ids", target, f"{d}/target", "--subdb-mode", "1"), None)
    scratch = ctx.w / d / "index-tmp"
    shutil.rmtree(scratch, ignore_errors=True)
    scratch.mkdir()
    argv = index_argv(c)
    try:
        _mm(ctx.w, log, argv, ctx.threads)
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
    if not Path(ctx.w / f"{index_path(c)}.dbtype").is_file():
        raise FileNotFoundError(f"{ctx.w / index_path(c)}: createindex wrote no index")
    return {"index": index_doc(c, target_digest)}


def index_doc(c: Call, target_digest: str) -> dict:
    """The cut record's account of call `c`'s shared index: where it is, how it is made, from what, and `id`, a
    sha256 over those. Not a digest of its bytes: MMseqs2 18.8cc5c writes another index each time from the same
    target at one thread (measured, B-37 design §7); the parts' outputs, which are the same each time, are the
    check (a part made again over a new index must reproduce its record)."""
    doc = {"path": index_path(c), "argv": list(index_argv(c)), "target": {c.positional[1]: target_digest}}
    return {**doc, "id": hashlib.sha256(_json_bytes(doc)).hexdigest()}


def _run_call(ctx: _Ctx, c: Call, log: Path, name: str,
              cut_doc: dict | None = None) -> tuple[list[str], dict[str, str]]:
    """Call `c` whole, as the workflow made it (with the fixed target split of its cut record `cut_doc`, card B-97:
    `call_argv`); its argv and its outputs' digests."""
    argv = call_argv(c, cut_doc)
    _clear(ctx.w, c.output)
    _mm(ctx.w, log, argv, None if c.module in UNTHREADED else ctx.threads)
    if c.module == "prefilter":
        check_prefilter_log(log.read_text(), name, prefilter_splits(cut_doc))
    paths = [c.output] + ([f"{c.output}_h"] if Path(ctx.w / f"{c.output}_h.dbtype").is_file() else [])
    if c.order_file:  # linclust.sh: awk '{ print $1 }' pre_clust.index > order_redundancy
        order = ctx.w / c.order_file
        tmp = order.with_name(f".{order.name}.tmp-{os.getpid()}")
        with open(ctx.w / f"{c.output}.index") as src, open(tmp, "w") as dst:
            for line in src:
                dst.write(line.split(None, 1)[0] + "\n" if line.strip() else "\n")
        os.replace(tmp, order)
        paths.append(c.order_file)
    return list(argv), _outputs(ctx.w, paths)


def _part_argv(c: Call, k: int, cut_doc: dict, self_matches: bool = True) -> tuple[list[str], str, str]:
    """(argv, its query sub-database, its output) of part `k` of call `c` cut by `cut_doc`: the call's argv over the
    part's keys into `parts/<call>/out-<k>`, a prefilter part asking for the self hit (`self_matches`) and searching
    its call's shared index when the cut built one."""
    pos, rel = PER_QUERY[c.module], part_dir(c)
    pin, pout = f"{rel}/in-{k:05d}", f"{rel}/out-{k:05d}"
    argv = list(c.argv)
    argv[1 + pos], argv[1 + c.out_index] = pin, pout
    if "index" in cut_doc:
        argv[2] = index_path(c)  # the target: the index itself, else prefilter builds the table again
    if c.module == "prefilter" and self_matches:
        i = argv.index("--add-self-matches")
        argv[i + 1] = "1"
    return argv, pin, pout


def _run_part(ctx: _Ctx, c: Call, k: int, cut_doc: dict, log: Path, name: str,
              self_matches: bool) -> tuple[list[str], dict[str, str]]:
    """Part `k` of call `c`: its keys of the split input as a sub-database (linked for a sequence database, copied
    for a result database, as the B-37 replay made them), the module over it with the other databases whole (a
    prefilter part asking for the self hit, and searching its call's shared index when the cut built one), into
    `parts/<call>/out-<k>`."""
    pos = PER_QUERY[c.module]
    src, p = c.positional[pos], cut_doc["parts"][k]
    rel = part_dir(c)
    (ctx.w / rel).mkdir(parents=True, exist_ok=True)
    ids_path = ctx.w / rel / f"ids-{k:05d}"
    n = 0
    with open(ids_path, "w") as fh:
        for key, _, _ in index_rows(ctx.w / src):
            if p["first"] <= key <= p["last"]:
                fh.write(f"{key}\n")
                n += 1
    if n != p["keys"]:
        raise ValueError(f"{name}: {n} keys of {src} in {p['first']}..{p['last']}, its cut lists {p['keys']}")
    argv, pin, pout = _part_argv(c, k, cut_doc, self_matches)
    _clear(ctx.w, pin)
    _clear(ctx.w, pout)
    _mm(ctx.w, log, ("createsubdb", f"{rel}/ids-{k:05d}", src, pin, "--subdb-mode",
                     "1" if c.module == "prefilter" else "0"), None)
    if "index" in cut_doc and not Path(ctx.w / f"{index_path(c)}.dbtype").is_file():
        raise FileNotFoundError(f"{name}: the shared index {ctx.w / index_path(c)} is missing; make it again with "
                                f"{c.name}.cut (bio-box release cluster redo)")
    _mm(ctx.w, log, argv, ctx.threads)
    if c.module == "prefilter":
        check_prefilter_log(log.read_text(), name)
    return argv, _outputs(ctx.w, [pout])


def _finish_level_inputs(level: str) -> tuple[str, ...]:
    return ("db", "db_h", "prot.parquet", _LEVEL_CLU[level], f"aln_{level}")


def _finish_level_outputs(level: str) -> tuple[str, ...]:
    return (f"finish/{level}/cluster_member.parquet",
            f"finish/{level}/cluster_member_aln.parquet",
            f"finish/{level}/member_cluster.parquet")


def _execute_finish_level(ctx: _Ctx, name: str, limit: str = DUCK_MEMORY_LIMIT) -> dict:
    """Run one level-split finish step (`cluster.finish.nr90` or `cluster.finish.nr50`, card B-72)."""
    level = _FINISH_LEVEL_MAP[name]
    mode = plan_method(ctx.plan)
    inputs = _input_digests(ctx, _finish_level_inputs(level))
    for p, d in inputs.items():
        if _digest(ctx.w / p) != d:
            raise ValueError(f"{ctx.w / p}: missing or not its record's ({_producers(mode)[p]}); make it again with "
                             "bio-box release cluster redo (build-stage does this itself)")
    f = ctx.w / "finish"
    f.mkdir(parents=True, exist_ok=True)
    mm = MMseqs(ctx.w, ctx.threads)
    try:
        n_clusters, n_aligned = _prepare_level(mm, ctx.w, f, level, limit, member_align=False)
    finally:
        mm.log.close()
    return {
        "format": ctx.plan.get("format", PLAN_FORMAT),
        "release": ctx.release,
        "step": name,
        "plan_sha256": ctx.plan_sha256,
        "module": "finish",
        "level": level,
        "clusters": n_clusters,
        "aligned": n_aligned,
        "inputs": inputs,
        "outputs": _outputs(ctx.w, _finish_level_outputs(level)),
    }


# --- the finish of a level in parts (card B-78b) -------------------------------------------------------------------
#
# `_prepare_level` is one process: at `r26.11.4` (245.08 M proteins) `cluster.finish.nr90` took 232.80 and
# `cluster.finish.nr50` 211.45 CPU-minutes (measured, wilkcomp02, `STATUS.md`), so above about 250 M proteins a level
# passes the part budget. With `K > 1` buckets (`finish_buckets`, a function of the plan) a level is these steps:
#
#   cluster.finish.<level>.tsv              the level's clustering copied in key order (`createsubdb` of all its
#                                           keys: one data file, entries in key order), `createtsv` of the copy on one
#                                           thread, the rows counted by the representative's top 16 bits and cut into
#                                           `K` ranges of about equal rows (`rep_los`), then into `K` Parquet files by
#                                           those ranges
#   cluster.finish.<level>.aln              the same for the member alignment (`convertalis`), by the alignment query
#                                           (the representative) and the tsv step's ranges; the tsv and aln steps are
#                                           the only processes that open the protein database, one after the other
#   cluster.finish.<level>.reps.part-<k>    bucket `k`'s representatives: each cluster's uid (`_cluster_members`) and
#                                           each member's picked alignment (`_pick_alignments`), so this part writes
#                                           `cluster_member_aln`'s bucket `k` (sorted by rep_uid) and the member rows,
#                                           twice: sorted by the bucket of the cluster uid and by that of the member
#   cluster.finish.<level>.tables.part-<k>  `cluster_member`'s bucket `k` (by cluster uid) and `member_cluster`'s (by
#                                           member uid) from every phase-1 part's rows of bucket `k`, and the check that
#                                           every protein of the bucket is a member once
#   cluster.finish.<level>                  the files of every bucket, checked against the parts' records
#
# A bucket is a range of uids. Phase 2's are `k = int(uid[:8]) * K >> 64` (`uid_bucket`; member and cluster uids are
# BLAKE3 digests, so its buckets are about equal). Phase 1's are not: MMseqs2 breaks a tie in length by the key, which
# follows the uid, so representatives lie at low uids (on the 100x synthetic store, 84,578 of 85,400 NR90 rows fell in
# the first of three equal ranges, measured); the tsv step counts the rows by the top 16 bits of the representative and
# cuts `K` ranges of about equal rows (`balanced_los`, recorded as `rep_los`). Either way each table's buckets, each
# sorted by the table's sort key, follow one another in that
# key's order (the cluster uid leads `cluster_member`'s key, the member uid `member_cluster`'s, the representative
# `cluster_member_aln`'s, and each key is unique within a level), and the files streamed bucket after bucket are the
# rows of the one-process finish in its order: `_publish_prepared` writes the same bytes. The pick is the same: a
# member's alignment lines whose query is its representative are all in the representative's bucket, as are all the
# members of a cluster. Each part reads only its own bucket's rows (the phase-1 member rows are sorted by bucket, so
# DuckDB reads only the row groups of bucket `k` by their statistics), so its work is about 1/K of the level's.
# `convertalis` and `createtsv` write rows in the order of their database's data files (with more than one thread,
# also in another order each run), and a redo of the member alignment writes its data files another way: measured on
# the micro-S0 fixture, the tsv step's files were not reproduced after `cluster.nr90.members` was made again. So the
# tsv step reads copies in key order on one thread, and its files hold the rows in key order: a redo reproduces them.
# An alignment that found nothing carries an uninitialized fident (card B-70); the tsv files write 0, as the table does.
# Every step records its outputs' digests; the MMseqs2 databases it reads are taken at their producers' records, as a
# part of a per-query call takes them (`lost` checks them when a build resumes). The parts open no MMseqs2 database, so
# they hold DuckDB's capped buffers and one cluster's members only, and many can run at once.
# `K == 1` is the level's one step of before this card, record for record.

FINISH_PHASES = ("reps", "tables")
FINISH_MAX_BUCKETS = 1024
_FINISH_TABLES = ("cluster_member", "cluster_member_aln", "member_cluster")
_FINISH_NAME = re.compile(r"cluster\.finish\.(?P<level>nr90|nr50)"
                          r"(?:\.(?P<pre>tsv|aln)|\.(?P<phase>reps|tables)\.part-(?P<k>\d{5}))?")
_BUCKET_FLUSH_ROWS = 1 << 17  # rows a tsv bucket file collects before it writes them (one row group)
_HEX_LUT = np.full(256, 255, dtype=np.uint64)
for _i, _c in enumerate(b"0123456789abcdef"):
    _HEX_LUT[_c] = _i
for _i, _c in enumerate(b"ABCDEF"):
    _HEX_LUT[_c] = 10 + _i

# The estimate of each step (CPU-minutes; `finish_step_cpu_min`): a constant `o` (the process's start, its imports,
# DuckDB's connection) and a rate `s` per million of the rows the step handles (every row of the level for the tsv,
# aln and last steps, about 1/K of them for a part), fitted on the synthetic stores of tests/r2/test_b78b_finish_parts.py
# (micro-S0's proteins copied 100 and 1,000 times: 85,400 and 854,000 proteins; each step in a process of its own;
# measured, wilkcomp02, 2026-12-03, `pod_pytest.sh` of that file and of a fit at 1,000 copies, 1, 3 and 8 buckets).
# (o, s) by least squares over the mean CPU of each phase's parts at each size and bucket count (two runs), and for
# the steps run whole through the two sizes (*derived* from those measurements). The level took 0.571 CPU-min per
# million rows on the synthetic stores and 0.950 (NR90) and 0.863 (NR50) at r26.11.4's 245.08 M proteins (measured
# above), so above the larger store every rate is multiplied by `(rows / 854,000) ** g`, `g` the level's exponent
# through those two points (*derived*: ln(0.950 / 0.571) / ln(245.08 M / 854,000) = 0.090 for NR90, 0.073 for NR50).
# That growth comes from the level's sorts; the tsv and aln steps only stream, and get it too (on the safe side). The
# one-process level is then r26.11.4's measured CPU at 245.08 M proteins. At ~1 Tbp (1.023 G proteins, *derived*:
# 1.1 Tbp at 0.93 M distinct proteins per Gbp) this gives each level 3 buckets, NR90's parts at most 206 CPU-min and its
# aln step 174; at r26.12.1's ~412 M proteins, 2 buckets (*derived*, `finish_buckets` at the 240 CPU-min part budget).
FINISH_SYN_PROTEINS = 854_000
FINISH_ANCHOR_PROTEINS = 245_080_000
FINISH_LEVEL_CPU_MIN_PER_M = {"nr90": 232.80 / 245.08, "nr50": 211.45 / 245.08}  # at the anchor (r26.11.4, measured)
FINISH_LEVEL_FIT = (0.0292, 0.571)  # (o, s) of the one-process level on the synthetic stores
FINISH_STEP_FIT = {"tsv": (0.0211, 0.0640), "aln": (0.0241, 0.0901), "reps": (0.0270, 0.3526),
                   "tables": (0.0260, 0.1293), "gather": (0.024, 0.003)}


def _finish_growth(level: str) -> float:
    """The exponent `g` of a level's rate per row (the comment above `FINISH_SYN_PROTEINS`)."""
    return math.log(FINISH_LEVEL_CPU_MIN_PER_M[level] / FINISH_LEVEL_FIT[1]) / \
        math.log(FINISH_ANCHOR_PROTEINS / FINISH_SYN_PROTEINS)


def finish_step(level: str) -> str:
    return f"cluster.finish.{level}"


def finish_tsv_step(level: str) -> str:
    return f"{finish_step(level)}.tsv"


def finish_aln_step(level: str) -> str:
    return f"{finish_step(level)}.aln"


def finish_part_step(level: str, phase: str, k: int) -> str:
    return part_name(f"{finish_step(level)}.{phase}", k)


def finish_steps(level: str, buckets: int) -> list[str]:
    """The steps of level `level`'s finish in `buckets` buckets, in order (one step when `buckets` is 1)."""
    if buckets == 1:
        return [finish_step(level)]
    return [finish_tsv_step(level), finish_aln_step(level),
            *(finish_part_step(level, ph, k) for ph in FINISH_PHASES for k in range(buckets)),
            finish_step(level)]


def _tsv_file(level: str, kind: str, k: int) -> str:
    return f"finish/{level}/in/{kind}-{k:05d}.parquet"


def _mem_file(level: str, key: str, k: int) -> str:
    return f"finish/{level}/mem/{key}-{k:05d}.parquet"


def _out_file(level: str, tbl: str, k: int) -> str:
    return f"finish/{level}/out/{tbl}/b-{k:05d}.parquet"


def finish_outputs(name: str, buckets: int) -> list[str]:
    """The work directory's files that finish step `name` writes when its level has `buckets` buckets."""
    m = _FINISH_NAME.fullmatch(name)
    if m is None:
        raise ValueError(f"{name}: not a step of a level's finish")
    level = m["level"]
    if m["pre"]:
        return [_tsv_file(level, "clu" if m["pre"] == "tsv" else "aln", k) for k in range(buckets)]
    if m["phase"] == "reps":
        k = int(m["k"])
        return [_mem_file(level, "c", k), _mem_file(level, "m", k), _out_file(level, "cluster_member_aln", k)]
    if m["phase"] == "tables":
        k = int(m["k"])
        return [_out_file(level, "cluster_member", k), _out_file(level, "member_cluster", k)]
    if buckets == 1:
        return list(_finish_level_outputs(level))
    return [_out_file(level, tbl, k) for tbl in _FINISH_TABLES for k in range(buckets)]


def _level_files(w: Path, level: str, buckets: int) -> dict[str, list[Path]]:
    """Each table's files of a level's finish, in bucket order, for `_publish_prepared`."""
    if buckets == 1:
        return {tbl: [Path(w) / f"finish/{level}/{tbl}.parquet"] for tbl in _FINISH_TABLES}
    return {tbl: [Path(w) / _out_file(level, tbl, k) for k in range(buckets)] for tbl in _FINISH_TABLES}


def bucket_los(buckets: int) -> list[int]:
    """The first 64-bit prefix of each of `buckets` buckets: bucket `b` holds the uids whose first 8 bytes `x` have
    `x * buckets >> 64 == b`, from `ceil(b * 2^64 / buckets)`."""
    if isinstance(buckets, bool) or not isinstance(buckets, int) or buckets < 1:
        raise ValueError(f"buckets {buckets!r}: must be a positive integer")
    return [-(-b * (1 << 64) // buckets) for b in range(buckets)]


def uid_bucket(uid: bytes | str, los: Sequence[int]) -> int:
    """The bucket of a uid (16 bytes, or their hex) among the buckets starting at `los` (`bucket_los`)."""
    x = int(uid[:16], 16) if isinstance(uid, str) else int.from_bytes(uid[:8], "big")
    return bisect.bisect_right(los, x) - 1


def _hex_buckets(col: pa.Array | pa.ChunkedArray, los: np.ndarray) -> np.ndarray:
    """The bucket of every uid of a string column of hex uids, vectorized (as `uid_bucket`)."""
    if isinstance(col, pa.ChunkedArray):
        col = col.combine_chunks()
    n = len(col)
    if n == 0:
        return np.zeros(0, dtype=np.int32)
    if col.null_count:
        raise ValueError("a uid column holds a null")
    off_t = np.int64 if pa.types.is_large_string(col.type) else np.int32
    bufs = col.buffers()
    offs = np.frombuffer(bufs[1], dtype=off_t, count=n + 1, offset=col.offset * np.dtype(off_t).itemsize).astype(np.int64)
    if np.any(np.diff(offs) < 16):
        raise ValueError("a uid shorter than 16 hex digits")
    mat = np.frombuffer(bufs[2], dtype=np.uint8)[offs[:-1, None] + np.arange(16)]
    d = _HEX_LUT[mat]
    if np.any(d == 255):
        raise ValueError("a uid that is not hex")
    v = np.zeros(n, dtype=np.uint64)
    for i in range(16):
        v = (v << np.uint64(4)) | d[:, i]
    return (np.searchsorted(los, v, side="right") - 1).astype(np.int32)


def finish_step_cpu_min(name: str, proteins: int, buckets: int) -> float:
    """The estimate of finish step `name` (CPU-minutes) for a release of `proteins` proteins whose level has `buckets`
    buckets (the constants above `finish_step`)."""
    m = _FINISH_NAME.fullmatch(name)
    if m is None:
        raise ValueError(f"{name}: not a step of a level's finish")
    if m["pre"]:
        (o, rate), rows = FINISH_STEP_FIT[m["pre"]], proteins
    elif m["phase"]:
        (o, rate), rows = FINISH_STEP_FIT[m["phase"]], proteins / buckets
    elif buckets == 1:
        (o, rate), rows = FINISH_LEVEL_FIT, proteins
    else:
        (o, rate), rows = FINISH_STEP_FIT["gather"], proteins
    return o + rate * max(1.0, rows / FINISH_SYN_PROTEINS) ** _finish_growth(m["level"]) * rows / 1e6


def finish_buckets(plan_: dict, level: str) -> int:
    """The bucket count of level `level`'s finish, a function of the plan record `plan_`: its cut's `finish_buckets`
    when forced; 1 when the cut forces a part count (tests and trials) or the level fits the part budget in one
    process; else the least count from 2 whose every step fits the budget (`finish_step_cpu_min`). ValueError, naming
    card B-78b, when no count up to `FINISH_MAX_BUCKETS` fits it (the tsv step, which reads every row, does not
    shrink with the count)."""
    cut_ = plan_["cut"]
    if "finish_buckets" in cut_:
        return int(cut_["finish_buckets"])
    budget = cut_.get("part_cpu_min")
    if budget is None:
        return 1
    n = plan_["proteins"]
    if finish_step_cpu_min(finish_step(level), n, 1) <= budget:
        return 1
    if budget < max(o for o, _ in (FINISH_LEVEL_FIT, *FINISH_STEP_FIT.values())):
        # a budget below one process's own start (tests and trials that force a tiny part budget): no count fits it,
        # and parts would only add starts; the level runs as one step, as before card B-78b
        return 1
    fixed = max(finish_step_cpu_min(x, n, 2) for x in (finish_tsv_step(level), finish_aln_step(level),
                                                        finish_step(level)))
    if fixed <= budget:
        for k in range(2, FINISH_MAX_BUCKETS + 1):
            if all(finish_step_cpu_min(finish_part_step(level, ph, 0), n, k) <= budget for ph in FINISH_PHASES):
                return k
    raise ValueError(f"cluster.finish.{level}: no bucket count up to {FINISH_MAX_BUCKETS} keeps every step of the "
                     f"level's finish within the part budget of {budget:g} CPU-minutes at {n:,} proteins (card B-78b; "
                     f"its tsv and aln steps are estimated at {finish_step_cpu_min(finish_tsv_step(level), n, 2):,.1f} "
                     f"and {finish_step_cpu_min(finish_aln_step(level), n, 2):,.1f}); refused")


def _finish_k(root: Path, release: str, level: str, out: Path | None, plan_: dict | None) -> int:
    rec = read_record(root, release, finish_step(level), out)
    if rec is not None:  # a published level keeps the count it was finished with
        return int(rec.get("buckets", 1))
    if plan_ is None:
        raise FileNotFoundError(f"release {release}: no plan of clustering in parts ({_rel(release, PLAN_STEP)})")
    return finish_buckets(plan_, level)


def finish_k(root: Path, release: str, level: str, out: Path | None = None) -> int:
    """The bucket count of the release's level `level`: its published finish's, else `finish_buckets` of its plan."""
    return _finish_k(root, release, level, out, read_record(root, release, PLAN_STEP, out))


def finish_names(root: Path, release: str, out: Path | None = None) -> list[str]:
    """The finish steps of the release with a record, NR90's then NR50's, each level's in step order."""
    plan_ = read_record(root, release, PLAN_STEP, out)
    names = []
    for level in ("nr90", "nr50"):
        try:
            k = _finish_k(root, release, level, out, plan_)
        except (FileNotFoundError, ValueError):
            k = 1
        names += [n for n in finish_steps(level, k) if read_record(root, release, n, out) is not None]
    return names


def _finish_doc(ctx: _Ctx, name: str, level: str, buckets: int) -> dict:
    return {"format": ctx.plan.get("format", PLAN_FORMAT), "release": ctx.release, "step": name,
            "plan_sha256": ctx.plan_sha256, "module": "finish", "level": level, "buckets": buckets}


def _fresh(w: Path, paths: Iterable[str]) -> None:
    for p in paths:
        (w / p).parent.mkdir(parents=True, exist_ok=True)
        (w / p).unlink(missing_ok=True)


def _tsv_to_buckets(src: Path, dsts: list[Path], columns: dict[str, pa.DataType], key: str, los: np.ndarray,
                    line_numbers: bool = False) -> list[int]:
    """`_tsv_to_parquet` into one file per bucket of column `key` (`dsts[k]`, every one written, empty or not): each
    block's rows split by bucket in their order (a stable sort), a bucket's rows written `_BUCKET_FLUSH_ROWS` at a
    time. An alignment that found nothing (`_EMPTY_ALN`) is written with fident 0. Returns each bucket's rows."""
    per = [0] * len(dsts)
    names = list(columns)
    schema = _schema(**columns, **({"ln": pa.int64()} if line_numbers else {}))
    writers = [pq.ParquetWriter(d, schema, compression="zstd", compression_level=1) for d in dsts]
    bufs: list[list[pa.RecordBatch]] = [[] for _ in dsts]
    held = [0] * len(dsts)

    def flush(j: int) -> None:
        if held[j]:
            writers[j].write_table(pa.Table.from_batches(bufs[j], schema=schema), row_group_size=held[j])
            bufs[j].clear()
            held[j] = 0

    n = 0
    try:
        if Path(src).stat().st_size == 0:
            return per
        reader = pacsv.open_csv(src, read_options=pacsv.ReadOptions(column_names=names, use_threads=False,
                                                                      block_size=_CSV_BLOCK),
                                parse_options=pacsv.ParseOptions(delimiter="\t", quote_char=False, escape_char=False),
                                convert_options=pacsv.ConvertOptions(column_types=columns, null_values=[],
                                                                     strings_can_be_null=False))
        for b in reader:
            cols = [b.column(c) for c in names]
            if "fident" in columns:
                empty = pc.or_(pc.or_(pc.less_equal(b.column("alnlen"), 0), pc.equal(b.column("cigar"), "0M")),
                               pc.or_(pc.less_equal(b.column("qstart"), 0), pc.less_equal(b.column("tstart"), 0)))
                cols[names.index("fident")] = pc.if_else(empty, pa.scalar(0.0, pa.float64()), b.column("fident"))
            if line_numbers:
                cols.append(pa.array(np.arange(n, n + b.num_rows, dtype=np.int64)))
            n += b.num_rows
            batch = pa.RecordBatch.from_arrays(cols, schema=schema)
            bk = _hex_buckets(b.column(key), los)
            order = np.argsort(bk, kind="stable")
            counts = np.bincount(bk, minlength=len(dsts))
            batch = batch.take(pa.array(order))
            start = 0
            for j, c in enumerate(counts.tolist()):
                if c:
                    bufs[j].append(batch.slice(start, c))
                    held[j] += c
                    per[j] += c
                    start += c
                    if held[j] >= _BUCKET_FLUSH_ROWS:
                        flush(j)
        for j in range(len(dsts)):
            flush(j)
    finally:
        for wr in writers:
            wr.close()
    return per


REP_BINS_BITS = 16  # a representative's bin for the phase-1 bounds: the top 16 bits of its uid


def balanced_los(counts: Sequence[int], buckets: int) -> list[int]:
    """The first 64-bit prefix of each of `buckets` consecutive ranges of the `2^REP_BINS_BITS` bins whose rows are
    `counts` (bin `i` holds the uids whose top bits are `i`): bucket `k` starts at the first bin before which at least
    `k / buckets` of the rows lie, so the buckets hold about equal rows (a bin is never split; a bucket may be empty).
    Bucket 0 starts at 0. A function of the counts alone."""
    c = np.asarray(counts, dtype=np.int64)
    if len(c) != 1 << REP_BINS_BITS:
        raise ValueError(f"{len(c)} bins: there are {1 << REP_BINS_BITS}")
    total = int(c.sum())
    before = np.concatenate(([0], np.cumsum(c)[:-1]))  # rows before each bin
    shift = 64 - REP_BINS_BITS
    los = [0]
    for k in range(1, buckets):
        i = int(np.searchsorted(before * buckets, k * total, side="left"))  # first bin with k/K of the rows before it
        los.append(min(i, (1 << REP_BINS_BITS) - 1) << shift if i < len(c) else (1 << 64) - 1)
    return [max(los[: j + 1]) for j in range(len(los))]


def _rep_bin_counts(src: Path, key: str, names: list[str]) -> np.ndarray:
    """The rows of a TSV (`names` its columns) by the bin (`REP_BINS_BITS`) of its uid column `key`, a block at a
    time."""
    counts = np.zeros(1 << REP_BINS_BITS, dtype=np.int64)
    if Path(src).stat().st_size == 0:
        return counts
    reader = pacsv.open_csv(src, read_options=pacsv.ReadOptions(column_names=names, use_threads=False,
                                                                  block_size=_CSV_BLOCK),
                            parse_options=pacsv.ParseOptions(delimiter="\t", quote_char=False, escape_char=False),
                            convert_options=pacsv.ConvertOptions(include_columns=[key],
                                                                 column_types={key: pa.string()},
                                                                 strings_can_be_null=False))
    bins = np.arange(1 << REP_BINS_BITS, dtype=np.uint64) << np.uint64(64 - REP_BINS_BITS)
    for b in reader:
        counts += np.bincount(_hex_buckets(b.column(key), bins), minlength=len(counts))
    return counts


def _key_order_copy(mm: MMseqs, w: Path, src: str, dst: str) -> None:
    """Database `src` copied to `dst` (both relative to the work directory) with one data file whose entries are in key
    order: `createsubdb` (one thread, `--subdb-mode 0`) of all of `src`'s keys, listed in key order (`index_rows`)."""
    ids = w / f"{dst}.ids"
    index = Path(f"{w / src}.index")
    with open(ids, "w") as fh:
        if _index_sorted(index):  # as MMseqs2 writes it: a block of keys at a time
            for k, _, _ in _index_blocks(index):
                if len(k):
                    fh.write("\n".join(map(str, k.tolist())) + "\n")
        else:
            for k, _, _ in index_rows(w / src):
                fh.write(f"{k}\n")
    _clear(w, dst)
    mm("createsubdb", ids.relative_to(w).as_posix(), src, dst, "--subdb-mode", "0", threaded=False)
    ids.unlink()


def _finish_est(ctx: _Ctx, level: str, buckets: int) -> dict:
    n = ctx.plan["proteins"]
    return {s_.rsplit(".", 1)[0] if ".part-" in s_ else s_: round(finish_step_cpu_min(s_, n, buckets), 6)
            for s_ in (finish_tsv_step(level), finish_aln_step(level),
                       *(finish_part_step(level, ph, 0) for ph in FINISH_PHASES), finish_step(level))}


def _execute_finish_tsv(ctx: _Ctx, name: str, level: str, buckets: int) -> dict:
    """Step `cluster.finish.<level>.tsv` (module comment above `FINISH_PHASES`): the clustering's rows by the ranges of
    representatives it cuts (`rep_los`)."""
    inputs = _input_digests(ctx, ("db", "db_h", _LEVEL_CLU[level]))
    inp = ctx.w / "finish" / level / "in"
    inp.mkdir(parents=True, exist_ok=True)
    _fresh(ctx.w, [*finish_outputs(name, buckets), f"finish/{level}/in/clu.tsv"])  # and a killed attempt's TSV
    rel = inp.relative_to(ctx.w).as_posix()
    mm = MMseqs(ctx.w, 1)  # one thread: see the module comment above `FINISH_PHASES`
    try:
        _key_order_copy(mm, ctx.w, _LEVEL_CLU[level], f"{rel}/clu")
        mm("createtsv", "db", "db", f"{rel}/clu", f"{rel}/clu.tsv")
        _clear(ctx.w, f"{rel}/clu")
        rep_los = balanced_los(_rep_bin_counts(inp / "clu.tsv", "rep", ["rep", "member"]), buckets)
        rows = _tsv_to_buckets(inp / "clu.tsv", [ctx.w / _tsv_file(level, "clu", k) for k in range(buckets)],
                               {"rep": pa.string(), "member": pa.string()}, "rep", np.array(rep_los, dtype=np.uint64))
        (inp / "clu.tsv").unlink()
    finally:
        mm.log.close()
    return {**_finish_doc(ctx, name, level, buckets), "rep_los": rep_los, "rows": rows,
            "cpu_min": _finish_est(ctx, level, buckets), "inputs": inputs,
            "outputs": _outputs(ctx.w, finish_outputs(name, buckets))}


def _execute_finish_aln(ctx: _Ctx, name: str, level: str, buckets: int) -> dict:
    """Step `cluster.finish.<level>.aln` (module comment above `FINISH_PHASES`): the member alignment's rows by the
    tsv step's ranges of representatives."""
    tsv = read_record(ctx.root, ctx.release, finish_tsv_step(level), ctx.out)
    if tsv is None:
        raise FileNotFoundError(f"{name}: {finish_tsv_step(level)} has no record; run it first")
    inputs = _input_digests(ctx, ("db", "db_h", f"aln_{level}"))
    inp = ctx.w / "finish" / level / "in"
    inp.mkdir(parents=True, exist_ok=True)
    _fresh(ctx.w, [*finish_outputs(name, buckets), f"finish/{level}/in/aln.tsv"])  # and a killed attempt's TSV
    rel = inp.relative_to(ctx.w).as_posix()
    mm = MMseqs(ctx.w, 1)  # one thread: see the module comment above `FINISH_PHASES`
    try:
        _key_order_copy(mm, ctx.w, f"aln_{level}", f"{rel}/aln")
        mm("convertalis", "db", "db", f"{rel}/aln", f"{rel}/aln.tsv", "--format-output", _ALN_FORMAT)
        _clear(ctx.w, f"{rel}/aln")
        rows = _tsv_to_buckets(inp / "aln.tsv", [ctx.w / _tsv_file(level, "aln", k) for k in range(buckets)],
                               _ALN_COLUMNS, "query", np.array(tsv["rep_los"], dtype=np.uint64), line_numbers=True)
        (inp / "aln.tsv").unlink()
    finally:
        mm.log.close()
    return {**_finish_doc(ctx, name, level, buckets), "rep_los": tsv["rep_los"], "rows": rows,
            "inputs": inputs, "outputs": _outputs(ctx.w, finish_outputs(name, buckets))}


def _duck(work: Path, limit: str):
    return duckdb.connect(config={"threads": 1, "memory_limit": io.duck_memory_limit(limit),
                                  "temp_directory": str(work / "duckdb"),
                                  "preserve_insertion_order": True})


def _bucket_members(con, clu: Path, work: Path, level: str, los: list[int], out_c: Path, out_m: Path) -> int:
    """`_cluster_members` over one bucket's member rows `clu` (every member of its representatives): each member with
    its representative, cluster uid and the buckets of the member (`bm`) and of the cluster uid (`bc`), written twice,
    sorted by (bc, member) to `out_c` and by (bm, member) to `out_m`. Returns the clusters."""
    rows = _flat_rows(_sorted(con, f"SELECT rep, member FROM read_parquet({_sql_path(clu)}) ORDER BY rep, member",
                              work / "by_rep.parquet"), key=2)
    mem = work / "mem.parquet"
    out = _Flat(mem, _schema(member=pa.string(), rep=pa.string(), cluster_uid=pa.binary(16), bm=pa.int32(),
                             bc=pa.int32()))
    tail = params_hash(level).encode()
    n, cur, ms = 0, None, []

    def close() -> None:
        h = blake3()
        for m in ms:
            h.update(bytes.fromhex(m))
        h.update(tail)
        cu = h.digest(length=16)
        bc = uid_bucket(cu, los)
        for m in ms:
            out.add(m, cur, cu, uid_bucket(m, los), bc)

    try:
        for r, m in rows:
            if r != cur:
                if ms:
                    close()
                    n += 1
                cur, ms = r, []
            ms.append(m)
        if ms:
            close()
            n += 1
    finally:
        rows.close()
        out.close()
    src = _sql_path(mem)
    _sorted(con, f"SELECT member, rep, cluster_uid, bc FROM read_parquet({src}) ORDER BY bc, member", out_c)
    _sorted(con, f"SELECT member, rep, cluster_uid, bm FROM read_parquet({src}) ORDER BY bm, member", out_m)
    return n


def _bucket_picks(con, clu: Path, aln: Path, work: Path, level: str) -> int:
    """`_pick_alignments` over one bucket (its members, and the alignment lines whose query is one of its
    representatives) into `work / pick.parquet`; returns the members with an alignment. Every protein being a member
    once is checked by the phase-2 parts (`_bucket_tables`); a member twice in this bucket is a RuntimeError here."""
    members = _flat_rows(_sorted(con, f"SELECT member, rep FROM read_parquet({_sql_path(clu)}) ORDER BY member",
                                 work / "by_member.parquet"), key=1)
    lines = _flat_rows(_sorted(con, "SELECT target, ln, query, qstart, qend, tstart, tend, fident, alnlen, cigar "
                                    f"FROM read_parquet({_sql_path(aln)}) ORDER BY target, ln",
                               work / "by_target.parquet"), key=2)
    out = _Flat(work / "pick.parquet", _schema(**_ALN_COLUMNS))
    picked, last = 0, None
    try:
        head = next(lines, None)
        for m, r in members:
            if m == last:
                raise RuntimeError(f"{level}: clustering does not cover every protein once: member {m} is listed "
                                   "twice or is not a protein")
            last = m
            while head is not None and head[0] < m:  # a line whose target is no member of this bucket: passed over
                head = next(lines, None)
            got = False
            while head is not None and head[0] == m:
                if not got and head[2] == r:
                    out.add(head[2], head[0], *head[3:])
                    got = True
                    picked += 1
                head = next(lines, None)
    finally:
        members.close()
        lines.close()
        out.close()
    return picked


def _execute_finish_reps(ctx: _Ctx, name: str, level: str, k: int, buckets: int,
                         limit: str = DUCK_MEMORY_LIMIT) -> dict:
    """Phase-1 part `k` of a level's finish (module comment above `FINISH_PHASES`)."""
    ins = [_tsv_file(level, "clu", k), _tsv_file(level, "aln", k)]
    inputs = {}
    for step_, p in zip((finish_tsv_step(level), finish_aln_step(level)), ins):
        rec = read_record(ctx.root, ctx.release, step_, ctx.out)
        if rec is None:
            raise FileNotFoundError(f"{name}: {step_} has no record; run it first")
        inputs[p] = rec["outputs"][p]
    outs = finish_outputs(name, buckets)
    work = ctx.w / "finish" / level / f"tmp_reps-{k:05d}"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    _fresh(ctx.w, outs)
    con = _duck(work, limit)
    try:
        clusters = _bucket_members(con, ctx.w / ins[0], work, level, bucket_los(buckets), ctx.w / outs[0],
                                   ctx.w / outs[1])
        aligned = _bucket_picks(con, ctx.w / ins[0], ctx.w / ins[1], work, level)
        _write_sorted_parquet(con, _aln_sql(_sql_path(work / "pick.parquet"), level), table("cluster_member_aln"),
                              ctx.w / outs[2])
    finally:
        con.close()
        shutil.rmtree(work, ignore_errors=True)
    return {**_finish_doc(ctx, name, level, buckets), "phase": "reps", "part": k, "clusters": clusters,
            "aligned": aligned, "inputs": inputs, "outputs": _outputs(ctx.w, outs)}


def _bucket_tables(con, w: Path, work: Path, level: str, k: int, buckets: int, out_cm: Path, out_mc: Path) -> int:
    """Phase 2 of bucket `k`: `cluster_member` (cluster uids of bucket `k`) and `member_cluster` (members of bucket
    `k`) from every phase-1 part's member rows, each sorted by its table's key; then every protein of bucket `k`
    (`prot.parquet`, uid order) checked against the members just written (`_pick_alignments`'s check). Returns the
    members."""
    def listing(key: str) -> str:
        return "[" + ", ".join(_sql_path(w / _mem_file(level, key, j)) for j in range(buckets)) + \
            "], hive_partitioning = false"

    _write_sorted_parquet(con, _cm_sql(listing("c"), level, f" WHERE bc = {k}"), table("cluster_member"), out_cm)
    _write_sorted_parquet(con, _mc_sql(listing("m"), level, f" WHERE bm = {k}"), table("member_cluster"), out_mc)
    los = bucket_los(buckets)
    cond = f"uid >= '{los[k]:016x}'" + (f" AND uid < '{los[k + 1]:016x}'" if k + 1 < buckets else "")
    uids = (u for (u,) in _flat_rows(_sorted(con, f"SELECT uid FROM read_parquet({_sql_path(w / 'prot.parquet')}) "
                                                  f"WHERE {cond} ORDER BY uid", work / "prot.parquet"), key=1))

    def members() -> Iterator[bytes]:
        for b in pq.ParquetFile(out_mc).iter_batches(batch_size=SCRATCH_ROWS, columns=["member_uid"]):
            yield from b.column(0).to_pylist()

    n = 0
    for m, u in itertools.zip_longest(members(), uids, fillvalue=None):
        ub = None if u is None else bytes.fromhex(u)
        if m != ub:
            lost_ = m is None or (ub is not None and ub < m)
            raise RuntimeError(f"{level}: clustering does not cover every protein once: "
                               + (f"protein {u} is in no cluster" if lost_ else
                                  f"member {m.hex()} is listed twice or is not a protein"))
        n += 1
    return n


def _execute_finish_tables(ctx: _Ctx, name: str, level: str, k: int, buckets: int,
                           limit: str = DUCK_MEMORY_LIMIT) -> dict:
    """Phase-2 part `k` of a level's finish (module comment above `FINISH_PHASES`)."""
    inputs = {}
    for j in range(buckets):
        rec = read_record(ctx.root, ctx.release, finish_part_step(level, "reps", j), ctx.out)
        if rec is None:
            raise FileNotFoundError(f"{name}: {finish_part_step(level, 'reps', j)} has no record; run it first")
        for p in (_mem_file(level, "c", j), _mem_file(level, "m", j)):
            inputs[p] = rec["outputs"][p]
    outs = finish_outputs(name, buckets)
    work = ctx.w / "finish" / level / f"tmp_tables-{k:05d}"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    _fresh(ctx.w, outs)
    con = _duck(work, limit)
    try:
        members = _bucket_tables(con, ctx.w, work, level, k, buckets, ctx.w / outs[0], ctx.w / outs[1])
    finally:
        con.close()
        shutil.rmtree(work, ignore_errors=True)
    return {**_finish_doc(ctx, name, level, buckets), "phase": "tables", "part": k, "members": members,
            "inputs": inputs, "outputs": _outputs(ctx.w, outs)}


def _execute_finish_gather(ctx: _Ctx, name: str, level: str, buckets: int) -> dict:
    """The last step of a level finished in buckets: every bucket's files, each its part's (by its record)."""
    want: dict[str, str] = {}
    producer: dict[str, str] = {}
    clusters = aligned = 0
    for ph in FINISH_PHASES:
        for j in range(buckets):
            part = finish_part_step(level, ph, j)
            rec = read_record(ctx.root, ctx.release, part, ctx.out)
            if rec is None:
                raise FileNotFoundError(f"{name}: {part} has no record; run it first")
            if ph == "reps":
                clusters, aligned = clusters + rec["clusters"], aligned + rec["aligned"]
            for p, d in rec["outputs"].items():
                if p.startswith(f"finish/{level}/out/"):
                    want[p], producer[p] = d, part
    outs = finish_outputs(name, buckets)
    for p in outs:
        have = _digest(ctx.w / p)
        if have != want[p]:
            raise ValueError(f"{name}: {ctx.w / p} {'is missing' if have is None else 'differs from its record'}; make "
                             f"it again with {producer[p]} (bio-box release cluster redo)")
    return {**_finish_doc(ctx, name, level, buckets), "clusters": clusters, "aligned": aligned,
            "inputs": {p: want[p] for p in outs}, "outputs": {p: want[p] for p in outs}}


def _execute_finish(ctx: _Ctx, name: str, m: re.Match) -> dict:
    level = m["level"]
    buckets = _finish_k(ctx.root, ctx.release, level, ctx.out, ctx.plan)
    if (m["pre"] or m["phase"]) and buckets < 2:
        raise ValueError(f"{name}: level {level} of release {ctx.release} is finished in one step "
                         f"({finish_step(level)}), not in buckets")
    if m["pre"]:
        run_pre = _execute_finish_tsv if m["pre"] == "tsv" else _execute_finish_aln
        return run_pre(ctx, name, level, buckets)
    if m["phase"]:
        k = int(m["k"])
        if not 0 <= k < buckets:
            raise ValueError(f"{name}: level {level} is finished in {buckets} buckets")
        run_ = _execute_finish_reps if m["phase"] == "reps" else _execute_finish_tables
        return run_(ctx, name, level, k, buckets)
    if buckets == 1:
        return _execute_finish_level(ctx, name)
    return _execute_finish_gather(ctx, name, level, buckets)


def _execute(ctx: _Ctx, name: str, self_matches: bool = True) -> dict:
    """Do step `name` in the work directory; return its record."""
    fm = _FINISH_NAME.fullmatch(name)
    if fm is not None:
        return _execute_finish(ctx, name, fm)
    c, kind, k = _parse(name, plan_method(ctx.plan))
    (ctx.w / "logs").mkdir(parents=True, exist_ok=True)
    log = ctx.w / "logs" / f"{name}.log"
    log.write_text("")
    doc = {"format": ctx.plan.get("format", PLAN_FORMAT), "release": ctx.release, "step": name,
           "plan_sha256": ctx.plan_sha256, "module": c.module}
    if kind == "cut":
        src = c.positional[PER_QUERY[c.module]]
        doc = {**doc, "inputs": _input_digests(ctx, dict.fromkeys([src, *c.positional[1:2]] if c.module == "prefilter"
                                                                  else [src])), **_cut_doc(ctx, c)}
        if "index_cpu_min" in doc:  # a call that shares an index, in more than one part: its index, once
            doc |= _make_index(ctx, c, log, doc["inputs"][c.positional[1]])
        return doc
    cut_doc = read_record(ctx.root, ctx.release, f"{c.name}.cut", ctx.out) if c.split else None
    if c.split and cut_doc is None:
        raise FileNotFoundError(f"{name}: {c.name}.cut has no record; run it first")
    if kind == "part":
        if not 0 <= k < len(cut_doc["parts"]) or len(cut_doc["parts"]) < 2:
            raise ValueError(f"{name}: {c.name} is cut into {len(cut_doc['parts'])} part(s)")
        argv, outputs = _run_part(ctx, c, k, cut_doc, log, name, self_matches)
        p = cut_doc["parts"][k]
        inputs = _input_digests(ctx, c.inputs)
        if "index" in cut_doc:
            inputs[index_path(c)] = cut_doc["index"]["id"]
        return {**doc, "part": k, "first": p["first"], "last": p["last"], "keys": p["keys"], "argv": argv,
                "inputs": inputs, "outputs": outputs}
    if c.split and len(cut_doc["parts"]) > 1:  # the join of the parts, under the call's own name
        rel, n = part_dir(c), len(cut_doc["parts"])
        inputs = {}
        for j in range(n):
            rec = read_record(ctx.root, ctx.release, part_name(c.name, j), ctx.out)
            pout = f"{rel}/out-{j:05d}"
            if rec is None:
                raise FileNotFoundError(f"{name}: {part_name(c.name, j)} has no record; run it first")
            have = _digest(ctx.w / pout)
            if have != rec["outputs"][pout]:
                raise ValueError(f"{name}: {ctx.w / pout} {'is missing' if have is None else 'differs from its record'}; "
                                 f"make it again with {part_name(c.name, j)}")
            inputs[pout] = have
        join_dbs([ctx.w / f"{rel}/out-{j:05d}" for j in range(n)], ctx.w / c.output)
        return {**doc, "parts": n, "inputs": inputs, "outputs": _outputs(ctx.w, [c.output])}
    argv, outputs = _run_call(ctx, c, log, name, cut_doc)  # card B-97: the cut record's split, never a new one
    return {**doc, "argv": argv, "inputs": _input_digests(ctx, c.inputs), "outputs": outputs}


def step(root: Path, release: str, name: str, tmp: Path, threads: int, *, out: Path | None = None,
         _self_matches: bool = True, _shared_index: bool = True) -> dict:
    """Step `name` of clustering in parts (module docstring) with `threads` MMseqs2 threads: its work in the work
    directory under `tmp`, its record under `out` (default `root`). Refuses a step whose record exists, a release
    whose cluster tables are written, and a step whose inputs have no record. `_self_matches` False (tests only)
    runs prefilter parts as the naive split did, without asking for the self hit; `_shared_index` False (tests
    only) has every prefilter part build its table, as before card B-43."""
    root = Path(root)
    out_root = root if out is None else Path(out)
    ctx = _ctx(root, release, tmp, out, threads, _shared_index)
    ledger.refuse_written(root, out_root, _table_dirs(release), f"clustering of release {release}")
    if _find(root, out, _rel(release, name)) is not None:
        raise FileExistsError(f"{_rel(release, name)}: step {name} of release {release} is done once")
    doc = _execute(ctx, name, _self_matches)
    _write_record(root, out_root, release, name, doc)
    _keep_digests(ctx.w, name, doc.get("outputs", {}))  # card B-80
    return {"step": name, "outputs": sorted(doc.get("outputs", {})),
            **({"parts": len(doc["parts"])} if name.endswith(".cut") else {}),
            **({"one_process": doc["one_process"]} if "one_process" in doc else {}),
            **({"prefilter_split": doc["prefilter_split"]} if "prefilter_split" in doc else {})}


def sequence(root: Path, release: str, out: Path | None = None) -> list[str]:
    """The step names in order, as far as they are known now: the plan, then each call (a per-query call's cut,
    then, once the cut is recorded, its parts and its join when it has more than one part); the list stops after a
    cut without a record. `cluster` (`finish`) follows the last call."""
    plan_ = read_record(root, release, PLAN_STEP, out)
    mode = plan_method(plan_) if plan_ is not None else DEFAULT_CLUSTERING_MODE
    names = [PLAN_STEP]
    for c in calls(mode):
        if c.split:
            names.append(f"{c.name}.cut")
            rec = read_record(root, release, f"{c.name}.cut", out)
            if rec is None:
                return names
            if len(rec["parts"]) > 1:
                names += [part_name(c.name, k) for k in range(len(rec["parts"]))]
        names.append(c.name)
    return names


def clean_parts(root: Path, release: str, name: str, tmp: Path, out: Path | None = None) -> None:
    """Remove the parts of call `name` (and its shared index) from the work directory, once its join is published."""
    if read_record(root, release, name, out) is None:
        raise FileNotFoundError(f"{name}: its join is not published; its parts are still its input")
    shutil.rmtree(work_dir(tmp, root, release, out) / f"parts/{name}", ignore_errors=True)


def _prune_spec(step_name: str, mode: str, buckets: int = 1) -> tuple[list[str], list[str], list[tuple[str, str]]] | None:
    """For a completed milestone `step_name` under `mode`, return `(milestones, pruned_steps, targets)` where:
    - `milestones`: steps whose outputs must remain intact on disk for `pruned_steps` to stay skipped in `lost()`;
    - `pruned_steps`: upstream call names whose outputs are unlinked (or already covered);
    - `targets`: `(kind, rel_path)` pairs (`"dir"` or `"db"`) safe to unlink in the work directory.
    Returns None for steps that do not prune anything (card B-72, DEC-77). `buckets`: the bucket count of a level's
    finish when `step_name` is one (card B-78b): in buckets, its tsv files and phase-1 member rows go too."""
    fm = _FINISH_NAME.fullmatch(step_name)
    if fm is not None and buckets > 1 and not (fm["pre"] or fm["phase"]):
        level = fm["level"]
        return ([step_name],
                [f"cluster.{level}.members", finish_tsv_step(level), finish_aln_step(level),
                 *(finish_part_step(level, "reps", k) for k in range(buckets))],
                [("db", f"aln_{level}"), ("dir", f"finish/{level}/in"), ("dir", f"finish/{level}/mem")])
    call_names = [c.name for c in calls(mode)]
    clu90_prod = "cluster.nr90.14.mergeclusters" if mode == "cascade" else "cluster.nr90.09.mergeclusters"
    clu50r_prod = {
        "cascade": "cluster.nr50.22.mergeclusters",
        "hybrid-a": "cluster.nr50.22.mergeclusters",
        "hybrid-b1": "cluster.nr50.18.mergeclusters",
        "linclust": "cluster.nr50.09.mergeclusters",
    }[mode]

    if step_name == "cluster.nr90.09.mergeclusters" and mode == "cascade":
        return (
            ["cluster.nr90.09.mergeclusters"],
            [n for n in call_names if n.startswith("cluster.nr90.0") and n != "cluster.nr90.09.mergeclusters"],
            [("dir", "tmp90/w/linclust")],
        )
    if step_name == "cluster.nr90.13.clust" and mode == "cascade":
        return (
            ["cluster.nr90.13.clust"],
            ["cluster.nr90.10.createsubdb", "cluster.nr90.11.prefilter", "cluster.nr90.12.align"],
            [("db", "tmp90/w/pref_step0"), ("db", "tmp90/w/aln_step0"), ("db", "tmp90/w/input_step_redundancy")],
        )
    if step_name == "cluster.rep90":
        return (
            [clu90_prod],
            [n for n in call_names if n.startswith("cluster.nr90.") and n != clu90_prod and n != "cluster.nr90.members"],
            [("dir", "tmp90/w")],
        )
    if step_name == "cluster.nr50.09.mergeclusters":
        return (
            ["cluster.nr50.09.mergeclusters"],
            [n for n in call_names if n.startswith("cluster.nr50.0") and n != "cluster.nr50.09.mergeclusters"],
            [("dir", "tmp50/w/linclust")],
        )
    if step_name == "cluster.nr50.13.clust" and mode != "linclust":
        return (
            ["cluster.nr50.13.clust"],
            ["cluster.nr50.11.prefilter", "cluster.nr50.12.align"],
            [("db", "tmp50/w/pref_step0"), ("db", "tmp50/w/aln_step0")],
        )
    if step_name == "cluster.nr50.14.createsubdb" and mode != "linclust":
        return (
            ["cluster.nr50.13.clust", "cluster.nr50.14.createsubdb"],
            ["cluster.nr50.10.createsubdb"],
            [("db", "tmp50/w/input_step_redundancy")],
        )
    if step_name == "cluster.nr50.17.clust" and mode != "linclust":
        if mode == "hybrid-b1":
            return (
                ["cluster.nr50.17.clust"],
                ["cluster.nr50.14.createsubdb", "cluster.nr50.15.prefilter", "cluster.nr50.16.align"],
                [("db", "tmp50/w/pref_step1"), ("db", "tmp50/w/aln_step1"), ("db", "tmp50/w/input_step1")],
            )
        return (
            ["cluster.nr50.17.clust"],
            ["cluster.nr50.15.prefilter", "cluster.nr50.16.align"],
            [("db", "tmp50/w/pref_step1"), ("db", "tmp50/w/aln_step1")],
        )
    if step_name == "cluster.nr50.18.createsubdb" and mode in ("cascade", "hybrid-a"):
        return (
            ["cluster.nr50.17.clust", "cluster.nr50.18.createsubdb"],
            ["cluster.nr50.14.createsubdb"],
            [("db", "tmp50/w/input_step1")],
        )
    if step_name == "cluster.nr50.21.clust" and mode in ("cascade", "hybrid-a"):
        return (
            ["cluster.nr50.21.clust"],
            ["cluster.nr50.18.createsubdb", "cluster.nr50.19.prefilter", "cluster.nr50.20.align"],
            [("db", "tmp50/w/pref_step2"), ("db", "tmp50/w/aln_step2"), ("db", "tmp50/w/input_step2")],
        )
    if step_name == clu50r_prod and mode != "linclust":
        return (
            [clu50r_prod],
            [n for n in call_names if n.startswith("cluster.nr50.") and n != clu50r_prod and n != "cluster.nr50.members"],
            [("dir", "tmp50/w")],
        )
    if step_name == "cluster.merge":
        return (
            ["cluster.merge"],
            ["cluster.rep90", *(n for n in call_names if n.startswith("cluster.nr50.") and n != "cluster.nr50.members")],
            [("db", "clu50r"), ("db", "rep90")],
        )
    if step_name == "cluster.finish.nr90":
        return (["cluster.finish.nr90"], ["cluster.nr90.members"], [("db", "aln_nr90")])
    if step_name == "cluster.finish.nr50":
        return (["cluster.finish.nr50"], ["cluster.nr50.members"], [("db", "aln_nr50")])
    return None


def _read_pruned(w: Path) -> list[dict]:
    p = w / _PRUNED_FILE
    if not p.is_file():
        return []
    return json.loads(p.read_bytes()).get("entries", [])


def _write_pruned(w: Path, entries: list[dict]) -> None:
    p = w / _PRUNED_FILE
    tmp = p.with_name(f".{p.name}.tmp-{os.getpid()}")
    tmp.write_bytes(_json_bytes({"entries": entries}))
    os.replace(tmp, p)


def _outputs_ok(root: Path, release: str, w: Path, out: Path | None, kept: dict[str, list[dict]] | None = None,
                stats: dict | None = None) -> Callable[[str], bool | None]:
    """A memoized check of a step's outputs: True when every output of its record is in the work directory `w` with
    its recorded digest, False when one is not, None when the step has no record. `kept` (`_kept_digests`, card B-80):
    an output whose kept digest is the record's and whose files' keys are as kept is not read; `stats` counts."""
    good: dict[str, bool | None] = {}

    def ok(name: str) -> bool | None:
        if name not in good:
            rec = read_record(root, release, name, out)
            good[name] = None if rec is None else all(_output_ok(w, p, d, kept, stats)
                                                      for p, d in rec.get("outputs", {}).items())
        return good[name]

    return ok


def _pruned_steps(entries: list[dict], ok: Callable[[str], bool | None]) -> set[str]:
    """The steps a recorded prune (`entries` of `.pruned.json`) covers: those of every entry whose milestones are each
    in place (`ok`) or covered themselves by another entry, to a fixed point (card B-72)."""
    skip: set[str] = set()
    changed = True
    while changed:
        changed = False
        for ent in entries:
            if all(ok(m) or m in skip for m in ent.get("milestones", ())):
                before = len(skip)
                skip.update(ent.get("steps", ()))
                changed = changed or len(skip) != before
    return skip


def _present(w: Path, kind: str, rel: str) -> bool:
    """Whether prune target `rel` (`"dir"` or `"db"`, `_prune_spec`) has anything in the work directory `w`."""
    base = Path(w) / rel
    if kind == "dir":
        return base.exists()
    if not base.parent.is_dir():
        return False
    pat = re.compile(re.escape(base.name) + _DB_FILE)
    return any(pat.fullmatch(p.name) and (p.is_symlink() or p.is_file()) for p in base.parent.iterdir())


def clean_consumed(root: Path, release: str, step_name: str, tmp: Path, out: Path | None = None) -> list[str]:
    """Unlink dead MMseqs2 intermediates in the work directory once their downstream milestone `step_name`
    is recorded and verified intact on disk (card B-72, DEC-77). The prune is recorded in
    `<work_dir>/.pruned.json` (written to a temporary name, then renamed) before anything is removed (card R-02), so
    `lost()` skips pruned intermediates while their verified downstream milestones remain intact, and rebuilds them
    if a milestone itself is lost or corrupted. A milestone counts as intact when its outputs are its record's, or
    when a recorded prune covers it (`_pruned_steps`: a later milestone made it dead). A process killed while
    removing leaves the prune recorded; the next call for the same step finishes it (build-stage calls this again
    for every call when it resumes), and a recorded prune whose targets a redo wrote again removes them again.
    Idempotent; returns the list of unlinked relative paths."""
    plan_ = read_record(root, release, PLAN_STEP, out)
    if plan_ is None:
        raise FileNotFoundError(f"release {release}: no plan of clustering in parts ({_rel(release, PLAN_STEP)})")
    mode = plan_method(plan_)
    buckets = _finish_k(root, release, _FINISH_LEVEL_MAP[step_name], out, plan_) if step_name in _FINISH_LEVEL_MAP else 1
    spec = _prune_spec(step_name, mode, buckets)
    if spec is None:
        return []
    milestones, pruned_steps, targets = spec
    w = _work_dir(tmp, root, _plan_input_dict(plan_))
    entries = _read_pruned(w)
    recorded = any(e.get("step") == step_name for e in entries)
    if recorded and not any(_present(w, kind, rel) for kind, rel in targets):
        return []  # recorded and done: nothing to verify or remove

    # Verify the trigger step and all required downstream milestones are recorded AND intact on disk
    ok = _outputs_ok(root, release, w, out)
    covered: set[str] | None = None
    for req in dict.fromkeys([step_name, *milestones]):
        if read_record(root, release, req, out) is None:
            raise FileNotFoundError(f"{req}: milestone is not published; refusing to prune intermediates")
        if not ok(req):
            covered = _pruned_steps(entries, ok) if covered is None else covered
            if req not in covered:
                raise ValueError(f"{w}: an output of milestone {req} is missing or does not match its record; "
                                 "refusing to prune intermediates")

    if not recorded:  # the intent first, atomically: a kill from here on leaves a recorded prune (card R-02)
        entries.append({"step": step_name, "milestones": milestones, "steps": pruned_steps})
        _write_pruned(w, entries)
    removed: list[str] = []
    for kind, rel in targets:
        target = w / rel
        if kind == "dir":
            if target.exists():
                shutil.rmtree(target, ignore_errors=True)
                removed.append(rel)
        else:
            if target.parent.is_dir():
                _clear(w, rel)
                removed.append(rel)
    return removed


def lost(root: Path, release: str, tmp: Path, out: Path | None = None, *, stats: dict | None = None) -> list[str]:
    """Every step with a record whose outputs are not in the work directory as its record holds them (missing, or
    another digest), in step order: what `redo` must make again before the build goes on (a reboot clears /tmp).
    A cut has no outputs, but a cut that built a shared index is listed when that index is missing; the index and a
    part are not needed again once their call's join is published and in place. Intermediates pruned by
    `clean_consumed` (recorded in `<work_dir>/.pruned.json`, before their removal: card R-02) are skipped while all
    of their downstream milestones remain verified intact on disk (card B-72). An output is not read when the digest
    its publish kept is its record's and its files' stat keys are as kept (card B-80, `_keep_digests`); else it is
    hashed. Writes nothing. `stats`, when given, gets the outputs checked each way (`kept`, `hashed`) and the bytes
    hashed (`hashed_bytes`)."""
    if read_record(root, release, PLAN_STEP, out) is None:
        return []
    w, bad = work_dir(tmp, root, release, out), []
    if stats is not None:
        stats.update({"kept": 0, "hashed": 0, "hashed_bytes": 0})
    ok = _outputs_ok(root, release, w, out, _kept_digests(w), stats)
    skip_calls = _pruned_steps(_read_pruned(w), ok)

    names = list(sequence(root, release, out)) + finish_names(root, release, out)  # B-78b: a level's parts too

    for name in names:
        rec = read_record(root, release, name, out)
        if rec is None:
            break
        if name in skip_calls:
            continue
        m = _PART.fullmatch(name)
        call = m["call"] if m else name[:-4] if name.endswith(".cut") else None
        if call is not None and (ok(call) or call in skip_calls):
            continue
        if name.endswith(".cut"):  # its shared index: made again when missing (its bytes are not its record's)
            if "index" in rec and not Path(w / f"{rec['index']['path']}.dbtype").is_file():
                bad.append(name)
            continue
        if not ok(name):
            bad.append(name)
    return bad


def redo(root: Path, release: str, name: str, tmp: Path, threads: int, *, out: Path | None = None) -> dict:
    """Make step `name` again in the work directory for a step whose record is published but whose outputs were
    lost or damaged (`lost`). Its record is not written again: the step done again must reproduce it, else a
    ValueError names the step (the record is then not the work of these inputs: tell the PI)."""
    root = Path(root)
    rec = read_record(root, release, name, out)
    if rec is None:
        raise FileNotFoundError(f"{name} of release {release}: no published record to make it again for; run it as "
                                "a step")
    if name == PLAN_STEP:
        w = work_dir(tmp, root, release, out)
        w.mkdir(parents=True, exist_ok=True)
        n, outputs = _make_db(root, w, rec)
        doc = {**rec, "proteins": n, "outputs": outputs}
    else:
        ctx = _ctx(root, release, tmp, out, threads)
        w = ctx.w
        doc = _execute(ctx, name)
    if doc != rec:
        diff = sorted(k for k in set(doc) | set(rec) if doc.get(k) != rec.get(k))
        raise ValueError(f"{name} of release {release}: made again, its record would differ in {diff}; the published "
                         "record is not this step on these inputs, so the build cannot go on (tell the PI)")
    _keep_digests(w, name, doc.get("outputs", {}))  # card B-80: the files made again, as a publish keeps them
    return {"step": name, "outputs": sorted(doc.get("outputs", {})), "verified": True}


def finish(root: Path, release: str, tmp: Path, threads: int, *, out: Path | None = None,
           max_file_bytes: int = layout.MAX_FILE_BYTES, memory_limit: str | None = None) -> dict:
    """Step `cluster` of clustering in parts: from the work directory's clusterings and member alignments (or
    from the pre-sorted per-level Parquet files prepared by `cluster.finish.nr90` / `cluster.finish.nr50`, card
    B-72), publish `cluster_member`, `cluster_member_aln`, `member_cluster`, the ledger and (when the root has
    none) the release's `release_def`, as `run` writes them, under `out` (default `root`). Backwards-compatible
    when called directly without prior `cluster.finish.<level>` steps."""
    root = Path(root)
    out_root = root if out is None else Path(out)
    ctx = _ctx(root, release, tmp, out, threads)
    mode = plan_method(ctx.plan)
    stages = catalog.verify_release_def(root, release, ctx.plan["stages"])
    ledger.refuse_written(root, out_root, _table_dirs(release), f"clustering of release {release}")
    names = sequence(root, release, out)
    todo = [n for n in names if read_record(root, release, n, out) is None]
    if todo or names[-1] != calls(mode)[-1].name:
        raise FileNotFoundError(f"release {release}: step {todo[0] if todo else names[-1]} and those after it have no "
                                "record; the clustering is not done")
    f = ctx.w / "finish"
    limit = DUCK_MEMORY_LIMIT if memory_limit is None else memory_limit
    counts: dict[str, int] = {}
    aligned: dict[str, int] = {}
    pre_recs = {lvl: read_record(root, release, f"cluster.finish.{lvl}", out) for lvl in ("nr90", "nr50")}
    if not any(pre_recs.values()):
        if f.exists():
            shutil.rmtree(f)  # an earlier unsplit attempt's
        f.mkdir()
    else:
        f.mkdir(parents=True, exist_ok=True)
    mm: MMseqs | None = None
    files: dict[str, dict[str, list[Path]]] = {}
    try:
        for lvl in ("nr90", "nr50"):
            rec = pre_recs[lvl]
            if rec is not None:
                for p, d in rec.get("outputs", {}).items():
                    if _digest(ctx.w / p) != d:
                        raise ValueError(f"{ctx.w / p}: missing or not its record's (cluster.finish.{lvl}); make it "
                                         "again with bio-box release cluster redo (build-stage does this itself)")
                counts[lvl] = rec["clusters"]
                aligned[lvl] = rec["aligned"]
                files[lvl] = _level_files(ctx.w, lvl, int(rec.get("buckets", 1)))  # card B-78b
            else:
                want = _input_digests(ctx, _finish_level_inputs(lvl))
                for p, d in want.items():
                    if _digest(ctx.w / p) != d:
                        raise ValueError(f"{ctx.w / p}: missing or not its record's ({_producers(mode)[p]}); make it "
                                         "again with bio-box release cluster redo (build-stage does this itself)")
                if mm is None:
                    mm = MMseqs(ctx.w, threads)
                counts[lvl], aligned[lvl] = _prepare_level(mm, ctx.w, f, lvl, limit, member_align=False)
        if mm is not None:
            mm.log.close()
            mm = None
        catalog.define_release(root, release, stages, out=out_root)
        res = _publish_prepared(f, out_root, release, ctx.plan["proteins"], counts, aligned, max_file_bytes, mode,
                                files=files)
        shutil.rmtree(f, ignore_errors=True)
        return res
    except BaseException:
        if mm is not None:
            mm.log.close()
        if not any(pre_recs.values()):
            shutil.rmtree(f, ignore_errors=True)
        raise


def run_split(root: Path, release: str, gene_call_version: str, stages: list[str], *, tmp: Path,
              parts: int | None = None, part_cpu_min: float | None = None,
              one_process_cpu_min_max: float | None = None, rebuild_cpu_min: float | None = None, threads: int = 1,
              out: Path | None = None, until: str | None = None, max_file_bytes: int = layout.MAX_FILE_BYTES,
              memory_limit: str | None = None, mode: str = DEFAULT_CLUSTERING_MODE,
              prune: bool = False, split_finish: bool = False, finish_buckets: int | None = None,
              nr50_prefilter_split: bool = False, _self_matches: bool = True,
              _shared_index: bool = True) -> dict | None:
    """Clustering in parts in this process: the plan, every step without a record in order (each join's parts
    removed once it is recorded), optional `clean_consumed` pruning (`prune`), optional level-split finish steps
    (`split_finish`; each level in buckets when it has more than one, card B-78b), `finish`, then the work directory
    removed. A step with a record is passed over, so a call resumes; `until` stops before that step (`FINAL_STEP`:
    before `finish`). The files are `run`'s. `one_process_cpu_min_max`, `rebuild_cpu_min`, `finish_buckets`,
    `nr50_prefilter_split`: as `plan` (cards B-45, B-78b, B-97; with the split, NR50 membership is the split search's,
    not `run`'s). `mode`: `CLUSTERING_MODES` (card B-71). `_self_matches`, `_shared_index`: as `step` (tests only)."""
    _check_mode(mode)
    root, tmp = Path(root), Path(tmp)
    tmp.mkdir(parents=True, exist_ok=True)
    if read_record(root, release, PLAN_STEP, out) is None:
        if until == PLAN_STEP:
            return None
        plan(root, release, gene_call_version, stages, tmp, parts=parts, part_cpu_min=part_cpu_min,
             one_process_cpu_min_max=one_process_cpu_min_max, rebuild_cpu_min=rebuild_cpu_min, out=out, mode=mode,
             finish_buckets=finish_buckets, nr50_prefilter_split=nr50_prefilter_split)
    active_mode = plan_method(read_record(root, release, PLAN_STEP, out))
    if prune:  # on a resume, first finish what a killed call left of a recorded prune, as build-stage does (R-02)
        for name in [c.name for c in calls(active_mode)] + list(FINISH_LEVEL_STEPS):
            if read_record(root, release, name, out) is not None:
                clean_consumed(root, release, name, tmp, out)
    while True:
        todo = [n for n in sequence(root, release, out) if read_record(root, release, n, out) is None]
        if not todo:
            break
        if todo[0] == until:
            return None
        step(root, release, todo[0], tmp, threads, out=out, _self_matches=_self_matches, _shared_index=_shared_index)
        c, kind, _ = _parse(todo[0], active_mode)
        if kind == "call":
            if c.split and len(read_record(root, release, f"{c.name}.cut", out)["parts"]) > 1:
                clean_parts(root, release, c.name, tmp, out)
            if prune:
                clean_consumed(root, release, c.name, tmp, out)
    if split_finish:
        for level in ("nr90", "nr50"):  # DEC-77 (4): level after level; each in buckets when it has more than one
            for fs in finish_steps(level, finish_k(root, release, level, out)):
                if read_record(root, release, fs, out) is None:
                    if until == fs:
                        return None
                    step(root, release, fs, tmp, threads, out=out)
                    if prune and fs in _FINISH_LEVEL_MAP:
                        clean_consumed(root, release, fs, tmp, out)
    if until == FINAL_STEP:
        return None
    res = finish(root, release, tmp, threads, out=out, max_file_bytes=max_file_bytes, memory_limit=memory_limit)
    shutil.rmtree(work_dir(tmp, root, release, out), ignore_errors=True)
    return res


# --- reuse of an earlier release's clustering (card B-49, DEC-45 (2); the module docstring's "Reuse") -------------

REUSE_RECORD = "cluster.reuse"  # R2's record of what it took (not a step: no run record of its own)
REUSE_REASON = "reused"  # the clustering ledger's reason of the rows that name the source
_COPY_BLOCK = 1 << 23  # bytes per read when copying a table file (8 MiB: memory does not grow with the file)
_LEDGER_TOOLS = ("mmseqs2", "pyarrow")  # what `_write_tables` records


def cut_of(parts: int | None = None, part_cpu_min: float | None = None, one_process_cpu_min_max: float | None = None,
           rebuild_cpu_min: float | None = None, finish_buckets: int | None = None,
           nr50_prefilter_split: bool = False) -> dict:
    """The plan's `cut` for these options, as `plan` records it (`release cluster plan --parts | --part-cpu-min`)."""
    return _plan_cut(parts, part_cpu_min, one_process_cpu_min_max, rebuild_cpu_min, finish_buckets,
                     nr50_prefilter_split)


def inputs_sha256(plan_doc: dict) -> str:
    """sha256 over a plan record without `release`: what two releases over the same proteins have in common."""
    return hashlib.sha256(_json_bytes({k: v for k, v in plan_doc.items() if k != "release"})).hexdigest()


def _plan_releases(root: Path) -> list[str]:
    """The releases of the root with cluster plan records, by name."""
    base = Path(root) / PLAN_DIR
    return sorted(p.name.removeprefix("release=") for p in base.iterdir()
                  if p.is_dir() and p.name.startswith("release=")) if base.is_dir() else []


def _published(root: Path, release: str) -> tuple[list[dict], dict] | str:
    """(the table files, the ledger file) that the run record of `release`'s step `cluster` lists, each in the root at
    its recorded size; or why there are none."""
    path = Path(root) / "runs" / f"stage={release}" / f"{FINAL_STEP}.json"
    if not path.is_file():
        return f"no run record of its step {FINAL_STEP} (runs/stage={release}/{FINAL_STEP}.json)"
    rec = json.loads(path.read_text())
    if rec.get("exit_code") != 0 or rec.get("stage") != release or rec.get("step") != FINAL_STEP:
        return f"runs/stage={release}/{FINAL_STEP}.json is not a finished {FINAL_STEP} step of release {release}"
    dirs = [f"{d}/" for d in _table_dirs(release)[:3]]
    tables = [o for o in rec["outputs"] if o["path"].startswith(tuple(dirs))]
    led = [o for o in rec["outputs"] if o["path"] == ledger.release_path(Path(""), release, "cluster").as_posix()]
    gaps = [d for d in dirs if not any(o["path"].startswith(d) for o in tables)]
    if gaps or len(led) != 1:
        return f"its run record lists no files of {gaps or ['its clustering ledger']}"
    for o in tables + led:
        p = Path(root) / o["path"]
        if not p.is_file() or p.stat().st_size != o["bytes"]:
            return f"{o['path']} is missing or not the {o['bytes']:,} bytes its run record lists"
    return tables, led[0]


def _ledger_rows(path: Path) -> list[dict]:
    return pq.ParquetFile(path).read().to_pylist()


def _source_problem(root: Path, release: str, source: str, want: dict) -> str | None:
    """Why `source`'s clustering cannot be `release`'s, or None (module docstring, "Reuse"). `want`: the fields of the
    plan record `release`'s clustering would write that are known (its inputs, `plan_inputs`; also `proteins`,
    `release_cpu_min` and `outputs` once its uids are read); each must equal `source`'s plan record's."""
    if source == release:
        return "it is the release itself"
    if catalog.is_archived(root, source):
        return "release is archived"
    raw = _record_raw(root, source, PLAN_STEP)
    if raw is None:
        return ("it has no plan record (a clustering in one process records none, so its inputs cannot be compared; "
                "or it was never clustered)")
    plan1 = json.loads(raw)
    mode1 = plan_method(plan1)
    differ = []
    for k in sorted(want):
        if k == "release":
            continue
        if k == "format":
            if plan1.get("format") not in (1, PLAN_FORMAT):
                differ.append("format")
        elif k == "method":
            if mode1 != want["method"]:
                differ.append("method")
        elif plan1.get(k) != want[k]:
            differ.append(k)
    if differ:
        return f"its plan differs from this release's in {differ}"
    names = sequence(root, source)
    if names[-1] != calls(mode1)[-1].name:
        return f"its clustering is not finished: {names[-1]} has no record"
    sha1 = hashlib.sha256(raw).hexdigest()
    cuts: dict[str, dict] = {}
    for name in names:
        r = _record_raw(root, source, name)
        if r is None:
            return f"its clustering is not finished: step {name} has no record"
        doc = json.loads(r)
        if r != _json_bytes(doc) or doc.get("release") != source or (name != PLAN_STEP and doc.get("plan_sha256") != sha1):
            return f"its record of {name} is not a record of its plan"
        if name == PLAN_STEP:
            continue
        c, kind, k = _parse(name, mode1)
        if kind == "cut":
            cuts[c.name] = doc
            total_units = sum(p["units"] for p in doc["parts"])
            n_targets = sum(p["keys"] for p in doc["parts"])
            est = round(call_cpu_min(c.name, plan1["proteins"], total_units, targets=n_targets), 6)
            legacy_est = round(_legacy_call_cpu_min(c.name, plan1["proteins"], total_units), 6)
            if doc.get("cpu_min") not in (est, legacy_est) or (
                "index" in doc and doc["index"]["argv"] != list(index_argv(c))
            ):
                return (f"its record of {name} was made by another model of the call's cost or index (this code "
                        f"estimates {est}): a clustering of this release would write other records")
            if "prefilter_split" in doc:  # card B-97: the split this code's ladder sets at that call's residues
                try:
                    same = doc["prefilter_split"] == prefilter_split_doc(int(doc["prefilter_split"]["target_residues"]))
                except (KeyError, TypeError, ValueError):
                    same = False
                if not same:
                    return f"its record of {name} sets another target split than this code's ladder"
        elif kind == "part":
            if doc.get("argv") != _part_argv(c, k, cuts[c.name])[0]:
                return f"its record of {name} ran other MMseqs2 arguments than this code's"
        # a call run whole (a join records its parts instead), with its cut's target split (card B-97)
        elif "argv" in doc and doc["argv"] != list(call_argv(c, cuts.get(c.name))):
            return f"its record of {name} ran other MMseqs2 arguments than this code's"
    for fs in finish_names(root, source):  # a level's finish in buckets has more steps (card B-78b)
        r = _record_raw(root, source, fs)
        if r is None:
            continue
        doc = json.loads(r)
        if (r != _json_bytes(doc) or doc.get("release") != source or doc.get("plan_sha256") != sha1
                or doc.get("module") != "finish"):
            return f"its record of {fs} is not a record of its plan"
    got = _published(root, source)
    if isinstance(got, str):
        return got
    tools = provenance.tool_versions(*_LEDGER_TOOLS)
    ok = [r for r in _ledger_rows(Path(root) / got[1]["path"]) if r["reason_code"] == "ok"]
    if sorted(r["object_key"] for r in ok) != sorted(lvl.encode() for lvl in LEVELS):
        return "its clustering ledger has no row of the clustering for each level"
    if any(json.loads(r["tool_versions_json"] or "null") != tools for r in ok):
        return (f"its clustering ledger names other tools ({ok[0]['tool_versions_json']}) than a clustering would "
                f"now ({json.dumps(tools, sort_keys=True)}): its tables' bytes are not this build's")
    return None


def reuse_sources(root: Path, release: str, inputs: dict) -> list[str]:
    """The earlier releases of `root` whose finished clustering `release` may take, compared on `inputs` alone (the plan
    inputs, `plan_inputs`): in name order, the first being the one taken. The uids are compared by `reuse`."""
    return [s for s in _plan_releases(root) if _source_problem(root, release, s, inputs) is None]


def _own_files(root: Path, out: Path | None, release: str) -> str | None:
    """A directory of `release`'s cluster tables, ledger or plan records that holds a file, in `root` or `out`; or None."""
    for base in dict.fromkeys([Path(root).resolve()] + ([] if out is None else [Path(out).resolve()])):
        for d in _table_dirs(release) + [plan_dir(release)]:
            p = base / d
            if p.is_dir() and any(f.is_file() for f in p.rglob("*")):
                return str(p)
    return None


def _uids_digest(root: Path, inputs: dict, tmp: Path) -> tuple[int, str]:
    """(distinct proteins, sha256 of `prot.parquet`) of the plan inputs' files, as the plan step writes that file
    (`_write_fasta` without the FASTA: only the uid column is read), in a directory under `tmp` removed after."""
    groups = []
    for group in inputs["files"]:
        paths = []
        for f in group:
            p = catalog.resolve_stage_file(Path(root), f["path"])
            if p.stat().st_size != f["bytes"]:
                raise ValueError(f"{p}: {p.stat().st_size} bytes, the plan inputs list {f['bytes']}")
            paths.append(p)
        groups.append(paths)
    Path(tmp).mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="biobox-reuse-", dir=tmp) as d:
        n = _write_fasta(groups, None, Path(d) / "prot.parquet")
        return n, ids.sha256_file(Path(d) / "prot.parquet").hex()


def _choose(root: Path, release: str, inputs: dict, tmp: Path, source: str | None) -> tuple[str, dict, list[str]]:
    """(the source, the plan record `release`'s clustering would write, the candidates); a ValueError or a
    FileNotFoundError when none qualifies."""
    if source is not None:
        why = _source_problem(root, release, source, inputs)
        if why is not None:
            raise ValueError(f"release {source}'s clustering cannot be release {release}'s: {why}")
        cands = [source]
    else:
        cands = reuse_sources(root, release, inputs)
        if not cands:
            raise FileNotFoundError(f"release {release}: no release of {root} has a finished clustering whose plan "
                                    "equals this release's (the same stages, protein_seq files, MMseqs2 and cut); "
                                    "cluster it instead (build-stage --no-reuse, or bio-box release cluster plan)")
    from biobox.stage import cluster_cpu_min  # the release's estimate in one process (card B-36), as `plan` records it

    n, uids = _uids_digest(root, inputs, tmp)
    for s in cands:
        plan1 = read_record(root, s, PLAN_STEP)
        want = {**inputs, "proteins": n, "release_cpu_min": round(cluster_cpu_min(n), 6),
                "outputs": {"db": plan1["outputs"]["db"], "db_h": plan1["outputs"]["db_h"], "prot.parquet": uids}}
        if _source_problem(root, release, s, want) is None:
            return s, want, cands
    raise ValueError(f"release {release}: its protein_seq files are those of release {', '.join(cands)} by path and "
                     f"size, but its {n:,} distinct protein uids are not theirs (prot.parquet {uids}): a stage file was "
                     "rewritten (AGENTS §3.10), which no build does; nothing is reused. Tell the PI")


def reuse_source(root: Path, release: str, gene_call_version: str, stages: list[str], cut_: dict, *,
                 tmp: Path, mode: str = DEFAULT_CLUSTERING_MODE) -> str | None:
    """The release whose clustering `release` would take now (build-stage asks before its cluster step), or None: none
    when `release` has a cluster plan record, table or ledger of its own (its clustering goes on as before), when no
    earlier one qualifies, or when its uids are not the candidates' (`reuse` refuses that; build-stage clusters)."""
    _check_mode(mode)
    root = Path(root)
    if _own_files(root, None, release) is not None or not [s for s in _plan_releases(root) if s != release]:
        return None
    inputs = plan_inputs(root, release, gene_call_version, catalog.check_stages(stages), cut_, mode=mode)
    if not reuse_sources(root, release, inputs):
        return None
    try:
        return _choose(root, release, inputs, Path(tmp), None)[0]
    except (FileNotFoundError, ValueError):
        return None


def _copy_to(src: Path, dst: Path, sha256: str, size: int) -> Path:
    """`src` copied to a temporary name beside `dst`, a block at a time, its sha256 and size checked; the temporary path
    (renamed into place by the caller). A ValueError, the copy removed, when they are not the recorded ones."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(f".{dst.name}.copy-{os.getpid()}")
    h, n = hashlib.sha256(), 0
    try:
        with open(src, "rb") as fi, open(tmp, "wb") as fo:
            while block := fi.read(_COPY_BLOCK):
                h.update(block)
                fo.write(block)
                n += len(block)
        if n != size or h.hexdigest() != sha256:
            raise ValueError(f"{src}: {n:,} bytes, sha256 {h.hexdigest()}, where its run record lists {size:,} bytes "
                             f"and sha256 {sha256}: the source's file is not the one published; nothing is reused")
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    return tmp


def reuse(root: Path, release: str, gene_call_version: str, stages: list[str], tmp: Path, *, source: str | None = None,
          parts: int | None = None, part_cpu_min: float | None = None, one_process_cpu_min_max: float | None = None,
          rebuild_cpu_min: float | None = None, out: Path | None = None,
          mode: str = DEFAULT_CLUSTERING_MODE, nr50_prefilter_split: bool = False) -> dict:
    """`release cluster reuse`: the clustering of `source` (default: the first that qualifies, `reuse_sources`) as
    `release`'s, under `out` (default `root`), with no clustering call (module docstring, "Reuse"): copies of its
    table files, its plan records rewritten for `release`, `release_def`, the clustering ledger and the record
    `cluster.reuse`. The cut options and clustering mode are `plan`'s: they are part of the plan compared. Refuses
    before writing anything when `release` has a cluster plan record, table or ledger, when no source qualifies, or
    when a source file's bytes are not its run record's. `tmp`: scratch for the uids' file (about 35 bytes a protein,
    *estimate*)."""
    _check_mode(mode)
    root = Path(root)
    out_root = root if out is None else Path(out)
    if tmp is None:
        raise ValueError("release cluster reuse needs a scratch directory (--tmp)")
    ledger.check_scratch(tmp, root, out_root)
    cut_ = _plan_cut(parts, part_cpu_min, one_process_cpu_min_max, rebuild_cpu_min,
                     nr50_prefilter_split=nr50_prefilter_split)
    stages = catalog.check_stages(stages)
    catalog.verify_release_def(root, release, stages)
    held = _own_files(root, out_root, release)
    if held is not None:
        raise FileExistsError(f"{held}: release {release} has clustering files of its own; a clustering begun is "
                              "finished as it began (build-stage, bio-box release cluster step|finish), not reused over")
    inputs = plan_inputs(root, release, gene_call_version, stages, cut_, mode=mode)
    src, want, cands = _choose(root, release, inputs, Path(tmp), source)
    raw1 = _record_raw(root, src, PLAN_STEP)
    plan1 = json.loads(raw1)
    plan2 = {**plan1, "release": release, "format": PLAN_FORMAT, "method": plan_method(plan1)}
    if set(plan2) != set(want):
        raise ValueError(f"release {src}'s plan record has fields this code does not write: "
                         f"{sorted(set(plan2) ^ set(want))}")
    sha1, sha2 = hashlib.sha256(raw1).hexdigest(), hashlib.sha256(_json_bytes(plan2)).hexdigest()
    tables, led = _published(root, src)
    led_path = Path(root) / led["path"]
    if ids.sha256_file(led_path).hex() != led["sha256"]:
        raise ValueError(f"{led_path}: not the clustering ledger its run record lists; nothing is reused")
    moves, copied = [], []  # every copy checked before any is put in place
    try:
        for o in tables:
            rel = o["path"].replace(f"/release={src}/", f"/release={release}/", 1)
            dst = out_root / rel
            if dst.exists():
                raise FileExistsError(f"{dst}: written once; refusing to overwrite")
            moves.append((_copy_to(Path(root) / o["path"], dst, o["sha256"], o["bytes"]), dst))
            copied.append({"from": o["path"], "path": rel, "bytes": o["bytes"], "sha256": o["sha256"]})
    except BaseException:
        for t, _ in moves:
            t.unlink(missing_ok=True)
        for o in tables:  # the partition directories made for the copies, when nothing else is in them
            with contextlib.suppress(OSError):
                (out_root / o["path"].replace(f"/release={src}/", f"/release={release}/", 1)).parent.rmdir()
        raise
    for t, dst in moves:
        os.replace(t, dst)
    catalog.define_release(root, release, stages, out=out_root)
    names = sequence(root, src) + finish_names(root, src)
    _write_record(root, out_root, release, PLAN_STEP, plan2)
    for name in names[1:]:
        _write_record(root, out_root, release, name,
                      {**json.loads(_record_raw(root, src, name)), "format": PLAN_FORMAT, "release": release,
                       "plan_sha256": sha2})
    ok = [r for r in _ledger_rows(led_path) if r["reason_code"] == "ok"]
    h = inputs_sha256(plan2)
    more = [{**r, "reason_code": f"{REUSE_REASON}:{src}:{h}"} for r in ok]
    ledger.write_release(out_root, release, "cluster",  # the method's rows as a clustering writes them (R-02)
                         sorted(ok + method_rows(ok, plan_method(plan1)) + more,
                                key=lambda r: (r["object_key"], r["reason_code"])))
    _write_record(root, out_root, release, REUSE_RECORD, {
        "format": PLAN_FORMAT, "release": release, "step": REUSE_RECORD, "from": src, "candidates": cands,
        "plan_sha256": sha2, "from_plan_sha256": sha1, "inputs_sha256": h,
        "from_inputs_sha256": inputs_sha256(json.loads(raw1)), "records": names, "files": copied,
        "ledger": {"from": led["path"], "sha256": led["sha256"]}})
    return {"proteins": want["proteins"], "clusters": {r["object_key"].decode(): r["n_kept"] for r in ok},
            "reused_from": src, "files": len(copied), "bytes": sum(o["bytes"] for o in copied)}
