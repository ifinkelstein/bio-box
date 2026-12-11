"""Token postings: one row per slot and token (card B-10; planning/tasks/TASKS.md §2; AGENTS §3.5).

`token_postings` replaces `slot_pairs` (card B-11 removes that table): neighbour questions are a
self-join of the postings on `contig_uid` with a slot distance, so pairs are never materialized.
Per slot: one row for its NR50 token and one for its NR90 token from `tape_tokens`, each where the
slot has one, with `seg_idx` 0; and (card B-21) one family row per included domain of the slot's
protein, from `l1_domains`, with `seg_idx` the domain's rank on the protein by envelope start
(ties: library precedence, then model accession; TASKS.md §2), so a protein with two domains puts
both families on its slot and `fusions_of` finds them. A model hitting twice is two rows of one
token. A non-CDS slot has no protein and so no posting.

Family postings are read from the release's family sources: the libraries `token_dict` names at the
family level, whose domain files of the release's stages are read (`biobox.l3.tokens._domain_files`),
and each domain's token is `token_dict`'s (family, library, accession). The canonical family that
`tape_tokens.family_tokens` keeps must be one of the slot's family postings, and a slot with family
postings must have one: tape tokens and domains that disagree (a domain file changed after the
tokens were made) are refused, naming the contig, as is a domain on a slot whose model has no token.

Columns: `token_id`, `contig_uid`, `ordinal` (the 0-based list index in the tape, valid in one tape
version only; `feature_uid` beside it is the stable key, AGENTS §3.3), `seg_idx`, `feature_uid`,
`start`, `end`, `strand` (from the tape lists), `n_slots`, `is_circular`, `contig_len` (from the
tape row).

Writes, through `biobox.io.write_table`:

    l3/token_postings/release=<R>/tape_version=<tv>/token_bucket=<all|h|hh>/part-<k>.parquet

The bucket is the low byte of `token_id` as hex at the width `biobox.layout.prefix_width` picks for
the estimated size, as `slot_pairs.anchor_bucket` (`biobox.l3.pairs.bucket_key`), so a lookup by
token opens one bucket. Within a bucket, rows are sorted by `(token_id, contig_uid, ordinal,
seg_idx)` and cut into parts of `max_file_bytes` estimated bytes; row groups hold 122,880 rows.
With no rows at all, one empty `token_bucket=all/part-0.parquet` is written.

Bounded memory (AGENTS §4.1; card B-29): the tape tokens are read one row group at a time (at most
131,072 slots, AGENTS §4.6) beside a cursor on each tape file, both in `contig_uid` order, and each
token row group's postings are exploded with Arrow into a flat Parquet run in a private scratch
directory. The family postings are one more flat run, streamed from one DuckDB statement that ranks
the domains per protein (a window over the domain rows) and joins them to the tapes' slots unnested
in place (a hash join whose build side is the ranked domains; no sort, no list is held whole); the
canonical families of the token row groups are written beside as small runs and checked against it
with two anti-joins. One DuckDB connection (`DUCK_MEMORY_LIMIT`, one thread, spilling into that
directory) checks the inputs, then sorts the flat runs by (bucket, sort key) in one statement; an ordered Arrow
reader hands the rows to the writer, which cuts buckets and parts while streaming. The earlier single
statement (join whole list rows, unnest, union the levels from a materialized CTE, sort) ran out of
its 2 GB at rL.3's 12 M slots: its sort never spilled when the first branch of the union was small
(measured, wilkcomp02, 2026-11-10; planning/measurements/2026-11-10_postings_memory.md).

Postings in parts (card B-79a). The same files, byte for byte, are built by steps of their own, each a `run-step`
that publishes one record of the artifact `postings_plan` (`l3/postings_plan/release=<R>/tape_version=<tv>/`), as
`python -m biobox.l3.postings <action>` (`main`):

    plan          the inputs by path and size, the tape tokens' row groups cut into contig ranges of about equal
                  slots, the protein-uid ranges (`parts` equal ranges of the first two uid bytes) and the estimates
    explode-<k>   phase 1, per contig range: the `_check` of its tapes and tape tokens, its cluster postings routed
                  by the high hex digit of the token's low byte (a "nibble", 16 files), its canonical families and
                  its slots with a protein, each routed by protein range
    family-<r>    phase 1, per protein range: the family postings of that range's slots (`_family_join` on the
                  domain rows of the range, read with a filter that prunes row groups by `protein_uid`), routed by
                  nibble, and the canonical check of the range's slots (`_check_canonical`); every slot is in one
                  protein range, so both anti-joins are exact
    sort-<q>      phase 2, per bucket group: the bucket width from phase 1's summed row counts (the rule of `run`),
                  the buckets cut into groups of whole nibbles (one group at width 0), and the group's runs sorted and
                  written as `run` writes them; each bucket's files depend only on its rows, so they are `run`'s
    merge         the step `postings`: the sort parts' files linked (or copied) into place, checked against their
                  records, and the release's `release_def` as `run` writes it

The parts' runs live in a work directory under the scratch directory (`work_dir`); a record lists its files with
their sha256, so a part whose scratch is lost is made again outside run-step (`--redo`) and must reproduce it
(`part_problem`). Records hold no absolute path (AGENTS §4.3). Each part holds what one-process postings hold at a
time (one token row group, one DuckDB connection under the same memory limit), over a share of the rows.
"""

from __future__ import annotations

import argparse
import bisect
import hashlib
import json
import math
import os
import shutil
import sys
import tempfile
from collections.abc import Callable, Iterator
from pathlib import Path

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from biobox import catalog, ids, io, layout, ledger
from biobox.l1.genecall import DUCK_MEMORY_LIMIT, GENE_CALL_VERSION
from biobox.l3.tokens import (
    LEVELS,
    _assert_stage_domain_files,
    _domain_files,
    _scan,
    _sql_str,
    _tape_files,
    n_ranges,
    tape_version_of,
)
from biobox.registry.schemas import ARTIFACTS, table

EST_POSTING_ROW = 36  # zstd bytes per posting row, measured 35.74 (rL.2, pod wilkcomp02, 2026-11-10, scripts/stress/postings_bytes.py; the earlier estimate was 20), rounded up to an int; cuts parts, picks width
_ROUTE_OPEN_FILES = 64  # max Parquet writers open at once when routing `_family_run` ranges (stays well under RLIMIT_NOFILE=1024; card B-62)
_ROUTE_HELD_ROWS = 262_144  # rows buffered across open writers during routing; bounds Python memory
_RUN_MAX_ROWS = 50_000_000  # rows per coalesced run/canon Parquet file in `_explode_runs` (~400 row groups; card B-62)
_MAX_READ_FILES = 64  # max Parquet files handed to one DuckDB `read_parquet([...])` call (card B-62)
_LISTS = ("feature_uids", "start_bps", "end_bps", "strands")
_TOKENS = tuple(f"{lvl}_tokens" for lvl in LEVELS)
_FAMILY, _CLUSTERS = "family_tokens", tuple(c for c in _TOKENS if c != "family_tokens")
_CANON_SCHEMA = pa.schema([table("tape_tokens").schema.field("contig_uid"), pa.field("ordinal", pa.uint32()),
                           pa.field("token_id", pa.uint64())])  # a canonical family on a slot (card B-21)

# Card B-79a: the estimate of postings in one process, CPU-minutes per million tape slots: r26.11.4's postings step
# took 124.705671 CPU-minutes (measured, wilkcomp02, runs/stage=r26.11.4/postings.json) for 310,002,845 genes, its
# slots (measured, planning/tasks/STATUS.md; the tape version of the gene caller alone, one slot per gene), so
# 0.4023 (derived: 124.705671 / 310.002845).
POSTINGS_CPU_MIN_PER_M_SLOTS = 124.705671 / 310.002845
# The share of that estimate each step of postings in parts takes (estimate): from the one-process profile of the
# synthetic store of card B-46 (1.2 M slots, wilkcomp02, 2026-12-02, cProfile: explode and check 2.3 s, family
# routing and joins 6.6 s, sort and write ~7.5 s of 17.7 s, measured), with the slot routing moved into explode;
# they sum to 1.1, a margin for what the parts read twice (the runs between the phases).
PHASE_SHARE = {"explode": 0.25, "family": 0.35, "sort": 0.45, "merge": 0.05}
PLAN_CPU_MIN = 0.5  # the plan reads footers and the dictionary's family sources (estimate)
# The CPU-minutes postings in one process may be estimated at before they run in parts, and the size a part is cut
# to (a policy, not a measurement): r26.11.4 (124.7 CPU-minutes) would run in 3 parts, ~1.1 Tbp in 8 (derived).
PART_TARGET_CPU_MIN = 60.0
MAX_PARTS = 16  # the sort parts take whole nibbles of the token's low byte: at most 16
NIBBLES = 16
PLAN_DIR = ARTIFACTS["postings_plan"].location  # l3/postings_plan
PHASES = ("explode", "family", "sort")
_SHARD_MARGIN = 0.8  # biobox.stage.SHARD_MARGIN: a part is estimated at no more than 80% of the budget


class _Peek:
    """(bucket, batch) pieces, consumed from the front; a piece can be split and its rest put back."""

    def __init__(self, it: Iterator[tuple[int, pa.RecordBatch]]):
        self._it, self._head = it, None

    def peek(self) -> tuple[int, pa.RecordBatch] | None:
        if self._head is None:
            self._head = next(self._it, None)
        return self._head

    def take(self, bucket: int, n: int) -> Iterator[pa.RecordBatch]:
        """Up to `n` rows of `bucket` from the front."""
        while n and (h := self.peek()) is not None and h[0] == bucket:
            b = h[1].slice(0, n)
            rest = h[1].slice(b.num_rows)
            self._head = (bucket, rest) if rest.num_rows else None
            n -= b.num_rows
            yield b


def _pieces(reader, names: list[str]) -> Iterator[tuple[int, pa.RecordBatch]]:
    """Each batch of the reader split where the bucket number (`bk`) changes, without `bk`."""
    for b in reader:
        if not b.num_rows:
            continue
        bk = b.column("bk").to_numpy(zero_copy_only=False)
        cuts = (np.flatnonzero(np.diff(bk)) + 1).tolist()
        cols = pa.RecordBatch.from_arrays([b.column(n) for n in names], names=names)
        for a, z in zip([0, *cuts], [*cuts, len(bk)]):
            yield int(bk[a]), cols.slice(a, z - a)


def _bucket_name(bk: int, width: int) -> str:
    """The partition value of bucket number `bk` (the low byte, or its high hex digit at width 1)."""
    return layout.bucket(bytes([bk << 4 if width == 1 else bk]), width)


_BUCKET_SQL = {0: "0", 1: "(token_id & 255) >> 4", 2: "token_id & 255"}  # the bucket number of a row at each width


def _write_buckets(reader, spec, base: Path, width: int, per_part: int,
                   done: Callable[[str, int], None] | None = None) -> tuple[int, int, int]:
    """Write the rows of `reader` (sorted by bucket number `bk`, then the sort key) as `run` writes them: per bucket,
    parts of `per_part` rows under `base/token_bucket=<b>/`. `done(rel, rows)` is told each file. Returns (files,
    buckets, rows)."""
    names = spec.schema.names
    n_files, n_buckets, written = 0, 0, 0
    src = _Peek(_pieces(reader or [], names))
    while (h := src.peek()) is not None:
        b, k = h[0], 0
        rel_dir = f"token_bucket={_bucket_name(b, width)}"
        while (h := src.peek()) is not None and h[0] == b:
            rel = f"{rel_dir}/part-{k}.parquet"
            rows = io.write_table(src.take(b, per_part), spec, base / rel)["rows"]
            written += rows
            if done is not None:
                done(rel, rows)
            k += 1
        n_files += k
        n_buckets += 1
    return n_files, n_buckets, written


_TAPE_COLS = ("contig_uid", "contig_len", "is_circular", "n_slots", *_LISTS)
_TOK_COLS = ("contig_uid", *_TOKENS)
_TOK_SCHEMA = pa.schema([table("tape_tokens").schema.field(c) for c in _TOK_COLS])


def _tape_schema(cols: tuple[str, ...]) -> pa.Schema:
    return pa.schema([table("contig_tapes").schema.field(c) for c in cols])


_TAPE_SCHEMA = _tape_schema(_TAPE_COLS)


def _leaf(pf: pq.ParquetFile, path: str) -> int | None:
    """The Parquet column index of the leaf whose path is `path` or starts with `path.`, or None."""
    md = pf.metadata
    return next((j for j in range(md.num_columns)
                 if md.schema.column(j).path == path or md.schema.column(j).path.startswith(path + ".")), None)


class _TapeCursor:
    """One tape file, read one row group at a time and consumed from the front in `contig_uid` order. With `lo`
    (card B-79a), rows before `contig_uid` `lo` are passed over: whole row groups by the footer's statistics on
    `contig_uid` (the table's sort key), the rest of the first row group read by bisection."""

    def __init__(self, path: Path, lo: bytes | None = None, cols: tuple[str, ...] = _TAPE_COLS):
        self._pf = pq.ParquetFile(path)
        self._cols, self._schema, self._lo = list(cols), _tape_schema(cols), lo
        self._next, self._t, self._uids, self._off = 0, None, [], 0
        j = None if lo is None else _leaf(self._pf, "contig_uid")
        while j is not None and self._next < self._pf.metadata.num_row_groups:
            st = self._pf.metadata.row_group(self._next).column(j).statistics
            if st is None or not st.has_min_max or st.max >= lo:
                break
            self._next += 1

    def _load(self) -> bool:
        """Whether a row remains (the next row group is read when the current one is used up)."""
        while self._t is None or self._off == self._t.num_rows:
            if self._next == self._pf.metadata.num_row_groups:
                return False
            t = self._pf.read_row_group(self._next, columns=self._cols)
            self._t = t.select(self._cols).cast(self._schema)
            self._uids, self._next = self._t.column("contig_uid").to_pylist(), self._next + 1
            self._off = 0 if self._lo is None else bisect.bisect_left(self._uids, self._lo)
        return True

    def through(self, hi: bytes) -> list[pa.Table]:
        """The rows from the front up to and including `contig_uid` `hi`."""
        out = []
        while self._load():
            end = bisect.bisect_right(self._uids, hi, self._off)
            if end > self._off:
                out.append(self._t.slice(self._off, end - self._off))
            self._off = end
            if end < len(self._uids):
                break
        return out

    def first(self) -> bytes | None:
        return self._uids[self._off] if self._load() else None


def _paired(tape_files: list[Path], tok_groups: list[tuple[Path, int]], lo: bytes | None = None,
            hi: bytes | None = None, cols: tuple[str, ...] = _TAPE_COLS) -> Iterator[tuple[pa.Table, pa.Table]]:
    """(tape rows, tape-token rows) of each tape-token row group of `tok_groups` (in `contig_uid` order), the same
    contigs in the same order. The tape files are cursors from `lo`; a tape before `hi` without tape tokens, or rows
    that do not pair up, are a RuntimeError (card B-29; card B-79a: a contig range [lo, hi))."""
    cursors = [_TapeCursor(f, lo, cols) for f in tape_files]
    schema, files = _tape_schema(cols), {}
    for f, i in tok_groups:
        pf = files[f] if f in files else files.setdefault(f, pq.ParquetFile(f))
        k = pf.read_row_group(i, columns=list(_TOK_COLS)).select(list(_TOK_COLS)).cast(_TOK_SCHEMA)
        if not k.num_rows:
            continue
        ku = k.column("contig_uid").to_pylist()
        pieces = [p for c in cursors for p in c.through(ku[-1])]
        t = pa.concat_tables(pieces) if pieces else schema.empty_table()
        tu = t.column("contig_uid").to_pylist()
        order = sorted(range(len(tu)), key=tu.__getitem__)
        if order != list(range(len(tu))):
            t, tu = t.take(pa.array(order, pa.int64())), [tu[j] for j in order]
        if tu != ku:
            at = next((a for a, b in zip(tu, ku) if a != b), max(tu, ku, key=len)[min(len(tu), len(ku))])
            raise RuntimeError(f"contig {at.hex()}: tapes and tape tokens do not pair up in {Path(f).name}, row group {i}")
        yield t, k
    left = next((u for c in cursors if (u := c.first()) is not None and (hi is None or u < hi)), None)
    if left is not None:
        raise RuntimeError(f"contig {left.hex()}: a tape without tape tokens")


def _explode_runs(tape_files: list[Path], tok_files: list[Path], spec, out: Path
                  ) -> tuple[list[Path], int, list[Path]]:
    """The cluster postings, unsorted, as flat multi-row-group Parquet runs under `out`, and the
    canonical families of the slots (contig, ordinal, token) as coalesced runs beside them; returns
    the posting runs, their row count and the canonical runs (cards B-29, B-21, B-62).

    The tape tokens (sorted by `contig_uid` across their parts) are read one row group at a time; each
    tape file is a cursor in `contig_uid` order, so the tape rows of a token row group are the rows up to
    its last contig in every tape file, and each file is read once. A token row group holds at most
    131,072 slots (AGENTS §4.6), so only that and one row group per tape file are held at a time.
    Exploded batches are coalesced into multi-row-group Parquet files of at most `_RUN_MAX_ROWS` rows
    so the file count stays small and O(1) descriptors are held open (card B-62).
    Called after `_check`; tapes and tokens that still do not pair up are a RuntimeError.
    """
    out.mkdir(parents=True)
    runs, n, canons = [], 0, []
    run_w = canon_w = None
    run_rows = canon_rows = 0
    groups = [(f, i) for f in tok_files for i in range(pq.ParquetFile(f).metadata.num_row_groups)]
    try:
        for t, k in _paired(tape_files, groups):
            posts, canon = _explode(t, k, spec)
            n += posts.num_rows
            if posts.num_rows:
                if run_w is None or run_rows >= _RUN_MAX_ROWS:
                    if run_w is not None:
                        run_w.close()
                    p = out / f"run-{len(runs):06d}.parquet"
                    runs.append(p)
                    run_w = pq.ParquetWriter(p, spec.schema, compression="zstd", compression_level=1)
                    run_rows = 0
                run_w.write_table(posts, row_group_size=io.ROW_GROUP_ROWS)
                run_rows += posts.num_rows
            if canon.num_rows:
                if canon_w is None or canon_rows >= _RUN_MAX_ROWS:
                    if canon_w is not None:
                        canon_w.close()
                    p = out / f"canon-{len(canons):06d}.parquet"
                    canons.append(p)
                    canon_w = pq.ParquetWriter(p, _CANON_SCHEMA, compression="zstd", compression_level=1)
                    canon_rows = 0
                canon_w.write_table(canon, row_group_size=io.ROW_GROUP_ROWS)
                canon_rows += canon.num_rows
    finally:
        if run_w is not None:
            run_w.close()
        if canon_w is not None:
            canon_w.close()
    return runs, n, canons


def _coalesce_parquet(files: list[Path], schema: pa.Schema, out_dir: Path, prefix: str,
                      max_files: int = _MAX_READ_FILES, remove: bool = True) -> list[Path]:
    """Ensure `files` has at most `max_files` Parquet files by streaming groups into multi-row-group files
    (at most 2 descriptors open at once), removing consumed inputs unless `remove` is False (card B-62)."""
    if len(files) <= max_files:
        return files
    out_dir.mkdir(parents=True, exist_ok=True)
    group_size = (len(files) + max_files - 1) // max_files
    merged: list[Path] = []
    for idx, lo in enumerate(range(0, len(files), group_size)):
        chunk = files[lo:lo + group_size]
        if len(chunk) == 1:
            merged.append(chunk[0])
            continue
        dst = out_dir / f"{prefix}-{idx:06d}.parquet"
        w = pq.ParquetWriter(dst, schema, compression="zstd", compression_level=1)
        try:
            for src in chunk:
                pf = pq.ParquetFile(src)
                for rg in range(pf.metadata.num_row_groups):
                    w.write_table(pf.read_row_group(rg))
                del pf
                if remove:
                    src.unlink()
        finally:
            w.close()
        merged.append(dst)
    return merged


def _explode(t: pa.Table, k: pa.Table, spec, with_pu: bool = False) -> tuple[pa.Table, pa.Table]:
    """The cluster postings of tape rows `t` and their tape-token rows `k` (the same contigs in the same
    order), level by level in slot order: a row per slot and non-null token, with its 0-based `ordinal`;
    and the canonical family of each slot that has one, as (contig_uid, ordinal, token_id) (card B-21:
    family postings come from the domains, `_family_run`), with the slot's protein as `pu` when `with_pu`
    (`t` must then hold `protein_uids`; card B-79a routes the canonical families by protein range)."""
    col = lambda tbl, c: tbl.column(c).combine_chunks()  # noqa: E731
    lens = pc.list_value_length(col(t, "feature_uids")).to_numpy(zero_copy_only=False).astype(np.int64)
    for tbl, c in [(t, c) for c in _LISTS] + [(k, c) for c in _TOKENS]:
        if not np.array_equal(pc.list_value_length(col(tbl, c)).to_numpy(zero_copy_only=False), lens):
            raise RuntimeError(f"{c}: lists of another length than the tape's feature_uids")
    parent = np.repeat(np.arange(len(lens), dtype=np.int64), lens)
    ordinal = np.arange(len(parent), dtype=np.int64) - np.repeat(np.cumsum(lens) - lens, lens)
    flat = {c: col(t, c).flatten() for c in _LISTS}
    per_contig = {c: col(t, c) for c in ("contig_uid", "n_slots", "is_circular", "contig_len")}

    def valid(c: str) -> tuple[pa.Array, np.ndarray]:
        tok = col(k, c).flatten()
        return tok, np.flatnonzero(tok.is_valid().to_numpy(zero_copy_only=False))

    tok, keep = valid(_FAMILY)
    canon = pa.Table.from_arrays([per_contig["contig_uid"].take(pa.array(parent[keep], pa.int64())),
                                  pa.array(ordinal[keep]), tok.take(pa.array(keep, pa.int64()))],
                                 names=_CANON_SCHEMA.names).cast(_CANON_SCHEMA)
    if with_pu:
        canon = canon.append_column("pu", col(t, "protein_uids").flatten().take(pa.array(keep, pa.int64())))
    levels = []
    for c in _CLUSTERS:
        tok, keep = valid(c)
        idx, p = pa.array(keep, pa.int64()), pa.array(parent[keep], pa.int64())
        arrays = {"token_id": tok.take(idx), "contig_uid": per_contig["contig_uid"].take(p),
                  "ordinal": pa.array(ordinal[keep]), "seg_idx": pa.array(np.zeros(len(keep), np.uint16)),
                  "feature_uid": flat["feature_uids"].take(idx), "start": flat["start_bps"].take(idx),
                  "end": flat["end_bps"].take(idx), "strand": flat["strands"].take(idx),
                  "n_slots": per_contig["n_slots"].take(p), "is_circular": per_contig["is_circular"].take(p),
                  "contig_len": per_contig["contig_len"].take(p)}
        levels.append(pa.Table.from_arrays([arrays[n] for n in spec.schema.names], names=spec.schema.names)
                      .cast(spec.schema))
    return pa.concat_tables(levels), canon


def _tape_src(tape_files: list[Path]) -> str:
    return _scan(tape_files, "contig_uid, contig_len, is_circular, n_slots, protein_uids, " + ", ".join(_LISTS),
                 "NULL::BLOB AS contig_uid, NULL::BIGINT AS contig_len, NULL::BOOLEAN AS is_circular, "
                 "NULL::UINTEGER AS n_slots, NULL::BLOB[] AS protein_uids, NULL::BLOB[] AS feature_uids, "
                 "NULL::UINTEGER[] AS start_bps, NULL::UINTEGER[] AS end_bps, NULL::TINYINT[] AS strands")


def _cluster_counts(con) -> dict[str, int]:
    """The non-null cluster tokens of the view `toks`, by level (one posting each)."""
    counts = con.execute("SELECT " + ", ".join(
        f"coalesce(sum(len(list_filter({c}, lambda x: x IS NOT NULL))), 0)" for c in _CLUSTERS) + " FROM toks").fetchall()[0]
    return {c.removesuffix("_tokens"): int(n) for c, n in zip(_CLUSTERS, counts)}


def _width(prefix_width: int | None, n_rows: int) -> int:
    """The bucket width of `n_rows` posting rows: `prefix_width`, else `layout.prefix_width` of their estimate."""
    return (layout.prefix_width(EST_POSTING_ROW * n_rows) if prefix_width is None else prefix_width) if n_rows else 0


def run(root: Path, release: str, stages: list[str], gene_call_version: str = GENE_CALL_VERSION,
        producers: list[str] | None = None, prefix_width: int | None = None,
        max_file_bytes: int = layout.MAX_FILE_BYTES, tmp=None, memory_limit: str = DUCK_MEMORY_LIMIT,
        out: Path | None = None) -> dict:
    """Write the release's postings for the tape version of `producers` (default: the gene-call producer).

    Reads the tapes of that tape version for `stages`, the release's stages (card B-25; a listed stage
    without tapes raises FileNotFoundError, and they must be the stages of the release's `release_def`),
    its `tape_tokens` and `token_dict` of `release` (written by `biobox.l3.tokens.run`), and the domains of
    the release's family libraries in `stages` (card B-21). `prefix_width` overrides
    the bucket width; `tmp` holds DuckDB's private scratch directory (system temp by default; never
    the data root nor `out`); `memory_limit` is DuckDB's cap (a test passes a smaller one, scaled with
    its store).

    Inputs are read from `root`; the postings and (when the root has none) the `release_def` are written
    under `out` (default `root`; card C-08). Refuses, before any work, when the release's postings of this
    tape version already hold a file in `root` or `out`.
    """
    root = Path(root)
    out = root if out is None else Path(out)
    stages = catalog.check_stages(stages)
    if prefix_width not in (None, 0, 1, 2):
        raise ValueError(f"prefix_width {prefix_width}: must be 0, 1 or 2")
    ledger.check_scratch(tmp, root, out)
    tv = tape_version_of(gene_call_version, producers)
    tape_files = _tape_files(root, tv, stages)
    tok_dir = root / f"l3/tape_tokens/tape_version={tv}/release={release}"
    tok_files = io.part_files(tok_dir)
    if not tok_files:
        raise FileNotFoundError(f"{tok_dir}: no tape_tokens for tape version {tv} and release {release}; "
                                "run biobox.l3.tokens first")
    rel_base = f"l3/token_postings/release={release}/tape_version={tv}"
    catalog.verify_release_def(root, release, stages)  # a disagreeing definition is named before a refusal
    ledger.refuse_written(root, out, [rel_base], f"postings of release {release}")
    base = out / rel_base
    catalog.define_release(root, release, stages, out=out)

    tape_src = _tape_src(tape_files)
    tok_src = _scan(tok_files, "contig_uid, " + ", ".join(_TOKENS), "")
    dict_files = io.part_files(root / f"l3/token_dict/release={release}")
    spec = table("token_postings")
    scratch = Path(tempfile.mkdtemp(prefix="biobox-postings-", dir=tmp))
    con = duckdb.connect(config={"threads": 1, "memory_limit": io.duck_memory_limit(memory_limit),
                                 "temp_directory": str(scratch / "duckdb"), "preserve_insertion_order": True})
    try:
        con.execute(f"CREATE VIEW tapes AS SELECT * FROM {tape_src}")
        con.execute(f"CREATE VIEW toks AS SELECT * FROM {tok_src}")
        _check(con)
        fam_run = scratch / "family.parquet"
        n_fam = _family_run(con, root, release, stages, dict_files, spec, fam_run, memory_limit, scratch)
        # rows per level: one family row per included domain on a slot; the non-null cluster tokens (every token
        # row has a tape of the same length, by _check)
        by_level = {"family": n_fam, **_cluster_counts(con)}
        n_rows = sum(by_level.values())
        width = _width(prefix_width, n_rows)
        bk = _BUCKET_SQL[width]
        runs, exploded, canons = _explode_runs(tape_files, tok_files, spec, scratch / "runs")
        if exploded != n_rows - n_fam:
            raise RuntimeError(f"token_postings: exploded {exploded} rows, the tape tokens hold {n_rows - n_fam}")
        canons = _coalesce_parquet(canons, _CANON_SCHEMA, scratch / "merged", "canon",
                                   max_files=max(1, _MAX_READ_FILES - (1 if n_fam else 0)))
        _check_canonical(con, canons, [fam_run] if n_fam else [])
        runs = _coalesce_parquet(runs, spec.schema, scratch / "merged", "run",
                                 max_files=max(1, _MAX_READ_FILES - (1 if n_fam else 0)))
        runs += [fam_run] if n_fam else []
        per_part = max(1, max_file_bytes // EST_POSTING_ROW)  # layout.cut on rows of equal estimated size
        # the flat runs, sorted by (bucket, sort key) in one statement: DuckDB's sort spills
        reader = con.sql(f"SELECT ({bk})::BIGINT AS bk, * FROM read_parquet([{', '.join(_sql_str(r) for r in runs)}], "
                         "hive_partitioning = false) ORDER BY bk, token_id, contig_uid, ordinal, seg_idx"
                         ).to_arrow_reader(io.ROW_GROUP_ROWS) if runs else None
        try:
            n_files, n_buckets, written = _write_buckets(reader, spec, base, width, per_part)
            if not n_files:
                written += io.write_table([], spec, base / f"token_bucket={layout.ALL}/part-0.parquet")["rows"]
                n_files = n_buckets = 1
        finally:
            if reader is not None:
                reader.close()
    finally:
        con.close()
        shutil.rmtree(scratch, ignore_errors=True)
    if written != n_rows:
        raise RuntimeError(f"token_postings: wrote {written} rows, the tape tokens and domains hold {n_rows}")
    return {"rows": n_rows, "rows_by_level": by_level, "buckets": n_buckets, "files": n_files, "tape_version": tv}


def _route(con, sql: str, paths: list[Path], open_files: int = _ROUTE_OPEN_FILES) -> None:
    """Stream `sql` into `paths` by its `_r` column (without `_r`), opening at most `open_files`
    Parquet writers at once and holding at most `_ROUTE_HELD_ROWS` rows in Python (card B-62)."""
    for lo in range(0, len(paths), open_files):
        group = paths[lo:lo + open_files]
        reader = con.sql(sql).to_arrow_reader(io.ROW_GROUP_ROWS)
        schema = pa.schema([f for f in reader.schema if f.name != "_r"])
        writers, held, n_held = [], [[] for _ in group], [0] * len(group)
        per = max(1024, _ROUTE_HELD_ROWS // len(group))

        def flush(i: int) -> None:
            if held[i]:
                writers[i].write_table(pa.Table.from_batches(held[i], schema=schema))
                held[i].clear()
                n_held[i] = 0

        try:
            writers += [pq.ParquetWriter(p, schema, compression="zstd", compression_level=1) for p in group]
            for b in reader:
                if not b.num_rows:
                    continue
                r = b.column("_r").to_numpy(zero_copy_only=False).astype(np.int64) - lo
                order = np.argsort(r, kind="stable")
                cut = np.searchsorted(r[order], np.arange(len(group) + 1))
                if cut[0] == cut[-1]:
                    continue
                body = b.drop_columns(["_r"]).take(pa.array(order[cut[0]:cut[-1]]))
                for i in np.flatnonzero(np.diff(cut)):
                    held[i].append(body.slice(cut[i] - cut[0], cut[i + 1] - cut[i]))
                    n_held[i] += int(cut[i + 1] - cut[i])
                    if n_held[i] >= per:
                        flush(i)
            for i in range(len(group)):
                flush(i)
        finally:
            reader.close()
            for w in writers:
                w.close()


def _stream_family_sql(con, sql: str, release: str, spec, write: Callable[[pa.RecordBatch], None]) -> int:
    """Stream one family-postings SQL statement to `write`, refusing any domain without a family token."""
    names = spec.schema.names
    n = 0
    reader = con.sql(sql).to_arrow_reader(io.ROW_GROUP_ROWS)
    try:
        for b in reader:
            if not b.num_rows:
                continue
            if b.column("token_id").null_count:
                j = b.column("token_id").is_null().to_numpy(zero_copy_only=False).argmax()
                r = {c: b.column(c)[j].as_py() for c in ("contig_uid", "ordinal", "_lib", "_acc")}
                raise ValueError(f"contig {bytes(r['contig_uid']).hex()}, slot {r['ordinal']}: an included domain of "
                                 f"{r['_lib']} {r['_acc']} has no family token in the token_dict of release {release} "
                                 "(the domains changed after biobox.l3.tokens ran)")
            batch = io.conform(pa.RecordBatch.from_arrays([b.column(c) for c in names], names=names), spec)
            write(batch)
            n += batch.num_rows
    finally:
        reader.close()
    return n


# the tapes' slots unnested side by side, with a 0-based ordinal (no list is repeated per slot)
_SLOT_SQL = ("SELECT contig_uid, n_slots, is_circular, contig_len, unnest(protein_uids) AS pu, "
             "unnest(range(len(protein_uids))) AS ordinal, unnest(feature_uids) AS feature_uid, "
             "unnest(start_bps) AS start, unnest(end_bps) AS \"end\", unnest(strands) AS strand FROM tapes")


def _family_join(con, release: str, spec, dicts: str, dom_sql: str, slot_sql: str, n_dom: int, n_slots: int,
                 memory_limit: str, fam_dir: Path, write: Callable[[pa.RecordBatch], None]) -> int:
    """The family postings of the slots of `slot_sql` (contig_uid, n_slots, is_circular, contig_len, pu, ordinal,
    feature_uid, start, end, strand) from the domain rows of `dom_sql` (lib, protein_uid, model_acc, env_start),
    streamed to `write`; returns their count (cards B-21, B-62, B-79a).

    Each protein's distinct included domains (library, model, envelope start) are ranked by envelope start, then
    token id, then library and accession, from 0: that is `seg_idx`. When `max(n_dom, n_slots)` exceeds what fits in
    one DuckDB hash join at `memory_limit` (`tokens.n_ranges`), both are routed into `k` protein ranges by
    `hash(protein_uid) % k` under `fam_dir` and joined one range at a time."""
    k = n_ranges(max(n_dom, n_slots), memory_limit)
    f = f"f AS (SELECT token_id, source, key FROM {dicts} WHERE level = 'family')"
    g = ("g AS (SELECT d.protein_uid, d.lib, d.model_acc, f.token_id, row_number() OVER (PARTITION BY d.protein_uid "
         "      ORDER BY d.env_start, f.token_id, d.lib, d.model_acc) - 1 AS seg_idx "
         "      FROM d LEFT JOIN f ON f.source = d.lib AND f.key = d.model_acc)")
    sel = ("SELECT g.token_id, s.contig_uid, s.ordinal, g.seg_idx, s.feature_uid, s.start, s.\"end\", s.strand, "
           "s.n_slots, s.is_circular, s.contig_len, g.lib AS _lib, g.model_acc AS _acc ")
    if k == 1:
        return _stream_family_sql(
            con, f"WITH d AS (SELECT DISTINCT protein_uid, env_start, lib, model_acc FROM ({dom_sql})), {f}, {g}, "
                 f"s AS ({slot_sql}) {sel}FROM s JOIN g ON g.protein_uid = s.pu", release, spec, write)
    fam_dir.mkdir(parents=True, exist_ok=True)
    dom_paths = [fam_dir / f"dom-{r:05d}.parquet" for r in range(k)]
    slot_paths = [fam_dir / f"slot-{r:05d}.parquet" for r in range(k)]
    _route(con, f"SELECT hash(protein_uid) % {k} AS _r, lib, protein_uid, model_acc, env_start FROM ({dom_sql})",
           dom_paths)
    _route(con, f"SELECT hash(pu) % {k} AS _r, contig_uid, n_slots, is_circular, contig_len, pu, ordinal, "
                f"feature_uid, start, \"end\", strand FROM ({slot_sql}) WHERE pu IS NOT NULL", slot_paths)
    n = 0
    for r in range(k):
        dp, sp = dom_paths[r], slot_paths[r]
        try:
            if pq.ParquetFile(dp).metadata.num_rows and pq.ParquetFile(sp).metadata.num_rows:
                n += _stream_family_sql(
                    con, f"WITH d AS (SELECT DISTINCT protein_uid, env_start, lib, model_acc "
                         f"FROM read_parquet({_sql_str(dp)}, hive_partitioning = false)), {f}, {g} "
                         f"{sel}FROM read_parquet({_sql_str(sp)}, hive_partitioning = false) s "
                         "JOIN g ON g.protein_uid = s.pu", release, spec, write)
        finally:
            dp.unlink(missing_ok=True)
            sp.unlink(missing_ok=True)
    return n


def _family_libs(con, dict_files: list[Path]) -> list[str]:
    """The release's family sources: the libraries `token_dict` names at the family level, by name."""
    if not dict_files:
        return []
    dicts = _scan(dict_files, "token_id, level, source, key", "")
    return [lib for (lib,) in con.execute(f"SELECT DISTINCT source FROM {dicts} WHERE level = 'family' "
                                          "ORDER BY source").fetchall()]


def _lib_sql(lib: str, files: list[Path], where: str = "true") -> str:
    return (f"SELECT {_sql_str(lib)} AS lib, protein_uid, model_acc, env_start FROM read_parquet("
            f"[{', '.join(_sql_str(f) for f in files)}], hive_partitioning = false) WHERE {where}")


def _family_run(con, root: Path, release: str, stages: list[str], dict_files: list[Path], spec, path: Path,
                memory_limit: str = DUCK_MEMORY_LIMIT, scratch: Path | None = None) -> int:
    """Write the family postings, unsorted, to the flat run `path` and return their count (cards B-21, B-62).

    The family sources are the libraries `token_dict` names at the family level (none without a
    dictionary); their domain files of `stages` are read. Each protein's distinct included domains
    (library, model, envelope start; a domain found in two stages is one) are ranked by envelope start,
    then token id (library precedence, then accession in code point order: `biobox.l3.tokens` ranks keys
    so), from 0: that is `seg_idx`. The slots come from the tapes' lists unnested side by side, so no
    list is repeated per slot. A domain on a slot whose model has no family token raises ValueError.

    Bounded memory (card B-62): when `max(n_dom, n_slots)` exceeds what fits in one DuckDB hash join
    at `memory_limit` (`tokens.n_ranges`), domain rows and unnested protein slots are routed into `k`
    independent protein ranges by `hash(protein_uid) % k` and joined one range at a time (`_family_join`).
    """
    libs = _family_libs(con, dict_files)
    lib_files = [(lib, _assert_stage_domain_files(files)) for lib in libs if (files := _domain_files(root, lib, stages))]
    if not lib_files:
        return 0
    n_dom = sum(pq.ParquetFile(f).metadata.num_rows for _, files in lib_files for f in files)
    if not n_dom:
        return 0
    (n_slots,), = con.execute("SELECT coalesce(sum(n_slots), 0) FROM tapes").fetchall()
    if not n_slots:
        return 0
    dicts = _scan(dict_files, "token_id, level, source, key", "")
    writer: list[pq.ParquetWriter] = []

    def write(batch: pa.RecordBatch) -> None:
        if not writer:
            writer.append(pq.ParquetWriter(path, spec.schema, compression="zstd", compression_level=1))
        writer[0].write_batch(batch)

    try:
        return _family_join(con, release, spec, dicts, " UNION ALL ".join(_lib_sql(lib, fs) for lib, fs in lib_files),
                            _SLOT_SQL, n_dom, n_slots, memory_limit,
                            (path.parent if scratch is None else scratch) / "fam", write)
    finally:
        for w in writer:
            w.close()


def _check_canonical(con, canons: list[Path], fams: list[Path]) -> None:
    """Refuse tape tokens and family postings that disagree (card B-21): a slot whose canonical family in
    `tape_tokens` is none of its family postings, or a slot with family postings and no canonical family.
    Names the first such contig. Two anti-joins over flat runs (one row per family slot, one per posting)."""
    def src(files: list[Path]) -> str:
        if not files:
            return "(SELECT NULL::BLOB AS contig_uid, NULL::UINTEGER AS ordinal, NULL::UBIGINT AS token_id WHERE false)"
        return (f"(SELECT contig_uid, ordinal, token_id FROM read_parquet([{', '.join(_sql_str(f) for f in files)}], "
                "hive_partitioning = false))")

    canon, fam = src(canons), src(fams)
    bad = con.execute(f"SELECT c.contig_uid, c.ordinal, c.token_id FROM {canon} c ANTI JOIN {fam} f "
                      "ON f.contig_uid = c.contig_uid AND f.ordinal = c.ordinal AND f.token_id = c.token_id "
                      "ORDER BY 1, 2 LIMIT 1").fetchall()
    if bad:
        cu, i, tid = bad[0]
        raise ValueError(f"contig {bytes(cu).hex()}, slot {i}: its canonical family token {tid} in tape_tokens is on no "
                         "included domain of the slot's protein (the domains changed after biobox.l3.tokens ran)")
    bad = con.execute(f"SELECT f.contig_uid, f.ordinal FROM {fam} f ANTI JOIN {canon} c "
                      "ON c.contig_uid = f.contig_uid AND c.ordinal = f.ordinal ORDER BY 1, 2 LIMIT 1").fetchall()
    if bad:
        cu, i = bad[0]
        raise ValueError(f"contig {bytes(cu).hex()}, slot {i}: family postings from its domains but no canonical "
                         "family in tape_tokens (the domains changed after biobox.l3.tokens ran)")


def _check(con) -> None:
    """Refuse a contig whose tape and token lists disagree: a token row without a tape, a tape without a
    token row, a contig twice, or lists of another length than the tape's slots. Names the first contig.

    The join holds list lengths, not lists (card B-29: joined whole, the token lists were a 340 MB hash
    table at rL.3's 12 M slots, measured)."""
    tape_lists = (*_LISTS, "protein_uids")  # protein_uids: the family postings unnest it beside the others (B-21)
    lens = " OR ".join([f"t.{c} <> t.n_slots" for c in tape_lists] + [f"k.{c} <> t.n_slots" for c in _TOKENS])
    bad = con.execute(
        "SELECT coalesce(t.contig_uid, k.contig_uid) AS cu, t.contig_uid IS NULL AS no_tape, "
        "k.contig_uid IS NULL AS no_tokens "
        f"FROM (SELECT contig_uid, n_slots, {', '.join(f'len({c}) AS {c}' for c in tape_lists)} FROM tapes) t "
        f"FULL OUTER JOIN (SELECT contig_uid, {', '.join(f'len({c}) AS {c}' for c in _TOKENS)} FROM toks) k "
        f"ON k.contig_uid = t.contig_uid WHERE t.contig_uid IS NULL OR k.contig_uid IS NULL OR {lens} "
        "ORDER BY cu LIMIT 1").fetchall()
    if bad:
        cu, no_tape, no_tokens = bad[0]
        what = ("has tape tokens but no tape" if no_tape else "has a tape but no tape tokens" if no_tokens
                else "has token lists of another length than its tape's slots")
        raise ValueError(f"contig {bytes(cu).hex()} {what}")
    dup = con.execute("SELECT cu FROM (SELECT contig_uid AS cu FROM tapes UNION ALL SELECT contig_uid FROM toks) "
                      "GROUP BY cu HAVING count(*) > 2 ORDER BY cu LIMIT 1").fetchall()
    if dup:
        raise ValueError(f"contig {bytes(dup[0][0]).hex()} has more than one tape or tape-token row")


# --- postings in parts (card B-79a) --------------------------------------------------------------------------------


def cpu_min(slots: int) -> float:
    """CPU-minutes of postings in one process over `slots` tape slots (`POSTINGS_CPU_MIN_PER_M_SLOTS`, derived)."""
    return slots / 1e6 * POSTINGS_CPU_MIN_PER_M_SLOTS


def parts_for(slots: int, cpu_min_per_process: float, margin: float = _SHARD_MARGIN) -> int:
    """The parts postings over `slots` slots are cut into: 1 (one process) while the one-process estimate is within
    `PART_TARGET_CPU_MIN`, else enough for parts of about that size and for every phase's part to be within `margin`
    of the budget. Over `MAX_PARTS`, or a merge over the margin, is a ValueError."""
    whole = cpu_min(slots)
    if whole <= PART_TARGET_CPU_MIN:
        return 1
    cap = margin * cpu_min_per_process
    p = max(math.ceil(whole / PART_TARGET_CPU_MIN),
            math.ceil(max(PHASE_SHARE[x] for x in PHASES) * whole / cap))
    if p > MAX_PARTS or PHASE_SHARE["merge"] * whole > cap:
        raise ValueError(f"postings over {slots:,} slots are estimated at {whole:,.1f} CPU-minutes: {MAX_PARTS} parts "
                         f"cannot keep each step within {cap:g} CPU-minutes (card B-79a)")
    return p


def sort_groups(width: int, parts: int) -> list[list[int]]:
    """The nibbles (the high hex digit of a token's low byte) of each sort part: all in one at width 0 (one bucket),
    else `min(parts, 16)` groups of consecutive whole nibbles."""
    if width == 0:
        return [list(range(NIBBLES))]
    q = min(parts, NIBBLES)
    return [[h for h in range(NIBBLES) if h * q // NIBBLES == g] for g in range(q)]


def part_estimates(slots: int, parts: int, explode_slots: list[int] | None = None) -> dict:
    """CPU-minute estimates of the steps of postings in parts (`PHASE_SHARE` of `cpu_min(slots)`): the plan, each
    explode part by its slots (`explode_slots`, default `parts` equal shares), each family part and each sort part
    by an equal share, and the merge."""
    whole = cpu_min(slots)
    ex = explode_slots if explode_slots is not None else [slots / parts] * parts
    total = max(1, sum(ex))
    q = min(parts, NIBBLES)
    return {"plan": PLAN_CPU_MIN,
            "explode": [round(PHASE_SHARE["explode"] * whole * s / total, 3) for s in ex],
            "family": [round(PHASE_SHARE["family"] * whole / parts, 3)] * parts,
            "sort": [round(PHASE_SHARE["sort"] * whole / q, 3)] * q,
            "merge": round(PHASE_SHARE["merge"] * whole, 3)}


def plan_rel(release: str, tv: str) -> str:
    """The root-relative directory of the release's postings records for tape version `tv`."""
    return f"{PLAN_DIR}/release={release}/tape_version={tv}"


def work_dir(tmp: Path | str, root: Path | str, release: str, tv: str) -> Path:
    """The parts' runs: under `tmp`, in a `release=` directory (AGENTS §3.4: the runs hold release-local token ids),
    one per tape version and root."""
    key = hashlib.sha256(str(Path(root).resolve()).encode()).hexdigest()[:12]
    return Path(tmp) / "biobox-postings" / f"release={release}" / f"tape_version={tv}" / key


def _dumps(doc: dict) -> bytes:
    return (json.dumps(doc, sort_keys=True, indent=1) + "\n").encode()


def _write_json(path: Path, doc: dict) -> None:
    """`doc` as sorted-key JSON at `path`, written under a temporary name and renamed into place (AGENTS §3.9)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        raise FileExistsError(f"{path}: written once; refusing to overwrite")
    tmp = path.with_name(f".{path.name}.tmp-{os.getpid()}")
    tmp.write_bytes(_dumps(doc))
    os.replace(tmp, path)


def read_plan(root: Path, release: str, tv: str) -> tuple[dict, str]:
    """The published plan of the release's postings in parts and its sha256 (hex)."""
    p = Path(root) / plan_rel(release, tv) / "plan.json"
    if not p.is_file():
        raise FileNotFoundError(f"{p}: no plan of release {release}'s postings in parts; run the plan step first")
    data = p.read_bytes()
    return json.loads(data), hashlib.sha256(data).hexdigest()


def read_record(root: Path, release: str, tv: str, name: str) -> dict | None:
    p = Path(root) / plan_rel(release, tv) / f"{name}.json"
    return json.loads(p.read_text()) if p.is_file() else None


def _records(root: Path, release: str, tv: str, phase: str, n: int, plan_sha: str) -> list[dict]:
    """The published records of `phase`'s `n` parts, each of this plan; a missing one is a FileNotFoundError."""
    out = []
    for k in range(n):
        name = f"{phase}-{k:05d}"
        r = read_record(root, release, tv, name)
        if r is None:
            raise FileNotFoundError(f"{plan_rel(release, tv)}/{name}.json: postings part {name} is not published yet")
        if r.get("plan_sha256") != plan_sha:
            raise ValueError(f"{name}: its record is of another plan than the published one")
        out.append(r)
    return out


def _totals(a_recs: list[dict], b_recs: list[dict]) -> tuple[int, dict[str, int], list[int]]:
    """(rows, rows by level, rows by nibble) of phase 1's records."""
    by_level = {"family": sum(r["rows"] for r in b_recs),
                **{c.removesuffix("_tokens"): sum(r["rows"][c.removesuffix("_tokens")] for r in a_recs)
                   for c in _CLUSTERS}}
    nib = [sum(r["nibbles"][h] for r in a_recs + b_recs) for h in range(NIBBLES)]
    return sum(by_level.values()), by_level, nib


def phase_counts(root: Path, release: str, tv: str) -> dict:
    """The parts of each phase of the published plan: `sort` is None until every phase-1 part is published."""
    plan, sha = read_plan(root, release, tv)
    n = {"explode": len(plan["contig_parts"]), "family": plan["parts"], "sort": None}
    try:
        a = _records(root, release, tv, "explode", n["explode"], sha)
        b = _records(root, release, tv, "family", n["family"], sha)
    except FileNotFoundError:
        return n
    n["sort"] = len(sort_groups(_width(plan["prefix_width"], _totals(a, b)[0]), plan["parts"]))
    return n


def part_problem(root: Path, release: str, tv: str, name: str, tmp: Path | str) -> str | None:
    """Why part `name`'s runs in scratch are not those its published record lists (missing, another size or
    sha256), or None. A part without a record has no problem here: run-step runs it."""
    rec = read_record(root, release, tv, name)
    if rec is None:
        return None
    d = work_dir(tmp, root, release, tv) / name
    for rel, doc in sorted(rec["files"].items()):
        p = d / rel
        if not p.is_file():
            return f"misses {rel}"
        if p.stat().st_size != doc["bytes"]:
            return f"holds {rel} of {p.stat().st_size} bytes, not {doc['bytes']}"
        if ids.sha256_file(p).hex() != doc["sha256"]:
            return f"holds {rel} of another sha256 than its record's"
    return None


def _inputs_problem(root: Path, plan: dict) -> str | None:
    for kind, items in sorted(plan["inputs"].items()):
        for x in items:
            p = catalog.resolve_stage_file(root, x["path"])
            if not p.is_file() or p.stat().st_size != x["bytes"]:
                return f"{x['path']} ({kind}) is missing or changed since the plan"
    return None


def _key(h: str | None) -> bytes | None:
    return None if h is None else bytes.fromhex(h)


def _range_sql(col: str, lo: bytes | None, hi: bytes | None) -> str:
    """`lo <= col < hi` on a BLOB column (bytewise, as Parquet's statistics order it); open ends drop out."""
    terms = ([f"{col} >= from_hex('{lo.hex()}')"] if lo is not None else []) + \
            ([f"{col} < from_hex('{hi.hex()}')"] if hi is not None else [])
    return " AND ".join(terms) or "true"


def _bounds(parts: int) -> list[int]:
    """The lower bound of each protein range as the integer of a uid's first two bytes."""
    return [r * 65536 // parts for r in range(parts)]


def _bound_key(parts: int, r: int) -> bytes | None:
    """The lower bound of protein range `r` as bytes (None for the first and past the last)."""
    return None if r <= 0 or r >= parts else _bounds(parts)[r].to_bytes(2, "big")


def _protein_range(uids: pa.Array, parts: int) -> np.ndarray:
    """The protein range of each uid (16-byte BLOBs; a null goes to range 0)."""
    n = len(uids)
    if parts == 1 or not n:
        return np.zeros(n, np.int64)
    if isinstance(uids, pa.ChunkedArray):
        uids = uids.combine_chunks()
    if uids.null_count:
        uids = pc.fill_null(uids, pa.scalar(b"\x00" * 16, uids.type))
    if not pa.types.is_fixed_size_binary(uids.type):
        uids = uids.cast(pa.binary(16))
    w = uids.type.byte_width
    raw = np.frombuffer(uids.buffers()[1], np.uint8)[uids.offset * w:(uids.offset + n) * w].reshape(n, w)
    prefix = raw[:, 0].astype(np.int64) << 8 | raw[:, 1]
    return np.searchsorted(np.array(_bounds(parts), np.int64), prefix, side="right") - 1


def _nibble(token_ids: pa.Array) -> np.ndarray:
    return (token_ids.to_numpy(zero_copy_only=False).astype(np.uint64) & np.uint64(255)).astype(np.int64) >> 4


_TAPE_FIELD = table("contig_tapes").schema.field
_SLOT_SCHEMA = pa.schema([_TAPE_FIELD("contig_uid"), _TAPE_FIELD("n_slots"), _TAPE_FIELD("is_circular"),
                          _TAPE_FIELD("contig_len"), pa.field("pu", _TAPE_FIELD("protein_uids").type.value_type),
                          pa.field("ordinal", pa.int64()),
                          pa.field("feature_uid", _TAPE_FIELD("feature_uids").type.value_type),
                          pa.field("start", _TAPE_FIELD("start_bps").type.value_type),
                          pa.field("end", _TAPE_FIELD("end_bps").type.value_type),
                          pa.field("strand", _TAPE_FIELD("strands").type.value_type)])


def _slots_of(t: pa.Table) -> pa.Table:
    """The slots with a protein of tape rows `t` (holding `protein_uids`), as `_SLOT_SQL` unnests them."""
    col = lambda c: t.column(c).combine_chunks()  # noqa: E731
    lens = pc.list_value_length(col("feature_uids")).to_numpy(zero_copy_only=False).astype(np.int64)
    parent = np.repeat(np.arange(len(lens), dtype=np.int64), lens)
    ordinal = np.arange(len(parent), dtype=np.int64) - np.repeat(np.cumsum(lens) - lens, lens)
    pu = col("protein_uids").flatten()
    keep = np.flatnonzero(pu.is_valid().to_numpy(zero_copy_only=False))
    idx, p = pa.array(keep, pa.int64()), pa.array(parent[keep], pa.int64())
    arrays = [col("contig_uid").take(p), col("n_slots").take(p), col("is_circular").take(p), col("contig_len").take(p),
              pu.take(idx), pa.array(ordinal[keep], pa.int64())] + \
             [col(c).flatten().take(idx) for c in ("feature_uids", "start_bps", "end_bps", "strands")]
    return pa.Table.from_arrays(arrays, schema=_SLOT_SCHEMA)


class _Router:
    """Rows routed to one Parquet file per destination (`pattern.format(i)` under `d`, opened at its first row),
    holding at most about `_ROUTE_HELD_ROWS` rows before writing; rows keep their order within a file."""

    def __init__(self, d: Path, pattern: str, schema: pa.Schema, n: int):
        self.d, self.pattern, self.schema, self.n = d, pattern, schema, n
        self.writers: dict[int, pq.ParquetWriter] = {}
        self.held: dict[int, list[pa.Table]] = {}
        self.rows = [0] * n
        self.n_held = 0

    def write(self, t: pa.Table, dest: np.ndarray) -> None:
        if not t.num_rows:
            return
        order = np.argsort(dest, kind="stable")
        cut = np.searchsorted(dest[order], np.arange(self.n + 1))
        body = t.take(pa.array(order, pa.int64()))
        for i in np.flatnonzero(np.diff(cut)):
            piece = body.slice(int(cut[i]), int(cut[i + 1] - cut[i]))
            self.held.setdefault(int(i), []).append(piece)
            self.rows[i] += piece.num_rows
            self.n_held += piece.num_rows
        if self.n_held >= _ROUTE_HELD_ROWS:
            self.flush()

    def flush(self) -> None:
        for i in sorted(self.held):
            if i not in self.writers:
                self.writers[i] = pq.ParquetWriter(self.d / self.pattern.format(i), self.schema,
                                                   compression="zstd", compression_level=1)
            self.writers[i].write_table(pa.concat_tables(self.held[i]).cast(self.schema).combine_chunks(),
                                        row_group_size=io.ROW_GROUP_ROWS)
        self.held.clear()
        self.n_held = 0

    def close(self) -> dict[str, int]:
        """Flush and close; the files written and their rows."""
        try:
            self.flush()
        finally:
            for w in self.writers.values():
                w.close()
        return {self.pattern.format(i): self.rows[i] for i in sorted(self.writers)}

    def by_dest(self) -> list[int]:
        return list(self.rows)


def _fresh(work: Path, name: str) -> tuple[Path, Path]:
    """A new temporary directory for part `name` beside its final one (an earlier attempt's is removed first), and
    a private scratch directory (DuckDB's spill files under `duckdb/`, the part's own runs beside)."""
    work.mkdir(parents=True, exist_ok=True)
    for old in work.glob(f".{name}.*"):
        shutil.rmtree(old, ignore_errors=True)
    d, scratch = work / f".{name}.tmp-{os.getpid()}", work / f".{name}.scratch-{os.getpid()}"
    d.mkdir()
    scratch.mkdir()
    return d, scratch


def _connect(memory_limit: str, scratch: Path):
    return duckdb.connect(config={"threads": 1, "memory_limit": io.duck_memory_limit(memory_limit),
                                  "temp_directory": str(scratch / "duckdb"), "preserve_insertion_order": True})


def _file_docs(d: Path, rows: dict[str, int]) -> dict[str, dict]:
    return {rel: {"bytes": (d / rel).stat().st_size, "sha256": ids.sha256_file(d / rel).hex(), "rows": n}
            for rel, n in sorted(rows.items())}


def _finish(root: Path, out: Path, release: str, tv: str, name: str, d: Path, rec: dict, redo: bool,
            tmp: Path | str) -> dict:
    """Put part `name`'s runs in place and write its record into `out`; with `redo`, the runs must reproduce the
    published record's files (sha256, bytes and rows) and nothing is written into `out`."""
    if redo:
        want = read_record(root, release, tv, name)
        if want is None:
            raise FileNotFoundError(f"{name}: no published record to make its runs again to")
        if want["files"] != rec["files"]:
            shutil.rmtree(d, ignore_errors=True)
            raise RuntimeError(f"postings part {name}: made again, its runs differ from its published record; the "
                               "inputs are not those it was made from")
    final = work_dir(tmp, root, release, tv) / name
    shutil.rmtree(final, ignore_errors=True)
    os.replace(d, final)
    if not redo:
        _write_json(out / plan_rel(release, tv) / f"{name}.json", rec)
    return rec


def _start(root, out, release: str, gene_call_version: str, producers: list[str] | None, tmp) -> tuple:
    root = Path(root)
    out = root if out is None else Path(out)
    if tmp is None:
        raise ValueError("postings parts need tmp: the scratch directory their runs live in")
    ledger.check_scratch(tmp, root, out)
    tv = tape_version_of(gene_call_version, producers)
    plan, sha = read_plan(root, release, tv)
    why = _inputs_problem(root, plan)
    if why is not None:
        raise ValueError(f"postings of release {release}: {why}")
    return root, out, tv, plan, sha


def plan(root: Path, release: str, stages: list[str], gene_call_version: str = GENE_CALL_VERSION,
         producers: list[str] | None = None, *, parts: int, prefix_width: int | None = None,
         max_file_bytes: int = layout.MAX_FILE_BYTES, memory_limit: str = DUCK_MEMORY_LIMIT,
         out: Path | None = None) -> dict:
    """Write the plan of the release's postings in `parts` parts (module docstring) as `plan.json` under `out`.

    The same checks as `run`, before any work: the stages and their tapes, the tape tokens, the `release_def`, and a
    refusal when the release's postings (or a plan of them) already hold a file in `root` or `out`. The inputs are
    listed by root-relative path and size; the tape tokens' row groups (in `contig_uid` order) are cut into at most
    `parts` contig ranges of about equal slots."""
    root = Path(root)
    out = root if out is None else Path(out)
    stages = catalog.check_stages(stages)
    if prefix_width not in (None, 0, 1, 2):
        raise ValueError(f"prefix_width {prefix_width}: must be 0, 1 or 2")
    if not 1 <= parts <= MAX_PARTS:
        raise ValueError(f"parts {parts}: must be 1 to {MAX_PARTS}")
    tv = tape_version_of(gene_call_version, producers)
    tape_files = _tape_files(root, tv, stages)
    tok_dir = root / f"l3/tape_tokens/tape_version={tv}/release={release}"
    tok_files = io.part_files(tok_dir)
    if not tok_files:
        raise FileNotFoundError(f"{tok_dir}: no tape_tokens for tape version {tv} and release {release}; "
                                "run biobox.l3.tokens first")
    rel_base = f"l3/token_postings/release={release}/tape_version={tv}"
    catalog.verify_release_def(root, release, stages)
    ledger.refuse_written(root, out, [rel_base, plan_rel(release, tv)], f"postings of release {release}")
    dict_files = io.part_files(root / f"l3/token_dict/release={release}")
    con = duckdb.connect(config={"threads": 1})
    try:
        libs = _family_libs(con, dict_files)
    finally:
        con.close()
    doms = [(lib, f) for lib in libs for f in _assert_stage_domain_files(_domain_files(root, lib, stages))]

    def listed(files) -> list[dict]:
        return [{"path": catalog.root_rel_path(root, Path(f)), "bytes": Path(f).stat().st_size} for f in files]

    weights = []  # (file index, row group, slots) in contig_uid order
    for fi, f in enumerate(tok_files):
        pf = pq.ParquetFile(f)
        j = _leaf(pf, "nr90_tokens")
        for i in range(pf.metadata.num_row_groups):
            weights.append((fi, i, pf.metadata.row_group(i).column(j).num_values))
    n_a = max(1, min(parts, len(weights)))
    total = sum(w for _, _, w in weights)
    cuts, at, cum = [0], 0, 0
    for j in range(1, n_a):  # the first row group at which the slots before it reach j / n_a of all
        target = j * total // n_a
        while at < len(weights) and (cum < target or at <= cuts[-1]):
            cum += weights[at][2]
            at += 1
        if at < len(weights) and at > cuts[-1]:
            cuts.append(at)
    cuts.append(len(weights))
    contig_parts = []
    for a, z in zip(cuts, cuts[1:]):
        lo = None
        if a:
            fi, i, _ = weights[a]
            lo = pq.ParquetFile(tok_files[fi]).read_row_group(i, columns=["contig_uid"]).column(0)[0].as_py().hex()
        contig_parts.append({"lo": lo, "groups": [[fi, i] for fi, i, _ in weights[a:z]],
                             "slots": sum(w for _, _, w in weights[a:z])})
    if not contig_parts:
        contig_parts = [{"lo": None, "groups": [], "slots": 0}]
    est = part_estimates(total, parts, [cp["slots"] for cp in contig_parts])
    doc = {"version": 1, "release": release, "tape_version": tv, "stages": stages, "parts": parts,
           "prefix_width": prefix_width, "max_file_bytes": max_file_bytes, "memory_limit": memory_limit,
           "inputs": {"tapes": listed(tape_files), "tape_tokens": listed(tok_files), "token_dict": listed(dict_files),
                      "domains": [{**listed([f])[0], "lib": lib} for lib, f in doms]},
           "contig_parts": contig_parts, "slots": total,
           "cpu_min_estimate": {"plan": est["plan"], "explode": est["explode"], "family": est["family"],
                                "merge": est["merge"]}}
    _write_json(out / plan_rel(release, tv) / "plan.json", doc)
    return {"parts": parts, "explode": len(contig_parts), "family": parts, "slots": total, "tape_version": tv}


def explode(root: Path, release: str, part: int, gene_call_version: str = GENE_CALL_VERSION,
            producers: list[str] | None = None, *, tmp, out: Path | None = None, redo: bool = False) -> dict:
    """Phase 1 of postings in parts over contig range `part` (module docstring): `_check` of its tapes and tape
    tokens, its cluster postings by nibble, its canonical families and its slots with a protein by protein range."""
    root, out, tv, p, sha = _start(root, out, release, gene_call_version, producers, tmp)
    cps = p["contig_parts"]
    if not 0 <= part < len(cps):
        raise ValueError(f"explode part {part}: the plan has {len(cps)}")
    lo, hi = _key(cps[part]["lo"]), _key(cps[part + 1]["lo"]) if part + 1 < len(cps) else None
    tape_files = [catalog.resolve_stage_file(root, x["path"]) for x in p["inputs"]["tapes"]]
    tok_files = [root / x["path"] for x in p["inputs"]["tape_tokens"]]
    n_ranges_p = p["parts"]
    name = f"explode-{part:05d}"
    d, duck = _fresh(work_dir(tmp, root, release, tv), name)
    spec = table("token_postings")
    con = _connect(p["memory_limit"], duck)
    posts_w = _Router(d, "post-{:x}.parquet", spec.schema, NIBBLES)
    canon_w = _Router(d, "canon-{:05d}.parquet", _CANON_SCHEMA, n_ranges_p)
    slots_w = _Router(d, "slots-{:05d}.parquet", _SLOT_SCHEMA, n_ranges_p)
    by_level = {c.removesuffix("_tokens"): 0 for c in _CLUSTERS}
    try:
        rng = _range_sql("contig_uid", lo, hi)
        con.execute(f"CREATE VIEW tapes AS SELECT * FROM {_tape_src(tape_files)} WHERE {rng}")
        con.execute(f"CREATE VIEW toks AS SELECT * FROM {_scan(tok_files, 'contig_uid, ' + ', '.join(_TOKENS), '')} "
                    f"WHERE {rng}")
        _check(con)
        want = _cluster_counts(con)
        groups = [(tok_files[fi], i) for fi, i in cps[part]["groups"]]
        for t, k in _paired(tape_files, groups, lo, hi, (*_TAPE_COLS, "protein_uids")):
            posts, canon = _explode(t, k, spec, with_pu=True)
            tid = posts.column("token_id")
            posts_w.write(posts, _nibble(tid))
            level = tid.to_numpy(zero_copy_only=False).astype(np.uint64) >> np.uint64(61)
            for c in _CLUSTERS:
                by_level[c.removesuffix("_tokens")] += int((level == LEVELS[c.removesuffix("_tokens")]).sum())
            canon_w.write(canon.drop_columns(["pu"]), _protein_range(canon.column("pu"), n_ranges_p))
            slots = _slots_of(t)
            slots_w.write(slots, _protein_range(slots.column("pu"), n_ranges_p))
        files = {**posts_w.close(), **canon_w.close(), **slots_w.close()}
        if by_level != want:
            raise RuntimeError(f"token_postings part {name}: exploded {by_level}, the tape tokens hold {want}")
    except BaseException:
        shutil.rmtree(d, ignore_errors=True)
        raise
    finally:
        con.close()
        shutil.rmtree(duck, ignore_errors=True)
    rec = {"part": part, "plan_sha256": sha, "rows": by_level, "nibbles": posts_w.by_dest(),
           "canon": sum(canon_w.by_dest()), "slots": sum(slots_w.by_dest()), "files": _file_docs(d, files),
           "cpu_min_estimate": p["cpu_min_estimate"]["explode"][part]}
    return _finish(root, out, release, tv, name, d, rec, redo, tmp)


def family(root: Path, release: str, part: int, gene_call_version: str = GENE_CALL_VERSION,
           producers: list[str] | None = None, *, tmp, out: Path | None = None, redo: bool = False) -> dict:
    """Phase 1 of postings in parts over protein range `part` (module docstring): the family postings of the range's
    slots by nibble, and the canonical check of those slots."""
    root, out, tv, p, sha = _start(root, out, release, gene_call_version, producers, tmp)
    n_p = p["parts"]
    if not 0 <= part < n_p:
        raise ValueError(f"family part {part}: the plan has {n_p}")
    work = work_dir(tmp, root, release, tv)
    a_recs = _records(root, release, tv, "explode", len(p["contig_parts"]), sha)
    ins = {kind: [work / f"explode-{k:05d}" / f"{kind}-{part:05d}.parquet" for k, r in enumerate(a_recs)
                  if f"{kind}-{part:05d}.parquet" in r["files"]] for kind in ("slots", "canon")}
    missing = [f for fs in ins.values() for f in fs if not f.is_file()]
    if missing:
        raise FileNotFoundError(f"{missing[0]}: a phase-1 run of postings is lost from scratch; make it again first")
    name = f"family-{part:05d}"
    d, duck = _fresh(work, name)
    spec = table("token_postings")
    con = _connect(p["memory_limit"], duck)
    fam_w = _Router(d, "post-{:x}.parquet", spec.schema, NIBBLES)
    n = 0
    try:
        dict_files = [root / x["path"] for x in p["inputs"]["token_dict"]]
        by_lib: dict[str, list[Path]] = {}
        for x in p["inputs"]["domains"]:
            by_lib.setdefault(x["lib"], []).append(catalog.resolve_stage_file(root, x["path"]))
        n_slots = sum(pq.ParquetFile(f).metadata.num_rows for f in ins["slots"])
        if dict_files and by_lib and n_slots:
            rng = _range_sql("protein_uid", _bound_key(n_p, part), _bound_key(n_p, part + 1))
            dom_sql = " UNION ALL ".join(_lib_sql(lib, fs, rng) for lib, fs in sorted(by_lib.items()))
            (n_dom,), = con.execute(f"SELECT count(*) FROM ({dom_sql})").fetchall()
            if n_dom:
                slot_sql = f"SELECT * FROM read_parquet([{', '.join(_sql_str(f) for f in ins['slots'])}], " \
                           "hive_partitioning = false)"

                def write(batch: pa.RecordBatch) -> None:
                    fam_w.write(pa.Table.from_batches([batch]), _nibble(batch.column("token_id")))

                dicts = _scan(dict_files, "token_id, level, source, key", "")
                n = _family_join(con, release, spec, dicts, dom_sql, slot_sql, n_dom, n_slots, p["memory_limit"],
                                 duck / "fam", write)
        files = fam_w.close()
        _check_canonical(con, ins["canon"], [d / f for f in files])
    except BaseException:
        shutil.rmtree(d, ignore_errors=True)
        raise
    finally:
        con.close()
        shutil.rmtree(duck, ignore_errors=True)
    rec = {"part": part, "plan_sha256": sha, "rows": n, "nibbles": fam_w.by_dest(), "files": _file_docs(d, files),
           "cpu_min_estimate": p["cpu_min_estimate"]["family"][part]}
    return _finish(root, out, release, tv, name, d, rec, redo, tmp)


def sort(root: Path, release: str, part: int, gene_call_version: str = GENE_CALL_VERSION,
         producers: list[str] | None = None, *, tmp, out: Path | None = None, redo: bool = False) -> dict:
    """Phase 2 of postings in parts over bucket group `part` (module docstring): the group's phase-1 runs sorted by
    (bucket, sort key) and written per bucket as `run` writes them."""
    root, out, tv, p, sha = _start(root, out, release, gene_call_version, producers, tmp)
    work = work_dir(tmp, root, release, tv)
    a_recs = _records(root, release, tv, "explode", len(p["contig_parts"]), sha)
    b_recs = _records(root, release, tv, "family", p["parts"], sha)
    n_rows, _, nib = _totals(a_recs, b_recs)
    width = _width(p["prefix_width"], n_rows)
    groups = sort_groups(width, p["parts"])
    if not 0 <= part < len(groups):
        raise ValueError(f"sort part {part}: the plan's {n_rows:,} rows at width {width} make {len(groups)}")
    nibbles = groups[part]
    runs = [work / f"{ph}-{k:05d}" / f"post-{h:x}.parquet" for ph, recs in (("explode", a_recs), ("family", b_recs))
            for k, r in enumerate(recs) for h in nibbles if f"post-{h:x}.parquet" in r["files"]]
    missing = [f for f in runs if not f.is_file()]
    if missing:
        raise FileNotFoundError(f"{missing[0]}: a phase-1 run of postings is lost from scratch; make it again first")
    name = f"sort-{part:05d}"
    d, duck = _fresh(work, name)
    spec = table("token_postings")
    per_part = max(1, p["max_file_bytes"] // EST_POSTING_ROW)
    con = _connect(p["memory_limit"], duck)
    rows: dict[str, int] = {}
    try:
        runs = _coalesce_parquet(runs, spec.schema, duck / "merged", "run", remove=False)
        reader = con.sql(f"SELECT ({_BUCKET_SQL[width]})::BIGINT AS bk, * FROM read_parquet("
                         f"[{', '.join(_sql_str(r) for r in runs)}], hive_partitioning = false) "
                         "ORDER BY bk, token_id, contig_uid, ordinal, seg_idx").to_arrow_reader(io.ROW_GROUP_ROWS) \
            if runs else None
        try:
            _, n_buckets, written = _write_buckets(reader, spec, d, width, per_part, rows.__setitem__)
        finally:
            if reader is not None:
                reader.close()
        if not n_rows and part == 0:  # no rows at all: one empty file, as `run` writes it
            rel = f"token_bucket={layout.ALL}/part-0.parquet"
            rows[rel] = io.write_table([], spec, d / rel)["rows"]
            n_buckets = 1
    except BaseException:
        shutil.rmtree(d, ignore_errors=True)
        raise
    finally:
        con.close()
        shutil.rmtree(duck, ignore_errors=True)
    share = sum(nib[h] for h in nibbles) / n_rows if n_rows else 1.0
    rec = {"part": part, "plan_sha256": sha, "width": width, "nibbles": nibbles, "rows": written,
           "buckets": n_buckets, "files": _file_docs(d, rows),
           "cpu_min_estimate": round(PHASE_SHARE["sort"] * cpu_min(p["slots"]) * share, 3)}
    return _finish(root, out, release, tv, name, d, rec, redo, tmp)


def merge(root: Path, release: str, gene_call_version: str = GENE_CALL_VERSION, producers: list[str] | None = None,
          *, tmp, out: Path | None = None) -> dict:
    """The step `postings` of postings in parts: every sort part's files, checked against its record by size,
    linked (or copied) into `out` at their paths, and the `release_def` written as `run` writes it; returns `run`'s
    result."""
    root, out, tv, p, sha = _start(root, out, release, gene_call_version, producers, tmp)
    rel_base = f"l3/token_postings/release={release}/tape_version={tv}"
    catalog.verify_release_def(root, release, p["stages"])
    ledger.refuse_written(root, out, [rel_base], f"postings of release {release}")
    a_recs = _records(root, release, tv, "explode", len(p["contig_parts"]), sha)
    b_recs = _records(root, release, tv, "family", p["parts"], sha)
    n_rows, by_level, _ = _totals(a_recs, b_recs)
    groups = sort_groups(_width(p["prefix_width"], n_rows), p["parts"])
    c_recs = _records(root, release, tv, "sort", len(groups), sha)
    work = work_dir(tmp, root, release, tv)
    for q, r in enumerate(c_recs):
        for rel, doc in sorted(r["files"].items()):
            src = work / f"sort-{q:05d}" / rel
            if not src.is_file() or src.stat().st_size != doc["bytes"]:
                raise FileNotFoundError(f"{src}: postings part sort-{q:05d}'s file is lost or changed in scratch")
            dst = out / rel_base / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            tmp_dst = dst.with_name(f".{dst.name}.tmp-{os.getpid()}")
            tmp_dst.unlink(missing_ok=True)
            try:
                os.link(src, tmp_dst)
            except OSError:
                shutil.copyfile(src, tmp_dst)
            os.replace(tmp_dst, dst)
    catalog.define_release(root, release, p["stages"], out=out)
    written = sum(r["rows"] for r in c_recs)
    if written != n_rows:
        raise RuntimeError(f"token_postings: the sort parts wrote {written} rows, the tape tokens and domains hold "
                           f"{n_rows}")
    return {"rows": n_rows, "rows_by_level": by_level, "buckets": sum(r["buckets"] for r in c_recs),
            "files": sum(len(r["files"]) for r in c_recs), "tape_version": tv}


def release_slots(root: Path, release: str, tv: str) -> int:
    """The release's tape slots, from the footers of its tape tokens (values of `nr90_tokens`)."""
    total = 0
    for f in io.part_files(Path(root) / f"l3/tape_tokens/tape_version={tv}/release={release}"):
        pf = pq.ParquetFile(f)
        j = _leaf(pf, "nr90_tokens")
        total += sum(pf.metadata.row_group(i).column(j).num_values for i in range(pf.metadata.num_row_groups))
    return total


def main(argv: list[str] | None = None) -> int:
    """`python -m biobox.l3.postings plan|explode|family|sort|merge` (card B-79a): one step of postings in parts.
    Inputs are read from `--root`; the record (and the merge's files) go under `--out`, else `$BIOBOX_STAGING`
    (run-step publishes from it), else the root. `--redo` makes a part's runs again to its published record and
    writes nothing but scratch. Prints the result as JSON; a refusal exits 2."""
    ap = argparse.ArgumentParser(prog="python -m biobox.l3.postings", description=main.__doc__)
    ap.add_argument("action", choices=("plan", *PHASES, "merge"))
    ap.add_argument("--root", required=True)
    ap.add_argument("--release", required=True)
    ap.add_argument("--gene-call-version", default=GENE_CALL_VERSION)
    ap.add_argument("--producers", help="the tape version's producers (default: the gene caller)")
    ap.add_argument("--stages", help="plan: the release's stages (default: its release_def)")
    ap.add_argument("--parts", type=int, help="plan: the parts")
    ap.add_argument("--prefix-width", type=int, choices=(0, 1, 2), help="plan: the bucket width (default: by size)")
    ap.add_argument("--max-file-bytes", type=int, default=layout.MAX_FILE_BYTES)
    ap.add_argument("--memory-limit", default=DUCK_MEMORY_LIMIT)
    ap.add_argument("--part", type=int, help="explode, family, sort: the part")
    ap.add_argument("--redo", action="store_true", help="explode, family, sort: make the runs again to the record")
    ap.add_argument("--tmp", help="the scratch directory the parts' runs live in (never under the root)")
    ap.add_argument("--out")
    a = ap.parse_args(argv)
    root = Path(a.root)
    out = Path(a.out) if a.out else Path(os.environ.get("BIOBOX_STAGING") or root)
    prods = None if a.producers is None else [x.strip() for x in a.producers.split(",")]
    try:
        if a.action == "plan":
            if a.parts is None:
                raise ValueError("plan needs --parts")
            given = None if a.stages is None else [x.strip() for x in a.stages.split(",")]
            stages = catalog.release_stages(root, a.release) if given is None else \
                catalog.verify_release_def(root, a.release, given)
            catalog.require_release_tapes(root, a.release, stages, a.gene_call_version)
            res = plan(root, a.release, stages, a.gene_call_version, prods, parts=a.parts, prefix_width=a.prefix_width,
                       max_file_bytes=a.max_file_bytes, memory_limit=a.memory_limit, out=out)
        elif a.action == "merge":
            res = merge(root, a.release, a.gene_call_version, prods, tmp=a.tmp, out=out)
        else:
            if a.part is None:
                raise ValueError(f"{a.action} needs --part")
            fn = {"explode": explode, "family": family, "sort": sort}[a.action]
            res = fn(root, a.release, a.part, a.gene_call_version, prods, tmp=a.tmp, out=out, redo=a.redo)
    except (FileNotFoundError, FileExistsError, ValueError) as e:
        print(f"refused: {e}", file=sys.stderr)
        return 2
    print(json.dumps({"release": a.release, "step": "postings", "action": a.action, "result": res}, sort_keys=True,
                     default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())
