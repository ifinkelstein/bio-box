"""Release-time tokens for the tapes (PLAN.md §4.1 token namespace; data_layer_and_tests.md §1 L3; card B-09).

Tapes carry stable keys (`protein_uid`); a release maps each slot to tokens at three levels:

    family  the model of each included domain of the protein (card B-21); `tape_tokens.family_tokens`
            holds one per slot, the canonical domain: the first library in `libraries` order with an
            included domain, and in it the domain with the highest bitscore (ties: model
            accession, then envelope start); `tape_tokens.domain_family_tokens` (card B-39) holds per
            slot a list with the token of every distinct included domain (library, model, envelope
            start) in the order of `biobox.l3.postings`' `seg_idx` (envelope start, token id, library,
            accession), so element s is the token of the slot's family posting with seg_idx s; a
            model hitting a protein twice is in it twice, and a slot without a domain has []
    nr50    the protein's NR50 cluster in this release
    nr90    the protein's NR90 cluster in this release

`token_id` is uint64: level (3 bits) | source (5 bits) | local (56 bits). PLAN.md §4.1 gives
32 bits with 24 local and widens to 64 when counts require it; NR90 clusters pass 2^24 by
S5, so the release line starts wide. Source is the library's 1-based position in
`libraries` for family tokens and 0 for clusters; local is the rank of the key within
(level, source) among the keys that occur on at least one slot, in ascending string order of the
key (the model accession for families, the cluster uid as lowercase hex for clusters), so ids are
dense and reproducible but release-local (never a join key outside the release). A family key
occurs on a slot when the slot's protein has an included domain of the model, canonical or not
(card B-21: `biobox.l3.postings` writes one family posting per included domain, and
`fusions_of` finds two families on one slot), so new family keys never move a cluster token.

Writes, under `<root>/l3/`, through `biobox.io.write_table`:

    token_dict/release=<R>/part-<k>.parquet                     token_id -> level, source, key, n_slots
    tape_tokens/tape_version=<tv>/release=<R>/part-<k>.parquet  per contig: one list per level, and the
                                                                list of every slot's domain families

`n_slots` is the number of slots that carry the token: for a cluster, the slots of its members;
for a family, the slots whose protein has at least one included domain of the model.

`token_dict` is sorted by `token_id`, which readers rely on (the reverse lookup token -> key prunes on
it); within each (level, source) the rows are then in key order, so its row groups carry min/max
statistics on `key` as well, and `catalog.TokenKeyLookup` finds a key by footer statistics (card B-34).

and the release's `release_def` (`biobox.catalog.define_release`) if it has none. Only the release's
stages are read (card B-25): tapes and domains of a stage the release does not list are ignored.
The tape version is that of `producers` (default: the gene-call producer alone, card B-07); a
non-CDS slot has no protein and so no token (a null in each list), and a tape without slots has
four empty lists.

Bounded memory (AGENTS §4.1; card B-46): one DuckDB connection (`memory_limit`, default
`DUCK_MEMORY_LIMIT`, one thread, spilling into a private scratch directory) and Python that holds a
batch at a time. DuckDB's hash join does not stay inside its limit when the build side is large: one
LEFT JOIN of rM.1's 48.4 M slots to its 45.8 M NR50 cluster rows ran out of 2 GB alone (measured,
wilkcomp02, 2026-11-12, DuckDB 2.0.0; card B-46's report), while its sorts and hash
aggregates spill. So no join here has a build side that grows with the release:

1. The slots (the tapes' `protein_uids` unnested with their ordinals), the cluster rows and the domain
   rows are split into `k` protein ranges by the hash of the protein uid (`_route`; slots without a
   protein in a range of their own), with `k` a power of two chosen from the input sizes and the
   memory limit (`n_ranges`, `RANGE_ROW_BYTES`).
2. Per range, each slot's canonical family and cluster keys are joined from that range's proteins, and
   the slots of every model with an included domain on them are counted.
3. The family keys (one per model) are ranked in SQL; each cluster level's keys are numbered in one
   pass over its slots sorted by key (`_number`: a key's local id is its rank, its `n_slots` its run),
   which also writes each protein's token into its range.
4. Per range, each slot gets its tokens and its protein's list of domain families.
5. The slots of all ranges, sorted back into (contig, file, row, ordinal) order, are gathered into one
   row of lists per tape in Python (`_tapes_of`) and written through `io.write_parts`; the dictionary is
   written from the family keys and the two levels' numbered runs, already in token order.

A row group of `tape_tokens` holds whole contigs and at most `max_slots` slots (AGENTS §4.6). The
output does not depend on `k` or on the hash: every file is sorted by a unique key.

Tokens in parts (card B-79b; `planning/design/B-79b_tokens_phases.md`). The same files, byte for byte, are built by
steps of their own, each a `run-step` that publishes one record of the artifact `tokens_plan`
(`l3/tokens_plan/release=<R>/tape_version=<tv>/`), as `python -m biobox.l3.tokens <action>` (`main`). `P` parts cut
the uids by their first two bytes into `P` equal ranges (protein ranges by `protein_uid`, key ranges by `cluster_uid`,
route ranges by `contig_uid` and `cluster_uid`):

    plan        `run`'s checks; the inputs by path and size; the release's tapes and slots by route range (the slots
                from `n_slots`, which contract C-04 makes `len(protein_uids)`); `est_tok` and so `N`, the tapes of
                every `tape_tokens` file but the last (`io.write_parts` cuts a constant estimate at `max_file_bytes //
                est`); the files cut into write ranges (the last holding at least two files whenever there are two),
                and the first tape of each range in (contig_uid, fidx, rn) order; the estimates
    route-<g>   the slots of the tapes in contig range g (checked against the plan's slots), routed by protein range,
                the slots without a protein by write range; the nr50/nr90 member rows in cluster range g (with their
                file index and row, `run`'s tie-break) routed by protein range
    join-<r>    protein range r split again into ranges small enough for one DuckDB join (`n_ranges`); per range,
                each protein's slot count and cluster key per level (key, pu, n), routed by key range, and `run`'s
                family counts, summed over the part
    number-<q>  per level, the rows of key range q sorted by (key, pu) and numbered by runs as `_number` does: a key's
                rank inside the range and its slots (the sum of `n`); the keys in key order, and (pu, rank) routed by
                protein range. Part 0 also counts the release's family keys
    slot-<r>    the family keys (`run`'s ranking over every join part's counts), and each cluster token as
                level | (keys in earlier key ranges, from the number records) + rank; protein range r split again,
                and per range `run`'s canonical family and slot tokens, routed by write range
    dict-<d>    the `token_dict` files of its range of files: the family rows, then each level's key ranges in order,
                cut at `max_file_bytes // EST_DICT_ROW` rows, as `run` writes them
    write-<w>   the slot tokens of write range w sorted back into (contig, file, row, ordinal) order, gathered per tape
                and written as `run` writes them; the small last file is merged by the last range only
    merge       the step `tokens`: the dict and write parts' files linked (or copied) into place, checked against
                their records, and the release's `release_def` as `run` writes it

Every value `run` takes over the whole release is a sum of per-range counts, a prefix sum of them, or a count the plan
reads, and both tables are cut at a fixed number of rows, so the files are `run`'s for any number of parts and any
order. The parts' runs live under the scratch directory in `release=<R>/tape_version=<tv>/` (`work_dir`, AGENTS §3.4);
a record lists its files with their sha256 and holds counts only, never a token id or an absolute path. A part whose
scratch is lost is made again outside run-step (`--redo`) and must reproduce its record (`part_problem`). Each part
holds what `run` holds at a time (one DuckDB connection under the same memory limit, ranges no larger than `run`'s).
"""

from __future__ import annotations

import argparse
import hashlib
import heapq
import json
import math
import os
import re
import shutil
import sys
import tempfile
from collections.abc import Iterator
from pathlib import Path

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from biobox import catalog, ids, io, layout, ledger
from biobox.l1.genecall import DUCK_MEMORY_LIMIT, GENE_CALL_VERSION
from biobox.l3.tapes import MAX_SLOTS, tape_version
from biobox.registry.schemas import ARTIFACTS, table

LEVELS = {"family": 1, "nr50": 2, "nr90": 3}  # 4 is reserved for subfamilies
CLUSTER_SOURCE = "mmseqs2"
EST_DICT_ROW = 60  # zstd estimate per token_dict row; cuts parts only
EST_TOKEN_ROW, EST_TOKEN_SLOT = 100, 30  # per tape_tokens row and per mean slot; cuts parts only
# card B-46: DuckDB bytes allowed per input row of one protein range (slots, cluster rows or domain rows, whichever
# is largest), so 2 GB gives ranges of at most 2 M rows (derived). An estimate with a margin: one LEFT JOIN of
# rM.1's 48.4 M slots to its 45.8 M NR50 rows did not fit in 2 GB, the three joins and aggregates over rN.3's 10.6 M
# proteins and 21.2 M cluster rows did (measured, wilkcomp02, 2026-11-12, DuckDB 2.0.0)
RANGE_ROW_BYTES = 1_000
ROUTE_HELD_ROWS = 1 << 20  # rows the router holds over all its files before writing; bounds Python memory
ROUTE_OPEN_FILES = 512  # files the router writes at once; more ranges are routed in several passes


def token_id(level: str, source: int, local: int) -> int:
    if not 0 <= source < 32 or not 0 <= local < 2**56:
        raise ValueError(f"token ({level}, {source}, {local}) out of range")
    return LEVELS[level] << 61 | source << 56 | local


def token_level(tid: int) -> str:
    return {v: k for k, v in LEVELS.items()}[tid >> 61]


def tape_version_of(gene_call_version: str = GENE_CALL_VERSION, producers: list[str] | None = None) -> str:
    """The tape version of `producers`, by default the gene-call producer alone."""
    return tape_version([gene_call_version] if producers is None else producers)


def _tape_files(root: Path, tv: str, stages: list[str]) -> list[Path]:
    """The tape files of `tv` for `stages`, stage by stage in the order given and each stage's parts in
    part order (card B-25). A listed stage without tapes of `tv` raises FileNotFoundError."""
    files = []
    for s in catalog.check_stages(stages):
        found = catalog.stage_part_files(Path(root), f"l3/tapes/tape_version={tv}/stage={s}")
        if not found:
            raise FileNotFoundError(f"stage {s}: no tapes of tape version {tv} under {root}")
        files += found
    return files


def read_tapes(root: Path, gene_call_version: str = GENE_CALL_VERSION, columns: list[str] | None = None,
               producers: list[str] | None = None, *, stages: list[str]) -> list[dict]:
    """The tapes of the tape version for `stages` as a list (a test and `pairs` helper; builders use
    `iter_tapes`)."""
    tv = tape_version_of(gene_call_version, producers)
    return [r for f in _tape_files(root, tv, stages) for r in pq.read_table(f, columns=columns).to_pylist()]


def iter_tapes(root: Path, tape_version: str, stages: list[str], columns: list[str] | None = None) -> Iterator[dict]:
    """The tapes of `tape_version` one row at a time in `contig_uid` order, over the files of `stages`.

    Each file is read one row group at a time and the files are merged on `contig_uid` (equal uids
    in the order of `stages`, then part order), so one row group per file is held.
    """
    def rows(f: Path) -> Iterator[dict]:
        pf = pq.ParquetFile(f)
        cols = None if columns is None else list(dict.fromkeys(["contig_uid", *columns]))
        for i in range(pf.metadata.num_row_groups):
            yield from pf.read_row_group(i, columns=cols).to_pylist()

    keep = None if columns is None else set(columns)
    for r in heapq.merge(*(rows(f) for f in _tape_files(root, tape_version, stages)), key=lambda r: r["contig_uid"]):
        yield r if keep is None else {k: v for k, v in r.items() if k in keep}


def _assert_stage_domain_files(files: list[Path]) -> list[Path]:
    """Card C-38g (DEC-54 Q5): family tokens and postings read only stage `l1_domains` files and never
    `round_domains` or `round_coverage`."""
    round_locs = (table("round_domains").location, table("round_coverage").location)
    for f in files:
        posix = Path(f).as_posix()
        if any(loc in posix for loc in round_locs) or "/round=" in posix:
            raise ValueError(
                f"{f}: family tokens and postings must not read round_domains or round_coverage (DEC-54 Q5)"
            )
    return files


def _domain_files(root: Path, library: str, stages: list[str]) -> list[Path]:
    """The domain files of `library` for `stages`, in the order of `stages`. A library need not be
    scanned on every stage (a stage without its files adds none). Never reads round files (DEC-54 Q5)."""
    return _assert_stage_domain_files(
        [f for s in stages for f in catalog.stage_part_files(Path(root), f"l1/domains/library={library}/stage={s}")]
    )


def libraries_in(root: Path, stages: list[str]) -> list[str]:
    """The libraries with domain files in at least one of `stages`, by name (card B-25: a library that
    only an unlisted stage has does not enter the release, so it cannot renumber the family sources)."""
    checked = catalog.check_stages(stages)
    base = Path(root) / "l1/domains"
    lib_set = {p.name.removeprefix("library=") for p in base.iterdir() if p.name.startswith("library=")} \
        if base.exists() else set()
    for s in checked:
        rec = catalog.read_stage_archived(Path(root), s)
        if isinstance(rec, dict):
            for item in rec.get("tiered_files") or ():
                if isinstance(item, dict) and isinstance(item.get("path"), str) and item["path"].startswith("l1/domains/library="):
                    seg = item["path"].split("/", 3)[2]
                    if seg.startswith("library="):
                        lib_set.add(seg.removeprefix("library="))
    return [n for n in sorted(lib_set) if _domain_files(root, n, checked)]


def _sql_str(s: str) -> str:
    return "'" + str(s).replace("'", "''") + "'"


def _scan(files: list[Path], cols: str, empty: str, numbered: bool = False) -> str:
    """A subquery over `files` (with `fidx`, the file's position in `files`, and `rn`, the row in the
    file, when `numbered`), or a typed empty one when there are none (read_parquet needs a file)."""
    if not files:
        return f"(SELECT {empty} WHERE false)"
    if not numbered:
        paths = "[" + ", ".join(_sql_str(f) for f in files) + "]"
        return f"(SELECT {cols} FROM read_parquet({paths}, hive_partitioning = false))"
    return "(" + " UNION ALL ".join(
        f"SELECT {i}::BIGINT AS fidx, file_row_number AS rn, {cols} "
        f"FROM read_parquet({_sql_str(f)}, hive_partitioning = false, file_row_number = true)"
        for i, f in enumerate(files)) + ")"


_UNITS = {"b": 1, "kb": 10**3, "mb": 10**6, "gb": 10**9, "tb": 10**12,
          "kib": 2**10, "mib": 2**20, "gib": 2**30, "tib": 2**40}


def limit_bytes(limit: str) -> int:
    """DuckDB's `memory_limit` string ("2GB", "115MB", "1.5GiB"; KB is 1000 bytes, KiB 1024, as DuckDB reads
    them) in bytes."""
    m = re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*([kmgt]?i?b)\s*", str(limit), re.IGNORECASE)
    if not m or m[2].lower() not in _UNITS:
        raise ValueError(f"memory limit {limit!r}: give a number and a unit (B, KB, MB, GB, TB, KiB, MiB, GiB, TiB)")
    return int(float(m[1]) * _UNITS[m[2].lower()])


def n_ranges(n_rows: int, memory_limit: str) -> int:
    """The number of protein ranges for inputs of at most `n_rows` rows each (slots, cluster rows, domain rows):
    the least power of two that leaves at most `memory_limit` / `RANGE_ROW_BYTES` rows of each in a range."""
    per = max(1, limit_bytes(memory_limit) // RANGE_ROW_BYTES)
    k = 1
    while k * per < n_rows:
        k *= 2
    return k


def _route(con, sql: str, paths: list[Path], held_rows: int = ROUTE_HELD_ROWS) -> None:
    """Stream `sql` into the scratch files `paths` by its column `_r` (a row goes to `paths[_r]`, without `_r`).
    Every file is written, an empty one too, and rows keep their order within a file. At most `ROUTE_OPEN_FILES`
    files are open at once (the pod's soft limit is 4,096 descriptors): with more paths, `sql` runs once per group
    of that many. At most about `held_rows` rows are held besides the batch being split, and a file's row groups
    hold at most about `held_rows` / (its group's files) rows (card B-79b: the parts route into few files and pass
    `io.ROW_GROUP_ROWS`, so that a DuckDB reader under a small memory limit never meets a row group of a million)."""
    for lo in range(0, len(paths), ROUTE_OPEN_FILES):
        group = paths[lo:lo + ROUTE_OPEN_FILES]
        reader = con.sql(sql).to_arrow_reader(io.ROW_GROUP_ROWS)
        schema = pa.schema([f for f in reader.schema if f.name != "_r"])
        writers, held, n_held = [], [[] for _ in group], [0] * len(group)
        per = max(1024, held_rows // len(group))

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


def _number(con, sql: str, level: int, dict_path: Path, token_path: Path) -> int:
    """Number the cluster keys of one level from `sql`, the key of every slot that has one with its protein and the
    protein's range (`key`, `pu`, `_r`), in (key, protein) order; return how many keys there are.

    A key's local id is its rank among the distinct keys in key order and its `n_slots` the slots in its run, as
    the key ranking of the release asks (no join to a key table: the runs of the sorted stream are the keys).
    Writes the keys (token_id, key, n_slots) to `dict_path` in token order, and each protein's token once,
    (_r, pu, token_id), to `token_path`."""
    reader = con.sql(sql).to_arrow_reader(io.ROW_GROUP_ROWS)
    dict_schema = pa.schema([("token_id", pa.uint64()), ("key", pa.string()), ("n_slots", pa.uint64())])
    tok_schema = pa.schema([("_r", pa.uint64()), ("pu", pa.binary()), ("token_id", pa.uint64())])
    base = level << 61
    nxt, last_key, last_pu, run = 0, None, None, 0  # keys numbered so far; the open run's key, protein, length
    dict_w = pq.ParquetWriter(dict_path, dict_schema, compression="zstd", compression_level=1)
    tok_w = pq.ParquetWriter(token_path, tok_schema, compression="zstd", compression_level=1)

    def keys_out(keys: list, locs: np.ndarray, n: np.ndarray) -> None:
        if len(keys):
            dict_w.write_table(pa.table({"token_id": pa.array(base + locs.astype(np.uint64), pa.uint64()),
                                         "key": pa.array(keys, pa.string()), "n_slots": pa.array(n, pa.uint64())}))

    try:
        for b in reader:
            n = b.num_rows
            if not n:
                continue
            key, pu = b.column("key"), b.column("pu")
            new = np.empty(n, bool)
            new[0] = last_key is None or key[0].as_py() != last_key
            new[1:] = pc.not_equal(key.slice(1), key.slice(0, n - 1)).to_numpy(zero_copy_only=False)
            same_pu = np.empty(n, bool)
            same_pu[0] = not new[0] and pu[0].as_py() == last_pu
            same_pu[1:] = pc.equal(pu.slice(1), pu.slice(0, n - 1)).to_numpy(zero_copy_only=False)
            local = nxt - 1 + np.cumsum(new)
            starts = np.flatnonzero(new)
            ends = np.r_[starts[1:], n]
            if last_key is not None and (not len(starts) or starts[0] > 0):  # the open run goes on into this batch
                run += int(starts[0]) if len(starts) else n
            if len(starts):
                if last_key is not None:
                    keys_out([last_key], np.array([nxt - 1]), np.array([run]))
                done = starts[:-1]
                keys_out(key.take(pa.array(done)).to_pylist(), local[done], ends[:-1] - done)
                run = int(ends[-1] - starts[-1])
                last_key = key[int(starts[-1])].as_py()
                nxt += len(starts)
            if nxt > 2**56:
                raise ValueError("more than 2^56 keys at one (level, source): widen the token local field")
            last_pu = pu[n - 1].as_py()
            keep = pa.array(np.flatnonzero(new | ~same_pu))  # a protein on several slots: its token once
            tok_w.write_table(pa.table({"_r": b.column("_r").take(keep).cast(pa.uint64()),
                                        "pu": pu.take(keep).cast(pa.binary()),
                                        "token_id": pa.array(base + local[keep.to_numpy()].astype(np.uint64))}))
        if last_key is not None:
            keys_out([last_key], np.array([nxt - 1]), np.array([run]))
    finally:
        reader.close()
        dict_w.close()
        tok_w.close()
    return nxt


_TOK_LISTS = (("family_tokens", "f"), ("nr50_tokens", "a"), ("nr90_tokens", "b"), ("domain_family_tokens", "d"))


def _tape_lists(rows: pa.RecordBatch) -> pa.RecordBatch:
    """The tape-token rows of `rows`, slot rows of whole tapes in (contig_uid, fidx, rn, ord) order: one row per
    tape with its tokens as lists in slot order (a tape without slots has one row with a null `ord`: empty lists)."""
    fidx = rows.column("fidx").to_numpy(zero_copy_only=False)
    rn = rows.column("rn").to_numpy(zero_copy_only=False)
    starts = np.r_[0, np.flatnonzero((fidx[1:] != fidx[:-1]) | (rn[1:] != rn[:-1])) + 1]
    slot = rows.column("ord").is_valid()
    counts = np.add.reduceat(slot.to_numpy(zero_copy_only=False).astype(np.int64), starts)
    offsets = pa.array(np.r_[0, np.cumsum(counts)], pa.int32())
    vals = rows.filter(slot)
    return pa.RecordBatch.from_arrays(
        [rows.column("contig_uid").take(pa.array(starts))] +
        [pa.ListArray.from_arrays(offsets, vals.column(c)) for _, c in _TOK_LISTS],
        names=["contig_uid"] + [n for n, _ in _TOK_LISTS])


def _tapes_of(reader) -> Iterator[pa.RecordBatch]:
    """Tape-token batches from a reader of slot rows in (contig_uid, fidx, rn, ord) order; a tape cut by a batch
    boundary is held until its last slot is read."""
    held = None
    for b in reader:
        if held is not None:
            b = pa.Table.from_batches([held, b]).combine_chunks().to_batches()[0] if b.num_rows else held
        if not b.num_rows:
            continue
        fidx = b.column("fidx").to_numpy(zero_copy_only=False)
        rn = b.column("rn").to_numpy(zero_copy_only=False)
        change = np.flatnonzero((fidx[1:] != fidx[:-1]) | (rn[1:] != rn[:-1])) + 1
        cut = int(change[-1]) if len(change) else 0
        held = b.slice(cut)
        if cut:
            yield _tape_lists(b.slice(0, cut))
    if held is not None and held.num_rows:
        yield _tape_lists(held)


def _dict_rows(con, fam_keys: str, names: dict[int, str], runs: list[tuple[str, Path]]) -> Iterator[pa.RecordBatch]:
    """The `token_dict` rows in token order: the family keys (by source, then key), then each cluster level's run
    file (already in key order) with its level and source."""
    spec = table("token_dict")
    if names:  # no library, no family key
        yield from io.duck_batches(con, f"SELECT k.token_id, 'family' AS level, s.name AS source, k.key, k.n_slots "
                                        f"FROM read_parquet({fam_keys}) k JOIN (VALUES "
                                        + ", ".join(f"({i}, {_sql_str(n)})" for i, n in names.items()) +
                                        ") s(src, name) ON s.src = k.src ORDER BY k.token_id", spec)
    for level, path in runs:
        pf = pq.ParquetFile(path)
        for i in range(pf.metadata.num_row_groups):
            t = pf.read_row_group(i)
            yield pa.RecordBatch.from_arrays(
                [t.column("token_id").combine_chunks(), pa.array([level] * t.num_rows, pa.string()),
                 pa.array([CLUSTER_SOURCE] * t.num_rows, pa.string()), t.column("key").combine_chunks(),
                 t.column("n_slots").combine_chunks()], names=spec.schema.names)


def run(root: Path, release: str, stages: list[str], gene_call_version: str = GENE_CALL_VERSION,
        libraries: list[str] | None = None, producers: list[str] | None = None,
        max_file_bytes: int = layout.MAX_FILE_BYTES, max_slots: int = MAX_SLOTS, tmp=None,
        out: Path | None = None, memory_limit: str = DUCK_MEMORY_LIMIT, without_clusters: bool = False) -> dict:
    """Write the release's `token_dict` and the `tape_tokens` of the tape version of `producers`.

    `stages`: the release's stages (card B-25); only their tapes and domains are read, a listed stage
    without tapes raises FileNotFoundError, and the release's `release_def` is written, or checked to
    list the same stages (`catalog.define_release`). `libraries`: the domain libraries in precedence
    order (default: every library with domains in `stages`, by name). `tmp` holds DuckDB's private
    scratch directory and the builder's scratch runs (system temp by default; never the data root nor
    `out`). `memory_limit` is DuckDB's cap, which also sets the number of protein ranges (a test passes a
    smaller one, scaled with its store; card B-46).

    Inputs (tapes, domains, the release's clusters) are read from `root`; both tables and (when the
    root has none) the `release_def` are written under `out` (default `root`; card C-08). Refuses,
    before any work, when either table of this release already holds a file in `root` or `out`.

    Card B-51: a release whose tapes hold a protein slot and that has no `cluster_member` file is refused
    (FileNotFoundError), as its tokens would have no cluster level. `without_clusters=True` is the one way out for
    a build that means it; with a `cluster_member` file present it is refused too (it cannot hide a clustering).
    """
    root = Path(root)
    out = root if out is None else Path(out)
    stages = catalog.check_stages(stages)
    libraries = libraries_in(root, stages) if libraries is None else list(libraries)
    if len(libraries) > 31:
        raise ValueError("more than 31 libraries: widen the token source field")
    if max_slots < 1:
        raise ValueError("max_slots must be positive")
    ledger.check_scratch(tmp, root, out)
    tv = tape_version_of(gene_call_version, producers)
    catalog.verify_release_def(root, release, stages)  # a disagreeing definition is named before a refusal
    ledger.refuse_written(root, out, [f"l3/token_dict/release={release}", f"l3/tape_tokens/tape_version={tv}/release={release}"],
                          f"tokens of release {release}")
    tape_files = _tape_files(root, tv, stages)
    # card B-51: a release with protein slots and no clustering would get tokens without cluster levels, silently
    clustered = bool(io.part_files(root / f"l2/cluster_member/release={release}"))
    if without_clusters and clustered:
        raise ValueError(f"release {release} has a cluster_member file under {root}: --without-clusters is only for a "
                         f"release without a clustering")
    if not clustered and not without_clusters:
        probe = duckdb.connect(config={"threads": 1})
        try:
            (n_protein_slots,), = probe.execute(
                "SELECT coalesce(sum(len(list_filter(protein_uids, lambda x: x IS NOT NULL))), 0) FROM "
                + _scan(tape_files, "protein_uids", "NULL::BLOB[] AS protein_uids")).fetchall()
        finally:
            probe.close()
        if n_protein_slots:
            raise FileNotFoundError(
                f"release {release} has no cluster_member file under {root}: it was never clustered, and its tokens "
                f"would have no nr50 or nr90 level; cluster it first: bio-box release cluster --root {root} "
                f"--release {release}")
    catalog.define_release(root, release, stages, out=out)

    # the stages' tapes, numbered by file and row: rows with equal contig_uid keep that order
    tape_src = _scan(tape_files, "contig_uid, protein_uids",
                     "NULL::BIGINT AS fidx, NULL::BIGINT AS rn, NULL::BLOB AS contig_uid, "
                     "NULL::BLOB[] AS protein_uids", numbered=True)
    dom_parts = []
    for rank, lib in enumerate(libraries):  # a library listed twice: its first position wins, as its rank is smaller
        files = _domain_files(root, lib, stages)
        if files:
            dom_parts.append(_scan(files, f"{rank} AS rank, {_sql_str(lib)} AS lib, protein_uid, model_acc, "
                                          "dom_bitscore, env_start", ""))
    doms = " UNION ALL ".join(f"SELECT * FROM {p}" for p in dom_parts) or (
        "SELECT NULL::INTEGER AS rank, NULL::VARCHAR AS lib, NULL::BLOB AS protein_uid, NULL::VARCHAR AS model_acc, "
        "NULL::FLOAT AS dom_bitscore, NULL::UINTEGER AS env_start WHERE false")
    cdir = root / f"l2/cluster_member/release={release}"
    clusters = _scan(io.part_files(cdir), "member_uid, level, cluster_uid",
                     "NULL::BIGINT AS fidx, NULL::BIGINT AS rn, NULL::BLOB AS member_uid, NULL::VARCHAR AS level, "
                     "NULL::BLOB AS cluster_uid", numbered=True)
    scratch = Path(tempfile.mkdtemp(prefix="biobox-tokens-", dir=tmp))
    con = duckdb.connect(config={"threads": 1, "memory_limit": io.duck_memory_limit(memory_limit),
                                 "temp_directory": str(scratch / "duckdb"), "preserve_insertion_order": True})

    def at(name: str, r: int | None = None) -> Path:
        return scratch / (f"{name}.parquet" if r is None else f"{name}-{r:05d}.parquet")

    def sql(path: Path | list[Path]) -> str:
        return f"read_parquet([{', '.join(_sql_str(p) for p in ([path] if isinstance(path, Path) else path))}])"

    try:
        con.execute(f"CREATE VIEW tapes AS SELECT * FROM {tape_src}")
        (n_tapes, n_slots), = con.execute("SELECT count(*), coalesce(sum(len(protein_uids)), 0) FROM tapes").fetchall()
        n_rows = max(n_slots, sum(pq.ParquetFile(f).metadata.num_rows for f in io.part_files(cdir)),
                     sum(pq.ParquetFile(f).metadata.num_rows for lib in libraries for f in _domain_files(root, lib, stages)))
        k = n_ranges(n_rows, memory_limit)
        ranges = range(k)
        # (1) the slots (ord 1-based; a tape without slots has one row with a null ord), the cluster rows and the
        # domain rows, each split into k ranges by the hash of the protein uid; slots without a protein go to range k
        # (an unnest in the projection streams; a lateral `unnest(...) WITH ORDINALITY` did not, at 50 MB)
        _route(con, f"SELECT CASE WHEN pu IS NULL THEN {k} ELSE hash(pu) % {k} END AS _r, * FROM ("
                    "  SELECT fidx, rn, contig_uid, CASE WHEN n > 0 THEN generate_subscripts(pus, 1) END AS ord, "
                    "  unnest(pus) AS pu FROM (SELECT fidx, rn, contig_uid, len(protein_uids) AS n, "
                    "    CASE WHEN len(protein_uids) = 0 THEN [NULL::BLOB] ELSE protein_uids END AS pus FROM tapes))",
               [at("slots", r) for r in range(k + 1)])
        _route(con, f"SELECT hash(member_uid) % {k} AS _r, member_uid, level, cluster_uid, fidx, rn FROM {clusters} "
                    "WHERE level IN ('nr50', 'nr90')", [at("members", r) for r in ranges])
        _route(con, f"SELECT hash(protein_uid) % {k} AS _r, * FROM ({doms})", [at("domains", r) for r in ranges])
        # (2) per range: each slot's canonical family and cluster keys, joined to the range's proteins only, and the
        # slots of every model with an included domain on them (card B-21), counted
        for r in ranges:
            dom, mem = sql(at("domains", r)), sql(at("members", r))
            cl = ("(SELECT member_uid, arg_max(cluster_uid, {{'f': fidx, 'r': rn}}) AS c FROM {mem} WHERE level = '{lv}' "
                  "GROUP BY member_uid)")  # one row by the primary key; were there more, the last in file order
            con.execute(
                "COPY (SELECT s.fidx, s.rn, s.contig_uid, s.ord, s.pu, f.f.src AS fam_src, f.f.acc AS fam_key, "
                f"lower(hex(c50.c)) AS nr50_key, lower(hex(c90.c)) AS nr90_key FROM {sql(at('slots', r))} s "
                # family of a protein: the smallest (library rank, -bitscore, accession, envelope start)
                "LEFT JOIN (SELECT protein_uid, arg_min({'src': rank + 1, 'acc': model_acc}, "
                f"  {{'r': rank, 'b': -dom_bitscore, 'a': model_acc, 'e': env_start}}) AS f FROM {dom} "
                "  GROUP BY protein_uid) f ON f.protein_uid = s.pu "
                f"LEFT JOIN {cl.format(mem=mem, lv='nr50')} c50 ON c50.member_uid = s.pu "
                f"LEFT JOIN {cl.format(mem=mem, lv='nr90')} c90 ON c90.member_uid = s.pu) "
                f"TO {_sql_str(at('base', r))} (FORMAT parquet, COMPRESSION zstd)")
            # every model with an included domain on a protein, once per protein; a library listed twice takes its
            # first position, as the canonical family does
            con.execute(
                f"COPY (SELECT d.src, d.model_acc AS key, count(*) AS n FROM {sql(at('slots', r))} s JOIN ("
                f"  SELECT protein_uid, min(rank) + 1 AS src, model_acc FROM {dom} GROUP BY protein_uid, lib, model_acc"
                f") d ON d.protein_uid = s.pu GROUP BY d.src, d.model_acc) TO {_sql_str(at('famcount', r))} "
                "(FORMAT parquet, COMPRESSION zstd)")
        # (3) the keys that occur on a slot, ranked within (level, source) in key order: the families by their
        # counts (a few per model and range), each cluster level by numbering the runs of its slots sorted by key
        fam_keys = _sql_str(at("famkeys"))
        con.execute(f"COPY (SELECT src, key, n_slots, local, ({LEVELS['family']}::UBIGINT << 61) | "
                    "(src::UBIGINT << 56) | local::UBIGINT AS token_id FROM ("
                    "  SELECT src, key, n_slots, row_number() OVER (PARTITION BY src ORDER BY key) - 1 AS local FROM ("
                    f"    SELECT src, key, sum(n)::BIGINT AS n_slots FROM {sql([at('famcount', r) for r in ranges])} "
                    f"    GROUP BY src, key))) TO {fam_keys} (FORMAT parquet, COMPRESSION zstd)")
        (n_fam, too_many), = con.execute(f"SELECT count(*), count(*) FILTER (WHERE local >= {2**56}) "
                                         f"FROM read_parquet({fam_keys})").fetchall()
        if too_many:
            raise ValueError("more than 2^56 keys at one (level, source): widen the token local field")
        counts = {"family": n_fam}
        bases = sql([at("base", r) for r in ranges])
        for level in ("nr50", "nr90"):
            counts[level] = _number(con, f"SELECT {level}_key AS key, pu, hash(pu) % {k} AS _r FROM {bases} "
                                         f"WHERE {level}_key IS NOT NULL ORDER BY key, pu", LEVELS[level],
                                    at(f"dict-{level}"), at(f"tokrun-{level}"))
            _route(con, f"SELECT * FROM {sql(at(f'tokrun-{level}'))}", [at(f"tok-{level}", r) for r in ranges])
        # (4) per range: every slot's tokens. Card B-39: the family tokens of each protein's distinct included
        # domains in the order of the postings' seg_idx (biobox.l3.postings._family_run: envelope start, token id,
        # library, accession), one list per protein
        for r in ranges:
            con.execute(
                "COPY (SELECT s.contig_uid, s.fidx, s.rn, s.ord, kf.token_id AS f, t50.token_id AS a, "
                f"t90.token_id AS b, coalesce(pf.toks, []::UBIGINT[]) AS d FROM {sql(at('base', r))} s "
                "LEFT JOIN (SELECT protein_uid, list_transform(list_sort(list({'e': env_start, 't': token_id, 'l': lib, "
                "  'a': model_acc})), lambda x: x.t) AS toks FROM ("
                "    SELECT d.protein_uid, d.env_start, d.lib, d.model_acc, k.token_id FROM ("
                "      SELECT protein_uid, env_start, lib, model_acc, min(rank) + 1 AS src "
                f"     FROM {sql(at('domains', r))} GROUP BY protein_uid, env_start, lib, model_acc) d "
                f"    JOIN read_parquet({fam_keys}) k ON k.src = d.src AND k.key = d.model_acc) "
                "  GROUP BY protein_uid) pf ON pf.protein_uid = s.pu "
                f"LEFT JOIN read_parquet({fam_keys}) kf ON kf.src = s.fam_src AND kf.key = s.fam_key "
                f"LEFT JOIN {sql(at('tok-nr50', r))} t50 ON t50.pu = s.pu "
                f"LEFT JOIN {sql(at('tok-nr90', r))} t90 ON t90.pu = s.pu) "
                f"TO {_sql_str(at('slot-tokens', r))} (FORMAT parquet, COMPRESSION zstd)")
        con.execute("COPY (SELECT contig_uid, fidx, rn, ord, NULL::UBIGINT AS f, NULL::UBIGINT AS a, NULL::UBIGINT AS b, "
                    f"[]::UBIGINT[] AS d FROM {sql(at('slots', k))}) TO {_sql_str(at('slot-tokens', k))} "
                    "(FORMAT parquet, COMPRESSION zstd)")  # slots without a protein have no token

        # (5) the dictionary in token order, and one row of lists per tape from its slots sorted back into place
        spec = table("token_dict")
        n_dict = len(io.write_parts(
            _dict_rows(con, fam_keys, {i + 1: lib for i, lib in enumerate(libraries)},
                       [(level, at(f"dict-{level}")) for level in ("nr50", "nr90")]),
            spec, out / f"l3/token_dict/release={release}", EST_DICT_ROW, max_file_bytes,
            statistics=["n_slots", "key"]))  # key: token_of's point lookup by (level, key), card B-34
        est_tok = EST_TOKEN_ROW + EST_TOKEN_SLOT * max(1, n_slots // max(1, n_tapes))
        reader = con.sql(f"SELECT * FROM {sql([at('slot-tokens', r) for r in range(k + 1)])} "
                         "ORDER BY contig_uid, fidx, rn, ord").to_arrow_reader(io.ROW_GROUP_ROWS)
        try:
            n_tok = len(io.write_parts(_tapes_of(reader), table("tape_tokens"),
                                       out / f"l3/tape_tokens/tape_version={tv}/release={release}", est_tok,
                                       max_file_bytes, max_slots=max_slots, slots_column="nr90_tokens"))
        finally:
            reader.close()
    finally:
        con.close()
        shutil.rmtree(scratch, ignore_errors=True)
    return {"tokens": {lvl: counts.get(lvl, 0) for lvl in LEVELS}, "contigs": n_tapes, "files": n_dict + n_tok}


# --- tokens in parts (card B-79b) ----------------------------------------------------------------------------------

# Card B-79b: the estimate of tokens in one process, CPU-minutes per million tape slots: r26.11.4's tokens step took
# 129.910073 CPU-minutes (measured, wilkcomp02, runs/stage=r26.11.4/tokens.json) for its 310,002,845 slots (measured,
# the sum of its tapes' n_slots, 2026-12-03), so 0.41906 (derived: 129.910073 / 310.002845).
TOKENS_CPU_MIN_PER_M_SLOTS = 129.910073 / 310.002845
# The share of that estimate each phase of tokens in parts takes (estimate): from the one-process profile of the card
# B-46 synthetic store (1.2 M slots, wilkcomp02, 2026-12-03, measured: slot and member routing 12.9%, step-2 joins
# 32.1%, numbering 16.9% and its re-routing 6.2%, step-4 joins 13.8%, the dictionary 2.6%, the final sort and the
# tape-token write 11.2% of 34.4 s), with each part's second routing of its own range added; they sum to 1.26, a
# margin for what the parts read twice (planning/design/B-79b_tokens_phases.md §7).
PHASE_SHARE = {"route": 0.15, "join": 0.47, "number": 0.25, "slot": 0.22, "write": 0.13, "dict": 0.03, "merge": 0.01}
PLAN_CPU_MIN = 1.0  # the plan reads footers, the tapes' n_slots and one sort of their keys (estimate)
# The CPU-minutes tokens in one process may be estimated at before they run in parts, and the size a part is cut to
# (a policy, as B-79a's): r26.11.4 (129.9 CPU-minutes) would run in 3 parts, ~1.1 Tbp (497.9) in 9 (derived).
PART_TARGET_CPU_MIN = 60.0
MAX_PARTS = 32
PLAN_DIR = ARTIFACTS["tokens_plan"].location  # l3/tokens_plan
PHASES = ("route", "join", "number", "slot", "dict", "write")
_SHARD_MARGIN = 0.8  # biobox.stage.SHARD_MARGIN: a part is estimated at no more than 80% of the budget
_CLUSTER_LEVELS = ("nr50", "nr90")


def cpu_min(slots: int) -> float:
    """CPU-minutes of tokens in one process over `slots` tape slots (`TOKENS_CPU_MIN_PER_M_SLOTS`, derived)."""
    return slots / 1e6 * TOKENS_CPU_MIN_PER_M_SLOTS


def parts_for(slots: int, cpu_min_per_process: float, margin: float = _SHARD_MARGIN) -> int:
    """The parts tokens over `slots` slots are cut into: 1 (one process) while the one-process estimate is within
    `PART_TARGET_CPU_MIN`, else enough for parts of about that size and for every phase's part to be within `margin`
    of the budget. Over `MAX_PARTS`, or a merge over the margin, is a ValueError."""
    whole = cpu_min(slots)
    if whole <= PART_TARGET_CPU_MIN:
        return 1
    cap = margin * cpu_min_per_process
    p = max(math.ceil(whole / PART_TARGET_CPU_MIN),
            math.ceil(max(PHASE_SHARE[x] for x in PHASES if x != "dict") * whole / cap))
    if p > MAX_PARTS or PHASE_SHARE["merge"] * whole > cap:
        raise ValueError(f"tokens over {slots:,} slots are estimated at {whole:,.1f} CPU-minutes: {MAX_PARTS} parts "
                         f"cannot keep each step within {cap:g} CPU-minutes (card B-79b)")
    return p


def part_estimates(slots: int, parts: int, route_slots: list[int] | None = None,
                   write_tapes: list[int] | None = None) -> dict:
    """CPU-minute estimates of the steps of tokens in parts (`PHASE_SHARE` of `cpu_min(slots)`): the plan, each route
    part by its slots, each join, number and slot part by an equal share, each write part by its tapes, the
    dictionary as a whole (its parts take their share of files) and the merge."""
    whole = cpu_min(slots)

    def by(share: float, weights: list[int] | None, n: int) -> list[float]:
        w = weights if weights is not None else [1] * n
        total = sum(w) or 1
        return [round(share * whole * x / total, 3) for x in w] if sum(w) else [round(share * whole / n, 3)] * n

    return {"plan": PLAN_CPU_MIN,
            "route": by(PHASE_SHARE["route"], route_slots, parts),
            "join": [round(PHASE_SHARE["join"] * whole / parts, 3)] * parts,
            "number": [round(PHASE_SHARE["number"] * whole / parts, 3)] * parts,
            "slot": [round(PHASE_SHARE["slot"] * whole / parts, 3)] * parts,
            "write": by(PHASE_SHARE["write"], write_tapes, len(write_tapes) if write_tapes else parts),
            "dict": round(PHASE_SHARE["dict"] * whole, 3),
            "merge": round(PHASE_SHARE["merge"] * whole, 3)}


def _ranges(n: int, k: int) -> list[tuple[int, int]]:
    """`n` files cut into `k` ranges of consecutive files, the larger ranges last."""
    base, extra = divmod(n, k)
    out, a = [], 0
    for i in range(k):
        b = a + base + (1 if i >= k - extra else 0)
        out.append((a, b))
        a = b
    return out


def _n_ranges_of_files(n_files: int, want: int) -> int:
    """Ranges of output files: at most `want`, and at least two files in each when there are two (so the last range
    holds the file a small last file is merged into, `io.write_parts`)."""
    return 1 if n_files < 2 else max(1, min(want, n_files // 2))


def _bound_hex(n: int, r: int) -> str:
    return f"{r * 65536 // n:04x}"


def _range_sql(col: str, n: int) -> str:
    """The range (0 .. n-1) of a BLOB uid column by its first two bytes, as SQL."""
    if n == 1:
        return "0"
    return "(" + " + ".join(f"({col} >= from_hex('{_bound_hex(n, r)}'))::INTEGER" for r in range(1, n)) + ")"


def _in_range_sql(col: str, n: int, r: int) -> str:
    """`col` in range `r` of `n` (bytewise, as Parquet's statistics order it, so a filter prunes row groups)."""
    terms = ([f"{col} >= from_hex('{_bound_hex(n, r)}')"] if r > 0 else []) + \
            ([f"{col} < from_hex('{_bound_hex(n, r + 1)}')"] if r + 1 < n else [])
    return " AND ".join(terms) or "true"


def _write_range_sql(bounds: list[dict], p: str = "") -> str:
    """The write range of a tape-order key (contig_uid, fidx, rn), as SQL: the number of ranges' first tapes it is at
    or after (`bounds`, the first tapes of ranges 1 ..)."""
    if not bounds:
        return "0"
    terms = []
    for b in bounds:
        c, f, r = f"from_hex('{b['contig_uid']}')", int(b["fidx"]), int(b["rn"])
        terms.append(f"({p}contig_uid > {c} OR ({p}contig_uid = {c} AND ({p}fidx > {f} OR ({p}fidx = {f} AND "
                     f"{p}rn >= {r}))))::INTEGER")
    return "(" + " + ".join(terms) + ")"


def _rp(paths: list[Path]) -> str:
    """read_parquet over scratch files (never with hive partitioning: the work directory has `release=` in it)."""
    return f"read_parquet([{', '.join(_sql_str(p) for p in paths)}], hive_partitioning = false)"


def plan_rel(release: str, tv: str) -> str:
    """The root-relative directory of the release's tokens records for tape version `tv`."""
    return f"{PLAN_DIR}/release={release}/tape_version={tv}"


def work_dir(tmp: Path | str, root: Path | str, release: str, tv: str) -> Path:
    """The parts' runs: under `tmp`, in a `release=` directory (AGENTS §3.4: the runs hold release-local token ids),
    one per tape version and root."""
    key = hashlib.sha256(str(Path(root).resolve()).encode()).hexdigest()[:12]
    return Path(tmp) / "biobox-tokens" / f"release={release}" / f"tape_version={tv}" / key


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
    """The published plan of the release's tokens in parts and its sha256 (hex)."""
    p = Path(root) / plan_rel(release, tv) / "plan.json"
    if not p.is_file():
        raise FileNotFoundError(f"{p}: no plan of release {release}'s tokens in parts; run the plan step first")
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
            raise FileNotFoundError(f"{plan_rel(release, tv)}/{name}.json: tokens part {name} is not published yet")
        if r.get("plan_sha256") != plan_sha:
            raise ValueError(f"{name}: its record is of another plan than the published one")
        out.append(r)
    return out


def _dict_layout(plan: dict, n_recs: list[dict]) -> tuple[int, int, list[tuple[int, int]]]:
    """(dictionary rows, rows per file, the dict parts' ranges of files) from the number records."""
    n_dict = int(n_recs[0]["families"]) + sum(int(r["keys"][lv]) for r in n_recs for lv in _CLUSTER_LEVELS)
    per = max(1, plan["max_file_bytes"] // EST_DICT_ROW)
    n_files = max(1, math.ceil(n_dict / per))
    want = max(1, math.ceil(PHASE_SHARE["dict"] * cpu_min(plan["slots"]) / PART_TARGET_CPU_MIN))
    return n_dict, per, _ranges(n_files, _n_ranges_of_files(n_files, want))


def phase_counts(root: Path, release: str, tv: str) -> dict:
    """The parts of each phase of the published plan: `dict` is None until every number part is published."""
    plan, sha = read_plan(root, release, tv)
    p = plan["parts"]
    n = {"route": p, "join": p, "number": p, "slot": p, "write": len(plan["write_ranges"]), "dict": None}
    try:
        recs = _records(root, release, tv, "number", p, sha)
    except FileNotFoundError:
        return n
    n["dict"] = len(_dict_layout(plan, recs)[2])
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


def release_slots(root: Path, stages: list[str], tv: str) -> int:
    """About the release's tape slots, from the footers of its tapes (values of `protein_uids`: the slots and one
    for each tape without slots), for the estimate before the plan."""
    total = 0
    for f in _tape_files(root, tv, stages):
        pf = pq.ParquetFile(f)
        md = pf.metadata
        j = next(i for i in range(md.num_columns) if md.schema.column(i).path.startswith("protein_uids"))
        total += sum(md.row_group(i).column(j).num_values for i in range(md.num_row_groups))
    return total


def _inputs_problem(root: Path, plan: dict) -> str | None:
    for kind, items in sorted(plan["inputs"].items()):
        for x in items:
            p = catalog.resolve_stage_file(root, x["path"])
            if not p.is_file() or p.stat().st_size != x["bytes"]:
                return f"{x['path']} ({kind}) is missing or changed since the plan"
    return None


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


def _file_docs(d: Path) -> dict[str, dict]:
    """Every file of `d` (a part's runs or outputs) with its bytes, sha256 and rows."""
    return {p.name: {"bytes": p.stat().st_size, "sha256": ids.sha256_file(p).hex(),
                     "rows": pq.ParquetFile(p).metadata.num_rows}
            for p in sorted(d.iterdir()) if p.is_file()}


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
            raise RuntimeError(f"tokens part {name}: made again, its runs differ from its published record; the "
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
        raise ValueError("tokens parts need tmp: the scratch directory their runs live in")
    ledger.check_scratch(tmp, root, out)
    tv = tape_version_of(gene_call_version, producers)
    plan, sha = read_plan(root, release, tv)
    why = _inputs_problem(root, plan)
    if why is not None:
        raise ValueError(f"tokens of release {release}: {why}")
    return root, out, tv, plan, sha


def _part_index(part: int, n: int, phase: str) -> None:
    if not 0 <= part < n:
        raise ValueError(f"{phase} part {part}: the plan has {n}")


def _domain_sql(root: Path, plan: dict, where: str = "true") -> str:
    """`run`'s domain rows (rank, lib, protein_uid, model_acc, dom_bitscore, env_start) of the plan's libraries, in
    precedence order (a library listed twice at each of its ranks, as `run` reads it), filtered by `where`."""
    groups: dict[int, tuple[str, list[Path]]] = {}
    for x in plan["inputs"]["domains"]:
        groups.setdefault(int(x["rank"]), (x["lib"], []))[1].append(catalog.resolve_stage_file(root, x["path"]))
    parts = [f"SELECT * FROM {_scan(fs, f'{rank} AS rank, {_sql_str(lib)} AS lib, protein_uid, model_acc, '
                                         'dom_bitscore, env_start', '')} WHERE {where}"
             for rank, (lib, fs) in sorted(groups.items())]
    return " UNION ALL ".join(parts) or (
        "SELECT NULL::INTEGER AS rank, NULL::VARCHAR AS lib, NULL::BLOB AS protein_uid, NULL::VARCHAR AS model_acc, "
        "NULL::FLOAT AS dom_bitscore, NULL::UINTEGER AS env_start WHERE false")


_FAMKEYS_SQL = ("COPY (SELECT src, key, n_slots, local, ({fam}::UBIGINT << 61) | (src::UBIGINT << 56) | local::UBIGINT "
                "AS token_id FROM (SELECT src, key, n_slots, row_number() OVER (PARTITION BY src ORDER BY key) - 1 AS "
                "local FROM (SELECT src, key, sum(n)::BIGINT AS n_slots FROM {counts} GROUP BY src, key))) TO {path} "
                "(FORMAT parquet, COMPRESSION zstd)")


def _family_keys(con, root: Path, release: str, tv: str, plan: dict, sha: str, work: Path, path: Path) -> int:
    """The release's family keys ranked as `run` ranks them (`:516`), from every join part's family counts, written
    to `path`; returns how many."""
    _records(root, release, tv, "join", plan["parts"], sha)
    files = [work / f"join-{r:05d}" / "famcount.parquet" for r in range(plan["parts"])]
    _need(files)
    con.execute(_FAMKEYS_SQL.format(fam=LEVELS["family"], counts=_rp(files), path=_sql_str(path)))
    (n, too_many), = con.execute(f"SELECT count(*), count(*) FILTER (WHERE local >= {2**56}) "
                                 f"FROM read_parquet({_sql_str(path)})").fetchall()
    if too_many:
        raise ValueError("more than 2^56 keys at one (level, source): widen the token local field")
    return int(n)


def _need(files: list[Path]) -> None:
    missing = [f for f in files if not f.is_file()]
    if missing:
        raise FileNotFoundError(f"{missing[0]}: a run of tokens in parts is lost from scratch; make it again first")


def plan(root: Path, release: str, stages: list[str], gene_call_version: str = GENE_CALL_VERSION,
         libraries: list[str] | None = None, producers: list[str] | None = None, *, parts: int,
         max_file_bytes: int = layout.MAX_FILE_BYTES, max_slots: int = MAX_SLOTS,
         memory_limit: str = DUCK_MEMORY_LIMIT, out: Path | None = None, tmp=None,
         without_clusters: bool = False) -> dict:
    """Write the plan of the release's tokens in `parts` parts (module docstring) as `plan.json` under `out`.

    The same checks as `run`, before any work: the stages and their tapes, the libraries, the `release_def`, card
    B-51's clustering, and a refusal when the release's tokens (or a plan of them) already hold a file in `root` or
    `out`. The inputs are listed by root-relative path and size."""
    root = Path(root)
    out = root if out is None else Path(out)
    stages = catalog.check_stages(stages)
    libraries = libraries_in(root, stages) if libraries is None else list(libraries)
    if len(libraries) > 31:
        raise ValueError("more than 31 libraries: widen the token source field")
    if max_slots < 1:
        raise ValueError("max_slots must be positive")
    if max_file_bytes < 1:
        raise ValueError("max_file_bytes must be positive")
    if not 1 <= parts <= MAX_PARTS:
        raise ValueError(f"parts {parts}: must be 1 to {MAX_PARTS}")
    ledger.check_scratch(tmp, root, out)
    tv = tape_version_of(gene_call_version, producers)
    catalog.verify_release_def(root, release, stages)
    ledger.refuse_written(root, out, [f"l3/token_dict/release={release}",
                                      f"l3/tape_tokens/tape_version={tv}/release={release}", plan_rel(release, tv)],
                          f"tokens of release {release}")
    tape_files = _tape_files(root, tv, stages)
    cdir = root / f"l2/cluster_member/release={release}"
    cfiles = io.part_files(cdir)
    tape_src = _scan(tape_files, "contig_uid, n_slots, protein_uids",
                     "NULL::BIGINT AS fidx, NULL::BIGINT AS rn, NULL::BLOB AS contig_uid, NULL::UINTEGER AS n_slots, "
                     "NULL::BLOB[] AS protein_uids", numbered=True)
    if tmp is not None:
        Path(tmp).mkdir(parents=True, exist_ok=True)
    scratch = Path(tempfile.mkdtemp(prefix="biobox-tokens-plan-", dir=tmp))
    con = _connect(memory_limit, scratch)
    try:
        if without_clusters and cfiles:
            raise ValueError(f"release {release} has a cluster_member file under {root}: --without-clusters is only "
                             "for a release without a clustering")
        if not cfiles and not without_clusters:
            (n_protein_slots,), = con.execute(
                f"SELECT coalesce(sum(len(list_filter(protein_uids, lambda x: x IS NOT NULL))), 0) FROM {tape_src}"
            ).fetchall()
            if n_protein_slots:
                raise FileNotFoundError(
                    f"release {release} has no cluster_member file under {root}: it was never clustered, and its "
                    f"tokens would have no nr50 or nr90 level; cluster it first: bio-box release cluster --root {root} "
                    f"--release {release}")
        groups = {int(g): (int(n), int(s)) for g, n, s in con.execute(
            f"SELECT {_range_sql('contig_uid', parts)} AS g, count(*), coalesce(sum(n_slots), 0)::BIGINT "
            f"FROM {tape_src} GROUP BY g").fetchall()}
        route = [{"tapes": groups.get(g, (0, 0))[0], "slots": groups.get(g, (0, 0))[1]} for g in range(parts)]
        n_tapes = sum(r["tapes"] for r in route)
        n_slots = sum(r["slots"] for r in route)
        est_tok = EST_TOKEN_ROW + EST_TOKEN_SLOT * max(1, n_slots // max(1, n_tapes))
        per_file = max(1, max_file_bytes // est_tok)  # io.write_parts' cut of a constant estimate
        n_files = max(1, math.ceil(n_tapes / per_file))
        cuts = _ranges(n_files, _n_ranges_of_files(n_files, parts))
        firsts = {a * per_file: w for w, (a, _) in enumerate(cuts) if w}
        los: dict[int, dict] = {}
        if firsts:  # the first tape of each write range, in (contig_uid, fidx, rn) order
            reader = con.sql(f"SELECT contig_uid, fidx, rn FROM {tape_src} ORDER BY contig_uid, fidx, rn") \
                .to_arrow_reader(io.ROW_GROUP_ROWS)
            seen = 0
            try:
                for b in reader:
                    for rank, w in firsts.items():
                        if seen <= rank < seen + b.num_rows:
                            i = rank - seen
                            los[w] = {"contig_uid": b.column("contig_uid")[i].as_py().hex(),
                                      "fidx": int(b.column("fidx")[i].as_py()), "rn": int(b.column("rn")[i].as_py())}
                    seen += b.num_rows
            finally:
                reader.close()
    finally:
        con.close()
        shutil.rmtree(scratch, ignore_errors=True)
    write_ranges = [{"files": [a, b], "tapes": min(b * per_file, n_tapes) - a * per_file, "lo": los.get(w)}
                    for w, (a, b) in enumerate(cuts)]

    def listed(files) -> list[dict]:
        return [{"path": catalog.root_rel_path(root, Path(f)), "bytes": Path(f).stat().st_size} for f in files]

    doms = [{**listed([f])[0], "lib": lib, "rank": rank}
            for rank, lib in enumerate(libraries) for f in _domain_files(root, lib, stages)]
    # `run`'s protein ranges (`:475`); each part splits its 1/parts of the proteins into ceil(k / parts) ranges, so no
    # range is larger than `run`'s
    k_run = n_ranges(max(n_slots, sum(pq.ParquetFile(f).metadata.num_rows for f in cfiles),
                         sum(pq.ParquetFile(catalog.resolve_stage_file(root, x["path"])).metadata.num_rows for x in doms)), memory_limit)
    est = part_estimates(n_slots, parts, [r["slots"] for r in route], [wr["tapes"] for wr in write_ranges])
    doc = {"version": 1, "release": release, "tape_version": tv, "stages": stages, "libraries": libraries,
           "without_clusters": without_clusters, "parts": parts, "max_file_bytes": max_file_bytes,
           "max_slots": max_slots, "memory_limit": memory_limit,
           "inputs": {"tapes": listed(tape_files), "cluster_member": listed(cfiles), "domains": doms},
           "route": route, "tapes": n_tapes, "slots": n_slots, "one_process_ranges": k_run,
           "fine_ranges": max(1, math.ceil(k_run / parts)), "est_tok": est_tok, "tapes_per_file": per_file,
           "tape_files": n_files, "write_ranges": write_ranges, "cpu_min_estimate": est}
    _write_json(out / plan_rel(release, tv) / "plan.json", doc)
    return {"parts": parts, "write": len(write_ranges), "slots": n_slots, "tapes": n_tapes, "tape_version": tv}


def route(root: Path, release: str, part: int, gene_call_version: str = GENE_CALL_VERSION,
          producers: list[str] | None = None, *, tmp, out: Path | None = None, redo: bool = False) -> dict:
    """Route part `part` (module docstring): the slots of the tapes in its contig range by protein range (the slots
    without a protein by write range), and the member rows in its cluster range by protein range."""
    root, out, tv, p, sha = _start(root, out, release, gene_call_version, producers, tmp)
    n_p = p["parts"]
    _part_index(part, n_p, "route")
    name = f"route-{part:05d}"
    d, duck = _fresh(work_dir(tmp, root, release, tv), name)
    con = _connect(p["memory_limit"], duck)
    bounds = [wr["lo"] for wr in p["write_ranges"][1:]]
    n_w = len(p["write_ranges"])
    try:
        tape_src = _scan([catalog.resolve_stage_file(root, x["path"]) for x in p["inputs"]["tapes"]], "contig_uid, protein_uids",
                         "NULL::BIGINT AS fidx, NULL::BIGINT AS rn, NULL::BLOB AS contig_uid, "
                         "NULL::BLOB[] AS protein_uids", numbered=True)
        con.execute(f"CREATE VIEW tapes AS SELECT * FROM {tape_src} WHERE {_in_range_sql('contig_uid', n_p, part)}")
        (n_tapes, n_slots), = con.execute(
            "SELECT count(*), coalesce(sum(len(protein_uids)), 0)::BIGINT FROM tapes").fetchall()
        want = p["route"][part]
        if (n_tapes, n_slots) != (want["tapes"], want["slots"]):
            raise ValueError(f"tokens part {name}: {n_tapes} tapes and {n_slots} slots in its range, the plan counted "
                             f"{want['tapes']} and {want['slots']} (n_slots against the lists, contract C-04)")
        # the slots as `run` unnests them (ord 1-based; a tape without slots is one row with a null ord)
        _proute(con, f"SELECT CASE WHEN pu IS NULL THEN {n_p} + {_write_range_sql(bounds)} "
                    f"ELSE {_range_sql('pu', n_p)} END AS _r, * FROM ("
                    "  SELECT fidx, rn, contig_uid, CASE WHEN n > 0 THEN generate_subscripts(pus, 1) END AS ord, "
                    "  unnest(pus) AS pu FROM (SELECT fidx, rn, contig_uid, len(protein_uids) AS n, "
                    "    CASE WHEN len(protein_uids) = 0 THEN [NULL::BLOB] ELSE protein_uids END AS pus FROM tapes))",
               [d / f"slots-{r:05d}.parquet" for r in range(n_p)] + [d / f"nopu-{w:05d}.parquet" for w in range(n_w)])
        clusters = _scan([root / x["path"] for x in p["inputs"]["cluster_member"]], "member_uid, level, cluster_uid",
                         "NULL::BIGINT AS fidx, NULL::BIGINT AS rn, NULL::BLOB AS member_uid, NULL::VARCHAR AS level, "
                         "NULL::BLOB AS cluster_uid", numbered=True)
        _proute(con, f"SELECT {_range_sql('member_uid', n_p)} AS _r, member_uid, level, cluster_uid, fidx, rn "
                    f"FROM {clusters} WHERE level IN ('nr50', 'nr90') AND {_in_range_sql('cluster_uid', n_p, part)}",
               [d / f"members-{r:05d}.parquet" for r in range(n_p)])
        files = _file_docs(d)
    except BaseException:
        shutil.rmtree(d, ignore_errors=True)
        raise
    finally:
        con.close()
        shutil.rmtree(duck, ignore_errors=True)
    rows = {k: [files[f"{k}-{i:05d}.parquet"]["rows"] for i in range(n)]
            for k, n in (("slots", n_p), ("nopu", n_w), ("members", n_p))}
    rec = {"part": part, "plan_sha256": sha, "tapes": n_tapes, "slots": n_slots, "rows": rows, "files": files,
           "cpu_min_estimate": p["cpu_min_estimate"]["route"][part]}
    return _finish(root, out, release, tv, name, d, rec, redo, tmp)


def _proute(con, sql: str, paths: list[Path]) -> None:
    """`_route` with row groups of at most `io.ROW_GROUP_ROWS` rows (a part routes into few files)."""
    _route(con, sql, paths, io.ROW_GROUP_ROWS)


def _split(con, sql: str, k: int, d: Path, prefix: str) -> list[Path]:
    """Route `sql` (with `_r`) into `k` private files `prefix-<i>` under `d`."""
    paths = [d / f"{prefix}-{i:05d}.parquet" for i in range(k)]
    _proute(con, sql, paths)
    return paths


def _rows_of(paths: list[Path]) -> int:
    return sum(pq.ParquetFile(f).metadata.num_rows for f in paths)


def join(root: Path, release: str, part: int, gene_call_version: str = GENE_CALL_VERSION,
         producers: list[str] | None = None, *, tmp, out: Path | None = None, redo: bool = False) -> dict:
    """Join part `part` (module docstring): protein range `part` split into ranges small enough for one join; per
    range each protein's slots and cluster key per level, routed by key range, and the family counts."""
    root, out, tv, p, sha = _start(root, out, release, gene_call_version, producers, tmp)
    n_p = p["parts"]
    _part_index(part, n_p, "join")
    work = work_dir(tmp, root, release, tv)
    _records(root, release, tv, "route", n_p, sha)
    slots = [work / f"route-{g:05d}" / f"slots-{part:05d}.parquet" for g in range(n_p)]
    members = [work / f"route-{g:05d}" / f"members-{part:05d}.parquet" for g in range(n_p)]
    _need(slots + members)
    name = f"join-{part:05d}"
    d, duck = _fresh(work, name)
    con = _connect(p["memory_limit"], duck)
    try:
        dom = _domain_sql(root, p, _in_range_sql("protein_uid", n_p, part))
        (n_dom,), = con.execute(f"SELECT count(*) FROM ({dom})").fetchall()
        k = p["fine_ranges"]  # ranges no larger than `run`'s (`plan`)
        sl = _split(con, f"SELECT hash(pu) % {k} AS _r, pu FROM {_rp(slots)}", k, duck, "s")
        mem = _split(con, f"SELECT hash(member_uid) % {k} AS _r, member_uid, level, cluster_uid, fidx, rn "
                          f"FROM {_rp(members)}", k, duck, "m")
        dm = _split(con, f"SELECT hash(protein_uid) % {k} AS _r, * FROM ({dom})", k, duck, "d")
        cnt = {lv: [] for lv in _CLUSTER_LEVELS}
        fam = []
        for i in range(k):
            s = f"(SELECT pu, count(*) AS n FROM {_rp([sl[i]])} GROUP BY pu)"
            for lv in _CLUSTER_LEVELS:
                path = duck / f"cnt-{lv}-{i:05d}.parquet"
                con.execute(  # one cluster per protein and level; were there more, the last in file order (`run`)
                    f"COPY (SELECT c.c AS key, s.pu, s.n FROM {s} s JOIN (SELECT member_uid, "
                    f"arg_max(cluster_uid, {{'f': fidx, 'r': rn}}) AS c FROM {_rp([mem[i]])} WHERE level = '{lv}' "
                    f"GROUP BY member_uid) c ON c.member_uid = s.pu) TO {_sql_str(path)} (FORMAT parquet, "
                    "COMPRESSION zstd)")
                cnt[lv].append(path)
            path = duck / f"fam-{i:05d}.parquet"
            con.execute(  # `run`'s family counts (`:508`)
                f"COPY (SELECT d.src, d.model_acc AS key, count(*) AS n FROM {_rp([sl[i]])} s JOIN ("
                f"  SELECT protein_uid, min(rank) + 1 AS src, model_acc FROM {_rp([dm[i]])} "
                f"  GROUP BY protein_uid, lib, model_acc) d ON d.protein_uid = s.pu GROUP BY d.src, d.model_acc) "
                f"TO {_sql_str(path)} (FORMAT parquet, COMPRESSION zstd)")
            fam.append(path)
        for lv in _CLUSTER_LEVELS:
            _proute(con, f"SELECT {_range_sql('key', n_p)} AS _r, key, pu, n FROM {_rp(cnt[lv])}",
                   [d / f"cnt-{lv}-{q:05d}.parquet" for q in range(n_p)])
        con.execute(f"COPY (SELECT src, key, sum(n)::BIGINT AS n FROM {_rp(fam)} GROUP BY src, key ORDER BY src, key) "
                    f"TO {_sql_str(d / 'famcount.parquet')} (FORMAT parquet, COMPRESSION zstd)")
        files = _file_docs(d)
    except BaseException:
        shutil.rmtree(d, ignore_errors=True)
        raise
    finally:
        con.close()
        shutil.rmtree(duck, ignore_errors=True)
    rec = {"part": part, "plan_sha256": sha, "fine_ranges": k, "domains": int(n_dom),
           "rows": {lv: [files[f"cnt-{lv}-{q:05d}.parquet"]["rows"] for q in range(n_p)] for lv in _CLUSTER_LEVELS},
           "famcount": files["famcount.parquet"]["rows"], "files": files,
           "cpu_min_estimate": p["cpu_min_estimate"]["join"][part]}
    return _finish(root, out, release, tv, name, d, rec, redo, tmp)


class _Writers:
    """One Parquet file per destination under `d` (every file written, an empty one too), rows in order."""

    def __init__(self, paths: list[Path], schema: pa.Schema):
        self.schema = schema
        self.writers = [pq.ParquetWriter(p, schema, compression="zstd", compression_level=1) for p in paths]

    def write(self, t: pa.Table, dest: np.ndarray) -> None:
        if not t.num_rows:
            return
        order = np.argsort(dest, kind="stable")
        cut = np.searchsorted(dest[order], np.arange(len(self.writers) + 1))
        body = t.take(pa.array(order, pa.int64()))
        for i in np.flatnonzero(np.diff(cut)):
            self.writers[i].write_table(body.slice(int(cut[i]), int(cut[i + 1] - cut[i])).cast(self.schema))

    def close(self) -> None:
        for w in self.writers:
            w.close()


_KEY_SCHEMA = pa.schema([("key", pa.binary()), ("n_slots", pa.uint64())])
_TOK_SCHEMA = pa.schema([("pu", pa.binary()), ("local", pa.uint64())])


def _number_range(con, sql: str, keys_path: Path, tok_paths: list[Path]) -> tuple[int, int]:
    """Number the cluster keys of one level and key range from `sql` (`key`, `pu`, `n`, `_r`: one row per protein
    with its slots and protein range, in (key, pu) order), as `_number` numbers a level: a key's local id is its rank
    among the range's distinct keys and its `n_slots` the slots of its run (the sum of `n`). Writes the keys (key,
    n_slots) in key order to `keys_path` and each protein's (pu, local) to `tok_paths[_r]`; returns (keys, slots)."""
    reader = con.sql(sql).to_arrow_reader(io.ROW_GROUP_ROWS)
    keys_w = pq.ParquetWriter(keys_path, _KEY_SCHEMA, compression="zstd", compression_level=1)
    tok_w = _Writers(tok_paths, _TOK_SCHEMA)
    nxt, last_key, run, slots = 0, None, 0, 0

    def keys_out(keys: list, n: list) -> None:
        if keys:
            keys_w.write_table(pa.table({"key": pa.array(keys, pa.binary()), "n_slots": pa.array(n, pa.uint64())}))

    try:
        for b in reader:
            n_rows = b.num_rows
            if not n_rows:
                continue
            key = b.column("key")
            w = b.column("n").to_numpy(zero_copy_only=False).astype(np.int64)
            slots += int(w.sum())
            new = np.empty(n_rows, bool)
            new[0] = last_key is None or key[0].as_py() != last_key
            new[1:] = pc.not_equal(key.slice(1), key.slice(0, n_rows - 1)).to_numpy(zero_copy_only=False)
            local = nxt - 1 + np.cumsum(new)
            starts = np.flatnonzero(new)
            if last_key is not None:
                run += int(w[:starts[0]].sum()) if len(starts) else int(w.sum())
                if len(starts):
                    keys_out([last_key], [run])
            if len(starts):
                sums = np.add.reduceat(w, starts)
                keys_out(key.take(pa.array(starts[:-1])).to_pylist(), sums[:-1].tolist())
                run = int(sums[-1])
                last_key = key[int(starts[-1])].as_py()
                nxt += len(starts)
            tok_w.write(pa.table({"pu": b.column("pu").cast(pa.binary()), "local": pa.array(local, pa.uint64())}),
                        b.column("_r").to_numpy(zero_copy_only=False).astype(np.int64))
        if last_key is not None:
            keys_out([last_key], [run])
    finally:
        reader.close()
        keys_w.close()
        tok_w.close()
    return nxt, slots


def number(root: Path, release: str, part: int, gene_call_version: str = GENE_CALL_VERSION,
           producers: list[str] | None = None, *, tmp, out: Path | None = None, redo: bool = False) -> dict:
    """Number part `part` (module docstring): the cluster keys of key range `part` at each level, ranked inside the
    range; part 0 also counts the release's family keys."""
    root, out, tv, p, sha = _start(root, out, release, gene_call_version, producers, tmp)
    n_p = p["parts"]
    _part_index(part, n_p, "number")
    work = work_dir(tmp, root, release, tv)
    _records(root, release, tv, "join", n_p, sha)
    ins = {lv: [work / f"join-{r:05d}" / f"cnt-{lv}-{part:05d}.parquet" for r in range(n_p)] for lv in _CLUSTER_LEVELS}
    _need([f for fs in ins.values() for f in fs])
    name = f"number-{part:05d}"
    d, duck = _fresh(work, name)
    con = _connect(p["memory_limit"], duck)
    keys, slots = {}, {}
    try:
        for lv in _CLUSTER_LEVELS:
            keys[lv], slots[lv] = _number_range(
                con, f"SELECT key, pu, n, {_range_sql('pu', n_p)} AS _r FROM {_rp(ins[lv])} ORDER BY key, pu",
                d / f"keys-{lv}.parquet", [d / f"tok-{lv}-{r:05d}.parquet" for r in range(n_p)])
        families = _family_keys(con, root, release, tv, p, sha, work, duck / "famkeys.parquet") if part == 0 else None
        files = _file_docs(d)
    except BaseException:
        shutil.rmtree(d, ignore_errors=True)
        raise
    finally:
        con.close()
        shutil.rmtree(duck, ignore_errors=True)
    rec = {"part": part, "plan_sha256": sha, "keys": keys, "slots": slots, "files": files,
           "rows": {lv: [files[f"tok-{lv}-{r:05d}.parquet"]["rows"] for r in range(n_p)] for lv in _CLUSTER_LEVELS},
           "cpu_min_estimate": p["cpu_min_estimate"]["number"][part]}
    if families is not None:
        rec["families"] = families
    return _finish(root, out, release, tv, name, d, rec, redo, tmp)


def _offsets(n_recs: list[dict]) -> dict[str, list[int]]:
    """Per level, the keys in the key ranges before each (the prefix sums of the number records' key counts)."""
    out = {}
    for lv in _CLUSTER_LEVELS:
        acc, offs = 0, []
        for r in n_recs:
            offs.append(acc)
            acc += int(r["keys"][lv])
        if acc > 2**56:
            raise ValueError("more than 2^56 keys at one (level, source): widen the token local field")
        out[lv] = offs
    return out


def slot(root: Path, release: str, part: int, gene_call_version: str = GENE_CALL_VERSION,
         producers: list[str] | None = None, *, tmp, out: Path | None = None, redo: bool = False) -> dict:
    """Slot part `part` (module docstring): every slot of protein range `part` with its tokens, as `run`'s step 4
    gives them, routed by write range."""
    root, out, tv, p, sha = _start(root, out, release, gene_call_version, producers, tmp)
    n_p = p["parts"]
    _part_index(part, n_p, "slot")
    work = work_dir(tmp, root, release, tv)
    _records(root, release, tv, "route", n_p, sha)
    n_recs = _records(root, release, tv, "number", n_p, sha)
    offs = _offsets(n_recs)
    slots = [work / f"route-{g:05d}" / f"slots-{part:05d}.parquet" for g in range(n_p)]
    toks = {lv: [work / f"number-{q:05d}" / f"tok-{lv}-{part:05d}.parquet" for q in range(n_p)]
            for lv in _CLUSTER_LEVELS}
    _need(slots + [f for fs in toks.values() for f in fs])
    name = f"slot-{part:05d}"
    d, duck = _fresh(work, name)
    con = _connect(p["memory_limit"], duck)
    n_w = len(p["write_ranges"])
    try:
        fam_keys = duck / "famkeys.parquet"
        n_fam = _family_keys(con, root, release, tv, p, sha, work, fam_keys)
        if n_fam != int(n_recs[0]["families"]):
            raise RuntimeError(f"tokens part {name}: {n_fam} family keys, number part 0 counted "
                               f"{n_recs[0]['families']}")
        fk = f"read_parquet({_sql_str(fam_keys)})"
        dom = _domain_sql(root, p, _in_range_sql("protein_uid", n_p, part))
        tok_sql = {lv: " UNION ALL ".join(
            f"SELECT pu, (({LEVELS[lv]}::UBIGINT << 61) + {offs[lv][q]}::UBIGINT + local) AS token_id "
            f"FROM {_rp([f])}" for q, f in enumerate(toks[lv])) for lv in _CLUSTER_LEVELS}
        k = p["fine_ranges"]  # ranges no larger than `run`'s (`plan`)
        sl = _split(con, f"SELECT hash(pu) % {k} AS _r, fidx, rn, contig_uid, ord, pu FROM {_rp(slots)}", k, duck, "s")
        dm = _split(con, f"SELECT hash(protein_uid) % {k} AS _r, * FROM ({dom})", k, duck, "d")
        tk = {lv: _split(con, f"SELECT hash(pu) % {k} AS _r, pu, token_id FROM ({tok_sql[lv]})", k, duck, f"t{lv}")
              for lv in _CLUSTER_LEVELS}
        wexpr = _write_range_sql([wr["lo"] for wr in p["write_ranges"][1:]], "s.")
        st = []
        for i in range(k):
            dmi = _rp([dm[i]])
            path = duck / f"st-{i:05d}.parquet"
            con.execute(  # `run`'s canonical family (`:500`) and slot tokens (`:536`), on this range's rows
                "COPY (SELECT s.contig_uid, s.fidx, s.rn, s.ord, kf.token_id AS f, t50.token_id AS a, "
                f"t90.token_id AS b, coalesce(pf.toks, []::UBIGINT[]) AS d, {wexpr} AS _w FROM {_rp([sl[i]])} s "
                "LEFT JOIN (SELECT protein_uid, arg_min({'src': rank + 1, 'acc': model_acc}, "
                f"  {{'r': rank, 'b': -dom_bitscore, 'a': model_acc, 'e': env_start}}) AS f FROM {dmi} "
                "  GROUP BY protein_uid) fc ON fc.protein_uid = s.pu "
                "LEFT JOIN (SELECT protein_uid, list_transform(list_sort(list({'e': env_start, 't': token_id, 'l': lib, "
                "  'a': model_acc})), lambda x: x.t) AS toks FROM ("
                "    SELECT d.protein_uid, d.env_start, d.lib, d.model_acc, k.token_id FROM ("
                "      SELECT protein_uid, env_start, lib, model_acc, min(rank) + 1 AS src "
                f"     FROM {dmi} GROUP BY protein_uid, env_start, lib, model_acc) d "
                f"    JOIN {fk} k ON k.src = d.src AND k.key = d.model_acc) "
                "  GROUP BY protein_uid) pf ON pf.protein_uid = s.pu "
                f"LEFT JOIN {fk} kf ON kf.src = fc.f.src AND kf.key = fc.f.acc "
                f"LEFT JOIN {_rp([tk['nr50'][i]])} t50 ON t50.pu = s.pu "
                f"LEFT JOIN {_rp([tk['nr90'][i]])} t90 ON t90.pu = s.pu) "
                f"TO {_sql_str(path)} (FORMAT parquet, COMPRESSION zstd)")
            st.append(path)
        _proute(con, f"SELECT _w AS _r, contig_uid, fidx, rn, ord, f, a, b, d FROM {_rp(st)}",
               [d / f"st-{w:05d}.parquet" for w in range(n_w)])
        files = _file_docs(d)
    except BaseException:
        shutil.rmtree(d, ignore_errors=True)
        raise
    finally:
        con.close()
        shutil.rmtree(duck, ignore_errors=True)
    rec = {"part": part, "plan_sha256": sha, "fine_ranges": k, "rows": [files[f"st-{w:05d}.parquet"]["rows"]
                                                                         for w in range(n_w)],
           "files": files, "cpu_min_estimate": p["cpu_min_estimate"]["slot"][part]}
    return _finish(root, out, release, tv, name, d, rec, redo, tmp)


def _write_files(batches, spec, d: Path, first: int, last: bool, est: int, max_file_bytes: int, **opts) -> list[Path]:
    """`batches` written as `io.write_parts` writes them, into `d` as `part-<first + i>.parquet`: through a private
    directory and renamed, with the small last file merged (LY-04) only in the last range (`last`), as only the true
    last file is merged when one process writes every file."""
    tmp_dir = d / ".out"
    if not last:
        opts["small_file_floor"] = 0
    written = io.write_parts(batches, spec, tmp_dir, est, max_file_bytes, **opts)
    out = []
    for i, f in enumerate(written):
        dst = d / f"part-{first + i}.parquet"
        os.replace(f, dst)
        out.append(dst)
    shutil.rmtree(tmp_dir, ignore_errors=True)
    return out


def write(root: Path, release: str, part: int, gene_call_version: str = GENE_CALL_VERSION,
          producers: list[str] | None = None, *, tmp, out: Path | None = None, redo: bool = False) -> dict:
    """Write part `part` (module docstring): the `tape_tokens` files of write range `part`."""
    root, out, tv, p, sha = _start(root, out, release, gene_call_version, producers, tmp)
    n_p = p["parts"]
    n_w = len(p["write_ranges"])
    _part_index(part, n_w, "write")
    work = work_dir(tmp, root, release, tv)
    _records(root, release, tv, "route", n_p, sha)
    _records(root, release, tv, "slot", n_p, sha)
    st = [work / f"slot-{r:05d}" / f"st-{part:05d}.parquet" for r in range(n_p)]
    nopu = [work / f"route-{g:05d}" / f"nopu-{part:05d}.parquet" for g in range(n_p)]
    _need(st + nopu)
    name = f"write-{part:05d}"
    d, duck = _fresh(work, name)
    con = _connect(p["memory_limit"], duck)
    wr = p["write_ranges"][part]
    try:
        none = duck / "nopu.parquet"
        con.execute(  # slots without a protein have no token (`run`'s range k)
            "COPY (SELECT contig_uid, fidx, rn, ord, NULL::UBIGINT AS f, NULL::UBIGINT AS a, NULL::UBIGINT AS b, "
            f"[]::UBIGINT[] AS d FROM {_rp(nopu)}) TO {_sql_str(none)} (FORMAT parquet, COMPRESSION zstd)")
        reader = con.sql(f"SELECT * FROM {_rp(st + [none])} ORDER BY contig_uid, fidx, rn, ord") \
            .to_arrow_reader(io.ROW_GROUP_ROWS)  # one scan, as `run`'s (`:563`)
        try:
            written = _write_files(_tapes_of(reader), table("tape_tokens"), d, wr["files"][0], part == n_w - 1,
                                   p["est_tok"], p["max_file_bytes"], max_slots=p["max_slots"],
                                   slots_column="nr90_tokens")
        finally:
            reader.close()
        files = _file_docs(d)
        tapes = sum(doc["rows"] for doc in files.values())
        if tapes != wr["tapes"] or len(written) not in (wr["files"][1] - wr["files"][0],
                                                        wr["files"][1] - wr["files"][0] - (part == n_w - 1)):
            raise RuntimeError(f"tokens part {name}: wrote {tapes} tapes in {len(written)} files, the plan gives its "
                               f"range {wr['tapes']} tapes in files {wr['files']}")
    except BaseException:
        shutil.rmtree(d, ignore_errors=True)
        raise
    finally:
        con.close()
        shutil.rmtree(duck, ignore_errors=True)
    rec = {"part": part, "plan_sha256": sha, "tapes": tapes, "files": files,
           "cpu_min_estimate": p["cpu_min_estimate"]["write"][part]}
    return _finish(root, out, release, tv, name, d, rec, redo, tmp)


def dict_part(root: Path, release: str, part: int, gene_call_version: str = GENE_CALL_VERSION,
              producers: list[str] | None = None, *, tmp, out: Path | None = None, redo: bool = False) -> dict:
    """Dict part `part` (module docstring): the `token_dict` files of its range of files."""
    root, out, tv, p, sha = _start(root, out, release, gene_call_version, producers, tmp)
    n_p = p["parts"]
    work = work_dir(tmp, root, release, tv)
    n_recs = _records(root, release, tv, "number", n_p, sha)
    n_dict, per, cuts = _dict_layout(p, n_recs)
    _part_index(part, len(cuts), "dict")
    offs = _offsets(n_recs)
    runs = {lv: [work / f"number-{q:05d}" / f"keys-{lv}.parquet" for q in range(n_p)] for lv in _CLUSTER_LEVELS}
    _need([f for fs in runs.values() for f in fs])
    name = f"dict-{part:05d}"
    d, duck = _fresh(work, name)
    con = _connect(p["memory_limit"], duck)
    c, e = cuts[part]
    lo, hi = c * per, min(e * per, n_dict)
    spec = table("token_dict")
    try:
        fam_keys = duck / "famkeys.parquet"
        n_fam = _family_keys(con, root, release, tv, p, sha, work, fam_keys)
        if n_fam != int(n_recs[0]["families"]):
            raise RuntimeError(f"tokens part {name}: {n_fam} family keys, number part 0 counted "
                               f"{n_recs[0]['families']}")
        names = {i + 1: lib for i, lib in enumerate(p["libraries"])}
        segs = [(0, n_fam, None, None, None)]  # (first row, rows, level, run file, offset)
        at = n_fam
        for lv in _CLUSTER_LEVELS:
            for q, r in enumerate(n_recs):
                segs.append((at, int(r["keys"][lv]), lv, runs[lv][q], offs[lv][q]))
                at += int(r["keys"][lv])

        def rows() -> Iterator[pa.RecordBatch]:  # global rows [lo, hi) in token order, as `_dict_rows` gives them
            for first, n, lv, f, off in segs:
                a, b = max(lo, first) - first, min(hi, first + n) - first
                if a >= b:
                    continue
                if lv is None:
                    yield from io.duck_batches(
                        con, f"SELECT k.token_id, 'family' AS level, s.name AS source, k.key, k.n_slots "
                             f"FROM read_parquet({_sql_str(fam_keys)}) k JOIN (VALUES "
                             + ", ".join(f"({i}, {_sql_str(nm)})" for i, nm in names.items()) +
                             f") s(src, name) ON s.src = k.src ORDER BY k.token_id LIMIT {b - a} OFFSET {a}", spec)
                else:
                    yield from io.duck_batches(
                        con, f"SELECT (({LEVELS[lv]}::UBIGINT << 61) + {off}::UBIGINT + file_row_number::UBIGINT) "
                             f"AS token_id, '{lv}' AS level, '{CLUSTER_SOURCE}' AS source, lower(hex(key)) AS key, "
                             f"n_slots FROM read_parquet({_sql_str(f)}, hive_partitioning = false, "
                             f"file_row_number = true) WHERE file_row_number >= {a} AND file_row_number < {b}", spec)

        written = _write_files(rows(), spec, d, c, part == len(cuts) - 1, EST_DICT_ROW, p["max_file_bytes"],
                               statistics=["n_slots", "key"])
        files = _file_docs(d)
        n_rows = sum(doc["rows"] for doc in files.values())
        if n_rows != hi - lo or len(written) not in (e - c, e - c - (part == len(cuts) - 1)):
            raise RuntimeError(f"tokens part {name}: wrote {n_rows} rows in {len(written)} files, its range is rows "
                               f"[{lo}, {hi}) in files [{c}, {e})")
    except BaseException:
        shutil.rmtree(d, ignore_errors=True)
        raise
    finally:
        con.close()
        shutil.rmtree(duck, ignore_errors=True)
    n_files = cuts[-1][1]
    rec = {"part": part, "plan_sha256": sha, "rows": n_rows, "families": n_fam, "files": files,
           "cpu_min_estimate": round(p["cpu_min_estimate"]["dict"] * (e - c) / n_files, 3)}
    return _finish(root, out, release, tv, name, d, rec, redo, tmp)


def merge(root: Path, release: str, gene_call_version: str = GENE_CALL_VERSION, producers: list[str] | None = None,
          *, tmp, out: Path | None = None) -> dict:
    """The step `tokens` of tokens in parts: every write and dict part's files, checked against its record by size,
    linked (or copied) into `out` at their paths, and the `release_def` written as `run` writes it; returns `run`'s
    result."""
    root, out, tv, p, sha = _start(root, out, release, gene_call_version, producers, tmp)
    rels = {"write": f"l3/tape_tokens/tape_version={tv}/release={release}", "dict": f"l3/token_dict/release={release}"}
    catalog.verify_release_def(root, release, p["stages"])
    ledger.refuse_written(root, out, list(rels.values()), f"tokens of release {release}")
    n = phase_counts(root, release, tv)
    if n["dict"] is None:
        raise FileNotFoundError(f"tokens of release {release}: the number parts are not all published")
    n_recs = _records(root, release, tv, "number", p["parts"], sha)
    work = work_dir(tmp, root, release, tv)
    n_files, rows = 0, {}
    for phase in ("write", "dict"):
        rows[phase] = 0
        for k, r in enumerate(_records(root, release, tv, phase, n[phase], sha)):
            for rel, doc in sorted(r["files"].items()):
                src = work / f"{phase}-{k:05d}" / rel
                if not src.is_file() or src.stat().st_size != doc["bytes"]:
                    raise FileNotFoundError(f"{src}: tokens part {phase}-{k:05d}'s file is lost or changed in scratch")
                dst = out / rels[phase] / rel
                dst.parent.mkdir(parents=True, exist_ok=True)
                tmp_dst = dst.with_name(f".{dst.name}.tmp-{os.getpid()}")
                tmp_dst.unlink(missing_ok=True)
                try:
                    os.link(src, tmp_dst)
                except OSError:
                    shutil.copyfile(src, tmp_dst)
                os.replace(tmp_dst, dst)
                n_files += 1
                rows[phase] += doc["rows"]
    counts = {"family": int(n_recs[0]["families"]),
              **{lv: sum(int(r["keys"][lv]) for r in n_recs) for lv in _CLUSTER_LEVELS}}
    if rows["write"] != p["tapes"] or rows["dict"] != sum(counts.values()):
        raise RuntimeError(f"tokens: the parts wrote {rows['write']} tapes and {rows['dict']} dictionary rows, the "
                           f"plan and the number parts give {p['tapes']} and {sum(counts.values())}")
    catalog.define_release(root, release, p["stages"], out=out)
    return {"tokens": {lvl: counts.get(lvl, 0) for lvl in LEVELS}, "contigs": p["tapes"], "files": n_files}




def main(argv: list[str] | None = None) -> int:
    """`python -m biobox.l3.tokens plan|route|join|number|slot|dict|write|merge` (card B-79b): one step of tokens in
    parts. Inputs are read from `--root`; the record (and the merge's files) go under `--out`, else
    `$BIOBOX_STAGING` (run-step publishes from it), else the root. `--redo` makes a part's runs again to its
    published record and writes nothing but scratch. Prints the result as JSON; a refusal exits 2."""
    ap = argparse.ArgumentParser(prog="python -m biobox.l3.tokens", description=main.__doc__)
    ap.add_argument("action", choices=("plan", *PHASES, "merge"))
    ap.add_argument("--root", required=True)
    ap.add_argument("--release", required=True)
    ap.add_argument("--gene-call-version", default=GENE_CALL_VERSION)
    ap.add_argument("--producers", help="the tape version's producers (default: the gene caller)")
    ap.add_argument("--stages", help="plan: the release's stages (default: its release_def)")
    ap.add_argument("--libraries", help="plan: domain libraries in precedence order (default: by name)")
    ap.add_argument("--without-clusters", action="store_true", help="plan: a release with no clustering (card B-51)")
    ap.add_argument("--parts", type=int, help="plan: the parts")
    ap.add_argument("--max-file-bytes", type=int, default=layout.MAX_FILE_BYTES)
    ap.add_argument("--max-slots", type=int, default=MAX_SLOTS)
    ap.add_argument("--memory-limit", default=DUCK_MEMORY_LIMIT)
    ap.add_argument("--part", type=int, help="the part, for every phase but plan and merge")
    ap.add_argument("--redo", action="store_true", help="a part: make its runs again to its record")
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
            libs = None if a.libraries is None else [x.strip() for x in a.libraries.split(",")]
            res = plan(root, a.release, stages, a.gene_call_version, libs, prods, parts=a.parts,
                       max_file_bytes=a.max_file_bytes, max_slots=a.max_slots, memory_limit=a.memory_limit, out=out,
                       tmp=a.tmp, without_clusters=a.without_clusters)
        elif a.action == "merge":
            res = merge(root, a.release, a.gene_call_version, prods, tmp=a.tmp, out=out)
        else:
            if a.part is None:
                raise ValueError(f"{a.action} needs --part")
            res = PARTS[a.action](root, a.release, a.part, a.gene_call_version, prods, tmp=a.tmp, out=out,
                                  redo=a.redo)
    except (FileNotFoundError, FileExistsError, ValueError) as e:
        print(f"refused: {e}", file=sys.stderr)
        return 2
    print(json.dumps({"release": a.release, "step": "tokens", "action": a.action, "result": res}, sort_keys=True,
                     default=str))
    return 0


PARTS = {"route": route, "join": join, "number": number, "slot": slot, "dict": dict_part, "write": write}


if __name__ == "__main__":
    sys.exit(main())
