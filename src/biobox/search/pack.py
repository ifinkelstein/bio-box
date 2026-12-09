"""Per-release search pack: build and verify (SEARCH_PLAN SD-06, SD-07; data_layer_and_tests.md §2B.2; C-12).

    <pack dir>/release=<R>/<pack_id>/
      pack_manifest.json         shards, meta files, counts, sources, rules, builder versions, and the
                                 tape_version the region flanks (feature uids) refer to
      pack_verified.json         the build's record that the pack verified (card W-19), naming the manifest
      unique/part-<k>.faa.zst    every exact-unique protein, named by protein_uid hex
      igr/part-<k>.fna.zst       IGRs >= 30 nt (+ strand), named by region_uid hex
      igr/igr_meta.parquet       search_region rows for the IGRs
      dark_orf/part-<k>.faa.zst  dark ORFs (biobox.search.orfs), named by region_uid hex
      dark_orf/dark_orf_meta.parquet
      models/<library>.hmm       the release's HMM libraries, re-written as plain HMMER3 text

S0 targets are `unique`, `igr`, `dark_orf` and `models` (ST0: no reduction). `spacers` waits
for CRISPR calls (O-ARRAY) and is listed under `missing_targets`; `nr50`, `nr90`, `segments`
and `igr90` come from S1, and the DIAMOND index of `unique` when DIAMOND enters the image.

A shard is cut once it holds `shard_text_bytes` of uncompressed FASTA (2 GiB: about 1 GiB of
protein and 0.6 GiB of nucleotide zstd), so every shard but the last of a target is over
256 MB. `pack_id` is the BLAKE3-128 of `pack_manifest.json`; the manifest holds no
timestamps, so the same inputs give the same pack_id (D-01).

The pack lives outside the data root (card W-03), in a pack directory (`bio-box pack build
--pack-dir DIR`; by default `<profile tmp>/packs` with a host profile, else beside the search work
directory, `runner.default_pack_base`); a pack directory inside the root is refused. The host profile's
`<tmp>/packs` is the host's one pack directory (card W-22): `pack`, `search`, `nbr` and `releases` find a
release's pack there with only `--profile`. It is a derived,
rebuildable cache of a release, not a release file: the same inputs give the same bytes and the same
`pack_id`, its own manifest records what it was built from, and `verify` (C-12) checks it. It is kept
off the data root because on shared storage every release's pack has files under the 64 MiB floor
(LY-04; planning/measurements/2026-11-10_search_pack_size.md). `build` writes the pack under a
temporary name in `release=<R>/` and renames it to its `pack_id`; it never overwrites a pack, and it is a
no-op, before any work, when a pack built from the same inputs (`_fingerprint`) is there and verifies.

Verified once, at build (card W-19). Before it renames the pack into place, `build` runs the checks of `verify`
on it (every file's size and sha256, each shard's record count, each target's count against its sources; not the
shard-size rule, which `pack verify` keeps) and writes `pack_verified.json`: the pack id and the full BLAKE3 of
the manifest's bytes. The record sits beside the manifest, not in it, so the manifest, and the pack id that is its
hash, are what they were before W-19: a rebuild of the same inputs gives the same pack id. A search checks only
the manifest, the record and the files' sizes (`search_check`), reads no shard to do it and writes nothing into
the pack directory. A pack built before W-19 has no record: a search verifies it in full for that run, with its
scratch in the run's work directory (`verify_dir(scratch=...)`), and `build` with the same inputs, a no-op that
verifies the pack in full, adds the record without touching the pack's files. `verify` accepts the record and
checks that it names the manifest.

Nothing but a build writes into the pack directory (card W-22), so it may be read-only for everyone but its
builder. `verify`, and the full verify of an existing pack that a no-op `build` runs, sort the release's protein
uids under `scratch` (the CLI gives the profile's per-user work directory, `<tmp>/search/<user>/work`), else
under the system temporary directory (`tempfile.gettempdir()`), never beside the pack. A no-op `build` of a pack
without a record, in a directory its caller cannot write, adds no record and says so (`_add_record`). A build that
makes a pack writes only into `release=<R>/` of the pack directory: its `.building-*` and `.scratch-*` directories
and the renamed pack.

A pack holds the release's files only (card B-28): every input is listed by `catalog.ReleaseFiles`,
from the release manifest when there is one, else from the stages of the release's `release_def`, so
a stage on disk the release does not list never enters its pack.

Bounded memory (card W-16; AGENTS §4.1). Every target's records are in uid order across the whole release
(protein_uid for `unique`, region_uid for `igr` and `dark_orf`), and region uids are hashes, so the order is
a global sort, and the bytes of the pack are those of that order. No target is held whole: it goes through
an external merge sort (`_Sorter`): up to `RUN_ROWS` rows are held, sorted and written as a run to a private
scratch directory; runs are merged `FAN_IN` at a time, each read back `MERGE_BATCH` rows at a time, until
one merge is left, which streams into the FASTA shards and the meta file (row groups of
`META_ROW_GROUP_ROWS`, each written from one contiguous chunk, as the whole-table write before W-16 cut them,
so the bytes are the same). The sort is stable, so rows with equal keys keep the order they were read in,
and duplicates resolve as before. Regions are made one contig at a time. A contig's genes come from
`protein_occurrence` (sorted by protein) regrouped by contig through the same sort; its tape (length,
topology, feature strands), its IGRs and its genetic code are read from files that are each sorted by
`contig_uid`, merged on it a batch per file at a time (`_merged`); its nucleotide sequence is resolved in one
streaming merge over `contig_index` and `seq_locator` and read from the BGZF shards in bounded `(shard, raw_digest)`
batches (`_ContigSeqStream`, card W-49).

So what is held at a time is: one sorter's buffer (`RUN_ROWS` rows: about 550 bytes per region with its
sequence, about 400 per protein plus its length, so tens of MB), `FAN_IN` runs' read batches, the meta
file's pending row group (at most `META_ROW_GROUP_ROWS` rows, about 12 MB), one contig's sequence and its
ORFs, and one batch of each input file with Arrow's read buffer of its row group. None of these grows with
the number of regions, genes or proteins of the release; the largest contig and the number of input files
bound the last two. `verify` streams too: shard records are counted while decompressing and distinct
proteins through a sorter.

The scratch directory is `release=<R>/.scratch-<pid>-<hex>` beside the build's `.building-<pid>-<hex>`
directory (both outside the data root, both ignored by `find`). Progress goes to stderr, one timestamped
line (`runstep.log`, as `run-step` writes its own: card C-13) per part as it starts and ends, per scratch run
and per shard written. A build stopped by SIGTERM, SIGHUP or SIGINT removes its `.building-*` and scratch
directories, says so on stderr and exits 143, 129 or 130 (SystemExit, or KeyboardInterrupt for SIGINT): the
next call starts again from nothing (a part is not resumed). A build killed by SIGKILL or the kernel's
OOM killer cannot clean up; its two directories are left for removal by exact path.

The estimate (card W-35; AGENTS §7.2). One process is about 86 CPU-minutes at 12.3 Gbp (measured, `rN.1`), so a
50 Gbp release passes the 300 CPU-minute budget. Before any work, `pack build` counts the release's `protein_seq`
rows (file metadata) and genome bases (the `contig_len` of its tapes, once per contig: `release_counts`), applies the
rates below (`part_cpu_min`, `one_process_cpu_min`) and prints the estimate. Without `--parts` a build whose
one-process estimate is over `stage.SHARD_MARGIN` of the profile's `cpu_min_per_process` is refused (exit 2) with the
`--parts` that fits (`one_process_refusal`); with `--parts N` each part's estimate must fit (`parts_refusal`). The
one-process build itself (`build`) is unchanged: the same code, the same bytes and pack ids.

The build in parts (`build_in_parts`, `bio-box pack build --parts N --jobs J`). A driver process, then parts, each
its own process (`python -m biobox.search.pack part`), then one last process (`... assemble`):

- The driver checks the genetic codes, hashes the inputs (the manifest's `sources`, and so the fingerprint a
  pack is matched by, as `build` does; card W-51: both in a pool of at most `PREAMBLE_MAX_THREADS` of the build's own
  threads, `--jobs`, with the same verdicts and sources as one after another: `_check_codes`, `_head_and_sources`),
  is a no-op when a pack of the same fingerprint is there and verifies, cuts
  the release (below) and writes the plan, `<work>/plan-of-<N>.json`. It launches the parts that have no output yet,
  at most J at once, one thread each, within the allowance of the hour (`stage._launch`, as `build-stage` launches
  scan shards), each under the memory cap it inherits (or a `MemoryMax` scope: `runstep.memory_cap`) at the
  profile's `nice_monolithic`; `STOP` in the data root is checked before each launch (exit 75). Then it launches
  the last process the same way, and removes the work directory once the pack is in place.
- A part computes one target's records over one range of the release with the readers of the one-process build,
  sorts them with the same `_Sorter` and writes them as one sorted run, `<work>/<name>/run.parquet`, with
  `done.json` (rows, its CPU-minutes, wall time and peak RSS, its estimate). The parts are `unique` (every
  `protein_seq` row: one part), and `igr-<k>-of-<N>` and `dark_orf-<k>-of-<N>` for k < N, each over the contigs whose
  uid lies in its range [lo, hi). The cut (`_cut`): the release's contigs in uid order (its tapes), a new part
  starting at the first contig whose genome bases before it reach k/N of the release's (the dark-ORF work is linear
  in bases, measured below); a contig is never split, and a part with no contig writes an empty run. Each reader is
  given the range: files sorted by contig uid skip row groups by their statistics and keep the rows in range,
  `protein_occurrence` (sorted by protein) keeps the rows of the range's contigs.
- The last process merges each target's runs in part order (`heapq.merge` on the target's sort key), writes the
  shards and meta files with the writers of the one-process build (`_write_unique`, `_write_region_rows`), the
  models (`_build_models`) and the manifest, verifies the pack (card W-19), writes the record and renames the pack
  into `<pack dir>/release=<R>/<pack id>`.

Where. `<work>` is `<work base>/release=<R>/<key>`, `key` a hash of the fingerprint, under the profile's tmp
(`<tmp>/scratch/pack` unless `--work` names another base), never under the data root and never in the pack
directory: the one thing a build in parts writes there is the last rename, so the work directory must be on the pack
directory's file system (checked before any part). A part writes into `.<name>.tmp-<pid>-<hex>` and renames it to
`<name>` once its run and `done.json` are written, and a reader takes only a part with its `done.json`: a part
stopped by SIGTERM, SIGHUP or SIGINT removes its temporary directory (exit 143, 129, 130), one killed by SIGKILL
leaves it, and the next driver, which holds the work directory's lock (`.lock`, one driver at a time), removes it
before it launches anything. The last process builds the pack in `<work>/.building-<pid>-<hex>` the same way. A part
whose output is there is not run again, so a build stopped between parts resumes at the parts without output.

Why the bytes cannot depend on N, on J or on which process wrote a run. The one-process bytes are those of one
stable sort of a target's rows in reading order: IGRs and dark ORFs are made contig by contig in contig uid order,
and the shards are cut by `shard_text_bytes` of the sorted stream and the meta row groups by `META_ROW_GROUP_ROWS`
rows of it, never by run or process. A part reads the rows of its contigs in that same order, and the ranges are
consecutive in uid order, so the parts in part order concatenate to the one-process reading order; a stable sort
of each part followed by a merge that takes equal keys in part order (`heapq.merge` is stable across its inputs) is
the stable sort of the whole. Equal keys (region uid and sequence) have one contig, since the region uid hashes it,
so they meet inside one part anyway. `unique` is one part reading the files in the one-process order, and keeps the
last row of a protein as it does. A run holds the rows in the sorter's own schema, through which the one-process
sorter's runs also pass; the float columns are cast to the meta schema's float32 in both paths. So the files, the
manifest and the pack id (its hash) are the same, whatever N, J or the order the parts ran in.
"""

from __future__ import annotations

import argparse
import bisect
import contextlib
import fcntl
import heapq
import itertools
import json
import math
import os
import re
import resource
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
from collections import Counter, OrderedDict, defaultdict
from collections.abc import Callable, Iterable, Iterator
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from datetime import datetime
from operator import itemgetter
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from blake3 import blake3

from biobox import catalog, ids, io, layout, provenance, runstep
from biobox.catalog import ReleaseFiles
from biobox.l0seq.bgzf import BgzfFasta
from biobox.l0seq.store import SeqStore
from biobox.l1 import domains
from biobox.l1.genecall import GENE_CALL_VERSION
from biobox.l1.igr import igr_version
from biobox.l3.geometry import junction
from biobox.l3.tapes import tape_version
from biobox.registry.schemas import UID, table
from biobox.search import fastz, orfs

PACK_FORMAT = "biobox-pack-1"
SHARD_TEXT_BYTES = 2 * 2**30
IGR_MIN_NT = 30
Z = {"z_prot": domains.Z_PROT, "dom_z": domains.DOM_Z, "z_nt_mb": 1e5}  # SD-04, DEC-04
TARGET_KIND = {"unique": "protein", "igr": "igr", "dark_orf": "dark_orf"}
MISSING_AT_S0 = {"spacers": "no CRISPR spacer calls in this release (O-ARRAY not built)"}
# card W-16, the external sort (`_Sorter`): rows held before a sorted run is written (tens of MB: module docstring),
# runs merged at once, and rows per row group of a run and per batch read back from one
RUN_ROWS = 65_536
FAN_IN = 64
MERGE_BATCH = 1_024
META_ROW_GROUP_ROWS = io.ROW_GROUP_ROWS  # row groups of <target>_meta.parquet (AGENTS §4.6; as before W-16)
BATCH_ROWS = 8_192  # rows per batch read from an input file, and per batch of meta rows
TAPE_BATCH_ROWS = 64  # tape rows (contigs, each with its slot lists) per batch read from a tape file
_STOP_CODES = {signal.SIGTERM: 143, signal.SIGHUP: 129}  # exit codes of a build stopped by a signal (128 + signum)

MANIFEST = "pack_manifest.json"
# card W-19: the build's record that it verified the pack (C-12), beside the manifest and not in it, so the manifest
# and the pack id (its hash) are what they were before the record existed (module docstring)
VERIFIED = "pack_verified.json"
# the manifest keys that, with each target's `sources`, say what a pack was built from (`_fingerprint`)
FINGERPRINT_KEYS = ("pack_format", "release_id", "gene_call_version", "igr_version", "tape_version", "z", "rules",
                    "builder", "missing_targets")
_REGION = table("search_region").schema
# a region row in the sorter: its sort key (region_uid, sequence), then the other search_region columns
_REGION_SORT = pa.schema([_REGION.field("region_uid"), pa.field("seq", pa.string()), *list(_REGION)[1:]])
_PROTEIN_SORT = pa.schema([pa.field("protein_uid", UID), pa.field("seq", pa.string())])
_GENE_SORT = pa.schema([table("protein_occurrence").schema.field(c) for c in ("contig_uid", "start", "end", "strand")])
_SEQ_BUCKET = pa.schema([pa.field("name", pa.string()), pa.field("seq", pa.string())])
MAX_WRITE_SHARDS = 8  # card W-46: at most 8 shards written per `write-<target>-<g>-of-<G>` process
# card W-49: single-pass `contig_index` -> `seq_locator` resolution and shard-ordered BGZF batch sequence reads
_LOC_WANT = pa.schema([pa.field("raw_digest", pa.binary(32)), pa.field("contig_uid", UID)])
_LOC_CU = pa.schema([
    pa.field("contig_uid", UID),
    pa.field("shard", pa.string()),
    pa.field("raw_digest", pa.binary(32)),
    pa.field("contig_len", pa.int64()),
])
SEQ_BATCH_CONTIGS = 4_096
SEQ_BATCH_BASES = 32 * 2**20
MAX_OPEN_SHARDS = 8
SHARD_CACHE_BLOCKS = 8
# card W-51: the preamble (the genetic-code check and the hashes of the input files) runs in a pool of at most this
# many threads (and no more than the build's own threads)
PREAMBLE_MAX_THREADS = 8


class NoPack(FileNotFoundError):
    """No pack of the release in the pack directory; the message names the command that builds one."""


class Stopped(SystemExit):
    """A build ended by SIGTERM or SIGHUP, after its directories were removed; the exit code is 128 + signum."""


_WHO = threading.local()  # who the progress lines name: "pack build", or "pack part <name>" in a part (card W-35)


def _log(msg: str) -> None:
    runstep.log(getattr(_WHO, "name", "pack build"), msg)


def release_dir(packs: Path, release: str) -> Path:
    """Where the packs of a release live in the pack directory `packs`."""
    return Path(packs) / f"release={release}"


def pack_dir(packs: Path, release: str, pack_id: bytes | str) -> Path:
    """The pack of `release` with `pack_id` in the pack directory `packs`: `<packs>/release=<R>/<pack_id>`."""
    return release_dir(packs, release) / (pack_id if isinstance(pack_id, str) else pack_id.hex())


def outside_root(root: Path, path: Path, what: str) -> Path:
    """`path`, after refusing (ValueError) a path that is the data root or lies under it (card W-03: nothing in
    the search path writes under the root)."""
    r, p = Path(root).resolve(), Path(path).resolve()
    if p == r or p.is_relative_to(r):
        raise ValueError(f"{what} {path} lies under the data root {root}; the search path writes nothing under the "
                         "root: give a directory outside it")
    return Path(path)


def build_command(root: Path, release: str, packs: Path) -> str:
    """The `pack build` command a missing pack's refusal names (card W-16: `--model` is optional; it is needed
    only for the release's own domain libraries, and an `hmm_file` or `sequences` seed needs none)."""
    return (f"bio-box pack build --root {root} --release {release} --pack-dir {packs} "
            "(add --model <library>-<version>=<HMM file> for each domain library of the release, if it has any)")


def find(packs: Path, release: str, pack_id: bytes | str | None = None, *, root: Path | None = None) -> Path:
    """The pack directory of `release` in `packs` (of `pack_id`, when given). NoPack, naming the command that
    builds it, when there is none; ValueError when several packs of the release are there and none is named."""
    if pack_id is not None:
        d = pack_dir(packs, release, pack_id)
        found = [d] if (d / MANIFEST).is_file() else []
    else:
        base = release_dir(packs, release)
        found = sorted(p for p in base.iterdir() if not p.name.startswith(".") and (p / MANIFEST).is_file()) \
            if base.is_dir() else []
    if not found:
        what = "search pack " if pack_id is None else \
            f"search pack {pack_id if isinstance(pack_id, str) else pack_id.hex()} "
        raise NoPack(f"no {what}of release {release} in the pack directory {packs}; build it with: "
                     f"{build_command(root or '<data root>', release, packs)}")
    if len(found) > 1:
        raise ValueError(f"{len(found)} search packs of release {release} in {release_dir(packs, release)} "
                         f"({', '.join(p.name for p in found)}); keep the one to search and remove the others")
    return found[0]


def _rel(root: Path, p: Path) -> str:
    return catalog.root_rel_path(root, p)


def _preamble_threads(jobs: int | None = None) -> int:
    """The threads of the preamble's pool (card W-51): the build's own (`jobs` of a build in parts, else the
    `BIOBOX_THREADS` that run-step gives a step), at least 1 and at most `PREAMBLE_MAX_THREADS`."""
    if jobs is None:
        try:
            jobs = int(os.environ.get("BIOBOX_THREADS", "1"))
        except ValueError:
            jobs = 1
    return max(1, min(PREAMBLE_MAX_THREADS, jobs))


def _pooled(fn: Callable, items: list, threads: int) -> list:
    """`[fn(x) for x in items]`, in that order, by a pool of at most `threads` threads (card W-51); the work must
    release the GIL to gain from it (file reads, hashlib, Arrow)."""
    if threads <= 1 or len(items) <= 1:
        return [fn(x) for x in items]
    with ThreadPoolExecutor(max_workers=min(threads, len(items)), thread_name_prefix="pack-preamble") as ex:
        return list(ex.map(fn, items))


def _sha256_hex(path: Path) -> str:
    return ids.sha256_file(path).hex()


def _digests(paths: Iterable[Path], threads: int = 1) -> dict[Path, str]:
    """The sha256 (hex) of each distinct file of `paths`, hashed in a pool of `threads` (card W-51)."""
    uniq = sorted(set(paths))
    return dict(zip(uniq, _pooled(_sha256_hex, uniq, threads)))


def _source_hash(root: Path, paths: list[Path], digests: dict[Path, str] | None = None) -> dict:
    """The files and the BLAKE3 of `<path>:<sha256>` lines over `paths` in canonical root-relative path order; the
    sha256s from `digests` when given (card W-51: hashed beforehand in a pool), the bytes the same either way."""
    h = blake3()
    for p in sorted(paths, key=lambda x: _rel(root, x)):
        h.update(f"{_rel(root, p)}:{digests[p] if digests is not None else _sha256_hex(p)}\n".encode())
    return {"files": len(paths), "blake3": h.hexdigest()}


def _protein_files(rf: ReleaseFiles, gcv: str) -> list[Path]:
    return rf.table("protein_seq", gene_call_version=gcv)


def _occurrence_files(rf: ReleaseFiles, gcv: str) -> list[Path]:
    return rf.table("protein_occurrence", gene_call_version=gcv)


def _igr_files(rf: ReleaseFiles, iv: str) -> list[Path]:
    """The IGR files of igr version iv (`<tape_version>-igr1`, card B-20)."""
    return rf.table("igr", igr_version=iv)


def _tape_files(rf: ReleaseFiles, tv: str) -> list[Path]:
    return rf.table("contig_tapes", tape_version=tv)


def manifest_tape_version(manifest: dict) -> str:
    """The tape version a pack's flanks refer to, and so the one its runs read (card B-16); a manifest
    from before B-16 names none and was built from the gene-call producer's."""
    return manifest.get("tape_version") or tape_version([manifest["gene_call_version"]])


# --- streaming readers (card W-16) ------------------------------------------------------------------------------


@dataclass(frozen=True)
class _Range:
    """The contig uids [lo, hi) of a part (card W-35); None is unbounded on that side; `empty` holds none."""
    lo: bytes | None = None
    hi: bytes | None = None
    empty: bool = False

    @classmethod
    def of(cls, part: dict) -> "_Range":
        """The range of a part of the plan (`_cut`), whose bounds are hex or None."""
        return cls(None if part["lo"] is None else bytes.fromhex(part["lo"]),
                   None if part["hi"] is None else bytes.fromhex(part["hi"]), part["empty"])

    def has(self, key: bytes) -> bool:
        return not self.empty and (self.lo is None or key >= self.lo) and (self.hi is None or key < self.hi)

    def may_hold(self, bounds: tuple[bytes, bytes] | None) -> bool:
        """Whether a row group whose keys lie in `bounds` (min, max; None when unknown) may hold a key in range."""
        if self.empty:
            return False
        if bounds is None:
            return True
        return (self.lo is None or bounds[1] >= self.lo) and (self.hi is None or bounds[0] < self.hi)

    def cut(self, keys: list) -> tuple[int, int]:
        """The slice of `keys` (sorted) in range."""
        if self.empty:
            return 0, 0
        a = 0 if self.lo is None else bisect.bisect_left(keys, self.lo)
        z = len(keys) if self.hi is None else bisect.bisect_left(keys, self.hi)
        return a, max(a, z)


def _group_bounds(md: pq.FileMetaData, i: int, name: str) -> tuple[bytes, bytes] | None:
    """(min, max) of the column `name` in row group `i` from its statistics; None when they are missing."""
    rg = md.row_group(i)
    for j in range(rg.num_columns):
        c = rg.column(j)
        if c.path_in_schema == name:
            s = c.statistics
            if s is not None and s.has_min_max and isinstance(s.min, bytes) and isinstance(s.max, bytes):
                return s.min, s.max
            return None
    return None


def _batches(path: Path, cols: list[str], batch_rows: int, rng: _Range | None = None) -> Iterator[pa.RecordBatch]:
    """Batches of at most `batch_rows` rows of `cols` of one Parquet file, read one row group at a time. Not
    `ParquetFile.iter_batches`: it reads ahead, a whole file at a time (64 readers of 26 MB files held 1.03 GB
    of Arrow memory, against 28 MB read a row group each: measured, wilkcomp02, 2026-11-10, pyarrow of image
    bio-box-test_74b3e05). With `rng` (card W-35), a row group whose statistics on `cols[0]` say it holds no key
    in range is not read (the rows read are not filtered here)."""
    pf = pq.ParquetFile(path)
    for i in range(pf.metadata.num_row_groups):
        if rng is not None and not rng.may_hold(_group_bounds(pf.metadata, i, cols[0])):
            continue
        yield from pf.read_row_group(i, columns=cols, use_threads=False).to_batches(max_chunksize=batch_rows)


def _file_rows(path: Path, cols: list[str], batch_rows: int, rng: _Range | None = None) -> Iterator[tuple]:
    """The rows of one Parquet file as tuples of `cols`, `batch_rows` at a time; the file must be sorted by its
    first column (ValueError otherwise, since `_merged` relies on it). With `rng`, only the rows whose first column
    is in range (card W-35)."""
    prev = None
    for b in _batches(path, cols, batch_rows, rng):
        lists = [b.column(c).to_pylist() for c in cols]
        del b
        keys = lists[0]
        if keys and ((prev is not None and keys[0] < prev) or any(a > b for a, b in zip(keys, keys[1:]))):
            raise ValueError(f"{path}: rows are not sorted by {cols[0]}")
        if keys:
            prev = keys[-1]
        if rng is not None:
            a, z = rng.cut(keys)
            if (a, z) != (0, len(keys)):
                lists = [x[a:z] for x in lists]
        yield from zip(*lists)


def _merged(files: list[Path], cols: list[str], batch_rows: int | None = None,
            rng: _Range | None = None) -> Iterator[tuple]:
    """The rows of `files` (each sorted by `cols[0]`) as tuples of `cols`, merged in `cols[0]` order; equal keys
    come in file order, then row order, as reading the files one after another gives them. One batch of
    `batch_rows` rows (default `BATCH_ROWS`) of each file is held at a time (and Arrow's read buffer of its row
    group). With `rng`, the rows whose key is in range (card W-35), in the same order."""
    n = batch_rows or BATCH_ROWS
    return heapq.merge(*(_file_rows(f, cols, n, rng) for f in files), key=itemgetter(0))


def _grouped(rows: Iterator[tuple]) -> Iterator[tuple[bytes, list[tuple]]]:
    """(key, its rows) for rows that come in key order (the key is each row's first field)."""
    cur, held = None, []
    for r in rows:
        if r[0] != cur:
            if held:
                yield cur, held
            cur, held = r[0], []
        held.append(r)
    if held:
        yield cur, held


class _Keyed:
    """A stream of (key, value) in key order, read forward: `take(key)` is the value of `key`, or `default`
    when the stream has none (keys before it are skipped)."""

    def __init__(self, it: Iterator[tuple], default=None):
        self._it, self._default = iter(it), default
        self._head = next(self._it, None)

    def take(self, key):
        while self._head is not None and self._head[0] < key:
            self._head = next(self._it, None)
        if self._head is not None and self._head[0] == key:
            v = self._head[1]
            self._head = next(self._it, None)
            return v
        return self._default


def _contig_tapes(files: list[Path], with_strands: bool,
                  rng: _Range | None = None) -> Iterator[tuple[bytes, tuple[int, bool, dict | None]]]:
    """(contig_uid, (contig_len, is_circular, strand of each feature uid or None)) per contig of the tapes, in
    contig_uid order; a contig on several tape rows takes the last row's length, is circular when any row says
    so, and has the strands of all its rows (as the whole-release dictionaries before W-16 had them). With `rng`,
    the contigs in range (card W-35)."""
    cols = ["contig_uid", "contig_len", "is_circular"] + (["feature_uids", "strands"] if with_strands else [])
    for cu, rows in _grouped(_merged(files, cols, TAPE_BATCH_ROWS, rng)):
        strands = None
        if with_strands:
            strands = {}
            for r in rows:
                strands.update(zip(r[3], r[4]))
        yield cu, (rows[-1][1], any(r[2] for r in rows), strands)


def _contig_codes(files: list[Path], rng: _Range | None = None) -> Iterator[tuple[bytes, int]]:
    """(contig_uid, genetic code) in contig_uid order: the commonest code among the contig's CDS features (ties:
    the code met first in file order, then row order, as a Counter fed in that order gives it). With `rng`, the
    contigs in range (card W-35)."""
    for cu, rows in _grouped(_merged(files, ["contig_uid", "genetic_code"], rng=rng)):
        yield cu, Counter(r[1] for r in rows).most_common(1)[0][0]


def _file_codes(path: Path) -> tuple[set, bool]:
    """(the distinct genetic codes of one `feature_protein` file, whether its rows are in `contig_uid` order), read a
    row group of two columns at a time with Arrow (card W-51; no Python object per row)."""
    codes: set = set()
    prev: bytes | None = None
    pf = pq.ParquetFile(path)
    for i in range(pf.metadata.num_row_groups):
        t = pf.read_row_group(i, columns=["contig_uid", "genetic_code"], use_threads=False)
        if t.num_rows == 0:
            continue
        codes.update(pc.unique(t.column("genetic_code")).to_pylist())
        cu = t.column("contig_uid").combine_chunks()
        if cu.null_count or cu.type.byte_width != 16:
            return codes, False
        raw = np.frombuffer(cu.buffers()[1], dtype=np.uint8)[cu.offset * 16:(cu.offset + len(cu)) * 16]
        k = raw.reshape(-1, 16).copy().view(">u8")  # (rows, 2): the uid as two big-endian halves, compared in order
        hi, lo = k[:, 0], k[:, 1]
        if bool(np.any((hi[1:] < hi[:-1]) | ((hi[1:] == hi[:-1]) & (lo[1:] < lo[:-1])))):
            return codes, False
        first, last = raw[:16].tobytes(), raw[-16:].tobytes()
        if prev is not None and first < prev:
            return codes, False
        prev = last
    return codes, True


def _check_codes(rf: ReleaseFiles, gcv: str, threads: int = 1) -> None:
    """Fail fast, before anything is written, on a genetic code the dark-ORF stage cannot translate.

    Card W-51: the files are scanned in a pool of `threads` for their distinct codes and their order. When every file
    is in `contig_uid` order and every code met is one the dark-ORF stage translates, no contig's commonest code can
    fail, so the check passes, as the contig-by-contig check below would. Otherwise that check runs as it did (the same
    verdict and message: the first contig in uid order whose commonest code fails, or the file out of order)."""
    files = rf.table("feature_protein", gene_call_version=gcv)
    scans = _pooled(_file_codes, files, threads)
    if all(ordered for _, ordered in scans):
        try:
            for code in {c for codes, _ in scans for c in codes}:
                orfs.check_code(code)
            return
        except (ValueError, TypeError):
            pass
    _check_codes_by_contig(rf, gcv)


def _check_codes_by_contig(rf: ReleaseFiles, gcv: str) -> None:
    """The check contig by contig (before card W-51, the only one): each contig's commonest code (`_contig_codes`)."""
    ok: set[int] = set()
    for cu, code in _contig_codes(rf.table("feature_protein", gene_call_version=gcv)):
        if code in ok:
            continue
        try:
            orfs.check_code(code)
        except ValueError as e:
            raise ValueError(f"{e}; first contig using it: {cu.hex()}") from None
        ok.add(code)


def _chunks(rows: Iterable[tuple], n: int) -> Iterator[list[tuple]]:
    it = iter(rows)
    while chunk := list(itertools.islice(it, n)):
        yield chunk


def _table(rows: list[tuple], schema: pa.Schema) -> pa.Table:
    """Rows (tuples in the order of `schema`) as one table, each column one contiguous array."""
    cols = list(zip(*rows)) if rows else [()] * len(schema)
    return pa.Table.from_arrays([pa.array(c, type=f.type) for c, f in zip(cols, schema)], schema=schema)


def _write_run(path: Path, schema: pa.Schema, rows: Iterable[tuple]) -> int:
    """Rows (tuples in the order of `schema`) as a sorted run at `path`, row groups of `MERGE_BATCH` rows; the rows
    written. A sorter's scratch run, and a part's output (card W-35)."""
    n = 0
    # no statistics: a merged run has thousands of row groups, and min/max of sequences would fill its footer
    with pq.ParquetWriter(path, schema, compression="zstd", compression_level=1, write_statistics=False) as w:
        for chunk in _chunks(rows, MERGE_BATCH):
            w.write_table(_table(chunk, schema), row_group_size=MERGE_BATCH)
            n += len(chunk)
    return n


def _read_run(path: Path, schema: pa.Schema) -> Iterator[tuple]:
    """The rows of a run (`_write_run`) as tuples, `MERGE_BATCH` rows read at a time."""
    names = schema.names
    for b in _batches(path, names, MERGE_BATCH):
        yield from zip(*(b.column(n).to_pylist() for n in names))


class _Sorter:
    """An external merge sort (card W-16) of rows (tuples in the order of `schema`) by `key`, stable: rows with
    equal keys come out in the order they were added. Up to `RUN_ROWS` rows are held; then they are sorted and
    written as a run (Parquet, row groups of `MERGE_BATCH` rows) under `directory`. `rows()` merges the runs
    `FAN_IN` at a time into longer runs until at most `FAN_IN` are left and streams the last merge, reading
    each run `MERGE_BATCH` rows at a time; with no run written, the held rows are sorted in memory. Progress
    lines name `what` (none when it is None)."""

    def __init__(self, directory: Path, schema: pa.Schema, key: Callable | None, what: str | None):
        self.dir, self.schema, self.key, self.what = directory, schema, key, what
        self.n = 0
        self._held: list[tuple] = []
        self._runs: list[Path] = []
        self._k = 0

    def add(self, row: tuple) -> None:
        self._held.append(row)
        self.n += 1
        if len(self._held) >= RUN_ROWS:
            self._spill()

    def _write(self, rows: Iterable[tuple]) -> Path:
        self.dir.mkdir(parents=True, exist_ok=True)
        path = self.dir / f"run-{self._k:06d}.parquet"
        self._k += 1
        _write_run(path, self.schema, rows)
        return path

    def _spill(self) -> None:
        self._held.sort(key=self.key)
        self._runs.append(self._write(self._held))
        self._held = []
        if self.what and len(self._runs) % 16 == 1:
            _log(f"{self.what}: {self.n:,} rows read, sorted run {len(self._runs)} written")

    def _read(self, path: Path) -> Iterator[tuple]:
        return _read_run(path, self.schema)

    def _merge(self, paths: list[Path]) -> Iterator[tuple]:
        return heapq.merge(*(self._read(p) for p in paths), key=self.key)

    def rows(self) -> Iterator[tuple]:
        if not self._runs:
            self._held.sort(key=self.key)
            held, self._held = self._held, []
            yield from held
            return
        if self._held:
            self._spill()
        runs = self._runs
        while len(runs) > FAN_IN:
            if self.what:
                _log(f"{self.what}: merging {len(runs)} sorted runs, {FAN_IN} at a time")
            merged = []
            for i in range(0, len(runs), FAN_IN):
                group = runs[i:i + FAN_IN]
                if len(group) == 1:
                    merged.append(group[0])
                    continue
                merged.append(self._write(self._merge(group)))
                for p in group:
                    p.unlink()
            runs = merged
        self._runs = runs
        yield from self._merge(runs)

    def close(self) -> None:
        shutil.rmtree(self.dir, ignore_errors=True)


class _ArrayKeys:
    """Read-only sequence view of an Arrow binary array so `bisect` probes O(log n) entries without `.to_pylist()`."""

    __slots__ = ("_a",)

    def __init__(self, a: pa.Array):
        self._a = a

    def __len__(self) -> int:
        return len(self._a)

    def __getitem__(self, i: int):
        return self._a[i].as_py()


class _LocatorCursor:
    """Monotonic forward cursor over one sorted `seq_locator` Parquet file (card W-49).

    Skips row groups whose footer `max < target_rd` without decoding them, defers decoding when `min > target_rd`,
    and decodes each touched row group at most once across an ascending stream of `raw_digest` lookups.
    """

    def __init__(self, path: Path):
        self._path = Path(path)
        self._pf: pq.ParquetFile | None = pq.ParquetFile(self._path)
        md = self._pf.metadata
        self._rgs: list[tuple[int, tuple[bytes, bytes] | None]] = []
        prev_max: bytes | None = None
        for g in range(md.num_row_groups):
            if md.row_group(g).num_rows == 0:
                continue
            bounds = _group_bounds(md, g, "raw_digest")
            if bounds is not None:
                lo, hi = bounds
                if lo > hi or (prev_max is not None and lo < prev_max):
                    raise ValueError(f"{self._path}: row group {g} is not sorted by raw_digest (LY-02)")
                prev_max = hi
            self._rgs.append((g, bounds))
        self._rg_pos = 0
        self._table: pa.Table | None = None
        self._keys: _ArrayKeys | None = None
        self._cur_max: bytes | None = None
        self._row_pos = 0

    def find(self, target_rd: bytes) -> tuple[str, int] | None:
        if self._table is not None and self._cur_max is not None and self._cur_max < target_rd:
            self._table = self._keys = self._cur_max = None
            self._row_pos = 0
        while self._table is None:
            if self._rg_pos >= len(self._rgs):
                return None
            g, bounds = self._rgs[self._rg_pos]
            if bounds is not None:
                if bounds[1] < target_rd:
                    self._rg_pos += 1
                    continue
                if bounds[0] > target_rd:
                    return None
            self._rg_pos += 1
            assert self._pf is not None
            t = self._pf.read_row_group(g, columns=["raw_digest", "shard", "contig_len"], use_threads=False)
            if t.num_rows == 0:
                continue
            keys = _ArrayKeys(t.column("raw_digest").combine_chunks())
            cur_max = keys[len(keys) - 1]
            if cur_max < target_rd:
                continue
            self._table = t
            self._keys = keys
            self._cur_max = cur_max
            self._row_pos = 0
        assert self._keys is not None and self._table is not None
        pos = bisect.bisect_left(self._keys, target_rd, lo=self._row_pos)
        self._row_pos = pos
        if pos < len(self._keys) and self._keys[pos] == target_rd:
            return (
                self._table.column("shard")[pos].as_py(),
                self._table.column("contig_len")[pos].as_py(),
            )
        return None

    def close(self) -> None:
        self._table = self._keys = self._cur_max = self._pf = None


def _index_file_defaults(fi: int, path: Path, rng: _Range | None) -> Iterator[tuple[bytes, int, bytes]]:
    """First `(contig_uid, fi, raw_digest)` with `is_default_variant == True` per `contig_uid` in `path` (within `rng`),
    streamed one row group / batch at a time (card W-49)."""
    prev_all: bytes | None = None
    emitted_cu: bytes | None = None
    for b in _batches(path, ["contig_uid", "raw_digest", "is_default_variant"], BATCH_ROWS, rng):
        if b.num_rows == 0:
            continue
        cu_col = b.column("contig_uid")
        first_cu = cu_col[0].as_py()
        last_cu = cu_col[len(cu_col) - 1].as_py()
        if prev_all is not None and first_cu < prev_all:
            raise ValueError(f"{path}: rows are not sorted by contig_uid")
        prev_all = last_cu
        fb = b.filter(b.column("is_default_variant"))
        del b, cu_col
        if fb.num_rows == 0:
            continue
        cuids = fb.column("contig_uid").to_pylist()
        rds = fb.column("raw_digest").to_pylist()
        del fb
        if any(a > c for a, c in zip(cuids, cuids[1:])):
            raise ValueError(f"{path}: rows are not sorted by contig_uid")
        if rng is not None:
            a, z = rng.cut(cuids)
            if a >= z:
                continue
            if (a, z) != (0, len(cuids)):
                cuids = cuids[a:z]
                rds = rds[a:z]
        for cu, rd in zip(cuids, rds):
            if cu != emitted_cu:
                emitted_cu = cu
                yield cu, fi, rd


class _ContigSeqStream:
    """Stream full forward contig sequences in ascending `contig_uid` order (card W-49).

    Resolves `(contig_uid -> shard, raw_digest, contig_len)` for `rng` in one streaming pass over `contig_index` and
    `seq_locator` (decoding each `seq_locator` row group at most once, keeping earliest-stage precedence to match
    `SeqStore`), then reads BGZF sequences in bounded batches (`<= SEQ_BATCH_CONTIGS`, `<= SEQ_BATCH_BASES`) sorted
    internally by `(shard, raw_digest)` (exact BGZF file-offset order) with at most `MAX_OPEN_SHARDS` open
    `BgzfFasta` handles.
    """

    def __init__(self, root: Path, rf: ReleaseFiles, scratch: Path, rng: _Range | None = None):
        self._root = Path(root)
        self._rf = rf
        self._scratch = Path(scratch)
        self._rng = rng
        self._loc_files = rf.table("seq_locator")
        self._prepared = False
        self._loc_cu: _Sorter | None = None
        self._loc_keyed: _Keyed | None = None
        self._last_cu: bytes | None = None
        self._last_loc: tuple | None = None
        self._shards: OrderedDict[str, BgzfFasta] = OrderedDict()

    def _prepare(self) -> None:
        if self._prepared:
            return
        if not self._loc_files:
            raise FileNotFoundError(f"{self._root / 'l0seq/seq_locator'}: no seq_locator files in stages {self._rf.stages}")
        idx_files = self._rf.table("contig_index")
        loc_want = _Sorter(self._scratch / "loc_want", _LOC_WANT, itemgetter(0), None)
        loc_cu = _Sorter(self._scratch / "loc_cu", _LOC_CU, itemgetter(0), None)
        try:
            try:
                merged_idx = heapq.merge(
                    *(_index_file_defaults(fi, f, self._rng) for fi, f in enumerate(idx_files)),
                    key=itemgetter(0, 1),
                )
                last_cu: bytes | None = None
                for cu, _, rd in merged_idx:
                    if cu != last_cu:
                        last_cu = cu
                        loc_want.add((rd, cu))
                if loc_want.n > 0:
                    cursors = [_LocatorCursor(f) for f in self._loc_files]
                    try:
                        for rd, grp in _grouped(loc_want.rows()):
                            hit: tuple[str, int] | None = None
                            for cur in cursors:
                                hit = cur.find(rd)
                                if hit is not None:
                                    break
                            shard, clen = hit if hit is not None else (None, 0)
                            for _, cu in grp:
                                loc_cu.add((cu, shard, rd, clen))
                    finally:
                        for cur in cursors:
                            cur.close()
                        cursors.clear()
            finally:
                loc_want.close()
            self._loc_cu = loc_cu
            self._loc_keyed = _Keyed(((r[0], r[1:]) for r in loc_cu.rows()), None)
            self._prepared = True
        except BaseException:
            loc_cu.close()
            raise

    def _take_loc(self, cu: bytes) -> tuple[str, bytes, int]:
        assert self._loc_keyed is not None
        if self._last_cu is not None:
            if cu < self._last_cu:
                raise ValueError("stream_contigs requires items in non-decreasing contig_uid order")
            if cu == self._last_cu:
                loc = self._last_loc
            else:
                loc = self._loc_keyed.take(cu)
                self._last_cu, self._last_loc = cu, loc
        else:
            loc = self._loc_keyed.take(cu)
            self._last_cu, self._last_loc = cu, loc
        if loc is None:
            raise KeyError(f"contig_uid {cu.hex()} is in none of the stages {self._rf.stages} this store reads")
        shard, rd, clen = loc
        if shard is None:
            raise KeyError(f"raw_digest {rd.hex()} is in none of the stages {self._rf.stages} this store reads")
        return shard, rd, clen

    def _get_shard(self, shard: str) -> BgzfFasta:
        bf = self._shards.pop(shard, None)
        if bf is not None:
            self._shards[shard] = bf
            return bf
        while len(self._shards) >= MAX_OPEN_SHARDS:
            _, old = self._shards.popitem(last=False)
            old.close()
        shard_path = catalog.resolve_stage_file(self._root, shard)
        hot_fai = self._root / f"{shard}.fai"
        hot_gzi = self._root / f"{shard}.gzi"
        bf = BgzfFasta(
            shard_path,
            cache_blocks=SHARD_CACHE_BLOCKS,
            fai_path=hot_fai if hot_fai.is_file() else None,
            gzi_path=hot_gzi if hot_gzi.is_file() else None,
        )
        self._shards[shard] = bf
        return bf

    def stream_contigs(self, items: Iterable[tuple[bytes, object]]) -> Iterator[tuple[bytes, bytes, object]]:
        it = iter(items)
        first = next(it, None)
        if first is None:
            return
        self._prepare()
        shard0, rd0, clen0 = self._take_loc(first[0])
        pending: tuple[bytes, object, str, bytes, int] | None = (first[0], first[1], shard0, rd0, clen0)
        while pending is not None:
            batch = [pending]
            batch_bases = pending[4]
            pending = None
            for cu, payload in it:
                shard, rd, clen = self._take_loc(cu)
                if len(batch) >= SEQ_BATCH_CONTIGS or batch_bases + clen > SEQ_BATCH_BASES:
                    pending = (cu, payload, shard, rd, clen)
                    break
                batch.append((cu, payload, shard, rd, clen))
                batch_bases += clen
            m = len(batch)
            by_shard: dict[str, list[tuple[bytes, int, int]]] = defaultdict(list)
            for idx, (_, _, shard, rd, clen) in enumerate(batch):
                by_shard[shard].append((rd, clen, idx))
            seqs: list[bytes] = [b""] * m
            shard_order = [s for s in self._shards if s in by_shard] + sorted(
                s for s in by_shard if s not in self._shards
            )
            for shard in shard_order:
                reqs = by_shard[shard]
                reqs.sort(key=itemgetter(0))
                bf = self._get_shard(shard)
                for rd, clen, idx in reqs:
                    seqs[idx] = bf.fetch(rd.hex(), 0, clen)
            del by_shard
            for idx in range(m):
                cu, payload, _, _, _ = batch[idx]
                seq = seqs[idx]
                seqs[idx] = b""
                yield cu, seq, payload
            del batch, seqs

    def close(self) -> None:
        while self._shards:
            _, bf = self._shards.popitem(last=False)
            bf.close()
        self._loc_keyed = None
        if self._loc_cu is not None:
            self._loc_cu.close()
            self._loc_cu = None
        shutil.rmtree(self._scratch, ignore_errors=True)

    def __enter__(self) -> "_ContigSeqStream":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()


def _iter_contig_seqs(
    store: _ContigSeqStream | SeqStore | None, items: Iterable[tuple[bytes, object]]
) -> Iterator[tuple[bytes, bytes, object]]:
    if isinstance(store, _ContigSeqStream):
        yield from store.stream_contigs(items)
    elif store is None:
        for cu, _ in items:
            raise KeyError(f"contig_uid {cu.hex()}: release has no seq_locator files")
    else:
        for cu, payload in items:
            yield cu, store.get(cu), payload


def _gc(seq: bytes) -> float:
    s = seq.upper()
    acgt = sum(s.count(b) for b in (b"A", b"C", b"G", b"T"))
    return (s.count(b"G") + s.count(b"C")) / acgt if acgt else 0.0


def _region(kind: str, cu: bytes, start: int, end: int, strand: int, n_residues: int, **kw) -> dict:
    row = {"region_uid": ids.region_uid(cu, start, end, strand), "target_kind": kind, "contig_uid": cu,
           "start": start, "end": end, "strand": strand, "n_residues": n_residues,
           "orientation": None, "gc": None, "dist_to_contig_end_bp": None,
           "partial": False, "at_contig_end": False, "gene_overlap_frac": None, "genetic_code": None,
           "left_feature_uid": None, "right_feature_uid": None}
    row.update(kw)
    return row


# --- writers ---------------------------------------------------------------------------------------------------


class _Shards(fastz.ShardWriter):
    """`fastz.ShardWriter` that logs each shard as it is closed."""

    def __init__(self, directory: Path, suffix: str, shard_text_bytes: int, target: str, start_shard: int = 0):
        super().__init__(directory, suffix, shard_text_bytes, start_shard=start_shard)
        self.target = target

    def _closed(self) -> None:
        s = self.shards[-1]
        _log(f"{self.target}: shard {s['path'].name} written: {s['n_seq']:,} sequences, {s['n_residues']:,} "
             f"residues, {s['path'].stat().st_size:,} bytes")

    def close(self) -> list[dict]:
        was_open = self._out is not None
        out = super().close()
        if was_open:
            self._closed()
        return out

    def done(self) -> list[dict]:
        """Close, as `fastz.write_records` ends: an empty target is one empty shard."""
        if not self.shards:
            self._open()
        return self.close()


class _Meta:
    """`<target>_meta.parquet`, written a row group at a time: the same bytes as `pq.write_table` of the whole
    table with `row_group_size=META_ROW_GROUP_ROWS` (each row group from one contiguous chunk per column)."""

    def __init__(self, path: Path):
        self.path = path
        self._w = pq.ParquetWriter(path, _REGION, compression="zstd")
        self._pending: list[pa.RecordBatch] = []
        self._n = self.groups = self.rows = 0

    def _flush(self) -> None:
        t = pa.Table.from_batches(self._pending, schema=_REGION).combine_chunks()
        self._w.write_table(t, row_group_size=META_ROW_GROUP_ROWS)
        self._pending, self._n = [], 0
        self.groups += 1

    def add(self, batch: pa.RecordBatch) -> None:
        off = 0
        while off < batch.num_rows:
            take = min(META_ROW_GROUP_ROWS - self._n, batch.num_rows - off)
            self._pending.append(batch.slice(off, take))
            self._n += take
            self.rows += take
            off += take
            if self._n == META_ROW_GROUP_ROWS:
                self._flush()

    def close(self) -> None:
        if self._n or not self.groups:  # no rows at all: the empty table, as pq.write_table writes it
            self._flush()
        self._w.close()


def _region_row(row: dict, seq: str) -> tuple:
    """A region as a row of `_REGION_SORT`."""
    return (row["region_uid"], seq, *(row[n] for n in _REGION.names[1:]))


def _write_regions(regions: _Sorter, out: Path, target: str, suffix: str, shard_bytes: int) -> list[dict]:
    """The sorted regions into the target's FASTA shards and its meta file; the shards' list. A region on two
    tape rows (an IGR of a contig on two stages) is the same row twice, as it was before W-16."""
    _log(f"{target}: sorting {regions.n:,} regions")
    try:
        return _write_region_rows(regions.rows(), out, target, suffix, shard_bytes)
    finally:
        regions.close()


def _write_region_rows(rows: Iterator[tuple], out: Path, target: str, suffix: str, shard_bytes: int) -> list[dict]:
    """Region rows of `_REGION_SORT` in pack order into the target's FASTA shards and its meta file; the shards'
    list. The one writer of both builds (card W-35): the one-process build gives it its sorter's rows, the build in
    parts the merge of its parts' runs."""
    w = _Shards(out / target, suffix, shard_bytes, target)
    meta = _Meta(out / f"{target}/{target}_meta.parquet")
    try:
        for chunk in _chunks(rows, BATCH_ROWS):
            for r in chunk:
                w.write(r[0].hex(), r[1])
            meta.add(_table([(r[0], *r[2:]) for r in chunk], _REGION).to_batches()[0])
        shards = w.done()
    finally:
        meta.close()
    _log(f"{target}: {meta.path.name} written: {meta.rows:,} rows in {meta.groups} row groups")
    return shards


# --- the targets -------------------------------------------------------------------------------------------------


def _build_unique(rf: ReleaseFiles, out: Path, gcv: str, scratch: Path, shard_bytes: int) -> list[dict]:
    """Every distinct protein in protein_uid order; a protein in several files takes the last file's sequence
    (file order, then row order), as one dictionary updated file by file gave it before W-16: the sort is
    stable and rows go in in that order, so the last row of each protein_uid is kept."""
    files = _protein_files(rf, gcv)
    _log(f"unique: start, {len(files)} protein_seq files, {_n_rows(files):,} rows")
    proteins = _Sorter(scratch / "unique", _PROTEIN_SORT, itemgetter(0), "unique")
    try:
        _unique_rows(rf, gcv, proteins)
        _log(f"unique: sorting {proteins.n:,} rows")
        return _write_unique(proteins.rows(), out, shard_bytes)
    finally:
        proteins.close()


def _unique_rows(rf: ReleaseFiles, gcv: str, proteins: _Sorter, rng: _Range | None = None) -> None:
    """Every `protein_seq` row of the release (in `rng`, card W-46) into the sorter, in file order, then row order."""
    if rng is not None and rng.empty:
        return
    for f in _protein_files(rf, gcv):
        for b in _batches(f, ["protein_uid", "seq"], BATCH_ROWS, rng):
            uids, seqs = b.column("protein_uid").to_pylist(), b.column("seq").to_pylist()
            if rng is None:
                for row in zip(uids, seqs):
                    proteins.add(row)
            else:
                for u, s in zip(uids, seqs):
                    if rng.has(u):
                        proteins.add((u, s))


def _write_unique(rows: Iterator[tuple], out: Path, shard_bytes: int) -> list[dict]:
    """Protein rows in protein_uid order, equal uids in reading order, into the `unique` shards, the last row of each
    uid kept; the shards' list. The one writer of both builds (card W-35)."""
    w = _Shards(out / "unique", ".faa.zst", shard_bytes, "unique")
    last = None
    for row in rows:
        if last is not None and row[0] != last[0]:
            w.write(last[0].hex(), last[1].replace("*", ""))
        last = row
    if last is not None:
        w.write(last[0].hex(), last[1].replace("*", ""))
    shards = w.done()
    _log(f"unique: done, {sum(s['n_seq'] for s in shards):,} proteins in {len(shards)} shards")
    return shards


def _slice(contig: bytes, start: int, end: int, circular: bool) -> bytes:
    """`SeqStore.get(cu, start, end, 1, circular)` of a contig whose whole forward sequence is `contig`."""
    n = len(contig)
    if circular and end > n:
        if not 0 <= start < n < end <= start + n:
            raise ValueError(f"wrapping slice {start}:{end} invalid for length {n}")
        return contig[start:] + contig[:end - n]
    if not 0 <= start <= end <= n:
        raise ValueError(f"slice {start}:{end} outside 0:{n}")
    return contig[start:end]


def _n_rows(files: list[Path]) -> int:
    return sum(pq.ParquetFile(f).metadata.num_rows for f in files)


class _Progress:
    """A progress line each time another twentieth of `total` contigs is done."""

    def __init__(self, what: str, total: int, sorter: _Sorter):
        self.what, self.total, self.sorter, self.done, self._next = what, total, sorter, 0, 1

    def tick(self) -> None:
        self.done += 1
        if self.total and self.done * 20 >= self._next * self.total:
            self._next = self.done * 20 // self.total + 1
            _log(f"{self.what}: {self.done:,} of {self.total:,} contigs, {self.sorter.n:,} regions so far")


def _build_igr(rf: ReleaseFiles, out: Path, iv: str, tv: str, store: _ContigSeqStream | SeqStore | None, scratch: Path,
               shard_bytes: int) -> list[dict]:
    files = _igr_files(rf, iv)
    tape_files = _tape_files(rf, tv) if store is not None else []
    _log(f"igr: start, {len(files)} IGR files ({_n_rows(files):,} rows), {len(tape_files)} tape files")
    regions = _Sorter(scratch / "igr", _REGION_SORT, itemgetter(0, 1), "igr")
    try:
        _igr_regions(rf, iv, tv, store, regions)
        shards = _write_regions(regions, out, "igr", ".fna.zst", shard_bytes)
    finally:
        regions.close()
    _log(f"igr: done, {sum(s['n_seq'] for s in shards):,} IGRs in {len(shards)} shards")
    return shards


def _igr_regions(rf: ReleaseFiles, iv: str, tv: str, store: _ContigSeqStream | SeqStore | None, regions: _Sorter,
                 rng: _Range | None = None) -> None:
    """The IGRs of at least `IGR_MIN_NT` of the release (of the contigs in `rng`, card W-35) into the sorter, contig by
    contig in contig_uid order."""
    files = _igr_files(rf, iv)
    tape_files = _tape_files(rf, tv) if store is not None else []
    tapes = _Keyed(_contig_tapes(tape_files, True, rng))
    cols = ["contig_uid", "start", "end", "left_feature_uid", "right_feature_uid"]

    def wanted():
        for cu, rows in _grouped(_merged(files, cols, rng=rng)):
            rows = [r for r in rows if r[2] - r[1] >= IGR_MIN_NT]
            if not rows:
                continue
            tape = tapes.take(cu)
            if tape is None:
                raise ValueError(f"IGR on contig {cu.hex()}, which has no tape of tape version {tv} in the release")
            yield cu, (rows, tape)

    for cu, contig, (rows, (L, circ, strands)) in _iter_contig_seqs(store, wanted()):
        for _, s, e, lf, rt in rows:
            seq = _slice(contig, s, e, circ)
            # flanks of an IGR never nest, so only their strands matter
            orient = junction((0, 1, strands[lf]), (2, 3, strands[rt])) if lf and rt else None
            row = _region("igr", cu, s, e, 1, e - s, left_feature_uid=lf, right_feature_uid=rt,
                          orientation=orient, gc=_gc(seq), dist_to_contig_end_bp=None if circ else min(s, L - e),
                          partial=not circ and (s == 0 or e == L))
            regions.add(_region_row(row, seq.decode("ascii")))


def _contig_genes(occ: list[Path], scratch: Path, rng: _Range | None = None) -> _Sorter:
    """The genes (contig_uid, start, end, strand) of `protein_occurrence`, which is sorted by protein, in a sorter
    that gives them back in (contig_uid, start, end, strand) order. With `rng`, the genes of the contigs in range
    (card W-35): each batch's contig column is read first and only those rows taken."""
    genes = _Sorter(scratch / "genes", _GENE_SORT, None, "dark_orf genes")
    for f in occ:
        for b in _batches(f, list(_GENE_SORT.names), BATCH_ROWS):
            if rng is not None:
                keep = [i for i, c in enumerate(b.column("contig_uid").to_pylist()) if rng.has(c)]
                if not keep:
                    continue
                if len(keep) < b.num_rows:
                    b = b.take(pa.array(keep, pa.int64()))
            for row in zip(*(b.column(n).to_pylist() for n in _GENE_SORT.names)):
                genes.add(row)
    return genes


def _build_dark_orf(rf: ReleaseFiles, out: Path, gcv: str, tv: str, store: _ContigSeqStream | SeqStore | None,
                    scratch: Path, shard_bytes: int) -> list[dict]:
    tape_files = _tape_files(rf, tv) if store is not None else []
    occ = _occurrence_files(rf, gcv)
    n_contigs = _n_rows(tape_files)
    _log(f"dark_orf: start, {len(tape_files)} tape files ({n_contigs:,} contigs), {len(occ)} protein_occurrence files")
    regions = _Sorter(scratch / "dark_orf", _REGION_SORT, itemgetter(0, 1), "dark_orf")
    try:
        _dark_orf_regions(rf, gcv, tv, store, scratch, regions, n_contigs)
        shards = _write_regions(regions, out, "dark_orf", ".faa.zst", shard_bytes)
    finally:
        regions.close()
    _log(f"dark_orf: done, {sum(s['n_seq'] for s in shards):,} dark ORFs in {len(shards)} shards")
    return shards


def _dark_orf_regions(rf: ReleaseFiles, gcv: str, tv: str, store: _ContigSeqStream | SeqStore | None, scratch: Path,
                      regions: _Sorter, n_contigs: int, rng: _Range | None = None) -> None:
    """The dark ORFs of the release's contigs (those in `rng`, card W-35) into the sorter, contig by contig in
    contig_uid order; the genes are sorted by contig under `scratch` first."""
    tape_files = _tape_files(rf, tv) if store is not None else []
    occ = _occurrence_files(rf, gcv)
    gene_rows = _contig_genes(occ, scratch, rng) if tape_files else _Sorter(scratch / "genes", _GENE_SORT, None,
                                                                            "genes")
    try:
        _log(f"dark_orf: {gene_rows.n:,} genes read; finding dark ORFs contig by contig")
        genes = _Keyed(((cu, [r[1:] for r in rows]) for cu, rows in _grouped(gene_rows.rows())), [])
        codes = _Keyed(_contig_codes(rf.table("feature_protein", gene_call_version=gcv), rng), 11)
        progress = _Progress("dark_orf", n_contigs, regions)
        tapes_it = ((cu, circ) for cu, (_, circ, _) in _contig_tapes(tape_files, False, rng))
        for cu, contig, circ in _iter_contig_seqs(store, tapes_it):
            code = codes.take(cu)
            for o, frac, at_end in orfs.dark_orfs(contig, circ, genes.take(cu), code):
                row = _region("dark_orf", cu, o.start, o.end, o.strand, len(o.aa), partial=o.partial,
                              at_contig_end=at_end, gene_overlap_frac=frac, genetic_code=code)
                regions.add(_region_row(row, o.aa))
            progress.tick()
    finally:
        gene_rows.close()


def _build_models(out: Path, models: dict[str, Path]) -> list[dict]:
    shards = []
    (out / "models").mkdir(parents=True, exist_ok=True)
    _log(f"models: start, {len(models)} libraries")
    for lib in sorted(models):
        path = out / f"models/{lib}.hmm"
        n, m = 0, 0
        with open(path, "wb") as fh:
            for hmm in domains.iter_hmms(models[lib]):
                hmm.write(fh)
                n += 1
                m += hmm.M
        shards.append({"path": path, "n_seq": n, "n_residues": m})
        _log(f"models: {path.name} written: {n:,} models")
    return shards


def _fingerprint(manifest: dict) -> dict:
    """What a pack was built from: the build's rules, versions and tools, and each target's sources (input
    files by path and sha256, library files by sha256). The pack's bytes are a function of these (D-01)."""
    return {**{k: manifest.get(k) for k in FINGERPRINT_KEYS},
            "sources": {t: info.get("sources") for t, info in sorted(manifest.get("targets", {}).items())}}


@contextlib.contextmanager
def _stop_on_signals():
    """While building: SIGTERM and SIGHUP raise `Stopped` (SIGINT raises KeyboardInterrupt, as by default), so the
    build's cleanup runs; a second signal during the cleanup is ignored. Main thread only (elsewhere, nothing)."""
    if threading.current_thread() is not threading.main_thread():
        yield
        return

    def stop(signum, frame):
        for s in _STOP_CODES:
            signal.signal(s, signal.SIG_IGN)
        raise Stopped(_STOP_CODES[signum])

    previous = {s: signal.signal(s, stop) for s in _STOP_CODES}
    try:
        yield
    finally:
        for s, h in previous.items():
            signal.signal(s, h)


def build(root: Path, release: str, gene_call_version: str = GENE_CALL_VERSION,
          models: dict[str, Path] | None = None, shard_text_bytes: int = SHARD_TEXT_BYTES,
          producers: list[str] | None = None, release_manifest: dict | None = None, *, packs: Path,
          scratch: Path | None = None) -> dict:
    """Build the release's pack from the data root into the pack directory `packs` (card W-03), at
    `<packs>/release=<R>/<pack_id>/`; returns the manifest (with `pack_id`).

    `packs` may not lie under the root (ValueError, before anything is read). When a pack of the release
    built from the same inputs is there and verifies, nothing is built or written and its manifest is
    returned; that verify sorts under `scratch` (default: the system temporary directory), never in the pack
    directory (card W-22). Otherwise the pack is written under a temporary name in `release=<R>/` and renamed
    to its pack_id; if a pack of that id is there already (and does not verify), FileExistsError: a pack is never
    overwritten. A build stopped by SIGTERM or SIGHUP removes its temporary and scratch directories and raises
    `Stopped` (a SystemExit with code 128 + signum; card W-16); so does SIGINT, with KeyboardInterrupt.

    `producers` (default: the gene-call producer alone) name the feature set: the IGRs are those of
    its igr version and the region flanks are features of its tape version, which the manifest
    records as `tape_version` (card B-16). Every input file is the release's (card B-28): from
    `release_manifest` (default: `manifests/release=<R>.json` when it exists), else from the stages of
    the release's `release_def` (FileNotFoundError when it has neither)."""
    root = Path(root).resolve()
    packs = outside_root(root, packs, "the pack directory")
    with _stop_on_signals():
        return _build(root, release, gene_call_version, models, shard_text_bytes, producers, release_manifest, packs,
                      scratch)


def _build(root: Path, release: str, gcv: str, models: dict[str, Path] | None, shard_text_bytes: int,
           producers: list[str] | None, release_manifest: dict | None, packs: Path, verify_scratch: Path | None
           ) -> dict:
    rf = ReleaseFiles.of(root, release, release_manifest)
    threads = _preamble_threads()
    _log(f"release {release}: checking genetic codes")
    _check_codes(rf, gcv, threads)
    producers = sorted(producers) if producers is not None else [gcv]
    tv, iv = tape_version(producers), igr_version(producers)
    head, sources = _head_and_sources(root, rf, release, gcv, iv, tv, models, shard_text_bytes, threads)
    want = _fingerprint({**head, "targets": {t: {"sources": s} for t, s in sources.items()}})
    have = _existing(root, release, packs, want, release_manifest, verify_scratch)
    if have is not None:
        return have  # built from the same inputs: a no-op
    base = release_dir(packs, release)
    base.mkdir(parents=True, exist_ok=True)
    tag = f"{os.getpid()}-{os.urandom(4).hex()}"
    out, scratch = base / f".building-{tag}", base / f".scratch-{tag}"
    out.mkdir()
    try:
        scratch.mkdir()
        _log(f"release {release}: building in {out} (scratch {scratch})")
        manifest, data = _build_into(out, root, rf, head, sources, gcv, iv, tv, models or {}, shard_text_bytes,
                                     scratch)
        final, placed = _place(root, rf, release, out, manifest, data, scratch, packs, release_manifest,
                               verify_scratch)
    except BaseException as e:
        shutil.rmtree(out, ignore_errors=True)
        shutil.rmtree(scratch, ignore_errors=True)
        if isinstance(e, (Stopped, KeyboardInterrupt)):
            why = "SIGINT" if isinstance(e, KeyboardInterrupt) else f"a signal (exit {e.code})"
            _log(f"release {release}: stopped by {why}; removed {out} and {scratch}; nothing is kept, the next "
                 "call starts again")
        raise
    shutil.rmtree(scratch, ignore_errors=True)
    if placed:
        _log(f"release {release}: pack {final.name} written: {len(manifest['shards']) + len(manifest['meta']) + 2} "
             f"files, {sum(s['bytes'] for s in manifest['shards'] + manifest['meta']):,} bytes in shards and meta")
    return {**manifest, "pack_id": final.name}


def _head_and_sources(root: Path, rf: ReleaseFiles, release: str, gcv: str, iv: str, tv: str,
                      models: dict[str, Path] | None, shard_text_bytes: int, threads: int = 1) -> tuple[dict, dict]:
    """The manifest's head (rules, versions, tools) and each target's `sources` (every input file by path and
    sha256, the libraries by sha256): what the pack is built from (`_fingerprint`). Card W-51: every file is hashed
    once, in a pool of `threads`; the sources are the same bytes as hashed one after another."""
    groups = {"seq_shards": rf.artifact("seq_shards"), "protein_seq": _protein_files(rf, gcv),
              "igr": _igr_files(rf, iv), "protein_occurrence": _occurrence_files(rf, gcv),
              "contig_tapes": _tape_files(rf, tv)}
    libs = sorted((models or {}).items())
    _log(f"release {release}: hashing the input files ({threads} threads)")
    dg = _digests([p for ps in groups.values() for p in ps] + [Path(p) for _, p in libs], threads)
    src = {k: _source_hash(root, ps, dg) for k, ps in groups.items()}
    sources = {
        "unique": {"protein_seq": src["protein_seq"]},
        "igr": {"igr": src["igr"], "seq_shards": src["seq_shards"]},
        "dark_orf": {"protein_occurrence": src["protein_occurrence"], "contig_tapes": src["contig_tapes"],
                     "seq_shards": src["seq_shards"]},
        "models": {lib: {"files": 1, "sha256": dg[Path(p)]} for lib, p in libs},
    }
    head = {
        "pack_format": PACK_FORMAT,
        "release_id": release,
        "gene_call_version": gcv,
        "igr_version": iv,
        "tape_version": tv,  # the tape version the region flanks refer to, and the one a run reads
        "z": Z,
        "rules": {"igr_min_nt": IGR_MIN_NT, "dark_orf_min_aa": orfs.MIN_AA, "dark_orf_end_bp": orfs.END_BP,
                  "dark_orf_max_gene_overlap": orfs.MAX_GENE_OVERLAP, "shard_text_bytes": shard_text_bytes},
        "builder": provenance.tool_versions("bio-box", "pyhmmer", "pyarrow"),
        "missing_targets": MISSING_AT_S0,
    }
    return head, sources


def _existing(root: Path, release: str, packs: Path, want: dict, release_manifest: dict | None,
              verify_scratch: Path | None) -> dict | None:
    """The manifest (with `pack_id`) of a pack of the release in `packs` built from the same inputs (`want`, a
    `_fingerprint`) that verifies in full, its record added when it has none; None when there is no such pack."""
    base = release_dir(packs, release)
    for d in sorted(p for p in base.iterdir() if not p.name.startswith(".")) if base.is_dir() else []:
        if (d / MANIFEST).is_file():
            have, pid = read_manifest(d)
            if _fingerprint(have) == want and not verify_dir(root, release, d, release_manifest=release_manifest,
                                                             scratch=verify_scratch):
                _log(f"release {release}: pack {pid.hex()} is there, built from the same inputs: nothing to do")
                _add_record(d, release)  # a pack built before W-19 has none; it has just verified in full
                return {**have, "pack_id": pid.hex()}
    return None


def _place(root: Path, rf: ReleaseFiles, release: str, out: Path, manifest: dict, data: bytes, scratch: Path,
           packs: Path, release_manifest: dict | None, verify_scratch: Path | None) -> tuple[Path, bool]:
    """Verify the pack just written in `out` (card W-19), write its record and rename it to `<packs>/release=<R>/<pack
    id>`; (that directory, whether this build put it there). A pack of that id already there that verifies is kept and
    `out` removed; one that does not verify is never overwritten (FileExistsError)."""
    pid = pack_id_of(data)
    # card W-19: verify once, here, and record it beside the manifest; a search then checks the record and the
    # sizes only. The shard-size rule is not a property of the files and is left to `pack verify`.
    _log(f"release {release}: verifying the pack (C-12)")
    problems = _problems(rf, release, out, manifest, 0, scratch)
    if problems:
        raise ValueError(f"the pack built in {out} does not verify (C-12): {problems[:3]}")
    _write_record(out, pid, release, data)
    _log(f"release {release}: the pack verifies; record {VERIFIED} written")
    final = pack_dir(packs, release, pid)
    if final.exists():
        if not verify_dir(root, release, final, release_manifest=release_manifest, scratch=verify_scratch):
            shutil.rmtree(out)
            _log(f"release {release}: pack {final.name} is there already and verifies; this build removed")
            _add_record(final, release)
            return final, False
        raise FileExistsError(f"{final}: a pack with this pack_id exists and does not verify; a pack is never "
                              "overwritten: remove it, then build again")
    os.rename(out, final)
    return final, True


def _build_into(out: Path, root: Path, rf: ReleaseFiles, head: dict, sources: dict, gcv: str, iv: str, tv: str,
                models: dict[str, Path], shard_text_bytes: int, scratch: Path) -> tuple[dict, bytes]:
    """Write the pack's files and its manifest into the empty directory `out`, with scratch files in the empty
    directory `scratch`; (manifest, manifest bytes)."""
    # a protein-only root (a synthetic world) has no sequence store: its nucleotide targets are empty
    has_seqs = bool(rf.table("seq_locator"))
    unique_shards = _build_unique(rf, out, gcv, scratch, shard_text_bytes)
    with (_ContigSeqStream(root, rf, scratch / "igr_seq") if has_seqs else contextlib.nullcontext(None)) as igr_seqs:
        igr_shards = _build_igr(rf, out, iv, tv, igr_seqs, scratch, shard_text_bytes)
    with (_ContigSeqStream(root, rf, scratch / "dark_orf_seq") if has_seqs else contextlib.nullcontext(None)) as orf_seqs:
        orf_shards = _build_dark_orf(rf, out, gcv, tv, orf_seqs, scratch, shard_text_bytes)
    built = {
        "unique": unique_shards,
        "igr": igr_shards,
        "dark_orf": orf_shards,
        "models": _build_models(out, models),
    }
    return _write_manifest(out, head, sources, built)


def _write_manifest(out: Path, head: dict, sources: dict, built: dict[str, list[dict]]) -> tuple[dict, bytes]:
    """The manifest of the pack whose files `built` lists (per target, in the order unique, igr, dark_orf, models),
    written into `out`; (manifest, its bytes). Both builds end here (card W-35)."""
    manifest = {
        **head,
        "targets": {t: {"kind": TARGET_KIND.get(t, t), "n_seq": sum(s["n_seq"] for s in sh),
                        "n_residues": sum(s["n_residues"] for s in sh), "sources": sources[t]}
                    for t, sh in built.items()},
        "shards": [{"target": t, "path": _rel(out, s["path"]), "sha256": ids.sha256_file(s["path"]).hex(),
                    "bytes": s["path"].stat().st_size, "n_seq": s["n_seq"], "n_residues": s["n_residues"]}
                   for t, sh in built.items() for s in sh],
        "meta": [{"target": t, "path": f"{t}/{t}_meta.parquet",
                  "sha256": ids.sha256_file(out / f"{t}/{t}_meta.parquet").hex(),
                  "bytes": (out / f"{t}/{t}_meta.parquet").stat().st_size} for t in ("igr", "dark_orf")],
    }
    data = json.dumps(manifest, sort_keys=True, indent=1).encode()
    (out / MANIFEST).write_bytes(data)
    return manifest, data


def pack_id_of(manifest_bytes: bytes) -> bytes:
    return blake3(manifest_bytes).digest(length=16)


def read_manifest(pdir: Path) -> tuple[dict, bytes]:
    """(manifest, pack_id) of the pack in the directory `pdir` (`find`, `pack_dir`)."""
    data = (Path(pdir) / MANIFEST).read_bytes()
    return json.loads(data), pack_id_of(data)


# --- the build's verification record and the search's check (card W-19) -------------------------------------------


def _record_bytes(pid: bytes, release: str, manifest_bytes: bytes) -> bytes:
    """The record a build writes once the pack verifies (`VERIFIED`): which pack, by its id and the full BLAKE3 of
    its manifest's bytes. No timestamp or host: the same inputs give the same bytes (D-01)."""
    return json.dumps({"pack_id": pid.hex(), "release_id": release,
                       "manifest_blake3": blake3(manifest_bytes).hexdigest(),
                       "check": "pack verify (C-12) at build: every listed file's size and sha256, each shard's "
                                "record count, each target's count against its sources", "problems": []},
                      sort_keys=True, indent=1).encode()


def read_record(pdir: Path) -> dict | None:
    """The build's verification record of the pack in `pdir`, None when there is none (a pack built before W-19)
    or it is not JSON."""
    try:
        return json.loads((Path(pdir) / VERIFIED).read_bytes())
    except FileNotFoundError:
        return None
    except ValueError:
        return {}


def _record_matches(rec: dict, pid: bytes, release: str, manifest_bytes: bytes) -> bool:
    return (rec.get("pack_id") == pid.hex() and rec.get("release_id") == release and rec.get("problems") == []
            and rec.get("manifest_blake3") == blake3(manifest_bytes).hexdigest())


def _write_record(d: Path, pid: bytes, release: str, manifest_bytes: bytes) -> None:
    """Write the record into the pack directory `d`, under a temporary name renamed into place."""
    tmp = d / f".{VERIFIED}.tmp-{os.getpid()}"
    tmp.write_bytes(_record_bytes(pid, release, manifest_bytes))
    os.replace(tmp, d / VERIFIED)


def _add_record(d: Path, release: str) -> None:
    """Add the record to a pack that has just verified in full and has none (built before W-19): the pack's own
    files are not touched. A pack directory this user cannot write keeps no record; the build says so."""
    if (d / VERIFIED).exists():
        return
    data = (d / MANIFEST).read_bytes()
    try:
        _write_record(d, pack_id_of(data), release, data)
    except OSError as e:
        _log(f"release {release}: pack {d.name} verified, but its record could not be written ({e}); every search "
             "of it verifies it in full")
        return
    _log(f"release {release}: pack {d.name} verified; its record {VERIFIED} added (the pack's files are unchanged)")


def search_check(pdir: Path, release: str) -> tuple[list[str], bool]:
    """What a search checks of its pack (card W-19), and whether the build recorded that the pack verified:
    (problems, recorded). The checks: the manifest's hash is the directory's name (the pack id), the pack is of
    `release`, every file the manifest lists is there with the size the manifest gives, and a record, when there
    is one, names this manifest (its pack id and full BLAKE3). It reads the manifest and the record and stats the
    files; it reads no shard and writes nothing. `recorded` is False for a pack built before W-19 (no record): the
    caller verifies it in full (`verify_dir`). `pack verify` stays the full check."""
    pdir = Path(pdir)
    data = (pdir / MANIFEST).read_bytes()
    manifest, pid = json.loads(data), pack_id_of(data)
    problems = []
    if pdir.name != pid.hex():
        problems.append(f"{pdir}: the directory is not named by the manifest hash {pid.hex()}")
    if manifest.get("release_id") != release:
        problems.append(f"{pdir}: a pack of release {manifest.get('release_id')}, not {release}")
    for entry in manifest["shards"] + manifest["meta"]:
        try:
            size = (pdir / entry["path"]).stat().st_size
        except FileNotFoundError:
            problems.append(f"{entry['path']}: listed but missing")
            continue
        if size != entry["bytes"]:
            problems.append(f"{entry['path']}: {size} bytes, manifest says {entry['bytes']}")
    rec = read_record(pdir)
    recorded = rec is not None and _record_matches(rec, pid, release, data)
    if rec is not None and not recorded:
        problems.append(f"{VERIFIED}: does not name this manifest (pack id {pid.hex()})")
    return problems, recorded


def _count_records(path: Path) -> int:
    """The FASTA records of a zstd shard, counted while decompressing (a header is a line that starts with `>`)."""
    n, at_line_start = 0, True
    with pa.CompressedInputStream(pa.OSFile(str(path)), "zstd") as fh:
        while chunk := fh.read(1 << 24):
            n += chunk.count(b"\n>") + (1 if at_line_start and chunk[:1] == b">" else 0)
            at_line_start = chunk.endswith(b"\n")
    return n


class _Unsorted(Exception):
    """Raised when a `protein_seq` file is not sorted by `protein_uid`, triggering `_Sorter` fallback."""


def _file_uid_chunks(path: Path) -> Iterator[np.ndarray]:
    """Strictly increasing `(M, 2)` native `uint64` chunks of big-endian 16-byte `protein_uid`s from one Parquet file
    (card W-46); raises `_Unsorted` if any row is out of order or malformed."""
    pf = pq.ParquetFile(path)
    chunk_rows = max(BATCH_ROWS, 16_384)
    prev: tuple[int, int] | None = None
    for i in range(pf.metadata.num_row_groups):
        for batch in pf.read_row_group(i, columns=["protein_uid"], use_threads=False).to_batches(
            max_chunksize=chunk_rows
        ):
            col = batch.column(0)
            n = len(col)
            if n == 0:
                continue
            if col.null_count != 0:
                raise _Unsorted()
            if col.type == UID:
                mv = memoryview(col.buffers()[1])[16 * col.offset : 16 * (col.offset + n)]
                arr = np.frombuffer(mv, dtype=">u8").reshape(n, 2)
            else:
                vals = col.to_pylist()
                if any(not isinstance(v, bytes) or len(v) != 16 for v in vals):
                    raise _Unsorted()
                arr = np.frombuffer(b"".join(vals), dtype=">u8").reshape(n, 2)
            first_hi, first_lo = int(arr[0, 0]), int(arr[0, 1])
            if prev is not None and (first_hi < prev[0] or (first_hi == prev[0] and first_lo < prev[1])):
                raise _Unsorted()
            if n > 1:
                bad = (arr[1:, 0] < arr[:-1, 0]) | ((arr[1:, 0] == arr[:-1, 0]) & (arr[1:, 1] < arr[:-1, 1]))
                if bool(np.any(bad)):
                    raise _Unsorted()
            keep = np.empty(n, dtype=bool)
            keep[0] = prev is None or first_hi != prev[0] or first_lo != prev[1]
            if n > 1:
                keep[1:] = (arr[1:, 0] != arr[:-1, 0]) | (arr[1:, 1] != arr[:-1, 1])
            prev = (int(arr[-1, 0]), int(arr[-1, 1]))
            uniq = np.ascontiguousarray(arr[keep], dtype=np.uint64)
            del batch, col, arr
            if len(uniq):
                yield uniq


def _count_unique_sorted(files: list[Path]) -> int:
    """Count distinct 16-byte `protein_uid`s across sorted `protein_seq` files in bounded memory and zero scratch
    (card W-46); raises `_Unsorted` if any file is not non-decreasing."""
    streams: list[list] = []
    for f in files:
        it = _file_uid_chunks(f)
        first = next(it, None)
        if first is not None:
            streams.append([first, it])
    total = 0
    while len(streams) > 1:
        h_hi, h_lo = min((int(s[0][-1, 0]), int(s[0][-1, 1])) for s in streams)
        parts: list[np.ndarray] = []
        next_streams: list[list] = []
        u_hi, u_lo = np.uint64(h_hi), np.uint64(h_lo)
        for buf, it in streams:
            lo_i = int(np.searchsorted(buf[:, 0], u_hi, side="left"))
            hi_i = int(np.searchsorted(buf[:, 0], u_hi, side="right"))
            cut = lo_i + int(np.searchsorted(buf[lo_i:hi_i, 1], u_lo, side="right"))
            if cut > 0:
                parts.append(buf[:cut])
            if cut < len(buf):
                next_streams.append([buf[cut:], it])
            else:
                nxt = next(it, None)
                if nxt is not None:
                    next_streams.append([nxt, it])
        streams = next_streams
        if len(parts) == 1:
            total += len(parts[0])
        elif parts:
            comb = np.concatenate(parts, axis=0)
            s_arr = comb[np.lexsort((comb[:, 1], comb[:, 0]))]
            total += 1 + int(np.count_nonzero((s_arr[1:, 0] != s_arr[:-1, 0]) | (s_arr[1:, 1] != s_arr[:-1, 1])))
    if len(streams) == 1:
        buf, it = streams[0]
        total += len(buf)
        for chunk in it:
            total += len(chunk)
    return total


def _count_source(rf: ReleaseFiles, manifest: dict, target: str, out: Path, scratch: Path | None = None) -> int | None:
    gcv = manifest["gene_call_version"]
    if target == "unique":
        # card W-46: stream sorted 16-byte `protein_uid`s in bounded memory with zero scratch writes; instantiate the
        # fallback `_Sorter` under `scratch` (never beside the pack, card W-22) and spill to it only if an input file
        # is unsorted
        base = Path(scratch) if scratch is not None else Path(tempfile.gettempdir())
        uids = _Sorter(base / f".verify-{os.getpid()}-{os.urandom(4).hex()}",
                       pa.schema([pa.field("protein_uid", UID)]), None, None)
        files = _protein_files(rf, gcv)
        try:
            try:
                return _count_unique_sorted(files)
            except _Unsorted:
                for f in files:
                    for b in _batches(f, ["protein_uid"], BATCH_ROWS):
                        for u in b.column("protein_uid").to_pylist():
                            uids.add((u,))
                return sum(1 for _ in itertools.groupby(uids.rows()))
        finally:
            uids.close()
    if target == "igr":
        n, low = 0, manifest["rules"]["igr_min_nt"]
        for f in _igr_files(rf, manifest.get("igr_version") or igr_version([gcv])):
            pf = pq.ParquetFile(f)
            for i in range(pf.metadata.num_row_groups):
                t = pf.read_row_group(i, columns=["start", "end"])
                n += pc.sum(pc.greater_equal(pc.subtract(t.column("end"), t.column("start")), low)).as_py() or 0
        return n
    if target == "dark_orf":
        return pq.read_metadata(out / "dark_orf/dark_orf_meta.parquet").num_rows
    return None


def verify(root: Path, release: str, pack_id: bytes | None = None,
           min_shard_bytes: int = layout.TARGET_FILE_BYTES, release_manifest: dict | None = None, *,
           packs: Path, scratch: Path | None = None) -> list[str]:
    """C-12: problems with the release's pack in the pack directory `packs` (the one of `pack_id`, when
    given; `find`); empty means it verifies. Sequence counts are checked against the release's files under
    `root` (`release_manifest`, as for `build`). Nothing is written into `packs` (card W-22): the count of
    distinct proteins sorts under `scratch` (`verify_dir`)."""
    try:
        out = find(packs, release, pack_id, root=root)
    except (FileNotFoundError, ValueError) as e:
        return [str(e)]
    return verify_dir(root, release, out, pack_id, min_shard_bytes, release_manifest, scratch=scratch)


def verify_dir(root: Path, release: str, out: Path, pack_id: bytes | None = None,
               min_shard_bytes: int = layout.TARGET_FILE_BYTES, release_manifest: dict | None = None, *,
               scratch: Path | None = None) -> list[str]:
    """`verify` of the pack in the directory `out`: also, the directory is named by the manifest's hash, and the
    build's verification record, when there is one, names this manifest. The distinct proteins are counted through
    a sorter under `scratch` (default: the system temporary directory; never beside the pack, card W-22)."""
    root, out = Path(root).resolve(), Path(out)
    if not (out / MANIFEST).exists():
        return [f"{out}: no {MANIFEST}"]
    try:
        rf = ReleaseFiles.of(root, release, release_manifest)
    except FileNotFoundError as e:
        return [f"release {release}: {e}"]
    data = (out / MANIFEST).read_bytes()
    manifest, pid = json.loads(data), pack_id_of(data)
    problems = []
    if pack_id is not None and pack_id != pid:
        problems.append(f"pack_id {pack_id.hex()} differs from the manifest hash {pid.hex()}")
    if out.name != pid.hex():
        problems.append(f"{out}: the directory is not named by the manifest hash {pid.hex()}")
    rec = read_record(out)
    if rec is not None and not _record_matches(rec, pid, release, data):
        problems.append(f"{VERIFIED}: does not name this manifest (pack id {pid.hex()})")
    return problems + _problems(rf, release, out, manifest, min_shard_bytes, scratch)


_SHARD_PART_RE = re.compile(r"^(.*(?:^|/))part-(\d+)(\.[^/]*)?$")


def _shard_sort_key(path: str) -> tuple[int, str, int, str]:
    """Numeric sort key for `.../part-<k>.<ext>` shard paths (card W-41); deterministic fallback for other paths."""
    m = _SHARD_PART_RE.match(path)
    if m:
        return (0, m.group(1), int(m.group(2)), m.group(3) or "")
    return (1, path, 0, "")


def _problems(rf: ReleaseFiles, release: str, out: Path, manifest: dict, min_shard_bytes: int,
              scratch: Path | None) -> list[str]:
    """The checks of `verify_dir` on the pack's contents, whatever its directory is called (the build runs them on
    its temporary directory before renaming it: card W-19)."""
    problems = []
    if manifest.get("release_id") != release:
        problems.append(f"{out}: a pack of release {manifest.get('release_id')}, not {release}")
    listed = {MANIFEST, VERIFIED}
    by_target: dict[str, list[dict]] = defaultdict(list)
    for entry in manifest["shards"] + manifest["meta"]:
        listed.add(entry["path"])
        p = out / entry["path"]
        if not p.exists():
            problems.append(f"{entry['path']}: listed but missing")
            continue
        if p.stat().st_size != entry["bytes"]:
            problems.append(f"{entry['path']}: {p.stat().st_size} bytes, manifest says {entry['bytes']}")
        if ids.sha256_file(p).hex() != entry["sha256"]:
            problems.append(f"{entry['path']}: sha256 differs from the manifest")
    for entry in manifest["shards"]:
        by_target[entry["target"]].append(entry)
    for p in sorted(x for x in out.rglob("*") if x.is_file()):
        if _rel(out, p) not in listed:
            problems.append(f"{_rel(out, p)}: on disk but not in the manifest")
    for target, shards in sorted(by_target.items()):
        info = manifest["targets"][target]
        if sum(s["n_seq"] for s in shards) != info["n_seq"]:
            problems.append(f"{target}: shard counts do not sum to the target's n_seq")
        # models are one file per library (small by nature, SEARCH_PLAN §3.2), not size-cut shards
        for s in (sorted(shards, key=lambda s: _shard_sort_key(s["path"]))[:-1] if target != "models" else []):
            if s["bytes"] < min_shard_bytes:
                problems.append(f"{s['path']}: {s['bytes']} bytes, under {min_shard_bytes} and not the last shard")
        if target == "models":
            for s in shards:
                p = out / s["path"]
                if p.exists() and sum(1 for _ in domains.iter_hmms(p)) != s["n_seq"]:
                    problems.append(f"{s['path']}: model count differs from the manifest")
            continue
        for s in shards:
            p = out / s["path"]
            if p.exists():
                n = _count_records(p)
                if n != s["n_seq"]:
                    problems.append(f"{s['path']}: {n} records, manifest says {s['n_seq']}")
        expect = _count_source(rf, manifest, target, out, scratch)
        if expect is not None and expect != info["n_seq"]:
            problems.append(f"{target}: {info['n_seq']} sequences, its source has {expect}")
    return problems


# --- the estimate (card W-35) --------------------------------------------------------------------------------------

# CPU-minutes per unit of each process's work (card W-35; module docstring), fitted to the run records of the pack of
# `rN.3` built in 4 parts (measured, wilkcomp02, 2026-11-14, unit `w35-rn3`, each part's `done.json`;
# planning/measurements/2026-11-14_pack_build_in_parts.md; 10,634,028 protein_seq rows, 12,276,916,069 genome bases,
# one library of 30,134 models) and rounded up, so that no part's estimate is below its record
# (`tests/r2/test_w35_pack_parts.py` holds the records and checks each estimate within [record, 1.2 x record]):
# - unique: 2.58 CPU-minutes for the 10,634,028 rows (0.238 per million, derived); 0.25.
# - igr: 1.97 to 2.13 for each quarter of the bases, about 3.07 Gbp (0.68 per Gbp at the slowest, derived); 0.70.
# - dark_orf: 15.69 to 16.65 for each quarter (5.41 per Gbp at the slowest, derived); 5.45.
# - the last process: 13.19, of which the models about 2.6 (160 s of wall time in its log), the rest split by its log
#   into the unique shards and half the verify (about 155 s: 0.24 per million rows, derived) and the region shards, the
#   manifest's hashes and half the verify (about 512 s: 0.70 per Gbp, derived); 0.25 and 0.70.
# - the driver: 0.95 (the unit's 89.68 CPU-minutes less the parts' 88.73, derived); 0.075 per Gbp.
# The rates of the one-process estimate are the same: 93.0 for rN.3 against its 79.5 measured in one process (+17%),
# 90.4 for rN.1 (no library) against 86.0 (+5%) (derived; measured in planning/measurements/2026-11-11_build_r50.md and
# 2026-11-11_pack_build_rN1.md). Before the measurement the rates were derived from the one-process log of rN.3
# (dark_orf 4.81 per Gbp: 11% under the slowest part's record; the last process 0.40 per million rows and 0.80 per
# Gbp: 27% over its record).
UNIQUE_CPU_MIN_PER_M_ROWS = 0.25
IGR_CPU_MIN_PER_GBP = 0.70
DARK_ORF_CPU_MIN_PER_GBP = 5.45
ASSEMBLE_CPU_MIN_PER_M_ROWS = 0.25
ASSEMBLE_CPU_MIN_PER_GBP = 0.70
MODELS_CPU_MIN_PER_LIBRARY = 2.6  # Pfam-A 38.2, 30,134 models (rN.3's one library)
# Another library version is estimated at this rate times its scan rate factor against Pfam 38.2 (`models_cpu_min`,
# card R-29: `stage.SCAN_RATE_FACTOR`, Pfam 39.0 1.574, measured by card R-28); a version without one at this rate.
DRIVER_CPU_MIN_PER_GBP = 0.075
PART_START_CPU_MIN = 0.05  # a process's start: imports, opening the release (estimate)
# the budget without a host profile: AGENTS §7.2's 300 CPU-minutes per process
DEFAULT_CPU_MIN_PER_PROCESS = 300


@dataclass(frozen=True)
class Counts:
    """What the estimate is made from: the release's `protein_seq` rows (a protein stored by two stages counts twice),
    its genome bases and contigs (the `contig_len` of its tapes, once per contig) and the domain libraries packed."""
    proteins: int
    bases: int
    contigs: int
    libraries: int = 0
    # the libraries packed by their `--model` names (`<name>-<version>`, card R-29), so each is estimated at its own
    # rate (`models_cpu_min`); empty: `libraries` libraries at MODELS_CPU_MIN_PER_LIBRARY, as before
    models: tuple[str, ...] = ()


def _margin() -> float:
    from biobox.stage import SHARD_MARGIN

    return SHARD_MARGIN


def _model_factor(library: str | None) -> float:
    from biobox.stage import scan_rate_factor

    name, _, version = (library or "").partition("-")
    return scan_rate_factor(name, version) if name and version else 1.0


def models_cpu_min(library: str | None = None) -> float:
    """CPU-minutes to write and verify one domain library of the pack: `MODELS_CPU_MIN_PER_LIBRARY` (Pfam 38.2's) times
    the scan rate factor of `library` (`<name>-<version>`, the `--model` name) against Pfam 38.2 (card R-29)."""
    f = _model_factor(library)
    return MODELS_CPU_MIN_PER_LIBRARY if f == 1.0 else MODELS_CPU_MIN_PER_LIBRARY * f


def _models_work(libraries: int, models=()) -> float:
    """The models' CPU-minutes of the last process: each of `models` at its rate, else `libraries` at 38.2's."""
    if not models:
        return MODELS_CPU_MIN_PER_LIBRARY * libraries
    return MODELS_CPU_MIN_PER_LIBRARY * sum(_model_factor(m) for m in models)


def _counts(rf: ReleaseFiles, gcv: str, tv: str, libraries: int, models=()) -> Counts:
    proteins = _n_rows(_protein_files(rf, gcv))
    bases = contigs = 0
    if rf.table("seq_locator"):  # a protein-only root has no nucleotide targets
        for _, (length, _, _) in _contig_tapes(_tape_files(rf, tv), False):
            bases += length
            contigs += 1
    return Counts(proteins, bases, contigs, libraries, tuple(sorted(models)))


def release_counts(root: Path, release: str, gene_call_version: str = GENE_CALL_VERSION,
                   producers: list[str] | None = None, release_manifest: dict | None = None,
                   libraries: int = 0, models=()) -> Counts:
    """The release's counts for the estimate (`Counts`), read from the files' metadata and the tapes' lengths, one batch
    of contigs at a time. `models`: the libraries' `--model` names, each then estimated at its own rate (card R-29)."""
    rf = ReleaseFiles.of(Path(root).resolve(), release, release_manifest)
    gcv = gene_call_version
    return _counts(rf, gcv, tape_version(sorted(producers) if producers else [gcv]), libraries, models)


def part_cpu_min(target: str, *, rows: int = 0, bases: int = 0, libraries: int = 0, models=()) -> float:
    """The estimate of one process of the build: a part of `target` (`unique` over `rows` protein_seq rows, `igr` or
    `dark_orf` over `bases` genome bases), the last process (`assemble`) or the driver (`driver`) of a release of
    `rows` rows, `bases` bases and `libraries` domain libraries (rates above; with `models`, their `--model` names,
    each library at its own rate, card R-29)."""
    m, g = rows / 1e6, bases / 1e9
    if target == "unique":
        return PART_START_CPU_MIN + UNIQUE_CPU_MIN_PER_M_ROWS * m
    if target == "igr":
        return PART_START_CPU_MIN + IGR_CPU_MIN_PER_GBP * g
    if target == "dark_orf":
        return PART_START_CPU_MIN + DARK_ORF_CPU_MIN_PER_GBP * g
    if target == "assemble":
        return (PART_START_CPU_MIN + ASSEMBLE_CPU_MIN_PER_M_ROWS * m + ASSEMBLE_CPU_MIN_PER_GBP * g
                + _models_work(libraries, models))
    if target == "driver":
        return PART_START_CPU_MIN + DRIVER_CPU_MIN_PER_GBP * g
    raise ValueError(f"no estimate for {target!r}")


def one_process_cpu_min(c: Counts) -> float:
    """The estimate of the build in one process: the work of every part, the last process and the driver."""
    return (part_cpu_min("unique", rows=c.proteins) + part_cpu_min("igr", bases=c.bases)
            + part_cpu_min("dark_orf", bases=c.bases)
            + part_cpu_min("assemble", rows=c.proteins, bases=c.bases, libraries=c.libraries, models=c.models)
            + part_cpu_min("driver", bases=c.bases) - 4 * PART_START_CPU_MIN)


def _rates() -> str:
    return (f"{UNIQUE_CPU_MIN_PER_M_ROWS} CPU-minutes per million protein_seq rows for unique, {IGR_CPU_MIN_PER_GBP} and "
            f"{DARK_ORF_CPU_MIN_PER_GBP} per Gbp for igr and dark_orf, {ASSEMBLE_CPU_MIN_PER_M_ROWS} per million rows, "
            f"{ASSEMBLE_CPU_MIN_PER_GBP} per Gbp and {MODELS_CPU_MIN_PER_LIBRARY} per library for the last process: "
            "the rates in biobox.search.pack, card W-35")


def estimate_line(release: str, c: Counts, budget: int) -> str:
    """The estimate as `pack build` prints it before any work."""
    return (f"release {release}: estimate {one_process_cpu_min(c):,.1f} CPU-minutes in one process for {c.bases:,} "
            f"genome bases in {c.contigs:,} contigs, {c.proteins:,} protein_seq rows and {c.libraries} domain "
            f"libraries ({_rates()}); the budget of a process is {_margin() * budget:g} CPU-minutes "
            f"({_margin():.0%} of cpu_min_per_process {budget}, AGENTS §7.2)")


def parts_needed(c: Counts, budget: int) -> int:
    """The fewest parts whose even share of the bases puts each region part within `SHARD_MARGIN` of `budget`."""
    room = _margin() * budget - PART_START_CPU_MIN
    rate = max(IGR_CPU_MIN_PER_GBP, DARK_ORF_CPU_MIN_PER_GBP) * c.bases / 1e9
    return max(1, math.ceil(rate / room)) if room > 0 else 1


def one_process_refusal(c: Counts, budget: int) -> str | None:
    """Why the build may not run in one process, or None: its estimate is over `SHARD_MARGIN` of `budget`, the
    profile's `cpu_min_per_process` (as `stage` refuses a step with no shards)."""
    est, lim = one_process_cpu_min(c), _margin() * budget
    if est <= lim:
        return None
    return (f"the pack of {c.bases:,} genome bases and {c.proteins:,} protein_seq rows is estimated at {est:,.1f} "
            f"CPU-minutes in one process ({_rates()}), over {_margin():.0%} of the profile's cpu_min_per_process of "
            f"{budget} (AGENTS §7.2): build it in parts, with --parts {parts_needed(c, budget)} or more and --jobs J "
            "(bio-box pack build --help)")


def parts_refusal(parts: list[dict], budget: int | float, n: int) -> str | None:
    """Why the build in `n` parts may not run, or None: a planned process estimated over `SHARD_MARGIN` of `budget`.
    Card W-46 splits over-budget `unique` and `assemble` into bounded-CPU sub-processes, so only an under-partitioned
    or single-contig region part (or a budget too small for any minimal process) can exceed `lim`."""
    lim = _margin() * budget
    over = [p for p in parts if p["estimate_cpu_min"] > lim]
    if not over:
        return None
    say = ", ".join(f"{p['name']} {p['estimate_cpu_min']:,.1f} CPU-minutes ({p['contigs']:,} contigs, {p['bases']:,} "
                    f"bases, {p.get('rows', 0):,} rows)" for p in over[:8])
    if len(over) > 8:
        say += f", ... ({len(over)} processes)"
    cut = [p for p in over if p["target"] in ("igr", "dark_orf")]
    if lim <= PART_START_CPU_MIN:
        fix = (f"cpu_min_per_process {budget} leaves {lim:g} CPU-minutes, not above the {PART_START_CPU_MIN:g} "
               "CPU-minute start of a process")
    elif len(cut) < len(over):
        need = max(p["estimate_cpu_min"] for p in over if p not in cut) / _margin()
        fix = f"raise cpu_min_per_process to at least {math.ceil(need)}"
    elif all(p["contigs"] == 1 for p in cut):
        fix = "each holds one contig, which no number of parts cuts"
    else:
        worst = max(p["estimate_cpu_min"] for p in cut)
        fix = f"give more parts (--parts {max(n + 1, math.ceil(n * worst / lim))} or more)"
    return (f"in {n} parts, over {_margin():.0%} of the profile's cpu_min_per_process of {budget} (AGENTS §7.2): "
            f"{say}; {fix}")


# --- the build in parts (cards W-35, W-46; module docstring) ---------------------------------------------------------

_MODULE = "biobox.search.pack"  # what `python -m` runs for parts and assembly sub-processes
PARTS_WORK = "scratch/pack"  # the default work base, under the profile's tmp
RUN, DONE, ASSEMBLED = "run.parquet", "done.json", "assembled.json"
REGION_TARGETS = ("igr", "dark_orf")
ALL_SEQ_TARGETS = ("unique", "igr", "dark_orf")
TARGET_SUFFIX = {"unique": ".faa.zst", "igr": ".fna.zst", "dark_orf": ".faa.zst"}


def _cut(rf: ReleaseFiles, tv: str, n: int) -> list[dict]:
    """The release's contigs (its tapes, in uid order) cut into `n` consecutive ranges: contig c starts range k at the
    first contig whose midpoint, in genome bases from the first contig, is at k/n of the release's bases or past it
    (`2 n before + n len >= 2 k total`, exact in integers). Each range as {lo, hi (uid hex, None unbounded), empty,
    contigs, bases}; a range no contig starts holds none. Two passes over the tapes' lengths, one batch at a time."""
    files = _tape_files(rf, tv) if rf.table("seq_locator") else []
    total = sum(length for _, (length, _, _) in _contig_tapes(files, False))
    parts = [{"lo": None, "hi": None, "empty": False, "contigs": 0, "bases": 0} for _ in range(n)]
    k, before = 0, 0
    for cu, (length, _, _) in _contig_tapes(files, False):
        while k + 1 < n and 2 * n * before + n * length >= 2 * (k + 1) * total:
            k += 1
            parts[k]["lo"] = parts[k - 1]["hi"] = cu.hex()
        parts[k]["contigs"] += 1
        parts[k]["bases"] += length
        before += length
    for p in parts[k + 1:]:
        p["empty"] = True
    return parts


def _assemble_target_work(c: Counts) -> dict[str, float]:
    """Variable CPU-minute work of `assemble` per sequence target under W-35's rates."""
    w_u = ASSEMBLE_CPU_MIN_PER_M_ROWS * (c.proteins / 1e6)
    w_reg = ASSEMBLE_CPU_MIN_PER_GBP * (c.bases / 1e9)
    f_igr = IGR_CPU_MIN_PER_GBP / (IGR_CPU_MIN_PER_GBP + DARK_ORF_CPU_MIN_PER_GBP)
    return {"unique": w_u, "igr": w_reg * f_igr, "dark_orf": w_reg * (1.0 - f_igr)}


def _plan_layout(c: Counts, cut: list[dict], budget: int | float, n: int) -> dict:
    """Plan Wave-1 parts and assembly sub-processes (card W-46): keeps the exact W-35 plan (`unique` as 1 part and
    single `assemble`) when both fit `SHARD_MARGIN * budget`, and splits over-budget `unique` and/or `assemble` into
    bounded-CPU sub-processes otherwise."""
    lim = _margin() * budget
    room = lim - PART_START_CPU_MIN

    u_est = part_cpu_min("unique", rows=c.proteins)
    if u_est <= lim:
        u_cnt = 1
    elif room > 0 and c.proteins > 0:
        u_cnt = max(2, math.ceil((UNIQUE_CPU_MIN_PER_M_ROWS * (c.proteins / 1e6)) / room))
        while u_cnt < c.proteins and part_cpu_min("unique", rows=math.ceil(c.proteins / u_cnt)) > lim:
            u_cnt += 1
    else:
        u_cnt = 2 if c.proteins >= 2 else 1

    if u_cnt == 1:
        unique_parts = [{"name": "unique", "target": "unique", "lo": None, "hi": None, "empty": False,
                         "contigs": c.contigs, "bases": c.bases, "rows": c.proteins, "estimate_cpu_min": u_est}]
    else:
        rows_u = math.ceil(c.proteins / u_cnt)
        est_u = part_cpu_min("unique", rows=rows_u)
        unique_parts = [
            {"name": f"unique-{u}-of-{u_cnt}", "target": "unique",
             "lo": None if u == 0 else ((u << 128) // u_cnt).to_bytes(16, "big").hex(),
             "hi": None if u + 1 == u_cnt else (((u + 1) << 128) // u_cnt).to_bytes(16, "big").hex(),
             "empty": c.proteins == 0, "contigs": c.contigs, "bases": c.bases, "rows": rows_u,
             "estimate_cpu_min": est_u}
            for u in range(u_cnt)
        ]

    region_parts = [
        {**p, "name": f"{t}-{k}-of-{n}", "target": t, "rows": 0,
         "estimate_cpu_min": part_cpu_min(t, bases=p["bases"])}
        for t in REGION_TARGETS for k, p in enumerate(cut)
    ]
    plan_parts = unique_parts + region_parts

    assemble_est = part_cpu_min("assemble", rows=c.proteins, bases=c.bases, libraries=c.libraries, models=c.models)
    if assemble_est <= lim:
        last = {"name": "assemble", "target": "assemble", "contigs": c.contigs, "bases": c.bases, "rows": c.proteins,
                "estimate_cpu_min": assemble_est}
        return {"parts": plan_parts, "buckets": 0, "assemble": last, "post": [last]}

    w_t = _assemble_target_work(c)
    if room > 0 and lim > 0:
        b_card = math.ceil(assemble_est / (0.25 * lim))
        b_fit = math.ceil(max(0.60 * w for w in w_t.values()) / room)
        buckets = max(2, n, b_card, b_fit)
    else:
        buckets = max(2, n)

    merge_steps = []
    for t in ALL_SEQ_TARGETS:
        m_est = PART_START_CPU_MIN + (0.60 * w_t[t]) / buckets
        rows_b = math.ceil(c.proteins / buckets) if t == "unique" else 0
        bases_b = 0 if t == "unique" else math.ceil(c.bases / buckets)
        contigs_b = math.ceil(c.contigs / buckets)
        for b in range(buckets):
            merge_steps.append({
                "name": _merge_dir_name(t, b, buckets), "target": f"merge-{t}", "source_target": t, "bucket": b,
                "contigs": contigs_b, "bases": bases_b, "rows": rows_b, "estimate_cpu_min": m_est,
            })

    meta_steps = [
        {"name": f"meta-{t}", "target": f"meta-{t}", "source_target": t, "contigs": c.contigs, "bases": c.bases,
         "rows": 0, "estimate_cpu_min": PART_START_CPU_MIN + 0.02 * w_t[t]}
        for t in REGION_TARGETS
    ]

    write_work = {t: (0.39 if t == "unique" else 0.37) * w_t[t] for t in ALL_SEQ_TARGETS}
    write_est_steps = []
    for t in ALL_SEQ_TARGETS:
        g_est = max(1, math.ceil(write_work[t] / room)) if room > 0 and write_work[t] > 0 else 1
        for g in range(g_est):
            write_est_steps.append({
                "name": f"write-{t}-{g}-of-{g_est}", "target": f"write-{t}", "source_target": t,
                "contigs": math.ceil(c.contigs / g_est),
                "bases": 0 if t == "unique" else math.ceil(c.bases / g_est),
                "rows": math.ceil(c.proteins / g_est) if t == "unique" else 0,
                "estimate_cpu_min": PART_START_CPU_MIN + write_work[t] / g_est,
            })

    m_all_est = PART_START_CPU_MIN + _models_work(c.libraries, c.models)
    # one step per library, in the sorted order `_run_models` indexes; each at its own rate when named (card R-29)
    per_lib = ([models_cpu_min(m) for m in sorted(c.models)] if c.models
               else [MODELS_CPU_MIN_PER_LIBRARY] * c.libraries)
    if c.libraries <= 1 or m_all_est <= lim:
        model_steps = [{"name": "models", "target": "models", "index": None, "contigs": 0, "bases": 0, "rows": 0,
                        "libraries": c.libraries, "estimate_cpu_min": m_all_est}]
    else:
        model_steps = [{"name": f"models-{i}-of-{c.libraries}", "target": "models", "index": i, "contigs": 0,
                        "bases": 0, "rows": 0, "libraries": 1,
                        "estimate_cpu_min": PART_START_CPU_MIN + per_lib[i]}
                       for i in range(c.libraries)]

    finalize_step = {"name": "finalize", "target": "finalize", "contigs": c.contigs, "bases": c.bases,
                     "rows": c.proteins, "estimate_cpu_min": PART_START_CPU_MIN + 0.01 * sum(w_t.values())}
    return {
        "parts": plan_parts,
        "buckets": buckets,
        "assemble": None,
        "merge_steps": merge_steps,
        "meta_steps": meta_steps,
        "write_work": write_work,
        "model_steps": model_steps,
        "finalize_step": finalize_step,
        "post": [*merge_steps, *meta_steps, *write_est_steps, *model_steps, finalize_step],
    }


def _planned_processes(c: Counts, cut: list[dict], budget: int | float, n: int) -> list[dict]:
    """Every planned process dict (Wave-1 parts plus single `assemble` or sharded Waves 2–4) for `parts_refusal`."""
    lay = _plan_layout(c, cut, budget, n)
    return [*lay["parts"], *lay["post"]]


def _bucket_file(b: int) -> str:
    return f"bucket-{b:03d}.parquet"


def _merge_dir_name(target: str, b: int, buckets: int) -> str:
    return f"merge-{target}-{b}-of-{buckets}"


def _staged_done(wdir: Path, target: str) -> dict | None:
    d = wdir / "staged" / target
    try:
        rec = json.loads((d / DONE).read_text())
    except (FileNotFoundError, ValueError):
        return None
    if rec.get("target") != target:
        return None
    for s in rec.get("shards", ()):
        fp = d / s["file"]
        if not fp.is_file() or fp.stat().st_size != s["bytes"]:
            return None
    if target in REGION_TARGETS:
        m = rec.get("meta")
        if not m or not (d / m["file"]).is_file() or (d / m["file"]).stat().st_size != m["bytes"]:
            return None
    return rec


def _models_staged_done(wdir: Path, models: dict[str, str]) -> dict | None:
    d = wdir / "staged" / "models"
    try:
        rec = json.loads((d / DONE).read_text())
    except (FileNotFoundError, ValueError):
        return None
    if rec.get("libraries") != sorted(models):
        return None
    for s in rec.get("shards", ()):
        fp = d / s["file"]
        if not fp.is_file() or fp.stat().st_size != s["bytes"]:
            return None
    return rec


def _meta_done(wdir: Path, target: str) -> dict | None:
    d = wdir / f"meta-{target}"
    try:
        rec = json.loads((d / DONE).read_text())
    except (FileNotFoundError, ValueError):
        return None
    if rec.get("target") != target:
        return None
    mp = d / f"{target}_meta.parquet"
    if not mp.is_file() or mp.stat().st_size != rec.get("bytes"):
        return None
    return rec


def _merge_done(wdir: Path, target: str, b: int, buckets: int) -> dict | None:
    d = wdir / _merge_dir_name(target, b, buckets)
    try:
        rec = json.loads((d / DONE).read_text())
    except (FileNotFoundError, ValueError):
        return None
    if rec.get("target") != target or rec.get("bucket") != b or rec.get("buckets") != buckets:
        return None
    rows = rec.get("rows")
    if not isinstance(rows, int) or rows < 0:
        return None
    lp = d / "lengths.bin"
    if not lp.is_file() or lp.stat().st_size != 4 * rows or lp.stat().st_size != rec.get("lengths_bytes"):
        return None
    if rows > 0:
        sp = d / "seq.parquet"
        if not sp.is_file() or sp.stat().st_size != rec.get("seq_bytes"):
            return None
        if target in REGION_TARGETS and _meta_done(wdir, target) is None:
            mp = d / "meta.parquet"
            if not mp.is_file() or mp.stat().st_size != rec.get("meta_bytes"):
                return None
    return rec


def _write_done(wdir: Path, group: dict) -> dict | None:
    d = wdir / group["name"]
    try:
        rec = json.loads((d / DONE).read_text())
    except (FileNotFoundError, ValueError):
        return None
    if rec.get("name") != group["name"] or rec.get("expected_shards") != group["shards"]:
        return None
    shards = rec.get("shards", ())
    if len(shards) != len(group["shards"]):
        return None
    for s in shards:
        fp = d / s["file"]
        if not fp.is_file() or fp.stat().st_size != s["bytes"]:
            return None
    return rec


def _model_step_done(wdir: Path, step: dict, libs: list[str]) -> dict | None:
    d = wdir / step["name"]
    try:
        rec = json.loads((d / DONE).read_text())
    except (FileNotFoundError, ValueError):
        return None
    if rec.get("name") != step["name"] or rec.get("libraries") != sorted(libs):
        return None
    for s in rec.get("shards", ()):
        fp = d / s["file"]
        if not fp.is_file() or fp.stat().st_size != s["bytes"]:
            return None
    return rec


def _done(wdir: Path, part: dict, buckets: int = 0) -> dict | None:
    """The record of a part whose output is in the work directory `wdir` and is of its range (its `done.json` and its
    run or non-consumed bucket files, of the size the record gives), else None."""
    try:
        rec = json.loads((wdir / part["name"] / DONE).read_text())
    except (FileNotFoundError, ValueError):
        return None
    if any(rec.get(k) != part[k] for k in ("lo", "hi", "empty", "target")):
        return None
    if not buckets:
        run = wdir / part["name"] / RUN
        if not run.is_file() or run.stat().st_size != rec.get("run_bytes"):
            return None
        return rec
    if rec.get("buckets") != buckets:
        return None
    b_rows, b_bytes = rec.get("bucket_rows"), rec.get("bucket_bytes")
    if not isinstance(b_rows, list) or not isinstance(b_bytes, list) or len(b_rows) != buckets or len(b_bytes) != buckets:
        return None
    if _staged_done(wdir, part["target"]) is not None:
        return rec
    for b in range(buckets):
        if b_rows[b] == 0:
            if b_bytes[b] != 0:
                return None
            continue
        if _merge_done(wdir, part["target"], b, buckets) is not None:
            continue
        bp = wdir / part["name"] / _bucket_file(b)
        if not bp.is_file() or bp.stat().st_size != b_bytes[b]:
            return None
    return rec


def _write_buckets(tmp: Path, schema: pa.Schema, rows: Iterator[tuple], buckets: int) -> tuple[int, list[int], list[int]]:
    """Stream sorted `rows` (`row[0]` is 16-byte uid) into up to `buckets` sequential Parquet files in `tmp`, holding
    at most one open writer and `MERGE_BATCH` rows in memory."""
    cuts = [(((b + 1) << 128) // buckets).to_bytes(16, "big") for b in range(buckets - 1)]
    b_rows = [0] * buckets
    b_bytes = [0] * buckets
    b = 0
    buf: list[tuple] = []
    writer: pq.ParquetWriter | None = None
    bpath: Path | None = None

    def flush() -> None:
        nonlocal writer, bpath
        if not buf:
            return
        if writer is None:
            bpath = tmp / _bucket_file(b)
            writer = pq.ParquetWriter(bpath, schema, compression="zstd", compression_level=1, write_statistics=False)
        writer.write_table(_table(buf, schema), row_group_size=MERGE_BATCH)
        b_rows[b] += len(buf)
        buf.clear()

    def close_cur() -> None:
        nonlocal writer, bpath
        flush()
        if writer is not None and bpath is not None:
            writer.close()
            b_bytes[b] = bpath.stat().st_size
            writer = None
            bpath = None

    try:
        for row in rows:
            uid = row[0]
            while b < buckets - 1 and uid >= cuts[b]:
                close_cur()
                b += 1
            buf.append(row)
            if len(buf) >= MERGE_BATCH:
                flush()
        close_cur()
    finally:
        if writer is not None:
            writer.close()
    return sum(b_rows), b_rows, b_bytes


def _unlink_wave1_bucket(wdir: Path, plan: dict, target: str, b: int) -> None:
    for p in plan["parts"]:
        if p["target"] == target:
            (wdir / p["name"] / _bucket_file(b)).unlink(missing_ok=True)


def _unlink_merged_meta(wdir: Path, target: str, buckets: int) -> None:
    for b in range(buckets):
        (wdir / _merge_dir_name(target, b, buckets) / "meta.parquet").unlink(missing_ok=True)


def _cuts_from_lengths(paths: list[Path], shard_bytes: int, *, chunk_elems: int = 1 << 20
                       ) -> list[tuple[int, int, int]]:
    """Exact `(shard_idx, row_lo, row_hi)` cuts from `<u4` `lengths.bin` files matching `fastz.ShardWriter.write`."""
    cuts: list[tuple[int, int, int]] = []
    shard_idx = 0
    shard_lo = 0
    held = 0
    global_off = 0
    opened = False
    read_bytes = max(4, 4 * int(chunk_elems))
    for path in paths:
        with open(path, "rb") as fh:
            while raw := fh.read(read_bytes):
                arr = np.frombuffer(raw, dtype="<u4")
                n_arr = len(arr)
                if n_arr == 0:
                    continue
                if not opened:
                    opened = True
                    shard_lo = 0
                    held = 0
                elif held >= shard_bytes:
                    cuts.append((shard_idx, shard_lo, global_off))
                    shard_idx += 1
                    shard_lo = global_off
                    held = 0
                cs = np.cumsum(arr, dtype=np.int64)
                pos = 0
                while pos < n_arr:
                    base = 0 if pos == 0 else int(cs[pos - 1])
                    target_cs = base + shard_bytes - held
                    j = int(np.searchsorted(cs, target_cs, side="left"))
                    if j == n_arr:
                        held += int(cs[-1]) - base
                        break
                    if j + 1 < n_arr:
                        cuts.append((shard_idx, shard_lo, global_off + j + 1))
                        shard_idx += 1
                        shard_lo = global_off + j + 1
                        held = 0
                        pos = j + 1
                    else:
                        held += int(cs[-1]) - base
                        break
                global_off += n_arr
    if not opened:
        return [(0, 0, 0)]
    cuts.append((shard_idx, shard_lo, global_off))
    return cuts


def _plan_write_groups(wdir: Path, target: str, buckets: int, shard_bytes: int, w_write: float,
                       lim: float) -> dict:
    """Plan `write-<target>-<g>-of-<G>` groups (`<= MAX_WRITE_SHARDS` shards each and `<= lim` CPU-minutes) from
    merged buckets' `lengths.bin`."""
    b_rows: list[int] = []
    lpaths: list[Path] = []
    for b in range(buckets):
        mrec = _merge_done(wdir, target, b, buckets)
        if mrec is None:
            raise ValueError(f"missing merged bucket {b} for {target} in {wdir}")
        b_rows.append(mrec["rows"])
        if mrec["rows"] > 0:
            lpaths.append(wdir / _merge_dir_name(target, b, buckets) / "lengths.bin")
    total_rows = sum(b_rows)
    cuts = _cuts_from_lengths(lpaths, shard_bytes) if lpaths else [(0, 0, 0)]
    n_shards = len(cuts)
    room = lim - PART_START_CPU_MIN
    min_groups = min(n_shards, max(1, math.ceil(w_write / room))) if room > 0 and w_write > 0 else 1
    per_group = max(1, min(MAX_WRITE_SHARDS, math.ceil(n_shards / min_groups)))
    raw_groups = [[list(s) for s in cuts[i : i + per_group]] for i in range(0, n_shards, per_group)]
    g_total = len(raw_groups)
    groups = []
    for g, sh in enumerate(raw_groups):
        g_rows = sh[-1][2] - sh[0][1]
        frac = (g_rows / total_rows) if total_rows > 0 else (1.0 / g_total)
        est = min(lim, PART_START_CPU_MIN + w_write * frac) if room > 0 else PART_START_CPU_MIN + w_write * frac
        groups.append({
            "name": f"write-{target}-{g}-of-{g_total}",
            "index": g,
            "shards": sh,
            "estimate_cpu_min": est,
        })
    return {
        "target": target,
        "suffix": TARGET_SUFFIX[target],
        "shard_text_bytes": shard_bytes,
        "total_rows": total_rows,
        "bucket_rows": b_rows,
        "groups": groups,
    }


def _seek_merged_seqs(wdir: Path, target: str, buckets: int, bucket_rows: list[int], row_lo: int, row_hi: int
                      ) -> Iterator[tuple[str, str]]:
    """Stream `(name, seq)` for global output rows `[row_lo, row_hi)` across `merge-<target>-*/seq.parquet`, opening
    only overlapping buckets and reading only overlapping row groups."""
    cur = 0
    for b, n_b in enumerate(bucket_rows):
        b_lo, b_hi = cur, cur + n_b
        cur = b_hi
        if n_b == 0 or b_hi <= row_lo:
            continue
        if b_lo >= row_hi:
            break
        loc_lo = max(0, row_lo - b_lo)
        loc_hi = min(n_b, row_hi - b_lo)
        pf = pq.ParquetFile(wdir / _merge_dir_name(target, b, buckets) / "seq.parquet")
        rg_cur = 0
        for i in range(pf.metadata.num_row_groups):
            rg_n = pf.metadata.row_group(i).num_rows
            rg_lo, rg_hi = rg_cur, rg_cur + rg_n
            rg_cur = rg_hi
            if rg_hi <= loc_lo:
                continue
            if rg_lo >= loc_hi:
                break
            tbl = pf.read_row_group(i, columns=["name", "seq"], use_threads=False)
            s_lo = max(0, loc_lo - rg_lo)
            s_hi = min(rg_n, loc_hi - rg_lo)
            if (s_lo, s_hi) != (0, rg_n):
                tbl = tbl.slice(s_lo, s_hi - s_lo)
            for batch in tbl.to_batches(max_chunksize=BATCH_ROWS):
                yield from zip(batch.column("name").to_pylist(), batch.column("seq").to_pylist())


def _commit_staged_target(wdir: Path, target: str, buckets: int, wplan: dict) -> None:
    """Hardlink verified shards (and meta for region targets) into `wdir/staged/<target>`, atomically rename into
    place, and then remove `write-<target>-*`, `meta-<target>`, `write-plan-<target>.json`, and `merge-<target>-*`."""
    if _staged_done(wdir, target) is not None:
        return
    g_recs = [_write_done(wdir, g) for g in wplan["groups"]]
    if any(r is None for r in g_recs):
        return
    m_rec = None
    if target in REGION_TARGETS:
        m_rec = _meta_done(wdir, target)
        if m_rec is None:
            return
    (wdir / "staged").mkdir(parents=True, exist_ok=True)
    tmp = wdir / f".staged-{target}.tmp-{os.getpid()}-{os.urandom(4).hex()}"
    tmp.mkdir()
    try:
        all_shards: list[dict] = []
        for g, r in zip(wplan["groups"], g_recs):
            for s in r["shards"]:
                os.link(wdir / g["name"] / s["file"], tmp / s["file"])
                all_shards.append(s)
        meta_entry = None
        if m_rec is not None:
            os.link(wdir / f"meta-{target}" / m_rec["file"], tmp / m_rec["file"])
            meta_entry = {k: m_rec[k] for k in ("target", "file", "path", "sha256", "bytes", "rows")}
        srec = {"target": target, "shards": all_shards, "meta": meta_entry}
        (tmp / DONE).write_text(json.dumps(srec, sort_keys=True, indent=1))
        dst = wdir / "staged" / target
        shutil.rmtree(dst, ignore_errors=True)
        os.rename(tmp, dst)
    except BaseException:
        shutil.rmtree(tmp, ignore_errors=True)
        raise
    for g in wplan["groups"]:
        shutil.rmtree(wdir / g["name"], ignore_errors=True)
    if target in REGION_TARGETS:
        shutil.rmtree(wdir / f"meta-{target}", ignore_errors=True)
    (wdir / f"write-plan-{target}.json").unlink(missing_ok=True)
    for b in range(buckets):
        shutil.rmtree(wdir / _merge_dir_name(target, b, buckets), ignore_errors=True)


def _commit_staged_models(wdir: Path, model_steps: list[dict], models: dict[str, str]) -> None:
    if _models_staged_done(wdir, models) is not None:
        return
    sorted_libs = sorted(models)
    step_recs = []
    for s in model_steps:
        libs = sorted_libs if s.get("index") is None else [sorted_libs[s["index"]]]
        r = _model_step_done(wdir, s, libs)
        if r is None:
            return
        step_recs.append((s, r))
    (wdir / "staged").mkdir(parents=True, exist_ok=True)
    tmp = wdir / f".staged-models.tmp-{os.getpid()}-{os.urandom(4).hex()}"
    tmp.mkdir()
    try:
        all_shards: list[dict] = []
        for s, r in step_recs:
            for sh in r["shards"]:
                os.link(wdir / s["name"] / sh["file"], tmp / sh["file"])
                all_shards.append(sh)
        srec = {"libraries": sorted_libs, "shards": all_shards}
        (tmp / DONE).write_text(json.dumps(srec, sort_keys=True, indent=1))
        dst = wdir / "staged" / "models"
        shutil.rmtree(dst, ignore_errors=True)
        os.rename(tmp, dst)
    except BaseException:
        shutil.rmtree(tmp, ignore_errors=True)
        raise
    for s, _ in step_recs:
        shutil.rmtree(wdir / s["name"], ignore_errors=True)


def _usage(t0: float) -> dict:
    """This process's CPU-minutes, wall seconds since `t0` and peak RSS (KiB: `ru_maxrss` on Linux)."""
    ru = resource.getrusage(resource.RUSAGE_SELF)
    return {"cpu_min": round((ru.ru_utime + ru.ru_stime) / 60, 3), "wall_s": round(time.monotonic() - t0, 1),
            "peak_rss_kib": ru.ru_maxrss}


def _usage_line(rec: dict, est: float) -> str:
    return (f"{rec['cpu_min']:,.2f} CPU-minutes (estimate {est:,.2f}), wall {rec['wall_s']:,.1f} s, peak RSS "
            f"{rec['peak_rss_kib'] / 1024:,.1f} MiB")


def _allowance(prof) -> Callable[[int], int]:
    """The threads work in flight may total now, for a launch of `threads` (`runstep.allowance`, read again at each
    call, as `build-stage` reads it before each shard, with the profile's backfill slice left out, card B-86c): said
    once and again when it changes."""
    last: list = [None]

    def allow(threads: int) -> int:
        a = runstep.allowance(prof, datetime.now(), runstep.reader(prof)(), threads=threads)
        if a.threads != last[0]:
            _log(a.line)
            last[0] = a.threads
        return a.threads

    return allow


def _part_runner(cap: dict) -> Callable[..., int]:
    """Run a part (`stage._launch`'s runner) as its own process in this process's group, under the memory cap `cap`
    (`runstep.memory_cap`: the one inherited, or a `MemoryMax` scope it opens) at the profile's `nice_monolithic`,
    with `threads` in the thread variables, as `build-stage` runs a shard rescan. A signal gives 128 + its number."""

    def run(prof, root: Path, stage: str, step: str, cmd, *, threads: int) -> int:
        argv = runstep.build_argv(list(cmd), prof.nice_monolithic, prof.mem_scope,
                                  inherited=cap if cap["how"] == "inherited" else None)
        env = dict(os.environ, BIOBOX_THREADS=str(threads), **{v: str(threads) for v in runstep.THREAD_VARS})
        code = subprocess.run(argv, env=env, check=False).returncode
        return code if code >= 0 else 128 - code

    return run


def build_in_parts(root: Path, release: str, gene_call_version: str = GENE_CALL_VERSION,
                   models: dict[str, Path] | None = None, shard_text_bytes: int = SHARD_TEXT_BYTES,
                   producers: list[str] | None = None, release_manifest: dict | None = None, *, packs: Path, prof,
                   parts: int, jobs: int | None = None, work: Path | None = None, scratch: Path | None = None,
                   run: Callable[..., int] | None = None,
                   allow: Callable[[int], int] | None = None) -> tuple[int, dict | None]:
    """Build the release's pack in parts (cards W-35, W-46), each its own bounded-CPU process: (0, the manifest with
    `pack_id`), or (the exit code of a sub-process that failed or was stopped, or 75 for `STOP`, None). The pack is
    that of `build` with the same arguments, byte for byte."""
    root = Path(root).resolve()
    packs = outside_root(root, packs, "the pack directory")
    if isinstance(parts, bool) or not isinstance(parts, int) or parts < 1:
        raise ValueError(f"--parts {parts}: must be a whole number, at least 1")
    if jobs is not None and (isinstance(jobs, bool) or jobs < 1):
        raise ValueError(f"--jobs {jobs}: must be at least 1")
    base_work = outside_root(root, Path(work) if work is not None else Path(prof.tmp) / PARTS_WORK,
                             "the work directory")
    with _stop_on_signals():
        return _build_in_parts(root, release, gene_call_version, models, shard_text_bytes, producers, release_manifest,
                               packs, prof, parts, jobs, base_work, scratch, run, allow)


def _atomic_json(path: Path, payload: dict) -> None:
    tmp = path.parent / f".{path.name}.tmp-{os.getpid()}-{os.urandom(4).hex()}"
    tmp.write_text(json.dumps(payload, sort_keys=True, indent=1))
    os.replace(tmp, path)


def _build_in_parts(root: Path, release: str, gcv: str, models: dict[str, Path] | None, shard_text_bytes: int,
                    producers: list[str] | None, release_manifest: dict | None, packs: Path, prof, n: int,
                    jobs: int | None, base_work: Path, verify_scratch: Path | None, run, allow
                    ) -> tuple[int, dict | None]:
    from biobox import stage

    rf = ReleaseFiles.of(root, release, release_manifest)
    producers = sorted(producers) if producers is not None else [gcv]
    tv, iv = tape_version(producers), igr_version(producers)
    models = {lib: Path(p).resolve() for lib, p in sorted((models or {}).items())}
    cut = _cut(rf, tv, n)
    c = Counts(_n_rows(_protein_files(rf, gcv)), sum(p["bases"] for p in cut), sum(p["contigs"] for p in cut),
               len(models), tuple(models))  # `models` is sorted: each library at its own rate (card R-29)
    budget = prof.cpu_min_per_process
    lim = _margin() * budget
    lay = _plan_layout(c, cut, budget, n)
    plan_parts = lay["parts"]
    buckets = lay["buckets"]
    all_planned = [*plan_parts, *lay["post"]]
    if not buckets:
        last = lay["assemble"]
        _log(f"release {release}: in {n} parts: " + "; ".join(
            f"{p['name']} {p['estimate_cpu_min']:,.2f} CPU-minutes ({p['contigs']:,} contigs, {p['bases']:,} bases)"
            for p in all_planned) + f"; budget {lim:g} CPU-minutes per process")
    else:
        worst_est = max(p["estimate_cpu_min"] for p in all_planned)
        _log(f"release {release}: in {n} parts (sharded assemble, {buckets} buckets, {len(all_planned)} planned "
             f"processes, max {worst_est:,.2f} CPU-minutes; budget {lim:g} CPU-minutes per process)")
    why = parts_refusal(all_planned, budget, n)
    if why is not None:
        raise ValueError(why)
    cap = None
    if run is None:
        try:
            cap = runstep.memory_cap(prof.mem_scope, require=prof.require_mem_cap)
        except runstep.NoCap as e:
            raise ValueError(f"no part can start: {e}") from None
        run = _part_runner(cap)
    allow = allow if allow is not None else _allowance(prof)
    jobs = jobs if jobs is not None else max(1, allow(1))
    threads = _preamble_threads(jobs)  # card W-51: the preamble in a pool of the build's own threads
    _log(f"release {release}: checking genetic codes")
    _check_codes(rf, gcv, threads)
    head, sources = _head_and_sources(root, rf, release, gcv, iv, tv, models, shard_text_bytes, threads)
    want = _fingerprint({**head, "targets": {t: {"sources": s} for t, s in sources.items()}})
    wdir = base_work / f"release={release}" / blake3(json.dumps(want, sort_keys=True).encode()).hexdigest()[:32]
    have = _existing(root, release, packs, want, release_manifest, verify_scratch)
    if have is not None:
        return 0, have
    base = release_dir(packs, release)
    base.mkdir(parents=True, exist_ok=True)
    wdir.mkdir(parents=True, exist_ok=True)
    if os.stat(wdir).st_dev != os.stat(base).st_dev:
        raise ValueError(f"the work directory {wdir} is on another file system than the pack directory {packs}; the "
                         "pack is renamed from one into the other: give a --work on the pack directory's file system")
    lock = open(wdir / ".lock", "a")
    try:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError(f"another pack build of release {release} in parts holds {wdir / '.lock'}") from None
        for p in sorted(wdir.iterdir()):
            if p.name.startswith(".") and p.name != ".lock":
                if p.is_dir():
                    shutil.rmtree(p)
                else:
                    p.unlink(missing_ok=True)
                _log(f"release {release}: removed {p}, left by a process that was killed")
        models_str = {lib: str(p) for lib, p in models.items()}
        plan: dict = {
            "card": "W-46" if buckets else "W-35",
            "root": str(root),
            "release": release,
            "release_manifest": release_manifest,
            "gene_call_version": gcv,
            "igr_version": iv,
            "tape_version": tv,
            "packs": str(Path(packs).resolve()),
            "models": models_str,
            "head": head,
            "sources": sources,
            "parts": plan_parts,
            "buckets": buckets,
            "assemble": lay["assemble"],
        }
        if buckets:
            plan["merge_steps"] = lay["merge_steps"]
            plan["meta_steps"] = lay["meta_steps"]
            plan["write_work"] = lay["write_work"]
            plan["model_steps"] = lay["model_steps"]
            plan["finalize_step"] = lay["finalize_step"]
        plan_path = wdir / f"plan-of-{n}.json"
        _atomic_json(plan_path, plan)

        # --- Wave 1: unique / igr / dark_orf parts ---
        todo = [p for p in plan_parts if _done(wdir, p, buckets) is None]
        for p in plan_parts:
            if p not in todo:
                _log(f"part {p['name']}: its output is there from an earlier call; not run again")
        _log(f"release {release}: {len(todo)} of {len(plan_parts)} parts to run, at most {jobs} at once, one thread "
             f"each; work directory {wdir}")
        steps = [stage.Step(release, p["name"], ("part", "--plan", str(plan_path), "--name", p["name"]), module=_MODULE)
                 for p in todo]
        code = stage._launch(prof, root, steps, jobs, 1, run, None, allow) if steps else None
        for p in plan_parts:
            rec = _done(wdir, p, buckets)
            if rec is not None:
                _log(f"part {p['name']} done: {rec['rows']:,} rows, {_usage_line(rec, p['estimate_cpu_min'])}"
                     + ("" if p in todo else " (an earlier call's)"))
        if code is not None:
            _log(f"release {release}: stopped before assembly (exit {code}); the parts with output stay in "
                 f"{wdir}, and the next call runs only the others")
            return code, None

        if not buckets:
            last = lay["assemble"]
            code = stage._launch(prof, root, [stage.Step(release, "assemble", ("assemble", "--plan", str(plan_path)),
                                                         module=_MODULE)], 1, 1, run, None, allow)
            if code is not None:
                _log(f"release {release}: the last process did not finish (exit {code}); the parts stay in {wdir}")
                return code, None
            rec = json.loads((wdir / ASSEMBLED).read_text())
            _log(f"part assemble done: pack {rec['pack_id']}, {_usage_line(rec, last['estimate_cpu_min'])}")
            man, pid = read_manifest(pack_dir(packs, release, rec["pack_id"]))
            shutil.rmtree(wdir)
            _log(f"release {release}: pack {pid.hex()} built in {n} parts; work directory {wdir} removed")
            return 0, {**man, "pack_id": pid.hex()}

        # --- Wave 2: bucket merges (`merge-<target>-<b>-of-<B>`) ---
        todo_w2: list[dict] = []
        for ms in lay["merge_steps"]:
            t, b = ms["source_target"], ms["bucket"]
            if _staged_done(wdir, t) is not None:
                _unlink_wave1_bucket(wdir, plan, t, b)
                continue
            if _merge_done(wdir, t, b, buckets) is not None:
                _unlink_wave1_bucket(wdir, plan, t, b)
                _log(f"part {ms['name']}: its output is there from an earlier call; not run again")
                continue
            todo_w2.append(ms)
        if todo_w2:
            _log(f"release {release}: Wave 2: {len(todo_w2)} bucket merges to run, at most {jobs} at once")
            steps_w2 = [
                stage.Step(release, ms["name"],
                           ("merge", "--plan", str(plan_path), "--target", ms["source_target"], "--bucket",
                            str(ms["bucket"])),
                           module=_MODULE)
                for ms in todo_w2
            ]
            code = stage._launch(prof, root, steps_w2, jobs, 1, run, None, allow)
            for ms in todo_w2:
                rec = _merge_done(wdir, ms["source_target"], ms["bucket"], buckets)
                if rec is not None:
                    _log(f"part {ms['name']} done: {rec['rows']:,} rows, {_usage_line(rec, ms['estimate_cpu_min'])}")
            if code is not None:
                _log(f"release {release}: stopped during Wave 2 merge (exit {code}); merged buckets stay in {wdir}")
                return code, None

        # --- Wave 3: `meta-*`, exact shard-cut `write-*-of-<G>`, and `models` ---
        wplans: dict[str, dict] = {}
        todo_w3: list[tuple[str, tuple[str, ...], float]] = []
        for t in ALL_SEQ_TARGETS:
            if _staged_done(wdir, t) is not None:
                _log(f"target {t}: already staged from an earlier call; not run again")
                continue
            wp = _plan_write_groups(wdir, t, buckets, shard_text_bytes, lay["write_work"][t], lim)
            wplans[t] = wp
            _atomic_json(wdir / f"write-plan-{t}.json", wp)
            if t in REGION_TARGETS:
                meta_info = next(x for x in lay["meta_steps"] if x["source_target"] == t)
                if _meta_done(wdir, t) is None:
                    todo_w3.append((meta_info["name"], ("meta", "--plan", str(plan_path), "--target", t),
                                    meta_info["estimate_cpu_min"]))
                else:
                    _unlink_merged_meta(wdir, t, buckets)
                    _log(f"part {meta_info['name']}: its output is there from an earlier call; not run again")
            for grp in wp["groups"]:
                if _write_done(wdir, grp) is None:
                    todo_w3.append((grp["name"],
                                    ("write", "--plan", str(plan_path), "--target", t, "--group", str(grp["index"])),
                                    grp["estimate_cpu_min"]))
                else:
                    _log(f"part {grp['name']}: its output is there from an earlier call; not run again")

        sorted_libs = sorted(models_str)
        if _models_staged_done(wdir, models_str) is None:
            for ms in lay["model_steps"]:
                libs = sorted_libs if ms["index"] is None else [sorted_libs[ms["index"]]]
                if _model_step_done(wdir, ms, libs) is None:
                    argv_m = ("models", "--plan", str(plan_path), "--name", ms["name"]) + (
                        ("--index", str(ms["index"])) if ms["index"] is not None else ()
                    )
                    todo_w3.append((ms["name"], argv_m, ms["estimate_cpu_min"]))
                else:
                    _log(f"part {ms['name']}: its output is there from an earlier call; not run again")
        else:
            _log("models: already staged from an earlier call; not run again")

        if todo_w3:
            _log(f"release {release}: Wave 3: {len(todo_w3)} shard/meta/model steps to run, at most {jobs} at once")
            steps_w3 = [stage.Step(release, sname, sargv, module=_MODULE) for sname, sargv, _ in todo_w3]
            code = stage._launch(prof, root, steps_w3, jobs, 1, run, None, allow)
            for sname, _, sest in todo_w3:
                d_json = wdir / sname / DONE
                if d_json.is_file():
                    rec = json.loads(d_json.read_text())
                    _log(f"part {sname} done: {_usage_line(rec, sest)}")
        else:
            code = None

        # Commit any target (or models) whose Wave-3 steps are complete, reclaiming merged scratch immediately
        for t, wp in wplans.items():
            _commit_staged_target(wdir, t, buckets, wp)
        _commit_staged_models(wdir, lay["model_steps"], models_str)
        if code is not None:
            _log(f"release {release}: stopped during Wave 3 (exit {code}); staged outputs stay in {wdir}")
            return code, None

        # --- Wave 4: `finalize` ---
        fin = lay["finalize_step"]
        code = stage._launch(prof, root,
                             [stage.Step(release, "finalize", ("finalize", "--plan", str(plan_path)), module=_MODULE)],
                             1, 1, run, None, allow)
        if code is not None:
            _log(f"release {release}: finalize did not finish (exit {code}); staged targets stay in {wdir}")
            return code, None
        rec = json.loads((wdir / ASSEMBLED).read_text())
        _log(f"part finalize done: pack {rec['pack_id']}, {_usage_line(rec, fin['estimate_cpu_min'])}")
        man, pid = read_manifest(pack_dir(packs, release, rec["pack_id"]))
        shutil.rmtree(wdir)
    finally:
        lock.close()
    _log(f"release {release}: pack {pid.hex()} built in {n} parts; work directory {wdir} removed")
    return 0, {**man, "pack_id": pid.hex()}


def _run_part(plan: dict, wdir: Path, name: str) -> None:
    """One Wave-1 part: its target's rows over its range, sorted into one run (W-35) or `B` output-UID buckets (W-46),
    written with its record into a temporary directory renamed to `<wdir>/<name>` at the end."""
    t0 = time.monotonic()
    part = next((p for p in plan["parts"] if p["name"] == name), None)
    if part is None:
        raise ValueError(f"no part {name} in the plan")
    buckets = plan.get("buckets", 0)
    if _done(wdir, part, buckets) is not None:
        _log("its output is there already; nothing to do")
        return
    tmp = wdir / f".{name}.tmp-{os.getpid()}-{os.urandom(4).hex()}"
    tmp.mkdir()
    try:
        root, target = Path(plan["root"]), part["target"]
        rf = ReleaseFiles.of(root, plan["release"], plan["release_manifest"])
        gcv, rng = plan["gene_call_version"], _Range.of(part)
        _log(f"{target}: start, {part['contigs']:,} contigs, {part['bases']:,} bases (estimate "
             f"{part['estimate_cpu_min']:,.2f} CPU-minutes), in {tmp}")
        if target == "unique":
            schema = _PROTEIN_SORT
            sorter = _Sorter(tmp / "sort", schema, itemgetter(0), "unique")
            u_rng = None if part["lo"] is None and part["hi"] is None and not part["empty"] else rng
            _unique_rows(rf, gcv, sorter, u_rng)
        else:
            schema = _REGION_SORT
            sorter = _Sorter(tmp / "sort", schema, itemgetter(0, 1), target)
            has_seqs = bool(rf.table("seq_locator"))
            with (_ContigSeqStream(root, rf, tmp / f"{target}_seq", rng) if has_seqs
                  else contextlib.nullcontext(None)) as seqs:
                if target == "igr":
                    _igr_regions(rf, plan["igr_version"], plan["tape_version"], seqs, sorter, rng)
                else:
                    _dark_orf_regions(rf, gcv, plan["tape_version"], seqs, tmp, sorter, part["contigs"], rng)
        try:
            if not buckets:
                _log(f"{target}: sorting {sorter.n:,} rows into one run")
                rows = _write_run(tmp / RUN, schema, sorter.rows())
                extra = {"run_bytes": (tmp / RUN).stat().st_size}
            else:
                _log(f"{target}: sorting {sorter.n:,} rows into {buckets} buckets")
                rows, b_rows, b_bytes = _write_buckets(tmp, schema, sorter.rows(), buckets)
                extra = {"buckets": buckets, "bucket_rows": b_rows, "bucket_bytes": b_bytes}
        finally:
            sorter.close()
        rec = {**{k: part[k] for k in ("name", "target", "lo", "hi", "empty", "contigs", "bases")}, "rows": rows,
               **extra, "estimate_cpu_min": part["estimate_cpu_min"], **_usage(t0)}
        (tmp / DONE).write_text(json.dumps(rec, sort_keys=True, indent=1))
        dst = wdir / name
        shutil.rmtree(dst, ignore_errors=True)
        os.rename(tmp, dst)
    except BaseException as e:
        shutil.rmtree(tmp, ignore_errors=True)
        if isinstance(e, (Stopped, KeyboardInterrupt)):
            why = "SIGINT" if isinstance(e, KeyboardInterrupt) else f"a signal (exit {e.code})"
            _log(f"stopped by {why}; removed {tmp}; the next call runs this part again")
        raise
    _log(f"done: {rows:,} rows, {_usage_line(rec, part['estimate_cpu_min'])}")


def _dedup_unique(rows: Iterator[tuple]) -> Iterator[tuple[str, str]]:
    """Deduplicate sorted `(protein_uid, seq)` rows keeping the last row per uid and stripping `'*'`, matching
    `_write_unique`."""
    last = None
    for row in rows:
        if last is not None and row[0] != last[0]:
            yield last[0].hex(), last[1].replace("*", "")
        last = row
    if last is not None:
        yield last[0].hex(), last[1].replace("*", "")


def _run_merge(plan: dict, wdir: Path, target: str, b: int) -> None:
    """Wave 2 (card W-46): merge bucket `b` across Wave-1 parts of `target` in part order, writing `seq.parquet`,
    `<u4` `lengths.bin`, and `_REGION` `meta.parquet` (for region targets), then unlinking consumed Wave-1 bucket
    files after atomic rename."""
    t0 = time.monotonic()
    buckets = plan["buckets"]
    step_name = _merge_dir_name(target, b, buckets)
    if _merge_done(wdir, target, b, buckets) is not None:
        _unlink_wave1_bucket(wdir, plan, target, b)
        _log("its output is there already; nothing to do")
        return
    est = next((s["estimate_cpu_min"] for s in plan.get("merge_steps", ()) if s["name"] == step_name),
               PART_START_CPU_MIN)
    ps = [p for p in plan["parts"] if p["target"] == target]
    p_recs = []
    for p in ps:
        r = _done(wdir, p, buckets)
        if r is None:
            raise ValueError(f"Wave-1 part {p['name']} missing output for {step_name}")
        p_recs.append(r)
    active = [wdir / p["name"] / _bucket_file(b) for p, r in zip(ps, p_recs) if r["bucket_rows"][b] > 0]
    in_rows = sum(r["bucket_rows"][b] for r in p_recs)
    tmp = wdir / f".{step_name}.tmp-{os.getpid()}-{os.urandom(4).hex()}"
    tmp.mkdir()
    seq_w: pq.ParquetWriter | None = None
    meta_w: pq.ParquetWriter | None = None
    try:
        _log(f"{target}: merging bucket {b} of {buckets} ({len(active)} non-empty part buckets, {in_rows:,} rows) in "
             f"{tmp}")
        out_rows = 0
        with open(tmp / "lengths.bin", "wb") as lfh:
            if target == "unique":
                merged = heapq.merge(*(_read_run(p, _PROTEIN_SORT) for p in active), key=itemgetter(0)) if active \
                    else iter(())
                for chunk in _chunks(_dedup_unique(merged), BATCH_ROWS):
                    if seq_w is None:
                        seq_w = pq.ParquetWriter(tmp / "seq.parquet", _SEQ_BUCKET, compression="zstd",
                                                 compression_level=1, write_statistics=False)
                    seq_w.write_table(_table(chunk, _SEQ_BUCKET), row_group_size=BATCH_ROWS)
                    lfh.write(np.asarray([len(n) + len(s) + 3 for n, s in chunk], dtype="<u4").tobytes())
                    out_rows += len(chunk)
            else:
                merged = heapq.merge(*(_read_run(p, _REGION_SORT) for p in active), key=itemgetter(0, 1)) if active \
                    else iter(())
                for chunk in _chunks(merged, BATCH_ROWS):
                    if seq_w is None:
                        seq_w = pq.ParquetWriter(tmp / "seq.parquet", _SEQ_BUCKET, compression="zstd",
                                                 compression_level=1, write_statistics=False)
                        meta_w = pq.ParquetWriter(tmp / "meta.parquet", _REGION, compression="zstd",
                                                  compression_level=1, write_statistics=False)
                    seq_chunk = [(r[0].hex(), r[1]) for r in chunk]
                    seq_w.write_table(_table(seq_chunk, _SEQ_BUCKET), row_group_size=BATCH_ROWS)
                    meta_w.write_table(_table([(r[0], *r[2:]) for r in chunk], _REGION), row_group_size=BATCH_ROWS)
                    lfh.write(np.asarray([len(n) + len(s) + 3 for n, s in seq_chunk], dtype="<u4").tobytes())
                    out_rows += len(chunk)
        if seq_w is not None:
            seq_w.close()
            seq_w = None
        if meta_w is not None:
            meta_w.close()
            meta_w = None
        rec = {
            "name": step_name,
            "target": target,
            "bucket": b,
            "buckets": buckets,
            "rows": out_rows,
            "lengths_bytes": (tmp / "lengths.bin").stat().st_size,
            "seq_bytes": (tmp / "seq.parquet").stat().st_size if out_rows > 0 else 0,
            "meta_bytes": (tmp / "meta.parquet").stat().st_size if out_rows > 0 and target in REGION_TARGETS else 0,
            "estimate_cpu_min": est,
            **_usage(t0),
        }
        (tmp / DONE).write_text(json.dumps(rec, sort_keys=True, indent=1))
        dst = wdir / step_name
        shutil.rmtree(dst, ignore_errors=True)
        os.rename(tmp, dst)
    except BaseException as e:
        if seq_w is not None:
            seq_w.close()
        if meta_w is not None:
            meta_w.close()
        shutil.rmtree(tmp, ignore_errors=True)
        if isinstance(e, (Stopped, KeyboardInterrupt)):
            why = "SIGINT" if isinstance(e, KeyboardInterrupt) else f"a signal (exit {e.code})"
            _log(f"stopped by {why}; removed {tmp}")
        raise
    _unlink_wave1_bucket(wdir, plan, target, b)
    _log(f"done: {out_rows:,} rows, {_usage_line(rec, est)}")


def _run_meta(plan: dict, wdir: Path, target: str) -> None:
    """Wave 3 (card W-46): stream Arrow `RecordBatch`es from `merge-<target>-*/meta.parquet` directly into `_Meta`
    with zero Python tuple conversion, hash `<target>_meta.parquet`, and unlink merged `meta.parquet` files."""
    t0 = time.monotonic()
    buckets = plan["buckets"]
    step_name = f"meta-{target}"
    if _meta_done(wdir, target) is not None:
        _unlink_merged_meta(wdir, target, buckets)
        _log("its output is there already; nothing to do")
        return
    est = next((s["estimate_cpu_min"] for s in plan.get("meta_steps", ()) if s["name"] == step_name),
               PART_START_CPU_MIN)
    tmp = wdir / f".{step_name}.tmp-{os.getpid()}-{os.urandom(4).hex()}"
    tmp.mkdir()
    try:
        _log(f"{target}: writing {target}_meta.parquet from {buckets} buckets in {tmp}")
        meta = _Meta(tmp / f"{target}_meta.parquet")
        try:
            for b in range(buckets):
                mrec = _merge_done(wdir, target, b, buckets)
                if mrec is None:
                    raise ValueError(f"missing merged bucket {b} for {step_name}")
                if mrec["rows"] == 0:
                    continue
                pf = pq.ParquetFile(wdir / _merge_dir_name(target, b, buckets) / "meta.parquet")
                for i in range(pf.metadata.num_row_groups):
                    for batch in pf.read_row_group(i, use_threads=False).to_batches(max_chunksize=BATCH_ROWS):
                        meta.add(batch)
        finally:
            meta.close()
        if pq.read_metadata(meta.path).num_rows != meta.rows:
            raise ValueError(f"{meta.path}: metadata num_rows differs from {meta.rows}")
        rec = {
            "name": step_name,
            "target": target,
            "file": meta.path.name,
            "path": f"{target}/{meta.path.name}",
            "sha256": ids.sha256_file(meta.path).hex(),
            "bytes": meta.path.stat().st_size,
            "rows": meta.rows,
            "groups": meta.groups,
            "estimate_cpu_min": est,
            **_usage(t0),
        }
        (tmp / DONE).write_text(json.dumps(rec, sort_keys=True, indent=1))
        dst = wdir / step_name
        shutil.rmtree(dst, ignore_errors=True)
        os.rename(tmp, dst)
    except BaseException as e:
        shutil.rmtree(tmp, ignore_errors=True)
        if isinstance(e, (Stopped, KeyboardInterrupt)):
            why = "SIGINT" if isinstance(e, KeyboardInterrupt) else f"a signal (exit {e.code})"
            _log(f"stopped by {why}; removed {tmp}")
        raise
    _unlink_merged_meta(wdir, target, buckets)
    _log(f"done: {rec['rows']:,} rows in {rec['groups']} row groups, {_usage_line(rec, est)}")


def _run_write(plan: dict, wdir: Path, target: str, g: int) -> None:
    """Wave 3 (card W-46): write one group of `<= 8` FASTA zstd shards (`part-<s_lo>..`) by seeking across
    `merge-<target>-*/seq.parquet`, computing `sha256` and verifying `_count_records` per shard."""
    t0 = time.monotonic()
    wplan = json.loads((wdir / f"write-plan-{target}.json").read_text())
    group = wplan["groups"][g]
    step_name = group["name"]
    if _write_done(wdir, group) is not None:
        _log("its output is there already; nothing to do")
        return
    buckets = plan["buckets"]
    s_lo = group["shards"][0][0]
    s_hi = group["shards"][-1][0] + 1
    row_lo = group["shards"][0][1]
    row_hi = group["shards"][-1][2]
    est = group["estimate_cpu_min"]
    tmp = wdir / f".{step_name}.tmp-{os.getpid()}-{os.urandom(4).hex()}"
    tmp.mkdir()
    try:
        _log(f"{target}: writing shards {s_lo}..{s_hi - 1} ({row_hi - row_lo:,} sequences) in {tmp}")
        w = _Shards(tmp, wplan["suffix"], wplan["shard_text_bytes"], target, start_shard=s_lo)
        if wplan["total_rows"] == 0:
            shards = w.done()
        else:
            for name, seq in _seek_merged_seqs(wdir, target, buckets, wplan["bucket_rows"], row_lo, row_hi):
                w.write(name, seq)
            shards = w.close()
        got_counts = [[s_lo + i, sh["n_seq"]] for i, sh in enumerate(shards)]
        want_counts = [[idx, hi - lo] for idx, lo, hi in group["shards"]]
        if got_counts != want_counts:
            raise ValueError(f"{step_name}: shard counts {got_counts} differ from planned {want_counts}")
        entries = []
        for sh in shards:
            p = sh["path"]
            cnt = _count_records(p)
            if cnt != sh["n_seq"]:
                raise ValueError(f"{p}: counted {cnt} records, expected {sh['n_seq']}")
            entries.append({
                "file": p.name,
                "path": f"{target}/{p.name}",
                "target": target,
                "sha256": ids.sha256_file(p).hex(),
                "bytes": p.stat().st_size,
                "n_seq": sh["n_seq"],
                "n_residues": sh["n_residues"],
            })
        rec = {
            "name": step_name,
            "target": target,
            "group": g,
            "expected_shards": group["shards"],
            "shards": entries,
            "rows": sum(e["n_seq"] for e in entries),
            "estimate_cpu_min": est,
            **_usage(t0),
        }
        (tmp / DONE).write_text(json.dumps(rec, sort_keys=True, indent=1))
        dst = wdir / step_name
        shutil.rmtree(dst, ignore_errors=True)
        os.rename(tmp, dst)
    except BaseException as e:
        shutil.rmtree(tmp, ignore_errors=True)
        if isinstance(e, (Stopped, KeyboardInterrupt)):
            why = "SIGINT" if isinstance(e, KeyboardInterrupt) else f"a signal (exit {e.code})"
            _log(f"stopped by {why}; removed {tmp}")
        raise
    _log(f"done: {len(entries)} shards ({rec['rows']:,} sequences), {_usage_line(rec, est)}")


def _run_models(plan: dict, wdir: Path, step_name: str, index: int | None) -> None:
    """Wave 3 (card W-46): write and verify HMM library files."""
    t0 = time.monotonic()
    sorted_libs = sorted(plan["models"])
    libs = sorted_libs if index is None else [sorted_libs[index]]
    step_info = next((s for s in plan.get("model_steps", ()) if s["name"] == step_name),
                     {"name": step_name, "estimate_cpu_min": PART_START_CPU_MIN})
    if _model_step_done(wdir, step_info, libs) is not None:
        _log("its output is there already; nothing to do")
        return
    est = step_info["estimate_cpu_min"]
    tmp = wdir / f".{step_name}.tmp-{os.getpid()}-{os.urandom(4).hex()}"
    tmp.mkdir()
    try:
        raw_shards = _build_models(tmp, {lib: Path(plan["models"][lib]) for lib in libs})
        entries = []
        for sh in raw_shards:
            src_p = sh["path"]
            if sum(1 for _ in domains.iter_hmms(src_p)) != sh["n_seq"]:
                raise ValueError(f"{src_p}: model count differs from {sh['n_seq']}")
            dst_p = tmp / src_p.name
            os.rename(src_p, dst_p)
            entries.append({
                "file": dst_p.name,
                "path": f"models/{dst_p.name}",
                "target": "models",
                "sha256": ids.sha256_file(dst_p).hex(),
                "bytes": dst_p.stat().st_size,
                "n_seq": sh["n_seq"],
                "n_residues": sh["n_residues"],
            })
        shutil.rmtree(tmp / "models", ignore_errors=True)
        rec = {"name": step_name, "libraries": libs, "shards": entries, "estimate_cpu_min": est, **_usage(t0)}
        (tmp / DONE).write_text(json.dumps(rec, sort_keys=True, indent=1))
        dst = wdir / step_name
        shutil.rmtree(dst, ignore_errors=True)
        os.rename(tmp, dst)
    except BaseException as e:
        shutil.rmtree(tmp, ignore_errors=True)
        if isinstance(e, (Stopped, KeyboardInterrupt)):
            why = "SIGINT" if isinstance(e, KeyboardInterrupt) else f"a signal (exit {e.code})"
            _log(f"stopped by {why}; removed {tmp}")
        raise
    _log(f"done: {len(entries)} libraries, {_usage_line(rec, est)}")


def _finalize_problems(rf: ReleaseFiles, release: str, out: Path, manifest: dict, scratch: Path) -> list[str]:
    """Verify structural integrity and `_count_source` on `out` during Wave-4 `finalize` (shard/meta/model sha256 and
    record counts were already verified when staged in Wave 3; sizes and completeness are re-checked here)."""
    problems = []
    if manifest.get("release_id") != release:
        problems.append(f"{out}: a pack of release {manifest.get('release_id')}, not {release}")
    listed = {MANIFEST, VERIFIED}
    by_target: dict[str, list[dict]] = defaultdict(list)
    for entry in manifest["shards"] + manifest["meta"]:
        listed.add(entry["path"])
        p = out / entry["path"]
        if not p.exists():
            problems.append(f"{entry['path']}: listed but missing")
            continue
        if p.stat().st_size != entry["bytes"]:
            problems.append(f"{entry['path']}: {p.stat().st_size} bytes, manifest says {entry['bytes']}")
    for entry in manifest["shards"]:
        by_target[entry["target"]].append(entry)
    for p in sorted(x for x in out.rglob("*") if x.is_file()):
        if _rel(out, p) not in listed:
            problems.append(f"{_rel(out, p)}: on disk but not in the manifest")
    for target, shards in sorted(by_target.items()):
        info = manifest["targets"][target]
        if sum(s["n_seq"] for s in shards) != info["n_seq"]:
            problems.append(f"{target}: shard counts do not sum to the target's n_seq")
        if target == "models":
            continue
        expect = _count_source(rf, manifest, target, out, scratch)
        if expect is not None and expect != info["n_seq"]:
            problems.append(f"{target}: {info['n_seq']} sequences, its source has {expect}")
    return problems


def _run_finalize(plan: dict, wdir: Path) -> None:
    """Wave 4 (card W-46): hardlink staged targets into `.building-<tag>`, write `pack_manifest.json`, verify target
    counts via `_count_source`, write `pack_verified.json`, and atomically place `<packs>/release=<R>/<pack_id>`."""
    t0 = time.monotonic()
    root, release, packs = Path(plan["root"]), plan["release"], Path(plan["packs"])
    rf = ReleaseFiles.of(root, release, plan["release_manifest"])
    staged = {t: _staged_done(wdir, t) for t in ALL_SEQ_TARGETS}
    missing = [t for t, r in staged.items() if r is None]
    staged_models = _models_staged_done(wdir, plan["models"])
    if staged_models is None:
        missing.append("models")
    if missing:
        raise ValueError(f"staged targets missing in {wdir}: {', '.join(missing)}")
    est = plan.get("finalize_step", {}).get("estimate_cpu_min", PART_START_CPU_MIN)
    tag = f"{os.getpid()}-{os.urandom(4).hex()}"
    out, scratch = wdir / f".building-{tag}", wdir / f".scratch-{tag}"
    out.mkdir()
    try:
        scratch.mkdir()
        for t in ALL_SEQ_TARGETS:
            (out / t).mkdir(parents=True, exist_ok=True)
            for s in staged[t]["shards"]:
                os.link(wdir / "staged" / t / s["file"], out / s["path"])
            if t in REGION_TARGETS:
                m = staged[t]["meta"]
                os.link(wdir / "staged" / t / m["file"], out / m["path"])
        (out / "models").mkdir(parents=True, exist_ok=True)
        for s in staged_models["shards"]:
            os.link(wdir / "staged" / "models" / s["file"], out / s["path"])

        by_t = {
            "unique": staged["unique"]["shards"],
            "igr": staged["igr"]["shards"],
            "dark_orf": staged["dark_orf"]["shards"],
            "models": staged_models["shards"],
        }
        manifest = {
            **plan["head"],
            "targets": {
                t: {
                    "kind": TARGET_KIND.get(t, t),
                    "n_seq": sum(s["n_seq"] for s in sh),
                    "n_residues": sum(s["n_residues"] for s in sh),
                    "sources": plan["sources"][t],
                }
                for t, sh in by_t.items()
            },
            "shards": [
                {k: s[k] for k in ("target", "path", "sha256", "bytes", "n_seq", "n_residues")}
                for t in ("unique", "igr", "dark_orf", "models")
                for s in by_t[t]
            ],
            "meta": [
                {k: staged[t]["meta"][k] for k in ("target", "path", "sha256", "bytes")}
                for t in ("igr", "dark_orf")
            ],
        }
        data = json.dumps(manifest, sort_keys=True, indent=1).encode()
        (out / MANIFEST).write_bytes(data)
        pid = pack_id_of(data)
        _log(f"release {release}: verifying the pack (C-12)")
        problems = _finalize_problems(rf, release, out, manifest, scratch)
        if problems:
            raise ValueError(f"the pack built in {out} does not verify (C-12): {problems[:3]}")
        _write_record(out, pid, release, data)
        _log(f"release {release}: the pack verifies; record {VERIFIED} written")
        final = pack_dir(packs, release, pid)
        if final.exists():
            if not verify_dir(root, release, final, release_manifest=plan["release_manifest"], scratch=wdir):
                shutil.rmtree(out)
                _log(f"release {release}: pack {final.name} is there already and verifies; this build removed")
                _add_record(final, release)
                placed = False
            else:
                raise FileExistsError(f"{final}: a pack with this pack_id exists and does not verify; a pack is never "
                                      "overwritten: remove it, then build again")
        else:
            os.rename(out, final)
            placed = True
        rec = {"pack_id": final.name, "placed": placed, **_usage(t0)}
        _atomic_json(wdir / ASSEMBLED, rec)
    except BaseException as e:
        shutil.rmtree(out, ignore_errors=True)
        shutil.rmtree(scratch, ignore_errors=True)
        if isinstance(e, (Stopped, KeyboardInterrupt)):
            why = "SIGINT" if isinstance(e, KeyboardInterrupt) else f"a signal (exit {e.code})"
            _log(f"stopped by {why}; removed {out} and {scratch}; staged targets stay, and the next call runs finalize "
                 "again")
        raise
    shutil.rmtree(scratch, ignore_errors=True)
    if placed:
        _log(f"release {release}: pack {final.name} written: {len(manifest['shards']) + len(manifest['meta']) + 2} "
             f"files, {sum(s['bytes'] for s in manifest['shards'] + manifest['meta']):,} bytes in shards and meta")
    _log(f"done: {_usage_line(rec, est)}")


def _assemble(plan: dict, wdir: Path) -> None:
    """The last process when within budget (card W-35): every target's runs merged in part order into the shards and
    meta files, the models, the manifest; the pack verified, recorded and renamed into the pack directory."""
    t0 = time.monotonic()
    root, release, packs = Path(plan["root"]), plan["release"], Path(plan["packs"])
    rf = ReleaseFiles.of(root, release, plan["release_manifest"])
    by = {t: [p for p in plan["parts"] if p["target"] == t] for t in ("unique", *REGION_TARGETS)}
    recs = {p["name"]: _done(wdir, p) for ps in by.values() for p in ps}
    missing = [k for k, v in recs.items() if v is None]
    if missing:
        raise ValueError(f"parts without output in {wdir}: {', '.join(missing)}")
    shard_bytes = plan["head"]["rules"]["shard_text_bytes"]
    tag = f"{os.getpid()}-{os.urandom(4).hex()}"
    out, scratch = wdir / f".building-{tag}", wdir / f".scratch-{tag}"
    out.mkdir()

    def merged(target: str, schema: pa.Schema, key: Callable) -> Iterator[tuple]:
        ps = by[target]
        _log(f"{target}: merging {len(ps)} part runs, {sum(recs[p['name']]['rows'] for p in ps):,} rows")
        return heapq.merge(*(_read_run(wdir / p["name"] / RUN, schema) for p in ps), key=key)

    try:
        scratch.mkdir()
        _log(f"release {release}: building in {out} (scratch {scratch})")
        built = {
            "unique": _write_unique(merged("unique", _PROTEIN_SORT, itemgetter(0)), out, shard_bytes),
            "igr": _write_region_rows(merged("igr", _REGION_SORT, itemgetter(0, 1)), out, "igr", ".fna.zst",
                                      shard_bytes),
            "dark_orf": _write_region_rows(merged("dark_orf", _REGION_SORT, itemgetter(0, 1)), out, "dark_orf",
                                           ".faa.zst", shard_bytes),
            "models": _build_models(out, {lib: Path(p) for lib, p in plan["models"].items()}),
        }
        manifest, data = _write_manifest(out, plan["head"], plan["sources"], built)
        final, placed = _place(root, rf, release, out, manifest, data, scratch, packs, plan["release_manifest"], wdir)
        rec = {"pack_id": final.name, "placed": placed, **_usage(t0)}
        _atomic_json(wdir / ASSEMBLED, rec)
    except BaseException as e:
        shutil.rmtree(out, ignore_errors=True)
        shutil.rmtree(scratch, ignore_errors=True)
        if isinstance(e, (Stopped, KeyboardInterrupt)):
            why = "SIGINT" if isinstance(e, KeyboardInterrupt) else f"a signal (exit {e.code})"
            _log(f"stopped by {why}; removed {out} and {scratch}; the parts stay, and the next call runs this again")
        raise
    shutil.rmtree(scratch, ignore_errors=True)
    if placed:
        _log(f"release {release}: pack {final.name} written: {len(manifest['shards']) + len(manifest['meta']) + 2} "
             f"files, {sum(s['bytes'] for s in manifest['shards'] + manifest['meta']):,} bytes in shards and meta")
    _log(f"done: {_usage_line(rec, plan['assemble']['estimate_cpu_min'])}")


def main(argv: list[str] | None = None) -> int:
    """`python -m biobox.search.pack <action> --plan P ...`: the sub-processes `bio-box pack build --parts` launches
    (cards W-35, W-46). 0, or 128 + the signal that stopped it."""
    ap = argparse.ArgumentParser(prog="python -m biobox.search.pack",
                                 description="one process of `bio-box pack build --parts` (cards W-35, W-46)")
    ap.add_argument("action", choices=["part", "assemble", "merge", "meta", "write", "models", "finalize"])
    ap.add_argument("--plan", required=True, help="the plan the driver wrote, <work>/plan-of-<N>.json")
    ap.add_argument("--name", help="part / models: its name in the plan")
    ap.add_argument("--target", help="merge / meta / write: sequence target")
    ap.add_argument("--bucket", type=int, help="merge: bucket index 0..B-1")
    ap.add_argument("--group", type=int, help="write: shard group index 0..G-1")
    ap.add_argument("--index", type=int, help="models: library index when split")
    a = ap.parse_args(argv)
    if a.action == "part" and not a.name:
        ap.error("part needs --name")
    if a.action in ("merge", "meta", "write") and not a.target:
        ap.error(f"{a.action} needs --target")
    if a.action == "merge" and a.bucket is None:
        ap.error("merge needs --bucket")
    if a.action == "write" and a.group is None:
        ap.error("write needs --group")
    plan_path = Path(a.plan)
    wdir = plan_path.parent
    plan = json.loads(plan_path.read_text())
    if a.action == "part":
        who = a.name
    elif a.action == "merge":
        who = _merge_dir_name(a.target, a.bucket, plan["buckets"])
    elif a.action == "meta":
        who = f"meta-{a.target}"
    elif a.action == "write":
        wp = json.loads((wdir / f"write-plan-{a.target}.json").read_text())
        who = wp["groups"][a.group]["name"]
    elif a.action == "models":
        who = a.name or "models"
    else:
        who = a.action
    before = getattr(_WHO, "name", None)
    _WHO.name = f"pack part {who}"
    try:
        with _stop_on_signals():
            if a.action == "part":
                _run_part(plan, wdir, a.name)
            elif a.action == "assemble":
                _assemble(plan, wdir)
            elif a.action == "merge":
                _run_merge(plan, wdir, a.target, a.bucket)
            elif a.action == "meta":
                _run_meta(plan, wdir, a.target)
            elif a.action == "write":
                _run_write(plan, wdir, a.target, a.group)
            elif a.action == "models":
                _run_models(plan, wdir, who, a.index)
            else:
                _run_finalize(plan, wdir)
    except Stopped as e:
        return e.code
    except KeyboardInterrupt:
        return 130
    finally:
        if before is None:
            del _WHO.name
        else:
            _WHO.name = before
    return 0


if __name__ == "__main__":
    sys.exit(main())
