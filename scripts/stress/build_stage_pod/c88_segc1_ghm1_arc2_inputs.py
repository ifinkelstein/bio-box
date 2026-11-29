#!/usr/bin/env python3
"""Card C-88 (DEC-80, DEC-88): stage the next `tower`-landed extremophile and archaeal cohorts for `r26.11.6`:
`ARC2` (`ARC1` + `ASG2` + `AVGD` + `METHANOGEN_V`), `GHM1` (`GHM1_VHM1` + `WUS_HS1`), and `SEGC1` (`01.MAG.tar.xz`,
or `SEGC1A` + `SEGC1B` if net-new bases exceed 40 Gbp).

Streaming, bounded-memory (`VmHWM <= 12 GiB`) member census and staging:
  - Magic-byte member decompression (`gzip`, `bzip2`, `xz`, `none`; `zstd` and `rar` named and refused on stage).
  - Realm separation (`kind="prokaryote"` with genetic codes `11, 4, 25` screened via `pyrodigal` vs `kind="virus"`
    `vOTU` and `kind="plasmid"`).
  - Exact `contig_uid` prefix ownership against all 56 prior stages (`S1..SPX1`, `V2..GART2`, `GRARE1..GBRMGD`) via a
    reusable bounded-memory DuckDB/Parquet index (`build_owners_index`), plus `--later` cohorts within `r26.11.6`.
  - `DEC-27` internal exact-genome repeat deduplication and within-stage `(is_circular, kind, genetic_code)` conflict
    guards so every staged cohort passes `s2_check_inputs.py` with `problems: []`.
  - Strict `>= 64 MiB` (`67,108,864` B) `/stor` placement rule (`AGENTS.md` §7.3): smaller staged FASTAs and metadata
    stay under `/tmp/if2453/c88/meta/<STAGE>/`.
"""

from __future__ import annotations

import argparse
import bz2
import csv
import gzip
import io
import json
import lzma
import os
import re
import shutil
import subprocess
import sys
import tarfile
import zipfile
import zlib
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from blake3 import blake3

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

import a29_r26_11_5_chain as a29  # noqa: E402
import c39_ani  # noqa: E402
import c58_sags_symbionts_niche as c58  # noqa: E402
import c77_sag2_inputs as c77  # noqa: E402
import c81_gwv1_sag3_wet1 as c81  # noqa: E402
import c83_coral_inputs as c83  # noqa: E402
import make_inputs  # noqa: E402
import r232_index  # noqa: E402
from biobox import fasta, ids  # noqa: E402
from biobox.l0seq import bgzf  # noqa: E402

Refused = make_inputs.Refused

PIECE = 1 << 20
BLOCK = 4 << 20
MAX_LINE = 256 << 20
MIN_STOR_BYTES = 1 << 26  # 64 MiB (AGENTS.md §7.3)
MAX_SEGC1_NEW_BASES = 38_000_000_000  # <= 38 Gbp net new per SEGC1A / SEGC1B tranche
ANNOTATED_MAX_NEW_BASES = 1_500_000_000
TASKS_PER_CHILD = 250  # recycled workers stay well below 280 CPU-minutes
PARQUET_FLUSH = 200_000

MAGIC = (
    (b"\x1f\x8b", "gzip"),
    (b"BZh", "bzip2"),
    (b"\xfd7zXZ\x00", "xz"),
    (b"\x28\xb5\x2f\xfd", "zstd"),
    (b"Rar!\x1a\x07\x01\x00", "rar"),
    (b"Rar!\x1a\x07\x00", "rar"),
)
ZIP_MAGICS = (b"PK\x03\x04", b"PK\x05\x06", b"PK\x07\x08")
TAR_SUFFIXES = (".tar", ".tar.gz", ".tgz", ".tar.bz2", ".tbz2", ".tar.xz", ".txz")
ACGTN = b"ACGTUNacgtun"
IUPAC = b"ACGTURYSWKMBDHVNacgturyswkmbdhvn"
GAPS = b"-."
CRLF = b"\r\n"
SHOW = 200
SUFFIXES = (
    ".gz", ".bz2", ".xz", ".zst",
    ".fasta", ".fna", ".fa", ".fas", ".ffn", ".faa", ".fsa", ".seq", ".gbk", ".gbff", ".txt",
)
INSDC_ACC_RE = re.compile(r"(GC[AF]_\d{9})(?:\.\d+)?")

CENSUS_HEAD = [
    "member", "tar_bytes", "compression", "kind", "records", "bases", "acgtn_bases",
    "gap_bytes", "other_bytes", "headers_not_utf8", "empty_records", "min_record",
    "max_record", "first_header", "stem",
]
LEAVE_REASON = {
    "protein": "protein FASTA (not nucleotide genome sequence)",
    "dna_with_gaps": "sequence alignment with gap bytes (not genome sequence; DEC-84 (1))",
    "dna_with_other_bytes": "FASTA holding non-IUPAC bytes (refused by ingest; DEC-84 (1))",
    "gbk": "GenBank annotation / antiSMASH BGC sub-slice (not whole-genome FASTA)",
    "text": "metadata table, script, or text file (not sequence)",
    "binary": "binary / macOS AppleDouble resource fork (not sequence)",
    "empty": "empty member (0 bytes)",
    "tar": "nested archive (not genome FASTA)",
    "zstd": "zstd-compressed member (not read)",
    "rar": "RAR archive (not genome FASTA)",
}
STATUS_HEAD = [
    "genome", "source_group", "kind", "assembly_quality", "accession", "r232_status",
    "in_gtdb_r232", "is_gtdb_representative", "gtdb_representative", "gtdb_species",
    "in_globdb_r232", "globdb_r232_id", "taxonomy", "completeness", "contamination",
    "contigs", "bp",
]


# ==================================================================================================================
# 1. Magic-byte streaming reader & archive/file census
# ==================================================================================================================

class _Raw(io.RawIOBase):
    def __init__(self, fh):
        self._fh = fh

    def readable(self) -> bool:
        return True

    def readinto(self, b) -> int:
        data = self._fh.read(len(b))
        n = len(data)
        b[:n] = data
        return n


def compression_of(head: bytes) -> str:
    for magic, name in MAGIC:
        if head.startswith(magic):
            return name
    return "none"


def open_member(fh) -> tuple[str, io.BufferedIOBase | None]:
    """Return `(compression, decompressed_stream)` from magic bytes; stream is `None` for `zstd` and `rar`."""
    buf = fh if isinstance(fh, io.BufferedReader) else io.BufferedReader(_Raw(fh), buffer_size=PIECE)
    comp = compression_of(buf.peek(8)[:8])
    if comp == "gzip":
        return comp, gzip.GzipFile(fileobj=buf, mode="rb")
    if comp == "bzip2":
        return comp, bz2.BZ2File(buf, mode="rb")
    if comp == "xz":
        return comp, lzma.LZMAFile(buf, mode="rb")
    if comp in ("zstd", "rar"):
        return comp, None
    return comp, buf


def stem_of(member: str) -> str:
    name = member.rsplit("/", 1)[-1]
    changed = True
    while changed:
        changed = False
        for s in SUFFIXES:
            if name.lower().endswith(s) and len(name) > len(s):
                name = name[: -len(s)]
                changed = True
    return name


def parse_fasta(fh, on_header, on_seq) -> None:
    """Block FASTA reader matching `biobox.fasta.iter_records` without line-by-line Python overhead."""
    carry = b""
    while True:
        block = fh.read(BLOCK)
        if not block:
            break
        t = carry + block if carry else block
        cut = t.rfind(b"\n") + 1
        if cut == 0:
            carry = t
            if len(carry) > MAX_LINE:
                raise Refused(f"a line of more than {MAX_LINE} bytes")
            continue
        carry = t[cut:]
        _lines(t[:cut] if cut < len(t) else t, on_header, on_seq)
    if carry:
        _lines(carry + b"\n", on_header, on_seq)


def _lines(t: bytes, on_header, on_seq) -> None:
    i, n = 0, len(t)
    while i < n:
        if t[i] == 0x3E:  # '>'
            e = t.find(b"\n", i)
            on_header(t[i + 1 : e].rstrip(b"\r"))
            i = e + 1
            continue
        j = t.find(b"\n>", i)
        if j == -1:
            on_seq(t[i:].translate(None, CRLF))
            return
        on_seq(t[i : j + 1].translate(None, CRLF))
        i = j + 1


class _Census:
    def __init__(self, *, hash_records: bool = False) -> None:
        self.records = self.bases = self.acgtn = self.gaps = self.other = 0
        self.not_utf8 = self.empty = self.before = 0
        self.min_len: int | None = None
        self.max_len = 0
        self.first_header = ""
        self.cur: int | None = None
        self._hash_records = hash_records
        self._hasher = None
        self.rec_uids: list[tuple[int, bytes, int]] = []

    def header(self, h: bytes) -> None:
        self._close()
        self.records += 1
        try:
            h.decode("utf-8")
        except UnicodeDecodeError:
            self.not_utf8 += 1
        if self.records == 1:
            self.first_header = h.decode("utf-8", "backslashreplace")[:SHOW]
        self.cur = 0
        if self._hash_records:
            self._hasher = blake3()

    def seq(self, s: bytes) -> None:
        if self.cur is None:
            if s.strip():
                self.before += 1
            return
        n = len(s)
        self.cur += n
        self.bases += n
        self.acgtn += n - len(s.translate(None, ACGTN))
        self.gaps += s.count(b"-") + s.count(b".")
        self.other += len(s.translate(None, IUPAC + GAPS))
        if self._hasher is not None:
            self._hasher.update(s.upper())

    def _close(self) -> None:
        if self.cur is None:
            return
        if self.cur == 0:
            self.empty += 1
        elif self._hasher is not None:
            self.rec_uids.append((self.records - 1, self._hasher.digest(length=16), self.cur))
        self.min_len = self.cur if self.min_len is None else min(self.min_len, self.cur)
        self.max_len = max(self.max_len, self.cur)
        self.cur = None
        self._hasher = None

    def finish(self) -> None:
        self._close()


class _Count(io.RawIOBase):
    def __init__(self, fh):
        self._fh = fh
        self.n = 0
        self.head = b""

    def readable(self) -> bool:
        return True

    def readinto(self, b) -> int:
        data = self._fh.read(len(b))
        k = len(data)
        b[:k] = data
        if len(self.head) < 65536:
            self.head += data[: 65536 - len(self.head)]
        self.n += k
        return k


def kind_of(sc: _Census | None, head: bytes, nbytes: int, member_name: str = "") -> str:
    if nbytes == 0:
        return "empty"
    if sc is not None and sc.records > 0 and sc.before == 0:
        if sc.bases and sc.acgtn < 0.5 * sc.bases:
            return "protein"
        if sc.gaps:
            return "dna_with_gaps"
        if sc.other:
            return "dna_with_other_bytes"
        return "dna"
    if len(head) >= 262 and head[257:262] == b"ustar":
        return "tar"
    stripped = head.lstrip()
    if stripped.startswith(b"LOCUS ") or (
        member_name.lower().endswith((".gbk", ".gbff", ".gb")) and b"ORIGIN" in head
    ):
        return "gbk"
    if b"\x00" in head:
        return "binary"
    try:
        head.decode("utf-8")
        return "text"
    except UnicodeDecodeError:
        try:
            head[:-4].decode("utf-8")
            return "text"
        except UnicodeDecodeError:
            return "binary"


def scan_member(fh, *, member_name: str = "", hash_records: bool = False) -> tuple[dict, list[tuple[int, bytes, int]]]:
    comp, stream = open_member(fh)
    if stream is None:
        return (
            {
                "compression": comp, "kind": comp, "records": 0, "bases": 0, "acgtn_bases": 0,
                "gap_bytes": 0, "other_bytes": 0, "headers_not_utf8": 0, "empty_records": 0,
                "min_record": "", "max_record": "", "first_header": "",
            },
            [],
        )
    counted = _Count(stream)
    buf = io.BufferedReader(counted, buffer_size=PIECE)
    sc = None
    if buf.peek(PIECE).lstrip()[:1] == b">":
        sc = _Census(hash_records=hash_records)
        parse_fasta(buf, sc.header, sc.seq)
        sc.finish()
    while buf.read(BLOCK):
        pass
    kind = kind_of(sc, counted.head, counted.n, member_name=member_name)
    if sc is None or kind not in ("dna", "dna_with_gaps", "dna_with_other_bytes", "protein"):
        return (
            {
                "compression": comp, "kind": kind, "records": 0, "bases": 0, "acgtn_bases": 0,
                "gap_bytes": 0, "other_bytes": 0, "headers_not_utf8": 0, "empty_records": 0,
                "min_record": "", "max_record": "", "first_header": "",
            },
            [],
        )
    rec_uids = sc.rec_uids if (hash_records and kind == "dna" and sc.empty == 0 and sc.not_utf8 == 0) else []
    return (
        {
            "compression": comp,
            "kind": kind,
            "records": sc.records,
            "bases": sc.bases,
            "acgtn_bases": sc.acgtn,
            "gap_bytes": sc.gaps,
            "other_bytes": sc.other,
            "headers_not_utf8": sc.not_utf8,
            "empty_records": sc.empty,
            "min_record": sc.min_len if sc.min_len is not None else "",
            "max_record": sc.max_len,
            "first_header": sc.first_header.replace("\t", " "),
        },
        rec_uids,
    )


def iter_tar(tar_path: Path):
    try:
        with tarfile.open(tar_path, "r|*") as tf:
            for m in tf:
                yield m.name, m.size, m.isdir(), (tf.extractfile(m) if m.isfile() else None), m.type
    except (tarfile.TarError, OSError, EOFError, zlib.error, lzma.LZMAError) as exc:
        raise Refused(f"{tar_path}: not a readable archive: {exc}") from exc


def iter_zip(zip_path: Path):
    try:
        with zipfile.ZipFile(zip_path, "r") as zf:
            for info in zf.infolist():
                if info.is_dir():
                    yield info.filename, 0, True, None, "dir"
                else:
                    with zf.open(info, "r") as fh:
                        yield info.filename, info.file_size, False, fh, "file"
    except (zipfile.BadZipFile, OSError, EOFError, zlib.error) as exc:
        raise Refused(f"{zip_path}: not a readable zip archive: {exc}") from exc


def _detect_container(path: Path) -> str:
    """Classify outer file as `zip`, `tar`, or `single` by magic bytes + decompressed tar header check."""
    if not path.is_file():
        raise Refused(f"{path}: not a readable file (missing)")
    try:
        with open(path, "rb") as fh:
            raw_head = fh.read(8)
    except OSError as exc:
        raise Refused(f"{path}: not a readable file: {exc}") from exc
    if raw_head[:4] in ZIP_MAGICS:
        return "zip"
    low = path.name.lower()
    is_tar_named = any(low.endswith(s) for s in TAR_SUFFIXES)
    try:
        with open(path, "rb") as fh:
            comp, stream = open_member(fh)
            if stream is None:
                return "single"
            peek = stream.read(512)
    except (OSError, EOFError, zlib.error, lzma.LZMAError) as exc:
        raise Refused(f"{path}: not a readable archive or stream: {exc}") from exc
    if len(peek) >= 262 and peek[257:262] == b"ustar":
        return "tar"
    if is_tar_named:
        if len(peek) == 512 and peek == b"\x00" * 512:
            return "tar"
        raise Refused(f"{path}: named as tar archive but lacks ustar header (not a readable archive)")
    return "single"


def iter_input_entries(path: Path):
    mode = _detect_container(path)
    if mode == "zip":
        yield from iter_zip(path)
    elif mode == "tar":
        yield from iter_tar(path)
    else:
        with open(path, "rb") as fh:
            yield path.name, path.stat().st_size, False, fh, "file"


def census(path: Path, out_tsv: Path, *, records_parquet: Path | None = None) -> dict:
    """Stream-census a `.tar.xz`, `.tar.gz`, `.tar`, `.zip`, or standalone FASTA; optionally write DNA `contig_uid`s."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    path, out_tsv = Path(path), Path(out_tsv)
    tmp_tsv = out_tsv.with_name(f".{out_tsv.name}.partial.{os.getpid()}")
    tmp_pq = (
        Path(records_parquet).with_name(f".{Path(records_parquet).name}.partial.{os.getpid()}")
        if records_parquet is not None
        else None
    )
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    if records_parquet is not None:
        Path(records_parquet).parent.mkdir(parents=True, exist_ok=True)

    pq_schema = pa.schema(
        [
            ("member", pa.string()),
            ("record_ordinal", pa.int32()),
            ("contig_uid", pa.binary(16)),
            ("length", pa.int64()),
        ]
    )
    pq_writer = None
    pq_buf: list[tuple[str, int, bytes, int]] = []

    def flush_pq() -> None:
        nonlocal pq_writer
        if not pq_buf or tmp_pq is None:
            return
        if pq_writer is None:
            pq_writer = pq.ParquetWriter(tmp_pq, pq_schema, compression="zstd")
        pq_writer.write_table(
            pa.table(
                {
                    "member": pa.array([x[0] for x in pq_buf], type=pa.string()),
                    "record_ordinal": pa.array([x[1] for x in pq_buf], type=pa.int32()),
                    "contig_uid": pa.array([x[2] for x in pq_buf], type=pa.binary(16)),
                    "length": pa.array([x[3] for x in pq_buf], type=pa.int64()),
                },
                schema=pq_schema,
            )
        )
        pq_buf.clear()

    dirs, others = 0, Counter()
    by_kind: dict[str, dict[str, int]] = {}
    by_comp: Counter = Counter()
    n = 0
    try:
        with open(tmp_tsv, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(CENSUS_HEAD)
            for name, size, is_dir, stream, entry_type in iter_input_entries(path):
                if is_dir:
                    dirs += 1
                    continue
                if stream is None:
                    key = entry_type.decode("ascii", "replace") if isinstance(entry_type, bytes) else str(entry_type)
                    others[key] += 1
                    continue
                try:
                    row, rec_uids = scan_member(
                        stream, member_name=name, hash_records=(records_parquet is not None)
                    )
                except (OSError, EOFError, zlib.error, lzma.LZMAError) as exc:
                    raise Refused(f"{path}: member {name} could not be read: {exc}") from exc
                n += 1
                by_comp[row["compression"]] += 1
                k = by_kind.setdefault(row["kind"], {"members": 0, "records": 0, "bases": 0})
                k["members"] += 1
                k["records"] += row["records"]
                k["bases"] += row["bases"]
                w.writerow([name, size, *(row[c] for c in CENSUS_HEAD[2:-1]), stem_of(name)])
                if records_parquet is not None and rec_uids:
                    for ord_k, cu, ln in rec_uids:
                        pq_buf.append((name, ord_k, cu, ln))
                    if len(pq_buf) >= PARQUET_FLUSH:
                        flush_pq()
            if records_parquet is not None:
                if pq_buf:
                    flush_pq()
                elif pq_writer is None:
                    pq_writer = pq.ParquetWriter(tmp_pq, pq_schema, compression="zstd")
                    pq_writer.write_table(pa.Table.from_pylist([], schema=pq_schema))
                if pq_writer is not None:
                    pq_writer.close()
                    pq_writer = None
    except BaseException:
        if pq_writer is not None:
            pq_writer.close()
        tmp_tsv.unlink(missing_ok=True)
        if tmp_pq is not None:
            tmp_pq.unlink(missing_ok=True)
        raise

    os.replace(tmp_tsv, out_tsv)
    if tmp_pq is not None and records_parquet is not None:
        os.replace(tmp_pq, records_parquet)
    return {
        "archive": str(path),
        "members": n,
        "directories": dirs,
        "other_entries": dict(sorted(others.items())),
        "by_kind": dict(sorted(by_kind.items())),
        "by_compression": dict(sorted(by_comp.items())),
    }


def read_records(stream, name: str) -> list[tuple[str, bytes]]:
    return c83.read_records(stream, name)


# ==================================================================================================================
# 2. 56-stage prefix ownership index (`S1..GBRMGD`) and fast DuckDB lookup
# ==================================================================================================================

def _sql(s: Path | str) -> str:
    return "'" + str(s).replace("'", "''") + "'"


def default_56_stage_dirs(inputs_home: Path = Path("/tmp/if2453/s2/inputs")) -> list[tuple[str, Path]]:
    out = [(st, Path(inputs_home) / st) for st in a29.R26_11_4_CHAIN]
    out.extend((st, Path(a29.STAGING_DIRS[st])) for st in a29.R26_11_5_CHAIN)
    return out


def build_owners_index(
    *,
    root: Path | None,
    root_stages: tuple[str, ...] | list[str] = a29.ROOT_STAGES,
    stage_dirs: list[tuple[str, Path]],
    out_parquet: Path,
    work: Path,
    threads: int = 2,
    memory_limit: str = "8GB",
) -> dict:
    """Materialize first-owner `(contig_uid BLOB(16), owner VARCHAR)` over root stages + `stage_dirs` in build order."""
    import duckdb
    from biobox import io as bio_io
    from biobox.l0seq.store import INDEX_DIR

    out_parquet, work = Path(out_parquet), Path(work)
    out_parquet.parent.mkdir(parents=True, exist_ok=True)
    duck_dir = work / f"duck_owners_{os.getpid()}"
    shutil.rmtree(duck_dir, ignore_errors=True)
    duck_dir.mkdir(parents=True, exist_ok=True)
    tmp_pq = out_parquet.with_name(f".{out_parquet.name}.partial.{os.getpid()}")

    con = duckdb.connect(
        config={
            "threads": int(threads),
            "memory_limit": memory_limit,
            "temp_directory": str(duck_dir),
            "preserve_insertion_order": False,
        }
    )
    try:
        con.execute("CREATE TEMP TABLE owners (contig_uid BLOB, owner VARCHAR)")
        if root is not None and root_stages:
            base = Path(root) / INDEX_DIR
            for st in root_stages:
                part_dir = base / f"stage={st}"
                files = bio_io.part_files(part_dir) if part_dir.is_dir() else []
                if not files:
                    raise Refused(f"root {root} has no contig_index files for stage {st}")
                lit = "[" + ", ".join(_sql(f) for f in files) + "]"
                con.execute(
                    "CREATE OR REPLACE TEMP TABLE cur_r AS "
                    f"SELECT DISTINCT contig_uid FROM read_parquet({lit}, hive_partitioning=false) "
                    "WHERE is_default_variant"
                )
                con.execute(
                    f"INSERT INTO owners SELECT contig_uid, {_sql(st)} FROM cur_r ANTI JOIN owners USING (contig_uid)"
                )
        for st, d in stage_dirs:
            gj = Path(d) / "genomes.json"
            if not gj.is_file():
                raise Refused(f"stage {st}: missing genomes.json at {gj}")
            con.execute(
                "CREATE OR REPLACE TEMP TABLE cur_g AS SELECT DISTINCT from_hex(u) AS contig_uid FROM "
                f"(SELECT unnest(contig_uids) AS u FROM read_json({_sql(gj)}, format='array', "
                "columns={'contig_uids': 'VARCHAR[]'}, maximum_object_size=1073741824))"
            )
            con.execute(
                f"INSERT INTO owners SELECT contig_uid, {_sql(st)} FROM cur_g ANTI JOIN owners USING (contig_uid)"
            )
        n_own, = con.execute("SELECT count(*) FROM owners").fetchone()
        con.execute(
            f"COPY (SELECT contig_uid, owner FROM owners ORDER BY contig_uid) "
            f"TO {_sql(tmp_pq)} (FORMAT PARQUET, COMPRESSION ZSTD)"
        )
        os.replace(tmp_pq, out_parquet)
        return {
            "out_parquet": str(out_parquet),
            "owned_contigs": int(n_own),
            "root_stages": list(root_stages) if root is not None else [],
            "stage_dirs": [s for s, _ in stage_dirs],
        }
    except BaseException:
        tmp_pq.unlink(missing_ok=True)
        raise
    finally:
        con.close()
        shutil.rmtree(duck_dir, ignore_errors=True)


def query_owners_and_later(
    uids_source_parquet: Path,
    owners_parquet: Path | None,
    later_inputs: dict[str, Path] | None,
    work: Path,
    *,
    threads: int = 2,
    memory_limit: str = "6GB",
) -> tuple[dict[bytes, str], dict[bytes, str]]:
    """Return `(owners, later)` dicts mapping 16-byte `contig_uid` -> first owner stage for UIDs in `uids_source_parquet`."""
    import duckdb

    if (owners_parquet is None or not Path(owners_parquet).is_file()) and not later_inputs:
        return {}, {}
    c81._check_later(later_inputs or {})
    duck_dir = Path(work) / f"duck_lookup_{os.getpid()}"
    shutil.rmtree(duck_dir, ignore_errors=True)
    duck_dir.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect(
        config={
            "threads": int(threads),
            "memory_limit": memory_limit,
            "temp_directory": str(duck_dir),
            "preserve_insertion_order": False,
        }
    )
    try:
        con.execute(
            f"CREATE TEMP TABLE q AS SELECT DISTINCT contig_uid FROM read_parquet({_sql(uids_source_parquet)})"
        )
        owners: dict[bytes, str] = {}
        if owners_parquet is not None and Path(owners_parquet).is_file():
            rows = con.execute(
                f"SELECT o.contig_uid, o.owner FROM read_parquet({_sql(owners_parquet)}) o "
                "SEMI JOIN q USING (contig_uid)"
            ).fetchall()
            owners = {bytes(cu): st for cu, st in rows}
        later: dict[bytes, str] = {}
        for st, d in (later_inputs or {}).items():
            gj = Path(d) / "genomes.json"
            rows = con.execute(
                "SELECT DISTINCT g.contig_uid FROM ("
                "SELECT from_hex(unnest(contig_uids)) AS contig_uid FROM "
                f"read_json({_sql(gj)}, format='array', columns={{'contig_uids': 'VARCHAR[]'}}, "
                "maximum_object_size=1073741824)) g SEMI JOIN q USING (contig_uid)"
            ).fetchall()
            for (cu,) in rows:
                b = bytes(cu)
                if b not in owners and b not in later:
                    later[b] = st
        return owners, later
    finally:
        con.close()
        shutil.rmtree(duck_dir, ignore_errors=True)


def _write_distinct_uids_parquet(uids: set[bytes], out_pq: Path) -> None:
    import pyarrow as pa
    import pyarrow.parquet as pq

    schema = pa.schema([("contig_uid", pa.binary(16))])
    out_pq.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.table({"contig_uid": pa.array(sorted(uids), type=pa.binary(16))}, schema=schema), out_pq)


# ==================================================================================================================
# 3. Metadata readers (.xlsx & .tsv), accession extraction, and parallel-capable BGZF writer
# ==================================================================================================================

def _norm_col(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", s.strip().lower()).strip("_")


def _match_col_idx(norm_hdr: list[str], exact: tuple[str, ...], prefixes: tuple[str, ...] = ()) -> int | None:
    for c in exact:
        if c in norm_hdr:
            return norm_hdr.index(c)
    for p in prefixes:
        for i, h in enumerate(norm_hdr):
            if h.startswith(p):
                return i
    return None


def read_mag_xlsx(xlsx_path: Path | None) -> dict[str, dict]:
    """Read genome metadata from any sheet of an `.xlsx` that carries a genome ID column + taxonomy/CheckM columns."""
    if xlsx_path is None or not Path(xlsx_path).is_file():
        return {}
    sheets = c81.read_xlsx(Path(xlsx_path))
    id_candidates = ("genome_id", "genomeid", "genome", "mag_id", "mag", "bin_id", "bin", "user_genome", "assembly", "id", "name")
    id_prefixes = ("genomeid_", "genome_id_", "mag_id_")
    tax_candidates = ("gtdb_taxonomy", "gtdb_classification", "raw_gtdb_taxonomy", "classification", "taxonomy", "lineage")
    comp_candidates = ("completeness", "completeness_pct", "checkm_completeness", "checkm2_completeness")
    cont_candidates = ("contamination", "contamination_pct", "checkm_contamination", "checkm2_contamination")
    acc_candidates = ("genbank_accession", "ncbi_accession", "assembly_accession", "assembly_id", "accession", "insdc_accession")
    otu_prefixes = ("ghm_otu_id", "drep_otu_id", "otu_id")

    out: dict[str, dict] = {}
    for rows in sheets.values():
        if not rows:
            continue
        hdr_idx = None
        norm_hdr: list[str] = []
        for idx, r in enumerate(rows[:10]):
            nh = [_norm_col(c) for c in r]
            if _match_col_idx(nh, id_candidates, id_prefixes) is not None and (
                _match_col_idx(nh, tax_candidates) is not None or _match_col_idx(nh, comp_candidates) is not None
            ):
                hdr_idx = idx
                norm_hdr = nh
                break
        if hdr_idx is None:
            continue
        i_id = _match_col_idx(norm_hdr, id_candidates, id_prefixes)
        assert i_id is not None
        i_tax = _match_col_idx(norm_hdr, tax_candidates)
        i_comp = _match_col_idx(norm_hdr, comp_candidates)
        i_cont = _match_col_idx(norm_hdr, cont_candidates)
        i_acc = _match_col_idx(norm_hdr, acc_candidates)
        i_otu = _match_col_idx(norm_hdr, (), otu_prefixes)
        for r in rows[hdr_idx + 1 :]:
            raw_gid = c81._cell(r, i_id)
            if not raw_gid:
                continue
            is_rep = raw_gid.startswith("*") or raw_gid.endswith("*")
            gid = raw_gid.strip("*").strip()
            if not gid:
                continue
            key = stem_of(gid)
            tax_val = c81._cell(r, i_tax) if i_tax is not None else ""
            if tax_val in ("NA", "N/A"):
                tax_val = ""
            entry = {
                "taxonomy": tax_val,
                "completeness": c81._cell(r, i_comp) if i_comp is not None else "",
                "contamination": c81._cell(r, i_cont) if i_cont is not None else "",
                "accession": c81._cell(r, i_acc) if i_acc is not None else "",
                "is_otu_rep": is_rep,
                "otu_id": c81._cell(r, i_otu) if i_otu is not None else "",
            }
            out.setdefault(gid, entry)
            out.setdefault(key, entry)
    return out


def read_wus_tsv(tsv_path: Path | None) -> dict[str, dict]:
    if tsv_path is None or not Path(tsv_path).is_file():
        return {}
    out: dict[str, dict] = {}
    with open(tsv_path, encoding="utf-8", newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        norm = {_norm_col(c): c for c in (rd.fieldnames or [])}
        c_id = norm.get("mag") or norm.get("genome") or norm.get("genome_id")
        if not c_id:
            raise Refused(f"{tsv_path}: missing MAG column")
        c_tax = norm.get("raw_gtdb_taxonomy") or norm.get("gtdb_taxonomy") or norm.get("classification")
        c_comp = norm.get("completeness")
        c_cont = norm.get("contamination")
        c_acc = norm.get("genbank_accession") or norm.get("accession")
        c_bs = norm.get("biosample")
        for r in rd:
            gid = (r.get(c_id) or "").strip()
            if not gid:
                continue
            out[gid] = {
                "taxonomy": (r.get(c_tax) or "").strip() if c_tax else "",
                "completeness": (r.get(c_comp) or "").strip() if c_comp else "",
                "contamination": (r.get(c_cont) or "").strip() if c_cont else "",
                "accession": (r.get(c_acc) or "").strip() if c_acc else "",
                "biosample": (r.get(c_bs) or "").strip() if c_bs else "",
            }
    return out


def extract_insdc_accession(*texts: str) -> str:
    for t in texts:
        if not t:
            continue
        m = INSDC_ACC_RE.search(t)
        if m:
            return m.group(1)
    return ""


def lookup_r232_map(index_dir: Path | None, accessions: set[str]) -> dict[str, dict]:
    if index_dir is None or not accessions:
        return {}
    index_dir = Path(index_dir)
    if not (index_dir / "gtdb_r232.parquet").is_file() or not (index_dir / "globdb_r232.parquet").is_file():
        raise Refused(f"{index_dir}: missing gtdb_r232.parquet or globdb_r232.parquet")
    return {x["accession"]: x for x in r232_index.lookup(index_dir, sorted(accessions))}


def format_status_row(
    genome: str,
    source_group: str,
    kind: str,
    quality: str,
    acc: str,
    look: dict[str, dict],
    taxonomy: str,
    completeness: str,
    contamination: str,
    n_contigs: int,
    bp: int,
) -> tuple:
    x = look.get(r232_index.nover(acc)) if acc else None
    if not acc:
        st = "not_visible"
    elif x is None:
        st = "not_in_r232"
    elif x["in_gtdb_r232"] and x["in_globdb_r232"]:
        st = "in_gtdb_and_globdb_r232"
    elif x["in_gtdb_r232"]:
        st = "in_gtdb_r232"
    elif x["in_globdb_r232"]:
        st = "in_globdb_r232"
    else:
        st = "not_in_r232"
    yn = lambda v: "yes" if v else "no"
    return (
        genome,
        source_group,
        kind,
        quality,
        acc,
        st,
        yn(bool(x and x["in_gtdb_r232"])) if acc else "",
        str(x["is_representative"]) if (x and x["in_gtdb_r232"]) else "",
        (x["representative"] or "") if x else "",
        (x["species"] or "") if x else "",
        yn(bool(x and x["in_globdb_r232"])) if acc else "",
        (x["globdb_r232_id"] or "") if x else "",
        taxonomy,
        completeness,
        contamination,
        n_contigs,
        bp,
    )


def _compress_bgzf_slices(slices: list[bytes]) -> bytes:
    return b"".join(bgzf._block(s, 6) for s in slices)


class ParallelBgzfWriter:
    """Bit-for-bit identical to `c77.BgzfWriter` (`bgzf._block(..., 6)` on exact 65,280-byte slices + EOF block),
    offloading batches of 32 blocks (~2 MiB) to a `ProcessPoolExecutor` when `pool` is given."""

    BATCH_BLOCKS = 32

    def __init__(self, path: Path, pool: ProcessPoolExecutor | None = None, max_pending: int = 8):
        self.fh = open(path, "wb", buffering=1 << 22)
        self.buf = bytearray()
        self.pool = pool
        self.max_pending = max_pending
        self._slices: list[bytes] = []
        self._futs: list = []

    def _submit_slices(self) -> None:
        if not self._slices:
            return
        batch = self._slices
        self._slices = []
        if self.pool is None:
            self.fh.write(_compress_bgzf_slices(batch))
            return
        self._futs.append(self.pool.submit(_compress_bgzf_slices, batch))
        while len(self._futs) >= self.max_pending:
            self.fh.write(self._futs.pop(0).result())

    def write(self, data: bytes) -> None:
        self.buf += data
        while len(self.buf) >= bgzf.BLOCK_DATA:
            self._slices.append(bytes(self.buf[: bgzf.BLOCK_DATA]))
            del self.buf[: bgzf.BLOCK_DATA]
            if len(self._slices) >= self.BATCH_BLOCKS:
                self._submit_slices()

    def close(self) -> None:
        try:
            if self.buf:
                self._slices.append(bytes(self.buf))
                self.buf.clear()
            self._submit_slices()
            while self._futs:
                self.fh.write(self._futs.pop(0).result())
            self.fh.write(bgzf.EOF_BLOCK)
        finally:
            self.fh.close()


# ==================================================================================================================
# 4. Shared multi-object stage writer with `64 MiB` `/stor` rule & realm conflict guard
# ==================================================================================================================

def resolve_within_stage_code_conflicts(
    ordered_gids: list[str],
    genome_contigs: dict[str, tuple[bytes, list[int]]],
    gc_results: dict[str, dict],
) -> tuple[dict[str, int], dict[str, bytes], list[dict]]:
    """Unify `genetic_code` across transitive connected components of genomes sharing any `contig_uid` via Union-Find,
    assigning each component the initial code of its smallest `(genome_uid, gid)` member (DEC-27)."""
    genome_uids: dict[str, bytes] = {}
    raw_code: dict[str, int] = {}
    for gid in ordered_gids:
        cu_raw, _ = genome_contigs[gid]
        uids = [cu_raw[i : i + 16] for i in range(0, len(cu_raw), 16)]
        genome_uids[gid] = ids.genome_uid(list(dict.fromkeys(uids)))
        raw_code[gid] = int(gc_results[gid]["genetic_code"])

    parent = {gid: gid for gid in ordered_gids}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: str, b: str) -> None:
        ra, rb = find(a), find(b)
        if ra == rb:
            return
        if (genome_uids[ra], ra) <= (genome_uids[rb], rb):
            parent[rb] = ra
        else:
            parent[ra] = rb

    first_for_cu: dict[bytes, str] = {}
    for gid in sorted(ordered_gids, key=lambda x: (genome_uids[x], x)):
        cu_raw, _ = genome_contigs[gid]
        for i in range(0, len(cu_raw), 16):
            cu = cu_raw[i : i + 16]
            prev = first_for_cu.get(cu)
            if prev is None:
                first_for_cu[cu] = gid
            else:
                union(prev, gid)

    resolved: dict[str, int] = {}
    conflicts: list[dict] = []
    for gid in ordered_gids:
        root_g = find(gid)
        c = raw_code[root_g]
        resolved[gid] = c
        if c != raw_code[gid]:
            conflicts.append(
                {
                    "component_root": root_g,
                    "root_code": c,
                    "genome": gid,
                    "raw_code": raw_code[gid],
                }
            )
    return resolved, genome_uids, conflicts


def _raw_code_from_gc_row(row: dict[str, str]) -> int:
    reason = row.get("reason", "")
    if reason == "uga_recoded_code25":
        return 25
    if reason == "uga_recoded_code4":
        return 4
    if reason == "lt20kb_tax_or_default":
        return int(row["genetic_code"])
    return 11


def reconcile_stage_codes(stage: str, meta_dir: Path, stage_report_json: Path | None = None) -> dict:
    """Reconcile `genomes.json`, `repeated_records.tsv`, and `genetic_codes.tsv` in `meta_dir` using transitive
    Union-Find over `records.tsv` without rewriting `/stor` FASTA objects."""
    meta_dir = Path(meta_dir)
    rec_path = c81._records_tsv(meta_dir)
    contigs_parts: dict[str, list[bytes]] = {}
    lens_parts: dict[str, list[int]] = {}
    first_ord: dict[str, int] = {}
    kind_of_g: dict[str, str] = {}
    qual_of_g: dict[str, str] = {}
    kept_order: list[str] = []

    with open(rec_path, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            g = r["genome"]
            if g not in contigs_parts:
                contigs_parts[g] = []
                lens_parts[g] = []
                first_ord[g] = int(r["ordinal"])
                kind_of_g[g] = r["kind"]
                qual_of_g[g] = r["assembly_quality"]
                kept_order.append(g)
            contigs_parts[g].append(bytes.fromhex(r["contig_uid"]))
            lens_parts[g].append(int(r["length"]))

    contigs = {g: (b"".join(contigs_parts[g]), lens_parts[g]) for g in kept_order}
    gc_path = meta_dir / "genetic_codes.tsv"
    gc_rows: list[dict[str, str]] = []
    gc_results: dict[str, dict] = {}
    with open(gc_path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            gc_rows.append(r)
            gc_results[r["genome"]] = {"genetic_code": _raw_code_from_gc_row(r)}

    prok_sorted = sorted(g for g in kept_order if kind_of_g[g] == "prokaryote")
    resolved_prok, prok_guids, conflicts = resolve_within_stage_code_conflicts(
        prok_sorted, {g: contigs[g] for g in prok_sorted}, gc_results
    )

    tmp_gc = gc_path.with_name(f".genetic_codes.tsv.tmp.{os.getpid()}")
    with open(tmp_gc, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(c58.GC_HEAD)
        for r in gc_rows:
            g = r["genome"]
            r["genetic_code"] = str(resolved_prok[g])
            w.writerow([r[c] for c in c58.GC_HEAD])
    os.replace(tmp_gc, gc_path)

    listing = make_inputs.Listing()
    genomes = []
    repeated = []
    first_of: dict[bytes, str] = {}
    for g in kept_order:
        uids = contigs_parts[g]
        code = resolved_prok[g] if g in resolved_prok else 11
        guid = prok_guids[g] if g in prok_guids else ids.genome_uid(uids)
        e = listing.add(uids, code, kind_of_g[g], qual_of_g[g])
        if e is None:
            repeated.append((first_ord[g], g, guid.hex(), first_of[guid]))
            continue
        genomes.append(e)
        first_of[guid] = g

    tmp_rep = meta_dir / f".repeated_records.tsv.tmp.{os.getpid()}"
    c81._write_tsv(tmp_rep, ["ordinal", "genome", "genome_uid", "first_genome"], repeated)
    os.replace(tmp_rep, meta_dir / "repeated_records.tsv")

    tmp_gj = meta_dir / f".genomes.json.tmp.{os.getpid()}"
    tmp_gj.write_text(json.dumps(genomes), encoding="utf-8")
    os.replace(tmp_gj, meta_dir / "genomes.json")

    chk = c81._check(stage, meta_dir)
    out = {
        "stage": stage,
        "code_conflicts": len(conflicts),
        "genetic_codes": dict(sorted(Counter(str(resolved_prok[g]) for g in prok_sorted).items())),
        "genomes": len(genomes),
        "genomes_repeated": len(repeated),
        "sha256_updated": {
            fn: ids.sha256_file(meta_dir / fn).hex()
            for fn in ("genomes.json", "genetic_codes.tsv", "repeated_records.tsv")
        },
        "bytes_updated": {
            fn: (meta_dir / fn).stat().st_size
            for fn in ("genomes.json", "genetic_codes.tsv", "repeated_records.tsv")
        },
        "s2_check": chk,
    }
    if stage_report_json is not None and Path(stage_report_json).is_file():
        doc = json.loads(Path(stage_report_json).read_text(encoding="utf-8"))
        doc["code_conflicts"] = out["code_conflicts"]
        doc["genetic_codes"] = out["genetic_codes"]
        doc["genomes"] = out["genomes"]
        doc["genomes_repeated"] = out["genomes_repeated"]
        doc["sha256"].update(out["sha256_updated"])
        doc["bytes"].update(out["bytes_updated"])
        doc["s2_check"] = chk
        tmp_doc = Path(stage_report_json).with_name(f".{Path(stage_report_json).name}.tmp.{os.getpid()}")
        tmp_doc.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n", encoding="utf-8")
        os.replace(tmp_doc, stage_report_json)
    return out


def _place_output_file(src: Path, fname: str, meta_dir: Path, stor_dir: Path, min_stor_bytes: int) -> Path:
    size = src.stat().st_size
    dst = (stor_dir / fname) if size >= min_stor_bytes else (meta_dir / fname)
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.move(str(src), str(dst))
    return dst


def _finalize_stage(
    *,
    stage: str,
    prok_order: list[str],
    other_order: list[str],
    genome_meta: dict[str, dict],
    contigs: dict[str, tuple[bytes, list[int]]],
    gc_results: dict[str, dict],
    object_specs: list[tuple[str, Path, dict, str]],  # (fname, temp_fa_path, source_dict, retrieved_at)
    left_out: list[tuple],
    skipped_conflicts: list[tuple],
    n_renamed: int,
    member_comp: Counter,
    index_dir: Path | None,
    meta_out: Path,
    fasta_out: Path,
    owners_parquet: Path | None,
    later_inputs: dict[str, Path] | None,
    inputs_home: Path,
    work_dir: Path,
    min_stor_bytes: int,
    threads: int = 2,
    memory_limit: str = "6GB",
) -> dict:
    meta_dir = Path(meta_out) / stage
    stor_dir = Path(fasta_out) / stage
    if meta_dir.exists():
        raise Refused(f"{meta_dir} exists")
    tmp_meta = Path(meta_out) / f".{stage}.tmp.{os.getpid()}"
    shutil.rmtree(tmp_meta, ignore_errors=True)
    tmp_meta.mkdir(parents=True, exist_ok=True)
    stor_dir.mkdir(parents=True, exist_ok=True)

    prok_sorted = sorted(prok_order)
    resolved_prok, prok_guids, code_conflicts = (
        resolve_within_stage_code_conflicts(prok_sorted, {g: contigs[g] for g in prok_sorted}, gc_results)
        if prok_sorted
        else ({}, {}, [])
    )

    kept = sorted(prok_sorted + other_order)
    resolved: dict[str, int] = {}
    genome_uids: dict[str, bytes] = {}
    for g in kept:
        raw, _ = contigs[g]
        uids = [raw[i : i + 16] for i in range(0, len(raw), 16)]
        genome_uids[g] = prok_guids[g] if g in prok_guids else ids.genome_uid(uids)
        resolved[g] = resolved_prok[g] if g in resolved_prok else 11

    # Write records.tsv and genetic_codes.tsv into work_dir first so records.tsv >= 64 MiB can go to /stor
    work_records = work_dir / f"{stage}_records.tsv"
    ordinal = 0
    distinct_uids: set[bytes] = set()
    with open(work_records, "w", encoding="utf-8", buffering=1 << 20) as rf, open(
        tmp_meta / "genetic_codes.tsv", "w", encoding="utf-8", buffering=1 << 20
    ) as gf:
        rf.write("ordinal\tgenome\trecord_ordinal\tcontig_uid\tlength\tkind\tassembly_quality\tgenetic_code\tsource_group\n")
        gf.write("\t".join(c58.GC_HEAD) + "\n")
        for g in kept:
            raw, lens = contigs[g]
            gm = genome_meta[g]
            if gm["kind"] == "prokaryote":
                gc = gc_results[g]
                gf.write(
                    "\t".join(
                        [
                            g, stage, gm["taxonomy"], str(sum(lens)), str(len(lens)), gm["quality"],
                            str(resolved[g]), gc["reason"], str(gc["tested_alt"]).lower(),
                            c58._fmt_opt(gc["cd_11"]), c58._fmt_opt(gc["mean_orf_11"]), c58._fmt_opt(gc["n_genes_11"]),
                            c58._fmt_opt(gc["cd_25"]), c58._fmt_opt(gc["mean_orf_25"]), c58._fmt_opt(gc["n_genes_25"]),
                            c58._fmt_opt(gc["cd_4"]), c58._fmt_opt(gc["mean_orf_4"]), c58._fmt_opt(gc["n_genes_4"]),
                            c58._fmt_opt(gc["tga_per_kb"]),
                        ]
                    )
                    + "\n"
                )
            for k, n in enumerate(lens):
                cu = raw[k * 16 : (k + 1) * 16]
                distinct_uids.add(cu)
                rf.write(
                    f"{ordinal}\t{g}\t{k}\t{cu.hex()}\t{n}\t{gm['kind']}\t{gm['quality']}\t"
                    f"{resolved[g]}\t{gm['source_group']}\n"
                )
                ordinal += 1

    uids_pq = work_dir / f"{stage}_uids.parquet"
    _write_distinct_uids_parquet(distinct_uids, uids_pq)
    owners, later = query_owners_and_later(
        uids_pq, owners_parquet, later_inputs, work_dir, threads=threads, memory_limit=memory_limit
    )
    uids_pq.unlink(missing_ok=True)

    listing = make_inputs.Listing()
    genomes, repeated, shared, held_later = [], [], [], []
    first_of: dict[bytes, str] = {}
    contig_len: dict[bytes, int] = {}
    ordinal = 0
    for g in kept:
        raw, lens = contigs[g]
        gm = genome_meta[g]
        uids = [raw[i : i + 16] for i in range(0, len(raw), 16)]
        for k, (cu, n) in enumerate(zip(uids, lens)):
            contig_len.setdefault(cu, n)
            if cu in owners:
                shared.append((ordinal, g, k, cu.hex(), n, owners[cu]))
            elif cu in later:
                held_later.append((ordinal, g, k, cu.hex(), n, later[cu]))
            ordinal += 1
        e = listing.add(uids, resolved[g], gm["kind"], gm["quality"])
        guid = genome_uids[g]
        if e is None:
            repeated.append((ordinal - len(uids), g, guid.hex(), first_of[guid]))
            continue
        genomes.append(e)
        first_of[guid] = g

    accs = {r232_index.nover(genome_meta[g]["accession"]) for g in kept if genome_meta[g]["accession"]}
    look = lookup_r232_map(index_dir, accs)
    status_rows = [
        format_status_row(
            g,
            genome_meta[g]["source_group"],
            genome_meta[g]["kind"],
            genome_meta[g]["quality"],
            genome_meta[g]["accession"],
            look,
            genome_meta[g]["taxonomy"],
            genome_meta[g]["completeness"],
            genome_meta[g]["contamination"],
            len(contigs[g][1]),
            sum(contigs[g][1]),
        )
        for g in kept
    ]

    c81._write_tsv(tmp_meta / "repeated_records.tsv", ["ordinal", "genome", "genome_uid", "first_genome"], repeated)
    c81._write_tsv(
        tmp_meta / "shared_records.tsv",
        ["ordinal", "genome", "record_ordinal", "contig_uid", "length", "owner_stage"],
        shared,
    )
    c81._write_tsv(
        tmp_meta / "later_records.tsv",
        ["ordinal", "genome", "record_ordinal", "contig_uid", "length", "holder"],
        held_later,
    )
    c81._write_tsv(tmp_meta / "left_out.tsv", ["member", "kind", "records", "bases", "reason"], left_out)
    c81._write_tsv(
        tmp_meta / "skipped_records.tsv",
        ["genome", "source_group", "kind", "contig_uid", "reason"],
        skipped_conflicts,
    )
    c81._write_tsv(tmp_meta / "r232_status.tsv", STATUS_HEAD, status_rows)
    (tmp_meta / "genomes.json").write_text(json.dumps(genomes), encoding="utf-8")

    # Place FASTA objects and records.tsv according to min_stor_bytes (64 MiB rule)
    objects_final = []
    objects_staging = []
    placed_files: dict[str, Path] = {}
    for fname, temp_fa, src_dict, ret_at in object_specs:
        final_fa = _place_output_file(temp_fa, fname, tmp_meta, stor_dir, min_stor_bytes)
        placed_files[fname] = final_fa
        obj_meta = {**src_dict, "retrieved_at": ret_at}
        objects_final.append({"path": str(Path(inputs_home) / stage / fname), **obj_meta})
        objects_staging.append({"path": str(final_fa), **obj_meta})

    placed_records = _place_output_file(work_records, "records.tsv", tmp_meta, stor_dir, min_stor_bytes)

    (tmp_meta / "objects.json").write_text(json.dumps(objects_final, indent=1), encoding="utf-8")
    # Temporarily point any meta-resident staged objects to final meta_dir path before moving tmp_meta -> meta_dir
    for o in objects_staging:
        p = Path(o["path"])
        if p.parent == tmp_meta:
            o["path"] = str(meta_dir / p.name)
    (tmp_meta / "objects_staging.json").write_text(json.dumps(objects_staging, indent=1), encoding="utf-8")

    os.replace(tmp_meta, meta_dir)
    if placed_records.parent == tmp_meta:
        placed_records = meta_dir / "records.tsv"
    for fname, p in list(placed_files.items()):
        if p.parent == tmp_meta:
            placed_files[fname] = meta_dir / fname

    all_files = {p.name: p for p in sorted(meta_dir.iterdir()) if p.is_file()}
    if placed_records.parent == stor_dir:
        all_files["records.tsv"] = placed_records
    for fname, p in placed_files.items():
        all_files[fname] = p

    own_c, own_b = c81._tally(contig_len, owners)
    lat_c, lat_b = c81._tally(contig_len, later, owners)
    bp = {g: sum(contigs[g][1]) for g in kept}
    st_idx = STATUS_HEAD.index("r232_status")
    st_map = {r[0]: r[st_idx] for r in status_rows}
    return {
        "stage": stage,
        "genomes_read": len(kept),
        "contigs": sum(len(contigs[g][1]) for g in kept),
        "bases": sum(bp.values()),
        "contigs_renamed": n_renamed,
        "member_compression": dict(sorted(member_comp.items())),
        "by_kind": dict(sorted(Counter(genome_meta[g]["kind"] for g in kept).items())),
        "by_quality": dict(sorted(Counter(genome_meta[g]["quality"] for g in kept).items())),
        "bases_by_quality": {
            q: sum(bp[g] for g in kept if genome_meta[g]["quality"] == q)
            for q in sorted({genome_meta[g]["quality"] for g in kept})
        },
        "r232_status": dict(sorted(Counter(st_map.values()).items())),
        "r232_status_bases": {k: sum(bp[g] for g in kept if st_map[g] == k) for k in sorted(set(st_map.values()))},
        "genetic_codes": dict(
            sorted(Counter(str(resolved[g]) for g in kept if genome_meta[g]["kind"] == "prokaryote").items())
        ),
        "code_conflicts": len(code_conflicts),
        "skipped_realm_conflicts": len(skipped_conflicts),
        "left_out": len(left_out),
        "left_out_by_reason": dict(sorted(Counter(r[-1] for r in left_out).items())),
        "genomes": len(genomes),
        "genomes_repeated": len(repeated),
        "contigs_distinct": len(contig_len),
        "bases_distinct": sum(contig_len.values()),
        "held_by": own_c,
        "held_bases_by": own_b,
        "later_held_by": lat_c,
        "later_held_bases_by": lat_b,
        "contigs_new": sum(1 for cu in contig_len if cu not in owners),
        "bases_new": sum(n for cu, n in contig_len.items() if cu not in owners),
        "contigs_new_after_later": sum(1 for cu in contig_len if cu not in owners and cu not in later),
        "bases_new_after_later": sum(n for cu, n in contig_len.items() if cu not in owners and cu not in later),
        "sha256": {n: ids.sha256_file(p).hex() for n, p in sorted(all_files.items())},
        "bytes": {n: p.stat().st_size for n, p in sorted(all_files.items())},
        "stor_files": sorted(p.name for p in stor_dir.iterdir() if p.is_file()),
        **{"listing_" + k: v for k, v in listing.report().items()},
    }


# ==================================================================================================================
# 5. Cohort 1 — `ARC2` (`ARC1` + `ASG2` + `AVGD` + `METHANOGEN_V`)
# ==================================================================================================================

ARC2 = "ARC2"
ARC2_SOURCES = {
    "ARC1": (
        "arc2_arc1.fna.gz",
        {
            "source_name": "tower_arc1",
            "source_release": "Global Archaea-HQ v2 catalogue (fna.zip, ArchaeaHQv2-Supp_tables.xlsx); staged by c88_segc1_ghm1_arc2_inputs.py",
            "license": "CC BY 4.0 as listed in tower job list (no provider API record in git; DEC-80 (2)-(3))",
            "redistributable": False,
        },
        "2026-11-26T07:55:48Z",
    ),
    "ASG2": (
        "arc2_asg2.fna.gz",
        {
            "source_name": "tower_batch5_proks_asg2",
            "source_release": "Asgardarchaeota Atabeyarchaeota integrative MGEs and Opia virus (.fna files); staged by c88_segc1_ghm1_arc2_inputs.py",
            "license": "CC BY 4.0 as listed in tower job list (no provider API record in git; DEC-80 (2)-(3))",
            "redistributable": False,
        },
        "2026-11-27T02:48:58Z",
    ),
    "AVGD": (
        "arc2_avgd.fna.gz",
        {
            "source_name": "tower_avgd",
            "source_release": "Archaeal Virus Genome Database (Archaeal-viruses.fasta + Archaeal_genomes.zip); staged by c88_segc1_ghm1_arc2_inputs.py",
            "license": "CC BY 4.0 as listed in tower job list (no provider API record in git; DEC-80 (2)-(3))",
            "redistributable": False,
        },
        "2026-11-26T07:56:10Z",
    ),
    "METHANOGEN_V": (
        "arc2_methanogen_v.fna.gz",
        {
            "source_name": "tower_batch5_phages_methanogen_v",
            "source_release": "Methanogen viruses (v1.2), methanogen plasmids (v1.1), and animal gut methanogen MAGs; staged by c88_segc1_ghm1_arc2_inputs.py",
            "license": "CC BY 4.0 as listed in tower job list (no provider API record in git; DEC-80 (2)-(3))",
            "redistributable": False,
        },
        "2026-11-27T00:10:07Z",
    ),
}


def _unique_genome_id(candidate: str, prefix: str, used: set[str]) -> str:
    g = candidate if candidate not in used else f"{prefix}_{candidate}"
    k = 2
    base = g
    while g in used:
        g = f"{base}_{k}"
        k += 1
    used.add(g)
    return g


def _is_macosx_junk(name: str) -> bool:
    base = name.rsplit("/", 1)[-1]
    return name.startswith("__MACOSX/") or base.startswith("._")


def stage_arc2(
    *,
    arc1_zip: Path,
    arc1_xlsx: Path | None,
    arc1_16s: Path | None,
    asg2_dir: Path,
    avgd_dir: Path,
    meth_dir: Path,
    index_dir: Path | None,
    meta_out: Path,
    fasta_out: Path,
    owners_parquet: Path | None = None,
    later_inputs: dict[str, Path] | None = None,
    inputs_home: Path = Path("/tmp/if2453/s2/inputs"),
    work: Path | None = None,
    min_stor_bytes: int = MIN_STOR_BYTES,
    workers: int = 1,
    threads: int = 2,
    memory_limit: str = "6GB",
) -> dict:
    work_dir = Path(work) if work is not None else Path(meta_out) / f".{ARC2}.work.{os.getpid()}"
    work_dir.mkdir(parents=True, exist_ok=True)
    arc1_meta = read_mag_xlsx(arc1_xlsx)

    pool = ProcessPoolExecutor(max_workers=workers, max_tasks_per_child=TASKS_PER_CHILD) if workers > 1 else None
    pending_gc: list[tuple[str, object]] = []
    gc_results: dict[str, dict] = {}

    def submit_gc(g: str, seqs: list[bytes], hint: str) -> None:
        if pool is None:
            gc_results[g] = c58.screen_genetic_code(seqs, hint, screen_max_bp=500_000)
            return
        pending_gc.append((g, pool.submit(c58._screen_worker, (g, seqs, hint, 500_000))))
        while len(pending_gc) >= 4 * workers:
            s, fut = pending_gc.pop(0)
            gc_results[s] = fut.result()[1]

    used_gids: set[str] = set()
    used_contig_names: set[str] = set()
    n_renamed = 0
    member_comp: Counter = Counter()
    prok_order: list[str] = []
    other_order: list[str] = []
    genome_meta: dict[str, dict] = {}
    contigs: dict[str, tuple[bytes, list[int]]] = {}
    left_out: list[tuple] = []
    skipped_conflicts: list[tuple] = []
    prok_uids: set[bytes] = set()
    nonprok_kind_by_uid: dict[bytes, str] = {}

    writers: dict[str, tuple[ParallelBgzfWriter, Path, int]] = {}

    def get_writer(src_key: str) -> ParallelBgzfWriter:
        if src_key not in writers:
            fname = ARC2_SOURCES[src_key][0]
            p = work_dir / f".{fname}.partial"
            writers[src_key] = (ParallelBgzfWriter(p, pool=pool), p, 0)
        return writers[src_key][0]

    def bump_writer(src_key: str, n_recs: int) -> None:
        w, p, cnt = writers[src_key]
        writers[src_key] = (w, p, cnt + n_recs)

    def write_genome_records(src_key: str, g: str, recs: list[tuple[str, bytes]]) -> None:
        nonlocal n_renamed
        w = get_writer(src_key)
        for hdr, seq in recs:
            first = hdr.split(None, 1)[0] if hdr.strip() else ""
            if not first.startswith(g + "_"):
                hdr = f"{g}|{hdr}"
                n_renamed += 1
            first = hdr.split(None, 1)[0]
            if first in used_contig_names:
                raise Refused(f"contig name {first} occurs twice in {ARC2}")
            used_contig_names.add(first)
            w.write(b"\n".join(fasta.format_record(hdr, seq, 80)) + b"\n")
        bump_writer(src_key, len(recs))

    def add_prok_member(src_key: str, label: str, raw_stream, default_quality: str, meta_lookup: dict[str, dict]) -> None:
        comp, stream = open_member(raw_stream)
        if stream is None:
            left_out.append((label, comp, 0, 0, LEAVE_REASON.get(comp, comp)))
            return
        recs = read_records(stream, label)
        if not recs:
            left_out.append((label, "empty", 0, 0, LEAVE_REASON["empty"]))
            return
        member_comp[comp] += 1
        stem = stem_of(label)
        g = _unique_genome_id(stem, src_key, used_gids)
        mrow = meta_lookup.get(stem) or meta_lookup.get(label.rsplit("/", 1)[-1]) or {}
        tax = mrow.get("taxonomy", "")
        comp_v = mrow.get("completeness", "")
        cont_v = mrow.get("contamination", "")
        qual = c83.quality_of_mag(comp_v, cont_v) if (comp_v and cont_v) else default_quality
        acc = extract_insdc_accession(mrow.get("accession", ""), stem)
        write_genome_records(src_key, g, recs)
        uids_bytes = b"".join(ids.contig_uid(s) for _, s in recs)
        for i in range(0, len(uids_bytes), 16):
            prok_uids.add(uids_bytes[i : i + 16])
        contigs[g] = (uids_bytes, [len(s) for _, s in recs])
        genome_meta[g] = {
            "source_group": src_key,
            "kind": "prokaryote",
            "quality": qual,
            "taxonomy": tax,
            "completeness": comp_v,
            "contamination": cont_v,
            "accession": acc,
        }
        prok_order.append(g)
        submit_gc(g, [s for _, s in recs], tax)

    def add_nonprok_genome(src_key: str, gid_cand: str, prefix: str, kind: str, quality: str, recs: list[tuple[str, bytes]]) -> None:
        rec_uids = [ids.contig_uid(s) for _, s in recs]
        for cu in rec_uids:
            if cu in prok_uids:
                skipped_conflicts.append((gid_cand, src_key, kind, cu.hex(), "contig_uid_already_in_prokaryote_genome"))
                return
            prev_k = nonprok_kind_by_uid.get(cu)
            if prev_k is not None and prev_k != kind:
                skipped_conflicts.append((gid_cand, src_key, kind, cu.hex(), f"contig_uid_already_in_{prev_k}"))
                return
        g = _unique_genome_id(gid_cand, prefix, used_gids)
        write_genome_records(src_key, g, recs)
        for cu in rec_uids:
            nonprok_kind_by_uid[cu] = kind
        contigs[g] = (b"".join(rec_uids), [len(s) for _, s in recs])
        genome_meta[g] = {
            "source_group": src_key,
            "kind": kind,
            "quality": quality,
            "taxonomy": "",
            "completeness": "",
            "contamination": "",
            "accession": extract_insdc_accession(gid_cand),
        }
        other_order.append(g)

    try:
        # Pass 1: all prokaryotic genomes across ARC1, ASG2, AVGD, METHANOGEN_V (so prok_uids is complete first)
        for name, _sz, is_dir, fh, _tp in iter_zip(Path(arc1_zip)):
            if is_dir or fh is None:
                continue
            if _is_macosx_junk(name):
                row, _ = scan_member(fh, member_name=name)
                left_out.append((f"ARC1/{name}", row["kind"], row["records"], row["bases"], LEAVE_REASON["binary"]))
                continue
            if name.lower().endswith((".fna", ".fa", ".fasta", ".fna.gz", ".fa.gz", ".fasta.gz")):
                add_prok_member("ARC1", f"ARC1/{name}", fh, "mag_mq", arc1_meta)
            else:
                row, _ = scan_member(fh, member_name=name)
                left_out.append((f"ARC1/{name}", row["kind"], row["records"], row["bases"], LEAVE_REASON.get(row["kind"], row["kind"])))

        if arc1_16s is not None and Path(arc1_16s).is_file():
            with open(arc1_16s, "rb") as fh:
                row, _ = scan_member(fh, member_name=arc1_16s.name)
            left_out.append(
                (f"ARC1/{Path(arc1_16s).name}", row["kind"], row["records"], row["bases"], "single-gene 16S rRNA sub-slices (not genome contigs)")
            )

        asg2_viral_files: list[Path] = []
        for p in sorted(Path(asg2_dir).iterdir()):
            if not p.is_file():
                continue
            low = p.name.lower()
            if low.endswith((".fna", ".fa", ".fasta", ".fna.gz", ".fa.gz")):
                if "virus" in low:
                    asg2_viral_files.append(p)
                else:
                    with open(p, "rb") as fh:
                        add_prok_member("ASG2", f"ASG2/{p.name}", fh, "contig", {})
            else:
                with open(p, "rb") as fh:
                    row, _ = scan_member(fh, member_name=p.name)
                left_out.append((f"ASG2/{p.name}", row["kind"], row["records"], row["bases"], "annotation or tool output (not genome sequence)"))

        avgd_host_zip = Path(avgd_dir) / "Archaeal_genomes.zip"
        if avgd_host_zip.is_file():
            for name, _sz, is_dir, fh, _tp in iter_zip(avgd_host_zip):
                if is_dir or fh is None:
                    continue
                if _is_macosx_junk(name):
                    row, _ = scan_member(fh, member_name=name)
                    left_out.append((f"AVGD/{name}", row["kind"], row["records"], row["bases"], LEAVE_REASON["binary"]))
                    continue
                add_prok_member("AVGD", f"AVGD/{name}", fh, "mag_mq", {})

        meth_mag_zip = Path(meth_dir) / "animal_gut_MAGs.zip"
        if meth_mag_zip.is_file():
            for name, _sz, is_dir, fh, _tp in iter_zip(meth_mag_zip):
                if is_dir or fh is None:
                    continue
                if _is_macosx_junk(name):
                    row, _ = scan_member(fh, member_name=name)
                    left_out.append((f"METHANOGEN_V/{name}", row["kind"], row["records"], row["bases"], LEAVE_REASON["binary"]))
                    continue
                add_prok_member("METHANOGEN_V", f"METHANOGEN_V/{name}", fh, "mag_mq", {})

        # Pass 2: viral and plasmid genomes across ASG2, AVGD, METHANOGEN_V
        for p in asg2_viral_files:
            with open(p, "rb") as fh:
                comp, stream = open_member(fh)
                if stream is None:
                    raise Refused(f"{p}: unsupported compression {comp}")
                member_comp[comp] += 1
                recs = read_records(stream, f"ASG2/{p.name}")
            add_nonprok_genome("ASG2", stem_of(p.name), "ASG2", "virus", "vOTU", recs)

        for p in sorted(Path(avgd_dir).iterdir()):
            if not p.is_file() or p.name == "Archaeal_genomes.zip":
                continue
            if p.name == "Archaeal-viruses.fasta":
                with open(p, "rb") as fh:
                    comp, stream = open_member(fh)
                    assert stream is not None
                    member_comp[comp] += 1
                    for hdr, seq in read_records(stream, f"AVGD/{p.name}"):
                        tok = hdr.split(None, 1)[0]
                        add_nonprok_genome("AVGD", f"AVGD_{tok}", "AVGD", "virus", "vOTU", [(hdr, seq)])
            else:
                with open(p, "rb") as fh:
                    row, _ = scan_member(fh, member_name=p.name)
                left_out.append((f"AVGD/{p.name}", row["kind"], row["records"], row["bases"], "pipeline script or non-genome file"))

        for p in sorted(Path(meth_dir).iterdir()):
            if not p.is_file() or p.name == "animal_gut_MAGs.zip":
                continue
            if p.name == "viruses_of_methanoges_v1.2.fna":
                with open(p, "rb") as fh:
                    comp, stream = open_member(fh)
                    assert stream is not None
                    member_comp[comp] += 1
                    for hdr, seq in read_records(stream, f"METHANOGEN_V/{p.name}"):
                        tok = hdr.split(None, 1)[0]
                        add_nonprok_genome("METHANOGEN_V", f"METHV_{tok}", "METHV", "virus", "vOTU", [(hdr, seq)])
            elif p.name == "plasmids_of_methanogens_v1.1.fna":
                with open(p, "rb") as fh:
                    comp, stream = open_member(fh)
                    assert stream is not None
                    member_comp[comp] += 1
                    for hdr, seq in read_records(stream, f"METHANOGEN_V/{p.name}"):
                        tok = hdr.split(None, 1)[0]
                        add_nonprok_genome("METHANOGEN_V", f"METHPL_{tok}", "METHPL", "plasmid", "plasmid", [(hdr, seq)])
            elif "crispr" in p.name.lower():
                with open(p, "rb") as fh:
                    row, _ = scan_member(fh, member_name=p.name)
                left_out.append(
                    (f"METHANOGEN_V/{p.name}", row["kind"], row["records"], row["bases"], "short CRISPR spacer sequences (not genome contigs)")
                )
            else:
                with open(p, "rb") as fh:
                    row, _ = scan_member(fh, member_name=p.name)
                left_out.append((f"METHANOGEN_V/{p.name}", row["kind"], row["records"], row["bases"], LEAVE_REASON.get(row["kind"], row["kind"])))

        while pending_gc:
            s, fut = pending_gc.pop(0)
            gc_results[s] = fut.result()[1]
    finally:
        for w, _p, _cnt in writers.values():
            w.close()
        if pool is not None:
            pool.shutdown(wait=True, cancel_futures=True)

    object_specs = []
    for src_key in ("ARC1", "ASG2", "AVGD", "METHANOGEN_V"):
        if src_key in writers:
            _w, temp_fa, cnt = writers[src_key]
            if cnt > 0:
                fname, src_dict, ret_at = ARC2_SOURCES[src_key]
                object_specs.append((fname, temp_fa, src_dict, ret_at))
            else:
                temp_fa.unlink(missing_ok=True)

    rep = _finalize_stage(
        stage=ARC2,
        prok_order=prok_order,
        other_order=other_order,
        genome_meta=genome_meta,
        contigs=contigs,
        gc_results=gc_results,
        object_specs=object_specs,
        left_out=left_out,
        skipped_conflicts=skipped_conflicts,
        n_renamed=n_renamed,
        member_comp=member_comp,
        index_dir=index_dir,
        meta_out=meta_out,
        fasta_out=fasta_out,
        owners_parquet=owners_parquet,
        later_inputs=later_inputs,
        inputs_home=inputs_home,
        work_dir=work_dir,
        min_stor_bytes=min_stor_bytes,
        threads=threads,
        memory_limit=memory_limit,
    )
    if work is None:
        shutil.rmtree(work_dir, ignore_errors=True)
    return rep


# ==================================================================================================================
# 6. Cohort 2 — `GHM1` (`GHM1_VHM1` + `WUS_HS1`)
# ==================================================================================================================

GHM1 = "GHM1"
GHM1_SOURCES = {
    "GHM": (
        "ghm1_mags.fna.gz",
        {
            "source_name": "tower_ghm1_vhm1",
            "source_release": "Global Hot-Spring Microbiome MAG catalogue (ALL-MAGs.tar.gz + ALL-MAG-summary.xlsx); staged by c88_segc1_ghm1_arc2_inputs.py",
            "license": "CC BY 4.0 as listed in tower job list (no provider API record in git; DEC-80 (2)-(3))",
            "redistributable": False,
        },
        "2026-11-25T23:41:02Z",
    ),
    "VHM": (
        "ghm1_vhm_votus.fna.gz",
        {
            "source_name": "tower_ghm1_vhm1",
            "source_release": "Global Hot-Spring Viral Microbiome vOTUs; staged by c88_segc1_ghm1_arc2_inputs.py",
            "license": "CC BY 4.0 as listed in tower job list (no provider API record in git; DEC-80 (2)-(3))",
            "redistributable": False,
        },
        "2026-11-25T23:41:02Z",
    ),
    "WUS_HS1": (
        "ghm1_wus_hs1.fna.gz",
        {
            "source_name": "tower_batch6_extremes_wus_hs1",
            "source_release": "Western US hot-spring MAGs (Data_06_-_MAGs.tar + Data_07_-_MAG_metadata.tsv); staged by c88_segc1_ghm1_arc2_inputs.py",
            "license": "CC BY 4.0 as listed in tower job list (no provider API record in git; DEC-80 (2)-(3))",
            "redistributable": False,
        },
        "2026-11-27T01:40:55Z",
    ),
}


def stage_ghm1(
    *,
    ghm_tar: Path,
    ghm_xlsx: Path | None,
    vhm_paths: list[Path] | tuple[Path, ...] = (),
    wus_tar: Path,
    wus_meta_tsv: Path | None,
    index_dir: Path | None,
    meta_out: Path,
    fasta_out: Path,
    owners_parquet: Path | None = None,
    later_inputs: dict[str, Path] | None = None,
    inputs_home: Path = Path("/tmp/if2453/s2/inputs"),
    work: Path | None = None,
    min_stor_bytes: int = MIN_STOR_BYTES,
    workers: int = 1,
    threads: int = 2,
    memory_limit: str = "6GB",
) -> dict:
    work_dir = Path(work) if work is not None else Path(meta_out) / f".{GHM1}.work.{os.getpid()}"
    work_dir.mkdir(parents=True, exist_ok=True)
    ghm_meta = read_mag_xlsx(ghm_xlsx)
    wus_meta = read_wus_tsv(wus_meta_tsv)

    pool = ProcessPoolExecutor(max_workers=workers, max_tasks_per_child=TASKS_PER_CHILD) if workers > 1 else None
    pending_gc: list[tuple[str, object]] = []
    gc_results: dict[str, dict] = {}

    def submit_gc(g: str, seqs: list[bytes], hint: str) -> None:
        if pool is None:
            gc_results[g] = c58.screen_genetic_code(seqs, hint, screen_max_bp=500_000)
            return
        pending_gc.append((g, pool.submit(c58._screen_worker, (g, seqs, hint, 500_000))))
        while len(pending_gc) >= 4 * workers:
            s, fut = pending_gc.pop(0)
            gc_results[s] = fut.result()[1]

    used_gids: set[str] = set()
    used_contig_names: set[str] = set()
    n_renamed = 0
    member_comp: Counter = Counter()
    prok_order: list[str] = []
    other_order: list[str] = []
    genome_meta: dict[str, dict] = {}
    contigs: dict[str, tuple[bytes, list[int]]] = {}
    left_out: list[tuple] = []
    skipped_conflicts: list[tuple] = []
    prok_uids: set[bytes] = set()

    writers: dict[str, tuple[ParallelBgzfWriter, Path, int]] = {}

    def get_writer(src_key: str) -> ParallelBgzfWriter:
        if src_key not in writers:
            fname = GHM1_SOURCES[src_key][0]
            p = work_dir / f".{fname}.partial"
            writers[src_key] = (ParallelBgzfWriter(p, pool=pool), p, 0)
        return writers[src_key][0]

    def write_genome_records(src_key: str, g: str, recs: list[tuple[str, bytes]]) -> None:
        nonlocal n_renamed
        w = get_writer(src_key)
        for hdr, seq in recs:
            first = hdr.split(None, 1)[0] if hdr.strip() else ""
            if not first.startswith(g + "_"):
                hdr = f"{g}|{hdr}"
                n_renamed += 1
            first = hdr.split(None, 1)[0]
            if first in used_contig_names:
                raise Refused(f"contig name {first} occurs twice in {GHM1}")
            used_contig_names.add(first)
            w.write(b"\n".join(fasta.format_record(hdr, seq, 80)) + b"\n")
        w0, p0, cnt0 = writers[src_key]
        writers[src_key] = (w0, p0, cnt0 + len(recs))

    try:
        # 1. GHM1_VHM1 ALL-MAGs.tar.gz
        for name, _sz, is_dir, fh, _tp in iter_input_entries(Path(ghm_tar)):
            if is_dir or fh is None:
                continue
            if _is_macosx_junk(name):
                row, _ = scan_member(fh, member_name=name)
                left_out.append((f"GHM1_VHM1/{name}", row["kind"], row["records"], row["bases"], LEAVE_REASON["binary"]))
                continue
            comp, stream = open_member(fh)
            if stream is None:
                left_out.append((f"GHM1_VHM1/{name}", comp, 0, 0, LEAVE_REASON.get(comp, comp)))
                continue
            buf = io.BufferedReader(_Raw(stream), buffer_size=PIECE)
            if buf.peek(PIECE).lstrip()[:1] != b">":
                row, _ = scan_member(buf, member_name=name)
                left_out.append((f"GHM1_VHM1/{name}", row["kind"], row["records"], row["bases"], LEAVE_REASON.get(row["kind"], row["kind"])))
                continue
            recs = read_records(buf, f"GHM1_VHM1/{name}")
            if not recs:
                left_out.append((f"GHM1_VHM1/{name}", "empty", 0, 0, LEAVE_REASON["empty"]))
                continue
            member_comp[comp] += 1
            stem = stem_of(name)
            g = _unique_genome_id(stem, "GHM", used_gids)
            mrow = ghm_meta.get(stem) or ghm_meta.get(name.rsplit("/", 1)[-1]) or {}
            tax = mrow.get("taxonomy", "")
            comp_v = mrow.get("completeness", "")
            cont_v = mrow.get("contamination", "")
            qual = c83.quality_of_mag(comp_v, cont_v)
            acc = extract_insdc_accession(mrow.get("accession", ""), stem)
            write_genome_records("GHM", g, recs)
            uids_bytes = b"".join(ids.contig_uid(s) for _, s in recs)
            for i in range(0, len(uids_bytes), 16):
                prok_uids.add(uids_bytes[i : i + 16])
            contigs[g] = (uids_bytes, [len(s) for _, s in recs])
            genome_meta[g] = {
                "source_group": "GHM",
                "kind": "prokaryote",
                "quality": qual,
                "taxonomy": tax,
                "completeness": comp_v,
                "contamination": cont_v,
                "accession": acc,
            }
            prok_order.append(g)
            submit_gc(g, [s for _, s in recs], tax)

        # 2. WUS_HS1 Data_06_-_MAGs.tar
        for name, _sz, is_dir, fh, _tp in iter_input_entries(Path(wus_tar)):
            if is_dir or fh is None:
                continue
            if _is_macosx_junk(name):
                row, _ = scan_member(fh, member_name=name)
                left_out.append((f"WUS_HS1/{name}", row["kind"], row["records"], row["bases"], LEAVE_REASON["binary"]))
                continue
            comp, stream = open_member(fh)
            if stream is None:
                left_out.append((f"WUS_HS1/{name}", comp, 0, 0, LEAVE_REASON.get(comp, comp)))
                continue
            buf = io.BufferedReader(_Raw(stream), buffer_size=PIECE)
            if buf.peek(PIECE).lstrip()[:1] != b">":
                row, _ = scan_member(buf, member_name=name)
                left_out.append((f"WUS_HS1/{name}", row["kind"], row["records"], row["bases"], LEAVE_REASON.get(row["kind"], row["kind"])))
                continue
            recs = read_records(buf, f"WUS_HS1/{name}")
            if not recs:
                left_out.append((f"WUS_HS1/{name}", "empty", 0, 0, LEAVE_REASON["empty"]))
                continue
            member_comp[comp] += 1
            stem = stem_of(name)
            g = _unique_genome_id(f"WUS_{stem}", "WUS", used_gids)
            mrow = wus_meta.get(stem) or {}
            tax = mrow.get("taxonomy", "")
            comp_v = mrow.get("completeness", "")
            cont_v = mrow.get("contamination", "")
            qual = c83.quality_of_mag(comp_v, cont_v)
            acc = extract_insdc_accession(mrow.get("accession", ""), stem)
            write_genome_records("WUS_HS1", g, recs)
            uids_bytes = b"".join(ids.contig_uid(s) for _, s in recs)
            for i in range(0, len(uids_bytes), 16):
                prok_uids.add(uids_bytes[i : i + 16])
            contigs[g] = (uids_bytes, [len(s) for _, s in recs])
            genome_meta[g] = {
                "source_group": "WUS_HS1",
                "kind": "prokaryote",
                "quality": qual,
                "taxonomy": tax,
                "completeness": comp_v,
                "contamination": cont_v,
                "accession": acc,
            }
            prok_order.append(g)
            submit_gc(g, [s for _, s in recs], tax)

        # 3. Optional VHM viral inputs (if present in archive/directory)
        for vp in vhm_paths:
            for name, _sz, is_dir, fh, _tp in iter_input_entries(Path(vp)):
                if is_dir or fh is None or _is_macosx_junk(name):
                    continue
                comp, stream = open_member(fh)
                if stream is None:
                    continue
                member_comp[comp] += 1
                for hdr, seq in read_records(stream, f"VHM/{name}"):
                    cu = ids.contig_uid(seq)
                    tok = hdr.split(None, 1)[0]
                    if cu in prok_uids:
                        skipped_conflicts.append((tok, "VHM", "virus", cu.hex(), "contig_uid_already_in_prokaryote_genome"))
                        continue
                    g = _unique_genome_id(tok if tok.startswith("VHM") else f"VHM_{tok}", "VHM", used_gids)
                    write_genome_records("VHM", g, [(hdr, seq)])
                    contigs[g] = (cu, [len(seq)])
                    genome_meta[g] = {
                        "source_group": "VHM",
                        "kind": "virus",
                        "quality": "vOTU",
                        "taxonomy": "",
                        "completeness": "",
                        "contamination": "",
                        "accession": extract_insdc_accession(tok),
                    }
                    other_order.append(g)

        while pending_gc:
            s, fut = pending_gc.pop(0)
            gc_results[s] = fut.result()[1]
    finally:
        for w, _p, _cnt in writers.values():
            w.close()
        if pool is not None:
            pool.shutdown(wait=True, cancel_futures=True)

    object_specs = []
    for src_key in ("GHM", "WUS_HS1", "VHM"):
        if src_key in writers:
            _w, temp_fa, cnt = writers[src_key]
            if cnt > 0:
                fname, src_dict, ret_at = GHM1_SOURCES[src_key]
                object_specs.append((fname, temp_fa, src_dict, ret_at))
            else:
                temp_fa.unlink(missing_ok=True)

    rep = _finalize_stage(
        stage=GHM1,
        prok_order=prok_order,
        other_order=other_order,
        genome_meta=genome_meta,
        contigs=contigs,
        gc_results=gc_results,
        object_specs=object_specs,
        left_out=left_out,
        skipped_conflicts=skipped_conflicts,
        n_renamed=n_renamed,
        member_comp=member_comp,
        index_dir=index_dir,
        meta_out=meta_out,
        fasta_out=fasta_out,
        owners_parquet=owners_parquet,
        later_inputs=later_inputs,
        inputs_home=inputs_home,
        work_dir=work_dir,
        min_stor_bytes=min_stor_bytes,
        threads=threads,
        memory_limit=memory_limit,
    )
    if work is None:
        shutil.rmtree(work_dir, ignore_errors=True)
    return rep


# ==================================================================================================================
# 7. Cohort 3 — `SEGC1` (or deterministic `<= 40 Gbp` split `SEGC1A` + `SEGC1B`)
# ==================================================================================================================

SEGC1_SOURCE_BASE = {
    "source_name": "tower_segc1",
    "license": "CC BY 4.0 as listed in tower job list (no provider API record in git; DEC-80 (2)-(3))",
    "redistributable": False,
}
SEGC1_RETRIEVED = "2026-11-26T15:33:53Z"
SEGC_LEFT_HEAD = [
    "rank",
    "member",
    "genome",
    "genome_uid",
    "accession",
    "r232_status",
    "records",
    "bases_total",
    "bases_held_prior",
    "bases_marginal_new",
]


def _segc_r232_status(acc: str, look: dict[str, dict]) -> tuple[str, int]:
    if not acc:
        return "not_visible", 1
    x = look.get(r232_index.nover(acc))
    if x is None:
        return "not_in_r232", 0
    if x["in_gtdb_r232"] and x["in_globdb_r232"]:
        return "in_gtdb_and_globdb_r232", 2
    if x["in_gtdb_r232"]:
        return "in_gtdb_r232", 2
    if x["in_globdb_r232"]:
        return "in_globdb_r232", 2
    return "not_in_r232", 0


def _write_gzip_tsv_deterministic(path: Path, header: list[str], rows: list[tuple]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(header)
    w.writerows(rows)
    raw = buf.getvalue().encode("utf-8")
    with open(path, "wb") as fh:
        with gzip.GzipFile(filename="", mode="wb", fileobj=fh, compresslevel=6, mtime=0) as gz:
            gz.write(raw)


def plan_segc1_split(
    *,
    census_tsv: Path,
    records_parquet: Path,
    owners_parquet: Path | None,
    later_inputs: dict[str, Path] | None,
    work: Path,
    index_dir: Path | None = None,
    max_new_bases: int = MAX_SEGC1_NEW_BASES,
    threads: int = 2,
    memory_limit: str = "6GB",
) -> tuple[dict[str, str], list[tuple], dict]:
    """Deterministically assign DNA members of `01.MAG.tar.xz` to `SEGC1` (if total net-new `<= max_new_bases`) or to
    `SEGC1A` + `SEGC1B` (`<= max_new_bases` each, prioritizing `not_in_r232` first, then `not_visible`, then
    `(genome_uid, genome_id)`), indexing any remaining MAGs into `SEGC_left_for_later.tsv.gz` so 0 genomes are lost."""
    import pyarrow.parquet as pq

    census_rows = c83.read_census(Path(census_tsv))
    dna_members: dict[str, str] = {}
    member_info: dict[str, dict] = {}
    left_out: list[tuple] = []
    for r in census_rows:
        if r["kind"] == "dna":
            g = r["stem"]
            if g in member_info:
                raise Refused(f"SEGC1: two DNA members share stem {g}")
            m = r["member"]
            dna_members[m] = g
            member_info[g] = {
                "member": m,
                "records": int(r["records"]),
                "bases": int(r["bases"]),
                "accession": extract_insdc_accession(g, r.get("first_header", "")),
            }
        else:
            left_out.append(c83._left(r, LEAVE_REASON.get(r["kind"], r["kind"])))
    if not dna_members:
        raise Refused(f"{census_tsv}: no DNA members to stage")

    accs = {r232_index.nover(v["accession"]) for v in member_info.values() if v["accession"]}
    look = lookup_r232_map(index_dir, accs)
    r232_of: dict[str, str] = {}
    prio_of: dict[str, int] = {}
    for g, v in member_info.items():
        st_lbl, pr = _segc_r232_status(v["accession"], look)
        r232_of[g] = st_lbl
        prio_of[g] = pr

    owners, later = query_owners_and_later(
        Path(records_parquet), owners_parquet, later_inputs, Path(work), threads=threads, memory_limit=memory_limit
    )
    already_held = set(owners) | set(later)

    distinct_uids: dict[str, list[tuple[bytes, int]]] = {g: [] for g in member_info}
    seen_in_genome: dict[str, set[bytes]] = {g: set() for g in member_info}
    pf = pq.ParquetFile(records_parquet)
    for batch in pf.iter_batches(batch_size=PARQUET_FLUSH, columns=["member", "contig_uid", "length"]):
        for m, cu, ln in zip(
            batch.column(0).to_pylist(), batch.column(1).to_pylist(), batch.column(2).to_pylist()
        ):
            g = dna_members.get(m)
            if g is not None:
                b_cu = bytes(cu)
                if b_cu not in seen_in_genome[g]:
                    seen_in_genome[g].add(b_cu)
                    distinct_uids[g].append((b_cu, int(ln)))
    del seen_in_genome

    guid_hex = {g: ids.genome_uid([cu for cu, _ in distinct_uids[g]]).hex() for g in distinct_uids}
    ranked = sorted(distinct_uids, key=lambda g: (prio_of[g], guid_hex[g], g))

    seen_all = set(already_held)
    total_new = 0
    for g in ranked:
        for cu, ln in distinct_uids[g]:
            if cu not in seen_all:
                seen_all.add(cu)
                total_new += ln
    del seen_all

    genome_to_stage: dict[str, str] = {}
    deferred_rows: list[tuple] = []
    if total_new <= max_new_bases:
        for g in ranked:
            genome_to_stage[g] = "SEGC1"
        plan_info = {
            "split": False,
            "total_new_bases": total_new,
            "stages": {"SEGC1": total_new},
            "deferred_genomes": 0,
            "deferred_total_bases": 0,
            "deferred_new_bases": 0,
            "_deferred_rows": deferred_rows,
        }
    else:
        seen_sel = set(already_held)
        acc_a = 0
        acc_b = 0
        phase = "A"
        deferred_candidates: list[tuple[int, str]] = []
        for rank_idx, g in enumerate(ranked):
            inc_sel = sum(ln for cu, ln in distinct_uids[g] if cu not in seen_sel)
            if phase == "A":
                if acc_a + inc_sel <= max_new_bases:
                    genome_to_stage[g] = "SEGC1A"
                    acc_a += inc_sel
                    seen_sel.update(cu for cu, _ in distinct_uids[g])
                    continue
                phase = "B"
            if phase == "B":
                if acc_b + inc_sel <= max_new_bases:
                    genome_to_stage[g] = "SEGC1B"
                    acc_b += inc_sel
                    seen_sel.update(cu for cu, _ in distinct_uids[g])
                    continue
                phase = "DEFER"
            deferred_candidates.append((rank_idx, g))

        seen_after = set(seen_sel)
        def_total_bp = 0
        def_new_bp = 0
        for rank_idx, g in deferred_candidates:
            v = member_info[g]
            held_prior = sum(ln for cu, ln in distinct_uids[g] if cu in seen_sel)
            inc_def = 0
            for cu, ln in distinct_uids[g]:
                if cu not in seen_after:
                    seen_after.add(cu)
                    inc_def += ln
            def_total_bp += v["bases"]
            def_new_bp += inc_def
            deferred_rows.append(
                (
                    rank_idx,
                    v["member"],
                    g,
                    guid_hex[g],
                    v["accession"],
                    r232_of[g],
                    v["records"],
                    v["bases"],
                    held_prior,
                    inc_def,
                )
            )
        plan_info = {
            "split": True,
            "total_new_bases": total_new,
            "stages": {"SEGC1A": acc_a, "SEGC1B": acc_b},
            "deferred_genomes": len(deferred_rows),
            "deferred_total_bases": def_total_bp,
            "deferred_new_bases": def_new_bp,
            "_deferred_rows": deferred_rows,
        }

    member_to_stage = {member_info[g]["member"]: st for g, st in genome_to_stage.items()}
    return member_to_stage, left_out, plan_info


def stage_segc1(
    *,
    tar_path: Path,
    census_tsv: Path,
    records_parquet: Path,
    meta_out: Path,
    fasta_out: Path,
    index_dir: Path | None = None,
    owners_parquet: Path | None = None,
    later_inputs: dict[str, Path] | None = None,
    inputs_home: Path = Path("/tmp/if2453/s2/inputs"),
    work: Path | None = None,
    max_new_bases: int = MAX_SEGC1_NEW_BASES,
    min_stor_bytes: int = MIN_STOR_BYTES,
    workers: int = 1,
    threads: int = 2,
    memory_limit: str = "6GB",
) -> dict:
    work_dir = Path(work) if work is not None else Path(meta_out) / f".SEGC1.work.{os.getpid()}"
    work_dir.mkdir(parents=True, exist_ok=True)

    member_to_stage, all_left_out, plan_info = plan_segc1_split(
        census_tsv=census_tsv,
        records_parquet=records_parquet,
        owners_parquet=owners_parquet,
        later_inputs=later_inputs,
        work=work_dir,
        index_dir=index_dir,
        max_new_bases=max_new_bases,
        threads=threads,
        memory_limit=memory_limit,
    )
    deferred_rows: list[tuple] = plan_info.pop("_deferred_rows", [])
    stage_names = list(plan_info["stages"])

    pool = ProcessPoolExecutor(max_workers=workers, max_tasks_per_child=TASKS_PER_CHILD) if workers > 1 else None
    pending_gc: list[tuple[str, str, object]] = []

    state = {
        st: {
            "prok_order": [],
            "genome_meta": {},
            "contigs": {},
            "gc_results": {},
            "used_names": set(),
            "n_renamed": 0,
            "member_comp": Counter(),
            "fa_path": work_dir / f".{st.lower()}_mags.fna.gz.partial",
        }
        for st in stage_names
    }
    writers = {st: ParallelBgzfWriter(state[st]["fa_path"], pool=pool) for st in stage_names}

    def submit_gc(st: str, g: str, seqs: list[bytes]) -> None:
        if pool is None:
            state[st]["gc_results"][g] = c58.screen_genetic_code(seqs, "", screen_max_bp=500_000)
            return
        pending_gc.append((st, g, pool.submit(c58._screen_worker, (g, seqs, "", 500_000))))
        while len(pending_gc) >= 4 * workers:
            st0, g0, fut = pending_gc.pop(0)
            state[st0]["gc_results"][g0] = fut.result()[1]

    try:
        for name, _sz, is_dir, fh, _tp in iter_input_entries(Path(tar_path)):
            if is_dir or fh is None or name not in member_to_stage:
                continue
            st = member_to_stage[name]
            sdict = state[st]
            comp, stream = open_member(fh)
            if stream is None:
                raise Refused(f"{name}: unsupported compression {comp}")
            sdict["member_comp"][comp] += 1
            recs = read_records(stream, name)
            if not recs:
                raise Refused(f"{name}: empty DNA member")
            g = stem_of(name)
            w = writers[st]
            for hdr, seq in recs:
                first = hdr.split(None, 1)[0] if hdr.strip() else ""
                if not first.startswith(g + "_"):
                    hdr = f"{g}|{hdr}"
                    sdict["n_renamed"] += 1
                first = hdr.split(None, 1)[0]
                if first in sdict["used_names"]:
                    raise Refused(f"contig name {first} occurs twice in {st}")
                sdict["used_names"].add(first)
                w.write(b"\n".join(fasta.format_record(hdr, seq, 80)) + b"\n")
            sdict["contigs"][g] = (b"".join(ids.contig_uid(s) for _, s in recs), [len(s) for _, s in recs])
            sdict["genome_meta"][g] = {
                "source_group": "SEGC1",
                "kind": "prokaryote",
                "quality": "mag_mq",
                "taxonomy": "",
                "completeness": "",
                "contamination": "",
                "accession": extract_insdc_accession(g),
            }
            sdict["prok_order"].append(g)
            submit_gc(st, g, [s for _, s in recs])

        while pending_gc:
            st0, g0, fut = pending_gc.pop(0)
            state[st0]["gc_results"][g0] = fut.result()[1]
    finally:
        for w in writers.values():
            w.close()
        if pool is not None:
            pool.shutdown(wait=True, cancel_futures=True)

    cur_later = dict(later_inputs or {})
    stage_reports: dict[str, dict] = {}
    for idx, st in enumerate(stage_names):
        sdict = state[st]
        fname = f"{st.lower()}_mags.fna.gz"
        src_info = {
            **SEGC1_SOURCE_BASE,
            "source_release": (
                f"Second Extremophile Genome Catalogue (SEGC1, 01.MAG.tar.xz{', tranche ' + st[-1] if len(stage_names) > 1 else ''}); "
                "staged by c88_segc1_ghm1_arc2_inputs.py"
            ),
        }
        rep = _finalize_stage(
            stage=st,
            prok_order=sdict["prok_order"],
            other_order=[],
            genome_meta=sdict["genome_meta"],
            contigs=sdict["contigs"],
            gc_results=sdict["gc_results"],
            object_specs=[(fname, sdict["fa_path"], src_info, SEGC1_RETRIEVED)],
            left_out=all_left_out if idx == 0 else [],
            skipped_conflicts=[],
            n_renamed=sdict["n_renamed"],
            member_comp=sdict["member_comp"],
            index_dir=index_dir,
            meta_out=meta_out,
            fasta_out=fasta_out,
            owners_parquet=owners_parquet,
            later_inputs=cur_later,
            inputs_home=inputs_home,
            work_dir=work_dir,
            min_stor_bytes=min_stor_bytes,
            threads=threads,
            memory_limit=memory_limit,
        )
        stage_reports[st] = rep
        cur_later[st] = Path(meta_out) / st

    deferred_meta: dict | None = None
    if deferred_rows:
        tmp_def = work_dir / f".SEGC_left_for_later.tsv.gz.tmp.{os.getpid()}"
        _write_gzip_tsv_deterministic(tmp_def, SEGC_LEFT_HEAD, deferred_rows)
        sz = tmp_def.stat().st_size
        if sz >= min_stor_bytes:
            dst_def = Path(fasta_out) / "SEGC1" / "SEGC_left_for_later.tsv.gz"
            dst_def.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(tmp_def), str(dst_def))
        else:
            dst_def = Path(meta_out) / "SEGC_left_for_later.tsv.gz"
            dst_def.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(tmp_def), str(dst_def))
            if "SEGC1A" in stage_reports:
                copy_a = Path(meta_out) / "SEGC1A" / "SEGC_left_for_later.tsv.gz"
                shutil.copyfile(dst_def, copy_a)
                def_sha = ids.sha256_file(copy_a).hex()
                stage_reports["SEGC1A"]["sha256"]["SEGC_left_for_later.tsv.gz"] = def_sha
                stage_reports["SEGC1A"]["bytes"]["SEGC_left_for_later.tsv.gz"] = sz
        deferred_meta = {
            "path": str(dst_def),
            "bytes": sz,
            "sha256": ids.sha256_file(dst_def).hex(),
            "genomes": len(deferred_rows),
            "bases_total": plan_info["deferred_total_bases"],
            "bases_marginal_new": plan_info["deferred_new_bases"],
        }

    if work is None:
        shutil.rmtree(work_dir, ignore_errors=True)
    return {"plan": plan_info, "stages": stage_reports, "deferred": deferred_meta}


# ==================================================================================================================
# 8. `skani` `>= 96%` ANI wrapper (`<= 4` threads) and `.conf` template renderer
# ==================================================================================================================

MAX_SKETCH_BATCH_BYTES = 2_500_000_000


def _sketch_grouped_records(
    records_iter,
    out_sketch_root: Path,
    work_fna_dir: Path,
    *,
    threads: int,
    max_batch_bytes: int = MAX_SKETCH_BATCH_BYTES,
) -> tuple[list[Path], dict[str, str], float]:
    """Stream `(genome_id, acc_bytes, seq_bytes, is_genome_complete)` items, writing temporary `.fna` files under
    `work_fna_dir`, running `skani sketch` whenever completed `.fna` files reach `max_batch_bytes`, and unlinking
    every `.fna` file immediately so `/tmp` usage stays bounded at `~max_batch_bytes`."""
    work_fna_dir.mkdir(parents=True, exist_ok=True)
    out_sketch_root.mkdir(parents=True, exist_ok=True)
    files: dict[str, Path] = {}
    sizes: dict[str, int] = {}
    used_names: set[str] = set()
    handles: dict[str, io.BufferedWriter] = {}
    ready: list[Path] = []
    ready_bytes = 0
    part_dirs: list[Path] = []
    path_to_genome: dict[str, str] = {}
    sketch_cpu = 0.0

    def flush_ready() -> None:
        nonlocal ready_bytes, sketch_cpu
        if not ready:
            return
        for p in ready:
            for g_k, f_v in list(handles.items()):
                if files.get(g_k) == p:
                    f_v.close()
                    handles.pop(g_k, None)
        part = out_sketch_root / f"part_{len(part_dirs):03d}"
        lst = work_fna_dir / "batch.txt"
        lst.write_text("".join(f"{p}\n" for p in sorted(map(str, ready))), encoding="utf-8")
        t0 = c39_ani.child_cpu()
        subprocess.run(
            ["skani", "sketch", "--separate-sketches", "-t", str(threads), "-l", str(lst), "-o", str(part)],
            check=True,
        )
        sketch_cpu += c39_ani.child_cpu() - t0
        lst.unlink(missing_ok=True)
        for p in ready:
            p.unlink(missing_ok=True)
        ready.clear()
        ready_bytes = 0
        part_dirs.append(part)

    try:
        for g, acc_b, seq_b, done in records_iter:
            p = files.get(g)
            if p is None:
                fname = re.sub(r"[^A-Za-z0-9_.-]", "_", g) + ".fna"
                if fname in used_names:
                    raise Refused(f"two genomes would share sketch filename {fname}")
                used_names.add(fname)
                p = work_fna_dir / fname
                files[g] = p
                sizes[g] = 0
                path_to_genome[str(p)] = g
            fh = handles.get(g)
            if fh is None:
                fh = open(p, "ab")
                handles[g] = fh
                if len(handles) > 64:
                    k0 = next(iter(handles))
                    handles.pop(k0).close()
            fh.write(b">" + acc_b + b"\n" + seq_b + b"\n")
            sizes[g] += len(seq_b)
            if done:
                h_done = handles.pop(g, None)
                if h_done is not None:
                    h_done.close()
                ready.append(p)
                ready_bytes += sizes[g]
                if ready_bytes >= max_batch_bytes:
                    flush_ready()
        # Flush any genomes whose expected record count was not exhausted (e.g., partial FASTA)
        ready_set = set(ready)
        for g, p in files.items():
            if p.is_file() and p not in ready_set:
                h_rem = handles.pop(g, None)
                if h_rem is not None:
                    h_rem.close()
                ready.append(p)
                ready_bytes += sizes[g]
        flush_ready()
    finally:
        for fh in handles.values():
            fh.close()
        shutil.rmtree(work_fna_dir, ignore_errors=True)
    return part_dirs, path_to_genome, round(sketch_cpu, 1)


def _sketch_stage_genomes(
    meta: Path,
    fasta_paths: list[Path],
    out_sketch_root: Path,
    work_fna_dir: Path,
    *,
    keep: set[str] | None,
    unlisted: list[str] | None,
    threads: int,
    max_batch_bytes: int = MAX_SKETCH_BATCH_BYTES,
) -> tuple[list[Path], dict[str, str], float]:
    first: dict[str, str] = {}
    rem: Counter = Counter()
    with open(c81._records_tsv(Path(meta)), newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        col = "genome" if "genome" in (rd.fieldnames or []) else "genome_id"
        for r in rd:
            cu = r["contig_uid"]
            if cu not in first:
                g = r[col]
                first[cu] = g
                if keep is None or g in keep:
                    rem[g] += 1

    seen_uids: set[str] = set()

    def gen():
        for p in fasta_paths:
            for r in fasta.iter_records(Path(p)):
                cu = ids.contig_uid(r.seq).hex()
                g = first.get(cu)
                if g is None:
                    if unlisted is None:
                        raise Refused(f"{fasta_paths[0]}: record {r.accession} is in no genome of {meta}/records.tsv")
                    unlisted.append(r.accession)
                    continue
                if keep is not None and g not in keep:
                    continue
                if cu in seen_uids:
                    continue
                seen_uids.add(cu)
                rem[g] -= 1
                yield g, r.accession.encode("utf-8"), r.seq, (rem[g] <= 0)

    return _sketch_grouped_records(
        gen(), out_sketch_root, work_fna_dir, threads=threads, max_batch_bytes=max_batch_bytes
    )


def _sketch_archaea_refs(
    fna: Path,
    list_tsv: Path,
    out_sketch_root: Path,
    work_fna_dir: Path,
    *,
    threads: int,
    max_batch_bytes: int = MAX_SKETCH_BATCH_BYTES,
) -> tuple[list[Path], dict[str, str], float]:
    want: dict[int, tuple[str, bool]] = {}
    with open(list_tsv, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            start = int(r["first_record"])
            cnt = int(r["records"])
            for i in range(start, start + cnt):
                want[i] = (r["genome"], i == start + cnt - 1)

    def gen():
        for i, r in enumerate(fasta.iter_records(Path(fna))):
            item = want.get(i)
            if item is not None:
                yield item[0], r.accession.encode("utf-8"), r.seq, item[1]

    return _sketch_grouped_records(
        gen(), out_sketch_root, work_fna_dir, threads=threads, max_batch_bytes=max_batch_bytes
    )


def ani(
    meta: Path,
    fasta_paths: list[Path],
    out: Path,
    *,
    refs: dict[str, tuple[Path, list[Path], tuple | None]],
    archaea: tuple[Path, Path] | None,
    threads: int = 4,
    label: str = "Q",
    query_pick: tuple[str, tuple[str, ...]] | None = None,
    ref_cache: Path | None = None,
    max_batch_bytes: int = MAX_SKETCH_BATCH_BYTES,
) -> dict:
    """Run `skani dist` (`<= 4` threads, `--min-af 50`, `ANI >= 96%` over larger AF `>= 50%`) per reference group,
    sketching query and reference FASTAs in bounded `<= max_batch_bytes` chunks and deleting `<out>/work` on exit."""
    threads = max(1, min(int(threads), 4))
    out = Path(out)
    work = out / "work"
    shutil.rmtree(work, ignore_errors=True)
    out.mkdir(parents=True, exist_ok=True)
    work.mkdir(parents=True, exist_ok=True)
    try:
        q_keep = c83.genomes_where(Path(meta), query_pick[0], set(query_pick[1])) if query_pick else None
        q_parts, query_of, q_sketch_cpu = _sketch_stage_genomes(
            Path(meta),
            list(fasta_paths),
            work / "q_sketch",
            work / label,
            keep=q_keep,
            unlisted=[],
            threads=threads,
            max_batch_bytes=max_batch_bytes,
        )

        q_sketches = [str(sp) for part in q_parts for sp in sorted(part.glob("*.sketch"))]
        q_list_txt = work / "q_sketches.txt"
        if q_sketches:
            q_list_txt.write_text("".join(f"{s}\n" for s in q_sketches), encoding="utf-8")

        groups: list[tuple[str, object]] = [(n, v) for n, v in refs.items()]
        if archaea is not None:
            groups.append(("r226_archaea", None))
        res: dict = {
            "queries": len(query_of),
            "query_sketch_parts": len(q_parts),
            "query_sketch_cpu_s": q_sketch_cpu,
            "threads": threads,
            "groups": {},
            "threshold": {"ani_min": c81.ANI_SAG, "af_min_larger_of_two": c81.AF_SAG},
        }
        hits_all = []
        for name, v in groups:
            cached_dir = (Path(ref_cache) / name) if ref_cache is not None else None
            cached_meta = (cached_dir / "cache_meta.json") if cached_dir is not None else None
            if cached_meta is not None and cached_meta.is_file():
                cmeta = json.loads(cached_meta.read_text(encoding="utf-8"))
                ref_of = {k: (val[0], val[1]) for k, val in cmeta["ref_of"].items()}
                r_parts = [cached_dir / "sketch" / p_name for p_name in cmeta["parts"]]
                entry = {
                    "references": cmeta["references"],
                    "records_in_no_genome": cmeta["records_in_no_genome"],
                    "picked_by": cmeta["picked_by"],
                    "from_cache": True,
                }
            else:
                unlisted: list[str] = []
                tmp_cdir = (
                    cached_dir.with_name(f".{name}.tmp.{os.getpid()}")
                    if cached_dir is not None
                    else (work / f"r_sketch_{name}")
                )
                shutil.rmtree(tmp_cdir, ignore_errors=True)
                sketch_sub = tmp_cdir / "sketch"
                if v is None:
                    assert archaea is not None
                    r_parts_raw, r_map, r_s_cpu = _sketch_archaea_refs(
                        archaea[0], archaea[1], sketch_sub, work / f"ref_{name}",
                        threads=threads, max_batch_bytes=max_batch_bytes,
                    )
                else:
                    m, fas, pick = v
                    keep = c83.genomes_where(m, pick[0], set(pick[1])) if pick else None
                    r_parts_raw, r_map, r_s_cpu = _sketch_stage_genomes(
                        m, fas, sketch_sub, work / f"ref_{name}",
                        keep=keep, unlisted=unlisted, threads=threads, max_batch_bytes=max_batch_bytes,
                    )
                ref_of = {p_str: (name, g) for p_str, g in r_map.items()}
                entry = {
                    "references": len(ref_of),
                    "records_in_no_genome": len(unlisted),
                    "picked_by": list(v[2]) if v is not None and v[2] else None,
                    "ref_sketch_cpu_s": r_s_cpu,
                    "from_cache": False,
                }
                if cached_dir is not None and r_parts_raw:
                    (tmp_cdir / "cache_meta.json").write_text(
                        json.dumps(
                            {
                                "ref_of": {k: [val[0], val[1]] for k, val in ref_of.items()},
                                "parts": [p.name for p in r_parts_raw],
                                "references": len(ref_of),
                                "records_in_no_genome": len(unlisted),
                                "picked_by": entry["picked_by"],
                            }
                        ),
                        encoding="utf-8",
                    )
                    cached_dir.parent.mkdir(parents=True, exist_ok=True)
                    if cached_dir.exists():
                        shutil.rmtree(tmp_cdir, ignore_errors=True)
                    else:
                        os.replace(tmp_cdir, cached_dir)
                    r_parts = [cached_dir / "sketch" / p.name for p in r_parts_raw]
                else:
                    r_parts = r_parts_raw

            if r_parts and q_sketches:
                r_sketches = [str(sp) for part in r_parts for sp in sorted(part.glob("*.sketch"))]
                r_list_txt = work / f"r_sketches_{name}.txt"
                r_list_txt.write_text("".join(f"{s}\n" for s in r_sketches), encoding="utf-8")
                table = out / f"vs_{name}.tsv"
                t0 = c39_ani.child_cpu()
                subprocess.run(
                    [
                        "skani", "dist", "-t", str(threads), "--min-af", str(c81.AF_SAG),
                        "--ql", str(q_list_txt), "--rl", str(r_list_txt), "-o", str(table),
                    ],
                    check=True,
                )
                r_list_txt.unlink(missing_ok=True)
                entry["cpu_s"] = round(c39_ani.child_cpu() - t0, 1)
                h = c81.best_hits(table, query_of, ref_of)
                entry["meet"] = len(h)
                hits_all.append(h)
            else:
                entry["meet"] = 0
            if cached_dir is None:
                shutil.rmtree(work / f"r_sketch_{name}", ignore_errors=True)
            res["groups"][name] = entry

        best = c81.merge_best(hits_all)
        c81._write_tsv(
            out / "ani_hits.tsv",
            ["genome", "stage", "ref_genome", "ani", "af"],
            [(g, h["stage"], h["genome"], h["ani"], h["af"]) for g, h in sorted(best.items())],
        )
        res["meet"] = len(best)
        res["meet_by_stage"] = dict(sorted(Counter(h["stage"] for h in best.values()).items()))
        (out / "summary.json").write_text(json.dumps(res, indent=1, sort_keys=True) + "\n", encoding="utf-8")
        return res
    finally:
        shutil.rmtree(work, ignore_errors=True)


def render_conf_template(
    *,
    stage: str,
    header_lines: list[str],
    note: str,
    sums: list[tuple[str, str]],
    new_bases: int,
    after: str = "GBRMGD",
    held_by: dict[str, int] | None = None,
    genecall_mode: str | None = None,
    staging_comment_lines: list[str] | None = None,
    expect_comment_lines: list[str] | None = None,
) -> str:
    lines = [f"# {ln.lstrip('# ').rstrip()}" for ln in header_lines]
    lines.append("# PRE-BUILD TEMPLATE (promoted to stages/ when the r26.11.6 chain order is fixed).")
    lines.append("# Read by stage_driver.sh through `stage_est.py conf`; every value is from the note below unless said.")
    lines.append(f"STAGE={stage}")
    lines.append(f"NOTE={note}")
    for cln in staging_comment_lines or []:
        lines.append(f"# {cln.lstrip('# ').rstrip()}")
    lines.append(f"INPUTS=/tmp/if2453/s2/inputs/{stage}")
    for sha, fname in sums:
        lines.append(f"SUM={sha} {fname}")
    if new_bases <= ANNOTATED_MAX_NEW_BASES:
        lines.append("# Net-new bases <= 1.5 Gbp: full Pfam 38.2 gathering scan + CRISPR (card C-88).")
        lines.append("DEPTH=annotated")
        lines.append("LIBRARY=pfam 38.2 gathering")
    else:
        lines.append("# Net-new bases > 1.5 Gbp: gene calls + CRISPR (card C-88).")
        lines.append("DEPTH=called")
    if genecall_mode and genecall_mode != "default":
        lines.append(f"GENECALL_MODE={genecall_mode}")
    lines.append("CRISPR=yes")
    lines.append(f"AFTER={after}")
    for eln in expect_comment_lines or []:
        lines.append(f"# {eln.lstrip('# ').rstrip()}")
    for owner, cnt in sorted((held_by or {}).items()):
        if cnt > 0:
            lines.append(f"EXPECT=held_by {owner} {cnt} {note}")
    lines.append("# Whole contigs (DEC-60 (1)). No JUDGE or ACCEPTED line.")
    return "\n".join(lines) + "\n"


# ==================================================================================================================
# 9. CLI entry point
# ==================================================================================================================

def _emit(rep: dict, out_path: Path | None) -> None:
    txt = json.dumps(rep, indent=1, sort_keys=True)
    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(txt + "\n", encoding="utf-8")
    print(txt)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Stage ARC2, GHM1, and SEGC1 for r26.11.6 (card C-88, DEC-88)")
    sub = ap.add_subparsers(dest="cmd", required=True)

    oi = sub.add_parser("owners-index")
    oi.add_argument("--root", type=Path, default=Path("/tmp/if2453/r10/root"))
    oi.add_argument("--inputs-home", type=Path, default=Path("/tmp/if2453/s2/inputs"))
    oi.add_argument("--out-parquet", type=Path, required=True)
    oi.add_argument("--work", type=Path, required=True)
    oi.add_argument("--threads", type=int, default=2)
    oi.add_argument("--memory-limit", default="8GB")
    oi.add_argument("--report-out", type=Path, default=None)

    ce = sub.add_parser("census")
    ce.add_argument("path", type=Path)
    ce.add_argument("out_tsv", type=Path)
    ce.add_argument("--records-parquet", type=Path, default=None)
    ce.add_argument("--report-out", type=Path, default=None)

    sa = sub.add_parser("arc2-stage")
    sa.add_argument("--arc1-zip", type=Path, required=True)
    sa.add_argument("--arc1-xlsx", type=Path, default=None)
    sa.add_argument("--arc1-16s", type=Path, default=None)
    sa.add_argument("--asg2-dir", type=Path, required=True)
    sa.add_argument("--avgd-dir", type=Path, required=True)
    sa.add_argument("--meth-dir", type=Path, required=True)
    sa.add_argument("--index-dir", type=Path, default=Path("/tmp/if2453/c74/index"))
    sa.add_argument("--meta-out", type=Path, required=True)
    sa.add_argument("--fasta-out", type=Path, required=True)
    sa.add_argument("--owners-parquet", type=Path, required=True)
    sa.add_argument("--later", action="append", default=[], metavar="NAME=DIR")
    sa.add_argument("--inputs-home", type=Path, default=Path("/tmp/if2453/s2/inputs"))
    sa.add_argument("--work", type=Path, required=True)
    sa.add_argument("--workers", type=int, default=4)
    sa.add_argument("--threads", type=int, default=2)
    sa.add_argument("--memory-limit", default="6GB")
    sa.add_argument("--report-out", type=Path, default=None)

    sg = sub.add_parser("ghm1-stage")
    sg.add_argument("--ghm-tar", type=Path, required=True)
    sg.add_argument("--ghm-xlsx", type=Path, default=None)
    sg.add_argument("--vhm-path", action="append", default=[], type=Path)
    sg.add_argument("--wus-tar", type=Path, required=True)
    sg.add_argument("--wus-meta-tsv", type=Path, default=None)
    sg.add_argument("--index-dir", type=Path, default=Path("/tmp/if2453/c74/index"))
    sg.add_argument("--meta-out", type=Path, required=True)
    sg.add_argument("--fasta-out", type=Path, required=True)
    sg.add_argument("--owners-parquet", type=Path, required=True)
    sg.add_argument("--later", action="append", default=[], metavar="NAME=DIR")
    sg.add_argument("--inputs-home", type=Path, default=Path("/tmp/if2453/s2/inputs"))
    sg.add_argument("--work", type=Path, required=True)
    sg.add_argument("--workers", type=int, default=4)
    sg.add_argument("--threads", type=int, default=2)
    sg.add_argument("--memory-limit", default="6GB")
    sg.add_argument("--report-out", type=Path, default=None)

    ss = sub.add_parser("segc1-stage")
    ss.add_argument("--tar-path", type=Path, required=True)
    ss.add_argument("--census-tsv", type=Path, required=True)
    ss.add_argument("--records-parquet", type=Path, required=True)
    ss.add_argument("--index-dir", type=Path, default=Path("/tmp/if2453/c74/index"))
    ss.add_argument("--meta-out", type=Path, required=True)
    ss.add_argument("--fasta-out", type=Path, required=True)
    ss.add_argument("--owners-parquet", type=Path, required=True)
    ss.add_argument("--later", action="append", default=[], metavar="NAME=DIR")
    ss.add_argument("--inputs-home", type=Path, default=Path("/tmp/if2453/s2/inputs"))
    ss.add_argument("--work", type=Path, required=True)
    ss.add_argument("--max-new-bases", type=int, default=MAX_SEGC1_NEW_BASES)
    ss.add_argument("--workers", type=int, default=4)
    ss.add_argument("--threads", type=int, default=2)
    ss.add_argument("--memory-limit", default="6GB")
    ss.add_argument("--report-out", type=Path, default=None)

    rc = sub.add_parser("reconcile-codes")
    rc.add_argument("--stage", required=True)
    rc.add_argument("--meta-dir", type=Path, required=True)
    rc.add_argument("--stage-report-json", type=Path, default=None)
    rc.add_argument("--report-out", type=Path, default=None)

    an = sub.add_parser("ani")
    an.add_argument("meta", type=Path)
    an.add_argument("fasta", help="FASTA[,FASTA]")
    an.add_argument("out", type=Path)
    an.add_argument("--ref", action="append", default=[], metavar="NAME=META_DIR:FASTA[,FASTA][@COLUMN=V1|V2]")
    an.add_argument("--archaea", default="", metavar="FASTA:LIST_TSV")
    an.add_argument("--query-pick", default="", metavar="COLUMN=V1|V2")
    an.add_argument("--ref-cache", type=Path, default=None)
    an.add_argument("--threads", type=int, default=4)
    an.add_argument("--label", default="Q")
    an.add_argument("--report-out", type=Path, default=None)

    a = ap.parse_args(argv)
    try:
        if a.cmd == "owners-index":
            rep = build_owners_index(
                root=a.root,
                root_stages=a29.ROOT_STAGES,
                stage_dirs=default_56_stage_dirs(a.inputs_home),
                out_parquet=a.out_parquet,
                work=a.work,
                threads=a.threads,
                memory_limit=a.memory_limit,
            )
            _emit(rep, a.report_out)
            return 0
        if a.cmd == "census":
            rep = census(a.path, a.out_tsv, records_parquet=a.records_parquet)
            _emit(rep, a.report_out)
            return 0
        if a.cmd == "reconcile-codes":
            rep = reconcile_stage_codes(a.stage, a.meta_dir, a.stage_report_json)
            _emit(rep, a.report_out)
            return 0 if rep["s2_check"]["exit"] == 0 and rep["s2_check"]["problems"] == [] else 1
        if a.cmd == "ani":
            refs = {}
            for k, v in c81._pairs(a.ref, "--ref").items():
                v, _, pick = v.partition("@")
                m, _, fas = v.partition(":")
                if not m or not fas:
                    raise Refused(f"--ref {k}={v}: expected NAME=META_DIR:FASTA[,FASTA][@COLUMN=V1|V2]")
                p = None
                if pick:
                    col, _, vals = pick.partition("=")
                    p = (col, tuple(vals.split("|")))
                refs[k] = (Path(m), [Path(x) for x in fas.split(",") if x], p)
            arc = None
            if a.archaea:
                fa, _, lst = a.archaea.partition(":")
                arc = (Path(fa), Path(lst))
            qpick = None
            if a.query_pick:
                col, _, vals = a.query_pick.partition("=")
                qpick = (col, tuple(vals.split("|")))
            fa_list = (
                [Path(o["path"]) for o in json.loads((a.meta / "objects_staging.json").read_text(encoding="utf-8"))]
                if a.fasta == "@staging"
                else [Path(x) for x in a.fasta.split(",") if x]
            )
            rep = ani(
                a.meta,
                fa_list,
                a.out,
                refs=refs,
                archaea=arc,
                threads=min(a.threads, 4),
                label=a.label,
                query_pick=qpick,
                ref_cache=a.ref_cache,
            )
            _emit(rep, a.report_out)
            return 0

        later = {k: Path(v) for k, v in c81._pairs(a.later, "--later").items()}
        if a.cmd == "arc2-stage":
            rep = stage_arc2(
                arc1_zip=a.arc1_zip,
                arc1_xlsx=a.arc1_xlsx,
                arc1_16s=a.arc1_16s,
                asg2_dir=a.asg2_dir,
                avgd_dir=a.avgd_dir,
                meth_dir=a.meth_dir,
                index_dir=a.index_dir,
                meta_out=a.meta_out,
                fasta_out=a.fasta_out,
                owners_parquet=a.owners_parquet,
                later_inputs=later,
                inputs_home=a.inputs_home,
                work=a.work,
                workers=min(a.workers, 4),
                threads=a.threads,
                memory_limit=a.memory_limit,
            )
            rep["s2_check"] = c81._check("ARC2", a.meta_out / "ARC2")
            _emit(rep, a.report_out)
            return 0 if rep["s2_check"]["exit"] == 0 and rep["s2_check"]["problems"] == [] else 1

        if a.cmd == "ghm1-stage":
            rep = stage_ghm1(
                ghm_tar=a.ghm_tar,
                ghm_xlsx=a.ghm_xlsx,
                vhm_paths=a.vhm_path,
                wus_tar=a.wus_tar,
                wus_meta_tsv=a.wus_meta_tsv,
                index_dir=a.index_dir,
                meta_out=a.meta_out,
                fasta_out=a.fasta_out,
                owners_parquet=a.owners_parquet,
                later_inputs=later,
                inputs_home=a.inputs_home,
                work=a.work,
                workers=min(a.workers, 4),
                threads=a.threads,
                memory_limit=a.memory_limit,
            )
            rep["s2_check"] = c81._check("GHM1", a.meta_out / "GHM1")
            _emit(rep, a.report_out)
            return 0 if rep["s2_check"]["exit"] == 0 and rep["s2_check"]["problems"] == [] else 1

        if a.cmd == "segc1-stage":
            rep = stage_segc1(
                tar_path=a.tar_path,
                census_tsv=a.census_tsv,
                records_parquet=a.records_parquet,
                index_dir=a.index_dir,
                meta_out=a.meta_out,
                fasta_out=a.fasta_out,
                owners_parquet=a.owners_parquet,
                later_inputs=later,
                inputs_home=a.inputs_home,
                work=a.work,
                max_new_bases=a.max_new_bases,
                workers=min(a.workers, 4),
                threads=a.threads,
                memory_limit=a.memory_limit,
            )
            ok = True
            for st in rep["stages"]:
                chk = c81._check(st, a.meta_out / st)
                rep["stages"][st]["s2_check"] = chk
                if chk["exit"] != 0 or chk["problems"] != []:
                    ok = False
            _emit(rep, a.report_out)
            return 0 if ok else 1
        return 2
    except Refused as exc:
        print(f"refused: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
