#!/usr/bin/env python3
"""Card C-92 (DEC-59, DEC-60, DEC-65, DEC-79..DEC-84, DEC-88, DEC-95, DEC-98): stage tower-landed
extreme-niche prokaryote (`EXT2`, or `EXT2A` + `EXT2B` if net-new bases exceed 40 Gbp) and
environmental DNA virome (`PHG2`, or `PHG2A` + `PHG2B` if net-new bases exceed 40 Gbp) cohorts on
`wilkcomp02` for `r26.12.2`.

Subcommands:
    python c92_ext2_phg2_inputs.py census PATH [PATH ...] [--out JSON]
    python c92_ext2_phg2_inputs.py ext2-stage --dir SUB=DIR ... --index-dir DIR
        --meta-out DIR --fasta-out DIR [--unrelayed MEMBER:BYTES:SHA256:REASON ...] [common options]
    python c92_ext2_phg2_inputs.py phg2-stage --dir SUB=DIR ... --index-dir DIR
        --meta-out DIR --fasta-out DIR [--unrelayed MEMBER:BYTES:SHA256:REASON ...] [common options]
    python c92_ext2_phg2_inputs.py derep-mags --arc SUB=ARCHIVE ... --work DIR
        --out-json FILE --out-deferred FILE.tsv.gz [--threads 4]
    python c92_ext2_phg2_inputs.py stage-ani META_DIR OUT_DIR --fasta FASTA ...
        --ref STAGE=META_DIR:FASTA[,FASTA] [--threads 4] [--work DIR] [--report-out JSON]
"""

from __future__ import annotations

import argparse
import array
import bz2
import contextlib
import csv
import gzip
import hashlib
import io
import json
import lzma
import os
import re
import shutil
import subprocess
import sys
import tarfile
import warnings
import zipfile
import zlib
from collections import Counter
from collections.abc import Iterable, Iterator, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import a26_r26_11_4_chain as a26  # noqa: E402
import c39_ani  # noqa: E402
import c58_sags_symbionts_niche as c58  # noqa: E402
import c78_compact_tower_sets as c78  # noqa: E402
import c81_gwv1_sag3_wet1 as c81  # noqa: E402
import make_inputs  # noqa: E402
import r232_index  # noqa: E402
from biobox import ids  # noqa: E402
from biobox.l1 import genecall  # noqa: E402

csv.field_size_limit(1 << 30)
Refused = make_inputs.Refused

ROOT_STAGES: tuple[str, ...] = (
    "S1", "P1", "P2", "P3", "P4", "P5", "P6", "H1", "PL1", "C5", "V1", "G1", "SPX1",
)
R26_11_4_STAGES: tuple[str, ...] = tuple(s for s, _ in a26.R26_11_4_CHAIN)
R26_12_1_STAGES: tuple[str, ...] = (
    "GRARE1", "GRARE2", "GRARE3",
    "LR2", "SAG1", "NX1",
    "GV1", "EGV1", "ECE2", "MIR1",
    "SAG2",
    "DPN1", "SYM2", "LRP1", "MIR2",
    "MV2", "MVEUKV",
    "KAVHIFI", "INPH2604",
    "GWV1", "SAG3", "WET1",
    "RMD1", "GBRMGD",
)
PRIOR_R26_12_2_STAGES: tuple[str, ...] = (
    "O4", "GV2", "HROM1",
    "JGIUG1",
    "PROMGE1", "BBSAG1",
    "ARC2", "GHM1", "SEGC1A", "SEGC1B",
    "LR3A", "LR3B", "LR4WWA", "LR4WWB", "LR4WWC",
    "HOLOB1A", "HOLOB1B", "SYMPLNT1A", "SYMPLNT1B",
)

DEFAULT_R26_12_1_DIRS: dict[str, str] = {
    "GRARE1": "/tmp/if2453/c75/meta/GRARE1",
    "GRARE2": "/tmp/if2453/c75/meta/GRARE2",
    "GRARE3": "/tmp/if2453/c75/meta/GRARE3",
    "LR2": "/tmp/if2453/r19/LR2",
    "SAG1": "/tmp/if2453/c58/SAG1",
    "NX1": "/tmp/if2453/r20/NX1",
    "GV1": "/tmp/if2453/r23/GV1",
    "EGV1": "/tmp/if2453/c69/EGV1",
    "ECE2": "/tmp/if2453/c70/meta/ECE2",
    "MIR1": "/tmp/if2453/c70/meta/MIR1",
    "SAG2": "/tmp/if2453/c77/meta/SAG2",
    "DPN1": "/tmp/if2453/c78/meta/DPN1",
    "SYM2": "/tmp/if2453/c78/meta/SYM2",
    "LRP1": "/tmp/if2453/c78/meta/LRP1",
    "MIR2": "/tmp/if2453/c78/meta/MIR2",
    "MV2": "/tmp/if2453/c79/MV2",
    "MVEUKV": "/tmp/if2453/c79/MVEUKV",
    "KAVHIFI": "/tmp/if2453/c80/KAVHIFI",
    "INPH2604": "/tmp/if2453/c80/INPH2604",
    "GWV1": "/tmp/if2453/c81/meta/GWV1",
    "SAG3": "/tmp/if2453/c81/meta/SAG3",
    "WET1": "/tmp/if2453/c81/meta/WET1",
    "RMD1": "/tmp/if2453/c83/meta/RMD1",
    "GBRMGD": "/tmp/if2453/c83/meta/GBRMGD",
}
DEFAULT_PRIOR_R26_12_2_DIRS: dict[str, str] = {
    "O4": "/tmp/if2453/c86/meta/O4",
    "GV2": "/tmp/if2453/c86/meta/GV2",
    "HROM1": "/tmp/if2453/c86/meta/HROM1",
    "JGIUG1": "/tmp/if2453/c87/meta/JGIUG1",
    "PROMGE1": "/tmp/if2453/c89/meta/PROMGE1",
    "BBSAG1": "/tmp/if2453/c89/meta/BBSAG1",
    "ARC2": "/tmp/if2453/c88/meta/ARC2",
    "GHM1": "/tmp/if2453/c88/meta/GHM1",
    "SEGC1A": "/tmp/if2453/c88/meta/SEGC1A",
    "SEGC1B": "/tmp/if2453/c88/meta/SEGC1B",
    "LR3A": "/tmp/if2453/c90/meta/LR3A",
    "LR3B": "/tmp/if2453/c90/meta/LR3B",
    "LR4WWA": "/tmp/if2453/c90/meta/LR4WWA",
    "LR4WWB": "/tmp/if2453/c90/meta/LR4WWB",
    "LR4WWC": "/tmp/if2453/c90/meta/LR4WWC",
    "HOLOB1A": "/tmp/if2453/c91/meta/HOLOB1A",
    "HOLOB1B": "/tmp/if2453/c91/meta/HOLOB1B",
    "SYMPLNT1A": "/tmp/if2453/c91/meta/SYMPLNT1A",
    "SYMPLNT1B": "/tmp/if2453/c91/meta/SYMPLNT1B",
}

STOR_MIN_BYTES = 64 * 1024 * 1024  # AGENTS.md §7.3: >= 67,108,864 B on /stor
DEFAULT_MAX_STAGE_NEW_BP = 40_000_000_000  # 40 Gbp net-new cap per stage
ANNOTATED_MAX_NEW_BP = 1_500_000_000  # <= 1.5 Gbp -> DEPTH=annotated
MAX_PROKARYOTE_GENOME_BP = 20_000_000  # > 20 Mbp bin/assembly -> eukaryote C-60 filter
UNBINNED_MIN_CONTIG_BP = 5_000  # DEC-60 (1): >= 5,000 bp on unbinned metagenome contigs
VIRAL_CATALOG_MIN_RECORDS = 500  # archive FASTA with > 500 records is a multi-vOTU catalog
VIRAL_SCREEN_PER_SUB = 40
TASKS_PER_CHILD = 400
PARQUET_FLUSH = 250_000
BLOCK_BYTES = 4 << 20

IUPAC_BYTES = b"ACGTURYKMSWBDHVNacgturykmswbdhvn"
GAP_RE = re.compile(rb"[-.]")
PROTEIN_ONLY = set(b"EFILPQZJO*efilpqzjo")
CIRCULAR_RE = re.compile(r"circular", re.IGNORECASE)
PARTIAL_VIRAL_RE = re.compile(
    r"(?:\|\|\d+_partial\b|(?:^|[\s|;_=-])(?:partial|incomplete|fragment|truncated)(?:$|[\s|;_=-]))",
    re.IGNORECASE,
)
PRODIGAL_FFN_HDR_RE = re.compile(r"^[^\s#]+\s+#\s+\d+\s+#\s+\d+\s+#\s+-?1\s+#\s+ID=")
ACC_GCA_RE = re.compile(r"GC[AF]_\d{9}(?:\.\d+)?")
ACC_CNA_RE = re.compile(r"CNA\d{7,}(?:\.\d+)?")

FASTA_EXTS = (
    ".fa", ".fna", ".fasta", ".fas", ".ffn", ".faa", ".prt", ".fsa",
    ".fa.gz", ".fna.gz", ".fasta.gz", ".fas.gz", ".ffn.gz", ".faa.gz", ".prt.gz", ".fsa.gz",
    ".fa.bz2", ".fna.bz2", ".fasta.bz2", ".fa.xz", ".fna.xz", ".fasta.xz",
)
DNA_FASTA_EXTS = (
    ".fa", ".fna", ".fasta", ".fas", ".fsa",
    ".fa.gz", ".fna.gz", ".fasta.gz", ".fas.gz", ".fsa.gz",
    ".fa.bz2", ".fna.bz2", ".fasta.bz2", ".fa.xz", ".fna.xz", ".fasta.xz",
)
NON_SEQ_TABLE_EXTS = (
    ".tsv", ".csv", ".xlsx", ".xls", ".docx", ".pdf", ".md", ".json", ".yaml", ".yml",
    ".tsv.gz", ".csv.gz", ".txt", ".txt.gz", ".gff", ".gff3", ".gff.gz", ".gff3.gz",
    ".gbk", ".gbk.gz", ".nwk", ".tree", ".tre", ".sh", ".py", ".r",
)
NESTED_ARCHIVE_EXTS = (
    ".tar", ".tar.gz", ".tgz", ".tar.bz2", ".tbz2", ".tar.xz", ".txz", ".zip",
)

_CODE25_TAX_RE = re.compile(
    r"(patescibacter|saccharibacter|saccharimonad|gracilibacter|absconditabacter|"
    r"bd1-5|sr1|jaedam01|gn02|tm7|nanosynbacter|cpr)",
    re.IGNORECASE,
)
_CODE4_TAX_RE = re.compile(
    r"(hodgkinia|nasuia|zinderia|stammera|mycoplasma|ureaplasma|spiroplasma|mesoplasma|"
    r"entomoplasma|acholeplasma|phytoplasma|equivita|tapirivita|gorillivita|altericodex)",
    re.IGNORECASE,
)

_EUK_EXPLICIT_RE = re.compile(
    r"(?:^|[^a-z0-9])("
    r"d__eukaryota|k__fungi|k__metazoa|k__viridiplantae|eukaryot(?:a|e|ic)|"
    r"chironomid\w*|fragilari\w*|ochromonas|bacillariophyt\w*|diatom\w*|stramenopil\w*|"
    r"chlorophyt\w*|streptophyt\w*|arthropod\w*|diptera|insecta|nematod\w*|rotifer\w*|"
    r"tardigrad\w*|annelid\w*|mollusc\w*|cnidari\w*|porifer\w*|bryophyt\w*|ciliophor\w*|"
    r"alveolat\w*|amoebozo\w*|dinoflagellat\w*|haptophyt\w*|cryptophyt\w*|rhodophyt\w*|"
    r"ascomycota|basidiomycota|saccharomycet(?:es|ales|aceae)|"
    r"saccharomyces|kluyveromyces|candida|cryptococcus|rhodotorula|aspergillus|penicillium|"
    r"fusarium|neurospora|cladosporium|aureobasidium|chlamydomonas"
    r")(?:$|[^a-z0-9])",
    re.IGNORECASE,
)
_EUK_HOST_ONLY_RE = re.compile(
    r"(?:^|[^a-z0-9])("
    r"fungi|fungal|mucoromycota|rhizopus|mucor|"
    r"homo[\s_]+sapiens|mus[\s_]+musculus|sus[\s_]+scrofa|"
    r"arabidopsis|oryza[\s_]+sativa|triticum|zea[\s_]+mays|glycine[\s_]+max|"
    r"drosophila|caenorhabditis|plasmodium|toxoplasma|cryptosporidium|"
    r"entamoeba|giardia|blastocystis|trypanosoma|leishmania"
    r")(?:$|[^a-z0-9])",
    re.IGNORECASE,
)
_PROK_MARKER_RE = re.compile(
    r"(?:^|[^a-z0-9])("
    r"d__bacteria|d__archaea|bacteri(?:a|um|al)|archae(?:a|on|al)|candidatus|"
    r"pseudomonadota|proteobacteria|bacillota|firmicutes|actinomycetota|actinobacteria|"
    r"bacteroidota|cyanobacteri\w*|acidobacteri\w*|chloroflex\w*|planctomycet\w*|"
    r"verrucomicrobi\w*|patescibacteri\w*|desulfobacter\w*|thermodesulfobacter\w*|"
    r"halobacteri\w*|thermoplasmat\w*|nitrososphaer\w*|asgardarchae\w*|nanobdell\w*|"
    r"phage|votu|virus|viral|plasmid"
    r")(?:$|[^a-z0-9])",
    re.IGNORECASE,
)

EXT2 = "EXT2"
EXT2_SUBCOHORTS: tuple[str, ...] = (
    "ACIDO_SPG", "NX2_CAVE", "MOS1", "GFS1", "OIL1",
    "DESERT_MCMURDO", "DESERT_MONASH", "DESERT_QAIDAM", "GXM1", "CAVE_AERO1",
    "NX2_EXTREME", "PALEO_CALC1", "NGOM1", "SODA1", "CCZ1",
    "KERM1", "AMD_CPRV1", "FLHC1", "SUBSURF_WT29A", "ATAC1",
    "TSV1_UK_PEATLAND",
)
EXT2_RESTRICTED_SUBS: frozenset[str] = frozenset({
    "MOS1", "NX2_EXTREME", "FLHC1", "TSV1_UK_PEATLAND",
})
EXT2_ALREADY_DEREP_SUBS: frozenset[str] = frozenset({"ACIDO_SPG", "DESERT_MCMURDO"})
EXT2_RETRIEVED_AT = "2026-11-27T03:23:00Z"

PHG2 = "PHG2"
PHG2_SUBCOHORTS: tuple[str, ...] = (
    "TYMEFLIES_V", "RV1", "TSV1", "GSVC", "HOVD",
    "GSV1", "DSV1", "CGVD", "WRGV1", "PF_VLP1",
    "GHV", "OILV1", "MOPUP_MICRO", "PALEO_HELIUS", "GPB_PHAGE",
)
PHG2_RESTRICTED_SUBS: frozenset[str] = frozenset({
    "RV1", "TSV1", "DSV1", "MOPUP_MICRO", "PALEO_HELIUS", "GPB_PHAGE",
})
PHG2_RETRIEVED_AT = "2026-11-27T06:15:00Z"

RECORDS_HEAD = [
    "ordinal", "subcohort", "genome", "record_ordinal", "contig_uid", "length",
    "kind", "assembly_quality", "genetic_code", "circular", "owner_stage", "later_holder",
]
STATUS_HEAD = [
    "genome", "subcohort", "kind", "assembly_quality", "accession", "r232_status",
    "in_gtdb_r232", "is_gtdb_representative", "gtdb_representative", "gtdb_species",
    "in_globdb_r232", "globdb_r232_id", "taxonomy", "completeness", "contamination",
    "contigs", "bp",
]
LEFT_HEAD = ["subcohort", "member", "genome", "bases", "reason"]
SKIP_MEM_HEAD = ["subcohort", "member", "bytes", "sha256", "reason"]
SKIP_REC_HEAD = ["genome", "subcohort", "kind", "contig_uid", "reason"]
TRIMS_HEAD = [
    "subcohort", "genome", "record", "raw_contig_uid", "trimmed_contig_uid",
    "raw_len", "dtr_len", "trimmed_bp", "final_len",
]
GC_HEAD = [
    "genome", "subcohort", "taxonomy", "bp", "contigs", "assembly_quality",
    "genetic_code", "reason", "tested_alt", "cd_11", "cd_4", "cd_25",
]
DEFERRED_HEAD = [
    "subcohort", "genome", "member", "rep_genome", "ani", "af",
    "bp", "contigs", "n50", "taxonomy", "reason",
]


# ==================================================================================================================
# 1. Magic-byte detection, block-streaming FASTA reader, and archive census
# ==================================================================================================================


def _is_v7_tar_header(buf: bytes) -> bool:
    if len(buf) < 512 or buf[0] == 0:
        return False
    chk_raw = buf[148:156].rstrip(b"\x00 ")
    if not chk_raw or any(c not in b"01234567" for c in chk_raw):
        return False
    try:
        recorded = int(chk_raw, 8)
    except ValueError:
        return False
    unsigned = sum(buf[:148]) + 8 * 32 + sum(buf[156:512])
    signed = sum((b - 256 if b >= 128 else b) for b in buf[:148]) + 8 * 32 + sum(
        (b - 256 if b >= 128 else b) for b in buf[156:512]
    )
    return recorded in (unsigned, signed)


def _magic_of_bytes(buf: bytes) -> str:
    if buf.startswith(b"\x1f\x8b"):
        return "gzip"
    if buf.startswith(b"BZh"):
        return "bzip2"
    if buf.startswith(b"\xfd7zXZ\x00"):
        return "xz"
    if buf.startswith(b"\x28\xb5\x2f\xfd"):
        return "zstd"
    if buf.startswith((b"Rar!\x1a\x07\x01\x00", b"Rar!\x1a\x07\x00")):
        return "rar"
    if buf[:4] in (b"PK\x03\x04", b"PK\x05\x06", b"PK\x07\x08"):
        return "zip"
    if (len(buf) >= 262 and buf[257:262] == b"ustar") or _is_v7_tar_header(buf):
        return "tar"
    s = buf.lstrip()
    if s.startswith(b"LOCUS ") or s.startswith(b"LOCUS\t"):
        return "gbff"
    if s.startswith(b">"):
        return "fasta"
    try:
        buf.decode("utf-8")
        return "text"
    except UnicodeDecodeError:
        return "binary"


def magic_format(path: Path | str) -> str:
    with open(path, "rb") as fh:
        return _magic_of_bytes(fh.read(512))


def _is_tar_container(path: Path, mg: str | None = None) -> bool:
    """Detect POSIX tar container directly (including misnamed `.tar.zst`) or inside gzip/bzip2/xz."""
    mg = mg or magic_format(path)
    if mg == "tar":
        return True
    if mg not in ("gzip", "bzip2", "xz"):
        return False
    low = path.name.lower()
    is_tar_named = ".tar." in low or low.endswith((".tgz", ".tbz2", ".txz"))
    try:
        with open(path, "rb") as raw:
            if mg == "gzip":
                stream: io.IOBase = gzip.open(raw, "rb")
            elif mg == "bzip2":
                stream = bz2.open(raw, "rb")
            else:
                stream = lzma.open(raw, "rb")
            with stream:
                peek = stream.read(512)
    except (OSError, EOFError, zlib.error, lzma.LZMAError) as exc:
        raise Refused(f"{path}: unreadable compressed stream: {exc}") from exc
    if (len(peek) >= 262 and peek[257:262] == b"ustar") or _is_v7_tar_header(peek):
        return True
    if is_tar_named and len(peek) == 512 and peek == b"\x00" * 512:
        return True
    return False


class _RawStreamWrap(io.RawIOBase):
    def __init__(self, fh) -> None:
        self._fh = fh

    def readable(self) -> bool:
        return True

    def readinto(self, b) -> int:
        data = self._fh.read(len(b))
        n = len(data)
        b[:n] = data
        return n


@contextlib.contextmanager
def _open_member_magic(raw_fobj):
    """Decompress archive member stream by magic bytes (`gzip`, `bzip2`, `xz`, or raw)."""
    buf = (
        raw_fobj
        if isinstance(raw_fobj, io.BufferedReader)
        else io.BufferedReader(_RawStreamWrap(raw_fobj), buffer_size=1 << 20)
    )
    head = buf.peek(8)[:8]
    if head.startswith(b"\x1f\x8b"):
        with gzip.GzipFile(fileobj=buf, mode="rb") as gfh:
            yield gfh
    elif head.startswith(b"BZh"):
        with bz2.BZ2File(buf, mode="rb") as bfh:
            yield bfh
    elif head.startswith(b"\xfd7zXZ\x00"):
        with lzma.LZMAFile(buf, mode="rb") as xfh:
            yield xfh
    else:
        yield buf


@contextlib.contextmanager
def _open_file_stream(path: Path, mg: str | None = None):
    mg = mg or magic_format(path)
    with open(path, "rb", buffering=1 << 20) as raw:
        if mg == "gzip":
            with gzip.GzipFile(fileobj=raw, mode="rb") as gfh:
                yield gfh
        elif mg == "bzip2":
            with bz2.BZ2File(raw, mode="rb") as bfh:
                yield bfh
        elif mg == "xz":
            with lzma.LZMAFile(raw, mode="rb") as xfh:
                yield xfh
        elif mg == "zstd":
            zstd_bin = shutil.which("zstd")
            if zstd_bin is None:
                raise Refused(f"{path}: zstd stream requires zstd binary on PATH")
            proc = subprocess.Popen([zstd_bin, "-dc", str(path)], stdout=subprocess.PIPE)
            try:
                assert proc.stdout is not None
                yield proc.stdout
            finally:
                if proc.stdout:
                    proc.stdout.close()
                rc = proc.wait()
                if rc != 0:
                    raise Refused(f"{path}: zstd -dc exited {rc}")
        else:
            yield raw


def _drop_cache(fd: int) -> None:
    if hasattr(os, "posix_fadvise") and hasattr(os, "POSIX_FADV_DONTNEED"):
        try:
            os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
        except OSError:
            pass


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(BLOCK_BYTES)
            if not b:
                break
            h.update(b)
        _drop_cache(fh.fileno())
    return h.hexdigest()


def _is_macosx_meta(name: str) -> bool:
    parts = name.replace("\\", "/").split("/")
    base = parts[-1]
    return "__MACOSX" in parts or base.startswith("._") or base == ".DS_Store"


def _looks_fasta_ext(name: str) -> bool:
    low = name.lower()
    return any(low.endswith(ext) for ext in FASTA_EXTS)


def _looks_dna_fasta_ext(name: str) -> bool:
    low = name.lower()
    if any(low.endswith(x) for x in (".faa", ".faa.gz", ".prt", ".prt.gz", ".ffn", ".ffn.gz")):
        return False
    return any(low.endswith(ext) for ext in DNA_FASTA_EXTS)


def _stem_clean(name: str) -> str:
    b = os.path.basename(name.rstrip("/"))
    for ext in (
        ".genomic.fna.gz", "_genomic.fna.gz", ".fna.gz", ".fa.gz", ".fasta.gz", ".fas.gz", ".fsa.gz",
        ".fna.bz2", ".fa.bz2", ".fasta.bz2", ".fna.xz", ".fa.xz", ".fasta.xz",
        ".fna", ".fa", ".fasta", ".fas", ".fsa", ".gz", ".bz2", ".xz",
    ):
        if b.lower().endswith(ext) and len(b) > len(ext):
            b = b[: -len(ext)]
            break
    return b


def iter_fasta_fast(fobj) -> Iterator[tuple[str, str, bytes, int]]:
    """Block-streaming FASTA parser yielding `(acc, header_str, seq_bytes, first_seq_line_width)`."""
    header: str | None = None
    acc = ""
    chunks: list[bytes] = []
    width = 0
    buf = b""
    saw_nonempty = False

    while True:
        block = fobj.read(BLOCK_BYTES)
        if not block:
            break
        buf += block
        lines = buf.split(b"\n")
        buf = lines.pop()
        for raw in lines:
            line = raw[:-1] if raw.endswith(b"\r") else raw
            if not line:
                continue
            saw_nonempty = True
            if line.startswith(b">"):
                if header is not None:
                    yield acc, header, b"".join(chunks), (width or 80)
                hdr = line[1:].strip().decode("utf-8")
                header = hdr
                acc = hdr.split(None, 1)[0] if hdr else ""
                chunks = []
                width = 0
            else:
                if header is None:
                    raise ValueError("FASTA data before first '>' header")
                s = b"".join(line.split())
                if s:
                    if width == 0:
                        width = len(s)
                    chunks.append(s)

    if buf:
        line = buf[:-1] if buf.endswith(b"\r") else buf
        if line:
            saw_nonempty = True
            if line.startswith(b">"):
                if header is not None:
                    yield acc, header, b"".join(chunks), (width or 80)
                hdr = line[1:].strip().decode("utf-8")
                header = hdr
                acc = hdr.split(None, 1)[0] if hdr else ""
                chunks = []
                width = 0
            else:
                if header is None:
                    raise ValueError("FASTA data before first '>' header")
                s = b"".join(line.split())
                if s:
                    if width == 0:
                        width = len(s)
                    chunks.append(s)

    if header is not None:
        yield acc, header, b"".join(chunks), (width or 80)
    elif saw_nonempty:
        raise ValueError("non-empty stream without FASTA header")


def _seq_alphabet(seq: bytes) -> str:
    if not seq:
        return "empty"
    if GAP_RE.search(seq):
        return "alignment"
    rem = seq.translate(None, IUPAC_BYTES)
    if not rem:
        return "dna"
    if set(rem) <= PROTEIN_ONLY:
        return "protein"
    return "non_iupac"


def _fasta_member_stats(fobj, name: str, size: int, max_headers: int = 3) -> dict:
    n = bp = circ = non_iupac_recs = ffn_headers = rna_u_recs = 0
    mn: int | None = None
    mx = 0
    heads: list[str] = []
    kinds: set[str] = set()
    try:
        for _, hdr, seq, _ in iter_fasta_fast(fobj):
            n += 1
            ln = len(seq)
            bp += ln
            mn = ln if mn is None else min(mn, ln)
            mx = max(mx, ln)
            circ += bool(CIRCULAR_RE.search(hdr))
            ffn_headers += bool(PRODIGAL_FFN_HDR_RE.match(hdr))
            if b"U" in seq or b"u" in seq:
                rna_u_recs += 1
            if len(heads) < max_headers:
                heads.append(hdr[:160])
            k = _seq_alphabet(seq)
            kinds.add(k)
            if k != "dna":
                non_iupac_recs += 1
    except (ValueError, UnicodeDecodeError, OSError, EOFError, zlib.error, lzma.LZMAError):
        return {"name": name, "bytes": size, "alphabet": "not_fasta"}
    if n == 0:
        return {"name": name, "bytes": size, "alphabet": "not_fasta"}
    if ffn_headers > 0 and ffn_headers * 2 >= n:
        alpha = "gene_ffn"
    elif kinds == {"dna"}:
        alpha = "dna"
    else:
        alpha = next(k for k in ("non_iupac", "alignment", "protein", "empty", "dna") if k in kinds)
    return {
        "name": name,
        "bytes": size,
        "alphabet": alpha,
        "records": n,
        "bases": bp,
        "min_len": mn,
        "max_len": mx,
        "circular_in_header": circ,
        "rna_u_records": rna_u_recs,
        "prodigal_ffn_headers": ffn_headers,
        "non_dna_records": non_iupac_recs,
        "first_headers": heads,
    }


def _census_nested_archive(raw_stream, outer_name: str, members: list[dict]) -> None:
    low = outer_name.lower()
    if low.endswith(".zip"):
        with zipfile.ZipFile(io.BytesIO(raw_stream.read())) as izf:
            for iinfo in izf.infolist():
                iname = f"{outer_name}:{iinfo.filename}"
                if iinfo.is_dir():
                    members.append({"name": iname, "bytes": 0, "alphabet": "directory"})
                elif _is_macosx_meta(iinfo.filename):
                    members.append({"name": iname, "bytes": iinfo.file_size, "alphabet": "macosx_meta"})
                elif _looks_dna_fasta_ext(iinfo.filename):
                    with izf.open(iinfo) as iraw, _open_member_magic(iraw) as ist:
                        members.append(_fasta_member_stats(ist, iname, iinfo.file_size))
                else:
                    members.append({"name": iname, "bytes": iinfo.file_size, "alphabet": "not_fasta"})
        return
    tmode = "r|*" if low.endswith((".gz", ".tgz", ".bz2", ".tbz2", ".xz", ".txz")) else "r|"
    with tarfile.open(fileobj=raw_stream, mode=tmode) as itf:
        for im in itf:
            iname = f"{outer_name}:{im.name}"
            if im.isdir():
                members.append({"name": iname.rstrip("/") + "/", "bytes": 0, "alphabet": "directory"})
            elif _is_macosx_meta(im.name):
                members.append({"name": iname, "bytes": im.size, "alphabet": "macosx_meta"})
            elif im.isfile() and _looks_dna_fasta_ext(im.name):
                ief = itf.extractfile(im)
                assert ief is not None
                with ief, _open_member_magic(ief) as ist:
                    members.append(_fasta_member_stats(ist, iname, im.size))
            else:
                members.append({"name": iname, "bytes": im.size, "alphabet": "not_fasta"})


def _census_single_path(p: Path) -> dict:
    mg = magic_format(p)
    size = p.stat().st_size
    members: list[dict] = []

    if mg == "rar":
        bsdtar = shutil.which("bsdtar")
        if bsdtar is None:
            return {
                "magic": "rar",
                "bytes": size,
                "members": [],
                "by_alphabet": {"rar_unreadable_without_bsdtar": 1},
                "dna_members": 0,
                "dna_records": 0,
                "dna_bases": 0,
            }
        proc = subprocess.run([bsdtar, "-tf", str(p)], capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            return {
                "magic": "rar",
                "bytes": size,
                "members": [],
                "by_alphabet": {"rar_header_only_or_corrupt": 1},
                "dna_members": 0,
                "dna_records": 0,
                "dna_bases": 0,
            }
        mnames = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
        return {
            "magic": "rar",
            "bytes": size,
            "member_count_listed": len(mnames),
            "members": [{"name": m, "bytes": 0, "alphabet": "rar_member_listed"} for m in mnames[:50]],
            "by_alphabet": {"rar_member_listed": len(mnames)},
            "dna_members": 0,
            "dna_records": 0,
            "dna_bases": 0,
        }

    if mg == "zip":
        if p.name.lower().endswith((".xlsx", ".docx")):
            return {
                "magic": mg,
                "bytes": size,
                "members": [{"name": p.name, "bytes": size, "alphabet": "not_fasta"}],
                "by_alphabet": {"not_fasta": 1},
                "dna_members": 0,
                "dna_records": 0,
                "dna_bases": 0,
            }
        with zipfile.ZipFile(p) as zf:
            for info in zf.infolist():
                if info.is_dir():
                    members.append({"name": info.filename, "bytes": 0, "alphabet": "directory"})
                elif _is_macosx_meta(info.filename):
                    members.append({"name": info.filename, "bytes": info.file_size, "alphabet": "macosx_meta"})
                elif info.filename.lower().endswith(NESTED_ARCHIVE_EXTS):
                    with zf.open(info) as raw:
                        _census_nested_archive(raw, info.filename, members)
                elif _looks_fasta_ext(info.filename) or not any(
                    info.filename.lower().endswith(x) for x in NON_SEQ_TABLE_EXTS
                ):
                    with zf.open(info) as raw, _open_member_magic(raw) as stream:
                        members.append(_fasta_member_stats(stream, info.filename, info.file_size))
                else:
                    members.append({"name": info.filename, "bytes": info.file_size, "alphabet": "not_fasta"})
    elif _is_tar_container(p, mg):
        mode = "r|*" if mg in ("gzip", "bzip2", "xz") else "r|"
        with tarfile.open(p, mode) as tf:
            for m in tf:
                if m.isdir():
                    members.append({"name": m.name.rstrip("/") + "/", "bytes": 0, "alphabet": "directory"})
                elif _is_macosx_meta(m.name):
                    members.append({"name": m.name, "bytes": m.size, "alphabet": "macosx_meta"})
                elif m.isfile() and m.name.lower().endswith(NESTED_ARCHIVE_EXTS):
                    ef = tf.extractfile(m)
                    assert ef is not None
                    with ef:
                        _census_nested_archive(ef, m.name, members)
                elif m.isfile() and (
                    _looks_fasta_ext(m.name)
                    or not any(m.name.lower().endswith(x) for x in NON_SEQ_TABLE_EXTS)
                ):
                    ef = tf.extractfile(m)
                    assert ef is not None
                    with ef, _open_member_magic(ef) as stream:
                        members.append(_fasta_member_stats(stream, m.name, m.size))
                else:
                    members.append({"name": m.name, "bytes": m.size, "alphabet": "not_fasta"})
    else:
        if any(p.name.lower().endswith(x) for x in NON_SEQ_TABLE_EXTS):
            members.append({"name": p.name, "bytes": size, "alphabet": "not_fasta"})
        else:
            with _open_file_stream(p, mg) as stream:
                members.append(_fasta_member_stats(stream, p.name, size))

    kinds = Counter(m["alphabet"] for m in members)
    return {
        "magic": mg,
        "bytes": size,
        "member_count": len(members),
        "members": members if len(members) <= 250 else members[:50],
        "by_alphabet": dict(sorted(kinds.items())),
        "dna_members": sum(1 for m in members if m["alphabet"] == "dna"),
        "dna_records": sum(m.get("records", 0) for m in members if m["alphabet"] == "dna"),
        "dna_bases": sum(m.get("bases", 0) for m in members if m["alphabet"] == "dna"),
    }


def census(paths: Iterable[Path | str]) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for raw_p in paths:
        p = Path(raw_p)
        if p.is_dir():
            files = sorted(
                x for x in p.rglob("*")
                if x.is_file() and x.name not in ("SHA256SUMS", "SOURCE_URLS.tsv", "STOP") and not x.name.startswith(".")
            )
            if len(files) > 50 and all(x.name.lower().endswith(DNA_FASTA_EXTS) for x in files):
                tot_bytes = tot_recs = tot_bp = dna_m = 0
                alpha_c: Counter[str] = Counter()
                sample_m: list[dict] = []
                for idx, fp in enumerate(files):
                    mg = magic_format(fp)
                    sz = fp.stat().st_size
                    tot_bytes += sz
                    with _open_file_stream(fp, mg) as st:
                        st_m = _fasta_member_stats(st, str(fp.relative_to(p)), sz)
                    alpha_c[st_m["alphabet"]] += 1
                    if st_m["alphabet"] == "dna":
                        dna_m += 1
                        tot_recs += st_m.get("records", 0)
                        tot_bp += st_m.get("bases", 0)
                    if idx < 10:
                        sample_m.append(st_m)
                out[str(p)] = {
                    "magic": "directory_fasta_batch",
                    "bytes": tot_bytes,
                    "member_count": len(files),
                    "members": sample_m,
                    "by_alphabet": dict(sorted(alpha_c.items())),
                    "dna_members": dna_m,
                    "dna_records": tot_recs,
                    "dna_bases": tot_bp,
                }
            else:
                for fp in files:
                    out[str(fp)] = _census_single_path(fp)
        else:
            out[str(p)] = _census_single_path(p)
    return out


# ==================================================================================================================
# 2. Genetic code screening (`11, 4, 25` for prokaryotes; `gv-meta` `11, 4, 15, 25` for viruses) & DEC-65 DTR policy
# ==================================================================================================================


def _train_call_stats(seq_strs: list[str], total_bp: int, table: int) -> dict:
    import pyrodigal

    if total_bp <= 0 or not seq_strs:
        return {"cd": 0.0, "mean_orf": 0.0, "n_genes": 0, "n_cod": 0, "n_tga": 0, "n_tgg": 0}
    finder = pyrodigal.GeneFinder(meta=False)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            if total_bp < 20_000:
                joined = "".join(seq_strs)
                reps = (20_000 // max(1, len(joined))) + 2
                finder.train(joined * reps, translation_table=table)
            else:
                finder.train(*seq_strs, translation_table=table)
    except (ValueError, RuntimeError):
        if table == 11:
            finder = pyrodigal.GeneFinder(meta=True)
        else:
            return {"cd": 0.0, "mean_orf": 0.0, "n_genes": 0, "n_cod": 0, "n_tga": 0, "n_tgg": 0}

    coding_bp = n_genes = n_cod = n_tga = n_tgg = 0
    for s in seq_strs:
        for g in finder.find_genes(s):
            gl = g.end - g.begin + 1
            coding_bp += gl
            n_genes += 1
            nuc = g.sequence()
            start_off = 0 if g.partial_begin else 3
            end_off = len(nuc) if g.partial_end else max(start_off, len(nuc) - 3)
            for pos in range(start_off, end_off - 2, 3):
                cod = nuc[pos : pos + 3]
                n_cod += 1
                if cod == "TGA":
                    n_tga += 1
                elif cod == "TGG":
                    n_tgg += 1
    return {
        "cd": coding_bp / total_bp,
        "mean_orf": (coding_bp / n_genes) if n_genes > 0 else 0.0,
        "n_genes": n_genes,
        "n_cod": n_cod,
        "n_tga": n_tga,
        "n_tgg": n_tgg,
    }


def screen_prokaryote_code(seqs: Sequence[bytes], taxonomy: str = "", *, force_alt: bool = False) -> dict:
    """Screen prokaryotic genome contigs across translation tables `11`, `4` (`UGA->Trp`), and `25` (`UGA->Gly`)."""
    pre, pre_bp, _ = c58._prefix_seqs_for_screen(list(seqs), 500_000)
    if pre_bp < 5_000:
        code = 4 if _CODE4_TAX_RE.search(taxonomy or "") else (25 if _CODE25_TAX_RE.search(taxonomy or "") else 11)
        return {"genetic_code": code, "reason": "lt5kb_tax_or_default", "tested_alt": False}

    tax_c25 = bool(_CODE25_TAX_RE.search(taxonomy or ""))
    tax_c4 = bool(_CODE4_TAX_RE.search(taxonomy or ""))
    s11 = _train_call_stats(pre, pre_bp, 11)

    need_alt = (
        force_alt
        or tax_c25
        or tax_c4
        or s11["cd"] < 0.85
        or s11["mean_orf"] < 700.0
    )
    if not need_alt:
        return {
            "genetic_code": 11,
            "reason": "high_cd11_fast_pass",
            "tested_alt": False,
            "cd_11": round(s11["cd"], 5),
            "mean_orf_11": round(s11["mean_orf"], 2),
        }

    s4 = _train_call_stats(pre, pre_bp, 4)
    s25 = _train_call_stats(pre, pre_bp, 25)
    best_cd = max(s4["cd"], s25["cd"])
    best_orf = max(s4["mean_orf"], s25["mean_orf"])
    cd_gain = best_cd - s11["cd"]
    orf_ratio = (best_orf / s11["mean_orf"]) if s11["mean_orf"] > 0 else float("inf")

    if cd_gain >= 0.08 and orf_ratio >= 1.20 and s4["n_tga"] >= 3:
        llr_25 = (
            genecall._code25_llr(s4["n_cod"], s4["n_tga"], s4["n_tgg"])
            if s4["n_cod"] >= genecall.CODE25_MIN_CODONS
            else -100.0
        )
        if tax_c25 and not tax_c4:
            code = 25 if llr_25 >= 0.0 or s25["cd"] >= s4["cd"] - 0.01 else 4
        elif tax_c4 and not tax_c25:
            code = 4
        elif llr_25 >= genecall.CODE25_MIN_LLR:
            code = 25
        else:
            code = 4
        reason = f"uga_recoded_code{code}"
    else:
        code = 11
        reason = "alt_tested_kept_11"

    return {
        "genetic_code": code,
        "reason": reason,
        "tested_alt": True,
        "cd_11": round(s11["cd"], 5),
        "cd_4": round(s4["cd"], 5),
        "cd_25": round(s25["cd"], 5),
    }


def _prok_screen_worker(args: tuple[str, list[bytes], str, bool]) -> tuple[str, dict]:
    gid, seqs, tax, force_alt = args
    return gid, screen_prokaryote_code(seqs, tax, force_alt=force_alt)


def screen_viral_codes(seqs: Sequence[bytes]) -> dict:
    """Screen viral contigs via `pyrodigal-gv` (`gv-meta`) across `11, 4, 15` plus `code 25` LLR rescue."""
    import pyrodigal_gv

    finder = pyrodigal_gv.ViralGeneFinder(meta=True)
    span_by_table: Counter[int] = Counter()
    total_bp = n_cod = n_tgg = n_tga = n_genes = 0
    for raw in seqs:
        if not raw:
            continue
        s = raw.upper().decode("ascii")
        for g in finder.find_genes(s):
            span = g.end - (g.begin - 1)
            tbl = int(g.translation_table)
            span_by_table[tbl] += span
            total_bp += span
            n_genes += 1
            if tbl == 4:
                aa4 = g.translate(include_stop=False)
                aa25 = g.translate(translation_table=25, include_stop=False)
                body = 0 if g.partial_begin else 1
                n_cod += max(0, len(aa4) - body)
                w4 = aa4.count("W", body)
                w25 = aa25.count("W", body)
                n_tgg += w25
                n_tga += max(0, w4 - w25)

    code4_bp = span_by_table.get(4, 0)
    code15_bp = span_by_table.get(15, 0)
    if total_bp > 0 and code15_bp * 2 >= total_bp:
        dom = 15
    elif total_bp > 0 and code4_bp * 2 >= total_bp:
        dom = 4
    elif span_by_table:
        dom = max(span_by_table.items(), key=lambda kv: (kv[1], -kv[0]))[0]
        if dom != 11 and span_by_table[dom] * 2 < total_bp:
            dom = 11
    else:
        dom = 11

    llr = (
        genecall._code25_llr(n_cod, n_tga, n_tgg)
        if (n_cod >= genecall.CODE25_MIN_CODONS and n_tga > 0)
        else None
    )
    use_c25 = bool(
        dom == 4
        and total_bp > 0
        and code4_bp * 2 >= total_bp
        and n_cod >= genecall.CODE25_MIN_CODONS
        and n_tga >= genecall.CODE25_MIN_TGA
        and llr is not None
        and llr >= genecall.CODE25_MIN_LLR
    )
    eff = 25 if use_c25 else dom
    return {
        "dominant_table": dom,
        "effective_code": eff,
        "use_c25": use_c25,
        "n_genes": n_genes,
        "total_coding_bp": total_bp,
        "span_by_table": {str(k): v for k, v in sorted(span_by_table.items())},
        "llr_25": None if llr is None else round(llr, 3),
    }


def apply_viral_dtr_policy(
    header: str,
    seq: bytes,
    *,
    is_public_insdc: bool = False,
    flagged_circular: bool = False,
) -> tuple[bytes, bool, str]:
    """Apply `DEC-65 (1)` viral DTR and circularity policy to a single-contig viral genome."""
    hdr_circ = flagged_circular or bool(CIRCULAR_RE.search(header or ""))
    if is_public_insdc:
        return seq, hdr_circ, ("insdc_header_circular" if hdr_circ else "insdc_linear")
    if PARTIAL_VIRAL_RE.search(header or ""):
        return seq, False, "partial_header_kept_linear"

    out_seq, k_trim, cls, circ = c78.dec65(seq, flagged=hdr_circ)
    if k_trim > 0:
        return out_seq, True, "dtr_trimmed_circular"
    if cls == "long":
        return seq, False, "dtr_over_1000bp_kept_linear"
    if cls == "low_complexity":
        return seq, False, "dtr_low_complexity_kept_linear"
    if circ:
        return seq, True, "header_circular_no_dtr"
    return seq, False, "linear"


def classify_eukaryote_exclusion(
    genome_id: str,
    taxonomy_or_header: str,
    total_bp: int,
    *,
    manifest_bp: int = 0,
    member_path: str = "",
) -> str | None:
    """Return `eukaryote_host_nuclear_contig_c60` if assembly is eukaryotic or `> 20 Mb` (`C-60`), else `None`."""
    probe = f"{genome_id} {taxonomy_or_header} {member_path}"
    if _EUK_EXPLICIT_RE.search(probe):
        return "eukaryote_host_nuclear_contig_c60"
    if _EUK_HOST_ONLY_RE.search(probe) and not _PROK_MARKER_RE.search(probe):
        return "eukaryote_host_nuclear_contig_c60"
    if max(total_bp, manifest_bp) > MAX_PROKARYOTE_GENOME_BP:
        return "eukaryote_host_nuclear_contig_c60"
    return None


# ==================================================================================================================
# 3. Metadata readers (`.xlsx`, `.tsv`, `.csv`, NCBI `MANIFEST_*.tsv`)
# ==================================================================================================================


def _norm_col(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", name.strip().lstrip("\ufeff").lower()).strip("_")


def read_xlsx_mag_meta(path: Path) -> dict[str, dict]:
    """Read genome taxonomy/CheckM metadata from an OpenXML `.xlsx` file without external deps."""
    if not path.is_file():
        return {}
    out: dict[str, dict] = {}
    try:
        rows = c81.xlsx_rows(path)
    except Exception:
        return {}
    if len(rows) < 2:
        return {}
    hdr = [_norm_col(str(c or "")) for c in rows[0]]
    id_candidates = ("user_genome", "genome_id", "genome", "mag_id", "mag", "bin_id", "bin", "name", "id", "votu_id")
    i_id = next((i for i, h in enumerate(hdr) if h in id_candidates), None)
    if i_id is None:
        i_id = 0
    i_tax = next(
        (i for i, h in enumerate(hdr) if h in ("classification", "gtdb_taxonomy", "taxonomy", "lineage", "taxon")),
        None,
    )
    i_comp = next((i for i, h in enumerate(hdr) if "completeness" in h), None)
    i_cont = next((i for i, h in enumerate(hdr) if "contamination" in h), None)
    i_acc = next((i for i, h in enumerate(hdr) if "accession" in h), None)
    for r in rows[1:]:
        gid = c81._cell(r, i_id)
        if not gid:
            continue
        key = _stem_clean(gid)
        entry = out.get(key, {"taxonomy": "", "completeness": "", "contamination": "", "accession": ""}).copy()
        if i_tax is not None:
            tv = c81._cell(r, i_tax)
            if tv and tv not in ("NA", "N/A"):
                entry["taxonomy"] = tv
        if i_comp is not None and c81._cell(r, i_comp):
            entry["completeness"] = c81._cell(r, i_comp)
        if i_cont is not None and c81._cell(r, i_cont):
            entry["contamination"] = c81._cell(r, i_cont)
        if i_acc is not None and c81._cell(r, i_acc):
            entry["accession"] = c81._cell(r, i_acc)
        out[gid] = entry
        out[key] = entry
    return out


def parse_delimited_mag_meta_lines(lines: Iterable[str], delimiter: str = "\t") -> dict[str, dict]:
    out: dict[str, dict] = {}
    filtered = (ln for ln in lines if ln.strip() and not ln.lstrip().startswith("#"))
    rd = csv.DictReader(filtered, delimiter=delimiter)
    if not rd.fieldnames:
        return {}
    norm = {_norm_col(c): c for c in rd.fieldnames if c}
    c_id = (
        norm.get("user_genome") or norm.get("genome_id") or norm.get("genome")
        or norm.get("img_bin_id") or norm.get("mag_id") or norm.get("mag")
        or norm.get("bin_id") or norm.get("bin")
        or norm.get("assembly_accession") or norm.get("contig_id") or norm.get("name") or norm.get("id")
    )
    if not c_id:
        return {}
    c_tax = (
        norm.get("classification") or norm.get("gtdb_taxonomy") or norm.get("gtdb_tk_lineage")
        or norm.get("taxonomy") or norm.get("lineage") or norm.get("bin_lineage") or norm.get("phage_family")
    )
    rank_cols = [norm[rk] for rk in ("domain", "phylum", "class", "order", "family", "genus", "species") if rk in norm]
    c_comp = (
        norm.get("completeness") or norm.get("bin_completeness")
        or norm.get("checkm_completeness") or norm.get("checkm2_completeness")
    )
    c_cont = (
        norm.get("contamination") or norm.get("bin_contamination") or norm.get("bin_contamintation")
        or norm.get("checkm_contamination") or norm.get("checkm2_contamination")
    )
    c_acc = norm.get("accession") or norm.get("assembly_accession") or norm.get("genbank_accession")
    c_qual = norm.get("checkv_quality") or norm.get("bin_quality") or norm.get("quality")
    c_src = norm.get("source")
    c_iso = norm.get("is_isolate")
    for r in rd:
        gid = (r.get(c_id) or "").strip()
        if not gid:
            continue
        if c_tax:
            tax = (r.get(c_tax) or "").strip()
        elif rank_cols:
            tax = ";".join((r.get(rc) or "").strip() for rc in rank_cols if (r.get(rc) or "").strip())
        else:
            tax = ""
        if tax in ("NA", "N/A"):
            tax = ""
        key = _stem_clean(gid)
        entry = {
            "taxonomy": tax,
            "completeness": (r.get(c_comp) or "").strip() if c_comp else "",
            "contamination": (r.get(c_cont) or "").strip() if c_cont else "",
            "accession": (r.get(c_acc) or "").strip() if c_acc else "",
            "quality_hint": (r.get(c_qual) or "").strip() if c_qual else "",
            "source": (r.get(c_src) or "").strip() if c_src else "",
            "is_isolate": (r.get(c_iso) or "").strip() if c_iso else "",
        }
        out[gid] = entry
        out[key] = entry
    return out


def read_delimited_mag_meta(path: Path, delimiter: str = "\t") -> dict[str, dict]:
    if not path.is_file():
        return {}
    with open(path, encoding="utf-8", errors="replace", newline="") as fh:
        return parse_delimited_mag_meta_lines(fh, delimiter=delimiter)


def read_ncbi_manifest(path: Path) -> dict[str, dict]:
    """Read `MANIFEST_*.tsv` (`stage`, `bioproject`, `accession`, `organism_name`, `base_count`, `assembly_level`)."""
    out: dict[str, dict] = {}
    if not path.is_file():
        return out
    with open(path, encoding="utf-8", errors="replace", newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            acc = (r.get("accession") or "").strip()
            if not acc:
                continue
            bp_raw = (r.get("base_count") or "0").strip()
            bp_val = int(bp_raw) if bp_raw.isdigit() else 0
            entry = {
                "accession": acc,
                "organism_name": (r.get("organism_name") or "").strip(),
                "base_count": bp_val,
                "assembly_level": (r.get("assembly_level") or "").strip(),
                "bioproject": (r.get("bioproject") or "").strip(),
            }
            out[acc] = entry
            out[r232_index.nover(acc)] = entry
    return out


def _merge_meta(dst: dict[str, dict], src: dict[str, dict]) -> None:
    for k, v in src.items():
        if k not in dst:
            dst[k] = dict(v)
        else:
            cur = dst[k]
            for fk, fv in v.items():
                if fv and not cur.get(fk):
                    cur[fk] = fv


def _quality_from_meta(comp_s: str, cont_s: str, assembly_level: str, default_qual: str = "mag_mq") -> str:
    lvl = (assembly_level or "").strip().lower()
    if lvl == "complete genome":
        return "complete"
    if lvl == "chromosome":
        return "chromosome"
    try:
        comp = float(comp_s)
        cont = float(cont_s)
        if comp >= 90.0 and cont <= 5.0:
            return "mag_hq"
        if comp >= 50.0 and cont <= 10.0:
            return "mag_mq"
        return "scaffold"
    except (ValueError, TypeError):
        return default_qual


# ==================================================================================================================
# 4. Bounded-memory DuckDB ownership & within-stage conflict resolution
# ==================================================================================================================


class _UidPartWriter:
    def __init__(self, out_dir: Path) -> None:
        self.out_dir = out_dir
        self.out_dir.mkdir(parents=True, exist_ok=True)
        self.seen: set[bytes] = set()
        self._uids: list[bytes] = []
        self._lens: list[int] = []
        self.parts: list[Path] = []

    def add(self, cu: bytes, length: int) -> None:
        if cu in self.seen:
            return
        self.seen.add(cu)
        self._uids.append(cu)
        self._lens.append(length)
        if len(self._uids) >= PARQUET_FLUSH:
            self.flush()

    def flush(self) -> None:
        if not self._uids:
            return
        import pyarrow as pa
        import pyarrow.parquet as pq

        part = self.out_dir / f"part-{len(self.parts):04d}.parquet"
        tbl = pa.table({
            "contig_uid": pa.array(self._uids, type=pa.binary(16)),
            "length": pa.array(self._lens, type=pa.uint64()),
        })
        pq.write_table(tbl, part)
        self.parts.append(part)
        self._uids.clear()
        self._lens.clear()


def _duck_ownership_from_parts(
    uid_parts: list[Path],
    root: Path | None,
    root_stages: Iterable[str],
    owner_inputs: dict[str, Path],
    later_inputs: dict[str, Path],
    work: Path,
    threads: int,
    memory_limit: str,
) -> dict:
    import duckdb
    import pyarrow as pa
    import pyarrow.parquet as pq

    for name, d in owner_inputs.items():
        has_gj = (Path(d) / "genomes.json").is_file()
        has_root_pq = (
            root is not None
            and bool(sorted((Path(root) / "l0seq" / "contig_index" / f"stage={name}").glob("*.parquet")))
        )
        if not has_gj and not has_root_pq:
            raise Refused(f"--owner {name}: no genomes.json under {d}")
    for name, d in later_inputs.items():
        if not (Path(d) / "genomes.json").is_file():
            raise Refused(f"--later {name}: no genomes.json under {d}")

    if not uid_parts:
        return {"owners": {}, "later": {}, "held_by": {}, "held_bases": {}, "contigs_new": 0, "bases_new": 0}

    con = duckdb.connect()
    try:
        con.execute(f"SET threads = {max(1, int(threads))}")
        con.execute(f"SET memory_limit = '{memory_limit}'")
        tmp_duck = work / "duck_tmp"
        tmp_duck.mkdir(parents=True, exist_ok=True)
        con.execute(f"SET temp_directory = '{tmp_duck}'")

        part_list = ", ".join(f"'{p}'" for p in uid_parts)
        con.execute(f"CREATE VIEW stage_uids AS SELECT contig_uid, length FROM read_parquet([{part_list}])")

        owner_terms: list[str] = []
        order_idx = 0
        r_stages = list(root_stages)
        if root is not None and r_stages:
            idx_base = Path(root) / "l0seq" / "contig_index"
            for st in r_stages:
                pdir = idx_base / f"stage={st}"
                pfiles = sorted(pdir.glob("*.parquet"))
                if not pfiles:
                    raise Refused(f"--root {root}: missing contig_index parquet for stage={st}")
                flist = ", ".join(f"'{p}'" for p in pfiles)
                owner_terms.append(
                    f"SELECT contig_uid, '{st}' AS stage_name, {order_idx} AS ord FROM read_parquet([{flist}])"
                )
                order_idx += 1

        gj_dir = work / "owner_parquets"
        gj_dir.mkdir(parents=True, exist_ok=True)

        def _gj_to_parquet(tag: str, st_name: str, gj_path: Path) -> Path:
            out_pq = gj_dir / f"{tag}_{st_name}.parquet"
            if out_pq.is_file():
                return out_pq
            seen_u: set[bytes] = set()
            buf_u: list[bytes] = []
            for g in json.loads(gj_path.read_text(encoding="utf-8")):
                for hx in g["contig_uids"]:
                    b = bytes.fromhex(hx)
                    if b not in seen_u:
                        seen_u.add(b)
                        buf_u.append(b)
            pq.write_table(pa.table({"contig_uid": pa.array(buf_u, type=pa.binary(16))}), out_pq)
            return out_pq

        for st, d in owner_inputs.items():
            root_pfiles = (
                sorted((Path(root) / "l0seq" / "contig_index" / f"stage={st}").glob("*.parquet"))
                if root is not None
                else []
            )
            if root_pfiles:
                flist = ", ".join(f"'{p}'" for p in root_pfiles)
                owner_terms.append(
                    f"SELECT contig_uid, '{st}' AS stage_name, {order_idx} AS ord FROM read_parquet([{flist}])"
                )
            else:
                opq = _gj_to_parquet("own", st, Path(d) / "genomes.json")
                owner_terms.append(
                    f"SELECT contig_uid, '{st}' AS stage_name, {order_idx} AS ord FROM read_parquet('{opq}')"
                )
            order_idx += 1

        owners_map: dict[bytes, str] = {}
        held_by: dict[str, int] = {}
        held_bases: dict[str, int] = {}
        if owner_terms:
            union_sql = " UNION ALL ".join(owner_terms)
            rows = con.execute(
                f"""
                WITH all_own AS ({union_sql}),
                matched AS (
                    SELECT s.contig_uid, s.length, a.stage_name, a.ord
                    FROM stage_uids s
                    JOIN all_own a USING (contig_uid)
                ),
                first_own AS (
                    SELECT contig_uid, arg_min(stage_name, ord) AS owner_stage, any_value(length) AS length
                    FROM matched
                    GROUP BY contig_uid
                )
                SELECT contig_uid, owner_stage, length FROM first_own
                """
            ).fetchall()
            hb_c: Counter[str] = Counter()
            hb_b: Counter[str] = Counter()
            for cu_b, st_n, ln in rows:
                cu_bytes = bytes(cu_b)
                owners_map[cu_bytes] = st_n
                hb_c[st_n] += 1
                hb_b[st_n] += int(ln)
            held_by = dict(sorted(hb_c.items()))
            held_bases = dict(sorted(hb_b.items()))

        tot_c, tot_b = con.execute("SELECT count(*), coalesce(sum(length), 0) FROM stage_uids").fetchone()
        contigs_new = int(tot_c) - len(owners_map)
        bases_new = int(tot_b) - sum(held_bases.values())

        later_map: dict[bytes, str] = {}
        if later_inputs:
            later_terms: list[str] = []
            for l_idx, (st, d) in enumerate(later_inputs.items()):
                lpq = _gj_to_parquet("lat", st, Path(d) / "genomes.json")
                later_terms.append(
                    f"SELECT contig_uid, '{st}' AS stage_name, {l_idx} AS ord FROM read_parquet('{lpq}')"
                )
            l_sql = " UNION ALL ".join(later_terms)
            lrows = con.execute(
                f"""
                WITH all_lat AS ({l_sql})
                SELECT s.contig_uid, arg_min(a.stage_name, a.ord)
                FROM stage_uids s
                JOIN all_lat a USING (contig_uid)
                GROUP BY s.contig_uid
                """
            ).fetchall()
            for cu_b, st_n in lrows:
                cu_bytes = bytes(cu_b)
                if cu_bytes not in owners_map:
                    later_map[cu_bytes] = st_n

        return {
            "owners": owners_map,
            "later": later_map,
            "held_by": held_by,
            "held_bases": held_bases,
            "contigs_total": int(tot_c),
            "bases_total": int(tot_b),
            "contigs_new": contigs_new,
            "bases_new": bases_new,
        }
    finally:
        con.close()


def resolve_within_stage_code_conflicts(
    prok_gids: list[str],
    contigs_by_gid: dict[str, tuple[bytes, array.array]],
    gc_results: dict[str, dict],
) -> tuple[dict[str, int], dict[str, bytes], list[dict]]:
    """Harmonize `genetic_code` across prokaryotic genomes sharing any `contig_uid` within a stage (`DEC-27`)."""
    parent = {g: g for g in prok_gids}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: str, b: str) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    first_holder: dict[bytes, str] = {}
    bp_by_gid: dict[str, int] = {}
    guids: dict[str, bytes] = {}
    for g in prok_gids:
        raw, lens = contigs_by_gid[g]
        bp_by_gid[g] = int(sum(lens))
        uids = [raw[i : i + 16] for i in range(0, len(raw), 16)]
        guids[g] = ids.genome_uid(uids)
        for cu in uids:
            prev = first_holder.get(cu)
            if prev is None:
                first_holder[cu] = g
            else:
                union(prev, g)

    comps: dict[str, list[str]] = {}
    for g in prok_gids:
        comps.setdefault(find(g), []).append(g)

    resolved: dict[str, int] = {}
    conflicts: list[dict] = []
    for members in comps.values():
        codes = {int(gc_results[m]["genetic_code"]) for m in members}
        if len(codes) == 1:
            c = next(iter(codes))
            for m in members:
                resolved[m] = c
        else:
            best_m = max(members, key=lambda m: (bp_by_gid[m], m))
            win_code = int(gc_results[best_m]["genetic_code"])
            for m in members:
                resolved[m] = win_code
            conflicts.append({
                "members": sorted(members),
                "codes_seen": sorted(codes),
                "chosen_code": win_code,
            })
    return resolved, guids, conflicts


# ==================================================================================================================
# 5. Streaming `_CohortBuilder` (64 MiB `/stor` floor, <= 40 Gbp deterministic split, `s2_check_inputs.py` clean)
# ==================================================================================================================


@dataclass(slots=True)
class _GenomeMeta:
    subcohort: str
    category: str
    kind: str
    quality: str
    accession: str
    taxonomy: str
    completeness: str
    contamination: str
    circular_uids: tuple[str, ...] = ()


def _bgzf_batch_worker(chunks: list[bytes]) -> bytes:
    from biobox.l0seq import bgzf

    return b"".join(bgzf._block(c, 6) for c in chunks)


class BgzfStreamWriter:
    """Deterministic BGZF `.fna.gz` writer (`MTIME 0`, `65,280`-byte blocks, byte-identical across thread counts)."""

    def __init__(self, path: Path, pool: ProcessPoolExecutor | None = None) -> None:
        from biobox.l0seq import bgzf

        self._bgzf = bgzf
        self.fh = open(path, "wb", buffering=1 << 22)
        self.buf = bytearray()
        self.pool = pool
        self._chunks: list[bytes] = []
        self._futs: list[object] = []

    def _submit_batch(self) -> None:
        if not self._chunks:
            return
        batch = self._chunks
        self._chunks = []
        if self.pool is None:
            self.fh.write(b"".join(self._bgzf._block(c, 6) for c in batch))
        else:
            self._futs.append(self.pool.submit(_bgzf_batch_worker, batch))
            while len(self._futs) >= 8:
                self.fh.write(self._futs.pop(0).result())

    def write(self, data: bytes) -> None:
        bs = self._bgzf.BLOCK_DATA
        self.buf += data
        while len(self.buf) >= bs:
            self._chunks.append(bytes(self.buf[:bs]))
            del self.buf[:bs]
            if len(self._chunks) >= 128:
                self._submit_batch()

    def close(self) -> None:
        if self.buf:
            self._chunks.append(bytes(self.buf))
            self.buf.clear()
        self._submit_batch()
        while self._futs:
            self.fh.write(self._futs.pop(0).result())
        self.fh.write(self._bgzf.EOF_BLOCK)
        self.fh.flush()
        _drop_cache(self.fh.fileno())
        self.fh.close()


class _StageWriter:
    """Write staged FASTA `.fna.gz` and metadata files respecting the `64 MiB` `/stor` floor (`AGENTS.md` §7.3)."""

    def __init__(self, stage: str, meta_dir: Path, stor_dir: Path, fasta_names: dict[str, str]) -> None:
        self.stage = stage
        self.meta_dir = Path(meta_dir)
        self.stor_dir = Path(stor_dir)
        self.fasta_names = dict(fasta_names)
        self.tmp_dir = self.meta_dir / f".tmp_{stage}"
        shutil.rmtree(self.tmp_dir, ignore_errors=True)
        self.tmp_dir.mkdir(parents=True, exist_ok=True)
        self.final_paths: dict[str, Path] = {}

    def place_file(self, src: Path, logical_name: str) -> Path:
        sz = src.stat().st_size
        if sz >= STOR_MIN_BYTES:
            self.stor_dir.mkdir(parents=True, exist_ok=True)
            dst = self.stor_dir / logical_name
            tmp_dst = self.stor_dir / f".{logical_name}.partial.{os.getpid()}"
            shutil.copyfile(src, tmp_dst)
            os.replace(tmp_dst, dst)
            src.unlink(missing_ok=True)
        else:
            self.meta_dir.mkdir(parents=True, exist_ok=True)
            dst = self.meta_dir / logical_name
            tmp_dst = self.meta_dir / f".{logical_name}.partial.{os.getpid()}"
            os.replace(src, tmp_dst)
            os.replace(tmp_dst, dst)
        self.final_paths[logical_name] = dst
        return dst


class _CohortBuilder:
    def __init__(self, base_stage: str, work_dir: Path, *, workers: int = 1) -> None:
        self.base_stage = base_stage
        self.work_dir = Path(work_dir)
        shutil.rmtree(self.work_dir, ignore_errors=True)
        self.work_dir.mkdir(parents=True, exist_ok=True)

        self.spool_path = self.work_dir / "records.spool"
        self._spool_fh = open(self.spool_path, "wb", buffering=1 << 20)
        self.part_writer = _UidPartWriter(self.work_dir / "uid_parts")

        self.used_gids: set[str] = set()
        self.order_gids: list[str] = []
        self.contigs: dict[str, tuple[bytes, array.array]] = {}
        self.spool_index: dict[str, tuple[int, int]] = {}
        self.ginfo: dict[str, _GenomeMeta] = {}

        self.prok_uids: set[bytes] = set()
        self.nonprok_kind_by_uid: dict[bytes, str] = {}
        self.seen_circ_by_uid: dict[bytes, bool] = {}

        self.left_out: list[tuple] = []
        self.skipped_members: list[tuple] = []
        self.skipped_records: list[tuple] = []
        self.trims: list[tuple] = []
        self.dtr_stats: Counter[str] = Counter()

        self.workers = max(1, int(workers))
        self._pool: ProcessPoolExecutor | None = (
            ProcessPoolExecutor(max_workers=self.workers, max_tasks_per_child=TASKS_PER_CHILD)
            if self.workers > 1
            else None
        )
        self._pending_gc: list[tuple[str, object]] = []
        self.gc_results: dict[str, dict] = {}
        self.viral_samples: dict[str, list[tuple[int, str, list[bytes]]]] = {}

    def close(self) -> None:
        if not self._spool_fh.closed:
            self._spool_fh.close()
        if self._pool is not None:
            self._pool.shutdown(wait=True)
            self._pool = None

    def unique_gid(self, sub: str, stem: str) -> str:
        clean = re.sub(r"[^A-Za-z0-9_.:|-]", "_", stem.strip()) or f"{sub}_genome"
        cand = clean if clean not in self.used_gids else f"{sub}__{clean}"
        k = 2
        while cand in self.used_gids:
            cand = f"{sub}__{clean}__{k}"
            k += 1
        self.used_gids.add(cand)
        return cand

    def _write_spool_record(self, gid: str, hdr: str, seq: bytes, width: int, cu_hex: str) -> str:
        tok = hdr.split(None, 1)[0] if hdr else gid
        clean_tok = f"{gid}__{tok}" if not tok.startswith(gid) else tok
        entry = f"{clean_tok}\t{width}\t{cu_hex}\t".encode("utf-8") + seq + b"\n"
        self._spool_fh.write(entry)
        return clean_tok

    def _submit_prok_screen(self, gid: str, seqs: list[bytes], tax: str, *, force_alt: bool = False) -> None:
        if self._pool is None:
            self.gc_results[gid] = screen_prokaryote_code(seqs, tax, force_alt=force_alt)
        else:
            fut = self._pool.submit(_prok_screen_worker, (gid, seqs, tax, force_alt))
            self._pending_gc.append((gid, fut))
            while len(self._pending_gc) >= self.workers * 8:
                g0, f0 = self._pending_gc.pop(0)
                self.gc_results[g0] = f0.result()[1]

    def _record_viral_sample(self, sub: str, gid: str, seqs: list[bytes]) -> None:
        bp = sum(len(s) for s in seqs)
        bucket = self.viral_samples.setdefault(sub, [])
        if len(bucket) < VIRAL_SCREEN_PER_SUB:
            bucket.append((bp, gid, seqs))
        else:
            # Keep longest/jumbophages (>= 50 kb) where alternative viral codes 15 & 25 concentrate
            min_idx = min(range(len(bucket)), key=lambda i: bucket[i][0])
            if bp > bucket[min_idx][0]:
                bucket[min_idx] = (bp, gid, seqs)

    def ingest_prokaryote_genome(
        self,
        sub: str,
        cat: str,
        stem: str,
        member: str,
        raw_recs: list[tuple[str, bytes, int]],
        *,
        tax: str = "",
        comp: str = "",
        cont: str = "",
        accession: str = "",
        assembly_level: str = "",
        manifest_bp: int = 0,
        default_qual: str = "mag_mq",
        force_alt_code: bool = False,
    ) -> None:
        clean_recs: list[tuple[str, bytes, int]] = []
        for hdr, seq, width in raw_recs:
            if not seq:
                continue
            if GAP_RE.search(seq) or seq.translate(None, IUPAC_BYTES):
                self.left_out.append((sub, member, stem, len(seq), "non_iupac_or_alignment_record"))
                return
            clean_recs.append((hdr, seq, width))
        if not clean_recs:
            return

        total_bp = sum(len(s) for _, s, _ in clean_recs)
        first_hdr = clean_recs[0][0]
        tax_probe = f"{tax} {first_hdr}".strip()
        euk_reason = classify_eukaryote_exclusion(
            stem, tax_probe, total_bp, manifest_bp=manifest_bp, member_path=member
        )
        if euk_reason is not None:
            self.left_out.append((sub, member, stem, total_bp, euk_reason))
            return

        gid = self.unique_gid(sub, stem)
        start_off = self._spool_fh.tell()
        cus: list[bytes] = []
        lens = array.array("I")
        seqs_screen: list[bytes] = []
        circ_hex: list[str] = []

        acc_found = accession
        if not acc_found:
            m_acc = ACC_GCA_RE.search(stem) or ACC_GCA_RE.search(first_hdr)
            if m_acc:
                acc_found = m_acc.group(0)

        for hdr, seq, width in clean_recs:
            cu = ids.contig_uid(seq)
            cu_hx = cu.hex()
            self.prok_uids.add(cu)
            is_c = bool(CIRCULAR_RE.search(hdr))
            self.seen_circ_by_uid[cu] = self.seen_circ_by_uid.get(cu, False) or is_c
            if self.seen_circ_by_uid[cu]:
                circ_hex.append(cu_hx)
            self._write_spool_record(gid, hdr, seq, width, cu_hx)
            cus.append(cu)
            lens.append(len(seq))
            seqs_screen.append(seq)
            self.part_writer.add(cu, len(seq))

        dedup_cus = list(dict.fromkeys(cus))
        dedup_lens = array.array("I")
        seen_u: set[bytes] = set()
        for cu, ln in zip(cus, lens):
            if cu not in seen_u:
                seen_u.add(cu)
                dedup_lens.append(ln)

        qual = _quality_from_meta(comp, cont, assembly_level, default_qual)
        self.contigs[gid] = (b"".join(dedup_cus), dedup_lens)
        self.spool_index[gid] = (start_off, self._spool_fh.tell() - start_off)
        self.ginfo[gid] = _GenomeMeta(
            subcohort=sub,
            category=cat,
            kind="prokaryote",
            quality=qual,
            accession=acc_found,
            taxonomy=tax,
            completeness=comp,
            contamination=cont,
            circular_uids=tuple(dict.fromkeys(circ_hex)),
        )
        self.order_gids.append(gid)
        self._submit_prok_screen(gid, seqs_screen, tax_probe, force_alt=force_alt_code)

    def ingest_viral_genome(
        self,
        sub: str,
        cat: str,
        gid_cand: str,
        member: str,
        raw_recs: list[tuple[str, bytes, int]],
        *,
        is_public_insdc: bool = False,
        tax: str = "",
        accession: str = "",
    ) -> None:
        if not raw_recs:
            return
        processed: list[tuple[str, bytes, int, bytes, bytes, int, bool, int]] = []
        for hdr, seq, width in raw_recs:
            if not seq:
                continue
            if GAP_RE.search(seq) or seq.translate(None, IUPAC_BYTES):
                self.left_out.append((sub, member, gid_cand, len(seq), "non_iupac_or_alignment_record"))
                return
            src_cu = ids.contig_uid(seq)
            if len(raw_recs) == 1:
                out_seq, circ, status = apply_viral_dtr_policy(hdr, seq, is_public_insdc=is_public_insdc)
                self.dtr_stats[status] += 1
                k_trim = len(seq) - len(out_seq)
                cu = ids.contig_uid(out_seq) if k_trim else src_cu
            else:
                out_seq = seq
                circ = bool(CIRCULAR_RE.search(hdr))
                self.dtr_stats["multi_contig_no_dtr"] += 1
                k_trim = 0
                cu = src_cu

            if cu in self.prok_uids or src_cu in self.prok_uids:
                hit_cu = cu if cu in self.prok_uids else src_cu
                self.skipped_records.append(
                    (gid_cand, sub, "virus", hit_cu.hex(), "contig_uid_already_in_prokaryote_genome")
                )
                return
            processed.append((hdr, out_seq, width, src_cu, cu, len(seq), circ, k_trim))

        if not processed:
            return

        gid = self.unique_gid(sub, gid_cand)
        start_off = self._spool_fh.tell()
        cus: list[bytes] = []
        lens = array.array("I")
        circ_hex: list[str] = []
        seqs_for_sample: list[bytes] = []

        for hdr, out_seq, width, src_cu, cu, src_len, circ, k_trim in processed:
            cu_hx = cu.hex()
            self.nonprok_kind_by_uid[cu] = "virus"
            self.seen_circ_by_uid[cu] = self.seen_circ_by_uid.get(cu, False) or circ
            tok = self._write_spool_record(gid, hdr, out_seq, width, cu_hx)
            if k_trim > 0:
                self.trims.append((sub, gid, tok, src_cu.hex(), cu_hx, src_len, k_trim, k_trim, len(out_seq)))
            cus.append(cu)
            lens.append(len(out_seq))
            seqs_for_sample.append(out_seq)
            self.part_writer.add(cu, len(out_seq))
            if self.seen_circ_by_uid[cu]:
                circ_hex.append(cu_hx)

        dedup_cus = list(dict.fromkeys(cus))
        dedup_lens = array.array("I")
        seen_u: set[bytes] = set()
        for cu, ln in zip(cus, lens):
            if cu not in seen_u:
                seen_u.add(cu)
                dedup_lens.append(ln)
        dedup_circ = tuple(dict.fromkeys(circ_hex))
        qual = "complete" if (len(dedup_cus) == 1 and len(dedup_circ) == 1) else "contig"

        acc_found = accession
        if not acc_found:
            m_acc = ACC_GCA_RE.search(gid_cand) or ACC_CNA_RE.search(gid_cand)
            if m_acc:
                acc_found = m_acc.group(0)

        self.contigs[gid] = (b"".join(dedup_cus), dedup_lens)
        self.spool_index[gid] = (start_off, self._spool_fh.tell() - start_off)
        self.ginfo[gid] = _GenomeMeta(
            subcohort=sub,
            category=cat,
            kind="virus",
            quality=qual,
            accession=acc_found,
            taxonomy=tax,
            completeness="",
            contamination="",
            circular_uids=dedup_circ,
        )
        self.order_gids.append(gid)
        self._record_viral_sample(sub, gid, seqs_for_sample)

    def finalize(
        self,
        *,
        index_dir: Path,
        meta_out: Path,
        fasta_out: Path,
        fasta_names_fn,
        source_meta_fn,
        root: Path | None,
        root_stages: Iterable[str],
        owner_inputs: dict[str, Path],
        later_inputs: dict[str, Path],
        inputs_home: Path,
        max_stage_new_bp: int,
        threads: int,
        memory_limit: str,
        external_deferred_tsv_gz: Path | None = None,
    ) -> dict:
        self._spool_fh.flush()
        _drop_cache(self._spool_fh.fileno())
        self._spool_fh.close()

        while self._pending_gc:
            g0, f0 = self._pending_gc.pop(0)
            self.gc_results[g0] = f0.result()[1]

        if not self.order_gids:
            raise Refused(f"{self.base_stage}: no qualifying genomes staged")

        # Ensure any late prokaryotic contig_uids also exclude earlier-ingested viral collisions
        kept_nonconflicting: list[str] = []
        for g in self.order_gids:
            info = self.ginfo[g]
            if info.kind != "prokaryote":
                raw, _ = self.contigs[g]
                uids = [raw[i : i + 16] for i in range(0, len(raw), 16)]
                bad_u = next((u for u in uids if u in self.prok_uids), None)
                if bad_u is not None:
                    self.skipped_records.append(
                        (g, info.subcohort, info.kind, bad_u.hex(), "contig_uid_already_in_prokaryote_genome")
                    )
                    continue
            kept_nonconflicting.append(g)

        kept_all = sorted(kept_nonconflicting)
        prok_gids = [g for g in kept_all if self.ginfo[g].kind == "prokaryote"]
        resolved_prok, prok_guids, code_conflicts = (
            resolve_within_stage_code_conflicts(
                prok_gids, {g: self.contigs[g] for g in prok_gids}, self.gc_results
            )
            if prok_gids
            else ({}, {}, [])
        )

        # Deduplicate exact DEC-27 genome_uid repeats across the cohort deterministically
        resolved_codes: dict[str, int] = {}
        genome_uids: dict[str, bytes] = {}
        seen_guids: dict[bytes, str] = {}
        distinct_gids: list[str] = []
        dec27_repeats = 0
        dec27_by_sub: Counter[str] = Counter()

        for g in kept_all:
            if g in resolved_prok:
                resolved_codes[g] = resolved_prok[g]
                gu = prok_guids[g]
            else:
                raw, _ = self.contigs[g]
                uids = [raw[i : i + 16] for i in range(0, len(raw), 16)]
                resolved_codes[g] = 11
                gu = ids.genome_uid(uids)
            genome_uids[g] = gu
            if gu in seen_guids:
                dec27_repeats += 1
                dec27_by_sub[self.ginfo[g].subcohort] += 1
                continue
            seen_guids[gu] = g
            distinct_gids.append(g)

        # Rebuild exact uid parts over surviving distinct_gids so ownership counts match staged genomes 100%
        clean_pw = _UidPartWriter(self.work_dir / "uid_parts_clean")
        for g in distinct_gids:
            raw, lens = self.contigs[g]
            for cu, ln in zip((raw[i : i + 16] for i in range(0, len(raw), 16)), lens):
                clean_pw.add(cu, int(ln))
        clean_pw.flush()

        own_all = _duck_ownership_from_parts(
            clean_pw.parts, root, root_stages, owner_inputs, later_inputs,
            self.work_dir, threads, memory_limit,
        )
        prior_owners = own_all["owners"]
        later_map = own_all["later"]

        # Screen sampled viral genomes across 11, 4, 15, 25
        v_dom: Counter[str] = Counter()
        v_eff: Counter[str] = Counter()
        v_c25_hits: list[dict] = []
        v_by_sub: dict[str, dict] = {}
        for sub, items in sorted(self.viral_samples.items()):
            sub_eff: Counter[str] = Counter()
            for bp_s, gid_s, seqs_s in items:
                if gid_s not in seen_guids.values():
                    continue
                vr = screen_viral_codes(seqs_s)
                v_dom[str(vr["dominant_table"])] += 1
                v_eff[str(vr["effective_code"])] += 1
                sub_eff[str(vr["effective_code"])] += 1
                if vr["use_c25"]:
                    v_c25_hits.append({"genome": gid_s, "subcohort": sub, "bp": bp_s, **vr})
            v_by_sub[sub] = {"sampled": sum(sub_eff.values()), "by_effective_code": dict(sorted(sub_eff.items()))}
        viral_screen_summary = {
            "sampled_genomes": sum(v_eff.values()),
            "by_dominant_table": dict(sorted(v_dom.items())),
            "by_effective_code": dict(sorted(v_eff.items())),
            "code25_hits": v_c25_hits,
            "by_subcohort": v_by_sub,
        }

        accs_to_check = sorted({
            r232_index.nover(self.ginfo[g].accession)
            for g in distinct_gids
            if self.ginfo[g].accession and ACC_GCA_RE.match(self.ginfo[g].accession)
        })
        look_map = {
            r232_index.nover(x["accession"]): x
            for x in (r232_index.lookup(index_dir, accs_to_check) if accs_to_check else [])
        }

        total_new_bp = own_all["bases_new"]
        if total_new_bp <= max_stage_new_bp:
            stage_slices: list[tuple[str, list[str]]] = [(self.base_stage, distinct_gids)]
        elif total_new_bp > 3 * max_stage_new_bp:
            raise Refused(
                f"{self.base_stage}: net-new bases {total_new_bp} exceed 3 x {max_stage_new_bp} "
                "(requires > 3 stage templates; stop and consult orchestrator)"
            )
        else:
            planned_slices = 2 if total_new_bp <= 2 * max_stage_new_bp else 3
            packed_slices: list[list[str]] = [[]]
            slice_new_bps: list[int] = [0]
            seen_pack_cu: set[bytes] = set(prior_owners)
            assigned_new = 0
            for g in distinct_gids:
                raw, lens = self.contigs[g]
                marg = 0
                new_u: list[bytes] = []
                for cu, ln in zip((raw[i : i + 16] for i in range(0, len(raw), 16)), lens):
                    if cu not in seen_pack_cu:
                        marg += int(ln)
                        new_u.append(cu)
                cur_idx = len(packed_slices) - 1
                rem_slices = max(1, planned_slices - cur_idx)
                rem_total = max(0, total_new_bp - (assigned_new - slice_new_bps[cur_idx]))
                target_bp = rem_total // rem_slices
                can_fit = (not packed_slices[cur_idx]) or (slice_new_bps[cur_idx] + marg <= max_stage_new_bp)
                want_more = (
                    rem_slices == 1
                    or slice_new_bps[cur_idx] < target_bp
                    or (rem_total - slice_new_bps[cur_idx]) > (rem_slices - 1) * max_stage_new_bp
                )
                if can_fit and want_more:
                    packed_slices[cur_idx].append(g)
                    slice_new_bps[cur_idx] += marg
                else:
                    packed_slices.append([g])
                    slice_new_bps.append(marg)
                assigned_new += marg
                seen_pack_cu.update(new_u)

            non_empty = [sl for sl in packed_slices if sl]
            if len(non_empty) > 3 or any(bp > max_stage_new_bp for bp in slice_new_bps):
                raise Refused(
                    f"{self.base_stage}: packed into {len(non_empty)} slices (bps={slice_new_bps}), exceeding cap {max_stage_new_bp}"
                )
            if len(non_empty) == 1:
                stage_slices = [(self.base_stage, non_empty[0])]
            else:
                stage_slices = [(f"{self.base_stage}{chr(ord('A') + i)}", sl) for i, sl in enumerate(non_empty)]

        stages_rep: dict[str, dict] = {}
        stages_written: list[str] = []
        cumulative_owners = dict(prior_owners)

        with open(self.spool_path, "rb", buffering=1 << 20) as spool_rd:
            for s_idx, (st_name, gids_slice) in enumerate(stage_slices):
                stages_written.append(st_name)
                m_dir = Path(meta_out) / st_name
                s_dir = Path(fasta_out) / st_name
                shutil.rmtree(m_dir, ignore_errors=True)
                m_dir.mkdir(parents=True, exist_ok=True)
                fnames = fasta_names_fn(st_name)
                sw = _StageWriter(st_name, m_dir, s_dir, fnames)

                # Harmonize circularity and category (`open` wins over `restricted` on shared contig_uid) within slice
                slice_circ_uid: dict[bytes, bool] = {}
                slice_cat_uid: dict[bytes, str] = {}
                for g in gids_slice:
                    info = self.ginfo[g]
                    cset = {bytes.fromhex(hx) for hx in info.circular_uids}
                    raw, _ = self.contigs[g]
                    for i in range(0, len(raw), 16):
                        cu = raw[i : i + 16]
                        slice_circ_uid[cu] = slice_circ_uid.get(cu, False) or (cu in cset)
                        if info.category == "open" or cu not in slice_cat_uid:
                            slice_cat_uid[cu] = info.category

                # Stream FASTAs by category via deterministic BGZF (`BgzfStreamWriter`), writing each contig_uid once
                written_uid_in_slice: set[bytes] = set()
                gz_handles: dict[str, tuple[Path, BgzfStreamWriter]] = {}
                used_cats: list[str] = []
                spool_bytes_since_fadvise = 0

                def _get_gz(cat_k: str) -> BgzfStreamWriter:
                    if cat_k not in gz_handles:
                        raw_p = sw.tmp_dir / fnames[cat_k]
                        gfh = BgzfStreamWriter(raw_p, pool=self._pool)
                        gz_handles[cat_k] = (raw_p, gfh)
                        used_cats.append(cat_k)
                    return gz_handles[cat_k][1]

                genomes_json_list: list[dict] = []
                rec_tsv_tmp = sw.tmp_dir / "records.tsv"
                r232_rows: list[tuple] = []
                gc_rows: list[tuple] = []
                r232_counts: Counter[str] = Counter()
                sub_counts: Counter[str] = Counter()
                kind_counts: Counter[str] = Counter()
                code_counts: Counter[str] = Counter()
                held_by_slice: Counter[str] = Counter()
                held_bp_slice: Counter[str] = Counter()
                slice_distinct_cu: dict[bytes, int] = {}
                genome_input_rows = 0
                ordinal = 0

                try:
                    with open(rec_tsv_tmp, "w", encoding="utf-8", newline="", buffering=1 << 20) as rec_fh:
                        rec_w = csv.writer(rec_fh, delimiter="\t", lineterminator="\n")
                        rec_w.writerow(RECORDS_HEAD)

                        for g in gids_slice:
                            info = self.ginfo[g]
                            raw, lens = self.contigs[g]
                            uids = [raw[i : i + 16] for i in range(0, len(raw), 16)]
                            circ_hex = [u.hex() for u in uids if slice_circ_uid.get(u, False)]
                            gcode = resolved_codes[g]
                            tot_bp_g = int(sum(lens))
                            genomes_json_list.append({
                                "contig_uids": [u.hex() for u in uids],
                                "genetic_code": gcode,
                                "kind": info.kind,
                                "circular": circ_hex,
                                "assembly_quality": info.quality,
                            })
                            genome_input_rows += len(uids)
                            sub_counts[info.subcohort] += 1
                            kind_counts[info.kind] += 1
                            code_counts[str(gcode)] += 1

                            if info.kind == "prokaryote":
                                gcr = self.gc_results.get(g, {})
                                gc_rows.append((
                                    g,
                                    info.subcohort,
                                    info.taxonomy,
                                    tot_bp_g,
                                    len(uids),
                                    info.quality,
                                    gcode,
                                    gcr.get("reason", ""),
                                    str(bool(gcr.get("tested_alt", False))).lower(),
                                    "" if gcr.get("cd_11") is None else str(gcr["cd_11"]),
                                    "" if gcr.get("cd_4") is None else str(gcr["cd_4"]),
                                    "" if gcr.get("cd_25") is None else str(gcr["cd_25"]),
                                ))

                            # Write unseen contigs from spool without re-hashing
                            if any(u not in written_uid_in_slice for u in uids):
                                off, byte_len = self.spool_index[g]
                                spool_rd.seek(off)
                                chunk = spool_rd.read(byte_len)
                                spool_bytes_since_fadvise += len(chunk)
                                if spool_bytes_since_fadvise >= (64 << 20):
                                    _drop_cache(spool_rd.fileno())
                                    spool_bytes_since_fadvise = 0
                                for line in chunk.split(b"\n"):
                                    if not line:
                                        continue
                                    tok_b, width_b, cu_hex_b, seq_b = line.split(b"\t", 3)
                                    cu = bytes.fromhex(cu_hex_b.decode("ascii"))
                                    if cu in written_uid_in_slice:
                                        continue
                                    written_uid_in_slice.add(cu)
                                    gz = _get_gz(slice_cat_uid.get(cu, info.category))
                                    w = max(60, int(width_b))
                                    rec_bytes = (
                                        b">" + tok_b + b"\n"
                                        + b"\n".join(seq_b[i : i + w] for i in range(0, len(seq_b), w))
                                        + b"\n"
                                    )
                                    gz.write(rec_bytes)

                            for r_ord, (cu, ln) in enumerate(zip(uids, lens)):
                                slice_distinct_cu.setdefault(cu, int(ln))
                                own_st = cumulative_owners.get(cu, "")
                                lat_st = later_map.get(cu, "") if not own_st else ""
                                rec_w.writerow([
                                    ordinal, info.subcohort, g, r_ord, cu.hex(), int(ln),
                                    info.kind, info.quality, gcode,
                                    "true" if slice_circ_uid.get(cu, False) else "false",
                                    own_st, lat_st,
                                ])
                                ordinal += 1

                            # r232 status row
                            acc_n = r232_index.nover(info.accession) if info.accession else ""
                            lk = look_map.get(acc_n)
                            if lk is not None:
                                in_gtdb = bool(lk["in_gtdb_r232"])
                                is_rep = bool(lk.get("is_representative"))
                                in_glob = bool(lk["in_globdb_r232"])
                                if in_gtdb and in_glob:
                                    st_r = "in_both_gtdb_and_globdb_r232"
                                elif in_gtdb:
                                    st_r = "in_gtdb_r232_only"
                                elif in_glob:
                                    st_r = "in_globdb_r232_only"
                                else:
                                    st_r = "accession_not_in_r232"
                                r232_rows.append((
                                    g, info.subcohort, info.kind, info.quality, info.accession, st_r,
                                    str(in_gtdb).lower(), str(is_rep).lower(),
                                    lk.get("representative") or "",
                                    lk.get("species") or "",
                                    str(in_glob).lower(),
                                    lk.get("globdb_r232_id") or "",
                                    info.taxonomy,
                                    info.completeness, info.contamination,
                                    len(uids), int(sum(lens)),
                                ))
                            else:
                                st_r = "not_visible_to_accession_test"
                                r232_rows.append((
                                    g, info.subcohort, info.kind, info.quality, info.accession, st_r,
                                    "false", "false", "", "", "false", "",
                                    info.taxonomy, info.completeness, info.contamination,
                                    len(uids), int(sum(lens)),
                                ))
                            r232_counts[st_r] += 1
                finally:
                    for _, gfh in gz_handles.values():
                        gfh.close()

                for cu, ln in slice_distinct_cu.items():
                    own_st = cumulative_owners.get(cu)
                    if own_st:
                        held_by_slice[own_st] += 1
                        held_bp_slice[own_st] += ln
                    else:
                        cumulative_owners[cu] = st_name

                # Place FASTAs & records.tsv according to >= 64 MiB /stor rule
                objs_prod: list[dict] = []
                objs_stag: list[dict] = []
                smeta_map = source_meta_fn()
                sums_list: list[tuple[str, str]] = []
                placed_files: dict[str, dict] = {}

                for cat_k in used_cats:
                    fname = fnames[cat_k]
                    final_fa = sw.place_file(sw.tmp_dir / fname, fname)
                    sha_fa = _sha256_file(final_fa)
                    sz_fa = final_fa.stat().st_size
                    placed_files[fname] = {"path": str(final_fa), "bytes": sz_fa, "sha256": sha_fa}
                    objs_prod.append({"path": str(Path(inputs_home) / st_name / fname), **smeta_map[cat_k]})
                    objs_stag.append({"path": str(final_fa), **smeta_map[cat_k]})
                    sums_list.append((sha_fa, fname))

                final_rec = sw.place_file(rec_tsv_tmp, "records.tsv")
                placed_files["records.tsv"] = {
                    "path": str(final_rec),
                    "bytes": final_rec.stat().st_size,
                    "sha256": _sha256_file(final_rec),
                }

                # Metadata JSONs always live in m_dir (s2_check_inputs & stage_driver expect them in meta dir)
                gj_path = m_dir / "genomes.json"
                oj_path = m_dir / "objects.json"
                ojs_path = m_dir / "objects_staging.json"
                gj_path.write_text(json.dumps(genomes_json_list, indent=1) + "\n", encoding="utf-8")
                oj_path.write_text(json.dumps(objs_prod, indent=1) + "\n", encoding="utf-8")
                ojs_path.write_text(json.dumps(objs_stag, indent=1) + "\n", encoding="utf-8")

                sha_gj = _sha256_file(gj_path)
                sha_oj = _sha256_file(oj_path)
                sums_full = [(sha_gj, "genomes.json"), (sha_oj, "objects.json"), *sums_list]
                placed_files["genomes.json"] = {"path": str(gj_path), "bytes": gj_path.stat().st_size, "sha256": sha_gj}
                placed_files["objects.json"] = {"path": str(oj_path), "bytes": oj_path.stat().st_size, "sha256": sha_oj}
                placed_files["objects_staging.json"] = {
                    "path": str(ojs_path), "bytes": ojs_path.stat().st_size, "sha256": _sha256_file(ojs_path)
                }

                r232_p = sw.tmp_dir / "r232_status.tsv"
                make_inputs._write_tsv(r232_p, STATUS_HEAD, r232_rows)
                final_r232 = sw.place_file(r232_p, "r232_status.tsv")
                placed_files["r232_status.tsv"] = {
                    "path": str(final_r232), "bytes": final_r232.stat().st_size, "sha256": _sha256_file(final_r232)
                }

                # Write cohort-wide sidecar audit tables on the first slice (and empty header stubs on slice B)
                sidecars = (
                    ("genetic_codes.tsv", GC_HEAD, gc_rows),
                    ("left_out.tsv", LEFT_HEAD, self.left_out if s_idx == 0 else []),
                    ("skipped_members.tsv", SKIP_MEM_HEAD, self.skipped_members if s_idx == 0 else []),
                    ("skipped_records.tsv", SKIP_REC_HEAD, self.skipped_records if s_idx == 0 else []),
                    ("dtr_trims.tsv", TRIMS_HEAD, self.trims if s_idx == 0 else []),
                )
                for sc_name, sc_head, sc_rows in sidecars:
                    sc_tmp = sw.tmp_dir / sc_name
                    make_inputs._write_tsv(sc_tmp, sc_head, sc_rows)
                    sc_fin = sw.place_file(sc_tmp, sc_name)
                    placed_files[sc_name] = {
                        "path": str(sc_fin), "bytes": sc_fin.stat().st_size, "sha256": _sha256_file(sc_fin)
                    }

                if s_idx == 0 and external_deferred_tsv_gz is not None and Path(external_deferred_tsv_gz).is_file():
                    def_name = Path(external_deferred_tsv_gz).name
                    def_tmp = sw.tmp_dir / def_name
                    shutil.copyfile(external_deferred_tsv_gz, def_tmp)
                    def_fin = sw.place_file(def_tmp, def_name)
                    placed_files[def_name] = {
                        "path": str(def_fin), "bytes": def_fin.stat().st_size, "sha256": _sha256_file(def_fin)
                    }

                shutil.rmtree(sw.tmp_dir, ignore_errors=True)

                tot_slice_bp = sum(slice_distinct_cu.values())
                held_slice_bp = sum(held_bp_slice.values())
                stages_rep[st_name] = {
                    "genomes": len(genomes_json_list),
                    "genome_input_rows": genome_input_rows,
                    "distinct_contigs": len(slice_distinct_cu),
                    "total_bases": tot_slice_bp,
                    "contigs_new": len(slice_distinct_cu) - sum(held_by_slice.values()),
                    "bases_new": tot_slice_bp - held_slice_bp,
                    "circular_genomes": sum(1 for g in genomes_json_list if g["circular"]),
                    "by_subcohort": dict(sorted(sub_counts.items())),
                    "by_kind": dict(sorted(kind_counts.items())),
                    "by_genetic_code": dict(sorted(code_counts.items())),
                    "r232_status_counts": dict(sorted(r232_counts.items())),
                    "held_by": dict(sorted(held_by_slice.items())),
                    "held_bases": dict(sorted(held_bp_slice.items())),
                    "dtr_stats": dict(sorted(self.dtr_stats.items())) if s_idx == 0 else {},
                    "viral_code_screen": viral_screen_summary,
                    "sums": sums_full,
                    "files": placed_files,
                }

        return {
            "cohort": self.base_stage,
            "stages_written": stages_written,
            "input_genomes_nonconflicting": len(kept_all),
            "dec27_exact_repeats": dec27_repeats,
            "dec27_by_subcohort": dict(sorted(dec27_by_sub.items())),
            "distinct_genomes_total": len(distinct_gids),
            "within_stage_code_conflicts": code_conflicts,
            "left_out_count": len(self.left_out),
            "skipped_members_count": len(self.skipped_members),
            "skipped_records_count": len(self.skipped_records),
            "dtr_trims_count": len(self.trims),
            "stages": stages_rep,
        }


# ==================================================================================================================
# 6. Archive/directory walkers for `EXT2` (20 subcohorts) and `PHG2` (15 subcohorts)
# ==================================================================================================================


def _collect_files(dirs: Sequence[Path]) -> list[Path]:
    seen_paths: set[Path] = set()
    seen_names: set[str] = set()
    out: list[Path] = []
    for d in dirs:
        d = Path(d)
        if not d.exists():
            continue
        if d.is_file():
            rp = d.resolve()
            if rp not in seen_paths:
                seen_paths.add(rp)
                out.append(d)
            continue
        for fp in sorted(d.rglob("*")):
            if fp.is_file() and fp.name not in ("SHA256SUMS", "SOURCE_URLS.tsv", "STOP") and not fp.name.startswith("."):
                rp = fp.resolve()
                if rp not in seen_paths and fp.name not in seen_names:
                    seen_paths.add(rp)
                    seen_names.add(fp.name)
                    out.append(fp)
    return out


def _read_stream_as_dna_or_skip(
    stream,
    sub: str,
    member_label: str,
    size_bytes: int,
    cb: _CohortBuilder,
) -> list[tuple[str, bytes, int]] | None:
    """Parse candidate FASTA stream; skip `.faa` proteins, `.ffn` Prodigal genes, or tables into `skipped_members`."""
    recs: list[tuple[str, bytes, int]] = []
    kinds: set[str] = set()
    ffn_n = 0
    try:
        for _, hdr, seq, width in iter_fasta_fast(stream):
            if not seq:
                continue
            ffn_n += bool(PRODIGAL_FFN_HDR_RE.match(hdr))
            k = _seq_alphabet(seq)
            kinds.add(k)
            recs.append((hdr, seq, width))
    except (ValueError, UnicodeDecodeError, OSError, EOFError, zlib.error, lzma.LZMAError):
        cb.skipped_members.append((sub, member_label, size_bytes, "", "non_fasta_or_table_member"))
        return None

    if not recs:
        cb.skipped_members.append((sub, member_label, size_bytes, "", "empty_or_non_fasta_member"))
        return None
    if ffn_n > 0 and ffn_n * 2 >= len(recs):
        cb.skipped_members.append((sub, member_label, size_bytes, "", "prodigal_ffn_gene_sequences_not_genomes"))
        return None
    if "protein" in kinds and "dna" not in kinds:
        cb.skipped_members.append((sub, member_label, size_bytes, "", "protein_fasta_member"))
        return None
    if "alignment" in kinds and "dna" not in kinds:
        cb.skipped_members.append((sub, member_label, size_bytes, "", "alignment_fasta_with_gaps"))
        return None
    return recs


def _iter_nested_archive_dna_members(
    raw_stream,
    outer_label: str,
    sub: str,
    cb: _CohortBuilder,
    extra_meta: dict[str, dict] | None = None,
    skip_member_fn=None,
) -> list[tuple[str, list[tuple[str, bytes, int]]]]:
    low_outer = outer_label.lower()
    dna_items: list[tuple[str, list[tuple[str, bytes, int]]]] = []
    if low_outer.endswith(".zip"):
        with zipfile.ZipFile(io.BytesIO(raw_stream.read())) as izf:
            for iinfo in sorted(izf.infolist(), key=lambda x: x.filename):
                if iinfo.is_dir():
                    continue
                imname = iinfo.filename
                ilabel = f"{outer_label}:{imname}"
                if _is_macosx_meta(imname):
                    cb.skipped_members.append((sub, ilabel, iinfo.file_size, "", "macosx_metadata_fork"))
                    continue
                ilow = imname.lower()
                ibase = os.path.basename(ilow)
                if extra_meta is not None and (ibase.startswith("mbin_datafile") or ibase.endswith(".tsv")):
                    with izf.open(iinfo) as iraw:
                        txt = iraw.read().decode("utf-8", errors="replace").splitlines()
                    _merge_meta(extra_meta, parse_delimited_mag_meta_lines(txt, "\t"))
                    cb.skipped_members.append((sub, ilabel, iinfo.file_size, "", "nested_metadata_table"))
                    continue
                if any(ilow.endswith(x) for x in NON_SEQ_TABLE_EXTS) or ilow.endswith((".faa", ".faa.gz", ".ffn", ".ffn.gz")) or ibase == "readme":
                    cb.skipped_members.append((sub, ilabel, iinfo.file_size, "", "non_dna_archive_member"))
                    continue
                if skip_member_fn is not None and skip_member_fn(ilabel):
                    continue
                with izf.open(iinfo) as iraw, _open_member_magic(iraw) as ist:
                    recs = _read_stream_as_dna_or_skip(ist, sub, ilabel, iinfo.file_size, cb)
                if recs is not None:
                    dna_items.append((ilabel, recs))
        return dna_items

    tmode = "r|*" if low_outer.endswith((".gz", ".tgz", ".bz2", ".tbz2", ".xz", ".txz")) else "r|"
    with tarfile.open(fileobj=raw_stream, mode=tmode) as itf:
        for im in itf:
            if not im.isfile():
                continue
            imname = im.name
            ilabel = f"{outer_label}:{imname}"
            if _is_macosx_meta(imname):
                cb.skipped_members.append((sub, ilabel, im.size, "", "macosx_metadata_fork"))
                continue
            ilow = imname.lower()
            ibase = os.path.basename(ilow)
            if extra_meta is not None and (ibase.startswith("mbin_datafile") or ibase.endswith(".tsv")):
                ief = itf.extractfile(im)
                if ief is not None:
                    with ief:
                        txt = ief.read().decode("utf-8", errors="replace").splitlines()
                    _merge_meta(extra_meta, parse_delimited_mag_meta_lines(txt, "\t"))
                cb.skipped_members.append((sub, ilabel, im.size, "", "nested_metadata_table"))
                continue
            if any(ilow.endswith(x) for x in NON_SEQ_TABLE_EXTS) or ilow.endswith((".faa", ".faa.gz", ".ffn", ".ffn.gz")) or ibase == "readme":
                cb.skipped_members.append((sub, ilabel, im.size, "", "non_dna_archive_member"))
                continue
            if skip_member_fn is not None and skip_member_fn(ilabel):
                continue
            ief = itf.extractfile(im)
            if ief is None:
                continue
            with ief, _open_member_magic(ief) as ist:
                recs = _read_stream_as_dna_or_skip(ist, sub, ilabel, im.size, cb)
            if recs is not None:
                dna_items.append((ilabel, recs))
    return dna_items


def _iter_archive_dna_members(
    arc_path: Path,
    sub: str,
    cb: _CohortBuilder,
    extra_meta: dict[str, dict] | None = None,
    skip_member_fn=None,
) -> Iterator[tuple[str, list[tuple[str, bytes, int]]]]:
    mg = magic_format(arc_path)
    if mg == "rar":
        bsdtar = shutil.which("bsdtar")
        if bsdtar is None:
            cb.left_out.append(
                (sub, arc_path.name, arc_path.stem, 0, "rar5_archive_no_extractor_in_image")
            )
            return
        proc = subprocess.run([bsdtar, "-tf", str(arc_path)], capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            cb.left_out.append((sub, arc_path.name, arc_path.stem, 0, "rar5_archive_unreadable"))
            return
        for mname in sorted(ln.strip() for ln in proc.stdout.splitlines() if ln.strip()):
            if mname.endswith("/") or _is_macosx_meta(mname):
                continue
            label = f"{arc_path.name}:{mname}"
            if any(mname.lower().endswith(x) for x in NON_SEQ_TABLE_EXTS) or mname.lower().endswith((".faa", ".faa.gz")):
                cb.skipped_members.append((sub, label, 0, "", "non_dna_archive_member"))
                continue
            if skip_member_fn is not None and skip_member_fn(label):
                continue
            ex = subprocess.Popen([bsdtar, "-xOf", str(arc_path), mname], stdout=subprocess.PIPE)
            try:
                assert ex.stdout is not None
                with _open_member_magic(ex.stdout) as st:
                    recs = _read_stream_as_dna_or_skip(st, sub, label, 0, cb)
            finally:
                if ex.stdout:
                    ex.stdout.close()
                ex.wait()
            if recs is not None:
                yield label, recs
        return

    if mg == "zip":
        with zipfile.ZipFile(arc_path) as zf:
            for info in sorted(zf.infolist(), key=lambda x: x.filename):
                if info.is_dir():
                    continue
                mname = info.filename
                label = f"{arc_path.name}:{mname}"
                if _is_macosx_meta(mname):
                    cb.skipped_members.append((sub, label, info.file_size, "", "macosx_metadata_fork"))
                    continue
                low = mname.lower()
                if low.endswith(NESTED_ARCHIVE_EXTS):
                    with zf.open(info) as raw:
                        yield from _iter_nested_archive_dna_members(
                            raw, label, sub, cb, extra_meta=extra_meta, skip_member_fn=skip_member_fn
                        )
                    continue
                if any(low.endswith(x) for x in NON_SEQ_TABLE_EXTS) or low.endswith((".faa", ".faa.gz", ".ffn", ".ffn.gz")):
                    cb.skipped_members.append((sub, label, info.file_size, "", "non_dna_archive_member"))
                    continue
                if skip_member_fn is not None and skip_member_fn(label):
                    continue
                with zf.open(info) as raw, _open_member_magic(raw) as st:
                    recs = _read_stream_as_dna_or_skip(st, sub, label, info.file_size, cb)
                if recs is not None:
                    yield label, recs
        return

    if _is_tar_container(arc_path, mg):
        mode = "r|*" if mg in ("gzip", "bzip2", "xz") else "r|"
        with tarfile.open(arc_path, mode) as tf:
            for m in tf:
                if not m.isfile():
                    continue
                mname = m.name
                label = f"{arc_path.name}:{mname}"
                if _is_macosx_meta(mname):
                    cb.skipped_members.append((sub, label, m.size, "", "macosx_metadata_fork"))
                    continue
                low = mname.lower()
                if low.endswith(NESTED_ARCHIVE_EXTS):
                    ef = tf.extractfile(m)
                    if ef is not None:
                        with ef:
                            yield from _iter_nested_archive_dna_members(
                                ef, label, sub, cb, extra_meta=extra_meta, skip_member_fn=skip_member_fn
                            )
                    continue
                if any(low.endswith(x) for x in NON_SEQ_TABLE_EXTS) or low.endswith((".faa", ".faa.gz", ".ffn", ".ffn.gz")):
                    cb.skipped_members.append((sub, label, m.size, "", "non_dna_archive_member"))
                    continue
                if skip_member_fn is not None and skip_member_fn(label):
                    continue
                ef = tf.extractfile(m)
                if ef is None:
                    continue
                with ef, _open_member_magic(ef) as st:
                    recs = _read_stream_as_dna_or_skip(st, sub, label, m.size, cb)
                if recs is not None:
                    yield label, recs


def _ext2_fasta_names(stage: str) -> dict[str, str]:
    low = stage.lower()
    return {
        "open": f"{low}_open.fna.gz",
        "restricted": f"{low}_restricted.fna.gz",
    }


def _ext2_source_meta(retrieved_at: str) -> dict[str, dict]:
    return {
        "open": {
            "source_name": "tower_ext2_open",
            "source_release": (
                "Extreme-niche prokaryotic species representatives, isolates, and viral genomes from verified open and "
                "INSDC sources: ACIDO_SPG NCBI & Sponge subsets (figshare:33269484 / zenodo:13266492), NX2_CAVE "
                "(figshare:29554673), GFS1 (INSDC PRJNA781406, >20 Mb eukaryote assemblies excluded to C-60), OIL1 "
                "(figshare:31337758), DESERT_MONASH (figshare:24302833), DESERT_QAIDAM (zenodo:15743210), GXM1 "
                "(figshare:29320385), CAVE_AERO1 (INSDC PRJNA1048116), PALEO_CALC1 (Edmond 10.17617/3.COCL7R), "
                "NGOM1 (INSDC PRJNA1171802), SODA1 (INSDC PRJNA857294), CCZ1 (zenodo:20629959), KERM1 "
                "(figshare:28253495/30020233), AMD_CPRV1 (INSDC PRJNA648034), SUBSURF_WT29A (zenodo:22053915), "
                "and ATAC1 (INSDC PRJEB60556); staged by c92_ext2_phg2_inputs.py (DEC-59, DEC-60, DEC-65, DEC-80 (3), DEC-88)"
            ),
            "license": "INSDC / CC BY 4.0 / cc-by-4.0 / CC0-1.0 (provider records verified; DEC-80 (3))",
            "redistributable": True,
            "retrieved_at": retrieved_at,
        },
        "restricted": {
            "source_name": "tower_ext2_restricted",
            "source_release": (
                "Extreme-niche prokaryotic and viral genomes from JGI IMG/M, mOTUs-db, or unconfirmed-licence sources: "
                "ACIDO_SPG JGI & mOTUs-db subsets (figshare:33269484), MOS1 JGI IMG Arctic sea-ice MAGs "
                "(figshare:25746222, >20 Mb eukaryote bins excluded to C-60), NX2_EXTREME Hatiba Mons Red Sea vent MAGs "
                "(zenodo:19235833), FLHC1 freshwater metaHi-C HAGs/vHAGs (zenodo:15856862), and TSV1_UK_PEATLAND "
                "prokaryotic MAGs (zenodo:21773290); staged by c92_ext2_phg2_inputs.py (DEC-59, DEC-60, DEC-80 (3), DEC-88)"
            ),
            "license": "JGI IMG/M / mOTUs-db / unconfirmed batch-2/3 provider record (DEC-80 (3))",
            "redistributable": False,
            "retrieved_at": retrieved_at,
        },
    }


def _phg2_fasta_names(stage: str) -> dict[str, str]:
    low = stage.lower()
    return {
        "open": f"{low}_open.fna.gz",
        "restricted": f"{low}_restricted.fna.gz",
    }


def _phg2_source_meta(retrieved_at: str) -> dict[str, dict]:
    return {
        "open": {
            "source_name": "tower_phg2_open",
            "source_release": (
                "Environmental DNA phage and virome catalogs from verified open sources: TYMEFLIES_V species-level "
                "vOTU representatives (figshare:24915750), GSVC (zenodo:22159188), HOVD (zenodo:17143670), GSV1 Global "
                "Soil Virus Atlas QA/QC-verified viral contigs (PNNL DataHub 10.25584/2229733, CC0), CGVD "
                "(zenodo:14684892), WRGV1 (zenodo:20544493), PF_VLP1 (zenodo:15637204), GHV (zenodo:21450953), and "
                "OILV1 (figshare:24298258); staged by c92_ext2_phg2_inputs.py (DEC-59, DEC-65, DEC-80 (3), DEC-88)"
            ),
            "license": "CC BY 4.0 / cc-by-4.0 / CC0 (provider records verified; DEC-80 (3))",
            "redistributable": True,
            "retrieved_at": retrieved_at,
        },
        "restricted": {
            "source_name": "tower_phg2_restricted",
            "source_release": (
                "Environmental DNA virome catalogs with unconfirmed or non-redistributable provider licence records: "
                "RV1 Rumen Virome Database (zenodo:7412085), TSV1 terrestrial/peatland/soil prophage, TPLV & UK "
                "peatland vMAGs (zenodo:19510112/21773290, figshare:51500924), DSV1 hydrothermal vent & coral viruses "
                "(figshare:43971075/47650567), MOPUP_MICRO Microviricetes genomes (GitHub martinez-zacharya/MOP-UP), "
                "PALEO_HELIUS Heliusvirales (zenodo:8328078), and GPB_PHAGE phage assemblies (CNGB CNP0004979); "
                "staged by c92_ext2_phg2_inputs.py (DEC-65, DEC-80 (3), DEC-88)"
            ),
            "license": "unconfirmed / empty Zenodo licence / GitHub master / CNGBdb-open (DEC-80 (3))",
            "redistributable": False,
            "retrieved_at": retrieved_at,
        },
    }


def _acido_genome_cat(mrow: dict) -> str:
    src = (mrow.get("source") or "").strip().lower()
    if src in ("jgi", "motus-db", "motus", "img", "img/m"):
        return "restricted"
    return "open"


def _is_protected_isolate_or_closed(
    recs: Sequence[tuple[str, bytes, int]],
    *,
    assembly_level: str = "",
    organism_name: str = "",
    is_isolate_flag: str = "",
) -> bool:
    lvl = (assembly_level or "").strip().lower()
    if lvl in ("complete genome", "chromosome"):
        return True
    if (is_isolate_flag or "").strip().lower() in ("true", "yes", "1", "isolate"):
        return True
    org_low = (organism_name or "").lower()
    if "isolate" in org_low and "metagenome" not in org_low:
        return True
    if len(recs) == 1 and bool(CIRCULAR_RE.search(recs[0][0] or "")):
        return True
    return False


def stage_ext2(
    dir_map: dict[str, list[Path]],
    index_dir: Path,
    meta_out: Path,
    fasta_out: Path,
    *,
    root: Path | None = None,
    root_stages: Iterable[str] = ROOT_STAGES,
    owner_inputs: dict[str, Path] | None = None,
    later_inputs: dict[str, Path] | None = None,
    unrelayed_entries: Sequence[tuple[str, int, str, str]] = (),
    left_out_entries: Sequence[tuple[str, str, str, int, str]] = (),
    derep_json: Path | None = None,
    derep_deferred_tsv_gz: Path | None = None,
    inputs_home: Path = Path("/tmp/if2453/s2/inputs"),
    max_stage_new_bp: int = DEFAULT_MAX_STAGE_NEW_BP,
    retrieved_at: str = EXT2_RETRIEVED_AT,
    work: Path | None = None,
    threads: int = 2,
    memory_limit: str = "4GB",
    workers: int = 1,
) -> dict:
    """Stage `EXT2` (`EXT2`, `EXT2A`+`EXT2B`, or `EXT2A`..`EXT2C`) across extreme-niche prokaryote + mixed directories."""
    owner_inputs = dict(owner_inputs or {})
    later_inputs = dict(later_inputs or {})
    work_dir = Path(work) if work is not None else (Path(meta_out) / "_work_ext2")

    keep_derep: set[str] | None = None
    deferred_derep: set[str] | None = None
    if derep_json is not None and Path(derep_json).is_file():
        dj = json.loads(Path(derep_json).read_text(encoding="utf-8"))
        if "deferred_keys" in dj:
            deferred_derep = set(dj["deferred_keys"])
        keep_derep = set(dj.get("keep_keys", []))

    def _is_derep_skipped(sub_k: str, cand_key: str) -> bool:
        if sub_k in EXT2_ALREADY_DEREP_SUBS:
            return False
        if deferred_derep is not None:
            return cand_key in deferred_derep
        if keep_derep is not None:
            return cand_key not in keep_derep
        return False

    cb = _CohortBuilder(EXT2, work_dir, workers=workers)
    try:
        for m_rel, m_sz, m_sha, m_rsn in unrelayed_entries:
            sub_p, _, rest_p = m_rel.partition("/")
            cb.skipped_members.append((sub_p or EXT2, rest_p or m_rel, int(m_sz), m_sha, m_rsn))
        for lo_sub, lo_mem, lo_gen, lo_bp, lo_rsn in left_out_entries:
            cb.left_out.append((lo_sub, lo_mem, lo_gen, int(lo_bp), lo_rsn))

        # Two-phase ordering so ALL prokaryote contigs register in `cb.prok_uids` before mixed viral sub-files
        deferred_viral_items: list[tuple[str, str, str, str, list[tuple[str, bytes, int]]]] = []
        deferred_viral_files: list[tuple[str, str, Path]] = []
        deferred_unbinned_viral: list[tuple[str, str, str, Path]] = []

        ordered_subs = [s for s in EXT2_SUBCOHORTS if s in dir_map] + [
            s for s in sorted(dir_map) if s not in EXT2_SUBCOHORTS
        ]
        for sub in ordered_subs:
            files = _collect_files(dir_map[sub])
            cat = "restricted" if sub in EXT2_RESTRICTED_SUBS else "open"

            # First pass over metadata files in this subcohort
            mag_meta: dict[str, dict] = {}
            ncbi_meta: dict[str, dict] = {}
            data_files: list[Path] = []
            for fp in files:
                low = fp.name.lower()
                if low.startswith("manifest_") and low.endswith(".tsv"):
                    ncbi_meta.update(read_ncbi_manifest(fp))
                    cb.skipped_members.append((sub, fp.name, fp.stat().st_size, _sha256_file(fp), "ncbi_manifest_tsv"))
                elif low.endswith(".xlsx"):
                    _merge_meta(mag_meta, read_xlsx_mag_meta(fp))
                    cb.skipped_members.append((sub, fp.name, fp.stat().st_size, _sha256_file(fp), "metadata_xlsx_table"))
                elif low.endswith(".tsv"):
                    _merge_meta(mag_meta, read_delimited_mag_meta(fp, "\t"))
                    cb.skipped_members.append((sub, fp.name, fp.stat().st_size, _sha256_file(fp), "metadata_tsv_table"))
                elif low.endswith(".csv"):
                    _merge_meta(mag_meta, read_delimited_mag_meta(fp, ","))
                    cb.skipped_members.append((sub, fp.name, fp.stat().st_size, _sha256_file(fp), "metadata_csv_table"))
                elif any(low.endswith(x) for x in NON_SEQ_TABLE_EXTS):
                    cb.skipped_members.append((sub, fp.name, fp.stat().st_size, _sha256_file(fp), "non_sequence_document"))
                else:
                    data_files.append(fp)

            for fp in data_files:
                low = fp.name.lower()
                mg = magic_format(fp)

                # TSV1 UK peatland split (`genomes/MAGs/` -> EXT2 prokaryote; `genomes/vMAGs/` -> PHG2 virus)
                if sub == "TSV1_UK_PEATLAND" and _is_tar_container(fp, mg):
                    tmode = "r|*" if mg in ("gzip", "bzip2", "xz") else "r|"
                    n_vmags = bytes_vmags = n_mac = bytes_mac = 0
                    with tarfile.open(fp, tmode) as tf:
                        for m in tf:
                            if not m.isfile():
                                continue
                            if _is_macosx_meta(m.name):
                                n_mac += 1
                                bytes_mac += m.size
                                continue
                            if "/vMAGs/" in m.name:
                                n_vmags += 1
                                bytes_vmags += m.size
                                continue
                            if "/MAGs/" not in m.name:
                                cb.skipped_members.append((sub, f"{fp.name}:{m.name}", m.size, "", "non_dna_archive_member"))
                                continue
                            mlabel = f"{fp.name}:{m.name}"
                            if _is_derep_skipped(sub, f"{sub}::{mlabel}"):
                                continue
                            ef = tf.extractfile(m)
                            if ef is None:
                                continue
                            with ef, _open_member_magic(ef) as st:
                                mrecs = _read_stream_as_dna_or_skip(st, sub, mlabel, m.size, cb)
                            if mrecs:
                                stem = _stem_clean(m.name)
                                cb.ingest_prokaryote_genome(sub, cat, stem, mlabel, mrecs)
                    if n_mac > 0:
                        cb.skipped_members.append((sub, f"{fp.name}:macosx_meta({n_mac}_files)", bytes_mac, "", "macosx_metadata_fork"))
                    if n_vmags > 0:
                        cb.skipped_members.append((sub, f"{fp.name}:genomes/vMAGs/*({n_vmags}_files)", bytes_vmags, "", "viral_vmags_routed_to_phg2"))
                    continue

                # Concatenated HAGs + vHAGs in FLHC1 (`>contig|BIN1002` vs `>contig|VIRAL_HAG...`)
                if sub == "FLHC1" and mg in ("fasta", "gzip", "bzip2", "xz") and not _is_tar_container(fp, mg):
                    by_bin: dict[str, list[tuple[str, bytes, int]]] = {}
                    with _open_file_stream(fp, mg) as st:
                        recs = _read_stream_as_dna_or_skip(st, sub, fp.name, fp.stat().st_size, cb)
                    if recs:
                        for hdr, seq, width in recs:
                            tok = hdr.split(None, 1)[0]
                            bin_id = tok.rsplit("|", 1)[1] if "|" in tok else _stem_clean(fp.name)
                            by_bin.setdefault(bin_id, []).append((hdr, seq, width))
                        for bin_id, brecs in sorted(by_bin.items()):
                            mlabel_flhc = f"{fp.name}:{bin_id}"
                            if re.match(r"^(?:viral|vhag|vbin|virus|phage)", bin_id, re.IGNORECASE):
                                deferred_viral_items.append((sub, cat, bin_id, mlabel_flhc, brecs))
                            else:
                                if _is_derep_skipped(sub, f"{sub}::{mlabel_flhc}"):
                                    continue
                                cb.ingest_prokaryote_genome(sub, cat, bin_id, mlabel_flhc, brecs)
                    continue

                # Viral archives/FASTAs inside mixed EXT2 dirs (`2060vMAGs.zip`, `CCZV.fa`, `all_virus.zip`)
                is_mixed_viral_file = (
                    (sub == "DESERT_QAIDAM" and "vmag" in low)
                    or (sub == "CCZ1" and low == "cczv.fa")
                    or (sub == "KERM1" and "virus" in low)
                )
                if is_mixed_viral_file:
                    deferred_viral_files.append((sub, cat, fp))
                    continue

                # Archive containers (`.zip`, `.tar.gz`, misnamed `.tar.zst`, nested `.zip -> .tar.gz`, `.rar`)
                if mg in ("zip", "rar") or _is_tar_container(fp, mg):
                    qual_default = "mag_hq" if "hq" in low else "mag_mq"
                    for mlabel, mrecs in _iter_archive_dna_members(
                        fp,
                        sub,
                        cb,
                        extra_meta=mag_meta,
                        skip_member_fn=lambda lbl, s=sub: _is_derep_skipped(s, f"{s}::{lbl}"),
                    ):
                        if _is_derep_skipped(sub, f"{sub}::{mlabel}"):
                            continue
                        stem = _stem_clean(mlabel.rsplit(":", 1)[-1])
                        mrow = mag_meta.get(stem) or mag_meta.get(os.path.basename(mlabel)) or {}
                        row_cat = _acido_genome_cat(mrow) if sub == "ACIDO_SPG" else cat
                        q_hint = (mrow.get("quality_hint") or "").strip().lower()
                        row_default_qual = (
                            "mag_hq" if q_hint in ("hq", "high", "high-quality") else
                            ("mag_mq" if q_hint in ("mq", "medium", "medium-quality") else qual_default)
                        )
                        cb.ingest_prokaryote_genome(
                            sub, row_cat, stem, mlabel, mrecs,
                            tax=mrow.get("taxonomy", ""),
                            comp=mrow.get("completeness", ""),
                            cont=mrow.get("contamination", ""),
                            accession=mrow.get("accession", ""),
                            default_qual=row_default_qual,
                        )
                    continue

                # Standalone FASTA / `.fna.gz` assembly (NCBI `GFS1`, `CAVE_AERO1`, `NGOM1`, `SODA1`, `AMD_CPRV1`, `ATAC1`, `PALEO_CALC1`)
                if _is_derep_skipped(sub, f"{sub}::{fp.name}"):
                    continue
                with _open_file_stream(fp, mg) as st:
                    recs = _read_stream_as_dna_or_skip(st, sub, fp.name, fp.stat().st_size, cb)
                if not recs:
                    continue

                stem = _stem_clean(fp.name)
                m_gca = ACC_GCA_RE.search(fp.name)
                acc = m_gca.group(0) if m_gca else ""
                nrow = (ncbi_meta.get(acc) or ncbi_meta.get(r232_index.nover(acc)) or {}) if acc else {}
                org = nrow.get("organism_name", "")
                man_bp = int(nrow.get("base_count", 0))
                alevel = nrow.get("assembly_level", "")
                mrow = mag_meta.get(stem) or mag_meta.get(fp.name) or {}

                # Unbinned metagenome check (`AMD_CPRV1` GCA_016276955.3 `viral metagenome (metagenomes)`)
                if "metagenome" in org.lower() and not any(
                    w in org.lower() for w in ("bin", "isolate", "bacterium", "archaeon", "sp.")
                ):
                    is_viral_mg = "viral" in org.lower() or "virome" in org.lower()
                    if is_viral_mg:
                        del recs
                        deferred_unbinned_viral.append((sub, cat, acc or stem, fp))
                        continue
                    n_short = bp_short = 0
                    for hdr, seq, width in recs:
                        if len(seq) < UNBINNED_MIN_CONTIG_BP:
                            n_short += 1
                            bp_short += len(seq)
                            continue
                        cid = hdr.split(None, 1)[0]
                        cb.ingest_prokaryote_genome(
                            sub, cat, f"{acc or stem}__{cid}", fp.name, [(hdr, seq, width)],
                            tax=org, accession=acc, default_qual="contig",
                        )
                    if n_short > 0:
                        cb.left_out.append((
                            sub, fp.name, f"{acc or stem}_lt5kb_{n_short}_contigs",
                            bp_short, "unbinned_metagenome_contig_lt_5kb_dec60",
                        ))
                    continue

                cb.ingest_prokaryote_genome(
                    sub, cat, acc or stem, fp.name, recs,
                    tax=mrow.get("taxonomy", "") or org,
                    comp=mrow.get("completeness", ""),
                    cont=mrow.get("contamination", ""),
                    accession=acc or mrow.get("accession", ""),
                    assembly_level=alevel,
                    manifest_bp=man_bp,
                )

        # Now stream all deferred viral files/records so cross-realm `prok_uids` collisions skip cleanly in O(1) RAM
        for sub, cat, vid, mlabel, vrecs in deferred_viral_items:
            cb.ingest_viral_genome(sub, cat, vid, mlabel, vrecs, is_public_insdc=False)
        deferred_viral_items.clear()

        for sub, cat, vfp in deferred_viral_files:
            vmg = magic_format(vfp)
            if vmg in ("zip", "rar") or _is_tar_container(vfp, vmg):
                for mlabel, mrecs in _iter_archive_dna_members(vfp, sub, cb):
                    if len(mrecs) > VIRAL_CATALOG_MIN_RECORDS:
                        for hdr, seq, width in mrecs:
                            vid = hdr.split(None, 1)[0]
                            cb.ingest_viral_genome(sub, cat, vid, mlabel, [(hdr, seq, width)], is_public_insdc=False)
                    else:
                        cb.ingest_viral_genome(sub, cat, _stem_clean(mlabel), mlabel, mrecs, is_public_insdc=False)
            else:
                with _open_file_stream(vfp, vmg) as st:
                    for _, hdr, seq, width in iter_fasta_fast(st):
                        if not seq:
                            continue
                        vid = hdr.split(None, 1)[0]
                        cb.ingest_viral_genome(sub, cat, vid, vfp.name, [(hdr, seq, width)], is_public_insdc=False)

        for sub, cat, prefix_id, vfp in deferred_unbinned_viral:
            vmg = magic_format(vfp)
            n_short = bp_short = 0
            with _open_file_stream(vfp, vmg) as st:
                for _, hdr, seq, width in iter_fasta_fast(st):
                    if not seq:
                        continue
                    if len(seq) < UNBINNED_MIN_CONTIG_BP:
                        n_short += 1
                        bp_short += len(seq)
                        continue
                    cid = hdr.split(None, 1)[0]
                    cb.ingest_viral_genome(
                        sub, cat, f"{prefix_id}__{cid}", vfp.name, [(hdr, seq, width)], is_public_insdc=False
                    )
            if n_short > 0:
                cb.left_out.append((
                    sub, vfp.name, f"{prefix_id}_lt5kb_{n_short}_contigs",
                    bp_short, "unbinned_metagenome_contig_lt_5kb_dec60",
                ))

        return cb.finalize(
            index_dir=index_dir,
            meta_out=meta_out,
            fasta_out=fasta_out,
            fasta_names_fn=_ext2_fasta_names,
            source_meta_fn=lambda: _ext2_source_meta(retrieved_at),
            root=root,
            root_stages=root_stages,
            owner_inputs=owner_inputs,
            later_inputs=later_inputs,
            inputs_home=inputs_home,
            max_stage_new_bp=max_stage_new_bp,
            threads=threads,
            memory_limit=memory_limit,
            external_deferred_tsv_gz=derep_deferred_tsv_gz,
        )
    finally:
        cb.close()


def stage_phg2(
    dir_map: dict[str, list[Path]],
    index_dir: Path,
    meta_out: Path,
    fasta_out: Path,
    *,
    root: Path | None = None,
    root_stages: Iterable[str] = ROOT_STAGES,
    owner_inputs: dict[str, Path] | None = None,
    later_inputs: dict[str, Path] | None = None,
    unrelayed_entries: Sequence[tuple[str, int, str, str]] = (),
    deferred_out_tsv_gz: Path | None = None,
    inputs_home: Path = Path("/tmp/if2453/s2/inputs"),
    max_stage_new_bp: int = DEFAULT_MAX_STAGE_NEW_BP,
    retrieved_at: str = PHG2_RETRIEVED_AT,
    work: Path | None = None,
    threads: int = 2,
    memory_limit: str = "4GB",
    workers: int = 1,
) -> dict:
    """Stage `PHG2` (`PHG2` or `PHG2A` + `PHG2B`) across up to 15 DNA phage/virome directories."""
    owner_inputs = dict(owner_inputs or {})
    later_inputs = dict(later_inputs or {})
    work_dir = Path(work) if work is not None else (Path(meta_out) / "_work_phg2")

    cb = _CohortBuilder(PHG2, work_dir, workers=workers)
    phg2_def_path = (
        Path(deferred_out_tsv_gz)
        if deferred_out_tsv_gz is not None
        else (work_dir / "PHG2_left_for_later.tsv.gz")
    )
    phg2_def_path.parent.mkdir(parents=True, exist_ok=True)
    phg2_def_count = 0
    phg2_def_by_reason: Counter[str] = Counter()

    try:
        with gzip.open(phg2_def_path, "wt", encoding="utf-8", compresslevel=6, newline="") as def_gzf:
            def_w = csv.writer(def_gzf, delimiter="\t", lineterminator="\n")
            def_w.writerow(DEFERRED_HEAD)

            def _emit_phg2_deferred(row: tuple) -> None:
                nonlocal phg2_def_count
                def_w.writerow(row)
                phg2_def_count += 1
                phg2_def_by_reason[str(row[-1])] += 1

            for m_rel, m_sz, m_sha, m_rsn in unrelayed_entries:
                sub_p, _, rest_p = m_rel.partition("/")
                cb.skipped_members.append((sub_p or PHG2, rest_p or m_rel, int(m_sz), m_sha, m_rsn))

            ordered_subs = [s for s in PHG2_SUBCOHORTS if s in dir_map] + [
                s for s in sorted(dir_map) if s not in PHG2_SUBCOHORTS
            ]
            for sub in ordered_subs:
                files = _collect_files(dir_map[sub])
                cat = "restricted" if sub in PHG2_RESTRICTED_SUBS else "open"
                is_public_db = sub == "GPB_PHAGE"

                v_meta: dict[str, dict] = {}
                data_files: list[Path] = []
                for fp in files:
                    low = fp.name.lower()
                    if low.endswith(".xlsx"):
                        _merge_meta(v_meta, read_xlsx_mag_meta(fp))
                        cb.skipped_members.append((sub, fp.name, fp.stat().st_size, _sha256_file(fp), "metadata_xlsx_table"))
                    elif low.endswith(".tsv"):
                        _merge_meta(v_meta, read_delimited_mag_meta(fp, "\t"))
                        cb.skipped_members.append((sub, fp.name, fp.stat().st_size, _sha256_file(fp), "metadata_tsv_table"))
                    elif low.endswith(".csv"):
                        _merge_meta(v_meta, read_delimited_mag_meta(fp, ","))
                        cb.skipped_members.append((sub, fp.name, fp.stat().st_size, _sha256_file(fp), "metadata_csv_table"))
                    elif low.endswith(".txt") or low == "cgvd_info" or any(low.endswith(x) for x in NON_SEQ_TABLE_EXTS):
                        cb.skipped_members.append((sub, fp.name, fp.stat().st_size, _sha256_file(fp), "metadata_or_abundance_table"))
                    else:
                        data_files.append(fp)

                for fp in data_files:
                    mg = magic_format(fp)
                    low_fp = fp.name.lower()

                    # 1. TYMEFLIES_V: `Species_level_vOTUs_cluster.txt` species reps (DEC-59)
                    if sub == "TYMEFLIES_V" and _is_tar_container(fp, mg):
                        tmode = "r|*" if mg in ("gzip", "bzip2", "xz") else "r|"
                        tym_reps: set[str] = set()
                        tym_rep_of: dict[str, str] = {}
                        with tarfile.open(fp, tmode) as tf_pass1:
                            for m in tf_pass1:
                                if m.isfile() and m.name.endswith("Species_level_vOTUs_cluster.txt"):
                                    ef = tf_pass1.extractfile(m)
                                    if ef is not None:
                                        with ef:
                                            for ln in ef.read().decode("utf-8", errors="replace").splitlines():
                                                if not ln.strip():
                                                    continue
                                                cols = ln.rstrip("\r\n").split("\t")
                                                rep_s = cols[0].strip()
                                                if rep_s:
                                                    tym_reps.add(rep_s)
                                                    if len(cols) >= 2 and cols[1].strip():
                                                        for mem_tok in cols[1].split(","):
                                                            ms = mem_tok.strip()
                                                            if ms and ms != rep_s:
                                                                tym_rep_of[ms] = rep_s
                                    break

                        n_ffn = bytes_ffn = n_faa = bytes_faa = n_mac = bytes_mac = 0
                        tab_entries: list[tuple[str, int]] = []
                        with tarfile.open(fp, tmode) as tf_pass2:
                            for m in tf_pass2:
                                if not m.isfile():
                                    continue
                                if _is_macosx_meta(m.name):
                                    n_mac += 1
                                    bytes_mac += m.size
                                    continue
                                mlow = m.name.lower()
                                mlabel = f"{fp.name}:{m.name}"
                                if mlow.endswith((".ffn", ".ffn.gz")):
                                    n_ffn += 1
                                    bytes_ffn += m.size
                                    continue
                                if mlow.endswith((".faa", ".faa.gz")):
                                    n_faa += 1
                                    bytes_faa += m.size
                                    continue
                                if any(mlow.endswith(x) for x in NON_SEQ_TABLE_EXTS):
                                    tab_entries.append((mlabel, m.size))
                                    continue
                                ef = tf_pass2.extractfile(m)
                                if ef is None:
                                    continue
                                with ef, _open_member_magic(ef) as st:
                                    mrecs = _read_stream_as_dna_or_skip(st, sub, mlabel, m.size, cb)
                                if not mrecs:
                                    continue
                                stem = _stem_clean(m.name)
                                if tym_reps and stem not in tym_reps:
                                    bad_seq = next(
                                        (s for _, s, _ in mrecs if GAP_RE.search(s) or s.translate(None, IUPAC_BYTES)),
                                        None,
                                    )
                                    if bad_seq is not None:
                                        cb.left_out.append((sub, mlabel, stem, len(bad_seq), "non_iupac_or_alignment_record"))
                                        continue
                                    lens = [len(s) for _, s, _ in mrecs]
                                    _emit_phg2_deferred((
                                        sub, stem, mlabel, tym_rep_of.get(stem, ""), "", "",
                                        sum(lens), len(lens), _calc_n50(lens), "",
                                        "tymeflies_species_level_votu_non_rep",
                                    ))
                                else:
                                    cb.ingest_viral_genome(sub, cat, stem, mlabel, mrecs, is_public_insdc=False)

                        if n_mac > 0:
                            cb.skipped_members.append((sub, f"{fp.name}:macosx_meta({n_mac}_files)", bytes_mac, "", "macosx_metadata_fork"))
                        if n_ffn > 0:
                            cb.skipped_members.append((sub, f"{fp.name}:prodigal_ffn({n_ffn}_files)", bytes_ffn, "", "prodigal_ffn_gene_sequences_not_genomes"))
                        if n_faa > 0:
                            cb.skipped_members.append((sub, f"{fp.name}:protein_faa({n_faa}_files)", bytes_faa, "", "protein_fasta_member"))
                        if len(tab_entries) <= 25:
                            for t_lbl, t_sz in tab_entries:
                                cb.skipped_members.append((sub, t_lbl, t_sz, "", "non_dna_archive_member"))
                        else:
                            cb.skipped_members.append((
                                sub,
                                f"{fp.name}:metadata_and_vibrant_tables({len(tab_entries)}_files)",
                                sum(x[1] for x in tab_entries),
                                "",
                                "non_dna_archive_member",
                            ))
                        continue

                    # 2. GSV1: `GSVA_soil_viruses_genome_metadata_2.tsv.gz` 49,649 QA/QC-verified viral contigs
                    if sub == "GSV1" and _is_tar_container(fp, mg):
                        tmode = "r|*" if mg in ("gzip", "bzip2", "xz") else "r|"
                        gsv_qc_ids: set[str] = set()
                        with tarfile.open(fp, tmode) as tf_pass1:
                            for m in tf_pass1:
                                if m.isfile() and "genome_metadata_2" in m.name.lower():
                                    ef = tf_pass1.extractfile(m)
                                    if ef is not None:
                                        with ef, _open_member_magic(ef) as st:
                                            lines = st.read().decode("utf-8", errors="replace").splitlines()
                                        _merge_meta(v_meta, parse_delimited_mag_meta_lines(lines, "\t"))
                                        for ln in lines[1:]:
                                            if ln.strip():
                                                cid = ln.split("\t", 1)[0].strip()
                                                if cid:
                                                    gsv_qc_ids.add(cid)
                                    break

                        with tarfile.open(fp, tmode) as tf_pass2:
                            for m in tf_pass2:
                                if not m.isfile():
                                    continue
                                mlabel = f"{fp.name}:{m.name}"
                                if _is_macosx_meta(m.name):
                                    cb.skipped_members.append((sub, mlabel, m.size, "", "macosx_metadata_fork"))
                                    continue
                                mlow = m.name.lower()
                                if any(mlow.endswith(x) for x in NON_SEQ_TABLE_EXTS) or mlow.endswith((".faa", ".faa.gz", ".ffn", ".ffn.gz")):
                                    cb.skipped_members.append((sub, mlabel, m.size, "", "non_dna_archive_member"))
                                    continue
                                ef = tf_pass2.extractfile(m)
                                if ef is None:
                                    continue
                                with ef, _open_member_magic(ef) as st:
                                    for acc, hdr, seq, width in iter_fasta_fast(st):
                                        if not seq:
                                            continue
                                        if GAP_RE.search(seq) or seq.translate(None, IUPAC_BYTES):
                                            cb.left_out.append((sub, mlabel, acc, len(seq), "non_iupac_or_alignment_record"))
                                            continue
                                        if gsv_qc_ids and acc not in gsv_qc_ids:
                                            _emit_phg2_deferred((
                                                sub, acc, mlabel, "", "", "",
                                                len(seq), 1, len(seq), "",
                                                "gsv1_unverified_not_in_qa_qc_49649",
                                            ))
                                            continue
                                        mrow = v_meta.get(acc) or {}
                                        cb.ingest_viral_genome(
                                            sub, cat, acc, mlabel, [(hdr, seq, width)],
                                            is_public_insdc=False, tax=mrow.get("taxonomy", ""),
                                        )
                        continue

                    # 3. TSV1 `uk_peatland_genomes.tar.gz`: route `genomes/vMAGs/` to PHG2 and skip `genomes/MAGs/` (routed to EXT2)
                    if sub == "TSV1" and "uk_peatland" in low_fp and _is_tar_container(fp, mg):
                        tmode = "r|*" if mg in ("gzip", "bzip2", "xz") else "r|"
                        n_mags = bytes_mags = n_mac = bytes_mac = 0
                        with tarfile.open(fp, tmode) as tf_uk:
                            for m in tf_uk:
                                if not m.isfile():
                                    continue
                                if _is_macosx_meta(m.name):
                                    n_mac += 1
                                    bytes_mac += m.size
                                    continue
                                if "/MAGs/" in m.name:
                                    n_mags += 1
                                    bytes_mags += m.size
                                    continue
                                mlabel = f"{fp.name}:{m.name}"
                                if "/vMAGs/" not in m.name:
                                    cb.skipped_members.append((sub, mlabel, m.size, "", "non_dna_archive_member"))
                                    continue
                                ef = tf_uk.extractfile(m)
                                if ef is None:
                                    continue
                                with ef, _open_member_magic(ef) as st:
                                    mrecs = _read_stream_as_dna_or_skip(st, sub, mlabel, m.size, cb)
                                if mrecs:
                                    stem = _stem_clean(m.name)
                                    cb.ingest_viral_genome(sub, cat, stem, mlabel, mrecs, is_public_insdc=False)
                        if n_mac > 0:
                            cb.skipped_members.append((sub, f"{fp.name}:macosx_meta({n_mac}_files)", bytes_mac, "", "macosx_metadata_fork"))
                        if n_mags > 0:
                            cb.skipped_members.append((sub, f"{fp.name}:genomes/MAGs/*({n_mags}_files)", bytes_mags, "", "prokaryote_mags_routed_to_ext2"))
                        continue

                    if mg in ("zip", "rar") or _is_tar_container(fp, mg):
                        for mlabel, mrecs in _iter_archive_dna_members(fp, sub, cb, extra_meta=v_meta):
                            mbase = os.path.basename(mlabel.rsplit(":", 1)[-1]).lower()
                            is_multi_votu_catalog = (
                                len(mrecs) > VIRAL_CATALOG_MIN_RECORDS
                                or any(k in mbase for k in ("votu", "contig10k", "all_virus", "prophage", "viral_genomes"))
                            )
                            if is_multi_votu_catalog:
                                for hdr, seq, width in mrecs:
                                    vid = hdr.split(None, 1)[0]
                                    mrow = v_meta.get(vid) or {}
                                    cb.ingest_viral_genome(
                                        sub, cat, vid, mlabel, [(hdr, seq, width)],
                                        is_public_insdc=False, tax=mrow.get("taxonomy", ""),
                                    )
                            else:
                                stem = _stem_clean(mlabel.rsplit(":", 1)[-1])
                                mrow = v_meta.get(stem) or {}
                                cb.ingest_viral_genome(
                                    sub, cat, stem, mlabel, mrecs,
                                    is_public_insdc=is_public_db, tax=mrow.get("taxonomy", ""),
                                )
                        continue

                    with _open_file_stream(fp, mg) as st:
                        recs = _read_stream_as_dna_or_skip(st, sub, fp.name, fp.stat().st_size, cb)
                    if not recs:
                        continue

                    if is_public_db:
                        # GPB_PHAGE: 1 `.fa.gz` file per phage assembly
                        stem = _stem_clean(fp.name)
                        mrow = v_meta.get(stem) or {}
                        cb.ingest_viral_genome(
                            sub, cat, stem, fp.name, recs,
                            is_public_insdc=True, tax=mrow.get("taxonomy", ""), accession=stem,
                        )
                    else:
                        # Standalone environmental virome FASTA (`RVD.fa`, `CGVD.gz`, `GHV.fasta`, `HOVD`, `MOPUP_MICRO`, etc.): 1 record = 1 viral genome
                        for hdr, seq, width in recs:
                            vid = hdr.split(None, 1)[0]
                            mrow = v_meta.get(vid) or v_meta.get(_stem_clean(vid)) or {}
                            cb.ingest_viral_genome(
                                sub, cat, vid, fp.name, [(hdr, seq, width)],
                                is_public_insdc=False, tax=mrow.get("taxonomy", ""),
                            )

        rep = cb.finalize(
            index_dir=index_dir,
            meta_out=meta_out,
            fasta_out=fasta_out,
            fasta_names_fn=_phg2_fasta_names,
            source_meta_fn=lambda: _phg2_source_meta(retrieved_at),
            root=root,
            root_stages=root_stages,
            owner_inputs=owner_inputs,
            later_inputs=later_inputs,
            inputs_home=inputs_home,
            max_stage_new_bp=max_stage_new_bp,
            threads=threads,
            memory_limit=memory_limit,
            external_deferred_tsv_gz=(phg2_def_path if phg2_def_count > 0 else None),
        )
        rep["deferred_count"] = phg2_def_count
        rep["deferred_by_reason"] = dict(sorted(phg2_def_by_reason.items()))
        return rep
    finally:
        cb.close()


# ==================================================================================================================
# 7. `skani` >= 95% species-rep helper, `stage-ani` >= 96% overlap recorder, and `.conf` renderer
# ==================================================================================================================


def _calc_n50(lengths: list[int]) -> int:
    if not lengths:
        return 0
    tot = sum(lengths)
    half = (tot + 1) // 2
    acc = 0
    for ln in sorted(lengths, reverse=True):
        acc += ln
        if acc >= half:
            return ln
    return lengths[-1]


def select_species_reps_from_ani_pairs(
    candidates: dict[str, dict],
    pairs: Iterable[tuple[str, str, float, float]],
    *,
    ani_min: float = 95.0,
    af_min: float = 50.0,
) -> tuple[set[str], list[tuple]]:
    adj: dict[str, list[tuple[str, float, float]]] = {g: [] for g in candidates}
    for u, v, ani, max_af in pairs:
        if u == v or u not in candidates or v not in candidates:
            continue
        if ani >= ani_min and max_af >= af_min:
            adj[u].append((v, ani, max_af))
            adj[v].append((u, ani, max_af))

    def _rank_key(gid: str) -> tuple:
        c = candidates[gid]
        return (
            -int(c.get("protected_dec84", 0)),
            -int(c.get("is_hq", 0)),
            -round(float(c.get("qual_score", 50.0)), 4),
            -int(c.get("n50", 0)),
            int(c.get("contigs", 0)),
            -int(c.get("bp", 0)),
            gid,
        )

    ranked = sorted(candidates, key=_rank_key)
    rank_pos = {g: i for i, g in enumerate(ranked)}
    chosen: set[str] = set()
    deferred: list[tuple] = []

    for g in ranked:
        c = candidates[g]
        if c.get("protected_dec84"):
            chosen.add(g)
            continue
        rep_hits = [(nbr, ani, af) for nbr, ani, af in adj[g] if nbr in chosen]
        if not rep_hits:
            chosen.add(g)
            continue
        best_rep, best_ani, best_af = max(rep_hits, key=lambda x: (x[1], x[2], -rank_pos[x[0]]))
        deferred.append((
            c["subcohort"],
            g,
            c["member"],
            best_rep,
            f"{best_ani:.2f}",
            f"{best_af:.2f}",
            int(c["bp"]),
            int(c["contigs"]),
            int(c["n50"]),
            c.get("taxonomy", ""),
            f"{c['subcohort'].lower()}_conspecific_strain_skani95",
        ))
    return chosen, deferred


def _run_skani_derep_on_candidates(
    work: Path,
    candidates: dict[str, dict],
    key_by_sketch: dict[str, str],
    batch_idx: int,
    out_json: Path,
    out_deferred_tsv_gz: Path,
    *,
    ani_min: float = 95.0,
    af_min: float = 50.0,
    threads: int = 4,
) -> dict:
    sk_list = work / "all_sketches.txt"
    all_sk: list[str] = []
    for b_i in range(batch_idx):
        b_dir = work / f"sketches_{b_i:04d}"
        if b_dir.is_dir():
            all_sk.extend(sorted(map(str, b_dir.glob("*.sketch"))))
    sk_list.write_text("".join(f"{p}\n" for p in all_sk))

    max_bp = max((int(c["bp"]) for c in candidates.values()), default=0)
    pairs: list[tuple[str, str, float, float]] = []
    skani_cpu_s = 0.0
    if len(all_sk) >= 2:
        edge_tsv = work / "edges.tsv"
        cmd = [
            "skani", "triangle", "-E", "-t", str(threads),
            "--min-af", str(af_min),
        ]
        if max_bp < 100_000:
            cmd.append("--small-genomes")
        cmd.extend(["-l", str(sk_list), "-o", str(edge_tsv)])
        t0 = c39_ani.child_cpu()
        subprocess.run(cmd, check=True)
        skani_cpu_s = round(c39_ani.child_cpu() - t0, 1)
        with open(edge_tsv, encoding="utf-8") as efh:
            efh.readline()
            for ln in efh:
                cols = ln.rstrip("\r\n").split("\t")
                if len(cols) < 5:
                    continue
                ka = key_by_sketch.get(os.path.basename(cols[0]))
                kb = key_by_sketch.get(os.path.basename(cols[1]))
                if ka and kb:
                    ani = float(cols[2])
                    max_af = max(float(cols[3]), float(cols[4]))
                    if ani >= ani_min and max_af >= af_min:
                        pairs.append((ka, kb, ani, max_af))

    chosen_keys, deferred_rows = select_species_reps_from_ani_pairs(
        candidates, pairs, ani_min=ani_min, af_min=af_min
    )
    deferred_keys = sorted(r[1] for r in deferred_rows)
    remapped_deferred = [
        (r[0], candidates[r[1]]["genome"], r[2], candidates[r[3]]["genome"], *r[4:])
        for r in deferred_rows
    ]
    by_sub: dict[str, dict[str, int]] = {}
    for k, c in candidates.items():
        sb = by_sub.setdefault(c["subcohort"], {"candidates": 0, "kept": 0, "deferred": 0, "protected_dec84": 0})
        sb["candidates"] += 1
        sb["protected_dec84"] += int(c.get("protected_dec84", 0))
        if k in chosen_keys:
            sb["kept"] += 1
        else:
            sb["deferred"] += 1

    out_json = Path(out_json)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    rep = {
        "ani_min": ani_min,
        "af_min": af_min,
        "total_candidates": len(candidates),
        "protected_dec84_count": sum(int(c.get("protected_dec84", 0)) for c in candidates.values()),
        "species_reps_kept": len(chosen_keys),
        "conspecific_deferred": len(remapped_deferred),
        "triangle_cpu_s": skani_cpu_s,
        "by_subcohort": dict(sorted(by_sub.items())),
        "keep_keys": sorted(chosen_keys),
        "deferred_keys": deferred_keys,
    }
    out_json.write_text(json.dumps(rep, indent=1, sort_keys=True) + "\n", encoding="utf-8")

    out_deferred_tsv_gz = Path(out_deferred_tsv_gz)
    out_deferred_tsv_gz.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(out_deferred_tsv_gz, "wt", encoding="utf-8", compresslevel=6, newline="") as gzf:
        w = csv.writer(gzf, delimiter="\t", lineterminator="\n")
        w.writerow(DEFERRED_HEAD)
        for row in remapped_deferred:
            w.writerow(row)
    return {k: v for k, v in rep.items() if k not in ("keep_keys", "deferred_keys")}


def dereplicate_mag_archives(
    archive_specs: Sequence[tuple[str, Path]],
    work_dir: Path,
    out_json: Path,
    out_deferred_tsv_gz: Path,
    *,
    meta_by_subcohort: dict[str, dict[str, dict]] | None = None,
    ani_min: float = 95.0,
    af_min: float = 50.0,
    threads: int = 4,
    batch_size: int = 2500,
) -> dict:
    meta_by_subcohort = meta_by_subcohort or {}
    work = Path(work_dir)
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True, exist_ok=True)

    candidates: dict[str, dict] = {}
    key_by_sketch: dict[str, str] = {}
    batch_dir = work / "batch"
    batch_files: list[Path] = []
    batch_idx = 0
    max_seen_bp = 0

    def _flush_sketch_batch() -> None:
        nonlocal batch_idx
        if not batch_files:
            return
        blist = work / "batch_list.txt"
        blist.write_text("".join(f"{p}\n" for p in batch_files))
        cur_sk_dir = work / f"sketches_{batch_idx:04d}"
        shutil.rmtree(cur_sk_dir, ignore_errors=True)
        cmd = ["skani", "sketch", "--separate-sketches", "-t", str(threads)]
        if max_seen_bp < 100_000:
            cmd.extend(["-c", "30", "-m", "200"])
        cmd.extend(["-l", str(blist), "-o", str(cur_sk_dir)])
        subprocess.run(cmd, check=True)
        batch_idx += 1
        shutil.rmtree(batch_dir, ignore_errors=True)
        batch_files.clear()

    try:
        dummy_cb = _CohortBuilder("DEREP", work / "cb_tmp", workers=1)
        try:
            for sub, arc_path in archive_specs:
                sub_meta = dict(meta_by_subcohort.get(sub, {}))
                for mlabel, mrecs in _iter_archive_dna_members(Path(arc_path), sub, dummy_cb, extra_meta=sub_meta):
                    stem = _stem_clean(mlabel.rsplit(":", 1)[-1])
                    mrow = sub_meta.get(stem) or {}
                    tax = mrow.get("taxonomy", "")
                    tot_bp = sum(len(s) for _, s, _ in mrecs)
                    if classify_eukaryote_exclusion(stem, tax, tot_bp, member_path=mlabel) is not None:
                        continue
                    max_seen_bp = max(max_seen_bp, tot_bp)
                    batch_dir.mkdir(parents=True, exist_ok=True)
                    key = f"{sub}::{mlabel}"
                    safe = f"m_{len(candidates):06d}_{re.sub(r'[^A-Za-z0-9_.-]', '_', f'{sub}__{stem}')[:80]}"
                    fa_path = batch_dir / f"{safe}.fna"
                    lens: list[int] = []
                    with open(fa_path, "wb", buffering=1 << 18) as out_fa:
                        for idx_r, (_, seq, _) in enumerate(mrecs):
                            lens.append(len(seq))
                            out_fa.write(f">r{idx_r}\n".encode() + seq + b"\n")
                    comp_s = mrow.get("completeness", "")
                    cont_s = mrow.get("contamination", "")
                    try:
                        comp_v = float(comp_s)
                        cont_v = float(cont_s)
                        is_hq = int(comp_v >= 90.0 and cont_v <= 5.0)
                        qscore = comp_v - 5.0 * cont_v
                    except (ValueError, TypeError):
                        is_hq = 0
                        qscore = 50.0
                    candidates[key] = {
                        "subcohort": sub,
                        "genome": stem,
                        "member": mlabel,
                        "bp": tot_bp,
                        "contigs": len(lens),
                        "n50": _calc_n50(lens),
                        "is_hq": is_hq,
                        "qual_score": qscore,
                        "taxonomy": tax,
                        "protected_dec84": int(
                            _is_protected_isolate_or_closed(mrecs, is_isolate_flag=mrow.get("is_isolate", ""))
                        ),
                    }
                    key_by_sketch[fa_path.name] = key
                    key_by_sketch[f"{fa_path.name}.sketch"] = key
                    batch_files.append(fa_path)
                    if len(batch_files) >= batch_size:
                        _flush_sketch_batch()
            _flush_sketch_batch()
        finally:
            dummy_cb.close()

        return _run_skani_derep_on_candidates(
            work, candidates, key_by_sketch, batch_idx, out_json, out_deferred_tsv_gz,
            ani_min=ani_min, af_min=af_min, threads=threads,
        )
    finally:
        shutil.rmtree(work, ignore_errors=True)


def dereplicate_ext2_mags(
    dir_map: dict[str, list[Path]],
    work_dir: Path,
    out_json: Path,
    out_deferred_tsv_gz: Path,
    *,
    ani_min: float = 95.0,
    af_min: float = 50.0,
    threads: int = 4,
    batch_size: int = 2500,
) -> dict:
    """Dereplicate prokaryotic MAGs across all non-ACIDO_SPG EXT2 subcohorts at `skani >= 95%` ANI / `>= 50%` AF."""
    work = Path(work_dir)
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True, exist_ok=True)

    candidates: dict[str, dict] = {}
    key_by_sketch: dict[str, str] = {}
    batch_dir = work / "batch"
    batch_files: list[Path] = []
    batch_idx = 0
    all_raw_fas: list[tuple[str, str, str, list[tuple[str, bytes, int]], dict]] = []
    max_seen_bp = 0

    try:
        dummy_cb = _CohortBuilder("DEREP_EXT2", work / "cb_tmp", workers=1)
        try:
            ordered_subs = [s for s in EXT2_SUBCOHORTS if s in dir_map] + [
                s for s in sorted(dir_map) if s not in EXT2_SUBCOHORTS
            ]
            # First pass: collect candidate genome metadata & stream temporary batch `.fna` files
            # Measure max_seen_bp incrementally; on real MAGs (> 100 kb) default skani sketching runs directly.
            def _register_cand(
                sub: str,
                key: str,
                stem: str,
                mlabel: str,
                mrecs: list[tuple[str, bytes, int]],
                *,
                tax: str = "",
                comp_s: str = "",
                cont_s: str = "",
                qual_hint: str = "",
                assembly_level: str = "",
                organism_name: str = "",
                is_isolate_flag: str = "",
                manifest_bp: int = 0,
            ) -> None:
                nonlocal max_seen_bp
                clean_r = [(h, s, w) for h, s, w in mrecs if s]
                if not clean_r:
                    return
                if any(GAP_RE.search(s) or s.translate(None, IUPAC_BYTES) for _, s, _ in clean_r):
                    return
                tot_bp = sum(len(s) for _, s, _ in clean_r)
                probe_tax = f"{tax} {clean_r[0][0]}".strip()
                if classify_eukaryote_exclusion(stem, probe_tax, tot_bp, manifest_bp=manifest_bp, member_path=mlabel) is not None:
                    return
                max_seen_bp = max(max_seen_bp, tot_bp)
                batch_dir.mkdir(parents=True, exist_ok=True)
                safe = f"m_{len(candidates):06d}_{re.sub(r'[^A-Za-z0-9_.-]', '_', f'{sub}__{stem}')[:80]}"
                fa_path = batch_dir / f"{safe}.fna"
                lens: list[int] = []
                with open(fa_path, "wb", buffering=1 << 18) as out_fa:
                    for idx_r, (_, seq, _) in enumerate(clean_r):
                        lens.append(len(seq))
                        out_fa.write(f">r{idx_r}\n".encode() + seq + b"\n")
                try:
                    comp_v = float(comp_s)
                    cont_v = float(cont_s)
                    is_hq = int(comp_v >= 90.0 and cont_v <= 5.0)
                    qscore = comp_v - 5.0 * cont_v
                except (ValueError, TypeError):
                    qh = (qual_hint or "").strip().lower()
                    is_hq = int(qh in ("hq", "high", "high-quality"))
                    qscore = 80.0 if is_hq else 50.0
                prot = _is_protected_isolate_or_closed(
                    clean_r,
                    assembly_level=assembly_level,
                    organism_name=organism_name,
                    is_isolate_flag=is_isolate_flag,
                )
                candidates[key] = {
                    "subcohort": sub,
                    "genome": stem,
                    "member": mlabel,
                    "bp": tot_bp,
                    "contigs": len(lens),
                    "n50": _calc_n50(lens),
                    "is_hq": is_hq,
                    "qual_score": qscore,
                    "taxonomy": tax or organism_name,
                    "protected_dec84": int(prot),
                }
                key_by_sketch[fa_path.name] = key
                key_by_sketch[f"{fa_path.name}.sketch"] = key
                batch_files.append(fa_path)
                if len(batch_files) >= batch_size:
                    _flush_batch()

            def _flush_batch() -> None:
                nonlocal batch_idx
                if not batch_files:
                    return
                blist = work / "batch_list.txt"
                blist.write_text("".join(f"{p}\n" for p in batch_files))
                cur_sk_dir = work / f"sketches_{batch_idx:04d}"
                shutil.rmtree(cur_sk_dir, ignore_errors=True)
                cmd = ["skani", "sketch", "--separate-sketches", "-t", str(threads)]
                if max_seen_bp < 100_000:
                    cmd.extend(["-c", "30", "-m", "200"])
                cmd.extend(["-l", str(blist), "-o", str(cur_sk_dir)])
                subprocess.run(cmd, check=True)
                batch_idx += 1
                shutil.rmtree(batch_dir, ignore_errors=True)
                batch_files.clear()

            for sub in ordered_subs:
                if sub in EXT2_ALREADY_DEREP_SUBS:
                    continue
                files = _collect_files(dir_map[sub])
                mag_meta: dict[str, dict] = {}
                ncbi_meta: dict[str, dict] = {}
                data_files: list[Path] = []
                for fp in files:
                    low = fp.name.lower()
                    if low.startswith("manifest_") and low.endswith(".tsv"):
                        ncbi_meta.update(read_ncbi_manifest(fp))
                    elif low.endswith(".xlsx"):
                        _merge_meta(mag_meta, read_xlsx_mag_meta(fp))
                    elif low.endswith(".tsv"):
                        _merge_meta(mag_meta, read_delimited_mag_meta(fp, "\t"))
                    elif low.endswith(".csv"):
                        _merge_meta(mag_meta, read_delimited_mag_meta(fp, ","))
                    elif not any(low.endswith(x) for x in NON_SEQ_TABLE_EXTS):
                        data_files.append(fp)

                for fp in data_files:
                    low = fp.name.lower()
                    mg = magic_format(fp)

                    if sub == "TSV1_UK_PEATLAND" and _is_tar_container(fp, mg):
                        tmode = "r|*" if mg in ("gzip", "bzip2", "xz") else "r|"
                        with tarfile.open(fp, tmode) as tf:
                            for m in tf:
                                if not m.isfile() or _is_macosx_meta(m.name) or "/MAGs/" not in m.name:
                                    continue
                                mlabel = f"{fp.name}:{m.name}"
                                ef = tf.extractfile(m)
                                if ef is None:
                                    continue
                                with ef, _open_member_magic(ef) as st:
                                    mrecs = _read_stream_as_dna_or_skip(st, sub, mlabel, m.size, dummy_cb)
                                if mrecs:
                                    _register_cand(sub, f"{sub}::{mlabel}", _stem_clean(m.name), mlabel, mrecs)
                        continue

                    if sub == "FLHC1" and mg in ("fasta", "gzip", "bzip2", "xz") and not _is_tar_container(fp, mg):
                        by_bin: dict[str, list[tuple[str, bytes, int]]] = {}
                        with _open_file_stream(fp, mg) as st:
                            recs = _read_stream_as_dna_or_skip(st, sub, fp.name, fp.stat().st_size, dummy_cb)
                        if recs:
                            for hdr, seq, width in recs:
                                tok = hdr.split(None, 1)[0]
                                bin_id = tok.rsplit("|", 1)[1] if "|" in tok else _stem_clean(fp.name)
                                by_bin.setdefault(bin_id, []).append((hdr, seq, width))
                            for bin_id, brecs in sorted(by_bin.items()):
                                if re.match(r"^(?:viral|vhag|vbin|virus|phage)", bin_id, re.IGNORECASE):
                                    continue
                                mlabel_f = f"{fp.name}:{bin_id}"
                                _register_cand(sub, f"{sub}::{mlabel_f}", bin_id, mlabel_f, brecs)
                        continue

                    is_mixed_viral_file = (
                        (sub == "DESERT_QAIDAM" and "vmag" in low)
                        or (sub == "CCZ1" and low == "cczv.fa")
                        or (sub == "KERM1" and "virus" in low)
                    )
                    if is_mixed_viral_file:
                        continue

                    if mg in ("zip", "rar") or _is_tar_container(fp, mg):
                        default_qh = "hq" if "hq" in low else "mq"
                        for mlabel, mrecs in _iter_archive_dna_members(fp, sub, dummy_cb, extra_meta=mag_meta):
                            stem = _stem_clean(mlabel.rsplit(":", 1)[-1])
                            mrow = mag_meta.get(stem) or mag_meta.get(os.path.basename(mlabel)) or {}
                            _register_cand(
                                sub, f"{sub}::{mlabel}", stem, mlabel, mrecs,
                                tax=mrow.get("taxonomy", ""),
                                comp_s=mrow.get("completeness", ""),
                                cont_s=mrow.get("contamination", ""),
                                qual_hint=mrow.get("quality_hint", "") or default_qh,
                                is_isolate_flag=mrow.get("is_isolate", ""),
                            )
                        continue

                    with _open_file_stream(fp, mg) as st:
                        recs = _read_stream_as_dna_or_skip(st, sub, fp.name, fp.stat().st_size, dummy_cb)
                    if not recs:
                        continue
                    stem = _stem_clean(fp.name)
                    m_gca = ACC_GCA_RE.search(fp.name)
                    acc = m_gca.group(0) if m_gca else ""
                    nrow = (ncbi_meta.get(acc) or ncbi_meta.get(r232_index.nover(acc)) or {}) if acc else {}
                    org = nrow.get("organism_name", "")
                    man_bp = int(nrow.get("base_count", 0))
                    alevel = nrow.get("assembly_level", "")
                    if "metagenome" in org.lower() and not any(
                        w in org.lower() for w in ("bin", "isolate", "bacterium", "archaeon", "sp.")
                    ):
                        continue
                    mrow = mag_meta.get(stem) or mag_meta.get(fp.name) or {}
                    _register_cand(
                        sub, f"{sub}::{fp.name}", acc or stem, fp.name, recs,
                        tax=mrow.get("taxonomy", ""),
                        comp_s=mrow.get("completeness", ""),
                        cont_s=mrow.get("contamination", ""),
                        qual_hint=mrow.get("quality_hint", ""),
                        assembly_level=alevel,
                        organism_name=org,
                        is_isolate_flag=mrow.get("is_isolate", ""),
                        manifest_bp=man_bp,
                    )
            _flush_batch()
            del all_raw_fas
        finally:
            dummy_cb.close()

        return _run_skani_derep_on_candidates(
            work, candidates, key_by_sketch, batch_idx, out_json, out_deferred_tsv_gz,
            ani_min=ani_min, af_min=af_min, threads=threads,
        )
    finally:
        shutil.rmtree(work, ignore_errors=True)


def _first_genome_by_uid(
    meta: Path,
    fasta_paths: Sequence[Path],
    keep: set[str] | None = None,
) -> dict[bytes, str]:
    meta = Path(meta)
    cand_tsvs = [meta / "records.tsv", meta / "records.tsv.gz"]
    if fasta_paths:
        p0 = Path(fasta_paths[0]).parent
        cand_tsvs.extend([p0 / "records.tsv", p0 / "records.tsv.gz"])
    rec_tsv = next((p for p in cand_tsvs if p.is_file()), None)
    first: dict[bytes, str] = {}
    if rec_tsv is not None:
        with _open_file_stream(rec_tsv) as rraw, io.TextIOWrapper(rraw, encoding="utf-8", errors="replace") as fh:
            hdr_cols = fh.readline().rstrip("\r\n").split("\t")
            g_idx = hdr_cols.index("genome") if "genome" in hdr_cols else hdr_cols.index("genome_id")
            cu_idx = hdr_cols.index("contig_uid")
            for ln in fh:
                cols = ln.rstrip("\r\n").split("\t")
                if len(cols) <= max(g_idx, cu_idx):
                    continue
                g_name = cols[g_idx]
                if keep is not None and g_name not in keep:
                    continue
                cu_b = bytes.fromhex(cols[cu_idx])
                first.setdefault(cu_b, sys.intern(g_name))
        return first

    gj = meta / "genomes.json"
    if not gj.is_file():
        raise Refused(f"{meta}: neither records.tsv nor genomes.json found")
    prefix = meta.name
    for idx, g in enumerate(json.loads(gj.read_text(encoding="utf-8"))):
        g_name = f"{prefix}_{idx:06d}"
        if keep is not None and g_name not in keep:
            continue
        for u_hex in g["contig_uids"]:
            first.setdefault(bytes.fromhex(u_hex), sys.intern(g_name))
    return first


def _split_genomes_fast(
    meta: Path,
    fasta_paths: list[Path] | Path,
    out_dir: Path,
    *,
    keep: set[str] | None = None,
    unlisted: list[str] | None = None,
) -> dict[str, Path]:
    paths = [Path(fasta_paths)] if isinstance(fasta_paths, (str, Path)) else [Path(p) for p in fasta_paths]
    first = _first_genome_by_uid(Path(meta), paths, keep)
    out_dir.mkdir(parents=True, exist_ok=True)
    files: dict[str, Path] = {}
    used: set[str] = set()
    handles: dict[str, io.BufferedWriter] = {}
    try:
        for p in paths:
            with _open_file_stream(p) as fstream:
                for acc, _, seq, _ in iter_fasta_fast(fstream):
                    g = first.get(ids.contig_uid(seq))
                    if g is None:
                        if unlisted is None and keep is None:
                            raise Refused(f"{p}: record {acc} is in no genome of {meta}")
                        if unlisted is not None and keep is None:
                            unlisted.append(acc)
                        continue
                    if g not in files:
                        stem_safe = re.sub(r"[^A-Za-z0-9_.-]", "_", g)
                        fname = stem_safe + ".fna"
                        dup_k = 2
                        while fname in used:
                            fname = f"{stem_safe}__{dup_k}.fna"
                            dup_k += 1
                        used.add(fname)
                        files[g] = out_dir / fname
                    fh = handles.get(g)
                    if fh is None:
                        fh = handles[g] = open(files[g], "ab", buffering=1 << 18)
                        if len(handles) > 64:
                            k0 = next(iter(handles))
                            old = handles.pop(k0)
                            old.flush()
                            _drop_cache(old.fileno())
                            old.close()
                    fh.write(b">" + acc.encode("utf-8") + b"\n" + seq + b"\n")
    finally:
        for fh in handles.values():
            fh.flush()
            _drop_cache(fh.fileno())
            fh.close()
    return files


def run_stage_ani(
    meta: Path,
    fasta_paths: list[Path],
    out: Path,
    *,
    refs: dict[str, tuple[Path, list[Path], set[str] | None]],
    threads: int = 4,
    work_dir: Path | None = None,
    ref_cache_dir: Path | None = None,
    query_keep: set[str] | None = None,
) -> dict:
    """Record `skani` >= 96% ANI / >= 50% larger AF matches against reference stages without cutting (`DEC-84 (2)`)."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    work = Path(work_dir) if work_dir is not None else (out / "work")
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True, exist_ok=True)

    try:
        q_files = _split_genomes_fast(
            Path(meta), [Path(x) for x in fasta_paths], work / "Q", keep=query_keep, unlisted=[]
        )
        q_raw_txt = work / "q_raw.txt"
        q_raw_txt.write_text("".join(f"{p}\n" for p in sorted(map(str, q_files.values()))))
        query_of = {str(p): g for g, p in q_files.items()}

        q_sketch_dir = work / "Q_sketch"
        t_sk0 = c39_ani.child_cpu()
        if q_files:
            subprocess.run(
                [
                    "skani", "sketch", "--separate-sketches", "-t", str(threads),
                    "-l", str(q_raw_txt), "-o", str(q_sketch_dir),
                ],
                check=True,
            )
        sketch_cpu_s = round(c39_ani.child_cpu() - t_sk0, 1)
        shutil.rmtree(work / "Q", ignore_errors=True)
        q_sketches = sorted(map(str, q_sketch_dir.glob("*.sketch"))) if q_sketch_dir.is_dir() else []
        for g, fp in q_files.items():
            query_of[str(q_sketch_dir / f"{fp.name}.sketch")] = g
        (work / "q.txt").write_text("".join(f"{p}\n" for p in q_sketches))

        res: dict = {
            "queries": len(q_files),
            "queries_sketched": len(q_sketches),
            "query_sketch_cpu_s": sketch_cpu_s,
            "threads": threads,
            "threshold": {"ani_min": c81.ANI_SAG, "af_min_larger_of_two": c81.AF_SAG},
            "groups": {},
        }
        hits_all: list[dict[str, dict]] = []
        for name, (ref_meta, ref_fas, keep_set) in refs.items():
            d = work / f"ref_{name}"
            cache_sub = (Path(ref_cache_dir) / name) if ref_cache_dir is not None else None
            if cache_sub is not None and (cache_sub / "meta.json").is_file() and (cache_sub / "r.txt").is_file():
                cm = json.loads((cache_sub / "meta.json").read_text(encoding="utf-8"))
                ref_of = {k: (v[0], v[1]) for k, v in cm["ref_of"].items()}
                entry: dict = {
                    "references": int(cm["references"]),
                    "records_in_no_genome": int(cm["records_in_no_genome"]),
                    "cached_sketches": True,
                }
                rlist = cache_sub / "r.txt"
                has_refs = bool(rlist.read_text(encoding="utf-8").strip())
            else:
                unlisted: list[str] = []
                files = _split_genomes_fast(ref_meta, ref_fas, d, keep=keep_set, unlisted=unlisted)
                ref_of = {str(p): (name, g) for g, p in files.items()}
                entry = {
                    "references": len(files),
                    "records_in_no_genome": len(unlisted),
                }
                if cache_sub is not None:
                    shutil.rmtree(cache_sub, ignore_errors=True)
                    cache_sub.mkdir(parents=True, exist_ok=True)
                    raw_r = work / f"r_raw_{name}.txt"
                    raw_r.write_text("".join(f"{p}\n" for p in sorted(ref_of)))
                    sk_out = cache_sub / "sketches"
                    if files:
                        subprocess.run(
                            [
                                "skani", "sketch", "--separate-sketches", "-t", str(threads),
                                "-l", str(raw_r), "-o", str(sk_out),
                            ],
                            check=True,
                        )
                    sk_files = sorted(map(str, sk_out.glob("*.sketch"))) if sk_out.is_dir() else []
                    for g, fp in files.items():
                        ref_of[str(sk_out / f"{fp.name}.sketch")] = (name, g)
                    rlist = cache_sub / "r.txt"
                    rlist.write_text("".join(f"{p}\n" for p in sk_files))
                    (cache_sub / "meta.json").write_text(
                        json.dumps({
                            "references": len(files),
                            "records_in_no_genome": len(unlisted),
                            "ref_of": {k: [v[0], v[1]] for k, v in ref_of.items()},
                        })
                    )
                    shutil.rmtree(d, ignore_errors=True)
                    has_refs = bool(sk_files)
                else:
                    rlist = work / f"r_{name}.txt"
                    rlist.write_text("".join(f"{p}\n" for p in sorted(ref_of)))
                    has_refs = bool(files)

            if has_refs and q_sketches:
                table = work / f"vs_{name}.tsv"
                t0 = c39_ani.child_cpu()
                subprocess.run(
                    [
                        "skani", "dist", "-t", str(threads), "--min-af", str(c81.AF_SAG),
                        "--ql", str(work / "q.txt"), "--rl", str(rlist), "-o", str(table),
                    ],
                    check=True,
                )
                entry["cpu_s"] = round(c39_ani.child_cpu() - t0, 1)
                h = c81.best_hits(table, query_of, ref_of)
                entry["meet"] = len(h)
                hits_all.append(h)
            else:
                entry["meet"] = 0
            shutil.rmtree(d, ignore_errors=True)
            res["groups"][name] = entry

        best = c81.merge_best(hits_all)
        make_inputs._write_tsv(
            out / "ani_hits.tsv",
            ["genome", "stage", "ref_genome", "ani", "af"],
            [(g, h["stage"], h["genome"], h["ani"], h["af"]) for g, h in sorted(best.items())],
        )
        res["meet"] = len(best)
        res["meet_by_stage"] = dict(sorted(Counter(h["stage"] for h in best.values()).items()))
        (out / "ani_summary.json").write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
        return res
    finally:
        shutil.rmtree(work, ignore_errors=True)


def render_conf_template(
    *,
    stage: str,
    header_lines: Sequence[str],
    note: str,
    sums: Sequence[tuple[str, str]],
    new_bases: int,
    after: str | Sequence[str],
    held_by: dict[str, int],
    genecall_mode: str | None = None,
    inputs_home: Path = Path("/tmp/if2453/s2/inputs"),
) -> str:
    """Render a `stages/templates/<STAGE>.conf` file conforming to `stage_est.read_conf`."""
    lines: list[str] = [f"# {ln}" for ln in header_lines]
    lines.append("# PRE-BUILD TEMPLATE (promoted to stages/ by the r26.12.2 chain card, with staged files copied into INPUTS).")
    lines.append("# Read by stage_driver.sh through `stage_est.py conf`; every value is from the note below unless said.")
    lines.append(f"STAGE={stage}")
    lines.append(f"NOTE={note}")
    lines.append(f"INPUTS={Path(inputs_home) / stage}")
    for sha, fname in sums:
        lines.append(f"SUM={sha} {fname}")
    if new_bases <= ANNOTATED_MAX_NEW_BP:
        lines.append("DEPTH=annotated")
        lines.append("LIBRARY=pfam 38.2 gathering")
    else:
        lines.append("DEPTH=called")
    if genecall_mode:
        lines.append(f"GENECALL_MODE={genecall_mode}")
    lines.append("CRISPR=yes")
    after_str = after if isinstance(after, str) else ",".join(after)
    if after_str:
        lines.append(f"AFTER={after_str}")
    for h_st, cnt in sorted(held_by.items()):
        if cnt > 0:
            lines.append(f"EXPECT=held_by {h_st} {cnt} {note}")
    lines.append("# Whole contigs (DEC-60 (1): MAGs, isolates, and vOTUs stay whole; unbinned metagenome contigs >= 5,000 bp pre-filtered).")
    return "\n".join(lines) + "\n"


# ==================================================================================================================
# 8. CLI
# ==================================================================================================================


def _add_common_stage_args(p: argparse.ArgumentParser) -> None:
    p.add_argument("--root", type=Path, default=None)
    p.add_argument("--root-stages", default=",".join(ROOT_STAGES))
    p.add_argument("--chain-home", type=Path, default=None, help="r26.11.4 stage inputs home (/tmp/if2453/s2/inputs)")
    p.add_argument("--with-r26-12-1-defaults", action="store_true",
                   help="include all 24 r26.12.1 stages (GRARE1..GBRMGD) in owner_inputs")
    p.add_argument("--with-prior-r26-12-2-defaults", action="store_true",
                   help="include all 19 merged r26.12.2 stages (O4..SYMPLNT1B) in owner_inputs")
    p.add_argument("--owner", action="append", default=[], metavar="NAME=DIR")
    p.add_argument("--later", action="append", default=[], metavar="NAME=DIR")
    p.add_argument("--inputs-home", type=Path, default=Path("/tmp/if2453/s2/inputs"))
    p.add_argument("--max-stage-new-bp", type=int, default=DEFAULT_MAX_STAGE_NEW_BP)
    p.add_argument("--work", type=Path, default=None)
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--memory-limit", default="4GB")
    p.add_argument("--report-out", type=Path, default=None)


def _resolve_owners_and_later(a) -> tuple[list[str], dict[str, Path], dict[str, Path]]:
    root_stages = [s for s in a.root_stages.split(",") if s]
    owners: dict[str, Path] = {}
    if a.chain_home is not None:
        for s in R26_11_4_STAGES:
            owners[s] = Path(a.chain_home) / s
    if a.with_r26_12_1_defaults:
        for s in R26_12_1_STAGES:
            owners[s] = Path(DEFAULT_R26_12_1_DIRS[s])
    if a.with_prior_r26_12_2_defaults:
        for s in PRIOR_R26_12_2_STAGES:
            owners[s] = Path(DEFAULT_PRIOR_R26_12_2_DIRS[s])
    for k, v in c81._pairs(a.owner, "--owner").items():
        owners[k] = Path(v)
    later = {k: Path(v) for k, v in c81._pairs(a.later, "--later").items()}
    return root_stages, owners, later


def _parse_dir_map(items: list[str]) -> dict[str, list[Path]]:
    out: dict[str, list[Path]] = {}
    for item in items:
        k, sep, v = item.partition("=")
        if not sep or not k or not v:
            raise Refused(f"--dir {item!r}: expected SUB=DIR")
        out.setdefault(k, []).append(Path(v))
    return out


def _parse_unrelayed(items: list[str]) -> list[tuple[str, int, str, str]]:
    out: list[tuple[str, int, str, str]] = []
    for item in items:
        parts = item.split(":", 3)
        if len(parts) != 4:
            raise Refused(f"--unrelayed {item!r}: expected MEMBER:BYTES:SHA256:REASON")
        out.append((parts[0], int(parts[1]), parts[2], parts[3]))
    return out


def _parse_left_out(items: list[str]) -> list[tuple[str, str, str, int, str]]:
    out: list[tuple[str, str, str, int, str]] = []
    for item in items:
        parts = item.split(":", 4)
        if len(parts) != 5:
            raise Refused(f"--left-out {item!r}: expected SUB:MEMBER:GENOME:BASES:REASON")
        out.append((parts[0], parts[1], parts[2], int(parts[3]), parts[4]))
    return out


def _parse_refs(items: list[str]) -> dict[str, tuple[Path, list[Path], set[str] | None]]:
    out: dict[str, tuple[Path, list[Path], set[str] | None]] = {}
    for k, v in c81._pairs(items, "--ref").items():
        m, sep, fas = v.partition(":")
        if not sep or not m or not fas:
            raise Refused(f"--ref {k}={v}: expected NAME=META_DIR:FASTA[,FASTA]")
        out[k] = (Path(m), [Path(x) for x in fas.split(",") if x], None)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Card C-92: stage EXT2 and PHG2 cohorts for r26.12.2")
    sub = ap.add_subparsers(dest="cmd", required=True)

    pc = sub.add_parser("census")
    pc.add_argument("paths", nargs="+", type=Path)
    pc.add_argument("--out", type=Path, default=None)

    pd = sub.add_parser("derep-mags")
    pd.add_argument("--arc", action="append", required=True, metavar="SUB=ARCHIVE_PATH")
    pd.add_argument("--work", type=Path, required=True)
    pd.add_argument("--out-json", type=Path, required=True)
    pd.add_argument("--out-deferred", type=Path, required=True)
    pd.add_argument("--ani-min", type=float, default=95.0)
    pd.add_argument("--af-min", type=float, default=50.0)
    pd.add_argument("--threads", type=int, default=4)
    pd.add_argument("--batch-size", type=int, default=2500)

    pde = sub.add_parser("derep-ext2")
    pde.add_argument("--dir", action="append", required=True, metavar="SUB=DIR")
    pde.add_argument("--work", type=Path, required=True)
    pde.add_argument("--out-json", type=Path, required=True)
    pde.add_argument("--out-deferred", type=Path, required=True)
    pde.add_argument("--ani-min", type=float, default=95.0)
    pde.add_argument("--af-min", type=float, default=50.0)
    pde.add_argument("--threads", type=int, default=4)
    pde.add_argument("--batch-size", type=int, default=2500)
    pde.add_argument("--report-out", type=Path, default=None)

    pe = sub.add_parser("ext2-stage")
    pe.add_argument("--dir", action="append", default=[], metavar="SUB=DIR")
    pe.add_argument("--index-dir", type=Path, required=True)
    pe.add_argument("--meta-out", type=Path, required=True)
    pe.add_argument("--fasta-out", type=Path, required=True)
    pe.add_argument("--unrelayed", action="append", default=[], metavar="MEMBER:BYTES:SHA256:REASON")
    pe.add_argument("--left-out", action="append", default=[], metavar="SUB:MEMBER:GENOME:BASES:REASON")
    pe.add_argument("--derep-json", type=Path, default=None)
    pe.add_argument("--derep-deferred-tsv-gz", type=Path, default=None)
    pe.add_argument("--retrieved-at", default=EXT2_RETRIEVED_AT)
    _add_common_stage_args(pe)

    pp = sub.add_parser("phg2-stage")
    pp.add_argument("--dir", action="append", default=[], metavar="SUB=DIR")
    pp.add_argument("--index-dir", type=Path, required=True)
    pp.add_argument("--meta-out", type=Path, required=True)
    pp.add_argument("--fasta-out", type=Path, required=True)
    pp.add_argument("--unrelayed", action="append", default=[], metavar="MEMBER:BYTES:SHA256:REASON")
    pp.add_argument("--deferred-out", type=Path, default=None)
    pp.add_argument("--retrieved-at", default=PHG2_RETRIEVED_AT)
    _add_common_stage_args(pp)

    pa = sub.add_parser("stage-ani")
    pa.add_argument("meta", type=Path)
    pa.add_argument("out", type=Path)
    pa.add_argument("--fasta", action="append", required=True, type=Path)
    pa.add_argument("--ref", action="append", required=True, metavar="NAME=META_DIR:FASTA[,FASTA]")
    pa.add_argument("--threads", type=int, default=4)
    pa.add_argument("--work", type=Path, default=None)
    pa.add_argument("--ref-cache-dir", type=Path, default=None)
    pa.add_argument("--report-out", type=Path, default=None)

    a = ap.parse_args(argv)
    try:
        if a.cmd == "census":
            rep = census(a.paths)
            txt = json.dumps(rep, indent=1, sort_keys=True)
            if a.out is not None:
                a.out.parent.mkdir(parents=True, exist_ok=True)
                a.out.write_text(txt + "\n", encoding="utf-8")
                compact = {
                    k: {ck: cv for ck, cv in v.items() if ck != "members"}
                    for k, v in rep.items()
                }
                print(json.dumps(compact, indent=1, sort_keys=True))
            else:
                print(txt)
            return 0

        if a.cmd == "derep-mags":
            arc_specs: list[tuple[str, Path]] = []
            for item in a.arc:
                k, sep, v = item.partition("=")
                if not sep or not k or not v:
                    raise Refused(f"--arc {item!r}: expected SUB=ARCHIVE_PATH")
                arc_specs.append((k, Path(v)))
            rep = dereplicate_mag_archives(
                arc_specs, a.work, a.out_json, a.out_deferred,
                ani_min=a.ani_min, af_min=a.af_min,
                threads=a.threads, batch_size=a.batch_size,
            )
            print(json.dumps(rep, indent=1, sort_keys=True))
            return 0

        if a.cmd == "derep-ext2":
            rep = dereplicate_ext2_mags(
                _parse_dir_map(a.dir), a.work, a.out_json, a.out_deferred,
                ani_min=a.ani_min, af_min=a.af_min,
                threads=a.threads, batch_size=a.batch_size,
            )
            txt = json.dumps(rep, indent=1, sort_keys=True)
            if a.report_out is not None:
                a.report_out.parent.mkdir(parents=True, exist_ok=True)
                a.report_out.write_text(txt + "\n", encoding="utf-8")
            print(txt)
            return 0

        if a.cmd == "stage-ani":
            rep = run_stage_ani(
                a.meta, a.fasta, a.out,
                refs=_parse_refs(a.ref),
                threads=a.threads,
                work_dir=a.work,
                ref_cache_dir=a.ref_cache_dir,
            )
            txt = json.dumps(rep, indent=1, sort_keys=True)
            if a.report_out is not None:
                a.report_out.parent.mkdir(parents=True, exist_ok=True)
                a.report_out.write_text(txt + "\n", encoding="utf-8")
            print(txt)
            return 0

        root_stages, owners, later = _resolve_owners_and_later(a)
        dir_map = _parse_dir_map(a.dir)
        unrelayed = _parse_unrelayed(a.unrelayed)

        if a.cmd == "ext2-stage":
            rep = stage_ext2(
                dir_map, a.index_dir, a.meta_out, a.fasta_out,
                root=a.root, root_stages=root_stages, owner_inputs=owners, later_inputs=later,
                unrelayed_entries=unrelayed,
                left_out_entries=_parse_left_out(a.left_out),
                derep_json=a.derep_json,
                derep_deferred_tsv_gz=a.derep_deferred_tsv_gz,
                inputs_home=a.inputs_home,
                max_stage_new_bp=a.max_stage_new_bp,
                retrieved_at=a.retrieved_at,
                work=a.work, threads=a.threads, memory_limit=a.memory_limit, workers=a.workers,
            )
        else:
            rep = stage_phg2(
                dir_map, a.index_dir, a.meta_out, a.fasta_out,
                root=a.root, root_stages=root_stages, owner_inputs=owners, later_inputs=later,
                unrelayed_entries=unrelayed,
                deferred_out_tsv_gz=a.deferred_out,
                inputs_home=a.inputs_home,
                max_stage_new_bp=a.max_stage_new_bp,
                retrieved_at=a.retrieved_at,
                work=a.work, threads=a.threads, memory_limit=a.memory_limit, workers=a.workers,
            )

        rep["owner_stages"] = [*(root_stages if a.root else []), *owners]
        rep["later_stages"] = [*later]
        ok = True
        for st_name in rep["stages_written"]:
            chk = c81._check(st_name, a.meta_out / st_name)
            rep["stages"][st_name]["s2_check"] = chk
            if chk["exit"] != 0 or chk["problems"] != []:
                ok = False

        txt = json.dumps(rep, indent=1, sort_keys=True)
        if a.report_out is not None:
            a.report_out.parent.mkdir(parents=True, exist_ok=True)
            a.report_out.write_text(txt + "\n", encoding="utf-8")
        print(txt)
        return 0 if ok else 1
    except Refused as exc:
        print(f"refused: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
