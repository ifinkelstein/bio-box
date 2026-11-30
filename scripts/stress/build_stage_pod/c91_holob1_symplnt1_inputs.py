#!/usr/bin/env python3
"""Card C-91 (DEC-60, DEC-65, DEC-69, DEC-80, DEC-84 (2), DEC-88, DEC-95): stage tower-landed non-human
holobiont (`HOLOB1`, or `HOLOB1A` + `HOLOB1B` if net-new bases exceed 40 Gbp) and plant/invertebrate
symbiont (`SYMPLNT1`, or `SYMPLNT1A` + `SYMPLNT1B` if net-new bases exceed 40 Gbp) cohorts on
`wilkcomp02` for `r26.12.2`.

Subcommands:
    python c91_holob1_symplnt1_inputs.py census PATH [PATH ...] [--out JSON]
    python c91_holob1_symplnt1_inputs.py holob1-stage --dir SUB=DIR ... --index-dir DIR
        --meta-out DIR --fasta-out DIR [common options]
    python c91_holob1_symplnt1_inputs.py symplnt1-stage --dir SUB=DIR ... --index-dir DIR
        --meta-out DIR --fasta-out DIR [--unrelayed SUB/FILE:BYTES:SHA256:REASON ...] [common options]
    python c91_holob1_symplnt1_inputs.py stage-ani META_DIR OUT_DIR --fasta FASTA ...
        --ref STAGE=META_DIR:FASTA[,FASTA] [--threads 4] [--work DIR] [--report-out JSON]
"""

from __future__ import annotations

import argparse
import array
import bz2
import contextlib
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
import warnings
import zipfile
import zlib
from collections import Counter
from collections.abc import Iterable, Iterator, Sequence
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import a26_r26_11_4_chain as a26  # noqa: E402
import c39_ani  # noqa: E402
import c58_sags_symbionts_niche as c58  # noqa: E402
import c62_metavr_inputs as c62  # noqa: E402
import c78_compact_tower_sets as c78  # noqa: E402
import c81_gwv1_sag3_wet1 as c81  # noqa: E402
import make_inputs  # noqa: E402
import r232_index  # noqa: E402
from biobox import fasta, ids  # noqa: E402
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
    "O4", "GV2", "HROM1", "JGIUG1", "PROMGE1", "BBSAG1", "ARC2", "GHM1", "SEGC1A", "SEGC1B",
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
}

STOR_MIN_BYTES = 64 * 1024 * 1024  # AGENTS.md §7.3: >= 67,108,864 B on /stor
DEFAULT_MAX_STAGE_NEW_BP = 40_000_000_000  # 40 Gbp net-new cap per stage
ANNOTATED_MAX_NEW_BP = 1_500_000_000  # <= 1.5 Gbp -> DEPTH=annotated
MAX_PROKARYOTE_GENOME_BP = 20_000_000  # > 20 Mbp unannotated scaffold -> eukaryote nuclear guard
TASKS_PER_CHILD = 400  # recycle worker processes well below 280 CPU-min guard
PARQUET_FLUSH = 250_000
BLOCK_BYTES = 4 << 20

IUPAC_BYTES = b"ACGTURYKMSWBDHVNacgturykmswbdhvn"
GAP_RE = re.compile(rb"[-.]")
PROTEIN_ONLY = set(b"EFILPQZJO*efilpqzjo")
CIRCULAR_RE = re.compile(r"circular", re.IGNORECASE)
PRODIGAL_FFN_HDR_RE = re.compile(r"^[^\s#]+\s+#\s+\d+\s+#\s+\d+\s+#\s+-?1\s+#\s+ID=")
ACC_GCA_RE = re.compile(r"GC[AF]_\d{9}(?:\.\d+)?")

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

_CODE25_TAX_RE = re.compile(
    r"(patescibacter|saccharibacter|saccharimonad|gracilibacter|absconditabacter|"
    r"bd1-5|sr1|jaedam01|gn02|tm7|nanosynbacter)",
    re.IGNORECASE,
)
_CODE4_TAX_RE = re.compile(
    r"(hodgkinia|nasuia|zinderia|stammera|mycoplasma|ureaplasma|spiroplasma|mesoplasma|"
    r"entomoplasma|acholeplasma|phytoplasma|equivita|tapirivita|gorillivita|altericodex)",
    re.IGNORECASE,
)

# Explicit eukaryotic markers (never match `Candidatus` due to non-alphanumeric boundaries)
_EUK_EXPLICIT_RE = re.compile(
    r"(?:^|[^a-z0-9])("
    r"d__eukaryota|k__fungi|k__metazoa|k__viridiplantae|eukaryot(?:a|e|ic)|"
    r"ascomycota|basidiomycota|saccharomycet(?:es|ales|aceae)|"
    r"saccharomyces|kluyveromyces|zygosaccharomyces|torulaspora|pichia|komagataella|"
    r"debaryomyces|yarrowia|kazachstania|naumovozyma|lachancea|hanseniaspora|"
    r"brettanomyces|dekkera|starmerella|metschnikowia|meyerozyma|wickerhamomyces|"
    r"cyberlindnera|schizosaccharomyces|candida|nakaseomyces|cryptococcus|rhodotorula|"
    r"malassezia|trichosporon|aspergillus|penicillium|fusarium|neurospora|"
    r"lichtheimia|monascus|botrytis|alternaria|cladosporium|aureobasidium|"
    r"geotrichum|galactomyces|dipodascus"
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
    r"mycetohabitans|amoebophil\w*|pseudomonadota|proteobacteria|bacillota|firmicutes|"
    r"actinomycetota|actinobacteria|bacteroidota|cyanobacteri\w*|spirochaet\w*|"
    r"chlamydi\w*|verrucomicrobi\w*|planctomycet\w*|campylobacter\w*|fusobacteri\w*|"
    r"phage|votu|virus|viral|plasmid"
    r")(?:$|[^a-z0-9])",
    re.IGNORECASE,
)

HOLOB1 = "HOLOB1"
HOLOB1_SUBCOHORTS: tuple[str, ...] = (
    "EHI1", "WRGM1", "MARSUPIAL1", "TERMITE1", "MACA1",
    "WILDBOAR1", "AWIGEN2_AFR", "RPGUTDB", "FELMGDB_CULT", "HIBC", "MBGG_TIT",
)
HOLOB1_RETRIEVED_AT = "2026-11-27T04:27:11Z"

SYMPLNT1 = "SYMPLNT1"
SYMPLNT1_SUBCOHORTS: tuple[str, ...] = (
    "CRBC_ISO", "DTOL1", "SYM3", "CFMD1", "PLNT1", "PROT_FUNG_SYM1", "AZOAMIC_SYM",
)
SYMPLNT1_RETRIEVED_CRBC = "2026-11-27T07:13:35Z"
SYMPLNT1_RETRIEVED_SYM3 = "2026-11-27T00:22:17Z"
SYMPLNT1_RETRIEVED_OPEN = "2026-11-27T01:09:04Z"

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


# ==================================================================================================================
# 1. Magic-byte detection, block-streaming FASTA reader, and archive census
# ==================================================================================================================


def _magic_of_bytes(buf: bytes) -> str:
    if buf.startswith(b"\x1f\x8b"):
        return "gzip"
    if buf.startswith(b"BZh"):
        return "bzip2"
    if buf.startswith(b"\xfd7zXZ\x00"):
        return "xz"
    if buf[:4] in (b"PK\x03\x04", b"PK\x05\x06", b"PK\x07\x08"):
        return "zip"
    if len(buf) >= 262 and buf[257:262] == b"ustar":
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
    """Detect POSIX tar container directly or inside gzip/bzip2/xz stream regardless of file suffix."""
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
    if len(peek) >= 262 and peek[257:262] == b"ustar":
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
def _open_file_stream(path: Path):
    """Open standalone file stream by magic bytes (`pigz`/`gzip` fast path for >= 8 MiB files when on PATH)."""
    mg = magic_format(path)
    if mg == "gzip":
        gz_bin = (shutil.which("pigz") or shutil.which("gzip")) if path.stat().st_size >= (8 << 20) else None
        if gz_bin is None:
            with gzip.open(path, "rb") as gfh:
                yield gfh
            return
        cmd = [gz_bin, "-dc", "-p", "2", str(path)] if os.path.basename(gz_bin) == "pigz" else [gz_bin, "-dc", str(path)]
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        normal_exit = False
        try:
            assert proc.stdout is not None
            yield proc.stdout
            normal_exit = True
        finally:
            if not normal_exit:
                proc.terminate()
                proc.wait()
            else:
                _, err = proc.communicate()
                if proc.returncode != 0:
                    raise Refused(
                        f"{path}: gzip decompression failed (exit {proc.returncode}): {err.decode('utf-8', 'replace')[:200]}"
                    )
    elif mg == "bzip2":
        with bz2.open(path, "rb") as bfh:
            yield bfh
    elif mg == "xz":
        with lzma.open(path, "rb") as xfh:
            yield xfh
    else:
        with open(path, "rb") as fh:
            yield fh


def _is_macosx_meta(name: str) -> bool:
    norm = name.replace("\\", "/")
    base = os.path.basename(norm.rstrip("/"))
    return norm.startswith("__MACOSX/") or "/__MACOSX/" in norm or base == ".DS_Store" or base.startswith("._")


def _looks_fasta(name: str) -> bool:
    base = os.path.basename(name.lower())
    return not _is_macosx_meta(name) and not base.startswith(".") and base.endswith(FASTA_EXTS)


def _looks_dna_fasta(name: str) -> bool:
    low = name.lower()
    base = os.path.basename(low)
    if _is_macosx_meta(name) or base.startswith("."):
        return False
    if base.endswith((
        ".proteins.fa", ".proteins.fasta", ".faa", ".faa.gz", ".ffn", ".ffn.gz", ".prt", ".prt.gz",
    )):
        return False
    return base.endswith(DNA_FASTA_EXTS)


def iter_fasta_fast(fobj) -> Iterator[tuple[str, str, bytes, int]]:
    """Fast block-streaming FASTA reader yielding `(accession, header, seq_bytes, first_line_width)`."""
    carry = b""
    hdr: str | None = None
    acc: str = ""
    seq_parts: list[bytes] = []
    width: int = 0

    def _emit():
        nonlocal hdr, acc, seq_parts, width
        if hdr is not None:
            seq = b"".join(seq_parts)
            res = (acc, hdr, seq, width or 70)
            hdr = None
            acc = ""
            seq_parts = []
            width = 0
            return res
        return None

    while True:
        chunk = fobj.read(BLOCK_BYTES)
        if not chunk:
            break
        buf = carry + chunk if carry else chunk
        cut = buf.rfind(b"\n") + 1
        if cut == 0:
            carry = buf
            continue
        carry = buf[cut:]
        block = buf[:cut]
        i = 0
        n = len(block)
        while i < n:
            if block[i] == 0x3E:  # '>'
                prev = _emit()
                if prev is not None:
                    yield prev
                nl = block.find(b"\n", i)
                raw_h = block[i + 1 : nl].rstrip(b"\r")
                hdr = raw_h.decode("utf-8")
                acc = hdr.split(None, 1)[0] if hdr.strip() else ""
                i = nl + 1
            else:
                if hdr is None:
                    nl = block.find(b"\n", i)
                    if block[i:nl].strip():
                        raise ValueError("sequence bytes before first FASTA header")
                    i = nl + 1
                    continue
                if width == 0:
                    nl = block.find(b"\n", i)
                    ln = block[i:nl].rstrip(b"\r")
                    if ln:
                        width = len(ln)
                        seq_parts.append(ln)
                    i = nl + 1
                    continue
                nxt = block.find(b"\n>", i)
                if nxt == -1:
                    seq_parts.append(block[i:].translate(None, b"\r\n"))
                    break
                seq_parts.append(block[i : nxt + 1].translate(None, b"\r\n"))
                i = nxt + 1

    if carry:
        for raw_ln in carry.splitlines():
            ln = raw_ln.rstrip(b"\r")
            if not ln:
                continue
            if ln.startswith(b">"):
                prev = _emit()
                if prev is not None:
                    yield prev
                hdr = ln[1:].decode("utf-8")
                acc = hdr.split(None, 1)[0] if hdr.strip() else ""
            else:
                if hdr is None:
                    raise ValueError("sequence bytes before first FASTA header")
                if width == 0:
                    width = len(ln)
                seq_parts.append(ln)
    last = _emit()
    if last is not None:
        yield last


def _seq_alphabet(seq: bytes) -> str:
    if not seq:
        return "empty"
    if not seq.translate(None, IUPAC_BYTES):
        return "dna"
    if GAP_RE.search(seq):
        return "alignment"
    if PROTEIN_ONLY & set(seq):
        return "protein"
    return "non_iupac"


def _fasta_member_stats(fobj, name: str, size: int, max_headers: int = 3) -> dict:
    n = bp = circ = non_iupac_recs = ffn_headers = 0
    mn, mx = None, 0
    heads: list[str] = []
    kinds: set[str] = set()
    try:
        for _, hdr, seq, _ in iter_fasta_fast(fobj):
            n += 1
            bp += len(seq)
            mn = len(seq) if mn is None else min(mn, len(seq))
            mx = max(mx, len(seq))
            circ += bool(CIRCULAR_RE.search(hdr))
            if PRODIGAL_FFN_HDR_RE.match(hdr):
                ffn_headers += 1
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
    if kinds == {"dna"}:
        alpha = "prodigal_cds_ffn" if ffn_headers == n else "dna"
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
        "prodigal_ffn_headers": ffn_headers,
        "non_dna_records": non_iupac_recs,
        "first_headers": heads,
    }


def census(paths: Iterable[Path | str]) -> dict:
    """Stream-census archives (`.tar.*`, `.tar`, `.gz`-wrapped tar, `.zip`) and standalone files."""
    out: dict[str, dict] = {}
    for p in map(Path, paths):
        mg = magic_format(p)
        members: list[dict] = []
        if mg == "zip":
            with zipfile.ZipFile(p) as zf:
                for info in zf.infolist():
                    if info.is_dir():
                        members.append({"name": info.filename, "bytes": 0, "alphabet": "directory"})
                    elif _is_macosx_meta(info.filename):
                        members.append({"name": info.filename, "bytes": info.file_size, "alphabet": "macosx"})
                    elif _looks_fasta(info.filename):
                        with zf.open(info) as raw, _open_member_magic(raw) as stream:
                            members.append(_fasta_member_stats(stream, info.filename, info.file_size))
                    else:
                        members.append({"name": info.filename, "bytes": info.file_size, "alphabet": "not_fasta"})
        elif _is_tar_container(p, mg):
            with tarfile.open(p, "r|*") as tf:
                for m in tf:
                    if m.isdir():
                        members.append({"name": m.name.rstrip("/") + "/", "bytes": 0, "alphabet": "directory"})
                    elif _is_macosx_meta(m.name):
                        members.append({"name": m.name, "bytes": m.size, "alphabet": "macosx"})
                    elif m.isfile() and _looks_fasta(m.name):
                        ef = tf.extractfile(m)
                        assert ef is not None
                        with _open_member_magic(ef) as stream:
                            members.append(_fasta_member_stats(stream, m.name, m.size))
                    else:
                        members.append({"name": m.name, "bytes": m.size, "alphabet": "not_fasta"})
        else:
            with _open_file_stream(p) as stream:
                members.append(_fasta_member_stats(stream, p.name, p.stat().st_size))
        kinds = Counter(m["alphabet"] for m in members)
        out[str(p)] = {
            "magic": mg,
            "bytes": p.stat().st_size,
            "members": members,
            "by_alphabet": dict(sorted(kinds.items())),
            "dna_members": sum(1 for m in members if m["alphabet"] == "dna"),
            "dna_records": sum(m.get("records", 0) for m in members if m["alphabet"] == "dna"),
            "dna_bases": sum(m.get("bases", 0) for m in members if m["alphabet"] == "dna"),
        }
    return out


# ==================================================================================================================
# 2. Prokaryotic & miniature endosymbiont genetic-code screen (11, 4, 25) and eukaryote C-60 exclusion
# ==================================================================================================================


def _train_call_stats(seq_strs: list[str], total_bp: int, table: int) -> dict:
    import pyrodigal

    if total_bp <= 0:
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


def screen_prokaryote_code(
    seqs: list[bytes],
    taxonomy_hint: str = "",
    *,
    force_alt: bool = False,
    screen_max_bp: int = 500_000,
) -> dict:
    """Screen prokaryotic isolates, MAGs, and miniature endosymbionts across genetic codes 11, 4, and 25
    while preserving all `< 5 kb` contigs whole (`DEC-60`, `DEC-69`)."""
    pre_strs, pre_bp, _ = c58._prefix_seqs_for_screen(seqs, screen_max_bp)
    if pre_bp < 5_000:
        code = 4 if _CODE4_TAX_RE.search(taxonomy_hint) else (25 if _CODE25_TAX_RE.search(taxonomy_hint) else 11)
        return {
            "genetic_code": code,
            "reason": "lt5kb_tax_or_default",
            "tested_alt": False,
            "cd_11": None, "mean_orf_11": None, "n_genes_11": None,
            "cd_25": None, "mean_orf_25": None, "n_genes_25": None,
            "cd_4": None, "mean_orf_4": None, "n_genes_4": None,
            "tga_per_kb": None,
        }

    s11 = _train_call_stats(pre_strs, pre_bp, 11)
    tax_c25 = bool(_CODE25_TAX_RE.search(taxonomy_hint))
    tax_c4 = bool(_CODE4_TAX_RE.search(taxonomy_hint))
    triggered = force_alt or tax_c25 or tax_c4 or (s11["cd"] < 0.85) or (s11["mean_orf"] < 700.0)
    if not triggered:
        return {
            "genetic_code": 11,
            "reason": "code11_pass",
            "tested_alt": False,
            "cd_11": round(s11["cd"], 5),
            "mean_orf_11": round(s11["mean_orf"], 2),
            "n_genes_11": s11["n_genes"],
            "cd_25": None, "mean_orf_25": None, "n_genes_25": None,
            "cd_4": None, "mean_orf_4": None, "n_genes_4": None,
            "tga_per_kb": None,
        }

    s4 = _train_call_stats(pre_strs, pre_bp, 4)
    s25 = _train_call_stats(pre_strs, pre_bp, 25)
    best_cd = max(s4["cd"], s25["cd"])
    best_orf = max(s4["mean_orf"], s25["mean_orf"])
    cd_gain = best_cd - s11["cd"]
    orf_ratio = (best_orf / s11["mean_orf"]) if s11["mean_orf"] > 0 else float("inf")

    tga_per_kb: float | None = None
    if cd_gain >= 0.08 and orf_ratio >= 1.20 and s4["n_tga"] >= 3:
        coding_bp_4 = s4["cd"] * pre_bp
        tga_per_kb = (1000.0 * s4["n_tga"] / coding_bp_4) if coding_bp_4 > 0 else 0.0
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
        "mean_orf_11": round(s11["mean_orf"], 2),
        "n_genes_11": s11["n_genes"],
        "cd_25": round(s25["cd"], 5),
        "mean_orf_25": round(s25["mean_orf"], 2),
        "n_genes_25": s25["n_genes"],
        "cd_4": round(s4["cd"], 5),
        "mean_orf_4": round(s4["mean_orf"], 2),
        "n_genes_4": s4["n_genes"],
        "tga_per_kb": None if tga_per_kb is None else round(tga_per_kb, 3),
    }


def _prok_screen_worker(args: tuple[str, list[bytes], str, bool]) -> tuple[str, dict]:
    gid, seqs, tax, force_alt = args
    return gid, screen_prokaryote_code(seqs, tax, force_alt=force_alt)


def classify_eukaryote_exclusion(
    genome_id: str,
    taxonomy_or_org: str,
    total_bp: int,
    *,
    member_path: str = "",
    max_prok_bp: int = MAX_PROKARYOTE_GENOME_BP,
) -> str | None:
    """Return `'eukaryote_host_nuclear_contig_c60'` if `member_path`/`genome_id`/`taxonomy_or_org`/`total_bp`
    indicates a eukaryotic host nuclear scaffold or fungal/yeast/protist MAG deferred to `C-60`, else `None`."""
    norm_member = member_path.replace("\\", "/").lower()
    if "/cfmd_mags_euk/" in f"/{norm_member}" or norm_member.startswith("cfmd_mags_euk/"):
        return "eukaryote_host_nuclear_contig_c60"
    combined = f"{genome_id} {taxonomy_or_org}"
    if _EUK_EXPLICIT_RE.search(combined):
        return "eukaryote_host_nuclear_contig_c60"
    if _EUK_HOST_ONLY_RE.search(combined) and not _PROK_MARKER_RE.search(combined):
        return "eukaryote_host_nuclear_contig_c60"
    if total_bp > max_prok_bp and not _PROK_MARKER_RE.search(taxonomy_or_org):
        return "eukaryote_host_nuclear_contig_c60"
    return None


def resolve_within_stage_code_conflicts(
    ordered_gids: list[str],
    genome_contigs: dict[str, tuple[bytes, Sequence[int]]],
    gc_results: dict[str, dict],
) -> tuple[dict[str, int], dict[str, bytes], list[dict]]:
    """Unify `genetic_code` across transitive connected components of genomes sharing any `contig_uid`
    via Union-Find, assigning each component the code of its smallest `(genome_uid, gid)` member (`DEC-27`)."""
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
            conflicts.append({
                "component_root": root_g,
                "root_code": c,
                "genome": gid,
                "raw_code": raw_code[gid],
            })
    return resolved, genome_uids, conflicts


# ==================================================================================================================
# 3. Metadata readers (.xlsx, .tsv, NCBI manifests), DuckDB ownership, and parallel BGZF writer
# ==================================================================================================================


def _stem_clean(name: str) -> str:
    base = os.path.basename(name.replace("\\", "/"))
    changed = True
    while changed:
        changed = False
        for ext in (
            ".gz", ".bz2", ".xz", ".fasta", ".fna", ".fa", ".fas", ".fsa",
            "_genomic", ".combined", ".plasmids", "_bacterial_contigs", "_contigs",
        ):
            if base.lower().endswith(ext) and len(base) > len(ext):
                base = base[: -len(ext)]
                changed = True
    return base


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
    """Read genome taxonomy/CheckM metadata from any sheet of an `.xlsx` workbook."""
    if xlsx_path is None or not Path(xlsx_path).is_file():
        return {}
    sheets = c81.read_xlsx(Path(xlsx_path))
    id_candidates = (
        "genome_id", "genomeid", "genome", "mag_id", "mag", "bin_id", "bin",
        "user_genome", "assembly", "votu_id", "id", "name",
    )
    id_prefixes = ("genomeid_", "genome_id_", "mag_id_")
    tax_candidates = (
        "gtdb_taxonomy", "gtdb_classification", "raw_gtdb_taxonomy",
        "classification", "taxonomy", "lineage", "organism", "species",
    )
    comp_candidates = ("completeness", "completeness_pct", "checkm_completeness", "checkm2_completeness")
    cont_candidates = ("contamination", "contamination_pct", "checkm_contamination", "checkm2_contamination")
    acc_candidates = (
        "genbank_accession", "ncbi_accession", "assembly_accession",
        "assembly_id", "accession", "insdc_accession",
    )
    qual_candidates = ("checkv_quality", "quality_tier", "mimag_quality")

    out: dict[str, dict] = {}
    for rows in sheets.values():
        if not rows:
            continue
        hdr_idx = None
        norm_hdr: list[str] = []
        for idx, r in enumerate(rows[:10]):
            nh = [_norm_col(c) for c in r]
            if _match_col_idx(nh, id_candidates, id_prefixes) is not None and (
                _match_col_idx(nh, tax_candidates) is not None
                or _match_col_idx(nh, comp_candidates) is not None
                or _match_col_idx(nh, qual_candidates) is not None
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
        i_qual = _match_col_idx(norm_hdr, qual_candidates)
        for r in rows[hdr_idx + 1 :]:
            raw_gid = c81._cell(r, i_id)
            if not raw_gid:
                continue
            gid = raw_gid.strip("*").strip()
            if not gid:
                continue
            key = _stem_clean(gid)
            tax_val = c81._cell(r, i_tax) if i_tax is not None else ""
            if tax_val in ("NA", "N/A"):
                tax_val = ""
            entry = {
                "taxonomy": tax_val,
                "completeness": c81._cell(r, i_comp) if i_comp is not None else "",
                "contamination": c81._cell(r, i_cont) if i_cont is not None else "",
                "accession": c81._cell(r, i_acc) if i_acc is not None else "",
                "quality_hint": c81._cell(r, i_qual) if i_qual is not None else "",
            }
            out.setdefault(gid, entry)
            out.setdefault(key, entry)
    return out


def read_mag_tsv_stream(fh: io.TextIOBase) -> dict[str, dict]:
    """Read genome taxonomy/CheckM metadata from a delimited `.tsv` stream (including split GTDB rank columns)."""
    rd = csv.DictReader(fh, delimiter="\t")
    if not rd.fieldnames:
        return {}
    norm = {_norm_col(c): c for c in rd.fieldnames if c}
    c_id = (
        norm.get("genome_id") or norm.get("genome") or norm.get("mag_id")
        or norm.get("mag") or norm.get("bin_id") or norm.get("bin")
        or norm.get("user_genome") or norm.get("id") or norm.get("name")
    )
    if not c_id:
        return {}
    c_tax = (
        norm.get("gtdb_taxonomy") or norm.get("classification")
        or norm.get("taxonomy") or norm.get("raw_gtdb_taxonomy") or norm.get("lineage")
    )
    rank_cols = [norm[rk] for rk in ("domain", "phylum", "class", "order", "family", "genus", "species") if rk in norm]
    c_comp = norm.get("completeness") or norm.get("checkm_completeness") or norm.get("checkm2_completeness")
    c_cont = norm.get("contamination") or norm.get("checkm_contamination") or norm.get("checkm2_contamination")
    c_acc = norm.get("accession") or norm.get("genbank_accession") or norm.get("assembly_accession")
    out: dict[str, dict] = {}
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
        entry = {
            "taxonomy": tax,
            "completeness": (r.get(c_comp) or "").strip() if c_comp else "",
            "contamination": (r.get(c_cont) or "").strip() if c_cont else "",
            "accession": (r.get(c_acc) or "").strip() if c_acc else "",
        }
        out.setdefault(gid, entry)
        out.setdefault(_stem_clean(gid), entry)
    return out


def read_maca1_tar_metadata(tar_path: Path | None) -> tuple[dict[str, str], dict[str, dict]]:
    """Read `all.MAGs/memberships.tsv` (`non_rep_stem -> rep_stem`) and `gtdbtk.*.summary.tsv` from `MACA1`."""
    if tar_path is None or not Path(tar_path).is_file() or not _is_tar_container(Path(tar_path)):
        return {}, {}
    nonrep_to_rep: dict[str, str] = {}
    tax_map: dict[str, dict] = {}
    with tarfile.open(tar_path, "r|*") as tf:
        for m in tf:
            if not m.isfile():
                continue
            base = os.path.basename(m.name.lower())
            if base == "memberships.tsv":
                ef = tf.extractfile(m)
                if ef is not None:
                    txt = ef.read().decode("utf-8", "replace")
                    for ln in txt.splitlines():
                        if not ln.strip() or ln.startswith("#"):
                            continue
                        parts = ln.split("\t")
                        rep = _stem_clean(parts[0].strip())
                        if len(parts) > 1 and parts[1].strip():
                            for raw_m in parts[1].replace(",", " ").split():
                                mem = _stem_clean(raw_m.strip())
                                if mem and mem != rep:
                                    nonrep_to_rep[mem] = rep
            elif base.startswith("gtdbtk.") and base.endswith(".summary.tsv"):
                ef = tf.extractfile(m)
                if ef is not None:
                    txt = ef.read().decode("utf-8", "replace")
                    tax_map.update(read_mag_tsv_stream(io.StringIO(txt)))
    return nonrep_to_rep, tax_map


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


DEFERRED_HEAD = [
    "subcohort", "genome", "member", "rep_genome", "ani", "af",
    "bp", "contigs", "n50", "taxonomy", "reason",
]


def select_species_reps_from_ani_pairs(
    candidates: dict[str, dict],
    pairs: Iterable[tuple[str, str, float, float]],
    *,
    ani_min: float = 95.0,
    af_min: float = 50.0,
) -> tuple[set[str], list[tuple]]:
    """Greedy quality-ordered `>= ani_min` (`>= af_min` larger AF) species-cluster representative selector (`DEC-59`)."""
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
        rep_hits = [(nbr, ani, af) for nbr, ani, af in adj[g] if nbr in chosen]
        if not rep_hits:
            chosen.add(g)
            continue
        best_rep, best_ani, best_af = max(rep_hits, key=lambda x: (x[1], x[2], -rank_pos[x[0]]))
        c = candidates[g]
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


def dereplicate_mag_archives(
    archive_specs: Sequence[tuple[str, Path]],
    work_dir: Path,
    out_json: Path,
    out_deferred_tsv_gz: Path,
    *,
    meta_by_subcohort: dict[str, dict[str, dict]] | None = None,
    ani_min: float = 95.0,
    af_min: float = 50.0,
    threads: int = 8,
    batch_size: int = 2500,
) -> dict:
    """Stream prokaryotic MAG archives in bounded batches into `skani` sketches, compute sparse `skani triangle -E`
    edges (`>= ani_min`, `>= af_min`), write `keep_keys` JSON + `*_left_for_later.tsv.gz`, and clean scratch."""
    meta_by_subcohort = meta_by_subcohort or {}
    work = Path(work_dir)
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True, exist_ok=True)

    candidates: dict[str, dict] = {}
    key_by_sketch: dict[str, str] = {}
    batch_dir = work / "batch"
    batch_files: list[Path] = []
    batch_idx = 0

    def _flush_sketch_batch() -> None:
        nonlocal batch_idx
        if not batch_files:
            return
        blist = work / "batch_list.txt"
        blist.write_text("".join(f"{p}\n" for p in batch_files))
        cur_sk_dir = work / f"sketches_{batch_idx:04d}"
        shutil.rmtree(cur_sk_dir, ignore_errors=True)
        subprocess.run(
            [
                "skani", "sketch", "--separate-sketches", "-t", str(threads),
                "-l", str(blist), "-o", str(cur_sk_dir),
            ],
            check=True,
        )
        batch_idx += 1
        shutil.rmtree(batch_dir, ignore_errors=True)
        batch_files.clear()

    try:
        for sub, arc_path in archive_specs:
            arc_path = Path(arc_path)
            sub_meta = meta_by_subcohort.get(sub, {})
            mg = magic_format(arc_path)

            def _add_member(mname: str, stream) -> None:
                if _is_macosx_meta(mname) or not _looks_dna_fasta(mname):
                    return
                stem = _stem_clean(mname)
                mrow = sub_meta.get(stem) or sub_meta.get(os.path.basename(mname)) or {}
                tax = mrow.get("taxonomy", "")
                if classify_eukaryote_exclusion(stem, tax, 0, member_path=mname) is not None:
                    return
                lens: list[int] = []
                batch_dir.mkdir(parents=True, exist_ok=True)
                member_id = f"{arc_path.name}:{mname}"
                key = f"{sub}::{member_id}"
                safe = f"m_{len(candidates):06d}_{re.sub(r'[^A-Za-z0-9_.-]', '_', f'{sub}__{stem}')[:80]}"
                fa_path = batch_dir / f"{safe}.fna"
                first_hdr = ""
                with open(fa_path, "wb", buffering=1 << 18) as out_fa:
                    for racc, hdr, seq, _w in iter_fasta_fast(stream):
                        if not seq or seq.translate(None, IUPAC_BYTES):
                            continue
                        if not first_hdr:
                            first_hdr = hdr
                        lens.append(len(seq))
                        out_fa.write(b">" + (racc or "c").encode("utf-8") + b"\n" + seq + b"\n")
                if not lens:
                    fa_path.unlink(missing_ok=True)
                    return
                tot_bp = sum(lens)
                if classify_eukaryote_exclusion(stem, f"{tax} {first_hdr}".strip(), tot_bp, member_path=mname) is not None:
                    fa_path.unlink(missing_ok=True)
                    return
                comp_s = mrow.get("completeness", "")
                cont_s = mrow.get("contamination", "")
                is_hq = 0
                qscore = 50.0
                if comp_s and cont_s:
                    try:
                        comp_v = float(comp_s)
                        cont_v = float(cont_s)
                        is_hq = 1 if (comp_v >= 90.0 and cont_v < 5.0) else 0
                        qscore = comp_v - 5.0 * cont_v
                    except ValueError:
                        pass
                candidates[key] = {
                    "subcohort": sub,
                    "stem": stem,
                    "member": member_id,
                    "is_hq": is_hq,
                    "qual_score": qscore,
                    "n50": _calc_n50(lens),
                    "contigs": len(lens),
                    "bp": tot_bp,
                    "taxonomy": tax,
                }
                sk_name = f"{fa_path.name}.sketch"
                key_by_sketch[sk_name] = key
                key_by_sketch[fa_path.name] = key
                key_by_sketch[str(fa_path)] = key
                batch_files.append(fa_path)
                if len(batch_files) >= batch_size:
                    _flush_sketch_batch()

            if mg == "zip":
                with zipfile.ZipFile(arc_path) as zf:
                    for info in sorted(zf.infolist(), key=lambda x: x.filename):
                        if info.is_dir():
                            continue
                        with zf.open(info) as raw, _open_member_magic(raw) as st:
                            _add_member(info.filename, st)
            elif _is_tar_container(arc_path, mg):
                with tarfile.open(arc_path, "r|*") as tf:
                    for m in tf:
                        if m.isdir() or not m.isfile():
                            continue
                        ef = tf.extractfile(m)
                        assert ef is not None
                        with _open_member_magic(ef) as st:
                            _add_member(m.name, st)
            else:
                with _open_file_stream(arc_path) as st:
                    _add_member(arc_path.name, st)

        _flush_sketch_batch()
        sketches = sorted(str(p) for p in work.glob("sketches_*/*.sketch"))
        sk_list = work / "all_sketches.txt"
        sk_list.write_text("".join(f"{s}\n" for s in sketches))
        pairs_tsv = work / "triangle_pairs.tsv"

        t0 = c39_ani.child_cpu()
        if len(sketches) >= 2:
            subprocess.run(
                [
                    "skani", "triangle", "-E", "--min-af", str(af_min), "-s", "88",
                    "-t", str(threads), "-l", str(sk_list), "-o", str(pairs_tsv),
                ],
                check=True,
            )
        tri_cpu_s = round(c39_ani.child_cpu() - t0, 1)

        def _iter_edges() -> Iterator[tuple[str, str, float, float]]:
            if not pairs_tsv.is_file():
                return
            with open(pairs_tsv, encoding="utf-8", errors="replace") as pfh:
                _ = pfh.readline()
                for ln in pfh:
                    cols = ln.rstrip("\r\n").split("\t")
                    if len(cols) < 5:
                        continue
                    r_raw, q_raw = cols[0], cols[1]
                    ku = key_by_sketch.get(r_raw) or key_by_sketch.get(os.path.basename(r_raw))
                    kv = key_by_sketch.get(q_raw) or key_by_sketch.get(os.path.basename(q_raw))
                    if ku is None or kv is None:
                        continue
                    ani = float(cols[2])
                    af_max = max(float(cols[3]), float(cols[4]))
                    yield ku, kv, ani, af_max

        chosen_keys, deferred_rows = select_species_reps_from_ani_pairs(
            candidates, _iter_edges(), ani_min=ani_min, af_min=af_min
        )
        # Rewrite deferred_rows genome/rep_genome from `SUB::stem` to clean `stem` (or `SUB:stem` on cross-sub rep)
        clean_deferred: list[tuple] = []
        for sub, gk, mem, rk, ani_s, af_s, bp_v, c_v, n50_v, tax_v, rsn in deferred_rows:
            g_stem = candidates[gk]["stem"]
            r_sub = candidates[rk]["subcohort"]
            r_stem = candidates[rk]["stem"]
            rep_lbl = r_stem if r_sub == sub else f"{r_sub}:{r_stem}"
            clean_deferred.append((sub, g_stem, mem, rep_lbl, ani_s, af_s, bp_v, c_v, n50_v, tax_v, rsn))

        out_deferred_tsv_gz = Path(out_deferred_tsv_gz)
        out_deferred_tsv_gz.parent.mkdir(parents=True, exist_ok=True)
        clean_deferred.sort(key=lambda r: (r[0], r[1], r[2]))
        _write_deterministic_tsv_gz(out_deferred_tsv_gz, DEFERRED_HEAD, clean_deferred)

        by_sub_total = Counter(c["subcohort"] for c in candidates.values())
        by_sub_kept = Counter(candidates[k]["subcohort"] for k in chosen_keys)
        by_sub_bp_total = Counter()
        by_sub_bp_kept = Counter()
        for k, c in candidates.items():
            by_sub_bp_total[c["subcohort"]] += int(c["bp"])
            if k in chosen_keys:
                by_sub_bp_kept[c["subcohort"]] += int(c["bp"])

        deferred_keys = sorted(set(candidates) - chosen_keys)
        doc = {
            "ani_min": ani_min,
            "af_min": af_min,
            "total_candidates": len(candidates),
            "sketched": len(sketches),
            "species_reps_kept": len(chosen_keys),
            "conspecific_deferred": len(clean_deferred),
            "triangle_cpu_s": tri_cpu_s,
            "by_subcohort_total": dict(sorted(by_sub_total.items())),
            "by_subcohort_kept": dict(sorted(by_sub_kept.items())),
            "by_subcohort_bp_total": dict(sorted(by_sub_bp_total.items())),
            "by_subcohort_bp_kept": dict(sorted(by_sub_bp_kept.items())),
            "deferred_tsv_gz": str(out_deferred_tsv_gz),
            "keep_keys": sorted(chosen_keys),
            "deferred_keys": deferred_keys,
        }
        out_json = Path(out_json)
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(doc, indent=1) + "\n")
        return {k: v for k, v in doc.items() if k not in ("keep_keys", "deferred_keys")}
    finally:
        shutil.rmtree(work, ignore_errors=True)


def _write_deterministic_tsv_gz(path: Path, header: Sequence[str], rows: Iterable[Sequence[object]]) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as raw_fh:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw_fh, compresslevel=6, mtime=0) as gzf:
            with io.TextIOWrapper(gzf, encoding="utf-8", newline="") as tfh:
                w = csv.writer(tfh, delimiter="\t", lineterminator="\n")
                w.writerow(header)
                w.writerows(rows)


def _read_deferred_tsv_gz(path: Path | None) -> list[tuple]:
    if path is None or not Path(path).is_file():
        return []
    out: list[tuple] = []
    with _open_file_stream(Path(path)) as raw, io.TextIOWrapper(raw, encoding="utf-8", errors="replace", newline="") as fh:
        rd = csv.reader(fh, delimiter="\t")
        hdr = next(rd, None)
        if not hdr:
            return []
        for r in rd:
            if r:
                out.append(tuple(r))
    return out


def _load_deferred_keys(derep_json: Path | None) -> set[str] | None:
    if derep_json is None:
        return None
    p = Path(derep_json)
    if not p.is_file():
        raise Refused(f"--derep-json {p}: file not found")
    doc = json.loads(p.read_text(encoding="utf-8"))
    if "deferred_keys" in doc:
        return set(doc["deferred_keys"])
    raise Refused(f"--derep-json {p}: missing 'deferred_keys'")


def read_ehi_zip_metadata(zip_path: Path | None) -> dict[str, dict]:
    if zip_path is None or not Path(zip_path).is_file():
        return {}
    out: dict[str, dict] = {}
    with zipfile.ZipFile(zip_path) as zf:
        for info in sorted(zf.infolist(), key=lambda x: x.filename):
            if info.is_dir() or _is_macosx_meta(info.filename):
                continue
            low = info.filename.lower()
            if low.endswith(".tsv") and "genome" in low:
                with zf.open(info) as raw, io.TextIOWrapper(raw, encoding="utf-8", errors="replace", newline="") as tfh:
                    out.update(read_mag_tsv_stream(tfh))
    return out


def read_ncbi_manifests(roots: list[Path]) -> dict[str, dict]:
    """Read all `MANIFEST_*.tsv` files across `roots`, keyed by accession."""
    out: dict[str, dict] = {}
    seen_files: set[str] = set()
    for d in roots:
        d = Path(d)
        if not d.is_dir():
            continue
        for mp in sorted(d.glob("MANIFEST_*.tsv")):
            if mp.name in seen_files:
                continue
            seen_files.add(mp.name)
            with open(mp, encoding="utf-8", errors="replace", newline="") as fh:
                rd = csv.DictReader(fh, delimiter="\t")
                fields = rd.fieldnames or []
                col = (
                    "accession" if "accession" in fields
                    else ("assembly_accession" if "assembly_accession" in fields else None)
                )
                if col is None:
                    raise Refused(f"{mp}: missing accession column")
                for r in rd:
                    acc = (r.get(col) or "").strip()
                    if acc:
                        out[acc] = {k.strip(): (v or "").strip() for k, v in r.items() if k}
    return out


def _quality_from_meta(comp_s: str, cont_s: str, assembly_level: str, default_qual: str) -> str:
    if assembly_level:
        low = assembly_level.strip().lower()
        if "complete" in low:
            return "complete"
        if "chromosome" in low:
            return "chromosome"
        if "scaffold" in low:
            return "scaffold"
        if "contig" in low:
            return "contig"
    if comp_s and cont_s:
        try:
            comp = float(comp_s)
            cont = float(cont_s)
            if comp >= 90.0 and cont < 5.0:
                return "mag_hq"
            return "mag_mq"
        except ValueError:
            pass
    return default_qual


def _r232_label(x: dict | None, has_acc: bool) -> str:
    if not has_acc:
        return "not_visible"
    if x is None:
        return "not_in_r232"
    if x["in_gtdb_r232"] and x["in_globdb_r232"]:
        return "in_gtdb_and_globdb_r232"
    if x["in_gtdb_r232"]:
        return "in_gtdb_r232"
    if x["in_globdb_r232"]:
        return "in_globdb_r232"
    return "not_in_r232"


def _sql_str(s: object) -> str:
    return "'" + str(s).replace("'", "''") + "'"


class ContigPartWriter:
    """Spools `(contig_uid, length)` pairs into bounded Parquet chunks on disk so DuckDB computes ownership in O(1) RAM."""

    def __init__(self, out_dir: Path) -> None:
        import pyarrow as pa

        self.out_dir = Path(out_dir)
        self.out_dir.mkdir(parents=True, exist_ok=True)
        self.schema = pa.schema([("contig_uid", pa.binary(16)), ("length", pa.int64())])
        self.parts: list[str] = []
        self._cu: list[bytes] = []
        self._ln: list[int] = []

    def add(self, cu: bytes, length: int) -> None:
        self._cu.append(cu)
        self._ln.append(length)
        if len(self._cu) >= PARQUET_FLUSH:
            self.flush()

    def flush(self) -> None:
        import pyarrow as pa
        import pyarrow.parquet as pq

        if not self._cu and self.parts:
            return
        p = self.out_dir / f"part-{len(self.parts):05d}.parquet"
        pq.write_table(pa.table({"contig_uid": self._cu, "length": self._ln}, schema=self.schema), p)
        self.parts.append(str(p))
        self._cu.clear()
        self._ln.clear()


def _duck_ownership_from_parts(
    part_files: list[str],
    root: Path | None,
    root_stages: Iterable[str],
    owner_inputs: dict[str, Path],
    later_inputs: dict[str, Path],
    work: Path,
    threads: int,
    memory_limit: str,
) -> dict:
    """Compute exact build-order `contig_uid` ownership in DuckDB with spilling enabled (`AGENTS.md` §4.1)."""
    import duckdb
    from biobox import io as bio_io
    from biobox.l0seq.store import INDEX_DIR

    for name, d in owner_inputs.items():
        if not (Path(d) / "genomes.json").is_file():
            raise Refused(f"--owner {name}: no genomes.json under {d}")
    for name, d in later_inputs.items():
        if not (Path(d) / "genomes.json").is_file():
            raise Refused(f"--later {name}: no genomes.json under {d}")

    duck_tmp = Path(work) / "duck_own"
    shutil.rmtree(duck_tmp, ignore_errors=True)
    duck_tmp.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect(
        config={
            "threads": max(1, int(threads)),
            "memory_limit": memory_limit,
            "temp_directory": str(duck_tmp),
            "preserve_insertion_order": False,
        }
    )
    try:
        con.execute(
            f"CREATE TEMP TABLE stage_u AS SELECT contig_uid, max(length)::BIGINT AS length "
            f"FROM read_parquet({a26._lit(part_files)}) GROUP BY contig_uid"
        )
        n_dist, bp_dist = con.execute(
            "SELECT count(*)::BIGINT, coalesce(sum(length), 0)::BIGINT FROM stage_u"
        ).fetchone()

        con.execute("CREATE TEMP TABLE matched_owners (contig_uid BLOB, owner VARCHAR)")
        con.execute("CREATE TEMP TABLE matched_later (contig_uid BLOB, holder VARCHAR)")

        def _load_genomes_into_cur(gj: Path) -> bool:
            with open(gj, "r", encoding="utf-8") as fh:
                txt_head = fh.read(64).strip()
            if txt_head == "[]":
                return False
            con.execute(
                "CREATE OR REPLACE TEMP TABLE cur_g AS SELECT DISTINCT contig_uid FROM "
                f"(SELECT from_hex(unnest(contig_uids)) AS contig_uid FROM read_json({_sql_str(gj)}, format='array', "
                "columns={'contig_uids': 'VARCHAR[]'}, maximum_object_size=1073741824)) "
                "SEMI JOIN stage_u USING (contig_uid)"
            )
            return True

        roots = list(root_stages)
        if root is not None and roots:
            base = Path(root) / INDEX_DIR
            for st in roots:
                sdir = base / f"stage={st}"
                if not sdir.is_dir():
                    raise Refused(f"root {root} has no contig_index for stage {st}")
                files = bio_io.part_files(sdir)
                if not files:
                    continue
                con.execute(
                    f"INSERT INTO matched_owners SELECT DISTINCT p.contig_uid, {_sql_str(st)} "
                    f"FROM read_parquet({a26._lit(files)}, hive_partitioning=false) p "
                    "JOIN stage_u u USING (contig_uid) "
                    "ANTI JOIN matched_owners m USING (contig_uid) "
                    "WHERE p.is_default_variant"
                )

        for st, d in owner_inputs.items():
            if _load_genomes_into_cur(Path(d) / "genomes.json"):
                con.execute(
                    f"INSERT INTO matched_owners SELECT contig_uid, {_sql_str(st)} FROM cur_g "
                    "ANTI JOIN matched_owners USING (contig_uid)"
                )

        for st, d in later_inputs.items():
            if _load_genomes_into_cur(Path(d) / "genomes.json"):
                con.execute(
                    f"INSERT INTO matched_later SELECT contig_uid, {_sql_str(st)} FROM cur_g "
                    "ANTI JOIN matched_owners USING (contig_uid) "
                    "ANTI JOIN matched_later USING (contig_uid)"
                )

        owners_map = {bytes(cu): str(own) for cu, own in con.execute("SELECT contig_uid, owner FROM matched_owners").fetchall()}
        later_map = {bytes(cu): str(h) for cu, h in con.execute("SELECT contig_uid, holder FROM matched_later").fetchall()}

        own_rows = con.execute(
            "SELECT m.owner, count(*)::BIGINT, coalesce(sum(u.length), 0)::BIGINT "
            "FROM matched_owners m JOIN stage_u u USING (contig_uid) GROUP BY m.owner ORDER BY m.owner"
        ).fetchall()
        lat_rows = con.execute(
            "SELECT m.holder, count(*)::BIGINT, coalesce(sum(u.length), 0)::BIGINT "
            "FROM matched_later m JOIN stage_u u USING (contig_uid) GROUP BY m.holder ORDER BY m.holder"
        ).fetchall()

        held_by = {r[0]: int(r[1]) for r in own_rows}
        held_bases_by = {r[0]: int(r[2]) for r in own_rows}
        later_by = {r[0]: int(r[1]) for r in lat_rows}
        later_bases_by = {r[0]: int(r[2]) for r in lat_rows}
        hc = sum(held_by.values())
        hb = sum(held_bases_by.values())
        lc = sum(later_by.values())
        lb = sum(later_bases_by.values())
        return {
            "owners": owners_map,
            "later": later_map,
            "contigs_distinct": int(n_dist),
            "bases_distinct": int(bp_dist),
            "held_by": held_by,
            "held_bases_by": held_bases_by,
            "later_held_by": later_by,
            "later_held_bases_by": later_bases_by,
            "contigs_new": int(n_dist) - hc,
            "bases_new": int(bp_dist) - hb,
            "contigs_new_after_later": int(n_dist) - hc - lc,
            "bases_new_after_later": int(bp_dist) - hb - lb,
        }
    finally:
        con.close()
        shutil.rmtree(duck_tmp, ignore_errors=True)


def _bgzf_batch_worker(chunks: list[bytes]) -> bytes:
    from biobox.l0seq import bgzf

    return b"".join(bgzf._block(c, 6) for c in chunks)


class ParallelBgzfWriter:
    """Byte-identical to `c77.BgzfWriter(path, level=6)`, spreading deflate blocks across `pool`."""

    def __init__(self, path: Path, pool: ProcessPoolExecutor) -> None:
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
        self.fh.close()


def _write_objects_json(
    sf: c78.StageFiles,
    used_categories: list[str],
    source_meta_by_cat: dict[str, dict],
    inputs_home: Path,
) -> None:
    objs = []
    objs_staging = []
    for k in used_categories:
        fname = sf.fasta_names[k]
        meta = source_meta_by_cat[k]
        objs.append({"path": str(Path(inputs_home) / sf.stage / fname), **meta})
        objs_staging.append({"path": str(sf.final_path(k)), **meta})
    (sf.tmp / "objects.json").write_text(json.dumps(objs, indent=1))
    (sf.tmp / "objects_staging.json").write_text(json.dumps(objs_staging, indent=1))


def _commit_with_stor_floor(
    sf: c78.StageFiles,
    used_categories: list[str],
    extra_stor_candidates: Sequence[str] = (),
) -> tuple[dict[str, str], dict[str, int], dict[str, str]]:
    """Commit `StageFiles` and move `records.tsv` / `*_left_for_later.tsv.gz` to `fasta_dir` if `>= 64 MiB` (`AGENTS.md` §7.3)."""
    big_meta_moved: dict[str, Path] = {}
    for cand_fn in ("records.tsv", *extra_stor_candidates):
        cand_tmp = sf.tmp / cand_fn
        if cand_tmp.is_file() and cand_tmp.stat().st_size >= STOR_MIN_BYTES:
            sf.fasta_dir.mkdir(parents=True, exist_ok=True)
            part = sf.fasta_dir / f".{cand_fn}.partial"
            dst = sf.fasta_dir / cand_fn
            shutil.copyfile(cand_tmp, part)
            os.replace(part, dst)
            cand_tmp.unlink()
            big_meta_moved[cand_fn] = dst

    sha_map, byte_map = sf.commit(used_categories)
    locations: dict[str, str] = {}
    for k in used_categories:
        fn = sf.fasta_names[k]
        p = sf.fasta_dir / fn if (sf.fasta_dir / fn).is_file() else sf.meta_dir / fn
        locations[fn] = str(p)
    for fn, dst in big_meta_moved.items():
        sha_map[fn] = ids.sha256_file(dst).hex()
        byte_map[fn] = dst.stat().st_size
        locations[fn] = str(dst)
    for p in sorted(sf.meta_dir.iterdir()):
        if p.is_file():
            locations.setdefault(p.name, str(p))
    # Never leave an empty <STAGE>/ directory on /stor if no >= 64 MiB file was placed there
    if sf.fasta_dir.is_dir() and not any(sf.fasta_dir.iterdir()):
        with contextlib.suppress(OSError):
            sf.fasta_dir.rmdir()
    return sha_map, byte_map, locations


def _find_in_dirs(roots: list[Path], filename: str) -> Path | None:
    for d in roots:
        p = Path(d) / filename
        if p.is_file():
            return p
    return None


def _all_files_in_dirs(roots: list[Path]) -> list[Path]:
    seen: dict[str, Path] = {}
    for d in roots:
        d = Path(d)
        if not d.is_dir():
            continue
        for p in sorted(d.iterdir()):
            if p.is_file() and p.name not in ("SHA256SUMS", "SOURCE_URLS.tsv") and not p.name.startswith("."):
                seen.setdefault(p.name, p)
    return [seen[k] for k in sorted(seen)]


def _drop_cache(fd: int) -> None:
    if hasattr(os, "posix_fadvise") and hasattr(os, "POSIX_FADV_DONTNEED"):
        with contextlib.suppress(OSError):
            os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)


# ==================================================================================================================
# 4. Shared bounded-memory spooler & <= 40 Gbp deterministic stage splitter
# ==================================================================================================================


class _CohortSpooler:
    """Bounded-memory two-pass spooler supporting prokaryote + virus + plasmid realms, genetic-code screening,
    eukaryote nuclear exclusion, `DEC-65` DTR trimming, and deterministic `<= max_stage_new_bp` splitting."""

    FADVISE_STEP = 64 << 20

    def __init__(
        self,
        base_stage: str,
        work_dir: Path,
        *,
        workers: int = 1,
        unrelayed_entries: Sequence[tuple[str, int, str, str]] = (),
    ) -> None:
        self.base_stage = base_stage
        self.work_dir = Path(work_dir)
        self.work_dir.mkdir(parents=True, exist_ok=True)
        self.spool_path = self.work_dir / f"{base_stage.lower()}_records_spool.bin"
        self.part_writer = ContigPartWriter(self.work_dir / "u_parts")
        self.workers = max(1, int(workers))
        self.pool = (
            ProcessPoolExecutor(max_workers=self.workers, max_tasks_per_child=TASKS_PER_CHILD)
            if self.workers > 1
            else None
        )
        self._pending_gc: list[tuple[str, object]] = []
        self._spool_fh = open(self.spool_path, "wb", buffering=1 << 22)
        self._written_since_fadvise = 0

        self.gc_results: dict[str, dict] = {}
        self.contigs: dict[str, tuple[bytes, array.array]] = {}
        self.spool_index: dict[str, tuple[int, int]] = {}
        self.ginfo: dict[str, dict] = {}
        self.order_gids: list[str] = []
        self.used_gids: set[str] = set()
        self.used_contig_names: set[str] = set()
        self.prok_uids: set[bytes] = set()
        self.nonprok_kind_by_uid: dict[bytes, str] = {}
        self.seen_circ_by_uid: dict[bytes, bool] = {}

        self.left_out: list[tuple] = []
        self.deferred_rows: list[tuple] = []
        self.skipped_members: list[tuple] = []
        self.skipped_records: list[tuple] = []
        self.trims: list[tuple] = []
        self.dtr_classes: Counter[str] = Counter()

        for mem, nbytes, sha, reason in unrelayed_entries:
            sub = mem.split("/", 1)[0] if "/" in mem else base_stage
            self.skipped_members.append((sub, mem, int(nbytes), sha, reason))

    def close_pool(self) -> None:
        if not self._spool_fh.closed:
            self._spool_fh.close()
        if self.pool is not None:
            self.pool.shutdown(wait=True, cancel_futures=True)
            self.pool = None

    def unique_gid(self, sub: str, stem: str) -> str:
        cand = stem if (stem and stem not in self.used_gids) else f"{sub}_{stem}"
        k = 2
        while cand in self.used_gids:
            cand = f"{sub}_{stem}_{k}"
            k += 1
        self.used_gids.add(cand)
        return cand

    def _submit_screen(self, gid: str, seqs: list[bytes], tax: str, force_alt: bool) -> None:
        if sum(len(s) for s in seqs) > 500_000:
            sliced: list[bytes] = []
            acc_bp = 0
            for s in sorted(seqs, key=len, reverse=True):
                sliced.append(s)
                acc_bp += len(s)
                if acc_bp >= 500_000:
                    break
        else:
            sliced = seqs
        if self.pool is None:
            self.gc_results[gid] = screen_prokaryote_code(sliced, tax, force_alt=force_alt)
            return
        self._pending_gc.append((gid, self.pool.submit(_prok_screen_worker, (gid, sliced, tax, force_alt))))
        while len(self._pending_gc) >= 4 * self.workers:
            s, fut = self._pending_gc.pop(0)
            self.gc_results[s] = fut.result()[1]

    def _write_spool_record(self, gid: str, hdr: str, seq: bytes, width: int, single_record: bool) -> str:
        first_tok = hdr.split(None, 1)[0] if hdr.strip() else ""
        if single_record and first_tok and first_tok not in self.used_contig_names:
            out_hdr = hdr
        elif first_tok and (first_tok == gid or first_tok.startswith(gid + "_")) and first_tok not in self.used_contig_names:
            out_hdr = hdr
        else:
            out_hdr = f"{gid}|{hdr}"
        new_tok = out_hdr.split(None, 1)[0]
        if new_tok in self.used_contig_names:
            k = 2
            while f"{gid}_{k}|{hdr}".split(None, 1)[0] in self.used_contig_names:
                k += 1
            out_hdr = f"{gid}_{k}|{hdr}"
            new_tok = out_hdr.split(None, 1)[0]
        self.used_contig_names.add(new_tok)
        formatted = b"\n".join(fasta.format_record(out_hdr, seq, width)) + b"\n"
        self._spool_fh.write(formatted)
        self._written_since_fadvise += len(formatted)
        if self._written_since_fadvise >= self.FADVISE_STEP:
            self._spool_fh.flush()
            _drop_cache(self._spool_fh.fileno())
            self._written_since_fadvise = 0
        return new_tok

    def ingest_prok_stream(
        self,
        sub: str,
        cat: str,
        stem: str,
        member: str,
        fobj,
        *,
        tax: str = "",
        comp: str = "",
        cont: str = "",
        assembly_level: str = "",
        accession: str = "",
        default_qual: str = "mag_mq",
        force_alt_code: bool = False,
    ) -> None:
        raw_recs: list[tuple[str, bytes, int]] = []
        for racc, hdr, seq, width in iter_fasta_fast(fobj):
            if not seq or seq.translate(None, IUPAC_BYTES):
                self.left_out.append((sub, member, f"{stem}:{racc}", len(seq), "non_iupac_or_empty"))
                continue
            raw_recs.append((hdr, seq, width))
        if not raw_recs:
            self.skipped_members.append((sub, member, 0, "", "no_valid_dna_records"))
            return

        total_bp = sum(len(s) for _, s, _ in raw_recs)
        first_hdr = raw_recs[0][0]
        tax_probe = f"{tax} {first_hdr}".strip()
        euk_reason = classify_eukaryote_exclusion(stem, tax_probe, total_bp, member_path=member)
        if euk_reason is not None:
            self.left_out.append((sub, member, stem, total_bp, euk_reason))
            return

        gid = self.unique_gid(sub, stem)
        start_off = self._spool_fh.tell()
        cus: list[bytes] = []
        lens = array.array("I")
        seqs_screen: list[bytes] = []
        acc_found = accession
        if not acc_found:
            m_acc = ACC_GCA_RE.search(stem) or ACC_GCA_RE.search(first_hdr)
            if m_acc:
                acc_found = m_acc.group(0)

        for hdr, seq, width in raw_recs:
            cu = ids.contig_uid(seq)
            self.prok_uids.add(cu)
            self.seen_circ_by_uid.setdefault(cu, False)
            self._write_spool_record(gid, hdr, seq, width, single_record=False)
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
        self.ginfo[gid] = {
            "subcohort": sub,
            "category": cat,
            "kind": "prokaryote",
            "quality": qual,
            "accession": acc_found,
            "taxonomy": tax,
            "completeness": comp,
            "contamination": cont,
            "circular_uids": [],
        }
        self.order_gids.append(gid)
        self._submit_screen(gid, seqs_screen, tax_probe, force_alt=force_alt_code)
        if len(self.order_gids) % 2500 == 0:
            print(
                f"[{self.base_stage.lower()}] ingested {len(self.order_gids)} genomes "
                f"(spool={self._spool_fh.tell() / (1 << 30):.2f} GiB)",
                file=sys.stderr,
                flush=True,
            )

    def ingest_nonprok_records(
        self,
        sub: str,
        cat: str,
        gid_cand: str,
        member: str,
        kind: str,
        raw_recs: list[tuple[str, bytes, int]],
        *,
        apply_dec65: bool = True,
        flagged_circular: bool = False,
    ) -> None:
        if not raw_recs:
            return
        processed: list[tuple[str, bytes, int, bytes, bytes, int, bool, str, int]] = []
        for hdr, seq, width in raw_recs:
            if not seq or seq.translate(None, IUPAC_BYTES):
                self.left_out.append((sub, member, gid_cand, len(seq), "non_iupac_or_empty"))
                continue
            src_cu = ids.contig_uid(seq)
            if apply_dec65 and len(raw_recs) == 1:
                flag = flagged_circular or bool(CIRCULAR_RE.search(hdr))
                out_seq, k_trim, cls, circ = c78.dec65(seq, flagged=flag)
                self.dtr_classes[cls] += 1
                cu = ids.contig_uid(out_seq) if k_trim else src_cu
            else:
                out_seq, k_trim, cls, circ = seq, 0, "", False
                cu = src_cu

            if cu in self.prok_uids or src_cu in self.prok_uids:
                hit_cu = cu if cu in self.prok_uids else src_cu
                self.skipped_records.append((gid_cand, sub, kind, hit_cu.hex(), "contig_uid_already_in_prokaryote_genome"))
                return
            prev_k = self.nonprok_kind_by_uid.get(cu)
            if prev_k is not None and prev_k != kind:
                self.skipped_records.append((gid_cand, sub, kind, cu.hex(), f"contig_uid_already_in_{prev_k}"))
                return
            if cu in self.seen_circ_by_uid:
                circ = self.seen_circ_by_uid[cu]
            processed.append((hdr, out_seq, width, src_cu, cu, len(seq), circ, cls, k_trim))

        if not processed:
            return

        gid = self.unique_gid(sub, gid_cand)
        start_off = self._spool_fh.tell()
        cus: list[bytes] = []
        lens = array.array("I")
        circ_hex: list[str] = []
        for hdr, out_seq, width, src_cu, cu, src_len, circ, _cls, k_trim in processed:
            self.nonprok_kind_by_uid[cu] = kind
            self.seen_circ_by_uid.setdefault(cu, circ)
            written_tok = self._write_spool_record(gid, hdr, out_seq, width, single_record=(len(processed) == 1))
            if k_trim:
                self.trims.append((sub, gid, written_tok, src_cu.hex(), cu.hex(), src_len, k_trim, k_trim, len(out_seq)))
            cus.append(cu)
            lens.append(len(out_seq))
            self.part_writer.add(cu, len(out_seq))
            if circ:
                circ_hex.append(cu.hex())

        dedup_cus = list(dict.fromkeys(cus))
        dedup_lens = array.array("I")
        seen_u: set[bytes] = set()
        for cu, ln in zip(cus, lens):
            if cu not in seen_u:
                seen_u.add(cu)
                dedup_lens.append(ln)
        dedup_circ = list(dict.fromkeys(circ_hex))
        qual = "complete" if (len(dedup_cus) == 1 and len(dedup_circ) == 1) else "contig"
        m_acc = ACC_GCA_RE.search(gid_cand)

        self.contigs[gid] = (b"".join(dedup_cus), dedup_lens)
        self.spool_index[gid] = (start_off, self._spool_fh.tell() - start_off)
        self.ginfo[gid] = {
            "subcohort": sub,
            "category": cat,
            "kind": kind,
            "quality": qual,
            "accession": m_acc.group(0) if m_acc else "",
            "taxonomy": "",
            "completeness": "",
            "contamination": "",
            "circular_uids": dedup_circ,
        }
        self.order_gids.append(gid)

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
        pin_b_categories: set[str] | None = None,
        external_deferred_tsv_gz: Path | None = None,
    ) -> dict:
        self._spool_fh.flush()
        _drop_cache(self._spool_fh.fileno())
        self._spool_fh.close()

        while self._pending_gc:
            s, fut = self._pending_gc.pop(0)
            self.gc_results[s] = fut.result()[1]

        if not self.order_gids:
            raise Refused(f"{self.base_stage}: no qualifying genomes staged")

        kept_all = sorted(self.order_gids)
        prok_gids = [g for g in kept_all if self.ginfo[g]["kind"] == "prokaryote"]
        resolved_prok, prok_guids, code_conflicts = (
            resolve_within_stage_code_conflicts(
                prok_gids, {g: self.contigs[g] for g in prok_gids}, self.gc_results
            )
            if prok_gids
            else ({}, {}, [])
        )
        resolved_codes: dict[str, int] = {}
        genome_uids: dict[str, bytes] = {}
        for g in kept_all:
            if g in resolved_prok:
                resolved_codes[g] = resolved_prok[g]
                genome_uids[g] = prok_guids[g]
            else:
                raw, _ = self.contigs[g]
                uids = [raw[i : i + 16] for i in range(0, len(raw), 16)]
                resolved_codes[g] = 11
                genome_uids[g] = ids.genome_uid(uids)

        self.part_writer.flush()
        own_all = _duck_ownership_from_parts(
            self.part_writer.parts, root, root_stages, owner_inputs, later_inputs,
            self.work_dir, threads, memory_limit,
        )
        prior_owners = own_all["owners"]
        later_map = own_all["later"]

        accs_to_check = sorted({
            r232_index.nover(self.ginfo[g]["accession"])
            for g in kept_all
            if self.ginfo[g]["accession"]
        })
        look_map = {
            r232_index.nover(x["accession"]): x
            for x in (r232_index.lookup(index_dir, accs_to_check) if accs_to_check else [])
        }

        total_new_bp = own_all["bases_new"]
        if total_new_bp <= max_stage_new_bp:
            stage_slices: list[tuple[str, list[str]]] = [(self.base_stage, kept_all)]
        elif total_new_bp > 2 * max_stage_new_bp:
            raise Refused(
                f"{self.base_stage}: net-new bases {total_new_bp} exceed 2 x {max_stage_new_bp} "
                "(requires > 2 stage templates; stop and consult orchestrator)"
            )
        else:
            pin_set = pin_b_categories or set()
            pinned_b = [g for g in kept_all if self.ginfo[g]["category"] in pin_set]
            splittable = [g for g in kept_all if self.ginfo[g]["category"] not in pin_set]
            if pinned_b:
                seen_pin_cu: set[bytes] = set()
                pinned_new_bp = 0
                for g in pinned_b:
                    raw, lens = self.contigs[g]
                    for cu, n in zip((raw[i : i + 16] for i in range(0, len(raw), 16)), lens):
                        if cu not in prior_owners and cu not in seen_pin_cu:
                            seen_pin_cu.add(cu)
                            pinned_new_bp += n
                if pinned_new_bp > max_stage_new_bp or not splittable:
                    pinned_b = []
                    splittable = list(kept_all)
            seen_new_cu: set[bytes] = set()
            target_a = min(max_stage_new_bp, max((total_new_bp + 1) // 2, total_new_bp - max_stage_new_bp))
            cum_a = 0
            gids_a: list[str] = []
            gids_b: list[str] = []
            for g in splittable:
                raw, lens = self.contigs[g]
                uids = [raw[i : i + 16] for i in range(0, len(raw), 16)]
                add_bp = sum(n for cu, n in zip(uids, lens) if cu not in prior_owners and cu not in seen_new_cu)
                if gids_a and (cum_a + add_bp > target_a):
                    gids_b.append(g)
                else:
                    gids_a.append(g)
                    cum_a += add_bp
                    for cu in uids:
                        if cu not in prior_owners:
                            seen_new_cu.add(cu)
            gids_b.extend(pinned_b)
            gids_b.sort()
            if not gids_a or not gids_b:
                raise Refused(f"{self.base_stage}: cannot split {total_new_bp} net-new bp under cap {max_stage_new_bp}")
            stage_slices = [(f"{self.base_stage}A", gids_a), (f"{self.base_stage}B", gids_b)]

        merged_deferred = _read_deferred_tsv_gz(external_deferred_tsv_gz) + list(self.deferred_rows)
        merged_deferred.sort(key=lambda r: (str(r[0]), str(r[1]), str(r[2])))
        deferred_filename = f"{self.base_stage}_left_for_later.tsv.gz"

        stage_reports: dict[str, dict] = {}
        extra_owners_from_earlier_slice: dict[bytes, str] = {}

        with open(self.spool_path, "rb") as spool_rd:
            for idx_slice, (st_name, slice_gids) in enumerate(stage_slices):
                fa_names = fasta_names_fn(st_name)
                sf = c78.StageFiles(st_name, Path(meta_out), Path(fasta_out), fa_names, self.work_dir / f"sf_{st_name}")
                if self.pool is not None:
                    for w in sf.fh.values():
                        if hasattr(w, "fh"):
                            w.fh.close()
                        else:
                            w.close()
                    sf.fh = {
                        k: (ParallelBgzfWriter(p, self.pool) if p.name.endswith(".gz") else open(p, "wb", buffering=1 << 22))
                        for k, p in sf.partial.items()
                    }
                try:
                    eff_owners = {**extra_owners_from_earlier_slice, **prior_owners}
                    listing = make_inputs.Listing()
                    genomes_out: list[dict] = []
                    gc_rows: list[tuple] = []
                    status_rows: list[tuple] = []
                    repeated: list[tuple] = []
                    shared: list[tuple] = []
                    held_later: list[tuple] = []
                    first_of: dict[bytes, str] = {}
                    contig_len: dict[bytes, int] = {}
                    by_subcohort: Counter[str] = Counter()
                    by_kind: Counter[str] = Counter()
                    status_counts: Counter[str] = Counter()
                    used_cats: set[str] = set()
                    ordinal = 0
                    spool_read_since_fadvise = 0

                    with open(sf.tmp / "records.tsv", "w", encoding="utf-8", buffering=1 << 20) as rec_fh:
                        rec_fh.write("\t".join(RECORDS_HEAD) + "\n")
                        for g in slice_gids:
                            info = self.ginfo[g]
                            cat = info["category"]
                            used_cats.add(cat)
                            raw, lens = self.contigs[g]
                            uids = [raw[i : i + 16] for i in range(0, len(raw), 16)]
                            code = resolved_codes[g]
                            tot_bp_g = int(sum(lens))

                            off, blen = self.spool_index[g]
                            spool_rd.seek(off)
                            rem = blen
                            while rem > 0:
                                chunk = spool_rd.read(min(1 << 20, rem))
                                if not chunk:
                                    raise Refused(f"{st_name}: unexpected EOF reading spool for {g}")
                                sf.fh[cat].write(chunk)
                                rem -= len(chunk)
                            spool_read_since_fadvise += blen
                            if spool_read_since_fadvise >= self.FADVISE_STEP:
                                _drop_cache(spool_rd.fileno())
                                spool_read_since_fadvise = 0

                            if info["kind"] == "prokaryote":
                                gc = self.gc_results[g]
                                gc_rows.append((
                                    g, st_name, info["taxonomy"], tot_bp_g, len(lens), info["quality"], code,
                                    gc["reason"], str(gc["tested_alt"]).lower(),
                                    c58._fmt_opt(gc["cd_11"]), c58._fmt_opt(gc["mean_orf_11"]), c58._fmt_opt(gc["n_genes_11"]),
                                    c58._fmt_opt(gc["cd_25"]), c58._fmt_opt(gc["mean_orf_25"]), c58._fmt_opt(gc["n_genes_25"]),
                                    c58._fmt_opt(gc["cd_4"]), c58._fmt_opt(gc["mean_orf_4"]), c58._fmt_opt(gc["n_genes_4"]),
                                    c58._fmt_opt(gc["tga_per_kb"]),
                                ))

                            acc = info["accession"]
                            x = look_map.get(r232_index.nover(acc)) if acc else None
                            st_lbl = _r232_label(x, bool(acc))
                            status_counts[st_lbl] += 1
                            status_rows.append((
                                g, info["subcohort"], info["kind"], info["quality"], acc, st_lbl,
                                "yes" if (x and x["in_gtdb_r232"]) else ("no" if acc else ""),
                                str(x["is_representative"]) if (x and x["in_gtdb_r232"]) else "",
                                (x["representative"] or "") if x else "",
                                (x["species"] or "") if x else "",
                                "yes" if (x and x["in_globdb_r232"]) else ("no" if acc else ""),
                                (x["globdb_r232_id"] or "") if x else "",
                                info["taxonomy"], info["completeness"], info["contamination"],
                                len(lens), tot_bp_g,
                            ))

                            circ_set = set(info["circular_uids"])
                            sub_s = info["subcohort"]
                            kind_s = info["kind"]
                            qual_s = info["quality"]
                            for k, (cu, n) in enumerate(zip(uids, lens)):
                                own = eff_owners.get(cu, "")
                                lat = "" if own else later_map.get(cu, "")
                                cu_hex = cu.hex()
                                is_c_s = "true" if cu_hex in circ_set else "false"
                                rec_fh.write(
                                    f"{ordinal}\t{sub_s}\t{g}\t{k}\t{cu_hex}\t{n}\t"
                                    f"{kind_s}\t{qual_s}\t{code}\t{is_c_s}\t{own}\t{lat}\n"
                                )
                                if own:
                                    shared.append((ordinal, g, k, cu_hex, n, own))
                                elif lat:
                                    held_later.append((ordinal, g, k, cu_hex, n, lat))
                                contig_len.setdefault(cu, n)
                                ordinal += 1

                            e = listing.add(uids, code, info["kind"], info["quality"])
                            if e is None:
                                repeated.append((ordinal - len(uids), g, genome_uids[g].hex(), first_of[genome_uids[g]]))
                                continue
                            e["circular"] = list(info["circular_uids"])
                            genomes_out.append(e)
                            first_of[genome_uids[g]] = g
                            by_subcohort[info["subcohort"]] += 1
                            by_kind[info["kind"]] += 1

                    _drop_cache(spool_rd.fileno())
                    sf.close()
                    slice_left = self.left_out if idx_slice == 0 else []
                    slice_skip_mem = self.skipped_members if idx_slice == 0 else []
                    slice_skip_rec = self.skipped_records if idx_slice == 0 else []
                    slice_gid_set = set(slice_gids)
                    slice_trims = [t for t in self.trims if t[1] in slice_gid_set]

                    make_inputs._write_tsv(sf.tmp / "genetic_codes.tsv", c58.GC_HEAD, gc_rows)
                    make_inputs._write_tsv(sf.tmp / "r232_status.tsv", STATUS_HEAD, status_rows)
                    make_inputs._write_tsv(sf.tmp / "left_out.tsv", LEFT_HEAD, slice_left)
                    make_inputs._write_tsv(sf.tmp / "skipped_members.tsv", SKIP_MEM_HEAD, slice_skip_mem)
                    make_inputs._write_tsv(sf.tmp / "skipped_records.tsv", SKIP_REC_HEAD, slice_skip_rec)
                    make_inputs._write_tsv(sf.tmp / "trims.tsv", c62.TRIM_HEAD, slice_trims)
                    make_inputs._write_tsv(sf.tmp / "repeated_records.tsv", ["ordinal", "genome", "genome_uid", "first_genome"], repeated)
                    make_inputs._write_tsv(
                        sf.tmp / "shared_records.tsv",
                        ["ordinal", "genome", "record_ordinal", "contig_uid", "length", "owner_stage"],
                        shared,
                    )
                    make_inputs._write_tsv(
                        sf.tmp / "later_records.tsv",
                        ["ordinal", "genome", "record_ordinal", "contig_uid", "length", "holder"],
                        held_later,
                    )
                    (sf.tmp / "genomes.json").write_text(json.dumps(genomes_out))
                    extra_stor_cands: list[str] = []
                    if idx_slice == 0 and merged_deferred:
                        _write_deterministic_tsv_gz(sf.tmp / deferred_filename, DEFERRED_HEAD, merged_deferred)
                        extra_stor_cands.append(deferred_filename)

                    used_ordered = [k for k in fa_names if k in used_cats]
                    _write_objects_json(sf, used_ordered, source_meta_fn(st_name), Path(inputs_home))
                    sha_map, byte_map, locations = _commit_with_stor_floor(sf, used_ordered, extra_stor_cands)

                    held_c: Counter[str] = Counter()
                    held_b: Counter[str] = Counter()
                    lat_c: Counter[str] = Counter()
                    lat_b: Counter[str] = Counter()
                    for cu, n in contig_len.items():
                        if cu in eff_owners:
                            held_c[eff_owners[cu]] += 1
                            held_b[eff_owners[cu]] += n
                        elif cu in later_map:
                            lat_c[later_map[cu]] += 1
                            lat_b[later_map[cu]] += n

                    new_bp_slice = sum(n for cu, n in contig_len.items() if cu not in eff_owners)
                    if new_bp_slice > max_stage_new_bp:
                        raise Refused(
                            f"{st_name}: slice net-new bases {new_bp_slice} exceed max_stage_new_bp {max_stage_new_bp}"
                        )

                    for cu in contig_len:
                        if cu not in prior_owners and cu not in extra_owners_from_earlier_slice:
                            extra_owners_from_earlier_slice[cu] = st_name

                    prok_in_slice = [g for g in slice_gids if self.ginfo[g]["kind"] == "prokaryote"]
                    stage_reports[st_name] = {
                        "stage": st_name,
                        "genomes_input": len(slice_gids),
                        "genomes": len(genomes_out),
                        "genomes_repeated": len(repeated),
                        "circular_genomes": sum(1 for g in genomes_out if g["circular"]),
                        "by_kind": dict(sorted(by_kind.items())),
                        "genomes_by_subcohort": dict(sorted(by_subcohort.items())),
                        "genetic_codes": dict(sorted(Counter(str(resolved_codes[g]) for g in prok_in_slice).items())),
                        "genetic_codes_by_subcohort": {
                            sub: dict(sorted(Counter(
                                str(resolved_codes[g]) for g in prok_in_slice if self.ginfo[g]["subcohort"] == sub
                            ).items()))
                            for sub in sorted({self.ginfo[g]["subcohort"] for g in prok_in_slice})
                        },
                        "r232_status": dict(sorted(status_counts.items())),
                        "left_out": len(slice_left),
                        "left_out_by_reason": dict(sorted(Counter(x[4] for x in slice_left).items())),
                        "left_for_later_rows": len(merged_deferred) if idx_slice == 0 else 0,
                        "left_for_later_bases": sum(int(r[6]) for r in merged_deferred) if idx_slice == 0 else 0,
                        "left_for_later_by_subcohort": (
                            dict(sorted(Counter(str(r[0]) for r in merged_deferred).items()))
                            if idx_slice == 0 and merged_deferred
                            else {}
                        ),
                        "skipped_members": len(slice_skip_mem),
                        "skipped_records": len(slice_skip_rec),
                        "trims": len(slice_trims),
                        "contigs_total": sum(len(self.contigs[g][1]) for g in slice_gids),
                        "contigs_distinct": len(contig_len),
                        "bases_distinct": sum(contig_len.values()),
                        "held_by": dict(sorted(held_c.items())),
                        "held_bases_by": dict(sorted(held_b.items())),
                        "later_held_by": dict(sorted(lat_c.items())),
                        "later_held_bases_by": dict(sorted(lat_b.items())),
                        "contigs_new": sum(1 for cu in contig_len if cu not in eff_owners),
                        "bases_new": new_bp_slice,
                        "fasta_files": [fa_names[k] for k in used_ordered],
                        "sha256": sha_map,
                        "bytes": byte_map,
                        "locations": locations,
                        **{"listing_" + k: v for k, v in listing.report().items()},
                    }
                except BaseException:
                    sf.abort()
                    raise

        return {
            "stages_written": [st for st, _ in stage_slices],
            "total_genomes_input": len(kept_all),
            "total_contigs_distinct": own_all["contigs_distinct"],
            "total_bases_distinct": own_all["bases_distinct"],
            "total_bases_new": total_new_bp,
            "code_conflicts": len(code_conflicts),
            "skipped_realm_conflicts": len(self.skipped_records),
            "dtr_classes": dict(sorted(self.dtr_classes.items())),
            "stages": stage_reports,
        }


def _ingest_archive_prok_members(
    sp: _CohortSpooler,
    sub: str,
    cat: str | object,
    archive_path: Path,
    *,
    meta_map: dict[str, dict] | None = None,
    default_qual: str = "mag_mq",
    force_alt_code: bool = False,
    skip_deferred_keys: set[str] | None = None,
    maca_nonrep_to_rep: dict[str, str] | None = None,
) -> None:
    meta_map = meta_map or {}
    mg = magic_format(archive_path)

    def _cat_for(mname: str, stem: str) -> str:
        return cat(mname, stem) if callable(cat) else str(cat)

    def _is_deferred(mname: str, stem: str) -> bool:
        if skip_deferred_keys is None:
            return False
        return (
            f"{sub}::{archive_path.name}:{mname}" in skip_deferred_keys
            or f"{sub}::{stem}" in skip_deferred_keys
        )

    def _defer_maca_member(mname: str, stem: str, rep_stem: str, stream, tax: str) -> None:
        lens: list[int] = []
        for _racc, _hdr, seq, _w in iter_fasta_fast(stream):
            if seq and not seq.translate(None, IUPAC_BYTES):
                lens.append(len(seq))
        sp.deferred_rows.append((
            sub,
            stem,
            f"{archive_path.name}:{mname}",
            rep_stem,
            ">=95.00",
            ">=50.00",
            sum(lens),
            len(lens),
            _calc_n50(lens),
            tax,
            "maca1_conspecific_strain_memberships_tsv",
        ))

    if mg == "zip":
        with zipfile.ZipFile(archive_path) as zf:
            for info in sorted(zf.infolist(), key=lambda x: (x.filename, x.CRC)):
                if info.is_dir():
                    continue
                if _is_macosx_meta(info.filename):
                    sp.skipped_members.append((sub, f"{archive_path.name}:{info.filename}", info.file_size, "", "macosx"))
                    continue
                if not _looks_dna_fasta(info.filename):
                    sp.skipped_members.append((sub, f"{archive_path.name}:{info.filename}", info.file_size, "", "not_dna_fasta"))
                    continue
                stem = _stem_clean(info.filename)
                if _is_deferred(info.filename, stem):
                    continue
                mrow = meta_map.get(stem) or meta_map.get(os.path.basename(info.filename)) or {}
                with zf.open(info) as raw, _open_member_magic(raw) as stream:
                    if maca_nonrep_to_rep and stem in maca_nonrep_to_rep:
                        _defer_maca_member(info.filename, stem, maca_nonrep_to_rep[stem], stream, mrow.get("taxonomy", ""))
                        continue
                    sp.ingest_prok_stream(
                        sub, _cat_for(info.filename, stem), stem, f"{archive_path.name}:{info.filename}", stream,
                        tax=mrow.get("taxonomy", ""),
                        comp=mrow.get("completeness", ""),
                        cont=mrow.get("contamination", ""),
                        accession=mrow.get("accession", ""),
                        default_qual=default_qual,
                        force_alt_code=force_alt_code,
                    )
    elif _is_tar_container(archive_path, mg):
        with tarfile.open(archive_path, "r|*") as tf:
            for m in tf:
                if m.isdir():
                    continue
                if _is_macosx_meta(m.name):
                    sp.skipped_members.append((sub, f"{archive_path.name}:{m.name}", m.size, "", "macosx"))
                    continue
                if not m.isfile() or not _looks_dna_fasta(m.name):
                    sp.skipped_members.append((sub, f"{archive_path.name}:{m.name}", m.size, "", "not_dna_fasta"))
                    continue
                stem = _stem_clean(m.name)
                if _is_deferred(m.name, stem):
                    continue
                ef = tf.extractfile(m)
                assert ef is not None
                mrow = meta_map.get(stem) or meta_map.get(os.path.basename(m.name)) or {}
                with _open_member_magic(ef) as stream:
                    if maca_nonrep_to_rep and stem in maca_nonrep_to_rep:
                        _defer_maca_member(m.name, stem, maca_nonrep_to_rep[stem], stream, mrow.get("taxonomy", ""))
                        continue
                    sp.ingest_prok_stream(
                        sub, _cat_for(m.name, stem), stem, f"{archive_path.name}:{m.name}", stream,
                        tax=mrow.get("taxonomy", ""),
                        comp=mrow.get("completeness", ""),
                        cont=mrow.get("contamination", ""),
                        accession=mrow.get("accession", ""),
                        default_qual=default_qual,
                        force_alt_code=force_alt_code,
                    )
    elif _looks_dna_fasta(archive_path.name) or mg in ("gzip", "bzip2", "xz", "fasta"):
        stem = _stem_clean(archive_path.name)
        if _is_deferred(archive_path.name, stem):
            return
        mrow = meta_map.get(stem) or meta_map.get(archive_path.name) or {}
        with _open_file_stream(archive_path) as stream:
            sp.ingest_prok_stream(
                sub, _cat_for(archive_path.name, stem), stem, archive_path.name, stream,
                tax=mrow.get("taxonomy", ""),
                comp=mrow.get("completeness", ""),
                cont=mrow.get("contamination", ""),
                accession=mrow.get("accession", ""),
                default_qual=default_qual,
                force_alt_code=force_alt_code,
            )
    else:
        sp.skipped_members.append((sub, archive_path.name, archive_path.stat().st_size, "", "not_dna_archive_or_fasta"))


def _ingest_ncbi_subcohort(
    sp: _CohortSpooler,
    sub: str,
    cat: str,
    roots: list[Path],
    *,
    force_alt_code: bool = False,
) -> None:
    manifest = read_ncbi_manifests(roots)
    asm_files: dict[str, Path] = {}
    for d in roots:
        d = Path(d)
        for cand_dir in (d, d / "assemblies"):
            if not cand_dir.is_dir():
                continue
            for p in sorted(cand_dir.iterdir()):
                if not p.is_file() or p.name.startswith(".") or p.name in ("SHA256SUMS", "SOURCE_URLS.tsv"):
                    continue
                if p.name.startswith("MANIFEST_") and p.name.endswith(".tsv"):
                    continue
                if _looks_dna_fasta(p.name):
                    asm_files.setdefault(p.name, p)
                else:
                    sp.skipped_members.append((sub, p.name, p.stat().st_size, "", "not_dna_fasta"))

    matched_files: set[str] = set()
    for acc in sorted(manifest):
        mrow = manifest[acc]
        cands = [fn for fn in sorted(asm_files) if fn.startswith(acc)]
        if not cands:
            raise Refused(f"{sub}: manifest accession {acc} missing FASTA in {roots}")
        fn = cands[0]
        matched_files.add(fn)
        p = asm_files[fn]
        with _open_file_stream(p) as stream:
            sp.ingest_prok_stream(
                sub, cat, acc, p.name, stream,
                tax=mrow.get("organism_name", ""),
                assembly_level=mrow.get("assembly_level", ""),
                accession=acc,
                default_qual="scaffold",
                force_alt_code=force_alt_code,
            )

    for fn in sorted(set(asm_files) - matched_files):
        p = asm_files[fn]
        stem = _stem_clean(fn)
        m_acc = ACC_GCA_RE.search(fn)
        acc = m_acc.group(0) if m_acc else ""
        with _open_file_stream(p) as stream:
            sp.ingest_prok_stream(
                sub, cat, acc or stem, p.name, stream,
                accession=acc,
                default_qual="scaffold",
                force_alt_code=force_alt_code,
            )


# ==================================================================================================================
# 5. Stage HOLOB1 (`11` non-human wildlife/insect/gut holobiont cohorts)
# ==================================================================================================================


def _holob1_fasta_names(st_name: str) -> dict[str, str]:
    return {"open": f"{st_name.lower()}_genomes.fna.gz"}


def _holob1_source_meta(retrieved_at: str):
    def _fn(_st_name: str) -> dict[str, dict]:
        return {
            "open": {
                "source_name": "tower_holob1",
                "source_release": (
                    "Earth Hologenome Initiative R1 MAGs (zenodo:16757580), Wildlife Ruminant Gut Microbiome isolates & MAGs "
                    "(figshare:53538428/53589167), Marsupial gut MAGs (INSDC PRJEB89408), Termite gut & miniature symbiont "
                    "MAGs (INSDC PRJNA560329/PRJNA732531), Macaque gut MAGs (zenodo:21563086), Wild boar gut SGBs "
                    "(zenodo:17935607), AWI-Gen 2 African gut MAGs & phages (zenodo:14929430), Red panda gut MAGs "
                    "(figshare:69686319), Feline felMGDB isolates (figshare:63040780), HiBC gut isolates & plasmids "
                    "(zenodo:12180083/12187897), and Great tit gut MAGs (zenodo:13643296); staged by "
                    "c91_holob1_symplnt1_inputs.py (DEC-60, DEC-65, DEC-69, DEC-80 (3), DEC-84 (2), DEC-88)"
                ),
                "license": "cc-zero / CC BY 4.0 / cc-by-4.0 / INSDC (confirmed in sources.yaml; DEC-80 (3))",
                "redistributable": True,
                "retrieved_at": retrieved_at,
            }
        }

    return _fn


def stage_holob1(
    dirs: dict[str, Path | list[Path]],
    index_dir: Path,
    meta_out: Path,
    fasta_out: Path,
    *,
    root: Path | None,
    root_stages: Iterable[str],
    owner_inputs: dict[str, Path],
    later_inputs: dict[str, Path],
    unrelayed_entries: Sequence[tuple[str, int, str, str]] = (),
    derep_json: Path | None = None,
    derep_deferred_tsv_gz: Path | None = None,
    inputs_home: Path = Path("/tmp/if2453/s2/inputs"),
    max_stage_new_bp: int = DEFAULT_MAX_STAGE_NEW_BP,
    retrieved_at: str = HOLOB1_RETRIEVED_AT,
    work: Path | None = None,
    threads: int = 2,
    memory_limit: str = "4GB",
    workers: int = 1,
) -> dict:
    index_dir = Path(index_dir)
    if not (index_dir / "gtdb_r232.parquet").is_file() or not (index_dir / "globdb_r232.parquet").is_file():
        raise Refused(f"{index_dir} is not card C-74's index (missing gtdb_r232.parquet or globdb_r232.parquet)")

    norm_dirs: dict[str, list[Path]] = {}
    for sub in HOLOB1_SUBCOHORTS:
        if sub not in dirs:
            raise Refused(f"HOLOB1: missing directory mapping for {sub}")
        v = dirs[sub]
        norm_dirs[sub] = [Path(x) for x in v] if isinstance(v, (list, tuple)) else [Path(v)]

    skip_deferred = _load_deferred_keys(derep_json)
    work_dir = Path(work) if work is not None else Path(meta_out) / "_holob1_work"
    own_work = work is None
    sp = _CohortSpooler(HOLOB1, work_dir, workers=workers, unrelayed_entries=unrelayed_entries)
    try:
        deferred_phage_archives: list[tuple[str, Path]] = []
        deferred_plasmid_zips: list[tuple[str, Path]] = []

        # 1. EHI1 (species-dereplicated via skani >= 95% when derep_json provided; non-reps in HOLOB1_left_for_later.tsv.gz)
        ehi_zip = _find_in_dirs(norm_dirs["EHI1"], "EHI_data_release_1-1.0.3.zip")
        ehi_meta = read_ehi_zip_metadata(ehi_zip)
        for p in _all_files_in_dirs(norm_dirs["EHI1"]):
            if p.name == "EHI_data_release_1-1.0.3.zip" or p.name.lower() == "readme":
                sp.skipped_members.append(("EHI1", p.name, p.stat().st_size, "", "metadata_archive_or_readme"))
                continue
            _ingest_archive_prok_members(
                sp, "EHI1", "open", p, meta_map=ehi_meta, default_qual="mag_mq", skip_deferred_keys=skip_deferred
            )

        # 2. WRGM1 (`wgs.tar.gz` isolates always kept; `metagenome.gz` MAGs species-dereplicated when derep_json provided)
        for p in _all_files_in_dirs(norm_dirs["WRGM1"]):
            is_wgs = "wgs" in p.name.lower()
            def_q = "scaffold" if is_wgs else "mag_mq"
            _ingest_archive_prok_members(
                sp, "WRGM1", "open", p, default_qual=def_q,
                skip_deferred_keys=None if is_wgs else skip_deferred,
            )

        # 3. MARSUPIAL1
        _ingest_ncbi_subcohort(sp, "MARSUPIAL1", "open", norm_dirs["MARSUPIAL1"], force_alt_code=False)

        # 4. TERMITE1 (miniature termite & CPR symbionts -> force_alt_code=True, all < 5 kb contigs kept whole)
        _ingest_ncbi_subcohort(sp, "TERMITE1", "open", norm_dirs["TERMITE1"], force_alt_code=True)

        # 5. MACA1 (`all.MAGs/memberships.tsv`: 2,073 species reps staged, 1,199 conspecific strains -> HOLOB1_left_for_later.tsv.gz)
        for p in _all_files_in_dirs(norm_dirs["MACA1"]):
            maca_nonrep, maca_tax = read_maca1_tar_metadata(p)
            _ingest_archive_prok_members(
                sp, "MACA1", "open", p, meta_map=maca_tax, default_qual="mag_mq",
                maca_nonrep_to_rep=maca_nonrep,
            )

        # 6. WILDBOAR1
        boar_meta = read_mag_xlsx(_find_in_dirs(norm_dirs["WILDBOAR1"], "Metadata_wbfm.xlsx"))
        for p in _all_files_in_dirs(norm_dirs["WILDBOAR1"]):
            if p.suffix.lower() == ".xlsx":
                sp.skipped_members.append(("WILDBOAR1", p.name, p.stat().st_size, "", "metadata_table_not_fasta"))
                continue
            _ingest_archive_prok_members(sp, "WILDBOAR1", "open", p, meta_map=boar_meta, default_qual="mag_mq")

        # 7. AWIGEN2_AFR (prokaryote MAGs in Pass 1; representative_phages.tar.gz deferred to Pass 2)
        awi_tsv = _find_in_dirs(norm_dirs["AWIGEN2_AFR"], "MAGs_metadata.tsv")
        awi_meta: dict[str, dict] = {}
        if awi_tsv is not None:
            with open(awi_tsv, encoding="utf-8", errors="replace", newline="") as fh:
                awi_meta = read_mag_tsv_stream(fh)
        for p in _all_files_in_dirs(norm_dirs["AWIGEN2_AFR"]):
            low = p.name.lower()
            if "phage_table" in low or low.endswith((".tsv", ".txt", ".xlsx")):
                sp.skipped_members.append(("AWIGEN2_AFR", p.name, p.stat().st_size, "", "metadata_table_not_fasta"))
                continue
            if "phage" in low:
                deferred_phage_archives.append(("AWIGEN2_AFR", p))
                continue
            _ingest_archive_prok_members(sp, "AWIGEN2_AFR", "open", p, meta_map=awi_meta, default_qual="mag_mq")

        # 8. RPGUTDB
        rp_meta: dict[str, dict] = {}
        rp_txt = _find_in_dirs(norm_dirs["RPGUTDB"], "05_genome_MAGs_analysis.txt")
        if rp_txt is not None:
            with open(rp_txt, encoding="utf-8", errors="replace", newline="") as fh:
                rp_meta = read_mag_tsv_stream(fh)
        for p in _all_files_in_dirs(norm_dirs["RPGUTDB"]):
            if p.suffix.lower() in (".txt", ".tsv", ".xlsx"):
                sp.skipped_members.append(("RPGUTDB", p.name, p.stat().st_size, "", "metadata_table_not_fasta"))
                continue
            _ingest_archive_prok_members(sp, "RPGUTDB", "open", p, meta_map=rp_meta, default_qual="mag_mq")

        # 9. FELMGDB_CULT
        for p in _all_files_in_dirs(norm_dirs["FELMGDB_CULT"]):
            _ingest_archive_prok_members(sp, "FELMGDB_CULT", "open", p, default_qual="scaffold")

        # 10. HIBC (combined genomes in Pass 1; standalone plasmid zip deferred to Pass 2)
        for p in _all_files_in_dirs(norm_dirs["HIBC"]):
            if "plasmid" in p.name.lower():
                deferred_plasmid_zips.append(("HIBC", p))
                continue
            _ingest_archive_prok_members(sp, "HIBC", "open", p, default_qual="scaffold")

        # 11. MBGG_TIT
        tit_meta = read_mag_xlsx(_find_in_dirs(norm_dirs["MBGG_TIT"], "MAGs_catalogue_v1.0.0.xlsx"))
        for p in _all_files_in_dirs(norm_dirs["MBGG_TIT"]):
            if p.suffix.lower() == ".xlsx":
                sp.skipped_members.append(("MBGG_TIT", p.name, p.stat().st_size, "", "metadata_table_not_fasta"))
                continue
            _ingest_archive_prok_members(sp, "MBGG_TIT", "open", p, meta_map=tit_meta, default_qual="mag_mq")

        # Pass 2A: AWIGEN2_AFR phages (`kind="virus"`, DEC-65 DTR trim, realm-conflict checked against `prok_uids`)
        for sub, p in deferred_phage_archives:
            mg = magic_format(p)
            if _is_tar_container(p, mg):
                dna_members_seen = 0
                buffered_members: list[tuple[str, list[tuple[str, str, bytes, int]]]] = []
                with tarfile.open(p, "r|*") as tf:
                    for m in tf:
                        if m.isdir():
                            continue
                        if _is_macosx_meta(m.name) or not m.isfile() or not _looks_dna_fasta(m.name):
                            sp.skipped_members.append((sub, f"{p.name}:{m.name}", m.size, "", "not_dna_fasta"))
                            continue
                        ef = tf.extractfile(m)
                        assert ef is not None
                        with _open_member_magic(ef) as stream:
                            recs = list(iter_fasta_fast(stream))
                        dna_members_seen += 1
                        if dna_members_seen == 1 and len(recs) > 1:
                            buffered_members.append((m.name, recs))
                            continue
                        if buffered_members:
                            for bm_name, bm_recs in buffered_members:
                                sp.ingest_nonprok_records(
                                    sub, "open", _stem_clean(bm_name), f"{p.name}:{bm_name}", "virus",
                                    [(h, s, w) for _, h, s, w in bm_recs],
                                    apply_dec65=True, flagged_circular=True,
                                )
                            buffered_members.clear()
                        sp.ingest_nonprok_records(
                            sub, "open", _stem_clean(m.name), f"{p.name}:{m.name}", "virus",
                            [(h, s, w) for _, h, s, w in recs],
                            apply_dec65=True, flagged_circular=True,
                        )
                if buffered_members:
                    # Single combined multi-FASTA inside tar -> 1 viral genome per FASTA record
                    bm_name, bm_recs = buffered_members[0]
                    for racc, hdr, seq, width in bm_recs:
                        sp.ingest_nonprok_records(
                            sub, "open", racc or _stem_clean(bm_name), f"{p.name}:{bm_name}", "virus",
                            [(hdr, seq, width)],
                            apply_dec65=True, flagged_circular=True,
                        )
            else:
                with _open_file_stream(p) as stream:
                    for racc, hdr, seq, width in iter_fasta_fast(stream):
                        sp.ingest_nonprok_records(
                            sub, "open", racc, p.name, "virus", [(hdr, seq, width)],
                            apply_dec65=True, flagged_circular=True,
                        )

        # Pass 2B: HIBC plasmids (`kind="plasmid"`, skipping any plasmid already included in `*.combined.fa.gz`)
        for sub, p in deferred_plasmid_zips:
            with zipfile.ZipFile(p) as zf:
                for info in sorted(zf.infolist(), key=lambda x: (x.filename, x.CRC)):
                    if info.is_dir():
                        continue
                    if _is_macosx_meta(info.filename) or not _looks_dna_fasta(info.filename):
                        sp.skipped_members.append((sub, f"{p.name}:{info.filename}", info.file_size, "", "not_dna_fasta"))
                        continue
                    stem = _stem_clean(info.filename)
                    with zf.open(info) as raw, _open_member_magic(raw) as stream:
                        for racc, hdr, seq, width in iter_fasta_fast(stream):
                            cand = f"{stem}_{racc}" if racc and not racc.startswith(stem) else (racc or stem)
                            sp.ingest_nonprok_records(
                                sub, "open", cand, f"{p.name}:{info.filename}", "plasmid",
                                [(hdr, seq, width)],
                                apply_dec65=True, flagged_circular=False,
                            )

        return sp.finalize(
            index_dir=index_dir,
            meta_out=Path(meta_out),
            fasta_out=Path(fasta_out),
            fasta_names_fn=_holob1_fasta_names,
            source_meta_fn=_holob1_source_meta(retrieved_at),
            root=root,
            root_stages=root_stages,
            owner_inputs=owner_inputs,
            later_inputs=later_inputs,
            inputs_home=Path(inputs_home),
            max_stage_new_bp=max_stage_new_bp,
            threads=threads,
            memory_limit=memory_limit,
            external_deferred_tsv_gz=derep_deferred_tsv_gz,
        )
    finally:
        sp.close_pool()
        sp.spool_path.unlink(missing_ok=True)
        shutil.rmtree(work_dir / "u_parts", ignore_errors=True)
        if own_work:
            shutil.rmtree(work_dir, ignore_errors=True)


# ==================================================================================================================
# 6. Stage SYMPLNT1 (`7` plant, rhizosphere, fermentation, and invertebrate/protist/fungal symbiont cohorts)
# ==================================================================================================================


def _symplnt1_fasta_names(st_name: str) -> dict[str, str]:
    low = st_name.lower()
    return {
        "crbc_iso": f"{low}_crbc_iso.fna.gz",
        "sym3_jgi": f"{low}_sym3_jgi.fna.gz",
        "open": f"{low}_open.fna.gz",
    }


def _sym3_category(_mname: str, stem: str) -> str:
    return "sym3_jgi" if stem.upper().startswith("IMG") else "open"


def _symplnt1_source_meta(retrieved_crbc: str, retrieved_open: str, retrieved_sym3: str = SYMPLNT1_RETRIEVED_SYM3):
    def _fn(_st_name: str) -> dict[str, dict]:
        return {
            "crbc_iso": {
                "source_name": "tower_crbc_iso",
                "source_release": (
                    "Crop Root Bacterial and Viral Genome Collection (`CRBC_genome.tar.gz` bacterial isolates as "
                    "kind='prokaryote' and `CRVC_genome.fna.gz` root phage vOTUs as kind='virus', zenodo:14091751); "
                    "staged by c91_holob1_symplnt1_inputs.py (DEC-65, DEC-80 (2)-(3), DEC-88)"
                ),
                "license": (
                    "cc-by-4.0 as listed in tower job list (sources.yaml tower_crbc_iso: no provider record of the "
                    "licence was kept; DEC-80 (2)-(3))"
                ),
                "redistributable": False,
                "retrieved_at": retrieved_crbc,
            },
            "sym3_jgi": {
                "source_name": "tower_sym3_jgi_img",
                "source_release": (
                    "Marine/invertebrate Symbiont Genomes Catalog R1 JGI IMG-derived `IMGM*`/`IMG*` bins "
                    "(zenodo:20399072); staged by c91_holob1_symplnt1_inputs.py (DEC-60, DEC-69, DEC-80 (2)-(3), DEC-88)"
                ),
                "license": (
                    "CC BY 4.0 on Zenodo wrapper; JGI IMG/M constituent bins unverified under JGI Data Utilization "
                    "Policy (DEC-80 (2)-(3))"
                ),
                "redistributable": False,
                "retrieved_at": retrieved_sym3,
            },
            "open": {
                "source_name": "tower_symplnt1_open",
                "source_release": (
                    "Darwin Tree of Life cobiont assemblies (INSDC PRJEB43743), Marine/invertebrate Symbiont Genomes "
                    "Catalog R1 INSDC `GCA_*/GCF_*` genomes (zenodo:20399072), curated Food Metagenomic Database "
                    "species-dereplicated prokaryotic MAGs (zenodo:13285428), Phyllosphere bacterial MAGs "
                    "(INSDC PRJEB93989), Mucorales endofungal bacterial symbionts (zenodo:18216013), and Candidatus "
                    "Azoamicus miniature ciliate endosymbionts (INSDC PRJNA1073475); staged by "
                    "c91_holob1_symplnt1_inputs.py (DEC-60, DEC-69, DEC-80 (3), DEC-84 (2), DEC-88)"
                ),
                "license": "CC BY 4.0 / cc-by-4.0 / INSDC (confirmed in sources.yaml; DEC-80 (3))",
                "redistributable": True,
                "retrieved_at": retrieved_open,
            },
        }

    return _fn


def stage_symplnt1(
    dirs: dict[str, Path | list[Path]],
    index_dir: Path,
    meta_out: Path,
    fasta_out: Path,
    *,
    root: Path | None,
    root_stages: Iterable[str],
    owner_inputs: dict[str, Path],
    later_inputs: dict[str, Path],
    unrelayed_entries: Sequence[tuple[str, int, str, str]] = (),
    derep_json: Path | None = None,
    derep_deferred_tsv_gz: Path | None = None,
    inputs_home: Path = Path("/tmp/if2453/s2/inputs"),
    max_stage_new_bp: int = DEFAULT_MAX_STAGE_NEW_BP,
    retrieved_crbc: str = SYMPLNT1_RETRIEVED_CRBC,
    retrieved_open: str = SYMPLNT1_RETRIEVED_OPEN,
    retrieved_sym3: str = SYMPLNT1_RETRIEVED_SYM3,
    work: Path | None = None,
    threads: int = 2,
    memory_limit: str = "4GB",
    workers: int = 1,
) -> dict:
    index_dir = Path(index_dir)
    if not (index_dir / "gtdb_r232.parquet").is_file() or not (index_dir / "globdb_r232.parquet").is_file():
        raise Refused(f"{index_dir} is not card C-74's index (missing gtdb_r232.parquet or globdb_r232.parquet)")

    norm_dirs: dict[str, list[Path]] = {}
    for sub in SYMPLNT1_SUBCOHORTS:
        if sub not in dirs:
            raise Refused(f"SYMPLNT1: missing directory mapping for {sub}")
        v = dirs[sub]
        norm_dirs[sub] = [Path(x) for x in v] if isinstance(v, (list, tuple)) else [Path(v)]

    skip_deferred = _load_deferred_keys(derep_json)
    work_dir = Path(work) if work is not None else Path(meta_out) / "_symplnt1_work"
    own_work = work is None
    sp = _CohortSpooler(SYMPLNT1, work_dir, workers=workers, unrelayed_entries=unrelayed_entries)
    try:
        crvc_files: list[Path] = []

        # 1. CRBC_ISO (Pass 1: CRBC bacterial isolates -> prokaryote; defer CRVC phages to Pass 2)
        crbc_meta = read_mag_xlsx(_find_in_dirs(norm_dirs["CRBC_ISO"], "CRBC_metadata.xlsx"))
        for p in _all_files_in_dirs(norm_dirs["CRBC_ISO"]):
            low = p.name.lower()
            if low.endswith((".xlsx", ".tsv", ".txt")):
                sp.skipped_members.append(("CRBC_ISO", p.name, p.stat().st_size, "", "metadata_table_not_fasta"))
                continue
            if "crvc" in low:
                crvc_files.append(p)
                continue
            _ingest_archive_prok_members(sp, "CRBC_ISO", "crbc_iso", p, meta_map=crbc_meta, default_qual="scaffold")

        # 2. DTOL1 (prokaryotic cobionts; any eukaryotic host/fungal assembly excluded to left_out.tsv)
        _ingest_ncbi_subcohort(sp, "DTOL1", "open", norm_dirs["DTOL1"], force_alt_code=False)

        # 3. SYM3 (INSDC GCA_*/GCF_* -> open [redistributable: true]; JGI IMGM*/IMG* -> sym3_jgi [redistributable: false])
        for p in _all_files_in_dirs(norm_dirs["SYM3"]):
            _ingest_archive_prok_members(sp, "SYM3", _sym3_category, p, default_qual="mag_mq", force_alt_code=False)

        # 4. CFMD1 (fermented food prokaryotic species reps; skip cFMD_humann.tar.gz; exclude cFMD_mags_euk to C-60)
        for p in _all_files_in_dirs(norm_dirs["CFMD1"]):
            if "humann" in p.name.lower():
                sp.skipped_members.append((
                    "CFMD1", f"CFMD1/{p.name}", p.stat().st_size, ids.sha256_file(p).hex(),
                    "humann_functional_profiles_not_dna",
                ))
                continue
            _ingest_archive_prok_members(
                sp, "CFMD1", "open", p, default_qual="mag_mq", force_alt_code=False,
                skip_deferred_keys=skip_deferred,
            )

        # 5. PLNT1 (phyllosphere bacterial MAGs)
        _ingest_ncbi_subcohort(sp, "PLNT1", "open", norm_dirs["PLNT1"], force_alt_code=False)

        # 6. PROT_FUNG_SYM1 (endofungal Mycetohabitans bacterial contigs; keep < 5 kb contigs whole)
        for p in _all_files_in_dirs(norm_dirs["PROT_FUNG_SYM1"]):
            _ingest_archive_prok_members(sp, "PROT_FUNG_SYM1", "open", p, default_qual="contig", force_alt_code=True)

        # 7. AZOAMIC_SYM (miniature ciliate endosymbionts; keep < 5 kb contigs whole)
        _ingest_ncbi_subcohort(sp, "AZOAMIC_SYM", "open", norm_dirs["AZOAMIC_SYM"], force_alt_code=True)

        # Pass 2: CRBC_ISO root phages (`CRVC_genome.fna.gz` -> kind="virus", DEC-65 (1) DTR trim, realm guard)
        for p in crvc_files:
            with _open_file_stream(p) as stream:
                for racc, hdr, seq, width in iter_fasta_fast(stream):
                    sp.ingest_nonprok_records(
                        "CRBC_ISO", "crbc_iso", racc, p.name, "virus", [(hdr, seq, width)],
                        apply_dec65=True, flagged_circular=True,
                    )

        return sp.finalize(
            index_dir=index_dir,
            meta_out=Path(meta_out),
            fasta_out=Path(fasta_out),
            fasta_names_fn=_symplnt1_fasta_names,
            source_meta_fn=_symplnt1_source_meta(retrieved_crbc, retrieved_open, retrieved_sym3),
            root=root,
            root_stages=root_stages,
            owner_inputs=owner_inputs,
            later_inputs=later_inputs,
            inputs_home=Path(inputs_home),
            max_stage_new_bp=max_stage_new_bp,
            threads=threads,
            memory_limit=memory_limit,
            pin_b_categories={"crbc_iso", "sym3_jgi"},
            external_deferred_tsv_gz=derep_deferred_tsv_gz,
        )
    finally:
        sp.close_pool()
        sp.spool_path.unlink(missing_ok=True)
        shutil.rmtree(work_dir / "u_parts", ignore_errors=True)
        if own_work:
            shutil.rmtree(work_dir, ignore_errors=True)


# ==================================================================================================================
# 7. Bounded `skani` >= 96% ANI / >= 50% AF check (recorded, none cut per DEC-84 (2)) and `.conf` template helper
# ==================================================================================================================


def _first_genome_by_uid(meta: Path, fasta_paths: list[Path], keep: set[str] | None) -> dict[bytes, str]:
    """Map 16-byte `contig_uid` -> genome name from `records.tsv` (in `meta` or `fasta_paths[0].parent`) or `genomes.json`."""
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
) -> dict:
    """Record `skani` >= 96% ANI / >= 50% larger AF matches against reference stages without cutting (`DEC-84 (2)`)."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    work = Path(work_dir) if work_dir is not None else (out / "work")
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True, exist_ok=True)

    try:
        q_files = _split_genomes_fast(Path(meta), [Path(x) for x in fasta_paths], work / "Q", unlisted=[])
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
    inputs_home: Path = Path("/tmp/if2453/s2/inputs"),
) -> str:
    """Render a `stages/templates/<STAGE>.conf` file conforming to `stage_est.read_conf`."""
    lines: list[str] = [f"# {ln}" for ln in header_lines]
    lines.append("# PRE-BUILD TEMPLATE (promoted to stages/ when the r26.12.2 chain order is fixed).")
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
    lines.append("CRISPR=yes")
    after_str = after if isinstance(after, str) else ",".join(after)
    if after_str:
        lines.append(f"AFTER={after_str}")
    for h_st, cnt in sorted(held_by.items()):
        if cnt > 0:
            lines.append(f"EXPECT=held_by {h_st} {cnt} {note}")
    lines.append("# Whole contigs (DEC-60 (1): miniature endosymbionts, MAGs, isolates, phages, and plasmids stay whole).")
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
                   help="include all 10 prior r26.12.2 cohorts (O4..SEGC1B) in owner_inputs")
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


def _parse_refs(items: list[str]) -> dict[str, tuple[Path, list[Path], set[str] | None]]:
    out: dict[str, tuple[Path, list[Path], set[str] | None]] = {}
    for k, v in c81._pairs(items, "--ref").items():
        m, sep, fas = v.partition(":")
        if not sep or not m or not fas:
            raise Refused(f"--ref {k}={v}: expected NAME=META_DIR:FASTA[,FASTA]")
        out[k] = (Path(m), [Path(x) for x in fas.split(",") if x], None)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Card C-91: stage HOLOB1 and SYMPLNT1 cohorts")
    sub = ap.add_subparsers(dest="cmd", required=True)

    pc = sub.add_parser("census")
    pc.add_argument("paths", nargs="+", type=Path)
    pc.add_argument("--out", type=Path, default=None)

    pd = sub.add_parser("derep-mags")
    pd.add_argument("--arc", action="append", required=True, metavar="SUB=ARCHIVE_PATH")
    pd.add_argument("--ehi-zip", type=Path, default=None)
    pd.add_argument("--work", type=Path, required=True)
    pd.add_argument("--out-json", type=Path, required=True)
    pd.add_argument("--out-deferred", type=Path, required=True)
    pd.add_argument("--ani-min", type=float, default=95.0)
    pd.add_argument("--af-min", type=float, default=50.0)
    pd.add_argument("--threads", type=int, default=8)
    pd.add_argument("--batch-size", type=int, default=2500)

    ph = sub.add_parser("holob1-stage")
    ph.add_argument("--dir", action="append", default=[], metavar="SUB=DIR")
    ph.add_argument("--index-dir", type=Path, required=True)
    ph.add_argument("--meta-out", type=Path, required=True)
    ph.add_argument("--fasta-out", type=Path, required=True)
    ph.add_argument("--unrelayed", action="append", default=[], metavar="MEMBER:BYTES:SHA256:REASON")
    ph.add_argument("--derep-json", type=Path, default=None)
    ph.add_argument("--derep-deferred-tsv-gz", type=Path, default=None)
    ph.add_argument("--retrieved-at", default=HOLOB1_RETRIEVED_AT)
    _add_common_stage_args(ph)

    ps = sub.add_parser("symplnt1-stage")
    ps.add_argument("--dir", action="append", default=[], metavar="SUB=DIR")
    ps.add_argument("--index-dir", type=Path, required=True)
    ps.add_argument("--meta-out", type=Path, required=True)
    ps.add_argument("--fasta-out", type=Path, required=True)
    ps.add_argument("--unrelayed", action="append", default=[], metavar="MEMBER:BYTES:SHA256:REASON")
    ps.add_argument("--derep-json", type=Path, default=None)
    ps.add_argument("--derep-deferred-tsv-gz", type=Path, default=None)
    ps.add_argument("--retrieved-crbc", default=SYMPLNT1_RETRIEVED_CRBC)
    ps.add_argument("--retrieved-open", default=SYMPLNT1_RETRIEVED_OPEN)
    ps.add_argument("--retrieved-sym3", default=SYMPLNT1_RETRIEVED_SYM3)
    _add_common_stage_args(ps)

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
                a.out.write_text(txt + "\n")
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
            meta_by_sub: dict[str, dict[str, dict]] = {}
            if a.ehi_zip is not None:
                meta_by_sub["EHI1"] = read_ehi_zip_metadata(a.ehi_zip)
            rep = dereplicate_mag_archives(
                arc_specs, a.work, a.out_json, a.out_deferred,
                meta_by_subcohort=meta_by_sub,
                ani_min=a.ani_min,
                af_min=a.af_min,
                threads=a.threads,
                batch_size=a.batch_size,
            )
            print(json.dumps(rep, indent=1, sort_keys=True))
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
                a.report_out.write_text(txt + "\n")
            print(txt)
            return 0

        root_stages, owners, later = _resolve_owners_and_later(a)
        dir_map = _parse_dir_map(a.dir)
        unrelayed = _parse_unrelayed(a.unrelayed)

        if a.cmd == "holob1-stage":
            rep = stage_holob1(
                dir_map, a.index_dir, a.meta_out, a.fasta_out,
                root=a.root, root_stages=root_stages, owner_inputs=owners, later_inputs=later,
                unrelayed_entries=unrelayed,
                derep_json=a.derep_json,
                derep_deferred_tsv_gz=a.derep_deferred_tsv_gz,
                inputs_home=a.inputs_home,
                max_stage_new_bp=a.max_stage_new_bp,
                retrieved_at=a.retrieved_at,
                work=a.work, threads=a.threads, memory_limit=a.memory_limit, workers=a.workers,
            )
        else:
            rep = stage_symplnt1(
                dir_map, a.index_dir, a.meta_out, a.fasta_out,
                root=a.root, root_stages=root_stages, owner_inputs=owners, later_inputs=later,
                unrelayed_entries=unrelayed,
                derep_json=a.derep_json,
                derep_deferred_tsv_gz=a.derep_deferred_tsv_gz,
                inputs_home=a.inputs_home,
                max_stage_new_bp=a.max_stage_new_bp,
                retrieved_crbc=a.retrieved_crbc,
                retrieved_open=a.retrieved_open,
                retrieved_sym3=a.retrieved_sym3,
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
            a.report_out.write_text(txt + "\n")
        print(txt)
        return 0 if ok else 1
    except Refused as exc:
        print(f"refused: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
