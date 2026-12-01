"""Card C-90 (DEC-59, DEC-60 (1), DEC-65, DEC-70, DEC-80, DEC-84 (2), DEC-88, DEC-95): stage tower-landed
long-read environmental/soil/marine (`LR3` / `LR3A`+`LR3B`) and wastewater (`LR4WW` / `LR4WWA`+`LR4WWB`[+`LR4WWC`])
cohorts on `wilkcomp02` for `r26.12.2`.

Subcommands:
    python c90_lr3_lr4ww_inputs.py census PATH [PATH ...] [--out JSON]
    python c90_lr3_lr4ww_inputs.py lr3-stage --dir SUB=DIR ... --emerge-novel-tsv TSV.GZ
        --index-dir DIR --meta-out DIR --fasta-out DIR [common options]
    python c90_lr3_lr4ww_inputs.py midas-reps --dir DIR ... --out-tsv TSV [--work DIR] [--threads 8]
    python c90_lr3_lr4ww_inputs.py lr2-containment --mfd-dir DIR ... --lr2-meta DIR --lr2-fasta FASTA ...
        [--midas-dir DIR ... --midas-reps-tsv TSV] --out-dir DIR [--threads 8]
    python c90_lr3_lr4ww_inputs.py lr4ww-stage --dir SUB=DIR ... --index-dir DIR
        --meta-out DIR --fasta-out DIR [--midas-reps-tsv TSV] [--containment-cuts-tsv TSV] [common options]
    python c90_lr3_lr4ww_inputs.py stage-ani META_DIR OUT_DIR --fasta FASTA ...
        [--whole NAME=META:FASTA[,FASTA]] [--by-genus NAME=META:FASTA[,FASTA]]
        [--taxonomy TSV] [--archaea FASTA:LIST] [--threads 8]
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
import math
import os
import re
import shutil
import subprocess
import sys
import tarfile
import warnings
import zipfile
from collections import Counter, defaultdict
from collections.abc import Iterable, Iterator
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

ROOT_STAGES: tuple[str, ...] = ("S1", "P1", "P2", "P3", "P4", "P5", "P6", "H1", "PL1", "C5", "V1", "G1", "SPX1")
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
R26_12_2_PRIOR_STAGES: tuple[str, ...] = ("O4", "GV2", "HROM1", "JGIUG1", "PROMGE1", "BBSAG1")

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
DEFAULT_R26_12_2_PRIOR_DIRS: dict[str, str] = {
    "O4": "/tmp/if2453/c86/meta/O4",
    "GV2": "/tmp/if2453/c86/meta/GV2",
    "HROM1": "/tmp/if2453/c86/meta/HROM1",
    "JGIUG1": "/tmp/if2453/c87/meta/JGIUG1",
    "PROMGE1": "/tmp/if2453/c89/meta/PROMGE1",
    "BBSAG1": "/tmp/if2453/c89/meta/BBSAG1",
}

STOR_MIN_BYTES = 64 * 1024 * 1024  # AGENTS.md §7.3: >= 67,108,864 B on /stor
DEFAULT_MAX_STAGE_NEW_BP = 40_000_000_000  # 40 Gbp net-new cap per stage
METAGENOME_MIN_CONTIG_BP = 5_000  # DEC-60 (1): >= 5 kb on unbinned metagenomes; MAGs/SAGs stay whole
TASKS_PER_CHILD = 500
PARQUET_FLUSH = 250_000
BLOCK_BYTES = 4 << 20
FADVISE_STEP = 64 << 20

IUPAC_BYTES = b"ACGTURYKMSWBDHVNacgturykmswbdhvn"
GAP_RE = re.compile(rb"[-.]")
PROTEIN_ONLY = set(b"EFILPQZJO*efilpqzjo")
CIRCULAR_RE = re.compile(r"circular", re.IGNORECASE)
PRODIGAL_FFN_HDR_RE = re.compile(r"^[^\s#]+\s+#\s+\d+\s+#\s+\d+\s+#\s+-?1\s+#\s+ID=")
ACC_GCA_RE = re.compile(r"GC[AF]_\d{9}(?:\.\d+)?")
LR_TECH_RE = re.compile(r"(pacbio|nanopore|minion|promethion|sequel|revio|hifi|ont|long)", re.IGNORECASE)
AS_MAG_BIN_RE = re.compile(r"^(.+?_bin_\d+)_\d+$")

FASTA_EXTS = (
    ".fa", ".fna", ".fasta", ".fas", ".ffn", ".faa", ".prt", ".fsa",
    ".fa.gz", ".fna.gz", ".fasta.gz", ".ffn.gz", ".faa.gz", ".prt.gz",
)
DNA_FASTA_EXTS = (".fa", ".fna", ".fasta", ".fas", ".fsa", ".fa.gz", ".fna.gz", ".fasta.gz")

_CODE25_TAX_RE = re.compile(
    r"(patescibacteria|patescibacteriota|saccharibacteria|saccharimonadia|gracilibacteria|"
    r"absconditabacteria|absconditabacterales|bd1-5|sr1|jaedam01|gn02|tm7|candidatus\s+nanosynbacter)",
    re.IGNORECASE,
)
_CODE4_TAX_RE = re.compile(
    r"(hodgkinia|nasuia|zinderia|mycoplasma|mycoplasmatota|ureaplasma|spiroplasma|mesoplasma|"
    r"entomoplasma|mycoplasmoides|mycoplasmopsis|metamycoplasma|malacoplasma|acholeplasma|"
    r"phytoplasma|equivita|tapirivita|gorillivita|altericodex|stammera)",
    re.IGNORECASE,
)


# ==================================================================================================================
# 1. Magic-byte format detection, block-streaming FASTA reader, and archive census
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


def _is_tar_archive(path: Path, mg: str | None = None) -> bool:
    if mg is None:
        mg = magic_format(path)
    if mg == "tar":
        return True
    if mg not in ("gzip", "bzip2", "xz"):
        return False
    try:
        if mg == "gzip":
            with gzip.open(path, "rb") as fh:
                head = fh.read(512)
        elif mg == "bzip2":
            with bz2.open(path, "rb") as fh:
                head = fh.read(512)
        else:
            with lzma.open(path, "rb") as fh:
                head = fh.read(512)
        return len(head) >= 262 and head[257:262] == b"ustar"
    except (OSError, EOFError, lzma.LZMAError):
        return False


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
    if base.endswith((".proteins.fa", ".proteins.fasta", ".faa", ".faa.gz", ".ffn", ".ffn.gz", ".prt", ".prt.gz")):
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
            if block[i] == 0x3E:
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
    except (ValueError, UnicodeDecodeError, OSError, EOFError, lzma.LZMAError):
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


def _open_maybe_compressed(raw_fobj, name: str):
    low = name.lower()
    if low.endswith(".gz"):
        return gzip.open(raw_fobj, "rb")
    if low.endswith(".bz2"):
        return bz2.open(raw_fobj, "rb")
    if low.endswith(".xz"):
        return lzma.open(raw_fobj, "rb")
    return raw_fobj


def census(paths: Iterable[Path | str]) -> dict:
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
                        with zf.open(info) as raw:
                            with _open_maybe_compressed(raw, info.filename) as stream:
                                members.append(_fasta_member_stats(stream, info.filename, info.file_size))
                    else:
                        members.append({"name": info.filename, "bytes": info.file_size, "alphabet": "not_fasta"})
        elif _is_tar_archive(p, mg):
            with _open_tar_fast(p) as tf:
                for m in tf:
                    if m.isdir():
                        members.append({"name": m.name.rstrip("/") + "/", "bytes": 0, "alphabet": "directory"})
                    elif _is_macosx_meta(m.name):
                        members.append({"name": m.name, "bytes": m.size, "alphabet": "macosx"})
                    elif m.isfile() and _looks_fasta(m.name):
                        ef = tf.extractfile(m)
                        assert ef is not None
                        with _open_maybe_compressed(ef, m.name) as stream:
                            members.append(_fasta_member_stats(stream, m.name, m.size))
                    else:
                        members.append({"name": m.name, "bytes": m.size, "alphabet": "not_fasta"})
        else:
            with open(p, "rb") as raw:
                if mg == "gzip":
                    stream = gzip.open(raw, "rb")
                elif mg == "bzip2":
                    stream = bz2.open(raw, "rb")
                elif mg == "xz":
                    stream = lzma.open(raw, "rb")
                else:
                    stream = raw
                with stream:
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
# 2. Prokaryotic genetic-code screening (11, 4, 25) and DEC-27 shared-contig call-input reconciliation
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


def _default_gc_dict(code: int = 11, reason: str = "default_code11") -> dict:
    return {
        "genetic_code": code,
        "reason": reason,
        "tested_alt": False,
        "cd_11": None, "mean_orf_11": None, "n_genes_11": None,
        "cd_25": None, "mean_orf_25": None, "n_genes_25": None,
        "cd_4": None, "mean_orf_4": None, "n_genes_4": None,
        "tga_per_kb": None,
    }


def screen_prokaryote_code(
    seqs: list[bytes],
    taxonomy_hint: str = "",
    *,
    force_alt: bool = False,
    screen_max_bp: int = 500_000,
) -> dict:
    """Screen prokaryotic MAGs/SAGs/contigs across genetic codes 11, 4 (UGA->Trp), and 25 (UGA->Gly)."""
    pre_strs, pre_bp, _ = c58._prefix_seqs_for_screen(seqs, screen_max_bp)
    if pre_bp < 5_000:
        code = 4 if _CODE4_TAX_RE.search(taxonomy_hint) else (25 if _CODE25_TAX_RE.search(taxonomy_hint) else 11)
        return _default_gc_dict(code, "lt5kb_tax_or_default")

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


def _reconcile_shared_call_inputs(
    ordered_gids: list[str],
    genome_contigs: dict[str, tuple[bytes, array.array]],
    ginfo: dict[str, dict],
    gc_results: dict[str, dict],
) -> tuple[dict[str, str], dict[str, int], dict[str, bytes], list[dict]]:
    """Ensure all genomes sharing any `contig_uid` agree on `(kind, genetic_code)` per DEC-27 (`inputs._rows`),
    adopting the call inputs of the connected component's least `genome_uid`."""
    genome_uids: dict[str, bytes] = {}
    parent: dict[str, str] = {}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: str, b: str) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    first_cu_holder: dict[bytes, str] = {}
    for gid in ordered_gids:
        parent[gid] = gid
        cu_raw, _ = genome_contigs[gid]
        uids = [cu_raw[i : i + 16] for i in range(0, len(cu_raw), 16)]
        dedup = list(dict.fromkeys(uids))
        genome_uids[gid] = ids.genome_uid(dedup)
        for cu in dedup:
            prev = first_cu_holder.get(cu)
            if prev is None:
                first_cu_holder[cu] = gid
            else:
                union(prev, gid)

    comps: dict[str, list[str]] = defaultdict(list)
    for gid in ordered_gids:
        comps[find(gid)].append(gid)

    resolved_kind: dict[str, str] = {}
    resolved_code: dict[str, int] = {}
    conflicts: list[dict] = []
    for members in comps.values():
        if len(members) == 1:
            g = members[0]
            k = ginfo[g]["kind"]
            c = 11 if k != "prokaryote" else int(gc_results[g]["genetic_code"])
            resolved_kind[g] = k
            resolved_code[g] = c
            continue
        rep_g = min(members, key=lambda x: (genome_uids[x], x))
        target_k = ginfo[rep_g]["kind"]
        target_c = 11 if target_k != "prokaryote" else int(gc_results[rep_g]["genetic_code"])
        for g in members:
            orig_k = ginfo[g]["kind"]
            orig_c = 11 if orig_k != "prokaryote" else int(gc_results[g]["genetic_code"])
            if (orig_k, orig_c) != (target_k, target_c):
                conflicts.append({
                    "genome": g,
                    "owner_genome": rep_g,
                    "orig_kind": orig_k,
                    "orig_code": orig_c,
                    "resolved_kind": target_k,
                    "resolved_code": target_c,
                })
            resolved_kind[g] = target_k
            resolved_code[g] = target_c
    return resolved_kind, resolved_code, genome_uids, conflicts


# ==================================================================================================================
# 3. Bounded-memory DuckDB ownership, parallel BGZF writer, and multi-slice stage engine
# ==================================================================================================================


def _sql_str(s: object) -> str:
    return "'" + str(s).replace("'", "''") + "'"


@contextlib.contextmanager
def _open_gzip_fast(path: Path):
    """Stream gzip bytes via `pigz -dc` / `gzip -dc` when available, falling back cleanly to `gzip.open`."""
    gz_bin = shutil.which("pigz") or shutil.which("gzip")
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


@contextlib.contextmanager
def _open_tar_fast(path: Path):
    mg = magic_format(path)
    if mg == "gzip":
        with _open_gzip_fast(path) as gfh, tarfile.open(fileobj=gfh, mode="r|") as tf:
            yield tf
    else:
        with tarfile.open(path, "r|*") as tf:
            yield tf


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


def _drop_cache(fd: int) -> None:
    if hasattr(os, "posix_fadvise") and hasattr(os, "POSIX_FADV_DONTNEED"):
        try:
            os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
        except OSError:
            pass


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
) -> tuple[dict[str, str], dict[str, int], dict[str, str]]:
    """Commit `StageFiles` and move any metadata file `>= 64 MiB` (e.g. `records.tsv`) to `fasta_dir` (`AGENTS.md` §7.3)."""
    big_meta_moved: dict[str, Path] = {}
    rec_tmp = sf.tmp / "records.tsv"
    if rec_tmp.is_file() and rec_tmp.stat().st_size >= STOR_MIN_BYTES:
        sf.fasta_dir.mkdir(parents=True, exist_ok=True)
        part = sf.fasta_dir / ".records.tsv.partial"
        dst = sf.fasta_dir / "records.tsv"
        shutil.copyfile(rec_tmp, part)
        os.replace(part, dst)
        rec_tmp.unlink()
        big_meta_moved["records.tsv"] = dst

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
    return sha_map, byte_map, locations


def _write_gzip_tsv(path: Path, header: list[str], rows: list[tuple]) -> None:
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(header)
    for r in rows:
        w.writerow(r)
    gz_bytes = gzip.compress(buf.getvalue().encode("utf-8"), compresslevel=6, mtime=0)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.partial")
    tmp.write_bytes(gz_bytes)
    os.replace(tmp, path)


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


def _stem_clean(name: str) -> str:
    base = os.path.basename(name)
    changed = True
    while changed:
        changed = False
        for ext in (".gz", ".bz2", ".xz", ".fasta", ".fna", ".fa", ".fas", ".fsa", "_genomic"):
            if base.lower().endswith(ext) and len(base) > len(ext):
                base = base[: -len(ext)]
                changed = True
    return base


def _r232_label(x: dict | None, has_gca: bool) -> str:
    if not has_gca or x is None:
        return "not_visible"
    if x["in_gtdb_r232"] and x["in_globdb_r232"]:
        return "in_gtdb_and_globdb_r232"
    if x["in_gtdb_r232"]:
        return "in_gtdb_r232"
    if x["in_globdb_r232"]:
        return "in_globdb_r232"
    return "not_in_r232"


def _pre_slice_for_screen(seqs: list[bytes], max_bp: int = 500_000) -> list[bytes]:
    if sum(len(s) for s in seqs) <= max_bp:
        return seqs
    out_s: list[bytes] = []
    acc_bp = 0
    for s in sorted(seqs, key=len, reverse=True):
        out_s.append(s)
        acc_bp += len(s)
        if acc_bp >= max_bp:
            break
    return out_s


def _split_into_slices(
    base_stage: str,
    ordered_gids: list[str],
    contigs: dict[str, tuple[bytes, array.array]],
    prior_owners: dict[bytes, str],
    total_new_bp: int,
    max_stage_new_bp: int,
) -> list[tuple[str, list[str]]]:
    """Deterministically pack `ordered_gids` into `base_stage` (if `<= max_stage_new_bp`) or `base_stage + A/B/C/...`
    slices, each strictly `<= max_stage_new_bp` (except if a single genome alone exceeds `max_stage_new_bp`)."""
    if total_new_bp <= max_stage_new_bp or len(ordered_gids) <= 1:
        return [(base_stage, list(ordered_gids))]

    n_slices_est = max(2, math.ceil(total_new_bp / max_stage_new_bp))
    seen_new_cu: set[bytes] = set()
    marginal_bp: list[int] = []
    for g in ordered_gids:
        raw, lens = contigs[g]
        uids = [raw[i : i + 16] for i in range(0, len(raw), 16)]
        add_bp = 0
        for cu, ln in zip(uids, lens):
            if cu not in prior_owners and cu not in seen_new_cu:
                seen_new_cu.add(cu)
                add_bp += ln
        marginal_bp.append(add_bp)

    rem_bp_total = sum(marginal_bp)
    slices: list[list[str]] = [[]]
    cur_bp = 0
    for idx_g, (g, add_bp) in enumerate(zip(ordered_gids, marginal_bp)):
        rem_items_after = len(ordered_gids) - 1 - idx_g
        cur_idx = len(slices) - 1
        rem_slices_after = max(0, n_slices_est - 1 - cur_idx)
        target_cur = min(
            max_stage_new_bp,
            math.ceil(rem_bp_total / max(1, rem_slices_after + 1)),
        )
        must_split = bool(slices[-1]) and (cur_bp + add_bp > max_stage_new_bp)
        balance_split = (
            bool(slices[-1])
            and rem_slices_after > 0
            and rem_items_after + 1 >= rem_slices_after
            and cur_bp >= target_cur
            and (rem_bp_total - cur_bp) <= rem_slices_after * max_stage_new_bp
        )
        if must_split or balance_split:
            rem_bp_total -= cur_bp
            slices.append([])
            cur_bp = 0
        slices[-1].append(g)
        cur_bp += add_bp

    if len(slices) == 1:
        mid = len(ordered_gids) // 2
        slices = [ordered_gids[:mid], ordered_gids[mid:]]
    elif len(slices) > n_slices_est:
        # Discrete genomes near half of max_stage_new_bp caused contiguous split to open extra slice(s);
        # pack deterministically into the fewest k >= n_slices_est bins of <= max_stage_new_bp.
        order_pos = {g: i for i, g in enumerate(ordered_gids)}
        indexed_items = sorted(enumerate(zip(ordered_gids, marginal_bp)), key=lambda x: (-x[1][1], x[0]))
        for k_bins in range(n_slices_est, len(ordered_gids) + 1):
            bins: list[list[str]] = [[] for _ in range(k_bins)]
            loads = [0] * k_bins
            fits = True
            for _, (g, bp_g) in indexed_items:
                best_b = min(
                    (b for b in range(k_bins) if (not bins[b]) or loads[b] + bp_g <= max_stage_new_bp),
                    key=lambda b: (loads[b], b),
                    default=None,
                )
                if best_b is None:
                    fits = False
                    break
                bins[best_b].append(g)
                loads[best_b] += bp_g
            if fits and all(bins):
                for b in range(k_bins):
                    bins[b].sort(key=lambda g: order_pos[g])
                slices = bins
                break

    out: list[tuple[str, list[str]]] = []
    for i, gids in enumerate(slices):
        if i >= 26:
            raise Refused(f"{base_stage}: too many slices ({len(slices)}) for cap {max_stage_new_bp}")
        out.append((f"{base_stage}{chr(ord('A') + i)}", gids))
    return out


RECORDS_HEAD = [
    "ordinal", "subcohort", "genome", "record_ordinal", "contig_uid", "length",
    "kind", "assembly_quality", "genetic_code", "circular", "owner_stage", "later_holder",
]
STATUS_HEAD = [
    "genome", "subcohort", "kind", "genome_kind", "accession", "r232_status", "in_gtdb_r232",
    "is_gtdb_representative", "gtdb_representative", "gtdb_species",
    "in_globdb_r232", "globdb_r232_id", "taxonomy", "completeness", "contamination",
    "contigs", "bp",
]
LEFT_HEAD = ["subcohort", "member", "accession", "length", "reason"]
SKIP_HEAD = ["subcohort", "member", "bytes", "sha256", "reason"]
DEFERRED_HEAD = [
    "subcohort", "genome_id", "filename", "completeness", "contamination",
    "genome_size", "sequencing_technology", "taxonomy", "reason",
]


class _CohortSpooler:
    """Shared bounded-memory spooler + multi-slice emitter for `LR3` and `LR4WW`."""

    def __init__(self, label: str, work_dir: Path, workers: int) -> None:
        self.label = label
        self.work_dir = work_dir
        self.work_dir.mkdir(parents=True, exist_ok=True)
        self.spool_path = work_dir / f"{label.lower()}_spool.bin"
        self.part_writer = ContigPartWriter(work_dir / "u_parts")
        self.pool = ProcessPoolExecutor(max_workers=workers, max_tasks_per_child=TASKS_PER_CHILD) if workers > 1 else None
        self.pending: list[tuple[str, object]] = []
        self.workers = max(1, workers)

        self.gc_results: dict[str, dict] = {}
        self.contigs: dict[str, tuple[bytes, array.array]] = {}
        self.spool_spans: dict[str, list[tuple[int, int]]] = defaultdict(list)
        self.shared_circ_any: set[bytes] = set()
        self.ginfo: dict[str, dict] = {}
        self.order_gids: list[str] = []
        self.left_out: list[tuple] = []
        self.skipped_members: list[tuple] = []
        self.trims: list[tuple] = []
        self.dtr_classes: Counter[str] = Counter()
        self._spool_written_since_fadvise = 0
        self.spool_fh = open(self.spool_path, "wb", buffering=1 << 22)

    def submit_screen(self, gid: str, seqs: list[bytes], tax: str, kind: str) -> None:
        if kind != "prokaryote":
            self.gc_results[gid] = _default_gc_dict(11, f"{kind}_default_11")
            return
        tot = sum(len(s) for s in seqs)
        if tot < genecall.SINGLE_MODE_MIN_BP and not (_CODE25_TAX_RE.search(tax) or _CODE4_TAX_RE.search(tax)):
            # < 100 kb without CPR/Mycoplasma taxonomy hint: if >= 5 kb we still screen quickly, or for tiny fragments fast-path
            pass
        trimmed = _pre_slice_for_screen(seqs, 500_000)
        if self.pool is None:
            self.gc_results[gid] = screen_prokaryote_code(trimmed, tax)
            return
        self.pending.append((gid, self.pool.submit(_prok_screen_worker, (gid, trimmed, tax, False))))
        while len(self.pending) >= 4 * self.workers:
            s, fut = self.pending.pop(0)
            self.gc_results[s] = fut.result()[1]

    def ingest_records(
        self,
        subcohort: str,
        cat: str,
        gid: str,
        member: str,
        raw_recs: list[tuple[str, str, bytes, int]],
        *,
        kind: str = "prokaryote",
        genome_kind: str = "MAG",
        quality: str = "mag_mq",
        tax: str = "",
        comp: str = "",
        cont: str = "",
        accession: str = "",
        insdc_verbatim: bool = False,
        genome_flagged_circ: bool = False,
        skip_screen_under_100kb: bool = False,
    ) -> bool:
        valid_recs: list[tuple[str, bytes, int]] = []
        for acc, hdr, seq, width in raw_recs:
            if not seq or seq.translate(None, IUPAC_BYTES):
                self.left_out.append((subcohort, member, acc or gid, len(seq), "non_iupac_or_empty"))
                continue
            valid_recs.append((hdr, seq, width))
        if not valid_recs:
            self.skipped_members.append((subcohort, member, 0, "", "no_valid_dna_records"))
            return False
        if gid in self.contigs:
            raise Refused(f"{self.label}: duplicate genome identifier {gid}")

        cus: list[bytes] = []
        lens = array.array("I")
        seqs_screen: list[bytes] = []
        circ_count = 0
        acc_found = accession
        start_off = self.spool_fh.tell()

        for hdr, seq, width in valid_recs:
            src_cu = ids.contig_uid(seq)
            hdr_circ = bool(CIRCULAR_RE.search(hdr))
            if insdc_verbatim:
                low_h = hdr.lower()
                circ = ("circular" in low_h or "complete sequence" in low_h or "complete genome" in low_h) and "incomplete" not in low_h
                out_seq, k_trim, cls = seq, 0, ""
                cu = src_cu
            elif len(valid_recs) == 1 or hdr_circ:
                flagged = (genome_flagged_circ and len(valid_recs) == 1) or hdr_circ
                out_seq, k_trim, cls, circ = c78.dec65(seq, flagged=flagged)
                self.dtr_classes[cls] += 1
                cu = ids.contig_uid(out_seq) if k_trim else src_cu
                if k_trim:
                    self.trims.append((
                        subcohort, gid, hdr.split()[0] if hdr.strip() else gid,
                        src_cu.hex(), cu.hex(), len(seq), k_trim, k_trim, len(out_seq),
                    ))
            else:
                out_seq, k_trim, cls, circ = seq, 0, "", False
                cu = src_cu

            if circ:
                circ_count += 1
                self.shared_circ_any.add(cu)

            first_tok = hdr.split(None, 1)[0] if hdr.strip() else ""
            prefixed = hdr if (first_tok.startswith(gid + "_") or first_tok == gid) else f"{gid}|{hdr}"
            formatted = b"\n".join(fasta.format_record(prefixed, out_seq, width)) + b"\n"
            self.spool_fh.write(formatted)
            self._spool_written_since_fadvise += len(formatted)
            if self._spool_written_since_fadvise >= FADVISE_STEP:
                self.spool_fh.flush()
                _drop_cache(self.spool_fh.fileno())
                self._spool_written_since_fadvise = 0

            cus.append(cu)
            lens.append(len(out_seq))
            seqs_screen.append(out_seq)
            self.part_writer.add(cu, len(out_seq))
            if not acc_found:
                m_acc = ACC_GCA_RE.search(hdr)
                if m_acc:
                    acc_found = m_acc.group(0)

        dedup_n = len(dict.fromkeys(cus))
        eff_qual = "complete" if (dedup_n == 1 and circ_count >= 1) else quality
        self.contigs[gid] = (b"".join(cus), lens)
        self.spool_spans[gid].append((start_off, self.spool_fh.tell() - start_off))
        self.ginfo[gid] = {
            "subcohort": subcohort,
            "category": cat,
            "kind": kind,
            "genome_kind": genome_kind,
            "quality": eff_qual,
            "accession": acc_found,
            "taxonomy": tax,
            "completeness": comp,
            "contamination": cont,
        }
        self.order_gids.append(gid)
        if skip_screen_under_100kb and sum(lens) < genecall.SINGLE_MODE_MIN_BP and kind == "prokaryote":
            self.gc_results[gid] = _default_gc_dict(11, "unbinned_metag_lt100kb_meta")
        else:
            self.submit_screen(gid, seqs_screen, tax, kind)
        if len(self.order_gids) % 2500 == 0:
            print(
                f"[{self.label}] ingested {len(self.order_gids)} genomes (spool={self.spool_fh.tell() / (1 << 30):.2f} GiB)",
                file=sys.stderr,
                flush=True,
            )
        return True

    def finish_ingest(self) -> None:
        self.spool_fh.flush()
        _drop_cache(self.spool_fh.fileno())
        self.spool_fh.close()
        while self.pending:
            s, fut = self.pending.pop(0)
            self.gc_results[s] = fut.result()[1]

    def emit_stages(
        self,
        base_stage: str,
        fasta_names_fn,
        source_meta_fn,
        index_dir: Path,
        meta_out: Path,
        fasta_out: Path,
        *,
        root: Path | None,
        root_stages: Iterable[str],
        owner_inputs: dict[str, Path],
        later_inputs: dict[str, Path],
        inputs_home: Path,
        max_stage_new_bp: int,
        threads: int,
        memory_limit: str,
        subcohort_priority: dict[str, int],
        deferred_filename: str | None = None,
        deferred_rows: list[tuple] | None = None,
    ) -> dict:
        if not self.order_gids:
            raise Refused(f"{base_stage}: no qualifying genomes staged")

        resolved_kind, resolved_code, genome_uids, call_conflicts = _reconcile_shared_call_inputs(
            self.order_gids, self.contigs, self.ginfo, self.gc_results
        )

        # Deterministic ordering & cohort-wide exact genome_uid deduplication (DEC-27)
        sorted_candidates = sorted(
            self.order_gids,
            key=lambda g: (
                0 if self.ginfo[g]["category"] == "compost" else (2 if resolved_kind[g] == "virus" else 1),
                subcohort_priority.get(self.ginfo[g]["subcohort"], 99),
                self.ginfo[g]["subcohort"],
                g,
            ),
        )
        kept_unique: list[str] = []
        first_of_cohort: dict[bytes, str] = {}
        cohort_repeated: list[tuple[int, str, str, str]] = []
        for idx_cand, g in enumerate(sorted_candidates):
            gu = genome_uids[g]
            if gu in first_of_cohort:
                cohort_repeated.append((idx_cand, g, gu.hex(), first_of_cohort[gu]))
            else:
                first_of_cohort[gu] = g
                kept_unique.append(g)

        self.part_writer.flush()
        own_all = _duck_ownership_from_parts(
            self.part_writer.parts, root, root_stages, owner_inputs, later_inputs, self.work_dir, threads, memory_limit
        )
        prior_owners = own_all["owners"]
        later_map = own_all["later"]
        total_new_bp = own_all["bases_new"]

        # Lookup INSDC GCA_/GCF_ accessions in C-74's r232_index
        gca_accs = sorted({
            r232_index.nover(self.ginfo[g]["accession"])
            for g in kept_unique
            if self.ginfo[g]["accession"] and ACC_GCA_RE.search(self.ginfo[g]["accession"])
        })
        look_map = {
            r232_index.nover(x["accession"]): x
            for x in (r232_index.lookup(index_dir, gca_accs) if gca_accs else [])
        }

        stage_slices = _split_into_slices(
            base_stage, kept_unique, self.contigs, prior_owners, total_new_bp, max_stage_new_bp
        )

        stage_reports: dict[str, dict] = {}
        extra_owners_from_earlier_slice: dict[bytes, str] = {}
        deferred_out_path: str | None = None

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
                    repeated: list[tuple] = list(cohort_repeated) if idx_slice == 0 else []
                    shared: list[tuple] = []
                    held_later: list[tuple] = []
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
                            kind_g = resolved_kind[g]
                            code_g = resolved_code[g]
                            gc = self.gc_results[g]
                            tot_bp_g = int(sum(lens))

                            for off, blen in self.spool_spans[g]:
                                spool_rd.seek(off)
                                rem = blen
                                while rem > 0:
                                    chunk = spool_rd.read(min(1 << 20, rem))
                                    if not chunk:
                                        raise Refused(f"{st_name}: unexpected EOF reading spool for {g}")
                                    sf.fh[cat].write(chunk)
                                    rem -= len(chunk)
                                spool_read_since_fadvise += blen
                                if spool_read_since_fadvise >= FADVISE_STEP:
                                    _drop_cache(spool_rd.fileno())
                                    spool_read_since_fadvise = 0

                            gc_rows.append((
                                g, st_name, info["taxonomy"], tot_bp_g, len(lens), info["quality"], code_g,
                                gc["reason"], str(gc["tested_alt"]).lower(),
                                c58._fmt_opt(gc["cd_11"]), c58._fmt_opt(gc["mean_orf_11"]), c58._fmt_opt(gc["n_genes_11"]),
                                c58._fmt_opt(gc["cd_25"]), c58._fmt_opt(gc["mean_orf_25"]), c58._fmt_opt(gc["n_genes_25"]),
                                c58._fmt_opt(gc["cd_4"]), c58._fmt_opt(gc["mean_orf_4"]), c58._fmt_opt(gc["n_genes_4"]),
                                c58._fmt_opt(gc["tga_per_kb"]),
                            ))

                            acc = info["accession"]
                            has_gca = bool(acc and ACC_GCA_RE.search(acc))
                            x = look_map.get(r232_index.nover(acc)) if has_gca else None
                            st_lbl = _r232_label(x, has_gca)
                            status_counts[st_lbl] += 1
                            status_rows.append((
                                g, info["subcohort"], kind_g, info["genome_kind"], acc, st_lbl,
                                "yes" if (x and x["in_gtdb_r232"]) else ("no" if has_gca else ""),
                                str(x["is_representative"]) if (x and x["in_gtdb_r232"]) else "",
                                (x["representative"] or "") if x else "",
                                (x["species"] or "") if x else "",
                                "yes" if (x and x["in_globdb_r232"]) else ("no" if has_gca else ""),
                                (x["globdb_r232_id"] or "") if x else "",
                                info["taxonomy"], info["completeness"], info["contamination"],
                                len(lens), tot_bp_g,
                            ))

                            dedup_uids = list(dict.fromkeys(uids))
                            g_circ = [u for u in dedup_uids if u in self.shared_circ_any] if self.shared_circ_any else []
                            eff_qual = "complete" if (len(dedup_uids) == 1 and len(g_circ) == 1) else info["quality"]
                            sub_s = info["subcohort"]
                            for k, (cu, n) in enumerate(zip(uids, lens)):
                                own = eff_owners.get(cu, "")
                                lat = "" if own else later_map.get(cu, "")
                                is_c_s = "true" if (self.shared_circ_any and cu in self.shared_circ_any) else "false"
                                cu_hex = cu.hex()
                                rec_fh.write(
                                    f"{ordinal}\t{sub_s}\t{g}\t{k}\t{cu_hex}\t{n}\t{kind_g}\t{eff_qual}\t{code_g}\t{is_c_s}\t{own}\t{lat}\n"
                                )
                                if own:
                                    shared.append((ordinal, g, k, cu_hex, n, own))
                                elif lat:
                                    held_later.append((ordinal, g, k, cu_hex, n, lat))
                                contig_len.setdefault(cu, n)
                                ordinal += 1

                            e = listing.add(uids, code_g, kind_g, eff_qual)
                            assert e is not None
                            e["circular"] = [u.hex() for u in g_circ]
                            genomes_out.append(e)
                            by_subcohort[info["subcohort"]] += 1
                            by_kind[kind_g] += 1

                    _drop_cache(spool_rd.fileno())
                    sf.close()
                    slice_left = self.left_out if idx_slice == 0 else []
                    slice_skip = self.skipped_members if idx_slice == 0 else []
                    slice_gid_set = set(slice_gids)
                    slice_trims = [t for t in self.trims if t[1] in slice_gid_set]

                    make_inputs._write_tsv(sf.tmp / "genetic_codes.tsv", c58.GC_HEAD, gc_rows)
                    make_inputs._write_tsv(sf.tmp / "r232_status.tsv", STATUS_HEAD, status_rows)
                    make_inputs._write_tsv(sf.tmp / "left_out.tsv", LEFT_HEAD, slice_left)
                    make_inputs._write_tsv(sf.tmp / "skipped_members.tsv", SKIP_HEAD, slice_skip)
                    make_inputs._write_tsv(sf.tmp / "trims.tsv", c62.TRIM_HEAD, slice_trims)
                    make_inputs._write_tsv(
                        sf.tmp / "repeated_records.tsv",
                        ["ordinal", "genome", "genome_uid", "first_genome"],
                        repeated,
                    )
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
                    if idx_slice == 0 and deferred_filename and deferred_rows is not None:
                        _write_gzip_tsv(sf.tmp / deferred_filename, DEFERRED_HEAD, deferred_rows)
                    (sf.tmp / "genomes.json").write_text(json.dumps(genomes_out))

                    used_ordered = [k for k in fa_names if k in used_cats]
                    _write_objects_json(sf, used_ordered, source_meta_fn(st_name), Path(inputs_home))
                    sha_map, byte_map, locations = _commit_with_stor_floor(sf, used_ordered)
                    if idx_slice == 0 and deferred_filename and deferred_rows is not None:
                        deferred_out_path = str(sf.meta_dir / deferred_filename)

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

                    for cu in contig_len:
                        if cu not in prior_owners and cu not in extra_owners_from_earlier_slice:
                            extra_owners_from_earlier_slice[cu] = st_name

                    stage_reports[st_name] = {
                        "stage": st_name,
                        "genomes_input": len(slice_gids),
                        "genomes": len(genomes_out),
                        "repeated_genomes": len(repeated),
                        "circular_genomes": sum(1 for g in genomes_out if g["circular"]),
                        "genomes_by_subcohort": dict(sorted(by_subcohort.items())),
                        "genomes_by_kind": dict(sorted(by_kind.items())),
                        "genetic_codes": dict(sorted(Counter(str(resolved_code[g]) for g in slice_gids).items())),
                        "genetic_codes_by_subcohort": {
                            sub: dict(sorted(Counter(str(resolved_code[g]) for g in slice_gids if self.ginfo[g]["subcohort"] == sub).items()))
                            for sub in sorted({self.ginfo[g]["subcohort"] for g in slice_gids})
                        },
                        "r232_status": dict(sorted(status_counts.items())),
                        "left_out": len(slice_left),
                        "left_out_by_reason": dict(sorted(Counter(x[4] for x in slice_left).items())),
                        "skipped_members": len(slice_skip),
                        "trims": len(slice_trims),
                        "trimmed_bases": sum(t[7] for t in slice_trims),
                        "contigs_total": sum(len(self.contigs[g][1]) for g in slice_gids),
                        "contigs_distinct": len(contig_len),
                        "bases_distinct": sum(contig_len.values()),
                        "held_by": dict(sorted(held_c.items())),
                        "held_bases_by": dict(sorted(held_b.items())),
                        "later_held_by": dict(sorted(lat_c.items())),
                        "later_held_bases_by": dict(sorted(lat_b.items())),
                        "contigs_new": sum(1 for cu in contig_len if cu not in eff_owners),
                        "bases_new": sum(n for cu, n in contig_len.items() if cu not in eff_owners),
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
            "total_genomes_ingested": len(self.order_gids),
            "total_genomes_unique": len(kept_unique),
            "cohort_repeated_genomes": len(cohort_repeated),
            "total_contigs_distinct": own_all["contigs_distinct"],
            "total_bases_distinct": own_all["bases_distinct"],
            "total_bases_new": total_new_bp,
            "call_input_conflicts": len(call_conflicts),
            "dtr_classes": dict(sorted(self.dtr_classes.items())),
            "deferred_tsv_gz": deferred_out_path,
            "stages": stage_reports,
        }

    def close(self) -> None:
        if not self.spool_fh.closed:
            self.spool_fh.close()
        self.spool_path.unlink(missing_ok=True)
        shutil.rmtree(self.work_dir / "u_parts", ignore_errors=True)
        if self.pool is not None:
            self.pool.shutdown(wait=True, cancel_futures=True)


# ==================================================================================================================
# 4. Stage LR3 (`LR3` or `LR3A` + `LR3B`): EMERGE allow-list + 9 long-read environmental/soil/marine cohorts
# ==================================================================================================================

LR3 = "LR3"
LR3_SUBCOHORTS = (
    "EMERGE",
    "LR_COMPOST",
    "LR_ARC",
    "LR_REVIO",
    "RHIZO_HIFI",
    "SOIL_TBP_ONT",
    "SCHONBUCH_ONT",
    "MLW_CMAG",
    "BBMO_HIFI",
    "EMCG_MAR",
)
LR3_RETRIEVED_COMPOST = "2026-11-26T21:14:00Z"
LR3_RETRIEVED_OPEN = "2026-11-27T05:10:00Z"


def _fasta_names_for_lr3_stage(st_name: str) -> dict[str, str]:
    low = st_name.lower()
    return {
        "compost": f"{low}_compost.fna.gz",
        "open": f"{low}_open.fna.gz",
    }


def _source_meta_for_lr3_stage(retrieved_compost: str, retrieved_open: str):
    def _fn(_st_name: str) -> dict[str, dict]:
        return {
            "compost": {
                "source_name": "tower_lr_compost",
                "source_release": "Oxford Nanopore Open Data thermophilic compost time-series MQ/HQ ONT MAGs (s3://ont-open-data/compost_2025.04 genomes_MQplus.tar.gz); genetic codes 11/4/25 screened and DEC-65 (1) applied by c90_lr3_lr4ww_inputs.py (DEC-80 (3), DEC-88)",
                "license": "ONT-Open-Data (sources.yaml tower_lr_compost: no provider licence record was kept)",
                "redistributable": False,
                "retrieved_at": retrieved_compost,
            },
            "open": {
                "source_name": "tower_lr3_open_cohorts",
                "source_release": "Stordalen Mire EMERGE v2 novel HQ & long-read MAGs (figshare:30847529), agricultural rhizosphere HiFi ANI95 species-rep MAGs (figshare:32128725), Schönbuch ultra-deep forest soil ONT MAGs (zenodo:19383610), Malawi infant gut HiFi/ONT cMAGs & circular contigs (zenodo:16923134), soil TBP ONT contiguous MAGs & isolates (figshare:31929018), PacBio Revio sludge/soil MAGs (zenodo:17700161), anaerobic bioremediation HiFi/ONT MAGs (zenodo:12578283), EMCG marine cSAGs/emSAGs/vSAGs (figshare:28263560), and Blanes Bay BBMO HiFi MAGs (zenodo:18083988); staged by c90_lr3_lr4ww_inputs.py (DEC-65, DEC-80 (3), DEC-88)",
                "license": "CC BY 4.0 / cc-by-4.0 / CC BY-SA 4.0 / CC0 (confirmed in sources.yaml tower_emerge_mags_v2, tower_rhizo_hifi, tower_schonbuch_ont, tower_mlw_cmag, tower_soil_tbp_ont, tower_lr_revio, tower_lr_arc, tower_emcg_mar, tower_bbmo_hifi)",
                "redistributable": True,
                "retrieved_at": retrieved_open,
            },
        }
    return _fn


def read_emerge_allowlist(
    path: Path,
    *,
    hq_and_lr_only: bool = True,
) -> tuple[dict[str, dict], set[str], list[tuple]]:
    """Read `EMERGE_v2_novel_for_LR3.tsv.gz`, returning `(kept_by_key, deferred_keys, deferred_rows)`."""
    kept: dict[str, dict] = {}
    deferred_keys: set[str] = set()
    deferred_rows: list[tuple] = []
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", encoding="utf-8", errors="replace", newline="") as fh:  # type: ignore[call-overload]
        rd = csv.DictReader(fh, delimiter="\t")
        need = ("mag_name", "filename", "completeness", "contamination", "genome_size", "sequencing_technology", "gtdbtk_classification")
        miss = [c for c in need if c not in (rd.fieldnames or [])]
        if miss:
            raise Refused(f"{path}: missing column {miss[0]}")
        for r in rd:
            mag = (r["mag_name"] or "").strip()
            fn = os.path.basename((r["filename"] or "").strip()) or f"{mag}.fna"
            comp_s = (r["completeness"] or "").strip()
            cont_s = (r["contamination"] or "").strip()
            gsize_s = (r["genome_size"] or "0").strip()
            tech = (r["sequencing_technology"] or "").strip()
            tax = (r["gtdbtk_classification"] or "").strip()
            comp = float(comp_s)
            cont = float(cont_s)
            is_hq = comp >= 90.0 and cont < 5.0
            is_lr = bool(LR_TECH_RE.search(tech))
            if (not hq_and_lr_only) or is_hq or is_lr:
                info = {
                    "mag_name": mag,
                    "filename": fn,
                    "completeness": comp_s,
                    "contamination": cont_s,
                    "quality": "mag_hq" if is_hq else "mag_mq",
                    "sequencing_technology": tech,
                    "taxonomy": tax,
                }
                kept[fn] = info
                kept[mag] = info
            else:
                deferred_keys.add(fn)
                deferred_keys.add(mag)
                deferred_rows.append((
                    "EMERGE", mag, fn, comp_s, cont_s, gsize_s, tech, tax, "emerge_v2_illumina_mq_deferred"
                ))
    return kept, deferred_keys, deferred_rows


def read_rhizo_metadata(rhizo_dirs: list[Path]) -> tuple[dict[str, dict], list[tuple]]:
    """Read `4-03_ani95_representative_metadata.tsv` and `2-02_mag_metadata.tsv`, returning `(reps, deferred_rows)`."""
    rep_p = _find_in_dirs(rhizo_dirs, "4-03_ani95_representative_metadata.tsv")
    all_p = _find_in_dirs(rhizo_dirs, "2-02_mag_metadata.tsv")
    if rep_p is None:
        raise Refused("RHIZO_HIFI: missing 4-03_ani95_representative_metadata.tsv")
    reps: dict[str, dict] = {}
    with open(rep_p, encoding="utf-8", errors="replace", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            mid = (r.get("representative_mag_id") or r.get("mag_id") or "").strip()
            if not mid:
                continue
            comp_s = (r.get("completeness") or "").strip()
            cont_s = (r.get("contamination") or "").strip()
            comp = float(comp_s) if comp_s else 0.0
            cont = float(cont_s) if cont_s else 99.0
            reps[mid] = {
                "completeness": comp_s,
                "contamination": cont_s,
                "quality": "mag_hq" if (comp >= 90.0 and cont < 5.0) else "mag_mq",
                "circular": (r.get("circular") or "").strip().lower() in ("yes", "true", "1"),
                "taxonomy": (r.get("gtdb_taxonomy") or "").strip(),
                "accession": (r.get("ncbi_genome_accession") or "").strip(),
            }
    deferred_rows: list[tuple] = []
    if all_p is not None:
        with open(all_p, encoding="utf-8", errors="replace", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                mid = (r.get("mag_id") or "").strip()
                if not mid or mid in reps:
                    continue
                deferred_rows.append((
                    "RHIZO_HIFI",
                    mid,
                    f"{mid}.fa",
                    (r.get("completeness") or "").strip(),
                    (r.get("contamination") or "").strip(),
                    (r.get("genome_size_bp") or "0").strip(),
                    "PacBio HiFi",
                    (r.get("gtdb_taxonomy") or "").strip(),
                    "rhizo_hifi_nonrep_strain",
                ))
    return reps, deferred_rows


def read_mlw_metadata(mlw_dirs: list[Path]) -> tuple[dict[str, dict], set[str]]:
    """Read `Table_S8_MAG_list.csv` and `Table_S30_virus_contig_metadata.csv` (handling UTF-8 BOM)."""
    mag_meta: dict[str, dict] = {}
    s8 = _find_in_dirs(mlw_dirs, "Table_S8_MAG_list.csv")
    if s8 is not None:
        with open(s8, encoding="utf-8-sig", errors="replace", newline="") as fh:
            for r in csv.DictReader(fh):
                grp = (r.get("GROUP") or "").strip().lower()
                nm = (r.get("Name") or "").strip()
                if not nm:
                    continue
                comp_s = (r.get("Completeness") or "").strip()
                cont_s = (r.get("Contamination") or "").strip()
                comp = float(comp_s) if comp_s else 0.0
                cont = float(cont_s) if cont_s else 99.0
                info = {
                    "taxonomy": (r.get("classification") or "").strip(),
                    "completeness": comp_s,
                    "contamination": cont_s,
                    "quality": "mag_hq" if (comp >= 90.0 and cont < 5.0) else "mag_mq",
                    "circular": (r.get("Circular_Complete") or "").strip() in ("1", "true", "True", "yes"),
                }
                mag_meta[f"hsap_meta_{grp}_{nm.lower()}"] = info
                mag_meta.setdefault(nm.lower(), info)

    standalone_viral_ctgs: set[str] = set()
    s30 = _find_in_dirs(mlw_dirs, "Table_S30_virus_contig_metadata.csv")
    if s30 is not None:
        with open(s30, encoding="utf-8-sig", errors="replace", newline="") as fh:
            for r in csv.DictReader(fh):
                cname = (r.get("contig_name") or "").strip()
                vctg = (r.get("vir_contig") or "").strip()
                cls = (r.get("classification") or "").strip()
                if cname and "|provirus_" not in vctg and not cls.startswith(("d__Bacteria", "d__Archaea")):
                    standalone_viral_ctgs.add(cname)
    return mag_meta, standalone_viral_ctgs


def _read_unrelayed_entries(entries: Iterable[dict] | None) -> tuple[list[tuple], list[tuple]]:
    skip: list[tuple] = []
    left: list[tuple] = []
    for e in entries or ():
        sub = str(e["subcohort"])
        mem = str(e["member"])
        b = int(e.get("bytes", 0))
        sha = str(e.get("sha256", ""))
        why = str(e["reason"])
        skip.append((sub, mem, b, sha, why))
        if "deferred" in why or "coassembly" in why or "c50" in why:
            left.append((sub, mem, sha[:16] if sha else mem, b, why))
    return skip, left


def stage_lr3(
    dirs: dict[str, Path | list[Path]],
    emerge_novel_tsv: Path,
    index_dir: Path,
    meta_out: Path,
    fasta_out: Path,
    *,
    root: Path | None,
    root_stages: Iterable[str],
    owner_inputs: dict[str, Path],
    later_inputs: dict[str, Path],
    inputs_home: Path,
    emerge_hq_and_lr_only: bool = True,
    max_stage_new_bp: int = DEFAULT_MAX_STAGE_NEW_BP,
    unrelayed_entries: Iterable[dict] | None = None,
    retrieved_compost: str = LR3_RETRIEVED_COMPOST,
    retrieved_open: str = LR3_RETRIEVED_OPEN,
    work: Path | None = None,
    threads: int = 2,
    memory_limit: str = "4GB",
    workers: int = 1,
) -> dict:
    index_dir = Path(index_dir)
    if not (index_dir / "gtdb_r232.parquet").is_file() or not (index_dir / "globdb_r232.parquet").is_file():
        raise Refused(f"{index_dir} is not card C-74's index (missing gtdb_r232.parquet or globdb_r232.parquet)")

    norm_dirs: dict[str, list[Path]] = {}
    for sub in LR3_SUBCOHORTS:
        if sub not in dirs:
            raise Refused(f"LR3: missing directory mapping for {sub}")
        v = dirs[sub]
        norm_dirs[sub] = [Path(x) for x in v] if isinstance(v, (list, tuple)) else [Path(v)]

    emerge_kept, emerge_def_keys, emerge_def_rows = read_emerge_allowlist(
        Path(emerge_novel_tsv), hq_and_lr_only=emerge_hq_and_lr_only
    )
    rhizo_reps, rhizo_def_rows = read_rhizo_metadata(norm_dirs["RHIZO_HIFI"])
    mlw_mags, mlw_viral_ctgs = read_mlw_metadata(norm_dirs["MLW_CMAG"])
    deferred_rows = [*emerge_def_rows, *rhizo_def_rows]

    work_dir = Path(work) if work is not None else Path(meta_out) / "_lr3_work"
    own_work = work is None
    spooler = _CohortSpooler("lr3-stage", work_dir, workers)
    unrel_skip, unrel_left = _read_unrelayed_entries(unrelayed_entries)
    spooler.skipped_members.extend(unrel_skip)
    spooler.left_out.extend(unrel_left)

    emerge_staged = 0
    emerge_non_allowlist_skipped = 0
    rhizo_staged_reps = 0

    try:
        # 1. EMERGE: Emerge_MAGs_v2.tar.gz filtered to novel allow-list
        seen_emerge_mags: set[str] = set()
        for p in _all_files_in_dirs(norm_dirs["EMERGE"]):
            if p.name == "Emerge_MAGs_v2.tar.gz":
                with _open_tar_fast(p) as tf:
                    for m in tf:
                        if m.isdir():
                            continue
                        if _is_macosx_meta(m.name) or not _looks_dna_fasta(m.name):
                            spooler.skipped_members.append(("EMERGE", f"{p.name}:{m.name}", m.size, "", "not_dna_fasta"))
                            continue
                        base = os.path.basename(m.name)
                        stem = _stem_clean(base)
                        info = emerge_kept.get(base) or emerge_kept.get(stem)
                        if info is None:
                            if base not in emerge_def_keys and stem not in emerge_def_keys:
                                emerge_non_allowlist_skipped += 1
                            continue
                        ef = tf.extractfile(m)
                        assert ef is not None
                        with _open_maybe_compressed(ef, m.name) as stream:
                            recs = list(iter_fasta_fast(stream))
                        gid = f"EMERGE_{info['mag_name']}" if info["mag_name"] in spooler.contigs else info["mag_name"]
                        if spooler.ingest_records(
                            "EMERGE", "open", gid, f"{p.name}:{m.name}", recs,
                            kind="prokaryote", genome_kind="MAG", quality=info["quality"],
                            tax=info["taxonomy"], comp=info["completeness"], cont=info["contamination"],
                        ):
                            emerge_staged += 1
                            seen_emerge_mags.add(info["mag_name"])
            else:
                spooler.skipped_members.append(("EMERGE", p.name, p.stat().st_size, "", "metadata_table_not_fasta"))

        expected_emerge_mags = {v["mag_name"] for v in emerge_kept.values()}
        missing_emerge = sorted(expected_emerge_mags - seen_emerge_mags)
        if missing_emerge:
            raise Refused(f"EMERGE: {len(missing_emerge)} allow-listed MAGs missing from tarball (first: {missing_emerge[0]})")

        # 2. LR_COMPOST: genomes_MQplus.tar.gz (redistributable=False)
        comp_qual: dict[str, tuple[str, str, str]] = {}
        ck_p = _find_in_dirs(norm_dirs["LR_COMPOST"], "checkm2.quality_report.tsv")
        if ck_p is not None:
            with open(ck_p, encoding="utf-8", errors="replace", newline="") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    nm = (r.get("Name") or "").strip()
                    if not nm:
                        continue
                    cs = (r.get("Completeness") or "0").strip()
                    ts = (r.get("Contamination") or "99").strip()
                    gl = int(float((r.get("Genome_Size") or "0").strip() or 0))
                    c_val, t_val = float(cs), float(ts)
                    if c_val >= 50.0 and t_val < 10.0:
                        comp_qual[nm] = ("mag_hq" if (c_val >= 90.0 and t_val < 5.0) else "mag_mq", cs, ts)
                    else:
                        spooler.left_out.append(("LR_COMPOST", "checkm2.quality_report.tsv", nm, gl, "lr_compost_low_quality_excluded"))
        comp_tax: dict[str, str] = {}
        gt_p = _find_in_dirs(norm_dirs["LR_COMPOST"], "gtdbtk_r220.summary.tsv")
        if gt_p is not None:
            with open(gt_p, encoding="utf-8", errors="replace", newline="") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    ug = (r.get("user_genome") or "").strip()
                    if ug:
                        comp_tax[ug] = (r.get("classification") or "").strip()
        for p in _all_files_in_dirs(norm_dirs["LR_COMPOST"]):
            if p.name == "genomes_MQplus.tar.gz":
                with _open_tar_fast(p) as tf:
                    for m in tf:
                        if m.isdir():
                            continue
                        if _is_macosx_meta(m.name) or not _looks_dna_fasta(m.name):
                            spooler.skipped_members.append(("LR_COMPOST", f"{p.name}:{m.name}", m.size, "", "not_dna_fasta"))
                            continue
                        stem = _stem_clean(m.name)
                        gid = stem if stem not in spooler.contigs else f"LR_COMPOST_{stem}"
                        q, cs, ts = comp_qual.get(stem, ("mag_mq", "", ""))
                        ef = tf.extractfile(m)
                        assert ef is not None
                        with _open_maybe_compressed(ef, m.name) as stream:
                            recs = list(iter_fasta_fast(stream))
                        spooler.ingest_records(
                            "LR_COMPOST", "compost", gid, f"{p.name}:{m.name}", recs,
                            kind="prokaryote", genome_kind="ONT_MAG", quality=q,
                            tax=comp_tax.get(stem, ""), comp=cs, cont=ts,
                        )
            elif p.name == "contigs.fasta.gz":
                spooler.skipped_members.append(("LR_COMPOST", p.name, p.stat().st_size, "", "lr_compost_redundant_unbinned_coassembly_deferred"))
                spooler.left_out.append(("LR_COMPOST", p.name, p.name, p.stat().st_size, "lr_compost_redundant_unbinned_coassembly_deferred"))
            else:
                spooler.skipped_members.append(("LR_COMPOST", p.name, p.stat().st_size, "", "metadata_table_not_fasta"))

        # 3. LR_ARC: MAGs_sequences.zip (500 MAGs)
        for p in _all_files_in_dirs(norm_dirs["LR_ARC"]):
            if p.name == "MAGs_sequences.zip":
                with zipfile.ZipFile(p) as zf:
                    for info in sorted(zf.infolist(), key=lambda x: x.filename):
                        if info.is_dir():
                            continue
                        if _is_macosx_meta(info.filename) or not _looks_dna_fasta(info.filename):
                            spooler.skipped_members.append(("LR_ARC", f"{p.name}:{info.filename}", info.file_size, "", "not_dna_fasta"))
                            continue
                        stem = _stem_clean(info.filename)
                        gid = stem if stem not in spooler.contigs else f"LR_ARC_{stem}"
                        is_comp = ".complete." in stem.lower() or stem.lower().startswith("complete")
                        with zf.open(info) as raw, _open_maybe_compressed(raw, info.filename) as stream:
                            recs = list(iter_fasta_fast(stream))
                        spooler.ingest_records(
                            "LR_ARC", "open", gid, f"{p.name}:{info.filename}", recs,
                            kind="prokaryote", genome_kind="cMAG" if is_comp else "MAG",
                            quality="mag_hq" if is_comp else "mag_mq",
                            genome_flagged_circ=is_comp,
                        )
            elif p.name in ("metaFlye_assembly.fasta", "hifiasm-meta_assembly.fasta"):
                spooler.skipped_members.append(("LR_ARC", p.name, p.stat().st_size, "", "lr_arc_redundant_unbinned_coassembly_deferred"))
                spooler.left_out.append(("LR_ARC", p.name, p.name, p.stat().st_size, "lr_arc_redundant_unbinned_coassembly_deferred"))
            else:
                spooler.skipped_members.append(("LR_ARC", p.name, p.stat().st_size, "", "not_fasta"))

        # 4. LR_REVIO: 447_LR_MAGs.tar.gz + 141_SR_MAGs.tar.gz
        for p in _all_files_in_dirs(norm_dirs["LR_REVIO"]):
            if _is_tar_archive(p):
                gkind = "LR_MAG" if "lr" in p.name.lower() else "SR_MAG"
                with _open_tar_fast(p) as tf:
                    for m in tf:
                        if m.isdir():
                            continue
                        if _is_macosx_meta(m.name) or not _looks_dna_fasta(m.name):
                            spooler.skipped_members.append(("LR_REVIO", f"{p.name}:{m.name}", m.size, "", "not_dna_fasta"))
                            continue
                        stem = _stem_clean(m.name)
                        gid = stem if stem not in spooler.contigs else f"LR_REVIO_{gkind}_{stem}"
                        ef = tf.extractfile(m)
                        assert ef is not None
                        with _open_maybe_compressed(ef, m.name) as stream:
                            recs = list(iter_fasta_fast(stream))
                        spooler.ingest_records(
                            "LR_REVIO", "open", gid, f"{p.name}:{m.name}", recs,
                            kind="prokaryote", genome_kind=gkind, quality="mag_mq",
                        )
            else:
                spooler.skipped_members.append(("LR_REVIO", p.name, p.stat().st_size, "", "not_genome_tarball"))

        # 5. RHIZO_HIFI: 2-03_bacterial_MAGs_6505_by_sample.tar.gz filtered to 4,032 ANI95 species reps
        seen_rhizo: set[str] = set()
        for p in _all_files_in_dirs(norm_dirs["RHIZO_HIFI"]):
            if p.name == "2-03_bacterial_MAGs_6505_by_sample.tar.gz":
                with _open_tar_fast(p) as tf:
                    for m in tf:
                        if m.isdir():
                            continue
                        if _is_macosx_meta(m.name) or not _looks_dna_fasta(m.name):
                            spooler.skipped_members.append(("RHIZO_HIFI", f"{p.name}:{m.name}", m.size, "", "not_dna_fasta"))
                            continue
                        stem = _stem_clean(m.name)
                        meta_r = rhizo_reps.get(stem)
                        if meta_r is None:
                            continue
                        ef = tf.extractfile(m)
                        assert ef is not None
                        with _open_maybe_compressed(ef, m.name) as stream:
                            recs = list(iter_fasta_fast(stream))
                        gid = stem if stem not in spooler.contigs else f"RHIZO_{stem}"
                        if spooler.ingest_records(
                            "RHIZO_HIFI", "open", gid, f"{p.name}:{m.name}", recs,
                            kind="prokaryote", genome_kind="cMAG" if meta_r["circular"] else "MAG",
                            quality=meta_r["quality"], tax=meta_r["taxonomy"],
                            comp=meta_r["completeness"], cont=meta_r["contamination"],
                            accession=meta_r["accession"], genome_flagged_circ=meta_r["circular"],
                        ):
                            rhizo_staged_reps += 1
                            seen_rhizo.add(stem)
            else:
                spooler.skipped_members.append(("RHIZO_HIFI", p.name, p.stat().st_size, "", "metadata_table_not_fasta"))

        missing_rhizo = sorted(set(rhizo_reps) - seen_rhizo)
        if missing_rhizo:
            raise Refused(f"RHIZO_HIFI: {len(missing_rhizo)} ANI95 reps missing from tarball (first: {missing_rhizo[0]})")

        # 6. SOIL_TBP_ONT: 563_contiguous_metagenomic_genomes.tar.gz + genomes_of_30_isolates.tar.gz (skip antiSMASH zip)
        for p in _all_files_in_dirs(norm_dirs["SOIL_TBP_ONT"]):
            if p.name == "338_NRPS_assemblies.zip":
                spooler.skipped_members.append(("SOIL_TBP_ONT", p.name, p.stat().st_size, "", "antismash_bgc_html_gbk_not_whole_genome"))
                continue
            if _is_tar_archive(p):
                is_iso = "isolate" in p.name.lower()
                with _open_tar_fast(p) as tf:
                    for m in tf:
                        if m.isdir():
                            continue
                        if _is_macosx_meta(m.name) or not _looks_dna_fasta(m.name):
                            spooler.skipped_members.append(("SOIL_TBP_ONT", f"{p.name}:{m.name}", m.size, "", "not_dna_fasta"))
                            continue
                        stem = _stem_clean(m.name)
                        gid = stem if stem not in spooler.contigs else f"SOIL_TBP_{stem}"
                        ef = tf.extractfile(m)
                        assert ef is not None
                        with _open_maybe_compressed(ef, m.name) as stream:
                            recs = list(iter_fasta_fast(stream))
                        spooler.ingest_records(
                            "SOIL_TBP_ONT", "open", gid, f"{p.name}:{m.name}", recs,
                            kind="prokaryote", genome_kind="isolate" if is_iso else "ONT_MAG",
                            quality="scaffold" if is_iso else "mag_mq",
                        )
            else:
                spooler.skipped_members.append(("SOIL_TBP_ONT", p.name, p.stat().st_size, "", "not_fasta"))

        # 7. SCHONBUCH_ONT: MAGs.zip
        for p in _all_files_in_dirs(norm_dirs["SCHONBUCH_ONT"]):
            if p.name == "MAGs.zip":
                with zipfile.ZipFile(p) as zf:
                    for info in sorted(zf.infolist(), key=lambda x: x.filename):
                        if info.is_dir():
                            continue
                        if _is_macosx_meta(info.filename) or not _looks_dna_fasta(info.filename):
                            spooler.skipped_members.append(("SCHONBUCH_ONT", f"{p.name}:{info.filename}", info.file_size, "", "not_dna_fasta"))
                            continue
                        stem = _stem_clean(info.filename)
                        gid = stem if stem not in spooler.contigs else f"SCHON_{stem}"
                        with zf.open(info) as raw, _open_maybe_compressed(raw, info.filename) as stream:
                            recs = list(iter_fasta_fast(stream))
                        spooler.ingest_records(
                            "SCHONBUCH_ONT", "open", gid, f"{p.name}:{info.filename}", recs,
                            kind="prokaryote", genome_kind="ONT_MAG", quality="mag_mq",
                        )
            else:
                spooler.skipped_members.append(("SCHONBUCH_ONT", p.name, p.stat().st_size, "", "not_fasta"))

        # 8. MLW_CMAG: fasta_986_cMAGs_.taz.gz first, then Hsap_circ_contigs_47_assemblies.tar
        mlw_files = sorted(
            _all_files_in_dirs(norm_dirs["MLW_CMAG"]),
            key=lambda x: (0 if "986" in x.name else (1 if "circ_contigs" in x.name else 2), x.name),
        )
        for p in mlw_files:
            if "986" in p.name and _is_tar_archive(p):
                with _open_tar_fast(p) as tf:
                    for m in tf:
                        if m.isdir():
                            continue
                        if _is_macosx_meta(m.name):
                            spooler.skipped_members.append(("MLW_CMAG", f"{p.name}:{m.name}", m.size, "", "macosx"))
                            continue
                        if not _looks_dna_fasta(m.name):
                            spooler.skipped_members.append(("MLW_CMAG", f"{p.name}:{m.name}", m.size, "", "not_dna_fasta"))
                            continue
                        stem = _stem_clean(m.name)
                        gid = stem if stem not in spooler.contigs else f"MLW_{stem}"
                        m_info = mlw_mags.get(stem.lower(), {})
                        ef = tf.extractfile(m)
                        assert ef is not None
                        with _open_maybe_compressed(ef, m.name) as stream:
                            recs = list(iter_fasta_fast(stream))
                        spooler.ingest_records(
                            "MLW_CMAG", "open", gid, f"{p.name}:{m.name}", recs,
                            kind="prokaryote", genome_kind="cMAG",
                            quality=m_info.get("quality", "mag_hq"),
                            tax=m_info.get("taxonomy", ""),
                            comp=m_info.get("completeness", ""),
                            cont=m_info.get("contamination", ""),
                            genome_flagged_circ=m_info.get("circular", True),
                        )
            elif "circ_contigs" in p.name and _is_tar_archive(p):
                with _open_tar_fast(p) as tf:
                    for m in tf:
                        if m.isdir():
                            continue
                        if _is_macosx_meta(m.name):
                            spooler.skipped_members.append(("MLW_CMAG", f"{p.name}:{m.name}", m.size, "", "macosx"))
                            continue
                        if not _looks_dna_fasta(m.name):
                            spooler.skipped_members.append(("MLW_CMAG", f"{p.name}:{m.name}", m.size, "", "not_dna_fasta"))
                            continue
                        asm_stem = _stem_clean(m.name).split(".", 1)[0]
                        ef = tf.extractfile(m)
                        assert ef is not None
                        with _open_maybe_compressed(ef, m.name) as stream:
                            for racc, hdr, seq, width in iter_fasta_fast(stream):
                                base_id = racc or asm_stem
                                gid = f"MLW_circ_{base_id}" if base_id in spooler.contigs else base_id
                                k = 2
                                while gid in spooler.contigs:
                                    gid = f"MLW_circ_{base_id}_{k}"
                                    k += 1
                                rec_kind = "virus" if racc in mlw_viral_ctgs else "prokaryote"
                                spooler.ingest_records(
                                    "MLW_CMAG", "open", gid, f"{p.name}:{m.name}:{racc}",
                                    [(racc, hdr, seq, width)],
                                    kind=rec_kind, genome_kind="circular_contig",
                                    quality="complete", genome_flagged_circ=True,
                                )
            else:
                spooler.skipped_members.append(("MLW_CMAG", p.name, p.stat().st_size, "", "metadata_table_not_fasta"))

        # 9. BBMO_HIFI: 30 individual .fa files
        for p in _all_files_in_dirs(norm_dirs["BBMO_HIFI"]):
            if not _looks_dna_fasta(p.name):
                spooler.skipped_members.append(("BBMO_HIFI", p.name, p.stat().st_size, "", "not_dna_fasta"))
                continue
            stem = _stem_clean(p.name)
            gid = stem if stem not in spooler.contigs else f"BBMO_{stem}"
            is_circ_name = ".circ." in p.name.lower()
            mg = magic_format(p)
            with open(p, "rb") as raw:
                stream = gzip.open(raw, "rb") if mg == "gzip" else raw
                with stream:
                    recs = list(iter_fasta_fast(stream))
            if len(recs) == 1 and re.search(r"\.ctg\d+c\b", recs[0][0]):
                is_circ_name = True
            spooler.ingest_records(
                "BBMO_HIFI", "open", gid, p.name, recs,
                kind="prokaryote", genome_kind="cMAG" if is_circ_name else "MAG",
                quality="mag_hq" if is_circ_name else "mag_mq",
                genome_flagged_circ=is_circ_name,
            )

        # 10. EMCG_MAR: cSAGs.zip (prokaryote), emSAGs.zip (prokaryote), vSAGs.zip (virus!)
        for p in _all_files_in_dirs(norm_dirs["EMCG_MAR"]):
            if p.suffix.lower() != ".zip":
                spooler.skipped_members.append(("EMCG_MAR", p.name, p.stat().st_size, "", "not_zip"))
                continue
            is_vsag = p.name.lower().startswith("vsag")
            rec_kind = "virus" if is_vsag else "prokaryote"
            gkind = "vSAG" if is_vsag else ("cSAG" if p.name.lower().startswith("csag") else "emSAG")
            with zipfile.ZipFile(p) as zf:
                for info in sorted(zf.infolist(), key=lambda x: x.filename):
                    if info.is_dir():
                        continue
                    if _is_macosx_meta(info.filename):
                        spooler.skipped_members.append(("EMCG_MAR", f"{p.name}:{info.filename}", info.file_size, "", "macosx"))
                        continue
                    if not _looks_dna_fasta(info.filename):
                        spooler.skipped_members.append(("EMCG_MAR", f"{p.name}:{info.filename}", info.file_size, "", "not_dna_fasta"))
                        continue
                    stem = _stem_clean(info.filename)
                    gid = stem if stem not in spooler.contigs else f"EMCG_{gkind}_{stem}"
                    with zf.open(info) as raw, _open_maybe_compressed(raw, info.filename) as stream:
                        recs = list(iter_fasta_fast(stream))
                    spooler.ingest_records(
                        "EMCG_MAR", "open", gid, f"{p.name}:{info.filename}", recs,
                        kind=rec_kind, genome_kind=gkind, quality="contig",
                    )

        spooler.finish_ingest()
        sub_prio = {s: i for i, s in enumerate(LR3_SUBCOHORTS)}
        rep = spooler.emit_stages(
            LR3,
            _fasta_names_for_lr3_stage,
            _source_meta_for_lr3_stage(retrieved_compost, retrieved_open),
            index_dir,
            Path(meta_out),
            Path(fasta_out),
            root=root,
            root_stages=root_stages,
            owner_inputs=owner_inputs,
            later_inputs=later_inputs,
            inputs_home=Path(inputs_home),
            max_stage_new_bp=max_stage_new_bp,
            threads=threads,
            memory_limit=memory_limit,
            subcohort_priority=sub_prio,
            deferred_filename="LR3_left_for_later.tsv.gz",
            deferred_rows=deferred_rows,
        )
        rep["emerge_staged"] = emerge_staged
        rep["emerge_deferred_mq"] = len(emerge_def_rows)
        rep["emerge_non_allowlist_skipped"] = emerge_non_allowlist_skipped
        rep["rhizo_staged_reps"] = rhizo_staged_reps
        rep["rhizo_deferred_nonreps"] = len(rhizo_def_rows)
        return rep
    finally:
        spooler.close()
        if own_work:
            shutil.rmtree(work_dir, ignore_errors=True)


# ==================================================================================================================
# 5. Stage LR4WW: MIDAS_LR species reps + MFD_LR + WWV1 (DNA prok/virus vs RNA C-50) + WWB_HIC (MAGs + >=5 kb metag)
# ==================================================================================================================

LR4WW = "LR4WW"
LR4WW_SUBCOHORTS = ("MIDAS_LR", "MFD_LR", "WWV1", "WWB_HIC")
LR4WW_RETRIEVED = "2026-11-26T22:18:00Z"


def _fasta_names_for_lr4ww_stage(st_name: str) -> dict[str, str]:
    return {"open": f"{st_name.lower()}_genomes.fna.gz"}


def _source_meta_for_lr4ww_stage(retrieved_at: str):
    def _fn(_st_name: str) -> dict[str, dict]:
        return {
            "open": {
                "source_name": "tower_lr4ww_cohorts",
                "source_release": "MiDAS global wastewater core-genera HQ long-read species-representative MAGs (figshare:31316302 midas_core_genera_hqmag.tar.gz), Microflora Danica ONT/HiFi species-dereplicated MAGs (zenodo:19130624 MFD-LR-drep.tar.gz), global activated-sludge prokaryotic MAGs & DNA vOTUs (zenodo:19060350 AS_MAGs.fa & AS_vOTUs.fa; RNA WVDB_v1.0.fasta held for C-50), and INSDC wastewater proximity-guided MAGs PRJNA974210 plus >=5 kb HiFi wastewater metagenome contigs PRJNA1295499; staged by c90_lr3_lr4ww_inputs.py (DEC-60 (1), DEC-65, DEC-80 (3), DEC-84 (2), DEC-88)",
                "license": "CC BY 4.0 / cc-by-4.0 / INSDC (confirmed in sources.yaml tower_midas_lr, tower_mfd_lr, tower_wwv1, tower_wwb_hic)",
                "redistributable": True,
                "retrieved_at": retrieved_at,
            }
        }
    return _fn


def _n50(lengths: list[int]) -> int:
    if not lengths:
        return 0
    s = sorted(lengths, reverse=True)
    half = sum(s) / 2.0
    acc = 0
    for ln in s:
        acc += ln
        if acc >= half:
            return ln
    return s[-1]


def read_midas_summary(path: Path) -> dict[str, dict]:
    """Read `midas_core_genera_hqmag_summary.tsv`, mapping `mag_id -> {genus, is_genus_rep, species_count}`."""
    out: dict[str, dict] = {}
    with open(path, encoding="utf-8", errors="replace", newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        need = ("gtdb_genus", "hq_mag_ids", "genus_representative_mag_id", "species_count")
        miss = [c for c in need if c not in (rd.fieldnames or [])]
        if miss:
            raise Refused(f"{path}: missing column {miss[0]}")
        for r in rd:
            genus = (r["gtdb_genus"] or "").strip()
            grep = _stem_clean((r["genus_representative_mag_id"] or "").strip())
            sp_cnt = int((r["species_count"] or "1").strip() or 1)
            for raw_id in (r["hq_mag_ids"] or "").split(","):
                mid = _stem_clean(raw_id.strip())
                if mid:
                    out[mid] = {
                        "genus": genus,
                        "is_genus_rep": mid == grep,
                        "species_count": sp_cnt,
                    }
    return out


def _midas_rank_tuple(mid: str, stats: dict) -> tuple:
    # Sort ascending so min() is best: highest quality score, circular .bin.c., highest N50, largest bp, genus rep, mag_id
    qscore = float(stats.get("qscore", 0.0))
    is_cmag = ".bin.c." in mid.lower() or stats.get("is_cmag", False)
    return (
        -round(qscore, 4),
        0 if is_cmag else 1,
        -int(stats.get("n50", 0)),
        -int(stats.get("bp", 0)),
        0 if stats.get("is_genus_rep", False) else 1,
        mid,
    )


def select_midas_species_reps(
    midas_dirs: list[Path] | Path,
    out_tsv: Path | None = None,
    *,
    work_dir: Path | None = None,
    threads: int = 8,
) -> dict:
    """Select 1 best HQ representative per 95% ANI species within each `gtdb_genus` of `MIDAS_LR`.
    Uses `species_count == 1` directly when a genus has 1 species; runs `skani triangle` when multi-species genera exist
    and `skani` is on `PATH`."""
    roots = [Path(x) for x in midas_dirs] if isinstance(midas_dirs, (list, tuple)) else [Path(midas_dirs)]
    sum_p = _find_in_dirs(roots, "midas_core_genera_hqmag_summary.tsv")
    tar_p = _find_in_dirs(roots, "midas_core_genera_hqmag.tar.gz")
    if sum_p is None or tar_p is None:
        raise Refused("MIDAS_LR: missing midas_core_genera_hqmag_summary.tsv or midas_core_genera_hqmag.tar.gz")

    summary = read_midas_summary(sum_p)
    by_genus: dict[str, list[str]] = defaultdict(list)
    for mid, inf in summary.items():
        by_genus[inf["genus"]].append(mid)

    need_skani_genera = {g for g, mids in by_genus.items() if len(mids) > 1 and summary[mids[0]]["species_count"] > 1}
    wdir = Path(work_dir) if work_dir is not None else (Path(out_tsv).parent / "_midas_work" if out_tsv else roots[0] / "_midas_work")
    own_work = work_dir is None
    fa_dir = wdir / "fa"
    if need_skani_genera:
        fa_dir.mkdir(parents=True, exist_ok=True)

    mag_stats: dict[str, dict] = {}
    mag_files: dict[str, Path] = {}
    try:
        with tarfile.open(tar_p, "r|*") as tf:
            for m in tf:
                if not m.isfile() or _is_macosx_meta(m.name) or not _looks_dna_fasta(m.name):
                    continue
                mid = _stem_clean(m.name)
                inf = summary.get(mid, {"genus": "unlisted", "is_genus_rep": False, "species_count": 1})
                if mid not in summary:
                    by_genus["unlisted"].append(mid)
                ef = tf.extractfile(m)
                assert ef is not None
                raw_bytes = ef.read()
                stream = gzip.open(io.BytesIO(raw_bytes), "rb") if m.name.lower().endswith(".gz") else io.BytesIO(raw_bytes)
                lens = [len(seq) for _, _, seq, _ in iter_fasta_fast(stream) if seq]
                mag_stats[mid] = {
                    "genus": inf["genus"],
                    "is_genus_rep": inf["is_genus_rep"],
                    "species_count": inf["species_count"],
                    "is_cmag": ".bin.c." in mid.lower(),
                    "contigs": len(lens),
                    "bp": sum(lens),
                    "n50": _n50(lens),
                    "qscore": 0.0,
                }
                if inf["genus"] in need_skani_genera:
                    fp = fa_dir / f"{mid}.fa"
                    if m.name.lower().endswith(".gz"):
                        fp.write_bytes(gzip.decompress(raw_bytes))
                    else:
                        fp.write_bytes(raw_bytes)
                    mag_files[mid] = fp

        ani_neighbors: dict[str, list[tuple[str, float, float]]] = defaultdict(list)
        if need_skani_genera and mag_files:
            if shutil.which("skani") is None:
                raise Refused("MIDAS_LR: multi-species genus clustering requires skani on PATH")
            flist = wdir / "midas_multi.txt"
            flist.write_text("".join(f"{p}\n" for _, p in sorted(mag_files.items())))
            tri_tsv = wdir / "midas_tri.tsv"
            subprocess.run(
                [
                    "skani", "triangle", "-E", "-t", str(threads), "--min-af", "50",
                    "-l", str(flist), "-o", str(tri_tsv),
                ],
                check=True,
            )
            mid_of = {str(p): mid for mid, p in mag_files.items()}
            with open(tri_tsv, encoding="utf-8", newline="") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    a = mid_of.get(r["Ref_file"])
                    b = mid_of.get(r["Query_file"])
                    if not a or not b or a == b:
                        continue
                    if mag_stats[a]["genus"] != mag_stats[b]["genus"]:
                        continue
                    ani = float(r["ANI"])
                    af = max(float(r["Align_fraction_ref"]), float(r["Align_fraction_query"]))
                    if ani >= 95.0 and af >= 50.0:
                        ani_neighbors[a].append((b, ani, af))
                        ani_neighbors[b].append((a, ani, af))

        selected_reps: dict[str, dict] = {}
        deferred_strains: list[tuple] = []
        rows_tsv: list[tuple] = []

        for genus in sorted(by_genus):
            mids = [m for m in by_genus[genus] if m in mag_stats]
            if not mids:
                continue
            ranked = sorted(mids, key=lambda m: _midas_rank_tuple(m, mag_stats[m]))
            sp_cnt = mag_stats[ranked[0]]["species_count"]
            if len(ranked) == 1 or sp_cnt == 1:
                rep_id = ranked[0]
                selected_reps[rep_id] = mag_stats[rep_id]
                rows_tsv.append((rep_id, genus, "rep", rep_id, "100.0", str(mag_stats[rep_id]["bp"]), str(mag_stats[rep_id]["n50"])))
                for st_id in ranked[1:]:
                    deferred_strains.append((
                        "MIDAS_LR", st_id, f"{st_id}.fa", "", "", str(mag_stats[st_id]["bp"]),
                        "ONT/HiFi", f"g__{genus}", f"midas_lr_conspecific_strain_of_{rep_id}",
                    ))
                    rows_tsv.append((st_id, genus, "strain", rep_id, ">=95.0", str(mag_stats[st_id]["bp"]), str(mag_stats[st_id]["n50"])))
            else:
                assigned: set[str] = set()
                for cand in ranked:
                    if cand in assigned:
                        continue
                    assigned.add(cand)
                    selected_reps[cand] = mag_stats[cand]
                    rows_tsv.append((cand, genus, "rep", cand, "100.0", str(mag_stats[cand]["bp"]), str(mag_stats[cand]["n50"])))
                    for nbr, ani_v, _ in sorted(ani_neighbors.get(cand, []), key=lambda x: (-x[1], x[0])):
                        if nbr not in assigned:
                            assigned.add(nbr)
                            deferred_strains.append((
                                "MIDAS_LR", nbr, f"{nbr}.fa", "", "", str(mag_stats[nbr]["bp"]),
                                "ONT/HiFi", f"g__{genus}", f"midas_lr_conspecific_strain_of_{cand}",
                            ))
                            rows_tsv.append((nbr, genus, "strain", cand, f"{ani_v:.2f}", str(mag_stats[nbr]["bp"]), str(mag_stats[nbr]["n50"])))

        if out_tsv is not None:
            make_inputs._write_tsv(
                Path(out_tsv),
                ["mag_id", "gtdb_genus", "role", "species_rep_id", "ani_to_rep", "bp", "n50"],
                rows_tsv,
            )
        return {
            "total_mags": len(mag_stats),
            "genera": len(by_genus),
            "selected_reps": selected_reps,
            "deferred_strains": deferred_strains,
            "reps_count": len(selected_reps),
            "deferred_count": len(deferred_strains),
        }
    finally:
        shutil.rmtree(fa_dir, ignore_errors=True)
        if own_work:
            shutil.rmtree(wdir, ignore_errors=True)


def _read_midas_reps_tsv(path: Path) -> tuple[dict[str, dict], list[tuple]]:
    selected: dict[str, dict] = {}
    deferred: list[tuple] = []
    with open(path, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            mid = r["mag_id"].strip()
            genus = r["gtdb_genus"].strip()
            role = r["role"].strip()
            rep_id = r["species_rep_id"].strip()
            bp = int(r["bp"])
            n50 = int(r["n50"])
            if role == "rep":
                selected[mid] = {"genus": genus, "bp": bp, "n50": n50}
            else:
                deferred.append((
                    "MIDAS_LR", mid, f"{mid}.fa", "", "", str(bp),
                    "ONT/HiFi", f"g__{genus}", f"midas_lr_conspecific_strain_of_{rep_id}",
                ))
    return selected, deferred


def lr2_containment_check(
    query_dirs: dict[str, list[Path] | Path],
    lr2_meta: Path,
    lr2_fastas: list[Path],
    out_dir: Path,
    *,
    midas_dirs: list[Path] | None = None,
    midas_reps_tsv: Path | None = None,
    threads: int = 8,
    ani_cut: float = 99.5,
    af_query_cut: float = 95.0,
) -> dict:
    """Check `MFD_LR` (or other query tars) against `LR2` (and optionally `MIDAS_LR` selected species reps) via `skani`.
    Cuts whole-assembly duplicates at `ANI >= 99.5%` and `Align_fraction_query >= 95.0%` unless the query is circular
    and the reference is not circular (`DEC-84 (2)`)."""
    if shutil.which("skani") is None:
        raise Refused("lr2_containment_check requires skani on PATH")
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    work = out_dir / "_work"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True, exist_ok=True)

    try:
        q_dir = work / "queries"
        q_dir.mkdir()
        q_of: dict[str, tuple[str, str, bool]] = {}
        for sub, dlist in query_dirs.items():
            roots = [Path(x) for x in dlist] if isinstance(dlist, (list, tuple)) else [Path(dlist)]
            for p in _all_files_in_dirs(roots):
                if not _is_tar_archive(p):
                    continue
                with _open_tar_fast(p) as tf:
                    for m in tf:
                        if not m.isfile() or _is_macosx_meta(m.name) or not _looks_dna_fasta(m.name):
                            continue
                        gid = _stem_clean(m.name)
                        is_circ = ".bin.c." in gid.lower() or ".circ." in gid.lower()
                        ef = tf.extractfile(m)
                        assert ef is not None
                        raw = ef.read()
                        dst = q_dir / f"{sub}__{re.sub(r'[^A-Za-z0-9_.-]', '_', gid)}.fa"
                        dst.write_bytes(gzip.decompress(raw) if m.name.lower().endswith(".gz") else raw)
                        q_of[str(dst)] = (sub, gid, is_circ)

        ref_of: dict[str, tuple[str, str, bool]] = {}
        unlisted: list[str] = []
        lr2_split = _split_genomes_fast(Path(lr2_meta), [Path(x) for x in lr2_fastas], work / "ref_LR2", unlisted=unlisted)
        for g, fp in lr2_split.items():
            is_c = ".bin.c." in g.lower() or "circular" in g.lower() or ".complete." in g.lower()
            ref_of[str(fp)] = ("LR2", g, is_c)

        if midas_dirs and midas_reps_tsv is not None and Path(midas_reps_tsv).is_file():
            keep_midas, _ = _read_midas_reps_tsv(Path(midas_reps_tsv))
            m_dir = work / "ref_MIDAS_LR"
            m_dir.mkdir()
            tar_p = _find_in_dirs([Path(x) for x in midas_dirs], "midas_core_genera_hqmag.tar.gz")
            if tar_p is not None:
                with tarfile.open(tar_p, "r|*") as tf:
                    for m in tf:
                        if not m.isfile() or _is_macosx_meta(m.name) or not _looks_dna_fasta(m.name):
                            continue
                        mid = _stem_clean(m.name)
                        if mid not in keep_midas:
                            continue
                        ef = tf.extractfile(m)
                        assert ef is not None
                        raw = ef.read()
                        dst = m_dir / f"{re.sub(r'[^A-Za-z0-9_.-]', '_', mid)}.fa"
                        dst.write_bytes(gzip.decompress(raw) if m.name.lower().endswith(".gz") else raw)
                        ref_of[str(dst)] = ("MIDAS_LR", mid, ".bin.c." in mid.lower())

        q_txt = work / "q.txt"
        r_txt = work / "r.txt"
        q_txt.write_text("".join(f"{p}\n" for p in sorted(q_of)))
        r_txt.write_text("".join(f"{p}\n" for p in sorted(ref_of)))
        dist_tsv = work / "dist.tsv"

        t0 = c39_ani.child_cpu()
        if q_of and ref_of:
            subprocess.run(
                [
                    "skani", "dist", "-t", str(threads), "--min-af", "50",
                    "--ql", str(q_txt), "--rl", str(r_txt), "-o", str(dist_tsv),
                ],
                check=True,
            )
        cpu_s = round(c39_ani.child_cpu() - t0, 1)

        cut_ids: dict[str, tuple[str, float, float]] = {}
        ani96_best: dict[str, tuple[str, str, float, float]] = {}
        if dist_tsv.is_file():
            with open(dist_tsv, encoding="utf-8", newline="") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    q_inf = q_of.get(r["Query_file"])
                    r_inf = ref_of.get(r["Ref_file"])
                    if q_inf is None or r_inf is None:
                        continue
                    _, q_gid, q_circ = q_inf
                    r_st, r_gid, r_circ = r_inf
                    ani = float(r["ANI"])
                    af_q = float(r["Align_fraction_query"])
                    af_max = max(af_q, float(r["Align_fraction_ref"]))
                    if ani >= 96.0 and af_max >= 50.0:
                        prev96 = ani96_best.get(q_gid)
                        if prev96 is None or (-ani, -af_max, r_st, r_gid) < (-prev96[2], -prev96[3], prev96[0], prev96[1]):
                            ani96_best[q_gid] = (r_st, r_gid, ani, af_max)
                    if ani >= ani_cut and af_q >= af_query_cut and (not q_circ or r_circ):
                        prev_c = cut_ids.get(q_gid)
                        ref_tag = f"{r_st}:{r_gid}"
                        if prev_c is None or (-ani, -af_q, ref_tag) < (-prev_c[1], -prev_c[2], prev_c[0]):
                            cut_ids[q_gid] = (ref_tag, ani, af_q)

        make_inputs._write_tsv(
            out_dir / "containment_cuts.tsv",
            ["genome_id", "ref_genome", "ani", "af_query"],
            [(g, v[0], f"{v[1]:.2f}", f"{v[2]:.2f}") for g, v in sorted(cut_ids.items())],
        )
        make_inputs._write_tsv(
            out_dir / "ani96_hits.tsv",
            ["genome_id", "stage", "ref_genome", "ani", "af"],
            [(g, v[0], v[1], f"{v[2]:.2f}", f"{v[3]:.2f}") for g, v in sorted(ani96_best.items())],
        )
        summary = {
            "queries": len(q_of),
            "references": len(ref_of),
            "cpu_s": cpu_s,
            "ani96_matches": len(ani96_best),
            "containment_cuts": len(cut_ids),
            "cut_ids": {g: [v[0], v[1], v[2]] for g, v in sorted(cut_ids.items())},
        }
        (out_dir / "containment_summary.json").write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n")
        return summary
    finally:
        shutil.rmtree(work, ignore_errors=True)


def _read_containment_cuts_tsv(path: Path) -> dict[str, tuple[str, float, float]]:
    out: dict[str, tuple[str, float, float]] = {}
    with open(path, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["genome_id"].strip()] = (r["ref_genome"].strip(), float(r["ani"]), float(r["af_query"]))
    return out


def read_ncbi_batch6b_manifest(path: Path) -> dict[str, dict]:
    out: dict[str, dict] = {}
    with open(path, encoding="utf-8", errors="replace", newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        fields = rd.fieldnames or []
        col = "accession" if "accession" in fields else ("assembly_accession" if "assembly_accession" in fields else None)
        if col is None:
            raise Refused(f"{path}: missing accession column")
        for r in rd:
            acc = (r.get(col) or "").strip()
            if acc:
                out[acc] = {k.strip(): (v or "").strip() for k, v in r.items() if k}
    return out


def _as_mag_bin_name(acc: str) -> str:
    m = AS_MAG_BIN_RE.match(acc)
    if m is not None:
        return m.group(1)
    if "_bin_" in acc:
        left, _, right = acc.partition("_bin_")
        bin_num = right.split("_", 1)[0]
        return f"{left}_bin_{bin_num}"
    return acc.rsplit("_", 1)[0] if "_" in acc else acc


def stage_lr4ww(
    dirs: dict[str, Path | list[Path]],
    index_dir: Path,
    meta_out: Path,
    fasta_out: Path,
    *,
    root: Path | None,
    root_stages: Iterable[str],
    owner_inputs: dict[str, Path],
    later_inputs: dict[str, Path],
    inputs_home: Path,
    midas_reps_tsv: Path | None = None,
    containment_cut_ids: dict[str, tuple[str, float, float]] | None = None,
    max_stage_new_bp: int = DEFAULT_MAX_STAGE_NEW_BP,
    unrelayed_entries: Iterable[dict] | None = None,
    retrieved_at: str = LR4WW_RETRIEVED,
    work: Path | None = None,
    threads: int = 2,
    memory_limit: str = "4GB",
    workers: int = 1,
) -> dict:
    index_dir = Path(index_dir)
    if not (index_dir / "gtdb_r232.parquet").is_file() or not (index_dir / "globdb_r232.parquet").is_file():
        raise Refused(f"{index_dir} is not card C-74's index (missing gtdb_r232.parquet or globdb_r232.parquet)")

    norm_dirs: dict[str, list[Path]] = {}
    for sub in LR4WW_SUBCOHORTS:
        if sub not in dirs:
            raise Refused(f"LR4WW: missing directory mapping for {sub}")
        v = dirs[sub]
        norm_dirs[sub] = [Path(x) for x in v] if isinstance(v, (list, tuple)) else [Path(v)]

    cuts = dict(containment_cut_ids or {})
    work_dir = Path(work) if work is not None else Path(meta_out) / "_lr4ww_work"
    own_work = work is None
    work_dir.mkdir(parents=True, exist_ok=True)

    if midas_reps_tsv is not None and Path(midas_reps_tsv).is_file():
        midas_selected, deferred_rows = _read_midas_reps_tsv(Path(midas_reps_tsv))
    else:
        midas_res = select_midas_species_reps(norm_dirs["MIDAS_LR"], work_dir=work_dir / "midas_sel", threads=max(1, threads))
        midas_selected = midas_res["selected_reps"]
        deferred_rows = list(midas_res["deferred_strains"])

    spooler = _CohortSpooler("lr4ww-stage", work_dir, workers)
    unrel_skip, unrel_left = _read_unrelayed_entries(unrelayed_entries)
    spooler.skipped_members.extend(unrel_skip)
    spooler.left_out.extend(unrel_left)

    wwb_metag_dropped_lt5kb = 0
    wwb_metag_dropped_bp = 0

    try:
        # 1. MIDAS_LR: midas_core_genera_hqmag.tar.gz filtered to selected species representatives
        seen_midas: set[str] = set()
        for p in _all_files_in_dirs(norm_dirs["MIDAS_LR"]):
            if p.name == "midas_core_genera_hqmag.tar.gz":
                with _open_tar_fast(p) as tf:
                    for m in tf:
                        if m.isdir():
                            continue
                        if _is_macosx_meta(m.name) or not _looks_dna_fasta(m.name):
                            spooler.skipped_members.append(("MIDAS_LR", f"{p.name}:{m.name}", m.size, "", "not_dna_fasta"))
                            continue
                        mid = _stem_clean(m.name)
                        if mid not in midas_selected:
                            continue
                        ef = tf.extractfile(m)
                        assert ef is not None
                        with _open_maybe_compressed(ef, m.name) as stream:
                            recs = list(iter_fasta_fast(stream))
                        is_cmag = ".bin.c." in mid.lower()
                        gid = mid if mid not in spooler.contigs else f"MIDAS_{mid}"
                        genus = midas_selected[mid].get("genus", "")
                        if spooler.ingest_records(
                            "MIDAS_LR", "open", gid, f"{p.name}:{m.name}", recs,
                            kind="prokaryote", genome_kind="cMAG" if is_cmag else "HQ_MAG",
                            quality="mag_hq", tax=f"g__{genus}" if genus else "",
                            genome_flagged_circ=is_cmag,
                        ):
                            seen_midas.add(mid)
            elif p.name.endswith(".faa") or p.name.endswith(".faa.gz"):
                spooler.skipped_members.append(("MIDAS_LR", p.name, p.stat().st_size, "", "protein_fasta_not_genome_dna"))
            else:
                spooler.skipped_members.append(("MIDAS_LR", p.name, p.stat().st_size, "", "metadata_table_not_fasta"))

        missing_midas = sorted(set(midas_selected) - seen_midas)
        if missing_midas:
            raise Refused(f"MIDAS_LR: {len(missing_midas)} selected species reps missing from tarball (first: {missing_midas[0]})")

        # 2. MFD_LR: MFD-LR-drep.tar.gz (15,314 species reps minus LR2/MIDAS >=99.5% containment cuts)
        for p in _all_files_in_dirs(norm_dirs["MFD_LR"]):
            if _is_tar_archive(p):
                with _open_tar_fast(p) as tf:
                    for m in tf:
                        if m.isdir():
                            continue
                        if _is_macosx_meta(m.name) or not _looks_dna_fasta(m.name):
                            spooler.skipped_members.append(("MFD_LR", f"{p.name}:{m.name}", m.size, "", "not_dna_fasta"))
                            continue
                        mid = _stem_clean(m.name)
                        if mid in cuts:
                            ref_tag, ani_v, af_v = cuts[mid]
                            spooler.left_out.append((
                                "MFD_LR", f"{p.name}:{m.name}", f"{mid}->{ref_tag}(ANI={ani_v:.2f},AF={af_v:.2f})",
                                m.size, "lr2_or_midas_995_containment_duplicate",
                            ))
                            continue
                        ef = tf.extractfile(m)
                        assert ef is not None
                        with _open_maybe_compressed(ef, m.name) as stream:
                            recs = list(iter_fasta_fast(stream))
                        is_cmag = ".bin.c." in mid.lower()
                        gid = mid if mid not in spooler.contigs else f"MFD_{mid}"
                        spooler.ingest_records(
                            "MFD_LR", "open", gid, f"{p.name}:{m.name}", recs,
                            kind="prokaryote", genome_kind="cMAG" if is_cmag else "LR_MAG",
                            quality="mag_hq" if is_cmag else "mag_mq",
                            genome_flagged_circ=is_cmag,
                        )
            else:
                spooler.skipped_members.append(("MFD_LR", p.name, p.stat().st_size, "", "not_genome_tarball"))

        # 3. WWV1: AS_MAGs.fa (prok MAG bins) + AS_vOTUs.fa (DNA viruses) + WVDB_v1.0.fasta (RNA -> left_out for C-50)
        for p in _all_files_in_dirs(norm_dirs["WWV1"]):
            if p.name == "AS_MAGs.fa":
                # Stream AS_MAGs.fa, grouping contigs by `<Sample>_bin_<N>` in bounded memory (spans on spool)
                bin_cus: dict[str, list[bytes]] = defaultdict(list)
                bin_lens: dict[str, array.array] = defaultdict(lambda: array.array("I"))
                bin_screen_seqs: dict[str, list[bytes]] = defaultdict(list)
                bin_screen_bp: Counter[str] = Counter()
                mg = magic_format(p)
                ctx = _open_gzip_fast(p) if mg == "gzip" else open(p, "rb")
                with ctx as stream:
                    for racc, hdr, seq, width in iter_fasta_fast(stream):
                        if not seq or seq.translate(None, IUPAC_BYTES):
                            spooler.left_out.append(("WWV1", p.name, racc, len(seq), "non_iupac_or_empty"))
                            continue
                        bname = _as_mag_bin_name(racc)
                        gid = f"WWV1_{bname}" if bname in spooler.contigs else bname
                        cu = ids.contig_uid(seq)
                        if bool(CIRCULAR_RE.search(hdr)):
                            spooler.shared_circ_any.add(cu)
                        off = spooler.spool_fh.tell()
                        first_tok = hdr.split(None, 1)[0] if hdr.strip() else ""
                        prefixed = hdr if (first_tok.startswith(gid + "_") or first_tok == gid) else f"{gid}|{hdr}"
                        formatted = b"\n".join(fasta.format_record(prefixed, seq, width)) + b"\n"
                        spooler.spool_fh.write(formatted)
                        spooler._spool_written_since_fadvise += len(formatted)
                        if spooler._spool_written_since_fadvise >= FADVISE_STEP:
                            spooler.spool_fh.flush()
                            _drop_cache(spooler.spool_fh.fileno())
                            spooler._spool_written_since_fadvise = 0
                        spooler.spool_spans[gid].append((off, len(formatted)))
                        bin_cus[gid].append(cu)
                        bin_lens[gid].append(len(seq))
                        spooler.part_writer.add(cu, len(seq))
                        if bin_screen_bp[gid] < 500_000:
                            bin_screen_seqs[gid].append(seq)
                            bin_screen_bp[gid] += len(seq)
                for gid in sorted(bin_cus):
                    cus = bin_cus[gid]
                    lens = bin_lens[gid]
                    dedup_n = len(dict.fromkeys(cus))
                    is_comp = dedup_n == 1 and cus[0] in spooler.shared_circ_any
                    spooler.contigs[gid] = (b"".join(cus), lens)
                    spooler.ginfo[gid] = {
                        "subcohort": "WWV1",
                        "category": "open",
                        "kind": "prokaryote",
                        "genome_kind": "AS_MAG",
                        "quality": "complete" if is_comp else "mag_mq",
                        "accession": "",
                        "taxonomy": "",
                        "completeness": "",
                        "contamination": "",
                    }
                    spooler.order_gids.append(gid)
                    spooler.submit_screen(gid, bin_screen_seqs.pop(gid, []), "", "prokaryote")
            elif p.name == "AS_vOTUs.fa":
                mg = magic_format(p)
                ctx = _open_gzip_fast(p) if mg == "gzip" else open(p, "rb")
                with ctx as stream:
                    for racc, hdr, seq, width in iter_fasta_fast(stream):
                        base_id = racc or "WWV1_vOTU"
                        gid = base_id if base_id not in spooler.contigs else f"WWV1_vOTU_{base_id}"
                        k = 2
                        while gid in spooler.contigs:
                            gid = f"WWV1_vOTU_{base_id}_{k}"
                            k += 1
                        spooler.ingest_records(
                            "WWV1", "open", gid, f"{p.name}:{racc}",
                            [(racc, hdr, seq, width)],
                            kind="virus", genome_kind="vOTU", quality="contig",
                            genome_flagged_circ=False,
                        )
            elif p.name == "WVDB_v1.0.fasta":
                mg = magic_format(p)
                ctx = _open_gzip_fast(p) if mg == "gzip" else open(p, "rb")
                with ctx as stream:
                    for racc, _, seq, _ in iter_fasta_fast(stream):
                        spooler.left_out.append(("WWV1", p.name, racc, len(seq), "wwv1_rna_virus_for_c50"))
            elif p.name == "AS_vPCs.fa" or p.name.lower().endswith((".faa", ".faa.gz")):
                spooler.skipped_members.append(("WWV1", p.name, p.stat().st_size, "", "protein_fasta_not_genome_dna"))
            else:
                spooler.skipped_members.append(("WWV1", p.name, p.stat().st_size, "", "metadata_table_not_fasta"))

        # 4. WWB_HIC: PRJNA974210 (binned MAGs, kept whole) + PRJNA1295499 (unbinned wastewater metagenomes, >= 5 kb)
        wwb_asm_dirs = [Path(d) / "assemblies" for d in norm_dirs["WWB_HIC"] if (Path(d) / "assemblies").is_dir()]
        man_mags_p = _find_in_dirs(norm_dirs["WWB_HIC"], "MANIFEST_WWB_HIC_PRJNA974210.tsv")
        man_metag_p = _find_in_dirs(norm_dirs["WWB_HIC"], "MANIFEST_WWB_HIC_PRJNA1295499.tsv")
        if man_mags_p is None and man_metag_p is None:
            raise Refused("WWB_HIC: missing MANIFEST_WWB_HIC_PRJNA974210.tsv and MANIFEST_WWB_HIC_PRJNA1295499.tsv")

        def _find_asm_fna(acc: str) -> Path:
            for ad in wwb_asm_dirs:
                matches = sorted(ad.glob(f"{acc}*_genomic.fna.gz")) + sorted(ad.glob(f"{acc}*.fna.gz"))
                if matches:
                    return matches[0]
            raise Refused(f"WWB_HIC: missing assembly FASTA for {acc} in {wwb_asm_dirs}")

        if man_mags_p is not None:
            mags_meta = read_ncbi_batch6b_manifest(man_mags_p)
            for acc in sorted(mags_meta):
                fna_gz = _find_asm_fna(acc)
                org = mags_meta[acc].get("organism_name", "")
                lvl = mags_meta[acc].get("assembly_level", "").lower()
                qual = "complete" if "complete" in lvl else ("scaffold" if "scaffold" in lvl else "mag_mq")
                with _open_gzip_fast(fna_gz) as gfh:
                    recs = list(iter_fasta_fast(gfh))
                gid = acc if acc not in spooler.contigs else f"WWB_HIC_{acc}"
                spooler.ingest_records(
                    "WWB_HIC", "open", gid, fna_gz.name, recs,
                    kind="prokaryote", genome_kind="HiC_MAG", quality=qual,
                    tax=org, accession=acc, insdc_verbatim=True,
                )

        if man_metag_p is not None:
            metag_meta = read_ncbi_batch6b_manifest(man_metag_p)
            for acc in sorted(metag_meta):
                fna_gz = _find_asm_fna(acc)
                with _open_gzip_fast(fna_gz) as gfh:
                    for racc, hdr, seq, width in iter_fasta_fast(gfh):
                        if not seq or seq.translate(None, IUPAC_BYTES):
                            spooler.left_out.append(("WWB_HIC", fna_gz.name, racc, len(seq), "non_iupac_or_empty"))
                            continue
                        if len(seq) < METAGENOME_MIN_CONTIG_BP:
                            wwb_metag_dropped_lt5kb += 1
                            wwb_metag_dropped_bp += len(seq)
                            continue
                        gid = f"{acc}_{racc}"
                        if gid in spooler.contigs:
                            k = 2
                            while f"{gid}_{k}" in spooler.contigs:
                                k += 1
                            gid = f"{gid}_{k}"
                        spooler.ingest_records(
                            "WWB_HIC", "open", gid, f"{fna_gz.name}:{racc}",
                            [(racc, hdr, seq, width)],
                            kind="prokaryote", genome_kind="wastewater_metagenome_contig",
                            quality="contig", accession=acc, insdc_verbatim=True,
                            skip_screen_under_100kb=True,
                        )

        if wwb_metag_dropped_lt5kb:
            spooler.left_out.append((
                "WWB_HIC",
                f"PRJNA1295499({wwb_metag_dropped_lt5kb}_contigs_lt5kb)",
                "PRJNA1295499",
                wwb_metag_dropped_bp,
                "unbinned_metagenome_contig_lt_5000bp_dec60",
            ))

        for p in _all_files_in_dirs(norm_dirs["WWB_HIC"]):
            if not p.name.startswith("MANIFEST_WWB_HIC_"):
                spooler.skipped_members.append(("WWB_HIC", p.name, p.stat().st_size, "", "metadata_table_not_fasta"))

        spooler.finish_ingest()
        sub_prio = {s: i for i, s in enumerate(LR4WW_SUBCOHORTS)}
        rep = spooler.emit_stages(
            LR4WW,
            _fasta_names_for_lr4ww_stage,
            _source_meta_for_lr4ww_stage(retrieved_at),
            index_dir,
            Path(meta_out),
            Path(fasta_out),
            root=root,
            root_stages=root_stages,
            owner_inputs=owner_inputs,
            later_inputs=later_inputs,
            inputs_home=Path(inputs_home),
            max_stage_new_bp=max_stage_new_bp,
            threads=threads,
            memory_limit=memory_limit,
            subcohort_priority=sub_prio,
            deferred_filename="LR4WW_left_for_later.tsv.gz",
            deferred_rows=deferred_rows,
        )
        rep["midas_staged_reps"] = len(seen_midas)
        rep["midas_deferred_strains"] = len(deferred_rows)
        rep["mfd_containment_cuts"] = len(cuts)
        rep["wwb_metag_contigs_lt5kb_dropped"] = wwb_metag_dropped_lt5kb
        rep["wwb_metag_bp_lt5kb_dropped"] = wwb_metag_dropped_bp
        return rep
    finally:
        spooler.close()
        if own_work:
            shutil.rmtree(work_dir, ignore_errors=True)


# ==================================================================================================================
# 6. `skani` >= 96% ANI / >= 50% AF check against held stages (`stage-ani`, recorded per DEC-84 (2))
# ==================================================================================================================


def _split_genomes_fast(
    meta: Path,
    fasta_paths: list[Path] | Path,
    out_dir: Path,
    *,
    keep: set[str] | None = None,
    unlisted: list[str] | None = None,
) -> dict[str, Path]:
    paths = [Path(fasta_paths)] if isinstance(fasta_paths, (str, Path)) else [Path(p) for p in fasta_paths]
    rec_tsv = c81._records_tsv(Path(meta))
    first: dict[bytes, str] = {}
    with (_open_gzip_fast(rec_tsv) if str(rec_tsv).endswith(".gz") else open(rec_tsv, "rb")) as rraw, io.TextIOWrapper(
        rraw, encoding="utf-8", errors="replace"
    ) as fh:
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

    out_dir.mkdir(parents=True, exist_ok=True)
    files: dict[str, Path] = {}
    used: set[str] = set()
    handles: dict[str, io.BufferedWriter] = {}
    try:
        for p in paths:
            is_gz = magic_format(p) == "gzip"
            ctx = _open_gzip_fast(p) if is_gz else open(p, "rb")
            with ctx as fstream:
                for acc, _, seq, _ in iter_fasta_fast(fstream):
                    g = first.get(ids.contig_uid(seq))
                    if g is None:
                        if unlisted is None and keep is None:
                            raise Refused(f"{p}: record {acc} is in no genome of {rec_tsv}")
                        if unlisted is not None and keep is None:
                            unlisted.append(acc)
                        continue
                    if g not in files:
                        fname = re.sub(r"[^A-Za-z0-9_.-]", "_", g) + ".fna"
                        if fname in used:
                            raise Refused(f"two genomes would share the file {fname}")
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


def stage_ani(
    meta: Path,
    fasta_paths: list[Path],
    out: Path,
    *,
    whole: dict[str, tuple[Path, list[Path]]],
    by_genus: dict[str, tuple[Path, list[Path]]] | None = None,
    taxonomy_tsv: Path | None = None,
    archaea: tuple[Path, Path] | None = None,
    threads: int = 8,
    work_dir: Path | None = None,
    ref_cache_dir: Path | None = None,
) -> dict:
    """Record `skani` >= 96% ANI / >= 50% larger AF matches against held stages without removing any genome (DEC-84 (2))."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    work = Path(work_dir) if work_dir is not None else (out / "work")
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True, exist_ok=True)

    try:
        prok_keep: set[str] | None = None
        st_tsv = Path(meta) / "r232_status.tsv"
        if st_tsv.is_file():
            prok_keep = {
                r["genome"]
                for r in c81._rows_tsv(st_tsv)
                if r.get("kind", "prokaryote") == "prokaryote"
                and r.get("genome_kind", "") != "wastewater_metagenome_contig"
            }
        q_files = _split_genomes_fast(Path(meta), [Path(x) for x in fasta_paths], work / "Q", keep=prok_keep)
        q_raw_txt = work / "q_raw.txt"
        q_raw_txt.write_text("".join(f"{p}\n" for p in sorted(map(str, q_files.values()))))
        query_of = {str(p): g for g, p in q_files.items()}

        q_sketch_dir = work / "Q_sketch"
        t_sk0 = c39_ani.child_cpu()
        if q_files:
            subprocess.run(
                ["skani", "sketch", "--separate-sketches", "-t", str(threads), "-l", str(q_raw_txt), "-o", str(q_sketch_dir)],
                check=True,
            )
        sketch_cpu_s = round(c39_ani.child_cpu() - t_sk0, 1)
        shutil.rmtree(work / "Q", ignore_errors=True)
        q_sketches = sorted(map(str, q_sketch_dir.glob("*.sketch"))) if q_sketch_dir.is_dir() else []
        (work / "q.txt").write_text("".join(f"{p}\n" for p in q_sketches))

        genera = {c81.genus_of(r["taxonomy"]) for r in c81._rows_tsv(Path(meta) / "r232_status.tsv")} - {""}
        groups: list[tuple[str, tuple[str, object]]] = [(n, ("whole", v)) for n, v in whole.items()]
        if by_genus:
            groups += [(n, ("genus", v)) for n, v in by_genus.items()]
        if archaea is not None:
            groups.append(("r226_archaea", ("archaea", archaea)))
        keep = c81.genus_genomes(taxonomy_tsv, genera) if (by_genus and taxonomy_tsv is not None) else set()

        res: dict = {
            "queries": len(q_files),
            "queries_sketched": len(q_sketches),
            "query_sketch_cpu_s": sketch_cpu_s,
            "genera": len(genera),
            "threads": threads,
            "threshold": {"ani_min": c81.ANI_SAG, "af_min_larger_of_two": c81.AF_SAG},
            "groups": {},
        }
        hits_all: list[dict[str, dict]] = []
        for name, (kind, v) in groups:
            if kind == "whole" and ref_cache_dir is not None:
                cdir = Path(ref_cache_dir) / name
                cjson = cdir / "meta.json"
                csk = cdir / "sketches"
                if cjson.is_file() and csk.is_dir():
                    cm = json.loads(cjson.read_text(encoding="utf-8"))
                    ref_of = {k: (name, g) for k, g in cm["ref_of"].items()}
                    r_targets = list(cm["sketches"])
                    entry: dict = {
                        "kind": kind,
                        "references": int(cm["references"]),
                        "records_in_no_genome": int(cm["records_in_no_genome"]),
                        "cached": True,
                    }
                else:
                    shutil.rmtree(cdir, ignore_errors=True)
                    fa_tmp = cdir / "fa"
                    unlisted_c: list[str] = []
                    files_c = _split_genomes_fast(v[0], v[1], fa_tmp, unlisted=unlisted_c)
                    ref_map = {str(p): g for g, p in files_c.items()}
                    ref_of = {k: (name, g) for k, g in ref_map.items()}
                    r_targets = []
                    sketch_ref_cpu = 0.0
                    if files_c:
                        raw_r = cdir / "r_raw.txt"
                        raw_r.write_text("".join(f"{p}\n" for p in sorted(ref_map)))
                        t_rs0 = c39_ani.child_cpu()
                        subprocess.run(
                            ["skani", "sketch", "--separate-sketches", "-t", str(threads), "-l", str(raw_r), "-o", str(csk)],
                            check=True,
                        )
                        sketch_ref_cpu = round(c39_ani.child_cpu() - t_rs0, 1)
                        raw_r.unlink(missing_ok=True)
                        r_targets = sorted(map(str, csk.glob("*.sketch"))) if csk.is_dir() else []
                    else:
                        csk.mkdir(parents=True, exist_ok=True)
                    shutil.rmtree(fa_tmp, ignore_errors=True)
                    part_j = cdir / ".meta.json.partial"
                    part_j.write_text(json.dumps({
                        "references": len(files_c),
                        "records_in_no_genome": len(unlisted_c),
                        "ref_of": ref_map,
                        "sketches": r_targets,
                    }), encoding="utf-8")
                    os.replace(part_j, cjson)
                    entry = {
                        "kind": kind,
                        "references": len(files_c),
                        "records_in_no_genome": len(unlisted_c),
                        "ref_sketch_cpu_s": sketch_ref_cpu,
                        "cached": False,
                    }
                if r_targets and q_sketches:
                    rlist = work / f"r_{name}.txt"
                    rlist.write_text("".join(f"{p}\n" for p in r_targets))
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
                res["groups"][name] = entry
                continue

            d = work / f"ref_{name}"
            unlisted: list[str] = []
            if kind == "archaea":
                files = c81.archaea_refs(v[0], v[1], genera, d)
            else:
                files = _split_genomes_fast(v[0], v[1], d, keep=keep if kind == "genus" else None, unlisted=unlisted)
            ref_of = {str(p): (name, g) for g, p in files.items()}
            entry = {"kind": kind, "references": len(files), "records_in_no_genome": len(unlisted)}
            if files and q_sketches:
                rlist = work / f"r_{name}.txt"
                rlist.write_text("".join(f"{p}\n" for p in sorted(ref_of)))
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


# ==================================================================================================================
# 7. CLI
# ==================================================================================================================


def _add_common_stage_args(p: argparse.ArgumentParser) -> None:
    p.add_argument("--root", type=Path, default=None)
    p.add_argument("--root-stages", default=",".join(ROOT_STAGES))
    p.add_argument("--chain-home", type=Path, default=None, help="r26.11.4 stage inputs home (/tmp/if2453/s2/inputs)")
    p.add_argument("--with-r26-12-1-defaults", action="store_true")
    p.add_argument("--with-r26-12-2-prior-defaults", action="store_true",
                   help="include merged r26.12.2 prior stages (O4, GV2, HROM1, JGIUG1, PROMGE1, BBSAG1) in owner_inputs")
    p.add_argument("--owner", action="append", default=[], metavar="NAME=DIR")
    p.add_argument("--later", action="append", default=[], metavar="NAME=DIR")
    p.add_argument("--inputs-home", type=Path, default=Path("/tmp/if2453/s2/inputs"))
    p.add_argument("--max-stage-new-bp", type=int, default=DEFAULT_MAX_STAGE_NEW_BP)
    p.add_argument("--unrelayed-tsv", type=Path, default=None)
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
    if a.with_r26_12_2_prior_defaults:
        for s in R26_12_2_PRIOR_STAGES:
            owners[s] = Path(DEFAULT_R26_12_2_PRIOR_DIRS[s])
    for k, v in c81._pairs(a.owner, "--owner").items():
        owners[k] = Path(v)
    later = {k: Path(v) for k, v in c81._pairs(a.later, "--later").items()}
    return root_stages, owners, later


def _load_unrelayed_tsv(path: Path | None) -> list[dict]:
    if path is None:
        return []
    out: list[dict] = []
    with open(path, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out.append({
                "subcohort": r["subcohort"].strip(),
                "member": r["member"].strip(),
                "bytes": int(r["bytes"]),
                "sha256": r.get("sha256", "").strip(),
                "reason": r["reason"].strip(),
            })
    return out


def _parse_dir_pairs(items: list[str]) -> dict[str, list[Path]]:
    out: dict[str, list[Path]] = {}
    for item in items:
        k, sep, v = item.partition("=")
        if not sep or not k or not v:
            raise Refused(f"--dir {item!r}: expected SUB=DIR")
        out.setdefault(k, []).append(Path(v))
    return out


def _parse_group_sets(items: list[str], what: str) -> dict[str, tuple[Path, list[Path]]]:
    out: dict[str, tuple[Path, list[Path]]] = {}
    for k, v in c81._pairs(items, what).items():
        m, sep, fas = v.partition(":")
        if not sep or not m or not fas:
            raise Refused(f"{what} {k}={v}: expected NAME=META_DIR:FASTA[,FASTA]")
        out[k] = (Path(m), [Path(x) for x in fas.split(",") if x])
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Card C-90: stage LR3 and LR4WW cohorts")
    sub = ap.add_subparsers(dest="cmd", required=True)

    pc = sub.add_parser("census")
    pc.add_argument("paths", nargs="+", type=Path)
    pc.add_argument("--out", type=Path, default=None)

    pl3 = sub.add_parser("lr3-stage")
    pl3.add_argument("--dir", action="append", default=[], metavar="SUB=DIR")
    pl3.add_argument("--emerge-novel-tsv", type=Path, required=True)
    pl3.add_argument("--index-dir", type=Path, required=True)
    pl3.add_argument("--meta-out", type=Path, required=True)
    pl3.add_argument("--fasta-out", type=Path, required=True)
    pl3.add_argument("--include-emerge-illumina-mq", action="store_true")
    pl3.add_argument("--retrieved-compost", default=LR3_RETRIEVED_COMPOST)
    pl3.add_argument("--retrieved-open", default=LR3_RETRIEVED_OPEN)
    _add_common_stage_args(pl3)

    pmr = sub.add_parser("midas-reps")
    pmr.add_argument("--dir", action="append", required=True, type=Path)
    pmr.add_argument("--out-tsv", type=Path, required=True)
    pmr.add_argument("--work", type=Path, default=None)
    pmr.add_argument("--threads", type=int, default=8)

    plc = sub.add_parser("lr2-containment")
    plc.add_argument("--mfd-dir", action="append", required=True, type=Path)
    plc.add_argument("--lr2-meta", type=Path, required=True)
    plc.add_argument("--lr2-fasta", action="append", required=True, type=Path)
    plc.add_argument("--midas-dir", action="append", default=[], type=Path)
    plc.add_argument("--midas-reps-tsv", type=Path, default=None)
    plc.add_argument("--out-dir", type=Path, required=True)
    plc.add_argument("--threads", type=int, default=8)

    pl4 = sub.add_parser("lr4ww-stage")
    pl4.add_argument("--dir", action="append", default=[], metavar="SUB=DIR")
    pl4.add_argument("--index-dir", type=Path, required=True)
    pl4.add_argument("--meta-out", type=Path, required=True)
    pl4.add_argument("--fasta-out", type=Path, required=True)
    pl4.add_argument("--midas-reps-tsv", type=Path, default=None)
    pl4.add_argument("--containment-cuts-tsv", type=Path, default=None)
    pl4.add_argument("--retrieved-at", default=LR4WW_RETRIEVED)
    _add_common_stage_args(pl4)

    psa = sub.add_parser("stage-ani")
    psa.add_argument("meta", type=Path)
    psa.add_argument("out", type=Path)
    psa.add_argument("--fasta", action="append", required=True, type=Path)
    psa.add_argument("--whole", action="append", default=[], metavar="NAME=META_DIR:FASTA[,FASTA]")
    psa.add_argument("--by-genus", action="append", default=[], metavar="NAME=META_DIR:FASTA[,FASTA]")
    psa.add_argument("--taxonomy", type=Path, default=None)
    psa.add_argument("--archaea", default="", metavar="FASTA:LIST_TSV")
    psa.add_argument("--threads", type=int, default=8)
    psa.add_argument("--work", type=Path, default=None)
    psa.add_argument("--ref-cache-dir", type=Path, default=None)
    psa.add_argument("--report-out", type=Path, default=None)

    a = ap.parse_args(argv)
    try:
        if a.cmd == "census":
            rep = census(a.paths)
            txt = json.dumps(rep, indent=1, sort_keys=True)
            if a.out is not None:
                a.out.parent.mkdir(parents=True, exist_ok=True)
                a.out.write_text(txt + "\n")
            print(txt)
            return 0

        if a.cmd == "midas-reps":
            res = select_midas_species_reps(a.dir, a.out_tsv, work_dir=a.work, threads=a.threads)
            print(json.dumps({"total_mags": res["total_mags"], "genera": res["genera"],
                              "reps_count": res["reps_count"], "deferred_count": res["deferred_count"]}, indent=1))
            return 0

        if a.cmd == "lr2-containment":
            res = lr2_containment_check(
                {"MFD_LR": a.mfd_dir}, a.lr2_meta, a.lr2_fasta, a.out_dir,
                midas_dirs=a.midas_dir or None, midas_reps_tsv=a.midas_reps_tsv, threads=a.threads,
            )
            print(json.dumps(res, indent=1, sort_keys=True))
            return 0

        if a.cmd == "stage-ani":
            arc = None
            if a.archaea:
                fa, sep, lst = a.archaea.partition(":")
                if not sep or not fa or not lst:
                    raise Refused(f"--archaea {a.archaea}: expected FASTA:LIST_TSV")
                arc = (Path(fa), Path(lst))
            rep = stage_ani(
                a.meta, a.fasta, a.out,
                whole=_parse_group_sets(a.whole, "--whole"),
                by_genus=_parse_group_sets(a.by_genus, "--by-genus"),
                taxonomy_tsv=a.taxonomy, archaea=arc, threads=a.threads, work_dir=a.work,
                ref_cache_dir=a.ref_cache_dir,
            )
            txt = json.dumps(rep, indent=1, sort_keys=True)
            if a.report_out is not None:
                a.report_out.parent.mkdir(parents=True, exist_ok=True)
                a.report_out.write_text(txt + "\n")
            print(txt)
            return 0

        root_stages, owners, later = _resolve_owners_and_later(a)
        unrel = _load_unrelayed_tsv(a.unrelayed_tsv)
        if a.cmd == "lr3-stage":
            rep = stage_lr3(
                _parse_dir_pairs(a.dir), a.emerge_novel_tsv, a.index_dir, a.meta_out, a.fasta_out,
                root=a.root, root_stages=root_stages, owner_inputs=owners, later_inputs=later,
                inputs_home=a.inputs_home, emerge_hq_and_lr_only=not a.include_emerge_illumina_mq,
                max_stage_new_bp=a.max_stage_new_bp, unrelayed_entries=unrel,
                retrieved_compost=a.retrieved_compost, retrieved_open=a.retrieved_open,
                work=a.work, threads=a.threads, memory_limit=a.memory_limit, workers=a.workers,
            )
        else:
            cuts = _read_containment_cuts_tsv(a.containment_cuts_tsv) if a.containment_cuts_tsv else {}
            rep = stage_lr4ww(
                _parse_dir_pairs(a.dir), a.index_dir, a.meta_out, a.fasta_out,
                root=a.root, root_stages=root_stages, owner_inputs=owners, later_inputs=later,
                inputs_home=a.inputs_home, midas_reps_tsv=a.midas_reps_tsv, containment_cut_ids=cuts,
                max_stage_new_bp=a.max_stage_new_bp, unrelayed_entries=unrel,
                retrieved_at=a.retrieved_at, work=a.work, threads=a.threads,
                memory_limit=a.memory_limit, workers=a.workers,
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
