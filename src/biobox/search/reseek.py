"""Candidate-stage 3D structural homology follow-up via Reseek v3 (card W-47; SD-04, SD-21, S-04, MR-12).

Searches folded query structures (`<32-hex-protein_uid>.{pdb,cif,mmcif,cal,bca}` or a manifest TSV) against
external `.bcb` target structure databases (`AFDB50`, `BFVD`, `PDB100`, etc.) across calibrated statistical
models `{family, superfamily, fold}` and speed modes `{fast, sensitive}` (Edgar 2026, bioRxiv
10.64898/2026.07.24.740611v1), invoking `reseek` strictly as an isolated child process per bounded
(`<= 200` CPU-min) `(query_shard, db_key, model_standard)` task (AGENTS §4.1, §7.2, §8).

Outputs are written outside the data root (`--out DIR`) with explicit PyArrow schemas defined here (never
modifying `src/biobox/registry/schemas.py` or schema locks):
  queries.parquet / queries.tsv
  databases.parquet / databases.tsv
  struct_hits.parquet / struct_hits.tsv
  protein_hits.parquet
  orf_hits.parquet / orf_hits.tsv
  coverage.json, RUN, README.txt
plus `<runs>/run=<run_id>/run.parquet` (`recipe = "reseek.v1"`) and `reseek_hits.parquet`.
"""

from __future__ import annotations

import bisect
import concurrent.futures
import hashlib
import json
import math
import os
import re
import resource
import shlex
import shutil
import socket
import subprocess
import sys
import time
from collections import defaultdict
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable, Mapping

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from blake3 import blake3

from biobox import catalog, ids, provenance
from biobox.l1.domains import Z_PROT
from biobox.l1.genecall import GENE_CALL_VERSION
from biobox.registry.schemas import TABLES, UID, table
from biobox.search import arrays, export, nbr, pack, runner

RESEEK_RECIPE = "reseek.v1"
STANDARDS = ("family", "superfamily", "fold")
MODES = ("fast", "sensitive")
EXPAND_LEVELS = ("none", "nr90", "nr50")

# Edgar (2026, bioRxiv 10.64898/2026.07.24.740611v1) Table 1 (published: AFDB50 = 54,000,000 structures,
# 1,000 queries on 64 threads Intel Xeon 6978P -> 61 min fast [6.6 GB RAM], 240 min sensitive [6.7 GB RAM];
# derived per-query CPU-minutes per 54M targets: 61*64/1000 = 3.904 -> 3.90 fast, 240*64/1000 = 15.36 sensitive).
EDGAR2026_REF_TARGETS = 54_000_000
EDGAR2026_CPU_MIN_PER_QUERY = {"fast": 3.90, "sensitive": 15.36}
# Fallback compressed .bcb byte density (~1.5 KiB/structure, estimate) when --db-structures KEY=N is omitted.
BCB_BYTES_PER_STRUCTURE_EST = 1536

DEFAULT_MAX_SUBSTEP_CPU_MIN = 200.0
ROW_GROUP_ROWS = 122_880
RESEEK_NAME_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
DB_KEY_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
HEX32_RE = re.compile(r"^[0-9a-fA-F]{32}$")
RESEEK_COLUMNS = "query+target+qlo+qhi+tlo+thi+ql+tl+pctid+ts+pvalue+evalue+aq+lddt+dali+cigar"

_AA3_TO_1 = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "MSE": "M", "ASN": "N", "PRO": "P", "GLN": "Q",
    "ARG": "R", "SER": "S", "THR": "T", "VAL": "V", "TRP": "W",
    "TYR": "Y", "SEC": "U", "PYL": "O", "UNK": "X",
}

_FORMAT_BY_SUFFIX = {
    ".pdb": "pdb",
    ".cif": "cif",
    ".mmcif": "cif",
    ".cal": "cal",
    ".bca": "bca",
}


class ReseekError(ValueError):
    """Refusal or child-process failure in `bio-box search reseek` (exit 2)."""


class ReseekStopped(RuntimeError):
    """Raised when `<root>/STOP` is observed before or between shard tasks (exit 75)."""


# --- Explicit PyArrow schemas (never modifying schemas.py) ----------------------------------------------

QUERIES_SCHEMA = pa.schema([
    pa.field("protein_uid", UID, nullable=False),
    pa.field("structure_path", pa.string(), nullable=False),
    pa.field("structure_format", pa.string(), nullable=False),
    pa.field("structure_sha256", pa.string(), nullable=False),
    pa.field("n_residues", pa.uint32(), nullable=False),
    pa.field("plddt_mean", pa.float32(), nullable=True),
    pa.field("seq_verified", pa.bool_(), nullable=False),
    pa.field("n_struct_hits", pa.uint64(), nullable=False),
    pa.field("n_expanded_proteins", pa.uint64(), nullable=False),
    pa.field("n_hit_orfs", pa.uint64(), nullable=False),
])

DATABASES_SCHEMA = pa.schema([
    pa.field("db_key", pa.string(), nullable=False),
    pa.field("db_path", pa.string(), nullable=False),
    pa.field("db_bytes", pa.uint64(), nullable=False),
    pa.field("db_sha256", pa.string(), nullable=False),
    pa.field("n_structures", pa.uint64(), nullable=False),
    pa.field("n_structures_is_estimate", pa.bool_(), nullable=False),
    pa.field("n_struct_hits", pa.uint64(), nullable=False),
])

STRUCT_HITS_SCHEMA = pa.schema([
    pa.field("query_protein_uid", UID, nullable=False),
    pa.field("db_key", pa.string(), nullable=False),
    pa.field("model_standard", pa.string(), nullable=False),
    pa.field("target_id", pa.string(), nullable=False),
    pa.field("qstart", pa.uint32(), nullable=False),
    pa.field("qend", pa.uint32(), nullable=False),
    pa.field("qlen", pa.uint32(), nullable=False),
    pa.field("tstart", pa.uint32(), nullable=False),
    pa.field("tend", pa.uint32(), nullable=False),
    pa.field("tlen", pa.uint32(), nullable=False),
    pa.field("qcov", pa.float32(), nullable=False),
    pa.field("tcov", pa.float32(), nullable=False),
    pa.field("pct_identity", pa.float32(), nullable=False),
    pa.field("ts", pa.float32(), nullable=False),
    pa.field("pvalue", pa.float64(), nullable=False),
    pa.field("evalue", pa.float64(), nullable=False),
    pa.field("aq", pa.float32(), nullable=True),
    pa.field("lddt", pa.float32(), nullable=True),
    pa.field("dali_score", pa.float32(), nullable=True),
    pa.field("cigar", pa.string(), nullable=True),
    pa.field("best_for_query_db", pa.bool_(), nullable=False),
])

PROTEIN_HITS_SCHEMA = pa.schema([
    pa.field("protein_uid", UID, nullable=False),
    pa.field("rep_protein_uid", UID, nullable=False),
    pa.field("is_folded_rep", pa.bool_(), nullable=False),
    pa.field("expand_level", pa.string(), nullable=False),
    pa.field("db_key", pa.string(), nullable=False),
    pa.field("model_standard", pa.string(), nullable=False),
    pa.field("target_id", pa.string(), nullable=False),
    pa.field("qstart", pa.uint32(), nullable=False),
    pa.field("qend", pa.uint32(), nullable=False),
    pa.field("qlen", pa.uint32(), nullable=False),
    pa.field("tstart", pa.uint32(), nullable=False),
    pa.field("tend", pa.uint32(), nullable=False),
    pa.field("tlen", pa.uint32(), nullable=False),
    pa.field("qcov", pa.float32(), nullable=False),
    pa.field("tcov", pa.float32(), nullable=False),
    pa.field("pct_identity", pa.float32(), nullable=False),
    pa.field("ts", pa.float32(), nullable=False),
    pa.field("pvalue", pa.float64(), nullable=False),
    pa.field("evalue", pa.float64(), nullable=False),
    pa.field("aq", pa.float32(), nullable=True),
    pa.field("lddt", pa.float32(), nullable=True),
    pa.field("dali_score", pa.float32(), nullable=True),
    pa.field("cigar", pa.string(), nullable=True),
    pa.field("best_for_query_db", pa.bool_(), nullable=False),
])

ORF_HITS_SCHEMA = pa.schema([
    pa.field("contig_uid", UID, nullable=False),
    pa.field("start", pa.int64(), nullable=False),
    pa.field("end", pa.int64(), nullable=False),
    pa.field("strand", pa.int8(), nullable=False),
    pa.field("feature_uid", UID, nullable=False),
    pa.field("ordinal", pa.uint32(), nullable=False),
    pa.field("tape_version", pa.string(), nullable=False),
    pa.field("contig_accession", pa.string(), nullable=True),
    pa.field("contig_len", pa.int64(), nullable=False),
    pa.field("is_circular", pa.bool_(), nullable=False),
    pa.field("genetic_code", pa.uint8(), nullable=True),
    pa.field("stage", pa.string(), nullable=False),
    pa.field("genome_kind", pa.string(), nullable=True),
    pa.field("taxonomy", pa.string(), nullable=True),
    pa.field("protein_uid", UID, nullable=False),
    pa.field("rep_protein_uid", UID, nullable=False),
    pa.field("is_folded_rep", pa.bool_(), nullable=False),
    pa.field("nr90_uid", UID, nullable=True),
    pa.field("nr50_uid", UID, nullable=True),
    pa.field("domain_state", pa.string(), nullable=False),
    pa.field("pfam_architecture", pa.string(), nullable=True),
    pa.field("db_key", pa.string(), nullable=False),
    pa.field("model_standard", pa.string(), nullable=False),
    pa.field("target_id", pa.string(), nullable=False),
    pa.field("qstart", pa.uint32(), nullable=False),
    pa.field("qend", pa.uint32(), nullable=False),
    pa.field("qlen", pa.uint32(), nullable=False),
    pa.field("tstart", pa.uint32(), nullable=False),
    pa.field("tend", pa.uint32(), nullable=False),
    pa.field("tlen", pa.uint32(), nullable=False),
    pa.field("qcov", pa.float32(), nullable=False),
    pa.field("tcov", pa.float32(), nullable=False),
    pa.field("pct_identity", pa.float32(), nullable=False),
    pa.field("ts", pa.float32(), nullable=False),
    pa.field("pvalue", pa.float64(), nullable=False),
    pa.field("evalue", pa.float64(), nullable=False),
    pa.field("aq", pa.float32(), nullable=True),
    pa.field("lddt", pa.float32(), nullable=True),
    pa.field("dali_score", pa.float32(), nullable=True),
    pa.field("cigar", pa.string(), nullable=True),
    pa.field("best_for_query_db", pa.bool_(), nullable=False),
])


@dataclass(frozen=True)
class QueryStructure:
    protein_uid: bytes
    path: Path
    format: str
    sha256: str
    seq: str
    n_residues: int
    plddt_mean: float | None
    seq_verified: bool


@dataclass(frozen=True)
class DbSpec:
    db_key: str
    path: Path
    bytes: int
    sha256: str
    n_structures: int
    n_structures_is_estimate: bool


# --- Structure parsing & query intake -------------------------------------------------------------------


def _parse_pdb_stream(path: Path) -> tuple[str, list[float]]:
    seq_chars: list[str] = []
    bfactors: list[float] = []
    seen_res: set[str] = set()
    first_chain: str | None = None
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("ENDMDL") and seq_chars:
                break
            is_atom = line.startswith("ATOM  ")
            is_mse = line.startswith("HETATM") and len(line) >= 20 and line[17:20].strip() == "MSE"
            if not (is_atom or is_mse):
                continue
            if len(line) < 54 or line[12:16].strip() != "CA":
                continue
            chain = line[21:22]
            if first_chain is None:
                first_chain = chain
            elif chain != first_chain:
                continue
            altloc = line[16:17]
            res_key = line[22:27]
            if res_key in seen_res:
                continue
            if altloc not in (" ", "A", "1", ""):
                continue
            seen_res.add(res_key)
            res3 = line[17:20].strip().upper()
            seq_chars.append(_AA3_TO_1.get(res3, "X"))
            if len(line) >= 66:
                bf_s = line[60:66].strip()
                if bf_s:
                    try:
                        bfactors.append(float(bf_s))
                    except ValueError:
                        pass
    return "".join(seq_chars), bfactors


def _split_cif_row(line: str) -> list[str]:
    if "'" in line or '"' in line:
        return shlex.split(line)
    return line.split()


def _parse_mmcif_stream(path: Path) -> tuple[str, list[float]]:
    seq_chars: list[str] = []
    bfactors: list[float] = []
    seen_res: set[tuple[str, str]] = set()
    first_chain: str | None = None
    first_model: str | None = None
    cols: list[str] = []
    col_idx: dict[str, int] = {}
    in_atom_loop = False

    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            s = raw.strip()
            if not s or s.startswith("#"):
                if in_atom_loop and col_idx and seq_chars:
                    in_atom_loop = False
                continue
            if s == "loop_":
                cols = []
                col_idx = {}
                in_atom_loop = False
                continue
            if s.startswith("_atom_site."):
                cols.append(s.split(".", 1)[1].split()[0])
                in_atom_loop = True
                continue
            if not in_atom_loop:
                continue
            if s.startswith("_"):
                in_atom_loop = False
                continue
            if not col_idx:
                col_idx = {c: i for i, c in enumerate(cols)}
            f = _split_cif_row(s)
            if len(f) < len(cols):
                continue

            def _val(name: str, default: str = "") -> str:
                idx = col_idx.get(name)
                return f[idx] if idx is not None else default

            grp = _val("group_PDB", "ATOM")
            comp = _val("label_comp_id") or _val("auth_comp_id")
            if grp != "ATOM" and not (grp == "HETATM" and comp.upper() == "MSE"):
                continue
            atom_id = _val("label_atom_id") or _val("auth_atom_id")
            if atom_id != "CA":
                continue
            model_num = _val("pdbx_PDB_model_num", "1")
            if first_model is None:
                first_model = model_num
            elif model_num != first_model:
                continue
            chain = _val("auth_asym_id") or _val("label_asym_id", "A")
            if first_chain is None:
                first_chain = chain
            elif chain != first_chain:
                continue
            alt = _val("label_alt_id", ".")
            if alt not in (".", "?", "A", "1", ""):
                continue
            seq_id = _val("label_seq_id") or _val("auth_seq_id")
            ins = _val("pdbx_PDB_ins_code", "?")
            rkey = (seq_id, ins)
            if rkey in seen_res:
                continue
            seen_res.add(rkey)
            seq_chars.append(_AA3_TO_1.get(comp.upper(), "X"))
            bf_s = _val("B_iso_or_equiv")
            if bf_s and bf_s not in (".", "?"):
                try:
                    bfactors.append(float(bf_s))
                except ValueError:
                    pass
    return "".join(seq_chars), bfactors


def _parse_cal_stream(path: Path) -> str:
    seq_chars: list[str] = []
    saw_header = False
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            s = raw.strip()
            if not s or s.startswith("#"):
                continue
            if s.startswith(">"):
                if saw_header and seq_chars:
                    break
                saw_header = True
                continue
            parts = s.split()
            if len(parts) >= 4:
                aa = parts[1] if (parts[0].isdigit() and len(parts) >= 5) else parts[0]
                if len(aa) == 1 and aa.isalpha():
                    seq_chars.append(aa.upper())
                elif aa.upper() in _AA3_TO_1:
                    seq_chars.append(_AA3_TO_1[aa.upper()])
                else:
                    raise ReseekError(f"{path}: invalid .cal residue token {aa!r}")
    return "".join(seq_chars)


def parse_structure_file(path: str | Path) -> dict:
    """Stream-parse a structure file (`.pdb`, `.cif`/`.mmcif`, `.cal`, or `.bca`).

    Returns `{"format", "seq", "n_residues", "plddt_mean", "sha256"}`.
    """
    p = Path(path)
    if not p.is_file():
        raise ReseekError(f"structure file {p} does not exist")
    fmt = _FORMAT_BY_SUFFIX.get(p.suffix.lower())
    if fmt is None:
        raise ReseekError(
            f"unsupported structure extension {p.suffix!r} on {p}; expected .pdb, .cif, .mmcif, .cal, or .bca"
        )
    sha = ids.sha256_file(p).hex()
    if fmt == "bca":
        return {"format": "bca", "seq": "", "n_residues": 0, "plddt_mean": None, "sha256": sha}
    if fmt == "pdb":
        seq, bfs = _parse_pdb_stream(p)
    elif fmt == "cif":
        seq, bfs = _parse_mmcif_stream(p)
    else:
        seq, bfs = _parse_cal_stream(p), []
    if not seq:
        raise ReseekError(f"{p}: no C-alpha residues found in {fmt} structure")
    plddt = float(sum(bfs) / len(bfs)) if bfs else None
    return {
        "format": fmt,
        "seq": seq,
        "n_residues": len(seq),
        "plddt_mean": plddt,
        "sha256": sha,
    }


def _read_uid_set_from_file(path: Path, label: str) -> set[bytes]:
    if not path.is_file():
        raise ReseekError(f"{label} {path} does not exist")
    if path.suffix.lower() == ".parquet":
        pf = pq.ParquetFile(path)
        if "protein_uid" not in pf.schema_arrow.names:
            raise ReseekError(f"{label} {path}: Parquet file has no protein_uid column")
        out: set[bytes] = set()
        for rg in range(pf.metadata.num_row_groups):
            col = pf.read_row_group(rg, columns=["protein_uid"], use_threads=False).column("protein_uid")
            for u in col.to_pylist():
                if isinstance(u, bytes) and len(u) == 16:
                    out.add(u)
                elif isinstance(u, str) and HEX32_RE.fullmatch(u):
                    out.add(bytes.fromhex(u.lower()))
        return out
    out = set()
    with open(path, "r", encoding="utf-8") as fh:
        for lineno, raw in enumerate(fh, 1):
            s = raw.strip()
            if not s or s.startswith("#"):
                continue
            tok = s.split()[0]
            if tok == "protein_uid" and lineno == 1:
                continue
            if not HEX32_RE.fullmatch(tok):
                raise ReseekError(f"{label} {path}:{lineno}: {tok!r} is not a 32-hex protein_uid")
            out.add(bytes.fromhex(tok.lower()))
    return out


def _read_panel_candidates(panel_dir: Path) -> set[bytes]:
    if not panel_dir.is_dir():
        raise ReseekError(f"--panel {panel_dir} is not a directory")
    found_any = False
    uids: set[bytes] = set()
    unann = panel_dir / "unannotated_proteins.txt"
    if unann.is_file():
        found_any = True
        uids |= _read_uid_set_from_file(unann, "--panel unannotated_proteins.txt")
    ph_pq = panel_dir / "protein_hits.parquet"
    if ph_pq.is_file():
        found_any = True
        pf = pq.ParquetFile(ph_pq)
        cols = ["protein_uid", "is_decoy"] if "is_decoy" in pf.schema_arrow.names else ["protein_uid"]
        for rg in range(pf.metadata.num_row_groups):
            t = pf.read_row_group(rg, columns=cols, use_threads=False)
            if "is_decoy" in cols:
                t = t.filter(pc.invert(t.column("is_decoy")))
            uids.update(t.column("protein_uid").to_pylist())
    if not found_any:
        raise ReseekError(f"--panel {panel_dir} contains neither protein_hits.parquet nor unannotated_proteins.txt")
    return uids


def _uid_from_filename(path: Path) -> bytes:
    stem = path.name
    for ext in (".mmcif", ".pdb", ".cif", ".cal", ".bca"):
        if stem.lower().endswith(ext):
            stem = stem[: -len(ext)]
            break
    if not HEX32_RE.fullmatch(stem):
        raise ReseekError(
            f"structure file {path.name!r} is not named <32-hex-protein_uid>.<ext>; "
            "rename it to its 32-hex protein_uid or list it in a manifest TSV (protein_uid<TAB>path)"
        )
    return bytes.fromhex(stem.lower())


def _collect_raw_structure_entries(sources: Iterable[str | Path]) -> list[tuple[bytes, Path, float | None]]:
    entries: list[tuple[bytes, Path, float | None]] = []
    for src_raw in sources:
        src = Path(src_raw)
        if not src.exists():
            raise ReseekError(f"--structures {src} does not exist")
        if src.is_dir():
            files = sorted(
                p for p in src.iterdir()
                if p.is_file() and p.suffix.lower() in _FORMAT_BY_SUFFIX
            )
            if not files:
                raise ReseekError(f"--structures directory {src} contains no .pdb/.cif/.mmcif/.cal/.bca files")
            for p in files:
                entries.append((_uid_from_filename(p), p, None))
        elif src.suffix.lower() in _FORMAT_BY_SUFFIX:
            entries.append((_uid_from_filename(src), src, None))
        else:
            # Manifest TSV: protein_uid<TAB>path[<TAB>plddt_mean]
            with open(src, "r", encoding="utf-8") as fh:
                for lineno, raw in enumerate(fh, 1):
                    line = raw.strip()
                    if not line or line.startswith("#"):
                        continue
                    cols = line.split("\t")
                    if lineno == 1 and cols[0] == "protein_uid":
                        continue
                    if len(cols) < 2:
                        raise ReseekError(
                            f"manifest {src}:{lineno}: expected protein_uid<TAB>path[<TAB>plddt_mean]"
                        )
                    uid_s, p_s = cols[0].strip(), cols[1].strip()
                    if not HEX32_RE.fullmatch(uid_s):
                        raise ReseekError(f"manifest {src}:{lineno}: {uid_s!r} is not a 32-hex protein_uid")
                    p_item = Path(p_s)
                    if not p_item.is_absolute():
                        p_item = src.parent / p_item
                    plddt_override: float | None = None
                    if len(cols) >= 3 and cols[2].strip():
                        try:
                            plddt_override = float(cols[2].strip())
                        except ValueError as e:
                            raise ReseekError(f"manifest {src}:{lineno}: invalid plddt_mean {cols[2]!r}") from e
                    entries.append((bytes.fromhex(uid_s.lower()), p_item, plddt_override))
    if not entries:
        raise ReseekError("no query structures supplied")
    return entries


def load_query_structures(
    sources: Iterable[str | Path],
    *,
    proteins_file: str | Path | None = None,
    panel_dir: str | Path | None = None,
    verify_seq: bool = True,
    root: Path | None = None,
    release: str | None = None,
    gene_call_version: str = GENE_CALL_VERSION,
    files=None,
    threads: int | None = None,
    tmp: Path | None = None,
) -> list[QueryStructure]:
    """Load, filter, sequence-verify, and canonically sort folded query structures by 16-byte `protein_uid`."""
    entries = _collect_raw_structure_entries(sources)

    allowed: set[bytes] | None = None
    if proteins_file is not None:
        allowed = _read_uid_set_from_file(Path(proteins_file), "--proteins-file")
    if panel_dir is not None:
        panel_uids = _read_panel_candidates(Path(panel_dir))
        allowed = panel_uids if allowed is None else (allowed & panel_uids)

    if allowed is not None:
        entries = [e for e in entries if e[0] in allowed]
        if not entries:
            raise ReseekError("no folded structures matched the candidate protein_uid filter")

    parsed_by_uid: dict[bytes, QueryStructure] = {}
    for uid, path, plddt_override in entries:
        info = parse_structure_file(path)
        if verify_seq:
            if info["format"] == "bca":
                raise ReseekError(
                    f"{path}: binary .bca structure cannot be sequence-verified in Python; "
                    "supply .pdb/.cif/.cal or pass --no-verify-seq"
                )
            actual_uid = ids.protein_uid(info["seq"])
            if actual_uid != uid:
                raise ReseekError(
                    f"{path}: C-alpha sequence protein_uid {actual_uid.hex()} does not match "
                    f"expected protein_uid {uid.hex()} (pass --no-verify-seq only for intentional trimmed domains)"
                )
        plddt = plddt_override if plddt_override is not None else info["plddt_mean"]
        q = QueryStructure(
            protein_uid=uid,
            path=path.resolve(),
            format=info["format"],
            sha256=info["sha256"],
            seq=info["seq"],
            n_residues=int(info["n_residues"]),
            plddt_mean=float(plddt) if plddt is not None else None,
            seq_verified=bool(verify_seq),
        )
        prev = parsed_by_uid.get(uid)
        if prev is not None and prev.sha256 != q.sha256:
            raise ReseekError(
                f"duplicate query protein_uid {uid.hex()} with distinct structure files ({prev.path} vs {q.path})"
            )
        parsed_by_uid[uid] = q

    queries = [parsed_by_uid[u] for u in sorted(parsed_by_uid)]

    if verify_seq and root is not None and release is not None:
        uids = [q.protein_uid for q in queries]
        rel_seqs, _ = export.protein_seqs(
            Path(root), uids, release=release, gene_call_version=gene_call_version,
            manifest=files, threads=threads, tmp=tmp,
        )
        missing = [q.protein_uid.hex() for q in queries if q.protein_uid not in rel_seqs]
        if missing:
            sample = ", ".join(missing[:10]) + (" ..." if len(missing) > 10 else "")
            raise ReseekError(
                f"{len(missing)} of {len(queries)} folded query proteins are not in release {release} "
                f"(protein_seq): {sample}"
            )
        for q in queries:
            _, rseq = rel_seqs[q.protein_uid]
            if rseq.replace("*", "") != q.seq:
                raise ReseekError(
                    f"query {q.protein_uid.hex()} C-alpha sequence ({len(q.seq)} aa) differs from "
                    f"release {release} protein_seq ({len(rseq)} aa)"
                )

    return queries


# --- Target `.bcb` database specs & Reseek binary resolution --------------------------------------------


def _parse_db_structures_hints(hints: Iterable[str]) -> dict[str, int]:
    out: dict[str, int] = {}
    for raw in hints:
        if "=" not in raw:
            raise ReseekError(f"--db-structures {raw!r}: expected DB_KEY=N")
        k, v = raw.split("=", 1)
        k = k.strip()
        try:
            n = int(v.strip())
        except ValueError as e:
            raise ReseekError(f"--db-structures {raw!r}: N must be a positive integer") from e
        if not k or n < 1:
            raise ReseekError(f"--db-structures {raw!r}: expected DB_KEY=N with N >= 1")
        out[k] = n
    return out


def load_db_specs(
    specs: Iterable[str],
    *,
    root: Path | None = None,
    db_structures: Iterable[str] = (),
) -> list[DbSpec]:
    """Parse repeatable `--db [DB_KEY=]PATH`, refuse duplicates and mutable paths inside `--root`, and hash."""
    hint_map = _parse_db_structures_hints(db_structures)
    root_res = Path(root).resolve() if root is not None else None
    root_mutable = bool(root_res is not None and root_res.exists() and os.access(root_res, os.W_OK))

    by_key: dict[str, DbSpec] = {}
    for raw in specs:
        p_direct = Path(raw)
        if p_direct.is_file():
            key = re.sub(r"[^A-Za-z0-9_.-]+", "_", p_direct.stem).strip("_.-") or "db"
            db_path = p_direct
        elif "=" in raw:
            key, p_str = raw.split("=", 1)
            key = key.strip()
            db_path = Path(p_str.strip())
        else:
            key = re.sub(r"[^A-Za-z0-9_.-]+", "_", p_direct.stem).strip("_.-") or "db"
            db_path = p_direct

        if not DB_KEY_RE.match(key):
            raise ReseekError(f"--db key {key!r} must match ^[A-Za-z0-9][A-Za-z0-9_.-]*$")
        if key in by_key:
            raise ReseekError(f"duplicate --db key {key!r}")
        if not db_path.is_file():
            raise ReseekError(f"--db {key}: file {db_path} does not exist")

        db_res = db_path.resolve()
        if root_res is not None and root_mutable and (db_res == root_res or root_res in db_res.parents):
            raise ReseekError(
                f"--db {key}: {db_path} lies inside mutable data root {root}; "
                "store external .bcb databases outside --root"
            )

        n_bytes = db_res.stat().st_size
        sha = ids.sha256_file(db_res).hex()
        if key in hint_map:
            n_struct = hint_map[key]
            is_est = False
        else:
            n_struct = max(1, n_bytes // BCB_BYTES_PER_STRUCTURE_EST)
            is_est = True

        by_key[key] = DbSpec(
            db_key=key,
            path=db_res,
            bytes=int(n_bytes),
            sha256=sha,
            n_structures=int(n_struct),
            n_structures_is_estimate=is_est,
        )

    if not by_key:
        raise ReseekError("search reseek requires at least one --db [DB_KEY=]PATH")
    unknown_hints = sorted(set(hint_map) - set(by_key))
    if unknown_hints:
        raise ReseekError(f"--db-structures names unknown db_key(s): {', '.join(unknown_hints)}")
    return [by_key[k] for k in sorted(by_key)]


def resolve_reseek_bin(
    explicit: str | Path | None = None,
    *,
    env: Mapping[str, str] | None = None,
) -> tuple[Path, str]:
    """Resolve `reseek` via `--reseek-bin` -> `$BIOBOX_RESEEK_BIN` -> `PATH`, never downloading (AGENTS §8)."""
    eff_env = os.environ if env is None else env
    cand: str | None = None
    if explicit is not None and str(explicit).strip():
        cand = str(explicit).strip()
    elif eff_env.get("BIOBOX_RESEEK_BIN", "").strip():
        cand = eff_env["BIOBOX_RESEEK_BIN"].strip()
    else:
        cand = shutil.which("reseek", path=eff_env.get("PATH"))

    if not cand:
        raise ReseekError(
            "reseek binary not found (--reseek-bin PATH, $BIOBOX_RESEEK_BIN, or PATH); "
            "install Reseek v3 outside the data root and pass --reseek-bin PATH"
        )
    bin_path = Path(cand)
    if not bin_path.is_file() or not os.access(bin_path, os.X_OK):
        raise ReseekError(f"reseek binary {bin_path} does not exist or is not executable")
    bin_res = bin_path.resolve()

    run_env = dict(os.environ)
    if env is not None:
        run_env.update(env)
    ver_line = ""
    for vflag in ("-version", "--version"):
        try:
            proc = subprocess.run(
                [str(bin_res), vflag],
                capture_output=True, text=True, env=run_env, timeout=15,
            )
        except OSError as e:
            raise ReseekError(f"failed to execute reseek binary {bin_res}: {e}") from e
        combined = "\n".join(x for x in (proc.stdout, proc.stderr) if x).strip()
        if proc.returncode == 0 and combined:
            ver_line = combined.splitlines()[0].strip()
            break
        if combined and not ver_line:
            ver_line = combined.splitlines()[0].strip()
    return bin_res, (ver_line or "reseek (unknown version)")


def _probe_reseek_capabilities(bin_res: Path) -> dict[str, bool]:
    """Inspect `reseek -help` once so both Reseek v3 (`-standard`, `dali`) and v2 binaries run cleanly."""
    help_txt = ""
    for hflag in ("-help", "--help", "-h"):
        try:
            p = subprocess.run([str(bin_res), hflag], capture_output=True, text=True, timeout=15)
            help_txt = (p.stdout or "") + "\n" + (p.stderr or "")
            if help_txt.strip():
                break
        except OSError:
            pass
    low = help_txt.lower()
    return {
        "has_standard": ("-standard" in low) or (not low.strip()),
        "has_dali_col": ("dali" in low) or ("-columns" in low and "lddt" not in low) or (not low.strip()),
    }


# --- Budgeted `< 200` CPU-min shard planning & 1-based -> 0-based coordinates ---------------------------


def estimate_query_cpu_min(n_structures: int, mode: str) -> float:
    """Estimated CPU-minutes per query against `n_structures` targets (derived from Edgar 2026 Table 1)."""
    if mode not in MODES:
        raise ReseekError(f"unsupported mode {mode!r}; expected one of {MODES}")
    rate_54m = EDGAR2026_CPU_MIN_PER_QUERY[mode]
    return rate_54m * (max(1, int(n_structures)) / float(EDGAR2026_REF_TARGETS))


def plan_reseek_tasks(
    queries: list,
    dbs: list,
    standards: Iterable[str],
    *,
    mode: str = "sensitive",
    max_cpu_min: float = DEFAULT_MAX_SUBSTEP_CPU_MIN,
    max_queries_per_shard: int | None = None,
) -> list[dict]:
    """Partition `(query_shard, db_key, model_standard)` tasks so every subprocess stays `<= max_cpu_min`."""
    stds = tuple(standards)
    for s in stds:
        if s not in STANDARDS:
            raise ReseekError(f"unsupported standard {s!r}; expected subset of {STANDARDS}")
    if max_cpu_min <= 0:
        raise ReseekError(f"max_cpu_min must be > 0, got {max_cpu_min}")
    if max_queries_per_shard is not None and int(max_queries_per_shard) < 1:
        raise ReseekError(f"--max-queries-per-shard must be >= 1, got {max_queries_per_shard}")
    if not queries:
        return []

    tasks: list[dict] = []
    for db in dbs:
        db_key = db["db_key"] if isinstance(db, dict) else db.db_key
        n_struct = int(db["n_structures"] if isinstance(db, dict) else db.n_structures)
        per_q = estimate_query_cpu_min(n_struct, mode)
        cap_q = max(1, int(math.floor(max_cpu_min / per_q))) if per_q > 0 else len(queries)
        if max_queries_per_shard is not None:
            cap_q = min(cap_q, int(max_queries_per_shard))

        for std in stds:
            for start in range(0, len(queries), cap_q):
                q_idx = list(range(start, min(len(queries), start + cap_q)))
                tasks.append({
                    "task_id": len(tasks),
                    "db_key": db_key,
                    "model_standard": std,
                    "query_indices": q_idx,
                    "est_cpu_min": len(q_idx) * per_q,
                })
    return tasks


def convert_coords_1_to_0(
    qlo: int, qhi: int, qlen: int, tlo: int, thi: int, tlen: int,
) -> tuple[int, int, int, int, float, float]:
    """Convert Reseek 1-based inclusive `qlo..qhi` / `tlo..thi` to 0-based half-open `[start, end)` (AGENTS §3.1)."""
    if qlen < 1 or tlen < 1:
        raise ReseekError(f"non-positive sequence length in Reseek alignment: qlen={qlen}, tlen={tlen}")
    if qlo < 1 or qhi < qlo or qhi > qlen:
        raise ReseekError(f"invalid 1-based query span qlo={qlo}..qhi={qhi} for qlen={qlen}")
    if tlo < 1 or thi < tlo or thi > tlen:
        raise ReseekError(f"invalid 1-based target span tlo={tlo}..thi={thi} for tlen={tlen}")
    qstart, qend = qlo - 1, qhi
    tstart, tend = tlo - 1, thi
    qcov = (qend - qstart) / float(qlen)
    tcov = (tend - tstart) / float(tlen)
    return qstart, qend, tstart, tend, qcov, tcov


def _resolve_query_uid_label(raw_label: str, shard_uid_by_hex: dict[str, bytes]) -> bytes:
    """Map a Reseek `query` column token back to its 16-byte `protein_uid`."""
    cand = Path(raw_label.strip()).name
    for ext in (".mmcif", ".pdb", ".cif", ".cal", ".bca"):
        if cand.lower().endswith(ext):
            cand = cand[: -len(ext)]
            break
    cand32 = cand[:32].lower()
    if cand32 in shard_uid_by_hex:
        return shard_uid_by_hex[cand32]
    raise ReseekError(f"Reseek output reported unknown query label {raw_label!r}")


def _opt_float(raw: str | None) -> float | None:
    if raw is None:
        return None
    s = raw.strip()
    if not s or s in (".", "*", "-", "NA", "nan", "NaN"):
        return None
    return float(s)


def parse_reseek_tsv(
    tsv_path: Path,
    *,
    columns: list[str],
    shard_uid_by_hex: dict[str, bytes],
    db_key: str,
    model_standard: str,
    evalue_max: float,
    pvalue_max: float | None,
    min_ts: float | None,
    top_targets: int | None,
) -> list[dict]:
    """Parse Reseek TSV output, validate/convert coordinates to 0-based half-open, and apply cutoffs."""
    if not tsv_path.is_file():
        return []
    rows_by_query: dict[bytes, list[dict]] = defaultdict(list)
    with open(tsv_path, "r", encoding="utf-8") as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if lineno == 1 and parts[:2] == ["query", "target"]:
                continue
            if len(parts) != len(columns):
                raise ReseekError(
                    f"{tsv_path}:{lineno}: expected {len(columns)} columns, got {len(parts)}"
                )
            rec = dict(zip(columns, parts))
            q_uid = _resolve_query_uid_label(rec["query"], shard_uid_by_hex)
            target_id = rec["target"].strip()
            qlo, qhi, ql = int(rec["qlo"]), int(rec["qhi"]), int(rec["ql"])
            tlo, thi, tl = int(rec["tlo"]), int(rec["thi"]), int(rec["tl"])
            qstart, qend, tstart, tend, qcov, tcov = convert_coords_1_to_0(qlo, qhi, ql, tlo, thi, tl)

            pctid = float(rec.get("pctid", "0") or 0.0)
            ts = float(rec["ts"])
            pvalue = float(rec["pvalue"])
            evalue = float(rec["evalue"])
            if evalue > evalue_max:
                continue
            if pvalue_max is not None and pvalue > pvalue_max:
                continue
            if min_ts is not None and ts < min_ts:
                continue

            aq = _opt_float(rec.get("aq"))
            lddt = _opt_float(rec.get("lddt"))
            dali_score = _opt_float(rec.get("dali"))
            cigar_s = (rec.get("cigar") or "").strip() or None

            rows_by_query[q_uid].append({
                "query_protein_uid": q_uid,
                "db_key": db_key,
                "model_standard": model_standard,
                "target_id": target_id,
                "qstart": qstart,
                "qend": qend,
                "qlen": ql,
                "tstart": tstart,
                "tend": tend,
                "tlen": tl,
                "qcov": float(qcov),
                "tcov": float(tcov),
                "pct_identity": float(pctid),
                "ts": float(ts),
                "pvalue": float(pvalue),
                "evalue": float(evalue),
                "aq": float(aq) if aq is not None else None,
                "lddt": float(lddt) if lddt is not None else None,
                "dali_score": float(dali_score) if dali_score is not None else None,
                "cigar": cigar_s,
                "best_for_query_db": False,
            })

    out: list[dict] = []
    for q_uid in sorted(rows_by_query):
        q_rows = rows_by_query[q_uid]
        q_rows.sort(key=lambda r: (r["pvalue"], -r["ts"], r["target_id"], r["qstart"], r["tstart"]))
        if top_targets is not None and top_targets > 0:
            q_rows = q_rows[:top_targets]
        out.extend(q_rows)
    out.sort(key=lambda r: (r["query_protein_uid"], r["db_key"], r["model_standard"], r["pvalue"], r["target_id"]))
    return out


def _annotate_best_for_query_db(struct_hits: list[dict]) -> None:
    """Mark `best_for_query_db = True` on the lowest-`pvalue` (ties: highest `ts`) hit per `(query_protein_uid, db_key)`."""
    best_idx: dict[tuple[bytes, str], tuple[tuple, int]] = {}
    for idx, r in enumerate(struct_hits):
        r["best_for_query_db"] = False
        key = (r["query_protein_uid"], r["db_key"])
        rank = (r["pvalue"], -r["ts"], r["model_standard"], r["target_id"], r["qstart"], r["tstart"])
        prev = best_idx.get(key)
        if prev is None or rank < prev[0]:
            best_idx[key] = (rank, idx)
    for _, idx in best_idx.values():
        struct_hits[idx]["best_for_query_db"] = True


# --- Parquet & TSV writers (deterministic, 122,880 rows/group, min/max stats) ---------------------------


def _write_parquet_sorted(rows: list[dict], schema: pa.Schema, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp-{os.getpid()}")
    try:
        with pq.ParquetWriter(tmp, schema, compression="zstd", write_statistics=True) as w:
            if not rows:
                w.write_table(pa.Table.from_pylist([], schema=schema))
            else:
                for i in range(0, len(rows), ROW_GROUP_ROWS):
                    w.write_table(pa.Table.from_pylist(rows[i : i + ROW_GROUP_ROWS], schema=schema))
        os.replace(tmp, path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def _write_tsv(rows: list[dict], schema: pa.Schema, path: Path) -> None:
    """Write TSV from `schema`-cast Arrow values so float32 columns format identically in fresh and carried runs."""
    norm_rows = pa.Table.from_pylist(rows, schema=schema).to_pylist() if rows else []
    columns = schema.names
    lines = ["\t".join(columns)]
    for r in norm_rows:
        lines.append("\t".join(export.cell(c, r.get(c)) for c in columns))
    export.write_lines(lines, path)


# --- Carry-forward (`--carry-from PREV_RUN`) ------------------------------------------------------------


def _cutoff_sig(
    mode: str, evalue_max: float, pvalue_max: float | None, min_ts: float | None, top_targets: int | None,
) -> dict:
    return {
        "mode": mode,
        "evalue_max": float(evalue_max),
        "pvalue_max": None if pvalue_max is None else float(pvalue_max),
        "min_ts": None if min_ts is None else float(min_ts),
        "top_targets": None if top_targets is None else int(top_targets),
    }


def _load_carry_from(
    prev_dir: Path,
    queries: list[QueryStructure],
    dbs: list[DbSpec],
    standards: tuple[str, ...],
    *,
    reseek_version: str,
    cutoff_sig: dict,
) -> tuple[set[tuple[bytes, str, str]], list[dict]]:
    """Inspect `PREV_RUN` and return `(covered_triples, carried_struct_hits)` where each triple is
    `(query_protein_uid, db_key, model_standard)` with identical `structure_sha256`, `db_sha256`,
    `mode`, `cutoffs`, and `reseek_version`."""
    cov_path = prev_dir / "coverage.json"
    q_path = prev_dir / "queries.parquet"
    db_path = prev_dir / "databases.parquet"
    sh_path = prev_dir / "struct_hits.parquet"
    if not (cov_path.is_file() and q_path.is_file() and db_path.is_file() and sh_path.is_file()):
        raise ReseekError(
            f"--carry-from {prev_dir}: missing coverage.json, queries.parquet, databases.parquet, or struct_hits.parquet"
        )

    cov = json.loads(cov_path.read_text(encoding="utf-8"))
    if cov.get("reseek_version") != reseek_version or cov.get("cutoffs") != cutoff_sig:
        return set(), []

    prev_stds = set(cov.get("standards", []))
    prev_q_sha = {r["protein_uid"]: r["structure_sha256"] for r in pq.read_table(q_path).to_pylist()}
    prev_db_sha = {r["db_key"]: r["db_sha256"] for r in pq.read_table(db_path).to_pylist()}

    reusable_uids = {q.protein_uid for q in queries if prev_q_sha.get(q.protein_uid) == q.sha256}
    reusable_dbs = {d.db_key for d in dbs if prev_db_sha.get(d.db_key) == d.sha256}
    reusable_stds = {s for s in standards if s in prev_stds}

    covered: set[tuple[bytes, str, str]] = {
        (u, dk, st) for u in reusable_uids for dk in reusable_dbs for st in reusable_stds
    }
    if not covered:
        return set(), []

    carried: list[dict] = []
    pf = pq.ParquetFile(sh_path)
    want_u = pa.array(sorted(reusable_uids), UID)
    for rg in range(pf.metadata.num_row_groups):
        t = pf.read_row_group(rg, use_threads=False)
        t = t.filter(pc.is_in(t.column("query_protein_uid"), value_set=want_u))
        for r in t.to_pylist():
            if (r["query_protein_uid"], r["db_key"], r["model_standard"]) in covered:
                carried.append(r)
    return covered, carried


# --- Subprocess shard execution -------------------------------------------------------------------------


def _run_reseek_shard(
    task: dict,
    *,
    queries: list[QueryStructure],
    db_by_key: dict[str, DbSpec],
    reseek_bin: Path,
    caps: dict[str, bool],
    mode: str,
    evalue_max: float,
    pvalue_max: float | None,
    min_ts: float | None,
    top_targets: int | None,
    cpus: int,
    work_dir: Path,
    partial_path: Path,
) -> list[dict]:
    if partial_path.is_file():
        return pq.read_table(partial_path).to_pylist()

    tid = int(task["task_id"])
    db = db_by_key[task["db_key"]]
    std = task["model_standard"]
    sub_queries = [queries[i] for i in task["query_indices"]]

    t_work = work_dir / f"task_{tid:04d}"
    q_stage = t_work / "queries"
    q_stage.mkdir(parents=True, exist_ok=True)
    shard_uid_by_hex: dict[str, bytes] = {}
    staged_paths: list[str] = []
    try:
        for q in sub_queries:
            hx = q.protein_uid.hex()
            shard_uid_by_hex[hx] = q.protein_uid
            ext = q.path.suffix.lower()
            dst = q_stage / f"{hx}{ext}"
            shutil.copyfile(q.path, dst)
            staged_paths.append(str(dst))

        q_list = t_work / "queries.txt"
        q_list.write_text("\n".join(staged_paths) + "\n", encoding="utf-8")
        out_tsv = t_work / "hits.tsv"

        cols_str = RESEEK_COLUMNS if caps.get("has_dali_col", True) else (
            "query+target+qlo+qhi+tlo+thi+ql+tl+pctid+ts+pvalue+evalue+aq+lddt+cigar"
        )
        cols = cols_str.split("+")

        cmd: list[str] = []
        if os.name == "posix":
            try:
                cur_nice = os.nice(0)
            except OSError:
                cur_nice = 19
            nice_bin = shutil.which("nice")
            if cur_nice < 19 and nice_bin:
                cmd.extend([nice_bin, "-n", str(19 - cur_nice)])

        cmd.extend([
            str(reseek_bin),
            "-search", str(q_list),
            "-db", str(db.path),
            f"-{mode}",
        ])
        if caps.get("has_standard", True):
            cmd.extend(["-standard", std])
        cmd.extend([
            "-evalue", str(evalue_max),
            "-threads", str(max(1, int(cpus))),
            "-output", str(out_tsv),
            "-columns", cols_str,
        ])

        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            err_tail = ((proc.stderr or "") + "\n" + (proc.stdout or "")).strip()[-600:]
            raise ReseekError(
                f"reseek shard {tid} ({db.db_key}, {std}) exited {proc.returncode}: {err_tail}"
            )

        rows = parse_reseek_tsv(
            out_tsv,
            columns=cols,
            shard_uid_by_hex=shard_uid_by_hex,
            db_key=db.db_key,
            model_standard=std,
            evalue_max=evalue_max,
            pvalue_max=pvalue_max,
            min_ts=min_ts,
            top_targets=top_targets,
        )
        _write_parquet_sorted(rows, STRUCT_HITS_SCHEMA, partial_path)
        return rows
    finally:
        shutil.rmtree(t_work, ignore_errors=True)


# --- Bounded-memory cluster & ORF expansion (AGENTS §4.1, §4.4) -----------------------------------------


def _expand_to_protein_hits(
    root: Path,
    release: str,
    files,
    queries: list[QueryStructure],
    struct_hits: list[dict],
    *,
    expand_cluster: str,
) -> list[dict]:
    """Project folded `query_protein_uid` hits onto release `NR50`/`NR90` cluster members in bounded RAM."""
    if expand_cluster not in EXPAND_LEVELS:
        raise ReseekError(f"--expand-cluster {expand_cluster!r}: expected one of {EXPAND_LEVELS}")
    if not struct_hits:
        return []

    folded_uids = {q.protein_uid for q in queries}
    hits_by_q: dict[bytes, list[dict]] = defaultdict(list)
    for r in struct_hits:
        hits_by_q[r["query_protein_uid"]].append(r)

    # Direct hits on folded queries always retain is_folded_rep=True
    out: list[dict] = []
    for q_uid in sorted(hits_by_q):
        for h in hits_by_q[q_uid]:
            out.append({
                "protein_uid": q_uid,
                "rep_protein_uid": q_uid,
                "is_folded_rep": True,
                "expand_level": expand_cluster,
                "db_key": h["db_key"],
                "model_standard": h["model_standard"],
                "target_id": h["target_id"],
                "qstart": h["qstart"],
                "qend": h["qend"],
                "qlen": h["qlen"],
                "tstart": h["tstart"],
                "tend": h["tend"],
                "tlen": h["tlen"],
                "qcov": h["qcov"],
                "tcov": h["tcov"],
                "pct_identity": h["pct_identity"],
                "ts": h["ts"],
                "pvalue": h["pvalue"],
                "evalue": h["evalue"],
                "aq": h["aq"],
                "lddt": h["lddt"],
                "dali_score": h["dali_score"],
                "cigar": h["cigar"],
                "best_for_query_db": h["best_for_query_db"],
            })

    if expand_cluster == "none":
        out.sort(key=lambda r: (
            r["protein_uid"], r["db_key"], r["model_standard"], r["pvalue"], r["target_id"], r["rep_protein_uid"],
        ))
        return out

    hit_q_sorted = sorted(hits_by_q)
    hit_q_arr = pa.array(hit_q_sorted, UID)
    cluster_of_q: dict[bytes, bytes] = {}

    # 1. Resolve cluster_uid for each hit query_protein_uid: use member_cluster (sorted by level, member_uid)
    # when available, else stream cluster_member one row group at a time.
    mc_files = sorted(nbr._store_files(Path(root), "member_cluster", {"release": release}, files), key=lambda x: str(x[0]))
    cm_files = sorted(nbr._store_files(Path(root), "cluster_member", {"release": release}, files), key=lambda x: str(x[0]))

    if mc_files:
        for path, _ in mc_files:
            pf = pq.ParquetFile(path, pre_buffer=False)
            md = pf.metadata
            lvl_idx = next(i for i in range(md.num_columns) if md.schema.column(i).path == "level")
            mem_idx = next(i for i in range(md.num_columns) if md.schema.column(i).path == "member_uid")
            for g in range(md.num_row_groups):
                rg = md.row_group(g)
                if rg.num_rows == 0:
                    continue
                ls = rg.column(lvl_idx).statistics
                if ls and ls.has_min_max and not (ls.min <= expand_cluster <= ls.max):
                    continue
                ms = rg.column(mem_idx).statistics
                if ms and ms.has_min_max:
                    a = bisect.bisect_left(hit_q_sorted, ms.min)
                    b = bisect.bisect_right(hit_q_sorted, ms.max)
                    if a >= b:
                        continue
                t = pf.read_row_group(g, columns=["level", "member_uid", "cluster_uid"], use_threads=False)
                t = t.filter(pc.and_(
                    pc.equal(t.column("level"), expand_cluster),
                    pc.is_in(t.column("member_uid"), value_set=hit_q_arr),
                ))
                for m_uid, c_uid in zip(t.column("member_uid").to_pylist(), t.column("cluster_uid").to_pylist()):
                    cluster_of_q[m_uid] = c_uid
                del t
            del pf
    else:
        for path, _ in cm_files:
            pf = pq.ParquetFile(path, pre_buffer=False)
            md = pf.metadata
            lvl_idx = next(i for i in range(md.num_columns) if md.schema.column(i).path == "level")
            for g in range(md.num_row_groups):
                rg = md.row_group(g)
                if rg.num_rows == 0:
                    continue
                ls = rg.column(lvl_idx).statistics
                if ls and ls.has_min_max and not (ls.min <= expand_cluster <= ls.max):
                    continue
                t = pf.read_row_group(g, columns=["level", "cluster_uid", "member_uid"], use_threads=False)
                t = t.filter(pc.and_(
                    pc.equal(t.column("level"), expand_cluster),
                    pc.is_in(t.column("member_uid"), value_set=hit_q_arr),
                ))
                for m_uid, c_uid in zip(t.column("member_uid").to_pylist(), t.column("cluster_uid").to_pylist()):
                    cluster_of_q[m_uid] = c_uid
                del t
            del pf

    if not cluster_of_q or not cm_files:
        pa.default_memory_pool().release_unused()
        out.sort(key=lambda r: (
            r["protein_uid"], r["db_key"], r["model_standard"], r["pvalue"], r["target_id"], r["rep_protein_uid"],
        ))
        return out

    # Choose canonical folded representative per cluster_uid (preferring least protein_uid deterministically)
    rep_for_cluster: dict[bytes, bytes] = {}
    for q_uid, c_uid in sorted(cluster_of_q.items()):
        rep_for_cluster.setdefault(c_uid, q_uid)

    wanted_clusters = sorted(rep_for_cluster)
    want_c_arr = pa.array(wanted_clusters, UID)

    # 2. Prune cluster_member row groups by (level, cluster_uid) min/max stats (O(1) row groups per cluster)
    members_by_cluster: dict[bytes, set[bytes]] = defaultdict(set)
    for path, _ in cm_files:
        pf = pq.ParquetFile(path, pre_buffer=False)
        md = pf.metadata
        lvl_idx = next(i for i in range(md.num_columns) if md.schema.column(i).path == "level")
        cu_idx = next(i for i in range(md.num_columns) if md.schema.column(i).path == "cluster_uid")
        for g in range(md.num_row_groups):
            rg = md.row_group(g)
            if rg.num_rows == 0:
                continue
            ls = rg.column(lvl_idx).statistics
            if ls and ls.has_min_max and not (ls.min <= expand_cluster <= ls.max):
                continue
            cs = rg.column(cu_idx).statistics
            if cs and cs.has_min_max and ls and ls.has_min_max and ls.min == ls.max == expand_cluster:
                a = bisect.bisect_left(wanted_clusters, cs.min)
                b = bisect.bisect_right(wanted_clusters, cs.max)
                if a >= b:
                    continue
            t = pf.read_row_group(g, columns=["level", "cluster_uid", "member_uid"], use_threads=False)
            t = t.filter(pc.and_(
                pc.equal(t.column("level"), expand_cluster),
                pc.is_in(t.column("cluster_uid"), value_set=want_c_arr),
            ))
            for c_uid, m_uid in zip(t.column("cluster_uid").to_pylist(), t.column("member_uid").to_pylist()):
                if m_uid not in folded_uids:
                    members_by_cluster[c_uid].add(m_uid)
            del t
        del pf
    pa.default_memory_pool().release_unused()

    for c_uid, members in sorted(members_by_cluster.items()):
        rep_q = rep_for_cluster[c_uid]
        rep_hits = hits_by_q[rep_q]
        for m_uid in sorted(members):
            for h in rep_hits:
                out.append({
                    "protein_uid": m_uid,
                    "rep_protein_uid": rep_q,
                    "is_folded_rep": False,
                    "expand_level": expand_cluster,
                    "db_key": h["db_key"],
                    "model_standard": h["model_standard"],
                    "target_id": h["target_id"],
                    "qstart": h["qstart"],
                    "qend": h["qend"],
                    "qlen": h["qlen"],
                    "tstart": h["tstart"],
                    "tend": h["tend"],
                    "tlen": h["tlen"],
                    "qcov": h["qcov"],
                    "tcov": h["tcov"],
                    "pct_identity": h["pct_identity"],
                    "ts": h["ts"],
                    "pvalue": h["pvalue"],
                    "evalue": h["evalue"],
                    "aq": h["aq"],
                    "lddt": h["lddt"],
                    "dali_score": h["dali_score"],
                    "cigar": h["cigar"],
                    "best_for_query_db": h["best_for_query_db"],
                })

    out.sort(key=lambda r: (
        r["protein_uid"], r["db_key"], r["model_standard"], r["pvalue"], r["target_id"], r["rep_protein_uid"],
    ))
    return out


def _map_domain_state(raw: str | None) -> str:
    if raw in ("measured", "inferred"):
        return "annotated"
    if raw == "none":
        return "annotated_empty"
    return "unscanned"


def _expand_to_orf_hits(
    root: Path,
    release: str,
    files,
    protein_hits: list[dict],
    *,
    gene_call_version: str,
    tape_version: str,
    library: str | None,
    threads: int | None,
    tmp: Path | None,
) -> list[dict]:
    """Expand `protein_hits` to `orf_hits` via bounded, row-group-pruning DuckDB joins (AGENTS §3.3, §4.4)."""
    if not protein_hits:
        return []

    hit_uids = sorted({r["protein_uid"] for r in protein_hits})
    hits_by_prot: dict[bytes, list[dict]] = defaultdict(list)
    for r in protein_hits:
        hits_by_prot[r["protein_uid"]].append(r)

    with export.open_store(
        root, release=release, gene_call_version=gene_call_version, tape_version=tape_version,
        manifest=files, threads=threads, tmp=tmp,
    ) as st:
        con = st.con
        lib = st.library(library)
        con.register("_p_in", pa.table({"protein_uid": pa.array(hit_uids, UID)}))
        con.execute("CREATE TEMP TABLE _p AS SELECT protein_uid FROM _p_in")
        con.unregister("_p_in")

        fp_files = nbr._store_files(root, "feature_protein", {"gene_call_version": gene_call_version}, files)
        export._view(con, "fp", "feature_protein", fp_files, ("feature_uid", "genetic_code"), ())

        cd_files = nbr._store_files(root, "contig_dim", {"release": release}, files)
        export._view(con, "cdim_tax", "contig_dim", cd_files, ("contig_uid", "is_circular", "tax_order"), ())

        con.execute("""
            CREATE TEMP TABLE _occ AS
            SELECT o.protein_uid, o.contig_uid, o.feature_uid, o.start, o."end", o.strand, o.stage
            FROM occ o
            WHERE o.protein_uid IN (SELECT protein_uid FROM _p)
        """)
        con.execute("CREATE TEMP TABLE _c AS SELECT DISTINCT contig_uid FROM _occ")
        export._annotate_contigs(con, with_ordinals=True, genomes=False)
        export._annotate_proteins(con, lib, st.stages_of(lib))

        con.execute("""
            CREATE TEMP TABLE _fp_code AS
            SELECT feature_uid, min(genetic_code) AS genetic_code
            FROM fp WHERE feature_uid IN (SELECT feature_uid FROM _occ)
            GROUP BY feature_uid
        """)
        con.execute("""
            CREATE TEMP TABLE _kind AS
            SELECT contig_uid, stage, min(kind) AS kind
            FROM gin WHERE contig_uid IN (SELECT contig_uid FROM _c)
            GROUP BY contig_uid, stage
        """)
        con.execute("""
            CREATE TEMP TABLE _ctax AS
            SELECT contig_uid, bool_or(is_circular) AS is_circular, min(tax_order) AS tax_order
            FROM cdim_tax WHERE contig_uid IN (SELECT contig_uid FROM _c)
            GROUP BY contig_uid
        """)
        tp_files = nbr._store_files(root, "contig_tapes", {"tape_version": tape_version}, files)
        export._view(con, "tp_circ", "contig_tapes", tp_files, ("contig_uid", "contig_len", "is_circular"), ())
        con.execute("""
            CREATE TEMP TABLE _tc AS
            SELECT contig_uid, max(contig_len) AS contig_len, bool_or(is_circular) AS is_circular
            FROM tp_circ WHERE contig_uid IN (SELECT contig_uid FROM _c)
            GROUP BY contig_uid
        """)

        sql = """
            SELECT o.contig_uid, o.start, o."end", o.strand, o.feature_uid,
                   ord.ordinal, l.accession AS contig_accession,
                   coalesce(tc.contig_len, ci.contig_len) AS contig_len,
                   coalesce(ct.is_circular, tc.is_circular, false) AS is_circular,
                   fc.genetic_code, o.stage, k.kind AS genome_kind,
                   CASE WHEN ct.tax_order IS NOT NULL THEN CAST(ct.tax_order AS VARCHAR) ELSE NULL END AS taxonomy,
                   o.protein_uid, cl.nr90 AS nr90_uid, cl.nr50 AS nr50_uid,
                   coalesce(ds.domain_state, 'not scanned') AS raw_domain_state,
                   a.arch AS pfam_architecture
            FROM _occ o
            JOIN _ord ord ON ord.contig_uid = o.contig_uid AND ord.feature_uid = o.feature_uid
            LEFT JOIN _lab l ON l.contig_uid = o.contig_uid
            LEFT JOIN _clen ci ON ci.contig_uid = o.contig_uid
            LEFT JOIN _tc tc ON tc.contig_uid = o.contig_uid
            LEFT JOIN _ctax ct ON ct.contig_uid = o.contig_uid
            LEFT JOIN _fp_code fc ON fc.feature_uid = o.feature_uid
            LEFT JOIN _kind k ON k.contig_uid = o.contig_uid AND k.stage = o.stage
            LEFT JOIN _cl cl ON cl.protein_uid = o.protein_uid
            LEFT JOIN _dstate ds ON ds.protein_uid = o.protein_uid
            LEFT JOIN _arch a ON a.protein_uid = o.protein_uid
            ORDER BY o.contig_uid, o.start, o.feature_uid
        """
        orf_rows: list[dict] = []
        for g in export._stream(con, sql):
            dstate = _map_domain_state(g["raw_domain_state"])
            for h in hits_by_prot[g["protein_uid"]]:
                orf_rows.append({
                    "contig_uid": g["contig_uid"],
                    "start": int(g["start"]),
                    "end": int(g["end"]),
                    "strand": int(g["strand"]),
                    "feature_uid": g["feature_uid"],
                    "ordinal": int(g["ordinal"]),
                    "tape_version": tape_version,
                    "contig_accession": g["contig_accession"],
                    "contig_len": int(g["contig_len"]),
                    "is_circular": bool(g["is_circular"]),
                    "genetic_code": int(g["genetic_code"]) if g["genetic_code"] is not None else None,
                    "stage": g["stage"],
                    "genome_kind": g["genome_kind"],
                    "taxonomy": g["taxonomy"],
                    "protein_uid": g["protein_uid"],
                    "rep_protein_uid": h["rep_protein_uid"],
                    "is_folded_rep": h["is_folded_rep"],
                    "nr90_uid": g["nr90_uid"],
                    "nr50_uid": g["nr50_uid"],
                    "domain_state": dstate,
                    "pfam_architecture": g["pfam_architecture"],
                    "db_key": h["db_key"],
                    "model_standard": h["model_standard"],
                    "target_id": h["target_id"],
                    "qstart": h["qstart"],
                    "qend": h["qend"],
                    "qlen": h["qlen"],
                    "tstart": h["tstart"],
                    "tend": h["tend"],
                    "tlen": h["tlen"],
                    "qcov": h["qcov"],
                    "tcov": h["tcov"],
                    "pct_identity": h["pct_identity"],
                    "ts": h["ts"],
                    "pvalue": h["pvalue"],
                    "evalue": h["evalue"],
                    "aq": h["aq"],
                    "lddt": h["lddt"],
                    "dali_score": h["dali_score"],
                    "cigar": h["cigar"],
                    "best_for_query_db": h["best_for_query_db"],
                })
    orf_rows.sort(key=lambda r: (
        r["contig_uid"], r["start"], r["feature_uid"], r["db_key"], r["model_standard"],
        r["pvalue"], r["target_id"], r["rep_protein_uid"],
    ))
    return orf_rows


# --- SQL mounting (`bio-box sql --reseek NAME=DIR`) -----------------------------------------------------

RESEEK_VIEW_FILES = (
    ("queries", "queries.parquet"),
    ("databases", "databases.parquet"),
    ("struct_hits", "struct_hits.parquet"),
    ("protein_hits", "protein_hits.parquet"),
    ("orf_hits", "orf_hits.parquet"),
)


def validate_reseek_name(name: str) -> str:
    """Validate `--reseek NAME=DIR` identifier and refuse collision with `schemas.TABLES`."""
    if not RESEEK_NAME_RE.match(name):
        raise ValueError(f"invalid reseek mount name {name!r}: must match ^[A-Za-z_][A-Za-z0-9_]*$")
    if name in TABLES:
        raise ValueError(f"reseek mount name {name!r} collides with a release table in schemas.TABLES")
    for suffix, _ in RESEEK_VIEW_FILES:
        if f"{name}_{suffix}" in TABLES:
            raise ValueError(f"reseek view {name}_{suffix!r} collides with a release table in schemas.TABLES")
    return name


def resolve_reseek_mount(spec: str) -> tuple[str, Path]:
    """Parse and validate `--reseek NAME=DIR`."""
    if "=" not in spec:
        raise ValueError(f"--reseek {spec!r}: expected NAME=DIR")
    name, d = spec.split("=", 1)
    validate_reseek_name(name)
    rdir = Path(d)
    if not rdir.is_dir():
        raise ValueError(f"--reseek {name}: directory {rdir} does not exist")
    for _, fname in RESEEK_VIEW_FILES:
        if not (rdir / fname).is_file():
            raise ValueError(f"--reseek {name}: {rdir} is missing {fname}")
    return name, rdir


def reseek_parquet_paths(reseeks: list[tuple[str, Path]]) -> list[Path]:
    out: list[Path] = []
    for _, rdir in reseeks:
        for _, fname in RESEEK_VIEW_FILES:
            out.append(rdir / fname)
    return out


def register_reseek_views(con, reseeks: list[tuple[str, Path]], release: str) -> None:
    """Register read-only DuckDB views `<NAME>_queries`, `<NAME>_databases`, `<NAME>_struct_hits`,
    `<NAME>_protein_hits`, and `<NAME>_orf_hits`."""
    for name, rdir in reseeks:
        cov_path = rdir / "coverage.json"
        if cov_path.is_file():
            try:
                cov = json.loads(cov_path.read_text(encoding="utf-8"))
                r_rel = cov.get("release")
                if r_rel and r_rel != release:
                    print(
                        f"note: reseek {name} ({rdir}) was built on release {r_rel}, not {release}",
                        file=sys.stderr,
                    )
            except (OSError, ValueError):
                pass
        for suffix, fname in RESEEK_VIEW_FILES:
            fpath = str((rdir / fname).resolve())
            con.execute(
                f'CREATE TEMP VIEW "{name}_{suffix}" AS '
                f"SELECT * FROM read_parquet([{export._q(fpath)}], hive_partitioning = false)"
            )


# --- Full Reseek runner ---------------------------------------------------------------------------------


def _reseek_readme(has_arrays: bool) -> str:
    extra = export.README_ARRAYS if has_arrays else ""
    return (
        "bio-box search reseek output directory (card W-47)\n"
        "==================================================\n\n"
        "Files:\n"
        "  queries.parquet / queries.tsv      Folded 3D query structures, SHA-256, residue count, pLDDT, hit counts\n"
        "  databases.parquet / databases.tsv  Target .bcb structure databases, byte size, SHA-256, structure count\n"
        "  struct_hits.parquet / .tsv         Direct 3D query-vs-target alignments (0-based half-open [qstart,qend), [tstart,tend))\n"
        "  protein_hits.parquet               Hits projected onto release NR50/NR90 cluster members (is_folded_rep, rep_protein_uid)\n"
        "  orf_hits.parquet / orf_hits.tsv    Per-ORF genomic expansion (feature_uid beside ordinal, taxonomy, pfam_architecture)\n"
        "  coverage.json                      Release, query/DB SHA-256 digests, cutoffs, and Reseek version for --carry-from\n"
        "  RUN                                Run identifier and release for `bio-box results archive`\n\n"
        "Mount read-only in DuckDB alongside the release catalog:\n"
        "  bio-box sql --root <ROOT> --release <REL> --reseek st=<DIR> -e \"SELECT * FROM st_orf_hits LIMIT 20\"\n"
        + extra
    )


def _resolve_release_pack_and_tape(
    root: Path, release: str, packs_dir: Path | None, files, gene_call_version: str,
) -> tuple[bytes, str]:
    """Return `(pack_id_bytes, tape_version)` using the release's pack if present, else `contig_tapes` in `files`."""
    if packs_dir is not None:
        try:
            pdir = pack.find(packs_dir, release, root=root)
            pm, pid = pack.read_manifest(pdir)
            return pid, pack.manifest_tape_version(pm)
        except (FileNotFoundError, ValueError):
            pass
    default_tv = nbr.resolve_tape_version(gene_call_version, None)
    tp_files = nbr._store_files(root, "contig_tapes", {"tape_version": default_tv}, files)
    if tp_files:
        return b"\x00" * 16, default_tv
    all_tp = nbr._store_files(root, "contig_tapes", {}, files)
    for _, parts in all_tp:
        tv = parts.get("tape_version")
        if tv:
            return b"\x00" * 16, tv
    return b"\x00" * 16, default_tv


def run_reseek(
    root: Path,
    release: str,
    *,
    structure_sources: list[str | Path],
    db_specs_raw: list[str],
    db_structures: list[str] = (),
    proteins_file: Path | None = None,
    panel_dir: Path | None = None,
    verify_seq: bool = True,
    reseek_bin_arg: str | Path | None = None,
    mode: str = "sensitive",
    standards: tuple[str, ...] = STANDARDS,
    evalue_max: float = 10.0,
    pvalue_max: float | None = None,
    min_ts: float | None = None,
    top_targets: int | None = None,
    expand_cluster: str = "nr50",
    max_queries_per_shard: int | None = None,
    max_substep_cpu_min: float = DEFAULT_MAX_SUBSTEP_CPU_MIN,
    carry_from: Path | None = None,
    out_dir: Path,
    packs_dir: Path | None = None,
    runs_dir: Path,
    work_base: Path,
    cpus: int = 4,
    jobs: int = 1,
    gene_call_version: str = GENE_CALL_VERSION,
    library: str | None = None,
    threads: int | None = None,
    user_command: list[str] | None = None,
) -> tuple[dict, Path]:
    """Execute a complete `bio-box search reseek` run and return `(run_row, run_dir)`."""
    t0 = time.monotonic()
    submitted = datetime.now(timezone.utc)
    root = Path(root)
    out_dir = Path(out_dir)
    runs_dir = Path(runs_dir)
    work_base = Path(work_base)

    pack.outside_root(root, out_dir, "--out")
    pack.outside_root(root, runs_dir, "--runs")
    pack.outside_root(root, work_base, "--work")
    if out_dir.exists() and (not out_dir.is_dir() or any(out_dir.iterdir())):
        raise ReseekError(f"--out {out_dir} exists and is not an empty directory")

    if mode not in MODES:
        raise ReseekError(f"--mode {mode!r}: expected one of {MODES}")
    if not standards:
        raise ReseekError("--standard requires at least one of family, superfamily, fold")
    for s in standards:
        if s not in STANDARDS:
            raise ReseekError(f"--standard {s!r}: expected subset of {STANDARDS}")
    stds = tuple(dict.fromkeys(standards))
    if expand_cluster not in EXPAND_LEVELS:
        raise ReseekError(f"--expand-cluster {expand_cluster!r}: expected one of {EXPAND_LEVELS}")
    if evalue_max <= 0:
        raise ReseekError(f"--evalue-max must be > 0, got {evalue_max}")
    if pvalue_max is not None and not (0.0 < pvalue_max <= 1.0):
        raise ReseekError(f"--pvalue-max must be in (0, 1], got {pvalue_max}")
    if top_targets is not None and top_targets < 1:
        raise ReseekError(f"--top-targets must be >= 1, got {top_targets}")

    catalog.require_not_archived(root, release)
    files = export.release_files(root, release)
    reseek_bin, reseek_ver = resolve_reseek_bin(reseek_bin_arg)
    caps = _probe_reseek_capabilities(reseek_bin)
    dbs = load_db_specs(db_specs_raw, root=root, db_structures=db_structures)
    db_by_key = {d.db_key: d for d in dbs}

    queries = load_query_structures(
        structure_sources,
        proteins_file=proteins_file,
        panel_dir=panel_dir,
        verify_seq=verify_seq,
        root=root,
        release=release,
        gene_call_version=gene_call_version,
        files=files,
        threads=threads,
    )

    pid, tv = _resolve_release_pack_and_tape(root, release, packs_dir, files, gene_call_version)

    cutoff_sig = _cutoff_sig(mode, evalue_max, pvalue_max, min_ts, top_targets)
    cfg_obj = {
        "recipe": RESEEK_RECIPE,
        "release": release,
        "gene_call_version": gene_call_version,
        "reseek_version": reseek_ver,
        "verify_seq": bool(verify_seq),
        "expand_cluster": expand_cluster,
        "standards": list(stds),
        "cutoffs": cutoff_sig,
        "max_queries_per_shard": max_queries_per_shard,
        "max_substep_cpu_min": float(max_substep_cpu_min),
        "queries": [{"protein_uid": q.protein_uid.hex(), "sha256": q.sha256} for q in queries],
        "databases": [
            {"db_key": d.db_key, "sha256": d.sha256, "n_structures": d.n_structures}
            for d in dbs
        ],
    }
    cfg_text = json.dumps(cfg_obj, sort_keys=True)
    rh = hashlib.sha256(cfg_text.encode("utf-8")).hexdigest()

    # Deterministic run_id for crash/STOP resume while run.parquet is not yet closed;
    # once closed, mint a fresh run_id so finished runs are never overwritten (AGENTS §3.10).
    det_id = blake3(f"{RESEEK_RECIPE}|{rh}|{release}".encode("utf-8")).digest(length=16)
    det_rdir = runner.run_dir(runs_dir, det_id)
    if not (det_rdir / "run.parquet").is_file():
        run_id = det_id
        rdir = det_rdir
    else:
        run_id = runner.new_run_id(rh, release, pid, submitted)
        rdir = runner.run_dir(runs_dir, run_id)

    shards_out = rdir / "shards"
    shards_out.mkdir(parents=True, exist_ok=True)
    work = work_base / f"reseek_{run_id.hex()[:16]}"
    work.mkdir(parents=True, exist_ok=True)

    # Clean stale dot-temp files in shards_out from any interrupted write
    for p in shards_out.glob(".*.tmp-*"):
        p.unlink(missing_ok=True)

    try:
        covered_triples: set[tuple[bytes, str, str]] = set()
        carried_hits: list[dict] = []
        if carry_from is not None:
            covered_triples, carried_hits = _load_carry_from(
                Path(carry_from), queries, dbs, stds,
                reseek_version=reseek_ver, cutoff_sig=cutoff_sig,
            )

        # Build tasks only for uncovered (query, db_key, model_standard) triples
        tasks: list[dict] = []
        for db in dbs:
            for std in stds:
                rem_q_indices = [
                    idx for idx, q in enumerate(queries)
                    if (q.protein_uid, db.db_key, std) not in covered_triples
                ]
                if not rem_q_indices:
                    continue
                sub_tasks = plan_reseek_tasks(
                    [queries[i] for i in rem_q_indices],
                    [db],
                    (std,),
                    mode=mode,
                    max_cpu_min=max_substep_cpu_min,
                    max_queries_per_shard=max_queries_per_shard,
                )
                for st_task in sub_tasks:
                    tasks.append({
                        "task_id": len(tasks),
                        "db_key": db.db_key,
                        "model_standard": std,
                        "query_indices": [rem_q_indices[k] for k in st_task["query_indices"]],
                        "est_cpu_min": st_task["est_cpu_min"],
                    })

        scanned_hits: list[dict] = []
        eff_jobs = max(1, int(jobs))
        eff_cpus = max(1, int(cpus))

        if (root / "STOP").exists():
            raise ReseekStopped(f"STOP file present at {root / 'STOP'}")

        if eff_jobs == 1 or len(tasks) <= 1:
            for t in tasks:
                if (root / "STOP").exists():
                    raise ReseekStopped(f"STOP file present at {root / 'STOP'}")
                pp = shards_out / f"shard_{t['task_id']:04d}.parquet"
                rows = _run_reseek_shard(
                    t,
                    queries=queries, db_by_key=db_by_key, reseek_bin=reseek_bin, caps=caps,
                    mode=mode, evalue_max=evalue_max, pvalue_max=pvalue_max, min_ts=min_ts,
                    top_targets=top_targets, cpus=eff_cpus, work_dir=work, partial_path=pp,
                )
                scanned_hits.extend(rows)
            if tasks and (root / "STOP").exists():
                raise ReseekStopped(f"STOP file present at {root / 'STOP'}")
        else:
            with concurrent.futures.ThreadPoolExecutor(max_workers=eff_jobs) as pool:
                it = iter(tasks)
                active: dict[concurrent.futures.Future, dict] = {}
                for _ in range(min(eff_jobs, len(tasks))):
                    if (root / "STOP").exists():
                        break
                    nxt = next(it, None)
                    if nxt is None:
                        break
                    pp = shards_out / f"shard_{nxt['task_id']:04d}.parquet"
                    fut = pool.submit(
                        _run_reseek_shard, nxt,
                        queries=queries, db_by_key=db_by_key, reseek_bin=reseek_bin, caps=caps,
                        mode=mode, evalue_max=evalue_max, pvalue_max=pvalue_max, min_ts=min_ts,
                        top_targets=top_targets, cpus=eff_cpus, work_dir=work, partial_path=pp,
                    )
                    active[fut] = nxt

                while active:
                    done, _ = concurrent.futures.wait(active, return_when=concurrent.futures.FIRST_COMPLETED)
                    for fut in done:
                        active.pop(fut)
                        scanned_hits.extend(fut.result())
                    if (root / "STOP").exists():
                        for rem in active:
                            rem.cancel()
                        raise ReseekStopped(f"STOP file present at {root / 'STOP'}")
                    while len(active) < eff_jobs:
                        nxt = next(it, None)
                        if nxt is None:
                            break
                        pp = shards_out / f"shard_{nxt['task_id']:04d}.parquet"
                        nf = pool.submit(
                            _run_reseek_shard, nxt,
                            queries=queries, db_by_key=db_by_key, reseek_bin=reseek_bin, caps=caps,
                            mode=mode, evalue_max=evalue_max, pvalue_max=pvalue_max, min_ts=min_ts,
                            top_targets=top_targets, cpus=eff_cpus, work_dir=work, partial_path=pp,
                        )
                        active[nf] = nxt

        all_struct_hits = carried_hits + scanned_hits
        all_struct_hits.sort(key=lambda r: (
            r["query_protein_uid"], r["db_key"], r["model_standard"], r["pvalue"], r["target_id"], r["qstart"], r["tstart"],
        ))
        _annotate_best_for_query_db(all_struct_hits)

        protein_hits = _expand_to_protein_hits(
            root, release, files, queries, all_struct_hits, expand_cluster=expand_cluster,
        )
        orf_hits = _expand_to_orf_hits(
            root, release, files, protein_hits,
            gene_call_version=gene_call_version, tape_version=tv,
            library=library, threads=threads, tmp=work,
        )

        # Compute summary counts for queries.parquet and databases.parquet
        sh_count_by_q: dict[bytes, int] = defaultdict(int)
        sh_count_by_db: dict[str, int] = defaultdict(int)
        for r in all_struct_hits:
            sh_count_by_q[r["query_protein_uid"]] += 1
            sh_count_by_db[r["db_key"]] += 1

        exp_prots_by_rep: dict[bytes, set[bytes]] = defaultdict(set)
        for r in protein_hits:
            exp_prots_by_rep[r["rep_protein_uid"]].add(r["protein_uid"])

        orfs_by_rep: dict[bytes, set[bytes]] = defaultdict(set)
        for r in orf_hits:
            orfs_by_rep[r["rep_protein_uid"]].add(r["feature_uid"])

        queries_rows = [
            {
                "protein_uid": q.protein_uid,
                "structure_path": q.path.name,
                "structure_format": q.format,
                "structure_sha256": q.sha256,
                "n_residues": q.n_residues,
                "plddt_mean": q.plddt_mean,
                "seq_verified": q.seq_verified,
                "n_struct_hits": sh_count_by_q[q.protein_uid],
                "n_expanded_proteins": len(exp_prots_by_rep[q.protein_uid]),
                "n_hit_orfs": len(orfs_by_rep[q.protein_uid]),
            }
            for q in queries
        ]
        databases_rows = [
            {
                "db_key": d.db_key,
                "db_path": d.path.name,
                "db_bytes": d.bytes,
                "db_sha256": d.sha256,
                "n_structures": d.n_structures,
                "n_structures_is_estimate": d.n_structures_is_estimate,
                "n_struct_hits": sh_count_by_db[d.db_key],
            }
            for d in dbs
        ]

        cov = {
            "schema_version": 1,
            "recipe": RESEEK_RECIPE,
            "release": release,
            "gene_call_version": gene_call_version,
            "tape_version": tv,
            "reseek_version": reseek_ver,
            "verify_seq": bool(verify_seq),
            "expand_cluster": expand_cluster,
            "standards": list(stds),
            "cutoffs": cutoff_sig,
            "tool_versions": {**provenance.tool_versions("bio-box", "pyarrow"), "reseek": reseek_ver},
            "queries": [{"protein_uid": q.protein_uid.hex(), "sha256": q.sha256, "format": q.format} for q in queries],
            "databases": [
                {
                    "db_key": d.db_key, "bytes": d.bytes, "sha256": d.sha256,
                    "n_structures": d.n_structures, "n_structures_is_estimate": d.n_structures_is_estimate,
                }
                for d in dbs
            ],
        }

        has_arr = arrays.has_arrays(files)
        tmp_out = out_dir.parent / f".{out_dir.name}.tmp-{os.getpid()}"
        shutil.rmtree(tmp_out, ignore_errors=True)
        tmp_out.mkdir(parents=True, exist_ok=True)
        try:
            _write_parquet_sorted(queries_rows, QUERIES_SCHEMA, tmp_out / "queries.parquet")
            _write_tsv(queries_rows, QUERIES_SCHEMA, tmp_out / "queries.tsv")
            _write_parquet_sorted(databases_rows, DATABASES_SCHEMA, tmp_out / "databases.parquet")
            _write_tsv(databases_rows, DATABASES_SCHEMA, tmp_out / "databases.tsv")
            _write_parquet_sorted(all_struct_hits, STRUCT_HITS_SCHEMA, tmp_out / "struct_hits.parquet")
            _write_tsv(all_struct_hits, STRUCT_HITS_SCHEMA, tmp_out / "struct_hits.tsv")
            _write_parquet_sorted(protein_hits, PROTEIN_HITS_SCHEMA, tmp_out / "protein_hits.parquet")
            _write_parquet_sorted(orf_hits, ORF_HITS_SCHEMA, tmp_out / "orf_hits.parquet")
            _write_tsv(orf_hits, ORF_HITS_SCHEMA, tmp_out / "orf_hits.tsv")
            (tmp_out / "coverage.json").write_text(json.dumps(cov, sort_keys=True, indent=2) + "\n", encoding="utf-8")
            (tmp_out / "README.txt").write_text(_reseek_readme(has_arr), encoding="utf-8")
            export.write_run_file(tmp_out, run_id.hex(), release)
            os.replace(tmp_out, out_dir)
        finally:
            shutil.rmtree(tmp_out, ignore_errors=True)

        wall_s = time.monotonic() - t0
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        rss_bytes = rss if sys.platform == "darwin" else rss * 1024
        total_targets = sum(d.n_structures for d in dbs)
        run_row = {
            "run_id": run_id,
            "recipe_hash": rh,
            "recipe_yaml": cfg_text,
            "argv": list(user_command or []),
            "tool_versions_json": json.dumps(
                {**provenance.tool_versions("bio-box", "pyarrow"), "reseek": reseek_ver}, sort_keys=True,
            ),
            "runtime_image_digest": os.environ.get("BIOBOX_IMAGE_DIGEST", "none"),
            "written_against": release,
            "ran_against": release,
            "pack_id": pid,
            "shard_sha256": [bytes.fromhex(d.sha256) for d in dbs],
            "z_prot": float(Z_PROT),
            "z_nt_mb": float(pack.Z["z_nt_mb"]),
            "query_hash": rh,
            "submitted_at": submitted,
            "wall_s": wall_s,
            "peak_rss_bytes": rss_bytes,
            "cpu_min_max_pid": None,
            "host": socket.gethostname(),
            "exit_code": 0,
            "status": "ok",
            "partial_policy": "flag",
            "max_output_gb": 25.0,
            "target": "reseek_bcb",
            "target_size": int(total_targets),
            "rounds": 1,
            "final_round": 1,
            "rounds_json": json.dumps([{
                "round": 1,
                "n_queries": len(queries),
                "n_dbs": len(dbs),
                "standards": list(stds),
                "n_struct_hits": len(all_struct_hits),
                "n_protein_hits": len(protein_hits),
                "n_orf_hits": len(orf_hits),
            }]),
            "stop_reason": "reseek_complete",
            "controls_json": json.dumps([]),
            "warnings_json": json.dumps([]),
            "limits_json": json.dumps({
                "command": list(user_command or []),
                "cpus": eff_cpus,
                "jobs": eff_jobs,
                "max_substep_cpu_min": float(max_substep_cpu_min),
            }, sort_keys=True),
            "error": None,
            "seed_json": json.dumps({
                "recipe": RESEEK_RECIPE,
                "n_queries": len(queries),
                "db_keys": [d.db_key for d in dbs],
                "mode": mode,
                "standards": list(stds),
            }, sort_keys=True),
        }
        _write_parquet_sorted([run_row], table("search_run").schema, rdir / "run.parquet")
        shutil.copyfile(out_dir / "struct_hits.parquet", rdir / "reseek_hits.parquet")
        shutil.rmtree(shards_out, ignore_errors=True)
        return run_row, rdir
    finally:
        shutil.rmtree(work, ignore_errors=True)
