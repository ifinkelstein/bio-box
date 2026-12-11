#!/usr/bin/env python3
"""Card C-93, amended 2026-12-11 (DEC-119; DEC-65, DEC-80 (3), DEC-89, DEC-92, DEC-93): stage the Biosino NODE virus
cohort `BIOPHGB` (`redistributable: false`, `kind="virus"`, `GENECALL_MODE=gv-meta`) for `r26.12.2` from the eleven
sets the amendment lists, on tower under `sources_incoming/{BIOSINO_GDSV2,BIOSINO_CPR1,BIOSINO_BONUS,BIOSINO_BUCKET_B}/`.
`BIOCPR1` and `BIOVENT1` (the prokaryote archives of Bucket B) stay for later.

The reading, DEC-65 DTR policy, gv-meta code screen, exact `contig_uid` ownership and the `<= 40 Gbp` split are card
C-92's (`c92_ext2_phg2_inputs.py`), used as they are; this module adds the selection, one FASTA object per set (so
the stage has several objects for a batched ingest, card B-82), the dedup list with the `r26.12.2` stages, and the conf.

Subcommands:
    python c93_biosino_bucket_b_inputs.py census PATH [PATH ...] [--out JSON]
    python c93_biosino_bucket_b_inputs.py biophgb-stage --dir SUB=DIR ... --index-dir DIR --meta-out DIR
        --fasta-out DIR [--with-default-owners] [--owner NAME=DIR ...] [--root DIR] [--conf-out DIR] [common options]
"""

from __future__ import annotations

import argparse
import fnmatch
import json
import re
import sys
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import c81_gwv1_sag3_wet1 as c81  # noqa: E402
import c92_ext2_phg2_inputs as c92  # noqa: E402

Refused = c92.Refused

BIOPHGB = "BIOPHGB"
NOTE = "planning/measurements/2026-12-11_c93_biophgb_inputs.md"
LICENSE = "Biosino NODE terms of use (no open licence stated on the NODE records; redistributable: false, DEC-80 (3))"


@dataclass(frozen=True)
class Source:
    tower_dir: str  # under tower:/mnt/user/research-bulk/bio-box/sources_incoming/
    pattern: str  # the file (or glob) the amendment names; nothing else in the directory is staged
    source_meta: dict


def _meta(sub: str, release: str, retrieved_at: str) -> dict:
    return {
        "source_name": f"biosino_{sub.lower()}",
        "source_release": f"{release}; staged by c93_biosino_bucket_b_inputs.py (card C-93, DEC-65, DEC-80 (3), DEC-119)",
        "license": LICENSE,
        "redistributable": False,
        "retrieved_at": retrieved_at,
    }


# The amendment's list, in its order. retrieved_at: the `date_utc` of tower's SOURCE_URLS.tsv for the file (GDSV2:
# the time its SHA256SUMS was written, after the last of its 156 files).
BIOPHGB_SOURCES: dict[str, Source] = {
    "GDSV2": Source("BIOSINO_GDSV2", "*.check.fasta", _meta(
        "GDSV2", "GDSV 2.0 Global Deep-Sea Sediment Viromes, 156 per-sample viral contig sets (NODE OEP003844)",
        "2026-11-28T22:46:23Z")),
    "PPGD": Source("BIOSINO_CPR1", "PPGD.tar.gz", _meta(
        "PPGD", "PPGD Patescibacteria phage genome dataset (NODE OEZ00021651, OED01357887)", "2026-11-28T22:34:54Z")),
    "VENTVIR": Source("BIOSINO_BUCKET_B/VENT_VIR_VOTUS", "VentVirGenome.tar.gz", _meta(
        "VENTVIR", "Global hydrothermal-vent viral genome catalogue VentVirGenome (NODE OEZ00021625, OED01357885)",
        "2026-12-01T17:05:13Z")),
    "TBPGD": Source("BIOSINO_BUCKET_B/TBPGD_TRANSPOSABLE_PHAGES", "TBPGD.fna", _meta(
        "TBPGD", "TBPGD Transposable Phages Database (NODE OEP00003495, OED00803654)", "2026-12-01T20:45:57Z")),
    "AMD": Source("BIOSINO_BUCKET_B/AMD_VIROME", "vOTU_5000bp.fna.gz", _meta(
        "AMD", "Acid mine drainage virome vOTUs >= 5,000 bp (NODE OEZ00008166, OED00652594)", "2026-12-01T16:43:29Z")),
    "OVPIN": Source("BIOSINO_BUCKET_B/OVPIN_OCEAN_VIR", "combined_OVPIN_viral_contigs_20260828_gscore0.95.fna.gz", _meta(
        "OVPIN", "OVPIN global ocean viral contigs, gscore >= 0.95 (NODE OEZ00023141, OED01391023)",
        "2026-12-01T16:38:03Z")),
    "PRE": Source("BIOSINO_BUCKET_B/PRE_PEARL_ESTUARY_VIR", "PRE_viral_contigs_95-80.fna", _meta(
        "PRE", "Pearl River Estuary viral populations, 95% ANI / 80% AF representatives (NODE OEZ00007907, OED00628430)",
        "2026-12-01T16:51:52Z")),
    "GGV": Source("BIOSINO_BUCKET_B/GGV_GUT_VOTUS", "GGV_vOTUs_10840.fna", _meta(
        "GGV", "GGV gut virome, 10,840 vOTUs (NODE OEZ00009593, OED00768801)", "2026-12-01T16:32:44Z")),
    "CYANOPHAGE_VOTU": Source("BIOSINO_BONUS/CYANOPHAGE_VOTU", "cyanophage_vOTU.fasta", _meta(
        "CYANOPHAGE_VOTU", "Cyanophage vOTUs (NODE OEZ00023104, OED01375095)", "2026-11-29T00:33:56Z")),
    "OCEAN_LYSOGENY_VIR": Source(
        "BIOSINO_BONUS/OCEAN_LYSOGENY_VIR", "4supfile_merged_combined_auto_curated_20220225.fna.gz", _meta(
            "OCEAN_LYSOGENY_VIR", "Ocean lysogeny viral genomes, merged auto-curated set (NODE OEP00003431, OED00790271)",
            "2026-11-29T00:56:10Z")),
    "PIRAB_VIBRIO_PHAGE": Source("BIOSINO_BONUS/PIRAB_VIBRIO_PHAGE", "PirAB+_Vibrio_phage.fna.gz", _meta(
        "PIRAB_VIBRIO_PHAGE", "PirAB+ Vibrio phage genomes (NODE OEZ00021877, OED01313257)", "2026-11-29T00:34:24Z")),
}

C92_STAGES: tuple[str, ...] = ("EXT2A", "EXT2B", "EXT2C", "PHG2")


def default_owner_dirs() -> dict[str, Path]:
    """Staged stages on the pod held by genomes.json, in build order: r26.12.1, the earlier r26.12.2 stages, C-92's.
    The root stages (S1..SPX1) and the r26.11.4 chain are read from the root's contig_index (`--root`)."""
    out: dict[str, Path] = {s: Path(c92.DEFAULT_R26_12_1_DIRS[s]) for s in c92.R26_12_1_STAGES}
    out.update({s: Path(c92.DEFAULT_PRIOR_R26_12_2_DIRS[s]) for s in c92.PRIOR_R26_12_2_STAGES})
    out.update({s: Path("/tmp/if2453/c92/meta") / s for s in C92_STAGES})
    return out


def _fasta_names(stage: str) -> dict[str, str]:
    return {sub: f"{stage.lower()}_{sub.lower()}.fna.gz" for sub in BIOPHGB_SOURCES}


def _source_meta() -> dict[str, dict]:
    return {sub: dict(src.source_meta) for sub, src in BIOPHGB_SOURCES.items()}


# Public-database records inside two sets (census, wilkcomp02, 2026-12-11): TBPGD's `TBP_<n> Refseq <accession> ...`
# phage genomes (53 of 18,449 records) and the cyanophage set's `refcyanophage_genomes_<GenBank accession>` (218 of
# 2,416). DEC-65 (2): staged as deposited, never trimmed.
PUBLIC_RECORD_RE = re.compile(r"^(?:TBP_\d+\s+(?:refseq|genbank)\b|refcyanophage_genomes_)", re.IGNORECASE)


def _ingest_records(cb, sub: str, label: str, recs: Sequence[tuple[str, bytes, int]]) -> None:
    # Every record of these catalogues is one viral genome (vOTU, contig or phage genome); DEC-65 per record.
    for hdr, seq, width in recs:
        cb.ingest_viral_genome(sub, sub, hdr.split(None, 1)[0] if hdr else sub, label, [(hdr, seq, width)],
                               is_public_insdc=bool(PUBLIC_RECORD_RE.match(hdr or "")))


def stage_biophgb(
    dir_map: dict[str, list[Path]],
    index_dir: Path,
    meta_out: Path,
    fasta_out: Path,
    *,
    root: Path | None = None,
    root_stages: Iterable[str] = c92.ROOT_STAGES,
    owner_inputs: dict[str, Path] | None = None,
    later_inputs: dict[str, Path] | None = None,
    inputs_home: Path = Path("/tmp/if2453/s2/inputs"),
    max_stage_new_bp: int = c92.DEFAULT_MAX_STAGE_NEW_BP,
    work: Path | None = None,
    threads: int = 2,
    memory_limit: str = "4GB",
    workers: int = 1,
) -> dict:
    """Stage `BIOPHGB` (or `BIOPHGBA`, `BIOPHGBB`, ... over the cap) with one FASTA object per set."""
    unknown = sorted(set(dir_map) - set(BIOPHGB_SOURCES))
    if unknown:
        raise Refused(f"--dir: {', '.join(unknown)} not in the C-93 selection ({', '.join(BIOPHGB_SOURCES)})")
    work_dir = Path(work) if work is not None else (Path(meta_out) / "_work_biophgb")
    cb = c92._CohortBuilder(BIOPHGB, work_dir, workers=workers)
    selected: dict[str, list[str]] = {}
    try:
        for sub in [s for s in BIOPHGB_SOURCES if s in dir_map]:
            pattern = BIOPHGB_SOURCES[sub].pattern
            selected[sub] = []
            for fp in c92._collect_files(dir_map[sub]):
                if not fnmatch.fnmatchcase(fp.name, pattern):
                    cb.skipped_members.append((sub, fp.name, fp.stat().st_size, c92._sha256_file(fp),
                                               "not_in_c93_selection"))
                    continue
                selected[sub].append(fp.name)
                mg = c92.magic_format(fp)
                if mg in ("zip", "rar") or c92._is_tar_container(fp, mg):
                    for label, recs in c92._iter_archive_dna_members(fp, sub, cb):
                        _ingest_records(cb, sub, label, recs)
                    continue
                with c92._open_file_stream(fp, mg) as st:
                    recs = c92._read_stream_as_dna_or_skip(st, sub, fp.name, fp.stat().st_size, cb)
                if recs:
                    _ingest_records(cb, sub, fp.name, recs)
        rep = cb.finalize(
            index_dir=index_dir, meta_out=meta_out, fasta_out=fasta_out,
            fasta_names_fn=_fasta_names, source_meta_fn=_source_meta,
            root=root, root_stages=root_stages,
            owner_inputs=dict(owner_inputs or {}), later_inputs=dict(later_inputs or {}),
            inputs_home=inputs_home, max_stage_new_bp=max_stage_new_bp,
            threads=threads, memory_limit=memory_limit,
        )
    finally:
        cb.close()
    rep["selected_files"] = {k: sorted(v) for k, v in selected.items()}
    return rep


def render_biophgb_conf(stage: str, st_rep: dict, note: str, *, header_lines: Sequence[str], new_bases: int,
                        after: str = "PHG2") -> str:
    """The `stages/templates/<STAGE>.conf` of one written stage (C-92's renderer, gv-meta, CRISPR=yes)."""
    return c92.render_conf_template(
        stage=stage, header_lines=header_lines, note=note, sums=st_rep["sums"], new_bases=new_bases,
        after=after, held_by=st_rep["held_by"], genecall_mode="gv-meta",
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Card C-93: stage the Biosino NODE virus cohort BIOPHGB")
    sub = ap.add_subparsers(dest="cmd", required=True)
    pc = sub.add_parser("census")
    pc.add_argument("paths", nargs="+", type=Path)
    pc.add_argument("--out", type=Path, default=None)
    ps = sub.add_parser("biophgb-stage")
    ps.add_argument("--dir", action="append", default=[], metavar="SUB=DIR")
    ps.add_argument("--index-dir", type=Path, required=True)
    ps.add_argument("--meta-out", type=Path, required=True)
    ps.add_argument("--fasta-out", type=Path, required=True)
    ps.add_argument("--root", type=Path, default=None)
    ps.add_argument("--root-stages", default=",".join((*c92.ROOT_STAGES, *c92.R26_11_4_STAGES)))
    ps.add_argument("--with-default-owners", action="store_true",
                    help="dedup against every staged r26.12.1 and r26.12.2 stage on the pod (default_owner_dirs)")
    ps.add_argument("--owner", action="append", default=[], metavar="NAME=DIR")
    ps.add_argument("--inputs-home", type=Path, default=Path("/tmp/if2453/s2/inputs"))
    ps.add_argument("--max-stage-new-bp", type=int, default=c92.DEFAULT_MAX_STAGE_NEW_BP)
    ps.add_argument("--work", type=Path, default=None)
    ps.add_argument("--threads", type=int, default=2)
    ps.add_argument("--workers", type=int, default=1)
    ps.add_argument("--memory-limit", default="4GB")
    ps.add_argument("--report-out", type=Path, default=None)
    a = ap.parse_args(argv)
    try:
        if a.cmd == "census":
            rep = c92.census(a.paths)
            txt = json.dumps(rep, indent=1, sort_keys=True)
            if a.out is not None:
                a.out.parent.mkdir(parents=True, exist_ok=True)
                a.out.write_text(txt + "\n", encoding="utf-8")
                print(json.dumps({k: {ck: cv for ck, cv in v.items() if ck != "members"} for k, v in rep.items()},
                                 indent=1, sort_keys=True))
            else:
                print(txt)
            return 0
        owners = default_owner_dirs() if a.with_default_owners else {}
        for k, v in c81._pairs(a.owner, "--owner").items():
            owners[k] = Path(v)
        root_stages = [s for s in a.root_stages.split(",") if s] if a.root is not None else []
        rep = stage_biophgb(
            c92._parse_dir_map(a.dir), a.index_dir, a.meta_out, a.fasta_out,
            root=a.root, root_stages=root_stages, owner_inputs=owners, later_inputs={},
            inputs_home=a.inputs_home, max_stage_new_bp=a.max_stage_new_bp, work=a.work,
            threads=a.threads, memory_limit=a.memory_limit, workers=a.workers,
        )
        rep["owner_stages"] = [*root_stages, *owners]
        ok = True
        for st_name in rep["stages_written"]:
            chk = c81._check(st_name, a.meta_out / st_name)
            rep["stages"][st_name]["s2_check"] = chk
            ok = ok and chk["exit"] == 0 and chk["problems"] == []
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
