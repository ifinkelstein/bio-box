"""Ring R1: cold-stage tiering (`bio-box stage tier` / `bio-box stage restore`) and `archived/stage=<S>.json` (DEC-98 (2), card A-35)."""

from __future__ import annotations

import hashlib
import io as stdio
import json
import os
import shutil
import subprocess
import tarfile
from pathlib import Path

import pyarrow as pa
import pytest

from biobox import catalog, cli, contracts, ids, io, ledger, profile
from biobox.l0seq import SeqStore, store as seq_store
from biobox.l0seq.bgzf import write_bgzf_fasta
from biobox.registry.schemas import ARTIFACTS, TABLES

pytestmark = [pytest.mark.covers("A-35", "LY-03", "LY-06", "C-08")]

REPO = Path(__file__).resolve().parents[2]
GCV = "pyrodigal-3.6.3"
TV = "t-0123456789ab"
IV = "igr-0123456789ab"
CRISPR_PROD = "minced-0.4.2-default"
NCRNA_PROD = "infernal-1.1.5-rfam-15.0-clan1"
LIB = "pfam-38.2"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _make_tar(tar_path: Path, root: Path, rel_paths: list[str]) -> str:
    with tarfile.open(tar_path, "w") as tf:
        for rel in rel_paths:
            tf.add(root / rel, arcname=rel)
    return _sha256(tar_path)


def _write_full_synthetic_stage(root: Path, stage: str = "S0") -> dict[str, str]:
    """Write a complete synthetic stage exercising all 9 eligible stage tables, `seq_shards` (.fa.gz + .fai + .gzi),
    mixed `< floor` + `>= floor` parts, and all ineligible stage tables/artifacts (`>= floor` too)."""
    import random

    rng = random.Random(42)
    rng_bases = bytes(rng.choices(b"ACGT", k=18000))
    seq_small = b"ACGT" * 40

    rd_large = hashlib.sha256(rng_bases).digest()
    rd_small = hashlib.sha256(seq_small).digest()
    cuid_large = ids.contig_uid(rng_bases)
    cuid_small = ids.contig_uid(seq_small)
    c_lo, c_hi = sorted([(cuid_large, rd_large, len(rng_bases)), (cuid_small, rd_small, len(seq_small))])

    shard0_rel = f"l0seq/seq_shards/stage={stage}/shard-0000.fa.gz"
    shard1_rel = f"l0seq/seq_shards/stage={stage}/shard-0001.fa.gz"
    write_bgzf_fasta([(rd_large.hex(), rng_bases)], root / shard0_rel)
    write_bgzf_fasta([(rd_small.hex(), seq_small)], root / shard1_rel)

    # Ineligible L0 / L0-seq tables (padded with incompressible non-sort-key strings / multiple rows so they exceed test floor too,
    # while keeping sort_key columns short so PyArrow writes min/max statistics on every sort_key!)
    big_pad = "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=8000))
    l0m_rows = [
        {
            "source_uid": 1,
            "source_name": "test_src",
            "source_release": "r1",
            "object_path": f"src/obj_{idx:03d}_{''.join(rng.choices('abcdefghij', k=40))}.fa.gz",
            "object_sha256": hashlib.sha256(f"obj-{idx}".encode()).digest(),
            "bytes": len(rng_bases) + idx,
            "license": "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=120)),
            "redistributable": True,
            "retrieved_at": 0,
        }
        for idx in range(40)
    ]
    l0m_rows.sort(key=lambda r: (r["source_uid"], r["source_release"], r["object_path"]))
    l0m_spec = TABLES["l0_manifest"]
    io.write_table(
        pa.Table.from_pylist(l0m_rows, schema=l0m_spec.schema),
        l0m_spec,
        root / l0m_spec.location / f"stage={stage}" / "part-0.parquet",
    )

    ci_spec = TABLES["contig_index"]
    io.write_table(
        pa.table(
            {
                "contig_uid": pa.array([c_lo[0], c_hi[0]], pa.binary(16)),
                "raw_digest": pa.array([c_lo[1], c_hi[1]], pa.binary(32)),
                "contig_len": pa.array([c_lo[2], c_hi[2]], pa.int64()),
                "is_default_variant": pa.array([True, True], pa.bool_()),
            },
            schema=ci_spec.schema,
        ),
        ci_spec,
        root / ci_spec.location / f"stage={stage}" / "part-0.parquet",
    )

    sl_rows = sorted(
        [(rd_large, shard0_rel, len(rng_bases)), (rd_small, shard1_rel, len(seq_small))],
        key=lambda x: x[0],
    )
    sl_spec = TABLES["seq_locator"]
    io.write_table(
        pa.table(
            {
                "raw_digest": pa.array([r[0] for r in sl_rows], pa.binary(32)),
                "shard": pa.array([r[1] for r in sl_rows], pa.string()),
                "contig_len": pa.array([r[2] for r in sl_rows], pa.int64()),
            },
            schema=sl_spec.schema,
        ),
        sl_spec,
        root / sl_spec.location / f"stage={stage}" / "part-0.parquet",
    )

    co_spec = TABLES["contig_occurrence"]
    io.write_table(
        pa.table(
            {
                "source_uid": pa.array([1], pa.uint64()),
                "source_release": pa.array(["r1"], pa.string()),
                "l0_object_sha256": pa.array([rd_large], pa.binary(32)),
                "record_ordinal": pa.array([0], pa.uint64()),
                "accession": pa.array(["ACC1"], pa.string()),
                "original_header": pa.array([big_pad], pa.string()),
                "raw_digest": pa.array([rd_large], pa.binary(32)),
                "contig_uid": pa.array([cuid_large], pa.binary(16)),
                "line_width": pa.array([80], pa.uint32()),
            },
            schema=co_spec.schema,
        ),
        co_spec,
        root / co_spec.location / f"stage={stage}" / "source=test_src" / "part-0.parquet",
    )

    cl_rows = sorted(
        [(cuid_large, "ACC1", big_pad, rd_large, 0), (cuid_small, "ACC2", "hdr2", rd_small, 1)],
        key=lambda x: x[0],
    )
    cl_spec = TABLES["contig_label"]
    io.write_table(
        pa.table(
            {
                "contig_uid": pa.array([r[0] for r in cl_rows], pa.binary(16)),
                "accession": pa.array([r[1] for r in cl_rows], pa.string()),
                "original_header": pa.array([r[2] for r in cl_rows], pa.string()),
                "n_records": pa.array([1, 1], pa.uint32()),
                "l0_object_sha256": pa.array([r[3] for r in cl_rows], pa.binary(32)),
                "record_ordinal": pa.array([r[4] for r in cl_rows], pa.uint64()),
            },
            schema=cl_spec.schema,
        ),
        cl_spec,
        root / cl_spec.location / f"stage={stage}" / "part-0.parquet",
    )

    guid = b"\x09" * 16
    gi_spec = TABLES["genome_input"]
    io.write_table(
        pa.table(
            {
                "contig_uid": pa.array([c_lo[0], c_hi[0]], pa.binary(16)),
                "genome_uid": pa.array([guid, guid], pa.binary(16)),
                "is_circular": pa.array([False, False], pa.bool_()),
                "kind": pa.array(["prokaryote", "prokaryote"], pa.string()),
                "genetic_code": pa.array([11, 11], pa.uint8()),
                "assembly_quality": pa.array(["complete", "complete"], pa.string()),
            },
            schema=gi_spec.schema,
        ),
        gi_spec,
        root / gi_spec.location / f"stage={stage}" / "part-0.parquet",
    )

    # Pseudo-random amino-acid sequences so the eligible files exceed `floor` while a second bucket file stays `< floor`
    aa_alphabet = "ACDEFGHIKLMNPQRSTVWY"
    big_prot_seqs = [
        "M" + "".join(rng.choices(aa_alphabet, k=900))
        for _ in range(12)
    ]
    p_entries = []
    for seq_aa in big_prot_seqs:
        pu = b"\x00" + ids.protein_uid(seq_aa)[1:]  # bucket 00
        p_entries.append((pu, hashlib.sha256(seq_aa.encode()).digest(), len(seq_aa), seq_aa))
    p_entries.sort(key=lambda x: x[0])

    small_aa = "M" + "A" * 20
    pu_small = b"\xff" + ids.protein_uid(small_aa)[1:]  # bucket ff (< floor)

    ps_spec = TABLES["protein_seq"]
    ps_large_rel = f"{ps_spec.location}/gene_call_version={GCV}/stage={stage}/protein_prefix=00/part-0.parquet"
    ps_small_rel = f"{ps_spec.location}/gene_call_version={GCV}/stage={stage}/protein_prefix=ff/part-0.parquet"
    io.write_table(
        pa.table(
            {
                "protein_uid": pa.array([e[0] for e in p_entries], pa.binary(16)),
                "protein_digest": pa.array([e[1] for e in p_entries], pa.binary(32)),
                "length": pa.array([e[2] for e in p_entries], pa.uint32()),
                "seq": pa.array([e[3] for e in p_entries], pa.string()),
            },
            schema=ps_spec.schema,
        ),
        ps_spec,
        root / ps_large_rel,
    )
    io.write_table(
        pa.table(
            {
                "protein_uid": pa.array([pu_small], pa.binary(16)),
                "protein_digest": pa.array([hashlib.sha256(small_aa.encode()).digest()], pa.binary(32)),
                "length": pa.array([len(small_aa)], pa.uint32()),
                "seq": pa.array([small_aa], pa.string()),
            },
            schema=ps_spec.schema,
        ),
        ps_spec,
        root / ps_small_rel,
    )

    # Many rows on cuid_large so igr, feature, feature_protein, protein_occurrence, l1_domains, l1_crispr, l1_ncrna,
    # contig_tapes each exceed floor in part-0.parquet
    n_genes = 220
    feat_rows = []
    fp_rows = []
    po_rows = []
    igr_rows = []
    for k in range(n_genes):
        s, e = k * 80, k * 80 + 60
        fu = ids.feature_uid(cuid_large, s, e, 1, ids.KIND["cds"])
        pu = p_entries[k % len(p_entries)][0]
        feat_rows.append({"feature_uid": fu, "contig_uid": cuid_large, "start": s, "end": e, "strand": 1, "kind": ids.KIND["cds"]})
        fp_rows.append({
            "contig_uid": cuid_large, "feature_uid": fu, "start": s, "end": e, "strand": 1,
            "protein_uid": pu, "genetic_code": 11, "edit_type": "none",
        })
        po_rows.append({
            "protein_uid": pu, "contig_uid": cuid_large, "start": s, "end": e, "strand": 1,
            "dist_to_contig_end_bp": 50, "feature_uid": fu,
        })
        if k > 0:
            igr_rows.append({
                "contig_uid": cuid_large, "start": (k - 1) * 80 + 60, "end": s, "strand": 1,
                "left_feature_uid": feat_rows[k - 1]["feature_uid"], "right_feature_uid": fu,
            })

    feat_rows.sort(key=lambda r: (r["contig_uid"], r["start"], r["end"], r["strand"], r["kind"]))
    fp_rows.sort(key=lambda r: (r["contig_uid"], r["start"], r["end"]))
    po_rows.sort(key=lambda r: (r["protein_uid"], r["contig_uid"], r["start"], r["end"], r["strand"]))
    igr_rows.sort(key=lambda r: (r["contig_uid"], r["start"]))

    f_spec = TABLES["feature"]
    io.write_table(
        pa.Table.from_pylist(feat_rows, schema=f_spec.schema),
        f_spec,
        root / f_spec.location / f"producer={GCV}" / f"stage={stage}" / "part-0.parquet",
    )
    fp_spec = TABLES["feature_protein"]
    io.write_table(
        pa.Table.from_pylist(fp_rows, schema=fp_spec.schema),
        fp_spec,
        root / fp_spec.location / f"gene_call_version={GCV}" / f"stage={stage}" / "part-0.parquet",
    )
    po_spec = TABLES["protein_occurrence"]
    io.write_table(
        pa.Table.from_pylist(po_rows, schema=po_spec.schema),
        po_spec,
        root / po_spec.location / f"gene_call_version={GCV}" / f"stage={stage}" / "part-0.parquet",
    )
    igr_spec = TABLES["igr"]
    io.write_table(
        pa.Table.from_pylist(igr_rows, schema=igr_spec.schema),
        igr_spec,
        root / igr_spec.location / f"igr_version={IV}" / f"stage={stage}" / "part-0.parquet",
    )

    dom_rows = []
    for j, (pu, _, _, _) in enumerate(p_entries):
        for m in range(18):
            dom_rows.append({
                "protein_uid": pu,
                "model_acc": f"PF{j * 20 + m:05d}.1",
                "model_name": f"Dom_{j}_{m}",
                "model_len": 100,
                "seq_bitscore": 42.5,
                "seq_evalue_zref": 1e-9,
                "dom_bitscore": 40.0,
                "dom_ievalue_zref": 1e-8,
                "env_start": m * 10,
                "env_end": m * 10 + 9,
                "ali_start": m * 10,
                "ali_end": m * 10 + 9,
                "hmm_from": 1,
                "hmm_to": 10,
                "cutoff": "gathering",
                "z": 1e8,
                "dom_z": 1e8,
            })
    dom_rows.sort(key=lambda r: (r["protein_uid"], r["env_start"], r["model_acc"]))
    dom_spec = TABLES["l1_domains"]
    io.write_table(
        pa.Table.from_pylist(dom_rows, schema=dom_spec.schema),
        dom_spec,
        root / dom_spec.location / f"library={LIB}" / f"stage={stage}" / "part-0.parquet",
    )

    cr_fu = ids.feature_uid(cuid_large, 0, 500, 1, ids.KIND["crispr_array"])
    cr_rows = []
    for k in range(120):
        s, e = k * 30, k * 30 + 28
        cr_rows.append({
            "feature_uid": cr_fu,
            "contig_uid": cuid_large,
            "region_uid": ids.region_uid(cuid_large, s, e, 1),
            "element": "repeat" if k % 2 == 0 else "spacer",
            "ordinal": k,
            "start": s,
            "end": e,
            "strand": 1,
            "seq": rng_bases[s:e].decode(),
            "contig_len": len(rng_bases),
        })
    cr_rows.sort(key=lambda r: (r["contig_uid"], r["feature_uid"], r["ordinal"]))
    cr_spec = TABLES["l1_crispr"]
    io.write_table(
        pa.Table.from_pylist(cr_rows, schema=cr_spec.schema),
        cr_spec,
        root / cr_spec.location / f"producer={CRISPR_PROD}" / f"stage={stage}" / "part-0.parquet",
    )

    nc_rows = []
    for k in range(80):
        s, e = k * 50, k * 50 + 45
        nfu = ids.feature_uid(cuid_large, s, e, 1, ids.KIND["ncrna"])
        nc_rows.append({
            "feature_uid": nfu,
            "contig_uid": cuid_large,
            "start": s,
            "end": e,
            "strand": 1,
            "model_acc": f"RF{k:05d}",
            "model_name": f"RNA_{k}",
            "model_len": 45,
            "mdl_start": 0,
            "mdl_end": 45,
            "mdl_kind": "cm",
            "bitscore": 55.0,
            "evalue_zref": 1e-10,
            "ga_bits": 30.0,
            "z_mb": 1e5,
            "trunc_5p": False,
            "trunc_3p": False,
            "gc": 0.5,
            "contig_len": len(rng_bases),
            "clan": None,
            "clan_winner": True,
        })
    nc_rows.sort(key=lambda r: (r["contig_uid"], r["start"], r["end"], r["strand"], r["model_acc"]))
    nc_spec = TABLES["l1_ncrna"]
    io.write_table(
        pa.Table.from_pylist(nc_rows, schema=nc_spec.schema),
        nc_spec,
        root / nc_spec.location / f"producer={NCRNA_PROD}" / f"stage={stage}" / "part-0.parquet",
    )

    tv_spec = TABLES["tape_version_def"]
    tv_path = root / tv_spec.location / f"tape_version={TV}" / "part-0.parquet"
    if not tv_path.exists():
        io.write_table(
            pa.table({"producer": pa.array([GCV], pa.string())}, schema=tv_spec.schema),
            tv_spec,
            tv_path,
        )

    ct_spec = TABLES["contig_tapes"]
    ordered_fp = sorted(fp_rows, key=lambda r: (r["start"], r["end"]))
    io.write_table(
        pa.table(
            {
                "contig_uid": pa.array([cuid_large], pa.binary(16)),
                "contig_len": pa.array([len(rng_bases)], pa.int64()),
                "is_circular": pa.array([False], pa.bool_()),
                "n_slots": pa.array([len(ordered_fp)], pa.uint32()),
                "feature_kinds": pa.array([[ids.KIND["cds"]] * len(ordered_fp)], pa.list_(pa.uint8())),
                "strands": pa.array([[1] * len(ordered_fp)], pa.list_(pa.int8())),
                "start_bps": pa.array([[r["start"] for r in ordered_fp]], pa.list_(pa.uint32())),
                "end_bps": pa.array([[r["end"] for r in ordered_fp]], pa.list_(pa.uint32())),
                "delta_bp_prev_slots": pa.array([[0] + [20] * (len(ordered_fp) - 1)], pa.list_(pa.int32())),
                "junction_topology_prevs": pa.array([[None] + [1] * (len(ordered_fp) - 1)], pa.list_(pa.uint8())),
                "orfs_to_contig_starts": pa.array([list(range(len(ordered_fp)))], pa.list_(pa.uint16())),
                "orfs_to_contig_ends": pa.array([list(reversed(range(len(ordered_fp))))], pa.list_(pa.uint16())),
                "slot_flags": pa.array([[0] * len(ordered_fp)], pa.list_(pa.uint8())),
                "protein_uids": pa.array([[r["protein_uid"] for r in ordered_fp]], pa.list_(pa.binary(16))),
                "feature_uids": pa.array([[r["feature_uid"] for r in ordered_fp]], pa.list_(pa.binary(16))),
            },
            schema=ct_spec.schema,
        ),
        ct_spec,
        root / ct_spec.location / f"tape_version={TV}" / f"stage={stage}" / "part-0.parquet",
    )

    # Ineligible stage artifacts & ledger (padded >= floor)
    ledger.write(
        root,
        stage,
        "ingest",
        [ledger.row(cuid_large, "contig", 1, 1, tools={"pad": big_pad})],
    )
    for rel_art in (
        f"l1/domain_scan/library={LIB}/stage={stage}/plan.json",
        f"l0seq/ingest_plan/stage={stage}/plan.json",
        f"l1/genecall_plan/stage={stage}/plan.json",
    ):
        ap = root / rel_art
        ap.parent.mkdir(parents=True, exist_ok=True)
        ap.write_text(json.dumps({"pad": big_pad}, indent=2) + "\n")

    return {
        "shard_large": shard0_rel,
        "shard_small": shard1_rel,
        "ps_large": ps_large_rel,
        "ps_small": ps_small_rel,
        "cuid_large_hex": cuid_large.hex(),
    }


def _write_minimal_release_over_stage(root: Path, release: str, stage: str = "S0") -> dict:
    """Attach minimal L2/L3/dim release tables onto `_write_full_synthetic_stage` and build manifest + catalog."""
    import pyarrow.parquet as pq

    catalog.define_release(root, release, [stage])
    ps_files = sorted((root / f"l0seq/protein_seq/gene_call_version={GCV}/stage={stage}").rglob("part-*.parquet"))
    puids = sorted({r["protein_uid"] for f in ps_files for r in pq.read_table(f).to_pylist()})

    cm_rows = []
    mc_rows = []
    for pu in puids:
        for lvl in ("nr90", "nr50"):
            cu = hashlib.blake2s(pu + lvl.encode(), digest_size=16).digest()
            cm_rows.append({"member_uid": pu, "level": lvl, "cluster_uid": cu, "rep_uid": pu, "cluster_params_hash": "abcd" * 4})
            mc_rows.append({"member_uid": pu, "level": lvl, "cluster_uid": cu, "rep_uid": pu})
    cm_rows.sort(key=lambda r: (r["level"], r["cluster_uid"], r["member_uid"]))
    mc_rows.sort(key=lambda r: (r["level"], r["member_uid"]))

    io.write_table(
        pa.Table.from_pylist(cm_rows, schema=TABLES["cluster_member"].schema),
        TABLES["cluster_member"],
        root / TABLES["cluster_member"].location / f"release={release}" / "part-0.parquet",
    )
    io.write_table(
        pa.Table.from_pylist(mc_rows, schema=TABLES["member_cluster"].schema),
        TABLES["member_cluster"],
        root / TABLES["member_cluster"].location / f"release={release}" / "part-0.parquet",
    )

    td_spec = TABLES["token_dict"]
    io.write_table(
        pa.table(
            {
                "token_id": pa.array([1], pa.uint64()),
                "level": pa.array(["nr90"], pa.string()),
                "source": pa.array(["mmseqs2"], pa.string()),
                "key": pa.array([cm_rows[0]["cluster_uid"].hex()], pa.string()),
                "n_slots": pa.array([220], pa.uint64()),
            },
            schema=td_spec.schema,
        ),
        td_spec,
        root / td_spec.location / f"release={release}" / "part-0.parquet",
    )

    ct_tbl = pq.read_table(root / f"l3/tapes/tape_version={TV}/stage={stage}/part-0.parquet").to_pylist()[0]
    n_slots = ct_tbl["n_slots"]
    tt_spec = TABLES["tape_tokens"]
    io.write_table(
        pa.table(
            {
                "contig_uid": pa.array([ct_tbl["contig_uid"]], pa.binary(16)),
                "family_tokens": pa.array([[None] * n_slots], pa.list_(pa.uint64())),
                "nr50_tokens": pa.array([[1] * n_slots], pa.list_(pa.uint64())),
                "nr90_tokens": pa.array([[1] * n_slots], pa.list_(pa.uint64())),
                "domain_family_tokens": pa.array([[[]] * n_slots], pa.list_(pa.list_(pa.uint64()))),
            },
            schema=tt_spec.schema,
        ),
        tt_spec,
        root / tt_spec.location / f"tape_version={TV}" / f"release={release}" / "part-0.parquet",
    )

    tp_spec = TABLES["token_postings"]
    io.write_table(
        pa.table(
            {
                "token_id": pa.array([1], pa.uint64()),
                "contig_uid": pa.array([ct_tbl["contig_uid"]], pa.binary(16)),
                "ordinal": pa.array([0], pa.uint32()),
                "seg_idx": pa.array([0], pa.uint16()),
                "feature_uid": pa.array([ct_tbl["feature_uids"][0]], pa.binary(16)),
                "start": pa.array([ct_tbl["start_bps"][0]], pa.int64()),
                "end": pa.array([ct_tbl["end_bps"][0]], pa.int64()),
                "strand": pa.array([1], pa.int8()),
                "n_slots": pa.array([n_slots], pa.uint32()),
                "is_circular": pa.array([False], pa.bool_()),
                "contig_len": pa.array([ct_tbl["contig_len"]], pa.int64()),
            },
            schema=tp_spec.schema,
        ),
        tp_spec,
        root / tp_spec.location / f"release={release}" / f"tape_version={TV}" / "token_bucket=all" / "part-0.parquet",
    )

    gi_rows = pq.read_table(root / f"l0seq/genome_input/stage={stage}/part-0.parquet").to_pylist()
    ci_map = {r["contig_uid"]: r["contig_len"] for r in pq.read_table(root / f"l0seq/contig_index/stage={stage}/part-0.parquet").to_pylist()}
    cd_spec = TABLES["contig_dim"]
    io.write_table(
        pa.Table.from_pylist(
            [
                {
                    "contig_uid": r["contig_uid"],
                    "genome_uid": r["genome_uid"],
                    "contig_len": ci_map[r["contig_uid"]],
                    "is_circular": False,
                    "tier": None,
                    "assembly_quality": "complete",
                    "tax_order": None,
                    "is_species_rep": False,
                    "n_genomes": 1,
                }
                for r in sorted(gi_rows, key=lambda x: x["contig_uid"])
            ],
            schema=cd_spec.schema,
        ),
        cd_spec,
        root / cd_spec.location / f"release={release}" / "part-0.parquet",
    )
    gd_spec = TABLES["genome_dim"]
    io.write_table(
        pa.Table.from_pylist(
            [
                {
                    "genome_uid": gi_rows[0]["genome_uid"],
                    "n_contigs": len(gi_rows),
                    "genome_len": sum(ci_map.values()),
                    "kind": "prokaryote",
                    "genetic_code": 11,
                    "assembly_quality": "complete",
                    "tier": None,
                    "tax_order": None,
                    "is_species_rep": False,
                }
            ],
            schema=gd_spec.schema,
        ),
        gd_spec,
        root / gd_spec.location / f"release={release}" / "part-0.parquet",
    )

    man = catalog.build_manifest(root, release, [stage])
    catalog.write_manifest(man, catalog.manifest_path(root, release))
    catalog.generate_catalog(man, root / f"catalog/release={release}.duckdb", root=root)
    return man


def test_registry_and_profile_cold_stages():
    assert "stage_archived" in ARTIFACTS
    spec = ARTIFACTS["stage_archived"]
    assert spec.location == "archived"
    assert spec.partition_keys == ()
    assert spec.in_manifest is False
    assert spec.small_ok is True
    got = catalog.classify_artifact("archived/stage=S1.json")
    assert got is not None and got[0].name == "stage_archived" and got[2] == ""

    pod_prof = profile.load(REPO / "profiles/wilkcomp02.yaml")
    assert pod_prof.cold_stages == "/stor/work/Wilke/if2453/all-the-data/cold_stages"

    oci_prof = profile.load(REPO / "profiles/oci_bm_opt3.yaml")
    assert oci_prof.cold_stages is None


def test_default_64_mib_floor_and_strict_stor_refusal(tmp_path):
    root = tmp_path / "root"
    cold = tmp_path / "cold"
    _write_full_synthetic_stage(root, "S0")

    all_rels = sorted(p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file())
    tar_p = tmp_path / "s0.tar"
    tar_sha = _make_tar(tar_p, root, all_rels)

    # Default floor is 67,108,864 B (64 MiB): synthetic stage has 0 files >= 64 MiB -> clean no-op
    rc = cli.main(
        [
            "stage",
            "tier",
            "--root",
            str(root),
            "--stage",
            "S0",
            "--cold-dir",
            str(cold),
            "--tar",
            f"{tar_p}={tar_sha}",
            "--copy",
            f"tower:/mnt/user/backup/s0.tar={tar_sha}",
        ]
    )
    assert rc == 0
    assert not (root / "archived/stage=S0.json").exists()
    assert not cold.exists() or not list(cold.rglob("*"))

    # Strict AGENTS §7.3 refusal whenever cold_dir is /stor/... (direct or via symlink) and min_file_bytes < 64 MiB
    for floor in (1, 2048, 67_108_863):
        with pytest.raises(ValueError, match="67108864|64 MiB|/stor"):
            catalog.tier_stage(
                root,
                "S0",
                cold_dir=Path("/stor/work/Wilke/if2453/never_touched_test"),
                min_file_bytes=floor,
                tars=[f"{tar_p}={tar_sha}"],
                copies=[f"tower:/mnt/user/backup/s0.tar={tar_sha}"],
            )
        rc_stor = cli.main(
            [
                "stage",
                "tier",
                "--root",
                str(root),
                "--stage",
                "S0",
                "--cold-dir",
                "/stor/work/Wilke/if2453/never_touched_test",
                "--min-file-bytes",
                str(floor),
                "--tar",
                f"{tar_p}={tar_sha}",
                "--copy",
                f"tower:/mnt/user/backup/s0.tar={tar_sha}",
            ]
        )
        assert rc_stor == 2

    sym_stor = tmp_path / "stor_link"
    sym_stor.symlink_to("/stor/work/Wilke/if2453/never_touched_test")
    with pytest.raises(ValueError, match="67108864|64 MiB|/stor"):
        catalog.tier_stage(
            root,
            "S0",
            cold_dir=sym_stor,
            min_file_bytes=4096,
            tars=[f"{tar_p}={tar_sha}"],
            copies=[f"tower:/mnt/user/backup/s0.tar={tar_sha}"],
        )


def test_eligible_vs_ineligible_tables_and_mixed_floor_filtering(tmp_path):
    root = tmp_path / "root"
    cold = tmp_path / "cold"
    info = _write_full_synthetic_stage(root, "S0")

    floor = 2500
    assert (root / info["shard_large"]).stat().st_size >= floor
    assert (root / info["shard_small"]).stat().st_size < floor
    assert (root / info["ps_large"]).stat().st_size >= floor
    assert (root / info["ps_small"]).stat().st_size < floor

    before_shas = {
        p.relative_to(root).as_posix(): _sha256(p)
        for p in sorted(root.rglob("*"))
        if p.is_file()
    }

    # Split backup across two tars (exercising R-04 multi-tar verification as on early rM.2 stages)
    l0_rels = [r for r in before_shas if r.startswith("l0")]
    rest_rels = [r for r in before_shas if not r.startswith("l0")]
    tar1, tar2 = tmp_path / "l0seq.tar", tmp_path / "l1_l3.tar"
    sha1 = _make_tar(tar1, root, l0_rels)
    sha2 = _make_tar(tar2, root, rest_rels)

    rc = cli.main(
        [
            "stage",
            "tier",
            "--root",
            str(root),
            "--stage",
            "S0",
            "--cold-dir",
            str(cold),
            "--min-file-bytes",
            str(floor),
            "--tar",
            f"{tar1}={sha1}",
            "--tar",
            f"{tar2}={sha2}",
            "--copy",
            f"tower:/mnt/user/backup/l0seq.tar={sha1}",
            "--copy",
            f"tower:/mnt/user/backup/l1_l3.tar={sha2}",
        ]
    )
    assert rc == 0
    assert catalog._claimed_by("archived/stage=S0.json") == ("stage_archived", {})

    rec_path = root / "archived/stage=S0.json"
    assert rec_path.is_file()
    rec = json.loads(rec_path.read_text())
    assert rec["schema_version"] == 1
    assert rec["stage"] == "S0"
    assert rec["archived_by"] == "bio-box stage tier"
    assert Path(rec["cold_dir"]).resolve() == cold.resolve()
    assert len(rec["tars"]) == 2
    assert len(rec["copies"]) == 2
    # Deterministic schema: no timestamps or hostnames
    assert set(rec.keys()) == {
        "archived_by",
        "cold_dir",
        "copies",
        "schema_version",
        "stage",
        "tars",
        "tiered_files",
    }

    tiered_rels = [e["path"] for e in rec["tiered_files"]]
    assert tiered_rels == sorted(tiered_rels)

    # All 9 eligible tables' >= floor files + shard_large .fa.gz must be tiered
    want_tiered = {
        info["shard_large"],
        info["ps_large"],
        f"l0seq/igr/igr_version={IV}/stage=S0/part-0.parquet",
        f"l1/feature/producer={GCV}/stage=S0/part-0.parquet",
        f"l1/feature_protein/gene_call_version={GCV}/stage=S0/part-0.parquet",
        f"l1/protein_occurrence/gene_call_version={GCV}/stage=S0/part-0.parquet",
        f"l1/domains/library={LIB}/stage=S0/part-0.parquet",
        f"l1/crispr/producer={CRISPR_PROD}/stage=S0/part-0.parquet",
        f"l1/ncrna/producer={NCRNA_PROD}/stage=S0/part-0.parquet",
        f"l3/tapes/tape_version={TV}/stage=S0/part-0.parquet",
    }
    assert set(tiered_rels) == want_tiered

    for e in rec["tiered_files"]:
        rel = e["path"]
        assert not (root / rel).exists(), f"{rel} still exists on hot root"
        cp = cold / rel
        assert cp.is_file() and cp.stat().st_size >= floor
        assert cp.stat().st_size == e["size_bytes"]
        assert _sha256(cp) == before_shas[rel] == e["sha256"]

    # < floor files, .fai/.gzi sidecars, and all ineligible tables/artifacts MUST stay hot on root
    must_stay_hot = {
        info["shard_small"],
        info["shard_large"] + ".fai",
        info["shard_large"] + ".gzi",
        info["shard_small"] + ".fai",
        info["shard_small"] + ".gzi",
        info["ps_small"],
        "l0/l0_manifest/stage=S0/part-0.parquet",
        "l0seq/contig_index/stage=S0/part-0.parquet",
        "l0seq/seq_locator/stage=S0/part-0.parquet",
        "l0seq/contig_occurrence/stage=S0/source=test_src/part-0.parquet",
        "l0seq/contig_label/stage=S0/part-0.parquet",
        "l0seq/genome_input/stage=S0/part-0.parquet",
        f"l1/domain_scan/library={LIB}/stage=S0/plan.json",
        "l0seq/ingest_plan/stage=S0/plan.json",
        "l1/genecall_plan/stage=S0/plan.json",
        "ledger/stage=S0/step=ingest/part-0.parquet",
    }
    for rel in must_stay_hot:
        assert (root / rel).is_file(), f"hot file missing: {rel}"
        assert not (cold / rel).exists(), f"ineligible/<floor file copied to cold: {rel}"

    # Pruned empty leaf dir (e.g. protein_prefix=00) vs preserved non-empty dir (protein_prefix=ff and seq_shards/stage=S0)
    assert not (root / f"l0seq/protein_seq/gene_call_version={GCV}/stage=S0/protein_prefix=00").exists()
    assert (root / f"l0seq/protein_seq/gene_call_version={GCV}/stage=S0/protein_prefix=ff").is_dir()
    assert (root / "l0seq/seq_shards/stage=S0").is_dir()


def test_pre_move_guards_and_r04_tar_copy_refusals(tmp_path):
    root = tmp_path / "root"
    cold = tmp_path / "cold"
    info = _write_full_synthetic_stage(root, "S0")
    floor = 2500
    all_rels = sorted(p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file())
    good_tar = tmp_path / "good.tar"
    good_sha = _make_tar(good_tar, root, all_rels)
    good_copy = f"tower:/mnt/user/backup/good.tar={good_sha}"

    # 1. STOP file guard
    (root / "STOP").write_text("halt\n")
    assert cli.main(["stage", "tier", "--root", str(root), "--stage", "S0", "--cold-dir", str(cold),
                     "--min-file-bytes", str(floor), "--tar", f"{good_tar}={good_sha}", "--copy", good_copy]) == 2
    (root / "STOP").unlink()

    # 2. Missing stage
    assert cli.main(["stage", "tier", "--root", str(root), "--stage", "S9", "--cold-dir", str(cold),
                     "--min-file-bytes", str(floor), "--tar", f"{good_tar}={good_sha}", "--copy", good_copy]) == 2

    # 3. Missing cold_dir and no profile with cold_stages
    oci_prof = REPO / "profiles/oci_bm_opt3.yaml"
    assert cli.main(["stage", "tier", "--root", str(root), "--stage", "S0", "--profile", str(oci_prof),
                     "--min-file-bytes", str(floor), "--tar", f"{good_tar}={good_sha}", "--copy", good_copy]) == 2

    # 4. cold_dir inside root
    assert cli.main(["stage", "tier", "--root", str(root), "--stage", "S0", "--cold-dir", str(root / "sub_cold"),
                     "--min-file-bytes", str(floor), "--tar", f"{good_tar}={good_sha}", "--copy", good_copy]) == 2

    # 5. Incomplete stage: `.publishing.json` intent file in runs/stage=S0
    pub_intent = root / "runs/stage=S0/tapes.publishing.json"
    pub_intent.parent.mkdir(parents=True, exist_ok=True)
    pub_intent.write_text("{}\n")
    assert cli.main(["stage", "tier", "--root", str(root), "--stage", "S0", "--cold-dir", str(cold),
                     "--min-file-bytes", str(floor), "--tar", f"{good_tar}={good_sha}", "--copy", good_copy]) == 2
    pub_intent.unlink()

    # 6. Incomplete stage: missing contig_tapes (e.g. stored-only or interrupted stage)
    tapes_p = root / f"l3/tapes/tape_version={TV}/stage=S0/part-0.parquet"
    saved_tapes = tapes_p.read_bytes()
    tapes_p.unlink()
    assert cli.main(["stage", "tier", "--root", str(root), "--stage", "S0", "--cold-dir", str(cold),
                     "--min-file-bytes", str(floor), "--tar", f"{good_tar}={good_sha}", "--copy", good_copy]) == 2
    tapes_p.write_bytes(saved_tapes)

    # 7. Wrong tar sha256
    assert cli.main(["stage", "tier", "--root", str(root), "--stage", "S0", "--cold-dir", str(cold),
                     "--min-file-bytes", str(floor), "--tar", f"{good_tar}={'0' * 64}",
                     "--copy", f"tower:/mnt/user/backup/good.tar={'0' * 64}"]) == 2

    # 8. Missing eligible member from tar
    partial_tar = tmp_path / "partial.tar"
    partial_sha = _make_tar(partial_tar, root, [r for r in all_rels if r != info["ps_large"]])
    assert cli.main(["stage", "tier", "--root", str(root), "--stage", "S0", "--cold-dir", str(cold),
                     "--min-file-bytes", str(floor), "--tar", f"{partial_tar}={partial_sha}",
                     "--copy", f"tower:/mnt/user/backup/p.tar={partial_sha}"]) == 2

    # 9. Corrupted member bytes (same length, different sha256) in tar
    bad_member_tar = tmp_path / "bad_member.tar"
    raw = (root / info["ps_large"]).read_bytes()
    flipped = bytes([raw[0] ^ 0xFF]) + raw[1:]
    with tarfile.open(bad_member_tar, "w") as tf:
        for rel in all_rels:
            if rel == info["ps_large"]:
                ti = tarfile.TarInfo(name=rel)
                ti.size = len(flipped)
                tf.addfile(ti, stdio.BytesIO(flipped))
            else:
                tf.add(root / rel, arcname=rel)
    bm_sha = _sha256(bad_member_tar)
    assert cli.main(["stage", "tier", "--root", str(root), "--stage", "S0", "--cold-dir", str(cold),
                     "--min-file-bytes", str(floor), "--tar", f"{bad_member_tar}={bm_sha}",
                     "--copy", f"tower:/mnt/user/backup/bm.tar={bm_sha}"]) == 2

    # 10. Symlink member in tar
    sym_tar = tmp_path / "sym.tar"
    with tarfile.open(sym_tar, "w") as tf:
        for rel in all_rels:
            if rel == info["ps_large"]:
                ti = tarfile.TarInfo(name=rel)
                ti.type = tarfile.SYMTYPE
                ti.linkname = "/etc/passwd"
                tf.addfile(ti)
            else:
                tf.add(root / rel, arcname=rel)
    sym_sha = _sha256(sym_tar)
    assert cli.main(["stage", "tier", "--root", str(root), "--stage", "S0", "--cold-dir", str(cold),
                     "--min-file-bytes", str(floor), "--tar", f"{sym_tar}={sym_sha}",
                     "--copy", f"tower:/mnt/user/backup/sym.tar={sym_sha}"]) == 2

    # 11. Pod-local or mismatched --copy
    assert cli.main(["stage", "tier", "--root", str(root), "--stage", "S0", "--cold-dir", str(cold),
                     "--min-file-bytes", str(floor), "--tar", f"{good_tar}={good_sha}",
                     "--copy", f"/stor/work/Wilke/if2453/good.tar={good_sha}"]) == 2
    assert cli.main(["stage", "tier", "--root", str(root), "--stage", "S0", "--cold-dir", str(cold),
                     "--min-file-bytes", str(floor), "--tar", f"{good_tar}={good_sha}",
                     "--copy", f"tower:/mnt/user/backup/good.tar={'f' * 64}"]) == 2

    # Nothing moved or written on any refusal
    assert not (root / "archived/stage=S0.json").exists()
    assert not cold.exists() or not list(cold.rglob("*"))
    assert (root / info["ps_large"]).is_file()


def test_crash_resume_overwrite_refusal_and_restore_roundtrip(tmp_path):
    root = tmp_path / "root"
    cold = tmp_path / "cold"
    info = _write_full_synthetic_stage(root, "S0")
    floor = 2500
    before_bytes = {
        p.relative_to(root).as_posix(): p.read_bytes()
        for p in sorted(root.rglob("*"))
        if p.is_file()
    }
    tar_p = tmp_path / "s0.tar"
    tar_sha = _make_tar(tar_p, root, sorted(before_bytes))
    copy_spec = f"tower:/mnt/user/backup/s0.tar={tar_sha}"

    # Simulate stale mismatched file in cold_dir -> must refuse without unlinking root
    stale = cold / info["ps_large"]
    stale.parent.mkdir(parents=True, exist_ok=True)
    stale.write_bytes(b"corrupt_stale_bytes" * 300)
    with pytest.raises(ValueError, match="mismatch|exists|sha256|size"):
        catalog.tier_stage(
            root, "S0", cold_dir=cold, min_file_bytes=floor,
            tars=[f"{tar_p}={tar_sha}"], copies=[copy_spec],
        )
    assert (root / info["ps_large"]).is_file()

    # Replace stale file with exact matching bytes (simulating crash mid-copy before archived/stage=S0.json)
    stale.write_bytes(before_bytes[info["ps_large"]])
    res = catalog.tier_stage(
        root, "S0", cold_dir=cold, min_file_bytes=floor,
        tars=[f"{tar_p}={tar_sha}"], copies=[copy_spec],
    )
    assert len(res["tiered_files"]) == 10
    assert not (root / info["ps_large"]).exists()

    # Simulate crash mid-unlink after archived/stage=S0.json was written (one straggler file still on root)
    straggler = root / info["ps_large"]
    straggler.parent.mkdir(parents=True, exist_ok=True)
    straggler.write_bytes(before_bytes[info["ps_large"]])
    res2 = catalog.tier_stage(
        root, "S0", cold_dir=cold, min_file_bytes=floor,
        tars=[f"{tar_p}={tar_sha}"], copies=[copy_spec],
    )
    assert len(res2["tiered_files"]) == 10
    assert not straggler.exists()

    # store._refuse_stage_written must still refuse overwriting a cold-tiered stage
    with pytest.raises(FileExistsError):
        seq_store._refuse_stage_written(root, root, "S0", ["l0seq/seq_shards/stage=S0"])

    # Restore from cold_dir: byte-identical root, cold_dir untouched (AGENTS §7.5), archived/stage=S0.json removed
    cold_before_restore = {
        p.relative_to(cold).as_posix(): _sha256(p)
        for p in sorted(cold.rglob("*"))
        if p.is_file()
    }
    assert cli.main(["stage", "restore", "--root", str(root), "--stage", "S0"]) == 0
    assert not (root / "archived/stage=S0.json").exists()
    after_restore = {
        p.relative_to(root).as_posix(): p.read_bytes()
        for p in sorted(root.rglob("*"))
        if p.is_file()
    }
    assert after_restore == before_bytes
    assert {
        p.relative_to(cold).as_posix(): _sha256(p)
        for p in sorted(cold.rglob("*"))
        if p.is_file()
    } == cold_before_restore

    # Re-tier and test fallback restore from tar when cold_dir is absent
    catalog.tier_stage(
        root, "S0", cold_dir=cold, min_file_bytes=floor,
        tars=[f"{tar_p}={tar_sha}"], copies=[copy_spec],
    )
    empty_cold = tmp_path / "unmounted_cold"
    assert cli.main([
        "stage", "restore", "--root", str(root), "--stage", "S0",
        "--cold-dir", str(empty_cold), "--tar", f"{tar_p}={tar_sha}",
    ]) == 0
    assert not (root / "archived/stage=S0.json").exists()
    assert {
        p.relative_to(root).as_posix(): p.read_bytes()
        for p in sorted(root.rglob("*"))
        if p.is_file()
    } == before_bytes


def test_verify_manifest_contracts_seqstore_and_sql_with_cold_stage(tmp_path):
    root = tmp_path / "zzz_root"
    cold = tmp_path / "aaa_cold"  # lexicographically < zzz_root, mirroring /stor/... < /tmp/...
    info = _write_full_synthetic_stage(root, "S0")
    man_before = _write_minimal_release_over_stage(root, "r0", "S0")
    man_path = root / "manifests/release=r0.json"
    man_bytes_before = man_path.read_bytes()
    hashes_before = contracts.content_hashes(man_before)

    cuid_large = bytes.fromhex(info["cuid_large_hex"])
    rf_before = catalog.ReleaseFiles.from_manifest(root, man_before)
    st_before = SeqStore(root, rf_before)
    try:
        subseq_before = st_before.get(cuid_large, 10, 90, 1)
    finally:
        st_before.close()

    all_rels = sorted(p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file())
    tar_p = tmp_path / "s0.tar"
    tar_sha = _make_tar(tar_p, root, all_rels)
    catalog.tier_stage(
        root, "S0", cold_dir=cold, min_file_bytes=2500,
        tars=[f"{tar_p}={tar_sha}"], copies=[f"tower:/mnt/user/backup/s0.tar={tar_sha}"],
    )

    # verify_manifest and release verify succeed with unchanged manifest_hash
    assert catalog.verify_manifest(man_before, root) == []
    assert cli.main(["release", "verify", "--root", str(root), "--release", "r0"]) == 0

    # Rebuilding manifest + catalog over cold-tiered S0 yields 100% identical manifest_hash and no cold_dir paths
    man_after = catalog.build_manifest(root, "r0", ["S0"])
    assert catalog.manifest_hash(man_after) == catalog.manifest_hash(man_before)
    assert man_after == man_before
    assert str(cold) not in json.dumps(man_after)
    assert man_path.read_bytes() == man_bytes_before

    # Contracts, SeqStore (.fa.gz in cold + .fai/.gzi in root), and DuckDB SQL connection (enable_external_access=false)
    assert contracts.check_shards(man_before) == []
    assert contracts.check_sort_order(man_before) == []
    assert contracts.check_statistics(man_before) == []
    assert contracts.content_hashes(man_before) == hashes_before

    rf_after = catalog.ReleaseFiles.from_manifest(root, man_before)
    st_after = SeqStore(root, rf_after)
    try:
        assert st_after.get(cuid_large, 10, 90, 1) == subseq_before
    finally:
        st_after.close()

    # 1) Pre-existing catalog/release=r0.duckdb (built BEFORE tier_stage!) opens seamlessly via temp-view shadowing
    con, sql_scratch = cli.sql_connection(root, "r0")
    try:
        n_prot = con.execute("SELECT count(*) FROM protein_seq").fetchone()[0]
        n_tapes = con.execute("SELECT count(*) FROM contig_tapes").fetchone()[0]
        assert n_prot == 13
        assert n_tapes == 1
    finally:
        con.close()
        shutil.rmtree(sql_scratch, ignore_errors=True)

    # 2) Newly generated catalog built AFTER tier_stage also opens and queries cold-tiered tables cleanly
    fresh_cat = catalog.generate_catalog(man_before, out_path=tmp_path / "cold_cat.duckdb", root=root)
    con2 = catalog.open_catalog(fresh_cat)
    try:
        assert con2.execute("SELECT count(*) FROM protein_seq").fetchone()[0] == 13
        assert con2.execute("SELECT count(*) FROM l1_domains").fetchone()[0] == 216
    finally:
        con2.close()

    # Corrupting cold file bytes must fail verify_manifest and `release verify`
    cold_ps = cold / info["ps_large"]
    orig_ps = cold_ps.read_bytes()
    cold_ps.write_bytes(orig_ps[:-1] + bytes([orig_ps[-1] ^ 0xFF]))
    probs = catalog.verify_manifest(man_before, root)
    assert probs and any("sha256" in p for p in probs)
    assert cli.main(["release", "verify", "--root", str(root), "--release", "r0"]) == 1
    cold_ps.write_bytes(orig_ps)

    # Leaving a duplicate straggler on /tmp must also be flagged by verify_manifest
    dup_hot = root / info["ps_large"]
    dup_hot.parent.mkdir(parents=True, exist_ok=True)
    dup_hot.write_bytes(orig_ps)
    probs_dup = catalog.verify_manifest(man_before, root)
    assert probs_dup and any(info["ps_large"] in p for p in probs_dup)
    dup_hot.unlink()
    assert catalog.verify_manifest(man_before, root) == []


def test_pod_run_and_example_launch_bind_cold_stages_ro_without_clobbering_rw(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    captured = tmp_path / "argv.txt"

    (bin_dir / "systemd-run").write_text(
        "#!/usr/bin/env bash\n"
        "while [ \"$#\" -gt 0 ]; do\n"
        "  case \"$1\" in\n"
        "    -p) shift 2 ;;\n"
        "    -*) shift ;;\n"
        "    *) break ;;\n"
        "  esac\n"
        "done\n"
        "exec \"$@\"\n"
    )
    (bin_dir / "ionice").write_text(
        "#!/usr/bin/env bash\n"
        "while [ \"$#\" -gt 0 ]; do\n"
        "  case \"$1\" in\n"
        "    -*) shift 2 ;;\n"
        "    *) break ;;\n"
        "  esac\n"
        "done\n"
        "exec \"$@\"\n"
    )
    (bin_dir / "nice").write_text(
        "#!/usr/bin/env bash\n"
        "shift 2\n"
        "exec \"$@\"\n"
    )
    (bin_dir / "singularity").write_text(
        f"#!/usr/bin/env bash\nprintf '%s\\n' \"$@\" > {str(captured)!r}\n"
    )
    for p in bin_dir.iterdir():
        p.chmod(0o755)

    cold_dir = tmp_path / "cold_stages"
    cold_dir.mkdir()
    sif = tmp_path / "runtime.sif"
    sif.write_text("sif")
    prof = tmp_path / "prof.yaml"
    prof.write_text(
        f"max_threads_day: 4\n"
        f"max_threads_night: 4\n"
        f"mem_scope: 4G\n"
        f"tmp: {tmp_path}\n"
        f"nice_monolithic: 19\n"
        f"nice_fanout: 15\n"
        f"cold_stages: {cold_dir}\n"
    )

    env = {**os.environ, "PATH": f"{bin_dir}:{os.environ['PATH']}", "BIOBOX_POD_IMAGE": str(sif)}

    # 1. Default invocation automatically binds cold_stages read-only (:ro)
    subprocess.run(
        ["bash", str(REPO / "scripts/pod_run.sh"), "--profile", str(prof), "--", "unit-ro", "release", "verify"],
        check=True,
        env=env,
    )
    args_ro = captured.read_text().splitlines()
    assert f"{cold_dir}:{cold_dir}:ro" in args_ro

    # 2. Explicit RW --bind for `bio-box stage tier` is NOT clobbered by a duplicate :ro bind
    captured.unlink()
    subprocess.run(
        [
            "bash",
            str(REPO / "scripts/pod_run.sh"),
            "--profile",
            str(prof),
            "--bind",
            f"{cold_dir}:{cold_dir}",
            "--",
            "unit-rw",
            "stage",
            "tier",
        ],
        check=True,
        env=env,
    )
    args_rw = captured.read_text().splitlines()
    assert f"{cold_dir}:{cold_dir}" in args_rw
    assert f"{cold_dir}:{cold_dir}:ro" not in args_rw


def test_shadow_cold_stage_views_preserves_legacy_catalog_temp_views(tmp_path):
    """Regression check for C-21b legacy catalogs: `_shadow_cold_stage_views` must shadow only stored
    `COLD_STAGE_TABLES` views whose stage file paths moved, never creating views for dropped/absent
    release-level views such as a pre-C-21b catalog without `genome_dim`."""
    import duckdb

    root = tmp_path / "root"
    cold = tmp_path / "cold"
    _write_full_synthetic_stage(root, "S0")
    _write_minimal_release_over_stage(root, "r0", "S0")
    cat_path = root / "catalog/release=r0.duckdb"

    raw = duckdb.connect(str(cat_path))
    try:
        for stmt in (
            "DROP VIEW IF EXISTS genome_member",
            "DROP MACRO TABLE IF EXISTS genomes_of",
            "DROP MACRO TABLE IF EXISTS genome_dim_now",
            "DROP VIEW IF EXISTS genome_dim",
        ):
            raw.execute(stmt)
    finally:
        raw.close()

    all_rels = sorted(p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file())
    tar_p = tmp_path / "s0.tar"
    tar_sha = _make_tar(tar_p, root, all_rels)
    catalog.tier_stage(
        root, "S0", cold_dir=cold, min_file_bytes=2500,
        tars=[f"{tar_p}={tar_sha}"], copies=[f"tower:/mnt/user/backup/s0.tar={tar_sha}"],
    )

    con = catalog.open_catalog(cat_path)
    try:
        assert con.execute("SELECT count(*) FROM genome_dim_now()").fetchone()[0] == 0
        assert con.execute("SELECT count(*) FROM protein_seq").fetchone()[0] == 13
    finally:
        con.close()

