"""Ring R1: unit tests for `bio-box search reseek` & `sql --reseek` (card W-47; SD-04, SD-21, S-04, MR-12)."""

from __future__ import annotations

import hashlib
import math
import os
import stat
import sys
from pathlib import Path

import pytest

from biobox import ids
from biobox.search import reseek

pytestmark = [pytest.mark.covers("W-47", "SD-04", "SD-21", "S-04", "MR-12")]

_AA1_TO_3 = {
    "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE", "G": "GLY", "H": "HIS",
    "I": "ILE", "K": "LYS", "L": "LEU", "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN",
    "R": "ARG", "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR",
}


def _helix_coords(n: int) -> list[tuple[float, float, float]]:
    """Idealized alpha-helix C-alpha trace (~3.8 A C-alpha spacing)."""
    coords = []
    for i in range(n):
        theta = i * (100.0 * math.pi / 180.0)
        coords.append((2.3 * math.cos(theta), 2.3 * math.sin(theta), 1.5 * i))
    return coords


def _write_pdb(path: Path, seq: str, coords: list[tuple[float, float, float]], *, bfactors: list[float] | None = None,
               with_altloc_and_second_chain: bool = False) -> None:
    lines: list[str] = ["MODEL        1"]
    atom_serial = 1
    for idx, (aa, (x, y, z)) in enumerate(zip(seq, coords), start=1):
        res3 = _AA1_TO_3[aa]
        bf = bfactors[idx - 1] if bfactors is not None else 85.0
        if with_altloc_and_second_chain and idx == 2:
            # AltLoc A and B on residue 2: parser must keep A once, not duplicate residue 2
            lines.append(
                f"ATOM  {atom_serial:5d}  CA A{res3} A{idx:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  0.60{bf:6.2f}           C"
            )
            atom_serial += 1
            lines.append(
                f"ATOM  {atom_serial:5d}  CA B{res3} A{idx:4d}    {x + 0.2:8.3f}{y:8.3f}{z:8.3f}  0.40{bf - 10.0:6.2f}           C"
            )
            atom_serial += 1
        else:
            lines.append(
                f"ATOM  {atom_serial:5d}  CA  {res3} A{idx:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00{bf:6.2f}           C"
            )
            atom_serial += 1
        # Add a non-CA backbone atom to ensure only CA is extracted
        lines.append(
            f"ATOM  {atom_serial:5d}  N   {res3} A{idx:4d}    {x - 1.2:8.3f}{y:8.3f}{z:8.3f}  1.00{bf:6.2f}           N"
        )
        atom_serial += 1
    lines.append("TER")
    if with_altloc_and_second_chain:
        # Chain B + MODEL 2 should be ignored when extracting the first chain of MODEL 1
        lines.append(f"ATOM  {atom_serial:5d}  CA  TRP B   1      10.000  10.000  10.000  1.00 50.00           C")
        lines.append("ENDMDL")
        lines.append("MODEL        2")
        lines.append("ATOM      1  CA  TYR A   1      20.000  20.000  20.000  1.00 40.00           C")
    lines.append("ENDMDL")
    lines.append("END")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_mmcif(path: Path, seq: str, coords: list[tuple[float, float, float]], *, bfactors: list[float] | None = None) -> None:
    lines = [
        "data_test",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.label_atom_id",
        "_atom_site.label_alt_id",
        "_atom_site.label_comp_id",
        "_atom_site.auth_asym_id",
        "_atom_site.label_seq_id",
        "_atom_site.pdbx_PDB_ins_code",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.B_iso_or_equiv",
        "_atom_site.pdbx_PDB_model_num",
    ]
    serial = 1
    for idx, (aa, (x, y, z)) in enumerate(zip(seq, coords), start=1):
        res3 = _AA1_TO_3[aa]
        bf = bfactors[idx - 1] if bfactors is not None else 91.5
        lines.append(f"ATOM {serial} CA . {res3} A {idx} ? {x:.3f} {y:.3f} {z:.3f} {bf:.2f} 1")
        serial += 1
        lines.append(f"ATOM {serial} CB . {res3} A {idx} ? {x + 1.5:.3f} {y:.3f} {z:.3f} {bf:.2f} 1")
        serial += 1
    # Second chain B should not contaminate chain A
    lines.append(f"ATOM {serial} CA . TRP B 1 ? 9.000 9.000 9.000 30.00 1")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_cal(path: Path, label: str, seq: str, coords: list[tuple[float, float, float]]) -> None:
    lines = [f">{label}"]
    for aa, (x, y, z) in zip(seq, coords):
        lines.append(f"{aa}\t{x:.3f}\t{y:.3f}\t{z:.3f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_parse_pdb_mmcif_and_cal_ca_extraction(tmp_path):
    """Streaming .pdb, .cif/.mmcif, and .cal parsers extract exact 1-letter sequence, n_residues, plddt_mean, and sha256."""
    seq = "MKTAYIAKQRQISFVKSHFSRQLE"
    coords = _helix_coords(len(seq))
    bfs = [80.0 + (i % 10) for i in range(len(seq))]
    expected_plddt = sum(bfs) / len(bfs)

    pdb_p = tmp_path / f"{ids.protein_uid(seq).hex()}.pdb"
    _write_pdb(pdb_p, seq, coords, bfactors=bfs, with_altloc_and_second_chain=True)
    got_pdb = reseek.parse_structure_file(pdb_p)
    assert got_pdb["format"] == "pdb"
    assert got_pdb["seq"] == seq
    assert got_pdb["n_residues"] == len(seq)
    assert got_pdb["plddt_mean"] == pytest.approx(expected_plddt, rel=1e-5)
    assert got_pdb["sha256"] == hashlib.sha256(pdb_p.read_bytes()).hexdigest()

    cif_p = tmp_path / f"{ids.protein_uid(seq).hex()}.cif"
    _write_mmcif(cif_p, seq, coords, bfactors=bfs)
    got_cif = reseek.parse_structure_file(cif_p)
    assert got_cif["format"] == "cif"
    assert got_cif["seq"] == seq
    assert got_cif["n_residues"] == len(seq)
    assert got_cif["plddt_mean"] == pytest.approx(expected_plddt, rel=1e-5)

    cal_p = tmp_path / f"{ids.protein_uid(seq).hex()}.cal"
    _write_cal(cal_p, ids.protein_uid(seq).hex(), seq, coords)
    got_cal = reseek.parse_structure_file(cal_p)
    assert got_cal["format"] == "cal"
    assert got_cal["seq"] == seq
    assert got_cal["n_residues"] == len(seq)
    assert got_cal["plddt_mean"] is None


def test_sequence_uid_mismatch_refusal_vs_no_verify_seq(tmp_path):
    """Mismatched protein_uid vs CA sequence is refused under --verify-seq and accepted under --no-verify-seq."""
    seq_real = "MKTAYIAKQRQISFVKSHFSRQLE"
    seq_wrong = "MGGGGGGGGGGGGGGGGGGGGGGG"
    wrong_uid = ids.protein_uid(seq_wrong)
    pdb_mismatch = tmp_path / f"{wrong_uid.hex()}.pdb"
    _write_pdb(pdb_mismatch, seq_real, _helix_coords(len(seq_real)))

    with pytest.raises(reseek.ReseekError, match="protein_uid"):
        reseek.load_query_structures([pdb_mismatch], verify_seq=True)

    loaded = reseek.load_query_structures([pdb_mismatch], verify_seq=False)
    assert len(loaded) == 1
    assert loaded[0].protein_uid == wrong_uid
    assert loaded[0].seq_verified is False
    assert loaded[0].n_residues == len(seq_real)


def test_coordinate_conversion_1_based_inclusive_to_0_based_half_open():
    """Reseek 1-based inclusive qlo..qhi / tlo..thi convert to 0-based half-open [start, end) and refuse invalid spans."""
    qs, qe, ts, te, qcov, tcov = reseek.convert_coords_1_to_0(1, 100, 100, 6, 85, 160)
    assert (qs, qe) == (0, 100)
    assert (ts, te) == (5, 85)
    assert qcov == pytest.approx(1.0)
    assert tcov == pytest.approx(0.5)

    # Single-residue alignment (qlo == qhi == 5 -> [4, 5))
    qs2, qe2, _, _, _, _ = reseek.convert_coords_1_to_0(5, 5, 50, 1, 1, 50)
    assert (qs2, qe2) == (4, 5)

    # Invalid coordinates must raise ReseekError
    for bad in (
        (0, 10, 100, 1, 10, 100),    # qlo == 0 (not 1-based)
        (15, 10, 100, 1, 10, 100),   # qlo > qhi
        (1, 101, 100, 1, 10, 100),   # qhi > ql
        (1, 10, 100, 1, 55, 50),     # thi > tl
    ):
        with pytest.raises(reseek.ReseekError):
            reseek.convert_coords_1_to_0(*bad)


def test_planner_edgar2026_cpu_min_sharding_and_overrides(tmp_path):
    """plan_reseek_tasks enforces <= 200 CPU-min per subprocess using Edgar 2026 Table 1 rates and --max-queries-per-shard."""
    # At 54M targets (AFDB50), sensitive = 15.36 CPU-min/query -> floor(200 / 15.36) = 13 queries/shard
    est_sens = reseek.estimate_query_cpu_min(54_000_000, "sensitive")
    est_fast = reseek.estimate_query_cpu_min(54_000_000, "fast")
    assert est_sens == pytest.approx(15.36)
    assert est_fast == pytest.approx(3.90)

    queries = [{"protein_uid": bytes([i]) * 16} for i in range(30)]
    dbs = [{"db_key": "afdb50", "n_structures": 54_000_000}]
    tasks = reseek.plan_reseek_tasks(
        queries, dbs, ("family", "superfamily", "fold"), mode="sensitive", max_cpu_min=200.0,
    )
    # 30 queries / 13 max per shard = 3 query shards * 3 standards = 9 tasks
    assert len(tasks) == 9
    assert all(t["est_cpu_min"] <= 200.0 + 1e-6 for t in tasks)
    covered = {(q_idx, t["db_key"], t["model_standard"]) for t in tasks for q_idx in t["query_indices"]}
    expected = {(q_idx, "afdb50", std) for q_idx in range(30) for std in ("family", "superfamily", "fold")}
    assert covered == expected

    # --max-queries-per-shard override splits even small DBs
    small_dbs = [{"db_key": "pdb100", "n_structures": 200_000}]
    tasks_override = reseek.plan_reseek_tasks(
        queries[:7], small_dbs, ("superfamily",), mode="fast", max_cpu_min=200.0, max_queries_per_shard=3,
    )
    assert [t["query_indices"] for t in tasks_override] == [[0, 1, 2], [3, 4, 5], [6]]


def test_db_specs_duplicate_and_mutable_root_refusal(tmp_path):
    """--db refuses duplicate db_keys and paths inside a mutable --root, and estimates structures from .bcb size."""
    root = tmp_path / "root"
    root.mkdir()
    outside_bcb = tmp_path / "ext" / "afdb_mini.bcb"
    outside_bcb.parent.mkdir()
    outside_bcb.write_bytes(b"BCB3" * (1536 * 10 // 4))  # 15,360 bytes -> ~10 structures

    specs = reseek.load_db_specs([f"afdb={outside_bcb}"], root=root)
    assert len(specs) == 1
    assert specs[0].db_key == "afdb"
    assert specs[0].bytes == 15360
    assert specs[0].n_structures == 10
    assert specs[0].n_structures_is_estimate is True

    # Explicit --db-structures hint overrides byte estimate
    specs_hint = reseek.load_db_specs([f"afdb={outside_bcb}"], root=root, db_structures=["afdb=42"])
    assert specs_hint[0].n_structures == 42
    assert specs_hint[0].n_structures_is_estimate is False

    # Duplicate db_key refused
    other_bcb = tmp_path / "ext" / "other.bcb"
    other_bcb.write_bytes(b"BCB3" * 100)
    with pytest.raises(reseek.ReseekError, match="duplicate"):
        reseek.load_db_specs([f"afdb={outside_bcb}", f"afdb={other_bcb}"], root=root)

    # Mutable path inside --root refused
    inside_bcb = root / "bad.bcb"
    inside_bcb.write_bytes(b"BCB3" * 100)
    with pytest.raises(reseek.ReseekError, match="root"):
        reseek.load_db_specs([f"bad={inside_bcb}"], root=root)


def test_reseek_bin_resolution_and_missing_refusal(tmp_path):
    """resolve_reseek_bin checks --reseek-bin -> $BIOBOX_RESEEK_BIN -> PATH and refuses cleanly when absent."""
    with pytest.raises(reseek.ReseekError, match="reseek"):
        reseek.resolve_reseek_bin(None, env={"PATH": str(tmp_path / "empty_bin")})

    fake = tmp_path / "my_reseek"
    fake.write_text(f"#!{sys.executable}\nimport sys\nif '-version' in sys.argv:\n    print('reseek v3.0-unit')\n", encoding="utf-8")
    fake.chmod(fake.stat().st_mode | stat.S_IXUSR)

    resolved, ver = reseek.resolve_reseek_bin(None, env={"BIOBOX_RESEEK_BIN": str(fake), "PATH": ""})
    assert resolved == fake.resolve()
    assert ver == "reseek v3.0-unit"


def test_sql_reseek_name_validation():
    """Reseek mount names in `bio-box sql --reseek NAME=DIR` must be valid identifiers and not collide with TABLES."""
    assert reseek.validate_reseek_name("st") == "st"
    assert reseek.validate_reseek_name("afdb_v3") == "afdb_v3"
    for bad in ("1st", "bad-name", "l1_domains", "protein_seq"):
        with pytest.raises(ValueError):
            reseek.validate_reseek_name(bad)


def test_manifest_tsv_bca_proteins_file_and_panel_filtering(tmp_path):
    """Manifest TSV, .bca precompiled inputs, --proteins-file, and --panel candidate filtering intersect cleanly."""
    s1 = "MKTAYIAKQRQISFVKSHFSRQLE"
    s2 = "MGGGGGGGGGGGGGGGGGGGGGGG"
    s3 = "MAAAAAAAAAAAAAAAAAAAAAAA"
    u1, u2, u3 = ids.protein_uid(s1), ids.protein_uid(s2), ids.protein_uid(s3)

    p1 = tmp_path / "fold1.pdb"
    _write_pdb(p1, s1, _helix_coords(len(s1)), bfactors=[80.0] * len(s1))
    p2 = tmp_path / "fold2.bca"
    p2.write_bytes(b"BCA3_PRECOMPILED_MOCK")
    p3 = tmp_path / f"{u3.hex()}.pdb"
    _write_pdb(p3, s3, _helix_coords(len(s3)), bfactors=[90.0] * len(s3))

    manifest_tsv = tmp_path / "queries_manifest.tsv"
    manifest_tsv.write_text(
        f"# protein_uid\tpath\tplddt_mean\n"
        f"{u1.hex()}\t{p1}\t94.25\n"
        f"{u2.hex()}\t{p2}\n",
        encoding="utf-8",
    )

    pfile = tmp_path / "candidates.txt"
    pfile.write_text(f"{u1.hex()}\n{u3.hex()}\n", encoding="utf-8")

    panel_dir = tmp_path / "panel_prev"
    panel_dir.mkdir()
    (panel_dir / "unannotated_proteins.txt").write_text(f"{u1.hex()}\n{u2.hex()}\n", encoding="utf-8")

    # Intersection of {u1, u2, u3} with --proteins-file {u1, u3} and --panel {u1, u2} leaves {u1}
    loaded = reseek.load_query_structures(
        [manifest_tsv, p3],
        proteins_file=pfile,
        panel_dir=panel_dir,
        verify_seq=False,
    )
    assert [q.protein_uid for q in loaded] == [u1]
    assert loaded[0].plddt_mean == pytest.approx(94.25, rel=1e-5)

    # Without candidate filter, .bca is accepted under verify_seq=False with format='bca' and plddt_mean=None
    all_loaded = reseek.load_query_structures([manifest_tsv], verify_seq=False)
    by_uid = {q.protein_uid: q for q in all_loaded}
    assert by_uid[u2].format == "bca"
    assert by_uid[u2].plddt_mean is None

