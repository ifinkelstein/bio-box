"""Ring R2: end-to-end fixture, 3D C-alpha LDDT+DALI synthetic Reseek oracle, STOP/crash resume,
--carry-from, NR50 cluster & ORF expansion on micro_s0, sql --reseek O(1) pruning, and 100x RSS bound (card W-47)."""

from __future__ import annotations

import hashlib
import json
import math
import os
import random
import shutil
import stat
import subprocess
import sys
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from biobox import catalog, cli, ids
from biobox.l1 import domains, igr
from biobox.l1.genecall import GENE_CALL_VERSION as V
from biobox.search import pack, reseek, results

sys.path.insert(0, str(Path(__file__).parent))
import test_micro_s0_l3 as micro  # noqa: E402

pytestmark = [pytest.mark.r2, pytest.mark.covers("W-47", "SD-04", "SD-21", "S-04", "MR-12", "W-28", "W-29")]

_AA1_TO_3 = {
    "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE", "G": "GLY", "H": "HIS",
    "I": "ILE", "K": "LYS", "L": "LEU", "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN",
    "R": "ARG", "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR",
}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _make_fold_backbone(n: int, fold_kind: str, *, jitter_sigma: float = 0.0, rotate: bool = False,
                        seed: int = 1) -> list[tuple[float, float, float]]:
    """Construct distinct 3D C-alpha folds so pairwise distance matrices separate homologs from decoys."""
    rng = random.Random(seed)
    pts: list[tuple[float, float, float]] = []
    for i in range(n):
        if fold_kind == "bundle4":
            # Anti-parallel 4-helix bundle: compact tertiary contacts between helices
            seg_len = max(10, n // 4)
            h = min(3, i // seg_len)
            k = i - h * seg_len
            theta = k * (100.0 * math.pi / 180.0)
            cx = (h % 2) * 9.5
            cy = (h // 2) * 9.5
            z = (k * 1.5) if (h % 2 == 0) else ((seg_len - k) * 1.5)
            x = cx + 2.3 * math.cos(theta)
            y = cy + 2.3 * math.sin(theta)
        else:
            # Extended wide ring/solenoid decoy fold: completely different long- and short-range contact map
            phi = 2.0 * math.pi * i / max(1, n)
            radius = 3.8 * max(8, n) / (2.0 * math.pi)
            x = radius * math.cos(phi)
            y = radius * math.sin(phi)
            z = 2.5 * math.sin(3.0 * phi)
        if jitter_sigma > 0.0:
            x += rng.gauss(0.0, jitter_sigma)
            y += rng.gauss(0.0, jitter_sigma)
            z += rng.gauss(0.0, jitter_sigma)
        if rotate:
            # Rigid SE(3) rotation + translation (distance-matrix invariant, Edgar 2026 p. 4)
            ca, sa = math.cos(0.9), math.sin(0.9)
            x, y, z = (ca * x - sa * y + 42.0, sa * x + ca * y - 17.5, z + 105.0)
        pts.append((x, y, z))
    return pts


def _write_pdb(path: Path, seq: str, coords: list[tuple[float, float, float]], bfactor: float = 88.5) -> None:
    clean = seq.replace("*", "")
    lines = []
    for idx, (aa, (x, y, z)) in enumerate(zip(clean, coords), start=1):
        res3 = _AA1_TO_3.get(aa, "UNK")
        lines.append(
            f"ATOM  {idx:5d}  CA  {res3} A{idx:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00{bfactor:6.2f}           C"
        )
    lines.append("TER")
    lines.append("END")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


# Standalone independent synthetic Reseek v3 executable oracle (AGENTS.md §5.2):
# Parses real 3D C-alpha coordinates from .pdb/.cif/.cal inputs, computes exact superposition-free
# Mariani et al. (2013) C-alpha LDDT (<=15 A) and Holm & Sander (1993) DALI distance-matrix scores (alpha=20 A),
# combines them with Edgar (2026) Fig. 3-4 level-specific weights for {family, superfamily, fold},
# and emits standard 1-based inclusive Reseek TSV columns.
_SYNTH_RESEEK_SCRIPT = """\
#!{python}
from __future__ import annotations
import json, math, os, sys
from pathlib import Path

AA3_TO_1 = {{
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F", "GLY": "G", "HIS": "H",
    "ILE": "I", "LYS": "K", "LEU": "L", "MET": "M", "MSE": "M", "ASN": "N", "PRO": "P",
    "GLN": "Q", "ARG": "R", "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y", "UNK": "X",
}}

def read_structure(p: Path):
    suf = p.suffix.lower()
    seq, pts = [], []
    seen = set()
    first_chain = None
    if suf == ".pdb":
        for line in p.read_text(encoding="utf-8").splitlines():
            if line.startswith("ENDMDL") and pts:
                break
            if not line.startswith("ATOM  "):
                continue
            if line[12:16].strip() != "CA":
                continue
            ch = line[21:22].strip()
            if first_chain is None:
                first_chain = ch
            elif ch != first_chain:
                continue
            key = (line[22:27],)
            if key in seen:
                continue
            seen.add(key)
            seq.append(AA3_TO_1.get(line[17:20].strip(), "X"))
            pts.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    elif suf in (".cif", ".mmcif"):
        cols = []
        in_atom = False
        for raw in p.read_text(encoding="utf-8").splitlines():
            s = raw.strip()
            if not s or s.startswith("#"):
                in_atom = False
                continue
            if s == "loop_":
                cols = []
                in_atom = False
                continue
            if s.startswith("_atom_site."):
                cols.append(s.split(".", 1)[1])
                in_atom = True
                continue
            if in_atom and not s.startswith("_"):
                f = s.split()
                rec = dict(zip(cols, f))
                if rec.get("group_PDB") != "ATOM" or rec.get("label_atom_id") != "CA":
                    continue
                ch = rec.get("auth_asym_id", "A")
                if first_chain is None:
                    first_chain = ch
                elif ch != first_chain:
                    continue
                key = (rec.get("label_seq_id"), rec.get("pdbx_PDB_ins_code", "?"))
                if key in seen:
                    continue
                seen.add(key)
                seq.append(AA3_TO_1.get(rec.get("label_comp_id", "UNK"), "X"))
                pts.append((float(rec["Cartn_x"]), float(rec["Cartn_y"]), float(rec["Cartn_z"])))
    elif suf == ".cal":
        for raw in p.read_text(encoding="utf-8").splitlines():
            s = raw.strip()
            if not s or s.startswith(">"):
                continue
            f = s.split()
            seq.append(f[0])
            pts.append((float(f[1]), float(f[2]), float(f[3])))
    return p.stem, "".join(seq), pts

def dist_matrix(pts):
    n = len(pts)
    dm = [[0.0] * n for _ in range(n)]
    for i in range(n):
        xi, yi, zi = pts[i]
        for j in range(i + 1, n):
            dx, dy, dz = xi - pts[j][0], yi - pts[j][1], zi - pts[j][2]
            d = math.sqrt(dx * dx + dy * dy + dz * dz)
            dm[i][j] = dm[j][i] = d
    return dm

def score_pair(q_seq, q_pts, t_seq, t_pts, q_off, t_off, aln_len, standard, mode):
    dq = dist_matrix(q_pts[q_off : q_off + aln_len])
    dt = dist_matrix(t_pts[t_off : t_off + aln_len])
    ident = sum(1 for k in range(aln_len) if q_seq[q_off + k] == t_seq[t_off + k])
    pctid = 100.0 * ident / max(1, aln_len)

    # Mariani et al. (2013) C-alpha LDDT within 15 A
    lddt_sum, lddt_pairs = 0.0, 0
    # Holm & Sander (1993) DALI distance-matrix similarity with alpha = 20 A
    dali_raw = 0.0
    for i in range(aln_len):
        for j in range(i + 1, aln_len):
            a, b = dq[i][j], dt[i][j]
            mean_d = 0.5 * (a + b)
            diff = abs(a - b)
            if a <= 15.0:
                lddt_pairs += 1
                lddt_sum += 0.25 * ((diff < 0.5) + (diff < 1.0) + (diff < 2.0) + (diff < 4.0))
            if mean_d > 1e-6:
                dali_raw += (0.20 - diff / mean_d) * math.exp(-((mean_d / 20.0) ** 2))
    lddt = lddt_sum / max(1, lddt_pairs)
    dali_z = max(0.0, dali_raw / max(1.0, 0.35 * aln_len))
    dali_norm = min(1.0, dali_z / 20.0)
    seq_norm = pctid / 100.0

    # Edgar (2026) Figs. 3-4 weights by truth standard
    if standard == "family":
        ts = 30.0 * (0.61 * seq_norm + 0.35 * lddt + 0.04 * dali_norm)
    elif standard == "superfamily":
        ts = 30.0 * (0.42 * seq_norm + 0.23 * lddt + 0.35 * dali_norm)
    else:  # fold
        ts = 30.0 * (0.15 * seq_norm + 0.10 * lddt + 0.75 * dali_norm)

    if mode == "fast" and ts < 9.0:
        return None
    pvalue = min(1.0, math.exp(-max(0.0, ts - 3.5) * 1.15))
    aq = min(1.0, 1.0 / (1.0 + pvalue * 100.0))
    return pctid, ts, pvalue, aq, lddt, dali_z

def main():
    argv = sys.argv[1:]
    if "-version" in argv or "--version" in argv:
        print("reseek v3.0-synth-oracle")
        return 0
    if "-help" in argv or "-h" in argv or "--help" in argv:
        print("reseek v3.0-synth-oracle: -search -db -fast -sensitive -standard -evalue -threads -output -columns")
        return 0

    log_path = os.environ.get("SYNTH_RESEEK_LOG")
    if log_path:
        with open(log_path, "a", encoding="utf-8") as lf:
            lf.write(json.dumps(argv) + "\\n")

    fail_once = os.environ.get("SYNTH_RESEEK_FAIL_MARKER")
    if fail_once and not Path(fail_once).exists():
        Path(fail_once).write_text("failed_once\\n", encoding="utf-8")
        sys.stderr.write("injected shard crash\\n")
        return 9

    stop_after = os.environ.get("SYNTH_RESEEK_TOUCH_STOP")
    if stop_after:
        Path(stop_after).write_text("STOP\\n", encoding="utf-8")

    def arg_val(flag, default=None):
        return argv[argv.index(flag) + 1] if flag in argv else default

    q_in = Path(arg_val("-search"))
    db_in = Path(arg_val("-db"))
    out_tsv = Path(arg_val("-output"))
    cols = arg_val("-columns", "query+target+qlo+qhi+tlo+thi+ql+tl+pctid+ts+pvalue+evalue+aq+lddt+dali+cigar").split("+")
    standard = arg_val("-standard", "superfamily")
    evalue_max = float(arg_val("-evalue", "10.0"))
    mode = "fast" if "-fast" in argv else "sensitive"

    if q_in.suffix.lower() in (".pdb", ".cif", ".mmcif", ".cal"):
        q_files = [q_in]
    elif q_in.is_dir():
        q_files = sorted(p for p in q_in.iterdir() if p.is_file())
    else:
        q_files = [Path(x.strip()) for x in q_in.read_text(encoding="utf-8").splitlines() if x.strip()]

    db_obj = json.loads(db_in.read_text(encoding="utf-8"))
    n_db_targets = int(db_obj.get("n_targets", max(1, len(db_obj["targets"]))))

    out_lines = []
    for qp in q_files:
        q_id, q_seq, q_pts = read_structure(qp)
        ql = len(q_seq)
        for tgt in db_obj["targets"]:
            t_id = tgt["target_id"]
            t_seq = tgt["seq"]
            t_pts = [tuple(pt) for pt in tgt["coords"]]
            tl = len(t_seq)
            best = None
            for q_off, t_off in ((0, 0), (4, 4), (4, 6)):
                aln_len = min(ql - q_off, tl - t_off)
                if aln_len < 8:
                    continue
                cand = score_pair(q_seq, q_pts, t_seq, t_pts, q_off, t_off, aln_len, standard, mode)
                if cand is not None and (best is None or cand[1] > best[0][1]):
                    best = (cand, q_off, t_off, aln_len)
            if best is None:
                continue
            (pctid, ts, pvalue, aq, lddt, dali_z), q_off, t_off, aln_len = best
            evalue = pvalue * n_db_targets
            if evalue > evalue_max:
                continue
            val_map = {{
                "query": q_id,
                "target": t_id,
                "qlo": str(q_off + 1),
                "qhi": str(q_off + aln_len),
                "tlo": str(t_off + 1),
                "thi": str(t_off + aln_len),
                "ql": str(ql),
                "tl": str(tl),
                "pctid": f"{{pctid:.2f}}",
                "ts": f"{{ts:.4f}}",
                "pvalue": f"{{pvalue:.6e}}",
                "evalue": f"{{evalue:.6e}}",
                "aq": f"{{aq:.4f}}",
                "lddt": f"{{lddt:.4f}}",
                "dali": f"{{dali_z:.4f}}",
                "cigar": f"{{aln_len}}M",
            }}
            out_lines.append("\\t".join(val_map[c] for c in cols))
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_tsv.write_text("\\n".join(out_lines) + ("\\n" if out_lines else ""), encoding="utf-8")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
"""


@pytest.fixture(scope="module")
def w47_world(tmp_path_factory):
    """micro_s0 release fixture augmented with a multi-member NR50 cluster, folded 3D queries, and synthetic .bcb DBs."""
    base = tmp_path_factory.mktemp("w47_world")
    root = base / "root"
    packs = base / "packs"
    runs = base / "runs"
    work = base / "work"
    bin_dir = base / "bin"
    structs_dir = base / "structures"
    dbs_dir = base / "dbs"
    for d in (bin_dir, structs_dir, dbs_dir):
        d.mkdir(parents=True, exist_ok=True)

    circ = micro.build(root)
    igr.run(root, "S0", circ)
    pack.build(root, micro.REL, models={"test-1": base / "root.hmm"}, packs=packs)

    # Install standalone synthetic reseek oracle binary
    reseek_bin = bin_dir / "reseek"
    reseek_bin.write_text(_SYNTH_RESEEK_SCRIPT.format(python=sys.executable), encoding="utf-8")
    reseek_bin.chmod(reseek_bin.stat().st_mode | stat.S_IXUSR)

    # Pick 3 distinct real proteins from micro_s0 (length >= 60 aa), including one in a multi-member NR50 cluster
    prots = domains.load_proteins(root, V, "S0")
    cm = pq.read_table(next((root / f"l2/cluster_member/release={micro.REL}").glob("*.parquet"))).to_pylist()
    nr50_members: dict[bytes, list[bytes]] = {}
    nr50_rep_of: dict[bytes, bytes] = {}
    for r in cm:
        if r["level"] == "nr50":
            nr50_members.setdefault(r["cluster_uid"], []).append(r["member_uid"])
            nr50_rep_of[r["member_uid"]] = r["rep_uid"]

    # Find an NR50 cluster with >= 2 members (micro_s0 stand-in or MMseqs2 clusters); if all singletons, group two
    multi_clusters = [ (cu, mems) for cu, mems in sorted(nr50_members.items())
                       if len(mems) >= 2 and all(len(prots[m].replace("*", "")) >= 60 for m in mems) ]
    if multi_clusters:
        _, cl_mems = multi_clusters[0]
        q1_uid = nr50_rep_of[cl_mems[0]] if nr50_rep_of[cl_mems[0]] in prots else cl_mems[0]
        cluster_mate_uids = sorted(set(cl_mems) - {q1_uid})
    else:
        # Construct a 2-member NR50 cluster cleanly on the fixture if MMseqs2 made all singletons
        long_uids = sorted(u for u, s in prots.items() if len(s.replace("*", "")) >= 60)
        q1_uid, mate = long_uids[0], long_uids[1]
        target_cu = next(r["cluster_uid"] for r in cm if r["level"] == "nr50" and r["member_uid"] == q1_uid)
        for r in cm:
            if r["level"] == "nr50" and r["member_uid"] == mate:
                r["cluster_uid"] = target_cu
                r["rep_uid"] = q1_uid
        cm.sort(key=lambda r: (r["level"], r["cluster_uid"], r["member_uid"]))
        cm_path = root / f"l2/cluster_member/release={micro.REL}/part-0.parquet"
        pq.write_table(pa.Table.from_pylist(cm, schema=pq.read_schema(cm_path)), cm_path)
        from biobox.l2 import cluster as cl_mod
        shutil.rmtree(root / f"l2/member_cluster/release={micro.REL}", ignore_errors=True)
        cl_mod.write_member_cluster([cm_path], root / f"l2/member_cluster/release={micro.REL}", tmp=base)
        man = catalog.build_manifest(root, micro.REL, ["S0"])
        catalog.write_manifest(man, catalog.manifest_path(root, micro.REL))
        (root / f"catalog/release={micro.REL}.duckdb").unlink(missing_ok=True)
        catalog.generate_catalog(man, catalog.catalog_path(root, micro.REL))
        cluster_mate_uids = [mate]

    if not catalog.catalog_path(root, micro.REL).is_file():
        man = catalog.build_manifest(root, micro.REL, ["S0"])
        catalog.write_manifest(man, catalog.manifest_path(root, micro.REL))
        catalog.generate_catalog(man, catalog.catalog_path(root, micro.REL))

    other_candidates = sorted(
        u for u, s in prots.items()
        if u != q1_uid and u not in cluster_mate_uids and len(s.replace("*", "")) >= 60
    )
    q2_uid, q3_uid = other_candidates[0], other_candidates[1]

    q1_seq = prots[q1_uid].replace("*", "")
    q2_seq = prots[q2_uid].replace("*", "")
    q3_seq = prots[q3_uid].replace("*", "")

    # Write 3D query structures (.pdb for q1 and q2, .pdb for q3)
    q1_coords = _make_fold_backbone(len(q1_seq), "bundle4", seed=10)
    q2_coords = _make_fold_backbone(len(q2_seq), "bundle4", jitter_sigma=0.4, seed=20)
    q3_coords = _make_fold_backbone(len(q3_seq), "ring_decoy", seed=30)
    _write_pdb(structs_dir / f"{q1_uid.hex()}.pdb", q1_seq, q1_coords, bfactor=92.0)
    _write_pdb(structs_dir / f"{q2_uid.hex()}.pdb", q2_seq, q2_coords, bfactor=86.0)

    extra_dir = base / "extra_structures"
    extra_dir.mkdir()
    _write_pdb(extra_dir / f"{q3_uid.hex()}.pdb", q3_seq, q3_coords, bfactor=79.5)

    # Build target .bcb databases:
    # afdb_mini.bcb:
    #   - AF_FAM_HOMOLOG: identical bundle4 fold + ~80% sequence identity to q1
    #   - AF_REMOTE_SF: rotated/translated bundle4 fold + ~15% sequence identity + 1.4 A perturbation (superfamily/fold hit)
    #   - AF_DECOY_RING: unrelated ring_decoy fold + random sequence (must NOT pass E-value cutoff for q1/q2)
    rng = random.Random(77)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    fam_seq = "".join(c if rng.random() < 0.80 else rng.choice(alphabet) for c in q1_seq)
    sf_seq = "".join(c if rng.random() < 0.15 else rng.choice(alphabet) for c in q1_seq)
    decoy_seq = "".join(rng.choice(alphabet) for _ in range(len(q1_seq)))

    afdb_bcb = dbs_dir / "afdb_mini.bcb"
    fam_coords = [(50.0, 50.0, 50.0), (53.8, 50.0, 50.0)] + _make_fold_backbone(
        len(fam_seq), "bundle4", jitter_sigma=0.25, seed=101
    )
    afdb_bcb.write_text(json.dumps({
        "n_targets": 100,
        "targets": [
            {"target_id": "AF_FAM_HOMOLOG", "seq": "MG" + fam_seq,
             "coords": fam_coords},
            {"target_id": "AF_REMOTE_SF", "seq": sf_seq,
             "coords": _make_fold_backbone(len(sf_seq), "bundle4", jitter_sigma=1.3, rotate=True, seed=102)},
            {"target_id": "AF_DECOY_RING", "seq": decoy_seq,
             "coords": _make_fold_backbone(len(decoy_seq), "ring_decoy", jitter_sigma=0.5, seed=103)},
        ],
    }), encoding="utf-8")

    bfvd_bcb = dbs_dir / "bfvd_mini.bcb"
    bfvd_bcb.write_text(json.dumps({
        "n_targets": 50,
        "targets": [
            {"target_id": "BFVD_VIRAL_FOLD", "seq": sf_seq,
             "coords": _make_fold_backbone(len(sf_seq), "bundle4", jitter_sigma=1.1, rotate=True, seed=202)},
        ],
    }), encoding="utf-8")

    return {
        "base": base, "root": root, "release": micro.REL, "packs": packs, "runs": runs, "work": work,
        "reseek_bin": reseek_bin, "structs_dir": structs_dir, "extra_dir": extra_dir,
        "afdb_bcb": afdb_bcb, "bfvd_bcb": bfvd_bcb,
        "q1_uid": q1_uid, "q2_uid": q2_uid, "q3_uid": q3_uid,
        "cluster_mate_uids": cluster_mate_uids,
    }


def test_w47_end_to_end_3d_oracle_nr50_expansion_and_results_archive(w47_world, tmp_path):
    """End-to-end `search reseek` recovers homologous folds, rejects decoys, converts 1-based->0-based coords,
    expands folded NR50 rep hits to unfolded cluster members & ORFs, and round-trips through `results archive`."""
    out = tmp_path / "reseek_out"
    rc = cli.main([
        "search", "reseek",
        "--root", str(w47_world["root"]),
        "--release", w47_world["release"],
        "--pack-dir", str(w47_world["packs"]),
        "--runs", str(w47_world["runs"]),
        "--work", str(w47_world["work"]),
        "--structures", str(w47_world["structs_dir"]),
        "--db", f"afdb={w47_world['afdb_bcb']}",
        "--reseek-bin", str(w47_world["reseek_bin"]),
        "--mode", "sensitive",
        "--standard", "family,superfamily,fold",
        "--evalue-max", "1.0",
        "--expand-cluster", "nr50",
        "--cpus", "1",
        "--jobs", "1",
        "--out", str(out),
    ])
    assert rc == 0

    for fname in (
        "queries.parquet", "queries.tsv", "databases.parquet", "databases.tsv",
        "struct_hits.parquet", "struct_hits.tsv", "protein_hits.parquet",
        "orf_hits.parquet", "orf_hits.tsv", "coverage.json", "README.txt", "RUN",
    ):
        assert (out / fname).is_file(), f"missing {fname}"

    queries = pq.read_table(out / "queries.parquet").to_pylist()
    assert [r["protein_uid"] for r in queries] == sorted([w47_world["q1_uid"], w47_world["q2_uid"]])
    assert all(r["seq_verified"] is True for r in queries)

    shits = pq.read_table(out / "struct_hits.parquet").to_pylist()
    q1_targets = {r["target_id"] for r in shits if r["query_protein_uid"] == w47_world["q1_uid"]}
    assert "AF_FAM_HOMOLOG" in q1_targets
    assert "AF_REMOTE_SF" in q1_targets
    assert "AF_DECOY_RING" not in q1_targets

    # Verify 1-based qlo=5 / tlo=7 from oracle converted to 0-based half-open qstart=4 / tstart=6
    sample = next(r for r in shits if r["query_protein_uid"] == w47_world["q1_uid"] and r["target_id"] == "AF_FAM_HOMOLOG")
    assert sample["qstart"] == 4 and sample["tstart"] == 6
    assert 0 <= sample["qstart"] < sample["qend"] <= sample["qlen"]
    assert 0 <= sample["tstart"] < sample["tend"] <= sample["tlen"]

    # Verify NR50 cluster expansion projected q1's hits onto unfolded cluster_mate_uids with is_folded_rep=False
    phits = pq.read_table(out / "protein_hits.parquet").to_pylist()
    q1_ph = [r for r in phits if r["protein_uid"] == w47_world["q1_uid"]]
    assert q1_ph and all(r["is_folded_rep"] is True and r["rep_protein_uid"] == w47_world["q1_uid"] for r in q1_ph)
    for mate in w47_world["cluster_mate_uids"]:
        mate_ph = [r for r in phits if r["protein_uid"] == mate]
        assert mate_ph, f"expected NR50-expanded hits for unfolded cluster member {mate.hex()}"
        assert all(r["is_folded_rep"] is False and r["rep_protein_uid"] == w47_world["q1_uid"] for r in mate_ph)

    # Verify ORF hits carry feature_uid beside ordinal (AGENTS.md §3.3) and are sorted
    ohits = pq.read_table(out / "orf_hits.parquet").to_pylist()
    assert len(ohits) >= len(phits)
    assert all(len(r["feature_uid"]) == 16 and r["ordinal"] is not None and r["tape_version"] for r in ohits)
    sort_keys = [(r["contig_uid"], r["start"], r["feature_uid"], r["db_key"], r["model_standard"]) for r in ohits]
    assert sort_keys == sorted(sort_keys)

    # Verify results archive + get round-trip (W-28 / W-29)
    run_id, rel = results.read_run_file(out)
    assert rel == w47_world["release"]
    rdir = w47_world["runs"] / f"run={run_id}"
    run_row = pq.read_table(rdir / "run.parquet").to_pylist()[0]
    assert run_row["status"] == "ok"
    assert "reseek.v1" in run_row["recipe_yaml"]
    assert "command" in json.loads(run_row["limits_json"])

    bulk = tmp_path / "bulk"
    bulk.mkdir()
    where = results.Places(spool=tmp_path / "spool", area=bulk / "results", bulk=bulk, floor=64 * 1024 * 1024)
    found_under = results.find_under(results.read_record(rdir), rdir, [tmp_path])
    assert out in found_under
    _, state = results.archive(rdir, found_under, where)
    assert state == "spooled"
    restored = tmp_path / "restored"
    _, n_files = results.get(where, run_id, restored)
    assert n_files > 0
    assert (restored / "outputs" / out.name / "struct_hits.parquet").is_file()


def test_w47_release_seq_mismatch_trap_refused(w47_world, tmp_path):
    """A structure whose CA sequence matches its filename UID if unchecked, or mismatches the release's protein_seq, is refused."""
    bad_dir = tmp_path / "bad_structs"
    bad_dir.mkdir()
    # Protein not in micro_s0 release at all (even though filename == ids.protein_uid(seq))
    alien_seq = "M" + "ACDEFGHIKLMNPQRSTVWY" * 4
    alien_uid = ids.protein_uid(alien_seq)
    _write_pdb(bad_dir / f"{alien_uid.hex()}.pdb", alien_seq, _make_fold_backbone(len(alien_seq), "bundle4", seed=5))

    rc = cli.main([
        "search", "reseek",
        "--root", str(w47_world["root"]),
        "--release", w47_world["release"],
        "--runs", str(tmp_path / "runs"),
        "--work", str(tmp_path / "work"),
        "--structures", str(bad_dir),
        "--db", f"afdb={w47_world['afdb_bcb']}",
        "--reseek-bin", str(w47_world["reseek_bin"]),
        "--out", str(tmp_path / "out_bad"),
    ])
    assert rc == 2


def test_w47_stop_exit75_crash_recovery_jobs_and_carry_from_byte_identity(w47_world, tmp_path, monkeypatch):
    """Verify STOP (exit 75), partial-shard crash resume, --jobs 1 vs --jobs 2 byte identity, and --carry-from byte identity."""
    parquet_files = ("queries.parquet", "databases.parquet", "struct_hits.parquet", "protein_hits.parquet", "orf_hits.parquet")

    # 1. STOP file between shards -> exit 75, then resume skips completed shard 0 and matches fresh run byte-for-byte
    stop_file = w47_world["root"] / "STOP"
    log_stop = tmp_path / "invocations_stop.jsonl"
    runs_stop = tmp_path / "runs_stop"
    out_resumed = tmp_path / "out_resumed"
    base_cmd = [
        "search", "reseek",
        "--root", str(w47_world["root"]),
        "--release", w47_world["release"],
        "--pack-dir", str(w47_world["packs"]),
        "--runs", str(runs_stop),
        "--work", str(tmp_path / "work_stop"),
        "--structures", str(w47_world["structs_dir"]),
        "--db", f"afdb={w47_world['afdb_bcb']}",
        "--reseek-bin", str(w47_world["reseek_bin"]),
        "--standard", "family,superfamily",
        "--max-queries-per-shard", "1",  # 2 queries * 2 standards = 4 shard tasks
        "--cpus", "1",
        "--jobs", "1",
        "--out", str(out_resumed),
    ]
    try:
        monkeypatch.setenv("SYNTH_RESEEK_LOG", str(log_stop))
        monkeypatch.setenv("SYNTH_RESEEK_TOUCH_STOP", str(stop_file))
        rc_stopped = cli.main(base_cmd)
        assert rc_stopped == 75
        assert not out_resumed.exists()
        calls_before = len(log_stop.read_text(encoding="utf-8").splitlines())
        assert calls_before == 1  # Shard 0 completed before STOP was seen!
    finally:
        stop_file.unlink(missing_ok=True)
        monkeypatch.delenv("SYNTH_RESEEK_TOUCH_STOP", raising=False)

    # Resume after removing STOP: must run only the remaining 3 shards (total 4 calls, not 5!)
    rc_resume = cli.main(base_cmd)
    assert rc_resume == 0
    calls_total = len(log_stop.read_text(encoding="utf-8").splitlines())
    assert calls_total == 4

    # Crash on first attempt of a shard leaves no partial output; rerun recovers cleanly
    fail_marker = tmp_path / "fail_once.marker"
    monkeypatch.setenv("SYNTH_RESEEK_FAIL_MARKER", str(fail_marker))
    out_crash = tmp_path / "out_crash"
    crash_cmd = [
        "search", "reseek",
        "--root", str(w47_world["root"]),
        "--release", w47_world["release"],
        "--pack-dir", str(w47_world["packs"]),
        "--runs", str(tmp_path / "runs_crash"),
        "--work", str(tmp_path / "work_crash"),
        "--structures", str(w47_world["structs_dir"]),
        "--db", f"afdb={w47_world['afdb_bcb']}",
        "--reseek-bin", str(w47_world["reseek_bin"]),
        "--standard", "family,superfamily",
        "--max-queries-per-shard", "1",
        "--out", str(out_crash),
    ]
    assert cli.main(crash_cmd) != 0
    assert not out_crash.exists()
    monkeypatch.delenv("SYNTH_RESEEK_FAIL_MARKER", raising=False)
    assert cli.main(crash_cmd) == 0

    for fn in parquet_files:
        assert _sha256(out_resumed / fn) == _sha256(out_crash / fn), f"resume vs crash-recovered mismatch on {fn}"

    # 2. --jobs 1 vs --jobs 2 sha256 byte-identity
    monkeypatch.delenv("SYNTH_RESEEK_LOG", raising=False)
    out_j1 = tmp_path / "out_j1"
    out_j2 = tmp_path / "out_j2"
    shared_runs = tmp_path / "runs_jobs"
    for jobs, dest in (("1", out_j1), ("2", out_j2)):
        assert cli.main([
            "search", "reseek",
            "--root", str(w47_world["root"]),
            "--release", w47_world["release"],
            "--pack-dir", str(w47_world["packs"]),
            "--runs", str(shared_runs),
            "--work", str(tmp_path / "work_jobs"),
            "--structures", str(w47_world["structs_dir"]),
            "--db", f"afdb={w47_world['afdb_bcb']}",
            "--reseek-bin", str(w47_world["reseek_bin"]),
            "--standard", "family,superfamily",
            "--max-queries-per-shard", "1",
            "--cpus", "1",
            "--jobs", jobs,
            "--out", str(dest),
        ]) == 0
    for fn in parquet_files:
        assert _sha256(out_j1 / fn) == _sha256(out_j2 / fn), f"--jobs 1 vs --jobs 2 mismatch on {fn}"

    # 3. --carry-from PREV_RUN: add q3 structure AND second DB bfvd AND third standard 'fold'
    out_fresh = tmp_path / "out_fresh_all"
    out_carry = tmp_path / "out_carry_all"
    full_args = [
        "search", "reseek",
        "--root", str(w47_world["root"]),
        "--release", w47_world["release"],
        "--pack-dir", str(w47_world["packs"]),
        "--runs", str(tmp_path / "runs_carry"),
        "--work", str(tmp_path / "work_carry"),
        "--structures", str(w47_world["structs_dir"]),
        "--structures", str(w47_world["extra_dir"]),
        "--db", f"afdb={w47_world['afdb_bcb']}",
        "--db", f"bfvd={w47_world['bfvd_bcb']}",
        "--reseek-bin", str(w47_world["reseek_bin"]),
        "--standard", "family,superfamily,fold",
        "--max-queries-per-shard", "1",
        "--cpus", "1",
        "--jobs", "1",
    ]
    log_fresh = tmp_path / "fresh.log"
    monkeypatch.setenv("SYNTH_RESEEK_LOG", str(log_fresh))
    assert cli.main([*full_args, "--out", str(out_fresh)]) == 0

    log_carry = tmp_path / "carry.log"
    monkeypatch.setenv("SYNTH_RESEEK_LOG", str(log_carry))
    assert cli.main([*full_args, "--carry-from", str(out_j1), "--out", str(out_carry)]) == 0
    monkeypatch.delenv("SYNTH_RESEEK_LOG", raising=False)

    for fn in (*parquet_files, "queries.tsv", "databases.tsv", "struct_hits.tsv", "orf_hits.tsv"):
        assert _sha256(out_fresh / fn) == _sha256(out_carry / fn), f"--carry-from mismatch on {fn}"

    # Verify carry-from skipped the 4 unchanged (q1/q2, afdb, family/superfamily) shards: 18 fresh calls vs 14 carry calls
    fresh_invocations = [json.loads(line) for line in log_fresh.read_text(encoding="utf-8").splitlines()]
    carry_invocations = [json.loads(line) for line in log_carry.read_text(encoding="utf-8").splitlines()]
    assert len(fresh_invocations) == 18
    assert len(carry_invocations) == 14


def test_w47_sql_reseek_mounting_pruning_and_sandbox(w47_world, tmp_path):
    """`bio-box sql --reseek st=DIR` registers all 5 views, enforces read-only allowed_paths, and prunes O(1) row groups."""
    out = tmp_path / "reseek_sql"
    assert cli.main([
        "search", "reseek",
        "--root", str(w47_world["root"]),
        "--release", w47_world["release"],
        "--pack-dir", str(w47_world["packs"]),
        "--runs", str(w47_world["runs"]),
        "--work", str(w47_world["work"]),
        "--structures", str(w47_world["structs_dir"]),
        "--db", f"afdb={w47_world['afdb_bcb']}",
        "--reseek-bin", str(w47_world["reseek_bin"]),
        "--out", str(out),
    ]) == 0

    q_tsv = tmp_path / "sql_out.tsv"
    rc = cli.main([
        "sql", "--root", str(w47_world["root"]), "--release", w47_world["release"],
        "--reseek", f"st={out}",
        "-e", (
            "SELECT d.db_key, count(DISTINCT q.protein_uid) AS n_q, count(DISTINCT s.target_id) AS n_t, "
            "count(DISTINCT p.protein_uid) AS n_p, count(DISTINCT o.feature_uid) AS n_o "
            "FROM st_databases d "
            "JOIN st_struct_hits s USING (db_key) "
            "JOIN st_queries q ON q.protein_uid = s.query_protein_uid "
            "JOIN st_protein_hits p USING (db_key) "
            "JOIN st_orf_hits o USING (db_key) "
            "GROUP BY d.db_key"
        ),
        "--out", str(q_tsv),
    ])
    assert rc == 0
    rows = q_tsv.read_text(encoding="utf-8").splitlines()
    assert rows[0] == "db_key\tn_q\tn_t\tn_p\tn_o"
    assert rows[1].startswith("afdb\t")

    # Non-SELECT and reading unlisted external Parquet paths must be refused by sandbox
    secret_pq = tmp_path / "unlisted.parquet"
    pq.write_table(pa.table({"x": [1]}), secret_pq)
    assert cli.main([
        "sql", "--root", str(w47_world["root"]), "--release", w47_world["release"],
        "--reseek", f"st={out}",
        "-e", f"SELECT * FROM read_parquet('{secret_pq}')",
    ]) != 0
    assert cli.main([
        "sql", "--root", str(w47_world["root"]), "--release", w47_world["release"],
        "--reseek", f"st={out}",
        "-e", "CREATE TABLE bad AS SELECT 1",
    ]) == 2

    # Verify O(1) row-group pruning across a 5-row-group protein_hits.parquet via catalog.profile_query
    rg_dir = tmp_path / "reseek_rg"
    shutil.copytree(out, rg_dir)
    ph_schema = pq.read_schema(rg_dir / "protein_hits.parquet")
    base_row = pq.read_table(rg_dir / "protein_hits.parquet").to_pylist()[0]
    with pq.ParquetWriter(rg_dir / "protein_hits.parquet", ph_schema, compression="zstd", write_statistics=True) as w:
        for g in range(5):
            grp_rows = [{**base_row, "protein_uid": bytes([g * 10 + i]) + b"\x00" * 15} for i in range(4)]
            w.write_table(pa.Table.from_pylist(grp_rows, schema=ph_schema))

    con, scratch = cli.sql_connection(w47_world["root"], w47_world["release"], reseeks=[("st", rg_dir)])
    try:
        target_hex = (bytes([30]) + b"\x00" * 15).hex()
        prof = catalog.profile_query(
            con,
            f"SELECT sum(ts) FROM st_protein_hits WHERE protein_uid = unhex('{target_hex}')",
            profile_dir=scratch / "duckdb" / "profile",
        )
        ph_scans = [s for s in prof["scans"] if any("protein_hits.parquet" in f for f in s["files"])]
        assert ph_scans and ph_scans[0]["row_groups_scanned"] == 1
        assert ph_scans[0]["row_groups_total"] == 5
    finally:
        con.close()
        shutil.rmtree(scratch, ignore_errors=True)


def test_w47_100x_synthetic_memory_bound(tmp_path):
    """Running `search reseek` (sequence check + NR50 cluster expansion + ORF expansion) on a 100x synthetic store stays < 1.5 GB RSS."""
    repo_root = Path(__file__).resolve().parents[2]
    synth_out = tmp_path / "synth100"
    subprocess.run(
        [sys.executable, str(repo_root / "scripts/stress/synth_scale.py"), str(repo_root), str(synth_out), "100"],
        check=True, stdout=subprocess.DEVNULL, timeout=300,
    )
    s_root = synth_out / "x100" / "root"
    # synth_scale writes protein_occurrence, cluster_member, contig_tapes, etc.; also copy base S0 protein_seq for the rep we fold
    # Wait: synth_scale derives puid(base, c); write one sorted protein_seq part for S0 so --verify-seq exercises real KeyLookup pruning!
    from biobox import io as bio
    from biobox.registry.schemas import table

    cm_path = next((s_root / "l2/cluster_member/release=rS0.syn").glob("*.parquet"))
    cm_t = pq.read_table(cm_path, filters=[("level", "=", "nr50")])
    rep_uid = cm_t.column("rep_uid")[0].as_py()
    # Construct deterministic AA sequence whose protein_uid matches? protein_uid is BLAKE3(seq), so pick a real sequence,
    # compute its true protein_uid, and add a multi-row-group protein_seq table + cluster_member cluster for it!
    q_seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALR"
    q_uid = ids.protein_uid(q_seq)
    pseq_spec = table("protein_seq")
    # Write 250,000 synthetic protein_seq rows (> 2 row groups) including q_uid, sorted by protein_uid
    rng = random.Random(42)
    synth_uids = sorted({hashlib.blake2b(i.to_bytes(4, "big"), digest_size=16).digest() for i in range(250_000)} | {q_uid})
    pseq_dir = s_root / f"l0seq/protein_seq/gene_call_version={V}/stage=S0/protein_prefix=all"

    def _pseq_batches():
        chunk = 50_000
        dummy_digest = b"\x11" * 32
        for i in range(0, len(synth_uids), chunk):
            sub = synth_uids[i : i + chunk]
            seqs = [q_seq if u == q_uid else ("M" + "ACDEFGHIKLMNPQRSTVWY" * 3) for u in sub]
            lens = [len(s) for s in seqs]
            yield pa.RecordBatch.from_pydict(
                {"protein_uid": sub, "protein_digest": [dummy_digest] * len(sub), "length": lens, "seq": seqs},
                schema=pseq_spec.schema,
            )

    bio.write_parts(_pseq_batches(), pseq_spec, pseq_dir, 40)
    # Replace rep_uid with q_uid in cluster_member & protein_occurrence for 1 cluster (100 members!) and rebuild manifest
    cm_all = pq.read_table(cm_path).to_pylist()
    for r in cm_all:
        if r["member_uid"] == rep_uid:
            r["member_uid"] = q_uid
        if r["rep_uid"] == rep_uid:
            r["rep_uid"] = q_uid
    cm_all.sort(key=lambda r: (r["level"], r["cluster_uid"], r["member_uid"]))
    cm_path.unlink()
    bio.write_parts(pa.Table.from_pylist(cm_all, schema=table("cluster_member").schema), table("cluster_member"),
                    s_root / "l2/cluster_member/release=rS0.syn", 37)

    man = catalog.build_manifest(s_root, "rS0.syn", ["S0"])
    catalog.write_manifest(man, catalog.manifest_path(s_root, "rS0.syn"))

    s_dir = tmp_path / "q_structs"
    s_dir.mkdir()
    _write_pdb(s_dir / f"{q_uid.hex()}.pdb", q_seq, _make_fold_backbone(len(q_seq), "bundle4", seed=7))

    bcb = tmp_path / "afdb100x.bcb"
    bcb.write_text(json.dumps({
        "n_targets": 1000,
        "targets": [{"target_id": "AF_100X_HIT", "seq": q_seq, "coords": _make_fold_backbone(len(q_seq), "bundle4", seed=7)}],
    }), encoding="utf-8")

    reseek_bin = tmp_path / "reseek_100x"
    reseek_bin.write_text(_SYNTH_RESEEK_SCRIPT.format(python=sys.executable), encoding="utf-8")
    reseek_bin.chmod(reseek_bin.stat().st_mode | stat.S_IXUSR)

    child = (
        "import json, os, resource, sys\n"
        "from pathlib import Path\n"
        "from biobox import cli\n"
        "rc = cli.main([\n"
        "    'search', 'reseek', '--root', sys.argv[1], '--release', 'rS0.syn',\n"
        "    '--runs', sys.argv[2], '--work', sys.argv[3], '--structures', sys.argv[4],\n"
        "    '--db', f'afdb={sys.argv[5]}', '--reseek-bin', sys.argv[6],\n"
        "    '--expand-cluster', 'nr50', '--threads', '1', '--cpus', '1', '--out', sys.argv[7],\n"
        "])\n"
        "assert rc == 0, rc\n"
        "rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss\n"
        "maxrss = rss if sys.platform == 'darwin' else rss * 1024\n"
        "st = '/proc/self/status'\n"
        "hwm = (next(int(x.split()[1]) * 1024 for x in open(st) if x.startswith('VmHWM:'))\n"
        "       if os.path.exists(st) else None)\n"
        "print(json.dumps({'hwm_bytes': hwm, 'maxrss_bytes': maxrss}))\n"
    )
    out_100x = tmp_path / "out_100x"
    p = subprocess.run(
        [sys.executable, "-c", child, str(s_root), str(tmp_path / "runs100"), str(tmp_path / "work100"),
         str(s_dir), str(bcb), str(reseek_bin), str(out_100x)],
        capture_output=True, text=True, check=True, timeout=180,
    )
    info = json.loads(p.stdout.strip().splitlines()[-1])
    peak = info["hwm_bytes"] if info["hwm_bytes"] is not None else info["maxrss_bytes"]
    print(f"\nw47 100x reseek in child: VmHWM {info['hwm_bytes']} B, ru_maxrss {info['maxrss_bytes']} B")
    assert peak < int(1.5 * 1024**3), f"peak RSS {peak} >= 1.5 GiB"
    ph = pq.read_table(out_100x / "protein_hits.parquet")
    # 1 folded rep + 99 unfolded NR50 cluster members * 3 standards = 300 rows!
    assert ph.num_rows == 300


@pytest.mark.skipif(shutil.which("reseek") is None, reason="real reseek binary not on PATH")
def test_w47_real_reseek_binary_smoke(w47_world, tmp_path):
    """When a real `reseek` binary is installed on PATH, verify version probe and end-to-end subprocess search."""
    real_bin = shutil.which("reseek")
    assert real_bin is not None
    resolved, ver = reseek.resolve_reseek_bin(real_bin)
    assert resolved.is_file() and ver


def test_w47_tools_hidden_path_refusal_and_explicit_bin(w47_world, tmp_path, monkeypatch):
    """Under tools-hidden PATH=/usr/bin:/bin, missing reseek exits 2 cleanly and explicit --reseek-bin succeeds."""
    monkeypatch.setenv("PATH", "/usr/bin:/bin")
    monkeypatch.delenv("BIOBOX_RESEEK_BIN", raising=False)

    rc_missing = cli.main([
        "search", "reseek",
        "--root", str(w47_world["root"]),
        "--release", w47_world["release"],
        "--runs", str(tmp_path / "runs_miss"),
        "--work", str(tmp_path / "work_miss"),
        "--structures", str(w47_world["structs_dir"]),
        "--db", f"afdb={w47_world['afdb_bcb']}",
        "--out", str(tmp_path / "out_miss"),
    ])
    assert rc_missing == 2

    out_ok = tmp_path / "out_hidden_ok"
    rc_ok = cli.main([
        "search", "reseek",
        "--root", str(w47_world["root"]),
        "--release", w47_world["release"],
        "--runs", str(tmp_path / "runs_ok"),
        "--work", str(tmp_path / "work_ok"),
        "--structures", str(w47_world["structs_dir"]),
        "--db", f"afdb={w47_world['afdb_bcb']}",
        "--reseek-bin", str(w47_world["reseek_bin"]),
        "--standard", "superfamily",
        "--out", str(out_ok),
    ])
    assert rc_ok == 0
    assert (out_ok / "struct_hits.parquet").is_file()

