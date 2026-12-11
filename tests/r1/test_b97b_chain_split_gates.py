"""Ring R1: card B-97b (DEC-116, DEC-119 (5)): the split's anchor from two releases, the `r26.12.2` chain's split
train and its `nr50_peak` and `disk` gates, the split call's CPU estimate, and `train_plan.py`'s reuse forecast.

Without MMseqs2 (GitHub Actions has none): the chain runs as card A-44's tests run it (`DRY_RUN=1` on their fixture
state directory, `test_a44_oci_pipeline_scripts.State`, unchanged), with the tree's `cluster.py` and `catalog.py` and
`r26.12.1`'s NR50 step-0 cut record added where a test needs them; the cut record is made from hand-written `.index`
files as card B-97's tests make it.

- The anchor: the larger per-residue rate of `r26.11.2` (`39.57 GB / 4,633,835,937`, `8.539 B`) and `r26.12.1`
  (`212.5 GB / 31,809,611,959`, `6.68 B`), both *derived* from measured records; the ladder is B-97's.
- The chain passes `NR50_PREFILTER_SPLIT=1` to the train.
- `nr50_peak`, the split on: `U x (0.37 + 0.63 / N)`, `N` the build's own ladder (`cluster.prefilter_split`, read from
  the tree) at the release's projected step-0 target residues (`r26.12.1`'s cut record x the total-Gbp ratio); fails
  when the ladder refuses; both anchors' figures and `N` in `GATES.json`. The oracle is a loop written here from the
  notes' numbers.
- `disk`: with `RETIRE_PREV=1`, the bytes `release retire` frees (`r26.12.1`'s `RETIRED_TABLES` files) are credited.
- `train_plan.py --nr50-prefilter-split` passes the option to the forecast's cut.
"""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from biobox import profile
from biobox.l2 import cluster

pytestmark = pytest.mark.covers("B-97b", "DEC-116", "DEC-119")  # ring R1 (by directory)

REPO = Path(__file__).resolve().parents[2]
POD_DIR = REPO / "scripts" / "stress" / "build_stage_pod"
STEP0 = "cluster.nr50.11.prefilter"

# The notes' numbers, written here again (planning/measurements/2026-12-11_b97_prefilter_split.md, card B-97b):
R2611_PEAK, R2611_RES = 39.57e9, 4_633_835_937  # r26.11.2's step 0: peak RSS (measured), its target residues (measured)
R26121_PEAK, R26121_RES = 212.5e9, 31_809_611_959  # r26.12.1's step 0 (measured, OCI, 2026-12-10)
Q, LIMIT = 0.37, 380e9  # B-92 §2.3 (derived); B-97's limit (estimate)
TOTAL_RATIO = (438.238 + 683.038) / 438.238  # card A-44's fixture: r26.12.1 total and r26.12.2 new Gbp


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


A44 = _load("a44_for_b97b", Path(__file__).with_name("test_a44_oci_pipeline_scripts.py"))
B97 = _load("b97_for_b97b", Path(__file__).with_name("test_b97_prefilter_split_plan.py"))


def oracle_n(residues: float, bpr: float = R2611_PEAK / R2611_RES) -> int | None:
    """N by brute force from the notes' numbers; None when no N up to 8 keeps the peak within 380 GB."""
    for n in (2, 4, 8):
        if bpr * residues * (Q + (1 - Q) / n) <= LIMIT:
            return n
    return None


# --- 1. the anchor ---------------------------------------------------------------------------------------------------


def test_b97b_the_anchor_is_the_larger_rate_of_the_two_releases():
    a, b = cluster.PREFILTER_SPLIT_BYTES_PER_RESIDUE_R26112, cluster.PREFILTER_SPLIT_BYTES_PER_RESIDUE_R26121
    assert a == pytest.approx(R2611_PEAK / R2611_RES) and round(a, 3) == 8.539
    assert b == pytest.approx(R26121_PEAK / R26121_RES) and round(b, 2) == 6.68
    assert cluster.PREFILTER_SPLIT_BYTES_PER_RESIDUE == max(a, b) == a  # the rule: the larger, today r26.11.2's
    top = LIMIT / (a * (Q + (1 - Q) / 8))  # B-97's ladder, unchanged: refused above 99.16 G target residues
    assert round(top / 1e9, 2) == 99.16
    assert cluster.prefilter_split(int(top) - 1000) == 8 == oracle_n(int(top) - 1000)
    with pytest.raises(ValueError, match="query parts"):
        cluster.prefilter_split(int(top) + 1000)
    # the card's plan A' figure: ~98.1 G target residues is N = 8 at 8.539 B, N = 4 at 6.68 B
    assert oracle_n(98.1e9) == 8 and oracle_n(98.1e9, R26121_PEAK / R26121_RES) == 4


# --- 2. the chain's train is split -----------------------------------------------------------------------------------


def test_b97b_the_chain_passes_the_split_to_the_train(tmp_path):
    st = A44.State(tmp_path / "a")
    r = st.run()
    assert r.returncode == 0, A44._out(r)
    train = next(ln for ln in st.dry_log() if ln.startswith("train\t"))
    assert " NR50_PREFILTER_SPLIT=1 " in train and "release_train.sh run" in train, train
    # a setting of the chain (DEC-119 (5)), not taken from the launch's environment
    st = A44.State(tmp_path / "b")
    r = st.run(NR50_PREFILTER_SPLIT="0")
    assert r.returncode == 0, A44._out(r)
    train = next(ln for ln in st.dry_log() if ln.startswith("train\t"))
    assert " NR50_PREFILTER_SPLIT=1 " in train and "NR50_PREFILTER_SPLIT=0" not in train, train


# --- 3. the nr50_peak gate, with the split -------------------------------------------------------------------------


def _split_state(tmp_path: Path, *, units: int = R26121_RES, peak: int = int(R26121_PEAK),
                 prev_n: int | None = None):
    """Card A-44's fixture with the tree's cluster.py and catalog.py, and r26.12.1's step-0 cut record and run record."""
    st = A44.State(tmp_path)
    for rel in ("src/biobox/l2/cluster.py", "src/biobox/catalog.py"):
        dst = st.tree_src / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(REPO / rel, dst)
    cut = {"release": "r26.12.1", "step": f"{STEP0}.cut", "module": "prefilter", "units": "residues",
           "parts": [{"first": 0, "last": 9, "keys": 10, "units": units, "cpu_min": 1.0}],
           "one_process": {"decision": "DEC-29", "cpu_min": 1.0, "cpu_min_max": 30000.0, "why": "fixture"}}
    if prev_n is not None:
        cut["prefilter_split"] = {"decision": "DEC-116", "n": prev_n, "target_residues": units}
    A44._w(st.root / "l2" / "cluster_plan" / "release=r26.12.1" / f"{STEP0}.cut.json", json.dumps(cut))
    st.nr50_peak(peak)
    return st


def _f(n: int) -> float:
    return Q + (1 - Q) / n


@pytest.mark.parametrize("units, want", [(20_000_000_000, 2), (R26121_RES, 4), (34_000_000_000, 8)])
def test_b97b_nr50_peak_projects_the_split_at_the_ladders_n(tmp_path, units, want):
    st = _split_state(tmp_path, units=units)
    r = st.run()
    assert r.returncode == 0, A44._out(r)
    g = st.gates()["gates"]["nr50_peak"]
    s = g["split"]
    res = units * TOTAL_RATIO
    assert abs(s["target_residues"] - res) <= 1 and s["previous_target_residues"] == units
    assert s["n"] == want == oracle_n(res) and s["refused"] is False and s["previous_n"] == 1
    a = s["anchors"]
    assert a["r26.11.2"]["bytes_per_residue"] == pytest.approx(R2611_PEAK / R2611_RES)
    assert a["r26.12.1"]["bytes_per_residue"] == pytest.approx(R26121_PEAK / R26121_RES)
    assert a["measured"]["bytes_per_residue"] == pytest.approx(R26121_PEAK / units)
    for k, bpr in (("r26.11.2", R2611_PEAK / R2611_RES), ("r26.12.1", R26121_PEAK / R26121_RES),
                   ("measured", R26121_PEAK / units)):
        assert a[k]["unsplit_gb"] == pytest.approx(bpr * res / 1e9, abs=0.01)
        assert a[k]["peak_gb"] == pytest.approx(bpr * res * _f(want) / 1e9, abs=0.01)
        assert a[k]["n"] == oracle_n(res, bpr)
    assert g["value"] == pytest.approx(max(x["peak_gb"] for x in a.values()), abs=0.05)
    assert g["value"] <= 380 and g["threshold"] == 430 and g["pass"] is True
    assert s["ladder_peak_gb_max"] == 380.0 and s["ladder_threads"] == 18


def test_b97b_nr50_peak_fails_when_the_ladder_refuses(tmp_path):
    st = _split_state(tmp_path, units=40_000_000_000)  # x 2.5586 = 102.3 G target residues, over 99.16 G
    v = A44._gate_fails(st, "nr50_peak")
    s = v["split"]
    assert s["refused"] is True and s["n"] is None and "query parts" in s["why"]
    assert v["value"] is None
    assert s["anchors"]["r26.11.2"]["n"] is None
    assert s["anchors"]["r26.12.1"]["n"] == oracle_n(40e9 * TOTAL_RATIO, R26121_PEAK / R26121_RES) == 4


def test_b97b_a_measured_rate_above_the_anchor_fails_the_gate(tmp_path):
    st = _split_state(tmp_path, peak=400_000_000_000)  # 12.6 B per residue: N = 4 projects 540 GB
    v = A44._gate_fails(st, "nr50_peak")
    assert v["split"]["n"] == 4
    assert v["value"] == pytest.approx(400 * TOTAL_RATIO * _f(4), abs=0.1)
    assert v["value"] > 430


def test_b97b_a_previous_split_is_undone_before_projecting(tmp_path):
    st = _split_state(tmp_path, peak=150_000_000_000, prev_n=2)
    r = st.run()
    assert r.returncode == 0, A44._out(r)
    s = st.gates()["gates"]["nr50_peak"]["split"]
    assert s["previous_n"] == 2
    assert s["anchors"]["measured"]["bytes_per_residue"] == pytest.approx(150e9 / _f(2) / R26121_RES)


def test_b97b_other_nr50_prefilter_records_still_count_unsplit(tmp_path):
    st = _split_state(tmp_path)
    A44._w(st.root / "runs" / "stage=r26.12.1" / "cluster.nr50.15.prefilter.cut.json",
           json.dumps({"peak_rss_bytes": 200_000_000_000}))  # x 2.5586 = 511.7 GB, not split
    v = A44._gate_fails(st, "nr50_peak")
    assert v["split"]["others_gb"] == pytest.approx(200 * TOTAL_RATIO, abs=0.1)
    assert v["value"] == pytest.approx(200 * TOTAL_RATIO, abs=0.1)


def test_b97b_without_the_previous_cut_record_the_unsplit_projection_stands(tmp_path):
    st = A44.State(tmp_path)  # card A-44's fixture: no cut record of r26.12.1's step 0
    r = st.run()
    assert r.returncode == 0, A44._out(r)
    g = st.gates()["gates"]["nr50_peak"]
    assert g["value"] == pytest.approx(150 * TOTAL_RATIO, abs=0.1)
    assert g["split"]["on"] is True and g["split"]["n"] is None and "no cut record" in g["split"]["why"]


def test_b97b_with_the_cut_record_and_no_ladder_in_the_tree_the_gate_fails(tmp_path):
    st = _split_state(tmp_path)
    (st.tree_src / "src" / "biobox" / "l2" / "cluster.py").unlink()
    v = A44._gate_fails(st, "nr50_peak")
    assert any("cluster.py" in p for p in v["split"]["problems"]), v


def test_b97b_the_gates_ladder_is_the_builds_and_needs_no_site_packages(tmp_path):
    st = _split_state(tmp_path)
    assert st.run().returncode == 0
    sweep = [0, 10**9, int(64.9e9), int(65.0e9), int(84.3e9), int(84.4e9), int(99.1e9), int(99.2e9), int(150e9)]
    code = ("import importlib.util, json, sys\n"
            "s = importlib.util.spec_from_file_location('h', sys.argv[1]); m = importlib.util.module_from_spec(s)\n"
            "s.loader.exec_module(m)\n"
            "ns = m.split_ladder(sys.argv[2])\n"
            "out = []\n"
            "for r in json.loads(sys.argv[3]):\n"
            "    try:\n"
            "        out.append(ns['prefilter_split'](r))\n"
            "    except ValueError:\n"
            "        out.append(None)\n"
            "print(json.dumps(out))\n")
    got = subprocess.run(["python3", "-I", "-S", "-c", code, str(st.p / "a44_helper.py"), str(st.p / "tree"),
                          json.dumps(sweep)], capture_output=True, text=True, timeout=60)
    assert got.returncode == 0, got.stderr

    def build(r):
        try:
            return cluster.prefilter_split(r)
        except ValueError:
            return None

    assert json.loads(got.stdout) == [build(r) for r in sweep] == [oracle_n(r) for r in sweep]


# --- 4. the disk gate credits the retire of r26.12.1 ---------------------------------------------------------------


def _manifest_with_files(st, tmp_path: Path) -> int:
    """r26.12.1's manifest with its files: two RETIRED_TABLES files (sparse, 300 and 200 GB), one listed but gone, one
    hard-linked elsewhere, a stage file and a release_def file. Returns the bytes `release retire` frees."""
    rel = "r26.12.1"
    files, freed = [], 0
    for i, (table, size, how) in enumerate((("cluster_member", 300_000_000_000, "file"),
                                            ("token_postings", 200_000_000_000, "file"),
                                            ("tape_tokens", 7_000_000, "gone"),
                                            ("member_cluster", 9_000_000, "linked"))):
        path = f"l2/{table}/release={rel}/part-{i:05d}.parquet"
        if how != "gone":
            p = st.root / path
            p.parent.mkdir(parents=True, exist_ok=True)
            with open(p, "wb") as fh:
                fh.truncate(size)
            if how == "linked":
                os.link(p, tmp_path / f"elsewhere-{i}")
            else:
                freed += size
        files.append({"path": path, "table": table, "partitions": {"release": rel}, "bytes": size,
                      "sha256": "0" * 64})
    files.append({"path": "l0/stage=GRARE1/part-0.parquet", "table": "protein_seq", "partitions": {"stage": "GRARE1"},
                  "bytes": 100, "sha256": "0" * 64})
    rd = st.root / "l3" / "release_def" / f"release={rel}" / "release_def.parquet"
    A44._w(rd, b"z" * 1000)
    files.append({"path": str(rd.relative_to(st.root)), "table": "release_def", "partitions": {"release": rel},
                  "bytes": 1000, "sha256": "0" * 64})
    A44._w(st.root / "manifests" / f"release={rel}.json", json.dumps({"stages": list(A44.PREV_STAGES), "files": files}))
    return freed


@pytest.mark.parametrize("retire", ["0", "1"])
def test_b97b_disk_gate_credits_what_the_retire_frees(tmp_path, retire):
    used = 2_300_000_000_000
    st = _split_state(tmp_path / "st")
    freed = _manifest_with_files(st, tmp_path)
    r = st.run(RETIRE_PREV=retire, GATE_TMP_USED_B=str(used))
    d = st.gates()["gates"]["disk"]
    rt = d["retire"]
    assert rt["frees_b"] == freed == 500_000_000_000 and rt["archived_already"] is False
    assert rt["credited_b"] == (freed if retire == "1" else 0)
    stage_part = sum((st.backups / f"added_{s.lower()}.tar").stat().st_size
                     for s in A44.PREV_STAGES) * (683.038 / 151.205)
    rel_part = (st.backups / "added_r26_12_1.tar").stat().st_size * TOTAL_RATIO
    scratch = 391.65e9 * TOTAL_RATIO
    want = used + 2 * (stage_part + rel_part) + scratch - rt["credited_b"]
    assert d["value"] == pytest.approx(want / 1e12, abs=2e-3)
    assert d["terms_tb"]["retire_frees"] == pytest.approx(rt["credited_b"] / 1e12, abs=1e-3)
    if retire == "1":  # 2.3 + 1.0 TB is over 3.0 TB without the credit (0.5 TB), under it with
        assert d["pass"] is True and d["value"] < 3.0
        assert r.returncode == 1 and "\tretire\t" in st.failed()  # the dry run writes no archived record (card A-44c)
    else:
        assert d["pass"] is False and d["value"] > 3.0 and "\tgates\t" in st.failed()


def test_b97b_disk_gate_does_not_credit_a_release_already_retired(tmp_path):
    st = _split_state(tmp_path / "st")
    freed = _manifest_with_files(st, tmp_path)
    st.archived("r26.12.1")
    r = st.run(RETIRE_PREV="1")
    assert r.returncode == 0, A44._out(r)
    rt = st.gates()["gates"]["disk"]["retire"]
    assert rt["archived_already"] is True and rt["credited_b"] == 0 and rt["frees_b"] in (0, freed)


def test_b97b_the_gates_retire_rule_is_the_cli_s_and_needs_no_site_packages(tmp_path):
    from biobox import catalog

    st = _split_state(tmp_path)
    assert st.run().returncode == 0
    entries = [{"table": t, "partitions": {"release": "rX"}, "path": f"l2/{t}/release=rX/p.parquet"}
               for t in sorted(catalog.RETIRED_TABLES | {"release_def", "protein_seq"})]
    entries.append({"table": "cluster_member", "partitions": {"release": "rX", "stage": "S"},
                    "path": "l2/cluster_member/release=rX/stage=S/p.parquet"})
    code = ("import importlib.util, json, sys\n"
            "s = importlib.util.spec_from_file_location('h', sys.argv[1]); m = importlib.util.module_from_spec(s)\n"
            "s.loader.exec_module(m)\n"
            "ns = m.retire_rule(sys.argv[2])\n"
            "print(json.dumps([ns['_is_retirable_entry'](e, 'rX') for e in json.loads(sys.argv[3])]))\n")
    got = subprocess.run(["python3", "-I", "-S", "-c", code, str(st.p / "a44_helper.py"), str(st.p / "tree"),
                          json.dumps(entries)], capture_output=True, text=True, timeout=60)
    assert got.returncode == 0, got.stderr
    assert json.loads(got.stdout) == [catalog._is_retirable_entry(e, "rX") for e in entries]
    assert sum(json.loads(got.stdout)) == len(catalog.RETIRED_TABLES)


# --- 6. train_plan.py's reuse forecast ---------------------------------------------------------------------------


def _train_plan():
    if str(POD_DIR) not in sys.path:
        sys.path.insert(0, str(POD_DIR))
    import train_plan

    return train_plan


def test_b97b_train_plans_forecast_passes_the_split(tmp_path, monkeypatch):
    tp = _train_plan()
    prof = profile.load(REPO / "profiles" / "wilkcomp02.yaml")
    plain = tp.estimate_and_reuse(tmp_path, "rX", ["S0"], prof)
    split = tp.estimate_and_reuse(tmp_path, "rX", ["S0"], prof, nr50_prefilter_split=True)
    assert "nr50_prefilter_split" not in plain["cut"]
    assert split["cut"] == {**plain["cut"], "nr50_prefilter_split": True}
    seen: list[bool] = []

    def fake(*a, **kw):
        seen.append(kw.get("nr50_prefilter_split"))
        return {"cut": None}

    monkeypatch.setattr(tp, "estimate_and_reuse", fake)
    base = ["--root", str(tmp_path), "--profile", str(REPO / "profiles" / "wilkcomp02.yaml"), "--json",
            "--no-live-cpu", "--release", "r26.12.9"]
    assert tp.main(base) == 0
    assert tp.main([*base, "--nr50-prefilter-split"]) == 0
    assert seen == [False, True]
