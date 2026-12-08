"""Ring R1: card A-43 — `train_est.py` parted `B-78b` finish steps (`before` and `rates`) and
`r50_watch.py` live `B-79a`/`B-79b` postings/tokens part modules (`DEC-43`, `DEC-53`, `DEC-64`).
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

import pyarrow as pa
import pytest

from biobox import catalog, cli, io, provenance
from biobox.l1.genecall import GENE_CALL_VERSION as GCV
from biobox.l2 import cluster as l2
from biobox.l3 import postings, tokens
from biobox.registry.schemas import TABLES

sys.path.insert(0, str(Path(__file__).parent))
from test_c54_release_retire import (  # noqa: E402
    _copy_arg,
    _write_minimal_release,
    _write_minimal_stage,
)

pytestmark = pytest.mark.covers(
    "A-43", "B-78b", "B-79a", "B-79b", "C-46", "A-34", "DEC-43", "DEC-53", "DEC-64"
)  # ring R1 by its directory (tests/conftest.py)

REPO = Path(__file__).resolve().parents[2]
POD_DIR = REPO / "scripts" / "stress" / "build_stage_pod"
TRAIN_EST = POD_DIR / "train_est.py"
WATCH = POD_DIR / "r50_watch.py"
PROFILE = REPO / "profiles" / "wilkcomp02.yaml"


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def _te():
    return _load("train_est_a43", TRAIN_EST)


def _watch():
    return _load("r50_watch_a43", WATCH)


def _finish_cpu_map(level: str, proteins: int, buckets: int) -> dict[str, float]:
    """Oracle matching `biobox.l2.cluster._finish_est` for `cluster.finish.<level>.tsv.json`."""
    steps = (
        l2.finish_tsv_step(level),
        l2.finish_aln_step(level),
        *(l2.finish_part_step(level, ph, 0) for ph in l2.FINISH_PHASES),
        l2.finish_step(level),
    )
    return {
        (s.rsplit(".", 1)[0] if ".part-" in s else s): round(l2.finish_step_cpu_min(s, proteins, buckets), 6)
        for s in steps
    }


def _expected_step_est(cpu_map: dict[str, float], level: str, step: str) -> float:
    if ".part-" in step:
        return cpu_map[step.rsplit(".", 1)[0]]
    return cpu_map[step]


# --- (a) `train_est.py` `check_rates` & stdlib-only `rates` on parted `B-78b` finish steps ---------------------


def test_a43_check_rates_resolves_parted_finish_estimates_and_guards_dec43_dec64(tmp_path):
    te = _te()
    rel = "r26.12.1"
    proteins = 412_000_000
    k90 = l2.finish_buckets({"proteins": proteins, "cut": {"part_cpu_min": 240.0}}, "nr90")
    assert k90 == 2
    k50 = 3

    root = tmp_path / "root"
    runs = root / "runs" / f"stage={rel}"
    plans = root / "l2" / "cluster_plan" / f"release={rel}"
    runs.mkdir(parents=True)
    plans.mkdir(parents=True)

    maps = {
        "nr90": (k90, _finish_cpu_map("nr90", proteins, k90)),
        "nr50": (k50, _finish_cpu_map("nr50", proteins, k50)),
    }
    for level, (buckets, cpu_map) in maps.items():
        (plans / f"cluster.finish.{level}.tsv.json").write_text(json.dumps({
            "format": 2,
            "release": rel,
            "step": f"cluster.finish.{level}.tsv",
            "module": "finish",
            "level": level,
            "buckets": buckets,
            "cpu_min": cpu_map,
        }))
        for step in l2.finish_steps(level, buckets):
            est_val = _expected_step_est(cpu_map, level, step)
            (runs / f"{step}.json").write_text(json.dumps({
                "stage": rel, "step": step, "cpu_min": est_val, "wall_s": 10.0,
            }))

    # Unsplit earlier-release projection in before.json must NOT misjudge the lightweight gather steps
    est_path = tmp_path / "before.json"
    est_path.write_text(json.dumps({
        "projection": {
            "factors": {},
            "steps": {
                "cluster.finish.nr90": 390.0,
                "cluster.finish.nr50": 355.0,
                "cluster": 12.0,
            },
        },
    }))
    rates_path = tmp_path / "rates.json"
    out = te.check_rates(root, rel, est_path, out_path=rates_path)
    rows = {r["step"]: r for r in json.loads(rates_path.read_text())["rows"]}

    want_steps = set(l2.finish_steps("nr90", k90)) | set(l2.finish_steps("nr50", k50))
    assert set(rows) == want_steps
    assert out["no_estimate"] == [] and out["no_estimate_n"] == 0
    assert out["under_20pct"] == [] and out["over_20pct"] == [] and out["outside_20pct"] == []
    assert out["exit_code"] == 0

    for level, (buckets, cpu_map) in maps.items():
        for step in l2.finish_steps(level, buckets):
            want_e = round(_expected_step_est(cpu_map, level, step), 3)
            assert rows[step]["estimate"] == want_e, (step, rows[step])
        # Gather step is < 24 CPU-min (not judged) and took its estimate from .tsv.json, not 390/355
        gather = f"cluster.finish.{level}"
        assert rows[gather]["estimate"] < 10.0
        assert rows[gather]["judged"] is False

    # Legacy before.json with only unsplit `steps["cluster"]` likewise does not misjudge parted gather steps
    legacy_est = tmp_path / "legacy_before.json"
    legacy_est.write_text(json.dumps({"projection": {"factors": {}, "steps": {"cluster": 745.0}}}))
    (runs / "cluster.json").write_text(json.dumps({"stage": rel, "step": "cluster", "cpu_min": 5.0}))
    out_legacy = te.check_rates(root, rel, legacy_est)
    assert out_legacy["under_20pct"] == [] and out_legacy["over_20pct"] == []
    assert out_legacy["outside_20pct"] == [] and out_legacy["exit_code"] == 0
    (runs / "cluster.json").unlink()

    # Out-of-range part index (k == K) must not receive an estimate
    bad_part = f"cluster.finish.nr90.reps.part-{k90:05d}"
    (runs / f"{bad_part}.json").write_text(json.dumps({"stage": rel, "step": bad_part, "cpu_min": 50.0}))
    out_bad_idx = te.check_rates(root, rel, est_path)
    assert out_bad_idx["no_estimate"] == [bad_part] and out_bad_idx["no_estimate_n"] == 1
    (runs / f"{bad_part}.json").unlink()

    # DEC-43 / DEC-53 / DEC-64 bands on judged (>= 24 CPU-min) finish sub-steps + stdlib-only `python3 -I`
    nr90_map = maps["nr90"][1]
    assert nr90_map["cluster.finish.nr90.tsv"] >= 24.0
    assert nr90_map["cluster.finish.nr90.aln"] >= 24.0
    assert nr90_map["cluster.finish.nr90.reps"] >= 24.0

    (runs / "cluster.finish.nr90.tsv.json").write_text(json.dumps({
        "stage": rel, "step": "cluster.finish.nr90.tsv",
        "cpu_min": round(0.60 * nr90_map["cluster.finish.nr90.tsv"], 3),
    }))
    (runs / "cluster.finish.nr90.aln.json").write_text(json.dumps({
        "stage": rel, "step": "cluster.finish.nr90.aln",
        "cpu_min": round(1.35 * nr90_map["cluster.finish.nr90.aln"], 3),
    }))
    out_band = te.check_rates(root, rel, est_path)
    assert [r["step"] for r in out_band["under_20pct"]] == ["cluster.finish.nr90.tsv"]
    assert [r["step"] for r in out_band["recorded_over_20pct"]] == ["cluster.finish.nr90.aln"]
    assert out_band["over_20pct"] == [] and out_band["exit_code"] == 0

    proc_ok = subprocess.run(
        [sys.executable, "-I", str(TRAIN_EST), "rates", "--root", str(root), "--release", rel, "--est", str(est_path)],
        capture_output=True, text=True, check=False,
    )
    assert proc_ok.returncode == 0, proc_ok.stderr + proc_ok.stdout

    # Above 1.50 (DEC-64 STOP_ABOVE) stops with exit_code == 3
    (runs / "cluster.finish.nr90.reps.part-00001.json").write_text(json.dumps({
        "stage": rel, "step": "cluster.finish.nr90.reps.part-00001",
        "cpu_min": round(1.55 * nr90_map["cluster.finish.nr90.reps"], 3),
    }))
    out_stop = te.check_rates(root, rel, est_path)
    assert [r["step"] for r in out_stop["over_20pct"]] == ["cluster.finish.nr90.reps.part-00001"]
    assert out_stop["exit_code"] == 3

    proc_stop = subprocess.run(
        [sys.executable, "-I", str(TRAIN_EST), "rates", "--root", str(root), "--release", rel, "--est", str(est_path)],
        capture_output=True, text=True, check=False,
    )
    assert proc_stop.returncode == 3, proc_stop.stderr + proc_stop.stdout


def test_a43_check_rates_preserves_k1_unsplit_finish_behavior(tmp_path):
    """When `cluster.finish.<level>.tsv.json` is absent (`K == 1`), `check_rates` behaves identically to today,
    including mixed releases where NR90 ran in `K = 2` buckets and NR50 ran in `K = 1` bucket."""
    te = _te()
    rel = "r26.12.1"
    root = tmp_path / "root"
    runs = root / "runs" / f"stage={rel}"
    plans = root / "l2" / "cluster_plan" / f"release={rel}"
    runs.mkdir(parents=True)
    plans.mkdir(parents=True)

    nr90_map = _finish_cpu_map("nr90", 260_000_000, 2)
    (plans / "cluster.finish.nr90.tsv.json").write_text(json.dumps({
        "buckets": 2, "cpu_min": nr90_map,
    }))
    for step in l2.finish_steps("nr90", 2):
        (runs / f"{step}.json").write_text(json.dumps({
            "stage": rel, "step": step, "cpu_min": _expected_step_est(nr90_map, "nr90", step),
        }))
    # NR50 ran in K == 1 (no cluster.finish.nr50.tsv.json)
    (runs / "cluster.finish.nr50.json").write_text(json.dumps({
        "stage": rel, "step": "cluster.finish.nr50", "cpu_min": 210.0,
    }))

    est_path = tmp_path / "before.json"
    est_path.write_text(json.dumps({
        "projection": {"factors": {}, "steps": {"cluster.finish.nr90": 250.0, "cluster.finish.nr50": 200.0}},
    }))
    rates_path = tmp_path / "rates.json"
    out = te.check_rates(root, rel, est_path, out_path=rates_path)
    rows = {r["step"]: r for r in json.loads(rates_path.read_text())["rows"]}
    assert out["no_estimate_n"] == 0 and out["exit_code"] == 0
    assert rows["cluster.finish.nr50"]["estimate"] == 200.0
    assert rows["cluster.finish.nr50"]["basis"] == "earlier record x ratio"
    assert rows["cluster.finish.nr90"]["estimate"] == round(nr90_map["cluster.finish.nr90"], 3)


# --- (b) `train_est.py` `before` sums parted finish records (live on disk and retired tar) ---------------------


def _setup_parted_finish_earlier_root(tmp_path: Path, earlier: str = "r26.12.1") -> Path:
    """Create S1 (1 gene) and S2 (2 genes, so rg = 3.0 != r = 2.0) and a complete, retirable `earlier`
    release over S1 whose NR90 and NR50 finishes ran in `K = 2` buckets."""
    root = tmp_path / "root"
    ps_spec = TABLES["protein_seq"]
    fp_spec = TABLES["feature_protein"]
    for stage, n_genes in (("S1", 1), ("S2", 2)):
        _write_minimal_stage(root, stage)
        ps_rel = f"l0seq/protein_seq/gene_call_version={GCV}/stage={stage}/protein_prefix=all/part-0.parquet"
        fp_rel = f"l1/feature_protein/gene_call_version={GCV}/stage={stage}/part-0.parquet"
        ps_path = root / ps_rel
        fp_path = root / fp_rel
        io.write_table(
            pa.table(
                {
                    "protein_uid": pa.array([b"\x02" * 16], pa.binary(16)),
                    "protein_digest": pa.array([b"\x04" * 32], pa.binary(32)),
                    "length": pa.array([10], pa.uint32()),
                    "seq": pa.array(["MAAAAAAAAA"], pa.string()),
                },
                schema=ps_spec.schema,
            ),
            ps_spec,
            ps_path,
        )
        io.write_table(
            pa.table(
                {
                    "contig_uid": pa.array([b"\x01" * 16] * n_genes, pa.binary(16)),
                    "feature_uid": pa.array([bytes([i + 3]) * 16 for i in range(n_genes)], pa.binary(16)),
                    "start": pa.array([30 * i for i in range(n_genes)], pa.int64()),
                    "end": pa.array([30 * (i + 1) for i in range(n_genes)], pa.int64()),
                    "strand": pa.array([1] * n_genes, pa.int8()),
                    "protein_uid": pa.array([b"\x02" * 16] * n_genes, pa.binary(16)),
                    "genetic_code": pa.array([11] * n_genes, pa.uint8()),
                    "edit_type": pa.array(["none"] * n_genes, pa.string()),
                },
                schema=fp_spec.schema,
            ),
            fp_spec,
            fp_path,
        )
        rdir = root / "runs" / f"stage={stage}"
        rdir.mkdir(parents=True, exist_ok=True)
        (rdir / "genecall.json").write_text(json.dumps({
            "stage": stage, "step": "genecall", "exit_code": 0,
            "outputs": [
                {"path": ps_rel, "bytes": ps_path.stat().st_size},
                {"path": fp_rel, "bytes": fp_path.stat().st_size},
            ],
        }))

    _write_minimal_release(root, earlier, stages=["S1"], with_plan=False)
    pdir = root / "l2" / "cluster_plan" / f"release={earlier}"
    rdir = root / "runs" / f"stage={earlier}"
    pdir.mkdir(parents=True, exist_ok=True)
    rdir.mkdir(parents=True, exist_ok=True)
    (pdir / "cluster.plan.json").write_text(json.dumps({
        "format": 2, "method": "hybrid-b1", "release": earlier, "stages": ["S1"], "proteins": 50_000_000,
        "cut": {"part_cpu_min": 240.0, "one_process_cpu_min_max": 20000.0},
    }, sort_keys=True) + "\n")

    for call, k, units, keys_n, oh, est_total, meas_total, cut_meas in (
        ("cluster.nr90.07.align", 2, 1_500_000_000, 38_000_000, 0.0, 360.0, 380.0, 1.0),
        ("cluster.nr50.15.prefilter", 4, 4_000_000_000, 18_000_000, 0.8, 800.0, 840.0, 90.0),
    ):
        parts = [
            {"first": i, "last": i, "keys": keys_n // k, "units": units // k, "cpu_min": round(est_total / k, 4)}
            for i in range(k)
        ]
        (pdir / f"{call}.cut.json").write_text(json.dumps({
            "format": 2, "release": earlier, "step": f"{call}.cut",
            "cpu_min": est_total, "overhead_cpu_min": oh, "parts": parts,
        }, sort_keys=True) + "\n")
        for i in range(k):
            sname = f"{call}.part-{i:05d}"
            (rdir / f"{sname}.json").write_text(json.dumps({
                "stage": earlier, "step": sname, "cpu_min": round(meas_total / k, 3),
                "peak_rss_bytes": 16_000_000_000,
            }))
        (rdir / f"{call}.cut.json").write_text(json.dumps({
            "stage": earlier, "step": f"{call}.cut", "cpu_min": cut_meas,
        }))

    # Parted B-78b finish records (K = 2 buckets for both nr90 and nr50):
    # NR90 sum = 23.5 + 32.0 + 61.0 + 59.0 + 22.5 + 21.0 + 1.0 = 220.0 (gather alone is 1.0)
    # NR50 sum = 20.0 + 28.0 + 54.0 + 52.0 + 19.5 + 18.5 + 1.0 = 193.0 (gather alone is 1.0)
    finish_measured = {
        "nr90": {
            "cluster.finish.nr90.tsv": 23.5,
            "cluster.finish.nr90.aln": 32.0,
            "cluster.finish.nr90.reps.part-00000": 61.0,
            "cluster.finish.nr90.reps.part-00001": 59.0,
            "cluster.finish.nr90.tables.part-00000": 22.5,
            "cluster.finish.nr90.tables.part-00001": 21.0,
            "cluster.finish.nr90": 1.0,
        },
        "nr50": {
            "cluster.finish.nr50.tsv": 20.0,
            "cluster.finish.nr50.aln": 28.0,
            "cluster.finish.nr50.reps.part-00000": 54.0,
            "cluster.finish.nr50.reps.part-00001": 52.0,
            "cluster.finish.nr50.tables.part-00000": 19.5,
            "cluster.finish.nr50.tables.part-00001": 18.5,
            "cluster.finish.nr50": 1.0,
        },
    }
    for level, step_cpus in finish_measured.items():
        cpu_map = _finish_cpu_map(level, 50_000_000, 2)
        for step, cpu in step_cpus.items():
            plan_doc = {"format": 2, "release": earlier, "step": step, "module": "finish",
                        "level": level, "buckets": 2}
            if step.endswith(".tsv"):
                plan_doc["cpu_min"] = cpu_map
            (pdir / f"{step}.json").write_text(json.dumps(plan_doc, sort_keys=True) + "\n")
            (rdir / f"{step}.json").write_text(json.dumps({
                "stage": earlier, "step": step, "cpu_min": cpu, "argv": ["--threads", "1"],
            }))

    for step, cpu in (
        ("cluster.plan", 40.0),
        ("cluster.nr90.00.kmermatcher", 50.0),
        ("cluster.nr50.00.kmermatcher", 35.0),
        ("cluster", 6.5),
        ("tokens", 28.0),
        ("postings", 44.0),
        ("dim", 9.0),
        ("manifest", 2.0),
        ("catalog", 3.5),
    ):
        (rdir / f"{step}.json").write_text(json.dumps({
            "stage": earlier, "step": step, "cpu_min": cpu, "argv": ["--threads", "18"],
        }))
    return root


def _make_retire_tar(root: Path, release: str, tar_path: Path) -> str:
    man = catalog.read_manifest(catalog.manifest_path(root, release))
    pdir = root / "l2" / "cluster_plan" / f"release={release}"
    with tarfile.open(tar_path, "w") as tf:
        for f in man["files"]:
            if f["partitions"].get("release") == release:
                tf.add(root / f["path"], arcname=f"./{f['path']}")
        for p in sorted(pdir.glob("*.json")):
            rel_p = p.relative_to(root).as_posix()
            tf.add(p, arcname=f"./{rel_p}")
    return hashlib.sha256(tar_path.read_bytes()).hexdigest()


def _run_before(te, tmp_path: Path, monkeypatch, capsys, *, root: Path, earlier: str, release: str) -> dict:
    if shutil.which("mmseqs") is None:
        monkeypatch.setattr(provenance, "tool_versions", lambda *names: {n: "stub" for n in names})
    import duckdb

    counts = iter([100_000_000, 50_000_000])  # r = 2.0 (while rg = 3 / 1 = 3.0)

    class _FakeCon:
        def execute(self, _sql):
            val = next(counts)
            return type("_Res", (), {"fetchone": lambda self: (val,)})()

        def close(self):
            pass

    monkeypatch.setattr(duckdb, "connect", lambda *a, **kw: _FakeCon())
    argv = [
        "before",
        "--root", str(root),
        "--release", release,
        "--stages", "S1,S2",
        "--earlier", earlier,
        "--profile", str(PROFILE),
        "--cluster-method", "hybrid-b1",
        "--jobs", "2",
        "--cpus", "18",
        "--tmp", str(tmp_path / "est_tmp"),
        "--duck-threads", "1",
    ]
    assert te.main(argv) == 0
    return json.loads(capsys.readouterr().out)


def test_a43_before_sums_parted_finish_records_live_and_retired_tar(tmp_path, monkeypatch, capsys):
    te = _te()
    earlier = "r26.12.1"
    release = "r26.12.2"
    root = _setup_parted_finish_earlier_root(tmp_path, earlier=earlier)

    # 1. Live on disk: sums .tsv + .aln + .reps.part-* + .tables.part-* + gather under cluster.finish.<level> * r
    calib_live = te.calibrate_earlier(root, earlier)
    doc_live = _run_before(te, tmp_path, monkeypatch, capsys, root=root, earlier=earlier, release=release)
    steps_live = doc_live["projection"]["steps"]
    assert steps_live["cluster.finish.nr90"] == pytest.approx(440.0, rel=1e-6)  # 220.0 * r (2.0), not rg (3.0)
    assert steps_live["cluster.finish.nr50"] == pytest.approx(386.0, rel=1e-6)  # 193.0 * r (2.0)
    assert steps_live["cluster"] == pytest.approx(13.0, rel=1e-6)  # 6.5 * r (2.0)
    assert steps_live["tokens"] == pytest.approx(84.0, rel=1e-6)  # 28.0 * rg (3.0)
    assert not any(
        k.startswith(("cluster.finish.nr90.", "cluster.finish.nr50.")) for k in steps_live
    ), steps_live

    # 2. Retire `earlier` via `release retire --keep-latest 0` into `archived/release=<earlier>.json` + tar
    tar_path = tmp_path / f"added_{earlier}.tar"
    tar_sha = _make_retire_tar(root, earlier, tar_path)
    assert cli.main([
        "release", "retire", "--root", str(root), "--release", earlier,
        "--keep-latest", "0", "--tar", f"{tar_path}={tar_sha}",
        "--copy", _copy_arg(tar_sha, tar_path.name),
    ]) == 0
    capsys.readouterr()
    assert not (root / "l2" / "cluster_plan" / f"release={earlier}").exists()
    assert (root / "archived" / f"release={earlier}.json").is_file()

    calib_retired = te.calibrate_earlier(root, earlier)
    doc_retired = _run_before(te, tmp_path, monkeypatch, capsys, root=root, earlier=earlier, release=release)
    assert json.dumps(calib_retired, sort_keys=True) == json.dumps(calib_live, sort_keys=True)
    assert json.dumps(doc_retired["projection"], sort_keys=True) == json.dumps(
        doc_live["projection"], sort_keys=True
    )
    assert doc_retired["projection"]["steps"]["cluster.finish.nr90"] == pytest.approx(440.0, rel=1e-6)
    assert doc_retired["projection"]["steps"]["cluster.finish.nr50"] == pytest.approx(386.0, rel=1e-6)

    # 3. `earlier_has_level_finish` stays True even if only `cluster.finish.<level>.*` sub-steps exist
    rdir = root / "runs" / f"stage={earlier}"
    (rdir / "cluster.finish.nr90.json").unlink()
    for p in list(rdir.glob("cluster.finish.nr50*.json")):
        p.unlink()
    doc_sub_only = _run_before(te, tmp_path, monkeypatch, capsys, root=root, earlier=earlier, release=release)
    steps_sub = doc_sub_only["projection"]["steps"]
    assert steps_sub["cluster.finish.nr90"] == pytest.approx(438.0, rel=1e-6)  # (220.0 - 1.0) * 2.0
    assert "cluster.finish.nr50" not in steps_sub
    assert steps_sub["cluster"] == pytest.approx(13.0, rel=1e-6)


# --- (c) `r50_watch.py` `MODULES`, `step_of`, `live`, and cap enforcement for postings & tokens parts ----------


def test_a43_watch_recognizes_postings_and_tokens_part_modules_and_enforces_cap(tmp_path, monkeypatch, capsys):
    mod = _watch()
    assert "biobox.l3.postings" in mod.MODULES
    assert "biobox.l3.tokens" in mod.MODULES

    for phase in ("plan", *postings.PHASES, "merge"):
        direct = [
            "python", "-m", "biobox.l3.postings", phase,
            "--root", "/r/root", "--release", "r26.12.1", "--gene-call-version", GCV,
            "--tmp", "/w/tmp", "--part", "0",
        ]
        wrapped = [
            "python", "-m", "biobox.cli", "run-step",
            "--profile", "/w/profile.yaml", "--root", "/r/root",
            "--stage", "r26.12.1", "--step", f"postings.{phase}-00000", "--threads", "1",
            "--", *direct,
        ]
        redo = [*direct, "--redo"]
        assert mod.step_of(direct) == f"biobox.l3.postings {phase}"
        assert mod.step_of(wrapped) == f"biobox.l3.postings {phase}"
        assert mod.step_of(redo) == f"biobox.l3.postings {phase}"

    for phase in ("plan", *tokens.PHASES, "merge"):
        direct = [
            "python", "-m", "biobox.l3.tokens", phase,
            "--root", "/r/root", "--release", "r26.12.1", "--gene-call-version", GCV,
            "--tmp", "/w/tmp", "--part", "0",
        ]
        wrapped = [
            "python", "-m", "biobox.cli", "run-step",
            "--profile", "/w/profile.yaml", "--root", "/r/root",
            "--stage", "r26.12.1", "--step", f"tokens.{phase}-00000", "--threads", "1",
            "--", *direct,
        ]
        redo = [*direct, "--redo"]
        assert mod.step_of(direct) == f"biobox.l3.tokens {phase}"
        assert mod.step_of(wrapped) == f"biobox.l3.tokens {phase}"
        assert mod.step_of(redo) == f"biobox.l3.tokens {phase}"

    # `live()` counts each run-step + module child subtree once at the topmost matching process
    cg = "0::/user.slice/user-1.slice/user@1.service/app.slice/rt-rel-1.service\n"
    fake_procs = {
        10: {"ppid": 1, "ticks": 5 * mod.TICK, "cmd": ["python", "-m", "biobox.cli", "build-stage"], "cgroup": cg},
        20: {
            "ppid": 10,
            "ticks": 10 * 60 * mod.TICK,
            "cmd": [
                "python", "-m", "biobox.cli", "run-step", "--stage", "r26.12.1", "--step", "postings.explode-00000",
                "--", "python", "-m", "biobox.l3.postings", "explode", "--root", "/r/root", "--tmp", "/w/tmp",
            ],
            "cgroup": cg,
        },
        21: {
            "ppid": 20,
            "ticks": 80 * 60 * mod.TICK,
            "cmd": ["python", "-m", "biobox.l3.postings", "explode", "--root", "/r/root", "--tmp", "/w/tmp"],
            "cgroup": cg,
        },
        30: {
            "ppid": 10,
            "ticks": 5 * 60 * mod.TICK,
            "cmd": [
                "python", "-m", "biobox.cli", "run-step", "--stage", "r26.12.1", "--step", "tokens.join-00000",
                "--", "python", "-m", "biobox.l3.tokens", "join", "--root", "/r/root", "--tmp", "/w/tmp",
            ],
            "cgroup": cg,
        },
        31: {
            "ppid": 30,
            "ticks": 290 * 60 * mod.TICK,
            "cmd": ["python", "-m", "biobox.l3.tokens", "join", "--root", "/r/root", "--tmp", "/w/tmp"],
            "cgroup": cg,
        },
    }
    monkeypatch.setattr(mod, "procs", lambda: fake_procs)
    live_rows = mod.live("rt-rel-")
    assert [(r["pid"], r["step"], r["cpu_min"]) for r in live_rows] == [
        (30, "biobox.l3.tokens join", 295.0),
        (20, "biobox.l3.postings explode", 90.0),
    ]

    # Watch CLI stops (exit 3) when a live postings/tokens part exceeds --cpu-max (280), passes when under
    root, scratch, state = tmp_path / "root", tmp_path / "scratch", tmp_path / "state"
    for d in (root, scratch, state):
        d.mkdir()
    since = tmp_path / "since"
    since.write_text("mark\n")
    t0 = since.stat().st_mtime
    os.utime(since, (t0 - 60, t0 - 60))

    argv = [
        str(WATCH), "--root", str(root), "--scratch", str(scratch), "--since", str(since), "--state", str(state),
        "--unit-prefix", "rt-rel-", "--tmp-min-gb", "0", "--scratch-max-gb", "1000", "--cpu-max", "280",
    ]
    monkeypatch.setattr(sys, "argv", argv)
    rc = mod.main()
    out = json.loads(capsys.readouterr().out.strip())
    assert rc == 3, out
    assert any("biobox.l3.tokens join" in r and "over 280" in r for r in out["reasons"]), out["reasons"]

    fake_procs[31]["ticks"] = 100 * 60 * mod.TICK
    rc_ok = mod.main()
    out_ok = json.loads(capsys.readouterr().out.strip())
    assert rc_ok == 0 and out_ok["reasons"] == [], out_ok

    # Host stdlib-only check (`python3 -I`)
    proc = subprocess.run(
        [
            sys.executable, "-I", str(WATCH), "--root", str(root), "--scratch", str(scratch),
            "--since", str(since), "--state", str(state), "--tmp-min-gb", "0", "--scratch-max-gb", "1000",
            "--cpu-max", "280", "--unit-prefix", "a43-no-such-unit-",
        ],
        capture_output=True, text=True, check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert json.loads(proc.stdout)["reasons"] == []
