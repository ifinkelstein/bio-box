"""Ring R1: the NR50 step-0 one-process prefilter takes a fixed target split set by the plan (card B-97, DEC-116 (2)).

Without MMseqs2 (GitHub Actions has none): the cut is made from hand-written `.index` files (as
`test_cluster_one_process` does), a call is run with `cluster._mm` stood in for, and the build options are read from
the command lines `build-stage` and `release_train.sh` make.

- The ladder: `N`, the smallest power of two from `2` whose projected peak at `18` threads, `U x (q + (1 - q) / N)`
  with `U` the call's target residues times the bytes per residue of `r26.11.2`'s call, stays at or below `380 GB`;
  refused above `N = 8` (the note's query parts, a later card). The oracle is a loop written here from the note's
  numbers, not the code's function; the note's release sizes (its `U(G)` table, §1) are mapped to residues by the
  same bytes per residue.
- With the option (`--nr50-prefilter-split`) the plan's `cut` records it, and the cut record of NR50 step 0, when the
  call runs as one process (DEC-29), records `N` from that call's target residues; no other call and no other cut
  changes. Without it, the plan's `cut`, every cut record and every argv are today's.
- The call runs `--split N --split-mode 0`; `check_prefilter_log` accepts exactly steps `1..N of N` and refuses any
  other split (B-37's guard, still `step 1 of 1` without a split).
- A resume runs the cut record's `N`, never the ladder made again; `params_hash` does not see `N`.
- `build-stage --nr50-prefilter-split` and `release cluster plan|reuse --nr50-prefilter-split` reach the plan; the
  train (`release_train.sh`) passes the option to build-stage when given, and a resume keeps the first launch's.
"""

from __future__ import annotations

import dataclasses
import importlib.util
import inspect
import json
import subprocess
from pathlib import Path

import pytest

from biobox import profile
from biobox import stage as bs
from biobox.l2 import cluster

pytestmark = pytest.mark.covers("B-97", "DEC-116", "DEC-29")  # ring R1 (by directory)

REPO = Path(__file__).resolve().parents[2]
STEP0 = "cluster.nr50.11.prefilter"
BY = {c.name: c for c in cluster.calls("hybrid-b1")}
DEC29 = {"part_cpu_min": 240.0, "rebuild_cpu_min": 300.0, "one_process_cpu_min_max": 1e9}
SPLIT = {**DEC29, "nr50_prefilter_split": True}

# The note's numbers (planning/design/B-92_nr50_prefilter_memory.md and the r26.11.2 records), written here again:
R2611_PEAK_BYTES = 39.57e9  # cluster.nr50.11.prefilter at r26.11.2, 18 threads (rates.json, measured)
R2611_RESIDUES = 4_633_835_937  # its target residues (planning/measurements/2026-11-21_b64_cluster_factors.md)
Q = 0.37  # the share of the variable memory a target split does not cut (B-92 §2.3)
LIMIT = 380e9


def oracle(residues: int) -> int | None:
    """N by brute force from the note's numbers; None when no N up to 8 fits."""
    u = R2611_PEAK_BYTES / R2611_RESIDUES * residues
    for n in (2, 4, 8):
        if u * (Q + (1 - Q) / n) <= LIMIT:
            return n
    return None


def cut_doc(tmp_path: Path, name: str, units: int, keys: int, plan_cut: dict, mode: str = "hybrid-b1") -> dict:
    """The cut record the code makes for call `name` whose query (and so target, for a prefilter) holds `keys` entries
    and `units` residues in all."""
    c = {x.name: x for x in cluster.calls(mode)}[name]
    d = tmp_path / name
    src = d / f"{c.positional[cluster.PER_QUERY[c.module]]}.index"
    src.parent.mkdir(parents=True, exist_ok=True)
    pad = 2 if c.module == "prefilter" else 0
    src.write_text("".join(f"{k}\t{k * 10}\t{units // keys + pad}\n" for k in range(keys)))
    ctx = cluster._Ctx(root=d, out=None, release="rX", plan={"proteins": 10_620_684, "cut": plan_cut,
                                                            "method": mode},
                       plan_sha256="", w=d, threads=1)
    return cluster._cut_doc(ctx, c)


# --- the ladder -------------------------------------------------------------------------------------------------


def test_b97_the_ladder_from_target_residues_to_n():
    b = R2611_PEAK_BYTES / R2611_RESIDUES
    # the thresholds, *derived*: the largest residues of each N
    edge = {n: LIMIT / (b * (Q + (1 - Q) / n)) for n in (2, 4, 8)}
    for n, r in edge.items():
        assert cluster.prefilter_split(int(r) - 1000) == n == oracle(int(r) - 1000)
    assert cluster.prefilter_split(int(edge[2]) + 1000) == 4
    assert cluster.prefilter_split(int(edge[4]) + 1000) == 8
    for r in (0, 1, 1_000_000, R2611_RESIDUES):  # a fixture, and r26.11.2's call: still at least 2
        assert cluster.prefilter_split(r) == 2
    with pytest.raises(ValueError, match="B-97.*query parts"):
        cluster.prefilter_split(int(edge[8]) + 1000)
    # the projected peak is the note's fit
    r = 60_000_000_000
    assert cluster.prefilter_split_peak_gb(r, 1) == pytest.approx(b * r / 1e9)
    assert cluster.prefilter_split_peak_gb(r, 4) == pytest.approx(b * r * (Q + (1 - Q) / 4) / 1e9)


@pytest.mark.parametrize("gbp, peak_gb, want", [
    # the note's U(G) at 18 threads (§1's table: low and high end), mapped to residues by r26.11.2's bytes per residue
    (768, 332, 2), (768, 372, 2),
    (1121, 449, 2), (1121, 544, 2),
    (1351, 521, 2), (1351, 655, 4),
    (2751, 919, None), (2751, 1334, None),  # past N = 8: the note's query parts (§3(a), §6.3), not this card
])
def test_b97_the_ladder_at_the_notes_release_sizes(gbp, peak_gb, want):
    residues = int(peak_gb * 1e9 / (R2611_PEAK_BYTES / R2611_RESIDUES))
    assert oracle(residues) == want
    if want is None:
        with pytest.raises(ValueError, match="no split up to 8"):
            cluster.prefilter_split(residues)
    else:
        assert cluster.prefilter_split(residues) == want
        assert cluster.prefilter_split_peak_gb(residues, want) <= 380.0


# --- the plan and the cut records -----------------------------------------------------------------------------------


def test_b97_without_the_option_the_plan_cut_and_records_are_todays(tmp_path):
    assert cluster.cut_of(None, 240.0, 1e9) == {"part_cpu_min": 240.0, "one_process_cpu_min_max": 1e9}
    assert "nr50_prefilter_split" not in cluster.cut_of(None, 240.0, 1e9, nr50_prefilter_split=False)
    doc = cut_doc(tmp_path, STEP0, 400_000_000, 1_000, DEC29)
    assert doc["one_process"]["decision"] == "DEC-29" and "prefilter_split" not in doc
    c = BY[STEP0]
    assert cluster.call_argv(c, doc) == c.argv
    a = list(c.argv)
    assert a[a.index("--split") + 1: a.index("--split") + 6] == ["0", "--split-mode", "2", "--split-memory-limit", "0"]


def test_b97_with_the_option_the_plan_records_it_and_step0s_cut_records_n(tmp_path):
    cut_ = cluster.cut_of(None, 240.0, 1e9, 300.0, nr50_prefilter_split=True)
    assert cut_ == {**DEC29, "nr50_prefilter_split": True}
    with pytest.raises(ValueError, match="nr50_prefilter_split"):
        cluster.cut_of(None, 240.0, nr50_prefilter_split="yes")
    units, keys = 400_000_000, 1_000
    plain = cut_doc(tmp_path / "plain", STEP0, units, keys, DEC29)
    got = cut_doc(tmp_path / "split", STEP0, units, keys, SPLIT)
    ps = got.pop("prefilter_split")
    assert got == plain  # the rest of the record is today's
    assert ps["n"] == 2 == oracle(units) and ps["target_residues"] == units
    assert ps["decision"] == "DEC-116" and ps["threads"] == 18 and ps["peak_gb_max"] == 380.0
    assert ps["peak_gb"] == pytest.approx(cluster.prefilter_split_peak_gb(units, 2), abs=1e-3)
    # N from the target's residues alone: a release four times larger is cut again by the ladder
    big = cluster.prefilter_split(int(LIMIT / (R2611_PEAK_BYTES / R2611_RESIDUES) / (Q + (1 - Q) / 2)) + 10**6)
    assert big == 4


def test_b97_no_other_call_or_cut_takes_a_split(tmp_path):
    # NR90's DEC-29 prefilter (cascade) runs as one process, unsplit
    c = cut_doc(tmp_path / "nr90", "cluster.nr90.11.prefilter", 400_000_000, 1_000, SPLIT, mode="cascade")
    assert c["one_process"]["decision"] == "DEC-29" and "prefilter_split" not in c
    # step 0 cut into parts (its table fits the part budget): today's cut, no split
    small = {"part_cpu_min": 240.0, "one_process_cpu_min_max": 1e9, "nr50_prefilter_split": True}
    a = cut_doc(tmp_path / "a", STEP0, 3_000_000_000, 2_000, small)
    b = cut_doc(tmp_path / "b", STEP0, 3_000_000_000, 2_000, {k: v for k, v in small.items()
                                                             if k != "nr50_prefilter_split"})
    assert a == b and "one_process" not in a and "prefilter_split" not in a
    # the sensitive prefilters share an index, as before
    for name in ("cluster.nr50.15.prefilter",):
        x = cut_doc(tmp_path / "s1", name, 100_000_000, 1_000, SPLIT)
        y = cut_doc(tmp_path / "s2", name, 100_000_000, 1_000, DEC29)
        assert x == y and "prefilter_split" not in x


# --- the call and its log -------------------------------------------------------------------------------------------


def test_b97_the_split_call_runs_split_n_split_mode_0():
    c = BY[STEP0]
    doc = {"prefilter_split": {"n": 4}}
    a = list(cluster.call_argv(c, doc))
    i = a.index("--split")
    assert a[i: i + 6] == ["--split", "4", "--split-mode", "0", "--split-memory-limit", "0"]
    assert [x for j, x in enumerate(a) if j not in (i + 1, i + 3)] == \
        [x for j, x in enumerate(c.argv) if j not in (i + 1, i + 3)]  # nothing else changes


def _log(n: int, of: int | None = None) -> str:
    of = n if of is None else of
    return "".join(f"Query db start 1 to 10\nProcess prefiltering step {k} of {of}\n\n" for k in range(1, n + 1))


def test_b97_the_log_check_accepts_exactly_n_steps_and_refuses_any_other_split():
    where = STEP0
    cluster.check_prefilter_log(_log(4), where, 4)
    cluster.check_prefilter_log(_log(2), where, 2)
    for text in (_log(1), _log(2), _log(8), _log(3, 4), "", _log(4) + _log(4)):
        with pytest.raises(ValueError, match="step 1 of 4.*refused"):
            cluster.check_prefilter_log(text, where, 4)
    # without a split, B-37's guard as before
    cluster.check_prefilter_log(_log(1), where)
    with pytest.raises(ValueError, match="step 1 of 1"):
        cluster.check_prefilter_log(_log(4), where)


def test_b97_params_hash_does_not_see_n():
    assert list(inspect.signature(cluster.params_hash).parameters) == ["level"]
    assert "split" not in inspect.getsource(cluster.params_hash)


def test_b97_a_resume_runs_the_cut_records_n_not_the_ladder_now(tmp_path, monkeypatch):
    """The cut record (written once, `N = 4`) is what the call runs, though the ladder at this size now says 2."""
    root = tmp_path / "root"
    plan_ = {"format": cluster.PLAN_FORMAT, "release": "rX", "method": "hybrid-b1", "proteins": 1000, "cut": SPLIT}
    cluster._write_record(root, root, "rX", cluster.PLAN_STEP, plan_)
    cut_rec = {"format": cluster.PLAN_FORMAT, "release": "rX", "step": f"{STEP0}.cut", "module": "prefilter",
               "parts": [{"first": 0, "last": 9, "keys": 10, "units": 1000, "cpu_min": 1.0}],
               "one_process": {"decision": "DEC-29", "cpu_min": 1.0, "cpu_min_max": 1e9, "why": "test"},
               "prefilter_split": {"decision": "DEC-116", "n": 4, "target_residues": 1000}}
    cluster._write_record(root, root, "rX", f"{STEP0}.cut", cut_rec)
    assert cluster.prefilter_split(1000) == 2
    ctx = cluster._Ctx(root=root, out=None, release="rX", plan=plan_, plan_sha256="x", w=tmp_path / "w", threads=3)
    ran: list[list[str]] = []
    said = {"of": 4}

    def fake_mm(w, log, argv, threads):
        ran.append(list(argv))
        Path(log).write_text(_log(said["of"]))

    monkeypatch.setattr(cluster, "_mm", fake_mm)
    monkeypatch.setattr(cluster, "_input_digests", lambda ctx_, paths: {p: "d" for p in paths})
    monkeypatch.setattr(cluster, "_outputs", lambda w, paths: {p: "o" for p in paths})
    doc = cluster._execute(ctx, STEP0)
    assert ran[-1] == doc["argv"] == list(cluster.call_argv(BY[STEP0], cut_rec))
    assert doc["argv"][doc["argv"].index("--split") + 1] == "4"
    said["of"] = 2  # MMseqs2 said another split: refused
    with pytest.raises(ValueError, match="step 1 of 4"):
        cluster._execute(ctx, STEP0)


# --- the build option -------------------------------------------------------------------------------------------------


def _build(tmp_path: Path, **kw) -> tuple[profile.Profile, bs.Build]:
    prof = dataclasses.replace(profile.load(REPO / "profiles" / "wilkcomp02.yaml"), tmp=str(tmp_path / "prof"))
    b = bs.Build(root=tmp_path / "root", stage="S1", genomes=tmp_path / "g.json", objects=tmp_path / "o.json",
                 release="rX", stages=("S0", "S1"), cluster_method="hybrid-b1", **kw)
    return prof, b


def test_b97_build_stage_passes_the_option_to_the_plan_only_when_given(tmp_path):
    prof, b = _build(tmp_path)
    plain = bs.cluster_steps(prof, b)("plan").argv
    assert "--nr50-prefilter-split" not in plain and "nr50_prefilter_split" not in bs.cluster_cut(prof, b)
    prof, b2 = _build(tmp_path, nr50_prefilter_split=True)
    got = bs.cluster_steps(prof, b2)("plan").argv
    assert [x for x in got if x != "--nr50-prefilter-split"] == list(plain)
    assert got.count("--nr50-prefilter-split") == 1
    assert bs.cluster_cut(prof, b2) == {**bs.cluster_cut(prof, b), "nr50_prefilter_split": True}
    step = bs.Step("rX", "cluster", ("x",), scratch=str(tmp_path / "s"))
    assert "--nr50-prefilter-split" in bs.reuse_step(prof, b2, step, "rW").argv
    assert "--nr50-prefilter-split" not in bs.reuse_step(prof, b, step, "rW").argv
    # every other step of the build is today's
    assert bs.steps(prof, b2) == bs.steps(prof, b)
    # a release option
    with pytest.raises(ValueError, match="nr50-prefilter-split.*--release"):
        bs._check_depth_options(dataclasses.replace(b2, release=None, stages=None,
                                                    cluster_method=cluster.DEFAULT_CLUSTERING_MODE))


def test_b97_the_cli_reaches_build_and_the_plan(tmp_path, monkeypatch):
    from biobox import cli

    got: dict = {}
    monkeypatch.setattr(bs, "build_stage", lambda prof, b: got.setdefault("b", b) and 0)
    monkeypatch.setattr(profile, "load", lambda p: None)
    base = ["build-stage", "--profile", "p.yaml", "--root", str(tmp_path), "--stage", "S1", "--release", "rX",
            "--genomes", "g.json", "--objects", "o.json"]
    cli.main(base)
    assert got.pop("b").nr50_prefilter_split is False
    cli.main([*base, "--nr50-prefilter-split"])
    assert got.pop("b").nr50_prefilter_split is True

    seen: dict = {}
    monkeypatch.setattr(cli, "_release", lambda a: seen.setdefault("a", a) and 0)
    cli.main(["release", "cluster", "plan", "--root", str(tmp_path), "--release", "rX", "--tmp", str(tmp_path / "t"),
              "--part-cpu-min", "240", "--nr50-prefilter-split"])
    a = seen.pop("a")
    calls: list[tuple[str, dict]] = []
    monkeypatch.setattr(cluster, "plan", lambda *x, **kw: calls.append(("plan", kw)) or {})
    monkeypatch.setattr(cluster, "reuse", lambda *x, **kw: calls.append(("reuse", kw)) or {})
    cli._release_step(a, tmp_path, ["S0"], tmp_path)
    a.action = "reuse"
    cli._release_step(a, tmp_path, ["S0"], tmp_path)
    assert [(k, kw["nr50_prefilter_split"]) for k, kw in calls] == [("plan", True), ("reuse", True)]
    cli.main(["release", "cluster", "plan", "--root", str(tmp_path), "--release", "rX", "--tmp", str(tmp_path / "t"),
              "--part-cpu-min", "240"])
    assert seen.pop("a").nr50_prefilter_split is False


# --- the train --------------------------------------------------------------------------------------------------------


def _a27():
    spec = importlib.util.spec_from_file_location("a27_for_b97", Path(__file__).with_name("test_a27_hybrid_train.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _bs_lines(capture: Path) -> list[str]:
    return [ln for ln in capture.read_text().splitlines() if "cmd=build-stage " in ln]


def test_b97_release_train_passes_the_option_when_given(tmp_path):
    a27 = _a27()
    drv, capture, _, _, env = a27._make_stub_train_world(tmp_path / "d0")
    env.pop("NR50_PREFILTER_SPLIT", None)
    got = subprocess.run(["bash", str(drv), "run", "--no-live-cpu"], env=env, capture_output=True, text=True, timeout=60)
    assert got.returncode == 0, got.stdout + got.stderr
    lines = _bs_lines(capture)
    assert len(lines) == 1 and "--nr50-prefilter-split" not in lines[0], lines

    for how in ("env", "arg"):
        drv, capture, _, _, env = a27._make_stub_train_world(tmp_path / how)
        argv = ["bash", str(drv), "run", "--no-live-cpu"]
        if how == "env":
            env["NR50_PREFILTER_SPLIT"] = "1"
        else:
            env.pop("NR50_PREFILTER_SPLIT", None)
            argv.append("--nr50-prefilter-split")
        got = subprocess.run(argv, env=env, capture_output=True, text=True, timeout=60)
        assert got.returncode == 0, got.stdout + got.stderr
        lines = _bs_lines(capture)
        assert len(lines) == 1 and lines[0].count(" --nr50-prefilter-split") == 1, (how, lines)


def test_b97_release_train_resume_keeps_the_first_launchs_option(tmp_path):
    a27 = _a27()
    drv, capture, root, work, env = a27._make_stub_train_world(tmp_path)
    env.pop("NR50_PREFILTER_SPLIT", None)
    (work / "before").mkdir(parents=True, exist_ok=True)
    (work / "estimate").mkdir(parents=True, exist_ok=True)
    (work / "logs").mkdir(parents=True, exist_ok=True)
    (work / "run" / "c46-train-rel-1").mkdir(parents=True, exist_ok=True)
    (work / "plan.json").write_text(Path(env["FAKE_PLAN"]).read_text())
    (work / "before" / "listing.tsv").write_text("manifests/release=r26.11.3.json\t3\t1.0\n")
    (work / "before" / "verify-r26.11.3.log").write_text("release r26.11.3: verified, manifest hash abc123\n")
    (work / "estimate" / "before.json").write_text("{}\n")
    prof_src = (Path(env["TREE"]) / "profiles" / "wilkcomp02.yaml").read_text()
    (work / "profile.yaml").write_text(
        "\n".join(f"tmp: {work}/tmp" if ln.startswith("tmp:") else ln for ln in prof_src.splitlines()) + "\n")
    (root / "runs" / "stage=r26.11.4").mkdir(parents=True, exist_ok=True)
    (root / "runs" / "stage=r26.11.4" / "cluster.plan.json").write_text('{"step":"cluster.plan"}\n')
    first_cmd = (f"build-stage --profile {work}/profile.yaml --root {root} "
                 f"--stage P1 --release r26.11.4 --stages S1,P1 --depth called --genomes g.json --objects o.json "
                 f"--threads 18 --scan-cpus 18 --cluster-method hybrid-b1 --nr50-prefilter-split")
    (work / "driver.log").write_text(f"2026-12-11 02:00:00 CST launch c46-train-rel-1: {first_cmd}\n")
    got = subprocess.run(["bash", str(drv), "run", "--no-live-cpu"], env=env, capture_output=True, text=True, timeout=60)
    assert got.returncode == 0, got.stdout + got.stderr
    lines = _bs_lines(capture)
    assert len(lines) == 1 and lines[0].endswith("--cluster-method hybrid-b1 --nr50-prefilter-split"), lines
    assert json.loads((work / "plan.json").read_text())["release"] == "r26.11.4"
