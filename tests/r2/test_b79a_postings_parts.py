"""Ring R2, card B-79a: `token_postings` built in parts, byte-identical to the one-process build.

The parts (`biobox.l3.postings`): a plan (`postings.plan`); phase 1, `explode-<k>` per contig range of the tape tokens
(the cluster postings, the canonical families and the slots routed by protein range) and `family-<r>` per protein-uid
range (the family postings joined from the domains, and the canonical check); phase 2, `sort-<q>` per bucket group
(the bucket width from phase 1's summed row counts); then the merge under the step name `postings`.

The oracle is the one-process build (`postings.run`) on the same root, a separate implementation of the same table:
the parts' published files must equal its files byte for byte (so rows, row groups, sort key and min/max statistics),
on micro-S0 and on the 100x synthetic store (`scripts/stress/synth_scale.py`), for 1, 3 and 8 parts, with the parts
run in shuffled orders. Each part's peak RSS, run as its own process, is at most the one-process build's on the same
store. The parts' CPU estimates at ~1.1 Tbp (1.188 billion slots, *derived* below) are each under 240 CPU-minutes.
Through `build-stage`'s postings step (real `run-step` processes): a killed part is run again alone, a part whose
scratch is lost is made again to its record, and the published files are the one-process build's.
`train_est.py rates` judges the parts and the merge against the estimates their records carry.
"""

from __future__ import annotations

import json
import random
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import pytest
import yaml

from biobox import io as bio
from biobox import profile, runstep
from biobox import stage as bs
from biobox.l3 import postings

sys.path.insert(0, str(Path(__file__).parent))
import test_micro_s0_l3 as micro  # noqa: E402

pytestmark = [pytest.mark.r2, pytest.mark.covers("D-01", "C-08")]

REPO = Path(__file__).resolve().parents[2]
POD_DIR = REPO / "scripts" / "stress" / "build_stage_pod"
REL, TV = micro.REL, micro.TV
POST = "l3/token_postings"
NOON_MONDAY = datetime(2026, 11, 9, 12, 0)
# ~1.1 Tbp: r26.11.4's 310,002,845 genes (measured, STATUS.md) at 287.034 Gbp, scaled to 1,100 Gbp: 1.188e9 slots
# (derived: 310,002,845 x 1,100 / 287.034)
SLOTS_1_1_TBP = round(310_002_845 * 1_100 / 287.034)


def _tree(d: Path) -> dict[str, bytes]:
    return {p.relative_to(d).as_posix(): p.read_bytes() for p in sorted(d.rglob("*")) if p.is_file()}


def _postings_files(out: Path, release: str = REL, tv: str = TV) -> dict[str, bytes]:
    base = out / f"{POST}/release={release}/tape_version={tv}"
    return _tree(base)


def _order(n: int, seed: int | None) -> list[int]:
    ks = list(range(n))
    if seed is not None:
        random.Random(seed).shuffle(ks)
    return ks


def build_in_parts(root: Path, release: str, stages: list[str], parts: int, tmp: Path, seed: int | None = None,
                   **kw) -> dict:
    """Every step of postings in parts, called directly (no run-step), the records written into `root`."""
    postings.plan(root, release, stages, parts=parts, out=root, **kw)
    n = postings.phase_counts(root, release, TV)
    for k in _order(n["explode"], seed):
        postings.explode(root, release, k, tmp=tmp, out=root)
    for r in _order(n["family"], None if seed is None else seed + 1):
        postings.family(root, release, r, tmp=tmp, out=root)
    n = postings.phase_counts(root, release, TV)
    for q in _order(n["sort"], None if seed is None else seed + 2):
        postings.sort(root, release, q, tmp=tmp, out=root)
    return postings.merge(root, release, tmp=tmp, out=root)


def _copy_inputs(src: Path, dst: Path) -> Path:
    """`src` without its postings, manifests, catalogs or run records: the inputs of the postings step."""
    skip = {"token_postings", "manifests", "catalog", "runs", "postings_plan"}
    shutil.copytree(src, dst, ignore=lambda d, names: [n for n in names if n in skip])
    return dst


# --- micro-S0 ---------------------------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def micro_root(tmp_path_factory):
    d = tmp_path_factory.mktemp("b79a-micro")
    root = d / "root"
    micro.build(root, with_postings=False)
    ref = d / "ref"
    res = postings.run(root, REL, ["S0"], out=ref, tmp=d)
    return root, ref, res


@pytest.mark.parametrize("parts,seed", [(1, None), (3, 7), (8, 11)])
def test_micro_s0_parts_equal_one_process(micro_root, tmp_path, parts, seed):
    src, ref, want = micro_root
    root = _copy_inputs(src, tmp_path / "root")
    got = build_in_parts(root, REL, ["S0"], parts, tmp_path / "tmp", seed)
    assert got == want
    files = _postings_files(root)
    assert files and files == _postings_files(ref)


@pytest.mark.parametrize("parts", [3, 8])
def test_micro_s0_parts_with_forced_buckets_and_cuts(micro_root, tmp_path, parts):
    """Width 2 (a bucket per low byte) and parts of a few rows: many buckets and files, still byte-identical."""
    src, _, _ = micro_root
    kw = {"prefix_width": 2, "max_file_bytes": 36 * 40}
    one = _copy_inputs(src, tmp_path / "one")
    want = postings.run(one, REL, ["S0"], tmp=tmp_path, **kw)
    root = _copy_inputs(src, tmp_path / "root")
    got = build_in_parts(root, REL, ["S0"], parts, tmp_path / "tmp", seed=parts, **kw)
    assert got == want and got["buckets"] > 16
    assert _postings_files(root) == _postings_files(one)


def test_parts_refuse_written_and_record_paths(micro_root, tmp_path):
    """The plan refuses a release whose postings exist; no record holds an absolute path (AGENTS §4.3)."""
    src, _, _ = micro_root
    root = _copy_inputs(src, tmp_path / "root")
    build_in_parts(root, REL, ["S0"], 3, tmp_path / "tmp")
    with pytest.raises(FileExistsError):
        postings.plan(root, REL, ["S0"], parts=3, out=tmp_path / "other")
    recs = sorted((root / postings.plan_rel(REL, TV)).glob("*.json"))
    assert [p.name for p in recs][:1] == ["explode-00000.json"] and (root / postings.plan_rel(REL, TV) / "plan.json").exists()
    for p in recs:
        assert str(tmp_path) not in p.read_text(), p.name
    # the merge leaves the parts' runs (its publish may still fail); build-stage removes them once it is published
    assert (postings.work_dir(tmp_path / "tmp", root, REL, TV) / "sort-00000").is_dir()


# --- the 100x synthetic store -----------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def synth(tmp_path_factory):
    import test_scale_layout as sl

    d = tmp_path_factory.mktemp("b79a-synth")
    s = sl._build(d / "build", sl.COPIES)
    s["con"].close()
    root = _copy_inputs(Path(s["root"]), d / "inputs")
    return root, sl, s["g"]["REL"]


@pytest.mark.parametrize("parts,seed,kw", [
    (1, None, {}), (3, 5, {}), (8, 9, {}),
    (3, 13, {"prefix_width": 2, "max_file_bytes": 36 * 2_000}),
    (8, 17, {"prefix_width": 1, "max_file_bytes": 36 * 5_000}),
])
def test_synthetic_parts_equal_one_process(synth, tmp_path, parts, seed, kw):
    src, sl, rel = synth
    mp = pytest.MonkeyPatch()
    mp.setattr(bio, "write_table", sl._scaled_write_table(bio.write_table))  # the store's scaled row groups
    try:
        one = _copy_inputs(src, tmp_path / "one")
        want = postings.run(one, rel, ["S0"], tmp=tmp_path, **kw)
        root = _copy_inputs(src, tmp_path / "root")
        got = build_in_parts(root, rel, ["S0"], parts, tmp_path / "tmp", seed, **kw)
    finally:
        mp.undo()
    assert got == want
    files = _postings_files(root, rel)
    assert files == _postings_files(one, rel)
    if kw:
        assert got["files"] > got["buckets"] > 1


# The peak of the process's own address space, VmHWM in /proc/self/status (kB). Not getrusage's ru_maxrss: Linux keeps
# it across execve, so a child of this pytest process reports at least the parent's resident size at the fork (every
# step read 841,828 KB in B-79b's first run, measured, wilkcomp02, 2026-12-03; card B-81).
_RSS = """
import json, sys
from pathlib import Path
from biobox.l3 import postings
a = json.loads(sys.argv[1])
fn = getattr(postings, a.pop("fn"))
root = Path(a.pop("root"))
args = a.pop("args")
fn(root, *args, **{k: (Path(v) if k in ("tmp", "out") else v) for k, v in a.items()})
print(next(int(x.split()[1]) for x in open("/proc/self/status") if x.startswith("VmHWM:")))
"""


def _rss_kb(root: Path, fn: str, *args, **kw) -> int:
    doc = json.dumps({"fn": fn, "root": str(root), "args": list(args), **{k: str(v) if isinstance(v, Path) else v
                                                                        for k, v in kw.items()}})
    out = subprocess.run([sys.executable, "-c", _RSS, doc], check=True, capture_output=True, text=True).stdout
    return int(out.split()[-1])


@pytest.mark.covers("K-02")
def test_each_part_peak_rss_at_most_one_process(synth, tmp_path):
    """Every part, run as its own process, peaks at or under the one-process build of the same store."""
    src, _, rel = synth
    one = _copy_inputs(src, tmp_path / "one")
    whole = _rss_kb(one, "run", rel, ["S0"], tmp=tmp_path)
    root = _copy_inputs(src, tmp_path / "root")
    tmp = tmp_path / "tmp"
    peaks = {"plan": _rss_kb(root, "plan", rel, ["S0"], parts=3, out=root)}
    n = postings.phase_counts(root, rel, TV)
    for phase in ("explode", "family"):
        for k in range(n[phase]):
            peaks[f"{phase}-{k}"] = _rss_kb(root, phase, rel, k, tmp=tmp, out=root)
    for q in range(postings.phase_counts(root, rel, TV)["sort"]):
        peaks[f"sort-{q}"] = _rss_kb(root, "sort", rel, q, tmp=tmp, out=root)
    peaks["merge"] = _rss_kb(root, "merge", rel, tmp=tmp, out=root)
    print(f"one process {whole} KB; parts {peaks}")
    assert all(v <= whole for v in peaks.values()), (whole, peaks)
    assert _postings_files(root, rel) == _postings_files(one, rel)


# --- estimates ---------------------------------------------------------------------------------------------------


def test_part_estimates_at_1_1_tbp_are_under_240_cpu_min():
    """The plan's estimate at ~1.1 Tbp: the one-process step is over the 300 CPU-minute budget (AGENTS §7.2), the
    parts it is cut into are each under 80% of it (240), and their sum covers the one-process estimate."""
    whole = postings.cpu_min(SLOTS_1_1_TBP)
    assert whole > 300
    p = postings.parts_for(SLOTS_1_1_TBP, 300)
    est = postings.part_estimates(SLOTS_1_1_TBP, p)
    every = [*est["explode"], *est["family"], *est["sort"], est["merge"], est["plan"]]
    assert p > 1 and max(every) < 240, (p, est)
    assert sum(every) >= whole
    # within the target, a release cuts into no parts (today's one-process step)
    assert postings.parts_for(1_000_000, 300) == 1


# --- build-stage: run-step parts, kill and lost scratch ---------------------------------------------------------


def _profile(base: Path) -> profile.Profile:
    data = {"max_threads_day": 4, "max_threads_night": 6, "mem_scope": "4G",
            "tmp": str(base / "tmp"), "durable": str(base / "durable"), "bulk": str(base / "bulk"),
            "nice_monolithic": 19, "nice_fanout": 15, "day_start_hour": 8, "day_end_hour": 20,
            "cpu_min_per_process": 300, "small_file_floor_bytes": 1000}
    base.mkdir(parents=True, exist_ok=True)
    (base / "profile.yaml").write_text(yaml.safe_dump(data))
    return profile.load(base / "profile.yaml")


class _Driver:
    """`build-stage`'s postings step in parts with real run-steps; `fail` names steps that exit 1 once."""

    def __init__(self, base: Path, root: Path, parts: int = 3):
        self.prof, self.root = _profile(base / "prof"), root
        dummy = base / "dummy.json"
        dummy.write_text("{}")
        self.b = bs.Build(root=root, stage="S0", release=REL, stages=("S0",), genomes=dummy, objects=dummy,
                          tmp=base / "scratch", postings_parts=parts)
        self.step = next(s for s in bs.steps(self.prof, self.b) if s.name == "postings")
        self.fail: set[str] = set()
        self.ran: list[str] = []
        self.hooks: list[str] = []

    def run(self, prof, root, stage, step, cmd, *, threads, **kw) -> int:
        self.ran.append(step)
        if step in self.fail:
            self.fail.discard(step)
            return 1
        return runstep.run_step(prof, root, stage, step, cmd, threads=threads, clock=lambda: NOON_MONDAY,
                                load=lambda: 0.0, **kw)

    def one(self, step: bs.Step) -> int | None:
        code = self.run(self.prof, self.root, step.run_stage, step.name,
                        [sys.executable, "-m", step.module, *step.argv], threads=1)
        return None if code == 0 else code

    def __call__(self) -> int | None:
        self.ran.clear()
        return bs._postings_in_parts(self.prof, self.b, self.root, self.step, self.one, self.hooks.append, 1, 1,
                                     self.run, lambda threads: 64)


def test_build_stage_parts_resume_only_what_is_lost(micro_root, tmp_path):
    src, ref, _ = micro_root
    # a part killed (exit 1, nothing published) and another part's scratch lost meanwhile
    d = _Driver(tmp_path / "a", _copy_inputs(src, tmp_path / "a" / "root"))
    d.fail = {"postings.family-00001"}
    assert d() == 1
    assert "postings.family-00002" not in d.ran
    work = postings.work_dir(bs.scratch_of(d.prof, d.b), d.root, REL, TV)
    shutil.rmtree(work / "explode-00000")
    d.hooks.clear()
    assert d() is None
    ran = [n for n in d.ran if n != "postings.plan"]  # the plan step is passed over by run-step itself
    assert not any(n.startswith("postings.explode") for n in ran)  # passed over: their records exist
    assert ran[:2] == ["postings.family-00001", "postings.family-00002"]
    assert [h for h in d.hooks if h.endswith(".redo")] == ["after:postings.explode-00000.redo"]
    assert _postings_files(d.root) == _postings_files(ref)
    rec = json.loads((d.root / "runs" / f"stage={REL}" / "postings.json").read_text())
    assert {o["path"] for o in rec["outputs"]} == {f"{POST}/release={REL}/tape_version={TV}/{p}"
                                                   for p in _postings_files(ref)}
    assert not work.exists()
    # the merge killed, then a sort part's scratch lost: only that part is made again
    e = _Driver(tmp_path / "b", _copy_inputs(src, tmp_path / "b" / "root"))
    e.fail = {"postings"}
    assert e() == 1
    work = postings.work_dir(bs.scratch_of(e.prof, e.b), e.root, REL, TV)
    sorts = sorted(p.name for p in work.glob("sort-*"))
    assert sorts
    shutil.rmtree(work / sorts[-1])
    e.hooks.clear()
    assert e() is None
    assert e.ran == ["postings.plan", "postings"]
    assert [h for h in e.hooks if h.endswith(".redo")] == [f"after:postings.{sorts[-1]}.redo"]
    assert _postings_files(e.root) == _postings_files(ref)


# --- train_est ---------------------------------------------------------------------------------------------------


def _te():
    if str(POD_DIR) not in sys.path:
        sys.path.insert(0, str(POD_DIR))
    return __import__("train_est")


def test_train_est_judges_parts_and_merge_against_their_records(tmp_path):
    rel = "r26.12.9"
    root = tmp_path / "root"
    runs = root / "runs" / f"stage={rel}"
    runs.mkdir(parents=True)
    plans = root / "l3" / "postings_plan" / f"release={rel}" / "tape_version=t-abc"
    plans.mkdir(parents=True)
    (plans / "plan.json").write_text(json.dumps({"cpu_min_estimate": {"plan": 0.5, "merge": 30.0}}))
    measured = {"postings.plan": 0.2, "postings.explode-00000": 40.0, "postings.family-00000": 70.0,
                "postings.sort-00000": 25.0, "postings": 31.0}
    est_of = {"explode-00000": 50.0, "family-00000": 50.0, "sort-00000": 26.0}
    for name, e in est_of.items():
        (plans / f"{name}.json").write_text(json.dumps({"cpu_min_estimate": e}))
    for step, cpu in measured.items():
        (runs / f"{step}.json").write_text(json.dumps({"step": step, "cpu_min": cpu, "wall_s": 1.0}))
    est = tmp_path / "before.json"
    est.write_text(json.dumps({"projection": {"factors": {}, "steps": {"postings": 500.0}}}))
    out = _te().check_rates(root, rel, est, out_path=tmp_path / "rates.json")
    rows = {r["step"]: r for r in json.loads((tmp_path / "rates.json").read_text())["rows"]}
    assert out["no_estimate_n"] == 0 and set(rows) == set(measured)
    want = {"postings.plan": 0.5, "postings": 30.0, **{f"postings.{k}": v for k, v in est_of.items()}}
    assert {s: r["estimate"] for s, r in rows.items()} == want  # the merge: the plan's 30, not the earlier 500
    assert all(r["basis"].startswith("postings plan") for r in rows.values())
    assert rows["postings.family-00000"]["ratio"] == 1.4
    assert [r["step"] for r in out["recorded_over_20pct"]] == ["postings.family-00000"]
    assert out["under_20pct"] == [] and out["exit_code"] == 0
