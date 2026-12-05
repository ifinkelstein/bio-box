"""Ring R1: card A-42 (DEC-103) — the release train takes its thread and job counts from the host profile and the live
allowance, the build's cluster parts follow the allowance at each launch, and the scratch guard comes from free space.

(a) `release_train.sh` runs against the stubs of card A-25's world (`tests/r1/test_c46_release_train.py`), with the
real host profiles: `T = CPUS = min(18, min(day cap, night cap))` from the profile only; `--scan-jobs` only when `J` is
set (build-stage then takes `J` from the allowance, `stage.scan_slots`); `Q` (the unit's CPU quota) the larger cap;
pack jobs and example threads the live allowance, else the hour's cap; a resume takes unset `T`/`J`/`CPUS` from its
first launch's line in `driver.log`; explicit values win.
(b) `stage._cluster_in_parts` with its run-step stood in for: a runner holds each part until as many run at once as
the allowance admits (or a timeout), and records the most it saw, so a `J` fixed at the build's start shows fewer.
(c) With `SCRATCH_MAX_GB` unset the guard limit is free `/tmp` plus the scratch present less `TMP_MIN_GB` (a sparse
file stands for the scratch present); an explicit value wins.
"""
from __future__ import annotations

import dataclasses
import importlib.util
import re
import shutil
import subprocess
import threading
from pathlib import Path
from types import SimpleNamespace

import pytest

from biobox import profile
from biobox import stage as bs
from biobox.l2 import cluster

# card A-25's world, loaded by path: `tests` is not a package on `uv run pytest`'s path (Actions).
_spec = importlib.util.spec_from_file_location("c46_train_for_a42", Path(__file__).with_name("test_c46_release_train.py"))
_c46 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_c46)
_a25_make_train_world = _c46._a25_make_train_world

pytestmark = pytest.mark.covers("A-42", "C-46", "C-28", "A-25", "C-12")  # ring R1 by its directory

REPO = Path(__file__).resolve().parents[2]
WILK = REPO / "profiles" / "wilkcomp02.yaml"
OCI = REPO / "profiles" / "oci_bm_opt3.yaml"
TUE_DAY, TUE_NIGHT = "2026-11-24T14:00:00", "2026-11-24T22:00:00"


def _world(tmp_path: Path, real_profile: Path, live_allowance: str | None = None):
    """Card A-25's stub world with the real host profile (its `tmp:` pointed into the world)."""
    drv, capture, work, env = _a25_make_train_world(tmp_path, live_allowance=live_allowance)
    prof = Path(env["TREE"]) / "profiles" / "wilkcomp02.yaml"  # the train's default PROFILE
    host_tmp = re.search(r"(?m)^tmp:\s*(\S+)", prof.read_text())[1]
    prof.write_text(re.sub(r"(?m)^tmp:.*$", f"tmp: {host_tmp}", real_profile.read_text()))
    for k in ("T", "J", "CPUS", "Q", "SCRATCH_MAX_GB"):
        env.pop(k, None)
    return drv, capture, work, env, prof


def _run(drv: Path, env: dict, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["bash", str(drv), *args], env=env, capture_output=True, text=True, timeout=120)


def _lines(capture: Path) -> tuple[str, str, str]:
    lines = capture.read_text().splitlines()
    bs_line = next(ln for ln in lines if "cmd=build-stage " in ln)
    pack_line = next(ln for ln in lines if "cmd=pack build " in ln)
    ex_line = next(ln for ln in lines if ln.startswith("release_examples "))
    return bs_line, pack_line, ex_line


def _flag(line: str, flag: str) -> int | None:
    m = re.search(rf" {re.escape(flag)} ([0-9]+)", line)
    return None if m is None else int(m[1])


# --- (a) the defaults from the profile -----------------------------------------------------------------------


@pytest.mark.parametrize("real,now,cap,hi", [
    (OCI, TUE_DAY, 72, 72),
    (OCI, TUE_NIGHT, 72, 72),
    (WILK, TUE_DAY, 40, 56),
    (WILK, TUE_NIGHT, 56, 56),
])
def test_a42_defaults_come_from_the_profile(tmp_path, real, now, cap, hi):
    drv, capture, _, env, _ = _world(tmp_path, real)
    env["BIOBOX_TRAIN_NOW"] = now
    got = _run(drv, env, "run", "--no-live-cpu")
    assert got.returncode == 0, got.stdout + got.stderr
    bs_line, pack_line, ex_line = _lines(capture)
    prof = profile.load(real)
    t = min(18, prof.max_threads_day, prof.max_threads_night)
    assert _flag(bs_line, "--threads") == t and _flag(bs_line, "--scan-cpus") == t, bs_line
    assert " --scan-jobs " not in bs_line, bs_line  # J: build-stage's, from the allowance (stage.scan_slots)
    assert f" threads={hi} " in bs_line, bs_line  # Q: the unit's CPU quota is the larger cap
    jobs, cpus = bs.scan_slots(bs.Build(root=Path("/r"), stage="S", genomes=Path("g"), objects=Path("o"),
                                        threads=t, scan_cpus=t), cap)
    assert cpus == t and jobs * cpus <= cap and (jobs + 1) * cpus > cap  # e.g. OCI: J = 4, T = 18, 72 threads
    assert f" threads={cap} " in pack_line and f"--jobs {cap}" in pack_line, pack_line  # the hour's cap, not 16/24
    assert f"THREADS={cap} " in ex_line, ex_line


@pytest.mark.parametrize("real,now,live,expected", [
    (WILK, TUE_NIGHT, "30", 30),  # 56 at night less 26 of ours elsewhere
    (WILK, TUE_DAY, "12", 12),
    (OCI, TUE_DAY, "50", 50),
])
def test_a42_pack_and_example_threads_follow_the_live_allowance(tmp_path, real, now, live, expected):
    drv, capture, _, env, _ = _world(tmp_path, real, live_allowance=live)
    env["BIOBOX_TRAIN_NOW"] = now
    got = _run(drv, env, "run")
    assert got.returncode == 0, got.stdout + got.stderr
    _, pack_line, ex_line = _lines(capture)
    assert f" threads={expected} " in pack_line and f"--jobs {expected}" in pack_line, pack_line
    assert f"THREADS={expected} " in ex_line, ex_line


def test_a42_explicit_values_win(tmp_path):
    drv, capture, _, env, _ = _world(tmp_path, OCI)
    env.update({"BIOBOX_TRAIN_NOW": TUE_NIGHT, "T": "8", "J": "3", "CPUS": "6", "Q": "24", "PACK_JOBS": "5",
                "EX_THREADS": "7"})
    got = _run(drv, env, "run", "--no-live-cpu")
    assert got.returncode == 0, got.stdout + got.stderr
    bs_line, pack_line, ex_line = _lines(capture)
    assert "--threads 8 --scan-jobs 3 --scan-cpus 6" in bs_line and " threads=24 " in bs_line, bs_line
    assert " threads=5 " in pack_line and "--jobs 5" in pack_line, pack_line
    assert "THREADS=7 " in ex_line, ex_line


def _resume_world(tmp_path: Path, real: Path, first_threads: str):
    """A $WORK whose launch of r26.11.2 left it unfinished, launched with `first_threads` (card A-15's resume)."""
    drv, capture, work, env, prof = _world(tmp_path, real)
    root = Path(env["ROOT"])
    for d in ("before", "estimate", "logs", "run/c46-train-rel-1"):
        (work / d).mkdir(parents=True, exist_ok=True)
    (work / "plan.json").write_text(Path(env["FAKE_PLAN"]).read_text())
    (work / "before" / "listing.tsv").write_text("manifests/release=r26.11.1.json\t3\t1.0\n")
    (work / "before" / "verify-r26.11.1.log").write_text("release r26.11.1: verified, manifest hash abc123\n")
    (work / "estimate" / "before.json").write_text("{}\n")
    (work / "profile.yaml").write_text(re.sub(r"(?m)^tmp:.*$", f"tmp: {work}/tmp", prof.read_text()))
    (root / "runs" / "stage=r26.11.2").mkdir(parents=True, exist_ok=True)
    (root / "runs" / "stage=r26.11.2" / "cluster.plan.json").write_text('{"step":"cluster.plan"}\n')
    first = (f"build-stage --profile {work}/profile.yaml --root {root} --stage P1 --release r26.11.2 --stages S1,P1 "
             f"--depth called --genomes g.json --objects o.json {first_threads}")
    (work / "driver.log").write_text(f"2026-11-24 22:00:00 CST launch c46-train-rel-1: {first}\n")
    return drv, capture, env, first


@pytest.mark.parametrize("real,now,first_threads", [
    (OCI, TUE_DAY, "--threads 18 --scan-jobs 2 --scan-cpus 18"),  # launched before A-42: its J is kept
    (WILK, TUE_DAY, "--threads 18 --scan-cpus 18"),  # launched at night after A-42, resumed by day: no J added
    (OCI, TUE_NIGHT, "--threads 12 --scan-jobs 6 --scan-cpus 12"),
])
def test_a42_a_resume_takes_unset_counts_from_its_first_launch(tmp_path, real, now, first_threads):
    drv, capture, env, first = _resume_world(tmp_path, real, first_threads)
    env["BIOBOX_TRAIN_NOW"] = now
    dry = _run(drv, env, "--dry-run", "--no-live-cpu")
    assert dry.returncode == 0 and "the same as the first launch's" in dry.stdout, dry.stdout + dry.stderr
    got = _run(drv, env, "run", "--no-live-cpu")
    assert got.returncode == 0, got.stdout + got.stderr
    bs_lines = [ln for ln in capture.read_text().splitlines() if "cmd=build-stage " in ln]
    assert len(bs_lines) == 1 and bs_lines[0].endswith(first_threads), bs_lines


# --- (c) the scratch guard from free space ---------------------------------------------------------------------


def _guard_line(work: Path) -> str:
    lines = [ln for ln in (work / "driver.log").read_text().splitlines() if "scratch guard: " in ln]
    assert len(lines) == 1, lines
    return lines[0]


def test_a42_unset_scratch_max_is_free_tmp_plus_scratch_less_tmp_min(tmp_path):
    drv, _, work, env, _ = _world(tmp_path, WILK)
    env.update({"BIOBOX_TRAIN_NOW": TUE_NIGHT, "TMP_MIN_GB": "7"})
    big = work / "tmp" / "scratch" / "biobox-cluster" / "left.bin"  # scratch a stopped build left (sparse)
    big.parent.mkdir(parents=True)
    with open(big, "wb") as f:
        f.truncate(50 * 10**9)
    free0 = shutil.disk_usage("/tmp").free / 1e9
    got = _run(drv, env, "run", "--no-live-cpu")
    assert got.returncode == 0, got.stdout + got.stderr
    line = _guard_line(work)
    m = re.search(r"SCRATCH_MAX_GB=([0-9]+) \(unset: free /tmp ([0-9.]+) GB \+ scratch ([0-9.]+) GB present "
                  r"- TMP_MIN_GB 7\)", line)
    assert m, line
    limit, free, scratch = int(m[1]), float(m[2]), float(m[3])
    assert scratch == pytest.approx(50.0, abs=0.1), line
    assert abs(free - free0) < 50, (line, free0)  # /tmp is shared: its free space moves a little meanwhile
    assert abs(limit - (free + scratch - 7)) <= 1, line


def test_a42_explicit_scratch_max_wins(tmp_path):
    drv, _, work, env, _ = _world(tmp_path, WILK)
    env.update({"BIOBOX_TRAIN_NOW": TUE_NIGHT, "SCRATCH_MAX_GB": "500"})
    got = _run(drv, env, "run", "--no-live-cpu")
    assert got.returncode == 0, got.stdout + got.stderr
    assert "SCRATCH_MAX_GB=500 (set)" in _guard_line(work)


def test_a42_the_guard_is_given_the_limit():
    src = (REPO / "scripts" / "stress" / "build_stage_pod" / "release_train.sh").read_text()
    assert "SCRATCH_MAX_GB=${SCRATCH_MAX_GB:-}" in src
    assert '--scratch-max-gb "$SCRATCH_MAX_GB"' in src


# --- (b) cluster parts follow the allowance at each launch --------------------------------------------------------

REL = "rA42"
PARTS = 6


class _Gate:
    """A part runner: each part waits until as many of its phase run at once as `target(threads)` (or as are left
    in the phase), with a timeout, so a runner given fewer at once shows it in `most` rather than by timing."""

    def __init__(self, target):
        self.cv = threading.Condition()
        self.target = target
        self.now: dict[str, int] = {}
        self.done: dict[str, int] = {}
        self.most: dict[str, int] = {}

    def __call__(self, prof, root, stage, name, cmd, threads):
        phase = name.rsplit(".part-", 1)[0]
        with self.cv:
            self.now[phase] = self.now.get(phase, 0) + 1
            self.most[phase] = max(self.most.get(phase, 0), self.now[phase])
            self.cv.notify_all()
            want = min(self.target(threads), PARTS - self.done.get(phase, 0))
            self.cv.wait_for(lambda: self.now[phase] >= want, timeout=5)
            self.now[phase] -= 1
            self.done[phase] = self.done.get(phase, 0) + 1
            self.cv.notify_all()
        return 0


def _cluster_world(tmp_path: Path, monkeypatch, scan_jobs: int | None):
    prof = dataclasses.replace(profile.load(WILK), tmp=str(tmp_path / "prof"))
    root = (tmp_path / "root").resolve()
    root.mkdir()
    b = bs.Build(root=root, stage="S0", genomes=tmp_path / "g.json", objects=tmp_path / "o.json", release=REL,
                 stages=("S0",), tmp=tmp_path / "scratch", threads=2, scan_jobs=scan_jobs, scan_cpus=2,
                 cluster_parts=PARTS)
    call = SimpleNamespace(name="cluster.c1", split=True, shares_index=False)
    monkeypatch.setattr(cluster, "calls", lambda mode: [call])
    monkeypatch.setattr(cluster, "read_record",
                        lambda root, rel, name, out=None: {"parts": [{}] * PARTS} if name.endswith(".cut") else None)
    monkeypatch.setattr(cluster, "finish_k", lambda root, rel, level, out=None: PARTS)
    monkeypatch.setattr(cluster, "clean_parts", lambda *a, **k: None)
    monkeypatch.setattr(cluster, "clean_consumed", lambda *a, **k: [])
    monkeypatch.setattr(cluster, "work_dir", lambda *a, **k: tmp_path / "w")
    ones: list[str] = []

    def one(step, **kw):
        ones.append(step.name)
        return None

    return prof, root, b, one, ones


@pytest.mark.parametrize("allowance,scan_jobs,parts_at_once,finish_at_once", [
    # the B-78b finish parts keep their bound, J x C of the build's start (2 x 2 = 4), within the allowance
    (12, None, 6, 4),  # J unset: the call's parts as many as the allowance admits at each launch (12 // 2)
    (4, None, 2, 4),   # never above the allowance
    (12, 2, 2, 4),     # J set: it wins
])
def test_a42_cluster_parts_follow_the_allowance_at_each_launch(tmp_path, monkeypatch, allowance, scan_jobs,
                                                              parts_at_once, finish_at_once):
    prof, root, b, one, ones = _cluster_world(tmp_path, monkeypatch, scan_jobs)
    gate = _Gate(lambda threads: parts_at_once if threads == 2 else finish_at_once)
    # the build started under an allowance of 4 (J = 4 // 2 = 2); the allowance at each launch is `allowance`
    code = bs._cluster_in_parts(prof, b, root, one, None, 2, 2, gate, lambda t: allowance)
    assert code is None
    assert gate.most["cluster.c1"] == parts_at_once, gate.most
    finish = {k: v for k, v in gate.most.items() if k.startswith("cluster.finish.")}
    assert len(finish) == len(cluster.LEVELS_IN_ORDER) * len(cluster.FINISH_PHASES), gate.most
    assert set(finish.values()) == {finish_at_once}, gate.most
    assert ones[-1] == cluster.FINAL_STEP


def test_a42_cluster_parts_rise_when_the_allowance_rises(tmp_path, monkeypatch):
    """The allowance rises after the first parts end (night opens): later launches use it, not the start's J."""
    prof, root, b, one, _ = _cluster_world(tmp_path, monkeypatch, None)
    ended = {"n": 0}
    seen: list[int] = []
    cv = threading.Condition()
    running = {"n": 0}

    def run(prof_, root_, stage, name, cmd, threads):
        with cv:
            running["n"] += 1
            if name.startswith("cluster.c1."):
                seen.append(running["n"])
            cv.notify_all()
            cv.wait_for(lambda: running["n"] >= (2 if ended["n"] < 2 else min(4, PARTS - ended["n"])), timeout=5)
            running["n"] -= 1
            ended["n"] += 1 if name.startswith("cluster.c1.") else 0
            cv.notify_all()
        return 0

    def allow(threads):
        return 4 if ended["n"] < 2 else 8  # 2 parts of 2 threads, then 4

    assert bs._cluster_in_parts(prof, b, root, one, None, 2, 2, run, allow) is None
    assert max(seen) == 4, seen
