"""Ring R1: the clustering steps that run alone take the profile's `cluster_serial_threads` (card B-91).

Clustering in parts (`biobox.stage._cluster_in_parts`) runs most steps one at a time: each call run whole or its
join, the one-process DEC-29 calls, the `.cut` steps, each level's finish (whole or its gather) and the final
`cluster`. Before card B-91 each got `--threads`; with the profile's `cluster_serial_threads` set (OCI: 36, its
physical cores) such a step gets `max(--threads, min(key, the allowance now))`, `kmermatcher` capped at
`KMERMATCHER_THREAD_KNEE` so its estimate is unchanged. Parts keep their threads; a profile without the key (the
pod's) gives every step `--threads`, as before.

The steps are run by R-02's stand-in world (`tests/r1/test_r02_cluster_prune_crash.py`, loaded by path): run-step is
stood in for, so the tests that need no MMseqs2 run on GitHub Actions. With MMseqs2, the real steps cluster R-02's
synthetic proteins at `--threads 2` (the oracle) and with the serial steps at `8`: every table and every
`cluster_plan` record must be byte-identical (AGENTS §4.3).

Item 4 (A-15): the build-stage command line does not change, and a train launched before the card resumes through
`release_train.sh` with `PROFILE=$WORK/profile.yaml` (its first launch's copy, without the key).

Card B-91b (DEC-29, DEC-115): a `prefilter` call, run whole (one process, DEC-29's included) or as the join of its
parts, keeps `--threads` whatever the key says (its memory rises with threads); every other step keeps B-91's rule.
"""

from __future__ import annotations

import dataclasses
import hashlib
import importlib.util
import json
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from biobox import profile
from biobox import stage as bs
from biobox.l2 import cluster

pytestmark = pytest.mark.covers("B-91", "DEC-29", "DEC-64")

REPO = Path(__file__).resolve().parents[2]
OCI = REPO / "profiles" / "oci_bm_opt3.yaml"
POD = REPO / "profiles" / "wilkcomp02.yaml"
NEED_MMSEQS = pytest.mark.skipif(shutil.which("mmseqs") is None, reason="mmseqs not on PATH")


def _by_path(name: str, file: str):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(file))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


r02 = _by_path("r02_for_b91", "test_r02_cluster_prune_crash.py")
REL = r02.REL


def _threads_of(argv) -> int:
    return int(argv[list(argv).index("--threads") + 1])


class World(r02.World):
    """R-02's world, recording each step's `--threads` and the threads build-stage gives its run-step. `threads` is
    build-stage's `--threads`, `key` the profile's `cluster_serial_threads` (None: the pod's profile), `allowance`
    what `allow()` returns, `split` a call cut into two parts."""

    def __init__(self, tmp_path, mode="hybrid-b1", *, threads=2, key=None, allowance=72, split=None, real=False,
                 proteins=None, prof=POD, dec29=None):
        super().__init__(tmp_path, mode, real=real, proteins=proteins)
        base = dataclasses.replace(profile.load(prof), tmp=str(tmp_path / "prof"))
        self.prof = base if key is None else dataclasses.replace(base, cluster_serial_threads=key)
        self.b = dataclasses.replace(self.b, threads=threads)
        self.allowance, self.split, self.dec29 = allowance, split, dec29
        self.seen: dict[str, tuple[int, int | None]] = {}  # step: (its --threads, the threads given to run-step)
        self.parts: dict[str, int] = {}  # part step: the threads given to its run-step
        self.reasons: dict[str, str] = {}  # step: the budget_reason given to its run-step

    def one(self, step, **kw):
        if step.argv is not None and "--threads" in step.argv and not bs._record(self.root, step).exists():
            self.seen[step.name] = (_threads_of(step.argv), kw.get("threads"))
            if "budget_reason" in kw:
                self.reasons[step.name] = kw["budget_reason"]
        kw.pop("threads", None)
        if self.real and not bs._record(self.root, step).exists():
            rec = bs._record(self.root, step)
            self.executed.append(step.name)
            t = _threads_of(step.argv) if "--threads" in step.argv else 1
            if step.name == cluster.PLAN_STEP:
                cluster.plan(self.root, REL, r02.V, ["S0"], self.scratch, parts=1, mode=self.mode)
            elif step.name == cluster.FINAL_STEP:
                self.final = r02._snapshot(self.w, skip_logs=True)
                cluster.finish(self.root, REL, self.scratch, t)
            else:
                cluster.step(self.root, REL, step.name, self.scratch, t)
            rec.parent.mkdir(parents=True, exist_ok=True)
            rec.write_text(json.dumps({"exit_code": 0, "stage": REL, "step": step.name}))
            return None
        return super().one(step, **kw)

    def fake_step(self, name):
        if self.split is not None and name == f"{self.split}.cut":  # as R-02's cut record, in two parts
            plan_sha = hashlib.sha256(cluster._record_raw(self.root, REL, cluster.PLAN_STEP)).hexdigest()
            doc = {"format": cluster.PLAN_FORMAT, "release": REL, "step": name, "plan_sha256": plan_sha,
                   "module": self.by[self.split].module,
                   "parts": [{"first": k, "last": k, "keys": 1, "units": 1, "cpu_min": 0.0} for k in range(2)]}
            cluster._write_record(self.root, self.root, REL, name, doc)
            return
        if self.dec29 is not None and name == f"{self.dec29}.cut":  # card B-45's cut of a call no parts fit
            plan_sha = hashlib.sha256(cluster._record_raw(self.root, REL, cluster.PLAN_STEP)).hexdigest()
            doc = {"format": cluster.PLAN_FORMAT, "release": REL, "step": name, "plan_sha256": plan_sha,
                   "module": self.by[self.dec29].module,
                   "parts": [{"first": 0, "last": 0, "keys": 1, "units": 1, "cpu_min": 1000.0}],
                   "one_process": {"decision": cluster.DEC29, "cpu_min": 1000.0, "cpu_min_max": 20000, "why": "test"}}
            cluster._write_record(self.root, self.root, REL, name, doc)
            return
        super().fake_step(name)

    def part_run(self, prof, root, stage, step, cmd, *, threads):
        assert _threads_of(cmd) == threads
        self.parts[step] = threads
        rec = Path(root) / "runs" / f"stage={stage}" / f"{step}.json"
        rec.parent.mkdir(parents=True, exist_ok=True)
        rec.write_text(json.dumps({"exit_code": 0, "stage": stage, "step": step}))
        return 0

    def go(self, hook=None):
        return bs._cluster_in_parts(self.prof, self.b, self.root, self.one, hook, 2, 3, self.part_run,
                                    lambda t: self.allowance)


def _serial(world: World) -> dict[str, tuple[int, int | None]]:
    return {k: v for k, v in world.seen.items() if ".part-" not in k}


def _prefilters(mode: str) -> set[str]:
    """The `prefilter` calls of `mode` (card B-91b: run whole or as their join, they keep `--threads`)."""
    return {c.name for c in cluster.calls(mode) if c.module == "prefilter"}


def _keyed(world: World) -> dict[str, tuple[int, int | None]]:
    """The steps that run alone and take the key (card B-91): all but the prefilter calls (card B-91b)."""
    return {k: v for k, v in _serial(world).items() if k not in _prefilters(world.mode)}


# --- the key ----------------------------------------------------------------------------------------------------------


def test_b91_the_key_is_36_on_oci_and_unset_on_the_pod():
    assert profile.load(OCI).cluster_serial_threads == 36
    assert profile.load(POD).cluster_serial_threads is None
    for bad in (0, -1, True):
        with pytest.raises(ValueError, match="cluster_serial_threads"):
            dataclasses.replace(profile.load(POD), cluster_serial_threads=bad)


# --- which steps get it, without MMseqs2 --------------------------------------------------------------------------------


@pytest.mark.parametrize("mode", ["hybrid-b1", "cascade"])
def test_b91_without_the_key_every_step_gets_threads_as_before(tmp_path, mode):
    """The pod's profile: every clustering step's `--threads` is build-stage's `--threads`, and build-stage gives its
    run-step no other count (None: `--threads`), parts their C, whatever the allowance."""
    w = World(tmp_path, mode, threads=2, allowance=72,
              split=f"cluster.{'nr90' if mode == 'cascade' else 'nr50'}.11.prefilter")
    assert w.go() is None
    assert w.seen and all(v == (2, None) for v in _serial(w).values()), _serial(w)
    assert w.parts and set(w.parts.values()) == {3}


@pytest.mark.parametrize("mode", ["hybrid-b1", "cascade"])
def test_b91_steps_that_run_alone_get_the_key_up_to_the_allowance(tmp_path, mode):
    """With the key: every step that runs alone gets min(key, allowance), at least `--threads`, the same in its
    `--threads` (MMseqs2's) and in its run-step's threads (the run record's `threads`); kmermatcher at most 32; parts
    keep their C."""
    split = f"cluster.{'nr90' if mode == 'cascade' else 'nr50'}.11.prefilter"
    w = World(tmp_path / "a", mode, threads=2, key=40, allowance=72, split=split)
    assert w.go() is None
    serial = _serial(w)
    names = {c.name for c in cluster.calls(mode)}
    want_alone = (names | {f"{c.name}.cut" for c in cluster.calls(mode) if c.split}
                  | set(cluster.FINISH_LEVEL_STEPS) | {cluster.FINAL_STEP})
    assert set(serial) == want_alone
    for name, (argv_t, given) in _keyed(w).items():
        want = 32 if name.endswith(".kmermatcher") else 40
        assert (argv_t, given) == (want, want), name
    assert w.parts and set(w.parts.values()) == {3}  # the split call's parts: C, as before

    low = World(tmp_path / "b", mode, threads=2, key=40, allowance=5)
    assert low.go() is None
    assert set(_keyed(low).values()) == {(5, 5)}

    none = World(tmp_path / "c", mode, threads=2, key=40, allowance=1)  # below --threads: --threads, held as before
    assert none.go() is None
    assert set(_keyed(none).values()) == {(2, 2)}

    small = World(tmp_path / "d", mode, threads=18, key=8, allowance=72)  # a key below --threads never lowers it
    assert small.go() is None
    assert set(_keyed(small).values()) == {(18, 18)}
    for world, n in ((w, 2), (low, 2), (none, 2), (small, 18)):  # card B-91b: the prefilter calls keep --threads
        assert {_serial(world)[p] for p in _prefilters(mode)} == {(n, None)}


def test_b91_a_published_step_takes_no_reading(tmp_path):
    """A resume after a kill: the steps with a run record are passed over without reading the allowance; each step
    still to run reads it once, as it starts."""
    w = World(tmp_path, "hybrid-b1", threads=2, key=36, allowance=72)
    readings: list[int] = []

    def allow(t: int) -> int:
        readings.append(t)
        return 72

    def stop(point: str) -> None:
        if point == "after:cluster.merge":
            raise r02.Killed(point)

    with pytest.raises(r02.Killed):
        bs._cluster_in_parts(w.prof, w.b, w.root, w.one, stop, 2, 3, w.part_run, allow)
    first = dict(w.seen)
    pre = _prefilters(w.mode)  # card B-91b: a prefilter call keeps --threads and takes no reading
    # the plan (no --threads) takes none
    assert "cluster.merge" in first and len(readings) == len(set(first) - pre)
    readings.clear()
    w.seen.clear()
    assert bs._cluster_in_parts(w.prof, w.b, w.root, w.one, None, 2, 3, w.part_run, allow) is None
    assert w.seen and not set(w.seen) & set(first)
    assert len(readings) == len(set(w.seen) - pre)


def test_b91_the_kmermatcher_estimate_is_unchanged_on_oci(tmp_path):
    """DEC-64's guard: kmermatcher's estimate at the threads the OCI profile gives it equals its estimate at the
    train's 18 (flat up to KMERMATCHER_THREAD_KNEE); the other estimates take no thread count."""
    prof = profile.load(OCI)
    b = bs.Build(root=tmp_path, stage="S0", genomes=tmp_path / "g", objects=tmp_path / "o", release=REL, threads=18)
    t = bs.cluster_serial_threads(prof, b, "cluster.nr90.00.kmermatcher", 72)
    assert t == cluster.KMERMATCHER_THREAD_KNEE
    assert cluster.kmermatcher_cpu_min(412_000_000, threads=t) == cluster.kmermatcher_cpu_min(412_000_000, threads=18)
    assert bs.cluster_serial_threads(prof, b, "cluster.nr50.11.prefilter", 72) == 18  # card B-91b: --threads
    assert bs.cluster_serial_threads(prof, b, "cluster.nr50.11.prefilter", 20) == 18
    assert bs.cluster_serial_threads(profile.load(POD), b, "cluster.nr50.11.prefilter", 72) == 18


# --- card B-91b: the prefilter calls keep --threads ----------------------------------------------------------------------


@pytest.mark.covers("B-91b", "DEC-29", "DEC-115")
def test_b91b_a_prefilter_call_keeps_threads_with_the_key(tmp_path):
    """On OCI's profile (the key 36): every prefilter call gets `--threads` (18) whatever the allowance, and asks for
    no other count; its `.cut` (createindex), a kmermatcher and a `clust` keep B-91's rule."""
    prof = profile.load(OCI)
    assert prof.cluster_serial_threads == 36
    b = bs.Build(root=tmp_path, stage="S0", genomes=tmp_path / "g", objects=tmp_path / "o", release=REL, threads=18)
    names = set().union(*(_prefilters(m) for m in ("hybrid-b1", "cascade")))
    assert "cluster.nr50.11.prefilter" in names and "cluster.nr90.11.prefilter" in names
    for name in sorted(names):
        assert bs.cluster_serial_want(prof, name) is None, name
        for allowance in (72, 36, 20, 1):
            assert bs.cluster_serial_threads(prof, b, name, allowance) == 18, (name, allowance)
    assert bs.cluster_serial_threads(prof, b, "cluster.nr50.11.prefilter.cut", 72) == 36
    assert bs.cluster_serial_threads(prof, b, "cluster.nr90.00.kmermatcher", 72) == 32
    clust = sorted(c.name for c in cluster.calls("hybrid-b1") if c.module == "clust")
    assert clust and all(bs.cluster_serial_threads(prof, b, n, 72) == 36 for n in clust)


def _split_prefilter(mode: str) -> str:
    """The first prefilter call of `mode` that is cut (a per-query call: it may run in parts, or as one DEC-29 part)."""
    return next(c.name for c in cluster.calls(mode) if c.module == "prefilter" and c.split)


@pytest.mark.covers("B-91b", "DEC-29", "DEC-115")
@pytest.mark.parametrize("mode", ["hybrid-b1", "cascade"])
@pytest.mark.parametrize("how", ["whole", "join", "dec29"])
def test_b91b_in_parts_a_prefilter_call_whole_or_its_join_gets_threads(tmp_path, mode, how):
    """Clustering in parts with the key 36, `--threads 18`, allowance 72: each prefilter call, run whole, as the join
    of two parts, or as one DEC-29 process, gets `--threads` 18 in its argv and no other count for its run-step (None:
    `--threads`, as before card B-91); a kmermatcher gets 32 and a `clust` 36; the parts keep C."""
    p = _split_prefilter(mode)
    w = World(tmp_path, mode, threads=18, key=36, allowance=72, split=p if how == "join" else None,
              dec29=p if how == "dec29" else None)
    assert w.go() is None
    serial = _serial(w)
    assert {serial[q] for q in _prefilters(mode)} == {(18, None)}, serial
    assert serial[f"{p}.cut"] == (36, 36)
    kmer = [k for k in serial if k.endswith(".kmermatcher")]
    clust = [k for k in serial if k.endswith(".clust")]
    assert kmer and {serial[k] for k in kmer} == {(32, 32)}
    assert clust and {serial[k] for k in clust} == {(36, 36)}
    if how == "join":
        assert w.parts and set(w.parts.values()) == {3}
    if how == "dec29":
        assert w.reasons.get(p) == bs.DEC29_EXEMPT


def test_b91_the_build_stage_steps_do_not_depend_on_the_key(tmp_path):
    """The threads are decided inside build-stage: `steps()` (every step's argv, the cluster step's included) is the
    same with the key set and unset, and build-stage takes no option for it."""
    b = bs.Build(root=tmp_path, stage="S0", genomes=tmp_path / "g", objects=tmp_path / "o", release=REL,
                 stages=("S0",), threads=18, scan_jobs=4, scan_cpus=18, cluster_method="hybrid-b1")
    pod = profile.load(POD)
    assert bs.steps(pod, b) == bs.steps(dataclasses.replace(pod, cluster_serial_threads=36), b)
    src = (REPO / "src" / "biobox" / "cli.py").read_text()
    assert "serial" not in src


# --- item 4: a train launched before the card resumes ------------------------------------------------------------------


def test_b91_a_train_launched_before_the_card_resumes_with_its_profile_copy(tmp_path):
    """A train launched on OCI before this card (its `$WORK/profile.yaml` made from `oci_bm_opt3.yaml` without the
    key) is refused on resume with `PROFILE=` the new profile (the copy would differ; `release_train.sh` unchanged),
    and resumes with `PROFILE=$WORK/profile.yaml`: the copy is byte-identical, the key unset, and the build-stage
    command is the first launch's."""
    a27 = _by_path("a27_for_b91", "test_a27_hybrid_train.py")
    drv, capture, root, work, env = a27._make_stub_train_world(tmp_path, plan_cluster_method="hybrid-b1")
    pod = Path(env["ROOT"]).parents[1]
    new = OCI.read_text().replace("/tmp/if2453", str(pod))
    assert re.search(r"^cluster_serial_threads: 36$", new, re.M)
    old = re.sub(r"(?ms)\n^# Card B-91.*?^cluster_serial_threads: 36\n", "", new)  # the profile before the card
    assert "cluster_serial_threads" not in old and old != new
    tree = Path(env["TREE"])
    (tree / "profiles" / "oci_bm_opt3.yaml").write_text(new)

    (work / "before").mkdir(parents=True)
    (work / "estimate").mkdir()
    (work / "logs").mkdir()
    (work / "run" / "c46-train-rel-1").mkdir(parents=True)
    (work / "plan.json").write_text(Path(env["FAKE_PLAN"]).read_text())
    (work / "before" / "listing.tsv").write_text("manifests/release=r26.11.3.json\t3\t1.0\n")
    (work / "before" / "verify-r26.11.3.log").write_text("release r26.11.3: verified, manifest hash abc123\n")
    (work / "estimate" / "before.json").write_text("{}\n")
    copy = "\n".join(f"tmp: {work}/tmp" if ln.startswith("tmp:") else
                     f"backfill_root: {work}/tmp/backfill/root" if ln.startswith("backfill_root:") else ln
                     for ln in old.splitlines()) + "\n"
    (work / "profile.yaml").write_text(copy)
    assert profile.load(work / "profile.yaml").cluster_serial_threads is None
    (root / "runs" / "stage=r26.11.4").mkdir(parents=True)
    (root / "runs" / "stage=r26.11.4" / "cluster.plan.json").write_text('{"step":"cluster.plan"}\n')
    first = (f"build-stage --profile {work}/profile.yaml --root {root} --stage P1 --release r26.11.4 --stages S1,P1 "
             f"--depth called --genomes g.json --objects o.json --threads 18 --scan-jobs 4 --scan-cpus 18 "
             f"--cluster-method hybrid-b1")
    (work / "driver.log").write_text(f"2026-12-10 06:00:00 CST launch c46-train-rel-1: {first}\n")

    refused = subprocess.run(["bash", str(drv), "--dry-run", "--no-live-cpu"],
                             env={**env, "PROFILE": str(tree / "profiles" / "oci_bm_opt3.yaml")},
                             capture_output=True, text=True, timeout=60)
    assert "would differ from the first launch's" in refused.stdout + refused.stderr, refused.stdout + refused.stderr

    through = {**env, "PROFILE": str(work / "profile.yaml")}
    dry = subprocess.run(["bash", str(drv), "--dry-run", "--no-live-cpu"], env=through, capture_output=True,
                         text=True, timeout=60)
    assert dry.returncode == 0, dry.stdout + dry.stderr
    assert "Action: resume r26.11.4" in dry.stdout and "the same as the first launch's" in dry.stdout, dry.stdout
    got = subprocess.run(["bash", str(drv), "run", "--no-live-cpu"], env=through, capture_output=True, text=True,
                         timeout=60)
    assert got.returncode == 0, got.stdout + got.stderr
    assert (work / "profile.yaml").read_text() == copy
    launched = [ln.split("cmd=", 1)[1] for ln in capture.read_text().splitlines() if "cmd=build-stage " in ln]
    assert launched == [first], launched


# --- with MMseqs2: the files do not depend on the serial steps' threads -------------------------------------------------


@pytest.fixture(scope="module")
def proteins(tmp_path_factory):
    return r02._synth_root(tmp_path_factory.mktemp("b91-proteins") / "root")


@NEED_MMSEQS
@pytest.mark.parametrize("mode", ["hybrid-b1", "cascade"])
def test_b91_mmseqs_serial_steps_at_8_threads_give_the_files_of_2(tmp_path, proteins, mode):
    """The oracle: the clustering in parts at `--threads 2`, the pod's profile. Then the serial steps at 8 (the key 8,
    `--threads 2`): every table and every `cluster_plan` record byte-identical."""
    ref = World(tmp_path / "ref", mode, threads=2, real=True, proteins=proteins)
    assert ref.go() is None
    assert set(_serial(ref).values()) == {(2, None)}
    got = World(tmp_path / "got", mode, threads=2, key=8, allowance=72, real=True, proteins=proteins)
    assert got.go() is None
    keyed = {c.name for c in cluster.calls(mode)} - _prefilters(mode)
    assert {k for k, v in _serial(got).items() if v == (8, 8)} >= keyed
    assert {_serial(got)[p] for p in _prefilters(mode)} == {(2, None)}  # card B-91b: the prefilter calls at --threads
    want = r02._tables(ref.root)
    assert want and r02._tables(got.root) == want
    assert got.records() and got.records() == ref.records()
