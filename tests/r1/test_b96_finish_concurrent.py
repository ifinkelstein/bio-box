"""Ring R1: the two levels' finishes at the same time where the profile says so (card B-96, DEC-117; DEC-77 (4)).

DEC-77 (4) runs `cluster.finish.nr90` and then `cluster.finish.nr50` (each in buckets when it has more than one, card
B-78b) so that NR90's intermediates are freed before NR50's finish on the pod's scratch. With the profile's
`cluster_finish_concurrent` (true on `oci_bm_opt3` only, DEC-117) both levels' sequences run at once, each in its own
order, their threads together within the allowance; an input both read (`db`, `db_h`, `prot.parquet`) goes only with
the work directory, after both are recorded; a stop in either level resumes only what is unpublished, and a lost
output is made again whatever the other level's state.

The steps are run by card B-78b's stand-in world (`tests/r2/test_b78b_finish_parts.py`, loaded by path): run-step is
stood in for, so these tests need no MMseqs2 and run on GitHub Actions. The stand-in records the threads in flight of
every finish step (the steps run whole through `one`, the parts through the part runner) and can make the two levels'
steps meet (a barrier) or wait for a point of the other level (a gate), so the interleavings tested are fixed. The
byte identity of the published files with MMseqs2 is `tests/r2/test_b96_finish_concurrent.py`.
"""

from __future__ import annotations

import dataclasses
import importlib.util
import threading
from pathlib import Path

import pytest
import yaml

from biobox import profile, runstep
from biobox import stage as bs
from biobox.l2 import cluster

pytestmark = pytest.mark.covers("B-96", "DEC-117", "DEC-77", "B-78b")

REPO = Path(__file__).resolve().parents[2]
OCI = REPO / "profiles" / "oci_bm_opt3.yaml"
POD = REPO / "profiles" / "wilkcomp02.yaml"
WAIT_S = 20.0  # the most a stand-in step waits for a point of the other level (a timeout, not a sleep)
LINGER_S = 0.3  # how long a level's first step stays in flight to let a step of the other level start beside it


def _by_path(name: str, rel: str):
    spec = importlib.util.spec_from_file_location(name, REPO / "tests" / rel)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


b78b = _by_path("b78b_for_b96", "r2/test_b78b_finish_parts.py")
REL = b78b.REL
Killed = b78b.Killed


def _level(name: str) -> str | None:
    m = cluster._FINISH_NAME.fullmatch(name)
    return None if m is None else m["level"]


class World(b78b.World):
    """B-78b's world with the key `concurrent` (and B-91's `key`), build-stage's `--threads` `threads`, `allowance`
    from `allow()`, `jobs` parts at once. It records each finish step's threads in flight (`live`, `peak`), whether
    steps of both levels were ever in flight together (`both`), the threads `one` gave each step (`given`), the hook's
    points (`points`), and the redo launches (`launched`). `meet`: steps that wait for each other (a barrier of two);
    `gates`: a step waits for a hook point before it starts; `linger`: a step stays in flight up to `LINGER_S` for a
    step of the other level to start; `fail`: a step that exits with this code (once) without publishing."""

    def __init__(self, tmp_path: Path, buckets: int, *, concurrent: bool, allowance: int = 16, threads: int = 1,
                 key: int | None = None, jobs: int = 1, meet=(), gates=None, linger=(), fail=None):
        super().__init__(tmp_path, buckets)
        self.prof = dataclasses.replace(self.prof, cluster_finish_concurrent=concurrent, cluster_serial_threads=key)
        self.b = dataclasses.replace(self.b, threads=threads)
        self.allowance, self.jobs = allowance, jobs
        self.lock = threading.Lock()
        self.live: dict[str, int] = {}
        self.peak, self.both = 0, False
        self.other_live = threading.Event()
        self.given: dict[str, int | None] = {}
        self.points: list[str] = []
        self.events: dict[str, threading.Event] = {}
        self.launched: list[str] = []
        self.meet_names = set(meet)
        self.meet = threading.Barrier(2, timeout=WAIT_S) if meet else None
        self.gates = dict(gates or {})
        self.linger = set(linger)
        self.fail = dict(fail or {})

    def _event(self, point: str) -> threading.Event:
        with self.lock:
            return self.events.setdefault(point, threading.Event())

    def _enter(self, name: str, t: int) -> None:
        with self.lock:
            self.live[name] = t
            self.peak = max(self.peak, sum(self.live.values()))
            if len({_level(n) for n in self.live}) == 2:
                self.both = True
            if len(self.live) > 1:
                self.other_live.set()

    def _leave(self, name: str) -> None:
        with self.lock:
            del self.live[name]

    def _wrap(self, name: str, t: int, fn):
        if _level(name) is None or self._run_record(name).exists():
            return fn()
        if name in self.gates:
            assert self._event(self.gates[name]).wait(WAIT_S), f"{name} waited for {self.gates[name]}"
        self._enter(name, t)
        try:
            if name in self.fail:
                return self.fail.pop(name)
            if name in self.meet_names:
                self.meet.wait()
            if name in self.linger:
                self.other_live.wait(LINGER_S)
            return fn()
        finally:
            self._leave(name)

    def one(self, step, **kw):
        t = kw.get("threads")
        if not self._run_record(step.name).exists():
            self.given[step.name] = t
        return self._wrap(step.name, self.b.threads if t is None else t, lambda: super(World, self).one(step, **kw))

    def run(self, prof, root, stage, step, cmd, *, threads):
        return self._wrap(step, threads, lambda: super(World, self).run(prof, root, stage, step, cmd, threads=threads))

    def redo(self, prof, root, stage, step, cmd, *, threads):  # `bs._rescan_process` of `_redo_lost_cluster`
        self.launched.append(step)
        name = step.removesuffix(".redo")
        if not (name in cluster.FINISH_LEVEL_STEPS and self.buckets > 1):  # a gather writes nothing: its parts' files
            self.fake_outputs(name)
        return 0

    def go(self, hook=None):
        def h(point: str) -> None:
            with self.lock:
                self.points.append(point)
            try:
                if hook is not None:
                    hook(point)
            finally:  # a gate opens once the point's hook has run (or raised: the process dies there)
                self._event(point).set()

        return bs._cluster_in_parts(self.prof, self.b, self.root, self.one, h, self.jobs, 1, self.run,
                                    lambda t: self.allowance)

    def records(self) -> dict[str, bytes]:
        d = self.root / cluster.plan_dir(REL)
        return {p.name: p.read_bytes() for p in sorted(d.glob("*.json"))}


def _finish(executed: list[str]) -> list[str]:
    return [n for n in executed if _level(n) is not None or n == cluster.FINAL_STEP]


def _first(level: str, buckets: int) -> str:
    return cluster.finish_steps(level, buckets)[0]


def _check_orders(world: World, buckets: int) -> None:
    """Each level's steps ran once each, in the level's own order (`finish_steps`, parts one at a time), and the
    final `cluster` after both levels."""
    got = _finish(world.executed)
    for level in cluster.LEVELS:
        assert [n for n in got if _level(n) == level] == cluster.finish_steps(level, buckets), level
    assert got[-1] == cluster.FINAL_STEP and got.count(cluster.FINAL_STEP) == 1


# --- the key ------------------------------------------------------------------------------------------------------------


def test_b96_the_key_is_true_on_oci_only():
    assert profile.load(OCI).cluster_finish_concurrent is True
    assert profile.load(POD).cluster_finish_concurrent is False
    for p in sorted((REPO / "profiles").glob("*.yaml")):
        if p != OCI:
            assert profile.load(p).cluster_finish_concurrent is False, p
    assert dataclasses.fields(profile.Profile)[-1].name == "cluster_finish_concurrent"


@pytest.mark.parametrize("bad", [1, "yes", None])
def test_b96_the_key_is_a_bool(tmp_path, bad):
    data = yaml.safe_load(POD.read_text())
    p = tmp_path / "p.yaml"
    p.write_text(yaml.safe_dump({**data, "cluster_finish_concurrent": bad}))
    with pytest.raises(ValueError, match="cluster_finish_concurrent"):
        profile.load(p)


# --- without the key: DEC-77 (4)'s order -------------------------------------------------------------------------------


@pytest.mark.parametrize("buckets", [1, 3])
def test_b96_without_the_key_nr50_starts_after_nr90_is_published(tmp_path, buckets):
    w = World(tmp_path, buckets, concurrent=False, linger=[_first("nr90", buckets), _first("nr50", buckets)])
    assert w.go() is None
    _check_orders(w, buckets)
    got = _finish(w.executed)
    assert max(got.index(n) for n in cluster.finish_steps("nr90", buckets)) < got.index(_first("nr50", buckets))
    assert not w.both


# --- with the key: both at once ----------------------------------------------------------------------------------------


@pytest.mark.parametrize("buckets", [1, 3])
def test_b96_with_the_key_both_levels_finish_at_once_each_in_its_order(tmp_path, buckets):
    """The first step of each level waits for the other's (a barrier: it times out if they do not run at once); each
    level's sequence keeps its order; `cluster` runs after both; the steps, their threads (the argv's and those given
    to run-step), the scratch before the tables and every record are those of the sequential order."""
    ref = World(tmp_path / "ref", buckets, concurrent=False)
    assert ref.go() is None
    w = World(tmp_path / "got", buckets, concurrent=True, meet=[_first(lv, buckets) for lv in cluster.LEVELS])
    assert w.go() is None
    assert w.both
    _check_orders(w, buckets)
    assert sorted(w.executed) == sorted(ref.executed)
    assert w.threads == ref.threads and w.via == ref.via and w.given == ref.given
    assert sorted(w.final) == sorted(ref.final)
    assert w.records() == ref.records()
    assert not w.w.exists()


@pytest.mark.parametrize("buckets", [1, 3])
def test_b96_with_the_key_the_threads_of_each_step_are_the_sequential_ones(tmp_path, buckets):
    """With B-91's key (36) and `--threads 2` at an allowance of 72: every step's `--threads` and run-step threads
    are the sequential order's (the levels' last steps 36, the tsv and aln steps `--threads`, the parts 1)."""
    ref = World(tmp_path / "ref", buckets, concurrent=False, threads=2, key=36, allowance=72, jobs=2)
    assert ref.go() is None
    w = World(tmp_path / "got", buckets, concurrent=True, threads=2, key=36, allowance=72, jobs=2,
              meet=[_first(lv, buckets) for lv in cluster.LEVELS])
    assert w.go() is None
    assert w.both
    assert w.threads == ref.threads and w.given == ref.given
    assert {w.given[f] for f in cluster.FINISH_LEVEL_STEPS} == {36}


@pytest.mark.parametrize("buckets,allowance,jobs", [(1, 1, 1), (3, 1, 1), (3, 2, 2), (3, 3, 2)])
def test_b96_the_two_levels_share_the_allowance(tmp_path, monkeypatch, buckets, allowance, jobs):
    """Every finish step at one thread (`--threads 1`): the threads in flight of both levels together never pass the
    allowance; a step that would is held (`hold:` to the hook) and runs when the other level's step ends. Each level's
    first step stays in flight a moment for a step of the other level to start beside it (`linger`)."""
    monkeypatch.setattr(bs, "RECHECK_S", 0.01)
    lingering = [*(_first(lv, buckets) for lv in cluster.LEVELS),
                 *(cluster.finish_part_step(lv, "reps", 0) for lv in cluster.LEVELS if buckets > 1)]
    w = World(tmp_path, buckets, concurrent=True, allowance=allowance, jobs=jobs, linger=lingering)
    assert w.go() is None
    if jobs == 1:
        _check_orders(w, buckets)
    assert 0 < w.peak <= allowance, (w.peak, allowance)
    if allowance == 1:
        assert any(p.startswith("hold:cluster.finish.") for p in w.points), w.points
    else:
        assert w.both


# --- an input both levels read ------------------------------------------------------------------------------------------


@pytest.mark.parametrize("mode", ["hybrid-b1", "cascade", "hybrid-a", "linclust"])
@pytest.mark.parametrize("buckets", [1, 2, 3])
def test_b96_no_prune_removes_what_the_other_levels_finish_reads(mode, buckets):
    """A level's finish prunes only its own intermediates (`_prune_spec`): never `db`, `db_h`, `prot.parquet`, the
    other level's clustering, alignment or `finish/<other>/`; and no prune of any step removes the inputs both read."""
    shared = {"db", "db_h", "prot.parquet"}
    for level in cluster.LEVELS:
        other = next(x for x in cluster.LEVELS if x != level)
        theirs = set(cluster._finish_level_inputs(other))
        ms, steps, targets = cluster._prune_spec(cluster.finish_step(level), mode, buckets)
        assert not any(s.startswith(f"cluster.finish.{other}") or s == f"cluster.{other}.members" for s in steps)
        for _, rel in targets:
            assert rel not in theirs and not rel.startswith(f"finish/{other}"), (level, rel)
    for name in [c.name for c in cluster.calls(mode)] + list(cluster.FINISH_LEVEL_STEPS):
        spec = cluster._prune_spec(name, mode, buckets)
        assert spec is None or not {rel for _, rel in spec[2]} & shared, name


@pytest.mark.parametrize("first", ["nr90", "nr50"])
def test_b96_the_inputs_both_levels_read_stay_until_both_are_recorded(tmp_path, first):
    """One level finished (published and pruned) while the other is between its phases: `db`, `db_h`, `prot.parquet`
    and the other level's own inputs are in scratch; they go only with the work directory, after `cluster`."""
    later = next(x for x in cluster.LEVELS if x != first)
    seen = {}

    def look(point: str) -> None:
        if point == f"after:{cluster.finish_step(first)}":
            w = world.w
            seen["files"] = {p for p in ("db", "db_h", "prot.parquet", f"aln_{later}", cluster._LEVEL_CLU[later])
                             if any(w.glob(p))}
            seen["later"] = [n for n in world.executed if _level(n) == later]
            seen["pruned"] = not (w / f"finish/{first}/in").exists()

    world = World(tmp_path, 3, concurrent=True,  # `first` gathers once `later`'s phase 1 is done; `later` waits
                  gates={cluster.finish_step(first): f"after:{cluster.finish_part_step(later, 'reps', 2)}",
                         cluster.finish_part_step(later, "tables", 0): f"after:{cluster.finish_step(first)}"})
    assert world.go(look) is None
    assert seen["files"] == {"db", "db_h", "prot.parquet", f"aln_{later}", cluster._LEVEL_CLU[later]}
    assert seen["pruned"]
    assert cluster.finish_tsv_step(later) in seen["later"] and cluster.finish_step(later) not in seen["later"]
    assert {"db", "db_h", "prot.parquet"} <= set(world.final)
    assert not world.w.exists()


# --- a stop, a failure, a lost output ----------------------------------------------------------------------------------


KILLS = ["cluster.finish.nr90.tsv", "cluster.finish.nr50.aln", "cluster.finish.nr90.reps.part-00001",
         "cluster.finish.nr50.tables.part-00000", "cluster.finish.nr90", "cluster.finish.nr50"]


@pytest.mark.parametrize("kill_after", KILLS)
def test_b96_a_stop_in_either_level_resumes_only_the_unpublished_steps(tmp_path, kill_after):
    """The process dies after a step of one level (an exception from the hook) while the other level runs: nothing is
    lost, and the next call (the key still set) runs only the steps without a record; the scratch before the tables
    and the records are the sequential order's."""
    ref = World(tmp_path / "ref", 3, concurrent=False)
    assert ref.go() is None
    world = World(tmp_path / "got", 3, concurrent=True)

    def kill(point: str) -> None:
        if point == f"after:{kill_after}":
            raise Killed(point)

    with pytest.raises(Killed):
        world.go(kill)
    before = set(world.executed)
    assert kill_after in before and cluster.FINAL_STEP not in before
    assert cluster.lost(world.root, REL, world.scratch) == []
    world.executed.clear()
    assert world.go() is None
    assert not before & set(world.executed), "a published step ran again"
    assert before | set(world.executed) == set(ref.executed)
    assert sorted(world.final) == sorted(ref.final)
    assert world.records() == ref.records()


@pytest.mark.parametrize("bad", ["cluster.finish.nr50.aln", "cluster.finish.nr90.reps.part-00001",
                                 "cluster.finish.nr50"])
def test_b96_a_failed_step_in_one_level_stops_the_clustering_and_resumes(tmp_path, bad):
    """A step of one level exits 1: the call returns 1 (the failure, not the other level's stop), `cluster` does not
    run, and the next call runs only the steps without a record."""
    ref = World(tmp_path / "ref", 3, concurrent=False)
    assert ref.go() is None
    world = World(tmp_path / "got", 3, concurrent=True, fail={bad: 1})
    assert world.go() == 1
    assert bad not in world.executed and cluster.FINAL_STEP not in world.executed
    before = set(world.executed)
    world.executed.clear()
    assert world.go() is None
    assert not before & set(world.executed)
    assert before | set(world.executed) == set(ref.executed)
    assert world.records() == ref.records()


def test_b96_a_stop_file_stops_both_levels(tmp_path):
    """`STOP` appears while both levels run: the call returns 75 and `cluster` does not run; without it the next call
    finishes."""
    world = World(tmp_path, 3, concurrent=True)

    def stop(point: str) -> None:
        if point == "after:cluster.finish.nr90.aln":
            (world.root / "STOP").write_text("")

    assert world.go(stop) == runstep.EXIT_STOP
    assert cluster.FINAL_STEP not in world.executed
    (world.root / "STOP").unlink()
    assert world.go() is None
    assert world.final is not None


def _published_output(world: World, level: str) -> tuple[str, str]:
    """A published finish step of `level` and one of its outputs that is in scratch (the level's first such step in
    its order; a level already pruned keeps only its last step's files, which are its parts')."""
    k = world.buckets
    for name in cluster.finish_steps(level, k):
        rec = cluster.read_record(world.root, REL, name)
        if rec is None:
            continue
        here = [rel for rel in sorted(rec["outputs"]) if (world.w / rel).is_file()]
        if here:
            return name, here[0]
    raise AssertionError(f"no published step of {level} with an output in scratch")


@pytest.mark.parametrize("case", ["nr90-done-nr50-killed", "nr50-done-nr90-killed", "both-mid"])
@pytest.mark.parametrize("lose", ["same", "other"])
def test_b96_a_lost_output_is_made_again_whatever_the_other_levels_state(tmp_path, monkeypatch, case, lose):
    """A stop in one level with the other level finished (published and pruned) or between steps; then an output of a
    published step of either level is lost from scratch. The next call makes again exactly what `lost()` names (the
    redo launcher, `_rescan_process`, records each), in step order, each of one level, then finishes; the scratch
    before the tables and every record are the sequential order's."""
    ref = World(tmp_path / "ref", 3, concurrent=False)
    assert ref.go() is None
    if case == "nr90-done-nr50-killed":
        killed, gates = "nr50", {"cluster.finish.nr50.tsv": "after:cluster.finish.nr90"}
        kill_after = "cluster.finish.nr50.reps.part-00001"
    elif case == "nr50-done-nr90-killed":
        killed, gates = "nr90", {"cluster.finish.nr90.tsv": "after:cluster.finish.nr50"}
        kill_after = "cluster.finish.nr90.tables.part-00000"
    else:
        killed, gates = "nr50", {"cluster.finish.nr50.aln": "after:cluster.finish.nr90.reps.part-00000",
                                 "cluster.finish.nr90.reps.part-00001": "after:cluster.finish.nr50.aln"}
        kill_after = "cluster.finish.nr50.aln"
    world = World(tmp_path / "got", 3, concurrent=True, gates=gates)

    def kill(point: str) -> None:
        if point == f"after:{kill_after}":
            raise Killed(point)

    with pytest.raises(Killed):
        world.go(kill)
    level = killed if lose == "same" else next(x for x in cluster.LEVELS if x != killed)
    name, rel = _published_output(world, level)
    (world.w / rel).unlink()
    names = cluster.lost(world.root, REL, world.scratch)
    assert name in names and all(_level(n) == level or n == f"cluster.{level}.members" for n in names), names
    monkeypatch.setattr(bs, "_rescan_process", world.redo)
    world.executed.clear()
    assert world.go() is None
    assert world.launched == [f"{n}.redo" for n in names]
    assert sorted(world.final) == sorted(ref.final)
    assert world.records() == ref.records()
