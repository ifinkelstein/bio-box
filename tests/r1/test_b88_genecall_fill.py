"""Card B-88: gene calling fills the host. A stage over `SHARD_MARGIN` of the budget is cut into as many batches as run
at once (J), not only into the fewest that fit the margin, never below a floor that keeps a batch's own process cost
(`genecall.PROCESS_S`) under 5% of it; a plan already published is resumed as it is (card B-50).

J is the configured `--scan-jobs` (else 1: the plan as before), never the allowance of the hour, so that the plan, and
the plan record it publishes, are the same on an idle host and a busy one.

The world is card B-48's (`tests/r2/test_b48_genecall_batches.py`): S0 stored first, S1 the stage gene-called, its
rates raised in this process (where build-stage makes the plan) so that S1 is over the margin. Oracles, independent of
the code under test: the one-process call (`genecall.run`) for the gene-call files; the plan of card B-48 at the margin
(`genecall.plan(..., batch_cpu_min=SHARD_MARGIN x budget)`, the plan every build made before this card) and the root a
build of that plan writes, for every other file; the cut of card B-48 at a given count (`genecall.plan(..., batches=N)`)
for the plan record of a filled build.
"""

from __future__ import annotations

import json
import sys
import threading
from pathlib import Path

import pytest
import yaml

from biobox import profile, runstep
from biobox import stage as bs
from biobox.l0seq import ingest
from biobox.l0seq.inputs import write_genome_input
from biobox.l1 import genecall

sys.path.insert(0, str(Path(__file__).parents[1] / "r2"))
import test_b48_genecall_batches as b48  # noqa: E402

pytestmark = pytest.mark.covers("B-88", "B-48", "B-50")

LARGEST = 0.4  # S1's largest genome as a share of the margin: over the margin in one process, 9 batches each under it
J = 9  # r26.12.2's wave on oci_bm_opt3: SCAN_JOBS=9 (scripts/oci/r26122_pipeline.sh)
PLAN = "l1/genecall_plan/stage=S1/plan.json"
RUNS = "runs/stage=S1"


# --- J and the floor, from the stated parameters ------------------------------------------------------------------------


def _build(**kw) -> bs.Build:
    return bs.Build(root=Path("/r"), stage="S", genomes=Path("g.json"), objects=Path("o.json"), **kw)


def test_b88_j_is_the_configured_scan_jobs_never_the_allowance():
    """J is `--scan-jobs` when given, else 1 (the plan of card B-48, unchanged); at least 1. The function takes no
    clock and no CPU reading: the allowance of the hour cannot reach it."""
    assert bs.genecall_jobs(_build(threads=72, scan_jobs=9, scan_cpus=8)) == 9  # r26.12.2's wave
    assert bs.genecall_jobs(_build(threads=72, scan_jobs=3, scan_cpus=8)) == 3
    assert bs.genecall_jobs(_build(threads=72, scan_cpus=8)) == 1  # no --scan-jobs: as before
    assert bs.genecall_jobs(_build(threads=6, scan_cpus=4)) == 1  # the pod's stage_driver.sh defaults
    assert bs.genecall_jobs(_build()) == 1


def test_b88_the_floor_keeps_a_batch_own_cost_at_most_5_percent_and_the_count_is_j_when_the_estimate_allows():
    """The floor is PROCESS_S / 0.05 (derived: 15 s / 0.05 = 300 CPU-s = 5.0 CPU-minutes). The batches to fill J:
    J when the estimate over J is at least the floor and at least J genomes are called; else fewer, never 0."""
    floor = bs.genecall_batch_floor_cpu_min()
    assert floor == pytest.approx(genecall.PROCESS_S / 0.05 / 60) == pytest.approx(5.0)
    assert genecall.PROCESS_S / (floor * 60) <= 0.05 + 1e-12
    assert bs.genecall_fill(625.0, 9, 10_000) == 9  # RMD1's estimate (card B-88) at SCAN_JOBS=9
    assert bs.genecall_fill(625.0, 1, 10_000) == 1
    assert bs.genecall_fill(250.0, 72, 10_000) == 50  # 250 / 50 = 5.0, the floor; 51 batches would be under it
    assert 250.0 / bs.genecall_fill(250.0, 72, 10_000) >= floor
    assert bs.genecall_fill(625.0, 9, 4) == 4  # no more batches than genomes called
    assert bs.genecall_fill(3.0, 9, 10) == 1


# --- build-stage on card B-48's world ------------------------------------------------------------------------------------


def profile_at(base: Path, threads: int) -> profile.Profile:
    """card B-48's test profile (`test_builders_out.profile_at`) with `threads` at every hour, so that J x C fits."""
    data = {"max_threads_day": threads, "max_threads_night": threads, "mem_scope": "4G",
            "tmp": str(base / "tmp"), "durable": str(base / "durable"), "bulk": str(base / "bulk"),
            "nice_monolithic": 19, "nice_fanout": 15, "day_start_hour": 8, "day_end_hour": 20,
            "cpu_min_per_process": b48.BUDGET, "small_file_floor_bytes": 1000}
    base.mkdir(parents=True, exist_ok=True)
    (base / "profile.yaml").write_text(yaml.safe_dump(data))
    return profile.load(base / "profile.yaml")


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    """The inputs of S0 and S1, and the one-process call of S1 (card B-48's oracle) into `one`; and the margin plan of
    S1 at the raised rates (card B-48's plan, the oracle of a build that does not fill)."""
    d = tmp_path_factory.mktemp("b88w")
    w = {"d": d, "inputs": b48.write_inputs(d / "in")}
    root = d / "root"
    for s in ("S0", "S1"):
        write_genome_input(root, s, b48.genome_inputs(s))
        ingest(b48.source_objects(d / "in", s), root, s)
    (d / "scratch").mkdir()
    w["root"] = root
    genecall.run(root, "S1", seq_stages=b48.SEQ_STAGES, out=d / "one", tmp=d / "scratch")
    w["one"] = b48.tree(d / "one")
    with pytest.MonkeyPatch.context() as m:
        b48.scale_rates(m, b48.rate_factor(LARGEST))
        w["margin"] = genecall.plan(root, "S1", seq_stages=b48.SEQ_STAGES, batch_cpu_min=bs.SHARD_MARGIN * b48.BUDGET,
                                    tmp=d / "scratch")
        w["nine"] = genecall.plan(root, "S1", seq_stages=b48.SEQ_STAGES, batch_cpu_min=bs.SHARD_MARGIN * b48.BUDGET,
                                  batches=J, tmp=d / "scratch")
    return w


def build(world, base: Path, *, jobs: int | None, hook, threads: int = 1, scan_cpus: int = 1,
          root: Path | None = None) -> tuple[Path, int | None, list[str]]:
    """S0 ingested into `base/root` (or `root` as it is), then S1 built by build-stage at the raised rates with
    `--scan-jobs jobs` (None: not given) and `--threads threads`, stopped by `hook` (raising `b48.Killed`) or by
    `STOP`; its batches run one at a time whatever J is (a lock in the runner: a guest on the pod). Returns the root,
    build-stage's code (None: stopped by the hook) and the batch steps launched."""
    root = base / "root" if root is None else root
    if not (root / "l0seq").exists():
        b48.s0_root(world, root)
    prof = profile_at(base / "prof", max(threads, (jobs or 1) * scan_cpus))
    g, o = world["inputs"]["S1"]
    b = bs.Build(root=root, stage="S1", release=b48.REL, stages=("S0", "S1"), genomes=g, objects=o, threads=threads,
                 tmp=base / "scratch", scan_jobs=jobs, scan_cpus=scan_cpus)
    lock, names = threading.Lock(), []

    def batch_run(prof_, root_, stage, step, cmd, *, threads):
        with lock:
            names.append(step)
            return bs._batch_process(prof_, root_, stage, step, cmd, threads=threads)

    with pytest.MonkeyPatch.context() as m:
        b48.scale_rates(m, b48.rate_factor(LARGEST))
        code = b48.build(prof, b, hook, batch_run=batch_run)
    return root, code, names


def stop_after_plan():
    def hook(point: str) -> None:
        if point == "after:genecall.plan":
            raise b48.Killed(point)
    return hook


def test_b88_the_fixture_is_over_the_margin_and_its_margin_plan_has_fewer_than_9_batches(world):
    """The premise: S1 at the raised rates is over the margin in one process, its plan at the margin fits in fewer than
    J batches, and its estimate allows J (the estimate over J above the floor, at least J genomes called), and the cut
    into J (card B-48's cut at a given count) fits the margin."""
    m, nine = world["margin"], world["nine"]
    margin = bs.SHARD_MARGIN * b48.BUDGET
    assert m["estimate_cpu_min"] > margin
    assert 2 <= len(m["batches"]) < J
    assert m["estimate_cpu_min"] / J >= bs.genecall_batch_floor_cpu_min()
    assert m["genomes"] - m["genomes_not_called"] >= J
    assert len(nine["batches"]) == J and max(x["estimate_cpu_min"] for x in nine["batches"]) <= margin


def test_b88_a_build_with_9_jobs_plans_9_batches(world, tmp_path):
    """build-stage with `--scan-jobs 9` publishes card B-48's cut of S1 into 9 batches (the plan record, byte for byte
    the plan `genecall.plan(..., batches=9)` gives at the margin), each under the margin."""
    root, code, names = build(world, tmp_path, jobs=J, hook=stop_after_plan())
    assert code is None and names == []
    got = json.loads((root / PLAN).read_text())
    assert len(got["batches"]) >= J
    assert got == world["nine"]
    assert max(x["estimate_cpu_min"] for x in got["batches"]) <= bs.SHARD_MARGIN * b48.BUDGET


def test_b88_without_scan_jobs_the_plan_is_the_margin_plan_as_before(world, tmp_path):
    """No `--scan-jobs` (the pod's stage_driver.sh defaults: T=6, CPUS=4, SCAN_JOBS unset), even with 9 threads at 1
    each: the plan record is card B-48's margin plan, unchanged."""
    root, code, _ = build(world, tmp_path, jobs=None, threads=J, scan_cpus=1, hook=stop_after_plan())
    assert code is None and json.loads((root / PLAN).read_text()) == world["margin"]


@pytest.fixture(scope="module")
def margin_build(world, tmp_path_factory):
    """S1 built in batches by the margin plan (J = 1, as before this card), stopped after gene calling."""
    base = tmp_path_factory.mktemp("b88m")
    root, code, names = build(world, base, jobs=1, hook=b48.stop_after_genecall())
    assert code is None and len(names) == len(world["margin"]["batches"])
    return root


def test_b88_nine_batches_merge_to_the_one_process_files_and_the_margin_plan_root(world, margin_build, tmp_path):
    """Built with J = 9: 9 batch steps, each with a run record; the gene-call files are the one-process call's, and
    every file of the root but `runs/` and the plan records is the margin plan's build's, byte for byte."""
    root, code, names = build(world, tmp_path, jobs=J, hook=b48.stop_after_genecall())
    assert code is None
    assert sorted(names) == [f"genecall.batch-{j:05d}" for j in range(J)]
    assert sorted(p.name for p in (root / RUNS).iterdir()) == sorted(
        ["genecall.json", "genecall.plan.json", "ingest.json", "inputs.json", *(f"{x}.json" for x in names)])
    assert b48.genecall_files(b48.tree(root)) == world["one"]
    assert b48.data_files(b48.tree(root)) == b48.data_files(b48.tree(margin_build))
    assert b48.genecall_files(b48.tree(margin_build)) == world["one"]


def test_b88_a_published_plan_is_resumed_as_it_is_and_never_cut_again(world, margin_build, tmp_path):
    """A build with J = 1 publishes the margin plan and stops (STOP) after its first batch; the next call with J = 9
    resumes that plan (card B-50): the plan record's bytes are unchanged, batch 0 is not run again, the other batches of
    the margin plan run, and the root is the margin plan's build's."""
    def stop(point: str) -> None:
        if point == "after:genecall.batch-00000":
            (tmp_path / "root" / "STOP").write_text("")
        b48.stop_after_genecall()(point)

    root, code, first = build(world, tmp_path, jobs=1, hook=stop)
    assert code == runstep.EXIT_STOP and first == ["genecall.batch-00000"]
    published = (root / PLAN).read_bytes()
    assert json.loads(published) == world["margin"]
    (root / "STOP").unlink()
    root, code, again = build(world, tmp_path, jobs=J, hook=b48.stop_after_genecall(), root=root)
    assert code is None
    assert (root / PLAN).read_bytes() == published
    n = len(world["margin"]["batches"])
    assert sorted(again) == [f"genecall.batch-{j:05d}" for j in range(1, n)]
    assert b48.data_files(b48.tree(root)) == b48.data_files(b48.tree(margin_build))
