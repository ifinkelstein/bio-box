"""Card W-54: the negative control's shuffle seed is a function of what is searched, not of when.

`runner.run` gave the worker `negative_seed = run_id[:4]`, and the run id hashes the submit time (and eight random
bytes), so two launches of one search shuffled the seed differently and could disagree on the control (card W-52,
run 1: `negative control: 3 hits, expectation 0.0487`). AGENTS §4.3: no random seed from the clock.

The runner is driven up to the job it hands the worker (`job.json`): the pack's checks and the staging are replaced
by stubs, and the worker is never started (`worker_argv` stops the run once the job is written). The control itself
is then run (`engine.negative_control`, pyhmmer; no binary needed) on a target that holds one sequence planted from
the first job's shuffle, so two different seeds give different outcomes.
"""

from __future__ import annotations

import json
import random
from datetime import datetime, timezone
from pathlib import Path

import pytest

from biobox.search import engine, runner

pytestmark = pytest.mark.covers("W-54", "MR-09")

REL = "rW54"
_AA = "ACDEFGHIKLMNPQRSTVWY"


def _protein(rng: random.Random, n: int) -> str:
    return "".join(rng.choice(_AA) for _ in range(n))


SEED_SEQ = _protein(random.Random(54), 180)
OTHER_SEQ = _protein(random.Random(55), 180)
POSITIVE = _protein(random.Random(56), 120)


def _recipe(seq: str = SEED_SEQ, bits: float = 25) -> str:
    return (f"recipe: w54_control\nwritten_against: {REL}\nseed: [{{sequence: {seq}}}]\ntarget: unique\n"
            f"tool: phmmer\niterations: {{max: 1, inclusion_bits: {bits}}}\n"
            f"controls: {{positive: [{{sequence: {POSITIVE}}}]}}\n")


class _Stop(Exception):
    """Raised where the runner would start the worker: the job is written by then."""


class _Clock:
    """`datetime` for the runner, whose `now` gives the next of the given instants."""

    def __init__(self, instants):
        self._it = iter(instants)

    def now(self, tz=None):
        return next(self._it)


@pytest.fixture
def driven(tmp_path, monkeypatch):
    """Runs `runner.run` up to its job; returns (run_id hex, job) per call. The pack is the same for every call."""

    def prepare(root, r, release, packs):
        seed = dict(r["seed"][0])
        if seed["kind"] == "sequence":
            seed["sequence"] = seed["value"]
        return {"manifest": {"tape_version": "tv-w54"}, "pack_id": b"\x54" * 16, "shards": [], "models": [],
                "seed": seed, "positives": None, "pack_dir": tmp_path / "packs" / REL, "recipe": r,
                "seed_bytes": None, "target_size": 3}

    def check(root, release, res, *, scratch=None):
        return {**res, "positives": []}

    def stop(*a, **k):
        raise _Stop

    monkeypatch.setattr(runner, "prepare", prepare)
    monkeypatch.setattr(runner, "check", check)
    monkeypatch.setattr(runner, "_stage", lambda res, work, limits: ([], [], []))
    monkeypatch.setattr(runner, "worker_argv", stop)
    calls = {"n": 0}

    def go(text: str, when: datetime, run_id: bytes | None = None) -> tuple[str, dict]:
        calls["n"] += 1
        work = tmp_path / f"work{calls['n']}"
        monkeypatch.setattr(runner, "datetime", _Clock([when]))
        with pytest.raises(_Stop):
            runner.run(tmp_path / "root", text, REL, work_base=work, packs=tmp_path / "packs",
                       runs=tmp_path / "runs", run_id=run_id)
        (job_file,) = work.glob("*/job.json")
        return job_file.parent.name, json.loads(job_file.read_text())

    return go


def _control(seq: str, seed: int, target: engine.Target) -> dict:
    s = engine.Settings(inclusion_bits=25.0, domain_bits=12.5, max_rounds=1, stop=("no_new_reps",), cpus=1)
    return engine.negative_control(seq, target, s, seed)


T1 = datetime(2026, 12, 3, 9, 0, 0, tzinfo=timezone.utc)
T2 = datetime(2026, 12, 3, 17, 30, 5, 123456, tzinfo=timezone.utc)


def test_w54_two_submits_of_one_search_at_different_times_shuffle_alike(driven):
    """Same recipe, release and pack, submitted at two times: two run ids, one negative seed, one control result."""
    rid1, job1 = driven(_recipe(), T1)
    rid2, job2 = driven(_recipe(), T2)
    assert rid1 != rid2  # the run ids still differ: the time is theirs to record
    assert job1["negative_seed"] == job2["negative_seed"], (job1["negative_seed"], job2["negative_seed"])
    # a run id given on the command line (`submit` passes `--run-id`) does not choose the shuffle either
    _, job3 = driven(_recipe(), T1, run_id=b"\x01" * 16)
    _, job4 = driven(_recipe(), T1, run_id=b"\x02" * 16)
    assert job3["negative_seed"] == job4["negative_seed"] == job1["negative_seed"]
    assert isinstance(job1["negative_seed"], int) and 0 <= job1["negative_seed"] < 2**32

    # the control's outcome: a target holding the first job's shuffle of the seed (found by that shuffle's profile)
    # and two unrelated proteins; a different seed would shuffle differently and find nothing
    planted = engine.shuffled(SEED_SEQ, job1["negative_seed"])
    target = engine.load_target("protein", [("11" * 16, planted), ("22" * 16, OTHER_SEQ), ("33" * 16, POSITIVE)])
    c1, c2 = _control(SEED_SEQ, job1["negative_seed"], target), _control(SEED_SEQ, job2["negative_seed"], target)
    assert c1["n_hits"] == 1  # the planted shuffle is found: the comparison below is not of two empty results
    assert c1 == c2
    assert _control(SEED_SEQ, job1["negative_seed"] ^ 1, target)["n_hits"] == 0  # another seed: another outcome


def test_w54_a_different_seed_or_recipe_shuffles_differently(driven):
    """The seed is keyed on what is searched: another query sequence, or the same query with another threshold
    (another recipe), gives another negative seed; each of them is stable across submits."""
    _, base = driven(_recipe(), T1)
    _, other_seq = driven(_recipe(seq=OTHER_SEQ), T1)
    _, other_bits = driven(_recipe(bits=30), T1)
    _, other_bits_later = driven(_recipe(bits=30), T2)
    seeds = {base["negative_seed"], other_seq["negative_seed"], other_bits["negative_seed"]}
    assert len(seeds) == 3, seeds
    assert other_bits["negative_seed"] == other_bits_later["negative_seed"]
