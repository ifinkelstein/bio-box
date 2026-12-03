"""Ring R2: card A-39 on the micro-S0 fixture. The CRISPR-Cas example now runs its two `search hmm` at once with the
same `--runs` and `--work` directories. Two real searches (the `bio-box` CLI in two processes, the runner and worker as
a user runs them) started together on one runs and one work directory both succeed, keep their own run records and
leave no pending record, and write the same files as each search run alone. Only pyhmmer is used (no HMMER binary,
MinCED or MMseqs2: micro-S0 builds stand-in clusters without MMseqs2), so it runs on GitHub Actions too."""

from __future__ import annotations

import os
import subprocess
import sys
from datetime import timedelta
from pathlib import Path

import pytest

from biobox.search import runner

sys.path.insert(0, str(Path(__file__).parent))
import test_micro_s0_search as s0  # noqa: E402
from test_micro_s0_search import world  # noqa: E402,F401  (the module fixture: micro-S0, its pack)

pytestmark = [pytest.mark.r2, pytest.mark.covers("A-39", "W-07", "W-03")]

SRC = Path(__file__).resolve().parents[2] / "src"
MODELS = ["TEST0000", "TEST0001"]  # two library models, as the example's TniQ and Cas7f


def _argv(world, hmm: Path, pos: bytes, out: Path, runs: Path, work: Path) -> list[str]:
    return [sys.executable, "-m", "biobox.cli", "search", "hmm", "--root", str(world[0]), "--release", s0.REL,
            "--hmm", str(hmm), "--bits", "25", "--neighbors", "5", "--positive", s0._w07_spec(world[0], pos),
            "--out", str(out), "--cpus", "1", "--pack-dir", str(s0._packs(world)), "--runs", str(runs),
            "--work", str(work)]


def _env() -> dict[str, str]:
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join([str(SRC), *([env["PYTHONPATH"]] if env.get("PYTHONPATH") else [])])
    return env


def _finish(p: subprocess.Popen) -> str:
    out, err = p.communicate(timeout=600)
    assert p.returncode == 0, err
    rid, status = out.splitlines()[0].split("\t")
    assert status == "ok", err
    return rid


def _files_but_run(d: Path) -> dict[str, bytes]:
    files = s0._w07_files(d)
    files.pop("RUN")
    return files


def test_a39_two_searches_at_once_on_one_runs_and_work_directory_match_each_alone(world, tmp_path):
    root, d, _ = world
    seeds = {}
    for acc in MODELS:
        hmm = s0._write_hmms(tmp_path / "in" / f"{acc}.hmm", s0._library_models(d / "a.hmm", [acc]))
        seeds[acc] = (hmm, sorted(s0._stored(root, acc))[0])

    # each alone, one after the other
    alone = {}
    for acc, (hmm, pos) in seeds.items():
        out = tmp_path / "alone" / acc
        p = subprocess.Popen(_argv(world, hmm, pos, out, tmp_path / "alone_runs", tmp_path / "alone_work"),
                             env=_env(), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        alone[acc] = (_finish(p), out)

    # both at once, one runs directory and one work directory, as run.sh's search-tniq and search-cas7f
    runs, work = tmp_path / "runs", tmp_path / "work"
    procs = {acc: subprocess.Popen(_argv(world, hmm, pos, tmp_path / "both" / acc, runs, work), env=_env(),
                                   stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
             for acc, (hmm, pos) in seeds.items()}
    rids = {acc: _finish(p) for acc, p in procs.items()}

    # they ran at once: each started before the other ended (the run records' submit times and wall seconds)
    recs = {acc: runner.read_run(runner.run_dir(runs, rid)) for acc, rid in rids.items()}
    spans = [(r["submitted_at"], r["submitted_at"] + timedelta(seconds=r["wall_s"])) for r in recs.values()]
    assert max(s for s, _ in spans) < min(e for _, e in spans), spans

    # their records do not collide: two runs, each its own record, no pending record left, no work left
    assert len(set(rids.values())) == 2
    assert sorted(p.name for p in runs.iterdir() if p.name.startswith("run=")) == sorted(f"run={r}" for r in
                                                                                          rids.values())
    for acc, rid in rids.items():
        assert recs[acc]["run_id"] == bytes.fromhex(rid) and recs[acc]["status"] == "ok"
        assert not runner.pending_path(runner.run_dir(runs, rid)).exists()
    pending = runs / "pending"
    assert not pending.exists() or not [p for p in pending.iterdir() if p.suffix == ".json"]
    assert not work.exists() or not [p for p in work.iterdir() if p.is_dir()]

    # each one's files are byte-identical to the same search run alone; RUN names each its own run
    for acc, rid in rids.items():
        both = tmp_path / "both" / acc
        assert (both / "RUN").read_bytes() == f"run\t{rid}\nrelease\t{s0.REL}\n".encode()
        mine, ref = _files_but_run(both), _files_but_run(alone[acc][1])
        assert len(mine["hits.tsv"].splitlines()) > 1
        assert mine == ref
