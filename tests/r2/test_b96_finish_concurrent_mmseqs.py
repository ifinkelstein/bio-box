"""Ring R2: the two levels' finishes at the same time give the files of the sequential order (card B-96, DEC-117;
DEC-77 (4), AGENTS §4.3).

A release is clustered in parts by build-stage's path (`biobox.stage._cluster_in_parts`), every step real (MMseqs2),
up to the finishes (`cluster.nr50.members`, the last call). The root and the scratch are then copied aside, and the
finishes and `cluster` run twice from that same state, in the same paths: first in DEC-77 (4)'s order (the oracle:
the profile without `cluster_finish_concurrent`), then with the key (both levels at once). Every published file (the
three cluster tables and the clustering ledger) and every clustering record (the plan directory: each step's inputs
and outputs) must be byte-identical, at one bucket and at two (card B-78b), in both clustering modes of the train
(`hybrid-b1`, `cascade`). Run-step is stood in for (each finish step runs as a process of its own, as run-step runs
it; the other steps in this process), so the two orders' walls and scratch are comparable: the wall of the finishes
(first finish step's start to the last one's end) and the scratch peak of the work directory (sampled every
`SAMPLE_S` seconds) are printed as one JSON line per run, for `planning/measurements/2026-12-11_b96_finish_concurrent.md`.
On R-02's synthetic proteins (`tests/r1/test_r02_cluster_prune_crash.py`) and on card B-78b's 100x synthetic store
(micro-S0's proteins, each copied 100 times with 3% substituted). The tests skip without MMseqs2 (GitHub Actions).
"""

from __future__ import annotations

import dataclasses
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

from biobox import profile
from biobox import stage as bs
from biobox.l1.genecall import GENE_CALL_VERSION as V
from biobox.l2 import cluster

pytestmark = [pytest.mark.r2, pytest.mark.covers("B-96", "DEC-117", "DEC-77", "B-78b", "DEC-24")]

NEED_MMSEQS = pytest.mark.skipif(shutil.which("mmseqs") is None, reason="mmseqs not on PATH (the bio-box image)")
REPO = Path(__file__).resolve().parents[2]
POD = REPO / "profiles" / "wilkcomp02.yaml"
REL = "rB96"
SAMPLE_S = 0.02  # the scratch sampler's period (a measurement, not a wait for state)


def _by_path(name: str, rel: str):
    spec = importlib.util.spec_from_file_location(name, REPO / "tests" / rel)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


r02 = _by_path("r02_for_b96", "r1/test_r02_cluster_prune_crash.py")
b78b = _by_path("b78b_for_b96_r2", "r2/test_b78b_finish_parts.py")


def _level(name: str) -> str | None:
    m = cluster._FINISH_NAME.fullmatch(name)
    return None if m is None else m["level"]


def _bytes(w: Path) -> int:
    total = 0
    for d, _, files in os.walk(w):
        for f in files:
            try:
                total += os.lstat(os.path.join(d, f)).st_size
            except FileNotFoundError:  # removed while walked
                pass
    return total


class _Sampler:
    """The bytes under `w`, every `SAMPLE_S` seconds in a thread of its own, with the time of each sample."""

    def __init__(self, w: Path):
        self.w, self.samples, self.done = w, [], threading.Event()
        self.thread = threading.Thread(target=self._loop, name="b96 scratch sampler")
        self.thread.start()

    def _loop(self) -> None:
        while not self.done.is_set():
            self.samples.append((time.monotonic(), _bytes(self.w)))
            self.done.wait(SAMPLE_S)

    def stop(self) -> list[tuple[float, int]]:
        self.done.set()
        self.thread.join()
        return self.samples


class Real:
    """One release clustered in parts by build-stage's `_cluster_in_parts`, its run-step stood in for: each step real
    (`cluster.plan`, `cluster.step`, `cluster.finish`), at the threads of its argv (a part at the part runner's); each
    finish step a process of its own (B-78b's `_STEP_CHILD`). `spans` holds each step's start and end."""

    def __init__(self, tmp_path: Path, mode: str, buckets: int, proteins: Path, threads: int):
        self.root = (tmp_path / "root").resolve()
        shutil.copytree(proteins, self.root)
        self.scratch = (tmp_path / "scratch").resolve()
        self.mode, self.buckets = mode, buckets
        self.prof = dataclasses.replace(profile.load(POD), tmp=str(tmp_path / "prof"))
        self.b = bs.Build(root=self.root, stage="S0", genomes=tmp_path / "g.json", objects=tmp_path / "o.json",
                          release=REL, stages=("S0",), tmp=self.scratch, threads=threads, cluster_parts=1,
                          cluster_method=mode)
        self.lock = threading.Lock()
        self.spans: dict[str, tuple[float, float]] = {}

    @property
    def w(self) -> Path:
        return cluster.work_dir(self.scratch, self.root, REL)

    def _exec(self, name: str, threads: int) -> None:
        rec = self.root / "runs" / f"stage={REL}" / f"{name}.json"
        if rec.exists():  # run-step passes a published step over
            return
        t0 = time.monotonic()
        if name == cluster.PLAN_STEP:
            cluster.plan(self.root, REL, V, ["S0"], self.scratch, parts=1, mode=self.mode,
                         finish_buckets=self.buckets if self.buckets > 1 else None)
        elif name == cluster.FINAL_STEP:
            cluster.finish(self.root, REL, self.scratch, threads)
        elif _level(name) is not None:
            subprocess.run([sys.executable, "-c", b78b._STEP_CHILD, str(self.root), REL, name, str(self.scratch),
                            str(threads)], check=True)
        else:
            cluster.step(self.root, REL, name, self.scratch, threads)
        with self.lock:
            self.spans[name] = (t0, time.monotonic())
        rec.parent.mkdir(parents=True, exist_ok=True)
        rec.write_text(json.dumps({"exit_code": 0, "stage": REL, "step": name}))

    def one(self, step: bs.Step, **kw) -> int | None:
        self._exec(step.name, int(step.argv[step.argv.index("--threads") + 1]) if "--threads" in step.argv else 1)
        return None

    def run(self, prof, root, stage, step, cmd, *, threads):
        self._exec(step, threads)
        return 0

    def go(self, hook=None) -> int | None:
        return bs._cluster_in_parts(self.prof, self.b, self.root, self.one, hook, 2, 1, self.run, lambda t: 16)

    def records(self) -> dict[str, bytes]:
        d = self.root / cluster.plan_dir(REL)
        return {p.name: p.read_bytes() for p in sorted(d.glob("*.json"))}


def _overlap(spans: dict[str, tuple[float, float]]) -> bool:
    """Whether a finish step of NR90 and one of NR50 were running at the same moment."""
    a = [v for k, v in spans.items() if _level(k) == "nr90"]
    b = [v for k, v in spans.items() if _level(k) == "nr50"]
    return any(s0 < e1 and s1 < e0 for s0, e0 in a for s1, e1 in b)


def _both_ways(world: Real, tmp_path: Path, label: str) -> dict[bool, dict]:
    """Cluster up to the finishes, then the finishes and `cluster` from that state in DEC-77 (4)'s order and with the
    key, each from the same copy in the same paths: by the key, the tables, records, overlap and numbers."""
    def to_finish(point: str) -> None:
        if point == "after:cluster.nr50.members":
            raise r02.Killed(point)

    with pytest.raises(r02.Killed):
        world.go(to_finish)
    snap = tmp_path / "snap"
    shutil.copytree(world.root, snap / "root", symlinks=True)
    shutil.copytree(world.scratch, snap / "scratch", symlinks=True)
    out = {}
    for concurrent in (False, True):
        if concurrent:
            shutil.rmtree(world.root)
            shutil.rmtree(world.scratch)
            shutil.copytree(snap / "root", world.root, symlinks=True)
            shutil.copytree(snap / "scratch", world.scratch, symlinks=True)
        world.prof = dataclasses.replace(world.prof, cluster_finish_concurrent=concurrent)
        world.spans.clear()
        w = world.w
        base = _bytes(w)
        sampler = _Sampler(w)
        try:
            assert world.go() is None
        finally:
            samples = sampler.stop()
        fin = [v for k, v in world.spans.items() if _level(k) is not None]
        start, end = min(s for s, _ in fin), max(e for _, e in fin)
        peak = max([base] + [b for t, b in samples if start <= t <= end])
        numbers = {"label": label, "mode": world.mode, "buckets": world.buckets, "concurrent": concurrent,
                   "proteins": cluster.read_record(world.root, REL, cluster.PLAN_STEP)["proteins"],
                   "finish_wall_s": round(end - start, 3), "scratch_before_bytes": base, "scratch_peak_bytes": peak,
                   "samples": len(samples)}
        print("B96 " + json.dumps(numbers, sort_keys=True))
        out[concurrent] = {"tables": b78b._tables(world.root, REL), "records": world.records(),
                           "overlap": _overlap(world.spans), "numbers": numbers}
        assert not w.exists()
    return out


def _check(out: dict[bool, dict]) -> None:
    seq, conc = out[False], out[True]
    assert seq["tables"] and conc["tables"] == seq["tables"]  # every published file, byte for byte
    assert conc["records"] == seq["records"]  # every clustering record: its inputs and outputs
    assert any(k.startswith("cluster.finish.") for k in seq["records"])
    assert not seq["overlap"] and conc["overlap"]


@pytest.fixture(scope="module")
def proteins(tmp_path_factory):
    return r02._synth_root(tmp_path_factory.mktemp("b96-proteins") / "root")


@NEED_MMSEQS
@pytest.mark.parametrize("mode", ["hybrid-b1", "cascade"])
@pytest.mark.parametrize("buckets", [1, 2])
def test_b96_mmseqs_concurrent_finishes_give_the_sequential_files(tmp_path, proteins, mode, buckets):
    world = Real(tmp_path / "w", mode, buckets, proteins, threads=2)
    out = _both_ways(world, tmp_path, "r02-synth")
    _check(out)
    rec = cluster.read_record(world.root, REL, "cluster.finish.nr50")
    assert rec.get("buckets", 1) == buckets


@pytest.fixture(scope="module")
def syn100(tmp_path_factory):
    """Card B-78b's 100x synthetic store: micro-S0's proteins (ingested and gene-called), each copied 100 times with
    3% of its residues substituted (fixed seed)."""
    d = tmp_path_factory.mktemp("b96-syn")
    micro = b78b._micro_root(d / "micro")
    b78b._syn_root(d / "root", b78b._protein_seqs(micro))
    return d / "root"


@NEED_MMSEQS
@pytest.mark.parametrize("buckets", [1, 2])
def test_b96_mmseqs_syn100_the_finishes_at_once_scratch_peak_and_wall(tmp_path, syn100, buckets):
    """The measurement of the card's item 5 (printed: `B96 {...}` lines), with the byte identity of the files."""
    world = Real(tmp_path / "w", "hybrid-b1", buckets, syn100, threads=4)
    _check(_both_ways(world, tmp_path, "syn100"))
