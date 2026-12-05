"""Ring R2: the neighbourhood reads of `nbr` read their files in a bounded thread pool (card W-50, re-scoped).

`nbr.occurrences` and `nbr._tapes` read every `protein_occurrence` and `contig_tapes` file of a release with a
filter. Before card W-50 they read them one after another. Now they read them in a thread pool of at most
`nbr.READ_THREADS` threads (and no more than the Arrow CPU count or the number of files), with the results merged
in file order, so the rows are those of the serial reads.

On micro-S0 every table is one file. So that a pool has several files to read, the release's files are split here
into several files of a few rows each, and a stand-in for `catalog.ReleaseFiles` gives the split lists. A
stand-in for `pyarrow.parquet` inside `nbr` records which reads overlap. Its first two reads meet at a barrier
with a timeout (no sleep), so reads that run one after another fail with `BrokenBarrierError` instead of passing
by luck. Outputs are compared byte for byte: `neighborhoods.parquet` (`nbr.write`) and the `loci` tables
(`export.locus_tables`) from the split files read in parallel, from the same split files read by one thread
(`READ_THREADS = 1`), and from the release's own unsplit files.

Memory: a real search run (`runner.run`, its worker writes `neighborhoods.parquet` through `nbr.fetch`) under
the memory cap the file's other searches use (`mem_gb = 4` on Linux) ends `ok` with a peak RSS within the cap, and
its `neighborhoods.parquet` is byte for byte the one the serial reads write.
"""

from __future__ import annotations

import os
import platform
import sys
import threading
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from biobox import catalog
from biobox.l1 import igr
from biobox.l1.genecall import GENE_CALL_VERSION as V
from biobox.l3 import tapes
from biobox.search import export, nbr, pack, runner

sys.path.insert(0, str(Path(__file__).parent))
import test_micro_s0_l3 as micro  # noqa: E402

pytestmark = [pytest.mark.r2, pytest.mark.covers("W-50", "S-09")]
REL = micro.REL
BARRIER_S = 20.0  # how long the first read waits for a second one; only reads that do not overlap reach it
N_OCC_PARTS = 4  # files the release's protein_occurrence rows are split into
MEM_GB = 4 if platform.system() == "Linux" else None  # the memory cap of test_micro_s0_search's limited runs



@pytest.fixture
def pool_cpus():
    """Arrow's CPU count is process-wide and an earlier test (a search worker's `cap_threads`) may have lowered it,
    which makes `nbr._read_workers` read in one thread. Give the test at least `READ_THREADS` Arrow CPUs and put the
    count back afterwards. Skips only a host with fewer than two CPUs."""
    if (os.cpu_count() or 1) < 2:
        pytest.skip("a pool of reads needs two CPUs")
    before = pa.cpu_count()
    pa.set_cpu_count(max(before, nbr.READ_THREADS, 2))
    try:
        yield
    finally:
        pa.set_cpu_count(before)


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    d = tmp_path_factory.mktemp("w50")
    root = d / "a"
    circ = micro.build(root)
    igr.run(root, "S0", circ)
    man = pack.build(root, REL, models={"test-1": d / "a.hmm"}, packs=d / "a.packs")
    return root, d, man


class _Files:
    """A stand-in for `catalog.ReleaseFiles`: the file lists `nbr` asks for, by table name."""

    def __init__(self, root: Path, release: str, parts: dict[str, list[Path]]):
        self.root, self.release, self._parts = root, release, parts

    def table(self, name: str, **_):
        return list(self._parts[name])


def _split(path: Path, out: Path, n: int) -> list[Path]:
    """The rows of one Parquet file as `n` files of consecutive rows (fewer when it has fewer rows), in order."""
    t = pq.read_table(path, partitioning=None)
    step = -(-t.num_rows // n)
    out.mkdir(parents=True, exist_ok=True)
    paths = []
    for k, start in enumerate(range(0, t.num_rows, step)):
        p = out / f"part-{k}.parquet"
        pq.write_table(t.slice(start, step), p)
        paths.append(p)
    return paths


@pytest.fixture(scope="module")
def split(world, tmp_path_factory):
    root = world[0]
    rf = catalog.ReleaseFiles.of(root, REL)
    tv = tapes.tape_version([V])
    d = tmp_path_factory.mktemp("w50split")
    occ, tps = [], []
    for k, f in enumerate(rf.table("protein_occurrence", gene_call_version=V)):
        occ += _split(f, d / f"occ{k}", N_OCC_PARTS)
    for k, f in enumerate(rf.table("contig_tapes", tape_version=tv)):
        tps += _split(f, d / f"tapes{k}", pq.read_metadata(f).num_rows)  # one contig per file
    assert len(occ) >= 2 and len(tps) >= 2, (occ, tps)
    anchors = {u for f in occ for u in pq.read_table(f, columns=["protein_uid"]).column(0).to_pylist()}
    return rf, _Files(root, REL, {"protein_occurrence": occ, "contig_tapes": tps}), anchors, tv


class _Reads:
    """A stand-in for `pyarrow.parquet` inside `nbr`: `read_table` counts reads in flight; the first two wait
    for each other at a barrier (with a timeout)."""

    def __init__(self):
        self.lock = threading.Lock()
        self.barrier = threading.Barrier(2, timeout=BARRIER_S)
        self.calls = self.now = self.most = 0
        self.threads: set[str] = set()

    def read_table(self, *a, **k):
        with self.lock:
            self.calls += 1
            first_two = self.calls <= 2
            self.now += 1
            self.most = max(self.most, self.now)
            self.threads.add(threading.current_thread().name)
        try:
            if first_two:
                self.barrier.wait()
            return pq.read_table(*a, **k)
        finally:
            with self.lock:
                self.now -= 1

    def __getattr__(self, name):
        return getattr(pq, name)


def _bytes(rows: list[dict], path: Path) -> bytes:
    return nbr.write(rows, path).read_bytes()


def _loci(root: Path, rows: list[dict]):
    return list(export.locus_tables(root, rows, release=REL, gene_call_version=V))


def test_w50_reads_overlap_and_give_the_serial_bytes(pool_cpus, world, split, monkeypatch, tmp_path):
    root = world[0]
    rf, files, anchors, tv = split
    policy = nbr.Policy.parse(window="3g")
    reads = _Reads()
    monkeypatch.setattr(nbr, "pq", reads)
    rows, counts = nbr.fetch(root, anchors, policy, V, tape_version=tv, files=files)
    occ = nbr.occurrences(root, anchors, V, tape_version=tv, files=files)
    monkeypatch.undo()
    assert reads.most >= 2  # the first two reads met at the barrier
    assert reads.calls == 2 * len(files.table("protein_occurrence")) + len(files.table("contig_tapes")) * 2
    assert threading.current_thread().name not in reads.threads  # read by the pool, not this thread

    monkeypatch.setattr(nbr, "READ_THREADS", 1)
    serial, serial_counts = nbr.fetch(root, anchors, policy, V, tape_version=tv, files=files)
    serial_occ = nbr.occurrences(root, anchors, V, tape_version=tv, files=files)
    monkeypatch.undo()
    whole, whole_counts = nbr.fetch(root, anchors, policy, V, tape_version=tv, files=rf)  # the unsplit files

    assert rows and counts == serial_counts == whole_counts
    assert occ == serial_occ
    want = _bytes(serial, tmp_path / "serial.parquet")
    assert _bytes(rows, tmp_path / "parallel.parquet") == want == _bytes(whole, tmp_path / "whole.parquet")
    assert _loci(root, rows) == _loci(root, serial) == _loci(root, whole)


def test_w50_reads_in_flight_are_bounded(pool_cpus, world, split, monkeypatch):
    root = world[0]
    _, files, anchors, tv = split
    monkeypatch.setattr(nbr, "READ_THREADS", 2)
    reads = _Reads()
    monkeypatch.setattr(nbr, "pq", reads)
    nbr.fetch(root, anchors, nbr.Policy.parse(window="3g"), V, tape_version=tv, files=files)
    assert reads.most == 2  # two met at the barrier, and never more than READ_THREADS at once
    assert len(reads.threads) <= 2


def test_w50_one_read_thread_reads_in_the_calling_thread(world, split, monkeypatch):
    """With one thread (`READ_THREADS = 1`, or an Arrow CPU count of 1) the reads are the serial loop, in this
    thread; nothing waits at a barrier, since no read is held."""
    root = world[0]
    _, files, anchors, tv = split
    monkeypatch.setattr(nbr, "READ_THREADS", 1)

    class Serial(_Reads):
        def read_table(self, *a, **k):
            self.threads.add(threading.current_thread().name)
            return pq.read_table(*a, **k)

    reads = Serial()
    monkeypatch.setattr(nbr, "pq", reads)
    rows, _ = nbr.fetch(root, anchors, nbr.Policy.parse(window="3g"), V, tape_version=tv, files=files)
    assert rows and reads.threads == {threading.current_thread().name}


def test_w50_run_neighborhoods_within_the_memory_cap_equal_the_serial_reads(world, monkeypatch):
    root, d, _ = world
    rf = catalog.ReleaseFiles.of(root, REL)
    dom = pq.read_table(next((root / "l1/domains").rglob("*.parquet"))).to_pylist()
    hit = sorted({r["protein_uid"] for r in dom})[0]
    text = (f"recipe: w50_nbr\nwritten_against: {REL}\nseed: [{{protein_uid: {hit.hex()}}}]\n"
            f"target: unique\ntool: phmmer\niterations: {{max: 1, inclusion_bits: 25}}\n"
            f"controls: {{positive: [{{protein_uid: {hit.hex()}}}]}}\ncontext: {{window: 5g, edge: truncate}}\n")
    row = runner.run(root, text, REL, work_base=d / "work", limits=runner.Limits(cpus=2, wall_s=120, mem_gb=MEM_GB),
                     packs=d / "a.packs", runs=d / "a.runs")
    assert row["status"] == "ok", row["error"]
    if MEM_GB is not None:
        assert 0 < row["peak_rss_bytes"] <= MEM_GB * runner.GB, row["limits_json"]
    rdir = runner.run_dir(d / "a.runs", row["run_id"])
    final = {h["target_uid"] for h in runner.read_hits(rdir)}
    monkeypatch.setattr(nbr, "READ_THREADS", 1)
    serial, _ = nbr.fetch(root, final, nbr.Policy.parse(window="5g", edge="truncate"), V,
                          tape_version=tapes.tape_version([V]), files=rf)
    monkeypatch.undo()
    assert serial
    assert (rdir / "neighborhoods.parquet").read_bytes() == _bytes(serial, d / "serial_run_nbr.parquet")
