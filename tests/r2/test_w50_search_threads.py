"""Ring R2: a one-model search keeps its threads busy (card W-50 (a)).

A one-model `engine.search` with `threads = 8` on a synthetic target must keep at least 4 CPUs busy: CPU time of
the process (every thread, `time.process_time`) over wall time `>= 3`. Measured three ways, each printed as one
JSON line (`pytest -s`): pyhmmer's `hmmsearch` alone on one in-memory block, `engine.search` on a target held in one
block (`engine.load_target`), and `engine.search` on a target read from zstd FASTA shards a block at a time
(`engine.stream_target`, the path a release search takes), with the shard read alone beside it.

The CPU ratio needs a host with at least `THREADS` cores; with fewer (GitHub Actions has 2) the test skips.
"""

from __future__ import annotations

import json
import os
import random
import time

import pyhmmer
import pytest

from biobox.search import engine, fastz

pytestmark = [pytest.mark.r2, pytest.mark.covers("W-50")]

THREADS = 8
MIN_RATIO = 3.0  # CPU time over wall time: at least 4 of 8 threads busy, with room for a busy shared host
N_SEQ = 2**18  # synthetic proteins
SEQ_LEN = 256  # residues each: 2**26 residues in all
SEED = 50
AA = b"ACDEFGHIKLMNPQRSTVWY"
_TABLE = bytes(AA[i % len(AA)] for i in range(256))

needs_cores = pytest.mark.skipif((os.cpu_count() or 1) < THREADS,
                                 reason=f"the CPU ratio needs at least {THREADS} cores")


def _records(n: int, length: int, seed: int) -> list[tuple[str, str]]:
    """`n` random proteins of `length` residues, named by 16-byte hex uids in sorted order (a pack's shard order)."""
    rng = random.Random(seed)
    text = rng.randbytes(n * length).translate(_TABLE).decode("ascii")
    names = sorted(rng.randbytes(16).hex() for _ in range(n))
    return [(names[i], text[i * length:(i + 1) * length]) for i in range(n)]


@pytest.fixture(scope="module")
def synthetic():
    recs = _records(N_SEQ, SEQ_LEN, SEED)
    hmm = engine.build_from_sequence("w50_seed", recs[N_SEQ // 2][1])
    return recs, hmm


def _measure(fn) -> dict:
    cpu0, wall0 = time.process_time(), time.perf_counter()
    out = fn()
    cpu, wall = time.process_time() - cpu0, time.perf_counter() - wall0
    return {"cpu_s": round(cpu, 3), "wall_s": round(wall, 3), "ratio": round(cpu / wall, 2) if wall else None,
            "result": out}


@needs_cores
def test_pyhmmer_one_model_block(synthetic):
    """pyhmmer alone: one model against one in-memory block with `cpus=THREADS` (what `engine._search_block` calls)."""
    recs, hmm = synthetic
    block = engine.load_target("protein", recs)._blocks().__next__()

    def run():
        return sum(len(h) for h in pyhmmer.hmmsearch([hmm], block, cpus=THREADS, Z=engine.Z_PROT,
                                                     domZ=engine.DOM_Z, T=25.0, incT=25.0))

    m = _measure(run)
    print(json.dumps({"case": "pyhmmer.hmmsearch one block", "threads": THREADS, **m}))
    assert m["result"] >= 1
    assert m["ratio"] >= MIN_RATIO, m


@needs_cores
def test_engine_search_one_block(synthetic):
    """(a) `engine.search` of one model, `threads = THREADS`, on a target held in one block."""
    recs, hmm = synthetic
    target = engine.load_target("protein", recs)
    m = _measure(lambda: len(engine.search(hmm, target, 25.0, 25.0, threads=THREADS)))
    print(json.dumps({"case": "engine.search load_target", "threads": THREADS, **m}))
    assert m["result"] >= 1
    assert m["ratio"] >= MIN_RATIO, m


@needs_cores
def test_engine_search_streamed(synthetic, tmp_path):
    """(a) `engine.search` of one model, `threads = THREADS`, on a target read from shards a block at a time."""
    recs, hmm = synthetic
    shards = [s["path"] for s in fastz.write_records(tmp_path / "unique", ".faa.zst", recs, 2**24)]
    block_residues = 2**22  # 16 blocks over the target
    target = engine.stream_target("protein", shards, len(recs), block_residues)

    def read_only():
        n = 0
        for p in shards:
            for b in fastz.blocks(p, engine.AMINO, block_residues):
                n += len(b)
        return n

    r = _measure(read_only)
    print(json.dumps({"case": "read shards only", "shards": len(shards), **r}))
    m = _measure(lambda: len(engine.search(hmm, target, 25.0, 25.0, threads=THREADS)))
    print(json.dumps({"case": "engine.search stream_target", "threads": THREADS, "blocks": target.blocks_read, **m}))
    one = _measure(lambda: len(engine.search(hmm, target, 25.0, 25.0, threads=1)))
    print(json.dumps({"case": "engine.search stream_target", "threads": 1, "blocks": target.blocks_read, **one}))
    assert m["result"] >= 1
    assert m["ratio"] >= MIN_RATIO, m


@needs_cores
def test_diag_parallel_shard_read(synthetic, tmp_path):
    """Diagnostic only: do concurrent shard reads (one thread per shard) scale, or does the GIL serialize them?"""
    from concurrent.futures import ThreadPoolExecutor

    recs, _ = synthetic
    shards = [s["path"] for s in fastz.write_records(tmp_path / "unique", ".faa.zst", recs, 2**23)]

    def one(p):
        return sum(len(b) for b in fastz.blocks(p, engine.AMINO, 2**22))

    def decomp(p):
        n = 0
        with fastz._open(p) as fh:
            while True:
                c = fh.read(1 << 20)
                if not c:
                    return n
                n += len(c)

    for workers in (1, 2, 4, 8):
        with ThreadPoolExecutor(workers) as ex:
            m = _measure(lambda: sum(ex.map(one, shards)))
        print(json.dumps({"case": "parallel parse", "workers": workers, "shards": len(shards), **m}))
    for workers in (1, 8):
        with ThreadPoolExecutor(workers) as ex:
            m = _measure(lambda: sum(ex.map(decomp, shards)))
        print(json.dumps({"case": "parallel decompress only", "workers": workers, "shards": len(shards), **m}))
