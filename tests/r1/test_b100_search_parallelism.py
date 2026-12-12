"""Ring R1 (and one R2 world): card B-100. A pass over a target read from a pack's shards runs its shards in several
processes, each with its own shard reader, where one reader thread per search held the pace (the note
`planning/measurements/2026-12-11_b100_example_search_threads.md`: `0.88–0.90` CPU of reader and `20–24 M` residues/s
at `17` or `35` threads on `r26.12.1`, *measured*, OCI, 2026-12-11).

At the fixed Z (`Z_PROT`, `DOM_Z`) a sequence's scores do not depend on what it is searched with, and the processes'
results are taken in shard order, so nothing about a result may change:

- `pass_layout` turns (shards, cpus) into (processes, search threads each) by either of the two rules the note
  measured, and is one process with every thread (today's pass) below two processes;
- the shards of a pass run in that many processes other than the caller's (their pids), and the hits, their order,
  the kept sequences and the block count equal those of the one-process pass at one thread (the oracle), over the
  rounds of an iterated search too; the `hmmsearch` binary agrees where it is installed (AGENTS §5.2);
- a shard that cannot be read fails the pass with the error the one-process pass raises, and no process outlives it;
- through the runner and the worker on micro-S0 packed in small shards: a run at 8 cpus (several processes) writes
  `hits.parquet`, `profiles.parquet` and `neighborhoods.parquet` byte-identical to the same run at 1 cpu.
"""

from __future__ import annotations

import json
import multiprocessing
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from biobox.search import engine, fastz, pack, runner

pytestmark = [pytest.mark.covers("B-100", "O-SEARCH")]

HMMSEARCH = shutil.which("hmmsearch")
AA = "ACDEFGHIKLMNPQRSTVWY"
BITS = 20.0
NEG_SEED = 1001
SHARD_TEXT_BYTES = 40_000  # several shards
BLOCK_RESIDUES = 6_000  # several blocks per shard


def _mutate(rng: random.Random, seq: str, frac: float) -> str:
    return "".join(rng.choice(AA) if rng.random() < frac else c for c in seq)


@pytest.fixture(scope="module")
def shards(tmp_path_factory):
    """Random proteins in pack order (sorted names) over several shards, with variants of one seed planted at falling
    identity (so an iterated search gains hits by round) and the negative control's shuffle (so the control finds
    one). Returns (paths, records, seed)."""
    rng = random.Random(100)
    seed = "".join(rng.choice(AA) for _ in range(180))
    recs = {f"{rng.getrandbits(128):032x}": "".join(rng.choice(AA) for _ in range(rng.randint(60, 300)))
            for _ in range(1_200)}
    v = seed
    for _ in range(40):  # a chain drifting away from the seed: the far end is found only by later rounds
        v = _mutate(rng, v, 0.12)
        recs[f"{rng.getrandbits(128):032x}"] = v
    recs[f"{rng.getrandbits(128):032x}"] = engine.shuffled(seed, NEG_SEED)
    records = sorted(recs.items())
    d = tmp_path_factory.mktemp("b100") / "unique"
    paths = [s["path"] for s in fastz.write_records(d, ".faa.zst", records, SHARD_TEXT_BYTES)]
    assert len(paths) >= 6
    return paths, records, seed


@pytest.fixture
def parallel(monkeypatch):
    """Every streamed target is large enough for several processes (the floor keeps small targets in one process)."""
    monkeypatch.setattr(engine, "PARALLEL_MIN_BYTES", 0)


def _target(shards) -> engine.Target:
    paths, records, _ = shards
    return engine.stream_target("protein", paths, len(records), block_residues=BLOCK_RESIDUES)


def _profiles(seed: str) -> list:
    return [engine.build_from_sequence("b100", seed), engine.control_profile(seed, NEG_SEED)]


def _alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


@pytest.mark.parametrize("shards_n,cpus,layout,want", [
    (57, 35, "t1", (17, 1)), (57, 17, "t1", (8, 1)), (57, 35, "t2", (11, 2)), (57, 17, "t2", (5, 2)),
    (57, 3, "t1", (1, 3)), (57, 5, "t2", (1, 5)), (57, 1, "t1", (1, 1)), (1, 35, "t1", (1, 35)),
    (3, 35, "t1", (3, 1)), (3, 35, "t2", (3, 2)), (0, 8, "t1", (1, 8)),
])
def test_b100_pass_layout_from_shards_and_cpus(shards_n, cpus, layout, want):
    assert engine.pass_layout(shards_n, cpus, layout) == want
    k, t = want
    assert k == 1 or k * (t + 1) <= cpus  # a reader and t search threads per process fit the cpus


def test_b100_pass_layout_default_is_one_of_the_rules():
    assert engine.PASS_LAYOUT in engine.PASS_LAYOUTS == ("t1", "t2")
    assert engine.pass_layout(57, 35) == engine.pass_layout(57, 35, engine.PASS_LAYOUT)
    with pytest.raises(ValueError):
        engine.pass_layout(57, 35, "t9")


def test_b100_a_small_target_stays_in_one_process(shards):
    """Below `PARALLEL_MIN_BYTES` of shards a pass is today's: one process, the caller's threads."""
    t = _target(shards)
    assert sum(p.stat().st_size for p in shards[0]) < engine.PARALLEL_MIN_BYTES
    engine.search_together(_profiles(shards[2]), t, BITS, BITS / 2, 6)
    assert t.pass_log == [{"processes": 1, "threads": 6, "pids": [os.getpid()]}]


@pytest.mark.parametrize("cpus,layout", [(4, "t1"), (6, "t1"), (9, "t1"), (6, "t2"), (9, "t2")])
def test_b100_shards_in_processes_equal_the_one_process_pass(shards, parallel, layout, cpus):
    seed = shards[2]
    ref_t = _target(shards)
    ref = engine.search_together(_profiles(seed), ref_t, BITS, BITS / 2, 1, keep_sequences=True)
    assert ref_t.pass_log[-1]["processes"] == 1
    assert ref[0] and ref[1], "the comparison must hold hits of the profile and of the control"

    t = _target(shards)
    got = engine.search_together(_profiles(seed), t, BITS, BITS / 2, cpus, keep_sequences=True, layout=layout)
    k, th = engine.pass_layout(len(shards[0]), cpus, layout)
    log = t.pass_log[-1]
    assert k > 1 and (log["processes"], log["threads"]) == (k, th)
    assert len(set(log["pids"])) == k and os.getpid() not in log["pids"]
    assert len(log["shard_pids"]) == len(shards[0]) and set(log["shard_pids"]) <= set(log["pids"])
    assert got == ref
    if th == 1:  # the same pyhmmer path in each process: the hits in the same order too
        assert [list(o) for o in got] == [list(o) for o in ref]
    assert list(t.seqs.items()) == list(ref_t.seqs.items())
    assert (t.blocks_read, t.passes) == (ref_t.blocks_read, ref_t.passes) and t.blocks_read > len(shards[0])
    assert not any(_alive(p) for p in log["pids"])


def test_b100_iterated_rounds_in_processes_equal_one_process(shards, parallel):
    paths, records, seed = shards

    def rounds(cpus):
        s = engine.Settings(inclusion_bits=BITS, domain_bits=BITS / 2, max_rounds=3, stop=("no_new_reps",), cpus=cpus)
        t = _target(shards)
        ctl = engine.control_profile(seed, NEG_SEED)
        out = list(engine.iterate(engine.build_from_sequence("b100_r1", seed), None, seed, t, s, set(), None, None,
                                  set(), "b100", control=ctl))
        return t, [(r.k, r.hmm_text, r.msa_text, r.n_seq, r.n_eff, r.hits, r.labels, r.new, r.checks, r.control_hits)
                   for r in out]

    t1, one = rounds(1)
    t8, many = rounds(8)
    assert len(one) >= 2 and len(one[1][5]) > len(one[0][5]), "round 2 must add hits: the rounds must differ"
    assert many == one
    assert [x["processes"] for x in t8.pass_log] == [engine.pass_layout(len(paths), 8)[0]] * len(one) != [1] * len(one)
    assert list(t8.seqs.items()) == list(t1.seqs.items())


def _corrupt(shards, tmp_path) -> list[Path]:
    paths = list(shards[0])
    bad = tmp_path / "part-bad.faa.zst"
    bad.write_bytes(b"this is not a zstd frame" * 100)
    return paths[:3] + [bad] + paths[3:]


def test_b100_a_failing_shard_fails_the_pass_and_leaves_no_process(shards, parallel, tmp_path):
    paths = _corrupt(shards, tmp_path)
    seed = shards[2]
    one = engine.stream_target("protein", paths, len(shards[1]), block_residues=BLOCK_RESIDUES)
    with pytest.raises(Exception) as want:
        engine.search_together(_profiles(seed), one, BITS, BITS / 2, 1)
    t = engine.stream_target("protein", paths, len(shards[1]), block_residues=BLOCK_RESIDUES)
    with pytest.raises(Exception) as got:
        engine.search_together(_profiles(seed), t, BITS, BITS / 2, 8)
    assert type(got.value) is type(want.value)
    assert "part-bad.faa.zst" in "".join(getattr(got.value, "__notes__", [])), "the error names the shard"
    pids = t.pass_log[-1]["pids"]
    assert t.pass_log[-1]["processes"] == engine.pass_layout(len(paths), 8)[0] > 1 and pids
    assert not any(_alive(p) for p in pids), "a search process outlived the failed pass"
    assert not multiprocessing.active_children()


@pytest.mark.skipif(HMMSEARCH is None, reason="hmmsearch binary not on PATH")
def test_b100_hits_in_processes_equal_the_hmmsearch_binary(shards, parallel, tmp_path):
    paths, records, seed = shards
    t = _target(shards)
    prof = engine.build_from_sequence("b100", seed)
    got = engine.search_together([prof], t, BITS, BITS / 2, 8)[0]
    assert t.pass_log[-1]["processes"] > 1 and got
    faa, hmm, tbl = tmp_path / "t.faa", tmp_path / "p.hmm", tmp_path / "t.tbl"
    faa.write_text("".join(f">{n}\n{q}\n" for n, q in records))
    hmm.write_bytes(engine._hmm_text(prof))
    subprocess.run([HMMSEARCH, "--noali", "--cpu", "1", "-Z", "1e8", "--domZ", "1e8", "-T", str(BITS), "--incT",
                    str(BITS), "--tblout", str(tbl), "-o", "/dev/null", str(hmm), str(faa)], check=True)
    want = {f[0]: float(f[5]) for f in (ln.split() for ln in tbl.read_text().splitlines() if not ln.startswith("#"))
            if float(f[5]) >= BITS}
    assert {u.hex() for u in got} == set(want)
    assert all(abs(got[bytes.fromhex(n)]["seq_bitscore"] - s) <= 0.051 for n, s in want.items())


# --- through the runner and the worker, on micro-S0 (ring R2's world) -------------------------------------------

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "r2"))


@pytest.fixture(scope="module")
def small_pack(tmp_path_factory):
    """Micro-S0 and its release packed in small shards, so the unique target has several."""
    import test_micro_s0_l3 as micro
    from biobox.l1 import igr

    d = tmp_path_factory.mktemp("b100s0")
    root = d / "a"
    circ = micro.build(root)
    igr.run(root, "S0", circ)
    packs = d / "a.packs"
    man = pack.build(root, micro.REL, models={"test-1": d / "a.hmm"}, shard_text_bytes=20_000, packs=packs)
    assert sum(1 for s in man["shards"] if s["target"] == "unique") > 1
    return root, d, packs, micro.REL


@pytest.mark.covers("B-100", "O-SEARCH", "W-04")
def test_b100_a_run_at_8_cpus_writes_the_files_of_a_run_at_1_cpu(small_pack, tmp_path, monkeypatch):
    import test_micro_s0_search as s0

    root, d, packs, rel = small_pack
    hit, _ = s0._seed(root)
    text = s0._recipe(hit, hit, tool="jackhmmer", mx=3)
    monkeypatch.setenv(engine.PARALLEL_MIN_BYTES_VAR, "0")
    rid = b"\xb1" * 16
    work = tmp_path / "work"  # one work directory for both runs (a profile's COM line names job.json's path)
    got = {}
    for cpus in (1, 8):
        log = tmp_path / f"passes-{cpus}.jsonl"
        monkeypatch.setenv(engine.PASS_LOG_VAR, str(log))
        runs = tmp_path / f"runs-{cpus}"
        row = runner.run(root, text, rel, limits=runner.Limits(cpus=cpus, wall_s=300), work_base=work, packs=packs,
                         runs=runs, run_id=rid)
        assert row["status"] == "ok", row["error"]
        rdir = runner.run_dir(runs, rid)
        passes = [json.loads(x) for x in log.read_text().splitlines()]
        got[cpus] = ({n: (rdir / n).read_bytes() for n in runner.RUN_FILES[1:] if (rdir / n).exists()}, passes, row)
    (f1, p1, r1), (f8, p8, r8) = got[1], got[8]
    assert {"hits.parquet", "profiles.parquet", "neighborhoods.parquet"} <= set(f1)
    assert f8 == f1
    assert p1 and all(p["processes"] == 1 for p in p1)
    k = engine.pass_layout(sum(1 for p in (packs).rglob("unique/part-*.faa.zst")), 8)[0]
    assert k > 1 and p8 and all(p["processes"] == k for p in p8) and len(p8) == len(p1) == r1["rounds"]
    for k in ("rounds", "final_round", "stop_reason", "controls_json", "target_size", "rounds_json"):
        assert r8[k] == r1[k], k
