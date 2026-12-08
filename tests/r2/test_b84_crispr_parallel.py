"""Ring R2, card B-84: the CRISPR step's own process count, parallel feeding, and the step beside gene calling.

1. The profile field `crispr_cpus` (`biobox.profile.Profile`): absent, the CRISPR steps take `--scan-cpus` as before
   (every profile in `profiles/` that does not set it, at several `--scan-cpus` and `--threads`); set, it is the
   number of MinCED processes of the CRISPR steps, at most `--threads`; `profiles/oci_bm_opt3.yaml` sets it.
2. Parallel feeding (`biobox.l1.crispr._scan`): with `cpus` C the contigs are read, batched and searched in C worker
   processes, each with its own `SeqStore`, so C MinCED processes stay fed; the result says how many fed. The bytes
   of the `feature`, `l1_crispr` and ledger files do not depend on it: `cpus` 1 and 16 on a MAG-like stage with planted
   arrays, circular contigs, contigs another stage stores (DEC-26) and a contig in two genomes (DEC-27) give the same
   files, byte for byte.
3. The default CRISPR step beside gene calling (`biobox.stage.build_stage`): with the profile field set and its
   processes below `--threads`, the step starts with `genecall` once ingest is published, its threads and gene
   calling's together are `--threads` (gene calling gets the rest as `--workers`), and `igr` starts after both.
   The build's files, ledgers and `l0_manifest` equal those of the sequential build (the same build by a profile
   without the field, every step in its slot), byte for byte.
   Killed while both run (every process of the build, SIGKILL), the next call publishes the same bytes.

`test_b84_measure_crispr_cores` is the card's measurement (step 1 and the note), not a check: it runs only when
selected with `-k measure` (`sh scripts/pod_pytest.sh B-84 tests/r2/test_b84_crispr_parallel.py -k measure -s`).
"""

from __future__ import annotations

import dataclasses
import hashlib
import json
import math
import os
import random
import resource
import shutil
import signal
import subprocess
import sys
import threading
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
import pytest
import yaml

from biobox import catalog, fasta, ids, runstep
from biobox import profile as host_profile
from biobox import stage as bs
from biobox.l0seq import SourceObject, ingest
from biobox.l0seq.inputs import GenomeInput, write_genome_input
from biobox.l1 import crispr

sys.path.insert(0, str(Path(__file__).parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "r1"))
import test_build_stage as c04  # noqa: E402
import test_builders_out as c08  # noqa: E402
import test_crispr_plant as plant  # noqa: E402
from test_crispr_build_stage import direct, name  # noqa: E402,F401  (the E-12 fixtures)

pytestmark = [pytest.mark.r2, pytest.mark.covers("B-84")]
MINCED = shutil.which("minced")
needs_minced = pytest.mark.skipif(MINCED is None, reason="minced (MinCED) not on PATH; it is in the bio-box image, "
                                                         "not in GitHub Actions")
needs_build = pytest.mark.skipif(MINCED is None or c08.MMSEQS is None,
                                 reason="build-stage --crispr needs MinCED and MMseqs2 (in the image)")
REPO = Path(__file__).resolve().parents[2]
PROFILES = REPO / "profiles"
NOON = c08.NOON_MONDAY  # the test profile's day cap (4)
IDLE = runstep.CpuUse(window_s=5.0)  # no other user computes, nothing else of ours runs
TIMEOUT = 300.0  # seconds a poll waits for a condition before the test fails


# --- 1. the profile field ------------------------------------------------------------------------------------------


def _build(threads: int | None = None, scan_cpus: int | None = None, crispr_: bool = True) -> bs.Build:
    return bs.Build(root=Path("/r"), stage="S", genomes=Path("g.json"), objects=Path("o.json"), threads=threads,
                    scan_cpus=scan_cpus, crispr=crispr_,
                    libraries=(bs.Library("pfam", "38.2", Path("pfam.hmm"), "gathering"),))


def _cpus_args(prof: host_profile.Profile, b: bs.Build) -> dict[str, str]:
    """The `--cpus` of each CRISPR step of `b`'s plan."""
    return {s.name: s.argv[s.argv.index("--cpus") + 1] for s in bs.steps(prof, b)
            if s.check in ("crispr", "crispr-cas")}


@needs_minced  # the step names hold MinCED's version
def test_b84_without_the_field_every_profile_keeps_the_scan_cpus_rule():
    seen = []
    for path in sorted(PROFILES.glob("*.yaml")):
        prof = host_profile.load(path)
        if prof.crispr_cpus is not None:
            continue
        seen.append(path.name)
        for threads in (1, 3, 40):
            for scan in (None, 2, 8):
                b = _build(threads, scan)
                want = min(threads, scan if scan is not None else bs.DEFAULT_SCAN_CPUS)
                assert bs.crispr_cpus(prof, b) == want, (path.name, threads, scan)
                assert set(_cpus_args(prof, b).values()) == {str(want)}, (path.name, threads, scan)
    assert "wilkcomp02.yaml" in seen  # the pod's profile


@needs_minced
def test_b84_the_field_sets_the_crispr_steps_process_count_at_most_the_threads(tmp_path):
    prof = host_profile.load(PROFILES / "oci_bm_opt3.yaml")
    c = prof.crispr_cpus
    # a count of the profile's own, within the host's threads; 4 on oci_bm_opt3 at the PI's word (2026-12-08, the
    # measured 1.10x of the estimate at 4 against 1.29-1.33x at 16), equal to the wave's --scan-cpus by choice
    assert isinstance(c, int) and 1 <= c <= prof.max_threads_day
    for scan in (None, 4):
        assert bs.crispr_cpus(prof, _build(72, scan)) == c
        assert set(_cpus_args(prof, _build(72, scan)).values()) == {str(c)}
        assert bs.crispr_cpus(prof, _build(c - 1, scan)) == c - 1  # at most --threads
    # the other scans keep --scan-cpus
    assert bs.ncrna_cpus(prof, _build(72, 4)) == 4
    # a profile file with the field loads; a wrong type or a count below 1 is refused
    base = yaml.safe_load((PROFILES / "oci_bm_opt3.yaml").read_text())
    for value, ok in ((3, True), (None, True), (True, False), ("8", False)):
        p = tmp_path / f"p-{value}.yaml"
        p.write_text(yaml.safe_dump({**base, "crispr_cpus": value}))
        if ok:
            assert host_profile.load(p).crispr_cpus == value
        else:
            with pytest.raises(ValueError, match="crispr_cpus"):
                host_profile.load(p)
    with pytest.raises(ValueError, match="crispr_cpus"):
        bs.crispr_cpus(dataclasses.replace(prof, crispr_cpus=0), _build(72))


# --- 2. parallel feeding ------------------------------------------------------------------------------------------

_ACGT = np.frombuffer(b"ACGT", dtype=np.uint8)


def _pool() -> np.ndarray:
    """The micro-S0 fixture's three genomes (lambda, M. genitalium, T4; 0.8 Mbp), upper case, end to end."""
    seq = b"".join(r.seq.upper() for f in sorted(c08.FIX.glob("*.fna.gz")) for r in fasta.iter_records(f))
    return np.frombuffer(seq, dtype=np.uint8)


def synthetic_contigs(n_bases: int, seed: int, *, plant_every: int = 50, circ_every: int = 97):
    """MAG-like contigs of about `n_bases` bases in all, one at a time as (sequence, circular): pieces of the fixture's
    genomes (lengths log-normal, median 4 kb, from 1 to 200 kb; the mean 6.6 kb, as GRARE1's 7.0 kb, *derived*) with 3%
    random substitutions, so every contig is distinct; every `plant_every`-th holds a planted array of 4 to 8 repeats
    (`test_crispr_plant`), every `circ_every`-th (from the second) is circular. Fixed seeds."""
    rng = np.random.default_rng(seed)
    prng = random.Random(seed)
    pool = _pool()
    ring = np.concatenate([pool, pool])
    total, k = 0, 0
    while total < n_bases:
        n = int(min(200_000, max(1_000, rng.lognormal(math.log(4_000), 1.0))))
        at = int(rng.integers(0, len(pool)))
        s = ring[at:at + n].copy()
        hit = rng.random(n) < 0.03
        s[hit] = _ACGT[rng.integers(0, 4, int(hit.sum()))]
        seq = s.tobytes()
        if k % plant_every == 0:
            block, _ = plant.array_block(prng, plant.REPEAT_IF, 4 + k % 5)
            p = prng.randrange(0, len(seq))
            seq = seq[:p] + block + seq[p:]
        yield seq, k % circ_every == 1
        total += len(seq)
        k += 1


def mag_stage(base: Path, n_bases: int, seed: int = 84, genome_contigs: int = 100) -> dict:
    """A root with stage `E` (every 211th contig, stored first: DEC-26) and stage `M` (all the contigs, in genomes of
    `genome_contigs` contigs; the first contig of the second genome is also in the first: DEC-27)."""
    base.mkdir(parents=True)
    root, objs = base / "root", base / "obj"
    objs.mkdir()
    cus, circ, held, flank = [], set(), [], 0
    with open(objs / "m.fna", "wb") as m, open(objs / "e.fna", "wb") as e:
        for k, (seq, c) in enumerate(synthetic_contigs(n_bases, seed)):
            rec = b"\n".join(fasta.format_record(f"c{k}", seq, 80)) + b"\n"
            m.write(rec)
            cu = ids.contig_uid(seq)
            cus.append(cu)
            if c:
                circ.add(cu)
            if k % 211 == 5:
                e.write(rec)
                held.append(cu)
            elif c:
                flank += 2 * min(crispr.CIRC_FLANK, len(seq))  # the wrap-flank bases M's scan writes (card B-53)
    src = [SourceObject(objs / "e.fna", "synthetic", "1", "INSDC (public)", True)]
    ingest(src, root, "E", tmp=base)
    write_genome_input(root, "E", [GenomeInput((cu,), 11, circular=(cu,) if cu in circ else ()) for cu in held])
    ingest([SourceObject(objs / "m.fna", "synthetic", "1", "INSDC (public)", True)], root, "M", tmp=base)
    genomes = []
    for j in range(0, len(cus), genome_contigs):
        g = cus[j:j + genome_contigs] + (cus[genome_contigs:genome_contigs + 1] if j == 0 else [])
        genomes.append(GenomeInput(tuple(g), 11, circular=tuple(cu for cu in g if cu in circ)))
    write_genome_input(root, "M", genomes)
    shutil.rmtree(objs)
    return {"root": root, "contigs": len(cus), "circular": len(circ), "held": len(held), "flank": flank}


def digests(root: Path) -> dict[str, str]:
    return {p.relative_to(root).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(Path(root).rglob("*")) if p.is_file()}


def _rows(out: Path, top: str) -> int:
    return sum(pq.ParquetFile(p).metadata.num_rows for p in sorted(Path(out).rglob("*.parquet"))
               if p.relative_to(out).parts[:2] == ("l1", top))


@pytest.fixture(scope="module")
def mags(tmp_path_factory):
    return mag_stage(tmp_path_factory.mktemp("b84-mags") / "w", 30_000_000)


@needs_minced
@pytest.mark.covers("B-84", "MR-01")
def test_b84_cpus_1_and_16_feed_in_that_many_processes_and_give_the_same_bytes(mags, tmp_path):
    root = mags["root"]
    got = {}
    for cpus in (1, 16):
        out = tmp_path / f"out-{cpus}"
        res = crispr.run(root, "M", cpus, tmp=tmp_path / "scratch", out=out, seq_stages=["E"], batch_bases=1_000_000)
        assert res["feeders"] == cpus  # the contigs were read and searched in that many worker processes
        got[cpus] = (digests(out), res)
        assert _rows(out, "crispr") > 0 and _rows(out, "feature") > 0
    (d1, r1), (d16, r16) = got[1], got[16]
    assert len(d1) == 3  # feature, l1_crispr, ledger
    assert d1 == d16
    for k in ("contigs", "bases", "arrays", "repeats", "spacers", "rejected", "skipped_contigs"):
        assert r1[k] == r16[k], k
    assert r1["arrays"] >= mags["contigs"] // 50 - mags["held"]  # the planted arrays (MinCED may find more)
    assert len(r1["skipped_contigs"]) == mags["held"] + 1  # DEC-26 and the DEC-27 contig


# --- 3. the default CRISPR step beside gene calling ----------------------------------------------------------------

THREADS, BESIDE = 4, 2  # the build's --threads (the test profile's day cap) and the profile's crispr_cpus


def beside_build(direct, root: Path, scratch: Path) -> bs.Build:
    return dataclasses.replace(c04.build_of(direct, root), crispr=True, threads=THREADS, tmp=scratch)


def beside_profile(direct, tmp: Path) -> host_profile.Profile:
    return dataclasses.replace(direct["prof"], crispr_cpus=BESIDE, tmp=str(tmp))


def check_same_as_sequential(sequential: Path, root: Path) -> None:
    """Every published file (ledgers and `l0_manifest` among them) equals the sequential build's, byte for byte; the
    release manifest too, but for the root it names (it and the catalog hold the root's path)."""
    got, want = c08.tree(root), c08.tree(sequential)
    assert sorted(got) == sorted(want)
    assert c08.data(got) == c08.data(want)
    assert any(k.startswith("l0/l0_manifest/") for k in got)
    assert any(k.startswith(f"ledger/stage=S0/step={name()}/") for k in got)
    c08.check_manifest(root, c04.REL, catalog.read_manifest(catalog.manifest_path(sequential, c04.REL)))


def fixed_runner(prof_, root_, stage, step, cmd, **kw):
    """run-step at a fixed hour and load, as `test_build_stage.runner`."""
    return runstep.run_step(prof_, root_, stage, step, cmd, clock=lambda: NOON, load=lambda: 0.0, **kw)


@pytest.fixture(scope="module")
def sequential(direct, tmp_path_factory):
    """The stage and release built with `--crispr` at `THREADS` threads by a profile without `crispr_cpus`: every
    step in its slot, one at a time, as before the card."""
    base = tmp_path_factory.mktemp("b84-sequential")
    root, seen = base / "root", []
    assert direct["prof"].crispr_cpus is None
    assert bs.build_stage(direct["prof"], beside_build(direct, root, base / "scratch"), run=fixed_runner,
                          clock=lambda: NOON, cpu=lambda: IDLE, load=lambda: 0.0, _hook=seen.append) == 0
    k = seen.index("after:genecall")
    assert seen[k:k + 3] == ["after:genecall", "after:features", f"after:{name()}"]
    return root


@needs_build
@pytest.mark.covers("B-84", "D-01", "D-03")
def test_b84_the_crispr_step_runs_beside_genecall_within_the_threads_and_the_files_equal_the_sequential_build(
        direct, sequential, tmp_path):
    prof = beside_profile(direct, tmp_path / "ptmp")
    root = tmp_path / "root"
    started, spans, lock = threading.Event(), {}, threading.Lock()
    crispr_step = name()

    def runner(prof_, root_, stage, step, cmd, **kw):
        if step == crispr_step:  # held until gene calling has started: a sequential build never gets past this
            assert started.wait(TIMEOUT), f"{step} launched, but genecall never started beside it"
        if step == "genecall":
            started.set()
        t0 = time.monotonic()
        code = fixed_runner(prof_, root_, stage, step, cmd, **kw)
        with lock:
            spans[step] = (t0, time.monotonic(), kw.get("threads"), list(cmd))
        return code

    b = beside_build(direct, root, tmp_path / "scratch")
    assert bs.build_stage(prof, b, run=runner, clock=lambda: NOON, cpu=lambda: IDLE, load=lambda: 0.0) == 0
    gc, cr, igr = spans["genecall"], spans[crispr_step], spans["igr"]
    assert cr[0] < gc[1] and gc[0] < cr[1]  # the two ran at once
    assert igr[0] >= max(gc[1], cr[1])  # igr waits for both
    assert cr[2] == BESIDE and gc[2] == THREADS - BESIDE  # their threads come out of the same allowance
    assert gc[3][gc[3].index("--workers") + 1] == str(THREADS - BESIDE)
    assert cr[3][cr[3].index("--cpus") + 1] == str(BESIDE)
    assert all(s[2] == THREADS for k, s in spans.items() if k not in ("genecall", crispr_step))
    check_same_as_sequential(sequential, root)


DRIVER = r"""
import json, sys
from datetime import datetime
from pathlib import Path
from biobox import profile, runstep
from biobox import stage as bs
a = json.loads(sys.argv[1])
b = bs.Build(root=Path(a["root"]), stage="S0", release=a["release"], stages=("S0",), genomes=Path(a["genomes"]),
             objects=Path(a["objects"]), libraries=(bs.Library("test", "1", Path(a["lib"]), "gathering"),),
             threads=a["threads"], crispr=True, tmp=Path(a["scratch"]))
noon = datetime(2026, 11, 9, 12, 0)
sys.exit(bs.build_stage(profile.load(a["profile"]), b, clock=lambda: noon,
                        cpu=lambda: runstep.CpuUse(window_s=5.0), load=lambda: 0.0))
"""


def _ours(mark: str) -> list[int]:
    """Processes whose command line names `mark` (this test's directory), other than this one."""
    out = []
    for p in Path("/proc").iterdir():
        if not p.name.isdigit() or int(p.name) == os.getpid():
            continue
        try:
            if mark.encode() in (p / "cmdline").read_bytes():
                out.append(int(p.name))
        except OSError:
            pass
    return out


def _kill_all(mark: str) -> bool:
    """SIGKILL every process `_ours(mark)` finds; True when none is left."""
    for q in _ours(mark):
        try:
            os.kill(q, signal.SIGKILL)
        except ProcessLookupError:
            pass
    return not _ours(mark)


def _poll(cond, timeout: float = TIMEOUT) -> bool:
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        if cond():
            return True
        time.sleep(0.05)
    return cond()


@needs_build
@pytest.mark.skipif(not Path("/proc/self/cmdline").exists(), reason="finds the build's processes in /proc (Linux)")
@pytest.mark.covers("B-84", "D-03")
def test_b84_killed_while_genecall_and_crispr_both_run_the_next_call_publishes_the_same_bytes(
        direct, sequential, tmp_path):
    prof = beside_profile(direct, tmp_path / "ptmp")
    prof_file = tmp_path / "profile.yaml"
    prof_file.write_text(yaml.safe_dump(dataclasses.asdict(prof), sort_keys=True))
    root, scratch, w = tmp_path / "root", tmp_path / "scratch", direct["work"]
    args = json.dumps({"root": str(root), "release": c04.REL, "genomes": str(w.genomes("S0")),
                       "objects": str(w.objects("S0")), "lib": str(w.lib), "threads": THREADS,
                       "scratch": str(scratch), "profile": str(prof_file)})
    # a java that waits 3 s before each call, so the CRISPR step is still running when gene calling is
    java = crispr._tool()[0]
    slow = tmp_path / "slowjava"
    (slow / "bin").mkdir(parents=True)
    (slow / "bin" / "java").write_text(f"#!/bin/sh\nsleep 3\nexec {java} \"$@\"\n")
    (slow / "bin" / "java").chmod(0o755)
    env = dict(os.environ, JAVA_HOME=str(slow))
    log = tmp_path / "killed.log"
    runs = root / "runs" / "stage=S0"
    cr = name()
    with open(log, "wb") as err:
        p = subprocess.Popen([sys.executable, "-c", DRIVER, args], env=env, start_new_session=True,
                             stdout=subprocess.DEVNULL, stderr=err)
    try:
        both = _poll(lambda: (scratch / "S0.genecall").is_dir() and (scratch / f"S0.{cr}").is_dir()
                     and p.poll() is None)
        assert both, f"genecall and {cr} never ran at once (exit {p.poll()}): {log.read_text()[-4000:]}"
        assert not (runs / "genecall.json").exists() and not (runs / f"{cr}.json").exists()
        os.killpg(p.pid, signal.SIGKILL)
        assert _poll(lambda: _kill_all(str(tmp_path)), 60), "processes of the killed build are left"
    finally:
        if p.poll() is None:
            os.killpg(p.pid, signal.SIGKILL)
        p.wait()
    assert not (runs / f"{cr}.json").exists() and not (root / "l1" / "crispr").exists()  # nothing of it published
    q = subprocess.run([sys.executable, "-c", DRIVER, args], capture_output=True, text=True, timeout=1800)
    assert q.returncode == 0, q.stderr[-4000:]
    check_same_as_sequential(sequential, root)


# --- the measurement (step 1 and the note): run only with -k measure -----------------------------------------------

MEASURE_BASES = 800_000_000  # 16 batches of crispr.BATCH_BASES: enough for 16 MinCED processes at once


@needs_minced
def test_b84_measure_crispr_cores(tmp_path_factory, monkeypatch, request):
    if "measure" not in (request.config.getoption("keyword") or ""):
        pytest.skip("the card's measurement: run with -k measure")
    base = tmp_path_factory.mktemp("b84-measure")
    t0 = time.perf_counter()
    stage = mag_stage(base / "w", MEASURE_BASES)
    print(json.dumps({"fixture": {k: v for k, v in stage.items() if k != "root"},
                      "build_s": round(time.perf_counter() - t0, 1)}), flush=True)
    marks: dict = {}
    real_scan, real_publish, real_store = crispr._scan, crispr._publish, crispr.SeqStore

    class TimedStore(real_store):  # the reading thread's time in SeqStore.get (where the scan reads in this process)
        def get(self, *a, **k):
            c0 = time.thread_time()
            try:
                return super().get(*a, **k)
            finally:
                marks["get_cpu"] = marks.get("get_cpu", 0.0) + time.thread_time() - c0

    def scan(*a, **k):
        w0, c0 = time.perf_counter(), time.thread_time()
        try:
            return real_scan(*a, **k)
        finally:
            marks["scan_wall"], marks["scan_main_cpu"] = time.perf_counter() - w0, time.thread_time() - c0

    def publish(*a, **k):
        w0 = time.perf_counter()
        try:
            return real_publish(*a, **k)
        finally:
            marks["publish_wall"] = time.perf_counter() - w0

    monkeypatch.setattr(crispr, "_scan", scan)
    monkeypatch.setattr(crispr, "_publish", publish)
    monkeypatch.setattr(crispr, "SeqStore", TimedStore)
    digest = None
    for cpus in (1, 4, 16):
        marks.clear()
        out, scratch = base / f"out-{cpus}", base / f"scratch-{cpus}"
        load = os.getloadavg()
        s0, c0 = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
        w0 = time.perf_counter()
        res = crispr.run(stage["root"], "M", cpus, tmp=scratch, out=out, seq_stages=["E"])
        wall = time.perf_counter() - w0
        s1, c1 = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
        own = (s1.ru_utime + s1.ru_stime) - (s0.ru_utime + s0.ru_stime)
        kids = (c1.ru_utime + c1.ru_stime) - (c0.ru_utime + c0.ru_stime)
        d = digests(out)
        digest = d if digest is None else digest
        print(json.dumps({
            "cpus": cpus, "wall_s": round(wall, 2), "cpu_min": round((own + kids) / 60, 3),
            "cores": round((own + kids) / wall, 2), "self_cpu_min": round(own / 60, 3),
            "children_cpu_min": round(kids / 60, 3), "scan_wall_s": round(marks.get("scan_wall", 0), 2),
            "scan_main_thread_cpu_s": round(marks.get("scan_main_cpu", 0), 2),
            "main_thread_share_of_scan": round(marks.get("scan_main_cpu", 0) / max(marks.get("scan_wall", 1), 1e-9), 3),
            "main_thread_seqstore_get_cpu_s": round(marks.get("get_cpu", 0), 2),
            "publish_wall_s": round(marks.get("publish_wall", 0), 2), "loadavg_before": load,
            "same_bytes_as_cpus_1": d == digest,
            "result": {k: res[k] for k in ("contigs", "bases", "batches", "arrays", "feeders") if k in res},
            "estimate_cpu_min": round(bs.crispr_cpu_min(res["bases"], stage["flank"], contigs=res["contigs"]), 3)}),
              flush=True)
        shutil.rmtree(out)
        shutil.rmtree(scratch, ignore_errors=True)
    shutil.rmtree(base)
