"""Ring R2: over-budget `pack build --parts` splits `unique` and `assemble` into bounded-CPU sub-processes (card W-46).

Verifies (AGENTS §4.1, §4.3, §5.1, §7.2):
(a) Byte-for-byte pack identity (`sha256` of every shard, meta file, model, manifest, verification record, and
    `pack_id`) against one-process `pack.build` when both `unique` (`u >= 2`) and `assemble` (`B >= 2`, multi-group
    `write-*` with `<= 8` shards per group) are sharded — across `world` (micro-S0 + domain library), `syn`
    (`synth_scale.py` at 10 copies + second stage `S1` with duplicate/updated `protein_uid`s), and a protein-only
    empty-region root.
(b) `parts_refusal` no longer refuses over-budget `unique` or `assemble` (including `r26.11.4` and `r26.12.2+`
    exact counts), every planned sub-process has `estimate_cpu_min <= SHARD_MARGIN * cpu_min_per_process`, and
    uncuttable single-contig or under-partitioned region parts still refuse cleanly.
(c) `STOP` (`exit 75`), `SIGTERM` (`exit 143`), and `SIGKILL` (`exit 137`) across Wave 1 (`unique-*`, `dark_orf-*`),
    Wave 2 (`merge-*`), Wave 3 (`write-*`, `meta-*`, `models`), and Wave 4 (`finalize`) leave nothing in `packs`,
    clean or recover dot-temps, reclaim intermediate bucket/merge files per wave, re-run only unfinished steps, and
    finish to the exact one-process `pack_id` with `wdir` removed.
(d) Within-budget `unique` and `assemble` keep the exact `W-35` single-`unique` / single-`assemble` plan.
(e) `fastz.ShardWriter(..., start_shard=...)` and fast sorted-stream `_count_source("unique")` (zero scratch writes
    on sorted multi-stage `protein_seq`, clean fallback to `_Sorter` when unsorted).
"""

from __future__ import annotations

import contextlib
import dataclasses
import hashlib
import io as stdio
import json
import random
import runpy
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from biobox import catalog, cli, ids, io, profile
from biobox.l1 import igr
from biobox.l1.genecall import GENE_CALL_VERSION as V
from biobox.registry.schemas import table
from biobox.search import fastz, pack

sys.path.insert(0, str(Path(__file__).parent))
import test_micro_s0_l3 as micro  # noqa: E402

pytestmark = [pytest.mark.r2, pytest.mark.covers("W-46", "W-35", "C-12", "D-01")]

REPO = Path(__file__).resolve().parents[2]
REL = micro.REL
SYN = "rS0.syn"
PROT_REL = "rProtOnly.1"
_AA = "ACDEFGHIKLMNPQRSTVWY"


def ALLOW(threads: int) -> int:
    return 16


def _profile(d: Path, cpu_min: int = 300) -> Path:
    data = {
        "max_threads_day": 4,
        "max_threads_night": 4,
        "mem_scope": "4G",
        "tmp": str(d / "ptmp"),
        "durable": str(d / "durable"),
        "bulk": str(d / "bulk"),
        "nice_monolithic": 19,
        "nice_fanout": 15,
        "day_start_hour": 8,
        "day_end_hour": 20,
        "cpu_min_per_process": cpu_min,
        "small_file_floor_bytes": 1000,
        "require_mem_cap": False,
    }
    path = d / "profile.yaml"
    path.write_text(json.dumps(data))
    return path


def _files(pdir: Path) -> dict[str, str]:
    return {
        p.relative_to(pdir).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(pdir.rglob("*"))
        if p.is_file()
    }


def _empty(d: Path) -> bool:
    return not d.exists() or not any(d.iterdir())


def _poll(pred, timeout: float = 120.0) -> bool:
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if pred():
            return True
        time.sleep(0.05)
    return False


def _subprocess_runner(launched: list[str], after=None):
    def run(prof, root, stage, step, cmd, *, threads):
        launched.append(step)
        code = subprocess.run(list(cmd), check=False).returncode
        code = code if code >= 0 else 128 - code
        if code == 0 and after is not None:
            after(step)
        return code

    return run


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    """Micro-S0 world with IGRs and HMM library, plus one-process packs at default and small shard sizes."""
    d = tmp_path_factory.mktemp("w46world")
    root = d / "a"
    circ = micro.build(root)
    igr.run(root, "S0", circ)
    hmm = d / "a.hmm"
    small = 3_000  # forces >=18 shards on unique & dark_orf so write-*-of-G spans >=3 groups of <=8 shards
    man_small = pack.build(root, REL, models={"test-1": hmm}, shard_text_bytes=small, packs=d / "one_small")
    files_small = _files(pack.pack_dir(d / "one_small", REL, man_small["pack_id"]))
    assert sum(1 for s in man_small["shards"] if s["target"] == "dark_orf") >= 18
    assert sum(1 for s in man_small["shards"] if s["target"] == "unique") >= 18
    return root, hmm, small, man_small["pack_id"], files_small


@pytest.fixture(scope="module")
def syn_multi(tmp_path_factory):
    """`synth_scale.py` at 10 copies (30 contigs) extended with stage S1 carrying shared & overridden protein_uids."""
    d = tmp_path_factory.mktemp("w46syn")
    script = REPO / "scripts/stress/synth_scale.py"
    argv = sys.argv
    sys.argv = [str(script), str(REPO), str(d), "10", "--shard-bases", str(2**26), "--seed", "1"]
    try:
        with contextlib.redirect_stdout(stdio.StringIO()):
            g = runpy.run_path(str(script), run_name="__main__")
    finally:
        sys.argv = argv
    g["con"].close()
    root = Path(g["root"])
    igr.run(root, "S0")

    # Add stage S1 with duplicate protein_uids (some identical, some with trailing '*' or overridden sequence)
    # plus brand-new proteins across the 16-byte uid range, then redefine release to ["S0", "S1"].
    rf0 = catalog.ReleaseFiles.of(root, SYN)
    s0_rows = []
    for f in rf0.table("protein_seq", gene_call_version=V):
        s0_rows.extend(pq.read_table(f).to_pylist())
    rng = random.Random(46)
    picked = rng.sample(s0_rows, min(40, len(s0_rows)))
    s1_rows = []
    for idx, r in enumerate(picked):
        seq = r["seq"] + ("*" if idx % 2 == 0 else "A")
        s1_rows.append({
            "protein_uid": r["protein_uid"],
            "protein_digest": ids.raw_digest(seq.encode("ascii")),
            "length": len(seq),
            "seq": seq,
        })
    for idx in range(60):
        seq = "M" + "".join(rng.choice(_AA) for _ in range(80 + idx)) + ("*" if idx % 3 == 0 else "")
        u = ids.protein_uid(seq.rstrip("*"))
        if all(x["protein_uid"] != u for x in s1_rows):
            s1_rows.append({
                "protein_uid": u,
                "protein_digest": ids.raw_digest(seq.encode("ascii")),
                "length": len(seq),
                "seq": seq,
            })
    s1_rows.sort(key=lambda r: r["protein_uid"])
    s1_out = root / f"l0seq/protein_seq/gene_call_version={V}/stage=S1/protein_prefix=all/part-00000.parquet"
    io.write_table(pa.Table.from_pylist(s1_rows, schema=table("protein_seq").schema), table("protein_seq"), s1_out)
    # Define cumulative release rS0.syn2 over ["S0", "S1"] (never rewriting rS0.syn's release_def)
    syn2 = "rS0.syn2"
    catalog.define_release(root, syn2, ["S0", "S1"])

    small = 25_000
    man = pack.build(root, syn2, shard_text_bytes=small, packs=d / "one")
    return root, syn2, small, man["pack_id"], _files(pack.pack_dir(d / "one", syn2, man["pack_id"]))


@pytest.fixture(scope="module")
def prot_only(tmp_path_factory):
    """Protein-only root (no `seq_locator`, 0 IGRs, 0 dark ORFs) across 3 stages with duplicate `protein_uid`s."""
    d = tmp_path_factory.mktemp("w46prot")
    root = d / "root"
    rng = random.Random(460)
    schema = table("protein_seq").schema
    base_uids = [((k * ((1 << 128) // 300)) + rng.randrange(1000)).to_bytes(16, "big") for k in range(300)]
    for stage_idx, sname in enumerate(("S0", "S1", "S2")):
        rows = []
        subset = base_uids[stage_idx * 60 : (stage_idx + 2) * 90]
        for j, u in enumerate(subset):
            seq = "M" + "".join(rng.choice(_AA) for _ in range(50 + (j % 40))) + ("*" if (j + stage_idx) % 2 == 0 else "")
            rows.append({
                "protein_uid": u,
                "protein_digest": ids.raw_digest(seq.encode("ascii")),
                "length": len(seq),
                "seq": seq,
            })
        rows.sort(key=lambda r: r["protein_uid"])
        out = root / f"l0seq/protein_seq/gene_call_version={V}/stage={sname}/protein_prefix=all/part-00000.parquet"
        io.write_table(pa.Table.from_pylist(rows, schema=schema), table("protein_seq"), out, row_group_rows=32)
    catalog.define_release(root, PROT_REL, ["S0", "S1", "S2"])
    small = 4_000
    man = pack.build(root, PROT_REL, shard_text_bytes=small, packs=d / "one")
    return root, small, man["pack_id"], _files(pack.pack_dir(d / "one", PROT_REL, man["pack_id"]))


def _force_split_rates(monkeypatch, root: Path, release: str) -> None:
    """Scale `unique` and `assemble` rates to `release` so `cpu_min = 4` (`lim = 3.2`) produces `U = 2` unique parts
    and `B = 5..9` assembly buckets without spawning hundreds of tiny buckets on `syn`."""
    c = pack.release_counts(root, release)
    monkeypatch.setattr(pack, "UNIQUE_CPU_MIN_PER_M_ROWS", 4.5 / (c.proteins / 1e6))
    monkeypatch.setattr(pack, "ASSEMBLE_CPU_MIN_PER_GBP", 3.6 / (c.bases / 1e9))


# --- (e) ShardWriter start_shard & _count_source("unique") -----------------------------------------------------------


def test_w46_shard_writer_start_shard_and_exact_cut_planner(tmp_path):
    """`ShardWriter(..., start_shard=k)` names `part-k...`, and NumPy shard-cut planning matches `ShardWriter`
    across empty, exact-boundary, oversized-single-record, and multi-chunk inputs."""
    w = fastz.ShardWriter(tmp_path / "sh", ".faa.zst", shard_text_bytes=90, start_shard=5)
    recs = [(i.to_bytes(16, "big").hex(), "M" * length) for i, length in enumerate([10, 45, 20, 120, 5, 50, 4])]
    for name, seq in recs:
        w.write(name, seq)
    shards = w.close()
    assert [s["path"].name for s in shards] == [f"part-{5 + i}.faa.zst" for i in range(len(shards))]

    # Compare _cuts_from_lengths against ShardWriter across tricky limits
    rng = random.Random(7)
    big_recs = [(i.to_bytes(16, "big").hex(), "A" * rng.choice([1, 15, 64, 65, 130, 300])) for i in range(250)]
    lengths = np.asarray([len(n) + len(s) + 3 for n, s in big_recs], dtype="<u4")
    lpath = tmp_path / "lengths.bin"
    lpath.write_bytes(lengths.tobytes())
    for limit in (50, 100, 195, 500, 100_000):
        sw = fastz.ShardWriter(tmp_path / f"lim_{limit}", ".faa.zst", shard_text_bytes=limit)
        for n, s in big_recs:
            sw.write(n, s)
        oracle = sw.close()
        cuts = pack._cuts_from_lengths([lpath], limit, chunk_elems=17)
        assert [(idx, hi - lo) for idx, lo, hi in cuts] == [(i, s["n_seq"]) for i, s in enumerate(oracle)]
        assert cuts[0][1] == 0 and cuts[-1][2] == len(big_recs)
        assert all(cuts[i][2] == cuts[i + 1][1] for i in range(len(cuts) - 1))

    empty_l = tmp_path / "empty.bin"
    empty_l.write_bytes(b"")
    assert pack._cuts_from_lengths([empty_l], 100) == [(0, 0, 0)]


def test_w46_count_source_unique_streams_sorted_without_scratch_and_falls_back_on_unsorted(tmp_path, monkeypatch):
    """`_count_source('unique')` counts distinct 16-byte `protein_uid`s across multi-stage sorted Parquet files
    with zero scratch files written, and falls back cleanly to `_Sorter` when any file is unsorted."""
    monkeypatch.setattr(pack, "RUN_ROWS", 50)  # forces _Sorter to spill if used
    root = tmp_path / "root"
    rng = random.Random(99)
    pool = [rng.randbytes(16) for _ in range(180)]
    # Include boundary values 0x00..00 and 0xff..ff and adjacent uids differing only in low bit
    pool.extend([b"\x00" * 16, b"\xff" * 16, (1 << 64).to_bytes(16, "big"), ((1 << 64) + 1).to_bytes(16, "big")])
    expected_uids: set[bytes] = set()
    for s_idx, stage_name in enumerate(("S0", "S1", "S2", "S3")):
        chosen = [rng.choice(pool) for _ in range(120)]
        chosen.extend(chosen[:15])  # intra-file duplicates spanning row groups
        chosen.sort()
        expected_uids.update(chosen)
        rows = [
            {"protein_uid": u, "protein_digest": b"\x11" * 32, "length": 10, "seq": "M" * 10}
            for u in chosen
        ]
        p = root / f"l0seq/protein_seq/gene_call_version={V}/stage={stage_name}/protein_prefix=all/part-00000.parquet"
        io.write_table(pa.Table.from_pylist(rows, schema=table("protein_seq").schema), table("protein_seq"), p,
                       row_group_rows=25)
    catalog.define_release(root, "rCnt.1", ["S0", "S1", "S2", "S3"])
    rf = catalog.ReleaseFiles.of(root, "rCnt.1")
    scratch = tmp_path / "ro_scratch"
    scratch.mkdir()
    scratch.chmod(0o555)  # proves sorted fast-path creates ZERO files in scratch even when rows >> RUN_ROWS
    try:
        got = pack._count_source(rf, {"gene_call_version": V}, "unique", tmp_path / "out", scratch=scratch)
    finally:
        scratch.chmod(0o755)
    assert got == len(expected_uids)

    # Now write an unsorted S4 file (violates non-decreasing order in second row group) and verify clean fallback
    unsorted_uids = sorted(rng.sample(pool, 40))
    unsorted_uids[-1], unsorted_uids[-5] = unsorted_uids[-5], unsorted_uids[-1]
    extra_new = b"\xab" * 16
    unsorted_uids.append(extra_new)
    expected_uids.update(unsorted_uids)
    p4 = root / f"l0seq/protein_seq/gene_call_version={V}/stage=S4/protein_prefix=all/part-00000.parquet"
    p4.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(
        pa.Table.from_pylist(
            [{"protein_uid": u, "protein_digest": b"\x22" * 32, "length": 10, "seq": "M" * 10} for u in unsorted_uids],
            schema=table("protein_seq").schema,
        ),
        p4,
        row_group_size=15,
    )
    catalog.define_release(root, "rCnt.2", ["S0", "S1", "S2", "S3", "S4"])
    rf2 = catalog.ReleaseFiles.of(root, "rCnt.2")
    fb_scratch = tmp_path / "fb_scratch"
    fb_scratch.mkdir()
    assert pack._count_source(rf2, {"gene_call_version": V}, "unique", tmp_path / "out", scratch=fb_scratch) == len(
        expected_uids
    )
    assert list(fb_scratch.iterdir()) == []


# --- (b) parts_refusal and per-subprocess budget bounds --------------------------------------------------------------


def test_w46_parts_refusal_splits_r26_11_4_and_multi_tbp_within_budget_and_keeps_region_refusals():
    """Exact `r26.11.4` counts (`assemble = 269.8 > 240.0`) and `r26.12.2+` counts (`unique = 300.05 > 240.0` and
    `assemble = 1,072.65 > 240.0`) plan every sub-process `<= 240.0` CPU-minutes with `parts_refusal == None`,
    while uncuttable single-contig or too-few-parts region builds still refuse."""
    budget = 300
    lim = 0.8 * budget  # 240.0

    # 1. Exact r26.11.4 counts from card W-46
    c_r4 = pack.Counts(proteins=265_093_821, bases=287_033_555_596, contigs=14_472_187, libraries=1)
    assert pack.part_cpu_min("assemble", rows=c_r4.proteins, bases=c_r4.bases, libraries=c_r4.libraries) > lim
    cut_24 = [
        {"lo": None, "hi": None, "empty": False, "contigs": c_r4.contigs // 24, "bases": c_r4.bases // 24 + 1}
        for _ in range(24)
    ]
    procs_r4 = pack._planned_processes(c_r4, cut_24, budget, 24)
    assert pack.parts_refusal(procs_r4, budget, 24) is None
    assert all(p["estimate_cpu_min"] <= lim for p in procs_r4), [p for p in procs_r4 if p["estimate_cpu_min"] > lim]
    assert [p["name"] for p in procs_r4 if p["target"] == "unique"] == ["unique"]  # unique 66.32 <= 240 stays 1 part
    assert any(p["name"].startswith("merge-dark_orf-") for p in procs_r4)
    assert any(p["name"] == "finalize" for p in procs_r4)

    # 2. r26.12.2+ scale: unique = 300.05 > 240.0 AND assemble = 1,072.65 > 240.0
    c_big = pack.Counts(proteins=1_200_000_000, bases=1_100_000_000_000, contigs=50_000_000, libraries=1)
    assert pack.part_cpu_min("unique", rows=c_big.proteins) > lim
    assert pack.part_cpu_min("assemble", rows=c_big.proteins, bases=c_big.bases, libraries=c_big.libraries) > lim
    cut_32 = [
        {"lo": None, "hi": None, "empty": False, "contigs": c_big.contigs // 32, "bases": c_big.bases // 32 + 1}
        for _ in range(32)
    ]
    procs_big = pack._planned_processes(c_big, cut_32, budget, 32)
    assert pack.parts_refusal(procs_big, budget, 32) is None
    assert all(p["estimate_cpu_min"] <= lim for p in procs_big)
    u_names = [p["name"] for p in procs_big if p["target"] == "unique"]
    assert u_names == ["unique-0-of-2", "unique-1-of-2"]

    # 3. Region part over budget with multiple contigs still asks for more --parts
    cut_too_few = [
        {"lo": None, "hi": None, "empty": False, "contigs": c_big.contigs // 4, "bases": c_big.bases // 4}
        for _ in range(4)
    ]
    procs_few = pack._planned_processes(c_big, cut_too_few, budget, 4)
    why_few = pack.parts_refusal(procs_few, budget, 4)
    assert why_few is not None and "give more parts (--parts" in why_few
    assert "unique and the last process" not in why_few

    # 4. Single-contig region part over budget still reports uncuttable single contig
    c_giant = pack.Counts(proteins=100_000, bases=60_000_000_000, contigs=1, libraries=0)
    cut_one = [{"lo": None, "hi": None, "empty": False, "contigs": 1, "bases": c_giant.bases}]
    why_one = pack.parts_refusal(pack._planned_processes(c_giant, cut_one, budget, 1), budget, 1)
    assert why_one is not None and "each holds one contig, which no number of parts cuts" in why_one


# --- (a) & (d) Byte-identical pack output across sharded unique + sharded assemble, and W-35 preservation -----------


def test_w46_within_budget_keeps_exact_w35_single_unique_and_single_assemble_plan(world, tmp_path):
    """(d) When `unique <= lim` and `assemble <= lim`, `build_in_parts` launches the exact W-35 steps."""
    root, hmm, small, pid, files = world
    prof = profile.load(_profile(tmp_path, cpu_min=300))
    launched: list[str] = []
    code, man = pack.build_in_parts(
        root, REL, models={"test-1": hmm}, shard_text_bytes=small, packs=tmp_path / "packs",
        prof=prof, parts=2, jobs=2, allow=ALLOW, run=_subprocess_runner(launched),
    )
    assert code == 0 and man["pack_id"] == pid
    assert launched == ["unique", "igr-0-of-2", "igr-1-of-2", "dark_orf-0-of-2", "dark_orf-1-of-2", "assemble"]
    assert _files(pack.pack_dir(tmp_path / "packs", REL, pid)) == files


@pytest.mark.parametrize("n,jobs", [(2, 1), (3, 3)])
def test_w46_sharded_unique_and_sharded_assemble_match_one_process_on_world(
    world, tmp_path, monkeypatch, n, jobs
):
    """(a) `world` built with `u >= 2` unique parts and sharded `assemble` (`B >= 3`, multiple `write-*-of-G` groups
    of `<= 8` shards) produces 100% byte-identical files and `pack_id` to one-process `pack.build`."""
    root, hmm, small, pid, want_files = world
    _force_split_rates(monkeypatch, root, REL)
    prof = profile.load(_profile(tmp_path, cpu_min=4))
    launched: list[str] = []
    code, man = pack.build_in_parts(
        root, REL, models={"test-1": hmm}, shard_text_bytes=small, packs=tmp_path / "packs",
        prof=prof, parts=n, jobs=jobs, allow=ALLOW, run=_subprocess_runner(launched),
    )
    assert code == 0 and man["pack_id"] == pid
    assert sum(1 for s in launched if s.startswith("unique-") and "-of-" in s) >= 2
    assert sum(1 for s in launched if s.startswith("merge-dark_orf-")) >= max(2, n)
    assert sum(1 for s in launched if s.startswith("write-dark_orf-")) >= 3  # >18 shards -> >=3 groups of <=8
    assert "meta-igr" in launched and "meta-dark_orf" in launched
    assert any(s == "models" or s.startswith("models-") for s in launched)
    assert launched[-1] == "finalize"
    assert "assemble" not in launched
    pdir = pack.pack_dir(tmp_path / "packs", REL, pid)
    assert _files(pdir) == want_files
    assert pack.verify(root, REL, min_shard_bytes=0, packs=tmp_path / "packs", scratch=tmp_path / "vs") == []
    work_rel = tmp_path / "ptmp" / "scratch" / "pack" / f"release={REL}"
    assert _empty(work_rel)


def test_w46_sharded_unique_and_assemble_match_one_process_on_syn_and_with_small_sort_caps(
    syn_multi, world, tmp_path, monkeypatch
):
    """(a) Multi-stage `syn` (30 contigs + S1 duplicate/overridden `protein_uid`s) in subprocesses, and `world`
    in-process with tiny sort/row-group caps (`RUN_ROWS=40, FAN_IN=3, MERGE_BATCH=11, META_ROW_GROUP_ROWS=37,
    BATCH_ROWS=7`), match one-process `pack.build` byte-for-byte."""
    s_root, s_rel, s_small, s_pid, s_files = syn_multi
    _force_split_rates(monkeypatch, s_root, s_rel)
    (tmp_path / "s").mkdir(parents=True, exist_ok=True)
    prof_s = profile.load(_profile(tmp_path / "s", cpu_min=4))
    launched_s: list[str] = []
    code, man = pack.build_in_parts(
        s_root, s_rel, shard_text_bytes=s_small, packs=tmp_path / "spacks",
        prof=prof_s, parts=3, jobs=3, allow=ALLOW, run=_subprocess_runner(launched_s),
    )
    assert code == 0 and man["pack_id"] == s_pid
    assert sum(1 for s in launched_s if s.startswith("unique-")) >= 2
    assert _files(pack.pack_dir(tmp_path / "spacks", s_rel, s_pid)) == s_files

    # Now test tiny sort & meta row-group caps in-process so caps apply across all waves
    w_root, w_hmm, _, _, _ = world
    _force_split_rates(monkeypatch, w_root, REL)
    for k, v in (
        ("RUN_ROWS", 40),
        ("FAN_IN", 3),
        ("MERGE_BATCH", 11),
        ("META_ROW_GROUP_ROWS", 37),
        ("BATCH_ROWS", 7),
        ("TAPE_BATCH_ROWS", 1),
    ):
        monkeypatch.setattr(pack, k, v)
    one = pack.build(w_root, REL, models={"test-1": w_hmm}, shard_text_bytes=6_000, packs=tmp_path / "cap_one")
    want_cap = _files(pack.pack_dir(tmp_path / "cap_one", REL, one["pack_id"]))

    def here(prof, root, stage, step, cmd, *, threads):
        return pack.main(list(cmd[3:]))

    (tmp_path / "c").mkdir(parents=True, exist_ok=True)
    prof_c = profile.load(_profile(tmp_path / "c", cpu_min=4))
    code_c, man_c = pack.build_in_parts(
        w_root, REL, models={"test-1": w_hmm}, shard_text_bytes=6_000, packs=tmp_path / "cap_parts",
        prof=prof_c, parts=3, jobs=2, allow=ALLOW, run=here,
    )
    assert code_c == 0 and man_c["pack_id"] == one["pack_id"]
    assert _files(pack.pack_dir(tmp_path / "cap_parts", REL, man_c["pack_id"])) == want_cap


def test_w46_protein_only_empty_region_root_splits_solely_from_lowered_cpu_budget(prot_only, tmp_path):
    """(a) On a protein-only root (0 bases, 0 contigs, empty `igr` and `dark_orf`), lowering `cpu_min_per_process`
    alone (default W-35 rate constants!) splits `unique` (`u >= 2`) and `assemble` (`B >= 2`) and matches one-process
    `pack.build` byte-for-byte."""
    root, small, pid, want_files = prot_only
    base_prof = profile.load(_profile(tmp_path, cpu_min=300))
    c = pack.release_counts(root, PROT_REL)
    u_est = pack.part_cpu_min("unique", rows=c.proteins)
    # Pick lim strictly between PART_START_CPU_MIN (0.05) and u_est so default rates trigger both splits
    lim_target = (pack.PART_START_CPU_MIN + u_est) / 2.0
    tight_prof = dataclasses.replace(base_prof, cpu_min_per_process=lim_target / 0.8)
    launched: list[str] = []
    code, man = pack.build_in_parts(
        root, PROT_REL, shard_text_bytes=small, packs=tmp_path / "packs",
        prof=tight_prof, parts=2, jobs=2, allow=ALLOW, run=_subprocess_runner(launched),
    )
    assert code == 0 and man["pack_id"] == pid
    assert sum(1 for s in launched if s.startswith("unique-")) >= 2
    assert any(s.startswith("merge-unique-") for s in launched)
    assert "meta-igr" in launched and "meta-dark_orf" in launched
    assert launched[-1] == "finalize"
    assert _files(pack.pack_dir(tmp_path / "packs", PROT_REL, pid)) == want_files


# --- (c) STOP, SIGTERM, SIGKILL across Waves 1, 2, 3, 4 and scratch reclamation --------------------------------------


def test_w46_stop_across_waves_reclaims_scratch_and_resumes_only_unfinished_steps(world, tmp_path, monkeypatch):
    """(c) `STOP` (`exit 75`) during Wave 1, at the end of Wave 2, and at the end of Wave 3 leaves nothing in
    `packs`, unlinks Wave-1 buckets after Wave 2 and `merge-*` after Wave 3, never re-runs finished steps, and
    completes to the exact one-process `pack_id`."""
    src_root, hmm, small, pid, want_files = world
    _force_split_rates(monkeypatch, src_root, REL)
    root = tmp_path / "root"
    shutil.copytree(src_root, root)
    prof = profile.load(_profile(tmp_path, cpu_min=4))
    packs = tmp_path / "packs"
    work_base = tmp_path / "work"

    # Run 1: STOP after first Wave-1 unique part
    run1: list[str] = []
    code, man = pack.build_in_parts(
        root, REL, models={"test-1": hmm}, shard_text_bytes=small, packs=packs, prof=prof, parts=2, jobs=1,
        work=work_base, allow=ALLOW, run=_subprocess_runner(run1, after=lambda s: (root / "STOP").write_text("")),
    )
    assert code == 75 and man is None
    assert len(run1) == 1 and run1[0].startswith("unique-0-of-")
    assert _empty(pack.release_dir(packs, REL))
    (root / "STOP").unlink()

    # Run 2: resume, let Wave 1 finish and STOP after the last `merge-dark_orf-*` step (end of Wave 2)
    run2: list[str] = []

    def stop_after_wave2(step: str) -> None:
        if step.startswith("merge-dark_orf-"):
            # STOP once the final bucket of dark_orf finishes so Wave 2 completes and Wave 3 is held
            b, total_b = step.removeprefix("merge-dark_orf-").split("-of-")
            if int(b) + 1 == int(total_b):
                (root / "STOP").write_text("")

    code, man = pack.build_in_parts(
        root, REL, models={"test-1": hmm}, shard_text_bytes=small, packs=packs, prof=prof, parts=2, jobs=1,
        work=work_base, allow=ALLOW, run=_subprocess_runner(run2, after=stop_after_wave2),
    )
    assert code == 75 and man is None
    assert run1[0] not in run2  # Wave-1 step from Run 1 not re-run
    assert _empty(pack.release_dir(packs, REL))
    [wdir] = list((work_base / f"release={REL}").iterdir())
    # Every Wave-1 `bucket-*.parquet` file has now been consumed & unlinked by Wave 2!
    assert list(wdir.glob("*/bucket-*.parquet")) == []
    (root / "STOP").unlink()

    # Run 3: resume Wave 3, STOP right after `models` (the last Wave-3 step) before `finalize`
    run3: list[str] = []
    code, man = pack.build_in_parts(
        root, REL, models={"test-1": hmm}, shard_text_bytes=small, packs=packs, prof=prof, parts=2, jobs=1,
        work=work_base, allow=ALLOW,
        run=_subprocess_runner(run3, after=lambda s: (root / "STOP").write_text("") if s == "models" else None),
    )
    assert code == 75 and man is None
    assert not (set(run3) & (set(run1) | set(run2)))  # zero Wave-1 or Wave-2 steps re-run
    assert "finalize" not in run3
    assert _empty(pack.release_dir(packs, REL))
    # Every `merge-*` directory has now been unlinked after staging!
    assert [p.name for p in wdir.iterdir() if p.name.startswith("merge-")] == []
    assert (wdir / "staged" / "dark_orf" / "done.json").is_file()
    (root / "STOP").unlink()

    # Run 4: resume -> runs ONLY `finalize` and finishes to exact pack_id!
    run4: list[str] = []
    code, man = pack.build_in_parts(
        root, REL, models={"test-1": hmm}, shard_text_bytes=small, packs=packs, prof=prof, parts=2, jobs=2,
        work=work_base, allow=ALLOW, run=_subprocess_runner(run4),
    )
    assert code == 0 and man["pack_id"] == pid
    assert run4 == ["finalize"]
    assert _files(pack.pack_dir(packs, REL, pid)) == want_files
    assert not wdir.exists()


_HELD = r"""
import signal, sys
from pathlib import Path
from biobox.search import pack
flag, point = sys.argv[-2:]
log = pack._log


def held(msg):
    log(msg)
    if point in msg and not Path(flag).exists():
        Path(flag).write_text(msg)
        signal.pause()


pack._log = held
sys.exit(pack.main(sys.argv[1:-2]))
"""


@pytest.mark.parametrize(
    "victim_prefix,point,sig",
    [
        ("unique-0-of-", "unique: start", signal.SIGTERM),
        ("dark_orf-1-of-2", "genes read", signal.SIGKILL),
        ("merge-dark_orf-0-of-", "merging", signal.SIGKILL),
        ("meta-dark_orf", "meta", signal.SIGTERM),
        ("write-dark_orf-0-of-", "writing", signal.SIGKILL),
        ("models", "models: start", signal.SIGTERM),
        ("finalize", "verifying the pack", signal.SIGKILL),
        ("finalize", "verifying the pack", signal.SIGTERM),
    ],
)
def test_w46_killed_subprocesses_across_all_waves_clean_or_recover_and_resume_only_unfinished(
    world, tmp_path, monkeypatch, victim_prefix, point, sig
):
    """(c) Killing a subprocess in Wave 1, Wave 2, Wave 3, or Wave 4 (`SIGTERM` -> 143 removes dot-temp; `SIGKILL` ->
    137 leaves dot-temp recovered on next run) leaves nothing in `packs`, re-runs only unfinished steps, and builds
    the exact one-process pack."""
    root, hmm, small, pid, want_files = world
    _force_split_rates(monkeypatch, root, REL)
    prof = profile.load(_profile(tmp_path, cpu_min=4))
    packs = tmp_path / "packs"
    flag = tmp_path / "held"
    work_dirs: list[Path] = []
    victim_seen: list[str] = []
    succeeded_before_kill: list[str] = []

    def _inproc_runner(launched: list[str]):
        def run(prof_, root_, stage, step, cmd, *, threads):
            launched.append(step)
            return pack.main(list(cmd[3:]))

        return run

    def run_kill(prof_, root_, stage, step, cmd, *, threads):
        matches = step == victim_prefix or (victim_prefix.endswith("-") and step.startswith(victim_prefix))
        if not matches or victim_seen:
            code = pack.main(list(cmd[3:]))
            if code == 0:
                succeeded_before_kill.append(step)
            return code
        victim_seen.append(step)
        plan_p = Path(cmd[cmd.index("--plan") + 1])
        work_dirs.append(plan_p.parent)
        p = subprocess.Popen([sys.executable, "-c", _HELD, *cmd[3:], str(flag), point])
        try:
            assert _poll(flag.exists), f"{step} never logged {point!r}"
            temps = [x for x in plan_p.parent.iterdir() if x.name.startswith((f".{step}.tmp-", ".building-"))]
            assert temps, (step, [x.name for x in plan_p.parent.iterdir()])
            p.send_signal(sig)
            code = p.wait(timeout=120)
        finally:
            if p.poll() is None:
                p.kill()
        return code if code >= 0 else 128 - code

    code, man = pack.build_in_parts(
        root, REL, models={"test-1": hmm}, shard_text_bytes=small, packs=packs,
        prof=prof, parts=2, jobs=1, allow=ALLOW, run=run_kill,
    )
    assert victim_seen, f"no step matched {victim_prefix!r}"
    victim = victim_seen[0]
    assert man is None and code == (143 if sig == signal.SIGTERM else 137), (victim, code)
    wd = work_dirs[0]
    if victim != "finalize":
        assert not (wd / victim).exists()
    left = [x.name for x in wd.iterdir() if x.name.startswith((f".{victim}.tmp-", ".building-", ".scratch-"))]
    assert (left != []) == (sig == signal.SIGKILL), (victim, left)
    assert _empty(pack.release_dir(packs, REL))

    resumed: list[str] = []
    code2, man2 = pack.build_in_parts(
        root, REL, models={"test-1": hmm}, shard_text_bytes=small, packs=packs,
        prof=prof, parts=2, jobs=2, allow=ALLOW, run=_inproc_runner(resumed),
    )
    assert code2 == 0 and man2["pack_id"] == pid
    assert victim in resumed
    # None of the steps that finished before the kill should be re-run (especially when `finalize` was killed!)
    assert not (set(succeeded_before_kill) & set(resumed)), (succeeded_before_kill, resumed)
    if victim == "finalize":
        assert resumed == ["finalize"]
    assert _files(pack.pack_dir(packs, REL, pid)) == want_files
    assert not wd.exists()
