"""Ring R2, card B-79b: `token_dict` and `tape_tokens` built in phases, byte-identical to the one-process build.

The parts (`biobox.l3.tokens`, design `planning/design/B-79b_tokens_phases.md`): a plan (`tokens.plan`: the inputs, the
tape count and slots, the rows per file and the write ranges' first tapes); `route-<g>` per contig and cluster range
(slots and member rows routed by protein range, slots without a protein by write range); `join-<r>` per protein range
(each protein's cluster key with its slots, routed by key range, and the family counts); `number-<q>` per key range
(the cluster keys ranked inside the range); `slot-<r>` per protein range (every slot's tokens, the offsets from the
number records, routed by write range); `dict-<d>` and `write-<w>` per range of output files; then the merge under
the step name `tokens`.

The oracle is the one-process build (`tokens.run`) on the same inputs: the parts' published files must equal its files
byte for byte (rows, row groups, sort key, min/max statistics), on micro-S0, the B-46 synthetic store (two stages,
non-CDS slots, empty tapes, two libraries, at a scaled DuckDB limit so that the parts split their ranges again) and the
100x synthetic store, for 1, 3 and 8 parts, with the parts of each phase run in shuffled orders, with files cut small
and the small last file merged (LY-04), and with a contig in two stages whose two tapes fall on either side of a write
range's first tape. Because the parts share helpers with `run`, the written tokens are also compared with the
independent in-memory loop of test_micro_s0_l3 (`_oracle_tokens`). Each part's peak RSS, run as its own process, is
at most the one-process build's on the same store; the parts' CPU estimates at ~1.1 Tbp are each under 240
CPU-minutes. Through `build-stage`'s tokens step (real `run-step` processes): a killed part is run again alone, a part
whose scratch is lost is made again to its record, and the published files are the one-process build's.
`train_est.py rates` judges the parts and the merge against the estimates their records carry.
"""

from __future__ import annotations

import json
import random
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
import yaml

from biobox import io as bio
from biobox import layout, profile, runstep
from biobox import stage as bs
from biobox.l3 import tapes, tokens
from biobox.registry.schemas import table

sys.path.insert(0, str(Path(__file__).parent))
import test_micro_s0_l3 as micro  # noqa: E402
import test_tokens_memory as tm  # noqa: E402

pytestmark = [pytest.mark.r2, pytest.mark.covers("D-01", "C-04")]

REPO = Path(__file__).resolve().parents[2]
POD_DIR = REPO / "scripts" / "stress" / "build_stage_pod"
REL, TV = micro.REL, micro.TV
NOON_MONDAY = datetime(2026, 11, 9, 12, 0)
# ~1.1 Tbp: r26.11.4's 310,002,845 genes (measured, STATUS.md) at 287.034 Gbp, scaled to 1,100 Gbp: 1.188e9 slots
# (derived: 310,002,845 x 1,100 / 287.034)
SLOTS_1_1_TBP = round(310_002_845 * 1_100 / 287.034)
SKIP = {"token_dict", "tape_tokens", "token_postings", "manifests", "catalog", "runs", "tokens_plan", "postings_plan"}


def _tree(d: Path) -> dict[str, bytes]:
    return {p.relative_to(d).as_posix(): p.read_bytes() for p in sorted(d.rglob("*")) if p.is_file()}


def _token_files(out: Path, release: str = REL, tv: str = TV) -> dict[str, bytes]:
    files = {}
    for rel in (f"l3/token_dict/release={release}", f"l3/tape_tokens/tape_version={tv}/release={release}"):
        files.update({f"{rel}/{k}": v for k, v in _tree(out / rel).items()})
    return files


def _order(n: int, seed: int | None) -> list[int]:
    ks = list(range(n))
    if seed is not None:
        random.Random(seed).shuffle(ks)
    return ks


def build_in_parts(root: Path, release: str, stages: list[str], parts: int, tmp: Path, seed: int | None = None,
                   producers: list[str] | None = None, **kw) -> dict:
    """Every step of tokens in parts, called directly (no run-step), the records written into `root`."""
    tokens.plan(root, release, stages, producers=producers, parts=parts, out=root, **kw)
    tv = tokens.tape_version_of(producers=producers)
    for i, phase in enumerate(("route", "join", "number")):
        n = tokens.phase_counts(root, release, tv)
        for k in _order(n[phase], None if seed is None else seed + i):
            tokens.PARTS[phase](root, release, k, producers=producers, tmp=tmp, out=root)
    n = tokens.phase_counts(root, release, tv)
    late = [("slot", k) for k in range(n["slot"])] + [("dict", k) for k in range(n["dict"])]
    for j in _order(len(late), None if seed is None else seed + 5):
        phase, k = late[j]
        tokens.PARTS[phase](root, release, k, producers=producers, tmp=tmp, out=root)
    for k in _order(n["write"], None if seed is None else seed + 6):
        tokens.write(root, release, k, producers=producers, tmp=tmp, out=root)
    return tokens.merge(root, release, producers=producers, tmp=tmp, out=root)


def _copy_inputs(src: Path, dst: Path) -> Path:
    """`src` without its tokens, postings, manifests, catalogs, run or part records: the inputs of the tokens step."""
    shutil.copytree(src, dst, ignore=lambda d, names: [n for n in names if n in SKIP])
    return dst


def _floored(floor: int):
    """`io.write_parts` whose default small-file floor is `floor` (an explicit one, as a part passes 0, still wins)."""
    real = bio.write_parts

    def write_parts(*a, **k):
        k.setdefault("small_file_floor", floor)
        return real(*a, **k)
    return write_parts


# --- micro-S0 ---------------------------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def micro_root(tmp_path_factory):
    d = tmp_path_factory.mktemp("b79b-micro")
    root = _copy_inputs(_built(d), d / "inputs")
    ref = _copy_inputs(root, d / "ref")
    want = tokens.run(ref, REL, ["S0"], tmp=d)
    return root, ref, want


def _built(d: Path) -> Path:
    micro.build(d / "built", with_postings=False)
    return d / "built"


@pytest.mark.parametrize("parts,seed", [(1, None), (3, 7), (8, 11)])
def test_micro_s0_parts_equal_one_process(micro_root, tmp_path, parts, seed):
    src, ref, want = micro_root
    root = _copy_inputs(src, tmp_path / "root")
    got = build_in_parts(root, REL, ["S0"], parts, tmp_path / "tmp", seed)
    assert got == want
    files = _token_files(root)
    assert files and files == _token_files(ref)
    assert micro._written_tokens(root, REL) == micro._oracle_tokens(root, REL, ["test-1"])


@pytest.mark.parametrize("parts", [3, 8])
def test_micro_s0_parts_with_small_files(micro_root, tmp_path, parts):
    """Files of a few rows (many dictionary files; a tape-token file per tape): byte-identical. micro-S0 has 3 tapes,
    so one write range; several are the B-46 store's case below."""
    src, _, _ = micro_root
    kw = {"max_file_bytes": 3_000}
    one = _copy_inputs(src, tmp_path / "one")
    want = tokens.run(one, REL, ["S0"], tmp=tmp_path, **kw)
    root = _copy_inputs(src, tmp_path / "root")
    got = build_in_parts(root, REL, ["S0"], parts, tmp_path / "tmp", seed=parts, **kw)
    assert got == want and got["files"] > 4
    assert _token_files(root) == _token_files(one)
    plan = tokens.read_plan(root, REL, TV)[0]
    assert plan["tape_files"] == want["contigs"] == 3 and plan["tapes_per_file"] == 1


def test_parts_refuse_written_and_record_paths(micro_root, tmp_path):
    """The plan refuses a release whose tokens exist; a part refuses inputs changed since the plan; no record holds
    an absolute path (AGENTS §4.3); the scratch runs live under a release= directory (AGENTS §3.4)."""
    src, _, _ = micro_root
    root = _copy_inputs(src, tmp_path / "root")
    tmp = tmp_path / "tmp"
    build_in_parts(root, REL, ["S0"], 3, tmp)
    with pytest.raises(FileExistsError):
        tokens.plan(root, REL, ["S0"], parts=3, out=tmp_path / "other")
    recs = sorted((root / tokens.plan_rel(REL, TV)).glob("*.json"))
    names = {p.name for p in recs}
    assert {"plan.json", "route-00000.json", "join-00000.json", "number-00000.json", "slot-00000.json",
            "dict-00000.json", "write-00000.json"} <= names
    for p in recs:
        assert str(tmp_path) not in p.read_text(), p.name
    work = tokens.work_dir(tmp, root, REL, TV)
    assert f"release={REL}" in work.parts and f"tape_version={TV}" in work.parts
    assert (work / "write-00000").is_dir()  # the merge leaves the runs; build-stage removes them once published
    # inputs changed after the plan: a part refuses
    root2 = _copy_inputs(src, tmp_path / "root2")
    tokens.plan(root2, REL, ["S0"], parts=3, out=root2)
    dom = sorted(root2.glob("l1/domains/**/*.parquet"))[0]
    t = pq.read_table(dom, partitioning=None)
    pq.write_table(t, dom, row_group_size=max(1, t.num_rows // 3))
    with pytest.raises(ValueError, match="changed since the plan"):
        tokens.route(root2, REL, 0, tmp=tmp_path / "tmp2", out=root2)


# --- the B-46 synthetic store: two stages, non-CDS slots, empty tapes, two libraries, a scaled memory limit --------


@pytest.fixture(scope="module")
def b46(tmp_path_factory):
    d = tmp_path_factory.mktemp("b79b-b46")
    root = d / "inputs"
    tv, stages = tm._synthetic(root)
    return root, tv, stages


@pytest.mark.parametrize("parts,seed", [(1, None), (3, 3), (8, 4)])
def test_b46_store_parts_equal_one_process(b46, tmp_path, parts, seed):
    src, tv, stages = b46
    kw = {"libraries": list(tm.LIBS), "memory_limit": tm.LIMIT}
    one = _copy_inputs(src, tmp_path / "one")
    want = tokens.run(one, tm.REL, stages, producers=[tm.PRODUCER], tmp=tmp_path, **kw)
    root = _copy_inputs(src, tmp_path / "root")
    got = build_in_parts(root, tm.REL, stages, parts, tmp_path / "tmp", seed, producers=[tm.PRODUCER], **kw)
    assert got == want
    assert _token_files(root, tm.REL, tv) == _token_files(one, tm.REL, tv)
    if parts == 3:
        recs = [tokens.read_record(root, tm.REL, tv, f"join-{r:05d}") for r in range(3)]
        assert all(r["fine_ranges"] > 1 for r in recs)  # the scaled limit makes each part split its range again
        assert micro._written_tokens(root, tm.REL, tv) == micro._oracle_tokens(root, tm.REL, list(tm.LIBS), tv)


def _duplicate_contig(root: Path, tv: str, stages: list[str], rank: int) -> tuple[int, int]:
    """Copy the tape of global rank `rank` (in (contig_uid, file, row) order) into the other stage's file, so one
    contig_uid has a tape in both stages; returns (tapes, slots) after the copy."""
    files = [root / f"l3/tapes/tape_version={tv}/stage={s}/part-0.parquet" for s in stages]
    tabs = [pq.read_table(f, partitioning=None) for f in files]
    order = sorted((u, fi, rn) for fi, t in enumerate(tabs) for rn, u in enumerate(t.column("contig_uid").to_pylist()))
    _, fi, rn = order[rank]
    other = 1 - fi
    t = pa.concat_tables([tabs[other], tabs[fi].slice(rn, 1)]).sort_by([("contig_uid", "ascending")])
    files[other].unlink()
    bio.write_table(t.cast(table("contig_tapes").schema), table("contig_tapes"), files[other],
                    max_slots=131_072, slots_column="n_slots")
    tabs[other] = t
    return sum(x.num_rows for x in tabs), sum(sum(x.column("n_slots").to_pylist()) for x in tabs)


def test_b46_store_tied_contig_across_a_write_range_and_tail_merge(b46, tmp_path):
    """One contig_uid in both stages, its two tapes on either side of the second write range's first tape (one tape per
    file, so the ranges start at known ranks); and dictionary files cut small with the small last file merged."""
    src, tv, stages = b46
    base = _copy_inputs(src, tmp_path / "base")
    n0 = sum(pq.ParquetFile(f).metadata.num_rows for f in base.glob(f"l3/tapes/tape_version={tv}/stage=*/*.parquet"))
    parts = 3
    w = min(parts, (n0 + 1) // 2)
    first = (n0 + 1) // w  # files per range: the smaller ranges first, so range 1 starts at this rank
    n_tapes, n_slots = _duplicate_contig(base, tv, stages, first - 1)
    est = 100 + 30 * max(1, n_slots // n_tapes)
    kw = {"libraries": list(tm.LIBS), "memory_limit": tm.LIMIT, "max_file_bytes": est}  # one tape per file
    floor = est - 1  # every small last file is merged (the dictionary's files are cut at est // 60 rows)
    mp = pytest.MonkeyPatch()
    mp.setattr(bio, "write_parts", _floored(floor))
    try:
        one = _copy_inputs(base, tmp_path / "one")
        want = tokens.run(one, tm.REL, stages, producers=[tm.PRODUCER], tmp=tmp_path, **kw)
        root = _copy_inputs(base, tmp_path / "root")
        got = build_in_parts(root, tm.REL, stages, parts, tmp_path / "tmp", 21, producers=[tm.PRODUCER], **kw)
    finally:
        mp.undo()
    assert got == want
    assert _token_files(root, tm.REL, tv) == _token_files(one, tm.REL, tv)
    plan = tokens.read_plan(root, tm.REL, tv)[0]
    lo = plan["write_ranges"][1]["lo"]
    assert plan["write_ranges"][1]["files"][0] == first
    tied = [r for r in micro._rows(root, f"l3/tapes/tape_version={tv}/stage=*/part-*.parquet", ["contig_uid"])
            if r["contig_uid"].hex() == lo["contig_uid"]]
    assert len(tied) == 2  # the boundary falls between the two tapes of one contig_uid
    n_dict = sum(want["tokens"].values())
    per = max(1, est // tokens.EST_DICT_ROW)
    cut = len(layout.cut([tokens.EST_DICT_ROW] * n_dict, est))
    dict_files = sorted((root / f"l3/token_dict/release={tm.REL}").glob("part-*.parquet"))
    assert per > 1 and len(dict_files) == cut - 1  # the last dictionary file was merged into the one before it


# --- the 100x synthetic store -----------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def synth(tmp_path_factory):
    import test_scale_layout as sl

    d = tmp_path_factory.mktemp("b79b-synth")
    s = sl._build(d / "build", sl.COPIES)
    s["con"].close()
    root = _copy_inputs(Path(s["root"]), d / "inputs")
    return root, sl, s["g"]["REL"], s["g"]["LIB"]


@pytest.mark.parametrize("parts,seed,kw", [
    (3, 5, {}),
    (8, 9, {"max_file_bytes": 60 * 4_000}),
])
def test_synthetic_parts_equal_one_process(synth, tmp_path, parts, seed, kw):
    src, sl, rel, lib = synth
    kw = {"libraries": [lib], **kw}
    mp = pytest.MonkeyPatch()
    mp.setattr(bio, "write_table", sl._scaled_write_table(bio.write_table))  # the store's scaled row groups
    try:
        one = _copy_inputs(src, tmp_path / "one")
        want = tokens.run(one, rel, ["S0"], tmp=tmp_path, **kw)
        root = _copy_inputs(src, tmp_path / "root")
        got = build_in_parts(root, rel, ["S0"], parts, tmp_path / "tmp", seed, **kw)
    finally:
        mp.undo()
    assert got == want
    assert _token_files(root, rel) == _token_files(one, rel)
    if kw.get("max_file_bytes"):
        assert got["files"] > 4


# The peak of the process's own address space, VmHWM in /proc/self/status (kB). Not getrusage's ru_maxrss: Linux keeps
# it across execve, so a child of this pytest process reports at least the parent's resident size at the fork (every
# step read 841,828 KB in the first run, measured, wilkcomp02, 2026-12-03).
_RSS = """
import json, sys
from pathlib import Path
from biobox.l3 import tokens
a = json.loads(sys.argv[1])
name = a.pop("fn")
fn = tokens.PARTS.get(name) or getattr(tokens, name)
root = Path(a.pop("root"))
args = a.pop("args")
fn(root, *args, **{k: (Path(v) if k in ("tmp", "out") else v) for k, v in a.items()})
print(next(int(x.split()[1]) for x in open("/proc/self/status") if x.startswith("VmHWM:")))
"""


def _rss_kb(root: Path, fn: str, *args, **kw) -> int:
    doc = json.dumps({"fn": fn, "root": str(root), "args": list(args), **{k: str(v) if isinstance(v, Path) else v
                                                                        for k, v in kw.items()}})
    out = subprocess.run([sys.executable, "-c", _RSS, doc], check=True, capture_output=True, text=True).stdout
    return int(out.split()[-1])


@pytest.mark.covers("K-02")
def test_each_part_peak_rss_at_most_one_process(synth, tmp_path):
    """Every part, run as its own process, peaks at or under the one-process build of the same store."""
    src, _, rel, lib = synth
    one = _copy_inputs(src, tmp_path / "one")
    whole = _rss_kb(one, "run", rel, ["S0"], tmp=tmp_path, libraries=[lib])
    root = _copy_inputs(src, tmp_path / "root")
    tmp = tmp_path / "tmp"
    peaks = {"plan": _rss_kb(root, "plan", rel, ["S0"], parts=3, out=root, libraries=[lib])}
    for phase in ("route", "join", "number", "slot", "dict", "write"):
        for k in range(tokens.phase_counts(root, rel, TV)[phase]):
            peaks[f"{phase}-{k}"] = _rss_kb(root, phase, rel, k, tmp=tmp, out=root)
    peaks["merge"] = _rss_kb(root, "merge", rel, tmp=tmp, out=root)
    print(f"one process {whole} KB; parts {peaks}")
    assert all(v <= whole for v in peaks.values()), (whole, peaks)
    assert _token_files(root, rel) == _token_files(one, rel)


# --- estimates ---------------------------------------------------------------------------------------------------


def test_part_estimates_at_1_1_tbp_are_under_240_cpu_min():
    """At ~1.1 Tbp the one-process step is over the 300 CPU-minute budget (AGENTS §7.2); the parts it is cut into are
    each under 80% of it (240), and their sum covers the one-process estimate."""
    whole = tokens.cpu_min(SLOTS_1_1_TBP)
    assert whole > 300
    p = tokens.parts_for(SLOTS_1_1_TBP, 300)
    est = tokens.part_estimates(SLOTS_1_1_TBP, p)
    every = [x for v in est.values() for x in (v if isinstance(v, list) else [v])]
    assert p > 1 and max(every) < 240, (p, est)
    assert sum(every) >= whole
    assert tokens.parts_for(1_000_000, 300) == 1  # within the target: today's one-process step


# --- build-stage: run-step parts, kill and lost scratch ---------------------------------------------------------


def _profile(base: Path) -> profile.Profile:
    data = {"max_threads_day": 4, "max_threads_night": 6, "mem_scope": "4G",
            "tmp": str(base / "tmp"), "durable": str(base / "durable"), "bulk": str(base / "bulk"),
            "nice_monolithic": 19, "nice_fanout": 15, "day_start_hour": 8, "day_end_hour": 20,
            "cpu_min_per_process": 300, "small_file_floor_bytes": 1000}
    base.mkdir(parents=True, exist_ok=True)
    (base / "profile.yaml").write_text(yaml.safe_dump(data))
    return profile.load(base / "profile.yaml")


class _Driver:
    """`build-stage`'s tokens step in parts with real run-steps; `fail` names steps that exit 1 once."""

    def __init__(self, base: Path, root: Path, parts: int = 3):
        self.prof, self.root = _profile(base / "prof"), root
        dummy = base / "dummy.json"
        dummy.write_text("{}")
        self.b = bs.Build(root=root, stage="S0", release=REL, stages=("S0",), genomes=dummy, objects=dummy,
                          tmp=base / "scratch", tokens_parts=parts)
        self.step = next(s for s in bs.steps(self.prof, self.b) if s.name == "tokens")
        self.fail: set[str] = set()
        self.ran: list[str] = []
        self.hooks: list[str] = []

    def run(self, prof, root, stage, step, cmd, *, threads, **kw) -> int:
        self.ran.append(step)
        if step in self.fail:
            self.fail.discard(step)
            return 1
        return runstep.run_step(prof, root, stage, step, cmd, threads=threads, clock=lambda: NOON_MONDAY,
                                load=lambda: 0.0, **kw)

    def one(self, step: bs.Step) -> int | None:
        code = self.run(self.prof, self.root, step.run_stage, step.name,
                        [sys.executable, "-m", step.module, *step.argv], threads=1)
        return None if code == 0 else code

    def __call__(self) -> int | None:
        self.ran.clear()
        return bs._tokens_in_parts(self.prof, self.b, self.root, self.step, self.one, self.hooks.append, 1, 1,
                                   self.run, lambda threads: 64)


def test_build_stage_parts_resume_only_what_is_lost(micro_root, tmp_path):
    src, ref, _ = micro_root
    # a part killed (exit 1, nothing published) and another part's scratch lost meanwhile
    d = _Driver(tmp_path / "a", _copy_inputs(src, tmp_path / "a" / "root"))
    d.fail = {"tokens.join-00001"}
    assert d() == 1
    assert "tokens.join-00002" not in d.ran
    work = tokens.work_dir(bs.scratch_of(d.prof, d.b), d.root, REL, TV)
    shutil.rmtree(work / "route-00000")
    d.hooks.clear()
    assert d() is None
    ran = [n for n in d.ran if n != "tokens.plan"]  # the plan step is passed over by run-step itself
    assert not any(n.startswith("tokens.route") for n in ran)  # passed over: their records exist
    assert ran[:2] == ["tokens.join-00001", "tokens.join-00002"]
    assert [h for h in d.hooks if h.endswith(".redo")] == ["after:tokens.route-00000.redo"]
    assert _token_files(d.root) == _token_files(ref)
    rec = json.loads((d.root / "runs" / f"stage={REL}" / "tokens.json").read_text())
    assert {o["path"] for o in rec["outputs"]} >= set(_token_files(ref))
    assert not work.exists()
    # the merge killed, then a write part's scratch lost: only that part is made again
    e = _Driver(tmp_path / "b", _copy_inputs(src, tmp_path / "b" / "root"))
    e.fail = {"tokens"}
    assert e() == 1
    work = tokens.work_dir(bs.scratch_of(e.prof, e.b), e.root, REL, TV)
    writes = sorted(p.name for p in work.glob("write-*"))
    assert writes
    shutil.rmtree(work / writes[-1])
    e.hooks.clear()
    assert e() is None
    assert e.ran == ["tokens.plan", "tokens"]
    assert [h for h in e.hooks if h.endswith(".redo")] == [f"after:tokens.{writes[-1]}.redo"]
    assert _token_files(e.root) == _token_files(ref)


# --- train_est ---------------------------------------------------------------------------------------------------


def _te():
    if str(POD_DIR) not in sys.path:
        sys.path.insert(0, str(POD_DIR))
    return __import__("train_est")


def test_train_est_judges_parts_and_merge_against_their_records(tmp_path):
    rel = "r26.12.9"
    root = tmp_path / "root"
    runs = root / "runs" / f"stage={rel}"
    runs.mkdir(parents=True)
    plans = root / "l3" / "tokens_plan" / f"release={rel}" / "tape_version=t-abc"
    plans.mkdir(parents=True)
    (plans / "plan.json").write_text(json.dumps({"cpu_min_estimate": {"plan": 1.0, "merge": 30.0}}))
    measured = {"tokens.plan": 0.4, "tokens.route-00000": 40.0, "tokens.join-00000": 70.0,
                "tokens.number-00000": 25.0, "tokens.slot-00000": 50.0, "tokens.dict-00000": 30.0,
                "tokens.write-00000": 26.0, "tokens": 31.0}
    est_of = {"route-00000": 50.0, "join-00000": 50.0, "number-00000": 26.0, "slot-00000": 50.0,
              "dict-00000": 30.0, "write-00000": 26.0}
    for name, e in est_of.items():
        (plans / f"{name}.json").write_text(json.dumps({"cpu_min_estimate": e}))
    for step, cpu in measured.items():
        (runs / f"{step}.json").write_text(json.dumps({"step": step, "cpu_min": cpu, "wall_s": 1.0}))
    est = tmp_path / "before.json"
    est.write_text(json.dumps({"projection": {"factors": {}, "steps": {"tokens": 500.0}}}))
    out = _te().check_rates(root, rel, est, out_path=tmp_path / "rates.json")
    rows = {r["step"]: r for r in json.loads((tmp_path / "rates.json").read_text())["rows"]}
    assert out["no_estimate_n"] == 0 and set(rows) == set(measured)
    want = {"tokens.plan": 1.0, "tokens": 30.0, **{f"tokens.{k}": v for k, v in est_of.items()}}
    assert {s: r["estimate"] for s, r in rows.items()} == want  # the merge: the plan's 30, not the earlier 500
    assert all(r["basis"].startswith("tokens plan") for r in rows.values())
    assert rows["tokens.join-00000"]["ratio"] == 1.4
    assert [r["step"] for r in out["recorded_over_20pct"]] == ["tokens.join-00000"]
    assert out["under_20pct"] == [] and out["exit_code"] == 0


def test_train_est_projection_sums_parts_under_tokens(tmp_path):
    """The projection keeps tokens built in parts as one gene-scaled step (`tokens`), as it does postings'."""
    te = _te()
    assert "tokens" in te.GENE_SCALED_STEPS and te.TOKENS_PART_PREFIX == "tokens."
    assert te.TOKENS_PLAN_DIR == ("l3", "tokens_plan")
    assert tapes.MAX_SLOTS == 131_072
