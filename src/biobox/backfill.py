"""The idle-capacity backfill's scans (card B-86c; DEC-109; planning/design/B-86_idle_backfill.md §3.2, §4.2, §5, §6).

    bio-box backfill run --profile P --root D [--side B] --library NAME VERSION HMM CUTOFF --rate-factor F
        [--stages S1,S2] [--first S3,S4] [--jobs J] [--cpus C] [--shard-residues N]
    bio-box backfill status --profile P --root D [--side B] --library NAME VERSION [--rate-factor F]
        [--stages S1,S2] [--first S3,S4]

Scans built stages of the data root `D` with one domain library into the backfill root `B` (the profile's
`backfill_root`, else `<profile tmp>/backfill/root`), a root laid out as the data root, and writes nothing into `D`.
Every part of a stage's scan is an ordinary `run-step` whose `--root` is `B`, running `bio-box stage domains plan |
shard | merge --root D --side B` (`biobox.l1.domains`, "The backfill root"), so run-step's publish, resume and recovery
work unchanged, and a stage's domain files and ledger are those of a build's scan of it, byte for byte (card B-24 and
B-47b: whatever the shard cut and the copies). A stage-library is admitted into the data root only at the start of a
release train (card B-86d); until then nothing in the data root changes and no release sees it.

The queue (§4.2), recomputed from both roots at every start. Candidates: the stages of `D` with a gene-call run
record (`runs/stage=<S>/genecall.json`; `--stages` narrows them). A stage whose scan with this library is in `D` (its
run record or domain files) is `in_root`; one whose plan is in `D` without its record is `in_build` (a build is
scanning it); one whose merge record is in `B` is `complete`; one whose plan is in `B` is `partial`; the rest are
`todo`. Partial stages come first (a stage half done is worth nothing), then, of the stages to do: those annotated with
another version of the library in `D` (tier `annotated`, design §4.2 item 1), the stages of `--first` in its order
(tier `first`: the worked examples' stages, item 2), then the rest (tier `called`, item 3); within tiers `annotated`
and `called`, smallest estimated CPU first (`stage.scan_cpu_min` of the stage's residues times `--rate-factor`), then
by name. `status` prints the queue with every stage's state and the rate log; `run` scans the partial and to-do stages
in that order and, when it stops early, names the stages it did not reach (DEC-59 (3)).

A stage's scan, as build-stage scans a stage in shards (`stage._scan_in_shards`): the plan step (given
`--seq-stages`: the stage, then every other stage of `D` and every stage with a plan of this library in `D` or `B`,
so rows measured in either root are copied), the shard steps (up to `--jobs` at once with `--cpus` threads each,
within the allowance of the hour, `stage._run_shards`), every shard whose scratch run is missing or fails its record
scanned again (`python -m biobox.l1.domains rescan --side B`), then the merge under the scan step's own name. Shards
are cut at `stage.shard_residues(profile)` divided by `--rate-factor`, so a shard's estimate fits the margin of the
budget at the library's rate. Plan and merge run with one thread.

Its own places, beside `B` and outside both roots (`work_dir`): `<B>/../scratch` (the shards' runs, removed after each
merge; never the build's scratch), `<B>/../tmp` (the `tmp` of the profile its run-steps get, so their staging and
failed-attempt records never meet a build's) and `<B>/../rate.jsonl` (the rate log).

STOP (§5): `<D>/STOP` or `<B>/STOP` before every stage, step and launch ends the call with 75; running shards finish
(run-step itself checks `<B>/STOP` before it publishes). Resume (§5): from the records alone; a step with its run
record in `B` is passed over, a recorded shard is not scanned again (its run, when lost, is), and a second call after
a complete scan starts no command.

The rate guard (§6, DEC-64's bands; DEC-43's floor). Each shard is judged as it ends (and as it is passed over on a
resume) when its estimate (`stage.scan_cpu_min` of its residues times `--rate-factor`) is at least 24 CPU-minutes:
its run record's `cpu_min` over its estimate above 1.50 stops the backfill (exit 3, never the build: nothing is
merged), above 1.20 is recorded, under 0.80 is recorded as under; every judged shard is a line of the rate log. Its
CPU-minutes are the backfill's own: they lie in `B`'s run records, never in a stage's or a release's.

The slice (§2.3; B-86a). With the profile's `backfill_slice` the driver runs only inside a unit of that slice (its
own cgroup `/user.slice/user-<uid>.slice/user@<uid>.service/<slice>/<unit>/...`, `runstep.in_backfill_slice`), so
every run-step it starts is in the slice, left out of the build's count and frozen with it; and only where run-step
would open no `systemd-run --user --scope` of its own (`runstep.memory_cap` finds a cap above it, or none is
possible), since such a scope would start outside the slice. Otherwise it refuses (exit 2) before anything is run.
The unit itself (`systemd-run --user --slice=<slice> --unit=biobox-bf-<n> ...`) is started by the controller or the
runbook (cards B-86b, B-86f). Without the key (the pod, DEC-109 (5)) it runs as any job of the account and counts.
"""

from __future__ import annotations

import dataclasses
import json
import os
import shutil
import sys
from collections.abc import Callable
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

from biobox import runstep
from biobox import stage as bs
from biobox.l0seq import store
from biobox.l1 import domains
from biobox.l1.genecall import GENE_CALL_VERSION
from biobox.profile import Profile

EXIT_GUARD = 3  # a shard over STOP_ABOVE of its estimate stopped the backfill
JUDGE_MIN_CPU_MIN = 24.0  # DEC-43: a step estimated under this is not judged
RECORD_ABOVE = 1.20  # DEC-64: recorded above this ratio
STOP_ABOVE = 1.50  # DEC-64: stops above this ratio
UNDER_BELOW = 0.80  # DEC-53: more than 20% under its estimate, recorded
TIERS = ("partial", "annotated", "first", "called")


class GuardStop(Exception):
    """A shard over `STOP_ABOVE` of its estimate (the rate guard)."""


@dataclass(frozen=True)
class Scan:
    """What one `bio-box backfill run` or `status` call scans: the data root, the backfill root, the library and the
    rate factor (the library's measured cost per residue against `stage.SCAN_CPU_MIN_PER_M`, card R-28), and the
    optional queue and launch settings (module docstring)."""
    root: Path
    side: Path
    library: bs.Library
    rate_factor: float
    gene_call_version: str = GENE_CALL_VERSION
    stages: tuple[str, ...] | None = None  # None: every stage of the data root with a gene-call record
    first: tuple[str, ...] = ()  # tier `first`, in this order
    jobs: int | None = None  # None: the allowance at the start // cpus, at least 1
    cpus: int = bs.DEFAULT_SCAN_CPUS
    shard_residues: int | None = None  # None: stage.shard_residues(profile) / rate_factor
    judge_cpu_min: float = JUDGE_MIN_CPU_MIN


def side_root(prof: Profile) -> Path:
    """The profile's backfill root: `backfill_root`, else `<tmp>/backfill/root` (design §3.2, card B-86a)."""
    return Path(prof.backfill_root) if prof.backfill_root is not None else Path(prof.tmp) / "backfill" / "root"


def work_dir(side: Path) -> Path:
    """The backfill's own directory beside its root: scratch, tmp and the rate log (module docstring)."""
    return Path(side).resolve().parent


def scratch_of(side: Path) -> Path:
    return work_dir(side) / "scratch"


def rate_path(side: Path) -> Path:
    return work_dir(side) / "rate.jsonl"


def own_profile(prof: Profile, side: Path) -> Profile:
    """The profile the backfill's run-steps get: the same caps, with `tmp` the backfill's own (`<B>/../tmp`)."""
    return dataclasses.replace(prof, tmp=str(work_dir(side) / "tmp"))


def judge(cpu_min: float, est: float, judge_min: float = JUDGE_MIN_CPU_MIN) -> str | None:
    """The rate guard's band of a shard (DEC-64, DEC-53): None when not judged (estimate under `judge_min`), else
    "stop" above `STOP_ABOVE` of its estimate, "recorded" above `RECORD_ABOVE`, "under" below `UNDER_BELOW`, "ok"."""
    if est < judge_min or est <= 0:
        return None
    ratio = cpu_min / est
    if ratio > STOP_ABOVE:
        return "stop"
    if ratio > RECORD_ABOVE:
        return "recorded"
    if ratio < UNDER_BELOW:
        return "under"
    return "ok"


def _say(msg: str) -> None:
    runstep.log("backfill", msg)


def _rec(root: Path, stage: str, step: str, suffix: str = ".json") -> Path:
    return Path(root) / "runs" / f"stage={stage}" / f"{step}{suffix}"


def _done(root: Path, stage: str, step: str) -> bool:
    return _rec(root, stage, step).is_file() and not _rec(root, stage, step, ".publishing.json").exists()


def _has_files(d: Path) -> bool:
    return d.is_dir() and any(p.is_file() for p in d.rglob("*"))


def state(s: Scan, stage: str) -> str:
    """The stage's state for this scan (module docstring): in_root, in_build, complete, partial or todo."""
    lib = s.library
    name = bs.scan_name(lib)
    root, side = Path(s.root), Path(s.side)
    if _done(root, stage, name) or _has_files(root / domains._names(stage, lib.name, lib.version)[0]):
        return "in_root"
    if (root / domains.scan_dir(stage, lib.name, lib.version) / "plan.json").exists():
        return "in_build"
    if _done(side, stage, name):
        return "complete"
    if (side / domains.scan_dir(stage, lib.name, lib.version) / "plan.json").exists() or \
            _rec(side, stage, f"{name}.plan").exists():
        return "partial"
    return "todo"


def _candidates(s: Scan) -> list[str]:
    runs = Path(s.root) / "runs"
    called = sorted(p.parent.name.removeprefix("stage=") for p in runs.glob("stage=*/genecall.json")) \
        if runs.is_dir() else []
    return called if s.stages is None else [x for x in called if x in set(s.stages)]


def _annotated(s: Scan, stage: str) -> bool:
    """Whether the data root holds this stage's scan with another version of the library (design §4.2 item 1)."""
    base = Path(s.root) / "l1" / "domains"
    mine = f"library={s.library.name}-{s.library.version}"
    return any(d.parent.name != mine and _has_files(d)
               for d in base.glob(f"library={s.library.name}-*/stage={stage}")) if base.is_dir() else False


def _est(s: Scan, stage: str) -> float:
    return bs.scan_cpu_min(bs.stage_residues(Path(s.root), stage, s.gene_call_version)) * s.rate_factor


def queue(s: Scan) -> list[dict]:
    """Every candidate stage with its state, tier and estimate, in the order `run` takes them (module docstring):
    partial, then to do by tier, then the stages not to scan (by name, tier None)."""
    entries, rest = [], []
    first = {x: i for i, x in enumerate(s.first)}
    for st in _candidates(s):
        what = state(s, st)
        if what not in ("partial", "todo"):
            rest.append({"stage": st, "state": what, "tier": None, "est_cpu_min": None})
            continue
        tier = ("partial" if what == "partial" else "annotated" if _annotated(s, st)
                else "first" if st in first else "called")
        entries.append({"stage": st, "state": what, "tier": tier, "est_cpu_min": round(_est(s, st), 3)})

    def key(e: dict) -> tuple:
        t = TIERS.index(e["tier"])
        return (t, first[e["stage"]] if e["tier"] == "first" else 0, e["est_cpu_min"], e["stage"])

    return sorted(entries, key=key) + sorted(rest, key=lambda e: e["stage"])


def _rate_log(side: Path) -> list[dict]:
    p = rate_path(side)
    return [json.loads(x) for x in p.read_text().splitlines() if x.strip()] if p.is_file() else []


def status(prof: Profile, s: Scan) -> dict:
    """The queue with every stage's state, and the rate log (`bio-box backfill status`). Reads only."""
    return {"root": str(s.root), "side": str(s.side), "library": f"{s.library.name}-{s.library.version}",
            "slice": prof.backfill_slice, "queue": queue(s), "rate": _rate_log(Path(s.side))}


def seq_stages(s: Scan, stage: str) -> list[str]:
    """The plan step's `--seq-stages` after the stage itself: every other stage of the data root (`stages_on_disk`) and
    every stage with a plan of this library in either root, sorted (as `stage._domain_seq_stages`, and the backfill
    root's)."""
    lib = s.library
    other = (set(store.stages_on_disk(Path(s.root))) | set(domains.plan_stages(Path(s.root), lib.name, lib.version))
             | set(domains.plan_stages(Path(s.side), lib.name, lib.version)))
    return sorted(x for x in other if x != stage)


def _refusal(prof: Profile, s: Scan, where: Callable[[], str | None], cap: Callable[[], dict]) -> str | None:
    root, side = Path(s.root), Path(s.side)
    lib = s.library
    try:
        domains.check_side(root, None, side)
    except ValueError as e:
        return str(e)
    if not root.is_dir():
        return f"{root}: no data root"
    if lib.cutoff not in bs.CUTOFFS:
        return f"library {lib.name}: cutoff {lib.cutoff!r} is not one of {', '.join(bs.CUTOFFS)}"
    if not runstep._NAME.fullmatch(bs.scan_name(lib)) or "/" in lib.name + lib.version:
        return f"bad library name or version {lib.name!r} {lib.version!r}"
    if not Path(lib.hmm).is_file():
        return f"{lib.hmm}: no HMM file"
    if not (isinstance(s.rate_factor, (int, float)) and s.rate_factor > 0):
        return f"--rate-factor {s.rate_factor!r}: must be above 0"
    if s.cpus < 1 or (s.jobs is not None and s.jobs < 1):
        return f"--jobs {s.jobs} and --cpus {s.cpus}: each must be at least 1"
    if s.shard_residues is not None and s.shard_residues < 1:
        return f"--shard-residues {s.shard_residues}: must be at least 1"
    if work_dir(side).is_relative_to(root.resolve()):
        return f"{work_dir(side)}: the backfill's scratch may not lie under the data root"
    if prof.backfill_slice is not None:
        cg = where()
        if not runstep.in_backfill_slice(cg, os.getuid(), prof.backfill_slice):
            return (f"this process runs in cgroup {cg}, not in a unit of the profile's backfill slice "
                    f"{prof.backfill_slice}: start it with systemd-run --user --slice={prof.backfill_slice} "
                    f"--unit=biobox-bf-<n> (design §2.3), so that its run-steps are left out of the build's count")
        try:
            how = cap()
        except runstep.NoCap as e:
            return str(e)
        if how.get("how") == "opened":
            return (f"run-step would open a systemd-run --user --scope of its own (mem_scope {prof.mem_scope} is "
                    f"tighter than any cap it finds above it), which would start outside the slice "
                    f"{prof.backfill_slice}; give the unit a MemoryMax at or under mem_scope")
    return None


def run(prof: Profile, s: Scan, *, run: bs.Runner | None = None, rescan_run: bs.Runner | None = None,
        clock: Callable[[], datetime] = datetime.now, cpu: Callable[[], runstep.CpuUse] | None = None,
        load: Callable[[], float] | None = None, where: Callable[[], str | None] | None = None,
        cap: Callable[[], dict] | None = None, _hook: bs.Hook | None = None) -> int:
    """`bio-box backfill run` (module docstring): 0 when every stage of the queue is complete in the backfill root,
    2 refused, 75 STOP, 3 the rate guard, else the failing step's code. `run` (tests only) stands in for the
    run-step processes (`runstep.run_step`'s signature), `rescan_run` for a lost run's rescan process; `clock`,
    `cpu` and `load` for the readings of the allowance; `where` for this process's cgroup and `cap` for
    `runstep.memory_cap` (the slice check); `_hook` is passed `after:<step>` and `hold:<step>` as build-stage's is."""
    root, side = Path(s.root).resolve(), Path(s.side).resolve()
    s = dataclasses.replace(s, root=root, side=side)
    where = where or (lambda: runstep._cgroup_of(Path(runstep.PROC_ROOT), os.getpid()))
    cap = cap or (lambda: runstep.memory_cap(prof.mem_scope, require=prof.require_mem_cap))
    why = _refusal(prof, s, where, cap)
    if why is not None:
        _say(f"refused: {why}")
        return runstep.EXIT_REFUSED
    if _stopped(s, "starting"):
        return runstep.EXIT_STOP
    for d in (side, scratch_of(side)):
        d.mkdir(parents=True, exist_ok=True)
    own = own_profile(prof, side)
    runner = run if run is not None else bs._process_runner(bs._profile_file(own, scratch_of(side)))
    rescan = rescan_run if rescan_run is not None else bs._rescan_process
    reading = runstep.reader(prof) if cpu is None else cpu
    load_avg = runstep._load1 if load is None else load
    first = runstep.allowance(prof, clock(), reading(), load1=load_avg())
    _say(f"data root {root}, backfill root {side}, {bs.scan_name(s.library)}: {first.line}")
    last = [first.threads]

    def allow(threads: int) -> int:
        a = runstep.allowance(prof, clock(), reading(), threads=threads, load1=load_avg())
        if a.threads != last[0]:
            _say(f"{a.line} (was {last[0]})")
            last[0] = a.threads
        return a.threads

    jobs = s.jobs if s.jobs is not None else max(1, first.threads // s.cpus)
    q = [e for e in queue(s) if e["state"] in ("partial", "todo")]
    named = [f"{e['stage']} ({e['tier']}, {e['est_cpu_min']:,.1f} CPU-min)" for e in q]
    _say(f"queue: {', '.join(named) or 'empty'}")
    for i, e in enumerate(q):
        try:
            code = _scan_stage(own, s, e["stage"], runner, rescan, jobs, allow, _hook)
        except GuardStop as g:
            _say(f"stopped by the rate guard: {g}; the build is not affected (DEC-64)")
            code = EXIT_GUARD
        if code is not None:
            _say(f"not reached: {', '.join(x['stage'] for x in q[i:])} (the first of them stopped with {code})")
            return code
    _say(f"done: {len(q)} stage(s) scanned into {side}")
    return 0


def _stopped(s: Scan, before: str) -> bool:
    for r in (Path(s.root), Path(s.side)):
        if (r / "STOP").exists():
            _say(f"{r / 'STOP'} exists; stopping before {before}")
            return True
    return False


def _guard(s: Scan, stage: str, p: dict, step: str) -> None:
    """Judge one shard (module docstring, the rate guard): its line in the rate log once; GuardStop above
    `STOP_ABOVE`."""
    k = int(step.rsplit("-", 1)[1])
    est = bs.scan_cpu_min(p["shards"][k]["residues"]) * s.rate_factor
    logged = next((x for x in _rate_log(Path(s.side)) if x["stage"] == stage and x["step"] == step), None)
    if logged is None:
        rec = _rec(Path(s.side), stage, step)
        if not rec.is_file():
            return
        cpu_min = float(json.loads(rec.read_text())["cpu_min"])
        band = judge(cpu_min, est, s.judge_cpu_min)
        if band is None:
            return
        logged = {"stage": stage, "step": step, "cpu_min": cpu_min, "est_cpu_min": round(est, 6),
                  "ratio": round(cpu_min / est, 4), "band": band, "rate_factor": s.rate_factor}
        with rate_path(Path(s.side)).open("a") as fh:
            fh.write(json.dumps(logged, sort_keys=True) + "\n")
        if band != "ok":
            _say(f"{stage}.{step}: {cpu_min:,.2f} CPU-minutes against its estimate {est:,.2f}, ratio "
                 f"{logged['ratio']:.3f}: {band} (rate log {rate_path(Path(s.side))})")
    if logged["band"] == "stop":
        raise GuardStop(f"{stage}.{step} used {logged['ratio']:.3f} times its estimate, above {STOP_ABOVE}")


def _scan_stage(own: Profile, s: Scan, stage: str, runner: bs.Runner, rescan: bs.Runner, jobs: int,
                allow: Callable[[int], int], hook: bs.Hook | None) -> int | None:
    """One stage's scan into the backfill root (module docstring); None when its merge is published."""
    root, side, lib = Path(s.root), Path(s.side), s.library
    name, scratch, hmm = bs.scan_name(lib), scratch_of(side), str(Path(lib.hmm).resolve())
    cpus = s.cpus
    per_shard = s.shard_residues if s.shard_residues is not None else \
        max(1, int(bs.shard_residues(own) / s.rate_factor))

    def dm(action: str, *extra: str) -> tuple[str, ...]:
        return ("stage", "domains", action, "--root", str(root), "--side", str(side), "--gene-call-version",
                s.gene_call_version, "--stage", stage, "--library", lib.name, "--library-version", lib.version, *extra)

    def one(step: bs.Step) -> int | None:
        if _stopped(s, f"{stage}.{step.name}"):
            return runstep.EXIT_STOP
        if not bs._record(side, step).exists() or bs._intent(side, step).exists():
            code = bs._hold_step(side, step, 1, allow, hook)
            if code is not None:
                return code
        code = runner(own, side, step.run_stage, step.name, [sys.executable, "-m", step.module, *step.argv],
                      threads=1)
        if code != 0:
            _say(f"{stage}.{step.name} exited {code}; the next call resumes at this step")
            return code
        return None

    def guarded(prof_: Profile, root_: Path, stage_: str, step_: str, cmd, *, threads: int) -> int:
        if (root / "STOP").exists():  # run-step checks its own root, the backfill root, itself
            _say(f"{root / 'STOP'} exists; not starting {stage_}.{step_}")
            return runstep.EXIT_STOP
        return runner(prof_, root_, stage_, step_, cmd, threads=threads)

    seq = [stage, *seq_stages(s, stage)]
    plan_step = bs.Step(stage, f"{name}.plan", dm("plan", "--hmm", hmm, "--cutoff", lib.cutoff, "--shard-residues",
                                                  str(per_shard), "--seq-stages", ",".join(seq)))
    code = one(plan_step)
    if code is not None:
        return code
    if hook is not None:
        hook(f"after:{plan_step.name}")
    p = domains.read_plan(root, stage, lib.name, lib.version, side=side)
    res = sum(x["residues"] for x in p["shards"])
    c = p.get("copy", {})
    _say(f"{stage}.{name}: copies {c.get('proteins', 0):,} proteins from "
         f"{', '.join(domains._src_id(x) for x in c.get('sources', [])) or 'no stage'}; scans {res:,} residues in "
         f"{len(p['shards'])} shards, estimated at {bs.scan_cpu_min(res) * s.rate_factor:,.1f} CPU-minutes")
    shards = [bs.Step(stage, f"{name}.shard-{k:05d}", dm("shard", "--hmm", hmm, "--shard", str(k), "--cpus",
                                                         str(cpus), "--tmp", str(scratch)))
              for k in range(len(p["shards"]))]
    merge = bs.Step(stage, name, dm("merge", "--tmp", str(scratch)))
    shard_names = {x.name for x in shards}

    def judged(point: str) -> None:
        if hook is not None:
            hook(point)
        what, _, step = point.partition(":")
        if what == "after" and step in shard_names:
            _guard(s, stage, p, step)

    code = bs._run_shards(own, side, merge, shards, jobs, cpus, guarded, judged, allow)
    if code is not None:
        return code
    todo = []
    for k in range(len(shards)):
        why = domains.run_problem(root, stage, lib.name, lib.version, k, scratch, side=side)
        if why is None:
            continue
        _say(f"{stage}.{shards[k].name}: its run record exists, but its run in {scratch} {why}; scanning it again "
             f"into scratch (its published record stays; the new run must reproduce it)")
        todo.append(bs.Step(stage, f"{shards[k].name}.rescan",
                            ("rescan", "--root", str(root), "--side", str(side), "--stage", stage, "--library",
                             lib.name, "--library-version", lib.version, "--hmm", hmm, "--shard", str(k), "--cpus",
                             str(cpus), "--tmp", str(scratch)), module="biobox.l1.domains"))
    if todo:
        code = bs._launch(own, side, todo, jobs, cpus, rescan, hook, allow)
        if code is not None:
            return code
    code = one(merge)
    if code is not None:
        return code
    if hook is not None:
        hook(f"after:{merge.name}")
    shutil.rmtree(domains.run_path(scratch, root, stage, lib.name, lib.version, 0, side=side).parent,
                  ignore_errors=True)
    return None
