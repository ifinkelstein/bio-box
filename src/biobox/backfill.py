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
The unit itself (`systemd-run --user --slice=<slice> --unit=biobox-bf-<n> ...`) is started by the runbook (card
B-86f); the controller below does not start it. Without the key (the pod, DEC-109 (5)) it runs as any job of the
account and counts.

    python -m biobox.backfill control --profile P --root D [--side B] [--dry-run] [--cores N] [--shard-threads T]
        [--margin M] [--poll-s S] [--hold-s H] [--placement] [--jsonl F] [--max-polls K]

The controller (card B-86b; design §2.2, §2.4, §5): the gate that keeps the backfill off the build's cores. A weight
does not (design §1: `CPUWeight=idle` on the step's cores left a 16-thread step at `1.272x`, a thread on the other
hardware thread of its cores at `1.36x`, both *measured* on wilkcomp02, 2026-12-08); other cores do (`1.028x`). So:

- At its start it sets the profile's slice `CPUWeight=idle`, `MemoryMax=<backfill_mem_max>`, `MemorySwapMax=0`
  (`systemctl --user set-property --runtime`) and starts it, so the slice's cgroup lives between backfill units.
- Every `POLL_S` it reads the build's CPU `b` from the cgroup tree: the change of `usage_usec` in the user manager's
  `cpu.stat` (`/user.slice/user-<uid>.slice/user@<uid>.service`) less the slice's, over the poll. A poll where the
  slice appeared or vanished between the two reads, or either counter fell or is unreadable, is no reading.
- `free = cores - ceil(b) - margin`, `cores` the host's physical cores (sysfs topology: (package, core) pairs of the
  online CPUs). While thawed the slice gets `CPUQuota = free x 100%` with `free` the fewest of the last `HOLD_S`: a
  quota is lowered at the poll that sees fewer free cores and raised only when more have held for `HOLD_S`.
- Holds: no reading; fewer free cores than one shard's threads; `b` up by more than `margin` since the last poll (a
  wide step starting); a process of the account outside the slice running `mmseqs prefilter` or `mmseqs linclust`
  (its argv, `/proc/<pid>/cmdline`); `MemAvailable` under the slice's `MemoryMax` plus `MEM_HEADROOM_BYTES`. While
  any holds the slice is frozen (`systemctl --user freeze`); it is thawed (the quota set first) once every hold has
  been clear for `HOLD_S`. A frozen shard keeps its memory and loses no work; a build step can share cores with the
  backfill for at most one poll.
- It acts on the slice's state as the cgroup tree shows it (`cgroup.events` `frozen`, `cpu.max`), not on what it last
  did, so a slice thawed by hand or made again by a new backfill unit is brought back to the gate's state; while the
  slice has no cgroup there is nothing to act on.
- STOP (`<D>/STOP` or `<B>/STOP`): it goes on gating, so frozen shards end as cores come free and see STOP, and
  exits with 75 once the slice holds no process (`cgroup.events` `populated 0`). On any other exit (SIGTERM, an error)
  it freezes the slice if it holds processes: the backfill never runs ungated.
- `--dry-run` decides the same and only logs what it would run (`would freeze ...`); it runs no `systemctl`.
- `--placement` also counts, each poll, the build's running threads on a core where a backfill thread runs
  (`/proc/<pid>/task/<tid>/stat` fields 3 and 39), the count B-86b's acceptance on OCI asks for; `--jsonl` writes one
  line per poll (readings, holds, decision, actions).
- It refuses (2) without the profile's `backfill_slice` (the pod, DEC-109 (5)) or `backfill_mem_max`, when it runs
  inside the slice itself (it would freeze itself), and, live, without `systemctl` on its PATH. It must run on the host
  where `systemctl --user` reaches the account's manager: the image holds no `systemctl`, so inside it only
  `--dry-run` can run.
The numbers `POLL_S`, `MARGIN_CORES`, `HOLD_S` and `MEM_HEADROOM_BYTES` are the design's *estimates* (§9 item 6).
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import math
import os
import shutil
import signal
import subprocess
import sys
import time
from collections import deque
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

from biobox import runstep
from biobox import stage as bs
from biobox.l0seq import store
from biobox.l1 import domains
from biobox.l1.genecall import GENE_CALL_VERSION
from biobox.profile import Profile
from biobox.profile import load as load_profile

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


# ---- The controller (card B-86b; module docstring) -------------------------------------------------------------------

POLL_S = 2.0  # *estimate* (design §2.2, §9 item 6): a build step may share cores with the backfill at most this long
MARGIN_CORES = 2  # *estimate* (same): cores left free beside the build's; a rise above it freezes at once
HOLD_S = 30.0  # *estimate* (same): how long every hold must have been clear before a thaw or a larger quota
MEM_HEADROOM_BYTES = 16 * 1024 ** 3  # *estimate* (design §2.4): MemAvailable kept above the slice's MemoryMax
PREFILTER = ("prefilter", "linclust")  # design §2.4: the clustering modules that take the host's memory
SYS_ROOT = Path("/sys")


@dataclass(frozen=True)
class Gate:
    """The controller's settings (module docstring): the slice and its `MemoryMax` (systemd syntax), the host's
    physical `cores`, one shard's threads, and the design's estimates."""
    slice: str
    mem_max: str
    cores: int
    shard_threads: int = bs.DEFAULT_SCAN_CPUS
    margin: int = MARGIN_CORES
    poll_s: float = POLL_S
    hold_s: float = HOLD_S
    mem_headroom: int = MEM_HEADROOM_BYTES
    dry_run: bool = False
    placement: bool = False


def _ctl_say(msg: str) -> None:
    runstep.log("backfill-control", msg)


def _cpu_list(text: str) -> list[int]:
    """CPUs of a sysfs list (`0-35,72`)."""
    out = []
    for part in text.strip().split(","):
        if part:
            a, _, b = part.partition("-")
            out.extend(range(int(a), int(b or a) + 1))
    return out


def topology(sys_root: str | Path = SYS_ROOT) -> dict[int, tuple[int, int]]:
    """{cpu: (package, core)} of the online CPUs (sysfs `devices/system/cpu`): the hardware threads of one core share
    the pair, and core ids repeat across packages."""
    base = Path(sys_root) / "devices" / "system" / "cpu"
    out = {}
    for c in _cpu_list((base / "online").read_text()):
        t = base / f"cpu{c}" / "topology"
        out[c] = (int((t / "physical_package_id").read_text()), int((t / "core_id").read_text()))
    return out


def _usage_usec(cg: Path) -> int | None:
    try:
        for ln in (cg / "cpu.stat").read_text().splitlines():
            k, _, v = ln.partition(" ")
            if k == "usage_usec":
                return int(v)
    except (OSError, ValueError):
        pass
    return None


def _events(cg: Path) -> dict[str, int] | None:
    """The cgroup's `cgroup.events` (`populated`, `frozen`), or None when it has no cgroup."""
    try:
        return {k: int(v) for k, _, v in (ln.partition(" ") for ln in (cg / "cgroup.events").read_text().splitlines())
                if v.strip().isdigit()}
    except OSError:
        return None


def _quota_pct(cg: Path) -> int | None:
    """The cgroup's `cpu.max` as systemd's `CPUQuota=` percent, None for `max` (no quota) or no file."""
    try:
        quota, period = (cg / "cpu.max").read_text().split()[:2]
        return None if quota == "max" else round(int(quota) * 100 / int(period))
    except (OSError, ValueError):
        return None


def mem_available(proc_root: str | Path = runstep.PROC_ROOT) -> int | None:
    """`MemAvailable` of `/proc/meminfo` in bytes, or None."""
    try:
        for ln in (Path(proc_root) / "meminfo").read_text().splitlines():
            if ln.startswith("MemAvailable:"):
                return int(ln.split()[1]) * 1024
    except (OSError, ValueError, IndexError):
        pass
    return None


def _systemctl(args: list[str]) -> int:
    r = subprocess.run(["systemctl", "--user", *args], capture_output=True, text=True)
    if r.returncode != 0:
        _ctl_say(f"systemctl --user {' '.join(args)} exited {r.returncode}: {r.stderr.strip()[:300]}")
    return r.returncode


class Controller:
    """The gate (module docstring). `start` once, then `poll` every `gate.poll_s` (`run` does both); every host fact
    is read under `cg_root` (the cgroup v2 mount), `proc_root` and `sys_root`, `clock` is monotonic seconds, and
    `systemctl` runs `systemctl --user <args>` (returns its exit code). `pid` is the controller's own process (left
    out of the placement count); `stops` the roots whose `STOP` it obeys."""

    def __init__(self, gate: Gate, *, uid: int | None = None, pid: int | None = None, stops: Sequence[Path] = (),
                 cg_root: str | Path = runstep.CGROUP_ROOT, proc_root: str | Path = runstep.PROC_ROOT,
                 sys_root: str | Path = SYS_ROOT, clock: Callable[[], float] = time.monotonic,
                 systemctl: Callable[[list[str]], int] = _systemctl, say: Callable[[str], None] = _ctl_say,
                 jsonl: Path | None = None):
        self.gate = gate
        self.uid = os.getuid() if uid is None else uid
        self.pid = os.getpid() if pid is None else pid
        self.stops = tuple(Path(x) for x in stops)
        self.proc = Path(proc_root)
        self.account = Path(cg_root) / f"user.slice/user-{self.uid}.slice/user@{self.uid}.service"
        self.slice_dir = self.account / gate.slice
        self.clock, self.systemctl, self.say, self.jsonl = clock, systemctl, say, jsonl
        self.topo = topology(sys_root) if gate.placement else {}
        self.mem_floor = (runstep.size_bytes(gate.mem_max) or 0) + gate.mem_headroom
        self._last: tuple[float, int | None, int | None] | None = None
        self._prev_b: float | None = None
        self._clear_since: float | None = None
        self._frees: deque[tuple[float, int]] = deque()
        self._v_frozen, self._v_quota = False, None  # the dry run's slice
        self._stopping = False

    def _read(self) -> tuple[float, int | None, int | None]:
        return self.clock(), _usage_usec(self.account), _usage_usec(self.slice_dir)

    def _build_cpus(self, now: tuple[float, int | None, int | None]) -> tuple[float | None, str]:
        """The build's CPUs since the last read (module docstring), or None and why."""
        if self._last is None:
            return None, "no earlier read"
        (t0, a0, s0), (t1, a1, s1) = self._last, now
        if a0 is None or a1 is None:
            return None, f"no usage_usec in {self.account / 'cpu.stat'}"
        if (s0 is None) != (s1 is None):
            return None, f"the slice {self.gate.slice} {'appeared' if s0 is None else 'vanished'} between two reads"
        d_acc, d_slice = a1 - a0, (0 if s0 is None else s1 - s0)
        if d_acc < 0 or d_slice < 0 or t1 <= t0:
            return None, "a counter or the clock went back"
        return max(0, d_acc - d_slice) / 1e6 / (t1 - t0), ""

    def _scan(self) -> tuple[list[str], dict | None]:
        """The account's clustering prefilters outside the slice ("<pid> mmseqs <module>"), and the placement count
        when asked (module docstring)."""
        found, build, back = [], [], []
        try:
            pids = sorted(int(d.name) for d in os.scandir(self.proc) if d.name.isdigit())
        except OSError:
            pids = []
        for pid in pids:
            d = self.proc / str(pid)
            try:
                status = (d / "status").read_text()
                argv = (d / "cmdline").read_bytes().split(b"\0")
            except OSError:
                continue
            uid = next((int(ln.split()[1]) for ln in status.splitlines() if ln.startswith("Uid:")), None)
            if uid != self.uid:
                continue
            inside = runstep.in_backfill_slice(runstep._cgroup_of(self.proc, pid), self.uid, self.gate.slice)
            if not inside and len(argv) > 1 and os.path.basename(argv[0]) == b"mmseqs" and \
                    argv[1].decode(errors="replace") in PREFILTER:
                found.append(f"{pid} mmseqs {argv[1].decode()}")
            if self.gate.placement and pid != self.pid:
                try:
                    tasks = list((d / "task").iterdir())
                except OSError:
                    tasks = []
                for t in tasks:
                    try:
                        raw = (t / "stat").read_bytes()
                        rest = raw[raw.rindex(b")") + 2:].split()
                        if rest[0] == b"R":
                            (back if inside else build).append(int(rest[36]))
                    except (OSError, ValueError, IndexError):
                        continue
        if not self.gate.placement:
            return found, None
        cores = {self.topo.get(c) for c in back}
        return found, {"build_running": len(build), "backfill_running": len(back),
                       "shared": sum(1 for c in build if self.topo.get(c) in cores)}

    def _slice_state(self) -> tuple[bool | None, int | None, bool]:
        """(frozen, quota percent, populated) of the slice: the dry run's own for the first two; frozen None when the
        slice has no cgroup."""
        ev = _events(self.slice_dir)
        populated = bool(ev and ev.get("populated"))
        if self.gate.dry_run:
            return self._v_frozen, self._v_quota, populated
        if ev is None:
            return None, None, False
        return ev.get("frozen") == 1, _quota_pct(self.slice_dir), populated

    def _do(self, args: list[str], why: str) -> str:
        line = " ".join(args)
        if self.gate.dry_run:
            self.say(f"would {line}: {why}")
            if args[0] in ("freeze", "thaw"):
                self._v_frozen = args[0] == "freeze"
            elif args[0] == "set-property" and args[-1].startswith("CPUQuota="):
                self._v_quota = int(args[-1].removeprefix("CPUQuota=").rstrip("%"))
            return line
        rc = self.systemctl(args)
        self.say(f"{line}: {why}" + ("" if rc == 0 else f" (systemctl exited {rc}; the next poll tries again)"))
        return line

    def start(self) -> bool:
        """The slice's properties (design §2.1) and the first read; False when they could not be set."""
        g = self.gate
        self.say(f"slice {g.slice}, {g.cores} cores, margin {g.margin}, shard threads {g.shard_threads}, poll "
                 f"{g.poll_s:g} s, hold {g.hold_s:g} s, MemoryMax {g.mem_max}, MemAvailable floor "
                 f"{self.mem_floor / 1024 ** 3:.1f} GiB{', dry run: runs no systemctl' if g.dry_run else ''}")
        ok = True
        props = ["set-property", "--runtime", g.slice, "CPUWeight=idle", f"MemoryMax={g.mem_max}", "MemorySwapMax=0"]
        if g.dry_run:
            self._do(props, "the slice's properties (design §2.1)")
            self._do(["start", g.slice], "so its cgroup lives between backfill units")
            ev = _events(self.slice_dir) or {}
            self._v_frozen, self._v_quota = ev.get("frozen") == 1, _quota_pct(self.slice_dir)
        else:
            if self.systemctl(props) != 0:
                self.say(f"could not set the properties of {g.slice}: {' '.join(props)}")
                ok = False
            if ok and self.systemctl(["start", g.slice]) != 0:
                self.say(f"could not start {g.slice}; a backfill unit will make its cgroup")
        self._last = self._read()
        return ok

    def poll(self) -> dict:
        """One poll (module docstring): read, decide, act; the decision record (also a line of `jsonl`)."""
        g = self.gate
        now = self._read()
        t = now[0]
        b, why = self._build_cpus(now)
        self._last = now
        holds, free = [], None
        if b is None:
            holds.append(f"no reading: {why}")
        else:
            free = g.cores - math.ceil(round(b, 2)) - g.margin
            if self._prev_b is not None and b - self._prev_b > g.margin:
                holds.append(f"spike: the build rose from {self._prev_b:.2f} to {b:.2f} CPUs in one poll")
            if free < g.shard_threads:
                holds.append(f"cores: {free} free of {g.cores} (build {b:.2f} CPUs, margin {g.margin}), under one "
                             f"shard's {g.shard_threads} threads")
            self._frees.append((t, free))
        self._prev_b = b
        while self._frees and self._frees[0][0] < t - g.hold_s:
            self._frees.popleft()
        found, placement = self._scan()
        if found:
            holds.append(f"prefilter: {', '.join(found)}")
        mem = mem_available(self.proc)
        if mem is None or mem < self.mem_floor:
            gib = 1024 ** 3
            holds.append("memory: " + ("no MemAvailable" if mem is None else
                                       f"MemAvailable {mem / gib:.1f} GiB under {self.mem_floor / gib:.1f}"))
        if not self._stopping:
            hit = next((r / "STOP" for r in self.stops if (r / "STOP").exists()), None)
            if hit is not None:
                self._stopping = True
                self.say(f"{hit} exists: gating on until the slice {g.slice} holds no process, then exiting")
        if holds:
            self._clear_since = None
        elif self._clear_since is None:
            self._clear_since = t
        thaw = not holds and t - self._clear_since >= g.hold_s
        quota = min(f for _, f in self._frees) * 100 if thaw else None
        frozen, cur, populated = self._slice_state()
        acted = []
        if frozen is not None:
            if thaw:
                state = f"clear for {t - self._clear_since:.0f} s; build {b:.2f} CPUs"
                if cur != quota:
                    acted.append(self._do(["set-property", "--runtime", g.slice, f"CPUQuota={quota}%"],
                                          f"{quota // 100} free cores of {g.cores} ({state}, margin {g.margin})"))
                if frozen:
                    acted.append(self._do(["thaw", g.slice], f"{state}; CPUQuota={quota}%"))
            elif not frozen:
                acted.append(self._do(["freeze", g.slice], "; ".join(holds) or
                                      f"clear for {t - self._clear_since:.0f} s of {g.hold_s:g}"))
        if placement and placement["shared"]:
            self.say(f"placement: {placement['shared']} of {placement['build_running']} running build threads on a "
                     f"core where a backfill thread runs")
        d = {"t": t, "build_cpus": None if b is None else round(b, 4), "free_cores": free, "holds": holds,
             "frozen": not thaw, "quota_pct": quota, "mem_available": mem, "placement": placement, "acted": acted,
             "populated": populated, "stopping": self._stopping}
        if self.jsonl is not None:
            with Path(self.jsonl).open("a") as fh:
                fh.write(json.dumps(d, sort_keys=True) + "\n")
        return d

    def run(self, sleep: Callable[[float], None] = time.sleep, max_polls: int | None = None) -> int:
        """Poll until STOP and an empty slice (75) or `max_polls` polls (0); on every exit the slice is left frozen
        when it holds processes (`shutdown`)."""
        n = 0
        try:
            while True:
                sleep(self.gate.poll_s)
                d = self.poll()
                n += 1
                if d["stopping"] and not d["populated"]:
                    self.say(f"STOP: the slice {self.gate.slice} holds no process; exiting")
                    return runstep.EXIT_STOP
                if max_polls is not None and n >= max_polls:
                    return 0
        finally:
            self.shutdown()

    def shutdown(self) -> None:
        """Freeze the slice if it holds processes and is not frozen (never in a dry run)."""
        if self.gate.dry_run:
            return
        frozen, _, populated = self._slice_state()
        if frozen is False and populated:
            self._do(["freeze", self.gate.slice], "the controller is exiting; the backfill never runs ungated")


def control(prof: Profile, root: Path, side: Path, *, dry_run: bool = False, cores: int | None = None,
            shard_threads: int = bs.DEFAULT_SCAN_CPUS, margin: int = MARGIN_CORES, poll_s: float = POLL_S,
            hold_s: float = HOLD_S, placement: bool = False, jsonl: Path | None = None, max_polls: int | None = None,
            uid: int | None = None, pid: int | None = None, cg_root: str | Path = runstep.CGROUP_ROOT,
            proc_root: str | Path = runstep.PROC_ROOT, sys_root: str | Path = SYS_ROOT,
            clock: Callable[[], float] = time.monotonic, sleep: Callable[[float], None] = time.sleep,
            systemctl: Callable[[list[str]], int] = _systemctl, which: Callable[[str], str | None] = shutil.which,
            say: Callable[[str], None] = _ctl_say) -> int:
    """`python -m biobox.backfill control` (module docstring): 2 refused, 75 after STOP, 1 when the slice's
    properties could not be set, 0 after `max_polls`."""
    uid = os.getuid() if uid is None else uid
    pid = os.getpid() if pid is None else pid
    why = None
    if prof.backfill_slice is None:
        why = "the profile names no backfill_slice: no backfill on this host (DEC-109 (5))"
    elif runstep.size_bytes(prof.backfill_mem_max) is None:
        why = f"the profile's backfill_mem_max {prof.backfill_mem_max!r} is not a systemd MemoryMax= size"
    elif runstep.in_backfill_slice(runstep._cgroup_of(Path(proc_root), pid), uid, prof.backfill_slice):
        why = (f"this process runs in the slice {prof.backfill_slice} it controls and would freeze itself; start it "
               f"in a unit of its own (systemd-run --user --unit=biobox-bf-control ...)")
    elif not dry_run and which("systemctl") is None:
        why = ("no systemctl on PATH: the controller runs on the host, where systemctl --user reaches the account's "
               "manager (the image holds none); inside the image only --dry-run")
    elif shard_threads < 1 or margin < 0 or poll_s <= 0 or hold_s < 0:
        why = f"--shard-threads {shard_threads}, --margin {margin}, --poll-s {poll_s}, --hold-s {hold_s}: out of range"
    if why is None and cores is None:
        try:
            cores = len(set(topology(sys_root).values()))
        except (OSError, ValueError) as e:
            why = f"no CPU topology under {sys_root} ({e}); give --cores"
    if why is None and cores < 1:
        why = f"--cores {cores}: must be at least 1"
    if why is not None:
        say(f"refused: {why}")
        return runstep.EXIT_REFUSED
    gate = Gate(slice=prof.backfill_slice, mem_max=prof.backfill_mem_max, cores=cores, shard_threads=shard_threads,
                margin=margin, poll_s=poll_s, hold_s=hold_s, dry_run=dry_run, placement=placement)
    ctl = Controller(gate, uid=uid, pid=pid, stops=(Path(root), Path(side)), cg_root=cg_root, proc_root=proc_root,
                     sys_root=sys_root, clock=clock, systemctl=systemctl, say=say, jsonl=jsonl)
    if not ctl.start():
        return 1
    return ctl.run(sleep=sleep, max_polls=max_polls)


def _exit_on(signum: int, frame) -> None:
    raise SystemExit(128 + signum)


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m biobox.backfill", description="the backfill controller (B-86b)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("control", help="gate the profile's backfill slice to whole idle cores (module docstring)")
    c.add_argument("--profile", required=True, help="host profile YAML (its backfill_slice and backfill_mem_max)")
    c.add_argument("--root", required=True, help="the data root (its STOP is obeyed)")
    c.add_argument("--side", help="the backfill root (default: the profile's backfill_root, else "
                                  "<profile tmp>/backfill/root; its STOP is obeyed)")
    c.add_argument("--dry-run", action="store_true", help="decide and log only; run no systemctl")
    c.add_argument("--cores", type=int, help="physical cores (default: the sysfs topology)")
    c.add_argument("--shard-threads", type=int, default=bs.DEFAULT_SCAN_CPUS, help="one shard's threads")
    c.add_argument("--margin", type=int, default=MARGIN_CORES)
    c.add_argument("--poll-s", type=float, default=POLL_S)
    c.add_argument("--hold-s", type=float, default=HOLD_S)
    c.add_argument("--placement", action="store_true", help="count build threads on backfill cores each poll")
    c.add_argument("--jsonl", type=Path, help="one line per poll")
    c.add_argument("--max-polls", type=int, help="exit (0) after this many polls")
    a = ap.parse_args(argv)
    prof = load_profile(a.profile)
    for s in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
        signal.signal(s, _exit_on)
    return control(prof, Path(a.root), Path(a.side) if a.side else side_root(prof), dry_run=a.dry_run,
                   cores=a.cores, shard_threads=a.shard_threads, margin=a.margin, poll_s=a.poll_s, hold_s=a.hold_s,
                   placement=a.placement, jsonl=a.jsonl, max_polls=a.max_polls)


if __name__ == "__main__":
    sys.exit(main())
