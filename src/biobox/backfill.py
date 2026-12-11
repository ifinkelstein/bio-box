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
B-86f); the controller does not start it. Without the key (the pod, DEC-109 (5)) it runs as any job of the account
and counts.

The controller (cards B-86b, B-86g) that gates the slice to whole idle cores lives in `biobox.backfill_gate`, run on
the host by `python3 -I src/biobox/backfill_gate.py control --slice S --mem-max M --root D [--side B] ...` (it calls
`systemctl --user`, which the image lacks, so it uses the standard library alone); its names (`Gate`, `Controller`,
`control`, `topology`, ...) are re-exported here.

Admission (card B-86d, design §3.3):

    bio-box backfill admit --profile P --root D --side B --stages S1,S2 [--refdb F] [--tsv T --release R]

For each stage of `--stages` (the release train's plan) and each library whose scan of it lies in `B` (its plan
`l1/domain_scan/library=<L>/stage=<S>/plan.json`): `incomplete` when its merge record `runs/stage=<S>/domains-<L>.json`
is missing in `B` or an intent file lies beside it; `in_root` when `D` holds a record or any file of that step (a
build scanned it, or it was admitted before); else it is admitted by one `run-step` on `D`, stage `<S>`, step
`domains-<L>`, whose command (`python -m biobox.backfill admit ...`, `admit_one`) copies into `$BIOBOX_STAGING` the
plan, the shard records, the domain files and the ledger, after checking: every file's bytes and sha256 against its
run record in `B` (plan, every shard, merge; each shard record of this plan), that the merge published only domain
files and ledger, that the `protein_seq` files (and the shared-contig files) the plan names are in `D` with the plan's
sizes, that the plan's `hmm_sha256` is the library's `refdb.yaml` entry (`--refdb`, default the tree's), and that
every copy source's files are in `D` with the plan's bytes and sha256. A plan that copies from a stage in the backfill
root (`"root": "side"`, card B-86c) is admitted after that stage (whatever the order of `--stages`), and refused when
that stage is not admitted (not among `--stages`, incomplete or refused): its rows were copied from files that must
be in the data root for the record to hold. run-step publishes the lot at once, so `domains.sources` and
`stage.build_stage` read the stage as scanned with the library, as after a build. Anything refused is reported with
why and nothing of it is written; the call goes on with the rest and exits 1 (0 when nothing was refused, 75 on STOP).
DEC-109 (3), no release holds two versions of a library: a version that differs from one the stages of `--stages`
hold (or would hold after this call) is admitted only when every annotated stage among them (holding any version of
the library, or about to) would hold it after this call; otherwise it is admitted nowhere (`held`, one line says
why), which is no failure: the train goes on at the version the stages hold.
`--tsv` writes the admitted stage-libraries (release, stage, library, files, bytes, the backfill's CPU-minutes from
`B`'s run records), keeping the rows of the same `--release` from an earlier call (a first launch run again).
The release train runs it on a first launch only (`release_train.sh`, step 1c); `admitted_by_backfill` tells such a
record (`stage_check.py` item 5).

The near-Cas CRISPR producer an admission leaves owed (card B-86h, design §4.4). A stage built with CRISPR (its default
producer's record, `crispr-<crispr.producer()>`) whose Pfam scan was admitted has no filtered producer of that Pfam
version (card E-15, `crispr-<crispr.near_cas_producer(V)>`), which only an annotated build runs. Admission does not run
it: its files would be published before the train's before listing and be named neither in `admitted.tsv` nor in
`root_added.tsv` (the durable copy). It is recorded as owed instead: `near_cas_owed` reads it from the data root (a
complete admitted `domains-pfam-<V>` record, the default CRISPR record, no complete near-Cas record of `V`), and
`admit` adds one row `owed` (stage, library, the step) per stage of `--stages` that owes one, after the rest, writing
nothing for it (`admitted.tsv` holds admitted rows only). `train_plan.py` names the owed steps of its stages and
refuses a plan whose last stage owes one (build-stage would run it mid-train).
"""

from __future__ import annotations

import argparse
import dataclasses
import hashlib
import json
import os
import shutil
import sys
from collections.abc import Callable
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import yaml

from biobox import ids, runstep
from biobox import stage as bs
from biobox.backfill_gate import (HOLD_S, MARGIN_CORES, MEM_HEADROOM_BYTES, POLL_S, Controller,  # noqa: F401
                                  Gate, control, mem_available, topology)
from biobox.l0seq import store
from biobox.l1 import crispr, domains
from biobox.l1.genecall import GENE_CALL_VERSION
from biobox.profile import Profile
from biobox.registry.schemas import ARTIFACTS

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


# --- admission (card B-86d; module docstring, "Admission") -----------------------------------------------------------

ADMIT_ARGV = ("biobox.backfill", "admit")  # an admitted record's argv holds these two, in this order
TSV_HEAD = ("release", "stage", "library", "files", "bytes", "backfill_cpu_min")
REFUSED_NOTE = "refused.txt"  # written into its staging by a refused `admit_one`, read back by `admit` for its row


def admitted_by_backfill(rec: dict) -> bool:
    """Whether a run record was published by `bio-box backfill admit` (its argv runs `python -m biobox.backfill
    admit`, under whatever limits run-step put around it)."""
    argv = [str(x) for x in (rec.get("argv") or [])]
    return any(tuple(argv[i:i + 2]) == ADMIT_ARGV for i in range(len(argv) - 1))


OWED_WHY = ("the stage was built with CRISPR and its {lib} scan was admitted from the backfill, so it has no filtered "
            "near-Cas producer of {lib} (card E-15; only an annotated build runs it); owed, not run at admission "
            "(card B-86h)")


def near_cas_owed(root: Path, stage: str) -> list[tuple[str, str]]:
    """(Pfam version, step) of each filtered near-Cas CRISPR step (card E-15) the stage owes in the data root `root`
    (card B-86h; module docstring): its default CRISPR step has a complete record, its scan of `pfam-<version>` has a
    complete record published by admission (`admitted_by_backfill`), and the near-Cas step of that version has no
    complete record. A build's scan without its near-Cas step is an unfinished build, not owed."""
    runs = Path(root) / "runs" / f"stage={stage}"
    if not runs.is_dir() or not any(runs.glob("crispr-*.json")):
        return []  # no CRISPR step at all: nothing owed, and MinCED's version is never asked
    pre, vers = f"domains-{crispr.CAS_LIBRARY}-", []
    for p in sorted(runs.glob(f"{pre}*.json")):
        ver = p.name[len(pre):-len(".json")]
        if p.name.endswith(".publishing.json") or ver.endswith(".plan") or ".shard-" in ver:
            continue
        if not _done(root, stage, p.name[:-len(".json")]):
            continue
        try:
            rec = json.loads(p.read_text())
        except (OSError, ValueError):
            continue
        if rec.get("exit_code", 0) == 0 and admitted_by_backfill(rec):
            vers.append(ver)
    if not vers or not _done(root, stage, bs.crispr_name()):
        return []
    out = []
    for ver in vers:
        step = bs.crispr_near_name(bs.Library(crispr.CAS_LIBRARY, ver, Path(f"{crispr.CAS_LIBRARY}-{ver}.hmm"),
                                              "gathering"))
        if not _done(root, stage, step):
            out.append((ver, step))
    return out


def default_refdb() -> Path:
    """The tree's `refdb.yaml` (DEC-12)."""
    from biobox import provenance

    return provenance.REPO / "refdb.yaml"


def _refdb_sha(refdb: Path, name: str, version: str) -> str:
    """The sha256 that `refdb` (a refdb.yaml file) gives the library `name` at `version`; ValueError when it gives none
    or more than one."""
    try:
        doc = yaml.safe_load(Path(refdb).read_text()) or {}
    except OSError as e:
        raise ValueError(f"{refdb}: cannot read the refdb.yaml file ({e})") from e
    hits = [db for db in doc.get("databases") or [] if isinstance(db, dict) and str(db.get("name")) == name
            and str(db.get("version")) == version]
    if len(hits) != 1 or not hits[0].get("sha256"):
        raise ValueError(f"library {name} {version} is not one entry with a sha256 of {refdb} (refdb.yaml): it has "
                         f"{len(hits)}")
    return str(hits[0]["sha256"])


def _side_libraries(side: Path, stage: str) -> list[tuple[str, str, str | None]]:
    """(name, version, why it cannot be admitted or None) of every library with a scan plan of `stage` in the backfill
    root, by name and version."""
    base = Path(side) / ARTIFACTS["domain_scan"].location
    out = []
    for p in sorted(base.glob(f"library=*/stage={stage}/plan.json")) if base.is_dir() else ():
        lib = p.parent.parent.name.removeprefix("library=")
        try:
            doc = json.loads(p.read_text())
            name, ver = str(doc["library"]), str(doc["library_version"])
        except (OSError, ValueError, KeyError, TypeError) as e:
            out.append((lib, "", f"its plan {p} cannot be read ({e})"))
            continue
        if f"{name}-{ver}" != lib or doc.get("stage") != stage:
            out.append((name, ver, f"its plan {p} is of stage {doc.get('stage')} library {name}-{ver}"))
            continue
        out.append((name, ver, None))
    return sorted(out)


def _in_root(root: Path, stage: str, name: str, version: str) -> bool:
    """Whether the data root holds anything of the stage's scan with this library: a run record (or intent) of its
    step, plan or shards, or a file of its domains, ledger or scan directory."""
    lib_dir, step = domains._names(stage, name, version)
    runs = Path(root) / "runs" / f"stage={stage}"
    if runs.is_dir() and (any(runs.glob(f"{step}.json")) or any(runs.glob(f"{step}.publishing.json"))
                          or any(runs.glob(f"{step}.plan*.json")) or any(runs.glob(f"{step}.shard-*.json"))):
        return True
    return any(_has_files(Path(root) / rel) for rel in (lib_dir, f"ledger/stage={stage}/step={step}",
                                                         domains.scan_dir(stage, name, version)))


def _side_deps(side: Path, stage: str, name: str, version: str) -> list[str]:
    """The stages whose rows the stage's plan in the backfill root copies from the backfill root (`"root": "side"`)."""
    p = json.loads((Path(side) / domains.scan_dir(stage, name, version) / "plan.json").read_text())
    return [s["stage"] for s in (p.get("copy") or {}).get("sources", []) if s.get("root") == "side" and "stage" in s]


def _backfill_cpu(side: Path, stage: str, step: str) -> float:
    """The CPU-minutes the backfill's run records of the stage's scan hold: plan, shards and merge."""
    runs = Path(side) / "runs" / f"stage={stage}"
    recs = [runs / f"{step}.json", runs / f"{step}.plan.json", *sorted(runs.glob(f"{step}.shard-*.json"))]
    return sum(float(json.loads(p.read_text()).get("cpu_min") or 0.0) for p in recs
               if p.is_file() and not p.name.endswith(".publishing.json"))


def _root_versions(root: Path, stage: str, name: str) -> set[str]:
    """The versions of library `name` the data root holds for `stage`: a domain or scan directory with files, or the
    run record of a scan step."""
    pre, out = f"library={name}-", set()
    for rel in ("l1/domains", ARTIFACTS["domain_scan"].location):
        base = Path(root) / rel
        for d in base.glob(f"{pre}*/stage={stage}") if base.is_dir() else ():
            if _has_files(d):
                out.add(d.parent.name[len(pre):])
    runs = Path(root) / "runs" / f"stage={stage}"
    for p in runs.glob(f"domains-{name}-*.json") if runs.is_dir() else ():
        if not (p.name.endswith((".publishing.json", ".plan.json")) or ".shard-" in p.name):
            out.add(p.name[len(f"domains-{name}-"):-len(".json")])
    return out


def _mixed_versions(root: Path, stages: list[str], pending: list[tuple[str, str, str]]) -> dict[tuple[str, str], str]:
    """DEC-109 (3), no release holds two versions of a library: {(name, version): why} for each version to admit that
    differs from a version the plan's stages hold (or would hold after this admission) and that some annotated stage
    of the plan (one holding any version of the library, or about to) would not hold after it. Such a version is
    admitted nowhere; the train goes on at the version the stages hold."""
    held = {}
    for name in sorted({n for _, n, _ in pending}):
        have = {s: _root_versions(root, s, name) for s in stages}
        new: dict[str, set[str]] = {}
        for s, n, v in pending:
            if n == name:
                new.setdefault(v, set()).add(s)
        versions = set().union(*have.values(), new)
        if len(versions) <= 1:
            continue
        annotated = {s for s in stages if have[s]}.union(*new.values())
        for v, ss in sorted(new.items()):
            lacking = sorted(s for s in annotated if v not in have[s] and s not in ss)
            if lacking:
                others = ", ".join(f"{name}-{o}" for o in sorted(versions - {v}))
                held[(name, v)] = (
                    f"{name}-{v} is admitted nowhere (DEC-109 (3): no release holds two {name} versions): the plan's "
                    f"stages hold {others}, and {', '.join(lacking)} {'has' if len(lacking) == 1 else 'have'} no "
                    f"complete scan of {name}-{v} in the backfill root; the train goes on at the version they hold")
    return held


def _staging_of(prof: Profile, stage: str, step: str) -> Path:
    return Path(prof.tmp) / "staging" / f"{stage}.{step}"  # as runstep.run_step names it


def admit(prof: Profile, root: Path, side: Path, stages: list[str], *, refdb: Path | None = None,
          run: bs.Runner | None = None, clock: Callable[[], datetime] = datetime.now,
          cpu: Callable[[], runstep.CpuUse] | None = None,
          load: Callable[[], float] | None = None) -> tuple[int, list[dict]]:
    """`bio-box backfill admit` (module docstring, "Admission"): (0, or 1 when anything was refused, or 75 on STOP;
    one row per stage-library of `stages` scanned in the backfill root, with its state: admitted, in_root,
    incomplete, held (DEC-109 (3), `_mixed_versions`) or refused, and why). `run` (tests only) stands in for `runstep.run_step` (its signature); `clock`,
    `cpu` and `load` are passed to it. ValueError when the roots overlap or the data root is missing."""
    root, side = Path(root).resolve(), Path(side).resolve()
    refdb = Path(refdb) if refdb is not None else default_refdb()
    domains.check_side(root, None, side)
    if not root.is_dir():
        raise ValueError(f"{root}: no data root")
    rows: list[dict] = []
    if not side.is_dir():
        _say(f"no backfill root {side}; nothing to admit")
        return 0, rows
    runner = run if run is not None else (
        lambda p, r, st, sp, cmd, *, threads: runstep.run_step(p, r, st, sp, cmd, threads=threads, clock=clock,
                                                               load=load, cpu=cpu))

    def say(row: dict) -> None:
        rows.append(row)
        extra = {"admitted": f": {row.get('files')} files, {row.get('bytes', 0):,} bytes, "
                             f"{row.get('backfill_cpu_min', 0.0):,.2f} CPU-minutes of the backfill",
                 "refused": f": {row.get('why')}",
                 "owed": f": {row.get('step')}: {row.get('why')}"}.get(row["state"], "")
        _say(f"{row['stage']} {row['library']}: {row['state']}{extra}")

    pending: list[tuple[str, str, str]] = []
    for st in dict.fromkeys(stages):
        for name, ver, bad in _side_libraries(side, st):
            row = {"stage": st, "library": f"{name}-{ver}"}
            step = f"domains-{name}-{ver}"
            if bad is not None:
                say({**row, "state": "refused", "why": bad})
            elif _in_root(root, st, name, ver):
                say({**row, "state": "in_root"})
            elif not _done(side, st, step):
                say({**row, "state": "incomplete"})
            else:
                pending.append((st, name, ver))
    held = _mixed_versions(root, list(dict.fromkeys(stages)), pending)
    for why in held.values():
        _say(why)  # one line per version held back; not a refusal
    for c in [c for c in pending if (c[1], c[2]) in held]:
        pending.remove(c)
        rows.append({"stage": c[0], "library": f"{c[1]}-{c[2]}", "state": "held", "why": held[(c[1], c[2])]})
    while pending:
        progressed = False
        for c in list(pending):
            st, name, ver = c
            step = f"domains-{name}-{ver}"
            row = {"stage": st, "library": f"{name}-{ver}"}
            deps = [d for d in dict.fromkeys(_side_deps(side, st, name, ver)) if d != st]
            if any((d, name, ver) in pending for d in deps):
                continue  # its source in the backfill root is admitted first
            pending.remove(c)
            progressed = True
            missing = [d for d in deps if not _in_root(root, d, name, ver)]
            if missing:
                say({**row, "state": "refused", "why": (
                    f"its plan copies the rows of stage {', '.join(missing)} from the backfill root, and the data root "
                    f"holds no scan of {', '.join(missing)} with {name}-{ver} (not among the stages admitted, "
                    "incomplete or refused)")})
                continue
            if (root / "STOP").exists():
                _say(f"{root / 'STOP'} exists; stopping before {st}.{step}")
                return runstep.EXIT_STOP, rows
            cmd = [sys.executable, "-m", *ADMIT_ARGV, "--root", str(root), "--side", str(side), "--stage", st,
                   "--library", name, "--library-version", ver, "--refdb", str(refdb)]
            code = runner(prof, root, st, step, cmd, threads=1)
            if code == runstep.EXIT_STOP:
                return runstep.EXIT_STOP, rows
            if code != 0:
                note = _staging_of(prof, st, step) / REFUSED_NOTE
                why = note.read_text().strip() if note.is_file() else ""
                say({**row, "state": "refused", "why": why or f"its run-step exited {code}"})
                continue
            rec = json.loads((root / "runs" / f"stage={st}" / f"{step}.json").read_text())
            say({**row, "state": "admitted", "files": len(rec["outputs"]),
                 "bytes": sum(int(o["bytes"]) for o in rec["outputs"]),
                 "backfill_cpu_min": round(_backfill_cpu(side, st, step), 6)})
        if not progressed:  # sources that wait on each other: no plan can name a later stage's scan, so never
            for st, name, ver in pending:
                say({"stage": st, "library": f"{name}-{ver}", "state": "refused",
                     "why": "its copy sources in the backfill root wait on each other"})
            pending = []
    for st in dict.fromkeys(stages):  # card B-86h: recorded as owed, never run here (module docstring)
        for ver, step in near_cas_owed(root, st):
            lib = f"{crispr.CAS_LIBRARY}-{ver}"
            say({"stage": st, "library": lib, "state": "owed", "step": step, "why": OWED_WHY.format(lib=lib)})
    return (1 if any(r["state"] == "refused" for r in rows) else 0), rows


def write_tsv(path: Path, release: str, rows: list[dict]) -> None:
    """`--tsv`: the admitted stage-libraries of `rows` as `TSV_HEAD` rows of `release`, after the rows of the same
    release an earlier call wrote (a first launch run again admits nothing new, and keeps what it admitted)."""
    path = Path(path)
    new = [r for r in rows if r["state"] == "admitted"]
    mine = {(r["stage"], r["library"]) for r in new}
    keep: list[list[str]] = []
    if path.is_file():
        lines = path.read_text().splitlines()
        if lines and tuple(lines[0].split("\t")) == TSV_HEAD:
            keep = [x for x in (ln.split("\t") for ln in lines[1:] if ln.strip())
                    if x[0] == release and (x[1], x[2]) not in mine]
    out = [list(TSV_HEAD), *keep, *[[release, r["stage"], r["library"], str(r["files"]), str(r["bytes"]),
                                     f"{r['backfill_cpu_min']:.6f}"] for r in new]]
    tmp = path.with_name(f".{path.name}.tmp")
    tmp.write_text("".join("\t".join(x) + "\n" for x in out))
    os.replace(tmp, path)


def _listed(rec: dict, rel: str, where: str) -> dict:
    hit = [o for o in rec.get("outputs", []) if o.get("path") == rel]
    if len(hit) != 1 or "sha256" not in hit[0]:
        raise ValueError(f"{where} does not list {rel} once with its sha256")
    return hit[0]


def _small(side: Path, rec: dict, rel: str, where: str) -> bytes:
    """A small file of the backfill root (a plan or a shard record), checked against its run record's entry."""
    o = _listed(rec, rel, where)
    raw = (Path(side) / rel).read_bytes()
    if len(raw) != int(o["bytes"]) or hashlib.sha256(raw).hexdigest() != o["sha256"]:
        raise ValueError(f"{Path(side) / rel}: its bytes or sha256 differ from {where}")
    return raw


def admit_one(root: Path, side: Path, stage: str, name: str, version: str, refdb: Path, out: Path) -> dict:
    """The command of one admission run-step (`python -m biobox.backfill admit`): check the stage's scan with the
    library in the backfill root and copy its plan, shard records, domain files and ledger into `out` (its
    `$BIOBOX_STAGING`) at their root-relative paths (module docstring, "Admission"). Writes nothing else; a refusal
    is a ValueError (or FileNotFoundError, FileExistsError) naming what failed."""
    root, side, out = Path(root), Path(side), Path(out)
    domains.check_side(root, out, side)
    lib_dir, step = domains._names(stage, name, version)
    led_dir, scan = f"ledger/stage={stage}/step={step}", domains.scan_dir(stage, name, version)
    if _in_root(root, stage, name, version):
        raise FileExistsError(f"the data root {root} holds {step} of stage {stage} already (a record or a file)")
    runs = side / "runs" / f"stage={stage}"

    def record(sub: str) -> tuple[dict, str]:
        p = runs / f"{sub}.json"
        if not p.is_file() or (runs / f"{sub}.publishing.json").exists():
            raise FileNotFoundError(f"{p}: no complete run record in the backfill root")
        return json.loads(p.read_text()), f"its run record {p}"

    merge_rec, merge_where = record(step)
    plan_rec, plan_where = record(f"{step}.plan")
    plan_rel = f"{scan}/plan.json"
    plan_raw = _small(side, plan_rec, plan_rel, plan_where)
    p = json.loads(plan_raw)
    if (p.get("stage"), p.get("library"), p.get("library_version")) != (stage, name, version):
        raise ValueError(f"{side / plan_rel}: a plan of another stage or library")
    digest = hashlib.sha256(plan_raw).hexdigest()
    smalls = [(plan_rel, plan_raw)]
    for k in range(len(p["shards"])):
        rec, where = record(f"{step}.shard-{k:05d}")
        rel = f"{scan}/shard-{k:05d}.json"
        raw = _small(side, rec, rel, where)
        doc = json.loads(raw)
        if doc.get("plan_sha256") != digest or doc.get("shard") != k:
            raise ValueError(f"{side / rel}: the record of another plan or shard than {side / plan_rel}")
        smalls.append((rel, raw))
    big = merge_rec.get("outputs") or []
    stray = [o["path"] for o in big if not o["path"].startswith((lib_dir + "/", led_dir + "/"))]
    if stray or not any(o["path"].startswith(lib_dir + "/") for o in big) or \
            not any(o["path"].startswith(led_dir + "/") for o in big):
        raise ValueError(f"{merge_where} lists files other than the stage's domain files and ledger of {step}, or "
                         f"lacks one of them: {stray or [o['path'] for o in big]}")
    domains._checked(root, p["files"], f"the shard plan {side / plan_rel} (protein_seq of stage {stage})")
    if "owned" in p:
        domains._check_owned(root, p["owned"], f"the shard plan {side / plan_rel}")
    want = _refdb_sha(refdb, name, version)
    if p.get("hmm_sha256") != want:
        raise ValueError(f"the plan's hmm_sha256 {p.get('hmm_sha256')} is not the sha256 {want} that {refdb} "
                         f"(refdb.yaml) gives {name} {version}")
    for s in (p.get("copy") or {}).get("sources", []):
        what = f"the shard plan's copy source {domains._src_id(s)}"
        domains._checked(root, s.get("files", []), f"{what} (its domain files, in the data root)")
        domains._checked(root, s.get("protein_files", []), f"{what} (its protein_seq)")
        domains._checked(root, s.get("coverage_files", []), f"{what} (its round_coverage)")
    for rel, raw in smalls:
        dst = out / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_bytes(raw)
    for o in big:
        dst = out / o["path"]
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(side / o["path"], dst)
        if dst.stat().st_size != int(o["bytes"]) or ids.sha256_file(dst).hex() != o.get("sha256"):
            raise ValueError(f"{side / o['path']}: its bytes or sha256 differ from {merge_where}")
    return {"stage": stage, "library": f"{name}-{version}", "files": len(smalls) + len(big),
            "bytes": sum(len(r) for _, r in smalls) + sum(int(o["bytes"]) for o in big)}


def main(argv: list[str] | None = None) -> int:
    """`python -m biobox.backfill admit --root D --side B --stage S --library L --library-version V --refdb F`: one
    admission's command under run-step (`admit_one`, into `$BIOBOX_STAGING`). Prints one JSON line; on a refusal
    exits 2, with the reason on stderr and in `<staging>/refused.txt` (for `admit`'s row)."""
    ap = argparse.ArgumentParser(prog="python -m biobox.backfill")
    ap.add_argument("action", choices=["admit"])
    for k in ("--root", "--side", "--stage", "--library", "--library-version", "--refdb"):
        ap.add_argument(k, required=True)
    a = ap.parse_args(argv)
    staging = os.environ.get("BIOBOX_STAGING")
    if not staging:
        print("backfill admit: refused: runs under run-step only ($BIOBOX_STAGING is not set)", file=sys.stderr)
        return runstep.EXIT_REFUSED
    try:
        res = admit_one(Path(a.root), Path(a.side), a.stage, a.library, a.library_version, Path(a.refdb),
                        Path(staging))
    except (ValueError, FileNotFoundError, FileExistsError, KeyError) as e:
        print(f"backfill admit: refused: {e}", file=sys.stderr)
        try:
            (Path(staging) / REFUSED_NOTE).write_text(f"{e}\n")
        except OSError:
            pass
        return runstep.EXIT_REFUSED
    print(json.dumps(res, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
