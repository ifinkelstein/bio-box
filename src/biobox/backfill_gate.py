#!/usr/bin/env python3
"""The idle-capacity backfill's controller (cards B-86b, B-86g; DEC-109 (4); planning/design/B-86_idle_backfill.md
§2.2, §2.4, §5): the gate that keeps the backfill off the build's cores.

    python3 -I src/biobox/backfill_gate.py control --slice S --mem-max M --root D [--side B] [--dry-run] [--cores N]
        [--shard-threads T] [--margin M] [--poll-s S] [--hold-s H] [--placement] [--jsonl F] [--max-polls K]

It runs on the host, not in the image (card B-86g): it calls `systemctl --user`, which the image lacks, so it uses the
standard library alone and runs under the host's `python3 -I`, as `scripts/oci/oci_metrics.py` does. It reads no
profile: the runbook (card B-86f) passes the profile's `backfill_slice` as `--slice`, its `backfill_mem_max` as
`--mem-max`, the data root as `--root` and the backfill root (`backfill_root`, else `<tmp>/backfill/root`) as
`--side`. The few run-step helpers it needs (`in_backfill_slice`, `size_bytes`, `_cgroup_of`, `log`, the proc and
cgroup roots, the exit codes) are copies of `biobox.runstep`'s, held equal by tests/r1/test_b86g_backfill_gate.py.
`biobox.backfill` re-exports its names.

A weight does not keep the backfill off the build (design §1: `CPUWeight=idle` on the step's cores left a 16-thread
step at `1.272x`, a thread on the other hardware thread of its cores at `1.36x`, both *measured* on wilkcomp02,
2026-12-08); other cores do (`1.028x`). So:

- At its start it sets the slice `CPUWeight=idle`, `MemoryMax=<--mem-max>`, `MemorySwapMax=0`
  (`systemctl --user set-property --runtime`) and starts it, so the slice's cgroup lives between backfill units.
- Every `POLL_S` it reads the build's CPU `b` from the cgroup tree: the change of `usage_usec` in the account's
  `cpu.stat` (`/user.slice/user-<uid>.slice`: the user manager's units and the ssh session scopes beside it, the
  whole account as run-step counts it; card B-86g) less the slice's, over the poll. A poll where the slice appeared
  or vanished between the two reads, or either counter fell or is unreadable, is no reading.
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
- It refuses (2) without a slice (the pod's profile names none, DEC-109 (5)) or with a `--mem-max` that is not a
  systemd size, when it runs inside the slice itself (it would freeze itself), and, live, without `systemctl` on its
  PATH. It must run on the host where `systemctl --user` reaches the account's manager.
The numbers `POLL_S`, `MARGIN_CORES`, `HOLD_S` and `MEM_HEADROOM_BYTES` are the design's *estimates* (§9 item 6).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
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

# ---- copies of run-step's (biobox.runstep; card B-86g amendment (3); tests/r1/test_b86g_backfill_gate.py) ----------

EXIT_STOP = 75  # EX_TEMPFAIL (data_layer_and_tests.md §5, STOP file)
EXIT_REFUSED = 2
PROC_ROOT = Path("/proc")
CGROUP_ROOT = Path("/sys/fs/cgroup")  # the cgroup v2 mount
_SIZE = re.compile(r"(\d+)([KMGTPE]?)")  # systemd's MemoryMax= byte syntax (suffixes are powers of 1024)
DEFAULT_SHARD_THREADS = 4  # biobox.stage.DEFAULT_SCAN_CPUS: one domain-scan shard's threads


def _cgroup_of(proc: Path, pid: int) -> str | None:
    """The cgroup v2 path of `pid` (the `0::` line of /proc/<pid>/cgroup), or None."""
    try:
        for ln in Path(proc, str(pid), "cgroup").read_text().splitlines():
            if ln.startswith("0::"):
                return ln[3:]
    except OSError:
        pass
    return None


def in_backfill_slice(cgroup: str | None, uid: int, backfill_slice: str | None) -> bool:
    """Card B-86a: whether a cgroup path lies in a unit of the account's backfill slice, exactly
    `/user.slice/user-<uid>.slice/user@<uid>.service/<backfill_slice>/<unit>[/...]` with `<unit>` not itself a
    slice. A slice of the same name anywhere else (another manager, `app.slice`, the system), a slice nested in the
    backfill's, the slice's own cgroup, or a unit merely named like it is not in it. Never true without a slice."""
    if backfill_slice is None or cgroup is None:
        return False
    prefix = f"/user.slice/user-{uid}.slice/user@{uid}.service/{backfill_slice}/"
    if not cgroup.startswith(prefix):
        return False
    unit = cgroup[len(prefix):].split("/", 1)[0]
    return unit != "" and not unit.endswith(".slice")


def size_bytes(spec: str | None) -> int | None:
    """Bytes of a systemd `MemoryMax=` value (`200G`, `512M`, `4000000000`), or None for anything
    else (None, `infinity`, a percentage)."""
    m = _SIZE.fullmatch(spec.strip()) if spec else None
    if m is None:
        return None
    return int(m.group(1)) * 1024 ** " KMGTPE".index(m.group(2) or " ")


def log(who: str, msg: str) -> None:
    """One line to stderr after a timestamp (local time with its UTC offset, to the second), flushed at once."""
    stamp = datetime.now().astimezone().isoformat(timespec="seconds")
    print(f"{stamp} {who}: {msg}", file=sys.stderr, flush=True)


# ---- the controller (card B-86b; module docstring) -------------------------------------------------------------------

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
    shard_threads: int = DEFAULT_SHARD_THREADS
    margin: int = MARGIN_CORES
    poll_s: float = POLL_S
    hold_s: float = HOLD_S
    mem_headroom: int = MEM_HEADROOM_BYTES
    dry_run: bool = False
    placement: bool = False


def _ctl_say(msg: str) -> None:
    log("backfill-control", msg)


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


def mem_available(proc_root: str | Path = PROC_ROOT) -> int | None:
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
                 cg_root: str | Path = CGROUP_ROOT, proc_root: str | Path = PROC_ROOT,
                 sys_root: str | Path = SYS_ROOT, clock: Callable[[], float] = time.monotonic,
                 systemctl: Callable[[list[str]], int] = _systemctl, say: Callable[[str], None] = _ctl_say,
                 jsonl: Path | None = None):
        self.gate = gate
        self.uid = os.getuid() if uid is None else uid
        self.pid = os.getpid() if pid is None else pid
        self.stops = tuple(Path(x) for x in stops)
        self.proc = Path(proc_root)
        self.account = Path(cg_root) / f"user.slice/user-{self.uid}.slice"  # the whole account (B-86g)
        self.slice_dir = self.account / f"user@{self.uid}.service" / gate.slice
        self.clock, self.systemctl, self.say, self.jsonl = clock, systemctl, say, jsonl
        self.topo = topology(sys_root) if gate.placement else {}
        self.mem_floor = (size_bytes(gate.mem_max) or 0) + gate.mem_headroom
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
            inside = in_backfill_slice(_cgroup_of(self.proc, pid), self.uid, self.gate.slice)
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
                    return EXIT_STOP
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


def control(slice_name: str | None, mem_max: str | None, root: Path, side: Path | None = None, *,
            dry_run: bool = False, cores: int | None = None, shard_threads: int = DEFAULT_SHARD_THREADS,
            margin: int = MARGIN_CORES, poll_s: float = POLL_S, hold_s: float = HOLD_S, placement: bool = False,
            jsonl: Path | None = None, max_polls: int | None = None, uid: int | None = None, pid: int | None = None,
            cg_root: str | Path = CGROUP_ROOT, proc_root: str | Path = PROC_ROOT, sys_root: str | Path = SYS_ROOT,
            clock: Callable[[], float] = time.monotonic, sleep: Callable[[float], None] = time.sleep,
            systemctl: Callable[[list[str]], int] = _systemctl, which: Callable[[str], str | None] = shutil.which,
            say: Callable[[str], None] = _ctl_say) -> int:
    """`backfill_gate.py control` (module docstring): the slice (the profile's `backfill_slice`), its `MemoryMax`
    (`backfill_mem_max`), the data root and the backfill root, whose `STOP` files it obeys. 2 refused, 75 after STOP,
    1 when the slice's properties could not be set, 0 after `max_polls`."""
    uid = os.getuid() if uid is None else uid
    pid = os.getpid() if pid is None else pid
    why = None
    if not slice_name:
        why = "no --slice (the profile's backfill_slice): no backfill on this host (DEC-109 (5))"
    elif size_bytes(mem_max) is None:
        why = f"--mem-max (the profile's backfill_mem_max) {mem_max!r} is not a systemd MemoryMax= size"
    elif in_backfill_slice(_cgroup_of(Path(proc_root), pid), uid, slice_name):
        why = (f"this process runs in the slice {slice_name} it controls and would freeze itself; start it in a unit "
               f"of its own (systemd-run --user --unit=biobox-bf-control ...)")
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
        return EXIT_REFUSED
    gate = Gate(slice=slice_name, mem_max=mem_max, cores=cores, shard_threads=shard_threads, margin=margin,
                poll_s=poll_s, hold_s=hold_s, dry_run=dry_run, placement=placement)
    stops = (Path(root),) if side is None else (Path(root), Path(side))
    ctl = Controller(gate, uid=uid, pid=pid, stops=stops, cg_root=cg_root, proc_root=proc_root, sys_root=sys_root,
                     clock=clock, systemctl=systemctl, say=say, jsonl=jsonl)
    if not ctl.start():
        return 1
    return ctl.run(sleep=sleep, max_polls=max_polls)


def _exit_on(signum: int, frame) -> None:
    raise SystemExit(128 + signum)


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="backfill_gate.py", description="the backfill controller (B-86b, B-86g)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("control", help="gate the backfill slice to whole idle cores (module docstring)")
    c.add_argument("--slice", required=True, help="the backfill slice (the profile's backfill_slice)")
    c.add_argument("--mem-max", required=True, help="the slice's MemoryMax (the profile's backfill_mem_max)")
    c.add_argument("--root", required=True, help="the data root (its STOP is obeyed)")
    c.add_argument("--side", help="the backfill root (the profile's backfill_root, else <tmp>/backfill/root; its "
                                  "STOP is obeyed)")
    c.add_argument("--dry-run", action="store_true", help="decide and log only; run no systemctl")
    c.add_argument("--cores", type=int, help="physical cores (default: the sysfs topology)")
    c.add_argument("--shard-threads", type=int, default=DEFAULT_SHARD_THREADS, help="one shard's threads")
    c.add_argument("--margin", type=int, default=MARGIN_CORES)
    c.add_argument("--poll-s", type=float, default=POLL_S)
    c.add_argument("--hold-s", type=float, default=HOLD_S)
    c.add_argument("--placement", action="store_true", help="count build threads on backfill cores each poll")
    c.add_argument("--jsonl", type=Path, help="one line per poll")
    c.add_argument("--max-polls", type=int, help="exit (0) after this many polls")
    a = ap.parse_args(argv)
    for s in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
        signal.signal(s, _exit_on)
    return control(a.slice, a.mem_max, Path(a.root), Path(a.side) if a.side else None, dry_run=a.dry_run,
                   cores=a.cores, shard_threads=a.shard_threads, margin=a.margin, poll_s=a.poll_s, hold_s=a.hold_s,
                   placement=a.placement, jsonl=a.jsonl, max_polls=a.max_polls)


if __name__ == "__main__":
    sys.exit(main())
