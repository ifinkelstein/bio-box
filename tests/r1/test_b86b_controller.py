"""B-86b: the backfill controller gives the backfill whole idle cores and freezes its slice (DEC-109 (4); ring R1).

`planning/design/B-86_idle_backfill.md` §2.2 and §2.4. Every `POLL_S` the controller reads the build's CPU (the
account's `cpu.stat` less the backfill slice's), sizes the slice to `cores - ceil(build) - margin` free cores
(`CPUQuota`), freezes it when fewer than one shard's threads are free, when the build rose by more than `margin` since
the last poll, while an `mmseqs prefilter` or `linclust` of the account runs, or while `MemAvailable` is under the
slice's `MemoryMax` plus 16 GiB, and thaws it when every hold has been clear for `HOLD_S`. A dry run only logs.

Every host fact is a fake: a cgroup v2 tree, a `/proc`, a sysfs CPU topology (two sockets of 18 cores with two
hardware threads each, as on OCI's `BM.Optimized3.36`), a clock and a `systemctl --user` that acts on the fake tree.
No test reads the real host or runs systemd.
"""

from __future__ import annotations

import dataclasses
import json
from pathlib import Path

import pytest

from biobox import backfill_gate as backfill  # B-86g: the controller moved, stdlib-only
from biobox import profile, runstep

pytestmark = pytest.mark.covers("B-86b")

REPO = Path(__file__).resolve().parents[2]
ME = 601287
OTHER = 600795
SLICE = "biobox_backfill.slice"
MGR = f"/user.slice/user-{ME}.slice/user@{ME}.service"
BUILD_UNIT = f"{MGR}/app.slice/biobox-GRARE1.service"
BF_UNIT = f"{MGR}/{SLICE}/biobox-bf-1.service"
CTL_UNIT = f"{MGR}/app.slice/biobox-bf-control.service"
CTL_PID = 4000
GIB = 1024 ** 3


class Host:
    """A fake host: cgroup tree, /proc and sysfs under `tmp`, a clock (`t`), and `systemctl --user` (`systemctl`).
    The build uses `build` CPUs; the backfill uses `backfill` CPUs while its slice is active and thawed."""

    def __init__(self, tmp: Path, *, online: str = "0-71"):
        self.cg, self.proc, self.sys = tmp / "cgroup", tmp / "proc", tmp / "sys"
        self.t = 1000.0
        self.build, self.backfill = 1.0, 8.0
        self.acc_usec, self.slice_usec = 5_000_000_000, 700_000_000
        self.frozen, self.cpu_max, self.populated, self.active = False, "max 100000", True, True
        self.mem_available = 300 * GIB
        self.calls: list[list[str]] = []
        self.props: dict[str, str] = {}
        cpu = self.sys / "devices" / "system" / "cpu"
        cpu.mkdir(parents=True)
        (cpu / "online").write_text(online + "\n")
        for c in range(72):  # two packages of 18 cores; cpu c and c + 36 are one core's two hardware threads
            t = cpu / f"cpu{c}" / "topology"
            t.mkdir(parents=True)
            (t / "physical_package_id").write_text(f"{(c % 36) // 18}\n")
            (t / "core_id").write_text(f"{(c % 36) % 18}\n")
        self.proc.mkdir()
        self.add(CTL_PID, ME, CTL_UNIT, ["python", "-m", "biobox.backfill", "control"], [("R", 5)])
        self.write()

    @property
    def account(self) -> Path:  # B-86g: the whole user-<uid>.slice, not the manager alone
        return self.cg / f"user.slice/user-{ME}.slice"

    @property
    def slice_dir(self) -> Path:
        return self.cg / MGR.lstrip("/") / SLICE

    def write(self) -> None:
        self.account.mkdir(parents=True, exist_ok=True)
        (self.account / "cpu.stat").write_text(f"usage_usec {self.acc_usec}\nuser_usec 1\nsystem_usec 1\n")
        if self.active:
            self.slice_dir.mkdir(parents=True, exist_ok=True)
            (self.slice_dir / "cpu.stat").write_text(f"usage_usec {self.slice_usec}\nuser_usec 1\n")
            (self.slice_dir / "cgroup.events").write_text(
                f"populated {int(self.populated)}\nfrozen {int(self.frozen)}\n")
            (self.slice_dir / "cpu.max").write_text(self.cpu_max + "\n")
        elif self.slice_dir.exists():
            for f in self.slice_dir.iterdir():
                f.unlink()
            self.slice_dir.rmdir()
        (self.proc / "meminfo").write_text(f"MemTotal:       527000000 kB\nMemFree:        1000 kB\n"
                                           f"MemAvailable:   {self.mem_available // 1024} kB\n")

    def advance(self, dt: float) -> None:
        bf = self.backfill if self.active and not self.frozen else 0.0
        self.acc_usec += round((self.build + bf) * dt * 1e6)
        self.slice_usec += round(bf * dt * 1e6) if self.active else 0
        self.t += dt
        self.write()

    def clock(self) -> float:
        return self.t

    def systemctl(self, args: list[str]) -> int:
        self.calls.append(list(args))
        verb = args[0]
        if verb == "freeze":
            self.frozen = True
        elif verb == "thaw":
            self.frozen = False
        elif verb == "set-property":
            for kv in args[3:]:
                k, _, v = kv.partition("=")
                self.props[k] = v
                if k == "CPUQuota":
                    self.cpu_max = f"{int(v.rstrip('%')) * 1000} 100000"
        self.write()
        return 0

    def add(self, pid: int, uid: int, cgroup: str, argv: list[str], threads: list[tuple[str, int]] = ()) -> None:
        d = self.proc / str(pid)
        d.mkdir()
        (d / "status").write_text(f"Name:\tx\nPid:\t{pid}\nUid:\t{uid}\t{uid}\t{uid}\t{uid}\n")
        (d / "cgroup").write_text(f"0::{cgroup}\n")
        (d / "cmdline").write_bytes(b"\0".join(a.encode() for a in argv) + b"\0")
        for i, (state, cpu) in enumerate(threads):
            t = d / "task" / str(pid + i)
            t.mkdir(parents=True)
            # fields 3 (state) to 39 (processor) of proc(5)
            rest = [state] + ["0"] * 35 + [str(cpu), "0", "0"]
            (t / "stat").write_text(f"{pid + i} (a b) " + " ".join(rest) + "\n")

    def remove(self, pid: int) -> None:
        d = self.proc / str(pid)
        for p in sorted(d.rglob("*"), reverse=True):
            p.unlink() if p.is_file() else p.rmdir()
        d.rmdir()


def gate(**kw) -> backfill.Gate:
    base = {"slice": SLICE, "mem_max": "32G", "cores": 36, "shard_threads": 4}
    return backfill.Gate(**{**base, **kw})


def controller(host: Host, tmp: Path, *, logs: list[str] | None = None, **kw) -> backfill.Controller:
    logs = [] if logs is None else logs
    return backfill.Controller(gate(**kw), uid=ME, pid=CTL_PID, stops=(tmp / "root", tmp / "side"), cg_root=host.cg,
                               proc_root=host.proc, sys_root=host.sys, clock=host.clock, systemctl=host.systemctl,
                               say=logs.append)


def polls(ctl: backfill.Controller, host: Host, n: int = 1) -> list[dict]:
    out = []
    for _ in range(n):
        host.advance(backfill.POLL_S)
        out.append(ctl.poll())
    return out


def thawed(tmp_path: Path, **kw) -> tuple[Host, backfill.Controller, list[str]]:
    """A host whose controller has thawed the slice: started, then clear for HOLD_S."""
    host, logs = Host(tmp_path), []
    ctl = controller(host, tmp_path, logs=logs, **kw)
    ctl.start()
    for d in polls(ctl, host, 20):
        if not d["frozen"]:
            break
    assert not host.frozen
    return host, ctl, logs


def test_cores_are_physical_cores_from_the_topology(tmp_path):
    """`cores` counts (package, core) pairs of the online CPUs: 36 on 72 hardware threads; core ids alone (18) would
    halve it; offline CPUs do not count."""
    host = Host(tmp_path)
    topo = backfill.topology(host.sys)
    assert len(topo) == 72
    assert len(set(topo.values())) == 36
    assert topo[3] == topo[39] and topo[3] != topo[21]
    other = Host(tmp_path / "b", online="0-8,36-44")
    assert len(set(backfill.topology(other.sys).values())) == 9


def test_starts_frozen_sets_the_slice_and_thaws_after_the_hold(tmp_path):
    """At its start the controller starts the slice and sets `CPUWeight=idle`, `MemoryMax` and `MemorySwapMax=0`
    (design §2.1); the slice stays frozen until every hold has been clear for `HOLD_S`, then gets
    `CPUQuota = free x 100%` before it is thawed. The build's use is the account's less the slice's."""
    host, logs = Host(tmp_path), []
    ctl = controller(host, tmp_path, logs=logs)
    ctl.start()
    assert host.calls[0] == ["set-property", "--runtime", SLICE, "CPUWeight=idle", "MemoryMax=32G",
                             "MemorySwapMax=0"]
    assert host.calls[1] == ["start", SLICE]
    first = polls(ctl, host)[0]
    assert first["frozen"] and host.frozen and host.calls[2] == ["freeze", SLICE]
    assert first["build_cpus"] == pytest.approx(1.0) and first["free_cores"] == 33  # 36 - 1 - 2
    clear_at = first["t"]
    ds = polls(ctl, host, 16)
    for d in ds:
        assert d["frozen"] == (d["t"] - clear_at < backfill.HOLD_S), d
    t_thaw = next(d["t"] for d in ds if not d["frozen"])
    assert t_thaw - clear_at == pytest.approx(backfill.HOLD_S)
    assert host.calls[3:5] == [["set-property", "--runtime", SLICE, "CPUQuota=3300%"], ["thaw", SLICE]]
    assert not host.frozen
    after = polls(ctl, host, 3)
    assert all(d["build_cpus"] == pytest.approx(1.0) and not d["frozen"] for d in after)  # the slice's 8 left out
    assert len(host.calls) == 5  # nothing more while nothing changes
    assert any("thaw" in x and "CPUQuota=3300%" in x for x in logs)


def test_a_wide_step_freezes_within_one_poll_and_the_thaw_waits_for_the_hold(tmp_path):
    """A step taking 40 CPUs leaves no core free: the next poll freezes the slice (design §2.2). When the build
    falls back to 3 CPUs the slice stays frozen until that has held for `HOLD_S`."""
    host, ctl, _ = thawed(tmp_path)
    host.build = 40.0
    d = polls(ctl, host)[0]
    assert d["frozen"] and host.frozen and host.calls[-1] == ["freeze", SLICE]
    assert d["build_cpus"] == pytest.approx(40.0) and d["free_cores"] == -6
    assert any(h.startswith("cores") for h in d["holds"]) and any(h.startswith("spike") for h in d["holds"])
    host.build = 3.0
    back = polls(ctl, host)[0]
    assert back["frozen"] and back["holds"] == []
    ds = polls(ctl, host, 16)
    t_thaw = next(x["t"] for x in ds if not x["frozen"])
    assert t_thaw - back["t"] == pytest.approx(backfill.HOLD_S)
    assert host.calls[-2:] == [["set-property", "--runtime", SLICE, "CPUQuota=3100%"], ["thaw", SLICE]]


def test_a_rise_above_the_margin_freezes_even_with_cores_free(tmp_path):
    """A wide step's first poll may catch only part of its ramp: a rise of more than `margin` CPUs since the last
    poll freezes at once although 28 cores are still free."""
    host, ctl, _ = thawed(tmp_path)
    host.build = 4.0  # a rise of 3 > margin 2
    d = polls(ctl, host)[0]
    assert d["frozen"] and host.frozen
    assert d["free_cores"] == 30 and [h.split(":")[0] for h in d["holds"]] == ["spike"]


def test_a_rise_within_the_margin_lowers_the_quota_at_once_and_raises_it_after_the_hold(tmp_path):
    """The quota is the fewest free cores of the last `HOLD_S`: lowered at the poll that sees fewer, raised only when
    more have held for `HOLD_S`; a rise of `margin` or less does not freeze."""
    host, ctl, _ = thawed(tmp_path)
    host.build = 3.0
    polls(ctl, host, 20)
    assert host.cpu_max == "3100000 100000"
    host.build = 5.0  # +2: not above the margin
    d = polls(ctl, host)[0]
    assert not d["frozen"] and d["quota_pct"] == 2900 and host.cpu_max == "2900000 100000"
    host.build = 1.0
    ds = polls(ctl, host, 16)
    assert all(not x["frozen"] for x in ds)
    assert [x["quota_pct"] for x in ds[:15]] == [2900] * 15  # the 29 of `d` is still in the window
    assert ds[15]["quota_pct"] == 3300 and host.cpu_max == "3300000 100000"


@pytest.mark.parametrize("uid, cgroup, argv, holds", [
    (ME, BUILD_UNIT, ["/opt/conda/bin/mmseqs", "prefilter", "q", "t", "pref", "--threads", "72"], True),
    (ME, BUILD_UNIT, ["mmseqs", "linclust", "db", "clu", "tmp"], True),
    (ME, BUILD_UNIT, ["mmseqs", "createdb", "in.fa", "db"], False),
    (OTHER, f"/user.slice/user-{OTHER}.slice/session-3.scope", ["mmseqs", "prefilter", "q", "t", "p"], False),
    (ME, BF_UNIT, ["mmseqs", "prefilter", "q", "t", "p"], False),
    (ME, BUILD_UNIT, ["python", "-c", "mmseqs prefilter"], False),
])
def test_the_clustering_prefilter_holds_the_backfill(tmp_path, uid, cgroup, argv, holds):
    """Design §2.4: while a process of the account outside the slice runs `mmseqs prefilter` or `mmseqs linclust`
    (its argv, from /proc/<pid>/cmdline), the slice is frozen whatever the CPU; when it ends the thaw waits
    `HOLD_S`. Another user's, the slice's own, another mmseqs module or the words elsewhere in an argv do not hold."""
    host, ctl, _ = thawed(tmp_path)
    host.add(9100, uid, cgroup, argv)
    d = polls(ctl, host)[0]
    assert d["frozen"] == holds and host.frozen == holds
    assert any(h.startswith("prefilter") and "9100" in h for h in d["holds"]) == holds
    if holds:
        host.remove(9100)
        ds = polls(ctl, host, 16)
        assert [x["frozen"] for x in ds].index(False) == 15  # clear at the first poll, thawed HOLD_S later


def test_low_memory_holds_the_backfill(tmp_path):
    """Design §2.4: `MemAvailable` under the slice's `MemoryMax` (32 GiB) plus 16 GiB freezes the slice."""
    host, ctl, _ = thawed(tmp_path)
    host.mem_available = 47 * GIB
    d = polls(ctl, host)[0]
    assert d["frozen"] and [h.split(":")[0] for h in d["holds"]] == ["memory"]
    host.mem_available = 49 * GIB
    ds = polls(ctl, host, 16)
    assert ds[0]["holds"] == [] and [x["frozen"] for x in ds].index(False) == 15


def test_dry_run_only_logs(tmp_path):
    """A dry run decides as a live one and says what it would do, but runs no systemctl."""
    live_host, dry_host, live_logs, dry_logs = Host(tmp_path / "a"), Host(tmp_path / "b"), [], []
    live = controller(live_host, tmp_path / "a", logs=live_logs)
    dry = controller(dry_host, tmp_path / "b", logs=dry_logs, dry_run=True)
    live.start()
    dry.start()
    seen = []
    for build in [1.0] * 17 + [40.0] + [2.0] * 3:
        live_host.build = dry_host.build = build
        a, b = polls(live, live_host)[0], polls(dry, dry_host)[0]
        assert (a["frozen"], a["quota_pct"], a["holds"]) == (b["frozen"], b["quota_pct"], b["holds"])
        seen.append(b["frozen"])
    assert True in seen and False in seen
    assert dry_host.calls == [] and live_host.calls
    assert any("would freeze" in x for x in dry_logs) and any("would thaw" in x for x in dry_logs)
    assert any("would set-property" in x and "CPUWeight=idle" in x for x in dry_logs)
    assert not any("would" in x for x in live_logs)


def test_a_missing_reading_holds_and_a_vanished_slice_is_not_a_spike(tmp_path):
    """Without the account's `cpu.stat` there is no reading: the slice is frozen. A slice that is removed between
    two reads (its usage gone from the subtraction) is no reading for that poll, not a build of 8 CPUs; while it is
    absent nothing is frozen or thawed, and when a backfill unit makes it again it is frozen until the hold ends."""
    host, ctl, _ = thawed(tmp_path)
    (host.account / "cpu.stat").unlink()
    host.t += backfill.POLL_S
    d = ctl.poll()
    assert d["frozen"] and d["build_cpus"] is None and d["holds"][0].startswith("no reading")
    host2, ctl2, _ = thawed(tmp_path / "b")
    n = len(host2.calls)
    host2.active = False
    d = polls(ctl2, host2)[0]
    assert d["build_cpus"] is None and d["holds"][0].startswith("no reading") and len(host2.calls) == n
    d = polls(ctl2, host2)[0]
    assert d["build_cpus"] == pytest.approx(1.0) and len(host2.calls) == n
    host2.active, host2.frozen, host2.cpu_max = True, False, "max 100000"
    d = polls(ctl2, host2)[0]
    assert d["frozen"] and host2.calls[-1] == ["freeze", SLICE]


def test_a_slice_thawed_behind_its_back_is_frozen_again(tmp_path):
    """The controller acts on the slice's state as the cgroup tree shows it, not on what it last did."""
    host, ctl, _ = thawed(tmp_path)
    host.build = 40.0
    polls(ctl, host)
    host.systemctl(["thaw", SLICE])
    host.build = 39.0
    polls(ctl, host)
    assert host.frozen and host.calls[-1] == ["freeze", SLICE]


def test_stop_keeps_the_gate_until_the_slice_is_empty(tmp_path):
    """Design §5: with `<root>/STOP` or `<side>/STOP` the controller goes on gating (a frozen shard ends when cores
    are free, sees STOP and exits) and exits with 75 once the slice holds no process."""
    host, ctl, logs = thawed(tmp_path)
    (tmp_path / "side").mkdir()
    (tmp_path / "side" / "STOP").write_text("")
    host.build = 40.0
    n = [0]

    def sleep(dt: float) -> None:
        n[0] += 1
        if n[0] == 5:
            host.build, host.populated = 1.0, False
        host.advance(dt)

    assert ctl.run(sleep=sleep, max_polls=50) == runstep.EXIT_STOP
    assert n[0] == 5 and host.frozen  # frozen at the first poll after the wide step; exits when empty
    assert any("STOP" in x for x in logs)


def test_an_interrupted_controller_leaves_the_slice_frozen(tmp_path):
    """On SIGTERM (SystemExit) or any error the controller freezes the slice if it holds processes, so the backfill
    never runs ungated; a dry run touches nothing."""
    host, ctl, _ = thawed(tmp_path)

    def sleep(dt: float) -> None:
        raise SystemExit(143)

    with pytest.raises(SystemExit):
        ctl.run(sleep=sleep)
    assert host.frozen and host.calls[-1] == ["freeze", SLICE]
    dry_host = Host(tmp_path / "b")
    dry = controller(dry_host, tmp_path / "b", dry_run=True)
    dry.start()
    with pytest.raises(SystemExit):
        dry.run(sleep=sleep)
    assert dry_host.calls == [] and not dry_host.frozen


def test_placement_counts_build_threads_on_backfill_cores(tmp_path):
    """The acceptance's placement count (design §2.2): running build threads on a core where a backfill thread runs
    (either hardware thread). Sleeping threads, other users' and the controller's own do not count."""
    host = Host(tmp_path)
    host.add(5000, ME, BUILD_UNIT, ["hmmsearch"], [("R", 0), ("R", 37), ("S", 38), ("R", 3), ("R", 10)])
    host.add(6000, ME, BF_UNIT, ["python"], [("R", 1), ("R", 39), ("S", 10)])
    host.add(7000, OTHER, f"/user.slice/user-{OTHER}.slice/session-3.scope", ["x"], [("R", 36)])
    ctl = controller(host, tmp_path, placement=True)
    ctl.start()
    d = polls(ctl, host)[0]
    assert d["placement"] == {"build_running": 4, "backfill_running": 2, "shared": 2}
    off = controller(host, tmp_path)
    off.start()
    assert polls(off, host)[0]["placement"] is None


def test_the_poll_log(tmp_path):
    """`jsonl`: one line per poll with the decision and the readings it came from."""
    host = Host(tmp_path)
    out = tmp_path / "control.jsonl"
    ctl = backfill.Controller(gate(), uid=ME, pid=CTL_PID, cg_root=host.cg, proc_root=host.proc, sys_root=host.sys,
                              clock=host.clock, systemctl=host.systemctl, say=lambda m: None, jsonl=out)
    ctl.start()
    polls(ctl, host, 3)
    rows = [json.loads(x) for x in out.read_text().splitlines()]
    assert len(rows) == 3 and all(r["frozen"] for r in rows)
    assert {"t", "build_cpus", "free_cores", "holds", "frozen", "quota_pct", "mem_available", "placement",
            "acted"} <= set(rows[0])


def oci(**kw) -> profile.Profile:
    return dataclasses.replace(profile.load(REPO / "profiles" / "oci_bm_opt3.yaml"), **kw)


def run_control(tmp_path: Path, prof: profile.Profile, host: Host, *, which=lambda x: "/usr/bin/" + x,
                pid: int = CTL_PID, logs: list[str] | None = None, **kw) -> int:
    logs = [] if logs is None else logs
    return backfill.control(prof.backfill_slice, prof.backfill_mem_max, tmp_path / "root", tmp_path / "side",  # B-86g
                            uid=ME, pid=pid, cg_root=host.cg,
                            proc_root=host.proc, sys_root=host.sys, clock=host.clock, sleep=host.advance,
                            systemctl=host.systemctl, which=which, say=logs.append, **kw)


def test_control_refuses_what_it_cannot_gate(tmp_path):
    """`control` refuses (2) without a backfill slice (the pod, DEC-109 (5)) or its `MemoryMax`, inside the slice
    (it would freeze itself), and live without `systemctl`; a dry run needs no `systemctl`. The cores are the
    topology's unless given."""
    host = Host(tmp_path)
    logs: list[str] = []
    assert run_control(tmp_path, oci(backfill_slice=None), host, logs=logs) == runstep.EXIT_REFUSED
    assert "backfill_slice" in logs[-1]
    assert run_control(tmp_path, oci(backfill_mem_max=None), host, logs=logs) == runstep.EXIT_REFUSED
    assert "backfill_mem_max" in logs[-1]
    host.add(4100, ME, f"{BF_UNIT}", ["python"])
    assert run_control(tmp_path, oci(), host, pid=4100, logs=logs) == runstep.EXIT_REFUSED
    assert "freeze itself" in logs[-1]
    assert run_control(tmp_path, oci(), host, which=lambda x: None, logs=logs) == runstep.EXIT_REFUSED
    assert "systemctl" in logs[-1]
    assert host.calls == []
    logs.clear()
    assert run_control(tmp_path, oci(), host, which=lambda x: None, dry_run=True, max_polls=2, logs=logs) == 0
    assert host.calls == [] and any("36 cores" in x for x in logs)
    assert run_control(tmp_path, oci(), host, cores=30, max_polls=1, logs=logs) == 0
    assert host.calls[-1] == ["freeze", SLICE] and any("30 cores" in x for x in logs)
