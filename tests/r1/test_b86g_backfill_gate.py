"""B-86g: the backfill controller runs on the host, in the standard library alone (DEC-109 (4); ring R1).

B-86b's controller called `systemctl --user` (absent in the image) from `biobox.backfill`, which imports duckdb and
pyarrow (absent from the host's `python3`), so only its dry run could run. B-86g moves it into
`src/biobox/backfill_gate.py`, run by the host's `python3 -I` with its settings as flags (no profile read), and reads
the build's CPU from the account's whole `user-<uid>.slice` (ssh session scopes included, as run-step counts the
account) less the backfill slice. The helpers it shares with run-step are copies; a test holds them equal.

Every host fact is a fake cgroup tree, /proc and clock; no test reads the real host or runs systemd.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

from biobox import backfill, backfill_gate, runstep
from biobox import stage as bs

pytestmark = pytest.mark.covers("B-86g")

GATE_PY = Path(backfill_gate.__file__).resolve()
ME = 601287
SLICE = "biobox_backfill.slice"
USER = f"user.slice/user-{ME}.slice"
MGR = f"{USER}/user@{ME}.service"

# Loads the file as a module of its own name (as `python3 -I backfill_gate.py` runs it, without the package) and
# prints every top-level module then imported that is not of the standard library.
_PROBE = """
import importlib.util, json, sys
spec = importlib.util.spec_from_file_location("backfill_gate", sys.argv[1])
mod = importlib.util.module_from_spec(spec)
sys.modules["backfill_gate"] = mod
spec.loader.exec_module(mod)
tops = {m.split(".")[0] for m in sys.modules}
print(json.dumps(sorted(t for t in tops if t not in sys.stdlib_module_names and t not in ("backfill_gate", "__main__"))))
"""


def test_imports_nothing_outside_the_standard_library():
    """Under `python -I -S` (no PYTHONPATH, no site-packages, not even the script's own directory) the module loads
    and its command line answers: it imports nothing of biobox, duckdb, pyarrow or yaml."""
    r = subprocess.run([sys.executable, "-I", "-S", "-c", _PROBE, str(GATE_PY)], capture_output=True, text=True,
                       cwd="/")
    assert r.returncode == 0, r.stderr
    assert json.loads(r.stdout) == []
    r = subprocess.run([sys.executable, "-I", "-S", str(GATE_PY), "control", "--help"], capture_output=True,
                       text=True, cwd="/")
    assert r.returncode == 0, r.stderr
    for flag in ("--slice", "--mem-max", "--root", "--side", "--dry-run", "--placement"):
        assert flag in r.stdout


def _stat(d: Path, usec: int) -> None:
    d.mkdir(parents=True, exist_ok=True)
    (d / "cpu.stat").write_text(f"usage_usec {usec}\nuser_usec 1\nsystem_usec 1\n")


def test_the_build_is_the_whole_user_slice_less_the_backfill_slice(tmp_path):
    """The build's CPU is the change of `usage_usec` in `user-<uid>.slice` (the user manager's units and the ssh
    session scopes beside it) less the backfill slice's: a build of 6 CPUs in the manager, a session scope using 3
    and a backfill of 8 read as 9, not as the manager's 6 (B-86b's reading)."""
    cg, proc = tmp_path / "cgroup", tmp_path / "proc"
    proc.mkdir()
    (proc / "meminfo").write_text("MemAvailable:   314572800 kB\n")
    t = [100.0]
    use = {"mgr": 4_000_000_000, "session": 900_000_000, "slice": 700_000_000}

    def write() -> None:
        _stat(cg / USER, use["mgr"] + use["session"])
        _stat(cg / MGR, use["mgr"])
        _stat(cg / USER / "session-7.scope", use["session"])
        _stat(cg / MGR / SLICE, use["slice"])
        (cg / MGR / SLICE / "cgroup.events").write_text("populated 1\nfrozen 0\n")
        (cg / MGR / SLICE / "cpu.max").write_text("max 100000\n")

    def advance(dt: float) -> None:
        use["mgr"] += round((6.0 + 8.0) * dt * 1e6)  # the build's units and the backfill slice, both in the manager
        use["session"] += round(3.0 * dt * 1e6)
        use["slice"] += round(8.0 * dt * 1e6)
        t[0] += dt
        write()

    write()
    gate = backfill_gate.Gate(slice=SLICE, mem_max="32G", cores=36, shard_threads=4, dry_run=True)
    ctl = backfill_gate.Controller(gate, uid=ME, pid=1, cg_root=cg, proc_root=proc, sys_root=tmp_path / "sys",
                                   clock=lambda: t[0], systemctl=lambda a: 0, say=lambda m: None)
    ctl.start()
    advance(backfill_gate.POLL_S)
    d = ctl.poll()
    assert d["build_cpus"] == pytest.approx(9.0)
    assert d["free_cores"] == 36 - 9 - backfill_gate.MARGIN_CORES
    advance(backfill_gate.POLL_S)
    (cg / USER / "cpu.stat").unlink()  # the manager's counter alone is no reading
    d = ctl.poll()
    assert d["build_cpus"] is None and d["holds"][0].startswith("no reading") and f"user-{ME}.slice" in d["holds"][0]


_CGROUPS = [
    None, "", "/", f"/{MGR}/{SLICE}/biobox-bf-1.service", f"/{MGR}/{SLICE}/biobox-bf-1.service/sub",
    f"/{MGR}/{SLICE}", f"/{MGR}/{SLICE}/", f"/{MGR}/{SLICE}/inner.slice/x.service", f"/{MGR}/app.slice/{SLICE}/u",
    f"/{MGR}/app.slice/biobox-GRARE1.service", f"/{USER}/session-3.scope", f"/system.slice/{SLICE}/u",
    f"/user.slice/user-1.slice/user@1.service/{SLICE}/u.service", f"/{MGR}/{SLICE}x/u.service",
]


@pytest.mark.parametrize("cgroup", _CGROUPS)
@pytest.mark.parametrize("uid, sl", [(ME, SLICE), (1, SLICE), (ME, None), (ME, "other.slice")])
def test_in_backfill_slice_is_runsteps(cgroup, uid, sl):
    assert backfill_gate.in_backfill_slice(cgroup, uid, sl) == runstep.in_backfill_slice(cgroup, uid, sl)


@pytest.mark.parametrize("spec", [None, "", "200G", "512M", "4000000000", "1K", "3E", "7P", "2T", " 32G ", "32g",
                                  "infinity", "50%", "12X", "G", "1.5G", "-1G", "0"])
def test_size_bytes_is_runsteps(spec):
    assert backfill_gate.size_bytes(spec) == runstep.size_bytes(spec)


def test_cgroup_of_is_runsteps(tmp_path):
    """The same fake /proc: a v2 line, v1 lines before it, no v2 line, an empty file, no file, no process."""
    files = {1: f"0::/{MGR}/{SLICE}/u.service\n", 2: "12:cpu:/x\n1:name=systemd:/y\n0::/init.scope\n",
             3: "12:cpu:/x\n", 4: "", 5: None}
    for pid, text in files.items():
        (tmp_path / str(pid)).mkdir()
        if text is not None:
            (tmp_path / str(pid) / "cgroup").write_text(text)
    for pid in [*files, 6]:
        assert backfill_gate._cgroup_of(tmp_path, pid) == runstep._cgroup_of(tmp_path, pid), pid


def test_constants_and_log_are_runsteps(capsys):
    """The proc and cgroup roots, the exit codes and one shard's default threads are run-step's and build-stage's;
    a log line has run-step's form (`<local time with offset> <who>: <msg>` on stderr)."""
    assert backfill_gate.PROC_ROOT == runstep.PROC_ROOT
    assert backfill_gate.CGROUP_ROOT == runstep.CGROUP_ROOT
    assert (backfill_gate.EXIT_STOP, backfill_gate.EXIT_REFUSED) == (runstep.EXIT_STOP, runstep.EXIT_REFUSED)
    assert backfill_gate.DEFAULT_SHARD_THREADS == bs.DEFAULT_SCAN_CPUS
    runstep.log("backfill-control", "a b: c")
    backfill_gate.log("backfill-control", "a b: c")
    out = capsys.readouterr()
    ours, theirs = out.err.splitlines()
    assert out.out == "" and ours.split(" ", 1)[1] == theirs.split(" ", 1)[1] == "backfill-control: a b: c"
    assert len(ours.split(" ", 1)[0]) == len(theirs.split(" ", 1)[0])


def test_backfill_reexports_the_controller():
    """`biobox.backfill` re-exports the controller; its own `main` is B-86d's admission alone."""
    for name in ("Gate", "Controller", "control", "topology", "mem_available", "POLL_S", "MARGIN_CORES", "HOLD_S",
                 "MEM_HEADROOM_BYTES"):
        assert getattr(backfill, name) is getattr(backfill_gate, name), name
    with pytest.raises(SystemExit):
        backfill.main(["control", "--root", "/x"])


def test_main_takes_the_settings_as_flags(tmp_path, monkeypatch):
    """`control --slice S --mem-max M --root D [--side B] ...`: no profile; every flag reaches `control`."""
    seen = {}

    def fake(*a, **kw):
        seen.update(args=a, kw=kw)
        return 0

    monkeypatch.setattr(backfill_gate, "control", fake)
    monkeypatch.setattr(backfill_gate.signal, "signal", lambda *a: None)
    assert backfill_gate.main(["control", "--slice", SLICE, "--mem-max", "32G", "--root", str(tmp_path / "r"),
                               "--side", str(tmp_path / "s"), "--dry-run", "--cores", "30", "--shard-threads", "8",
                               "--margin", "3", "--poll-s", "1.5", "--hold-s", "20", "--placement", "--jsonl",
                               str(tmp_path / "c.jsonl"), "--max-polls", "4"]) == 0
    assert seen["args"] == (SLICE, "32G", tmp_path / "r", tmp_path / "s")
    assert seen["kw"] == {"dry_run": True, "cores": 30, "shard_threads": 8, "margin": 3, "poll_s": 1.5,
                          "hold_s": 20.0, "placement": True, "jsonl": tmp_path / "c.jsonl", "max_polls": 4}
    seen.clear()
    assert backfill_gate.main(["control", "--slice", SLICE, "--mem-max", "32G", "--root", str(tmp_path / "r")]) == 0
    assert seen["args"] == (SLICE, "32G", tmp_path / "r", None)
    assert seen["kw"]["shard_threads"] == bs.DEFAULT_SCAN_CPUS and seen["kw"]["dry_run"] is False
    for missing in ("--slice", "--mem-max", "--root"):
        argv = ["control", "--slice", SLICE, "--mem-max", "32G", "--root", "/r"]
        i = argv.index(missing)
        with pytest.raises(SystemExit):
            backfill_gate.main(argv[:i] + argv[i + 2:])
