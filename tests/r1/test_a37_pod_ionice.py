"""Card A-37: idle-class I/O scheduling (`ionice -c 3` / `IOSchedulingClass=idle`) across pod launchers and drivers.

On `wilkcomp02`, `/dev/sdc` runs `[mq-deadline]`, which separates normal `best-effort` (`BE`) I/O from
`IOPRIO_CLASS_IDLE` (`ionice -c 3`). Without `ionice -c 3`, `nice -n 19` leaves `ioprio` at `none: prio 0`
(kernel-derived `BE/7`), sharing the `BE` queue with interactive users. Transient `.service` units
(`systemd-run --unit=...`) accept `-p IOSchedulingClass=idle`, whereas transient `.scope` units
(`systemd-run --scope`) reject `IOSchedulingClass=` and enter `idle` via `ionice -c 3`.
"""

from __future__ import annotations

import os
import platform
import re
import shutil
import subprocess
from pathlib import Path

import pytest

pytestmark = pytest.mark.covers("C-06", "C-07", "C-29")

REPO = Path(__file__).resolve().parents[2]
POD_RUN = REPO / "scripts" / "pod_run.sh"
POD_PYTEST = REPO / "scripts" / "pod_pytest.sh"
DETACHED_SUITE = REPO / "scripts" / "orchestrator" / "detached_suite.sh"
RELEASE_TRAIN = REPO / "scripts" / "stress" / "build_stage_pod" / "release_train.sh"
STAGE_DRIVER = REPO / "scripts" / "stress" / "build_stage_pod" / "stage_driver.sh"
EXAMPLE_LAUNCH = REPO / "examples" / "_shared" / "launch.sh"
RUNBOOK = REPO / "RUNBOOK.md"
AGENT_GUIDE = REPO / "AGENT_GUIDE.md"


def _write_exe(path: Path, body: str) -> Path:
    path.write_text(body)
    path.chmod(0o755)
    return path


def _pod_run_env(tmp_path: Path, *, with_ionice: bool) -> tuple[dict[str, str], Path, Path, Path]:
    bindir = tmp_path / ("bin_io" if with_ionice else "bin_no_io")
    bindir.mkdir()
    log = tmp_path / ("args_io.txt" if with_ionice else "args_no_io.txt")
    for tool in ("bash", "sh", "sed", "mkdir", "dirname", "cat", "printf"):
        real = shutil.which(tool)
        if real:
            (bindir / tool).symlink_to(real)
    _write_exe(bindir / "sha256sum", "#!/bin/sh\necho '0000000000000000000000000000000000000000000000000000000000000000  img'\n")
    _write_exe(bindir / "singularity", "#!/bin/sh\nexit 0\n")
    _write_exe(bindir / "nice", "#!/bin/sh\nexit 0\n")
    _write_exe(bindir / "systemd-run", f'#!/bin/sh\nprintf "%s\\n" "$@" > "{log}"\nexit 0\n')
    if with_ionice:
        _write_exe(bindir / "ionice", "#!/bin/sh\nexit 0\n")

    prof = tmp_path / "profile.yaml"
    prof.write_text(f"mem_scope: 16G\nmax_threads_night: 4\nnice_monolithic: 19\ntmp: {tmp_path / 'tmp'}\n")
    sif = tmp_path / "fake.sif"
    sif.write_bytes(b"sif")
    env = {"PATH": str(bindir), "HOME": str(tmp_path)}
    return env, prof, sif, log


def test_a37_pod_run_sets_idle_io_class_and_falls_back_without_ionice(tmp_path: Path) -> None:
    env_io, prof, sif, log_io = _pod_run_env(tmp_path, with_ionice=True)
    res_io = subprocess.run(
        [shutil.which("bash") or "/bin/bash", str(POD_RUN), "--profile", str(prof), "--image", str(sif), "a37-u", "releases", "--root", "/r"],
        env=env_io,
        capture_output=True,
        text=True,
    )
    assert res_io.returncode == 0, res_io.stderr
    args_io = log_io.read_text().splitlines()
    assert "IOSchedulingClass=idle" in args_io, args_io
    io_idx = next((i for i, a in enumerate(args_io) if a.endswith("/ionice") or a == "ionice"), None)
    nice_idx = next((i for i, a in enumerate(args_io) if a.endswith("/nice") or a == "nice"), None)
    assert io_idx is not None and nice_idx is not None, args_io
    assert args_io[io_idx + 1 : io_idx + 3] == ["-c", "3"], args_io
    assert io_idx < nice_idx, args_io

    env_no, prof, sif, log_no = _pod_run_env(tmp_path, with_ionice=False)
    res_no = subprocess.run(
        [shutil.which("bash") or "/bin/bash", str(POD_RUN), "--profile", str(prof), "--image", str(sif), "a37-u2", "releases", "--root", "/r"],
        env=env_no,
        capture_output=True,
        text=True,
    )
    assert res_no.returncode == 0, res_no.stderr
    args_no = log_no.read_text().splitlines()
    assert "IOSchedulingClass=idle" in args_no, args_no
    assert not any("ionice" in a for a in args_no), args_no


def test_a37_pod_pytest_runs_scope_under_ionice_idle_without_scope_unknown_prop(tmp_path: Path) -> None:
    stubs = tmp_path / "bin"
    stubs.mkdir()
    ssh_log = tmp_path / "ssh.log"
    _write_exe(stubs / "ssh", f'#!/bin/sh\nfor a in "$@"; do last=$a; done\nprintf "%s\\n" "$last" >> "{ssh_log}"\n')
    _write_exe(stubs / "rsync", "#!/bin/sh\nexit 0\n")
    tree = tmp_path / "tree"
    tree.mkdir()
    env = {**os.environ, "PATH": f"{stubs}:{os.environ['PATH']}", "BIOBOX_TREE": str(tree), "BIOBOX_POD_CI": "/ci"}
    subprocess.run(["sh", str(POD_PYTEST), "A37", "tests/r0/test_x.py"], env=env, check=True, capture_output=True)
    remote = ssh_log.read_text().splitlines()[-1]
    assert "systemd-run --user --scope" in remote, remote
    assert "IOSchedulingClass=" not in remote, remote
    assert "ionice -c 3 nice -n 19" in remote, remote


def test_a37_live_pod_pytest_container_inherits_idle_ioprio() -> None:
    from biobox import runstep

    if platform.system() != "Linux" or shutil.which("ionice") is None:
        pytest.skip("Linux ionice check")
    if runstep.detect_cap() is None or not Path("/tmp/if2453").is_dir():
        pytest.skip("runs on wilkcomp02 under pod_pytest.sh / detached_suite.sh")
    out = subprocess.run(["ionice"], check=True, capture_output=True, text=True).stdout.strip()
    assert out == "idle", f"expected idle I/O scheduling class under pod_pytest.sh, got {out!r}"


def test_a37_detached_suite_sets_idle_io_class(tmp_path: Path) -> None:
    pod_ci = tmp_path / "ci" / "a37s" / "tests"
    pod_ci.mkdir(parents=True)
    (pod_ci / "test_one.py").write_text("")
    (pod_ci / "test_two.py").write_text("")
    stubs = tmp_path / "stubs"
    stubs.mkdir()
    sr_log = tmp_path / "sr.log"
    _write_exe(stubs / "systemd-run", f'#!/bin/sh\nprintf "%s\\n---\\n" "$*" >> "{sr_log}"\nexit 0\n')
    copy_script = tmp_path / "detached_suite.sh"
    copy_script.write_text(DETACHED_SUITE.read_text().replace("/tmp/if2453", str(tmp_path)))
    env = {**os.environ, "PATH": f"{stubs}:{os.environ['PATH']}", "BIOBOX_POD_IMAGE": "/fake.sif"}
    res = subprocess.run(["bash", str(copy_script), "a37s", "2"], env=env, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    calls = [c.strip() for c in sr_log.read_text().split("---") if c.strip()]
    assert len(calls) == 2, calls
    for call in calls:
        assert "-p IOSchedulingClass=idle" in call, call
        assert "ionice -c 3 nice -n 19" in call, call


def test_a37_drivers_and_example_launcher_wrap_io_in_ionice_idle(tmp_path: Path) -> None:
    # 1. examples/_shared/launch.sh `tool` with and without ionice on PATH
    for with_io in (True, False):
        sub = tmp_path / ("ex_io" if with_io else "ex_no_io")
        bindir = sub / "bin"
        bindir.mkdir(parents=True)
        for tool in ("bash", "sh", "date", "awk", "id", "sleep"):
            real = shutil.which(tool)
            if real:
                (bindir / tool).symlink_to(real)
        sr_log = sub / "sr.log"
        _write_exe(bindir / "ps", "#!/bin/sh\necho 0.0\n")
        _write_exe(bindir / "systemd-run", f'#!/bin/sh\nprintf "%s\\n" "$@" > "{sr_log}"\nexit 0\n')
        if with_io:
            _write_exe(bindir / "ionice", "#!/bin/sh\nexit 0\n")
        cmd = (
            f'. "{EXAMPLE_LAUNCH}"; '
            f'ROOT="{sub}/root" BIND="{sub}" IMAGE="/fake.sif" THREADS=2 CAP=40 USER=u '
            f'tool "{sub}/t.log" echo ok'
        )
        (sub / "root").mkdir()
        res = subprocess.run([shutil.which("bash") or "/bin/bash", "-c", cmd], env={"PATH": str(bindir)}, capture_output=True, text=True)
        assert res.returncode == 0, res.stderr
        argv = sr_log.read_text().splitlines()
        assert "IOSchedulingClass=idle" not in argv, argv
        if with_io:
            i = argv.index("ionice")
            assert argv[i : i + 6] == ["ionice", "-c", "3", "nice", "-n", "19"], argv
        else:
            assert "ionice" not in argv and "nice" in argv, argv

    # 2. Static & functional checks on release_train.sh and stage_driver.sh
    rt_text = RELEASE_TRAIN.read_text()
    bb_ro_match = re.search(r"^bb_ro\(\)\s*\{.*?\n\}", rt_text, re.M | re.S)
    assert bb_ro_match is not None
    assert "ionice -c 3" in bb_ro_match.group(0), bb_ro_match.group(0)

    sd_text = STAGE_DRIVER.read_text()
    bb_match = re.search(r"^bb\(\)\s*\{.*?\n\}", sd_text, re.M | re.S)
    assert bb_match is not None
    assert "ionice -c 3" in bb_match.group(0), bb_match.group(0)
    backup_match = re.search(r"^backup\(\)\s*\{.*?\n\}", sd_text, re.M | re.S)
    assert backup_match is not None
    bbody = backup_match.group(0)
    assert re.search(r"ionice.*tar -C|\"\$\{io\[@\]\}\".*tar -C", bbody), bbody
    assert re.search(r"ionice.*dd if=|\"\$\{io\[@\]\}\".*dd if=", bbody), bbody


def test_a37_runbook_and_agent_guide_launchers_use_idle_io() -> None:
    rb = RUNBOOK.read_text()
    scope_lines = [ln.strip() for ln in rb.splitlines() if ln.strip().startswith("SCOPE=(")]
    assert scope_lines, "RUNBOOK.md missing SCOPE=(...) definition"
    for ln in scope_lines:
        assert "ionice -c 3" in ln and "IOSchedulingClass=" not in ln, ln

    # Every detached systemd-run --user --unit command in RUNBOOK.md bash blocks uses IOSchedulingClass=idle + ionice -c 3
    joined = rb.replace("\\\n", " ")
    unit_cmds = [
        ln.strip()
        for ln in joined.splitlines()
        if ln.strip().startswith("systemd-run --user") and "--unit" in ln
    ]
    assert len(unit_cmds) >= 6, unit_cmds
    for cmd in unit_cmds:
        assert "-p IOSchedulingClass=idle" in cmd, cmd
        assert "ionice -c 3" in cmd, cmd

    ag = AGENT_GUIDE.read_text().replace("\\\n", " ")
    ag_scopes = [ln.strip() for ln in ag.splitlines() if "systemd-run --user --scope" in ln]
    assert ag_scopes, "AGENT_GUIDE.md missing systemd-run --user --scope wrapper"
    for ln in ag_scopes:
        assert "ionice -c 3" in ln and "IOSchedulingClass=" not in ln, ln
