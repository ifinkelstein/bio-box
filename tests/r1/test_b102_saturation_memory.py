"""Ring R1: card B-102: saturation's memory cap as a train setting.

`r26.12.1`'s `release_saturation.py` (`398,196,658` proteins, `threads=4`) was killed by the OOM killer in `bb_ro`'s
scope, `MemoryMax=16G` (*measured*, OCI, 2026-12-12, `journalctl`). `bb_ro` now takes its cap from `BB_RO_MEM`
(default `16G`), the saturation call sets it from `SAT_MEM` (default `16G`), and a value that is not systemd's size
syntax (digits, then an optional `K`, `M`, `G` or `T`; or `infinity`) is refused before any step.

The train runs in card A-25's stubbed world (`test_c46_release_train._a25_make_train_world`, unchanged), with its
`systemd-run` stub replaced by one that records each scope's argv. `bb_ro` is the only caller of `systemd-run` in
`release_train.sh`, so every recorded line is one `bb_ro` call. The oracle for "every other call is today's" is the
same train run without `SAT_MEM`, and the literal head of today's scope argv.

The `r26.12.2` chain passes `SAT_MEM=128G` to its train (card A-44's dry-run state, unchanged).
"""

from __future__ import annotations

import importlib.util
import subprocess
from pathlib import Path

import pytest

pytestmark = pytest.mark.covers("B-102", "C-46", "A-44")  # ring R1 (by directory)

REPO = Path(__file__).resolve().parents[2]
SAT = "release_saturation.py"
# today's scope head (release_train.sh, bb_ro, before card B-102), argument by argument
TODAY_HEAD = "systemd-run [--user] [--scope] [--quiet] [-p] [MemoryMax=16G] [-p] [MemorySwapMax=0] [-p] [CPUQuota="


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


C46 = _load("c46_for_b102", Path(__file__).with_name("test_c46_release_train.py"))
A44 = _load("a44_for_b102", Path(__file__).with_name("test_a44_oci_pipeline_scripts.py"))

# Records every argument in brackets, the line in one append (the release verifies run at once, so a line written
# piecewise would interleave with another's), then runs the command as card A-25's stub does.
RECORDING_SYSTEMD_RUN = (
    '#!/bin/sh\nline="systemd-run"\nfor a in "$@"; do line="$line [$a]"; done\n'
    'printf "%s\\n" "$line" >> "$CAPTURE_LOG"\n'
    'while [ $# -gt 0 ]; do\n'
    '  case "$1" in --user|--scope|--quiet|--collect|--unit=*) shift ;; -p) shift 2 ;; *) break ;; esac\n'
    'done\nexec "$@"\n'
)


def _train(d: Path, **extra: str) -> tuple[subprocess.CompletedProcess, list[str], Path]:
    """One train run in its own A-25 world under `d`; its result, its scope lines (`d` written `<T>`), its WORK."""
    d.mkdir()
    drv, capture, work, env = C46._a25_make_train_world(d, mem_scope="750G", max_day=40, max_night=80)
    stub = d / "fakebin" / "systemd-run"
    stub.write_text(RECORDING_SYSTEMD_RUN)
    stub.chmod(0o755)
    for k in ("SAT_MEM", "BB_RO_MEM"):
        env.pop(k, None)
    env["BIOBOX_TRAIN_NOW"] = "2026-11-24T14:00:00"
    env.update(extra)
    r = subprocess.run(["bash", str(drv), "run", "--no-live-cpu"], env=env, capture_output=True, text=True, timeout=120)
    lines = [ln.replace(str(d), "<T>") for ln in capture.read_text().splitlines() if ln.startswith("systemd-run ")]
    return r, lines, work


def _split(lines: list[str]) -> tuple[list[str], list[str]]:
    sat = [ln for ln in lines if SAT in ln]
    return sat, [ln for ln in lines if SAT not in ln]


def test_b102_default_every_scope_is_todays(tmp_path):
    r, lines, _ = _train(tmp_path / "a")
    assert r.returncode == 0, r.stdout + r.stderr
    sat, other = _split(lines)
    assert len(sat) == 1, lines
    assert len(other) >= 3, lines  # the plan, the pack plan check, the releases listing at least
    for ln in lines:
        assert ln.startswith(TODAY_HEAD), ln
        assert ln.count("MemoryMax=") == 1, ln


@pytest.mark.parametrize("value", ["128G", "infinity", "131072M"])
def test_b102_saturation_takes_sat_mem_and_no_other_call_changes(tmp_path, value):
    r0, lines0, _ = _train(tmp_path / "default")
    assert r0.returncode == 0, r0.stdout + r0.stderr
    r, lines, _ = _train(tmp_path / "set", SAT_MEM=value)
    assert r.returncode == 0, r.stdout + r.stderr
    sat0, other0 = _split(lines0)
    sat, other = _split(lines)
    assert len(sat) == 1, lines
    assert f"[MemoryMax={value}]" in sat[0] and "[MemoryMax=16G]" not in sat[0], sat[0]
    assert sat[0] == sat0[0].replace("[MemoryMax=16G]", f"[MemoryMax={value}]"), (sat[0], sat0[0])
    # every other bb_ro call, argument for argument, as without SAT_MEM (sorted: the release verifies run at once)
    assert sorted(other) == sorted(other0)
    assert all(ln.startswith(TODAY_HEAD) for ln in other), other


@pytest.mark.parametrize("var,value", [
    ("SAT_MEM", "128GB"), ("SAT_MEM", "128g"), ("SAT_MEM", "1.5G"), ("SAT_MEM", "-1G"), ("SAT_MEM", "G"),
    ("SAT_MEM", "128 G"), ("SAT_MEM", " 128G"), ("SAT_MEM", "50%"), ("SAT_MEM", "infinite"), ("SAT_MEM", "128Gi"),
    ("BB_RO_MEM", "16GB"), ("BB_RO_MEM", "16 G"),
])
def test_b102_a_bad_size_is_refused_before_any_step(tmp_path, var, value):
    r, lines, work = _train(tmp_path / "a", **{var: value})
    assert r.returncode != 0, r.stdout + r.stderr
    assert f"{var}='{value}'" in r.stderr, r.stderr
    assert lines == [], lines  # no bb_ro call
    capture = (tmp_path / "a" / "capture.log").read_text()
    assert capture == "", capture  # no unit, no examples
    assert not (work / "driver.log").exists()


def test_b102_a_bad_size_is_refused_in_a_dry_run_too(tmp_path):
    d = tmp_path / "a"
    d.mkdir()
    drv, capture, work, env = C46._a25_make_train_world(d)
    env["SAT_MEM"] = "128GB"
    r = subprocess.run(["bash", str(drv), "--dry-run"], env=env, capture_output=True, text=True, timeout=60)
    assert r.returncode != 0 and "SAT_MEM" in r.stderr, r.stdout + r.stderr
    assert capture.read_text() == ""
    assert not (work / "driver.log").exists()


def test_b102_the_r26122_chain_passes_sat_mem_128g_to_its_train(tmp_path):
    st = A44.State(tmp_path / "a")
    r = st.run()
    assert r.returncode == 0, A44._out(r)
    train = next(ln for ln in st.dry_log() if ln.startswith("train\t"))
    assert " SAT_MEM=128G " in train and "release_train.sh run" in train, train
