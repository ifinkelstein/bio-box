"""Card A-38: OCI bare-metal host profile, dedicated best-effort I/O override, and root oracle-compute.md guide."""

from __future__ import annotations

import dataclasses
import importlib.util
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from biobox import profile as host_profile

# test_runbook's helpers, loaded by path: `tests` is not a package on `uv run pytest`'s path (Actions).
_spec = importlib.util.spec_from_file_location("runbook_for_a38", Path(__file__).with_name("test_runbook.py"))
test_runbook = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(test_runbook)

pytestmark = [pytest.mark.r0, pytest.mark.covers("C-01", "C-06", "C-07")]

ROOT = Path(__file__).resolve().parents[2]
OCI_PROFILE = ROOT / "profiles" / "oci_bm_opt3.yaml"
ORACLE_DOC = ROOT / "oracle-compute.md"
DOCS_MAP = ROOT / "DOCS.md"
DOCKERFILE = ROOT / "container" / "Dockerfile"
POD_RUN = ROOT / "scripts" / "pod_run.sh"
RELEASE_TRAIN = ROOT / "scripts" / "stress" / "build_stage_pod" / "release_train.sh"
STAGE_DRIVER = ROOT / "scripts" / "stress" / "build_stage_pod" / "stage_driver.sh"
EXAMPLE_LAUNCH = ROOT / "examples" / "_shared" / "launch.sh"


def _write_exe(path: Path, body: str) -> Path:
    path.write_text(body)
    path.chmod(0o755)
    return path


def test_a38_oci_bm_opt3_profile_loads_with_dedicated_caps() -> None:
    assert OCI_PROFILE.is_file(), f"missing {OCI_PROFILE}"
    prof = host_profile.load(OCI_PROFILE)
    assert prof.max_threads_day == 72
    assert prof.max_threads_night == 72
    assert prof.threads_at(10, weekday=2) == 72
    assert prof.threads_at(2, weekday=6) == 72
    assert prof.mem_scope == "460G"
    assert prof.tmp == "/tmp/if2453/bio-box"
    assert prof.durable == "/tmp/if2453/root_backups"
    assert prof.bulk == "/tmp/if2453/bulk"
    assert prof.nice_monolithic == 0
    assert prof.nice_fanout == 0
    assert prof.cpu_min_per_process == 300
    assert prof.cluster_cpu_min_max == 30000
    assert prof.small_file_floor_bytes == 67108864
    assert prof.require_mem_cap is True


def test_a38_oracle_compute_doc_profile_table_commands_and_guardrails() -> None:
    assert ORACLE_DOC.is_file(), f"missing {ORACLE_DOC}"
    text = ORACLE_DOC.read_text()

    prof = host_profile.load(OCI_PROFILE)
    lines = text.splitlines()
    missing_keys = []
    for f in dataclasses.fields(prof):
        val = getattr(prof, f.name)
        shown = str(val).lower() if isinstance(val, bool) else str(val)
        rows = [ln for ln in lines if f"`{f.name}`" in ln]
        if not rows:
            missing_keys.append(f"{f.name}: no row names it")
        elif not any(shown in ln for ln in rows):
            missing_keys.append(f"{f.name}: no row shows {shown!r}")
    assert not missing_keys, "\n".join(missing_keys)

    cmds = test_runbook.commands(text)
    assert len(cmds) >= 8, f"expected >= 8 bash commands in oracle-compute.md, got {len(cmds)}"
    bad = [f"oracle-compute.md:{n}: {p}" for n, cmd in cmds for p in test_runbook.check(cmd)]
    for n, cmd in cmds:
        args = test_runbook.cli_args(cmd)
        if args and args[0] in ("pack", "search", "nbr"):
            bad += [f"oracle-compute.md:{n}: {p}" for p in test_runbook.search_dir_problems(args)]
    assert not bad, "\n".join(bad)

    named_scripts = set(re.findall(r"scripts/[A-Za-z0-9_./-]+\.(?:sh|py)", text))
    assert named_scripts, "oracle-compute.md names no repository scripts"
    missing_scripts = sorted(s for s in named_scripts if not (ROOT / s).is_file())
    assert not missing_scripts, f"oracle-compute.md names missing scripts: {missing_scripts}"

    required_tokens = (
        "free-trial-guard",
        "$250",
        "BM.Optimized3.36",
        "$2.712",
        "ocid1.limitsincreaserequest.oc1.iad.amaaaaaax6leg7ya7dseqig5glm2yxv2wc2q4sbtpmq6dy74olfx74lxrdnq",
        "biobox-vcn",
        "LR2/r19_restage",
        "NX1/r20_restage",
        "GV1/r23_restage",
        "ECE2/c70_rev2",
        "dpn1_dpann_genomes_rev2.fna.gz",
        "BIOBOX_IO_CLASS=best-effort",
        "Terminate",
    )
    for token in required_tokens:
        assert token in text, f"oracle-compute.md missing required operational detail: {token!r}"


def test_a38_docs_map_and_dockerfile_index_oracle_compute() -> None:
    if DOCS_MAP.is_file():
        docs_text = DOCS_MAP.read_text()
        assert "oracle-compute.md" in docs_text
        assert "profiles/oci_bm_opt3.yaml" in docs_text
    if DOCKERFILE.is_file():
        df_text = DOCKERFILE.read_text()
        assert "oracle-compute.md" in df_text


def test_a38_biobox_io_class_best_effort_override_and_validation(tmp_path: Path) -> None:
    bindir = tmp_path / "bin"
    bindir.mkdir()
    sr_log = tmp_path / "sr.log"
    for tool in ("bash", "sh", "sed", "mkdir", "dirname", "cat", "printf", "date", "awk", "id", "sleep"):
        real = shutil.which(tool)
        if real:
            (bindir / tool).symlink_to(real)
    _write_exe(bindir / "sha256sum", "#!/bin/sh\necho '0000000000000000000000000000000000000000000000000000000000000000  img'\n")
    _write_exe(bindir / "singularity", "#!/bin/sh\nexit 0\n")
    _write_exe(bindir / "nice", "#!/bin/sh\nexit 0\n")
    _write_exe(bindir / "ionice", "#!/bin/sh\nexit 0\n")
    _write_exe(bindir / "ps", "#!/bin/sh\necho 0.0\n")
    _write_exe(bindir / "systemd-run", f'#!/bin/sh\nprintf "%s\\n" "$@" > "{sr_log}"\nexit 0\n')

    prof = tmp_path / "profile.yaml"
    prof.write_text(f"mem_scope: 460G\nmax_threads_night: 72\nnice_monolithic: 0\ntmp: {tmp_path / 'tmp'}\n")
    sif = tmp_path / "fake.sif"
    sif.write_bytes(b"sif")

    # 1. BIOBOX_IO_CLASS=best-effort in pod_run.sh
    res_be = subprocess.run(
        [shutil.which("bash") or "/bin/bash", str(POD_RUN), "--profile", str(prof), "--image", str(sif), "a38-be", "releases", "--root", "/r"],
        env={"PATH": str(bindir), "HOME": str(tmp_path), "BIOBOX_IO_CLASS": "best-effort"},
        capture_output=True,
        text=True,
    )
    assert res_be.returncode == 0, res_be.stderr
    args_be = sr_log.read_text().splitlines()
    assert "IOSchedulingClass=best-effort" in args_be, args_be
    assert "IOSchedulingClass=idle" not in args_be, args_be
    io_idx = next((i for i, a in enumerate(args_be) if a.endswith("/ionice") or a == "ionice"), None)
    nice_idx = next((i for i, a in enumerate(args_be) if a.endswith("/nice") or a == "nice"), None)
    assert io_idx is not None and nice_idx is not None, args_be
    assert args_be[io_idx + 1 : io_idx + 5] == ["-c", "2", "-n", "0"], args_be
    assert args_be[nice_idx + 1 : nice_idx + 3] == ["-n", "0"], args_be

    # 2. Invalid BIOBOX_IO_CLASS is refused with exit 2
    res_bad = subprocess.run(
        [shutil.which("bash") or "/bin/bash", str(POD_RUN), "--profile", str(prof), "--image", str(sif), "a38-bad", "releases", "--root", "/r"],
        env={"PATH": str(bindir), "HOME": str(tmp_path), "BIOBOX_IO_CLASS": "realtime"},
        capture_output=True,
        text=True,
    )
    assert res_bad.returncode == 2, res_bad.stderr
    assert "BIOBOX_IO_CLASS" in res_bad.stderr

    # 3. BIOBOX_IO_CLASS=best-effort in examples/_shared/launch.sh `tool`
    (tmp_path / "root").mkdir()
    cmd = (
        f'. "{EXAMPLE_LAUNCH}"; '
        f'ROOT="{tmp_path}/root" BIND="{tmp_path}" IMAGE="/fake.sif" THREADS=4 CAP=72 USER=u '
        f'tool "{tmp_path}/t.log" echo ok'
    )
    res_ex = subprocess.run(
        [shutil.which("bash") or "/bin/bash", "-c", cmd],
        env={"PATH": str(bindir), "BIOBOX_IO_CLASS": "best-effort"},
        capture_output=True,
        text=True,
    )
    assert res_ex.returncode == 0, res_ex.stderr
    argv_ex = sr_log.read_text().splitlines()
    i = argv_ex.index("ionice")
    assert argv_ex[i : i + 5] == ["ionice", "-c", "2", "-n", "0"], argv_ex

    # 4. Static checks on stage_driver.sh and release_train.sh for BIOBOX_IO_CLASS=best-effort
    for path in (STAGE_DRIVER, RELEASE_TRAIN):
        txt = path.read_text()
        assert "BIOBOX_IO_CLASS" in txt, path.name
        assert "ionice -c 2 -n 0" in txt, path.name
