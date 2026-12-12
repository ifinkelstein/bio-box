"""Card C-102 (DEC-114): `scripts/pod_pytest.sh --host oci` runs the suite on the OCI instance while it is up: the
tree mirrored to `/tmp/if2453/ci/<ID>` there, each shard a detached `systemd-run --user` unit in the profile's
`backfill_slice` (which `run-step` leaves out of its count), and never beside a wide build step
(`scripts/oci/oci_pytest_guard.sh`: refusal, freeze, thaw).

Nothing here reaches a host: `ssh`, `rsync`, `systemctl`, `systemd-run`, `nproc`, `date`, `sleep` and the image's
tools are stubs first on PATH, and a directory stands in for /proc (`GUARD_PROC`). The default `--host pod` path is
pinned to the calls the script made before this card, written out from its text (A-09, C-29 and A-37 test it too).
"""

from __future__ import annotations

import hashlib
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.covers("C-102")

ROOT = Path(__file__).resolve().parents[2]
POD_PYTEST = ROOT / "scripts" / "pod_pytest.sh"
GUARD = ROOT / "scripts" / "oci" / "oci_pytest_guard.sh"
OCI_PROFILE = ROOT / "profiles" / "oci_bm_opt3.yaml"
OCI = "ubuntu@192.0.2.7"  # TEST-NET-1: no real address
POD = "if2453@wilkcomp02.ccbb.utexas.edu"
OCI_IMAGE = "/tmp/if2453/runtime/images/bio-box-test_faec1f4.sif"
TEST_SIF_SHA256 = "70263973ed38dd782bc2d4e59dd3bc934f8f2769facd3c20c361b694cfc2ddf4"  # oracle-compute.md §9
EXCLUDES = ("--exclude .git --exclude .venv --exclude .hypothesis --exclude .pytest_cache --exclude mutants "
            "--exclude .claude --exclude __pycache__")
USER_CG = f"/user.slice/user-{os.getuid()}.slice/user@{os.getuid()}.service"


def exe(path: Path, body: str) -> Path:
    path.write_text(body)
    path.chmod(0o755)
    return path


def clean_env() -> dict[str, str]:
    return {k: v for k, v in os.environ.items() if not k.startswith(("BIOBOX_", "OCI_", "GUARD_"))}


def lines(path: Path) -> list[str]:
    return path.read_text().splitlines() if path.exists() else []


# --- the laptop's side: pod_pytest.sh ----------------------------------------------------------------------------


@pytest.fixture
def laptop(tmp_path: Path) -> dict[str, str]:
    """ssh and rsync stubs that log their arguments; a tree with the OCI profile and three test files."""
    bindir = tmp_path / "bin"
    bindir.mkdir()
    for name in ("ssh", "rsync"):
        exe(bindir / name, f'#!/bin/sh\nprintf "%s\\n" "{name} $*" >> "$STUB_LOG"\n')
    tree = tmp_path / "tree"
    (tree / "profiles").mkdir(parents=True)
    shutil.copy(OCI_PROFILE, tree / "profiles" / OCI_PROFILE.name)
    (tree / "tests").mkdir()
    for n in ("a", "b", "c"):
        (tree / "tests" / f"test_{n}.py").write_text("")
    env = clean_env()
    env.update(PATH=f"{bindir}{os.pathsep}{os.environ['PATH']}", STUB_LOG=str(tmp_path / "log"), BIOBOX_TREE=str(tree))
    return env


def run_pod_pytest(env: dict[str, str], *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["sh", str(POD_PYTEST), *args], env=env, capture_output=True, text=True, timeout=60)


def pod_remote(name: str, k: str, files: str) -> str:
    """The remote command of one pytest launch on the pod, as scripts/pod_pytest.sh wrote it before card C-102 (its
    `run` function: a backslash-newline inside double quotes is removed, the next line's indent kept)."""
    dst = f"/tmp/if2453/ci/{name}"
    return ("systemd-run --user --scope --quiet -p MemoryMax=32G -p MemorySwapMax=0 ionice -c 3 nice -n 19 "
            f"    singularity exec --cleanenv --env PYTHONPATH={dst}/src   "
            "    --env OMP_NUM_THREADS=2 --bind /tmp/if2453 --bind /sys/fs/cgroup:/sys/fs/cgroup:ro "
            f"--pwd '{dst}' '/stor/home/if2453/bio-box/images/bio-box-test_faec1f4.sif' "
            f"    python -m pytest -q -p no:cacheprovider --basetemp=/tmp/if2453/ci-tmp/{name}-{k} {files}")


def test_c102_pod_path_makes_the_same_calls_as_before(laptop: dict[str, str]) -> None:
    """`--host pod` is the default and makes byte for byte the calls of the script before this card."""
    tree = laptop["BIOBOX_TREE"]
    r = run_pod_pytest(laptop, "T", "tests/x.py", "-k", "a b")
    assert r.returncode == 0, r.stderr
    assert lines(Path(laptop["STUB_LOG"])) == [
        f"ssh -o BatchMode=yes {POD} mkdir -p '/tmp/if2453/ci/T' /tmp/if2453/ci-tmp",
        f"rsync -a --delete -e ssh -o BatchMode=yes {EXCLUDES} {tree}/ {POD}:/tmp/if2453/ci/T/",
        f"ssh -o BatchMode=yes {POD} " + pod_remote("T", "0", " 'tests/x.py' '-k' 'a b'"),
    ]

    Path(laptop["STUB_LOG"]).unlink()
    r = run_pod_pytest(laptop, "T", "--shards", "2")
    assert r.returncode == 0, r.stderr
    got = lines(Path(laptop["STUB_LOG"]))
    assert got[:2] == [
        f"ssh -o BatchMode=yes {POD} mkdir -p '/tmp/if2453/ci/T' /tmp/if2453/ci-tmp",
        f"rsync -a --delete -e ssh -o BatchMode=yes {EXCLUDES} {tree}/ {POD}:/tmp/if2453/ci/T/",
    ]
    assert sorted(got[2:]) == sorted([  # the shards run at once: their order in the log is not fixed
        # the cut of scripts/test_shards.py since card C-103 (one line per part, no trailing space)
        f"ssh -o BatchMode=yes {POD} " + pod_remote("T", "0", "tests/test_a.py tests/test_c.py"),
        f"ssh -o BatchMode=yes {POD} " + pod_remote("T", "1", "tests/test_b.py"),
    ])
    assert r.stdout.splitlines() == ["shard 0: ", "shard 1: "]


def test_c102_oci_launch_mirrors_the_tree_and_launches_through_the_instance_guard(laptop: dict[str, str]) -> None:
    tree = laptop["BIOBOX_TREE"]
    guard = "/tmp/if2453/ci/T-1/scripts/oci/oci_pytest_guard.sh"
    head = f"sh '{guard}' launch 'T-1' '/tmp/if2453/ci-tmp' '/tmp/if2453/ci/T-1' '{OCI_IMAGE}' '{TEST_SIF_SHA256}'"
    laptop.update(OCI_HOST=OCI, BIOBOX_POD_JUMP="if2453@wilkcomp03.ccbb.utexas.edu")  # the pod's jump is not used
    r = run_pod_pytest(laptop, "T-1", "--host", "oci", "tests/r0/test_x.py", "-k", "a and b", "it's")
    assert r.returncode == 0, r.stderr
    assert lines(Path(laptop["STUB_LOG"])) == [
        f"ssh -o BatchMode=yes {OCI} mkdir -p '/tmp/if2453/ci/T-1' '/tmp/if2453/ci-tmp'",
        f"rsync -a --delete -e ssh -o BatchMode=yes {EXCLUDES} {tree}/ {OCI}:/tmp/if2453/ci/T-1/",
        f"ssh -o BatchMode=yes {OCI} {head} 'biobox_backfill.slice' '32G' '0' '-' --"
        " 'tests/r0/test_x.py' '-k' 'a and b' 'it'\\''s'",
    ]

    # `--host` may come first; `--shards` and `--golden` are passed on; the memory may be given
    Path(laptop["STUB_LOG"]).unlink()
    laptop["BIOBOX_OCI_MEM"] = "24G"
    r = run_pod_pytest(laptop, "--host", "oci", "T-1", "--golden", "--shards", "4")
    assert r.returncode == 0, r.stderr
    assert lines(Path(laptop["STUB_LOG"]))[-1] == (
        f"ssh -o BatchMode=yes {OCI} {head} 'biobox_backfill.slice' '24G' '4' '/tmp/if2453/golden' --")


@pytest.mark.parametrize("args, extra", [
    (["T", "--host", "oci"], {}),                                         # no OCI_HOST
    (["T", "--host", "oci"], {"OCI_HOST": "ubuntu@h;rm -rf x"}),
    (["T", "--host", "oci"], {"OCI_HOST": "ubuntu@h x"}),
    (["T/x", "--host", "oci"], {"OCI_HOST": OCI}),                        # a name that is no unit name
    (["T", "--host", "nowhere"], {"OCI_HOST": OCI}),
    (["--wait", "T"], {"OCI_HOST": OCI}),                                 # --wait and --status only with --host oci
    (["--status", "T"], {}),
    (["T", "--host", "oci"], {"OCI_HOST": OCI, "BIOBOX_OCI_IMAGE": "/x/other.sif"}),  # another image, no sha256
    (["T", "--host", "oci"], {"OCI_HOST": OCI, "BIOBOX_OCI_IMAGE": "/x/o.sif", "BIOBOX_OCI_IMAGE_SHA256": "abc"}),
    (["T", "--host", "oci"], {"OCI_HOST": OCI, "BIOBOX_OCI_MEM": "lots"}),
])
def test_c102_bad_requests_are_refused_before_any_call(laptop: dict[str, str], args: list[str], extra: dict) -> None:
    laptop.update(extra)
    r = run_pod_pytest(laptop, *args)
    assert r.returncode == 2, (r.returncode, r.stdout, r.stderr)
    assert lines(Path(laptop["STUB_LOG"])) == []
    assert r.stderr.startswith("pod_pytest: ")


@pytest.fixture
def waiting(tmp_path: Path, laptop: dict[str, str]) -> dict[str, str]:
    """An ssh stub answering as the instance's `status` would: running (75) until the END_AT-th call, then END_RC;
    a call listed in SSH_FAIL_AT is a lost connection (255). `date` and `sleep` share a fake clock."""
    bindir = Path(laptop["PATH"].split(os.pathsep)[0])
    exe(bindir / "ssh", """#!/bin/sh
printf "%s\\n" "ssh $*" >> "$STUB_LOG"
n=$(( $(cat "$CALLS" 2>/dev/null || echo 0) + 1 ))
echo "$n" > "$CALLS"
case " ${SSH_FAIL_AT:-} " in *" $n "*) echo "ssh: connect: timed out" >&2; exit 255 ;; esac
if [ "$n" -lt "$END_AT" ]; then
  echo "shard 0 (biobox-pytest-T-0.service): running"
  echo "shard 1 (biobox-pytest-T-1.service): running, frozen"
  exit 75
fi
echo "shard 0: 3 passed in 1.00s"
echo "shard 1: 2 passed in 1.00s"
exit "$END_RC"
""")
    exe(bindir / "date", '#!/bin/sh\ncat "$CLOCK"\n')
    exe(bindir / "sleep", '#!/bin/sh\necho $(( $(cat "$CLOCK") + $1 )) > "$CLOCK"\n')
    (tmp_path / "clock").write_text("1000\n")
    laptop.update(OCI_HOST=OCI, CALLS=str(tmp_path / "calls"), CLOCK=str(tmp_path / "clock"), END_AT="3", END_RC="0",
                  BIOBOX_OCI_POLL_S="30", BIOBOX_OCI_WAIT_S="100")
    return laptop


def test_c102_wait_polls_the_guard_until_every_shard_ended(waiting: dict[str, str]) -> None:
    r = run_pod_pytest(waiting, "--host", "oci", "--wait", "T")
    assert r.returncode == 0, r.stderr
    calls = lines(Path(waiting["STUB_LOG"]))
    guard = "/tmp/if2453/ci/T/scripts/oci/oci_pytest_guard.sh"
    assert calls == [f"ssh -o BatchMode=yes {OCI} sh '{guard}' poll 'T' '/tmp/if2453/ci-tmp' > /dev/null 2>&1; "
                     f"sh '{guard}' status 'T' '/tmp/if2453/ci-tmp'"] * 3  # no rsync, no launch
    assert r.stdout.splitlines() == ["shard 0: 3 passed in 1.00s", "shard 1: 2 passed in 1.00s"]
    assert Path(waiting["CLOCK"]).read_text().strip() == "1060"  # two waits of 30 s on the fake clock


def test_c102_wait_reports_a_failed_shard_and_survives_a_lost_connection(waiting: dict[str, str]) -> None:
    waiting.update(END_RC="1", SSH_FAIL_AT="2")
    r = run_pod_pytest(waiting, "--host", "oci", "--wait", "T")
    assert r.returncode == 1
    assert len(lines(Path(waiting["STUB_LOG"]))) == 3
    assert "shard 1: 2 passed in 1.00s" in r.stdout
    assert "no answer from the instance" in r.stderr


def test_c102_wait_gives_up_at_its_timeout(waiting: dict[str, str]) -> None:
    waiting["END_AT"] = "1000"
    r = run_pod_pytest(waiting, "--host", "oci", "--wait", "T")
    assert r.returncode == 124
    assert len(lines(Path(waiting["STUB_LOG"]))) == 5  # at 0, 30, 60, 90 and 120 s; 120 >= 100
    assert "running, frozen" in r.stdout
    assert "100 s" in r.stderr


def test_c102_status_prints_once_without_waiting(waiting: dict[str, str]) -> None:
    waiting["END_AT"] = "1000"
    r = run_pod_pytest(waiting, "--host", "oci", "--status", "T")
    assert r.returncode == 75
    assert lines(Path(waiting["STUB_LOG"])) == [
        f"ssh -o BatchMode=yes {OCI} sh '/tmp/if2453/ci/T/scripts/oci/oci_pytest_guard.sh' status 'T' '/tmp/if2453/ci-tmp'"]
    assert "shard 0 (biobox-pytest-T-0.service): running" in r.stdout
    assert Path(waiting["CLOCK"]).read_text().strip() == "1000"


# --- the instance's side: oci_pytest_guard.sh ----------------------------------------------------------------------

FAKE_SYSTEMCTL = """#!/bin/sh
printf "%s\\n" "$*" >> "$FAKE/systemctl.log"
[ "$1" = --user ] && shift
verb=$1
shift
for a in "$@"; do u=$a; done
case $verb in
  list-units) [ ! -f "$FAKE/list_fail" ] || exit 1; cat "$FAKE/units" 2> /dev/null; exit 0 ;;
  is-active) if grep -qxF "$u" "$FAKE/active" 2> /dev/null; then echo active; exit 0; fi; echo inactive; exit 3 ;;
  show) cat "$FAKE/freezer/$u" 2> /dev/null || echo running; exit 0 ;;
  freeze) echo frozen > "$FAKE/freezer/$u"; exit 0 ;;
  thaw) echo running > "$FAKE/freezer/$u"; exit 0 ;;
  set-property) [ ! -f "$FAKE/setprop_fail" ] || exit 1; exit 0 ;;
esac
exit 1
"""


@pytest.fixture
def instance(tmp_path: Path) -> dict[str, str]:
    """Stubs for systemctl, systemd-run and nproc that record their calls under $FAKE; an empty /proc."""
    fake = tmp_path / "fake"
    (fake / "freezer").mkdir(parents=True)
    (fake / "proc").mkdir()
    bindir = tmp_path / "ibin"
    bindir.mkdir()
    exe(bindir / "systemctl", FAKE_SYSTEMCTL)
    exe(bindir / "systemd-run", '#!/bin/sh\nfor a in "$@"; do printf "%s\\n" "$a"; done >> "$FAKE/systemd-run.log"\n'
                                'echo --- >> "$FAKE/systemd-run.log"\n')
    exe(bindir / "nproc", '#!/bin/sh\necho "${FAKE_NPROC:-72}"\n')
    env = clean_env()
    env.update(PATH=f"{bindir}{os.pathsep}{os.environ['PATH']}", FAKE=str(fake), GUARD_PROC=str(fake / "proc"),
               GUARD_PYTHON=sys.executable)
    return env


def guard(env: dict[str, str], *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["sh", str(GUARD), *args], env=env, capture_output=True, text=True, timeout=60)


def units(env: dict[str, str], *names: str) -> None:
    Path(env["FAKE"], "units").write_text("".join(f"{u} loaded active running x\n" for u in names))


def proc(env: dict[str, str], pid: int, *, ppid: int, cgroup: str, argv: list[str], environ: tuple = ()) -> None:
    d = Path(env["GUARD_PROC"]) / str(pid)
    d.mkdir()
    (d / "status").write_text(f"Name:\tx\nPPid:\t{ppid}\nUid:\t{os.getuid()}\t{os.getuid()}\n")
    (d / "cgroup").write_text(f"0::{cgroup}\n")
    (d / "cmdline").write_bytes(b"".join(a.encode() + b"\0" for a in argv))
    (d / "environ").write_bytes(b"".join(e.encode() + b"\0" for e in environ))


def build_world(env: dict[str, str], *, wide: bool) -> None:
    """Stage O4's build unit (a template of r26.12.2): build-stage, an ingest step of one thread and, when `wide`, a
    gene-call batch of 8 threads, which only its parent links to the unit (its cgroup is a scope elsewhere)."""
    units(env, "o4-1.service", "oci-r26122-metrics.service", "dbus.service")
    proc(env, 100, ppid=1, cgroup=f"{USER_CG}/app.slice/o4-1.service",
         argv=["python", "-m", "biobox.cli", "build-stage", "--stage", "O4", "--threads", "72"])
    proc(env, 101, ppid=100, cgroup=f"{USER_CG}/app.slice/o4-1.service", argv=["python", "-m", "biobox.ingest"],
         environ=("BIOBOX_THREADS=1", "BIOBOX_STAGING=/tmp/if2453/bio-box/staging/O4.ingest"))
    if wide:
        proc(env, 102, ppid=100, cgroup=f"{USER_CG}/app.slice/run-r9.scope", argv=["python", "-m", "biobox.genecall"],
             environ=("BIOBOX_THREADS=8", "BIOBOX_STAGING=/tmp/if2453/bio-box/staging/O4.genecall.3"))
    proc(env, 200, ppid=1, cgroup=f"{USER_CG}/app.slice/oci-r26122-metrics.service", argv=["python3", "oci_metrics.py"])


def test_c102_guard_lets_tests_start_without_a_build_or_beside_a_one_thread_step(instance: dict[str, str]) -> None:
    units(instance, "oci-r26122-metrics.service", "dbus.service", "notebook.service", "biobox-pytest-T-0.service")
    # wide processes outside any build unit do not count: another unit of ours, and our own test shards
    proc(instance, 300, ppid=1, cgroup=f"{USER_CG}/app.slice/notebook.service",
         argv=["python", "-m", "biobox.cli", "run-step", "--stage", "X", "--step", "y", "--threads", "16", "--", "z"])
    proc(instance, 301, ppid=1, cgroup=f"{USER_CG}/biobox_backfill.slice/biobox-pytest-T-0.service",
         argv=["python", "-m", "pytest"], environ=("BIOBOX_THREADS=8",))
    r = guard(instance, "check")
    assert r.returncode == 0, r.stderr
    assert "no build unit" in r.stdout

    build_world(instance, wide=False)
    r = guard(instance, "check")
    assert r.returncode == 0, r.stderr
    assert "o4-1.service" in r.stdout


EX_UNIT = "c46-train-ex-rnap-search-1631097.service"
EX_SEARCH = ["python", "-m", "biobox.cli", "search", "hmm", "--root", "/r", "--release", "r26.12.1", "--cpus", "35",
             "--mem-gb", "126", "--threads", "35", "--hmm", "RNA_pol.hmm", "--out", "/w/rnap"]


def chain_world(env: dict[str, str], *, ownership: bool) -> None:
    """The r26.12.2 chain's unit (scripts/oci/r26122_pipeline.sh): its bash, and when `ownership`, the ownership step
    of 12 readers in a scope of its own (`systemd-run --user --scope`), which only its parent links to the unit."""
    units(env, "oci-r26122-chain.service", "oci-r26121-metrics.service")
    proc(env, 600, ppid=1, cgroup=f"{USER_CG}/app.slice/oci-r26122-chain.service",
         argv=["/usr/bin/bash", "/tmp/if2453/tree_r26122/scripts/oci/r26122_pipeline.sh"])
    if ownership:
        proc(env, 601, ppid=600, cgroup=f"{USER_CG}/app.slice/run-r7f.scope",
             argv=["python", "/x/a44_helper.py", "ownership", "--tree", "/t", "--workers", "12"])


def test_c102_guard_lets_tests_start_while_the_chain_only_waits(instance: dict[str, str]) -> None:
    """Card C-102, as found on the instance 2026-12-11: the chain's unit counts as a build unit, but while its bash
    only waits (no step of more than one thread) tests may start."""
    chain_world(instance, ownership=False)
    r = guard(instance, "check")
    assert r.returncode == 0, r.stderr
    assert "oci-r26122-chain.service" in r.stdout


@pytest.mark.parametrize("world", ["genecall", "run-step", "rehearsal", "example", "chain"])
def test_c102_guard_refuses_beside_a_wide_step(instance: dict[str, str], world: str) -> None:
    if world == "example":  # a worked example of the release train (release_examples.sh): no run-step, no BIOBOX_THREADS
        units(instance, EX_UNIT, "oci-r26121-pipeline.service")
        wrap = ["/bin/sh", "-c", "unit=$1; shift; \"$@\"", "sh", EX_UNIT[: -len(".service")], "/usr/bin/ionice", "-c",
                "2", "-n", "0", "/usr/bin/singularity", "exec", "--cleanenv", "/x/bio-box.sif"]
        proc(instance, 700, ppid=1, cgroup=f"{USER_CG}/app.slice/{EX_UNIT}", argv=wrap + EX_SEARCH)
        proc(instance, 701, ppid=700, cgroup=f"{USER_CG}/app.slice/{EX_UNIT}", argv=EX_SEARCH)
        want = (EX_UNIT, "search hmm", "35 threads")
    elif world == "chain":  # the chain's ownership step, 12 readers
        chain_world(instance, ownership=True)
        want = ("oci-r26122-chain.service", "ownership", "12 threads")
    elif world == "genecall":
        build_world(instance, wide=True)
        want = ("o4-1.service", "O4.genecall.3", "8 threads")
    elif world == "run-step":  # the step's --threads in a run-step process of the release train
        units(instance, "c46-train-rel-2.service")
        proc(instance, 400, ppid=1, cgroup=f"{USER_CG}/app.slice/c46-train-rel-2.service",
             argv=["python", "-m", "biobox.cli", "run-step", "--profile", "p", "--root", "r", "--stage", "r26.12.2",
                   "--step", "cluster.nr50.prefilter", "--threads", "64", "--", "mmseqs", "prefilter"])
        want = ("c46-train-rel-2.service", "cluster.nr50.prefilter", "64 threads")
    else:  # a stage's rehearsal unit
        units(instance, "o4-rh-1.service")
        proc(instance, 500, ppid=1, cgroup=f"{USER_CG}/app.slice/o4-rh-1.service", argv=["python"],
             environ=("BIOBOX_THREADS=8", "BIOBOX_STAGING=/x/staging/O4.domains.0"))
        want = ("o4-rh-1.service", "O4.domains.0", "8 threads")
    r = guard(instance, "check")
    assert r.returncode == 3
    assert len(r.stderr.splitlines()) == 1, r.stderr
    assert all(w in r.stderr for w in want), r.stderr


def test_c102_guard_refuses_when_systemd_gives_no_answer(instance: dict[str, str]) -> None:
    Path(instance["FAKE"], "list_fail").write_text("")
    r = guard(instance, "check")
    assert r.returncode == 3
    assert len(r.stderr.splitlines()) == 1


@pytest.fixture
def shards(tmp_path: Path, instance: dict[str, str]) -> Path:
    """Two shard units of run T, both active."""
    tmp = tmp_path / "ci-tmp"
    tmp.mkdir()
    (tmp / "T.units").write_text("0 biobox-pytest-T-0.service\n1 biobox-pytest-T-1.service\n")
    Path(instance["FAKE"], "active").write_text("biobox-pytest-T-0.service\nbiobox-pytest-T-1.service\n")
    return tmp


def freezer(env: dict[str, str], unit: str) -> str:
    p = Path(env["FAKE"], "freezer", unit)
    return p.read_text().strip() if p.exists() else "running"


def test_c102_poll_freezes_the_shards_while_a_wide_step_runs_and_thaws_them_after(
        instance: dict[str, str], shards: Path) -> None:
    build_world(instance, wide=True)
    assert guard(instance, "poll", "T", str(shards)).returncode == 0
    assert [freezer(instance, f"biobox-pytest-T-{k}.service") for k in (0, 1)] == ["frozen", "frozen"]
    log = lines(shards / "T.guard.log")
    assert len(log) == 2 and all("froze biobox-pytest-T-" in ln and "O4.genecall.3" in ln for ln in log), log

    assert guard(instance, "poll", "T", str(shards)).returncode == 0  # still wide: nothing more to do
    assert len(lines(shards / "T.guard.log")) == 2

    shutil.rmtree(Path(instance["GUARD_PROC"]) / "102")  # the gene-call batch ended; the one-thread ingest runs on
    assert guard(instance, "poll", "T", str(shards)).returncode == 0
    assert [freezer(instance, f"biobox-pytest-T-{k}.service") for k in (0, 1)] == ["running", "running"]
    log = lines(shards / "T.guard.log")
    assert len(log) == 4 and all("thawed biobox-pytest-T-" in ln for ln in log[2:]), log

    calls = lines(Path(instance["FAKE"], "systemctl.log"))
    assert guard(instance, "poll", "T", str(shards)).returncode == 0
    new = lines(Path(instance["FAKE"], "systemctl.log"))[len(calls):]
    assert not [c for c in new if c.split()[1] in ("freeze", "thaw")], new


def test_c102_poll_holds_the_shards_when_systemd_gives_no_answer(instance: dict[str, str], shards: Path) -> None:
    Path(instance["FAKE"], "list_fail").write_text("")
    assert guard(instance, "poll", "T", str(shards)).returncode == 0
    assert freezer(instance, "biobox-pytest-T-0.service") == "frozen"


def test_c102_watch_ends_when_no_shard_is_active(instance: dict[str, str], shards: Path) -> None:
    Path(instance["FAKE"], "active").write_text("")
    r = guard(instance, "watch", "T", str(shards), "0")
    assert r.returncode == 0, r.stderr


@pytest.fixture
def launchable(tmp_path: Path, instance: dict[str, str]) -> dict:
    """A mirrored tree with 40 test files, an image file and its sha256, an empty ci-tmp."""
    dst = tmp_path / "dst"
    for k in range(40):
        p = dst / "tests" / f"r{k % 3}" / f"test_{k:02d}.py"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("")
    (dst / "tests" / "r0" / "helper.py").write_text("")  # not a test file
    image = tmp_path / "img.sif"
    image.write_bytes(b"image bytes")
    tmp = tmp_path / "ci-tmp"
    tmp.mkdir()
    return {"env": instance, "dst": dst, "image": image, "sha": hashlib.sha256(b"image bytes").hexdigest(), "tmp": tmp}


def launch(ld: dict, shards: str = "0", golden: str = "-", *pytest_args: str, sha: str | None = None,
           image: Path | None = None) -> subprocess.CompletedProcess:
    return guard(ld["env"], "launch", "T", str(ld["tmp"]), str(ld["dst"]), str(image or ld["image"]),
                 sha or ld["sha"], "biobox_backfill.slice", "32G", shards, golden, "--", *pytest_args)


def systemd_runs(env: dict[str, str]) -> list[list[str]]:
    text = Path(env["FAKE"], "systemd-run.log")
    if not text.exists():
        return []
    return [c.strip("\n").split("\n") for c in text.read_text().split("---\n") if c.strip()]


def test_c102_launch_starts_detached_shards_in_the_backfill_slice(launchable: dict) -> None:
    """All shards in one unit of the backfill slice, so that the unit's MemoryMax bounds them together; the slice
    itself is never changed: other work shares it (DEC-120's staging units, found there on 2026-12-11)."""
    env, tmp, dst = launchable["env"], launchable["tmp"], launchable["dst"]
    r = launch(launchable)
    assert r.returncode == 0, r.stderr
    calls = systemd_runs(env)
    assert len(calls) == 2  # the shards' unit, then the guard's watcher
    assert calls[0] == ["--user", "--unit=biobox-pytest-T", "--collect", "--quiet", "--slice=biobox_backfill.slice",
                        "-p", "MemoryMax=32G", "-p", "MemorySwapMax=0", "-p", "CPUWeight=idle",
                        "-p", "OOMScoreAdjust=1000", "-p", "IOSchedulingClass=idle", "sh", f"{tmp}/T.run.sh"], calls[0]
    assert "biobox-pytest-T.service" in r.stdout
    # 72 threads / 2 = 36, at most 32 shards, each started at once by the unit's script
    assert lines(tmp / "T.run.sh")[-33:] == [f"sh '{tmp}/T-{k}/run.sh' &" for k in range(32)] + ["wait"]
    files: list[str] = []
    for k in range(32):
        text = (tmp / f"T-{k}" / "run.sh").read_text()
        assert f"cd '{dst}'" in text
        assert (f"ionice -c 3 nice -n 19 singularity exec --cleanenv --env PYTHONPATH='{dst}/src' "
                "--env OMP_NUM_THREADS=2 --bind /tmp/if2453 --bind /sys/fs/cgroup:/sys/fs/cgroup:ro "
                f"--pwd '{dst}' '{launchable['image']}' python -m pytest -q -p no:cacheprovider "
                f"'--basetemp={tmp}/T-{k}/bt'") in text, text
        assert f"> '{tmp}/T-{k}/out.log' 2>&1" in text and f"echo $? > '{tmp}/T-{k}/rc'" in text
        files += [w.strip("'") for w in text.split() if w.startswith("'tests/")]
    want = sorted(str(p.relative_to(dst)) for p in dst.rglob("test_*.py"))
    assert sorted(files) == want and len(files) == len(set(files)) == 40
    watcher = calls[1]
    assert watcher[:5] == ["--user", "--unit=biobox-pytest-T-guard", "--collect", "--quiet",
                           "--slice=biobox_backfill.slice"]
    assert watcher[-4:] == [str(GUARD), "watch", "T", str(tmp)]
    assert lines(tmp / "T.units") == [f"{k} biobox-pytest-T.service" for k in range(32)]
    sc = lines(Path(env["FAKE"], "systemctl.log"))
    assert not [c for c in sc if "set-property" in c], sc


def test_c102_launch_leaves_the_shared_slice_as_it_is(launchable: dict) -> None:
    Path(launchable["env"]["FAKE"], "setprop_fail").write_text("")  # a set-property would fail: none is made
    r = launch(launchable)
    assert r.returncode == 0, r.stderr
    assert not [c for c in lines(Path(launchable["env"]["FAKE"], "systemctl.log")) if "set-property" in c]


@pytest.mark.parametrize("nproc, given, want", [("6", "0", 3), ("1", "0", 1), ("72", "5", 5)])
def test_c102_launch_shard_count(launchable: dict, nproc: str, given: str, want: int) -> None:
    launchable["env"]["FAKE_NPROC"] = nproc
    r = launch(launchable, given)
    assert r.returncode == 0, r.stderr
    assert len(systemd_runs(launchable["env"])) == 2
    assert len(lines(launchable["tmp"] / "T.units")) == want
    assert sum(ln.endswith("/run.sh' &") for ln in lines(launchable["tmp"] / "T.run.sh")) == want


def test_c102_launch_with_test_paths_runs_one_shard_with_the_arguments_as_given(launchable: dict, tmp_path: Path) -> None:
    env, tmp = launchable["env"], launchable["tmp"]
    r = launch(launchable, "8", "/tmp/if2453/golden", "tests/r0/test_x.py", "-k", "a and b", "it's")
    assert r.returncode == 0, r.stderr
    assert len(systemd_runs(env)) == 2
    # run the shard's script with the image's tools stubbed: the arguments must reach pytest unchanged
    bindir = tmp_path / "img_bin"
    bindir.mkdir()
    exe(bindir / "ionice", '#!/bin/sh\nshift 2\nexec "$@"\n')
    exe(bindir / "nice", '#!/bin/sh\nshift 2\nexec "$@"\n')
    exe(bindir / "singularity", '#!/bin/sh\nfor a in "$@"; do printf "%s\\n" "$a"; done\n')
    run_env = dict(env, PATH=f"{bindir}{os.pathsep}{env['PATH']}")
    assert subprocess.run(["sh", str(tmp / "T.run.sh")], env=run_env, timeout=60).returncode == 0  # the unit's script
    argv = lines(tmp / "T-0" / "out.log")
    assert argv[-4:] == ["tests/r0/test_x.py", "-k", "a and b", "it's"], argv
    assert "BIOBOX_GOLDEN_DIR=/tmp/if2453/golden" in argv
    assert (tmp / "T-0" / "rc").read_text().strip() == "0"


def test_c102_launch_refuses_another_image(launchable: dict) -> None:
    r = launch(launchable, sha="0" * 64)
    assert r.returncode == 4 and "sha256" in r.stderr
    r = launch(launchable, image=launchable["image"].with_name("missing.sif"))
    assert r.returncode == 4
    assert systemd_runs(launchable["env"]) == []


def test_c102_launch_refuses_beside_a_wide_step(launchable: dict) -> None:
    build_world(launchable["env"], wide=True)
    r = launch(launchable)
    assert r.returncode == 3
    assert len(r.stderr.splitlines()) == 1 and "O4.genecall.3" in r.stderr
    assert systemd_runs(launchable["env"]) == []


def test_c102_launch_refuses_while_an_earlier_run_of_the_name_is_active(launchable: dict) -> None:
    (launchable["tmp"] / "T.units").write_text("0 biobox-pytest-T-0.service\n")
    Path(launchable["env"]["FAKE"], "active").write_text("biobox-pytest-T-0.service\n")
    r = launch(launchable)
    assert r.returncode == 2 and "biobox-pytest-T-0.service" in r.stderr
    assert systemd_runs(launchable["env"]) == []


def test_c102_poll_and_status_with_every_shard_in_one_unit(instance: dict[str, str], tmp_path: Path) -> None:
    """As `launch` writes it: every shard's line names the one unit; it is frozen once, and a shard that ended is
    reported as ended while the others run on."""
    tmp = tmp_path / "ci-tmp"
    tmp.mkdir()
    (tmp / "T.units").write_text("".join(f"{k} biobox-pytest-T.service\n" for k in range(3)))
    for k in range(3):
        (tmp / f"T-{k}").mkdir()
        (tmp / f"T-{k}" / "out.log").write_text("..\n")
    (tmp / "T-0" / "out.log").write_text("...\n3 passed in 1.00s\n")
    (tmp / "T-0" / "rc").write_text("0\n")
    Path(instance["FAKE"], "active").write_text("biobox-pytest-T.service\n")
    build_world(instance, wide=True)
    assert guard(instance, "poll", "T", str(tmp)).returncode == 0
    assert freezer(instance, "biobox-pytest-T.service") == "frozen"
    assert len(lines(tmp / "T.guard.log")) == 1
    r = guard(instance, "status", "T", str(tmp))
    assert r.returncode == 75
    assert r.stdout.splitlines() == ["shard 0: 3 passed in 1.00s", "shard 1 (biobox-pytest-T.service): running, frozen",
                                     "shard 2 (biobox-pytest-T.service): running, frozen"]


def test_c102_status_reports_each_shard(instance: dict[str, str], tmp_path: Path) -> None:
    tmp = tmp_path / "ci-tmp"
    (tmp_path / "ci-tmp").mkdir()
    (tmp / "T.units").write_text("".join(f"{k} biobox-pytest-T-{k}.service\n" for k in range(3)))
    for k, rc, out in ((0, "0", "...\n3 passed in 1.00s\n"), (1, "1", "FAILED tests/x.py::t\n1 failed, 2 passed in 1.00s\n")):
        (tmp / f"T-{k}").mkdir()
        (tmp / f"T-{k}" / "out.log").write_text(out)
        (tmp / f"T-{k}" / "rc").write_text(rc + "\n")
    (tmp / "T-2").mkdir()
    (tmp / "T-2" / "out.log").write_text("....\n")
    Path(instance["FAKE"], "active").write_text("biobox-pytest-T-2.service\n")
    Path(instance["FAKE"], "freezer", "biobox-pytest-T-2.service").write_text("frozen\n")

    r = guard(instance, "status", "T", str(tmp))
    assert r.returncode == 75, r.stderr
    assert "shard 0: 3 passed in 1.00s" in r.stdout
    assert "shard 2 (biobox-pytest-T-2.service): running, frozen" in r.stdout

    Path(instance["FAKE"], "active").write_text("")
    r = guard(instance, "status", "T", str(tmp))
    assert r.returncode == 1
    assert "=== shard 1 FAILED ===" in r.stdout and "1 failed, 2 passed in 1.00s" in r.stdout
    assert "shard 2: ended without an exit status" in r.stdout

    (tmp / "T-1" / "rc").write_text("0\n")
    (tmp / "T-2" / "rc").write_text("0\n")
    (tmp / "T-2" / "out.log").write_text("....\n4 passed in 2.00s\n")
    r = guard(instance, "status", "T", str(tmp))
    assert r.returncode == 0, r.stdout
    assert r.stdout.splitlines() == ["shard 0: 3 passed in 1.00s", "shard 1: 1 failed, 2 passed in 1.00s",
                                     "shard 2: 4 passed in 2.00s"]
