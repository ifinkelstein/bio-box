"""Ring R1: card A-41 — the release train verifies earlier releases in parallel, skips repeated verifies, and checks
the pack part plan at launch (AGENTS §4.3, §5.1, §7.2).

`release_train.sh` runs against stubs: `singularity` (so `bb_ro`), `systemd-run`, `systemctl`, `pod_run.sh` and
`release_examples.sh` are fakes that record their calls. The fake `release verify` holds each verify at a barrier
until as many verifies run at once as the driver may run (`min(J, verifies left in its batch)`), and records the most
it saw running, so a serial driver times out at the barrier and an unbounded one shows more than J at once.

The pack plan check (d) runs the real estimator of `biobox.search.pack` on the micro-S0 world (tests/r2) and its
verdict is compared with `pack.build_in_parts`' own refusal on the same fixture, budget and part count (the oracle).
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pytest

from biobox import profile
from biobox.l1 import igr
from biobox.search import pack

pytestmark = pytest.mark.covers("A-41", "C-46", "A-20", "W-35", "W-46")  # ring R1 by its directory

REPO = Path(__file__).resolve().parents[2]
BSP = REPO / "scripts" / "stress" / "build_stage_pod"
PACK_ID = "02dec8312fff239cfed68b255e02f60e"
EARLIER = ["r26.10.1", "r26.10.2", "r26.11.1"]

SYSTEMD_RUN = """#!/bin/sh
while [ $# -gt 0 ]; do
  case "$1" in --user|--scope|--quiet|--collect|--unit=*) shift ;; -p) shift 2 ;; *) break ;; esac
done
exec "$@"
"""
NICE = '#!/bin/sh\n[ "$1" = -n ] && shift 2\nexec "$@"\n'
NOOP = "#!/bin/sh\nexit 0\n"
INACTIVE = """#!/bin/sh
case "$*" in
  *is-active*) exit 3 ;;
  *show*-p*ActiveState*) echo inactive; exit 0 ;;
esac
exit 0
"""
SINGULARITY = """#!/bin/sh
echo "singularity $*" >> "$FAKE_LOG"
if [ -n "${FAKE_FAIL:-}" ] && echo "$*" | grep -Eq -- "$FAKE_FAIL"; then echo "fake failure: $*" >&2; exit 1; fi
case "$*" in
  *" release verify "*) exec "$REAL_PYTHON" "$FAKE_VERIFY" "$@" ;;
  *" - pack-plan "*)
    if [ "${FAKE_PACK_PLAN:-}" = real ]; then
      while [ $# -gt 0 ] && [ "$1" != python ]; do shift; done
      shift
      exec "$REAL_PYTHON" "$@"
    fi
    cat > /dev/null
    echo "fake pack plan: fits"; exit 0 ;;
  *"cli releases "*) echo "releases listed"; exit 0 ;;
  *train_plan.py*--json*) cat "$FAKE_PLAN"; exit 0 ;;
  *train_plan.py*) echo "Action: cut"; exit 0 ;;
  *train_est.py*) echo '{}'; exit 0 ;;
  *" pack verify "*) echo "pack verified"; exit 0 ;;
  *biobox.runstep*) echo "${FAKE_RUNSTEP:-}"; exit 0 ;;
esac
echo "RESULT: fake"
exit 0
"""
PYTHON3 = """#!/bin/sh
case "${2:-}" in -c|-) exec "$REAL_PYTHON" "$@" ;; esac
echo "python3 $*" >> "$FAKE_LOG"
if [ -n "${FAKE_FAIL:-}" ] && echo "$*" | grep -Eq -- "$FAKE_FAIL"; then echo "fake failure: $*" >&2; exit 1; fi
case "$*" in
  *train_check.py*)
    out=""; prev=""
    for a in "$@"; do [ "$prev" = "--out" ] && out=$a; prev=$a; done
    mkdir -p "$out"
    printf 'path\\tbytes\\tsha256\\nx\\t1\\tab\\n' > "$out/root_added.tsv"
    echo "# announcement" > "$out/announcement.md"
    echo "check ok" ;;
  *) echo '{}' ;;
esac
exit 0
"""
POD_RUN = f"""#!/bin/sh
log=""; unit=""; prof=""
while [ $# -gt 0 ]; do
  case "$1" in
    --log) log=$2; shift 2 ;;
    --profile) prof=$2; shift 2 ;;
    --*) shift 2 ;;
    *) unit=$1; shift; break ;;
  esac
done
echo "pod_run $unit $*" >> "$FAKE_LOG"
rel=""; prev=""
for a in "$@"; do [ "$prev" = "--release" ] && rel=$a; prev=$a; done
mkdir -p "$(dirname "$log")"
if [ "$1" = "pack" ] && [ "${{2:-}}" = "build" ]; then
  tmp_dir=$(awk -F': *' '/^tmp:/{{print $2; exit}}' "$prof")
  pdir="$tmp_dir/packs/release=$rel/{PACK_ID}"
  mkdir -p "$pdir"
  printf '{{"pack_id": "{PACK_ID}"}}\\n' > "$pdir/pack_manifest.json"
  if [ -n "${{FAKE_RECORD_PID:-}}" ]; then
    printf '{{"pack_id": "%s", "manifest_blake3": "ab"}}\\n' "$FAKE_RECORD_PID" > "$pdir/pack_verified.json"
  else
    printf '{{"ok": true}}\\n' > "$pdir/pack_verified.json"
  fi
  printf 'pack-payload\\n' > "$pdir/data.bin"
  echo "pack {PACK_ID} built" >> "$log"
fi
{{
  [ "$1" = "build-stage" ] && [ -n "$rel" ] && echo "build-stage: stage P1 and release $rel: all 9 steps done"
  echo "pod_run: $unit exited 0"
}} >> "$log"
exit 0
"""
EX = """#!/bin/sh
echo "release_examples $*" >> "$FAKE_LOG"
[ -n "${FAKE_FAIL:-}" ] && echo "release_examples" | grep -Eq -- "$FAKE_FAIL" && exit 1
exit 0
"""
# The fake `release verify` (module docstring). Its batch is the directory its stdout (verify-<R>.log) is written to.
VERIFY = """import os, sys, time
from pathlib import Path

args = sys.argv[1:]
rel = args[args.index("--release") + 1]
batch = os.path.basename(os.path.dirname(os.readlink("/proc/self/fd/1")))
J = int(os.environ.get("FAKE_J") or 0)
N = int(os.environ.get(f"FAKE_VN_{batch.replace('-', '_')}") or 0)
d = Path(os.environ["FAKE_VDIR"]) / batch
d.mkdir(parents=True, exist_ok=True)
(d / f"run.{rel}").touch()


def count(prefix):
    return sum(1 for p in d.iterdir() if p.name.startswith(prefix))


peak, deadline = 0, time.monotonic() + 8.0
while True:
    running, done = count("run."), count("done.")
    peak = max(peak, running)
    if not J or not N or running >= min(J, N - done):
        break
    if time.monotonic() > deadline:
        (d / f"timeout.{rel}").touch()
        break
    time.sleep(0.02)
peak = max(peak, count("run."))
(d / f"peak.{rel}").write_text(str(peak))
(d / f"done.{rel}").touch()
(d / f"run.{rel}").unlink()
if rel in (os.environ.get("FAKE_VFAIL") or "").split(","):
    print(f"release {rel}: NOT verified (fake)")
    sys.exit(1)
print(f"release {rel}: verified (stages S1, 1 files, 1 artifacts, manifest hash abc123)")
"""

PROFILE_KEYS = ("max_threads_night: 4\nmem_scope: 16G\ndurable: {d}/durable\nbulk: {d}/bulk\nnice_monolithic: 19\n"
                "nice_fanout: 19\nday_start_hour: 8\nday_end_hour: 20\nsmall_file_floor_bytes: 1000\n"
                "require_mem_cap: false\n")


def _plan(release="r26.11.2", stages=("S1", "P1"), earlier=EARLIER, latest="r26.11.1", nothing_new=False,
          new_stages=("P1",)):
    return {
        "release": release, "stages": list(stages), "new_stages": list(new_stages), "latest_release": latest,
        "nothing_new": nothing_new, "earlier_manifest_releases": list(earlier),
        "last_stage": {"stage": stages[-1], "depth": "called", "genomes": "g.json", "objects": "o.json",
                       "crispr": False},
    }


class World:
    def __init__(self, tmp: Path, cpu_min: int = 300, root_from: Path | None = None):
        self.tmp = tmp
        self.pod = tmp / "if2453"
        self.fake = tmp / "fakebin"
        self.bin = tmp / "bin"
        self.tree = tmp / "tree"
        self.root = self.pod / "r10" / "root"
        self.work = self.pod / "c46" / "train"
        self.host_tmp = self.pod / "bio-box"
        self.vdir = tmp / "verifies"
        self.log = tmp / "fake.log"
        for d in (self.fake, self.bin, self.tree / "scripts", self.tree / "profiles", self.host_tmp, self.vdir):
            d.mkdir(parents=True, exist_ok=True)
        if root_from is not None:
            shutil.copytree(root_from, self.root)
        for name, text in (("systemd-run", SYSTEMD_RUN), ("nice", NICE), ("sleep", NOOP),
                           ("systemctl", INACTIVE), ("singularity", SINGULARITY), ("python3", PYTHON3)):
            p = self.fake / name
            p.write_text(text)
            p.chmod(0o755)
        self.verify = tmp / "fake_verify.py"
        self.verify.write_text(VERIFY)
        (self.tree / "scripts" / "pod_run.sh").write_text(POD_RUN)
        (self.tree / "scripts" / "release_examples.sh").write_text(EX)
        self.profile = self.tree / "profiles" / "wilkcomp02.yaml"
        self.profile.write_text(f"tmp: {self.host_tmp}\nmax_threads_day: 4\ncpu_min_per_process: {cpu_min}\n"
                                + PROFILE_KEYS.format(d=self.pod))
        (self.root / "manifests").mkdir(parents=True, exist_ok=True)
        for r in EARLIER:
            (self.root / "manifests" / f"release={r}.json").write_text("{}\n")
        self.plan_file = tmp / "plan.json"
        self.set_plan(_plan())
        self.drv = self.bin / "release_train.sh"
        self.drv.write_text((BSP / "release_train.sh").read_text().replace("/tmp/if2453", str(self.pod)))
        for other in BSP.iterdir():
            link = self.bin / other.name
            if other.name != "release_train.sh" and not link.exists():
                link.symlink_to(other)
        self.log.write_text("")

    def set_plan(self, obj: dict) -> None:
        self.plan_file.write_text(json.dumps(obj))

    def publish_release(self, rel: str) -> None:
        rdir = self.root / "runs" / f"stage={rel}"
        rdir.mkdir(parents=True, exist_ok=True)
        (rdir / "cluster.step0.json").write_text('{"cpu_min": 1.0}\n')
        (self.root / "release_def" / f"release={rel}").mkdir(parents=True, exist_ok=True)
        (self.root / "manifests" / f"release={rel}.json").write_text("{}\n")

    def run(self, *args: str, **extra: str) -> subprocess.CompletedProcess:
        env = {
            **{k: v for k, v in os.environ.items()
               if k not in ("PACK_PARTS", "PACK_JOBS", "PACK_MEM", "EX_THREADS", "EX_MEM", "VERIFY_JOBS",
                            "BIOBOX_TRAIN_NOW", "REAL_ROOT", "PFAM", "PFAMDIR")},
            "PATH": f"{self.fake}:{os.environ['PATH']}",
            "PYTHONPATH": os.pathsep.join([str(REPO / "src"), *filter(None, [os.environ.get("PYTHONPATH")])]),
            "FAKE_LOG": str(self.log),
            "FAKE_PLAN": str(self.plan_file),
            "FAKE_VERIFY": str(self.verify),
            "FAKE_VDIR": str(self.vdir),
            "REAL_PYTHON": sys.executable,
            "TREE": str(self.tree),
            "ROOT": str(self.root),
            "WORK": str(self.work),
            "REAL_ROOT": str(self.tmp / "other_real_root"),
            "PFAMDIR": str(self.tmp / "no_pfam"),
            "PFAM": str(self.tmp / "no_pfam" / "Pfam-A.hmm.gz"),
            "START_MIN_GB": "0",
            "TMP_MIN_GB": "0",
            **extra,
        }
        return subprocess.run(["bash", str(self.drv), *args], env=env, capture_output=True, text=True, timeout=300)

    def calls(self) -> list[str]:
        return self.log.read_text().splitlines()

    def driver_log(self) -> list[str]:
        return (self.work / "driver.log").read_text().splitlines()

    def peaks(self, batch: str) -> tuple[int, list[str]]:
        d = self.vdir / batch
        peaks = [int(p.read_text()) for p in sorted(d.glob("peak.*"))]
        return max(peaks), sorted(p.name for p in d.glob("timeout.*"))


def _verify_lines(lines: list[str]) -> list[str]:
    return [ln.split(" ", 3)[3] for ln in lines if " verify r" in ln and ": exit " in ln]


# (a) earlier releases verified concurrently, at most VERIFY_JOBS at once ------------------------------------------


@pytest.mark.parametrize("extra,args,j", [
    ({}, ("--no-live-cpu",), 2),                     # default: min(releases, allowance 4 (profile) // 2) = 2
    ({"VERIFY_JOBS": "1"}, ("--no-live-cpu",), 1),   # explicit, serial
    ({"VERIFY_JOBS": "3"}, ("--no-live-cpu",), 3),   # explicit
    ({"FAKE_RUNSTEP": "6"}, (), 3),                  # default from the live allowance: min(3, 6 // 2) = 3
])
def test_a41_a_earlier_verifies_run_concurrently_at_most_verify_jobs(tmp_path, extra, args, j):
    w = World(tmp_path)
    got = w.run("run", *args, FAKE_J=str(j), FAKE_VN_before="3", FAKE_VN_after="4", **extra)
    assert got.returncode == 0, got.stdout + got.stderr
    for batch, n in (("before", 3), ("after", 4)):
        peak, timeouts = w.peaks(batch)
        assert timeouts == [], f"{batch}: verifies waited for {min(j, n)} at once and timed out: {timeouts}"
        assert peak == min(j, n), f"{batch}: at most {min(j, n)} verifies at once, saw {peak}"
    # the same log lines per release as the serial driver wrote, in the order of the releases
    lines = _verify_lines(w.driver_log())
    root = w.root
    want_before = [f"verify {r} ({root}): exit 0: release {r}: verified (stages S1, 1 files, 1 artifacts, "
                   "manifest hash abc123)" for r in EARLIER]
    want_after = [f"verify {r} ({root}): exit 0: release {r}: verified (stages S1, 1 files, 1 artifacts, "
                  "manifest hash abc123)" for r in ["r26.11.2", *EARLIER]]
    assert lines == want_before + want_after, lines
    assert (w.work / "DONE").read_text().split()[0] == "r26.11.2"
    assert not list(w.work.rglob(".verify-*")), "a verify's exit-status file was left behind"


def test_a41_a_a_failed_verify_fails_the_launch_as_before(tmp_path):
    w = World(tmp_path)
    got = w.run("run", "--no-live-cpu", FAKE_VFAIL="r26.10.2")
    assert got.returncode != 0
    assert "an earlier release did not verify before launch" in got.stderr, got.stderr
    lines = _verify_lines(w.driver_log())
    assert lines == [
        f"verify r26.10.1 ({w.root}): exit 0: release r26.10.1: verified (stages S1, 1 files, 1 artifacts, "
        "manifest hash abc123)",
        f"verify r26.10.2 ({w.root}): exit 1: release r26.10.2: NOT verified (fake)",
        f"verify r26.11.1 ({w.root}): exit 0: release r26.11.1: verified (stages S1, 1 files, 1 artifacts, "
        "manifest hash abc123)",
    ], lines
    assert not [c for c in w.calls() if c.startswith("pod_run ")]
    assert not (w.work / "DONE").exists()


# (b) a resume whose manifest is published skips the pre-build verify ----------------------------------------------


def test_a41_b_post_manifest_resume_skips_the_pre_build_verify(tmp_path):
    w = World(tmp_path)
    first = w.run("run", "--no-live-cpu", FAKE_FAIL="release_examples")
    assert first.returncode != 0, first.stdout + first.stderr
    w.publish_release("r26.11.2")
    w.set_plan(_plan(release="r26.11.3", earlier=[*EARLIER, "r26.11.2"], latest="r26.11.2", nothing_new=True,
                     new_stages=()))
    w.log.write_text("")

    got = w.run("run", "--no-live-cpu")
    assert got.returncode == 0, got.stdout + got.stderr
    assert "Action: resume r26.11.2" in got.stdout, got.stdout
    rdir = w.work / "resume-2"
    assert rdir.is_dir()
    assert not list(rdir.glob("verify-*.log")), "the pre-build verify ran on a resume whose manifest is published"
    verifies = [c for c in w.calls() if " release verify " in c]
    assert sorted(c.split("--release ")[1].split()[0] for c in verifies) == sorted([*EARLIER, "r26.11.2"]), verifies
    for r in EARLIER:  # one full verify remains, after the build, against the first launch's hashes
        assert (w.work / "after" / f"verify-{r}.log").is_file()
    assert any("skips the pre-build verify" in ln for ln in w.driver_log())
    assert (w.work / "DONE").read_text().split()[0] == "r26.11.2"


# (c) no second `pack verify` of a pack whose record names it --------------------------------------------------------


@pytest.mark.parametrize("record_pid,verifies", [(PACK_ID, 0), ("0" * 32, 2)])
def test_a41_c_pack_verify_skipped_when_the_record_names_the_pack(tmp_path, record_pid, verifies):
    w = World(tmp_path)
    got = w.run("run", "--no-live-cpu", REAL_ROOT=str(w.root), FAKE_RECORD_PID=record_pid)
    assert got.returncode == 0, got.stdout + got.stderr
    calls = [c for c in w.calls() if " pack verify " in c]
    assert len(calls) == verifies, calls
    promoted = w.host_tmp / "packs" / "release=r26.11.2" / PACK_ID / "pack_verified.json"
    assert promoted.is_file()
    if verifies == 0:
        assert sum("pack_verified.json names pack" in ln for ln in w.driver_log()) == 2, w.driver_log()
    assert f"--pack-id {PACK_ID}" in "\n".join(w.calls())
    assert (w.work / "DONE").read_text().split()[0] == "r26.11.2"


# (d) the pack part plan, from the existing estimator, before any verify ---------------------------------------------


@pytest.fixture(scope="module")
def micro_root(tmp_path_factory):
    """The micro-S0 world (tests/r2/test_micro_s0_l3.py) with its IGRs: a release `rS0.l3` over stage S0."""
    sys.path.insert(0, str(REPO / "tests" / "r2"))
    import test_micro_s0_l3 as micro

    d = tmp_path_factory.mktemp("a41micro")
    root = d / "root"
    circ = micro.build(root)
    igr.run(root, "S0", circ)
    return root, micro.REL


class Reached(Exception):
    """Raised by the stand-in part runner: the build in parts got past its refusal to the first launch."""


def _reach(*a, **k):
    raise Reached()


def _oracle(root: Path, rel: str, prof_path: Path, parts: int, tmp: Path) -> str | None:
    """`pack.build_in_parts`' own verdict on the same release, budget and part count: its refusal, or None."""
    try:
        pack.build_in_parts(root, rel, packs=tmp / "oracle_packs", prof=profile.load(prof_path), parts=parts,
                            jobs=1, run=_reach, allow=lambda t: 16)
    except Reached:
        return None
    except ValueError as e:
        return str(e)
    raise AssertionError("build_in_parts neither refused nor reached a launch")


def test_a41_d_pack_plan_refuses_over_budget_parts_before_any_verify(tmp_path, micro_root):
    src, rel = micro_root
    # every process of the micro world is estimated at about the start of a process (0.05 CPU-minutes), so only a
    # budget of 0 puts a planned process over it; the verdict is still the one build_in_parts gives
    w = World(tmp_path, cpu_min=0, root_from=src)
    w.set_plan(_plan(release=rel, stages=("S0",), new_stages=("S0",)))
    t0 = time.monotonic()
    got = w.run("run", "--no-live-cpu", FAKE_PACK_PLAN="real", PACK_PARTS="2")
    took = time.monotonic() - t0
    assert got.returncode != 0, got.stdout + got.stderr
    why = _oracle(w.root, rel, w.profile, 2, tmp_path)
    assert why is not None
    assert why in got.stderr, (why, got.stderr)
    calls = w.calls()
    assert [c for c in calls if " - pack-plan " in c], calls
    assert not [c for c in calls if " release verify " in c or "train_est.py" in c or c.startswith("pod_run ")], calls
    assert took < 60, took
    assert not (w.work / "before" / "listing.tsv").exists()


def test_a41_d_pack_plan_that_fits_runs_first_and_the_train_goes_on(tmp_path, micro_root):
    src, rel = micro_root
    w = World(tmp_path, cpu_min=300, root_from=src)
    w.set_plan(_plan(release=rel, stages=("S0",), new_stages=("S0",)))
    got = w.run("run", "--no-live-cpu", FAKE_PACK_PLAN="real", PACK_PARTS="2")
    assert got.returncode == 0, got.stdout + got.stderr
    assert _oracle(w.root, rel, w.profile, 2, tmp_path) is None
    calls = w.calls()
    plan_at = next(i for i, c in enumerate(calls) if " - pack-plan " in c)
    verify_at = next(i for i, c in enumerate(calls) if " release verify " in c)
    assert plan_at < verify_at, calls
    assert "--parts 2" in calls[plan_at], calls[plan_at]
    assert any(f"pack plan: release {rel}" in ln and "in 2 parts" in ln for ln in w.driver_log()), w.driver_log()


# (e) the PACK_PARTS default is 48 -----------------------------------------------------------------------------------


@pytest.mark.parametrize("extra,parts", [({}, "48"), ({"PACK_PARTS": "5"}, "5")])
def test_a41_e_pack_parts_default_48_and_overridable(tmp_path, extra, parts):
    w = World(tmp_path)
    got = w.run("run", "--no-live-cpu", **extra)
    assert got.returncode == 0, got.stdout + got.stderr
    calls = w.calls()
    build = next(c for c in calls if " pack build " in c)
    assert f"--parts {parts} " in build, build
    plan = next(c for c in calls if " - pack-plan " in c)
    assert f"--parts {parts} " in plan, plan
