"""Card A-39: the worked examples, and the CRISPR-Cas example's two searches, run concurrently in the release check.

Nothing here touches the pod or needs a pod tool (MinCED, MMseqs2, hmmsearch, singularity, systemd-run): every
example's `run.sh` (for `release_examples.sh`) and the launcher's `bb` and `tool` (for the CRISPR example's
`run.sh`) are stubs that append one `start`/`end` line per job to a shared log. Concurrency is shown by a barrier, not
by timing: a stub job that must overlap waits (polling, with a timeout) until its partner has started, and fails on
the timeout, so a serial run fails the test instead of passing slowly. Card A-39 (amended 2026-12-03): `THREADS` is
divided between concurrent jobs (at least 1 each), `MEM` never (memory is capped per scope, AGENTS 7.2).
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.covers("A-39", "E-11")  # ring R1 by its directory (tests/conftest.py)

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "scripts" / "release_examples.sh"
EXAMPLES = REPO / "examples"
NAMES = ["crispr_cas_neighbourhoods", "rnap"]
WAIT_S = "20"  # a stub's barrier timeout; a serial run fails after it

# One example's run.sh, as release_examples.sh sees it: log start and end, wait for every example to have started
# (STUB_BARRIER=1), then leave the example's committed results/observed.tsv as its observed.tsv (STUB_FAIL names an
# example that exits 2 and leaves none; STUB_STOP names one that writes ROOT/STOP before it ends).
STUB_EXAMPLE = r"""#!/bin/bash
set -eu
name=$(basename "$(cd "$(dirname "$0")" && pwd)")
echo "start $name THREADS=$THREADS MEM=$MEM UNIT=$UNIT" >> "$STUB_LOG"
touch "$STUB_DIR/started.$name"
if [ "${STUB_BARRIER:-0}" = 1 ]; then
  n=0
  t=0
  while :; do
    n=$(find "$STUB_DIR" -maxdepth 1 -name 'started.*' | wc -l)
    [ "$n" -lt "$STUB_N" ] || break
    t=$((t + 1))
    if [ "$t" -gt $((STUB_WAIT * 20)) ]; then
      echo "timeout $name" >> "$STUB_LOG"
      exit 3
    fi
    sleep 0.05
  done
fi
mkdir -p "$OUT"
if [ "${STUB_FAIL:-}" = "$name" ]; then
  echo "end $name" >> "$STUB_LOG"
  exit 2
fi
cp "$TREE/examples/$name/results/observed.tsv" "$OUT/observed.tsv"
[ "${STUB_STOP:-}" != "$name" ] || touch "$ROOT/STOP"
echo "end $name" >> "$STUB_LOG"
"""


def _tree(tmp_path: Path) -> Path:
    tree = tmp_path / "tree"
    shutil.copytree(EXAMPLES, tree / "examples", ignore=shutil.ignore_patterns("figures", "__pycache__"))
    for name in NAMES:
        (tree / "examples" / name / "run.sh").write_text(STUB_EXAMPLE)
    return tree


def _env(tmp_path: Path, tree: Path, out: Path, **extra: str) -> dict[str, str]:
    stub_dir = tmp_path / "stub"
    root = tmp_path / "root"
    stub_dir.mkdir(exist_ok=True)
    root.mkdir(exist_ok=True)
    env = {k: v for k, v in os.environ.items()
           if k not in ("RELEASE", "OUT", "TREE", "ROOT", "THREADS", "MEM", "EX_JOBS", "UNIT", "CAP")}
    env.update({"TREE": str(tree), "OUT": str(out), "ROOT": str(root), "PROFILE": "/nonexistent/p.yaml",
                "IMAGE": "/nonexistent/x.sif", "DIGEST": "sha256:" + "0" * 64, "RELEASE": "rN.3",
                "LOCAL_PYTHON": sys.executable, "STUB_LOG": str(tmp_path / "jobs.log"), "STUB_DIR": str(stub_dir),
                "STUB_N": str(len(NAMES)), "STUB_WAIT": WAIT_S, "THREADS": "16", "MEM": "64G"})
    env.update(extra)
    return env


def _run(env: dict[str, str], *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["bash", str(SCRIPT), *args, "rN.3"], env=env, capture_output=True, text=True, timeout=300)


def _events(log: Path) -> list[list[str]]:
    return [line.split() for line in log.read_text().splitlines()] if log.exists() else []


def _starts(events: list[list[str]]) -> dict[str, dict[str, str]]:
    return {e[1]: dict(kv.split("=", 1) for kv in e[2:]) for e in events if e[0] == "start"}


def _overlapped(events: list[list[str]], names: list[str]) -> bool:
    """Every one of `names` started before the first of them ended."""
    kinds = [(e[0], e[1]) for e in events if e[1] in names]
    first_end = next((k for k, (kind, _) in enumerate(kinds) if kind == "end"), len(kinds))
    return {n for kind, n in kinds[:first_end] if kind == "start"} == set(names)


def _serial(events: list[list[str]], names: list[str]) -> bool:
    kinds = [(e[0], e[1]) for e in events if e[1] in names]
    return kinds == [x for n in names for x in (("start", n), ("end", n))]


def _mask_started(note: str) -> str:
    return re.sub(r"started [^,]*, by", "started <masked>, by", note)


# (a) every example starts before the first ends; EX_JOBS=1 runs them one at a time; THREADS divided, MEM not


def test_a39_examples_start_together_by_default_with_threads_divided(tmp_path):
    tree, out = _tree(tmp_path), tmp_path / "out"
    env = _env(tmp_path, tree, out, STUB_BARRIER="1")
    p = _run(env)
    assert p.returncode == 0, p.stdout + p.stderr
    ev = _events(tmp_path / "jobs.log")
    assert not [e for e in ev if e[0] == "timeout"], ev
    assert _overlapped(ev, NAMES), ev
    starts = _starts(ev)
    assert {n: s["THREADS"] for n, s in starts.items()} == {n: "8" for n in NAMES}  # 16 between 2
    assert {n: s["MEM"] for n, s in starts.items()} == {n: "64G" for n in NAMES}  # per unit, never divided
    assert sum(int(s["THREADS"]) for s in starts.values()) <= 16
    assert len({s["UNIT"] for s in starts.values()}) == len(NAMES)  # unit prefixes stay unique
    assert "8 threads each" in p.stderr, p.stderr  # the split is logged, on stderr


def test_a39_ex_jobs_1_runs_the_examples_one_at_a_time_with_all_threads(tmp_path):
    tree, out = _tree(tmp_path), tmp_path / "out"
    p = _run(_env(tmp_path, tree, out, EX_JOBS="1"))
    assert p.returncode == 0, p.stdout + p.stderr
    ev = _events(tmp_path / "jobs.log")
    assert _serial(ev, NAMES), ev
    assert {n: (s["THREADS"], s["MEM"]) for n, s in _starts(ev).items()} == {n: ("16", "64G") for n in NAMES}


def test_a39_one_thread_each_at_least(tmp_path):
    tree, out = _tree(tmp_path), tmp_path / "out"
    p = _run(_env(tmp_path, tree, out, STUB_BARRIER="1", THREADS="1"))
    assert p.returncode == 0, p.stdout + p.stderr
    assert {s["THREADS"] for s in _starts(_events(tmp_path / "jobs.log")).values()} == {"1"}


@pytest.mark.parametrize("bad", ["0", "x", "-1", "2x"])  # empty means the default, as every ${X:-} knob here
def test_a39_a_bad_ex_jobs_is_a_usage_error(tmp_path, bad):
    tree, out = _tree(tmp_path), tmp_path / "out"
    p = _run(_env(tmp_path, tree, out, EX_JOBS=bad))
    assert p.returncode == 2, p.stdout + p.stderr
    assert "EX_JOBS" in p.stderr
    assert not (tmp_path / "jobs.log").exists()


def test_a39_the_dry_run_names_the_split(tmp_path):
    p = _run(_env(tmp_path, REPO, tmp_path / "out"), "--dry-run")
    assert p.returncode == 0, p.stdout + p.stderr
    for name in NAMES:
        assert re.search(rf"THREADS=8 \S*bash \S*examples/{name}/run\.sh", p.stdout), p.stdout
    assert not (tmp_path / "out").exists()


# (b) the same exit, summary.tsv and note.md serial or concurrent; one failure still checks the others


def test_a39_summary_and_note_are_the_same_serial_and_concurrent(tmp_path):
    tree, out = _tree(tmp_path), tmp_path / "out"
    serial = _run(_env(tmp_path, tree, out, EX_JOBS="1"))
    out.rename(tmp_path / "out_serial")
    shutil.rmtree(tmp_path / "stub")
    together = _run(_env(tmp_path, tree, out, STUB_BARRIER="1"))
    assert serial.returncode == together.returncode == 0, serial.stderr + together.stderr
    ref = tmp_path / "out_serial"
    assert (out / "summary.tsv").read_bytes() == (ref / "summary.tsv").read_bytes()
    a, b = (out / "note.md").read_text(), (ref / "note.md").read_text()
    assert _mask_started(a) == _mask_started(b)
    assert a.count("started ") == 1 and _mask_started(a) != a  # only the started timestamp is masked
    assert "16 threads" in a and "64G" in a  # the note names the totals


def test_a39_one_failing_example_still_checks_the_others_and_fails_the_run(tmp_path):
    tree, out = _tree(tmp_path), tmp_path / "out"
    p = _run(_env(tmp_path, tree, out, STUB_BARRIER="1", STUB_FAIL="rnap"))
    assert p.returncode == 1, p.stdout + p.stderr
    ev = _events(tmp_path / "jobs.log")
    assert _overlapped(ev, NAMES), ev
    rows = [line.split("\t") for line in (out / "summary.tsv").read_text().splitlines()[1:]]
    assert {r[5] for r in rows if r[0] == "rnap"} == {"missing"}
    assert {r[5] for r in rows if r[0] == "crispr_cas_neighbourhoods"} == {"ok"}
    assert (out / "checks" / "crispr_cas_neighbourhoods.txt").is_file()


# (c) a STOP file in ROOT stops new launches; the running ones are waited for


def test_a39_a_stop_file_stops_new_launches_after_the_running_ones_end(tmp_path):
    tree, out = _tree(tmp_path), tmp_path / "out"
    p = _run(_env(tmp_path, tree, out, EX_JOBS="1", STUB_STOP="crispr_cas_neighbourhoods"))
    assert p.returncode == 2, p.stdout + p.stderr
    assert "STOP" in p.stderr
    ev = _events(tmp_path / "jobs.log")
    assert [(e[0], e[1]) for e in ev] == [("start", NAMES[0]), ("end", NAMES[0])]
    assert not (out / "summary.tsv").exists()


# (d) the CRISPR example: both searches together, and the sum-* and flanks-* pairs, at half the threads each

PAIRS = [("search-tniq", "search-cas7f"), ("sum-tniq", "sum-cas7f"), ("flanks-tniq", "flanks-cas7f")]

# Appended to a copy of the real launcher: `bb` and `tool` replaced by recording stubs. A job of a pair waits (polling,
# with a timeout) until its partner has started. `bb` makes the files run.sh reads afterwards.
STUB_LAUNCH = r"""
partner() {
  case "$1" in
    search-tniq) echo search-cas7f ;; search-cas7f) echo search-tniq ;;
    sum-tniq) echo sum-cas7f ;; sum-cas7f) echo sum-tniq ;;
    flanks-tniq) echo flanks-cas7f ;; flanks-cas7f) echo flanks-tniq ;;
  esac
}

bb() {
  local name=$1 a prev="" outp="" t=0 other
  shift
  echo "start $name THREADS=$THREADS MEM=$MEM unit=$UNIT-$name-$$ args=$*" >> "$STUB_LOG"
  touch "$STUB_DIR/started.$name"
  other=$(partner "$name")
  if [ -n "$other" ]; then
    while [ ! -e "$STUB_DIR/started.$other" ]; do
      t=$((t + 1))
      if [ "$t" -gt $((STUB_WAIT * 20)) ]; then
        echo "timeout $name" >> "$STUB_LOG"
        die "$name: $other never started"
      fi
      sleep 0.05
    done
  fi
  for a in "$@"; do
    [ "$prev" = "--out" ] && outp=$a
    prev=$a
  done
  mkdir -p "$OUT/logs"
  case "$name" in
    search-*)
      echo "search run: $(printf '%s' "$name" | sha256sum | cut -c1-32)" > "$OUT/logs/$name.log"
      mkdir -p "$outp"
      printf '# tape_version\t"tv1"\n' > "$outp/neighbors.tsv" ;;
    flanks-*) mkdir -p "$outp" ;;
    *) [ -z "$outp" ] || printf 'check_id\tvalue\n' > "$outp" ;;
  esac
  echo "end $name" >> "$STUB_LOG"
  [ "$name" != "${STUB_FAIL:-}" ] || die "$name failed (stub)"
}

tool() {
  local log=$1 a prev=""
  shift
  echo "tool $1" >> "$STUB_LOG"
  for a in "$@"; do
    if [ "$prev" = "-o" ] && [ "$1" = hmmfetch ]; then
      printf 'HMMER3/f\nNAME  X\nGA    25.00 25.00;\n//\n' > "$a"
    fi
    [ "$prev" = "--tblout" ] && : > "$a"
    prev=$a
  done
  case "$*" in
    *oracle.py*) printf 'check_id\tvalue\n' ;;
    *check.py*) echo "check: stub ok" ;;
  esac
  return 0
}
"""


def _crispr_world(tmp_path: Path, **extra: str) -> tuple[Path, dict[str, str]]:
    tree = tmp_path / "tree"
    shutil.copytree(EXAMPLES, tree / "examples", ignore=shutil.ignore_patterns("figures", "__pycache__"))
    launch = tree / "examples" / "_shared" / "launch.sh"
    launch.write_text(launch.read_text() + STUB_LAUNCH)
    (tmp_path / "stub").mkdir()
    (tmp_path / "root").mkdir()
    pfam = tmp_path / "pfam" / "Pfam-A.hmm.gz"
    pfam.parent.mkdir()
    pfam.write_text("fake\n")
    env = {k: v for k, v in os.environ.items()
           if k not in ("RELEASE", "OUT", "TREE", "ROOT", "THREADS", "MEM", "UNIT", "CAP", "SEARCH_MEM_GB")}
    env.update({"TREE": str(tree), "OUT": str(tmp_path / "out"), "ROOT": str(tmp_path / "root"),
                "PROFILE": "/nonexistent/p.yaml", "IMAGE": "/nonexistent/x.sif", "DIGEST": "sha256:" + "0" * 64,
                "RELEASE": "rN.3", "PFAM": str(pfam), "STUB_LOG": str(tmp_path / "jobs.log"),
                "STUB_DIR": str(tmp_path / "stub"), "STUB_WAIT": WAIT_S, "THREADS": "16", "MEM": "64G"})
    env.update(extra)
    return tree / "examples" / "crispr_cas_neighbourhoods" / "run.sh", env


def _bb_starts(events: list[list[str]]) -> dict[str, str]:
    return {e[1]: " ".join(e[2:]) for e in events if e[0] == "start"}


def test_a39_crispr_runs_both_searches_and_the_pairs_together_at_half_the_threads(tmp_path):
    run_sh, env = _crispr_world(tmp_path)
    p = subprocess.run(["bash", str(run_sh)], env=env, capture_output=True, text=True, timeout=300)
    assert p.returncode == 0, p.stdout + p.stderr
    ev = _events(tmp_path / "jobs.log")
    assert not [e for e in ev if e[0] == "timeout"], ev
    for pair in PAIRS:
        assert _overlapped(ev, list(pair)), (pair, ev)
    starts = _bb_starts(ev)
    for name in ("search-tniq", "search-cas7f"):
        line = starts[name]
        assert "THREADS=8 MEM=64G " in line, line  # pod_run.sh --threads 8, --mem as the example's
        assert "--cpus 8 --mem-gb 62 --threads 8 " in line, line  # --mem-gb from MEM, as today (A-25b)
    for name in ("sum-tniq", "sum-cas7f"):
        assert "THREADS=8 MEM=64G " in starts[name], starts[name]
    for name in ("flanks-tniq", "flanks-cas7f"):
        assert "THREADS=8 MEM=64G " in starts[name] and "--threads 8 " in starts[name], starts[name]
    for name in ("find-tniq", "flanks-tniq-cas", "sql-checks", "seq-oracle"):
        assert "THREADS=16 MEM=64G " in starts[name], starts[name]  # the serial steps keep every thread
    units = [re.search(r"unit=(\S+)", line).group(1) for line in starts.values()]
    assert len(units) == len(set(units))


def test_a39_crispr_fails_when_one_search_fails_after_waiting_for_both(tmp_path):
    run_sh, env = _crispr_world(tmp_path, STUB_FAIL="search-cas7f")
    p = subprocess.run(["bash", str(run_sh)], env=env, capture_output=True, text=True, timeout=300)
    assert p.returncode != 0, p.stdout + p.stderr
    assert "search-cas7f" in p.stderr
    ev = _events(tmp_path / "jobs.log")
    assert ("end", "search-tniq") in [(e[0], e[1]) for e in ev], ev  # the other search was waited for
    assert not [e for e in ev if e[0] == "start" and not e[1].startswith(("find-", "search-"))], ev


def test_a39_crispr_fails_when_the_first_search_fails(tmp_path):
    run_sh, env = _crispr_world(tmp_path, STUB_FAIL="search-tniq")
    p = subprocess.run(["bash", str(run_sh)], env=env, capture_output=True, text=True, timeout=300)
    assert p.returncode != 0, p.stdout + p.stderr
    ev = _events(tmp_path / "jobs.log")
    assert ("end", "search-cas7f") in [(e[0], e[1]) for e in ev], ev
    assert not [e for e in ev if e[0] == "start" and e[1].startswith("sum-")], ev


# (3) release_train.sh step 7 logs the per-example split of the threads it sized


def test_a39_release_train_logs_the_per_example_split(tmp_path):
    sys.path.insert(0, str(Path(__file__).parent))
    import test_c46_release_train as c46  # the stubbed train world of card A-25

    drv, capture, work, env = c46._a25_make_train_world(tmp_path, mem_scope="750G", max_day=40, max_night=56)
    tree = Path(env["TREE"])
    for name in NAMES:
        (tree / "examples" / name).mkdir(parents=True)
        (tree / "examples" / name / "run.sh").write_text("#!/bin/bash\n")
        (tree / "examples" / name / "expected.tsv").write_text("check_id\tkind\texpected\n")
    (tree / "examples" / "_shared").mkdir()
    env["BIOBOX_TRAIN_NOW"] = "2026-11-24T14:00:00"  # day: the cap, 40
    got = subprocess.run(["bash", str(drv), "run", "--no-live-cpu"], env=env, capture_output=True, text=True,
                         timeout=120)
    assert got.returncode == 0, got.stdout + got.stderr
    line = next(ln for ln in (work / "driver.log").read_text().splitlines() if "examples: threads=" in ln)
    assert "threads=40 mem=64G" in line, line
    assert "2 examples, 2 at once, 20 threads each" in line, line
    ex_line = next(ln for ln in capture.read_text().splitlines() if ln.startswith("release_examples "))
    assert "THREADS=40 MEM=64G" in ex_line, ex_line  # the total goes to release_examples.sh, which splits it
