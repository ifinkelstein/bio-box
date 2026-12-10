"""Ring R0: `ci` runs the suite in parts, one job each, cut by `scripts/test_shards.py` (card C-103).

The split must be deterministic (the same file list gives the same parts on any host and in any input order), put
every test file in exactly one part, and cover the whole suite: what pytest collects from `tests`. With no durations
file in the tree it cuts by file, as `scripts/pod_pytest.sh --shards` always did (file i of the sorted list goes to
part i mod N); with one it balances the parts by the recorded seconds (longest file first, to the lightest part).
`pod_pytest.sh --shards` uses the same split. The workflow runs one job per part and one final job that reads them
all; within a job the tests run in parallel (`pytest-xdist`, a file per worker), and the timing tests, marked
`serial` by `tests/conftest.py`, run after them alone.

`pod_pytest.sh` runs with `ssh` and `rsync` replaced by stubs: nothing leaves the host. The workflow file is not in
the test image (container/Dockerfile), so its check skips there.
"""

from __future__ import annotations

import importlib.util
import itertools
import json
import os
import random
import re
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

pytestmark = [pytest.mark.r0, pytest.mark.covers("C-103")]

ROOT = Path(__file__).resolve().parents[2]
HELPER = ROOT / "scripts" / "test_shards.py"
POD_PYTEST = ROOT / "scripts" / "pod_pytest.sh"
WORKFLOW = ROOT.joinpath(".github", "workflows", "ci.yml")  # not copied into the image: the check skips there
# the timing tests the card names, by function: they must run alone (`serial`), and nothing else in their files is
TIMING_FILES = ("tests/r2/test_scale_layout.py", "tests/r2/test_b83_genecall_long_in_processes.py",
                "tests/r2/test_synthworld_fusions.py")
SERIAL_PREFIXES = ("test_b38_", "test_b83_", "test_micro_fusions_runtime_")


def _load():
    assert HELPER.is_file(), f"{HELPER.relative_to(ROOT)} does not exist"
    spec = importlib.util.spec_from_file_location("c103_test_shards", HELPER)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def shards():
    return _load()


def oracle_files(root: Path) -> list[str]:
    """The files pytest collects from `tests` by its default `python_files` (pyproject.toml sets none), found by a
    separate glob: hidden directories and `__pycache__` left out."""
    out: set[str] = set()
    for pattern in ("test_*.py", "*_test.py"):
        for p in (root / "tests").rglob(pattern):
            rel = p.relative_to(root)
            if not any(part.startswith(".") or part == "__pycache__" for part in rel.parts):
                out.add(rel.as_posix())
    return sorted(out)


def round_robin(files: list[str], n: int) -> list[list[str]]:
    """pod_pytest.sh's cut before card C-103: file i of the sorted list to part i mod n (written out separately)."""
    parts: list[list[str]] = [[] for _ in range(n)]
    for i, f in enumerate(sorted(files)):
        parts[i % n].append(f)
    return parts


def check_partition(parts: list[list[str]], files: list[str], n: int) -> None:
    assert len(parts) == n
    flat = [f for p in parts for f in p]
    assert len(flat) == len(set(flat)), "a file is in two parts"
    assert sorted(flat) == sorted(set(files)), "the parts are not the whole list"


def write_tree(root: Path, names: list[str]) -> None:
    for name in names:
        p = root / name
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("def test_x():\n    pass\n")


# --- the split ------------------------------------------------------------------------------------------------------


def test_the_tree_lists_the_files_pytest_collects(shards):
    files = shards.list_test_files(ROOT)
    assert files == oracle_files(ROOT)
    assert "tests/r2/probe_b30_ingest_1000x.py" not in files  # not a test file: pytest leaves it out
    got = subprocess.run([sys.executable, "-m", "pytest", "--collect-only", "-q", "-p", "no:cacheprovider", "tests"],
                         cwd=ROOT, capture_output=True, text=True, timeout=900)
    assert got.returncode == 0, got.stdout[-3000:] + got.stderr[-3000:]
    collected = {line.split("::", 1)[0] for line in got.stdout.splitlines() if "::" in line}
    assert collected, got.stdout[-2000:]
    assert collected <= set(files), sorted(collected - set(files))


@pytest.mark.parametrize("n", [1, 2, 3, 7, 8, 13])
def test_every_file_of_the_tree_is_in_exactly_one_part(shards, n):
    files = shards.list_test_files(ROOT)
    check_partition(shards.split(files, n), files, n)


def test_without_durations_the_cut_is_by_file_as_pod_pytest_cut_it(shards):
    files = shards.list_test_files(ROOT)
    for n in (1, 2, 8):
        assert shards.split(files, n) == round_robin(files, n)


def test_the_parts_do_not_depend_on_the_input_order(shards):
    files = shards.list_test_files(ROOT)
    rng = random.Random(103)
    durations = {f: round(rng.uniform(0.1, 300.0), 2) for f in files[::2]}  # half recorded, half not
    want_plain, want_timed = shards.split(files, 8), shards.split(files, 8, durations)
    for _ in range(5):
        shuffled = files[:]
        rng.shuffle(shuffled)
        assert shards.split(shuffled, 8) == want_plain
        assert shards.split(shuffled + shuffled[:3], 8, dict(reversed(list(durations.items())))) == want_timed


def best_makespan(weights: list[float], n: int) -> float:
    """The least possible largest part, by trying every assignment (small inputs only)."""
    best = float("inf")
    for assign in itertools.product(range(n), repeat=len(weights)):
        loads = [0.0] * n
        for w, k in zip(weights, assign):
            loads[k] += w
        best = min(best, max(loads))
    return best


def test_durations_balance_the_parts_within_the_bound_of_longest_first(shards):
    """Longest file first to the lightest part keeps the largest part within (4/3 - 1/(3n)) of the best possible
    (Graham 1969); the best is found by trying every assignment."""
    rng = random.Random(7)
    for _ in range(40):
        n = rng.randint(2, 3)
        k = rng.randint(n, 7)
        files = [f"tests/r1/test_{i:02d}.py" for i in range(k)]
        durations = {f: float(rng.randint(1, 100)) for f in files}
        parts = shards.split(files, n, durations)
        check_partition(parts, files, n)
        got = max(sum(durations[f] for f in p) for p in parts)
        best = best_makespan([durations[f] for f in files], n)
        assert got <= (4 / 3 - 1 / (3 * n)) * best + 1e-9, (durations, parts)


def test_a_long_file_gets_a_part_of_its_own(shards):
    files = [f"tests/r1/test_{c}.py" for c in "abcdefg"]
    durations = {f: 1.0 for f in files} | {"tests/r1/test_g.py": 100.0}
    parts = shards.split(files, 3, durations)
    assert ["tests/r1/test_g.py"] in parts
    assert parts != round_robin(files, 3)


def test_a_file_without_a_recorded_time_counts_as_the_mean(shards):
    files = ["tests/r1/test_a.py", "tests/r1/test_b.py", "tests/r1/test_new.py"]
    durations = {"tests/r1/test_a.py": 10.0, "tests/r1/test_b.py": 2.0, "tests/r1/test_gone.py": 500.0}
    # the mean of the recorded files that exist (6.0): a 10, then new 6 to the empty part, then b 2 to new's part
    assert shards.split(files, 2, durations) == [["tests/r1/test_a.py"], ["tests/r1/test_b.py", "tests/r1/test_new.py"]]


@pytest.mark.parametrize("n", [0, -1])
def test_a_part_count_under_one_is_refused(shards, n):
    with pytest.raises(ValueError):
        shards.split(["tests/r1/test_a.py"], n)


# --- the command line -----------------------------------------------------------------------------------------------


def run_helper(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(HELPER), *args], capture_output=True, text=True, timeout=60)


def test_the_command_prints_a_part_on_one_line_and_an_empty_part_as_nothing(tmp_path):
    names = ["tests/r0/test_a.py", "tests/r1/test_b.py", "tests/r2/test_c.py", "tests/r2/sub/test_d.py",
             "tests/r1/helper.py", "tests/r2/probe_x.py", "tests/.hidden/test_h.py", "tests/r1/e_test.py"]
    write_tree(tmp_path, names)
    files = sorted(["tests/r0/test_a.py", "tests/r1/test_b.py", "tests/r2/test_c.py", "tests/r2/sub/test_d.py",
                    "tests/r1/e_test.py"])
    seen = []
    for k in range(7):
        got = run_helper("--root", str(tmp_path), "--parts", "7", "--part", str(k))
        assert got.returncode == 0, got.stderr
        if k < len(files):
            assert got.stdout == files[k] + "\n"
            seen.append(got.stdout.strip())
        else:
            assert got.stdout == ""
    assert sorted(seen) == files
    got = run_helper("--root", str(tmp_path), "--parts", "2", "--part", "0")
    assert got.stdout == " ".join(files[0::2]) + "\n"


def test_the_command_reads_the_durations_file_of_the_tree(tmp_path, shards):
    names = [f"tests/r1/test_{c}.py" for c in "abcdefg"]
    write_tree(tmp_path, names)
    durations = {f: 1.0 for f in names} | {"tests/r1/test_g.py": 100.0}
    (tmp_path / shards.DURATIONS).write_text(json.dumps(durations))
    want = shards.split(names, 3, durations)
    assert want != round_robin(names, 3)
    for k in range(3):
        got = run_helper("--root", str(tmp_path), "--parts", "3", "--part", str(k))
        assert got.returncode == 0, got.stderr
        assert got.stdout.split() == want[k]


@pytest.mark.parametrize("bad", ["tests/r1/test_a b.py", "tests/r1/test_$(x).py", "tests/r1/test_a;b.py"])
def test_a_path_a_shell_would_split_or_run_is_refused(tmp_path, bad):
    write_tree(tmp_path, ["tests/r1/test_ok.py", bad])
    got = run_helper("--root", str(tmp_path), "--parts", "2", "--part", "0")
    assert got.returncode == 2 and got.stdout == "", got.stdout
    assert bad in got.stderr


@pytest.mark.parametrize("args", [["--parts", "0", "--part", "0"], ["--parts", "2", "--part", "2"],
                                  ["--parts", "2", "--part", "-1"]])
def test_a_part_outside_the_count_is_refused(tmp_path, args):
    write_tree(tmp_path, ["tests/r1/test_a.py"])
    got = run_helper("--root", str(tmp_path), *args)
    assert got.returncode == 2 and got.stdout == ""
    assert "test_shards:" in got.stderr and "part" in got.stderr, got.stderr


def test_durations_are_read_from_junit_reports(tmp_path, shards):
    """`ci` keeps each part's JUnit report; `test_shards.py durations` sums them into seconds per file, the form of
    the durations file. xunit2 names a test by its module's dotted path, a class after it when there is one."""
    names = ["tests/r1/test_a.py", "tests/r2/test_b.py", "tests/r2/test_b_more.py"]
    write_tree(tmp_path, names)
    (tmp_path / "par.xml").write_text(
        '<?xml version="1.0" encoding="utf-8"?><testsuites><testsuite name="pytest">'
        '<testcase classname="tests.r1.test_a" name="test_one" time="1.25"/>'
        '<testcase classname="tests.r1.test_a.TestGroup" name="test_two" time="0.75"/>'
        '<testcase classname="tests.r2.test_b_more" name="test_three" time="4.0"/>'
        '<testcase classname="tests.r9.test_gone" name="test_four" time="9.0"/>'
        "</testsuite></testsuites>")
    (tmp_path / "ser.xml").write_text(
        '<?xml version="1.0" encoding="utf-8"?><testsuites><testsuite name="pytest">'
        '<testcase classname="tests.r2.test_b" name="test_five" time="3.5"/>'
        '<testcase classname="tests.r2.test_b" name="test_six[x]" time="0.5"/>'
        "</testsuite></testsuites>")
    got = run_helper("durations", "--root", str(tmp_path), str(tmp_path / "par.xml"), str(tmp_path / "ser.xml"))
    assert got.returncode == 0, got.stderr
    assert json.loads(got.stdout) == {"tests/r1/test_a.py": 2.0, "tests/r2/test_b.py": 4.0,
                                      "tests/r2/test_b_more.py": 4.0}
    assert got.stdout == json.dumps(json.loads(got.stdout), indent=1, sort_keys=True) + "\n"


def warning_modules(root: Path) -> list[str]:
    """Module names of the test files that define a warning class (read by AST): what xdist's controller imports to
    rebuild a warning a worker sends it (`unserialize_warning_message`). Actions run 48463497526 (card C-103's first):
    `ModuleNotFoundError: No module named 'test_micro_s0_search'` in the controller, then the worker's node down."""
    import ast

    out = []
    for p in sorted((root / "tests").rglob("test_*.py")):
        for node in ast.walk(ast.parse(p.read_text())):
            if isinstance(node, ast.ClassDef) and any(
                    (b.attr if isinstance(b, ast.Attribute) else getattr(b, "id", "")).endswith("Warning")
                    for b in node.bases):
                out.append(p.stem)
                break
    return out


def test_the_controller_path_imports_every_test_module_that_defines_a_warning(tmp_path):
    """`ci` gives the xdist controller the test files' directories on PYTHONPATH (`test_shards.py pythonpath`), as
    pytest's import mode gives each worker the directory of the files it imports: a warning of a class defined in a
    test module then reaches the controller instead of ending the run. Without them the import fails (the control)."""
    names = warning_modules(ROOT)
    assert {"test_micro_s0_search", "test_runstep"} <= set(names), names
    got = run_helper("pythonpath", "--root", str(ROOT))
    assert got.returncode == 0, got.stderr
    path = got.stdout.strip()
    dirs = path.split(os.pathsep)
    assert dirs == sorted(set(dirs)) and all(Path(d).is_absolute() and Path(d).is_dir() for d in dirs), dirs
    conftests = [p for p in (ROOT / "tests").rglob("conftest.py") if ".hypothesis" not in p.parts]
    assert set(dirs) == {str((ROOT / f).parent.resolve()) for f in oracle_files(ROOT)} | {
        str(p.parent.resolve()) for p in conftests}
    assert str((ROOT / "tests").resolve()) in dirs  # tests/conftest.py's: the `oracles` package the modules import
    code = "import importlib, sys\nfor n in sys.argv[1:]:\n    importlib.import_module(n)\n"
    base = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    for name in names:
        without = subprocess.run([sys.executable, "-c", code, name], cwd=tmp_path, env=base, capture_output=True,
                                 text=True, timeout=300)
        assert without.returncode != 0 and f"No module named '{name}'" in without.stderr, (name, without.stderr)
    with_path = subprocess.run([sys.executable, "-c", code, *names], cwd=tmp_path, capture_output=True, text=True,
                               env={**base, "PYTHONPATH": os.pathsep.join([path, str(ROOT / "src")])}, timeout=300)
    assert with_path.returncode == 0, with_path.stderr[-3000:]


def test_ci_gives_the_parallel_pass_the_test_directories():
    if not WORKFLOW.is_file():
        pytest.skip("the workflow is not in the image: this check runs from a checkout")
    run = "\n".join(s.get("run", "") for j in yaml.safe_load(WORKFLOW.read_text())["jobs"].values()
                    for s in j.get("steps", []))
    assert re.search(r'PYTHONPATH="\$\(uv run python scripts/test_shards\.py pythonpath --root "\$PWD"\)" '
                     r'uv run pytest -q -n "\$BIOBOX_CI_WORKERS"', run), run


# --- pod_pytest.sh --------------------------------------------------------------------------------------------------


def test_pod_pytest_cuts_its_shards_with_the_shared_split(tmp_path, shards):
    """Card C-103 (3): `pod_pytest.sh --shards N` runs part k of `test_shards.py` as shard k; a durations file in the
    tree is read as `ci` reads it. Its output stays one summary line per shard."""
    tree = tmp_path / "tree"
    names = [f"tests/r1/test_{c}.py" for c in "abcdefg"] + ["tests/r1/helper.py"]
    write_tree(tree, names)
    durations = {f"tests/r1/test_{c}.py": 1.0 for c in "abcdef"} | {"tests/r1/test_g.py": 100.0}
    (tree / shards.DURATIONS).write_text(json.dumps(durations))
    want = shards.split(shards.list_test_files(tree), 3, durations)
    assert want != round_robin(shards.list_test_files(tree), 3)

    stubs = tmp_path / "bin"
    stubs.mkdir()
    log = tmp_path / "ssh.log"
    (stubs / "ssh").write_text(f'#!/bin/sh\nfor a in "$@"; do last=$a; done\nprintf "%s\\n" "$last" >> "{log}"\n'
                               'echo "1 passed in 0.01s"\n')
    (stubs / "rsync").write_text("#!/bin/sh\nexit 0\n")
    for stub in stubs.iterdir():
        stub.chmod(0o755)
    (stubs / "python3").symlink_to(sys.executable)
    env = {**os.environ, "PATH": f"{stubs}:{os.environ['PATH']}", "BIOBOX_TREE": str(tree), "BIOBOX_POD_CI": "/ci"}
    env.pop("BIOBOX_POD_JUMP", None)
    got = subprocess.run(["sh", str(POD_PYTEST), "T", "--shards", "3"], env=env, capture_output=True, text=True,
                         timeout=120)
    assert got.returncode == 0, got.stdout + got.stderr
    runs = {}
    for line in log.read_text().splitlines():
        m = re.search(r"--basetemp=/tmp/if2453/ci-tmp/T-(\d+) (.*)$", line)
        if m:
            runs[int(m.group(1))] = m.group(2).split()
    assert runs == {k: part for k, part in enumerate(want) if part}
    assert [ln for ln in got.stdout.splitlines() if ln.startswith("shard ")] == [
        f"shard {k}: 1 passed in 0.01s" for k in sorted(runs)]


# --- the workflow and the serial tests ------------------------------------------------------------------------------


def test_ci_runs_every_part_in_parallel_and_one_final_job_reads_them():
    if not WORKFLOW.is_file():
        pytest.skip("the workflow is not in the image: this check runs from a checkout")
    wf = yaml.safe_load(WORKFLOW.read_text())
    jobs = wf["jobs"]
    matrix_jobs = [j for j, spec in jobs.items() if "part" in (spec.get("strategy") or {}).get("matrix", {})]
    assert len(matrix_jobs) == 1, matrix_jobs
    mj = matrix_jobs[0]
    spec = jobs[mj]
    parts = int(wf["env"]["BIOBOX_CI_PARTS"])
    assert spec["strategy"]["matrix"]["part"] == list(range(parts))
    assert spec["strategy"]["fail-fast"] is False
    run = "\n".join(s.get("run", "") for s in spec["steps"])
    assert "scripts/test_shards.py" in run and '--parts "$BIOBOX_CI_PARTS"' in run, run
    assert '--part "$BIOBOX_CI_PART"' in run, run
    assert re.search(r"pytest .*-n \"\$BIOBOX_CI_WORKERS\" --dist loadfile -m \"not serial\"", run), run
    assert re.search(r"pytest .*-m serial", run), run
    assert "uv sync --python 3.14" in run
    final = [j for j, s in jobs.items() if j != mj and mj in ([s["needs"]] if isinstance(s.get("needs"), str)
                                                                    else s.get("needs", []))]
    assert len(final) == 1 and len(jobs) == 2, (final, list(jobs))
    fj = jobs[final[0]]
    assert "always()" in fj["if"]
    assert f"needs.{mj}.result" in json.dumps(fj)


def env_readers(name: str) -> list[str]:
    """Files of the tree (scripts, src, examples, tests) that read the environment variable `name`: `$NAME` or
    `${NAME...}` in a shell script, `environ["NAME"]`, `environ.get("NAME"` or `getenv("NAME"` in Python."""
    shell = re.compile(rf"\$\{{?{re.escape(name)}\b")
    py = re.compile(rf"""(?:environ\s*\[\s*|environ\.get\(\s*|getenv\(\s*)["']{re.escape(name)}["']""")
    out = []
    for top in ("scripts", "src", "examples", "tests"):
        for p in sorted((ROOT / top).rglob("*")):
            if p.suffix not in (".sh", ".py") or p.resolve() == Path(__file__).resolve() or not p.is_file():
                continue
            text = p.read_text(errors="replace")
            if (shell if p.suffix == ".sh" else py).search(text) or (p.suffix == ".py" and shell.search(text)):
                out.append(p.relative_to(ROOT).as_posix())
    return out


def test_no_variable_ci_sets_is_read_by_the_code_its_tests_run():
    """Every test of a part inherits the workflow's and the job's `env`. Run 48472573335 set `PARTS=8`, which
    scripts/stress/build_stage_pod/release_train.sh reads (`PARTS=${PARTS:-}`, then `--cluster-parts`): the resume
    tests of A-27 and A-42 then saw a command that differed from their first launch's."""
    if not WORKFLOW.is_file():
        pytest.skip("the workflow is not in the image: this check runs from a checkout")
    wf = yaml.safe_load(WORKFLOW.read_text())
    names = set(wf.get("env") or {})
    for job in wf["jobs"].values():
        names |= set(job.get("env") or {})
        for step in job.get("steps", []):
            names |= set(step.get("env") or {})
    assert names
    read = {n: env_readers(n) for n in sorted(names)}
    assert not {n: files for n, files in read.items() if files}, read
    assert env_readers("PARTS"), "the reader search finds nothing: release_train.sh reads PARTS"


def test_the_timing_tests_are_marked_serial_and_nothing_else_in_their_files():
    def collect(*marker: str) -> set[str]:
        got = subprocess.run([sys.executable, "-m", "pytest", "--collect-only", "-q", "-p", "no:cacheprovider",
                              *marker, *TIMING_FILES], cwd=ROOT, capture_output=True, text=True, timeout=600)
        assert got.returncode in (0, 5), got.stdout[-3000:] + got.stderr[-3000:]
        return {re.sub(r"\[.*$", "", line.split("::")[-1]) for line in got.stdout.splitlines() if "::" in line}

    every, serial, rest = collect(), collect("-m", "serial"), collect("-m", "not serial")
    want = {name for name in every if name.startswith(SERIAL_PREFIXES)}
    assert {"test_b38_many_anchor_partners_of_is_no_slower_than_the_join",
            "test_b83_timing_wall_time_falls_with_workers_in_processes_not_in_threads",
            "test_micro_fusions_runtime_within_budget"} <= want
    assert serial == want
    assert rest == every - want
    markers = subprocess.run([sys.executable, "-m", "pytest", "--markers", "-p", "no:cacheprovider"], cwd=ROOT,
                             capture_output=True, text=True, timeout=120)
    assert "@pytest.mark.serial:" in markers.stdout
