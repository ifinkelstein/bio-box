#!/usr/bin/env python3
"""Cut the test files into parts: one per `ci` job, one per `scripts/pod_pytest.sh --shards` process (card C-103).

    python3 scripts/test_shards.py [--root DIR] --parts N --part K [--durations FILE]
        prints the test files of part K (0 <= K < N) on one line, separated by spaces; nothing for an empty part
    python3 scripts/test_shards.py durations [--root DIR] JUNIT.xml...
        prints seconds per test file, summed from pytest JUnit reports, as JSON: the form of the durations file
    python3 scripts/test_shards.py pythonpath [--root DIR]
        prints the absolute directories of the test files and of the conftest files, sorted, joined by the path separator: `ci` puts them on
        PYTHONPATH of the parallel pass, so that the pytest-xdist controller, which collects nothing, can import a
        test module the workers imported. A worker sends it each warning with the module of the warning's class
        (two test modules define one, `C16PeakEvidence`), and the controller imports that module to rebuild it;
        the first run of the matrix ended there (Actions run 48463497526).

The test files are those pytest collects from `tests` by its default `python_files` (`test_*.py`, `*_test.py`;
pyproject.toml sets no other), hidden directories and `__pycache__` left out, as paths relative to the root. The cut
is deterministic: the same file list gives the same parts on any host and in any input order (the list is sorted by
code point, never by locale). Every file is in exactly one part.

- With no durations file, file i of the sorted list goes to part i mod N: the cut `pod_pytest.sh --shards` made
  before this script.
- With one (`tests/ci_durations.json` under the root, or `--durations`), a JSON object {path: seconds}, the files go
  longest first to the part with the least seconds so far (the lowest-numbered part on a tie); a file the object does
  not name counts as the mean of the files it names. Each part is then listed in sorted order.

A path with a character outside letters, digits and `_ . / -` is refused (exit 2): the parts are put unquoted on a
pytest command line, and on the pod into a remote shell command. Standard library only, Python 3.9 or later: it runs
on the laptop under `pod_pytest.sh`, on a GitHub runner, and in the image.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

DURATIONS = "tests/ci_durations.json"  # relative to the root; read when it exists
PATTERNS = ("test_*.py", "*_test.py")  # pytest's default python_files
SAFE = re.compile(r"[A-Za-z0-9_./-]+")


class Refused(Exception):
    """A request the script will not serve; main() prints it and exits 2."""


def list_test_files(root: Path) -> list[str]:
    """The test files under `root/tests`, relative to `root`, sorted by code point."""
    root = Path(root)
    out: set[str] = set()
    for pattern in PATTERNS:
        for p in (root / "tests").rglob(pattern):
            rel = p.relative_to(root)
            if p.is_file() and not any(part.startswith(".") or part == "__pycache__" for part in rel.parts[:-1]):
                out.add(rel.as_posix())
    bad = sorted(f for f in out if not SAFE.fullmatch(f))
    if bad:
        raise Refused(f"a test file name a shell would split or run: {bad}")
    return sorted(out)


def read_durations(path: Path) -> dict[str, float]:
    data = json.loads(Path(path).read_text())
    if not isinstance(data, dict):
        raise Refused(f"{path}: not a JSON object of path to seconds")
    out: dict[str, float] = {}
    for k, v in data.items():
        if not isinstance(v, (int, float)) or isinstance(v, bool) or not math.isfinite(v) or v < 0:
            raise Refused(f"{path}: {k}: {v!r} is not a number of seconds")
        out[str(k)] = float(v)
    return out


def split(files: list[str], parts: int, durations: dict[str, float] | None = None) -> list[list[str]]:
    """`files` cut into `parts` lists, every file in exactly one; by file, or balanced by `durations`."""
    if parts < 1:
        raise ValueError(f"parts must be at least 1, not {parts}")
    files = sorted(set(files))
    known = [durations[f] for f in files if f in durations] if durations else []
    if not known:
        return [files[k::parts] for k in range(parts)]
    default = math.fsum(known) / len(known)
    weight = {f: durations.get(f, default) for f in files}
    out: list[list[str]] = [[] for _ in range(parts)]
    loads = [0.0] * parts
    for f in sorted(files, key=lambda f: (-weight[f], f)):
        k = min(range(parts), key=lambda i: (loads[i], i))
        out[k].append(f)
        loads[k] += weight[f]
    return [sorted(p) for p in out]


def durations_from_junit(reports: list[Path], files: list[str]) -> dict[str, float]:
    """Seconds per test file, summed over the `testcase` elements of pytest JUnit reports. A test case names its
    module by dotted path (xunit2), a class after it when there is one: the longest module of `files` that is the
    class name or a prefix of it ending at a dot. Cases of no listed file are left out (counted on stderr)."""
    modules = {f[: -len(".py")].replace("/", "."): f for f in files}
    seconds: dict[str, float] = {}
    lost = 0
    for report in reports:
        for case in ET.parse(report).getroot().iter("testcase"):
            name = case.get("classname", "")
            f = None
            while name:
                if name in modules:
                    f = modules[name]
                    break
                name = name.rpartition(".")[0]
            if f is None:
                lost += 1
                continue
            seconds[f] = seconds.get(f, 0.0) + float(case.get("time", "0") or 0)
    if lost:
        print(f"test_shards: {lost} test cases of no listed test file left out", file=sys.stderr)
    return {f: round(s, 2) for f, s in sorted(seconds.items())}


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    try:
        if argv[:1] == ["durations"]:
            p = argparse.ArgumentParser(prog="test_shards.py durations")
            p.add_argument("--root", type=Path, default=Path("."))
            p.add_argument("reports", type=Path, nargs="+")
            a = p.parse_args(argv[1:])
            got = durations_from_junit(a.reports, list_test_files(a.root))
            sys.stdout.write(json.dumps(got, indent=1, sort_keys=True) + "\n")
            return 0
        if argv[:1] == ["pythonpath"]:
            p = argparse.ArgumentParser(prog="test_shards.py pythonpath")
            p.add_argument("--root", type=Path, default=Path("."))
            a = p.parse_args(argv[1:])
            root = a.root.resolve()
            # the directories pytest's import mode (prepend) puts on sys.path: each test file's and each conftest's
            # (`tests` holds the `oracles` package that test modules import)
            conftests = [p for p in (root / "tests").rglob("conftest.py")
                         if not any(s.startswith(".") for s in p.relative_to(root).parts)]
            dirs = sorted({str((root / f).parent) for f in list_test_files(root)} | {str(p.parent) for p in conftests})
            sys.stdout.write(os.pathsep.join(dirs) + "\n")
            return 0
        p = argparse.ArgumentParser(prog="test_shards.py")
        p.add_argument("--root", type=Path, default=Path("."))
        p.add_argument("--parts", type=int, required=True)
        p.add_argument("--part", type=int, required=True)
        p.add_argument("--durations", type=Path, default=None)
        a = p.parse_args(argv)
        if a.parts < 1 or not 0 <= a.part < a.parts:
            raise Refused(f"part {a.part} of {a.parts}: want parts >= 1 and 0 <= part < parts")
        path = a.durations if a.durations is not None else a.root / DURATIONS
        durations = read_durations(path) if a.durations is not None or path.is_file() else None
        mine = split(list_test_files(a.root), a.parts, durations)[a.part]
        if mine:
            sys.stdout.write(" ".join(mine) + "\n")
        return 0
    except Refused as e:
        print(f"test_shards: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
