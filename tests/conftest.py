"""Records every test execution as `test_run` rows when BIOBOX_TEST_RUN_DIR is set.

    BIOBOX_TEST_RUN_DIR=$ATD_ROOT/tests uv run pytest
    python -m biobox.gate S0 --dir $ATD_ROOT/tests

See src/biobox/testrun.py for how rows are named and stored.
"""

from __future__ import annotations

import fnmatch
import os
from datetime import datetime, timezone
from pathlib import Path

import pytest

from biobox import testrun

_ROWS: list[dict] = []
_REPO = Path(__file__).resolve().parents[1]
_OUTCOME = {"passed": "pass", "failed": "fail", "skipped": "skip"}


# Card C-103: tests that measure time must not run beside others. `ci` runs each part's tests in parallel with
# `-m "not serial"`, then these alone with `-m serial`. Marked here by name, so that the test files stay as they are.
SERIAL = ("test_b38_*", "test_b83_*", "test_micro_fusions_runtime_*")


def pytest_configure(config):
    config.addinivalue_line("markers", "covers(*ids): plan test IDs this test covers (data_layer_and_tests.md)")
    config.addinivalue_line("markers", "serial: measures time; `ci` runs it after the parallel pass, alone (C-103)")


@pytest.hookimpl(tryfirst=True)
def pytest_collection_modifyitems(config, items):
    """Before `-m` selects: mark the timing tests `serial` (card C-103)."""
    for item in items:
        if any(fnmatch.fnmatchcase(getattr(item, "originalname", None) or item.name, p) for p in SERIAL):
            item.add_marker(pytest.mark.serial)


@pytest.fixture(autouse=True, scope="session")
def _no_reading_of_the_real_hosts_cpu():
    """Card C-28: no test reads the real host's CPU use by owner or its load average through the default readers
    of `run-step` and `build-stage` (the night allowance and what the account's other processes use). Each reads an
    idle host here: no other user computes, nothing else of ours runs. Tests that need a reading inject one. Session
    scope, so module-scoped fixtures that build through the command line are covered too. A `run-step` started as a
    subprocess by a test reads the real host, and only reports it (it refuses only above the hour's cap)."""
    from biobox import runstep

    mp = pytest.MonkeyPatch()
    mp.setattr(runstep, "read_cpu", lambda: runstep.CpuUse())
    mp.setattr(runstep, "_load1", lambda: 0.0)
    yield
    mp.undo()


def _ring(item) -> str:
    for part in Path(str(item.fspath)).parts:
        if len(part) == 2 and part[0] == "r" and part[1].isdigit():
            return part.upper()
    return "R1"


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_makereport(item, call):
    outcome = yield
    report = outcome.get_result()
    ids = testrun.ids_from_name(item.originalname or item.name)
    for m in item.iter_markers("covers"):
        ids.extend(m.args)
    report.biobox_ids = sorted(set(ids)) or [item.nodeid]
    report.biobox_ring = _ring(item)


def pytest_runtest_logreport(report):
    if not os.environ.get("BIOBOX_TEST_RUN_DIR"):
        return
    if report.when == "call" or (report.when == "setup" and report.outcome != "passed"):
        outcome = _OUTCOME[report.outcome]
        if report.when == "setup" and report.outcome == "failed":
            outcome = "error"
        if hasattr(report, "wasxfail"):
            outcome = "fail"  # a known failure is still a failure for the gate
        started = datetime.fromtimestamp(getattr(report, "start", datetime.now().timestamp()), tz=timezone.utc)
        metrics = {k: v for k, v in report.user_properties}
        commit = _commit()
        for tid in getattr(report, "biobox_ids", [report.nodeid]):
            _ROWS.append(testrun.make_row(tid, getattr(report, "biobox_ring", "R1"), outcome, report.duration,
                                          started, report.nodeid, metrics, commit=commit))


_COMMIT: list[str] = []


def _commit() -> str:
    if not _COMMIT:
        _COMMIT.append(testrun.code_commit(_REPO))
    return _COMMIT[0]


def pytest_sessionfinish(session, exitstatus):
    d = os.environ.get("BIOBOX_TEST_RUN_DIR")
    if d and _ROWS:
        path = testrun.write_session(_ROWS, Path(d))
        session.config.get_terminal_writer().line(f"test_run: {len(_ROWS)} rows -> {path}")
