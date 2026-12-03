"""Ring R1: card A-40 (DEC-101) — the wilkcomp02 night and weekend thread cap is 56, not 80."""
from __future__ import annotations

import importlib.util
import os
import re
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import pytest

from biobox import profile

pytestmark = pytest.mark.covers("A-40", "C-28")  # ring R1 by its directory (tests/conftest.py)

REPO = Path(__file__).resolve().parents[2]
PROFILE = REPO / "profiles" / "wilkcomp02.yaml"
LAUNCH = REPO / "examples" / "_shared" / "launch.sh"
STAGE_EST = REPO / "scripts" / "stress" / "build_stage_pod" / "stage_est.py"
LIVE_DOCS = [
    REPO.joinpath("AGENTS.md"),  # not in the test image (container/Dockerfile): skipped there, checked in a checkout
    REPO / "RUNBOOK.md",
    REPO / "GUIDE.md",
    REPO / "AGENT_GUIDE.md",
    REPO / "planning" / "tasks" / "STAGING_WORKER_RULES.md",
]

# Phrases that state an 80-thread night cap; row-group sizes, percentages and dates do not match.
STALE = re.compile(
    r"\b80 at night|\b80 nights|night cap,? (?:of )?80\b|night cap \(?`?80\b|max_threads_night`?,? (?:is )?`?80\b"
    r"|up to 80 at night|else 80\b|80 at night and (?:on )?weekends?|`?80`? (?:threads )?(?:at|by) night",
    re.IGNORECASE,
)


def _stage_est():
    spec = importlib.util.spec_from_file_location("stage_est_a40", STAGE_EST)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod  # a dataclass looks its module up by name
    spec.loader.exec_module(mod)
    return mod


def _launch_cap(env_extra: dict) -> str:
    env = {k: v for k, v in os.environ.items()
           if k not in ("CAP", "LAUNCH_DOW", "LAUNCH_HOUR", "LAUNCH_UID", "LAUNCH_PS_OUT")}
    env.update(env_extra)
    got = subprocess.run(["bash", "-c", f'. "{LAUNCH}" && cap'], env=env, capture_output=True, text=True, timeout=30)
    assert got.returncode == 0, got.stderr
    return got.stdout.strip()


def test_real_profile_caps():
    p = profile.load(PROFILE)
    assert p.max_threads_day == 40
    assert p.max_threads_night == 56


def test_stage_est_cap_at_uses_56_at_night_and_weekend():
    est = _stage_est()
    assert est.cap_at(PROFILE, datetime(2026, 11, 21, 3, 0)) == 56, "Saturday night"
    assert est.cap_at(PROFILE, datetime(2026, 11, 23, 20, 0)) == 56, "Monday evening"
    assert est.cap_at(PROFILE, datetime(2026, 11, 23, 10, 0)) == 40, "Monday by day"


@pytest.mark.parametrize("env_extra,expected", [
    ({"LAUNCH_DOW": "2", "LAUNCH_HOUR": "22", "LAUNCH_UID": "1000", "LAUNCH_PS_OUT": ""}, "56"),
    ({"LAUNCH_DOW": "6", "LAUNCH_HOUR": "14", "LAUNCH_UID": "1000", "LAUNCH_PS_OUT": ""}, "56"),
    ({"LAUNCH_DOW": "2", "LAUNCH_HOUR": "14", "LAUNCH_UID": "1000", "LAUNCH_PS_OUT": ""}, "40"),
    ({"LAUNCH_DOW": "2", "LAUNCH_HOUR": "22", "LAUNCH_UID": "1000", "LAUNCH_PS_OUT": "2000 60.0\n"}, "40"),
])
def test_launch_sh_cap(env_extra, expected):
    assert _launch_cap(env_extra) == expected


def test_stale_pattern_catches_the_old_statements():
    for text in ("40 by day; 80 at night and on weekends", "the night cap, 80:", "`max_threads_night`, 80)",
                 "up to 80 at night for some", "else 80 when no other"):
        assert STALE.search(text), text
    for text in ("above 80%", "122,880 rows", "cap 56 at night", "20 at night"):
        assert not STALE.search(text), text


@pytest.mark.parametrize("doc", LIVE_DOCS, ids=lambda p: p.name)
def test_no_live_doc_states_an_80_thread_night_cap(doc):
    if not doc.is_file():
        pytest.skip(f"{doc.name} is not in the test image")
    hits = [f"{doc.name}:{i}: {line.strip()}" for i, line in enumerate(doc.read_text().splitlines(), 1)
            if STALE.search(line)]
    assert not hits, "\n".join(hits)


def test_runbook_scan_shard_default_at_night_is_cap_over_four():
    text = (REPO / "RUNBOOK.md").read_text()
    assert not re.search(r"\b20 at night\b", text)
