"""Ring R1: `stage_wave.sh --rehearse-kinds-parallel` (card B-94).

The first stage of each conf kind (the kind read from the stage's raw conf) rehearses at once with the other kinds'
first stages; then the remaining stages rehearse one after another in list order, each taking its kind's marker (the
driver's rule, card A-30). `--rehearse-kinds` stays serial (card B-85, its own tests). The runs use the five-stage,
two-kind wave of tests/r1/test_b85_wave_overhead.py (the real driver and wave script, stubbed builds).
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_b85_wave_overhead import STAGES, Wave  # noqa: E402  (the sibling module, never `from tests.r1 import`)

pytestmark = pytest.mark.covers("B-94")  # ring R1 by directory (tests/conftest.py)

PAR = "--rehearse-kinds-parallel"


@pytest.fixture
def wave(tmp_path):
    return Wave(tmp_path)


def _events(lines: list[str]) -> list[tuple[str, str]]:
    return [m.groups() for ln in lines if (m := re.search(r"rehearse-kinds: stage (ZZ\d): (start|end)\b", ln))]


def test_b94_two_kinds_rehearse_at_once_then_the_rest_take_their_kinds_marker(wave):
    p = wave.run(PAR, str(wave.log), *STAGES)
    assert p.returncode == 0, p.stdout + p.stderr
    assert sorted(wave.full()) == ["zz1", "zz3"], "one full rehearsal per conf kind"
    for s, src in (("ZZ1", None), ("ZZ2", "ZZ1"), ("ZZ3", None), ("ZZ4", "ZZ3"), ("ZZ5", "ZZ1")):
        d = wave.done(s)
        if src is None:
            assert d[1] == "rehearsal=full", d
        else:
            assert d[1].startswith(f"rehearsal=shared from stage {src} ("), d
        assert d[3].startswith("wave=w"), d
    lines = wave.lines()
    assert "rehearse-kinds-parallel on" in lines[0], lines[0]
    ev = _events(lines)
    starts = [s for s, what in ev if what == "start"]
    ends = [s for s, what in ev if what == "end"]
    # both leaders start before either ends: at once
    first_end = next(i for i, (_, what) in enumerate(ev) if what == "end")
    assert {s for s, what in ev[:first_end] if what == "start"} == {"ZZ1", "ZZ3"}, ev
    # then the rest, one after another, in list order, each ending before the next starts
    assert starts[2:] == ["ZZ2", "ZZ4", "ZZ5"] and ends[2:] == ["ZZ2", "ZZ4", "ZZ5"], ev
    assert ev[-6:] == [("ZZ2", "start"), ("ZZ2", "end"), ("ZZ4", "start"), ("ZZ4", "end"), ("ZZ5", "start"),
                       ("ZZ5", "end")], ev
    first = next(i for i, ln in enumerate(lines) if ln.endswith(" stage_wave: stage ZZ1: start"))
    assert all("rehearse-kinds" in ln or i == 0 for i, ln in enumerate(lines[:first]) if i), "pre-pass before the queue"
    assert wave.calls_file.read_text().splitlines() == [f"queue {s}" for s in STAGES]
    assert len(wave.full()) == 2


def test_b94_markers_equal_the_serial_pre_passs(tmp_path):
    a, b = Wave(tmp_path / "a"), Wave(tmp_path / "b")
    pa_, pb = a.run("--rehearse-kinds", str(a.log), *STAGES), b.run(PAR, str(b.log), *STAGES)
    assert pa_.returncode == 0 and pb.returncode == 0, pa_.stdout + pa_.stderr + pb.stdout + pb.stderr
    for s in STAGES:
        da, db = a.done(s), b.done(s)
        assert da[1] == db[1] or (da[1].startswith("rehearsal=shared") and db[1].startswith("rehearsal=shared")
                                  and da[1].split(" (")[0] == db[1].split(" (")[0]), (s, da, db)
        assert da[2] == db[2]


def test_b94_a_failed_kind_stops_the_wave_before_any_build(wave):
    p = wave.run(PAR, str(wave.log), *STAGES, FAKE_POD_FAIL="zz3-rh-e")
    assert p.returncode == 1, p.stdout + p.stderr
    assert wave.calls_file.read_text() == "", "no stage was queued"
    last = wave.lines()[-1]
    assert "STOPPED" in last and "stage ZZ3" in last and "mode rehearse" in last and "exit 1" in last, last
    assert (wave.home / "zz3" / "rehearse" / "FAILED").exists()
    assert not any("rehearse-kinds: stage ZZ2: start" in ln for ln in wave.lines()), "the rest never started"


def test_b94_a_stop_file_starts_no_rehearsal(wave):
    (wave.w.root / "STOP").write_text("pause\n")
    p = wave.run(PAR, str(wave.log), *STAGES)
    assert p.returncode == 3, p.stdout + p.stderr
    assert wave.full() == [] and wave.calls_file.read_text() == ""
    assert "STOPPED" in wave.lines()[-1]


def test_b94_the_serial_flag_is_unchanged_and_the_two_flags_do_not_mix(wave):
    p = wave.run("--rehearse-kinds", PAR, str(wave.log), *STAGES)
    assert p.returncode == 2 and "rehearse-kinds" in p.stderr, p.stdout + p.stderr
    assert wave.lines() == [] and wave.full() == []


def test_b94_with_resume_is_refused(wave):
    p = wave.run(PAR, "--resume-at", "ZZ1", "--from-mode", "run", str(wave.log), *STAGES)
    assert p.returncode == 2 and PAR in p.stderr, p.stdout + p.stderr
    assert wave.lines() == [] and wave.full() == []


def test_b94_one_kind_rehearses_serially_in_list_order(wave):
    p = wave.run(PAR, str(wave.log), "ZZ1", "ZZ2", "ZZ5")
    assert p.returncode == 0, p.stdout + p.stderr
    assert wave.full() == ["zz1"]
    assert _events(wave.lines()) == [("ZZ1", "start"), ("ZZ1", "end"), ("ZZ2", "start"), ("ZZ2", "end"),
                                     ("ZZ5", "start"), ("ZZ5", "end")]
