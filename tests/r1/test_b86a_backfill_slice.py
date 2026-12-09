"""B-86a: run-step leaves exactly one named slice, the backfill's, out of its count (DEC-109 (4); ring R1 by directory).

`planning/design/B-86_idle_backfill.md` §2.3. A profile may name a backfill slice (`backfill_slice`, OCI only:
DEC-109 (5) keeps the backfill off the pod); `runstep.measure_cpu` then puts the account's processes whose cgroup path
is exactly `/user.slice/user-<uid>.slice/user@<uid>.service/<backfill_slice>/<unit>/...` into `CpuUse.backfill`, which
`allowance` reports and does not subtract. Every other process of the account still counts (`own_other`): one in a
slice of the same name elsewhere, in a slice nested in the backfill's, in a unit merely named like it, or in another
user's manager. A profile without the key reads and decides exactly as before the card.

Every reading here is injected (a fake `/proc` whose ticks a fake wait advances, or a `CpuUse`); no test reads the real
host (tests/conftest.py).
"""

from __future__ import annotations

import dataclasses
import json
import sys
from datetime import datetime
from pathlib import Path

import pytest
import yaml

from biobox import fasta, ids, profile, runstep
from biobox import stage as bs

pytestmark = pytest.mark.covers("B-86a", "C-28", "C-01")

REPO = Path(__file__).resolve().parents[2]
FIX = REPO / "tests" / "fixtures" / "micro_s0"
HZ = 100
ME = 601287
OTHER = 600795
MYPID = 4000
SLICE = "biobox_backfill.slice"
MGR = f"/user.slice/user-{ME}.slice/user@{ME}.service"
OTHER_MGR = f"/user.slice/user-{OTHER}.slice/user@{OTHER}.service"
UNIT = f"{MGR}/app.slice/biobox-GRARE1.service"  # the build's own unit (stage_driver.sh)
TESTS = f"{MGR}/app.slice/run-u77.scope"
MONDAY_NOON = datetime(2026, 11, 9, 12, 0)


class FakeProc:
    """A fake `/proc` (as card C-28's test writes it): `stat`, `status` (Uid) and `cgroup` per process."""

    def __init__(self, root: Path):
        self.root = root
        root.mkdir(parents=True, exist_ok=True)
        self.procs: dict[int, dict] = {}

    def add(self, pid: int, uid: int, ticks: int = 0, *, ppid: int = 1, cgroup: str = "/system.slice/x.service",
            start: int = 1000) -> None:
        self.procs[pid] = {"uid": uid, "ticks": ticks, "ppid": ppid, "cgroup": cgroup, "start": start}
        self._write(pid)

    def run(self, pid: int, ticks: int) -> None:
        self.procs[pid]["ticks"] += ticks
        self._write(pid)

    def _write(self, pid: int) -> None:
        p = self.procs[pid]
        d = self.root / str(pid)
        d.mkdir(exist_ok=True)
        utime, stime = p["ticks"] - p["ticks"] // 3, p["ticks"] // 3
        fields = ["S", p["ppid"], pid, pid, 0, -1, 4194560, 10, 0, 0, 0, utime, stime, 999, 999, 20, 0, 1, 0,
                  p["start"], 1000, 100]
        (d / "stat").write_text(f"{pid} (x y) " + " ".join(str(x) for x in fields) + "\n")
        (d / "status").write_text(f"Name:\tx\nPid:\t{pid}\nPPid:\t{p['ppid']}\nUid:\t{p['uid']}\t{p['uid']}\t"
                                  f"{p['uid']}\t{p['uid']}\nGid:\t1\t1\t1\t1\n")
        (d / "cgroup").write_text(f"0::{p['cgroup']}\n")


def host(tmp_path: Path) -> FakeProc:
    """init, a root daemon, our build-stage (MYPID) in its unit, another login user's idle editor."""
    fp = FakeProc(tmp_path / "proc")
    fp.add(1, 0, 5000, cgroup="/init.scope")
    fp.add(900, 0, 100, cgroup="/system.slice/ampdaemon.service")
    fp.add(MYPID, ME, 100, ppid=3999, cgroup=UNIT)
    fp.add(7000, OTHER, 100, cgroup=f"/user.slice/user-{OTHER}.slice/session-9.scope")
    return fp


def measure(fp: FakeProc, during, **kw) -> runstep.CpuUse:
    times = iter([100.0, 105.0])
    return runstep.measure_cpu(fp.root, window_s=5.0, uid=ME, pid=MYPID, hz=HZ, wait=lambda s: during(),
                               now=lambda: next(times), **kw)


# --- 1. the reading: exactly one path is left out -------------------------------------------------------------------

# (who, uid, cgroup path, the bucket its 2 CPUs land in with the slice named)
CASES = [
    ("a backfill unit", ME, f"{MGR}/{SLICE}/biobox-bf-1.service", "backfill"),
    ("a sub-cgroup of a backfill unit", ME, f"{MGR}/{SLICE}/biobox-bf-2.service/payload", "backfill"),
    ("a scope in the slice", ME, f"{MGR}/{SLICE}/run-u9.scope", "backfill"),
    ("another unit of ours", ME, TESTS, "own_other"),
    ("the same name under app.slice", ME, f"{MGR}/app.slice/{SLICE}/biobox-bf-1.service", "own_other"),
    ("the same name under the system manager", ME, f"/system.slice/{SLICE}/biobox-bf-1.service", "own_other"),
    ("the same name at the root", ME, f"/{SLICE}/biobox-bf-1.service", "own_other"),
    ("the same name under another user's manager", ME, f"{OTHER_MGR}/{SLICE}/biobox-bf-1.service", "own_other"),
    ("a slice nested in the backfill's", ME, f"{MGR}/{SLICE}/biobox_backfill-x.slice/biobox-bf-1.service",
     "own_other"),
    ("a sibling slice whose name starts like it", ME, f"{MGR}/biobox_backfill-x.slice/biobox-bf-1.service",
     "own_other"),
    ("a path that only starts with the slice's text", ME, f"{MGR}/{SLICE}2/biobox-bf-1.service", "own_other"),
    ("a unit merely named like it", ME, f"{MGR}/biobox_backfill.service", "own_other"),
    ("a unit named like it under app.slice", ME, f"{MGR}/app.slice/{SLICE}.service", "own_other"),
    ("the slice itself, no unit", ME, f"{MGR}/{SLICE}", "own_other"),
    ("another user's process in their own backfill slice", OTHER, f"{OTHER_MGR}/{SLICE}/biobox-bf-1.service",
     "others"),
    ("another user's process at our backfill path", OTHER, f"{MGR}/{SLICE}/biobox-bf-1.service", "others"),
]


@pytest.mark.parametrize("who,uid,cgroup,bucket", CASES, ids=[c[0] for c in CASES])
def test_b86a_only_the_accounts_own_backfill_slice_is_left_out(tmp_path, who, uid, cgroup, bucket):
    fp = host(tmp_path)
    fp.add(8000, uid, 0, ppid=3998, cgroup=cgroup)
    use = measure(fp, lambda: fp.run(8000, 2 * 5 * HZ), backfill_slice=SLICE)  # two cores for 5 s
    assert use.error is None
    got = {k: getattr(use, k) for k in ("others", "system", "own_other", "own_here", "backfill")}
    want = {k: 0.0 for k in got}
    want[bucket] = pytest.approx(2.0)
    assert got == want, who


def test_b86a_without_the_slice_every_process_of_ours_counts_as_today(tmp_path):
    """No `backfill_slice` (every profile but OCI's): the backfill's own path is `own_other` like any other unit of
    ours, `backfill` stays 0, and the reading is the one before the card (the default and an explicit None agree)."""
    def world(d: Path) -> FakeProc:
        fp = host(d)
        fp.add(8000, ME, 0, ppid=3998, cgroup=f"{MGR}/{SLICE}/biobox-bf-1.service")
        fp.add(8001, ME, 0, ppid=3998, cgroup=TESTS)
        return fp

    def during(fp: FakeProc):
        return lambda: (fp.run(8000, 30 * 5 * HZ), fp.run(8001, 3 * 5 * HZ), fp.run(MYPID, 4 * 5 * HZ))

    a, b, c = world(tmp_path / "a"), world(tmp_path / "b"), world(tmp_path / "c")
    plain = measure(a, during(a))
    none = measure(b, during(b), backfill_slice=None)
    named = measure(c, during(c), backfill_slice=SLICE)
    assert plain == none
    assert plain.own_other == pytest.approx(33.0) and plain.backfill == 0.0 and plain.own_here == pytest.approx(4.0)
    assert named.own_other == pytest.approx(3.0) and named.backfill == pytest.approx(30.0)
    assert named.own_here == pytest.approx(4.0)


def test_b86a_this_units_own_processes_stay_own_here_when_it_runs_in_the_slice(tmp_path):
    """A run-step inside a backfill unit (card B-86c) counts its own unit and tree as its own, not as backfill;
    another backfill unit is backfill."""
    fp = FakeProc(tmp_path / "proc")
    fp.add(1, 0, 5000, cgroup="/init.scope")
    fp.add(7000, OTHER, 100, cgroup=f"/user.slice/user-{OTHER}.slice/session-9.scope")
    mine = f"{MGR}/{SLICE}/biobox-bf-1.service"
    fp.add(MYPID, ME, 0, ppid=3999, cgroup=mine)
    fp.add(MYPID + 1, ME, 0, ppid=MYPID, cgroup=mine + "/sub")
    fp.add(8000, ME, 0, ppid=3998, cgroup=f"{MGR}/{SLICE}/biobox-bf-2.service")
    use = measure(fp, lambda: (fp.run(MYPID + 1, 4 * 5 * HZ), fp.run(8000, 4 * 5 * HZ)), backfill_slice=SLICE)
    assert use.own_here == pytest.approx(4.0) and use.backfill == pytest.approx(4.0) and use.own_other == 0.0


# --- 2. the allowance reports the backfill and does not subtract it -----------------------------------------------

BASE = dict(max_threads_day=72, max_threads_night=72, mem_scope="460G", tmp="/tmp/x", durable="/d", bulk="/b",
            nice_monolithic=0, nice_fanout=0, day_start_hour=8, day_end_hour=20, cpu_min_per_process=300,
            small_file_floor_bytes=1000)


def with_slice() -> profile.Profile:
    return profile.Profile(**BASE, backfill_slice=SLICE, backfill_mem_max="32G", backfill_root="/tmp/x/backfill/root")


def without_slice() -> profile.Profile:
    return profile.Profile(**BASE)


def test_b86a_the_allowance_reports_the_backfill_without_subtracting_it():
    use = runstep.CpuUse(others=0.0, own_other=2.2, own_here=10.0, backfill=31.0, window_s=5.0)
    a = runstep.allowance(with_slice(), MONDAY_NOON, use)
    assert a.threads == 70  # 72 less our 2 elsewhere; the backfill's 31 are not subtracted
    assert f"backfill 31.00 CPUs (not counted, slice {SLICE})" in a.line, a.line
    assert "\n" not in a.line
    # a busy account outside the slice still holds the launch
    assert runstep.allowance(with_slice(), MONDAY_NOON, dataclasses.replace(use, own_other=40.0)).threads == 32


def test_b86a_without_the_key_the_allowance_and_its_line_are_todays():
    use = runstep.CpuUse(others=0.0, own_other=2.2, own_here=10.0, window_s=5.0)
    a = runstep.allowance(without_slice(), MONDAY_NOON, use, load1=1.0)
    assert a.threads == 70
    assert "backfill" not in a.line
    assert a.line == runstep.allowance(with_slice(), MONDAY_NOON, use, load1=1.0).line.replace(
        f", backfill 0.00 CPUs (not counted, slice {SLICE})", "")


def test_b86a_a_reading_from_a_fake_host_holds_for_ours_elsewhere_not_for_the_backfill(tmp_path):
    fp = host(tmp_path)
    fp.add(8000, ME, 0, ppid=3998, cgroup=f"{MGR}/{SLICE}/biobox-bf-1.service")
    fp.add(8001, ME, 0, ppid=3998, cgroup=f"{MGR}/{SLICE}/biobox_backfill-x.slice/biobox-bf-9.service")
    use = measure(fp, lambda: (fp.run(8000, 60 * 5 * HZ), fp.run(8001, 5 * 5 * HZ)), backfill_slice=SLICE)
    assert runstep.allowance(with_slice(), MONDAY_NOON, use).threads == 67  # the nested slice's 5 count, the slice's 60 not
    plain = host(tmp_path / "plain")
    plain.add(8000, ME, 0, ppid=3998, cgroup=f"{MGR}/{SLICE}/biobox-bf-1.service")
    use = measure(plain, lambda: plain.run(8000, 60 * 5 * HZ))
    assert runstep.allowance(without_slice(), MONDAY_NOON, use).threads == 12  # no key: the backfill counts


# --- 3. the profile keys ----------------------------------------------------------------------------------------------


def _write(tmp_path: Path, **extra) -> Path:
    p = tmp_path / "profile.yaml"
    p.write_text(yaml.safe_dump({**BASE, **extra}))
    return p


def test_b86a_the_keys_are_optional_and_round_trip(tmp_path):
    prof = profile.load(_write(tmp_path))
    assert (prof.backfill_slice, prof.backfill_mem_max, prof.backfill_root) == (None, None, None)
    p = _write(tmp_path, backfill_slice=SLICE, backfill_mem_max="32G", backfill_root="/x/backfill/root")
    prof = profile.load(p)
    assert (prof.backfill_slice, prof.backfill_mem_max, prof.backfill_root) == (SLICE, "32G", "/x/backfill/root")
    # build-stage writes the profile back out with every field, nulls included
    again = tmp_path / "again.yaml"
    again.write_text(yaml.safe_dump(dataclasses.asdict(profile.load(_write(tmp_path)))))
    assert profile.load(again) == profile.load(_write(tmp_path))


@pytest.mark.parametrize("value", [
    "biobox_backfill",  # not a slice
    "biobox_backfill.service",
    "app.slice/biobox_backfill.slice",  # a path
    ".slice",
    "-.slice",  # the root slice
    "biobox-backfill.slice",  # systemd puts it under biobox.slice, not directly under the user manager
    7,
])
def test_b86a_a_slice_name_that_cannot_sit_directly_under_the_user_manager_is_refused(tmp_path, value):
    with pytest.raises(ValueError, match="backfill_slice"):
        profile.load(_write(tmp_path, backfill_slice=value))


def test_b86a_only_the_oci_profile_names_a_backfill():
    """DEC-109 (5): the backfill stays off the pod (its cap counts everything the account runs)."""
    profs = {p.name: profile.load(p) for p in sorted((REPO / "profiles").glob("*.yaml"))}
    assert "wilkcomp02.yaml" in profs and "oci_bm_opt3.yaml" in profs
    for name, prof in profs.items():
        if name == "oci_bm_opt3.yaml":
            assert prof.backfill_slice == SLICE
            assert runstep.size_bytes(prof.backfill_mem_max) == 32 * 2**30
            assert prof.backfill_root == "/tmp/if2453/bio-box/backfill/root"
            assert prof.backfill_root.startswith(prof.tmp.rstrip("/") + "/")
            continue
        assert (prof.backfill_slice, prof.backfill_mem_max, prof.backfill_root) == (None, None, None), name


# --- 4. the callers pass the profile's slice ----------------------------------------------------------------------


class Seen(Exception):
    pass


@pytest.fixture
def readings(monkeypatch):
    """The default reader, replaced by one that records the slice it is asked for."""
    asked: list[str | None] = []

    def fake(backfill_slice: str | None = None) -> runstep.CpuUse:
        asked.append(backfill_slice)
        return runstep.CpuUse(others=0.0, own_other=2.0, backfill=40.0 if backfill_slice else 0.0, window_s=5.0)

    monkeypatch.setattr(runstep, "read_cpu", fake)
    return asked


def _small(tmp_path: Path, **extra) -> profile.Profile:
    return profile.load(_write(tmp_path, **{**extra, "max_threads_day": 4, "max_threads_night": 4, "mem_scope": "1G",
                                            "tmp": str(tmp_path / "tmp")}))


STEP = ("import os, pathlib, sys; s = pathlib.Path(os.environ['BIOBOX_STAGING']) / sys.argv[1]; "
        "s.parent.mkdir(parents=True); s.write_bytes(b'x' * 10); "
        "pathlib.Path(sys.argv[2]).write_text(os.environ['BIOBOX_THREADS'])")
OCC = "l1/protein_occurrence/gene_call_version=x/stage=S0"


@pytest.mark.parametrize("named", [True, False])
def test_b86a_run_step_reads_with_the_profiles_slice(tmp_path, readings, capsys, named):
    prof = _small(tmp_path, **({"backfill_slice": SLICE} if named else {}))
    marker = tmp_path / "threads"
    code = runstep.run_step(prof, tmp_path / "root", "S0", "a",
                            [sys.executable, "-c", STEP, f"{OCC}/a.parquet", str(marker)],
                            clock=lambda: MONDAY_NOON, load=lambda: 0.0)
    assert code == 0
    assert readings == [SLICE if named else None]
    assert marker.read_text() == "2"  # 4 less our 2 elsewhere, the backfill's 40 not subtracted
    err = capsys.readouterr().err
    assert (f"backfill 40.00 CPUs (not counted, slice {SLICE})" in err) is named, err


@pytest.mark.parametrize("named", [True, False])
def test_b86a_the_modules_allowance_reads_with_the_profiles_slice(tmp_path, readings, capsys, named):
    _small(tmp_path, **({"backfill_slice": SLICE} if named else {}))
    assert runstep.main(["--profile", str(tmp_path / "profile.yaml"), "--threads", "1"],
                        clock=lambda: MONDAY_NOON) == 0
    out, err = capsys.readouterr()
    assert out == "2\n"
    assert readings == [SLICE if named else None]


def _inputs(tmp_path: Path) -> tuple[Path, Path, Path]:
    g, o, hmm = tmp_path / "genomes.json", tmp_path / "objects.json", tmp_path / "lib.hmm"
    fna = FIX / "NC_001416.1.fna.gz"
    cu = ids.contig_uid(fasta.read(fna)[0].seq)
    g.write_text(json.dumps([{"contig_uids": [cu.hex()], "genetic_code": 11, "kind": "virus"}]))
    o.write_text(json.dumps([{"path": str(fna), "source_name": "refseq", "source_release": "1",
                              "license": "PD", "redistributable": True}]))
    hmm.write_text("HMMER3/f [3.4 | Aug 2023]\nNAME x\nLENG 10\n//\n")
    return g, o, hmm


@pytest.mark.parametrize("named", [True, False])
def test_b86a_build_stage_reads_with_the_profiles_slice(tmp_path, monkeypatch, named):
    prof = _small(tmp_path, **({"backfill_slice": SLICE} if named else {}))
    asked: list[str | None] = []

    def fake(backfill_slice: str | None = None) -> runstep.CpuUse:
        asked.append(backfill_slice)
        raise Seen

    monkeypatch.setattr(runstep, "read_cpu", fake)
    g, o, _ = _inputs(tmp_path)
    b = bs.Build(root=tmp_path / "root", stage="S0", release=None, genomes=g, objects=o, depth="stored")
    with pytest.raises(Seen):
        bs.build_stage(prof, b, run=lambda *a, **k: 0, clock=lambda: MONDAY_NOON, load=lambda: 0.0)
    assert asked == [SLICE if named else None]


@pytest.mark.parametrize("named", [True, False])
def test_b86a_an_annotation_round_reads_with_the_profiles_slice(tmp_path, monkeypatch, named):
    prof = _small(tmp_path, **({"backfill_slice": SLICE} if named else {}))
    asked: list[str | None] = []

    def fake(backfill_slice: str | None = None) -> runstep.CpuUse:
        asked.append(backfill_slice)
        raise Seen

    monkeypatch.setattr(runstep, "read_cpu", fake)
    monkeypatch.setattr(bs.domains, "prepare_round",
                        lambda *a, **k: {"round_id": "r0", "already_complete": False})
    _, _, hmm = _inputs(tmp_path)
    (tmp_path / "root").mkdir()
    lib = bs.Library("pfam", "38.2", hmm, "gathering")
    with pytest.raises(Seen):
        bs.run_round(prof, tmp_path / "root", "rT.1", lib, tmp_path / "proteins.fa", tmp=tmp_path / "scratch",
                     run=lambda *a, **k: 0, clock=lambda: MONDAY_NOON, load=lambda: 0.0)
    assert asked == [SLICE if named else None]
