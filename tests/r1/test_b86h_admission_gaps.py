"""Ring R1, card B-86h (from B-86d's report; DEC-109; planning/design/B-86_idle_backfill.md §3.3, §4.4): two gaps
admission left.

(1) An admitted domain record's argv (`python -m biobox.backfill admit ... --library L --library-version V`) has no
    `--hmm`, so `train_plan.py` gave a later `--same-stages` train whose last stage got its library by admission
    `--library pfam 39.0 None gathering`. The planner now takes the HMM path from `refdb.yaml` by library and version:
    `<refdb dir>/<name>/<version>/<file>` (the `l0/refdb` layout; the profile's `bulk` in a plan), with the entry's
    cutoff. The oracle: the tree's `refdb.yaml` read here with yaml, and release_train.sh's own `make_bs_args` program
    run on the plan.
(2) A stage built `called` with CRISPR whose Pfam scan was then admitted has no near-Cas CRISPR producer (card E-15),
    which runs only inside an annotated build. Admission does not run it (it would publish files before the train's
    before listing that neither `admitted.tsv` nor `root_added.tsv` names, so the release tar would miss them); it is
    recorded as owed: `backfill.near_cas_owed` reads it from the root (a default CRISPR record, an admitted Pfam
    record, no near-Cas record), `backfill admit` reports one `owed` row per such stage-library and publishes nothing
    more, the planner keeps such a stage (it is complete at the depth it was built) and names the step, and refuses a
    plan whose last stage owes it (build-stage would run it mid-train, after the before listing).
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
from datetime import date
from pathlib import Path

import pytest
import yaml

from biobox import backfill
from biobox.l1 import crispr, domains
from biobox.profile import Profile

sys.path.insert(0, str(Path(__file__).parent))
import test_c46_release_train as c46  # noqa: E402

pytestmark = pytest.mark.covers("B-86h")  # ring R1 by its directory (tests/conftest.py)

REPO = Path(__file__).resolve().parents[2]
POD_DIR = REPO / "scripts" / "stress" / "build_stage_pod"
VER = "39.0"
LIBV = f"pfam-{VER}"
STEP = f"domains-{LIBV}"


@pytest.fixture(autouse=True)
def _mock_minced_if_absent(monkeypatch):
    if shutil.which("minced") is None:  # GitHub Actions R1 has no MinCED binary (card E-12)
        monkeypatch.setattr(crispr, "minced_version", lambda: "0.4.2")


def _tp():
    return c46._import_pod_module("train_plan")


def _refdb_entry(name: str, version: str) -> dict:
    """The tree's refdb.yaml entry, read here independently of the code under test."""
    doc = yaml.safe_load((REPO / "refdb.yaml").read_text())
    hits = [d for d in doc["databases"] if d["name"] == name and str(d["version"]) == version]
    assert len(hits) == 1
    return hits[0]


def _admit_argv(stage: str, version: str = VER) -> list[str]:
    """The argv run-step records for an admission (`backfill.admit`'s command under nice)."""
    return ["nice", "-n", "19", sys.executable, "-m", "biobox.backfill", "admit", "--root", "/d", "--side", "/b",
            "--stage", stage, "--library", "pfam", "--library-version", version, "--refdb", "/t/refdb.yaml"]


def _admitted(root: Path, stage: str, version: str = VER) -> None:
    """The stage's Pfam scan admitted from the backfill root: one domain record whose argv is admission's."""
    lib = f"pfam-{version}"
    out = c46._make_file(root, f"l1/domains/library={lib}/stage={stage}/part-00000.parquet", f"{stage}:{lib}".encode())
    c46._write_record(root, stage, f"domains-{lib}", outputs=[out], argv=_admit_argv(stage, version))


def _near(version: str = VER) -> str:
    return f"crispr-{crispr.near_cas_producer(version)}"


def _profile(bulk: Path) -> Profile:
    return Profile(
        max_threads_day=40, max_threads_night=56, mem_scope="200G", tmp=str(bulk.parent / "tmp"),
        durable=str(bulk.parent / "durable"), bulk=str(bulk), nice_monolithic=19, nice_fanout=15,
        day_start_hour=8, day_end_hour=20, cpu_min_per_process=300, small_file_floor_bytes=1000,
    )


def _make_bs_args(plan: dict, tmp: Path) -> list[str]:
    """release_train.sh's `make_bs_args` program (its heredoc, read from the script), run on `plan`."""
    text = (POD_DIR / "release_train.sh").read_text()
    body = text[text.index("make_bs_args() {"):]
    prog = body[body.index("<<'PY'\n") + len("<<'PY'\n"):body.index("\nPY\n")]
    pj = tmp / "plan.json"
    pj.write_text(json.dumps(plan))
    res = subprocess.run([sys.executable, "-I", "-", str(pj)], input=prog, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    return res.stdout.splitlines()


# --- (1) the HMM path of an admitted library -------------------------------------------------------------------------


def test_b86h_admitted_library_takes_its_hmm_from_refdb(tmp_path):
    tp = _tp()
    root = tmp_path / "root"
    c46._make_stage(root, "L", depth="called")
    _admitted(root, "L")
    spec = tp.infer_stage_spec(root, "L", refdb_dir=tmp_path / "refdb")
    e = _refdb_entry("pfam", VER)
    assert spec["depth"] == "annotated"
    assert spec["library_specs"] == [{"name": "pfam", "version": VER, "cutoff": e.get("cutoff", "gathering"),
                                      "hmm": str(tmp_path / "refdb" / "pfam" / VER / e["file"])}]


def test_b86h_a_recorded_hmm_is_kept(tmp_path):
    tp = _tp()
    root = tmp_path / "root"
    c46._make_stage(root, "A", depth="annotated", libraries=[("pfam", "38.2")])
    spec = tp.infer_stage_spec(root, "A", refdb_dir=tmp_path / "refdb")
    assert [s["hmm"] for s in spec["library_specs"]] == ["/ref/pfam-38.2.hmm"]


def test_b86h_same_stages_train_names_the_hmm_not_none(tmp_path):
    tp = _tp()
    root, bulk = tmp_path / "root", tmp_path / "bulk"
    c46._make_stage(root, "S0", depth="called", started_at="2026-11-01T00:00:00+00:00")
    c46._make_stage(root, "L", depth="called", started_at="2026-11-02T00:00:00+00:00")
    c46._define_release(root, "r26.12.1", ["S0", "L"])
    _admitted(root, "L")  # admitted at the train that cut r26.12.1, after its plan
    plan = tp.build_plan(root, _profile(bulk), on_date=date(2026, 12, 12), same_stages=True, check_live=False)
    assert plan["stages"] == ["S0", "L"] and plan["last_stage"]["stage"] == "L"
    args = _make_bs_args(plan, tmp_path)
    hmm = str(bulk / "l0" / "refdb" / "pfam" / VER / _refdb_entry("pfam", VER)["file"])
    i = args.index("--library")
    assert args[i:i + 5] == ["--library", "pfam", VER, hmm, "gathering"]
    assert "None" not in args


# --- (2) the near-Cas producer an admission leaves owed --------------------------------------------------------------


def test_b86h_near_cas_owed_after_admission_only(tmp_path):
    root = tmp_path / "root"
    c46._make_stage(root, "CR", depth="called", crispr_enabled=True)  # built called with CRISPR, then admitted
    _admitted(root, "CR")
    c46._make_stage(root, "NC", depth="called")  # built called without CRISPR, then admitted
    _admitted(root, "NC")
    c46._make_stage(root, "AN", depth="annotated", libraries=[("pfam", "38.2")], crispr_enabled=True)  # a build's
    c46._make_stage(root, "AX", depth="annotated", libraries=[("pfam", "38.2")], crispr_enabled=True,
                    missing_step=_near("38.2"))  # a build that did not finish: incomplete, not owed
    c46._make_stage(root, "CB", depth="called", crispr_enabled=True)  # built called: nothing scanned, nothing owed
    _admitted(root, "AN")  # an annotated 38.2 stage rescanned with 39.0 and admitted
    assert backfill.near_cas_owed(root, "CR") == [(VER, _near())]
    assert backfill.near_cas_owed(root, "NC") == []
    assert backfill.near_cas_owed(root, "AX") == []
    assert backfill.near_cas_owed(root, "CB") == []
    assert backfill.near_cas_owed(root, "AN") == [(VER, _near())]
    out = c46._make_file(root, f"dummy/CR/{_near()}.dat")
    c46._write_record(root, "CR", _near(), outputs=[out], argv=["stage", "crispr", "--near-cas"])
    assert backfill.near_cas_owed(root, "CR") == []  # run since: no longer owed


def _side_scan(side: Path, stage: str) -> None:
    """A complete scan of the stage in the backfill root, as `admit` reads it (plan and merge record)."""
    plan = side / domains.scan_dir(stage, "pfam", VER) / "plan.json"
    plan.parent.mkdir(parents=True, exist_ok=True)
    plan.write_text(json.dumps({"stage": stage, "library": "pfam", "library_version": VER, "copy": {"sources": []}}))
    rec = side / "runs" / f"stage={stage}" / f"{STEP}.json"
    rec.parent.mkdir(parents=True, exist_ok=True)
    rec.write_text(json.dumps({"stage": stage, "step": STEP, "exit_code": 0, "outputs": [], "cpu_min": 2.5}))


def test_b86h_admit_reports_owed_and_publishes_nothing_more(tmp_path):
    root, side = tmp_path / "root", tmp_path / "bf" / "root"
    c46._make_stage(root, "CR", depth="called", crispr_enabled=True)
    c46._make_stage(root, "NC", depth="called")
    for s in ("CR", "NC"):
        _side_scan(side, s)
    before = sorted(p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file())
    calls = []

    def fake_run(prof, r, st, sp, cmd, *, threads):  # run-step: publishes what admit_one would, and its record
        calls.append((st, sp))
        out = c46._make_file(Path(r), f"l1/domains/library={LIBV}/stage={st}/part-00000.parquet", st.encode())
        c46._write_record(Path(r), st, sp, outputs=[out], argv=[str(x) for x in cmd])
        return 0

    code, rows = backfill.admit(_profile(tmp_path / "bulk"), root, side, ["CR", "NC"], refdb=REPO / "refdb.yaml",
                                run=fake_run)
    assert code == 0
    assert calls == [("CR", STEP), ("NC", STEP)]  # one run-step per stage-library; none for the near-Cas step
    assert [(r["stage"], r["library"], r["state"]) for r in rows] == [
        ("CR", LIBV, "admitted"), ("NC", LIBV, "admitted"), ("CR", LIBV, "owed")]
    owed = rows[-1]
    assert owed["step"] == _near() and "B-86h" in owed["why"]
    after = sorted(p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file())
    assert sorted(set(after) - set(before)) == sorted(
        [f"runs/stage={s}/{STEP}.json" for s in ("CR", "NC")]
        + [f"l1/domains/library={LIBV}/stage={s}/part-00000.parquet" for s in ("CR", "NC")])
    tsv = tmp_path / "admitted.tsv"
    backfill.write_tsv(tsv, "r26.12.3", rows)
    assert [ln.split("\t")[1:3] for ln in tsv.read_text().splitlines()[1:]] == [["CR", LIBV], ["NC", LIBV]]


def test_b86h_plan_keeps_an_owing_stage_and_refuses_it_last(tmp_path):
    tp = _tp()
    root, bulk = tmp_path / "root", tmp_path / "bulk"
    c46._make_stage(root, "S0", depth="called", started_at="2026-11-01T00:00:00+00:00")
    c46._make_stage(root, "CR", depth="called", started_at="2026-11-02T00:00:00+00:00", crispr_enabled=True)
    c46._define_release(root, "r26.12.1", ["S0"])
    _admitted(root, "CR")  # admitted at a train that never cut its release
    sel = tp.select_stages(root, refdb_dir=bulk / "l0" / "refdb")
    assert sel["new_stages"] == ["CR"] and sel["excluded"] == []
    assert sel["last_stage"]["near_cas_owed"] == [_near()]
    with pytest.raises(tp.ReleaseTrainError, match=rf"CR.*{_near()}.*B-86h"):
        tp.build_plan(root, _profile(bulk), on_date=date(2026, 12, 12), check_live=False)
    # a stage that owes nothing as the last: the plan is made, and an owing stage before it is named in the plan
    c46._make_stage(root, "S2", depth="called", started_at="2026-11-03T00:00:00+00:00")
    plan = tp.build_plan(root, _profile(bulk), on_date=date(2026, 12, 12), check_live=False)
    assert plan["stages"] == ["S0", "CR", "S2"]
    assert plan["near_cas_owed"] == {"CR": [_near()]}
    assert f"CR: {_near()}" in tp.format_plan(plan)
