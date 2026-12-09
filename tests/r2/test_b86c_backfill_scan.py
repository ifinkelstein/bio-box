"""Ring R2, card B-86c (DEC-109; planning/design/B-86_idle_backfill.md §3.2, §4.2, §5, §6): a stage scanned into the
backfill root gives the domain files and ledger of a build's scan of it, byte for byte.

Fixture: the stages A to D of `test_b47b_domain_copies` (the micro-S0 proteins split by index; B shares proteins with
A and with C, D shares none), and its library of 15 lambda models. Every part of a scan is a real `run-step`: a
build's scan publishes into the data root (`test_b47b_domain_copies._scan`), a backfill's into the backfill root with
`--side` (the data root read only). The oracle of the files is `domains.run`, the scan in one process of the stage's
proteins in a root that holds nothing else, a code path that shares no plan, shard, copy or side lookup with them.

- No copy source; a source in the data root; a source in the backfill root (scanned there first); sources in both:
  the backfilled stage's domain files and ledger equal the build's and the one-process scan's, the data root's files
  are unchanged, and the plan names where each source lies (a data-root source as a build's plan names it).
- `--side` refuses a backfill root that is the data root or lies in it (or holds it), and an output under the data
  root; the command line without `--out` or `$BIOBOX_STAGING` writes to the backfill root; a merge of a plan whose
  source is in the backfill root refuses to run without it.
- The driver (`bio-box backfill run`, `biobox.backfill.run`): its queue and order (§4.2), scans every stage left into
  the backfill root as run-steps, STOP in either root, resume from its records (a second call starts no command, a
  lost scratch run is scanned again to its record), the rate guard (§6, DEC-64's bands) and its refusal to run
  outside the profile's slice or where run-step would open a scope of its own.
- Card B-86a's follow-ups: the pack's allowance reads the CPU with the profile's slice; the train's and the stage
  driver's profile copies move `backfill_root` with `tmp:`.
- Memory (AGENTS §4.2): a plan and merge that copy every row from a source in the backfill root, on the 100x synthetic
  store, in the bounds of `test_b47b_copy_memory`.
"""

from __future__ import annotations

import dataclasses
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pyarrow as pa
import pytest

from biobox import backfill, ids, runstep
from biobox import stage as bs
from biobox.l1 import domains
from biobox.l1.genecall import GENE_CALL_VERSION as V

sys.path.insert(0, str(Path(__file__).parent))
import test_b47b_copy_memory as b47m  # noqa: E402
import test_b47b_domain_copies as b47  # noqa: E402
import test_builders_out as c08  # noqa: E402
import test_micro_s0_domains as m0  # noqa: E402

pytestmark = [pytest.mark.r2, pytest.mark.covers("B-86c", "MR-12", "MR-08", "D-01")]

LIB, VER = b47.LIB, b47.VER
SCAN = b47.SCAN
REPO = Path(__file__).resolve().parents[2]
POD_DIR = REPO / "scripts/stress/build_stage_pod"
SLICE = "biobox_backfill.slice"


def _listing(root: Path) -> dict[str, str]:
    """Every file under `root` with its sha256."""
    return {p.relative_to(root).as_posix(): ids.sha256_file(p).hex() for p in sorted(root.rglob("*")) if p.is_file()}


def _genecall_record(root: Path, stage: str) -> None:
    """The gene-call run record a built stage has (its protein_seq files listed), as `stage.stage_residues` reads it."""
    files = domains._protein_files(root, V, stage)
    outs = [{"path": f.relative_to(root).as_posix(), "bytes": f.stat().st_size, "sha256": ids.sha256_file(f).hex()}
            for f in files]
    rec = root / f"runs/stage={stage}/genecall.json"
    rec.parent.mkdir(parents=True, exist_ok=True)
    rec.write_text(json.dumps({"stage": stage, "step": "genecall", "outputs": outs}, sort_keys=True, indent=1) + "\n")


def _side_scan(w: dict, data: Path, side: Path, stage: str, seq: tuple[str, ...] = ()) -> None:
    """The stage's scan as the backfill runs it: plan, shards and merge, each a run-step on the backfill root, the
    command reading the data root (`--root`) and the backfill root (`--side`)."""
    side.mkdir(parents=True, exist_ok=True)
    com = ["--root", str(data), "--side", str(side), "--stage", stage, "--library", LIB, "--library-version", VER]
    extra = ["--seq-stages", ",".join(seq)] if seq else []
    assert b47._run(w["prof"], side, stage, f"{SCAN}.plan", ["stage", "domains", "plan", *com, "--hmm", str(w["lib"]),
                                                            "--cutoff", "gathering", "--shard-residues",
                                                            str(w["size"]), *extra]) == 0
    for k in range(len(domains.read_plan(data, stage, LIB, VER, side=side)["shards"])):
        assert b47._run(w["prof"], side, stage, f"{SCAN}.shard-{k:05d}",
                        ["stage", "domains", "shard", *com, "--hmm", str(w["lib"]), "--shard", str(k), "--cpus", "1",
                         "--tmp", str(w["scratch"])]) == 0
    assert b47._run(w["prof"], side, stage, SCAN, ["stage", "domains", "merge", *com, "--tmp", str(w["scratch"])]) == 0


def _oracle(w: dict, stage: str, dest: Path) -> dict[str, bytes]:
    """The one-process scan of the stage's proteins in a root that holds nothing else (`domains.run`)."""
    rel = f"l0seq/protein_seq/gene_call_version={V}/stage={stage}"
    shutil.copytree(w["r0"] / rel, dest / rel)
    domains.run(dest, stage, V, LIB, VER, w["lib"], "gathering")
    return b47._outputs(dest, stage)


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    base = tmp_path_factory.mktemp("b86c")
    src = base / "src"
    m0._build_store(src)
    lib = base / "lib.hmm"
    m0._make_library(m0._lambda_proteins(src), lib)
    allp = b47._protein_rows(src, "S0")
    r0 = base / "r0"
    sets = {}
    lengths = dict(zip(allp.column("protein_uid").to_pylist(), allp.column("length").to_pylist()))
    for s, keep in b47.MEMBERS.items():
        rows = allp.filter(pa.array([i % 6 in keep for i in range(allp.num_rows)]))
        b47._write_stage(r0, s, rows)
        _genecall_record(r0, s)
        sets[s] = set(rows.column("protein_uid").to_pylist())
    size = sum(lengths[u] for u in sets["B"]) // 2 + max(lengths.values())
    w = {"base": base, "lib": lib, "r0": r0, "sets": sets, "size": size, "scratch": base / "scratch",
         "prof": c08.profile_at(base / "prof")}
    rA = b47._copy(r0, base / "rA")  # the data root after a build scanned A
    b47._scan(w, rA, "A")
    ba = b47._copy(r0, base / "ba")  # a build's scan of B alone
    b47._scan(w, ba, "B")
    ab = b47._copy(rA, base / "ab")  # a build's scan of B after A, copying from A
    b47._scan(w, ab, "B", seq=("B", "A"))
    w.update(rA=rA, ba=ba, ab=ab,
             oracle={s: _oracle(w, s, base / f"oracle-{s}") for s in ("A", "B", "C", "D")})
    assert w["oracle"]["B"] == b47._outputs(ba, "B") == b47._outputs(ab, "B") != {}
    return w


def _sources(side: Path, data: Path, stage: str) -> list[tuple[str, str | None]]:
    cp = domains.read_plan(data, stage, LIB, VER, side=side)["copy"]
    return [(s["stage"], s.get("root")) for s in cp["sources"]]


# --- the scan through the backfill root ------------------------------------------------------------------------------


def test_b86c_no_source_backfill_scan_equals_the_builds(world, tmp_path):
    w = world
    data, side = b47._copy(w["r0"], tmp_path / "data"), tmp_path / "bf" / "root"
    before = _listing(data)
    _side_scan(w, data, side, "B", seq=("B", "A", "C", "D"))
    assert b47._outputs(side, "B") == w["oracle"]["B"] == b47._outputs(w["ba"], "B")
    assert _listing(data) == before  # the data root is read only
    assert _sources(side, data, "B") == []
    assert (side / f"runs/stage=B/{SCAN}.json").is_file()  # run-step's record, in the backfill root


def test_b86c_source_in_the_data_root(world, tmp_path):
    w = world
    data, side = b47._copy(w["rA"], tmp_path / "data"), tmp_path / "bf" / "root"
    before = _listing(data)
    _side_scan(w, data, side, "B", seq=("B", "A"))
    assert b47._outputs(side, "B") == w["oracle"]["B"]
    assert _listing(data) == before
    assert _sources(side, data, "B") == [("A", None)]
    rel = domains.scan_dir("B", LIB, VER) + "/plan.json"  # a data-root source is named as a build's plan names it
    assert (side / rel).read_bytes() == (w["ab"] / rel).read_bytes()


def test_b86c_source_in_the_backfill_root(world, tmp_path):
    w = world
    data, side = b47._copy(w["r0"], tmp_path / "data"), tmp_path / "bf" / "root"
    before = _listing(data)
    _side_scan(w, data, side, "A", seq=("A",))
    assert b47._outputs(side, "A") == w["oracle"]["A"] == b47._outputs(w["rA"], "A")
    _side_scan(w, data, side, "B", seq=("B", "A"))
    assert b47._outputs(side, "B") == w["oracle"]["B"]
    assert _listing(data) == before
    assert _sources(side, data, "B") == [("A", "side")]
    got = domains.read_plan(data, "B", LIB, VER, side=side)["copy"]
    want = domains.read_plan(w["ab"], "B", LIB, VER)["copy"]
    for k in ("proteins", "residues", "rows", "proteins_with_hit"):
        assert got[k] == want[k] and got["sources"][0][k] == want["sources"][0][k], k
    assert got["proteins"] > 0 and got["rows"] > 0


def test_b86c_sources_in_both_roots(world, tmp_path):
    w = world
    data, side = b47._copy(w["rA"], tmp_path / "data"), tmp_path / "bf" / "root"
    before = _listing(data)
    _side_scan(w, data, side, "C", seq=("C", "A"))
    assert b47._outputs(side, "C") == w["oracle"]["C"]
    _side_scan(w, data, side, "B", seq=("B", "A", "C"))
    assert b47._outputs(side, "B") == w["oracle"]["B"]
    assert _listing(data) == before
    assert _sources(side, data, "B") == [("A", None), ("C", "side")]
    cp = domains.read_plan(data, "B", LIB, VER, side=side)["copy"]
    assert all(s["proteins"] > 0 for s in cp["sources"])  # B copies from each


def test_b86c_side_refusals(world, tmp_path):
    w = world
    data = b47._copy(w["r0"], tmp_path / "data")
    args = (data, "B", V, LIB, VER, w["lib"], "gathering", w["size"])
    for bad in (data, data / "bf"):
        with pytest.raises(ValueError, match="backfill root"):
            domains.plan(*args, out=tmp_path / "out", side=bad)
    with pytest.raises(ValueError, match="data root"):
        domains.plan(*args, out=data / "staging", side=tmp_path / "bf")
    with pytest.raises(ValueError, match="backfill root"):  # a data root inside the backfill root
        domains.plan(*args, out=tmp_path / "out", side=data.parent)
    assert not (data / "bf").exists() and not (data / "staging").exists()


def test_b86c_command_line_without_out_writes_to_the_backfill_root(world, tmp_path):
    w = world
    data, side = b47._copy(w["r0"], tmp_path / "data"), tmp_path / "side"
    before = _listing(data)
    env = {k: v for k, v in os.environ.items() if k != "BIOBOX_STAGING"}
    com = ["--root", str(data), "--side", str(side), "--stage", "D", "--library", LIB, "--library-version", VER]

    def cli(*argv: str) -> None:
        p = subprocess.run([sys.executable, "-m", "biobox.cli", "stage", "domains", *argv], env=env,
                           capture_output=True, text=True)
        assert p.returncode == 0, p.stderr

    cli("plan", *com, "--hmm", str(w["lib"]), "--cutoff", "gathering", "--shard-residues", str(w["size"]))
    for k in range(len(domains.read_plan(data, "D", LIB, VER, side=side)["shards"])):
        cli("shard", *com, "--hmm", str(w["lib"]), "--shard", str(k), "--cpus", "1", "--tmp", str(tmp_path / "s"))
    cli("merge", *com, "--tmp", str(tmp_path / "s"))
    assert b47._outputs(side, "D") == w["oracle"]["D"]
    assert _listing(data) == before


def test_b86c_merge_of_a_side_source_needs_the_backfill_root(world, tmp_path):
    w = world
    data, side = b47._copy(w["r0"], tmp_path / "data"), tmp_path / "bf" / "root"
    _side_scan(w, data, side, "A", seq=("A",))
    out = tmp_path / "out"
    domains.plan(data, "B", V, LIB, VER, w["lib"], "gathering", w["size"], out=out, seq_stages=["B", "A"], side=side)
    for k in range(len(domains.read_plan(data, "B", LIB, VER, out=out)["shards"])):
        domains.scan_shard(data, "B", LIB, VER, w["lib"], k, 1, tmp=tmp_path / "s", out=out)
    with pytest.raises(ValueError, match="backfill root"):
        domains.merge(data, "B", LIB, VER, tmp=tmp_path / "s", out=out)
    assert b47._outputs(out, "B") == {}
    domains.merge(data, "B", LIB, VER, tmp=tmp_path / "s", out=out, side=side)
    assert b47._outputs(out, "B") == w["oracle"]["B"]


# --- the driver ------------------------------------------------------------------------------------------------------


def _runner(calls: list | None = None):
    def run(prof, root, stage, step, cmd, *, threads):
        if calls is not None:
            calls.append((stage, step))
        return runstep.run_step(prof, root, stage, step, cmd, threads=threads, clock=lambda: c08.NOON_MONDAY,
                                load=lambda: 0.0, cpu=lambda: runstep.CpuUse())
    return run


def _drive(w: dict, data: Path, side: Path, **kw) -> int:
    run = kw.pop("run", None) or _runner(kw.pop("calls", None))
    scan_kw = {k: kw.pop(k) for k in ("rate_factor", "judge_cpu_min", "first", "stages") if k in kw}
    s = backfill.Scan(root=data, side=side, library=bs.Library(LIB, VER, w["lib"], "gathering"),
                      rate_factor=scan_kw.pop("rate_factor", 1.0), shard_residues=w["size"], cpus=1, jobs=1,
                      **scan_kw)
    return backfill.run(kw.pop("prof", w["prof"]), s, run=run, clock=lambda: c08.NOON_MONDAY,
                        cpu=lambda: runstep.CpuUse(), load=lambda: 0.0, **kw)


def test_b86c_queue_order(world, tmp_path):
    w = world
    data, side = b47._copy(w["rA"], tmp_path / "data"), tmp_path / "bf" / "root"
    s = backfill.Scan(root=data, side=side, library=bs.Library(LIB, VER, w["lib"], "gathering"), rate_factor=1.0)
    q = backfill.queue(s)
    assert [(e["stage"], e["state"]) for e in q if e["state"] == "in_root"] == [("A", "in_root")]
    todo = [e for e in q if e["state"] == "todo"]
    assert [e["tier"] for e in todo] == ["called"] * 3
    est = [e["est_cpu_min"] for e in todo]
    assert est == sorted(est) and {e["stage"] for e in todo} == {"B", "C", "D"}  # smallest estimate first
    # D annotated with another version of the library, C named first (the examples' stages)
    other = data / f"l1/domains/library={LIB}-0/stage=D/part-0.parquet"
    other.parent.mkdir(parents=True)
    other.write_bytes(b"x")
    s2 = dataclasses.replace(s, first=("C",))
    q2 = [(e["stage"], e["tier"]) for e in backfill.queue(s2) if e["state"] == "todo"]
    assert q2 == [("D", "annotated"), ("C", "first"), ("B", "called")]
    # a stage restricted out is not queued; a stage without a gene-call record is never a candidate
    (data / "runs/stage=C/genecall.json").unlink()
    q3 = [e["stage"] for e in backfill.queue(dataclasses.replace(s, stages=("B", "C", "D")))]
    assert q3 == ["B", "D"] or q3 == ["D", "B"]


def test_b86c_driver_scans_every_stage_left_into_the_backfill_root(world, tmp_path):
    w = world
    data, side = b47._copy(w["rA"], tmp_path / "data"), tmp_path / "bf" / "root"
    before = _listing(data)
    calls: list = []
    assert _drive(w, data, side, calls=calls) == 0
    for s in ("B", "C", "D"):
        assert b47._outputs(side, s) == w["oracle"][s], s
    assert b47._outputs(side, "A") == {}  # scanned in the data root already
    assert _listing(data) == before
    assert not (side.parent / "scratch" / domains.SCAN_DIR).exists() or not any(
        (side.parent / "scratch" / domains.SCAN_DIR).iterdir())  # the shards' runs removed after each merge
    st = backfill.status(w["prof"], backfill.Scan(root=data, side=side, library=bs.Library(LIB, VER, w["lib"],
                                                                                           "gathering"),
                                                  rate_factor=1.0))
    assert {e["stage"]: e["state"] for e in st["queue"]} == {"A": "in_root", "B": "complete", "C": "complete",
                                                             "D": "complete"}
    calls.clear()
    assert _drive(w, data, side, calls=calls) == 0
    assert calls == []  # a second call starts no command


def test_b86c_driver_stop_in_either_root(world, tmp_path):
    w = world
    for where in ("data", "side"):
        data, side = b47._copy(w["r0"], tmp_path / where / "data"), tmp_path / where / "bf" / "root"
        side.mkdir(parents=True)
        (data if where == "data" else side).joinpath("STOP").write_text("")
        before = _listing(data)
        calls: list = []
        assert _drive(w, data, side, calls=calls) == runstep.EXIT_STOP
        assert calls == [] and _listing(data) == before


def test_b86c_driver_resumes_and_scans_a_lost_run_again(world, tmp_path):
    w = world
    data, side = b47._copy(w["r0"], tmp_path / "data"), tmp_path / "bf" / "root"
    inner = _runner()

    def fail_merge(prof, root, stage, step, cmd, *, threads):
        return 1 if step == SCAN else inner(prof, root, stage, step, cmd, threads=threads)

    assert _drive(w, data, side, run=fail_merge, stages=("B",)) == 1
    assert (side / f"runs/stage=B/{SCAN}.shard-00000.json").is_file() and b47._outputs(side, "B") == {}
    shutil.rmtree(side.parent / "scratch" / domains.SCAN_DIR)  # a reboot clears scratch
    calls: list = []
    assert _drive(w, data, side, calls=calls, stages=("B",)) == 0
    assert [c for c in calls if ".shard-" in c[1]] == []  # recorded shards are not run again, but rescanned
    assert b47._outputs(side, "B") == w["oracle"]["B"]


def test_b86c_rate_bands():
    assert backfill.judge(30.0, 30.0) == "ok"
    assert backfill.judge(30.0 * 1.3, 30.0) == "recorded"
    assert backfill.judge(30.0 * 1.6, 30.0) == "stop"
    assert backfill.judge(30.0 * 0.7, 30.0) == "under"
    assert backfill.judge(100.0, 10.0) is None  # below 24 CPU-minutes the estimate is not judged (DEC-43)


def test_b86c_driver_rate_guard_stops_the_backfill(world, tmp_path):
    w = world
    data, side = b47._copy(w["r0"], tmp_path / "data"), tmp_path / "bf" / "root"
    before = _listing(data)
    code = _drive(w, data, side, rate_factor=1e-9, judge_cpu_min=0.0, stages=("B",))
    assert code == backfill.EXIT_GUARD
    log = [json.loads(x) for x in (side.parent / "rate.jsonl").read_text().splitlines()]
    assert log and log[-1]["band"] == "stop" and log[-1]["stage"] == "B" and log[-1]["ratio"] > 1.5
    assert b47._outputs(side, "B") == {} and _listing(data) == before  # no merge; the build's root untouched


def test_b86c_driver_refuses_outside_its_slice(world, tmp_path):
    w = world
    data, side = b47._copy(w["r0"], tmp_path / "data"), tmp_path / "bf" / "root"
    prof = dataclasses.replace(w["prof"], backfill_slice=SLICE)
    uid = os.getuid()
    inside = f"/user.slice/user-{uid}.slice/user@{uid}.service/{SLICE}/biobox-bf-1.service"
    outside = f"/user.slice/user-{uid}.slice/user@{uid}.service/app.slice/biobox-bf-1.service"
    calls: list = []
    assert _drive(w, data, side, prof=prof, calls=calls, where=lambda: outside,
                  cap=lambda: {"how": "inherited"}) == runstep.EXIT_REFUSED
    assert _drive(w, data, side, prof=prof, calls=calls, where=lambda: inside,
                  cap=lambda: {"how": "opened", "memory_max": "4G"}) == runstep.EXIT_REFUSED
    assert calls == [] and not (side / "runs").exists()
    assert _drive(w, data, side, prof=prof, calls=calls, where=lambda: inside, cap=lambda: {"how": "inherited"},
                  stages=("D",)) == 0
    assert b47._outputs(side, "D") == w["oracle"]["D"]


def test_b86c_cli_status_and_run(world, tmp_path):
    w = world
    data, side = b47._copy(w["rA"], tmp_path / "data"), tmp_path / "bf" / "root"
    side.mkdir(parents=True)
    pfile = tmp_path / "profile.yaml"
    pfile.write_text((Path(w["prof"].tmp).parent / "profile.yaml").read_text())
    p = subprocess.run([sys.executable, "-m", "biobox.cli", "backfill", "status", "--profile", str(pfile),
                        "--root", str(data), "--side", str(side), "--library", LIB, VER],
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    st = json.loads(p.stdout)
    assert {e["stage"]: e["state"] for e in st["queue"]} == {"A": "in_root", "B": "todo", "C": "todo", "D": "todo"}


# --- card B-86a's follow-ups -----------------------------------------------------------------------------------------


def test_b86c_pack_allowance_reads_the_cpu_with_the_profiles_slice(monkeypatch, tmp_path):
    from biobox.search import pack

    seen = []

    def fake(backfill_slice=None):  # in place of conftest's idle reading, which takes no slice
        seen.append(backfill_slice)
        return runstep.CpuUse()

    monkeypatch.setattr(runstep, "read_cpu", fake)
    prof = dataclasses.replace(c08.profile_at(tmp_path / "p"), backfill_slice=SLICE)
    pack._allowance(prof)(1)
    assert seen == [SLICE]
    seen.clear()
    pack._allowance(dataclasses.replace(prof, backfill_slice=None))(1)
    assert seen == [None]


def _function(script: Path, name: str) -> str:
    m = re.search(rf"^{name}\(\) \{{.*?^\}}\n", script.read_text(), re.M | re.S)
    assert m, f"{script.name}: no function {name}"
    return m.group(0)


def test_b86c_profile_copies_move_the_backfill_root_with_tmp(tmp_path):
    real = tmp_path / "real.yaml"
    real.write_text("tmp: /x/bio-box\nbackfill_root: /x/bio-box/backfill/root\nmem_scope: 4G\n")
    train, driver = POD_DIR / "release_train.sh", POD_DIR / "stage_driver.sh"
    work, c = tmp_path / "work", tmp_path / "c"
    script = (_function(train, "profile_copy_text") + _function(train, "make_profile")
              + "make_profile\n")
    env = dict(os.environ, WORK=str(work), LOGS=str(work / "logs"), REALPROF=str(real), PROF_COPY=str(work / "p.yaml"))
    subprocess.run(["bash", "-c", script], env=env, check=True)
    text = (work / "p.yaml").read_text()
    assert f"tmp: {work}/tmp\n" in text and f"backfill_root: {work}/tmp/backfill/root\n" in text
    script = ("refuse() { echo \"$*\"; exit 2; }\nfail() { echo \"$*\"; exit 1; }\n"
              + _function(driver, "profile_copy") + "profile_copy\n")
    c.mkdir()
    env = dict(os.environ, C=str(c), REALPROF=str(real), PROF=str(c / "p.yaml"))
    subprocess.run(["bash", "-c", script], env=env, check=True)
    text = (c / "p.yaml").read_text()
    assert f"tmp: {c}/tmp\n" in text and f"backfill_root: {c}/tmp/backfill/root\n" in text
    # every sed that gives a copy its own tmp gives it the backfill root under it too (a sed piped to cmp compares
    # with a copy made before the card: `profile_copy_same`)
    for sh in (train, driver):
        for cmd in re.findall(r"sed (?:[^\n]*\\\n)*[^\n]*", sh.read_text()):
            m = re.search(r"s#\^tmp:\.\*#tmp: ([^#]+)#", cmd)
            if m and "| cmp" not in cmd:
                assert f"s#^backfill_root:.*#backfill_root: {m.group(1)}/backfill/root#" in cmd, (sh.name, cmd)


def test_b86c_train_resume_accepts_a_copy_made_before_the_card(tmp_path):
    """A train launched before this card made its copy without moving `backfill_root`: its resume still compares
    equal (nothing in a train reads the key)."""
    train = POD_DIR / "release_train.sh"
    real = tmp_path / "real.yaml"
    real.write_text("tmp: /x/bio-box\nbackfill_root: /x/bio-box/backfill/root\n")
    work = tmp_path / "work"
    work.mkdir()
    old = work / "p.yaml"
    old.write_text(f"tmp: {work}/tmp\nbackfill_root: /x/bio-box/backfill/root\n")
    script = (_function(train, "profile_copy_text") + _function(train, "profile_copy_same")
              + "profile_copy_same\n")
    env = dict(os.environ, WORK=str(work), REALPROF=str(real), PROF_COPY=str(old))
    assert subprocess.run(["bash", "-c", script], env=env).returncode == 0
    old.write_text(f"tmp: {work}/tmp\nbackfill_root: /elsewhere\n")
    assert subprocess.run(["bash", "-c", script], env=env).returncode != 0


# --- memory (AGENTS §4.1, §4.2) --------------------------------------------------------------------------------------

CHILD = r"""
import json, sys
from pathlib import Path
from biobox.l1 import domains
root, side, hmm, out, tmp = (Path(x) for x in sys.argv[1:6])
p = domains.plan(root, "T", sys.argv[6], "synfam", "1", hmm, "gathering", 10**12, seq_stages=["T", "S0"], out=out,
                 side=side)
m = domains.merge(root, "T", "synfam", "1", tmp=tmp, out=out, side=side)
print(json.dumps({"plan": p, "merge": m}, sort_keys=True))
"""


def _to_side(root: Path, side: Path) -> None:
    """S0's completed scan moved from the data root into the backfill root, as the backfill leaves one."""
    for rel in (domains.scan_dir("S0", b47m.LIB, b47m.VER), f"l1/domains/library={b47m.LIB}-{b47m.VER}/stage=S0",
                f"ledger/stage=S0/step={b47m.STEP}", f"runs/stage=S0/{b47m.STEP}.json"):
        (side / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.move(root / rel, side / rel)


def _measured(root: Path, side: Path, hmm: Path, tmp: Path) -> tuple[int, str, dict]:
    name = root.parent.name
    peak, out, scratch = tmp / f"peak-{name}.json", tmp / f"out-{name}", tmp / f"scratch-{name}"
    scratch.mkdir()
    cmd = runstep.measured([sys.executable, "-c", CHILD, str(root), str(side), str(hmm), str(out), str(scratch), V],
                           peak, False)
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    assert p.returncode == 0, p.stderr[-4000:]
    rss, source = runstep.step_peak(peak)
    assert rss is not None, source
    res = json.loads(p.stdout.strip().splitlines()[-1])
    from biobox import io as bio
    src = bio.part_files(side / f"l1/domains/library={b47m.LIB}-{b47m.VER}/stage=S0")
    got = bio.part_files(out / f"l1/domains/library={b47m.LIB}-{b47m.VER}/stage=T")
    assert src and [f.read_bytes() for f in got] == [f.read_bytes() for f in src]
    return rss, source, res


@pytest.fixture(scope="module")
def stores(tmp_path_factory):
    out = {}
    hmm = tmp_path_factory.mktemp("b86c-hmm") / "stand-in.hmm"
    hmm.write_bytes(b"a stand-in for an HMM file: only its sha256 is read by a plan\n")
    for n in (b47m.SMALL, b47m.BIG):
        base = tmp_path_factory.mktemp(f"b86cx{n}")
        root = b47m._store(base, n)
        b47m._protein_seq(root, "S0")
        b47m._protein_seq(root, "T")
        b47m._as_completed_source(root, hmm)
        side = base / "bf" / "root"
        _to_side(root, side)
        out[n] = (root, side)
    return out, hmm


def test_b86c_side_copy_plan_and_merge_peak_memory_does_not_grow(stores, tmp_path, record_property):
    roots, hmm = stores
    got = {n: _measured(root, side, hmm, tmp_path) for n, (root, side) in roots.items()}
    record_property("b86c_peak_bytes", {n: g[0] for n, g in got.items()})
    print(f"B86c peaks {{copies: (bytes, source, result)}}: { {n: g for n, g in got.items()} }")
    for n, (_, _, res) in got.items():
        assert res["plan"]["shards"] == 0 and res["plan"]["copied_proteins"] == res["plan"]["proteins"] > 0, n
        assert res["plan"]["sources"] == ["S0"], n
    assert got[b47m.BIG][2]["plan"]["proteins"] >= 9 * got[b47m.SMALL][2]["plan"]["proteins"]
    growth = got[b47m.BIG][0] - got[b47m.SMALL][0]
    assert growth <= b47m.GROWTH_BOUND, (growth, got)
    assert max(g[0] for g in got.values()) <= b47m.PEAK_BOUND, got
