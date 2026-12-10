"""Ring R2, card B-86d (DEC-109; planning/design/B-86_idle_backfill.md §3.3, §6): a stage-library scanned into the
backfill root is admitted into the data root at the start of a release train, by one run-step per stage-library, and
only when it is complete and verified.

Fixture: the stages A to D of `test_b47b_domain_copies` (the micro-S0 proteins split by index) and its library of 15
lambda models, scanned into a backfill root as the backfill scans (`test_b86c_backfill_scan._side_scan`: plan, shards
and merge, each a run-step on the backfill root). The oracle of an admitted stage-library is the backfill root's own
files and their run records (byte for byte), and the data root's listing before admission.

- `backfill.admit`: of a complete and an incomplete backfill, only the complete one is admitted, by one run-step
  whose record names `biobox.backfill admit`; its files are the backfill root's, byte for byte; the admitted stage is
  a copy source for a later scan; a second call admits nothing. A file whose bytes are not its record's, a plan whose
  HMM is not the library's `refdb.yaml` entry (or a library not in it), and a stage whose `protein_seq` files are not
  the plan's are refused and nothing is written. A plan that copies from a stage in the backfill root is admitted
  after that stage, and refused when that stage is not admitted. DEC-109 (3): a new version of the library is admitted
  nowhere (and the call succeeds) while an annotated stage of the plan holds another version without a complete scan
  of the new one, and admitted when every annotated stage has one.
- `bio-box backfill admit` writes `admitted.tsv` (one row per admitted stage-library) and keeps the rows of the same
  release on a second call.
- `stage_check.py` item 5 accepts a domain record published by admission on a stage built at depth `called`, and
  checks its files as it checks a build's.
- The train (`release_train.sh`, stubbed host tools): a first launch runs admission once, between the pack plan check
  and the before listing, for the plan's stages, and admits only the complete backfill; a resume admits nothing.
- The train rehearsal over a built fixture root (needs MMseqs2, as build-stage does): the release cut after admission
  names in its manifest exactly the domain files its tokens read, family tokens of the admitted library exist, and the
  earlier release verifies with its manifest hash unchanged.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
import yaml

from biobox import backfill, catalog, cli, runstep
from biobox import stage as bs
from biobox.l1 import domains
from biobox.l1.genecall import GENE_CALL_VERSION as V

sys.path.insert(0, str(Path(__file__).parent))
import test_b47b_domain_copies as b47  # noqa: E402
import test_b86c_backfill_scan as b86c  # noqa: E402
import test_builders_out as c08  # noqa: E402
import test_micro_s0_domains as m0  # noqa: E402

pytestmark = [pytest.mark.r2, pytest.mark.covers("B-86d", "MR-08")]

LIB, VER = b47.LIB, b47.VER
SCAN = b47.SCAN
LIBV = f"{LIB}-{VER}"
REPO = Path(__file__).resolve().parents[2]
POD_DIR = REPO / "scripts/stress/build_stage_pod"
REL = "r26.11.2"


def _listing(root: Path) -> dict[str, str]:
    return b86c._listing(root)


def _sha(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def _refdb(path: Path, lib: Path, *, sha: str | None = None, name: str = LIB, version: str = VER) -> Path:
    path.write_text(yaml.safe_dump({"databases": [{"name": name, "version": version, "file": lib.name,
                                                   "sha256": sha or _sha(lib), "bytes": lib.stat().st_size}]}))
    return path


def _side_partial(w: dict, data: Path, side: Path, stage: str) -> None:
    """A stage's scan in the backfill root left before its merge: its plan and shards published, no merge record."""
    side.mkdir(parents=True, exist_ok=True)
    com = ["--root", str(data), "--side", str(side), "--stage", stage, "--library", LIB, "--library-version", VER]
    assert b47._run(w["prof"], side, stage, f"{SCAN}.plan", ["stage", "domains", "plan", *com, "--hmm", str(w["lib"]),
                                                            "--cutoff", "gathering", "--shard-residues",
                                                            str(w["size"])]) == 0
    for k in range(len(domains.read_plan(data, stage, LIB, VER, side=side)["shards"])):
        assert b47._run(w["prof"], side, stage, f"{SCAN}.shard-{k:05d}",
                        ["stage", "domains", "shard", *com, "--hmm", str(w["lib"]), "--shard", str(k), "--cpus", "1",
                         "--tmp", str(w["scratch"])]) == 0


def _scan_files(root: Path, stage: str) -> dict[str, bytes]:
    """Every file of the stage's scan of the library: plan, shard records, domain files and ledger."""
    d = root / domains.scan_dir(stage, LIB, VER)
    out = {p.relative_to(root).as_posix(): p.read_bytes() for p in sorted(d.rglob("*")) if p.is_file()}
    return {**out, **b47._outputs(root, stage)}


def _inputs_record(root: Path, stage: str) -> None:
    """The `inputs` run record a built stage has (the train counts a run directory without one as unfinished)."""
    rec = root / f"runs/stage={stage}/inputs.json"
    rec.write_text(json.dumps({"stage": stage, "step": "inputs", "exit_code": 0, "outputs": [], "argv": [],
                               "started_at": "2026-11-18T00:00:00+00:00", "cpu_min": 0.0, "wall_s": 0.0}))


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    base = tmp_path_factory.mktemp("b86d")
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
        b86c._genecall_record(r0, s)
        _inputs_record(r0, s)
        sets[s] = set(rows.column("protein_uid").to_pylist())
    size = sum(lengths[u] for u in sets["B"]) // 2 + max(lengths.values())
    w = {"base": base, "lib": lib, "r0": r0, "size": size, "scratch": base / "scratch",
         "prof": c08.profile_at(base / "prof"), "refdb": _refdb(base / "refdb.yaml", lib)}
    # the backfill root of the tests: B complete, C scanned up to its merge (incomplete)
    side0 = base / "bf0" / "root"
    b86c._side_scan(w, r0, side0, "B")
    _side_partial(w, r0, side0, "C")
    w["side0"] = side0
    return w


def _roots(w: dict, tmp_path: Path) -> tuple[Path, Path]:
    data, side = b47._copy(w["r0"], tmp_path / "data"), tmp_path / "bf" / "root"
    shutil.copytree(w["side0"], side, symlinks=True)
    return data, side


def _admit(w: dict, data: Path, side: Path, stages, **kw) -> tuple[int, list[dict]]:
    return backfill.admit(w["prof"], data, side, list(stages), refdb=kw.pop("refdb", w["refdb"]),
                          run=b86c._runner(kw.pop("calls", None)), **kw)


def _by(rows: list[dict]) -> dict[str, dict]:
    return {f"{r['stage']}/{r['library']}": r for r in rows}


# --- admission -------------------------------------------------------------------------------------------------------


def test_b86d_admits_only_the_complete_backfill(world, tmp_path):
    w = world
    data, side = _roots(w, tmp_path)
    before, side_before = _listing(data), _listing(side)
    calls: list = []
    code, rows = _admit(w, data, side, ["A", "B", "C", "D"], calls=calls)
    assert code == 0, rows
    got = _by(rows)
    assert got[f"B/{LIBV}"]["state"] == "admitted" and got[f"C/{LIBV}"]["state"] == "incomplete"
    assert set(got) == {f"B/{LIBV}", f"C/{LIBV}"}  # A and D have no scan in the backfill root
    assert calls == [("B", SCAN)]  # one run-step for the stage-library, on the data root
    # the admitted files are the backfill root's, byte for byte, and nothing of C is in the data root
    assert _scan_files(data, "B") == _scan_files(side, "B") != {}
    assert _scan_files(data, "C") == {}
    after = _listing(data)
    assert {k: v for k, v in after.items() if k in before} == before  # nothing in the data root changed
    new = sorted(set(after) - set(before))
    assert new and all("stage=B" in p.split("/") for p in new)
    assert _listing(side) == side_before  # the backfill root is read only
    rec = json.loads((data / f"runs/stage=B/{SCAN}.json").read_text())
    assert backfill.admitted_by_backfill(rec)
    assert sorted(o["path"] for o in rec["outputs"]) == sorted(_scan_files(side, "B"))
    assert got[f"B/{LIBV}"]["files"] == len(rec["outputs"])
    assert got[f"B/{LIBV}"]["bytes"] == sum(o["bytes"] for o in rec["outputs"])
    side_cpu = sum(json.loads(p.read_text())["cpu_min"] for p in (side / "runs/stage=B").glob(f"{SCAN}*.json"))
    assert got[f"B/{LIBV}"]["backfill_cpu_min"] == pytest.approx(side_cpu)
    # the admitted stage is a copy source for a later scan, as a build's is
    srcs, _ = domains.sources(data, "C", LIB, VER, _sha(w["lib"]), "gathering", ["B"])
    assert [s["stage"] for s in srcs] == ["B"]
    # a second call admits nothing and writes nothing
    calls.clear()
    code, rows = _admit(w, data, side, ["A", "B", "C", "D"], calls=calls)
    assert code == 0 and calls == []
    assert {k: r["state"] for k, r in _by(rows).items()} == {f"B/{LIBV}": "in_root", f"C/{LIBV}": "incomplete"}
    assert _listing(data) == after


def test_b86d_admits_only_the_stages_named(world, tmp_path):
    w = world
    data, side = _roots(w, tmp_path)
    before = _listing(data)
    calls: list = []
    code, rows = _admit(w, data, side, ["A", "D"], calls=calls)
    assert code == 0 and rows == [] and calls == []
    assert _listing(data) == before


def _bad_domain_file(w, data, side):
    p = next((side / f"l1/domains/library={LIBV}/stage=B").rglob("*.parquet"))
    raw = bytearray(p.read_bytes())
    raw[len(raw) // 2] ^= 0xFF  # the same size, other bytes
    p.write_bytes(bytes(raw))


def _bad_refdb_sha(w, data, side):
    _refdb(w["refdb_tmp"], w["lib"], sha="0" * 64)


def _not_in_refdb(w, data, side):
    _refdb(w["refdb_tmp"], w["lib"], name="other")


def _bad_protein_seq(w, data, side):
    p = next((data / f"l0seq/protein_seq/gene_call_version={V}/stage=B").rglob("*.parquet"))
    p.write_bytes(p.read_bytes() + b"\0")


@pytest.mark.parametrize("defect,why", [
    (_bad_domain_file, "sha256"),
    (_bad_refdb_sha, "refdb"),
    (_not_in_refdb, "refdb"),
    (_bad_protein_seq, "bytes"),
], ids=["domain-file-bytes", "hmm-not-refdbs", "library-not-in-refdb", "protein-seq-size"])
def test_b86d_refuses_a_backfill_that_does_not_verify(world, tmp_path, defect, why):
    w = dict(world, refdb_tmp=tmp_path / "refdb.yaml")
    _refdb(w["refdb_tmp"], w["lib"])
    data, side = _roots(w, tmp_path)
    defect(w, data, side)
    before = _listing(data)
    code, rows = _admit(w, data, side, ["B"], refdb=w["refdb_tmp"])
    assert code == 1, rows
    r = _by(rows)[f"B/{LIBV}"]
    assert r["state"] == "refused" and why in r["why"], r
    assert _listing(data) == before  # nothing published
    assert not (data / f"runs/stage=B/{SCAN}.json").exists()


def test_b86d_a_plan_copying_from_the_backfill_root_is_admitted_after_its_source(world, tmp_path):
    w = world
    data, side = b47._copy(w["r0"], tmp_path / "data"), tmp_path / "bf" / "root"
    b86c._side_scan(w, data, side, "A", seq=("A",))
    b86c._side_scan(w, data, side, "B", seq=("B", "A"))
    assert [s.get("root") for s in domains.read_plan(data, "B", LIB, VER, side=side)["copy"]["sources"]] == ["side"]
    before = _listing(data)
    # without its source among the stages, B is refused and nothing is written
    code, rows = _admit(w, data, side, ["B"])
    assert code == 1 and _by(rows)[f"B/{LIBV}"]["state"] == "refused" and "A" in _by(rows)[f"B/{LIBV}"]["why"]
    assert _listing(data) == before
    # with it, whatever the order given, the source is admitted first
    calls: list = []
    code, rows = _admit(w, data, side, ["B", "A"], calls=calls)
    assert code == 0, rows
    assert calls == [("A", SCAN), ("B", SCAN)]
    for s in ("A", "B"):
        assert _scan_files(data, s) == _scan_files(side, s) != {}


def _other_version(data: Path, stage: str) -> None:
    """The stage annotated in the data root with another version of the library (`test-0`), as a build leaves it."""
    p = data / f"l1/domains/library={LIB}-0/stage={stage}/part-0.parquet"
    p.parent.mkdir(parents=True)
    p.write_bytes(b"x")
    (data / f"runs/stage={stage}/domains-{LIB}-0.json").write_text(json.dumps({"stage": stage, "outputs": []}))


def test_b86d_a_new_version_is_held_unless_every_annotated_stage_has_it(world, tmp_path):
    """DEC-109 (3): no release holds two Pfam versions. A holds test-0; B's complete test-1 scan is not admitted while
    A (annotated, in the plan) has no complete test-1 scan: nothing is written and the call succeeds."""
    w = world
    data, side = _roots(w, tmp_path)
    _other_version(data, "A")
    before = _listing(data)
    calls: list = []
    code, rows = _admit(w, data, side, ["A", "B", "C", "D"], calls=calls)
    assert code == 0, rows  # not a failure: the train goes on at the old version
    assert calls == [] and _listing(data) == before
    r = _by(rows)[f"B/{LIBV}"]
    assert r["state"] == "held" and f"{LIB}-0" in r["why"] and "A" in r["why"], r
    # A out of the plan: no stage of the release holds another version, and B is admitted
    code, rows = _admit(w, data, side, ["B", "C", "D"], calls=calls)
    assert code == 0 and _by(rows)[f"B/{LIBV}"]["state"] == "admitted" and calls == [("B", SCAN)]


def test_b86d_a_new_version_is_admitted_when_every_annotated_stage_has_it(world, tmp_path):
    w = world
    data, side = _roots(w, tmp_path)
    _other_version(data, "B")  # B holds test-0 and has a complete test-1 scan: the only annotated stage
    calls: list = []
    code, rows = _admit(w, data, side, ["A", "B", "C", "D"], calls=calls)
    assert code == 0 and _by(rows)[f"B/{LIBV}"]["state"] == "admitted" and calls == [("B", SCAN)], rows
    assert _scan_files(data, "B") == _scan_files(side, "B")


def test_b86d_cli_writes_admitted_tsv_and_keeps_the_rows_of_the_release(world, tmp_path):
    w = world
    data, side = _roots(w, tmp_path)
    pfile = Path(w["prof"].tmp).parent / "profile.yaml"
    tsv = tmp_path / "work" / "admitted.tsv"
    tsv.parent.mkdir()

    def cli_admit(release: str) -> subprocess.CompletedProcess:
        return subprocess.run([sys.executable, "-m", "biobox.cli", "backfill", "admit", "--profile", str(pfile),
                               "--root", str(data), "--side", str(side), "--stages", "A,B,C,D", "--refdb",
                               str(w["refdb"]), "--tsv", str(tsv), "--release", release],
                              capture_output=True, text=True)

    p = cli_admit(REL)
    assert p.returncode == 0, p.stderr
    rows = [ln.split("\t") for ln in tsv.read_text().splitlines()]
    assert rows[0] == ["release", "stage", "library", "files", "bytes", "backfill_cpu_min"]
    assert [r[:3] for r in rows[1:]] == [[REL, "B", LIBV]]
    assert _scan_files(data, "B") == _scan_files(side, "B")
    first = tsv.read_text()
    p = cli_admit(REL)  # admits nothing more and keeps the release's row
    assert p.returncode == 0, p.stderr
    assert tsv.read_text() == first
    p = cli_admit("r26.11.3")  # another release: its own rows only
    assert p.returncode == 0, p.stderr
    assert tsv.read_text().splitlines()[1:] == []


# --- stage_check.py item 5 --------------------------------------------------------------------------------------------


def _td():
    spec = importlib.util.spec_from_file_location("test_stage_driver", REPO / "tests/r1/test_stage_driver.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["test_stage_driver"] = mod
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture
def no_minced(monkeypatch):
    from biobox.l1 import crispr

    monkeypatch.setattr(crispr, "minced_version", lambda: "0.4.2")


def _admitted_stage(S):
    """ZQ built at depth `called` and its Pfam scan admitted from the backfill root: one domain record, no plan or
    shard record, no near-Cas CRISPR producer (it runs only inside an annotated build, design §4.4)."""
    recs = S["records"]["ZQ"]
    for k in ("domains-pfam-38.2.plan", "domains-pfam-38.2.shard-00000", f"crispr-{S['p2']}"):
        recs.pop(k)
    S["T"].pop("feat2")
    S["T"].pop("elem2")
    S["T"].pop("cled2")


def _admit_argv(r: dict, admitted: bool = True) -> None:
    """The domain record's argv (as run-step records it), then the snapshots made again."""
    root = r["root"]
    p = root / "runs/stage=ZQ/domains-pfam-38.2.json"
    rec = json.loads(p.read_text())
    rec["argv"] = (["nice", "-n", "19", sys.executable, "-m", "biobox.backfill", "admit", "--stage", "ZQ"] if admitted
                   else [sys.executable, "-m", "biobox.cli", "stage", "domains", "merge", "--stage", "ZQ"])
    p.write_text(json.dumps(rec))
    lines = sorted(f"{q.relative_to(root)}\t{q.stat().st_size}\t{q.stat().st_mtime}" for q in root.rglob("*")
                   if q.is_file())
    (r["after"] / "listing.tsv").write_text("".join(ln + "\n" for ln in lines))
    (r["before"] / "listing.tsv").write_text(
        "".join(ln + "\n" for ln in lines if "/stage=ZQ/" not in "/" + ln.split("\t")[0]))


def test_b86d_stage_check_accepts_an_admitted_domain_record(tmp_path, monkeypatch, no_minced):
    td = _td()
    r = td.build_root(tmp_path, _admitted_stage, _admit_argv, depth="called", library=None)
    rc, s = td.run_check(r, monkeypatch)
    assert rc == 0, s["failed"]
    got = s["admitted"]["pfam-38.2"]
    assert got["copy_check"]["copied_proteins"] == 1 and got["domain_rows"] == 2


def test_b86d_stage_check_checks_an_admitted_record_as_a_builds(tmp_path, monkeypatch, no_minced):
    td = _td()

    def both(S):
        _admitted_stage(S)
        td._copied_row_differs(S)

    r = td.build_root(tmp_path, both, _admit_argv, depth="called", library=None)
    rc, s = td.run_check(r, monkeypatch)
    assert rc == 1 and any("copied rows from OA differ" in f for f in s["failed"]), s["failed"]


def test_b86d_stage_check_still_refuses_a_domain_record_not_from_admission(tmp_path, monkeypatch, no_minced):
    td = _td()
    r = td.build_root(tmp_path, _admitted_stage, lambda r: _admit_argv(r, admitted=False), depth="called",
                      library=None)
    rc, s = td.run_check(r, monkeypatch)
    assert rc == 1 and any("domain records without a library" in f for f in s["failed"]), s["failed"]


# --- the train -------------------------------------------------------------------------------------------------------


def _train_world(tmp_path: Path, root: Path, side: Path, refdb: Path, plan: dict | None, *,
                 real_build: bool = False) -> dict:
    """`release_train.sh` with the host tools stubbed (as tests/r1/test_c46_release_train.py's A-25 world): the
    admission unit (and with `real_build`, build-stage and `release verify`, `train_plan.py` and `train_check.py`)
    run for real on this interpreter; the rest answer as the host would."""
    pod = tmp_path / "if2453"
    fake, bin_dir, tree = tmp_path / "fakebin", tmp_path / "bin", tmp_path / "tree"
    work, host_tmp, capture = pod / "c46" / "train", pod / "bio-box", tmp_path / "capture.log"
    for d in (fake, bin_dir, tree / "scripts", tree / "profiles", host_tmp):
        d.mkdir(parents=True, exist_ok=True)
    plan_file = tmp_path / "plan.json"
    if plan is not None:
        plan_file.write_text(json.dumps(plan))
    prof = tree / "profiles" / "host.yaml"
    prof.write_text(yaml.safe_dump({
        "max_threads_day": 64, "max_threads_night": 64, "mem_scope": "8G", "tmp": str(host_tmp),
        "durable": str(tmp_path / "durable"), "bulk": str(tmp_path / "bulk"), "nice_monolithic": 19,
        "nice_fanout": 15, "day_start_hour": 8, "day_end_hour": 20, "cpu_min_per_process": 300,
        "small_file_floor_bytes": 1000, "backfill_root": str(side)}))
    real = '"$REAL_PYTHON"'
    stubs = {
        "systemd-run": ('#!/bin/sh\nwhile [ $# -gt 0 ]; do\n'
                        '  case "$1" in --user|--scope|--quiet|--collect|--unit=*) shift ;; -p) shift 2 ;; *) break ;; '
                        'esac\ndone\nexec "$@"\n'),
        "nice": '#!/bin/sh\n[ "$1" = -n ] && shift 2\nexec "$@"\n',
        "ionice": '#!/bin/sh\nwhile [ $# -gt 0 ]; do case "$1" in -c|-n) shift 2 ;; *) break ;; esac; done\nexec "$@"\n',
        "sleep": "#!/bin/sh\nexit 0\n",
        "systemctl": ('#!/bin/sh\ncase "$*" in\n  *is-active*) exit 3 ;;\n'
                      '  *show*-p*ActiveState*) echo inactive; exit 0 ;;\nesac\nexit 0\n'),
        # bb_ro: `singularity exec [--cleanenv] [--env V] [--bind V] ... IMAGE python ...`
        "singularity": (
            '#!/bin/bash\nshift\nwhile [ $# -gt 0 ]; do case "$1" in --cleanenv) shift ;; --env|--bind) shift 2 ;; '
            '*) break ;; esac; done\nshift\n'
            'case "$*" in\n'
            + ('  *train_plan.py*|*" release verify "*) shift; PATH="$ORIG_PATH" exec ' + real + ' "$@" ;;\n'
               if real_build else
               '  *train_plan.py*--json*) cat "$FAKE_PLAN"; exit 0 ;;\n  *train_plan.py*) echo "Action: cut"; exit 0 ;;\n'
               '  *" release verify "*) echo "release R: verified, manifest hash abc123"; exit 0 ;;\n')
            + '  *train_est.py*) echo "{}"; exit 0 ;;\n'
            '  *"cli releases "*) echo "listed"; exit 0 ;;\n'
            '  *" pack verify "*) echo "pack verified"; exit 0 ;;\n'
            'esac\necho "RESULT: fake"\nexit 0\n'),
        "python3": (
            '#!/bin/sh\ncase "${2:-}" in -c|-) exec ' + real + ' "$@" ;; esac\n'
            'case "$*" in\n'
            + ('  *train_check.py*) PATH="$ORIG_PATH" exec ' + real + ' "$@" ;;\n' if real_build else
               '  *train_check.py*)\n    out=""; prev=""\n'
               '    for a in "$@"; do [ "$prev" = "--out" ] && out=$a; prev=$a; done\n'
               '    mkdir -p "$out"\n    printf "path\\tbytes\\tsha256\\n" > "$out/root_added.tsv"\n'
               '    echo "# announcement" > "$out/announcement.md"\n    echo "check $*" >> "$CAPTURE_LOG"\n'
               '    echo "check ok" ;;\n')
            + '  *) echo "{}" ;;\nesac\nexit 0\n'),
    }
    for name, body in stubs.items():
        p = fake / name
        p.write_text(body)
        p.chmod(0o755)
    build = (f'  build-stage) PATH="$ORIG_PATH" {real} -m biobox.cli "$@" >> "$log" 2>&1; rc=$? ;;\n' if real_build
             else '  build-stage) rel=""; prev=""; for a in "$@"; do [ "$prev" = "--release" ] && rel=$a; prev=$a; '
                  'done\n    echo "build-stage: stage X and release $rel: all 9 steps done" >> "$log"; rc=0 ;;\n')
    (tree / "scripts" / "pod_run.sh").write_text(
        '#!/bin/bash\nlog=""; unit=""\n'
        'while [ $# -gt 0 ]; do\n  case "$1" in\n    --log) log=$2; shift 2 ;;\n    --*) shift 2 ;;\n'
        '    *) unit=$1; shift; break ;;\n  esac\ndone\n'
        'echo "pod_run unit=$unit cmd=$*" >> "$CAPTURE_LOG"\nmkdir -p "$(dirname "$log")"\nrc=0\n'
        'case "$1" in\n'
        f'  backfill) PATH="$ORIG_PATH" {real} -m biobox.cli "$@" >> "$log" 2>&1; rc=$? ;;\n'
        + build +
        '  pack) echo "pack 02dec8312fff239cfed68b255e02f60e built" >> "$log" ;;\n'
        'esac\necho "pod_run: $unit exited $rc" >> "$log"\nexit 0\n')
    (tree / "scripts" / "release_examples.sh").write_text("#!/bin/sh\nexit 0\n")
    drv = bin_dir / "release_train.sh"
    drv.write_text((POD_DIR / "release_train.sh").read_text().replace("/tmp/if2453", str(pod)))
    for other in POD_DIR.iterdir():
        link = bin_dir / other.name
        if other.name != "release_train.sh" and not link.exists():
            link.symlink_to(other)
    capture.write_text("")
    keep = ("PACK_PARTS", "PACK_JOBS", "PACK_MEM", "EX_THREADS", "EX_MEM", "BIOBOX_TRAIN_NOW", "T", "J", "CPUS", "Q",
            "SIDE", "REFDB", "BIOBOX_STAGING")
    env = {**{k: v for k, v in os.environ.items() if k not in keep},
           "PATH": f"{fake}:{os.environ['PATH']}", "ORIG_PATH": os.environ["PATH"], "CAPTURE_LOG": str(capture),
           "FAKE_PLAN": str(plan_file), "REAL_PYTHON": sys.executable, "TREE": str(tree), "ROOT": str(root),
           "WORK": str(work), "PROFILE": str(prof), "REAL_ROOT": str(tmp_path / "other_root"), "START_MIN_GB": "0",
           "TMP_MIN_GB": "0", "REFDB": str(refdb), "BIOBOX_TRAIN_NOW": "2026-11-24T22:00:00", "T": "1", "J": "1",
           "CPUS": "1"}
    return {"drv": drv, "env": env, "work": work, "capture": capture, "prof": prof}


def _train(tw: dict, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["bash", str(tw["drv"]), "run", "--no-live-cpu", *args], env=tw["env"], capture_output=True,
                          text=True, timeout=1800)


def _units(tw: dict, kind: str) -> list[str]:
    return [ln for ln in tw["capture"].read_text().splitlines() if ln.startswith("pod_run unit=") and f"-{kind}-" in
            ln.split()[1]]


def test_b86d_train_admits_on_a_first_launch_only(world, tmp_path):
    w = world
    data, side = _roots(w, tmp_path)
    plan = {"release": REL, "stages": ["A", "B", "C", "D"], "new_stages": ["A", "B", "C", "D"], "latest_release": None,
            "nothing_new": False, "earlier_manifest_releases": [],
            "last_stage": {"stage": "D", "depth": "called", "genomes": "g.json", "objects": "o.json", "crispr": False}}
    tw = _train_world(tmp_path, data, side, w["refdb"], plan)
    got = _train(tw)
    assert got.returncode == 0, got.stdout + got.stderr
    admits = _units(tw, "admit")
    assert len(admits) == 1 and " --stages A,B,C,D " in admits[0] + " " and f" --side {side} " in admits[0] + " "
    lines = tw["capture"].read_text().splitlines()
    assert lines.index(admits[0]) < next(i for i, ln in enumerate(lines) if "cmd=build-stage " in ln)
    work = tw["work"]
    rows = [ln.split("\t") for ln in (work / "admitted.tsv").read_text().splitlines()]
    assert [r[:3] for r in rows[1:]] == [[REL, "B", LIBV]]
    assert _scan_files(data, "B") == _scan_files(side, "B") and _scan_files(data, "C") == {}
    # the admitted files are in the before listing: taken after admission (step 2), so no stray in the release check
    listed = {ln.split("\t")[0] for ln in (work / "before/listing.tsv").read_text().splitlines()}
    assert set(_scan_files(data, "B")) <= listed
    log = (work / "driver.log").read_text()
    assert log.index("admission") < log.index("before: ")
    assert f"--admitted {work}/admitted.tsv" in tw["capture"].read_text()  # train_check reports it
    # a resume (the release started, no manifest) admits nothing, though C's scan is complete by then
    (data / f"runs/stage={REL}").mkdir(parents=True)
    (data / f"runs/stage={REL}/tokens.json").write_text("{}")
    com = ["--root", str(data), "--side", str(side), "--stage", "C", "--library", LIB, "--library-version", VER]
    assert b47._run(w["prof"], side, "C", SCAN, ["stage", "domains", "merge", *com, "--tmp", str(w["scratch"])]) == 0
    table = (work / "admitted.tsv").read_text()
    got = _train(tw)
    assert got.returncode == 0, got.stdout + got.stderr
    assert "resume" in (work / "driver.log").read_text().split("release_train run:")[-1]
    assert len(_units(tw, "admit")) == 1
    assert _scan_files(data, "C") == {}
    assert (work / "admitted.tsv").read_text() == table


def test_b86d_train_without_a_backfill_root_admits_nothing(world, tmp_path):
    w = world
    data = b47._copy(w["r0"], tmp_path / "data")
    plan = {"release": REL, "stages": ["A"], "new_stages": ["A"], "latest_release": None, "nothing_new": False,
            "earlier_manifest_releases": [],
            "last_stage": {"stage": "A", "depth": "called", "genomes": "g.json", "objects": "o.json", "crispr": False}}
    tw = _train_world(tmp_path, data, tmp_path / "no-such-root", w["refdb"], plan)
    before = _listing(data)
    got = _train(tw)
    assert got.returncode == 0, got.stdout + got.stderr
    assert _units(tw, "admit") == []
    assert (tw["work"] / "admitted.tsv").read_text().splitlines() == [
        "release\tstage\tlibrary\tfiles\tbytes\tbackfill_cpu_min"]
    assert _listing(data) == before


# --- the train rehearsal over a built root ---------------------------------------------------------------------------


@pytest.mark.skipif(c08.MMSEQS is None, reason="build-stage clusters with MMseqs2 (in the image)")
def test_b86d_train_rehearsal_release_names_the_admitted_files(tmp_path):
    w = c08.Work(tmp_path / "work")
    w.prepare()
    prof = c08.profile_at(tmp_path / "prof")
    root, side = tmp_path / "root", tmp_path / "bf" / "root"

    def build(stage: str, release: str | None, stages: tuple[str, ...] | None) -> None:
        b = bs.Build(root=root, stage=stage, release=release, stages=stages, genomes=w.genomes(stage),
                     objects=w.objects(stage), threads=1)
        assert bs.build_stage(prof, b, run=lambda *a, **kw: runstep.run_step(
            *a, clock=lambda: c08.NOON_MONDAY, load=lambda: 0.0, **kw), clock=lambda: c08.NOON_MONDAY,
            load=lambda: 0.0) == 0

    build("S0", "r26.11.1", ("S0",))
    build("S1", None, None)
    c08.write_library(root, w.lib)
    wd = {"prof": prof, "lib": w.lib, "size": 10**9, "scratch": tmp_path / "scan-scratch"}
    b86c._side_scan(wd, root, side, "S0")  # complete
    _side_partial(wd, root, side, "S1")  # incomplete
    refdb = _refdb(tmp_path / "refdb.yaml", w.lib)
    earlier = catalog.manifest_hash(catalog.read_manifest(catalog.manifest_path(root, "r26.11.1")))

    tw = _train_world(tmp_path, root, side, refdb, None, real_build=True)
    from biobox.l2 import cluster as l2cluster

    tw["env"]["CLUSTER_METHOD"] = l2cluster.DEFAULT_CLUSTERING_MODE
    got = _train(tw, "--date", "2026-11-19")
    work = tw["work"]
    assert got.returncode == 0, (got.stdout + got.stderr)[-6000:] + (work / "driver.log").read_text()[-4000:]
    assert (work / "DONE").read_text().split() == [REL]
    rows = [ln.split("\t") for ln in (work / "admitted.tsv").read_text().splitlines()]
    assert [r[:3] for r in rows[1:]] == [[REL, "S0", LIBV]]
    assert _scan_files(root, "S1") == {}  # the incomplete scan stays out
    # the release's tokens and manifest name the same domain files: the admitted ones
    man = catalog.read_manifest(catalog.manifest_path(root, REL))
    in_man = sorted(f["path"] for f in man["files"] if f["table"] == "l1_domains")
    from biobox.l3 import tokens

    read = sorted(p.relative_to(root).as_posix() for p in tokens._domain_files(root, LIBV, man["stages"]))
    admitted = json.loads((root / f"runs/stage=S0/{SCAN}.json").read_text())
    adm_dom = sorted(o["path"] for o in admitted["outputs"] if o["path"].startswith("l1/domains/"))
    assert in_man == read == adm_dom != []
    assert any(f["path"].startswith(f"ledger/stage=S0/step={SCAN}/") for f in man["files"])
    dict_files = [root / f["path"] for f in man["files"] if f["table"] == "token_dict"]
    sources = pa.concat_tables(pq.read_table(f, columns=["level", "source"], partitioning=None)
                               for f in dict_files).to_pylist()
    assert any(r["level"] == "family" and r["source"] == LIBV for r in sources)
    # earlier releases verify, their manifest unchanged
    assert catalog.manifest_hash(catalog.read_manifest(catalog.manifest_path(root, "r26.11.1"))) == earlier
    for r in ("r26.11.1", REL):
        assert cli.main(["release", "verify", "--root", str(root), "--release", r]) == 0, r
    # the release check reports the admission apart and lists its files for the durable copy
    report = (work / "check/report.txt").read_text()
    assert "admitted from the backfill" in report and "S0" in report
    added = {ln.split("\t")[0] for ln in (work / "root_added.tsv").read_text().splitlines()[1:]}
    assert set(adm_dom) <= added and f"runs/stage=S0/{SCAN}.json" in added
