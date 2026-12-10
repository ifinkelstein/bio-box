"""Ring R1: a wave's fixed overhead per stage (card B-85).

(2) `stage_driver.sh after` checks a retired release (one with `archived/release=<R>.json`, cards C-54, R-04, A-34)
against its archive record, not by a second full `release verify`: `catalog.verify_manifest` runs on it as `release
verify` runs it (the record's own checks: valid against the manifest, its removed files absent, every other listed
file present with the manifest's size and sha256, no stray in the release's scope), and the sha256 of a file that
`after`'s own snapshot hashed a moment before is taken from that snapshot instead of being read again. A live release
is verified in full, as before. The verification's record for the next stage of a wave (`verified.share`, card A-30)
keeps the same facts.

(3) `stage_wave.sh --rehearse-kinds` rehearses before the first stage: `stage_driver.sh <S> rehearse` for every stage
of the wave in order, so that the first stage of each conf kind rehearses in full as the wave's and every later stage
of the kind takes it (the driver's own rule, card A-30).

The driver runs in the `World` of tests/r1/test_stage_driver.py (its stubs, a copy with `/tmp/if2453` rewritten),
with one change here: `release verify` and the driver's inline record check run on the real code (a wrapper in front
of the stub `singularity`), over a root built with the real catalog code (the helpers of
tests/r1/test_c54_release_retire.py) and a release retired with `bio-box release retire`. Nothing of the pod's
`/tmp/if2453` and nothing under /stor is read or written.
"""
from __future__ import annotations

import json
import random
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pyarrow as pa
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_c54_release_retire as c54  # noqa: E402  (the sibling modules, never `from tests.r1 import`)
import test_stage_driver as sd  # noqa: E402

from biobox import catalog, cli, io  # noqa: E402
from biobox.registry.schemas import TABLES  # noqa: E402

pytestmark = pytest.mark.covers("B-85")  # ring R1 by directory (tests/conftest.py)

REPO = Path(__file__).resolve().parents[2]
RETIRED, LIVE = "r26.11.1", "r26.11.2"

# `singularity exec ... <image> python ...`: `release verify` and an inline `python -c` (the driver's record check)
# run on the real code with the repository's src/; every other call goes to the stub of test_stage_driver.py. A call
# of the record check is logged as `b85check <its arguments>` (not its code); B85_CHECK_RC makes it exit with that
# status without running.
SING = r"""#!/bin/bash
[ "${1:-}" = exec ] || exec "$B85_SING_ORIG" "$@"
all=("$@")
shift
while [ $# -gt 0 ]; do case "$1" in --cleanenv) shift ;; --env|--bind|--pwd) shift 2 ;; *) break ;; esac; done
shift
if [ "${1:-}" = python ] && [ "${2:-}" = -c ]; then
  echo "b85check ${*:4}" >> "$FAKE_LOG"
  [ -n "${B85_CHECK_RC:-}" ] && exit "$B85_CHECK_RC"
  shift
  exec env PYTHONPATH="$B85_SRC" "$REAL_PYTHON" "$@"
fi
if [ "${1:-} ${2:-} ${3:-} ${4:-} ${5:-}" = "python -m biobox.cli release verify" ]; then
  echo "singularity ${all[*]}" >> "$FAKE_LOG"
  shift
  exec env PYTHONPATH="$B85_SRC" "$REAL_PYTHON" "$@"
fi
exec "$B85_SING_ORIG" "${all[@]}"
"""


def _real_verify(w: sd.World) -> None:
    orig = w.fake / "singularity.orig"
    if not orig.exists():
        (w.fake / "singularity").rename(orig)
    (w.fake / "singularity").write_text(SING)
    (w.fake / "singularity").chmod(0o755)


def _env(w: sd.World, **extra: str) -> dict:
    return {"B85_SING_ORIG": str(w.fake / "singularity.orig"), "B85_SRC": str(REPO / "src"), **extra}


def _big_seq(root: Path, stage: str, mb: int, seed: int) -> None:
    """The stage's protein_seq file made large (`mb` rows of 1 MiB of letters): a file whose hashing takes time."""
    rng = random.Random(seed)
    table = bytes(65 + (i % 25) for i in range(256))
    seqs = [rng.randbytes(1 << 20).translate(table).decode("ascii") for _ in range(mb)]
    spec = TABLES["protein_seq"]
    t = pa.table({"protein_uid": pa.array([i.to_bytes(16, "big") for i in range(mb)], pa.binary(16)),
                  "protein_digest": pa.array([bytes(32)] * mb, pa.binary(32)),
                  "length": pa.array([1 << 20] * mb, pa.uint32()),
                  "seq": pa.array(seqs, pa.string())}, schema=spec.schema)
    path = root / spec.location / "gene_call_version=pyrodigal-3.6.3" / f"stage={stage}" / "protein_prefix=all" / "part-0.parquet"
    path.unlink()
    io.write_table(t, spec, path)


def _retire(root: Path, tmp: Path, release: str, keep_latest: int) -> Path:
    tar = tmp / f"{release}.tar"
    sha = c54._make_backup_tar(root, release, tar)
    assert cli.main(["release", "retire", "--root", str(root), "--release", release, "--keep-latest",
                     str(keep_latest), "--tar", f"{tar}={sha}", "--copy", c54._copy_arg(sha, tar.name)]) == 0
    return tar


def _world(tmp_path: Path, releases=((RETIRED, ("S0",)), (LIVE, ("S0", "S1"))), retire=(RETIRED,), keep_latest=1,
           big_mb=0) -> sd.World:
    """A World whose root is real: stages S0, S1 (and more), releases over them, `retire` retired with their tars."""
    w = sd._a30_world(tmp_path)
    shutil.rmtree(w.root)
    w.root.mkdir()
    stages = sorted({s for _, ss in releases for s in ss})
    for k, s in enumerate(stages):
        c54._write_minimal_stage(w.root, s)
        if big_mb:
            _big_seq(w.root, s, big_mb, seed=85 + k)
    for r, ss in releases:
        c54._write_minimal_release(w.root, r, list(ss))
    w.tars = {r: _retire(w.root, tmp_path, r, keep_latest) for r in retire}
    assert all(catalog.is_archived(w.root, r) for r in retire)
    _real_verify(w)
    return w


def _before(w: sd.World, stage: str | None = None, **env: str) -> None:
    if stage is None:
        w.mark("estimate", "rehearse")
    sd._ok(w.drive("before", stage=stage, **_env(w, **env)), w)


def _build(w: sd.World, stage: str = "ZZ1") -> None:
    """What a build of the stage adds to the root: its own stage files (no release lists them)."""
    sd._mark_as(w, stage, "run")
    c54._write_minimal_stage(w.root, stage)


def _after(w: sd.World, stage: str | None = None, **env: str) -> subprocess.CompletedProcess:
    return w.drive("after", stage=stage, **_env(w, **env))


def _hash(p: Path) -> str:
    return re.findall(r"manifest hash ([0-9a-f]+)", p.read_text())[-1]


def _expected_counts(w: sd.World, release: str) -> tuple[int, int, int]:
    """Removed files, and of the other listed files those under a stage= partition other than ZZ1's (which `after`'s
    snapshot hashes) and the rest (read by the check): counted here from the manifest and the record directly."""
    man = catalog.read_manifest(catalog.manifest_path(w.root, release))
    removed = {f["path"] for f in json.loads((w.root / "archived" / f"release={release}.json").read_text())["removed_files"]}
    left = [f for f in man["files"] + man.get("artifacts", []) if f["path"] not in removed]
    snap = [f for f in left if re.search(r"(^|/)stage=(?!ZZ1/)[^/]+/", f["path"])]
    return len(removed), len(snap), len(left) - len(snap)


def _keep_mtime(p: Path, data: bytes) -> None:
    sd._keep_mtime(p, data)


def _flip(p: Path) -> None:
    """One byte of the file changed, its size and mtime kept: only a sha256 sees it."""
    b = bytearray(p.read_bytes())
    b[len(b) // 2] ^= 0xFF
    _keep_mtime(p, bytes(b))


# --------------------------------------------------------------------------------------------------------------
# (2) after: a retired release against its archive record, a live one in full

def test_b85_after_checks_a_retired_release_against_its_record_and_verifies_a_live_one_in_full(tmp_path):
    w = _world(tmp_path)
    _before(w)
    assert sd._verified(w) == [RETIRED, LIVE], "before verifies every release in full, as before"
    _build(w)
    w.log.write_text("")
    got = _after(w)
    sd._ok(got, w)
    assert w.done("after")
    calls = w.calls()
    assert sd._verified(w) == [LIVE], "after verifies only the live release in full"
    assert re.search(rf"^b85check \S+/root \S+/after {re.escape(RETIRED)}$", calls, flags=re.M), calls
    a, b = w.c / "after", w.c / "before"
    # the retired release: checked against its record, the log of the mode and of the release say so
    t = (a / f"verify-{RETIRED}.log").read_text()
    removed, snap, read = _expected_counts(w, RETIRED)
    assert f"release {RETIRED}: checked against its archive record archived/release={RETIRED}.json" in t, t
    assert "not verified in full" in t and f"its {removed} removed files absent" in t, t
    assert f"({snap} sha256 from this mode's snapshot, {read} read here)" in t, t
    assert snap >= 3 and read >= 1, (snap, read)
    assert _hash(a / f"verify-{RETIRED}.log") == _hash(b / f"verify-{RETIRED}.log"), "the same manifest hash as before"
    log = sd._driver_log(w)
    assert f"verify {RETIRED}: checked against its archive record" in log, log
    # the live release: the same command and the same log, byte for byte, as before took
    assert (a / f"verify-{LIVE}.log").read_bytes() == (b / f"verify-{LIVE}.log").read_bytes()
    assert f"release {LIVE}: verified (stages S0,S1, " in (a / f"verify-{LIVE}.log").read_text()
    line = [ln for ln in calls.splitlines() if " release verify --root " in ln]
    assert len(line) == 1 and line[0].endswith(f"--release {LIVE}"), line


@pytest.mark.parametrize("change,why", [
    ("remaining-stage-file", "sha256 differs: l0seq/contig_index/stage=S0/part-0.parquet"),
    ("remaining-own-file", f"sha256 differs: release_def/release={RETIRED}/part-0.parquet"),
    ("remaining-file-gone", f"missing: release_def/release={RETIRED}/part-0.parquet"),
    ("record-forged", "archived record manifest_hash differs"),
    ("record-removed-sha", "archived record mismatch"),
    ("record-not-json", f"archived record invalid: archived/release={RETIRED}.json"),
    ("removed-file-back", "archived file still present on disk"),
])
def test_b85_a_corrupt_remaining_file_or_archive_record_still_fails_after(tmp_path, change, why):
    w = _world(tmp_path)
    _before(w)
    _build(w)
    rec_path = w.root / "archived" / f"release={RETIRED}.json"
    rec = json.loads(rec_path.read_text())
    if change == "remaining-stage-file":
        _flip(w.root / "l0seq" / "contig_index" / "stage=S0" / "part-0.parquet")
    elif change == "remaining-own-file":
        _flip(w.root / "release_def" / f"release={RETIRED}" / "part-0.parquet")
    elif change == "remaining-file-gone":
        (w.root / "release_def" / f"release={RETIRED}" / "part-0.parquet").unlink()
    elif change == "record-forged":
        rec_path.write_text(json.dumps({**rec, "manifest_hash": "0" * 32}, indent=2, sort_keys=True) + "\n")
    elif change == "record-removed-sha":
        bad = [{**rec["removed_files"][0], "sha256": "f" * 64}, *rec["removed_files"][1:]]
        rec_path.write_text(json.dumps({**rec, "removed_files": bad}, indent=2, sort_keys=True) + "\n")
    elif change == "record-not-json":
        rec_path.write_text("{not json\n")
    elif change == "removed-file-back":
        p = w.root / rec["removed_files"][0]["path"]
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b"left over")
    got = _after(w)
    assert got.returncode != 0, change
    assert not w.done("after") and (w.c / "after" / "FAILED").exists()
    assert why in (w.c / "after" / f"verify-{RETIRED}.log").read_text(), change
    if change.startswith("record") or change.startswith("removed") or change == "remaining-own-file" \
            or change == "remaining-file-gone":
        assert "verified (stages S0,S1" in (w.c / "after" / f"verify-{LIVE}.log").read_text(), "the live one passes"


def test_b85_a_removed_files_tar_is_out_of_scope_as_it_is_for_a_full_verify(tmp_path):
    """Retire read each tar and checked every file it removed against it (card R-04); `release verify` never reads a
    tar, and neither does the record check: a tar corrupted since leaves `after` as it was."""
    w = _world(tmp_path)
    _before(w)
    _build(w)
    _flip(w.tars[RETIRED])
    sd._ok(_after(w), w)
    assert "checked against its archive record" in (w.c / "after" / f"verify-{RETIRED}.log").read_text()


def test_b85_a_record_removed_since_before_is_verified_in_full_and_fails(tmp_path):
    """Without its record the release is not retired: it is verified in full, and the files retire removed are
    missing."""
    w = _world(tmp_path)
    _before(w)
    _build(w)
    (w.root / "archived" / f"release={RETIRED}.json").unlink()
    w.log.write_text("")
    got = _after(w)
    assert got.returncode != 0 and not w.done("after")
    assert sd._verified(w) == [RETIRED, LIVE] and "b85check" not in w.calls()
    assert "missing: " in (w.c / "after" / f"verify-{RETIRED}.log").read_text()


@pytest.mark.parametrize("rc", ["1", "2", "137"])
def test_b85_a_record_check_that_gives_no_verdict_falls_back_to_the_full_verify(tmp_path, rc):
    w = _world(tmp_path)
    _before(w)
    _build(w)
    w.log.write_text("")
    sd._ok(_after(w, B85_CHECK_RC=rc), w)
    assert sd._verified(w) == [RETIRED, LIVE], "every release verified in full"
    log = sd._driver_log(w)
    assert f"verify {RETIRED}: the record check gave no verdict" in log and "verified in full" in log, log
    assert "verified (archived: " in (w.c / "after" / f"verify-{RETIRED}.log").read_text()


def test_b85_a_manifest_changed_since_before_still_fails_on_its_hash(tmp_path):
    w = _world(tmp_path)
    _before(w)
    _build(w)
    mp = catalog.manifest_path(w.root, RETIRED)
    man = json.loads(mp.read_text())
    man["files"] = man["files"][:-1]
    mp.write_text(json.dumps(man, sort_keys=True, indent=1) + "\n")
    got = _after(w)
    assert got.returncode != 0 and not w.done("after")


def test_b85_a_retired_releases_check_outside_a_wave_writes_no_record(tmp_path):
    w = _world(tmp_path)
    _before(w)
    _build(w)
    sd._ok(_after(w), w)
    assert not (w.c / "after" / "verified.share").exists()
    assert "share" not in sd._driver_log(w).lower()


def test_b85_the_wave_record_of_after_keeps_the_facts_and_the_next_before_takes_it(tmp_path):
    w = _world(tmp_path)
    c2 = sd._second(w, "ZZ2")
    _before(w, STAGE_WAVE="wb85")
    _build(w)
    sd._ok(_after(w, STAGE_WAVE="wb85"), w)
    rec_after = (w.c / "after" / "verified.share").read_text().splitlines()
    rec_before = (w.c / "before" / "verified.share").read_text().splitlines()
    rel = [ln for ln in rec_after if ln.startswith("release=")]
    assert rel == [ln for ln in rec_before if ln.startswith("release=")], "the same releases, manifest sha256, hashes"
    assert [ln.split(" ")[0] for ln in rel] == [f"release={RETIRED}", f"release={LIVE}"]
    keys = [ln.split("=", 1)[0] for ln in rec_after]
    assert keys == [ln.split("=", 1)[0] for ln in rec_before], "the record holds the same facts"
    log = sd._driver_log(w)
    assert "1 verified in full and 1 retired against its archive record" in log, log
    w.log.write_text("")
    sd._ok(w.drive("before", stage="ZZ2", **_env(w, STAGE_WAVE="wb85")), w)
    assert sd._verified(w) == [] and "b85check" not in w.calls(), "nothing is verified again"
    assert "before: SHARED the verification of 2 releases from stage ZZ1 mode after of wave wb85" in sd._log_of(w, "ZZ2")
    for r in (RETIRED, LIVE):
        assert _hash(c2 / "before" / f"verify-{r}.log") == _hash(w.c / "before" / f"verify-{r}.log")


def test_b85_measure_after_and_before_on_a_fixture_of_retired_releases(tmp_path):
    """The per-stage cost the card measures on OCI, on a fixture shaped like it (every release retired): `before`,
    which still verifies every release in full (its code unchanged), against `after`. Prints B85TIME lines."""
    mb = 96
    rels = (("r26.11.1", ("S0",)), ("r26.11.2", ("S0", "S1")), ("r26.11.3", ("S0", "S1", "S2")))
    w = _world(tmp_path, releases=rels, retire=[r for r, _ in rels], keep_latest=0, big_mb=mb)
    stage_bytes = sum(p.stat().st_size for p in w.root.rglob("*.parquet") if "/stage=" in str(p))
    listed = sum(f["bytes"] for r, _ in rels for f in catalog.read_manifest(catalog.manifest_path(w.root, r))["files"]
                 if "stage" in f["partitions"])
    w.mark("estimate", "rehearse")
    t0 = time.monotonic()
    sd._ok(w.drive("before", **_env(w)), w)
    t1 = time.monotonic()
    _build(w)
    t2 = time.monotonic()
    sd._ok(_after(w), w)
    t3 = time.monotonic()
    assert sd._verified(w) == sorted(r for r, _ in rels), "after verified none in full"
    for r, _ in rels:
        assert "checked against its archive record" in (w.c / "after" / f"verify-{r}.log").read_text()
    print(f"B85TIME fixture: 3 releases, all retired; stage files {stage_bytes} B on disk, {listed} B listed by the "
          f"3 manifests (what 3 full verifies hash)")
    print(f"B85TIME before (snapshot + full verify of 3 retired releases): {t1 - t0:.2f} s")
    print(f"B85TIME after (snapshot + record check of 3 retired releases): {t3 - t2:.2f} s")
    for ln in sd._driver_log(w).splitlines():
        if re.search(r"\[ZZ1 (before|after)\] (snapshot|verify|after:|stage driver: mode)", ln):
            print("B85LOG", ln)


# --------------------------------------------------------------------------------------------------------------
# (3) stage_wave.sh --rehearse-kinds

QUEUE = """#!/bin/bash
BIN=$(cd "$(dirname "$0")" && pwd)
echo "queue $1" >> "$FAKE_CALLS"
bash "$BIN/stage_driver.sh" "$1" rehearse || exit $?
lc=$(echo "$1" | tr 'A-Z' 'a-z')
mkdir -p "$STAGES_HOME/$lc/backup"
echo x > "$STAGES_HOME/$lc/backup/DONE"
"""
KINDS = {"ZZ2": {}, "ZZ3": {"depth": "called", "library": None}, "ZZ4": {"depth": "called", "library": None},
         "ZZ5": {}}
STAGES = ("ZZ1", "ZZ2", "ZZ3", "ZZ4", "ZZ5")


class Wave:
    """Five stages of two conf kinds (ZZ1, ZZ2, ZZ5 annotated with Pfam; ZZ3, ZZ4 called), the real driver and wave
    script, a queue stub that runs the driver's rehearse mode for its stage and then marks it backed up."""

    def __init__(self, tmp: Path):
        self.w = sd._a30_world(tmp)
        for s, kw in KINDS.items():
            sd._second(self.w, s, **kw)
        self.w.script("stage_driver.sh")
        self.script = self.w.script("stage_wave.sh")
        q = self.w.bin / "stage_queue.sh"
        if q.is_symlink() or q.exists():
            q.unlink()
        q.write_text(QUEUE)
        self.calls_file = tmp / "calls.txt"
        self.calls_file.write_text("")
        self.log = tmp / "out" / "wave.log"
        self.home = self.w.pod / "stages"

    def run(self, *args: str, **env: str) -> subprocess.CompletedProcess:
        e = self.w.env(FAKE_CALLS=str(self.calls_file), STAGES_HOME=str(self.home), **env)
        return subprocess.run(["bash", str(self.script), *args], env=e, capture_output=True, text=True, timeout=600)

    def full(self) -> list[str]:
        """The stages whose rehearsal ran in full: each builds stage E of the fixture in a unit <stage>-rh-e."""
        return re.findall(r"^pod_run (zz\d)-rh-e ", self.w.log.read_text(), flags=re.M)

    def done(self, s: str) -> list[str]:
        return (self.home / s.lower() / "rehearse" / "DONE").read_text().splitlines()

    def lines(self) -> list[str]:
        return self.log.read_text().splitlines() if self.log.exists() else []


@pytest.fixture
def wave(tmp_path):
    return Wave(tmp_path)


def test_b85_rehearse_kinds_rehearses_each_kind_once_before_the_first_stage_and_every_stage_takes_it(wave):
    t0 = time.monotonic()
    p = wave.run("--rehearse-kinds", str(wave.log), *STAGES)
    t1 = time.monotonic()
    assert p.returncode == 0, p.stdout + p.stderr
    assert wave.full() == ["zz1", "zz3"], "one full rehearsal per conf kind"
    for s, src in (("ZZ1", None), ("ZZ2", "ZZ1"), ("ZZ3", None), ("ZZ4", "ZZ3"), ("ZZ5", "ZZ1")):
        d = wave.done(s)
        if src is None:
            assert d[1] == "rehearsal=full", d
        else:
            assert d[1].startswith(f"rehearsal=shared from stage {src} ("), d
        assert d[3].startswith("wave=w"), d
    lines = wave.lines()
    first = next(i for i, ln in enumerate(lines) if ln.endswith(" stage_wave: stage ZZ1: start"))
    pre = [ln for ln in lines[:first] if "rehearse-kinds: stage " in ln]
    assert [re.search(r"stage (ZZ\d)", ln).group(1) for ln in pre if ln.endswith(": start")] == list(STAGES), lines
    assert "rehearse-kinds on" in lines[0], lines[0]
    assert wave.calls_file.read_text().splitlines() == [f"queue {s}" for s in STAGES]
    # in the queue every stage's rehearse finds its marker: nothing is rehearsed again
    assert len(wave.full()) == 2
    print(f"B85TIME rehearse-kinds pre-pass and queue of 5 stages, 2 kinds (stubbed builds): {t1 - t0:.2f} s")
    for ln in lines:
        print("B85WAVE", ln)


def test_b85_without_the_flag_the_wave_runs_as_before(wave):
    p = wave.run(str(wave.log), *STAGES)
    assert p.returncode == 0, p.stdout + p.stderr
    assert wave.full() == ["zz1", "zz3"], "A-30's sharing inside the queue, as before"
    assert not any("rehearse-kinds: stage" in ln for ln in wave.lines())
    assert "rehearse-kinds off" in wave.lines()[0]


def test_b85_a_stage_whose_facts_differ_rehearses_in_full(wave):
    """STAGE_SHARE=0: no fact is taken as equal, so every stage rehearses in full in the pre-pass."""
    p = wave.run("--rehearse-kinds", str(wave.log), *STAGES, STAGE_SHARE="0")
    assert p.returncode == 0, p.stdout + p.stderr
    assert wave.full() == ["zz1", "zz2", "zz3", "zz4", "zz5"]


def test_b85_a_failed_rehearsal_ends_the_wave_before_any_build(wave):
    p = wave.run("--rehearse-kinds", str(wave.log), *STAGES, FAKE_POD_FAIL="zz3-rh-e")
    assert p.returncode == 1, p.stdout + p.stderr
    assert wave.calls_file.read_text() == "", "no stage was queued"
    last = wave.lines()[-1]
    assert "STOPPED" in last and "stage ZZ3" in last and "mode rehearse" in last and "exit 1" in last, last
    assert (wave.home / "zz3" / "rehearse" / "FAILED").exists()


def test_b85_a_stop_file_starts_no_rehearsal(wave):
    (wave.w.root / "STOP").write_text("pause\n")
    p = wave.run("--rehearse-kinds", str(wave.log), *STAGES)
    assert p.returncode == 3, p.stdout + p.stderr
    assert wave.full() == [] and wave.calls_file.read_text() == ""
    assert "STOPPED" in wave.lines()[-1] and "stage ZZ1" in wave.lines()[-1]


def test_b85_a_stop_file_that_appears_during_the_pre_pass_ends_it(wave):
    """A STOP that appears while the first rehearsal runs ends it as the driver ends any rehearsal (its inner modes
    look for the data root's STOP), and the wave starts nothing after it."""
    stop = wave.w.root / "STOP"
    p = wave.run("--rehearse-kinds", str(wave.log), *STAGES, FAKE_STOP_ON_ACTIVE=str(stop))
    assert p.returncode != 0, p.stdout + p.stderr
    assert wave.calls_file.read_text() == ""
    assert "STOPPED" in wave.lines()[-1] and "stage ZZ1" in wave.lines()[-1]
    assert not any("rehearse-kinds: stage ZZ2" in ln for ln in wave.lines())


def test_b85_rehearse_kinds_with_resume_is_refused(wave):
    p = wave.run("--rehearse-kinds", "--resume-at", "ZZ1", "--from-mode", "run", str(wave.log), *STAGES)
    assert p.returncode == 2 and "--rehearse-kinds" in p.stderr, p.stdout + p.stderr
    assert wave.lines() == [] and wave.full() == []
