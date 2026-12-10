"""Ring R1: the per-stage checks hash in parallel, and only what changed (card B-87).

(a) `stage_driver.sh`'s snapshot (`before`, `after`) hashes the other stages' files with up to `HJ` processes (the
profile's smaller thread cap less the helpers' 2, lowered by `HASH_JOBS`), and the estimate's (and run's) input sums
likewise, one process per input file. The outputs are the files of a one-process hash, byte for byte, in the same order,
whatever the process count: `earlier.sha256` is checked here against an oracle written separately (hashlib over
`earlier.files`, formatted as GNU `sha256sum` formats a line, a name with a backslash escaped), and `SUMS.check`
against the lines `sha256sum -c` writes.

(b) In a wave, `after` takes the sha256 of a file from the same stage's `before` snapshot when the file's size and mtime
are those that snapshot listed and its mtime is more than 2 s older than that snapshot's start (a file written in the
same timestamp tick is read again); `before`'s record (`before/snapshot.rec`: wave, stage, conf, root, the sha256 of
its listing and of its earlier.sha256, its start) is checked first, as the wave's sharing checks `verified.share`.
Every other file is read, and so is a file whose name `sha256sum` escapes (a backslash in it). `before` always hashes every file: it is the periodic full check, once per stage, and a file
changed with its size and mtime forged equal is caught there (the next stage's `before` takes no verification from the
wave and verifies every release in full).

The driver runs in the `World` of tests/r1/test_stage_driver.py (its stubs, a copy with `/tmp/if2453` rewritten).
Nothing of the pod's `/tmp/if2453` and nothing under /stor is read or written.
"""
from __future__ import annotations

import hashlib
import os
import re
import sys
import time
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_stage_driver as sd  # noqa: E402  (the sibling module, never `from tests.r1 import`)

pytestmark = pytest.mark.covers("B-87")  # ring R1 by directory (tests/conftest.py)

WAVE = "wb87"
OLD = 946684800  # 2000-01-01: an mtime far older than any snapshot's start
ODD = 4  # bytes of the one file whose name has a backslash: its sha256sum line is escaped, so after always reads it


# --------------------------------------------------------------------------------------------------------------
# oracles, written apart from the driver

def _oracle_line(root: Path, rel: bytes) -> bytes:
    """One line as GNU sha256sum writes it (text mode): a name with a backslash or a newline is escaped and the line
    starts with a backslash."""
    h = hashlib.sha256((root / os.fsdecode(rel)).read_bytes()).hexdigest().encode()
    if b"\\" in rel or b"\n" in rel:
        return b"\\" + h + b"  " + rel.replace(b"\\", b"\\\\").replace(b"\n", b"\\n") + b"\n"
    return h + b"  " + rel + b"\n"


def _other_files(root: Path, stage: str) -> list[bytes]:
    """Every file under another stage's stage= partition, by a walk of the root (not the driver's listing)."""
    out = []
    for p in root.rglob("*"):
        rel = os.fsencode(p.relative_to(root))
        if p.is_file() and re.search(rb"(^|/)stage=[^/]+/", rel) and f"/stage={stage}/".encode() not in b"/" + rel:
            out.append(rel)
    return sorted(out)


def _oracle(root: Path, d: Path, stage: str = "ZZ1") -> bytes:
    files = (d / "earlier.files").read_bytes().split(b"\n")[:-1]
    assert sorted(files) == _other_files(root, stage), "earlier.files lists exactly the other stages' files"
    return b"".join(_oracle_line(root, f) for f in files)


# --------------------------------------------------------------------------------------------------------------
# the fixture

def _world(tmp_path: Path, n_extra: int = 6, size: int = 4096, old: bool = True) -> sd.World:
    """The A-30 world, with more files of other stages (one with a space and a backslash in its name), all of them
    (and the stages' own) dated far back unless `old` is False."""
    w = sd._a30_world(tmp_path)
    for k in range(n_extra):
        d = w.root / "l0seq" / f"t{k % 3}" / f"stage={sd.OTHER_STAGES[k % len(sd.OTHER_STAGES)]}"
        d.mkdir(parents=True, exist_ok=True)
        (d / f"part-{k}.parquet").write_bytes(os.urandom(size + k))
    (w.root / "l0seq" / "x" / "stage=S1" / "odd name\\x.bin").write_bytes(b"o" * ODD)
    if old:
        for p in w.root.rglob("*"):
            if p.is_file():
                os.utime(p, (OLD, OLD))
    return w


def _env(**kw: str) -> dict:
    return {"HASH_JOBS": "4", **kw}


def _build(w: sd.World, stage: str = "ZZ1") -> None:
    sd._mark_as(w, stage, "run")
    own = w.root / "l0seq" / "x" / f"stage={stage}"
    own.mkdir(parents=True, exist_ok=True)
    (own / "part-0.parquet").write_bytes(stage.encode() * 7)


def _before(w: sd.World, stage: str | None = None, **env: str) -> None:
    if stage is None:
        w.mark("estimate", "rehearse")
    else:
        sd._mark_as(w, stage, "estimate", "rehearse")
    sd._ok(w.drive("before", stage=stage, **_env(**env)), w)


def _after(w: sd.World, stage: str | None = None, **env: str) -> None:
    sd._ok(w.drive("after", stage=stage, **_env(**env)), w)


def _hashline(log: str, mode: str) -> re.Match:
    m = list(re.finditer(rf"\[\w+ {mode}\] snapshot \S+/{mode}: sha256 of (\d+) files of other stages: (\d+) taken "
                         rf"from [^,]*, (\d+) read \((\d+) bytes\) with (\d+) processes", log))
    assert m, log
    return m[-1]


def _flip(p: Path) -> None:
    sd._keep_mtime(p, bytes(b ^ 0xFF for b in p.read_bytes()))


# --------------------------------------------------------------------------------------------------------------
# (a) parallel, and the same bytes

def test_b87_the_snapshot_is_the_one_process_hash_byte_for_byte_whatever_the_process_count(tmp_path):
    w = _world(tmp_path, n_extra=40)
    got = {}
    for jobs in ("1", "3", "16"):
        w.mark("estimate", "rehearse")
        sd._ok(w.drive("before", HASH_JOBS=jobs), w)
        got[jobs] = (w.c / "before" / "earlier.sha256").read_bytes()
        m = _hashline(sd._driver_log(w), "before")
        assert m.group(5) == jobs, (jobs, m.group(0))
        assert int(m.group(1)) == int(m.group(3)) == len(got[jobs].splitlines()), "outside a wave every file is read"
    assert got["1"] == got["3"] == got["16"] == _oracle(w.root, w.c / "before")
    assert re.search(rb"^\\[0-9a-f]{64}  l0seq/x/stage=S1/odd name\\\\x\.bin$", got["1"], re.M)
    assert not (w.c / "before" / "hash.parts").exists(), "the parts are removed"


def test_b87_the_process_count_is_the_profiles_smaller_cap_less_two_at_most(tmp_path):
    w = _world(tmp_path)
    w.mark("estimate", "rehearse")
    sd._ok(w.drive("before"), w)  # the profile: 40 by day, 56 by night
    assert _hashline(sd._driver_log(w), "before").group(5) == "38"
    sd._ok(w.drive("before", HASH_JOBS="99"), w)
    assert _hashline(sd._driver_log(w), "before").group(5) == "38", "HASH_JOBS only lowers it"


def test_b87_a_failed_hash_still_fails_the_snapshot(tmp_path):
    if os.geteuid() == 0:
        pytest.skip("root reads a file of mode 0")
    w = _world(tmp_path)
    w.mark("estimate", "rehearse")
    (w.root / "l0seq" / "x" / "stage=S1" / "part-0.parquet").chmod(0)
    try:
        got = w.drive("before", **_env())
    finally:
        (w.root / "l0seq" / "x" / "stage=S1" / "part-0.parquet").chmod(0o644)
    assert got.returncode != 0 and not w.done("before")
    assert "snapshot" in (w.c / "before" / "FAILED").read_text()


def test_b87_the_input_sums_are_checked_in_parallel_with_the_same_output(tmp_path):
    w = sd.World(tmp_path)
    names = ["genomes.json", "objects.json"] + [f"part{k:02d}.fna" for k in range(12)]
    for k, n in enumerate(names[2:]):
        (w.inputs / n).write_bytes(os.urandom(10000 + k))
    sums = {n: hashlib.sha256((w.inputs / n).read_bytes()).hexdigest() for n in names}
    w.write_conf("ZZ1", sd.conf_text("ZZ1", w.inputs, sums))
    sd._ok(w.drive("estimate", HASH_JOBS="5"), w)
    want = "".join(f"{n}: OK\n" for n in names)  # what `sha256sum -c` writes, in the conf's order
    assert (w.c / "estimate" / "SUMS.check").read_text() == want
    log = sd._driver_log(w)
    assert re.search(r"the 14 input files match the conf's sums \(5 processes\)", log), log
    # one input changed: the estimate fails and names it, as before
    (w.inputs / "part07.fna").write_bytes(b"changed")
    got = w.drive("estimate", HASH_JOBS="5")
    assert got.returncode != 0 and not w.done("estimate")
    assert "part07.fna: FAILED" in (w.c / "estimate" / "SUMS.check").read_text()
    assert "part07.fna: FAILED" in (w.c / "estimate" / "FAILED").read_text()


# --------------------------------------------------------------------------------------------------------------
# (b) after takes the sha256 of an unchanged file from before's snapshot, in a wave

def test_b87_in_a_wave_after_takes_unchanged_files_from_before_and_gives_the_same_snapshot_and_record(tmp_path):
    w = _world(tmp_path)
    _before(w, STAGE_WAVE=WAVE)
    assert (w.c / "before" / "snapshot.rec").exists()
    _build(w)
    _after(w, STAGE_WAVE=WAVE)
    m = _hashline(sd._driver_log(w), "after")
    n = int(m.group(1))
    # every file taken but the one whose name sha256sum escapes (read always: ODD bytes)
    assert n > 10 and m.group(2) == str(n - 1) and m.group(3) == "1" and m.group(4) == str(ODD), m.group(0)
    a = w.c / "after"
    snap, rec = (a / "earlier.sha256").read_bytes(), (a / "verified.share").read_bytes()
    listing = (a / "listing.all.tsv").read_bytes()
    assert snap == _oracle(w.root, a)
    # today's full hashing of the same root: the same snapshot and the same record, byte for byte
    _after(w, STAGE_WAVE=WAVE, STAGE_HASH_REUSE="0")
    m = _hashline(sd._driver_log(w), "after")
    assert m.group(2) == "0" and m.group(3) == str(n), m.group(0)
    assert (a / "listing.all.tsv").read_bytes() == listing
    assert (a / "earlier.sha256").read_bytes() == snap
    assert (a / "verified.share").read_bytes() == rec
    # and the next stage's before takes the verification as before
    sd._second(w, "ZZ2")
    w.log.write_text("")
    _before(w, "ZZ2", STAGE_WAVE=WAVE)
    assert sd._verified(w) == [], "nothing verified again"
    assert "before: SHARED the verification of 3 releases from stage ZZ1 mode after" in sd._log_of(w, "ZZ2")


def test_b87_a_file_changed_between_before_and_after_is_read_again(tmp_path):
    w = _world(tmp_path)
    _before(w, STAGE_WAVE=WAVE)
    _build(w)
    p = w.root / "l0seq" / "t1" / "stage=P1" / "part-1.parquet"
    p.write_bytes(os.urandom(p.stat().st_size))  # new content, a new mtime
    _after(w, STAGE_WAVE=WAVE)
    m = _hashline(sd._driver_log(w), "after")
    assert m.group(3) == "2" and m.group(4) == str(p.stat().st_size + ODD), m.group(0)
    assert (w.c / "after" / "earlier.sha256").read_bytes() == _oracle(w.root, w.c / "after")


def test_b87_a_file_written_within_2_s_of_befores_start_is_read_again(tmp_path):
    w = _world(tmp_path)
    fresh = w.root / "l0seq" / "t2" / "stage=V1" / "fresh.parquet"
    fresh.parent.mkdir(parents=True, exist_ok=True)
    fresh.write_bytes(b"fresh")  # its mtime is now: within the same 2 s as before's start
    _before(w, STAGE_WAVE=WAVE)
    _build(w)
    _after(w, STAGE_WAVE=WAVE)
    m = _hashline(sd._driver_log(w), "after")
    assert m.group(3) == "2" and m.group(4) == str(5 + ODD), m.group(0)
    assert (w.c / "after" / "earlier.sha256").read_bytes() == _oracle(w.root, w.c / "after")


@pytest.mark.parametrize("change,why", [
    ("earlier", "before's earlier.sha256 no longer has the sha256 its record names"),
    ("listing", "before's listing.all.tsv no longer has the sha256 its record names"),
    ("rec-gone", "no record of before's snapshot"),
    ("rec-wave", "made for wave"),
    ("rec-partial", "the record is incomplete"),
])
def test_b87_a_record_that_does_not_hold_means_every_file_is_read(tmp_path, change, why):
    w = _world(tmp_path)
    _before(w, STAGE_WAVE=WAVE)
    _build(w)
    b = w.c / "before"
    rec = b / "snapshot.rec"
    if change == "earlier":
        lines = (b / "earlier.sha256").read_text().splitlines(keepends=True)
        (b / "earlier.sha256").write_text("".join(["0" * 64 + lines[0][64:]] + lines[1:]))
    elif change == "listing":
        with open(b / "listing.all.tsv", "a") as fh:
            fh.write("l0seq/forged.parquet\t1\t1.0\n")
    elif change == "rec-gone":
        rec.unlink()
    elif change == "rec-wave":
        rec.write_text(rec.read_text().replace(f"wave={WAVE}", "wave=other"))
    elif change == "rec-partial":
        rec.write_text("".join(ln for ln in rec.read_text().splitlines(keepends=True) if not ln.startswith("started=")))
    _after(w, STAGE_WAVE=WAVE)
    log = sd._driver_log(w)
    m = _hashline(log, "after")
    assert m.group(2) == "0" and m.group(3) == m.group(1), m.group(0)
    assert why in log, log
    assert (w.c / "after" / "earlier.sha256").read_bytes() == _oracle(w.root, w.c / "after")


@pytest.mark.parametrize("env", [{}, {"STAGE_SHARE": "0"}, {"STAGE_HASH_REUSE": "0"}])
def test_b87_outside_a_wave_or_with_sharing_off_after_reads_every_file(tmp_path, env):
    w = _world(tmp_path)
    wave = {} if not env else {"STAGE_WAVE": WAVE}
    _before(w, **wave, **env)
    _build(w)
    _after(w, **wave, **env)
    log = sd._driver_log(w)
    m = _hashline(log, "after")
    assert m.group(2) == "0" and m.group(3) == m.group(1), m.group(0)
    if not env:
        assert "share" not in log.lower() and not (w.c / "before" / "snapshot.rec").exists()


def test_b87_a_file_changed_with_size_and_mtime_forged_is_caught_by_the_next_before(tmp_path):
    """The periodic full check: `before` reads every file, once per stage. A change that keeps size and mtime, made
    between a stage's before and after, is not seen by that after (its sha256 is taken from before), and is seen by the
    next stage's before: its snapshot holds the new sha256, so it takes no verification from the wave and verifies
    every release in full."""
    w = _world(tmp_path)
    _before(w, STAGE_WAVE=WAVE)
    _build(w)
    p = w.root / "l0seq" / "x" / "stage=S1" / "part-0.parquet"
    old_line = _oracle_line(w.root, b"l0seq/x/stage=S1/part-0.parquet")
    _flip(p)
    new_line = _oracle_line(w.root, b"l0seq/x/stage=S1/part-0.parquet")
    assert old_line != new_line
    _after(w, STAGE_WAVE=WAVE)
    assert old_line in (w.c / "after" / "earlier.sha256").read_bytes().splitlines(keepends=True), \
        "after took the recorded sha256 (size and mtime equal)"
    c2 = sd._second(w, "ZZ2")
    w.log.write_text("")
    _before(w, "ZZ2", STAGE_WAVE=WAVE)
    assert new_line in (c2 / "before" / "earlier.sha256").read_bytes().splitlines(keepends=True)
    m = _hashline(sd._log_of(w, "ZZ2"), "before")
    assert m.group(2) == "0" and m.group(3) == m.group(1), "before reads every file"
    log2 = sd._log_of(w, "ZZ2")
    assert "before: not shared" in log2 and "files of other stages" in log2, log2
    assert sd._verified(w) == sorted(sd.RELEASES), "every release verified in full"


# --------------------------------------------------------------------------------------------------------------
# the note's measurement

def test_b87_measure_the_snapshot_before_and_after_on_a_fixture(tmp_path):
    """Before and after of one stage in a wave, today's way (one process, every file read: HASH_JOBS=1,
    STAGE_HASH_REUSE=0) against the new (8 processes, after taking unchanged files from before). Prints B87TIME."""
    w = _world(tmp_path, n_extra=24, size=48 << 20)
    total = sum(p.stat().st_size for p in w.root.rglob("*") if p.is_file() and "/stage=" in str(p))
    res = {}
    for label, env in (("old", {"HASH_JOBS": "1", "STAGE_HASH_REUSE": "0"}), ("new", {"HASH_JOBS": "8"})):
        for m in ("before", "after", "run"):
            for f in (w.c / m).glob("*"):
                if f.is_file():
                    f.unlink()
        w.mark("estimate", "rehearse")
        t0 = time.monotonic()
        sd._ok(w.drive("before", STAGE_WAVE=WAVE, **env), w)
        t1 = time.monotonic()
        _build(w)
        t2 = time.monotonic()
        sd._ok(w.drive("after", STAGE_WAVE=WAVE, **env), w)
        t3 = time.monotonic()
        log = sd._driver_log(w)
        res[label] = ((w.c / "before" / "earlier.sha256").read_bytes(), (w.c / "after" / "earlier.sha256").read_bytes())
        hb, ha = _hashline(log, "before"), _hashline(log, "after")
        sec = re.findall(r"sha256 ([0-9.]+) s", log)[-2:]
        print(f"B87TIME {label}: before {t1 - t0:.2f} s (sha256 {sec[0]} s, {hb.group(3)} files read with "
              f"{hb.group(5)} processes); after {t3 - t2:.2f} s (sha256 {sec[1]} s, {ha.group(2)} taken, "
              f"{ha.group(3)} read with {ha.group(5)} processes); {total} B of stage files")
    assert res["old"] == res["new"], "the same snapshots"
