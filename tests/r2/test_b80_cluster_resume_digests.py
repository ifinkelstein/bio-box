"""Ring R2: a cluster resume trusts the digests kept at publish instead of hashing scratch again (card B-80; AGENTS
§4.3, §5.1).

Why: each resume of `r26.11.4`'s clustering spent about an hour before any step ran (`c46-train-rel-2.log` 17:42:34 ->
18:43:12, `rel-3.log` 20:18:12 -> 21:15:04, measured, wilkcomp02): `lost()` digested every recorded step's outputs
again (`db_digest`, a Python loop over every entry of each MMseqs2 database, and `sha256_file`).

Each publish of a step's scratch (`plan`, `step`, `redo`) now keeps the digests it computed, each with the stat key of
every file its digest reads (device, inode, size, mtime_ns, ctime_ns of the `.dbtype`, `.index` and data files, or of
the plain file), in the work directory; `lost()` trusts a kept digest only while every key is unchanged, and hashes the
file otherwise (a changed key, a missing record, a file written too close to its digest to tell a later write apart).

Oracles: which scratch bytes `lost()` reads is observed from outside the code under test (a Python audit hook on
`open`, and wrappers around the readers that open files natively: pyarrow's CSV reader, `sha256_file`, the mapped data
reader); each damage is made by the test with os calls; the steps expected lost come from a separate look at which
published outputs the test removed. Without MMseqs2 the steps are the code's own publish (`plan`, `step`) over outputs
made by a stand-in `_execute` (MMseqs2-format databases written here), so these tests run on GitHub Actions; with
MMseqs2, the real clustering of micro-S0 (skipped where it is absent), its tables against the one-process `cluster.run`.
"""

from __future__ import annotations

import contextlib
import dataclasses
import os
import re
import shutil
import sys
from pathlib import Path

import pytest
import yaml

from biobox import fasta, ids, profile
from biobox import stage as bs
from biobox.l0seq import SourceObject, ingest
from biobox.l1.genecall import GENE_CALL_VERSION as V
from biobox.l1.genecall import GenomeInput, run as call_genes
from biobox.l2 import cluster

pytestmark = [pytest.mark.r2, pytest.mark.covers("B-80", "B-41", "B-72", "R-02", "B-78b")]

NEED_MMSEQS = pytest.mark.skipif(shutil.which("mmseqs") is None, reason="mmseqs not on PATH (the bio-box image)")
REPO = Path(__file__).resolve().parents[2]
FIX = REPO / "tests/fixtures/micro_s0"
PROFILE = REPO / "profiles/wilkcomp02.yaml"
MODE = "hybrid-b1"  # the method of r26.11.4 (DEC-77)
REL = "rB80"
THREADS = 4
ONE_PART = {"first": 0, "last": 0, "keys": 1, "units": 1, "cpu_min": 0.0}
RESUME_AT = "cluster.nr50.14.createsubdb"  # the last step published before r26.11.4's second resume (rel-2.log)


# --- what lost() reads, seen from outside it ----------------------------------------------------------------------

_WATCH: list[tuple[Path, list[str]]] = []  # (work directory, scratch paths read) while a check is on


def _note(path) -> None:
    """Record `path` when it lies in the watched work directory, other than its prune record and kept digests (the
    records that say what not to read)."""
    if not _WATCH or path is None or isinstance(path, int):
        return
    try:
        p = Path(os.fsdecode(path)).absolute()
    except (TypeError, ValueError):
        return
    w, got = _WATCH[-1]
    if p.is_relative_to(w):
        rel = p.relative_to(w).as_posix()
        if rel != ".pruned.json" and not rel.startswith(".digests/"):
            got.append(rel)


def _audit(event: str, args: tuple) -> None:
    if event == "open" and _WATCH:
        try:
            _note(args[0])
        except Exception:  # an audit hook must never break an open
            pass


sys.addaudithook(_audit)  # inert unless a check is on (`_WATCH`)


@contextlib.contextmanager
def reads(monkeypatch, w: Path):
    """The work directory's files opened inside the block: Python opens (the audit hook) and the readers that open
    natively (pyarrow's CSV reader of an `.index`, `sha256_file`, the data files' reader)."""
    got: list[str] = []
    real_csv, real_sha, real_data = cluster.pacsv.open_csv, ids.sha256_file, cluster._Data

    def open_csv(src, *a, **k):
        _note(src)
        return real_csv(src, *a, **k)

    def sha256_file(p, *a, **k):
        _note(p)
        return real_sha(p, *a, **k)

    class Data(real_data):
        def __init__(self, base):
            _note(base)
            super().__init__(base)

    with monkeypatch.context() as m:
        m.setattr(cluster.pacsv, "open_csv", open_csv)
        m.setattr(ids, "sha256_file", sha256_file)
        m.setattr(cluster, "_Data", Data)
        _WATCH.append((Path(w).absolute(), got))
        try:
            yield got
        finally:
            _WATCH.pop()


# --- a release clustered in parts, its MMseqs2 calls stood in for ----------------------------------------------------


def _write_db(base: Path, entries: list[bytes]) -> None:
    """An MMseqs2 database: type, data (NUL-terminated entries) and index (key, offset, length; keys in order)."""
    base.parent.mkdir(parents=True, exist_ok=True)
    data, index, off = bytearray(), [], 0
    for k, e in enumerate(entries):
        e += b"\0"
        index.append(f"{k}\t{off}\t{len(e)}\n")
        data += e
        off += len(e)
    base.write_bytes(bytes(data))
    Path(f"{base}.index").write_text("".join(index))
    Path(f"{base}.dbtype").write_bytes(b"\x0c\x00\x00\x00")


def _entries(name: str, rel: str) -> list[bytes]:
    return [f"{name} {rel} {i} ".encode() * (i + 3) for i in range(6)]


def _components(w: Path, rel: str) -> set[str]:
    """The files the digest of output `rel` reads (separately written: `_digest`'s rule is a `.dbtype` beside it)."""
    base = w / rel
    if Path(f"{base}.dbtype").is_file():
        return {rel, f"{rel}.index", f"{rel}.dbtype"}
    return {rel}


class World:
    """A release clustered in parts by the code's own publish (`cluster.plan`, `cluster.step`), its MMseqs2 work stood
    in for: `_make_db` and `_execute` write MMseqs2-format databases and plain files here, their digests by the code's
    `_digest` / `_outputs` (as the real steps take them)."""

    def __init__(self, tmp_path: Path, monkeypatch):
        self.root = (tmp_path / "root").resolve()
        self.root.mkdir(parents=True)
        self.scratch = (tmp_path / "scratch").resolve()
        self.scratch.mkdir(parents=True)
        monkeypatch.setattr(cluster.provenance, "tool_versions", lambda *names: {n: "fake" for n in names})
        monkeypatch.setattr(cluster, "plan_inputs", self._inputs)
        monkeypatch.setattr(cluster, "_make_db", self._make_db)
        monkeypatch.setattr(cluster, "_execute", self._execute)
        cluster.plan(self.root, REL, V, ["S0"], self.scratch, parts=1, mode=MODE)

    @property
    def w(self) -> Path:
        return cluster.work_dir(self.scratch, self.root, REL)

    @staticmethod
    def _inputs(root, release, gene_call_version, stages, cut_, *, mode=cluster.DEFAULT_CLUSTERING_MODE) -> dict:
        return {"format": cluster.PLAN_FORMAT, "release": release, "stages": list(stages),
                "gene_call_version": gene_call_version, "mmseqs2": "fake", "files": [], "cut": cut_, "method": mode}

    @staticmethod
    def _make_db(root, w, plan_) -> tuple[int, dict[str, str]]:
        for rel in ("db", "db_h"):
            _write_db(w / rel, _entries(cluster.PLAN_STEP, rel))
        (w / "prot.parquet").write_bytes(b"".join(_entries(cluster.PLAN_STEP, "prot.parquet")))
        return 3, {p: cluster._digest(w / p) for p in ("db", "db_h", "prot.parquet")}

    @staticmethod
    def _execute(ctx, name, self_matches=True) -> dict:
        c, kind, _ = cluster._parse(name, MODE)
        doc = {"format": cluster.PLAN_FORMAT, "release": ctx.release, "step": name, "plan_sha256": ctx.plan_sha256,
               "module": c.module}
        if kind == "cut":
            return {**doc, "inputs": {}, "parts": [ONE_PART]}
        assert kind == "call", name
        paths = [c.output] + ([c.order_file] if c.order_file else [])
        for rel in paths:
            cluster._clear(ctx.w, rel)
            if rel == c.order_file:
                (ctx.w / rel).write_bytes(b"".join(_entries(name, rel)))
            else:
                _write_db(ctx.w / rel, _entries(name, rel))
        return {**doc, "inputs": {}, "outputs": cluster._outputs(ctx.w, paths)}

    def publish(self, until: str) -> list[str]:
        """Every step after the plan in order through `until`, each by `cluster.step`."""
        done = []
        while True:
            todo = [n for n in cluster.sequence(self.root, REL) if cluster.read_record(self.root, REL, n) is None]
            cluster.step(self.root, REL, todo[0], self.scratch, 1)
            done.append(todo[0])
            if todo[0] == until:
                return done

    def records(self) -> dict[str, bytes]:
        d = self.root / cluster.plan_dir(REL)
        return {p.name: p.read_bytes() for p in sorted(d.glob("*.json"))}

    def outputs(self, name: str) -> list[str]:
        return sorted(cluster.read_record(self.root, REL, name).get("outputs", {}))

    def lost(self) -> list[str]:
        return cluster.lost(self.root, REL, self.scratch)


@pytest.fixture
def no_racy(monkeypatch):
    """Every file here is digested within milliseconds of being written, so the guard against a write in the same
    timestamp tick (a kept digest needs its files untouched for `DIGEST_RACY_NS` before the digest ended) would keep
    nothing; the guard is tested alone (`test_b80_a_digest_taken_right_after_a_write_is_not_kept`)."""
    monkeypatch.setattr(cluster, "DIGEST_RACY_NS", 0, raising=False)


# --- (1) a resume over unchanged scratch reads no scratch file -------------------------------------------------------


def test_b80_a_resume_over_unchanged_scratch_reads_no_scratch_file(tmp_path, monkeypatch, no_racy):
    world = World(tmp_path, monkeypatch)
    done = world.publish(RESUME_AT)
    assert len(done) > 20 and all(world.outputs(n) for n in done if not n.endswith(".cut"))
    with reads(monkeypatch, world.w) as got:
        assert world.lost() == []
    assert got == [], f"lost() read scratch files although none changed: {sorted(set(got))}"


# --- (2) a changed key or a missing record falls back to hashing that file ---------------------------------------------


def _bump_mtime(p: Path) -> None:
    st = p.stat()
    os.utime(p, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000_000))


def _new_inode(p: Path) -> None:
    """The same bytes and mtime in another inode (a copy renamed over it)."""
    tmp = p.with_name(f".{p.name}.copy")
    shutil.copy2(p, tmp)
    os.replace(tmp, p)


def _ctime_only(p: Path) -> None:
    """Only the ctime moves: the mode changed and set back."""
    mode = p.stat().st_mode & 0o7777
    os.chmod(p, 0o600 if mode != 0o600 else 0o644)
    os.chmod(p, mode)


CHANGES = {
    "mtime of the data": lambda w: _bump_mtime(w / "db"),
    "mtime of the index": lambda w: _bump_mtime(w / "db.index"),
    "inode of the data": lambda w: _new_inode(w / "db"),
    "ctime of the type": lambda w: _ctime_only(w / "db.dbtype"),
    "inode of a plain file": lambda w: _new_inode(w / "prot.parquet"),
}


@pytest.mark.parametrize("change", sorted(CHANGES))
def test_b80_a_changed_stat_key_falls_back_to_hashing_that_output_only(tmp_path, monkeypatch, no_racy, change):
    world = World(tmp_path, monkeypatch)
    world.publish("cluster.nr90.03.createsubdb")
    CHANGES[change](world.w)
    with reads(monkeypatch, world.w) as got:
        assert world.lost() == []  # the bytes are the record's: nothing to make again
    rel = "prot.parquet" if "plain" in change else "db"
    assert got and set(got) <= _components(world.w, rel), sorted(set(got))
    assert rel in got  # its bytes were read again, not trusted


def test_b80_a_missing_kept_record_falls_back_to_hashing_that_steps_outputs(tmp_path, monkeypatch, no_racy):
    world = World(tmp_path, monkeypatch)
    world.publish("cluster.nr90.03.createsubdb")
    kept = world.w / ".digests" / f"{cluster.PLAN_STEP}.json"
    assert kept.is_file(), "the plan's publish kept no digests"
    kept.unlink()
    with reads(monkeypatch, world.w) as got:
        assert world.lost() == []
    want = set().union(*(_components(world.w, p) for p in world.outputs(cluster.PLAN_STEP)))
    assert set(got) == want


def test_b80_a_damaged_kept_record_is_ignored(tmp_path, monkeypatch, no_racy):
    world = World(tmp_path, monkeypatch)
    world.publish("cluster.nr90.03.createsubdb")
    (world.w / ".digests" / f"{cluster.PLAN_STEP}.json").write_bytes(b'{"format": 1, "entr')
    with reads(monkeypatch, world.w) as got:
        assert world.lost() == []
    assert "db" in got and "prot.parquet" in got


# --- (3) a truncated, rewritten or replaced file is still lost -----------------------------------------------------------


def _flip(p: Path, at: int) -> bytes:
    raw = bytearray(p.read_bytes())
    raw[at] = ord("X") if raw[at] != ord("X") else ord("Y")
    return bytes(raw)


def _rewrite_in_place(p: Path) -> None:
    """One byte changed in place (same inode, same size), then its atime and mtime set back as they were: only the
    ctime tells."""
    st = p.stat()
    raw = _flip(p, 1)
    with open(p, "r+b") as fh:
        fh.write(raw)
    os.utime(p, ns=(st.st_atime_ns, st.st_mtime_ns))


def _replace_same_size_and_mtime(p: Path) -> None:
    st = p.stat()
    tmp = p.with_name(f".{p.name}.new")
    tmp.write_bytes(_flip(p, 2))
    os.utime(tmp, ns=(st.st_atime_ns, st.st_mtime_ns))
    os.replace(tmp, p)


DAMAGES = {
    "data truncated": lambda w: os.truncate(w / "db", (w / "db").stat().st_size - 1),
    "data rewritten in place, mtime set back": lambda w: _rewrite_in_place(w / "db"),
    "data replaced, same size and mtime": lambda w: _replace_same_size_and_mtime(w / "db"),
    "index removed": lambda w: (w / "db.index").unlink(),
    "plain file rewritten in place, mtime set back": lambda w: _rewrite_in_place(w / "prot.parquet"),
    "plain file truncated": lambda w: os.truncate(w / "prot.parquet", 0),
}


@pytest.mark.parametrize("damage", sorted(DAMAGES))
def test_b80_a_truncated_rewritten_or_replaced_file_is_still_lost(tmp_path, monkeypatch, no_racy, damage):
    world = World(tmp_path, monkeypatch)
    world.publish("cluster.nr90.03.createsubdb")
    DAMAGES[damage](world.w)
    assert world.lost() == [cluster.PLAN_STEP]


def test_b80_a_damaged_step_output_is_lost_and_its_redo_keeps_new_digests(tmp_path, monkeypatch, no_racy):
    """A call's output rewritten in place (mtime set back): lost; `redo` makes it again to its record and keeps the new
    file's digests, so the next resume reads nothing."""
    world = World(tmp_path, monkeypatch)
    done = world.publish(RESUME_AT)
    name = next(n for n in done if n.startswith("cluster.nr90.") and not n.endswith(".cut"))
    out = world.outputs(name)[0]
    _rewrite_in_place(world.w / out)
    assert world.lost() == [name]
    assert cluster.redo(world.root, REL, name, world.scratch, 1)["verified"]
    with reads(monkeypatch, world.w) as got:
        assert world.lost() == []
    assert got == [], sorted(set(got))


# --- (4) with a recorded prune -------------------------------------------------------------------------------------------


def test_b80_kept_digests_of_pruned_files_never_make_them_present(tmp_path, monkeypatch, no_racy):
    """Pruned at `cluster.rep90` (hybrid-b1: `tmp90/w`, `.pruned.json`): a resume reads nothing (the pruned steps are
    skipped, their milestone trusted by its kept digests). Once the milestone is lost, every step whose outputs are gone
    is lost, although the digests of the pruned files are still kept."""
    world = World(tmp_path, monkeypatch)
    done = world.publish("cluster.rep90")
    assert cluster.clean_consumed(world.root, REL, "cluster.rep90", world.scratch) == ["tmp90/w"]
    pruned = cluster._prune_spec("cluster.rep90", MODE)[1]
    kept_pruned = [n for n in pruned if (world.w / ".digests" / f"{n}.json").is_file()]
    assert kept_pruned, "no pruned step kept digests: the case is not tested"
    with reads(monkeypatch, world.w) as got:
        assert world.lost() == []
    assert got == [], sorted(set(got))

    milestone = "cluster.nr90.09.mergeclusters"
    for rel in world.outputs(milestone):
        for p in (world.w / rel).parent.glob(Path(rel).name + "*"):
            p.unlink()

    def gone(name: str) -> bool:  # separately: an output with neither its file nor its database type on disk
        return any(not (world.w / r).exists() and not Path(f"{world.w / r}.dbtype").exists()
                   for r in world.outputs(name))

    want = [n for n in done if not n.endswith(".cut") and gone(n)]
    assert milestone in want and set(kept_pruned) <= set(want)
    assert world.lost() == want


# --- (5) the guard against a write in the digest's own tick ------------------------------------------------------------


def test_b80_a_digest_taken_right_after_a_write_is_not_kept(tmp_path, monkeypatch):
    """With the guard as shipped, the files here were written within milliseconds of their digest: none is trusted, and
    `lost()` reads them again (safe, and cheap: only a file whose digest took less than the guard is ever hashed
    again on that account)."""
    assert cluster.DIGEST_RACY_NS >= 1_000_000_000  # ext4 stamps ns, but a tick may be coarser; 1 s file systems too
    world = World(tmp_path, monkeypatch)
    world.publish("cluster.nr90.03.createsubdb")
    with reads(monkeypatch, world.w) as got:
        assert world.lost() == []
    assert {"db", "db_h", "prot.parquet"} <= set(got)


# --- (6) the kept digests change no published byte -----------------------------------------------------------------------


def _tree(base: Path) -> dict[str, bytes]:
    return {p.relative_to(base).as_posix(): p.read_bytes() for p in sorted(base.rglob("*")) if p.is_file()}


def test_b80_kept_digests_change_no_record_and_hold_no_absolute_path(tmp_path, monkeypatch):
    """The same steps with digests kept (the guard off) and with none kept (the guard as shipped): every file of the
    root is the same, byte for byte; the kept records lie in the scratch work directory only, name files relative to it,
    and hold no absolute path."""
    trees, worlds = {}, {}
    for keep in (False, True):
        with monkeypatch.context() as m:
            if keep:
                m.setattr(cluster, "DIGEST_RACY_NS", 0, raising=False)
            world = World(tmp_path / f"keep-{keep}", m)
            world.publish(RESUME_AT)
            trees[keep], worlds[keep] = _tree(world.root), world
    assert trees[True] == trees[False]
    assert not any(".digests" in k for k in trees[True])
    kept = sorted((worlds[True].w / ".digests").glob("*.json"))
    assert kept, "nothing was kept"
    for p in kept:
        raw = p.read_bytes()
        assert str(tmp_path).encode() not in raw and str(worlds[True].w).encode() not in raw
        assert not re.search(rb'"/', raw), p.name


# --- (7) build-stage's resume says how the outputs were checked ----------------------------------------------------------


def test_b80_build_stage_resume_says_how_many_outputs_were_hashed(tmp_path, monkeypatch, no_racy, capsys):
    world = World(tmp_path, monkeypatch)
    world.publish("cluster.nr90.03.createsubdb")
    os.truncate(world.w / "db_h", 0)
    prof = dataclasses.replace(profile.load(PROFILE), tmp=str(tmp_path / "prof"))
    b = bs.Build(root=world.root, stage="S0", genomes=tmp_path / "g.json", objects=tmp_path / "o.json", release=REL,
                 stages=("S0",), tmp=world.scratch, threads=1, cluster_parts=1, cluster_method=MODE)
    launched = []

    def launch(prof_, root, todo, jobs, cpus, run, hook, allow):
        launched.extend(s.name for s in todo)
        return None

    monkeypatch.setattr(bs, "_launch", launch)
    assert bs._redo_lost_cluster(prof, b, world.root, None, lambda t: t) is None
    assert launched == [f"{cluster.PLAN_STEP}.redo"]
    err = capsys.readouterr().err
    assert "making them again in order" in err  # RUNBOOK.md quotes it
    m = re.search(r"(\d+) by their kept digests, (\d+) hashed", err)
    assert m, err
    assert int(m[1]) >= 1 and int(m[2]) >= 1


# --- (8) with MMseqs2: the real steps of micro-S0 ------------------------------------------------------------------------


def _micro_root(root: Path) -> Path:
    """micro-S0's contigs ingested and gene-called (its `protein_seq`)."""
    src = yaml.safe_load((FIX / "sources.yaml").read_text())
    ingest([SourceObject(FIX / o["file"], "fixture", "1") for o in src["objects"]], root, "S0")
    genomes = []
    for o in src["objects"]:
        cu = ids.contig_uid(fasta.read(FIX / o["file"])[0].seq)
        genomes.append(GenomeInput((cu,), o["genetic_code"], kind=o["kind"],
                                   circular=(cu,) if o["topology"] == "circular" else ()))
    call_genes(root, "S0", genomes)
    return root


def _tables(base: Path, release: str) -> dict[str, bytes]:
    got = {}
    for d in ("l2/cluster_member", "l2/cluster_member_aln", "l2/member_cluster", "ledger"):
        for p in sorted((Path(base) / d / f"release={release}").rglob("*.parquet")):
            got[f"{d}/{p.relative_to(Path(base) / d / f'release={release}').as_posix()}"] = p.read_bytes()
    return got


@NEED_MMSEQS
def test_b80_mmseqs_micro_s0_resume_reads_no_scratch_and_tables_are_the_one_process_clusterings(
        tmp_path, monkeypatch, no_racy):
    """The real clustering in parts (pruned, each level's finish in 3 buckets) up to the tables: a resume reads no
    scratch file; a truncated data file of the plan's headers is lost and made again to its record, after which a resume
    reads nothing again; the tables are the one-process clustering's, byte for byte."""
    root = _micro_root(tmp_path / "root")
    (tmp_path / "otmp").mkdir()
    cluster.run(root, "rONE", V, ["S0"], threads=THREADS, tmp=tmp_path / "otmp", out=tmp_path / "one", mode=MODE)
    want = _tables(tmp_path / "one", "rONE")
    tmp = tmp_path / "tmp"
    cluster.run_split(root, REL, V, ["S0"], tmp=tmp, parts=1, threads=THREADS, mode=MODE, prune=True,
                      split_finish=True, finish_buckets=3, until=cluster.FINAL_STEP)
    w = cluster.work_dir(tmp, root, REL)
    with reads(monkeypatch, w) as got:
        assert cluster.lost(root, REL, tmp) == []
    assert got == [], sorted(set(got))

    data = cluster._data_files(w / "db_h")[0]
    os.truncate(data, data.stat().st_size - 1)
    assert cluster.lost(root, REL, tmp) == [cluster.PLAN_STEP]
    assert cluster.redo(root, REL, cluster.PLAN_STEP, tmp, THREADS)["verified"]
    with reads(monkeypatch, w) as got:
        assert cluster.lost(root, REL, tmp) == []
    assert got == [], sorted(set(got))

    cluster.finish(root, REL, tmp, THREADS)
    assert want and _tables(root, REL) == want
    assert not any(".digests" in p.parts for p in root.rglob("*"))
