"""Ring R2: the pack build's single-threaded preamble in a bounded pool (card W-51, part (b)).

The genetic-code check and the hashing of the input files run in a bounded pool (observed: two calls in flight at
once, never more than the pool), with the same outputs as an independent serial loop: the `sources` of the manifest
(sha256 and BLAKE3 computed here) and the verdicts and messages of the check (the commonest code per contig computed
here). The pack's bytes and its id follow from those `sources`, so they are unchanged (AGENTS §4.3).

The card's part (a) (the meta files in parts, stitched) and (c) (their estimate) are parked on branch `task/W-51-meta`
by the orchestrating session's review (2026-12-03).
"""

from __future__ import annotations

import hashlib
import random
import sys
import threading
from collections import Counter
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from blake3 import blake3

from biobox import catalog, ids, io
from biobox.l1 import igr
from biobox.l1.genecall import GENE_CALL_VERSION as V
from biobox.registry.schemas import table
from biobox.search import orfs, pack

sys.path.insert(0, str(Path(__file__).parent))
import test_micro_s0_l3 as micro  # noqa: E402

pytestmark = [pytest.mark.r2, pytest.mark.covers("W-51", "W-35", "D-01")]

REL = micro.REL


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    """Micro-S0 with IGRs and an HMM library (the W-46 world)."""
    d = tmp_path_factory.mktemp("w51world")
    root = d / "a"
    circ = micro.build(root)
    igr.run(root, "S0", circ)
    return root, d / "a.hmm"


class _Overlap:
    """Wraps a function so that its first two calls must be in flight together (a barrier: a pool of one thread would
    never pass it) and counts the calls in flight at once."""

    def __init__(self, fn):
        self.fn, self.barrier = fn, threading.Barrier(2, timeout=60)
        self.lock, self.now, self.most, self.calls = threading.Lock(), 0, 0, 0

    def __call__(self, *a, **kw):
        with self.lock:
            self.now += 1
            self.calls += 1
            self.most = max(self.most, self.now)
            first_two = self.calls <= 2
        try:
            if first_two:
                self.barrier.wait()
            return self.fn(*a, **kw)
        finally:
            with self.lock:
                self.now -= 1


def _sources_by_hand(root: Path, rf: catalog.ReleaseFiles, hmm: Path) -> dict:
    """The manifest's `sources`, computed here: sha256 of each file read whole, BLAKE3 over `<path>:<sha256>` lines in
    path order (the rule of the manifest, written again independently of `pack`)."""
    def group(paths):
        h = blake3()
        for p in sorted(paths):
            h.update(f"{p.relative_to(root).as_posix()}:{hashlib.sha256(p.read_bytes()).hexdigest()}\n".encode())
        return {"files": len(paths), "blake3": h.hexdigest()}

    tv, iv = pack.tape_version([V]), pack.igr_version([V])
    seq = group(rf.artifact("seq_shards"))
    return {
        "unique": {"protein_seq": group(rf.table("protein_seq", gene_call_version=V))},
        "igr": {"igr": group(rf.table("igr", igr_version=iv)), "seq_shards": seq},
        "dark_orf": {"protein_occurrence": group(rf.table("protein_occurrence", gene_call_version=V)),
                     "contig_tapes": group(rf.table("contig_tapes", tape_version=tv)), "seq_shards": seq},
        "models": {"test-1": {"files": 1, "sha256": hashlib.sha256(hmm.read_bytes()).hexdigest()}},
    }


def test_w51_input_hashes_run_in_a_bounded_pool_with_the_serial_sources(world, monkeypatch):
    """`_head_and_sources` with 3 threads hashes files concurrently (never more than 3 at once), each file once, and
    gives the `sources` a serial loop by hand gives, and those of one thread."""
    root, hmm = world
    rf = catalog.ReleaseFiles.of(root, REL)
    tv, iv = pack.tape_version([V]), pack.igr_version([V])
    spy = _Overlap(pack._sha256_hex)
    monkeypatch.setattr(pack, "_sha256_hex", spy)
    _, sources = pack._head_and_sources(root, rf, REL, V, iv, tv, {"test-1": hmm}, pack.SHARD_TEXT_BYTES, threads=3)
    assert 2 <= spy.most <= 3, spy.most
    n_files = len({*rf.artifact("seq_shards"), *rf.table("protein_seq", gene_call_version=V),
                   *rf.table("igr", igr_version=iv), *rf.table("protein_occurrence", gene_call_version=V),
                   *rf.table("contig_tapes", tape_version=tv)}) + 1
    assert spy.calls == n_files  # every file once, the sequence shards too though two targets list them
    assert sources == _sources_by_hand(root, rf, hmm)
    monkeypatch.setattr(pack, "_sha256_hex", spy.fn)
    _, serial = pack._head_and_sources(root, rf, REL, V, iv, tv, {"test-1": hmm}, pack.SHARD_TEXT_BYTES, threads=1)
    assert serial == sources


def _fp_release(root: Path, files: list[list[tuple[bytes, int]]], rel: str, unsorted_last: bool = False
                ) -> catalog.ReleaseFiles:
    """A release of `feature_protein` files only, one per stage: each a list of (contig_uid, genetic code), the rows
    of a contig at increasing starts, written in contig order (the last file out of order when asked)."""
    spec = table("feature_protein")
    stages = []
    for i, rows in enumerate(files):
        s = f"S{i}"
        stages.append(s)
        recs, pos = [], Counter()
        for cu, code in rows:
            st = 3 * pos[cu]
            pos[cu] += 1
            recs.append({"contig_uid": cu, "feature_uid": ids.feature_uid(cu, st, st + 90, 1, ids.KIND["cds"]),
                         "start": st, "end": st + 90, "strand": 1, "protein_uid": b"\x01" * 16,
                         "genetic_code": code, "edit_type": "none"})
        path = root / f"{spec.location}/gene_call_version={V}/stage={s}/part-0.parquet"
        if unsorted_last and i == len(files) - 1:
            path.parent.mkdir(parents=True, exist_ok=True)
            recs.sort(key=lambda r: (r["contig_uid"], r["start"]), reverse=True)
            pq.write_table(pa.Table.from_pylist(recs, schema=spec.schema), path, row_group_size=7)
        else:
            recs.sort(key=lambda r: (r["contig_uid"], r["start"], r["end"]))
            io.write_table(pa.Table.from_pylist(recs, schema=spec.schema), spec, path, row_group_rows=7)
    catalog.define_release(root, rel, stages)
    return catalog.ReleaseFiles.of(root, rel)


def _verdict_by_hand(files: list[list[tuple[bytes, int]]]) -> str | None:
    """The check's message, computed here: each contig's commonest code over the files in order (ties: the code met
    first), and the first contig in uid order whose code the dark-ORF stage does not translate."""
    per: dict[bytes, list[int]] = {}
    for rows in files:
        for cu, code in sorted(rows, key=lambda r: r[0]):
            per.setdefault(cu, []).append(code)
    for cu in sorted(per):
        c = Counter(per[cu])
        top = max(c.values())
        code = next(x for x in per[cu] if c[x] == top)
        try:
            orfs.check_code(code)
        except ValueError as e:
            return f"{e}; first contig using it: {cu.hex()}"
    return None


def test_w51_genetic_code_check_runs_in_a_bounded_pool_with_the_same_verdicts(tmp_path, monkeypatch):
    """`_check_codes` with 3 threads scans the files concurrently (never more than 3 at once) and gives the verdicts
    of the commonest code per contig computed here: passes on valid codes, and on an unsupported code that is no
    contig's commonest; refuses, naming the first such contig in uid order, an unsupported code that is one's; and
    refuses a file out of contig order as before."""
    bad = next(c for c in range(1, 34) if c not in orfs.supported_codes())
    rng = random.Random(5101)
    cus = sorted(rng.randbytes(16) for _ in range(40))

    def files_with(extra: list[tuple[bytes, int]]) -> list[list[tuple[bytes, int]]]:
        fs = [[(cu, 11) for cu in cus[k::4] for _ in range(3)] for k in range(4)]
        fs.append([(cu, 4) for cu in cus[:5]] + extra)
        return fs

    cases = [
        ("valid", files_with([])),
        ("minority", files_with([(cus[7], bad)])),  # one row of 4 for that contig: 11 stays its commonest
        ("majority", files_with([(cus[20], bad)] * 4 + [(cus[9], bad)] * 4)),  # 4 against 3: the code of two contigs
    ]
    for name, files in cases:
        rf = _fp_release(tmp_path / name, files, f"rFP.{name}")
        spy = _Overlap(pack._file_codes)
        monkeypatch.setattr(pack, "_file_codes", spy)
        want = _verdict_by_hand(files)
        if want is None:
            pack._check_codes(rf, V, threads=3)
        else:
            with pytest.raises(ValueError) as e:
                pack._check_codes(rf, V, threads=3)
            assert str(e.value) == want
        assert 2 <= spy.most <= 3, (name, spy.most)
        monkeypatch.setattr(pack, "_file_codes", spy.fn)
    assert _verdict_by_hand(cases[2][1]).endswith(cus[9].hex())

    rf = _fp_release(tmp_path / "unsorted", files_with([]), "rFP.unsorted", unsorted_last=True)
    with pytest.raises(ValueError, match="not sorted by contig_uid"):
        pack._check_codes(rf, V, threads=3)
