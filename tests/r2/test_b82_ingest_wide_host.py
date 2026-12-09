"""Card B-82 (part 1, steps 3-4; part 2 amended: a genome's contigs in several objects): the same stage from one FASTA object and from the objects `b82_split_objects.py`
cuts it into, and the profile field `ingest_batch_above_cpu_min` that sends ingest down card B-30's batched path on a
wide host, with pass-1 shards cut to about the host's threads.

Oracles: the stage built from the original directory, ingest in one process, by the existing code (card B-30's own
oracle); the split directory built in one process with today's rule (no field), against which the batched build must
be byte for byte (`tests/r2/test_ingest_batches.py`'s property, here through gene calls and tapes); and for the cut, the
pre-B-82 formula of `stage._pass1_bytes` written out here, never the function under test.
"""

from __future__ import annotations

import dataclasses
import gzip
import hashlib
import importlib.util
import json
import math
import time
from datetime import datetime
from pathlib import Path

import pyarrow.parquet as pq
import pytest
import yaml

from biobox import ids, io, profile, runstep
from biobox import stage as bs
from biobox.cli import _source_objects
from biobox.l0seq import SeqStore, store

_spec = importlib.util.spec_from_file_location("b82_split_tests",
                                               Path(__file__).resolve().parents[1] / "r1" / "test_b82_split_objects.py")
r1 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(r1)

pytestmark = [pytest.mark.r2, pytest.mark.covers("B-82", "B-30", "D-01", "D-03")]

REPO = Path(__file__).resolve().parents[2]
STAGE = r1.STAGE
NOON_MONDAY = datetime(2026, 11, 9, 12, 0)
SHARD_BASES = 150_000  # forced small, as card B-30's test does: the split stage holds several batches
STAGE_EST = 100.0  # CPU-minutes the fixture's ingest is priced at here: under SHARD_MARGIN (240), over the field (0)
PLAN_MERGE = 0.254 + 0.876  # SPX1's plan and merge, CPU-minutes (measured, 2026-11-23_stage_SPX1/steps.tsv)
PLAN_RECORDS = "l0seq/ingest_plan/"
# the tables whose rows name a source object (its sha256, its records' ordinals) or a shard (a batch of objects): the
# only files the split may change (card B-82 step 3); everything else, gene calls and tapes included, byte for byte
OBJECT_KEYED = ("l0/l0_manifest/", "l0seq/contig_occurrence/", "l0seq/contig_label/", "l0seq/seq_shards/",
                "l0seq/seq_locator/", "ledger/stage=B82/step=ingest/")


def tree(root: Path) -> dict[str, str]:
    return {p.relative_to(root).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(Path(root).rglob("*")) if p.is_file() and p.relative_to(root).parts[0] != "runs"}


def data(t: dict[str, str]) -> dict[str, str]:
    return {k: v for k, v in t.items() if not k.startswith(PLAN_RECORDS)}


def prof_at(base: Path, above: int | None = None, threads: int = 4) -> profile.Profile:
    doc = {"max_threads_day": threads, "max_threads_night": threads, "mem_scope": "8G", "tmp": str(base / "tmp"),
           "durable": str(base / "durable"), "bulk": str(base / "bulk"), "nice_monolithic": 19, "nice_fanout": 15,
           "day_start_hour": 8, "day_end_hour": 20, "cpu_min_per_process": 300, "small_file_floor_bytes": 1000}
    if above is not None:
        doc["ingest_batch_above_cpu_min"] = above
    base.mkdir(parents=True, exist_ok=True)
    (base / "profile.yaml").write_text(yaml.safe_dump(doc))
    return profile.load(base / "profile.yaml")


def runner(prof, root, stage, step_, command, **kw) -> int:
    return runstep.run_step(prof, root, stage, step_, command, clock=lambda: NOON_MONDAY, load=lambda: 0.0, **kw)


def build_of(d: Path, root: Path, tmp: Path) -> bs.Build:
    return bs.Build(root=root, stage=STAGE, genomes=d / "genomes.json", objects=d / "objects.json", depth="called",
                    threads=1, shard_bases=SHARD_BASES, tmp=tmp)


def rate_for(objects: Path, est: float) -> float:
    """INGEST_CPU_MIN (per INGEST_BP bytes) at which the objects' one-process ingest is estimated at `est`."""
    sizes = bs.object_sizes(objects)
    n, gz = sum(f for _, _, f in sizes), bs.gz_bytes(sizes)
    return (est - bs.INGEST_FIXED_CPU_MIN - gz * bs.INGEST_GZ_CPU_MIN / bs.INGEST_BP) * bs.INGEST_BP / n


def records(root: Path) -> dict[str, dict]:
    d = Path(root) / f"runs/stage={STAGE}"
    return {p.name.removesuffix(".json"): json.loads(p.read_text()) for p in sorted(d.glob("*.json"))
            if not p.name.endswith(".publishing.json")}


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    """Three builds of the fixture stage to depth `called`: A from the original directory (one object), ingest in one
    process; C from the split directory, one process (no field); B from the split directory with the field at 0, so
    ingest runs as pass-1 shards, a plan, batches and a merge. The wall from the end of `inputs` to the end of
    `ingest` is taken from the build's hook."""
    base = tmp_path_factory.mktemp("b82w")
    r1.make_stage(base / "src")
    res = r1.split(base / "src", base / "split")
    assert res.returncode == 0, res.stderr
    out = {"base": base}
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(bs, "INGEST_CPU_MIN", rate_for(base / "src" / "objects.json", STAGE_EST))
        for name, d, above in (("A", base / "src", None), ("C", base / "split", None), ("B", base / "split", 0)):
            prof = prof_at(base / f"prof-{name}", above)
            root, seen, t0 = base / f"root-{name}", {}, time.monotonic()

            def hook(point: str, seen=seen, t0=t0) -> None:
                seen[point] = time.monotonic() - t0

            b = build_of(d, root, base / f"scratch-{name}")
            if name == "B":
                out["pass1_bytes"] = bs.pass1_bytes(prof, b, root)
            code = bs.build_stage(prof, b, run=runner, clock=lambda: NOON_MONDAY, load=lambda: 0.0, _hook=hook)
            assert code == 0, name
            recs = records(root)
            ing = {k: v for k, v in recs.items() if k == "ingest" or k.startswith("ingest.")}
            out[name] = {"root": root, "prof": prof, "records": recs, "ingest": ing,
                         "ingest_wall_s": seen["after:ingest"] - seen["after:inputs"],
                         "ingest_cpu_min": sum(r["cpu_min"] for r in ing.values())}
    measured = {k: {"ingest_records": len(out[k]["ingest"]), "ingest_cpu_min": round(out[k]["ingest_cpu_min"], 4),
                    "ingest_wall_s": round(out[k]["ingest_wall_s"], 2),
                    "pass1_shards": sum(n.startswith("ingest.pass1-") for n in out[k]["ingest"]),
                    "batches": sum(n.startswith("ingest.batch-") for n in out[k]["ingest"])} for k in "ACB"}
    print("B82-MEASURE " + json.dumps(measured, sort_keys=True))
    return out


# --- step 4: the field --------------------------------------------------------------------------------------------


def legacy_pass1(prof, on_disk: int, fasta: int, gz: int = 0, below: int = 0) -> int:
    """`stage._pass1_bytes` before card B-82, written out (card B-61's form)."""
    ratio = max(1.0, fasta / on_disk) if on_disk else 1.0
    per = 0.8 * prof.cpu_min_per_process - bs.INGEST_FIXED_CPU_MIN
    if not gz and not below:
        return max(1, int(per * bs.INGEST_BP / bs.INGEST_CPU_MIN / ratio))
    est = (bs.INGEST_FIXED_CPU_MIN + max(0, fasta - below) * bs.INGEST_CPU_MIN / bs.INGEST_BP
           + below * bs.INGEST_BELOW_CPU_MIN / bs.INGEST_BP + gz * bs.INGEST_GZ_CPU_MIN / bs.INGEST_BP)
    return max(1, int(per / ((est - bs.INGEST_FIXED_CPU_MIN) / fasta) / ratio))


def wide_pass1(prof, on_disk: int, fasta: int, gz: int = 0, below: int = 0) -> int:
    """Card B-82's cut, written out: the bytes of file that give one pass-1 shard per thread of the profile's cap,
    never under the bytes priced at the plan and merge together, never over today's cut."""
    ratio = max(1.0, fasta / on_disk) if on_disk else 1.0
    if not gz and not below:
        per_byte = bs.INGEST_CPU_MIN / bs.INGEST_BP  # CPU-minutes per byte of FASTA, every byte stored
    else:  # the stage's average, as card B-61 prices a pass-1 byte (the start-up cost added, then taken off)
        est = bs.INGEST_FIXED_CPU_MIN + max(0, fasta - below) * bs.INGEST_CPU_MIN / bs.INGEST_BP
        est += below * bs.INGEST_BELOW_CPU_MIN / bs.INGEST_BP if below else 0
        est += gz * bs.INGEST_GZ_CPU_MIN / bs.INGEST_BP if gz else 0
        per_byte = (est - bs.INGEST_FIXED_CPU_MIN) / fasta
    floor = math.ceil(PLAN_MERGE / per_byte / ratio)
    wide = math.ceil(on_disk / min(prof.max_threads_day, prof.max_threads_night))
    return max(1, min(legacy_pass1(prof, on_disk, fasta, gz, below), max(wide, floor)))


# a wave of stages (bytes on disk, bytes of FASTA, of them out of .gz, of them under the least length): plain and
# gzip, small and large, one with a least length; the r26.12.1 and r26.12.2 sizes are of this order (card B-82)
WAVE = [(500_000_000, 500_000_000, 0, 0), (50_000_000_000, 50_000_000_000, 0, 0),
        (2_500_000_000, 10_000_000_000, 10_000_000_000, 0), (170_000_000_000, 680_000_000_000, 680_000_000_000, 0),
        (3_000_000_000, 12_000_000_000, 12_000_000_000, 1_000_000_000), (1_000, 3_500, 3_500, 0),
        (40_000_000, 160_000_000, 160_000_000, 0)]


def test_b82_every_profile_but_the_oci_one_keeps_todays_ingest_rule():
    profs = {p.name: profile.load(p) for p in sorted((REPO / "profiles").glob("*.yaml"))}
    assert "wilkcomp02.yaml" in profs and "oci_bm_opt3.yaml" in profs
    for name, prof in profs.items():
        if name == "oci_bm_opt3.yaml":
            assert prof.ingest_batch_above_cpu_min == 10
            assert [bs._pass1_bytes(prof, *s) for s in WAVE] == [wide_pass1(prof, *s) for s in WAVE]
            continue
        assert prof.ingest_batch_above_cpu_min is None, name
        assert [bs._pass1_bytes(prof, *s) for s in WAVE] == [legacy_pass1(prof, *s) for s in WAVE], name
    # a profile without the key loads with None: the pod's rule, and the field round-trips through YAML
    assert dataclasses.asdict(profs["wilkcomp02.yaml"])["ingest_batch_above_cpu_min"] is None


def test_b82_the_wide_cut_gives_about_one_pass1_shard_per_thread_above_its_floor():
    oci = profile.load(REPO / "profiles" / "oci_bm_opt3.yaml")
    big = WAVE[3]  # r26.12.2's size: 72 shards, each well under the margin
    assert bs._pass1_bytes(oci, *big) == math.ceil(big[0] / 72)
    assert bs._pass1_bytes(oci, *big) < legacy_pass1(oci, *big)
    small = WAVE[6]  # 160 MB of FASTA: the floor holds, a shard is priced at least at the plan and merge
    per_byte = (small[1] * bs.INGEST_CPU_MIN + small[2] * bs.INGEST_GZ_CPU_MIN) / bs.INGEST_BP / small[1]
    got = bs._pass1_bytes(oci, *small)
    assert got > math.ceil(small[0] / 72) and got * small[1] / small[0] * per_byte >= PLAN_MERGE - 1e-9
    assert bs._pass1_bytes(oci, *WAVE[5]) >= 1


def test_b82_the_field_sends_an_ingest_under_the_margin_down_the_batched_path(tmp_path, monkeypatch, capsys):
    r1.make_stage(tmp_path / "src")
    objs = tmp_path / "src" / "objects.json"
    monkeypatch.setattr(bs, "INGEST_CPU_MIN", rate_for(objs, 50.0))
    b = build_of(tmp_path / "src", tmp_path / "root", tmp_path / "scratch")
    capsys.readouterr()
    assert bs._batched(prof_at(tmp_path / "p0"), b, tmp_path / "root") is False  # 50 within 240: today's rule
    assert bs._batched(prof_at(tmp_path / "p60", 60), b, tmp_path / "root") is False
    capsys.readouterr()
    assert bs._batched(prof_at(tmp_path / "p10", 10), b, tmp_path / "root") is True
    err = capsys.readouterr().err
    assert "ingest_batch_above_cpu_min of 10" in err and "B-82" in err


# --- step 3: the same stage from one object and from the split objects ----------------------------------------------


def test_b82_batched_ingest_of_the_split_stage_equals_its_one_process_ingest(built):
    b, c = built["B"], built["C"]
    names = sorted(b["ingest"])
    n_pass1 = sum(n.startswith("ingest.pass1-") for n in names)
    n_batch = sum(n.startswith("ingest.batch-") for n in names)
    assert "ingest.plan" in names and n_pass1 >= 3 and n_batch >= 3, names
    assert sorted(c["ingest"]) == ["ingest"] and sorted(built["A"]["ingest"]) == ["ingest"]
    objs = _source_objects(str((built["base"] / "split" / "objects.json").resolve()))
    per = store.read_pass1(b["root"], STAGE, 0)["pass1_bytes"]
    assert per == built["pass1_bytes"] and n_pass1 == len(store.pass1_shards(objs, per))
    sizes = bs.object_sizes(built["base"] / "split" / "objects.json")
    on_disk, fasta, gz = sum(d for _, d, _ in sizes), sum(f for _, _, f in sizes), bs.gz_bytes(sizes)
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(bs, "INGEST_CPU_MIN", rate_for(built["base"] / "src" / "objects.json", STAGE_EST))
        assert abs(per - wide_pass1(b["prof"], on_disk, fasta, gz)) <= 1
    for rec in b["ingest"].values():
        assert rec["threads"] == 1 and rec["over_cpu_budget"] is False
    assert data(tree(b["root"])) == tree(c["root"])  # through gene calls and tapes, byte for byte


def _rows(root: Path, rel: str, cols: list[str], pattern: str = "part-*.parquet") -> list[tuple]:
    """The rows of every part of the table directory `rel`, as tuples of `cols`, sorted."""
    files = io.part_files(Path(root) / rel, pattern)
    assert files, rel
    rows: list[tuple] = []
    for f in files:
        t = pq.read_table(f).select(cols)
        rows += list(zip(*(t.column(c).to_pylist() for c in cols)))
    return sorted(rows)


def test_b82_the_stage_from_split_objects_holds_the_same_contigs_sequences_and_features(built):
    a, c = tree(built["A"]["root"]), tree(built["C"]["root"])
    differ = sorted(k for k in set(a) | set(c) if a.get(k) != c.get(k))
    print("B82-DIFFER " + json.dumps(differ))
    assert differ and all(k.startswith(OBJECT_KEYED) for k in differ), differ
    ra, rc = built["A"]["root"], built["C"]["root"]
    # the fixture as part 2 amended cuts it: a genome's contigs in several objects, a shared contig (DEC-27) and a
    # case variant (two records of one contig_uid, other raw bytes) in the split stage
    split = built["base"] / "split"
    holder = {ids.contig_uid(r.seq): p.name for p in r1.objects(split) for r in r1.fasta.iter_records(p)}
    genomes = json.loads((split / "genomes.json").read_text())
    multi = next(g for g in genomes if len(g["contig_uids"]) == 3)
    assert len({holder[bytes.fromhex(h)] for h in multi["contig_uids"]}) >= 2
    # genome_input: the same rows (genomes, their contigs, kinds and codes)
    gi = "l0seq/genome_input/stage=B82"
    gcols = ["contig_uid", "genome_uid", "is_circular", "kind", "genetic_code", "assembly_quality"]
    assert len(_rows(ra, gi, gcols)) == sum(len(g["contig_uids"]) for g in genomes)
    assert _rows(ra, gi, gcols) == _rows(rc, gi, gcols)
    # contigs: the same index rows, defaults included (the file itself is among the equal ones above)
    idx = "l0seq/contig_index/stage=B82"
    cols = ["contig_uid", "raw_digest", "contig_len", "is_default_variant"]
    assert _rows(ra, idx, cols) == _rows(rc, idx, cols)
    assert len({r[0] for r in _rows(ra, idx, cols)}) < len(_rows(ra, idx, cols))  # the case variant is in it
    # sequences: every stored sequence read back through each store is the same bytes, under its contig_uid
    sa, sc = SeqStore(ra, [STAGE]), SeqStore(rc, [STAGE])
    try:
        for cu, rd, n, _ in _rows(ra, idx, cols):
            seq = sa.raw(rd)
            assert seq == sc.raw(rd) and len(seq) == n and ids.contig_uid(seq) == cu
    finally:
        sa.close()
        sc.close()
    # features: the gene calls' feature_uids and coordinates
    gc = next(k.rsplit("/", 1)[0] for k in a if k.startswith("l1/protein_occurrence/"))
    fcols = ["feature_uid", "contig_uid", "start", "end", "strand", "protein_uid"]
    assert len(_rows(ra, gc, fcols)) > 100 and _rows(ra, gc, fcols) == _rows(rc, gc, fcols)
    # what the object-keyed tables still agree on: the stage's records by contig, without object or ordinal
    occ = "l0seq/contig_occurrence/stage=B82"
    ocols = ["contig_uid", "raw_digest", "accession", "original_header"]
    pat = "source=*/part-*.parquet"
    assert _rows(ra, occ, ocols, pat) == _rows(rc, occ, ocols, pat)
    loc = "l0seq/seq_locator/stage=B82"
    assert _rows(ra, loc, ["raw_digest", "contig_len"]) == _rows(rc, loc, ["raw_digest", "contig_len"])
    # DEC-110: s1 has an identical copy at the far end, which the split puts in another object. Its contig_label is the
    # record of the least (object sha256, record ordinal) (`store._label_batches`): in A the first record of the one
    # object; in C the first copy in the object of least sha256 among those holding it (oracle: hashlib over the files)
    lab = "l0seq/contig_label/stage=B82"
    lcols = ["contig_uid", "original_header", "l0_object_sha256", "n_records"]
    s1 = bytes.fromhex(next(g for g in genomes if len(g["contig_uids"]) == 2)["contig_uids"][0])
    la = {r[0]: r[1:] for r in _rows(ra, lab, lcols)}
    lc = {r[0]: r[1:] for r in _rows(rc, lab, lcols)}
    assert la.keys() == lc.keys() and all(la[u][2] == lc[u][2] for u in la)  # the same contigs and record counts
    src_obj = built["base"] / "src" / "stage.fna.gz"
    assert la[s1] == ("s1 b82 fixture", hashlib.sha256(src_obj.read_bytes()).digest(), 2)
    holders = sorted((hashlib.sha256(p.read_bytes()).digest(), p) for p in r1.objects(split)
                     if any(ids.contig_uid(r.seq) == s1 for r in r1.fasta.iter_records(p)))
    assert len(holders) == 2
    first = next(r.header for r in r1.fasta.iter_records(holders[0][1]) if ids.contig_uid(r.seq) == s1)
    assert lc[s1] == (first, holders[0][0], 2)
    print("B82-LABEL " + json.dumps({"A": la[s1][0], "C": lc[s1][0], "C_object": holders[0][1].name}))
    man = "l0/l0_manifest/stage=B82"
    assert len(_rows(ra, man, ["object_sha256"])) == 1 < len(_rows(rc, man, ["object_sha256"]))


def test_b82_measured_ingest_of_the_fixture(built, record_property):
    for k in "ACB":
        record_property(f"{k}_ingest_cpu_min", built[k]["ingest_cpu_min"])
        record_property(f"{k}_ingest_wall_s", built[k]["ingest_wall_s"])
    for k in "AC":
        assert built[k]["ingest"]["ingest"]["cpu_min"] <= built[k]["prof"].cpu_min_per_process
    # the objects: written as gzip by the split, read by ingest as they are
    assert all(gzip.decompress(p.read_bytes()) for p in (built["base"] / "split").glob("*.part-*.fna.gz"))
