"""Card B-82 (part 1, steps 1-2; part 2 amended; DEC-110): `b82_split_objects.py` cuts a staged input directory's
FASTA objects into many objects of about `--target-bytes` decompressed bytes, between records (the records of one
contig_uid whose raw bytes differ, case variants, stay in one object and in order; identical copies of a contig and a
genome's contigs may sit in several objects), gzip level 1, so that ingest can run in parallel batches (card B-30
splits only at object boundaries).

The oracles are independent of the script: `biobox.fasta.iter_records` and `biobox.ids.contig_uid` (ingest's own
reader and key) over the original and the new objects, a brute-force loop here over the genomes' contigs, Python's
`gzip`, `hashlib` and the two staging checks the card names, run as the stage driver runs them:
`s2_check_inputs.py` (`problems: []`) and `stage_est.py conf` (exit 0) with the printed `SUM=` lines.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import random
import subprocess
import sys
from pathlib import Path

import pytest

from biobox import fasta, ids

pytestmark = pytest.mark.covers("B-82", "D-03")

REPO = Path(__file__).resolve().parents[2]
BSP = REPO / "scripts" / "stress" / "build_stage_pod"
SCRIPT = BSP / "b82_split_objects.py"
FIX = REPO / "tests" / "fixtures" / "micro_s0"
TARGET = 60_000  # decompressed bytes per new object: T4 and M. genitalium are each larger than it
STAGE = "B82"


def _rand(rng: random.Random, n: int) -> bytes:
    return bytes(b"ACGT"[b & 3] for b in rng.randbytes(n))


def _rec(header: str, seq: bytes, width: int = 70) -> bytes:
    return b"\n".join(fasta.format_record(header, seq, width)) + b"\n"


def _genome(uids: list[bytes], kind: str, code: int, circular: list[bytes] = ()) -> dict:
    return {"contig_uids": [u.hex() for u in uids], "genetic_code": code, "kind": kind,
            "circular": [u.hex() for u in circular], "assembly_quality": "complete"}


def make_stage(d: Path) -> dict:
    """A staged input directory with one FASTA object of several genomes: lambda, T4 and M. genitalium (the two
    last larger than TARGET), a genome of three contigs whose records are interleaved with single-contig genomes,
    two genomes that share a contig (DEC-27), and five small genomes, one of whose contig has a second, lower-case
    record (a case variant, same contig_uid) after another genome's; last, an identical copy of the first record
    (same contig_uid, same bytes, another header); plus two files that are not objects. Returns
    the genomes by name (their contig uids) for the checks."""
    d.mkdir(parents=True)
    rng = random.Random(82)
    real = {name: fasta.read(FIX / f)[0].seq for name, f in (
        ("lambda", "NC_001416.1.fna.gz"), ("t4", "NC_000866.4.fna.gz"), ("mgen", "NC_000908.2.fna.gz"))}
    syn = {n: _rand(rng, k) for n, k in (("s1", 10_000), ("s2", 9_000), ("s3", 11_000), ("m_a", 14_000),
                                        ("m_b", 12_000), ("m_c", 9_500), *((f"x{i}", 7_000 + 500 * i)
                                                                          for i in range(5)))}
    seqs = {**real, **syn}
    seqs["x3v"] = seqs["x3"].lower()  # the same contig_uid as x3, other raw bytes
    seqs["s1r"] = seqs["s1"]  # an identical copy of s1 at the far end of the object (DEC-110)
    order = ["s1", "lambda", "s2", "s3", "m_a", "x0", "m_b", "x1", "m_c", "t4", "x2", "mgen", "x3", "x4", "x3v",
             "s1r"]
    body = b"".join(_rec(f"{n} b82 fixture", seqs[n], 60 if n.startswith("x") else 70) for n in order)
    with gzip.GzipFile(d / "stage.fna.gz", "wb", mtime=0) as fh:  # a staged object: gzip, as the stagers write them
        fh.write(body)
    uid = {n: ids.contig_uid(s) for n, s in seqs.items()}
    genomes = {
        "lambda": ([uid["lambda"]], "virus", 11, []),
        "t4": ([uid["t4"]], "virus", 11, []),
        "mgen": ([uid["mgen"]], "prokaryote", 4, [uid["mgen"]]),
        "shared1": ([uid["s1"], uid["s2"]], "virus", 11, []),
        "shared2": ([uid["s2"], uid["s3"]], "virus", 11, []),
        "multi": ([uid["m_a"], uid["m_b"], uid["m_c"]], "virus", 11, []),
        **{f"x{i}": ([uid[f"x{i}"]], "virus", 11, []) for i in range(5)},
    }
    (d / "genomes.json").write_text(json.dumps([_genome(*g) for g in genomes.values()], indent=1) + "\n")
    (d / "objects.json").write_text(json.dumps([{"path": "stage.fna.gz", "source_name": "b82_fixture",
                                                  "source_release": "1", "license": "test",
                                                  "redistributable": True}], indent=1) + "\n")
    (d / "records.tsv").write_text("name\tbases\n" + "".join(f"{n}\t{len(seqs[n])}\n" for n in order))
    (d / "meta").mkdir()
    (d / "meta" / "notes.txt").write_text("not an object\n")
    return {n: g[0] for n, g in genomes.items()}


def split(src: Path, dst: Path, target: int = TARGET, *extra: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), str(src), str(dst), "--target-bytes", str(target), *extra],
                          capture_output=True, text=True, check=False)


def tree(d: Path) -> dict[str, str]:
    return {p.relative_to(d).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(Path(d).rglob("*")) if p.is_file()}


def objects(d: Path) -> list[Path]:
    return [d / o["path"] for o in json.loads((d / "objects.json").read_text())]


def raw(p: Path) -> bytes:
    with fasta._open(p) as fh:
        return fh.read()


@pytest.fixture(scope="module")
def staged(tmp_path_factory):
    base = tmp_path_factory.mktemp("b82")
    genomes = make_stage(base / "src")
    res = split(base / "src", base / "dst")
    assert res.returncode == 0, res.stdout + res.stderr
    return base, genomes, res


def test_b82_the_new_objects_concatenated_are_the_original_byte_for_byte(staged):
    base, _, _ = staged
    new = objects(base / "dst")
    assert len(new) > 3 and all(p.name.startswith("stage.part-") and p.name.endswith(".fna.gz") for p in new)
    assert b"".join(raw(p) for p in new) == raw(base / "src" / "stage.fna.gz")
    old = [(r.header, r.seq) for r in fasta.iter_records(base / "src" / "stage.fna.gz")]
    assert [(r.header, r.seq) for p in new for r in fasta.iter_records(p)] == old  # ingest's reader: same records


def _blocks(sizes: list[int], keys: list) -> list[tuple[int, int, int]]:
    """Brute force, written here: the runs of records that a cut may not enter (a run ends where every key met so far
    has had its last record), as (first, end, bytes)."""
    out, start = [], 0
    for i in range(len(keys)):
        if all(i >= max(j for j, v in enumerate(keys) if v == k) for k in set(keys[start:i + 1])):
            out.append((start, i + 1, sum(sizes[start:i + 1])))
            start = i + 1
    return out


def _keys(seqs: list[bytes]) -> list:
    """DEC-110, written here: a record's key is its contig_uid when that contig has records of differing raw bytes in
    the object (case variants stay together), else the record itself (identical copies may be cut apart)."""
    raw_of: dict[bytes, set[bytes]] = {}
    for q in seqs:
        raw_of.setdefault(ids.contig_uid(q), set()).add(q)
    return [ids.contig_uid(q) if len(raw_of[ids.contig_uid(q)]) > 1 else ("record", i) for i, q in enumerate(seqs)]


def test_b82_case_variants_stay_together_identical_copies_and_genomes_may_spread(staged):
    base, genomes, _ = staged
    where: dict[bytes, set[str]] = {}
    sizes, order = {}, []
    for p in objects(base / "dst"):
        sizes[p.name] = len(raw(p))
        for r in fasta.iter_records(p):
            u = ids.contig_uid(r.seq)
            where.setdefault(u, set()).add(p.name)
            order.append((p.name, r.header, u))
    # the case variant: both records of x3 in one object, in their order, with x4 between them
    (part,) = where[genomes["x3"][0]]
    in_part = [h for n, h, _ in order if n == part]
    i3 = in_part.index("x3 b82 fixture")
    assert in_part[i3:i3 + 3] == ["x3 b82 fixture", "x4 b82 fixture", "x3v b82 fixture"]
    # the identical copy of s1 at the far end is cut away from the first (DEC-110); no other contig is in two objects
    assert len(where[genomes["shared1"][0]]) == 2
    assert all(len(v) == 1 for u, v in where.items() if u != genomes["shared1"][0])
    # genomes are not kept whole: the three-contig genome and a genome with a shared contig (DEC-27) spread
    for name in ("multi", "shared1"):
        assert len(set().union(*(where[u] for u in genomes[name]))) >= 2, name
    # the cut: the blocks of the original (brute force) packed in order, at most TARGET bytes unless a block is larger
    recs = [r for r in fasta.iter_records(base / "src" / "stage.fna.gz")]
    body = raw(base / "src" / "stage.fna.gz")
    starts = [body.index(b">" + r.header.encode() + b"\n") for r in recs] + [len(body)]
    blocks = _blocks([starts[i + 1] - starts[i] for i in range(len(recs))], _keys([r.seq for r in recs]))
    packed: list[int] = []
    for _, _, n in blocks:
        if packed and packed[-1] + n <= TARGET:
            packed[-1] += n
        else:
            packed.append(n)
    assert list(sizes.values()) == packed
    over = {n for n, s in sizes.items() if s > TARGET}  # only the single records larger than the target
    assert over == {next(iter(where[genomes[b][0]])) for b in ("t4", "mgen")}
    assert len(sizes) >= 7


def test_b82_objects_json_names_the_new_objects_and_every_other_file_is_copied(staged):
    base, _, res = staged
    src, dst = base / "src", base / "dst"
    old = json.loads((src / "objects.json").read_text())[0]
    new = json.loads((dst / "objects.json").read_text())
    assert [o["path"] for o in new] == [f"stage.part-{k:05d}.fna.gz" for k in range(len(new))]
    assert all({k: v for k, v in o.items() if k != "path"} == {k: v for k, v in old.items() if k != "path"}
               for o in new)
    for rel in ("genomes.json", "records.tsv", "meta/notes.txt"):  # genomes.json names no object: as it was
        assert (dst / rel).read_bytes() == (src / rel).read_bytes(), rel
    assert not (dst / "stage.fna.gz").exists()
    # SHA256SUMS: every file of the directory but itself, by relative path, in sha256sum's format
    t = tree(dst)
    sums = (dst / "SHA256SUMS").read_text()
    assert sums == "".join(f"{h}  {n}\n" for n, h in sorted(t.items()) if n != "SHA256SUMS")
    # the SUM= lines: genomes.json, objects.json, then each object in objects.json's order
    want = [f"SUM={t[n]} {n}" for n in ("genomes.json", "objects.json", *(o["path"] for o in new))]
    assert [ln for ln in res.stdout.splitlines() if ln.startswith("SUM=")] == want


def test_b82_new_objects_are_deterministic_gzip_level_1_without_name_or_time(staged, tmp_path):
    base, _, _ = staged
    for p in objects(base / "dst"):
        head = p.read_bytes()[:10]
        assert head[:3] == b"\x1f\x8b\x08" and head[3] & 0x08 == 0, p.name  # deflate; no FNAME
        assert head[4:8] == b"\0\0\0\0", p.name  # mtime 0
        assert head[8] == 4, p.name  # XFL 4: written at the fastest level, gzip level 1 (part 2 amended)
    again = split(base / "src", tmp_path / "again", TARGET, "--threads", "3")
    assert again.returncode == 0, again.stderr
    assert tree(tmp_path / "again") == tree(base / "dst")  # a second run, at another thread count: the same bytes
    assert again.stdout == staged[2].stdout


def test_b82_several_objects_cut_in_parallel_processes_give_the_same_bytes(tmp_path):
    src = tmp_path / "src"
    make_stage(src)
    objs = json.loads((src / "objects.json").read_text())
    rng = random.Random(8203)
    with gzip.GzipFile(src / "more.fa.gz", "wb", mtime=0) as fh:
        fh.write(b"".join(_rec(f"y{i}", _rand(rng, 20_000 + 1_000 * i)) for i in range(6)))
    (src / "objects.json").write_text(json.dumps([*objs, {**objs[0], "path": "more.fa.gz"}], indent=1) + "\n")
    one, three = split(src, tmp_path / "one", TARGET, "--threads", "1"), split(src, tmp_path / "three", TARGET,
                                                                                  "--threads", "3")
    assert one.returncode == three.returncode == 0, one.stderr + three.stderr
    assert tree(tmp_path / "one") == tree(tmp_path / "three") and one.stdout == three.stdout
    names = [p.name for p in objects(tmp_path / "one")]
    assert names[-3:] == ["more.part-00000.fna.gz", "more.part-00001.fna.gz", "more.part-00002.fna.gz"]
    assert names[0] == "stage.part-00000.fna.gz"


def test_b82_a_directory_already_split_is_left_unchanged(staged, tmp_path):
    base, _, _ = staged
    res = split(base / "dst", tmp_path / "twice")
    assert res.returncode == 0, res.stderr
    assert tree(tmp_path / "twice") == tree(base / "dst")
    small = split(base / "src", tmp_path / "whole", 10**9)  # nothing over the target: every byte as it was
    assert small.returncode == 0, small.stderr
    assert {k: v for k, v in tree(tmp_path / "whole").items() if k != "SHA256SUMS"} == tree(base / "src")


def test_b82_the_split_directory_passes_s2_check_inputs_and_stage_est_conf(staged, tmp_path):
    base, genomes, res = staged
    dst = base / "dst"
    chk = subprocess.run([sys.executable, str(BSP / "s2_check_inputs.py"), STAGE, str(dst / "genomes.json"),
                          str(dst / "objects.json")], capture_output=True, text=True, check=False)
    assert chk.returncode == 0, chk.stdout + chk.stderr
    rep = json.loads(chk.stdout)
    assert rep["problems"] == [] and rep["genomes"] == len(genomes)
    assert rep["byte_pass"]["contigs_in_no_object"] == 0
    conf = tmp_path / f"{STAGE}.conf"
    conf.write_text("\n".join([f"STAGE={STAGE}", "NOTE=planning/measurements/2026-12-08_b82_split_objects.md",
                               f"INPUTS={dst}", *[ln for ln in res.stdout.splitlines() if ln.startswith("SUM=")],
                               "DEPTH=called", "CRISPR=no", ""]))
    est = subprocess.run([sys.executable, "-I", str(BSP / "stage_est.py"), "conf", str(conf), "--stage", STAGE,
                          "--sums", str(tmp_path / "sums")], capture_output=True, text=True, check=False)
    assert est.returncode == 0, est.stdout + est.stderr
    for line in (tmp_path / "sums").read_text().splitlines():  # `sha256sum -c` of the driver, done here
        h, name = line.split("  ", 1)
        assert hashlib.sha256((dst / name).read_bytes()).hexdigest() == h, name


def test_b82_records_are_cut_as_ingest_reads_them(tmp_path):
    """CRLF lines, blank lines, a record without a final newline and blank lines before the first header: the new
    objects hold the same bytes and ingest's reader finds the same records and contig uids in them."""
    src = tmp_path / "src"
    src.mkdir()
    rng = random.Random(8202)
    seqs = [_rand(rng, n) for n in (30_000, 25_000, 40_000, 5_000)]
    body = (b"\n \n" + b">a one\r\n" + b"\r\n".join(seqs[0][i:i + 80] for i in range(0, 30_000, 80)) + b"\r\n\r\n"
            + _rec("b two", seqs[1].lower(), 61) + b"\n\n" + _rec("c three", seqs[2], 0)
            + b">d four\n" + seqs[3][:2_000] + b"\n" + seqs[3][2_000:])
    (src / "x.fa").write_bytes(body)
    (src / "genomes.json").write_text(json.dumps([_genome([ids.contig_uid(s)], "virus", 11) for s in seqs]))
    (src / "objects.json").write_text(json.dumps([{"path": "x.fa", "source_name": "t", "source_release": "1"}]))
    res = split(src, tmp_path / "dst", 32_000)
    assert res.returncode == 0, res.stderr
    new = objects(tmp_path / "dst")
    assert [p.name for p in new] == [f"x.part-{k:05d}.fna.gz" for k in range(4)]
    assert b"".join(raw(p) for p in new) == body
    got = [(r.header, ids.contig_uid(r.seq)) for p in new for r in fasta.iter_records(p)]
    assert got == [(r.header, ids.contig_uid(r.seq)) for r in fasta.iter_records(src / "x.fa")]


def test_b82_refusals_leave_no_directory(tmp_path):
    src = tmp_path / "src"
    make_stage(src)
    (tmp_path / "taken").mkdir()
    assert split(src, tmp_path / "taken").returncode == 2  # the destination exists
    bad = tmp_path / "bad"
    bad.mkdir()
    (bad / "x.fa").write_bytes(b"ACGT\n>r\nACGT\n")  # sequence before the first header: ingest refuses the file
    (bad / "genomes.json").write_text("[]")
    (bad / "objects.json").write_text(json.dumps([{"path": "x.fa", "source_name": "t", "source_release": "1"}]))
    res = split(bad, tmp_path / "out", 1)
    assert res.returncode == 2 and "before the first header" in res.stderr
    assert not (tmp_path / "out").exists()
    assert not [p for p in tmp_path.iterdir() if p.name.startswith("out")]
