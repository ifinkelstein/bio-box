"""Ring R1 tests for card C-94: `ULR1A`, unbinned long-read and vent contigs rescued from primary assemblies after
subtracting every contig an earlier stage holds (DEC-97 (1), DEC-119, DEC-120, DEC-60 (1), DEC-65, DEC-80 (3)).

Fixtures only: constructed sequences with planted terminal repeats, a held contig, MAGs whose contigs recur unbinned,
a tar of assemblies. No pod tool is needed (DuckDB and pyarrow are in the locked environment)."""
from __future__ import annotations

import csv
import gzip
import importlib.util
import io
import json
import random
import subprocess
import sys
import tarfile
from pathlib import Path

import pytest

pytestmark = pytest.mark.covers("C-94")  # ring R1 by directory (tests/conftest.py)

REPO = Path(__file__).resolve().parents[2]
BSP = REPO / "scripts" / "stress" / "build_stage_pod"
STAGES = BSP / "stages" / "templates"


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, BSP / f"{name}.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def _mod():
    return _load("c94_ulr1_unbinned_rescue")


def _seq(seed: int, n: int) -> bytes:
    rng = random.Random(seed)
    return bytes(rng.choice(b"ACGT") for _ in range(n))


def _rc(s: bytes) -> bytes:
    return s.translate(bytes.maketrans(b"ACGT", b"TGCA"))[::-1]


def _fa(records) -> bytes:
    return b"".join(b">" + h.encode() + b"\n" + s + b"\n" for h, s in records)


# --- constructed contigs ---------------------------------------------------------------------------------------------
LONG = _seq(1, 12_000)  # linear, kept (>= 10 kb)
SHORT_LIN = _seq(2, 7_000)  # linear, no repeat: below 10 kb, left for later
CIRC_FLAG = _seq(3, 6_000)  # hifiasm "c": circular, no repeat, kept untrimmed
_D = _seq(4, 5_900)
DTR = _D + _D[:100]  # exact 100 bp direct terminal repeat: trimmed to 5,900, circular
_L = _seq(5, 50)
ITR = _L + b"A" + _seq(55, 5_900) + b"A" + _rc(_L)  # exactly 50 bp inverted terminal repeat (A vs A ends it)
TINY_CIRC = _seq(6, 3_000)  # circular but below 5 kb
HELD = _seq(7, 15_000)  # held by an earlier stage: dropped
GAPPED = _seq(8, 11_000)[:5_000] + b"-" + _seq(8, 11_000)[5_001:]
MAG1_A, MAG1_B = _seq(10, 11_000), _seq(11, 1_200)  # MAG contigs stay whole whatever their length
MAG2_A = _seq(12, 20_000)
VENT_LONG = _seq(13, 25_000)
VENT_SHORT = _seq(14, 900)


def _fixture(tmp_path: Path, *, hifiasm_redistributable: bool = True):
    from biobox import ids

    early = tmp_path / "EARLY"
    early.mkdir()
    (early / "genomes.json").write_text(json.dumps([{
        "contig_uids": [ids.contig_uid(HELD).hex()], "genetic_code": 11, "kind": "prokaryote", "circular": [],
        "assembly_quality": "mag_mq"}]), encoding="utf-8")
    hifi = tmp_path / "hifiasm.fasta"
    hifi.write_bytes(_fa([
        ("s0.ctg000001l", LONG), ("s1.ctg000002l", SHORT_LIN), ("s2.ctg000003c", CIRC_FLAG),
        ("s3.ctg000004l", DTR), ("s4.ctg000005l", ITR), ("s5.ctg000006c", TINY_CIRC), ("s6.ctg000007l", HELD),
        ("s7.ctg000008l", LONG), ("s8.ctg000009l", GAPPED),
    ]))
    mags = tmp_path / "ncbi"
    mags.mkdir()
    with gzip.open(mags / "GCA_000000001.1_genomic.fna.gz", "wb") as g:
        g.write(_fa([("JAAA01000001.1 MAG bin.1", MAG1_A), ("JAAA01000002.1 MAG bin.1", MAG1_B)]))
    with gzip.open(mags / "GCA_000000002.1_genomic.fna.gz", "wb") as g:
        g.write(_fa([("JAAB01000001.1 MAG bin.2", MAG2_A)]))
    (mags / "SHA256SUMS").write_text("x\n", encoding="utf-8")
    tar = tmp_path / "vents.tar.gz"
    with tarfile.open(tar, "w:gz") as tf:
        for name, data in (
            ("vents/S1.contigs.fa.gz", gzip.compress(_fa([("k127_1", VENT_LONG), ("k127_2", VENT_SHORT),
                                                           ("k127_3", MAG1_A)]), mtime=0)),
            ("vents/S2.contigs.fa", _fa([("k127_9", MAG2_A), ("k127_10", VENT_LONG)])),
            ("vents/README.txt", b"not sequence\n"),
        ):
            ti = tarfile.TarInfo(name)
            ti.size = len(data)
            tf.addfile(ti, io.BytesIO(data))
    common = {"retrieved_at": "2026-11-26T04:20:42Z"}
    sources = [
        {"name": "LR_ARC_HIFIASM", "source_name": "tower_lr_arc", "group": "ulr1a_lr_arc", "path": str(hifi),
         "layout": "fasta", "role": "unbinned", "circular_rule": "hifiasm", "license": "CC BY 4.0",
         "source_release": "figshare-32054802", "redistributable": hifiasm_redistributable, **common},
        {"name": "DSV70", "source_name": "tower_dsv70", "group": "ulr1a_dsv70", "path": str(tar),
         "layout": "tar", "role": "unbinned", "circular_rule": "none", "license": "CC0",
         "source_release": "S-BSST2227", "redistributable": True, **common},
        {"name": "DSV70_NCBI", "source_name": "tower_r26_11_6_ncbi_fna", "group": "ulr1a_dsv70_ncbi",
         "path": str(mags), "layout": "genome_dir", "role": "mag", "license": "INSDC (public)",
         "source_release": "PRJNA1244896", "redistributable": True, **common},
    ]
    return sources, early


def _run(m, tmp_path, sources, early, k: int, **kw):
    return m.stage(m.load_sources(sources), stage_name="ULR1A", out=tmp_path / f"run{k}" / "ULR1A",
                   work=tmp_path / f"work{k}", owners={"EARLY": early}, **kw)


def test_c94_itr_and_header_circular_rules():
    m = _mod()
    assert m.itr_length(ITR) == 50
    assert m.itr_length(LONG) == 0
    pal = _seq(20, 3_000)
    assert m.itr_length(pal + _rc(pal)) == 0  # a whole palindrome is not an ITR
    poly = b"A" * 40 + _seq(21, 6_000) + b"T" * 40
    assert m.itr_length(poly) == 0  # low-complexity ends
    big = _seq(22, 1_200)
    assert m.itr_length(big + _seq(23, 6_000) + _rc(big)) == 0  # longer than 1,000 bp
    assert m.header_circular("s2.ctg000003c", "hifiasm") is True
    assert m.header_circular("s2.ctg000003l", "hifiasm") is False
    assert m.header_circular("ctg1 length=9 coverage=2 circular=yes", "circular_yes") is True
    assert m.header_circular("ctg1 length=9 coverage=2 circular=no", "circular_yes") is False
    assert m.header_circular("k127_1 circular", "none") is False


def test_c94_floor_dec65_trim_and_itr_classification():
    m = _mod()
    c = m.classify_unbinned("s3.ctg000004l", DTR, "hifiasm")
    assert (c["keep"], c["circular"], c["trim"], c["length"], c["dec65"]) == (True, True, 100, 5_900, "exact")
    assert c["seq"] == _D
    c = m.classify_unbinned("s2.ctg000003c", CIRC_FLAG, "hifiasm")
    assert (c["keep"], c["circular"], c["trim"]) == (True, True, 0)
    c = m.classify_unbinned("s4.ctg000005l", ITR, "hifiasm")
    assert (c["keep"], c["circular"], c["itr"]) == (True, False, 50)
    c = m.classify_unbinned("s1.ctg000002l", SHORT_LIN, "hifiasm")
    assert (c["keep"], c["reason"]) == (False, "below_10kb_linear_no_itr")
    c = m.classify_unbinned("s5.ctg000006c", TINY_CIRC, "hifiasm")
    assert (c["keep"], c["reason"]) == (False, "below_5kb_dec60")
    c = m.classify_unbinned("x", LONG, "none")
    assert (c["keep"], c["circular"]) == (True, False)


def test_c94_stage_subtracts_held_contigs_keeps_mags_whole_and_is_deterministic(tmp_path):
    m = _mod()
    from biobox import ids

    sources, early = _fixture(tmp_path)
    reps = [_run(m, tmp_path, sources, early, k, target_bytes=20_000) for k in (0, 1)]
    rep = reps[0]
    out = tmp_path / "run0" / "ULR1A"
    genomes = json.loads((out / "genomes.json").read_text(encoding="utf-8"))
    by_uid = {u: g for g in genomes for u in g["contig_uids"]}
    uid = lambda s: ids.contig_uid(s).hex()  # noqa: E731
    # kept unbinned: LONG (once: its repeat is listed), CIRC_FLAG, DTR (trimmed), ITR, VENT_LONG (once)
    for s in (LONG, CIRC_FLAG, _D, ITR, VENT_LONG):
        assert uid(s) in by_uid and by_uid[uid(s)]["assembly_quality"] == "contig"
    assert by_uid[uid(_D)]["circular"] == [uid(_D)] and by_uid[uid(CIRC_FLAG)]["circular"] == [uid(CIRC_FLAG)]
    assert by_uid[uid(ITR)]["circular"] == [] and by_uid[uid(LONG)]["circular"] == []
    # dropped: the held contig, the short ones, the gapped record, the untrimmed DTR copy
    for s in (HELD, SHORT_LIN, TINY_CIRC, VENT_SHORT, DTR):
        assert uid(s) not in by_uid
    # MAGs whole (a 1.2 kb contig included); their unbinned copies in the tar are not a genome of their own
    mag1 = by_uid[uid(MAG1_A)]
    assert mag1["contig_uids"] == sorted([uid(MAG1_A), uid(MAG1_B)]) and mag1["assembly_quality"] == "mag_mq"
    assert by_uid[uid(MAG2_A)]["contig_uids"] == [uid(MAG2_A)]
    assert all(g["kind"] == "prokaryote" and g["genetic_code"] == 11 for g in genomes)
    assert len(genomes) == 7
    assert rep["held_dropped_by"] == {"EARLY": 1} and rep["held_dropped_bp"] == 15_000
    assert rep["distinct_contigs"] == 8 and rep["net_new_bp"] == rep["distinct_bp"]
    assert rep["per_source"]["DSV70"]["binned_in_stage_mag"] == 2
    assert rep["per_source"]["LR_ARC_HIFIASM"]["left_out_records"] == 1
    with open(out / "held_dropped.tsv", encoding="utf-8") as fh:
        held = list(csv.DictReader(fh, delimiter="\t"))
    assert [(r["contig_uid"], r["owner_stage"]) for r in held] == [(uid(HELD), "EARLY")]
    with open(out / "repeated_records.tsv", encoding="utf-8") as fh:
        assert {r["contig_name"] for r in csv.DictReader(fh, delimiter="\t")} == {"s7.ctg000008l", "k127_10"}
    with gzip.open(out / "ULR1A_left_for_later.tsv.gz", "rt", encoding="utf-8") as fh:
        reasons = sorted(r["reason"] for r in csv.DictReader(fh, delimiter="\t"))
    assert reasons.count("below_10kb_linear_no_itr") == 1 and "below_5kb_dec60" in reasons
    with open(out / "skipped_members.tsv", encoding="utf-8") as fh:
        assert {r["member"] for r in csv.DictReader(fh, delimiter="\t")} == {"vents/README.txt", "SHA256SUMS"}
    # parts: at most 20,000 decompressed bytes unless one genome is larger; every contig once; byte-identical rerun
    objs = json.loads((out / "objects.json").read_text(encoding="utf-8"))
    seen = []
    for o in objs:
        data = gzip.decompress(Path(o["path"]).read_bytes())
        n_rec = data.count(b">")
        assert len(data) <= 20_000 or n_rec <= 2
        seen += [ln[1:].decode() for ln in data.split(b"\n") if ln.startswith(b">")]
        assert Path(o["path"]).parent == out
        assert o["redistributable"] is True
    assert sorted(seen) == sorted(by_uid)
    assert {o["source_name"] for o in objs} == {"tower_lr_arc", "tower_dsv70", "tower_r26_11_6_ncbi_fna"}
    sums0 = dict(ln.split("  ")[::-1] for ln in (out / "SHA256SUMS").read_text().splitlines())
    sums1 = dict(ln.split("  ")[::-1] for ln in (tmp_path / "run1" / "ULR1A" / "SHA256SUMS").read_text().splitlines())
    for name in sums0:
        if name not in ("objects.json", "stage_report.json"):
            assert sums0[name] == sums1[name], name
    assert rep["sum_lines"][0].startswith("SUM=") and rep["sum_lines"][0].endswith(" genomes.json")
    assert not (tmp_path / "work0" / "spool.fa").exists()

    proc = subprocess.run([sys.executable, str(BSP / "s2_check_inputs.py"), "ULR1A", str(out / "genomes.json"),
                           str(out / "objects.json")], capture_output=True, text=True, check=False)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    chk = json.loads(proc.stdout)
    assert chk["problems"] == [] and chk["kinds"] == ["prokaryote"] and chk["codes"] == [11]
    assert chk["byte_pass"]["contigs"] == 8 and chk["circular_rows"] == 2


def test_c94_mag_wholly_held_is_dropped_and_later_stages_recorded_only(tmp_path):
    m = _mod()
    from biobox import ids

    sources, early = _fixture(tmp_path)
    gj = json.loads((early / "genomes.json").read_text(encoding="utf-8"))
    gj.append({"contig_uids": [ids.contig_uid(MAG2_A).hex()], "genetic_code": 11, "kind": "prokaryote",
               "circular": [], "assembly_quality": "mag_mq"})
    (early / "genomes.json").write_text(json.dumps(gj), encoding="utf-8")
    late = tmp_path / "LATE"
    late.mkdir()
    (late / "genomes.json").write_text(json.dumps([{
        "contig_uids": [ids.contig_uid(LONG).hex()], "genetic_code": 11, "kind": "prokaryote", "circular": [],
        "assembly_quality": "contig"}]), encoding="utf-8")
    rep = _run(m, tmp_path, sources, early, 0, later={"LATE": late})
    out = tmp_path / "run0" / "ULR1A"
    genomes = json.loads((out / "genomes.json").read_text(encoding="utf-8"))
    uids = {u for g in genomes for u in g["contig_uids"]}
    assert ids.contig_uid(MAG2_A).hex() not in uids  # its MAG is held whole; its unbinned copy stays binned
    assert ids.contig_uid(LONG).hex() in uids  # a later stage's contig is kept, and recorded
    assert rep["per_source"]["DSV70_NCBI"]["mag_all_contigs_held"] == 1
    assert rep["later_by"] == {"LATE": 1}


def test_c94_mixed_redistributable_is_refused(tmp_path):
    m = _mod()
    sources, early = _fixture(tmp_path, hifiasm_redistributable=False)
    with pytest.raises(m.Refused, match="DEC-80"):
        _run(m, tmp_path, sources, early, 0)
    assert not (tmp_path / "run0" / "ULR1A").exists()


def test_c94_measure_reports_net_new_without_writing_a_stage(tmp_path):
    m = _mod()
    sources, early = _fixture(tmp_path)
    rep = m.measure(m.load_sources([sources[0]]), work=tmp_path / "w", owners={"EARLY": early})
    assert rep["held_by"] == {"EARLY": 1} and rep["held_bp"] == 15_000
    # LONG, CIRC_FLAG, trimmed DTR, ITR and HELD pass the floor; LONG's copy is a repeat
    assert rep["contigs"] == 5 and rep["net_new_contigs"] == 4
    assert rep["net_new_bp"] == 12_000 + 6_000 + 5_900 + 6_002
    assert not any(p.suffix == ".gz" for p in (tmp_path / "w").rglob("*"))


def test_c94_render_conf_passes_stage_est(tmp_path):
    m = _mod()
    est = _load("stage_est")
    text = m.render_conf(stage_name="ULR1A", inputs="/tmp/if2453/s2/inputs/ULR1A",
                         sum_lines=[f"SUM={'a' * 64} genomes.json", f"SUM={'b' * 64} objects.json",
                                    f"SUM={'c' * 64} ulr1a_lr_arc.part-00000.fna.gz"],
                         note="planning/measurements/2026-12-11_c94_ulr1a_inputs.md", after="V4",
                         expect={"GTDB232A": 3}, header=["Stage ULR1A (card C-94)"])
    p = tmp_path / "ULR1A.conf"
    p.write_text(text, encoding="utf-8")
    c = est.read_conf(p, "ULR1A")
    assert (c.depth, c.genecall_mode, c.crispr, c.after) == ("called", "gv-meta-c25", True, ("V4",))
    assert c.expect == {"GTDB232A": (3, "planning/measurements/2026-12-11_c94_ulr1a_inputs.md")}
