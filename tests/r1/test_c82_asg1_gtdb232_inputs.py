"""Card C-82 / C-85 (DEC-27, DEC-80 (3), DEC-110, DEC-119 (2), DEC-120): stage the Appler et al. 2026
*Asgardarchaeota* MAGs (`ASG1`) and the GTDB R232 delta (`GTDB232A`, `GTDB232B`) from NCBI `.fna.gz` assemblies.

Independent oracles in this file (fixtures built in `tmp_path` only):
- `contig_uid` and `genome_uid` computed here directly with `blake3`, not with the script's helpers;
- the net-new bases and the `held_by` counts of each stage by a brute-force loop over the fixture's own sequences;
- the stage directories checked by `s2_check_inputs.py` (ingest's own readers) and the confs by `stage_est.py conf`;
- the B-82 splitter (`b82_split_objects.py`) run over a staged directory gives back the same files (the objects are
  already cut at its target), so the template's `SUM=` lines and the split set's are the same lines;
- every test runs with the normal `PATH` and with `PATH=/usr/bin:/bin` (the script calls no external tool).
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.util
import io
import json
import random
import sys
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from blake3 import blake3

pytestmark = pytest.mark.covers("C-82", "C-85")

BSP = Path(__file__).resolve().parents[2] / "scripts" / "stress" / "build_stage_pod"


def _load(name: str, file: str):
    sys.path.insert(0, str(BSP))
    spec = importlib.util.spec_from_file_location(name, BSP / file)
    if spec is None or spec.loader is None:
        raise FileNotFoundError(BSP / file)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def _mod():
    return _load("c82_asg1_gtdb232_inputs", "c82_asg1_gtdb232_inputs.py")


@pytest.fixture(params=["normal-path", "tools-hidden"], autouse=True)
def path_mode(request, monkeypatch):
    if request.param == "tools-hidden":
        monkeypatch.setenv("PATH", "/usr/bin:/bin")
    return request.param


def cuid(seq: str) -> bytes:
    return blake3(seq.encode("ascii").upper()).digest(length=16)


def guid(seqs: list[str]) -> bytes:
    return blake3(b"".join(sorted({cuid(s) for s in seqs}))).digest(length=16)


def _fa(records: list[tuple[str, str]], width: int = 60) -> bytes:
    out = io.StringIO()
    for hdr, s in records:
        out.write(f">{hdr}\n")
        for i in range(0, len(s), width):
            out.write(s[i : i + width] + "\n")
    return gzip.compress(out.getvalue().encode("ascii"), mtime=0)


def _rows(path: Path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


# ---- the fixture world ------------------------------------------------------------------------------------------

RNG = random.Random(82)


def _dna(n: int) -> str:
    return "".join(RNG.choice("ACGT") for _ in range(n))


SEQ = {k: _dna(n) for k, n in (
    ("chr1", 1900), ("pl1", 700),            # GCF_000000001.1: complete genome, chromosome + plasmid
    ("m2a", 1200), ("m2b", 900), ("shared", 800),  # GCA_000000002.1: MAG, three contigs (one shared with 3)
    ("m3a", 600),                            # GCA_000000003.1: Mycoplasma, shares `shared` with 2
    ("h5a", 1000), ("h5b", 500),             # GCA_000000005.1: every contig held by owner stage O9
    ("r6a", 1500), ("p6b", 1100),            # GCA_000000006.1: r6a held by root stage P1, p6b new
    ("n7a", 1300), ("n7b", 1250),            # GCA_000000007.1: all new
)}

GENOMES = {
    # accession: (subcohort, [(header, seq key)])
    "GCF_000000001.1": ("priority", [("NZ_CP000001.1 Testus primus strain A chromosome, complete genome", "chr1"),
                                     ("NZ_CP000002.1 Testus primus strain A plasmid pA, complete sequence", "pl1")]),
    "GCA_000000002.1": ("priority", [("JAAA01000001.1 uncultured archaeon bin_2 contig_1", "m2a"),
                                     ("JAAA01000002.1 uncultured archaeon bin_2 contig_2", "m2b"),
                                     ("JAAA01000003.1 uncultured archaeon bin_2 contig_3", "shared")]),
    "GCA_000000003.1": ("priority", [("JBBB01000001.1 Mycoplasma testis strain X contig_1", "m3a"),
                                     ("JBBB01000002.1 Mycoplasma testis strain X contig_2", "shared")]),
    "GCA_000000004.1": ("priority", [("JCCC01000001.1 uncultured archaeon bin_2 copy contig_1", "m2a"),
                                     ("JCCC01000002.1 uncultured archaeon bin_2 copy contig_2", "m2b"),
                                     ("JCCC01000003.1 uncultured archaeon bin_2 copy contig_3", "shared")]),
    "GCA_000000005.1": ("post", [("CP000005.1 Heldia prima chromosome, complete genome", "h5a"),
                                 ("CP000006.1 Heldia prima plasmid p1, complete sequence", "h5b")]),
    "GCA_000000006.1": ("post", [("CP000007.1 Partia secunda chromosome", "r6a"),
                                 ("CP000008.1 Partia secunda plasmid p2", "p6b")]),
    "GCA_000000007.1": ("post", [("CP000009.1 Novia tertia chromosome 1", "n7a"),
                                 ("CP000010.1 Novia tertia chromosome 2", "n7b")]),
}

LEVEL = {"GCF_000000001.1": "Complete Genome", "GCA_000000002.1": "Contig", "GCA_000000003.1": "Scaffold",
         "GCA_000000004.1": "Contig", "GCA_000000005.1": "Complete Genome", "GCA_000000006.1": "Chromosome",
         "GCA_000000007.1": "Chromosome"}
EXCLUDED = {"GCA_000000002.1": "derived from metagenome", "GCA_000000004.1": "derived from metagenome"}
ORGANISM = {"GCF_000000001.1": "Testus primus", "GCA_000000002.1": "uncultured archaeon",
            "GCA_000000003.1": "Mycoplasma testis", "GCA_000000004.1": "uncultured archaeon",
            "GCA_000000005.1": "Heldia prima", "GCA_000000006.1": "Partia secunda",
            "GCA_000000007.1": "Novia tertia"}

SUMMARY_COLS = ["assembly_accession", "bioproject", "biosample", "wgs_master", "refseq_category", "taxid",
                "species_taxid", "organism_name", "infraspecific_name", "isolate", "version_status", "assembly_level",
                "release_type", "genome_rep", "seq_rel_date", "asm_name", "asm_submitter", "gbrs_paired_asm",
                "paired_asm_comp", "ftp_path", "excluded_from_refseq", "relation_to_type_material"]


def _world(tmp: Path) -> dict:
    inc = tmp / "incoming"
    pri, post = inc / "priority", inc / "post"
    for acc, (sub, recs) in GENOMES.items():
        d = (pri / "05") if sub == "priority" else (post / acc[-3:-2])
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{acc}_genomic.fna.gz").write_bytes(_fa([(h, SEQ[k]) for h, k in recs]))
    (pri / "05" / "SHA256SUMS").write_text("not read by the stage step\n")

    # NCBI assembly summaries (two files, one with a row for an accession the set does not hold)
    summ = tmp / "summaries"
    summ.mkdir()
    for name, accs in (("genbank.txt.gz", [a for a in GENOMES if a.startswith("GCA")] + ["GCA_999999999.1"]),
                       ("refseq.txt.gz", [a for a in GENOMES if a.startswith("GCF")])):
        lines = ["##  See ftp://ftp.ncbi.nlm.nih.gov/genomes/README_assembly_summary.txt",
                 "#" + "\t".join(SUMMARY_COLS)]
        for a in accs:
            row = {c: "na" for c in SUMMARY_COLS}
            row.update(assembly_accession=a, organism_name=ORGANISM.get(a, "x"),
                       assembly_level=LEVEL.get(a, "Contig"), excluded_from_refseq=EXCLUDED.get(a, ""))
            lines.append("\t".join(row[c] for c in SUMMARY_COLS))
        (summ / name).write_bytes(gzip.compress(("\n".join(lines) + "\n").encode(), mtime=0))

    # card C-74's index, reduced to the columns the lookup reads
    idx = tmp / "index"
    idx.mkdir()
    gt = [("GCF_000000001", "GCF_000000001.1", "GCA_000000001", "RS", "d__Bacteria",
           "d__Bacteria;p__Testota;g__Testus;s__Testus primus", "s__Testus primus", True, "GCF_000000001"),
          ("GCA_000000003", "GCA_000000003.1", "GCA_000000003", "GB", "d__Bacteria",
           "d__Bacteria;p__Bacillota;g__Mycoplasmoides;s__Mycoplasmoides testis", "s__Mycoplasmoides testis",
           True, "GCA_000000003")]
    names = ["accession", "accession_versioned", "genbank_accession", "db", "domain", "taxonomy", "species",
             "is_representative", "representative"]
    pq.write_table(pa.table({n: [r[i] for r in gt] for i, n in enumerate(names)}), idx / "gtdb_r232.parquet")
    gl = {"globdb_id": ["GCF_000000001", "GLOB_OTHER_1"], "resource": ["GTDB", "X"], "is_gtdb": [True, False],
          "domain": ["d__Bacteria"] * 2, "phylum": ["p__Testota"] * 2, "species": ["s__Testus primus", "s__y"],
          "taxonomy": ["t", "t"], "original_id": [None, "o"], "cluster_id": [None, None],
          "insdc_accession": ["GCF_000000001", None], "completeness": [99.1, 50.0], "contamination": [0.4, 1.0],
          "genome_size": [2600, 1], "total_contigs": [2, 1]}
    pq.write_table(pa.table(gl), idx / "globdb_r232.parquet")

    # the data root: stage P1 stores r6a (and an unrelated contig)
    root = tmp / "root"
    ci = root / "l0seq" / "contig_index" / "stage=P1"
    ci.mkdir(parents=True)
    held_root = [cuid(SEQ["r6a"]), cuid(_dna(50))]
    pq.write_table(pa.table({"contig_uid": pa.array(held_root, type=pa.binary(16)),
                             "raw_digest": pa.array([b"\0" * 32] * 2, type=pa.binary(32)),
                             "contig_len": pa.array([1500, 50], type=pa.uint64()),
                             "is_default_variant": [True, True]}), ci / "part-0.parquet")

    # a staged earlier stage O9 that holds both contigs of GCA_000000005.1
    o9 = tmp / "s2" / "O9"
    o9.mkdir(parents=True)
    (o9 / "genomes.json").write_text(json.dumps([
        {"contig_uids": [cuid(SEQ["h5a"]).hex(), cuid(SEQ["h5b"]).hex()], "genetic_code": 11, "kind": "prokaryote",
         "circular": [], "assembly_quality": "complete"}]))
    return {"pri": pri, "post": post, "summaries": sorted(summ.iterdir()), "index": idx, "root": root,
            "owners": [("O9", o9)]}


SOURCE = {"source_name": "tower_r26_11_6_ncbi_fna", "source_release": "fixture", "license": "INSDC (public)",
          "redistributable": True, "retrieved_at": "2026-11-28T16:26:37Z"}


def _stage(mod, w: dict, out: Path, stages: list[str], object_bytes: int = 3000, cap_bp: int = 40_000_000_000,
           **kw):
    return mod.stage_cohort(
        inputs=[("priority", w["pri"]), ("post", w["post"])], stages=stages, out_dir=out, inputs_base=out,
        root=w["root"], owners=w["owners"], summaries=w["summaries"], index_dir=w["index"], names=None,
        threads=1, object_bytes=object_bytes, cap_bp=cap_bp, source=SOURCE, **kw)


# ---- unit rules ---------------------------------------------------------------------------------------------------


def test_split_parts_is_balanced_contiguous_and_capped():
    mod = _mod()
    assert mod.split_parts([10, 10, 10, 10], 1, 100) == [0, 0, 0, 0]
    assert mod.split_parts([10, 10, 10, 10], 2, 100) == [0, 0, 1, 1]
    assert mod.split_parts([30, 0, 5, 5, 30], 2, 100) == [0, 0, 0, 1, 1]
    parts = mod.split_parts([7] * 9, 3, 100)
    assert parts == sorted(parts) and set(parts) == {0, 1, 2}
    with pytest.raises(mod.Refused):
        mod.split_parts([60, 60, 60], 2, 100)  # the balanced cut gives 120 + 60: one part over the cap
    with pytest.raises(mod.Refused):
        mod.split_parts([10], 2, 100)  # more parts than genomes


def test_assembly_quality_and_circular_rules():
    mod = _mod()
    assert mod.assembly_quality("Complete Genome", "", None, None) == "complete"
    assert mod.assembly_quality("Chromosome", "", None, None) == "chromosome"
    assert mod.assembly_quality("Scaffold", "", None, None) == "scaffold"
    assert mod.assembly_quality("Contig", "", None, None) == "contig"
    assert mod.assembly_quality("", "", None, None) == "contig"
    assert mod.assembly_quality("Contig", "derived from metagenome", 95.0, 2.0) == "mag_hq"
    assert mod.assembly_quality("Contig", "derived from metagenome; fragmented assembly", 95.0, 6.0) == "mag_mq"
    assert mod.assembly_quality("Scaffold", "derived from metagenome", None, None) == "mag_mq"
    # card C-58's rule: circular only in a Complete Genome assembly whose header says complete genome/sequence
    assert mod.circular_record("X chromosome, complete genome", "Complete Genome")
    assert mod.circular_record("X plasmid pA, complete sequence", "Complete Genome")
    assert not mod.circular_record("X chromosome, complete genome", "Chromosome")
    assert not mod.circular_record("X contig_1, whole genome shotgun sequence", "Complete Genome")


def test_screen_input_takes_the_longest_contigs_and_cuts_them_when_asked():
    mod = _mod()
    a, b, c = b"A" * 400_000, b"C" * 300_000, b"G" * 5_000_000
    # whole contigs, longest first, until 500 kb (card C-92's screen): the 5 Mb chromosome alone
    assert mod.screen_input([a, b, c]) == [c]
    assert mod.screen_input([a]) == [a]
    # cut: the same order, at most 500 kb in all (a complete genome's chromosome is read to its first 500 kb)
    assert mod.screen_input([a, b, c], cut=True) == [c[:500_000]]
    assert mod.screen_input([a, b], cut=True) == [a, b[:100_000]]
    assert mod.screen_input([a], cut=True) == [a]


def test_code_25_needs_a_lineage_that_uses_it():
    mod = _mod()
    r25 = {"genetic_code": 25, "reason": "uga_recoded_code25", "tested_alt": True}
    # an isolate of a lineage that never reads UGA as Gly keeps code 11 (the screen's call recorded beside it)
    g = mod.guard_code(r25, "Escherichia coli NZ_CP1 Escherichia coli strain K chromosome, complete genome")
    assert g["genetic_code"] == 11 and g["reason"] == "uga_recoded_code25_without_lineage_kept_11"
    assert r25["genetic_code"] == 25  # the screen's own result is not changed
    # a Gracilibacteria / Patescibacteria genome keeps its code 25; code 4 and code 11 calls pass as they are
    tax = "d__Bacteria;p__Patescibacteriota;c__Gracilibacteria;o__;f__;g__;s__"
    assert mod.guard_code(r25, f"uncultured bacterium x {tax}")["genetic_code"] == 25
    r4 = {"genetic_code": 4, "reason": "uga_recoded_code4", "tested_alt": True}
    assert mod.guard_code(r4, "Malacoplasma muris")["genetic_code"] == 4
    r11 = {"genetic_code": 11, "reason": "high_cd11_fast_pass", "tested_alt": False}
    assert mod.guard_code(r11, "Escherichia coli") == r11


def test_read_summaries_keeps_only_the_wanted_rows(tmp_path):
    mod = _mod()
    w = _world(tmp_path)
    got = mod.read_summaries(w["summaries"], {"GCA_000000002.1", "GCF_000000001.1", "GCA_404404404.1"})
    assert sorted(got) == ["GCA_000000002.1", "GCF_000000001.1"]
    assert got["GCA_000000002.1"]["assembly_level"] == "Contig"
    assert got["GCA_000000002.1"]["excluded_from_refseq"] == "derived from metagenome"
    assert got["GCF_000000001.1"]["organism_name"] == "Testus primus"


# ---- the stage step -----------------------------------------------------------------------------------------------


def _object_records(stage_dir: Path) -> list[tuple[str, bytes, int]]:
    out = []
    objs = json.loads((stage_dir / "objects.json").read_text())
    for o in objs:
        p = stage_dir / Path(o["path"]).name
        text = gzip.decompress(p.read_bytes()).decode()
        for chunk in text.split(">")[1:]:
            hdr, _, body = chunk.partition("\n")
            seq = body.replace("\n", "")
            out.append((hdr, cuid(seq), len(seq)))
    return out


def test_two_part_stage_against_brute_force_and_ingests_readers(tmp_path, capsys):
    mod = _mod()
    w = _world(tmp_path)
    out = tmp_path / "out"
    rep = _stage(mod, w, out, ["GTDB232A", "GTDB232B"])

    # brute force: genomes in (subcohort, accession) order; 4 repeats 2 (DEC-27); 5 is wholly held by O9 and left out
    order = sorted(a for a in GENOMES if GENOMES[a][0] == "priority") + \
        sorted(a for a in GENOMES if GENOMES[a][0] == "post")
    held_root = {cuid(SEQ["r6a"]): "P1"}
    held_o9 = {cuid(SEQ["h5a"]): "O9", cuid(SEQ["h5b"]): "O9"}
    owners = {**held_root, **held_o9}
    kept = [a for a in order if a != "GCA_000000005.1" and a != "GCA_000000004.1"]
    seen, marginal = set(), {}
    for a in kept:
        n = 0
        for _, k in GENOMES[a][1]:
            u = cuid(SEQ[k])
            if u not in owners and u not in seen:
                n += len(SEQ[k])
            seen.add(u)
        marginal[a] = n
    total_new = sum(marginal.values())
    assert rep["total_new_bp"] == total_new

    a_genomes = json.loads((out / "GTDB232A" / "genomes.json").read_text())
    b_genomes = json.loads((out / "GTDB232B" / "genomes.json").read_text())
    got_guids = {blake3(b"".join(sorted(bytes.fromhex(u) for u in g["contig_uids"]))).digest(length=16)
                 for g in a_genomes + b_genomes}
    assert got_guids == {guid([SEQ[k] for _, k in GENOMES[a][1]]) for a in kept}

    # contiguous parts, each part's net new by brute force, every number in the report
    earlier: set[bytes] = set()
    for st, gs in (("GTDB232A", a_genomes), ("GTDB232B", b_genomes)):
        uids = {bytes.fromhex(u) for g in gs for u in g["contig_uids"]}
        lens = {cuid(s): len(s) for s in SEQ.values()}
        new = sum(lens[u] for u in uids if u not in owners and u not in earlier)
        held = {}
        for u in uids:
            if u in owners:
                held[owners[u]] = held.get(owners[u], 0) + 1
            elif u in earlier:
                held["GTDB232A"] = held.get("GTDB232A", 0) + 1
        r = rep["stages"][st]
        assert r["new_bp"] == new
        assert r["held_by"] == dict(sorted(held.items()))
        assert r["genomes"] == len(gs)
        earlier |= uids
        # each contig once per stage, every genome contig in some object, objects at most the target
        recs = _object_records(out / st)
        assert len({u for _, u, _ in recs}) == len(recs) == len(uids)
        for o in json.loads((out / st / "objects.json").read_text()):
            assert o["redistributable"] is True and o["license"] == "INSDC (public)"
            p = out / st / Path(o["path"]).name
            raw = gzip.decompress(p.read_bytes())
            assert len(raw) <= 3000 or raw.count(b">") == 1
        # ingest's readers accept the directory (DEC-27 shared contig with one code, circular flags, kinds)
        s2 = _load("s2_check_inputs", "s2_check_inputs.py")
        rc = s2.main([st, str(out / st / "genomes.json"), str(out / st / "objects.json")])
        printed = json.loads(capsys.readouterr().out)
        assert rc == 0, printed["problems"]
        assert printed["kinds"] == ["prokaryote"]
    assert rep["stages"]["GTDB232A"]["new_bp"] + rep["stages"]["GTDB232B"]["new_bp"] == total_new
    # the balanced cut at half the new bases (4,875 of 9,750), by accession: GCA_..2 (2,900), GCA_..3 (600) and
    # GCF_..1 (2,600; it starts at 3,500 < 4,875) | GCA_..6 (1,100 new), GCA_..7 (2,550)
    assert [marginal[a] for a in kept] == [2900, 600, 2600, 1100, 2550]
    assert (rep["stages"]["GTDB232A"]["new_bp"], rep["stages"]["GTDB232B"]["new_bp"]) == (6100, 3650)

    # left out, repeated, circular, codes (DEC-27: 3 shares a contig with the larger 2 and takes its code)
    left = _rows(out / "GTDB232A" / "left_out.tsv")
    assert [(r["genome"], r["reason"]) for r in left] == [("GCA_000000005.1", "all_contigs_held_by:O9")]
    rep_rows = _rows(out / "GTDB232A" / "repeated_records.tsv")
    assert [(r["genome"], r["first_genome"]) for r in rep_rows] == [("GCA_000000004.1", "GCA_000000002.1")]
    all_g = {blake3(b"".join(sorted(bytes.fromhex(u) for u in g["contig_uids"]))).digest(length=16): g
             for g in a_genomes + b_genomes}
    g1 = all_g[guid([SEQ["chr1"], SEQ["pl1"]])]
    assert sorted(g1["circular"]) == sorted([cuid(SEQ["chr1"]).hex(), cuid(SEQ["pl1"]).hex()])
    assert g1["assembly_quality"] == "complete"
    g2 = all_g[guid([SEQ["m2a"], SEQ["m2b"], SEQ["shared"]])]
    g3 = all_g[guid([SEQ["m3a"], SEQ["shared"]])]
    assert g2["assembly_quality"] == "mag_mq" and g2["circular"] == []
    assert g3["genetic_code"] == g2["genetic_code"] == 11
    codes = {r["genome"]: r for r in _rows(out / "GTDB232A" / "genetic_codes.tsv")}
    assert codes["GCA_000000003.1"]["screened_code"] == "4"  # Mycoplasma by its name, < 5 kb
    assert codes["GCA_000000003.1"]["genetic_code"] == "11"  # resolved with GCA_000000002.1 (DEC-27)
    assert all(g["genetic_code"] == 11 and g["kind"] == "prokaryote" for g in a_genomes + b_genomes)

    # r232 status from the index (recorded, nothing removed for it)
    st_rows = {r["genome"]: r for st in ("GTDB232A", "GTDB232B") for r in _rows(out / st / "r232_status.tsv")}
    assert st_rows["GCF_000000001.1"]["r232_status"] == "in_both_gtdb_and_globdb_r232"
    assert st_rows["GCF_000000001.1"]["completeness"] == "99.1"
    assert st_rows["GCA_000000003.1"]["r232_status"] == "in_gtdb_r232_only"
    assert st_rows["GCA_000000007.1"]["r232_status"] == "not_in_r232"
    assert "GCA_000000005.1" not in st_rows


def test_one_stage_names_conf_and_b82_split_is_the_same_set(tmp_path, capsys):
    mod = _mod()
    w = _world(tmp_path)
    out = tmp_path / "out"
    rep = _stage(mod, w, out, ["ASG1"], object_bytes=2500)
    st = out / "ASG1"
    files = ["genomes.json", "objects.json"] + [Path(o["path"]).name
                                                for o in json.loads((st / "objects.json").read_text())]
    assert len(files) >= 4  # cut into several objects at 2,500 bytes of FASTA
    sums = [f"SUM={_sha(st / f)} {f}" for f in files]
    assert rep["stages"]["ASG1"]["sum_lines"] == sums
    # SHA256SUMS lists every file of the directory but itself
    listed = dict(reversed(ln.split("  ", 1)) for ln in (st / "SHA256SUMS").read_text().splitlines())
    assert sorted(listed) == sorted(p.name for p in st.iterdir() if p.name != "SHA256SUMS")
    assert all(_sha(st / n) == h for n, h in listed.items())

    b82 = _load("b82_split_objects", "b82_split_objects.py")
    lines, _summary = b82.split_dir(st, tmp_path / "split", 2500)
    assert lines == sums

    est = _load("stage_est", "stage_est.py")
    note = "planning/measurements/2026-12-11_c82_asg1_gtdb232_inputs.md"
    text = mod.render_conf("ASG1", rep["stages"]["ASG1"], note=note, after="LR4WWC",
                           inputs_base="/tmp/if2453/s2/inputs", comment=["Stage ASG1: fixture."])
    conf = tmp_path / "ASG1.conf"
    conf.write_text(text)
    c = est.read_conf(conf, "ASG1")
    assert [f"SUM={h} {n}" for h, n in c.sums] == sums
    assert c.depth == "annotated" and c.library == ("pfam", "38.2", "gathering") and c.crispr
    assert c.after == ("LR4WWC",)
    assert {s: n for s, (n, _) in c.expect.items()} == rep["stages"]["ASG1"]["held_by"]
    assert str(c.inputs) == "/tmp/if2453/s2/inputs/ASG1"


def test_called_depth_above_one_and_a_half_gbp_and_the_cap(tmp_path):
    mod = _mod()
    st = {"new_bp": 1_500_000_001, "held_by": {}, "sum_lines": ["SUM=" + "a" * 64 + " genomes.json",
                                                                "SUM=" + "b" * 64 + " objects.json"]}
    text = mod.render_conf("GTDB232A", st, note="planning/measurements/x.md", after="ASG1",
                           inputs_base="/tmp/if2453/s2/inputs", comment=["x"])
    assert "DEPTH=called" in text and "LIBRARY=" not in text and "CRISPR=yes" in text
    w = _world(tmp_path)
    with pytest.raises(mod.Refused):
        _stage(mod, w, tmp_path / "out", ["GTDB232A", "GTDB232B"], cap_bp=1000)


def test_the_same_inputs_give_the_same_bytes(tmp_path):
    mod = _mod()
    w = _world(tmp_path)
    _stage(mod, w, tmp_path / "a", ["GTDB232A", "GTDB232B"])
    _stage(mod, w, tmp_path / "b", ["GTDB232A", "GTDB232B"], screen_cut=True)  # no genome over 500 kb: no change
    for st in ("GTDB232A", "GTDB232B"):
        a = {p.name: p.read_bytes() for p in (tmp_path / "a" / st).iterdir() if p.name != "objects.json"}
        b = {p.name: p.read_bytes() for p in (tmp_path / "b" / st).iterdir() if p.name != "objects.json"}
        assert a.keys() == b.keys()
        for k in a:
            if k in ("SHA256SUMS", "stage_report.json"):
                continue  # they name the objects.json, whose paths name the output directory
            assert a[k] == b[k], k


def test_refuses_an_output_that_exists_and_an_input_without_assemblies(tmp_path):
    mod = _mod()
    w = _world(tmp_path)
    (tmp_path / "out" / "ASG1").mkdir(parents=True)
    with pytest.raises(mod.Refused):
        _stage(mod, w, tmp_path / "out", ["ASG1"])
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(mod.Refused):
        mod.stage_cohort(inputs=[("x", empty)], stages=["ASG1"], out_dir=tmp_path / "o2", inputs_base=tmp_path,
                         root=None, owners=[], summaries=[], index_dir=w["index"], names=None, threads=1,
                         object_bytes=3000, cap_bp=10**12, source=SOURCE)
