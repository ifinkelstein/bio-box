"""Ring R1 tests for card C-100: the `JGI_LR532` long-read metagenome assemblies (`jgi_portal_authenticated_r26_12`,
172 JGI Data Portal zips) staged as `JLR1A`, `JLR1B`, ... of at most 40 Gbp new each: every contig of >= 5 kb a
one-contig `kind=prokaryote` genome (DEC-60 (1)), gene calls `GENECALL_MODE=gv-meta` (DEC-71 (1)), genetic code
screened over 11, 4, 15 and 25, `redistributable: false` (DEC-80 (3)), exact `contig_uid` dedup against earlier
stages (card C-92's bounded DuckDB join).

Oracles are independent of the code under test: `contig_uid` by `blake3` directly, lengths and bases by sums over the
constructed records, planted genetic codes in constructed coding sequences, and the tree's own `s2_check_inputs.py`
and `stage_est.py`. Every test runs with the normal `PATH` and with tools hidden (`PATH=/usr/bin:/bin`)."""
from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.util
import io
import json
import random
import subprocess
import sys
import zipfile
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from blake3 import blake3

pytestmark = pytest.mark.covers("C-100")  # ring R1 by directory (tests/conftest.py)

REPO = Path(__file__).resolve().parents[2]
BSP = REPO / "scripts" / "stress" / "build_stage_pod"
STAGES = BSP / "stages" / "templates"
SPLIT_SUMS = "planning/measurements/2026-12-08_b82_split_sums.tsv"

SENSE = [
    "GCT", "GCC", "GCA", "CGT", "CGC", "AAT", "AAC", "GAT", "GAC", "TGT",
    "CAA", "CAG", "GAA", "GAG", "GGT", "GGC", "GGA", "CAT", "CAC", "ATT",
    "ATC", "CTT", "CTC", "TTA", "TTG", "AAA", "AAG", "TTT", "TTC", "CCT",
    "CCC", "CCA", "TCT", "TCC", "TCA", "ACT", "ACC", "ACA", "TAT", "TAC",
    "GTT", "GTC", "GTA", "GTG",
]


@pytest.fixture(params=["normal-path", "tools-hidden"], autouse=True)
def path_mode(request, monkeypatch):
    if request.param == "tools-hidden":
        monkeypatch.setenv("PATH", "/usr/bin:/bin")
    return request.param


def _load(name: str, file: str):
    sys.path.insert(0, str(BSP))
    spec = importlib.util.spec_from_file_location(name, BSP / file)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def _mod():
    return _load("c100_jgi_lr532_inputs", "c100_jgi_lr532_inputs.py")


def cuid(seq: bytes) -> str:
    return blake3(seq.upper()).digest(length=16).hex()


def _seq(rng: random.Random, n: int) -> bytes:
    return bytes(rng.choice(b"ACGT") for _ in range(n))


def coding(seed: int, *, n_genes: int = 24, codons: int = 300, tga_every: int = 0, tgg_every: int = 80,
           tag_every: int = 0, stop: str = "TAA") -> bytes:
    """Constructed coding DNA with planted internal TGA (codes 4/25) or TAG (code 15) codons."""
    rng = random.Random(seed)
    parts = ["GCTAGCGATCGATCGCTAAAGGAGGTGATCCAAT"]
    for g in range(n_genes):
        gene = ["ATG"]
        for c in range(1, codons):
            if tag_every and c % tag_every == 0:
                gene.append("TAG")
            elif tga_every and c % tga_every == 0:
                gene.append("TGA")
            elif tgg_every and c % tgg_every == 0:
                gene.append("TGG")
            else:
                gene.append(rng.choice(SENSE))
        gene.append(stop)
        parts.append("".join(gene))
        parts.append("CCGGTTAGCTAACCGATTCGATCG" if g + 1 == n_genes else "AATTCCGGAATTCCGGAATTAAAGGAGGTGATCC")
    return "".join(parts).encode()


def _fasta(records: list[tuple[str, bytes]], width: int = 60) -> bytes:
    out = io.BytesIO()
    for h, s in records:
        out.write(b">" + h.encode() + b"\n")
        for i in range(0, len(s), width):
            out.write(s[i : i + width] + b"\n")
    return out.getvalue()


def _jgi_zip(path: Path, short: str, name: str, member: str, payload: bytes, *, md5: str | None = None,
             gz: bool = False, publications: bool = False) -> None:
    """A JGI Data Portal download zip: the manifest, sometimes a publications table, one FASTA member."""
    data = gzip.compress(payload, mtime=0) if gz else payload
    md5 = md5 if md5 is not None else hashlib.md5(data).hexdigest()
    man = io.StringIO()
    w = csv.writer(man, quoting=csv.QUOTE_ALL, lineterminator="\n")
    w.writerow(["filename", "file_id", "JGI Grouping ID", "directory/path", "Short Organism Name",
                "Genome/Metagenome Name", "md5 checksum", "file size"])
    w.writerow([member, "x", "IMG_AP-1", f"{short}/QC_and_Genome_Assembly", short, name, md5, str(len(data))])
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as z:
        if publications:
            z.writestr("Download_1_Publications.csv", "Organism ID,Dataset Name,Authors,Title\nIMG_AP-1,x,y,z\n")
        z.writestr("Download_1_File_Manifest.csv", man.getvalue())
        z.writestr(f"{short}/QC_and_Genome_Assembly/{member}", data)


def _sha256sums(src: Path) -> None:
    lines = [f"{hashlib.sha256(p.read_bytes()).hexdigest()}  zips/{p.name}\n"
             for p in sorted((src / "zips").glob("*.zip"))]
    (src / "SHA256SUMS").write_text("".join(lines), encoding="utf-8")


def _batch(path: Path, rows: list[dict]) -> None:
    cols = ["lr_rank", "accession", "source", "access", "platform_class", "is_hifi", "habitat", "habitat_priority",
            "est_bp", "gz_bytes", "read_bp", "biosample", "study", "runs", "center_name", "scientific_name",
            "ecosystem", "ftp_url", "md5"]
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: "" for c in cols} | {"source": "img_m", "access": "jgi_login"} | r)


def _dups(path: Path, rows: list[dict]) -> None:
    cols = ["lr_rank", "accession", "source", "access", "platform_class", "biosample", "runs", "winner_accession",
            "winner_source"]
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: "" for c in cols} | r)


# ----------------------------------------------------------------------------------------------------------------
# 1. Zip members, the manifest, the assembly's technology, SHA256SUMS
# ----------------------------------------------------------------------------------------------------------------


def test_c100_zip_meta_reads_manifest_member_and_tech(tmp_path):
    m = _mod()
    fa = _fasta([("c1", b"ACGT" * 2000)])
    _jgi_zip(tmp_path / "3300000001_jgi_assembly.zip", "LakePB", "Lake sediment, PacBio HiFi metagenome",
             "assembly.contigs.fa", fa, publications=True)
    _jgi_zip(tmp_path / "3300000002_jgi_assembly.zip", "812metIlAssembly",
             "Permafrost microbial communities - 812S3M metaG (Illumina Assembly)", "121299.assembled.fna", fa)
    _jgi_zip(tmp_path / "3300000003_jgi_assembly.zip", "Soil3", "Grassland soil microbial communities - 3",
             "1003787.scaffolds.fasta.gz", fa, gz=True)
    a = m.zip_meta(tmp_path / "3300000001_jgi_assembly.zip")
    assert a["oid"] == "3300000001" and a["member"].endswith("/assembly.contigs.fa")
    assert a["md5"] == hashlib.md5(fa).hexdigest() and a["member_bytes"] == len(fa) and a["gz"] is False
    assert a["name"] == "Lake sediment, PacBio HiFi metagenome" and a["short_name"] == "LakePB"
    assert a["other_members"] == ["Download_1_Publications.csv"]
    assert m.assembly_tech(a["name"], a["member"], "") == "long_read"
    b = m.zip_meta(tmp_path / "3300000002_jgi_assembly.zip")
    assert m.assembly_tech(b["name"], b["member"], "hybrid_pacbio") == "short_read"
    assert m.assembly_tech("x", "812metIlAssembly/IMG_Data/1.fna", "pacbio") == "short_read"
    c = m.zip_meta(tmp_path / "3300000003_jgi_assembly.zip")
    assert c["gz"] is True
    assert m.assembly_tech(c["name"], c["member"], "hybrid_pacbio") == "unstated"
    assert m.assembly_tech(c["name"], c["member"], "pacbio") == "long_read"
    assert m.assembly_tech(c["name"], c["member"], "ont") == "long_read"
    # two FASTA members, or none, or no manifest: refused
    with zipfile.ZipFile(tmp_path / "3300000004_jgi_assembly.zip", "w") as z:
        z.writestr("Download_1_File_Manifest.csv", "x\n")
        z.writestr("a/contigs.fa", fa)
        z.writestr("a/scaffolds.fa", fa)
    with pytest.raises(m.Refused, match="FASTA member"):
        m.zip_meta(tmp_path / "3300000004_jgi_assembly.zip")
    with zipfile.ZipFile(tmp_path / "3300000005_jgi_assembly.zip", "w") as z:
        z.writestr("a/contigs.fa", fa)
    with pytest.raises(m.Refused, match="manifest"):
        m.zip_meta(tmp_path / "3300000005_jgi_assembly.zip")


def test_c100_verify_sha256sums(tmp_path):
    m = _mod()
    (tmp_path / "zips").mkdir()
    for i in (1, 2):
        _jgi_zip(tmp_path / "zips" / f"330000000{i}_jgi_assembly.zip", "s", "n", "a.fa",
                 _fasta([("c", b"ACGT" * (10 + i))]))
    _sha256sums(tmp_path)
    assert m.verify_sha256sums(tmp_path) == {"files": 2, "ok": 2, "bad": [], "missing": []}
    with open(tmp_path / "zips" / "3300000002_jgi_assembly.zip", "ab") as fh:
        fh.write(b"\0")
    (tmp_path / "zips" / "3300000001_jgi_assembly.zip").unlink()
    rep = m.verify_sha256sums(tmp_path)
    assert rep["ok"] == 0
    assert rep["bad"] == ["zips/3300000002_jgi_assembly.zip"]
    assert rep["missing"] == ["zips/3300000001_jgi_assembly.zip"]


# ----------------------------------------------------------------------------------------------------------------
# 2. The genetic-code screen: 11, 4, 15 and 25 recovered from planted codes
# ----------------------------------------------------------------------------------------------------------------


def test_c100_code_screen_recovers_planted_11_4_15_25():
    m = _mod()
    g11 = coding(101, tga_every=0, tgg_every=80)
    g4 = coding(102, tga_every=65, tgg_every=0)  # internal TGA = Trp, no TGG (code 4)
    g25 = coding(103, n_genes=28, codons=320, tga_every=16, tgg_every=90)  # frequent TGA = Gly beside TGG (code 25)
    g15 = coding(104, tag_every=15, tgg_every=80, stop="TAA")  # internal TAG = Gln (code 15)
    got = {k: m.screen_contig_code(s, max_bp=200_000) for k, s in
           (("g11", g11), ("g4", g4), ("g25", g25), ("g15", g15))}
    assert {k: v["genetic_code"] for k, v in got.items()} == {"g11": 11, "g4": 4, "g25": 25, "g15": 15}
    assert got["g11"]["reason"] == "code11_fast_pass"
    assert all(v["reason"].startswith("gv_meta_") for k, v in got.items() if k != "g11")
    # a contig with no gene the screen can read keeps code 11
    assert m.screen_contig_code(b"N" * 30_000, max_bp=200_000)["genetic_code"] == 11


# ----------------------------------------------------------------------------------------------------------------
# 3. Census (INSDC from the C-56 crosswalk manifests), screen, stage: dedup, split, checks, determinism
# ----------------------------------------------------------------------------------------------------------------


def _world(tmp_path: Path):
    rng = random.Random(100)
    s = {
        "big": _seq(rng, 12_000),
        "short": _seq(rng, 900),
        "edge_in": _seq(rng, 5_000),  # exactly 5 kb: kept
        "edge_out": _seq(rng, 4_999),  # one under: left out
        "shared": _seq(rng, 6_000),  # in two assemblies: written once (DEC-27)
        "held_lr3": _seq(rng, 7_000),  # held by an r26.12.2 stage (genomes.json)
        "held_lr1": _seq(rng, 8_000),  # held by a root stage (contig_index)
        "later": _seq(rng, 6_500),  # in a later stage (LR4WWA, plan A'): recorded, not held
        "bad": _seq(rng, 3_000) + b"X" + _seq(rng, 3_000),
        "g15": coding(104, tag_every=15, tgg_every=80, stop="TAA"),
        "g11": coding(101, tga_every=0, tgg_every=80),
        "n2": _seq(rng, 9_000),
        "n3": _seq(rng, 15_000),
        "n4": _seq(rng, 7_500),
    }
    src = tmp_path / "JGI_LR532"
    (src / "zips").mkdir(parents=True)
    _jgi_zip(src / "zips" / "3300000101_jgi_assembly.zip", "LakePB", "Lake sediment, PacBio HiFi metagenome",
             "assembly.contigs.fa",
             _fasta([("ctg_1", s["big"]), ("ctg_2", s["short"]), ("ctg_3", s["shared"]), ("ctg_4", s["held_lr3"]),
                     ("ctg_5", s["held_lr1"]), ("ctg_6", s["later"]), ("ctg_7", s["bad"]), ("ctg_8", s["edge_in"]),
                     ("ctg_9", s["edge_out"]), ("ctg_10", s["g15"])]), publications=True)
    _jgi_zip(src / "zips" / "3300000102_jgi_assembly.zip", "812metIlAssembly",
             "Permafrost microbial communities - 812S3M metaG (Illumina Assembly)", "121299.assembled.fna",
             _fasta([("Ga01_1", s["shared"].lower()), ("Ga01_2", s["n2"])]))
    _jgi_zip(src / "zips" / "3300000103_jgi_assembly.zip", "Soil3", "Grassland soil microbial communities - 3",
             "1003787.scaffolds.fasta", _fasta([("scaffold_1", s["n3"]), ("scaffold_2", s["g11"])]))
    _jgi_zip(src / "zips" / "3300000104_jgi_assembly.zip", "WWONT", "Wastewater sludge, Nanopore metagenome",
             "assembly.fasta.gz", _fasta([("c1", s["n4"])]), gz=True)
    _sha256sums(src)
    batch = tmp_path / "LR_jgi_batch.tsv"
    _batch(batch, [
        {"accession": "3300000101", "platform_class": "pacbio", "habitat": "freshwater_aquatic",
         "biosample": "SAMN00000001", "runs": "SRR0000001", "est_bp": "60000"},
        {"accession": "3300000102", "platform_class": "hybrid_pacbio", "habitat": "soil_terrestrial",
         "biosample": "SAMN00000002", "runs": "", "est_bp": "15000"},
        {"accession": "3300000103", "platform_class": "hybrid_pacbio", "habitat": "soil_terrestrial",
         "biosample": "", "runs": "", "est_bp": "40000"},
        {"accession": "3300000999", "platform_class": "ont", "habitat": "x", "biosample": "SAMN9", "runs": "SRR9"},
    ])
    dups = tmp_path / "inventory_duplicates.tsv"
    _dups(dups, [
        {"accession": "3300000555", "source": "img_m", "winner_accession": "ERZ1", "winner_source": "ena_analysis"},
        {"accession": "3300000104", "source": "img_m", "winner_accession": "GCA_1", "winner_source": "ncbi_wgs"},
    ])
    # earlier stages: an r26.12.2 stage by genomes.json, a root stage by its contig_index, a later stage
    lr3 = tmp_path / "inputs" / "LR3A"
    lr3.mkdir(parents=True)
    (lr3 / "genomes.json").write_text(json.dumps([{"contig_uids": [cuid(s["held_lr3"])], "genetic_code": 11,
                                                   "kind": "prokaryote", "circular": [],
                                                   "assembly_quality": "contig"}]), encoding="utf-8")
    later = tmp_path / "inputs" / "LR4WWA"
    later.mkdir(parents=True)
    (later / "genomes.json").write_text(json.dumps([{"contig_uids": [cuid(s["later"])], "genetic_code": 11,
                                                     "kind": "prokaryote", "circular": [],
                                                     "assembly_quality": "contig"}]), encoding="utf-8")
    root = tmp_path / "root"
    for st, seqs in (("S1", [s["n3"][:5000]]), ("LR1", [s["held_lr1"]])):
        d = root / "l0seq" / "contig_index" / f"stage={st}"
        d.mkdir(parents=True)
        pq.write_table(pa.table({"contig_uid": pa.array([bytes.fromhex(cuid(x)) for x in seqs],
                                                        type=pa.binary(16))}), d / "part-0.parquet")
    return src, batch, dups, root, {"LR3A": lr3}, {"LR4WWA": later}, s


def _files_sha(d: Path) -> dict[str, str]:
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(d.iterdir()) if p.is_file()}


def _records(d: Path) -> list[tuple[str, bytes]]:
    out: list[tuple[str, bytes]] = []
    for o in json.loads((d / "objects.json").read_text(encoding="utf-8")):
        hdr, parts = None, []
        for line in gzip.open(o["path"], "rb"):
            line = line.rstrip(b"\n")
            if line.startswith(b">"):
                if hdr is not None:
                    out.append((hdr, b"".join(parts)))
                hdr, parts = line[1:].decode(), []
            else:
                parts.append(line)
        if hdr is not None:
            out.append((hdr, b"".join(parts)))
    return out


def _tsv(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_c100_census_screen_stage_split_dedup_checks_and_determinism(tmp_path):
    m = _mod()
    src, batch, dups, root, owners, later, s = _world(tmp_path)
    zips = sorted((src / "zips").glob("*.zip"))

    new = {  # oracle: bases each assembly brings that no earlier stage and no earlier assembly holds
        "3300000101": sum(len(s[k]) for k in ("big", "shared", "later", "edge_in", "g15")),
        "3300000104": len(s["n4"]),
        "3300000103": len(s["n3"]) + len(s["g11"]),
        "3300000102": len(s["n2"]),
    }
    cap = new["3300000101"] + new["3300000104"]  # A: the two long-read assemblies; B: the rest
    reps, cens = [], []
    for k, (order, workers) in enumerate(((zips, 1), (list(reversed(zips)), 2))):
        work = tmp_path / f"work{k}"
        cens.append(m.census(order, work, workers=workers, batch_tsv=batch, dups_tsv=dups))
        m.screen(work, workers=workers, min_bp=20_000, max_bp=200_000)
        reps.append(m.stage(work, tmp_path / f"out{k}", prefix="JLR1", max_new_bp=cap, part_fasta_bytes=20_000,
                            root=root, root_stages=["S1", "LR1"], owner_inputs=owners, later_inputs=later,
                            threads=1, memory_limit="1GB", workers=workers))

    # census: counts by assembly from the constructed records (bases at >= 5 kb before any dedup)
    c = cens[0]
    assert c == cens[1]
    assert c["assemblies"] == 4 and c["records"] == 15
    ge5 = [k for k in ("big", "shared", "held_lr3", "held_lr1", "later", "edge_in", "g15")]
    assert c["by_oid"]["3300000101"]["kept_records"] == len(ge5)
    assert c["by_oid"]["3300000101"]["kept_bp"] == sum(len(s[k]) for k in ge5)
    assert c["by_oid"]["3300000101"]["below_records"] == 2
    assert c["by_oid"]["3300000101"]["below_bp"] == len(s["short"]) + len(s["edge_out"])
    assert c["by_oid"]["3300000101"]["non_iupac_records"] == 1
    assert c["by_oid"]["3300000101"]["ge100kb_records"] == 0
    assert c["kept_bp"] == sum(c["by_oid"][o]["kept_bp"] for o in c["by_oid"])
    assert c["bp"] == sum(len(x) for k, x in s.items()) + len(s["shared"])  # shared is in two assemblies
    assert c["by_tech"] == {"long_read": 2, "short_read": 1, "unstated": 1}
    # INSDC, as the C-56 crosswalk manifests can tell it
    ins = c["insdc"]
    assert ins["in_batch"] == 3 and ins["not_in_batch"] == ["3300000104"]
    assert ins["biosample_insdc"] == 2 and ins["reads_insdc"] == 1
    assert ins["assembly_insdc_by_crosswalk"] == ["3300000104"]

    # determinism over input order and workers
    for st in ("JLR1A", "JLR1B"):
        fa, fb = _files_sha(tmp_path / "out0" / st), _files_sha(tmp_path / "out1" / st)
        for n in ("objects.json", "SHA256SUMS", "stage_report.json"):  # these hold the output directory's path
            fa.pop(n), fb.pop(n)
        assert fa == fb, st
    assert [r["stage"] for r in reps[0]["stages"]] == ["JLR1A", "JLR1B"]
    strip = lambda r: {k: v for k, v in r.items() if k not in ("sum_lines", "out_dir")}  # noqa: E731
    assert [strip(r) for r in reps[0]["stages"]] == [strip(r) for r in reps[1]["stages"]]

    a, b = reps[0]["stages"]
    out = tmp_path / "out0"
    # the split: whole assemblies, long-read first, then the hybrid with no stated technology, then short-read
    assert a["assemblies"] == ["3300000101", "3300000104"] and b["assemblies"] == ["3300000103", "3300000102"]
    assert a["net_new_bp"] == cap and b["net_new_bp"] == new["3300000103"] + new["3300000102"]
    assert a["net_new_bp"] <= cap and reps[0]["net_new_bp"] == sum(new.values())
    # held contigs stay staged and are counted held; the later stage's contig is recorded, not held
    assert a["held_by"] == {"LR1": 1, "LR3A": 1}
    assert a["held_bases"] == {"LR1": len(s["held_lr1"]), "LR3A": len(s["held_lr3"])}
    assert a["later_also_in"] == {"LR4WWA": 1} and b["held_by"] == {}
    assert reps[0]["owner_stages_compared"] == ["S1", "LR1", "LR3A"]
    shared = _tsv(out / "JLR1A" / "shared_records.tsv")
    assert {(r["contig_uid"], r["owner_stage"]) for r in shared} == {(cuid(s["held_lr1"]), "LR1"),
                                                                       (cuid(s["held_lr3"]), "LR3A")}

    # genomes: one contig each, prokaryote, linear, codes from the screen (gv-meta gene calls)
    ga = json.loads((out / "JLR1A" / "genomes.json").read_text(encoding="utf-8"))
    gb = json.loads((out / "JLR1B" / "genomes.json").read_text(encoding="utf-8"))
    for g in ga + gb:
        assert g["kind"] == "prokaryote" and len(g["contig_uids"]) == 1 and g["circular"] == []
        assert g["assembly_quality"] == "contig"
    code = {g["contig_uids"][0]: g["genetic_code"] for g in ga + gb}
    assert code[cuid(s["g15"])] == 15 and code[cuid(s["g11"])] == 11 and code[cuid(s["big"])] == 11
    want_a = {cuid(s[k]) for k in ("big", "shared", "held_lr3", "held_lr1", "later", "edge_in", "g15", "n4")}
    want_b = {cuid(s[k]) for k in ("n3", "g11", "n2")}
    assert {g["contig_uids"][0] for g in ga} == want_a and {g["contig_uids"][0] for g in gb} == want_b
    assert a["genomes_by_code"] == {"11": 7, "15": 1}

    # the shared contig is written once, in its first assembly; the repeat is recorded where it was read
    rep_b = _tsv(out / "JLR1B" / "repeated_records.tsv")
    assert [(r["record"], r["contig_uid"], r["first_oid"]) for r in rep_b] == [
        ("3300000102:Ga01_1", cuid(s["shared"]), "3300000101")]

    # left out: under 5 kb with counts and bases; the non-IUPAC record
    left = {(r["oid"], r["reason"]): r for r in _tsv(out / "JLR1A" / "left_out.tsv")}
    assert left[("3300000101", "below_5kb")]["records"] == "2"
    assert left[("3300000101", "below_5kb")]["bases"] == str(len(s["short"]) + len(s["edge_out"]))
    assert left[("3300000101", "non_iupac")]["records"] == "1"

    # objects: parts of at most the target bytes of FASTA, one source, redistributable false
    for st in ("JLR1A", "JLR1B"):
        objs = json.loads((out / st / "objects.json").read_text(encoding="utf-8"))
        assert len({o["source_name"] for o in objs}) == 1
        for o in objs:
            assert o["redistributable"] is False and o["source_name"] == "jgi_portal_authenticated_r26_12"
            assert Path(o["path"]).name.startswith(st.lower() + ".part-")
            raw = gzip.open(o["path"], "rb").read()
            assert len(raw) <= 20_000 or raw.count(b">") == 1
        recs = _records(out / st)
        assert {cuid(x) for _, x in recs} == {g["contig_uids"][0] for g in (ga if st == "JLR1A" else gb)}
        sums = (out / st / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
        assert {ln.split()[1] for ln in sums} == {p.name for p in (out / st).iterdir()
                                                 if p.is_file() and p.name != "SHA256SUMS"}
        rep = a if st == "JLR1A" else b
        assert [n for _, n in rep["sum_lines"]] == ["genomes.json", "objects.json",
                                                    *[Path(o["path"]).name for o in objs]]
        proc = subprocess.run([sys.executable, str(BSP / "s2_check_inputs.py"), st, str(out / st / "genomes.json"),
                               str(out / st / "objects.json")], capture_output=True, text=True, check=False)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        chk = json.loads(proc.stdout)
        assert chk["problems"] == [] and chk["kinds"] == ["prokaryote"]


def test_c100_stage_leave_out_and_long_read_break(tmp_path):
    """An assembly that is not one (corrected reads) is left out whole and recorded; without a size cut, the
    long-read assemblies still end a stage of their own."""
    m = _mod()
    src, batch, dups, root, owners, later, s = _world(tmp_path)
    work = tmp_path / "w"
    m.census(sorted((src / "zips").glob("*.zip")), work, workers=1, batch_tsv=batch, dups_tsv=dups)
    m.screen(work, workers=1, min_bp=20_000, max_bp=200_000)
    why = "pacbio_corrected_reads_not_an_assembly"
    rep = m.stage(work, tmp_path / "o", prefix="JLR1", max_new_bp=10**12, part_fasta_bytes=1 << 20,
                  owner_inputs=owners, leave_out={"3300000104": why}, threads=1, memory_limit="1GB")
    a, b = rep["stages"]
    assert a["assemblies"] == ["3300000101"] and b["assemblies"] == ["3300000103", "3300000102"]
    assert a["assemblies_left_out"] == {"3300000104": why} and rep["assemblies_left_out"] == {"3300000104": why}
    left = {(r["oid"], r["reason"]): r for r in _tsv(tmp_path / "o" / "JLR1A" / "left_out.tsv")}
    assert left[("3300000104", why)]["records"] == "1"
    assert left[("3300000104", why)]["bases"] == str(len(s["n4"]))
    staged = {g["contig_uids"][0] for st in ("JLR1A", "JLR1B")
              for g in json.loads((tmp_path / "o" / st / "genomes.json").read_text(encoding="utf-8"))}
    assert cuid(s["n4"]) not in staged and cuid(s["big"]) in staged
    assert "3300000104" not in {r["oid"] for r in _tsv(tmp_path / "o" / "JLR1A" / "assemblies.tsv")}
    one = m.stage(work, tmp_path / "o2", prefix="JLR1", max_new_bp=10**12, part_fasta_bytes=1 << 20,
                  owner_inputs=owners, tech_break=False, threads=1, memory_limit="1GB")
    assert [r["stage"] for r in one["stages"]] == ["JLR1A"]
    with pytest.raises(m.Refused, match="not in the census"):
        m.stage(work, tmp_path / "o3", prefix="JLR1", leave_out={"3300009999": why})


def test_c100_census_refuses_member_md5_mismatch(tmp_path):
    m = _mod()
    (tmp_path / "zips").mkdir()
    z = tmp_path / "zips" / "3300000301_jgi_assembly.zip"
    _jgi_zip(z, "Hot", "Hot spring PacBio", "assembly.fa", _fasta([("c", b"ACGT" * 2000)]), md5="0" * 32)
    with pytest.raises(m.Refused, match="md5"):
        m.census([z], tmp_path / "w", workers=1)


def test_c100_stage_refuses_without_screen(tmp_path):
    m = _mod()
    (tmp_path / "zips").mkdir()
    z = tmp_path / "zips" / "3300000401_jgi_assembly.zip"
    _jgi_zip(z, "Hot", "Hot spring PacBio", "assembly.fa", _fasta([("c", b"ACGT" * 2000)]))
    m.census([z], tmp_path / "w", workers=1)
    with pytest.raises(m.Refused, match="screen"):
        m.stage(tmp_path / "w", tmp_path / "o", prefix="JLR1")
    assert not (tmp_path / "o" / "JLR1A").exists()


# ----------------------------------------------------------------------------------------------------------------
# 4. The templates: stage_est.py conf, and the B-82 sidecar's SUM= lines
# ----------------------------------------------------------------------------------------------------------------


def test_c100_conf_templates_pass_stage_est_and_split_sums():
    est = _load("stage_est", "stage_est.py")
    confs = sorted(STAGES.glob("JLR1*.conf"))
    assert [p.stem for p in confs][:1] == ["JLR1A"]
    split = (REPO / SPLIT_SUMS).read_text(encoding="utf-8").splitlines()
    for i, p in enumerate(confs):
        st = p.stem
        assert st == "JLR1" + "ABCDEFGH"[i]
        c = est.read_conf(p, st, tree=REPO)
        assert c.depth == "called" and c.genecall_mode == "gv-meta" and c.crispr is True
        assert str(c.inputs) == f"/tmp/if2453/s2/inputs/{st}"
        assert c.min_contig_len is None
        if i:
            assert c.after == (confs[i - 1].stem,)
        note = "\n".join((REPO / n).read_text(encoding="utf-8") for n in c.notes)
        for h, name in c.sums:
            assert h in note, f"{st}.conf SUM of {name} is not in its note"
        rows = [ln.split("\t") for ln in split if ln.startswith(st + "\t")]
        assert [(r[1], r[2]) for r in rows] == list(c.sums), st
        assert [n for _, n in c.sums][:2] == ["genomes.json", "objects.json"]
        assert all(n.startswith(st.lower() + ".part-") for _, n in c.sums[2:])
