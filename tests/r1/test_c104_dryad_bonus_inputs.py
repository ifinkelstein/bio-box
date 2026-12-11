"""Ring R1 tests for card C-104: the Dryad CC0 prophage and virome sets staged as `DRYPHG1` (kind=virus, gv-meta,
DEC-65 DTR trimming) and the Dryad CC0 prokaryote genomes (`KAMCHATKA_THERMAL_MAGS`, `SHIPWORM_SYMBIONTS`) staged as a
separate stage `DRYPRO1` (kinds are not mixed in one stage).

Every fixture is constructed here: sequences from a fixed-seed generator, tar, zip and FASTA files written into
`tmp_path`. The oracle for ownership is an earlier stage's `genomes.json` written by the test; for the checks, the
repository's own `s2_check_inputs.py` and `stage_est.py` (independent of the staging script). Each test runs with the
normal PATH and with PATH reduced to `/usr/bin:/bin` (no pod tool is needed)."""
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
import zipfile
from pathlib import Path

import pytest

pytestmark = pytest.mark.covers("C-104")  # ring R1 by directory (tests/conftest.py)

REPO = Path(__file__).resolve().parents[2]
BSP = REPO / "scripts" / "stress" / "build_stage_pod"
TEMPLATES = BSP / "stages" / "templates"


@pytest.fixture(params=["normal-path", "tools-hidden"], autouse=True)
def _path_mode(request, monkeypatch):
    if request.param == "tools-hidden":
        monkeypatch.setenv("PATH", "/usr/bin:/bin")


def _load(name: str, file: str):
    spec = importlib.util.spec_from_file_location(name, BSP / file)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def _mod():
    return _load("c104_dryad_bonus_inputs", "c104_dryad_bonus_inputs.py")


def _seq(seed: int, n: int) -> bytes:
    rng = random.Random(seed)
    return bytes(rng.choice(b"ACGT") for _ in range(n))


def _fa(records: list[tuple[str, bytes]]) -> bytes:
    out = b""
    for h, s in records:
        out += b">" + h.encode() + b"\n"
        for i in range(0, len(s), 70):
            out += s[i:i + 70] + b"\n"
    return out


def _tar_gz(path: Path, top: str, members: list[tuple[str, bytes]]) -> None:
    with tarfile.open(path, "w:gz") as tf:
        d = tarfile.TarInfo(top)
        d.type = tarfile.DIRTYPE
        tf.addfile(d)
        for name, data in members:
            ti = tarfile.TarInfo(f"{top}/{name}")
            ti.size = len(data)
            tf.addfile(ti, io.BytesIO(data))


def _s2_check(stage: str, genomes: Path, objects: Path) -> dict:
    proc = subprocess.run([sys.executable, str(BSP / "s2_check_inputs.py"), stage, str(genomes), str(objects)],
                          capture_output=True, text=True, check=False)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    return json.loads(proc.stdout)


# ---- DRYPHG1: origin, DEC-65 policy ---------------------------------------------------------------------------------

@pytest.mark.parametrize("member, origin, metagenomic", [
    ("bacterial_host_prophages/SPIRE_spire_mag_01106846.phages_lytic_sequence#2.fna", "spire_mag", True),
    ("bacterial_host_prophages/SPIRE_specI_v4_40439.phages_lysogenic_sequence#6.fna", "spire_speci", False),
    ("archaeal_host_prophages/GTDB_GCA_016840645.1_genomic.phages_lytic_sequence#53.fna", "gtdb", False),
    ("archaeal_host_prophages/NCBI_GCF_024464655.1_ASM2446465v1_genomic.phages_lysogenic.fna", "ncbi", False),
    ("unknown_host_prophages/OTHER_x.phages_lytic.fna", "unknown", False),
])
def test_c104_prophage_origin_from_member_name(member, origin, metagenomic):
    m = _mod()
    assert m.prophage_origin(member) == origin
    assert m.is_metagenomic_origin(origin) is metagenomic


def test_c104_dtr_policy_trims_only_metagenomic_whole_records():
    m = _mod()
    body, rep = _seq(1, 6000), _seq(2, 150)
    dtr = rep + body + rep
    # A metagenome-assembled whole record with an exact 150 bp DTR: trimmed and circular (DEC-65 (1)).
    s, k, cls, circ = m.dtr_policy("k141_2202906", dtr, metagenomic=True)
    assert (s, k, cls, circ) == (rep + body, 150, "exact", True)
    # The same bytes from a public-database genome (GTDB, NCBI, SPIRE specI): as deposited (DEC-65 (2)).
    s, k, cls, circ = m.dtr_policy("JAEORY010000678.1 contig_110366", dtr, metagenomic=False)
    assert (s, k, cls, circ) == (dtr, 0, "public_db_as_deposited", False)
    # An excised prophage region (VIBRANT `_fragment_N`) or a CheckV provirus: a piece of a host contig, linear.
    for hdr in ("k141_209427_fragment_3", "MNVX01000021.1 scaffold_418_c, whole genome shotgun sequence_fragment_1",
                "Taos_Virome_4_32 provirus 120-45000/46000"):
        s, k, cls, circ = m.dtr_policy(hdr, dtr, metagenomic=True)
        assert (s, k, cls, circ) == (dtr, 0, "partial_kept_linear", False), hdr
    # No repeat: linear and untrimmed.
    s, k, cls, circ = m.dtr_policy("k141_1", body, metagenomic=True)
    assert (s, k, cls, circ) == (body, 0, "none", False)


# ---- DRYPHG1: the stage on fixtures ---------------------------------------------------------------------------------

def _dryphg1_fixture(tmp_path: Path) -> dict:
    from biobox import ids

    dl = tmp_path / "dl"
    nm = dl / "NM_SOIL_VIROMES"
    nm.mkdir(parents=True)
    body, rep = _seq(10, 5000), _seq(11, 60)
    s_mag_dtr = rep + body + rep                       # SPIRE MAG whole record with an exact DTR -> trimmed
    s_gtdb_dtr = _seq(12, 40) + _seq(13, 4000) + _seq(12, 40)  # public record with a DTR -> as deposited
    s_frag = _seq(14, 3000)                            # excised fragment
    s_shared = _seq(15, 4500)                          # in archaeal and unknown tarballs: one contig, one genome
    s_owned = _seq(16, 3500)                           # held by the earlier stage EARLY
    s_nm1, s_nm2 = _seq(17, 3000), _seq(18, 3500)
    _tar_gz(dl / "archaeal_host_prophages.tar.gz", "archaeal_host_prophages", [
        ("GTDB_GCA_000000001.1_genomic.phages_lytic.fna", _fa([("JAEO01000001.1 contig_1, wgs", s_gtdb_dtr)])),
        ("SPIRE_spire_mag_00000001.phages_lytic_sequence#2.fna", _fa([("k141_2", s_shared)])),
    ])
    _tar_gz(dl / "bacterial_host_prophages.tar.gz", "bacterial_host_prophages", [
        ("SPIRE_spire_mag_00000002.phages_lytic.fna", _fa([("k141_7", s_mag_dtr)])),
        ("NCBI_GCF_000000002.1_ASM2v1_genomic.phages_lysogenic.fna", _fa([("NZ_A01.1 c1_fragment_1", s_frag)])),
        ("SPIRE_spire_mag_00000003.phages_lytic.fna", _fa([("k141_9", s_owned)])),
        ("SPIRE_spire_mag_00000004.phages_lytic.fna", _fa([("k141_bad", b"ACGTNNXX" * 300)])),
    ])
    _tar_gz(dl / "unknown_host_prophages.tar.gz", "unknown_host_prophages", [
        ("SPIRE_spire_mag_00000005.phages_lytic.fna", _fa([("k141_3", s_shared)])),
    ])
    (nm / "Taos_Virome_1.fasta").write_bytes(_fa([("Taos_Virome_1_5", s_nm1), ("Taos_Virome_1_9", s_nm2)]))
    (nm / "Taos_Metagenome_1.fasta").write_bytes(_fa([("Taos_Metagenome_1_2", s_nm1)]))  # same contig, other file
    (nm / "README.md").write_text("not sequence\n")
    early = tmp_path / "EARLY"
    early.mkdir()
    (early / "genomes.json").write_text(json.dumps([{
        "contig_uids": [ids.contig_uid(s_owned).hex()], "genetic_code": 11, "kind": "prokaryote", "circular": [],
        "assembly_quality": "contig"}]))
    return {"dl": dl, "nm": nm, "early": early, "s_mag_dtr": s_mag_dtr, "rep": rep, "body": body,
            "s_gtdb_dtr": s_gtdb_dtr, "s_owned": s_owned}


def test_c104_stage_dryphg1_on_fixtures(tmp_path):
    m = _mod()
    from biobox import ids

    fx = _dryphg1_fixture(tmp_path)
    tars = [fx["dl"] / n for n in ("archaeal_host_prophages.tar.gz", "bacterial_host_prophages.tar.gz",
                                   "unknown_host_prophages.tar.gz")]
    reps = []
    for k, order in enumerate((tars, list(reversed(tars)))):  # the input order does not change a byte
        reps.append(m.stage_dryphg1(
            prophage_tars=order, nm_soil_dir=fx["nm"], meta_dir=tmp_path / f"meta{k}", stor_dir=None,
            final_dir=Path("/tmp/if2453/s2/inputs/DRYPHG1"), root=None, root_stages=[],
            owner_inputs={"EARLY": fx["early"]}, work_dir=tmp_path / f"work{k}", threads=1, memory_limit="1GB",
            retrieved="2026-11-29T00:20:04Z"))
    rep = reps[0]
    for key in ("genomes_json_sha256", "objects_json_sha256", "records_tsv_sha256", "object_sha256"):
        assert rep[key] == reps[1][key], key
    # 10 records read, 1 refused (not DNA), 9 valid: s_shared twice and s_nm1 twice collapse to one contig each.
    assert rep["records_read"] == 10 and rep["records_refused"] == 1
    assert rep["genomes"] == 7 and rep["contigs"] == 7 and rep["repeated_genomes"] == 2
    assert rep["dtr_classes"] == {"exact": 1, "none": 6, "partial_kept_linear": 1, "public_db_as_deposited": 1}
    assert rep["trims"] == 1 and rep["trimmed_bases"] == 60 and rep["circular_genomes"] == 1
    assert rep["owner_contigs"] == {"EARLY": 1} and rep["held_bases"] == len(fx["s_owned"])
    assert rep["new_contigs"] == 6 and rep["new_bases"] == rep["contig_bases"] - len(fx["s_owned"])
    assert rep["owner_stages_compared"] == ["EARLY"]
    meta = tmp_path / "meta0"
    genomes = json.loads((meta / "genomes.json").read_text())
    assert {g["kind"] for g in genomes} == {"virus"} and {g["genetic_code"] for g in genomes} == {11}
    assert {g["assembly_quality"] for g in genomes} == {"vOTU"}
    trimmed = ids.contig_uid(fx["rep"] + fx["body"]).hex()
    assert [g["circular"] for g in genomes if g["circular"]] == [[trimmed]]
    assert ids.contig_uid(fx["s_gtdb_dtr"]).hex() in {g["contig_uids"][0] for g in genomes}  # untrimmed public record
    objs = json.loads((meta / "objects.json").read_text())
    assert [Path(o["path"]).name for o in objs] == ["dryphg1_prophage_db.fna.gz", "dryphg1_nm_soil_viromes.fna.gz"]
    assert all(o["path"].startswith("/tmp/if2453/s2/inputs/DRYPHG1/") for o in objs)
    assert {(o["source_name"], o["license"], o["redistributable"]) for o in objs} == {
        ("dryad_bonus_cc0_r26_12", "CC0-1.0", True)}
    with gzip.open(meta / "DRYPHG1_left_for_later.tsv.gz", "rt") as fh:
        left = list(csv.DictReader(fh, delimiter="\t"))
    assert [r["reason"] for r in left] == ["not_dna_or_empty"]
    with gzip.open(meta / "dryphg1_prophage_db.fna.gz", "rb") as fh:
        first = fh.readline()
    assert first == b">GTDB_GCA_000000001.1_genomic.phages_lytic|JAEO01000001.1 contig_1, wgs\n"
    chk = _s2_check("DRYPHG1", meta / "genomes.json", meta / "objects_staging.json")
    assert chk["problems"] == [] and chk["kinds"] == ["virus"] and chk["codes"] == [11]


def test_c104_stage_dryphg1_places_large_objects_on_stor_and_small_beside_the_metadata(tmp_path):
    m = _mod()
    fx = _dryphg1_fixture(tmp_path)
    stor = tmp_path / "stor"
    # The fixture's prophage object holds 20,140 random bases (about 5.6 kB gzip), the NM soil object 6,500 (about
    # 1.9 kB): one each side of 3,500 B.
    m.STOR_MIN_BYTES = 3_500
    rep = m.stage_dryphg1(
        prophage_tars=sorted(fx["dl"].glob("*.tar.gz")), nm_soil_dir=fx["nm"], meta_dir=tmp_path / "meta",
        stor_dir=stor, final_dir=Path("/tmp/if2453/s2/inputs/DRYPHG1"), root=None, root_stages=[], owner_inputs={},
        work_dir=tmp_path / "work", threads=1, memory_limit="1GB", retrieved="2026-11-29T00:20:04Z")
    staged = json.loads((tmp_path / "meta" / "objects_staging.json").read_text())
    where = {Path(o["path"]).name: Path(o["path"]).parent for o in staged}
    assert where == {"dryphg1_prophage_db.fna.gz": stor, "dryphg1_nm_soil_viromes.fna.gz": tmp_path / "meta"}
    assert rep["owner_contigs"] == {}


# ---- DRYPRO1: the prokaryote genomes ---------------------------------------------------------------------------------

def _drypro1_fixture(tmp_path: Path) -> dict:
    kam = tmp_path / "KAMCHATKA_THERMAL_MAGS"
    kam.mkdir()
    a1, a2 = _seq(30, 9000), _seq(31, 6000)
    z1 = _seq(32, 12000)
    shared = _seq(33, 5000)  # in two shipworm isolates
    (kam / "ARK-01.fna").write_bytes(_fa([("NODE_1_length_9000_cov_5.9", a1), ("NODE_2_length_6000_cov_3.1", a2)]))
    (kam / "ZAV-01.fna").write_bytes(_fa([("NODE_7_length_12000_cov_1", z1)]))
    # The file on tower ends its lines with CR alone (36 CR, 0 LF; measured, wilkcomp02, 2026-12-11).
    (kam / "README_Kamchatka_MAG_Taxonomy_Supp_Table.csv").write_bytes((
        "MAG_ID,Original_Bin_ID,NCBI_Taxonomy,Source_Pool,MAG_Quality,Domain,Phylum,Class,Order,Family,Genus,"
        "Species,Putative Taxonomy,CheckM_Marker_Lineage,CheckM_Marker_ID,CheckM_Lineage_Workflow_Taxonomy,"
        "Kaiju_Taxonomy,Phylosift_Tree_Taxonomy,total_length_bp,num_contigs,N50,GC_content,"
        "CheckM_num_unique_markers_of_43,CheckM_num_multicopy_markers_of_43,CheckM_Perecent_Complete,"
        "CheckM_Percent_Contamination,CheckM_percent_strain_heterogeneity,Anvio_percent_completion,"
        "Anvio_percent_redundancy\r"
        "ARK-01,Bin_a,Nitrososphaera sp. ARK-01,Ark,Low,Archaea,Thaumarchaeota,Nitrososphaeria,Nitrososphaerales,"
        "Nitrososphaeraceae,Nitrososphaera,-,Nitrosphaera sp,k__Archaea,(UID2),k__Archaea,NA,Nitrosphaera sp,"
        "15000,2,9000,59.1,25,0,49.78,0,0,50.6,1.2\r"
        "ZAV-01,Bin_b,Hydrogenobaculum sp. ZAV-01,Zav,High,Bacteria,Aquificae,Aquificae,Aquificales,Aquificaceae,"
        "Hydrogenobaculum,-,Hydrogenobaculum sp,k__Bacteria,(UID3060),k__Bacteria,NA,Hydrogenobaculum sp,"
        "12000,1,12000,34.9,41,0,95.83,2.44,100,90.6,0.7").encode())
    i1, i2 = _seq(34, 20000), _seq(35, 15000)
    mag = _seq(36, 11000)
    zpath = tmp_path / "Supplementary_data_files.zip"
    with zipfile.ZipFile(zpath, "w") as zf:
        zf.writestr("CheckM_isolates_results.xlsx", b"not read by the stage")
        zf.writestr("Isolates_and_MAGs_fasta/", b"")
        zf.writestr("Isolates_and_MAGs_fasta/SR01977.fasta", _fa([("NODE_1_length_5000", shared), ("NODE_2", i1)]))
        zf.writestr("Isolates_and_MAGs_fasta/SR01981.fasta", _fa([("NODE_1_length_5000", shared), ("NODE_2", i2)]))
        zf.writestr("Isolates_and_MAGs_fasta/T7901_CLOSED.fasta", _fa([("T7901 circular=true", _seq(37, 30000))]))
        zf.writestr("Isolates_and_MAGs_fasta/LP-RF-149_bin_0001.fasta", _fa([("NODE_1_length_11000", mag)]))
        zf.writestr("ANI_AF results.xlsx", b"not read")
    checkm = {
        "SR01977": {"completeness": "99.1", "contamination": "0.5", "marker_lineage": "c__Gammaproteobacteria"},
        "SR01981": {"completeness": "99.0", "contamination": "0.6", "marker_lineage": "c__Gammaproteobacteria"},
        "T7901_CLOSED": {"completeness": "99.9", "contamination": "0.1", "marker_lineage": "c__Gammaproteobacteria"},
        "LP-RF-149_bin_0001": {"completeness": "88.0", "contamination": "3.0", "marker_lineage": "c__Gamma"},
    }
    return {"kam": kam, "zip": zpath, "checkm": checkm, "shared": shared, "a1": a1}


def test_c104_kamchatka_meta_reads_quality_and_taxonomy(tmp_path):
    m = _mod()
    fx = _drypro1_fixture(tmp_path)
    meta = m.read_kamchatka_meta(fx["kam"] / "README_Kamchatka_MAG_Taxonomy_Supp_Table.csv")
    assert meta["ARK-01"]["completeness"] == "49.78" and meta["ARK-01"]["contamination"] == "0"
    assert meta["ARK-01"]["taxonomy"].startswith("Archaea;Thaumarchaeota;Nitrososphaeria")
    assert meta["ZAV-01"]["quality_tier"] == "High"


@pytest.mark.parametrize("stem, n_records, completeness, contamination, quality", [
    ("LP-RF-149_bin_0001", 473, "88.0", "3.0", "mag_mq"),
    ("TB-RF-150_001_sub", 28, "95.0", "1.0", "mag_hq"),
    ("ARK-01", 344, "49.78", "0", "scaffold"),
    ("T7901_CLOSED", 1, "99.9", "0.1", "complete"),
    ("SR01922_scaffolds", 109, "99.0", "1.0", "contig"),
])
def test_c104_prokaryote_quality(stem, n_records, completeness, contamination, quality):
    m = _mod()
    is_mag = stem.startswith(("ARK-", "ZAV-")) or m.is_shipworm_mag(stem)
    assert m.prokaryote_quality(stem, n_records, completeness, contamination, is_mag=is_mag) == quality


def test_c104_stage_drypro1_on_fixtures(tmp_path):
    m = _mod()
    from biobox import ids

    fx = _drypro1_fixture(tmp_path)
    kmeta = m.read_kamchatka_meta(fx["kam"] / "README_Kamchatka_MAG_Taxonomy_Supp_Table.csv")
    owned = tmp_path / "EARLY"
    owned.mkdir()
    (owned / "genomes.json").write_text(json.dumps([{
        "contig_uids": [ids.contig_uid(fx["a1"]).hex()], "genetic_code": 11, "kind": "prokaryote", "circular": [],
        "assembly_quality": "contig"}]))
    calls = []

    def code_fn(seqs, taxonomy):  # a stand-in screen: the stage must use what the screen says, per genome
        calls.append(taxonomy)
        return {"genetic_code": 4 if "Archaea" in taxonomy else 11, "reason": "stub"}

    reps = []
    for k in range(2):
        reps.append(m.stage_drypro1(
            kamchatka_dir=fx["kam"], shipworm_zip=fx["zip"], kamchatka_meta=kmeta, shipworm_checkm=fx["checkm"],
            meta_dir=tmp_path / f"meta{k}", stor_dir=None, final_dir=Path("/tmp/if2453/s2/inputs/DRYPRO1"),
            root=None, root_stages=[], owner_inputs={"EARLY": owned}, work_dir=tmp_path / f"work{k}", threads=1,
            memory_limit="1GB", retrieved="2026-11-29T00:23:18Z", code_fn=code_fn))
    rep = reps[0]
    for key in ("genomes_json_sha256", "objects_json_sha256", "records_tsv_sha256", "object_sha256"):
        assert rep[key] == reps[1][key], key
    assert rep["genomes"] == 6
    assert rep["genomes_by_source"] == {"kamchatka_thermal_mags": 2, "shipworm_symbionts": 4}
    assert rep["genomes_by_code"] == {"11": 5, "4": 1}
    assert rep["contigs_in_several_genomes"] == 1  # the shared isolate contig, written once (DEC-27)
    assert rep["owner_contigs"] == {"EARLY": 1}
    assert rep["skipped_members"] == ["ANI_AF results.xlsx", "CheckM_isolates_results.xlsx"]
    meta = tmp_path / "meta0"
    genomes = json.loads((meta / "genomes.json").read_text())
    assert {g["kind"] for g in genomes} == {"prokaryote"} and all(g["circular"] == [] for g in genomes)
    by_q = sorted(g["assembly_quality"] for g in genomes)
    assert by_q == ["complete", "contig", "contig", "mag_hq", "mag_mq", "scaffold"]
    with open(meta / "r232_status.tsv", encoding="utf-8") as fh:
        st = list(csv.DictReader(fh, delimiter="\t"))
    assert len(st) == 6 and {r["r232_status"] for r in st} == {"not_visible_to_accession_test"}
    with open(meta / "drypro1_metadata.tsv", encoding="utf-8") as fh:
        md = {r["genome_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert md["ARK-01"]["genetic_code"] == "4" and md["ARK-01"]["code_reason"] == "stub"
    assert md["LP-RF-149_bin_0001"]["category"] == "mag" and md["SR01977"]["category"] == "isolate"
    objs = json.loads((meta / "objects.json").read_text())
    assert [Path(o["path"]).name for o in objs] == ["drypro1_kamchatka_thermal_mags.fna.gz",
                                                    "drypro1_shipworm_symbionts.fna.gz"]
    assert {(o["license"], o["redistributable"]) for o in objs} == {("CC0-1.0", True)}
    chk = _s2_check("DRYPRO1", meta / "genomes.json", meta / "objects_staging.json")
    assert chk["problems"] == [] and chk["kinds"] == ["prokaryote"] and chk["codes"] == [4, 11]


def test_c104_drypro1_drops_a_shared_contig_whose_code_disagrees(tmp_path):
    m = _mod()
    fx = _drypro1_fixture(tmp_path)

    def code_fn(seqs, taxonomy):  # SR01981 alone is called code 4: its copy of the shared contig must go
        return {"genetic_code": 4 if any(len(s) == 15000 for s in seqs) else 11, "reason": "stub"}

    rep = m.stage_drypro1(
        kamchatka_dir=fx["kam"], shipworm_zip=fx["zip"], kamchatka_meta={}, shipworm_checkm={},
        meta_dir=tmp_path / "meta", stor_dir=None, final_dir=Path("/tmp/if2453/s2/inputs/DRYPRO1"), root=None,
        root_stages=[], owner_inputs={}, work_dir=tmp_path / "work", threads=1, memory_limit="1GB",
        retrieved="2026-11-29T00:23:18Z", code_fn=code_fn)
    assert rep["code_conflict_contigs_dropped"] == 1 and rep["contigs_in_several_genomes"] == 0
    chk = _s2_check("DRYPRO1", tmp_path / "meta" / "genomes.json", tmp_path / "meta" / "objects_staging.json")
    assert chk["problems"] == []


# ---- the templates ---------------------------------------------------------------------------------------------------

def test_c104_conf_templates_pass_stage_est():
    est = _load("stage_est", "stage_est.py")
    v = est.read_conf(TEMPLATES / "DRYPHG1.conf", "DRYPHG1", tree=REPO)
    assert (v.depth, v.genecall_mode, v.crispr) == ("called", "gv-meta", True)
    p = est.read_conf(TEMPLATES / "DRYPRO1.conf", "DRYPRO1", tree=REPO)
    assert (p.genecall_mode, p.crispr) == ("default", True)
    assert p.depth in ("annotated", "called")
    for conf in (v, p):
        note = "\n".join((REPO / n).read_text(encoding="utf-8") for n in conf.notes)
        assert conf.sums, conf.stage
        for h, name in conf.sums:
            assert h in note, f"{conf.stage}.conf: SUM of {name} is not in its note"
