"""Card C-90 (DEC-59, DEC-60 (1), DEC-65, DEC-70, DEC-80, DEC-84 (2), DEC-88, DEC-95): stage tower-landed
long-read environmental (`LR3` / `LR3A`+`LR3B`) and wastewater (`LR4WW` / `LR4WWA`+`LR4WWB`[+`LR4WWC`]) cohorts for `r26.12.2`.

Independent oracles in this file:
- `contig_uid` and `genome_uid` computed directly via `blake3`;
- synthetic coding sequences generated from a sense-codon pool with planted internal `TGA` codons
  (`code 4` Trp vs `code 25` Gly) and standard `code 11` controls;
- hand-constructed `.tar.gz`, `.tar`, `.zip`, `.fa`, `.fna.gz`, macOS `__MACOSX`/`._*` resource forks,
  antiSMASH `.gbk`/`.html` archives, RNA/AA viral FASTAs, and Parquet `r232_index` tables in `tmp_path` only;
- every test runs under both normal `PATH` and tools-hidden `PATH=/usr/bin:/bin` (skipping only live `skani` when absent).
"""

from __future__ import annotations

import bz2
import csv
import gzip
import importlib.util
import io
import json
import lzma
import random
import shutil
import subprocess
import sys
import tarfile
import zipfile
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from blake3 import blake3

pytestmark = pytest.mark.covers("C-90")

REPO = Path(__file__).resolve().parents[2]
BSP = REPO / "scripts" / "stress" / "build_stage_pod"
TEMPLATES = BSP / "stages" / "templates"
NOTE = "planning/measurements/2026-11-28_c90_lr3_lr4ww_inputs.md"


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
    return _load("c90_lr3_lr4ww_inputs", "c90_lr3_lr4ww_inputs.py")


@pytest.fixture(params=["normal-path", "tools-hidden"], autouse=True)
def path_mode(request, monkeypatch):
    if request.param == "tools-hidden":
        monkeypatch.setenv("PATH", "/usr/bin:/bin")
    return request.param


def cuid(seq: str | bytes) -> str:
    b = seq.encode("ascii") if isinstance(seq, str) else seq
    return blake3(b.upper()).digest(length=16).hex()


def guid(seqs: list[str | bytes]) -> str:
    raws = sorted(bytes.fromhex(cuid(s)) for s in dict.fromkeys(seqs))
    return blake3(b"".join(raws)).digest(length=16).hex()


def _fa(records: list[tuple[str, str]], width: int = 70) -> str:
    out = io.StringIO()
    for hdr, s in records:
        out.write(f">{hdr}\n")
        for i in range(0, len(s), width):
            out.write(s[i : i + width] + "\n")
    return out.getvalue()


def _gz_bytes(text: str) -> bytes:
    return gzip.compress(text.encode("utf-8"), mtime=0)


def _rows(path: Path) -> list[dict]:
    op = gzip.open if path.name.endswith(".gz") else open
    with op(path, "rt", encoding="utf-8", newline="") as fh:  # type: ignore[call-overload]
        return list(csv.DictReader(fh, delimiter="\t"))


BASE_SENSE_CODONS = [
    "GCT", "GCC", "GCA", "CGT", "CGC", "AAT", "AAC", "GAT", "GAC", "TGT",
    "CAA", "CAG", "GAA", "GAG", "GGT", "GGC", "GGA", "CAT", "CAC", "ATT",
    "ATC", "CTT", "CTC", "TTA", "TTG", "AAA", "AAG", "TTT", "TTC", "CCT",
    "CCC", "TCT", "TCC", "ACT", "ACC", "TAT", "TAC", "GTT", "GTC", "GTA",
]


def synth_coding_genome(
    seed: int,
    *,
    n_genes: int = 24,
    codons_per_gene: int = 330,
    tga_every: int = 0,
    tgg_every: int = 85,
) -> str:
    rng = random.Random(seed)
    spacer = "TAATTTTAAAGGAGATATACAT"
    chunks: list[str] = ["AATTCCGGTTAA"]
    for _ in range(n_genes):
        orf = ["ATG"]
        for k in range(1, codons_per_gene):
            if tga_every and k % tga_every == 0:
                orf.append("TGA")
            elif tgg_every and k % tgg_every == 0:
                orf.append("TGG")
            else:
                orf.append(rng.choice(BASE_SENSE_CODONS))
        orf.append("TAA")
        chunks.append("".join(orf))
        chunks.append(spacer)
    return "".join(chunks)


def _write_r232_index(d: Path) -> None:
    d.mkdir(parents=True, exist_ok=True)
    gt = [
        ("GCA_041389005", "GCA_041389005", True, "GCA_041389005", "s__Minisyncoccota sp041389005"),
        ("GCF_041392005", "GCA_041392005", False, "GCF_000005845", "s__Escherichia coli"),
    ]
    pq.write_table(
        pa.table({
            "accession": [g[0] for g in gt],
            "genbank_accession": [g[1] for g in gt],
            "is_representative": [g[2] for g in gt],
            "representative": [g[3] for g in gt],
            "species": [g[4] for g in gt],
        }),
        d / "gtdb_r232.parquet",
    )
    pq.write_table(
        pa.table({
            "globdb_id": ["GCA_041389005"],
            "insdc_accession": ["GCA_041389005"],
            "original_id": [None],
            "cluster_id": [None],
        }),
        d / "globdb_r232.parquet",
    )


# ==================================================================================================================
# 1. Magic-byte format detection, archive census, antiSMASH / macOS / non-IUPAC hygiene
# ==================================================================================================================


def test_census_magic_bytes_macosx_antismash_and_non_iupac(tmp_path: Path):
    mod = _mod()
    gz_fna = tmp_path / "sample.fna.gz"
    gz_fna.write_bytes(_gz_bytes(_fa([("ctg1 circular", "ACGTACGT" * 30)])))
    bz_file = tmp_path / "sample.bz2"
    bz_file.write_bytes(bz2.compress(b"bz2data"))
    xz_file = tmp_path / "sample.xz"
    xz_file.write_bytes(lzma.compress(b"xzdata"))

    # Plain uncompressed tar (like Hsap_circ_contigs_47_assemblies.tar)
    plain_tar = tmp_path / "circ_47.tar"
    with tarfile.open(plain_tar, "w") as tf:
        b = _fa([("c1", "ACGT" * 80)]).encode()
        ti = tarfile.TarInfo("Hsap_circ/s1.circular_ctgs.fasta")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))
        mac = b"\x00\x05\x16\x07mac"
        ti_m = tarfile.TarInfo("Hsap_circ/._s1.circular_ctgs.fasta")
        ti_m.size = len(mac)
        tf.addfile(ti_m, io.BytesIO(mac))

    # antiSMASH zip (like SOIL_TBP_ONT/338_NRPS_assemblies.zip) + protein + alignment + non-IUPAC
    zpath = tmp_path / "mixed.zip"
    with zipfile.ZipFile(zpath, "w") as zf:
        zf.writestr("html/", "")
        zf.writestr("html/index.html", "<html></html>")
        zf.writestr("contig_1.region001.gbk", "LOCUS       contig_1\n//\n")
        zf.writestr("__MACOSX/._foo.fa", b"\x00\x05\x16\x07")
        zf.writestr("AS_vPCs.fa", ">p1 # 2 # 187 # -1 # ID=1_1\nMEFILPQZ*\n")
        zf.writestr("aln.fa", ">a1\nACGT--ACGT\n")
        zf.writestr("bad.fa", ">b1\nACGT123!ACGT\n")
        zf.writestr("good.fa", _fa([("g1", "ACGTURYKMSWBDHVN" * 10)]))

    assert mod.magic_format(gz_fna) == "gzip"
    assert mod.magic_format(bz_file) == "bzip2"
    assert mod.magic_format(xz_file) == "xz"
    assert mod.magic_format(plain_tar) == "tar"
    assert mod.magic_format(zpath) == "zip"

    rep = mod.census([gz_fna, plain_tar, zpath])
    assert rep[str(gz_fna)]["dna_records"] == 1
    assert rep[str(plain_tar)]["dna_records"] == 1
    assert rep[str(plain_tar)]["by_alphabet"]["macosx"] == 1

    zmem = {(m["name"], m["alphabet"]) for m in rep[str(zpath)]["members"]}
    assert ("html/", "directory") in zmem
    assert ("html/index.html", "not_fasta") in zmem
    assert ("contig_1.region001.gbk", "not_fasta") in zmem
    assert ("__MACOSX/._foo.fa", "macosx") in zmem
    assert ("AS_vPCs.fa", "protein") in zmem
    assert ("aln.fa", "alignment") in zmem
    assert ("bad.fa", "non_iupac") in zmem
    assert ("good.fa", "dna") in zmem


# ==================================================================================================================
# 2. Genetic code screen (11, 4, 25) & 62-stage prefix defaults
# ==================================================================================================================


def test_genetic_code_screen_11_4_25_and_62_stage_prefix_defaults():
    mod = _mod()
    # 13 root + 19 r26.11.4 + 24 r26.12.1 + 6 merged r26.12.2 (O4, GV2, HROM1, JGIUG1, PROMGE1, BBSAG1) = 62 stages
    assert len(mod.ROOT_STAGES) == 13
    assert len(mod.R26_11_4_STAGES) == 19
    assert len(mod.R26_12_1_STAGES) == 24
    assert mod.R26_12_2_PRIOR_STAGES == ("O4", "GV2", "HROM1", "JGIUG1", "PROMGE1", "BBSAG1")
    all_prior = (
        set(mod.ROOT_STAGES)
        | set(mod.R26_11_4_STAGES)
        | set(mod.R26_12_1_STAGES)
        | set(mod.R26_12_2_PRIOR_STAGES)
    )
    assert len(all_prior) == 62

    seq_11 = synth_coding_genome(911, tga_every=0, tgg_every=80).encode()
    seq_c4 = synth_coding_genome(904, tga_every=72, tgg_every=0).encode()
    seq_c25 = synth_coding_genome(925, tga_every=16, tgg_every=90).encode()

    assert mod.screen_prokaryote_code([seq_11], "d__Bacteria;p__Pseudomonadota")["genetic_code"] == 11
    assert mod.screen_prokaryote_code([seq_c4], "d__Bacteria;p__Mycoplasmatota;g__Mycoplasma")["genetic_code"] == 4
    assert mod.screen_prokaryote_code([seq_c25], "d__Bacteria;p__Patescibacteria;c__Paceibacteria")["genetic_code"] == 25
    assert mod.screen_prokaryote_code([b"N" * 10_000], "")["genetic_code"] == 11
    assert mod.screen_prokaryote_code([b"ACGT" * 200], "d__Bacteria;p__Patescibacteria")["genetic_code"] == 25


# ==================================================================================================================
# 3. Stage LR3 (EMERGE allow-list + 9 long-read environmental/soil/marine cohorts, split <= 40 Gbp)
# ==================================================================================================================


def _build_lr3_fixture(tmp_path: Path) -> dict:
    dl = tmp_path / "dl_lr3"
    subs = (
        "EMERGE", "LR_COMPOST", "LR_ARC", "LR_REVIO", "RHIZO_HIFI",
        "SOIL_TBP_ONT", "SCHONBUCH_ONT", "MLW_CMAG", "BBMO_HIFI", "EMCG_MAR",
    )
    for s in subs:
        (dl / s).mkdir(parents=True)

    s_em_hq = synth_coding_genome(1001, n_genes=24, codons_per_gene=320)
    s_em_lr_mq = synth_coding_genome(1002, n_genes=24, codons_per_gene=320)
    s_em_ill_mq = synth_coding_genome(1003, n_genes=20, codons_per_gene=280)
    s_em_not_novel = synth_coding_genome(1004, n_genes=20, codons_per_gene=280)

    s_comp_core = synth_coding_genome(1005, n_genes=24, codons_per_gene=320)
    s_comp_dtr = s_comp_core + s_comp_core[:45]  # 45 bp exact DTR -> trimmed & circular (DEC-65 (1))
    s_arc_mag = synth_coding_genome(1006, n_genes=24, codons_per_gene=320)
    s_revio_lr = synth_coding_genome(1007, n_genes=24, codons_per_gene=320)
    s_revio_sr = synth_coding_genome(1008, n_genes=20, codons_per_gene=280)
    s_rhizo_rep = synth_coding_genome(1009, n_genes=24, codons_per_gene=320, tga_every=16, tgg_every=90)  # code 25 CPR!
    s_rhizo_nonrep = synth_coding_genome(1010, n_genes=20, codons_per_gene=280)
    s_soil_mag = synth_coding_genome(1011, n_genes=24, codons_per_gene=320)
    s_soil_iso = synth_coding_genome(1012, n_genes=24, codons_per_gene=320)
    s_schon_mag = synth_coding_genome(1013, n_genes=24, codons_per_gene=320, tga_every=70, tgg_every=0)  # code 4!
    s_mlw_cmag = synth_coding_genome(1014, n_genes=24, codons_per_gene=320)
    s_mlw_circ_extra = synth_coding_genome(1015, n_genes=10, codons_per_gene=220)
    s_bbmo_circ = synth_coding_genome(1016, n_genes=24, codons_per_gene=320)
    s_bbmo_lin = synth_coding_genome(1017, n_genes=20, codons_per_gene=280)
    s_emcg_csag = synth_coding_genome(1018, n_genes=20, codons_per_gene=280)
    s_emcg_emsag = synth_coding_genome(1019, n_genes=20, codons_per_gene=280)
    s_emcg_vsag = synth_coding_genome(1020, n_genes=8, codons_per_gene=200)  # viral SAG -> kind="virus"

    # 1. EMERGE: allow-list TSV.gz + Emerge_MAGs_v2.tar.gz
    novel_tsv = tmp_path / "EMERGE_v2_novel_for_LR3.tsv.gz"
    novel_tsv.write_bytes(_gz_bytes(
        "mag_name\tfilename\tcompleteness\tcontamination\tgenome_size\tsequencing_technology\tgtdbtk_classification\n"
        f"3300037090_15\t3300037090_15.fna\t93.50\t1.20\t{len(s_em_hq)}\tIllumina NovaSeq 6000\td__Bacteria;p__Acidobacteriota;s__\n"
        f"3300099999_1\t3300099999_1.fna\t76.40\t2.10\t{len(s_em_lr_mq)}\tPacBio Sequel II\td__Bacteria;p__Myxococcota;s__\n"
        f"3300048784_14\t3300048784_14.fna\t72.10\t3.10\t{len(s_em_ill_mq)}\tIllumina NovaSeq 6000\td__Bacteria;p__Pseudomonadota;s__\n"
    ))
    with tarfile.open(dl / "EMERGE" / "Emerge_MAGs_v2.tar.gz", "w:gz") as tf:
        for fname, seq in (
            ("./JGI/3300037090_15.fna", s_em_hq),
            ("./PacBio/3300099999_1.fna", s_em_lr_mq),
            ("./JGI/3300048784_14.fna", s_em_ill_mq),
            ("./JGI/3300011111_9.fna", s_em_not_novel),
        ):
            b = _fa([(Path(fname).stem + "_ctg1", seq)]).encode()
            ti = tarfile.TarInfo(fname)
            ti.size = len(b)
            tf.addfile(ti, io.BytesIO(b))

    # 2. LR_COMPOST: genomes_MQplus.tar.gz + checkm2.quality_report.tsv + gtdbtk_r220.summary.tsv
    (dl / "LR_COMPOST" / "checkm2.quality_report.tsv").write_text(
        "Name\tCompleteness\tContamination\tCompleteness_Model_Used\tTranslation_Table_Used\tCoding_Density\tContig_N50\tAverage_Gene_Length\tGenome_Size\tGC_Content\tTotal_Coding_Sequences\tTotal_Contigs\tMax_Contig_Length\tAdditional_Notes\n"
        f"SemiBin2_1088\t95.2\t0.5\tGB\t11\t0.90\t{len(s_comp_core)}\t300\t{len(s_comp_core)}\t0.5\t24\t1\t{len(s_comp_core)}\tNone\n"
        "SemiBin2_9999\t32.0\t4.5\tGB\t11\t0.85\t10000\t280\t500000\t0.5\t500\t50\t20000\tNone\n"
    )
    (dl / "LR_COMPOST" / "gtdbtk_r220.summary.tsv").write_text(
        "user_genome\tclassification\nSemiBin2_1088\td__Bacteria;p__Bacillota;s__\n"
    )
    with tarfile.open(dl / "LR_COMPOST" / "genomes_MQplus.tar.gz", "w:gz") as tf:
        b = _fa([("ctg_comp_1 circular=true", s_comp_dtr), ("bad_rec", "ACGT123!")]).encode()
        ti = tarfile.TarInfo("genomes_MQplus/SemiBin2_1088.fa")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))

    # 3. LR_ARC: MAGs_sequences.zip + xlsx/docx
    with zipfile.ZipFile(dl / "LR_ARC" / "MAGs_sequences.zip", "w") as zf:
        zf.writestr("FLMW.bin.2.fna", _fa([("arc_ctg1", s_arc_mag)]))
    (dl / "LR_ARC" / "MAG500_Genome_Information.xlsx").write_bytes(b"PK_xlsx")

    # 4. LR_REVIO: 447_LR_MAGs.tar.gz + 141_SR_MAGs.tar.gz
    with tarfile.open(dl / "LR_REVIO" / "447_LR_MAGs.tar.gz", "w:gz") as tf:
        b = _fa([("rev_lr1 circular", s_revio_lr)]).encode()
        ti = tarfile.TarInfo("447_LR_MAGs/RevLR_001.fa")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))
    with tarfile.open(dl / "LR_REVIO" / "141_SR_MAGs.tar.gz", "w:gz") as tf:
        b = _fa([("rev_sr1", s_revio_sr)]).encode()
        ti = tarfile.TarInfo("141_SR_MAGs/RevSR_001.fa")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))

    # 5. RHIZO_HIFI: 4-03_ani95_representative_metadata.tsv + 2-02_mag_metadata.tsv + 2-03_bacterial_MAGs_6505_by_sample.tar.gz
    (dl / "RHIZO_HIFI" / "2-02_mag_metadata.tsv").write_text(
        "mag_id\tsample_id\tcompleteness\tcontamination\tcircular\tcontig_count\taverage_depth\tgenome_size_bp\tgc_content\tgtdb_taxonomy\tncbi_genome_accession\tmimag_high_quality\n"
        f"PH1_complete.504\tPH1\t100.0\t0.1\tyes\t1\t15.0\t{len(s_rhizo_rep)}\t0.37\td__Bacteria;p__Patescibacteria;c__Paceibacteria;s__\tJCAVYB000000000\t1\n"
        f"NH2_semibin2.304\tNH2\t78.0\t1.5\tno\t5\t9.0\t{len(s_rhizo_nonrep)}\t0.37\td__Bacteria;p__Patescibacteria;c__Paceibacteria;s__\t\t0\n"
    )
    (dl / "RHIZO_HIFI" / "4-03_ani95_representative_metadata.tsv").write_text(
        "ani95_cluster_id\tdrep_secondary_cluster\trepresentative_mag_id\tdrep_winner_score\tcluster_size\tn_samples\tmag_id\tsample_id\tcompleteness\tcontamination\tcircular\tcontig_count\taverage_depth\tgenome_size_bp\tgc_content\tgtdb_taxonomy\tncbi_genome_accession\n"
        f"ANI95_00001\t1_1\tPH1_complete.504\t102.5\t2\t2\tPH1_complete.504\tPH1\t100.0\t0.1\tyes\t1\t15.0\t{len(s_rhizo_rep)}\t0.37\td__Bacteria;p__Patescibacteria;c__Paceibacteria;s__\tJCAVYB000000000\n"
    )
    with tarfile.open(dl / "RHIZO_HIFI" / "2-03_bacterial_MAGs_6505_by_sample.tar.gz", "w:gz") as tf:
        for path_in_tar, seq in (
            ("PH1/PH1_complete.504.fa", s_rhizo_rep),
            ("NH2/NH2_semibin2.304.fa", s_rhizo_nonrep),
        ):
            b = _fa([(Path(path_in_tar).stem + "_c1", seq)]).encode()
            ti = tarfile.TarInfo(path_in_tar)
            ti.size = len(b)
            tf.addfile(ti, io.BytesIO(b))

    # 6. SOIL_TBP_ONT: 563_contiguous_metagenomic_genomes.tar.gz + genomes_of_30_isolates.tar.gz (+ antiSMASH zip skipped)
    with tarfile.open(dl / "SOIL_TBP_ONT" / "563_contiguous_metagenomic_genomes.tar.gz", "w:gz") as tf:
        b = _fa([("contig_100327", s_soil_mag)]).encode()
        ti = tarfile.TarInfo("563_contiguous_metagenomic_genomes/contig_100327.fasta")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))
    with tarfile.open(dl / "SOIL_TBP_ONT" / "genomes_of_30_isolates.tar.gz", "w:gz") as tf:
        b = _fa([("iso_00_c1", s_soil_iso)]).encode()
        ti = tarfile.TarInfo("genomes_of_30_isolates/soil_isolate_00.fna")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))
    with zipfile.ZipFile(dl / "SOIL_TBP_ONT" / "338_NRPS_assemblies.zip", "w") as zf:
        zf.writestr("contig_100327.region001.gbk", "LOCUS       contig_100327\n//\n")
        zf.writestr("html/index.html", "<html></html>")

    # 7. SCHONBUCH_ONT: MAGs.zip + xlsx
    with zipfile.ZipFile(dl / "SCHONBUCH_ONT" / "MAGs.zip", "w") as zf:
        zf.writestr("MAGs/", "")
        zf.writestr("MAGs/all_combined_magscot_cleanbin_000001.fasta", _fa([("schon_c1", s_schon_mag)]))
    (dl / "SCHONBUCH_ONT" / "Ultra_Deep_Soil_MAGs.xlsx").write_bytes(b"PK_xlsx")

    # 8. MLW_CMAG: fasta_986_cMAGs_.taz.gz (with ._ macOS forks) + Hsap_circ_contigs_47_assemblies.tar + CSVs
    with tarfile.open(dl / "MLW_CMAG" / "fasta_986_cMAGs_.taz.gz", "w:gz") as tf:
        mac = b"\x00\x05\x16\x07mac"
        ti_m = tarfile.TarInfo("fasta_986/._Hsap_meta_d5_complete.50.fa")
        ti_m.size = len(mac)
        tf.addfile(ti_m, io.BytesIO(mac))
        b = _fa([("contig_1904", s_mlw_cmag)]).encode()
        ti = tarfile.TarInfo("fasta_986/Hsap_meta_d5_complete.50.fa")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))
    with tarfile.open(dl / "MLW_CMAG" / "Hsap_circ_contigs_47_assemblies.tar", "w") as tf:
        # Contains exact duplicate of s_mlw_cmag (DEC-27 collapse) + 1 novel circular contig s_mlw_circ_extra
        b = _fa([("d5_dup_ctg", s_mlw_cmag), ("E4_ctg108213_42x_c", s_mlw_circ_extra)]).encode()
        ti = tarfile.TarInfo("Hsap_circ_contigs_47_assemblies/Hsap_meta_D5.v1.metamdbg_hybrid.circular_ctgs.fasta")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))
    (dl / "MLW_CMAG" / "Table_S30_virus_contig_metadata.csv").write_text(
        "contig_name,GROUP,vir_contig,vOTU\nE4_ctg108213_42x_c,E4,E4_ctg108213_42x_c|provirus_1_100,vOTU_1\n"
    )

    # 9. BBMO_HIFI: individual .fa files (circular + linear)
    (dl / "BBMO_HIFI" / "BL_pooled_bin.circ.35.fa").write_text(_fa([("s24437.ctg027869c", s_bbmo_circ)]))
    (dl / "BBMO_HIFI" / "BL_0902_bin.full.136.fa").write_text(_fa([("s11.ctg000012l", s_bbmo_lin)]))

    # 10. EMCG_MAR: cSAGs.zip (prok), emSAGs.zip (prok), vSAGs.zip (virus!)
    with zipfile.ZipFile(dl / "EMCG_MAR" / "cSAGs.zip", "w") as zf:
        zf.writestr("__MACOSX/cSAGs/._SCGC_AM-515-D14.fasta.gz", b"mac")
        zf.writestr("cSAGs/SCGC_AM-515-D14.fasta.gz", _gz_bytes(_fa([("csag_1", s_emcg_csag)])))
    with zipfile.ZipFile(dl / "EMCG_MAR" / "emSAGs.zip", "w") as zf:
        zf.writestr("emSAGs/SCGC_Capsule1_00191303.fasta.gz", _gz_bytes(_fa([("emsag_1", s_emcg_emsag)])))
    with zipfile.ZipFile(dl / "EMCG_MAR" / "vSAGs.zip", "w") as zf:
        zf.writestr("vSAGs/SCGC_AM-528-F15.fasta.gz", _gz_bytes(_fa([("vsag_1", s_emcg_vsag)])))

    idx = tmp_path / "index_lr3"
    _write_r232_index(idx)

    owner_jgiug1 = tmp_path / "owners_lr3" / "JGIUG1"
    owner_jgiug1.mkdir(parents=True)
    (owner_jgiug1 / "genomes.json").write_text(json.dumps([{"contig_uids": [cuid(s_arc_mag)]}]))

    unrelayed = [
        {"subcohort": "LR_COMPOST", "member": "contigs.fasta.gz", "bytes": 17140020923,
         "sha256": "d96c36b9a2a177e3f4d5b8bce8597a6b14ca4eaddbd68748d66c4a575d5b36d2",
         "reason": "lr_compost_redundant_unbinned_coassembly_deferred"},
    ]

    return {
        "dirs": {s: [dl / s] for s in subs},
        "emerge_novel_tsv": novel_tsv,
        "index_dir": idx,
        "owners": {"JGIUG1": owner_jgiug1},
        "unrelayed": unrelayed,
        "seqs": {
            "em_hq": s_em_hq, "em_lr_mq": s_em_lr_mq, "em_ill_mq": s_em_ill_mq, "em_not_novel": s_em_not_novel,
            "comp_core": s_comp_core, "arc_mag": s_arc_mag, "revio_lr": s_revio_lr, "revio_sr": s_revio_sr,
            "rhizo_rep": s_rhizo_rep, "rhizo_nonrep": s_rhizo_nonrep,
            "soil_mag": s_soil_mag, "soil_iso": s_soil_iso, "schon_mag": s_schon_mag,
            "mlw_cmag": s_mlw_cmag, "mlw_circ_extra": s_mlw_circ_extra,
            "bbmo_circ": s_bbmo_circ, "bbmo_lin": s_bbmo_lin,
            "emcg_csag": s_emcg_csag, "emcg_emsag": s_emcg_emsag, "emcg_vsag": s_emcg_vsag,
        },
    }


def test_lr3_stage_emerge_allowlist_ten_subcohorts_dec65_virus_vsag_split_and_s2_check(tmp_path: Path):
    mod = _mod()
    fx = _build_lr3_fixture(tmp_path)

    # Case A: single stage LR3
    rep = mod.stage_lr3(
        fx["dirs"], fx["emerge_novel_tsv"], fx["index_dir"],
        tmp_path / "meta_lr3", tmp_path / "fasta_lr3",
        root=None, root_stages=(), owner_inputs=fx["owners"], later_inputs={},
        inputs_home=Path("/tmp/if2453/s2/inputs"), work=tmp_path / "work_lr3",
        emerge_hq_and_lr_only=True, max_stage_new_bp=40_000_000_000,
        unrelayed_entries=fx["unrelayed"],
    )
    assert rep["stages_written"] == ["LR3"]
    assert rep["emerge_staged"] == 2
    assert rep["emerge_deferred_mq"] == 1
    assert rep["emerge_non_allowlist_skipped"] == 1
    assert rep["rhizo_staged_reps"] == 1
    assert rep["rhizo_deferred_nonreps"] == 1

    meta = tmp_path / "meta_lr3" / "LR3"
    # Under 64 MiB: nothing written onto /stor (fasta_lr3)
    fa_dir = tmp_path / "fasta_lr3" / "LR3"
    assert not fa_dir.exists() or list(fa_dir.iterdir()) == []

    genomes = json.loads((meta / "genomes.json").read_text())
    s = fx["seqs"]
    by_cu = {g["contig_uids"][0]: g for g in genomes}

    # EMERGE: HQ + LR MQ staged; Illumina MQ deferred; non-novel excluded
    assert cuid(s["em_hq"]) in by_cu
    assert cuid(s["em_lr_mq"]) in by_cu
    assert cuid(s["em_ill_mq"]) not in by_cu
    assert cuid(s["em_not_novel"]) not in by_cu

    # RHIZO_HIFI: ANI95 rep staged (code 25!), non-rep strain deferred
    assert by_cu[cuid(s["rhizo_rep"])]["genetic_code"] == 25
    assert cuid(s["rhizo_nonrep"]) not in by_cu

    # SCHONBUCH_ONT: code 4 MAG detected!
    assert by_cu[cuid(s["schon_mag"])]["genetic_code"] == 4

    # LR_COMPOST: 45 bp exact DTR trimmed & circular; non-IUPAC bad_rec rejected to left_out.tsv; redistributable=False
    assert by_cu[cuid(s["comp_core"])]["circular"] == [cuid(s["comp_core"])]
    assert by_cu[cuid(s["comp_core"])]["assembly_quality"] == "complete"
    objs = {Path(o["path"]).name: o for o in json.loads((meta / "objects.json").read_text())}
    assert objs["lr3_compost.fna.gz"]["redistributable"] is False
    assert objs["lr3_open.fna.gz"]["redistributable"] is True

    # EMCG_MAR: vSAGs.zip staged as kind="virus", cSAGs/emSAGs as kind="prokaryote"
    assert by_cu[cuid(s["emcg_vsag"])]["kind"] == "virus"
    assert by_cu[cuid(s["emcg_csag"])]["kind"] == "prokaryote"
    assert by_cu[cuid(s["emcg_emsag"])]["kind"] == "prokaryote"

    # Deferred table records Illumina MQ EMERGE + non-rep RHIZO_HIFI
    def_rows = _rows(Path(rep["deferred_tsv_gz"]))
    def_ids = {r["genome_id"] for r in def_rows}
    assert {"3300048784_14", "NH2_semibin2.304"} <= def_ids

    # JGIUG1 ownership recorded
    assert rep["stages"]["LR3"]["held_by"] == {"JGIUG1": 1}

    chk = subprocess.run(
        [sys.executable, str(BSP / "s2_check_inputs.py"), "LR3",
         str(meta / "genomes.json"), str(meta / "objects_staging.json")],
        capture_output=True, text=True, check=False,
    )
    assert chk.returncode == 0, chk.stdout + chk.stderr
    assert json.loads(chk.stdout)["problems"] == []

    # Case B: deterministic split into LR3A + LR3B under small max_stage_new_bp (2 workers vs 1 worker)
    rep_2w = mod.stage_lr3(
        fx["dirs"], fx["emerge_novel_tsv"], fx["index_dir"],
        tmp_path / "meta_lr3_2w", tmp_path / "fasta_lr3_2w",
        root=None, root_stages=(), owner_inputs=fx["owners"], later_inputs={},
        inputs_home=Path("/tmp/if2453/s2/inputs"), work=tmp_path / "work_lr3_2w",
        emerge_hq_and_lr_only=True, max_stage_new_bp=220_000, workers=2,
    )
    rep_1w = mod.stage_lr3(
        fx["dirs"], fx["emerge_novel_tsv"], fx["index_dir"],
        tmp_path / "meta_lr3_1w", tmp_path / "fasta_lr3_1w",
        root=None, root_stages=(), owner_inputs=fx["owners"], later_inputs={},
        inputs_home=Path("/tmp/if2453/s2/inputs"), work=tmp_path / "work_lr3_1w",
        emerge_hq_and_lr_only=True, max_stage_new_bp=220_000, workers=1,
    )
    assert rep_2w["stages_written"] == ["LR3A", "LR3B"]
    for st_name in ("LR3A", "LR3B"):
        s2 = {k: v for k, v in rep_2w["stages"][st_name]["sha256"].items() if k != "objects_staging.json"}
        s1 = {k: v for k, v in rep_1w["stages"][st_name]["sha256"].items() if k != "objects_staging.json"}
        assert s2 == s1
        m_st = tmp_path / "meta_lr3_2w" / st_name
        chk_st = subprocess.run(
            [sys.executable, str(BSP / "s2_check_inputs.py"), st_name,
             str(m_st / "genomes.json"), str(m_st / "objects_staging.json")],
            capture_output=True, text=True, check=False,
        )
        assert chk_st.returncode == 0, chk_st.stdout + chk_st.stderr
        assert json.loads(chk_st.stdout)["problems"] == []


# ==================================================================================================================
# 4. Stage LR4WW (MIDAS_LR species reps + MFD_LR + WWV1 DNA/RNA/AA separation + WWB_HIC MAGs & >=5kb metagenomes)
# ==================================================================================================================


def _build_lr4ww_fixture(tmp_path: Path) -> dict:
    dl = tmp_path / "dl_lr4ww"
    for sub in ("MIDAS_LR", "MFD_LR", "WWV1", "WWB_HIC/assemblies", "WWB_HIC_CSV"):
        (dl / sub).mkdir(parents=True)

    s_midas_rep = synth_coding_genome(1101, n_genes=24, codons_per_gene=320)
    s_midas_strain = s_midas_rep[:-120] + "ACGT" * 30  # close conspecific strain in same 1-species genus
    s_mfd_keep = synth_coding_genome(1102, n_genes=24, codons_per_gene=320, tga_every=16, tgg_every=90)  # code 25!
    s_mfd_lr2_dup = synth_coding_genome(1103, n_genes=24, codons_per_gene=320)
    s_wwv_mag_c1 = synth_coding_genome(1104, n_genes=14, codons_per_gene=300)
    s_wwv_mag_c2 = synth_coding_genome(1105, n_genes=12, codons_per_gene=300)
    s_wwv_votu_core = synth_coding_genome(1106, n_genes=8, codons_per_gene=220)
    s_wwv_votu_dtr = s_wwv_votu_core + s_wwv_votu_core[:40]  # 40 bp exact viral DTR
    s_wwv_rna = synth_coding_genome(1107, n_genes=4, codons_per_gene=200)
    s_wwb_mag_long = synth_coding_genome(1108, n_genes=20, codons_per_gene=300)
    s_wwb_mag_short = "ACGT" * 600  # 2,400 bp contig inside a binned MAG -> MUST BE KEPT WHOLE (DEC-60 (1))!
    s_wwb_metag_long = synth_coding_genome(1109, n_genes=8, codons_per_gene=250)  # > 5 kb -> staged
    s_wwb_metag_short = "ACGT" * 800  # 3,200 bp < 5 kb in unbinned metagenome -> DROPPED (DEC-60 (1))!

    # 1. MIDAS_LR: 1 genus with species_count=1 and 2 HQ MAGs -> 1 rep selected, 1 strain deferred
    (dl / "MIDAS_LR" / "midas_core_genera_hqmag_summary.tsv").write_text(
        "gtdb_genus\thq_mag_count\thq_mag_ids\tgenus_representative_mag_id\tspecies_count\n"
        "PHOS-HE28\t2\t028-AU-34.bin.c.1,001-SG-02.bin.1.223\t028-AU-34.bin.c.1.fa\t1\n"
    )
    with tarfile.open(dl / "MIDAS_LR" / "midas_core_genera_hqmag.tar.gz", "w:gz") as tf:
        for mname, seq in (
            ("hqmags/028-AU-34.bin.c.1.fa", s_midas_rep),
            ("hqmags/001-SG-02.bin.1.223.fa", s_midas_strain),
        ):
            b = _fa([(Path(mname).stem + "_ctg1", seq)]).encode()
            ti = tarfile.TarInfo(mname)
            ti.size = len(b)
            tf.addfile(ti, io.BytesIO(b))
    (dl / "MIDAS_LR" / "midas_core_genera_hqmag_proteins.faa").write_text(">prot1\nMEFILPQ*\n")

    # 2. MFD_LR: MFD-LR-drep.tar.gz (1 novel CPR MAG + 1 LR2 containment duplicate)
    with tarfile.open(dl / "MFD_LR" / "MFD-LR-drep.tar.gz", "w:gz") as tf:
        for mname, seq in (
            ("MFD_LR/MFD001.bin.c.1.fa", s_mfd_keep),
            ("MFD_LR/MFD002.bin.1.9.fa", s_mfd_lr2_dup),
        ):
            b = _fa([(Path(mname).stem + "_c1", seq)]).encode()
            ti = tarfile.TarInfo(mname)
            ti.size = len(b)
            tf.addfile(ti, io.BytesIO(b))

    # 3. WWV1: AS_MAGs.fa (prok bins) + AS_vOTUs.fa (DNA viruses) + WVDB_v1.0.fasta (RNA -> C-50) + AS_vPCs.fa / RdRp.faa (AA -> skip)
    (dl / "WWV1" / "AS_MAGs.fa").write_text(_fa([
        ("Argentina_BA_MSA_bin_10_1236", s_wwv_mag_c1),
        ("Argentina_BA_MSA_bin_10_671035", s_wwv_mag_c2),
    ]))
    (dl / "WWV1" / "AS_vOTUs.fa").write_text(_fa([
        ("Argentina_BA_MSA_1002355||full", s_wwv_votu_dtr),
    ]))
    (dl / "WWV1" / "WVDB_v1.0.fasta").write_text(_fa([
        ("44_20241210_S3_645327", s_wwv_rna),
    ]))
    (dl / "WWV1" / "WVDB_v1.0_annotations.tsv").write_text("contig\tRealm_gNd\n44_20241210_S3_645327\tRiboviria\n")
    (dl / "WWV1" / "AS_vPCs.fa").write_text(">Argentina_BA_MSA_1002355||full_1 # 2 # 187 # -1 # ID=1_1\nMEFILPQ*\n")
    (dl / "WWV1" / "RdRp_CAB_v1.faa").write_text(">rdrp1\nMEFILPQ*\n")
    (dl / "WWV1" / "mOTU_table.xlsx").write_bytes(b"PK_xlsx")

    # 4. WWB_HIC: PRJNA974210 (binned MAGs, kept whole) + PRJNA1295499 (unbinned wastewater metagenomes, >= 5 kb filter)
    (dl / "WWB_HIC" / "MANIFEST_WWB_HIC_PRJNA974210.tsv").write_text(
        "stage\tbioproject\taccession\torganism_name\tbase_count\tassembly_level\turl\n"
        f"WWB_HIC\tPRJNA974210\tGCA_041389005.1\tMinisyncoccota bacterium (bacteria)\t{len(s_wwb_mag_long) + len(s_wwb_mag_short)}\tContig\thttps://ftp.ncbi.nlm.nih.gov/a\n"
    )
    (dl / "WWB_HIC" / "MANIFEST_WWB_HIC_PRJNA1295499.tsv").write_text(
        "stage\tbioproject\taccession\torganism_name\tbase_count\tassembly_level\turl\n"
        f"WWB_HIC\tPRJNA1295499\tGCA_054403115.1\twastewater metagenome (metagenomes)\t{len(s_wwb_metag_long) + len(s_wwb_metag_short)}\tContig\thttps://ftp.ncbi.nlm.nih.gov/b\n"
    )
    (dl / "WWB_HIC" / "assemblies" / "GCA_041389005.1_genomic.fna.gz").write_bytes(_gz_bytes(_fa([
        ("JBFAAA010000001.1 MAG contig 1", s_wwb_mag_long),
        ("JBFAAA010000002.1 MAG contig 2 short", s_wwb_mag_short),
    ])))
    (dl / "WWB_HIC" / "assemblies" / "GCA_054403115.1_genomic.fna.gz").write_bytes(_gz_bytes(_fa([
        ("JBFBBB010000001.1 wastewater contig >=5kb", s_wwb_metag_long),
        ("JBFBBB010000002.1 wastewater contig <5kb", s_wwb_metag_short),
    ])))
    (dl / "WWB_HIC_CSV" / "ALL_CITIES_anonymized.csv").write_text("Bin,Plasmid_ID\nBIN0001,k101_1\n")

    idx = tmp_path / "index_lr4"
    _write_r232_index(idx)

    return {
        "dirs": {
            "MIDAS_LR": [dl / "MIDAS_LR"],
            "MFD_LR": [dl / "MFD_LR"],
            "WWV1": [dl / "WWV1"],
            "WWB_HIC": [dl / "WWB_HIC", dl / "WWB_HIC_CSV"],
        },
        "index_dir": idx,
        "seqs": {
            "midas_rep": s_midas_rep, "midas_strain": s_midas_strain,
            "mfd_keep": s_mfd_keep, "mfd_lr2_dup": s_mfd_lr2_dup,
            "wwv_mag_c1": s_wwv_mag_c1, "wwv_mag_c2": s_wwv_mag_c2,
            "wwv_votu_core": s_wwv_votu_core, "wwv_rna": s_wwv_rna,
            "wwb_mag_long": s_wwb_mag_long, "wwb_mag_short": s_wwb_mag_short,
            "wwb_metag_long": s_wwb_metag_long, "wwb_metag_short": s_wwb_metag_short,
        },
    }


def test_lr4ww_stage_wwv1_realms_midas_species_reps_wwb_hic_5kb_and_s2_check(tmp_path: Path):
    mod = _mod()
    fx = _build_lr4ww_fixture(tmp_path)
    s = fx["seqs"]

    # Simulate MFD002.bin.1.9 cut as >=99.5% LR2 containment duplicate
    containment_cuts = {"MFD002.bin.1.9": ("LR2:Singleton_WWTP_01", 99.85, 98.4)}

    rep = mod.stage_lr4ww(
        fx["dirs"], fx["index_dir"], tmp_path / "meta_ww", tmp_path / "fasta_ww",
        root=None, root_stages=(), owner_inputs={}, later_inputs={},
        inputs_home=Path("/tmp/if2453/s2/inputs"), work=tmp_path / "work_ww",
        containment_cut_ids=containment_cuts, max_stage_new_bp=40_000_000_000,
    )
    assert rep["stages_written"] == ["LR4WW"]
    meta = tmp_path / "meta_ww" / "LR4WW"
    genomes = json.loads((meta / "genomes.json").read_text())

    all_cus = {u for g in genomes for u in g["contig_uids"]}
    by_uids = {tuple(g["contig_uids"]): g for g in genomes}

    # 1. MIDAS_LR: 028-AU-34.bin.c.1 kept; 001-SG-02.bin.1.223 deferred to LR4WW_left_for_later.tsv.gz
    assert cuid(s["midas_rep"]) in all_cus
    assert cuid(s["midas_strain"]) not in all_cus
    def_rows = _rows(Path(rep["deferred_tsv_gz"]))
    assert any(r["genome_id"] == "001-SG-02.bin.1.223" for r in def_rows)

    # 2. MFD_LR: MFD001 kept (code 25!), MFD002 cut as LR2 containment duplicate and recorded in left_out.tsv
    assert by_uids[(cuid(s["mfd_keep"]),)]["genetic_code"] == 25
    assert cuid(s["mfd_lr2_dup"]) not in all_cus

    # 3. WWV1: AS_MAGs.fa 2 contigs grouped into 1 prokaryote MAG bin; AS_vOTUs.fa is kind="virus" with 40 bp DTR trimmed;
    #    WVDB_v1.0.fasta RNA is in left_out.tsv for C-50; AS_vPCs.fa + RdRp.faa are in skipped_members.tsv!
    as_mag_key = (cuid(s["wwv_mag_c1"]), cuid(s["wwv_mag_c2"]))
    assert as_mag_key in by_uids
    assert by_uids[as_mag_key]["kind"] == "prokaryote"
    votu_key = (cuid(s["wwv_votu_core"]),)
    assert votu_key in by_uids
    assert by_uids[votu_key]["kind"] == "virus"
    assert by_uids[votu_key]["circular"] == [cuid(s["wwv_votu_core"])]
    assert cuid(s["wwv_rna"]) not in all_cus

    left = _rows(meta / "left_out.tsv")
    left_reasons = {r["reason"] for r in left}
    assert "wwv1_rna_virus_for_c50" in left_reasons
    assert "lr2_or_midas_995_containment_duplicate" in left_reasons

    skipped = _rows(meta / "skipped_members.tsv")
    skipped_members = {r["member"] for r in skipped}
    assert "AS_vPCs.fa" in skipped_members
    assert "RdRp_CAB_v1.faa" in skipped_members
    assert "ALL_CITIES_anonymized.csv" in skipped_members

    # 4. WWB_HIC: PRJNA974210 MAG keeps BOTH long and <5 kb contigs whole; PRJNA1295499 metagenome keeps >=5 kb and drops <5 kb!
    wwb_mag_key = (cuid(s["wwb_mag_long"]), cuid(s["wwb_mag_short"]))
    assert wwb_mag_key in by_uids
    assert cuid(s["wwb_metag_long"]) in all_cus
    assert cuid(s["wwb_metag_short"]) not in all_cus

    # r232_status.tsv records GCA_041389005.1 in GTDB + GlobDB r232 without removing it
    st_rows = {r["accession"]: r for r in _rows(meta / "r232_status.tsv") if r["accession"]}
    assert st_rows["GCA_041389005.1"]["r232_status"] == "in_gtdb_and_globdb_r232"

    chk = subprocess.run(
        [sys.executable, str(BSP / "s2_check_inputs.py"), "LR4WW",
         str(meta / "genomes.json"), str(meta / "objects_staging.json")],
        capture_output=True, text=True, check=False,
    )
    assert chk.returncode == 0, chk.stdout + chk.stderr
    assert json.loads(chk.stdout)["problems"] == []

    # Deterministic multi-slice split into LR4WWA + LR4WWB + LR4WWC under tight cap
    rep_split = mod.stage_lr4ww(
        fx["dirs"], fx["index_dir"], tmp_path / "meta_ww_s", tmp_path / "fasta_ww_s",
        root=None, root_stages=(), owner_inputs={}, later_inputs={},
        inputs_home=Path("/tmp/if2453/s2/inputs"), work=tmp_path / "work_ww_s",
        containment_cut_ids=containment_cuts, max_stage_new_bp=45_000, workers=2,
    )
    assert rep_split["stages_written"] == ["LR4WWA", "LR4WWB", "LR4WWC"]
    for st_name in rep_split["stages_written"]:
        m_st = tmp_path / "meta_ww_s" / st_name
        chk_st = subprocess.run(
            [sys.executable, str(BSP / "s2_check_inputs.py"), st_name,
             str(m_st / "genomes.json"), str(m_st / "objects_staging.json")],
            capture_output=True, text=True, check=False,
        )
        assert chk_st.returncode == 0, chk_st.stdout + chk_st.stderr
        assert json.loads(chk_st.stdout)["problems"] == []


def test_lr4ww_skani_containment_against_lr2_and_midas(tmp_path: Path):
    if shutil.which("skani") is None:
        pytest.skip("skani is not on PATH (GitHub Actions, or the tools-hidden run)")
    mod = _mod()
    fx = _build_lr4ww_fixture(tmp_path)
    lr2_meta = tmp_path / "ref_LR2"
    lr2_meta.mkdir()
    lr2_fa = tmp_path / "lr2_ref.fna"
    dup_seq = fx["seqs"]["mfd_lr2_dup"]
    lr2_fa.write_text(_fa([("lr2_singleton_1", dup_seq)]))
    (lr2_meta / "records.tsv").write_text(f"genome\tcontig_uid\nSingleton_WWTP_01\t{cuid(dup_seq)}\n")

    res = mod.lr2_containment_check(
        {"MFD_LR": fx["dirs"]["MFD_LR"]},
        lr2_meta,
        [lr2_fa],
        tmp_path / "containment_out",
        threads=1,
    )
    assert "MFD002.bin.1.9" in res["cut_ids"]
    assert "MFD001.bin.c.1" not in res["cut_ids"]

    # Verify stage_ani (both cache populate and cache reuse) records >=96% matches without removing genomes
    mod.stage_lr4ww(
        fx["dirs"], fx["index_dir"], tmp_path / "meta_ani", tmp_path / "fasta_ani",
        root=None, root_stages=(), owner_inputs={}, later_inputs={},
        inputs_home=Path("/tmp/if2453/s2/inputs"), work=tmp_path / "work_ani",
    )
    meta_ww = tmp_path / "meta_ani" / "LR4WW"
    ww_fas = [Path(o["path"]) for o in json.loads((meta_ww / "objects_staging.json").read_text())]
    rcache = tmp_path / "ref_cache"
    ani1 = mod.stage_ani(
        meta_ww, ww_fas, tmp_path / "ani_out1",
        whole={"LR2": (lr2_meta, [lr2_fa])}, threads=1, ref_cache_dir=rcache,
    )
    ani2 = mod.stage_ani(
        meta_ww, ww_fas, tmp_path / "ani_out2",
        whole={"LR2": (lr2_meta, [lr2_fa])}, threads=1, ref_cache_dir=rcache,
    )
    assert ani1["groups"]["LR2"]["cached"] is False
    assert ani2["groups"]["LR2"]["cached"] is True
    assert ani1["meet"] == ani2["meet"] == 1
    assert (tmp_path / "ani_out1" / "ani_hits.tsv").read_text() == (tmp_path / "ani_out2" / "ani_hits.tsv").read_text()


# ==================================================================================================================
# 5. Conf templates (LR3 / LR3A+LR3B and LR4WW / LR4WWA+LR4WWB[+LR4WWC])
# ==================================================================================================================


def test_stage_est_conf_synthetic_tree_and_shipped_templates(tmp_path: Path):
    est = _load("stage_est", "stage_est.py")
    note_rel = NOTE
    note_file = tmp_path / note_rel
    note_file.parent.mkdir(parents=True, exist_ok=True)
    h_g = "1" * 64
    h_o = "2" * 64
    h_f = "3" * 64
    note_file.write_text(f"# Synthetic C-90 note\n{h_g}\n{h_o}\n{h_f}\n", encoding="utf-8")
    (tmp_path / "planning" / "DECISIONS.md").write_text("| DEC-88 | ok |\n", encoding="utf-8")

    for st, after in (("LR3A", "BBSAG1"), ("LR4WW", "LR3A")):
        syn_conf = tmp_path / f"{st}.conf"
        syn_conf.write_text(
            f"STAGE={st}\n"
            f"NOTE={note_rel}\n"
            f"INPUTS=/tmp/if2453/s2/inputs/{st}\n"
            f"SUM={h_g} genomes.json\n"
            f"SUM={h_o} objects.json\n"
            f"SUM={h_f} {st.lower()}_genomes.fna.gz\n"
            "DEPTH=called\n"
            "CRISPR=yes\n"
            f"AFTER={after}\n"
            f"EXPECT=held_by P1 2 {note_rel}\n",
            encoding="utf-8",
        )
        c_syn = est.read_conf(syn_conf, st, tree=tmp_path)
        assert c_syn.crispr is True and c_syn.depth == "called"
        rc_syn = subprocess.run(
            [sys.executable, "-I", str(BSP / "stage_est.py"), "conf", str(syn_conf), "--stage", st, "--tree", str(tmp_path)],
            capture_output=True, text=True, check=False,
        )
        assert rc_syn.returncode == 0, rc_syn.stdout + rc_syn.stderr

    shipped = [
        s for s in ("LR3", "LR3A", "LR3B", "LR4WW", "LR4WWA", "LR4WWB", "LR4WWC")
        if (TEMPLATES / f"{s}.conf").is_file()
    ]
    for st in shipped:
        tpl = TEMPLATES / f"{st}.conf"
        c = est.read_conf(tpl, st, tree=None)
        assert c.crispr is True
        assert str(c.inputs) == f"/tmp/if2453/s2/inputs/{st}"
        assert c.min_contig_len is None
        assert NOTE in c.notes
        assert c.depth == "called" and c.library is None
        sum_names = {n for _, n in c.sums}
        assert {"genomes.json", "objects.json"} < sum_names
        for _, (n, _) in c.expect.items():
            assert n > 0
        rc = subprocess.run(
            [sys.executable, "-I", str(BSP / "stage_est.py"), "conf", str(tpl), "--stage", st],
            capture_output=True, text=True, check=False,
        )
        assert rc.returncode == 0, rc.stdout + rc.stderr
