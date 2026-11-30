"""Card C-91 (DEC-60, DEC-65, DEC-69, DEC-80, DEC-84 (2), DEC-88, DEC-95): stage tower-landed non-human
holobiont (`HOLOB1`) and plant/invertebrate symbiont (`SYMPLNT1`) cohorts for `r26.12.2`.

Independent oracles in this file (all fixtures constructed in `tmp_path` only):
- `contig_uid` and `genome_uid` computed directly via `blake3`;
- synthetic coding sequences generated from an independent sense-codon pool with planted internal
  `TGA` codons (`code 4` Trp vs `code 25` Gly) and standard `code 11` controls, including `< 5 kb`
  contigs inside miniature endosymbiont assemblies (`AZOAMIC_SYM`, `PROT_FUNG_SYM1`, `TERMITE1`, `SYM3`);
- hand-constructed `.tar.gz`, `.tar.xz`, plain `.tar`, `.zip`, `.fna.gz`, plain `.fasta`, Prodigal `-d`
  `.ffn` dumps, `.faa` proteomes, macOS `__MACOSX`/`._*` forks, `.xlsx` metadata, and Parquet `r232_index` tables;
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

pytestmark = pytest.mark.covers("C-91")

BSP = Path(__file__).resolve().parents[2] / "scripts" / "stress" / "build_stage_pod"
TEMPLATES = BSP / "stages" / "templates"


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
    return _load("c91_holob1_symplnt1_inputs", "c91_holob1_symplnt1_inputs.py")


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
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _make_minimal_xlsx(sheet_rows: list[list[str]]) -> bytes:
    """Construct a minimal valid OpenXML `.xlsx` workbook in memory for synthetic metadata tests."""
    content_types = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        '<Override PartName="/xl/workbook.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
        '<Override PartName="/xl/worksheets/sheet1.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
        "</Types>"
    )
    rels = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" '
        'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" '
        'Target="xl/workbook.xml"/>'
        "</Relationships>"
    )
    wb = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
        '<sheets><sheet name="Sheet1" sheetId="1" r:id="rId1"/></sheets>'
        "</workbook>"
    )
    wb_rels = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" '
        'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" '
        'Target="worksheets/sheet1.xml"/>'
        "</Relationships>"
    )
    row_xml: list[str] = []
    for r_idx, row in enumerate(sheet_rows, start=1):
        cells: list[str] = []
        for c_idx, val in enumerate(row):
            col_let = chr(ord("A") + c_idx)
            esc = (
                str(val)
                .replace("&", "&amp;")
                .replace("<", "&lt;")
                .replace(">", "&gt;")
            )
            cells.append(f'<c r="{col_let}{r_idx}" t="inlineStr"><is><t>{esc}</t></is></c>')
        row_xml.append(f'<row r="{r_idx}">{"".join(cells)}</row>')
    sheet = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        f'<sheetData>{"".join(row_xml)}</sheetData>'
        "</worksheet>"
    )
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("[Content_Types].xml", content_types)
        zf.writestr("_rels/.rels", rels)
        zf.writestr("xl/workbook.xml", wb)
        zf.writestr("xl/_rels/workbook.xml.rels", wb_rels)
        zf.writestr("xl/worksheets/sheet1.xml", sheet)
    return buf.getvalue()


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
    codons_per_gene: int = 320,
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
        ("GCA_965295475", "GCA_965295475", True, "GCA_965295475", "s__Clostridia sp965295475"),
        ("GCA_963678175", "GCA_963678175", False, "GCA_963678171", "s__Labilibaculum euxinicum"),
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
            "globdb_id": ["GCA_963678175"],
            "insdc_accession": ["GCA_963678175"],
            "original_id": [None],
            "cluster_id": [None],
        }),
        d / "globdb_r232.parquet",
    )


# ==================================================================================================================
# 1. Streaming archive census & magic-byte detection
# ==================================================================================================================


def test_magic_bytes_and_streaming_archive_census(tmp_path: Path):
    mod = _mod()
    gz_fna = tmp_path / "crvc.fna.gz"
    gz_fna.write_bytes(_gz_bytes(_fa([("v1 circular", "ACGTACGT" * 30)])))
    bz_tbl = tmp_path / "humann_profile.tsv.bz2"
    bz_tbl.write_bytes(bz2.compress(b"# Pathway\tSample1\nUNMAPPED\t0.5\n"))
    xz_tar = tmp_path / "sym.tar.xz"
    tbuf = io.BytesIO()
    with tarfile.open(fileobj=tbuf, mode="w") as tf:
        b = _fa([("s1", "ACGT" * 80)]).encode()
        ti = tarfile.TarInfo("sym/s1.fna")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))
    xz_tar.write_bytes(lzma.compress(tbuf.getvalue()))

    # Plain POSIX tar misnamed .tar.gz must still stream by magic bytes + ustar header
    plain_tar_misnamed = tmp_path / "misnamed.tar.gz"
    pbuf = io.BytesIO()
    with tarfile.open(fileobj=pbuf, mode="w") as tf:
        b = _fa([("p1", "ACGT" * 50)]).encode()
        ti = tarfile.TarInfo("mags/p1.fa")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))
    plain_tar_misnamed.write_bytes(pbuf.getvalue())

    ffn_file = tmp_path / "genes.ffn"
    ffn_file.write_text(
        ">ctg1_1 # 10 # 250 # 1 # ID=1_1;partial=00;start_type=ATG\n"
        "ATGGGAGATGCAGTATCAACAACAAGTAAATAGTATTAA\n"
    )

    zpath = tmp_path / "mixed.zip"
    with zipfile.ZipFile(zpath, "w") as zf:
        zf.writestr("02.SGB collection/", "")
        zf.writestr("__MACOSX/._foo.fa", b"\x00\x05\x16\x07mac")
        zf.writestr("02.SGB collection/.DS_Store", b"\x00\x00\x00\x01Bud1")
        zf.writestr("proteome.faa", ">prot1\nMEFILPQZ*\n")
        zf.writestr("02.SGB collection/bin1.fa", _fa([("c1", "ACGTURYKMSWBDHVN" * 15)]))
        zf.writestr("aln.fa", ">a1\nACGT--ACGT\n")
        zf.writestr("corrupt_iupac.fa", ">b1\nACGT999ACGT\n")

    assert mod.magic_format(gz_fna) == "gzip"
    assert mod.magic_format(bz_tbl) == "bzip2"
    assert mod.magic_format(xz_tar) == "xz"
    assert mod.magic_format(plain_tar_misnamed) == "tar"
    assert mod.magic_format(zpath) == "zip"
    assert mod.magic_format(ffn_file) == "fasta"

    rep = mod.census([gz_fna, bz_tbl, xz_tar, plain_tar_misnamed, ffn_file, zpath])
    assert rep[str(gz_fna)]["dna_records"] == 1
    assert rep[str(bz_tbl)]["dna_records"] == 0
    assert rep[str(xz_tar)]["dna_bases"] == 320
    assert rep[str(plain_tar_misnamed)]["dna_bases"] == 200
    assert rep[str(ffn_file)]["members"][0]["alphabet"] == "prodigal_cds_ffn"

    zmem = {(m["name"], m["alphabet"]) for m in rep[str(zpath)]["members"]}
    assert ("02.SGB collection/", "directory") in zmem
    assert ("__MACOSX/._foo.fa", "macosx") in zmem
    assert ("02.SGB collection/.DS_Store", "macosx") in zmem
    assert ("proteome.faa", "protein") in zmem
    assert ("02.SGB collection/bin1.fa", "dna") in zmem
    assert ("aln.fa", "alignment") in zmem
    assert ("corrupt_iupac.fa", "non_iupac") in zmem


# ==================================================================================================================
# 2. Miniature endosymbiont genetic-code screen (11, 4, 25), <5 kb contig preservation, & 66-stage prefix
# ==================================================================================================================


def test_miniature_endosymbiont_code_screen_11_4_25_and_66_prior_stage_defaults():
    mod = _mod()
    # 13 root + 19 r26.11.4 + 24 r26.12.1 (56 stages) + 10 prior r26.12.2 cohorts = 66 prior stages
    assert len(mod.ROOT_STAGES) == 13
    assert len(mod.R26_11_4_STAGES) == 19
    assert len(mod.R26_12_1_STAGES) == 24
    assert mod.PRIOR_R26_12_2_STAGES == (
        "O4", "GV2", "HROM1", "JGIUG1", "PROMGE1", "BBSAG1", "ARC2", "GHM1", "SEGC1A", "SEGC1B",
    )
    all_prior = (
        set(mod.ROOT_STAGES)
        | set(mod.R26_11_4_STAGES)
        | set(mod.R26_12_1_STAGES)
        | set(mod.PRIOR_R26_12_2_STAGES)
    )
    assert len(all_prior) == 66

    # Miniature endosymbiont assemblies (~12-25 kb total, including <5 kb contigs) across codes 11, 4, and 25
    azo_11_main = synth_coding_genome(911, n_genes=12, codons_per_gene=300, tga_every=0, tgg_every=80).encode()
    azo_11_short = synth_coding_genome(912, n_genes=2, codons_per_gene=220, tga_every=0, tgg_every=80).encode()
    assert len(azo_11_short) < 5_000

    sym_c4_main = synth_coding_genome(904, n_genes=14, codons_per_gene=300, tga_every=65, tgg_every=0).encode()
    sym_c4_short = synth_coding_genome(905, n_genes=2, codons_per_gene=210, tga_every=65, tgg_every=0).encode()
    assert len(sym_c4_short) < 5_000

    term_c25_main = synth_coding_genome(925, n_genes=14, codons_per_gene=300, tga_every=16, tgg_every=90).encode()
    term_c25_short = synth_coding_genome(926, n_genes=2, codons_per_gene=210, tga_every=16, tgg_every=90).encode()
    assert len(term_c25_short) < 5_000

    res_11 = mod.screen_prokaryote_code(
        [azo_11_main, azo_11_short], "Candidatus Azoamicus viridis (g-proteobacteria)"
    )
    res_4 = mod.screen_prokaryote_code(
        [sym_c4_main, sym_c4_short], "Candidatus Stammera sp."
    )
    res_25 = mod.screen_prokaryote_code(
        [term_c25_main, term_c25_short], "Candidatus Saccharimonadota bacterium (bacteria)"
    )
    assert res_11["genetic_code"] == 11
    assert res_4["genetic_code"] == 4
    assert res_25["genetic_code"] == 25

    # Eukaryote classifier distinguishes Candidatus (prokaryote!) from Candida / Saccharomyces / >20 Mb nuclear scaffolds
    assert mod.classify_eukaryote_exclusion("GCA_043390165.1", "Candidatus Azoamicus viridis", 373_572) is None
    assert mod.classify_eukaryote_exclusion("GCA_965240405.1", "Amoebophilaceae bacterium", 899_341) is None
    assert (
        mod.classify_eukaryote_exclusion("CFMD_y1", "d__Eukaryota;k__Fungi;g__Saccharomyces;s__Saccharomyces cerevisiae", 12_100_000)
        == "eukaryote_host_nuclear_contig_c60"
    )
    assert (
        mod.classify_eukaryote_exclusion("CFMD_y2", "Candida albicans isolate F1", 14_300_000)
        == "eukaryote_host_nuclear_contig_c60"
    )
    assert (
        mod.classify_eukaryote_exclusion("HOST_chr1", "unclassified scaffold", 24_500_000)
        == "eukaryote_host_nuclear_contig_c60"
    )


# ==================================================================================================================
# 3. Stage SYMPLNT1: CRBC_ISO bacterial vs phage realm split, <5 kb endosymbiont preservation, euk C-60 exclusion
# ==================================================================================================================


def _build_symplnt1_fixture(tmp_path: Path) -> dict:
    dl = tmp_path / "dl_symplnt1"
    for sub in (
        "CRBC_ISO",
        "DTOL1/assemblies",
        "SYM3",
        "CFMD1",
        "PLNT1/assemblies",
        "PROT_FUNG_SYM1",
        "AZOAMIC_SYM/assemblies",
    ):
        (dl / sub).mkdir(parents=True)

    s_crbc_bac = synth_coding_genome(1001, n_genes=18, codons_per_gene=300)
    s_crvc_core = synth_coding_genome(1002, n_genes=6, codons_per_gene=180)
    s_crvc_dtr = s_crvc_core + s_crvc_core[:45]  # 45 bp exact DTR on root phage -> trimmed & circular (DEC-65 (1))
    s_dtol_11 = synth_coding_genome(1003, n_genes=18, codons_per_gene=300)
    s_dtol_euk = synth_coding_genome(1004, n_genes=10, codons_per_gene=250)
    s_sym3_c4_a = synth_coding_genome(1005, n_genes=16, codons_per_gene=300, tga_every=65, tgg_every=0)
    s_sym3_c4_short = synth_coding_genome(1006, n_genes=2, codons_per_gene=200, tga_every=65, tgg_every=0)  # < 5 kb
    s_cfmd_bac = synth_coding_genome(1007, n_genes=18, codons_per_gene=300)
    s_cfmd_yeast = synth_coding_genome(1008, n_genes=10, codons_per_gene=250)
    s_plnt_bac = synth_coding_genome(1009, n_genes=18, codons_per_gene=300)
    s_prot_main = synth_coding_genome(1010, n_genes=16, codons_per_gene=300)
    s_prot_short = synth_coding_genome(1011, n_genes=2, codons_per_gene=180)  # < 5 kb contig in Mycetohabitans MAG
    s_azo_main = synth_coding_genome(1012, n_genes=16, codons_per_gene=300)
    s_azo_short = synth_coding_genome(1013, n_genes=1, codons_per_gene=260)  # ~800 bp < 5 kb contig in Azoamicus!

    assert len(s_sym3_c4_short) < 5_000
    assert len(s_prot_short) < 5_000
    assert len(s_azo_short) < 5_000

    # 1. CRBC_ISO: bacterial isolates (CRBC_genome.tar.gz -> kind="prokaryote") + root phages (CRVC_genome.fna.gz -> kind="virus")
    # Also includes 1 prophage record in CRVC_genome.fna.gz identical to s_crbc_bac -> realm conflict guard skips duplicate!
    with tarfile.open(dl / "CRBC_ISO" / "CRBC_genome.tar.gz", "w:gz") as tf:
        b = _fa([("crbc_ctg1", s_crbc_bac)]).encode()
        ti = tarfile.TarInfo("CRBC_genome/CRBC0001.fna")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))
    (dl / "CRBC_ISO" / "CRVC_genome.fna.gz").write_bytes(
        _gz_bytes(
            _fa([
                ("CRVC_vOTU_0001", s_crvc_dtr),
                ("CRVC_prophage_dup", s_crbc_bac),
            ])
        )
    )
    (dl / "CRBC_ISO" / "CRBC_metadata.xlsx").write_bytes(
        _make_minimal_xlsx([
            ["Genome_ID", "GTDB_Taxonomy", "Completeness", "Contamination"],
            ["CRBC0001", "d__Bacteria;p__Pseudomonadota;g__Rhizobium;s__Rhizobium leguminosarum", "99.1", "0.4"],
        ])
    )
    (dl / "CRBC_ISO" / "CRVC_metadata.xlsx").write_bytes(
        _make_minimal_xlsx([
            ["vOTU_ID", "CheckV_quality"],
            ["CRVC_vOTU_0001", "Complete"],
        ])
    )

    # 2. DTOL1: 1 prokaryotic cobiont + 1 eukaryotic host/fungal assembly in manifest (must be excluded to left_out.tsv!)
    (dl / "DTOL1" / "MANIFEST_PRJEB43743.tsv").write_text(
        "stage\tbioproject\taccession\torganism_name\tbase_count\tassembly_level\turl\n"
        f"DTOL1\tPRJEB43743\tGCA_963678175.1\tLabilibaculum euxinicum\t{len(s_dtol_11)}\tComplete Genome\thttps://ftp.ncbi.nlm.nih.gov/a\n"
        f"DTOL1\tPRJEB43743\tGCA_999999905.1\tSaccharomyces cerevisiae (eukaryota)\t{len(s_dtol_euk)}\tScaffold\thttps://ftp.ncbi.nlm.nih.gov/b\n"
    )
    (dl / "DTOL1" / "assemblies" / "GCA_963678175.1_genomic.fna.gz").write_bytes(
        _gz_bytes(_fa([("OZ000001.1 Labilibaculum euxinicum chromosome, complete genome", s_dtol_11)]))
    )
    (dl / "DTOL1" / "assemblies" / "GCA_999999905.1_genomic.fna.gz").write_bytes(
        _gz_bytes(_fa([("OZ999999.1 Saccharomyces cerevisiae chromosome I", s_dtol_euk)]))
    )

    # 3. SYM3: INSDC GCA_* code-4 symbiont (< 5 kb contig kept!) + JGI IMGM* symbiont -> separate redistributable:false FASTA!
    s_sym3_jgi = synth_coding_genome(1014, n_genes=16, codons_per_gene=300)
    with tarfile.open(dl / "SYM3" / "symgs_catalog_release1_fna.tar.gz", "w:gz") as tf:
        for nm, recs in (
            ("symgs_fna/GCA_099900015.1_Hodgkinia_bin1.fna", [("sym3_c1", s_sym3_c4_a), ("sym3_short", s_sym3_c4_short)]),
            ("symgs_fna/IMGM3300027955_BIN18.fna", [("imgm_c1", s_sym3_jgi)]),
        ):
            b = _fa(recs).encode()
            ti = tarfile.TarInfo(nm)
            ti.size = len(b)
            tf.addfile(ti, io.BytesIO(b))

    # 4. CFMD1: fermented food bacterial MAG + 1 exact DEC-27 repeat of s_plnt_bac + 1 cFMD_mags_euk fungal MAG (excluded to C-60!)
    with tarfile.open(dl / "CFMD1" / "cFMD_mags.tar.gz", "w:gz") as tf:
        for mname, recs in (
            ("cFMD_mags/cFMD_mags_prok/CFMD_Lactobacillus_01.fa", [("cfmd_c1", s_cfmd_bac)]),
            ("cFMD_mags/cFMD_mags_prok/CFMD_dup_plnt.fa", [("cfmd_dup1", s_plnt_bac)]),
            ("cFMD_mags/cFMD_mags_euk/CFMD_unlabeled_yeast_bin01.fa", [("cfmd_y1", s_cfmd_yeast)]),
        ):
            b = _fa(recs).encode()
            ti = tarfile.TarInfo(mname)
            ti.size = len(b)
            tf.addfile(ti, io.BytesIO(b))

    # 5. PLNT1: phyllosphere bacterial MAG
    (dl / "PLNT1" / "MANIFEST_PRJEB93989.tsv").write_text(
        "stage\tbioproject\taccession\torganism_name\tbase_count\tassembly_level\turl\n"
        f"PLNT1\tPRJEB93989\tGCA_980574335.1\tPseudomonas sp.\t{len(s_plnt_bac)}\tScaffold\thttps://ftp.ncbi.nlm.nih.gov/c\n"
    )
    (dl / "PLNT1" / "assemblies" / "GCA_980574335.1_genomic.fna.gz").write_bytes(
        _gz_bytes(_fa([("plnt_ctg1", s_plnt_bac)]))
    )

    # 6. PROT_FUNG_SYM1: endofungal Mycetohabitans bacterial contigs including a < 5 kb contig
    (dl / "PROT_FUNG_SYM1" / "SRR9029403_bacterial_contigs.fasta").write_text(
        _fa([("srr_c1", s_prot_main), ("srr_short", s_prot_short)])
    )

    # 7. AZOAMIC_SYM: miniature ciliate endosymbiont Candidatus Azoamicus with a ~800 bp (< 5 kb) contig!
    (dl / "AZOAMIC_SYM" / "MANIFEST_AZOAMIC_SYM_PRJNA1073475.tsv").write_text(
        "stage\tbioproject\taccession\torganism_name\tbase_count\tassembly_level\turl\n"
        f"AZOAMIC_SYM\tPRJNA1073475\tGCA_043390165.1\tCandidatus Azoamicus viridis (g-proteobacteria)\t{len(s_azo_main) + len(s_azo_short)}\tContig\thttps://ftp.ncbi.nlm.nih.gov/d\n"
    )
    (dl / "AZOAMIC_SYM" / "assemblies" / "GCA_043390165.1_genomic.fna.gz").write_bytes(
        _gz_bytes(_fa([("JBEAAA010000001.1", s_azo_main), ("JBEAAA010000002.1", s_azo_short)]))
    )

    idx = tmp_path / "index_sym"
    _write_r232_index(idx)

    # Prior owners: GBRMGD (56-stage prefix) owns s_plnt_bac; SEGC1A (prior r26.12.2) owns s_cfmd_bac
    owner_gbr = tmp_path / "owners_sym" / "GBRMGD"
    owner_gbr.mkdir(parents=True)
    (owner_gbr / "genomes.json").write_text(json.dumps([{"contig_uids": [cuid(s_plnt_bac)]}]))
    owner_segc1a = tmp_path / "owners_sym" / "SEGC1A"
    owner_segc1a.mkdir(parents=True)
    (owner_segc1a / "genomes.json").write_text(json.dumps([{"contig_uids": [cuid(s_cfmd_bac)]}]))

    return {
        "dirs": {
            "CRBC_ISO": [dl / "CRBC_ISO"],
            "DTOL1": [dl / "DTOL1", dl / "DTOL1" / "assemblies"],
            "SYM3": [dl / "SYM3"],
            "CFMD1": [dl / "CFMD1"],
            "PLNT1": [dl / "PLNT1", dl / "PLNT1" / "assemblies"],
            "PROT_FUNG_SYM1": [dl / "PROT_FUNG_SYM1"],
            "AZOAMIC_SYM": [dl / "AZOAMIC_SYM", dl / "AZOAMIC_SYM" / "assemblies"],
        },
        "unrelayed": [
            (
                "CFMD1/cFMD_humann.tar.gz",
                1418741688,
                "bf17f90715abc342c35ac83b4a2f3ddee3a40e4708cb443f11d59067cb570df7",
                "unrelayed_humann_functional_profiles_not_dna",
            )
        ],
        "index_dir": idx,
        "owners": {"GBRMGD": owner_gbr, "SEGC1A": owner_segc1a},
        "seqs": {
            "crbc_bac": s_crbc_bac,
            "crvc_core": s_crvc_core,
            "dtol_11": s_dtol_11,
            "dtol_euk": s_dtol_euk,
            "sym3_c4_a": s_sym3_c4_a,
            "sym3_c4_short": s_sym3_c4_short,
            "sym3_jgi": s_sym3_jgi,
            "cfmd_bac": s_cfmd_bac,
            "cfmd_yeast": s_cfmd_yeast,
            "plnt_bac": s_plnt_bac,
            "prot_main": s_prot_main,
            "prot_short": s_prot_short,
            "azo_main": s_azo_main,
            "azo_short": s_azo_short,
        },
    }


def test_symplnt1_crbc_realm_split_endosymbiont_short_contigs_euk_exclusion_and_s2_check(tmp_path: Path):
    mod = _mod()
    fx = _build_symplnt1_fixture(tmp_path)

    rep1 = mod.stage_symplnt1(
        fx["dirs"],
        fx["index_dir"],
        tmp_path / "meta_a",
        tmp_path / "fasta_a",
        root=None,
        root_stages=(),
        owner_inputs=fx["owners"],
        later_inputs={},
        unrelayed_entries=fx["unrelayed"],
        inputs_home=Path("/tmp/if2453/s2/inputs"),
        work=tmp_path / "work_a",
        max_stage_new_bp=40_000_000_000,
    )
    rep2 = mod.stage_symplnt1(
        fx["dirs"],
        fx["index_dir"],
        tmp_path / "meta_b",
        tmp_path / "fasta_b",
        root=None,
        root_stages=(),
        owner_inputs=fx["owners"],
        later_inputs={},
        unrelayed_entries=fx["unrelayed"],
        inputs_home=Path("/tmp/if2453/s2/inputs"),
        work=tmp_path / "work_b",
        max_stage_new_bp=40_000_000_000,
    )
    assert rep1["stages_written"] == ["SYMPLNT1"]
    meta = tmp_path / "meta_a" / "SYMPLNT1"
    fa_dir = tmp_path / "fasta_a" / "SYMPLNT1"
    # Under 64 MiB floor: nothing written onto /stor
    assert not fa_dir.exists() or list(fa_dir.iterdir()) == []

    genomes = json.loads((meta / "genomes.json").read_text())
    by_uids = {tuple(g["contig_uids"]): g for g in genomes}
    s = fx["seqs"]

    # 1. CRBC_ISO realm separation: bacterial isolate -> prokaryote; CRVC phage -> virus with 45 bp DTR trimmed & circular
    assert by_uids[(cuid(s["crbc_bac"]),)]["kind"] == "prokaryote"
    assert by_uids[(cuid(s["crvc_core"]),)]["kind"] == "virus"
    assert by_uids[(cuid(s["crvc_core"]),)]["circular"] == [cuid(s["crvc_core"])]
    # Duplicate prophage record sharing contig_uid with CRBC bacterial isolate was caught & skipped cleanly
    skipped_rec = _rows(meta / "skipped_records.tsv")
    assert any(r["contig_uid"] == cuid(s["crbc_bac"]) for r in skipped_rec)

    # 2. Miniature endosymbionts keep <5 kb contigs whole without any length cut, and screen codes 11 & 4 accurately
    azo_key = (cuid(s["azo_main"]), cuid(s["azo_short"]))
    assert azo_key in by_uids
    assert by_uids[azo_key]["genetic_code"] == 11

    prot_key = (cuid(s["prot_main"]), cuid(s["prot_short"]))
    assert prot_key in by_uids
    assert by_uids[prot_key]["genetic_code"] == 11

    sym3_key = (cuid(s["sym3_c4_a"]), cuid(s["sym3_c4_short"]))
    assert sym3_key in by_uids
    assert by_uids[sym3_key]["genetic_code"] == 4

    # 3. Eukaryotic host/fermentation nuclear assemblies excluded to left_out.tsv (C-60)
    all_staged_uids = {u for g in genomes for u in g["contig_uids"]}
    assert cuid(s["dtol_euk"]) not in all_staged_uids
    assert cuid(s["cfmd_yeast"]) not in all_staged_uids
    left_rows = _rows(meta / "left_out.tsv")
    left_reasons = {r["reason"] for r in left_rows}
    assert "eukaryote_host_nuclear_contig_c60" in left_reasons
    assert sum(1 for r in left_rows if r["reason"] == "eukaryote_host_nuclear_contig_c60") == 2

    # 4. Unrelayed cFMD_humann.tar.gz recorded in skipped_members.tsv with exact byte count & sha256
    skip_mem = _rows(meta / "skipped_members.tsv")
    assert any(
        r["member"] == "CFMD1/cFMD_humann.tar.gz"
        and int(r["bytes"]) == 1418741688
        and r["sha256"] == "bf17f90715abc342c35ac83b4a2f3ddee3a40e4708cb443f11d59067cb570df7"
        for r in skip_mem
    )

    # 5. Exact contig_uid dedup against GBRMGD + SEGC1A, DEC-27 repeat collapse, and r232_status.tsv (no R232 cuts!)
    st_rep = rep1["stages"]["SYMPLNT1"]
    assert st_rep["held_by"] == {"GBRMGD": 1, "SEGC1A": 1}
    assert st_rep["genomes_repeated"] == 1
    # GCA_963678175.1 is in both GTDB R232 and GlobDB r232 -> recorded in r232_status.tsv, NEVER removed!
    assert (cuid(s["dtol_11"]),) in by_uids
    r232_rows = {r["accession"]: r for r in _rows(meta / "r232_status.tsv") if r["accession"]}
    assert r232_rows["GCA_963678175.1"]["r232_status"] == "in_gtdb_and_globdb_r232"
    assert r232_rows["GCA_043390165.1"]["r232_status"] == "not_in_r232"

    # 6. DEC-80 (2)-(3) redistributable separation: CRBC_ISO and SYM3 IMGM* are false, open/INSDC cohorts are true
    objs = {Path(o["path"]).name: o for o in json.loads((meta / "objects.json").read_text())}
    assert objs["symplnt1_crbc_iso.fna.gz"]["redistributable"] is False
    assert objs["symplnt1_sym3_jgi.fna.gz"]["redistributable"] is False
    assert objs["symplnt1_open.fna.gz"]["redistributable"] is True
    assert (cuid(s["sym3_jgi"]),) in by_uids

    # 7. Byte-for-byte determinism across independent runs
    for fn in (
        "genomes.json", "objects.json", "records.tsv", "genetic_codes.tsv", "r232_status.tsv",
        "left_out.tsv", "skipped_members.tsv", "skipped_records.tsv", "repeated_records.tsv",
        "shared_records.tsv", "trims.tsv",
        "symplnt1_crbc_iso.fna.gz", "symplnt1_sym3_jgi.fna.gz", "symplnt1_open.fna.gz",
    ):
        assert (meta / fn).read_bytes() == (tmp_path / "meta_b" / "SYMPLNT1" / fn).read_bytes(), fn

    # 8. Full s2_check_inputs.py byte pass -> exit 0, problems: []
    chk = subprocess.run(
        [
            sys.executable, str(BSP / "s2_check_inputs.py"), "SYMPLNT1",
            str(meta / "genomes.json"), str(meta / "objects_staging.json"),
        ],
        capture_output=True, text=True, check=False,
    )
    assert chk.returncode == 0, chk.stdout + chk.stderr
    chk_doc = json.loads(chk.stdout)
    assert chk_doc["problems"] == []
    assert chk_doc["kinds"] == ["prokaryote", "virus"]
    assert chk_doc["gene_call_mode"]["virus"] == "gv-meta"


# ==================================================================================================================
# 4. Stage HOLOB1: 11 wildlife/insect/gut holobiont cohorts, codes 11/4/25, <=40 Gbp split, skani, & stage_est conf
# ==================================================================================================================


def _build_holob1_fixture(tmp_path: Path) -> dict:
    dl = tmp_path / "dl_holob1"
    for sub in (
        "EHI1", "WRGM1", "MARSUPIAL1/assemblies", "TERMITE1/assemblies", "MACA1",
        "WILDBOAR1", "AWIGEN2_AFR", "RPGUTDB", "FELMGDB_CULT", "HIBC", "MBGG_TIT",
    ):
        (dl / sub).mkdir(parents=True)

    s_ehi = synth_coding_genome(2001, n_genes=16, codons_per_gene=300)
    s_wrgm_wgs = synth_coding_genome(2002, n_genes=16, codons_per_gene=300)
    s_wrgm_mag = synth_coding_genome(2003, n_genes=16, codons_per_gene=300)
    s_marsup = synth_coding_genome(2004, n_genes=16, codons_per_gene=300)
    s_term_c25 = synth_coding_genome(2005, n_genes=16, codons_per_gene=300, tga_every=16, tgg_every=90)
    s_term_short = synth_coding_genome(2006, n_genes=2, codons_per_gene=190, tga_every=16, tgg_every=90)  # < 5 kb
    s_maca = synth_coding_genome(2007, n_genes=16, codons_per_gene=300)
    s_boar = synth_coding_genome(2008, n_genes=16, codons_per_gene=300)
    s_awi_mag = synth_coding_genome(2009, n_genes=16, codons_per_gene=300)
    s_awi_phg = synth_coding_genome(2010, n_genes=6, codons_per_gene=180)
    s_rpgut = synth_coding_genome(2011, n_genes=16, codons_per_gene=300)
    s_fel = synth_coding_genome(2012, n_genes=16, codons_per_gene=300)
    s_hibc_chr = synth_coding_genome(2013, n_genes=16, codons_per_gene=300)
    s_hibc_pl_in_comb = synth_coding_genome(2014, n_genes=4, codons_per_gene=150)
    s_hibc_pl_extra = synth_coding_genome(2015, n_genes=4, codons_per_gene=150)
    s_tit = synth_coding_genome(2016, n_genes=16, codons_per_gene=300)

    # 1. EHI1
    with tarfile.open(dl / "EHI1" / "ehi_data_release_1_mags.tar.gz", "w:gz") as tf:
        b = _gz_bytes(_fa([("ehi_c1", s_ehi)]))
        ti = tarfile.TarInfo("mags/EHI00001.fna.gz")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))
    with zipfile.ZipFile(dl / "EHI1" / "EHI_data_release_1-1.0.3.zip", "w") as zf:
        zf.writestr(
            "earthhologenome-EHI_data_release_1-6aa2c93/data/EHR01_genome.tsv",
            "mag_id\tclassification\tcompleteness\tcontamination\n"
            "EHI00001\td__Bacteria;p__Bacillota_A;g__Faecalibacterium;s__\t95.0\t1.0\n",
        )

    # 2. WRGM1: wgs.tar.gz + metagenome.gz (tested as tar.gz of MAGs)
    with tarfile.open(dl / "WRGM1" / "wgs.tar.gz", "w:gz") as tf:
        b = _fa([("wgs_c1", s_wrgm_wgs)]).encode()
        ti = tarfile.TarInfo("wgs/WRGM_iso1.fa")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))
    with tarfile.open(dl / "WRGM1" / "metagenome.gz", "w:gz") as tf:
        b = _fa([("wmag_c1", s_wrgm_mag)]).encode()
        ti = tarfile.TarInfo("metagenome/WRGM_mag1.fa")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))

    # 3. MARSUPIAL1
    (dl / "MARSUPIAL1" / "MANIFEST_MARSUPIAL1_PRJEB89408.tsv").write_text(
        "stage\tbioproject\taccession\torganism_name\tbase_count\tassembly_level\turl\n"
        f"MARSUPIAL1\tPRJEB89408\tGCA_965295475.1\tClostridia bacterium (firmicutes)\t{len(s_marsup)}\tScaffold\thttps://ftp.ncbi.nlm.nih.gov/m\n"
    )
    (dl / "MARSUPIAL1" / "assemblies" / "GCA_965295475.1_genomic.fna.gz").write_bytes(
        _gz_bytes(_fa([("mars_c1", s_marsup)]))
    )

    # 4. TERMITE1: code-25 Saccharimonadota with < 5 kb contig
    (dl / "TERMITE1" / "MANIFEST_TERMITE1_PRJNA560329.tsv").write_text(
        "stage\tbioproject\taccession\torganism_name\tbase_count\tassembly_level\turl\n"
        f"TERMITE1\tPRJNA560329\tGCA_009776375.1\tCandidatus Saccharimonadota bacterium (bacteria)\t{len(s_term_c25) + len(s_term_short)}\tContig\thttps://ftp.ncbi.nlm.nih.gov/t\n"
    )
    (dl / "TERMITE1" / "assemblies" / "GCA_009776375.1_genomic.fna.gz").write_bytes(
        _gz_bytes(_fa([("term_c1", s_term_c25), ("term_c2_short", s_term_short)]))
    )

    # 5. MACA1: species rep + conspecific non-rep in memberships.tsv (non-rep deferred to HOLOB1_left_for_later.tsv.gz!)
    s_maca_nonrep = synth_coding_genome(2017, n_genes=16, codons_per_gene=300)
    with tarfile.open(dl / "MACA1" / "all.MAGs.tar.gz", "w:gz") as tf:
        for nm, payload in (
            ("all.MAGs/MACA_001.fa", _fa([("maca_c1", s_maca)]).encode()),
            ("all.MAGs/MACA_001_strainB.fa", _fa([("maca_c2", s_maca_nonrep)]).encode()),
            ("all.MAGs/memberships.tsv", b"MACA_001.fa\tMACA_001.fa MACA_001_strainB.fa\n"),
            ("all.MAGs/gtdbtk.bac120.summary.tsv", b"user_genome\tclassification\nMACA_001\td__Bacteria;p__Bacteroidota\n"),
        ):
            ti = tarfile.TarInfo(nm)
            ti.size = len(payload)
            tf.addfile(ti, io.BytesIO(payload))

    # 6. WILDBOAR1
    with zipfile.ZipFile(dl / "WILDBOAR1" / "02.SGB_collection.zip", "w") as zf:
        zf.writestr("02.SGB collection/EHIM01_bin.002.fa", _fa([("boar_c1", s_boar)]))
    (dl / "WILDBOAR1" / "Metadata_wbfm.xlsx").write_bytes(
        _make_minimal_xlsx([
            ["Genome_ID", "GTDB_Taxonomy", "Completeness", "Contamination"],
            ["EHIM01_bin.002", "d__Bacteria;p__Bacteroidota;g__Prevotella;s__", "92.0", "1.2"],
        ])
    )

    # 7. AWIGEN2_AFR: representative_mags.tar.gz (prokaryote) + representative_phages.tar.gz (virus)
    with tarfile.open(dl / "AWIGEN2_AFR" / "representative_mags.tar.gz", "w:gz") as tf:
        b = _fa([("awi_m1", s_awi_mag)]).encode()
        ti = tarfile.TarInfo("representative_mags/AWI_MAG_01.fa")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))
    with tarfile.open(dl / "AWIGEN2_AFR" / "representative_phages.tar.gz", "w:gz") as tf:
        b = _fa([("awi_p1", s_awi_phg)]).encode()
        ti = tarfile.TarInfo("representative_phages/AWI_PHG_01.fa")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))
    (dl / "AWIGEN2_AFR" / "MAGs_metadata.tsv").write_text(
        "Genome\tCompleteness\tContamination\tClassification\n"
        "AWI_MAG_01\t96.5\t0.5\td__Bacteria;p__Bacillota;g__Treponema;s__\n"
    )

    # 8. RPGUTDB
    with zipfile.ZipFile(dl / "RPGUTDB" / "Figshare_254_representative_MAG_genomes.zip", "w") as zf:
        zf.writestr("RP002.fa", _fa([("rp_c1", s_rpgut)]))

    # 9. FELMGDB_CULT
    with tarfile.open(dl / "FELMGDB_CULT" / "felMGDB_species_genomes.tar.gz", "w:gz") as tf:
        b = _fa([("fel_c1", s_fel)]).encode()
        ti = tarfile.TarInfo("felMGDB/FEL_001.fa")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))

    # 10. HIBC: combined isolate genome + plasmid zip (plasmid already inside combined.fa.gz skipped, extra plasmid staged!)
    with zipfile.ZipFile(dl / "HIBC" / "HiBC_Genome_sequences_20240620.zip", "w") as zf:
        zf.writestr(
            "CLAAAH12.combined.fa.gz",
            _gz_bytes(_fa([("hibc_chr1", s_hibc_chr), ("hibc_pl1", s_hibc_pl_in_comb)])),
        )
    with zipfile.ZipFile(dl / "HIBC" / "HiBC_Plasmids_sequences_20240620.zip", "w") as zf:
        zf.writestr("CLAAAH12.plasmids.fa", _fa([("hibc_pl1_dup", s_hibc_pl_in_comb)]))
        zf.writestr("CLAAAH99.plasmids.fa", _fa([("hibc_pl_extra", s_hibc_pl_extra)]))

    # 11. MBGG_TIT (includes 1 exact DEC-27 repeat of s_rpgut)
    with tarfile.open(dl / "MBGG_TIT" / "MAGs_sequences_v1.0.0.tar.gz", "w:gz") as tf:
        for nm, sq in (("mags/TIT_001.fa", s_tit), ("mags/TIT_dup_rp.fa", s_rpgut)):
            b = _fa([("t1", sq)]).encode()
            ti = tarfile.TarInfo(nm)
            ti.size = len(b)
            tf.addfile(ti, io.BytesIO(b))

    idx = tmp_path / "index_hol"
    _write_r232_index(idx)

    owner_bbsag1 = tmp_path / "owners_hol" / "BBSAG1"
    owner_bbsag1.mkdir(parents=True)
    (owner_bbsag1 / "genomes.json").write_text(json.dumps([{"contig_uids": [cuid(s_awi_mag)]}]))

    return {
        "dirs": {
            "EHI1": [dl / "EHI1"],
            "WRGM1": [dl / "WRGM1"],
            "MARSUPIAL1": [dl / "MARSUPIAL1", dl / "MARSUPIAL1" / "assemblies"],
            "TERMITE1": [dl / "TERMITE1", dl / "TERMITE1" / "assemblies"],
            "MACA1": [dl / "MACA1"],
            "WILDBOAR1": [dl / "WILDBOAR1"],
            "AWIGEN2_AFR": [dl / "AWIGEN2_AFR"],
            "RPGUTDB": [dl / "RPGUTDB"],
            "FELMGDB_CULT": [dl / "FELMGDB_CULT"],
            "HIBC": [dl / "HIBC"],
            "MBGG_TIT": [dl / "MBGG_TIT"],
        },
        "index_dir": idx,
        "owners": {"BBSAG1": owner_bbsag1},
        "seqs": {
            "ehi": s_ehi, "wrgm_wgs": s_wrgm_wgs, "wrgm_mag": s_wrgm_mag, "marsup": s_marsup,
            "term_c25": s_term_c25, "term_short": s_term_short, "maca": s_maca, "boar": s_boar,
            "awi_mag": s_awi_mag, "awi_phg": s_awi_phg, "rpgut": s_rpgut, "fel": s_fel,
            "hibc_chr": s_hibc_chr, "hibc_pl_in_comb": s_hibc_pl_in_comb, "hibc_pl_extra": s_hibc_pl_extra,
            "tit": s_tit,
        },
    }


def test_holob1_eleven_subcohorts_split_ani_and_stage_est_conf(tmp_path: Path):
    mod = _mod()
    fx = _build_holob1_fixture(tmp_path)

    # Case A: single stage HOLOB1
    rep = mod.stage_holob1(
        fx["dirs"],
        fx["index_dir"],
        tmp_path / "meta_hol",
        tmp_path / "fasta_hol",
        root=None,
        root_stages=(),
        owner_inputs=fx["owners"],
        later_inputs={},
        inputs_home=Path("/tmp/if2453/s2/inputs"),
        work=tmp_path / "work_hol",
        max_stage_new_bp=40_000_000_000,
    )
    assert rep["stages_written"] == ["HOLOB1"]
    meta = tmp_path / "meta_hol" / "HOLOB1"
    genomes = json.loads((meta / "genomes.json").read_text())
    by_uids = {tuple(g["contig_uids"]): g for g in genomes}
    s = fx["seqs"]

    # Termite Saccharimonadota keeps <5 kb contig and screens code 25
    term_key = (cuid(s["term_c25"]), cuid(s["term_short"]))
    assert term_key in by_uids and by_uids[term_key]["genetic_code"] == 25

    # AWIGEN2 phage staged as kind="virus"; HIBC combined isolate as prokaryote; extra plasmid as plasmid; duplicate plasmid skipped!
    assert by_uids[(cuid(s["awi_phg"]),)]["kind"] == "virus"
    assert by_uids[(cuid(s["hibc_chr"]), cuid(s["hibc_pl_in_comb"]))]["kind"] == "prokaryote"
    assert by_uids[(cuid(s["hibc_pl_extra"]),)]["kind"] == "plasmid"
    skipped_rec = _rows(meta / "skipped_records.tsv")
    assert any(r["contig_uid"] == cuid(s["hibc_pl_in_comb"]) for r in skipped_rec)

    # Prior r26.12.2 ownership (BBSAG1), DEC-27 exact repeat collapse, and MACA1 memberships.tsv deferral
    assert rep["stages"]["HOLOB1"]["held_by"] == {"BBSAG1": 1}
    assert rep["stages"]["HOLOB1"]["genomes_repeated"] == 1
    assert rep["stages"]["HOLOB1"]["left_for_later_rows"] == 1
    with gzip.open(meta / "HOLOB1_left_for_later.tsv.gz", "rt", encoding="utf-8") as gzf:
        def_rows = list(csv.DictReader(gzf, delimiter="\t"))
    assert len(def_rows) == 1
    assert def_rows[0]["subcohort"] == "MACA1"
    assert def_rows[0]["genome"] == "MACA_001_strainB"
    assert def_rows[0]["rep_genome"] == "MACA_001"

    # Also verify select_species_reps_from_ani_pairs greedy HQ/N50 representative selector (DEC-59)
    cands = {
        "EHI1::m1": {"subcohort": "EHI1", "stem": "m1", "member": "a:m1.fa", "is_hq": 0, "qual_score": 70.0, "n50": 15000, "contigs": 50, "bp": 2000000, "taxonomy": "t1"},
        "EHI1::m2": {"subcohort": "EHI1", "stem": "m2", "member": "a:m2.fa", "is_hq": 1, "qual_score": 93.0, "n50": 80000, "contigs": 12, "bp": 2200000, "taxonomy": "t1"},
        "WRGM1::w1": {"subcohort": "WRGM1", "stem": "w1", "member": "b:w1.fa", "is_hq": 0, "qual_score": 80.0, "n50": 30000, "contigs": 25, "bp": 2100000, "taxonomy": "t1"},
    }
    kept_reps, def_pairs = mod.select_species_reps_from_ani_pairs(
        cands,
        [("EHI1::m1", "EHI1::m2", 97.4, 82.0), ("EHI1::m2", "WRGM1::w1", 96.1, 71.5)],
        ani_min=95.0,
        af_min=50.0,
    )
    assert kept_reps == {"EHI1::m2"}
    assert len(def_pairs) == 2

    chk = subprocess.run(
        [
            sys.executable, str(BSP / "s2_check_inputs.py"), "HOLOB1",
            str(meta / "genomes.json"), str(meta / "objects_staging.json"),
        ],
        capture_output=True, text=True, check=False,
    )
    assert chk.returncode == 0, chk.stdout + chk.stderr
    assert json.loads(chk.stdout)["problems"] == []

    # Verify render_conf_template + stage_est.py conf in synthetic tmp_path tree
    est = _load("stage_est", "stage_est.py")
    st_rep = rep["stages"]["HOLOB1"]
    note_rel = "planning/measurements/2026-11-28_c91_holob1_symplnt1_inputs.md"
    fake_tree = tmp_path / "fake_tree"
    (fake_tree / note_rel).parent.mkdir(parents=True, exist_ok=True)
    (fake_tree / note_rel).write_text("# synthetic note\n")
    (fake_tree / "planning" / "DECISIONS.md").write_text("# decisions\n")
    sums = [
        (st_rep["sha256"][fn], fn)
        for fn in ("genomes.json", "objects.json", *st_rep["fasta_files"])
    ]
    conf_txt = mod.render_conf_template(
        stage="HOLOB1",
        header_lines=["Stage HOLOB1 synthetic test"],
        note=note_rel,
        sums=sums,
        new_bases=st_rep["bases_new"],
        after="SEGC1B",
        held_by=st_rep["held_by"],
    )
    conf_p = tmp_path / "HOLOB1.conf"
    conf_p.write_text(conf_txt)
    parsed = est.read_conf(conf_p, "HOLOB1", tree=fake_tree)
    assert parsed.crispr is True
    assert parsed.expect == {"BBSAG1": (1, note_rel)}

    # Case B: deterministic <= max_stage_new_bp split into HOLOB1A + HOLOB1B
    rep_sp = mod.stage_holob1(
        fx["dirs"],
        fx["index_dir"],
        tmp_path / "meta_sp",
        tmp_path / "fasta_sp",
        root=None,
        root_stages=(),
        owner_inputs=fx["owners"],
        later_inputs={},
        inputs_home=Path("/tmp/if2453/s2/inputs"),
        work=tmp_path / "work_sp",
        max_stage_new_bp=120_000,
        workers=2,
    )
    assert rep_sp["stages_written"] == ["HOLOB1A", "HOLOB1B"]
    for st_name in ("HOLOB1A", "HOLOB1B"):
        m_st = tmp_path / "meta_sp" / st_name
        chk_st = subprocess.run(
            [
                sys.executable, str(BSP / "s2_check_inputs.py"), st_name,
                str(m_st / "genomes.json"), str(m_st / "objects_staging.json"),
            ],
            capture_output=True, text=True, check=False,
        )
        assert chk_st.returncode == 0, chk_st.stdout + chk_st.stderr
        assert json.loads(chk_st.stdout)["problems"] == []


def test_c91_ani_records_96pct_matches_against_reference_stages_without_cutting(tmp_path: Path):
    if shutil.which("skani") is None:
        pytest.skip("skani is not on PATH (GitHub Actions, or the tools-hidden run)")
    mod = _mod()
    fx = _build_symplnt1_fixture(tmp_path)
    mod.stage_symplnt1(
        fx["dirs"],
        fx["index_dir"],
        tmp_path / "meta_ani",
        tmp_path / "fasta_ani",
        root=None,
        root_stages=(),
        owner_inputs={},
        later_inputs={},
        inputs_home=Path("/tmp/if2453/s2/inputs"),
        work=tmp_path / "work_ani",
        max_stage_new_bp=40_000_000_000,
    )
    meta = tmp_path / "meta_ani" / "SYMPLNT1"
    n_before = len(json.loads((meta / "genomes.json").read_text()))

    ref_meta = tmp_path / "ref_SYM1"
    ref_meta.mkdir()
    ref_fa = tmp_path / "sym1_ref.fna"
    dtol_seq = fx["seqs"]["dtol_11"]
    ref_fa.write_text(_fa([("sym1_match", dtol_seq)]))
    (ref_meta / "records.tsv").write_text(f"genome\tcontig_uid\nSYM1_REF_01\t{cuid(dtol_seq)}\n")

    staged_fas = [Path(o["path"]) for o in json.loads((meta / "objects_staging.json").read_text())]
    res = mod.run_stage_ani(
        meta, staged_fas, tmp_path / "ani_out", refs={"SYM1": (ref_meta, [ref_fa], None)}, threads=1
    )
    assert res["meet"] == 1 and res["meet_by_stage"] == {"SYM1": 1}
    hits = _rows(tmp_path / "ani_out" / "ani_hits.tsv")
    assert len(hits) == 1 and hits[0]["stage"] == "SYM1"
    # Complete / staged genomes NEVER removed on ANI match (DEC-84 (2))
    assert len(json.loads((meta / "genomes.json").read_text())) == n_before

    # Also exercise multi-batch dereplicate_mag_archives (skani sketch batches + skani triangle -E)
    s_rep = synth_coding_genome(3001, n_genes=24, codons_per_gene=320)
    s_strain = s_rep[:500] + ("A" if s_rep[500] != "A" else "C") + s_rep[501:]
    s_other = synth_coding_genome(3002, n_genes=24, codons_per_gene=320)
    arc_tar = tmp_path / "mags_derep.tar.gz"
    with tarfile.open(arc_tar, "w:gz") as tf:
        for nm, sq in (
            ("cFMD_mags/cFMD_mags_prok/bin_hq.fa", s_rep),
            ("cFMD_mags/cFMD_mags_prok/bin_mq_dup.fa", s_strain),
            ("cFMD_mags/cFMD_mags_prok/bin_other.fa", s_other),
            ("cFMD_mags/cFMD_mags_euk/yeast01.fa", s_other),
        ):
            b = _fa([("c1", sq)]).encode()
            ti = tarfile.TarInfo(nm)
            ti.size = len(b)
            tf.addfile(ti, io.BytesIO(b))
    out_j = tmp_path / "derep.json"
    out_def = tmp_path / "derep_def.tsv.gz"
    drep = mod.dereplicate_mag_archives(
        [("CFMD1", arc_tar)],
        tmp_path / "derep_work",
        out_j,
        out_def,
        meta_by_subcohort={"CFMD1": {"bin_hq": {"completeness": "98.0", "contamination": "0.5"}}},
        threads=1,
        batch_size=2,
    )
    assert drep["total_candidates"] == 3
    assert drep["species_reps_kept"] == 2
    assert drep["conspecific_deferred"] == 1
    with gzip.open(out_def, "rt", encoding="utf-8") as gzf:
        drows = list(csv.DictReader(gzf, delimiter="\t"))
    assert len(drows) == 1 and drows[0]["genome"] == "bin_mq_dup" and drows[0]["rep_genome"] == "bin_hq"


def test_committed_c91_templates_pass_stage_est_conf_when_present(tmp_path: Path):
    holob_confs = [p for p in (TEMPLATES / "HOLOB1.conf", TEMPLATES / "HOLOB1A.conf", TEMPLATES / "HOLOB1B.conf") if p.is_file()]
    sym_confs = [p for p in (TEMPLATES / "SYMPLNT1.conf", TEMPLATES / "SYMPLNT1A.conf", TEMPLATES / "SYMPLNT1B.conf") if p.is_file()]
    if not holob_confs and not sym_confs:
        pytest.skip("C-91 stage templates not yet written (pre-staging fixture test pass)")
    assert holob_confs and sym_confs
    est = _load("stage_est", "stage_est.py")
    note_rel = "planning/measurements/2026-11-28_c91_holob1_symplnt1_inputs.md"
    fake_tree = tmp_path / "tree_chk"
    (fake_tree / note_rel).parent.mkdir(parents=True, exist_ok=True)
    (fake_tree / note_rel).write_text("# stub\n")
    (fake_tree / "planning" / "DECISIONS.md").write_text("# stub\n")
    for tpl in [*holob_confs, *sym_confs]:
        st = tpl.stem
        c = est.read_conf(tpl, st, tree=fake_tree)
        assert c.crispr is True
        assert str(c.inputs) == f"/tmp/if2453/s2/inputs/{st}"
        assert c.min_contig_len is None
        assert note_rel in c.notes
        assert {"genomes.json", "objects.json"} < {n for _, n in c.sums}
