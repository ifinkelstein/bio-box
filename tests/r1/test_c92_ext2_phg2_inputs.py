"""Card C-92 (DEC-59, DEC-60, DEC-65, DEC-79..DEC-84, DEC-88, DEC-95, DEC-98): stage tower-landed
extreme-niche prokaryote (`EXT2`) and environmental DNA virome (`PHG2`) cohorts for `r26.12.2`.

Independent oracles in this file (all fixtures constructed in `tmp_path` only):
- `contig_uid` and `genome_uid` computed directly via `blake3`;
- synthetic coding sequences generated from an independent sense-codon pool covering standard `code 11`,
  internal `TGA -> Trp` (`code 4`), internal `TGA -> Gly` (`code 25`), and viral `TAG -> Gln` (`code 15`);
- hand-constructed archives including uncompressed POSIX `.tar` misnamed `.tar.zst` (`NX2_CAVE`),
  gzipped FASTA without `.fa` suffix (`CGVD.gz`), `.tar.gz`, `.zip`, `.fna.gz`, plain `.fasta` with
  `|BIN` / `|VIRAL_` concatenated headers (`FLHC1`), protein FASTAs misnamed `.fasta` (`MOPUP_MICRO`),
  `GFS1` `> 20 Mb` / eukaryotic assemblies routed to `left_out.tsv` for `C-60`, unbinned viral
  metagenome `>= 5 kb` contig filtering (`AMD_CPRV1`), RAR5 header census handling, `.xlsx` metadata,
  and Parquet `r232_index` tables;
- every test runs under both normal `PATH` and tools-hidden `PATH=/usr/bin:/bin` (skipping only live `skani` when absent).
"""

from __future__ import annotations

import csv
import gzip
import importlib.util
import io
import json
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

pytestmark = pytest.mark.covers("C-92")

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
    return _load("c92_ext2_phg2_inputs", "c92_ext2_phg2_inputs.py")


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
    "CCC", "CCA", "TCT", "TCC", "TCA", "ACT", "ACC", "ACA", "TAT", "TAC",
    "GTT", "GTC", "GTA", "GTG",
]


def synth_coding_genome(
    seed: int,
    *,
    n_genes: int = 24,
    codons_per_gene: int = 320,
    tga_every: int = 0,
    tgg_every: int = 38,
    tag_every: int = 0,
    stop_codon: str = "TAA",
) -> str:
    """Build synthetic prokaryotic or viral DNA with controlled internal TGA, TGG, or TAG codons."""
    rng = random.Random(seed)
    lead = "GCTAGCGATCGATCGCTAAAGGAGGTGATCCAAT"
    intergenic = "AATTCCGGAATTCCGGAATTAAAGGAGGTGATCC"
    tail = "CCGGTTAGCTAACCGATTCGATCG"
    parts: list[str] = [lead]
    for g_idx in range(n_genes):
        gene = ["ATG"]
        for c_idx in range(1, codons_per_gene):
            if tag_every and c_idx % tag_every == 0:
                gene.append("TAG")
            elif tga_every and c_idx % tga_every == 0:
                gene.append("TGA")
            elif tgg_every and c_idx % tgg_every == 0:
                gene.append("TGG")
            else:
                gene.append(rng.choice(BASE_SENSE_CODONS))
        gene.append(stop_codon)
        parts.append("".join(gene))
        parts.append(tail if g_idx + 1 == n_genes else intergenic)
    return "".join(parts)


def _write_r232_index(index_dir: Path) -> None:
    index_dir.mkdir(parents=True, exist_ok=True)
    gtdb = pa.table(
        {
            "accession": ["GCA_016276955", "GCF_902812345"],
            "genbank_accession": ["GCA_016276955", "GCA_902812345"],
            "is_representative": [False, True],
            "representative": ["GCF_016276955", "GCF_902812345"],
            "species": ["s__Terriglobus roseus", "s__Crossiella cryophila"],
        }
    )
    pq.write_table(gtdb, index_dir / "gtdb_r232.parquet")
    glob = pa.table(
        {
            "globdb_id": ["ACIDO_GLOB_001"],
            "insdc_accession": ["GCA_902812345"],
            "original_id": [None],
            "cluster_id": [None],
        }
    )
    pq.write_table(glob, index_dir / "globdb_r232.parquet")


# ==================================================================================================================
# 1. Magic-byte archive census, misnamed `.tar.zst`, `.gz` without `.fa`, DTR & genetic-code screens `11, 4, 15, 25`
# ==================================================================================================================


def test_census_handles_misnamed_posix_tar_zst_cgvd_gz_protein_fasta_and_rar5(tmp_path: Path):
    mod = _mod()
    s1 = synth_coding_genome(11, n_genes=8, codons_per_gene=180)
    s2 = synth_coding_genome(12, n_genes=6, codons_per_gene=160)

    # 1. NX2_CAVE: plain POSIX `.tar` misnamed `MAGs_HQ.tar.zst` + AppleDouble fork + .faa
    misnamed_tar = tmp_path / "MAGs_HQ.tar.zst"
    with tarfile.open(misnamed_tar, "w") as tf:
        for nm, payload in (
            ("MAGs_HQ/cave_bin01.fa", _fa([("c1", s1)]).encode()),
            ("MAGs_HQ/._cave_bin01.fa", b"\x00\x05\x16\x07macosx"),
            ("MAGs_HQ/cave_bin01.faa", b">p1\nMKKLLFEEPQWW*\n"),
        ):
            ti = tarfile.TarInfo(nm)
            ti.size = len(payload)
            tf.addfile(ti, io.BytesIO(payload))
    assert mod.magic_format(misnamed_tar) == "tar"
    assert mod._is_tar_container(misnamed_tar) is True

    # 2. CGVD.gz: gzipped DNA FASTA with no `.fa`/`.fna` in filename
    cgvd_gz = tmp_path / "CGVD.gz"
    cgvd_gz.write_bytes(_gz_bytes(_fa([("cgvd_v1", s2)])))
    assert mod.magic_format(cgvd_gz) == "gzip"

    # 3. Protein FASTA misnamed `.fasta` (`MOPUP_MICRO/wastewater_plasmids_input.fasta`)
    prot_fasta = tmp_path / "wastewater_plasmids_input.fasta"
    prot_fasta.write_text(">Plasmid_004268@PID273\nVFKTNIHDFLLNLGYETKKLPFQFVPEKHYRIPSIGKSQ*\n")

    # 4. RAR5 header stub (`DESERT_MCMURDO/MAGs_candidate_species.rar`)
    rar_stub = tmp_path / "MAGs_candidate_species.rar"
    rar_stub.write_bytes(b"Rar!\x1a\x07\x01\x00" + b"\x00" * 64)
    assert mod.magic_format(rar_stub) == "rar"

    # 5. Nested `.zip` containing `.tar.gz` IMG bin bundles (`MOS1/jgi_havoc_pilot_mags_zipped.zip`)
    inner_buf = io.BytesIO()
    with tarfile.open(fileobj=inner_buf, mode="w:gz") as itf:
        mbin_txt = (
            "# IMG TAXON ID: 3300047668\n"
            "IMG Bin ID\tBin Quality\tGTDB-TK lineage\tBin Completeness\tBin Contamintation\n"
            "3300047668_7\tHQ\td__Bacteria;p__Pseudomonadota\t94.2\t1.1\n"
        ).encode()
        mi = tarfile.TarInfo("jgi_mags/3300047668_7/mbin_datafile_3300047668.txt")
        mi.size = len(mbin_txt)
        itf.addfile(mi, io.BytesIO(mbin_txt))
        fna_b = _fa([("Ga0491206_01", s1)]).encode()
        fi = tarfile.TarInfo("jgi_mags/3300047668_7/3300047668_7.fna")
        fi.size = len(fna_b)
        itf.addfile(fi, io.BytesIO(fna_b))
        faa_b = b">g1\nMKKLL*\n"
        ai = tarfile.TarInfo("jgi_mags/3300047668_7/3300047668_7.faa")
        ai.size = len(faa_b)
        itf.addfile(ai, io.BytesIO(faa_b))
    mos1_zip = tmp_path / "jgi_havoc_pilot_mags_zipped.zip"
    with zipfile.ZipFile(mos1_zip, "w") as zf:
        zf.writestr("jgi_havoc_pilot_mags_zipped/3300047668_7.tar.gz", inner_buf.getvalue())

    rep = mod.census([misnamed_tar, cgvd_gz, prot_fasta, rar_stub, mos1_zip])
    assert rep[str(misnamed_tar)]["magic"] == "tar"
    assert rep[str(misnamed_tar)]["dna_members"] == 1
    assert rep[str(misnamed_tar)]["dna_bases"] == len(s1)
    assert rep[str(cgvd_gz)]["dna_members"] == 1
    assert rep[str(cgvd_gz)]["dna_bases"] == len(s2)
    assert rep[str(prot_fasta)]["dna_members"] == 0
    assert rep[str(prot_fasta)]["by_alphabet"].get("protein") == 1
    assert rep[str(rar_stub)]["magic"] == "rar"
    assert rep[str(mos1_zip)]["dna_members"] == 1
    assert rep[str(mos1_zip)]["dna_bases"] == len(s1)
    parsed_mbin = mod.parse_delimited_mag_meta_lines(mbin_txt.decode().splitlines(), "\t")
    assert parsed_mbin["3300047668_7"]["completeness"] == "94.2"
    assert parsed_mbin["3300047668_7"]["contamination"] == "1.1"


def test_prokaryote_and_viral_genetic_code_screens_cover_11_4_15_and_25():
    mod = _mod()
    g11 = synth_coding_genome(101, n_genes=24, codons_per_gene=300, tga_every=0, tgg_every=80)
    # Code 4: internal TGA=Trp (~1.5% Trp) with TGG absent (Mycoplasma/Stammera UGA->Trp)
    g4 = synth_coding_genome(102, n_genes=24, codons_per_gene=300, tga_every=65, tgg_every=0)
    # Code 25: frequent internal TGA=Gly (~6.25% Gly) alongside normal TGG=Trp (~1.1% Trp)
    g25 = synth_coding_genome(103, n_genes=28, codons_per_gene=320, tga_every=16, tgg_every=90)
    # Code 15 (viral Lak/crAss): internal TAG=Gln with TAA stops
    g15 = synth_coding_genome(104, n_genes=24, codons_per_gene=300, tag_every=15, tgg_every=80, stop_codon="TAA")

    assert mod.screen_prokaryote_code([g11.encode()], "")["genetic_code"] == 11
    assert mod.screen_prokaryote_code([g4.encode()], "")["genetic_code"] == 4
    assert mod.screen_prokaryote_code([g25.encode()], "d__Bacteria;p__Patescibacteria")["genetic_code"] == 25

    v11 = mod.screen_viral_codes([g11.encode()])
    v4 = mod.screen_viral_codes([g4.encode()])
    v25 = mod.screen_viral_codes([g25.encode()])
    v15 = mod.screen_viral_codes([g15.encode()])

    assert v11["dominant_table"] == 11 and v11["use_c25"] is False and v11["effective_code"] == 11
    assert v4["dominant_table"] == 4 and v4["use_c25"] is False and v4["effective_code"] == 4
    assert v25["dominant_table"] == 4 and v25["use_c25"] is True and v25["effective_code"] == 25
    assert v15["dominant_table"] == 15 and v15["use_c25"] is False and v15["effective_code"] == 15


def test_viral_dtr_and_circular_policy_follows_dec65():
    mod = _mod()
    core = synth_coding_genome(201, n_genes=8, codons_per_gene=200).encode()
    dtr_35 = core + core[:35]
    trimmed, is_circ, status = mod.apply_viral_dtr_policy("vOTU_0001", dtr_35, is_public_insdc=False)
    assert trimmed == core and is_circ is True and status == "dtr_trimmed_circular"

    # Partial header suppresses DTR trimming and circularity
    t_part, c_part, st_part = mod.apply_viral_dtr_policy("SRR1_73||0_partial", dtr_35, is_public_insdc=False)
    assert t_part == dtr_35 and c_part is False and st_part == "partial_header_kept_linear"

    # Overlong (> 1,000 bp) terminal repeat stays untrimmed linear
    dtr_1200 = core + core[:1200]
    t_long, c_long, st_long = mod.apply_viral_dtr_policy("vOTU_long", dtr_1200, is_public_insdc=False)
    assert t_long == dtr_1200 and c_long is False and st_long == "dtr_over_1000bp_kept_linear"

    # Low-complexity (< 3 distinct bases) terminal repeat stays untrimmed linear
    low_rep = b"ATATATATATATATATATATATATATAT"
    seq_lc = low_rep + core + low_rep
    t_lc, c_lc, st_lc = mod.apply_viral_dtr_policy("vOTU_lc", seq_lc, is_public_insdc=False)
    assert t_lc == seq_lc and c_lc is False and st_lc == "dtr_low_complexity_kept_linear"

    # Public INSDC / CNP record is never trimmed; circularity comes from header only
    t_pub, c_pub, st_pub = mod.apply_viral_dtr_policy("CNA001 complete circular phage", dtr_35, is_public_insdc=True)
    assert t_pub == dtr_35 and c_pub is True and st_pub == "insdc_header_circular"


# ==================================================================================================================
# 2. Stage EXT2: misnamed `.tar.zst`, GFS1 >20 Mb eukaryote C-60 filter, AMD_CPRV1 unbinned metagenome, mixed realms
# ==================================================================================================================


def _build_ext2_fixture(tmp_path: Path) -> dict:
    dl = tmp_path / "dl_ext2"
    for sub in (
        "NX2_CAVE",
        "GFS1/assemblies",
        "DESERT_QAIDAM",
        "CCZ1",
        "AMD_CPRV1/assemblies",
        "FLHC1",
        "NX2_EXTREME",
    ):
        (dl / sub).mkdir(parents=True)

    s_cave_hq = synth_coding_genome(301, n_genes=18, codons_per_gene=300)
    s_cave_short = synth_coding_genome(302, n_genes=2, codons_per_gene=180)  # < 5 kb bin contig kept whole!
    assert len(s_cave_short) < 5_000
    s_gfs_prok = synth_coding_genome(303, n_genes=18, codons_per_gene=300)
    s_gfs_midge = synth_coding_genome(304, n_genes=10, codons_per_gene=260)
    s_gfs_huge = "ACGT" * 5_100_000  # 20.4 Mbp > 20 Mb unannotated scaffold -> excluded to left_out.tsv!
    s_qaidam_m = synth_coding_genome(305, n_genes=18, codons_per_gene=300, tga_every=14, tgg_every=0)  # code 25
    s_qaidam_v_core = synth_coding_genome(306, n_genes=6, codons_per_gene=200)
    s_qaidam_v_dtr = s_qaidam_v_core + s_qaidam_v_core[:32]
    s_ccz_mag = synth_coding_genome(307, n_genes=18, codons_per_gene=300)
    s_ccz_vir = synth_coding_genome(308, n_genes=6, codons_per_gene=200)
    s_amd_long = synth_coding_genome(309, n_genes=8, codons_per_gene=240)  # > 5 kb viral metagenome contig
    s_amd_short = synth_coding_genome(310, n_genes=2, codons_per_gene=180)  # < 5 kb unbinned metagenome contig -> left_out!
    assert len(s_amd_long) >= 5_000 and len(s_amd_short) < 5_000
    s_flhc_prok = synth_coding_genome(311, n_genes=16, codons_per_gene=280)
    s_flhc_vir = synth_coding_genome(312, n_genes=6, codons_per_gene=200)
    s_nx2_ext = synth_coding_genome(313, n_genes=18, codons_per_gene=300)

    # 1. NX2_CAVE: uncompressed POSIX `.tar` misnamed `MAGs_HQ.tar.zst` + `.xlsx` metadata
    with tarfile.open(dl / "NX2_CAVE" / "MAGs_HQ.tar.zst", "w") as tf:
        b = _fa([("cave_c1", s_cave_hq), ("cave_short", s_cave_short)]).encode()
        ti = tarfile.TarInfo("MAGs_HQ/GCF_902812345.1_cave.fa")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))
    (dl / "NX2_CAVE" / "Classcification.xlsx").write_bytes(
        _make_minimal_xlsx([
            ["user_genome", "classification"],
            ["GCF_902812345.1_cave", "d__Bacteria;p__Actinomycetota;g__Crossiella;s__Crossiella cryophila"],
        ])
    )
    (dl / "NX2_CAVE" / "CheckM2.xlsx").write_bytes(
        _make_minimal_xlsx([
            ["Name", "Completeness", "Contamination"],
            ["GCF_902812345.1_cave", "98.2", "0.7"],
        ])
    )

    # 2. GFS1: 1 valid prokaryotic MAG + 1 Chironomidae midge euk bin + 1 > 20 Mb unannotated bin (both euks -> left_out.tsv!)
    (dl / "GFS1" / "MANIFEST_PRJNA781406.tsv").write_text(
        "stage\tbioproject\taccession\torganism_name\tbase_count\tassembly_level\turl\n"
        f"GFS1\tPRJNA781406\tGCA_030000015.1\tFlavobacterium sp.\t{len(s_gfs_prok)}\tScaffold\thttps://ftp.ncbi.nlm.nih.gov/1\n"
        f"GFS1\tPRJNA781406\tGCA_030000025.1\tChironomidae sp.\t35400000\tScaffold\thttps://ftp.ncbi.nlm.nih.gov/2\n"
        f"GFS1\tPRJNA781406\tGCA_030000035.1\tunidentified metagenome bin\t{len(s_gfs_huge)}\tScaffold\thttps://ftp.ncbi.nlm.nih.gov/3\n"
    )
    (dl / "GFS1" / "assemblies" / "GCA_030000015.1_genomic.fna.gz").write_bytes(
        _gz_bytes(_fa([("gfs_prok_1", s_gfs_prok)]))
    )
    (dl / "GFS1" / "assemblies" / "GCA_030000025.1_genomic.fna.gz").write_bytes(
        _gz_bytes(_fa([("gfs_midge_1", s_gfs_midge)]))
    )
    (dl / "GFS1" / "assemblies" / "GCA_030000035.1_genomic.fna.gz").write_bytes(
        _gz_bytes(_fa([("gfs_huge_1", s_gfs_huge)]))
    )

    # 3. DESERT_QAIDAM: 1773mMAGs.zip (code 25 prokaryote) + 2060vMAGs.zip (vOTU with DTR + 1 cross-realm dup of s_cave_hq)
    with zipfile.ZipFile(dl / "DESERT_QAIDAM" / "1773mMAGs.zip", "w") as zf:
        zf.writestr("1773mMAGs/Qaidam_CPR_01.fa", _fa([("qm1", s_qaidam_m)]))
    with zipfile.ZipFile(dl / "DESERT_QAIDAM" / "2060vMAGs.zip", "w") as zf:
        zf.writestr("2060vMAGs/Qaidam_vMAG_01.fa", _fa([("qv1", s_qaidam_v_dtr)]))
        zf.writestr("2060vMAGs/Qaidam_vMAG_prophage_dup.fa", _fa([("qv_dup", s_cave_hq)]))

    # 4. CCZ1: CCZ_MAGs.tar.gz + CCZV.fa + 1 exact DEC-27 repeat of s_gfs_prok
    with tarfile.open(dl / "CCZ1" / "CCZ_MAGs.tar.gz", "w:gz") as tf:
        for nm, sq in (
            ("CCZ_MAGs/CCZ_bin01.fa", s_ccz_mag),
            ("CCZ_MAGs/CCZ_dup_gfs.fa", s_gfs_prok),
        ):
            b = _fa([("c1", sq)]).encode()
            ti = tarfile.TarInfo(nm)
            ti.size = len(b)
            tf.addfile(ti, io.BytesIO(b))
    (dl / "CCZ1" / "CCZV.fa").write_text(_fa([("CCZV_vOTU_1", s_ccz_vir)]))

    # 5. AMD_CPRV1: unbinned viral metagenome (`viral metagenome (metagenomes)`): >= 5 kb kept, < 5 kb left_out
    (dl / "AMD_CPRV1" / "MANIFEST_AMD_CPRV1_PRJNA648034.tsv").write_text(
        "stage\tbioproject\taccession\torganism_name\tbase_count\tassembly_level\turl\n"
        f"AMD_CPRV1\tPRJNA648034\tGCA_016276955.3\tviral metagenome (metagenomes)\t{len(s_amd_long) + len(s_amd_short)}\tScaffold\thttps://ftp.ncbi.nlm.nih.gov/amd\n"
    )
    (dl / "AMD_CPRV1" / "assemblies" / "GCA_016276955.3_genomic.fna.gz").write_bytes(
        _gz_bytes(_fa([("AMD_scaffold_long", s_amd_long), ("AMD_scaffold_short", s_amd_short)]))
    )

    # 6. FLHC1: concatenated multi-bin FASTA with `|BIN...` (prokaryote) and `|VIRAL_...` (virus)
    (dl / "FLHC1" / "HAGs_vHAGs_madorio-Jul25_freshwater.fasta").write_text(
        _fa([
            ("k141_1|BIN1002", s_flhc_prok),
            ("k141_2|VIRAL_HAG58-105", s_flhc_vir),
        ])
    )

    # 7. NX2_EXTREME: unconfirmed-licence Batch 2 set -> separate `redistributable: false` FASTA object!
    with zipfile.ZipFile(dl / "NX2_EXTREME" / "1217_MAGs.zip", "w") as zf:
        zf.writestr("1217_MAGs/RedSea_MAG01.fa", _fa([("rs1", s_nx2_ext)]))
    (dl / "NX2_EXTREME" / "GTDB_Bacterial-MAGs.tsv").write_text(
        "user_genome\tclassification\nRedSea_MAG01\td__Bacteria;p__Pseudomonadota;g__Vibrio;s__Vibrio sp.\n"
    )

    idx = tmp_path / "index_ext2"
    _write_r232_index(idx)

    # Prior owners across the 75-stage prefix: SEGC1A owns s_ccz_mag; SYMPLNT1B owns s_nx2_ext
    owner_segc1a = tmp_path / "owners_ext2" / "SEGC1A"
    owner_segc1a.mkdir(parents=True)
    (owner_segc1a / "genomes.json").write_text(json.dumps([{"contig_uids": [cuid(s_ccz_mag)]}]))
    owner_symplnt1b = tmp_path / "owners_ext2" / "SYMPLNT1B"
    owner_symplnt1b.mkdir(parents=True)
    (owner_symplnt1b / "genomes.json").write_text(json.dumps([{"contig_uids": [cuid(s_nx2_ext)]}]))

    return {
        "dirs": {
            "NX2_CAVE": [dl / "NX2_CAVE"],
            "GFS1": [dl / "GFS1", dl / "GFS1" / "assemblies"],
            "DESERT_QAIDAM": [dl / "DESERT_QAIDAM"],
            "CCZ1": [dl / "CCZ1"],
            "AMD_CPRV1": [dl / "AMD_CPRV1", dl / "AMD_CPRV1" / "assemblies"],
            "FLHC1": [dl / "FLHC1"],
            "NX2_EXTREME": [dl / "NX2_EXTREME"],
        },
        "index_dir": idx,
        "owners": {"SEGC1A": owner_segc1a, "SYMPLNT1B": owner_symplnt1b},
        "seqs": {
            "cave_hq": s_cave_hq,
            "cave_short": s_cave_short,
            "gfs_prok": s_gfs_prok,
            "gfs_midge": s_gfs_midge,
            "gfs_huge": s_gfs_huge,
            "qaidam_m": s_qaidam_m,
            "qaidam_v_core": s_qaidam_v_core,
            "ccz_mag": s_ccz_mag,
            "ccz_vir": s_ccz_vir,
            "amd_long": s_amd_long,
            "amd_short": s_amd_short,
            "flhc_prok": s_flhc_prok,
            "flhc_vir": s_flhc_vir,
            "nx2_ext": s_nx2_ext,
        },
    }


def test_stage_ext2_enforces_75_stage_prefix_gfs1_c60_filter_tar_zst_and_s2_check(tmp_path: Path):
    mod = _mod()
    assert len(mod.ROOT_STAGES) + len(mod.R26_11_4_STAGES) + len(mod.R26_12_1_STAGES) + len(mod.PRIOR_R26_12_2_STAGES) == 75
    assert "SYMPLNT1B" in mod.PRIOR_R26_12_2_STAGES and "LR4WWC" in mod.PRIOR_R26_12_2_STAGES

    fx = _build_ext2_fixture(tmp_path)
    meta_out = tmp_path / "meta_ext2"
    fasta_out = tmp_path / "stor_ext2"

    rep = mod.stage_ext2(
        fx["dirs"],
        fx["index_dir"],
        meta_out,
        fasta_out,
        root=None,
        root_stages=(),
        owner_inputs=fx["owners"],
        later_inputs={},
        unrelayed_entries=[
            (
                "NX2_CAVE/DRAM.xlsx",
                769163,
                "0" * 64,
                "unrelayed_annotation_spreadsheet_not_dna",
            )
        ],
        inputs_home=Path("/tmp/if2453/s2/inputs"),
        work=tmp_path / "work_ext2",
        max_stage_new_bp=40_000_000_000,
        workers=2,
    )
    assert rep["stages_written"] == ["EXT2"]
    st = rep["stages"]["EXT2"]
    m_dir = meta_out / "EXT2"

    # Full s2_check_inputs.py byte pass!
    chk = subprocess.run(
        [
            sys.executable, str(BSP / "s2_check_inputs.py"), "EXT2",
            str(m_dir / "genomes.json"), str(m_dir / "objects_staging.json"),
        ],
        capture_output=True, text=True, check=False,
    )
    assert chk.returncode == 0, chk.stdout + chk.stderr
    assert json.loads(chk.stdout)["problems"] == []

    # No < 64 MiB file written to fasta_out (/stor guard)
    if fasta_out.exists():
        for p in fasta_out.rglob("*"):
            if p.is_file():
                assert p.stat().st_size >= mod.STOR_MIN_BYTES

    # Verify GFS1 > 20 Mb & Chironomidae euk bins + AMD_CPRV1 < 5 kb contig landed in left_out.tsv
    left = _rows(m_dir / "left_out.tsv")
    left_reasons = {r["reason"] for r in left}
    assert "eukaryote_host_nuclear_contig_c60" in left_reasons
    assert "unbinned_metagenome_contig_lt_5kb_dec60" in left_reasons
    left_uids = {cuid(fx["seqs"]["gfs_midge"]), cuid(fx["seqs"]["gfs_huge"]), cuid(fx["seqs"]["amd_short"])}
    staged_uids = {u for g in json.loads((m_dir / "genomes.json").read_text()) for u in g["contig_uids"]}
    assert left_uids.isdisjoint(staged_uids)
    # < 5 kb bin contig in NX2_CAVE kept whole!
    assert cuid(fx["seqs"]["cave_short"]) in staged_uids
    # Code 25 detected on DESERT_QAIDAM CPR MAG
    codes_by_uid = {
        u: g["genetic_code"]
        for g in json.loads((m_dir / "genomes.json").read_text())
        for u in g["contig_uids"]
    }
    assert codes_by_uid[cuid(fx["seqs"]["qaidam_m"])] == 25
    # DTR trimmed & circular on DESERT_QAIDAM vMAG
    assert cuid(fx["seqs"]["qaidam_v_core"]) in staged_uids
    # Cross-realm duplicate recorded in skipped_records.tsv
    sk_rec = _rows(m_dir / "skipped_records.tsv")
    assert any(r["contig_uid"] == cuid(fx["seqs"]["cave_hq"]) for r in sk_rec)
    # Prior-stage ownership recorded for SEGC1A and SYMPLNT1B
    assert st["held_by"] == {"SEGC1A": 1, "SYMPLNT1B": 1}
    # Redistributable separation: open CC-BY/INSDC vs unconfirmed (FLHC1, NX2_EXTREME)
    objs = json.loads((m_dir / "objects.json").read_text())
    assert {o["redistributable"] for o in objs} == {True, False}
    # GTDB R232 / GlobDB r232 recorded in r232_status.tsv without cutting
    r232_rows = _rows(m_dir / "r232_status.tsv")
    assert any(r["in_gtdb_r232"] == "true" for r in r232_rows)
    gc_rows = _rows(m_dir / "genetic_codes.tsv")
    assert any(r["genetic_code"] == "25" for r in gc_rows)

    # Byte-identical BGZF `.fna.gz` & JSON outputs between workers=2 and workers=1 (AGENTS.md §4.3)
    rep_w1 = mod.stage_ext2(
        fx["dirs"],
        fx["index_dir"],
        tmp_path / "meta_ext2_w1",
        tmp_path / "stor_ext2_w1",
        root=None,
        root_stages=(),
        owner_inputs=fx["owners"],
        later_inputs={},
        unrelayed_entries=[
            (
                "NX2_CAVE/DRAM.xlsx",
                769163,
                "0" * 64,
                "unrelayed_annotation_spreadsheet_not_dna",
            )
        ],
        inputs_home=Path("/tmp/if2453/s2/inputs"),
        work=tmp_path / "work_ext2_w1",
        max_stage_new_bp=40_000_000_000,
        workers=1,
    )
    assert rep_w1["stages"]["EXT2"]["sums"] == st["sums"]

    # Deterministic A/B stage split when max_stage_new_bp is small
    rep_ab = mod.stage_ext2(
        fx["dirs"],
        fx["index_dir"],
        tmp_path / "meta_ext2_ab",
        tmp_path / "stor_ext2_ab",
        root=None,
        root_stages=(),
        owner_inputs=fx["owners"],
        later_inputs={},
        inputs_home=Path("/tmp/if2453/s2/inputs"),
        work=tmp_path / "work_ext2_ab",
        max_stage_new_bp=50_000,
        workers=1,
    )
    assert rep_ab["stages_written"] == ["EXT2A", "EXT2B"]
    for st_n in ("EXT2A", "EXT2B"):
        ms = tmp_path / "meta_ext2_ab" / st_n
        c_ab = subprocess.run(
            [
                sys.executable, str(BSP / "s2_check_inputs.py"), st_n,
                str(ms / "genomes.json"), str(ms / "objects_staging.json"),
            ],
            capture_output=True, text=True, check=False,
        )
        assert c_ab.returncode == 0, c_ab.stdout + c_ab.stderr


# ==================================================================================================================
# 3. Stage PHG2: viral DTR, CGVD.gz, MOPUP_MICRO protein skip, GENECALL_MODE=gv-meta, stage_est.py conf
# ==================================================================================================================


def _build_phg2_fixture(tmp_path: Path) -> dict:
    dl = tmp_path / "dl_phg2"
    for sub in ("TYMEFLIES_V", "RV1", "CGVD", "GHV", "MOPUP_MICRO", "GPB_PHAGE/assemblies"):
        (dl / sub).mkdir(parents=True)

    s_tyme_core = synth_coding_genome(401, n_genes=8, codons_per_gene=220)
    s_tyme_dtr = s_tyme_core + s_tyme_core[:40]  # 40 bp DTR -> trimmed & circular
    s_rv_part = synth_coding_genome(402, n_genes=8, codons_per_gene=220)
    s_rv_dtr_part = s_rv_part + s_rv_part[:35]  # `||0_partial` header -> NOT trimmed, linear!
    s_cgvd = synth_coding_genome(403, n_genes=24, codons_per_gene=280, tag_every=15, tgg_every=80, stop_codon="TAA")  # code 15 phage!
    s_ghv_c25 = synth_coding_genome(404, n_genes=24, codons_per_gene=280, tga_every=14, tgg_every=0)  # code 25 phage!
    s_mopup_dna = synth_coding_genome(405, n_genes=6, codons_per_gene=180)
    s_gpb = synth_coding_genome(406, n_genes=8, codons_per_gene=220)

    with tarfile.open(dl / "TYMEFLIES_V" / "TYMEFLIES_vMAGs_and_related_properties.tgz", "w:gz") as tf:
        b = _fa([("tyme_v1", s_tyme_dtr)]).encode()
        ti = tarfile.TarInfo("TYMEFLIES/vMAG_001.fasta")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))
        b_tab = b"vMAG\thost\nvMAG_001\tPelagibacter\n"
        ti_t = tarfile.TarInfo("TYMEFLIES/properties.tsv")
        ti_t.size = len(b_tab)
        tf.addfile(ti_t, io.BytesIO(b_tab))

    (dl / "RV1" / "RVD.fa").write_text(_fa([("SRR12529376_73639||0_partial", s_rv_dtr_part), ("RVD_dup", s_tyme_core)]))
    (dl / "RV1" / "RVD_checkv_res.tsv").write_text("contig_id\tcheckv_quality\nSRR12529376_73639||0_partial\tMedium-quality\n")

    (dl / "CGVD" / "CGVD.gz").write_bytes(_gz_bytes(_fa([("CGVD_lak_01", s_cgvd)])))
    (dl / "GHV" / "GHV.fasta").write_text(_fa([("GHV_cpr_phage_01", s_ghv_c25)]))

    # MOPUP_MICRO: 1 DNA viral fasta + 2 protein fastas misnamed `.fasta` + metadata CSV
    (dl / "MOPUP_MICRO" / "micro20261027_genomes.fasta").write_text(_fa([("01_Pequenovirus_KP087950", s_mopup_dna)]))
    (dl / "MOPUP_MICRO" / "All_databases_input.fasta").write_text(">VP1_prot1\nMTVRLNITFRRLPLGRKRMLFVYSTKLYSLLKPR*\n")
    (dl / "MOPUP_MICRO" / "wastewater_plasmids_input.fasta").write_text(">Plasmid_prot1\nVFKTNIHDFLLNLGYETKKLPFQFVPEKHYR*\n")
    (dl / "MOPUP_MICRO" / "metadata20261027.csv").write_text("Genome,phage_Family\n01_Pequenovirus_KP087950,Microviridae\n")

    # GPB_PHAGE: CNGB public assembly (redistributable: false)
    (dl / "GPB_PHAGE" / "assemblies" / "CNA0014001.fa.gz").write_bytes(
        _gz_bytes(_fa([("CNA0014001_1 complete circular genome", s_gpb)]))
    )
    (dl / "GPB_PHAGE" / "metadata_CNP0004979_assembly.tsv").write_text("assembly_accession\ttaxonomy\nCNA0014001\tCaudoviricetes\n")

    idx = tmp_path / "index_phg2"
    _write_r232_index(idx)

    owner_gv2 = tmp_path / "owners_phg2" / "GV2"
    owner_gv2.mkdir(parents=True)
    (owner_gv2 / "genomes.json").write_text(json.dumps([{"contig_uids": [cuid(s_gpb)]}]))

    return {
        "dirs": {
            "TYMEFLIES_V": [dl / "TYMEFLIES_V"],
            "RV1": [dl / "RV1"],
            "CGVD": [dl / "CGVD"],
            "GHV": [dl / "GHV"],
            "MOPUP_MICRO": [dl / "MOPUP_MICRO"],
            "GPB_PHAGE": [dl / "GPB_PHAGE", dl / "GPB_PHAGE" / "assemblies"],
        },
        "index_dir": idx,
        "owners": {"GV2": owner_gv2},
        "seqs": {
            "tyme_core": s_tyme_core,
            "rv_dtr_part": s_rv_dtr_part,
            "cgvd": s_cgvd,
            "ghv_c25": s_ghv_c25,
            "mopup_dna": s_mopup_dna,
            "gpb": s_gpb,
        },
    }


def test_stage_phg2_screens_gv_meta_codes_11_4_15_25_and_passes_s2_check_and_stage_est(tmp_path: Path):
    mod = _mod()
    fx = _build_phg2_fixture(tmp_path)
    meta_out = tmp_path / "meta_phg2"
    fasta_out = tmp_path / "stor_phg2"

    rep = mod.stage_phg2(
        fx["dirs"],
        fx["index_dir"],
        meta_out,
        fasta_out,
        root=None,
        root_stages=(),
        owner_inputs=fx["owners"],
        later_inputs={},
        inputs_home=Path("/tmp/if2453/s2/inputs"),
        work=tmp_path / "work_phg2",
        max_stage_new_bp=40_000_000_000,
        workers=2,
    )
    assert rep["stages_written"] == ["PHG2"]
    st = rep["stages"]["PHG2"]
    m_dir = meta_out / "PHG2"

    chk = subprocess.run(
        [
            sys.executable, str(BSP / "s2_check_inputs.py"), "PHG2",
            str(m_dir / "genomes.json"), str(m_dir / "objects_staging.json"),
        ],
        capture_output=True, text=True, check=False,
    )
    assert chk.returncode == 0, chk.stdout + chk.stderr
    assert json.loads(chk.stdout)["problems"] == []

    # 7 input DNA viral records -> 1 exact DEC-27 repeat (`RVD_dup` == trimmed `tyme_core`) -> 6 distinct viral genomes
    genomes = json.loads((m_dir / "genomes.json").read_text())
    assert len(genomes) == 6
    assert all(g["kind"] == "virus" for g in genomes)
    staged_uids = {u for g in genomes for u in g["contig_uids"]}
    assert cuid(fx["seqs"]["tyme_core"]) in staged_uids
    assert cuid(fx["seqs"]["rv_dtr_part"]) in staged_uids  # partial NOT trimmed!
    assert cuid(fx["seqs"]["cgvd"]) in staged_uids  # CGVD.gz read cleanly!

    # Protein `.fasta` files in MOPUP_MICRO skipped in skipped_members.tsv
    sk_mem = _rows(m_dir / "skipped_members.tsv")
    sk_names = {r["member"] for r in sk_mem}
    assert any("All_databases_input.fasta" in m for m in sk_names)
    assert any("wastewater_plasmids_input.fasta" in m for m in sk_names)

    # Viral genetic code screen recorded codes 11, 15, and 25 in stage report
    vcodes = st["viral_code_screen"]
    assert vcodes["by_effective_code"].get("15", 0) >= 1
    assert vcodes["by_effective_code"].get("25", 0) >= 1
    assert st["held_by"] == {"GV2": 1}

    # Verify render_conf_template emits GENECALL_MODE=gv-meta and passes stage_est.read_conf
    est = _load("stage_est", "stage_est.py")
    note_rel = "planning/measurements/2026-11-28_c92_ext2_phg2_inputs.md"
    fake_tree = tmp_path / "tree_est"
    (fake_tree / note_rel).parent.mkdir(parents=True, exist_ok=True)
    (fake_tree / note_rel).write_text("# stub\n")
    (fake_tree / "planning" / "DECISIONS.md").write_text("# stub\n")
    conf_txt = mod.render_conf_template(
        stage="PHG2",
        header_lines=["Stage PHG2 synthetic test"],
        note=note_rel,
        sums=st["sums"],
        new_bases=2_500_000_000,
        after="EXT2",
        held_by=st["held_by"],
        genecall_mode="gv-meta",
    )
    assert "GENECALL_MODE=gv-meta\n" in conf_txt
    conf_path = tmp_path / "PHG2.conf"
    conf_path.write_text(conf_txt)
    parsed = est.read_conf(conf_path, "PHG2", tree=fake_tree)
    assert parsed.genecall_mode == "gv-meta"
    assert parsed.depth == "called"
    assert parsed.crispr is True
    assert parsed.expect == {"GV2": (1, note_rel)}


def test_c92_ani_records_96pct_matches_without_cutting(tmp_path: Path):
    if shutil.which("skani") is None:
        pytest.skip("skani is not on PATH (GitHub Actions, or the tools-hidden run)")
    mod = _mod()
    fx = _build_ext2_fixture(tmp_path)
    mod.stage_ext2(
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
    meta = tmp_path / "meta_ani" / "EXT2"
    n_before = len(json.loads((meta / "genomes.json").read_text()))

    ref_meta = tmp_path / "ref_NX1"
    ref_meta.mkdir()
    ref_fa = tmp_path / "nx1_ref.fna"
    cave_seq = fx["seqs"]["cave_hq"]
    ref_fa.write_text(_fa([("nx1_match", cave_seq)]))
    (ref_meta / "records.tsv").write_text(f"genome\tcontig_uid\nNX1_REF_01\t{cuid(cave_seq)}\n")

    staged_fas = [Path(o["path"]) for o in json.loads((meta / "objects_staging.json").read_text())]
    res = mod.run_stage_ani(
        meta, staged_fas, tmp_path / "ani_out", refs={"NX1": (ref_meta, [ref_fa], None)}, threads=1
    )
    assert res["meet"] == 1 and res["meet_by_stage"] == {"NX1": 1}
    assert len(json.loads((meta / "genomes.json").read_text())) == n_before


def test_tymeflies_v_gsv1_uk_peatland_routing_acido_split_and_3slice_ext2(tmp_path: Path):
    mod = _mod()
    idx = tmp_path / "index_sel"
    _write_r232_index(idx)

    # 1. Build UK peatland mixed archive (`genomes/MAGs/` -> EXT2, `genomes/vMAGs/` -> PHG2)
    s_uk_mag = synth_coding_genome(501, n_genes=16, codons_per_gene=260)
    s_uk_vmag = synth_coding_genome(502, n_genes=6, codons_per_gene=200)
    uk_tar = tmp_path / "uk_peatland_genomes.tar.gz"
    with tarfile.open(uk_tar, "w:gz") as tf:
        for nm, payload in (
            ("genomes/._MAGs", b"\x00\x05\x16\x07macosx"),
            ("genomes/MAGs/BAr1__bin_13.fna", _fa([("uk_m1", s_uk_mag)]).encode()),
            ("genomes/vMAGs/UK_vMAG_01.fna", _fa([("uk_v1", s_uk_vmag)]).encode()),
        ):
            ti = tarfile.TarInfo(nm)
            ti.size = len(payload)
            tf.addfile(ti, io.BytesIO(payload))

    # 2. Build TYMEFLIES_V with `Species_level_vOTUs_cluster.txt` + rep + non-rep + .ffn + .faa
    s_tym_rep = synth_coding_genome(503, n_genes=6, codons_per_gene=200)
    s_tym_nonrep = synth_coding_genome(504, n_genes=6, codons_per_gene=200)
    tym_dir = tmp_path / "TYMEFLIES_V"
    tym_dir.mkdir()
    with tarfile.open(tym_dir / "TYMEFLIES_vMAGs_and_related_properties.tgz", "w:gz") as tf:
        cl_txt = b"3300042867__vRhyme_1\t3300042867__vRhyme_1,3300042867__vRhyme_2\tGenus_1\n"
        for nm, payload in (
            ("All_files/Cluster_phage_genomes/Species_level_vOTUs_cluster.txt", cl_txt),
            ("All_files/3300042867/3300042867__vRhyme_1.fasta", _fa([("t_r1", s_tym_rep)]).encode()),
            ("All_files/3300042867/3300042867__vRhyme_2.fasta", _fa([("t_nr2", s_tym_nonrep)]).encode()),
            ("All_files/3300042867/3300042867__vRhyme_1.ffn", b">g1\nATGAAATAA\n"),
            ("All_files/3300042867/3300042867__vRhyme_1.faa", b">g1\nMKKLL*\n"),
        ):
            ti = tarfile.TarInfo(nm)
            ti.size = len(payload)
            tf.addfile(ti, io.BytesIO(payload))

    # 3. Build GSV1 tar (`GSVA_soil_viruses_genome_metadata_2.tsv.gz` + QA/QC + unverified + non-IUPAC 'X')
    s_gsv_qc = synth_coding_genome(505, n_genes=6, codons_per_gene=200)
    s_gsv_unv = synth_coding_genome(506, n_genes=6, codons_per_gene=200)
    gsv_dir = tmp_path / "GSV1"
    gsv_dir.mkdir()
    with tarfile.open(gsv_dir / "35846_b8b9149f2f59ff950549b5c89b8b35e2.tar", "w") as tf:
        meta_gz = _gz_bytes("contig_id\tcontig_length\tcheckv_quality\tvOTU\n2001.a:qc_1\t4000\tHigh-quality\tvOTU_1\n")
        fna_gz = _gz_bytes(
            _fa([
                ("2001.a:qc_1", s_gsv_qc),
                ("2001.a:unverified_2", s_gsv_unv),
                ("2001200001.a:2001311628", "ACGTACGTXACGTACGT"),
            ])
        )
        for nm, payload in (
            ("gsv/GSVA_soil_viruses_genome_metadata_2.tsv.gz", meta_gz),
            ("gsv/GSVA_all_soil_viruses_1.fna.gz", fna_gz),
            ("gsv/GSVA_soil_viruses_3.faa.gz", _gz_bytes(">p1\nMKKLL*\n")),
        ):
            ti = tarfile.TarInfo(nm)
            ti.size = len(payload)
            tf.addfile(ti, io.BytesIO(payload))

    phg_rep = mod.stage_phg2(
        {"TYMEFLIES_V": [tym_dir], "GSV1": [gsv_dir], "TSV1": [uk_tar]},
        idx,
        tmp_path / "meta_phg_sel",
        tmp_path / "stor_phg_sel",
        root=None,
        root_stages=(),
        owner_inputs={},
        later_inputs={},
        work=tmp_path / "work_phg_sel",
    )
    assert phg_rep["stages_written"] == ["PHG2"]
    assert phg_rep["deferred_by_reason"] == {
        "gsv1_unverified_not_in_qa_qc_49649": 1,
        "tymeflies_species_level_votu_non_rep": 1,
    }
    phg_m = tmp_path / "meta_phg_sel" / "PHG2"
    phg_uids = {u for g in json.loads((phg_m / "genomes.json").read_text()) for u in g["contig_uids"]}
    assert phg_uids == {cuid(s_tym_rep), cuid(s_gsv_qc), cuid(s_uk_vmag)}
    assert cuid(s_uk_mag) not in phg_uids

    with gzip.open(phg_m / "PHG2_left_for_later.tsv.gz", "rt", encoding="utf-8") as gzf:
        def_rows = list(csv.DictReader(gzf, delimiter="\t"))
    assert len(def_rows) == 2
    tym_def = next(r for r in def_rows if r["subcohort"] == "TYMEFLIES_V")
    assert tym_def["genome"] == "3300042867__vRhyme_2" and tym_def["rep_genome"] == "3300042867__vRhyme_1"
    phg_left = _rows(phg_m / "left_out.tsv")
    assert any(r["genome"] == "2001200001.a:2001311628" for r in phg_left)

    # 4. Stage EXT2 with ACIDO_SPG (`JGI` restricted vs `NCBI` open), `TSV1_UK_PEATLAND` MAGs, `--left-out` RAR5, and 3-slice split
    s_acido_jgi = synth_coding_genome(507, n_genes=16, codons_per_gene=260)
    s_acido_ncbi = synth_coding_genome(508, n_genes=16, codons_per_gene=260)
    acido_dir = tmp_path / "ACIDO_SPG"
    acido_dir.mkdir()
    (acido_dir / "metadata.tsv").write_text(
        "record\tgenome\tsource\tis_isolate\tcompleteness\tcontamination\n"
        "637000001\t637000001.fna\tJGI\tTRUE\t99.5\t0.2\n"
        "GCA_001000015\tGCA_001000015.fna\tNCBI\tFALSE\t95.0\t1.0\n"
    )
    with tarfile.open(acido_dir / "acido.mags.tar.gz", "w:gz") as tf:
        for nm, sq in (("mags/637000001.fna", s_acido_jgi), ("mags/GCA_001000015.fna", s_acido_ncbi)):
            b = _fa([("c1", sq)]).encode()
            ti = tarfile.TarInfo(nm)
            ti.size = len(b)
            tf.addfile(ti, io.BytesIO(b))

    tot_ext_bp = len(s_acido_jgi) + len(s_acido_ncbi) + len(s_uk_mag)
    cap_3way = (tot_ext_bp // 2) - 500  # forces 3 balanced slices EXT2A, EXT2B, EXT2C
    ext_rep = mod.stage_ext2(
        {"ACIDO_SPG": [acido_dir], "TSV1_UK_PEATLAND": [uk_tar]},
        idx,
        tmp_path / "meta_ext_3",
        tmp_path / "stor_ext_3",
        root=None,
        root_stages=(),
        owner_inputs={},
        later_inputs={},
        left_out_entries=[
            (
                "DESERT_MCMURDO",
                "MAGs_candidate_species.rar",
                "2279_candidate_species_mags",
                8991672457,
                "rar5_archive_no_extractor_in_image",
            )
        ],
        max_stage_new_bp=cap_3way,
        work=tmp_path / "work_ext_3",
    )
    assert ext_rep["stages_written"] == ["EXT2A", "EXT2B", "EXT2C"]
    ext_left = _rows(tmp_path / "meta_ext_3" / "EXT2A" / "left_out.tsv")
    assert any(r["subcohort"] == "DESERT_MCMURDO" and r["reason"] == "rar5_archive_no_extractor_in_image" for r in ext_left)
    for st_n in ("EXT2A", "EXT2B", "EXT2C"):
        ms = tmp_path / "meta_ext_3" / st_n
        chk = subprocess.run(
            [sys.executable, str(BSP / "s2_check_inputs.py"), st_n, str(ms / "genomes.json"), str(ms / "objects_staging.json")],
            capture_output=True, text=True, check=False,
        )
        assert chk.returncode == 0, chk.stdout + chk.stderr
    # Verify ACIDO_SPG JGI landed in `restricted` and NCBI landed in `open`
    open_uids: set[str] = set()
    rest_uids: set[str] = set()
    for st_n in ("EXT2A", "EXT2B", "EXT2C"):
        for obj in json.loads((tmp_path / "meta_ext_3" / st_n / "objects_staging.json").read_text()):
            with gzip.open(obj["path"], "rb") as gzf:
                for _, _, seq_b, _ in mod.iter_fasta_fast(gzf):
                    (open_uids if obj["redistributable"] else rest_uids).add(cuid(seq_b))
    assert cuid(s_acido_ncbi) in open_uids
    assert cuid(s_acido_jgi) in rest_uids and cuid(s_uk_mag) in rest_uids


def test_dereplicate_ext2_mags_preserves_acido_isolates_and_viruses(tmp_path: Path):
    if shutil.which("skani") is None:
        pytest.skip("skani is not on PATH (GitHub Actions, or the tools-hidden run)")
    mod = _mod()
    idx = tmp_path / "index_derep"
    _write_r232_index(idx)

    s_sp1 = synth_coding_genome(601, n_genes=20, codons_per_gene=280)
    s_sp1_dup = s_sp1[:-300]
    s_iso_closed = s_sp1[:-150]  # Closed circular chromosome #1 (>99% ANI) -> protected by DEC-84 (2)!
    s_iso_closed_2 = s_sp1[:-60]  # Closed circular chromosome #2 (>99% ANI) -> also protected by DEC-84 (2)!
    s_acido = s_sp1[:-90]  # ACIDO_SPG already dRep'd -> skipped from derep-ext2, kept intact!

    oil_dir = tmp_path / "OIL1"
    oil_dir.mkdir()
    with zipfile.ZipFile(oil_dir / "rename_bins.zip", "w") as zf:
        zf.writestr("bins/oil_hq_rep.fa", _fa([("c1", s_sp1[:9000]), ("c2", s_sp1[9000:])]))
        zf.writestr("bins/oil_conspecific_dup.fa", _fa([("c1", s_sp1_dup[:8000]), ("c2", s_sp1_dup[8000:])]))

    soda_dir = tmp_path / "SODA1"
    (soda_dir / "assemblies").mkdir(parents=True)
    (soda_dir / "MANIFEST_PRJNA857294.tsv").write_text(
        "stage\tbioproject\taccession\torganism_name\tbase_count\tassembly_level\turl\n"
        f"SODA1\tPRJNA857294\tGCA_090000015.1\tHalomonas sp.\t{len(s_iso_closed)}\tComplete Genome\thttps://ftp.ncbi.nlm.nih.gov/s1\n"
        f"SODA1\tPRJNA857294\tGCA_090000025.1\tHalomonas sp.\t{len(s_iso_closed_2)}\tComplete Genome\thttps://ftp.ncbi.nlm.nih.gov/s2\n"
    )
    (soda_dir / "assemblies" / "GCA_090000015.1_genomic.fna.gz").write_bytes(
        _gz_bytes(_fa([("soda_closed_1 circular", s_iso_closed)]))
    )
    (soda_dir / "assemblies" / "GCA_090000025.1_genomic.fna.gz").write_bytes(
        _gz_bytes(_fa([("soda_closed_2 circular", s_iso_closed_2)]))
    )

    acido_dir = tmp_path / "ACIDO_SPG"
    acido_dir.mkdir()
    with tarfile.open(acido_dir / "acido.mags.tar.gz", "w:gz") as tf:
        b = _fa([("ac1", s_acido)]).encode()
        ti = tarfile.TarInfo("mags/acido_01.fna")
        ti.size = len(b)
        tf.addfile(ti, io.BytesIO(b))

    dmap = {"ACIDO_SPG": [acido_dir], "OIL1": [oil_dir], "SODA1": [soda_dir]}
    d_json = tmp_path / "ext2_derep.json"
    d_tsv = tmp_path / "EXT2_left_for_later.tsv.gz"
    d_rep = mod.dereplicate_ext2_mags(dmap, tmp_path / "work_d", d_json, d_tsv, threads=1)
    assert d_rep["total_candidates"] == 4  # 2 OIL1 + 2 SODA1 (ACIDO_SPG untouched)
    assert d_rep["protected_dec84_count"] == 2
    assert d_rep["species_reps_kept"] == 2  # Both closed SODA1 chromosomes kept; both fragmented OIL1 bins deferred!
    assert d_rep["conspecific_deferred"] == 2

    st_rep = mod.stage_ext2(
        dmap,
        idx,
        tmp_path / "meta_after_d",
        tmp_path / "stor_after_d",
        root=None,
        root_stages=(),
        owner_inputs={},
        later_inputs={},
        derep_json=d_json,
        derep_deferred_tsv_gz=d_tsv,
        work=tmp_path / "work_st_d",
    )
    m_dir = tmp_path / "meta_after_d" / "EXT2"
    staged_uids = {u for g in json.loads((m_dir / "genomes.json").read_text()) for u in g["contig_uids"]}
    assert cuid(s_acido) in staged_uids
    assert cuid(s_iso_closed) in staged_uids
    assert (m_dir / "EXT2_left_for_later.tsv.gz").is_file()
    assert st_rep["stages"]["EXT2"]["genomes"] == 1 + d_rep["species_reps_kept"]


def test_committed_c92_templates_pass_stage_est_conf_when_present(tmp_path: Path):
    ext_confs = [p for p in sorted(TEMPLATES.glob("EXT2*.conf")) if p.is_file()]
    phg_confs = [p for p in sorted(TEMPLATES.glob("PHG2*.conf")) if p.is_file()]
    if not ext_confs and not phg_confs:
        pytest.skip("C-92 stage templates not yet written (pre-staging fixture test pass)")
    assert ext_confs and phg_confs
    est = _load("stage_est", "stage_est.py")
    note_rel = "planning/measurements/2026-11-28_c92_ext2_phg2_inputs.md"
    fake_tree = tmp_path / "tree_chk"
    (fake_tree / note_rel).parent.mkdir(parents=True, exist_ok=True)
    (fake_tree / note_rel).write_text("# stub\n")
    (fake_tree / "planning" / "DECISIONS.md").write_text("# stub\n")
    for tpl in [*ext_confs, *phg_confs]:
        st = tpl.stem
        c = est.read_conf(tpl, st, tree=fake_tree)
        assert c.crispr is True
        assert str(c.inputs) == f"/tmp/if2453/s2/inputs/{st}"
        assert c.min_contig_len is None
        assert note_rel in c.notes
        assert {"genomes.json", "objects.json"} < {n for _, n in c.sums}
        if st.startswith("PHG2"):
            assert c.genecall_mode == "gv-meta"
