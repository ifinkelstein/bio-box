"""Card C-88 (DEC-80, DEC-88): stage the next `tower`-landed extremophile and archaeal cohorts for `r26.11.6`:
`ARC2` (`ARC1` + `ASG2` + `AVGD` + `METHANOGEN_V`), `GHM1` (`GHM1_VHM1` + `WUS_HS1`), and `SEGC1` (`01.MAG.tar.xz`,
or `SEGC1A` + `SEGC1B` if net-new bases exceed 40 Gbp).

All oracles in this file are constructed independently of the stager: `contig_uid` and `genome_uid` directly from
`blake3`; synthetic coding sequences with controlled stop codons (`TGA` vs `TAA`/`TAG`) to exercise genetic codes
`11`, `4`, and `25`; archive members whose outer names disagree with their inner magic bytes (gzip named `.fa`, plain
named `.fa.gz`, xz, bzip2, AppleDouble `._*`, GenBank `.gbk` BGC slices, `.faa` proteins, short CRISPR spacers, and
16S rRNA slices); hand-built `GTDB R232` and `GlobDB r232` Parquet tables; and brute-force prefix ownership sets.
Every test runs under both the normal `PATH` and `PATH=/usr/bin:/bin` (GitHub Actions has no pod binaries).
"""

from __future__ import annotations

import bz2
from collections import Counter
import csv
import gzip
import importlib.util
import io
import json
import lzma
import random
import subprocess
import sys
import tarfile
import zipfile
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from blake3 import blake3

pytestmark = pytest.mark.covers("C-88")

REPO = Path(__file__).resolve().parents[2]
BSP = REPO / "scripts" / "stress" / "build_stage_pod"
TEMPLATES = BSP / "stages" / "templates"
NOTE = "planning/measurements/2026-11-27_c88_segc1_ghm1_arc2_inputs.md"
ROOT13 = ("S1", "P1", "P2", "P3", "P4", "P5", "P6", "H1", "PL1", "C5", "V1", "G1", "SPX1")


def _load(name: str, file: str):
    if str(BSP) not in sys.path:
        sys.path.insert(0, str(BSP))
    spec = importlib.util.spec_from_file_location(name, BSP / file)
    if spec is None or spec.loader is None:
        raise FileNotFoundError(BSP / file)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def _mod():
    return _load("c88_segc1_ghm1_arc2_inputs", "c88_segc1_ghm1_arc2_inputs.py")


@pytest.fixture(params=["normal-path", "tools-hidden"], autouse=True)
def path_mode(request, monkeypatch):
    if request.param == "tools-hidden":
        monkeypatch.setenv("PATH", "/usr/bin:/bin")
    return request.param


def cuid_bytes(seq: str | bytes) -> bytes:
    raw = seq.upper().encode("ascii") if isinstance(seq, str) else seq.upper()
    return blake3(raw).digest(length=16)


def cuid(seq: str | bytes) -> str:
    return cuid_bytes(seq).hex()


def guid(seqs: list[str]) -> str:
    seen = list(dict.fromkeys(cuid_bytes(s) for s in seqs))
    return blake3(b"".join(sorted(seen))).digest(length=16).hex()


def seq_of(seed: int, n: int, alphabet: str = "ACGT") -> str:
    rng = random.Random(seed)
    return "".join(rng.choice(alphabet) for _ in range(n))


_SENSE_61 = [
    a + b + d for a in "ACGT" for b in "ACGT" for d in "ACGT" if (a + b + d) not in ("TAA", "TAG", "TGA")
]


def synthetic_coding_genome(seed: int, *, n_genes: int = 115, codons_per_gene: int = 280, uga_every: int = 0) -> str:
    """Construct a synthetic prokaryotic genome (>= 100 kbp) with balanced 61 sense codons + RBS + ATG..TAA ORFs;
    when `uga_every > 0`, insert in-frame `TGA` codons every `uga_every` sense codons so code-11 truncates ORFs
    while code-4 / code-25 read through."""
    rng = random.Random(seed)
    parts = ["A" * 40]
    for _ in range(n_genes):
        spacer = "".join(rng.choice("ACGT") for _ in range(7))
        codons = [rng.choice(_SENSE_61) for _ in range(codons_per_gene - 2)]
        if uga_every > 0:
            for k in range(uga_every, len(codons), uga_every):
                codons[k] = "TGA"
        inter = "".join(rng.choice("AT") for _ in range(25)) + "AGGAGG" + spacer
        parts.append(inter + "ATG" + "".join(codons) + "TAA")
    parts.append("T" * 40)
    return "".join(parts)


def _fa(records: list[tuple[str, str]], width: int = 70) -> bytes:
    out = io.StringIO()
    for hdr, s in records:
        out.write(f">{hdr}\n")
        for i in range(0, len(s), width):
            out.write(s[i : i + width] + "\n")
    return out.getvalue().encode("utf-8")


def _gz_lines(path: Path) -> list[str]:
    return gzip.decompress(path.read_bytes()).decode("utf-8").splitlines()


def _rows(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tar(path: Path, members: list[tuple[str, bytes]], *, outer: str = "xz", dirs: tuple[str, ...] = ()) -> None:
    mode = {"xz": "w:xz", "gz": "w:gz", "bz2": "w:bz2", "none": "w"}[outer]
    with tarfile.open(path, mode) as tf:
        for d in dirs:
            ti = tarfile.TarInfo(d)
            ti.type = tarfile.DIRTYPE
            ti.mtime = 0
            tf.addfile(ti)
        for name, data in members:
            ti = tarfile.TarInfo(name)
            ti.size = len(data)
            ti.mtime = 0
            tf.addfile(ti, io.BytesIO(data))


def write_zip(path: Path, members: list[tuple[str, bytes]], *, dirs: tuple[str, ...] = ()) -> None:
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for d in dirs:
            zi = zipfile.ZipInfo(d.rstrip("/") + "/", date_time=(2026, 1, 1, 0, 0, 0))
            zf.writestr(zi, b"")
        for name, data in members:
            zi = zipfile.ZipInfo(name, date_time=(2026, 1, 1, 0, 0, 0))
            zf.writestr(zi, data, compress_type=zipfile.ZIP_DEFLATED)


def write_minimal_xlsx(path: Path, sheet_name: str, rows: list[list[str]]) -> None:
    """Write a minimal valid OOXML `.xlsx` workbook (sharedStrings + sheet1) using only the standard library."""
    strings: list[str] = []
    s_idx: dict[str, int] = {}
    for r in rows:
        for cell in r:
            if cell not in s_idx:
                s_idx[cell] = len(strings)
                strings.append(cell)

    def esc(x: str) -> str:
        return x.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace('"', "&quot;")

    def col_name(idx: int) -> str:
        out = ""
        n = idx + 1
        while n > 0:
            n, rem = divmod(n - 1, 26)
            out = chr(65 + rem) + out
        return out

    sst = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<sst xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        f'count="{len(strings)}" uniqueCount="{len(strings)}">'
        + "".join(f"<si><t>{esc(s)}</t></si>" for s in strings)
        + "</sst>"
    )
    row_xml = []
    for r_i, r in enumerate(rows, 1):
        cells = "".join(
            f'<c r="{col_name(c_i)}{r_i}" t="s"><v>{s_idx[val]}</v></c>' for c_i, val in enumerate(r)
        )
        row_xml.append(f'<row r="{r_i}">{cells}</row>')
    sheet = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        f"<sheetData>{''.join(row_xml)}</sheetData></worksheet>"
    )
    wb = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
        f'<sheets><sheet name="{esc(sheet_name)}" sheetId="1" r:id="rId1"/></sheets></workbook>'
    )
    rels = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" '
        'Target="worksheets/sheet1.xml"/>'
        '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/sharedStrings" '
        'Target="sharedStrings.xml"/></Relationships>'
    )
    root_rels = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" '
        'Target="xl/workbook.xml"/></Relationships>'
    )
    ctypes = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        '</Types>'
    )
    write_zip(
        path,
        [
            ("[Content_Types].xml", ctypes.encode()),
            ("_rels/.rels", root_rels.encode()),
            ("xl/workbook.xml", wb.encode()),
            ("xl/_rels/workbook.xml.rels", rels.encode()),
            ("xl/sharedStrings.xml", sst.encode()),
            ("xl/worksheets/sheet1.xml", sheet.encode()),
        ],
    )


def write_r232_index(d: Path) -> None:
    d.mkdir(parents=True, exist_ok=True)
    pq.write_table(
        pa.table(
            {
                "accession": ["GCA_000007185", "GCF_053494835", "GCA_022780185"],
                "genbank_accession": ["GCA_000007185", "GCA_053494835", "GCA_022780185"],
                "is_representative": [True, False, True],
                "representative": ["GCA_000007185", "GCF_013177315", "GCA_022780185"],
                "species": ["Methanopyrus kandleri", "Thermoleptolyngbya sp1", "Methanobrevibacter sp2"],
            }
        ),
        d / "gtdb_r232.parquet",
    )
    pq.write_table(
        pa.table(
            {
                "globdb_id": ["GCA_000007185", "GEM_0001"],
                "insdc_accession": ["GCA_000007185", "GCA_999999995"],
                "original_id": [None, "gem_1"],
                "cluster_id": [None, "c1"],
            }
        ),
        d / "globdb_r232.parquet",
    )


# ==================================================================================================================
# 1. Streaming census across .tar.xz, .tar.gz, .zip, and .fa.gz (magic bytes, proteins, BGCs, AppleDouble, Parquet)
# ==================================================================================================================

S_A1, S_A2 = seq_of(1, 2400), seq_of(2, 1300)
S_B1 = seq_of(3, 2900)
S_C1 = seq_of(4, 1700)
S_PROT = seq_of(5, 320, "ACDEFGHIKLMNPQRSTVWY")
S_ALN = seq_of(6, 200) + "-" * 25 + seq_of(7, 200)
GBK_BGC = (
    b"LOCUS       SEMGC_MAG_00001_1   5200 bp    DNA     linear   UNK\n"
    b"FEATURES             Location/Qualifiers\n"
    b"     region          1..5200\n"
    b"                     /product=\"NRPS\"\n"
    b"ORIGIN\n"
    b"        1 acgtacgtac gtacgtacgt\n//\n"
)
APPLE_DOUBLE = b"\x00\x05\x16\x07\x00\x02\x00\x00Mac OS X        " + b"\x00" * 40


def test_open_member_detects_magic_bytes_independent_of_name():
    mod = _mod()
    for raw, want in (
        (b">a\nACGT\n", "none"),
        (gzip.compress(b">a\nACGT\n", mtime=0), "gzip"),
        (bz2.compress(b">a\nACGT\n"), "bzip2"),
        (lzma.compress(b">a\nACGT\n"), "xz"),
    ):
        comp, stream = mod.open_member(io.BytesIO(raw))
        assert comp == want and stream is not None and stream.read() == b">a\nACGT\n"
    for magic, want in ((b"\x28\xb5\x2f\xfdrest", "zstd"), (b"Rar!\x1a\x07\x01\x00rest", "rar")):
        comp, stream = mod.open_member(io.BytesIO(magic))
        assert comp == want and stream is None


@pytest.mark.parametrize("archive_kind", ["tar.xz", "tar.gz", "zip"])
def test_streaming_census_across_tar_xz_tar_gz_and_zip_records_magic_and_uids(tmp_path, archive_kind):
    mod = _mod()
    members = [
        ("mags/M1.fa.gz", _fa([("M1_1", S_A1), ("M1_2", S_A2)])),          # plain bytes named .fa.gz
        ("mags/M2.fa", gzip.compress(_fa([("M2_1", S_B1)]), mtime=0)),     # gzip bytes named .fa
        ("mags/M3.fna.xz", lzma.compress(_fa([("M3_1", S_C1)]))),          # xz member
        ("mags/._M2.fa", APPLE_DOUBLE),                                    # AppleDouble resource fork
        ("prot/M1.faa", _fa([("p1", S_PROT)])),                            # protein FASTA
        ("aln/M1.msa.fa", _fa([("a1", S_ALN)])),                           # alignment with gaps
        ("bgc/SEMGC_MAG_00001_1.region001.gbk", GBK_BGC),                  # antiSMASH GenBank BGC slice
        ("meta/summary.tsv", b"genome\tcompleteness\nM1\t95.0\n"),         # TSV metadata
        ("mags/empty.fna", b""),                                           # empty file
    ]
    arc = tmp_path / f"input.{archive_kind}"
    if archive_kind == "zip":
        write_zip(arc, members, dirs=("mags/",))
    elif archive_kind == "tar.xz":
        write_tar(arc, members, outer="xz", dirs=("mags/",))
    else:
        write_tar(arc, members, outer="gz", dirs=("mags/",))

    out_tsv = tmp_path / "census.tsv"
    rec_pq = tmp_path / "records.parquet"
    summary = mod.census(arc, out_tsv, records_parquet=rec_pq)
    rows = {r["member"]: r for r in _rows(out_tsv)}
    assert list(rows) == [n for n, _ in members]
    assert {k: rows[k]["compression"] for k in ("mags/M1.fa.gz", "mags/M2.fa", "mags/M3.fna.xz")} == {
        "mags/M1.fa.gz": "none",
        "mags/M2.fa": "gzip",
        "mags/M3.fna.xz": "xz",
    }
    assert {k: rows[k]["kind"] for k in rows} == {
        "mags/M1.fa.gz": "dna",
        "mags/M2.fa": "dna",
        "mags/M3.fna.xz": "dna",
        "mags/._M2.fa": "binary",
        "prot/M1.faa": "protein",
        "aln/M1.msa.fa": "dna_with_gaps",
        "bgc/SEMGC_MAG_00001_1.region001.gbk": "gbk",
        "meta/summary.tsv": "text",
        "mags/empty.fna": "empty",
    }
    assert summary["by_kind"]["dna"] == {
        "members": 3,
        "records": 4,
        "bases": len(S_A1) + len(S_A2) + len(S_B1) + len(S_C1),
    }
    pq_rows = pq.read_table(rec_pq).to_pylist()
    assert [(r["member"], r["record_ordinal"], r["contig_uid"].hex(), r["length"]) for r in pq_rows] == [
        ("mags/M1.fa.gz", 0, cuid(S_A1), len(S_A1)),
        ("mags/M1.fa.gz", 1, cuid(S_A2), len(S_A2)),
        ("mags/M2.fa", 0, cuid(S_B1), len(S_B1)),
        ("mags/M3.fna.xz", 0, cuid(S_C1), len(S_C1)),
    ]


def test_census_standalone_fa_gz_and_corrupt_archive_refusal(tmp_path):
    mod = _mod()
    fa_gz = tmp_path / "viruses.fa.gz"
    fa_gz.write_bytes(gzip.compress(_fa([("v1", S_A1), ("v2", S_B1)]), mtime=0))
    out_tsv = tmp_path / "fa_census.tsv"
    s = mod.census(fa_gz, out_tsv)
    assert s["by_kind"]["dna"] == {"members": 1, "records": 2, "bases": len(S_A1) + len(S_B1)}

    bad = tmp_path / "corrupt.tar.xz"
    bad.write_bytes(b"\xfd7zXZ\x00" + b"\x00" * 64)
    bad_out = tmp_path / "bad.tsv"
    with pytest.raises(mod.Refused, match="not a readable"):
        mod.census(bad, bad_out)
    assert not bad_out.exists()


@pytest.mark.parametrize("block", [5, 7, 64, 1 << 22])
def test_parse_fasta_block_reader_matches_biobox_fasta(tmp_path, monkeypatch, block):
    mod = _mod()
    from biobox import fasta

    recs = [("r1 desc", seq_of(11, 145)), ("r2", seq_of(12, 1)), ("r3 k", seq_of(13, 83))]
    raw = _fa(recs, width=17).replace(b"\n", b"\r\n", 5).rstrip(b"\n")
    p = tmp_path / "t.fa"
    p.write_bytes(raw)
    want = [(r.header.encode() if isinstance(r.header, str) else r.header, r.seq) for r in fasta.iter_records(p)]
    monkeypatch.setattr(mod, "BLOCK", block)
    got: list[list] = []
    mod.parse_fasta(io.BytesIO(raw), lambda h: got.append([h, b""]), lambda s: got[-1].__setitem__(1, got[-1][1] + s))
    assert [(h, s) for h, s in got] == want


# ==================================================================================================================
# 2. 56-stage prefix ownership index builder vs brute-force oracle
# ==================================================================================================================

def test_build_owners_index_respects_first_owner_precedence(tmp_path):
    mod = _mod()
    root = tmp_path / "root"
    for st, seqs in (("S1", [S_A1]), ("G1", [S_A1, S_A2])):
        part_dir = root / "l0seq" / "contig_index" / f"stage={st}"
        part_dir.mkdir(parents=True)
        pq.write_table(
            pa.table(
                {
                    "contig_uid": pa.array([cuid_bytes(s) for s in seqs], type=pa.binary(16)),
                    "raw_digest": pa.array([b"\x00" * 32 for _ in seqs], type=pa.binary(32)),
                    "contig_len": pa.array([len(s) for s in seqs], type=pa.int64()),
                    "is_default_variant": pa.array([st == "S1" or s != S_A1 for s in seqs], type=pa.bool_()),
                }
            ),
            part_dir / "part-0.parquet",
        )
    s_v2 = tmp_path / "s2" / "V2"
    s_grare1 = tmp_path / "c75" / "GRARE1"
    s_v2.mkdir(parents=True)
    s_grare1.mkdir(parents=True)
    # V2 claims S_A2 (already owned by G1 -> stays G1) and S_B1 (new -> V2); GRARE1 claims S_B1 (stays V2) and S_C1
    (s_v2 / "genomes.json").write_text(json.dumps([{"contig_uids": [cuid(S_A2), cuid(S_B1)]}]))
    (s_grare1 / "genomes.json").write_text(json.dumps([{"contig_uids": [cuid(S_B1), cuid(S_C1)]}]))

    out_pq = tmp_path / "owners.parquet"
    info = mod.build_owners_index(
        root=root,
        root_stages=("S1", "G1"),
        stage_dirs=[("V2", s_v2), ("GRARE1", s_grare1)],
        out_parquet=out_pq,
        work=tmp_path / "work",
    )
    got = {r["contig_uid"].hex(): r["owner"] for r in pq.read_table(out_pq).to_pylist()}
    assert got == {
        cuid(S_A1): "S1",
        cuid(S_A2): "G1",
        cuid(S_B1): "V2",
        cuid(S_C1): "GRARE1",
    }
    assert info["owned_contigs"] == 4


# ==================================================================================================================
# 3. Cohort ARC2: archaea (codes 11, 4, 25) + archaeal viruses + methanogen plasmids, spacer/16S filtering, DEC-27
# ==================================================================================================================

def test_arc2_multi_source_staging_screens_codes_separates_realms_and_passes_s2_check(tmp_path):
    mod = _mod()
    seq_c11 = synthetic_coding_genome(101, n_genes=115, codons_per_gene=280, uga_every=0)
    seq_c4 = synthetic_coding_genome(102, n_genes=115, codons_per_gene=280, uga_every=28)
    seq_c25 = synthetic_coding_genome(103, n_genes=115, codons_per_gene=280, uga_every=28)
    seq_asg_mge = seq_of(104, 8500)
    seq_opia = seq_of(105, 12000)
    seq_avgd_v1 = seq_of(106, 9500)
    seq_avgd_host = seq_of(107, 22000)
    seq_meth_v1 = seq_of(108, 14000)
    seq_meth_pl = seq_of(109, 6200)
    seq_meth_mag = seq_of(110, 24000)

    # ARC1: fna.zip (including an exact DEC-27 duplicate genome, a code-4 hint, and a code-25 hint) + supp xlsx + 16S
    arc1_dir = tmp_path / "dl" / "ARC1"
    arc1_dir.mkdir(parents=True)
    write_zip(
        arc1_dir / "fna.zip",
        [
            ("fna/GCA_000007185.1_ASM718v1_genomic.fna", _fa([("c1", seq_c11)])),
            ("fna/ARC_dup_of_7185.fna", _fa([("dup_c1", seq_c11)])),
            ("fna/ARC_code4_test.fna", _fa([("c4_1", seq_c4)])),
            ("fna/ARC_code25_test.fna", _fa([("c25_1", seq_c25)])),
        ],
        dirs=("fna/",),
    )
    write_minimal_xlsx(
        arc1_dir / "ArchaeaHQv2-Supp_tables.xlsx",
        "Genomes",
        [
            ["Genome", "GTDB_taxonomy", "Completeness", "Contamination"],
            ["GCA_000007185.1_ASM718v1_genomic", "d__Archaea;p__Methanobacteriota;g__Methanopyrus;s__", "98.2", "0.4"],
            ["ARC_dup_of_7185", "d__Archaea;p__Methanobacteriota;g__Methanopyrus;s__", "98.2", "0.4"],
            ["ARC_code4_test", "d__Bacteria;g__Mycoplasma;s__", "92.0", "1.1"],
            ["ARC_code25_test", "d__Bacteria;p__Patescibacteria;g__Absconditabacteria;s__", "88.0", "1.5"],
        ],
    )
    (arc1_dir / "Archaea_HQ-16S.fasta").write_bytes(_fa([("GCA_000007185#16S_rRNA", seq_of(111, 1480))]))

    # ASG2: 1 integrative MGE + 1 Opia virus + Annotations.txt
    asg2_dir = tmp_path / "dl" / "ASG2"
    asg2_dir.mkdir(parents=True)
    (asg2_dir / "Ata-1_iMGE-i_Yucahu.fna").write_bytes(_fa([("gnl|UU|HCCCACGI_1", seq_asg_mge)]))
    (asg2_dir / "Ata-2_virus_2829_Opia.fna").write_bytes(_fa([("gnl|UU|GDBJDMBD_1", seq_opia)]))
    (asg2_dir / "Annotations.txt").write_text("accession\tCOG\nx\t-\n")

    # AVGD: Archaeal-viruses.fasta (including one viral contig that duplicates seq_c11 to test call-input safety!)
    # + Archaeal_genomes.zip + detecting_archaeal-viruses.sh
    avgd_dir = tmp_path / "dl" / "AVGD"
    avgd_dir.mkdir(parents=True)
    (avgd_dir / "Archaeal-viruses.fasta").write_bytes(
        _fa([("C1-PGV_DBV1", seq_avgd_v1), ("PROV_DUP_HOST", seq_c11)])
    )
    write_zip(
        avgd_dir / "Archaeal_genomes.zip",
        [("Archaeal genomes/pig-other2-archaea-GCA_022780185.1_ASM2278018v1_genomic.fasta", _fa([("h1", seq_avgd_host)]))],
        dirs=("Archaeal genomes/",),
    )
    (avgd_dir / "detecting_archaeal-viruses.sh").write_text("#!/bin/sh\necho hi\n")

    # METHANOGEN_V: viruses + plasmids + animal_gut_MAGs.zip (with __MACOSX fork) + CRISPRdb spacers
    meth_dir = tmp_path / "dl" / "METHANOGEN_V"
    meth_dir.mkdir(parents=True)
    (meth_dir / "viruses_of_methanoges_v1.2.fna").write_bytes(_fa([("vir003", seq_meth_v1)]))
    (meth_dir / "plasmids_of_methanogens_v1.1.fna").write_bytes(_fa([("plas001", seq_meth_pl)]))
    write_zip(
        meth_dir / "animal_gut_MAGs.zip",
        [
            ("animal gut MAGs/Pig88_bin21.fna", _fa([("m1", seq_meth_mag)])),
            ("__MACOSX/animal gut MAGs/._Pig88_bin21.fna", APPLE_DOUBLE),
        ],
        dirs=("animal gut MAGs/",),
    )
    (meth_dir / "CRISPRdb_methanogens.fa").write_bytes(_fa([("spacer1;size=52", "GTAGATGATCGGATCAAAGCAGAAAACAGTACTGAA")]))

    idx_dir = tmp_path / "index"
    write_r232_index(idx_dir)

    # Prior owners: G1 holds seq_avgd_host; GRARE3 holds seq_meth_v1
    owners_pq = tmp_path / "owners.parquet"
    pq.write_table(
        pa.table(
            {
                "contig_uid": pa.array([cuid_bytes(seq_avgd_host), cuid_bytes(seq_meth_v1)], type=pa.binary(16)),
                "owner": pa.array(["G1", "GRARE3"], type=pa.string()),
            }
        ),
        owners_pq,
    )

    rep1 = mod.stage_arc2(
        arc1_zip=arc1_dir / "fna.zip",
        arc1_xlsx=arc1_dir / "ArchaeaHQv2-Supp_tables.xlsx",
        arc1_16s=arc1_dir / "Archaea_HQ-16S.fasta",
        asg2_dir=asg2_dir,
        avgd_dir=avgd_dir,
        meth_dir=meth_dir,
        index_dir=idx_dir,
        meta_out=tmp_path / "meta_a",
        fasta_out=tmp_path / "stor_a",
        owners_parquet=owners_pq,
        later_inputs={},
        inputs_home=Path("/tmp/if2453/s2/inputs"),
        work=tmp_path / "work_a",
        min_stor_bytes=20_000,  # force large FASTA to stor_a, small FASTAs to meta_a
        workers=2,
    )
    rep2 = mod.stage_arc2(
        arc1_zip=arc1_dir / "fna.zip",
        arc1_xlsx=arc1_dir / "ArchaeaHQv2-Supp_tables.xlsx",
        arc1_16s=arc1_dir / "Archaea_HQ-16S.fasta",
        asg2_dir=asg2_dir,
        avgd_dir=avgd_dir,
        meth_dir=meth_dir,
        index_dir=idx_dir,
        meta_out=tmp_path / "meta_b",
        fasta_out=tmp_path / "stor_b",
        owners_parquet=owners_pq,
        later_inputs={},
        inputs_home=Path("/tmp/if2453/s2/inputs"),
        work=tmp_path / "work_b",
        min_stor_bytes=20_000,
        workers=1,
    )

    meta_a = tmp_path / "meta_a" / "ARC2"
    stor_a = tmp_path / "stor_a" / "ARC2"
    # Every file placed on stor_a must obey >= min_stor_bytes
    for f in stor_a.iterdir():
        assert f.stat().st_size >= 20_000, f"{f} under min_stor_bytes"

    genomes = json.loads((meta_a / "genomes.json").read_text())
    by_kind = {}
    for g in genomes:
        by_kind.setdefault(g["kind"], []).append(g)
    # Prokaryotes: 3 distinct ARC1 (dup collapsed) + 1 ASG2 MGE + 1 AVGD host + 1 METHANOGEN_V gut MAG = 6
    assert len(by_kind["prokaryote"]) == 6
    # Viruses: 1 ASG2 Opia + 1 AVGD virus (PROV_DUP_HOST skipped due to kind conflict with prokaryote) + 1 METHANOGEN_V = 3
    assert len(by_kind["virus"]) == 3
    # Plasmids: 1 METHANOGEN_V plasmid
    assert len(by_kind["plasmid"]) == 1

    codes = {g["contig_uids"][0]: g["genetic_code"] for g in by_kind["prokaryote"]}
    assert codes[cuid(seq_c11)] == 11
    assert codes[cuid(seq_c4)] == 4
    assert codes[cuid(seq_c25)] == 25

    assert rep1["held_by"] == {"G1": 1, "GRARE3": 1}
    assert rep1["genomes_repeated"] == 1
    st = {r["genome"]: r["r232_status"] for r in _rows(meta_a / "r232_status.tsv")}
    assert st["GCA_000007185.1_ASM718v1_genomic"] == "in_gtdb_and_globdb_r232"
    assert st["pig-other2-archaea-GCA_022780185.1_ASM2278018v1_genomic"] == "in_gtdb_r232"

    left = {r["member"]: r["reason"] for r in _rows(meta_a / "left_out.tsv")}
    assert any("16S" in v for v in left.values())
    assert any("CRISPR" in v or "spacer" in v for v in left.values())

    # Byte-identical across workers=2 and workers=1
    for fn in ("genomes.json", "objects.json", "records.tsv", "r232_status.tsv", "genetic_codes.tsv", "left_out.tsv"):
        assert (meta_a / fn).read_bytes() == (tmp_path / "meta_b" / "ARC2" / fn).read_bytes(), fn

    chk = subprocess.run(
        [sys.executable, str(BSP / "s2_check_inputs.py"), "ARC2", str(meta_a / "genomes.json"), str(meta_a / "objects_staging.json")],
        capture_output=True,
        text=True,
        check=False,
    )
    assert chk.returncode == 0, chk.stdout + chk.stderr
    assert json.loads(chk.stdout)["problems"] == []


# ==================================================================================================================
# 4. Cohort GHM1: GHM1_VHM1 (MAGs + vOTUs if present) + WUS_HS1 (hot-spring MAGs + GenBank r232 + ARC2 later overlap)
# ==================================================================================================================

def test_ghm1_staging_separates_prokaryote_and_virus_and_records_arc2_later_overlap(tmp_path):
    mod = _mod()
    s_ghm1 = seq_of(201, 26000)
    s_ghm2 = seq_of(202, 21000)
    s_vhm1 = seq_of(203, 11000)
    s_wus1 = seq_of(204, 28000)

    ghm_dir = tmp_path / "dl" / "GHM1_VHM1"
    ghm_dir.mkdir(parents=True)
    write_tar(
        ghm_dir / "ALL-MAGs.tar.gz",
        [
            ("ALL-MAGs/GHM_0001.fa", _fa([("k1", s_ghm1)])),
            ("ALL-MAGs/GHM_0002.fa", _fa([("k2", s_ghm2)])),
        ],
        outer="gz",
        dirs=("ALL-MAGs/",),
    )
    write_minimal_xlsx(
        ghm_dir / "ALL-MAG-summary.xlsx",
        "MAGs",
        [
            ["Genomic characteristics and taxonomic information of MAGs in the GHM catalog.", "", "", ""],
            ["GenomeID\n(ANI0.95 of OTU representative sequences are marked with*)", "GTDB_classification", "Completeness", "Contamination"],
            ["*GHM_0001", "d__Archaea;p__Thermoproteota;g__Sulfolobus;s__", "96.5", "0.8"],
            ["GHM_0002", "d__Bacteria;p__Aquificota;g__Hydrogenobacter;s__", "78.0", "2.1"],
        ],
    )
    (ghm_dir / "README.txt").write_text("GHM MAG dataset\n")
    # Optional viral FASTA if VHM sequences are supplied alongside MAGs
    vhm_fa = ghm_dir / "VHM_vOTUs.fna.gz"
    vhm_fa.write_bytes(gzip.compress(_fa([("VHM_vOTU_001", s_vhm1)]), mtime=0))

    wus_dir = tmp_path / "dl" / "WUS_HS1"
    wus_dir.mkdir(parents=True)
    write_tar(
        wus_dir / "Data_06_-_MAGs.tar",
        [
            ("./._AA01.MAG06.fasta.gz", APPLE_DOUBLE),
            ("./AA01.MAG06.fasta.gz", gzip.compress(_fa([("ctg1", s_wus1)]), mtime=0)),
        ],
        outer="none",
        dirs=("./",),
    )
    (wus_dir / "Data_07_-_MAG_metadata.tsv").write_text(
        "MAG\traw_gtdb_taxonomy\tCompleteness\tContamination\tGenBank_accession\tBioSample\n"
        "AA01.MAG06\td__Bacteria;p__Cyanobacteriota;g__Thermoleptolyngbya;s__\t95.65\t0.31\tGCF_053494835.1\tSAMN51250330\n"
    )

    idx_dir = tmp_path / "index"
    write_r232_index(idx_dir)
    owners_pq = tmp_path / "owners.parquet"
    pq.write_table(
        pa.table({"contig_uid": pa.array([cuid_bytes(s_ghm2)], type=pa.binary(16)), "owner": pa.array(["SPX1"])}),
        owners_pq,
    )
    arc2_meta = tmp_path / "ARC2"
    arc2_meta.mkdir()
    (arc2_meta / "genomes.json").write_text(json.dumps([{"contig_uids": [cuid(s_ghm1)]}]))

    rep = mod.stage_ghm1(
        ghm_tar=ghm_dir / "ALL-MAGs.tar.gz",
        ghm_xlsx=ghm_dir / "ALL-MAG-summary.xlsx",
        vhm_paths=[vhm_fa],
        wus_tar=wus_dir / "Data_06_-_MAGs.tar",
        wus_meta_tsv=wus_dir / "Data_07_-_MAG_metadata.tsv",
        index_dir=idx_dir,
        meta_out=tmp_path / "meta",
        fasta_out=tmp_path / "stor",
        owners_parquet=owners_pq,
        later_inputs={"ARC2": arc2_meta},
        inputs_home=Path("/tmp/if2453/s2/inputs"),
        work=tmp_path / "work",
        min_stor_bytes=1 << 26,
        workers=1,
    )
    meta = tmp_path / "meta" / "GHM1"
    genomes = json.loads((meta / "genomes.json").read_text())
    assert Counter(g["kind"] for g in genomes) == {"prokaryote": 3, "virus": 1}
    assert Counter(g["assembly_quality"] for g in genomes) == {"mag_hq": 2, "mag_mq": 1, "vOTU": 1}
    assert rep["held_by"] == {"SPX1": 1}
    assert rep["later_held_by"] == {"ARC2": 1}
    st = {r["genome"]: r["r232_status"] for r in _rows(meta / "r232_status.tsv")}
    assert st["WUS_AA01.MAG06"] == "in_gtdb_r232"

    chk = subprocess.run(
        [sys.executable, str(BSP / "s2_check_inputs.py"), "GHM1", str(meta / "genomes.json"), str(meta / "objects_staging.json")],
        capture_output=True,
        text=True,
        check=False,
    )
    assert chk.returncode == 0, chk.stdout + chk.stderr
    assert json.loads(chk.stdout)["problems"] == []


def test_transitive_shared_contig_code_bridge_resolves_via_union_find(tmp_path):
    """When genome C shares contig X with genome A (code 11) and contig Y with genome B (code 25),
    a single-pass per-contig tiebreaker can leave B at code 25 and C at code 11, which `inputs._rows`
    rejects on contig Y. Union-Find unifies the connected component `{A, B, C}` to one genetic code."""
    mod = _mod()
    sx = seq_of(250, 5_000)
    sy = seq_of(251, 5_000)
    sa = synthetic_coding_genome(252, n_genes=115, codons_per_gene=280, uga_every=0)
    sb = synthetic_coding_genome(253, n_genes=115, codons_per_gene=280, uga_every=28)

    ghm_dir = tmp_path / "dl" / "GHM1_VHM1"
    ghm_dir.mkdir(parents=True)
    write_tar(
        ghm_dir / "ALL-MAGs.tar.gz",
        [
            ("ALL-MAGs/G_A.fa", _fa([("x", sx), ("a0", sa)])),
            ("ALL-MAGs/G_B.fa", _fa([("y", sy), ("b0", sb)])),
            ("ALL-MAGs/G_C.fa", _fa([("x", sx), ("y", sy)])),
        ],
        outer="gz",
        dirs=("ALL-MAGs/",),
    )
    write_minimal_xlsx(
        ghm_dir / "ALL-MAG-summary.xlsx",
        "MAGs",
        [
            ["GenomeID\n(ANI0.95 of OTU representative sequences are marked with*)", "GTDB_classification", "Completeness", "Contamination"],
            ["*G_A", "d__Bacteria;p__Aquificota;g__Hydrogenobacter;s__", "95.0", "0.5"],
            ["*G_B", "d__Bacteria;p__Patescibacteria;g__Absconditabacteria;s__", "91.0", "1.0"],
            ["G_C", "d__Bacteria;p__Aquificota;g__Hydrogenobacter;s__", "60.0", "2.0"],
        ],
    )
    wus_dir = tmp_path / "dl" / "WUS_HS1"
    wus_dir.mkdir(parents=True)
    write_tar(wus_dir / "Data_06_-_MAGs.tar", [], outer="none", dirs=("./",))
    (wus_dir / "Data_07_-_MAG_metadata.tsv").write_text("MAG\traw_gtdb_taxonomy\tCompleteness\tContamination\tGenBank_accession\tBioSample\n")

    mod.stage_ghm1(
        ghm_tar=ghm_dir / "ALL-MAGs.tar.gz",
        ghm_xlsx=ghm_dir / "ALL-MAG-summary.xlsx",
        vhm_paths=[],
        wus_tar=wus_dir / "Data_06_-_MAGs.tar",
        wus_meta_tsv=wus_dir / "Data_07_-_MAG_metadata.tsv",
        index_dir=None,
        meta_out=tmp_path / "meta",
        fasta_out=tmp_path / "stor",
        owners_parquet=None,
        later_inputs={},
        inputs_home=Path("/tmp/if2453/s2/inputs"),
        work=tmp_path / "work",
        min_stor_bytes=1 << 26,
        workers=1,
    )
    meta = tmp_path / "meta" / "GHM1"
    genomes = json.loads((meta / "genomes.json").read_text())
    assert len({g["genetic_code"] for g in genomes}) == 1

    # Simulate an un-unified genomes.json and verify `reconcile_stage_codes` restores full `s2_check_inputs.py` pass
    rec_rep = mod.reconcile_stage_codes("GHM1", meta)
    assert rec_rep["code_conflicts"] >= 1
    assert rec_rep["s2_check"]["exit"] == 0
    assert rec_rep["s2_check"]["problems"] == []


# ==================================================================================================================
# 5. Cohort SEGC1: deterministic <= 40 Gbp net-new splitting (single SEGC1 vs SEGC1A + SEGC1B)
# ==================================================================================================================

def test_segc1_single_vs_deterministic_split_when_net_new_exceeds_cap(tmp_path):
    mod = _mod()
    mags = {
        "SEMGC_MAG_00001": [("c1", seq_of(301, 4000))],
        "SEMGC_MAG_00002": [("c1", seq_of(302, 4200))],
        "SEMGC_MAG_00003": [("c1", seq_of(303, 3800))],
        "SEMGC_MAG_00004": [("c1", seq_of(304, 4100))],
    }
    members = [(f"01.MAG/{g}.fa", _fa(recs)) for g, recs in mags.items()]
    members.append(("01.MAG/SEMGC_MAG_00001.region001.gbk", GBK_BGC))
    tar = tmp_path / "01.MAG.tar.xz"
    write_tar(tar, members, outer="xz", dirs=("01.MAG/",))

    census_tsv = tmp_path / "census.tsv"
    rec_pq = tmp_path / "member_records.parquet"
    mod.census(tar, census_tsv, records_parquet=rec_pq)

    # SEMGC_MAG_00002 is already held by G1, so net-new bases are 4000 + 0 + 3800 + 4100 = 11900 bp
    owners_pq = tmp_path / "owners.parquet"
    pq.write_table(
        pa.table(
            {
                "contig_uid": pa.array([cuid_bytes(mags["SEMGC_MAG_00002"][0][1])], type=pa.binary(16)),
                "owner": pa.array(["G1"]),
            }
        ),
        owners_pq,
    )

    # Case A: cap = 20,000 bp -> fits in single stage SEGC1
    res_single = mod.stage_segc1(
        tar_path=tar,
        census_tsv=census_tsv,
        records_parquet=rec_pq,
        meta_out=tmp_path / "meta_single",
        fasta_out=tmp_path / "stor_single",
        owners_parquet=owners_pq,
        later_inputs={},
        inputs_home=Path("/tmp/if2453/s2/inputs"),
        work=tmp_path / "work_single",
        max_new_bases=20_000,
        min_stor_bytes=1 << 26,
        workers=2,
    )
    assert list(res_single["stages"]) == ["SEGC1"]
    assert res_single["stages"]["SEGC1"]["bases_new"] == 11_900

    # Case B: cap = 8,000 bp -> splits deterministically into SEGC1A (00001 + 00002 + 00003 = 7800 new) and SEGC1B (00004 = 4100 new)
    res_split = mod.stage_segc1(
        tar_path=tar,
        census_tsv=census_tsv,
        records_parquet=rec_pq,
        meta_out=tmp_path / "meta_split",
        fasta_out=tmp_path / "stor_split",
        owners_parquet=owners_pq,
        later_inputs={},
        inputs_home=Path("/tmp/if2453/s2/inputs"),
        work=tmp_path / "work_split",
        max_new_bases=8_000,
        min_stor_bytes=1 << 26,
        workers=2,
    )
    assert list(res_split["stages"]) == ["SEGC1A", "SEGC1B"]
    assert res_split["deferred"] is None
    for st in ("SEGC1A", "SEGC1B"):
        assert res_split["stages"][st]["bases_new_after_later"] <= 8_000
        meta = tmp_path / "meta_split" / st
        chk = subprocess.run(
            [sys.executable, str(BSP / "s2_check_inputs.py"), st, str(meta / "genomes.json"), str(meta / "objects_staging.json")],
            capture_output=True,
            text=True,
            check=False,
        )
        assert chk.returncode == 0, chk.stdout + chk.stderr
        assert json.loads(chk.stdout)["problems"] == []

    # Case C: cap = 4,500 bp (total net-new 11,900 > 2 * 4,500) -> SEGC1A + SEGC1B <= 4,500 each + SEGC_left_for_later.tsv.gz (0 lost)
    res_def = mod.stage_segc1(
        tar_path=tar,
        census_tsv=census_tsv,
        records_parquet=rec_pq,
        meta_out=tmp_path / "meta_def",
        fasta_out=tmp_path / "stor_def",
        owners_parquet=owners_pq,
        later_inputs={},
        inputs_home=Path("/tmp/if2453/s2/inputs"),
        work=tmp_path / "work_def",
        max_new_bases=4_500,
        min_stor_bytes=1 << 26,
        workers=2,
    )
    assert list(res_def["stages"]) == ["SEGC1A", "SEGC1B"]
    for st in ("SEGC1A", "SEGC1B"):
        assert res_def["stages"][st]["bases_new_after_later"] <= 4_500
    assert res_def["deferred"] is not None
    def_path = Path(res_def["deferred"]["path"])
    assert def_path.is_file()
    def_lines = _gz_lines(def_path)
    def_rows = list(csv.DictReader(def_lines, delimiter="\t"))
    staged_n = sum(res_def["stages"][st]["genomes"] for st in ("SEGC1A", "SEGC1B"))
    assert staged_n + len(def_rows) == 4
    assert (
        res_def["stages"]["SEGC1A"]["bases_new_after_later"]
        + res_def["stages"]["SEGC1B"]["bases_new_after_later"]
        + res_def["deferred"]["bases_marginal_new"]
        == 11_900
    )


# ==================================================================================================================
# 6. Conf template rendering, skani wrapper, and committed repository templates
# ==================================================================================================================

def test_render_conf_template_validates_under_stage_est(tmp_path):
    mod = _mod()
    est = _load("stage_est", "stage_est.py")
    tree = tmp_path / "tree"
    (tree / "planning" / "measurements").mkdir(parents=True)
    (tree / "planning" / "DECISIONS.md").write_text("| DEC-88 | 2026-11-27 | ok |\n")
    note_rel = "planning/measurements/2026-11-27_c88_segc1_ghm1_arc2_inputs.md"
    sums = [("a" * 64, "genomes.json"), ("b" * 64, "objects.json"), ("c" * 64, "arc2_arc1.fna.gz")]
    (tree / note_rel).write_text("\n".join(h for h, _ in sums) + "\n")

    tpl = tmp_path / "ARC2.conf"
    tpl.write_text(
        mod.render_conf_template(
            stage="ARC2",
            header_lines=["Stage ARC2 fixture template."],
            note=note_rel,
            sums=sums,
            new_bases=5_000_000_000,
            after="GBRMGD",
            held_by={"G1": 12, "GRARE3": 4},
        )
    )
    c = est.read_conf(tpl, "ARC2", tree=tree)
    assert (c.depth, c.crispr, c.library, c.after) == ("called", True, None, ("GBRMGD",))
    assert {k: v[0] for k, v in c.expect.items()} == {"G1": 12, "GRARE3": 4}

    # <= 1.5 Gbp net new -> DEPTH=annotated + Pfam 38.2 gathering
    tpl_small = tmp_path / "ARC2S.conf"
    tpl_small.write_text(
        mod.render_conf_template(
            stage="ARC2S",
            header_lines=["Small stage fixture template."],
            note=note_rel,
            sums=sums,
            new_bases=800_000_000,
            after="GBRMGD",
            held_by={},
        )
    )
    cs = est.read_conf(tpl_small, "ARC2S", tree=tree)
    assert (cs.depth, cs.library) == ("annotated", ("pfam", "38.2", "gathering"))


def test_ani_wrapper_with_skani_when_available(tmp_path):
    import shutil as _sh

    if _sh.which("skani") is None:
        pytest.skip("skani is not on PATH")
    mod = _mod()
    s0 = seq_of(700, 60_000)
    s1 = seq_of(701, 60_000)
    q_meta = tmp_path / "Q"
    q_meta.mkdir()
    (q_meta / "records.tsv").write_text(
        f"genome\tcontig_uid\tkind\ng0\t{cuid(s0)}\tprokaryote\ng1\t{cuid(s1)}\tprokaryote\n"
    )
    q_fa = tmp_path / "q.fna"
    q_fa.write_bytes(_fa([("g0_1", s0), ("g1_1", s1)]))

    r_meta = tmp_path / "REF"
    r_meta.mkdir()
    (r_meta / "records.tsv").write_text(f"genome\tcontig_uid\tkind\nr0\t{cuid(s0)}\tprokaryote\n")
    r_fa = tmp_path / "r.fna"
    r_fa.write_bytes(_fa([("r0_1", s0)]))

    cache_dir = tmp_path / "ref_cache"
    res = mod.ani(
        q_meta,
        [q_fa],
        tmp_path / "ani_out",
        refs={"REF": (r_meta, [r_fa], ("kind", ("prokaryote",)))},
        archaea=None,
        threads=1,
        ref_cache=cache_dir,
        max_batch_bytes=50_000,  # force two 60 kb query genomes into separate sketch batches + immediate .fna cleanup
    )
    assert res["meet"] == 1
    assert res["query_sketch_parts"] == 2
    assert not (tmp_path / "ani_out" / "work").exists()
    assert res["groups"]["REF"]["from_cache"] is False
    assert [(r["genome"], r["stage"], r["ref_genome"]) for r in _rows(tmp_path / "ani_out" / "ani_hits.tsv")] == [
        ("g0", "REF", "r0")
    ]
    res_cached = mod.ani(
        q_meta,
        [q_fa],
        tmp_path / "ani_out_cached",
        refs={"REF": (r_meta, [r_fa], ("kind", ("prokaryote",)))},
        archaea=None,
        threads=1,
        ref_cache=cache_dir,
        max_batch_bytes=50_000,
    )
    assert res_cached["groups"]["REF"]["from_cache"] is True
    assert not (tmp_path / "ani_out_cached" / "work").exists()
    assert (tmp_path / "ani_out" / "ani_hits.tsv").read_text() == (tmp_path / "ani_out_cached" / "ani_hits.tsv").read_text()


def test_committed_c88_templates_pass_stage_est():
    est = _load("stage_est", "stage_est.py")
    note_path = REPO / NOTE
    if not note_path.is_file():
        pytest.fail(f"missing measurement note {NOTE}")
    note_text = note_path.read_text(encoding="utf-8")

    segc_stages = (
        ["SEGC1A", "SEGC1B"]
        if (TEMPLATES / "SEGC1A.conf").is_file() or (TEMPLATES / "SEGC1B.conf").is_file()
        else ["SEGC1"]
    )
    for stage in ["ARC2", "GHM1", *segc_stages]:
        path = TEMPLATES / f"{stage}.conf"
        if not path.is_file():
            pytest.fail(f"missing template {path.name}")
        c = est.read_conf(path, stage, tree=REPO)
        assert c.crispr is True
        assert str(c.inputs) == f"/tmp/if2453/s2/inputs/{stage}"
        assert NOTE in c.notes
        names = {n for _, n in c.sums}
        assert {"genomes.json", "objects.json"} < names
        for h, _ in c.sums:
            assert h in note_text, f"{stage}: SUM {h} missing from {NOTE}"
        for owner, (n, _) in c.expect.items():
            assert n > 0
