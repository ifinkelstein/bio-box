"""Card C-93 (amended 2026-12-11, DEC-119; DEC-65, DEC-80 (3), DEC-93): stage the Biosino NODE virus cohort
`BIOPHGB` (`redistributable: false`, `GENECALL_MODE=gv-meta`) from the eleven sets the amendment lists.

Independent oracles in this file (all fixtures built in `tmp_path`):
- `contig_uid` and `genome_uid` computed directly with `blake3` (never by the module under test);
- the amendment's own list of sets, typed out here, against the module's selection table;
- synthetic coding sequences from an independent codon pool: standard code 11, internal TAG=Gln (code 15) and
  internal TGA with no TGG (the code-25 rescue of `gv-meta`);
- `s2_check_inputs.py` and `stage_est.py` run as separate programs on the staged directory and rendered conf;
- every test runs under the normal `PATH` and a tools-hidden `PATH=/usr/bin:/bin`.
"""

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

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from blake3 import blake3

pytestmark = pytest.mark.covers("C-93")

BSP = Path(__file__).resolve().parents[2] / "scripts" / "stress" / "build_stage_pod"
TEMPLATES = BSP / "stages" / "templates"
NOTE_REL = "planning/measurements/2026-12-11_c93_biophgb_inputs.md"


def _load(name: str, file: str):
    sys.path.insert(0, str(BSP))
    spec = importlib.util.spec_from_file_location(name, BSP / file)
    if spec is None or spec.loader is None or not (BSP / file).is_file():
        raise FileNotFoundError(BSP / file)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def _mod():
    return _load("c93_biosino_bucket_b_inputs", "c93_biosino_bucket_b_inputs.py")


@pytest.fixture(params=["normal-path", "tools-hidden"], autouse=True)
def path_mode(request, monkeypatch):
    if request.param == "tools-hidden":
        monkeypatch.setenv("PATH", "/usr/bin:/bin")
    return request.param


def cuid(seq: str | bytes) -> str:
    b = seq.encode("ascii") if isinstance(seq, str) else seq
    return blake3(b.upper()).digest(length=16).hex()


def _fa(records: list[tuple[str, str]], width: int = 70) -> str:
    out = io.StringIO()
    for hdr, s in records:
        out.write(f">{hdr}\n")
        for i in range(0, len(s), width):
            out.write(s[i : i + width] + "\n")
    return out.getvalue()


def _gz(text: str) -> bytes:
    return gzip.compress(text.encode("utf-8"), mtime=0)


def _rows(path: Path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


SENSE = [
    "GCT", "GCC", "GCA", "CGT", "CGC", "AAT", "AAC", "GAT", "GAC", "TGT",
    "CAA", "CAG", "GAA", "GAG", "GGT", "GGC", "GGA", "CAT", "CAC", "ATT",
    "ATC", "CTT", "CTC", "TTA", "TTG", "AAA", "AAG", "TTT", "TTC", "CCT",
    "CCC", "CCA", "TCT", "TCC", "TCA", "ACT", "ACC", "ACA", "TAT", "TAC",
    "GTT", "GTC", "GTA", "GTG",
]


def synth(seed: int, *, n_genes: int = 8, codons: int = 220, tga_every: int = 0, tgg_every: int = 40,
          tag_every: int = 0) -> str:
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
        gene.append("TAA")
        parts.append("".join(gene))
        parts.append("CCGGTTAGCTAACCGATTCGATCG" if g + 1 == n_genes else "AATTCCGGAATTCCGGAATTAAAGGAGGTGATCC")
    return "".join(parts)


def _tar_gz(path: Path, members: list[tuple[str, bytes]]) -> None:
    with tarfile.open(path, "w:gz") as tf:
        for name, data in members:
            ti = tarfile.TarInfo(name)
            ti.size = len(data)
            tf.addfile(ti, io.BytesIO(data))


def _write_r232_index(index_dir: Path) -> None:
    index_dir.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.table({
        "accession": ["GCA_000000001"], "genbank_accession": ["GCA_000000001"], "is_representative": [True],
        "representative": ["GCA_000000001"], "species": ["s__Nothing here"],
    }), index_dir / "gtdb_r232.parquet")
    pq.write_table(pa.table({
        "globdb_id": ["G1"], "insdc_accession": ["GCA_000000001"], "original_id": [None], "cluster_id": [None],
    }), index_dir / "globdb_r232.parquet")


# The amendment of 2026-12-11 (DEC-119), typed out independently of the module: subcohort -> (tower dir, file)
AMENDMENT = {
    "GDSV2": ("BIOSINO_GDSV2", "*.check.fasta"),
    "PPGD": ("BIOSINO_CPR1", "PPGD.tar.gz"),
    "VENTVIR": ("BIOSINO_BUCKET_B/VENT_VIR_VOTUS", "VentVirGenome.tar.gz"),
    "TBPGD": ("BIOSINO_BUCKET_B/TBPGD_TRANSPOSABLE_PHAGES", "TBPGD.fna"),
    "AMD": ("BIOSINO_BUCKET_B/AMD_VIROME", "vOTU_5000bp.fna.gz"),
    "OVPIN": ("BIOSINO_BUCKET_B/OVPIN_OCEAN_VIR", "combined_OVPIN_viral_contigs_20260828_gscore0.95.fna.gz"),
    "PRE": ("BIOSINO_BUCKET_B/PRE_PEARL_ESTUARY_VIR", "PRE_viral_contigs_95-80.fna"),
    "GGV": ("BIOSINO_BUCKET_B/GGV_GUT_VOTUS", "GGV_vOTUs_10840.fna"),
    "CYANOPHAGE_VOTU": ("BIOSINO_BONUS/CYANOPHAGE_VOTU", "cyanophage_vOTU.fasta"),
    "OCEAN_LYSOGENY_VIR": ("BIOSINO_BONUS/OCEAN_LYSOGENY_VIR", "4supfile_merged_combined_auto_curated_20220225.fna.gz"),
    "PIRAB_VIBRIO_PHAGE": ("BIOSINO_BONUS/PIRAB_VIBRIO_PHAGE", "PirAB+_Vibrio_phage.fna.gz"),
}


def _build_fixture(tmp_path: Path) -> dict:
    dl = tmp_path / "dl"
    s = {
        "gd_core": synth(1),
        "gd_b": synth(2),
        "gd_c": synth(3),
        "ppgd_c25": synth(4, n_genes=24, codons=280, tga_every=14, tgg_every=0),
        "vent_a": synth(5),
        "vent_part": synth(6),
        "vent_b": synth(7),
        "tb_c15": synth(8, n_genes=24, codons=280, tag_every=15, tgg_every=80),
        "tb_b": synth(9),
        "amd_held": synth(10),
        "ovpin_held": synth(11),
        "ovpin_new": synth(12),
        "pre_rep": synth(13),
        "pre_full_only": synth(14),
        "ggv": synth(15),
        "cyano": synth(16),
        "olys": synth(17),
        "pirab": synth(18),
        "tb_ref": synth(19),
        "cyano_ref": synth(20),
    }
    ref_dtr = s["tb_ref"] + s["tb_ref"][:30]
    cyano_ref_dtr = s["cyano_ref"] + s["cyano_ref"][:45]
    gd_dtr = s["gd_core"] + s["gd_core"][:40]  # exact 40 bp DTR: trimmed once, circular (DEC-65)
    vent_part_dtr = s["vent_part"] + s["vent_part"][:35]  # `||0_partial`: kept whole and linear (DEC-65)

    d = {k: dl / v[0] for k, v in AMENDMENT.items()}
    for p in d.values():
        p.mkdir(parents=True, exist_ok=True)
    (d["GDSV2"] / "26A_03.check.fasta").write_text(_fa([("26A_03_k141_1", gd_dtr), ("26A_03_k141_2", s["gd_b"])]))
    # the same contig in a second sample: an exact repeat (DEC-27), and a record that is not DNA
    (d["GDSV2"] / "26A_05.check.fasta").write_text(
        _fa([("26A_05_k141_9", s["gd_b"]), ("26A_05_k141_10", s["gd_c"]), ("26A_05_bad", "ACGTXXXXACGT" * 30)])
    )
    _tar_gz(d["PPGD"] / "PPGD.tar.gz", [
        ("PPGD/PPGD_0001.fna", _fa([("PPGD_0001", s["ppgd_c25"])]).encode()),
        ("PPGD/PPGD_proteins.faa", b">p1\nMKVLAAGIVGLLLAQ\n"),
        ("PPGD/README.txt", b"Patescibacteria phage genome dataset\n"),
    ])
    _tar_gz(d["VENTVIR"] / "VentVirGenome.tar.gz", [
        ("VentVirGenome/vent_vOTUs.fna", _fa([
            ("vent_1", s["vent_a"]), ("vent_2||0_partial", vent_part_dtr), ("vent_3", s["vent_b"]),
        ]).encode()),
    ])
    # TBPGD holds RefSeq phage genomes beside its excised prophages, and the cyanophage set GenBank reference genomes:
    # public-database records are never trimmed (DEC-65 (2)), so their terminal repeats stay
    (d["TBPGD"] / "TBPGD.fna").write_text(_fa([
        ("TBPGD_Mu_like_1", s["tb_c15"]), ("TBPGD_2", s["tb_b"]),
        ("TBP_3 Refseq NC_000001.1 Test phage, complete genome", ref_dtr),
    ]))
    (d["AMD"] / "vOTU_5000bp.fna.gz").write_bytes(_gz(_fa([("AMD_vOTU_1", s["amd_held"])])))
    (d["OVPIN"] / AMENDMENT["OVPIN"][1]).write_bytes(
        _gz(_fa([("OVPIN_1", s["ovpin_held"]), ("OVPIN_2", s["ovpin_new"])]))
    )
    (d["PRE"] / "PRE_viral_contigs_95-80.fna").write_text(_fa([("PRE_rep_1", s["pre_rep"])]))
    # the unclustered contig set beside it is not in the amendment's list: never staged
    (d["PRE"] / "PRE_viral_contigs.fasta").write_text(_fa([("PRE_raw_1", s["pre_rep"]), ("PRE_raw_2", s["pre_full_only"])]))
    (d["GGV"] / "GGV_vOTUs_10840.fna").write_text(_fa([("GGV_1", s["ggv"])]))
    (d["CYANOPHAGE_VOTU"] / "cyanophage_vOTU.fasta").write_text(
        _fa([("cyano_1", s["cyano"]), ("refcyanophage_genomes_AF000001", cyano_ref_dtr)])
    )
    (d["OCEAN_LYSOGENY_VIR"] / AMENDMENT["OCEAN_LYSOGENY_VIR"][1]).write_bytes(_gz(_fa([("olys_1", s["olys"])])))
    (d["PIRAB_VIBRIO_PHAGE"] / "PirAB+_Vibrio_phage.fna.gz").write_bytes(_gz(_fa([("pirab_1", s["pirab"])])))

    idx = tmp_path / "index"
    _write_r232_index(idx)
    owners = {}
    for st, seq in (("EXT2A", s["ovpin_held"]), ("PHG2", s["amd_held"])):
        od = tmp_path / "owners" / st
        od.mkdir(parents=True)
        (od / "genomes.json").write_text(json.dumps([{"contig_uids": [cuid(seq)]}]))
        owners[st] = od
    return {"dirs": {k: [v] for k, v in d.items()}, "index": idx, "owners": owners, "seqs": s,
            "gd_dtr": gd_dtr, "vent_part_dtr": vent_part_dtr, "ref_dtr": ref_dtr, "cyano_ref_dtr": cyano_ref_dtr}


def _stage(mod, fx, tmp_path: Path, tag: str, cap: int = 40_000_000_000) -> tuple[dict, Path]:
    meta = tmp_path / f"meta_{tag}"
    rep = mod.stage_biophgb(
        fx["dirs"], fx["index"], meta, tmp_path / f"stor_{tag}",
        root=None, root_stages=(), owner_inputs=fx["owners"], later_inputs={},
        work=tmp_path / f"work_{tag}", max_stage_new_bp=cap, workers=2,
    )
    return rep, meta


def _s2_check(stage: str, m_dir: Path) -> dict:
    p = subprocess.run(
        [sys.executable, str(BSP / "s2_check_inputs.py"), stage, str(m_dir / "genomes.json"),
         str(m_dir / "objects_staging.json")],
        capture_output=True, text=True, check=False,
    )
    assert p.returncode == 0, p.stdout + p.stderr
    doc = json.loads(p.stdout)
    assert doc["problems"] == []
    return doc


def test_selection_is_exactly_the_amendment_list():
    mod = _mod()
    sel = {sub: (src.tower_dir, src.pattern) for sub, src in mod.BIOPHGB_SOURCES.items()}
    assert sel == AMENDMENT
    assert mod.BIOPHGB == "BIOPHGB"
    # prokaryote archives of Bucket B stay for BIOCPR1 / BIOVENT1, and the unclustered PRE set is not taken
    names = {src.pattern for src in mod.BIOPHGB_SOURCES.values()}
    for absent in ("PBGD.tar.gz", "VentProkGenome.tar.gz", "all_MAGs.fa", "De_novo_Vibrio_assemblies.tar.gz",
                   "PRE_viral_contigs.fasta"):
        assert absent not in names
    for src in mod.BIOPHGB_SOURCES.values():
        assert src.source_meta["redistributable"] is False
        assert src.source_meta["license"].startswith("Biosino NODE")


def test_default_dedup_owners_cover_the_r26_12_2_stages():
    mod = _mod()
    owners = mod.default_owner_dirs()
    names = list(owners)
    for st in ("O4", "GV2", "HROM1", "JGIUG1", "SYMPLNT1A", "SYMPLNT1B", "LR4WWC", "EXT2A", "EXT2B", "EXT2C", "PHG2",
               "GRARE1", "GV1", "MV2", "GBRMGD"):
        assert st in owners, st
    assert owners["PHG2"] == Path("/tmp/if2453/c92/meta/PHG2")
    assert owners["EXT2C"] == Path("/tmp/if2453/c92/meta/EXT2C")
    # build order: the r26.12.1 stages come before the r26.12.2 ones, and C-92's last
    assert names.index("GBRMGD") < names.index("O4") < names.index("EXT2A") < names.index("PHG2")
    assert names[-1] == "PHG2"


def test_stage_biophgb_one_object_per_set_dtr_dedup_held_by_and_s2_check(tmp_path: Path):
    mod = _mod()
    fx = _build_fixture(tmp_path)
    s = fx["seqs"]
    rep, meta = _stage(mod, fx, tmp_path, "one")
    assert rep["stages_written"] == ["BIOPHGB"]
    m_dir = meta / "BIOPHGB"
    doc = _s2_check("BIOPHGB", m_dir)
    assert doc["kinds"] == ["virus"]

    genomes = json.loads((m_dir / "genomes.json").read_text())
    uids = {u for g in genomes for u in g["contig_uids"]}
    assert all(g["kind"] == "virus" for g in genomes)
    # 20 DNA records taken (the PRE unclustered set and the non-DNA record are not), 1 exact repeat
    assert rep["dec27_exact_repeats"] == 1
    assert len(genomes) == 19
    assert cuid(s["gd_core"]) in uids and cuid(fx["gd_dtr"]) not in uids  # DTR trimmed
    assert cuid(fx["vent_part_dtr"]) in uids  # partial kept whole
    assert cuid(fx["ref_dtr"]) in uids and cuid(fx["cyano_ref_dtr"]) in uids  # public records as deposited
    assert cuid(s["pre_full_only"]) not in uids
    circ = {u for g in genomes for u in g["circular"]}
    assert cuid(s["gd_core"]) in circ and cuid(fx["vent_part_dtr"]) not in circ

    st = rep["stages"]["BIOPHGB"]
    assert st["held_by"] == {"EXT2A": 1, "PHG2": 1}
    assert st["bases_new"] == st["total_bases"] - len(s["ovpin_held"]) - len(s["amd_held"])

    # one object per set, all redistributable: false (DEC-80 (3)), named by the set
    objs = json.loads((m_dir / "objects_staging.json").read_text())
    assert sorted(Path(o["path"]).name for o in objs) == sorted(f"biophgb_{k.lower()}.fna.gz" for k in AMENDMENT)
    assert all(o["redistributable"] is False for o in objs)
    prod = json.loads((m_dir / "objects.json").read_text())
    assert all(o["path"].startswith("/tmp/if2453/s2/inputs/BIOPHGB/") for o in prod)

    left = _rows(m_dir / "left_out.tsv")
    assert [r["reason"] for r in left] == ["non_iupac_or_alignment_record"]
    skipped = {r["member"]: r["reason"] for r in _rows(m_dir / "skipped_members.tsv")}
    assert skipped["PRE_viral_contigs.fasta"] == "not_in_c93_selection"
    assert any(k.endswith("PPGD_proteins.faa") for k in skipped)
    trims = _rows(m_dir / "dtr_trims.tsv")
    assert [(r["raw_contig_uid"], r["trimmed_contig_uid"]) for r in trims] == [(cuid(fx["gd_dtr"]), cuid(s["gd_core"]))]

    # the gv-meta screen sees the code-15 and code-25 phages
    eff = st["viral_code_screen"]["by_effective_code"]
    assert eff.get("15", 0) >= 1 and eff.get("25", 0) >= 1

    # the conf it renders passes stage_est's reader: gv-meta, called, CRISPR, the held_by lines
    est = _load("stage_est", "stage_est.py")
    tree = tmp_path / "tree"
    (tree / NOTE_REL).parent.mkdir(parents=True)
    (tree / NOTE_REL).write_text("# stub\n")
    (tree / "planning" / "DECISIONS.md").write_text("# stub\n")
    conf = tmp_path / "BIOPHGB.conf"
    conf.write_text(mod.render_biophgb_conf("BIOPHGB", st, NOTE_REL, header_lines=["fixture"], new_bases=2_000_000_000))
    c = est.read_conf(conf, "BIOPHGB", tree=tree)
    assert c.genecall_mode == "gv-meta" and c.depth == "called" and c.crispr is True
    assert c.expect == {"EXT2A": (1, NOTE_REL), "PHG2": (1, NOTE_REL)}
    assert {n for _, n in c.sums} == {"genomes.json", "objects.json", *(Path(o["path"]).name for o in objs)}
    p = subprocess.run([sys.executable, str(BSP / "stage_est.py"), "conf", str(conf), "--stage", "BIOPHGB",
                        "--tree", str(tree)], capture_output=True, text=True, check=False)
    assert p.returncode == 0, p.stdout + p.stderr


def test_stage_biophgb_splits_over_the_cap_into_parts(tmp_path: Path):
    mod = _mod()
    fx = _build_fixture(tmp_path)
    whole, _ = _stage(mod, fx, tmp_path, "whole")
    total_new = whole["stages"]["BIOPHGB"]["bases_new"]
    cap = (total_new * 6) // 10
    rep, meta = _stage(mod, fx, tmp_path, "split", cap=cap)
    assert rep["stages_written"] == ["BIOPHGBA", "BIOPHGBB"]
    news = [rep["stages"][st]["bases_new"] for st in rep["stages_written"]]
    assert all(n <= cap for n in news) and sum(news) == total_new
    for st in rep["stages_written"]:
        _s2_check(st, meta / st)
        objs = json.loads((meta / st / "objects_staging.json").read_text())
        assert all(Path(o["path"]).name.startswith(f"{st.lower()}_") for o in objs)


def test_committed_biophgb_templates_pass_stage_est_conf_when_present(tmp_path: Path):
    confs = sorted(TEMPLATES.glob("BIOPHGB*.conf"))
    if not confs:
        pytest.skip("BIOPHGB template not yet written (pre-staging fixture pass)")
    est = _load("stage_est", "stage_est.py")
    tree = tmp_path / "tree"
    (tree / NOTE_REL).parent.mkdir(parents=True)
    (tree / NOTE_REL).write_text("# stub\n")
    (tree / "planning" / "DECISIONS.md").write_text("# stub\n")
    for tpl in confs:
        c = est.read_conf(tpl, tpl.stem, tree=tree)
        assert c.genecall_mode == "gv-meta" and c.depth == "called" and c.crispr is True
        assert str(c.inputs) == f"/tmp/if2453/s2/inputs/{tpl.stem}"
        assert NOTE_REL in c.notes
        assert {"genomes.json", "objects.json"} < {n for _, n in c.sums}
