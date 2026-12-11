"""Ring R1 tests for card C-105: the JGI post-2024 extremophile and virome metagenome assemblies
(`JGI_BONUS_POST2024`), staged as `JGIEXTV1` (the viromes, `kind=virus`, DEC-65 trimming) and `JGIEXTM1` (the bulk
metagenomes, single-contig prokaryote genomes, DEC-71 (1)); both `redistributable: false` (DEC-80 (3)).

Fixtures are JGI Data Portal zips built here (one FASTA member and its `Download_*_File_Manifest.csv`)."""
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

import pytest

pytestmark = pytest.mark.covers("C-105")  # ring R1 by directory (tests/conftest.py)

REPO = Path(__file__).resolve().parents[2]
BSP = REPO / "scripts" / "stress" / "build_stage_pod"
STAGES = BSP / "stages" / "templates"
SPLIT_SUMS = "planning/measurements/2026-12-08_b82_split_sums.tsv"


def _mod():
    spec = importlib.util.spec_from_file_location(
        "c105_jgi_extreme_virome_inputs", BSP / "c105_jgi_extreme_virome_inputs.py"
    )
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["c105_jgi_extreme_virome_inputs"] = mod
    spec.loader.exec_module(mod)
    return mod


def _stage_est():
    spec = importlib.util.spec_from_file_location("stage_est", BSP / "stage_est.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["stage_est"] = mod
    spec.loader.exec_module(mod)
    return mod


def _seq(rng: random.Random, n: int) -> bytes:
    return bytes(rng.choice(b"ACGT") for _ in range(n))


def _fasta(records: list[tuple[str, bytes]]) -> bytes:
    out = io.BytesIO()
    for h, s in records:
        out.write(b">" + h.encode() + b"\n")
        for i in range(0, len(s), 60):
            out.write(s[i : i + 60] + b"\n")
    return out.getvalue()


def _jgi_zip(path: Path, short: str, name: str, member: str, fasta: bytes, md5: str | None = None) -> None:
    md5 = md5 if md5 is not None else hashlib.md5(fasta).hexdigest()
    man = io.StringIO()
    w = csv.writer(man, quoting=csv.QUOTE_ALL, lineterminator="\n")
    w.writerow(["filename", "file_id", "JGI Grouping ID", "directory/path", "Short Organism Name",
                "Genome/Metagenome Name", "md5 checksum", "file size"])
    w.writerow([member, "x", "IMG_AP-1", f"{short}/QC_and_Genome_Assembly", short, name, md5, str(len(fasta))])
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr("Download_1_File_Manifest.csv", man.getvalue())
        z.writestr(f"{short}/QC_and_Genome_Assembly/{member}", fasta)


def _sha256sums(zdir: Path) -> None:
    lines = []
    for p in sorted((zdir / "zips").glob("*.zip")):
        lines.append(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  zips/{p.name}\n")
    (zdir / "SHA256SUMS").write_text("".join(lines), encoding="utf-8")


def _rows(**over):
    base = {"md5": "m", "member": "assembly.contigs.fasta", "member_bytes": 1}
    return {**base, **over}


def test_c105_select_assemblies_kinds_versions_and_covtest():
    m = _mod()
    rows = [
        _rows(oid="3300000001", short_name="SoivirUSAT2", name="Soil viral communities from pasture - T2", md5="a"),
        _rows(oid="3300000002", short_name="killed_viruses_p", name="killed_viruses_pooled_timepoints", md5="b"),
        _rows(oid="3300000003", short_name="SM1439_vDNA", name="SM1439_vDNA", md5="c"),
        _rows(oid="3300000004", short_name="VI_1", name="VI_1", md5="d"),
        _rows(oid="3300000005", short_name="MG", name="MG Viral_T21(v2)", md5="e"),
        _rows(oid="3300000006", short_name="Soivir21", name="Soil viral communities from microcosm - T21", md5="e"),
        _rows(oid="3300000007", short_name="Hotspr", name="Hot spring sediment microbial communities, Environmental",
              md5="f"),
        _rows(oid="3300000008", short_name="B59_Scovtest2Gb", name="Oil reservoir - B5.9_Sample5", md5="g"),
        _rows(oid="3300000009", short_name="B59_Scovtest4Gb", name="Oil reservoir - B5.9_Sample5", md5="h"),
        _rows(oid="3300000010", short_name="B59_full", name="Oil reservoir - B5.9_Sample5", md5="i"),
        _rows(oid="3300000011", short_name="UGR1covtest2Gb", name="Shale gas - UGR 1-1", md5="j"),
        _rows(oid="3300000012", short_name="UGR1covtest4Gb", name="Shale gas - UGR 1-1", md5="k"),
    ]
    kept, left = m.select_assemblies(list(reversed(rows)))
    kinds = {r["oid"]: r["kind"] for r in kept}
    assert kinds == {
        "3300000001": "virus", "3300000002": "virus", "3300000003": "virus", "3300000004": "virus",
        "3300000006": "virus", "3300000007": "prokaryote", "3300000010": "prokaryote",
        "3300000011": "prokaryote", "3300000012": "prokaryote",
    }
    assert [r["oid"] for r in kept] == sorted(kinds)
    why = {r["oid"]: r["reason"] for r in left}
    # two versions of one assembly (identical FASTA md5): the later (higher OID) is kept
    assert why["3300000005"] == "earlier_version_of_3300000006"
    # subsample assemblies left out only when the full assembly of the sample is in the set
    assert why["3300000008"] == "covtest_subsample_of_3300000010"
    assert why["3300000009"] == "covtest_subsample_of_3300000010"
    assert set(why) == {"3300000005", "3300000008", "3300000009"}
    assert not m.virome_by_name("Hot spring sediment microbial communities, Environmental")


def test_c105_verify_sha256sums(tmp_path):
    m = _mod()
    (tmp_path / "zips").mkdir()
    _jgi_zip(tmp_path / "zips" / "3300000001_x.zip", "s", "n", "a.fasta", _fasta([("c1", b"ACGT" * 10)]))
    _jgi_zip(tmp_path / "zips" / "3300000002_x.zip", "s", "n", "a.fasta", _fasta([("c1", b"ACGA" * 10)]))
    _sha256sums(tmp_path)
    assert m.verify_sha256sums(tmp_path) == {"files": 2, "ok": 2, "bad": [], "missing": []}
    with open(tmp_path / "zips" / "3300000002_x.zip", "ab") as fh:
        fh.write(b"\0")
    (tmp_path / "zips" / "3300000001_x.zip").unlink()
    rep = m.verify_sha256sums(tmp_path)
    assert rep["ok"] == 0 and rep["bad"] == ["zips/3300000002_x.zip"] and rep["missing"] == ["zips/3300000001_x.zip"]


def _world(tmp_path: Path, rng: random.Random):
    """Three virome zips, two metagenome zips, an earlier stage holding one contig of each kind."""
    from biobox import ids

    core = _seq(rng, 6_000)
    rep = core[:50]
    dtr = core + rep  # exact 50 bp direct terminal repeat: trimmed once, circular (DEC-65)
    v_plain = _seq(rng, 7_000)
    v_short = _seq(rng, 4_000)
    v_shared = _seq(rng, 5_500)  # in two virome assemblies: written once (DEC-27)
    v_edge = _seq(rng, 4_980) + _seq(rng, 30)  # 5,010 bp; no repeat
    v_held = _seq(rng, 8_000)
    m_big = _seq(rng, 12_000)
    m_held = _seq(rng, 9_000)
    m_short = _seq(rng, 900)
    m_iupac = _seq(rng, 6_000)[:3000] + b"X" + _seq(rng, 3_000)
    zd = tmp_path / "in"
    (zd / "zips").mkdir(parents=True)
    _jgi_zip(zd / "zips" / "3300000101_extreme_virome_post2024_assembly.zip", "SoivirA",
             "Soil viral communities from pasture - A", "assembly.contigs.fasta",
             _fasta([("scaffold_1", dtr), ("scaffold_2", v_plain), ("scaffold_3", v_short),
                     ("scaffold_4", v_shared)]))
    _jgi_zip(zd / "zips" / "3300000102_extreme_virome_post2024_assembly.zip", "SM1_vDNA", "SM1_vDNA",
             "Ga0000001_contigs.fna", _fasta([("Ga0000001_0001", v_shared.lower()), ("Ga0000001_0002", v_held),
                                              ("Ga0000001_0003", v_edge)]))
    _jgi_zip(zd / "zips" / "3300000103_extreme_virome_post2024_assembly.zip", "SoivirB",
             "Soil viral communities from microcosm - B", "assembly.contigs.fasta", _fasta([("c1", v_plain)]))
    _jgi_zip(zd / "zips" / "3300000104_extreme_virome_post2024_assembly.zip", "SoivirBv2",
             "MG Viral_B(v2)", "assembly.contigs.fasta", _fasta([("c1", v_plain)]))
    _jgi_zip(zd / "zips" / "3300000201_extreme_virome_post2024_assembly.zip", "Hotspr", "Hot spring sediment",
             "assembly.scaffolds.fasta", _fasta([("scaffold_1", m_big), ("scaffold_2", m_short),
                                                 ("scaffold_3", m_held), ("scaffold_4", m_iupac)]))
    _jgi_zip(zd / "zips" / "3300000202_extreme_virome_post2024_assembly.zip", "Lake", "Soda lake sediment",
             "assembly.scaffolds.fasta", _fasta([("scaffold_1", _seq(rng, 5_200)), ("scaffold_2", m_big)]))
    _sha256sums(zd)
    early = tmp_path / "EARLY"
    early.mkdir()
    (early / "genomes.json").write_text(json.dumps([
        {"contig_uids": [ids.contig_uid(v_held).hex()], "genetic_code": 11, "kind": "virus", "circular": [],
         "assembly_quality": "contig"},
        {"contig_uids": [ids.contig_uid(m_held).hex()], "genetic_code": 11, "kind": "prokaryote", "circular": [],
         "assembly_quality": "contig"},
    ]), encoding="utf-8")
    return zd, early, {"core": core, "v_plain": v_plain, "v_shared": v_shared, "v_edge": v_edge,
                       "v_held": v_held, "m_big": m_big, "m_held": m_held}


def _files_sha(d: Path) -> dict[str, str]:
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(d.iterdir()) if p.is_file()}


def _records(d: Path) -> list[tuple[str, bytes]]:
    objs = json.loads((d / "objects.json").read_text(encoding="utf-8"))
    out: list[tuple[str, bytes]] = []
    for o in objs:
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


def test_c105_stage_viromes_and_metagenomes_deterministic_and_checked(tmp_path):
    m = _mod()
    from biobox import ids

    zd, early, s = _world(tmp_path, random.Random(105))
    zips = sorted((zd / "zips").glob("*.zip"))
    runs = []
    for k, (order, workers) in enumerate(((zips, 1), (list(reversed(zips)), 2))):
        reps = {}
        for stage, kind in (("JGIEXTV1", "virus"), ("JGIEXTM1", "prokaryote")):
            out_root = tmp_path / f"out{k}"
            reps[stage] = m.stage_jgi(
                zips=order, stage=stage, kind=kind, out_root=out_root, inputs_dir=out_root / stage,
                work=tmp_path / f"work{k}_{stage}", workers=workers, part_fasta_bytes=12_000,
                owner_inputs={"EARLY": early}, threads=1, memory_limit="1GB",
            )
        runs.append(reps)
    for stage in ("JGIEXTV1", "JGIEXTM1"):
        a, b = tmp_path / "out0" / stage, tmp_path / "out1" / stage
        fa, fb = _files_sha(a), _files_sha(b)
        fa.pop("objects.json"), fb.pop("objects.json")  # holds the output directory's own path
        fa.pop("SHA256SUMS"), fb.pop("SHA256SUMS")
        fa.pop("stage_report.json"), fb.pop("stage_report.json")  # its SUM= line of objects.json
        assert fa == fb, stage
        ra, rb = runs[0][stage], runs[1][stage]
        assert [x for x in ra["sum_lines"] if x[1] != "objects.json"] == [
            x for x in rb["sum_lines"] if x[1] != "objects.json"]
        assert {k: x for k, x in ra.items() if k != "sum_lines"} == {k: x for k, x in rb.items() if k != "sum_lines"}

    v, mg = runs[0]["JGIEXTV1"], runs[0]["JGIEXTM1"]
    vd, md = tmp_path / "out0" / "JGIEXTV1", tmp_path / "out0" / "JGIEXTM1"

    # selection: 3300000103 and 3300000104 are one assembly in two versions; the later is staged
    assert v["assemblies_staged"] == ["3300000101", "3300000102", "3300000104"]
    assert mg["assemblies_staged"] == ["3300000201", "3300000202"]

    # viromes: >= 5 kb kept; DEC-65 exact DTR trimmed once and circular; the shared contig written once
    vg = json.loads((vd / "genomes.json").read_text(encoding="utf-8"))
    assert all(g["kind"] == "virus" and len(g["contig_uids"]) == 1 and g["genetic_code"] == 11 for g in vg)
    uid_core = ids.contig_uid(s["core"]).hex()
    circ = [g for g in vg if g["circular"]]
    assert [g["contig_uids"] for g in circ] == [[uid_core]] and circ[0]["circular"] == [uid_core]
    want_v = {ids.contig_uid(x).hex() for x in (s["core"], s["v_plain"], s["v_shared"], s["v_edge"], s["v_held"])}
    assert {g["contig_uids"][0] for g in vg} == want_v
    assert v["distinct_contigs"] == 5 and v["repeated_records"] == 2  # v_shared again; v_plain in 3300000104
    assert v["dtr"]["dtr_trimmed_circular"] == 1
    with open(vd / "dtr_trims.tsv", encoding="utf-8") as fh:
        trims = list(csv.DictReader(fh, delimiter="\t"))
    assert [(t["oid"], t["record"], t["bases_trimmed"]) for t in trims] == [("3300000101", "scaffold_1", "50")]
    # the contig an earlier stage holds is staged and counted held (net new excludes it)
    assert v["held_by"] == {"EARLY": 1} and v["held_bases"] == {"EARLY": 8_000}
    assert v["net_new_bp"] == v["distinct_bp"] - 8_000

    # metagenomes: single-contig prokaryote genomes, linear, untrimmed; non-IUPAC record left out
    mgj = json.loads((md / "genomes.json").read_text(encoding="utf-8"))
    assert all(g["kind"] == "prokaryote" and g["circular"] == [] and g["genetic_code"] == 11 for g in mgj)
    assert mg["distinct_contigs"] == 3 and mg["repeated_records"] == 1  # m_big in both assemblies
    assert mg["held_by"] == {"EARLY": 1}
    with open(md / "left_out.tsv", encoding="utf-8") as fh:
        left = list(csv.DictReader(fh, delimiter="\t"))
    reasons = {(r["oid"], r["reason"]): r for r in left}
    assert reasons[("3300000201", "below_5kb")]["records"] == "1"
    assert reasons[("3300000201", "below_5kb")]["bases"] == "900"
    assert ("3300000201", "non_iupac") in reasons
    with open(vd / "left_out.tsv", encoding="utf-8") as fh:
        vleft = {(r["oid"], r["reason"]) for r in csv.DictReader(fh, delimiter="\t")}
    assert ("3300000103", "earlier_version_of_3300000104") in vleft
    assert ("3300000101", "below_5kb") in vleft

    # objects: parts of at most the target bytes of FASTA, redistributable false, records in order
    objs = json.loads((md / "objects.json").read_text(encoding="utf-8"))
    assert len(objs) >= 2
    for o in objs:
        assert o["redistributable"] is False and o["source_name"] == "jgi_portal_post2024_bonus_r26_12"
        raw = gzip.open(o["path"], "rb").read()
        assert len(raw) <= 12_000 or raw.count(b">") == 1  # a record larger than the target is a part alone
        assert Path(o["path"]).name.startswith("jgiextm1.part-")
    recs = _records(md)
    assert [h for h, _ in recs] == ["3300000201:scaffold_1", "3300000201:scaffold_3", "3300000202:scaffold_1"]
    assert {ids.contig_uid(x).hex() for _, x in recs} == {g["contig_uids"][0] for g in mgj}

    # SHA256SUMS and the conf's SUM= lines
    sums = (md / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    names = {ln.split()[1] for ln in sums}
    assert names == {p.name for p in md.iterdir() if p.is_file() and p.name != "SHA256SUMS"}
    sum_files = [n for _, n in mg["sum_lines"]]
    assert sum_files[:2] == ["genomes.json", "objects.json"] and sum_files[2:] == [Path(o["path"]).name for o in objs]

    for d in (vd, md):
        proc = subprocess.run(
            [sys.executable, str(BSP / "s2_check_inputs.py"), d.name, str(d / "genomes.json"),
             str(d / "objects.json")], capture_output=True, text=True, check=False,
        )
        assert proc.returncode == 0, proc.stdout + proc.stderr
        chk = json.loads(proc.stdout)
        assert chk["problems"] == []
        assert chk["kinds"] == (["virus"] if d is vd else ["prokaryote"])


def test_c105_stage_refuses_member_md5_mismatch(tmp_path):
    m = _mod()
    (tmp_path / "zips").mkdir()
    rng = random.Random(7)
    z = tmp_path / "zips" / "3300000301_extreme_virome_post2024_assembly.zip"
    _jgi_zip(z, "Hot", "Hot spring", "assembly.contigs.fasta", _fasta([("c", _seq(rng, 6000))]), md5="0" * 32)
    with pytest.raises(m.Refused, match="md5"):
        m.stage_jgi(zips=[z], stage="JGIEXTM1", kind="prokaryote", out_root=tmp_path / "o",
                    inputs_dir=tmp_path / "o" / "JGIEXTM1", work=tmp_path / "w", workers=1)
    assert not (tmp_path / "o" / "JGIEXTM1").exists()


def test_c105_conf_templates_pass_stage_est_and_split_sums():
    est = _stage_est()
    split = (REPO / SPLIT_SUMS).read_text(encoding="utf-8").splitlines()
    for stage, kind_mode in (("JGIEXTV1", "gv-meta"), ("JGIEXTM1", "gv-meta")):
        c = est.read_conf(STAGES / f"{stage}.conf", stage, tree=REPO)
        assert c.stage == stage and c.depth == "called" and c.genecall_mode == kind_mode and c.crispr is True
        assert str(c.inputs) == f"/tmp/if2453/s2/inputs/{stage}"
        note = "\n".join((REPO / n).read_text(encoding="utf-8") for n in c.notes)
        for h, name in c.sums:
            assert h in note, f"{stage}.conf SUM for {name} missing from its note"
        rows = [ln.split("\t") for ln in split if ln.startswith(stage + "\t")]
        assert [(r[1], r[2]) for r in rows] == list(c.sums), stage
