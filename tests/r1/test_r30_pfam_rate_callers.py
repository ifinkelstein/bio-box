"""Ring R1, card R-30 (DEC-108, DEC-109, DEC-112): the callers card R-29 left at Pfam `38.2`'s rate and label.

R-29 put each library version's scan rate in `stage.scan_cpu_min(residues, lib, ver)` (`39.0` = `1.574` x `38.2`,
*measured*, card R-28). Four callers outside its files still used `38.2`'s rate, and the CRISPR example's control
order was written for `38.2`:
(1) `stage_est.py` `rates` judges a stage's scan at its own library's rate (a `39.0` scan at `1.574` of `38.2`'s is
    not 1.57 times its estimate, which DEC-64's guard would stop);
(2) `bio-box pack build`'s one-process estimate and `release_train.sh`'s parts check build `Counts` with the
    `--model` names;
(3) `bio-box backfill`'s `--rate-factor` defaults to the library's measured factor, counted once;
(4) synthworld's panel label follows the Pfam file (its sha256 among refdb.yaml's `pfam` entries);
(5) the example's `tniq_control_order` has the expected order of the release's Pfam version.
At `38.2` every estimate, label and check is as before. Nothing here needs MinCED, MMseqs2, hmmsearch or a Pfam file.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import re
import subprocess
import sys
from pathlib import Path

import duckdb
import pytest

from biobox import provenance
from biobox import stage as bs
from biobox.search import pack
from biobox.synthworld import sequences

pytestmark = pytest.mark.covers("R-30", "R-29", "B-86c", "E-18")  # ring R1 by its directory (tests/conftest.py)

REPO = Path(__file__).resolve().parents[2]
BSP = REPO / "scripts" / "stress" / "build_stage_pod"
EX = REPO / "examples" / "crispr_cas_neighbourhoods"
CHECK = REPO / "examples" / "_shared" / "check.py"
F39 = 1.574  # card R-28's measured ratio (planning/measurements/2026-12-08_r28_pfam_39.md)


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


# --- item 1: the rate guard judges a scan at its library's rate ------------------------------------------------------


def _scan_doc(tmp_path: Path, ver: str, residues: int, cpu_min: float, *, sharded: bool) -> dict:
    se = _load("stage_est_r30", BSP / "stage_est.py")
    root = tmp_path / "root"
    name = f"domains-pfam-{ver}"
    runs = root / "runs" / "stage=ZQ"
    runs.mkdir(parents=True)
    key = f"{name}.shard-00000" if sharded else name
    (runs / f"{key}.json").write_text(json.dumps({"cpu_min": cpu_min}))
    if sharded:
        plan = root / "l1" / "domain_scan" / f"library=pfam-{ver}" / "stage=ZQ" / "plan.json"
        plan.parent.mkdir(parents=True)
        plan.write_text(json.dumps({"shards": [{"residues": residues}]}))
    else:
        # the one-process estimate reads the stage's residues from the root
        pytest.importorskip("pyarrow")
    conf = se.Conf(stage="ZQ", inputs=tmp_path, sums=(), depth="annotated", crispr=False,
                   library=("pfam", ver, "gathering"))
    return se.rates_doc(conf, root, None, tmp_path / "objects", None, tmp_path / "tmp")


@pytest.mark.parametrize("ver, factor", [("38.2", 1.0), ("39.0", F39)])
def test_a_scan_shard_is_judged_at_its_library_versions_rate(tmp_path, ver, factor):
    residues = 100_000_000
    est38 = residues * bs.SCAN_CPU_MIN_PER_M / 1e6  # 796 CPU-min at 38.2's rate
    doc = _scan_doc(tmp_path, ver, residues, est38 * factor, sharded=True)  # it ran as measured: factor x 38.2's
    (row,) = doc["rows"]
    assert row["step"] == f"domains-pfam-{ver}.shard-00000"
    assert row["estimate"] == pytest.approx(est38 * factor, abs=1e-3)
    assert row["ratio"] == pytest.approx(1.0, abs=2e-3)
    assert doc["over_20pct"] == [] and doc["recorded_over_20pct"] == []
    assert str(bs.scan_cpu_min_per_m("pfam", ver)) in row["basis"]


def test_the_one_process_scan_estimate_is_at_its_library_versions_rate(tmp_path, monkeypatch):
    se = _load("stage_est_r30b", BSP / "stage_est.py")
    monkeypatch.setattr(bs, "stage_residues", lambda root, st, gcv: 50_000_000)
    root = tmp_path / "root"
    runs = root / "runs" / "stage=ZQ"
    runs.mkdir(parents=True)
    (runs / "domains-pfam-39.0.json").write_text(json.dumps({"cpu_min": 50 * bs.SCAN_CPU_MIN_PER_M * F39}))
    conf = se.Conf(stage="ZQ", inputs=tmp_path, sums=(), depth="annotated", crispr=False,
                   library=("pfam", "39.0", "gathering"))
    doc = se.rates_doc(conf, root, None, tmp_path / "objects", None, tmp_path / "tmp")
    (row,) = doc["rows"]
    assert row["estimate"] == pytest.approx(50 * bs.SCAN_CPU_MIN_PER_M * F39, abs=1e-3)
    assert row["ratio"] == pytest.approx(1.0, abs=2e-3)
    assert doc["over_20pct"] == []


# --- item 2: the pack estimates carry the --model names ----------------------------------------------------------------


def test_the_one_process_pack_estimate_passes_the_model_names():
    src = (REPO / "src" / "biobox" / "cli.py").read_text()
    call = re.search(r"counts = pack\.release_counts\((.*?)\)\n", src, re.S)
    assert call is not None
    assert "models=tuple(paths)" in call[1]
    assert "libraries=len(paths)" in call[1]  # a model name without a rate still counts as before


def test_a_39_0_pack_is_estimated_above_a_38_2_one():
    base = dict(proteins=1_000_000, bases=1_000_000_000, contigs=1000)
    a = pack.part_cpu_min("assemble", rows=base["proteins"], bases=base["bases"], libraries=1,
                          models=("pfam-38.2",))
    b = pack.part_cpu_min("assemble", rows=base["proteins"], bases=base["bases"], libraries=1,
                          models=("pfam-39.0",))
    c = pack.part_cpu_min("assemble", rows=base["proteins"], bases=base["bases"], libraries=1)
    assert a == c  # 38.2 is the rate of a library given without its name
    assert b - a == pytest.approx(pack.MODELS_CPU_MIN_PER_LIBRARY * (F39 - 1), abs=1e-6)


def _plan_check_text() -> str:
    text = (BSP / "release_train.sh").read_text()
    i = text.index("pack_plan_check()")
    return text[i:text.index("\n}\n", i)]


def test_the_trains_parts_check_builds_counts_with_the_model_names():
    body = _plan_check_text()
    counts = re.search(r"c = pack\.Counts\((.*?)\)\n", body, re.S)
    assert counts is not None and "models=" in counts[1]
    assert '--models "$models"' in body and "models=$PFAMLIB" in body
    assert 'ap.add_argument("--models"' in body
    text = (BSP / "release_train.sh").read_text()
    assert re.search(r'^PFAMLIB=\$\{PFAMLIB:-pfam-38\.2\}', text, re.M)  # 38.2 unless the train is told otherwise
    assert '--model "$PFAMLIB=$PFAM"' in text and "pfam-38.2=$PFAM" not in text


# --- item 3: --rate-factor defaults to the library's factor, once ------------------------------------------------------


def _backfill_scan(monkeypatch, tmp_path, argv: list[str]):
    from biobox import backfill, cli, profile

    seen = {}
    monkeypatch.setattr(profile, "load", lambda p: object())
    monkeypatch.setattr(backfill, "side_root", lambda prof: tmp_path / "side")
    monkeypatch.setattr(backfill, "run", lambda prof, s: seen.setdefault("scan", s) and 0)
    ns = argparse.Namespace(action="run", profile="p.yaml", root=str(tmp_path / "root"), side=None,
                            library=["pfam", "39.0", str(tmp_path / "x.hmm"), "gathering"], rate_factor=None,
                            gene_call_version="gv", stages=None, first=None, jobs=None, cpus=None,
                            shard_residues=None)
    for k, v in zip(argv[::2], argv[1::2]):
        setattr(ns, k, float(v) if k == "rate_factor" else v)
    assert cli._backfill(ns) == 0
    return seen["scan"]


def test_backfill_run_takes_the_library_factor_by_default(monkeypatch, tmp_path):
    s = _backfill_scan(monkeypatch, tmp_path, [])
    assert s.rate_factor == bs.scan_rate_factor("pfam", "39.0") == F39


def test_backfill_run_at_38_2_defaults_to_one(monkeypatch, tmp_path):
    s = _backfill_scan(monkeypatch, tmp_path, ["library", ["pfam", "38.2", str(tmp_path / "x.hmm"), "gathering"]])
    assert s.rate_factor == 1.0


def test_a_given_rate_factor_overrides(monkeypatch, tmp_path):
    s = _backfill_scan(monkeypatch, tmp_path, ["rate_factor", "2.5"])
    assert s.rate_factor == 2.5


def test_the_backfill_counts_the_factor_once(monkeypatch, tmp_path):
    from biobox import backfill

    s = _backfill_scan(monkeypatch, tmp_path, [])
    monkeypatch.setattr(bs, "stage_residues", lambda root, st, gcv: 40_000_000)
    want = bs.scan_cpu_min(40_000_000, "pfam", "39.0")  # the library's rate, once
    assert backfill._est(s, "S") == pytest.approx(want)
    assert backfill._est(s, "S") != pytest.approx(want * F39)


def test_the_backfill_help_and_usage_no_longer_require_the_factor():
    src = (REPO / "src" / "biobox" / "cli.py").read_text()
    assert "backfill run needs --rate-factor" not in src


# --- item 4: the Pfam label follows the file ---------------------------------------------------------------------------


def test_the_release_of_a_pfam_file_is_found_by_its_sha256_among_refdbs_entries():
    libs = {d["version"]: d["sha256"] for d in provenance.refdb_libraries(REPO) if d["name"] == "pfam"}
    assert set(libs) >= {"38.2", "39.0"}
    for ver, sha in libs.items():
        assert sequences.pfam_release_of(sha) == ver


def test_a_pfam_file_refdb_does_not_list_is_refused():
    with pytest.raises(ValueError, match="not a pfam file of refdb.yaml"):
        sequences.pfam_release_of(hashlib.sha256(b"not pfam").hexdigest())
    with pytest.raises(ValueError, match="not a pfam file of refdb.yaml"):  # another library's sha256 is not Pfam's
        other = next(d["sha256"] for d in provenance.refdb_libraries(REPO) if d["name"] == "rfam")
        sequences.pfam_release_of(other)


def test_build_refuses_an_unlisted_pfam_file_before_any_work(tmp_path, monkeypatch):
    world = tmp_path / "w"
    (world / "backbone").mkdir(parents=True)
    from biobox.synthworld import backbone

    (world / "backbone" / "backbone.json").write_text(json.dumps(
        {"format": backbone.FORMAT, "seed": 1, "preset": {"sequences": {"profiles": {"source": "pfam"}}}}))
    monkeypatch.setattr(sequences, "check_config", lambda cfg: None)
    hmm = tmp_path / "fake.hmm"
    hmm.write_text("HMMER3/f\n//\n")
    with pytest.raises(ValueError, match="not a pfam file of refdb.yaml"):
        sequences.build(world, pfam_hmm=hmm)
    assert not (world / "sequences.partial").exists() and not (world / "sequences").exists()


def test_the_label_is_the_files_version_not_the_presets():
    src = (REPO / "src" / "biobox" / "synthworld" / "sequences.py").read_text()
    assert 'release=str(cfg["profiles"]["pfam_release"])' not in src
    assert "release=pfam_src" in src


# --- item 5 (DEC-112): the example's control order by the release's Pfam version ----------------------------------------

ORDER_38_2 = "IMPDH tnsA+tnsB tniB . . . . . . . ^ cas5f cas7f cas6f . . . . . . ."
ORDER_39_0 = "IMPDH tnsB tniB . . . . . . . ^ cas5f cas7f cas6f . . . . . . ."  # card R-28's 39.0 run (its note §3)
CONTROL = bytes.fromhex("f76022e1d2b79430f7a0ff9febf01a47")
# the control window's domains by offset along the TniQ's strand; the fusion at -9 is TnsA+TnsB or TnsB alone
CONTROL_DOMAINS = {-10: ["PF00478.27"], -8: ["PF05621.16"], 0: ["PF06527.17"], 1: ["PF09614.14"],
                   2: ["PF09615.14"], 3: ["PF09618.14"]}


def _uid(*parts) -> bytes:
    return hashlib.md5(":".join(map(str, parts)).encode()).digest()


def _control_catalog(library: str | None, fusion: list[str]) -> duckdb.DuckDBPyConnection:
    """The control element's window only (offsets -10..10) as the example's SQL reads it. `library` is the
    `library=` partition value of every l1_domains row, or None for a table without the column."""
    con = duckdb.connect()
    lib_col = ", library VARCHAR" if library is not None else ""
    con.execute(f"CREATE TABLE l1_domains (protein_uid BLOB, model_acc VARCHAR, seq_bitscore DOUBLE{lib_col})")
    con.execute("CREATE TABLE contig_dim (contig_uid BLOB, genome_uid BLOB, contig_len BIGINT, is_circular BOOLEAN, "
                "release VARCHAR)")
    con.execute("CREATE TABLE genome_input (contig_uid BLOB, genome_uid BLOB, is_circular BOOLEAN, kind VARCHAR, "
                "stage VARCHAR)")
    con.execute("CREATE TABLE search_run (run VARCHAR, seed_json VARCHAR)")
    con.execute("CREATE TABLE search_hit (run VARCHAR, target_uid BLOB, target_kind VARCHAR, seq_bitscore DOUBLE)")
    con.execute("CREATE TABLE neighborhoods (run VARCHAR, anchor_feature_uid BLOB, anchor_protein_uid BLOB, "
                "contig_uid BLOB, feature_uid BLOB, protein_uid BLOB, \"offset\" SMALLINT, offset_rel SMALLINT, "
                "flags UTINYINT, start BIGINT, \"end\" BIGINT, strand TINYINT)")
    con.execute("CREATE MACRO contig_dim_now() AS TABLE SELECT * FROM contig_dim")
    con.execute("INSERT INTO search_run VALUES ('tniq', '{\"hmm\": \"PF06527\"}')")
    c = _uid("contig")
    con.execute("INSERT INTO contig_dim VALUES (?, ?, 1000000, false, 'rX')", [c, _uid("g")])
    con.execute("INSERT INTO genome_input VALUES (?, ?, false, 'prokaryote', 'S0')", [c, _uid("g")])
    doms = {**CONTROL_DOMAINS, -9: fusion}
    for off in range(-10, 11):
        p = _uid("p", off)
        start = 10_000 + 1_000 * (off + 10)
        con.execute("INSERT INTO neighborhoods VALUES ('tniq', ?, ?, ?, ?, ?, ?, ?, 0, ?, ?, -1)",
                    [CONTROL, _uid("p", 0), c, _uid("f", off), p, off, off, start, start + 900])
        for acc in doms.get(off, []):
            if library is None:
                con.execute("INSERT INTO l1_domains VALUES (?, ?, 100.0)", [p, acc])
            else:
                con.execute("INSERT INTO l1_domains VALUES (?, ?, 100.0, ?)", [p, acc, library])
    return con


def _check(tmp_path: Path, library: str | None, fusion: list[str]) -> tuple[str, str]:
    """(status, observed) of the `tniq_control_order` row, from the example's SQL and checker."""
    observed = dict(_control_catalog(library, fusion).execute((EX / "sql" / "checks.sql").read_text()).fetchall())
    obs = tmp_path / "observed.tsv"
    obs.write_text(f"check_id\tvalue\ntniq_control_order\t{observed['tniq_control_order']}\n")
    p = subprocess.run([sys.executable, "-I", str(CHECK), "--expected", str(EX / "expected.tsv"), str(obs)],
                       capture_output=True, text=True)
    for line in p.stdout.splitlines():
        f = line.split("\t")
        if f[1:2] == ["tniq_control_order"]:
            return f[0], f[2].removeprefix("observed=")
    raise AssertionError(p.stdout + p.stderr)


TNSA = ["PF08722.18", "PF27165.1"]
TNSB = ["PF27165.1"]


def test_at_38_2_the_control_order_is_as_before(tmp_path):
    assert _check(tmp_path, "pfam-38.2", TNSA) == ("ok", ORDER_38_2)  # the observed value is unchanged


def test_a_table_without_a_library_column_is_judged_as_38_2(tmp_path):
    assert _check(tmp_path, None, TNSA) == ("ok", ORDER_38_2)


def test_at_38_2_a_control_without_tnsa_still_fails(tmp_path):
    assert _check(tmp_path, "pfam-38.2", TNSB) == ("FAIL", ORDER_39_0)


def test_at_39_0_the_order_without_tnsa_holds(tmp_path):
    assert _check(tmp_path, "pfam-39.0", TNSB) == ("ok", "pfam-39.0: " + ORDER_39_0)


def test_at_39_0_the_38_2_order_fails(tmp_path):
    assert _check(tmp_path, "pfam-39.0", TNSA) == ("FAIL", "pfam-39.0: " + ORDER_38_2)  # TnsA seen: not 39.0's order


def test_at_39_0_any_other_difference_still_fails(tmp_path):
    assert _check(tmp_path, "pfam-39.0", [])[0] == "FAIL"  # the fusion gene sees nothing


def test_an_unknown_pfam_version_is_judged_as_38_2(tmp_path):
    assert _check(tmp_path, "pfam-40.0", TNSB) == ("FAIL", ORDER_39_0)


def test_a_release_naming_two_pfam_versions_is_judged_as_38_2(tmp_path):
    con = _control_catalog("pfam-38.2", TNSB)
    con.execute("INSERT INTO l1_domains SELECT protein_uid, model_acc, seq_bitscore, 'pfam-39.0' FROM l1_domains "
                "WHERE model_acc = 'PF06527.17'")
    got = dict(con.execute((EX / "sql" / "checks.sql").read_text()).fetchall())
    assert got["tniq_control_order"] == ORDER_39_0  # no prefix: a 38.2 expectation, which this order fails


def test_the_example_cites_dec_112_and_the_scores():
    readme = (EX / "README.md").read_text()
    assert "DEC-112" in readme and "25.4" in readme and "26.5" in readme and "PF08722.19" in readme
    rows = {r.split("\t")[0]: r.split("\t") for r in (EX / "expected.tsv").read_text().splitlines()}
    assert "DEC-112" in rows["tniq_control_order"][1]
    assert rows["tniq_control_order"][2] == "invariant"
    assert not rows["tniq_control_order"][3].startswith("[requires")  # only the array checks are conditional (E-14)
    assert "tniq_control_order_pfam_39_0" not in rows  # a recorded run lacks a new row: it would be `missing`
