"""Card C-98: SPIRE `SPX2+` cut into tranches, highest-yield habitats first, and the job lists of `tower`.

Covers (all on synthetic tables, never the tree's `sources.yaml` or `planning/`):
1. The order: level-1 habitats by the measured novel NR50 clusters per Gbp of card C-42, highest first; within a
   habitat the order of tranche 1 (`c48e_select.py`: Webster's sqrt(N_h) sequence over level-2 strata, studies in
   turn), checked against an independent sort of all Webster quotients and against tranche 1's joint
   aquatic-and-terrestrial order restricted to one habitat.
2. No sample of `SPX1`'s selection or of the pilot is in any tranche; every other sample with a published size is in
   exactly one; samples without one are listed apart.
3. Each tranche holds at most the Gbp cap at >= 5 kb and at most the download-byte cap, is the longest run of the
   order that does (the next sample would break a cap), and the tranches concatenated are the order.
4. The estimate at >= 5 kb: aquatic and terrestrial from the pooled pilot samples of both (as tranche 1), any other
   habitat from the pilot samples of that habitat alone; checked against a hand computation.
5. The selection files are byte-identical whatever the input order, and `SHA256SUMS` holds each file's sha256.
6. A job list from a selection passes `fetch_to_tower.sh --check` against a `sources.yaml` with SPIRE's URL form and
   is refused against one without it; no request is made.
"""

from __future__ import annotations

import hashlib
import importlib.util
import math
import os
import random
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest

pytestmark = pytest.mark.covers("C-98")

ROOT = Path(__file__).resolve().parents[2]
ORCH = ROOT / "scripts" / "orchestrator"
STAGE = ROOT / "scripts" / "stress" / "build_stage_pod"
FETCH = ORCH / "fetch_to_tower.sh"


def _load(path: Path, name: str):
    if not path.is_file():
        raise FileNotFoundError(f"missing script {path}")
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def c98():
    return _load(ORCH / "c98_spire_tranches.py", "c98_spire_tranches")


def c48e():
    return _load(STAGE / "c48e_select.py", "c48e_select")


YIELDS = {"aquatic": 465323.0, "anthropogenic": 425040.0, "terrestrial": 407439.0, "host-associated": 269797.0,
          "air": 90814.0, "unlabelled": 493912.0}


def _row(sid: str, study: str, hab2: str, bp: int | None, n50: int | None = 1000) -> dict:
    return {"sample_id": sid, "study": study, "habitat": hab2.split(":", 1)[0], "habitat2": hab2,
            "assembly_bp": bp, "assembly_n50": n50 if bp is not None else None}


def _table() -> list[dict]:
    """Five level-1 habitats with sized samples, one sized-less habitat (unlabelled), a few unsized samples."""
    rows = []
    for i in range(12):
        rows.append(_row(f"MAR{i:02d}", f"Sm{i % 3}", "aquatic:marine", None if i == 11 else 100_000_000 + 7_000_000 * i,
                         800 + 90 * i))
    for i in range(6):
        rows.append(_row(f"BEN{i:02d}", "Sb1" if i < 4 else "Sb2", "aquatic:benthic", 50_000_000 + 3_000_000 * i, 1500 + 10 * i))
    for i in range(9):
        rows.append(_row(f"SOI{i:02d}", f"Ss{i % 4}", "terrestrial:soil", 200_000_000 + 11_000_000 * i, 600 + 40 * i))
    rows.append(_row("TER00", "St1", "terrestrial", 30_000_000, 2000))
    for i in range(7):
        rows.append(_row(f"WWT{i:02d}", f"Sw{i % 2}", "anthropogenic:wastewater", 80_000_000 + 5_000_000 * i, 900 + 70 * i))
    for i in range(4):
        rows.append(_row(f"AGR{i:02d}", "Sa1", "anthropogenic:agriculture", 60_000_000 + 2_000_000 * i, 1100 + 30 * i))
    for i in range(8):
        rows.append(_row(f"GUT{i:02d}", f"Sg{i % 2}", "host-associated:animal host", 90_000_000 + 1_000_000 * i, 3000 + 5 * i))
    for i in range(3):
        rows.append(_row(f"PLA{i:02d}", "Sp1", "host-associated:plant host", 70_000_000, 2500))
    rows.append(_row("AIR00", "Sx1", "air", 40_000_000, 2500))
    for i in range(3):
        rows.append(_row(f"UNL{i:02d}", "Su1", "unlabelled", None))
    return rows


def _train() -> list[dict]:
    """Pilot samples with measured values: two aquatic, two terrestrial, two anthropogenic, one host, one air."""
    t = [("PA1", "aquatic", 1000, 1_000_000, 100_000, 10), ("PA2", "aquatic", 3000, 2_000_000, 600_000, 40),
         ("PT1", "terrestrial", 700, 1_000_000, 50_000, 5), ("PT2", "terrestrial", 1500, 3_000_000, 450_000, 30),
         ("PW1", "anthropogenic", 900, 1_000_000, 200_000, 20), ("PW2", "anthropogenic", 2000, 1_000_000, 300_000, 25),
         ("PH1", "host-associated", 3000, 1_000_000, 400_000, 30), ("PX1", "air", 2500, 1_000_000, 380_000, 9)]
    return [{"sample_id": s, "habitat": h, "assembly_n50": n50, "total_bp": tb, "bp_ge_5000": b5, "n_ge_5000": n5}
            for s, h, n50, tb, b5, n5 in t]


def _webster_oracle(avail: dict[str, int], weights: dict[str, float], k: int) -> Counter:
    """Independent check: the k largest quotients w_h / (2j + 1), j < avail_h, by one global sort."""
    q = sorted(((weights[h] / (2 * j + 1), h) for h in avail for j in range(avail[h])), reverse=True)
    return Counter(h for _, h in q[:k])


# --- 1. the order ---------------------------------------------------------------------------------------------------


def test_c98_habitats_come_in_order_of_measured_yield_and_each_keeps_tranche_one_order():
    m = c98()
    rows = _table()
    order, unsized = m.order_all(rows, YIELDS, seed=7)

    # habitats by yield, highest first; unlabelled ranks first but has no sized sample, so it is not in the order
    seen = []
    for r in order:
        if not seen or seen[-1] != r["habitat"]:
            seen.append(r["habitat"])
    assert seen == ["aquatic", "anthropogenic", "terrestrial", "host-associated", "air"]
    assert [r["order_rank"] for r in order] == list(range(1, len(order) + 1))
    assert sorted(r["sample_id"] for r in unsized) == ["MAR11", "UNL00", "UNL01", "UNL02"]

    # within aquatic and terrestrial: tranche 1's joint order restricted to each habitat
    joint, _ = c48e().tranche_order(rows, ("aquatic", "terrestrial"), 7)
    for hab in ("aquatic", "terrestrial"):
        assert [r["sample_id"] for r in order if r["habitat"] == hab] == \
               [r["sample_id"] for r in joint if r["habitat"] == hab], hab

    # within anthropogenic and host-associated: every prefix is Webster's sqrt(N_h) allocation (independent sort)
    for hab, n_h in (("anthropogenic", {"anthropogenic:wastewater": 7, "anthropogenic:agriculture": 4}),
                     ("host-associated", {"host-associated:animal host": 8, "host-associated:plant host": 3})):
        sub = [r for r in order if r["habitat"] == hab]
        w = {h: math.sqrt(n) for h, n in n_h.items()}
        for k in range(1, len(sub) + 1):
            assert Counter(r["habitat2"] for r in sub[:k]) == _webster_oracle(n_h, w, k), (hab, k)
        # studies in turn within a stratum
        ww = [r for r in sub if r["habitat2"] == "anthropogenic:wastewater"]
        if ww:
            assert ww[0]["study"] != ww[1]["study"]


def test_c98_a_habitat_without_a_yield_figure_comes_last_and_the_order_is_a_pure_function():
    m = c98()
    rows = _table()
    y = {k: v for k, v in YIELDS.items() if k != "anthropogenic"}
    order, _ = m.order_all(rows, y, seed=7)
    assert [r["habitat"] for r in order][-11:] == ["anthropogenic"] * 11
    a, ua = m.order_all(rows, YIELDS, seed=7)
    shuffled = list(rows)
    random.Random(3).shuffle(shuffled)
    b, ub = m.order_all(shuffled, dict(reversed(list(YIELDS.items()))), seed=7)
    assert a == b and ua == ub


# --- 2 and 3. exclusions and caps ------------------------------------------------------------------------------------


def _plan(m, rows=None, exclude=(), max_bp=150_000_000, max_wire=10**12, wire_per_bp=0.31):
    rows = rows if rows is not None else _table()
    order, unsized = m.order_all(rows, YIELDS, seed=7)
    est = m.estimate(order, _train(), k=2)
    tranches = m.cut(est, exclude=set(exclude), max_bp=max_bp, max_wire_bytes=max_wire, wire_per_bp=wire_per_bp)
    return order, est, tranches, unsized


def test_c98_no_sample_of_spx1_or_the_pilot_is_selected_and_every_other_is_selected_once():
    m = c98()
    spx1 = {"MAR03", "SOI02", "BEN01"}
    pilot = {"WWT04", "GUT00", "SOI02"}
    order, _est, tranches, unsized = _plan(m, exclude=spx1 | pilot)
    picked = [r["sample_id"] for t in tranches for r in t]
    assert len(picked) == len(set(picked))
    assert not set(picked) & (spx1 | pilot)
    assert set(picked) == {r["sample_id"] for r in order} - spx1 - pilot
    assert not set(picked) & {r["sample_id"] for r in unsized}
    # tranches are numbered from 2 (tranche 1 is SPX1)
    assert [t[0]["tranche"] for t in tranches] == list(range(2, 2 + len(tranches)))


@pytest.mark.parametrize("max_bp,max_wire", [(150_000_000, 10**12), (10**12, 400_000_000), (90_000_000, 250_000_000)])
def test_c98_tranches_respect_both_caps_and_each_is_the_longest_run_that_does(max_bp, max_wire):
    m = c98()
    excl = {"MAR03", "WWT04"}
    order, est, tranches, _ = _plan(m, exclude=excl, max_bp=max_bp, max_wire=max_wire)
    assert len(tranches) >= 3
    seq = [r for r in est if r["sample_id"] not in excl]
    assert [r["sample_id"] for t in tranches for r in t] == [r["sample_id"] for r in seq]
    for i, t in enumerate(tranches):
        bp = sum(int(r["est_bp_ge_5000"]) for r in t)
        wire = sum(int(r["est_wire_bytes"]) for r in t)
        assert bp <= max_bp and wire <= max_wire
        assert t[-1]["cum_est_bp_ge_5000"] == bp and t[-1]["cum_est_wire_bytes"] == wire
        if i + 1 < len(tranches):
            nxt = tranches[i + 1][0]
            assert bp + int(nxt["est_bp_ge_5000"]) > max_bp or wire + int(nxt["est_wire_bytes"]) > max_wire
    for r in (r for t in tranches for r in t):
        assert r["est_wire_bytes"] == round(int(r["assembly_bp"]) * 0.31)


def test_c98_a_sample_larger_than_a_cap_alone_is_refused():
    m = c98()
    with pytest.raises(ValueError, match="cap"):
        _plan(m, max_bp=1_000)


# --- 4. the estimate -------------------------------------------------------------------------------------------------


def test_c98_estimate_pools_aquatic_with_terrestrial_and_keeps_other_habitats_apart():
    m = c98()
    order, _ = m.order_all(_table(), YIELDS, seed=7)
    est = {r["sample_id"]: r for r in m.estimate(order, _train(), k=2)}
    # MAR00 (n50 800, aquatic): nearest two in ln(N50) of PA1, PA2, PT1, PT2 are PT1 (700) and PA1 (1000)
    assert est["MAR00"]["est_bp_ge_5000"] == round(100_000_000 * (50_000 + 100_000) / 2_000_000)
    assert est["MAR00"]["est_n_ge_5000"] == round(100_000_000 * (5 + 10) / 2_000_000)
    # WWT00 (n50 900, anthropogenic): only PW1 and PW2 qualify, whatever is nearer elsewhere (PA1 at 1000)
    assert est["WWT00"]["est_bp_ge_5000"] == round(80_000_000 * (200_000 + 300_000) / 2_000_000)
    # GUT00 (host-associated): one pilot sample only
    assert est["GUT00"]["est_bp_ge_5000"] == round(90_000_000 * 400_000 / 1_000_000)
    assert est["AIR00"]["est_n_ge_5000"] == round(40_000_000 * 9 / 1_000_000)
    assert {r["est_source"] for r in est.values()} == {"nearest_n50"}


# --- 5. the files ----------------------------------------------------------------------------------------------------


def test_c98_selection_files_are_deterministic_and_sha256sums_names_each(tmp_path):
    m = c98()
    _o, _e, tranches, unsized = _plan(m, exclude={"MAR03"})
    a, b = tmp_path / "a", tmp_path / "b"
    m.write_plan(a, tranches, unsized, {"seed": 7})
    rows = _table()
    random.Random(11).shuffle(rows)
    _o2, _e2, tranches2, unsized2 = _plan(m, rows=rows, exclude={"MAR03"})
    m.write_plan(b, tranches2, unsized2, {"seed": 7})
    files_a = sorted(p.relative_to(a).as_posix() for p in a.rglob("*") if p.is_file())
    files_b = sorted(p.relative_to(b).as_posix() for p in b.rglob("*") if p.is_file())
    assert files_a == files_b
    for f in files_a:
        assert (a / f).read_bytes() == (b / f).read_bytes(), f
    sums = dict(reversed(line.split("  ", 1)) for line in (a / "SHA256SUMS").read_text().splitlines())
    for k in range(2, 2 + len(tranches)):
        f = f"tranche_{k}/selection.tsv"
        assert sums[f] == hashlib.sha256((a / f).read_bytes()).hexdigest()
        lines = (a / f).read_text().splitlines()
        assert lines[0].split("\t")[:2] == ["order_rank", "sample_id"]
        assert len(lines) == 1 + len(tranches[k - 2])


def test_c98_pilot_samples_not_in_spx1_are_selected_with_their_measured_values():
    """DEC-107 (2): the pilot's samples are back in the universe; one the pilot measured carries its measured values."""
    m = c98()
    rows = _table() + [_row("PA1", "Sp9", "aquatic:marine", 1_000_000, 1000),
                       _row("PW1", "Sw9", "anthropogenic:wastewater", 1_000_000, 900)]
    _o, _e, tranches, _u = _plan(m, rows=rows, exclude={"MAR03"})
    got = {r["sample_id"]: r for t in tranches for r in t}
    assert got["PA1"]["est_source"] == "measured_pilot" and got["PA1"]["est_bp_ge_5000"] == 100_000
    assert got["PW1"]["est_source"] == "measured_pilot" and got["PW1"]["est_n_ge_5000"] == 20
    assert "MAR03" not in got


# --- 5b. the probe of samples without a published size (DEC-107 (3)) --------------------------------------------------


def _unsized_table() -> list[dict]:
    rows = [_row(f"U{i:03d}", f"Su{i % 9}", "unlabelled", None) for i in range(60)]
    rows += [_row(f"H{i:03d}", f"Sh{i % 5}", "host-associated:animal host" if i % 4 else "host-associated:plant host", None)
             for i in range(30)]
    rows += [_row(f"T{i:03d}", f"St{i % 3}", "terrestrial:soil", None) for i in range(8)]
    rows += [_row(f"A{i:03d}", "Sa1", "aquatic:marine", None) for i in range(3)]
    rows += [_row("SIZED", "Sz", "aquatic:marine", 5_000_000)]
    return rows


def test_c98_probe_is_stratified_by_habitat_unlabelled_first_and_skips_spx1_and_pilot():
    m = c98()
    _o, unsized = m.order_all(_unsized_table(), YIELDS, seed=7)
    skip = {"U000", "U001", "H005", "T007"}
    pr = m.probe(unsized, YIELDS, n=20, seed=7, skip=skip)
    assert len(pr) == 20 and [r["probe_rank"] for r in pr] == list(range(1, 21))
    ids = [r["sample_id"] for r in pr]
    assert len(set(ids)) == 20 and not set(ids) & skip and "SIZED" not in ids
    # habitats in yield order, unlabelled first; each habitat's share is Webster's on sqrt(available)
    habs = []
    for r in pr:
        if not habs or habs[-1] != r["habitat"]:
            habs.append(r["habitat"])
    assert habs[0] == "unlabelled" and habs == sorted(habs, key=lambda h: -YIELDS[h])
    avail = {"unlabelled": 58, "host-associated": 29, "terrestrial": 7, "aquatic": 3}
    assert Counter(r["habitat"] for r in pr) == _webster_oracle(avail, {h: math.sqrt(n) for h, n in avail.items()}, 20)
    # studies in turn within a habitat's stratum
    unl = [r["study"] for r in pr if r["habitat"] == "unlabelled"]
    assert len(set(unl[:9])) == min(9, len(unl))


def test_c98_probe_is_a_pure_function_and_takes_all_when_fewer_than_n():
    m = c98()
    rows = _unsized_table()
    _o, unsized = m.order_all(rows, YIELDS, seed=7)
    a = m.probe(unsized, YIELDS, n=20, seed=7, skip=set())
    random.Random(5).shuffle(rows)
    _o, unsized2 = m.order_all(rows, YIELDS, seed=7)
    assert m.probe(unsized2, YIELDS, n=20, seed=7, skip=set()) == a
    assert [r["sample_id"] for r in m.probe(unsized, YIELDS, n=20, seed=8, skip=set())] != [r["sample_id"] for r in a]
    assert len(m.probe(unsized, YIELDS, n=1000, seed=7, skip=set())) == 101


def test_c98_write_plan_writes_the_probe_with_its_sha256(tmp_path):
    m = c98()
    _o, _e, tranches, unsized = _plan(m)
    pr = m.probe(m.order_all(_unsized_table(), YIELDS, seed=7)[1], YIELDS, n=10, seed=7, skip=set())
    m.write_plan(tmp_path, tranches, unsized, {"seed": 7}, probe=pr)
    f = tmp_path / "probe_nosize" / "selection.tsv"
    lines = f.read_text().splitlines()
    assert lines[0].split("\t")[:2] == ["probe_rank", "sample_id"] and len(lines) == 11
    sums = (tmp_path / "SHA256SUMS").read_text()
    assert f"{hashlib.sha256(f.read_bytes()).hexdigest()}  probe_nosize/selection.tsv" in sums


# --- 6. the job list -------------------------------------------------------------------------------------------------

SOURCES_OK = """version: 1
sources:
  - name: other
    url: https://example.org/data/{file}
  - name: spire_tranches_spx2
    url: https://spire.embl.de/download_assembly/{sample_id}
"""
SOURCES_NO = """version: 1
sources:
  - name: other
    url: https://example.org/data/{file}
"""


def _env(tmp_path: Path) -> dict:
    bindir = tmp_path / "bin"
    bindir.mkdir()
    stub = bindir / "curl"
    stub.write_text(f"#!{sys.executable}\nimport sys\nopen({str(tmp_path / 'calls')!r}, 'a').write(' '.join(sys.argv) + '\\n')\n")
    stub.chmod(0o755)
    env = dict(os.environ)
    env.update({"PATH": f"{bindir}{os.pathsep}{env['PATH']}", "TMPDIR": str(tmp_path)})
    return env


def test_c98_job_list_matches_the_spire_url_form_and_passes_check(tmp_path):
    m = c98()
    _o, _e, tranches, _u = _plan(m)
    t2 = tranches[0]
    text = m.job_list(t2, name="SPIRE_SPX/tranche_2", licence="CC BY-SA 4.0", header=["card C-98 test"])
    lines = [ln for ln in text.splitlines() if ln and not ln.startswith("#")]
    assert len(lines) == len(t2)
    for ln, r in zip(lines, t2):
        f = ln.split("\t")
        assert f == ["SPIRE_SPX/tranche_2", f"{r['sample_id']}.fa.gz",
                     f"https://spire.embl.de/download_assembly/{r['sample_id']}", "-", "CC BY-SA 4.0"]
    lst = tmp_path / "28_spx2_tranche_2.tsv"
    lst.write_text(text)
    env = _env(tmp_path)
    ok_src = tmp_path / "ok.yaml"
    ok_src.write_text(SOURCES_OK)
    r = subprocess.run(["bash", str(FETCH), "--check", "--sources", str(ok_src), str(lst)], env=env,
                       capture_output=True, text=True, timeout=120)
    assert r.returncode == 0, r.stdout + r.stderr
    assert f"check: {len(t2)} URLs, all covered by sources.yaml" in r.stdout
    assert r.stdout.count("match spire_tranches_spx2 https://spire.embl.de/download_assembly/") == len(t2)
    no_src = tmp_path / "no.yaml"
    no_src.write_text(SOURCES_NO)
    r = subprocess.run(["bash", str(FETCH), "--check", "--sources", str(no_src), str(lst)], env=env,
                       capture_output=True, text=True, timeout=120)
    assert r.returncode == 2 and "not covered" in r.stderr
    assert not (tmp_path / "calls").exists()


def test_c98_job_list_quotes_the_url_and_refuses_a_sample_id_unfit_for_a_file_name():
    m = c98()
    r = {"sample_id": "6A_Y2.1", "order_rank": 1}
    assert "https://spire.embl.de/download_assembly/6A_Y2.1\t" in m.job_list([r], name="S/t", licence="x")
    with pytest.raises(ValueError, match="file name"):
        m.job_list([{"sample_id": "a/b", "order_rank": 1}], name="S/t", licence="x")
    with pytest.raises(ValueError, match="file name"):
        m.job_list([{"sample_id": "-x", "order_rank": 1}], name="S/t", licence="x")
