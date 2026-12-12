"""Ring R1: card C-106 (DEC-122): a block volume beside the NVMe for a release train's temporary files and its tars.

- The chain's disk gate (`scripts/oci/r26122_pipeline.sh`) sums per filesystem: each term to the filesystem its path
  lives on, each filesystem against its own limit (`/tmp`'s `GATE_DISK_MAX_TB`, another's `GATE_VOL_MAX_FRAC` of its
  size), so a filesystem over its limit is not hidden by room on another. With one filesystem it is today's gate.
- `TRAIN_TMP` (the train's temporary directory) and `TAR_DIR` (the tars) are settings of the chain; `TRAIN_TMP` is one
  of `release_train.sh` too, its default `$WORK/tmp`.

The chain runs as card A-44's tests run it (`test_a44_oci_pipeline_scripts.State`, unchanged, `DRY_RUN=1`). The fake
filesystems are lines of `GATE_FS_TABLE` (mount, size, used), which only a dry run takes; the helper's own reading of
real filesystems is tested on two that differ on every Linux host. The oracle is the sum written here by hand. The
train runs in card A-25's stubbed world (`test_c46_release_train._a25_make_train_world`, unchanged). No MMseqs2,
MinCED or hmmsearch is used.
"""

from __future__ import annotations

import importlib.util
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

pytestmark = pytest.mark.covers("C-106", "A-44", "C-46")  # ring R1 (by directory)


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


A44 = _load("a44_for_c106", Path(__file__).with_name("test_a44_oci_pipeline_scripts.py"))
C46 = _load("c46_for_c106", Path(__file__).with_name("test_c46_release_train.py"))
A42 = _load("a42_for_c106", Path(__file__).with_name("test_a42_train_profile_threads.py"))

NEW_RATIO = 683.038 / 151.205  # card A-44's fixture: r26.12.2's new Gbp over r26.12.1's
TOTAL_RATIO = (438.238 + 683.038) / 438.238
STAGE_TAR, RELEASE_TAR, SCRATCH = 50_000_000_000, 150_000_000_000, 391.65e9  # r26.12.1's, in this fixture
STAGES = 2 * STAGE_TAR * NEW_RATIO
RELEASE = RELEASE_TAR * TOTAL_RATIO
TRAIN = SCRATCH * TOTAL_RATIO
TB = 1e12


# --- the chain's disk gate ------------------------------------------------------------------------------------------


def _state(tmp_path: Path, table: list[tuple[str, float, float]] | None = None):
    """Card A-44's fixture with tars of a size that counts, a directory for the volume under BASE, and a table of fake
    filesystems: (mount under BASE, size, used)."""
    st = A44.State(tmp_path)
    for s in A44.PREV_STAGES:
        b = st.stages_home / s.lower() / "backup.tsv"
        f = b.read_text().split("\t")
        b.write_text("\t".join([f[0], str(STAGE_TAR), *f[2:]]))
    with open(st.backups / "added_r26_12_1.tar", "r+b") as fh:
        fh.truncate(RELEASE_TAR)  # sparse
    vol = st.base / "vol"
    (vol / "tars").mkdir(parents=True)
    env = {}
    if table is not None:
        t = tmp_path / "fs.tsv"
        t.write_text("".join(f"{(st.base / m).resolve()}\t{int(size)}\t{int(used)}\n" for m, size, used in table))
        env["GATE_FS_TABLE"] = str(t)
    return st, vol, env


def _on_volume(vol: Path) -> dict[str, str]:
    return {"TAR_DIR": str(vol / "tars"), "TRAIN_TMP": str(vol / "train_tmp")}


def _disk(st) -> dict:
    return st.gates()["gates"]["disk"]


def _by_mount(d: dict, base: Path) -> dict[str, dict]:
    return {os.path.relpath(f["mount"], base.resolve()): f for f in d["filesystems"]}


def test_c106_each_term_goes_to_the_filesystem_its_path_lives_on(tmp_path):
    st, vol, env = _state(tmp_path, [(".", 3.84 * TB, 1.0 * TB), ("vol", 4.4 * TB, 0.1 * TB)])
    r = st.run(GATE_TMP_USED_B="", **env, **_on_volume(vol))
    assert r.returncode == 0, A44._out(r)
    d = _disk(st)
    fs = _by_mount(d, st.base)
    assert set(fs) == {".", "vol"}
    root_want = 1.0 * TB + STAGES + RELEASE
    vol_want = 0.1 * TB + STAGES + RELEASE + TRAIN
    assert root_want + vol_want > 3.0 * TB  # one filesystem of 3.0 TB would not take them
    assert fs["."]["value_tb"] == pytest.approx(root_want / TB, abs=2e-3)
    assert fs["vol"]["value_tb"] == pytest.approx(vol_want / TB, abs=2e-3)
    assert fs["."]["limit_tb"] == 3.0  # /tmp's approved threshold stands
    assert fs["vol"]["limit_tb"] == pytest.approx(0.85 * 4.4)
    assert fs["."]["pass"] is True and fs["vol"]["pass"] is True and d["pass"] is True
    assert set(fs["."]["terms_tb"]) >= {"used_now", "root_additions"}
    assert "scratch_peak" not in fs["."]["terms_tb"] and "stage_tars" not in fs["."]["terms_tb"]
    assert set(fs["vol"]["terms_tb"]) == {"used_now", "stage_tars", "release_tar", "scratch_peak"}
    assert d["value"] == {f["mount"]: f["value_tb"] for f in d["filesystems"]}
    assert d["threshold"] == {f["mount"]: f["limit_tb"] for f in d["filesystems"]}


@pytest.mark.parametrize("over, root_used, vol_size", [
    ("vol", 0.0, 2.1 * TB),  # the volume needs 1.84 TB, over 0.85 x 2.1; /tmp has room
    (".", 2.3 * TB, 4.4 * TB),  # /tmp needs 3.14 TB, over 3.0; the volume has room
])
def test_c106_a_filesystem_over_its_limit_fails_though_the_sum_would_pass(tmp_path, over, root_used, vol_size):
    st, vol, env = _state(tmp_path, [(".", 3.84 * TB, root_used), ("vol", vol_size, 0)])
    need = {".": root_used + STAGES + RELEASE, "vol": STAGES + RELEASE + TRAIN}
    limit = {".": 3.0 * TB, "vol": 0.85 * vol_size}
    assert need[over] > limit[over] and sum(need.values()) < sum(limit.values())  # the sum hides it
    v = A44._gate_fails(st, "disk", GATE_TMP_USED_B="", **env, **_on_volume(vol))
    fs = _by_mount(v, st.base)
    assert fs[over]["pass"] is False
    assert fs["vol" if over == "." else "."]["pass"] is True
    for k in need:
        assert fs[k]["value_tb"] == pytest.approx(need[k] / TB, abs=2e-3)


def test_c106_tars_and_train_tmp_may_be_on_two_volumes(tmp_path):
    st, vol, env = _state(tmp_path, [(".", 3.84 * TB, 1.0 * TB), ("vol", 4.4 * TB, 0), ("vol2", 1.0 * TB, 0)])
    (st.base / "vol2").mkdir()
    v = A44._gate_fails(st, "disk", GATE_TMP_USED_B="", **env, TAR_DIR=str(vol / "tars"),
                        TRAIN_TMP=str(st.base / "vol2" / "t"))
    fs = _by_mount(v, st.base)
    assert fs["vol2"]["pass"] is False and fs["."]["pass"] is True and fs["vol"]["pass"] is True
    assert fs["vol2"]["value_tb"] == pytest.approx(TRAIN / TB, abs=2e-3)
    assert fs["vol"]["value_tb"] == pytest.approx((STAGES + RELEASE) / TB, abs=2e-3)


def test_c106_volume_settings_on_the_root_s_filesystem_are_summed_with_it(tmp_path):
    """The volume is not mounted: its directories are on /tmp, and so is what they will hold."""
    st, vol, env = _state(tmp_path, [(".", 3.84 * TB, 1.0 * TB)])
    v = A44._gate_fails(st, "disk", GATE_TMP_USED_B="", **env, **_on_volume(vol))
    assert len(v["filesystems"]) == 1
    assert v["value"] == pytest.approx((1.0 * TB + 2 * (STAGES + RELEASE) + TRAIN) / TB, abs=2e-3)
    assert v["threshold"] == 3.0


def test_c106_one_filesystem_gives_today_s_gate(tmp_path):
    """No setting given: the value, threshold and terms of cards A-44b and B-97b, with the real filesystem and with a
    table of one."""
    st, _, env = _state(tmp_path / "table", [(".", 3.84 * TB, 0.1 * TB)])
    r = st.run(GATE_TMP_USED_B="", **env)
    assert r.returncode == 0, A44._out(r)
    real, _, _ = _state(tmp_path / "real")
    r = real.run(GATE_TMP_USED_B=str(int(0.1 * TB)))
    assert r.returncode == 0, A44._out(r)
    a, b = _disk(st), _disk(real)
    want = (0.1 * TB + 2 * (STAGES + RELEASE) + TRAIN) / TB
    for d in (a, b):
        assert d["value"] == pytest.approx(want, abs=2e-3) and d["threshold"] == 3.0 and d["pass"] is True
        assert d["terms_tb"] == {"used_now": 0.1, "root_additions": round((STAGES + RELEASE) / TB, 3),
                                 "stage_tars": round(STAGES / TB, 3), "release_tar": round(RELEASE / TB, 3),
                                 "scratch_peak": round(TRAIN / TB, 3), "inputs_not_on_tmp": 0.0, "retire_frees": 0.0}
        assert len(d["filesystems"]) == 1
    for s in (st, real):  # and the train's and the wave's commands name neither setting
        log = "\n".join(s.dry_log())
        assert "TRAIN_TMP=" not in log and f"BACKUP_DIR={s.backups} " in log


def test_c106_inputs_on_the_volume_are_in_its_used_now(tmp_path):
    st, vol, env = _state(tmp_path, [(".", 3.84 * TB, 1.0 * TB), ("vol", 4.4 * TB, 0.2 * TB),
                                     ("s2", 1.0 * TB, 0.5 * TB)])
    r = st.run(GATE_TMP_USED_B="", **env, **_on_volume(vol))
    assert r.returncode == 0, A44._out(r)
    d = _disk(st)
    assert set(_by_mount(d, st.base)) == {".", "vol"}  # a disk that only holds inputs is written to by no step
    n = sum(f.stat().st_size for f in st.inputs.rglob("*") if f.is_file())
    root = _by_mount(d, st.base)["."]
    assert 0 < n < 1_000_000 and "inputs_not_on_tmp" in root["terms_tb"]  # counted to /tmp, as today

    st, _, env = _state(tmp_path / "b", [(".", 3.84 * TB, 1.0 * TB), ("s2", 4.4 * TB, 0.2 * TB)])
    for f in st.inputs.rglob("*.fna.gz"):  # the volume holds the inputs too; large enough to show in a term
        if "part" not in f.name:
            os.truncate(f, 10**10)  # sparse: the unsplit object, which no SUM= line names
    r = st.run(GATE_TMP_USED_B="", **env, **_on_volume(st.base / "s2"))
    assert r.returncode == 2, A44._out(r)  # no s2/tars yet: refused, not made
    (st.base / "s2" / "tars").mkdir()
    r = st.run(GATE_TMP_USED_B="", **env, **_on_volume(st.base / "s2"))
    assert r.returncode == 0, A44._out(r)
    d = _disk(st)
    assert set(_by_mount(d, st.base)) == {".", "s2"}
    assert d["terms_tb"]["inputs_not_on_tmp"] == 0 and d["inputs_already_on_tmp_tb"] == 0.02


def test_c106_the_retire_s_credit_goes_to_the_root_s_filesystem_only(tmp_path):
    st, vol, env = _state(tmp_path, [(".", 3.84 * TB, 2.3 * TB), ("vol", 2.1 * TB, 0)])
    src = st.tree_src / "src" / "biobox" / "catalog.py"
    src.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(A44.REPO / "src" / "biobox" / "catalog.py", src)
    path = "l2/cluster_member/release=r26.12.1/part-0.parquet"
    (st.root / path).parent.mkdir(parents=True)
    with open(st.root / path, "wb") as fh:
        fh.truncate(500_000_000_000)  # sparse
    (st.root / "manifests" / "release=r26.12.1.json").write_text(json.dumps({
        "stages": list(A44.PREV_STAGES),
        "files": [{"path": path, "table": "cluster_member", "partitions": {"release": "r26.12.1"}}]}))
    v = A44._gate_fails(st, "disk", GATE_TMP_USED_B="", RETIRE_PREV="1", **env, **_on_volume(vol))
    fs = _by_mount(v, st.base)
    assert fs["."]["pass"] is True and fs["."]["terms_tb"]["retire_frees"] == 0.5
    assert fs["."]["value_tb"] == pytest.approx((1.8 * TB + STAGES + RELEASE) / TB, abs=2e-3)
    assert fs["vol"]["pass"] is False and "retire_frees" not in fs["vol"]["terms_tb"]


def test_c106_the_chain_passes_the_settings_to_the_wave_and_the_trains(tmp_path):
    st, vol, env = _state(tmp_path, [(".", 3.84 * TB, 1.0 * TB), ("vol", 4.4 * TB, 0)])
    r = st.run(GATE_TMP_USED_B="", **env, **_on_volume(vol))
    assert r.returncode == 0, A44._out(r)
    log = {ln.split("\t", 1)[0]: ln for ln in st.dry_log()}
    assert f" TRAIN_TMP={vol}/train_tmp " in log["train"] and f" BACKUP_DIR={vol}/tars " in log["train"]
    assert f" BACKUP_DIR={vol}/tars " in log["wave"]
    assert f" TRAIN_TMP={vol}/train_tmp_rh " in log["train_rh"]  # the rehearsal writes to the volume too, apart
    assert (vol / "tars" / "added_r26_12_2.tar").is_file()
    assert not (st.backups / "added_r26_12_2.tar").exists()


@pytest.mark.parametrize("case", ["no tar dir", "no parent", "outside base", "relative", "odd characters"])
def test_c106_a_volume_that_is_not_there_is_refused_before_anything(tmp_path, case):
    st, vol, _ = _state(tmp_path)
    out = tmp_path / "outside"
    out.mkdir()
    bad = {"no tar dir": {"TAR_DIR": str(vol / "none")}, "no parent": {"TRAIN_TMP": str(vol / "none" / "t")},
           "outside base": {"TAR_DIR": str(out)}, "relative": {"TRAIN_TMP": "vol/t"},
           "odd characters": {"TRAIN_TMP": str(vol / "a b")}}[case]
    r = st.run(**bad)
    assert r.returncode == 2, A44._out(r)
    assert next(iter(bad)) in r.stderr
    assert not (st.p / "GATES.json").exists() and st.dry_log() == []


def test_c106_the_fake_table_is_refused_outside_a_dry_run(tmp_path):
    st, _, env = _state(tmp_path, [(".", 3.84 * TB, 0)])
    # GATES_APPROVED empty: whatever the order of the checks, nothing is launched
    r = st.run(DRY_RUN="0", GATES_APPROVED="", **env)
    assert r.returncode == 2 and "GATE_FS_TABLE" in r.stderr, A44._out(r)


def test_c106_the_helper_tells_real_filesystems_apart(tmp_path):
    st, _, _ = _state(tmp_path)
    assert st.run().returncode == 0
    h = _load("c106_helper", st.p / "a44_helper.py")
    fs = h.Filesystems("")
    here = fs.of(tmp_path)
    assert fs.of(tmp_path / "not" / "there" / "yet") == here  # the nearest directory that exists
    assert fs.of("/proc/self") != here
    size, used = fs.space(here)
    s = os.statvfs(tmp_path)
    assert size == s.f_blocks * s.f_frsize
    assert 0 <= used <= size


# --- release_train.sh's TRAIN_TMP -----------------------------------------------------------------------------------


def _world(tmp_path: Path, **extra: str):
    drv, capture, work, env = C46._a25_make_train_world(tmp_path)
    env.pop("SCRATCH_MAX_GB", None)
    env["BIOBOX_TRAIN_NOW"] = "2026-11-24T14:00:00"
    env.update(extra)
    # card A-25's pod_run.sh stub drops the options: keep them, and what the profile's copy holds
    pod_run = Path(env["TREE"]) / "scripts" / "pod_run.sh"
    pod_run.write_text(pod_run.read_text().replace('#!/bin/sh\n', '#!/bin/sh\necho "argv $*" >> "$CAPTURE_LOG"\n', 1))
    return drv, capture, work, env


def _train(drv: Path, env: dict, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(["bash", str(drv), *(args or ("run",)), "--no-live-cpu"], env=env, capture_output=True,
                          text=True, timeout=120)


def test_c106_train_tmp_default_is_work_tmp(tmp_path):
    drv, capture, work, env = _world(tmp_path)
    r = _train(drv, env)
    assert r.returncode == 0, r.stdout + r.stderr
    assert f"\ntmp: {work}/tmp\n" in "\n" + (work / "profile.yaml").read_text()
    argv = [ln for ln in capture.read_text().splitlines() if ln.startswith("argv ")]
    assert len(argv) == 2 and all(f"--bind {work}" not in ln for ln in argv), argv
    assert "(unset: free /tmp " in (work / "driver.log").read_text()


def test_c106_train_tmp_moves_the_train_s_temporary_files(tmp_path):
    vol = tmp_path / "vol"
    vol.mkdir()
    (vol / "other").mkdir()
    (vol / "other" / "keep").write_text("a tar\n")
    tt = vol / "train"
    (tt / "scratch").mkdir(parents=True)
    with open(tt / "scratch" / "left.bin", "wb") as fh:
        fh.truncate(50 * 10**9)  # sparse: what a stopped build left
    drv, capture, work, env = _world(tmp_path, TRAIN_TMP=str(tt))
    r = _train(drv, env)
    assert r.returncode == 0, r.stdout + r.stderr
    assert f"\ntmp: {tt}\n" in "\n" + (work / "profile.yaml").read_text()  # build-stage: <profile tmp>/scratch
    argv = [ln for ln in capture.read_text().splitlines() if ln.startswith("argv ")]
    assert len(argv) == 2 and all(f"--bind {tt} " in ln for ln in argv), argv  # the build and the pack
    m = re.search(r"\(unset: free (\S+) ([0-9.]+) GB \+ scratch ([0-9.]+) GB present", (work / "driver.log").read_text())
    assert m and m[1] == str(tt) and float(m[3]) == pytest.approx(50.0, abs=0.1), m
    assert float(m[2]) == pytest.approx(shutil.disk_usage(vol).free / 1e9, abs=50)
    assert not (tt / "scratch").exists()  # cleared after the build, as $WORK/tmp/scratch is
    assert (vol / "other" / "keep").read_text() == "a tar\n"
    assert not (work / "tmp" / "scratch").exists()


@pytest.mark.parametrize("value", ["{t}/none/train", "vol/train", "{t}/a b"])
def test_c106_train_tmp_without_its_volume_is_refused(tmp_path, value):
    v = value.format(t=tmp_path)
    drv, capture, work, env = _world(tmp_path, TRAIN_TMP=v)
    r = _train(drv, env)
    assert r.returncode == 2, r.stdout + r.stderr
    assert "TRAIN_TMP" in r.stderr and capture.read_text() == ""
    assert not (work / "driver.log").exists()


def test_c106_a_resume_keeps_the_first_launch_s_train_tmp(tmp_path):
    drv, _, env, _ = A42._resume_world(tmp_path, A42.OCI, "--threads 18 --scan-cpus 18")
    env["BIOBOX_TRAIN_NOW"] = A42.TUE_DAY
    ok = _train(drv, env, "--dry-run")
    assert ok.returncode == 0, ok.stdout + ok.stderr
    (tmp_path / "vol").mkdir()
    env["TRAIN_TMP"] = str(tmp_path / "vol" / "train")
    r = _train(drv, env, "--dry-run")
    assert r.returncode != 0 and "its cut and scratch must not change" in r.stdout, r.stdout + r.stderr
