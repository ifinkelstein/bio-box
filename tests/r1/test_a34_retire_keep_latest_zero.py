"""Ring R1: card A-34 — `release retire --keep-latest 0`, archived `--earlier` tar calibration in
`train_est.py`, and `$WORK/tmp` pruning in `release_train.sh` (`DEC-98 (1)`).
"""

from __future__ import annotations

import builtins
import hashlib
import importlib.util
import io as pyio
import json
import os
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from biobox import catalog, cli, io, ledger, provenance
from biobox.l1.genecall import GENE_CALL_VERSION as GCV
from biobox.registry.schemas import TABLES

sys.path.insert(0, str(Path(__file__).parent))
from test_c54_release_retire import (  # noqa: E402
    _copy_arg,
    _make_backup_tar,
    _sha256,
    _write_minimal_release,
    _write_minimal_stage,
)

pytestmark = [pytest.mark.covers("A-34", "C-54", "LY-10")]

REPO = Path(__file__).resolve().parents[2]
POD_DIR = REPO / "scripts" / "stress" / "build_stage_pod"
TRAIN_EST = POD_DIR / "train_est.py"
RELEASE_TRAIN = POD_DIR / "release_train.sh"
PROFILE = REPO / "profiles" / "wilkcomp02.yaml"
PACK_ID = "02dec8312fff239cfed68b255e02f60e"


def _load_train_est():
    spec = importlib.util.spec_from_file_location("train_est_a34", TRAIN_EST)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["train_est_a34"] = mod
    spec.loader.exec_module(mod)
    return mod


def _write_profile(tmp_path: Path, prof_tmp: Path) -> Path:
    prof_path = tmp_path / "profile.yaml"
    prof_path.write_text(
        f"max_threads_day: 2\nmax_threads_night: 2\nday_start_hour: 8\nday_end_hour: 20\n"
        f"mem_scope: 8G\nrequire_mem_cap: false\nnice_monolithic: 19\nnice_fanout: 15\n"
        f"cpu_min_per_process: 300\nsmall_file_floor_bytes: 1000\ntmp: {prof_tmp}\n"
        f"durable: {tmp_path / 'dur'}\nbulk: {tmp_path / 'bulk'}\n"
    )
    return prof_path


# --- (a) `bio-box release retire --keep-latest 0` & all-archived root behavior ----------------------------------


def test_a34_keep_latest_zero_retires_newest_and_all_rolling_while_preserving_guards(tmp_path, capsys):
    root = tmp_path / "root"
    _write_minimal_stage(root, "S0")
    for rel in ("rS0.1", "rM.2", "r26.11.1", "r26.11.2", "r26.11.3"):
        _write_minimal_release(root, rel)

    prof_tmp = tmp_path / "prof_tmp"
    for rel in ("rM.2", "r26.11.1", "r26.11.2", "r26.11.3"):
        pdir = prof_tmp / "packs" / f"release={rel}" / PACK_ID
        pdir.mkdir(parents=True)
        (pdir / "pack_manifest.json").write_text("{}\n")
    prof_path = _write_profile(tmp_path, prof_tmp)

    # CLI help documents `--keep-latest >= 0; DEC-66, DEC-98`
    with pytest.raises(SystemExit) as exc:
        cli.main(["release", "--help"])
    assert exc.value.code == 0
    help_out = capsys.readouterr().out
    assert ">= 0" in help_out and "DEC-98" in help_out

    t3 = tmp_path / "r26.11.3.tar"
    h3 = _make_backup_tar(root, "r26.11.3", t3)
    cp3 = ["--copy", _copy_arg(h3, "r26.11.3.tar")]

    # Direct API & CLI refusal on keep_latest < 0
    with pytest.raises(ValueError, match=r"--keep-latest must be >= 0, got -1"):
        catalog.retire_release(root, "r26.11.1", tars=[(t3, h3)], copies=[("tower:/x", h3)], keep_latest=-1)
    assert cli.main([
        "release", "retire", "--root", str(root), "--release", "r26.11.1",
        "--keep-latest", "-1", "--tar", f"{t3}={h3}", *cp3,
    ]) == 2
    assert "--keep-latest must be >= 0, got -1" in capsys.readouterr().err

    # Even with --keep-latest 0, `latest` and signed `rS0.1` are refused (exit 2)
    assert cli.main([
        "release", "retire", "--root", str(root), "--release", "latest",
        "--keep-latest", "0", "--tar", f"{t3}={h3}", *cp3,
    ]) == 2
    ts = tmp_path / "rS0.1.tar"
    hs = _make_backup_tar(root, "rS0.1", ts)
    assert cli.main([
        "release", "retire", "--root", str(root), "--release", "rS0.1",
        "--keep-latest", "0", "--tar", f"{ts}={hs}", "--copy", _copy_arg(hs, "rS0.1.tar"),
    ]) == 2
    assert not (root / "archived" / "release=rS0.1.json").exists()
    capsys.readouterr()

    # Default --keep-latest stays 2; --keep-latest 1 still refuses the newest rolling release
    assert cli.main([
        "release", "retire", "--root", str(root), "--release", "r26.11.2",
        "--tar", f"{t3}={h3}", *cp3,
    ]) == 2
    assert cli.main([
        "release", "retire", "--root", str(root), "--release", "r26.11.3",
        "--keep-latest", "1", "--tar", f"{t3}={h3}", *cp3,
    ]) == 2
    capsys.readouterr()

    # R-04 guards still hold under --keep-latest 0 (missing --copy, wrong sha256)
    assert cli.main([
        "release", "retire", "--root", str(root), "--release", "r26.11.3",
        "--keep-latest", "0", "--tar", f"{t3}={h3}",
    ]) == 2
    assert cli.main([
        "release", "retire", "--root", str(root), "--release", "r26.11.3",
        "--keep-latest", "0", "--tar", f"{t3}={'0' * 64}", "--copy", _copy_arg("0" * 64),
    ]) == 2
    assert not (root / "archived" / "release=r26.11.3.json").exists()
    capsys.readouterr()

    # Retire newest rolling release FIRST (`r26.11.3`) with `--keep-latest 0` (catches `[-0:]` bug!),
    # then retire every remaining rolling/old-scheme release.
    for rel in ("r26.11.3", "r26.11.2", "r26.11.1", "rM.2"):
        tp = tmp_path / f"added_{rel}.tar"
        sha = _make_backup_tar(root, rel, tp)
        rc = cli.main([
            "release", "retire", "--root", str(root), "--release", rel,
            "--keep-latest", "0", "--tar", f"{tp}={sha}",
            "--copy", _copy_arg(sha, f"added_{rel}.tar"),
            "--profile", str(prof_path),
        ])
        assert rc == 0, capsys.readouterr().err
        assert catalog.is_archived(root, rel)
        assert not (prof_tmp / "packs" / f"release={rel}").exists()
    capsys.readouterr()

    # Signed rS0.1 remains live and is now latest_release
    assert not catalog.is_archived(root, "rS0.1")
    assert catalog.latest_release(root) == "rS0.1"


def test_a34_all_releases_archived_latest_raises_and_releases_and_verify_succeed(tmp_path, capsys):
    root = tmp_path / "rolling_only"
    _write_minimal_stage(root, "S0")
    hashes: dict[str, str] = {}
    for rel in ("r26.11.1", "r26.11.2", "r26.11.3"):
        man = _write_minimal_release(root, rel)
        hashes[rel] = catalog.manifest_hash(man)

    for rel in ("r26.11.1", "r26.11.2", "r26.11.3"):
        tp = tmp_path / f"{rel}.tar"
        sha = _make_backup_tar(root, rel, tp)
        assert cli.main([
            "release", "retire", "--root", str(root), "--release", rel,
            "--keep-latest", "0", "--tar", f"{tp}={sha}",
            "--copy", _copy_arg(sha, f"{rel}.tar"),
        ]) == 0
    capsys.readouterr()

    with pytest.raises(catalog.NoLatestRelease, match="archived"):
        catalog.latest_release(root)

    assert cli.main(["sql", "SELECT 1", "--root", str(root), "--release", "latest"]) == 2
    assert "archived" in capsys.readouterr().err

    packs = tmp_path / "packs"
    packs.mkdir()
    assert cli.main(["releases", "--root", str(root), "--pack-dir", str(packs)]) == 0
    tsv_lines = capsys.readouterr().out.splitlines()
    header = tsv_lines[0].split("\t")
    rows = {ln.split("\t")[0]: dict(zip(header, ln.split("\t"))) for ln in tsv_lines[1:]}
    assert set(rows) == {"r26.11.1", "r26.11.2", "r26.11.3"}
    for rel in ("r26.11.1", "r26.11.2", "r26.11.3"):
        assert rows[rel]["manifest"] == "archived"
        assert rows[rel]["latest"] == "-"

    assert cli.main(["releases", "--root", str(root), "--pack-dir", str(packs), "--json"]) == 0
    jrows = {r["release"]: r for r in (json.loads(ln) for ln in capsys.readouterr().out.splitlines())}
    for rel in ("r26.11.1", "r26.11.2", "r26.11.3"):
        assert jrows[rel]["archived"] is True
        assert jrows[rel]["latest"] == []

    for rel, expected_hash in hashes.items():
        assert cli.main(["release", "verify", "--root", str(root), "--release", rel]) == 0
        out = capsys.readouterr().out
        assert f"release {rel}: verified (archived: " in out
        assert f"manifest hash {expected_hash}" in out


# --- (b) `train_est.py` `calibrate_earlier` & `before` with retired `--earlier` tar ----------------------------


def _setup_calibrated_root_with_retirable_earlier(tmp_path: Path, earlier: str = "r26.11.3") -> Path:
    """Build a root with S1 and S2, a manifest-valid retirable `earlier` release over S1 (with large
    token_dict payload so the backup tar exceeds 4 MiB after cluster_plan), and realistic hybrid-b1
    cluster_plan + run records with non-trivial calibration factors.
    """
    root = tmp_path / "root"
    ps_spec = TABLES["protein_seq"]
    fp_spec = TABLES["feature_protein"]
    for stage in ("S1", "S2"):
        _write_minimal_stage(root, stage)
        ps_rel = f"l0seq/protein_seq/gene_call_version={GCV}/stage={stage}/protein_prefix=all/part-0.parquet"
        fp_rel = f"l1/feature_protein/gene_call_version={GCV}/stage={stage}/part-0.parquet"
        ps_path = root / ps_rel
        fp_path = root / fp_rel
        io.write_table(
            pa.table(
                {
                    "protein_uid": pa.array([b"\x02" * 16], pa.binary(16)),
                    "protein_digest": pa.array([b"\x04" * 32], pa.binary(32)),
                    "length": pa.array([10], pa.uint32()),
                    "seq": pa.array(["MAAAAAAAAA"], pa.string()),
                },
                schema=ps_spec.schema,
            ),
            ps_spec,
            ps_path,
        )
        io.write_table(
            pa.table(
                {
                    "contig_uid": pa.array([b"\x01" * 16], pa.binary(16)),
                    "feature_uid": pa.array([b"\x03" * 16], pa.binary(16)),
                    "start": pa.array([0], pa.int64()),
                    "end": pa.array([30], pa.int64()),
                    "strand": pa.array([1], pa.int8()),
                    "protein_uid": pa.array([b"\x02" * 16], pa.binary(16)),
                    "genetic_code": pa.array([11], pa.uint8()),
                    "edit_type": pa.array(["none"], pa.string()),
                },
                schema=fp_spec.schema,
            ),
            fp_spec,
            fp_path,
        )
        rdir = root / "runs" / f"stage={stage}"
        rdir.mkdir(parents=True, exist_ok=True)
        (rdir / "genecall.json").write_text(json.dumps({
            "stage": stage, "step": "genecall", "exit_code": 0,
            "outputs": [
                {"path": ps_rel, "bytes": ps_path.stat().st_size},
                {"path": fp_rel, "bytes": fp_path.stat().st_size},
            ],
        }))

    # Write minimal release tables for `earlier`, then replace token_dict with ~4 MiB incompressible rows
    # before building the manifest so `added_<earlier>.tar` has >4 MiB of trailing data after cluster_plan.
    _write_minimal_release(root, earlier, stages=["S1"], with_plan=False)
    td_spec = TABLES["token_dict"]
    td_path = root / td_spec.location / f"release={earlier}" / "part-0.parquet"
    td_path.unlink()
    n_rows = 8_192
    keys = [hashlib.sha256(f"tok-{i}".encode()).hexdigest() * 8 for i in range(n_rows)]  # 512 B incompressible each (~4 MiB)
    io.write_table(
        pa.table(
            {
                "token_id": pa.array(list(range(1, n_rows + 1)), pa.uint64()),
                "level": pa.array(["nr90"] * n_rows, pa.string()),
                "source": pa.array(["mmseqs2"] * n_rows, pa.string()),
                "key": pa.array(keys, pa.string()),
                "n_slots": pa.array([1] * n_rows, pa.uint64()),
            },
            schema=td_spec.schema,
        ),
        td_spec,
        root / td_spec.location / f"release={earlier}" / "part-0.parquet",
    )

    pdir = root / "l2" / "cluster_plan" / f"release={earlier}"
    rdir = root / "runs" / f"stage={earlier}"
    pdir.mkdir(parents=True, exist_ok=True)
    rdir.mkdir(parents=True, exist_ok=True)
    (pdir / "cluster.plan.json").write_text(json.dumps({
        "format": 2, "method": "hybrid-b1", "release": earlier, "stages": ["S1"], "proteins": 50_000_000,
        "cut": {"part_cpu_min": 240.0, "one_process_cpu_min_max": 20000.0},
    }, sort_keys=True) + "\n")

    # Include split calls active in hybrid-b1, deliberately giving nr50.16.align a +32% factor (> 15% deadband)
    split_calls = [
        ("cluster.nr90.07.align", 2, 1_500_000_000, 38_000_000, 0.0, 360.0, 390.0, 1.1),
        ("cluster.nr50.07.align", 2, 800_000_000, 20_000_000, 0.0, 310.0, 305.0, 1.0),
        ("cluster.nr50.15.prefilter", 6, 4_500_000_000, 18_000_000, 0.8, 900.0, 1180.0, 95.0),
        ("cluster.nr50.16.align", 4, 4_200_000_000, 18_000_000, 0.0, 720.0, 990.0, 0.9),
        ("cluster.nr50.members", 2, 500_000_000, 10_000_000, 0.0, 380.0, 400.0, 0.5),
    ]
    for call, k, units, keys_n, oh, est_total, meas_total, cut_meas in split_calls:
        parts = [
            {"first": i, "last": i, "keys": keys_n // k, "units": units // k, "cpu_min": round(est_total / k, 4)}
            for i in range(k)
        ]
        (pdir / f"{call}.cut.json").write_text(json.dumps({
            "format": 1, "release": earlier, "step": f"{call}.cut",
            "cpu_min": est_total, "overhead_cpu_min": oh, "parts": parts,
        }, sort_keys=True) + "\n")
        for i in range(k):
            sname = f"{call}.part-{i:05d}" if k > 1 else call
            part_m = (meas_total / k) * (1.05 if i == 0 else 0.95 if i == k - 1 else 1.0)
            (rdir / f"{sname}.json").write_text(json.dumps({
                "stage": earlier, "step": sname, "cpu_min": round(part_m, 3),
                "peak_rss_bytes": 32_000_000_000,
            }))
        (rdir / f"{call}.cut.json").write_text(json.dumps({
            "stage": earlier, "step": f"{call}.cut", "cpu_min": cut_meas,
        }))

    for step, cpu in (
        ("cluster.plan", 42.0),
        ("cluster.nr90.00.kmermatcher", 55.0),
        ("cluster.nr50.00.kmermatcher", 38.0),
        ("cluster.finish.nr90", 72.0),
        ("cluster.finish.nr50", 68.0),
        ("cluster", 6.5),
        ("tokens", 28.0),
        ("postings", 44.0),
        ("dim", 9.0),
        ("manifest", 2.0),
        ("catalog", 3.5),
    ):
        (rdir / f"{step}.json").write_text(json.dumps({
            "stage": earlier, "step": step, "cpu_min": cpu, "argv": ["--threads", "18"],
        }))

    # Rebuild manifest + catalog after updating token_dict
    catalog.manifest_path(root, earlier).unlink()
    catalog.catalog_path(root, earlier).unlink()
    man = catalog.build_manifest(root, earlier, ["S1"])
    catalog.write_manifest(man)
    catalog.generate_catalog(man)
    return root


def _make_ordered_backup_tar(root: Path, release: str, tar_path: Path, *, dot_slash: bool = True) -> str:
    """Write a tar with non-plan JSONs first, `l2/cluster_plan/release=<R>/*.json` next, and the multi-MiB
    `l3/token_dict/...` Parquet payload last so early-stop tar streaming is directly measurable.
    """
    prefix = "./" if dot_slash else ""
    man = catalog.read_manifest(catalog.manifest_path(root, release))
    pdir = root / "l2" / "cluster_plan" / f"release={release}"
    plan_paths = sorted(p.relative_to(root).as_posix() for p in pdir.glob("*.json"))
    rel_files = sorted(f["path"] for f in man["files"] if f["partitions"].get("release") == release)
    early_files = [p for p in rel_files if not p.startswith("l3/")]
    late_files = [p for p in rel_files if p.startswith("l3/")]

    with tarfile.open(tar_path, "w") as tf:
        # Non-plan JSON before cluster_plan (must NOT confuse calibrate_earlier)
        tf.add(catalog.manifest_path(root, release), arcname=f"{prefix}manifests/release={release}.json")
        tf.add(root / "runs" / f"stage={release}" / "tokens.json", arcname=f"{prefix}runs/stage={release}/tokens.json")
        for rel_p in early_files + plan_paths + late_files:
            tf.add(root / rel_p, arcname=f"{prefix}{rel_p}")
        # Trailing 6 MiB unretired catalog/run payload after cluster_plan to prove early-stop tar scanning
        tail = b"0" * (6 * (1 << 20))
        tinfo = tarfile.TarInfo(f"{prefix}runs/stage={release}/trailing_large.bin")
        tinfo.size = len(tail)
        tf.addfile(tinfo, pyio.BytesIO(tail))
    return _sha256(tar_path)


def _run_train_est_before(
    te,
    tmp_path: Path,
    monkeypatch,
    capsys,
    *,
    root: Path,
    earlier: str = "r26.11.3",
    release: str = "r26.11.4",
) -> dict:
    monkeypatch.setenv("PATH", "/usr/bin:/bin")
    monkeypatch.setattr(provenance, "tool_versions", lambda *names: {n: "stub" for n in names})
    import duckdb

    counts = iter([100_000_000, 50_000_000])

    class _FakeCon:
        def execute(self, _sql):
            val = next(counts)
            return type("_Res", (), {"fetchone": lambda self: (val,)})()

        def close(self):
            pass

    monkeypatch.setattr(duckdb, "connect", lambda *a, **kw: _FakeCon())
    argv = [
        "before",
        "--root", str(root),
        "--release", release,
        "--stages", "S1,S2",
        "--earlier", earlier,
        "--profile", str(PROFILE),
        "--cluster-method", "hybrid-b1",
        "--jobs", "2",
        "--cpus", "18",
        "--tmp", str(tmp_path / "est_tmp"),
        "--duck-threads", "1",
    ]
    assert te.main(argv) == 0
    return json.loads(capsys.readouterr().out)


def test_a34_train_est_calibrates_byte_identically_from_retired_tar_stops_early_and_degrades_cleanly(
    tmp_path, monkeypatch, capsys
):
    te = _load_train_est()
    earlier = "r26.11.3"
    root = _setup_calibrated_root_with_retirable_earlier(tmp_path, earlier=earlier)

    # 1. Baseline while `r26.11.3` is live on disk
    calib_live = te.calibrate_earlier(root, earlier)
    doc_live = _run_train_est_before(te, tmp_path, monkeypatch, capsys, root=root, earlier=earlier)
    assert len(calib_live["calls"]) == 5
    assert calib_live["proteins"] == 50_000_000
    assert doc_live["projection"]["label"] == "derived: scaled from earlier release"
    assert any(v is not None and v != 1.0 for v in doc_live["projection"]["factors"].values())

    # 2. Retire `r26.11.3` with `--keep-latest 0` into a backup tar > 4 MiB (with `./` member names)
    backup_dir = tmp_path / "root_backups"
    backup_dir.mkdir()
    tar_path = backup_dir / f"added_{earlier}.tar"
    tar_sha = _make_ordered_backup_tar(root, earlier, tar_path, dot_slash=True)
    tar_size = tar_path.stat().st_size
    assert tar_size > 4 * (1 << 20), tar_size

    assert cli.main([
        "release", "retire", "--root", str(root), "--release", earlier,
        "--keep-latest", "0", "--tar", f"{tar_path}={tar_sha}",
        "--copy", _copy_arg(tar_sha, tar_path.name),
    ]) == 0
    capsys.readouterr()
    assert not (root / "l2" / "cluster_plan" / f"release={earlier}").exists()
    assert (root / "archived" / f"release={earlier}.json").is_file()

    # 3. Spy on bytes read from `tar_path` during `calibrate_earlier` to prove early-stop right after cluster_plan
    bytes_read = 0
    real_open = builtins.open

    class _CountingReader:
        def __init__(self, raw):
            self._raw = raw

        def read(self, *a):
            nonlocal bytes_read
            chunk = self._raw.read(*a)
            bytes_read += len(chunk)
            return chunk

        def readinto(self, b):
            nonlocal bytes_read
            n = self._raw.readinto(b)
            if n:
                bytes_read += n
            return n

        def __getattr__(self, attr):
            return getattr(self._raw, attr)

        def __enter__(self):
            self._raw.__enter__()
            return self

        def __exit__(self, *exc):
            return self._raw.__exit__(*exc)

    def _spy_open(file, mode="r", *a, **kw):
        fh = real_open(file, mode, *a, **kw)
        if isinstance(file, (str, os.PathLike)) and os.fspath(file) == str(tar_path) and "b" in mode:
            return _CountingReader(fh)
        return fh

    monkeypatch.setattr(builtins, "open", _spy_open)
    monkeypatch.setattr(pyio, "open", _spy_open)
    calib_retired = te.calibrate_earlier(root, earlier)
    monkeypatch.setattr(builtins, "open", real_open)
    monkeypatch.setattr(pyio, "open", real_open)

    # Byte-identical calibrate_earlier output AND stopped far before the 4 MiB trailing l3/ member
    assert json.dumps(calib_retired, sort_keys=True) == json.dumps(calib_live, sort_keys=True)
    assert 0 < bytes_read < 512 * 1024, (bytes_read, tar_size)

    # Byte-identical `before` projection (`calls`, `steps`, `factors`, `cluster_cpu_min`)
    doc_retired = _run_train_est_before(te, tmp_path, monkeypatch, capsys, root=root, earlier=earlier)
    assert json.dumps(doc_retired["projection"], sort_keys=True) == json.dumps(doc_live["projection"], sort_keys=True)

    # 4. Graceful degradation when tar is unreachable (missing) or corrupt
    saved_tar = tmp_path / "saved.tar"
    tar_path.rename(saved_tar)
    calib_missing = te.calibrate_earlier(root, earlier)
    assert calib_missing["calls"] == []
    assert len(calib_missing["others"]) >= 10
    doc_missing = _run_train_est_before(te, tmp_path, monkeypatch, capsys, root=root, earlier=earlier)
    assert doc_missing["projection"]["calls"] == []
    assert doc_missing["projection"]["label"] == "estimate: uncalibrated cut estimates"

    tar_path.write_bytes(b"not-a-valid-tar-stream")
    calib_corrupt = te.calibrate_earlier(root, earlier)
    assert calib_corrupt["calls"] == []
    doc_corrupt = _run_train_est_before(te, tmp_path, monkeypatch, capsys, root=root, earlier=earlier)
    assert doc_corrupt["projection"]["calls"] == []
    assert doc_corrupt["projection"]["label"] == "estimate: uncalibrated cut estimates"


# --- (c) `release_train.sh`: `BACKUP_DIR` ro-bind, pre-pack scratch prune, and pack hardlink drop -------------


def _make_a34_train_world(tmp_path: Path, *, real_root_matches: bool):
    pod = tmp_path / "if2453"
    fake = tmp_path / "fakebin"
    bin_dir = tmp_path / "bin"
    tree = tmp_path / "tree"
    root = pod / "r10" / "root"
    work = pod / "c46" / "train"
    host_tmp = pod / "bio-box"
    backup_dir = tmp_path / "stor_backups"
    capture = tmp_path / "capture.log"
    for d in (fake, bin_dir, tree / "scripts", tree / "profiles", root / "manifests", host_tmp, backup_dir):
        d.mkdir(parents=True, exist_ok=True)
    (root / "manifests" / "release=r26.11.3.json").write_text("{}\n")

    plan = {
        "release": "r26.11.4",
        "stages": ["S1", "P1"],
        "new_stages": ["P1"],
        "latest_release": "r26.11.3",
        "nothing_new": False,
        "earlier_manifest_releases": ["r26.11.3"],
        "cluster_method": "hybrid-b1",
        "last_stage": {
            "stage": "P1", "depth": "called", "genomes": "g.json", "objects": "o.json", "crispr": False,
        },
    }
    plan_file = tmp_path / "plan.json"
    plan_file.write_text(json.dumps(plan))

    prof = tree / "profiles" / "wilkcomp02.yaml"
    prof.write_text(
        f"max_threads_day: 40\nmax_threads_night: 80\nmem_scope: 750G\n"
        f"tmp: {host_tmp}\nday_start_hour: 8\nday_end_hour: 20\n"
    )

    stubs = {
        "systemd-run": (
            '#!/bin/sh\nwhile [ $# -gt 0 ]; do\n'
            '  case "$1" in --user|--scope|--quiet|--collect|--unit=*) shift ;; -p) shift 2 ;; *) break ;; esac\n'
            'done\nexec "$@"\n'
        ),
        "nice": '#!/bin/sh\n[ "$1" = -n ] && shift 2\nexec "$@"\n',
        "sleep": "#!/bin/sh\nexit 0\n",
        "systemctl": (
            '#!/bin/sh\ncase "$*" in\n  *is-active*) exit 3 ;;\n'
            '  *show*-p*ActiveState*) echo inactive; exit 0 ;;\nesac\nexit 0\n'
        ),
        "singularity": (
            '#!/bin/sh\n'
            'echo "singularity $*" >> "$CAPTURE_LOG"\n'
            'case "$*" in\n'
            '  *" release verify "*) echo "release R: verified, manifest hash abc123"; exit 0 ;;\n'
            '  *"cli releases "*) echo "r26.11.4 listed"; exit 0 ;;\n'
            '  *train_plan.py*--json*) cat "$FAKE_PLAN"; exit 0 ;;\n'
            '  *train_plan.py*) echo "Action: cut"; exit 0 ;;\n'
            '  *train_est.py*before*)\n'
            '    mkdir -p "$WORK/tmp/est"\n'
            '    echo "est-duck-tmp" > "$WORK/tmp/est/duck.tmp"\n'
            '    echo "{}"; exit 0 ;;\n'
            '  *" pack verify "*) echo "pack verified"; exit 0 ;;\n'
            'esac\necho "RESULT: fake"\nexit 0\n'
        ),
        "python3": (
            '#!/bin/sh\ncase "${2:-}" in -c|-) exec "$REAL_PYTHON" "$@" ;; esac\n'
            'case "$*" in\n  *train_check.py*)\n'
            '    out=""; prev=""\n    for a in "$@"; do [ "$prev" = "--out" ] && out=$a; prev=$a; done\n'
            '    mkdir -p "$out"\n'
            '    printf "path\\tbytes\\tsha256\\nx\\t1\\tab\\n" > "$out/root_added.tsv"\n'
            '    echo "# announcement" > "$out/announcement.md"\n    echo "check ok" ;;\n'
            '  *) echo "{}" ;;\nesac\nexit 0\n'
        ),
    }
    for name, body in stubs.items():
        p = fake / name
        p.write_text(body)
        p.chmod(0o755)

    (tree / "scripts" / "pod_run.sh").write_text(
        '#!/bin/sh\nlog=""; unit=""; prof=""\n'
        'while [ $# -gt 0 ]; do\n  case "$1" in\n'
        '    --log) log=$2; shift 2 ;;\n    --profile) prof=$2; shift 2 ;;\n    --*) shift 2 ;;\n'
        '    *) unit=$1; shift; break ;;\n  esac\ndone\n'
        'rel=""; prev=""\nfor a in "$@"; do [ "$prev" = "--release" ] && rel=$a; prev=$a; done\n'
        'mkdir -p "$(dirname "$log")"\n'
        'if [ "$1" = "build-stage" ]; then\n'
        '  mkdir -p "$WORK/tmp/scratch" "$WORK/tmp/staging"\n'
        '  echo "mmseqs-tmp" > "$WORK/tmp/scratch/mmseqs.tmp"\n'
        '  echo "stage-tmp" > "$WORK/tmp/staging/out.tmp"\n'
        '  echo "build-stage: stage P1 and release $rel: all 9 steps done" >> "$log"\n'
        'elif [ "$1" = "pack" ] && [ "${2:-}" = "build" ]; then\n'
        '  if [ ! -e "$WORK/tmp/scratch" ] && [ ! -e "$WORK/tmp/staging" ] && [ ! -e "$WORK/tmp/est" ]; then\n'
        '    echo "pre_pack_tmp_pruned=yes" >> "$CAPTURE_LOG"\n'
        '  else\n'
        '    echo "pre_pack_tmp_pruned=no" >> "$CAPTURE_LOG"\n'
        '  fi\n'
        '  mkdir -p "$WORK/tmp/scratch"\n'
        '  echo "pack-scratch" > "$WORK/tmp/scratch/pack.tmp"\n'
        f'  pdir="$WORK/tmp/packs/release=$rel/{PACK_ID}"\n'
        '  mkdir -p "$pdir"\n'
        f'  printf \'{{"pack_id": "{PACK_ID}"}}\\n\' > "$pdir/pack_manifest.json"\n'
        '  printf \'{"ok": true}\\n\' > "$pdir/pack_verified.json"\n'
        '  printf \'pack-payload-bytes\\n\' > "$pdir/data.bin"\n'
        f'  echo "pack {PACK_ID} built" >> "$log"\n'
        'fi\n'
        'echo "pod_run: $unit exited 0" >> "$log"\n'
        'exit 0\n'
    )
    (tree / "scripts" / "release_examples.sh").write_text(
        '#!/bin/sh\necho "release_examples rel=$1 PROFILE=$PROFILE" >> "$CAPTURE_LOG"\nexit 0\n'
    )

    drv = bin_dir / "release_train.sh"
    drv.write_text(RELEASE_TRAIN.read_text().replace("/tmp/if2453", str(pod)))
    for other in POD_DIR.iterdir():
        link = bin_dir / other.name
        if other.name != "release_train.sh" and not link.exists():
            link.symlink_to(other)
    capture.write_text("")

    env = {
        **{k: v for k, v in os.environ.items() if k not in ("CLUSTER_METHOD", "BIOBOX_TRAIN_NOW", "BACKUP_DIR")},
        "PATH": f"{fake}:{os.environ['PATH']}",
        "CAPTURE_LOG": str(capture),
        "FAKE_PLAN": str(plan_file),
        "REAL_PYTHON": sys.executable,
        "TREE": str(tree),
        "ROOT": str(root),
        "WORK": str(work),
        "REAL_ROOT": str(root if real_root_matches else tmp_path / "other_real_root"),
        "BACKUP_DIR": str(backup_dir),
        "START_MIN_GB": "0",
        "TMP_MIN_GB": "0",
        "PACK_PARTS": "2",
        "PACK_JOBS": "2",
        "PACK_MEM": "8G",
        "EX_THREADS": "2",
        "EX_MEM": "8G",
    }
    return drv, capture, work, host_tmp, prof, backup_dir, env


def test_a34_release_train_binds_backup_dir_prunes_pre_pack_scratch_and_drops_pack_hardlink(tmp_path):
    src = RELEASE_TRAIN.read_text()
    assert "BACKUP_DIR=${BACKUP_DIR:-/stor/work/Wilke/if2453/all-the-data/root_backups}" in src

    # Case 1: ROOT == REAL_ROOT -> promotes pack, passes REALPROF to examples, drops $WORK/tmp/packs hardlink (nlink == 1)
    drv, capture, work, host_tmp, prof, backup_dir, env = _make_a34_train_world(
        tmp_path / "real", real_root_matches=True
    )
    got = subprocess.run(["bash", str(drv), "run", "--no-live-cpu"], env=env, capture_output=True, text=True, timeout=60)
    assert got.returncode == 0, got.stdout + got.stderr

    lines = capture.read_text().splitlines()
    est_lines = [ln for ln in lines if "train_est.py before" in ln]
    assert est_lines and f"--bind {backup_dir}:{backup_dir}:ro" in est_lines[0], est_lines
    assert "pre_pack_tmp_pruned=yes" in lines, lines
    assert f"release_examples rel=r26.11.4 PROFILE={prof}" in lines, lines

    dst_data = host_tmp / "packs" / "release=r26.11.4" / PACK_ID / "data.bin"
    assert dst_data.is_file()
    assert dst_data.stat().st_nlink == 1
    assert not (work / "tmp" / "packs" / "release=r26.11.4").exists()
    assert not (work / "tmp" / "scratch").exists()
    assert not (work / "tmp" / "staging").exists()
    assert not (work / "tmp" / "est").exists()

    # Case 2: ROOT != REAL_ROOT (rehearse) -> still prunes scratch/staging/est before pack build, keeps $WORK/tmp/packs intact
    drv2, capture2, work2, host_tmp2, _, _, env2 = _make_a34_train_world(
        tmp_path / "rehearse", real_root_matches=False
    )
    got2 = subprocess.run(["bash", str(drv2), "run", "--no-live-cpu"], env=env2, capture_output=True, text=True, timeout=60)
    assert got2.returncode == 0, got2.stdout + got2.stderr
    lines2 = capture2.read_text().splitlines()
    assert "pre_pack_tmp_pruned=yes" in lines2, lines2
    assert not (host_tmp2 / "packs" / "release=r26.11.4").exists()
    work_data = work2 / "tmp" / "packs" / "release=r26.11.4" / PACK_ID / "data.bin"
    assert work_data.is_file()
    assert work_data.stat().st_nlink == 1
