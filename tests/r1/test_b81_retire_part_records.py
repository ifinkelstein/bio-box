"""Ring R1, card B-81: `release retire` removes the postings and tokens part records, and part scratch sits in
`release=` directories (AGENTS §3.4).

The oracle for "a record is gone" is the file system (`Path.rglob`), written here independently of `catalog`; the
tar is written with `tarfile` from the same walk. The resume test uses the part driver of B-79a's tests and compares
with the one-process build's files.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import sys
import tarfile
from pathlib import Path

import pytest

from biobox import catalog, cli
from biobox import stage as bs
from biobox.l3 import postings, tokens

sys.path.insert(0, str(Path(__file__).parent))
sys.path.insert(0, str(Path(__file__).parent.parent / "r2"))
from test_c54_release_retire import _write_minimal_release, _write_minimal_stage  # noqa: E402
from test_b79a_postings_parts import (  # noqa: E402,F401
    REL, TV, _copy_inputs, _Driver, _postings_files, micro_root,
)

pytestmark = [pytest.mark.covers("C-54", "R-04", "LY-10")]

PLANS = ("l2/cluster_plan", "l3/postings_plan", "l3/tokens_plan")
OLD, NEW = "r26.11.1", "r26.11.2"
TVS = "t-0123456789ab"


def _plan(root: Path, release: str) -> list[str]:
    out = []
    for d in PLANS:
        base = root / d / f"release={release}"
        out += [p.relative_to(root).as_posix() for p in sorted(base.rglob("*.json"))]
    return out


def _add_part_records(root: Path, release: str) -> None:
    for name, rec in (("postings_plan", "plan"), ("postings_plan", "explode-00000"), ("tokens_plan", "plan"),
                      ("tokens_plan", "route-00000")):
        d = root / "l3" / name / f"release={release}" / f"tape_version={TVS}"
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{rec}.json").write_text(json.dumps({"release": release, "record": rec}) + "\n")


def _tar(tar_path: Path, root: Path, release: str) -> str:
    man = catalog.read_manifest(catalog.manifest_path(root, release))
    with tarfile.open(tar_path, "w") as tf:
        for f in man["files"]:
            if f["partitions"].get("release") == release:
                tf.add(root / f["path"], arcname=f["path"])
        for p in _plan(root, release):
            tf.add(root / p, arcname=p)
    return hashlib.sha256(tar_path.read_bytes()).hexdigest()


def test_retire_removes_postings_and_tokens_records_and_keeps_other_releases(tmp_path):
    root = tmp_path / "root"
    _write_minimal_stage(root, "S0")
    for rel in (OLD, NEW, "r26.11.3", "r26.11.4"):
        _write_minimal_release(root, rel)
    _add_part_records(root, OLD)
    _add_part_records(root, NEW)
    before_old = _plan(root, OLD)
    keep = {p: (root / p).read_bytes() for p in _plan(root, NEW)}
    assert any("postings_plan" in p for p in before_old) and any("tokens_plan" in p for p in before_old)
    tar = tmp_path / "old.tar"
    sha = _tar(tar, root, OLD)
    code = cli.main(["release", "retire", "--root", str(root), "--release", OLD, "--tar", f"{tar}={sha}",
                     "--copy", f"tower:/mnt/user/research-bulk/bio-box/root_backups/old.tar={sha}"])
    assert code == 0
    assert _plan(root, OLD) == []
    for d in PLANS:
        assert not (root / d / f"release={OLD}").exists()  # the empty release= directories go too
    assert {p: (root / p).read_bytes() for p in _plan(root, NEW)} == keep
    rec = json.loads((root / "archived" / f"release={OLD}.json").read_text())
    assert sorted(i["path"] for i in rec["removed_plan_files"]) == sorted(before_old)
    # a second run is the idempotent path and still passes the archive's own validation
    assert cli.main(["release", "retire", "--root", str(root), "--release", OLD, "--tar", f"{tar}={sha}",
                     "--copy", f"tower:/mnt/user/research-bulk/bio-box/root_backups/old.tar={sha}"]) == 0


def test_a_record_not_in_the_tar_refuses_the_retire(tmp_path):
    root = tmp_path / "root"
    _write_minimal_stage(root, "S0")
    for rel in (OLD, NEW, "r26.11.3", "r26.11.4"):
        _write_minimal_release(root, rel)
    _add_part_records(root, OLD)
    tar = tmp_path / "old.tar"
    man = catalog.read_manifest(catalog.manifest_path(root, OLD))
    with tarfile.open(tar, "w") as tf:  # the cluster plan, but not the postings or tokens records
        for f in man["files"]:
            if f["partitions"].get("release") == OLD:
                tf.add(root / f["path"], arcname=f["path"])
        for p in _plan(root, OLD):
            if p.startswith("l2/"):
                tf.add(root / p, arcname=p)
    sha = hashlib.sha256(tar.read_bytes()).hexdigest()
    before = _plan(root, OLD)
    with pytest.raises(ValueError):
        catalog.retire_release(root, OLD, tars=[(str(tar), sha)],
                               copies=[("tower:/x/old.tar", sha)])
    assert _plan(root, OLD) == before


def test_work_dirs_carry_release_and_tape_version(tmp_path):
    root = tmp_path / "root"
    key = hashlib.sha256(str(root.resolve()).encode()).hexdigest()[:12]
    assert postings.work_dir(tmp_path, root, OLD, TVS) == (
        tmp_path / "biobox-postings" / f"release={OLD}" / f"tape_version={TVS}" / key)
    assert tokens.work_dir(tmp_path, root, OLD, TVS) == (
        tmp_path / "biobox-tokens" / f"release={OLD}" / f"tape_version={TVS}" / key)


def test_resume_across_the_rename_ignores_old_runs_and_rebuilds_lost_parts(micro_root, tmp_path):
    src, ref, _ = micro_root
    d = _Driver(tmp_path / "a", _copy_inputs(src, tmp_path / "a" / "root"))
    scratch = bs.scratch_of(d.prof, d.b)
    # runs left by a build before the rename, in `<release>.<tv>.<key>`: never read
    key = postings.work_dir(scratch, d.root, REL, TV).name
    stale = scratch / "biobox-postings" / f"{REL}.{TV}.{key}" / "explode-00000"
    stale.mkdir(parents=True)
    (stale / "runs.parquet").write_bytes(b"not a parquet file")
    d.fail = {"postings.family-00001"}
    assert d() == 1
    work = postings.work_dir(scratch, d.root, REL, TV)
    assert f"release={REL}" in work.parts and f"tape_version={TV}" in work.parts
    shutil.rmtree(work / "explode-00000")  # lost since: made again to its record
    d.hooks.clear()
    assert d() is None
    assert [h for h in d.hooks if h.endswith(".redo")] == ["after:postings.explode-00000.redo"]
    assert _postings_files(d.root) == _postings_files(ref)
    assert (stale / "runs.parquet").read_bytes() == b"not a parquet file"
