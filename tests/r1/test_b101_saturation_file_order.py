"""Card B-101: the saturation script reads a table's files in sort-key order, not manifest path order.

`r26.12.1`'s `member_cluster` was 28 files, listed in the manifest in path-string order (`part-0, part-1, part-10,
...`); `measure_release` read their row groups in that order as one stream sorted by `member_uid` and stopped with
`UIDs missing from sorted target`. Here a fixture release has every table the script streams (`member_cluster`,
`contig_dim`, `tape_tokens`, and each stage's `protein_occurrence` and `contig_tapes`) cut into 12 parts named
`part-0` ... `part-11`, listed in path-string order. The oracle is the same rows in one file per table (and the A-33
brute-force oracle). Files whose sort-key ranges overlap are refused, naming the table and the files.

Fixture helpers are reused from `test_a33_release_saturation.py` (loaded, not changed).
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import random
import sys
from pathlib import Path

import pyarrow.parquet as pq
import pytest

from biobox.l3.tokens import token_id

pytestmark = pytest.mark.covers("B-101", "A-33")  # ring R1 (by directory)

REPO = Path(__file__).resolve().parents[2]
SAT_SCRIPT = REPO / "scripts" / "stress" / "build_stage_pod" / "release_saturation.py"
A33_TEST = Path(__file__).resolve().parent / "test_a33_release_saturation.py"

REL = "r26.12.1"
N_PARTS = 12
RG_ROWS = 4  # small row groups: some straddle member_cluster's nr50/nr90 boundary
STREAMED = ("member_cluster", "contig_dim", "tape_tokens", "protein_occurrence", "contig_tapes")


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


A33 = _load("b101_a33_fixture_helpers", A33_TEST)


def _world() -> tuple[list[dict], dict[bytes, bytes], dict[bytes, int]]:
    """Three stages of 16 contigs; 67 proteins (member_cluster 134 rows, so its nr50/nr90 boundary falls inside a
    part); the least protein uid three times on each stage's first contig (so a protein_occurrence cut can fall
    between rows of one protein)."""
    rng = random.Random(20261212)
    p0 = A33._uid_shared_prefix(1)
    proteins = [p0] + [A33._uid(f"b101_pr_{i}") for i in range(66)]
    cluster_uids = [A33._uid(f"b101_cl_{i}") for i in range(25)]
    clusters = {pu: cluster_uids[rng.randrange(len(cluster_uids))] for pu in proteins}
    tok_map = {cid: token_id("nr50", 0, idx) for idx, cid in enumerate(sorted(set(clusters.values())))}
    genomes = [A33._uid(f"b101_gn_{g}") for g in range(20)]
    stages = []
    for s_idx in range(3):
        contigs = []
        for c_idx in range(16):
            circ = rng.random() < 0.3
            clen = 20_000
            slots = []
            for sl in range(3 if c_idx == 0 else rng.randint(1, 7)):
                start = sl * 2000 + (0 if (not circ and sl == 0 and rng.random() < 0.35) else 100)
                end = start + 900
                strand = 1 if rng.random() < 0.5 else -1
                if c_idx > 0 and rng.random() < 0.15:
                    slots.append({"kind": "ncrna", "start": start, "end": end, "strand": strand})
                    continue
                slots.append({
                    "kind": "cds",
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "protein_uid": p0 if c_idx == 0 else proteins[rng.randrange(len(proteins))],
                    "dist_to_contig_end_bp": clen if circ else (0 if start == 0 else min(start, clen - end)),
                })
            contigs.append({
                "contig_uid": A33._uid(f"b101_cu_{s_idx}_{c_idx}"),
                "genome_uid": genomes[rng.randrange(len(genomes))],
                "contig_len": clen,
                "is_circular": circ,
                "slots": slots,
            })
        stages.append({"stage": f"S{s_idx}", "contigs": contigs})
    return stages, clusters, tok_map


def _write_parts(root: Path, entry: dict, pieces: list) -> list[dict]:
    """Replace `entry`'s one file by `pieces` (tables), written as `part-<k>.parquet` beside it."""
    src = root / entry["path"]
    src.unlink()
    out = []
    for k, piece in enumerate(pieces):
        rel = f"{Path(entry['path']).parent.as_posix()}/part-{k}.parquet"
        path = root / rel
        pq.write_table(piece, path, compression="zstd", write_statistics=True, row_group_size=RG_ROWS)
        raw = path.read_bytes()
        out.append({
            "path": rel,
            "table": entry["table"],
            "partitions": dict(entry["partitions"]),
            "bytes": len(raw),
            "rows": piece.num_rows,
            "row_groups": pq.ParquetFile(path).metadata.num_row_groups,
            "sha256": hashlib.sha256(raw).hexdigest(),
        })
    return out


def _split_in_order(root: Path, entry: dict) -> list[dict]:
    """Cut `entry`'s sorted rows into `N_PARTS` consecutive parts. protein_occurrence's first cut is at row 2, inside
    the least protein's rows; member_cluster's part-5 is one row group of 4 rows, 2 nr50 and 2 nr90 (its key's
    leading column differs inside the row group)."""
    tbl = pq.ParquetFile(root / entry["path"]).read()
    n = tbl.num_rows
    assert n >= N_PARTS + 2, (entry["path"], n)
    bounds = [(k * n) // N_PARTS for k in range(N_PARTS + 1)]
    if entry["table"] == "protein_occurrence":
        assert bounds[2] > 2
        bounds[1] = 2
    if entry["table"] == "member_cluster":
        half = n // 2  # one nr50 and one nr90 row per protein
        assert bounds[4] < half - 2 and bounds[7] > half + 2
        bounds[5], bounds[6] = half - 2, half + 2
    return _write_parts(root, entry, [tbl.slice(bounds[k], bounds[k + 1] - bounds[k]) for k in range(N_PARTS)])


def _split_interleaved(root: Path, entry: dict) -> list[dict]:
    """Two parts, each sorted, of the even and the odd rows: their key ranges overlap."""
    tbl = pq.ParquetFile(root / entry["path"]).read()
    idx = list(range(tbl.num_rows))
    return _write_parts(root, entry, [tbl.take(idx[0::2]), tbl.take(idx[1::2])])


def _rewrite_manifest(root: Path, split) -> dict:
    mpath = root / "manifests" / f"release={REL}.json"
    man = json.loads(mpath.read_text(encoding="utf-8"))
    files = []
    for e in man["files"]:
        files.extend(split(root, e) or [e])
    # the manifest lists files in path-string order, as r26.12.1's did: part-0, part-1, part-10, part-11, part-2, ...
    man["files"] = sorted(files, key=lambda e: e["path"])
    mpath.write_text(json.dumps(man, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    return man


def _build(root: Path, world) -> None:
    stages, clusters, tok_map = world
    A33._build_synthetic_release(root, REL, stages, clusters, token_map=tok_map)


@pytest.mark.parametrize(("threads", "buckets"), [(1, 1), (4, 8)])
def test_b101_twelve_parts_listed_in_path_order_give_the_one_file_results(tmp_path, threads, buckets):
    rs = A33._load_module("release_saturation", SAT_SCRIPT)
    world = _world()
    one, parts = tmp_path / "one", tmp_path / "parts"
    _build(one, world)
    _build(parts, world)
    man = _rewrite_manifest(parts, lambda root, e: _split_in_order(root, e) if e["table"] in STREAMED else None)

    # the fixture is what the card describes: 12 parts per streamed table, listed in path-string order
    for tbl in STREAMED:
        names = [Path(e["path"]).name for e in man["files"]
                 if e["table"] == tbl and e["partitions"].get("stage", "S1") == "S1"]
        assert len(names) == N_PARTS, tbl
        assert names[:4] == ["part-0.parquet", "part-1.parquet", "part-10.parquet", "part-11.parquet"], tbl
    po = [e for e in man["files"] if e["table"] == "protein_occurrence" and e["partitions"]["stage"] == "S0"]
    last_of_first = pq.read_table(parts / po[0]["path"], columns=["protein_uid"]).column(0)[-1].as_py()
    first_of_second = pq.read_table(parts / po[1]["path"], columns=["protein_uid"]).column(0)[0].as_py()
    assert last_of_first == first_of_second  # a protein's rows run across two files
    mc5 = parts / f"l2/member_cluster/release={REL}/part-5.parquet"
    assert pq.ParquetFile(mc5).metadata.num_row_groups == 1
    assert pq.read_table(mc5, columns=["level"]).column(0).to_pylist() == ["nr50", "nr50", "nr90", "nr90"]

    got_one = rs.measure_release(root=one, release=REL, out=tmp_path / "out_one", tmp=tmp_path / "tmp_one",
                                 threads=threads, buckets=buckets)
    got_parts = rs.measure_release(root=parts, release=REL, out=tmp_path / "out_parts", tmp=tmp_path / "tmp_parts",
                                   threads=threads, buckets=buckets)

    assert got_parts == got_one
    assert (tmp_path / "out_parts" / "saturation.json").read_bytes() == \
        (tmp_path / "out_one" / "saturation.json").read_bytes()
    stages, clusters, tok_map = world
    A33._assert_matches_oracle(got_parts, A33._oracle_saturation(stages, clusters, tok_map))
    assert got_parts["totals"]["nr50_members"] == len(clusters)


@pytest.mark.parametrize("tbl", STREAMED)
def test_b101_overlapping_files_are_refused_naming_table_and_files(tmp_path, tbl):
    rs = A33._load_module("release_saturation", SAT_SCRIPT)
    root = tmp_path / "root"
    _build(root, _world())

    def split(r: Path, e: dict):
        if e["table"] == tbl and e["partitions"].get("stage", "S1") == "S1":
            return _split_interleaved(r, e)
        return None

    _rewrite_manifest(root, split)
    with pytest.raises(ValueError, match=rf"{tbl}.*overlap") as exc:
        rs.measure_release(root=root, release=REL, out=tmp_path / "out", tmp=tmp_path / "tmp", threads=1, buckets=1)
    assert "part-0.parquet" in str(exc.value) and "part-1.parquet" in str(exc.value)
