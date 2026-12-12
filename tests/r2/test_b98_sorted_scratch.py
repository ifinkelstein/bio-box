"""Ring R2: the finish's scratch sorts (`cluster._sorted`) keep their ORDER BY in the file (card B-98).

`r26.12.1`'s `cluster.finish.nr90.reps` parts stopped in `_flat_rows`'s check: `_sorted`'s
`COPY (SELECT rep, member ... ORDER BY rep, member) TO ... (FORMAT parquet ...)` over a bucket's `clu` file
(`186,842,889` rows) wrote `18` out-of-order points, while the same ORDER BY read through DuckDB's Arrow reader had
none (*measured*, OCI, 2026-12-11, `planning/measurements/2026-12-11_b98_duckdb_copy_order.md`).

Oracles: Python's `sorted()` of the fixture's rows (small fixture); a NumPy `lexsort` of the uids' 64-bit halves
(large fixture: lowercase hex of fixed width sorts as the big-endian bytes it spells). Neither is DuckDB. The fixture
is shaped like the failing input: `rep` and `member` 32-character lowercase hex, rows grouped by `rep` in ascending
`rep` order, each group's representative first and its other members unsorted, written by pyarrow in row groups of
`1 << 17` rows (as `_tsv_to_buckets` writes a bucket).
"""

from __future__ import annotations

import time

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import pytest

from biobox.l2 import cluster

pytestmark = [pytest.mark.r2, pytest.mark.covers("B-98", "B-78b", "B-24")]

_LUT = np.array([f"{i:02x}".encode() for i in range(256)], dtype="S2")
_SCHEMA = pa.schema([pa.field("rep", pa.string(), nullable=False), pa.field("member", pa.string(), nullable=False)])


def _hex(u: np.ndarray) -> pa.StringArray:
    """Rows of 16 bytes as 32-character lowercase hex strings."""
    n = len(u)
    data = np.ascontiguousarray(_LUT[u]).tobytes()
    offsets = np.arange(0, 32 * (n + 1), 32, dtype=np.int32)
    return pa.StringArray.from_buffers(n, pa.py_buffer(offsets), pa.py_buffer(data))


def _halves(u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    return (np.ascontiguousarray(u[:, :8]).view(">u8").ravel().astype(np.uint64),
            np.ascontiguousarray(u[:, 8:]).view(">u8").ravel().astype(np.uint64))


def _grouped(n: int, shape: str, seed: int) -> tuple[pa.Table, np.ndarray]:
    """`n` member rows grouped by representative (module docstring), and the oracle's order of those rows."""
    rng = np.random.default_rng(seed)
    u = rng.integers(0, 256, size=(n, 16), dtype=np.uint8)  # every protein's uid; distinct with near certainty
    m = n  # at most n groups
    if shape == "nr90":  # mostly singletons (the NR90 bucket: 3% of its adjacent rows out of order)
        sizes = np.where(rng.random(m) < 0.97, 1, 2 + rng.geometric(0.3, m))
    else:  # "big": clusters of up to 2,000 members
        sizes = rng.integers(1, 2000, m)
    ends = np.cumsum(sizes)
    k = int(np.searchsorted(ends, n)) + 1
    ends = np.minimum(ends[:k], n)
    starts = np.concatenate(([0], ends[:-1]))
    g = np.repeat(np.arange(k), ends - starts)
    rep_idx = starts[g]  # a group's representative is its first protein
    hi, lo = _halves(u)
    not_rep = (np.arange(n) != rep_idx).astype(np.int8)
    order = np.lexsort((not_rep, lo[rep_idx], hi[rep_idx]))  # ascending rep, the rep first, the rest as drawn
    rep_rows, mem_rows = rep_idx[order], order
    table = pa.table([_hex(u[rep_rows]), _hex(u[mem_rows])], schema=_SCHEMA)
    oracle = np.lexsort((lo[mem_rows], hi[mem_rows], lo[rep_rows], hi[rep_rows]))
    return table, oracle


def _write(table: pa.Table, path, row_group: int) -> None:
    with pq.ParquetWriter(path, _SCHEMA, compression="zstd", compression_level=1) as w:
        w.write_table(table, row_group_size=row_group)


def _breaks(t: pa.Table) -> int:
    """Adjacent rows out of (rep, member) order."""
    r, m = t.column("rep").combine_chunks(), t.column("member").combine_chunks()
    if len(r) < 2:
        return 0
    ra, rb, ma, mb = r[:-1], r[1:], m[:-1], m[1:]
    return int(pc.sum(pc.or_(pc.less(rb, ra), pc.and_(pc.equal(rb, ra), pc.less(mb, ma)))).as_py() or 0)


_SQL = "SELECT rep, member FROM read_parquet({}) ORDER BY rep, member"


def test_b98_sorted_equals_python_sorted_over_many_row_groups(tmp_path):
    table, _ = _grouped(300_000, "nr90", 1)
    src = tmp_path / "clu.parquet"
    _write(table, src, 10_000)  # 30 row groups
    assert pq.ParquetFile(src).metadata.num_row_groups == 30
    want = sorted(zip(table.column("rep").to_pylist(), table.column("member").to_pylist()))
    (tmp_path / "w").mkdir()
    con = cluster._duck(tmp_path / "w", cluster.DUCK_MEMORY_LIMIT)
    try:
        out = cluster._sorted(con, _SQL.format(cluster._sql_path(src)), tmp_path / "by_rep.parquet")
    finally:
        con.close()
    got = pq.read_table(out)
    assert got.column_names == ["rep", "member"]
    assert list(zip(got.column("rep").to_pylist(), got.column("member").to_pylist())) == want
    md = pq.ParquetFile(out).metadata
    sizes = [md.row_group(i).num_rows for i in range(md.num_row_groups)]
    assert sizes == [cluster.SCRATCH_ROWS] * (len(want) // cluster.SCRATCH_ROWS) + [len(want) % cluster.SCRATCH_ROWS]
    assert list(cluster._flat_rows(out, key=2)) == want  # the merge's own check passes


class _Recording:
    """A DuckDB connection that records every statement it is given."""

    def __init__(self, con):
        self.con, self.seen = con, []

    def execute(self, sql, *a, **k):
        self.seen.append(sql)
        return self.con.execute(sql, *a, **k)

    def sql(self, sql, *a, **k):
        self.seen.append(sql)
        return self.con.sql(sql, *a, **k)


def test_b98_sorted_does_not_write_through_copy(tmp_path):
    table, _ = _grouped(50_000, "big", 2)
    src = tmp_path / "clu.parquet"
    _write(table, src, 4_096)
    (tmp_path / "w").mkdir()
    con = _Recording(cluster._duck(tmp_path / "w", cluster.DUCK_MEMORY_LIMIT))
    try:
        out = cluster._sorted(con, _SQL.format(cluster._sql_path(src)), tmp_path / "by_rep.parquet")
    finally:
        con.con.close()
    assert con.seen, "_sorted gave its connection no statement"
    assert not [s for s in con.seen if s.lstrip().upper().startswith("COPY")], con.seen
    want = sorted(zip(table.column("rep").to_pylist(), table.column("member").to_pylist()))
    got = pq.read_table(out)
    assert list(zip(got.column("rep").to_pylist(), got.column("member").to_pylist())) == want


def test_b98_sorted_of_no_rows_is_a_file_with_the_columns(tmp_path):
    table, _ = _grouped(1_000, "nr90", 3)
    src = tmp_path / "clu.parquet"
    _write(table, src, 1 << 17)
    (tmp_path / "w").mkdir()
    con = cluster._duck(tmp_path / "w", cluster.DUCK_MEMORY_LIMIT)
    try:
        out = cluster._sorted(con, f"SELECT rep, member FROM read_parquet({cluster._sql_path(src)}) WHERE false "
                                   "ORDER BY rep, member", tmp_path / "none.parquet")
    finally:
        con.close()
    got = pq.read_table(out)
    assert got.num_rows == 0
    assert got.column_names == ["rep", "member"]
    assert list(cluster._flat_rows(out, key=2)) == []


def test_b98_sorted_keeps_the_order_of_a_20m_row_grouped_sort(tmp_path):
    """The reproducer: written through `COPY ... TO`, this fixture's file had 3 out-of-order points (*measured*,
    wilkcomp02, 2026-12-11, DuckDB 2.0.0, one thread; the note's section 3); 1 and 5 million rows of either shape,
    and 20 million of the "nr90" shape, had none."""
    n, shape = 20_000_000, "big"
    t0 = time.time()
    table, oracle = _grouped(n, shape, 98)
    src = tmp_path / "clu.parquet"
    _write(table, src, 1 << 17)
    (tmp_path / "w").mkdir()
    con = cluster._duck(tmp_path / "w", cluster.DUCK_MEMORY_LIMIT)
    t1 = time.time()
    try:
        out = cluster._sorted(con, _SQL.format(cluster._sql_path(src)), tmp_path / "by_rep.parquet")
    finally:
        con.close()
    t2 = time.time()
    got = pq.read_table(out)
    bad = _breaks(got)
    want = table.take(pa.array(oracle))
    same = got.column("rep").equals(want.column("rep")) and got.column("member").equals(want.column("member"))
    print(f"B98 n={n} shape={shape} input_breaks={_breaks(table)} out_breaks={bad} same={same} "
          f"gen={t1 - t0:.1f}s sort={t2 - t1:.1f}s check={time.time() - t2:.1f}s")
    assert bad == 0 and same, f"{n} rows ({shape}): {bad} out-of-order points"
