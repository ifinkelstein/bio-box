"""B-89: ingest's DuckDB statements are bounded by the stage, not by the root (AGENTS §4.1, §4.3; ring R2).

`r26.12.1` stopped at `RMD1`'s `stage ingest merge`: the `contig_index` query of `store._write_tables` built every
earlier stage's default contigs (`old_default`, a DISTINCT over the root's `contig_index`) and joined the root's
`contig_index` again for its `NOT EXISTS`, so its memory grew with the root and DuckDB ran out at its 1 GB limit.

The fixture is a root whose earlier stages hold many contigs (`R0`, `N_OLD` constructed `contig_index` and
`seq_locator` rows, a few of them the new stage's contigs and sequences; `S0`, a small stage ingested by `ingest`)
and a new stage `S1` of `N_RECORDS` records that repeats, re-cases and adds sequences. Its ingest is run with
`store.DUCK_MEMORY_LIMIT` at `SMALL`, a limit at which today's query over the root runs out of memory and a query
over the stage's contigs does not; the files must equal, byte for byte, those of the same ingest at `AMPLE`, and the
`contig_index` (and the plan's decision table) those of today's statements, copied here verbatim, run at `AMPLE`
over the same inputs (the oracle: today's code with enough memory).
"""

from __future__ import annotations

import contextlib
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import pytest

from biobox import ids, io, layout
from biobox.l0seq import SourceObject, ingest, store
from biobox.l0seq.inputs import GenomeInput, write_genome_input
from biobox.registry.schemas import table

pytestmark = [pytest.mark.r2, pytest.mark.covers("B-89", "B-30", "D-01", "D-03")]

N_OLD = 3_000_000  # constructed contig_index (and seq_locator) rows of the earlier stage R0
N_NEW = 10_000  # sequences first stored by S1
N_OBJECTS = 4  # S1's source objects
PRECEDENCE = [100, 20, 100, 50]  # per S1 object: the default variant is chosen by it first
SMALL = "48MB"  # today's contig_index query over the root runs out of memory here; the stage's query does not
AMPLE = "8GB"
SHARD_BASES = 400_000  # S1 is several batches
PASS1_BYTES = 1  # one pass-1 shard per object
MIN_LEN = 150  # the --min-contig-len case (card C-38d): genome_input checked against the root too
STAGE = "S1"
PLAN_RECORDS = "l0seq/ingest_plan/"

# today's statements (store.py at f2ba9e1), verbatim: the oracle, run at AMPLE
OLD_IDX_SQL = """
        WITH pairs AS (SELECT contig_uid, raw_digest, min(contig_len) AS contig_len FROM seen
                       GROUP BY contig_uid, raw_digest),
             ranked AS (SELECT contig_uid, raw_digest, row_number() OVER (PARTITION BY contig_uid
                            ORDER BY precedence, l0_object_sha256, record_ordinal, obj_idx) AS rn FROM seen),
             best AS (SELECT contig_uid, raw_digest AS best_digest FROM ranked WHERE rn = 1),
             old_default AS (SELECT DISTINCT contig_uid FROM old_idx WHERE is_default_variant)
        SELECT p.contig_uid, p.raw_digest, p.contig_len,
               (d.contig_uid IS NULL AND b.best_digest = p.raw_digest) AS is_default_variant
        FROM pairs p JOIN best b ON b.contig_uid = p.contig_uid
             LEFT JOIN old_default d ON d.contig_uid = p.contig_uid
        WHERE NOT EXISTS (SELECT 1 FROM old_idx o WHERE o.contig_uid = p.contig_uid AND o.raw_digest = p.raw_digest)
        ORDER BY p.contig_uid, p.raw_digest"""
OLD_DECIDE_SQL = """
        COPY (SELECT raw_digest, contig_len, obj_idx, record_ordinal FROM (
                SELECT s.raw_digest, s.contig_len, s.obj_idx, s.record_ordinal,
                       row_number() OVER (PARTITION BY s.raw_digest ORDER BY s.obj_idx, s.record_ordinal) AS rn
                FROM seen s ANTI JOIN old_loc l ON s.raw_digest = l.raw_digest)
              WHERE rn = 1 ORDER BY obj_idx, record_ordinal)
        TO {dest} (FORMAT parquet)"""


@contextlib.contextmanager
def duck_limit(limit: str):
    """`store.DUCK_MEMORY_LIMIT` at `limit` (every ingest connection reads it when it is opened)."""
    was = store.DUCK_MEMORY_LIMIT
    store.DUCK_MEMORY_LIMIT = limit
    try:
        yield
    finally:
        store.DUCK_MEMORY_LIMIT = was


def tree(base: Path) -> dict[str, str]:
    base = Path(base)
    return {p.relative_to(base).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(base.rglob("*")) if p.is_file()}


def _seq(rng, n: int) -> bytes:
    return np.frombuffer(b"ACGT", np.uint8)[rng.integers(0, 4, n)].tobytes()


def _fasta(path: Path, recs: list[tuple[str, bytes]]) -> Path:
    with open(path, "wb") as fh:
        for name, s in recs:
            fh.write(b">" + name.encode() + b"\n")
            for i in range(0, len(s), 70):
                fh.write(s[i:i + 70] + b"\n")
    return path


def _sorted_table(cols: dict, spec, keys) -> pa.Table:
    t = pa.table(cols, schema=spec.schema)
    return t.take(pc.sort_indices(t, sort_keys=[(k, "ascending") for k in keys]))


class Oracle:
    """Today's statements, run at `AMPLE` over a root's earlier stages and a stage's published pass 1."""

    root: Path

    def seen(self, con, out: Path, scratch: Path) -> None:
        """The view `seen` over the published pass-1 runs, objects numbered in sha256 order as the plan holds them."""
        plan = store.read_ingest_plan(self.root, STAGE, out=out)
        runs = [store.ingest_runs_dir(scratch, self.root, STAGE) / f"pass1-{k:05d}.parquet"
                for k in range(len(plan["pass1_sha256"]))]
        obj_of = [0] * len(plan["objects"])
        for rank, d in enumerate(plan["objects"]):
            obj_of[d["index"]] = rank
        store._seen_view(con, runs, obj_of)

    def oracle_con(self, scratch: Path):
        scratch.mkdir(parents=True, exist_ok=True)
        con = duckdb.connect(config={"threads": 1, "memory_limit": AMPLE, "temp_directory": str(scratch / "duckdb"),
                                     "preserve_insertion_order": True})
        files = lambda fs: "[" + ", ".join(f"'{f}'" for f in fs) + "]"  # noqa: E731
        con.execute("CREATE VIEW old_idx AS SELECT contig_uid, raw_digest, contig_len, is_default_variant "
                    f"FROM read_parquet({files(store.index_files(self.root))}, union_by_name = true)")
        con.execute("CREATE VIEW old_loc AS SELECT raw_digest "
                    f"FROM read_parquet({files(store.locator_files(self.root))}, union_by_name = true)")
        return con

    def oracle_index(self, out: Path, scratch: Path, dest: Path) -> dict[str, str]:
        """Today's contig_index statement at `AMPLE` over the same views, written as `_write_tables` writes it."""
        spec = table("contig_index")
        with contextlib.closing(self.oracle_con(dest.parent / "oracle-scratch")) as con:
            self.seen(con, out, scratch)
            io.write_parts(io.duck_batches(con, OLD_IDX_SQL, spec), spec, dest, store.EST_INDEX_ROW,
                           layout.MAX_FILE_BYTES)
        return tree(dest)

    def oracle_new_seq(self, out: Path, scratch: Path, dest: Path) -> str:
        """sha256 of today's decision table (`_decide`'s COPY) at `AMPLE` over the same views."""
        with contextlib.closing(self.oracle_con(dest.parent / "oracle-scratch")) as con:
            self.seen(con, out, scratch)
            con.execute(OLD_DECIDE_SQL.format(dest=f"'{dest}'"))
        return hashlib.sha256(dest.read_bytes()).hexdigest()


class World(Oracle):
    """The root (R0 constructed, S0 ingested), S1's source objects and its genome_input contigs."""

    def __init__(self, base: Path):
        self.base = base
        rng = np.random.default_rng(89)
        src = base / "src"
        src.mkdir()
        s0 = [_seq(rng, int(rng.integers(100, 300))) for _ in range(2_000)]
        r0_exact = [_seq(rng, int(rng.integers(100, 300))) for _ in range(400)]  # R0 stores these bytes
        r0_cased = [_seq(rng, int(rng.integers(100, 300))) for _ in range(400)]  # R0 stores their lower case
        new = [_seq(rng, int(rng.integers(60, 300))) for _ in range(N_NEW)]
        # S0: two objects, ingested by `ingest`
        s0_objs = [_fasta(src / "s0_a.fa", [(f"s0_{i}", s) for i, s in enumerate(s0[:1_200])]),
                   _fasta(src / "s0_b.fa", [(f"s0_{i}", s) for i, s in enumerate(s0[1_000:], 1_000)])]
        # S1: new sequences (1 to 3 records each, a tenth in lower case), S0's and R0's again, some re-cased
        per_obj: list[list[tuple[str, bytes]]] = [[] for _ in range(N_OBJECTS)]
        for i, s in enumerate(new):
            for c in range(int(rng.integers(1, 4))):
                v = s.lower() if rng.random() < 0.1 else s
                per_obj[int(rng.integers(0, N_OBJECTS))].append((f"new_{i}_{c}", v))
        for i, s in enumerate(s0[:600]):
            per_obj[int(rng.integers(0, N_OBJECTS))].append((f"s0x_{i}", s))
        for i, s in enumerate(s0[600:900]):
            per_obj[int(rng.integers(0, N_OBJECTS))].append((f"s0l_{i}", s.lower()))
        for i, s in enumerate(r0_exact + r0_cased):
            per_obj[int(rng.integers(0, N_OBJECTS))].append((f"r0_{i}", s))
        self.objects = []
        for k, recs in enumerate(per_obj):
            order = rng.permutation(len(recs))
            path = _fasta(src / f"s1_{k}.fa", [recs[j] for j in order])
            self.objects.append(SourceObject(path, "b89", "1", "test", True, precedence=PRECEDENCE[k]))
        self.n_records = sum(len(r) for r in per_obj)
        self.long_contigs = sorted({ids.contig_uid(s) for recs in per_obj for _, s in recs if len(s) >= MIN_LEN})
        self.root = base / "root"
        ingest([SourceObject(p, "b89", "1", "test", True) for p in s0_objs], self.root, "S0",
               shard_bases=SHARD_BASES, tmp=base)
        self._r0(rng, r0_exact, r0_cased)
        self._refs: dict = {}

    def _r0(self, rng, exact: list[bytes], cased: list[bytes]) -> None:
        """Stage R0's `contig_index` and `seq_locator`: `N_OLD` random rows and the planted ones (each its contig's
        default variant)."""
        planted = [(ids.contig_uid(s), ids.raw_digest(s), len(s)) for s in exact]
        planted += [(ids.contig_uid(s), ids.raw_digest(s.lower()), len(s)) for s in cased]
        lens = rng.integers(1_000, 100_000, N_OLD)
        default = rng.random(N_OLD) < 0.9
        cu_col = pa.Array.from_buffers(pa.binary(16), N_OLD, [None, pa.py_buffer(rng.bytes(16 * N_OLD))])
        rd_col = pa.Array.from_buffers(pa.binary(32), N_OLD, [None, pa.py_buffer(rng.bytes(32 * N_OLD))])
        cu_all = pa.concat_arrays([cu_col, pa.array([p[0] for p in planted], pa.binary(16))])
        rd_all = pa.concat_arrays([rd_col, pa.array([p[1] for p in planted], pa.binary(32))])
        len_all = np.concatenate([lens, [p[2] for p in planted]]).astype(np.int64)
        idx_spec, loc_spec = table("contig_index"), table("seq_locator")
        idx = _sorted_table({"contig_uid": cu_all, "raw_digest": rd_all, "contig_len": len_all,
                             "is_default_variant": np.concatenate([default, np.ones(len(planted), bool)])},
                            idx_spec, ("contig_uid", "raw_digest"))
        loc = _sorted_table({"raw_digest": rd_all, "shard": pa.array(["l0seq/seq_shards/stage=R0/shard-0000.fa.gz"]
                                                                       * len(rd_all), pa.string()),
                             "contig_len": len_all}, loc_spec, ("raw_digest",))
        for spec, t in ((idx_spec, idx), (loc_spec, loc)):
            d = self.root / spec.location / "stage=R0"
            d.mkdir(parents=True)
            pq.write_table(t, d / "part-0.parquet", row_group_size=io.ROW_GROUP_ROWS, compression="zstd")

    def genomes(self) -> list[GenomeInput]:
        return [GenomeInput(tuple(self.long_contigs))]

    def batch_ingest(self, name: str, merge_limit: str, min_len: int | None, plan_limit: str = AMPLE) -> tuple:
        """S1 by pass-1 shards, the plan, the batches (at `AMPLE`, `plan_limit` for the plan) and the merge (at
        `merge_limit`), under its own `out` and scratch; (out, scratch, the merge's report)."""
        out, scratch = self.base / name / "out", self.base / name / "scratch"
        if min_len is not None:
            write_genome_input(self.root, STAGE, self.genomes(), out=out)
        with duck_limit(AMPLE):
            for k in range(len(store.pass1_shards(self.objects, PASS1_BYTES))):
                store.ingest_pass1(self.objects, self.root, STAGE, k, PASS1_BYTES, shard_bases=SHARD_BASES,
                                   tmp=scratch, out=out, min_contig_len=min_len)
        with duck_limit(plan_limit):
            store.ingest_plan(self.objects, self.root, STAGE, shard_bases=SHARD_BASES, tmp=scratch, out=out,
                              min_contig_len=min_len)
        with duck_limit(AMPLE):
            for j in range(len(store.read_ingest_plan(self.root, STAGE, out=out)["batches"])):
                store.ingest_batch(self.objects, self.root, STAGE, j, tmp=scratch, out=out)
        with duck_limit(merge_limit):
            report = store.ingest_merge(self.objects, self.root, STAGE, tmp=scratch, out=out)
        return out, scratch, report

    def reference(self, min_len: int | None) -> tuple:
        """The batch ingest with every step at `AMPLE` (made once per `min_len`)."""
        if min_len not in self._refs:
            self._refs[min_len] = self.batch_ingest(f"ref-{min_len}", AMPLE, min_len)
        return self._refs[min_len]


@pytest.fixture(scope="module")
def world(tmp_path_factory) -> World:
    return World(tmp_path_factory.mktemp("b89"))


def _index_tree(out: Path) -> dict[str, str]:
    return tree(out / f"{store.INDEX_DIR}/stage={STAGE}")


@pytest.mark.parametrize("min_len", [None, MIN_LEN], ids=["all", "min-contig-len"])
def test_merge_at_a_small_limit_equals_todays_query_at_an_ample_one(world, tmp_path, min_len):
    ref_out, ref_scratch, ref_report = world.reference(min_len)
    want_index = world.oracle_index(ref_out, ref_scratch, tmp_path / "oracle" / "contig_index")
    assert want_index and _index_tree(ref_out) == want_index  # at AMPLE, today's rows and bytes
    # the fixture exercises both branches: rows that are their contig's default and rows that are not
    t = pq.read_table(io.part_files(ref_out / f"{store.INDEX_DIR}/stage={STAGE}"))
    flags = t.column("is_default_variant").to_pylist()
    assert flags.count(True) > 1_000 and flags.count(False) > 500
    out, _, report = world.batch_ingest(f"small-{min_len}", SMALL, min_len)
    assert report == ref_report and report["records"] == world.n_records
    assert _index_tree(out) == want_index
    assert tree(out) == tree(ref_out)  # contig_occurrence, contig_label, seq_locator, ledger, l0_manifest, records


def test_plan_and_single_process_ingest_at_a_small_limit_are_todays(world, tmp_path):
    ref_out, ref_scratch, _ = world.reference(None)
    out, scratch, _ = world.batch_ingest("small-plan", AMPLE, None, plan_limit=SMALL)
    plan = store.read_ingest_plan(world.root, STAGE, out=out)
    assert plan == store.read_ingest_plan(world.root, STAGE, out=ref_out)
    assert plan["new_seq_sha256"] == world.oracle_new_seq(out, scratch, tmp_path / "oracle" / "new_seq.parquet")
    one = tmp_path / "one" / "out"
    with duck_limit(SMALL):
        ingest(world.objects, world.root, STAGE, shard_bases=SHARD_BASES, tmp=tmp_path, out=one)
    assert tree(one) == {k: v for k, v in tree(ref_out).items() if not k.startswith(PLAN_RECORDS)}


CHILD = r"""
import json, sys
from pathlib import Path
from biobox.l0seq import SourceObject, store
def hwm():
    for line in open("/proc/self/status"):
        if line.startswith("VmHWM:"):
            return int(line.split()[1])
objs = [SourceObject(Path(o["path"]), "b89", "1", "test", True, precedence=o["precedence"])
        for o in json.loads(sys.argv[4])]
store.DUCK_MEMORY_LIMIT = sys.argv[5]
base = hwm()
store.ingest_merge(objs, Path(sys.argv[1]), "S1", tmp=Path(sys.argv[3]), out=Path(sys.argv[2]))
print(json.dumps({"base_kib": base, "peak_kib": hwm()}))
"""
# bound on the merge's peak over its interpreter's at AMPLE: today's statements measured 628,608 KiB above base, the
# stage-bounded ones 257,220 KiB (wilkcomp02, 2026-12-10, this test; B-89 note); the bound lies between them
MERGE_PEAK_BOUND_KIB = 384 * 1024


def test_merge_peak_memory_is_bounded_by_the_stage(world):
    """The merge in a process of its own at `AMPLE` (DuckDB free to hold what it builds): its peak resident set above
    the interpreter's is under `MERGE_PEAK_BOUND_KIB` while the root holds `N_OLD` rows."""
    out, scratch = world.base / "peak" / "out", world.base / "peak" / "scratch"
    with duck_limit(AMPLE):
        for k in range(len(store.pass1_shards(world.objects, PASS1_BYTES))):
            store.ingest_pass1(world.objects, world.root, STAGE, k, PASS1_BYTES, shard_bases=SHARD_BASES,
                               tmp=scratch, out=out)
        store.ingest_plan(world.objects, world.root, STAGE, shard_bases=SHARD_BASES, tmp=scratch, out=out)
        for j in range(len(store.read_ingest_plan(world.root, STAGE, out=out)["batches"])):
            store.ingest_batch(world.objects, world.root, STAGE, j, tmp=scratch, out=out)
    objs = json.dumps([{"path": str(o.path), "precedence": o.precedence} for o in world.objects])
    res = subprocess.run([sys.executable, "-c", CHILD, str(world.root), str(out), str(scratch), objs, AMPLE],
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stderr[-2000:]
    got = json.loads(res.stdout.strip().splitlines()[-1])
    print(f"B-89 merge peak: base {got['base_kib']} KiB, peak {got['peak_kib']} KiB, "
          f"above base {got['peak_kib'] - got['base_kib']} KiB")
    assert got["peak_kib"] - got["base_kib"] < MERGE_PEAK_BOUND_KIB


# --- RMD1's shape: one object of BIG_RECORDS records over a root of BIG_OLD contig_index rows, at 1 GB ----------------
#
# At test sizes (up to 2,000,000 records over 22,000,000 root rows) today's statement did not run out of memory at any
# limit at which DuckDB ran the fixture at all; it did at RMD1's 4,850,000 records over 5,000,000 or 22,000,000 root rows
# at 1 GB (*measured*, wilkcomp02, 2026-12-10, B-89 note). So this case is RMD1's size, with the stage's pass-1 run
# constructed (one source object, as RMD1 is) rather than read from FASTA; the plan and the merge are ingest's own.

BIG_RECORDS = 4_850_000
BIG_OLD = 8_000_000
BIG_LIMIT = "1GB"  # store.DUCK_MEMORY_LIMIT on the stopped build, pinned here


def _fsb(width: int, data: bytes) -> pa.Array:
    return pa.Array.from_buffers(pa.binary(width), len(data) // width, [None, pa.py_buffer(data)])


class Big(Oracle):
    """Root R0 (`BIG_OLD` rows, some of them the stage's contigs) and stage S1's published pass 1 of one object."""

    def __init__(self, base: Path):
        self.base, self.root = base, base / "root"
        rng = np.random.default_rng(4850)
        n_dig, n_cu = 4_600_000, 4_400_000
        dig = rng.bytes(32 * n_dig)
        cu_of = np.concatenate([np.arange(n_cu), rng.integers(0, n_cu, n_dig - n_cu)])  # a digest's contig
        cu_pool = np.frombuffer(rng.bytes(16 * n_cu), np.uint8).reshape(n_cu, 16)
        len_of = rng.integers(200, 200_000, n_dig)
        rec_dig = rng.permutation(np.concatenate([np.arange(n_dig), rng.integers(0, n_dig, BIG_RECORDS - n_dig)]))
        dig_arr = np.frombuffer(dig, np.uint8).reshape(n_dig, 32)
        src = base / "src"
        src.mkdir()
        obj = src / "rmd.fa"
        obj.write_bytes(b">rmd\nACGT\n")
        sha = ids.sha256_file(obj)
        self.objects = [SourceObject(obj, "b89", "1", "test", True)]
        n = BIG_RECORDS
        acc = pa.array([f"r{i}" for i in range(n)], pa.string())
        seen = pa.table({
            "source": pa.array(["b89"] * n, pa.string()),
            "source_uid": np.full(n, ids.source_uid("b89", "1"), np.uint64),
            "source_release": pa.array(["1"] * n, pa.string()),
            "l0_object_sha256": _fsb(32, sha * n),
            "record_ordinal": np.arange(n, dtype=np.uint64),
            "accession": acc,
            "original_header": acc,
            "raw_digest": _fsb(32, dig_arr[rec_dig].tobytes()),
            "contig_uid": _fsb(16, cu_pool[cu_of[rec_dig]].tobytes()),
            "line_width": np.full(n, 80, np.uint32),
            "contig_len": len_of[rec_dig].astype(np.int64),
            "precedence": np.full(n, 100, np.int64),
            "obj_idx": np.zeros(n, np.uint32),
        }, schema=store._SEEN)
        self.scratch, self.prepared = base / "scratch", base / "prepared"
        run = store.ingest_runs_dir(self.scratch, self.root, STAGE) / "pass1-00000.parquet"
        run.parent.mkdir(parents=True)
        pq.write_table(seen, run, compression="zstd")
        params = store._params(store.SHARD_BASES, store.LINE_WIDTH)
        rec = {"format": store.PLAN_FORMAT, "stage": STAGE, "shard": 0, "shards": 1, "pass1_bytes": 10**12,
               "store_params": params,
               "objects": [{"index": 0, "name": obj.name, "bytes": obj.stat().st_size, "sha256": sha.hex(),
                            "records": n, "bases": int(len_of[rec_dig].sum())}],
               "records": n, "run_sha256": ids.sha256_file(run).hex(), "run_bytes": run.stat().st_size}
        p1 = self.prepared / store._pass1_rel(STAGE, 0)
        p1.parent.mkdir(parents=True)
        p1.write_bytes(store._json_bytes(rec))
        # R0: BIG_OLD random rows; 100,000 of the stage's pairs stored as they are, 100,000 of its contigs with
        # another sequence as their default
        k = 100_000
        same, other = rng.choice(n_dig, k, replace=False), rng.choice(n_cu, k, replace=False)
        cu_all = cu_pool[cu_of[same]].tobytes() + cu_pool[other].tobytes() + rng.bytes(16 * BIG_OLD)
        rd_all = dig_arr[same].tobytes() + rng.bytes(32 * (k + BIG_OLD))
        lens = np.concatenate([len_of[same], rng.integers(200, 200_000, k + BIG_OLD)]).astype(np.int64)
        m = 2 * k + BIG_OLD
        idx_spec, loc_spec = table("contig_index"), table("seq_locator")
        idx = pa.table({"contig_uid": _fsb(16, cu_all), "raw_digest": _fsb(32, rd_all), "contig_len": lens,
                        "is_default_variant": np.concatenate([np.ones(2 * k, bool), rng.random(BIG_OLD) < 0.9])},
                       schema=idx_spec.schema)
        loc = pa.table({"raw_digest": _fsb(32, rd_all),
                        "shard": pa.array(["l0seq/seq_shards/stage=R0/shard-0000.fa.gz"] * m, pa.string()),
                        "contig_len": lens}, schema=loc_spec.schema)
        for spec, t in ((idx_spec, idx), (loc_spec, loc)):
            d = self.root / spec.location / "stage=R0"
            d.mkdir(parents=True)
            pq.write_table(t, d / "part-0.parquet", row_group_size=io.ROW_GROUP_ROWS, compression="zstd")
        with duck_limit(AMPLE):
            store.ingest_plan(self.objects, self.root, STAGE, tmp=self.scratch, out=self.prepared)
        plan = store.read_ingest_plan(self.root, STAGE, out=self.prepared)
        for b in plan["batches"]:  # the merge needs each batch's shard published; it reads none of them
            for suffix in ("", ".fai", ".gzi"):
                f = self.prepared / (b["shard"] + suffix)
                f.parent.mkdir(parents=True, exist_ok=True)
                f.write_bytes(b"")

    def merge(self, name: str, limit: str) -> tuple[Path, dict]:
        out = self.base / name
        shutil.copytree(self.prepared, out)
        with duck_limit(limit):
            report = store.ingest_merge(self.objects, self.root, STAGE, tmp=self.scratch, out=out)
        return out, report


@pytest.fixture(scope="module")
def big(tmp_path_factory) -> Big:
    return Big(tmp_path_factory.mktemp("b89-big"))


def test_rmd1_sized_merge_at_1gb_equals_todays_query_at_an_ample_limit(big, tmp_path):
    out, report = big.merge("at-1gb", BIG_LIMIT)  # RMD1: OutOfMemoryException here before B-89
    ref, ref_report = big.merge("ample", AMPLE)
    assert report == ref_report and report["records"] == BIG_RECORDS
    want = big.oracle_index(big.prepared, big.scratch, tmp_path / "oracle" / "contig_index")
    t = pq.read_table(io.part_files(out / f"{store.INDEX_DIR}/stage={STAGE}"),
                      columns=["is_default_variant"]).column(0).to_pylist()
    assert t.count(False) >= 100_000 and t.count(True) > 4_000_000  # both branches, R0's defaults among them
    assert _index_tree(out) == want
    assert tree(out) == tree(ref)
