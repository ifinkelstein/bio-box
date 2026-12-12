"""B-92 probe: the NR50 step-0 prefilter (`cluster.nr50.11.prefilter` under `hybrid-b1`) and MMseqs2's own target split.

Not collected by the suite (its name is not `test_*.py`): run it by path on the pod,

    env BIOBOX_TREE=/tmp/biobox-wt/B-92 sh scripts/pod_pytest.sh B-92 tests/r2/probe_b92_prefilter_split.py -s

Each measurement is printed as one line `B92 {json}`; the design note (`planning/design/B-92_nr50_prefilter_memory.md`)
quotes them. Three parts:

1. `recorded`: read-only, the prefilter cut and run records of every release in the root (`BIOBOX_B92_ROOT`, default
   the pod's `/tmp/if2453/r10/root`): targets and residues of each call, and each process's threads, CPU-minutes and
   peak memory, so the memory per target and per residue can be fitted across releases. Skipped without the root.
2. `membership`: `cluster.run` in `hybrid-b1` of one input, as the release clusters it (the oracle: unsplit, today's
   argv `--split 0 --split-mode 2`, which must log `Process prefiltering step 1 of 1`), and again with only the NR50
   step-0 prefilter given a fixed target split, `--split N --split-mode 0` (N = 2, 4, 8). For each N: the step-0
   entries whose target set differs from the oracle's (B-37's measure, 3,081 of 78,316 on its S1 sample at N = 3),
   and per level the clusters whose member set is the oracle's (C-35's check: same member set, same `cluster_uid`),
   the members whose cluster changed, and between N's. Asserted: a fixed N gives byte-identical published files at 1,
   2 and 4 threads (determinism), the oracle at 2 and 4 threads likewise, and NR90 (no prefilter in `hybrid-b1`)
   equal to the oracle at every N. Inputs: a constructed set with large families (always), and the first
   `BIOBOX_B92_SAMPLE` (100,000) proteins of stage S1 by `protein_uid` from the root, as B-37 took them (when present).
3. `memory`: the prefilter alone, with the argv of NR50 step 0, on the first 250,000, 500,000 and 1,000,000 proteins of
   S1 (query = target, as the workflow runs it): peak RSS (`wait4`), CPU and wall at 1, 2, 4 and 8 threads unsplit,
   and at N = 2, 4, 8 at 4 threads; and the entries that differ between N = 1 and each N at 1,000,000.

At most 8 threads at any time (AGENTS §7.2). Nothing is written outside pytest's temporary directory.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import os
import random
import re
import shutil
import subprocess
import time
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from biobox import catalog, ids, io
from biobox.l1.genecall import GENE_CALL_VERSION as V
from biobox.l2 import cluster
from biobox.registry.schemas import table

pytestmark = [pytest.mark.r2, pytest.mark.covers("MR-16", "C-11"),
              pytest.mark.skipif(shutil.which("mmseqs") is None, reason="mmseqs not on PATH")]

REL = "rB92.1"
MODE = "hybrid-b1"
STEP0_OUT = "tmp50/w/pref_step0"  # cluster.nr50.11.prefilter's output under hybrid-b1 (`cluster.workflow`)
ROOT = Path(os.environ.get("BIOBOX_B92_ROOT", "/tmp/if2453/r10/root"))
SAMPLE = int(os.environ.get("BIOBOX_B92_SAMPLE", "100000"))
MEM_SIZES = (250_000, 500_000, 1_000_000)
SPLITS = (2, 4, 8)
_REAL_RUN = subprocess.run
_STEP = re.compile(r"Process prefiltering step (\d+) of (\d+)")


def emit(kind: str, **kw) -> None:
    print("B92 " + json.dumps({"kind": kind, **kw}, sort_keys=True), flush=True)


# --- inputs ---------------------------------------------------------------------------------------------------------


def dense_proteins(families: int = 500, seed: int = 92) -> list[str]:
    """A constructed set where many queries have more than `--max-seqs 20` homologous targets: families of heavy-tailed
    size (2 to 300) grown as trees from a random ancestor of 100 to 500 residues (each new member a mutant of a random
    earlier one at 2% to 20% substitutions, some with a short insertion or deletion, some truncated at one end by up to
    25%), so identities within a family run from near 100% to below 50%; and 5% two-family fusions."""
    rng = random.Random(seed)
    aa = "ACDEFGHIKLMNPQRSTVWY"

    def rand(n: int) -> str:
        return "".join(rng.choice(aa) for _ in range(n))

    def sub(s: str, rate: float) -> str:
        return "".join(rng.choice(aa.replace(c, "")) if rng.random() < rate else c for c in s)

    def indel(s: str) -> str:
        i = rng.randrange(1, len(s))
        return s[:i] + rand(rng.randint(1, 8)) + s[i:] if rng.random() < 0.5 else s[:i] + s[i + rng.randint(1, 8):]

    fams: list[list[str]] = []
    for _ in range(families):
        size = min(300, max(2, int(6 * rng.paretovariate(1.1))))
        pool = ["M" + rand(rng.randint(99, 499))]
        for _ in range(size - 1):
            child = sub(rng.choice(pool), rng.uniform(0.02, 0.20))
            if rng.random() < 0.3:
                child = indel(child)
            if rng.random() < 0.15:
                cut = rng.randint(1, len(child) // 4)
                child = child[cut:] if rng.random() < 0.5 else child[:-cut]
            pool.append(child)
        fams.append(pool)
    seqs = {s for f in fams for s in f if len(s) >= 30}
    n_fused = len(seqs) // 20
    for _ in range(n_fused):
        a, b = rng.sample(range(len(fams)), 2)
        seqs.add(rng.choice(fams[a]) + rng.choice(fams[b]))
    return sorted(seqs)


def write_protein_seq(root: Path, rows: list[tuple[bytes, str]]) -> Path:
    """`rows` (uid, seq), sorted by uid, as stage S0's `protein_seq` of a fresh root (as `test_cluster_split`)."""
    t = pa.table({"protein_uid": [u for u, _ in rows],
                  "protein_digest": [hashlib.sha256(s.encode()).digest() for _, s in rows],
                  "length": [len(s) for _, s in rows], "seq": [s for _, s in rows]})
    io.write_table(t, table("protein_seq"), root / f"l0seq/protein_seq/gene_call_version={V}/stage=S0/"
                                                  "protein_prefix=all/part-0.parquet")
    return root


def s1_files() -> list[Path] | None:
    """Stage S1's `protein_seq` files in the root, read-only (the code's gene-call version first), or None."""
    if not ROOT.is_dir():
        return None
    versions = [V] + sorted({p.name.split("=", 1)[1] for p in (ROOT / "l0seq/protein_seq").glob("gene_call_version=*")}
                            - {V})
    for v in versions:
        try:
            files = catalog.stage_part_files(ROOT, f"l0seq/protein_seq/gene_call_version={v}/stage=S1",
                                             "protein_prefix=*/part-*.parquet")
        except Exception as e:  # noqa: BLE001 - a probe: say why and go on
            emit("s1_files_error", version=v, error=repr(e))
            continue
        if files and all(f.is_file() for f in files):
            emit("s1_files", version=v, files=len(files))
            return files
    return None


def s1_proteins(files: list[Path], n: int):
    """The first `n` proteins of S1 by protein_uid (B-37's sample), streamed."""
    return itertools.islice(cluster._stage_proteins(files), n)


# --- one measured MMseqs2 process ----------------------------------------------------------------------------------


def run_measured(cmd: list[str], cwd: Path, log: Path) -> dict:
    """Run `cmd` in `cwd`, its output to `log`; its peak RSS (`ru_maxrss` from `wait4`), CPU and wall, and the
    `Process prefiltering step k of n` lines of its log."""
    start = log.stat().st_size if log.exists() else 0
    t0 = time.monotonic()
    with open(log, "ab") as fh:
        p = subprocess.Popen(cmd, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT)
        _, status, ru = os.wait4(p.pid, 0)
    p.returncode = os.waitstatus_to_exitcode(status)
    wall = time.monotonic() - t0
    if p.returncode:
        raise subprocess.CalledProcessError(p.returncode, cmd)
    with open(log, "rb") as fh:
        fh.seek(start)
        text = fh.read().decode(errors="replace")
    steps = sorted({(int(a), int(b)) for a, b in _STEP.findall(text)})
    return {"maxrss_bytes": ru.ru_maxrss * 1024, "cpu_s": round(ru.ru_utime + ru.ru_stime, 2),
            "wall_s": round(wall, 2), "steps": steps}


def with_split(argv: list[str], n: int) -> list[str]:
    """`argv` with a fixed target split of `n` (`--split n --split-mode 0`); n = 1 leaves today's argv."""
    a = list(argv)
    if n > 1:
        a[a.index("--split") + 1] = str(n)
        a[a.index("--split-mode") + 1] = "0"
    return a


class Step0:
    """Stands in for `subprocess.run` in `cluster.run`: NR50 step 0's prefilter runs measured, with the split asked
    for and at `-v 3`, and its output database is kept in `stash`; every other call runs as it would."""

    def __init__(self, split: int, stash: Path):
        self.split, self.stash, self.seen = split, stash, []

    def __call__(self, cmd, *args, **kw):
        if len(cmd) > 4 and cmd[0] == "mmseqs" and cmd[1] == "prefilter" and cmd[4] == STEP0_OUT:
            cwd = Path(kw["cwd"])
            c = with_split(cmd, self.split)
            c[c.index("-v") + 1] = "3"
            m = run_measured(c, cwd, self.stash / "step0.log")
            out = cwd / STEP0_OUT
            for f in out.parent.glob(out.name + "*"):
                if f.is_file():
                    shutil.copy2(f, self.stash / f.name)
            with open(cwd / f"{STEP0_OUT}.index") as fh:
                m["targets"] = sum(1 for line in fh if line.strip())
            self.seen.append(m)
            return subprocess.CompletedProcess(c, 0)
        return _REAL_RUN(cmd, *args, **kw)


def cluster_once(root: Path, base: Path, label: str, split: int, threads: int) -> tuple[Path, dict]:
    out, tmp, stash = base / label / "out", base / label / "tmp", base / label / "stash"
    for d in (tmp, stash):
        d.mkdir(parents=True)
    w = Step0(split, stash)
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(cluster.subprocess, "run", w)
        cluster.run(root, REL, V, ["S0"], threads=threads, tmp=tmp, out=out, mode=MODE)
    assert len(w.seen) == 1, f"{label}: NR50 step 0's prefilter ran {len(w.seen)} times"
    m = w.seen[0]
    assert m["steps"] and {s[1] for s in m["steps"]} == {split}, f"{label}: log steps {m['steps']}, asked {split}"
    return out, m


# --- comparisons ---------------------------------------------------------------------------------------------------


def files(out: Path) -> dict[str, str]:
    return {p.relative_to(out).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(out.rglob("*")) if p.is_file()}


def membership(out: Path, level: str) -> tuple[dict[bytes, bytes], dict[bytes, bytes]]:
    t = pa.concat_tables(pq.read_table(f, columns=["member_uid", "level", "cluster_uid", "rep_uid"])
                         for f in sorted((out / f"l2/cluster_member/release={REL}").glob("*.parquet")))
    rows = [r for r in t.to_pylist() if r["level"] == level]
    return {r["member_uid"]: r["cluster_uid"] for r in rows}, {r["member_uid"]: r["rep_uid"] for r in rows}


def compare_members(a: Path, b: Path) -> dict:
    res = {}
    for level in ("nr90", "nr50"):
        ca, ra = membership(a, level)
        cb, rb = membership(b, level)
        assert ca.keys() == cb.keys()
        ua, ub = set(ca.values()), set(cb.values())
        same = len(ua & ub)
        res[level] = {"members": len(ca), "clusters_a": len(ua), "clusters_b": len(ub), "same_member_set": same,
                      "same_share": round(same / len(ua), 6),
                      "members_in_changed_cluster": sum(1 for m in ca if ca[m] != cb[m]),
                      "rep_changed": sum(1 for m in ra if ra[m] != rb[m])}
    return res


def _targets(entry: bytes) -> frozenset:
    return frozenset(line.split(b"\t", 1)[0] for line in entry.rstrip(b"\0").split(b"\n") if line)


def compare_entries(a: Path, b: Path) -> dict:
    """Prefilter databases `a` and `b` (same keys, in key order): entries, hits, entries with another target set and
    entries with other bytes (B-37's `pfcmp`)."""
    n = diff_set = diff_bytes = hits_a = hits_b = 0
    for (ka, ea), (kb, eb) in zip(cluster.db_entries(a), cluster.db_entries(b), strict=True):
        assert ka == kb
        ta, tb = _targets(ea), _targets(eb)
        n += 1
        hits_a += len(ta)
        hits_b += len(tb)
        diff_set += ta != tb
        diff_bytes += ea != eb
    return {"entries": n, "hits_a": hits_a, "hits_b": hits_b, "other_target_set": diff_set, "other_bytes": diff_bytes}


# --- 1. what the releases recorded ---------------------------------------------------------------------------------


def test_b92_recorded_prefilter_records():
    base = ROOT / "l2/cluster_plan"
    if not base.is_dir():
        pytest.skip(f"no {base}")
    n = 0
    for rel_dir in sorted(base.glob("release=*")):
        rel = rel_dir.name.split("=", 1)[1]
        for cut_f in sorted(rel_dir.glob("cluster.*.prefilter.cut.json")):
            call = cut_f.name[: -len(".cut.json")]
            doc = json.loads(cut_f.read_text())
            parts = doc.get("parts") or []
            runs = []
            for rf in sorted((ROOT / "runs" / f"stage={rel}").glob(f"{call}*.json")):
                if rf.name.endswith((".publishing.json", ".peak.json")) or ".cut." in rf.name:
                    continue
                try:
                    r = json.loads(rf.read_text())
                except (OSError, ValueError):
                    continue
                runs.append({k: r.get(k) for k in ("step", "threads", "cpu_min", "wall_s", "peak_rss_bytes",
                                                   "peak_rss_source", "host", "mem_cap")})
            emit("recorded", release=rel, call=call, parts=len(parts),
                 targets=sum(p.get("keys") or 0 for p in parts), residues=sum(p.get("units") or 0 for p in parts),
                 one_process="one_process" in doc, runs=runs)
            n += 1
    emit("recorded_done", calls=n)


# --- 2. membership ---------------------------------------------------------------------------------------------------


def _membership(root: Path, base: Path, name: str) -> None:
    runs = {"u": (1, 2), "u.t4": (1, 4), **{f"s{n}": (n, 2) for n in SPLITS}, "s4.t1": (4, 1), "s4.t4": (4, 4)}
    outs, meas = {}, {}
    for label, (split, threads) in runs.items():
        outs[label], meas[label] = cluster_once(root, base, label, split, threads)
        emit("step0", input=name, run=label, split=split, threads=threads, **meas[label])
    # determinism: a fixed N gives the same bytes at any thread count; so does the unsplit call
    assert files(outs["u"]) == files(outs["u.t4"])
    for label in ("s4.t1", "s4.t4"):
        assert files(outs["s4"]) == files(outs[label]), f"{name}: {label} differs from s4 (2 threads)"
    for n in SPLITS:
        e = compare_entries(base / "u" / "stash" / "pref_step0", base / f"s{n}" / "stash" / "pref_step0")
        c = compare_members(outs["u"], outs[f"s{n}"])
        emit("against_unsplit", input=name, split=n, entries=e, members=c)
        assert c["nr90"]["members_in_changed_cluster"] == 0  # hybrid-b1's NR90 has no prefilter
    for a, b in ((2, 4), (4, 8), (2, 8)):
        emit("between_splits", input=name, a=a, b=b, members=compare_members(outs[f"s{a}"], outs[f"s{b}"]),
             entries=compare_entries(base / f"s{a}" / "stash" / "pref_step0", base / f"s{b}" / "stash" / "pref_step0"))


def test_b92_membership_constructed(tmp_path):
    seqs = dense_proteins()
    rows = sorted((ids.protein_uid(s), s) for s in seqs)
    emit("input", input="constructed", proteins=len(rows), residues=sum(len(s) for _, s in rows))
    _membership(write_protein_seq(tmp_path / "root", rows), tmp_path, "constructed")


def test_b92_membership_s1_sample(tmp_path):
    fs = s1_files()
    if fs is None:
        pytest.skip(f"no readable stage S1 protein_seq under {ROOT}")
    rows = list(s1_proteins(fs, SAMPLE))
    emit("input", input=f"s1_first_{len(rows)}", proteins=len(rows), residues=sum(len(s) for _, s in rows))
    _membership(write_protein_seq(tmp_path / "root", rows), tmp_path, f"s1_first_{len(rows)}")


# --- 3. memory of the prefilter alone ----------------------------------------------------------------------------------


def test_b92_memory_prefilter_alone(tmp_path):
    fs = s1_files()
    if fs is None:
        pytest.skip(f"no readable stage S1 protein_seq under {ROOT}")
    handles = {m: open(tmp_path / f"in_{m}.faa", "w") for m in MEM_SIZES}
    got, residues = 0, {m: 0 for m in MEM_SIZES}
    try:
        for i, (u, s) in enumerate(s1_proteins(fs, max(MEM_SIZES))):
            for m, fh in handles.items():
                if i < m:
                    fh.write(f">{u.hex()}\n{s}\n")
                    residues[m] += len(s)
            got = i + 1
    finally:
        for fh in handles.values():
            fh.close()
    if got < max(MEM_SIZES):
        pytest.skip(f"stage S1 has {got:,} proteins, fewer than {max(MEM_SIZES):,}")
    sizes, big = list(MEM_SIZES), max(MEM_SIZES)
    for m in sizes:
        _REAL_RUN(["mmseqs", "createdb", f"in_{m}.faa", f"db_{m}", "--dbtype", "1", "--shuffle", "0", "-v", "1"],
                  cwd=tmp_path, check=True)
    argv0 = list(cluster._prefilter("DB", "PF", "1", "0", "0", "0"))  # NR50 step 0's settings (`cluster.workflow`)
    plan = ([(m, 1, 4) for m in sizes if m != big] + [(big, 1, t) for t in (1, 2, 4, 8)]
            + [(big, n, 4) for n in SPLITS])
    keep = {(big, n, 4) for n in (1, *SPLITS)}
    for m, n, t in plan:
        out = f"pf_{m}_{n}_{t}"
        argv = [x if x not in ("DB", "PF") else (f"db_{m}" if x == "DB" else out) for x in with_split(argv0, n)]
        r = run_measured(["mmseqs", *argv, "-v", "3", "--threads", str(t)], tmp_path, tmp_path / f"{out}.log")
        emit("prefilter_alone", proteins=m, residues=residues[m], split=n, threads=t, **r)
        assert r["steps"] and {s[1] for s in r["steps"]} == {n}
        if (m, n, t) not in keep:
            for f in tmp_path.glob(out + "*"):
                if f.is_file() and not f.name.endswith(".log"):
                    f.unlink()
    for n in SPLITS:
        emit("alone_against_unsplit", proteins=big, split=n,
             entries=compare_entries(tmp_path / f"pf_{big}_1_4", tmp_path / f"pf_{big}_{n}_4"))
