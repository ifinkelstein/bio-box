"""Ring R2: the NR50 step-0 one-process prefilter with the plan's fixed target split, run by MMseqs2 (card B-97,
DEC-116 (2)).

Clustering in parts in `hybrid-b1` of the constructed set of `test_cluster_split` (`synth_root`), with each part's own
k-mer table forced over the part budget so NR50 step 0 runs as one process (DEC-29), and the plan's option
`nr50_prefilter_split`:

- a fixed `N` gives byte-identical files, the `cluster_plan` records included, at `1` and `4` threads (AGENTS §4.3),
  at the ladder's `N` (`2` at this size) and at `N = 4` (the ladder stood in for);
- the cut record holds `N`, and the call ran `--split N --split-mode 0`;
- a clustering stopped after the cut and resumed without the option (and with the ladder now saying another `N`)
  runs the recorded `N`: its files are those of the build that never stopped;
- MMseqs2's log of a split prefilter passes `check_prefilter_log` for exactly its `N` and is refused for any other.

Needs `mmseqs` on PATH (the bio-box image); skipped otherwise (GitHub Actions has none).
"""

from __future__ import annotations

import importlib.util
import json
import shutil
from pathlib import Path

import pytest

from biobox.l1.genecall import GENE_CALL_VERSION as V
from biobox.l2 import cluster

pytestmark = [pytest.mark.r2, pytest.mark.covers("B-97", "DEC-116", "DEC-29"),
              pytest.mark.skipif(shutil.which("mmseqs") is None, reason="mmseqs not on PATH")]

REL = "rB97.1"
MODE = "hybrid-b1"
STEP0 = "cluster.nr50.11.prefilter"
DEC29 = {"part_cpu_min": 240.0, "rebuild_cpu_min": 300.0, "one_process_cpu_min_max": 20000.0}


def _by_path(name: str, file: str):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(file))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


b41 = _by_path("b41_for_b97", "test_cluster_split.py")


def _build(root: Path, base: Path, threads: int, **kw) -> Path:
    out = base / "out"
    cluster.run_split(root, REL, V, ["S0"], tmp=base / "tmp", out=out, threads=threads, mode=MODE, **DEC29, **kw)
    return out


def _records(out: Path) -> dict[str, dict]:
    return {p.name.removesuffix(".json"): json.loads(p.read_bytes())
            for p in sorted((out / b41.PLAN_RECORDS / f"release={REL}").glob("*.json"))}


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    base = tmp_path_factory.mktemp("b97")
    root = b41.synth_root(base / "root")
    outs = {}
    for t in (1, 4):
        outs[(2, t)] = _build(root, base / f"n2-t{t}", t, nr50_prefilter_split=True)
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(cluster, "prefilter_split", lambda residues: 4)
        for t in (1, 4):
            outs[(4, t)] = _build(root, base / f"n4-t{t}", t, nr50_prefilter_split=True)
    return {"root": root, "base": base, "outs": outs}


@pytest.mark.parametrize("n", [2, 4])
def test_b97_a_fixed_n_gives_the_same_files_at_1_and_4_threads(built, n):
    one, four = built["outs"][(n, 1)], built["outs"][(n, 4)]
    want = b41.tree(one, skip=None)
    assert {k.split("/")[1] for k in want if k.startswith("l2/cluster_member")} >= {"cluster_member",
                                                                                   "cluster_member_aln"}
    assert b41.tree(four, skip=None) == want
    recs = _records(one)
    assert recs[cluster.PLAN_STEP]["cut"] == {**DEC29, "nr50_prefilter_split": True}
    cut = recs[f"{STEP0}.cut"]
    assert cut["one_process"]["decision"] == "DEC-29" and cut["prefilter_split"]["n"] == n
    argv = recs[STEP0]["argv"]
    i = argv.index("--split")
    assert argv[i: i + 4] == ["--split", str(n), "--split-mode", "0"]
    assert argv == list(cluster.call_argv({c.name: c for c in cluster.calls(MODE)}[STEP0], cut))
    # no other call took a split
    for c in cluster.calls(MODE):
        rec = recs.get(c.name, {})
        if c.name != STEP0 and "argv" in rec:
            assert rec["argv"] == list(c.argv), c.name
        if c.split:
            assert ("prefilter_split" in recs[f"{c.name}.cut"]) == (c.name == STEP0)


def test_b97_a_resume_runs_the_recorded_n(built):
    """Stopped after step 0's cut (`N = 2` recorded), then resumed without the option while the ladder says 4."""
    base = built["base"] / "resume"
    out = base / "out"
    cluster.run_split(built["root"], REL, V, ["S0"], tmp=base / "tmp", out=out, threads=1, mode=MODE, until=STEP0,
                      **DEC29, nr50_prefilter_split=True)
    recs = _records(out)
    assert recs[f"{STEP0}.cut"]["prefilter_split"]["n"] == 2 and STEP0 not in recs
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(cluster, "prefilter_split", lambda residues: 4)
        cluster.run_split(built["root"], REL, V, ["S0"], tmp=base / "tmp", out=out, threads=1, mode=MODE, **DEC29)
    assert b41.tree(out, skip=None) == b41.tree(built["outs"][(2, 1)], skip=None)
    argv = _records(out)[STEP0]["argv"]
    assert argv[argv.index("--split") + 1] == "2"


def test_b97_the_log_check_refuses_a_split_other_than_n(built, tmp_path):
    files = cluster._protein_files(built["root"], V, ["S0"])
    assert cluster._write_fasta(files, tmp_path / "in.faa", tmp_path / "prot.parquet") > 1000
    log0 = tmp_path / "create.log"
    cluster._mm(tmp_path, log0, ("createdb", "in.faa", "db", "--dbtype", "1", "--shuffle", "0"), None)
    step0 = cluster.Call(STEP0, cluster._prefilter("db", "pf", "1", "0", "0", "0"))
    logs = {}
    for n in (1, 2, 4):
        argv = cluster.call_argv(step0, {"prefilter_split": {"n": n}} if n > 1 else None)
        argv = tuple(f"{a}{n}" if a == "pf" else a for a in argv)
        logs[n] = tmp_path / f"pf{n}.log"
        cluster._mm(tmp_path, logs[n], argv, 2)
    for n, log in logs.items():
        text = log.read_text()
        cluster.check_prefilter_log(text, STEP0, n)  # MMseqs2 split as asked
        for other in {1, 2, 4, 8} - {n}:
            with pytest.raises(ValueError, match=f"step 1 of {other}"):
                cluster.check_prefilter_log(text, STEP0, other)
