"""Card B-90: one override for every builder's DuckDB cap, `BIOBOX_DUCK_MEMORY_LIMIT` (`io.duck_memory_limit`).

`r26.12.1`'s train stopped in `dim.owner_problem` (`CREATE TEMP TABLE own AS SELECT DISTINCT ...` over the
`contig_index` of 56 stages, DuckDB out of memory under its fixed `2GB`). The release-wide steps cannot be bounded by
a stage as card B-89 bounded ingest, so the caps get one override, read in one place.

(a) the helper's rule; (b) a scan of `src/biobox`: a `memory_limit` set on a DuckDB connection without the helper
fails it, so a new module cannot bypass the override; (c) `contig_dim`, `genome_dim` and the tokens step's output are
byte-identical with the override and without it (the oracle: the default run), and the override reaches every
connection those steps open; (d) `dim.owner_problem` on a constructed release fails at a small cap (the default,
monkeypatched) and passes with the override; (e) `pod_run.sh`, `stage_driver.sh` and `release_train.sh` pass the
variable into the image, where `singularity exec --cleanenv` would drop it, and pass nothing when it is unset.
"""

from __future__ import annotations

import ast
import importlib.util
import re
import shutil
import subprocess
from pathlib import Path

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pytest

from biobox import dim
from biobox import io as bio
from biobox.l3 import tokens
from biobox.registry.schemas import table

pytestmark = pytest.mark.covers("B-90", "D-01", "K-02")

REPO = Path(__file__).resolve().parents[2]
SRC = REPO / "src" / "biobox"
POD_RUN = REPO / "scripts" / "pod_run.sh"
STAGE_DRIVER = REPO / "scripts" / "stress" / "build_stage_pod" / "stage_driver.sh"
RELEASE_TRAIN = REPO / "scripts" / "stress" / "build_stage_pod" / "release_train.sh"
ENV = "BIOBOX_DUCK_MEMORY_LIMIT"
REL = "rB90.1"

# (d): 2,000,000 contigs over 8 stages fail `owner_problem` at 64MB and pass at 128MB; 10,000 pass at 32MB (measured,
# wilkcomp02, 2026-12-10, this file's generator, planning/measurements/2026-12-10_b90_duck_memory.md)
BIG_STAGES, BIG_PER_STAGE, SMALL_CAP = 8, 250_000, "64MB"


# ---------------------------------------------------------------------------------------------------- (a) the rule


@pytest.mark.parametrize("value,want", [(None, "2GB"), ("", "2GB"), ("8GB", "8GB"), ("32GB", "32GB"),
                                        ("512MB", "512MB"), ("1GB", "1GB")])
def test_b90_helper_reads_the_variable_else_the_default(monkeypatch, value, want):
    if value is None:
        monkeypatch.delenv(ENV, raising=False)
    else:
        monkeypatch.setenv(ENV, value)
    assert bio.duck_memory_limit("2GB") == want


@pytest.mark.parametrize("value", ["8G", "8gb", "8 GB", " 8GB", "8GB ", "1.5GB", "0GB", "-1GB", "8GiB", "GB", "8",
                                   "8TB", "8KB", "80%"])
def test_b90_helper_refuses_a_value_that_is_not_a_duckdb_size(monkeypatch, value):
    monkeypatch.setenv(ENV, value)
    with pytest.raises(ValueError, match=ENV):
        bio.duck_memory_limit("2GB")


# ---------------------------------------------------------------------------------------------------- (b) the scan

# Connections whose `memory_limit` is not a fixed cap, so not the override's: the search exporter and the array
# reader scale theirs with their threads and the cgroup (card W-42), and `open_catalog` takes its caller's.
NOT_FIXED = {("search/export.py", "__enter__"), ("search/arrays.py", "_connect"), ("catalog.py", "open_catalog")}
_SQL_SET = re.compile(r"\b(SET|PRAGMA)\s+(GLOBAL\s+|SESSION\s+)?memory_limit\b", re.I)


def _io_aliases(tree: ast.Module) -> set[str]:
    """The names a module binds `biobox.io` to."""
    out = set()
    for n in ast.walk(tree):
        if isinstance(n, ast.ImportFrom) and n.module == "biobox":
            out |= {a.asname or a.name for a in n.names if a.name == "io"}
        elif isinstance(n, ast.Import):
            out |= {a.asname for a in n.names if a.name == "biobox.io" and a.asname}
    return out


def _through_helper(v: ast.expr, aliases: set[str]) -> bool:
    return (isinstance(v, ast.Call) and isinstance(v.func, ast.Attribute) and v.func.attr == "duck_memory_limit"
            and isinstance(v.func.value, ast.Name) and v.func.value.id in aliases)


def bypasses(source: str, rel: str) -> list[str]:
    """Every place in one module's source that sets DuckDB's `memory_limit` without `io.duck_memory_limit`."""
    tree = ast.parse(source)
    aliases = _io_aliases(tree)
    bad: list[str] = []

    def visit(node: ast.AST, fn: str) -> None:
        for child in ast.iter_child_nodes(node):
            name = child.name if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef)) else fn
            exempt = (rel, name) in NOT_FIXED
            if isinstance(child, ast.Call) and isinstance(child.func, ast.Attribute) and child.func.attr == "connect" \
                    and isinstance(child.func.value, ast.Name) and child.func.value.id == "duckdb":
                cfg = next((k.value for k in child.keywords if k.arg == "config"), None)
                # a dict literal, or a choice between dict literals (`{...} if threads else {}`)
                dicts = [cfg] if isinstance(cfg, ast.Dict) else [cfg.body, cfg.orelse] \
                    if isinstance(cfg, ast.IfExp) else []
                if cfg is not None and not exempt and not all(isinstance(d, ast.Dict) for d in dicts or [cfg]):
                    bad.append(f"{rel}:{child.lineno} ({name}): duckdb.connect with a config that is not a dict "
                               "literal (its memory_limit cannot be checked)")
                for d in (x for x in dicts if isinstance(x, ast.Dict)):
                    for k, v in zip(d.keys, d.values):
                        if k is None or (isinstance(k, ast.Constant) and k.value == "memory_limit"):
                            if not exempt and (k is None or not _through_helper(v, aliases)):
                                bad.append(f"{rel}:{child.lineno} ({name}): duckdb.connect sets memory_limit "
                                           f"without io.duck_memory_limit")
            if isinstance(child, ast.Assign) and not exempt:
                for t in child.targets:
                    if isinstance(t, ast.Subscript) and isinstance(t.slice, ast.Constant) \
                            and t.slice.value == "memory_limit" and not _through_helper(child.value, aliases):
                        bad.append(f"{rel}:{child.lineno} ({name}): a config's memory_limit set without "
                                   "io.duck_memory_limit")
            if isinstance(child, ast.Constant) and isinstance(child.value, str) and _SQL_SET.search(child.value) \
                    and not exempt:
                bad.append(f"{rel}:{child.lineno} ({name}): SQL sets memory_limit")
            visit(child, name)

    visit(tree, "<module>")
    return bad


def test_b90_the_scan_finds_a_bypass():
    """The scan's own check: each way of setting a cap without the helper is found, and the helper is accepted."""
    src = ("import duckdb\nfrom biobox import io\nfrom biobox import io as bio\n"
           "def a():\n    duckdb.connect(config={'threads': 1, 'memory_limit': '2GB'})\n"
           "def b(x):\n    duckdb.connect(config={'memory_limit': x})\n"
           "def c():\n    cfg = {}\n    cfg['memory_limit'] = '4GB'\n    duckdb.connect(config=cfg)\n"
           "def d(con):\n    con.execute(\"SET memory_limit = '1GB'\")\n"
           "def e():\n    duckdb.connect(config={**{'memory_limit': '1GB'}})\n"
           "def ok():\n    duckdb.connect(config={'memory_limit': io.duck_memory_limit('2GB')})\n"
           "    duckdb.connect(config={'memory_limit': bio.duck_memory_limit(LIMIT)})\n"
           "def f(t):\n    duckdb.connect(config={'memory_limit': '1GB'} if t else {})\n"
           "    duckdb.connect(config={'threads': t} if t else {})\n")
    found = bypasses(src, "x.py")
    assert [f.split(" ")[0] for f in found] == ["x.py:5", "x.py:7", "x.py:10", "x.py:11", "x.py:13", "x.py:15",
                                                "x.py:20"], found
    assert not bypasses("import duckdb\nfrom biobox import io\n"
                        "def f():\n    duckdb.connect(config={'memory_limit': io.duck_memory_limit('1GB')})\n", "y.py")


def test_b90_every_fixed_duckdb_cap_in_src_goes_through_the_helper():
    bad, n_helper = [], 0
    for f in sorted(SRC.rglob("*.py")):
        rel = f.relative_to(SRC).as_posix()
        text = f.read_text()
        bad += bypasses(text, rel)
        n_helper += text.count("duck_memory_limit(") if rel not in ("io.py", "search/export.py", "search/arrays.py") \
            else 0
    assert not bad, "\n".join(bad)
    assert n_helper >= 28, n_helper  # the 28 connections of the note's section 2


# ---------------------------------------------------------------------------------------------------- fixtures


def _uids(rng: np.random.Generator, n: int, width: int = 16) -> pa.Array:
    return pa.Array.from_buffers(pa.binary(width), n, [None, pa.py_buffer(rng.bytes(width * n))]).cast(pa.binary())


def _release(root: Path, n_stages: int, per_stage: int, seed: int = 90) -> list[str]:
    """`contig_index` and `genome_input` of `n_stages` stages of `per_stage` contigs, one genome each, written
    directly (each contig its stage's default variant): a release that `dim.owner_problem` accepts."""
    rng = np.random.default_rng(seed)
    ci, gi = table("contig_index"), table("genome_input")
    stages = [f"P{k:02d}" for k in range(n_stages)]
    for s in stages:
        cu = _uids(rng, per_stage)
        cu = cu.take(pc.sort_indices(cu))
        bio.write_table(pa.table({"contig_uid": cu, "raw_digest": _uids(rng, per_stage, 32),
                                  "contig_len": pa.array(rng.integers(1_000, 300_000, per_stage), pa.int64()),
                                  "is_default_variant": pa.array(np.ones(per_stage, bool))}).cast(ci.schema),
                        ci, root / ci.location / f"stage={s}" / "part-0.parquet")
        bio.write_table(pa.table({"contig_uid": cu, "genome_uid": _uids(rng, per_stage),
                                  "is_circular": pa.array(rng.random(per_stage) < 0.3),
                                  "kind": pa.array(["prokaryote"] * per_stage),
                                  "genetic_code": pa.array(np.full(per_stage, 11, np.uint8)),
                                  "assembly_quality": pa.array(["complete"] * per_stage)}).cast(gi.schema),
                        gi, root / gi.location / f"stage={s}" / "part-0.parquet")
    return stages


def _tree(d: Path) -> dict[str, bytes]:
    return {p.relative_to(d).as_posix(): p.read_bytes() for p in sorted(d.rglob("*")) if p.is_file()}


@pytest.fixture
def caps(monkeypatch):
    """The `memory_limit` of every DuckDB connection opened while the test runs."""
    seen: list[str] = []
    real = duckdb.connect

    def connect(*a, **kw):
        cfg = kw.get("config") or {}
        if "memory_limit" in cfg:
            seen.append(cfg["memory_limit"])
        return real(*a, **kw)

    monkeypatch.setattr(duckdb, "connect", connect)
    return seen


# ---------------------------------------------------------------------------------------------------- (c) bytes


def test_b90_dim_tables_are_byte_identical_with_the_override(tmp_path, monkeypatch, caps):
    root, scratch = tmp_path / "root", tmp_path / "scratch"
    scratch.mkdir()
    stages = _release(root, 3, 4_000)
    monkeypatch.delenv(ENV, raising=False)
    want = dim.run(root, REL, stages, tmp=scratch, out=tmp_path / "default")
    assert caps and "8GB" not in caps, caps
    caps.clear()
    monkeypatch.setenv(ENV, "8GB")
    got = dim.run(root, REL, stages, tmp=scratch, out=tmp_path / "override")
    assert caps and set(caps) == {"8GB"}, caps
    assert got == want and want["contigs"] == want["genomes"] == 12_000
    a, b = _tree(tmp_path / "default"), _tree(tmp_path / "override")
    assert any(k.startswith("dim/contig_dim/") for k in a) and any(k.startswith("dim/genome_dim/") for k in a), list(a)
    assert a == b


def _tokens_store():
    spec = importlib.util.spec_from_file_location("tokens_memory_for_b90",
                                                  REPO / "tests" / "r2" / "test_tokens_memory.py")
    tm = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(tm)
    return tm


def test_b90_tokens_are_byte_identical_with_the_override(tmp_path, monkeypatch, caps):
    tm = _tokens_store()
    monkeypatch.setattr(tm, "GROUPS", (("S0", 40, 300), ("S1", 60, 150)))  # 21,000 slots: card B-46's shape, smaller
    root, scratch = tmp_path / "root", tmp_path / "scratch"
    scratch.mkdir()
    _, stages = tm._synthetic(root)
    monkeypatch.delenv(ENV, raising=False)
    want = tokens.run(root, tm.REL, stages, producers=[tm.PRODUCER], tmp=scratch, out=tmp_path / "default")
    assert caps and "8GB" not in caps, caps
    caps.clear()
    monkeypatch.setenv(ENV, "8GB")
    got = tokens.run(root, tm.REL, stages, producers=[tm.PRODUCER], tmp=scratch, out=tmp_path / "override")
    assert caps and set(caps) == {"8GB"}, caps
    assert got == want and want["tokens"]["nr90"] > 0
    a, b = _tree(tmp_path / "default"), _tree(tmp_path / "override")
    assert any("/tape_tokens/" in k for k in a) and any("/token_dict/" in k for k in a), list(a)
    assert a == b


def test_b90_an_invalid_override_stops_a_builder_before_it_writes_its_tables(tmp_path, monkeypatch):
    root = tmp_path / "root"
    stages = _release(root, 1, 100)
    monkeypatch.setenv(ENV, "32G")
    with pytest.raises(ValueError, match=ENV):
        dim.run(root, REL, stages, tmp=tmp_path, out=tmp_path / "out")
    assert not (tmp_path / "out" / "dim").exists()


# ---------------------------------------------------------------------------------------------------- (d) the stop


def test_b90_owner_problem_fails_at_a_small_cap_and_passes_with_the_override(tmp_path, monkeypatch):
    """The `r26.12.1` stop, scaled down: the release-wide `DISTINCT` of `owner_problem` over 2,000,000 contigs runs
    out of DuckDB memory at a 64MB default (a 10,000-contig release passes at 32MB, so the failure grows with the
    release) and passes when the override raises the cap, the default unchanged."""
    root = tmp_path / "root"
    stages = _release(root, BIG_STAGES, BIG_PER_STAGE)
    monkeypatch.setattr(dim, "DUCK_MEMORY_LIMIT", SMALL_CAP)
    monkeypatch.delenv(ENV, raising=False)
    with pytest.raises(duckdb.OutOfMemoryException):
        dim.owner_problem(root, REL, stages, tmp=tmp_path)
    monkeypatch.setenv(ENV, "1GB")  # 23.6 s at 1GB, 1.4 GB peak (note, section 1)
    assert dim.owner_problem(root, REL, stages, tmp=tmp_path) is None


# ---------------------------------------------------------------------------------------------------- (e) scripts


def _exe(path: Path, body: str) -> None:
    path.write_text(body)
    path.chmod(0o755)


def _fake_host(tmp_path: Path) -> tuple[Path, Path]:
    """A PATH of fakes: `systemd-run` runs its command; `singularity exec` behaves as `--cleanenv`, so only its
    `--env` pairs reach the command; `python` (the image's) records the variable it sees and its arguments."""
    bindir, seen = tmp_path / "bin", tmp_path / "seen.txt"
    bindir.mkdir()
    for tool in ("bash", "sh", "sed", "mkdir", "dirname", "cat", "env", "paste", "head", "date"):
        real = shutil.which(tool)
        if real:
            (bindir / tool).symlink_to(real)
    _exe(bindir / "sha256sum", "#!/bin/sh\necho '0000000000000000000000000000000000000000000000000000000000000000  x'\n")
    _exe(bindir / "systemctl", "#!/bin/sh\nexit 0\n")
    _exe(bindir / "systemd-run", '#!/bin/sh\nwhile [ $# -gt 0 ]; do case "$1" in -p) shift 2 ;; -*) shift ;; '
                                 '*) break ;; esac; done\nexec "$@"\n')
    _exe(bindir / "nice", '#!/bin/sh\nshift 2\nexec "$@"\n')
    _exe(bindir / "singularity", '#!/bin/sh\n[ "$1" = exec ] && shift\nset -- "$@" --end--\nkeep=""\n'
                                 'while [ "$1" != --end-- ]; do case "$1" in --cleanenv) shift ;; '
                                 '--env) keep="$keep $2"; shift 2 ;; --bind) shift 2 ;; *) break ;; esac; done\n'
                                 'img=$1\nshift\nargs=""\nfor a in "$@"; do [ "$a" = --end-- ] || args="$args $a"; done\n'
                                 'exec env -i PATH="$PATH" $keep $args\n')
    _exe(bindir / "python", f'#!/bin/sh\n{{ echo "{ENV}=${{{ENV}-<unset>}}"; echo "args=$*"; }} > "{seen}"\n')
    return bindir, seen


def _pod_run(tmp_path: Path, bindir: Path, value: str | None) -> subprocess.CompletedProcess:
    prof = tmp_path / "profile.yaml"
    prof.write_text(f"mem_scope: 460G\nmax_threads_night: 72\nnice_monolithic: 0\ntmp: {tmp_path / 'tmp'}\n")
    sif = tmp_path / "fake.sif"
    sif.write_bytes(b"sif")
    env = {"PATH": str(bindir), "HOME": str(tmp_path)} | ({} if value is None else {ENV: value})
    return subprocess.run([str(bindir / "bash"), str(POD_RUN), "--profile", str(prof), "--image", str(sif),
                           "--env", "PYTHONPATH=/t/src", "--log", str(tmp_path / "u.log"), "b90-u", "build-stage",
                           "--root", "/r", "--stage", "S1"], env=env, capture_output=True, text=True)


def test_b90_pod_run_passes_the_override_to_build_stage_in_the_image(tmp_path):
    bindir, seen = _fake_host(tmp_path)
    res = _pod_run(tmp_path, bindir, "32GB")
    assert res.returncode == 0, res.stderr
    assert seen.read_text().splitlines() == [f"{ENV}=32GB", "args=-m biobox.cli build-stage --root /r --stage S1"]


def test_b90_pod_run_without_the_variable_passes_nothing(tmp_path):
    bindir, seen = _fake_host(tmp_path)
    for value in (None, ""):
        res = _pod_run(tmp_path, bindir, value)
        assert res.returncode == 0, res.stderr
        assert seen.read_text().splitlines()[0] == f"{ENV}=<unset>"


def test_b90_pod_run_refuses_an_invalid_override_before_launching(tmp_path):
    bindir, seen = _fake_host(tmp_path)
    res = _pod_run(tmp_path, bindir, "32G")
    assert res.returncode == 2 and ENV in res.stderr, (res.returncode, res.stderr)
    assert not seen.exists()


def _function(script: Path, name: str) -> str:
    m = re.search(rf"^{name}\(\) \{{.*?^\}}\n", script.read_text(), re.M | re.S)
    assert m, f"{script.name}: no function {name}"
    return m.group(0)


@pytest.mark.parametrize("script,fn", [(STAGE_DRIVER, "bb"), (RELEASE_TRAIN, "bb_ro")])
@pytest.mark.parametrize("value", ["32GB", None])
def test_b90_driver_helpers_pass_the_override_into_the_image(tmp_path, script, fn, value):
    """The drivers' short commands in the image (`bb`, `bb_ro`) see the variable when it is set and nothing when it
    is not; their build-stage and other units go through pod_run.sh (tests above), which inherits it."""
    bindir, seen = _fake_host(tmp_path)
    (tmp_path / "root").mkdir()
    body = (_function(script, fn) + f'ROOT="{tmp_path}/root"; REAL_ROOT="$ROOT"; PYPATH=/t/src; IMAGE=/fake.sif\n'
            f'PFAMDIR=""; STOR_RO=""; BACKUP_DIR=""; REALPROF="{tmp_path}/none.yaml"\n'
            f'{fn} cli build-stage --root /r\n')
    env = {"PATH": str(bindir)} | ({} if value is None else {ENV: value})
    res = subprocess.run([str(bindir / "bash"), "-c", body], env=env, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    assert seen.read_text().splitlines() == [f"{ENV}={value or '<unset>'}",
                                             "args=-m biobox.cli build-stage --root /r"]
