"""Card R-27 (DEC-52, DEC-95, AGENTS §2, §5.1): planned post-r26.11.4 releases use December names.

Verifies that:
  (a) outside append-only `planning/DECISIONS.md`, card `R-27`'s own specification block in `planning/tasks/TASKS.md`,
      and the five preserved `.tsv` filenames `0[1-5]_r26.11.{6}_*.tsv`, zero UTF-8 text files in the repository carry
      the retired November release names (`r26.11.{5,6,7}`);
  (b) `planning/measurements/release_diversity.json` defines `r26.12.1` (24 stages matching DEC-85) and `r26.12.2`
      (7 stages), sets `ownership_release` to `"r26.12.1"`, and passes `scripts/plot_release_diversity.py check`;
  (c) `planning/measurements/2026-11-27_release_diversity/release_diversity.{svg,png}` render `r26.12.1` and `r26.12.2`
      with zero retired `r26.11.{5,6}` labels; and
  (d) `src/biobox/catalog.py`, synthetic multi-digit November parser tests (`r26.11.9`, `r26.11.10`, `r26.11.99`),
      append-only `planning/DECISIONS.md`, and existing filenames on disk remain untouched.
"""

from __future__ import annotations

import importlib.util
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.covers("R-27")

REPO = Path(__file__).resolve().parents[2]
PLOT_SCRIPT = REPO / "scripts" / "plot_release_diversity.py"
DIVERSITY_JSON = REPO / "planning" / "measurements" / "release_diversity.json"
DIVERSITY_DIR = REPO / "planning" / "measurements" / "2026-11-27_release_diversity"
DIVERSITY_SVG = DIVERSITY_DIR / "release_diversity.svg"
DIVERSITY_PNG = DIVERSITY_DIR / "release_diversity.png"
DECISIONS_MD = REPO / "planning" / "DECISIONS.md"

RET_5 = ".".join(("r26", "11", "5"))
RET_6 = ".".join(("r26", "11", "6"))
RET_7 = ".".join(("r26", "11", "7"))

RETIRED_RE = re.compile(r"r26\.11\.[567](?![0-9])")
PRESERVED_TSV_RE = re.compile(r"\b0[1-5]_r26\.11\.6_[A-Za-z0-9_]+\.tsv\b")
R27_CARD_BLOCK_RE = re.compile(r"^### R-27\b.*?(?=^### |^---\s*$|\Z)", flags=re.M | re.S)

SKIP_DIRS = frozenset(
    {
        ".git",
        ".venv",
        ".hypothesis",
        ".pytest_cache",
        "mutants",
        ".claude",
        "__pycache__",
        ".mypy_cache",
        ".ruff_cache",
    }
)
BINARY_SUFFIXES = frozenset(
    {
        ".png",
        ".jpg",
        ".jpeg",
        ".gif",
        ".pdf",
        ".parquet",
        ".gz",
        ".bz2",
        ".xz",
        ".zst",
        ".bgz",
        ".zip",
        ".tar",
        ".tgz",
        ".sif",
        ".duckdb",
        ".xlsx",
    }
)
SKIP_REL_PATHS = frozenset(
    {
        "planning/DECISIONS.md",
        "tests/r1/test_r27_december_release_names.py",
    }
)

PRESERVED_TOWER_TSVS = (
    "01_" + RET_6 + "_b6b_efetch_O4_WEIRD_MT.tsv",
    "02_" + RET_6 + "_batch6_rmd1.tsv",
    "03_" + RET_6 + "_b6b_efetch_O4_CRYP.tsv",
    "04_" + RET_6 + "_b6b_efetch_O4_PROT_MT.tsv",
    "05_" + RET_6 + "_b6b_efetch_O4_PROT_PT.tsv",
    "23_r26_11_6_asg1_fna.tsv",
    "24_r26_11_6_dsv70_prjna1244896.tsv",
    "25_r26_11_6_mgnify_nonhuman_reps.tsv",
    "26_r26_11_6_globdb_r232.tsv",
    "27_r26_11_6_gtdb_r232_delta.tsv",
)


@pytest.fixture(params=["normal-path", "tools-hidden"], autouse=True)
def path_mode(request, monkeypatch):
    if request.param == "tools-hidden":
        monkeypatch.setenv("PATH", "/usr/bin:/bin")
    return request.param


def _load_plot_mod():
    spec = importlib.util.spec_from_file_location("plot_release_diversity", PLOT_SCRIPT)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["plot_release_diversity"] = mod
    spec.loader.exec_module(mod)
    return mod


def scan_tree_for_retired_november_names(root: Path) -> list[str]:
    """Return `<relpath>:<lineno>: <match>` entries for any unexempted retired `r26.11.{5,6,7}` token under `root`."""
    hits: list[str] = []
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIRS)
        for fname in sorted(filenames):
            fpath = Path(dirpath) / fname
            if fpath.suffix.lower() in BINARY_SUFFIXES:
                continue
            rel = fpath.relative_to(root).as_posix()
            if rel in SKIP_REL_PATHS:
                continue
            try:
                text = fpath.read_bytes().decode("utf-8")
            except UnicodeDecodeError:
                continue
            if rel == "planning/tasks/TASKS.md":
                text = R27_CARD_BLOCK_RE.sub(lambda m: "\n" * m.group(0).count("\n"), text)
            for lineno, line in enumerate(text.splitlines(), start=1):
                masked = PRESERVED_TSV_RE.sub("", line)
                for m in RETIRED_RE.finditer(masked):
                    hits.append(f"{rel}:{lineno}: {m.group(0)}")
    return hits


def test_scanner_detects_forbidden_names_and_allows_exemptions(tmp_path: Path):
    (tmp_path / "planning" / "tasks").mkdir(parents=True)
    (tmp_path / "tests" / "r1").mkdir(parents=True)

    # Allowed exemptions: append-only DECISIONS.md, R-27's own card block, preserved 01..05 TSV filenames,
    # underscore identifiers, r26.11.4, and multi-digit synthetic parser test releases (r26.11.9, .10, .99).
    (tmp_path / "planning" / "DECISIONS.md").write_text(
        f"DEC-85 froze {RET_5}; DEC-95 shifted {RET_5}, {RET_6}, {RET_7}.\n",
        encoding="utf-8",
    )
    (tmp_path / "planning" / "tasks" / "TASKS.md").write_text(
        f"### W-44 Deferred\nDepends: target ({RET_6}+)\n\n"
        f"### R-27 Shift ({RET_5} -> r26.12.1, {RET_6} -> r26.12.2, {RET_7} -> r26.12.3)\n"
        f"Do: shift {RET_5} everywhere.\n\n"
        f"### Other Card\nClean r26.12.1 text.\n",
        encoding="utf-8",
    )
    (tmp_path / "allowed.txt").write_text(
        "\n".join(
            [
                "01_" + RET_6 + "_b6b_efetch_O4_WEIRD_MT.tsv",
                "02_" + RET_6 + "_batch6_rmd1.tsv",
                "23_r26_11_6_asg1_fna.tsv",
                "r26_11_5_ownership",
                "staged_r26_11_5",
                "r26.11.4",
                "r26.11.9",
                "r26.11.10",
                "r26.11.99",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    (tmp_path / "bad.json").write_text(
        json.dumps({"release": RET_5, "next": RET_7, "group": RET_5 + "_staged"}) + "\n",
        encoding="utf-8",
    )

    hits = scan_tree_for_retired_november_names(tmp_path)
    assert hits == [
        f"bad.json:1: {RET_5}",
        f"bad.json:1: {RET_7}",
        f"bad.json:1: {RET_5}",
        f"planning/tasks/TASKS.md:2: {RET_6}",
    ]


def test_zero_retired_november_release_names_across_repo():
    hits = scan_tree_for_retired_november_names(REPO)
    assert hits == [], f"found {len(hits)} unmigrated November release token(s); first 15: {hits[:15]}"


def test_release_diversity_json_and_check_use_december_releases():
    data = json.loads(DIVERSITY_JSON.read_text(encoding="utf-8"))
    release_ids = [r["id"] for r in data["releases"]]
    assert "r26.12.1" in release_ids
    assert "r26.12.2" in release_ids
    assert RET_5 not in release_ids
    assert RET_6 not in release_ids
    assert RET_7 not in release_ids

    stage_releases = [s["release"] for s in data["stages"]]
    assert stage_releases.count("r26.12.1") == 24
    assert stage_releases.count("r26.12.2") == 7
    assert RET_5 not in stage_releases
    assert RET_6 not in stage_releases

    assert data["ownership_release"] == "r26.12.1"
    assert (REPO / data["r26_11_5_ownership"]).is_file()

    sources = REPO.joinpath("sources.yaml")
    if sources.is_file():
        mod = _load_plot_mod()
        assert mod.data_problems(data) == []
        proc = subprocess.run(
            [
                sys.executable,
                str(PLOT_SCRIPT),
                "check",
                "--data",
                str(DIVERSITY_JSON),
                "--sources",
                str(sources),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 0, proc.stdout + proc.stderr
        assert "all pass" in proc.stdout


def test_release_diversity_rendered_figures_use_december_releases():
    assert DIVERSITY_SVG.is_file()
    svg = DIVERSITY_SVG.read_text(encoding="utf-8")
    assert "r26.12.1" in svg
    assert "r26.12.2" in svg
    assert RET_5 not in svg
    assert RET_6 not in svg

    assert DIVERSITY_PNG.is_file()
    png_bytes = DIVERSITY_PNG.read_bytes()
    assert png_bytes.startswith(b"\x89PNG\r\n\x1a\n")
    assert len(png_bytes) > 50_000


def test_synthetic_november_parser_tests_and_preserved_files_intact():
    catalog_text = (REPO / "src" / "biobox" / "catalog.py").read_text(encoding="utf-8")
    assert "r26.11.9" in catalog_text
    assert "r26.11.10" in catalog_text

    w37_r1 = (REPO / "tests" / "r1" / "test_w37_release_latest.py").read_text(encoding="utf-8")
    assert "r26.11.9" in w37_r1
    assert "r26.11.10" in w37_r1

    w37_r2 = (REPO / "tests" / "r2" / "test_w37_release_latest_world.py").read_text(encoding="utf-8")
    assert "r26.11.9" in w37_r2
    assert "r26.11.10" in w37_r2

    c54_r1 = (REPO / "tests" / "r1" / "test_c54_release_retire.py").read_text(encoding="utf-8")
    assert "r26.11.99" in c54_r1

    decisions = DECISIONS_MD.read_text(encoding="utf-8")
    assert "DEC-95" in decisions
    assert RET_5 in decisions

    tower_dir = REPO / "scripts" / "orchestrator" / "tower_jobs"
    for fname in PRESERVED_TOWER_TSVS:
        assert (tower_dir / fname).is_file(), fname
    assert (DIVERSITY_DIR / "r26_11_5_ownership.json").is_file()
    assert (REPO / "scripts" / "stress" / "build_stage_pod" / "a29_r26_11_5_chain.py").is_file()
