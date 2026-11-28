"""Ring R1: synthetic-fixture unit tests for card W-38f (`scripts/orchestrator/w38f_plm_citations.py`; DEC-90).

Builds 100% synthetic JSON and Markdown fixtures in `tmp_path` (never referencing top-level repo files outside
`scripts/`). Every test runs under both the normal PATH and a tools-hidden PATH (`/usr/bin:/bin`).
"""

from __future__ import annotations

import copy
import importlib.util
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest

pytestmark = pytest.mark.covers("W-38f")

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "orchestrator" / "w38f_plm_citations.py"


def _load_mod():
    if not SCRIPT.is_file():
        raise FileNotFoundError(f"missing script under test: {SCRIPT}")
    spec = importlib.util.spec_from_file_location("w38f_plm_citations", SCRIPT)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["w38f_plm_citations"] = mod
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(params=["normal-path", "tools-hidden"], autouse=True)
def path_mode(request, monkeypatch):
    if request.param == "tools-hidden":
        monkeypatch.setenv("PATH", "/usr/bin:/bin")
    return request.param


def _make_primary_work(
    seed_key: str,
    *,
    openalex_id: str,
    doi: str,
    pmid: str,
    pmcid: str,
    mechanism_category: str,
    year: int = 2025,
    cited_by_count: int = 42,
    preprint_version: dict[str, Any] | None = None,
) -> dict[str, Any]:
    entry: dict[str, Any] = {
        "seed_key": seed_key,
        "title": f"Synthetic Title for {seed_key}",
        "authors": "Alpha A, Beta B, Gamma C",
        "year": year,
        "venue": "Synthetic Journal",
        "doi": doi,
        "pmid": pmid,
        "pmcid": pmcid,
        "openalex_id": openalex_id,
        "code_or_weights_url": f"https://github.com/example/{seed_key}",
        "mechanism_category": mechanism_category,
        "model_and_architecture": {
            "backbone": "ESM2-150M frozen",
            "embedding_dim_or_alphabet": "640-dim mean-pooled",
            "pooling_or_alignment": "mean-pool + 5-fold LightGBM",
            "context_window": "+/-2 CDS (5 genes), 1022 aa truncation",
        },
        "training_and_holdout": {
            "training_corpus": "17,000 RefSeq prokaryotic genomes (*published*)",
            "positives_and_negatives": "15,000 DefenseFinder positives vs 186,000 housekeeping negatives (*published*)",
            "holdout_stringency": "MMseqs2 >30% AA ID and qcov >0.8 Louvain split (*published*)",
            "meets_biobox_lt20pct_id_and_egt10": False,
        },
        "discovery_strengths_and_blind_spots": {
            "strengths": "Separates defensive from housekeeping paralogs outside defense islands",
            "multi_domain_fusion_behavior": "Degrades via mean-pool dilution and 1022-aa hard truncation",
            "fragmented_contig_behavior": "Degrades on 1.5-5 kb contigs due to sentinel imputation and GC z-score",
            "circular_replicon_behavior": "Lacks origin wraparound across index 0 and N-1",
            "blind_spots": "Blind to non-coding RNAs; Gammaproteobacteria training skew",
        },
        "cited_by_count": cited_by_count,
        "cited_by_label": "*measured* (2026-11-28, OpenAlex API works endpoint)",
    }
    if preprint_version is not None:
        entry["preprint_version"] = preprint_version
    return entry


def _make_citing_work(
    openalex_id: str,
    *,
    doi: str,
    pmid: str,
    pmcid: str,
    cites_seeds: list[str],
    theme_category: str = "defense_system_discovery_and_validation",
    year: int = 2026,
    cited_by_count: int = 9,
) -> dict[str, Any]:
    return {
        "openalex_id": openalex_id,
        "doi": doi,
        "pmid": pmid,
        "pmcid": pmcid,
        "year": year,
        "title": f"Follow-on Citing Work {openalex_id}",
        "authors": "Delta D, Epsilon E",
        "venue": "Synthetic Methods",
        "theme_category": theme_category,
        "cites_seeds": cites_seeds,
        "cited_by_count": cited_by_count,
        "cited_by_label": "*measured* (2026-11-28, OpenAlex API filter=cites)",
        "relevance_to_biobox": "Validates edge-censored operon attention on short metagenomic contigs for W-38e.",
    }


def _make_synthetic_bundle() -> tuple[dict[str, Any], str, str, str]:
    primaries = [
        _make_primary_work(
            "seed_operon_2026",
            openalex_id="W1000000001",
            doi="10.1126/science.aaa0001",
            pmid="40000001",
            pmcid="PMC10000001",
            mechanism_category="mechanism_1_operon_pLM_tape",
            year=2026,
            cited_by_count=55,
            preprint_version={
                "doi": "10.1101/2025.01.01.000001",
                "pmid": "39000001",
                "pmcid": "PMC9900001",
                "openalex_id": "W1000000099",
                "cited_by_count": 18,
                "cited_by_label": "*measured* (2026-11-28, OpenAlex API works endpoint)",
            },
        ),
        _make_primary_work(
            "seed_glm_2024",
            openalex_id="W1000000002",
            doi="10.1038/s41467-024-00002-x",
            pmid="38000002",
            pmcid="PMC10000002",
            mechanism_category="mechanism_2_genomic_contig_LM",
            year=2024,
            cited_by_count=120,
        ),
        _make_primary_work(
            "seed_align_2023",
            openalex_id="W1000000003",
            doi="10.1093/bioinformatics/btad003",
            pmid="37000003",
            pmcid="PMC10000003",
            mechanism_category="mechanism_3_residue_matrix_alignment",
            year=2023,
            cited_by_count=85,
        ),
        _make_primary_work(
            "seed_3di_preprint_2025",
            openalex_id="W1000000004",
            doi="10.1101/2025.02.02.000004",
            pmid="none (preprint/non-indexed)",
            pmcid="none (no PMC deposit as of 2026-11-28)",
            mechanism_category="mechanism_4_3di_and_pooled_remote_homology",
            year=2025,
            cited_by_count=31,
        ),
    ]
    citing = [
        _make_citing_work(
            "W2000000001",
            doi="10.1038/s41587-025-00011-z",
            pmid="40100011",
            pmcid="PMC11100011",
            cites_seeds=["seed_operon_2026", "seed_glm_2024"],
            theme_category="operon_and_genomic_lm",
        ),
        _make_citing_work(
            "W2000000002",
            doi="10.1093/nar/gkaf022",
            pmid="40100022",
            pmcid="none (no PMC deposit as of 2026-11-28)",
            cites_seeds=["seed_align_2023", "seed_3di_preprint_2025"],
            theme_category="remote_homology_and_3di_alignment",
        ),
        _make_citing_work(
            "W2000000003",
            doi="10.1101/2026.03.03.000033",
            pmid="none (preprint/non-indexed)",
            pmcid="none (no PMC deposit as of 2026-11-28)",
            cites_seeds=["seed_operon_2026"],
            theme_category="viral_mge_bgc_discovery",
        ),
    ]
    registry = {
        "schema_version": 1,
        "card": "W-38f",
        "decision": "DEC-90",
        "measured_date": "2026-11-28",
        "sources_queried": [
            "https://api.openalex.org/works",
            "https://pmc.ncbi.nlm.nih.gov/tools/idconv/api/v1/articles/",
            "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/",
        ],
        "summary_counts": {
            "primary_works_count": 4,
            "notable_citing_works_count": 3,
            "mechanism_counts": {
                "mechanism_1_operon_pLM_tape": 1,
                "mechanism_2_genomic_contig_LM": 1,
                "mechanism_3_residue_matrix_alignment": 1,
                "mechanism_4_3di_and_pooled_remote_homology": 1,
            },
            "label": "*derived* from verified W-38f registry entries (measured 2026-11-28 via OpenAlex + Europe PMC + NCBI)",
        },
        "primary_works": primaries,
        "notable_citing_works": citing,
    }

    md_lines = [
        "# Verified pLM / gLM / 3Di Literature and OpenAlex Citation Graph (`W-38f`, `DEC-90`)",
        "",
        "## 1. Master Verified Identifier Table",
        "",
        "| Seed | DOI | PMID | PMCID | OpenAlex | Cites (*measured* 2026-11-28) |",
        "|---|---|---|---|---|---:|",
        "| `seed_operon_2026` | `10.1126/science.aaa0001` (preprint `10.1101/2025.01.01.000001`, `39000001`, `PMC9900001`, `W1000000099`) | `40000001` | `PMC10000001` | `W1000000001` | `55` |",
        "| `seed_glm_2024` | `10.1038/s41467-024-00002-x` | `38000002` | `PMC10000002` | `W1000000002` | `120` |",
        "| `seed_align_2023` | `10.1093/bioinformatics/btad003` | `37000003` | `PMC10000003` | `W1000000003` | `85` |",
        "| `seed_3di_preprint_2025` | `10.1101/2025.02.02.000004` | none (preprint/non-indexed) | none (no PMC deposit as of 2026-11-28) | `W1000000004` | `31` |",
        "",
        "## 2. Pipeline & Architectural Dissections by Mechanism",
        "",
        "Covers `mechanism_1_operon_pLM_tape`, `mechanism_2_genomic_contig_LM`, `mechanism_3_residue_matrix_alignment`, and `mechanism_4_3di_and_pooled_remote_homology`.",
        "",
        "## 3. OpenAlex Forward-Citation Landscape (`filter=cites:<W_ID>`)",
        "",
        "- `W2000000001` (`10.1038/s41587-025-00011-z`, PMID `40100011`, `PMC11100011`)",
        "- `W2000000002` (`10.1093/nar/gkaf022`, PMID `40100022`, none (no PMC deposit as of 2026-11-28))",
        "- `W2000000003` (`10.1101/2026.03.03.000033`, none (preprint/non-indexed))",
        "",
        "## 4. `bio-box` Discovery Campaign Decision Matrix",
        "",
        "- Prokaryotic reverse transcriptases (RTs), retrons, and DRTs",
        "- Defense islands and solitary MGE-borne antiphage systems",
        "- Giant and phage non-canonical RNA polymerases (RNAPs)",
        "- Viral dark matter (`H1`, `V1`, `V2`, `PHG2`)",
        "- Multi-domain fusions (`NACHT+effector`, `TniQ+nuclease`)",
        "",
    ]
    dossier_md = "\n".join(md_lines)
    remote_md = (
        "# Remote System Search\n\n"
        "See [`pLM_literature_and_citations.md`](pLM_literature_and_citations.md) for verified PMCIDs and OpenAlex citations.\n"
    )
    readme_md = (
        "# Planning\n\n"
        "| Design Note | Topic |\n"
        "|---|---|\n"
        "| [`design/pLM_literature_and_citations.md`](design/pLM_literature_and_citations.md) | Verified pLM/gLM/3Di bibliography and OpenAlex citation map (`DEC-90`) |\n"
    )
    return registry, dossier_md, remote_md, readme_md


def test_zero_pii_url_builders_and_guardrails():
    """URL and header builders strictly obey AGENTS.md §8 and DEC-90 (zero PII, allowlisted HTTPS hosts only)."""
    mod = _load_mod()
    assert mod.MIN_PRIMARY_WORKS == 18
    assert mod.MIN_CITING_WORKS >= 40

    u_work = mod.build_openalex_work_url("https://doi.org/10.1126/science.adv7924")
    assert u_work.startswith("https://api.openalex.org/works/")
    assert "mailto" not in u_work and "@" not in u_work

    u_cites = mod.build_openalex_citing_url("W1234567890", per_page=200, page=1)
    assert u_cites == (
        "https://api.openalex.org/works?filter=cites%3AW1234567890&per-page=200&page=1&sort=cited_by_count%3Adesc"
        if "%3A" in u_cites
        else "https://api.openalex.org/works?filter=cites:W1234567890&per-page=200&page=1&sort=cited_by_count:desc"
    )
    mod.assert_zero_pii_url(u_cites)

    u_pmc = mod.build_pmc_idconv_url(["38565538", "PMC10991518"])
    assert u_pmc.startswith("https://pmc.ncbi.nlm.nih.gov/tools/idconv/api/v1/articles/?")
    assert "tool=" not in u_pmc and "email=" not in u_pmc
    mod.assert_zero_pii_url(u_pmc)

    u_epmc = mod.build_epmc_search_url("DOI:10.1038/s41467-024-46947-9")
    assert u_epmc.startswith("https://www.ebi.ac.uk/europepmc/webservices/rest/search?")
    mod.assert_zero_pii_url(u_epmc)

    u_esum = mod.build_eutils_esummary_url(["38565538"])
    assert u_esum.startswith("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?")
    mod.assert_zero_pii_url(u_esum)

    headers = mod.anonymous_headers()
    mod.assert_zero_pii_headers(headers)

    # Every PII / credential / scheme / unapproved-host violation must raise CitationError
    bad_urls = [
        "https://api.openalex.org/works?filter=cites:W1&mailto=researcher@university.edu",
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id=1&email=test@utexas.edu",
        "https://pmc.ncbi.nlm.nih.gov/tools/idconv/api/v1/articles/?ids=PMC1&tool=bio-box",
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term=x&api_key=SECRET123",
        "https://api.openalex.org/works?search=finkelstein",
        "http://api.openalex.org/works/W123",
        "https://unapproved.example.com/api/works",
    ]
    for bad in bad_urls:
        with pytest.raises(mod.CitationError):
            mod.assert_zero_pii_url(bad)

    with pytest.raises(mod.CitationError):
        mod.assert_zero_pii_headers({"User-Agent": "bio-box/1.0 (mailto:user@example.org)"})


def test_validate_registry_enforces_schema_identifiers_dedup_and_labels():
    """Validator catches missing identifiers, unlabeled numbers, duplicate citing works, and broken seed links."""
    mod = _load_mod()
    base_reg, _, _, _ = _make_synthetic_bundle()

    # Valid synthetic registry passes when min thresholds match synthetic counts
    mod.validate_registry_data(base_reg, min_primary=4, min_citing=3)

    # OpenAlex-merged preprint sharing its own parent journal W-ID passes, but colliding with another seed fails
    merged_prep = copy.deepcopy(base_reg)
    merged_prep["primary_works"][0]["preprint_version"]["openalex_id"] = "W1000000001"
    mod.validate_registry_data(merged_prep, min_primary=4, min_citing=3)

    cross_prep = copy.deepcopy(base_reg)
    cross_prep["primary_works"][0]["preprint_version"]["openalex_id"] = "W1000000002"
    with pytest.raises(mod.CitationError, match="duplicate openalex_id"):
        mod.validate_registry_data(cross_prep, min_primary=4, min_citing=3)

    # Fails if below min_primary (e.g., default 18)
    with pytest.raises(mod.CitationError, match="primary_works"):
        mod.validate_registry_data(base_reg, min_primary=18, min_citing=3)

    # Ambiguous pmid / pmcid placeholders ("N/A", "") are rejected
    bad_pmcid = copy.deepcopy(base_reg)
    bad_pmcid["primary_works"][3]["pmcid"] = "N/A"
    with pytest.raises(mod.CitationError, match="pmcid"):
        mod.validate_registry_data(bad_pmcid, min_primary=4, min_citing=3)

    bad_pmid = copy.deepcopy(base_reg)
    bad_pmid["primary_works"][3]["pmid"] = "unknown"
    with pytest.raises(mod.CitationError, match="pmid"):
        mod.validate_registry_data(bad_pmid, min_primary=4, min_citing=3)

    # Unlabeled cited_by_label (AGENTS.md §6) is rejected
    bad_label = copy.deepcopy(base_reg)
    bad_label["primary_works"][0]["cited_by_label"] = "OpenAlex 2026-11-28"
    with pytest.raises(mod.CitationError, match="measured"):
        mod.validate_registry_data(bad_label, min_primary=4, min_citing=3)

    # Missing mechanism category coverage is rejected
    missing_mech = copy.deepcopy(base_reg)
    missing_mech["primary_works"][2]["mechanism_category"] = "mechanism_1_operon_pLM_tape"
    missing_mech["summary_counts"]["mechanism_counts"]["mechanism_1_operon_pLM_tape"] = 2
    missing_mech["summary_counts"]["mechanism_counts"]["mechanism_3_residue_matrix_alignment"] = 0
    with pytest.raises(mod.CitationError, match="mechanism"):
        mod.validate_registry_data(missing_mech, min_primary=4, min_citing=3)

    # Duplicate OpenAlex ID or case-insensitive DOI in notable_citing_works is rejected
    dup_citing = copy.deepcopy(base_reg)
    dup_entry = copy.deepcopy(dup_citing["notable_citing_works"][0])
    dup_entry["openalex_id"] = "W2000000099"
    dup_entry["doi"] = dup_entry["doi"].upper()
    dup_citing["notable_citing_works"].append(dup_entry)
    dup_citing["summary_counts"]["notable_citing_works_count"] = 4
    with pytest.raises(mod.CitationError, match="duplicate"):
        mod.validate_registry_data(dup_citing, min_primary=4, min_citing=3)

    # Primary seed duplicated inside notable_citing_works is rejected
    seed_collision = copy.deepcopy(base_reg)
    seed_collision["notable_citing_works"][0]["openalex_id"] = "W1000000002"
    with pytest.raises(mod.CitationError, match="primary_works"):
        mod.validate_registry_data(seed_collision, min_primary=4, min_citing=3)

    # Unknown seed_key in cites_seeds is rejected
    bad_seed_ref = copy.deepcopy(base_reg)
    bad_seed_ref["notable_citing_works"][0]["cites_seeds"] = ["nonexistent_seed"]
    with pytest.raises(mod.CitationError, match="cites_seeds"):
        mod.validate_registry_data(bad_seed_ref, min_primary=4, min_citing=3)

    # Summary count mismatch is rejected
    bad_sum = copy.deepcopy(base_reg)
    bad_sum["summary_counts"]["notable_citing_works_count"] = 999
    with pytest.raises(mod.CitationError, match="summary_counts"):
        mod.validate_registry_data(bad_sum, min_primary=4, min_citing=3)


def test_markdown_consistency_cross_refs_and_cli(tmp_path: Path):
    """CLI `verify` and `query` enforce JSON<->Markdown identifier parity, campaign coverage, and cross-links."""
    _load_mod()
    reg, dossier_md, remote_md, readme_md = _make_synthetic_bundle()

    json_path = tmp_path / "pLM_literature_and_citations.json"
    md_path = tmp_path / "pLM_literature_and_citations.md"
    remote_path = tmp_path / "pLM_remote_system_search.md"
    readme_path = tmp_path / "README.md"

    json_path.write_text(json.dumps(reg, indent=2) + "\n", encoding="utf-8")
    md_path.write_text(dossier_md, encoding="utf-8")
    remote_path.write_text(remote_md, encoding="utf-8")
    readme_path.write_text(readme_md, encoding="utf-8")

    def _run(*extra_args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [sys.executable, str(SCRIPT), *extra_args],
            capture_output=True,
            text=True,
            check=False,
        )

    ok = _run(
        "verify",
        "--json",
        str(json_path),
        "--markdown",
        str(md_path),
        "--remote-search-md",
        str(remote_path),
        "--readme-md",
        str(readme_path),
        "--min-primary",
        "4",
        "--min-citing",
        "3",
    )
    assert ok.returncode == 0, f"stderr={ok.stderr} stdout={ok.stdout}"
    assert "OK" in ok.stdout

    # Query subcommand filters deterministically by seed_key
    q = _run("query", "--json", str(json_path), "--seed", "seed_operon_2026")
    assert q.returncode == 0, f"stderr={q.stderr}"
    q_data = json.loads(q.stdout)
    assert [w["openalex_id"] for w in q_data["citing_works"]] == ["W2000000001", "W2000000003"]

    # Omitting a primary PMCID from Markdown fails verify
    md_path.write_text(dossier_md.replace("PMC10000002", "PMC_MISSING"), encoding="utf-8")
    bad_md_id = _run(
        "verify",
        "--json",
        str(json_path),
        "--markdown",
        str(md_path),
        "--remote-search-md",
        str(remote_path),
        "--readme-md",
        str(readme_path),
        "--min-primary",
        "4",
        "--min-citing",
        "3",
    )
    assert bad_md_id.returncode == 1
    assert "PMC10000002" in bad_md_id.stderr

    # Omitting a citing work OpenAlex ID from Markdown fails verify
    md_path.write_text(dossier_md.replace("W2000000002", "W_MISSING"), encoding="utf-8")
    bad_citing_md = _run(
        "verify",
        "--json",
        str(json_path),
        "--markdown",
        str(md_path),
        "--remote-search-md",
        str(remote_path),
        "--readme-md",
        str(readme_path),
        "--min-primary",
        "4",
        "--min-citing",
        "3",
    )
    assert bad_citing_md.returncode == 1
    assert "W2000000002" in bad_citing_md.stderr
    md_path.write_text(dossier_md, encoding="utf-8")

    # Dropping cross-reference link in README.md fails verify
    readme_path.write_text("# Planning\n\nNo link here.\n", encoding="utf-8")
    bad_readme = _run(
        "verify",
        "--json",
        str(json_path),
        "--markdown",
        str(md_path),
        "--remote-search-md",
        str(remote_path),
        "--readme-md",
        str(readme_path),
        "--min-primary",
        "4",
        "--min-citing",
        "3",
    )
    assert bad_readme.returncode == 1
    assert "pLM_literature_and_citations.md" in bad_readme.stderr
