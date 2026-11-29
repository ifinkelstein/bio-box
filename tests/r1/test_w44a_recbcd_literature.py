"""Ring R1: synthetic-fixture unit tests for card W-44a (`scripts/orchestrator/w44a_recbcd_literature.py`; DEC-94).

Builds 100% synthetic JSON and Markdown fixtures in `tmp_path` (never referencing top-level repo files outside
`scripts/` per `tests/r0/test_image_files.py`). Every test runs under both the normal PATH and a tools-hidden
PATH (`/usr/bin:/bin`).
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

pytestmark = pytest.mark.covers("W-44a")

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "orchestrator" / "w44a_recbcd_literature.py"


def _load_mod():
    if not SCRIPT.is_file():
        raise FileNotFoundError(f"missing script under test: {SCRIPT}")
    spec = importlib.util.spec_from_file_location("w44a_recbcd_literature", SCRIPT)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["w44a_recbcd_literature"] = mod
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(params=["normal-path", "tools-hidden"], autouse=True)
def path_mode(request, monkeypatch):
    if request.param == "tools-hidden":
        monkeypatch.setenv("PATH", "/usr/bin:/bin")
    return request.param


def _make_primary_work(
    work_key: str,
    *,
    ref_nums: list[int],
    openalex_id: str,
    doi: str,
    pmid: str,
    pmcid: str,
    category: str,
    year: int = 2025,
    cited_by_count: int = 40,
    preprint_version: dict[str, Any] | None = None,
) -> dict[str, Any]:
    entry: dict[str, Any] = {
        "work_key": work_key,
        "preprint_ref_numbers": ref_nums,
        "title": f"Synthetic Primary Study {work_key}",
        "authors": "Alpha A, Beta B, Gamma C",
        "year": year,
        "venue": "Synthetic Molecular Biology",
        "doi": doi,
        "pmid": pmid,
        "pmcid": pmcid,
        "openalex_id": openalex_id,
        "category": category,
        "mechanistic_summary": "Dissects DNA-end helicase-nuclease unwinding coupled to HExxH anti-sigma cleavage.",
        "relevance_to_biobox": "Defines modular seed HMM boundaries and active-site motif invariants for W-44.",
        "cited_by_count": cited_by_count,
        "cited_by_label": "*measured* (2026-11-29, OpenAlex API https://api.openalex.org/works)",
    }
    if preprint_version is not None:
        entry["preprint_version"] = preprint_version
    return entry


def _make_related_work(
    work_key: str,
    *,
    openalex_id: str,
    doi: str,
    pmid: str,
    pmcid: str,
    category: str,
    related_to_keys: list[str],
    year: int = 2024,
    cited_by_count: int = 75,
) -> dict[str, Any]:
    return {
        "work_key": work_key,
        "title": f"Synthetic Related Study {work_key}",
        "authors": "Delta D, Epsilon E",
        "year": year,
        "venue": "Synthetic Comparative Genomics",
        "doi": doi,
        "pmid": pmid,
        "pmcid": pmcid,
        "openalex_id": openalex_id,
        "category": category,
        "related_to_keys": related_to_keys,
        "mechanistic_summary": "Establishes bidirectional seed-and-walk neighborhood enrichment and NOGD grammar.",
        "relevance_to_biobox": "Calibrates species-rep hypergeometric null models over token_postings and contig_tapes.",
        "cited_by_count": cited_by_count,
        "cited_by_label": "*measured* (2026-11-29, OpenAlex API https://api.openalex.org/works)",
    }


def _make_synthetic_bundle() -> tuple[dict[str, Any], str, str, str]:
    primaries = [
        _make_primary_work(
            "chambers_2026_cerberus",
            ref_nums=[],
            openalex_id="W9000000001",
            doi="10.64898/2026.10.31.763320",
            pmid="none (preprint/non-indexed)",
            pmcid="none (no PMC deposit as of 2026-11-29)",
            category="focal_preprint_and_corbett_whiteley_lineage",
            year=2026,
            cited_by_count=0,
        ),
        _make_primary_work(
            "makarova_2011_islands",
            ref_nums=[3],
            openalex_id="W9000000002",
            doi="10.1128/jb.05535-11",
            pmid="21908672",
            pmcid="PMC3209199",
            category="comparative_genomics_and_defense_island_methodology",
            year=2011,
            cited_by_count=650,
        ),
        _make_primary_work(
            "jia_2019_adnab",
            ref_nums=[38],
            openalex_id="W9000000003",
            doi="10.1073/pnas.1913546116",
            pmid="31740615",
            pmcid="PMC6900571",
            category="dna_repair_helicase_nuclease_machines_and_homologs",
            year=2019,
            cited_by_count=48,
        ),
        _make_primary_work(
            "lau_2022_capp_caph",
            ref_nums=[15],
            openalex_id="W9000000004",
            doi="10.15252/embj.2022111540",
            pmid="35912867",
            pmcid="PMC9574746",
            category="dna_damage_transcriptional_regulators_and_ecf_proteolysis",
            year=2022,
            cited_by_count=59,
            preprint_version={
                "doi": "10.1101/2022.04.15.488500",
                "pmid": "none (preprint/non-indexed)",
                "pmcid": "none (no PMC deposit as of 2026-11-29)",
                "openalex_id": "W9000000099",
                "cited_by_count": 4,
                "cited_by_label": "*measured* (2026-11-29, OpenAlex API https://api.openalex.org/works)",
            },
        ),
        _make_primary_work(
            "nagy_2026_triggers",
            ref_nums=[29],
            openalex_id="W9000000005",
            doi="10.1038/s41564-025-02239-6",
            pmid="41500005",
            pmcid="none (no PMC deposit as of 2026-11-29)",
            category="phage_anti_recbcd_inhibitors_and_repair_guard_immunity",
            year=2026,
            cited_by_count=12,
        ),
        _make_primary_work(
            "ye_2026_bub",
            ref_nums=[22],
            openalex_id="W9000000006",
            doi="10.1038/s41594-025-01696-1",
            pmid="41600006",
            pmcid="PMC12600006",
            category="regulated_effectors_ubiquitin_cbass_and_abortive_infection",
            year=2026,
            cited_by_count=9,
        ),
    ]

    related = [
        _make_related_work(
            "burroughs_aravind_2020_conflict",
            openalex_id="W9100000001",
            doi="10.1093/nar/gkaa222",
            pmid="32313922",
            pmcid="PMC7319576",
            category="comparative_genomics_and_defense_island_methodology",
            related_to_keys=["chambers_2026_cerberus", "makarova_2011_islands"],
            year=2020,
            cited_by_count=140,
        ),
        _make_related_work(
            "millman_2020_retron_ec48",
            openalex_id="W9100000002",
            doi="10.1016/j.cell.2020.09.065",
            pmid="33157039",
            pmcid="PMC8026001",
            category="phage_anti_recbcd_inhibitors_and_repair_guard_immunity",
            related_to_keys=["chambers_2026_cerberus", "nagy_2026_triggers"],
            year=2020,
            cited_by_count=410,
        ),
        _make_related_work(
            "wilkinson_2016_gam_recbcd",
            openalex_id="W9100000003",
            doi="10.7554/elife.22963",
            pmid="28009254",
            pmcid="PMC5215072",
            category="dna_repair_helicase_nuclease_machines_and_homologs",
            related_to_keys=["chambers_2026_cerberus", "jia_2019_adnab"],
            year=2016,
            cited_by_count=95,
        ),
    ]

    controls = {
        "positive_controls": [
            {
                "control_id": "pos_vp_s082_cerabc",
                "role": "positive",
                "system_type": "Cerberus_TypeII_Bub",
                "organism": "Vibrio parahaemolyticus S082",
                "accession_or_img_id": "IMG:2662261618..2662261620",
                "proteins_or_genes": ["CerA (263 aa)", "CerB (192 aa)", "CerC (1171 aa)"],
                "expected_behavior": "Recovered with PF04545 + CerB + PF06114-PF13361-PF12705 upstream of Type II Bub.",
                "provenance_label": "*published* (Chambers et al. 2026 Table S2, Table S7)",
            },
            {
                "control_id": "pos_ecoli_esbl60_cerabc",
                "role": "positive",
                "system_type": "Cerberus_TypeII_Bub",
                "organism": "Escherichia coli ESBL60",
                "accession_or_img_id": "WP_341816446.1 / WP_002431130.1 / WP_000185033.1",
                "proteins_or_genes": ["CerA", "CerB", "CerC (1139 aa; PDB 38IU, 38JA)"],
                "expected_behavior": "Cryo-EM reference monomer recovered with inactivated PD-(D/E)xK (D1015/R1029/R1031) and 4Fe-4S.",
                "provenance_label": "*published* (Chambers et al. 2026 Fig. 3, Table S3, Table S7)",
            },
        ],
        "negative_controls": [
            {
                "control_id": "neg_ecoli_k12_recbcd",
                "role": "negative",
                "system_type": "Housekeeping_RecBCD",
                "organism": "Escherichia coli K-12 MG1655",
                "accession_or_img_id": "NC_000913.3 (RecB/RecC/RecD; PDB 3K70)",
                "proteins_or_genes": ["recC", "ptrA", "recB", "recD"],
                "expected_behavior": "Classified as core housekeeping heterotrimer (>95% species penetrance, lacks HExxH and CerAB).",
                "provenance_label": "*published* (Chambers et al. 2026 Fig. 1G, Fig. 5D)",
            },
            {
                "control_id": "neg_msmeg_adnab",
                "role": "negative",
                "system_type": "Housekeeping_AdnAB",
                "organism": "Mycolicibacterium smegmatis",
                "accession_or_img_id": "PDB:6PPJ / PDB:6PPU",
                "proteins_or_genes": ["adnA", "adnB"],
                "expected_behavior": "Classified as two-subunit active DSB repair complex with intact AdnA PD-(D/E)xK catalytic triad.",
                "provenance_label": "*published* (Chambers et al. 2026 Fig. 3H, Fig. 5B,E)",
            },
        ],
    }

    hypotheses = [
        {
            "hypothesis_id": "H1",
            "title": "Non-orthologous DNA-repair sensor displacement upstream of CerAB/OrtAB",
            "biological_question": "Do AddAB, AdnAB, SbcCD, RecJQ, or Ku domains replace CerC/OrtC to trigger anti-sigma proteolysis?",
            "koonin_makarova_aravind_principle": "Bidirectional seed-and-walk Walk 2: non-orthologous gene displacement (NOGD) around conserved CerAB/OrtAB cores.",
            "biobox_tables_and_commands": [
                "bio-box search panel",
                "bio-box sql",
                "contig_tapes",
                "tape_tokens",
                "token_postings",
                "token_dict",
                "genome_dim",
            ],
            "statistical_test_and_null": "Species-rep-deduplicated (genome_dim.is_species_rep) hypergeometric enrichment with Benjamini-Hochberg FDR <= 0.01.",
            "falsification_criterion": "Falsified if zero non-CerC/OrtC repair families exceed permutation null enrichment adjacent to CerAB/OrtAB.",
        },
        {
            "hypothesis_id": "H2",
            "title": "Complementation and guard co-occurrence between Cerberus and host RecBCD/AddAB/AdnAB",
            "biological_question": "Does Cerberus co-occur specifically with Gam-vulnerable host RecBCD or also guard AddAB/AdnAB genomes?",
            "koonin_makarova_aravind_principle": "Phyletic profile epistasis and pangenome accessory-vs-core penetrance stratified by genome completeness.",
            "biobox_tables_and_commands": [
                "bio-box sql",
                "contig_dim",
                "genome_dim",
                "l1_domains",
                "member_cluster",
                "igr",
            ],
            "statistical_test_and_null": "Phylogenetically stratified (tax_order) Cochran-Mantel-Haenszel odds ratio on complete/mag_hq genomes.",
            "falsification_criterion": "Falsified if Cerberus presence is independent of host RecBCD/AddAB/AdnAB repertoire within orders (CMH p > 0.05).",
        },
    ]

    registry: dict[str, Any] = {
        "schema_version": 1,
        "card": "W-44a",
        "decision": "DEC-94",
        "target_campaign_card": "W-44",
        "target_release": "r26.12.2+",
        "measured_date": "2026-11-29",
        "sources_queried": [
            "https://api.openalex.org/works",
            "https://pmc.ncbi.nlm.nih.gov/tools/idconv/api/v1/articles/",
            "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/",
        ],
        "focal_preprint": {
            "title": "A RecBCD-like enzyme regulates expression of bacterial defense operons in response to DNA damage",
            "authors": "Lydia R. Chambers, Kishen M. Patel, Minheng Gong, Dwaipayan Basu, Elina Tian, Stephanie N. Ouderkirk, Yaya Zhou, Qiaozhen Ye, Brian Q. Pham, Tatiana V. Mishanina, Aaron T. Whiteley, Kevin D. Corbett",
            "doi": "10.64898/2026.10.31.763320",
            "posted_date": "2026-11-02",
            "pmid": "none (preprint/non-indexed)",
            "pmcid": "none (no PMC deposit as of 2026-11-29)",
            "openalex_id": "W9000000001",
            "cited_by_count": 0,
            "cited_by_label": "*measured* (2026-11-29, OpenAlex API https://api.openalex.org/works)",
            "pdf_bytes": 19300681,
            "pdf_sha256": "fccabfe8fcc051bc23c22691f00cde3192c8d48d030d088cbde1914281971378",
            "xlsx_bytes": 116326,
            "xlsx_sha256": "f6814e770ab406484adb19baf0c4a57fbdc5bbafd243ef2261af99638bd71d20",
            "pdb_ids": ["38IU", "38JA"],
            "emdb_ids": ["EMD-78844", "EMD-78849"],
            "supplement_summary": {
                "cerberus_operons_count": 520,
                "orthrus_operons_count": 400,
                "label": "*published* / *measured* from media-1.xlsx sheets (2026-11-29)",
            },
        },
        "summary_counts": {
            "primary_works_count": 6,
            "notable_related_works_count": 3,
            "category_counts": {
                "focal_preprint_and_corbett_whiteley_lineage": 1,
                "comparative_genomics_and_defense_island_methodology": 2,
                "dna_repair_helicase_nuclease_machines_and_homologs": 2,
                "dna_damage_transcriptional_regulators_and_ecf_proteolysis": 1,
                "phage_anti_recbcd_inhibitors_and_repair_guard_immunity": 2,
                "regulated_effectors_ubiquitin_cbass_and_abortive_infection": 1,
            },
            "positive_controls_count": 2,
            "negative_controls_count": 2,
            "hypotheses_count": 2,
            "label": "*derived* from verified W-44a registry entries (*measured* 2026-11-29 via OpenAlex + Europe PMC + NCBI)",
        },
        "primary_works": primaries,
        "notable_related_works": related,
        "control_loci": controls,
        "hypotheses": hypotheses,
    }

    md_lines = [
        "# Systematic Discovery of Cerberus / Orthrus / RecBCD-like DNA-Damage-Sensing Defense Regulators (`W-44a`, `DEC-94`)",
        "",
        "Target post-ingest corpus release: `r26.12.2+` (`DEC-95`).",
        "Counts carry `*published*`, `*measured*`, or `*derived*` provenance labels (`AGENTS.md` §6).",
        "",
        "## 1. Preprint & Supplement Dissection (`Cerberus` and `Orthrus`)",
        "- `chambers_2026_cerberus`: `10.64898/2026.10.31.763320`, `W9000000001`, PDB `38IU` / `38JA` (`EMD-78844`, `EMD-78849`).",
        "- Controls: `pos_vp_s082_cerabc`, `pos_ecoli_esbl60_cerabc`, `neg_ecoli_k12_recbcd`, `neg_msmeg_adnab`.",
        "- Compares `RecBCD`, `AddAB`, and `AdnAB` against monomeric `CerC` and `Orthrus` (`OrtABC`).",
        "",
        "## 2. Koonin / Makarova / Aravind Exhaustive Discovery Playbook",
        "- Step 0 (`DEC-96`): `Logan` / `Pebblescout` / `branchwater` / `MGnify` petabase contig enrichment staged as `LGCER1`.",
        "- Module-level domain decomposition (never whole-protein-only seeds).",
        "- Bidirectional seed-and-walk guilt-by-association cycles and non-orthologous gene displacement (`NOGD`).",
        "- Co-phylogeny tanglegram concordance of `CerA`/`CerB`/`CerC` vs downstream cargo swapping.",
        "",
        "## 3. Verified Literature & Citation Graph",
        "- `makarova_2011_islands`: `10.1128/jb.05535-11`, PMID `21908672`, `PMC3209199`, `W9000000002`",
        "- `jia_2019_adnab`: `10.1073/pnas.1913546116`, PMID `31740615`, `PMC6900571`, `W9000000003`",
        "- `lau_2022_capp_caph`: `10.15252/embj.2022111540` (preprint `10.1101/2022.04.15.488500`, `W9000000099`), PMID `35912867`, `PMC9574746`, `W9000000004`",
        "- `nagy_2026_triggers`: `10.1038/s41564-025-02239-6`, PMID `41500005`, `W9000000005`",
        "- `ye_2026_bub`: `10.1038/s41594-025-01696-1`, PMID `41600006`, `PMC12600006`, `W9000000006`",
        "- `burroughs_aravind_2020_conflict`: `10.1093/nar/gkaa222`, PMID `32313922`, `PMC7319576`, `W9100000001`",
        "- `millman_2020_retron_ec48`: `10.1016/j.cell.2020.09.065`, PMID `33157039`, `PMC8026001`, `W9100000002`",
        "- `wilkinson_2016_gam_recbcd`: `10.7554/elife.22963`, PMID `28009254`, `PMC5215072`, `W9100000003`",
        "",
        "## 4. Testable Bioinformatic Hypotheses (`H1`, `H2`)",
        "- `H1`: Non-orthologous sensor displacement.",
        "- `H2`: Host repair epistasis (`RecBCD` / `AddAB` / `AdnAB`).",
        "",
    ]
    discovery_md = "\n".join(md_lines)
    readme_md = (
        "# Planning\n\n"
        "| Design Note | Topic |\n"
        "|---|---|\n"
        "| [`design/recbcd_like_defense_discovery.md`](design/recbcd_like_defense_discovery.md) | Cerberus/Orthrus RecBCD-like defense discovery plan (`W-44a`, `DEC-94`) |\n"
    )
    tasks_md = (
        "### W-44 Full-corpus `Cerberus` / RecBCD-like repair-guard & DNA-damage-regulated defense discovery campaign (`DEC-94`, `DEC-96`) — **DEFERRED until genome collection pauses**\n"
        "**Future / Deferred Campaign (`M`)** · **DO NOT START until genome collection / rolling-release ingestion finishes (`DEC-94`)** · Depends: W-44a, target corpus release (`r26.12.2+`), `DEC-96`\n"
        "Step 0 (`CPU-0`): `Logan` (`logan50`) + petabase contig bait-and-enrich staged as `LGCER1`.\n"
        "See `planning/design/recbcd_like_defense_discovery.md` for full controls and multi-worker CPU+GPU workflow.\n"
    )
    return registry, discovery_md, readme_md, tasks_md


def test_zero_pii_url_builders_and_guardrails():
    """URL and header builders strictly obey AGENTS.md §8 and DEC-94 (zero PII, allowlisted HTTPS hosts only)."""
    mod = _load_mod()
    assert mod.MIN_PREPRINT_REFS >= 30
    assert mod.MIN_RELATED_WORKS >= 30
    assert mod.MIN_POSITIVE_CONTROLS >= 6
    assert mod.MIN_NEGATIVE_CONTROLS >= 4
    assert mod.MIN_HYPOTHESES >= 8

    u_work = mod.build_openalex_work_url("https://doi.org/10.64898/2026.10.31.763320")
    assert u_work.startswith("https://api.openalex.org/works/")
    assert "mailto" not in u_work and "@" not in u_work

    u_search = mod.build_openalex_search_url("RecBCD anti-sigma metallopeptidase", per_page=25, page=1)
    assert u_search.startswith("https://api.openalex.org/works?")
    mod.assert_zero_pii_url(u_search)

    u_cites = mod.build_openalex_citing_url("W1234567890", per_page=100, page=1)
    assert u_cites.startswith("https://api.openalex.org/works?")
    mod.assert_zero_pii_url(u_cites)

    u_pmc = mod.build_pmc_idconv_url(["35912867", "PMC9574746"])
    assert u_pmc.startswith("https://pmc.ncbi.nlm.nih.gov/tools/idconv/api/v1/articles/?")
    assert "tool=" not in u_pmc and "email=" not in u_pmc
    mod.assert_zero_pii_url(u_pmc)

    u_epmc = mod.build_epmc_search_url("DOI:10.15252/embj.2022111540")
    assert u_epmc.startswith("https://www.ebi.ac.uk/europepmc/webservices/rest/search?")
    mod.assert_zero_pii_url(u_epmc)

    u_esearch = mod.build_eutils_esearch_url("AdnAB helicase nuclease", retmax=20)
    assert u_esearch.startswith("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?")
    mod.assert_zero_pii_url(u_esearch)

    u_esum = mod.build_eutils_esummary_url(["35912867"])
    assert u_esum.startswith("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?")
    mod.assert_zero_pii_url(u_esum)

    headers = mod.anonymous_headers()
    mod.assert_zero_pii_headers(headers)

    bad_urls = [
        "https://api.openalex.org/works?filter=cites:W1&mailto=user@university.edu",
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id=1&email=test@utexas.edu",
        "https://pmc.ncbi.nlm.nih.gov/tools/idconv/api/v1/articles/?ids=PMC1&tool=bio-box",
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term=x&api_key=SECRET123",
        "https://api.openalex.org/works?search=finkelstein",
        "https://api.openalex.org/works?search=if2453",
        "http://api.openalex.org/works/W123",
        "https://unapproved.example.com/api/works",
    ]
    for bad in bad_urls:
        with pytest.raises(mod.LiteratureError):
            mod.assert_zero_pii_url(bad)

    with pytest.raises(mod.LiteratureError):
        mod.assert_zero_pii_headers({"User-Agent": "bio-box/1.0 (mailto:user@example.org)"})


def test_validate_registry_schema_controls_hypotheses_and_provenance():
    """Validator enforces identifier syntax, deduplication, r26.12.2+ release naming, controls, and bio-box SQL/CLI names."""
    mod = _load_mod()
    base_reg, _, _, _ = _make_synthetic_bundle()

    mod.validate_registry_data(
        base_reg,
        min_preprint_refs=6,
        min_related_works=3,
        min_positive_controls=2,
        min_negative_controls=2,
        min_hypotheses=2,
    )

    # Rejects outdated target_release (must use r26.12.2+ per DEC-95)
    bad_rel = copy.deepcopy(base_reg)
    bad_rel["target_release"] = "r26.11.4"
    with pytest.raises(mod.LiteratureError, match="r26.12.2"):
        mod.validate_registry_data(
            bad_rel,
            min_preprint_refs=6,
            min_related_works=3,
            min_positive_controls=2,
            min_negative_controls=2,
            min_hypotheses=2,
        )

    # Rejects ambiguous PMID/PMCID placeholders
    bad_pmcid = copy.deepcopy(base_reg)
    bad_pmcid["primary_works"][0]["pmcid"] = "N/A"
    with pytest.raises(mod.LiteratureError, match="pmcid"):
        mod.validate_registry_data(
            bad_pmcid,
            min_preprint_refs=6,
            min_related_works=3,
            min_positive_controls=2,
            min_negative_controls=2,
            min_hypotheses=2,
        )

    # Rejects unlabeled cited_by_label (AGENTS.md §6)
    bad_label = copy.deepcopy(base_reg)
    bad_label["notable_related_works"][0]["cited_by_label"] = "OpenAlex 2026-11-29"
    with pytest.raises(mod.LiteratureError, match="measured"):
        mod.validate_registry_data(
            bad_label,
            min_preprint_refs=6,
            min_related_works=3,
            min_positive_controls=2,
            min_negative_controls=2,
            min_hypotheses=2,
        )

    # Rejects duplicate DOI or OpenAlex W-ID across primary_works and notable_related_works
    dup_oa = copy.deepcopy(base_reg)
    dup_oa["notable_related_works"][0]["openalex_id"] = "W9000000002"
    with pytest.raises(mod.LiteratureError, match="openalex_id"):
        mod.validate_registry_data(
            dup_oa,
            min_preprint_refs=6,
            min_related_works=3,
            min_positive_controls=2,
            min_negative_controls=2,
            min_hypotheses=2,
        )

    # Rejects unknown related_to_keys reference
    bad_link = copy.deepcopy(base_reg)
    bad_link["notable_related_works"][0]["related_to_keys"] = ["nonexistent_work_key"]
    with pytest.raises(mod.LiteratureError, match="related_to_keys"):
        mod.validate_registry_data(
            bad_link,
            min_preprint_refs=6,
            min_related_works=3,
            min_positive_controls=2,
            min_negative_controls=2,
            min_hypotheses=2,
        )

    # Rejects invented / non-existent bio-box table or CLI subcommand in hypotheses
    bad_table = copy.deepcopy(base_reg)
    bad_table["hypotheses"][0]["biobox_tables_and_commands"] = ["slot_pairs_materialized"]
    with pytest.raises(mod.LiteratureError, match="biobox_tables_and_commands"):
        mod.validate_registry_data(
            bad_table,
            min_preprint_refs=6,
            min_related_works=3,
            min_positive_controls=2,
            min_negative_controls=2,
            min_hypotheses=2,
        )

    # Rejects control without provenance label
    bad_ctl = copy.deepcopy(base_reg)
    bad_ctl["control_loci"]["positive_controls"][0]["provenance_label"] = "Table S2"
    with pytest.raises(mod.LiteratureError, match="provenance_label"):
        mod.validate_registry_data(
            bad_ctl,
            min_preprint_refs=6,
            min_related_works=3,
            min_positive_controls=2,
            min_negative_controls=2,
            min_hypotheses=2,
        )


def test_markdown_parity_tasks_deferred_guard_and_cli(tmp_path: Path):
    """CLI `verify`, `summary`, and `query` enforce JSON<->Markdown parity, README indexing, and W-44 deferred state."""
    _load_mod()
    reg, discovery_md, readme_md, tasks_md = _make_synthetic_bundle()

    json_path = tmp_path / "recbcd_like_defense_literature.json"
    md_path = tmp_path / "recbcd_like_defense_discovery.md"
    readme_path = tmp_path / "README.md"
    tasks_path = tmp_path / "TASKS.md"

    json_path.write_text(json.dumps(reg, indent=2) + "\n", encoding="utf-8")
    md_path.write_text(discovery_md, encoding="utf-8")
    readme_path.write_text(readme_md, encoding="utf-8")
    tasks_path.write_text(tasks_md, encoding="utf-8")

    def _run(*extra_args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [sys.executable, str(SCRIPT), *extra_args],
            capture_output=True,
            text=True,
            check=False,
        )

    common_flags = (
        "--json",
        str(json_path),
        "--markdown",
        str(md_path),
        "--readme-md",
        str(readme_path),
        "--tasks-md",
        str(tasks_path),
        "--min-preprint-refs",
        "6",
        "--min-related-works",
        "3",
        "--min-positive-controls",
        "2",
        "--min-negative-controls",
        "2",
        "--min-hypotheses",
        "2",
    )

    ok = _run("verify", *common_flags)
    assert ok.returncode == 0, f"stderr={ok.stderr} stdout={ok.stdout}"
    assert "OK" in ok.stdout

    # Summary subcommand outputs deterministic counts
    s = _run("summary", "--json", str(json_path))
    assert s.returncode == 0, f"stderr={s.stderr}"
    s_data = json.loads(s.stdout)
    assert s_data["primary_works_count"] == 6
    assert s_data["notable_related_works_count"] == 3
    assert s_data["target_release"] == "r26.12.2+"

    # Query subcommand filters deterministically by category and work_key
    q = _run("query", "--json", str(json_path), "--key", "chambers_2026_cerberus")
    assert q.returncode == 0, f"stderr={q.stderr}"
    q_data = json.loads(q.stdout)
    assert q_data["primary_count"] == 1
    assert q_data["related_count"] == 3

    # Missing PMCID in discovery Markdown fails verify
    md_path.write_text(discovery_md.replace("PMC7319576", "PMC_MISSING"), encoding="utf-8")
    bad_md = _run("verify", *common_flags)
    assert bad_md.returncode == 1
    assert "PMC7319576" in bad_md.stderr
    md_path.write_text(discovery_md, encoding="utf-8")

    # Dropping DEFERRED guard or r26.12.2+ from W-44 in TASKS.md fails verify
    tasks_path.write_text("### W-44 Campaign\nActive now on r26.12.1\n", encoding="utf-8")
    bad_tasks = _run("verify", *common_flags)
    assert bad_tasks.returncode == 1
    assert "DEFERRED" in bad_tasks.stderr or "r26.12.2+" in bad_tasks.stderr
    tasks_path.write_text(tasks_md, encoding="utf-8")

    # Dropping Step 0 Logan / LGCER1 enrichment from W-44 in TASKS.md fails verify
    tasks_path.write_text(tasks_md.replace("LGCER1", "NO_STAGE"), encoding="utf-8")
    bad_step0 = _run("verify", *common_flags)
    assert bad_step0.returncode == 1
    assert "LGCER1" in bad_step0.stderr
    tasks_path.write_text(tasks_md, encoding="utf-8")

    # Dropping README.md link fails verify
    readme_path.write_text("# Planning\n\nNo link.\n", encoding="utf-8")
    bad_readme = _run("verify", *common_flags)
    assert bad_readme.returncode == 1
    assert "recbcd_like_defense_discovery.md" in bad_readme.stderr
