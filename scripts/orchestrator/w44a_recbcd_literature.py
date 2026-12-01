#!/usr/bin/env python3
"""Card W-44a (DEC-94, AGENTS.md §6, §8): validator, zero-PII URL builder, and CLI for Cerberus/RecBCD-like literature & discovery design.

Verifies:
  1. Zero-PII, anonymous HTTPS URL & header construction for OpenAlex, NCBI PMC ID Converter, Europe PMC REST, and
     NCBI E-utilities (`DEC-94`, `DEC-90`, `AGENTS.md` §8).
  2. Schema completeness, identifier syntax (`DOI`, `PMID`, `PMCID`, `OpenAlex W-ID`), explicit number provenance
     labels (`*measured*`, `*derived*`, `*published*`; `AGENTS.md` §6), category coverage, strict deduplication across
     `primary_works` and `notable_related_works`, positive/negative control loci, and Koonin/Makarova/Aravind-grounded
     hypotheses referencing real `bio-box` tables/macros/CLIs in `planning/design/recbcd_like_defense_literature.json`.
  3. Identifier/control/hypothesis parity and `r26.12.2+` release naming in `planning/design/recbcd_like_defense_discovery.md`,
     index link in `planning/README.md`, and deferred campaign invariants (`DEFERRED until genome collection pauses`,
     `DO NOT START`, `r26.12.2+`) on card `W-44` in `planning/tasks/TASKS.md`.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import urllib.parse
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_JSON = REPO_ROOT / "planning" / "design" / "recbcd_like_defense_literature.json"
DEFAULT_MD = REPO_ROOT / "planning" / "design" / "recbcd_like_defense_discovery.md"
DEFAULT_README_MD = REPO_ROOT / "planning" / "README.md"
DEFAULT_TASKS_MD = REPO_ROOT / "planning" / "tasks" / "TASKS.md"

MIN_PREPRINT_REFS = 35
MIN_RELATED_WORKS = 35
MIN_POSITIVE_CONTROLS = 6
MIN_NEGATIVE_CONTROLS = 4
MIN_HYPOTHESES = 8

FOCAL_PREPRINT_DOI = "10.64898/2026.10.31.763320"
FOCAL_PDF_BYTES = 19_300_681
FOCAL_PDF_SHA256 = "fccabfe8fcc051bc23c22691f00cde3192c8d48d030d088cbde1914281971378"
FOCAL_XLSX_BYTES = 116_326
FOCAL_XLSX_SHA256 = "f6814e770ab406484adb19baf0c4a57fbdc5bbafd243ef2261af99638bd71d20"

ALLOWED_CATEGORIES: tuple[str, ...] = (
    "focal_preprint_and_corbett_whiteley_lineage",
    "comparative_genomics_and_defense_island_methodology",
    "dna_repair_helicase_nuclease_machines_and_homologs",
    "dna_damage_transcriptional_regulators_and_ecf_proteolysis",
    "phage_anti_recbcd_inhibitors_and_repair_guard_immunity",
    "regulated_effectors_ubiquitin_cbass_and_abortive_infection",
)

ALLOWED_BIOBOX_IDENTIFIERS: frozenset[str] = frozenset(
    {
        # Registered Parquet tables & views (src/biobox/registry/schemas.py, src/biobox/catalog.py)
        "l0_manifest",
        "contig_occurrence",
        "contig_index",
        "seq_locator",
        "protein_seq",
        "igr",
        "genome_identity",
        "contig_member",
        "protein_occurrence",
        "l1_domains",
        "round_domains",
        "round_coverage",
        "l1_ncrna",
        "l1_crispr",
        "cluster_member",
        "cluster_member_aln",
        "contig_label",
        "member_cluster",
        "id_history",
        "search_run",
        "search_hit",
        "search_profile",
        "neighborhoods",
        "search_region",
        "ledger",
        "contig_tapes",
        "token_dict",
        "tape_tokens",
        "genome_input",
        "feature",
        "feature_protein",
        "contig_dim",
        "genome_dim",
        "tape_version_def",
        "release_def",
        "release_round",
        "token_postings",
        "test_run",
        "seq_shards",
        "domain_state",
        "genome_member",
        "catalog_info",
        "catalog_files",
        # Catalog SQL macros (src/biobox/catalog.py)
        "seq_get",
        "seq_slice",
        "seq_get_circular",
        "seq_raw",
        "revcomp",
        "protein_of",
        "slots_of",
        "domains_of",
        "token_of",
        "contig_dim_now",
        "genome_dim_now",
        "genomes_of",
        "tapes_of",
        "partners_of",
        "fusions_of",
        "token_rows",
        "pairs_of_contig",
        "catalog_release",
        # Search / panel / flank artifact names (src/biobox/search/panel.py, export.py, flanks.py)
        "models.parquet",
        "protein_hits.parquet",
        "orf_hits.parquet",
        "loci_summary.parquet",
        "unannotated_proteins.txt",
        "segments.faa",
        "dark_orf_meta.parquet",
        "igr_meta.parquet",
        "context_types.tsv",
        "conservation.tsv",
        # CLI subcommands (src/biobox/cli.py, GUIDE.md)
        "bio-box search hmm",
        "bio-box search panel",
        "bio-box search run",
        "bio-box search hits",
        "bio-box sql",
        "bio-box nbr",
        "bio-box nbr summarize",
        "bio-box nbr flanks",
        "bio-box seq",
        "bio-box find",
        "bio-box export proteins",
        "bio-box annotate round",
        "bio-box releases",
        "bio-box release verify",
        "bio-box results archive",
        "bio-box results list",
        "bio-box results get",
    }
)

ALLOWED_API_HOSTS: frozenset[str] = frozenset(
    {
        "api.openalex.org",
        "pmc.ncbi.nlm.nih.gov",
        "www.ebi.ac.uk",
        "eutils.ncbi.nlm.nih.gov",
    }
)

_FORBIDDEN_PII_SUBSTRINGS: tuple[str, ...] = (
    "mailto",
    "email=",
    "tool=",
    "api_key=",
    "apikey=",
    "ilya",
    "finkelstein",
    "if2453",
    "utexas",
    "bio-box",
    "biobox",
    "wilkcomp",
)

_KEY_RE = re.compile(r"^[a-z0-9_]+$")
_HYP_ID_RE = re.compile(r"^H\d+$")
_DOI_RE = re.compile(r"^10\.\d{4,9}/[^\s]+$")
_PMID_RE = re.compile(r"^\d{6,9}$")
_PMCID_RE = re.compile(r"^PMC\d+$")
_NO_PMCID_RE = re.compile(r"^none \(no PMC deposit as of \d{4}-\d{2}-\d{2}\)$")
_OA_ID_RE = re.compile(r"^W\d+$")
_NO_OA_RE = re.compile(r"^none \(not indexed in OpenAlex as of \d{4}-\d{2}-\d{2}\)$")
_DATE_RE = re.compile(r"\b\d{4}-\d{2}-\d{2}\b")

NO_PMID_LITERAL = "none (preprint/non-indexed)"
NO_DOI_LITERAL = "none (no DOI in OpenAlex)"


class LiteratureError(ValueError):
    """Raised on any W-44a schema, identifier, control, hypothesis, Markdown parity, or zero-PII violation."""


def anonymous_headers() -> dict[str, str]:
    """Return strictly anonymous HTTP headers (`DEC-94`, `AGENTS.md` §8)."""
    headers = {"User-Agent": "curl/8.0", "Accept": "application/json"}
    assert_zero_pii_headers(headers)
    return headers


def assert_zero_pii_headers(headers: dict[str, str]) -> None:
    """Reject HTTP headers carrying emails, credentials, names, or project identifiers (`AGENTS.md` §8)."""
    if not isinstance(headers, dict) or not headers:
        raise LiteratureError("headers must be a non-empty dict")
    for k, v in headers.items():
        combined = f"{k}: {v}".lower()
        if "@" in combined or "authorization" in k.lower():
            raise LiteratureError(f"forbidden credential or '@' in header: {k}")
        for tok in _FORBIDDEN_PII_SUBSTRINGS:
            if tok in combined:
                raise LiteratureError(f"forbidden PII/project token {tok!r} in header: {k}")


def assert_zero_pii_url(url: str) -> None:
    """Verify `url` uses HTTPS on an approved bibliographic endpoint and carries zero PII (`DEC-94`, `AGENTS.md` §8)."""
    if not isinstance(url, str) or not url.strip():
        raise LiteratureError("URL must be a non-empty string")
    parts = urllib.parse.urlsplit(url)
    if parts.scheme != "https":
        raise LiteratureError(f"URL must use https scheme: {url}")
    if parts.username or parts.password:
        raise LiteratureError(f"URL must not include userinfo credentials: {url}")
    if (parts.hostname or "") not in ALLOWED_API_HOSTS:
        raise LiteratureError(f"hostname {parts.hostname!r} is not in DEC-94 allowlist {sorted(ALLOWED_API_HOSTS)}")
    decoded = urllib.parse.unquote_plus(url).lower()
    raw_low = url.lower()
    if "@" in raw_low or "@" in decoded:
        raise LiteratureError(f"forbidden '@' in URL: {url}")
    for tok in _FORBIDDEN_PII_SUBSTRINGS:
        if tok in raw_low or tok in decoded:
            raise LiteratureError(f"forbidden PII/project/credential token {tok!r} in URL: {url}")


def build_openalex_work_url(work_or_doi: str) -> str:
    """Build an anonymous OpenAlex single-work lookup URL from a `W...` ID or DOI."""
    s = work_or_doi.strip()
    if _OA_ID_RE.match(s):
        url = f"https://api.openalex.org/works/{s}"
    else:
        doi = s.removeprefix("https://doi.org/").removeprefix("http://doi.org/")
        if not _DOI_RE.match(doi):
            raise LiteratureError(f"invalid OpenAlex ID or DOI: {work_or_doi!r}")
        enc = urllib.parse.quote(f"https://doi.org/{doi}", safe=":/")
        url = f"https://api.openalex.org/works/{enc}"
    assert_zero_pii_url(url)
    return url


def build_openalex_search_url(query: str, *, per_page: int = 25, page: int = 1) -> str:
    """Build an anonymous OpenAlex search URL."""
    q = query.strip()
    if not q or not (1 <= per_page <= 200) or page < 1:
        raise LiteratureError(f"invalid OpenAlex search parameters query={query!r}, per_page={per_page}, page={page}")
    enc = urllib.parse.quote(q)
    url = f"https://api.openalex.org/works?search={enc}&per-page={per_page}&page={page}"
    assert_zero_pii_url(url)
    return url


def build_openalex_citing_url(openalex_id: str, *, per_page: int = 200, page: int = 1) -> str:
    """Build an anonymous OpenAlex forward-citation query URL (`filter=cites:<W_ID>`)."""
    oid = openalex_id.strip()
    if not _OA_ID_RE.match(oid):
        raise LiteratureError(f"invalid OpenAlex work ID: {openalex_id!r}")
    if not (1 <= per_page <= 200) or page < 1:
        raise LiteratureError(f"invalid pagination per_page={per_page}, page={page}")
    url = (
        f"https://api.openalex.org/works?filter=cites:{oid}"
        f"&per-page={per_page}&page={page}&sort=cited_by_count:desc"
    )
    assert_zero_pii_url(url)
    return url


def build_pmc_idconv_url(ids: list[str] | tuple[str, ...]) -> str:
    """Build an anonymous NCBI PMC ID Converter URL with zero `tool=` or `email=` parameters."""
    cleaned = [x.strip() for x in ids if x and x.strip()]
    if not cleaned or len(cleaned) > 200:
        raise LiteratureError("PMC ID Converter requires 1..200 IDs per request")
    joined = urllib.parse.quote(",".join(cleaned), safe=",")
    url = f"https://pmc.ncbi.nlm.nih.gov/tools/idconv/api/v1/articles/?ids={joined}&format=json"
    assert_zero_pii_url(url)
    return url


def build_epmc_search_url(query: str, *, page_size: int = 25) -> str:
    """Build an anonymous Europe PMC REST search URL."""
    q = query.strip()
    if not q or not (1 <= page_size <= 1000):
        raise LiteratureError("invalid Europe PMC query or page_size")
    enc = urllib.parse.quote(q)
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={enc}&format=json&pageSize={page_size}"
    assert_zero_pii_url(url)
    return url


def build_eutils_esearch_url(term: str, *, retmax: int = 25) -> str:
    """Build an anonymous NCBI E-utilities PubMed `esearch` URL."""
    t = term.strip()
    if not t or not (1 <= retmax <= 500):
        raise LiteratureError(f"invalid PubMed esearch term={term!r} or retmax={retmax}")
    enc = urllib.parse.quote(t)
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term={enc}&retmax={retmax}&retmode=json"
    assert_zero_pii_url(url)
    return url


def build_eutils_esummary_url(pmids: list[str] | tuple[str, ...]) -> str:
    """Build an anonymous NCBI E-utilities PubMed `esummary` URL."""
    cleaned = [p.strip() for p in pmids if p and p.strip()]
    if not cleaned or any(not _PMID_RE.match(p) for p in cleaned):
        raise LiteratureError(f"invalid numeric PMIDs: {pmids!r}")
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id={','.join(cleaned)}&retmode=json"
    assert_zero_pii_url(url)
    return url


def _is_nonempty_str(val: Any, *, min_len: int = 1) -> bool:
    return isinstance(val, str) and len(val.strip()) >= min_len


def _validate_pmid(val: Any, ctx: str) -> None:
    if not isinstance(val, str) or not (_PMID_RE.match(val) or val == NO_PMID_LITERAL):
        raise LiteratureError(
            f"{ctx}: invalid pmid {val!r} (expected numeric PMID or {NO_PMID_LITERAL!r})"
        )


def _validate_pmcid(val: Any, ctx: str) -> None:
    if not isinstance(val, str) or not (_PMCID_RE.match(val) or _NO_PMCID_RE.match(val)):
        raise LiteratureError(
            f"{ctx}: invalid pmcid {val!r} (expected 'PMC<digits>' or 'none (no PMC deposit as of YYYY-MM-DD)')"
        )


def _validate_openalex_id(val: Any, ctx: str) -> bool:
    """Return True if `val` is a `W...` ID, False if an explicit non-indexed literal; else raise."""
    if isinstance(val, str):
        if _OA_ID_RE.match(val):
            return True
        if _NO_OA_RE.match(val):
            return False
    raise LiteratureError(
        f"{ctx}: invalid openalex_id {val!r} (expected 'W<digits>' or 'none (not indexed in OpenAlex as of YYYY-MM-DD)')"
    )


def _validate_cited_by(count: Any, label: Any, ctx: str) -> None:
    if isinstance(count, bool) or not isinstance(count, int) or count < 0:
        raise LiteratureError(f"{ctx}: cited_by_count must be a non-negative integer, got {count!r}")
    if not _is_nonempty_str(label):
        raise LiteratureError(f"{ctx}: cited_by_label must be a non-empty string")
    if "*measured*" not in label or "OpenAlex" not in label or not _DATE_RE.search(label):
        raise LiteratureError(
            f"{ctx}: cited_by_label must include '*measured*', YYYY-MM-DD date, and 'OpenAlex' (AGENTS.md §6): {label!r}"
        )


def _validate_authors(val: Any, ctx: str) -> None:
    if isinstance(val, str) and val.strip():
        return
    if isinstance(val, list) and val and all(_is_nonempty_str(x) for x in val):
        return
    raise LiteratureError(f"{ctx}: authors must be a non-empty string or non-empty list of strings")


def validate_registry_data(
    data: dict[str, Any],
    *,
    min_preprint_refs: int = MIN_PREPRINT_REFS,
    min_related_works: int = MIN_RELATED_WORKS,
    min_positive_controls: int = MIN_POSITIVE_CONTROLS,
    min_negative_controls: int = MIN_NEGATIVE_CONTROLS,
    min_hypotheses: int = MIN_HYPOTHESES,
) -> None:
    """Validate the full `recbcd_like_defense_literature.json` registry structure."""
    if not isinstance(data, dict):
        raise LiteratureError("registry root must be a JSON object")
    if data.get("schema_version") != 1:
        raise LiteratureError(f"unsupported schema_version: {data.get('schema_version')!r}")
    if data.get("card") != "W-44a":
        raise LiteratureError(f"expected card='W-44a', got {data.get('card')!r}")
    if data.get("decision") != "DEC-94":
        raise LiteratureError(f"expected decision='DEC-94', got {data.get('decision')!r}")
    if data.get("target_campaign_card") != "W-44":
        raise LiteratureError(f"expected target_campaign_card='W-44', got {data.get('target_campaign_card')!r}")

    target_rel = data.get("target_release")
    if not isinstance(target_rel, str) or not target_rel.startswith("r26.12.2"):
        raise LiteratureError(
            f"target_release must reflect PI's r26.12.2+ release-naming shift, got {target_rel!r}"
        )

    measured_date = data.get("measured_date")
    if not isinstance(measured_date, str) or not re.match(r"^\d{4}-\d{2}-\d{2}$", measured_date):
        raise LiteratureError(f"invalid measured_date: {measured_date!r}")

    sources_q = data.get("sources_queried")
    if not isinstance(sources_q, list) or not sources_q:
        raise LiteratureError("sources_queried must be a non-empty list of endpoint URLs")
    for u in sources_q:
        assert_zero_pii_url(u)

    focal = data.get("focal_preprint")
    if not isinstance(focal, dict):
        raise LiteratureError("focal_preprint must be an object")
    if focal.get("doi") != FOCAL_PREPRINT_DOI:
        raise LiteratureError(f"focal_preprint.doi must equal {FOCAL_PREPRINT_DOI!r}")
    if focal.get("posted_date") != "2026-11-02":
        raise LiteratureError(f"focal_preprint.posted_date must equal '2026-11-02', got {focal.get('posted_date')!r}")
    if focal.get("pdf_bytes") != FOCAL_PDF_BYTES or focal.get("pdf_sha256") != FOCAL_PDF_SHA256:
        raise LiteratureError("focal_preprint PDF byte count or sha256 mismatch")
    if focal.get("xlsx_bytes") != FOCAL_XLSX_BYTES or focal.get("xlsx_sha256") != FOCAL_XLSX_SHA256:
        raise LiteratureError("focal_preprint XLSX byte count or sha256 mismatch")
    _validate_pmid(focal.get("pmid"), "focal_preprint")
    _validate_pmcid(focal.get("pmcid"), "focal_preprint")
    _validate_openalex_id(focal.get("openalex_id"), "focal_preprint")
    _validate_cited_by(focal.get("cited_by_count"), focal.get("cited_by_label"), "focal_preprint")
    pdb_ids = focal.get("pdb_ids")
    emdb_ids = focal.get("emdb_ids")
    if not isinstance(pdb_ids, list) or not {"38IU", "38JA"} <= set(pdb_ids):
        raise LiteratureError(f"focal_preprint.pdb_ids must include '38IU' and '38JA', got {pdb_ids!r}")
    if not isinstance(emdb_ids, list) or not {"EMD-78844", "EMD-78849"} <= set(emdb_ids):
        raise LiteratureError(f"focal_preprint.emdb_ids must include 'EMD-78844' and 'EMD-78849', got {emdb_ids!r}")
    supp = focal.get("supplement_summary")
    if not isinstance(supp, dict) or not _is_nonempty_str(supp.get("label")):
        raise LiteratureError("focal_preprint.supplement_summary must include a provenance label")
    if "*published*" not in supp["label"] and "*measured*" not in supp["label"]:
        raise LiteratureError("focal_preprint.supplement_summary.label must include '*published*' or '*measured*'")

    primaries = data.get("primary_works")
    if not isinstance(primaries, list) or len(primaries) < min_preprint_refs:
        n_have = len(primaries) if isinstance(primaries, list) else 0
        raise LiteratureError(f"primary_works has {n_have} entries, require >= {min_preprint_refs}")

    related = data.get("notable_related_works")
    if not isinstance(related, list) or len(related) < min_related_works:
        n_rel = len(related) if isinstance(related, list) else 0
        raise LiteratureError(f"notable_related_works has {n_rel} entries, require >= {min_related_works}")

    seen_primary_keys: set[str] = set()
    seen_all_keys: set[str] = set()
    seen_oa_ids: set[str] = set()
    seen_dois: set[str] = set()
    cat_counts: dict[str, int] = {c: 0 for c in ALLOWED_CATEGORIES}

    for idx, pw in enumerate(primaries):
        if not isinstance(pw, dict):
            raise LiteratureError(f"primary_works[{idx}] must be an object")
        wk = pw.get("work_key")
        if not isinstance(wk, str) or not _KEY_RE.match(wk):
            raise LiteratureError(f"primary_works[{idx}]: invalid work_key {wk!r}")
        if wk in seen_all_keys:
            raise LiteratureError(f"duplicate work_key in primary_works: {wk!r}")
        seen_primary_keys.add(wk)
        seen_all_keys.add(wk)
        ctx = f"primary_works[{wk}]"

        rnums = pw.get("preprint_ref_numbers")
        if not isinstance(rnums, list) or any(isinstance(x, bool) or not isinstance(x, int) or not (1 <= x <= 77) for x in rnums):
            raise LiteratureError(f"{ctx}: preprint_ref_numbers must be a list of ints in 1..77")
        if not rnums and pw.get("doi") != FOCAL_PREPRINT_DOI:
            raise LiteratureError(f"{ctx}: empty preprint_ref_numbers allowed only for focal preprint")
        if rnums != sorted(set(rnums)):
            raise LiteratureError(f"{ctx}: preprint_ref_numbers must be sorted and deduplicated")

        if not _is_nonempty_str(pw.get("title"), min_len=5):
            raise LiteratureError(f"{ctx}: missing or too-short title")
        _validate_authors(pw.get("authors"), ctx)
        yr = pw.get("year")
        if isinstance(yr, bool) or not isinstance(yr, int) or not (1970 <= yr <= 2027):
            raise LiteratureError(f"{ctx}: invalid year {yr!r}")
        if not _is_nonempty_str(pw.get("venue"), min_len=2):
            raise LiteratureError(f"{ctx}: missing venue")

        doi = pw.get("doi")
        if not isinstance(doi, str) or not _DOI_RE.match(doi):
            raise LiteratureError(f"{ctx}: invalid doi {doi!r}")
        doi_norm = doi.lower()
        if doi_norm in seen_dois:
            raise LiteratureError(f"{ctx}: duplicate doi {doi!r}")
        seen_dois.add(doi_norm)

        _validate_pmid(pw.get("pmid"), ctx)
        _validate_pmcid(pw.get("pmcid"), ctx)
        oa_id = pw.get("openalex_id")
        if _validate_openalex_id(oa_id, ctx):
            if oa_id in seen_oa_ids:
                raise LiteratureError(f"{ctx}: duplicate openalex_id {oa_id!r}")
            seen_oa_ids.add(oa_id)

        cat = pw.get("category")
        if cat not in cat_counts:
            raise LiteratureError(f"{ctx}: unknown category {cat!r}")
        cat_counts[cat] += 1

        if not _is_nonempty_str(pw.get("mechanistic_summary"), min_len=20):
            raise LiteratureError(f"{ctx}: mechanistic_summary must be >= 20 chars")
        if not _is_nonempty_str(pw.get("relevance_to_biobox"), min_len=20):
            raise LiteratureError(f"{ctx}: relevance_to_biobox must be >= 20 chars")
        _validate_cited_by(pw.get("cited_by_count"), pw.get("cited_by_label"), ctx)

        prep = pw.get("preprint_version")
        if prep is not None:
            if not isinstance(prep, dict):
                raise LiteratureError(f"{ctx}: preprint_version must be an object or null")
            pctx = f"{ctx}.preprint_version"
            pdoi = prep.get("doi")
            if not isinstance(pdoi, str) or not _DOI_RE.match(pdoi):
                raise LiteratureError(f"{pctx}: invalid doi {pdoi!r}")
            pdoi_norm = pdoi.lower()
            if pdoi_norm in seen_dois:
                raise LiteratureError(f"{pctx}: duplicate doi {pdoi!r}")
            seen_dois.add(pdoi_norm)
            _validate_pmid(prep.get("pmid"), pctx)
            _validate_pmcid(prep.get("pmcid"), pctx)
            poa = prep.get("openalex_id")
            if _validate_openalex_id(poa, pctx):
                if poa != oa_id and poa in seen_oa_ids:
                    raise LiteratureError(f"{pctx}: duplicate openalex_id {poa!r}")
                seen_oa_ids.add(poa)
            _validate_cited_by(prep.get("cited_by_count"), prep.get("cited_by_label"), pctx)

    for idx, rw in enumerate(related):
        if not isinstance(rw, dict):
            raise LiteratureError(f"notable_related_works[{idx}] must be an object")
        wk = rw.get("work_key")
        if not isinstance(wk, str) or not _KEY_RE.match(wk):
            raise LiteratureError(f"notable_related_works[{idx}]: invalid work_key {wk!r}")
        if wk in seen_all_keys:
            raise LiteratureError(f"duplicate work_key {wk!r}")
        seen_all_keys.add(wk)
        ctx = f"notable_related_works[{wk}]"

        if not _is_nonempty_str(rw.get("title"), min_len=5):
            raise LiteratureError(f"{ctx}: missing or too-short title")
        _validate_authors(rw.get("authors"), ctx)
        yr = rw.get("year")
        if isinstance(yr, bool) or not isinstance(yr, int) or not (1970 <= yr <= 2027):
            raise LiteratureError(f"{ctx}: invalid year {yr!r}")
        if not _is_nonempty_str(rw.get("venue"), min_len=2):
            raise LiteratureError(f"{ctx}: missing venue")

        doi = rw.get("doi")
        if not isinstance(doi, str) or not (_DOI_RE.match(doi) or doi == NO_DOI_LITERAL):
            raise LiteratureError(f"{ctx}: invalid doi {doi!r}")
        if doi != NO_DOI_LITERAL:
            doi_norm = doi.lower()
            if doi_norm in seen_dois:
                raise LiteratureError(f"{ctx}: duplicate doi {doi!r}")
            seen_dois.add(doi_norm)

        _validate_pmid(rw.get("pmid"), ctx)
        _validate_pmcid(rw.get("pmcid"), ctx)
        oa_id = rw.get("openalex_id")
        if _validate_openalex_id(oa_id, ctx):
            if oa_id in seen_oa_ids:
                raise LiteratureError(f"{ctx}: duplicate openalex_id {oa_id!r}")
            seen_oa_ids.add(oa_id)

        cat = rw.get("category")
        if cat not in cat_counts:
            raise LiteratureError(f"{ctx}: unknown category {cat!r}")
        cat_counts[cat] += 1

        rel_keys = rw.get("related_to_keys")
        if not isinstance(rel_keys, list) or not rel_keys or len(set(rel_keys)) != len(rel_keys):
            raise LiteratureError(f"{ctx}: related_to_keys must be a non-empty deduplicated list")
        bad_rk = [k for k in rel_keys if not isinstance(k, str) or k not in seen_primary_keys]
        if bad_rk:
            raise LiteratureError(f"{ctx}: unknown primary work_key(s) in related_to_keys: {bad_rk}")

        if not _is_nonempty_str(rw.get("mechanistic_summary"), min_len=20):
            raise LiteratureError(f"{ctx}: mechanistic_summary must be >= 20 chars")
        if not _is_nonempty_str(rw.get("relevance_to_biobox"), min_len=20):
            raise LiteratureError(f"{ctx}: relevance_to_biobox must be >= 20 chars")
        _validate_cited_by(rw.get("cited_by_count"), rw.get("cited_by_label"), ctx)

    empty_cats = [c for c, cnt in cat_counts.items() if cnt == 0]
    if empty_cats:
        raise LiteratureError(f"missing category coverage across works: {empty_cats}")

    # Validate positive and negative control loci
    ctls = data.get("control_loci")
    if not isinstance(ctls, dict):
        raise LiteratureError("control_loci must be an object")
    pos_ctls = ctls.get("positive_controls")
    neg_ctls = ctls.get("negative_controls")
    if not isinstance(pos_ctls, list) or len(pos_ctls) < min_positive_controls:
        raise LiteratureError(f"positive_controls requires >= {min_positive_controls} entries")
    if not isinstance(neg_ctls, list) or len(neg_ctls) < min_negative_controls:
        raise LiteratureError(f"negative_controls requires >= {min_negative_controls} entries")

    seen_ctl_ids: set[str] = set()
    for expected_role, group in (("positive", pos_ctls), ("negative", neg_ctls)):
        for idx, ctl in enumerate(group):
            if not isinstance(ctl, dict):
                raise LiteratureError(f"{expected_role}_controls[{idx}] must be an object")
            cid = ctl.get("control_id")
            if not isinstance(cid, str) or not _KEY_RE.match(cid) or cid in seen_ctl_ids:
                raise LiteratureError(f"invalid or duplicate control_id {cid!r}")
            seen_ctl_ids.add(cid)
            cctx = f"control_loci[{cid}]"
            if ctl.get("role") != expected_role:
                raise LiteratureError(f"{cctx}: expected role={expected_role!r}, got {ctl.get('role')!r}")
            for field in ("system_type", "organism", "accession_or_img_id"):
                if not _is_nonempty_str(ctl.get(field), min_len=2):
                    raise LiteratureError(f"{cctx}: missing {field}")
            pg = ctl.get("proteins_or_genes")
            if not isinstance(pg, list) or not pg or any(not _is_nonempty_str(x) for x in pg):
                raise LiteratureError(f"{cctx}: proteins_or_genes must be a non-empty list of strings")
            if not _is_nonempty_str(ctl.get("expected_behavior"), min_len=15):
                raise LiteratureError(f"{cctx}: expected_behavior must be >= 15 chars")
            plab = ctl.get("provenance_label")
            if not _is_nonempty_str(plab) or ("*published*" not in plab and "*measured*" not in plab):
                raise LiteratureError(f"{cctx}: provenance_label must include '*published*' or '*measured*'")

    # Validate hypotheses & real bio-box identifiers
    hyps = data.get("hypotheses")
    if not isinstance(hyps, list) or len(hyps) < min_hypotheses:
        n_h = len(hyps) if isinstance(hyps, list) else 0
        raise LiteratureError(f"hypotheses has {n_h} entries, require >= {min_hypotheses}")

    seen_hyp_ids: set[str] = set()
    for idx, hyp in enumerate(hyps):
        if not isinstance(hyp, dict):
            raise LiteratureError(f"hypotheses[{idx}] must be an object")
        hid = hyp.get("hypothesis_id")
        if not isinstance(hid, str) or not _HYP_ID_RE.match(hid) or hid in seen_hyp_ids:
            raise LiteratureError(f"invalid or duplicate hypothesis_id {hid!r}")
        seen_hyp_ids.add(hid)
        hctx = f"hypotheses[{hid}]"
        if not _is_nonempty_str(hyp.get("title"), min_len=10):
            raise LiteratureError(f"{hctx}: title must be >= 10 chars")
        for field, min_l in (
            ("biological_question", 20),
            ("koonin_makarova_aravind_principle", 15),
            ("statistical_test_and_null", 20),
            ("falsification_criterion", 20),
        ):
            if not _is_nonempty_str(hyp.get(field), min_len=min_l):
                raise LiteratureError(f"{hctx}: {field} must be >= {min_l} chars")
        bb_refs = hyp.get("biobox_tables_and_commands")
        if not isinstance(bb_refs, list) or not bb_refs:
            raise LiteratureError(f"{hctx}: biobox_tables_and_commands must be a non-empty list")
        bad_bb = [x for x in bb_refs if not isinstance(x, str) or x not in ALLOWED_BIOBOX_IDENTIFIERS]
        if bad_bb:
            raise LiteratureError(
                f"{hctx}: unknown/unregistered bio-box identifier(s) in biobox_tables_and_commands: {bad_bb}"
            )

    summary = data.get("summary_counts")
    if not isinstance(summary, dict):
        raise LiteratureError("summary_counts must be an object")
    expected_pairs = (
        ("primary_works_count", len(primaries)),
        ("notable_related_works_count", len(related)),
        ("category_counts", cat_counts),
        ("positive_controls_count", len(pos_ctls)),
        ("negative_controls_count", len(neg_ctls)),
        ("hypotheses_count", len(hyps)),
    )
    for k, exp in expected_pairs:
        if summary.get(k) != exp:
            raise LiteratureError(f"summary_counts.{k}={summary.get(k)!r} != {exp!r}")
    slabel = summary.get("label")
    if not _is_nonempty_str(slabel) or ("*derived*" not in slabel and "*measured*" not in slabel):
        raise LiteratureError("summary_counts.label must carry '*derived*' or '*measured*' provenance (AGENTS.md §6)")


def verify_markdown_and_links(
    data: dict[str, Any],
    md_text: str,
    *,
    readme_text: str | None = None,
    tasks_text: str | None = None,
) -> None:
    """Verify `recbcd_like_defense_discovery.md` parity, `README.md` indexing, and `TASKS.md` `W-44` deferred state."""
    missing_tokens: list[str] = []

    for section_name, works in (
        ("primary", data["primary_works"]),
        ("related", data["notable_related_works"]),
    ):
        for w in works:
            wk = w["work_key"]
            if wk not in md_text:
                missing_tokens.append(f"{section_name}[{wk}] key {wk}")
            if w["doi"] != NO_DOI_LITERAL and w["doi"] not in md_text:
                missing_tokens.append(f"{section_name}[{wk}] DOI {w['doi']}")
            if _PMID_RE.match(w["pmid"]) and w["pmid"] not in md_text:
                missing_tokens.append(f"{section_name}[{wk}] PMID {w['pmid']}")
            if _PMCID_RE.match(w["pmcid"]) and w["pmcid"] not in md_text:
                missing_tokens.append(f"{section_name}[{wk}] PMCID {w['pmcid']}")
            if _OA_ID_RE.match(w["openalex_id"]) and w["openalex_id"] not in md_text:
                missing_tokens.append(f"{section_name}[{wk}] OpenAlex {w['openalex_id']}")
            prep = w.get("preprint_version")
            if isinstance(prep, dict):
                if prep["doi"] not in md_text:
                    missing_tokens.append(f"{section_name}[{wk}].preprint DOI {prep['doi']}")
                if _PMID_RE.match(prep["pmid"]) and prep["pmid"] not in md_text:
                    missing_tokens.append(f"{section_name}[{wk}].preprint PMID {prep['pmid']}")
                if _PMCID_RE.match(prep["pmcid"]) and prep["pmcid"] not in md_text:
                    missing_tokens.append(f"{section_name}[{wk}].preprint PMCID {prep['pmcid']}")
                if _OA_ID_RE.match(prep["openalex_id"]) and prep["openalex_id"] not in md_text:
                    missing_tokens.append(f"{section_name}[{wk}].preprint OpenAlex {prep['openalex_id']}")

    for grp in ("positive_controls", "negative_controls"):
        for ctl in data["control_loci"][grp]:
            cid = ctl["control_id"]
            if cid not in md_text:
                missing_tokens.append(f"control[{cid}]")

    for hyp in data["hypotheses"]:
        hid = hyp["hypothesis_id"]
        if hid not in md_text:
            missing_tokens.append(f"hypothesis[{hid}]")

    if missing_tokens:
        preview = ", ".join(missing_tokens[:12])
        raise LiteratureError(
            f"recbcd_like_defense_discovery.md is missing {len(missing_tokens)} registry identifier(s): {preview}"
        )

    if data["target_release"] not in md_text:
        raise LiteratureError(
            f"recbcd_like_defense_discovery.md must name target_release {data['target_release']!r}"
        )
    if "*measured*" not in md_text or "*published*" not in md_text:
        raise LiteratureError(
            "recbcd_like_defense_discovery.md must include '*measured*' and '*published*' provenance labels (AGENTS.md §6)"
        )

    low_md = md_text.lower()
    required_concepts = (
        ("cerberus", "Cerberus (CerABC)"),
        ("orthrus", "Orthrus (OrtABC)"),
        ("recbcd", "RecBCD"),
        ("addab", "AddAB"),
        ("adnab", "AdnAB"),
        ("module", "Koonin/Makarova/Aravind module decomposition"),
        ("seed-and-walk", "bidirectional seed-and-walk guilt-by-association"),
        ("nogd", "non-orthologous gene displacement (NOGD)"),
        ("tanglegram", "co-phylogeny tanglegrams vs effector cargo swapping"),
        ("logan", "Step 0 Logan / searchable-metagenome petabase contig enrichment (DEC-96)"),
        ("lgcer1", "Step 0 baited contig stage LGCER1 (DEC-96)"),
    )
    for needle, desc in required_concepts:
        if needle not in low_md:
            raise LiteratureError(f"recbcd_like_defense_discovery.md missing required coverage for {desc!r}")

    if readme_text is not None and "recbcd_like_defense_discovery.md" not in readme_text:
        raise LiteratureError("planning/README.md does not index design/recbcd_like_defense_discovery.md")

    if tasks_text is not None:
        m = re.search(r"^### W-44\b.*?(?=^### |\Z)", tasks_text, flags=re.M | re.S)
        if m is None:
            raise LiteratureError("planning/tasks/TASKS.md is missing card section '### W-44'")
        w44_block = m.group(0)
        for req_tok in (
            "DEFERRED until genome collection pauses",
            "DO NOT START",
            "r26.12.2+",
            "DEC-96",
            "Logan",
            "LGCER1",
            "planning/design/recbcd_like_defense_discovery.md",
        ):
            if req_tok not in w44_block:
                raise LiteratureError(f"card W-44 in TASKS.md is missing required token {req_tok!r}")


def summarize_registry(data: dict[str, Any]) -> dict[str, Any]:
    """Return a deterministic high-level summary of the registry."""
    return {
        "card": data.get("card"),
        "decision": data.get("decision"),
        "target_campaign_card": data.get("target_campaign_card"),
        "target_release": data.get("target_release"),
        "measured_date": data.get("measured_date"),
        "focal_preprint_doi": (data.get("focal_preprint") or {}).get("doi"),
        **dict(data.get("summary_counts", {})),
    }


def query_registry(
    data: dict[str, Any],
    *,
    category: str | None = None,
    key: str | None = None,
    hypothesis: str | None = None,
) -> dict[str, Any]:
    """Filter primary works, related works, and hypotheses deterministically."""
    primaries = list(data.get("primary_works", []))
    related = list(data.get("notable_related_works", []))
    hyps = list(data.get("hypotheses", []))
    if category:
        primaries = [p for p in primaries if p.get("category") == category]
        related = [r for r in related if r.get("category") == category]
    if key:
        primaries = [p for p in primaries if p.get("work_key") == key]
        related = [
            r for r in related if r.get("work_key") == key or key in r.get("related_to_keys", [])
        ]
    if hypothesis:
        hyps = [h for h in hyps if h.get("hypothesis_id") == hypothesis]
    return {
        "measured_date": data.get("measured_date"),
        "target_release": data.get("target_release"),
        "primary_count": len(primaries),
        "related_count": len(related),
        "hypothesis_count": len(hyps),
        "primary_works": primaries,
        "related_works": related,
        "hypotheses": hyps,
    }


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Card W-44a Cerberus / RecBCD-like defense literature & discovery validator/CLI."
    )
    sub = p.add_subparsers(dest="cmd", required=True)

    vp = sub.add_parser(
        "verify",
        help="Validate JSON schema, Markdown identifier parity, README link, and TASKS.md W-44 deferred state.",
    )
    vp.add_argument("--json", type=Path, default=DEFAULT_JSON, help="Path to recbcd_like_defense_literature.json")
    vp.add_argument("--markdown", type=Path, default=DEFAULT_MD, help="Path to recbcd_like_defense_discovery.md")
    vp.add_argument("--readme-md", type=Path, default=DEFAULT_README_MD, help="Path to planning/README.md")
    vp.add_argument("--tasks-md", type=Path, default=DEFAULT_TASKS_MD, help="Path to planning/tasks/TASKS.md")
    vp.add_argument("--min-preprint-refs", type=int, default=MIN_PREPRINT_REFS)
    vp.add_argument("--min-related-works", type=int, default=MIN_RELATED_WORKS)
    vp.add_argument("--min-positive-controls", type=int, default=MIN_POSITIVE_CONTROLS)
    vp.add_argument("--min-negative-controls", type=int, default=MIN_NEGATIVE_CONTROLS)
    vp.add_argument("--min-hypotheses", type=int, default=MIN_HYPOTHESES)

    sp = sub.add_parser("summary", help="Print deterministic JSON summary of registry counts.")
    sp.add_argument("--json", type=Path, default=DEFAULT_JSON, help="Path to recbcd_like_defense_literature.json")

    qp = sub.add_parser("query", help="Filter primary works, related works, and hypotheses from JSON registry.")
    qp.add_argument("--json", type=Path, default=DEFAULT_JSON, help="Path to recbcd_like_defense_literature.json")
    qp.add_argument("--category", choices=ALLOWED_CATEGORIES, default=None)
    qp.add_argument("--key", default=None, help="Filter by work_key (and related works linking to it).")
    qp.add_argument("--hypothesis", default=None, help="Filter to a hypothesis_id (e.g., H1).")

    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if not args.json.is_file():
            raise LiteratureError(f"missing JSON registry: {args.json}")
        data = json.loads(args.json.read_text(encoding="utf-8"))

        if args.cmd == "verify":
            validate_registry_data(
                data,
                min_preprint_refs=args.min_preprint_refs,
                min_related_works=args.min_related_works,
                min_positive_controls=args.min_positive_controls,
                min_negative_controls=args.min_negative_controls,
                min_hypotheses=args.min_hypotheses,
            )
            if not args.markdown.is_file():
                raise LiteratureError(f"missing Markdown dossier: {args.markdown}")
            md_text = args.markdown.read_text(encoding="utf-8")

            readme_text = None
            if args.readme_md:
                if not args.readme_md.is_file():
                    raise LiteratureError(f"missing planning README: {args.readme_md}")
                readme_text = args.readme_md.read_text(encoding="utf-8")

            tasks_text = None
            if args.tasks_md:
                if not args.tasks_md.is_file():
                    raise LiteratureError(f"missing TASKS.md: {args.tasks_md}")
                tasks_text = args.tasks_md.read_text(encoding="utf-8")

            verify_markdown_and_links(
                data,
                md_text,
                readme_text=readme_text,
                tasks_text=tasks_text,
            )
            print(
                f"OK: verified {len(data['primary_works'])} primary works, "
                f"{len(data['notable_related_works'])} related works, "
                f"{len(data['control_loci']['positive_controls'])}+{len(data['control_loci']['negative_controls'])} controls, "
                f"and {len(data['hypotheses'])} hypotheses for {data['target_release']} ({data['measured_date']})"
            )
            return 0

        if args.cmd == "summary":
            print(json.dumps(summarize_registry(data), indent=2, sort_keys=False))
            return 0

        if args.cmd == "query":
            out = query_registry(data, category=args.category, key=args.key, hypothesis=args.hypothesis)
            print(json.dumps(out, indent=2, sort_keys=False))
            return 0

    except (LiteratureError, json.JSONDecodeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
