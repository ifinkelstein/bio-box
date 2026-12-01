#!/usr/bin/env python3
"""Card W-38f (DEC-90, AGENTS.md §6, §8): validator, zero-PII URL builder, and query CLI for pLM literature & citations.

Verifies:
  1. Zero-PII, anonymous HTTPS URL & header construction for OpenAlex, NCBI PMC ID Converter, Europe PMC REST, and
     NCBI E-utilities (`DEC-90`, `AGENTS.md` §8).
  2. Schema completeness, identifier syntax (`DOI`, `PMID`, `PMCID`, `OpenAlex W-ID`, optional `preprint_version`),
     explicit number provenance labels (`*measured*`, `*derived*`, `*published*`; `AGENTS.md` §6), mechanism coverage,
     strict deduplication of `notable_citing_works`, and referential integrity of `cites_seeds` in
     `planning/design/pLM_literature_and_citations.json`.
  3. Identifier parity and campaign coverage in `planning/design/pLM_literature_and_citations.md`, plus cross-reference
     links in `planning/design/pLM_remote_system_search.md` and `planning/README.md`.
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
DEFAULT_JSON = REPO_ROOT / "planning" / "design" / "pLM_literature_and_citations.json"
DEFAULT_MD = REPO_ROOT / "planning" / "design" / "pLM_literature_and_citations.md"
DEFAULT_REMOTE_SEARCH_MD = REPO_ROOT / "planning" / "design" / "pLM_remote_system_search.md"
DEFAULT_README_MD = REPO_ROOT / "planning" / "README.md"

MIN_PRIMARY_WORKS = 18
MIN_CITING_WORKS = 40

ALLOWED_MECHANISMS: tuple[str, ...] = (
    "mechanism_1_operon_pLM_tape",
    "mechanism_2_genomic_contig_LM",
    "mechanism_3_residue_matrix_alignment",
    "mechanism_4_3di_and_pooled_remote_homology",
)

ALLOWED_THEMES: tuple[str, ...] = (
    "operon_and_genomic_lm",
    "remote_homology_and_3di_alignment",
    "viral_mge_bgc_discovery",
    "defense_system_discovery_and_validation",
    "benchmarks_critiques_and_failure_modes",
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

_SEED_KEY_RE = re.compile(r"^[a-z0-9_]+$")
_DOI_RE = re.compile(r"^10\.\d{4,9}/[^\s]+$")
_PMID_RE = re.compile(r"^\d{6,9}$")
_PMCID_RE = re.compile(r"^PMC\d+$")
_NO_PMCID_RE = re.compile(r"^none \(no PMC deposit as of \d{4}-\d{2}-\d{2}\)$")
_OA_ID_RE = re.compile(r"^W\d+$")
_DATE_RE = re.compile(r"\b\d{4}-\d{2}-\d{2}\b")

NO_PMID_LITERAL = "none (preprint/non-indexed)"
NO_DOI_LITERAL = "none (no DOI in OpenAlex)"
NO_CODE_LITERAL = "none (wet-lab / no software artifact)"


class CitationError(ValueError):
    """Raised on any W-38f schema, identifier, Markdown parity, or zero-PII violation."""


def anonymous_headers() -> dict[str, str]:
    """Return strictly anonymous HTTP headers (`DEC-90`, `AGENTS.md` §8)."""
    headers = {"User-Agent": "curl/8.0", "Accept": "application/json"}
    assert_zero_pii_headers(headers)
    return headers


def assert_zero_pii_headers(headers: dict[str, str]) -> None:
    """Reject HTTP headers carrying emails, credentials, names, or project identifiers (`AGENTS.md` §8)."""
    if not isinstance(headers, dict) or not headers:
        raise CitationError("headers must be a non-empty dict")
    for k, v in headers.items():
        combined = f"{k}: {v}".lower()
        if "@" in combined or "authorization" in k.lower():
            raise CitationError(f"forbidden credential or '@' in header: {k}")
        for tok in _FORBIDDEN_PII_SUBSTRINGS:
            if tok in combined:
                raise CitationError(f"forbidden PII/project token {tok!r} in header: {k}")


def assert_zero_pii_url(url: str) -> None:
    """Verify `url` uses HTTPS on an approved bibliographic endpoint and carries zero PII (`DEC-90`, `AGENTS.md` §8)."""
    if not isinstance(url, str) or not url.strip():
        raise CitationError("URL must be a non-empty string")
    parts = urllib.parse.urlsplit(url)
    if parts.scheme != "https":
        raise CitationError(f"URL must use https scheme: {url}")
    if parts.username or parts.password:
        raise CitationError(f"URL must not include userinfo credentials: {url}")
    if (parts.hostname or "") not in ALLOWED_API_HOSTS:
        raise CitationError(f"hostname {parts.hostname!r} is not in DEC-90 allowlist {sorted(ALLOWED_API_HOSTS)}")
    decoded = urllib.parse.unquote_plus(url).lower()
    raw_low = url.lower()
    if "@" in raw_low or "@" in decoded:
        raise CitationError(f"forbidden '@' in URL: {url}")
    for tok in _FORBIDDEN_PII_SUBSTRINGS:
        if tok in raw_low or tok in decoded:
            raise CitationError(f"forbidden PII/project/credential token {tok!r} in URL: {url}")


def build_openalex_work_url(work_or_doi: str) -> str:
    """Build an anonymous OpenAlex single-work lookup URL from a `W...` ID or DOI."""
    s = work_or_doi.strip()
    if _OA_ID_RE.match(s):
        url = f"https://api.openalex.org/works/{s}"
    else:
        doi = s.removeprefix("https://doi.org/").removeprefix("http://doi.org/")
        if not _DOI_RE.match(doi):
            raise CitationError(f"invalid OpenAlex ID or DOI: {work_or_doi!r}")
        enc = urllib.parse.quote(f"https://doi.org/{doi}", safe=":/")
        url = f"https://api.openalex.org/works/{enc}"
    assert_zero_pii_url(url)
    return url


def build_openalex_citing_url(openalex_id: str, *, per_page: int = 200, page: int = 1) -> str:
    """Build an anonymous OpenAlex forward-citation query URL (`filter=cites:<W_ID>`)."""
    oid = openalex_id.strip()
    if not _OA_ID_RE.match(oid):
        raise CitationError(f"invalid OpenAlex work ID: {openalex_id!r}")
    if not (1 <= per_page <= 200) or page < 1:
        raise CitationError(f"invalid pagination per_page={per_page}, page={page}")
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
        raise CitationError("PMC ID Converter requires 1..200 IDs per request")
    joined = urllib.parse.quote(",".join(cleaned), safe=",")
    url = f"https://pmc.ncbi.nlm.nih.gov/tools/idconv/api/v1/articles/?ids={joined}&format=json"
    assert_zero_pii_url(url)
    return url


def build_epmc_search_url(query: str, *, page_size: int = 25) -> str:
    """Build an anonymous Europe PMC REST search URL."""
    q = query.strip()
    if not q or not (1 <= page_size <= 1000):
        raise CitationError("invalid Europe PMC query or page_size")
    enc = urllib.parse.quote(q)
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={enc}&format=json&pageSize={page_size}"
    assert_zero_pii_url(url)
    return url


def build_eutils_esummary_url(pmids: list[str] | tuple[str, ...]) -> str:
    """Build an anonymous NCBI E-utilities PubMed `esummary` URL."""
    cleaned = [p.strip() for p in pmids if p and p.strip()]
    if not cleaned or any(not _PMID_RE.match(p) for p in cleaned):
        raise CitationError(f"invalid numeric PMIDs: {pmids!r}")
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id={','.join(cleaned)}&retmode=json"
    assert_zero_pii_url(url)
    return url


def _is_nonempty_str(val: Any, *, min_len: int = 1) -> bool:
    return isinstance(val, str) and len(val.strip()) >= min_len


def _validate_pmid(val: Any, ctx: str) -> None:
    if not isinstance(val, str) or not (_PMID_RE.match(val) or val == NO_PMID_LITERAL):
        raise CitationError(
            f"{ctx}: invalid pmid {val!r} (expected numeric PMID or {NO_PMID_LITERAL!r})"
        )


def _validate_pmcid(val: Any, ctx: str) -> None:
    if not isinstance(val, str) or not (_PMCID_RE.match(val) or _NO_PMCID_RE.match(val)):
        raise CitationError(
            f"{ctx}: invalid pmcid {val!r} (expected 'PMC<digits>' or 'none (no PMC deposit as of YYYY-MM-DD)')"
        )


def _validate_cited_by(count: Any, label: Any, ctx: str) -> None:
    if isinstance(count, bool) or not isinstance(count, int) or count < 0:
        raise CitationError(f"{ctx}: cited_by_count must be a non-negative integer, got {count!r}")
    if not _is_nonempty_str(label):
        raise CitationError(f"{ctx}: cited_by_label must be a non-empty string")
    if "*measured*" not in label or "OpenAlex" not in label or not _DATE_RE.search(label):
        raise CitationError(
            f"{ctx}: cited_by_label must include '*measured*', YYYY-MM-DD date, and 'OpenAlex' (AGENTS.md §6): {label!r}"
        )


def _validate_authors(val: Any, ctx: str) -> None:
    if isinstance(val, str) and val.strip():
        return
    if isinstance(val, list) and val and all(_is_nonempty_str(x) for x in val):
        return
    raise CitationError(f"{ctx}: authors must be a non-empty string or non-empty list of strings")


def validate_registry_data(
    data: dict[str, Any],
    *,
    min_primary: int = MIN_PRIMARY_WORKS,
    min_citing: int = MIN_CITING_WORKS,
) -> None:
    """Validate the full `pLM_literature_and_citations.json` data structure."""
    if not isinstance(data, dict):
        raise CitationError("registry root must be a JSON object")
    if data.get("schema_version") != 1:
        raise CitationError(f"unsupported schema_version: {data.get('schema_version')!r}")
    if data.get("card") != "W-38f":
        raise CitationError(f"expected card='W-38f', got {data.get('card')!r}")
    if data.get("decision") != "DEC-90":
        raise CitationError(f"expected decision='DEC-90', got {data.get('decision')!r}")
    measured_date = data.get("measured_date")
    if not isinstance(measured_date, str) or not re.match(r"^\d{4}-\d{2}-\d{2}$", measured_date):
        raise CitationError(f"invalid measured_date: {measured_date!r}")

    sources_q = data.get("sources_queried")
    if not isinstance(sources_q, list) or not sources_q:
        raise CitationError("sources_queried must be a non-empty list of endpoint URLs")
    for u in sources_q:
        assert_zero_pii_url(u)

    primaries = data.get("primary_works")
    if not isinstance(primaries, list) or len(primaries) < min_primary:
        n_have = len(primaries) if isinstance(primaries, list) else 0
        raise CitationError(f"primary_works has {n_have} entries, require >= {min_primary}")

    citing = data.get("notable_citing_works")
    if not isinstance(citing, list) or len(citing) < min_citing:
        n_citing = len(citing) if isinstance(citing, list) else 0
        raise CitationError(f"notable_citing_works has {n_citing} entries, require >= {min_citing}")

    seen_seed_keys: set[str] = set()
    seen_primary_oa: set[str] = set()
    seen_primary_doi: set[str] = set()
    mech_counts: dict[str, int] = {m: 0 for m in ALLOWED_MECHANISMS}

    for idx, pw in enumerate(primaries):
        if not isinstance(pw, dict):
            raise CitationError(f"primary_works[{idx}] must be an object")
        sk = pw.get("seed_key")
        if not isinstance(sk, str) or not _SEED_KEY_RE.match(sk):
            raise CitationError(f"primary_works[{idx}]: invalid seed_key {sk!r}")
        if sk in seen_seed_keys:
            raise CitationError(f"duplicate seed_key in primary_works: {sk!r}")
        seen_seed_keys.add(sk)
        ctx = f"primary_works[{sk}]"

        if not _is_nonempty_str(pw.get("title"), min_len=5):
            raise CitationError(f"{ctx}: missing or too-short title")
        _validate_authors(pw.get("authors"), ctx)
        yr = pw.get("year")
        if isinstance(yr, bool) or not isinstance(yr, int) or not (2015 <= yr <= 2027):
            raise CitationError(f"{ctx}: invalid year {yr!r}")
        if not _is_nonempty_str(pw.get("venue"), min_len=2):
            raise CitationError(f"{ctx}: missing venue")

        doi = pw.get("doi")
        if not isinstance(doi, str) or not _DOI_RE.match(doi):
            raise CitationError(f"{ctx}: invalid doi {doi!r}")
        doi_norm = doi.lower()
        if doi_norm in seen_primary_doi:
            raise CitationError(f"{ctx}: duplicate DOI in primary_works: {doi!r}")
        seen_primary_doi.add(doi_norm)

        _validate_pmid(pw.get("pmid"), ctx)
        _validate_pmcid(pw.get("pmcid"), ctx)

        oa_id = pw.get("openalex_id")
        if not isinstance(oa_id, str) or not _OA_ID_RE.match(oa_id):
            raise CitationError(f"{ctx}: invalid openalex_id {oa_id!r}")
        if oa_id in seen_primary_oa:
            raise CitationError(f"{ctx}: duplicate openalex_id in primary_works: {oa_id!r}")
        seen_primary_oa.add(oa_id)

        code_url = pw.get("code_or_weights_url")
        if not isinstance(code_url, str) or not (
            code_url.startswith("https://") or code_url == NO_CODE_LITERAL
        ):
            raise CitationError(f"{ctx}: invalid code_or_weights_url {code_url!r}")

        mech = pw.get("mechanism_category")
        if mech not in mech_counts:
            raise CitationError(f"{ctx}: unknown mechanism_category {mech!r}")
        mech_counts[mech] += 1

        arch = pw.get("model_and_architecture")
        if not isinstance(arch, dict):
            raise CitationError(f"{ctx}: model_and_architecture must be an object")
        for k in ("backbone", "embedding_dim_or_alphabet", "pooling_or_alignment", "context_window"):
            if not _is_nonempty_str(arch.get(k), min_len=3):
                raise CitationError(f"{ctx}: model_and_architecture.{k} missing or empty")

        th = pw.get("training_and_holdout")
        if not isinstance(th, dict):
            raise CitationError(f"{ctx}: training_and_holdout must be an object")
        for k in ("training_corpus", "positives_and_negatives", "holdout_stringency"):
            if not _is_nonempty_str(th.get(k), min_len=3):
                raise CitationError(f"{ctx}: training_and_holdout.{k} missing or empty")
        if not isinstance(th.get("meets_biobox_lt20pct_id_and_egt10"), bool):
            raise CitationError(f"{ctx}: training_and_holdout.meets_biobox_lt20pct_id_and_egt10 must be bool")

        dsb = pw.get("discovery_strengths_and_blind_spots")
        if not isinstance(dsb, dict):
            raise CitationError(f"{ctx}: discovery_strengths_and_blind_spots must be an object")
        for k in (
            "strengths",
            "multi_domain_fusion_behavior",
            "fragmented_contig_behavior",
            "circular_replicon_behavior",
            "blind_spots",
        ):
            if not _is_nonempty_str(dsb.get(k), min_len=3):
                raise CitationError(f"{ctx}: discovery_strengths_and_blind_spots.{k} missing or empty")

        _validate_cited_by(pw.get("cited_by_count"), pw.get("cited_by_label"), ctx)

        prep = pw.get("preprint_version")
        if prep is not None:
            if not isinstance(prep, dict):
                raise CitationError(f"{ctx}: preprint_version must be an object or null")
            pctx = f"{ctx}.preprint_version"
            pdoi = prep.get("doi")
            if not isinstance(pdoi, str) or not _DOI_RE.match(pdoi):
                raise CitationError(f"{pctx}: invalid doi {pdoi!r}")
            pdoi_norm = pdoi.lower()
            if pdoi_norm in seen_primary_doi:
                raise CitationError(f"{pctx}: duplicate DOI {pdoi!r}")
            seen_primary_doi.add(pdoi_norm)
            _validate_pmid(prep.get("pmid"), pctx)
            _validate_pmcid(prep.get("pmcid"), pctx)
            poa = prep.get("openalex_id")
            if not isinstance(poa, str) or not _OA_ID_RE.match(poa):
                raise CitationError(f"{pctx}: invalid openalex_id {poa!r}")
            # OpenAlex merges many bioRxiv preprints into the published journal work W-ID; allow poa == oa_id
            # for the same seed while still forbidding collisions with any other seed's OpenAlex ID.
            if poa != oa_id and poa in seen_primary_oa:
                raise CitationError(f"{pctx}: duplicate openalex_id {poa!r}")
            seen_primary_oa.add(poa)
            _validate_cited_by(prep.get("cited_by_count"), prep.get("cited_by_label"), pctx)

        cites_prim = pw.get("cites_primary_seeds")
        if cites_prim is not None:
            if not isinstance(cites_prim, list) or any(not isinstance(x, str) for x in cites_prim):
                raise CitationError(f"{ctx}: cites_primary_seeds must be a list of seed_keys")

    # Second pass on optional cites_primary_seeds after seen_seed_keys is populated
    for pw in primaries:
        cites_prim = pw.get("cites_primary_seeds")
        if cites_prim:
            unknown = [s for s in cites_prim if s not in seen_seed_keys or s == pw["seed_key"]]
            if unknown:
                raise CitationError(f"primary_works[{pw['seed_key']}]: invalid cites_primary_seeds {unknown}")

    empty_mechs = [m for m, c in mech_counts.items() if c == 0]
    if empty_mechs:
        raise CitationError(f"missing mechanism category coverage in primary_works: {empty_mechs}")

    seen_citing_oa: set[str] = set()
    seen_citing_doi: set[str] = set()

    for idx, cw in enumerate(citing):
        if not isinstance(cw, dict):
            raise CitationError(f"notable_citing_works[{idx}] must be an object")
        oa_id = cw.get("openalex_id")
        if not isinstance(oa_id, str) or not _OA_ID_RE.match(oa_id):
            raise CitationError(f"notable_citing_works[{idx}]: invalid openalex_id {oa_id!r}")
        ctx = f"notable_citing_works[{oa_id}]"
        if oa_id in seen_primary_oa:
            raise CitationError(f"{ctx}: collides with primary_works openalex_id {oa_id!r}")
        if oa_id in seen_citing_oa:
            raise CitationError(f"{ctx}: duplicate openalex_id in notable_citing_works: {oa_id!r}")
        seen_citing_oa.add(oa_id)

        doi = cw.get("doi")
        if not isinstance(doi, str) or not (_DOI_RE.match(doi) or doi == NO_DOI_LITERAL):
            raise CitationError(f"{ctx}: invalid doi {doi!r}")
        if doi != NO_DOI_LITERAL:
            doi_norm = doi.lower()
            if doi_norm in seen_primary_doi:
                raise CitationError(f"{ctx}: collides with primary_works DOI {doi!r}")
            if doi_norm in seen_citing_doi:
                raise CitationError(f"{ctx}: duplicate DOI in notable_citing_works: {doi!r}")
            seen_citing_doi.add(doi_norm)

        _validate_pmid(cw.get("pmid"), ctx)
        _validate_pmcid(cw.get("pmcid"), ctx)

        yr = cw.get("year")
        if isinstance(yr, bool) or not isinstance(yr, int) or not (2022 <= yr <= 2027):
            raise CitationError(f"{ctx}: invalid year {yr!r}")
        if not _is_nonempty_str(cw.get("title"), min_len=5):
            raise CitationError(f"{ctx}: missing or too-short title")
        _validate_authors(cw.get("authors"), ctx)
        if not _is_nonempty_str(cw.get("venue"), min_len=2):
            raise CitationError(f"{ctx}: missing venue")

        theme = cw.get("theme_category")
        if theme not in ALLOWED_THEMES:
            raise CitationError(f"{ctx}: unknown theme_category {theme!r}")

        cseeds = cw.get("cites_seeds")
        if not isinstance(cseeds, list) or not cseeds or len(set(cseeds)) != len(cseeds):
            raise CitationError(f"{ctx}: cites_seeds must be a non-empty deduplicated list")
        bad_seeds = [s for s in cseeds if not isinstance(s, str) or s not in seen_seed_keys]
        if bad_seeds:
            raise CitationError(f"{ctx}: unknown seed_key(s) in cites_seeds: {bad_seeds}")

        _validate_cited_by(cw.get("cited_by_count"), cw.get("cited_by_label"), ctx)
        if not _is_nonempty_str(cw.get("relevance_to_biobox"), min_len=20):
            raise CitationError(f"{ctx}: relevance_to_biobox must be >= 20 chars")

    summary = data.get("summary_counts")
    if not isinstance(summary, dict):
        raise CitationError("summary_counts must be an object")
    if summary.get("primary_works_count") != len(primaries):
        raise CitationError(
            f"summary_counts.primary_works_count={summary.get('primary_works_count')} != {len(primaries)}"
        )
    if summary.get("notable_citing_works_count") != len(citing):
        raise CitationError(
            f"summary_counts.notable_citing_works_count={summary.get('notable_citing_works_count')} != {len(citing)}"
        )
    if summary.get("mechanism_counts") != mech_counts:
        raise CitationError(
            f"summary_counts.mechanism_counts={summary.get('mechanism_counts')} != {mech_counts}"
        )
    slabel = summary.get("label")
    if not _is_nonempty_str(slabel) or ("*derived*" not in slabel and "*measured*" not in slabel):
        raise CitationError("summary_counts.label must carry '*derived*' or '*measured*' provenance (AGENTS.md §6)")


def verify_markdown_and_links(
    data: dict[str, Any],
    md_text: str,
    *,
    remote_search_text: str | None = None,
    readme_text: str | None = None,
) -> None:
    """Verify `pLM_literature_and_citations.md` contains all JSON identifiers, campaign targets, and cross-links."""
    missing_tokens: list[str] = []

    for pw in data["primary_works"]:
        sk = pw["seed_key"]
        for tok in (pw["openalex_id"], pw["doi"]):
            if tok not in md_text:
                missing_tokens.append(f"primary[{sk}] {tok}")
        if _PMID_RE.match(pw["pmid"]) and pw["pmid"] not in md_text:
            missing_tokens.append(f"primary[{sk}] PMID {pw['pmid']}")
        if _PMCID_RE.match(pw["pmcid"]) and pw["pmcid"] not in md_text:
            missing_tokens.append(f"primary[{sk}] PMCID {pw['pmcid']}")
        prep = pw.get("preprint_version")
        if isinstance(prep, dict):
            for tok in (prep["openalex_id"], prep["doi"]):
                if tok not in md_text:
                    missing_tokens.append(f"primary[{sk}].preprint {tok}")
            if _PMID_RE.match(prep["pmid"]) and prep["pmid"] not in md_text:
                missing_tokens.append(f"primary[{sk}].preprint PMID {prep['pmid']}")
            if _PMCID_RE.match(prep["pmcid"]) and prep["pmcid"] not in md_text:
                missing_tokens.append(f"primary[{sk}].preprint PMCID {prep['pmcid']}")

    for cw in data["notable_citing_works"]:
        oid = cw["openalex_id"]
        if oid not in md_text:
            missing_tokens.append(f"citing[{oid}] {oid}")
        if cw["doi"] != NO_DOI_LITERAL and cw["doi"] not in md_text:
            missing_tokens.append(f"citing[{oid}] {cw['doi']}")
        if _PMID_RE.match(cw["pmid"]) and cw["pmid"] not in md_text:
            missing_tokens.append(f"citing[{oid}] PMID {cw['pmid']}")
        if _PMCID_RE.match(cw["pmcid"]) and cw["pmcid"] not in md_text:
            missing_tokens.append(f"citing[{oid}] PMCID {cw['pmcid']}")

    if missing_tokens:
        preview = ", ".join(missing_tokens[:12])
        raise CitationError(f"pLM_literature_and_citations.md is missing {len(missing_tokens)} registry ID(s): {preview}")

    low_md = md_text.lower()
    required_campaigns = (
        ("retron", "prokaryotic RTs / retrons / DRTs"),
        ("defense island", "defense islands"),
        ("rnap", "giant / phage RNAPs"),
        ("viral dark matter", "viral dark matter"),
        ("fusion", "multi-domain fusions"),
    )
    for needle, desc in required_campaigns:
        if needle not in low_md:
            raise CitationError(f"pLM_literature_and_citations.md missing campaign matrix coverage for {desc!r}")

    if "*measured*" not in md_text:
        raise CitationError("pLM_literature_and_citations.md must label OpenAlex counts with '*measured*' (AGENTS.md §6)")

    if remote_search_text is not None and "pLM_literature_and_citations.md" not in remote_search_text:
        raise CitationError("pLM_remote_system_search.md does not cross-reference pLM_literature_and_citations.md")

    if readme_text is not None and "pLM_literature_and_citations.md" not in readme_text:
        raise CitationError("planning/README.md does not index design/pLM_literature_and_citations.md")


def query_registry(
    data: dict[str, Any],
    *,
    mechanism: str | None = None,
    seed: str | None = None,
    theme: str | None = None,
) -> dict[str, Any]:
    """Filter primary seeds and citing works deterministically."""
    primaries = list(data.get("primary_works", []))
    citing = list(data.get("notable_citing_works", []))
    if mechanism:
        primaries = [p for p in primaries if p.get("mechanism_category") == mechanism]
    if seed:
        primaries = [p for p in primaries if p.get("seed_key") == seed]
        citing = [c for c in citing if seed in c.get("cites_seeds", [])]
    if theme:
        citing = [c for c in citing if c.get("theme_category") == theme]
    return {
        "measured_date": data.get("measured_date"),
        "primary_count": len(primaries),
        "citing_count": len(citing),
        "primary_works": primaries,
        "citing_works": citing,
    }


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Card W-38f pLM literature & OpenAlex citation registry validator/CLI.")
    sub = p.add_subparsers(dest="cmd", required=True)

    vp = sub.add_parser("verify", help="Validate JSON schema, Markdown identifier parity, and cross-references.")
    vp.add_argument("--json", type=Path, default=DEFAULT_JSON, help="Path to pLM_literature_and_citations.json")
    vp.add_argument("--markdown", type=Path, default=DEFAULT_MD, help="Path to pLM_literature_and_citations.md")
    vp.add_argument(
        "--remote-search-md",
        type=Path,
        default=DEFAULT_REMOTE_SEARCH_MD,
        help="Path to pLM_remote_system_search.md",
    )
    vp.add_argument("--readme-md", type=Path, default=DEFAULT_README_MD, help="Path to planning/README.md")
    vp.add_argument("--min-primary", type=int, default=MIN_PRIMARY_WORKS)
    vp.add_argument("--min-citing", type=int, default=MIN_CITING_WORKS)

    qp = sub.add_parser("query", help="Filter primary works and citing works from JSON registry.")
    qp.add_argument("--json", type=Path, default=DEFAULT_JSON, help="Path to pLM_literature_and_citations.json")
    qp.add_argument("--mechanism", choices=ALLOWED_MECHANISMS, default=None)
    qp.add_argument("--seed", default=None, help="Filter to a primary seed_key and works citing it.")
    qp.add_argument("--theme", choices=ALLOWED_THEMES, default=None)

    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if not args.json.is_file():
            raise CitationError(f"missing JSON registry: {args.json}")
        data = json.loads(args.json.read_text(encoding="utf-8"))

        if args.cmd == "verify":
            validate_registry_data(data, min_primary=args.min_primary, min_citing=args.min_citing)
            if not args.markdown.is_file():
                raise CitationError(f"missing Markdown dossier: {args.markdown}")
            md_text = args.markdown.read_text(encoding="utf-8")
            remote_text = args.remote_search_md.read_text(encoding="utf-8") if args.remote_search_md.is_file() else None
            if args.remote_search_md and remote_text is None:
                raise CitationError(f"missing remote-search Markdown: {args.remote_search_md}")
            readme_text = args.readme_md.read_text(encoding="utf-8") if args.readme_md.is_file() else None
            if args.readme_md and readme_text is None:
                raise CitationError(f"missing planning README: {args.readme_md}")

            verify_markdown_and_links(
                data,
                md_text,
                remote_search_text=remote_text,
                readme_text=readme_text,
            )
            print(
                f"OK: verified {len(data['primary_works'])} primary works and "
                f"{len(data['notable_citing_works'])} citing works ({data['measured_date']})"
            )
            return 0

        if args.cmd == "query":
            out = query_registry(data, mechanism=args.mechanism, seed=args.seed, theme=args.theme)
            print(json.dumps(out, indent=2, sort_keys=False))
            return 0

    except (CitationError, json.JSONDecodeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
