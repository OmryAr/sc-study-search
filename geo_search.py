#!/usr/bin/env python3
"""
Multi-source search for single-cell 10x human cancer/autoimmune studies.

Sources: NCBI GEO, EBI Single Cell Expression Atlas (SCXA),
         CZ CELLxGENE Discover Census.

Disease keywords are built dynamically from two ontologies:
  - DOID (Disease Ontology) for GEO/SCXA text-based search
  - MONDO (Monarch Disease Ontology) for CELLxGENE ID-based filtering

Raw data availability is classified into tiers:
  definite         SRA/BioProject link or FASTQ/SRA files in supplementary
  controlled_access EGA/dbGaP only (no public SRA link)
  ambiguous        BAM/CRAM in supplementary (may be processed)
  none             no raw data signal detected

Results are deduplicated across sources and cached for resumability.

Usage:
  uv run geo_search.py [--fresh]

Environment:
  NCBI_API_KEY  optional; increases NCBI rate limit from 3 to 10 req/sec
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import cellxgene_census
import networkx
import obonet
import requests

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
GEO_QUERY_BASE = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
SCXA_API = "https://www.ebi.ac.uk/gxa/sc/json/experiments"
DOID_OBO_URL = (
    "https://raw.githubusercontent.com/DiseaseOntology/HumanDiseaseOntology"
    "/main/src/ontology/doid.obo"
)
MONDO_OBO_URL = "https://purl.obolibrary.org/obo/mondo.obo"

NCBI_API_KEY = os.environ.get("NCBI_API_KEY", "")
RATE_LIMIT_DELAY = 0.11 if NCBI_API_KEY else 0.35

SUMMARY_BATCH_SIZE = 200
SEARCH_TERM_BATCH_SIZE = 150
MAX_RETRIES = 3
HEALTH_INTERVAL = 50
CACHE_SAVE_INTERVAL = 25

DOID_CANCER_ROOT = "DOID:162"
DOID_AUTOIMMUNE_ROOT = "DOID:417"

MONDO_NEOPLASM_ROOT = "MONDO:0005070"
MONDO_IMMUNE_ROOT = "MONDO:0005046"
MONDO_INFLAMMATORY_ROOT = "MONDO:0021166"

CXG_TENX_ASSAY_IDS = [
    "EFO:0030003", "EFO:0009901", "EFO:0009899", "EFO:0009922",
    "EFO:0030004", "EFO:0011025", "EFO:0009900", "EFO:0022606",
    "EFO:0030059",
]
CXG_CENSUS_VERSION = "2025-11-08"  # pin for reproducibility; update periodically or use "stable"

SINGLE_CELL_TERMS = [
    '"single cell"', '"single-cell"', '"scRNA-seq"', "scRNAseq", "scRNA",
    '"sc-RNA-seq"', '"single-cell RNA"', '"single-cell transcriptom"',
    '"single cell RNA sequencing"', '"single cell sequencing"',
]

TENX_TERMS = [
    '"10x"', '"10x Genomics"', '"10x Chromium"', "Chromium", "GEX",
    "CellRanger", '"Cell Ranger"', "cellranger", '"Chromium Next GEM"',
    '"Chromium Single Cell"', '"3\' gene expression"',
    '"5\' gene expression"', '"Feature Barcode"',
]

FALLBACK_DISEASE_TERMS = [
    "cancer", "tumor", "neoplasm", "carcinoma", "lymphoma", "leukemia",
    "melanoma", "sarcoma", "glioma", "glioblastoma", "myeloma",
    "mesothelioma", "neuroblastoma", "retinoblastoma", "blastoma",
    "adenocarcinoma", "cholangiocarcinoma", "hepatocellular",
    "autoimmune", "lupus", '"rheumatoid arthritis"', '"multiple sclerosis"',
    '"inflammatory bowel"', "Crohn", '"ulcerative colitis"', "psoriasis",
    '"type 1 diabetes"', "celiac", "scleroderma", "Sjogren", "Hashimoto",
    "Graves", "vasculitis", '"myasthenia gravis"', "dermatomyositis",
    "pemphigus", '"ankylosing spondylitis"', '"alopecia areata"',
]

COMMON_FILTERS = (
    f'({" OR ".join(SINGLE_CELL_TERMS)}) '
    f'AND ({" OR ".join(TENX_TERMS)}) '
    'AND "Homo sapiens"[Organism] '
    'AND "gse"[Entry Type]'
)

DEFINITE_RAW_PATTERN = re.compile(r"\.(fastq|fq|sra)(\.gz)?$", re.IGNORECASE)
AMBIGUOUS_RAW_PATTERN = re.compile(r"\.(bam|cram)(\.gz)?$", re.IGNORECASE)
TABULAR_EXTENSIONS = re.compile(r"\.(csv|tsv|xlsx|xls)(\.gz)?$", re.IGNORECASE)
PDF_PATTERN = re.compile(r"\.pdf$", re.IGNORECASE)
SYNONYM_RE = re.compile(r'"([^"]+)"')

EGA_PATTERN = re.compile(
    r'\bEGA[SDRF]\d+\b|\bEGA\b|\bEuropean Genome[-\s]phenome Archive\b', re.IGNORECASE
)
DBGAP_PATTERN = re.compile(r'\bdbGaP\b|\bphs\d+\b', re.IGNORECASE)

RAW_TIER_DEFINITE = "definite"
RAW_TIER_AMBIGUOUS = "ambiguous"
RAW_TIER_CONTROLLED = "controlled_access"
RAW_TIER_NONE = "none"

TENX_TECH_PREFIXES = ("10x", "chromium")

SCRIPT_DIR = Path(__file__).parent
OUTPUT_FILE = SCRIPT_DIR / "geo_results.csv"
DOID_CACHE_FILE = SCRIPT_DIR / "doid.obo"
MONDO_CACHE_FILE = SCRIPT_DIR / "mondo.obo"
CACHE_FILE = SCRIPT_DIR / ".cache.json"

# ---------------------------------------------------------------------------
# Utilities
# ---------------------------------------------------------------------------

def log(msg: str) -> None:
    print(msg, file=sys.stderr, flush=True)


def request_with_retry(
    url: str,
    params: dict | None = None,
    retries_counter: dict | None = None,
    method: str = "GET",
) -> requests.Response:
    last_exc = None
    actual_params = dict(params) if params else {}
    if NCBI_API_KEY and "ncbi.nlm.nih.gov" in url:
        actual_params["api_key"] = NCBI_API_KEY

    for attempt in range(1, MAX_RETRIES + 1):
        try:
            if method.upper() == "POST":
                resp = requests.post(url, data=actual_params, timeout=60)
            else:
                resp = requests.get(url, params=actual_params, timeout=30)
            resp.raise_for_status()
            return resp
        except requests.RequestException as exc:
            last_exc = exc
            if retries_counter is not None:
                retries_counter["count"] += 1
            wait = 2**attempt
            log(f"  ⚠ Attempt {attempt}/{MAX_RETRIES} failed ({exc}), retrying in {wait}s...")
            time.sleep(wait)
    raise RuntimeError(f"Request failed after {MAX_RETRIES} attempts: {last_exc}")


def format_eta(seconds: float) -> str:
    if seconds < 60:
        return f"{seconds:.0f}s"
    m = seconds / 60
    return f"{m:.1f}m" if m < 60 else f"{m / 60:.1f}h"


def title_similarity(a: str, b: str) -> float:
    """Token overlap ratio between two titles (0-1)."""
    ta = set(a.lower().split())
    tb = set(b.lower().split())
    if not ta or not tb:
        return 0.0
    return len(ta & tb) / max(len(ta), len(tb))


# ---------------------------------------------------------------------------
# Cache
# ---------------------------------------------------------------------------

class Cache:
    def __init__(self, path: Path | str, fresh: bool = False):
        self.path = Path(path) if not isinstance(path, Path) else path
        self.data: dict[str, Any] = {}
        if not fresh and self.path.exists():
            try:
                with open(self.path) as f:
                    self.data = json.load(f)
                log(f"  Loaded checkpoint cache ({len(self.data)} keys)")
            except (json.JSONDecodeError, OSError) as exc:
                log(f"  ⚠ Cache corrupted ({exc}), starting fresh")
                self.data = {}

    def get(self, key: str, default: Any = None) -> Any:
        return self.data.get(key, default)

    def set(self, key: str, value: Any) -> None:
        self.data[key] = value

    def save(self) -> None:
        tmp = self.path.with_suffix(".tmp")
        with open(tmp, "w") as f:
            json.dump(self.data, f, separators=(",", ":"))
        tmp.replace(self.path)


# ---------------------------------------------------------------------------
# Phase 0: Disease Ontologies (DOID for text search, MONDO for CELLxGENE)
# ---------------------------------------------------------------------------

def _download_obo(url: str, cache_file: Path, label: str) -> Path:
    if cache_file.exists():
        age_h = (time.time() - cache_file.stat().st_mtime) / 3600
        if age_h < 24 * 7:
            log(f"  Using cached {cache_file.name} (age: {age_h:.1f}h)")
            return cache_file
    log(f"  Downloading {label} OBO...")
    for attempt in range(1, 4):
        try:
            resp = requests.get(url, timeout=180, stream=True)
            resp.raise_for_status()
            break
        except requests.RequestException as exc:
            if attempt == 3:
                raise
            log(f"  Retry {attempt}/3 for {label} OBO download ({exc})...")
            time.sleep(2**attempt)
    with open(cache_file, "wb") as f:
        for chunk in resp.iter_content(chunk_size=8192):
            f.write(chunk)
    log(f"  Downloaded {cache_file.stat().st_size / 1024 / 1024:.1f} MB")
    return cache_file


def extract_synonyms(node_data: dict) -> list[str]:
    return [
        m.group(1)
        for s in node_data.get("synonym", [])
        if (m := SYNONYM_RE.search(s))
    ]


def collect_ontology_terms(graph: networkx.MultiDiGraph, root_id: str) -> set[str]:
    """Collect human-readable names + synonyms from all descendants of root."""
    if root_id not in graph:
        log(f"  ⚠ Root term {root_id} not found in ontology")
        return set()
    descendants = networkx.ancestors(graph, root_id) | {root_id}
    terms: set[str] = set()
    for nid in descendants:
        data = graph.nodes[nid]
        if name := data.get("name", ""):
            terms.add(name.lower())
        for syn in extract_synonyms(data):
            terms.add(syn.lower())
    return terms


def collect_ontology_ids(graph: networkx.MultiDiGraph, root_id: str) -> set[str]:
    """Collect all descendant ontology IDs (including root)."""
    if root_id not in graph:
        log(f"  ⚠ Root term {root_id} not found in ontology")
        return set()
    return networkx.ancestors(graph, root_id) | {root_id}


def format_term_for_query(term: str) -> str:
    return f'"{term}"' if " " in term else term


def _parse_mondo_graph() -> networkx.MultiDiGraph | None:
    """Download and parse MONDO OBO, returning the graph (or None on failure)."""
    try:
        obo_path = _download_obo(MONDO_OBO_URL, MONDO_CACHE_FILE, "MONDO")
        log("  Parsing MONDO OBO with obonet...")
        graph = obonet.read_obo(str(obo_path))
        log(f"  MONDO: {graph.number_of_nodes()} nodes, {graph.number_of_edges()} edges")
        return graph
    except Exception as exc:
        log(f"  ⚠ MONDO loading failed: {exc}")
        return None


def load_disease_terms(cache: Cache, mondo_graph: networkx.MultiDiGraph | None) -> list[str]:
    """Load text terms from DOID (cancer + autoimmune) + MONDO (immune + inflammatory)."""
    log("=" * 60)
    log("Phase 0a: Building disease keyword lists for text search")
    log("=" * 60)

    cached = cache.get("phase0_disease_terms_v2")
    if cached and len(cached) > 10:
        log(f"  Using cached disease terms ({len(cached)} terms)")
        return cached

    all_terms: set[str] = set()

    # DOID: cancer + autoimmune (text terms)
    try:
        obo_path = _download_obo(DOID_OBO_URL, DOID_CACHE_FILE, "DOID")
        log("  Parsing DOID OBO with obonet...")
        doid_graph = obonet.read_obo(str(obo_path))
        log(f"  DOID: {doid_graph.number_of_nodes()} nodes, {doid_graph.number_of_edges()} edges")

        cancer = collect_ontology_terms(doid_graph, DOID_CANCER_ROOT)
        autoimmune = collect_ontology_terms(doid_graph, DOID_AUTOIMMUNE_ROOT)
        log(f"  DOID cancer terms: {len(cancer)} | autoimmune terms: {len(autoimmune)}")
        all_terms |= cancer | autoimmune
    except Exception as exc:
        log(f"  ⚠ DOID loading failed: {exc}")

    # MONDO: immune + inflammatory (text terms to fill DOID gaps)
    if mondo_graph is not None:
        mondo_immune_text = collect_ontology_terms(mondo_graph, MONDO_IMMUNE_ROOT)
        mondo_inflammatory_text = collect_ontology_terms(mondo_graph, MONDO_INFLAMMATORY_ROOT)
        new_from_mondo = (mondo_immune_text | mondo_inflammatory_text) - all_terms
        log(f"  MONDO immune terms: {len(mondo_immune_text)} | inflammatory terms: {len(mondo_inflammatory_text)}")
        log(f"  New terms from MONDO (not in DOID): {len(new_from_mondo)}")
        all_terms |= new_from_mondo

    if len(all_terms) < 10:
        log(f"  ⚠ Too few terms, falling back to hardcoded list")
        return list(FALLBACK_DISEASE_TERMS)

    formatted = [format_term_for_query(t) for t in sorted(all_terms)]
    log(f"  Combined unique disease terms: {len(formatted)}")
    cache.set("phase0_disease_terms_v2", formatted)
    cache.save()
    return formatted


def load_mondo_ids(cache: Cache, mondo_graph: networkx.MultiDiGraph | None) -> set[str]:
    """Load MONDO ontology IDs for neoplasm + immune/inflammatory diseases."""
    log("")
    log("=" * 60)
    log("Phase 0b: Building MONDO ID sets for CELLxGENE filtering")
    log("=" * 60)

    cached = cache.get("phase0_mondo_ids")
    if cached and len(cached) > 10:
        log(f"  Using cached MONDO IDs ({len(cached)} IDs)")
        return set(cached)

    if mondo_graph is None:
        log("  MONDO graph not available — CELLxGENE phase will be skipped.")
        return set()

    neoplasm = collect_ontology_ids(mondo_graph, MONDO_NEOPLASM_ROOT)
    immune = collect_ontology_ids(mondo_graph, MONDO_IMMUNE_ROOT)
    inflammatory = collect_ontology_ids(mondo_graph, MONDO_INFLAMMATORY_ROOT)

    log(f"  Neoplasm IDs: {len(neoplasm)}")
    log(f"  Immune disorder IDs: {len(immune)}")
    log(f"  Inflammatory disease IDs: {len(inflammatory)}")

    all_ids = neoplasm | immune | inflammatory
    log(f"  Combined unique MONDO IDs: {len(all_ids)}")

    cache.set("phase0_mondo_ids", sorted(all_ids))
    cache.save()
    return all_ids


# ---------------------------------------------------------------------------
# Phase 1: GEO search
# ---------------------------------------------------------------------------

def search_geo(disease_terms: list[str], cache: Cache) -> list[str]:
    """Query NCBI GEO via batched esearch POSTs, returning unique GDS UIDs.

    Queries are split into chunks to stay within URI-length limits.
    Results are cached with a hash of *disease_terms* for auto-invalidation."""
    log("")
    log("=" * 60)
    log("Phase 1: Searching GEO (batched queries)")
    log("=" * 60)

    terms_hash = hashlib.md5(",".join(disease_terms).encode()).hexdigest()[:8]
    cache_key = f"phase1_uids_{terms_hash}"
    cached = cache.get(cache_key)
    if cached:
        log(f"  Using cached UIDs ({len(cached)} UIDs)")
        return cached

    chunks = [
        disease_terms[i : i + SEARCH_TERM_BATCH_SIZE]
        for i in range(0, len(disease_terms), SEARCH_TERM_BATCH_SIZE)
    ]
    log(f"  Disease terms: {len(disease_terms)}, split into {len(chunks)} batches")

    all_uids: set[str] = set()
    for ci, chunk in enumerate(chunks, 1):
        disease_clause = "(" + " OR ".join(chunk) + ")"
        query = f"{disease_clause} AND {COMMON_FILTERS}"
        log(f"  Batch {ci}/{len(chunks)}: {len(chunk)} terms, {len(query)} chars...")

        params = {"db": "gds", "term": query, "retmax": 0, "usehistory": "y"}
        resp = request_with_retry(f"{EUTILS_BASE}/esearch.fcgi", params, method="POST")
        root = ET.fromstring(resp.text)
        total = int(root.findtext("Count", "0"))
        qk = root.findtext("QueryKey", "")
        we = root.findtext("WebEnv", "")
        log(f"    Matches: {total}")

        if total == 0:
            time.sleep(RATE_LIMIT_DELAY)
            continue

        for start in range(0, total, 10_000):
            fp = {"db": "gds", "query_key": qk, "WebEnv": we,
                  "retstart": start, "retmax": min(10_000, total - start),
                  "usehistory": "y"}
            r2 = request_with_retry(f"{EUTILS_BASE}/esearch.fcgi", fp)
            il = ET.fromstring(r2.text).find("IdList")
            if il is not None:
                all_uids.update(el.text for el in il.findall("Id") if el.text)
            time.sleep(RATE_LIMIT_DELAY)
        time.sleep(RATE_LIMIT_DELAY)

    uid_list = sorted(all_uids)
    log(f"  Total unique UIDs: {len(uid_list)}")
    cache.set(cache_key, uid_list)
    cache.save()
    return uid_list


# ---------------------------------------------------------------------------
# Phase 1b: SCXA search
# ---------------------------------------------------------------------------

def search_scxa(disease_terms_raw: list[str], cache: Cache) -> list[dict]:
    """Search EBI Single Cell Expression Atlas for matching experiments.

    Matches experiment descriptions against disease terms using word-boundary
    regex.  Short (<4 char) uppercase abbreviations are matched case-sensitively;
    ambiguous short terms are excluded and logged."""
    log("")
    log("=" * 60)
    log("Phase 1b: Searching Single Cell Expression Atlas")
    log("=" * 60)

    terms_hash = hashlib.md5(",".join(disease_terms_raw).encode()).hexdigest()[:8]
    cache_key = f"phase1b_scxa_{terms_hash}"
    cached = cache.get(cache_key)
    if cached is not None:
        log(f"  Using cached SCXA results ({len(cached)} studies)")
        return cached

    log("  Fetching SCXA experiments JSON...")
    resp = request_with_retry(SCXA_API, method="GET")
    all_experiments = resp.json().get("experiments", [])
    log(f"  Total SCXA experiments: {len(all_experiments)}")

    disease_set_raw = {t.strip('"') for t in disease_terms_raw}

    MIN_TERM_LENGTH = 4
    short_terms = {t for t in disease_set_raw if len(t) < MIN_TERM_LENGTH}
    long_terms = disease_set_raw - short_terms

    short_upper = {t for t in short_terms if t.isupper()}
    short_excluded = short_terms - short_upper

    if short_upper:
        log(f"  Short terms kept (case-sensitive): {sorted(short_upper)}")
    if short_excluded:
        log(f"  Excluded {len(short_excluded)} ambiguous short terms:")
        for t in sorted(short_excluded):
            log(f"    - '{t}'")

    usable_terms = {t.lower() for t in long_terms}

    if not usable_terms and not short_upper:
        log("  Warning: no usable disease terms for SCXA matching")
        cache.set(cache_key, [])
        cache.save()
        return []

    escaped_main = [re.escape(t) for t in sorted(usable_terms, key=len, reverse=True)]
    disease_regex = re.compile(r'\b(' + '|'.join(escaped_main) + r')\b', re.IGNORECASE) if escaped_main else None

    disease_regex_upper = None
    if short_upper:
        escaped_upper = [re.escape(t) for t in sorted(short_upper, key=len, reverse=True)]
        disease_regex_upper = re.compile(r'\b(' + '|'.join(escaped_upper) + r')\b')

    results: list[dict] = []
    for exp in all_experiments:
        if exp.get("species", "").lower() != "homo sapiens":
            continue
        techs = [t.lower() for t in exp.get("technologyType", [])]
        if not any(t.startswith(p) for t in techs for p in TENX_TECH_PREFIXES):
            continue
        original_desc = exp.get("experimentDescription", "")
        desc_lower = original_desc.lower()
        if not ((disease_regex and disease_regex.search(desc_lower)) or
                (disease_regex_upper and disease_regex_upper.search(original_desc))):
            continue

        acc = exp.get("experimentAccession", "")
        gse_id = ""
        if acc.startswith("E-GEOD-"):
            gse_id = "GSE" + acc.replace("E-GEOD-", "")

        results.append({
            "scxa_accession": acc,
            "accession": gse_id or acc,
            "title": exp.get("experimentDescription", ""),
            "summary": "",
            "n_samples": exp.get("numberOfAssays", 0),
            "pubmed_ids": [],
            "source": "SCXA",
            "technology_type": exp.get("technologyType", []),
        })

    log(f"  Matched SCXA experiments: {len(results)} (of which {sum(1 for r in results if r['accession'].startswith('GSE'))} map to GEO)")
    cache.set(cache_key, results)
    cache.save()
    return results


# ---------------------------------------------------------------------------
# Phase 1c: CELLxGENE Census (SDK with ontology-precise filtering)
# ---------------------------------------------------------------------------

def search_cellxgene(mondo_ids: set[str], cache: Cache) -> list[dict]:
    """Query CELLxGENE Discover Census for 10x human datasets matching MONDO IDs.

    Uses the cellxgene-census SDK to filter observations by organism, assay,
    and disease ontology term IDs, then aggregates per-dataset metadata."""
    log("")
    log("=" * 60)
    log("Phase 1c: Searching CELLxGENE Census (ontology-precise)")
    log("=" * 60)

    ids_hash = hashlib.md5(",".join(sorted(mondo_ids)).encode()).hexdigest()[:8] if mondo_ids else "empty"
    cache_key = f"phase1c_cxg_{ids_hash}"
    cached = cache.get(cache_key)
    if cached is not None:
        log(f"  Using cached CELLxGENE results ({len(cached)} datasets)")
        return cached

    if not mondo_ids:
        log("  No MONDO IDs available — skipping CELLxGENE phase.")
        cache.set(cache_key, [])
        cache.save()
        return []

    census = None
    try:
        log(f"  Opening CELLxGENE Census (version {CXG_CENSUS_VERSION})...")
        census = cellxgene_census.open_soma(census_version=CXG_CENSUS_VERSION)

        assay_filter = " or ".join(
            f'assay_ontology_term_id == "{tid}"' for tid in CXG_TENX_ASSAY_IDS
        )
        value_filter = (
            f"is_primary_data == True and ({assay_filter})"
            f' and disease_ontology_term_id != "PATO:0000461"'
        )

        log("  Querying Census obs for 10x human cells with disease...")
        t0 = time.monotonic()
        obs = (
            census["census_data"]["homo_sapiens"]["obs"]
            .read(
                column_names=["dataset_id", "disease", "disease_ontology_term_id"],
                value_filter=value_filter,
            )
            .concat()
            .to_pandas()
        )
        log(f"  Got {len(obs):,} cells in {time.monotonic() - t0:.1f}s")

        pairs = obs[["dataset_id", "disease", "disease_ontology_term_id"]].drop_duplicates()
        log(f"  Unique (dataset, disease) pairs: {len(pairs)}")

        def matches_target(term_str: str) -> bool:
            return any(t.strip() in mondo_ids for t in str(term_str).split("||"))

        pairs = pairs.copy()
        pairs["match"] = pairs["disease_ontology_term_id"].apply(matches_target)
        matched = pairs[pairs["match"]]
        matched_dataset_ids = set(matched["dataset_id"].unique())
        log(f"  Datasets matching neoplasm/immune/inflammatory: {len(matched_dataset_ids)}")

        dataset_info = census["census_info"]["datasets"].read().concat().to_pandas()
        dataset_info = dataset_info.set_index("dataset_id")

        results: list[dict] = []
        for ds_id in matched_dataset_ids:
            title = ""
            cell_count = 0
            collection_name = ""
            if ds_id in dataset_info.index:
                row = dataset_info.loc[ds_id]
                title = str(row.get("dataset_title", ""))
                cell_count = int(row.get("dataset_total_cell_count", 0))
                collection_name = str(row.get("collection_name", ""))

            disease_labels = sorted(
                matched[matched["dataset_id"] == ds_id]["disease"]
                .unique()
                .tolist()
            )

            results.append({
                "cxg_dataset_id": ds_id,
                "accession": f"CXG-{ds_id[:8]}",
                "title": title or collection_name,
                "summary": title,
                "n_samples": cell_count,
                "pubmed_ids": [],
                "source": "CELLxGENE",
                "disease": "; ".join(disease_labels),
            })

        log(f"  CELLxGENE datasets matched: {len(results)}")
        cache.set(cache_key, results)
        cache.save()
        return results

    except Exception as exc:
        log(f"  ⚠ CELLxGENE query failed: {exc}")
        log("  Continuing without CELLxGENE data.")
        cache.set(cache_key, [])
        cache.save()
        return []
    finally:
        if census is not None:
            try:
                census.close()
            except Exception:
                pass


# ---------------------------------------------------------------------------
# Deduplication
# ---------------------------------------------------------------------------

def deduplicate_studies(
    geo_uids: list[str],
    scxa_studies: list[dict],
    cxg_studies: list[dict],
) -> tuple[list[str], list[dict]]:
    """Deduplicate across sources, returning geo_uids unchanged plus extra
    non-GEO studies (SCXA + CELLxGENE) with CXG deduped against SCXA titles.
    A second dedup pass by accession runs in main() after Phase 2 fetches
    GEO accessions."""
    log("")
    log("=" * 60)
    log("Deduplication across sources")
    log("=" * 60)

    scxa_gse_count = sum(1 for s in scxa_studies if s["accession"].startswith("GSE"))
    scxa_only_count = len(scxa_studies) - scxa_gse_count

    log(f"  GEO UIDs: {len(geo_uids)}")
    log(f"  SCXA studies: {len(scxa_studies)} ({scxa_gse_count} map to GEO, {scxa_only_count} SCXA-only)")

    # Keep all SCXA studies — those with GSE accessions will be deduped
    # post-Phase-2 by accession against actual GEO results
    scxa_extra: list[dict] = list(scxa_studies)

    # Seed CXG dedup with SCXA titles so CXG doesn't duplicate SCXA
    all_titles: set[str] = set()
    for s in scxa_extra:
        all_titles.add(s["title"].lower().strip())

    cxg_extra: list[dict] = []
    cxg_deduped = 0
    for ds in cxg_studies:
        title_lower = ds["title"].lower().strip()
        if title_lower in all_titles:
            cxg_deduped += 1
            continue
        is_dup = False
        for existing_title in all_titles:
            if title_similarity(title_lower, existing_title) > 0.80:
                is_dup = True
                cxg_deduped += 1
                break
        if not is_dup:
            all_titles.add(title_lower)
            cxg_extra.append(ds)

    log(f"  CELLxGENE unique additions: {len(cxg_extra)} (deduped {cxg_deduped})")

    extra_studies = scxa_extra + cxg_extra
    log(f"  Total extra non-GEO studies: {len(extra_studies)}")
    return geo_uids, extra_studies


# ---------------------------------------------------------------------------
# Phase 2: Fetch GEO summaries
# ---------------------------------------------------------------------------

def fetch_summaries(uids: list[str], cache: Cache) -> list[dict]:
    """Fetch GEO document summaries (esummary) in batches via POST.

    Returns a list of study dicts with accession, title, summary, n_samples,
    and source='GEO'.  Cached with a hash of the UID list."""
    log("")
    log("=" * 60)
    log("Phase 2: Fetching GEO document summaries")
    log("=" * 60)

    uids_hash = hashlib.md5(",".join(uids).encode()).hexdigest()[:8]
    cache_key = f"phase2_summaries_{uids_hash}"
    cached = cache.get(cache_key)
    if cached:
        log(f"  Using cached summaries ({len(cached)} studies)")
        return cached

    studies: list[dict] = []
    total = len(uids)

    for bs in range(0, total, SUMMARY_BATCH_SIZE):
        be = min(bs + SUMMARY_BATCH_SIZE, total)
        batch = uids[bs:be]
        log(f"  Fetching {bs + 1}-{be} of {total}...")

        params = {"db": "gds", "id": ",".join(batch), "retmode": "xml", "version": "2.0"}
        resp = request_with_retry(f"{EUTILS_BASE}/esummary.fcgi", params, method="POST")
        root = ET.fromstring(resp.text)

        for doc in root.iter("DocumentSummary"):
            if doc.findtext("entryType", "").upper() != "GSE":
                continue

            accession = doc.findtext("Accession", "")
            gse_id = accession if accession.startswith("GSE") else f"GSE{accession}"

            pm_el = doc.find("PubMedIds")
            pmids = [e.text for e in pm_el.findall("int") if e.text] if pm_el is not None else []

            try:
                n_samples = int(doc.findtext("n_samples", "0"))
            except ValueError:
                n_samples = 0

            studies.append({
                "accession": gse_id,
                "title": doc.findtext("title", ""),
                "summary": doc.findtext("summary", ""),
                "n_samples": n_samples,
                "pubmed_ids": pmids,
                "source": "GEO",
            })

        time.sleep(RATE_LIMIT_DELAY)

    log(f"  Parsed {len(studies)} GSE series")
    cache.set(cache_key, studies)
    cache.save()
    return studies


# ---------------------------------------------------------------------------
# Phase 3: SOFT header validation (resumable)
# ---------------------------------------------------------------------------

def parse_soft_supplementary(soft_text: str) -> dict:
    """Extract metadata from a GEO SOFT header.

    Returns a dict with raw_tier, raw_data_location, has_csv, has_pdf_or_pubmed,
    pubmed_ids, and sample_count.  Checks supplementary file names, relation
    lines (SRA/BioProject), and controlled-access indicators (EGA/dbGaP)."""
    supp_files: list[str] = []
    pubmed_ids: list[str] = []
    sample_count = 0
    has_sra = False
    has_bioproject = False
    has_ega = False
    has_dbgap = False
    raw_locations: list[str] = []

    for line in soft_text.splitlines():
        if line.startswith("!Series_supplementary_file"):
            val = line.split("=", 1)[-1].strip()
            if val:
                supp_files.append(val)
        elif line.startswith("!Series_pubmed_id"):
            val = line.split("=", 1)[-1].strip()
            if val:
                pubmed_ids.append(val)
        elif line.startswith("!Series_sample_id"):
            sample_count += 1
        elif line.startswith("!Series_relation"):
            val = line.split("=", 1)[-1].strip()
            if "SRA" in val:
                has_sra = True
                if "SRA" not in raw_locations:
                    raw_locations.append("SRA")
            if "BioProject" in val:
                has_bioproject = True
                if "BioProject" not in raw_locations:
                    raw_locations.append("BioProject")
        elif line.startswith("!Series_summary") or line.startswith("!Series_overall_design"):
            val = line.split("=", 1)[-1].strip()
            if EGA_PATTERN.search(val):
                has_ega = True
            if DBGAP_PATTERN.search(val):
                has_dbgap = True

    has_definite_raw = any(DEFINITE_RAW_PATTERN.search(f) for f in supp_files)
    has_ambiguous_raw = any(AMBIGUOUS_RAW_PATTERN.search(f) for f in supp_files)

    if has_definite_raw and "supplementary" not in raw_locations:
        raw_locations.append("supplementary")
    if has_ambiguous_raw and "supplementary(BAM/CRAM)" not in raw_locations:
        raw_locations.append("supplementary(BAM/CRAM)")
    if has_ega and "EGA" not in raw_locations:
        raw_locations.append("EGA")
    if has_dbgap and "dbGaP" not in raw_locations:
        raw_locations.append("dbGaP")

    # Tiered classification — public accessibility takes priority over controlled mentions.
    # For single-cell studies, FASTQ lives in SRA (not GEO supplementary), so SRA link = definite.
    if has_definite_raw or has_sra or has_bioproject:
        raw_tier = RAW_TIER_DEFINITE
    elif has_ega or has_dbgap:
        raw_tier = RAW_TIER_CONTROLLED
    elif has_ambiguous_raw:
        raw_tier = RAW_TIER_AMBIGUOUS
    else:
        raw_tier = RAW_TIER_NONE

    has_csv = any(TABULAR_EXTENSIONS.search(f) for f in supp_files)
    has_pdf_file = any(PDF_PATTERN.search(f) for f in supp_files)
    has_pubmed = len(pubmed_ids) > 0

    return {
        "pubmed_ids_soft": pubmed_ids,
        "sample_count_soft": sample_count,
        "raw_tier": raw_tier,
        "has_csv": has_csv,
        "has_pdf_or_pubmed": has_pdf_file or has_pubmed,
        "raw_data_location": ";".join(raw_locations),
    }


def validate_studies(studies: list[dict], cache: Cache) -> list[dict]:
    """Download SOFT headers for each GEO study and enrich with validation flags.

    Populates raw_tier, has_clinical_csv, has_paper_ref, raw_data_location,
    and all_criteria_met.  Includes cache migration for legacy tier names
    and the has_pdf→has_paper_ref rename."""
    log("")
    log("=" * 60)
    log("Phase 3: Validating supplementary files via SOFT headers")
    log("=" * 60)

    validated_cache: dict[str, dict] = cache.get("phase3_validated", {})

    total = len(studies)
    retries_counter = {"count": 0}
    errors = 0
    newly_validated = 0
    start_time = time.monotonic()
    tally = {t: 0 for t in [RAW_TIER_DEFINITE, RAW_TIER_AMBIGUOUS, RAW_TIER_CONTROLLED, RAW_TIER_NONE]}
    tally.update({"csv": 0, "pdf": 0})

    for i, study in enumerate(studies):
        acc = study["accession"]

        if acc in validated_cache:
            study.update(validated_cache[acc])
            study["soft_validated"] = True
            migrated = False
            # Migrate legacy field names from older cache
            if "has_pdf" in study and "has_paper_ref" not in study:
                study["has_paper_ref"] = study.pop("has_pdf")
                migrated = True
            if study.get("raw_tier") == "probable":
                study["raw_tier"] = RAW_TIER_DEFINITE
                migrated = True
            elif study.get("raw_tier") == "controlled_access":
                loc = study.get("raw_data_location", "")
                if "SRA" in loc or "BioProject" in loc:
                    study["raw_tier"] = RAW_TIER_DEFINITE
                    migrated = True
            if migrated:
                study["all_criteria_met"] = (
                    study.get("raw_tier") in (RAW_TIER_DEFINITE, RAW_TIER_CONTROLLED)
                    and study.get("has_clinical_csv", False)
                    and study.get("has_paper_ref", False)
                )
                validated_cache[acc] = {
                    k: v for k, v in study.items()
                    if isinstance(v, (str, int, float, bool, list))
                }
            tier = study.get("raw_tier", RAW_TIER_NONE)
            tally[tier] = tally.get(tier, 0) + 1
            if study.get("has_clinical_csv"):
                tally["csv"] += 1
            if study.get("has_paper_ref"):
                tally["pdf"] += 1
            continue

        newly_validated += 1
        idx = i + 1
        log(f"  [{idx}/{total}] Checking {acc}...")

        try:
            params = {"acc": acc, "targ": "self", "form": "text", "view": "brief"}
            resp = request_with_retry(GEO_QUERY_BASE, params, retries_counter=retries_counter)
            parsed = parse_soft_supplementary(resp.text)

            if parsed["pubmed_ids_soft"]:
                study["pubmed_ids"] = parsed["pubmed_ids_soft"]
            if parsed["sample_count_soft"] > 0:
                study["n_samples"] = parsed["sample_count_soft"]

            study["soft_validated"] = True
            study["raw_tier"] = parsed["raw_tier"]
            study["has_clinical_csv"] = parsed["has_csv"]
            study["has_paper_ref"] = parsed["has_pdf_or_pubmed"]
            study["raw_data_location"] = parsed["raw_data_location"]
            study["all_criteria_met"] = (
                parsed["raw_tier"] in (RAW_TIER_DEFINITE, RAW_TIER_CONTROLLED)
                and parsed["has_csv"]
                and parsed["has_pdf_or_pubmed"]
            )

            tally[parsed["raw_tier"]] += 1
            if study["has_clinical_csv"]:
                tally["csv"] += 1
            if study["has_paper_ref"]:
                tally["pdf"] += 1

        except Exception as exc:
            errors += 1
            log(f"    ✗ Error: {exc}")
            study["soft_validated"] = True
            study["raw_tier"] = RAW_TIER_NONE
            study["has_clinical_csv"] = False
            study["has_paper_ref"] = False
            study["raw_data_location"] = ""
            study["all_criteria_met"] = False
            tally[RAW_TIER_NONE] += 1

        serializable = {k: v for k, v in study.items() if isinstance(v, (str, int, float, bool, list))}
        validated_cache[acc] = serializable
        cache.set("phase3_validated", validated_cache)

        if idx % CACHE_SAVE_INTERVAL == 0:
            cache.save()

        elapsed = time.monotonic() - start_time
        remaining = (total - idx) * (elapsed / max(newly_validated, 1))
        log(f"    ETA: {format_eta(remaining)} remaining")

        if idx % HEALTH_INTERVAL == 0:
            log("")
            log(f"  --- Health check at {idx}/{total} ---")
            log(f"  Raw tiers: definite={tally[RAW_TIER_DEFINITE]} | controlled={tally[RAW_TIER_CONTROLLED]} | ambiguous={tally[RAW_TIER_AMBIGUOUS]} | none={tally[RAW_TIER_NONE]}")
            log(f"  CSV: {tally['csv']}/{idx} | Paper ref: {tally['pdf']}/{idx}")
            log(f"  Errors: {errors} | Retries: {retries_counter['count']}")
            log("")

        time.sleep(RATE_LIMIT_DELAY)

    cache.save()
    log(f"\nValidation complete. Errors: {errors}, Retries: {retries_counter['count']}")
    return studies


# ---------------------------------------------------------------------------
# Catalog-based defaults for non-GSE extras (SCXA / CELLxGENE)
# ---------------------------------------------------------------------------

def apply_catalog_defaults(study: dict) -> None:
    """Set criteria fields for studies that cannot be SOFT-validated.

    SCXA is a curated atlas of reprocessed single-cell experiments — raw data
    always exists in ArrayExpress/ENA.  CELLxGENE Discover is a curated
    collection where raw data availability varies per dataset."""
    source = study.get("source", "")
    if source == "SCXA":
        study.setdefault("raw_tier", RAW_TIER_DEFINITE)
        study.setdefault("raw_data_location", "ArrayExpress/ENA (curated atlas)")
        study.setdefault("has_clinical_csv", False)
        study.setdefault("has_paper_ref", False)
    elif source == "CELLxGENE":
        study.setdefault("raw_tier", RAW_TIER_AMBIGUOUS)
        study.setdefault("raw_data_location", "CELLxGENE Discover (varies)")
        study.setdefault("has_clinical_csv", False)
        study.setdefault("has_paper_ref", False)
    else:
        study.setdefault("raw_tier", RAW_TIER_NONE)
        study.setdefault("has_clinical_csv", False)
        study.setdefault("has_paper_ref", False)

    study["soft_validated"] = False
    study.setdefault("raw_data_location", "")
    study.setdefault("all_criteria_met", (
        study["raw_tier"] in (RAW_TIER_DEFINITE, RAW_TIER_CONTROLLED)
        and study["has_clinical_csv"]
        and study["has_paper_ref"]
    ))


# ---------------------------------------------------------------------------
# Phase 4: Write CSV
# ---------------------------------------------------------------------------

CSV_FIELDS = [
    "accession", "title", "summary", "n_samples", "source",
    "raw_tier", "has_clinical_csv", "has_paper_ref",
    "raw_data_location",
    "pubmed_id", "all_criteria_met",
]


def write_csv(studies: list[dict]) -> None:
    """Write all studies (GEO + SCXA + CELLxGENE) to the output CSV."""
    log("")
    log("=" * 60)
    log("Phase 4: Writing CSV output")
    log("=" * 60)

    with open(OUTPUT_FILE, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=CSV_FIELDS)
        writer.writeheader()
        for s in studies:
            writer.writerow({
                "accession": s.get("accession", ""),
                "title": s.get("title", ""),
                "summary": s.get("summary", ""),
                "n_samples": s.get("n_samples", 0),
                "source": s.get("source", ""),
                "raw_tier": s.get("raw_tier", ""),
                "has_clinical_csv": s.get("has_clinical_csv", False),
                "has_paper_ref": s.get("has_paper_ref", False),
                "raw_data_location": s.get("raw_data_location", ""),
                "pubmed_id": ";".join(s.get("pubmed_ids", [])),
                "all_criteria_met": s.get("all_criteria_met", False),
            })

    log(f"  CSV written to {OUTPUT_FILE}")
    log(f"  Total rows: {len(studies)}")


# ---------------------------------------------------------------------------
# Phase 5: Summary
# ---------------------------------------------------------------------------

def print_summary(studies: list[dict]) -> None:
    """Print a human-readable summary split by validation method.

    SOFT-validated studies (GEO + SCXA with GSE accessions) get full
    tier/criteria stats.  Catalog-only studies (non-GSE SCXA, CELLxGENE)
    are reported separately with their default assumptions."""
    log("")
    log("=" * 60)
    log("FINAL SUMMARY")
    log("=" * 60)

    total = len(studies)
    validated_studies = [s for s in studies if s.get("soft_validated")]
    catalog_studies = [s for s in studies if not s.get("soft_validated")]

    geo_origin = sum(1 for s in studies if s.get("source") == "GEO")
    scxa_origin = sum(1 for s in studies if s.get("source") == "SCXA")
    cxg_origin = sum(1 for s in studies if s.get("source") == "CELLxGENE")
    soft_validated = len(validated_studies)
    catalog_only = len(catalog_studies)

    log(f"Total studies: {total}")
    log(f"  By origin:     GEO: {geo_origin} | SCXA: {scxa_origin} | CELLxGENE: {cxg_origin}")
    log(f"  By validation: SOFT-validated: {soft_validated} | catalog-only: {catalog_only}")
    if catalog_only:
        log(f"  Note: catalog-only studies have defaults based on source curation, not SOFT headers")

    geo_studies = validated_studies
    if geo_studies:
        gt = len(geo_studies)

        tier_counts = {}
        for tier in [RAW_TIER_DEFINITE, RAW_TIER_AMBIGUOUS, RAW_TIER_CONTROLLED, RAW_TIER_NONE]:
            tier_counts[tier] = sum(1 for s in geo_studies if s.get("raw_tier") == tier)

        csv_c = sum(1 for s in geo_studies if s.get("has_clinical_csv"))
        pdf_c = sum(1 for s in geo_studies if s.get("has_paper_ref"))
        all_c = sum(1 for s in geo_studies if s.get("all_criteria_met"))

        def pct(n: int) -> str:
            return f"{n:>5d}  ({n / gt * 100:5.1f}%)"

        log(f"\nSOFT-validated studies ({gt}):")
        log(f"")
        log(f"  Raw data availability (tiered):")
        log(f"    Definite  (SRA/BioProject link or FASTQ in supp):      {pct(tier_counts[RAW_TIER_DEFINITE])}")
        log(f"    Controlled (EGA/dbGaP only — needs application):      {pct(tier_counts[RAW_TIER_CONTROLLED])}")
        log(f"    Ambiguous  (BAM/CRAM in supp — may be processed):     {pct(tier_counts[RAW_TIER_AMBIGUOUS])}")
        log(f"    None:                                                  {pct(tier_counts[RAW_TIER_NONE])}")

        any_raw = gt - tier_counts[RAW_TIER_NONE]
        public_raw = tier_counts[RAW_TIER_DEFINITE]
        log(f"")
        log(f"  Aggregated raw data views:")
        log(f"    Public  (definite):                                    {pct(public_raw)}")
        log(f"    Any signal (excl. none):                               {pct(any_raw)}")

        log(f"")
        log(f"  Other criteria:")
        log(f"    With clinical CSV/TSV:                                 {pct(csv_c)}")
        log(f"    With PDF or PubMed link:                               {pct(pdf_c)}")

        log(f"")
        log(f"  ALL criteria met (definite/ctrl raw + CSV + paper ref):   {pct(all_c)}")

        for label, tiers in [
            ("definite only", {RAW_TIER_DEFINITE}),
            ("any raw signal", {RAW_TIER_DEFINITE, RAW_TIER_CONTROLLED, RAW_TIER_AMBIGUOUS}),
        ]:
            count = sum(
                1 for s in geo_studies
                if s.get("raw_tier") in tiers and s.get("has_clinical_csv") and s.get("has_paper_ref")
            )
            log(f"  ALL criteria met ({label} + CSV + paper ref):  {pct(count)}")

    if catalog_studies:
        log(f"\nCatalog-only studies ({len(catalog_studies)}):")
        src_counts: dict[str, int] = {}
        for s in catalog_studies:
            src = s.get("source", "unknown")
            src_counts[src] = src_counts.get(src, 0) + 1
        for src, cnt in sorted(src_counts.items()):
            log(f"  {src}: {cnt}")
        log(f"  Raw tier defaults: SCXA=definite (curated atlas), CELLxGENE=ambiguous (varies)")
        log(f"  Clinical CSV / paper ref: not evaluated (no SOFT header available)")

    if NCBI_API_KEY:
        log("\n  (Ran with NCBI API key — 10 req/sec)")
    else:
        log("\n  (Ran without API key — 3 req/sec. Set NCBI_API_KEY for 3.3x speedup)")

    log(f"\nOutput file: {OUTPUT_FILE}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    """Orchestrate all phases: ontology loading, multi-source search,
    deduplication, SOFT validation, CSV output, and summary report."""
    parser = argparse.ArgumentParser(description="Search GEO/SCXA/CELLxGENE for single-cell 10x studies")
    parser.add_argument("--fresh", action="store_true", help="Ignore cache, start from scratch")
    args = parser.parse_args()

    overall_start = time.monotonic()
    cache = Cache(CACHE_FILE, fresh=args.fresh)

    if NCBI_API_KEY:
        log(f"NCBI API key detected (rate: 10 req/sec)")
    else:
        log("No NCBI API key (rate: 3 req/sec). Set NCBI_API_KEY env var for faster runs.")
    log("")

    mondo_graph = _parse_mondo_graph()
    disease_terms = load_disease_terms(cache, mondo_graph)
    mondo_ids = load_mondo_ids(cache, mondo_graph)
    geo_uids = search_geo(disease_terms, cache)
    scxa_studies = search_scxa(disease_terms, cache)
    cxg_studies = search_cellxgene(mondo_ids, cache)

    geo_uids, extra_studies = deduplicate_studies(geo_uids, scxa_studies, cxg_studies)

    if not geo_uids and not extra_studies:
        log("No studies found.")
        sys.exit(0)

    geo_studies = fetch_summaries(geo_uids, cache) if geo_uids else []

    # --- Post-Phase-2 accession dedup ----------------------------------------
    geo_accessions = {s["accession"] for s in geo_studies}
    pre_dedup = len(extra_studies)
    extra_studies = [s for s in extra_studies if s["accession"] not in geo_accessions]
    post_dedup_removed = pre_dedup - len(extra_studies)
    if post_dedup_removed:
        log(f"  Post-Phase-2 dedup: removed {post_dedup_removed} extra studies already in GEO results")

    # --- Split extras: GSE-bearing ones can be SOFT-validated -----------------
    gse_extras = [s for s in extra_studies if s["accession"].startswith("GSE")]
    non_gse_extras = [s for s in extra_studies if not s["accession"].startswith("GSE")]
    if gse_extras:
        log(f"  Routing {len(gse_extras)} extra studies with GSE accessions into Phase 3 validation")
        geo_studies.extend(gse_extras)

    validated = validate_studies(geo_studies, cache) if geo_studies else []

    # --- Apply catalog-based defaults for non-GSE extras ----------------------
    for s in non_gse_extras:
        apply_catalog_defaults(s)

    all_studies = validated + non_gse_extras
    write_csv(all_studies)
    print_summary(all_studies)

    elapsed = time.monotonic() - overall_start
    log(f"\nTotal runtime: {format_eta(elapsed)}")


if __name__ == "__main__":
    main()
