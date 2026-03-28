# sc-study-search

Search across multiple genomics databases to find single-cell 10x sequencing studies on human cancer and autoimmune diseases, then classify each study's raw data availability and metadata completeness.

## What it does

This script queries three public databases:

- **NCBI GEO** (Gene Expression Omnibus) -- the primary source; studies are individually validated via SOFT headers
- **EBI Single Cell Expression Atlas (SCXA)** -- a curated atlas of reprocessed single-cell experiments
- **CZ CELLxGENE Discover Census** -- a curated collection of annotated single-cell datasets

It produces a CSV file listing every matching study with:
- Accession ID, title, abstract, sample count
- Source database
- Raw data availability tier (definite / controlled-access / ambiguous / none)
- Whether clinical metadata CSVs are attached
- Whether a paper reference (PDF or PubMed link) exists
- A composite `all_criteria_met` flag

## Pipeline

```mermaid
flowchart TD
    P0a[Phase 0a: Build disease keywords\nDOID ontology - cancer + autoimmune\nMONDO ontology - immune + inflammatory] --> P0b
    P0b[Phase 0b: Build MONDO ID sets\nfor CELLxGENE filtering] --> P1

    P1[Phase 1: Search GEO\nbatched esearch POST] --> Dedup
    P1b[Phase 1b: Search SCXA\ntext matching with word-boundary regex] --> Dedup
    P1c[Phase 1c: Search CELLxGENE Census\nontology-ID filtering via SDK] --> Dedup

    P0b --> P1b
    P0b --> P1c

    Dedup[Deduplication\naccession + title similarity] --> P2
    P2[Phase 2: Fetch GEO summaries\nesummary POST in batches] --> PostDedup
    PostDedup[Post-Phase-2 accession dedup] --> Split

    Split{Has GSE\naccession?}
    Split -->|Yes| P3[Phase 3: SOFT header validation\nraw data tier + CSV + paper ref]
    Split -->|No| Catalog[Apply catalog defaults\nSCXA=definite / CXG=ambiguous]

    P3 --> P4[Phase 4: Write CSV]
    Catalog --> P4
    P4 --> P5[Phase 5: Print summary report]
```

## Design decisions

### Ontology-driven keyword generation

Rather than maintaining a hardcoded list of disease names, the script dynamically generates keywords from two ontologies:

- **Disease Ontology (DOID)**: traverses the subgraphs rooted at "cancer" (DOID:162) and "autoimmune disease" (DOID:417), collecting every descendant's name and synonyms. This captures hundreds of specific cancer subtypes and autoimmune conditions that would be impractical to enumerate manually.
- **Monarch Disease Ontology (MONDO)**: supplements DOID with immune system disorder and inflammatory disease terms that DOID may lack (e.g., certain inflammatory bowel conditions, rare immune disorders). Also provides ontology IDs used for precise filtering in CELLxGENE.

A hardcoded fallback list is used only if ontology loading fails entirely.

### Three complementary data sources

- **GEO** has the broadest coverage but requires per-study validation (SOFT header download) to determine raw data availability and metadata quality.
- **SCXA** is smaller but curated -- every experiment has been reprocessed, guaranteeing raw data exists in ArrayExpress/ENA. Many SCXA experiments map back to GEO via their accession IDs.
- **CELLxGENE** provides precise ontology-based filtering via the Census SDK, catching datasets that may not appear in text-based searches. Its datasets are annotated with MONDO IDs, enabling exact disease matching rather than fuzzy text search.

Studies are deduplicated across sources using accession IDs and title similarity (>80% token overlap). SCXA studies with GEO accessions are routed through full SOFT validation rather than relying on catalog defaults.

### Tiered raw data classification

For single-cell 10x studies, raw FASTQ files are almost never deposited as GEO supplementary files. Instead, they live in the Sequence Read Archive (SRA), linked from GEO via `!Series_relation` lines. The tiering reflects this:

| Tier | Meaning | How detected |
|------|---------|--------------|
| **definite** | Raw data is publicly accessible | SRA or BioProject relation link in SOFT header, or FASTQ/SRA files in supplementary |
| **controlled_access** | Raw data exists but requires application | EGA or dbGaP mentioned in summary/design (without a public SRA link) |
| **ambiguous** | May be processed, not raw | BAM/CRAM files in supplementary (could be aligned, not raw) |
| **none** | No raw data signal found | None of the above detected |

### SOFT header validation over esummary

The NCBI `esummary` API returns limited metadata (title, sample count, a `suppFile` string). It does not expose SRA/BioProject relation links, individual supplementary file URLs, or PubMed IDs reliably. Downloading the SOFT header for each study (via `acc.cgi`) provides the authoritative source for all of these, at the cost of one HTTP request per study.

### Caching and resumability

Phase 3 (SOFT validation) is the bottleneck -- thousands of HTTP requests at 3 req/sec (or 10 with an API key). The script uses a JSON checkpoint file (`.cache.json`) with:

- **Per-phase caching**: each phase stores its results under a key that includes a hash of its inputs (disease terms, UIDs, MONDO IDs). If inputs change, the cache auto-invalidates for that phase.
- **Per-study caching in Phase 3**: each validated study is written to the cache immediately, so interrupting and restarting skips already-validated studies.
- **Atomic writes**: cache is written to a `.tmp` file and renamed, preventing corruption from interrupted writes.

Use `--fresh` to discard the cache and start from scratch.

### Rate limiting and retries

NCBI enforces rate limits: 3 requests/second without an API key, 10 with one. The script respects this with a configurable delay between requests and retries with exponential backoff (up to 3 attempts) for transient failures.

## Quick start

### Prerequisites

- [uv](https://docs.astral.sh/uv/) (Python package manager)
- Python 3.12+ (uv will install it automatically if needed)

### Install and run

```bash
git clone https://github.com/OmryAr/sc-study-search.git
cd sc-study-search
uv run geo_search.py
```

The script will:
1. Download and cache the DOID and MONDO ontology files (~58 MB total, cached for 7 days)
2. Search all three databases
3. Validate each GEO study via SOFT headers (this takes a while -- progress is logged to stderr)
4. Write results to `geo_results.csv`

### Optional: NCBI API key (3.3x faster)

Register for a free API key at [NCBI](https://www.ncbi.nlm.nih.gov/account/settings/) and export it:

```bash
export NCBI_API_KEY="your_key_here"
uv run geo_search.py
```

### CLI flags

| Flag | Effect |
|------|--------|
| `--fresh` | Ignore the cache file, start all phases from scratch |

## Output schema

| Column | Type | Description |
|--------|------|-------------|
| `accession` | string | GEO Series ID (GSE*), SCXA accession, or CELLxGENE dataset ID |
| `title` | string | Study title or experiment description |
| `summary` | string | Study abstract / summary |
| `n_samples` | int | Number of samples (from SOFT header or source catalog) |
| `source` | string | `GEO`, `SCXA`, or `CELLxGENE` |
| `raw_tier` | string | `definite`, `controlled_access`, `ambiguous`, or `none` |
| `has_clinical_csv` | bool | Whether tabular metadata files (CSV/TSV/XLSX) were found in supplementary |
| `has_paper_ref` | bool | Whether a PDF file or PubMed ID is associated with the study |
| `raw_data_location` | string | Where raw data was detected (e.g., `SRA;BioProject`, `EGA`, `ArrayExpress/ENA`) |
| `pubmed_id` | string | Semicolon-separated PubMed IDs |
| `all_criteria_met` | bool | True if raw tier is definite or controlled AND has clinical CSV AND has paper ref |

## License

MIT
