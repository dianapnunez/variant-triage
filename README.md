# variant-triage

A lightweight Python CLI and library for parsing somatic VCF files, annotating variants via the [Ensembl VEP REST API](https://ensembl.org), and prioritizing variants by predicted functional impact, allele frequency, and sequencing read depth.

## Features

- **VCF Parsing & Filtering**: Filters variants by `FILTER` (`PASS`/`.`), minimum `QUAL` score, and minimum read depth (`DP`).
- **Ensembl VEP Annotation with Caching**: Batch-queries Ensembl VEP (`hg38` or `hg19`), handles `429 Too Many Requests` retries automatically, and caches responses locally in SQLite.
- **Deterministic Somatic Triage**: Scores and tiers variants (`HIGH`, `MODERATE`, `LOW`) using Sequence Ontology consequence severity, allele frequency (`AF`), and read depth (`DP`).
- **Flexible CLI Output**: Outputs prioritized variants as an aligned terminal table or structured JSON.

## Installation

Requires Python 3.13+ and [`uv`](https://astral.sh).

```bash
git clone https://github.com
cd variant-triage
uv sync
```

## CLI Usage

Run the triage pipeline on a VCF file:

```bash
# Default table output (hg38, min-qual 30.0, min-depth 10)
uv run variant-triage fixtures/sample.vcf

# Output structured JSON
uv run variant-triage fixtures/sample.vcf --format json

# Query GRCh37/hg19 with custom thresholds
uv run variant-triage fixtures/sample.vcf --assembly hg19 --min-qual 50 --min-depth 20
```

### Options

| Flag | Default | Description |
| :--- | :--- | :--- |
| `vcf_path` | *(required)* | Path to the input VCF file |
| `--assembly` | `hg38` | Reference genome assembly (`hg38` or `hg19`) |
| `--min-qual` | `30.0` | Minimum `QUAL` threshold |
| `--min-depth` | `10` | Minimum read depth (`DP`) threshold |
| `--include-filtered` | `False` | Include variants where `FILTER` is not `PASS` or `.` |
| `--format` | `table` | Output format (`table` or `json`) |
| `--cache-path` | *(default cache)* | Custom SQLite database path for VEP responses |

## Development & Testing

```bash
# Run unit tests
uv run pytest -v

# Run static analysis (enforces 10.00/10 score)
uv run pylint src/variant_triage/
```
