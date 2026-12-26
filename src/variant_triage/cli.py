"""Command-line interface for somatic variant parsing, annotation, and triage."""

import argparse
import csv
import io
import json
import sys
from pathlib import Path
from typing import Sequence

from variant_triage.client import EnsemblVEPClient
from variant_triage.parser import VCFParser
from variant_triage.triage import TriagedVariant, VariantTriager

CSV_COLUMNS = (
    "chrom",
    "pos",
    "ref",
    "alt",
    "genes",
    "consequence",
    "clin_sig",
    "gnomad_af",
    "depth",
    "allele_freq",
    "score",
    "tier",
    "rationale",
)

def build_parser() -> argparse.ArgumentParser:
    """Construct the CLI argument parser for variant triage.

    @return: configured ArgumentParser instance
    """
    parser = argparse.ArgumentParser(
        prog="variant-triage",
        description="Parse, annotate, and prioritize somatic variants from a VCF file.",
    )
    parser.add_argument("vcf_path", type=Path, help="Path to the input VCF file.")
    parser.add_argument(
        "--assembly",
        choices=("hg38", "hg19"),
        default="hg38",
        help="Reference genome assembly for Ensembl VEP queries (default: hg38).",
    )
    parser.add_argument(
        "--min-qual",
        type=float,
        default=30.0,
        help="Minimum variant QUAL score threshold (default: 30.0).",
    )
    parser.add_argument(
        "--min-depth",
        type=int,
        default=10,
        help="Minimum sequencing read depth (DP) threshold (default: 10).",
    )
    parser.add_argument(
        "--include-filtered",
        action="store_true",
        help="Include variants whose FILTER column is not PASS or '.'.",
    )
    parser.add_argument(
        "--format",
        dest="output_format",
        choices=("table", "json", "csv"),
        default="table",
        help="Output format for prioritized variants (default: table).",
    )
    parser.add_argument(
        "-o",
        "--output",
        dest="output_path",
        type=Path,
        default=None,
        help="Optional output file path to write the report instead of stdout.",
    )
    parser.add_argument(
        "--cache-path",
        type=Path,
        default=None,
        help="Optional custom SQLite path for caching Ensembl VEP responses.",
    )
    return parser

def format_table(ranked: Sequence[TriagedVariant]) -> str:
    """Render ranked variants as an aligned plain-text table.

    @param ranked: ordered sequence of TriagedVariant records
    @return: multi-line formatted table string
    """
    if not ranked:
        return "No variants passed filtering criteria."

    headers = ("TIER", "SCORE", "LOCUS", "CHANGE", "GENES", "CONSEQUENCE", "CLINVAR", "GNOMAD_AF")
    rows = [
        (
            item.tier,
            str(item.score),
            f"{item.variant.chrom}:{item.variant.pos}",
            f"{item.variant.ref}>{item.variant.alt}",
            ",".join(item.genes) if item.genes else "-",
            item.consequence,
            ",".join(item.evidence.clin_sig) if item.evidence.clin_sig else "-",
            f"{item.evidence.gnomad_af:.5g}" if item.evidence.gnomad_af is not None else "-",
        )
        for item in ranked
    ]
    widths = [
        max(len(headers[col]), *(len(row[col]) for row in rows))
        for col in range(len(headers))
    ]
    sep = "  "
    header_line = sep.join(headers[i].ljust(widths[i]) for i in range(len(headers)))
    divider = sep.join("-" * widths[i] for i in range(len(headers)))
    body_lines = [
        sep.join(row[i].ljust(widths[i]) for i in range(len(headers)))
        for row in rows
    ]
    return "\n".join([header_line, divider, *body_lines])

def format_csv(ranked: Sequence[TriagedVariant]) -> str:
    """Render ranked variants as comma-separated values (CSV).

    @param ranked: ordered sequence of TriagedVariant records
    @return: CSV string with header row and semicolon-delimited list fields
    """
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=CSV_COLUMNS, lineterminator="\n")
    writer.writeheader()
    for item in ranked:
        row = item.to_dict()
        row["genes"] = ";".join(item.genes)
        row["clin_sig"] = ";".join(item.evidence.clin_sig)
        writer.writerow(row)
    return buffer.getvalue().rstrip("\n")

def run_triage(args: argparse.Namespace) -> str:
    """Execute the end-to-end VCF triage workflow and return formatted output.

    @param args: parsed CLI namespace from build_parser()
    @return: formatted table, JSON, or CSV output string
    """
    vcf_parser = VCFParser(
        min_qual=args.min_qual,
        min_depth=args.min_depth,
        pass_only=not args.include_filtered,
    )
    variants = vcf_parser.parse(args.vcf_path)
    if not variants:
        if args.output_format == "json":
            return "[]"
        if args.output_format == "csv":
            return ",".join(CSV_COLUMNS)
        return "No variants passed filtering criteria."

    client_kwargs: dict = {"assembly": args.assembly}
    if args.cache_path is not None:
        client_kwargs["cache_path"] = args.cache_path

    client = EnsemblVEPClient(**client_kwargs)
    annotations = client.annotate(variants)
    ranked = VariantTriager().triage(variants, annotations)

    if args.output_format == "json":
        return json.dumps([item.to_dict() for item in ranked], indent=2)
    if args.output_format == "csv":
        return format_csv(ranked)
    return format_table(ranked)

def main(argv: Sequence[str] | None = None) -> int:
    """CLI entry point for variant-triage.

    @param argv: optional argument list (defaults to sys.argv[1:])
    @return: process exit code (0 on success, 1 on runtime/input error)
    """
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        output = run_triage(args)
        if args.output_path is not None:
            args.output_path.parent.mkdir(parents=True, exist_ok=True)
            args.output_path.write_text(output + "\n", encoding="utf-8")
            print(f"Wrote {args.output_format} report to {args.output_path}", file=sys.stderr)
            return 0
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    print(output)
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
