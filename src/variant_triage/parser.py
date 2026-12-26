"""VCF file parser and quality filter for genomic variant calls."""

from pathlib import Path

from variant_triage.models import Variant

class VCFParser:
    """Parse VCF files into Variant records while filtering low-quality calls."""

    def __init__(
        self, min_qual: float = 30.0, min_depth: int = 10, pass_only: bool = True
    ) -> None:
        """Initialize the parser with minimum quality and read-depth thresholds.

        @param min_qual: minimum Phred-scaled QUAL score required to retain a variant
        @param min_depth: minimum read depth (DP) required when DP is present
        @param pass_only: when True, reject rows whose FILTER column is not PASS or '.'
        """
        self.min_qual = min_qual
        self.min_depth = min_depth
        self.pass_only = pass_only

    def parse(self, vcf_path: str | Path) -> list[Variant]:
        """Read a VCF file and return Variant records that pass quality filters.

        @param vcf_path: filesystem path to the input VCF file
        @return: list of Variant objects passing FILTER, QUAL, and DP thresholds
        """
        variants: list[Variant] = []
        with Path(vcf_path).open("r", encoding="utf-8") as handle:
            for line_num, raw_line in enumerate(handle, start=1):
                line = raw_line.strip()
                if not line or line.startswith("#"):
                    continue
                variants.extend(self._parse_line(line, line_num))
        return variants

    def count(self, vcf_path: str | Path) -> int:
        """Count how many variants in a VCF file pass quality filters.

        @param vcf_path: filesystem path to the input VCF file
        @return: number of retained Variant records
        """
        return len(self.parse(vcf_path))

    def _parse_line(self, line: str, line_num: int) -> list[Variant]:
        """Validate and expand one non-header VCF line into per-allele Variant objects.

        @param line: stripped tab-delimited VCF data line
        @param line_num: 1-based line number in the VCF file for error reporting
        @return: list of Variant objects passing thresholds (empty if filtered out)
        """
        cols = line.split("\t")
        if len(cols) < 8:
            raise ValueError(
                f"Malformed VCF line {line_num}: expected >=8 columns, got {len(cols)}"
            )

        qual = None if cols[5] == "." else float(cols[5])
        depth = self._extract_int(cols[7], "DP")
        if self.pass_only and cols[6] not in ("PASS", "."):
            return []
        if qual is not None and qual < self.min_qual:
            return []
        if depth is not None and depth < self.min_depth:
            return []

        alt_alleles = cols[4].split(",")
        allele_freqs = self._extract_float_list(cols[7], "AF")
        variants: list[Variant] = []
        for idx, alt in enumerate(alt_alleles):
            if not alt or alt in (".", "*"):
                continue
            af_val = allele_freqs[idx] if idx < len(allele_freqs) else None
            variants.append(
                Variant(
                    chrom=cols[0],
                    pos=int(cols[1]),
                    ref=cols[3],
                    alt=alt,
                    qual=qual,
                    filter_status=cols[6],
                    depth=depth,
                    allele_freq=af_val,
                )
            )
        return variants

    @staticmethod
    def _extract_int(info: str, key: str) -> int | None:
        """Extract an integer value for a tag from a semicolon-delimited VCF INFO field.

        @param info: raw VCF INFO column string
        @param key: INFO field tag name to look up (such as 'DP')
        @return: parsed integer value if present and valid, otherwise None
        """
        for item in info.split(";"):
            if item.startswith(f"{key}="):
                try:
                    return int(item.split("=", 1)[1].split(",")[0])
                except ValueError:
                    return None
        return None

    @staticmethod
    def _extract_float_list(info: str, key: str) -> list[float | None]:
        """Extract a comma-separated list of floats for a tag from a VCF INFO field.

        @param info: raw VCF INFO column string
        @param key: INFO field tag name to look up (such as 'AF')
        @return: list of parsed floats (or None for missing/invalid entries)
        """
        for item in info.split(";"):
            if item.startswith(f"{key}="):
                raw_values = item.split("=", 1)[1].split(",")
                parsed: list[float | None] = []
                for raw in raw_values:
                    try:
                        parsed.append(None if raw == "." else float(raw))
                    except ValueError:
                        parsed.append(None)
                return parsed
        return []
