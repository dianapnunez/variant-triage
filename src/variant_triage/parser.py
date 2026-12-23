from pathlib import Path
from variant_triage.models import Variant

class VCFParser:
    def __init__(self, min_qual: float = 30.0, min_depth: int = 10, pass_only: bool = True) -> None:
        self.min_qual = min_qual
        self.min_depth = min_depth
        self.pass_only = pass_only

    def parse(self, path: str | Path) -> list[Variant]:
        variants: list[Variant] = []
        with open(path, "r", encoding="utf-8") as fh:
            for line_num, line in enumerate(fh, start=1):
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split("\t")
                if len(parts) < 8:
                    raise ValueError(f"Malformed VCF line {line_num}: expected at least 8 columns")
                
                chrom, pos, _vid, ref, alt, qual, flt, info = parts[:8]
                q_val = None if qual == "." else float(qual)
                dp = self._extract_int(info, "DP")
                af = self._extract_float(info, "AF")

                variant = Variant(
                    chrom=chrom,
                    pos=int(pos),
                    ref=ref,
                    alt=alt,
                    qual=q_val,
                    filter_status=flt,
                    depth=dp,
                    vaf=af,
                )
                if self._passes_filters(variant):
                    variants.append(variant)
        return variants

    def _passes_filters(self, v: Variant) -> bool:
        if self.pass_only and v.filter_status not in ("PASS", "."):
            return False
        if v.qual is not None and v.qual < self.min_qual:
            return False
        if v.depth is not None and v.depth < self.min_depth:
            return False
        return True

    @staticmethod
    def _extract_int(info: str, key: str) -> int | None:
        for item in info.split(";"):
            if item.startswith(f"{key}="):
                try:
                    return int(item.split("=", 1)[1].split(",")[0])
                except ValueError:
                    return None
        return None

    @staticmethod
    def _extract_float(info: str, key: str) -> float | None:
        for item in info.split(";"):
            if item.startswith(f"{key}="):
                try:
                    return float(item.split("=", 1)[1].split(",")[0])
                except ValueError:
                    return None
        return None
