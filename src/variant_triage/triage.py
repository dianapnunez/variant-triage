"""Heuristic variant prioritization and triage tiering for annotated VCF calls."""

from dataclasses import dataclass
from variant_triage.models import Variant

HIGH_IMPACT_CONSEQUENCES = {
    "stop_gained",
    "frameshift_variant",
    "splice_donor_variant",
    "splice_acceptor_variant",
    "start_lost",
    "stop_lost",
}

MODERATE_IMPACT_CONSEQUENCES = {
    "missense_variant",
    "inframe_deletion",
    "inframe_insertion",
    "protein_altering_variant",
}


@dataclass(frozen=True)
class TriagedVariant:
    """Immutable record pairing a Variant with VEP evidence and a triage score."""

    variant: Variant
    genes: tuple[str, ...]
    consequence: str
    score: int
    tier: str
    rationale: str

    def to_dict(self) -> dict[str, object]:
        """Serialize the triaged variant record into a JSON-compatible dictionary.

        @return: dictionary containing genomic coordinates, evidence, score, and tier
        """
        return {
            "chrom": self.variant.chrom,
            "pos": self.variant.pos,
            "ref": self.variant.ref,
            "alt": self.variant.alt,
            "genes": list(self.genes),
            "consequence": self.consequence,
            "depth": self.variant.depth,
            "allele_freq": self.variant.allele_freq,
            "score": self.score,
            "tier": self.tier,
            "rationale": self.rationale,
        }


class VariantTriager:
    """Score and rank annotated variants into HIGH, MODERATE, and LOW triage tiers."""

    def __init__(self, high_threshold: int = 70, moderate_threshold: int = 45) -> None:
        """Initialize the triager with score cutoffs for HIGH and MODERATE tiers.

        @param high_threshold: minimum score required for HIGH priority classification
        @param moderate_threshold: minimum score required for MODERATE priority classification
        """
        self.high_threshold = high_threshold
        self.moderate_threshold = moderate_threshold

    def triage(
        self, variants: list[Variant], annotations: dict[str, dict]
    ) -> list[TriagedVariant]:
        """Score, classify, and sort variants from highest to lowest priority.

        @param variants: list of quality-filtered Variant records
        @param annotations: mapping from Ensembl region strings to VEP response payloads
        @return: list of TriagedVariant records sorted by descending score
        """
        triaged = [
            self._score_one(variant, annotations.get(variant.ensembl_vep_region, {}))
            for variant in variants
        ]
        return sorted(
            triaged,
            key=lambda item: (-item.score, item.variant.clean_chrom, item.variant.pos),
        )

    @staticmethod
    def summarize_tiers(triaged: list[TriagedVariant]) -> dict[str, int]:
        """Count how many triaged variants fall into each priority tier.

        @param triaged: list of TriagedVariant records
        @return: dictionary mapping HIGH, MODERATE, and LOW to their variant counts
        """
        counts = {"HIGH": 0, "MODERATE": 0, "LOW": 0}
        for item in triaged:
            if item.tier in counts:
                counts[item.tier] += 1
        return counts

    def _score_one(self, variant: Variant, vep_data: dict) -> TriagedVariant:
        """Compute the heuristic score, tier, and rationale for a single variant.

        @param variant: Variant object being evaluated
        @param vep_data: decoded Ensembl VEP response dictionary for this variant
        @return: populated TriagedVariant record
        """
        consequence = str(vep_data.get("most_severe_consequence", "unknown"))
        genes = self._extract_genes(vep_data)

        impact_pts = self._score_consequence(consequence)
        af_pts = self._score_allele_freq(variant.allele_freq)
        dp_pts = self._score_depth(variant.depth)
        total_score = impact_pts + af_pts + dp_pts

        if total_score >= self.high_threshold:
            tier = "HIGH"
        elif total_score >= self.moderate_threshold:
            tier = "MODERATE"
        else:
            tier = "LOW"

        rationale = (
            f"consequence={consequence} ({impact_pts}pts), "
            f"AF={variant.allele_freq} ({af_pts}pts), "
            f"DP={variant.depth} ({dp_pts}pts)"
        )
        return TriagedVariant(
            variant=variant,
            genes=genes,
            consequence=consequence,
            score=total_score,
            tier=tier,
            rationale=rationale,
        )

    @staticmethod
    def _extract_genes(vep_data: dict) -> tuple[str, ...]:
        """Collect sorted unique gene symbols from VEP transcript consequences.

        @param vep_data: decoded Ensembl VEP response dictionary
        @return: sorted tuple of unique gene symbols
        """
        transcripts = vep_data.get("transcript_consequences", [])
        symbols = {
            str(tc["gene_symbol"])
            for tc in transcripts
            if isinstance(tc, dict) and tc.get("gene_symbol")
        }
        return tuple(sorted(symbols))

    @staticmethod
    def _score_consequence(consequence: str) -> int:
        """Assign severity points based on the VEP most severe consequence term.

        @param consequence: Sequence Ontology consequence term from Ensembl VEP
        @return: integer severity weight (60, 40, or 15)
        """
        if consequence in HIGH_IMPACT_CONSEQUENCES:
            return 60
        if consequence in MODERATE_IMPACT_CONSEQUENCES:
            return 40
        return 15

    @staticmethod
    def _score_allele_freq(allele_freq: float | None) -> int:
        """Assign evidence points based on variant allele frequency (AF).

        @param allele_freq: variant allele frequency between 0.0 and 1.0, or None
        @return: integer weight (20, 10, or 5)
        """
        if allele_freq is None:
            return 5
        if allele_freq >= 0.05:
            return 20
        if allele_freq > 0.0:
            return 10
        return 5

    @staticmethod
    def _score_depth(depth: int | None) -> int:
        """Assign confidence points based on sequencing read depth (DP).

        @param depth: total read depth at the variant site, or None
        @return: integer weight (20, 10, or 5)
        """
        if depth is None:
            return 5
        if depth >= 50:
            return 20
        if depth >= 20:
            return 10
        return 5
