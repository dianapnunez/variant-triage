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

PATHOGENIC_TERMS = {"pathogenic", "likely_pathogenic"}
BENIGN_TERMS = {"benign", "likely_benign"}
GNOMAD_FREQ_KEYS = ("gnomade", "gnomadg", "gnomad", "af")


@dataclass(frozen=True)
class ClinicalEvidence:
    """Extracted ClinVar and gnomAD population evidence from VEP colocated variants."""

    clin_sig: tuple[str, ...] = ()
    gnomad_af: float | None = None


@dataclass(frozen=True)
class TriagedVariant:
    """Immutable record pairing a Variant with VEP evidence and a triage score."""

    variant: Variant
    genes: tuple[str, ...]
    consequence: str
    score: int
    tier: str
    rationale: str
    evidence: ClinicalEvidence = ClinicalEvidence()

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
            "clin_sig": list(self.evidence.clin_sig),
            "gnomad_af": self.evidence.gnomad_af,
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
        evidence = self._extract_clinical_evidence(vep_data, variant.alt)

        impact_pts = self._score_consequence(consequence)
        af_pts = self._score_allele_freq(variant.allele_freq)
        dp_pts = self._score_depth(variant.depth)
        clinvar_pts = self._score_clinvar(evidence.clin_sig)
        gnomad_pts = self._score_gnomad(evidence.gnomad_af)

        total_score = max(0, impact_pts + af_pts + dp_pts + clinvar_pts + gnomad_pts)
        tier = self._assign_tier(total_score)
        clin_label = ",".join(evidence.clin_sig) if evidence.clin_sig else "none"
        rationale = (
            f"consequence={consequence} ({impact_pts}pts), "
            f"AF={variant.allele_freq} ({af_pts}pts), "
            f"DP={variant.depth} ({dp_pts}pts), "
            f"ClinVar={clin_label} ({clinvar_pts:+d}pts), "
            f"gnomAD={evidence.gnomad_af} ({gnomad_pts:+d}pts)"
        )
        return TriagedVariant(
            variant=variant,
            genes=genes,
            consequence=consequence,
            score=total_score,
            tier=tier,
            rationale=rationale,
            evidence=evidence,
        )

    def _assign_tier(self, score: int) -> str:
        """Map a numeric triage score to HIGH, MODERATE, or LOW priority.

        @param score: computed integer priority score
        @return: triage tier string
        """
        if score >= self.high_threshold:
            return "HIGH"
        if score >= self.moderate_threshold:
            return "MODERATE"
        return "LOW"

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

    @classmethod
    def _extract_clinical_evidence(cls, vep_data: dict, alt: str) -> ClinicalEvidence:
        """Extract ClinVar significance and maximum gnomAD AF from colocated variants.

        @param vep_data: decoded Ensembl VEP response dictionary
        @param alt: alternate allele string to match in VEP frequency maps
        @return: ClinicalEvidence containing sorted ClinVar terms and max gnomAD AF
        """
        colocated = vep_data.get("colocated_variants", [])
        if not isinstance(colocated, list):
            return ClinicalEvidence()

        clin_terms: set[str] = set()
        max_af: float | None = None
        for entry in colocated:
            if not isinstance(entry, dict):
                continue
            raw_sig = entry.get("clin_sig", [])
            if isinstance(raw_sig, list):
                clin_terms.update(str(term).lower() for term in raw_sig if term)
            entry_af = cls._extract_entry_gnomad_af(entry, alt)
            if entry_af is not None and (max_af is None or entry_af > max_af):
                max_af = entry_af

        return ClinicalEvidence(clin_sig=tuple(sorted(clin_terms)), gnomad_af=max_af)

    @staticmethod
    def _extract_entry_gnomad_af(entry: dict, alt: str) -> float | None:
        """Extract the highest gnomAD/population allele frequency for an allele.

        @param entry: single colocated_variants dictionary from Ensembl VEP
        @param alt: alternate allele string
        @return: maximum population allele frequency float, or None if unavailable
        """
        frequencies = entry.get("frequencies", {})
        if not isinstance(frequencies, dict):
            return None
        allele_freqs = frequencies.get(alt) or frequencies.get(alt.upper())
        if not isinstance(allele_freqs, dict):
            return None

        values: list[float] = []
        for key in GNOMAD_FREQ_KEYS:
            raw_val = allele_freqs.get(key)
            if isinstance(raw_val, (int, float)):
                values.append(float(raw_val))
        return max(values) if values else None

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
        """Assign evidence points based on somatic variant allele frequency (AF).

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

    @staticmethod
    def _score_clinvar(clin_sig: tuple[str, ...]) -> int:
        """Adjust score based on ClinVar clinical significance annotations.

        @param clin_sig: normalized lowercase ClinVar significance terms
        @return: positive boost for pathogenic terms or penalty for benign terms
        """
        terms = set(clin_sig)
        if terms & PATHOGENIC_TERMS:
            return 25
        if terms & BENIGN_TERMS:
            return -30
        return 0

    @staticmethod
    def _score_gnomad(gnomad_af: float | None) -> int:
        """Adjust score based on gnomAD germline population allele frequency.

        @param gnomad_af: maximum gnomAD allele frequency, or None if absent
        @return: penalty for common polymorphisms or slight boost for novel/rare variants
        """
        if gnomad_af is None or gnomad_af < 0.0001:
            return 5
        if gnomad_af >= 0.01:
            return -40
        if gnomad_af >= 0.001:
            return -15
        return 0
