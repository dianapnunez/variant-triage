"""Data models representing genomic variants for somatic triage."""

from dataclasses import dataclass


# Dataclass holds the 8 standard VCF fields needed for filtering and VEP queries
# pylint: disable=too-many-instance-attributes
@dataclass(frozen=True)
class Variant:
    """Immutable representation of a single VCF genomic variant call."""

    chrom: str
    pos: int
    ref: str
    alt: str
    qual: float | None
    filter_status: str
    depth: int | None = None
    allele_freq: float | None = None

    @property
    def clean_chrom(self) -> str:
        """Return the chromosome identifier without a leading 'chr' prefix.

        @return: normalized chromosome name such as '7' or 'X'
        """
        return self.chrom.removeprefix("chr")

    @property
    def ensembl_vep_region(self) -> str:
        """Format the variant coordinates for the Ensembl VEP region endpoint.

        @return: space-delimited region string formatted as 'chrom start end allele +'
        """
        end = self.pos + len(self.ref) - 1
        return f"{self.clean_chrom} {self.pos} {end} {self.ref}/{self.alt} +"
