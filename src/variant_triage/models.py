from dataclasses import dataclass

@dataclass(frozen=True)
class Variant:
    chrom: str
    pos: int
    ref: str
    alt: str
    qual: float | None
    filter_status: str
    depth: int | None = None
    vaf: float | None = None

    @property
    def clean_chrom(self) -> str:
        return self.chrom.removeprefix("chr")

    @property
    def ensembl_vep_region(self) -> str:
        end = self.pos + len(self.ref) - 1
        return f"{self.clean_chrom} {self.pos} {end} {self.ref}/{self.alt} +"
