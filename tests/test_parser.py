from pathlib import Path
import pytest
from variant_triage.parser import VCFParser

FIXTURE = Path(__file__).parent.parent / "fixtures" / "sample.vcf"

def test_parser_filters_low_qual_and_depth():
    parser = VCFParser(min_qual=30.0, min_depth=10, pass_only=True)
    variants = parser.parse(FIXTURE)
    assert len(variants) == 3
    assert variants[0].clean_chrom == "7"
    assert variants[0].ensembl_vep_region == "7 140753336 140753336 A/T +"
    assert variants[2].depth is None

def test_malformed_line_raises(tmp_path: Path):
    bad_vcf = tmp_path / "bad.vcf"
    bad_vcf.write_text("chr1\t100\t.\tA\n")
    with pytest.raises(ValueError, match="Malformed VCF"):
        VCFParser().parse(bad_vcf)

def test_parser_splits_multiallelic_sites_and_skips_spanning_deletions(tmp_path):
    vcf_file = tmp_path / "multiallelic.vcf"
    vcf_file.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr7\t140753336\t.\tA\tT,G,*\t99.0\tPASS\tDP=80;AF=0.25,0.04,0.01\n"
    )
    variants = VCFParser().parse(vcf_file)
    assert len(variants) == 2
    assert variants[0].alt == "T"
    assert variants[0].allele_freq == 0.25
    assert variants[0].depth == 80
    assert variants[1].alt == "G"
    assert variants[1].allele_freq == 0.04
    assert variants[1].depth == 80
