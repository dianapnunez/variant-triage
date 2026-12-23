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
