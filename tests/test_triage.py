"""Unit tests for variant scoring, ClinVar/gnomAD evidence, and triage tiering."""

from variant_triage.models import Variant
from variant_triage.triage import VariantTriager


def test_triage_ranking_and_tiers():
    stop_var = Variant("chr17", 7675088, "C", "T", 99.0, "PASS", depth=120, allele_freq=0.35)
    missense_var = Variant("chr7", 140753336, "A", "T", 99.0, "PASS", depth=25, allele_freq=0.02)
    syn_var = Variant("chr1", 114713909, "G", "T", 80.0, "PASS", depth=12, allele_freq=None)
    annotations = {
        stop_var.ensembl_vep_region: {
            "most_severe_consequence": "stop_gained",
            "transcript_consequences": [{"gene_symbol": "TP53"}],
        },
        missense_var.ensembl_vep_region: {
            "most_severe_consequence": "missense_variant",
            "transcript_consequences": [{"gene_symbol": "BRAF"}],
        },
        syn_var.ensembl_vep_region: {
            "most_severe_consequence": "synonymous_variant",
            "transcript_consequences": [{"gene_symbol": "NRAS"}],
        },
    }
    triager = VariantTriager()
    ranked = triager.triage([syn_var, missense_var, stop_var], annotations)
    assert [r.tier for r in ranked] == ["HIGH", "MODERATE", "LOW"]
    assert ranked[0].genes == ("TP53",)
    assert ranked[0].score == 105
    assert ranked[1].score == 65
    assert ranked[2].score == 30
    assert ranked[0].to_dict()["tier"] == "HIGH"


def test_clinvar_and_gnomad_scoring_modifiers():
    pathogenic_var = Variant("chr7", 140753336, "A", "T", 99.0, "PASS", depth=25, allele_freq=0.02)
    common_benign_var = Variant("chr1", 114713909, "G", "T", 99.0, "PASS", depth=100, allele_freq=0.45)

    annotations = {
        pathogenic_var.ensembl_vep_region: {
            "most_severe_consequence": "missense_variant",
            "transcript_consequences": [{"gene_symbol": "BRAF"}],
            "colocated_variants": [
                {
                    "clin_sig": ["pathogenic"],
                    "frequencies": {"T": {"gnomade": 0.00001}},
                }
            ],
        },
        common_benign_var.ensembl_vep_region: {
            "most_severe_consequence": "missense_variant",
            "transcript_consequences": [{"gene_symbol": "NRAS"}],
            "colocated_variants": [
                {
                    "clin_sig": ["benign"],
                    "frequencies": {"T": {"gnomadg": 0.045}},
                }
            ],
        },
    }

    ranked = VariantTriager().triage([common_benign_var, pathogenic_var], annotations)
    assert ranked[0].variant == pathogenic_var
    assert ranked[0].tier == "HIGH"
    assert ranked[0].score == 90
    assert ranked[0].to_dict()["clin_sig"] == ["pathogenic"]
    assert ranked[0].to_dict()["gnomad_af"] == 0.00001

    assert ranked[1].variant == common_benign_var
    assert ranked[1].tier == "LOW"
    assert ranked[1].score == 10
    assert ranked[1].to_dict()["clin_sig"] == ["benign"]
    assert ranked[1].to_dict()["gnomad_af"] == 0.045
