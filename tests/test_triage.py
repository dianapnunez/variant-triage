"""Unit tests for variant scoring and triage tiering."""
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
    assert ranked[0].score == 100
    assert ranked[1].score == 60
    assert ranked[2].score == 25
    assert ranked[0].to_dict()["tier"] == "HIGH"
