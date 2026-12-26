"""Unit tests for the variant-triage CLI."""

import json
from pathlib import Path
from unittest.mock import patch

from variant_triage.cli import main


def test_cli_json_and_table_output(tmp_path: Path, capsys):
    vcf_file = tmp_path / "sample.vcf"
    vcf_file.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr17\t7675088\t.\tC\tT\t99.0\tPASS\tDP=120;AF=0.35\n"
    )
    mock_annotations = {
        "17 7675088 7675088 C/T +": {
            "most_severe_consequence": "stop_gained",
            "transcript_consequences": [{"gene_symbol": "TP53"}],
        }
    }

    with patch("variant_triage.cli.EnsemblVEPClient.annotate", return_value=mock_annotations):
        exit_code = main([str(vcf_file), "--format", "json"])
        assert exit_code == 0
        captured = capsys.readouterr().out
        payload = json.loads(payload_str := captured)
        assert len(payload) == 1
        assert payload[0]["tier"] == "HIGH"
        assert payload[0]["genes"] == ["TP53"]

        exit_code_table = main([str(vcf_file), "--format", "table"])
        assert exit_code_table == 0
        table_out = capsys.readouterr().out
        assert "HIGH" in table_out
        assert "TP53" in table_out

def test_cli_csv_and_file_export(tmp_path: Path):
    vcf_file = tmp_path / "sample.vcf"
    vcf_file.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr7\t140753336\t.\tA\tT\t99.0\tPASS\tDP=90;AF=0.25\n"
    )
    out_csv = tmp_path / "reports" / "triage.csv"
    mock_annotations = {
        "7 140753336 140753336 A/T +": {
            "most_severe_consequence": "missense_variant",
            "transcript_consequences": [{"gene_symbol": "BRAF"}],
            "colocated_variants": [
                {"clin_sig": ["pathogenic", "likely_pathogenic"], "frequencies": {"T": {"gnomade": 0.00001}}}
            ],
        }
    }

    with patch("variant_triage.cli.EnsemblVEPClient.annotate", return_value=mock_annotations):
        exit_code = main([str(vcf_file), "--format", "csv", "-o", str(out_csv)])
        assert exit_code == 0
        lines = out_csv.read_text(encoding="utf-8").splitlines()
        assert len(lines) == 2
        assert lines[0].startswith("chrom,pos,ref,alt,genes,consequence,clin_sig,gnomad_af")
        assert "BRAF" in lines[1]
        assert "likely_pathogenic;pathogenic" in lines[1]
