from pathlib import Path
from unittest.mock import MagicMock
from variant_triage.client import EnsemblVEPClient
from variant_triage.models import Variant

def _make_response(status_code: int, json_data=None, headers=None):
    resp = MagicMock()
    resp.status_code = status_code
    resp.headers = headers or {}
    resp.json.return_value = json_data or []
    resp.raise_for_status.return_value = None
    return resp

def test_assembly_routing_and_caching(tmp_path: Path):
    mock_session = MagicMock()
    variant = Variant("chr7", 140753336, "A", "T", 99.0, "PASS")
    region = variant.ensembl_vep_region

    mock_session.post.return_value = _make_response(
        200,
        json_data=[{"input": region, "most_severe_consequence": "missense_variant"}],
    )

    db_file = tmp_path / "test_cache.sqlite"
    client = EnsemblVEPClient(assembly="hg19", cache_path=db_file, session=mock_session)

    first_res = client.annotate([variant])
    assert first_res[region]["most_severe_consequence"] == "missense_variant"
    assert mock_session.post.call_args[0][0] == "https://grch37.rest.ensembl.org/vep/human/region"
    assert mock_session.post.call_count == 1

    second_res = client.annotate([variant])
    assert second_res[region]["most_severe_consequence"] == "missense_variant"
    assert mock_session.post.call_count == 1

def test_rate_limit_429_retries(tmp_path: Path, monkeypatch):
    monkeypatch.setattr("time.sleep", lambda _: None)
    mock_session = MagicMock()
    variant = Variant("chr17", 7675088, "C", "T", 85.5, "PASS")
    region = variant.ensembl_vep_region

    mock_session.post.side_effect = [
        _make_response(429, headers={"Retry-After": "0.1"}),
        _make_response(200, json_data=[{"input": region, "most_severe_consequence": "missense_variant"}]),
    ]

    client = EnsemblVEPClient(assembly="hg38", cache_path=tmp_path / "retry.sqlite", session=mock_session)
    res = client.annotate([variant])
    assert res[region]["most_severe_consequence"] == "missense_variant"
    assert mock_session.post.call_count == 2
