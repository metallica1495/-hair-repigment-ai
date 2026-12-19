import pytest
from hairrepigment.evidence import validate_evidence, rank_targets

def test_rank_support_and_contradiction():
    entries = [
        {"target": "MITF", "claim": "support", "pmid": "1",
         "direction": "supports", "evidence_level": "human"},
        {"target": "MITF", "claim": "contradiction", "pmid": "2",
         "direction": "contradicts", "evidence_level": "animal"}
    ]
    assert rank_targets(entries)[0]["score"] == 2

def test_reject_unknown_pmid():
    with pytest.raises(ValueError):
        validate_evidence([{"target": "MITF", "claim": "x", "pmid": "9"}], {"1"})

def test_reject_bad_direction():
    with pytest.raises(ValueError):
        validate_evidence([{"target": "MITF", "claim": "x", "pmid": "1",
                            "direction": "maybe"}], {"1"})
