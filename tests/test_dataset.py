from hairrepigment.dataset import merge_paper_sets

def test_merge_deduplicates_by_pmid_and_preserves_sources():
    a = {"pmid": "123", "title": "Paper", "abstract": "", "doi": "10/x"}
    b = {"pmid": "123", "title": "Paper", "abstract": "Full abstract"}
    c = {"pmid": "456", "title": "Other"}
    result = merge_paper_sets([("pubmed", [a]), ("europepmc", [b, c])])
    by_id = {item["pmid"]: item for item in result}
    assert len(result) == 2
    assert by_id["123"]["abstract"] == "Full abstract"
    assert by_id["123"]["sources"] == ["europepmc", "pubmed"]
