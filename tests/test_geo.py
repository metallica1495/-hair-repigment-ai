from hairrepigment.geo import GEOClient

class Response:
    def __init__(self, payload, status=200):
        self.payload, self.status_code = payload, status
    def raise_for_status(self):
        if self.status_code >= 400:
            raise RuntimeError("HTTP error")
    def json(self):
        return self.payload

class FakeSession:
    def __init__(self, response):
        self.response = response
        self.calls = []
    def get(self, url, params=None, timeout=None):
        self.calls.append((url, params))
        return self.response

def test_geo_search_returns_ids():
    client = GEOClient()
    client.session = FakeSession(Response({"esearchresult": {"idlist": ["123", "456"]}}))
    assert client.search("hair follicle", retmax=2) == ["123", "456"]

def test_geo_summaries_normalizes_accession_and_metadata():
    client = GEOClient()
    client.session = FakeSession(Response({"result": {"uids": ["123"], "123": {
        "accession": "GSE123", "title": "Hair follicle dataset",
        "summary": "Expression profile", "gpl": "GPL1", "taxon": "Homo sapiens",
        "n_samples": "8", "pubmedids": ["12345678"]}}}))
    item = client.summaries(["123"])[0]
    assert item["accession"] == "GSE123"
    assert item["sample_count"] == "8"
    assert item["pubmed_ids"] == ["12345678"]
