from hairrepigment.uniprot import UniProtClient
from hairrepigment.reactome import ReactomeClient

class Response:
    status_code = 200
    def raise_for_status(self): pass
    def json(self):
        return {"results": [{
            "primaryAccession": "P17643",
            "genes": [{"geneName": {"value": "TYR"}, "synonyms": [{"value": "TYROSINASE"}]}],
            "proteinDescription": {"recommendedName": {"fullName": {"value": "Tyrosinase"}}},
            "organism": {"scientificName": "Homo sapiens", "taxonId": 9606}
        }]}

class FakeSession:
    def __init__(self, payload): self.payload = payload
    def get(self, *args, **kwargs): return self.payload

def test_uniprot_gene_mapping_normalizes_accession():
    client = UniProtClient()
    client.session = FakeSession(Response())
    result = client.map_gene("TYR")
    assert result[0]["accession"] == "P17643"
    assert "TYROSINASE" in result[0]["gene_names"]

def test_reactome_maps_accession_to_pathway():
    class PathwayResponse(Response):
        def json(self):
            return [{"stId": "R-HSA-123", "displayName": "Melanin biosynthesis",
                     "species": [{"displayName": "Homo sapiens"}]}]
    client = ReactomeClient()
    client.session = FakeSession(PathwayResponse())
    result = client.pathways_for_uniprot("P17643")
    assert result[0]["st_id"] == "R-HSA-123"
