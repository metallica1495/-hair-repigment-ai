"""NCBI GEO DataSets search and metadata retrieval via E-utilities."""
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

class GEOClient:
    def __init__(self, timeout=45, email=None, api_key=None):
        self.timeout = timeout
        self.session = requests.Session()
        retry = Retry(total=4, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504],
                      allowed_methods=["GET"])
        self.session.mount("https://", HTTPAdapter(max_retries=retry))
        self.common = {}
        if email:
            self.common["email"] = email
        if api_key:
            self.common["api_key"] = api_key

    def search(self, term, retmax=100):
        response = self.session.get(f"{BASE}/esearch.fcgi",
            params={**self.common, "db": "gds", "term": term, "retmode": "json",
                    "retmax": retmax}, timeout=self.timeout)
        response.raise_for_status()
        result = response.json().get("esearchresult", {})
        return result.get("idlist", [])

    def summaries(self, ids):
        if not ids:
            return []
        response = self.session.get(f"{BASE}/esummary.fcgi",
            params={**self.common, "db": "gds", "id": ",".join(map(str, ids)),
                    "retmode": "json"}, timeout=self.timeout)
        response.raise_for_status()
        result = response.json().get("result", {})
        records = []
        for uid in result.get("uids", []):
            item = result.get(uid, {})
            acc = item.get("accession", "")
            records.append({
                "uid": uid, "accession": acc,
                "title": item.get("title", ""),
                "summary": item.get("summary", ""),
                "gpl": item.get("gpl", ""),
                "gse": item.get("gse", ""),
                "gds_type": item.get("gdsType", ""),
                "taxon": item.get("taxon", ""),
                "sample_count": item.get("n_samples", ""),
                "entry_type": item.get("entryType", ""),
                "pubmed_ids": item.get("pubmedids", []),
                "geo_url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}",
                "source": "NCBI GEO DataSets"
            })
        return records
