"""Europe PMC REST client. Records are normalized to the project's Paper schema."""
import time
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from .models import Paper

BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"

class EuropePMCClient:
    def __init__(self, timeout=45, delay=0.15):
        self.timeout = timeout
        self.delay = delay
        self.session = requests.Session()
        retry = Retry(total=4, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504],
                      allowed_methods=["GET"])
        self.session.mount("https://", HTTPAdapter(max_retries=retry))

    def search(self, query, page_size=100, max_records=1000):
        records, page = [], 1
        while len(records) < max_records:
            response = self.session.get(BASE, params={
                "query": query, "format": "json", "resultType": "core",
                "pageSize": min(page_size, max_records - len(records)), "page": page
            }, timeout=self.timeout)
            response.raise_for_status()
            payload = response.json()
            batch = payload.get("resultList", {}).get("result", [])
            if not batch:
                break
            records.extend(batch)
            if len(records) >= int(payload.get("hitCount", 0)) or len(batch) < page_size:
                break
            page += 1
            time.sleep(self.delay)
        return [paper for item in records
                if (paper := self._normalize(item)) is not None]

    @staticmethod
    def _normalize(item):
        pmid = str(item.get("pmid") or "").strip()
        if not pmid:
            return None  # The current evidence ledger is PMID-keyed; do not invent IDs.
        pubdate = str(item.get("firstPublicationDate") or "")
        return Paper(
            pmid=pmid,
            title=str(item.get("title") or "").strip(),
            abstract=str(item.get("abstractText") or "").strip(),
            year=pubdate[:4] if len(pubdate) >= 4 else "",
            journal=str(item.get("journalTitle") or "").strip(),
            doi=str(item.get("doi") or "").strip(),
            authors=str(item.get("authorString") or "").strip(),
            pubmed_url=f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
        )
