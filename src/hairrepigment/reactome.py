"""Reactome pathway mapping for UniProt accessions."""
import time
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

BASE = "https://reactome.org/ContentService"

class ReactomeClient:
    def __init__(self, timeout=45, delay=0.12):
        self.timeout, self.delay = timeout, delay
        self.session = requests.Session()
        retry = Retry(total=4, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504],
                      allowed_methods=["GET"])
        self.session.mount("https://", HTTPAdapter(max_retries=retry))

    def pathways_for_uniprot(self, accession, species="Homo sapiens"):
        response = self.session.get(
            f"{BASE}/data/mapping/UniProt/{accession}/pathways",
            params={"species": species}, headers={"Accept": "application/json"},
            timeout=self.timeout)
        if response.status_code == 404:
            return []
        response.raise_for_status()
        payload = response.json()
        results = []
        for item in payload if isinstance(payload, list) else []:
            results.append({
                "st_id": item.get("stId", ""),
                "name": item.get("displayName", ""),
                "species": item.get("species", [{}])[0].get("displayName", species)
                    if isinstance(item.get("species"), list) else species,
                "url": f"https://reactome.org/content/detail/{item.get('stId', '')}",
                "source": "Reactome"
            })
        time.sleep(self.delay)
        return results
