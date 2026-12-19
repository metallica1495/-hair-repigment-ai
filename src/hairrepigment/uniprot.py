"""UniProt REST API helpers for standardizing human gene/protein identifiers."""
import time
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

BASE = "https://rest.uniprot.org"

class UniProtClient:
    def __init__(self, timeout=45, delay=0.12):
        self.timeout, self.delay = timeout, delay
        self.session = requests.Session()
        retry = Retry(total=4, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504],
                      allowed_methods=["GET"])
        self.session.mount("https://", HTTPAdapter(max_retries=retry))

    def map_gene(self, symbol, organism_id=9606):
        query = f"(gene_exact:{symbol}) AND (organism_id:{organism_id})"
        response = self.session.get(
            f"{BASE}/uniprotkb/search",
            params={"query": query, "format": "json", "size": 20,
                    "fields": "accession,gene_names,protein_name,organism_name"},
            timeout=self.timeout)
        response.raise_for_status()
        results = []
        for item in response.json().get("results", []):
            genes = item.get("genes", [])
            gene_names = []
            for gene in genes:
                primary = gene.get("geneName", {})
                if isinstance(primary, dict) and primary.get("value"):
                    gene_names.append(primary["value"])
                elif isinstance(primary, list):
                    gene_names.extend(x.get("value", "") for x in primary
                                      if isinstance(x, dict) and x.get("value"))
                synonyms = gene.get("synonyms", [])
                if isinstance(synonyms, dict):
                    synonyms = [synonyms]
                gene_names.extend(x.get("value", "") for x in synonyms
                                  if isinstance(x, dict) and x.get("value"))
            protein = item.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}).get("value", "")
            results.append({
                "accession": item.get("primaryAccession", ""),
                "gene_query": symbol,
                "gene_names": sorted(set(gene_names)),
                "protein_name": protein,
                "organism": item.get("organism", {}).get("scientificName", ""),
                "organism_id": item.get("organism", {}).get("taxonId"),
                "source": "UniProtKB"
            })
        time.sleep(self.delay)
        return results
