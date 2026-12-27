"""NCBI GEO DataSets search, metadata retrieval, and transparent candidate ranking."""
import re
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


def rank_geo_candidates(records, ranking=None):
    """Rank metadata candidates for manual review; never claim phenotype suitability."""
    ranking = ranking or {}
    preferred = [x.casefold() for x in ranking.get("preferred_terms", [
        "gray hair", "grey hair", "hair greying", "hair graying", "canities",
        "hair follicle", "melanocyte", "pigmentation", "scalp"
    ])]
    single_cell = [x.casefold() for x in ranking.get("single_cell_terms", [
        "single cell", "single-cell", "scrna", "10x"
    ])]
    penalties = [x.casefold() for x in ranking.get("penalty_terms", [
        "mouse", "mice", "murine", "rat", "zebrafish"
    ])]
    output = []
    for record in records:
        text = " ".join(str(record.get(k, "")) for k in ("title", "summary", "taxon", "gds_type")).casefold()
        score = 0
        reasons = []
        taxon = str(record.get("taxon", "")).casefold()
        if "homo sapiens" in taxon or "human" in taxon:
            score += 8
            reasons.append("human organism label")
        elif taxon:
            score -= 8
            reasons.append("non-human organism label")
        for term in preferred:
            if term in text:
                score += 3 if term in {"gray hair", "grey hair", "hair greying", "hair graying", "canities"} else 1
                reasons.append(f"metadata term: {term}")
        if any(term in text for term in single_cell):
            score += 2
            reasons.append("single-cell-related metadata")
        if any(term in text for term in penalties):
            score -= 6
            reasons.append("non-human model term present")
        try:
            n = int(record.get("sample_count") or 0)
        except (TypeError, ValueError):
            n = 0
        if n >= 4:
            score += 1
        item = dict(record)
        item["candidate_score"] = score
        item["ranking_reasons"] = reasons
        item["review_status"] = "metadata_shortlist_only"
        item["critical_caveat"] = (
            "This score ranks title/summary metadata only. It does not establish that samples are "
            "gray versus pigmented hair, that the tissue is a hair follicle, or that biological "
            "replicates are suitable. Inspect the GEO record and linked paper."
        )
        output.append(item)
    return sorted(output, key=lambda x: (-x["candidate_score"], x.get("accession", "")))
