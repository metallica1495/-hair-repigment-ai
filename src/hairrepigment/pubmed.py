import os
import time
import xml.etree.ElementTree as ET
from typing import Iterable
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from .models import Paper

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

class PubMedClient:
    def __init__(self, email=None, api_key=None, delay=None, timeout=40):
        self.email = email or os.getenv("NCBI_EMAIL")
        self.api_key = api_key or os.getenv("NCBI_API_KEY")
        self.delay = delay if delay is not None else (0.12 if self.api_key else 0.38)
        self.timeout = timeout
        self.session = requests.Session()
        retry = Retry(total=4, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504],
                      allowed_methods=["GET"])
        self.session.mount("https://", HTTPAdapter(max_retries=retry))
        self.last_request = 0.0

    def _get(self, endpoint, params):
        wait = self.delay - (time.monotonic() - self.last_request)
        if wait > 0:
            time.sleep(wait)
        p = dict(params)
        if self.email: p["email"] = self.email
        if self.api_key: p["api_key"] = self.api_key
        response = self.session.get(f"{BASE}/{endpoint}", params=p, timeout=self.timeout)
        self.last_request = time.monotonic()
        response.raise_for_status()
        return response

    def search(self, query, retmax=100, date_from=None, date_to=None):
        params = {"db": "pubmed", "term": query, "retmax": retmax,
                  "retmode": "json", "sort": "relevance"}
        if date_from: params["mindate"] = date_from
        if date_to: params["maxdate"] = date_to
        if date_from or date_to: params["datetype"] = "pdat"
        data = self._get("esearch.fcgi", params).json()
        return data.get("esearchresult", {}).get("idlist", [])

    def fetch(self, pmids: Iterable[str]) -> list[Paper]:
        ids = list(dict.fromkeys(str(x) for x in pmids))
        papers = []
        for start in range(0, len(ids), 100):
            chunk = ids[start:start + 100]
            if not chunk: continue
            root = ET.fromstring(self._get("efetch.fcgi", {
                "db": "pubmed", "id": ",".join(chunk), "retmode": "xml"
            }).text)
            for article in root.findall(".//PubmedArticle"):
                pmid = _text(article.find(".//PMID"))
                if not pmid: continue
                title_el = article.find(".//ArticleTitle")
                title = "".join(title_el.itertext()).strip() if title_el is not None else ""
                abstract = []
                for item in article.findall(".//Abstract/AbstractText"):
                    label = item.attrib.get("Label")
                    body = "".join(item.itertext()).strip()
                    abstract.append(f"{label}: {body}" if label else body)
                journal = _text(article.find(".//Journal/Title"))
                pubdate = article.find(".//JournalIssue/PubDate")
                year = _text(pubdate.find("Year")) if pubdate is not None else ""
                if not year and pubdate is not None:
                    year = _text(pubdate.find("MedlineDate"))[:4]
                doi = next(((x.text or "").strip() for x in
                            article.findall(".//PubmedData/ArticleIdList/ArticleId")
                            if x.attrib.get("IdType") == "doi"), "")
                authors = []
                for author in article.findall(".//AuthorList/Author")[:8]:
                    last, initials = _text(author.find("LastName")), _text(author.find("Initials"))
                    if last: authors.append(f"{last} {initials}".strip())
                papers.append(Paper(pmid, title, " ".join(abstract), year, journal, doi,
                                    ", ".join(authors), f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"))
        return papers

def _text(element):
    return "" if element is None else " ".join("".join(element.itertext()).split())
