"""Deterministic cross-source PMID deduplication."""
def merge_paper_sets(datasets):
    merged = {}
    for source_name, papers in datasets:
        for paper in papers:
            pmid = str(paper.get("pmid", "")).strip()
            if not pmid:
                continue
            if pmid not in merged:
                merged[pmid] = {**paper, "sources": [source_name]}
                continue
            current = merged[pmid]
            current["sources"] = sorted(set(current.get("sources", []) + [source_name]))
            for field in ("title", "abstract", "year", "journal", "doi", "authors", "pubmed_url"):
                if not current.get(field) and paper.get(field):
                    current[field] = paper[field]
    return sorted(merged.values(), key=lambda item: (item.get("year", ""), item["pmid"]), reverse=True)
