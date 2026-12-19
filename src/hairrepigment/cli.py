import argparse
import json
from datetime import datetime, timezone
from pathlib import Path
from .config import load_query_config
from .pubmed import PubMedClient
from .annotate import annotate_paper
from .evidence import validate_evidence, rank_targets
from .reporting import write_json, write_markdown

def _read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))

def collect(args):
    cfg = load_query_config(args.config)
    client = PubMedClient()
    ids = []
    for query in cfg["queries"]:
        found = client.search(query, retmax=cfg.get("retmax_per_query", 100),
                              date_from=cfg.get("date_from"), date_to=cfg.get("date_to"))
        print(f"{len(found):>4} records: {query}")
        ids.extend(found)
    papers = client.fetch(list(dict.fromkeys(ids)))
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    write_json({"metadata": {"retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
                             "source": "PubMed via NCBI E-utilities",
                             "query_count": len(cfg["queries"])},
                "papers": [p.to_dict() for p in papers]}, out / "papers.json")
    print(f"Saved {len(papers)} papers to {out / 'papers.json'}")

def annotate(args):
    source = _read_json(args.input)
    result = {"metadata": source.get("metadata", {}),
              "papers": [annotate_paper(p) for p in source.get("papers", [])]}
    write_json(result, args.out)
    print(f"Annotated {len(result['papers'])} records -> {args.out}")

def analyze(args):
    paper_data, evidence_data = _read_json(args.papers), _read_json(args.evidence)
    papers = paper_data.get("papers", [])
    known = {str(p["pmid"]) for p in papers}
    entries = validate_evidence(evidence_data, known)
    result = {"generated_at_utc": datetime.now(timezone.utc).isoformat(),
              "paper_count": len(papers), "ranked_targets": rank_targets(entries),
              "scoring": {"human": 5, "animal": 3, "in_vitro": 2,
                          "in_silico": 1, "review": 1, "unknown": 0}}
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    write_json(result, out / "analysis.json")
    write_markdown(result, out / "report.md")
    print(f"Reports written to {out}")

def main():
    parser = argparse.ArgumentParser(prog="hairrepigment",
        description="Evidence-first hair greying literature research toolkit")
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("collect", help="Search PubMed and retrieve abstracts")
    p.add_argument("--config", default="config/queries.json")
    p.add_argument("--out", default="data/raw")
    p.set_defaults(func=collect)
    p = sub.add_parser("annotate", help="Add keyword discovery tags")
    p.add_argument("--input", default="data/raw/papers.json")
    p.add_argument("--out", default="data/processed/annotated.json")
    p.set_defaults(func=annotate)
    p = sub.add_parser("analyze", help="Validate curated evidence and rank targets")
    p.add_argument("--papers", default="data/raw/papers.json")
    p.add_argument("--evidence", default="data/processed/evidence.json")
    p.add_argument("--out", default="reports")
    p.set_defaults(func=analyze)
    args = parser.parse_args()
    args.func(args)

if __name__ == "__main__":
    main()
