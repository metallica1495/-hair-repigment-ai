import argparse
import json
from datetime import datetime, timezone
from pathlib import Path
from .config import load_query_config
from .pubmed import PubMedClient
from .europe_pmc import EuropePMCClient
from .annotate import annotate_paper
from .evidence import validate_evidence, rank_targets
from .dataset import merge_paper_sets
from .reporting import write_json, write_markdown
from .geo import GEOClient, rank_geo_candidates
from .geo_series import GEOSeriesMatrixClient, inspect_series_matrix, matrix_url
from .geo_groups import create_group_template, validate_group_manifest
from .geo_analysis import prepare_analysis
from .uniprot import UniProtClient
from .reactome import ReactomeClient
import os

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

def collect_europepmc(args):
    cfg = _read_json(args.config)
    client = EuropePMCClient()
    records = []
    for query in cfg["queries"]:
        found = client.search(query, max_records=cfg.get("max_records_per_query", 1000))
        print(f"{len(found):>4} PMID records: {query}")
        records.extend(found)
    unique = {}
    for paper in records:
        unique.setdefault(paper.pmid, paper)
    papers = list(unique.values())
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    write_json({"metadata": {"retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
                             "source": "Europe PMC REST API",
                             "query_count": len(cfg["queries"]),
                             "note": "Only records with PMID are retained for traceable evidence linking"},
                "papers": [p.to_dict() for p in papers]}, out / "papers.json")
    print(f"Saved {len(papers)} unique PMID records to {out / 'papers.json'}")

def collect_geo(args):
    cfg = _read_json(args.config)
    client = GEOClient(email=os.getenv("NCBI_EMAIL"), api_key=os.getenv("NCBI_API_KEY"))
    all_records = {}
    for query in cfg["queries"]:
        ids = client.search(query, retmax=cfg.get("retmax_per_query", 100))
        records = client.summaries(ids)
        print(f"{len(records):>4} GEO records: {query}")
        for record in records:
            all_records.setdefault(record["uid"], record)
    ranked = rank_geo_candidates(list(all_records.values()), cfg.get("ranking"))
    result = {"metadata": {"retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
                           "source": "NCBI GEO DataSets via E-utilities",
                           "query_count": len(cfg["queries"]),
                           "note": "Metadata discovery and heuristic shortlist only; suitability is not established until GEO records and linked papers are manually reviewed."},
              "datasets": list(all_records.values()),
              "ranked_candidates": ranked}
    write_json(result, args.out)
    shortlist_path = Path(args.out).with_name("ranked_candidates.json")
    write_json({"metadata": result["metadata"], "ranked_candidates": ranked}, shortlist_path)
    print(f"Saved {len(all_records)} unique GEO records to {args.out}")
    print(f"Saved metadata-only shortlist to {shortlist_path}")
    for item in ranked[:15]:
        print(f"{item['candidate_score']:>3}  {item.get('accession','')}  {item.get('taxon','')}  {item.get('title','')}")
        print(f"     {item['geo_url']}")
    print("IMPORTANT: shortlist scores do not verify gray/pigmented phenotypes or biological replicate suitability.")

def fetch_geo_matrix(args):
    client = GEOSeriesMatrixClient()
    datasets = []
    for accession in args.accessions:
        path = client.download(accession, args.out)
        metadata = inspect_series_matrix(path, accession=accession)
        metadata["downloaded_path"] = str(path)
        metadata["download_url"] = matrix_url(accession)
        datasets.append(metadata)
        print(f"{accession}: {metadata['sample_count']} samples, "
              f"{metadata['probe_or_feature_rows']} matrix rows -> {path}")
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    write_json({
        "metadata": {
            "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
            "source": "NCBI GEO Series Matrix",
            "note": "Submitter metadata only; no phenotype groups are inferred."
        },
        "datasets": datasets
    }, out / "series_matrix_manifest.json")
    print(f"Saved matrix manifest to {out / 'series_matrix_manifest.json'}")


def prepare_geo_analysis(args):
    result = prepare_analysis(args.matrix, args.groups, args.out)
    print(f"Prepared {result['feature_count']} features across {result['sample_count']} samples.")
    print(f"Matrix assessment: {result['matrix_assessment']['matrix_type']} ({result['matrix_assessment']['confidence']} confidence)")
    print(f"Files written to {args.out}. Analysis has NOT been run.")


def init_geo_groups(args):
    template = create_group_template(args.manifest, args.accession, args.out)
    print(f"Created blank human-review template for {args.accession}: {args.out}")
    print(f"Samples requiring manual classification: {len(template['samples'])}")


def validate_geo_groups(args):
    manifest = _read_json(args.manifest)
    geo_manifest = _read_json(args.geo_manifest)
    accession = manifest.get("metadata", {}).get("accession", "")
    dataset = next((item for item in geo_manifest.get("datasets", [])
                    if item.get("accession", "").upper() == accession.upper()), None)
    if dataset is None:
        raise ValueError(f"{accession} not found in GEO matrix manifest")
    expected = [sample.get("geo_accession", "") for sample in dataset.get("samples", [])]
    errors = validate_group_manifest(manifest, expected)
    if errors:
        for error in errors:
            print(f"ERROR: {error}")
        raise SystemExit(2)
    print(f"Validated {len(expected)} manually assigned samples for {accession}.")


def map_targets(args):
    cfg = _read_json(args.config)
    uniprot, reactome = UniProtClient(), ReactomeClient()
    output = []
    for symbol in dict.fromkeys(cfg["genes"]):
        proteins = uniprot.map_gene(symbol, organism_id=cfg.get("organism_id", 9606))
        mapped = []
        for protein in proteins:
            accession = protein.get("accession")
            pathways = reactome.pathways_for_uniprot(
                accession, species=cfg.get("species", "Homo sapiens")) if accession else []
            mapped.append({**protein, "reactome_pathways": pathways})
        output.append({"gene_symbol_query": symbol, "organism": cfg.get("species", "Homo sapiens"),
                       "uniprot_matches": mapped,
                       "mapping_status": "mapped" if mapped else "no_match"})
        print(f"{symbol}: {len(mapped)} UniProt matches")
    result = {"metadata": {"retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
                           "source": ["UniProtKB REST API", "Reactome Content Service"],
                           "organism": cfg.get("species", "Homo sapiens"),
                           "note": "Identifier/pathway mapping is not causal evidence or proof of repigmentation."},
              "targets": output}
    write_json(result, args.out)
    print(f"Saved target mappings to {args.out}")

def merge(args):
    datasets = []
    for path in args.inputs:
        data = _read_json(path)
        source = data.get("metadata", {}).get("source", Path(path).parent.name)
        datasets.append((source, data.get("papers", [])))
    papers = merge_paper_sets(datasets)
    write_json({"metadata": {"retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
                             "source": "merged PMID-linked literature datasets",
                             "input_count": len(datasets)}, "papers": papers}, args.out)
    print(f"Merged {sum(len(x[1]) for x in datasets)} records into {len(papers)} unique PMIDs -> {args.out}")

def annotate(args):
    source = _read_json(args.input)
    result = {"metadata": source.get("metadata", {}),
              "papers": [annotate_paper(p) for p in source.get("papers", [])]}
    write_json(result, args.out)
    print(f"Annotated {len(result['papers'])} records -> {args.out}")

def init_evidence(args):
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists() and not args.force:
        raise FileExistsError(f"{out} already exists; use --force to replace it.")
    write_json([], out)
    print(f"Created an empty evidence ledger at {out}. Add only human-verified claims.")

def analyze(args):
    paper_data, evidence_data = _read_json(args.papers), _read_json(args.evidence)
    papers = paper_data.get("papers", [])
    known = {str(p["pmid"]) for p in papers}
    entries = validate_evidence(evidence_data, known)
    result = {"generated_at_utc": datetime.now(timezone.utc).isoformat(),
              "paper_count": len(papers), "ranked_targets": rank_targets(entries),
              "scoring": {"human": 5, "animal": 3, "in_vitro": 2,
                          "in_silico": 1, "review": 1, "unknown": 0},
              "scoring_warning": "Exploratory heuristic only; not adjusted for study quality or replication."}
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    write_json(result, out / "analysis.json")
    write_markdown(result, out / "report.md")
    print(f"Reports written to {out}")

def main():
    parser = argparse.ArgumentParser(prog="hairrepigment",
        description="Evidence-first hair greying and repigmentation literature toolkit")
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("collect", help="Search PubMed and retrieve abstracts")
    p.add_argument("--config", default="config/queries.json")
    p.add_argument("--out", default="data/raw")
    p.set_defaults(func=collect)
    p = sub.add_parser("collect-europepmc", help="Search Europe PMC and retrieve PMID-linked records")
    p.add_argument("--config", default="config/europe_pmc_queries.json")
    p.add_argument("--out", default="data/europepmc")
    p.set_defaults(func=collect_europepmc)
    p = sub.add_parser("collect-geo", help="Search GEO DataSets and retrieve dataset metadata")
    p.add_argument("--config", default="config/geo_queries.json")
    p.add_argument("--out", default="data/geo/datasets.json")
    p.set_defaults(func=collect_geo)
    p = sub.add_parser("fetch-geo-matrix", help="Download processed GEO Series Matrix files and inspect sample metadata")
    p.add_argument("--accessions", nargs="+", required=True)
    p.add_argument("--out", default="data/geo/matrices")
    p.set_defaults(func=fetch_geo_matrix)
    p = sub.add_parser("prepare-geo-analysis", help="Export validated GEO matrix and limma starter workflow")
    p.add_argument("--matrix", required=True, help="Downloaded GEO Series Matrix .txt or .txt.gz")
    p.add_argument("--groups", default="data/geo/sample_groups.json")
    p.add_argument("--out", default="data/geo/analysis")
    p.set_defaults(func=prepare_geo_analysis)
    p = sub.add_parser("init-geo-groups", help="Create a blank manual sample-group template")
    p.add_argument("--manifest", default="data/geo/matrices/series_matrix_manifest.json")
    p.add_argument("--accession", required=True)
    p.add_argument("--out", default="data/geo/sample_groups.json")
    p.set_defaults(func=init_geo_groups)
    p = sub.add_parser("validate-geo-groups", help="Validate manually reviewed GEO sample groups")
    p.add_argument("--manifest", default="data/geo/sample_groups.json")
    p.add_argument("--geo-manifest", default="data/geo/matrices/series_matrix_manifest.json")
    p.set_defaults(func=validate_geo_groups)
    p = sub.add_parser("map-targets", help="Map candidate genes to UniProt proteins and Reactome pathways")
    p.add_argument("--config", default="config/target_genes.json")
    p.add_argument("--out", default="data/molecular/target_pathways.json")
    p.set_defaults(func=map_targets)
    p = sub.add_parser("merge", help="Merge literature datasets and deduplicate by PMID")
    p.add_argument("--inputs", nargs="+", required=True)
    p.add_argument("--out", default="data/merged/papers.json")
    p.set_defaults(func=merge)
    p = sub.add_parser("annotate", help="Add gene, pathway, phenotype and keyword discovery tags")
    p.add_argument("--input", default="data/raw/papers.json")
    p.add_argument("--out", default="data/processed/annotated.json")
    p.set_defaults(func=annotate)
    p = sub.add_parser("init-evidence", help="Create an empty human-curated evidence ledger")
    p.add_argument("--out", default="data/processed/evidence.json")
    p.add_argument("--force", action="store_true")
    p.set_defaults(func=init_evidence)
    p = sub.add_parser("analyze", help="Validate curated evidence and rank research targets")
    p.add_argument("--papers", default="data/raw/papers.json")
    p.add_argument("--evidence", default="data/processed/evidence.json")
    p.add_argument("--out", default="reports")
    p.set_defaults(func=analyze)
    args = parser.parse_args()
    args.func(args)

if __name__ == "__main__":
    main()
