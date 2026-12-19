# HairRepigment AI

**An evidence-first, open-source research toolkit for studying hair greying and potential hair repigmentation strategies.**

HairRepigment AI searches PubMed, retrieves abstracts and metadata, applies transparent keyword discovery tags, validates a human-curated evidence ledger, ranks candidate research targets using an explicit heuristic, and generates Markdown/JSON reports.

> **Research software, not a medical product.** It does not diagnose, prescribe, recommend self-medication, or prove that any intervention reverses grey hair. Association is not causation, and preclinical findings do not establish clinical efficacy.

## Current scope

- PubMed E-utilities collection with conservative rate limiting and retry handling.
- Deduplicated PMID records with title, abstract, journal, year, DOI and source URL.
- Discovery tags for melanocyte stem cells, melanogenesis, oxidative stress, DNA damage/senescence, genetics, signaling, inflammation and follicle niche.
- Human-curated evidence ledger; every entry must reference a PMID collected in the dataset.
- Explainable ranking that separates supporting, contradicting and contextual evidence.
- Reproducible JSON and Markdown reports.

Keyword tagging is a discovery aid, not a scientific conclusion. Scores are prioritization heuristics, not a meta-analysis or clinical recommendation.

## Quick start

```bash
python -m venv .venv
source .venv/bin/activate
# Windows: .venv\\Scripts\\activate
pip install -e ".[dev]"

# Optional: set NCBI_EMAIL and NCBI_API_KEY environment variables.
hairrepigment collect --config config/queries.json --out data/raw
hairrepigment annotate --input data/raw/papers.json --out data/processed/annotated.json
```

Create `data/processed/evidence.json` using this structure (the PMID below is illustrative; replace it with a verified PMID from your collected dataset):

```json
[
  {
    "target": "MITF",
    "claim": "A specific, verifiable claim supported or contradicted by the cited article",
    "pmid": "REPLACE_WITH_COLLECTED_PMID",
    "direction": "supports",
    "evidence_level": "in_vitro",
    "note": "Summarize the relevant result and limitations."
  }
]
```

Allowed directions: `supports`, `contradicts`, `context`. Evidence levels: `human`, `animal`, `in_vitro`, `in_silico`, `review`, `unknown`.

Run analysis:

```bash
hairrepigment analyze --papers data/raw/papers.json --evidence data/processed/evidence.json --out reports
```

Outputs: `reports/analysis.json` and `reports/report.md`.

## Scoring heuristic

Human +5; animal +3; in-vitro +2; in-silico +1; review +1; unknown +0. Contradictory evidence subtracts the same weight; contextual evidence is reported but not scored. This does not account for study quality, sample size, effect size, replication, publication bias, or overlapping cohorts.

## Development

```bash
pip install -e ".[dev]"
pytest
```

## Research principles

Distinguish association, mechanism, causation and clinical efficacy. Keep every scientific claim traceable to a PMID, DOI or stable dataset. Treat AI-generated extraction as provisional and require human verification. Do not commit patient data, API keys or copyrighted full-text PDFs.

The project deliberately stops at computational literature analysis: no automated wet-lab execution, synthesis, procurement or clinical decisions. Future experimental work requires qualified institutional oversight, ethics/biosafety review as applicable, and explicit human approval.

## License

MIT. Retrieved bibliographic records remain subject to applicable source and publisher terms.
