# HairRepigment AI

**Version 0.3.0 — an evidence-first open-source research toolkit for hair greying biology and potential repigmentation.**

The project's scientific priority is to distinguish restoration of pigment in an already-grey follicle from prevention/delay of future greying and from general melanocyte biology. These are different endpoints and must not be conflated.

> **Research software only.** It does not diagnose, prescribe, recommend self-medication, or establish that any compound reverses grey hair. Automated annotations are search aids, not validated biological conclusions.

## What v0.2 does

- Retrieves bibliographic records and abstracts from PubMed (NCBI E-utilities).
- Retrieves PMID-linked records from Europe PMC (REST API).\n- Searches NCBI GEO DataSets and retrieves series/platform/sample metadata (metadata discovery only in this release).\n- Maps candidate human genes to UniProtKB accessions and associated Reactome pathways.
- Deduplicates within each source by PMID.
- Tags literature with candidate gene/protein mentions (including MITF, TYR, TYRP1, DCT, KIT, KITLG, WNT/β-catenin, EDN1/EDNRB, BCL2, MC1R, IRF4, SOX10, PAX3, TP53 and NRF2/NFE2L2).
- Tags candidate pathways including melanogenesis, melanocyte stem-cell maintenance, WNT/β-catenin, KIT/KITLG, oxidative stress, senescence/DNA damage, follicular niche and retinoid signaling.
- Separates papers with explicit repigmentation language from prevention/association and general follicular-pigmentation mechanisms.
- Creates an empty evidence ledger for human curation and validates PMID links before ranking.
- Produces reproducible JSON and Markdown reports.

**Important limitation:** gene and pathway matches are based on text matching. A mention does not establish that a gene is causal, active, druggable, or therapeutically useful. The phenotype classifier is conservative but can miss papers and produce false positives. Inspect the original abstract/article.

## Quick start (Android / Google Colab)

Open [Google Colab](https://colab.research.google.com/) in your Android browser, create a notebook, then run:

```python
!git clone https://github.com/metallica1495/-hair-repigment-ai.git
%cd /content/-hair-repigment-ai
%pip install -e ".[dev]"
```

Collect both literature sources and search GEO:

```python
!hairrepigment collect-geo
```

Map the candidate gene panel to standardized UniProt proteins and Reactome pathways:

```python
!hairrepigment map-targets
```

Collect both literature sources:

```python
!hairrepigment collect
!hairrepigment collect-europepmc
```

Annotate either corpus (repeat for the second source):

```python
!hairrepigment annotate --input data/raw/papers.json --out data/processed/pubmed_annotated.json
!hairrepigment annotate --input data/europepmc/papers.json --out data/processed/europepmc_annotated.json
```

Initialize a ledger and run the report after adding verified evidence:

```python
!hairrepigment init-evidence
!hairrepigment analyze --papers data/raw/papers.json --evidence data/processed/evidence.json --out reports
```

The ledger starts empty by design. Add entries only after checking the cited source. Each entry should include target, claim, PMID, direction, evidence level and phenotype focus. The JSON Schema is in `schemas/evidence.schema.json`.

## Local installation

```bash
python -m venv .venv
source .venv/bin/activate
# Windows: .venv\\Scripts\\activate
pip install -e ".[dev]"
pytest
```

Optional NCBI environment variables: `NCBI_EMAIL` and `NCBI_API_KEY`. Never commit API keys.

## Scientific interpretation rules

1. **Repigmentation ≠ prevention.** A study that delays greying does not show that established grey hair regains pigment.
2. **Mechanism ≠ efficacy.** Increased MITF/TYR expression in cultured cells is not evidence of human follicle repigmentation.
3. **Cell reservoir matters.** A dormant but viable melanocyte stem-cell pool differs biologically from a depleted or irreversibly damaged pool.
4. **Evidence levels remain distinct.** Human observational data, animal models, in-vitro experiments, computational predictions and reviews are not interchangeable.
5. **Contradictions must remain visible.** Do not suppress negative or null findings to improve a target's rank.
6. **Compound-target binding is not a hair outcome.** Future compound mapping must independently assess target engagement, follicular exposure, melanocyte-specific evidence, safety and actual repigmentation endpoints.

## Current limitations and next milestones

v0.3 is a data-ingestion, molecular identifier-mapping and discovery-annotation foundation, not an autonomous AI scientist. It does not yet extract claims from full text, perform systematic risk-of-bias assessment, analyze GEO expression matrices, infer causal networks, or validate compound effects. Those should be added in later versions with provenance and human review.

Planned sequence:
- v0.3: harmonized cross-source dataset, gene/protein normalization and GEO/UniProt/Reactome connectors.
- v0.4: evidence-claim extraction with exact source passages and human verification.
- v0.5: target-compound mapping using ChEMBL/BindingDB/Open Targets, with separate pharmacology and hair-phenotype evidence.
- v0.6: transparent evidence synthesis, contradiction analysis and hypothesis generation.

No automated wet-lab execution, synthesis, procurement or clinical decisions are included. Any experimental or clinical progression requires qualified human oversight and appropriate ethics/safety review.

## License

MIT. Retrieved bibliographic metadata and abstracts remain subject to the applicable source and publisher terms.
