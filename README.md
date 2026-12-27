# HairRepigment AI

**Version 0.6.0 — an evidence-first open-source research toolkit for hair greying biology and potential repigmentation.**

The project's scientific priority is to distinguish restoration of pigment in an already-grey follicle from prevention/delay of future greying and from general melanocyte biology. These are different endpoints and must not be conflated.

> **Research software only.** It does not diagnose, prescribe, recommend self-medication, or establish that any compound reverses grey hair. Automated annotations are search aids, not validated biological conclusions.

## What v0.6 does

- Retrieves bibliographic records and abstracts from PubMed (NCBI E-utilities).
- Retrieves PMID-linked records from Europe PMC (REST API).
- Searches NCBI GEO DataSets and downloads processed GEO Series Matrix files for selected GSE accessions.
- Creates blank sample-group templates and validates explicit human-reviewed phenotype labels against the exact GEO sample roster.
- Prepares numeric GEO expression matrices for a guarded limma workflow, exports expression and group tables, and records a transparent matrix-type assessment.
- Supplies an R/limma script for probe-level and gene-symbol-level differential expression with moderated statistics and Benjamini–Hochberg adjusted p-values; exports a curated repigmentation panel (MITF, TYR, TYRP1, DCT, KIT/KITLG, SOX10, WNT-pathway genes and stress/niche context genes) with explicit interpretation caveats.
- Requires at least two biological replicates per group, exact sample-roster matching, human-verified phenotype labels, and human confirmation of the processed/log-scale normalization before exporting a comparison. For `gray_vs_pigmented`, the contrast is explicitly gray minus pigmented, so positive logFC means higher expression in gray samples.
- Extracts per-sample submitter metadata and matrix dimensions while explicitly refusing to infer gray/pigmented/control labels.
- Maps candidate human genes to UniProtKB accessions and associated Reactome pathways.
- Deduplicates within each source by PMID.
- Tags literature with candidate gene/protein mentions (including MITF, TYR, TYRP1, DCT, KIT, KITLG, WNT/β-catenin, EDN1/EDNRB, BCL2, MC1R, IRF4, SOX10, PAX3, TP53 and NRF2/NFE2L2).
- Tags candidate pathways including melanogenesis, melanocyte stem-cell maintenance, WNT/β-catenin, KIT/KITLG, oxidative stress, senescence/DNA damage, follicular niche and retinoid signaling.
- Separates papers with explicit repigmentation language from prevention/association and general follicular-pigmentation mechanisms.
- Creates an empty evidence ledger for human curation and validates PMID links before ranking.
- Produces reproducible JSON and Markdown reports.

**Important limitation:** GEO analysis preparation now exports a limma starter workflow, but the R analysis is not executed by the Python CLI. Matrix-type detection is heuristic and cannot prove normalization. The workflow intentionally blocks raw-count candidates and ambiguous matrices; RNA-seq raw counts need a separate DESeq2/edgeR pipeline. Probe-to-gene annotation must be supplied from the correct GPL platform and organism, and reviewed by a human. The included limma script is only a simple two-group starter, not a substitute for paired, batch-aware, or multi-factor study design. Sample labels must be completed and source-verified by a human before any future group comparison. Group labels must be manually verified from the original GEO record/publication. Gene and pathway matches are based on text matching. A mention does not establish that a gene is causal, active, druggable, or therapeutically useful. The phenotype classifier is conservative but can miss papers and produce false positives. Inspect the original abstract/article.

## Quick start (Android / Google Colab)

Open [Google Colab](https://colab.research.google.com/) in your Android browser, create a notebook, then run:

```python
!git clone https://github.com/metallica1495/-hair-repigment-ai.git
%cd /content/-hair-repigment-ai
%pip install -e ".[dev]"
```

Collect all literature sources and GEO metadata, then map the candidate gene panel:

```python
!hairrepigment collect
!hairrepigment collect-europepmc
!hairrepigment collect-geo
!hairrepigment map-targets
```

Merge PubMed and Europe PMC records, deduplicate by PMID, and annotate:

```python
!hairrepigment merge --inputs data/raw/papers.json data/europepmc/papers.json --out data/merged/papers.json
!hairrepigment annotate --input data/merged/papers.json --out data/processed/annotated.json
```

Initialize a ledger and run the report after adding verified evidence:

```python
!hairrepigment init-evidence
!hairrepigment analyze --papers data/merged/papers.json --evidence data/processed/evidence.json --out reports
```

The ledger starts empty by design. Add entries only after checking the cited source. Each entry should include target, claim, PMID, direction, evidence level and phenotype focus. The JSON Schema is in `schemas/evidence.schema.json`.

Run the GEO preparation after downloading a matrix and completing the human-reviewed sample manifest:

```bash

hairrepigment prepare-geo-analysis --matrix data/geo/matrices/GSE12345_series_matrix.txt.gz --groups data/geo/sample_groups.json --out data/geo/analysis

```

The command creates `expression.tsv`, `groups.tsv`, `contrast.tsv`, `repigmentation_gene_panel.tsv`, `analysis_manifest.json`, and `run_limma.R`. In Colab, install R and Bioconductor limma, obtain the correct GPL annotation TSV with `ID` and `Gene Symbol` columns, then run `Rscript run_limma.R platform_annotation.tsv` from the output folder. Results include `gene_level_limma.csv`, `probe_level_limma.csv`, and `repigmentation_target_panel_results.csv`; inspect FDR-adjusted p-values and the interpretation caveats rather than treating a panel hit as a treatment. The example accession is a placeholder, not a recommendation or verified study.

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

v0.6 is still a research workflow foundation, not an autonomous AI scientist. It prepares a guarded two-group limma workflow and a curated target panel, but it does not execute R, normalize probe IDs, establish cell-type composition, extract full-text claims, assess risk of bias, infer causal networks, or validate compound effects. Those steps require provenance, suitable study design and human review.

Planned sequence:
- v0.3: harmonized cross-source dataset, gene/protein normalization and GEO/UniProt/Reactome connectors.
- v0.4: evidence-claim extraction with exact source passages and human verification.
- v0.5: target-compound mapping using ChEMBL/BindingDB/Open Targets, with separate pharmacology and hair-phenotype evidence.
- v0.6: guarded GEO matrix preparation and limma workflow export.

No automated wet-lab execution, synthesis, procurement or clinical decisions are included. Any experimental or clinical progression requires qualified human oversight and appropriate ethics/safety review.

## License

MIT. Retrieved bibliographic metadata and abstracts remain subject to the applicable source and publisher terms.


### Focused GEO candidate discovery

Run `hairrepigment collect-geo` to search human hair-follicle, scalp, melanocyte, pigmentation, gray/grey hair and single-cell terms. The command saves `data/geo/datasets.json` and `data/geo/ranked_candidates.json`, and prints the top metadata candidates with GEO links. Ranking is a transparent heuristic over titles/summaries/taxon/sample count only; it does not verify gray-versus-pigmented sample labels, follicle tissue, or biological replicate suitability. Manually review each GEO record and linked paper before downloading a matrix.
