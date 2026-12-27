"""Guarded GEO matrix preparation and limma workflow export.

Phenotype labels and normalization are never inferred from expression values.
The exported workflow is exploratory and requires a human-reviewed sample manifest.
"""
from __future__ import annotations

import csv
import gzip
import json
import math
from pathlib import Path
from typing import Any

PANEL = [
    ("MITF", "P1", "Melanocyte lineage transcription factor", "Expression association is not proof of stem-cell reactivation."),
    ("TYR", "P1", "Melanin synthesis enzyme", "Higher expression is not itself follicle repigmentation."),
    ("TYRP1", "P1", "Melanin synthesis enzyme", "Interpret with TYR and melanocyte abundance."),
    ("DCT", "P1", "Melanocyte differentiation and melanin synthesis", "Cell-composition changes can alter bulk expression."),
    ("KIT", "P1", "Melanocyte survival and signaling receptor", "Receptor expression does not establish KIT pathway activity."),
    ("KITLG", "P1", "KIT ligand / niche signaling", "Bulk tissue cannot identify the ligand-producing cell type."),
    ("SOX10", "P1", "Melanocyte lineage regulator", "Not specific to hair repigmentation."),
    ("PAX3", "P2", "Melanocyte lineage transcriptional regulation", "Mechanistic relevance requires cell-type context."),
    ("CTNNB1", "P2", "WNT/beta-catenin signaling", "Total mRNA is not a direct measure of beta-catenin activity."),
    ("LEF1", "P2", "WNT transcriptional response", "Pathway activity needs orthogonal validation."),
    ("AXIN2", "P2", "WNT pathway response marker", "Context-dependent and not a stand-alone repigmentation marker."),
    ("WNT10A", "P2", "WNT ligand signaling", "Tissue and cell source must be checked."),
    ("GSK3B", "P2", "WNT pathway regulation", "Transcript abundance does not measure kinase activity."),
    ("EDN1", "P2", "Endothelin signaling", "Bulk expression may reflect non-melanocyte cells."),
    ("EDNRB", "P2", "Melanocyte endothelin receptor", "Cell-type and developmental context matter."),
    ("BCL2", "P2", "Cell survival", "Not specific to melanocyte stem cells."),
    ("MC1R", "P2", "Pigmentation signaling", "Variant and receptor-function data may matter more than expression."),
    ("IRF4", "P2", "Pigmentation-associated transcriptional regulation", "Association does not establish causal follicle effects."),
    ("NFE2L2", "P2", "NRF2 oxidative-stress response", "Expression alone does not establish pathway activation."),
    ("TP53", "P2", "DNA-damage and senescence response", "Direction is context-dependent; do not treat as a simple target."),
    ("FGF2", "P3", "Growth-factor signaling", "Broad effects; follicle compartment must be established."),
    ("FGF7", "P3", "Epithelial-mesenchymal signaling", "Not a melanocyte-specific readout."),
    ("NOTCH1", "P3", "Cell-fate signaling", "Broad developmental pathway."),
    ("NOTCH2", "P3", "Cell-fate signaling", "Broad developmental pathway."),
]

def _open_text(path):
    p = Path(path)
    return gzip.open(p, "rt", encoding="utf-8", errors="replace", newline="") if p.suffix == ".gz" else p.open("r", encoding="utf-8", errors="replace", newline="")

def read_expression_matrix(path):
    rows = []
    with _open_text(path) as handle:
        reader = csv.reader(handle, delimiter="\t", quotechar='"')
        for row in reader:
            if row and row[0] == "!series_matrix_table_begin":
                header = next(reader, [])
                break
        else:
            raise ValueError("GEO Series Matrix expression table is missing")
        if len(header) < 3:
            raise ValueError("At least two expression samples are required")
        sample_ids = [x.strip().strip('"') for x in header[1:]]
        if len(sample_ids) != len(set(sample_ids)):
            raise ValueError("Duplicate sample columns")
        for row in reader:
            if row and row[0] == "!series_matrix_table_end":
                break
            if len(row) != len(header):
                continue
            try:
                values = [float(x) for x in row[1:]]
            except (ValueError, TypeError):
                continue
            if row[0] and all(math.isfinite(v) for v in values):
                rows.append({"feature_id": row[0].strip(), "values": values})
    if not rows:
        raise ValueError("No complete numeric expression rows found")
    return sample_ids, rows

def classify_matrix(rows):
    values = [v for row in rows[:min(len(rows), 2000)] for v in row["values"]]
    if not values:
        return {"matrix_type": "unknown", "confidence": "low", "reason": "No numeric values"}
    frac = sum(abs(v - round(v)) < 1e-8 for v in values) / len(values)
    lo, hi = min(values), max(values)
    if frac > 0.98 and lo >= 0 and hi > 100:
        kind, confidence, reason = "raw_counts_candidate", "moderate", "Nearly all values are non-negative integers and range exceeds 100."
    elif lo >= -10 and hi <= 40 and frac < 0.98:
        kind, confidence, reason = "continuous_log_scale_candidate", "low", "Values resemble processed log-scale expression; metadata must confirm."
    else:
        kind, confidence, reason = "ambiguous", "low", "Numeric range cannot identify normalization or assay type."
    return {"matrix_type": kind, "confidence": confidence, "reason": reason, "min": lo, "max": hi,
            "integer_fraction": round(frac, 4), "warning": "Heuristic only; confirm GEO processing protocol."}

def _write_panel(path: Path):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["gene_symbol", "priority", "biological_role", "interpretation_caveat"])
        writer.writerows(PANEL)

def prepare_analysis(matrix_path, group_path, out_dir):
    groups = json.loads(Path(group_path).read_text(encoding="utf-8"))
    meta, samples = groups.get("metadata", {}), groups.get("samples", [])
    errors = []
    if meta.get("verified_by_human") is not True:
        errors.append("Sample groups have not been human-verified.")
    if not meta.get("organism") or not meta.get("tissue"):
        errors.append("Organism and tissue must be recorded.")
    if meta.get("phenotype_focus") not in {"gray_vs_pigmented", "repigmentation_intervention", "prevention", "other"}:
        errors.append("Phenotype focus is missing or invalid.")
    if meta.get("normalization_confirmed_by_human") is not True:
        errors.append("Normalization/log transformation must be confirmed by a human from the GEO record.")
    ids = [str(s.get("geo_accession", "")).strip() for s in samples]
    if not ids or len(ids) != len(set(ids)):
        errors.append("Sample manifest is empty or has duplicate IDs.")
    if any(not s.get("assigned_group") or not s.get("assignment_evidence") for s in samples):
        errors.append("Every sample needs an assigned_group and assignment_evidence.")
    counts = {}
    for sample in samples:
        label = str(sample.get("assigned_group", "")).strip()
        if label:
            counts[label] = counts.get(label, 0) + 1
    if len(counts) < 2:
        errors.append("At least two groups are required.")
    if any(n < 2 for n in counts.values()):
        errors.append("At least two biological replicates per group are required; technical replicates do not count.")
    if meta.get("phenotype_focus") == "gray_vs_pigmented":
        normalized = {k.casefold(): k for k in counts}
        if not (("gray" in normalized or "grey" in normalized) and "pigmented" in normalized and len(counts) == 2):
            errors.append("gray_vs_pigmented requires exactly two groups: gray (or grey) and pigmented.")
    if errors:
        raise ValueError(" ".join(errors))

    sample_ids, rows = read_expression_matrix(matrix_path)
    if set(ids) != set(sample_ids):
        raise ValueError(f"Group manifest does not exactly match matrix samples. Missing assignments: {sorted(set(sample_ids)-set(ids))}; unexpected: {sorted(set(ids)-set(sample_ids))}")
    assessment = classify_matrix(rows)
    if assessment["matrix_type"] != "continuous_log_scale_candidate":
        raise ValueError(f"Blocked analysis: {assessment['matrix_type']}. limma accepts only confirmed normalized continuous/log-scale data. {assessment['reason']}")

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    by_id = {s["geo_accession"]: s for s in samples}
    with (out / "expression.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["feature_id", *sample_ids])
        for row in rows:
            w.writerow([row["feature_id"], *row["values"]])
    with (out / "groups.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["sample_id", "group", "assignment_evidence"])
        for sid in sample_ids:
            w.writerow([sid, by_id[sid]["assigned_group"], by_id[sid]["assignment_evidence"]])

    labels = list(counts)
    if meta.get("phenotype_focus") == "gray_vs_pigmented":
        gray = next((x for x in labels if x.casefold() in {"gray", "grey"}), None)
        pigmented = next(x for x in labels if x.casefold() == "pigmented")
        numerator, denominator = gray, pigmented
        contrast_note = "Positive logFC means higher expression in gray/grey samples; negative means higher in pigmented samples."
    else:
        numerator, denominator = sorted(labels, key=str.casefold)[1], sorted(labels, key=str.casefold)[0]
        contrast_note = f"Positive logFC means higher expression in {numerator}; negative means higher in {denominator}."

    with (out / "contrast.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["numerator", "denominator"])
        w.writerow([numerator, denominator])
    _write_panel(out / "repigmentation_gene_panel.tsv")

    result = {
        "accession": meta.get("accession", ""), "organism": meta["organism"], "tissue": meta["tissue"],
        "phenotype_focus": meta["phenotype_focus"], "sample_count": len(sample_ids), "feature_count": len(rows),
        "groups": {g: counts[g] for g in sorted(counts)},
        "contrast": {"numerator": numerator, "denominator": denominator, "interpretation": contrast_note},
        "matrix_assessment": assessment, "normalization_confirmed_by_human": True,
        "analysis_status": "prepared_not_run",
        "target_panel": {"genes": [x[0] for x in PANEL], "priority_tiers": {"P1": "core melanocyte identity/melanogenesis", "P2": "signaling and stress-response context", "P3": "broader follicle niche context"}},
        "limitations": [
            "No normalization is performed here; only human-confirmed processed continuous/log-scale matrices are accepted.",
            "The matrix-type detector is a heuristic and cannot establish normalization.",
            "Provide the correct GPL annotation TSV with columns ID and Gene Symbol; verify platform and organism.",
            "Bulk tissue differential expression can reflect cell-composition shifts rather than altered expression per melanocyte.",
            "The workflow is a two-group unpaired limma analysis; paired, batch-confounded, repeated-measures or multi-factor studies must be modeled separately.",
            "A gene-panel hit is an association, not evidence that manipulating the gene restores pigment."
        ]
    }
    (out / "analysis_manifest.json").write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    (out / "run_limma.R").write_text(LIMMA_SCRIPT, encoding="utf-8")
    return result

LIMMA_SCRIPT = r'''args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1) stop("Usage: Rscript run_limma.R platform_annotation.tsv")
if (!requireNamespace("limma", quietly=TRUE)) stop("Install limma using BiocManager")
expr <- read.delim("expression.tsv", check.names=FALSE, stringsAsFactors=FALSE)
groups <- read.delim("groups.tsv", check.names=FALSE, stringsAsFactors=FALSE)
contrast_spec <- read.delim("contrast.tsv", check.names=FALSE, stringsAsFactors=FALSE)
panel <- read.delim("repigmentation_gene_panel.tsv", check.names=FALSE, stringsAsFactors=FALSE)
ann <- read.delim(args[[1]], check.names=FALSE, stringsAsFactors=FALSE)
if (!all(c("ID", "Gene Symbol") %in% names(ann))) stop("Annotation TSV needs ID and Gene Symbol columns")
if (anyDuplicated(groups$sample_id)) stop("Duplicate sample IDs")
if (!setequal(names(expr)[-1], groups$sample_id)) stop("Expression and group sample IDs differ")
groups <- groups[match(names(expr)[-1], groups$sample_id),]
if (any(is.na(groups$group)) || any(groups$group == "")) stop("Missing sample group")
if (length(unique(groups$group)) != 2) stop("Exactly two groups required")
if (any(table(groups$group) < 2)) stop("At least two biological replicates per group required")
if (nrow(contrast_spec) != 1) stop("Invalid contrast specification")
numerator <- as.character(contrast_spec$numerator[[1]])
denominator <- as.character(contrast_spec$denominator[[1]])
if (!all(c(numerator, denominator) %in% groups$group)) stop("Contrast groups not found in sample manifest")
mat <- as.matrix(expr[, -1, drop=FALSE]); storage.mode(mat) <- "numeric"; rownames(mat) <- expr$feature_id
if (any(!is.finite(mat))) stop("Non-finite expression values")
group <- factor(groups$group, levels=c(denominator, numerator))
design <- model.matrix(~0 + group); colnames(design) <- levels(group)
contrast <- rep(0, ncol(design)); names(contrast) <- colnames(design)
contrast[[numerator]] <- 1; contrast[[denominator]] <- -1
fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(mat, design), contrasts=contrast))
probe <- limma::topTable(fit, number=Inf, sort.by="P")
probe$feature_id <- rownames(probe)
write.csv(probe, "probe_level_limma.csv", row.names=FALSE)
ann <- ann[, c("ID", "Gene Symbol")]; names(ann) <- c("feature_id", "Gene_Symbol")
mapped <- merge(data.frame(feature_id=rownames(mat), mat, check.names=FALSE), ann, by="feature_id")
mapped <- mapped[!is.na(mapped$Gene_Symbol) & mapped$Gene_Symbol!="",]
if (!nrow(mapped)) stop("No features mapped; inspect platform annotation")
gene_mat <- limma::avereps(as.matrix(mapped[, names(expr)[-1], drop=FALSE]), ID=mapped$Gene_Symbol)
gene_fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(gene_mat, design), contrasts=contrast))
gene <- limma::topTable(gene_fit, number=Inf, sort.by="P")
gene$gene_symbol <- rownames(gene)
write.csv(gene, "gene_level_limma.csv", row.names=FALSE)
panel_results <- merge(panel, gene, by.x="gene_symbol", by.y="gene_symbol", all.x=TRUE, sort=FALSE)
panel_results$FDR_status <- ifelse(is.na(panel_results$adj.P.Val), "not_measured", ifelse(panel_results$adj.P.Val < 0.05, "FDR_lt_0.05", "not_FDR_significant"))
panel_results <- panel_results[order(match(panel_results$priority, c("P1","P2","P3")), panel_results$adj.P.Val, na.last=TRUE),]
write.csv(panel_results, "repigmentation_target_panel_results.csv", row.names=FALSE)
writeLines(capture.output(sessionInfo()), "R_sessionInfo.txt")
cat("Completed contrast:", numerator, "vs", denominator, "\n")
cat("Positive logFC means higher expression in", numerator, "\n")
cat("Interpretation: exploratory differential expression; not evidence of therapeutic repigmentation.\n")
'''
