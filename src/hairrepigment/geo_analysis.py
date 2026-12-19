"""Guarded GEO matrix preparation for a limma-based exploratory analysis."""
from __future__ import annotations
import csv, gzip, json, math
from pathlib import Path
from typing import Any

def _open_text(path):
    p=Path(path)
    return gzip.open(p,"rt",encoding="utf-8",errors="replace",newline="") if p.suffix==".gz" else p.open("r",encoding="utf-8",errors="replace",newline="")

def read_expression_matrix(path):
    rows=[]
    with _open_text(path) as handle:
        reader=csv.reader(handle,delimiter="\t",quotechar='"')
        for row in reader:
            if row and row[0]=="!series_matrix_table_begin":
                header=next(reader,[])
                break
        else:
            raise ValueError("GEO Series Matrix expression table is missing")
        if len(header)<3: raise ValueError("At least two expression samples are required")
        sample_ids=[x.strip().strip('"') for x in header[1:]]
        if len(sample_ids)!=len(set(sample_ids)): raise ValueError("Duplicate sample columns")
        for row in reader:
            if row and row[0]=="!series_matrix_table_end": break
            if len(row)!=len(header): continue
            try: values=[float(x) for x in row[1:]]
            except (ValueError,TypeError): continue
            if row[0] and all(math.isfinite(v) for v in values):
                rows.append({"feature_id":row[0].strip(),"values":values})
    if not rows: raise ValueError("No complete numeric expression rows found")
    return sample_ids,rows

def classify_matrix(rows):
    values=[v for row in rows[:min(len(rows),2000)] for v in row["values"]]
    if not values: return {"matrix_type":"unknown","confidence":"low","reason":"No numeric values"}
    frac=sum(abs(v-round(v))<1e-8 for v in values)/len(values)
    lo,hi=min(values),max(values)
    if frac>0.98 and lo>=0 and hi>100:
        kind,confidence,reason="raw_counts_candidate","moderate","Nearly all values are non-negative integers and range exceeds 100."
    elif lo>=-10 and hi<=40 and frac<0.98:
        kind,confidence,reason="continuous_log_scale_candidate","low","Values resemble processed log-scale expression; metadata must confirm."
    else: kind,confidence,reason="ambiguous","low","Numeric range cannot identify normalization or assay type."
    return {"matrix_type":kind,"confidence":confidence,"reason":reason,"min":lo,"max":hi,"integer_fraction":round(frac,4),"warning":"Heuristic only; confirm GEO processing protocol."}

def prepare_analysis(matrix_path,group_path,out_dir):
    groups=json.loads(Path(group_path).read_text(encoding="utf-8"))
    meta=groups.get("metadata",{}); samples=groups.get("samples",[])
    errors=[]
    if meta.get("verified_by_human") is not True: errors.append("Sample groups have not been human-verified.")
    if not meta.get("organism") or not meta.get("tissue"): errors.append("Organism and tissue must be recorded.")
    if meta.get("phenotype_focus") not in {"gray_vs_pigmented","repigmentation_intervention","prevention","other"}: errors.append("Phenotype focus is missing or invalid.")
    ids=[str(s.get("geo_accession","")).strip() for s in samples]
    if not ids or len(ids)!=len(set(ids)): errors.append("Sample manifest is empty or has duplicate IDs.")
    if any(not s.get("assigned_group") or not s.get("assignment_evidence") for s in samples): errors.append("Every sample needs an assigned_group and assignment_evidence.")
    if len({s.get("assigned_group") for s in samples})<2: errors.append("At least two groups are required.")
    if errors: raise ValueError(" ".join(errors))
    sample_ids,rows=read_expression_matrix(matrix_path)
    if set(ids)!=set(sample_ids):
        raise ValueError(f"Group manifest does not exactly match matrix samples. Missing assignments: {sorted(set(sample_ids)-set(ids))}; unexpected: {sorted(set(ids)-set(sample_ids))}")
    assessment=classify_matrix(rows)
    if assessment["matrix_type"]!="continuous_log_scale_candidate":
        raise ValueError(f"Blocked analysis: {assessment['matrix_type']}. limma accepts only confirmed normalized continuous/log-scale data. {assessment['reason']}")
    out=Path(out_dir); out.mkdir(parents=True,exist_ok=True)
    by_id={s["geo_accession"]:s for s in samples}
    with (out/"expression.tsv").open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f,delimiter="\t"); w.writerow(["feature_id",*sample_ids])
        for row in rows: w.writerow([row["feature_id"],*row["values"]])
    with (out/"groups.tsv").open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f,delimiter="\t"); w.writerow(["sample_id","group","assignment_evidence"])
        for sid in sample_ids: w.writerow([sid,by_id[sid]["assigned_group"],by_id[sid]["assignment_evidence"]])
    result={"accession":meta.get("accession",""),"organism":meta["organism"],"tissue":meta["tissue"],"phenotype_focus":meta["phenotype_focus"],"sample_count":len(sample_ids),"feature_count":len(rows),"groups":{g:sum(s["assigned_group"]==g for s in samples) for g in sorted({s["assigned_group"] for s in samples})},"matrix_assessment":assessment,"normalization_confirmed_by_human":meta.get("normalization_confirmed_by_human") is True,"analysis_status":"prepared_not_run","limitations":["No normalization is performed here.","Confirm log transformation and normalization from GEO record before limma.","Provide platform annotation TSV with columns ID and Gene Symbol; verify GPL and organism.","Starter R script is a simple two-group comparison, not suitable for paired or batch-confounded designs."]}
    (out/"analysis_manifest.json").write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    (out/"run_limma.R").write_text(LIMMA_SCRIPT,encoding="utf-8")
    return result

LIMMA_SCRIPT = r'''args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1) stop("Usage: Rscript run_limma.R platform_annotation.tsv")
if (!requireNamespace("limma", quietly=TRUE)) stop("Install limma using BiocManager")
expr <- read.delim("expression.tsv",check.names=FALSE,stringsAsFactors=FALSE)
groups <- read.delim("groups.tsv",check.names=FALSE,stringsAsFactors=FALSE)
ann <- read.delim(args[[1]],check.names=FALSE,stringsAsFactors=FALSE)
if (!all(c("ID","Gene Symbol") %in% names(ann))) stop("Annotation TSV needs ID and Gene Symbol columns")
if (anyDuplicated(groups$sample_id)) stop("Duplicate sample IDs")
if (!setequal(names(expr)[-1],groups$sample_id)) stop("Expression and group sample IDs differ")
groups <- groups[match(names(expr)[-1],groups$sample_id),]
if (any(is.na(groups$group)) || length(unique(groups$group)) != 2) stop("Exactly two complete groups required")
if (any(table(groups$group)<2)) stop("At least two biological replicates per group required")
mat <- as.matrix(expr[,-1,drop=FALSE]); storage.mode(mat) <- "numeric"; rownames(mat) <- expr$feature_id
if (any(!is.finite(mat))) stop("Non-finite values")
group <- factor(groups$group); design <- model.matrix(~0+group); colnames(design) <- levels(group)
contrast <- limma::makeContrasts(contrasts=paste0(levels(group)[2],"-",levels(group)[1]),levels=design)
fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(mat,design),contrast))
probe <- limma::topTable(fit,number=Inf,sort.by="P"); probe$feature_id <- rownames(probe)
write.csv(probe,"probe_level_limma.csv",row.names=FALSE)
ann <- ann[,c("ID","Gene Symbol")]; names(ann) <- c("feature_id","Gene_Symbol")
mapped <- merge(data.frame(feature_id=rownames(mat),mat,check.names=FALSE),ann,by="feature_id")
mapped <- mapped[!is.na(mapped$Gene_Symbol) & mapped$Gene_Symbol!="",]
if (!nrow(mapped)) stop("No features mapped; inspect platform annotation")
gene_mat <- limma::avereps(as.matrix(mapped[,names(expr)[-1],drop=FALSE]),ID=mapped$Gene_Symbol)
gene_fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(gene_mat,design),contrast))
gene <- limma::topTable(gene_fit,number=Inf,sort.by="P"); gene$gene_symbol <- rownames(gene)
write.csv(gene,"gene_level_limma.csv",row.names=FALSE)
writeLines(capture.output(sessionInfo()),"R_sessionInfo.txt")
cat("Completed. Contrast:",levels(group)[2],"vs",levels(group)[1],"\n")
'''
