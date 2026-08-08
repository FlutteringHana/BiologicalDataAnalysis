#!/usr/bin/env Rscript
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(this_file, mustWork = TRUE)), "_common.R"))

args <- parse_cli()
cfg <- read_project_config(args$config)
if (!requireNamespace("DESeq2", quietly = TRUE)) {
  abort(paste("Package 'DESeq2' is required for raw-count differential analysis.",
    "Install it with BiocManager::install('DESeq2'); no TPM/FPKM fallback is used."))
}
manifest <- manifest_for(cfg, "rnaseq")
counts_path <- input_path(cfg, "rnaseq_counts")
annotation_path <- input_path(cfg, "rnaseq_annotation")
counts_df <- read_csv_checked(counts_path)
id_col <- names(counts_df)[1]
counts <- align_samples(numeric_matrix(counts_df, id_col), manifest)
if (any(!is.finite(counts)) || any(counts < 0) || any(abs(counts - round(counts)) > 1e-8)) {
  abort("RNA-seq differential analysis requires finite, non-negative integer raw counts")
}
counts <- round(counts)
keep <- rowSums(counts >= 10) >= max(2L, floor(ncol(counts) * 0.25))
if (!any(keep)) abort("No genes pass the minimal count filter")
counts <- counts[keep, , drop = FALSE]

coldata <- manifest
rownames(coldata) <- coldata$assay_sample_id
if (has_informative_batch(coldata)) {
  coldata$batch <- factor(coldata$batch)
  design_formula <- ~ batch + sex + organ + sex:organ
  design_text <- "~ batch + sex + organ + sex:organ"
} else {
  design_formula <- ~ sex + organ + sex:organ
  design_text <- "~ sex + organ + sex:organ"
}
mm <- model.matrix(design_formula, data = coldata)
if (qr(mm)$rank < ncol(mm)) abort("RNA-seq design matrix is not full rank; inspect empty cells or confounded batch")
dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = design_formula)
dds <- DESeq2::DESeq(dds, quiet = TRUE)
result_names <- DESeq2::resultsNames(dds)

find_name <- function(candidates, pattern) {
  hit <- candidates[candidates %in% result_names]
  if (length(hit)) return(hit[[1]])
  hit <- grep(pattern, result_names, value = TRUE)
  if (length(hit) == 1L) return(hit[[1]])
  abort("Could not uniquely identify DESeq2 coefficient '%s'. Available: %s", pattern, paste(result_names, collapse = ", "))
}
coef_names <- c(
  sexF = find_name(c("sex_F_vs_M"), "^sex.*F.*M"),
  organSZ = find_name(c("organ_SZ_vs_QN"), "^organ.*SZ.*QN"),
  sexF_organSZ = find_name(c("sexF.organSZ", "sexF:organSZ"), "sex.*F.*organ.*SZ|organ.*SZ.*sex.*F")
)

results_list <- lapply(names(coef_names), function(effect) {
  res <- as.data.frame(DESeq2::results(dds, name = coef_names[[effect]], alpha = as_number(cfg$thresholds$fdr, 0.05)))
  data.frame(gene_id = rownames(res), effect = effect, baseMean = res$baseMean,
    log2FoldChange = res$log2FoldChange, lfcSE = res$lfcSE, stat = res$stat,
    pvalue = res$pvalue, padj = res$padj,
    direction = ifelse(res$log2FoldChange > 0, "up", ifelse(res$log2FoldChange < 0, "down", "neutral")),
    stringsAsFactors = FALSE)
})
effects <- do.call(rbind, results_list)
annotation <- read_csv_checked(annotation_path, optional = TRUE)
ann_fields <- c(gene_name = "gene_name", description = "description", GO = "GO", KEGG = "KEGG", KO = "KO", EC = "EC")
if (!is.null(annotation)) {
  ann_id <- first_existing_col(annotation, c("gene_id", names(annotation)[1]))
  idx <- match(effects$gene_id, annotation[[ann_id]])
  for (field in names(ann_fields)) effects[[field]] <- if (ann_fields[[field]] %in% names(annotation)) as.character(annotation[[ann_fields[[field]]]][idx]) else NA_character_
} else for (field in names(ann_fields)) effects[[field]] <- NA_character_
effects <- effects[, c("gene_id", names(ann_fields), "effect", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "direction")]

vst <- DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
vst_mat <- SummarizedExperiment::assay(vst)
normalized <- data.frame(gene_id = rownames(vst_mat), vst_mat, check.names = FALSE)
effect_path <- project_path(cfg, "data_intermediate/differential/rnaseq_factorial_effects.csv")
norm_path <- project_path(cfg, "data_intermediate/normalized/rnaseq_vst_expression.csv")
sig_path <- result_path(cfg, "tables/rnaseq_significant_genes.csv")
report_path <- result_path(cfg, "reports/02_rnaseq_qc_report.md")
write_csv(effects, effect_path); write_csv(normalized, norm_path)
fdr_cut <- as_number(cfg$thresholds$fdr, 0.05); lfc_cut <- as_number(cfg$thresholds$abs_log2fc, 1)
sig <- effects[is.finite(effects$padj) & effects$padj <= fdr_cut & abs(effects$log2FoldChange) >= lfc_cut, , drop = FALSE]
write_csv(sig, sig_path)
rep_counts <- table(manifest$group)
write_report(c("# 02 RNA-seq factorial-analysis QC report", "",
  sprintf("- Raw-count input: `%s`", counts_path), sprintf("- Included samples: %d", ncol(counts)),
  sprintf("- Input genes: %d", nrow(counts_df)), sprintf("- Genes after count filtering: %d", nrow(counts)),
  sprintf("- DESeq2 design: `%s`", design_text), sprintf("- Significant rows: %d", nrow(sig)), "",
  "## Replication", "", paste0("- `", names(rep_counts), "`: ", as.integer(rep_counts)), "",
  "DESeq2 used raw integer counts. VST values are for ordination/visualization only. Small replicate counts require conservative, pathway-level interpretation."), report_path)
cat("RNA-seq analysis complete.\n")
