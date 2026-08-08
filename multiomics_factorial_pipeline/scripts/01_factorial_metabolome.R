#!/usr/bin/env Rscript
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(this_file, mustWork = TRUE)), "_common.R"))

args <- parse_cli()
cfg <- read_project_config(args$config)
manifest <- manifest_for(cfg, "metabolome")
abundance_path <- input_path(cfg, "metabolome_abundance")
annotation_path <- input_path(cfg, "metabolome_annotation")

abundance <- read_csv_checked(abundance_path)
if (!ncol(abundance) >= 2L) abort("Metabolome table must contain an ID column and sample columns")
id_col <- names(abundance)[1]
mat <- align_samples(numeric_matrix(abundance, id_col), manifest)
if (any(mat < 0, na.rm = TRUE)) abort("Metabolome abundance contains negative values")

max_missing <- as_number(cfg$thresholds$max_missing_fraction_metabolome, 0.5)
missing_fraction <- rowMeans(!is.finite(mat))
keep <- missing_fraction <= max_missing
if (!any(keep)) abort("All metabolite features failed the missing-value filter")
mat <- mat[keep, , drop = FALSE]
positive <- mat[is.finite(mat) & mat > 0]
pseudo_count <- if (length(positive)) min(positive) / 2 else 1
log_mat <- log2(mat + pseudo_count)

fits <- lapply(seq_len(nrow(log_mat)), function(i) effect_rows_lm(log_mat[i, ], manifest, rownames(log_mat)[i]))
fits <- Filter(Negate(is.null), fits)
if (!length(fits)) abort("No metabolite model could be fitted; check replication and factor levels")
effects <- add_fdr_direction(do.call(rbind, fits))

annotation <- read_csv_checked(annotation_path, optional = TRUE)
if (is.null(annotation)) {
  annotation <- data.frame(feature_id = rownames(log_mat), stringsAsFactors = FALSE)
  ann_id <- "feature_id"
} else {
  ann_id <- first_existing_col(annotation, c("ID", "feature_id", id_col))
  if (is.na(ann_id)) abort("Metabolome annotation needs an ID or feature_id column")
}
ann_index <- match(effects$feature_id, as.character(annotation[[ann_id]]))
pick_ann <- function(candidates) {
  col <- first_existing_col(annotation, candidates)
  if (is.na(col)) rep(NA_character_, nrow(effects)) else as.character(annotation[[col]][ann_index])
}
effects$feature_name <- pick_ann(c("Name", "feature_name", "name"))
effects$kegg_compound <- pick_ann(c("KEGG", "kegg_compound", "KEGG_ID"))
effects$superclass <- pick_ann(c("Superclass", "superclass"))
effects$class <- pick_ann(c("Class", "class"))
effects$subclass <- pick_ann(c("Subclass", "subclass"))
effects$model <- if (has_informative_batch(manifest)) "log2_abundance ~ sex * organ + batch" else "log2_abundance ~ sex * organ"
effects <- effects[, c("feature_id", "feature_name", "kegg_compound", "superclass", "class", "subclass",
  "effect", "estimate", "stderr", "t", "pvalue", "fdr", "direction", "model", "n_samples")]

normalized <- data.frame(feature_id = rownames(log_mat), log_mat, check.names = FALSE)
effect_path <- project_path(cfg, "data_intermediate/differential/metabolome_factorial_effects.csv")
norm_path <- project_path(cfg, "data_intermediate/normalized/metabolome_log2_abundance.csv")
sig_path <- result_path(cfg, "tables/metabolome_significant_features.csv")
report_path <- result_path(cfg, "reports/01_metabolome_qc_report.md")
write_csv(effects, effect_path)
write_csv(normalized, norm_path)
fdr_cut <- as_number(cfg$thresholds$fdr, 0.05)
lfc_cut <- as_number(cfg$thresholds$abs_log2fc, 1)
sig <- effects[is.finite(effects$fdr) & effects$fdr <= fdr_cut & abs(effects$estimate) >= lfc_cut, , drop = FALSE]
write_csv(sig, sig_path)

counts <- table(manifest$sex, manifest$organ)
report <- c("# 01 Metabolome factorial-analysis QC report", "",
  sprintf("- Input: `%s`", abundance_path),
  sprintf("- Included samples: %d", nrow(manifest)),
  sprintf("- Input features: %d", nrow(abundance)),
  sprintf("- Retained features: %d", nrow(log_mat)),
  sprintf("- Maximum allowed missing fraction: %.3f", max_missing),
  sprintf("- Pseudo-count: %.10g (half the smallest positive abundance; fallback 1)", pseudo_count),
  sprintf("- Model: `%s`", unique(effects$model)),
  sprintf("- Significant rows: %d (FDR <= %.3g and |effect| >= %.3g)", nrow(sig), fdr_cut, lfc_cut), "",
  "## Included samples by design cell", "", "| Sex | Organ | N |", "|---|---|---:|")
for (sx in rownames(counts)) for (og in colnames(counts)) report <- c(report, sprintf("| %s | %s | %d |", sx, og, counts[sx, og]))
report <- c(report, "", "Positive `sexF`, `organSZ`, and `sexF_organSZ` estimates mean F > M, SZ > QN, and a stronger F-vs-M contrast in SZ, respectively.")
write_report(report, report_path)
cat("Metabolome analysis complete.\n")
