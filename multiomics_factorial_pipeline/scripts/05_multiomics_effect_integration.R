#!/usr/bin/env Rscript
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(this_file, mustWork = TRUE)), "_common.R"))

args <- parse_cli()
cfg <- read_project_config(args$config)
omics_names <- c("metabolome", "rnaseq", "microbiome")
tables <- lapply(omics_names, function(omics) read_csv_checked(project_path(cfg,
  sprintf("data_intermediate/pathway/%s_pathway_summary.csv", omics)), optional = TRUE))
names(tables) <- omics_names
tables <- tables[vapply(tables, function(x) !is.null(x) && nrow(x) > 0, logical(1))]
if (!length(tables)) abort("No non-empty pathway summaries are available; run 04_pathway_effect_summary.R first")
all <- do.call(rbind, tables)
keys <- unique(all[, c("pathway_id", "effect")])
fdr_cut <- as_number(cfg$thresholds$fdr, 0.05)
weights <- c(metabolome = as_number(cfg$integration_weights$metabolome, 1),
  rnaseq = as_number(cfg$integration_weights$rnaseq, 1),
  microbiome = as_number(cfg$integration_weights$microbiome, 0.3))

rows <- lapply(seq_len(nrow(keys)), function(i) {
  x <- all[all$pathway_id == keys$pathway_id[i] & all$effect == keys$effect[i], , drop = FALSE]
  score <- setNames(rep(NA_real_, 3), omics_names)
  min_fdr <- setNames(rep(NA_real_, 3), omics_names)
  features <- setNames(rep("", 3), omics_names)
  for (omics in unique(x$omics)) {
    y <- x[x$omics == omics, , drop = FALSE]
    score[omics] <- weighted.mean(y$signed_score, pmax(y$n_features, 1), na.rm = TRUE) * weights[omics]
    min_fdr[omics] <- if (any(is.finite(y$min_fdr))) min(y$min_fdr, na.rm = TRUE) else NA_real_
    features[omics] <- paste(unique(split_tokens(y$feature_ids)), collapse = ";")
  }
  available <- is.finite(score)
  direction <- sign(score[available]); direction <- direction[direction != 0]
  positive <- sum(direction > 0); negative <- sum(direction < 0)
  n_same <- if (length(direction)) max(positive, negative) else 0L
  consistency <- if (sum(available) == 1L) "single_omics_only" else if (positive > 0 && negative > 0) "opposite_direction" else if (n_same >= 2L) "same_direction" else "weak_or_unclear"
  significant <- is.finite(min_fdr) & min_fdr <= fdr_cut & is.finite(score) & score != 0
  evidence <- if (sum(significant) >= 2L && consistency == "same_direction") "strong"
    else if (sum(significant) >= 1L && n_same >= 2L && consistency == "same_direction") "moderate"
    else if (any(available & score != 0)) "exploratory" else "not_supported"
  pname <- x$pathway_name[!is.na(x$pathway_name) & nzchar(x$pathway_name)][1]
  if (is.na(pname) || !length(pname)) pname <- keys$pathway_id[i]
  data.frame(pathway_id = keys$pathway_id[i], pathway_name = pname, effect = keys$effect[i],
    metabolome_score = score["metabolome"], rnaseq_score = score["rnaseq"], microbiome_score = score["microbiome"],
    n_omics_available = sum(available), n_omics_same_direction = n_same,
    consistency_class = consistency, evidence_class = evidence,
    metabolome_feature_ids = features["metabolome"], rnaseq_feature_ids = features["rnaseq"],
    microbiome_feature_ids = features["microbiome"],
    feature_ids = paste(unique(split_tokens(features)), collapse = ";"),
    notes = sprintf("weighted scores: metabolome=%.2g, rnaseq=%.2g, PICRUSt2=%.2g; PICRUSt2 is auxiliary evidence",
      weights["metabolome"], weights["rnaseq"], weights["microbiome"]), stringsAsFactors = FALSE)
})
result <- do.call(rbind, rows)
evidence_order <- match(result$evidence_class, c("strong", "moderate", "exploratory", "not_supported"))
result <- result[order(evidence_order, -result$n_omics_same_direction, result$pathway_id, result$effect), ]
write_csv(result, result_path(cfg, "tables/multiomics_pathway_consistency.csv"))
cat(sprintf("Integrated %d pathway/effect combinations.\n", nrow(result)))
