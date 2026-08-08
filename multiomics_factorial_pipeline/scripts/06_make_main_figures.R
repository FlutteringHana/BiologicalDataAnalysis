#!/usr/bin/env Rscript
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(this_file, mustWork = TRUE)), "_common.R"))

args <- parse_cli()
cfg <- read_project_config(args$config)
fig_dir <- result_path(cfg, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
manifest_path <- project_path(cfg, "data_intermediate/manifest/sample_manifest.csv")
manifest <- read_csv_checked(manifest_path, c("assay_sample_id", "assay", "group", "sex", "organ", "status"))
manifest <- manifest[tolower(manifest$status) == "include", , drop = FALSE]
group_colors <- c("FM-QN" = "#D95F02", "FM-SZ" = "#E7298A", "MM-QN" = "#1B9E77", "MM-SZ" = "#7570B3")

pdf(file.path(fig_dir, "Fig1_study_design.pdf"), width = 9, height = 6)
counts <- xtabs(~ assay + group, manifest)
par(mar = c(7, 4, 3, 1))
barplot(counts, beside = TRUE, col = c("#66C2A5", "#FC8D62", "#8DA0CB"), las = 2,
  ylab = "Included samples", main = "Study design: sex x organ x omics")
legend("topright", legend = rownames(counts), fill = c("#66C2A5", "#FC8D62", "#8DA0CB"), bty = "n")
mtext(sprintf("Pairing: exact=%d, same-group=%d, pooled=%d, unknown=%d",
  sum(manifest$pairing_level == "exact_individual", na.rm = TRUE), sum(manifest$pairing_level == "same_group", na.rm = TRUE),
  sum(manifest$pairing_level == "pooled_group", na.rm = TRUE), sum(manifest$pairing_level == "unknown", na.rm = TRUE)), side = 1, line = 5.5, cex = .8)
dev.off()

read_norm <- function(path, assay) {
  x <- read_csv_checked(project_path(cfg, path), optional = TRUE)
  if (is.null(x) || ncol(x) < 3L) return(NULL)
  m <- numeric_matrix(x, names(x)[1]); meta <- manifest[manifest$assay == assay, , drop = FALSE]
  common <- intersect(meta$assay_sample_id, colnames(m)); if (length(common) < 3L) return(NULL)
  list(mat = m[, common, drop = FALSE], meta = meta[match(common, meta$assay_sample_id), , drop = FALSE])
}
ordination <- list(
  Metabolome = read_norm("data_intermediate/normalized/metabolome_log2_abundance.csv", "metabolome"),
  RNA = read_norm("data_intermediate/normalized/rnaseq_vst_expression.csv", "rnaseq")
)
asv <- read_csv_checked(input_path(cfg, "asv_table"), optional = TRUE)
meta16 <- manifest[manifest$assay == "16s", , drop = FALSE]
if (!is.null(asv) && nrow(meta16)) {
  am <- numeric_matrix(asv, names(asv)[1]); common <- intersect(meta16$assay_sample_id, colnames(am))
  if (length(common) >= 3L) {
    am <- am[, common, drop = FALSE]; clr <- sweep(log(am + 0.5), 2, colMeans(log(am + 0.5)), "-")
    ordination$`16S Aitchison` <- list(mat = clr, meta = meta16[match(common, meta16$assay_sample_id), , drop = FALSE])
  }
}
pdf(file.path(fig_dir, "Fig2_omics_ordination.pdf"), width = 11, height = 4)
par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
for (title in c("Metabolome", "RNA", "16S Aitchison")) {
  obj <- ordination[[title]]
  if (is.null(obj)) { plot.new(); title(main = title); text(.5, .5, "Input not available"); next }
  complete <- apply(obj$mat, 1, function(z) all(is.finite(z)))
  if (sum(complete) < 2L || ncol(obj$mat) < 3L) { plot.new(); title(main = title); text(.5, .5, "Insufficient variable features"); next }
  pc <- tryCatch(prcomp(t(obj$mat[complete, , drop = FALSE]), center = TRUE, scale. = FALSE), error = function(e) NULL)
  if (is.null(pc) || ncol(pc$x) < 2L) { plot.new(); title(main = title); text(.5, .5, "Ordination unavailable"); next }
  pct <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  plot(pc$x[, 1], pc$x[, 2], pch = 21, bg = group_colors[obj$meta$group], col = "grey20", cex = 1.4,
    xlab = sprintf("PC1 (%.1f%%)", pct[1]), ylab = sprintf("PC2 (%.1f%%)", pct[2]), main = title)
}
legend("bottomright", legend = names(group_colors), pt.bg = group_colors, pch = 21, bty = "n", cex = .7)
dev.off()

effect_specs <- list(
  metabolome = c("data_intermediate/differential/metabolome_factorial_effects.csv", "feature_id", "estimate", "fdr"),
  rnaseq = c("data_intermediate/differential/rnaseq_factorial_effects.csv", "gene_id", "log2FoldChange", "padj"),
  microbiome = c("data_intermediate/differential/16s_taxa_factorial_effects.csv", "feature_id", "estimate", "fdr")
)
effect_rows <- list()
for (omics in names(effect_specs)) {
  spec <- effect_specs[[omics]]; x <- read_csv_checked(project_path(cfg, spec[1]), optional = TRUE)
  if (is.null(x) || !nrow(x)) next
  tmp <- data.frame(label = paste(omics, x[[spec[2]]], sep = ":"), effect = x$effect,
    estimate = as.numeric(x[[spec[3]]]), fdr = as.numeric(x[[spec[4]]]), stringsAsFactors = FALSE)
  effect_rows[[omics]] <- tmp
}
pdf(file.path(fig_dir, "Fig3_factorial_effect_heatmap.pdf"), width = 8, height = 9)
if (!length(effect_rows)) { plot.new(); text(.5, .5, "Differential results not available") } else {
  e <- do.call(rbind, effect_rows); ranker <- aggregate(fdr ~ label, e, function(z) min(z, na.rm = TRUE))
  ranker <- ranker[order(ranker$fdr), ]; selected <- head(ranker$label, as.integer(as_number(cfg$top_n_features, 30)))
  e <- e[e$label %in% selected, ]; z <- xtabs(estimate ~ label + effect, e)
  z <- z[selected[selected %in% rownames(z)], c("sexF", "organSZ", "sexF_organSZ"), drop = FALSE]
  lim <- max(abs(z), na.rm = TRUE); if (!is.finite(lim) || lim == 0) lim <- 1
  par(mar = c(5, 13, 3, 2)); image(seq_len(ncol(z)), seq_len(nrow(z)), t(z[nrow(z):1, , drop = FALSE]),
    col = colorRampPalette(c("#2166AC", "white", "#B2182B"))(101), zlim = c(-lim, lim), axes = FALSE,
    xlab = "Factorial effect", ylab = "", main = "Top feature effects")
  axis(1, seq_len(ncol(z)), colnames(z)); axis(2, seq_len(nrow(z)), rev(rownames(z)), las = 2, cex.axis = .55)
}
dev.off()

consistency <- read_csv_checked(result_path(cfg, "tables/multiomics_pathway_consistency.csv"), optional = TRUE)
pdf(file.path(fig_dir, "Fig4_pathway_consistency.pdf"), width = 10, height = 7)
if (is.null(consistency) || !nrow(consistency)) { plot.new(); text(.5, .5, "Pathway integration results not available") } else {
  ord <- match(consistency$evidence_class, c("strong", "moderate", "exploratory", "not_supported"))
  x <- head(consistency[order(ord, -consistency$n_omics_same_direction), ], as.integer(as_number(cfg$top_n_pathways, 20)))
  scores <- rbind(x$metabolome_score, x$rnaseq_score, x$microbiome_score); rownames(scores) <- c("Metabolome", "RNA", "PICRUSt2")
  ylabels <- paste(x$pathway_name, x$effect, sep = " | "); par(mar = c(5, 15, 3, 2)); plot.new()
  plot.window(xlim = c(.5, 3.5), ylim = c(.5, nrow(x) + .5)); axis(1, 1:3, rownames(scores)); axis(2, seq_len(nrow(x)), ylabels, las = 2, cex.axis = .55)
  for (j in seq_len(nrow(x))) for (i in 1:3) if (is.finite(scores[i, j])) points(i, j,
    pch = 21, bg = if (scores[i, j] > 0) "#B2182B" else if (scores[i, j] < 0) "#2166AC" else "grey80",
    cex = 1 + 4 * min(1, abs(scores[i, j])))
  title("Multi-omics pathway concordance (PICRUSt2 down-weighted)"); box()
}
dev.off()

pdf(file.path(fig_dir, "Fig5_key_pathway_feature_detail.pdf"), width = 10, height = 7)
if (is.null(consistency) || !nrow(consistency)) { plot.new(); text(.5, .5, "No key pathway available") } else {
  ord <- match(consistency$evidence_class, c("strong", "moderate", "exploratory", "not_supported")); key <- consistency[order(ord, -consistency$n_omics_same_direction), ][1, ]
  detail <- list()
  for (omics in names(effect_specs)) {
    spec <- effect_specs[[omics]]; x <- read_csv_checked(project_path(cfg, spec[1]), optional = TRUE)
    ids_col <- paste0(omics, "_feature_ids"); ids <- if (ids_col %in% names(key)) split_tokens(key[[ids_col]]) else character()
    if (!is.null(x) && length(ids)) {
      y <- x[x[[spec[2]]] %in% ids & x$effect == key$effect, , drop = FALSE]
      if (nrow(y)) detail[[omics]] <- data.frame(label = paste(omics, y[[spec[2]]], sep = ":"), estimate = y[[spec[3]]])
    }
  }
  if (!length(detail)) { plot.new(); title(main = paste(key$pathway_name, key$effect)); text(.5, .5, "Mapped feature-level details unavailable") }
  else {
    d <- do.call(rbind, detail); d <- d[order(abs(d$estimate), decreasing = TRUE), ]; d <- head(d, 30)
    par(mar = c(5, 14, 4, 1)); barplot(rev(d$estimate), names.arg = rev(d$label), horiz = TRUE, las = 2,
      col = ifelse(rev(d$estimate) > 0, "#B2182B", "#2166AC"), border = NA, xlab = "Feature effect",
      main = sprintf("%s | %s", key$pathway_name, key$effect)); abline(v = 0, col = "grey30")
  }
}
dev.off()
cat(sprintf("Main figures written to %s\n", fig_dir))
