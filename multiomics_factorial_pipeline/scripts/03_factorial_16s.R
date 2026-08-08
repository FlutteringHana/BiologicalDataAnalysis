#!/usr/bin/env Rscript
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(this_file, mustWork = TRUE)), "_common.R"))

args <- parse_cli()
cfg <- read_project_config(args$config)
set.seed(as.integer(as_number(cfg$random_seed, 20260808)))
manifest <- manifest_for(cfg, "16s")
asv_path <- input_path(cfg, "asv_table")
taxonomy_path <- input_path(cfg, "taxonomy_table")
asv_df <- read_csv_checked(asv_path)
asv_id_col <- names(asv_df)[1]
counts <- align_samples(numeric_matrix(asv_df, asv_id_col), manifest)
if (any(!is.finite(counts)) || any(counts < 0)) abort("ASV counts must be finite and non-negative")
lib_size <- colSums(counts)
if (any(lib_size <= 0)) abort("Empty 16S library/libraries: %s", paste(names(lib_size)[lib_size <= 0], collapse = ", "))

alpha <- data.frame(sample_id = colnames(counts),
  observed_asv = colSums(counts > 0),
  shannon = apply(counts, 2, function(x) { p <- x[x > 0] / sum(x); -sum(p * log(p)) }),
  stringsAsFactors = FALSE)
alpha_meta <- manifest[match(alpha$sample_id, manifest$assay_sample_id), , drop = FALSE]
alpha_fits <- lapply(c("observed_asv", "shannon"), function(metric) {
  x <- effect_rows_lm(alpha[[metric]], alpha_meta, metric)
  if (!is.null(x)) x$metric <- metric
  x
})
alpha_fits <- Filter(Negate(is.null), alpha_fits)
if (!length(alpha_fits)) abort("No alpha-diversity model could be fitted; check design replication")
alpha_results <- do.call(rbind, alpha_fits)
alpha_results <- add_fdr_direction(alpha_results)
alpha_results$model <- if (has_informative_batch(manifest)) "diversity ~ sex * organ + batch" else "diversity ~ sex * organ"
alpha_results <- alpha_results[, c("metric", "effect", "estimate", "stderr", "t", "pvalue", "fdr", "direction", "model", "n_samples")]

bray_distance <- function(x) {
  n <- ncol(x); d <- matrix(0, n, n, dimnames = list(colnames(x), colnames(x)))
  for (i in seq_len(n - 1L)) for (j in (i + 1L):n) {
    den <- sum(x[, i] + x[, j]); d[i, j] <- d[j, i] <- if (den > 0) sum(abs(x[, i] - x[, j])) / den else 0
  }
  d
}
jaccard_distance <- function(x) {
  z <- x > 0; n <- ncol(z); d <- matrix(0, n, n, dimnames = list(colnames(z), colnames(z)))
  for (i in seq_len(n - 1L)) for (j in (i + 1L):n) {
    union <- sum(z[, i] | z[, j]); d[i, j] <- d[j, i] <- if (union > 0) 1 - sum(z[, i] & z[, j]) / union else 0
  }
  d
}
euclid_distance <- function(x) as.matrix(dist(t(x)))
clr <- sweep(log(counts + 0.5), 2, colMeans(log(counts + 0.5)), "-")
distances <- list(Bray_Curtis = bray_distance(counts), Jaccard = jaccard_distance(counts), Aitchison = euclid_distance(clr))

hat <- function(X) X %*% solve(crossprod(X), t(X))
gower <- function(D) {
  n <- nrow(D); C <- diag(n) - matrix(1 / n, n, n); -0.5 * C %*% (D^2) %*% C
}
pseudo_f <- function(G, X0, X1) {
  H0 <- hat(X0); H1 <- hat(X1); n <- nrow(G)
  df1 <- qr(X1)$rank - qr(X0)$rank; df2 <- n - qr(X1)$rank
  if (df1 <= 0 || df2 <= 0) return(c(F = NA_real_, R2 = NA_real_, df = df1, residual_df = df2))
  ss1 <- sum(diag((H1 - H0) %*% G)); ssr <- sum(diag((diag(n) - H1) %*% G))
  c(F = (ss1 / df1) / (ssr / df2), R2 = ss1 / sum(diag(G)), df = df1, residual_df = df2)
}
permanova_one <- function(D, meta, permutations) {
  if (has_informative_batch(meta)) {
    meta$batch <- factor(meta$batch)
    forms <- list(batch = ~ batch, sexF = ~ batch + sex, organSZ = ~ batch + sex + organ,
      sexF_organSZ = ~ batch + sex + organ + sex:organ)
    base <- ~ 1
  } else {
    forms <- list(sexF = ~ sex, organSZ = ~ sex + organ, sexF_organSZ = ~ sex + organ + sex:organ)
    base <- ~ 1
  }
  G <- gower(D); prior <- model.matrix(base, meta); rows <- list()
  for (term in names(forms)) {
    current <- model.matrix(forms[[term]], meta)
    obs <- pseudo_f(G, prior, current)
    perm_f <- replicate(permutations, { idx <- sample.int(nrow(G)); pseudo_f(G[idx, idx], prior, current)["F"] })
    rows[[term]] <- data.frame(effect = term, df = obs["df"], residual_df = obs["residual_df"],
      pseudo_F = obs["F"], R2 = obs["R2"], pvalue = (1 + sum(perm_f >= obs["F"], na.rm = TRUE)) / (1 + sum(is.finite(perm_f))))
    prior <- current
  }
  do.call(rbind, rows)
}
permutations <- as.integer(as_number(cfg$permanova_permutations, 999))
permanova <- do.call(rbind, lapply(names(distances), function(method) {
  x <- permanova_one(distances[[method]], manifest, permutations); x$distance <- method; x
}))
permanova$fdr <- ave(permanova$pvalue, permanova$distance, FUN = function(p) p.adjust(p, "BH"))
permanova$permutations <- permutations
permanova$test_type <- "sequential PERMANOVA"
permanova <- permanova[, c("distance", "effect", "df", "residual_df", "pseudo_F", "R2", "pvalue", "fdr", "permutations", "test_type")]

prevalence <- rowMeans(counts > 0)
taxa_keep <- prevalence >= as_number(cfg$thresholds$min_prevalence_16s, 0.1) & rowSums(counts) >= as_number(cfg$thresholds$min_total_count_16s, 10)
clr_taxa <- clr[taxa_keep, , drop = FALSE]
taxa_fits <- lapply(seq_len(nrow(clr_taxa)), function(i) effect_rows_lm(clr_taxa[i, ], manifest, rownames(clr_taxa)[i]))
taxa_fits <- Filter(Negate(is.null), taxa_fits)
if (length(taxa_fits)) taxa_effects <- add_fdr_direction(do.call(rbind, taxa_fits)) else taxa_effects <- empty_frame(c("feature_id", "effect", "estimate", "stderr", "t", "pvalue", "n_samples", "fdr", "direction"))
taxonomy <- read_csv_checked(taxonomy_path, optional = TRUE)
tax_cols <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
if (!is.null(taxonomy) && nrow(taxa_effects)) {
  tax_id <- first_existing_col(taxonomy, c("ASV_ID", "feature_id", names(taxonomy)[1])); idx <- match(taxa_effects$feature_id, taxonomy[[tax_id]])
  for (nm in tax_cols) taxa_effects[[tolower(nm)]] <- if (nm %in% names(taxonomy)) as.character(taxonomy[[nm]][idx]) else NA_character_
} else for (nm in tax_cols) taxa_effects[[tolower(nm)]] <- NA_character_
taxa_effects$model <- if (has_informative_batch(manifest)) "CLR abundance ~ sex * organ + batch" else "CLR abundance ~ sex * organ"
taxa_effects$method <- "feature-wise CLR linear model (exploratory compositional analysis)"
taxa_effects <- taxa_effects[, c("feature_id", tolower(tax_cols), "effect", "estimate", "stderr", "t", "pvalue", "fdr", "direction", "method", "model", "n_samples")]

picrust_path <- input_path(cfg, "picrust2_pathway")
picrust <- read_csv_checked(picrust_path, optional = TRUE)
picrust_cols <- c("pathway_id", "pathway_name", "effect", "estimate", "stderr", "t", "pvalue", "fdr", "direction", "model", "n_samples")
if (!is.null(picrust)) {
  pic_id_col <- names(picrust)[1]; pic_mat <- align_samples(numeric_matrix(picrust, pic_id_col), manifest)
  positive <- pic_mat[pic_mat > 0 & is.finite(pic_mat)]; pseudo <- if (length(positive)) min(positive) / 2 else 1
  pic_log <- log2(pic_mat + pseudo)
  pf <- Filter(Negate(is.null), lapply(seq_len(nrow(pic_log)), function(i) effect_rows_lm(pic_log[i, ], manifest, rownames(pic_log)[i])))
  if (length(pf)) {
    pic_effects <- add_fdr_direction(do.call(rbind, pf)); names(pic_effects)[names(pic_effects) == "feature_id"] <- "pathway_id"
    name_col <- first_existing_col(picrust, c("pathway_name", "description", "Name")); idx <- match(pic_effects$pathway_id, picrust[[pic_id_col]])
    pic_effects$pathway_name <- if (is.na(name_col)) pic_effects$pathway_id else as.character(picrust[[name_col]][idx])
    pic_effects$model <- if (has_informative_batch(manifest)) "log2 pathway abundance ~ sex * organ + batch" else "log2 pathway abundance ~ sex * organ"
    pic_effects <- pic_effects[, picrust_cols]
  } else pic_effects <- empty_frame(picrust_cols)
} else pic_effects <- empty_frame(picrust_cols)

write_csv(alpha_results, project_path(cfg, "data_intermediate/differential/16s_alpha_effects.csv"))
write_csv(permanova, project_path(cfg, "data_intermediate/differential/16s_permanova_results.csv"))
write_csv(taxa_effects, project_path(cfg, "data_intermediate/differential/16s_taxa_factorial_effects.csv"))
write_csv(pic_effects, project_path(cfg, "data_intermediate/differential/16s_picrust2_pathway_effects.csv"))
pooled_n <- sum(manifest$pairing_level == "pooled_group", na.rm = TRUE)
write_report(c("# 03 16S factorial-analysis QC report", "",
  sprintf("- Included samples: %d", ncol(counts)), sprintf("- ASVs: %d", nrow(counts)),
  sprintf("- ASVs retained for CLR feature models: %d", sum(taxa_keep)),
  sprintf("- Library sizes: %s", paste(sprintf("%s=%g", names(lib_size), lib_size), collapse = ", ")),
  sprintf("- PERMANOVA permutations: %d", permutations),
  sprintf("- `pairing_level = pooled_group` samples: %d", pooled_n),
  sprintf("- PICRUSt2: %s", if (is.null(picrust)) "input absent; output is header-only" else sprintf("analysed (%d result rows)", nrow(pic_effects))), "",
  "Alpha diversity includes observed ASVs and Shannon diversity. Faith PD was not calculated because no phylogenetic tree is configured.",
  "Beta diversity uses base-R Bray-Curtis, Jaccard, and Aitchison distances with sequential PERMANOVA.",
  "Taxon-level models use CLR abundance and are exploratory; pooled samples reduce the strength of independent-replicate claims."),
  result_path(cfg, "reports/03_16s_qc_report.md"))
cat("16S analysis complete.\n")
