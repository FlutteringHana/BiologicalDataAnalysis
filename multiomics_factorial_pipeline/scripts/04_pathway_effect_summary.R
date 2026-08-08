#!/usr/bin/env Rscript
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(this_file, mustWork = TRUE)), "_common.R"))

args <- parse_cli()
cfg <- read_project_config(args$config)
fdr_cut <- as_number(cfg$thresholds$fdr, 0.05)
mapping <- read_csv_checked(input_path(cfg, "pathway_mapping"), optional = TRUE)
required_mapping <- c("feature_type", "feature_id", "pathway_id", "pathway_name")
if (!is.null(mapping)) {
  if (length(setdiff(required_mapping, names(mapping)))) abort("pathway_config.csv must contain: %s", paste(required_mapping, collapse = ", "))
  mapping <- mapping[mapping$feature_type %in% c("metabolome", "rnaseq", "microbiome") & nzchar(mapping$pathway_id), , drop = FALSE]
}

extract_pathways <- function(text) {
  if (is.na(text) || !nzchar(text)) return(character())
  hits <- regmatches(text, gregexpr("(?:map|ko)[0-9]{5}", text, perl = TRUE))[[1]]
  if (identical(hits, character(0)) || identical(hits, "")) character() else unique(hits)
}

expand_effects <- function(effects, omics, estimate_col, p_col, fdr_col, id_col, annotation_col = NA_character_) {
  if (is.null(effects) || !nrow(effects)) return(NULL)
  rows <- list(); k <- 0L
  omap <- if (is.null(mapping)) NULL else mapping[mapping$feature_type == omics, , drop = FALSE]
  for (i in seq_len(nrow(effects))) {
    feature_id <- as.character(effects[[id_col]][i])
    keys <- feature_id
    if (!is.na(annotation_col) && annotation_col %in% names(effects)) keys <- unique(c(keys, split_tokens(effects[[annotation_col]][i])))
    mapped <- if (is.null(omap)) omap else omap[omap$feature_id %in% keys, , drop = FALSE]
    direct <- if (!is.na(annotation_col) && annotation_col %in% names(effects)) extract_pathways(as.character(effects[[annotation_col]][i])) else character()
    path_ids <- unique(c(if (!is.null(mapped)) as.character(mapped$pathway_id) else character(), direct))
    if (!length(path_ids)) next
    for (path_id in path_ids) {
      k <- k + 1L
      map_name <- if (!is.null(mapped)) mapped$pathway_name[mapped$pathway_id == path_id] else character()
      rows[[k]] <- data.frame(omics = omics, pathway_id = path_id,
        pathway_name = if (length(map_name) && nzchar(map_name[[1]])) map_name[[1]] else path_id,
        effect = as.character(effects$effect[i]), feature_id = feature_id,
        estimate = as.numeric(effects[[estimate_col]][i]), pvalue = as.numeric(effects[[p_col]][i]),
        fdr = as.numeric(effects[[fdr_col]][i]), stringsAsFactors = FALSE)
    }
  }
  if (length(rows)) do.call(rbind, rows) else NULL
}

summarize_pathways <- function(long, omics) {
  columns <- c("omics", "pathway_id", "pathway_name", "effect", "n_features", "n_sig_up", "n_sig_down",
    "mean_effect", "median_effect", "signed_score", "min_pvalue", "min_fdr", "fisher_p", "feature_ids")
  if (is.null(long) || !nrow(long)) return(empty_frame(columns))
  groups <- split(long, interaction(long$pathway_id, long$effect, drop = TRUE, lex.order = TRUE))
  rows <- lapply(groups, function(x) {
    # One feature can map through multiple annotation keys; count it once per pathway/effect.
    x <- x[!duplicated(x$feature_id), , drop = FALSE]
    sig <- is.finite(x$fdr) & x$fdr <= fdr_cut
    valid_p <- x$pvalue[is.finite(x$pvalue) & x$pvalue > 0 & x$pvalue <= 1]
    fisher <- if (length(valid_p)) pchisq(-2 * sum(log(valid_p)), df = 2 * length(valid_p), lower.tail = FALSE) else NA_real_
    data.frame(omics = omics, pathway_id = x$pathway_id[1], pathway_name = x$pathway_name[1], effect = x$effect[1],
      n_features = nrow(x), n_sig_up = sum(sig & x$estimate > 0), n_sig_down = sum(sig & x$estimate < 0),
      mean_effect = mean(x$estimate, na.rm = TRUE), median_effect = median(x$estimate, na.rm = TRUE),
      signed_score = (sum(sig & x$estimate > 0) - sum(sig & x$estimate < 0)) / max(1, nrow(x)),
      min_pvalue = if (any(is.finite(x$pvalue))) min(x$pvalue, na.rm = TRUE) else NA_real_,
      min_fdr = if (any(is.finite(x$fdr))) min(x$fdr, na.rm = TRUE) else NA_real_, fisher_p = fisher,
      feature_ids = paste(unique(x$feature_id), collapse = ";"), stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)[, columns]
}

met <- read_csv_checked(project_path(cfg, "data_intermediate/differential/metabolome_factorial_effects.csv"), optional = TRUE)
rna <- read_csv_checked(project_path(cfg, "data_intermediate/differential/rnaseq_factorial_effects.csv"), optional = TRUE)
mic <- read_csv_checked(project_path(cfg, "data_intermediate/differential/16s_picrust2_pathway_effects.csv"), optional = TRUE)

met_long <- if (!is.null(met)) expand_effects(met, "metabolome", "estimate", "pvalue", "fdr", "feature_id", "kegg_compound") else NULL
rna_long <- if (!is.null(rna)) expand_effects(rna, "rnaseq", "log2FoldChange", "pvalue", "padj", "gene_id", "KEGG") else NULL
if (!is.null(mic) && nrow(mic)) {
  mic_long <- data.frame(omics = "microbiome", pathway_id = mic$pathway_id,
    pathway_name = if ("pathway_name" %in% names(mic)) mic$pathway_name else mic$pathway_id,
    effect = mic$effect, feature_id = mic$pathway_id, estimate = mic$estimate,
    pvalue = mic$pvalue, fdr = mic$fdr, stringsAsFactors = FALSE)
} else mic_long <- NULL

summaries <- list(
  metabolome = summarize_pathways(met_long, "metabolome"),
  rnaseq = summarize_pathways(rna_long, "rnaseq"),
  microbiome = summarize_pathways(mic_long, "microbiome")
)
for (omics in names(summaries)) write_csv(summaries[[omics]], project_path(cfg, sprintf("data_intermediate/pathway/%s_pathway_summary.csv", omics)))
cat(sprintf("Pathway summaries complete: metabolome=%d, rnaseq=%d, microbiome=%d rows.\n",
  nrow(summaries$metabolome), nrow(summaries$rnaseq), nrow(summaries$microbiome)))
