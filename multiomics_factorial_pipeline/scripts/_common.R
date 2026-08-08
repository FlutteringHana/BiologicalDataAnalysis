options(stringsAsFactors = FALSE)

abort <- function(...) stop(sprintf(...), call. = FALSE)

script_file <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit)) normalizePath(sub("^--file=", "", hit[[1]]), winslash = "/", mustWork = FALSE) else ""
}

parse_cli <- function(default_config = "config/project_config.json") {
  args <- commandArgs(trailingOnly = TRUE)
  out <- list(config = default_config)
  i <- 1L
  while (i <= length(args)) {
    if (args[[i]] %in% c("--config", "-c")) {
      if (i == length(args)) abort("%s requires a path", args[[i]])
      out$config <- args[[i + 1L]]
      i <- i + 2L
    } else if (args[[i]] %in% c("--help", "-h")) {
      cat("Usage: Rscript script.R [--config config/project_config.json]\n")
      quit(status = 0L)
    } else {
      abort("Unknown argument: %s", args[[i]])
    }
  }
  out
}

# Minimal standards-compliant JSON reader used when jsonlite is unavailable.
read_json_base <- function(path) {
  txt <- paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  pos <- 1L
  n <- nchar(txt, type = "chars")
  peek <- function() if (pos <= n) substr(txt, pos, pos) else ""
  skip_ws <- function() while (pos <= n && grepl("[[:space:]]", peek())) pos <<- pos + 1L
  parse_string <- function() {
    if (peek() != '"') abort("Invalid JSON string at character %d", pos)
    pos <<- pos + 1L
    value <- ""
    while (pos <= n) {
      ch <- peek(); pos <<- pos + 1L
      if (ch == '"') return(value)
      if (ch == "\\") {
        if (pos > n) abort("Invalid JSON escape")
        esc <- peek(); pos <<- pos + 1L
        map <- c('"'='"', '\\'='\\', '/'='/', 'b'='\b', 'f'='\f', 'n'='\n', 'r'='\r', 't'='\t')
        if (esc == "u") {
          hex <- substr(txt, pos, pos + 3L)
          if (!grepl("^[0-9A-Fa-f]{4}$", hex)) abort("Invalid JSON unicode escape")
          value <- paste0(value, intToUtf8(strtoi(hex, 16L))); pos <<- pos + 4L
        } else if (esc %in% names(map)) value <- paste0(value, unname(map[[esc]]))
        else abort("Invalid JSON escape: \\%s", esc)
      } else value <- paste0(value, ch)
    }
    abort("Unterminated JSON string")
  }
  parse_value <- NULL
  parse_array <- function() {
    pos <<- pos + 1L; skip_ws()
    out <- list()
    if (peek() == "]") { pos <<- pos + 1L; return(out) }
    repeat {
      out[[length(out) + 1L]] <- parse_value(); skip_ws()
      if (peek() == "]") { pos <<- pos + 1L; break }
      if (peek() != ",") abort("Expected ',' in JSON array at character %d", pos)
      pos <<- pos + 1L; skip_ws()
    }
    if (!length(out)) out else if (all(vapply(out, length, integer(1)) == 1L) &&
      all(vapply(out, function(x) is.atomic(x) || is.null(x), logical(1)))) unlist(out) else out
  }
  parse_object <- function() {
    pos <<- pos + 1L; skip_ws()
    out <- list()
    if (peek() == "}") { pos <<- pos + 1L; return(out) }
    repeat {
      key <- parse_string(); skip_ws()
      if (peek() != ":") abort("Expected ':' in JSON object at character %d", pos)
      pos <<- pos + 1L; skip_ws(); out[[key]] <- parse_value(); skip_ws()
      if (peek() == "}") { pos <<- pos + 1L; break }
      if (peek() != ",") abort("Expected ',' in JSON object at character %d", pos)
      pos <<- pos + 1L; skip_ws()
    }
    out
  }
  parse_value <- function() {
    skip_ws(); ch <- peek()
    if (ch == '"') return(parse_string())
    if (ch == "{") return(parse_object())
    if (ch == "[") return(parse_array())
    rest <- substr(txt, pos, n)
    if (startsWith(rest, "true")) { pos <<- pos + 4L; return(TRUE) }
    if (startsWith(rest, "false")) { pos <<- pos + 5L; return(FALSE) }
    if (startsWith(rest, "null")) { pos <<- pos + 4L; return(NULL) }
    token <- regmatches(rest, regexpr("^-?(0|[1-9][0-9]*)(\\.[0-9]+)?([eE][+-]?[0-9]+)?", rest))
    if (length(token) && nzchar(token)) { pos <<- pos + nchar(token); return(as.numeric(token)) }
    abort("Invalid JSON value at character %d", pos)
  }
  value <- parse_value(); skip_ws()
  if (pos <= n) abort("Unexpected trailing JSON at character %d", pos)
  value
}

read_project_config <- function(path) {
  if (!file.exists(path)) abort("Config file not found: %s", path)
  cfg <- if (requireNamespace("jsonlite", quietly = TRUE)) jsonlite::fromJSON(path, simplifyVector = TRUE) else read_json_base(path)
  cfg_path <- normalizePath(path, winslash = "/", mustWork = TRUE)
  cfg$project_root <- normalizePath(file.path(dirname(cfg_path), ".."), winslash = "/", mustWork = TRUE)
  cfg$config_path <- cfg_path
  cfg
}

project_path <- function(cfg, path) {
  if (is.null(path) || !length(path) || is.na(path) || !nzchar(path)) return(NA_character_)
  if (grepl("^([A-Za-z]:[/\\\\]|/)", path)) normalizePath(path, winslash = "/", mustWork = FALSE)
  else normalizePath(file.path(cfg$project_root, path), winslash = "/", mustWork = FALSE)
}

input_path <- function(cfg, key) {
  value <- cfg$input_files[[key]]
  if (is.null(value)) abort("Config input_files.%s is missing", key)
  project_path(cfg, value)
}

result_path <- function(cfg, path) {
  output_dir <- if (is.null(cfg$output_dir) || !nzchar(cfg$output_dir)) "results" else cfg$output_dir
  project_path(cfg, file.path(output_dir, path))
}

ensure_parent <- function(path) dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

read_csv_checked <- function(path, required = character(), optional = FALSE) {
  if (!file.exists(path)) {
    if (optional) return(NULL)
    abort("Input file not found: %s", path)
  }
  x <- read.csv(path, check.names = FALSE, na.strings = c("", "NA", "NaN"), fileEncoding = "UTF-8-BOM")
  missing <- setdiff(required, names(x))
  if (length(missing)) abort("%s is missing column(s): %s", path, paste(missing, collapse = ", "))
  x
}

write_csv <- function(x, path) {
  ensure_parent(path)
  write.csv(x, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
}

write_report <- function(lines, path) {
  ensure_parent(path)
  writeLines(enc2utf8(lines), path, useBytes = TRUE)
}

as_number <- function(x, default) if (is.null(x) || !length(x) || is.na(x)) default else as.numeric(x)

manifest_for <- function(cfg, assay) {
  path <- project_path(cfg, "data_intermediate/manifest/sample_manifest.csv")
  m <- read_csv_checked(path, c("assay_sample_id", "assay", "sex", "organ", "status"))
  m <- m[tolower(trimws(m$assay)) == assay & tolower(trimws(m$status)) == "include", , drop = FALSE]
  if (!nrow(m)) abort("No included %s samples in %s", assay, path)
  m$sex <- relevel(factor(m$sex), ref = cfg$reference_levels$sex)
  m$organ <- relevel(factor(m$organ), ref = cfg$reference_levels$organ)
  m
}

numeric_matrix <- function(df, id_col = names(df)[1]) {
  ids <- as.character(df[[id_col]])
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) abort("Feature IDs in '%s' must be non-empty and unique", id_col)
  vals <- df[setdiff(names(df), id_col)]
  mat <- suppressWarnings(sapply(vals, as.numeric))
  if (is.null(dim(mat))) mat <- matrix(mat, ncol = 1L, dimnames = list(NULL, names(vals)))
  rownames(mat) <- ids
  colnames(mat) <- names(vals)
  mat
}

align_samples <- function(mat, manifest) {
  ids <- as.character(manifest$assay_sample_id)
  missing <- setdiff(ids, colnames(mat))
  if (length(missing)) abort("Samples absent from abundance matrix: %s", paste(missing, collapse = ", "))
  mat[, ids, drop = FALSE]
}

has_informative_batch <- function(m) {
  if (!"batch" %in% names(m)) return(FALSE)
  b <- trimws(ifelse(is.na(m$batch), "", m$batch))
  length(unique(b[nzchar(b)])) > 1L && all(nzchar(b))
}

factorial_formula <- function(m, response = "value") {
  if (has_informative_batch(m)) as.formula(sprintf("%s ~ sex * organ + batch", response))
  else as.formula(sprintf("%s ~ sex * organ", response))
}

effect_rows_lm <- function(values, metadata, feature_id) {
  dat <- metadata; dat$value <- as.numeric(values)
  keep <- is.finite(dat$value)
  dat <- dat[keep, , drop = FALSE]
  if (nrow(dat) < 4L || length(unique(dat$sex)) < 2L || length(unique(dat$organ)) < 2L) return(NULL)
  if (has_informative_batch(dat)) dat$batch <- factor(dat$batch)
  fit <- tryCatch(lm(factorial_formula(dat), data = dat), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  co <- summary(fit)$coefficients
  wanted <- c(sexF = "sexF", organSZ = "organSZ", sexF_organSZ = "sexF:organSZ")
  rows <- lapply(names(wanted), function(label) {
    term <- wanted[[label]]
    if (!term %in% rownames(co)) return(NULL)
    data.frame(feature_id = feature_id, effect = label, estimate = co[term, 1], stderr = co[term, 2],
      t = co[term, 3], pvalue = co[term, 4], n_samples = nrow(dat), stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

add_fdr_direction <- function(x, p_col = "pvalue", estimate_col = "estimate") {
  if (!nrow(x)) { x$fdr <- numeric(); x$direction <- character(); return(x) }
  x$fdr <- ave(x[[p_col]], x$effect, FUN = function(p) p.adjust(p, method = "BH"))
  x$direction <- ifelse(x[[estimate_col]] > 0, "up", ifelse(x[[estimate_col]] < 0, "down", "neutral"))
  x
}

empty_frame <- function(columns) {
  x <- setNames(replicate(length(columns), character(), simplify = FALSE), columns)
  as.data.frame(x, stringsAsFactors = FALSE)
}

split_tokens <- function(x) {
  x <- as.character(x)
  unique(trimws(unlist(strsplit(x[!is.na(x)], "[;,|]"))))
}

first_existing_col <- function(x, candidates) {
  hit <- candidates[candidates %in% names(x)]
  if (length(hit)) hit[[1]] else NA_character_
}

scale_matrix <- function(x) {
  out <- t(scale(t(x)))
  out[!is.finite(out)] <- 0
  out
}
