# Small helpers shared by the stage scripts.

results_dir <- function(...) file.path("results", ...)

derived_dir <- function(...) {
  d <- file.path(data_dir(), "derived")
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  file.path(d, ...)
}

#' Pearson correlation, NA when fewer than 3 complete pairs.
safe_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3) NA_real_ else stats::cor(x[ok], y[ok])
}

#' Number of worker processes for parallel::mclapply.
n_cores <- function() as.integer(Sys.getenv("LANGEVO_CORES", "10"))

#' Record a stage's parameters, package versions and timing in
#' results/run.json (merged with what earlier stages wrote).
write_run_info <- function(stage, params = list()) {
  path <- results_dir("run.json")
  info <- if (file.exists(path)) jsonlite::read_json(path) else list()
  pkgs <- c(
    "dplyr", "tidyr", "readr", "purrr", "stringr", "tibble", "ggplot2",
    "poweRlaw", "segmented", "testthat", "jsonlite", "svglite"
  )
  info$r_version <- R.version.string
  info$packages <- as.list(vapply(pkgs, function(p) {
    if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_
  }, character(1)))
  info$stages[[stage]] <- c(list(finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")), params)
  jsonlite::write_json(info, path, auto_unbox = TRUE, pretty = TRUE, digits = NA)
}

#' Write a tidy CSV; non-integer numbers are rounded to 6 significant digits.
write_result <- function(df, name) {
  round_frac <- function(x) {
    if (all(x == round(x), na.rm = TRUE)) x else signif(x, 6)
  }
  df <- dplyr::mutate(df, dplyr::across(dplyr::where(is.double), round_frac))
  readr::write_csv(df, results_dir(name), na = "")
  invisible(df)
}

#' Histogram files (one per corpus and language) written by stage 2.
hist_files <- function() {
  f <- list.files(derived_dir(), pattern = "^hist_\\d{4}_[a-z]{3}\\.rds$", full.names = TRUE)
  out <- tibble::tibble(
    path = f,
    corpus = sub("^hist_(\\d{4})_.*$", "\\1", basename(f)),
    lang = sub("^hist_\\d{4}_([a-z]{3})\\.rds$", "\\1", basename(f))
  )
  # LANGEVO_CORPORA="2012" restricts a run to some corpora
  only <- Sys.getenv("LANGEVO_CORPORA")
  if (nzchar(only)) out <- dplyr::filter(out, .data$corpus %in% strsplit(only, ",")[[1]])
  # LANGEVO_LANGS="eng,ger" restricts a run to some languages
  langs <- Sys.getenv("LANGEVO_LANGS")
  if (nzchar(langs)) out <- dplyr::filter(out, .data$lang %in% strsplit(langs, ",")[[1]])
  out
}

#' Compute a stage's result for one corpus and language, or reuse the cached
#' copy when it is newer than the histogram it came from. Lets the 2012
#' results be produced while the 2020 data are still streaming.
cached <- function(stage, corpus, lang, compute) {
  out <- derived_dir(sprintf("%s_%s_%s.rds", stage, corpus, lang))
  src <- derived_dir(sprintf("hist_%s_%s.rds", corpus, lang))
  if (file.exists(out) && file.mtime(out) > file.mtime(src)) {
    return(readRDS(out))
  }
  res <- compute()
  saveRDS(res, out)
  res
}

#' Read a CSV from results/, keeping `corpus` as text ("2012", "2020").
read_result <- function(name) {
  path <- results_dir(name)
  if (!file.exists(path)) {
    return(NULL)
  }
  readr::read_csv(path,
    col_types = readr::cols(corpus = "c", .default = readr::col_guess()),
    show_col_types = FALSE
  )
}

#' parallel::mclapply that fails loudly: stops with the first worker error
#' instead of silently returning try-error objects.
mc_map <- function(x, f) {
  out <- parallel::mclapply(x, f, mc.cores = n_cores(), mc.preschedule = FALSE)
  bad <- vapply(out, inherits, logical(1), what = "try-error")
  if (any(bad)) {
    stop(sum(bad), " of ", length(out), " jobs failed; first error: ", out[[which(bad)[1]]])
  }
  out
}

#' Evaluate `expr`, returning `default` if it takes longer than `seconds`
#' (elapsed) or fails.
with_time_limit <- function(expr, seconds, default = NULL) {
  setTimeLimit(elapsed = seconds, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf), add = TRUE)
  tryCatch(expr, error = function(e) default)
}
