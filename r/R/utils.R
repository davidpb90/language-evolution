# Small helpers shared by the stage scripts.

results_dir <- function(...) file.path("results", ...)

derived_dir <- function(...) {
  d <- file.path(data_dir(), "derived")
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  file.path(d, ...)
}

#' Number of worker processes for parallel::mclapply.
n_cores <- function() as.integer(Sys.getenv("LANGEVO_CORES", "8"))

#' Record a stage's parameters, package versions and timing in
#' results/run.json (merged with what earlier stages wrote).
write_run_info <- function(stage, params = list()) {
  path <- results_dir("run.json")
  info <- if (file.exists(path)) jsonlite::read_json(path) else list()
  pkgs <- c("dplyr", "tidyr", "readr", "purrr", "stringr", "tibble", "ggplot2",
            "poweRlaw", "segmented", "testthat", "jsonlite", "svglite")
  info$r_version <- R.version.string
  info$packages <- as.list(vapply(pkgs, function(p) {
    if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_
  }, character(1)))
  info$stages[[stage]] <- c(list(finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")), params)
  jsonlite::write_json(info, path, auto_unbox = TRUE, pretty = TRUE, digits = NA)
}

#' Write a tidy CSV with a fixed number of significant digits.
write_result <- function(df, name) {
  df <- dplyr::mutate(df, dplyr::across(dplyr::where(is.double), \(x) signif(x, 6)))
  readr::write_csv(df, results_dir(name), na = "")
  invisible(df)
}

