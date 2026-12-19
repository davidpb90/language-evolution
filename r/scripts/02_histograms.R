# Stage 2: sum the per-source histograms into one histogram per corpus,
# language, filter variant and year; write types and tokens per year.
#
# Run from the r/ folder: Rscript scripts/02_histograms.R
for (f in list.files("R", full.names = TRUE)) source(f)

combos <- tidyr::expand_grid(corpus = names(corpus_years), lang = languages$lang)

hists <- purrr::pmap(combos, function(corpus, lang) {
  folder <- file.path(data_dir(), "hist", corpus, lang)
  expected <- source_files_expected(corpus, lang)
  n_done <- length(list.files(folder, pattern = "\\.done$"))
  complete <- n_done == expected
  if (!complete) {
    message("skip ", corpus, " ", lang, ": ", n_done, " source files done")
    return(NULL)
  }
  out <- derived_dir(sprintf("hist_%s_%s.rds", corpus, lang))
  newest <- max(file.mtime(list.files(folder, pattern = "\\.done$", full.names = TRUE)))
  if (file.exists(out) && file.mtime(out) > newest) {
    return(readRDS(out)) # unchanged: keep the file, so later stages' caches stay valid
  }
  h <- read_histograms(corpus, lang)
  saveRDS(h, out)
  message("read ", corpus, " ", lang, ": ", nrow(h), " histogram rows")
  h
})

totals <- purrr::list_rbind(hists) |>
  histogram_totals() |>
  dplyr::arrange(corpus, lang, variant, year)
write_result(totals, "types_tokens.csv")
write_run_info("02_histograms", list(
  corpora = unique(totals$corpus),
  languages = unique(paste(totals$corpus, totals$lang)),
  years = corpus_years
))
