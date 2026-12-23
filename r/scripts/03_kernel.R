# Stage 3: per corpus, language, filter variant and year, fit the discrete
# power law with xmin selection (alpha_plus and the kink) and measure the
# kernel lexicon (words with count >= xmin).
#
# Run from the r/ folder: Rscript scripts/03_kernel.R
for (f in list.files("R", full.names = TRUE)) source(f)

max_candidates <- 300L

fits <- purrr::pmap(hist_files(), function(path, corpus, lang) {
  cached("kernel", corpus, lang, function() {
    groups <- readRDS(path) |>
      dplyr::group_by(corpus, lang, variant, year) |>
      dplyr::group_split()
    mc_map(groups, function(g) {
      kernel_year(g$count, g$n_words, max_candidates = max_candidates) |>
        dplyr::mutate(
          corpus = g$corpus[1], lang = g$lang[1], variant = g$variant[1],
          year = g$year[1], .before = 1
        )
    }) |>
      purrr::list_rbind()
  })
}) |>
  purrr::list_rbind() |>
  dplyr::arrange(corpus, lang, variant, year)

write_result(fits, "kernel_fits.csv")
write_run_info("03_kernel", list(
  method = "discrete power-law MLE, xmin by minimum KS distance (Clauset et al. 2009)",
  xmin_search = sprintf(
    "log-spaced grid of %d distinct values, then exhaustive between the grid neighbours of the 5 best",
    max_candidates
  ),
  min_tail_distinct_values = 10,
  kernel = "words with count >= xmin"
))
