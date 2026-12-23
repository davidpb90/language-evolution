# Stage 3b: how much do the kernel results depend on the xmin floor of the
# kernel search (1e-6 x tokens in stage 3)? Refit the report variant with
# floors of 3e-6 and 1e-5 and compare the alpha+ trends. Also count, per
# corpus, variant and language, the years in which the free search (no
# floor) fell below the floor.
#
# Run from the r/ folder: Rscript scripts/03b_floor_sensitivity.R
for (f in list.files("R", full.names = TRUE)) source(f)

floors <- c(1e-6, 3e-6, 1e-5)
kernel <- read_result("kernel_fits.csv")

refits <- purrr::pmap(hist_files(), function(path, corpus, lang) {
  cached("floors", corpus, lang, function() {
    groups <- readRDS(path) |>
      dplyr::filter(variant == "report") |>
      dplyr::group_by(year) |>
      dplyr::group_split()
    mc_map(groups, function(g) {
      tokens <- sum(g$count * g$n_words)
      purrr::map(floors, function(fl) {
        f <- fit_powerlaw(g$count, g$n_words, max_candidates = 300L, xmin_floor = fl * tokens)
        tibble::tibble(
          corpus = corpus, lang = lang, year = g$year[1], floor = fl,
          alpha_plus = f$alpha, xmin = f$xmin, kink_rel = f$xmin / tokens,
          kernel_types = sum(g$n_words[g$count >= f$xmin])
        )
      }) |>
        purrr::list_rbind()
    }) |>
      purrr::list_rbind()
  })
}) |>
  purrr::list_rbind()

sensitivity <- refits |>
  dplyr::summarise(
    alpha_start = mean(alpha_plus[year < min(year) + 20]),
    alpha_end = mean(alpha_plus[year > max(year) - 20]),
    alpha_trend_per_century = trend_per_century(year, alpha_plus),
    kink_rel_median = stats::median(kink_rel),
    kernel_types_median = stats::median(kernel_types),
    years_at_floor = sum(xmin <= floor * 1.05 * (xmin / kink_rel)),
    .by = c(corpus, lang, floor)
  )
write_result(sensitivity, "kernel_floor_sensitivity.csv")

affected <- kernel |>
  dplyr::summarise(
    n_years = dplyr::n(),
    free_below_floor = sum(xmin_free < 1e-6 * tokens),
    free_at_bottom = sum(xmin_free <= 60),
    .by = c(corpus, variant, lang)
  )
write_result(affected, "kernel_floor_years_affected.csv")
write_run_info("03b_floor_sensitivity", list(floors = floors, variant = "report"))
