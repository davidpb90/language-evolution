# Stage 6: the unlimited lexicon (report section 3.3), three approaches:
#   1. power law fitted to the words below the kernel (count < xmin)
#   2. power law fitted to words with relative frequency < 1e-5
#   3. segmented regression on the log-log histogram, and how its result
#      depends on the number of histogram breaks
# Report filter variant only.
#
# Bounded so one corpus takes well under an hour on 10 workers:
#   - the xmin search uses a grid of 100 counts and a zooming local search
#     of 50 points (instead of 300 and exhaustive);
#   - KS bootstrap p-values for approaches 1 and 2 only every 20th year,
#     with 20 simulations each, split into (year, method) jobs;
#   - every fit has an elapsed-time limit; a fit that hits it is NA and
#     flagged in the output.
#
# Run from the r/ folder: Rscript scripts/06_unlimited.R
for (f in list.files("R", full.names = TRUE)) source(f)

n_sims <- as.integer(Sys.getenv("LANGEVO_UNL_SIMS", "20"))
p_step <- 20L
fit_limit <- 120 # seconds per power-law fit
sim_limit <- 900 # seconds per p-value (all simulations of one year and method)
break_grid <- c(10L, 15L, 20L, 30L, 50L, 100L)
search <- list(max_candidates = 100L, max_local = 50L)

kernel <- read_result("kernel_fits.csv") |>
  dplyr::filter(variant == "report")

keep_rows <- function(g, k, method) {
  if (method == "below_kernel") g$count < k$xmin else g$count < 1e-5 * k$tokens
}

res <- purrr::pmap(hist_files(), function(path, corpus, lang) {
  cached("unlimited", corpus, lang, function() {
    hist <- readRDS(path) |> dplyr::filter(variant == "report")
    k_lang <- dplyr::filter(kernel, .data$corpus == !!corpus, .data$lang == !!lang)
    years <- sort(unique(hist$year))

    # fits and segmented regressions: one job per year
    per_year <- mc_map(years, function(y) {
      g <- dplyr::filter(hist, year == y)
      k <- dplyr::filter(k_lang, year == y)
      fits <- purrr::map(c("below_kernel", "rel_freq_1e-5"), function(m) {
        keep <- keep_rows(g, k, m)
        f <- if (sum(keep) >= 10) {
          with_time_limit(
            do.call(fit_powerlaw, c(list(g$count[keep], g$n_words[keep]), search)),
            fit_limit
          )
        }
        tibble::tibble(
          corpus = corpus, lang = lang, year = y, method = m,
          alpha_minus = f$alpha %||% NA_real_, xmin = f$xmin %||% NA_real_,
          ks = f$ks %||% NA_real_, n_types = sum(g$n_words[keep]),
          timed_out = sum(keep) >= 10 && is.null(f)
        )
      }) |>
        purrr::list_rbind()
      seg <- purrr::map(break_grid, function(b) {
        with_time_limit(segmented_year(g$count, g$n_words, b), fit_limit,
          default = tibble::tibble(
            breaks = b, alpha_minus = NA_real_, alpha_plus = NA_real_, kink = NA_real_
          )
        )
      }) |>
        purrr::list_rbind() |>
        dplyr::mutate(corpus = corpus, lang = lang, year = y, .before = 1)
      list(fits = fits, seg = seg)
    })
    fits <- purrr::map(per_year, "fits") |> purrr::list_rbind()

    # p-values: one job per (tested year, method)
    jobs <- dplyr::filter(fits, year %% p_step == 0, is.finite(alpha_minus))
    pv <- mc_map(seq_len(nrow(jobs)), function(j) {
      u <- jobs[j, ]
      set.seed(u$year * 100 + match(lang, languages$lang) + as.integer(corpus) +
        7 * (u$method == "below_kernel"))
      g <- dplyr::filter(hist, year == u$year)
      k <- dplyr::filter(k_lang, year == u$year)
      keep <- keep_rows(g, k, u$method)
      fit <- list(
        xmin = u$xmin, alpha = u$alpha_minus, ks = u$ks,
        n_tail = sum(g$n_words[keep & g$count >= u$xmin])
      )
      b <- with_time_limit(
        do.call(pl_bootstrap_p, c(
          list(g$count[keep], g$n_words[keep], fit = fit, n_sims = n_sims), search
        )),
        sim_limit
      )
      dplyr::mutate(dplyr::select(u, corpus, lang, year, method),
        p_value = b$p %||% NA_real_, p_timed_out = is.null(b)
      )
    }) |>
      purrr::list_rbind()

    list(
      unlimited = dplyr::left_join(fits, pv, by = c("corpus", "lang", "year", "method")),
      segmented = purrr::map(per_year, "seg") |> purrr::list_rbind()
    )
  })
})

write_result(purrr::map(res, "unlimited") |> purrr::list_rbind(), "unlimited_powerlaw.csv")
write_result(purrr::map(res, "segmented") |> purrr::list_rbind(), "unlimited_segmented.csv")
write_run_info("06_unlimited", list(
  approaches = c(
    "power law below the kernel", "power law below relative frequency 1e-5",
    "segmented regression on log-binned density"
  ),
  xmin_search = "grid of 100 counts, zooming local search of 50",
  ks_p_values = sprintf("every %dth year, %d simulations", p_step, n_sims),
  time_limits_seconds = list(fit = fit_limit, p_value = sim_limit),
  segmented_breaks = break_grid,
  seed = "100 * year + language index + corpus year (+7 for below_kernel)"
))
