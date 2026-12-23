# Stage 4: goodness of fit of the kernel power law, with the semi-parametric
# KS bootstrap of Clauset et al. (2009): 50 synthetic data sets per year, each
# refitted with the full xmin search (above the same floor as the kernel
# fit). Too slow for every year, so it runs on every 10th year and the last
# year of the report filter variant. Work is split into chunks of 10
# simulations so that no single worker holds a large language-year.
#
# Run from the r/ folder: Rscript scripts/04_ks_pvalues.R
for (f in list.files("R", full.names = TRUE)) source(f)

n_sims <- as.integer(Sys.getenv("LANGEVO_KS_SIMS", "50"))
chunk <- 10L
max_candidates <- 100L
max_local <- 50L
fits <- read_result("kernel_fits.csv") |>
  dplyr::filter(variant == "report")

res <- purrr::pmap(hist_files(), function(path, corpus, lang) {
  cached("kspvalue", corpus, lang, function() {
    hist <- readRDS(path) |> dplyr::filter(variant == "report")
    targets <- fits |>
      dplyr::filter(.data$corpus == !!corpus, .data$lang == !!lang) |>
      dplyr::filter(year %% 10 == 0 | year == max(year)) |>
      dplyr::select(corpus, lang, variant, year, tokens, xmin, alpha_plus, ks, types)
    jobs <- tidyr::expand_grid(i = seq_len(nrow(targets)), part = seq_len(n_sims %/% chunk))
    sims <- mc_map(seq_len(nrow(jobs)), function(j) {
      t <- targets[jobs$i[j], ]
      set.seed(t$year * 100 + match(lang, languages$lang) + as.integer(corpus) + 1e6 * jobs$part[j])
      g <- dplyr::filter(hist, year == t$year)
      fit <- list(
        xmin = t$xmin, alpha = t$alpha_plus, ks = t$ks,
        n_tail = sum(g$n_words[g$count >= t$xmin])
      )
      b <- pl_bootstrap_p(g$count, g$n_words,
        fit = fit, n_sims = chunk,
        max_candidates = max_candidates, max_local = max_local,
        xmin_floor = 1e-6 * t$tokens
      )
      tibble::tibble(i = jobs$i[j], ks_sim = b$ks_sim)
    }) |>
      purrr::list_rbind()
    summ <- sims |>
      dplyr::summarise(
        p_value = mean(ks_sim >= targets$ks[i[1]]),
        ks_sim_median = stats::median(ks_sim), n_sims = dplyr::n(), .by = i
      ) |>
      dplyr::arrange(i)
    dplyr::bind_cols(targets[summ$i, ], dplyr::select(summ, -i))
  })
}) |>
  purrr::list_rbind()

write_result(res, "kernel_ks_pvalues.csv")
write_run_info("04_ks_pvalues", list(
  years = "every 10th year and the last year", n_sims = n_sims,
  parallel = sprintf("%d workers, chunks of %d simulations", n_cores(), chunk),
  xmin_search_in_simulations = sprintf(
    "grid of %d, zooming local search of %d points, xmin >= 1e-6 x tokens",
    max_candidates, max_local
  ),
  seed = "100 * year + language index + corpus year + 1e6 * chunk", variant = "report"
))
