# Stage 4: goodness of fit of the kernel power law, with the semi-parametric
# KS bootstrap of Clauset et al. (2009). Too slow for every year, so it runs
# on every 10th year (and the last year) of the report filter variant.
#
# Run from the r/ folder: Rscript scripts/04_ks_pvalues.R
for (f in list.files("R", full.names = TRUE)) source(f)

n_sims <- as.integer(Sys.getenv("LANGEVO_KS_SIMS", "50"))
max_candidates <- 100L
fits <- read_result("kernel_fits.csv") |>
  dplyr::filter(variant == "report")

res <- purrr::pmap(hist_files(), function(path, corpus, lang) {
  cached("kspvalue", corpus, lang, function() {
    hist <- readRDS(path) |> dplyr::filter(variant == "report")
    targets <- fits |>
      dplyr::filter(.data$corpus == !!corpus, .data$lang == !!lang) |>
      dplyr::filter(year %% 10 == 0 | year == max(year)) |>
      dplyr::select(corpus, lang, variant, year, xmin, alpha_plus, ks, types)
    mc_map(seq_len(nrow(targets)), function(i) {
      t <- targets[i, ]
      set.seed(t$year * 100 + match(lang, languages$lang) + as.integer(corpus))
      g <- dplyr::filter(hist, year == t$year)
      fit <- list(
        xmin = t$xmin, alpha = t$alpha_plus, ks = t$ks,
        n_tail = sum(g$n_words[g$count >= t$xmin])
      )
      b <- pl_bootstrap_p(g$count, g$n_words,
        fit = fit, n_sims = n_sims,
        max_candidates = max_candidates
      )
      dplyr::mutate(t,
        p_value = b$p, ks_sim_median = stats::median(b$ks_sim),
        n_sims = n_sims
      )
    }) |>
      purrr::list_rbind()
  })
}) |>
  purrr::list_rbind()

write_result(res, "kernel_ks_pvalues.csv")
write_run_info("04_ks_pvalues", list(
  years = "every 10th year and the last year", n_sims = n_sims,
  xmin_grid_in_simulations = max_candidates,
  seed = "100 * year + language index + corpus year", variant = "report"
))
