# Stage 6: the unlimited lexicon (report section 3.3), three approaches:
#   1. power law fitted to the words below the kernel (count < xmin)
#   2. power law fitted to words with relative frequency < 1e-5
#   3. segmented regression on the log-log histogram, and how its result
#      depends on the number of histogram breaks
# Report filter variant only. KS bootstrap p-values for approaches 1 and 2 on
# every 10th year, as in stage 4.
#
# Run from the r/ folder: Rscript scripts/06_unlimited.R
for (f in list.files("R", full.names = TRUE)) source(f)

n_sims <- as.integer(Sys.getenv("LANGEVO_KS_SIMS", "50"))
break_grid <- c(10L, 15L, 20L, 25L, 30L, 40L, 50L, 75L, 100L)

kernel <- read_result("kernel_fits.csv") |>
  dplyr::filter(variant == "report")

one_year <- function(g, k) {
  u <- unlimited_year(g$count, g$n_words, k$xmin)
  u$p_value <- NA_real_
  if (k$year %% 10 == 0) {
    u$p_value <- purrr::map_dbl(seq_len(nrow(u)), function(j) {
      if (is.na(u$alpha_minus[j])) {
        return(NA_real_)
      }
      keep <- if (u$method[j] == "below_kernel") {
        g$count < k$xmin
      } else {
        g$count < 1e-5 * k$tokens
      }
      fit <- list(
        xmin = u$xmin[j], alpha = u$alpha_minus[j], ks = u$ks[j],
        n_tail = sum(g$n_words[keep & g$count >= u$xmin[j]])
      )
      pl_bootstrap_p(g$count[keep], g$n_words[keep],
        fit = fit,
        n_sims = n_sims, max_candidates = 100L, max_local = 50L
      )$p
    })
  }
  seg <- purrr::map(break_grid, \(b) segmented_year(g$count, g$n_words, b)) |>
    purrr::list_rbind()
  key <- dplyr::select(k, corpus, lang, year)
  list(unlimited = dplyr::bind_cols(key, u), segmented = dplyr::bind_cols(key, seg))
}

res <- purrr::pmap(hist_files(), function(path, corpus, lang) {
  cached("unlimited", corpus, lang, function() {
    groups <- readRDS(path) |>
      dplyr::filter(variant == "report") |>
      dplyr::group_by(year) |>
      dplyr::group_split()
    out <- mc_map(groups, function(g) {
      set.seed(g$year[1] * 100 + match(lang, languages$lang) + as.integer(corpus))
      k <- dplyr::filter(kernel, .data$corpus == !!corpus, .data$lang == !!lang, year == g$year[1])
      one_year(g, k)
    })
    list(
      unlimited = purrr::map(out, "unlimited") |> purrr::list_rbind(),
      segmented = purrr::map(out, "segmented") |> purrr::list_rbind()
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
  ks_p_values = sprintf("every 10th year, %d simulations, xmin grid of 100 with a zooming local search of 50", n_sims),
  segmented_breaks = break_grid, seed = "100 * year + language index + corpus year"
))
