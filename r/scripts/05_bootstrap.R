# Stage 5: size-controlled bootstrap (report, "Size effects"): for each year,
# 100 samples of 1,000,000 tokens drawn with replacement in proportion to the
# word counts; the power law is fitted to the 2000 most frequent words of each
# sample. Every draw is kept outside the repository; results/ gets the
# per-year box-plot statistics.
#
# Run from the r/ folder: Rscript scripts/05_bootstrap.R
for (f in list.files("R", full.names = TRUE)) source(f)

n_boot <- as.integer(Sys.getenv("LANGEVO_BOOT", "100"))
n_tokens <- 1e6
top_n <- 2000L

draws <- purrr::pmap(hist_files(), function(path, corpus, lang) {
  cached("bootstrap", corpus, lang, function() {
    groups <- readRDS(path) |>
      dplyr::filter(variant == "report") |>
      dplyr::group_by(year) |>
      dplyr::group_split()
    mc_map(groups, function(g) {
      set.seed(g$year[1] * 100 + match(lang, languages$lang) + as.integer(corpus))
      counts <- rep(g$count, g$n_words)
      bootstrap_kernel_alpha(counts, n_boot, n_tokens, top_n) |>
        dplyr::mutate(corpus = corpus, lang = lang, year = g$year[1], .before = 1)
    }) |>
      purrr::list_rbind()
  })
}) |>
  purrr::list_rbind()

summary <- draws |>
  dplyr::summarise(
    n = dplyr::n(),
    mean = mean(alpha), sd = stats::sd(alpha),
    min = min(alpha), q25 = stats::quantile(alpha, 0.25),
    median = stats::median(alpha), q75 = stats::quantile(alpha, 0.75),
    max = max(alpha),
    # whiskers as in a Tukey box plot
    lower = min(alpha[alpha >= q25 - 1.5 * (q75 - q25)]),
    upper = max(alpha[alpha <= q75 + 1.5 * (q75 - q25)]),
    xmin_median = stats::median(xmin),
    .by = c(corpus, lang, year)
  )
write_result(summary, "bootstrap_alpha_summary.csv")
write_run_info("05_bootstrap", list(
  n_boot = n_boot, n_tokens = n_tokens, top_n = top_n,
  fit = "discrete power-law MLE with exhaustive xmin search on the top words",
  seed = "100 * year + language index + corpus year"
))
