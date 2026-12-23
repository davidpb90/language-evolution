# Stage 7: compare the re-run with the 2015 report and the 2015 result files.
#
# FinalData/coefPow<Lang>.Rda: a 5 x 208 matrix per language, columns
#   X1800..X2007, rows = alpha_plus, tokens, KS statistic, igraph KS p-value,
#   xmin. The token row equals the code2015 re-run's token total in every
#   year, so these fits used every word (init = 1, not the init = 2 of
#   Main.R line 539).
# FinalData/Boots<Language>.Rda: a 900 x 208 matrix; 100 bootstrap samples
#   stacked in blocks of 9 rows: alpha, KS statistic, KS p-value, xmin,
#   four NA rows, sample size (1e6).
#
# Run from the r/ folder: Rscript scripts/07_compare_2015.R
for (f in list.files("R", full.names = TRUE)) source(f)

final_data <- file.path("..", "FinalData")
rda_names <- c(eng = "Eng", ger = "Ger", rus = "Rus", spa = "Spa", fre = "Fre", ita = "Ita")
boot_names <- c(
  eng = "English", ger = "German", rus = "Rusian", spa = "Spanish",
  fre = "French", ita = "Italian"
)

load_rda <- function(path) {
  e <- new.env()
  nm <- load(path, envir = e)
  get(nm[1], envir = e)
}

coef2015 <- purrr::imap(rda_names, function(suffix, lang) {
  m <- load_rda(file.path(final_data, sprintf("coefPow%s.Rda", suffix)))
  tibble::tibble(
    lang = lang,
    year = as.integer(sub("^X", "", colnames(m))),
    alpha_plus = m[1, ], tokens = m[2, ], ks = m[3, ],
    ks_p_igraph = m[4, ], xmin = m[5, ]
  )
}) |>
  purrr::list_rbind() |>
  dplyr::mutate(alpha_plus = dplyr::if_else(tokens > 0, alpha_plus, NA_real_))
write_result(coef2015, "results_2015_kernel.csv")

boot2015 <- purrr::imap(boot_names, function(name, lang) {
  m <- load_rda(file.path(final_data, sprintf("Boots%s.Rda", name)))
  alpha <- m[seq(1, nrow(m), by = 9), , drop = FALSE]
  tibble::tibble(
    lang = lang,
    year = rep(as.integer(sub("^X", "", colnames(m))), each = nrow(alpha)),
    alpha = as.vector(alpha)
  )
}) |>
  purrr::list_rbind() |>
  dplyr::filter(!is.na(alpha)) |>
  dplyr::summarise(
    median = stats::median(alpha), q25 = stats::quantile(alpha, 0.25),
    q75 = stats::quantile(alpha, 0.75), n = dplyr::n(), .by = c(lang, year)
  )
write_result(boot2015, "results_2015_bootstrap_summary.csv")

# The report's table (Table 1): mean kernel size and r(alpha_plus, .)
report_table <- tibble::tribble(
  ~lang, ~kernel_types, ~r_types, ~r_tokens, ~r_kink,
  "eng", 1958, .850, .745, .767,
  "ger", 2230, .612, .605, .753,
  "rus", 2528, .762, .706, .711,
  "spa", 1695, .490, .377, .537,
  "fre", 2218, .225, .112, .260,
  "ita", 2685, .708, .648, .724
) |>
  dplyr::mutate(source = "2015 report", .before = 1)

kernel <- read_result("kernel_fits.csv")

cor_table <- function(df) {
  df |>
    dplyr::filter(is.finite(alpha_plus)) |>
    dplyr::summarise(
      kernel_types = mean(kernel_types),
      r_types = safe_cor(alpha_plus, types),
      r_tokens = safe_cor(alpha_plus, tokens),
      r_kink = safe_cor(alpha_plus, xmin),
      n_years = dplyr::n(),
      .by = lang
    )
}

rerun <- kernel |>
  dplyr::filter(year <= 2007 | corpus == "2020") |>
  dplyr::group_by(corpus, variant) |>
  dplyr::group_modify(\(d, k) cor_table(d)) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    source = sprintf(
      "%s re-run, %s filter%s", corpus, variant,
      dplyr::if_else(corpus == "2012", ", 1800-2007", ", 1800-2019")
    ),
    .before = 1
  ) |>
  dplyr::select(-corpus, -variant)

# 2015 result files: they hold tokens and xmin but no type counts, so r_types uses the type counts of the code2015 re-run.
types_c15 <- kernel |>
  dplyr::filter(corpus == "2012", variant == "code2015") |>
  dplyr::select(lang, year, types)
from_rda <- coef2015 |>
  dplyr::left_join(types_c15, by = c("lang", "year")) |>
  dplyr::filter(is.finite(alpha_plus)) |>
  dplyr::summarise(
    r_types = safe_cor(alpha_plus, types),
    r_tokens = safe_cor(alpha_plus, tokens),
    r_kink = safe_cor(alpha_plus, xmin),
    n_years = dplyr::n(),
    .by = lang
  ) |>
  dplyr::mutate(source = "2015 result files (FinalData)", .before = 1)

# The report's table is reproduced exactly from the 2015 files once low
# outliers are dropped (found by search; the cut-offs are not in the code):
# German alpha < 1.84 (34 years), Russian outside 1.91-2.20 (20 years with a
# fit), Italian < 1.94 (5 years).
report_cut <- c(eng = -Inf, ger = 1.84, rus = 1.91, spa = -Inf, fre = -Inf, ita = 1.94)
report_cut_hi <- c(eng = Inf, ger = Inf, rus = 2.20, spa = Inf, fre = Inf, ita = Inf)
from_rda_cut <- coef2015 |>
  dplyr::left_join(types_c15, by = c("lang", "year")) |>
  dplyr::filter(is.finite(alpha_plus), alpha_plus >= report_cut[lang], alpha_plus <= report_cut_hi[lang]) |>
  dplyr::summarise(
    r_types = safe_cor(alpha_plus, types),
    r_tokens = safe_cor(alpha_plus, tokens),
    r_kink = safe_cor(alpha_plus, xmin),
    n_years = dplyr::n(),
    .by = lang
  ) |>
  dplyr::mutate(source = "2015 result files, outliers dropped", .before = 1)

correlations <- dplyr::bind_rows(report_table, from_rda, from_rda_cut, rerun) |>
  dplyr::mutate(language = languages$language[match(lang, languages$lang)], .after = source)
write_result(correlations, "correlations.csv")

# Year-by-year comparison of alpha_plus and xmin, 2015 files vs 2012 re-run
compare <- kernel |>
  dplyr::filter(corpus == "2012", year <= 2007) |>
  dplyr::select(lang, variant, year, alpha_plus, xmin, kernel_types) |>
  tidyr::pivot_wider(names_from = variant, values_from = c(alpha_plus, xmin, kernel_types)) |>
  dplyr::left_join(
    dplyr::select(coef2015, lang, year, alpha_plus_2015 = alpha_plus, xmin_2015 = xmin),
    by = c("lang", "year")
  )
write_result(compare, "compare_2015_by_year.csv")

agreement <- compare |>
  dplyr::summarise(
    n_years = sum(is.finite(alpha_plus_2015) & is.finite(alpha_plus_code2015)),
    r_alpha_code2015_vs_2015 = safe_cor(alpha_plus_code2015, alpha_plus_2015),
    mean_abs_diff_code2015 = mean(abs(alpha_plus_code2015 - alpha_plus_2015), na.rm = TRUE),
    share_xmin_equal_code2015 = mean(xmin_code2015 == xmin_2015, na.rm = TRUE),
    r_alpha_report_vs_2015 = safe_cor(alpha_plus_report, alpha_plus_2015),
    mean_abs_diff_report = mean(abs(alpha_plus_report - alpha_plus_2015), na.rm = TRUE),
    .by = lang
  )
write_result(agreement, "compare_2015_agreement.csv")
write_run_info("07_compare_2015", list(
  years_compared = "1800-2007 (the 2015 scripts used columns 2:209 = 1800-2007)"
))

# Token totals: 2015 files vs the code2015 re-run (identical if the stage-1
# filter reproduces ZipfScript.sh)
tokens_check <- read_result("types_tokens.csv") |>
  dplyr::filter(corpus == "2012", variant == "code2015") |>
  dplyr::inner_join(dplyr::select(coef2015, lang, year, tokens_2015 = tokens), by = c("lang", "year")) |>
  dplyr::filter(tokens_2015 > 0) |>
  dplyr::summarise(
    n_years = dplyr::n(),
    n_identical = sum(tokens == tokens_2015),
    max_rel_diff = max(abs(tokens / tokens_2015 - 1)),
    .by = lang
  )
write_result(tokens_check, "compare_2015_tokens.csv")

# Summary per corpus, filter variant and language: the numbers quoted in the
# README. "start" and "end" are means over the first and last 20 years.
edge_mean <- function(year, value, first = TRUE) {
  ok <- is.finite(value)
  if (!any(ok)) {
    return(NA_real_)
  }
  y <- year[ok]
  v <- value[ok]
  sel <- if (first) y < min(y) + 20 else y > max(y) - 20
  mean(v[sel])
}
summarise_kernel <- function(df) {
  df |>
    dplyr::summarise(
      alpha_start = edge_mean(year, alpha_plus, TRUE),
      alpha_end = edge_mean(year, alpha_plus, FALSE),
      alpha_trend_per_century = trend_per_century(year, alpha_plus),
      kink_rel_median = stats::median(kink_rel, na.rm = TRUE),
      kernel_types_mean = mean(kernel_types, na.rm = TRUE),
      kernel_types_median = stats::median(kernel_types, na.rm = TRUE),
      share_start = edge_mean(year, kernel_token_share, TRUE),
      share_end = edge_mean(year, kernel_token_share, FALSE),
      share_trend_per_century = trend_per_century(year, kernel_token_share),
      .by = c(corpus, variant, lang)
    )
}
summary_kernel <- summarise_kernel(kernel)
summary_2015 <- coef2015 |>
  dplyr::mutate(kink_rel = xmin / tokens, kernel_types = NA_real_, kernel_token_share = NA_real_,
                corpus = "2012", variant = "2015 result files") |>
  summarise_kernel()

boot <- read_result("bootstrap_alpha_summary.csv")
if (!is.null(boot)) {
  summary_kernel <- summary_kernel |>
    dplyr::left_join(
      boot |>
        dplyr::summarise(
          boot_median_start = edge_mean(year, median, TRUE),
          boot_median_end = edge_mean(year, median, FALSE),
          boot_trend_per_century = trend_per_century(year, median),
          boot_iqr_median = stats::median(q75 - q25),
          .by = c(corpus, lang)
        ) |>
        dplyr::mutate(variant = "report"),
      by = c("corpus", "variant", "lang")
    )
}
pv <- read_result("kernel_ks_pvalues.csv")
if (!is.null(pv)) {
  summary_kernel <- summary_kernel |>
    dplyr::left_join(
      pv |>
        dplyr::summarise(
          ks_years_tested = dplyr::n(), ks_share_p_ge_0.1 = mean(p_value >= 0.1),
          .by = c(corpus, lang)
        ) |>
        dplyr::mutate(variant = "report"),
      by = c("corpus", "variant", "lang")
    )
}
write_result(dplyr::bind_rows(summary_kernel, summary_2015) |> dplyr::arrange(corpus, variant, lang),
             "summary_kernel.csv")

unl <- read_result("unlimited_powerlaw.csv")
seg <- read_result("unlimited_segmented.csv")
if (!is.null(unl) && !is.null(seg)) {
  summary_unl <- unl |>
    dplyr::summarise(
      alpha_minus_median = stats::median(alpha_minus, na.rm = TRUE),
      alpha_minus_q10 = stats::quantile(alpha_minus, 0.1, na.rm = TRUE),
      alpha_minus_q90 = stats::quantile(alpha_minus, 0.9, na.rm = TRUE),
      share_xmin_at_floor = mean(xmin <= 55, na.rm = TRUE),
      years_tested = sum(!is.na(p_value)),
      share_p_ge_0.1 = mean(p_value[!is.na(p_value)] >= 0.1),
      .by = c(corpus, lang, method)
    )
  summary_seg <- seg |>
    dplyr::summarise(
      spread_alpha_minus = max(alpha_minus, na.rm = TRUE) - min(alpha_minus, na.rm = TRUE),
      spread_alpha_plus = max(alpha_plus, na.rm = TRUE) - min(alpha_plus, na.rm = TRUE),
      alpha_minus_b20 = alpha_minus[breaks == 20],
      alpha_plus_b20 = alpha_plus[breaks == 20],
      n_failed = sum(is.na(alpha_minus)),
      .by = c(corpus, lang, year)
    ) |>
    dplyr::summarise(
      method = "segmented",
      alpha_minus_median = stats::median(alpha_minus_b20, na.rm = TRUE),
      alpha_plus_median = stats::median(alpha_plus_b20, na.rm = TRUE),
      median_spread_alpha_minus_over_breaks = stats::median(spread_alpha_minus[is.finite(spread_alpha_minus)]),
      median_spread_alpha_plus_over_breaks = stats::median(spread_alpha_plus[is.finite(spread_alpha_plus)]),
      share_years_spread_gt_0.1 = mean(spread_alpha_minus > 0.1 | spread_alpha_plus > 0.1, na.rm = TRUE),
      .by = c(corpus, lang)
    )
  write_result(dplyr::bind_rows(summary_unl, summary_seg) |> dplyr::arrange(corpus, lang, method),
               "summary_unlimited.csv")
}
