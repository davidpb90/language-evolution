# Stage 8: figures mirroring the 2015 report, for each corpus, plus a
# comparison of the 2012 re-run, the 2020 re-run and the 2015 values.
# Every figure is written as PNG (2x) and SVG, in a light and a dark variant.
#
# Run from the r/ folder: Rscript scripts/08_figures.R
for (f in list.files("R", full.names = TRUE)) source(f)
library(ggplot2)
read_res <- function(name) suppressWarnings(read_result(name))

kernel <- read_res("kernel_fits.csv") |> with_language()
boot <- read_res("bootstrap_alpha_summary.csv")
unl <- read_res("unlimited_powerlaw.csv")
seg <- read_res("unlimited_segmented.csv")
c2015 <- read_res("results_2015_kernel.csv")
corpus_label <- c(
  `2012` = "Google Books 2012 release (1800-2008)",
  `2020` = "Google Books 2020 release (1800-2019)"
)
caption_rerun <- "2026 re-run of Pardo & Hills (2015). Report filter: letters only, count >= 50 per year."

end_labels <- function(df, x, y) {
  df |>
    dplyr::filter(!is.na({{ y }})) |>
    dplyr::slice_max({{ x }}, n = 1, by = language)
}

for (corpus_id in unique(kernel$corpus)) {
  k <- dplyr::filter(kernel, corpus == corpus_id, variant == "report")
  sub <- corpus_label[[corpus_id]]
  stem <- function(x) sprintf("%s_%s", x, corpus_id)

  # --- Regimes: English, 2000 -------------------------------------------
  h_path <- derived_dir(sprintf("hist_%s_eng.rds", corpus_id))
  if (file.exists(h_path)) {
    h <- readRDS(h_path) |> dplyr::filter(variant == "report", year == 2000)
    fit <- dplyr::filter(k, lang == "eng", year == 2000)
    d <- log_binned_density(h$count, h$n_words, breaks = 60)
    seg20 <- segmented_year(h$count, h$n_words, breaks = 20)
    # fitted kernel power law, scaled to the share of words in the tail
    tail_share <- fit$kernel_types / fit$types
    xs <- exp(seq(log(fit$xmin), log(max(h$count)), length.out = 50))
    line <- tibble::tibble(
      x = xs,
      y = tail_share * xs^(-fit$alpha_plus) / hurwitz_zeta(fit$alpha_plus, fit$xmin)
    )
    save_figure(function(mode) {
      ink <- theme_inks[[mode]]
      col <- lang_colours[[mode]][["English"]]
      ggplot(d, aes(mid, density)) +
        geom_vline(xintercept = fit$xmin, colour = ink$muted, linetype = "dashed", linewidth = 0.5) +
        geom_line(data = line, aes(x, y), colour = ink$text, linewidth = 0.8) +
        geom_point(colour = col, size = 2.4) +
        annotate("text",
          x = fit$xmin, y = min(d$density), hjust = -0.05, vjust = 0,
          label = sprintf(
            "kink: count %s\n(relative frequency %.1e)",
            format(fit$xmin, big.mark = ","), fit$kink_rel
          ),
          colour = ink$muted, size = 3.6
        ) +
        annotate("text",
          x = max(xs), y = max(line$y), hjust = 1, vjust = -1,
          label = sprintf("kernel lexicon\nα+ = %.2f", fit$alpha_plus),
          colour = ink$text, size = 3.8
        ) +
        annotate("text",
          x = min(d$mid), y = min(d$density), hjust = 0, vjust = 0,
          label = sprintf("unlimited lexicon\nsegmented slope %.2f", seg20$alpha_minus),
          colour = ink$text, size = 3.8
        ) +
        scale_x_log10(labels = scales::label_log()) +
        scale_y_log10(labels = scales::label_log()) +
        labs(
          title = "Two regimes in English word frequencies, 2000",
          subtitle = sub, x = "Word count in the year (f)",
          y = "Share of words per unit count, P(f)", caption = caption_rerun
        ) +
        theme_lang(mode)
    }, stem("regimes_eng_2000"))
  }

  # --- Types and tokens (log scale, all languages) ------------------------
  for (what in c("types", "tokens")) {
    save_figure(function(mode) {
      ggplot(k, aes(year, .data[[what]], colour = language)) +
        geom_line(linewidth = 0.7) +
        geom_text(
          data = end_labels(k, year, .data[[what]]), aes(label = language),
          hjust = -0.1, size = 3.8, show.legend = FALSE, colour = theme_inks[[mode]]$text
        ) +
        geom_point(data = end_labels(k, year, .data[[what]]), size = 2) +
        scale_y_log10(labels = scales::label_log()) +
        scale_x_continuous(expand = expansion(mult = c(0.02, 0.16))) +
        scale_lang(mode) +
        labs(
          title = sprintf("Number of %s per year", what), subtitle = sub,
          x = NULL, y = sprintf("%s (log scale)", tools::toTitleCase(what)),
          caption = caption_rerun
        ) +
        theme_lang(mode)
    }, stem(what))
  }

  facet_line <- function(df, y, title, ylab, log_y = FALSE, trend = FALSE, ylim = NULL) {
    function(mode) {
      p <- ggplot(df, aes(year, .data[[y]], colour = language)) +
        geom_line(linewidth = 0.55) +
        facet_wrap(~language, ncol = 2, scales = "free_y") +
        scale_lang(mode) +
        labs(title = title, subtitle = sub, x = NULL, y = ylab, caption = caption_rerun) +
        theme_lang(mode, base_size = 14)
      if (trend) {
        p <- p + geom_smooth(
          method = "lm", formula = y ~ x, se = FALSE,
          colour = theme_inks[[mode]]$text, linewidth = 0.5, linetype = "dashed"
        )
      }
      if (log_y) p <- p + scale_y_log10(labels = scales::label_log())
      if (!is.null(ylim)) p <- p + coord_cartesian(ylim = ylim)
      p
    }
  }
  save_figure(
    facet_line(
      k, "alpha_plus", "Kernel exponent α+ over time",
      "α+ (power-law fit, xmin by KS)"
    ),
    stem("alpha_plus"),
    height = 7
  )
  save_figure(
    facet_line(k, "kink_rel", "The kink: where the kernel power law starts",
      "xmin / tokens (relative frequency, log)",
      log_y = TRUE
    ),
    stem("kink"),
    height = 7
  )
  save_figure(
    facet_line(k, "kernel_types", "Kernel lexicon size",
      "Words with count >= xmin",
      log_y = TRUE
    ),
    stem("kernel_types"),
    height = 7
  )
  save_figure(
    facet_line(k, "kernel_token_share", "Share of tokens in the kernel lexicon",
      "Kernel tokens / all tokens",
      trend = TRUE
    ),
    stem("kernel_token_share"),
    height = 7
  )

  # --- Bootstrap: box plot per year ---------------------------------------
  if (!is.null(boot) && any(boot$corpus == corpus_id)) {
    b <- dplyr::filter(boot, corpus == corpus_id) |> with_language()
    save_figure(function(mode) {
      ggplot(b, aes(year, colour = language)) +
        geom_linerange(aes(ymin = lower, ymax = upper), linewidth = 0.25, alpha = 0.6) +
        geom_linerange(aes(ymin = q25, ymax = q75), linewidth = 0.9) +
        geom_point(aes(y = median), size = 0.35, colour = theme_inks[[mode]]$text) +
        facet_wrap(~language, ncol = 2, scales = "free_y") +
        scale_lang(mode) +
        labs(
          title = "α+ under a size-controlled bootstrap",
          subtitle = paste0(sub, "\n100 samples of 1,000,000 tokens per year; fit on the top 2000 words"),
          x = NULL, y = "α+ (box: quartiles, line: whiskers, dot: median)",
          caption = caption_rerun
        ) +
        theme_lang(mode, base_size = 14)
    }, stem("bootstrap_alpha"), height = 7.5, svg = FALSE)
  }

  # --- Unlimited lexicon: the two power-law attempts ------------------------
  if (!is.null(unl) && any(unl$corpus == corpus_id)) {
    u <- dplyr::filter(unl, corpus == corpus_id) |>
      with_language() |>
      dplyr::mutate(
        method = dplyr::recode(method,
          below_kernel = "Words below the kernel",
          `rel_freq_1e-5` = "Relative frequency < 1e-5"
        ),
        tested = dplyr::case_when(
          is.na(p_value) ~ "not tested",
          p_value >= 0.1 ~ "p >= 0.1 (plausible)",
          TRUE ~ "p < 0.1 (rejected)"
        )
      )
    save_figure(function(mode) {
      ink <- theme_inks[[mode]]
      ggplot(u, aes(year, alpha_minus, colour = language)) +
        geom_point(size = 0.6, alpha = 0.7) +
        geom_point(
          data = dplyr::filter(u, tested != "not tested"),
          aes(shape = tested), size = 2.4, colour = ink$text
        ) +
        facet_grid(language ~ method, scales = "free_y") +
        scale_shape_manual(values = c(`p >= 0.1 (plausible)` = 16, `p < 0.1 (rejected)` = 4), name = NULL) +
        scale_lang(mode) +
        coord_cartesian(ylim = c(1, 4)) +
        labs(
          title = "Attempts at the unlimited-lexicon exponent α−",
          subtitle = paste0(sub, "\nKS bootstrap p-values (20 simulations) on every 20th year"),
          x = NULL, y = "α− (clipped to 1-4)", caption = caption_rerun
        ) +
        theme_lang(mode, base_size = 12)
    }, stem("alpha_minus"), height = 9, svg = FALSE)
  }

  # --- Segmented regression and the number of breaks -----------------------
  if (!is.null(seg) && any(seg$corpus == corpus_id)) {
    s <- dplyr::filter(seg, corpus == corpus_id) |> with_language()
    s_sum <- s |>
      tidyr::pivot_longer(c(alpha_minus, alpha_plus), names_to = "slope", values_to = "value") |>
      dplyr::summarise(
        median = stats::median(value, na.rm = TRUE),
        q25 = stats::quantile(value, 0.25, na.rm = TRUE),
        q75 = stats::quantile(value, 0.75, na.rm = TRUE),
        .by = c(language, breaks, slope)
      ) |>
      dplyr::mutate(slope = dplyr::recode(slope,
        alpha_minus = "α− (below the break)",
        alpha_plus = "α+ (above the break)"
      ))
    save_figure(function(mode) {
      ggplot(s_sum, aes(breaks, median, colour = language)) +
        geom_ribbon(aes(ymin = q25, ymax = q75, fill = language), alpha = 0.2, colour = NA) +
        geom_line(linewidth = 0.7) +
        geom_point(size = 1.6) +
        facet_grid(slope ~ language, scales = "free_y") +
        scale_lang(mode) +
        scale_lang(mode, "fill") +
        scale_x_log10(breaks = c(10, 20, 50, 100)) +
        labs(
          title = "Segmented regression depends on the number of histogram breaks",
          subtitle = paste0(sub, "\nMedian over years (band: quartiles)"),
          x = "Number of log-spaced histogram bins", y = "Fitted exponent",
          caption = caption_rerun
        ) +
        theme_lang(mode, base_size = 11)
    }, stem("segmented_breaks"), width = 9, height = 5.5)
  }
}

# --- Comparison: 2015 files vs 2012 re-run vs 2020 re-run ---------------------
cmp <- dplyr::bind_rows(
  kernel |> dplyr::filter(corpus == "2012", variant == "report") |>
    dplyr::transmute(lang, year, alpha_plus, source = "2012 re-run, report filter"),
  kernel |> dplyr::filter(corpus == "2012", variant == "code2015") |>
    dplyr::transmute(lang, year, alpha_plus, source = "2012 re-run, 2015-script filter"),
  kernel |> dplyr::filter(corpus == "2020", variant == "report") |>
    dplyr::transmute(lang, year, alpha_plus, source = "2020 re-run, report filter"),
  c2015 |> dplyr::transmute(lang, year, alpha_plus, source = "2015 result files")
) |>
  with_language() |>
  dplyr::mutate(source = factor(source, levels = c(
    "2015 result files", "2012 re-run, 2015-script filter",
    "2012 re-run, report filter", "2020 re-run, report filter"
  )))
save_figure(function(mode) {
  ink <- theme_inks[[mode]]
  ggplot(cmp, aes(year, alpha_plus)) +
    geom_line(
      data = dplyr::filter(cmp, source == "2015 result files"),
      aes(linetype = source), colour = ink$neutral, linewidth = 0.9
    ) +
    geom_line(
      data = dplyr::filter(cmp, source != "2015 result files"),
      aes(colour = language, linetype = source), linewidth = 0.5
    ) +
    facet_wrap(~language, ncol = 2, scales = "free_y") +
    scale_lang(mode) +
    scale_linetype_manual(
      values = c(
        `2015 result files` = "solid",
        `2012 re-run, 2015-script filter` = "dotted",
        `2012 re-run, report filter` = "solid",
        `2020 re-run, report filter` = "dashed"
      ),
      name = NULL, drop = FALSE
    ) +
    guides(linetype = guide_legend(ncol = 2, override.aes = list(colour = c(ink$neutral, ink$text, ink$text, ink$text)))) +
    labs(
      title = "α+ in 2015 and in the 2026 re-runs",
      subtitle = "Grey: values stored in FinalData/coefPow*.Rda (2015)",
      x = NULL, y = "α+", caption = "Re-runs use the same method; the filters differ as described in r/README.md."
    ) +
    theme_lang(mode, base_size = 13)
}, "compare_alpha_plus", height = 8)

write_run_info("08_figures", list(formats = c("png (140 dpi, 2x for a ~490 px column)", "svg"), variants = c("light", "dark")))
