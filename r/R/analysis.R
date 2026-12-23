# Per-year measures: kernel fit, kernel size, unlimited-lexicon attempts.

#' Kernel lexicon of one year from its count histogram.
#'
#' The power-law fit with xmin selection gives alpha_plus and the kink (xmin,
#' in tokens). The kernel lexicon is every word with count >= xmin.
#'
#' Two searches are run. The free search considers every count as xmin, as
#' Clauset et al. describe. With hundreds of thousands of rare words the
#' unlimited lexicon is itself close to a power law (alpha about 1.6), and its
#' KS distance can be smaller than the kernel's, so the free search sometimes
#' lands at the bottom of the data and misses the kink. The kernel search
#' therefore only considers xmin >= `kernel_floor` x tokens (relative
#' frequency 1e-6, a decade below the kink the report found); the free
#' result is kept in the `*_free` columns.
#'
#' @param count,n_words the year's histogram
#' @return one-row tibble
kernel_year <- function(count, n_words, max_candidates = 300L,
                        kernel_floor = 1e-6) {
  tokens <- sum(count * n_words)
  free <- fit_powerlaw(count, n_words, max_candidates = max_candidates)
  fit <- if (free$xmin >= kernel_floor * tokens) {
    free
  } else {
    fit_powerlaw(count, n_words,
      max_candidates = max_candidates,
      xmin_floor = kernel_floor * tokens
    )
  }
  in_kernel <- count >= fit$xmin
  tibble::tibble(
    types = sum(n_words),
    tokens = tokens,
    alpha_plus = fit$alpha,
    xmin = fit$xmin,
    kink_rel = fit$xmin / tokens,
    ks = fit$ks,
    kernel_types = sum(n_words[in_kernel]),
    kernel_token_share = sum((count * n_words)[in_kernel]) / tokens,
    alpha_free = free$alpha,
    xmin_free = free$xmin,
    ks_free = free$ks
  )
}

#' Log-binned density of a count histogram.
#'
#' `breaks` equal-width bins on log(count) between the smallest and largest
#' count. Density = words in the bin / bin width (in counts) / all words;
#' empty bins are dropped. This is the "log-log histogram" of the report.
log_binned_density <- function(count, n_words, breaks = 20L) {
  edges <- seq(log(min(count)), log(max(count)), length.out = breaks + 1)
  bin <- cut(log(count), edges, include.lowest = TRUE, labels = FALSE)
  tibble::tibble(bin = bin, n = n_words) |>
    dplyr::summarise(n = sum(.data$n), .by = "bin") |>
    dplyr::mutate(
      lo = exp(edges[.data$bin]),
      hi = exp(edges[.data$bin + 1]),
      mid = sqrt(.data$lo * .data$hi),
      density = .data$n / (.data$hi - .data$lo) / sum(n_words)
    ) |>
    dplyr::filter(.data$n > 0) |>
    dplyr::arrange(.data$mid)
}

#' Segmented (broken-stick) regression of log density on log count
#' (Muggeo 2003, R package segmented), one breakpoint.
#'
#' @return one-row tibble: alpha_minus (slope below the break, sign flipped),
#'   alpha_plus (above), kink (count at the break); NA when it fails
segmented_year <- function(count, n_words, breaks = 20L) {
  d <- log_binned_density(count, n_words, breaks)
  na <- tibble::tibble(
    breaks = breaks, alpha_minus = NA_real_, alpha_plus = NA_real_,
    kink = NA_real_
  )
  if (nrow(d) < 5) {
    return(na)
  }
  df <- tibble::tibble(x = log(d$mid), y = log(d$density))
  lin <- stats::lm(y ~ x, data = df)
  seg <- tryCatch(
    suppressWarnings(segmented::segmented(lin, seg.Z = ~x, npsi = 1)),
    error = function(e) NULL
  )
  if (is.null(seg) || is.null(seg$psi)) {
    return(na)
  }
  slopes <- segmented::slope(seg)$x[, "Est."]
  tibble::tibble(
    breaks = breaks,
    alpha_minus = -slopes[[1]],
    alpha_plus = -slopes[[2]],
    kink = exp(seg$psi[1, "Est."])
  )
}

#' The two power-law attempts at the unlimited lexicon (report section 3.3):
#' (1) words below the kernel (count < xmin), (2) words with relative
#' frequency below 1e-5. Each gets its own xmin search.
unlimited_year <- function(count, n_words, kernel_xmin, rel_cut = 1e-5,
                           max_candidates = 300L) {
  tokens <- sum(count * n_words)
  one <- function(keep, method) {
    if (sum(keep) < 10) {
      return(tibble::tibble(
        method = method, alpha_minus = NA_real_, xmin = NA_real_,
        ks = NA_real_, n_types = sum(n_words[keep])
      ))
    }
    f <- fit_powerlaw(count[keep], n_words[keep], max_candidates = max_candidates)
    tibble::tibble(
      method = method, alpha_minus = f$alpha, xmin = f$xmin, ks = f$ks,
      n_types = sum(n_words[keep])
    )
  }
  dplyr::bind_rows(
    one(count < kernel_xmin, "below_kernel"),
    one(count < rel_cut * tokens, "rel_freq_1e-5")
  )
}

#' Linear trend per year (slope of an OLS fit), used for summaries.
trend_per_century <- function(year, value) {
  ok <- is.finite(value)
  if (sum(ok) < 3) {
    return(NA_real_)
  }
  unname(stats::coef(stats::lm(value[ok] ~ year[ok]))[2]) * 100
}
