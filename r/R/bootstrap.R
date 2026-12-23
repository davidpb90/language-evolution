# Size-controlled bootstrap of the kernel exponent (report, "Size effects").
#
# For a year, draw `n_tokens` tokens with replacement, each word chosen with
# probability proportional to its count, then fit the discrete power law to
# the `top_n` most frequent words of the sample only.

#' One bootstrap sample of word counts.
#'
#' Exact multinomial sampling of `n_tokens` draws. Words expected to be drawn
#' fewer than `lump_below` times are pooled into one category: their joint
#' share is sampled exactly, but not how it splits between them. Such a word
#' would need many times its expected count to enter the top of the sample,
#' so the top `keep` counts are exact unless the `keep`-th count is small; in
#' that case the sample is redrawn without pooling.
#'
#' @param counts count of every word in the year (one entry per word)
#' @param n_tokens sample size in tokens
#' @param keep how many of the largest sampled counts are needed
#' @return the largest sampled counts (at most `keep`), decreasing
bootstrap_counts <- function(counts, n_tokens = 1e6, keep = Inf,
                             lump_below = 1) {
  expected <- n_tokens * counts / sum(counts)
  big <- expected >= lump_below
  # sample.int with replace = TRUE and prob uses Walker's alias method
  if (is.finite(keep) && any(!big)) {
    probs <- c(counts[big], sum(counts[!big]))
    draws <- sample.int(length(probs), n_tokens, replace = TRUE, prob = probs)
    tab <- tabulate(draws, nbins = length(probs))[seq_len(sum(big))]
    top <- utils::head(sort(tab[tab > 0], decreasing = TRUE), keep)
    # a pooled word could only matter if the keep-th count were within
    # reach of a Poisson(lump_below) draw
    if (length(top) == keep && top[keep] > stats::qpois(1 - 1e-12, lump_below)) {
      return(top)
    }
  }
  draws <- sample.int(length(counts), n_tokens, replace = TRUE, prob = counts)
  tab <- tabulate(draws, nbins = length(counts))
  utils::head(sort(tab[tab > 0], decreasing = TRUE), keep)
}

#' Fit the power law to the top words of `n_boot` bootstrap samples.
#'
#' @return tibble boot, alpha, xmin, ks
bootstrap_kernel_alpha <- function(counts, n_boot = 100L, n_tokens = 1e6,
                                   top_n = 2000L) {
  purrr::map(seq_len(n_boot), function(b) {
    top <- bootstrap_counts(counts, n_tokens, keep = top_n)
    fit <- fit_powerlaw(top, max_candidates = Inf)
    tibble::tibble(boot = b, alpha = fit$alpha, xmin = fit$xmin, ks = fit$ks)
  }) |>
    purrr::list_rbind()
}
