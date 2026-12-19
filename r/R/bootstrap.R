# Size-controlled bootstrap of the kernel exponent (report, "Size effects").
#
# For a year, draw `n_tokens` tokens with replacement, each word chosen with
# probability proportional to its count, then fit the discrete power law to
# the `top_n` most frequent words of the sample only.

#' One bootstrap sample of word counts.
#'
#' @param counts count of every word in the year (one entry per word)
#' @param n_tokens sample size in tokens
#' @return the sampled count of every word that was drawn at least once,
#'   sorted in decreasing order
bootstrap_counts <- function(counts, n_tokens = 1e6) {
  # sample.int with replace = TRUE and prob uses Walker's alias method,
  # O(length(counts) + n_tokens)
  draws <- sample.int(length(counts), n_tokens, replace = TRUE, prob = counts)
  tab <- tabulate(draws, nbins = length(counts))
  sort(tab[tab > 0], decreasing = TRUE)
}

#' Fit the power law to the top words of `n_boot` bootstrap samples.
#'
#' @return tibble boot, alpha, xmin, ks
bootstrap_kernel_alpha <- function(counts, n_boot = 100L, n_tokens = 1e6,
                                   top_n = 2000L) {
  purrr::map(seq_len(n_boot), function(b) {
    top <- utils::head(bootstrap_counts(counts, n_tokens), top_n)
    fit <- fit_powerlaw(top, max_candidates = Inf)
    tibble::tibble(boot = b, alpha = fit$alpha, xmin = fit$xmin, ks = fit$ks)
  }) |>
    purrr::list_rbind()
}
