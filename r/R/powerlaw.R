# Discrete power-law fitting after Clauset, Shalizi & Newman (2009), working
# directly on a weighted histogram (value -> number of words with that value).
#
# A year of Google Books 1-grams has up to ~10^6 word types but only ~10^4
# distinct count values, so every quantity below is computed on the distinct
# values with their multiplicities. Results agree with poweRlaw::displ on the
# expanded data (see tests/testthat/test-powerlaw.R).

#' Hurwitz zeta function zeta(s, a) = sum_{k >= 0} (a + k)^(-s), for s > 1.
#'
#' Euler-Maclaurin summation: `m` explicit terms, then the integral tail and
#' three Bernoulli corrections. Vectorised over `a`. Relative error is below
#' 1e-10 for a >= 1 and 1 < s <= 10.
hurwitz_zeta <- function(s, a, m = 10L) {
  stopifnot(s > 1, all(a > 0))
  k <- seq_len(m) - 1L
  head <- rowSums(outer(a, k, `+`)^(-s))
  b <- a + m
  tail <- b^(1 - s) / (s - 1) + b^(-s) / 2 +
    s * b^(-s - 1) / 12 -
    s * (s + 1) * (s + 2) * b^(-s - 3) / 720 +
    s * (s + 1) * (s + 2) * (s + 3) * (s + 4) * b^(-s - 5) / 30240
  head + tail
}

#' Collapse a vector of values (or values with weights) to a sorted histogram.
as_value_hist <- function(x, n = NULL) {
  if (is.null(n)) n <- rep(1, length(x))
  tibble::tibble(x = x, n = n) |>
    dplyr::filter(n > 0) |>
    dplyr::summarise(n = sum(n), .by = x) |>
    dplyr::arrange(x)
}

#' Maximum-likelihood exponent of a discrete power law for x >= xmin.
#'
#' @param s_log sum of n * log(x) over the tail
#' @param n_tail number of observations in the tail
#' @return list(alpha, loglik)
pl_mle_alpha <- function(s_log, n_tail, xmin, interval = c(1.0001, 8)) {
  negll <- function(a) a * s_log + n_tail * log(hurwitz_zeta(a, xmin))
  opt <- stats::optimize(negll, interval = interval, tol = 1e-7)
  list(alpha = opt$minimum, loglik = -opt$objective)
}

#' KS distance between the tail's empirical CDF and the fitted discrete
#' power law, evaluated at every distinct value of the tail (as poweRlaw does).
pl_ks_distance <- function(x, n, alpha, xmin) {
  keep <- x >= xmin
  x <- x[keep]
  n <- n[keep]
  emp_cdf <- cumsum(n) / sum(n)
  fit_cdf <- 1 - hurwitz_zeta(alpha, x + 1) / hurwitz_zeta(alpha, xmin)
  max(abs(emp_cdf - fit_cdf))
}

#' Candidate xmin values: every distinct value if there are few, otherwise a
#' log-spaced grid of distinct values (refined locally by fit_powerlaw).
xmin_candidates <- function(xs, max_candidates) {
  if (length(xs) <= max_candidates) {
    return(xs)
  }
  idx <- unique(round(exp(seq(0, log(length(xs)), length.out = max_candidates))))
  idx <- idx[idx >= 1 & idx <= length(xs)]
  xs[idx]
}

#' Fit a discrete power law with xmin chosen by minimising the KS distance.
#'
#' @param x distinct values (positive integers)
#' @param n multiplicity of each value (default 1)
#' @param min_tail smallest number of distinct values allowed in the tail
#' @param max_candidates grid size before local refinement (Inf = exhaustive)
#' @param n_refine number of best grid points whose neighbourhoods are
#'   searched again
#' @param max_local largest neighbourhood searched exhaustively; wider ones
#'   are searched with a zooming sub-grid of this many points (Inf =
#'   exhaustive, the default)
#' @param xmin fix xmin instead of searching for it
#' @param xmin_floor only search xmin among values >= xmin_floor
#' @return one-row tibble: xmin, alpha, ks, n_tail, n_total, loglik
fit_powerlaw <- function(x, n = NULL, min_tail = 10L, max_candidates = 300L,
                         n_refine = 5L, max_local = Inf, xmin = NULL,
                         xmin_floor = 1) {
  h <- as_value_hist(x, n)
  stopifnot(all(h$x >= 1), all(h$x == round(h$x)))
  # suffix sums over the distinct values, so each candidate costs O(1) for alpha
  suffix <- function(v) rev(cumsum(rev(v)))
  s_n <- suffix(h$n)
  s_log <- suffix(h$n * log(h$x))

  fit_at <- function(i) {
    a <- pl_mle_alpha(s_log[i], s_n[i], h$x[i])
    d <- pl_ks_distance(h$x, h$n, a$alpha, h$x[i])
    c(i = i, alpha = a$alpha, ks = d, loglik = a$loglik)
  }

  if (!is.null(xmin)) {
    i_best <- which(h$x >= xmin)[1]
    res <- fit_at(i_best)
  } else {
    last <- max(1L, nrow(h) - min_tail + 1L)
    first <- min(last, which(h$x >= xmin_floor)[1], na.rm = TRUE)
    xs_idx <- seq(first, last)
    grid <- xmin_candidates(xs_idx, max_candidates)
    fits <- vapply(grid, fit_at, numeric(4))
    best <- which.min(fits["ks", ])
    if (length(grid) < length(xs_idx)) {
      # refine around the `n_refine` best grid points: every value between
      # their grid neighbours, or, when that is more than `max_local` values,
      # a zooming sub-grid of `max_local` points
      top <- order(fits["ks", ])[seq_len(min(n_refine, length(grid)))]
      for (b in top) {
        lo <- grid[max(1, b - 1)]
        hi <- grid[min(length(grid), b + 1)]
        repeat {
          cand <- if (hi - lo + 1 <= max_local) {
            seq(lo, hi)
          } else {
            unique(round(seq(lo, hi, length.out = max_local)))
          }
          new <- setdiff(cand, fits["i", ])
          if (length(new) > 0) fits <- cbind(fits, vapply(new, fit_at, numeric(4)))
          if (hi - lo + 1 <= max_local) break
          ks_c <- fits["ks", match(cand, fits["i", ])]
          j <- which.min(ks_c)
          lo <- cand[max(1, j - 1)]
          hi <- cand[min(length(cand), j + 1)]
        }
      }
      best <- which.min(fits["ks", ])
    }
    res <- fits[, best]
  }
  i <- res[["i"]]
  tibble::tibble(
    xmin = h$x[i],
    alpha = res[["alpha"]],
    ks = res[["ks"]],
    n_tail = s_n[i],
    n_total = sum(h$n),
    loglik = res[["loglik"]]
  )
}

#' Draw from a discrete power law (x >= xmin) by inverting its CDF exactly:
#' x is the largest integer with P(X >= x) >= 1 - u, found by bisection.
rpldis_exact <- function(k, alpha, xmin) {
  if (k == 0) {
    return(numeric(0))
  }
  target <- 1 - stats::runif(k)
  z0 <- hurwitz_zeta(alpha, xmin)
  surv <- function(x) hurwitz_zeta(alpha, x) / z0 # P(X >= x)
  # continuous approximation as the starting bracket (Clauset et al. eq. D.6)
  approx <- (xmin - 0.5) * target^(-1 / (alpha - 1)) + 0.5
  lo <- rep(xmin, k) # surv(lo) >= target always
  # cap the bracket so that alpha close to 1 cannot make it infinite
  x_cap <- 1e15
  hi <- pmin(x_cap, pmax(xmin + 1, ceiling(2 * approx + 10)))
  while (any(bad <- surv(hi) >= target & hi < x_cap)) hi[bad] <- pmin(x_cap, hi[bad] * 2)
  while (any(open <- hi - lo > 1)) {
    mid <- floor((lo[open] + hi[open]) / 2)
    ok <- surv(mid) >= target[open]
    lo[open][ok] <- mid[ok]
    hi[open][!ok] <- mid[!ok]
  }
  lo
}

#' Semi-parametric KS bootstrap p-value (Clauset et al. 2009, section 4.1).
#'
#' Each synthetic data set has the same size as the data: with probability
#' n_tail / n_total a value comes from the fitted power law, otherwise it is
#' resampled from the observed values below xmin. The full fit, including the
#' xmin search, is repeated on each synthetic set.
#'
#' @return list(p = fraction of synthetic KS >= observed KS, ks_sim)
pl_bootstrap_p <- function(x, n = NULL, fit, n_sims = 50L, ...) {
  h <- as_value_hist(x, n)
  body <- h[h$x < fit$xmin, ]
  n_total <- sum(h$n)
  ks_sim <- vapply(seq_len(n_sims), function(s) {
    n_tail <- stats::rbinom(1, n_total, fit$n_tail / n_total)
    tail_x <- rpldis_exact(n_tail, fit$alpha, fit$xmin)
    body_x <- if (nrow(body) > 0) {
      body$x[sample.int(nrow(body), n_total - n_tail, replace = TRUE, prob = body$n)]
    } else {
      numeric(0)
    }
    sim <- as_value_hist(c(tail_x, body_x))
    fit_powerlaw(sim$x, sim$n, ...)$ks
  }, numeric(1))
  list(p = mean(ks_sim >= fit$ks), ks_sim = ks_sim)
}
