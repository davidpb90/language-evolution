test_that("Hurwitz zeta matches direct summation and the Riemann zeta", {
  expect_equal(hurwitz_zeta(2, 1), pi^2 / 6, tolerance = 1e-10)
  direct <- sum((50 + 0:2e6)^-2.5) + (50 + 2e6 + 1)^-1.5 / 1.5
  expect_equal(hurwitz_zeta(2.5, 50), direct, tolerance = 1e-9)
  expect_equal(hurwitz_zeta(1.7, c(1, 3)), hurwitz_zeta(1.7, 1) - c(0, 1 + 2^-1.7),
    tolerance = 1e-10
  )
})

test_that("the exact sampler follows the discrete power law", {
  set.seed(1)
  x <- rpldis_exact(2e5, alpha = 2.2, xmin = 5)
  expect_true(all(x >= 5))
  # P(X = 5) = 5^-2.2 / zeta(2.2, 5)
  expect_equal(mean(x == 5), 5^-2.2 / hurwitz_zeta(2.2, 5), tolerance = 0.02)
  expect_equal(mean(x >= 50), hurwitz_zeta(2.2, 50) / hurwitz_zeta(2.2, 5),
    tolerance = 0.05
  )
})

test_that("MLE with known xmin recovers the exponent", {
  set.seed(2)
  x <- rpldis_exact(5e4, alpha = 2.1, xmin = 50)
  fit <- fit_powerlaw(x, xmin = 50)
  expect_equal(fit$alpha, 2.1, tolerance = 0.01)
  # standard error (alpha - 1) / sqrt(n) is about 0.005
  expect_lt(abs(fit$alpha - 2.1), 4 * 1.1 / sqrt(5e4))
})

test_that("xmin search stays out of a non-power-law body", {
  set.seed(3)
  tail <- rpldis_exact(2e4, alpha = 2.0, xmin = 200)
  body <- sample(50:199, 3e4, replace = TRUE) # flat body below the kink
  fit <- fit_powerlaw(c(tail, body))
  # any xmin inside the tail is a valid power law; KS picks one of them
  expect_gte(fit$xmin, 200)
  expect_equal(fit$alpha, 2.0, tolerance = 0.03)
})

test_that("weighted histogram input equals expanded input", {
  set.seed(4)
  x <- rpldis_exact(5000, alpha = 2.3, xmin = 3)
  h <- as_value_hist(x)
  expect_equal(fit_powerlaw(h$x, h$n), fit_powerlaw(x))
})

test_that("grid search with local refinement agrees with exhaustive search", {
  set.seed(5)
  x <- c(rpldis_exact(3e4, alpha = 2.05, xmin = 120), sample(50:119, 4e4, TRUE))
  grid <- fit_powerlaw(x, max_candidates = 60)
  full <- fit_powerlaw(x, max_candidates = Inf)
  expect_equal(grid$xmin, full$xmin)
  expect_equal(grid$alpha, full$alpha)
})

test_that("fits agree with poweRlaw::displ", {
  skip_if_not_installed("poweRlaw")
  set.seed(6)
  x <- c(rpldis_exact(3000, alpha = 2.2, xmin = 20), sample(1:19, 2000, TRUE))
  m <- poweRlaw::displ$new(x)
  est <- poweRlaw::estimate_xmin(m)
  ours <- fit_powerlaw(x, max_candidates = Inf)
  expect_equal(ours$xmin, est$xmin)
  expect_equal(ours$alpha, est$pars, tolerance = 1e-3)
  expect_equal(ours$ks, est$gof, tolerance = 1e-3)
  m$setXmin(est)
  expect_equal(ours$loglik, poweRlaw::dist_ll(m), tolerance = 1e-6)
})

test_that("bootstrap p-value is high for a true power law, low otherwise", {
  set.seed(7)
  x <- rpldis_exact(2000, alpha = 2.5, xmin = 10)
  fit <- fit_powerlaw(x, max_candidates = Inf)
  expect_gt(pl_bootstrap_p(x, fit = fit, n_sims = 40, max_candidates = 40)$p, 0.1)
  y <- round(exp(rnorm(4000, 3, 1))) + 1 # log-normal, not a power law
  fy <- fit_powerlaw(y, max_candidates = Inf)
  expect_lt(pl_bootstrap_p(y, fit = fy, n_sims = 40, max_candidates = 40)$p, 0.1)
})

test_that("bootstrap p-value works when the body has a single value", {
  set.seed(8)
  x <- c(rep(50, 30), rpldis_exact(500, alpha = 2.2, xmin = 51))
  fit <- fit_powerlaw(x, xmin = 51)
  expect_no_error(pl_bootstrap_p(x, fit = fit, n_sims = 3, max_candidates = 20))
})

test_that("zooming local search agrees with the exhaustive local search", {
  set.seed(9)
  x <- c(rpldis_exact(2e4, alpha = 2.1, xmin = 300), sample(50:299, 3e4, TRUE))
  zoom <- fit_powerlaw(x, max_candidates = 30, max_local = 20)
  full <- fit_powerlaw(x, max_candidates = 30)
  expect_equal(zoom$alpha, full$alpha, tolerance = 0.01)
  expect_equal(zoom$ks, full$ks, tolerance = 0.1)
})

test_that("the sampler terminates for an exponent close to 1", {
  set.seed(13)
  x <- rpldis_exact(100, alpha = 1.0001, xmin = 50)
  expect_true(all(is.finite(x)) && all(x >= 50))
})
