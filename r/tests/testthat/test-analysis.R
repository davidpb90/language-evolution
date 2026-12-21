test_that("kernel size and token share follow from xmin", {
  set.seed(20)
  x <- c(rpldis_exact(5000, alpha = 2.0, xmin = 500), sample(50:499, 2e4, TRUE))
  h <- as_value_hist(x)
  k <- kernel_year(h$x, h$n)
  expect_equal(k$types, 25000)
  expect_equal(k$tokens, sum(x))
  expect_equal(k$kernel_types, sum(x >= k$xmin))
  expect_equal(k$kernel_token_share, sum(x[x >= k$xmin]) / sum(x))
  expect_equal(k$kink_rel, k$xmin / sum(x))
})

test_that("segmented regression finds both slopes of a broken power law", {
  set.seed(21)
  # density ~ x^-1.5 below 1000 and x^-2.2 above (continuous by construction)
  lo <- floor(50 * (1 - runif(4e5) * (1 - (1000 / 50)^-0.5))^(-1 / 0.5))
  hi <- floor(1000 * runif(6e4)^(-1 / 1.2))
  h <- as_value_hist(c(lo, hi))
  s <- segmented_year(h$x, h$n, breaks = 30)
  expect_equal(s$alpha_minus, 1.5, tolerance = 0.1)
  expect_equal(s$alpha_plus, 2.2, tolerance = 0.1)
  expect_true(s$kink > 500 && s$kink < 2000)
})

test_that("log-binned density integrates to one", {
  d <- log_binned_density(c(50, 60, 500, 5000), c(10, 5, 2, 1), breaks = 10)
  expect_equal(sum(d$density * (d$hi - d$lo)), 1)
})

test_that("the kernel search ignores a power-law body below the floor", {
  set.seed(22)
  # a large shallow power-law body (alpha 1.5) up to 1000, a steep kernel above
  body <- floor(50 * (1 - runif(3e5) * (1 - (1000 / 50)^-0.5))^(-1 / 0.5))
  kernel <- rpldis_exact(3000, alpha = 2.1, xmin = 1000)
  h <- as_value_hist(c(body, kernel))
  tokens <- sum(h$x * h$n)
  k <- kernel_year(h$x, h$n, kernel_floor = 500 / tokens)
  expect_gte(k$xmin, 500)
  expect_equal(k$alpha_plus, 2.1, tolerance = 0.05)
  expect_gte(k$xmin, k$xmin_free)
})
