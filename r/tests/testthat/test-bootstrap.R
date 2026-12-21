test_that("bootstrap draws n tokens proportional to counts", {
  set.seed(10)
  counts <- c(5e5, 3e5, 2e5, rep(1, 1000))
  s <- bootstrap_counts(counts, n_tokens = 1e5)
  expect_equal(sum(s), 1e5)
  expect_equal(s[1:3] / 1e5, c(5e5, 3e5, 2e5) / sum(counts), tolerance = 0.02)
  expect_true(all(diff(s) <= 0))
})

test_that("bootstrap sample of a power law gives back its exponent", {
  set.seed(11)
  counts <- rpldis_exact(1e5, alpha = 2.0, xmin = 1)
  res <- bootstrap_kernel_alpha(counts, n_boot = 3, n_tokens = 1e6, top_n = 2000)
  expect_equal(nrow(res), 3)
  expect_true(all(abs(res$alpha - 2.0) < 0.15))
})

test_that("pooling rare words leaves the top counts' distribution unchanged", {
  set.seed(12)
  counts <- rpldis_exact(2e5, alpha = 1.9, xmin = 1)
  pooled <- replicate(30, bootstrap_counts(counts, 1e5, keep = 200)[c(1, 50, 200)])
  set.seed(12)
  full <- replicate(30, bootstrap_counts(counts, 1e5)[c(1, 50, 200)])
  expect_equal(rowMeans(pooled), rowMeans(full), tolerance = 0.05)
})
