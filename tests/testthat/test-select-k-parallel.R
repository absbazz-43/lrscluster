test_that("nested partitions reproduce the fit and its coarser solutions", {
  set.seed(10)
  d <- simulate_clusters("overlap", n = 150, p = 2, k = 4)
  fit <- fit_recursive_linear(d$x, k = 5, min_size = 3)
  expect_equal(partition_at_k(fit, d$x, 5L), fit$cluster)
  expect_equal(length(unique(partition_at_k(fit, d$x, 3L))), 3L)
  expect_equal(partition_at_k(fit, d$x, 1L), rep(1L, nrow(d$x)))
  w <- fit$totss - c(0, cumsum(fit$split_history$gain))
  expect_equal(within_ss(d$x, partition_at_k(fit, d$x, 3L)), w[3], tolerance = 1e-8)
})

test_that("select_k recovers the number of well separated clusters", {
  set.seed(11)
  d <- simulate_clusters("separated", n = 200, p = 2, k = 4)
  sil <- select_k(d$x, k_max = 7, criterion = "silhouette", min_size = 3)
  expect_equal(sil$k, 4L)
  gap <- select_k(d$x, k_max = 7, B = 10, min_size = 3)
  expect_true(gap$k %in% 3:5)
  expect_equal(length(gap$cluster), nrow(d$x))
})

test_that("parallel DP matches brute force over contiguous partitions", {
  set.seed(13)
  xc <- matrix(rnorm(24), ncol = 2)
  xc <- sweep(xc, 2, colMeans(xc))
  k <- 3L; min_size <- 2L
  total <- sum(xc^2)
  res <- parallel_dp(xc, c(1, 0), k, min_size, 0, total)
  xs <- xc[order(xc[, 1]), , drop = FALSE]
  n <- nrow(xs)
  best <- Inf
  for (a in seq(min_size, n - 2 * min_size)) {
    for (b in seq(a + min_size, n - min_size)) {
      lab <- rep(1:3, c(a, b - a, n - b))
      best <- min(best, within_ss(xs, lab))
    }
  }
  expect_equal(res$objective * total, best, tolerance = 1e-8)
})

test_that("parallel fit is valid, predicts consistently and finds bands with a margin", {
  set.seed(12)
  d <- simulate_clusters("bands", n = 90, p = 2, k = 3)
  fit <- lrs_parallel(d$x, k = 3, min_size = 3, margin_weight = 10)
  expect_s3_class(fit, "lrs_parallel")
  expect_equal(sort(unique(fit$cluster)), 1:3)
  expect_equal(predict(fit, d$x), fit$cluster)
  expect_equal(fit$tot.withinss + fit$betweenss, fit$totss, tolerance = 1e-8)
  expect_gt(adjusted_rand(d$truth, fit$cluster), 0.9)
  plain <- lrs_parallel(d$x, k = 3, min_size = 3)
  expect_lte(plain$tot.withinss, fit$tot.withinss + 1e-8)  # variance-only is never worse in WSS
})

test_that("parallel fit validates input", {
  expect_error(lrs_parallel(matrix(rnorm(20), 10), k = 6, min_size = 3), "k \\* min_size")
  expect_error(lrs_parallel(matrix(rnorm(20), 10), k = 2, margin_weight = -1))
})
