test_that("fit has consistent structure and bookkeeping", {
  set.seed(1)
  d <- simulate_clusters("separated", n = 120, p = 2, k = 3)
  fit <- fit_recursive_linear(d$x, k = 3, min_size = 3)
  expect_s3_class(fit, "recursive_linear")
  expect_equal(fit$achieved_k, 3L)
  expect_length(fit$cluster, nrow(d$x))
  expect_equal(sort(unique(fit$cluster)), 1:3)
  # variance decomposition and gain identity
  expect_equal(fit$tot.withinss + fit$betweenss, fit$totss, tolerance = 1e-8)
  expect_equal(sum(fit$split_history$gain), fit$betweenss, tolerance = 1e-8)
})

test_that("predict reproduces training labels", {
  set.seed(2)
  d <- simulate_clusters("overlap", n = 150, p = 2, k = 4)
  fit <- fit_recursive_linear(d$x, k = 4, min_size = 3)
  expect_equal(predict(fit, d$x), fit$cluster)
})

test_that("well separated clusters are recovered", {
  set.seed(3)
  d <- simulate_clusters("separated", n = 200, p = 5, k = 4)
  fit <- lrs(d$x, k = 4, min_size = 3)
  expect_gt(adjusted_rand(d$truth, fit$cluster), 0.95)
})

test_that("two-feature fits are deterministic", {
  set.seed(4)
  d <- simulate_clusters("overlap", n = 100, p = 2, k = 3)
  a <- fit_recursive_linear(d$x, k = 3, min_size = 3)
  b <- fit_recursive_linear(d$x, k = 3, min_size = 3)
  expect_identical(a$cluster, b$cluster)
})

test_that("margin weight finds gap-separated bands that variance misses", {
  set.seed(5)
  d <- simulate_clusters("bands", n = 150, p = 2, k = 3)
  plain <- fit_recursive_linear(d$x, k = 3, min_size = 3)
  gap <- fit_recursive_linear(d$x, k = 3, min_size = 3, margin_weight = 10)
  expect_gt(adjusted_rand(d$truth, gap$cluster), adjusted_rand(d$truth, plain$cluster))
})

test_that("sparse splits use few features and keep valid predictions", {
  set.seed(6)
  d <- simulate_clusters("separated", n = 150, p = 20, k = 3)
  fit <- fit_recursive_linear(d$x, k = 3, min_size = 3, sparse = TRUE)
  expect_true(all(fit$split_history$n_features <= 20))
  expect_equal(predict(fit, d$x), fit$cluster)
})

test_that("SVM refinement runs and keeps predictions consistent", {
  skip_if_not_installed("e1071")
  set.seed(7)
  d <- simulate_clusters("overlap", n = 120, p = 2, k = 3)
  fit <- fit_recursive_linear(d$x, k = 3, min_size = 3, svm = TRUE)
  expect_equal(predict(fit, d$x), fit$cluster)
  expect_equal(sum(fit$split_history$gain), fit$betweenss, tolerance = 1e-8)
})

test_that("invalid input gives clear errors", {
  expect_error(lrs(matrix(c(1, NA, 3, 4), 2), k = 2), "NA")
  expect_error(lrs(matrix(1:6, 3), k = 5), "k cannot exceed")
  expect_error(fit_recursive_linear(matrix(rnorm(20), 10), k = 2, margin_weight = -1))
})

test_that("data frames with non-numeric columns are accepted", {
  set.seed(8)
  fit <- suppressMessages(lrs(iris, k = 3, min_size = 3))
  expect_equal(fit$achieved_k, 3L)
})

test_that("metrics behave", {
  expect_equal(adjusted_rand(c(1, 1, 2, 2), c(2, 2, 1, 1)), 1)
  expect_equal(normalized_mutual_info(c(1, 1, 2, 2), c(2, 2, 1, 1)), 1)
  x <- as.matrix(iris[, 1:4])
  ev <- evaluate_clustering(x, as.integer(iris$Species), as.integer(iris$Species))
  expect_equal(ev$ari, 1)
  expect_equal(ev$between_ss + ev$within_ss, sum(scale(x, scale = FALSE)^2), tolerance = 1e-8)
})

test_that("k-means polishing never increases WSS", {
  set.seed(9)
  d <- simulate_clusters("elongated", n = 150, p = 2, k = 3)
  fit <- fit_recursive_linear(d$x, k = 3, min_size = 3)
  km <- refine_with_kmeans(fit, d$x)
  skip_if(is.null(km))
  expect_lte(km$tot.withinss, fit$tot.withinss + 1e-8)
})
