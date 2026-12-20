test_that("explain_splits rules in original units reproduce the first split", {
  x <- as.matrix(iris[, 1:4])
  fit <- fit_recursive_linear(x, k = 3, min_size = 3, standardize = TRUE)
  ex <- explain_splits(fit)
  expect_equal(nrow(ex), 2L)
  expect_true(all(grepl("<=", ex$rule)))
  node <- fit$nodes[[1]]
  w <- node$normal / fit$scaling$scale
  thr <- node$threshold + sum(node$normal * node$origin) +
    sum(node$normal * fit$scaling$center / fit$scaling$scale)
  left <- drop(x %*% w) <= thr
  expect_equal(unname(left), partition_at_k(fit, x, 2L) == 1L)
})

test_that("cluster_profile and summary work", {
  x <- as.matrix(iris[, 1:4])
  fit <- fit_recursive_linear(x, k = 3, min_size = 3, standardize = TRUE)
  pr <- cluster_profile(fit, x, "standardized")
  expect_equal(sum(pr$size), nrow(x))
  expect_equal(nrow(pr), 3L)
  expect_output(summary(fit), "LRS fit")
  expect_error(cluster_profile(fit, x[1:10, ]), "fitted on")
})

test_that("lrs_report runs end to end", {
  set.seed(1)
  res <- lrs_report(iris[, 1:4], k = 3, truth = as.integer(iris$Species), verbose = FALSE)
  expect_equal(res$k, 3L)
  expect_true(res$metrics$ari > 0.4)
  res2 <- suppressMessages(lrs_report(iris[, 1:4], k_max = 5, verbose = FALSE))
  expect_gte(res2$k, 2L)
  expect_output(lrs_report(iris[, 1:4], k = 3), "Split rules")
})
