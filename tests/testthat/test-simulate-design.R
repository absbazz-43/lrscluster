test_that("simulate_design returns the requested structure", {
  set.seed(1)
  d <- simulate_design(n = 200, p = 20, k = 4, d = 3, separation = 5)
  expect_equal(ncol(d$x), 20L)
  expect_equal(nrow(d$x), length(d$truth))
  expect_equal(d$k, 4L)
  expect_equal(sort(unique(d$truth)), 1:4)
  expect_true(abs(nrow(d$x) - 200) <= 4)
})

test_that("shapes, outliers, imbalance and rotation behave", {
  set.seed(2)
  mo <- simulate_design(n = 100, p = 5, k = 5, shape = "moons")
  expect_equal(mo$k, 2L)
  for (sh in c("anisotropic", "bands", "rings", "spirals")) {
    s <- simulate_design(n = 120, p = 6, k = 3, shape = sh)
    expect_equal(ncol(s$x), 6L)
    expect_equal(s$k, 3L)
  }
  o <- simulate_design(n = 200, p = 5, outlier_frac = 0.1)
  expect_equal(sum(is.na(o$truth)), 20L)
  im <- simulate_design(n = 400, p = 4, k = 3, imbalance = 1)
  tab <- as.integer(table(im$truth))
  expect_gt(tab[1], tab[3])
  r <- simulate_design(n = 100, p = 8, rotate = TRUE)
  expect_equal(dim(r$x), c(nrow(r$x), 8L))
})

test_that("warp bends the clusters", {
  set.seed(3)
  a <- simulate_design(n = 300, p = 2, k = 3, warp = 0)
  cor_a <- cor(a$x[, 1]^2, a$x[, 2])
  b <- simulate_design(n = 300, p = 2, k = 3, warp = 2)
  expect_gt(cor(b$x[, 1]^2, b$x[, 2]), cor_a + 0.2)
})

test_that("invalid arguments are rejected", {
  expect_error(simulate_design(p = 1))
  expect_error(simulate_design(outlier_frac = 0.7))
  expect_error(simulate_design(noise_cor = 1))
})
