# Public API checks. The project runner loads the local sources first.
if (!exists("lrs", mode = "function")) library(lrsclust)
local({
  set.seed(42)
  fails <- function(expr, pattern) {
    msg <- tryCatch({force(expr); ""}, error = conditionMessage)
    if (!grepl(pattern, msg, fixed = TRUE)) stop("Expected ", pattern, ", got ", msg)
  }
  equal <- function(x, y) isTRUE(all.equal(unname(x), unname(y), tolerance = 1e-8))
  x <- iris[, 1:4]
  state <- .Random.seed
  fit <- lrs(x, 3, standardize = TRUE, seed = 7)
  stopifnot(identical(state, .Random.seed), identical(fit$cluster, predict(fit, x[4:1])),
            identical(fit, lrs(x, 3, standardize = TRUE, seed = 7)))
  bad <- x
  names(bad)[1] <- "wrong"
  fails(predict(fit, bad), "names")
  names(bad)[1] <- names(bad)[2]
  fails(predict(fit, bad), "unique")
  fails(predict(fit, x[1:2]), "number")
  fails(lrs(matrix(c(1, NA)), 1), "NA")
  fails(lrs(x, 3, margin_weight = Inf), "finite")
  fails(lrs(x, 3, directions = character()), "active")
  fails(lrs(x, 3, seed = 1, svm_cost = -1), "positive")
  stopifnot(identical(state, .Random.seed))
  ids <- which(fit$cluster == 3L)
  stopifnot(all(partition_at_k(fit, x[ids, 4:1], 3L) == 3L),
            nrow(split_coefficients(fit)) == 8L, nrow(explain_splits(fit)) == 2L,
            sum(cluster_profile(fit, x)$size) == 150,
            identical(cluster_assignments(fit, x)$final_cluster, fit$cluster))
  cat("PASS  Feature alignment, label stability, validation and local seeds\n")

  v <- matrix(c(0, 1, 2, 100, 101, 102))
  a <- suppressWarnings(lrs(v, 3, min_size = 2, feasibility = "greedy"))
  b <- lrs(v, 3, min_size = 2)
  stopifnot(a$achieved_k == 2, b$reserved, all(table(b$cluster) == 2),
            b$achieved_k == 3, identical(b$cluster, predict(b, v)))
  stopifnot(lrs(matrix(1:6, 2), 2, directions = "kmeans")$achieved_k == 2)
  const <- matrix(1, 8, 2)
  one <- suppressWarnings(lrs_report(const, verbose = FALSE))
  stopifnot(one$k == 1, is.na(one$metrics$between_ratio),
            !is.nan(one$metrics$between_ratio), all(predict(one$fit, const) == 1),
            lrs_report(matrix(1,1,2), verbose = FALSE)$k == 1)
  fails(select_k(v, B = 1), "B must")
  stopifnot(select_k(matrix(1:6), B = 3, seed = 1)$k <= 5)
  stopifnot(suppressWarnings(select_k(const, B = 2))$k == 1)
  cat("PASS  Capacity retry, constant data, tiny data and invalid gap settings\n")

  set.seed(1)
  z <- cbind(big = rnorm(50) * 100, u = rnorm(50), v = rnorm(50))
  sc <- select_k(z, 5, "silhouette", standardize = TRUE)
  scores <- vapply(2:5, function(j)
    mean_silhouette(scale(z), partition_at_k(sc$fit, z, j)), numeric(1))
  stopifnot(equal(scores, sc$table$silhouette), sc$k == which.max(scores) + 1L)
  gs <- select_k(z, 4, "gap", B = 4, standardize = TRUE, seed = 9)
  gs2 <- select_k(scale(z), 4, "gap", B = 4, seed = 9)
  stopifnot(equal(gs$table$gap, gs2$table$gap), all(is.finite(gs$table$se)))
  set.seed(2)
  y <- matrix(rnorm(400), 40)
  out <- lrs_report(y, k_max = 5, verbose = FALSE)
  stopifnot(identical(out$selection$cluster, out$fit$cluster),
            identical(out$fit$cluster, predict(out$fit, y)),
            equal(out$metrics$silhouette, max(out$selection$table$silhouette)),
            nrow(out$rules) == out$k - 1L, length(out$fit$nodes) == 2 * out$k - 1)
  cat("PASS  Consistent selection, gap reference scaling and report tree\n")

  for (scenario in c("separated", "weak", "overlap", "elongated", "unequal_size",
                     "unequal_var", "rotated", "moons", "rings", "bands")) {
    d <- simulate_clusters(scenario, 200, 6, 3)
    stopifnot(nrow(d$x) == 200, length(d$truth) == 200)
  }
  fails(simulate_design(6, k = 3), "Too few")
  fails(simulate_clusters("weak", n = 12, k = 3), "Too few")
  for (shape in c("gaussian", "anisotropic", "bands", "moons", "rings", "spirals")) {
    d <- simulate_design(n = 101, p = 15, shape = shape, rotate = TRUE,
                         outlier_frac = .1, imbalance = 3, noise_cor = .6)
    f <- lrs(d$x, d$k, sparse = TRUE, margin_weight = 1)
    stopifnot(nrow(d$x) == 101, sum(is.na(d$truth)) == 10, min(table(d$truth)) >= 3,
              identical(f$cluster, predict(f, d$x)), is.finite(adjusted_rand(d$truth, f$cluster)))
  }
  cat("PASS  Exact row counts across 10 scenarios and 6 design shapes\n")

  ref <- function(x, labels) {
    dm <- as.matrix(dist(x))
    mean(vapply(seq_along(labels), function(i) {
      inside <- which(labels == labels[i] & seq_along(labels) != i)
      if (!length(inside)) return(0)
      a <- mean(dm[i, inside])
      b <- min(tapply(dm[i, ], labels, mean)[-labels[i]])
      if (max(a,b) == 0) 0 else (b-a)/max(a,b)
    }, numeric(1)))
  }
  m <- matrix(rnorm(900), 300)
  m[2:3, ] <- m[1, ]
  lab <- c(rep(1:3, length.out = 299), 4L)
  stopifnot(equal(mean_silhouette(m, lab), ref(m, lab)),
            mean_silhouette(const, rep(1:2, 4)) == 0,
            adjusted_rand(lab, 5 - lab) == 1, equal(normalized_mutual_info(lab, 5-lab), 1))
  km <- refine_with_kmeans(fit, x)
  stopifnot(!is.null(km), km$tot.withinss <= fit$tot.withinss + 1e-8,
            !is.null(kmeans_plus_plus(as.matrix(x), 3, 3)),
            fit_bisecting_kmeans(as.matrix(x), 3, 3)$achieved_k == 3)
  cat("PASS  Blockwise silhouette versus independent distances, agreement metrics and Lloyd refinement\n")

  has_svm <- requireNamespace("e1071", quietly = TRUE)
  if (!has_svm) {
    fails(lrs(x, 3, svm = TRUE), "e1071")
    cat("SKIP  Optional SVM fitting (install e1071 to enable)\n")
  }
  for (i in 1:60) {
    p <- c(1, 2, 3, 15, 35)[1 + i %% 5]
    u <- matrix(rnorm(30*p), 30)
    f <- lrs(u, 4, min_size = 3, standardize = i %% 2 == 0,
             svm = has_svm && i %% 3 == 0, sparse = i %% 4 == 0,
             margin_weight = i %% 3, search = if (p == 2 && i %% 2) "grid" else "auto")
    zz <- if (i %% 2 == 0) scale(u) else u
    path <- f$totss - c(0, cumsum(f$split_history$gain))
    stopifnot(identical(predict(f, u), f$cluster), f$achieved_k == 4, min(table(f$cluster)) >= 3)
    for (j in 1:4) stopifnot(abs(within_ss(zz, partition_at_k(f,u,j)) - path[j]) < 1e-7)
  }
  cat("PASS  60 randomized trees and 240 partition checks. SVM enabled =", has_svm, "\n")
  masks <- as.matrix(expand.grid(rep(list(c(TRUE, FALSE)), 8)))
  masks <- masks[rowSums(masks) %in% 1:7, ]
  for (i in 1:20) {
    u <- matrix(rnorm(16), 8)
    optimum <- min(apply(masks, 1, function(mask) within_ss(u, mask)))
    stopifnot(equal(lrs(u, 2, search = "exact")$tot.withinss, optimum))
    v <- matrix(sort(rnorm(10)))
    f <- lrs(v, 3, method = "parallel", min_size = 2)
    opt <- min(combn(2:8, 2, function(b) if (diff(b) < 2) Inf else
      within_ss(v, findInterval(1:10, b, left.open = TRUE))))
    stopifnot(identical(predict(f,v), f$cluster), equal(opt, f$tot.withinss))
  }
  u <- as.data.frame(matrix(rnorm(120), 30))
  f <- lrs_parallel(u, 3, standardize = TRUE, seed = 1)
  stopifnot(identical(predict(f, u[4:1]), f$cluster))
  fails(lrs_parallel(u, 3, directions = "bad"), "directions")
  cat("PASS  20 exhaustive two-group checks and 20 exhaustive parallel-band checks\n")
})
