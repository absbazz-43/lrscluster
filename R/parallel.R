# Parallel hyperplanes solved exactly by dynamic programming.
#
# For a fixed direction w every partition by parallel hyperplanes is a set of contiguous
# segments of the points sorted by w'x, so the best one can be found exactly.

# Directions shared with the recursive search.
candidate_directions <- function(centered, directions, n_pc, n_random) {
  n <- nrow(centered)
  p <- ncol(centered)
  if (!ncol(centered)) stop("No features available.")
  if (p == 1L) return(matrix(1, 1L, 1L))
  candidates <- list()
  if ("kmeans" %in% directions && n == 2L)
    candidates$pair <- matrix(centered[1L, ] / sqrt(sum(centered[1L, ]^2)), ncol = 1L)
  if ("axes" %in% directions) candidates$axes <- diag(p)
  if ("pca" %in% directions && n_pc > 0L) {
    rank <- min(n_pc, p, n - 1L)
    candidates$pca <- svd(centered, nu = 0L, nv = rank)$v
  }
  if ("kmeans" %in% directions && n >= 3L && p >= 2L) {
    km <- tryCatch(suppressWarnings(kmeans(centered, 2L, nstart = 3L)), error = function(e) NULL)
    if (!is.null(km)) {
      d <- km$centers[1L, ] - km$centers[2L, ]
      nd <- sqrt(sum(d^2))
      if (nd > 0) candidates$kmeans <- matrix(d / nd, ncol = 1L)
    }
  }
  if ("random" %in% directions && n_random > 0L && p >= 2L) {
    random <- matrix(rnorm(p * n_random), nrow = p)
    candidates$random <- sweep(random, 2L, sqrt(colSums(random^2)), "/")
  }
  if (!length(candidates)) stop("No candidate directions available. Include axes or PCA.")
  normals <- do.call(cbind, candidates)
  normals[, colSums(normals^2) > 0, drop = FALSE]
}

# Exact optimum for ONE direction. Objective (to be minimised):
#   W(partition) / total_ss  -  margin_weight * sum over cuts of (gap at cut / sd of projection)
# with every band holding at least `min_size` points and no cut between tied projections.
parallel_dp <- function(xc, normal, k, min_size, margin_weight, total_ss) {
  n <- nrow(xc)
  proj <- drop(xc %*% normal)
  ord <- order(proj, method = "radix")
  ps <- proj[ord]
  xs <- xc[ord, , drop = FALSE]
  S <- rbind(numeric(ncol(xs)), matrix(apply(xs, 2L, cumsum), nrow = n))
  Q <- c(0, cumsum(rowSums(xs^2)))
  C <- matrix(Inf, n, n)                     # C[i, j] = SS of sorted points i..j
  for (j in seq_len(n)) {
    i <- seq_len(j)
    diffs <- sweep(S[i, , drop = FALSE], 2L, S[j + 1L, ], "-")
    C[i, j] <- (Q[j + 1L] - Q[i]) - rowSums(diffs^2) / (j - i + 1L)
  }
  Cn <- C / total_ss
  spread <- sd(proj)
  if (!is.finite(spread) || spread <= 0) spread <- 1
  pen <- numeric(n)                          # cost of starting a new band at position i
  if (n > 1L) {
    gaps <- ps[-1L] - ps[-n]
    pen[-1L] <- ifelse(gaps > 0, -margin_weight * gaps / spread, Inf)
  }
  D <- matrix(Inf, k, n)
  B <- matrix(0L, k, n)
  js <- seq.int(min_size, n)
  D[1L, js] <- Cn[1L, js]
  if (k >= 2L) {
    for (m in 2:k) {
      i_lo <- (m - 1L) * min_size + 1L
      for (j in seq.int(m * min_size, n)) {
        i_hi <- j - min_size + 1L
        if (i_hi < i_lo) next
        i <- i_lo:i_hi
        val <- D[m - 1L, i - 1L] + Cn[cbind(i, j)] + pen[i]
        w <- which.min(val)
        if (is.finite(val[w])) { D[m, j] <- val[w]; B[m, j] <- i[w] }
      }
    }
  }
  if (!is.finite(D[k, n])) return(NULL)
  starts <- integer(k)
  j <- n
  for (m in k:1L) {
    i <- if (m == 1L) 1L else B[m, j]
    starts[m] <- i
    j <- i - 1L
  }
  thr <- numeric()
  if (k > 1L) {
    lo <- ps[starts[-1L] - 1L]
    hi <- ps[starts[-1L]]
    thr <- lo + (hi - lo) / 2
    thr <- ifelse(thr >= hi, lo, thr)
  }
  labels <- integer(n)
  labels[ord] <- findInterval(seq_len(n), starts)
  list(objective = D[k, n], normal = normal, thresholds = thr, cluster = labels)
}

#' Clustering with parallel hyperplanes (exact dynamic programming)
#'
#' Finds `k` clusters separated by `k - 1` parallel hyperplanes. For a given direction the
#' globally best placement of the hyperplanes is computed exactly by dynamic programming;
#' the direction is chosen from a candidate set (a grid of angles in 2D). With
#' `margin_weight > 0` the objective also rewards wide empty gaps at the cuts, so parallel
#' bands separated by gaps can be found where a variance criterion alone prefers slicing
#' across the long axis.
#'
#' @inheritParams fit_recursive_linear
#' @param min_size Minimum number of points in each band.
#' @param margin_weight 0 gives the pure within-variance objective; larger values reward gaps.
#' @param angle_step Angle step in degrees for the 2D direction grid.
#' @param seed Optional local random seed.
#' @param standardize Scale to unit variance before fitting.
#' @param max_n Largest number of observations allowed (memory is O(n^2)).
#' @return An object of class `"lrs_parallel"` with `cluster`, `centers`, `normal`, `origin`,
#'   `thresholds` and the within/between sums of squares. Use `predict()` for new data.
#' @examples
#' set.seed(1)
#' d <- simulate_clusters("bands", n = 90, p = 2, k = 3)
#' fit <- lrs_parallel(d$x, k = 3, min_size = 3, margin_weight = 10)
#' adjusted_rand(d$truth, fit$cluster)
#' @export
lrs_parallel <- function(x, k, min_size = 3L, margin_weight = 0,
                         directions = c("axes", "pca", "kmeans", "random"),
                         n_pc = 5L, n_random = 32L, angle_step = 2, max_n = 2000L,
                         seed = NULL, standardize = FALSE) {
  restore <- local_seed(seed)
  on.exit(restore())
  named_input <- !is.null(colnames(x))
  check_flag(standardize, "standardize")
  finite_number(margin_weight, "margin_weight")
  finite_number(angle_step, "angle_step")
  if (angle_step <= 0 || angle_step >= 180) stop("angle_step must be in (0, 180).")
  max_n <- positive_integer(max_n, "max_n")
  scaling <- NULL
  x <- as_features(x)
  k <- positive_integer(k, "k")
  min_size <- positive_integer(min_size, "min_size")
  n_pc <- positive_integer(n_pc, "n_pc", lower = 0L)
  n_random <- positive_integer(n_random, "n_random", lower = 0L)
  if (!is.numeric(margin_weight) || length(margin_weight) != 1L || margin_weight < 0) {
    stop("margin_weight must be a single number >= 0.")
  }
  n <- nrow(x)
  p <- ncol(x)
  if (k > n) stop("k cannot exceed the number of observations.")
  if (k > n %/% min_size) stop("k * min_size cannot exceed the number of observations.")
  if (n > max_n) stop("n exceeds max_n; subsample or use fit_recursive_linear().")
  if (p != 2L) validate_directions(directions, n_pc, n_random)
  if (standardize) {
    scaling <- make_scaling(x)
    x <- sweep(sweep(x, 2L, scaling$center), 2L, scaling$scale, "/")
  }
  origin <- colMeans(x)
  xc <- sweep(x, 2L, origin, "-")
  total_ss <- sum(xc^2)
  if (total_ss <= 0) stop("All observations are identical.")
  normals <- if (p == 2L) {
    a <- seq(0, pi, by = angle_step * pi / 180)
    a <- a[a < pi]
    rbind(cos(a), sin(a))
  } else {
    candidate_directions(xc, directions, n_pc, n_random)
  }
  best <- NULL
  for (d in seq_len(ncol(normals))) {
    res <- parallel_dp(xc, normals[, d], k, min_size, margin_weight, total_ss)
    if (!is.null(res) && (is.null(best) || res$objective < best$objective - 1e-12)) best <- res
  }
  if (is.null(best)) stop("No feasible partition found; reduce k or min_size.")
  cluster <- best$cluster
  centers <- do.call(rbind, lapply(seq_len(k), function(j) {
    colMeans(x[cluster == j, , drop = FALSE])
  }))
  wss <- within_ss(x, cluster)
  structure(list(cluster = cluster, centers = centers, normal = best$normal, origin = origin,
                 thresholds = best$thresholds, tot.withinss = wss, betweenss = total_ss - wss,
                 totss = total_ss, objective = best$objective, achieved_k = k,
                 requested_k = k, margin_weight = margin_weight, min_size = min_size,
                 named_input = named_input, scaling = scaling, feature_names = colnames(x)),
            class = "lrs_parallel")
}

#' Assign new observations to parallel-hyperplane clusters
#' @param object An object returned by [lrs_parallel()].
#' @param newdata Matrix or data frame with the same features as the training data.
#' @param ... Unused.
#' @return Integer vector of cluster labels.
#' @export
predict.lrs_parallel <- function(object, newdata, ...) {
  x <- model_space(object, newdata)
  proj <- drop(sweep(x, 2L, object$origin, "-") %*% object$normal)
  findInterval(proj, object$thresholds, left.open = TRUE) + 1L
}

#' Print a parallel-hyperplane fit
#' @param x An object returned by [lrs_parallel()].
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.lrs_parallel <- function(x, ...) {
  cat(sprintf("Parallel-hyperplane LRS: k = %d, margin_weight = %g\n", x$achieved_k,
              x$margin_weight))
  cat(sprintf("Within SS = %.4f | Between SS = %.4f | Between/Total = %.3f\n",
              x$tot.withinss, x$betweenss, x$betweenss / x$totss))
  cat("Cluster sizes:", paste(table(x$cluster), collapse = ", "), "\n")
  cat("Direction:", paste(format(round(x$normal, 3)), collapse = " "), "\n")
  invisible(x)
}
