# Automatic choice of the number of clusters.
#
# LRS grows clusters best-first, so ONE fit with k = k_max contains the nested
# solutions for every k <= k_max: the partition for k uses the first k - 1 splits.

#' Partition of an LRS fit for a smaller number of clusters
#'
#' @param fit An object returned by [fit_recursive_linear()].
#' @param x The data matrix used for the fit.
#' @param k Number of clusters, between 1 and the number of clusters of `fit`.
#' @return Integer vector of cluster labels using only the first `k - 1` splits.
#' @examples
#' d <- simulate_clusters("separated", n = 120, p = 2, k = 4)
#' fit <- fit_recursive_linear(d$x, k = 6, min_size = 3)
#' table(partition_at_k(fit, d$x, 4))
#' @export
partition_at_k <- function(fit, x, k) {
  x <- as_features(x)
  if (!is.null(fit$scaling)) {
    x <- sweep(sweep(x, 2L, fit$scaling$center, "-"), 2L, fit$scaling$scale, "/")
  }
  h <- fit$split_history
  if (k < 1L || k > nrow(h) + 1L) stop("k is outside the range of this fit.")
  node_of <- rep(1L, nrow(x))
  for (s in seq_len(k - 1L)) {
    parent <- h$parent[s]
    node <- fit$nodes[[parent]]
    idx <- which(node_of == parent)
    left <- drop(sweep(x[idx, , drop = FALSE], 2L, node$origin, "-") %*% node$normal) <=
      node$threshold
    node_of[idx[left]] <- node$children[1L]
    node_of[idx[!left]] <- node$children[2L]
  }
  as.integer(factor(node_of))
}

# Within-cluster SS for k = 1..achieved_k, read off the split gains.
wss_path <- function(fit) fit$totss - c(0, cumsum(fit$split_history$gain))

# Reference data for the gap statistic: uniform in the bounding box of the
# principal-component-rotated data (Tibshirani, Walther & Hastie, 2001).
reference_data <- function(x) {
  center <- colMeans(x)
  xc <- sweep(x, 2L, center, "-")
  v <- svd(xc, nu = 0L)$v
  z <- xc %*% v
  lo <- apply(z, 2L, min)
  hi <- apply(z, 2L, max)
  zr <- matrix(vapply(seq_len(ncol(z)), function(j) runif(nrow(z), lo[j], hi[j]),
                      numeric(nrow(z))), nrow = nrow(z))
  sweep(zr %*% t(v), 2L, center, "+")
}

#' Gap statistic for choosing the number of clusters
#'
#' @param w Within-cluster sum of squares of the data for k = 1..k_max (NA allowed).
#' @param x The data matrix.
#' @param k_max Largest number of clusters considered.
#' @param B Number of reference data sets.
#' @param wss_fun Function mapping a data matrix to a vector of length `k_max` with the
#'   within-cluster sum of squares for k = 1..k_max, using the same clustering method as `w`.
#' @return A list with the selected `k` (smallest k whose gap is within one standard error of
#'   the next) and a `table` with `k`, `wss`, `gap` and `se`.
#' @references Tibshirani, Walther & Hastie (2001) Estimating the number of clusters in a
#'   data set via the gap statistic. JRSS B 63, 411-423.
#' @export
gap_statistic <- function(w, x, k_max, B, wss_fun) {
  wref <- vapply(seq_len(B), function(b) wss_fun(reference_data(x)), numeric(k_max))
  lref <- log(wref)
  gap <- rowMeans(lref, na.rm = TRUE) - log(w)
  se <- apply(lref, 1L, sd, na.rm = TRUE) * sqrt(1 + 1 / B)
  k_hat <- k_max
  for (k in seq_len(k_max - 1L)) {
    if (is.finite(gap[k]) && is.finite(gap[k + 1L]) && is.finite(se[k + 1L]) &&
        gap[k] >= gap[k + 1L] - se[k + 1L]) {
      k_hat <- k
      break
    }
  }
  list(k = k_hat, table = data.frame(k = seq_len(k_max), wss = w, gap = gap, se = se))
}

#' Choose the number of clusters for LRS
#'
#' Fits LRS once with `k_max` clusters and selects `k` from the nested solutions with the gap
#' statistic or the mean silhouette width.
#' @param x Numeric matrix or data frame (standardise beforehand if features differ in scale).
#' @param k_max Largest number of clusters considered.
#' @param criterion `"gap"` (default; allows k = 1, i.e. no cluster structure) or `"silhouette"`.
#' @param B Number of reference data sets for the gap statistic (costs `B` extra fits).
#' @param ... Further arguments passed to [fit_recursive_linear()] (for example `min_size`).
#' @return A list with the selected `k`, the criterion `table`, the `fit` with `k_max`
#'   clusters and the `cluster` labels for the selected k.
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- simulate_clusters("separated", n = 150, p = 2, k = 3)
#' select_k(d$x, k_max = 6, B = 10, min_size = 3)$k
#' }
#' @export
select_k <- function(x, k_max = 10L, criterion = c("gap", "silhouette"), B = 20L, ...) {
  x <- as_features(x)
  criterion <- match.arg(criterion)
  k_max <- positive_integer(k_max, "k_max", lower = 2L)
  B <- positive_integer(B, "B")
  fit <- fit_recursive_linear(x, k = min(k_max, nrow(x)), ...)
  kk <- fit$achieved_k
  if (criterion == "silhouette") {
    ks <- seq.int(2L, kk)
    sil <- vapply(ks, function(k) mean_silhouette(x, partition_at_k(fit, x, k)), numeric(1L))
    k_hat <- ks[which.max(sil)]
    table <- data.frame(k = ks, silhouette = sil)
  } else {
    pad <- function(w) { length(w) <- k_max; w }
    wss_fun <- function(z) {
      f <- suppressWarnings(fit_recursive_linear(z, k = k_max, ...))
      pad(wss_path(f))
    }
    gs <- gap_statistic(pad(wss_path(fit)), x, k_max, B, wss_fun)
    k_hat <- min(gs$k, kk)
    table <- gs$table
  }
  list(k = k_hat, criterion = criterion, table = table, fit = fit,
       cluster = partition_at_k(fit, x, k_hat))
}
