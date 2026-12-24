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
  x <- model_space(fit, x)
  k <- positive_integer(k, "k")
  h <- fit$split_history
  if (k < 1L || k > nrow(h) + 1L) stop("k is outside the range of this fit.")
  node_of <- rep(1L, nrow(x))
  for (s in seq_len(k - 1L)) {
    parent <- h$parent[s]
    node <- fit$nodes[[parent]]
    idx <- which(node_of == parent)
    if (!length(idx)) next
    left <- drop(sweep(x[idx, , drop = FALSE], 2L, node$origin, "-") %*% node$normal) <=
      node$threshold
    node_of[idx[left]] <- node$children[1L]
    node_of[idx[!left]] <- node$children[2L]
  }
  match(node_of, active_nodes(fit, k))
}

active_nodes <- function(fit, k) {
  setdiff(seq_len(2L * k - 1L), fit$split_history$parent[seq_len(k - 1L)])
}

# Retain the selected prefix, including its original cuts and scaling.
truncate_tree <- function(fit, x, k) {
  z <- model_space(fit, x)
  ids <- active_nodes(fit, k)
  labels <- partition_at_k(fit, x, k)
  keep <- seq_len(2L * k - 1L)
  fit$split_history <- fit$split_history[seq_len(k - 1L), , drop = FALSE]
  fit$nodes <- fit$nodes[keep]
  fit$nodes[ids] <- rep(list(NULL), k)
  fit$parent_of <- fit$parent_of[keep]
  fit$side_of <- fit$side_of[keep]
  fit$leaf_labels <- integer(length(keep))
  fit$leaf_labels[ids] <- seq_len(k)
  fit$cluster <- labels
  fit$centers <- do.call(rbind, lapply(seq_len(k), function(j)
    colMeans(z[labels == j, , drop = FALSE])))
  fit$requested_k <- fit$achieved_k <- k
  fit$tot.withinss <- within_ss(z, labels)
  fit$betweenss <- fit$totss - fit$tot.withinss
  fit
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
  B <- positive_integer(B, "B", 2L)
  k_max <- positive_integer(k_max, "k_max")
  if (length(w) != k_max) stop("w must have length k_max.")
  wref <- matrix(vapply(seq_len(B), function(b) wss_fun(reference_data(x)),
                        numeric(k_max)), nrow = k_max)
  valid <- is.finite(w) & w > 0 & rowSums(is.finite(wref) & wref > 0) == B
  gap <- se <- rep(NA_real_, k_max)
  if (any(valid)) {
    lr <- log(wref[valid, , drop = FALSE])
    gap[valid] <- rowMeans(lr) - log(w[valid])
    se[valid] <- apply(lr, 1L, sd) * sqrt(1 + 1 / B)
  }
  k_hat <- if (any(valid)) max(which(valid)) else 1L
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
#' @param criterion `"gap"` (default; allows k = 1, i.e. no cluster structure) `"silhouette"` or `"auto"` for [lrs_auto()].
#' @param B Number of reference data sets for the gap statistic (costs `B` extra fits).
#' @param standardize Fit and score in standardized coordinates.
#' @param seed Optional local seed for fitting and reference samples.
#' @param ... Further arguments passed to [fit_recursive_linear()] (for example `min_size`).
#' @return A list with the selected `k`, the criterion `table`, the `fit` with `k_max`
#'   clusters, the selected `cluster` labels and the truncated `selected_fit`.
#' @examples
#' \donttest{
#' set.seed(1)
#' d <- simulate_clusters("separated", n = 150, p = 2, k = 3)
#' select_k(d$x, k_max = 6, B = 10, min_size = 3)$k
#' }
#' @export
select_k <- function(x, k_max = 10L, criterion = c("gap", "silhouette", "auto"), B = 20L,
                     ..., standardize = FALSE, seed = NULL) {
  criterion <- match.arg(criterion)
  if (criterion == "auto") {
    if (missing(B)) B <- 199L
    if (missing(k_max)) k_max <- 8L
    fit <- lrs_auto(x,k_max=k_max,B=B,standardize=standardize,seed=seed,...)
    return(list(k=fit$achieved_k,criterion=criterion,table=fit$selection_table,
                fit=fit,cluster=fit$cluster,selected_fit=fit))
  }
  restore <- local_seed(seed)
  on.exit(restore())
  if (criterion == "gap") B <- positive_integer(B, "B", 2L)
  k_max <- positive_integer(k_max, "k_max", 2L)
  n <- nrow(as_features(x))
  m <- list(...)$min_size
  if (is.null(m)) m <- 1L
  m <- positive_integer(m, "min_size")
  limit <- max(1L, min(k_max, n - 1L, n %/% m))
  fit <- fit_recursive_linear(x, k = limit, standardize = standardize, ...)
  z <- model_space(fit, x)
  kk <- fit$achieved_k
  if (criterion == "silhouette") {
    ks <- if (kk >= 2L) seq.int(2L, kk) else integer()
    sil <- vapply(ks, function(k)
      mean_silhouette(z, partition_at_k(fit, x, k)), numeric(1L))
    k_hat <- if (any(is.finite(sil))) ks[which.max(sil)] else 1L
    table <- data.frame(k = ks, silhouette = sil)
  } else {
    # Draw the null in the same metric. Do not rescale each reference sample.
    path <- function(f) {
      w <- wss_path(f)
      w[w <= 32 * .Machine$double.eps * f$totss] <- 0
      length(w) <- kk
      w
    }
    wss_fun <- function(ref) {
      f <- suppressWarnings(fit_recursive_linear(ref, k = kk, standardize = FALSE, ...))
      path(f)
    }
    gs <- gap_statistic(path(fit), z, kk, B, wss_fun)
    k_hat <- gs$k
    table <- gs$table
    if (anyNA(table$gap))
      warning("Undefined gap values (zero dispersion or unavailable splits) were excluded.")
  }
  selected <- truncate_tree(fit, x, k_hat)
  list(k = k_hat, criterion = criterion, table = table, fit = fit,
       cluster = selected$cluster, selected_fit = selected)
}
