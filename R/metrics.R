# Clustering quality metrics

# ------------------------------- metrics -------------------------------------

#' Adjusted Rand index
#' @param truth,cluster Two label vectors of equal length.
#' @return The ARI (1 = identical partitions, about 0 = chance).
#' @examples adjusted_rand(c(1, 1, 2, 2), c(2, 2, 1, 1))
#' @export
adjusted_rand <- function(truth, cluster) {
  keep <- !is.na(truth) & !is.na(cluster)
  if (sum(keep) < 2L) return(NA_real_)
  counts <- table(truth[keep], cluster[keep])
  pairs <- function(n) sum(n * (n - 1) / 2)
  left <- pairs(rowSums(counts))
  right <- pairs(colSums(counts))
  expected <- left * right / pairs(sum(counts))
  maximum <- (left + right) / 2
  if (maximum == expected) return(as.numeric(pairs(counts) == maximum))
  (pairs(counts) - expected) / (maximum - expected)
}

#' Normalized mutual information
#' @inheritParams adjusted_rand
#' @return NMI with arithmetic-mean normalisation, in 0..1.
#' @export
normalized_mutual_info <- function(truth, cluster) {
  keep <- !is.na(truth) & !is.na(cluster)
  if (sum(keep) < 2L) return(NA_real_)
  tab <- table(truth[keep], cluster[keep]) / sum(keep)
  pi_r <- rowSums(tab); pi_c <- colSums(tab)
  entropy <- function(p) -sum(p[p > 0] * log(p[p > 0]))
  nz <- tab > 0
  mi <- sum(tab[nz] * log(tab[nz] / outer(pi_r, pi_c)[nz]))
  denom <- (entropy(pi_r) + entropy(pi_c)) / 2
  if (denom == 0) return(1)
  mi / denom
}

#' Mean silhouette width
#' @param x Numeric matrix.
#' @param cluster Cluster labels.
#' @return The mean silhouette (needs the full distance matrix: O(n^2) memory).
#' @export
mean_silhouette <- function(x, cluster) {
  labels <- as.integer(factor(cluster))
  k <- max(labels)
  if (k < 2L || k >= nrow(x)) return(NA_real_)
  d <- as.matrix(dist(x))
  membership <- sapply(seq_len(k), function(j) as.numeric(labels == j))
  sizes <- colSums(membership)
  sums <- d %*% membership
  s <- vapply(seq_len(nrow(x)), function(i) {
    own <- labels[i]
    if (sizes[own] <= 1) return(0)
    a <- sums[i, own] / (sizes[own] - 1)
    b <- min(sums[i, -own] / sizes[-own])
    (b - a) / max(a, b)
  }, numeric(1L))
  mean(s)
}

#' Davies-Bouldin index (lower is better)
#' @inheritParams mean_silhouette
#' @return The index.
#' @export
davies_bouldin <- function(x, cluster) {
  labels <- as.integer(factor(cluster))
  k <- max(labels)
  if (k < 2L) return(NA_real_)
  centers <- do.call(rbind, lapply(seq_len(k), function(j) colMeans(x[labels == j, , drop = FALSE])))
  scatter <- vapply(seq_len(k), function(j) {
    mean(sqrt(rowSums(sweep(x[labels == j, , drop = FALSE], 2L, centers[j, ], "-")^2)))
  }, numeric(1L))
  sep <- as.matrix(dist(centers))
  mean(vapply(seq_len(k), function(i) {
    max((scatter[i] + scatter[-i]) / sep[i, -i])
  }, numeric(1L)))
}

#' Summary of clustering quality
#' @inheritParams mean_silhouette
#' @param truth Optional true labels; adds ARI and NMI.
#' @return A one-row data frame with k, within/between SS, silhouette, Davies-Bouldin
#'   and, if `truth` is given, ARI and NMI.
#' @export
evaluate_clustering <- function(x, cluster, truth = NULL) {
  total <- within_ss(x, rep(1L, nrow(x)))
  wss <- within_ss(x, cluster)
  out <- data.frame(k = length(unique(cluster)), within_ss = wss,
                    between_ss = total - wss, between_ratio = (total - wss) / total,
                    silhouette = mean_silhouette(x, cluster),
                    davies_bouldin = davies_bouldin(x, cluster))
  if (!is.null(truth)) {
    out$ari <- adjusted_rand(truth, cluster)
    out$nmi <- normalized_mutual_info(truth, cluster)
  }
  out
}

