# Baseline methods used for comparison

# ----------------------------- baselines -------------------------------------

#' k-means with k-means++ seeding and restarts
#' @param x Numeric matrix.
#' @param k Number of clusters.
#' @param starts Number of restarts; the best solution is returned.
#' @param min_size Minimum cluster size accepted.
#' @return A `kmeans` object, or `NULL` if no valid solution was found.
#' @export
kmeans_plus_plus <- function(x, k, starts = 25L, min_size = 1L) {
  if (nrow(unique(x)) < k || nrow(x) < k * min_size) return(NULL)
  best <- NULL
  best_wss <- Inf
  for (attempt in seq_len(starts)) {
    centers <- x[sample.int(nrow(x), 1L), , drop = FALSE]
    distance_sq <- rowSums(sweep(x, 2L, centers[1L, ], "-")^2)
    for (j in seq_len(k - 1L)) {
      prob <- if (sum(distance_sq) > 0) distance_sq else NULL
      index <- sample.int(nrow(x), 1L, prob = prob)
      centers <- rbind(centers, x[index, ])
      distance_sq <- pmin(distance_sq, rowSums(sweep(x, 2L, x[index, ], "-")^2))
    }
    fit <- suppressWarnings(kmeans(x, centers = centers, algorithm = "Lloyd",
                                   iter.max = 100L))
    if (kmeans_ok(fit, 100L) && all(fit$size >= min_size) && fit$tot.withinss < best_wss) {
      best_wss <- fit$tot.withinss
      best <- fit
    }
  }
  best
}

#' Bisecting k-means
#' @inheritParams kmeans_plus_plus
#' @return A list shaped like the result of [fit_recursive_linear()] (without split rules).
#' @export
fit_bisecting_kmeans <- function(x, k, starts = 25L, min_size = 1L) {
  grow_divisive_tree(x, k, function(group) {
    fit <- kmeans_plus_plus(group, 2L, starts, min_size)
    if (is.null(fit)) return(NULL)
    list(left = fit$cluster == 1L, gain = fit$betweenss)
  })
}

