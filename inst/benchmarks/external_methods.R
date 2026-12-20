# =============================================================================
# External competitors for the comparison study.
#   source("inst/benchmarks/lrs_experiments.R"); source("inst/benchmarks/external_methods.R")
#
# Every method is given the true number of clusters k, so the comparison is about how
# well each method finds the groups, not about choosing k. Methods without a k argument
# (DBSCAN, HDBSCAN) are tuned WITHOUT using the true labels: the parameter (eps or
# minPts) is picked from a fixed grid so that the number of clusters is closest to k,
# preferring the grid value that leaves the fewest noise points. Noise points are then
# assigned to the nearest clustered point so that every method labels every row; the
# share of noise is reported in `noise_frac`.
# Out-of-sample prediction: centroid-based methods assign new rows to the nearest cluster
# mean, density/linkage/spectral methods to the nearest training row (1-NN), Gaussian
# mixtures use their own predict().
#
# Packages (all optional; missing ones are skipped with a message):
#   dbscan (DBSCAN, HDBSCAN), mclust, cluster (PAM), e1071 (fuzzy c-means),
#   kernlab (spectral), sparcl (sparse k-means), klaR (k-modes).
# =============================================================================

external_methods <- function(include_kmodes = FALSE, verbose = TRUE) {
  need <- c(dbscan = "dbscan", hdbscan = "dbscan", mclust = "mclust", pam = "cluster",
            fuzzy_cmeans = "e1071", spectral = "kernlab", sparse_kmeans = "sparcl",
            kmodes_binned = "klaR")
  if (!include_kmodes) need <- need[names(need) != "kmodes_binned"]
  ok <- vapply(need, requireNamespace, logical(1L), quietly = TRUE)
  if (verbose && any(!ok)) {
    miss <- unique(need[!ok])
    message("Not installed, so these methods are skipped: ", paste(names(need)[!ok], collapse = ", "),
            "\nInstall with: install.packages(c(", paste0('"', miss, '"', collapse = ", "), "))")
  }
  c(names(need)[ok], "hclust_average", "hclust_single", "hclust_complete")
}

# ---- helpers ---------------------------------------------------------------

means_of <- function(x, cl) {
  do.call(rbind, lapply(sort(unique(cl)), function(j) colMeans(x[cl == j, , drop = FALSE])))
}

knn_wrap <- function(x, cluster, noise_frac = NA_real_) {
  list(cluster = cluster, noise_frac = noise_frac, predict = function(nx) {
    d <- sapply(seq_len(nrow(x)), function(i) rowSums(sweep(nx, 2L, x[i, ], "-")^2))
    if (is.null(dim(d))) d <- matrix(d, nrow = nrow(nx))
    cluster[max.col(-d, ties.method = "first")]
  })
}

weighted_center_wrap <- function(x, cluster, w) {
  ctr <- means_of(x, cluster)
  list(cluster = cluster, predict = function(nx) {
    d <- sapply(seq_len(nrow(ctr)), function(j) drop(sweep(nx, 2L, ctr[j, ], "-")^2 %*% w))
    if (is.null(dim(d))) d <- matrix(d, nrow = nrow(nx))
    max.col(-d, ties.method = "first")
  })
}

# Noise label 0 -> label of the nearest clustered point.
assign_noise <- function(x, cl) {
  noise <- cl == 0L
  frac <- mean(noise)
  if (all(noise)) return(list(cluster = rep(1L, length(cl)), noise_frac = 1))
  if (any(noise)) {
    tr <- which(!noise)
    ns <- which(noise)
    d <- as.matrix(dist(x))[ns, tr, drop = FALSE]
    cl[ns] <- cl[tr][max.col(-d, ties.method = "first")]
  }
  list(cluster = as.integer(factor(cl)), noise_frac = frac)
}

# Choose the parameter whose number of clusters is closest to k, then fewest noise points.
pick_by_k <- function(candidates, k) {
  best <- NULL
  best_score <- c(Inf, Inf)
  for (cl in candidates) {
    nc <- length(setdiff(unique(cl), 0L))
    score <- c(abs(nc - k), mean(cl == 0L))
    if (score[1L] < best_score[1L] || (score[1L] == best_score[1L] && score[2L] < best_score[2L])) {
      best <- cl
      best_score <- score
    }
  }
  best
}

dbscan_k <- function(x, k) {
  minpts <- max(4L, min(ncol(x) + 1L, 10L))
  kd <- dbscan::kNNdist(x, k = minpts - 1L)
  grid <- quantile(kd, probs = c(seq(0.05, 0.95, by = 0.05), 0.97, 0.99, 1))
  grid <- sort(unique(c(grid, max(kd) * c(1.25, 1.5, 2))))
  cands <- lapply(grid, function(eps) dbscan::dbscan(x, eps = eps, minPts = minpts)$cluster)
  pick_by_k(cands, k)
}

hdbscan_k <- function(x, k) {
  grid <- sort(unique(pmin(c(3L, 5L, 8L, 12L, 20L, 30L), floor(nrow(x) / 2))))
  grid <- grid[grid >= 2L]
  cands <- lapply(grid, function(m) dbscan::hdbscan(x, minPts = m)$cluster)
  pick_by_k(cands, k)
}

density_result <- function(x, cl) {
  a <- assign_noise(x, cl)
  knn_wrap(x, a$cluster, a$noise_frac)
}

# ---- dispatcher ------------------------------------------------------------

fit_external <- function(name, x, k, ...) {
  switch(name,
    dbscan = density_result(x, dbscan_k(x, k)),
    hdbscan = density_result(x, hdbscan_k(x, k)),
    hclust_average = knn_wrap(x, cutree(hclust(dist(x), "average"), k = k)),
    hclust_single = knn_wrap(x, cutree(hclust(dist(x), "single"), k = k)),
    hclust_complete = knn_wrap(x, cutree(hclust(dist(x), "complete"), k = k)),
    mclust = {
      if (!"package:mclust" %in% search()) suppressPackageStartupMessages(library("mclust", character.only = TRUE))
      m <- mclust::Mclust(x, G = k, verbose = FALSE)
      if (is.null(m) || is.null(m$classification)) NULL
      else list(cluster = as.integer(m$classification),
                predict = function(nx) as.integer(predict(m, newdata = nx)$classification))
    },
    pam = {
      cl <- cluster::pam(x, k)$clustering
      center_wrap(cl, means_of(x, cl))
    },
    fuzzy_cmeans = {
      cm <- e1071::cmeans(x, centers = k, m = 2, iter.max = 100)
      center_wrap(cm$cluster, cm$centers)
    },
    spectral = {
      sp <- kernlab::specc(as.matrix(x), centers = k)
      cl <- tryCatch(as.integer(sp@.Data), error = function(e) as.integer(as.vector(sp)))
      knn_wrap(x, cl)
    },
    sparse_kmeans = {
      perm <- sparcl::KMeansSparseCluster.permute(x, K = k, nperms = 5, silent = TRUE)
      fit <- sparcl::KMeansSparseCluster(x, K = k, wbounds = perm$bestw, silent = TRUE)[[1L]]
      weighted_center_wrap(x, as.integer(fit$Cs), fit$ws)
    },
    kmodes_binned = {
      # k-modes needs categorical data; numeric columns are cut into 5 quantile bins first.
      # Included for completeness only: it is not designed for continuous features.
      cols <- lapply(seq_len(ncol(x)), function(j) {
        b <- unique(quantile(x[, j], probs = seq(0, 1, 0.2)))
        if (length(b) < 3L) factor(rep("a", nrow(x))) else cut(x[, j], breaks = b, include.lowest = TRUE)
      })
      df <- as.data.frame(setNames(cols, paste0("v", seq_along(cols))))
      knn_wrap(x, as.integer(klaR::kmodes(df, modes = k, iter.max = 20)$cluster))
    },
    NULL)
}
