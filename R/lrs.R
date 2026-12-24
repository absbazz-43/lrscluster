# LRS: main fitting function, prediction and printing

# ------------------------------- main fit ------------------------------------

#' Linear Recursive Splitting (LRS) clustering
#'
#' Grows `k` clusters by recursively cutting the data with hyperplanes (lines in 2D).
#' Each cut is chosen to maximise the reduction in within-cluster sum of squares
#' (equivalently, the increase in between-cluster variance), optionally combined with a
#' margin term, and optionally refitted with a linear support vector machine so the
#' boundary can improve the projected gap. Leaves are grown best-first.
#'
#' @param x Numeric matrix or data frame (rows = observations). Non-numeric columns of a
#'   data frame are dropped with a message. Missing values are not allowed.
#' @param k Number of clusters.
#' @param min_size Minimum number of observations on each side of a cut.
#' @param directions Candidate directions for the projection search: any of `"axes"`,
#'   `"pca"`, `"kmeans"` (a 2-means direction) and `"random"`.
#' @param n_pc,n_random Number of principal directions and of random directions tried.
#' @param search `"auto"` (default): exact search for 2 features and at most 80 rows, a
#'   1-degree grid for 2 features and more rows, and the projection search otherwise.
#'   `"exact"` and `"grid"` need exactly 2 features (otherwise the projection search is used).
#' @param angle_step Angle step in degrees for `search = "grid"`.
#' @param svm Refit each cut with a linear SVM (needs the 'e1071' package).
#' @param svm_cost,svm_iter SVM cost parameter and maximum refit iterations.
#' @param svm_tol An SVM-refitted cut is accepted only if its variance gain is at least
#'   `(1 - svm_tol)` times the best variance gain of that node.
#' @param refine_iter Maximum hill-climbing steps that re-aim the direction.
#' @param margin_weight Weight of the margin term in the split score; 0 (default) is the
#'   pure variance criterion. Positive values favour balanced cuts through empty gaps,
#'   which helps for gap-separated or elongated clusters but increases within-cluster
#'   variance on data without such gaps.
#' @param sparse Try smaller subsets of features in each cut (within `sparse_tol`).
#' @param sparse_tol Allowed relative loss of split score when sparsifying.
#' @param seed Optional local random seed.
#' @param feasibility Retry a stalled tree with capacity-preserving cuts or keep greedy growth.
#' @param standardize Scale features to unit variance before fitting.
#' @return An object of class `"recursive_linear"` with components `cluster`, `centers`,
#'   `tot.withinss`, `betweenss`, `totss`, `split_history` (one row per cut, with gain,
#'   margin, angle and number of features used), `nodes` (the split rules), `achieved_k`
#'   and settings. Use [predict.recursive_linear()] to assign new observations.
#' @details Without random directions (2 features) the algorithm is deterministic. For
#'   three or more features the candidate directions include random ones, so call
#'   `set.seed()` for reproducibility.
#' @references Steinbach, Karypis & Kumar (2000) A comparison of document clustering
#'   techniques. Xu, Neufeld, Larson & Schuurmans (2004) Maximum margin clustering.
#' @examples
#' set.seed(1)
#' x <- rbind(matrix(rnorm(100, 0), ncol = 2), matrix(rnorm(100, 6), ncol = 2))
#' fit <- fit_recursive_linear(x, k = 2, min_size = 3)
#' fit
#' predict(fit, x[1:5, ])
#' @export
fit_recursive_linear <- function(x, k, min_size = 1L,
                                 directions = c("axes", "pca", "kmeans", "random"),
                                 n_pc = 5L, n_random = 32L,
                                 search = c("auto", "projection", "grid", "exact"),
                                 angle_step = 1,
                                 svm = FALSE, svm_cost = 10,
                                 svm_tol = 0.05, svm_iter = 5L,
                                 refine_iter = 10L,
                                 margin_weight = 0, sparse = FALSE, sparse_tol = 0.05,
                                 standardize = FALSE, seed = NULL,
                                 feasibility = c("retry", "greedy")) {
  restore <- local_seed(seed)
  on.exit(restore())
  feasibility <- match.arg(feasibility)
  named_input <- !is.null(colnames(x))
  check_flag(standardize, "standardize")
  check_flag(svm, "svm")
  check_flag(sparse, "sparse")
  finite_number(svm_cost, "svm_cost")
  if (svm_cost <= 0) stop("svm_cost must be positive.")
  finite_number(svm_tol, "svm_tol")
  finite_number(sparse_tol, "sparse_tol")
  finite_number(margin_weight, "margin_weight")
  x <- as_features(x)
  scaling <- NULL
  if (standardize) {
    scaling <- make_scaling(x)
    x <- sweep(sweep(x, 2L, scaling$center, "-"), 2L, scaling$scale, "/")
  }
  k <- positive_integer(k, "k")
  min_size <- positive_integer(min_size, "min_size")
  n_pc <- positive_integer(n_pc, "n_pc", lower = 0L)
  n_random <- positive_integer(n_random, "n_random", lower = 0L)
  svm_iter <- positive_integer(svm_iter, "svm_iter")
  if (!is.numeric(margin_weight) || length(margin_weight) != 1L || margin_weight < 0) {
    stop("margin_weight must be a single number >= 0.")
  }
  if (!is.numeric(sparse_tol) || sparse_tol < 0 || sparse_tol >= 1) stop("sparse_tol must be in [0, 1).")
  if (!is.numeric(svm_tol) || svm_tol < 0 || svm_tol >= 1) stop("svm_tol must be in [0, 1).")
  refine_iter <- positive_integer(refine_iter, "refine_iter", lower = 0L)
  search <- match.arg(search)
  if (k > nrow(x)) stop("k cannot exceed the number of observations.")
  if (min_size > nrow(x)) stop("min_size cannot exceed the number of observations.")
  # "auto": 2 features -> exact (n <= 80) or 1-degree grid; otherwise projection search.
  if (search == "auto") {
    search <- if (ncol(x) == 2L) {
      if (nrow(x) <= 80L) "exact" else "grid"   # exact search is O(n^3 log n)
    } else "projection"
  }
  if (search %in% c("grid", "exact") && ncol(x) != 2L) {
    message("search = '", search, "' needs exactly 2 features (found ", ncol(x),
            "); using the projection search instead.")
    search <- "projection"
  }
  if (search == "projection") {
    directions <- validate_directions(directions, n_pc, n_random)
  }
  if (search == "grid") {
    if (!is.numeric(angle_step) || length(angle_step) != 1L ||
        !is.finite(angle_step) || angle_step <= 0 || angle_step >= 180) {
      stop("angle_step must be between 0 and 180 degrees.")
    }
    degrees <- seq(0, 180, by = angle_step)
    directions <- degrees[degrees < 180] * pi / 180
  }
  grow <- function(reserve) grow_divisive_tree(x, k, function(group) {
    best_linear_split(group, min_size, directions, search, n_pc, n_random,
                      svm, svm_cost, svm_tol, svm_iter, refine_iter,
                      margin_weight, sparse, sparse_tol, reserve)
  })
  fit <- grow(FALSE)
  fit$reserved <- FALSE
  if (feasibility == "retry" && min_size > 1L && fit$achieved_k < min(k, nrow(x) %/% min_size)) {
    alternative <- grow(TRUE)
    if (alternative$achieved_k > fit$achieved_k) {
      fit <- alternative
      fit$reserved <- TRUE
    }
  }
  fit$named_input <- named_input
  fit$min_size <- min_size
  fit$search <- search
  fit$svm <- svm
  fit$margin_weight <- margin_weight
  fit$sparse <- sparse
  fit$feature_names <- colnames(x)
  fit$scaling <- scaling
  class(fit) <- "recursive_linear"
  if (fit$achieved_k < k) {
    warning(sprintf("Requested %d clusters, but the search reached %d.",
                    k, fit$achieved_k), call. = FALSE)
  }
  fit
}

# Optional Lloyd polishing starting from the LRS centroids.
#' Polish an LRS solution with Lloyd iterations
#'
#' Runs [stats::kmeans()] (Lloyd) starting from the cluster centres of an LRS fit.
#' @param fit An object returned by [fit_recursive_linear()].
#' @param x The data used for the fit (original scale).
#' @param iter.max Maximum number of Lloyd iterations.
#' @return A `kmeans` object, or `NULL` if the polishing could not be run.
#' @export
refine_with_kmeans <- function(fit, x, iter.max = 100L) {
  x <- model_space(fit, x)
  iter.max <- positive_integer(iter.max, "iter.max")
  if (fit$achieved_k < 2L || anyDuplicated(fit$centers)) return(NULL)
  out <- suppressWarnings(kmeans(x, centers = fit$centers, algorithm = "Lloyd",
                                 iter.max = iter.max))
  if (kmeans_ok(out, iter.max)) out else NULL
}

# R's kmeans(algorithm = "Lloyd") returns no `ifault`, so check convergence via
# `iter` and non-empty clusters instead.
kmeans_ok <- function(fit, iter.max) {
  !is.null(fit) && length(fit$size) > 0L && all(fit$size > 0L) &&
    isTRUE(fit$iter <= iter.max) && (is.null(fit$ifault) || isTRUE(fit$ifault == 0L))
}

# kmeans-style convenience wrapper: lrs(x, k) works for any number of features.
#' Fit recursive or parallel LRS
#' @inheritParams fit_recursive_linear
#' @param k Integer group count or "auto" for [lrs_auto()].
#' @param ... Further arguments for [fit_recursive_linear()] or [lrs_parallel()].
#' @return See [fit_recursive_linear()] or [lrs_parallel()].
#' @param method Recursive tree or parallel hyperplanes.
#' @export
lrs <- function(x, k, ..., method = c("recursive", "parallel")) {
  method <- match.arg(method)
  if (identical(k, "auto")) {
    if (method == "parallel") stop("Automatic selection is for recursive LRS only.")
    return(lrs_auto(x, ...))
  }
  if (method == "parallel") lrs_parallel(x, k, ...)
  else fit_recursive_linear(x, k, ...)
}

# ------------------------------ S3 methods -----------------------------------

#' Split rules of a fitted LRS model
#' @param fit An object returned by [fit_recursive_linear()].
#' @return A data frame with one row per feature of every split: normal vector, origin and
#'   threshold. A point goes left when `sum(normal * (x - origin)) <= threshold`.
#' @export
split_coefficients <- function(fit) {
  ids <- which(!vapply(fit$nodes, is.null, logical(1L)))
  if (!length(ids)) {
    return(data.frame(parent = integer(), feature = integer(), normal = numeric(),
                      origin = numeric(), threshold = numeric()))
  }
  do.call(rbind, lapply(ids, function(id) {
    node <- fit$nodes[[id]]
    data.frame(parent = id, feature = seq_along(node$normal),
               normal = node$normal, origin = node$origin, threshold = node$threshold)
  }))
}

#' Assign new observations to LRS clusters
#' @param object An object returned by [fit_recursive_linear()].
#' @param newdata Matrix or data frame with the same features as the training data.
#' @param ... Unused.
#' @return Integer vector of cluster labels.
#' @export
predict.recursive_linear <- function(object, newdata, ...) {
  x <- model_space(object, newdata)
  labels <- integer(nrow(x))
  route <- function(index, id) {
    if (length(index) == 0L) return(invisible(NULL))
    node <- object$nodes[[id]]
    if (is.null(node)) {
      labels[index] <<- object$leaf_labels[id]
      return(invisible(NULL))
    }
    centered <- sweep(x[index, , drop = FALSE], 2L, node$origin, "-")
    left <- drop(centered %*% node$normal) <= node$threshold
    route(index[left], node$children[1L])
    route(index[!left], node$children[2L])
  }
  route(seq_len(nrow(x)), 1L)
  labels
}

#' Print an LRS fit
#' @param x An object returned by [fit_recursive_linear()].
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.recursive_linear <- function(x, ...) {
  if (!is.null(x$selection_settings)) {
    cat(sprintf("Automatic LRS | k = %d | reference = %s | cap = %d%s\n",
      x$achieved_k,x$selection_settings$null,x$selection_settings$k_max,
      if(x$cap_reached) " (limit reached)" else ""))
  } else cat(sprintf("Linear recursive splitting: k = %d (requested %d), search = %s, svm = %s\n",
              x$achieved_k, x$requested_k, x$search, x$svm))
  cat(sprintf("Within SS = %.4f | Between SS = %.4f | Total SS = %.4f | Between/Total = %.3f\n",
              x$tot.withinss, x$betweenss, x$totss, variance_ratio(x$betweenss, x$totss)))
  cat("Cluster sizes:", paste(table(x$cluster), collapse = ", "), "\n")
  if (nrow(x$split_history)) {
    cat("Split history:\n")
    print(x$split_history, row.names = FALSE, digits = 4)
  }
  invisible(x)
}

#' Table of cluster assignments
#' @param fit An object returned by [fit_recursive_linear()].
#' @param x The data matrix.
#' @param truth Optional vector of true labels.
#' @return A data frame with point id, true label, final cluster and the features.
#' @export
cluster_assignments <- function(fit, x, truth = rep(NA_integer_, nrow(x))) {
  x <- aligned_features(fit, x)
  if (length(truth) != nrow(x)) stop("Supply one true label per row.")
  features <- as.data.frame(x)
  names(features) <- paste0("x", seq_len(ncol(x)))
  cbind(data.frame(point_id = seq_len(nrow(x)), true_cluster = truth,
                   final_cluster = predict(fit, x)), features)
}


#' Plot an LRS fit (2 features)
#' @param x An object returned by [fit_recursive_linear()].
#' @param y The two-column data matrix used for the fit.
#' @param ... Passed to [plot_recursive_linear()].
#' @return `x`, invisibly.
#' @export
plot.recursive_linear <- function(x, y, ...) {
  plot_recursive_linear(x, y, ...)
  invisible(x)
}
