# Internal helpers

# ----------------------------- helpers ---------------------------------------

as_features <- function(x) {
  if (is.data.frame(x)) {
    if (anyDuplicated(names(x))) stop("Use unique feature names.")
    numeric_cols <- vapply(x, is.numeric, logical(1L))
    if (!any(numeric_cols)) stop("x has no numeric columns.")
    if (!all(numeric_cols)) {
      message("Ignoring non-numeric columns: ",
              paste(names(x)[!numeric_cols], collapse = ", "))
    }
    x <- x[, numeric_cols, drop = FALSE]
  }
  x <- as.matrix(x)
  if (!is.numeric(x) || ncol(x) < 1L || nrow(x) < 1L) {
    stop("x must have at least one numeric column and at least one row.")
  }
  if (any(!is.finite(x))) {
    stop("x contains NA/NaN/Inf. Remove or impute these rows first, e.g. x <- na.omit(x).")
  }
  if (anyDuplicated(colnames(x)) || anyNA(colnames(x)) || any(colnames(x) == ""))
    stop("Use unique, nonempty feature names.")
  if (is.null(colnames(x))) colnames(x) <- paste0("V", seq_len(ncol(x)))
  x
}

positive_integer <- function(value, name, lower = 1L) {
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value < lower || value != floor(value) || value > .Machine$integer.max) {
    stop(sprintf("%s must be an integer >= %d.", name, lower))
  }
  as.integer(value)
}

#' Within-cluster sum of squares
#'
#' @param x Numeric matrix (rows = observations).
#' @param cluster Vector of cluster labels, one per row of `x`.
#' @return The total within-cluster sum of squares (the k-means objective).
#' @examples
#' within_ss(as.matrix(iris[, 1:4]), as.integer(iris$Species))
#' @export
within_ss <- function(x, cluster) {
  x <- as_features(x)
  if (length(cluster) != nrow(x) || anyNA(cluster)) stop("Supply one nonmissing cluster per row.")
  sum(vapply(split(seq_len(nrow(x)), cluster), function(index) {
    group <- x[index, , drop = FALSE]
    sum(sweep(group, 2L, colMeans(group), "-")^2)
  }, numeric(1L)))
}

# Reduction in within-SS obtained by splitting a group into left / right.
split_gain <- function(x, left) {
  nl <- sum(left)
  nr <- length(left) - nl
  if (nl == 0L || nr == 0L) return(-Inf)
  d <- colMeans(x[left, , drop = FALSE]) - colMeans(x[!left, , drop = FALSE])
  nl * nr / (nl + nr) * sum(d^2)
}

# Empty gap between the two sides along a direction (geometric hard margin).
split_margin <- function(projection, left) {
  if (all(left) || !any(left)) return(NA_real_)
  min(projection[!left]) - max(projection[left])
}


check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x))
    stop(name, " must be TRUE or FALSE.")
}

finite_number <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x))
    stop(name, " must be one finite number.")
}

# A locally seeded call restores the caller's RNG even if fitting fails.
local_seed <- function(seed) {
  if (is.null(seed)) return(function() invisible(NULL))
  seed <- positive_integer(seed, "seed", 0L)
  previous <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  set.seed(seed)
  function() {
    if (is.null(previous)) {
      if (exists(".Random.seed", .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
    } else assign(".Random.seed", previous, envir = .GlobalEnv)
    invisible(NULL)
  }
}

aligned_features <- function(fit, x) {
  named <- !is.null(colnames(x))
  x <- as_features(x)
  if (ncol(x) != length(fit$feature_names))
    stop("Supply the same number of features as in training.")
  if (named && isTRUE(fit$named_input)) {
    if (!setequal(colnames(x), fit$feature_names))
      stop("Feature names differ from training. Expected ", paste(fit$feature_names, collapse = ", "))
    x <- x[, fit$feature_names, drop = FALSE]
  } else colnames(x) <- fit$feature_names
  x
}

model_space <- function(fit, x) {
  x <- aligned_features(fit, x)
  s <- fit$scaling
  if (is.null(s)) x else sweep(sweep(x, 2L, s$center), 2L, s$scale, "/")
}

variance_ratio <- function(between, total) {
  if (total > 0) between / total else NA_real_
}

# Constrained proportional allocation followed by largest remainders.
allocate_sizes <- function(n, weights, minimum) {
  if (length(weights) * as.double(minimum) > n)
    stop("Too few observations for k groups of minimum size ", minimum, ".")
  sizes <- numeric(length(weights))
  free <- seq_along(weights)
  repeat {
    w <- weights[free]
    if (sum(w) == 0) w[] <- 1
    target <- (n - sum(sizes)) * w / sum(w)
    small <- target < minimum
    if (!any(small)) break
    sizes[free[small]] <- minimum
    free <- free[!small]
    if (!length(free)) return(as.integer(sizes))
  }
  sizes[free] <- floor(target)
  extra <- free[order(target - floor(target), decreasing = TRUE)[seq_len(n - sum(sizes))]]
  sizes[extra] <- sizes[extra] + 1
  as.integer(sizes)
}

make_scaling <- function(x) {
  s <- apply(x, 2L, sd)
  s[!is.finite(s) | s == 0] <- 1
  list(center = colMeans(x), scale = s)
}

validate_directions <- function(directions, n_pc, n_random) {
    allowed <- c("axes", "pca", "kmeans", "random")
    if (!is.character(directions) || anyNA(directions) ||
        !all(directions %in% allowed)) {
      stop("directions must contain only axes, pca, kmeans, or random.")
    }
    directions <- unique(directions)
    usable <- "axes" %in% directions || "kmeans" %in% directions ||
      ("pca" %in% directions && n_pc > 0L) ||
      ("random" %in% directions && n_random > 0L)
    if (!usable) stop("Supply at least one active direction strategy.")
    invisible(directions)
}
