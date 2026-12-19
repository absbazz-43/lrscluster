# Internal helpers

# ----------------------------- helpers ---------------------------------------

as_features <- function(x) {
  if (is.data.frame(x)) {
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

