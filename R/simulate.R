# Data simulation

#' Simulate clustered data
#'
#' Scenarios: `"separated"`, `"overlap"`, `"weak"` (Gaussian groups on a circle in features
#' 1-2 with decreasing separation), `"unequal_size"`, `"unequal_var"`, `"elongated"`,
#' `"rotated"`, `"bands"` (parallel bands separated by empty gaps), and the non-convex
#' `"moons"` and `"rings"` (always 2 clusters). Features beyond the first two are noise.
#' @param scenario Scenario name.
#' @param n Number of observations.
#' @param p Number of features (>= 2).
#' @param k Number of clusters (ignored for `"moons"` and `"rings"`).
#' @return A list with `x` (matrix), `truth` (true labels) and `k`.
#' @examples
#' d <- simulate_clusters("bands", n = 90, p = 2, k = 3)
#' dim(d$x)
#' @export
simulate_clusters <- function(scenario, n = 200L, p = 2L, k = 4L) {
  scenario <- match.arg(scenario, c("moons", "rings", "bands", "separated", "overlap",
      "weak", "unequal_size", "unequal_var", "elongated", "rotated"))
  n <- positive_integer(n, "n", 2L)
  p <- positive_integer(p, "p", 2L)
  if (!scenario %in% c("moons", "rings")) {
    k <- positive_integer(k, "k", 2L)
    if (k > n) stop("k cannot exceed n.")
  }
  if (scenario %in% c("moons", "rings")) {
    n1 <- n %/% 2L
    n2 <- n - n1
    if (scenario == "moons") {
      t1 <- runif(n1, 0, pi); t2 <- runif(n2, 0, pi)
      core <- rbind(cbind(cos(t1), sin(t1)), cbind(1 - cos(t2), 0.5 - sin(t2)))
      core <- core + matrix(rnorm(2L * n, sd = 0.08), ncol = 2L)
    } else {
      t <- runif(n, 0, 2 * pi)
      r <- c(rep(1, n1), rep(3, n2))
      core <- cbind(r * cos(t), r * sin(t)) + matrix(rnorm(2L * n, sd = 0.15), ncol = 2L)
    }
    x <- core
    if (p > 2L) x <- cbind(x, matrix(rnorm(n * (p - 2L), sd = 0.1), ncol = p - 2L))
    colnames(x) <- paste0("x", seq_len(p))
    return(list(x = x, truth = c(rep(1L, n1), rep(2L, n2)), k = 2L))
  }
  if (scenario == "bands") {
    # k parallel horizontal bands: long in x, thin in y, with a clear EMPTY GAP between
    # bands. Variance-based splitting is drawn to cut across the long x axis; a
    # margin-aware criterion can find the gaps. Extra dimensions are noise.
    sizes <- rep(n %/% k, k)
    sizes[1L] <- sizes[1L] + n - sum(sizes)
    truth <- rep(seq_len(k), times = sizes)
    x <- matrix(rnorm(length(truth) * p), ncol = p)
    x[, 1L] <- runif(length(truth), -10, 10)
    x[, 2L] <- (truth - (k + 1) / 2) * 2.6 + rnorm(length(truth), sd = 0.4)
    colnames(x) <- paste0("x", seq_len(p))
    return(list(x = x, truth = truth, k = k))
  }
  radius <- switch(scenario, separated = 7, overlap = 3.5, weak = 2.5, 5)
  weights <- if (scenario == "unequal_size") 2^(-(seq_len(k) - 1L)) else rep(1, k)
  sizes <- allocate_sizes(n, weights, 5L)
  sds <- if (scenario == "unequal_var") seq(0.5, 2, length.out = k) else rep(1, k)
  angles <- 2 * pi * (seq_len(k) - 1L) / k
  centers <- radius * cbind(cos(angles), sin(angles))
  truth <- rep(seq_len(k), times = sizes)
  x <- matrix(rnorm(length(truth) * p), ncol = p)
  for (j in seq_len(k)) {
    idx <- truth == j
    m <- sum(idx)
    z <- x[idx, 1:2, drop = FALSE] * sds[j]
    if (scenario == "elongated") {
      th <- runif(1L, 0, pi)
      rot <- matrix(c(cos(th), sin(th), -sin(th), cos(th)), 2L)
      z <- (z * rep(c(2.5, 0.5), each = m)) %*% t(rot)
    }
    x[idx, 1:2] <- z + matrix(centers[j, ], m, 2L, byrow = TRUE)
  }
  if (scenario == "rotated") {
    q <- qr.Q(qr(matrix(rnorm(p * p), nrow = p)))
    x <- x %*% q
  }
  colnames(x) <- paste0("x", seq_len(p))
  list(x = x, truth = truth, k = k)
}
