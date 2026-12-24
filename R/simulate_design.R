#' Simulate clustered data with controlled difficulty
#'
#' A flexible generator for benchmark studies. Every difficulty factor is a separate argument,
#' so one factor at a time can be varied (sample size, number of predictors, degree of
#' non-linearity, separation, ...). Clusters live in `d` informative features; the remaining
#' `p - d` features are noise.
#'
#' @param n Exact number of observations, with at least three inliers per cluster.
#' @param p Total number of features (>= 2).
#' @param k Number of clusters (forced to 2 for `"moons"`).
#' @param d Number of informative features for Gaussian-type shapes (the shapes `"bands"`,
#'   `"moons"`, `"rings"` and `"spirals"` use exactly 2 informative features).
#' @param separation Distance between the centres of neighbouring clusters, in units of the
#'   within-cluster standard deviation. About 2 is hard, 4 moderate, 6 or more easy. For the
#'   curved shapes it scales the noise (larger = cleaner).
#' @param shape `"gaussian"` (round linear clusters), `"anisotropic"` (stretched, rotated
#'   linear clusters), `"bands"` (parallel bands with empty gaps), and the non-linear
#'   `"moons"`, `"rings"` (concentric) and `"spirals"`.
#' @param warp Non-linearity of Gaussian-type shapes: 0 keeps the clusters linearly separable;
#'   larger values bend the space (`x2 <- x2 + warp * x1^2 / separation`) so cluster
#'   boundaries become curved.
#' @param imbalance 0 gives equal cluster sizes; larger values make sizes decay
#'   geometrically (`exp(-imbalance * (j - 1))`).
#' @param outlier_frac Share of observations replaced by uniform outliers (true label `NA`).
#' @param noise_sd Standard deviation of the noise features.
#' @param noise_cor Correlation between the noise features (0 to < 1).
#' @param rotate Apply a random rotation to all `p` features, which spreads the signal over
#'   every column.
#' @return A list with `x` (matrix), `truth` (true labels, `NA` for outliers) and `k`.
#' @examples
#' d <- simulate_design(n = 200, p = 20, k = 3, separation = 5, shape = "gaussian")
#' dim(d$x)
#' b <- simulate_design(n = 150, p = 5, shape = "moons")
#' table(b$truth)
#' @export
simulate_design <- function(n = 300L, p = 10L, k = 3L, d = 2L, separation = 4,
                            shape = c("gaussian", "anisotropic", "bands", "moons", "rings", "spirals"),
                            warp = 0, imbalance = 0, outlier_frac = 0, noise_sd = 1,
                            noise_cor = 0, rotate = FALSE) {
  shape <- match.arg(shape)
  n <- positive_integer(n, "n", lower = 6L)
  p <- positive_integer(p, "p", lower = 2L)
  k <- positive_integer(k, "k", lower = 2L)
  d <- positive_integer(d, "d", lower = 2L)
  for (v in c("separation", "outlier_frac", "noise_cor", "imbalance", "warp", "noise_sd"))
    finite_number(get(v), v)
  if (imbalance < 0 || warp < 0 || noise_sd < 0) stop("imbalance, warp and noise_sd must be nonnegative.")
  check_flag(rotate, "rotate")
  if (!is.numeric(separation) || separation <= 0) stop("separation must be > 0.")
  if (outlier_frac < 0 || outlier_frac >= 0.5) stop("outlier_frac must be in [0, 0.5).")
  if (noise_cor < 0 || noise_cor >= 1) stop("noise_cor must be in [0, 1).")
  if (shape == "moons") k <- 2L
  d_eff <- if (shape %in% c("gaussian", "anisotropic")) min(d, p) else 2L

  n_out <- as.integer(round(outlier_frac * n))
  n_in <- n - n_out
  if (k > n_in %/% 3L) stop("Too few inliers for three observations per group.")
  w <- exp(-imbalance * (seq_len(k) - 1L))
  sizes <- allocate_sizes(n_in, w, 3L)
  truth <- rep(seq_len(k), times = sizes)
  m <- length(truth)
  shape_noise <- 4 / separation

  if (shape %in% c("gaussian", "anisotropic")) {
    if (d_eff == 2L) {
      radius <- if (k == 2L) separation / 2 else separation / (2 * sin(pi / k))
      a <- 2 * pi * (seq_len(k) - 1L) / k
      centers <- radius * cbind(cos(a), sin(a))
    } else {
      u <- matrix(rnorm(k * d_eff), k, d_eff)
      centers <- (separation / sqrt(2)) * u / sqrt(rowSums(u^2))
    }
    eps <- matrix(rnorm(m * d_eff), m, d_eff)
    if (shape == "anisotropic") {
      stretch <- diag(c(3, rep(0.8, d_eff - 1L)), nrow = d_eff)
      for (j in seq_len(k)) {
        idx <- truth == j
        q <- qr.Q(qr(matrix(rnorm(d_eff^2), d_eff)))
        eps[idx, ] <- eps[idx, , drop = FALSE] %*% stretch %*% t(q)
      }
    }
    s <- centers[truth, , drop = FALSE] + eps
    if (warp > 0) s[, 2L] <- s[, 2L] + warp * s[, 1L]^2 / separation
  } else if (shape == "bands") {
    s <- cbind(runif(m, -10, 10), (truth - (k + 1) / 2) * separation * 0.65 + rnorm(m, sd = 0.4))
  } else if (shape == "moons") {
    t <- runif(m, 0, pi)
    first <- truth == 1L
    s <- 3 * cbind(ifelse(first, cos(t), 1 - cos(t)), ifelse(first, sin(t), 0.5 - sin(t)))
    s <- s + matrix(rnorm(2L * m, sd = 0.24 * shape_noise), ncol = 2L)
  } else if (shape == "rings") {
    t <- runif(m, 0, 2 * pi)
    r <- 1.5 * truth
    s <- cbind(r * cos(t), r * sin(t)) + matrix(rnorm(2L * m, sd = 0.15 * shape_noise), ncol = 2L)
  } else {  # spirals
    t <- runif(m, 0.15, 1)
    theta <- 3 * pi * t + 2 * pi * (truth - 1L) / k
    s <- 6 * t * cbind(cos(theta), sin(theta)) +
      matrix(rnorm(2L * m, sd = 0.15 * shape_noise), ncol = 2L)
  }

  x <- matrix(0, m, p)
  x[, seq_len(ncol(s))] <- s
  if (p > ncol(s)) {
    q <- p - ncol(s)
    z <- matrix(rnorm(m * q), m, q)
    if (noise_cor > 0) z <- sqrt(1 - noise_cor) * z + sqrt(noise_cor) * rnorm(m)
    x[, ncol(s) + seq_len(q)] <- noise_sd * z
  }
  if (n_out > 0L) {
    lo <- apply(x, 2L, min)
    hi <- apply(x, 2L, max)
    r <- hi - lo
    out <- matrix(vapply(seq_len(p), function(j) runif(n_out, lo[j] - 0.25 * r[j], hi[j] + 0.25 * r[j]),
                         numeric(n_out)), nrow = n_out)
    x <- rbind(x, out)
    truth <- c(truth, rep(NA_integer_, n_out))
  }
  if (rotate) x <- x %*% qr.Q(qr(matrix(rnorm(p * p), p)))
  perm <- sample.int(nrow(x))
  x <- x[perm, , drop = FALSE]
  colnames(x) <- paste0("x", seq_len(p))
  list(x = x, truth = truth[perm], k = k)
}
