# Internal: split search (exact 2D, projection search, SVM and sparse refinement)

# ----------------------------- SVM refinement --------------------------------

# Re-fit the boundary of a split with a linear SVM trained on the labels the
# split induces. A candidate is accepted only if its variance gain stays within
# (1 - tolerance) of the variance-optimal gain; among accepted candidates the
# one with the widest margin wins.
svm_refine_split <- function(centered, split, min_size, cost, iter, tolerance,
                             margin_weight = 0, gain_data = centered) {
  if (!requireNamespace("e1071", quietly = TRUE)) {
    stop("Package 'e1071' is required for svm = TRUE. install.packages('e1071')")
  }
  best <- split
  node_ss <- sum(gain_data^2)   # gain is always measured in the full feature space
  floor_gain <- (1 - tolerance) * split$gain
  current <- split$left
  for (i in seq_len(iter)) {
    if (sum(current) < 1L || sum(!current) < 1L) break
    y <- factor(ifelse(current, "L", "R"), levels = c("L", "R"))
    model <- tryCatch(
      e1071::svm(centered, y, type = "C-classification", kernel = "linear",
                 cost = cost, scale = FALSE),
      error = function(e) NULL)
    if (is.null(model)) break
    w <- drop(t(model$coefs) %*% model$SV)
    rho <- model$rho
    # Orient so that positive decision values mean "left" (robust to sign conventions).
    f <- drop(centered %*% w) - rho
    if (mean(f[current]) < mean(f[!current])) { w <- -w; rho <- -rho }
    norm_w <- sqrt(sum(w^2))
    if (!is.finite(norm_w) || norm_w == 0) break
    normal <- -w / norm_w            # left <=> projection <= threshold
    threshold <- -rho / norm_w
    projection <- drop(centered %*% normal)
    left <- projection <= threshold
    if (sum(left) < min_size || sum(!left) < min_size) break
    gain <- split_gain(gain_data, left)
    margin <- split_margin(projection, left)
    if (gain >= floor_gain && is.finite(margin) && margin > best$margin) {
      p <- ncol(centered)
      spread <- sd(projection)
      if (!is.finite(spread) || spread <= 0) spread <- 1
      balance <- 4 * sum(left) * sum(!left) / length(left)^2
      score <- gain / node_ss + margin_weight * balance * margin / spread
      best <- list(left = left, gain = gain, origin = split$origin,
                   normal = normal, threshold = threshold, margin = margin,
                   score = score, priority = node_ss * score,
                   angle = if (p == 2L) atan2(normal[2L], normal[1L]) %% pi else NA_real_)
    }
    if (identical(left, current)) break   # same partition: margin already updated above
    current <- left
  }
  best
}


# ------------------------- candidate directions ------------------------------

# In 2D the order of projections only changes at normals perpendicular to a
# point pair, so testing one angle between consecutive critical angles is exact.
critical_midpoints <- function(x) {
  unique_points <- unique(x)
  n <- nrow(unique_points)
  if (n < 2L) return(numeric())
  crossings <- unlist(lapply(seq_len(n - 1L), function(i) {
    later <- unique_points[seq.int(i + 1L, n), , drop = FALSE]
    difference <- sweep(later, 2L, unique_points[i, ], "-")
    (atan2(difference[, 2L], difference[, 1L]) + pi / 2) %% pi
  }), use.names = FALSE)
  crossings <- sort(unique(crossings))
  following <- c(crossings[-1L], crossings[1L] + pi)
  sort(unique((crossings + (following - crossings) / 2) %% pi))
}

# ----------------------------- SVM refinement --------------------------------

# Re-fit the boundary of a split with a linear SVM trained on the labels the
# split induces. A candidate is accepted only if its variance gain stays within
# (1 - tolerance) of the variance-optimal gain; among accepted candidates the
# one with the widest margin wins.
svm_refine_split <- function(centered, split, min_size, cost, iter, tolerance,
                             margin_weight = 0, gain_data = centered) {
  if (!requireNamespace("e1071", quietly = TRUE)) {
    stop("Package 'e1071' is required for svm = TRUE. install.packages('e1071')")
  }
  best <- split
  node_ss <- sum(gain_data^2)   # gain is always measured in the full feature space
  floor_gain <- (1 - tolerance) * split$gain
  current <- split$left
  for (i in seq_len(iter)) {
    if (sum(current) < 1L || sum(!current) < 1L) break
    y <- factor(ifelse(current, "L", "R"), levels = c("L", "R"))
    model <- tryCatch(
      e1071::svm(centered, y, type = "C-classification", kernel = "linear",
                 cost = cost, scale = FALSE),
      error = function(e) NULL)
    if (is.null(model)) break
    w <- drop(t(model$coefs) %*% model$SV)
    rho <- model$rho
    # Orient so that positive decision values mean "left" (robust to sign conventions).
    f <- drop(centered %*% w) - rho
    if (mean(f[current]) < mean(f[!current])) { w <- -w; rho <- -rho }
    norm_w <- sqrt(sum(w^2))
    if (!is.finite(norm_w) || norm_w == 0) break
    normal <- -w / norm_w            # left <=> projection <= threshold
    threshold <- -rho / norm_w
    projection <- drop(centered %*% normal)
    left <- projection <= threshold
    if (sum(left) < min_size || sum(!left) < min_size) break
    gain <- split_gain(gain_data, left)
    margin <- split_margin(projection, left)
    if (gain >= floor_gain && is.finite(margin) && margin > best$margin) {
      p <- ncol(centered)
      spread <- sd(projection)
      if (!is.finite(spread) || spread <= 0) spread <- 1
      balance <- 4 * sum(left) * sum(!left) / length(left)^2
      score <- gain / node_ss + margin_weight * balance * margin / spread
      best <- list(left = left, gain = gain, origin = split$origin,
                   normal = normal, threshold = threshold, margin = margin,
                   score = score, priority = node_ss * score,
                   angle = if (p == 2L) atan2(normal[2L], normal[1L]) %% pi else NA_real_)
    }
    if (identical(left, current)) break   # same partition: margin already updated above
    current <- left
  }
  best
}

# ------------------------------ best split -----------------------------------

# Evaluate every threshold along one direction in a single pass (cumulative sums).
# score = variance gain / node SS  +  margin_weight * balance * (gap at the cut / spread of projection).
# margin_weight = 0 gives the pure variance criterion. `priority` (= node SS * score) is
# on the scale of an absolute variance gain, so leaves can be compared with each other.
scan_direction <- function(centered, normal, min_size, margin_weight = 0) {
  n <- nrow(centered)
  p <- ncol(centered)
  projection <- drop(centered %*% normal)
  ordered <- order(projection, method = "radix")
  values <- projection[ordered]
  cuts <- seq.int(min_size, n - min_size)
  eligible <- cuts[values[cuts] < values[cuts + 1L]]
  if (length(eligible) == 0L) return(NULL)
  cumulative <- matrix(apply(centered[ordered, , drop = FALSE], 2L, cumsum), nrow = n)
  left_sum <- cumulative[eligible, , drop = FALSE]
  right_sum <- sweep(-left_sum, 2L, cumulative[n, ], "+")
  right_n <- n - eligible
  difference <- left_sum / eligible - right_sum / right_n
  gain <- (eligible / n) * right_n * rowSums(difference^2)
  node_ss <- sum(centered^2)
  score <- if (node_ss > 0) gain / node_ss else gain
  if (margin_weight > 0) {
    gaps <- values[eligible + 1L] - values[eligible]
    spread <- sd(projection)
    if (!is.finite(spread) || spread <= 0) spread <- 1
    # Balance factor 4 * nL * nR / n^2 is 1 for an even split and ~0 when only a few points
    # are cut off, so gaps in the sparse tails of the data (always large) earn no reward.
    balance <- 4 * eligible * right_n / n^2
    score <- score + margin_weight * balance * gaps / spread
  }
  winner <- which.max(score)
  cut <- eligible[winner]
  low <- values[cut]
  high <- values[cut + 1L]
  threshold <- low + (high - low) / 2
  if (threshold >= high) threshold <- low   # guard against rounding
  list(left = projection <= threshold, gain = gain[winner], normal = normal,
       threshold = threshold, margin = high - low,
       score = score[winner], priority = node_ss * score[winner],
       angle = if (p == 2L) atan2(normal[2L], normal[1L]) %% pi else NA_real_)
}

# Sparse split: keep only the s most important features of the direction (smallest s whose
# score stays within `tolerance` of the dense split), re-aiming the direction inside the support.
sparsify_split <- function(centered, split, min_size, margin_weight, tolerance,
                           refit_iter = 5L) {
  p <- ncol(centered)
  floor_score <- (1 - tolerance) * split$score
  sizes <- sort(unique(pmax(1L, pmin(p, c(1:5, round(p * c(0.1, 0.2, 0.35, 0.5, 0.75)))))))
  sizes <- sizes[sizes < p]
  rank_order <- order(abs(split$normal), decreasing = TRUE)
  for (s in sizes) {
    support <- sort(rank_order[seq_len(s)])
    v <- numeric(p)
    v[support] <- split$normal[support]
    nv <- sqrt(sum(v^2))
    if (nv == 0) next
    cand <- scan_direction(centered, v / nv, min_size, margin_weight)
    if (is.null(cand)) next
    for (iteration in seq_len(refit_iter)) {
      d <- numeric(p)
      d[support] <- colMeans(centered[cand$left, support, drop = FALSE]) -
        colMeans(centered[!cand$left, support, drop = FALSE])
      nd <- sqrt(sum(d^2))
      if (!is.finite(nd) || nd == 0) break
      nxt <- scan_direction(centered, d / nd, min_size, margin_weight)
      if (is.null(nxt) || nxt$score <= cand$score * (1 + 1e-10)) break
      cand <- nxt
    }
    if (cand$score >= floor_score) return(list(split = cand, support = support))
  }
  list(split = split, support = which(abs(split$normal) > 1e-12))
}

best_linear_split <- function(x, min_size, directions, search, n_pc, n_random,
                              svm = FALSE, svm_cost = 10, svm_tol = 0.05,
                              svm_iter = 5L, refine_iter = 10L,
                              margin_weight = 0, sparse = FALSE, sparse_tol = 0.05) {
  n <- nrow(x)
  if (n < 2 * min_size || nrow(unique(x)) < 2L) return(NULL)

  origin <- colMeans(x)
  centered <- sweep(x, 2L, origin, "-")
  p <- ncol(x)
  if (search == "exact") {
    angles <- critical_midpoints(centered)
    normals <- rbind(cos(angles), sin(angles))
  } else if (search == "grid") {
    normals <- rbind(cos(directions), sin(directions))
  } else {
    candidates <- list()
    if ("axes" %in% directions) candidates$axes <- diag(p)
    if ("pca" %in% directions && n_pc > 0L) {
      rank <- min(n_pc, p, n - 1L)
      candidates$pca <- svd(centered, nu = 0L, nv = rank)$v
    }
    if ("kmeans" %in% directions && n >= 3L) {
      km <- tryCatch(suppressWarnings(kmeans(centered, 2L, nstart = 3L)),
                     error = function(e) NULL)
      if (!is.null(km)) {
        d <- km$centers[1L, ] - km$centers[2L, ]
        nd <- sqrt(sum(d^2))
        if (nd > 0) candidates$kmeans <- matrix(d / nd, ncol = 1L)
      }
    }
    if ("random" %in% directions && n_random > 0L) {
      random <- matrix(rnorm(p * n_random), nrow = p)
      candidates$random <- sweep(random, 2L, sqrt(colSums(random^2)), "/")
    }
    normals <- do.call(cbind, candidates)
  }
  normals <- normals[, colSums(normals^2) > 0, drop = FALSE]

  best <- NULL
  for (direction in seq_len(ncol(normals))) {
    candidate <- scan_direction(centered, normals[, direction], min_size, margin_weight)
    if (!is.null(candidate) && (is.null(best) || candidate$score > best$score)) {
      best <- candidate
    }
  }
  if (is.null(best)) return(NULL)

  # Hill-climb the direction: re-aim the normal along the difference of the two
  # side means and re-optimise the threshold, while the variance gain improves.
  # (Exact / grid searches are already optimal in 2D, so they skip this.)
  if (search == "projection" && refine_iter > 0L) {
    for (iteration in seq_len(refine_iter)) {
      d <- colMeans(centered[best$left, , drop = FALSE]) -
        colMeans(centered[!best$left, , drop = FALSE])
      nd <- sqrt(sum(d^2))
      if (!is.finite(nd) || nd == 0) break
      candidate <- scan_direction(centered, d / nd, min_size, margin_weight)
      if (is.null(candidate) || candidate$score <= best$score * (1 + 1e-10)) break
      best <- candidate
    }
  }
  support <- NULL
  if (sparse && p > 2L) {
    sp <- sparsify_split(centered, best, min_size, margin_weight, sparse_tol)
    best <- sp$split
    support <- sp$support
  }
  best$origin <- origin
  if (svm) {
    if (is.null(support)) {
      best <- svm_refine_split(centered, best, min_size, svm_cost, svm_iter, svm_tol,
                               margin_weight)
    } else {
      # SVM refit restricted to the sparse support, gain still measured on all features
      sub_split <- best
      sub_split$normal <- best$normal[support]
      refined <- svm_refine_split(centered[, support, drop = FALSE], sub_split, min_size,
                                  svm_cost, svm_iter, svm_tol, margin_weight,
                                  gain_data = centered)
      full <- numeric(p)
      full[support] <- refined$normal
      refined$normal <- full
      refined$angle <- if (p == 2L) atan2(full[2L], full[1L]) %% pi else NA_real_
      best <- refined
    }
  }
  best
}

