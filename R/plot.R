# Plotting

# ------------------------------ plotting (2D) --------------------------------

# Which points of x fall inside the region of node `id`?
reaches_node <- function(fit, x, id) {
  ok <- rep(TRUE, nrow(x))
  while (id != 1L) {
    parent <- fit$parent_of[id]
    node <- fit$nodes[[parent]]
    left <- drop(sweep(x, 2L, node$origin, "-") %*% node$normal) <= node$threshold
    ok <- ok & if (fit$side_of[id] == 1L) left else !left
    id <- parent
  }
  ok
}

#' Plot clusters and separating lines (2 features)
#' @param fit An object returned by [fit_recursive_linear()].
#' @param x The two-column data matrix used for the fit.
#' @param truth Optional true labels, shown as point symbols.
#' @param main Plot title.
#' @param show_labels Draw a legend.
#' @return `fit`, invisibly.
#' @export
plot_recursive_linear <- function(fit, x, truth = NULL, main = NULL, show_labels = TRUE) {
  z <- model_space(fit, x)
  if (ncol(z) != 2L) stop("plot_recursive_linear needs exactly two features.")
  cl <- predict(fit, x)
  if (!is.null(truth) && length(truth) != nrow(z)) stop("Supply one label per row.")
  pch <- if (is.null(truth)) 19 else 15 + as.integer(factor(truth)) %% 10
  rng <- apply(z, 2L, range)
  pad <- 0.05 * (rng[2L, ] - rng[1L, ])
  if (is.null(main)) {
    main <- sprintf("Linear recursive splitting (k = %d%s)", fit$achieved_k,
                    if (isTRUE(fit$svm)) ", SVM-refined" else "")
  }
  axes <- colnames(z)
  if (!is.null(fit$scaling)) axes <- paste(axes, "(standardized)")
  plot(z, col = cl + 1L, pch = pch, xlab = axes[1L], ylab = axes[2L], main = main,
       xlim = rng[, 1L] + c(-1, 1) * pad[1L], ylim = rng[, 2L] + c(-1, 1) * pad[2L])
  reach_span <- sqrt(sum((rng[2L, ] - rng[1L, ])^2))
  s <- seq(-reach_span, reach_span, length.out = 600L)
  for (id in which(!vapply(fit$nodes, is.null, logical(1L)))) {
    node <- fit$nodes[[id]]
    direction <- c(-node$normal[2L], node$normal[1L])
    base <- node$origin + node$threshold * node$normal
    pts <- cbind(base[1L] + s * direction[1L], base[2L] + s * direction[2L])
    inside <- reaches_node(fit, pts, id) &
      pts[, 1L] >= rng[1L, 1L] - pad[1L] & pts[, 1L] <= rng[2L, 1L] + pad[1L] &
      pts[, 2L] >= rng[1L, 2L] - pad[2L] & pts[, 2L] <= rng[2L, 2L] + pad[2L]
    pts[!inside, ] <- NA
    lines(pts, lty = 2, lwd = 2)
  }
  points(fit$centers, pch = 4, cex = 2, lwd = 3)
  if (show_labels) {
    legend("topright", legend = paste("Cluster", seq_len(fit$achieved_k)),
           col = seq_len(fit$achieved_k) + 1L, pch = 19, bty = "n", cex = 0.8)
  }
  invisible(fit)
}

