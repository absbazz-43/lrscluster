# Tools that explain a fitted model in plain language (for beginners and for reports).

#' Split rules in plain language
#'
#' Translates every split of an LRS fit into a rule written with the original feature names
#' and units (also when the model was fitted with `standardize = TRUE`).
#' @param fit An object returned by [fit_recursive_linear()].
#' @param digits Significant digits shown for the coefficients.
#' @param max_terms Maximum number of features written out per rule (largest weights first).
#' @return A data frame with one row per split: `step`, `node`, `rule`, the number of points
#'   going `left_size`/`right_size`, the `variance_gain`, the empty-gap `margin` and
#'   `features_used`. A point goes LEFT when the rule is TRUE.
#' @examples
#' fit <- fit_recursive_linear(iris[, 1:4], k = 3, min_size = 3, standardize = TRUE)
#' explain_splits(fit)
#' @export
explain_splits <- function(fit, digits = 3L, max_terms = 4L) {
  h <- fit$split_history
  if (is.null(h) || !nrow(h)) return(data.frame())
  first <- fit$nodes[[h$parent[1L]]]
  fn <- fit$feature_names
  if (is.null(fn)) fn <- paste0("x", seq_along(first$normal))
  rule <- character(nrow(h))
  used <- integer(nrow(h))
  for (s in seq_len(nrow(h))) {
    node <- fit$nodes[[h$parent[s]]]
    w <- node$normal
    thr <- node$threshold + sum(w * node$origin)
    if (!is.null(fit$scaling)) {          # convert back to the original units
      thr <- thr + sum(w * fit$scaling$center / fit$scaling$scale)
      w <- w / fit$scaling$scale
    }
    keep <- which(w != 0)
    keep <- keep[order(abs(w[keep]), decreasing = TRUE)]
    shown <- keep[seq_len(min(max_terms, length(keep)))]
    coef_txt <- formatC(abs(w[shown]), digits = digits, format = "g")
    sign_txt <- ifelse(w[shown] < 0, "-", "+")
    txt <- paste0(sign_txt, " ", coef_txt, "*", fn[shown], collapse = " ")
    txt <- sub("^\\+ ", "", txt)
    if (length(keep) > length(shown)) txt <- paste(txt, "+ ...")
    rule[s] <- sprintf("%s <= %s", txt, formatC(thr, digits = digits + 1L, format = "g"))
    used[s] <- length(keep)
  }
  data.frame(step = h$step, node = h$parent, rule = rule, left_size = h$left_size,
             right_size = h$right_size, variance_gain = h$gain, margin = h$margin,
             features_used = used, stringsAsFactors = FALSE)
}

#' Describe the clusters: sizes and feature profile
#'
#' @param fit A fit with a `cluster` component (from [fit_recursive_linear()] or [lrs_parallel()]).
#' @param x The data the model was fitted on (original units).
#' @param type `"means"` gives the mean of every feature per cluster; `"standardized"` gives
#'   how many standard deviations each cluster mean lies above (+) or below (-) the overall
#'   mean, which shows what makes each cluster distinctive.
#' @return A data frame with `cluster`, `size`, `share` and one column per feature.
#' @examples
#' fit <- fit_recursive_linear(iris[, 1:4], k = 3, min_size = 3, standardize = TRUE)
#' cluster_profile(fit, iris[, 1:4], "standardized")
#' @export
cluster_profile <- function(fit, x, type = c("means", "standardized")) {
  type <- match.arg(type)
  x <- aligned_features(fit, x)
  labels <- fit$cluster
  if (nrow(x) != length(labels)) stop("x must be the data the model was fitted on.")
  ids <- sort(unique(labels))
  means <- do.call(rbind, lapply(ids, function(j) colMeans(x[labels == j, , drop = FALSE])))
  if (type == "standardized") {
    sds <- apply(x, 2L, sd)
    sds[!is.finite(sds) | sds == 0] <- 1
    means <- sweep(sweep(means, 2L, colMeans(x), "-"), 2L, sds, "/")
  }
  size <- as.integer(table(factor(labels, levels = ids)))
  data.frame(cluster = ids, size = size, share = round(size / length(labels), 3),
             round(means, 3), check.names = FALSE)
}

#' Summary of an LRS fit
#' @param object An object returned by [fit_recursive_linear()].
#' @param ... Unused.
#' @return The table of split rules (see [explain_splits()]), invisibly.
#' @export
summary.recursive_linear <- function(object, ...) {
  cat(sprintf("LRS fit with %d clusters; %.1f%% of the total variance lies between clusters.\n",
              object$achieved_k, 100 * variance_ratio(object$betweenss, object$totss)))
  cat("Cluster sizes:", paste(table(object$cluster), collapse = ", "), "\n\n")
  if (!is.null(object$selection_table)) {
    cat("Node decisions (NA p_value with draws > 0 means early stopping, see bounds)\n")
    print(object$selection_table, row.names=FALSE, digits=4)
    if (object$cap_reached) cat("Candidate branches remain at the cluster limit.\n")
  }
  rules <- explain_splits(object)
  if (nrow(rules)) {
    cat("Split rules, in the order they were made (a point goes LEFT when the rule is TRUE):\n")
    for (i in seq_len(nrow(rules))) {
      cat(sprintf("  %d. %s   [left %d / right %d points]\n", rules$step[i], rules$rule[i],
                  rules$left_size[i], rules$right_size[i]))
    }
  }
  invisible(rules)
}

#' One-call analysis report (for beginners)
#'
#' Standardises the data, optionally chooses the number of clusters, fits LRS, and prints the
#' split rules, a cluster profile, quality metrics and plain-language warnings.
#' @param x Numeric matrix or data frame (no missing values).
#' @param k Integer, "auto" for recursive tests, or NULL for silhouette.
#' @param k_max Largest k considered when `k` is `NULL`.
#' @param truth Optional true labels, used only to report ARI and NMI.
#' @param standardize Put all features on the same scale first (recommended).
#' @param min_size Minimum points per side of a cut. Default: 2% of the rows, at least 3.
#' @param margin_weight See [fit_recursive_linear()]; keep 0 unless you expect empty gaps
#'   between clusters.
#' @param verbose Print the report.
#' @param ... Further arguments for [fit_recursive_linear()].
#' @return Invisibly, a list with `k`, `fit`, `rules`, `profile`, `metrics`, `selection`
#'   and `notes`.
#' @examples
#' res <- lrs_report(iris[, 1:4], k = 3, truth = as.integer(iris$Species))
#' @export
lrs_report <- function(x, k = NULL, k_max = 8L, truth = NULL, standardize = TRUE,
                       min_size = NULL, margin_weight = 0, verbose = TRUE, ...) {
  n <- nrow(as_features(x))
  automatic <- identical(k,"auto")
  if (automatic && missing(margin_weight)) margin_weight <- 10
  if (automatic && missing(standardize)) standardize <- FALSE
  if (!automatic && is.null(min_size)) min_size <- min(n, max(3L, as.integer(floor(0.02 * n))))
  say <- function(...) if (verbose) cat(..., sep = "")

  selection <- NULL
  if (automatic) {
    selection <- select_k(x,k_max,"auto",min_size=min_size,standardize=standardize,
                          margin_weight=margin_weight,...)
    k <- selection$k
    fit <- selection$selected_fit
    say("Selected ", k, " clusters by recursive testing.\n")
  } else if (is.null(k)) {
    selection <- select_k(x, k_max = k_max, criterion = "silhouette", min_size = min_size,
                          standardize = standardize, margin_weight = margin_weight, ...)
    k <- selection$k
    fit <- selection$selected_fit
    if (k == 1L) say("No valid silhouette partition. Returning one cluster.\n")
    else say("Selected ", k, " clusters by mean silhouette.\n")
  } else {
    fit <- fit_recursive_linear(x, k, min_size = min_size, standardize = standardize,
                                margin_weight = margin_weight, ...)
  }
  z <- model_space(fit, x)
  rules <- explain_splits(fit)
  profile <- cluster_profile(fit, x, "standardized")
  metrics <- evaluate_clustering(z, fit$cluster, truth)

  notes <- character()
  if (isTRUE(fit$cap_reached)) notes <- c(notes,"The cluster cap was reached. Check a larger k_max.")
  small <- which(table(fit$cluster) < 0.05 * n)
  if (length(small)) {
    notes <- c(notes, sprintf(paste0("Cluster(s) %s hold under 5%% of the data and may be ",
                                     "outliers. Try a larger min_size."),
                              paste(small, collapse = ", ")))
  }
  if (!is.na(metrics$silhouette) && metrics$silhouette < 0.25) {
    notes <- c(notes, paste0("The average silhouette is below 0.25: the cluster structure is ",
                             "weak, so treat the groups with caution."))
  }
  if (fit$achieved_k < k) {
    notes <- c(notes, sprintf("Only %d of the %d requested clusters were possible.",
                              fit$achieved_k, k))
  }

  if (verbose) {
    cat(sprintf("LRS with %d clusters; %.1f%% of the variance lies between clusters.\n\n",
                fit$achieved_k, 100 * variance_ratio(fit$betweenss, fit$totss)))
    cat("Split rules (a point goes LEFT when the rule is TRUE):\n")
    for (i in seq_len(nrow(rules))) {
      cat(sprintf("  %d. %s   [left %d / right %d]\n", rules$step[i], rules$rule[i],
                  rules$left_size[i], rules$right_size[i]))
    }
    cat("\nCluster profile (feature means as standard deviations above/below the overall mean):\n")
    print(profile, row.names = FALSE)
    cat("\nQuality:\n")
    print(metrics, row.names = FALSE, digits = 3)
    if (length(notes)) cat("\nNotes:\n", paste0("  - ", notes, "\n"), sep = "")
  }
  invisible(list(k = fit$achieved_k, requested_k = k, fit = fit, rules = rules, profile = profile, metrics = metrics,
                 selection = selection, notes = notes))
}
