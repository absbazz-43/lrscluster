# =============================================================================
# Experiment suite for Linear Recursive Splitting (LRS)
#
# Requires the lrsclust package (devtools::load_all(".") or install it), then:
#   Rscript lrs_experiments.R --quick     # a few minutes, sanity check
#   Rscript lrs_experiments.R --full      # long run (use for the paper)
# or inside R:
#   source("lrs_experiments.R"); out <- run_full_study(quick = TRUE)
#
# Studies:
#   1. Main benchmark: 8 data scenarios x dimensions x k x repetitions, 7 methods
#      metrics: WSS, WSS gap to best method, ARI, NMI, silhouette, Davies-Bouldin,
#      time, and out-of-sample ARI (train/test split)
#   2. Paired statistical tests (Wilcoxon + Holm), win/tie/loss, mean ranks, Friedman
#   3. Stability to random initialisation
#   4. Computational scaling (time vs n)
#   5. SVM trade-off (variance loss vs margin gain)
#   6. Real datasets (iris, faithful, USArrests)
# Everything is written to CSV/PNG in the output directory.
# The study reports wins AND losses; it does not assume LRS is better.
# =============================================================================

if (!"package:lrsclust" %in% search()) library(lrsclust)   # load_all() also works
gen_data <- simulate_clusters   # data generator now lives in the package
.lrs_env <- new.env()
.lrs_env$errors <- list()

has_svm <- function() requireNamespace("e1071", quietly = TRUE)

# Hook for external competitors; replaced when external_methods.R is sourced.
if (!exists("fit_external")) fit_external <- function(name, x, k, ...) NULL

default_methods <- function() {
  c("LRS", if (has_svm()) "LRS_SVM", "LRS_margin", "LRS_sparse",
    if (has_svm()) "LRS_full", "LRS_parallel", "LRS_parallel_margin", "LRS_Lloyd",
    "kmeans_1start", "kmeans_pp", "bisecting", "ward")
}

method_palette <- c(LRS = "#1f77b4", LRS_SVM = "#17becf", LRS_Lloyd = "#2ca02c",
                    kmeans_1start = "#ff7f0e", kmeans_pp = "#d62728",
                    bisecting = "#9467bd", ward = "#8c564b",
                    LRS_margin = "#e377c2", LRS_sparse = "#bcbd22", LRS_full = "#7f7f7f",
                    LRS_parallel = "#aec7e8", LRS_parallel_margin = "#ff9896")

all_scenarios <- c("separated", "overlap", "unequal_size", "unequal_var",
                   "elongated", "rotated", "bands", "moons", "rings")

# -------------------------------- methods ------------------------------------

nearest_center <- function(newx, centers) {
  d <- sapply(seq_len(nrow(centers)), function(j) {
    rowSums(sweep(newx, 2L, centers[j, ], "-")^2)
  })
  if (is.null(dim(d))) d <- matrix(d, nrow = nrow(newx))
  max.col(-d, ties.method = "first")
}

# Average share of each split direction's weight that falls on the first two (signal)
# features; 1 means the splits ignore all noise features. Only meaningful for scenarios
# whose signal lives in features 1-2 (not "rotated").
signal_weight_of <- function(f) {
  ids <- which(!vapply(f$nodes, is.null, logical(1L)))
  if (!length(ids)) return(NA_real_)
  mean(vapply(ids, function(i) sum(f$nodes[[i]]$normal[1:2]^2), numeric(1L)))
}

# Chosen from the margin-weight study (weights 3-10 recovered gap-separated bands without
# hurting overlap/separated data). Validate on a new seed (run_full_study(seed = ...)).
default_margin_weight <- 10

lrs_wrap <- function(f) list(cluster = f$cluster, predict = function(nx) predict(f, nx),
                             signal_weight = signal_weight_of(f))
center_wrap <- function(cluster, centers) {
  list(cluster = cluster, predict = function(nx) nearest_center(nx, centers))
}

# Returns list(cluster, predict, seconds) or NULL on failure.
# Methods: LRS (variance cuts), LRS_SVM (+ max-margin refit), LRS_Lloyd (+ k-means
# polishing), kmeans_1start (one random start), kmeans_pp (k-means++, `starts`
# restarts), bisecting (bisecting k-means), ward (Ward.D2 hierarchical).
fit_method <- function(name, x, k, starts = 10L, lrs_args = list(), stop_on_error = FALSE) {
  t0 <- proc.time()[["elapsed"]]
  out <- tryCatch(suppressWarnings({
    switch(name,
      LRS = lrs_wrap(do.call(fit_recursive_linear, c(list(x = x, k = k), lrs_args))),
      LRS_SVM = lrs_wrap(do.call(fit_recursive_linear,
                                 c(list(x = x, k = k), lrs_args, list(svm = TRUE)))),
      LRS_margin = lrs_wrap(do.call(fit_recursive_linear,
                                    c(list(x = x, k = k), lrs_args,
                                      list(margin_weight = default_margin_weight)))),
      LRS_sparse = lrs_wrap(do.call(fit_recursive_linear,
                                    c(list(x = x, k = k), lrs_args, list(sparse = TRUE)))),
      LRS_full = lrs_wrap(do.call(fit_recursive_linear,
                                  c(list(x = x, k = k), lrs_args,
                                    list(margin_weight = default_margin_weight,
                                         sparse = TRUE, svm = TRUE)))),
      LRS_parallel = {
        f <- do.call(lrs_parallel, c(list(x = x, k = k), lrs_args[intersect(names(lrs_args), "min_size")]))
        list(cluster = f$cluster, predict = function(nx) predict(f, nx))
      },
      LRS_parallel_margin = {
        f <- do.call(lrs_parallel, c(list(x = x, k = k, margin_weight = default_margin_weight),
                                     lrs_args[intersect(names(lrs_args), "min_size")]))
        list(cluster = f$cluster, predict = function(nx) predict(f, nx))
      },
      LRS_Lloyd = {
        f <- do.call(fit_recursive_linear, c(list(x = x, k = k), lrs_args))
        km <- refine_with_kmeans(f, x)
        if (is.null(km)) lrs_wrap(f) else center_wrap(km$cluster, km$centers)
      },
      kmeans_1start = {
        km <- kmeans(x, k, nstart = 1L, iter.max = 100L)
        center_wrap(km$cluster, km$centers)
      },
      kmeans_pp = {
        km <- kmeans_plus_plus(x, k, starts)
        if (is.null(km)) NULL else center_wrap(km$cluster, km$centers)
      },
      bisecting = {
        f <- fit_bisecting_kmeans(x, k, starts)
        center_wrap(f$cluster, f$centers)
      },
      ward = {
        cl <- cutree(hclust(dist(x), method = "ward.D2"), k = k)
        ctr <- do.call(rbind, lapply(seq_len(k), function(j) {
          colMeans(x[cl == j, , drop = FALSE])
        }))
        center_wrap(cl, ctr)
      },
      fit_external(name, x, k))
  }), error = function(e) {
    if (stop_on_error) stop(e)
    .lrs_env$errors[[name]] <- conditionMessage(e)
    NULL
  })
  if (!is.null(out)) {
    out$seconds <- proc.time()[["elapsed"]] - t0
  } else if (is.null(.lrs_env$errors[[name]])) {
    .lrs_env$errors[[name]] <- "returned NULL (unknown method name, missing package or no valid fit)"
  }
  out
}

# ------------------------------ main benchmark -------------------------------

# One dataset: fit on a random half (train), evaluate train metrics and the
# out-of-sample ARI of the learned rule on the other half (test).
evaluate_methods <- function(data, methods, starts, lrs_args, train_frac = 0.5) {
  n <- nrow(data$x)
  idx <- sample.int(n, floor(n * train_frac))
  xtr <- data$x[idx, , drop = FALSE]; xte <- data$x[-idx, , drop = FALSE]
  ytr <- data$truth[idx];             yte <- data$truth[-idx]
  rows <- lapply(methods, function(m) {
    fit <- fit_method(m, xtr, data$k, starts, lrs_args)
    if (is.null(fit)) {
      return(data.frame(method = m, achieved_k = NA_integer_, within_ss = NA_real_,
                        silhouette = NA_real_, davies_bouldin = NA_real_, ari = NA_real_,
                        nmi = NA_real_, test_ari = NA_real_, seconds = NA_real_,
                        signal_weight = NA_real_, noise_frac = NA_real_))
    }
    ev <- evaluate_clustering(xtr, fit$cluster, ytr)
    test_ari <- tryCatch(adjusted_rand(yte, fit$predict(xte)), error = function(e) NA_real_)
    data.frame(method = m, achieved_k = ev$k, within_ss = ev$within_ss,
               silhouette = ev$silhouette, davies_bouldin = ev$davies_bouldin,
               ari = ev$ari, nmi = ev$nmi, test_ari = test_ari, seconds = fit$seconds,
               signal_weight = if (is.null(fit$signal_weight)) NA_real_ else fit$signal_weight,
               noise_frac = if (is.null(fit$noise_frac)) NA_real_ else fit$noise_frac)
  })
  res <- do.call(rbind, rows)
  best <- suppressWarnings(min(res$within_ss, na.rm = TRUE))
  res$wss_gap <- if (is.finite(best) && best > 0) 100 * (res$within_ss - best) / best else NA_real_
  res
}

run_study <- function(scenarios, p_values, k_values, n, reps,
                      methods = default_methods(), starts = 10L,
                      lrs_args = list(min_size = 3L), verbose = TRUE) {
  design <- expand.grid(scenario = scenarios, p = p_values, k = k_values,
                        rep = seq_len(reps), stringsAsFactors = FALSE)
  # moons / rings always have k = 2, so keep only one k for them
  keep <- !(design$scenario %in% c("moons", "rings")) | design$k == k_values[1L]
  design <- design[keep, , drop = FALSE]
  out <- vector("list", nrow(design))
  for (i in seq_len(nrow(design))) {
    s <- design[i, ]
    if (verbose && (i %% 10L == 1L || i == nrow(design))) {
      message(sprintf("  benchmark %d / %d (%s, p=%d, k=%d)", i, nrow(design),
                      s$scenario, s$p, s$k))
    }
    d <- gen_data(s$scenario, n, s$p, s$k)
    res <- evaluate_methods(d, methods, starts, lrs_args)
    res$scenario <- s$scenario; res$p <- s$p; res$k <- d$k; res$rep <- s$rep
    res$case <- sprintf("%s|p%d|k%d|r%d", s$scenario, s$p, d$k, s$rep)
    out[[i]] <- res
  }
  results <- do.call(rbind, out)
  rownames(results) <- NULL
  results
}

# ------------------------------- statistics ----------------------------------

# Paired comparison of focus methods vs every other method on the same datasets.
# mean_diff > 0 always means the focus method is better.
paired_comparison <- function(results, focus, metric, higher_better, tol = 1e-9) {
  rows <- list()
  for (sc in unique(results$scenario)) {
    sub <- results[results$scenario == sc, ]
    wide <- tapply(sub[[metric]], list(sub$case, sub$method), mean)
    for (f in intersect(focus, colnames(wide))) {
      for (b in setdiff(colnames(wide), f)) {
        a <- wide[, f]; bb <- wide[, b]
        ok <- is.finite(a) & is.finite(bb)
        if (sum(ok) < 3L) next
        d <- a[ok] - bb[ok]
        if (!higher_better) d <- -d
        pval <- tryCatch(suppressWarnings(wilcox.test(d, exact = FALSE)$p.value),
                         error = function(e) NA_real_)
        rows[[length(rows) + 1L]] <- data.frame(
          scenario = sc, metric = metric, focus = f, baseline = b, n_cases = sum(ok),
          mean_diff = mean(d), wins = sum(d > tol), ties = sum(abs(d) <= tol),
          losses = sum(d < -tol), p_value = pval)
      }
    }
  }
  if (!length(rows)) return(NULL)
  tab <- do.call(rbind, rows)
  tab$p_holm <- p.adjust(tab$p_value, method = "holm")
  tab
}

mean_ranks <- function(results, metric, higher_better) {
  wide <- tapply(results[[metric]], list(results$case, results$method), mean)
  ranks <- t(apply(wide, 1L, function(v) {
    rank(if (higher_better) -v else v, ties.method = "average", na.last = "keep")
  }))
  colMeans(ranks, na.rm = TRUE)
}

print_summary <- function(results) {
  metrics <- c("ari", "test_ari", "wss_gap", "silhouette", "signal_weight", "seconds")
  for (metric in metrics) {
    tab <- tapply(results[[metric]], list(results$scenario, results$method),
                  function(v) mean(v, na.rm = TRUE))
    cat(sprintf("\nMean %s (rows = scenario, columns = method)\n", metric))
    print(round(tab, 3))
  }
  cat("\nMean rank over all datasets (1 = best):\n")
  cat(" ARI     :\n"); print(round(sort(mean_ranks(results, "ari", TRUE)), 2))
  cat(" WSS gap :\n"); print(round(sort(mean_ranks(results, "wss_gap", FALSE)), 2))
  wide <- tapply(results$ari, list(results$case, results$method), mean)
  wide <- wide[complete.cases(wide), , drop = FALSE]
  if (nrow(wide) > 5L && ncol(wide) > 2L) {
    ft <- tryCatch(friedman.test(as.matrix(wide)), error = function(e) NULL)
    if (!is.null(ft)) {
      cat(sprintf("\nFriedman test on ARI across methods: chi2 = %.2f, p = %.3g\n",
                  ft$statistic, ft$p.value))
    }
  }
}

# ------------------------------ other studies --------------------------------

stability_study <- function(scenarios, p_values = c(2L, 10L), k = 4L, n = 200L,
                            datasets = 5L, runs = 10L, methods = default_methods(),
                            starts = 10L, lrs_args = list(min_size = 3L)) {
  rows <- list()
  for (sc in scenarios) for (p in p_values) for (ds in seq_len(datasets)) {
    d <- gen_data(sc, n, p, k)
    for (m in methods) {
      fits <- lapply(seq_len(runs), function(i) fit_method(m, d$x, d$k, starts, lrs_args))
      ok <- !vapply(fits, is.null, logical(1L))
      if (sum(ok) < 2L) next
      labs <- lapply(fits[ok], "[[", "cluster")
      pairs <- combn(length(labs), 2L)
      ari <- apply(pairs, 2L, function(ix) adjusted_rand(labs[[ix[1L]]], labs[[ix[2L]]]))
      wss <- vapply(labs, function(l) within_ss(d$x, l), numeric(1L))
      rows[[length(rows) + 1L]] <- data.frame(
        scenario = sc, p = p, setting = paste0(sc, " p=", p), dataset = ds, method = m,
        mean_pairwise_ari = mean(ari), wss_cv = sd(wss) / mean(wss))
    }
  }
  do.call(rbind, rows)
}

scaling_study <- function(n_values = c(200L, 500L, 1000L, 2000L), p = 10L, k = 4L,
                          methods = c("LRS", if (has_svm()) "LRS_SVM", "LRS_Lloyd",
                                      "kmeans_pp", "kmeans_1start", "ward"),
                          reps = 3L, ward_max_n = 3000L, starts = 10L,
                          lrs_args = list(min_size = 3L)) {
  rows <- list()
  for (n in n_values) for (r in seq_len(reps)) {
    d <- gen_data("overlap", n, p, k)
    for (m in methods) {
      if (m == "ward" && n > ward_max_n) next
      f <- fit_method(m, d$x, d$k, starts, lrs_args)
      if (is.null(f)) next
      rows[[length(rows) + 1L]] <- data.frame(n = n, p = p, rep = r, method = m,
                                              seconds = f$seconds)
    }
  }
  do.call(rbind, rows)
}

# Effect of the SVM tolerance: how much WSS do we give up for how much margin?
svm_tradeoff_study <- function(scenario = "overlap", p_values = c(2L, 10L), k = 4L,
                               n = 300L, reps = 20L,
                               tolerances = c(0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5),
                               cost = 10, min_size = 3L) {
  if (!has_svm()) { message("e1071 not installed: skipping SVM trade-off study."); return(NULL) }
  rows <- list()
  for (p in p_values) for (r in seq_len(reps)) {
    d <- gen_data(scenario, n, p, k)
    seed <- sample.int(1e6, 1L)
    set.seed(seed)
    base <- fit_recursive_linear(d$x, k, min_size = min_size)
    base_margin <- mean(base$split_history$margin)
    for (tol in tolerances) {
      set.seed(seed)   # identical random directions for a clean comparison
      f <- fit_recursive_linear(d$x, k, min_size = min_size, svm = TRUE,
                                svm_tol = tol, svm_cost = cost)
      rows[[length(rows) + 1L]] <- data.frame(
        scenario = scenario, p = p, rep = r, svm_tol = tol,
        wss_increase_pct = 100 * (f$tot.withinss - base$tot.withinss) / base$tot.withinss,
        margin_ratio = mean(f$split_history$margin) / base_margin,
        ari_base = adjusted_rand(d$truth, base$cluster),
        ari_svm = adjusted_rand(d$truth, f$cluster))
    }
  }
  do.call(rbind, rows)
}

real_data_study <- function(runs = 20L, starts = 25L, methods = default_methods(),
                            lrs_args = list(min_size = 3L)) {
  datasets <- list(
    iris      = list(x = scale(iris[, 1:4]), k = 3L, truth = as.integer(iris$Species)),
    faithful  = list(x = scale(faithful),    k = 2L, truth = NULL),
    USArrests = list(x = scale(USArrests),   k = 3L, truth = NULL))
  rows <- list()
  for (nm in names(datasets)) {
    d <- datasets[[nm]]
    for (m in methods) {
      n_runs <- if (m == "ward") 1L else runs
      ev <- lapply(seq_len(n_runs), function(i) {
        f <- fit_method(m, d$x, d$k, starts, lrs_args)
        if (is.null(f)) return(NULL)
        e <- evaluate_clustering(d$x, f$cluster, d$truth)
        e$seconds <- f$seconds
        e
      })
      ev <- ev[!vapply(ev, is.null, logical(1L))]
      if (!length(ev)) next
      ev <- do.call(rbind, ev)
      has_ari <- "ari" %in% names(ev)
      rows[[length(rows) + 1L]] <- data.frame(
        dataset = nm, method = m, runs = nrow(ev),
        wss_mean = mean(ev$within_ss), wss_min = min(ev$within_ss), wss_sd = sd(ev$within_ss),
        silhouette_mean = mean(ev$silhouette),
        ari_mean = if (has_ari) mean(ev$ari) else NA_real_,
        ari_sd = if (has_ari) sd(ev$ari) else NA_real_,
        seconds_mean = mean(ev$seconds))
    }
  }
  do.call(rbind, rows)
}

# Effect of the margin weight: does margin-awareness find gap-separated clusters
# (bands) without hurting variance-structured data (overlap, separated, elongated)?
margin_weight_study <- function(scenarios = c("bands", "overlap", "separated", "elongated"),
                                p_values = c(2L, 10L), k = 3L, n = 240L, reps = 15L,
                                weights = c(0, 0.25, 0.5, 1, 3, 10), min_size = 3L) {
  rows <- list()
  for (sc in scenarios) for (p in p_values) for (r in seq_len(reps)) {
    d <- gen_data(sc, n, p, k)
    km <- tryCatch(kmeans_plus_plus(d$x, d$k, 10L), error = function(e) NULL)
    ari_km <- if (is.null(km)) NA_real_ else adjusted_rand(d$truth, km$cluster)
    for (w in weights) {
      f <- tryCatch(suppressWarnings(fit_recursive_linear(d$x, d$k, min_size = min_size,
                                                          margin_weight = w)),
                    error = function(e) NULL)
      if (is.null(f)) next
      rows[[length(rows) + 1L]] <- data.frame(
        scenario = sc, p = p, setting = paste0(sc, " p=", p), rep = r, margin_weight = w,
        ari = adjusted_rand(d$truth, f$cluster), ari_kmeans_pp = ari_km,
        wss_pct_of_total = 100 * f$tot.withinss / f$totss)
    }
  }
  do.call(rbind, rows)
}

# Noise-feature robustness: ARI as the number of useless features grows.
highdim_study <- function(p_values = c(10L, 25L, 50L, 100L, 200L), scenario = "weak",
                          k = 4L, n = 240L, reps = 10L,
                          methods = c("LRS", "LRS_sparse", "LRS_Lloyd", "kmeans_pp",
                                      "kmeans_1start", "ward"),
                          lrs_args = list(min_size = 3L)) {
  methods <- intersect(methods, default_methods())
  rows <- list()
  for (p in p_values) for (r in seq_len(reps)) {
    d <- gen_data(scenario, n, p, k)
    for (m in methods) {
      f <- fit_method(m, d$x, d$k, 10L, lrs_args)
      if (is.null(f)) next
      rows[[length(rows) + 1L]] <- data.frame(
        scenario = scenario, p = p, rep = r, method = m,
        ari = adjusted_rand(d$truth, f$cluster),
        signal_weight = if (is.null(f$signal_weight)) NA_real_ else f$signal_weight,
        seconds = f$seconds)
    }
  }
  do.call(rbind, rows)
}

# ---------------------------------- plots ------------------------------------

plot_metric_boxplots <- function(results, metric, ylab, file, ylim = NULL) {
  scs <- unique(results$scenario)
  png(file, width = 1500, height = 380 * ceiling(length(scs) / 3L), res = 120)
  par(mfrow = c(ceiling(length(scs) / 3L), 3L), mar = c(7, 4, 3, 1))
  for (sc in scs) {
    sub <- results[results$scenario == sc, ]
    lv <- intersect(names(method_palette), unique(sub$method))
    sub$method <- factor(sub$method, levels = lv)
    boxplot(sub[[metric]] ~ sub$method, col = method_palette[lv], las = 2, main = sc,
            ylab = ylab, xlab = "", ylim = ylim)
  }
  dev.off()
}

plot_stability <- function(stab, file) {
  tab <- tapply(stab$mean_pairwise_ari, list(stab$method, stab$setting), mean)
  png(file, width = 1500, height = 600, res = 120)
  par(mar = c(9, 4, 3, 1))
  barplot(tab, beside = TRUE, col = method_palette[rownames(tab)], las = 2, ylim = c(0, 1.15),
          ylab = "Mean pairwise ARI between repeated runs (1 = identical)",
          main = "Stability to random initialisation",
          legend.text = rownames(tab), args.legend = list(x = "topright", cex = 0.7, ncol = 4))
  dev.off()
}

plot_scaling <- function(scaling, file) {
  tab <- tapply(scaling$seconds, list(scaling$n, scaling$method), mean)
  tab <- pmax(tab, 1e-3)
  png(file, width = 900, height = 650, res = 120)
  matplot(as.numeric(rownames(tab)), tab, type = "b", pch = 19, lty = 1, log = "xy",
          col = method_palette[colnames(tab)], xlab = "n (observations)",
          ylab = "seconds (log scale)", main = "Computational scaling")
  legend("topleft", colnames(tab), col = method_palette[colnames(tab)], pch = 19, lty = 1,
         bty = "n", cex = 0.8)
  dev.off()
}

plot_svm_tradeoff <- function(tr, file) {
  png(file, width = 1300, height = 550, res = 120)
  par(mfrow = c(1, 2))
  a <- tapply(tr$wss_increase_pct, tr$svm_tol, mean)
  b <- tapply(tr$margin_ratio, tr$svm_tol, function(v) mean(v, na.rm = TRUE))
  plot(as.numeric(names(a)), a, type = "b", pch = 19, xlab = "svm_tol",
       ylab = "WSS increase vs variance-only LRS (%)", main = "Cost: within-variance")
  plot(as.numeric(names(b)), b, type = "b", pch = 19, xlab = "svm_tol",
       ylab = "Mean margin ratio (SVM / variance-only)", main = "Benefit: margin")
  abline(h = 1, lty = 2)
  dev.off()
}

plot_margin_weight <- function(mw, file) {
  tab <- tapply(mw$ari, list(mw$margin_weight, mw$setting), mean, na.rm = TRUE)
  cols <- seq_len(ncol(tab)) + 1L
  png(file, width = 1000, height = 650, res = 120)
  matplot(as.numeric(rownames(tab)), tab, type = "b", pch = 19, lty = 1, col = cols,
          xlab = "margin_weight (0 = variance only)", ylab = "mean ARI", ylim = c(0, 1),
          main = "Effect of the margin weight")
  legend("bottomleft", colnames(tab), col = cols, pch = 19, lty = 1, bty = "n", cex = 0.7)
  dev.off()
}

plot_highdim <- function(hd, file) {
  tab <- tapply(hd$ari, list(hd$p, hd$method), mean, na.rm = TRUE)
  png(file, width = 900, height = 650, res = 120)
  matplot(as.numeric(rownames(tab)), tab, type = "b", pch = 19, lty = 1,
          col = method_palette[colnames(tab)], xlab = "number of features p (p - 2 are noise)",
          ylab = "mean ARI", ylim = c(0, 1), main = "Robustness to noise features")
  legend("bottomleft", colnames(tab), col = method_palette[colnames(tab)], pch = 19, lty = 1,
         bty = "n", cex = 0.8)
  dev.off()
}

plot_scenario_gallery <- function(file, k = 4L, n = 200L) {
  scs <- setdiff(all_scenarios, character())
  png(file, width = 1500, height = 380 * ceiling(length(scs) / 4L), res = 110)
  par(mfrow = c(ceiling(length(scs) / 4L), 4L), mar = c(3, 3, 3, 1))
  for (sc in scs) {
    d <- gen_data(sc, n, 2L, k)
    f <- fit_recursive_linear(d$x, d$k, min_size = 3L)
    plot_recursive_linear(f, d$x, d$truth, main = sc, show_labels = FALSE)
  }
  dev.off()
}

# Run every method once on a small dataset and print the real error, if any.
# Use this whenever check_methods_worked() reports failures.
diagnose_methods <- function(k = 3L, methods = default_methods()) {
  set.seed(1)
  d <- gen_data("separated", 120L, 2L, k)
  cat("kmeans_ok defined (fixed code loaded):", exists("kmeans_ok"), "\n")
  for (m in methods) {
    msg <- tryCatch({
      fit <- fit_method(m, d$x, d$k, 10L, list(min_size = 3L), stop_on_error = TRUE)
      if (is.null(fit)) "returned NULL (no valid result)"
      else sprintf("OK, %d clusters, WSS = %.2f", length(unique(fit$cluster)),
                   within_ss(d$x, fit$cluster))
    }, error = function(e) paste("ERROR:", conditionMessage(e)))
    cat(sprintf("%-14s %s\n", m, msg))
  }
  invisible(NULL)
}

# Flags methods that failed or returned fewer than k clusters, so a broken
# baseline can never silently distort the comparison.
check_methods_worked <- function(results) {
  failed <- is.na(results$within_ss) |
    (!is.na(results$achieved_k) & results$achieved_k < results$k)
  rate <- tapply(failed, results$method, mean)
  cat("\nFailure rate per method (should be ~0):\n"); print(round(rate, 3))
  if (any(rate > 0.05)) {
    message("Run diagnose_methods() to see why. Recorded errors:")
    if (length(.lrs_env$errors)) print(unlist(.lrs_env$errors))
    warning("These methods failed in >5% of runs, so comparisons involving them are unreliable: ",
            paste(names(rate)[rate > 0.05], collapse = ", "), call. = FALSE)
  }
  invisible(rate)
}


# How well do the methods choose the number of clusters? Compares the gap statistic and the
# silhouette applied to LRS (nested solutions from ONE fit) and to k-means++.
kmeans_gap_k <- function(x, k_max, B) {
  wss_fun <- function(z) {
    w <- numeric(k_max)
    w[1L] <- sum(scale(z, scale = FALSE)^2)
    for (k in 2:k_max) {
      f <- tryCatch(kmeans_plus_plus(z, k, 5L), error = function(e) NULL)
      w[k] <- if (is.null(f)) NA_real_ else f$tot.withinss
    }
    w
  }
  gap_statistic(wss_fun(x), x, k_max, B, wss_fun)$k
}

kmeans_silhouette_k <- function(x, k_max) {
  ks <- 2:k_max
  sil <- vapply(ks, function(k) {
    f <- tryCatch(kmeans_plus_plus(x, k, 5L), error = function(e) NULL)
    if (is.null(f)) NA_real_ else mean_silhouette(x, f$cluster)
  }, numeric(1L))
  ks[which.max(sil)]
}

select_k_study <- function(scenarios = c("separated", "overlap", "unequal_size", "elongated", "bands"),
                           k_true = c(2L, 3L, 4L, 5L), p = 2L, n = 240L, reps = 10L,
                           k_max = 8L, B = 15L, lrs_args = list(min_size = 3L)) {
  safe <- function(expr) tryCatch(expr, error = function(e) NA_integer_)
  rows <- list()
  for (sc in scenarios) for (kt in k_true) for (r in seq_len(reps)) {
    x <- gen_data(sc, n, p, kt)$x
    khat <- c(
      LRS_gap = safe(do.call(select_k, c(list(x = x, k_max = k_max, criterion = "gap", B = B), lrs_args))$k),
      LRS_silhouette = safe(do.call(select_k, c(list(x = x, k_max = k_max, criterion = "silhouette"), lrs_args))$k),
      kmeans_gap = safe(kmeans_gap_k(x, k_max, B)),
      kmeans_silhouette = safe(kmeans_silhouette_k(x, k_max)))
    rows[[length(rows) + 1L]] <- data.frame(scenario = sc, k_true = kt, rep = r,
                                            method = names(khat), k_hat = as.integer(khat))
  }
  do.call(rbind, rows)
}

# -------------------------------- orchestrator -------------------------------

run_full_study <- function(quick = TRUE, output_dir = "lrs_study", seed = 2024L) {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  set.seed(seed)
  cfg <- if (quick) {
    list(scenarios = c("separated", "overlap", "unequal_size", "elongated", "bands", "moons"),
         p = c(2L, 10L), k = c(3L, 4L), n = 240L, reps = 5L,
         stab_datasets = 3L, runs = 6L, scaling_n = c(200L, 500L, 1000L),
         svm_reps = 5L, real_runs = 5L, sk_reps = 3L, sk_k = c(2L, 4L), sk_B = 10L,
         mw_reps = 5L, hd_reps = 3L, hd_p = c(10L, 50L, 100L))
  } else {
    list(scenarios = all_scenarios, p = c(2L, 10L, 50L), k = c(3L, 4L, 6L), n = 240L,
         reps = 30L, stab_datasets = 10L, runs = 10L,
         scaling_n = c(200L, 500L, 1000L, 2000L, 5000L), svm_reps = 20L, real_runs = 20L, sk_reps = 10L, sk_k = c(2L, 3L, 4L, 5L), sk_B = 20L,
         mw_reps = 15L, hd_reps = 10L, hd_p = c(10L, 25L, 50L, 100L, 200L))
  }
  writeLines(capture.output(sessionInfo()), file.path(output_dir, "session_info.txt"))
  save <- function(tab, name) {
    if (!is.null(tab)) write.csv(tab, file.path(output_dir, name), row.names = FALSE, na = "")
  }

  message("1/9 main benchmark")
  results <- run_study(cfg$scenarios, cfg$p, cfg$k, cfg$n, cfg$reps)
  save(results, "benchmark_results.csv")
  check_methods_worked(results)
  print_summary(results)

  message("2/9 paired tests")
  focus <- intersect(c("LRS", "LRS_SVM", "LRS_Lloyd", "LRS_margin", "LRS_sparse", "LRS_full",
                       "LRS_parallel", "LRS_parallel_margin"),
                     unique(results$method))
  tests <- rbind(paired_comparison(results, focus, "ari", TRUE),
                 paired_comparison(results, focus, "test_ari", TRUE),
                 paired_comparison(results, focus, "wss_gap", FALSE))
  save(tests, "paired_tests.csv")
  cat("\nPaired tests saved to paired_tests.csv (mean_diff > 0 means the LRS variant is better).\n")

  message("3/9 stability")
  stab <- stability_study(intersect(cfg$scenarios, c("separated", "overlap", "elongated")),
                          datasets = cfg$stab_datasets, runs = cfg$runs)
  save(stab, "stability.csv")
  if (!is.null(stab)) {
    cat("\nMean pairwise ARI between repeated runs (1 = fully reproducible):\n")
    print(round(sort(tapply(stab$mean_pairwise_ari, stab$method, mean), decreasing = TRUE), 3))
  }

  message("4/9 scaling")
  scaling <- scaling_study(cfg$scaling_n)
  save(scaling, "scaling.csv")

  message("5/9 SVM trade-off")
  tradeoff <- svm_tradeoff_study(reps = cfg$svm_reps)
  save(tradeoff, "svm_tradeoff.csv")

  message("6/9 real datasets")
  real <- real_data_study(runs = cfg$real_runs)
  save(real, "real_data.csv")
  cat("\nReal datasets:\n"); print(real, digits = 4, row.names = FALSE)

  message("7/9 margin-weight study")
  margin_study <- margin_weight_study(reps = cfg$mw_reps)
  save(margin_study, "margin_weight_study.csv")
  if (!is.null(margin_study)) {
    cat("\nMean ARI by margin weight (rows) and setting (columns); last column of the CSV has k-means++:\n")
    print(round(tapply(margin_study$ari, list(margin_study$margin_weight, margin_study$setting),
                       mean, na.rm = TRUE), 3))
  }

  message("8/9 high-dimensional noise study")
  highdim <- highdim_study(p_values = cfg$hd_p, reps = cfg$hd_reps)
  save(highdim, "highdim_study.csv")
  if (!is.null(highdim)) {
    cat("\nMean ARI vs number of features (rows) and method (columns):\n")
    print(round(tapply(highdim$ari, list(highdim$p, highdim$method), mean, na.rm = TRUE), 3))
  }

  message("9/9 choosing the number of clusters")
  kstudy <- select_k_study(k_true = cfg$sk_k, reps = cfg$sk_reps, B = cfg$sk_B)
  save(kstudy, "select_k_study.csv")
  if (!is.null(kstudy)) {
    kstudy$exact <- kstudy$k_hat == kstudy$k_true
    kstudy$abs_err <- abs(kstudy$k_hat - kstudy$k_true)
    cat("\nShare of runs with exactly the right k (rows = scenario, columns = method):\n")
    print(round(tapply(kstudy$exact, list(kstudy$scenario, kstudy$method), mean, na.rm = TRUE), 2))
    cat("\nMean absolute error of k:\n")
    print(round(tapply(kstudy$abs_err, list(kstudy$scenario, kstudy$method), mean, na.rm = TRUE), 2))
  }

  message("plots")
  plot_metric_boxplots(results, "ari", "ARI (train)", file.path(output_dir, "fig_ari.png"), c(-0.1, 1))
  plot_metric_boxplots(results, "test_ari", "ARI (test, out-of-sample)",
                       file.path(output_dir, "fig_test_ari.png"), c(-0.1, 1))
  plot_metric_boxplots(results, "wss_gap", "WSS gap to best method (%)",
                       file.path(output_dir, "fig_wss_gap.png"))
  if (!is.null(stab)) plot_stability(stab, file.path(output_dir, "fig_stability.png"))
  if (!is.null(scaling)) plot_scaling(scaling, file.path(output_dir, "fig_scaling.png"))
  if (!is.null(tradeoff)) plot_svm_tradeoff(tradeoff, file.path(output_dir, "fig_svm_tradeoff.png"))
  if (!is.null(margin_study)) plot_margin_weight(margin_study, file.path(output_dir, "fig_margin_weight.png"))
  if (!is.null(highdim)) plot_highdim(highdim, file.path(output_dir, "fig_highdim.png"))
  plot_scenario_gallery(file.path(output_dir, "fig_scenarios_lrs.png"))
  message("Done. Output in: ", normalizePath(output_dir))
  invisible(list(results = results, tests = tests, stability = stab, scaling = scaling,
                 tradeoff = tradeoff, real = real, margin = margin_study,
                 highdim = highdim, select_k = kstudy))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if ("--full" %in% args) run_full_study(quick = FALSE)
  else if ("--quick" %in% args || length(args) == 0L) run_full_study(quick = TRUE)
}
