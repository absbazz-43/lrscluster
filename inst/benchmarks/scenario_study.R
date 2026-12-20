# =============================================================================
# Scenario study: ALL methods under many different conditions (not only real data)
#
#   devtools::load_all("path/to/lrsclust")
#   source("path/to/lrsclust/inst/benchmarks/compare_all.R")
#   source("path/to/lrsclust/inst/benchmarks/scenario_study.R")
#   smoke_test()                            # every method must print OK
#   out <- scenario_study(quick = TRUE)     # a few hours at most; use experiments = "n_predictors" to run one
#   out <- scenario_study(quick = FALSE, reps = 10)    # the full study
#
# One factor is varied at a time around a baseline
#   (n = 300 training rows, p = 10 features of which 2 are informative, k = 3 Gaussian clusters,
#    separation 4, no warp, equal sizes, no outliers, independent noise):
#   sample_size          n = 50 ... 1000
#   n_predictors         p = 5 ... 100 (extra features are noise)
#   n_predictors_rotated the same, with the signal spread over ALL columns by a rotation
#   n_clusters           k = 2 ... 8
#   separation           2 (hard) ... 8 (easy)
#   nonlinearity_warp    0 (linear) ... 2 (strongly curved cluster boundaries)
#   shape                gaussian, anisotropic (linear) | bands | moons, rings, spirals (non-linear)
#   informative_dims     2 ... 20 informative features among p = 50
#   imbalance            equal ... very unequal cluster sizes
#   outliers             0 ... 10% uniform outliers
#   noise_correlation    0 ... 0.9 between the noise features (p = 25)
# Each fit is stopped after `timeout` seconds (counted as a failure). Training rows = n; the
# out-of-sample ARI uses 200 further rows from the same distribution.
# =============================================================================
if (!exists("cmp_methods") || !exists("eval_split")) {
  f <- c("compare_all.R", "inst/benchmarks/compare_all.R")
  f <- f[file.exists(f)][1L]
  if (is.na(f)) stop("Source compare_all.R first.")
  source(f)
}

sc_grid <- function(quick = TRUE) {
  base <- list(n = 300L, p = 10L, k = 3L, d = 2L, separation = 4, shape = "gaussian", warp = 0,
               imbalance = 0, outlier_frac = 0, noise_cor = 0, rotate = FALSE)
  sweeps <- if (quick) list(
    list("sample_size", "n", c(50L, 250L, 1000L)),
    list("n_predictors", "p", c(5L, 25L, 100L)),
    list("n_predictors_rotated", "p", c(10L, 50L), list(rotate = TRUE)),
    list("n_clusters", "k", c(2L, 5L)),
    list("separation", "separation", c(2, 6)),
    list("nonlinearity_warp", "warp", c(0, 1)),
    list("shape", "shape", c("gaussian", "bands", "moons", "rings")),
    list("informative_dims", "d", c(2L, 10L), list(p = 50L)),
    list("imbalance", "imbalance", c(0, 1)),
    list("outliers", "outlier_frac", c(0, 0.1)),
    list("noise_correlation", "noise_cor", c(0, 0.6), list(p = 25L)))
  else list(
    list("sample_size", "n", c(50L, 100L, 250L, 500L, 1000L)),
    list("n_predictors", "p", c(5L, 10L, 25L, 50L, 100L)),
    list("n_predictors_rotated", "p", c(5L, 10L, 25L, 50L, 100L), list(rotate = TRUE)),
    list("n_clusters", "k", c(2L, 3L, 5L, 8L)),
    list("separation", "separation", c(2, 3, 4, 6, 8)),
    list("nonlinearity_warp", "warp", c(0, 0.25, 0.5, 1, 2)),
    list("shape", "shape", c("gaussian", "anisotropic", "bands", "moons", "rings", "spirals")),
    list("informative_dims", "d", c(2L, 5L, 10L, 20L), list(p = 50L)),
    list("imbalance", "imbalance", c(0, 0.5, 1, 1.5)),
    list("outliers", "outlier_frac", c(0, 0.02, 0.05, 0.1)),
    list("noise_correlation", "noise_cor", c(0, 0.3, 0.6, 0.9), list(p = 25L)))
  rows <- list()
  for (s in sweeps) for (v in s[[3L]]) {
    r <- base
    if (length(s) >= 4L) r[names(s[[4L]])] <- s[[4L]]
    r[[s[[2L]]]] <- v
    r$experiment <- s[[1L]]
    r$level <- as.character(v)
    rows[[length(rows) + 1L]] <- as.data.frame(r, stringsAsFactors = FALSE)
  }
  do.call(rbind, rows)
}

plot_experiment <- function(sub, ex, file, palette) {
  lv <- unique(sub$level)
  tab <- tapply(sub$ari, list(factor(sub$level, levels = lv), sub$method), mean, na.rm = TRUE)
  fam <- tapply(sub$family, sub$method, `[`, 1L)[colnames(tab)]
  png(file, width = 1300, height = 750, res = 120)
  par(mar = c(4.5, 4.5, 3, 11), xpd = FALSE)
  matplot(seq_along(lv), tab, type = "b", pch = 19, cex = 0.7, lty = ifelse(fam == "LRS", 1, 2),
          lwd = ifelse(fam == "LRS", 3, 1.2), col = palette[colnames(tab)], xaxt = "n", ylim = c(-0.05, 1),
          xlab = ex, ylab = "mean ARI", main = paste("Effect of", ex))
  axis(1, seq_along(lv), lv)
  par(xpd = TRUE)
  legend("topright", inset = c(-0.32, 0), legend = colnames(tab), col = palette[colnames(tab)],
         lty = ifelse(fam == "LRS", 1, 2), lwd = ifelse(fam == "LRS", 3, 1.2), cex = 0.65, bty = "n")
  dev.off()
}

plot_cells <- function(m, file) {
  png(file, width = 1700, height = 220 + 22 * nrow(m), res = 110)
  par(mar = c(9, 15, 3, 1))
  nr <- nrow(m); nc <- ncol(m)
  image(seq_len(nc), seq_len(nr), t(m[nr:1L, , drop = FALSE]), axes = FALSE, xlab = "", ylab = "",
        col = hcl.colors(50, "YlGnBu", rev = TRUE), zlim = c(0, 1), main = "Mean ARI in every condition")
  axis(1, seq_len(nc), colnames(m), las = 2, cex.axis = 0.75)
  axis(2, seq_len(nr), rev(rownames(m)), las = 1, cex.axis = 0.7)
  for (i in seq_len(nr)) for (j in seq_len(nc)) text(j, nr - i + 1L, sprintf("%.2f", m[i, j]), cex = 0.55)
  dev.off()
}

summarize_scenarios <- function(res) {
  fam <- tapply(res$family, res$method, `[`, 1L)
  failed <- is.na(res$within_ss) | (!is.na(res$achieved_k) & res$achieved_k < res$k)
  res$cell <- paste(res$experiment, res$level, sep = " = ")
  cells <- unique(res$cell)
  m <- tapply(res$ari, list(res$cell, res$method), mean, na.rm = TRUE)[cells, , drop = FALSE]

  for (ex in unique(res$experiment)) {
    sub <- res[res$experiment == ex, ]
    cat(sprintf("\n--- %s (mean ARI; rows = level, columns = method) ---\n", ex))
    print(round(tapply(sub$ari, list(factor(sub$level, levels = unique(sub$level)), sub$method),
                       mean, na.rm = TRUE), 2))
  }

  cat("\n=== Best method in every condition, and the best LRS variant ===\n")
  for (cl in cells) {
    v <- sort(m[cl, ], decreasing = TRUE); isl <- fam[names(v)] == "LRS"
    gap <- v[!isl][1L] - v[isl][1L]
    cat(sprintf("%-34s best: %-14s %.2f | best LRS: %-13s %.2f | best other: %-14s %.2f%s\n", cl,
                names(v)[1L], v[1L], names(v)[isl][1L], v[isl][1L], names(v)[!isl][1L], v[!isl][1L],
                if (is.finite(gap) && gap > 0.05) "   <-- LRS clearly behind" else ""))
  }

  rk <- t(apply(m, 1L, function(v) rank(-v, ties.method = "min", na.last = "keep")))
  rob <- data.frame(method = colnames(m), family = unname(fam[colnames(m)]),
                    mean_ari = colMeans(m, na.rm = TRUE),
                    worst_condition = apply(m, 2L, function(v) suppressWarnings(min(v, na.rm = TRUE))),
                    times_best = tabulate(max.col(replace(m, is.na(m), -Inf), ties.method = "first"), ncol(m)),
                    times_top3 = colSums(rk <= 3, na.rm = TRUE),
                    failure_rate = as.numeric(tapply(failed, res$method, mean)[colnames(m)]),
                    seconds = as.numeric(tapply(res$seconds, res$method, mean, na.rm = TRUE)[colnames(m)]),
                    row.names = NULL)
  rob <- rob[order(-rob$mean_ari), ]
  cat("\n=== Overall robustness across all conditions ===\n")
  print(transform(rob, mean_ari = round(mean_ari, 3), worst_condition = round(worst_condition, 3),
                  failure_rate = round(failure_rate, 3), seconds = round(seconds, 3)), row.names = FALSE)

  cat("\n=== Failure rate per method and experiment (no result, timeout, or fewer than k clusters) ===\n")
  print(round(tapply(failed, list(res$experiment, res$method), mean), 2))
  if ("sample_size" %in% res$experiment) {
    cat("\n=== Seconds per fit by sample size ===\n")
    ss <- res[res$experiment == "sample_size", ]
    print(round(tapply(ss$seconds, list(factor(ss$level, levels = unique(ss$level)), ss$method), mean, na.rm = TRUE), 2))
  }
  invisible(list(cells = m, robustness = rob))
}

scenario_study <- function(quick = TRUE, output_dir = "lrs_scenarios", seed = 2024L, reps = NULL,
                           n_test = 200L, timeout = 60, include_kmodes = FALSE, experiments = NULL) {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  set.seed(seed)
  if (is.null(reps)) reps <- if (quick) 2L else 10L
  grid <- sc_grid(quick)
  if (!is.null(experiments)) grid <- grid[grid$experiment %in% experiments, , drop = FALSE]
  if (!nrow(grid)) stop("No experiment selected. Available: ", paste(unique(sc_grid(quick)$experiment), collapse = ", "))

  message("Smoke test of all methods:")
  status <- smoke_test(include_kmodes)
  methods <- cmp_methods(include_kmodes)
  bad <- names(status)[status != "OK"]
  if (length(bad)) message("EXCLUDED (fix or report these errors): ", paste(bad, collapse = ", "))
  methods <- methods[setdiff(names(methods), bad)]

  err_env <- new.env()
  total <- nrow(grid) * reps
  out <- vector("list", total)
  i <- 0L
  for (g in seq_len(nrow(grid))) for (r in seq_len(reps)) {
    i <- i + 1L
    s <- grid[g, ]
    message(sprintf("  [%d/%d] %s = %s (rep %d)", i, total, s$experiment, s$level, r))
    d <- simulate_design(n = s$n + n_test, p = s$p, k = s$k, d = s$d, separation = s$separation,
                         shape = s$shape, warp = s$warp, imbalance = s$imbalance,
                         outlier_frac = s$outlier_frac, noise_cor = s$noise_cor, rotate = s$rotate)
    tr <- seq_len(s$n)
    rows <- eval_split(d$x[tr, , drop = FALSE], d$truth[tr], d$x[-tr, , drop = FALSE], d$truth[-tr],
                       d$k, methods, err_env, timeout)
    rows$experiment <- s$experiment; rows$level <- s$level; rows$rep <- r; rows$k <- d$k
    rows$n <- s$n; rows$p <- s$p
    out[[i]] <- rows
    if (i %% 10L == 0L) {   # save progress so a long run is never lost
      write.csv(do.call(rbind, out[seq_len(i)]), file.path(output_dir, "scenario_results_partial.csv"),
                row.names = FALSE, na = "")
    }
  }
  res <- do.call(rbind, out)
  res$case <- paste(res$experiment, res$level, res$rep, sep = "|")
  write.csv(res, file.path(output_dir, "scenario_results.csv"), row.names = FALSE, na = "")

  errs <- unlist(as.list(err_env))
  if (length(errs)) { cat("\nLast error message per method:\n"); print(errs) }
  summ <- summarize_scenarios(res)

  res$scenario <- res$experiment
  tests <- paired_vs(res, intersect(c("LRS", "LRS_Lloyd", "LRS_margin"), unique(res$method)))
  if (!is.null(tests)) write.csv(tests, file.path(output_dir, "scenario_paired_tests.csv"), row.names = FALSE)

  fam <- tapply(res$family, res$method, `[`, 1L)
  pal <- setNames(hcl.colors(length(fam), "Dark 3"), names(fam))
  for (ex in unique(res$experiment)) {
    plot_experiment(res[res$experiment == ex, ], ex, file.path(output_dir, paste0("fig_", ex, ".png")), pal)
  }
  plot_cells(summ$cells, file.path(output_dir, "fig_all_conditions_heatmap.png"))
  write.csv(summ$robustness, file.path(output_dir, "scenario_robustness.csv"), row.names = FALSE)
  message("Done. Output in: ", normalizePath(output_dir))
  invisible(list(results = res, summary = summ, tests = tests, errors = errs, status = status))
}
