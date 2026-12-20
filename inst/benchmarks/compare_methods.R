# =============================================================================
# Comparison of LRS with established clustering methods
#
#   devtools::load_all("path/to/lrsclust")     # or library(lrsclust)
#   source("inst/benchmarks/lrs_experiments.R")
#   source("inst/benchmarks/external_methods.R")
#   source("inst/benchmarks/compare_methods.R")
#   out <- run_comparison_study(quick = TRUE)  # minutes;  quick = FALSE for the full study
#
# Compared (when installed): LRS variants, k-means++, bisecting k-means, Ward, average/
# single/complete linkage, PAM, fuzzy c-means, Gaussian mixture (mclust), spectral
# clustering (kernlab), sparse k-means (sparcl), DBSCAN and HDBSCAN (dbscan).
# k-modes is for categorical data; set include_kmodes = TRUE to run it on binned numeric
# data for completeness (expect poor results: it is not designed for this).
# =============================================================================

if (!exists("fit_method")) stop("Run source('inst/benchmarks/lrs_experiments.R') first.")
if (!exists("assign_noise")) {
  ext <- c("external_methods.R", "inst/benchmarks/external_methods.R")
  ext <- ext[file.exists(ext)][1L]
  if (is.na(ext)) stop("Cannot find external_methods.R")
  source(ext)
}

# Fail early, with a clear message, if an outdated lrs_experiments.R is loaded.
if (!any(grepl("fit_external", deparse(fit_method))) ||
    !any(grepl("noise_frac", deparse(evaluate_methods)))) {
  stop("Your lrs_experiments.R is outdated (no hook for external methods / no noise_frac).\n",
       "Replace it with the version in the latest lrsclust zip, restart R, and source the files again.")
}

comparison_methods <- function(include_kmodes = FALSE) {
  core <- c("LRS", "LRS_Lloyd", "LRS_margin", "LRS_sparse", if (has_svm()) "LRS_SVM")
  unique(c(core, "kmeans_pp", "bisecting", "ward", external_methods(include_kmodes)))
}

is_lrs <- function(m) grepl("^LRS", m)

plot_heatmap <- function(tab, file, main) {
  png(file, width = 1500, height = 750, res = 120)
  par(mar = c(9, 9, 3, 1))
  nr <- nrow(tab)
  nc <- ncol(tab)
  image(seq_len(nc), seq_len(nr), t(tab[nr:1L, , drop = FALSE]), axes = FALSE, xlab = "", ylab = "",
        col = hcl.colors(50, "YlGnBu", rev = TRUE), zlim = c(0, 1), main = main)
  axis(1, seq_len(nc), colnames(tab), las = 2, cex.axis = 0.8)
  axis(2, seq_len(nr), rev(rownames(tab)), las = 1, cex.axis = 0.9)
  for (i in seq_len(nr)) for (j in seq_len(nc)) text(j, nr - i + 1L, sprintf("%.2f", tab[i, j]), cex = 0.7)
  dev.off()
}

summarize_comparison <- function(results) {
  tab <- tapply(results$ari, list(results$scenario, results$method), mean, na.rm = TRUE)
  cat("\n=== Mean ARI (rows = scenario, columns = method) ===\n")
  print(round(tab, 2))

  cat("\n=== Best method per scenario, and how the best LRS variant compares ===\n")
  for (sc in rownames(tab)) {
    v <- sort(tab[sc, ], decreasing = TRUE)
    lrs_v <- v[is_lrs(names(v))]
    oth_v <- v[!is_lrs(names(v))]
    cat(sprintf("%-13s best overall: %-15s %.2f | best LRS: %-11s %.2f | best non-LRS: %-15s %.2f\n",
                sc, names(v)[1L], v[1L], names(lrs_v)[1L], lrs_v[1L], names(oth_v)[1L], oth_v[1L]))
  }

  cat("\n=== Mean rank over all datasets (1 = best, by ARI) ===\n")
  print(round(sort(mean_ranks(results, "ari", TRUE)), 2))

  cat("\n=== Where does each LRS variant lose to a non-LRS method? (mean ARI difference < -0.02) ===\n")
  for (m in intersect(c("LRS", "LRS_Lloyd", "LRS_margin"), colnames(tab))) {
    others <- setdiff(colnames(tab), c(m, colnames(tab)[is_lrs(colnames(tab))]))
    diff <- sweep(tab[, others, drop = FALSE], 1L, tab[, m], "-")   # other - LRS
    loses <- which(diff > 0.02, arr.ind = TRUE)
    if (!nrow(loses)) { cat(sprintf("%-11s : none\n", m)); next }
    txt <- paste(sprintf("%s (%s +%.2f)", rownames(diff)[loses[, 1L]], colnames(diff)[loses[, 2L]],
                         diff[loses]), collapse = "; ")
    cat(sprintf("%-11s : %s\n", m, txt))
  }

  cat("\n=== Out-of-sample ARI (mean) ===\n")
  print(round(tapply(results$test_ari, list(results$scenario, results$method), mean, na.rm = TRUE), 2))
  if ("noise_frac" %in% names(results)) {
    cat("\n=== Share of points labelled noise (density methods, mean) ===\n")
    nf <- tapply(results$noise_frac, list(results$scenario, results$method), mean, na.rm = TRUE)
    nf <- nf[, colSums(!is.na(nf)) > 0, drop = FALSE]
    if (ncol(nf)) print(round(nf, 2))
  }
  cat("\n=== Seconds per fit (mean) ===\n")
  print(round(sort(tapply(results$seconds, results$method, mean, na.rm = TRUE)), 3))
  invisible(tab)
}

run_comparison_study <- function(quick = TRUE, output_dir = "lrs_comparison", seed = 2024L,
                                 include_kmodes = FALSE, methods = comparison_methods(include_kmodes)) {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  set.seed(seed)
  cfg <- if (quick) {
    list(scenarios = c("separated", "overlap", "elongated", "unequal_size", "bands", "moons", "rings"),
         p = c(2L, 10L), k = c(3L, 4L), n = 240L, reps = 5L, real_runs = 3L)
  } else {
    list(scenarios = c(all_scenarios, "weak"), p = c(2L, 10L, 50L), k = c(3L, 4L, 6L),
         n = 240L, reps = 30L, real_runs = 10L)
  }
  # colours for every method in the plots
  extra <- setdiff(methods, names(method_palette))
  if (length(extra)) {
    assign("method_palette", c(method_palette, setNames(hcl.colors(length(extra), "Dark 3"), extra)),
           envir = globalenv())
  }
  message("Methods compared: ", paste(methods, collapse = ", "))
  message("Quick self-test of every method (any line that is not OK needs fixing first):")
  diagnose_methods(methods = methods)
  message("1/3 simulated benchmark")
  results <- run_study(cfg$scenarios, cfg$p, cfg$k, cfg$n, cfg$reps, methods = methods)
  write.csv(results, file.path(output_dir, "comparison_results.csv"), row.names = FALSE, na = "")
  check_methods_worked(results)
  tab <- summarize_comparison(results)

  message("2/3 paired tests (LRS variants versus all others)")
  focus <- intersect(c("LRS", "LRS_Lloyd", "LRS_margin"), unique(results$method))
  tests <- rbind(paired_comparison(results, focus, "ari", TRUE),
                 paired_comparison(results, focus, "test_ari", TRUE))
  write.csv(tests, file.path(output_dir, "comparison_paired_tests.csv"), row.names = FALSE, na = "")

  message("3/3 real datasets")
  real <- real_data_study(runs = cfg$real_runs, methods = methods)
  write.csv(real, file.path(output_dir, "comparison_real_data.csv"), row.names = FALSE, na = "")
  cat("\n=== Real datasets ===\n")
  print(real, digits = 4, row.names = FALSE)

  plot_heatmap(tab, file.path(output_dir, "fig_ari_heatmap.png"), "Mean ARI by scenario and method")
  plot_metric_boxplots(results, "ari", "ARI", file.path(output_dir, "fig_ari_boxplots.png"), c(-0.1, 1))
  message("Done. Output in: ", normalizePath(output_dir))
  invisible(list(results = results, tests = tests, real = real))
}
