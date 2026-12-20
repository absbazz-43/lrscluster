# Reads the files written by run_full_study() and prints plain-language summaries.
#   source("analyze_study.R"); analyze_study("lrs_study")
analyze_study <- function(dir = "lrs_study") {
  rd <- function(f) { p <- file.path(dir, f); if (file.exists(p)) read.csv(p) else NULL }
  get <- function(tab, row, m) if (m %in% colnames(tab)) tab[row, m] else NA_real_

  res <- rd("benchmark_results.csv")
  if (!is.null(res)) {
    cat("\n=== 1. Which method recovers the true clusters best? (mean ARI) ===\n")
    tab <- tapply(res$ari, list(res$scenario, res$method), mean, na.rm = TRUE)
    for (sc in rownames(tab)) {
      v <- sort(tab[sc, ], decreasing = TRUE)
      cat(sprintf("%-13s best: %-20s %.3f | LRS %.3f | LRS_margin %.3f | k-means++ %.3f\n",
                  sc, names(v)[1], v[1], get(tab, sc, "LRS"), get(tab, sc, "LRS_margin"),
                  get(tab, sc, "kmeans_pp")))
    }
    cat("\n=== 2. Within-cluster variance: % above the best method (lower is better) ===\n")
    print(round(tapply(res$wss_gap, list(res$scenario, res$method), mean, na.rm = TRUE), 2))
    cat("\n=== 3. Speed: mean seconds per fit ===\n")
    print(round(tapply(res$seconds, res$method, mean, na.rm = TRUE), 3))
    cat("\n=== 4. Accuracy on new data (mean test ARI) ===\n")
    print(round(tapply(res$test_ari, list(res$scenario, res$method), mean, na.rm = TRUE), 3))
  }

  tests <- rd("paired_tests.csv")
  if (!is.null(tests)) {
    cat("\n=== 5. LRS variants versus k-means++ on ARI (paired tests) ===\n")
    cat("mean_diff > 0: the LRS variant is better; wins/losses count datasets.\n")
    sub <- tests[tests$metric == "ari" & tests$baseline == "kmeans_pp", c(
      "scenario", "focus", "mean_diff", "wins", "ties", "losses", "p_holm")]
    sub$mean_diff <- round(sub$mean_diff, 3); sub$p_holm <- round(sub$p_holm, 4)
    print(sub, row.names = FALSE)
    cat("p_holm < 0.05 means the difference is unlikely to be chance (after correction).\n")
  }

  mw <- rd("margin_weight_study.csv")
  if (!is.null(mw)) {
    cat("\n=== 6. Effect of margin_weight (mean ARI) ===\n")
    print(round(tapply(mw$ari, list(mw$margin_weight, mw$setting), mean, na.rm = TRUE), 3))
  }
  hd <- rd("highdim_study.csv")
  if (!is.null(hd)) {
    cat("\n=== 7. Robustness to noise features (mean ARI by number of features) ===\n")
    print(round(tapply(hd$ari, list(hd$p, hd$method), mean, na.rm = TRUE), 3))
  }
  sk <- rd("select_k_study.csv")
  if (!is.null(sk)) {
    sk$exact <- sk$k_hat == sk$k_true
    cat("\n=== 8. Choosing k: share of runs with exactly the right k ===\n")
    print(round(tapply(sk$exact, list(sk$scenario, sk$method), mean, na.rm = TRUE), 2))
  }
  real <- rd("real_data.csv")
  if (!is.null(real)) {
    cat("\n=== 9. Real datasets ===\n")
    print(real[, intersect(c("dataset", "method", "wss_mean", "wss_sd", "silhouette_mean", "ari_mean"),
                           names(real))], row.names = FALSE, digits = 4)
  }
  cat("\nReading guide: a method is only 'better' if it wins in many datasets AND the paired test\n",
      "is significant AND the gain is large enough to matter. Report losses as well as wins.\n", sep = "")
  invisible(NULL)
}
