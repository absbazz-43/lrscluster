# =============================================================================
# ONE-FILE comparison of LRS with established clustering methods.
#   source("load_lrs.R")
#   source("load_studies.R")
#   smoke_test()                           # every method must say OK (or shows its real error)
#   out <- compare_all(quick = TRUE)       # minutes;  quick = FALSE for the full study
#
# Methods (name = what it is):
#   LRS, LRS_Lloyd, LRS_margin, LRS_sparse, LRS_SVM, LRS_parallel   the new methods
#   kmeans_1start, kmeans_pp, bisecting   k-means family
#   pam, clara                            k-MEDOIDS (cluster package)
#   fuzzy_cmeans                          fuzzy c-means (e1071)
#   ward, hclust_average/single/complete  hierarchical
#   mclust                                Gaussian mixture
#   spectral                              spectral clustering (kernlab)
#   sparse_kmeans                         sparse k-means (sparcl)
#   dbscan, hdbscan                       density-based (dbscan package)
#   kmodes_binned                         k-MODES on binned data (klaR); optional, not meant for numeric data
# Fairness: every method gets the true k. DBSCAN/HDBSCAN pick eps/minPts from a fixed grid so
# the number of clusters is closest to k (labels are never used); noise points are given the
# label of the nearest clustered point and the noise share is reported.
# =============================================================================
if (!exists("lrs")) stop("Run source('load_lrs.R') first.")

# ---- helpers ---------------------------------------------------------------
nearest_center <- function(newx, centers) {
  d <- sapply(seq_len(nrow(centers)), function(j) rowSums(sweep(newx, 2L, centers[j, ], "-")^2))
  if (is.null(dim(d))) d <- matrix(d, nrow = nrow(newx))
  max.col(-d, ties.method = "first")
}
means_of <- function(x, cl) {
  do.call(rbind, lapply(sort(unique(cl)), function(j) colMeans(x[cl == j, , drop = FALSE])))
}
center_wrap <- function(cluster, centers) {
  list(cluster = cluster, predict = function(nx) nearest_center(nx, centers))
}
knn_wrap <- function(x, cluster, noise_frac = NA_real_) {
  list(cluster = cluster, noise_frac = noise_frac, predict = function(nx) {
    d <- sapply(seq_len(nrow(x)), function(i) rowSums(sweep(nx, 2L, x[i, ], "-")^2))
    if (is.null(dim(d))) d <- matrix(d, nrow = nrow(nx))
    cluster[max.col(-d, ties.method = "first")]
  })
}
lrs_wrap <- function(f) list(cluster = f$cluster, predict = function(nx) predict(f, nx))

assign_noise <- function(x, cl) {
  noise <- cl == 0L
  frac <- mean(noise)
  if (all(noise)) return(list(cluster = rep(1L, length(cl)), noise_frac = 1))
  if (any(noise)) {
    tr <- which(!noise); ns <- which(noise)
    d <- as.matrix(dist(x))[ns, tr, drop = FALSE]
    cl[ns] <- cl[tr][max.col(-d, ties.method = "first")]
  }
  list(cluster = as.integer(factor(cl)), noise_frac = frac)
}
pick_by_k <- function(candidates, k) {
  best <- NULL; best_score <- c(Inf, Inf)
  for (cl in candidates) {
    nc <- length(setdiff(unique(cl), 0L))
    score <- c(abs(nc - k), mean(cl == 0L))
    if (score[1L] < best_score[1L] || (score[1L] == best_score[1L] && score[2L] < best_score[2L])) {
      best <- cl; best_score <- score
    }
  }
  best
}
dbscan_k <- function(x, k) {
  minpts <- max(4L, min(ncol(x) + 1L, 10L))
  kd <- dbscan::kNNdist(x, k = minpts - 1L)
  grid <- quantile(kd, probs = c(seq(0.05, 0.95, by = 0.05), 0.97, 0.99, 1))
  grid <- sort(unique(c(grid, max(kd) * c(1.25, 1.5, 2))))
  pick_by_k(lapply(grid, function(e) dbscan::dbscan(x, eps = e, minPts = minpts)$cluster), k)
}
hdbscan_k <- function(x, k) {
  grid <- sort(unique(pmin(c(3L, 5L, 8L, 12L, 20L, 30L), floor(nrow(x) / 2))))
  grid <- grid[grid >= 2L]
  pick_by_k(lapply(grid, function(m) dbscan::hdbscan(x, minPts = m)$cluster), k)
}
density_result <- function(x, cl) { a <- assign_noise(x, cl); knn_wrap(x, a$cluster, a$noise_frac) }

# ---- method table ----------------------------------------------------------
cmp_methods <- function(include_kmodes = FALSE) {
  m <- list(
    LRS = list(family = "LRS", pkgs = character(),
               fit = function(x, k) lrs_wrap(fit_recursive_linear(x, k, min_size = 3L))),
    LRS_Lloyd = list(family = "LRS", pkgs = character(), fit = function(x, k) {
      f <- fit_recursive_linear(x, k, min_size = 3L)
      km <- refine_with_kmeans(f, x)
      if (is.null(km)) lrs_wrap(f) else center_wrap(km$cluster, km$centers)
    }),
    LRS_margin = list(family = "LRS", pkgs = character(),
                      fit = function(x, k) lrs_wrap(fit_recursive_linear(x, k, min_size = 3L, margin_weight = 10))),
    LRS_sparse = list(family = "LRS", pkgs = character(),
                      fit = function(x, k) lrs_wrap(fit_recursive_linear(x, k, min_size = 3L, sparse = TRUE))),
    LRS_SVM = list(family = "LRS", pkgs = "e1071",
                   fit = function(x, k) lrs_wrap(fit_recursive_linear(x, k, min_size = 3L, svm = TRUE))),
    LRS_parallel = list(family = "LRS", pkgs = character(), fit = function(x, k) {
      f <- lrs_parallel(x, k, min_size = 3L, margin_weight = 10)
      list(cluster = f$cluster, predict = function(nx) predict(f, nx))
    }),
    kmeans_1start = list(family = "partitioning", pkgs = character(), fit = function(x, k) {
      km <- kmeans(x, k, nstart = 1L, iter.max = 100L); center_wrap(km$cluster, km$centers)
    }),
    kmeans_pp = list(family = "partitioning", pkgs = character(), fit = function(x, k) {
      km <- kmeans_plus_plus(x, k, 10L)
      if (is.null(km)) stop("kmeans_plus_plus returned NULL") else center_wrap(km$cluster, km$centers)
    }),
    bisecting = list(family = "partitioning", pkgs = character(), fit = function(x, k) {
      f <- fit_bisecting_kmeans(x, k, 10L); center_wrap(f$cluster, f$centers)
    }),
    pam = list(family = "partitioning (k-medoids)", pkgs = "cluster", fit = function(x, k) {
      cl <- cluster::pam(x, k)$clustering; center_wrap(cl, means_of(x, cl))
    }),
    clara = list(family = "partitioning (k-medoids)", pkgs = "cluster", fit = function(x, k) {
      cl <- cluster::clara(x, k, samples = 20L)$clustering; center_wrap(cl, means_of(x, cl))
    }),
    fuzzy_cmeans = list(family = "partitioning", pkgs = "e1071", fit = function(x, k) {
      cm <- e1071::cmeans(x, centers = k, m = 2, iter.max = 100); center_wrap(cm$cluster, cm$centers)
    }),
    sparse_kmeans = list(family = "partitioning", pkgs = "sparcl", fit = function(x, k) {
      perm <- sparcl::KMeansSparseCluster.permute(x, K = k, nperms = 5, silent = TRUE)
      fit <- sparcl::KMeansSparseCluster(x, K = k, wbounds = perm$bestw, silent = TRUE)[[1L]]
      cl <- as.integer(fit$Cs); ctr <- means_of(x, cl); w <- fit$ws
      list(cluster = cl, predict = function(nx) {
        d <- sapply(seq_len(nrow(ctr)), function(j) drop(sweep(nx, 2L, ctr[j, ], "-")^2 %*% w))
        if (is.null(dim(d))) d <- matrix(d, nrow = nrow(nx))
        max.col(-d, ties.method = "first")
      })
    }),
    ward = list(family = "hierarchical", pkgs = character(), fit = function(x, k) {
      cl <- cutree(hclust(dist(x), "ward.D2"), k = k); center_wrap(cl, means_of(x, cl))
    }),
    hclust_average = list(family = "hierarchical", pkgs = character(),
                          fit = function(x, k) knn_wrap(x, cutree(hclust(dist(x), "average"), k = k))),
    hclust_single = list(family = "hierarchical", pkgs = character(),
                         fit = function(x, k) knn_wrap(x, cutree(hclust(dist(x), "single"), k = k))),
    hclust_complete = list(family = "hierarchical", pkgs = character(),
                           fit = function(x, k) knn_wrap(x, cutree(hclust(dist(x), "complete"), k = k))),
    mclust = list(family = "model-based", pkgs = "mclust", fit = function(x, k) {
      if (!"package:mclust" %in% search()) suppressPackageStartupMessages(library("mclust", character.only = TRUE))
      m <- mclust::Mclust(x, G = k, verbose = FALSE)
      if (is.null(m) || is.null(m$classification)) stop("Mclust returned no classification")
      list(cluster = as.integer(m$classification),
           predict = function(nx) as.integer(predict(m, newdata = nx)$classification))
    }),
    spectral = list(family = "spectral", pkgs = "kernlab", fit = function(x, k) {
      sp <- kernlab::specc(as.matrix(x), centers = k)
      cl <- tryCatch(as.integer(sp@.Data), error = function(e) as.integer(as.vector(sp)))
      knn_wrap(x, cl)
    }),
    dbscan = list(family = "density", pkgs = "dbscan", fit = function(x, k) density_result(x, dbscan_k(x, k))),
    hdbscan = list(family = "density", pkgs = "dbscan", fit = function(x, k) density_result(x, hdbscan_k(x, k)))
  )
  if (include_kmodes) m$kmodes_binned <- list(family = "categorical", pkgs = "klaR", fit = function(x, k) {
    cols <- lapply(seq_len(ncol(x)), function(j) {
      b <- unique(quantile(x[, j], probs = seq(0, 1, 0.2)))
      if (length(b) < 3L) factor(rep("a", nrow(x))) else cut(x[, j], breaks = b, include.lowest = TRUE)
    })
    df <- as.data.frame(setNames(cols, paste0("v", seq_along(cols))))
    knn_wrap(x, as.integer(klaR::kmodes(df, modes = k, iter.max = 20)$cluster))
  })
  have <- vapply(m, function(z) all(vapply(z$pkgs, requireNamespace, logical(1L), quietly = TRUE)),
                 logical(1L))
  if (any(!have)) {
    need <- unique(unlist(lapply(m[!have], `[[`, "pkgs")))
    message("Skipped (package missing): ", paste(names(m)[!have], collapse = ", "),
            "\nInstall with: install.packages(c(", paste0('"', need[!vapply(need, requireNamespace,
                                                                            logical(1L), quietly = TRUE)], '"', collapse = ", "), "))")
  }
  m[have]
}

# ---- smoke test --------------------------------------------------------------
# Runs every method on a small 2-D and a 10-D dataset and prints OK or the real error.
smoke_test <- function(include_kmodes = FALSE, methods = cmp_methods(include_kmodes)) {
  restore <- local_seed(1L)
  on.exit(restore())
  datasets <- list(`2D` = simulate_clusters("separated", n = 120, p = 2, k = 3)$x,
                   `10D` = simulate_clusters("separated", n = 120, p = 10, k = 3)$x)
  status <- vapply(names(methods), function(nm) {
    msgs <- vapply(names(datasets), function(dn) {
      x <- datasets[[dn]]
      tryCatch({
        f <- suppressWarnings(methods[[nm]]$fit(x, 3L))
        if (is.null(f) || is.null(f$cluster)) stop("returned no clustering")
        if (length(f$cluster) != nrow(x)) stop("wrong number of labels")
        if (length(f$predict(x[1:5, , drop = FALSE])) != 5L) stop("predict() gave the wrong length")
        "OK"
      }, error = function(e) paste0(dn, ": ", conditionMessage(e)))
    }, character(1L))
    if (all(msgs == "OK")) "OK" else paste(msgs[msgs != "OK"], collapse = " | ")
  }, character(1L))
  cat(sprintf("%-16s %s\n", names(status), status), sep = "")
  invisible(status)
}

# ---- study -----------------------------------------------------------------
# Stops a fit that runs longer than `sec` seconds (reported as a failure with a timeout message).
with_timeout <- function(expr, sec) {
  if (is.finite(sec)) {
    setTimeLimit(elapsed = sec, transient = TRUE)
    on.exit(setTimeLimit(elapsed = Inf, cpu = Inf, transient = TRUE), add = TRUE)
  }
  expr
}

# Fit every method on (xtr), evaluate on the training data and on (xte, yte).
# `ytr`/`yte` may contain NA (outliers): they are ignored by the label-based metrics.
eval_split <- function(xtr, ytr, xte, yte, k, methods, err_env, timeout = Inf) {
  rows <- lapply(names(methods), function(nm) {
    t0 <- proc.time()[["elapsed"]]
    issue <- NA_character_
    record <- function(stage, msg) {
      issue <<- paste(stage, msg, sep = " - ")
      assign(nm, issue, envir = err_env)
      NULL
    }
    f <- tryCatch(suppressWarnings(with_timeout(methods[[nm]]$fit(xtr, k), timeout)),
                  error = function(e) record("fit", conditionMessage(e)))
    sec <- proc.time()[["elapsed"]] - t0
    blank <- data.frame(method = nm, family = methods[[nm]]$family, achieved_k = NA_integer_,
                        within_ss = NA_real_, silhouette = NA_real_, ari = NA_real_, nmi = NA_real_,
                        test_ari = NA_real_, noise_frac = NA_real_, seconds = sec, error = issue)
    if (is.null(f)) {
      if (is.na(issue)) record("fit", "no fit returned")
      blank$error <- issue
      return(blank)
    }
    ev <- tryCatch(evaluate_clustering(xtr, f$cluster, ytr),
                   error = function(e) record("metrics", conditionMessage(e)))
    if (is.null(ev)) {
      blank$error <- issue
      return(blank)
    }
    blank$achieved_k <- ev$k
    blank$within_ss <- ev$within_ss
    blank$silhouette <- ev$silhouette
    blank$ari <- ev$ari
    blank$nmi <- ev$nmi
    blank$test_ari <- tryCatch(adjusted_rand(yte, f$predict(xte)), error = function(e) {
      record("prediction", conditionMessage(e))
      NA_real_
    })
    blank$error <- issue
    if (!is.null(f$noise_frac)) blank$noise_frac <- f$noise_frac
    blank
  })
  do.call(rbind, rows)
}

eval_dataset <- function(d, methods, err_env) {
  n <- nrow(d$x)
  idx <- sample.int(n, floor(n / 2))
  eval_split(d$x[idx, , drop = FALSE], d$truth[idx], d$x[-idx, , drop = FALSE], d$truth[-idx],
             d$k, methods, err_env)
}

paired_vs <- function(res, focus, metric = "ari") {
  out <- list()
  for (sc in unique(res$scenario)) {
    sub <- res[res$scenario == sc, ]
    w <- tapply(sub[[metric]], list(sub$case, sub$method), mean)
    for (f in intersect(focus, colnames(w))) for (b in setdiff(colnames(w), f)) {
      ok <- is.finite(w[, f]) & is.finite(w[, b])
      if (sum(ok) < 3L) next
      d <- w[ok, f] - w[ok, b]
      pv <- tryCatch(suppressWarnings(wilcox.test(d, exact = FALSE)$p.value), error = function(e) NA_real_)
      out[[length(out) + 1L]] <- data.frame(scenario = sc, metric = metric, focus = f, baseline = b,
                                            n = sum(ok), mean_diff = round(mean(d), 3), wins = sum(d > 1e-9), ties = sum(abs(d) <= 1e-9),
                                            losses = sum(d < -1e-9), p_value = pv)
    }
  }
  tab <- do.call(rbind, out)
  if (!is.null(tab)) tab$p_holm <- p.adjust(tab$p_value, "holm")
  tab
}

plot_heat <- function(tab, file, main) {
  png(file, width = 1700, height = 750, res = 120); par(mar = c(9, 9, 3, 1))
  nr <- nrow(tab); nc <- ncol(tab)
  image(seq_len(nc), seq_len(nr), t(tab[nr:1L, , drop = FALSE]), axes = FALSE, xlab = "", ylab = "",
        col = hcl.colors(50, "YlGnBu", rev = TRUE), zlim = c(0, 1), main = main)
  axis(1, seq_len(nc), colnames(tab), las = 2, cex.axis = 0.8)
  axis(2, seq_len(nr), rev(rownames(tab)), las = 1, cex.axis = 0.9)
  for (i in seq_len(nr)) for (j in seq_len(nc)) text(j, nr - i + 1L, sprintf("%.2f", tab[i, j]), cex = 0.65)
  dev.off()
}

compare_all <- function(quick = TRUE, output_dir = "lrs_comparison_all", seed = 2024L,
                        include_kmodes = FALSE, scenarios = NULL, p_values = NULL, k_values = NULL,
                        n = 240L, reps = NULL) {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  restore <- local_seed(seed)
  on.exit(restore())
  if (is.null(scenarios)) scenarios <- if (quick) c("separated", "overlap", "elongated", "unequal_size", "bands", "moons", "rings")
  else c("separated", "overlap", "weak", "unequal_size", "unequal_var", "elongated", "rotated", "bands", "moons", "rings")
  if (is.null(p_values)) p_values <- if (quick) c(2L, 10L) else c(2L, 10L, 50L)
  if (is.null(k_values)) k_values <- if (quick) c(3L, 4L) else c(3L, 4L, 6L)
  if (is.null(reps)) reps <- if (quick) 5L else 30L

  message("Smoke test of all methods:")
  status <- smoke_test(include_kmodes)
  methods <- cmp_methods(include_kmodes)
  bad <- names(status)[status != "OK"]
  if (length(bad)) message("EXCLUDED from the study (fix or report these errors): ", paste(bad, collapse = ", "))
  methods <- methods[setdiff(names(methods), bad)]

  design <- expand.grid(scenario = scenarios, p = p_values, k = k_values, rep = seq_len(reps),
                        stringsAsFactors = FALSE)
  design <- design[!(design$scenario %in% c("moons", "rings")) | design$k == k_values[1L], ]
  err_env <- new.env()
  out <- vector("list", nrow(design))
  for (i in seq_len(nrow(design))) {
    s <- design[i, ]
    if (i %% 10L == 1L || i == nrow(design)) message(sprintf("  dataset %d / %d (%s, p=%d, k=%d)", i, nrow(design), s$scenario, s$p, s$k))
    d <- simulate_clusters(s$scenario, n, s$p, s$k)
    r <- eval_dataset(d, methods, err_env)
    r$scenario <- s$scenario; r$p <- s$p; r$k <- d$k; r$rep <- s$rep
    r$case <- sprintf("%s|p%d|k%d|r%d", s$scenario, s$p, d$k, s$rep)
    out[[i]] <- r
  }
  res <- do.call(rbind, out)
  write.csv(res, file.path(output_dir, "comparison_all_results.csv"), row.names = FALSE, na = "")

  failed <- !is.na(res$error) | is.na(res$within_ss) | (!is.na(res$achieved_k) & res$achieved_k < res$k)
  cat("\n=== Failure rate (no result, or fewer than k clusters) ===\n")
  print(round(sort(tapply(failed, res$method, mean), decreasing = TRUE), 2))
  errs <- unlist(as.list(err_env))
  if (length(errs)) { cat("\nLast error message per method:\n"); print(errs) }

  tab <- tapply(res$ari, list(res$scenario, res$method), mean, na.rm = TRUE)
  cat("\n=== Mean ARI (rows = scenario, columns = method) ===\n"); print(round(tab, 2))
  cat("\n=== Best method per scenario ===\n")
  fam <- tapply(res$family, res$method, `[`, 1L)
  for (sc in rownames(tab)) {
    v <- sort(tab[sc, ], decreasing = TRUE); isl <- fam[names(v)] == "LRS"
    cat(sprintf("%-13s best: %-15s %.2f | best LRS: %-13s %.2f | best non-LRS: %-15s %.2f\n", sc,
                names(v)[1L], v[1L], names(v)[isl][1L], v[isl][1L], names(v)[!isl][1L], v[!isl][1L]))
  }
  rk <- t(apply(tapply(res$ari, list(res$case, res$method), mean), 1L, function(v) rank(-v, ties.method = "average", na.last = "keep")))
  cat("\n=== Mean rank over all datasets (1 = best) ===\n"); print(round(sort(colMeans(rk, na.rm = TRUE)), 2))
  cat("\n=== Best method per family (mean ARI over all datasets) ===\n")
  fm <- tapply(res$ari, list(res$family, res$method), mean, na.rm = TRUE)
  for (f in rownames(fm)) { v <- sort(fm[f, ], decreasing = TRUE); cat(sprintf("%-26s %-15s %.3f\n", f, names(v)[1L], v[1L])) }
  cat("\n=== Out-of-sample ARI (mean) ===\n")
  print(round(tapply(res$test_ari, list(res$scenario, res$method), mean, na.rm = TRUE), 2))
  if (any(!is.na(res$noise_frac))) {
    cat("\n=== Share of points labelled noise by density methods ===\n")
    nf <- tapply(res$noise_frac, list(res$scenario, res$method), mean, na.rm = TRUE)
    print(round(nf[, colSums(!is.na(nf)) > 0, drop = FALSE], 2))
  }
  cat("\n=== Seconds per fit (mean) ===\n"); print(round(sort(tapply(res$seconds, res$method, mean, na.rm = TRUE)), 3))

  tests <- paired_vs(res, intersect(c("LRS", "LRS_Lloyd", "LRS_margin"), unique(res$method)))
  if (!is.null(tests)) write.csv(tests, file.path(output_dir, "comparison_paired_tests.csv"), row.names = FALSE)

  plot_heat(tab, file.path(output_dir, "fig_ari_heatmap.png"), "Mean ARI by scenario and method")
  png(file.path(output_dir, "fig_ari_boxplots.png"), width = 1800, height = 380 * ceiling(length(unique(res$scenario)) / 2), res = 110)
  par(mfrow = c(ceiling(length(unique(res$scenario)) / 2), 2), mar = c(8, 4, 3, 1))
  for (sc in unique(res$scenario)) boxplot(ari ~ method, data = res[res$scenario == sc, ], las = 2, main = sc, ylab = "ARI", xlab = "", ylim = c(-0.1, 1))
  dev.off()
  message("Done. Output in: ", normalizePath(output_dir))
  invisible(list(results = res, table = tab, tests = tests, status = status, errors = errs))
}

# Real data: iris (true species) plus unlabelled sets judged by silhouette and within-SS.
compare_real <- function(include_kmodes = FALSE, methods = cmp_methods(include_kmodes), runs = 5L) {
  sets <- list(iris = list(x = scale(iris[, 1:4]), k = 3L, truth = as.integer(iris$Species)),
               faithful = list(x = scale(faithful), k = 2L, truth = NULL),
               USArrests = list(x = scale(USArrests), k = 3L, truth = NULL))
  rows <- list()
  for (ds in names(sets)) for (nm in names(methods)) {
    ev <- lapply(seq_len(runs), function(i) tryCatch({
      f <- suppressWarnings(methods[[nm]]$fit(sets[[ds]]$x, sets[[ds]]$k))
      evaluate_clustering(sets[[ds]]$x, f$cluster, sets[[ds]]$truth)
    }, error = function(e) {warning(ds, " / ", nm, " - ", conditionMessage(e)); NULL}))
    ev <- do.call(rbind, ev[!vapply(ev, is.null, logical(1L))])
    if (is.null(ev)) next
    rows[[length(rows) + 1L]] <- data.frame(dataset = ds, method = nm, k_found = round(mean(ev$k), 1),
                                            wss = mean(ev$within_ss), silhouette = mean(ev$silhouette),
                                            ari = if ("ari" %in% names(ev)) mean(ev$ari) else NA_real_)
  }
  tab <- do.call(rbind, rows)
  print(tab, row.names = FALSE, digits = 3)
  invisible(tab)
}
