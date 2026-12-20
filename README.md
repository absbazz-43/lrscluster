# lrsclust

Clustering by **Linear Recursive Splitting (LRS)**: `k` clusters are grown by recursive
hyperplane cuts that maximise between-cluster variance, with optional

* **margin-aware scoring** (`margin_weight`) for gap-separated and elongated clusters,
* **SVM boundary refinement** (`svm = TRUE`) for better out-of-sample assignment,
* **sparse cuts** (`sparse = TRUE`) that use few features.

```r
# install.packages("devtools")
devtools::install_local("lrsclust")     # or devtools::load_all("lrsclust")
library(lrsclust)

d   <- simulate_clusters("overlap", n = 200, p = 2, k = 4)
fit <- lrs(d$x, k = 4, min_size = 3)
fit
predict(fit, d$x[1:5, ])
plot_recursive_linear(fit, d$x, d$truth)
```

## What the benchmarks show (see `inst/benchmarks/`)

Replace this section with the final numbers from `run_full_study(quick = FALSE)`.
Findings from the development runs (small repetitions, to be confirmed):

* Variance-only LRS reaches the same within-cluster variance as k-means++ with restarts on
  real data, deterministically in 2D; it is not better than k-means on its own objective.
* Plain LRS equals bisecting k-means with an exact 2-means solver (proof in `inst/theory/LRS_theory.md`).
* `margin_weight > 0` recovers gap-separated bands where k-means, Ward and bisecting
  k-means fail, at some cost in within-cluster variance on data without gaps.
* `sparse = TRUE` degraded more slowly than k-means++ as noise features were added.

## Learn it step by step

* `vignette("beginners-guide", package = "lrsclust")`: a full walk-through from data to clusters.
* `inst/examples/beginner_workflow.R`: the same workflow as one script to copy and run.
* `lrs_report(x)`: one call that chooses k, fits, explains the rules and checks quality.
* `inst/benchmarks/analyze_study.R`: plain-language summaries of the benchmark output.

## Further tools

* `select_k()` chooses the number of clusters (gap statistic or silhouette) from ONE LRS fit,
  because best-first growth gives nested solutions (`partition_at_k()`).
* `lrs_parallel()` places `k - 1` **parallel** hyperplanes exactly by dynamic programming
  for each candidate direction, optionally rewarding gaps (`margin_weight`).

## Limitations

Clusters are convex polytopes (like k-means): non-convex shapes such as moons and rings
are not recovered. LRS is slower than k-means in R (roughly an order of magnitude).

## Citation

Add after publication.

## Reproducing the benchmarks

```r
devtools::load_all("lrsclust")
source("lrsclust/inst/benchmarks/lrs_experiments.R")
diagnose_methods()                    # every method should print OK
out <- run_full_study(quick = TRUE)   # minutes; quick = FALSE for the full study
```
Choose the margin weight on one seed and confirm it on another: `run_full_study(seed = 7)`.
