# Revised paper

See Paper1/README.md and run `source("PAPER_VARIANTS.R")` from this project root. The current manuscript is Paper1/LRS_Paper_1_revised.tex and its compiled PDF.

# Start with the visual guide

Open **results/beginner_iris/LRS_visuals.pdf** to explore the Iris example without running R.
Open **results/beginner_iris/LRS_3D.html** in a browser to rotate the points.
To reproduce both, open **lrsclust.Rproj** and run `source("START_HERE.R")`.
For your own data, follow section 1 of that script. Choose a test position in section 8.
See **VISUALS.md** for a walkthrough and **study/visual_comparison.pdf** for the benchmark plots.

# Automatic cluster selection

Run `source("run_auto.R")` in the project root. Read **AUTOMATIC.md** and **automatic/LRS_automatic_selection.pdf** first. The previous fixed-count study and tests are retained below.

# Completed study

Open **study/LRS_benchmark.pdf** or run `source("view_study.R")` to inspect the completed results. See **STUDY.md** for all comparison settings. The older examples and development notes follow.

# lrsclust | Linear Recursive Splitting

This is a source project for testing the LRS methodology before packaging. No installation or internet access is required for the main workflow. Use R 4.1 or later. The supplied validation logs were generated with R 4.5.0 on Linux.

## Start here

1. Extract the entire ZIP. Open **lrsclust.Rproj** in RStudio.
2. In the Console, run `source("run_all.R")`.
3. Look for **All applicable tests passed**. The Iris example then prints the rules and scores and writes seven files to `results/`. Rerunning replaces those example files.

From a terminal in this folder, use `Rscript --vanilla run_all.R`. For tests alone run `source("run_tests.R")`. The tests skip optional SVM fits if e1071 is absent. To enable them, run `install.packages("e1071")` once in R and rerun the tests. The code does not install packages automatically.

## Fit and predict

```r
source("load_lrs.R")
x <- iris[, 1:4]
fit <- lrs(x, k = 3, min_size = 3, standardize = TRUE, seed = 7)
summary(fit)
table(fit$cluster)
predict(fit, x[1:5, 4:1])
cluster_profile(fit, x)
explain_splits(fit)
evaluate_clustering(scale(x), fit$cluster, iris$Species)
```

The example uses the four measurements for fitting. Species is used only to evaluate agreement. In the included run, a fixed three-group fit gave an average silhouette of 0.460. The highest silhouette for two through six groups occurred at two groups (0.582). These answer different questions. The PDF is a separate two-feature fit so that the actual split lines can be drawn.

## Choose the number of clusters

```r
choice <- select_k(x, k_max = 6, criterion = "silhouette",
                   min_size = 3, standardize = TRUE, seed = 7)
choice$table
predict(choice$selected_fit, x[1:5, ])
gap <- select_k(x, k_max = 6, criterion = "gap", B = 20,
                min_size = 3, standardize = TRUE, seed = 7)
gap$table
report <- lrs_report(x, k_max = 6, truth = iris$Species, seed = 7)
```

Use `choice$selected_fit` for the selected model. `choice$fit` is the larger tree used to score all candidates. `lrs_report()` uses silhouette by default when k is omitted. Silhouette does not test one group against two. With no valid partition it returns a one-group fallback. Gap requires B of at least two. Rows with zero dispersion or missing reference paths have undefined log gaps and are excluded. Reference samples are drawn directly in the analysis coordinates.

## Use your own CSV

```r
source("examples/own_data.R")
# Replace the path and feature names with your own.
result <- cluster_csv("my_data.csv", c("age", "income", "spending"), k = 3)
write.csv(result$data, "my_clusters.csv", row.names = FALSE)
saveRDS(result$fit, "my_model.rds")
```

Omit k for silhouette selection. Select numeric predictors explicitly. Exclude IDs and known labels. Handle missing and nonfinite values before fitting. Named features are matched by name when both inputs have names. Unnamed inputs require the training order. Keep a single row two-dimensional with `drop = FALSE`. Use the original training row order for profiles. After restarting R, source the loader before predicting from a saved RDS.

## Other variants

```r
d <- simulate_design(n = 150, p = 15, k = 3, separation = 5)
sparse_fit <- lrs(d$x, 3, sparse = TRUE, margin_weight = 1, seed = 15)
if (requireNamespace("e1071", quietly = TRUE)) {
  full <- lrs(d$x, 3, sparse = TRUE, margin_weight = 1, svm = TRUE, seed = 15)
}
bands <- simulate_clusters("bands", 90, 2, 3)
parallel_fit <- lrs(bands$x, 3, method = "parallel", margin_weight = 10, seed = 15)
polished <- refine_with_kmeans(fit, x)
```

Set `set.seed()` before simulating data if you want to reproduce a dataset. A fit's seed affects fitting only. Margin weights are examples, not universal recommendations. Lloyd polishing returns a separate kmeans object in the fit coordinates and can change the tree assignments.

## Project map

| Location | Contents |
|---|---|
| R/ | 13 core source files, including prediction, explanation, evaluation, simulation and plotting |
| tests/regression.R | Automated checks on the public functions |
| run_tests.R | Test runner and integration checks for study scripts |
| examples/ | Iris workflow and a CSV helper |
| results/ | Generated example outputs, recreated by the full runner |
| validation/ | Reference test logs and notes on changes and limits |
| inst/benchmarks/ | Three optional research scripts kept separate from the model |
| DESCRIPTION, NAMESPACE, .Rbuildignore | Draft package metadata, exports and file exclusions |

## Optional research studies

After loading `load_lrs.R`, run `source("load_studies.R")`. This loads functions only. For a short LRS-only check try the following.

```r
set.seed(2024)
study <- run_study(scenarios = "separated", p_values = 5, k_values = 3,
                   n = 100, reps = 2, methods = c("LRS", "LRS_sparse"))
print(study)
```

`compare_all()`, `scenario_study()` and `run_full_study()` are separate, potentially long experiments. Their optional comparison methods depend on local packages including cluster, e1071, mclust, kernlab, sparcl, dbscan and klaR. Inspect skipped methods, failure rates, achieved cluster counts and logged errors before interpreting results. Avoid changing the method list mid-study. The completed research benchmark has its own runner and settings in STUDY.md.

## Later package build

The project currently runs from source. The draft author field uses Bishal Sarker. Confirm authorship, maintainer contact and distribution license before release. The reserved-rights entry is provisional. Generate help pages and refresh NAMESPACE from the roxygen comments, then run package build and checks. Research scripts are intentionally excluded from the eventual build. No installed lrsclust package is required here.
