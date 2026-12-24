# Selecting k with recursive LRS tests

Extract the folder, open **lrsclust.Rproj** in RStudio and run `source("run_auto.R")`. It fits a simulated band example and saves the training labels, a decision table, model and plot to **results/**. Repeating this example replaces only the auto example outputs. Open **automatic/LRS_automatic_selection.pdf** for the study. The previous study in **study/** evaluated other settings and is unchanged.

## Use

```r
source("load_lrs.R")
x <- iris[, 1:4]
fit <- lrs(x, k = "auto", standardize = TRUE, seed = 42)
fit$achieved_k
fit$selection_table
fit$selection_settings
fit$cap_reached
summary(fit)
predict(fit, x[1:5, , drop = FALSE])
# Original parametric bootstrap proposal
boot <- lrs_auto(x, null = "bootstrap", shrinkage = .1,
                 standardize = TRUE, seed = 42)
# Compare with existing selectors using the same split settings
choices <- lapply(c("auto","silhouette","gap"), function(method)
  select_k(x, k_max = 6, criterion = method, standardize = TRUE,
           margin_weight = 10, min_size = 5, seed = 42))
sapply(choices, function(s) s$k)
```

Use `select_k(..., criterion="auto")$selected_fit` to get the selected model. For the automatic test, fit and selected_fit coincide. The decision table has one row per proposed node. The returned model is the selected tree without any refitting. `lrs_report(x, k="auto", seed=42)` returns the profile, rules and metrics as well. For compatibility, calling select_k without a criterion still uses gap and lrs_report with k = NULL still uses silhouette. A numeric k still uses the original fixed-count fit. Automatic selection applies to recursive trees, including the margin, sparse and SVM options. The separate parallel dynamic program still requires k.

For a CSV, select only finite numeric predictors. Exclude IDs, labels, timestamps and any outcomes from the feature list. For example:

```r
source("automatic/example_csv.R")
ans <- auto_csv("my_data.csv", c("age", "income", "spending"),
                standardize = TRUE, B = 999, seed = 42)
ans$k
ans$decisions
write.csv(ans$data, "my_groups.csv", row.names = FALSE)
```

## How to decide

- Start with a scientifically plausible one-group model. Rotation is the default for a Gaussian cloud with unrestricted covariance. Bootstrap is a plug-in Gaussian alternative. Uniform is for independent coordinates with rectangular support. Do not select the reference giving the smallest p-value.
- The automatic defaults use margin weight 10 for the parallel-gap research question. Weight 0 gives variance-only LRS. This choice changes both the geometry and the reference distribution. Fix it before evaluation. Do not choose it using test labels. Set standardize explicitly when features have incomparable units. It defaults to FALSE here.
- Minimum leaf size defaults to the smaller of n and max(5, ceiling(0.03 n)). The cap is 8. If cap_reached is TRUE, the count may be truncated. Inspect the logged branches and compare a higher cap with the same seed. The algorithm does not force every available split.
- Automatic 2D search uses a five-degree grid to make resampling practical. Higher dimensions use the original projection search. Set search, angle_step, directions, n_random, n_pc, refine_iter, sparse, sparse_tol or SVM options explicitly if required. e1071 is needed only for SVM. A requested exact 2D search can be expensive. Every reference repeats all chosen search steps. Runtime grows with B, number of directions, sample size and dimensionality.
- With early_stop=TRUE the loop can stop when rejection is already impossible. The p_value column is then missing by design. p_low and p_high bound the result of completing the planned draws. Set early_stop=FALSE to request all nodewise p-values. Increasing B improves precision. Use larger B and multiple predeclared seeds to examine borderline results before reporting a substantive conclusion.
- A split means the score crossed its local cutoff. A stop means insufficient evidence. too_small and no_cut mean no test was possible. cap marks eligible or unevaluated branches left at the upper limit. Returning one group is compatible with low power and does not establish homogeneity.

## Method and root calibration

At a node containing m rows, candidate LRS splits use the existing score

    T = (mL mR / m) ||meanL - meanR||^2 / TSS
        + lambda (4 mL mR / m^2) gap / sd(projection).

The statistic is the final score returned by the configured search, including any sparse and SVM refinements. This is not generally the global maximum. LRS evaluates both children of each accepted split and expands the passing candidate with greatest node TSS times T. The fitted k equals one plus the number of executed splits.

The root cutoff is alpha = 0.05. The local threshold is a = alpha (m-1)/(n-1). Child budgets sum to less than the parent budget. That identity alone does not prove strong family-wise control in the adaptively selected tree. The reference count is M = max(B, ceiling(1/a)-1) to allow rejection. Default B is 199. For each draw redo the entire local search. The rank calculation is (1 + number of reference scores at least as large as T) / (M + 1). Numerical near-ties are counted against splitting. A reference with no feasible cut cannot exceed a feasible observed split.

For the rotation reference, center the node matrix Z. Write Z = U D V' and draw a fresh orthonormal frame Q in the subspace perpendicular to the all-ones vector using Gaussian QR with sign correction. Use Q D V' as the reference. Each draw has centered cross-product V D^2 V'. Under independent Gaussian rows with a common mean and covariance, left orthogonal transformations fixing the all-ones vector preserve the null distribution. Conditional on the mean and centered cross-product, the residual orientation is invariant. Thus observed and independently rotated scores are exchangeable under this root null with predeclared settings and identical search randomization. The rank test is conservative with ties. No covariance inversion is needed. Root standardization is determined by the conditioned statistics.

For the Gaussian bootstrap, S is the sample covariance. Reference rows have mean zero and covariance (1-rho) S + rho diag(S), with rho = 0.1 by default. The thin SVD implementation avoids a dense inverse. This is a plug-in approximation. For the independent uniform reference, condition separately on each coordinate's minimum and maximum, draw m-2 independent uniforms between them and randomly permute the m values independently by column. For these two alternatives, repeat root standardization on the reference when enabled.

Under a single correctly modeled Gaussian cloud any split first requires root rejection. This supports a global-null argument for the rotation option. Descendants were selected by their ancestors, so a fresh Gaussian distribution at each child need not be valid, even for Gaussian mixture components. Interpret child ranks as exploratory stopping diagnostics. No general guarantee on the number of recovered groups or on strong family-wise error is claimed. Data-driven hyperparameter or model selection outside the resampling loop can invalidate root calibration.

## Validation files

- **automatic/replicates.csv** contains the automatic rotation, matched gap and silhouette runs plus a smaller parametric bootstrap check. **summary.csv** reports Wilson intervals for exact counts. **paired.csv** reports exact paired discordance tests and Holm adjustments across eight contrasts. Pooled tests describe these scenarios only. ARI is measured on 100 held-out rows. Null datasets have no ARI.
- **automatic/validate.R** defines the independent evaluation panel. It uses new random seeds and the previous R generator. The nine two-dimensional geometries each have 30 replicates. G2, G3 and G4 have five predictors, two signal dimensions, separation 6 and 30 replicates each. Normal, uniform and equicorrelated Gaussian (correlation 0.8) clouds each have 100 replicates. These use 160 training rows. The wide check uses 10 replicates with 60 training rows, 80 predictors, two groups and separation 8. A separate five-replicate exploratory pilot preceded this panel.
- The matched comparison uses k_max 6, margin weight 10, matched minimum leaf sizes and directions, 99 rotation draws before resolution adjustment and 10 gap references. Bootstrap uses the first 20 replicates of six conditions. The previous 13/270 result used different settings and datasets. Compare selectors within the new paired panel.
- **automatic/sensitivity.R** reruns the 100 uniform datasets under their matching reference and examines four weights on Iris and one band example. The sensitivity results reuse data. They are not additional independent validation.
- Use `source("automatic/test_auto.R")` and `source("run_tests.R")` for checks. Use `source("automatic/validate.R")` and `source("automatic/sensitivity.R")` to refit the panel. This can take substantial time. On Linux or macOS set `Sys.setenv(LRS_WORKERS=4)` for parallel execution. Checkpoints persist under automatic/checkpoints. Use a clean copy if settings change. To rebuild the tables and PDF from saved data, source **automatic/summary.R** then **automatic/report.R**. No installation is required for the default selector.
- The earlier package metadata remains provisional. The project runs from source. The automated selection study is independent of the original study's optional dependencies.

## Related methods

1. Kimes PK, Liu Y, Hayes DN, Marron JS. Statistical significance for hierarchical clustering. Biometrics 73 (2017), 811-821. https://doi.org/10.1111/biom.12647
2. Langsrud O. Rotation tests. https://www.langsrud.com/stat/rotation.htm
3. Tibshirani R, Walther G, Hastie T. Estimating the number of clusters in a data set via the gap statistic. JRSS B 63 (2001), 411-423.

The combination here is an implementation for LRS. Related significance-based methods predate it. Novelty and validation on independent real datasets remain open.
