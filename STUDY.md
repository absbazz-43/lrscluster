# LRS comparative simulation study

Open **lrsclust.Rproj**. The completed report is **study/LRS_benchmark.pdf**. All paths below are relative to this project. Keep the project together when extracting it. The source package has not been built.

## Read the results immediately

```r
source("view_study.R")
show_scores("geometry")
show_scores("size", "median_seconds")
show_scores("features", methods = c("LRS", "LRS_sparse", "KM10", "KMpp", "SparseKM"))
show_scores("correlation", "NMI")
show_scores("curvature", "silhouette")
show_scores("groups", "DB_index")
subset(comparisons, group == "geometry" & method == "KMpp")
unique(scores$method)
unique(conditions$group)
source("study/check_results.R")
```

No optional dependencies are required for viewing, verifying or rebuilding the report. The score tables use full precision. A missing score means the method was outside that sweep or that the statistic was undefined. An error message is recorded separately for a failed fit.

## Reproduce

Use R 4.5.0 for closest agreement. Package versions are recorded in **study/session.txt**. For a short run on the first band dataset, install the packages once and run this code.

```r
install.packages(c("dbscan", "cluster", "e1071", "mclust", "kernlab", "sparcl"))
source("study/methods.R")
trial(design[38, ], 1, methods = c("LRS", "LRS_margin", "KMpp", "DB_free", "HDB_free"))
```

To reproduce every fit, work from a separate extracted copy. Run `source("run_benchmark.R")` in a fresh R session. The default is serial. On Linux or macOS, set `Sys.setenv(LRS_WORKERS = 4)` before running for forked workers. The main runner caps workers at two for the largest samples. Windows uses serial execution. Allow substantial time, particularly for Gap references, HDBSCAN and 500-dimensional projection searches. Per-job checkpoints go to **study/runs/** and **study/checks/**. Rerunning resumes those jobs and replaces the summary CSVs and PDF. Use a clean copy after modifying the design or code, so cached results are never mixed. The delivered ZIP contains consolidated results only.

To regenerate the PDF using the supplied results, run `source("study/report.R")`. To recalculate the summary tables from the supplied fit-level data, use `source("study/summarize.R")` in a clean copy first. The separate **run_all.R** checks the original LRS functionality and writes the Iris example, independent of the comparative study.

## Files in study/results

| File | Unit and use |
|---|---|
| design.csv | 62 condition IDs with all generator parameters |
| fits.csv | 40,350 primary and supplementary method fits. Join by id, rep and method |
| by_condition.csv | 1,345 method-by-condition summaries, each with 30 replicates |
| primary_means.csv | Equal-cell averages for the eight configurations covering all 60 structured conditions |
| paired_test_ARI.csv | Paired differences, 95% intervals, win/tie/loss counts, raw and Holm-adjusted p-values |
| paired_grid_means.csv | Differences averaged over each comparator's matched conditions |
| null_results.csv | Group discovery on one normal or uniform cloud |
| issues.csv | Warnings or errors from the main benchmark, with headers even when empty |
| band_runs.csv, band_sensitivity.csv | 900 paired evaluations and their summaries across rotation and scaling choices |
| stability_runs.csv, stability.csv | 2,380 full versus 80% refit pairs and their summaries |
| memory.csv | 56 one-dataset memory profiles, separate from fit timings |

## Design and labels

There are 30 replicates for each of 62 conditions, giving 1,860 simulated datasets. Data seed = 810000 + 100 times condition ID + replicate. See **study/methods.R** for separate, fixed fitting seeds. For each generated dataset, the first n shuffled rows train the model and another 100 test the assignment rule. Simulation parameters and rotations are shared across this split. Class sizes are fixed before shuffling, so this is a held-out split within each simulation. Small training samples may omit a rare group. Numeric predictors enter on their generated scales except in the explicit scaling sensitivity analysis. The study never supplies case labels to a fitting function.

The default is n = 160, p = 5, two informative coordinates, three balanced Gaussian groups and separation four. The Gaussian means form a polygon in two signal dimensions. Above two signal dimensions the generator draws random directions, so actual pairwise separations can vary. Each sweep changes a single design factor, with exceptions recorded in design.csv. Repeated baseline settings have independent replicates. The grid is not a factorial design, so it cannot identify general interaction effects. The broad average weights conditions equally and overrepresents Gaussian-like data relative to the nine shape tests.

- **Size** uses 50 through 10,000 training rows. **Features** uses 5 through 500 columns, including p greater than n. **Rotated** mixes the signal and noise coordinates by a random orthogonal transformation.
- **Groups**, **separation**, **signal**, **imbalance**, **outliers** and **correlation** vary the group count, separation, number of informative features, geometric size decay, contamination and correlation among noise predictors. Outliers are included when fitting and computing internal measures. Their unknown labels are excluded from ARI and NMI.
- **Curvature** adds a quadratic warp to Gaussian features. The **geometry** sweep has exactly two predictors. Linear groups occupy disjoint rectangles with centers four units apart and half-width one. Heavy tails use independent Student t noise with three degrees of freedom and unit variance. Density uses Gaussian standard deviations 0.22, 0.75 and 1.65. Other shapes are defined in **R/simulate_design.R**.
- **Null** uses one standard multivariate normal cloud or independent uniforms. There is no prescribed split. Only automatic-count LRS and free density methods are evaluated. Zero clusters means that all observations were marked as noise.
- **Band sensitivity** is a follow-up on the same 30 band datasets, using rotations of 0, 30 and 45 degrees before optional training-based scaling. It reuses the base data and must not be counted as independent evidence.

## Models and scope

The main eight configurations are LRS, KM1, KM10, KMpp, DB_free, DB_k, HDB_free and HDB_k. All cover the 60 structured cells. There are 26 configurations in total. The extended methods have targeted coverage. Use the matched rows in by_condition.csv for comparisons.

| Method | Settings and new-row assignment |
|---|---|
| LRS | Recursive tree, minimum leaf size 3. Default projected search above two dimensions. Tree routing for test rows |
| LRS_margin, LRS_sparse, LRS_SVM, LRS_full | Weight 10, sparse directions, SVM refinement or all three. 55 cells for each, with two extra high-dimensional cells for sparse LRS |
| LRS_Lloyd | Starts Lloyd iterations at LRS centroids and predicts by nearest center. Falls back to LRS if refinement fails |
| LRS_parallel | Weight 10, five-degree grid, exact thresholds conditional on direction, nine shape cells |
| LRS_gap | Gap statistic on one nested tree up to six leaves, 10 simulated references. Nine shape and two null cells |
| KM1, KM10, KMpp | Common Lloyd updates, 100 iterations maximum. Random initialization with 1 or 10 starts versus K-means++ with 10 starts |
| SparseKM | Sparse K-means from sparcl, fixed L1 bound 2, 10 starts. Weighted nearest center. Tested on predictor, rotation and signal sweeps |
| DB_free, DB_k | DBSCAN. minPts = p + 1 bounded to 4 through 10. Free uses the 90th percentile of the training distances to the minPts minus one nearest neighbor. Guided searches percentiles 50, 70, 80, 90, 95 and 99 |
| HDB_free, HDB_k | HDBSCAN. Free uses minPts 5 and guided tries 5, 10 and 15 |
| ward, pam, clara, bisecting, fuzzy_cmeans | Ward.D2, medoids, sampled medoids, bisecting K-means++ and fuzzy C-means. Test assignments use the nearest center, with group means for Ward, PAM and CLARA |
| hclust_single, hclust_average, hclust_complete | Single, average and complete linkage. Nearest training example for test rows |
| mclust, spectral | Gaussian mixtures with model-based prediction and kernlab spectral clustering with nearest-training-example assignment. Restricted to n at most 500 and p at most 25 |

The linkage, medoid, fuzzy and bisecting methods are evaluated up to n = 1,000. The five recursive variants run up to n = 1,000 and p = 100 plus the sparse extension. Parallel and gap searches are intentionally limited. No extrapolation fills untested cells. Separate older exploratory scripts in **inst/benchmarks/** have different grids and defaults. Use **run_benchmark.R** to reproduce this study.

## Interpret scores

- Higher ARI, NMI and silhouette are better. Lower Davies-Bouldin is better. A high silhouette can favor compact groups even when the true shapes are curved. Compare internal measures only with their valid counts. They use common rows sampled without replacement for n above 1,000.
- The primary measure is held-out ARI. It evaluates the fitted clustering plus its assignment rule. For transductive methods this is a practical extension. It is not an intrinsic out-of-sample score of the original algorithm.
- Guided density methods choose the closest non-noise cluster count to the supplied k, then the smallest noise fraction, then the first candidate. The free settings are single heuristics, not an exhaustive unsupervised search. The tuning column stores DBSCAN epsilon or HDBSCAN minPts. All other structured fits receive true k except LRS_gap. Compare free methods with LRS_gap to assess the unknown-count setting.
- Raw ARI groups all noise under one label. For completed train ARI, NMI and test prediction, noise and new points inherit the nearest non-noise training label. An all-noise run receives one fallback group for completed scores. Check raw ARI, noise fraction and achieved k jointly. Sparse noise coverage can make completed scores misleading.
- Paired differences equal LRS minus comparator. Positive values favor LRS. Each cell uses a paired t interval over the 30 test ARI differences. Holm adjustment covers all cell-level comparisons. Exact ties use tolerance 1e-9. The separate 0.05 band in the grid summary is descriptive. It is not a formal equivalence test. Grid intervals are normal approximations using the sum of independent cell-mean variances divided by the squared cell count. They quantify Monte Carlo variability for this grid only.
- Stability uses 10 replicates per selected cell. Remove 20% of training rows, change initialization and compute ARI between partitions of shared rows. High agreement can be trivial when both return one group. Check nontrivial counts. The geometry panel excludes LRS_gap here. The null panel includes it.
- Seconds include fitting and method-specific tuning, excluding metric computation and prediction. Timings were collected under parallel load with millisecond resolution. A value of zero can mean a sub-millisecond fit. Memory covers the eight primary methods at seven settings, once per setting, on a separate Linux child process. Peak RSS includes runtime, loaded libraries and inputs. The two R heap counters need not peak at the same time. On systems without Linux procfs, RSS fields are unavailable.

This study tests the chosen algorithms and settings on synthetic data. It is not a real-data validation, a test of novelty or a claim about all distributions.

## Run notes

The spectral fit for the rings condition (ID 40, replicate 29) raised a nonfinite-value error. The same seed reproduced it. All other methods on that dataset are retained. Its spectral comparison uses 29 paired replicates. During the separate deletion stability check the spectral method returned labels with a Quick-TRANSfer iteration warning for ID 35, replicate 2. Replaying the spectral stability checks reproduced the agreements. That stability value is retained and should be interpreted with caution.

For a reproducibility spot check in a fresh R session with the required libraries, run `source("study/verify_replay.R")`. It refits a subset and checks the metrics against saved values. Timings and memory are intentionally excluded.
