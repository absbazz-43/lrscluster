# Paper 1 | Reproduce the evidence

Extract the entire ZIP to a writable folder. Open lrsclust.Rproj in RStudio, restart R and run this one line from the project root.

```r
source("RUN_PAPER_1.R")
```

The final message gives the output directory. The paper and existing outputs are included for immediate reading. The script works with the standard R installation, tested on R 4.5.0. It verifies archived counts and condition-level mean test ARI, rebuilds selector summaries, computes paired intervals, refits the first fixed-count and automatic band examples, and reruns the Iris tutorial. It overwrites matching files in Paper1/output. Original results are staged in a temporary directory. Keep the full folder together.

## What to inspect

| Question | Output under Paper1/output |
|---|---|
| What did the broad comparison show? | T1_grid.csv and S4_grid_differences.csv |
| Does the margin term help? | F1_bands.pdf pages 1–2 and T2_geometry.csv, id 38 |
| What changes when p grows? | T3_dimensions.csv, group features, and T2_T3_paired.csv |
| How does K get selected? | F2_tree.pdf and F2_node_decisions.csv. This first automatic replicate over-splits. |
| How frequently is K recovered? | T4_selection.csv, S1_paired_selection.csv and S6_uniform.csv |
| What changes with sample size? | F3_benchmark.pdf page 2 and S5_sample_size.csv |
| What happens on real data? | T5_iris.csv, F4_iris.pdf, S7_iris_assignments.csv and S8_iris_path.csv |
| How sensitive are results? | S2_scaling.csv and S3_weight.csv |
| Which R version and source inputs were used? | session.txt and the original study/session.txt |

T1 to T5 are supporting data, with more rows than the selected manuscript tables. In T2 use group geometry and methods LRS, LRS_margin, KMpp, DB_free and HDB_free. In T3 use ids 13–15. T4 contains individual conditions. Use S1 for the combined counts, counting each group once across comparator rows. Bootstrap rows reuse a subset. Do not sum all T4 rows. S3 uses the full Iris data, distinct from the split in T5.

The manuscript is a static draft. Changing analysis settings requires updating its prose, tables and illustrations. The editable source manuscript.md uses variance.png and margin.png rendered from F1_bands.pdf. The Word file includes its figures.

## Optional complete refit from simulation seeds

This is a separate, computationally intensive task. Use a separate fresh extraction to keep the supplied archive intact. The full refit writes the benchmark outputs and resumes checkpoints if they exist. Use a new R session for each block. The scripts below are the original research runners. The paper script above does not run this whole sequence.

1. Install the optional packages once if missing, then rerun the main experiment.

```r
install.packages(c("dbscan","cluster","e1071","mclust","kernlab","sparcl"))
source("run_benchmark.R")
```

2. Restart R. Refit the independent automatic selector panel.

```r
source("automatic/validate.R")
source("automatic/sensitivity.R")
source("automatic/report.R")
```

3. Restart R and use the paper script. Check session versions, numerical differences and issues.csv. The archived study logged one spectral failure on rings. Recomputed timings and memory are machine dependent. See STUDY.md for Linux-only memory fields. The one-condition replay checks use the archived design, so do not change its seed scheme, methods or grid.

```r
source("RUN_PAPER_1.R")
```

## Before submission

- Freeze the score, reference, search budget and primary outcomes before a new validation study. The band emphasis followed exploratory results.
- Add comparable projection-pursuit baselines and a real application with a scientific reason to expect parallel groups.
- Keep fixed-count and unknown-count comparisons distinct. The 62-condition benchmark did not run the new rotation rule throughout.
- Do not claim strong family-wise error control for descendant decisions. A separate mathematical argument would be needed.
- Supply author details, declarations, repository information and journal-specific formatting. The current manuscript omits these.
