# Follow one flower through LRS

Open the project in RStudio and run `source("START_HERE.R")`. The example uses 120 training flowers and 30 held-out flowers. Open **results/beginner_iris/LRS_visuals.pdf**. The group colors refer to the same model through page 7. The known species use their own colors.

| Page | Question | How to read it |
|---|---|---|
| 1 | Which points ended up together? | The same training rows appear before and after coloring. The axes show two measurements. The model uses four. Identical coordinates can cover one another. |
| 2 | Do the groups follow species? | Compare the same test flowers across panels. The model merges versicolor and virginica here and divides setosa. Numeric group IDs have no species meaning. |
| 3 | Where did one test row land? | The gold star marks original row 7 in the example. G2 is its prediction. PCA was trained on the training rows only. The axes report the proportion of variation displayed. |
| 4 | Why group 2? | Follow the gold path. At node 1 the row goes left, then at node 2 it goes right. The final box contains 12 training flowers. Read prediction_path.csv to see each rule in original units. |
| 5 | Why four groups? | The root starts as one group. Three accepted splits add three groups. An early stop can show a range instead of a completed p-value. Descendant tests are exploratory. |
| 6 | How do the groups differ? | Positive cells exceed the overall training mean. A value of +1 is one training standard deviation higher. Up to ten features are ordered by the largest absolute deviation. |
| 7 | Which assignments look uncertain? | A negative width means another group is closer on average in the fitted feature space. This distance diagnostic is not a probability. |
| 8 | Where are the actual boundaries? | A separate three-group fit uses petal length and width only. The star is in G1 for this model. Do not compare group IDs between fits. |

## Explore another observation

After the tutorial runs, paste this into the RStudio Console. Increase the plot pane size or use Zoom for long feature names.

```r
one <- test[5, , drop = FALSE]
test_id[5]
predict(fit, one)
plot_prediction(fit, train, one)
plot_tree(fit, one)
explain_splits(fit)
```

To regenerate the full report and rule CSV together, change row_to_trace in START_HERE.R and run sections 8 through 10 again. To visualize a future record, set one to a single row with the same numeric feature names and original units, then run the plotting functions above. Supply training rows in their original order. No manual scaling is necessary.

## Your own data

Select numeric inputs in section 1. Set truth to NULL for unlabeled data. The known-label comparison is then omitted. The exact region map is available for two-feature recursive fits. A higher-dimensional model uses a PCA view with no decision lines. For two inputs, the prediction view already shows the exact map so the separate demonstration page is omitted. A single-group model has no silhouette. For high-dimensional data, use plot_profile(fit, train, top=6) to focus on six measurements.

The HTML file embeds three coordinates and the assigned group for each displayed row. Keep it private with sensitive data. It works offline. Drag to rotate, hover or tap for original values and reset to restore the initial angle. Training row numbers refer to positions within train. Use train_id to map them back.

## Compare methods

Open **study/visual_comparison.pdf** or rebuild it with `source("plot_study.R")`. The three figures reuse the saved geometry, sample size and predictor experiments. For the density methods the study uses its own held-out assignment procedure. See STUDY.md for details. The automatic selector has a separate evaluation in **automatic/LRS_automatic_selection.pdf**.

Run `source("validation/test_visuals.R")` to check geometry, predictions, silhouette values and edge cases.
