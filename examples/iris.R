# Run from the project root with source("examples/iris.R").
source("load_lrs.R")
x <- iris[, 1:4]
truth <- iris$Species
# The labels are only used for evaluation.
report <- lrs_report(x, k = 3, standardize = TRUE, truth = truth, seed = 7)
fit <- report$fit
selection <- select_k(x, k_max = 6, criterion = "silhouette",
                      standardize = TRUE, min_size = 3, seed = 7)
cat("\nSilhouette scores for candidate partitions\n")
print(selection$table)
cat("Selected k =", selection$k, "\n")
print(table(Species = truth, Cluster = fit$cluster))
dir.create("results", showWarnings = FALSE)
write.csv(data.frame(x, Species = truth, fixed_k = fit$cluster,
                     automatic_k = selection$cluster),
          "results/iris_assignments.csv", row.names = FALSE)
write.csv(report$rules, "results/iris_rules.csv", row.names = FALSE)
write.csv(report$profile, "results/iris_profiles.csv", row.names = FALSE)
write.csv(report$metrics, "results/iris_metrics.csv", row.names = FALSE)
write.csv(selection$table, "results/iris_selection.csv", row.names = FALSE)
saveRDS(fit, "results/iris_model.rds")
# A separate two-feature model lets us draw the actual split boundaries.
petals <- x[, c("Petal.Length", "Petal.Width")]
petal_fit <- lrs(petals, 3, standardize = TRUE, seed = 7)
local({
  pdf("results/iris_petals.pdf", width = 8, height = 6)
  on.exit(dev.off())
  plot(petal_fit, petals, main = "Iris clusters fitted on two petal measurements")
})
stopifnot(identical(predict(readRDS("results/iris_model.rds"), x), fit$cluster))
cat("Saved the Iris examples in results/\n")
