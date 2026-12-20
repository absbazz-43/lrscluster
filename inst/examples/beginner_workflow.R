# =============================================================================
# End-to-end beginner workflow with lrsclust (copy, paste and run top to bottom)
# Needs the package loaded:  library(lrsclust)   or   devtools::load_all("path/to/lrsclust")
# =============================================================================
library(lrsclust)
set.seed(123)

# ---- 1. Data ---------------------------------------------------------------
# Replace this line by your own table, for example:  my <- read.csv("my_file.csv")
my <- iris[, 1:4]
my <- na.omit(my)             # missing values are not allowed
str(my)

# ---- 2. Choose k -----------------------------------------------------------
z <- scale(my)                                              # for choosing k only
sel <- select_k(z, k_max = 6, criterion = "silhouette", min_size = 3)
print(sel$table)
cat("Suggested k (silhouette):", sel$k, "\n")
# optional: gap statistic (slower, can answer k = 1)
# sel_gap <- select_k(z, k_max = 6, criterion = "gap", B = 10, min_size = 3); sel_gap$k

k <- 3                                                       # decide yourself

# ---- 3. Fit ----------------------------------------------------------------
fit <- lrs(my, k = k, min_size = 3, standardize = TRUE)
print(fit)

# ---- 4. Understand ---------------------------------------------------------
summary(fit)                                  # the rules in plain language
print(explain_splits(fit), row.names = FALSE) # the same, as a table
print(cluster_profile(fit, my, "standardized"), row.names = FALSE)  # what makes each cluster special
table(fit$cluster)                            # cluster sizes

# ---- 5. Quality ------------------------------------------------------------
print(evaluate_clustering(scale(my), fit$cluster), row.names = FALSE)
# with true labels (only if you have them):
# evaluate_clustering(scale(my), fit$cluster, truth = my_labels)

# compare with k-means
km <- kmeans(scale(my), centers = k, nstart = 25)
cat("Agreement between LRS and k-means (ARI):", round(adjusted_rand(fit$cluster, km$cluster), 3), "\n")

# ---- 6. Plot (two columns only) -------------------------------------------
fit2 <- lrs(my[, 3:4], k = k, min_size = 3)
plot_recursive_linear(fit2, my[, 3:4])

# ---- 7. New rows -----------------------------------------------------------
new_rows <- my[c(1, 60, 120), ]               # replace with your new data (same columns)
print(predict(fit, new_rows))

# ---- 8. Save results -------------------------------------------------------
result <- cbind(my, cluster = fit$cluster)
# write.csv(result, "clustered_data.csv", row.names = FALSE)
head(result)

# ---- 9. Special cases ------------------------------------------------------
# Gap-separated / stripe-like groups
b <- simulate_clusters("bands", n = 150, p = 2, k = 3)
gap <- lrs(b$x, k = 3, min_size = 3, margin_weight = 10)
par3 <- lrs_parallel(b$x, k = 3, min_size = 3, margin_weight = 10)
cat("bands: k-means ARI =", round(adjusted_rand(b$truth, kmeans(b$x, 3, nstart = 25)$cluster), 3),
    "| LRS+margin ARI =", round(adjusted_rand(b$truth, gap$cluster), 3),
    "| parallel ARI =", round(adjusted_rand(b$truth, par3$cluster), 3), "\n")

# One-call shortcut, k chosen automatically
res <- lrs_report(my)
