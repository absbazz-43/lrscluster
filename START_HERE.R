# YOUR FIRST LRS PROJECT | Can flower measurements reveal groups?
# -----------------------------------------------------------------------
# 1. Extract the entire ZIP. Open lrsclust.Rproj in RStudio (R >= 4.1).
# 2. In the Console type source("START_HERE.R") and press Enter.
# 3. Open results/beginner_iris/ and open LRS_visuals.pdf first.
# To learn step by step, open this file and run each section in order
# with Ctrl+Enter (Cmd+Enter on Mac). Rerunning replaces the example outputs.
# This source project loads local functions. No package installation needed.
if (!file.exists("load_lrs.R")) stop("Open lrsclust.Rproj first, then run this script.")
source("load_lrs.R")

# 1 | Meet the data ------------------------------------------------------
# Each row is one flower. We will find groups using four measurements in cm.
# Species is a label for checking our work later. Never include it in x.
dat <- datasets::iris
features <- c("Sepal.Length", "Sepal.Width", "Petal.Length", "Petal.Width")
truth <- dat$Species
out <- "results/beginner_iris"

# YOUR OWN CSV: replace the four lines above with these, editing names.
# dat <- read.csv("my_data.csv", check.names = FALSE)
# features <- c("age", "income", "spending")
# truth <- NULL                 # or dat$known_group if available
# out <- "results/beginner_custom"
# Use independent rows and at least two varying numeric features for this
# tutorial. Exclude identifiers, labels and outcomes. For repeated people
# split by person, and for time series use a chronological split instead.
print(head(dat))
stopifnot(length(features) >= 2, !anyDuplicated(features),
          all(features %in% names(dat)), !anyDuplicated(names(dat)))
x <- dat[, features, drop = FALSE]
if (!all(vapply(x, is.numeric, logical(1)))) stop("Choose numeric features only.")
if (!all(is.finite(as.matrix(x)))) stop("Resolve missing or infinite values first. Estimate any imputation on training rows only.")
if (nrow(x) < 30) stop("Use at least 30 rows for this demo with three groups.")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# 2 | Hold back 20% for prediction --------------------------------------
# A fixed seed makes this random split repeatable. Each row keeps its
# original position so you can join predictions back to the source data.
set.seed(42)
train_id <- sort(sample.int(nrow(x), floor(0.8 * nrow(x))))
test_id <- setdiff(seq_len(nrow(x)), train_id)
train <- x[train_id, , drop = FALSE]
test <- x[test_id, , drop = FALSE]
cat("Training rows:", nrow(train), " Test rows:", nrow(test), "\n")
if (any(vapply(train, sd, numeric(1)) == 0)) stop("Remove constant training features.")
# standardize=TRUE learns scales on train. Predict on raw measurements.
# Scaling train and test separately would move the boundaries.

# 3 | Decide how to choose K (the number of groups) ----------------------
# We choose automatic LRS as our primary procedure BEFORE seeing test scores.
# The other fits illustrate choices you may face in a new project.
# A. If the goal requires three segments, ask for K=3. A weight of zero
#    favors compact groups by reducing within-group variation.
compact <- lrs(train, k = 3, margin_weight = 0, standardize = TRUE,
               min_size = 5, seed = 42)
# B. If separated bands are plausible, reward gaps between groups.
#    Holding K fixed makes it easier to see how the margin changes the fit.
margin <- lrs(train, k = 3, margin_weight = 10, standardize = TRUE,
              min_size = 5, seed = 42)
# C. Unknown K: test each proposed cut against a single Gaussian cloud.
#    The algorithm can stop at one group. Six is a ceiling, not a target.
#    B sets the starting number of reference draws. This step may take time.
fit <- lrs(train, k = "auto", k_max = 6, null = "rotation", B = 199,
           alpha = 0.05, min_size = 5, margin_weight = 10,
           standardize = TRUE, seed = 42)
print(fit$selection_table)
# 'split' accepts a cut. 'stop' ends that branch. An early decision can
# leave p_value blank. Check p_low and p_high for bounds on the final value.
# A non-Gaussian cloud can split even without meaningful subgroups.
if (fit$cap_reached) message("Reached the ceiling. Check a larger k_max on training data before interpreting K.")
# D. Alternative training-only selectors. Silhouette compares cohesion with
#    separation for K >= 2. Gap compares dispersion to reference datasets.
#    B=20 here is a quick teaching setting for gap.
sil <- select_k(train, k_max = 6, criterion = "silhouette", min_size = 5,
                margin_weight = 10, standardize = TRUE, seed = 42)
gap <- select_k(train, k_max = 6, criterion = "gap", B = 20, min_size = 5,
                margin_weight = 10, standardize = TRUE, seed = 42)
models <- list(compact_3 = compact, margin_3 = margin, automatic = fit,
               silhouette = sil$selected_fit, gap = gap$selected_fit)
counts <- data.frame(method = names(models),
                     achieved_k = sapply(models, function(m) m$achieved_k))
print(counts, row.names = FALSE)
# Different questions can give different counts. Check the actual K even
# for fixed fits, because small leaves can prevent a requested split.

# 4 | Understand the primary model --------------------------------------
print(table(training_group = fit$cluster))
profiles <- cluster_profile(fit, train)
print(profiles)  # Compare feature averages in their original units.
if (fit$achieved_k > 1) print(explain_splits(fit))
# Group numbers have no ranking. Group 1 in another fit may mean something else.

# 5 | Predict unseen rows without retraining -----------------------------
pred <- predict(fit, test)
print(head(data.frame(row_id = test_id, test, group = pred)))
print(table(test_group = pred))
# Compare the same held-out rows across the five pre-specified approaches.
all_pred <- as.data.frame(lapply(models, function(m) predict(m, test)))
stopifnot(length(pred) == nrow(test), all(pred == all_pred$automatic),
          !anyNA(all_pred), all(predict(fit, train) == fit$cluster))
if (!is.null(truth)) {
  print(table(known_label = truth[test_id], predicted_group = pred))
  counts$test_ARI <- vapply(all_pred, function(g) adjusted_rand(truth[test_id], g),
                            numeric(1))
  print(counts, row.names = FALSE)
}
# Adjusted Rand index (ARI) compares partitions regardless of group names.
# 1 means perfect agreement, around 0 means chance-level agreement.
# A group assignment does not predict a species name. Without labels,
# examine profiles, group sizes and stability under repeated training splits.
# Keep this test set for evaluation. To tune settings, use validation splits
# inside train and reserve a fresh test set if you change plans after scoring.

# Iris checkpoint (R 4.5.0, seed 42): automatic K was 4. Group 3 received
# no test rows. The table shows setosa split across two groups, while
# versicolor and virginica share one. This explains the modest ARI (~0.41).
# New data can occupy only some leaves. Predictions keep the training IDs.

# 6 | Save a plot, assignments, diagnostics and the fitted model ---------
# Both panels use the same axes and colors. Only two features are shown,
# so apparent overlap can hide separation in the other measurements.
local({
  pdf(file.path(out, "predictions.pdf"), width = 10, height = 5)
  on.exit(dev.off())
  par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
  j <- tail(seq_along(features), 2)
  colors <- hcl.colors(fit$achieved_k, "Dark 3")
  for (part in c("Train", "Test")) {
    ids <- if (part == "Train") train_id else test_id
    g <- if (part == "Train") fit$cluster else pred
    plot(x[ids, j[1]], x[ids, j[2]], xlim = range(x[[j[1]]]),
         ylim = range(x[[j[2]]]), xlab = features[j[1]], ylab = features[j[2]],
         main = paste(part, "|", length(ids), "rows"), pch = 19, col = colors[g])
    legend("topleft", legend = paste("Group", seq_along(colors)),
           col = colors, pch = 19, bty = "n", cex = 0.8)
  }
})
rows <- data.frame(row_id = seq_len(nrow(x)), part = "train", group = NA_integer_)
rows$part[test_id] <- "test"
rows$group[train_id] <- fit$cluster
rows$group[test_id] <- pred
write.csv(rows, file.path(out, "assignments.csv"), row.names = FALSE)
write.csv(data.frame(row_id = test_id, all_pred), file.path(out, "test_predictions.csv"), row.names = FALSE)
write.csv(counts, file.path(out, "comparison.csv"), row.names = FALSE)
write.csv(profiles, file.path(out, "profiles.csv"), row.names = FALSE)
write.csv(fit$selection_table, file.path(out, "decisions.csv"), row.names = FALSE)
saveRDS(list(model = fit, features = features), file.path(out, "model.rds"))

# 7 | Reuse the model tomorrow ------------------------------------------
# In a fresh R session, first run source("load_lrs.R") and define out as
# in step 1. Here a held-out row stands in for one newly arriving flower.
saved <- readRDS(file.path(out, "model.rds"))
new_rows <- test[1, , drop = FALSE]  # or read.csv("future.csv", check.names = FALSE)
new_groups <- predict(saved$model, new_rows[, saved$features, drop = FALSE])
print(new_groups)
# Remove this example-specific check when using future.csv.
stopifnot(new_groups[1] == pred[1])
cat("Done. Automatic K =", fit$achieved_k, " | Files in", out, "\n")

# 8 | See where an observation falls ------------------------------------
# Change row_to_trace to another test position and rerun this section.
row_to_trace <- 1L
one <- test[row_to_trace, , drop=FALSE]
axes <- tail(features, 2)
views <- visualize_lrs(fit, train, test, truth[test_id], features=axes,
                       file=file.path(out,"LRS_visuals.pdf"), new_data=one)
cat("Original row",test_id[row_to_trace],"was assigned to group",views$group,"\n")
# Run these lines individually in the Console to explore the model.
# plot_prediction(fit, train, one)   # star on PCA or 2D decision map
# plot_tree(fit, one)                # gold path from root to group
# explain_splits(fit)                # true goes left, false goes right
# plot_selection(fit)                # why splits were accepted or stopped
# plot_clusters(fit, train, axes)    # before and after clustering
# plot_profile(fit, train)           # how each group differs from average
# plot_silhouette(fit, train)        # inspect ambiguous observations
# plot_pca(fit, train, one)          # training PCA with a new observation
# plot_comparison(fit, test, truth[test_id], axes) # only with known labels
# plot_boundary(views$demo, train[,axes], one[,axes,drop=FALSE]) # Iris demo
# The four-feature model uses all four inputs. Only the final Iris page
# fits another model on two inputs so its boundaries can be shown exactly.
# 9 | Open the HTML file in a browser. It embeds the selected measurements,
# so keep the file private when using confidential data.
if (length(features) >= 3) plot_3d(fit, train, tail(features,3),
                                    file.path(out,"LRS_3D.html"), one)
# 10 | Match internal node IDs on the highlighted path to the cut rules.
# Full precision predictions come from predict(). Printed rules are rounded.
id <- which(fit$leaf_labels == views$group)
path <- integer()
while (id > 1) {
  id <- fit$parent_of[id]
  path <- c(id,path)
}
if (length(path)) {
  rules <- explain_splits(fit, digits=6, max_terms=ncol(train))
  trace <- rules[match(path,rules$node),c("node","rule")]
  trace$direction <- ifelse(fit$side_of[c(path[-1],which(fit$leaf_labels==views$group))]==1,
                            "left (true)", "right (false)")
} else trace <- data.frame(node=1,rule="One group",direction="stop")
print(trace)
write.csv(trace,file.path(out,"prediction_path.csv"),row.names=FALSE)
