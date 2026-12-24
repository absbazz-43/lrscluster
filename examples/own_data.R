# source("examples/own_data.R") defines this helper without opening a file.
source("load_lrs.R")
cluster_csv <- function(path, features, k = NULL, k_max = 8, seed = 42) {
  data <- read.csv(path, check.names = FALSE)
  if (!is.character(features) || !length(features) || anyDuplicated(features) ||
      !all(features %in% names(data)) || anyDuplicated(names(data)))
    stop("Supply unique column names present in the CSV.")
  x <- data[, features, drop = FALSE]
  if (!all(vapply(x, is.numeric, logical(1)))) stop("All selected features must be numeric.")
  result <- lrs_report(x, k = k, k_max = k_max, standardize = TRUE, seed = seed)
  if ("lrs_cluster" %in% names(data)) stop("The input already contains lrs_cluster.")
  data$lrs_cluster <- result$fit$cluster
  list(data = data, report = result, fit = result$fit)
}
