source("load_lrs.R")
auto_csv <- function(path, features, seed=42L, ...) {
  d <- read.csv(path,check.names=FALSE)
  if (anyDuplicated(names(d)) || !is.character(features) || !length(features) ||
      anyDuplicated(features) || !all(features %in% names(d)))
    stop("Specify unique column names from this file.")
  if ("lrs_cluster" %in% names(d)) stop("The CSV already contains lrs_cluster.")
  x <- d[,features,drop=FALSE]
  if (!all(vapply(x,is.numeric,logical(1)))) stop("Select only numeric features.")
  fit <- lrs_auto(x,seed=seed,...)
  d$lrs_cluster <- fit$cluster
  list(k=fit$achieved_k,fit=fit,decisions=fit$selection_table,data=d)
}
