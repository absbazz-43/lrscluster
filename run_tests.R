source("load_lrs.R")
source("load_studies.R")
local({
  restore <- local_seed(28)
  on.exit(restore())
  cat(R.version.string, "\n")
  source("tests/regression.R", local = TRUE)
  stopifnot(!kmeans_ok(list(iter = 3L, size = c(2,3)), 2L),
            !kmeans_ok(list(iter = 1L, size = c(2,3), ifault = 4L), 2L))
  methods <- suppressMessages(cmp_methods())["LRS"]
  state <- .Random.seed
  status <- smoke_test(methods = methods)
  stopifnot(all(status == "OK"), identical(state, .Random.seed))
  d <- simulate_design(n = 60, p = 4)
  err <- new.env()
  broken <- list(family = "test", fit = function(x, k)
    list(cluster = rep(1:2, length.out = nrow(x)), predict = function(nx) stop("test error")))
  trial <- eval_dataset(d, c(methods, list(broken = broken)), err)
  stopifnot(is.na(trial$error[1]), is.finite(trial$test_ari[1]),
            grepl("test error", trial$error[2]), identical(err$broken, trial$error[2]))
  test <- evaluate_methods(d, c("LRS", "LRS_sparse"), 2, list())
  stopifnot(all(is.finite(test$test_ari)), all(is.finite(test$signal_weight)))
  for (quick in c(TRUE,FALSE)) {
    grid <- sc_grid(quick)
    for (i in seq_len(nrow(grid))) {
      args <- as.list(grid[i, intersect(names(grid), names(formals(simulate_design)))])
      ds <- do.call(simulate_design, args)
      stopifnot(nrow(ds$x) == args$n, ncol(ds$x) == args$p)
    }
  }
  cat("PASS  Study integration, smoke-test RNG, logged errors and both simulation grids\n")
  cat("All applicable tests passed.\n")
})
