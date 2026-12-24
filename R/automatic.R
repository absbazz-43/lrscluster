# Reference generators act on rows. None needs an inverse covariance matrix.
reference_sampler <- function(x, null, shrinkage) {
  n <- nrow(x)
  p <- ncol(x)
  xc <- sweep(x, 2L, colMeans(x))
  if (null == "uniform") {
    lo <- apply(x, 2, min)
    span <- apply(x, 2, max) - lo
    return(function() {
      u <- matrix(vapply(seq_len(p), function(j)
        sample(c(0, 1, runif(n - 2L))), numeric(n)), n)
      sweep(sweep(u, 2L, span, "*"), 2L, lo, "+")
    })
  }
  if (null == "bootstrap") {
    # Gaussian plug-in null with shrinkage toward diagonal variance.
    scale <- sqrt(colSums(xc^2) / (n - 1))
    q <- min(n - 1L, p)
    sv <- svd(xc, nu=0L, nv=q)
    loading <- (sv$d[seq_len(q)] / sqrt(n-1)) * t(sv$v)
    return(function() {
      correlated <- matrix(rnorm(n*q), n) %*% loading
      independent <- sweep(matrix(rnorm(n*p), n), 2L, scale, "*")
      sqrt(1 - shrinkage)*correlated + sqrt(shrinkage)*independent
    })
  }
  # Under iid Gaussian rows, condition on the mean and centered cross-product.
  # Thin orthonormal frame in the subspace perpendicular to the all-ones vector.
  r <- min(n - 1L, p)
  decomp <- svd(xc, nu = 0L, nv = r)
  factor <- decomp$d[seq_len(r)] * t(decomp$v)
  function() {
    q <- qr(cbind(1, matrix(rnorm(n*r), n)), LAPACK = FALSE, tol = 0)
    signs <- sign(diag(qr.R(q))[-1L])
    frame <- qr.Q(q)[, -1L, drop = FALSE]
    frame %*% (signs * factor)
  }
}

#' Select the number of LRS leaves by recursively testing candidate splits
#'
#' @inheritParams fit_recursive_linear
#' @param k_max Maximum number of leaves.
#' @param alpha Root cutoff. Descendants use alpha times (node size - 1)/(n - 1).
#' @param B Minimum number of Monte Carlo draws per tested node. Automatically
#'   raised to make the local cutoff attainable. See the decision log.
#' @param null Conditional Gaussian rotation, Gaussian parametric bootstrap,
#'   or independent uniform coordinates conditional on the observed ranges.
#' @param shrinkage Fraction of diagonal covariance for the bootstrap.
#' @param early_stop End draws once further simulation cannot change a stop decision.
#' @param ... Search settings passed to fit_recursive_linear for every candidate.
#' @return A recursive_linear fit with a selection log in selection_table.
#' @details Tests below the root are exploratory because the parent split is adaptive.
#' @examples
#' x <- matrix(c(1:10, 101:110))
#' fit <- lrs_auto(x, B = 39, seed = 1)
#' fit$selection_table
#' @export
lrs_auto <- function(x, k_max = 8L, alpha = .05, B = 199L,
                     null = c("rotation", "bootstrap", "uniform"),
                     min_size = NULL, margin_weight = 10, standardize = FALSE,
                     search = "auto", angle_step = 5, shrinkage = .1,
                     early_stop = TRUE, seed = NULL, ...) {
  restore <- local_seed(seed)
  on.exit(restore())
  null <- match.arg(null)
  B <- positive_integer(B, "B")
  k_max <- positive_integer(k_max, "k_max")
  finite_number(alpha, "alpha")
  if (alpha <= 0 || alpha >= 1) stop("alpha must be in (0,1).")
  finite_number(shrinkage, "shrinkage")
  if (shrinkage < 0 || shrinkage > 1) stop("shrinkage must be in [0,1].")
  check_flag(early_stop, "early_stop")
  named <- !is.null(colnames(x))
  raw <- as_features(x)
  n <- nrow(raw)
  if (is.null(min_size)) min_size <- min(n, max(5L, ceiling(.03*n)))
  min_size <- positive_integer(min_size, "min_size")
  search <- match.arg(search, c("auto","projection","grid","exact"))
  if (search == "auto") search <- if (ncol(raw) == 2L) "grid" else "projection"
  args <- list(min_size = min_size, search = search, angle_step = angle_step,
               margin_weight = margin_weight, ...)
  if (any(!nzchar(names(args))) || anyDuplicated(names(args)) ||
      !all(names(args) %in% names(formals(fit_recursive_linear))))
    stop("Use unique named LRS search arguments.")
  # Validate the settings once and retain training-scale metadata.
  meta <- do.call(fit_recursive_linear, c(list(x=raw,k=1L,standardize=standardize), args))
  z <- model_space(meta, raw)
  args$search <- meta$search
  limit <- max(1L, min(k_max, n %/% min_size))
  history <- vector("list", 2L*limit-1L)
  # Recreate the identical two-group LRS search, including optional refinements.
  candidate <- function(g) {
    if (nrow(unique(g)) < 2L) return(NULL)
    f <- withCallingHandlers(do.call(fit_recursive_linear, c(list(x=g,k=2L),args)),
      warning = function(w) {
        if (startsWith(conditionMessage(w),"Requested 2 clusters")) invokeRestart("muffleWarning")
      })
    a <- f$nodes[[1]]
    if (!is.null(a)) a$children <- NULL
    a
  }
  # Node-local streams keep pruning and full-budget decisions comparable.
  streams <- sample.int(.Machine$integer.max, length(history), replace=TRUE)
  test_node <- function(g,id) {
    reset <- local_seed(streams[id])
    on.exit(reset())
    m <- nrow(g)
    cutoff <- alpha*(m-1)/(n-1)
    score <- p_low <- p_high <- p_value <- NA_real_
    draws <- exceed <- planned <- 0L
    log_node <- function(status) {
      history[[id]] <<- data.frame(node=id,n=m,score=score,cutoff=cutoff,
        planned=planned,draws=draws,exceed=exceed,p_low=p_low,p_high=p_high,
        p_value=p_value,status=status)
      NULL
    }
    if (m < 2*min_size) return(log_node("too_small"))
    best <- candidate(g)
    if (is.null(best)) return(log_node("no_cut"))
    score <- best$score
    planned <- max(B, ceiling(1/cutoff)-1)
    if (!is.finite(planned) || planned >= .Machine$integer.max)
      stop("Monte Carlo budget exceeds integer range. Increase alpha or min_size.")
    sample_ref <- reference_sampler(g,null,shrinkage)
    for (i in seq_len(planned)) {
      ref <- sample_ref()
      # Standardization at the root is invariant under rotations, but for
      # the two alternative nulls it must be repeated in each reference.
      if (standardize && id == 1L && null != "rotation") {
        s <- make_scaling(ref)
        ref <- sweep(sweep(ref,2L,s$center),2L,s$scale,"/")
      }
      a <- candidate(ref)
      if (!is.null(a) && a$score >= score - 1e-12*max(1,abs(score))) exceed <- exceed+1L
      draws <- i
      p_low <- (1+exceed)/(planned+1)
      p_high <- (1+exceed+planned-draws)/(planned+1)
      if (early_stop && p_low > cutoff) break
    }
    if (draws == planned) p_value <- p_low
    if (p_high <= cutoff) {
      log_node("eligible")
      return(best)
    }
    log_node("stop")
  }
  fit <- grow_divisive_tree(z, limit, test_node, pass_id=TRUE)
  for (id in which(fit$leaf_labels>0L)) {
    if (is.null(history[[id]])) {
      m <- sum(fit$cluster==fit$leaf_labels[id])
      history[[id]] <- data.frame(node=id,n=m,score=NA_real_,cutoff=NA_real_,
        planned=0L,draws=0L,exceed=0L,p_low=NA_real_,p_high=NA_real_,p_value=NA_real_,
        status=if(m<2*min_size) "too_small" else "cap")
    }
  }
  tab <- do.call(rbind,history)
  tab$status[tab$status=="eligible"] <- "cap"
  tab$status[tab$node %in% fit$split_history$parent] <- "split"
  for (nm in c("min_size","search","svm","margin_weight","sparse","feature_names","scaling"))
    fit[[nm]] <- meta[[nm]]
  fit$named_input <- named
  fit$reserved <- FALSE
  fit$selection_table <- tab
  fit$selection_settings <- list(k_max=k_max, effective_cap=limit,alpha=alpha,B=B,
    null=null,shrinkage=shrinkage,early_stop=early_stop,seed=seed,standardize=standardize,search_args=args)
  fit$cap_reached <- any(tab$status=="cap")
  fit$requested_k <- NA_integer_
  class(fit) <- "recursive_linear"
  fit
}
