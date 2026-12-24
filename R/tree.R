# Internal: best-first divisive tree growth

# ----------------------------- tree growing ----------------------------------

# Best-first divisive tree: always split the leaf whose best split gains most.
grow_divisive_tree <- function(x, k, split_rule, pass_id = FALSE) {
  propose <- function(group, id) {
    if (pass_id) split_rule(group, id) else split_rule(group)
  }
  root <- seq_len(nrow(x))
  members <- list(root)
  candidates <- list(if (k > 1L) propose(x, 1L) else NULL)
  active <- 1L
  nodes <- vector("list", 2L * k - 1L)
  parent_of <- integer(2L * k - 1L)
  side_of <- integer(2L * k - 1L)
  history <- vector("list", k - 1L)
  next_id <- 2L

  while (length(active) < k) {
    gains <- vapply(active, function(id) {
      candidate <- candidates[[id]]
      if (is.null(candidate)) -Inf
      else if (is.null(candidate$priority)) candidate$gain else candidate$priority
    }, numeric(1L))
    if (!any(is.finite(gains))) break

    parent <- active[which.max(gains)]
    candidate <- candidates[[parent]]
    index <- members[[parent]]
    children <- c(next_id, next_id + 1L)
    next_id <- next_id + 2L
    left <- index[candidate$left]
    right <- index[!candidate$left]
    members[children] <- list(left, right)
    parent_of[children] <- parent
    side_of[children] <- 1:2
    if (length(active) + 1L < k) {
      candidates[children] <- list(propose(x[left, , drop = FALSE], children[1L]),
                                   propose(x[right, , drop = FALSE], children[2L]))
    }
    candidates[parent] <- list(NULL)

    nodes[[parent]] <- c(candidate, list(children = children))
    history[[length(active)]] <- data.frame(
      step = length(active), parent = parent,
      left_node = children[1L], right_node = children[2L],
      left_size = length(left), right_size = length(right),
      gain = candidate$gain,
      margin = if (is.null(candidate$margin)) NA_real_ else candidate$margin,
      angle_degrees = if (is.null(candidate$angle)) NA_real_ else candidate$angle * 180 / pi,
      threshold = if (is.null(candidate$threshold)) NA_real_ else candidate$threshold,
      n_features = if (is.null(candidate$normal)) NA_integer_ else
        as.integer(sum(abs(candidate$normal) > 1e-12))
    )
    active <- sort(c(active[active != parent], children))
  }

  cluster <- integer(nrow(x))
  leaf_labels <- integer(length(nodes))
  centers <- matrix(NA_real_, nrow = length(active), ncol = ncol(x),
                    dimnames = list(NULL, colnames(x)))
  for (label in seq_along(active)) {
    leaf <- active[label]
    cluster[members[[leaf]]] <- label
    leaf_labels[leaf] <- label
    centers[label, ] <- colMeans(x[members[[leaf]], , drop = FALSE])
  }

  total_ss <- within_ss(x, rep(1L, nrow(x)))
  wss <- within_ss(x, cluster)
  split_history <- if (length(active) > 1L) {
    do.call(rbind, history[seq_len(length(active) - 1L)])
  } else {
    data.frame(step = integer(), parent = integer(), left_node = integer(),
               right_node = integer(), left_size = integer(), right_size = integer(),
               gain = numeric(), margin = numeric(), angle_degrees = numeric(),
               threshold = numeric(), n_features = integer())
  }
  list(cluster = cluster, centers = centers, nodes = nodes,
       parent_of = parent_of, side_of = side_of,
       leaf_labels = leaf_labels, split_history = split_history,
       requested_k = k, achieved_k = length(active),
       tot.withinss = wss, totss = total_ss, betweenss = total_ss - wss)
}

