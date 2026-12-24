# Corrections and remaining limits

| Area | Change | Regression check |
|---|---|---|
| Predictions | Check named columns, align them to training order and retain original leaf IDs when only a subset is present. | Reversed Iris columns, incompatible names and a single-leaf subset. |
| Selection | Use the fitted metric for silhouette and the null data. Limit candidate counts by n and minimum size. Reject B below two. | Compare manual standardized scores, rescaled gap curves and tiny datasets. |
| Reports | Retain the selected prefix of the tree, including training scaling and node numbering. | The prediction vector, selected labels and reported silhouette must agree. |
| Tree growth | Retry a stalled fit with a constraint on child sizes. Keep the retry only when it reaches more leaves. | Six observations with a parent split of 3 and 3 now reach three groups of two. |
| Simulation | Allocate exact integer counts under minimum-size constraints. Reject impossible requests. | Simple scenarios, every design shape and both research parameter grids. |
| Metrics | Calculate exact silhouette distances in blocks. Return missing values for undefined ratios. Check convergence before accepting Lloyd fits. | Independent distance calculation, constant inputs and failed iteration checks. |
| Reproducibility | Restore the calling random state when using local seeds. Separate experiment helpers and record fit, metric and prediction failures. | Repeat fitting, compare RNG state before and after smoke tests and inject a prediction error. |
| Organization | Merge identical file copies, remove the duplicate SVM function, share direction generation and remove the remote installation. | Source all files from a clean session with and without optional SVM support. |

## Interpreting the revised algorithm

The default split criterion is reduction in within-cluster sum of squares. For a node of size n, the optional recursive margin term adds the projected gap divided by projected standard deviation, weighted by 4 nL nR / n^2 and margin_weight, to the node-normalized gain. The parallel variant uses its own additive gap reward. The two margin weights need separate calibration.

The retry requires floor(nL / m) + floor(nR / m) = floor(n / m) at every split, where m is min_size. This keeps the numerical capacity for future splits. Ties or restricted search directions can still prevent reaching k. Inspect requested_k, achieved_k and reserved. To reproduce greedy-only growth, use feasibility = "greedy". A retry can sacrifice separation to reach k. In the six-point example, the middle group contains 2 and 100.

Two-dimensional exact search enumerates projection orderings for the unmodified variance criterion. It does not guarantee the best continuous margin or a globally optimal tree. Angular grids, projection search, sparse selection and SVM refinement are heuristic. Parallel dynamic programming optimizes thresholds for each candidate direction. Its memory use remains quadratic. The blockwise silhouette reduces storage but still takes quadratic time.

When scaling is enabled, centers and sums of squares use the scaled coordinates. The printed split rules use original units and are rounded, sometimes with terms omitted. Use predict() for classification. Use the corresponding standardized matrix with evaluate_clustering(), or let lrs_report() handle it.

The logs cover functional checks. They do not establish novelty, statistical superiority or readiness for CRAN. The optional study scripts have been checked on small inputs. For the separate completed comparison, see STUDY.md.
