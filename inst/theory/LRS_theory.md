# Linear Recursive Splitting (LRS): Theory

## 1. Problem and notation

Let $X=\{x_1,\dots,x_n\}\subset\mathbb{R}^p$. A $k$-clustering is a partition $\mathcal{C}=\{C_1,\dots,C_k\}$ with centroids $\mu_j=\frac1{|C_j|}\sum_{x\in C_j}x$. The k-means objective is the within-cluster sum of squares

$$W(\mathcal{C})=\sum_{j=1}^k\sum_{x\in C_j}\lVert x-\mu_j\rVert^2 .$$

With total sum of squares $T=\sum_i\lVert x_i-\bar x\rVert^2$ and between-cluster sum of squares $B(\mathcal{C})=\sum_j |C_j|\lVert\mu_j-\bar x\rVert^2$, the standard decomposition is

$$T = W(\mathcal{C}) + B(\mathcal{C}).$$

Since $T$ is constant, **minimising within-variance and maximising between-variance are the same problem.**

**LRS** builds $\mathcal{C}$ by recursive binary splits. A *linear split* of a node $S$ is a pair $(w,b)$ with $\lVert w\rVert=1$, giving

$$S_L=\{x\in S: w^\top x\le b\},\qquad S_R=S\setminus S_L .$$

Starting from $S=X$, LRS repeatedly splits the leaf with the largest available variance reduction until $k$ leaves exist (best-first growth). Each leaf is therefore the intersection of at most $k-1$ half-spaces, i.e. a convex polytope.

## 2. The split gain

**Lemma 1 (gain identity).** For any split of a node $S$ into $S_L,S_R$ with sizes $n_L,n_R$ and means $\mu_L,\mu_R$,

$$W(S)-W(S_L)-W(S_R)=\frac{n_Ln_R}{n_L+n_R}\,\lVert\mu_L-\mu_R\rVert^2=:\Delta(S_L,S_R)\ \ge 0 .$$

*Proof.* Let $\mu$ be the mean of $S$, so $\mu=(n_L\mu_L+n_R\mu_R)/n$ with $n=n_L+n_R$. For $x\in S_L$, $\lVert x-\mu\rVert^2=\lVert x-\mu_L\rVert^2+2(x-\mu_L)^\top(\mu_L-\mu)+\lVert\mu_L-\mu\rVert^2$, and the cross term sums to zero over $S_L$. Hence $W(S)=W(S_L)+W(S_R)+n_L\lVert\mu_L-\mu\rVert^2+n_R\lVert\mu_R-\mu\rVert^2$. Substituting $\mu_L-\mu=\frac{n_R}{n}(\mu_L-\mu_R)$ and $\mu_R-\mu=\frac{n_L}{n}(\mu_R-\mu_L)$ gives the stated value. $\square$

**Corollaries.**
1. $W$ never increases with $k$; each split lowers it by exactly $\Delta$, and $\Delta>0$ iff $\mu_L\ne\mu_R$.
2. The final between-variance equals the sum of the chosen gains: $B(\mathcal{C}_k)=\sum_{s=1}^{k-1}\Delta_s$. (The code asserts this identity in the benchmark.)
3. For a fixed direction $w$ the gain depends on the data only through the ordering of projections $w^\top x$, so all $n-1$ thresholds can be scored in one pass with cumulative sums.

**Lemma 2 (optimal threshold in one direction).** For fixed $w$, the best threshold $b$ is found exactly in $O(np+n\log n)$ time by sorting the projections and evaluating $\Delta$ at every position where consecutive projected values differ. The split is then placed at the midpoint of the gap. $\square$

## 3. Searching over directions

**Proposition 1 (exact optimal line in 2D).** Let $p=2$ and write $w(\theta)=(\cos\theta,\sin\theta)$. The ordering of the projections $w(\theta)^\top x_i$ can change only at the critical angles
$$\theta_{ij}=\operatorname{atan2}(x_{j,2}-x_{i,2},\,x_{j,1}-x_{i,1})+\tfrac{\pi}{2}\pmod\pi,$$
at which two points tie. Between consecutive critical angles the ordering, hence the set of achievable bipartitions and their gains, is constant. Therefore evaluating one angle inside each of the $O(n^2)$ intervals finds the **globally optimal linear split** of a node, at cost $O(n^3\log n)$. (Splits at a critical angle that separate tied points are impossible, and any other split there is reproduced in a neighbouring interval.) The code uses this for small nodes (`search = "exact"`), and a 1-degree grid otherwise.

**Remark (higher dimensions).** The number of distinct linear bipartitions of $n$ points in $\mathbb{R}^p$ is $O(n^p)$, so exact search is exponential in $p$. For $p\ge3$ LRS evaluates a candidate set of directions (coordinate axes, leading principal directions, a 2-means direction, random directions) and then *hill-climbs*: it re-aims $w$ along $\mu_L-\mu_R$ of the current best split, re-optimises the threshold, and accepts the move only if $\Delta$ increases. Since $\Delta$ strictly increases at each accepted step and the number of bipartitions is finite, the procedure terminates. This yields a local optimum, not a global one.

**Proposition 2 (node-level dominance over 2-means).** Suppose the 2-means direction $d=\mu_L^{*}-\mu_R^{*}$ of a Lloyd-stable (or Hartigan-Wong-stable) 2-means solution on node $S$ is among the candidates. Then the LRS split of $S$ has gain at least that of the 2-means solution.

*Proof.* A Lloyd-stable solution assigns $x$ to the left iff $\lVert x-\mu_L^*\rVert\le\lVert x-\mu_R^*\rVert$, i.e. iff $d^\top x\ge\tfrac12(\lVert\mu_L^*\rVert^2-\lVert\mu_R^*\rVert^2)$, a threshold rule along $d$ (up to ties on the bisector). Hartigan-Wong stability implies Lloyd stability, because the transfer criterion is $\frac{n_l}{n_l-1}\lVert x-\mu_l\rVert^2\le\frac{n_k}{n_k+1}\lVert x-\mu_k\rVert^2$, which forces $\lVert x-\mu_l\rVert\le\lVert x-\mu_k\rVert$. By Lemma 2, LRS finds the best threshold along $d$, whose gain is at least that of this particular threshold. $\square$

**Proposition 2b (variance-optimal linear split = optimal 2-means).** For any node $S$, $\max_{\text{linear splits}}\Delta=\max_{\text{all bipartitions}}\Delta$, i.e. the best linear split attains the global optimum of the 2-means problem on $S$.

*Proof.* By Lemma 1, maximising $\Delta$ over bipartitions is the 2-means problem. An optimal 2-means partition is Lloyd-stable, hence it is the Voronoi partition of its two centroids, which is a half-space split (Proposition 2's argument). So an optimal bipartition is itself a linear split. $\square$

**Consequence.** With exact search ($p=2$) the variance-only LRS split coincides with the optimal 2-means split, so variance-only LRS is *bisecting k-means with an exact, deterministic 2-means solver*. Differences from bisecting k-means with restarts appear only when its restarts miss the optimum, or in higher dimensions where LRS searches heuristically. The genuinely new ingredient is therefore the **margin refinement and the explicit linear decision rules**, not the variance criterion.

This guarantee is **per node**. Because later splits depend on earlier ones, it does not imply that the full $k$-cluster LRS partition beats bisecting k-means or k-means.

## 4. Margin refinement with an SVM

Given the labels $y_i=\pm1$ that a split induces, the soft-margin linear SVM solves
$$\min_{w,b,\xi}\ \tfrac12\lVert w\rVert^2+C\sum_i\xi_i\quad\text{s.t. } y_i(w^\top x_i-b)\ge1-\xi_i,\ \xi_i\ge0,$$
with geometric margin $\gamma=2/\lVert w\rVert$ (hard-margin case $\xi=0$). LRS accepts the refitted boundary only if

$$\Delta(\text{refined})\ \ge\ (1-\tau)\,\Delta^{*},$$

where $\Delta^*$ is the variance-optimal gain at that node and $\tau\in[0,1)$ is the tolerance (`svm_tol`); among accepted candidates it keeps the one with the largest margin.

**Proposition 3.**
(a) *(variance cost)* Each SVM-refined split loses at most $\tau\Delta^*$ of the variance reduction of the best linear split at that node.
(b) *(margin gain)* If the partition $(S_L,S_R)$ of the variance-optimal split is linearly separable, then the hard-margin SVM trained on those labels returns a separating hyperplane with margin $\ge$ the margin of the variance-optimal split, with the **same partition** (so zero variance loss).

*Proof.* (a) is the acceptance rule. (b) The variance-optimal hyperplane separates the labelled sets, so it is feasible for the hard-margin SVM; the SVM maximises the margin over all feasible hyperplanes, so its optimum is at least as large. The partition is unchanged because the hyperplane still separates the same labels. $\square$

Part (a) is a per-node bound. Over a whole tree the effect compounds through later splits, so the total variance loss is evaluated empirically (`svm_tradeoff_study`).

## 5. Polishing with Lloyd's algorithm

Running Lloyd iterations from the LRS centroids never increases $W$ (each assignment and update step is non-increasing), so $W(\text{LRS+Lloyd})\le W(\text{LRS})$, and the result is a k-means local optimum. When the LRS stage is deterministic (`exact`/`grid`, $p=2$), the whole pipeline is deterministic: it has **no random initialisation**, unlike k-means. For $p\ge3$ the random and 2-means candidate directions make LRS randomised; stability is then measured empirically.

## 6. What can and cannot be claimed

* **Upper bound on performance.** Let $W^*$ be the global optimum of the k-means objective. Every LRS partition is a partition, so $W(\text{LRS})\ge W^*$ always. LRS is a **heuristic** for the same objective and cannot be proved to beat optimal k-means in WSS.
* **Non-convex clusters.** Leaves are convex polytopes, exactly as with k-means (Voronoi cells). Moons and rings are therefore out of reach for LRS and k-means alike; they are included in the experiments as an honest limitation.
* **Possible advantages** (to be tested, not assumed): (i) reproducibility without random restarts; (ii) comparable WSS with a single run versus k-means with one random start; (iii) explicit, interpretable linear rules and cheap out-of-sample prediction; (iv) wider margins between clusters, which should help the robustness of assignments for new points. Note Proposition 2b: variance-only LRS cannot be expected to beat bisecting k-means with a good 2-means solver, so advantages (iii) and (iv) are where a contribution has to come from.
* **Greediness.** Best-first splitting can be suboptimal (even in 1D, where optimal k-means is solvable by dynamic programming), and variance splitting can isolate outliers, which is why a minimum node size (`min_size`) is used.

## 7. Complexity

| Step | Cost |
|---|---|
| One direction at a node of size $m$ | $O(mp+m\log m)$ |
| Node with $D$ directions and $R$ hill-climb steps | $O((D+R)(mp+m\log m))$ |
| Whole tree ($k-1$ splits, balanced) | about $O(\log k\cdot(D+R)(np+n\log n))$; worst case $O(k(D+R)(np+n\log n))$ |
| Exact 2D search | $O(n^3\log n)$ (grid: $O(180\,n\log n)$) |
| SVM refit | libsvm, between $O(m\,|SV|)$ and $O(m^2)$ per node |
| Prediction | $O(\text{depth}\cdot p)$ per point |
| Lloyd (k-means) for comparison | $O(nkpI)$ per start, times the number of restarts |

## 8. Relation to existing work

LRS lies between bisecting k-means (Steinbach, Karypis & Kumar, 2000), principal direction divisive partitioning (Boley, 1998), clustering through decision-tree construction (Liu, Xia & Yu, 2000; Chavent, 1998), oblique decision trees (Murthy, Kasif & Salzberg, 1994), and maximum margin clustering (Xu, Neufeld, Larson & Schuurmans, 2004). The new element to state explicitly is the **combination**: a variance-optimal linear split, refined by an SVM boundary under a bounded variance-loss tolerance, with deterministic initialisation in low dimensions.

## 9. Experimental protocol (what `lrs_experiments.R` tests)

Hypotheses, each stated so that it can fail:

* **H1 (quality).** LRS+Lloyd has a WSS gap and ARI no worse than k-means with one random start, and within a small margin of k-means++ with restarts.
* **H2 (reproducibility).** In $p=2$ (exact/grid), repeated LRS runs give identical results (pairwise ARI = 1); in $p>2$ stability is reported.
* **H3 (generalisation).** The learned linear rules predict held-out points as well as nearest-centroid rules (test ARI).
* **H4 (margin).** Increasing `svm_tol` increases the average margin at a measurable WSS cost.
* **H5 (limits).** All convex-partition methods fail on moons and rings; noise dimensions degrade every method.

Design: 8 scenarios × dimensions $p\in\{2,10,50\}$ × $k\in\{3,4,6\}$ × 30 repetitions; 7 methods; train/test split; metrics WSS, WSS gap to the best method, ARI (Hubert & Arabie, 1985), NMI, silhouette (Rousseeuw, 1987), Davies-Bouldin (1979), time. Inference: paired Wilcoxon signed-rank tests per scenario against each baseline with Holm correction, win/tie/loss counts, mean ranks and a Friedman test. Report effect sizes and losses as well as wins.

**Threats to validity.** Synthetic data favour the generator's assumptions; results can depend on `min_size`, the number of random directions and the k-means restart budget (report these); real-data results use only three small datasets and should be extended with labelled benchmark sets (e.g. UCI) before publication.

## References

* Arthur, D. & Vassilvitskii, S. (2007). k-means++: the advantages of careful seeding. *SODA*.
* Boley, D. (1998). Principal direction divisive partitioning. *Data Mining and Knowledge Discovery* 2, 325-344.
* Chavent, M. (1998). A monothetic clustering method. *Pattern Recognition Letters* 19, 989-996.
* Cortes, C. & Vapnik, V. (1995). Support-vector networks. *Machine Learning* 20, 273-297.
* Davies, D. L. & Bouldin, D. W. (1979). A cluster separation measure. *IEEE TPAMI* 1, 224-227.
* Hubert, L. & Arabie, P. (1985). Comparing partitions. *Journal of Classification* 2, 193-218.
* Liu, B., Xia, Y. & Yu, P. S. (2000). Clustering through decision tree construction. *CIKM*.
* Lloyd, S. (1982). Least squares quantization in PCM. *IEEE Trans. Information Theory* 28, 129-137.
* Murthy, S., Kasif, S. & Salzberg, S. (1994). A system for induction of oblique decision trees. *JAIR* 2, 1-32.
* Rousseeuw, P. J. (1987). Silhouettes. *Journal of Computational and Applied Mathematics* 20, 53-65.
* Steinbach, M., Karypis, G. & Kumar, V. (2000). A comparison of document clustering techniques. *KDD Workshop on Text Mining*.
* Ward, J. H. (1963). Hierarchical grouping to optimize an objective function. *JASA* 58, 236-244.
* Xu, L., Neufeld, J., Larson, B. & Schuurmans, D. (2004). Maximum margin clustering. *NIPS*.


## 10. Choosing the number of clusters

Best-first growth makes the solutions **nested**: the partition for $k$ clusters consists of the first $k-1$ splits of the fit with $k_{\max}$ clusters, and $W_k=T-\sum_{s<k}\Delta_s$ (Corollary 2 of Section 2). One fit therefore yields $W_1,\dots,W_{k_{\max}}$ and every nested partition at no extra cost.

`select_k()` applies the **gap statistic** of Tibshirani, Walther & Hastie (2001) to this path: $\mathrm{Gap}(k)=\mathbb{E}^*[\log W_k^*]-\log W_k$, where $W_k^*$ comes from LRS fits on $B$ uniform reference data sets drawn in the PCA-rotated bounding box, and the chosen $k$ is the smallest with $\mathrm{Gap}(k)\ge \mathrm{Gap}(k+1)-s_{k+1}$. Because data and reference fits use the same (greedy) algorithm, the comparison is consistent even though $W_k$ is not the global optimum for each $k$. The silhouette criterion is offered as a cheaper alternative. These are heuristics with no finite-sample guarantee, and both are known to underestimate $k$ for strongly overlapping clusters; this is evaluated empirically (`select_k_study`).

## 11. Parallel hyperplanes solved exactly

**Proposition 4.** Fix a direction $w$ and sort the points by $w^\top x$. Every partition into $k$ bands by parallel hyperplanes with normal $w$ corresponds to $k-1$ cut positions in the sorted order, so its clusters are contiguous segments. With $C(i,j)$ the within-sum of squares of sorted points $i,\dots,j$ in the full space, the minimum of $\sum_m C(i_m,j_m)$ over contiguous partitions satisfies the recursion
$$D_m(j)=\min_{i}\ \{D_{m-1}(i-1)+C(i,j)+\mathrm{pen}(i)\},$$
so dynamic programming returns the **global optimum for that direction**, including a minimum band size and additive per-cut terms such as a margin reward $\mathrm{pen}(i)=-\lambda\,g_i/s$ with $g_i$ the gap before point $i$ and $s$ the standard deviation of the projection.

*Proof.* Optimal substructure holds because the cost is a sum over segments and the cut penalties depend only on the cut position. $\square$

The segment costs come from prefix sums: $C(i,j)=\sum\lVert x\rVert^2-\lVert\sum x\rVert^2/(j-i+1)$ over the segment, computed in $O(pn^2)$ per direction, and the recursion costs $O(kn^2)$. Directions come from the same candidate set as the recursive search (a grid of angles in 2D). The result is exact **within the family of parallel partitions for each candidate direction**; it is not a global optimum over all partitions, and with $\lambda=0$ it prefers slicing across the longest axis, exactly as variance-based splitting does. Gap-separated bands are found only with $\lambda>0$.
