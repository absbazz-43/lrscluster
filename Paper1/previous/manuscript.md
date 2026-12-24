# Linear Recursive Splitting for clustering with gaps between parallel groups

**Research manuscript · Working draft**

## Abstract

A split that substantially reduces within-group variation can cut across several elongated groups. We study Linear Recursive Splitting (LRS), a divisive clustering procedure that combines a reduction in within-group sum of squares with a standardized gap between adjacent projected observations. A balance factor discounts gaps that isolate few observations. For unknown cluster counts, we compare the selected split with splits found by repeating the search on reference data. In 30 simulations of three parallel bands with the group count supplied, adding the gap term increased mean held-out adjusted Rand index (ARI) from −0.001 to 0.993. In a separate experiment with the count withheld, rotation-based stopping recovered three bands in 21 of 30 simulations. Gap and silhouette selection recovered three in none. Across nine geometries, however, silhouette selected the generating count more often than rotation. On single uniform clouds, a Gaussian reference produced 22 false splits in 100 trials, compared with seven under an independent uniform reference. These findings identify a setting where projected gaps provide useful information and show how substantially the stopping decision depends on the reference distribution.

## 1. Introduction

Consider three production lines operating over the same range of input levels. Suppose that increasing the input raises the measured output at approximately the same rate on each line, but calibration differences shift the lines vertically. A scatterplot would show three long, nearly parallel bands. If the input range is wide, dividing observations into low and high input levels can reduce squared error more than separating the lines. Both partitions can be useful. Only the second addresses the question of which observations might share a calibration regime.

This hypothetical example illustrates why a clustering objective matters. Distance to a centroid measures compactness. A different feature of the data, the space separating neighboring bands, may be more informative about the underlying groups. A useful clustering rule for this setting should reward a separation that persists across the length of a band. It should also resist isolating a handful of extreme observations simply because a large gap precedes them.

A second consideration arises when new observations arrive. An analyst may need to assign a new measurement to an existing group and explain the assignment. A recursive sequence of linear inequalities provides a decision path for each observation. The path also identifies the subset of the data in which each decision applies. This local interpretation becomes less straightforward when a rule uses many coefficients, motivating an optional sparse approximation.

We study three questions. First, how much does adding a balance-weighted projected gap change recovery when the number of groups is known? Second, when the count is unknown, can a reference distribution for the entire split search help decide whether to continue? Third, what happens when only a few of many features are informative? The primary comparison isolates the gap term by holding the recursive procedure fixed. The broader benchmark assesses how far conclusions from the motivating example extend to other geometries.

## 2. Related work

### 2.1 Compactness, density and sparse features

The K-means criterion assigns observations to centers to reduce squared Euclidean distances. K-means++ changes the distribution of initial centers to favor well-separated seeds [1]. Better initialization can help optimization, but it leaves the compactness criterion unchanged. Long parallel groups therefore provide a useful way to distinguish a limitation of the objective from a poor starting partition.

DBSCAN joins observations through dense neighborhoods and permits a noise category [2]. A hierarchy of density estimates provides a way to investigate groups at multiple density levels [3]. These approaches motivate comparisons on curved structures and in the presence of noise. A practical complication is that the present study requires an assignment for every held-out observation. The rule used to extend a density clustering to new observations consequently forms part of the comparison.

When many features are irrelevant, the principal difficulty can shift from choosing a boundary to choosing the coordinates that define distance. Witten and Tibshirani developed a framework for sparse clustering through feature weighting [4]. We compare sparse K-means with a local alternative in which the active features can change from one branch to another.

### 2.2 Divisive clustering and separating hyperplanes

Principal direction divisive partitioning uses leading directions of variation to organize recursive splits [5]. Projection-pursuit methods search for directions that reveal cluster structure, and existing implementations already construct hierarchical partitions from such projections [6]. The maximum clusterability approach in that framework uses a variance ratio to assess a proposed binary partition [6]. This makes it particularly relevant to the zero-weight LRS criterion. Minimum density hyperplanes explicitly seek separating surfaces in regions of low estimated density [7]. Maximum margin clustering also treats separation as an unsupervised objective [8].

These precedents place LRS within a developed family of methods. Its specific design combines the full-dimensional reduction in squared error with a local spacing measured on a one-dimensional projection. Once the projection has been sorted, each candidate threshold has an immediately available spacing. This avoids density bandwidth selection for that term. It also introduces sensitivity to individual observations near a gap. A direct comparison with minimum density and projection-pursuit methods remains necessary to establish the incremental value of this particular score.

### 2.3 Choosing the number of groups

Silhouette widths compare cohesion within an assigned group with proximity to the nearest alternative group [9]. The gap statistic compares observed dispersion with its expected value under a reference model [10]. In our implementation these criteria select among partitions of an existing tree. In contrast, a local stopping decision can change which branch is expanded next.

Statistical testing within clustering hierarchies has precedents in the work of Kimes and colleagues [11]. Rotation tests provide a way to generate reference samples under Gaussian assumptions while retaining covariance information [12]. We apply this idea to the score returned by the LRS search. A key distinction is between testing the original sample and testing a subset selected through earlier splits. The latter requires additional inferential justification.

## 3. Methodology

### 3.1 Candidate partitions

Let a node contain $m$ observations $x_i$ in $p$ dimensions, with mean $\bar{x}$. Define its total sum of squares by $W=\sum_i\|x_i-\bar{x}\|^2$. For a unit direction $u$, order the projected values $z_i=u^\top(x_i-\bar{x})$. A cut after rank $j$ is feasible when $z_{(j)}<z_{(j+1)}$ and both children contain at least $h$ observations. The threshold is the midpoint of the two values. An observation goes left when its projection is at most the threshold.

Let $L$ and $R$ denote the children, with sizes $m_L$ and $m_R$. Expanding squared deviations around each child mean eliminates the cross terms because within-child deviations sum to zero. The resulting reduction in dispersion is

$$
\Delta=W-W_L-W_R=\frac{m_Lm_R}{m}\|\bar{x}_L-\bar{x}_R\|^2.
$$

The partition is determined on one projection, whereas the gain uses all features. If every observation coincides or no feasible cut exists, the node remains a leaf.

### 3.2 Scoring a gap

Let $s_z$ be the sample standard deviation of the projections and $g_j=z_{(j+1)}-z_{(j)}$. For nonconstant projections, the score is

$$
T(u,j)=\frac{\Delta}{W}+\lambda\frac{4m_Lm_R}{m^2}\frac{g_j}{s_z},\qquad \lambda\geq 0.
$$

The first term lies between zero and one. The second rewards an empty interval relative to the scale of the projection. Its balance multiplier equals one at equal child sizes and equals 0.19 for a 5% versus 95% split. A large tail gap can still win. The minimum size constraint provides a separate hard limit. Increasing the weight may disadvantage small but genuine groups.

A common rescaling of all features by a positive constant leaves the score for a corresponding cut unchanged. Both sums of squares scale quadratically and both projected lengths scale linearly. Unequal feature rescaling can change the result. We therefore specify preprocessing separately for each experiment.

### 3.3 Search, growth and prediction

We retain the highest scoring candidate among the directions searched at a node. In two dimensions the main fixed-count geometry benchmark uses a one-degree grid. In higher dimensions the candidate set includes coordinate axes, principal directions, a two-means direction and random directions. The implementation can refine a direction toward the difference of the child means and rescan thresholds while the score increases. This finite search does not guarantee a global optimum.

For each direction, sorted cumulative sums give both child means at every feasible rank. With $D$ directions already available, scanning a node costs $O(D(m\log m+mp))$ using comparison sorting as an upper bound. Direction construction, optional refinements and reference simulations add work. A complete tree sums these costs over its evaluated nodes.

Among eligible leaves, the procedure expands the one with greatest $WT$. At zero weight this priority is the absolute reduction in dispersion. For a target count, growth stops upon reaching that count or exhausting feasible splits. The fixed-count implementation can retry with capacity-preserving cuts. When $n\geq h$, every accepted split preserves the minimum leaf size, so the final count is bounded by $\lfloor n/h\rfloor$. The constraint concerns training assignments. A future batch need not occupy every leaf.

Sparse LRS ranks coefficients by absolute magnitude, examines increasing subsets of features and refines the direction within each subset. It retains the first tested support that preserves at least 95% of the dense score, reverting to the dense cut if necessary. A future row follows the stored inequalities using the training transformations. Each terminal region is an intersection of half-spaces and is consequently convex. This property limits the recovery of curved groups with one leaf per group.

### 3.4 Automatic stopping

At a candidate node, let $T_0$ be the score returned by the full configured search. For a centered node matrix $Z=UDV^\top$, generate a reference matrix $Z^*=QDV^\top$, where $Q$ is a random orthonormal frame in the subspace perpendicular to the all-ones vector, with the appropriate number of columns. A centered Gaussian matrix followed by sign-corrected QR supplies the frame. Because $Q^\top Q=I$, the reference preserves $Z^\top Z$. No covariance inverse is required.

For each reference sample, repeat the search including its direction and threshold selection. At root sample size $n$, define

$$
a_m=\alpha\frac{m-1}{n-1},\qquad M=\max\{B,\lceil 1/a_m\rceil-1\}.
$$

The second term ensures that the smallest attainable rank probability can reach the cutoff. Given reference scores $T_b$, compute

$$
p_m=\frac{1+\sum_{b=1}^M I(T_b\geq T_0)}{M+1}.
$$

The implementation counts numerical near-ties against splitting. A node is eligible if $p_m\leq a_m$. If the exceedances already observed make rejection impossible even with zero further exceedances, simulation stops early. The output then reports bounds. The selected count is one plus the number of executed splits, subject to the specified cap.

For independent Gaussian rows with a common mean and covariance, left rotations fixing the constant vector preserve the distribution. Conditional on the sample mean and centered cross-product, the orientation of the centered data is invariant. With a prespecified search and identical randomization laws, the root score and reference scores are exchangeable. The rank rule is conservative in the presence of ties. Under this single-cloud null, any split requires a root rejection. Descendants, however, contain rows selected by earlier boundaries. The decreasing cutoffs do not by themselves establish strong family-wise error control. We treat descendant decisions as exploratory.

## 4. Evaluation design

We assessed group recovery with the adjusted Rand index (ARI), which compares pairwise co-membership while accounting for chance agreement [13]. For each synthetic dataset, the first $n$ shuffled observations formed the training sample and another 100 observations evaluated the assignment rule. Class labels were withheld from model fitting. Known-count procedures received the generating count. The primary outcome was held-out ARI, with higher values indicating closer agreement. A second outcome for unknown-count procedures was exact recovery of the generating count.

**Benchmark with supplied counts and density baselines.** We generated 30 replicates per condition across 60 structured conditions and two single-cloud controls. The design varied training size from 50 to 10,000, dimensionality up to 500, group count, signal coordinates, separation, imbalance, correlation, curvature, contamination and geometry. Most sweeps varied one factor around a three-group Gaussian setting with 160 training observations and five predictors. The 26 configurations had different coverage. Only eight covered all structured conditions. We used the original scales except in explicit sensitivity analyses. Recursive fixed-count LRS used a minimum leaf size of three.

For the motivating scenario, each of three groups had a first coordinate uniform on [−10, 10]. The second coordinate was Gaussian with standard deviation 0.4 and mean −2.6, 0 or 2.6. The variance of the first coordinate is 33.33. For equal group weights the second coordinate has variance about 4.67. This disparity explains how splitting along the long axis can yield a substantial variance gain despite mixing the generating groups.

K-means++ used ten starts. For unguided DBSCAN, the neighborhood size was $p+1$ bounded between four and ten, and the radius came from the 90th percentile of the corresponding training neighbor distances. Unguided HDBSCAN used a minimum neighborhood size of five. The guided versions searched a finite grid for a count close to the supplied value. Held-out observations inherited the nearest non-noise training label, with a single-group fallback if every training point was noise. Performance therefore reflects both clustering and assignment. We excluded unknown outlier labels from external scoring.

**Independent selector experiment.** We used 670 new simulated datasets. Nine two-dimensional geometries contributed 30 replicates each. Three separated Gaussian settings contributed another 90. Three single-cloud distributions contributed 100 each. A final 10 datasets had 60 training rows, 80 features, two informative coordinates and separation eight. The three primary selectors used a ceiling of six, a minimum size of five and a margin weight of ten. Two-dimensional searches used five-degree increments. Rotation used $\alpha=0.05$ and an initial budget of 99 draws, with the resolution adjustment above. Gap used ten references. Silhouette considered feasible counts starting at two. A smaller Gaussian bootstrap check reused subsets of the same datasets.

**Uncertainty.** We report means within conditions and equal-condition averages over the specified grid. Paired differences use common simulated datasets. Exploratory within-condition contrasts use descriptive 95% paired t intervals for Monte Carlo uncertainty. Wilson intervals summarize count recovery within a scenario. The contrasts were selected after examining the simulations. These intervals do not account for selection of interesting cases or generalization to new designs.

## 5. Results

### 5.1 Overall performance and dependence on geometry

K-means++ had the largest mean held-out ARI among the eight configurations covering all 60 structured conditions (Table 1). The grid-average difference between variance-only LRS and K-means++ was −0.045, with an approximate Monte Carlo interval of −0.049 to −0.041. The grid contains many Gaussian variants and gives equal weight to each condition. This average therefore reflects the composition of the design. At 10,000 training rows and five predictors, mean ARI was 0.832 for variance-only LRS and 0.876 for K-means++.

**Table 1. Mean held-out ARI across 60 structured conditions.**

| Configuration | Count information | ARI |
|:---|:---|---:|
| K-means++ | Supplied | 0.696 |
| K-means, ten starts | Supplied | 0.695 |
| K-means, one start | Supplied | 0.663 |
| Variance-only LRS | Supplied | 0.651 |
| HDBSCAN | Guided | 0.433 |
| HDBSCAN | Unguided | 0.399 |
| DBSCAN | Guided | 0.150 |
| DBSCAN | Unguided | 0.086 |

On parallel bands, adding the margin term increased mean held-out ARI by 0.994 relative to variance-only LRS (95% paired interval 0.986 to 1.002). Differences in ARI can exceed one because ARI can be negative. The estimate compares the same 30 datasets under both scores. In the scaling sensitivity analysis, margin LRS retained mean ARI between 0.991 and 0.993 over the six combinations of rotation and standardization. These checks reused the same observations.

![Figure 1a. Variance-only LRS on the first band replicate. The cuts divide the long axis and mix the three bands.](variance.png){width=4.75in}

![Figure 1b. Margin LRS on the same training rows. The cuts follow the spaces between bands. Colors denote fitted groups.](margin.png){width=4.75in}

**Table 2. Mean held-out ARI by geometry, 30 replicates per row.**

| Geometry | LRS | Margin LRS | K-means++ | DBSCAN | HDBSCAN |
|:---|---:|---:|---:|---:|---:|
| Rectangles | 0.857 | 1.000 | 1.000 | 0.893 | 1.000 |
| Gaussian | 0.815 | 0.718 | 0.865 | 0.106 | 0.683 |
| Elongated | 0.248 | 0.281 | 0.280 | 0.008 | 0.254 |
| Parallel bands | −0.001 | 0.993 | −0.001 | 0.362 | 0.303 |
| Two moons | 0.314 | 0.312 | 0.291 | 0.506 | 0.430 |
| Rings | −0.001 | 0.009 | −0.002 | 0.535 | 0.315 |
| Spirals | 0.058 | 0.046 | 0.062 | 0.342 | 0.168 |
| Heavy tails | 0.842 | 0.853 | 0.897 | 0.509 | 0.877 |
| Unequal density | 0.700 | 0.738 | 0.761 | 0.499 | 0.743 |

The density methods in Table 2 used unguided settings. The first three columns used the generating count. The Gaussian and curved examples show why one should distinguish parallel bands from elongated or nonlinear groups in general. For example, on rings the margin procedure obtained 0.009 while DBSCAN obtained 0.535. A supplementary spectral clustering fit failed in one rings replicate. Its 29 successful runs remain in the archive, and this failure does not affect the displayed columns.

### 5.2 Sparse features

**Table 3. Mean held-out ARI with two informative coordinates and 160 training observations.**

| Predictors | LRS | Sparse LRS | K-means++ | Sparse K-means |
|---:|---:|---:|---:|---:|
| 100 | 0.707 | 0.726 | 0.781 | 0.872 |
| 200 | 0.556 | 0.744 | 0.347 | 0.886 |
| 500 | 0.172 | 0.463 | 0.040 | 0.877 |

At 500 predictors, sparse LRS improved on ordinary LRS by 0.291 (95% paired interval 0.207 to 0.375). It trailed sparse K-means by 0.414 (interval for sparse LRS minus sparse K-means −0.515 to −0.313). Sparse K-means used a fixed weight constraint of two and ten starts. When the signal was rotated across 100 features, sparse LRS scored 0.516, sparse K-means 0.125 and K-means++ 0.756. The location of the signal relative to the coordinate axes substantially changed the comparison.

### 5.3 Automatic selection

**Table 4. Datasets with exactly the generating number of groups.**

| Scenario | Trials | Rotation | Gap | Silhouette |
|:---|---:|---:|---:|---:|
| Nine geometries combined | 270 | 127 | 39 | 181 |
| Parallel bands only | 30 | 21 | 0 | 0 |
| Elongated only | 30 | 0 | 0 | 14 |
| Separated Gaussian groups | 90 | 84 | 85 | 90 |
| Single clouds combined | 300 | 269 | 297 | 0 |
| Wide, strong signal | 10 | 10 | 10 | 10 |

The bands and elongated rows are subsets of the first row. Silhouette had no one-group candidate when a valid split was available. Its single-cloud result reflects this restriction.

Rotation recovered three bands in 70% of runs (95% Wilson interval 52.1% to 83.3%). It underestimated the count twice and overestimated it seven times. Mean held-out ARI was 0.934 for rotation, 0.591 for silhouette and 0.000 for gap. The first rotation replicate illustrates the distinction between identifying structure and recovering its count. A third split divided a node of 46 rows into groups of 27 and 19, yielding four leaves in a three-band dataset. Its rank probability was 0.010 against a local cutoff of approximately 0.014.

Rotation split 3 of 100 independent normal clouds and 6 of 100 correlated normal clouds. On independent uniform data it split 22 of 100 clouds. Using a reference conditional on each feature’s observed endpoints reduced that count to seven on the same data. The reference model therefore affects the interpretation of a detected split. All three selectors recovered the count in the ten wide examples. Their strong separation and limited replication preclude a general claim about high-dimensional count selection.

### 5.4 Iris illustration

We used the four measurements in the Iris dataset [14] and reserved species labels for evaluation. A seeded random split assigned 120 rows to training and 30 to testing. Scaling used the training sample. The automatic procedure used an initial 199 draws, a six-group cap, minimum size five and weight ten.

**Table 5. One held-out Iris split.**

| Procedure | Achieved count | Test ARI |
|:---|---:|---:|
| Variance-only LRS, requested three | 3 | 0.572 |
| Margin LRS, requested three | 3 | 0.414 |
| Rotation stopping | 4 | 0.411 |
| Silhouette | 2 | 0.518 |
| Gap | 2 | 0.518 |

The automatic fit created groups of 79, 12, 5 and 24 training flowers. Only three leaves received test observations. All 21 held-out versicolor and virginica flowers shared one leaf, while the nine setosa flowers occupied two others. The tree thus produced a reproducible assignment rule with limited agreement with species. A single random split illustrates how to interpret the model and supplies little evidence about performance across applications.

## 6. Discussion

The strongest observed benefit arose when a broad direction of variation competed with a narrow direction containing distinct gaps. The first band comparison isolates this mechanism because it changes the score while retaining the search, the group count and the observations. A large gain in this setting coexists with weaker performance on other shapes. In particular, a width penalty or a larger margin weight cannot make a single convex leaf follow a ring.

The margin weight requires further study. The spacing between adjacent projected observations depends on sampling density. As the sample grows, a gap that looks empty in a small sample may fill. An anomalous observation can also bridge two well-separated groups. Future comparisons should vary the width of the gap, contamination between bands, group imbalance and sample size jointly, and should choose weights without access to evaluation labels.

A Gaussian rotation test asks whether the search produced an unusually strong partition for a Gaussian cloud of the observed covariance. A rejection can reflect a bounded distribution or another departure from Gaussian shape. The uniform results illustrate this distinction. A stronger inferential account would address how ancestor splits truncate the data entering subsequent tests. The present study provides a root-level argument and empirical checks for the remaining tree.

The two simulation panels answer different questions. The broad benchmark compares supplied-count fits and density baselines, while the second compares stopping procedures within LRS. The evidence does not establish a direct advantage of automatic LRS over all clustering algorithms. An independent evaluation should include projection-pursuit and minimum density methods, an application with scientifically meaningful parallel groups, and an assessment of how stable the selected boundaries are across samples.

## 7. Conclusion

A balance-weighted projection gap helped recursive linear cuts distinguish three long, separated bands in the studied simulations. The same score gave little benefit for curved groups, and automatic stopping depended on the assumed single-group distribution. The most defensible use of LRS from these experiments is to investigate data where interpretable linear rules and visible gaps both matter. Results should include the decision path, the achieved count and sensitivity to the margin weight.

## References

[1] Arthur D, Vassilvitskii S. 2007. [k-means++: The advantages of careful seeding](https://theory.stanford.edu/~sergei/papers/kMeansPP-soda.pdf). SODA, 1027–1035.

[2] Ester M, Kriegel HP, Sander J, Xu X. 1996. [A density-based algorithm for discovering clusters in large spatial databases with noise](https://cdn.aaai.org/KDD/1996/KDD96-037.pdf). KDD, 226–231.

[3] Campello RJGB, Moulavi D, Sander J. 2013. [Density-based clustering based on hierarchical density estimates](https://researchonline.jcu.edu.au/46784/). PAKDD, 160–172.

[4] Witten DM, Tibshirani R. 2010. [A framework for feature selection in clustering](https://pubmed.ncbi.nlm.nih.gov/20811510/). Journal of the American Statistical Association 105, 713–726.

[5] Boley D. 1998. [Principal direction divisive partitioning](https://experts.umn.edu/en/publications/principal-direction-divisive-partitioning/). Data Mining and Knowledge Discovery 2, 325–344.

[6] Hofmeyr DP, Pavlidis NG. 2019. [PPCI: An R package for cluster identification using projection pursuit](https://journal.r-project.org/archive/2019/RJ-2019-046/RJ-2019-046.pdf). The R Journal.

[7] Pavlidis NG, Hofmeyr DP, Tasoulis SK. 2016. [Minimum density hyperplanes](https://jmlr.org/beta/papers/v17/15-307.html). Journal of Machine Learning Research 17(156), 1–33.

[8] Xu L, Neufeld J, Larson B, Schuurmans D. 2004. [Maximum margin clustering](https://proceedings.neurips.cc/paper_files/paper/2004/hash/6403675579f6114559c90de0014cd3d6-Abstract.html). Advances in Neural Information Processing Systems 17.

[9] Rousseeuw PJ. 1987. [Silhouettes: A graphical aid to the interpretation and validation of cluster analysis](https://doi.org/10.1016/0377-0427(87)90125-7). Journal of Computational and Applied Mathematics 20, 53–65.

[10] Tibshirani R, Walther G, Hastie T. 2001. [Estimating the number of clusters in a data set via the gap statistic](https://academic.oup.com/jrsssb/article-abstract/63/2/411/7083348). JRSS B 63, 411–423.

[11] Kimes PK, Liu Y, Hayes DN, Marron JS. 2017. [Statistical significance for hierarchical clustering](https://doi.org/10.1111/biom.12647). Biometrics 73, 811–821.

[12] Langsrud Ø. 2005. [Rotation tests](https://www.langsrud.com/stat/rotation.htm). Statistics and Computing 15, 53–60.

[13] Hubert L, Arabie P. 1985. [Comparing partitions](https://doi.org/10.1007/BF01908075). Journal of Classification 2, 193–218.

[14] R Core Team. [Edgar Anderson’s Iris Data](https://stat.ethz.ch/R-manual/R-patched/library/datasets/html/iris.html). R datasets documentation.
