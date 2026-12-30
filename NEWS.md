# jera 0.99.0

* Initial Bioconductor submission.

* `compareCurves()` with `individual`, repeated samples and
  `groupVariance = TRUE` (engines edgeR and limma): the noise factors of
  the groups, `metadata(res)$groupFactors`, are estimated around the
  individuals' own curves (#226). They were estimated around the group
  curves, before the individuals' curves were fitted, and held part of
  the variance between the individuals of a group, which belongs to
  `metadata(res)$random$groupFactors`. In simulations with equal noise
  and the individuals of one group at 4 times the variance of those of
  the other, the noise factors of the two groups had a ratio of 2.2 to
  3.2 and have 1.0 now, and the factors of the individuals had 3.2 to 3.8
  and have 3.5 to 4.3; a noise that is 4 times as large in one group came
  back as 2.0 to 2.5 and comes back as 3.7 to 3.9. limma takes
  `limma::arrayWeights()` around the design with a curve per individual;
  edgeR takes the squared Pearson residuals of one negative binomial fit
  per individual. Every such fit moves: the factors, the variance between
  individuals, p-values, bands and calls. On null data of 36 designs
  (3 or 6 individuals per group, variance ratios 1, 2 and 4, three
  engines, four data sets each) the share of `pDiff` below 0.05 is
  within 0.002 of what it was. Fits without `individual`, fits with
  `groupVariance = FALSE` and the tests of DESeq2 fits do not move. A
  group whose individuals' curves leave no residual degrees of freedom
  (as many coefficients as libraries in each individual) has the noise
  of the other groups.

* `rotationSets()` on a fit with `individual` takes the variance factors
  of the groups for the individuals, `metadata(res)$random$groupFactors`,
  beside noise factors estimated around the individuals' own curves
  (#226). It left the first out, because its noise factors, estimated
  around the group curves, held most of that variance already. Results
  of such fits move; on null data sets of features had p < 0.05 in 0.03
  to 0.06 of the cases, as before.

* `metadata(res)$outlierIndividuals`: `levelRatio` and `shapeRatio`
  compare an individual with the other individuals of its group, not
  with those of all groups, and take the others around their own curve,
  the mean of their curves weighted by their information (#226). `level`
  and `shape` take the noise of an individual's curve around the curve
  of its group from the information of every individual, so that they
  stay near 1 under noise alone when the individuals have unequal
  numbers of libraries. The groups may differ in how much
  their individuals vary; against the individuals of all groups every
  individual of a group at 4 times the variance was flagged (all engines
  once the noise factors no longer hold that variance; DESeq2 fits
  before). The warning names "the other individuals of their group".
  The flags of fits with `individual` can move, with all three engines.

* `compareCurves()` reports the difference in noise between the groups
  (#56). Three columns: `noiseDiff`, the log2 ratio of the noise variance
  of the second group to that of the first in each feature, moderated
  over the features, and its 95% interval `noiseDiffLower` and
  `noiseDiffUpper`. One entry: `metadata(res)$noise`, the ratio over
  all features and by quarter of the abundance, with an interval that
  rests on the units sampled independently (libraries, or individuals
  sampled repeatedly). An estimate with an interval; no test, q-value or
  call. From the residuals the noise factors of `groupVariance = TRUE`
  are made of (engines edgeR and limma); `NA` and `NULL` with DESeq2 and
  with `groupVariance = FALSE`; a group needs two residual degrees of
  freedom in a feature. In simulations with noise ratios of 1, 2 and 4
  the interval of a feature held the true ratio in 0.96 (limma) and 0.97
  to 1.00 (edgeR) of the features; the interval for all features held it
  in 37 of 40 data sets (limma) and at equal noise in 20 of 20 (edgeR),
  whose log2 ratio is 1 to 2% short where the noise differs (its interval held
  a ratio of 4 in 14 of 20). On real data dealt into two halves it held 0
  in all 12 fits with `K = 2` and in 28 of 30 with `K = 1`. No other
  result moves.
* `?compareCurves` says what a fit with `individual` (a random curve per
  individual) of very few features gives, and why (#227). Fitted one
  feature at a time, 0.107 of the features of null data with equal
  variances had `pDiff` < 0.05, three at a time 0.076 (limma; edgeR
  0.097, DESeq2 0.093), against 0.048 to 0.057 in fits of all 2,000.
  Most of the excess comes from the shape of the covariance of the
  individuals' curves (`Sigma0`), estimated from the features of the
  fit and taken as known: with the shape of the fit of all features
  the small fits had 0.056 to 0.068. No correction held its level in
  all engines, so nothing in the fits changes. The rule that a group
  has a variance factor only with 50 degrees of freedom over the
  features stays: a prior weight in its place (the factors squeezed
  towards 1 by a prior worth 10 features) halved the log of the
  factors of a fit of 10 features (at a variance ratio of 4 with the
  larger variance in the group of 3, `pDiff` < 0.05 in 0.126 of the
  null features where the rule has 0.067) and left fits of one and
  three features nearly as they were (0.236 and 0.177 where the rule
  has 0.235 and 0.186).

* `clusterCurves(shape = TRUE)`: `gate` is a level now (default 0.05),
  not a multiple of the trace of the covariance (default 4), and the
  gate has a test (#217). A curve is clustered when two things hold. The
  F test of the curve against no curve has a p-value below `gate` and a
  Storey q-value below `gate` among the usable curves offered. And its
  squared norm is at least 4 times the trace of its covariance, inflated
  to the F-test as in the mixture: the old gate at its default, now
  fixed. For a covariance that is the same in all directions the old
  gate was itself a bound on the p-value (0.003 with 4 coordinates), but
  a curve in the direction of most noise passed it with a p-value of up
  to 0.4, which is how curves of noise came through. `gate = 1` switches
  the gate off; a value above 1 stops with a message that says what the
  argument means now. When fewer curves pass than a clustering needs,
  the result has no clusters: these curves are in cluster `0`, the mean
  curves and bands of `metadata()` have no columns, and a message of
  class `jeraNoClusters` gives the numbers (it was the error "too few
  usable features"); `matchClusters()` stops on such a result. On real
  data without a difference (15 null splits of five public data sets,
  three engines, all features offered) 41 of 45 fits now have no
  clusters and the other four give a cluster to 0.25 to 0.6% of the
  features; with the old gate 29 of the 45 had a cluster, of up to 5% of
  the features. On fits with a difference the clusters are kept: in 12
  clusterings of two real data sets and 12 of simulated data of their
  size (three engines; the calls and all features) the number of
  clusters is the same and every mean curve is found again with a
  correlation of 1.00. The test alone, the first design, was not enough:
  curves that are there but whose direction is mostly noise blurred the
  clusters, which were not kept in 2 of the 12 real clusterings and 1 of
  the 12 simulated ones at the level 0.05 (2 of 12 real ones at 0.01).
  The gate is a rule of selection, not an error rate of the clusters:
  the features offered by default were chosen on the same data. Results
  of shape mode move where a curve passed the old gate and fails the
  test, which is rare on data with a difference (at most 9 of the 370 to
  2,200 curves that passed the old gate in these fits).

* `clusterCurves()`: a feature offered without a usable curve (a
  coefficient that is `NA`, as for a feature without values in a group
  with `engine = "limma"`) has `cluster` `NA`, as the help says. It had
  the first label (`0`, or `1` with `flat = FALSE`) with `maxProb` `NA`,
  and was among the `members` of that cluster (not in `universe`), with
  and without `shape` (#232).

* The vignette shows how to get the share of the variance of a feature
  per term of the model (the level of the groups, the curve they share,
  the difference between the curves, noise) with variancePartition, from
  the design of a fit (#77). jēra does not compute these shares itself:
  on two data sets the shares of variancePartition were close to shares
  computed from jēra's own fit (rank correlation over the features 0.95
  to 1.00 per term, median absolute difference 0.03 or less).
  variancePartition is in `Suggests`.

* `?compareCurves` says why `method = "test"` keeps its Wald F-tests for
  the features inside the default filter too (#65). edgeR's
  quasi-likelihood F-test was run next to them on the 150 splits of 15
  data sets of the benchmark, on the features that `filter = TRUE` keeps
  and that have reads in both groups. On the 90
  splits without a difference its share of p-values below 0.01 stayed
  inside the bound in each data set, but it made 64 false calls at a
  q-value of 0.05 where the Wald test made 29, and among features with
  10 to 50% zeros its share below 0.01 reached 3 to 5% in three data
  sets (Wald: 1 to 3%). On the 60 splits with spiked differences it
  found 16,249 of 75,087 where the Wald test found 16,142 (0.7% more),
  with 1,003 against 899 calls among the features without a spike; at 25
  to 50% zeros the power at p < 0.01 was 6.8% against 6.7%. The gain in
  power that simulated counts showed for sparse features does not appear
  on real data inside the filter. No result changes.

* `compareCurves(engine = "DESeq2")` without `individual`: the fit has
  the residual degrees of freedom of its design, samples minus
  coefficients, in `metadata(res)$df`, and its tests are the Wald F-tests
  of the other engines on them, as `DESeq2::nbinomWaldTest(useT = TRUE)`
  takes them for its t statistics (#217). They were chi-square likelihood
  ratio tests, which take the estimated dispersions as known: on 12 null
  splits of four public data sets, where no feature differs,
  `method = "test"` called 399 features with them and calls 3 now
  (`"mash"`: 162 and 2), and the share of `pDiff` below 0.05 was 0.049
  to 0.074 per data set and is 0.010 to 0.030. Every p-value, q-value,
  band, interval and call of such a fit moves: the bands of
  `plotCurves()` and the intervals of `curveValues()`, `curveShift()`,
  `curveUncertainty()` and `curveTimes()` take t and F quantiles where
  they took normal and chi-square ones, and `"mash"` and
  `clusterCurves()` inflate the covariances to the F-test as for the
  other engines. A group without any read of a feature has no curve in a
  DESeq2 fit either, so a feature with a rhythm in the other group is a
  `loss` or `gain`, as with edgeR: DESeq2 keeps its fitted means off
  zero, which gave such a group a flat curve with a standard error near
  1, and the feature was `unchanged`. No function has a path for a fit
  without degrees of freedom any more; a result saved by an earlier
  version of such a fit stops with a message that says to fit again.
  Earlier entries below that speak of DESeq2 fits without degrees of
  freedom describe the package before this change. Fits with edgeR,
  limma, or DESeq2 with `individual` are unchanged.

* `compareCurves(method = "mash")`: a feature without an estimable curve
  in a group takes no part in the mixtures any more, neither in the fit
  of their weights nor in the null draws that calibrate `qDiff` (#213).
  Its own results were `NA` already, but its coefficients, with variances
  of up to 1e18, were among those the weights were learned from: in a
  simulated fit of 500 features, 20 without counts in one group at one
  time raised the weight of `loss` from 0.075 to 0.089, and their
  covariances, which need not be positive definite in floating point,
  gave a bare `NaNs produced` from the null draws. The weights are now
  those of a fit without these features, so the posteriors, q-values and
  calls of the other features move slightly wherever a fit has such
  features. With more than two groups a feature with a curve in both
  groups of the pair and none in a further group keeps its statements on
  the pair; it is out of the joint weights and of `qDiffAny`.
  `compareResponses(method = "mash")` leaves such features out of its
  mixtures in the same way. Should a
  covariance of a feature that is left in have no Cholesky factor, a
  warning gives the number of such features and what they are left out
  of.

* `compareCurves()`: whether a group has an estimable curve is judged
  on the fitted curve, not on single coefficients (#213, #216). A group
  has no estimable curve in a feature where the standard error of its
  fitted curve is above 10 (log2), or not finite, at one of the times at
  which the group was sampled; the curve is taken about its mean over
  these times. What follows for such a feature is as before: the
  summaries of that curve and the posterior statements of
  `method = "mash"` are `NA`, and `method = "test"` keeps its tests and
  calls only a tested difference. Until now a coefficient with a standard
  error above 10 decided, and that depends on how the basis is written:
  with `timeBasis("bspline", df = 3)` on the times 0, 8 hours, 4 and 9
  weeks every feature lost these results without a word (two
  coefficients had standard errors of 15 and 19 where the curve at the
  four times had 0.15), and a move of all times by 4 h changed which
  features of a Fourier fit had them. Now the same features have them
  when the origin or the unit of time changes. With a `"bspline"` basis
  the two ends of its range count as times of every group: the standard
  error of a curve extrapolated to an end decides there. Which features
  have an estimable curve changes where a group has few counts at some
  of its times or the basis is a spline; the q-values of the other
  features move with the family. `curveValues()`,
  `curveShift()`, `curveUncertainty()`, `curveTimes()` and
  `compareResponses()` use the same rule.
* `compareCurves()` warns when more than 10% of the analysed features
  have reads in a group and no estimable curve there, with their number,
  the times of the group, the basis and the likely causes (#213, #216),
  and gives a
  message when `engine = "limma"` gets an assay that looks like counts
  (whole numbers, none negative, over a range of more than 50; #216).
* `compareCurves()` with a `"bspline"` basis: a group without a sample
  before the first knot or after the last stops with the group, its time
  range, the range of the basis and its knots, in place of "design is
  not of full rank" (#158). No fit changes.

* `compareCurves(individual = )`: the variance between individuals has a
  factor per group, shared by the features (#202). Until now the scale
  `tau2` of a feature was one number for all groups. When the individuals
  of the group with fewer individuals differed more among themselves than
  those of the other, that group got a covariance that was too small, and
  the tests were liberal (conservative when the larger group varied
  more): in simulations with 3 + 6 individuals at a
  variance ratio of 4, 0.18 to 0.22 of the features without a difference
  had `pDiff` < 0.05 and 51 to 157 of 2,000 were called (`method =
  "test"`; 1 to 10 with `"mash"`). Now the individuals of group `g` have
  the variance `tau2` times the factor of their group,
  `metadata(res)$random$groupFactors` (named by group, geometric mean 1
  over the individuals): the scale of a group is a ratio of sums over the
  features of its moments, and `tau2` is estimated from the sums of
  squares of the groups, each divided by its factor. In the same
  simulations 0.05 to 0.09 of the features have `pDiff` < 0.05 and none is
  called by either method; designs with equal variances keep their level
  (within 0.003) and their true calls. Where the variances differ, fewer
  true differences are found (of 200 in that design 5 to 18, where one
  variance found 68 to 86 next to 111 to 224 false calls). A fit with
  `individual` in which two or more groups have two or more individuals
  changes wherever a factor is not exactly 1, which is the rule: the
  covariance of the coefficients and all that rests on it (p-values,
  q-values, bands, `df`, the mash posteriors, `tau2`, `sdIndividual`).
  `sdIndividual` is the value at the factor 1: the standard deviation in
  group `g` is `sdIndividual` times the square root of its factor. A
  random level (`individualEffect = "level"`) takes the factors in the
  same way. A group with fewer than two individuals has the factor 1 and
  takes the variance of the others (with curves per individual a warning
  says so), and so has a group whose individuals give a sum of squares in
  half of the features or fewer. No two factors differ by more than 100. A
  group has a factor only when its sums of squares have 50 or more degrees
  of freedom over the features, so a fit of a few features keeps one
  variance for all groups: the factors are taken as known, and from 1 or 3
  features alone they raised the share of null p-values below 0.05 by 0.02
  and 0.01 at equal variances. `switchIndividuals()` uses the factors of
  the fit (the scale of an individual in both models, and the reliability
  that bins the bootstrap); `curveUncertainty()`, `permuteIndividuals()`
  and `leaveOneOut()` follow through the covariance or by refitting.
  `rotationSets()` is unchanged: its variance factors of the samples by
  group are estimated around the group curves and already hold most of a
  larger variance between the individuals of a group (`?rotationSets`). A
  feature in which the individuals of one group give no sum of squares (no
  reads in that group) had `tau2` and its tests `NA`; it now takes the
  scale from the other groups (7 to 8 of 10,000 features with edgeR and 0
  to 1 with DESeq2 in two deals of trees, none with a `qDiff` below 0.05).
  What is left: with edgeR and DESeq2, 0.08 to 0.10 of the features
  without a difference have `pDiff` < 0.05 when the group that varies more
  has 2 or 3 individuals, with at most one feature called in a data set.
  With 2 to 4 individuals per group the factors are uncertain (0.53 to
  1.70 for a true 1 in deals of trees of one population).
  `inst/bench/individual_variance.R` runs the simulations.

* The check of single libraries (`metadata(res)$outliers`) takes the
  residuals of a library around the curve of its own individual (#199),
  with `individual` and a curve per individual, for every individual with
  two or more residual degrees of freedom; these libraries are compared
  among themselves. Around the group curve, a deviation of a whole
  individual that the features share stayed in the residuals of its
  libraries: 0.20 to 0.65 of simulated fits without an odd library
  flagged libraries, mostly of one individual, and none do now. Every
  other library is scored as before (without `individual`, with a random
  level, with too few samples per individual: 6 times with `K = 2`, and
  when fewer than 10 libraries can be scored around an own curve). The
  table has two new columns, `individual` and `judged` (`"individual"`
  or `"group"`: the curve the residual is taken around; `NA` for a library
  that cannot be judged). A warning names
  an individual that holds more than half of the flagged libraries (two
  or more). Two costs, in `?compareCurves`: an odd library pulls the
  curve of its individual, so one or two of its other libraries are
  flagged with it; and a library of Douglas-fir needles that was flagged
  in 68 of 75 fits (three engines) is flagged with limma only. No
  estimate, p-value or call changes; the flags, the warnings and, with
  `method = "mash"`, the columns on what a flagged library does to the
  calls change in fits with `individual`.
* `?compareCurves` says what the floor of `Sigma0` does (#193). The
  eigenvalues of the shape of the covariance between individuals are
  raised to at least 5% of the largest. Where individuals differ mostly
  in level, the tests of the curves are then conservative and the bands
  too wide; with few individuals the floor guards the error rate. The
  Details give the numbers of the simulations and of the real data sets
  on which the floor was kept. No result changes.

* Vignette: a section "Related packages" in "Design" says what
  compareRhythms, LimoRhyde, LimoRhyde2, dryR, diffCircadian, RAIN,
  MetaCycle, mashr, Mfuzz, vsclust and coseq cover and what jēra adds
  (#108). `?clusterCurves` names the clustering packages. In "Design",
  two sentences are corrected for `method = "mash"`: the time over which
  the curves differ comes from posterior probabilities, not from a band,
  and `qSame` rests on the class `same` alone.

* `clusterCurves()`: the mean curve of a cluster was too small, by 2%
  with three individuals per group and 1% with six (#194). The mean of a
  cluster is a weighted mean of its curves, and the weights came from
  covariances inflated to the F-test, as the mixture uses them; the
  factor of that inflation grows with the size of the estimated curve,
  so the small curves of a cluster got the larger weights. The mean and
  its band now use the covariances as the fit gives them, with the
  assignments and the cluster covariances of the mixture as before:
  `metadata()$meanCurve`, `lower`, `upper`, `centers` and `coef` change,
  by 1 to 2% of their size in the simulations and by up to a tenth in
  single clusters of real fits, where curves are large against their
  error; `bandDf` changes with the band and, with `shape = TRUE`,
  `spread` with the norm of the mean. In simulations (500 features in
  the cluster, its members given; as many with the opposite difference
  and 1,000 without a difference between the groups, three engines) the
  size of the mean
  difference curve over the true one is now within two standard errors
  of 1 with three individuals per group, its root mean square error is
  0.89 of the earlier one (0.97 to 0.98 with six individuals), and the
  default band holds the true mean difference curve at 0.92 to 0.94 of
  the times (before: 0.89 to 0.90; with six individuals 0.92 to 0.96,
  before 0.92 to 0.95). The band of the mean curve of a group holds it at
  0.94 to 0.99, as before.
  The mixture is not changed: the assignments (`prob`, `maxProb`,
  `cluster`), `misfit`, `pMisfit`, the number of clusters and the
  criteria are as before, up to the numbers of the clusters. These
  follow the peaks of the new mean curves, so clusters can change
  numbers where two peaks are close or where the largest gap between
  the peaks around the cycle becomes another one (none did in 66
  clusterings of 12 fits that were compared). Every result of a fit
  without stored degrees of freedom (DESeq2 without `individual`),
  which was never inflated, is as before. `misfit` is the distance from
  the centre of the mixture, from which `centers` now differs slightly.
  `inst/bench/cluster_mean.R` runs the simulation.

* `?clusterCurves` says how to read a clustering (#96, #194). On real
  data without a difference (null splits of five public data sets, three
  engines) `flat = TRUE` gave a cluster to less than 1% of the features
  in 13 of 15 pairs of data set and engine; `shape = TRUE` to 0 to 0.7%
  with edgeR and limma and 0.2 to 3% with DESeq2. With `flat = FALSE`
  the model has no component for noise and every feature belongs to a
  cluster by the model (its probabilities over the clusters sum to 1),
  so membership says nothing about noise. `maxProb` is the
  certainty against the other components and `pMisfit` the closeness to
  the cluster. The default features (the DiffR calls) include the false
  calls, which are given clusters too, and the band of the mean curve
  of such a cluster held 0 at all times in only 10 of 32: neither a
  cluster of chosen features nor a band of its mean curve that is away
  from 0 is evidence that they differ. A cluster whose band holds 0 at
  all times is not told apart from no difference. The
  curves are relative to the reference of the normalisation, the bulk
  of the features; the mean curve of a cluster inherits it, and no band
  covers it.

* `compareCurves()` warns when sample columns of the assay are identical
  and names them (#118; class `jeraIdenticalSamples`): a copy of a sample
  is not a replicate, and a time series is not made longer by copies of
  itself (Hughes et al. 2017). Whole columns of the assay as given are
  compared, the features that the filter drops included, before the fit
  and after the checks of the input, the filter and `ruv`; the fit is
  that of the data as given. No warning is given where chance gives a
  pair of identical columns or more, taking the features as independent
  and the values as often as they occur (a few features with values that
  repeat, over many samples; always with a single feature). The vignette
  counts the genes with `qDiff` below several
  cutoffs ("How strict is `compareFDR`?").

* New `matchClusters(a, b)` pairs the clusters of two results of
  `clusterCurves()` (#12). The numbers of the clusters belong to one
  result: another group, other features, another `K` or seed number
  them anew (the label switching of mixtures, Stephens 2000). Results
  with the same features (row names) are matched by their members, on
  the Kullback-Leibler divergence of the posterior probabilities `prob`
  of `b` from those of `a`; results with other features on the L2
  distance of their mean curves. The assignment is exact (dynamic
  programming over subsets, up to 16 clusters a result). The value is a
  `DataFrame` of the pairs with their distances, in which a cluster
  without a counterpart has `NA`; `metadata()$distances` has the
  distances of all pairs. The labels of `b` are not changed:
  `m$a[match(b$cluster, m$b, incomparables = NA)]` gives them under the
  numbers of `a`. Results of fits of inputs without row names are
  matched on their mean curves, as row numbers do not identify features
  (`clusterCurves()` passes `metadata()$rowNumbers` on).

* `clusterCurves()` numbers its clusters around the cycle when the basis
  is periodic with one period: from the cluster that follows the largest
  gap between the peaks of consecutive mean curves, not from the first
  peak after time 0 (#12). The numbers then stay as they are when the
  origin of the time axis is moved, as long as one gap is the largest
  and every mean curve has one highest point (of equally large gaps the
  one with the earliest peak after it is taken); before, a cluster whose peak passed the end of the cycle
  became the first. Where the largest gap is not
  the one over the end of the cycle, the clusters of a result have other
  numbers than before, in `cluster`, in the columns of `prob` and in
  every element of `metadata()` by cluster. The clusters, their members
  and curves are the same, and with any other basis the numbers are
  those of before.

* `plotCurves()` returns a ggplot and no longer draws with base
  graphics (#207). The plot is changed by adding to it
  (`+ ggplot2::labs()`, `+ ggplot2::coord_cartesian()`, a theme), saved
  with `ggplot2::ggsave()`, and combined with other plots; inside a loop
  or a function it is drawn only when printed
  (`print(plotCurves(res, id))`). The argument `feature` is now
  `features`, as in `curveValues()`: several features give one panel
  each, in the order asked for, with the shaded times of each. `...`,
  which went to `graphics::plot()`, is removed: `?plotCurves` gives the
  lines of ggplot2 that replace `main`, `xlab` and `xlim`. The curves
  and bands are those that `curveValues()` returns, and the plot does
  not hold the fit. The points, curves, bands and shaded times are
  those drawn before (204 plots of 40 fits with the three engines and
  both methods, on one machine: the largest difference is 2e-9, in a
  band), except that with a periodic basis of one period the shaded
  times end with the curves: the base plot shaded a strip in the
  margin after the last cycle. The groups differ in line type (solid,
  dashed) and point shape as well as in colour, so that they are told
  apart in grey; the default colours are unchanged, and are 43.6 or
  more apart in CIELAB under simulated colour blindness
  (`inst/scripts/check-plot-colours.R`). With a periodic basis of one
  period the time axis has its breaks at quarters of the period for
  one cycle, at halves for up to three, and at whole periods or
  multiples beyond; where these are not whole numbers (a period of
  12.42 h), and with any other basis, the breaks are those of
  ggplot2. ggplot2 is imported (qvalue brings it into every
  installation of jera already); graphics and grDevices are not
  imported any more. No result of any other function changes.

* `method = "mash"` and a difference that is alone: `?compareCurves`
  says that mash needs more than one difference in a stratum, and
  points to `method = "test"`. The bound on the weight of no difference
  (Zhang, Carbonetto and Stephens 2026) counts the features up to the
  first whose Bayes factor brings the running mean of the sorted Bayes
  factors to 1. A feature that differs alone among features without a
  difference is the last of them: unless the mean reaches 1 before it,
  the weight of no difference is 1 and the feature has `qDiff` 1
  whatever its evidence. Simulated (2,000
  features, one to three of them in antiphase between the groups; three
  engines, three data sets each): of the single differences mash calls
  1 of 9, of two 14 of 18, of three 25 of 27; `method = "test"` calls
  all. Counting one feature fewer in the bound calls all of them too,
  and gave the same calls on 90 real null splits, but one more false
  call in two of the simulated reference fits, so the bound is
  unchanged. Inside the mixtures a feature whose likelihoods underflow
  in every class with weight is now normalised on the log scale: its
  posterior was `NaN` and is that of the classes with weight. Results
  change only in a fit that held such a feature (#204).

* `compareCurves(method = "mash")` and `compareResponses(method = "mash")`
  with several periods in the basis: the mixtures that decide whether
  curves differ take the harmonics of each period. Their classes (a
  change in one harmonic, and in the frame of the shared curve a change
  of its amplitude or of its phase) rest on the pair of coordinates
  (cosine, sine) of a harmonic, and the pairs were those of one period,
  which with several periods are coordinates of different periods or of
  different harmonics. In the simulation below the wrong pairs cost true
  calls and saved no false ones. Simulated (two groups, 48 times
  over four days, periods 24 and 12.42 h, 2,000 features of which 500
  change the amplitude or the phase of one component; means of 5 data
  sets; `inst/bench/several_periods.R`): 95.6 true calls with edgeR
  against 82.8 before, 78.4 against 65.2 with limma and 103.4 against
  94.0 with DESeq2, more in each of the 15 fits, with 0.4, 0.4 and 2.0
  false calls against 1.4, 1.2 and 3.2; without any change one false
  call in 15 fits against none. The classes of
  `metadata()$mash$piDecide` are named by harmonic and period, as the
  columns of the basis are (`harmonic1_24`, `amplitude1_12.42`,
  `phase1_12.42`); they were numbered. Results with one period do not
  change (#203).

* The functions that take the result of `compareCurves()` stop when its
  rows were sorted, subsetted or renamed: `curveValues()`, `plotCurves()`,
  `curveShift()`, `curveTimes()`, `curveUncertainty()`, `functionalPCA()`,
  `clusterCurves()`, `rotationSets()`, `switchIndividuals()` and
  `compareResponses()` (also its `res2`). `metadata()` holds the fit of
  every feature by row, and it does not follow the rows of a copy: after
  `res[order(res$qDiff), ]` or `res[which(res$qDiff < 0.05), ]` these
  functions returned the fit of other features under the names that were
  asked for, without a message, with every engine and both methods. The
  result is kept whole; where a function selects features, it has an
  argument for it (`features`, `feature`, `sets`). The result of an
  input without row names now has its row numbers as row names (`"1"`,
  `"2"`, ...), so that the check covers it, and `metadata()$rowNumbers`
  is `TRUE` for it: `curveShift(sets = )` works on such a result (it
  failed), and `compareResponses(res2 = )` still stops on two of them,
  as row numbers are not names of features. The names of
  `metadata()$filtered` are always those of the features (a `filter`
  with names of its own gave its names). A result of an earlier version
  on which the check stops (an input without row names, a `filter` with
  names) is fitted again. Rows of the same name that change places are
  not seen: feature names should be unique. No value of a fit changes
  (#206).

* `compareCurves(method = "mash")` reports what a flagged library does to
  the calls. A library that is odd in a minority of features bends the
  curve of its group at its time in these features, the mixtures that
  decide whether curves differ learn a lower null weight from them, and
  calls are added among all features, which were false calls in
  simulation (2,000 features, six times, one library high in 5% of the
  features, means of 10 data sets: 3.1 false calls with edgeR against 1.1
  before the library was made odd, 2.5 against 1.3 with DESeq2, and no
  rise with limma, 1.0 against 1.0). `metadata(res)$outliers` has six new
  columns for a flagged library, `NA` otherwise: with the weights of these
  mixtures
  fitted without the features in which the library lies beyond 3 SD,
  `odd` (the number of these features), `calls`, `callsLost` (calls of the
  fit that are no calls then) and the null weights `nullContrast`,
  `nullRhythmic` and `nullArrhythmic`. `metadata(res)$mash` has a new
  element `piDecide` with the weights of these three mixtures in the fit.
  This is a report: no result of a fit changes, and a fit without a
  flagged library takes no longer. Each flagged group and time adds one
  pass of the mixtures (about a quarter of the time of the fit, with 2,000
  and with 10,000 features). A library that is odd and not flagged gets no
  report, and none is given when more than a fifth of the libraries are
  flagged (#139, the last part of #131).
* `compareCurves()` with one or two features stops with a message that
  names the cause, where it stopped with an internal message (`'x' must be
  an array of at least two dimensions`, `newsplit: out of vertex space`) or
  with a wrong one (`fewer than three individuals with enough distinct
  times`, for three individuals per group at 12 times). `method = "mash"`
  needs at least three features, because the weights of its mixtures are
  learned across the features; the message points to `method = "test"`.
  `engine = "edgeR"` needs more than one feature: the library size of a
  sample is the sum of its counts over the fitted features, so with one
  feature every fitted mean equals its count. The fit of one feature with
  edgeR and `method = "test"`, which ran, gave a flat curve by
  construction (amplitude 0, `pRhythm` 1) and is now an error too.
  `engine = "DESeq2"` needs at least three features (its size factors and
  its dispersion trend are estimated across the features). A single
  reporter (a luciferase series, one qPCR target) is fitted on the log
  scale with `engine = "limma"` and `method = "test"`.
  The features counted are those left by `filter`, without the features
  that the rule of a silent group adds. Two further stops with one feature
  on the log scale are gone: `individualEffect = "level"` (`'x' must be an
  array of at least two dimensions`), and `ruv = 2` (`system is
  computationally singular`), where no more hidden factors are estimated
  than there are features. Fits of three or more features are as before
  (#198).
* `clusterCurves()`: the band of the mean curve of a cluster changed, so
  `metadata()$lower` and `upper` differ from earlier results. The features
  of a cluster share the samples (and with `individual` the individuals),
  and the earlier band took their errors as independent: on five real
  datasets without a difference (individuals of one group dealt into
  two) it held the true difference curve of a set at 0.33 to 0.64 of the
  times, the new one at 0.92 to 0.99. The new argument `band = c("samples",
  "features")` has the default `"samples"`: the band from the residuals of
  the fit, with the individuals of the fit, or otherwise its samples, as
  the units (adjustment and degrees of freedom of Bell and McCaffrey
  2002, t quantiles). It says where the curve would be for new individuals
  of the same source under the same conditions. `band = "features"` gives
  the earlier band, which is conditional on the samples. `metadata()` has
  two new elements, `band` (the band of every cluster) and `bandDf` (the
  degrees of freedom at each time). A cluster for which the new band
  cannot be computed (a fit without `logNorm` and its design in
  `metadata()`, missing values in `logNorm`, no residual degrees of
  freedom, a group with one individual) keeps the earlier one, with a
  message. The mean curves, the clusters and all other results are as
  before (#132).
* `clusterCurves()` no longer stops on a fit with a B-spline basis whose
  time range does not hold 0 (`the 'x' data must be in the range ...`): it
  took the names of the basis functions from an evaluation of the basis at
  time 0. Results are as before (#192).
* `src/mash.cpp`: the routines that run in threads no longer call R's
  normal distribution function and density there (`std::erfc()` and
  `std::exp()` take their place in the saddlepoint of the equivalence
  test and in the local false sign rates): p-values and local false sign
  rates can move in their last digits, no call changes. Where the
  probabilities of two times of a feature are tied (a difference of one
  harmonic at two times half a period apart), the time that
  `metadata()$timeDiff` counts can be the other of the two. A missing value
  in the input of the internal routines gives `NA` for that feature in
  every case (a missing variance used to give a posterior mean of 0 and
  a local false sign rate of 1), and is an error for the random number
  stream; the results of `compareCurves()` are as before (#107).
* An error or warning about the input that an internal function raises
  no longer names that function (`Error: colData column 'time' must be
  numeric without NAs` in place of `Error in .ccData(...)`); one raised
  by the exported function itself keeps its call. The messages are as
  before. `permuteIndividuals()` and `leaveOneOut()` catch the error of
  a refit only: it is reported with the refits left out, as before, and
  an error of another step is no longer taken for a failed refit (#102).
* `curveValues()` and `plotCurves()`: a feature without data in the
  reference (first) level of a factor batch variable has no curve at that
  level. Its batch coefficient is not identified: with `engine = "limma"`
  (no value there) the curve sat at the level of another batch, with
  edgeR and DESeq2 (no read there) at the floor of zero reads, with a
  standard error in the thousands (edgeR) or a small one (DESeq2).
  `curveValues()` now gives `NA` for `curve` and `curveSE` of every group
  and keeps the differences between the groups and the derivatives, which
  do not depend on that level where another batch holds data of every
  group; `plotCurves()` draws the points without
  curves, with "(no curve)" in the legend. `compareCurves()` records the
  features in the new `metadata()$batchReference`. The table of
  `compareCurves()` is as before; a numeric batch column is centred and
  not concerned (#186).
* `compareCurves()`: a feature that one group does not express is called
  where that absence is replicated, although a few of its samples have
  reads (the filter used to set it aside, all results `NA`). With
  `engine = "edgeR"`, two groups, no repeated individuals, the default
  filter and at least three samples of each group at every time of day, a group with
  reads in fewer than half its samples is silent when the highest of its
  medians over the times of day is at most 1/32 of that of the other
  group and the quasi-likelihood F test of the level (one common curve)
  finds it lower (q < 0.05). The feature is then fitted with the reads of
  that group taken as none: `gain` or `loss` where the other group is
  rhythmic, as for a group without reads (`NA` where the other group has
  no estimable curve either). The new column `silentGroup`
  names the group, and `metadata()$silentGroup` holds the rule and the
  candidates with their ratio. These calls are made by rule, without an
  error rate of their own. They join the fit after the other features,
  with their normalisation, dispersion, RUV factors, q-value families and
  mash prior, so every result of the other features is as before.
  Elsewhere such features stay `NA`, with one message that gives their
  number and the reason (#173).
* `compareCurves()`: where a group has reads but no estimable curve (a
  coefficient standard error above 10 in log2, as with no or almost no
  counts over part of the cycle; `ampA` or `ampB` is `NA`), only a tested difference is
  called. `change` stays, with `NA` summaries; `gain` and `loss`, which
  claimed no rhythm in a group whose rhythm could not be assessed, become
  `change` where `qDiff` is below `compareFDR` and `NA` otherwise;
  `unchanged` and `arrhythmic` become `NA`. With `method = "mash"` all
  of these features are `NA` (mash needs the curve estimates). Every
  p-value, q-value and estimate is as before (those that need the curve
  stay `NA`), and a feature with a group without any read is called as
  before (#157).

* A group without a curve (no reads, or too few for a curve: `ampA` or
  `ampB` is `NA` in the table, as for a `gain` or a `loss` of a group
  without reads).
  `plotCurves()` draws its points but no line and no band, takes the
  axis from what is drawn and says "(no curve)" in the legend; the band
  of such a group set the axis to about -10,000 to 10,000, and the other
  curve looked flat. `curveValues()` gives `NA` for its curve and
  standard error and for the differences with it, as its help said and
  as limma fits already gave for a group without observations; count
  fits gave the floor value of the fit with a standard error of several
  thousand. A limma group whose coefficients have a standard error above
  10 (log2) is such a group too, and its values are `NA` now. With limma the curve
  of the other group of such a feature was not drawn either (its band
  took the `NA` coefficients of the group without observations), nor
  the curves of the pair when a third group had none: the coefficients
  of a group without a curve no longer reach the other curves.
  The `NA` of `curveValues()` also holds at a time where the basis is zero
  (the left end of a B-spline basis), which gave the level. A feature set
  aside by the filter stops with a message (it stopped with "need finite
  'ylim' values"). Features with an estimable curve in every group and
  no `NA` coefficient are drawn and returned as before (#175).

* `plotCurves()` with `engine = "limma"`: a curve that `curveValues()`
  gives is drawn when a coefficient of another group, or of another group's
  drift, is `NA` (an aliased column); before, one such `NA` dropped a curve
  that `curveValues()` gives, or the points of both groups with `trend = TRUE`.
  The points of a group are not drawn when its own drift is `NA` (#184).

* `?compareCurves` (argument `filter`) says that a feature the filter
  sets aside has `NA` in every column, that this means "not tested" and
  not "no difference", and that a group with reads in fewer than half
  its samples is such a case, unlike a group without any read (#173).

* `metadata(res)$dfResidual` of `compareCurves()` counts a group's
  replicates against its times (and the trend) alone, without the batch
  columns, which the model's degrees of freedom already pay for. A
  covariate with a value per sample (a genetic principal component,
  RIN) left every group without replicates and gave the message "no
  replicates" on every fit; a factor batch split the replicates of a
  time by its levels. Three samples at each of six times now give 12
  replicate degrees of freedom per group with or without a batch, and
  no "no replicates" message. A design with one sample per time of day
  (per time, with `trend`) keeps its message.
  Nothing else changes: the replicate degrees of freedom enter no test
  (#155).

* `step` of `curveShift()` is checked: one positive number of at most
  half the period, otherwise an error that says so. A step above half
  the period and at most the period gave a grid of one point, so every
  shift was `center` minus half the period with an interval over the
  whole cycle, without a message;
  0, negative steps and steps above the period stopped with an error of
  `seq()`. The step is made to divide the period, `period / round(period
  / step)`, the spacing of the nearest whole number of cells: 5 h of a 24-h period gave the grid
  -12, -7, -2 and 3 h, whose last cell is 9 h wide, and gives 4.8 h
  now. A step that divides the period gives the grid it gave (#171).

* `features` of `curveShift()`, `curveUncertainty()`, `curveTimes()`,
  `clusterCurves()` and `functionalPCA()` takes row names, as that of
  `curveValues()` does, and all six stop with "'features' must identify
  rows of 'res'" for a name or index that is not a row of `res` or that
  is `NA`. Names stopped with "missing values in 'row.names'" and an index
  outside the rows with an error of BiocParallel from `chol()` (#170).
  Logical and integer indices give what they gave, but for three cases
  that now follow `curveValues()`: a logical shorter than the rows is
  recycled by `clusterCurves()` too, a logical `NA` selects no row, and
  `NULL` selects every row.

* The gap flag of `compareCurves()` (`metadata(res)$largestGap`). A
  group is flagged when its largest gap is at least 1.9 times its median
  gap (it was twice) and more than 1/8 of the period, so that one
  missing time is flagged also when the times are recorded as sampled:
  of the times 0, 4.1, 8, 12.05, 16 and 19.9 h one missing time was
  flagged at one of the six positions, now at all six (#169). 1.8 would
  flag two clusters of times (0, 1, 12 and 13 of 24 h). 1.9 is a rule of
  thumb: times recorded with more jitter can stay below it, and two
  cycles sampled a few minutes apart at every time pool into short and
  long gaps around a small median and are flagged. A flagged group
  has a row for each of its longest gaps, those of at least 0.95 of its
  largest; the warning names each, and `peakInGapA` and `peakInGapB` of
  `curveUncertainty()` and `curveTimes()` mark a peak or trough inside
  any of them. Before, only the first gap of the largest length was
  recorded, and a peak in another was not marked (0, 3, 6, 9, 15 and
  18 h: a peak at 21 h; #167). `peakInGapA` and `peakInGapB` take the
  tolerance of the flag: with a period below about 0.5 in the unit of
  time a peak or trough at the sampled time that ends the gap counted as
  inside (#168). Of 259 groups of 47 designs with one period (the
  bundles of jera-analysis and `melica`) none changes its flag; a
  group that is not flagged keeps its one row.

* `curveShift()` builds its three matrices of profiles with `vapply()`,
  which checks that every feature has a value per point of the shift
  grid, in place of `do.call(rbind, lapply())`. The other fourteen
  `do.call(rbind, )` and `do.call(cbind, )` stay: they bind matrices,
  data frames or pieces of unequal size, and one must give `NULL` for
  an empty list. So do the loops that grow a list or a table: the two
  that can run long were measured and cost nothing, the others take a
  few steps (one per group, period, event or harmonic). Results are
  unchanged (#105).

* `curveShift()` gave every feature the p-value of the first one,
  `pShift` and `pShiftScale` alike, in a fit without residual degrees of
  freedom (DESeq2 without `individual`): the chi-square p-values were
  taken with
  `ifelse()` on a condition of length one, which returns one value. Each
  feature now has its own, and `qShift` and `qShiftScale` follow. Fits
  with residual degrees of freedom (edgeR, limma, DESeq2 with
  `individual`) are unchanged, and so are the shifts and their
  intervals. Of the 33 `ifelse()` calls in the
  package this is the only one with a condition of length one or a
  costly branch; the other 32 have a vector condition and stay (#104).

* Fifteen loops in R are vectorised: thirteen over the rows or columns
  of a matrix (`apply()` for a largest or smallest value, an order, a
  check for finite values) and the two over the matrices of the features
  in an array, which took the diagonal of each. They are in base R where
  it has a form that gives the same values, otherwise with matrixStats,
  a new import. Medians, standard deviations,
  cumulative sums and quantiles keep their loops, since the vectorised
  forms differ from `median()`, `sd()`, `cumsum()` and `quantile()` in
  the last bit (`cumsum()` on platforms with a long double) or in their
  handling of missing values. Results are unchanged (#103).

* The gap flag of `compareCurves()` (`metadata(res)$largestGap`) missed a
  single missing sampling time. A group was flagged when its largest gap
  was more than twice its median gap and more than 1/8 of the period, and
  one missing time of four or more evenly spaced times leaves a gap of
  exactly twice the median: it was never flagged, and neither were times
  0, 6 and 12 of 24 h. The rule is now at least twice the median gap, and
  more than 1/8 of the period as before. A design sampled at two rates,
  the long spacing at least twice the short one that makes up the
  median and more than 1/8 of the period, is flagged with it. The
  tolerance of the two comparisons now covers the rounding of the times
  to 6 decimals for every unit of time: with a period below 3 in that
  unit (a day, with time in days) rounding decided whether a gap of
  exactly twice the median was flagged, and with a period below 1
  whether a gap of exactly 1/8 of the period was. It
  moves `flagged`, the warning and `peakInGapA` and `peakInGapB` of the
  groups whose gap is exactly twice their median gap, and for those
  short periods of the groups whose gap is exactly 1/8 of the period,
  and nothing else;
  evenly spaced times and `melica` stay silent, and so do two times in a
  cycle and two clusters of times, where the long gaps make up the
  median (`?compareCurves`, which gave another reason for the silent
  cases) (#161).

* `curveShift()` stopped with "different row counts implied by
  arguments" when no feature was selected: `features = integer(0)` or
  `FALSE`, and its default selection in a fit without a feature that
  varies over time in both groups. `curveValues()` stopped with
  "non-conformable arguments" for `features = integer(0)` or `FALSE`
  (its default selects every feature). Both now return their table
  without rows and with the usual columns. No value of a call with
  features changes (#156).

* `curveUncertainty()` gives the ratio of the amplitudes, `ampRatio`
  (B / A), with an interval (`ampRatioLower`, `ampRatioUpper`): a
  continuous measure of damping. A damped copy of the other group's curve
  is called `change`, not `loss`, as long as the data do not favour a
  flat curve, and nothing in the tables said by how much. The interval
  is the percentile interval of the ratio of the signed amplitude draws,
  from the draws that give the other intervals; its bounds are `NA` when
  the amplitude interval of group A includes zero, where the ratio is not
  determined. That rule works for periodic bases with one period; for
  the other bases the draws are unsigned, the interval excludes zero also
  for a flat curve, and the bounds are to be read only where group A is
  called rhythmic. The other columns are unchanged (#135).

* Three ways in which a small design looked stronger than it is now show
  in the output. With `individual`, `compareCurves()` stores in
  `metadata(res)$permutation` the number of distinct `splits` of the
  individuals of the pair into groups of the same sizes, as
  `permuteIndividuals()` counts them, and `minP`, the smallest p-value
  a permutation over individuals can give; a message says so when it is
  above 0.05 (three individuals per group: 10 splits, 0.1, whatever the
  q-values). `curveUncertainty()` gains `peakDefinedA` and
  `peakDefinedB`, `FALSE` when the amplitude interval of that group
  includes zero: the peak of such a curve is still given, with its large
  SE, but can be left out of tables of peaks (periodic bases with one
  period). `switchIndividuals()` warns when `minIndividuals` is below its
  default of 8, and its help example uses the default. No estimate, test
  or category changes (#134).

* `compareCurves()` reports the largest gap in each group's sampling
  around the cycle and warns when a result can rest on it. A periodic
  basis joins the curve across a part of the cycle without samples as if
  the cycle repeated, so a peak or trough inside it is an assumption of
  the basis; only the gaps of single individuals were checked.
  `metadata(res)$largestGap` has a row per group (`start`, `end`,
  `length`, the `median` gap, `flagged`); one warning names the groups
  whose gap is at least twice their median gap and more than 1/8 of the
  period, a rule that leaves evenly spaced times and `melica` alone.
  `curveUncertainty()` and `curveTimes()` gain the logical columns
  `peakInGapA` and `peakInGapB`: the peak or the trough of the group's
  curve lies inside its flagged gap. Periodic bases with one period only;
  no estimate, test or category changes (#133).

* `compareCurves()` flags a library that is odd in a minority of
  features. `metadata(res)$outliers` scored each library by the median of
  its squared standardised residuals, which such a library hardly moves:
  with 2 log2 units added to one library in 5% of 2,000 features it ranked
  7th of 72, p 0.09, not flagged. A second score, the share of features
  whose residual lies beyond 3 SD (`tail`), is compared across libraries
  as the first (`zTail`, `pTail`), with a scale no smaller than the Poisson
  noise of the counts beyond 3 SD, which binds with few features; a
  library is flagged by either, and one
  flagged by the tail alone gets a warning of its own that names its
  share. That library is now flagged (p 1e-12); in 20 simulated data sets
  without an odd library none is. The other columns and every other
  result are unchanged (#137).

* `compareCurves(engine = "limma")` tests a feature that has no
  observations in the reference group. On its samples the intercept and
  the level column of the other group coincide, and the fit inverted a
  singular information matrix: its tests were `NA` (always with
  `groupVariance = FALSE`) or not, by rounding, and the feature was called
  `arrhythmic` instead of `gain`. A column that the others span on a
  feature's observed samples (`NA` in the fit of `lmFit()`) is now left out
  as a column without observations is. Features observed in both groups
  keep their tests, estimates and categories; `qFlatB` moves, as the
  features not observed in the reference join its family. A feature whose
  information matrix is still singular gives a warning with their number
  (#148).

* `compareCurves(method = "mash")` with three or more groups is 6 to 14
  times faster. Nearly all its time was one `mixsqp()` fit of the joint
  prior, whose 1,000 to 1,600 components stayed below the 2,000 at which
  EM steps prune them; the joint fit now prunes at any size, to the
  components that hold 99.9% of the EM weight (81 to 330 here). On the two
  three-group fits of the tests (from 86 and 76 s to 14 and 11 s) and on
  5,000 features of `leung` (from 482 to 35 s) no category or pattern
  changes, `qDiffAny` does not move and `qDiff` moves by at most 2e-16.
  Fits of two groups do not change (#61).

* The call `loss` or `gain` of a feature whose curve is not estimable in
  one group of the pair rests on the difference in mean level (`qLevel`)
  instead of the level column of the design alone. With a Fourier basis
  the two are the same. With a spline basis the level column is the
  difference at the start of the range, so a group with counts only near
  the start was called `loss`. Such features are now `loss` or `gain`
  only when `qLevel` is below `compareFDR` or the group has no counts;
  otherwise `"test"` keeps the call of its difference test, and `"mash"`
  makes no call (#79). On `melica` with a `"bspline"` basis (df 5) the
  category of 8 of 21,561 features changes with `"test"` and of 16 with
  `"mash"`; with a Fourier basis nothing changes. `pLevel` is now the
  test that the categories use, computed once (follow-up to #86).

* `curveShift(sets = )` estimates a set's shift (`delta`) from its
  features' profiles: the minimum of the sum of their profiles, a common
  shift of the set weighted by the features' precision. `lower` and
  `upper` are the arc where that composite profile stays within an
  adjusted F critical value of its minimum, the adjustment allowing for
  correlated noise between the features (Chandler and Bate 2007), and
  never narrower than the likelihood interval. The former values, from
  the mean of the features' posterior vectors, were pulled towards the
  shift of all features, and their intervals did not cover a set's true
  shift. The set test compares the set's shift with that of all
  features, the minimum of their composite profile: `stat` is the
  squared difference over its variance, which allows for correlated
  noise as the interval does, and `p` is from F on 1 and `df` degrees of
  freedom, `df` the effective number of the set's features less one.
  The former test, of the set's mean posterior vector, gave p < 0.05 for
  0.146 of the sets on null splits of `melica` (0.115 now). The test
  does not use the distribution of the shifts, so it compares sets
  whatever its number of support points (#130). That excess came from
  sets chosen on the phase of one pseudo-group: with sets fixed in
  advance, 100 null splits of each of two data sets give p < 0.05 for
  0.05 to 0.07 of the sets. The help says how to choose sets (#143).

* `curveShift(sets = )` no longer stops when the estimated distribution
  of the shifts has one or two support points, as it often has when the
  groups do not differ. `curveShift()` also leaves out features whose
  coefficient covariance is not positive definite, which stopped the
  whole call (#129).

* `curveValues()` returns the fitted curves of every group at times of
  the user's choice, one row per feature and time, with pointwise
  standard errors, and the differences between the groups: by default
  each group's curve minus the mean curve of all groups (they sum to
  zero), with `ref` each other group's curve minus that of the
  reference. `deriv` gives their derivatives. The curves are those that
  `plotCurves()` draws; the basis matrix stays internal (#89).

* `simulateCurves()` has four new arguments, each with the earlier
  behaviour as its default, so that the same seed gives the same counts
  and truth as before: `levelRange`, the range of the levels (log2; a low
  range gives sparse features); `waveform`, the shape of the rhythm, a
  function of the phase angle scaled to the range -1 to 1, so that an
  amplitude stays half the peak-to-trough range; `period` with two
  values, one per group; and `individualAmpSD`, an amplitude factor per
  individual shared by all features (Saint-Antoine and Anafi 2026).
  With two different periods the features drawn as `unchanged` are
  labelled `change`, since their curves differ.
  `rowData()` holds the expected curves of the groups at the sampling
  times, `curveA` and `curveB`, since `ampA`, `ampB` and the phases do
  not describe a curve of any shape. The example of `comparePeriods()`
  in the vignette uses it (#87).

* `compareCurves()` reports the difference in mean level between the
  groups of the pair: `levelDiff` (B minus A, log2; the time mean over
  the period, or over the range of a `"bspline"` basis), with its Wald
  test `pLevel` and Storey q-value `qLevel`, the same for both methods.
  With a Fourier basis it is the group coefficient of the design; spline
  basis functions do not have mean zero, so the contrast adds their time
  means times the difference of the curve coefficients. `levelDiff` is
  `NA` where the curve of a group is not estimable. `curveUncertainty()`
  gives it with its standard error and an exact interval (t quantiles on
  the stored degrees of freedom), since it is linear in the
  coefficients. The categories and all other columns do not change: the
  call of a feature without counts in a group still tests the group
  coefficient alone (#86).

* `melica` now holds the counts of every sequencing lane of each
  library, 1.4 to 1.8 times the reads of the earlier version (31.7 to
  40.3 million per library). ENA registers part of the *Melica* runs as
  *Oloptum miliaceum*, and the earlier counts took only the runs
  registered as *Melica*. The genes are those that
  `edgeR::filterByExpr()` keeps on the new counts: 21,561 instead of
  20,714 (850 more, 3 fewer). `colData`, `rowData` and `metadata` do not
  change. The fit in the vignette now calls 5,164 genes `change` instead
  of 4,937, with the same 2,205 `gain` and 1 `loss`, and still flags no
  library (#122).

* `compareCurves(method = "mash")` no longer stores
  `metadata(res)$mash$pit`, the randomised probability integral
  transform of each feature under the fitted mixture, and the internal
  `.mixPIT()` is gone. The check was read by no analysis. Nothing
  replaces it, and no other result changes. The time of a fit stays the
  same: the check took about 1% of it on `melica` (#8).

* `clusterCurves()` no longer has the arguments `maxit`, `tol` and
  `nfit`. The EM fit stops after 100 iterations or when the mean
  log-likelihood per feature changes by less than 1e-5, and the number
  of clusters is chosen on a random subsample of 5000 features when
  there are more: the values that were the defaults, so no result
  changes (#8).

* `clusterCurves()`, `curveTimes()`, `curveUncertainty()`,
  `switchIndividuals()` and `plotCurves()` no longer have the argument
  `ngrid`. Each uses the number of grid points that was its default (96,
  96, 96, 48 and 200), so no result changes. `compareCurves()` and
  `functionalPCA()` keep `ngrid` (#8).

* `curveTimes()` no longer has the argument `posterior`. It was reserved
  for draws from the posterior of the mash fit, which are not
  implemented: `TRUE` was an error, so there is nothing to use instead.
  The draws are from the fitted coefficients, as in `curveUncertainty()`
  and as before (#8).

* `clusterCurves()` no longer has the argument `nthreads`, which was
  deprecated in favour of `BPPARAM` and never released. Give the number
  of threads as the number of workers of `BPPARAM`, for example
  `BPPARAM = BiocParallel::MulticoreParam(4)`; no cluster is started,
  only the number is read (#8).

* `permuteIndividuals()` and `leaveOneOut()` check `contrast` as
  `compareCurves()` and `comparePeriods()` do, with the same message:
  `'contrast' must name two different levels of '<group>'` (it said "two
  levels"). A contrast that names one level twice now stops at this check.
  Before, `permuteIndividuals()` stopped with "the design has no other
  split of the individuals", and `leaveOneOut()` stopped only when it
  fitted the curves. The check is one internal function for all four (#8).

* `compareCurves(method = "mash")` makes no posterior statement for a
  feature whose curve is not estimable in one group of the pair (no
  counts): `pArrhythmic`, `pSame`, `pGain`, `pLoss`, `pChange`, `qDiff`,
  `qSame`, `lfsrMin`, `hoursDiff`, `l2Shrunk` and its rows of
  `metadata(res)$mash` are `NA`. The mash input of such a feature has a
  huge variance, so these values were the prior, and `qDiff` could fall
  below `compareFDR` for a difference that the help page calls undefined.
  The category is called as before (`loss` or `gain` by the rule on the
  level, or `arrhythmic`). With more than two groups `qDiffAny` and
  `pattern` are `NA` where any group has no estimable curve.
  `compareResponses(method = "mash")` follows the same rule for `lfdr`,
  `qInteraction` and `l2Interaction`, and `functionalPCA(curves = "mash")`
  leaves such features out. These features leave the family of the
  Bayesian FDRs, so `qDiff` and `qSame` of the others move a little; the
  fit of the mixture is unchanged. This is the rule of the equivalence
  tests (#40) for the posterior columns (#79).

* The category `same` of `compareCurves()` is now `unchanged`: `arrhythmic`,
  `unchanged`, `change`, `gain`, `loss`. It means that a feature varies
  over time and that no change between the groups was detected (the
  `same` of Pelikan et al. and of compareRhythms). The evidence that two
  curves are the same is `qSame`, `pSame` and `pEquiv`, which keep their
  names. Only the label changes, no result. A script that compares
  `category == "same"` gets `FALSE` without a message and must be changed
  by hand; `simulateCurves(prop = c(same = ...))` stops with an error that
  names `unchanged`, and its `truth` uses the new label. The defaults of
  `curveShift()` and `curveTimes()` select `unchanged` and `change` (#74).

* `compareCurves()` says when it drops columns of `batch` that the groups
  or the curves already span: a message names the variable, the number
  of columns and what they are confounded with, and a warning says when
  a whole variable is dropped, since the fit is then the same as without
  it. Before, this happened silently. `metadata(res)$batchDropped` holds
  the same table. With `timeBasis(K = "auto")` the choice of the harmonics
  now takes its degrees of freedom from the rank of the design, so that
  batch columns that are dropped no longer count; before, a batch that
  was dropped whole could still change the number of harmonics. Such a
  batch also takes no part in the replicate sets of the `ruv` step any
  more. One case is left, and the warning says so: a batch that the
  curves span at the chosen number of harmonics may be free of them with
  fewer, and then takes part in the choice. Other results do not change
  (#62).

* `compareCurves()` reports two more properties of the design.
  `metadata(res)$batchInflation` is the factor by which the batch term
  multiplies the variance of the difference between the groups, in level
  and in the curves (1 for a batch that is balanced over groups and
  times); from 2 there is a message, since a batch that is partly
  confounded with the groups stays estimable but costs precision.
  `metadata(res)$dfResidual` holds the residual degrees of freedom of the
  model and, per group, those from replicates alone; a group without
  replicates gives a message and fewer than 5 for the model a warning.
  Results do not change (#62).

* `plotCurves()` draws the curves and bands over whole cycles when the
  basis is periodic with one period: from the start of the cycle of the
  first sample to the end of that of the last. Before, they stopped at
  the first and the last sample, so that a series sampled at 0 to 20 h
  was drawn without the stretch from 20 to 24 h, although the basis
  defines the curves there. `xlim` sets the axis as before. Results do
  not change (#69).

* The equivalence p-values (`pEquiv` with `qSame` of `method = "test"`,
  and those behind `qFlatA` and `qFlatB`) are computed by Ruben's (1962)
  series for a positive combination of noncentral chi-squares where they
  are below 0.3, in place of Imhof's integral. The series is a sum of
  positive terms, so a small p-value is accurate in relative terms (to
  1e-8 against an independent reference, down to p-values of 1e-12). The
  integral was asked for an absolute error of 1e-6 and its error flag was
  not read: on real data its p-values were off by up to 13 % near 0.05
  and by a factor of two near 0.001. The series calls nothing of R, so it
  runs in the OpenMP threads, where the integral ran serially: for
  20,000 to 35,000 features the equivalence p-values take 0.004 to 0.05 s
  on one thread, against 0.4 to 3.9 s. The integral remains for features
  on which the series gives up (a noncentrality above about 1300; none
  in the three real data sets checked). Results change: the q-values
  from these p-values move, a few of them across 0.05. Categories do not
  change (#40).

* `compareCurves()`: a feature without counts in one group has no
  equivalence p-value any more: `pEquiv`, `qSame` and the `qFlatA` or
  `qFlatB` of that group are `NA`, as its amplitude already was. The
  curve of such a group is not estimable, and its nominal variance is so
  large that Imhof's integral failed without notice and returned 0.5;
  the exact value is close to 0 and says nothing about equivalence. The
  q-values of the other features change a little, since the family is
  smaller. Categories do not change (#40).

* `compareCurves(method = "mash")` and `compareResponses()`: `qDiff`,
  `qDiffAny` and `qInteraction` no longer depend on the order of the
  features. The null draws behind the bound of these q-values were dealt
  to the features by position; each feature now has the draws of its
  name. The values change slightly, about as much as reordering the
  features changed them before: by up to 0.01 in the package's checks,
  with 6 of 20,000 categories changed in a simulated set and the same
  false discovery proportion. Results stay independent of R's random
  number state (#36).

* `compareCurves(method = "mash")`: `hoursDiff` is 0 for features that
  are not called different (categories other than change, gain and loss),
  as it already was with `method = "test"`. Before, such a feature could
  show hours of difference: the times are flagged within each feature,
  and only the calls control the error rate over features. Values of the
  called features and `metadata(res)$timeDiff` are unchanged.
  `plotCurves()` follows: with either method it shades the times of a
  difference only for features that are called different (#35).

* `clusterCurves()` takes `BPPARAM` like the other functions; its number
  of workers is the number of threads (#39).

* The functions that run in parallel (`curveShift()`, `curveUncertainty()`,
  `curveTimes()`, `switchIndividuals()`, `permuteIndividuals()`,
  `leaveOneOut()`) send a worker only what it needs, not the whole fit:
  with a `SnowParam`, the only parallel backend on Windows, this was tens
  of megabytes per worker. Results are unchanged (#48).

* `compareCurves()` works with edgeR 5 (Bioconductor 3.24): with
  `groupVariance = TRUE` the edgeR engine stopped with "incorrect number
  of dimensions", because `glmQLFit()` no longer returns the leverages.
  They are now computed in the package, and agree with those of edgeR 4
  to rounding error (#23).

* `switchIndividuals()` no longer calls `set.seed()`: the bootstrap draws
  from BiocParallel's random number streams. For p-values that can be
  reproduced, give the backend a seed, e.g.
  `BPPARAM = BiocParallel::SerialParam(RNGseed = 1)`; `set.seed()` no
  longer has an effect on them, and the session's random number stream is
  left untouched. The p-values differ from those of earlier versions by
  bootstrap noise.

* With `engine = "limma"`, `compareCurves()` no longer hides the warnings
  of `limma::eBayes()`, and of `limma::lmFit()` it hides only the one on
  partial `NA` coefficients (a group without observations for a feature).

* `compareCurves(method = "mash")`: `qDiff` no longer depends on the order
  of the samples. For features whose probability of no difference is 1,
  rounding decided whether the null draws at 1 were counted in the bound
  of `qDiff`, which could move it by 0.3; they now always are. Only values
  of `qDiff` far above any threshold are affected (above 0.3 in the
  package's checks), and no call.

* `compareCurves(method = "mash")` with more than two groups is faster: a
  mixture fit whose results were not used is skipped. Results do not
  change.

* `compareCurves()` with several workers: for a feature whose curve has
  one dimension, the equivalence p-value was computed by R's `pnchisq()`
  inside an OpenMP thread. That function checks for interrupts and can
  warn, which is only safe on R's main thread, so an interrupt at that
  moment could crash the session. It is now computed after the threads.
  Results do not change (#33).
* `timeBasis(K = "auto")`: a harmonic that (nearly) every feature has is
  now added. All its p-values are then small, the smoother of
  `qvalue::qvalue()` fails, and the share of features was taken as 0, so
  the harmonic was left out. In that case the share now comes from
  Storey's estimate at a fixed threshold of 0.5. Choices of `K` made
  where the smoother works do not change (#31).
* `curveShift(scale = TRUE)`: the scale of the fit with a shift and a
  scale factor is the least-squares one. The fit used to stop after 10
  alternating steps from a scale of 1, which left `scale` up to 3.6 % off
  for scales far from 1 and the residual too large, so that `pShiftScale`
  was too small for some features. The residual can have several minima
  over the scale; all its stationary points are now found as the roots
  of a polynomial, and the lowest of them and of the two ends is taken.
  A flat curve in one group gives a `scale` of 0 or `Inf`. `scale`,
  `pShiftScale` and `qShiftScale` change, `deltaScale` for a few features
  by one grid step; `delta` and `pShift` do not, beyond rounding. The run
  time is within about 15 % of what it was, shorter for one harmonic and
  longer for two (#32).

* `rotationSets()` is about four times faster: every rotation is applied
  to the tested columns only, since it leaves each feature's sum of
  squares unchanged. The random rotations are the same, and so are the
  results (#44).

* `compareCurves(ruv = )` is not used with repeated individuals. The
  replicates of a time and group are then the individuals, and the
  factors found were the individuals themselves (in simulation always
  the maximum of five, with 99 % of each explained by the individuals),
  next to the random effects that already model them. With `individual`,
  `ruv = "auto"` now keeps no factor and says why in
  `metadata(res)$ruv$why`, and a number of factors is an error. Results
  change only for fits that combined the two (#38).

* DESeq2 moves from Imports to Suggests: `compareCurves(engine = "DESeq2")`
  stops with a message when the package is not installed. Results do not
  change.

* `compareCurves()`: `method = "select"` (the five nested models compared
  by BIC, with `weightCutoff`) and `techRep` are removed. Model selection
  gave no bands and no `hoursDiff`, could not be combined with
  `individual` or more than two groups, and `leaveOneOut()` and
  `permuteIndividuals()` failed with it. Technical replicates are summed
  before the call: `t(rowsum(t(assay(se)), se$sample))` gives the counts
  per biological sample. The results of `"mash"` and `"test"` do not
  change.

* `compareCurves(method = "mash")`: the stratum of features with a shared
  rhythm, over which the mixture weights of the change are learned, is
  now gated by the Wald F-test on the degrees of freedom of the fit, as
  the other Wald tests are, instead of a chi-square on the same
  statistic, which uses the estimated covariance. The documented gate
  of p < 0.05 was 0.07-0.14 at 8-30 degrees of freedom. The stratum is
  a covariate, independent of the change under the null, so the FDR was
  valid before; calls change little (`simulateCurves(4000,
  dispersionSD = 0.5)`, 3 seeds: 1250 calls, FDR 0.047, power 0.984
  before; 1247, 0.046, 0.982 now; no false calls in 3 null splits of
  each Melica photoperiod either way). Fits without degrees of freedom
  (DESeq2) keep the chi-square.

* `clusterCurves()`: new columns `misfit`, the squared Mahalanobis
  distance of each curve from its most probable cluster with that
  cluster's covariance plus the curve's own, and `pMisfit`, its upper
  chi-square tail. Small values mark curves that no cluster explains,
  such as a shape shared by too few features to form a cluster. In
  simulations with three clusters, 1.0-2.4% of curves fell below 0.05
  (3 seeds, two noise ranges): the flag is conservative.

* `functionalPCA()` documentation: why the eigenvalue-weighted sum of
  squared scores (a Mahalanobis distance across features) is a poor
  measure of how unusual a curve is, with references to functional
  versions of the distance.

* `simulateCurves()`: two arguments that bring the simulated sets closer
  to real data; their defaults give the same counts as before for a seed.
  `dispersionSD` draws a dispersion per feature, log-normal around
  `dispersion`: with one value for all features edgeR learns about 1,000
  prior degrees of freedom on 2,000 features (total 1,073), with
  `dispersionSD = 0.5` about 12 (total 54). `minDiff` sets the smallest
  gained or lost amplitude and the smallest phase shift of a change (by
  default 0.5 log2 and 3 h, so that no true change curve has an amplitude
  between 0 and about 0.4 log2); `minDiff = c(0, 0)` gives differences
  of every size down to zero. At 4,000 features (3 seeds, one harmonic,
  `compareFDR = 0.05`) the true FDR of mash and `"test"` is 0.050 and
  0.043 at the defaults (power 0.99), 0.047 and 0.038 with
  `dispersionSD = 0.5`, 0.045 and 0.043 with `minDiff = c(0, 0)` (power
  0.80), and 0.038 and 0.042 with both.

* `plotCurves(level = )`: the pointwise bands of the two curves take t
  quantiles on the degrees of freedom of the fit (`metadata(res)$df`)
  instead of normal ones, as the simultaneous bands do; without degrees
  of freedom (DESeq2 fits) or at infinitely many the band is the normal
  one as before. At 13 degrees of freedom a 95% band is 10% wider (2.16
  against 1.96 standard errors); at 400, about what edgeR learns on
  `simulateCurves()`, 0.3% wider. For `"mash"` the curves
  and bands drawn are those of the fit too, not posterior ones.
  `curveShift()` already took the profile intervals of the shifts at
  F(1, df); it failed on fits without degrees of freedom (DESeq2) when
  given more than one feature, and now uses the chi-square value there.
  The intervals of its `sets` keep normal quantiles, as did the bands of
  the mean curves of `clusterCurves()` (since #132 its `band =
  "features"`): their standard errors come from the spread and the
  information over features, and the results store no degrees of freedom
  for them.

* `compareCurves(method = "mash")`, `compareResponses(method = "mash")`:
  `qDiff`, `qDiffAny` and `qInteraction` are no longer below the plug-in
  FDR of null draws: the null weight of the mixture times the share of
  statistics drawn from the null (N(0, V) with each feature's own
  covariance of the change, 5-25 draws per feature, in the frame and
  stratum of its shared curve) that the fitted mixture places at or below
  a feature's probability of no difference, over the number of features
  there. The running mean of those probabilities alone was liberal where
  every true difference is large and the other features do not differ:
  the prior classes are centred at zero and cannot describe "no change
  or a large one", so features with moderate statistics got too small a
  probability of no difference. On `simulateCurves()` (4,000 features, 3
  seeds; every true difference at least 0.4 log2 in amplitude) the true
  FDR at 0.05 falls from 0.088 to 0.051 with one harmonic and to 0.052
  with two, with 6 of 3,614 and 7 of 3,607 true calls lost; at 0.01, 0.1
  and 0.2 it falls from 0.023, 0.152 and 0.268 to 0.013, 0.097 and 0.202.
  With differences of every size down to zero: 0.049 to 0.045. Three
  groups (2,000 features): `qDiffAny` 0.057 to 0.047, the pair 0.067 to
  0.044. `compareResponses()`: 0.073 to 0.048. Random curves of 4
  individuals per group: 0.079 to 0.050. A set without differences still
  has no calls, `melica` (LD vs SD) keeps its 6,055 DiffR calls with no
  `qDiff` raised among them, and B-spline fits did not change in
  simulations (0.002-0.009). The bound only raises q-values. The draws
  come from a fixed stream of the package's own (a Mersenne Twister in
  C++), so results are reproducible and R's random numbers are not used.
  Run time: 0.3 s more on 6.3 s at 4,000 features with one harmonic, 0.5
  s on 8.4 s with two, and nothing measurable at 19,000 (the number of
  draws is capped). `?compareCurves` and the vignette said that the true
  FDR of mash was 0.01-0.02 at 0.05 in simulations; on `simulateCurves()`
  it has been 0.053-0.088, and the text now gives the figures above.

* `compareCurves(method = "test")`: the simultaneous bands behind
  `hoursDiff`, and the shading of `plotCurves()`, take their critical
  values at the degrees of freedom of the Wald tests (`metadata(res)$df`)
  instead of normal ones: the F quantile for `band = "scheffe"`, so the
  band again excludes zero only where the Wald test rejects, and the tube
  formula of a t-process for `"maxt"` (Liebl and Reimherr 2023). Normal
  critical values were too narrow with few degrees of freedom: on
  simulated t-processes with 8 degrees of freedom a nominal 95% max-t band
  covered 88-92%, now 97% (the formula is an upper bound, conservative
  there). In simulations with 4 times, 2 replicates and a dispersion per
  feature (13 degrees of freedom), 95% bands held the whole true change
  curve of 91% of the features, now 94% (the Wald test there has 6% of
  null p-values below 0.05), and `hoursDiff` of the DiffR features fell
  from 9.3 to 6.6 h: the bands of `hoursDiff` are at the level adjusted
  for selection, far in the tail, where t and normal quantiles differ
  most. `simulateCurves()` has one dispersion for all features, which
  edgeR learns (several hundred degrees of freedom), so nothing changes
  there. Calls, p- and q-values do not change, nor does `"mash"`. With
  `individual` the bands no longer multiply the covariance by
  `df / (df - 2)`, which the equivalence tests keep.

* `inst/bench/bench_calibration.R` and `bench_power.R`: the arm `test`
  runs `method = "test"` again; it had run mash since mash became the
  default method.

* `?rotationSets`: the benchmark results moved from the argument
  `minSize, maxSize` to the details.

* `compareCurves(method = "test")` with edgeR: Wald F-tests of the
  coefficients and their covariance, with the quasi-likelihood degrees of
  freedom, instead of edgeR's quasi-likelihood F-test (#7). The QL F-test
  was anti-conservative on sparse features, whose spline coefficients
  nearly separate: in null splits of the Nagano chamber experiment
  (labels shuffled within time and line, B-splines), 35% of its p-values
  fell below 0.01 among features with more than 75% zeros. The rhythm
  p-values of `"mash"` change in the same way. A group without counts of
  a feature now counts as not expressed (`gain`/`loss`), as for limma.
  `filter = TRUE` also requires counts in at least half the samples of
  every group that has any; sparser groups gave anti-conservative tests
  with either test. Together, on the same null splits: 0.7% of p-values
  below 0.01 instead of 13.8%, and 0-2 pair calls per split instead of
  105-160; 42% of those features were kept (Melica null splits: 98%).
  On `simulateCurves()` power and FDR did not change.
  `filter` also takes a logical vector, one value per feature, to fit the
  caller's own selection (e.g. the looser `edgeR::filterByExpr()` alone).
  On `melica` (LD vs SD, no batch) 4% of mash categories and 6% of
  `"test"` categories change, mostly between `unchanged` and `gain` for genes
  without counts in one photoperiod, and 724 sparse features are now
  filtered.

* `compareCurves(individualEffect = "level")`: a random level per
  individual instead of a random curve, for individuals sampled at a few
  times each (plants harvested at some dates, chamber lines), where a
  curve per individual is not estimable. The level variance is estimated
  and moderated as for the curves, and the coefficients are refitted by
  generalised least squares, which recovers the information between
  individuals. In simulations with plants sampled at three of six times
  it matched the power of plant fixed effects with half the false calls;
  with one or two samples per plant, where plant fixed effects were
  anti-conservative (6.1% of null p-values below 0.05), it stayed
  calibrated (3.9%) and, with mash, called the most changes.

* New `compareResponses()`: does the curve change from A to B equal the
  change from C to D? The interaction contrast of a factorial design
  (photoperiod x genotype, or two species fitted separately with features
  matched by row names), as a Wald F-test (`"test"`) or as the mash
  mixture on the contrast in the frame of the shared curve (`"mash"`). In
  simulations of two experiments x two conditions (3,000 features, 310
  with a different response) both methods call about 200 of the 310 with
  4-7 false calls, and null p-values fall below 0.05 in 4.9%. The
  contrast is additive on the log scale; responses defined as shifts of
  each line's own curve are compared with `curveShift()`.

* `method = "mash"` decides whether the curves differ by a second mixture
  on the change of the curves alone, with the change's own covariance (as
  mashr's analysis of deviations from a common baseline); the joint fit
  only splits each side into arrhythmic or same, and gain, loss or change.
  The joint fit weighed each group's covariance against the other's: where
  one group's curves were noisier than their covariance said and the
  other's quieter (shared deviations of a few plants, genetic principal
  components with high leverage), it read the excess as a rescaled curve.
  The change is judged in the frame of each feature's
  shared curve, estimated under "same curve" and hence uncorrelated with
  the change under the null (Patterson and Thompson 1971): harmonic by
  harmonic it is rotated so that amplitude and phase changes are fixed
  directions with prior classes of their own, and the mixture weights are
  fitted separately for features with and without a shared rhythm (as
  covariate-weighted testing, Ignatiadis et al. 2016), so that an
  arrhythmic majority does not dilute the prior odds of a change. The
  prior also has classes of changes in a single harmonic. A feature
  whose joint covariance is singular is left undecided.
  On 36 null splits of Melica, Nassella and Oloptum (with and without
  genetic PCs) false calls fell from 4,613 (up to 2,001 in one split) to
  27 (at most 22; `method = "test"` 58, at most 21), with 7-26% fewer
  calls on the real LD vs SD fits with genetic PCs. The same holds for
  more groups, for each pair and for `qDiffAny`: with three groups and 10%
  of features rhythmic, 214 of 300 simulated phase shifts are called
  (57 without the frame and strata) and 440 of 600 differences by
  `qDiffAny` (189), at a realised FDR of 0.02. On 36 null splits into
  three pseudo-groups (one or two samples per group and time) false calls
  rose in the thinnest splits (pair calls 327 vs 155 in total, at most
  239; `method = "test"` up to 10,654 in the same splits). On the 864 fauxseq
  datasets of Ananthasubramaniam (2026) recall of differential rhythms is
  unchanged (0.67; macro F1 0.795 vs 0.797) and the realised FDR 0.04
  at a nominal 0.05 (0.02 before).
  `l2Shrunk`, the local false sign rates, `hoursDiff` and `qDiffAny` come
  from the change mixture (in its unrotated frame). Regression tests.

* `compareCurves(batch =)` may name several `colData` columns and numeric
  ones: factors enter as batch effects as before, numeric covariates (e.g.
  genetic principal components) enter centred, so the curves are those of
  a sample at the covariate means. The same genetic adjustment then works
  for inbred lines and outbred plants alike.

* `curveShift()`: is the second curve the first one shifted in time
  (optionally rescaled)? Per feature a profile over a grid of shifts of the
  generalised least squares fit of `c_B = s R(delta) c_A` on the fitted
  Fourier coefficients (a shift is a rotation of each harmonic): the shift
  with a profile interval and Wald tests of the shape left after a pure
  shift and after shift and scale. The distribution of the shifts of all
  features is estimated by NPMLE over the grid, which uses every feature
  with its own precision rather than the features called different; the
  posterior gives each feature's `postDelta`. `sets` (modules, GO terms)
  get the circular mean of their members' posterior shifts, which ignores
  each member's own phase and sign, tested against the mean of all
  features with a null variance that adds the covariance of correlated
  noise (residual correlations after the group x time cell means, carried
  to the posterior vectors by their exact derivatives; a sample-level
  deviation moves the shifts of anti-phased features in opposite
  directions, so one CAMERA inflation factor does not apply). On null
  splits of Melica (fake groups within a photoperiod) 38% of co-expression
  modules had p < 0.05 against random sets and 5% with the correction
  (GO terms: 14% and 1%). `center` reports shifts within half a
  period of an expected value. On Melica (LD 16 h vs SD 8 h light), 97% of
  the change features fit shift and scale, and the shifts are near -6 h.

* `method = "mash"`: the calls no longer depend on the origin of time. The
  prior had rank-one classes along single basis coefficients, e.g. the
  cosine of the first harmonic alone, which a shift of the time axis turns
  into other directions; the grid of scales also came from single
  coordinates. Relabelling the Melica times by 4 h changed 10% of the
  calls. The classes are now full rank in the curve space and the grid comes
  from sums over the coordinates; a 4 h relabelling gives the same calls
  (regression test). On Melica null splits the false DiffR calls fell (K = 2:
  median 6 to 3.5, at most 14 to 7; K = 1: at most 7 to 0); on simulated
  data power and the false discovery proportion were unchanged or slightly
  better; Melica LD vs SD has 7,358 instead of 6,219 DiffR calls.

* `melica`: the sample sheet labels the sampling times in hours since
  long-day lights on, not in clock time (as the Stipeae data of the same
  experiment show); `clock` and `ZT` were 4 h early in both photoperiods
  and are now correct. Differences between the photoperiods are unchanged;
  peak times are 4 h later than before.

* A feature whose information matrix is singular (count engines: fitted
  means near zero over much of a group, e.g. a few spikes among zeros) has
  NA covariances. Before, it could still be called `"unchanged"` when its
  rhythm test passed, because its difference test was NA, and
  `curveTimes()`/`curveUncertainty()` stopped with a Cholesky error on it.
  Now an untestable difference is never called `"unchanged"`, a group with a
  non-finite variance has no curve (NA summaries), and the Monte Carlo
  summaries draw only the estimable groups. On Melica one gene changed
  category (`"unchanged"` to `"arrhythmic"`).

* More than two conditions: `compareCurves()` fits all groups together and
  compares the `contrast` pair (default: the first two levels). With
  `method = "mash"` the prior is over all curves jointly, its classes the
  patterns of shared, separate and flat curves (as in dryR): `qDiffAny` (any
  difference among the groups), the most probable `pattern`, and the pattern
  probabilities in `metadata(res)$mash$patterns`. `method = "test"` adds the
  omnibus `pDiffAny`/`qDiffAny`. Two groups give the same results as before.
  `permuteIndividuals()` and `leaveOneOut()` resample only the contrast pair.
* `hoursDiff` now counts the hours over which the curves credibly differ by
  more than `ampCutoff`: for mash a Bayesian FDR over the hours of the
  probability that the change exceeds `ampCutoff` (after Morris et al. 2008;
  `metadata(res)$mash$exceed`), for `"test"` the hours where the
  simultaneous band excludes `[-ampCutoff, ampCutoff]`. Before, it counted a
  credible sign of any size. `plotCurves()` shades the same hours.
* `method = "test"`: the simultaneous bands behind `hoursDiff` (and the
  shading of `plotCurves()`) are at the false coverage rate adjusted level
  `1 - compareFDR * R / m` for R DiffR features among m (Benjamini and
  Yekutieli 2005), so they keep their coverage among the selected features.
* `compareCurves(individual = )`: `tau2` by Henderson's method 3 over all
  individuals, each in the directions of the basis its own samples
  determine, with Satterthwaite degrees of freedom; the shape `Sigma0`
  still from the individuals sampled over the whole course. Individuals
  missed for part of the course were left out before; on null splits of
  the Douglas-fir annual series (2 vs 3 trees, unevenly sampled) false
  DiffR calls fell from a median of 527 to 5.5 per split (`"test"`) and
  from 604 to 5 (`"mash"`). Complete designs give nearly the same fit as before.
* `switchIndividuals()`: whether the individuals of a fit with random
  individual curves fall into two states ("on" and "off" curves) rather
  than varying continuously around their group's curve, the analogue for
  curves of the switch-like genes of Aqil et al. (2025). A likelihood
  ratio test of one against two normal states shared by the groups, with
  each individual's exact noise covariance, fitted by EM and calibrated by
  a parametric bootstrap from the fitted null (McLachlan 1987), pooled over
  features of similar reliability. Switch features inflate the shape of
  the fit, so a first pass flags them and the shape is re-estimated with
  their moments taken within their two states (Jackson et al. 2010); with
  30% switch features 4.5% of null p-values fall below 0.05 (6.6% with the
  fit's shape). Gives `pSwitch`, `qSwitch`, the share of "on" individuals,
  level, amplitude and peak time of the two state curves, and each
  individual's posterior probability of "on" (`metadata()$posteriorOn`).
  `compareCurves(individual =)` keeps `cov`, `ok` and `group` in
  `metadata(res)$random`.
* `timeBasis("fourier")` takes several periods, e.g. `period = c(24, 12.42)`
  for daily and tidal rhythms, with `K` per period. The components are
  fitted jointly, so close frequencies (12 h, 12.42 h) are not confounded.
  Each period gets its own columns in `compareCurves()`, suffixed with the
  period: summaries on its own cycle (`ampA_P`, `peakA_P`, `shift_P`,
  `l2_P`, ...) and tests of its coefficients alone (`pA_P`, `pB_P`,
  `pDiff_P`, `qDiff_P`). Norms are means over a long course, so the squared
  `l2` is the sum over components; the combined curve's summaries, bands,
  `hoursDiff` and `timeDiff` are over the observed time range, with `ngrid`
  points per cycle of the shortest period. `curveUncertainty()` and
  `plotCurves()` handle the new basis; `K = "auto"` needs one period.
* Random individual curves: an individual's rank and projection are computed
  from the samples a feature observes, so missing (NA) samples of an
  individual sampled over part of the course no longer change `s2`, `tau2`
  or the tests (with a B-spline basis they could make its design singular
  and stop the fit); results for partly sampled individuals can shift
  slightly. A single feature now fits with `individual` (no moderation of
  the variances below three features; no outlier diagnostic below 50).
* `comparePeriods(individual = )`: one period per individual and feature,
  compared between the groups with the individuals as replicates (limma's
  moderated t), the test for one long series per individual, whose
  residuals are autocorrelated; periods per individual in
  `metadata()$individualPeriod`. On simulated hourly series with AR(1)
  noise (0.8) the pooled test gave p < 0.05 for 35% of null features, this
  one for 5%. The documentation says the pooled tests assume independent
  residuals.
* `metadata(res)$timeDiff`: when the groups differ. At each grid time, the
  number of DiffR features whose change credibly exceeds `ampCutoff`, with
  the second curve above (`higher`) or below (`lower`) the first; the
  curve analogue of the temporal variable importance of TensorPLS
  (Giordano et al. 2026).
* `rotationSets()`: competitive gene-set test of curve differences (or
  rhythm) by rotation of the residual space (Dørum et al. 2009, 2014;
  Langsrud 2005), which keeps the correlation between features. All K
  difference coefficients are tested at once (F), samples are
  decorrelated by group variance factors and, with `individual`, the random
  curves, and a set's statistic is the mean of the top half of its
  features' normal scores (mean50), standardised against its rotation
  distribution for p-values below 1 / nrot, with a Cornish-Fisher
  correction for its skewness; `prevalence` estimates each set's share of
  changing features. Null splits of Melica, Leung and A. halleri: 2.5-6.5%
  p < 0.05, none FDR < 0.1 (three more data sets, checked before the skewness
  correction: 3-7%, at most one set); feature permutation called 46-61 of
  200 Melica co-expression sets. On fauxseq sets enriched for DiffR genes
  it found 87-100% where a Fisher test of the mash calls found 73-100%.
* Prevalence and enrichment (Ananthasubramaniam 2026, rules 4 and 6):
  `metadata(res)$prevalence` (methods `"mash"` and `"test"`) estimates the
  shares of features with a rhythm, a rhythm in each group, and a difference
  (Storey's 1 - pi0 at lambda = 0.5). Counts of calls are not prevalences: on
  fauxseq data the DiffR share from the calls was too low by 0.04 on average
  (at worst by half), `prevalence["diff"]` off by 0.01. The documentation
  says to rank all features (`l2Shrunk`, `pDiff`) for gene-set enrichment
  instead of testing the DiffR calls.
* `simulateCurves(gaps = )`: leave out an individual's samples over a time
  interval.
* `method = "mash"` with more than about two groups: components of the
  prior that carry no weight in a few EM steps on a subset of features
  are dropped before the exact fit (four groups have 9001 components; the
  joint fit of Nagano et al. 2019's four seasons took 572 min on 8 cores,
  now 7 min on one). The kept components hold 99.9% of the EM weight; on
  three groups the calls equal those of the exact fit. Fits with at most
  2000 components are unchanged.
* `compareCurves(groupVariance = TRUE)` (new default): one negative binomial
  dispersion per group, shared by all features, estimated from the Pearson
  residuals of the full design and iterated with the fit (edgeR), or one
  variance factor per group by `limma::arrayWeights(var.group = )` (limma),
  after Liu et al. (2015) and You et al. (2023). A single pooled dispersion
  made rhythm tests liberal in noisy groups and conservative in quiet ones,
  and mash calls liberal. In `metadata(res)$groupFactors`;
  `groupVariance = FALSE` gives the previous fit. `simulateCurves()` takes
  one dispersion per group.
* `compareCurves(band = "maxt")`: a correlation and multiplicity adjusted
  (max-t) simultaneous band by the tube formula of Sun and Loader (1994),
  narrower than the default Scheffe band (the same for one harmonic).
* Documentation in the terms of functional data analysis: generalized
  function-on-scalar regression, functional random intercepts, unadjusted
  versus simultaneous bands; the position relative to generalized functional
  additive mixed models (Scheipl et al. 2016).
* `comparePeriods()`: `K` harmonics with a free period (mFourfit-like, for
  peaked waveforms), more than two groups (`contrast`; `groupPeriod` for all),
  and a warning below three cycles (Zielinski et al. 2014). The difference
  of periods is tested by an F-test of a shared period against one per group
  (the Wald test on linearised standard errors was liberal for `K > 1`).
* `compareCurves(method = "test")`: `hoursDiff` is 0 for features not called
  DiffR (the band is per feature, the call controls the FDR over features).
* `curveTimes()`: on, off, steepest-rise and steepest-fall times of the fitted
  curves with Monte Carlo intervals and p-values and q-values of their
  difference between the groups; `plotCurves(deriv =)` plots derivatives with
  simultaneous bands. Draws of `curveUncertainty()` and `curveTimes()` are
  multivariate t on the residual degrees of freedom when the fit stored them
  (wider intervals for few replicates).
* `clusterCurves()`: clustering of fitted curves by extreme deconvolution, with per-feature uncertainty.
* `compareCurves(individual = )`: random curves for repeated individuals
  (trees, plants). The covariance of the coefficients, the degrees of
  freedom (`metadata(res)$df`), the F-tests and the mash likelihoods
  account for the persistent deviations of an individual, which treating
  its samples as replicates counts as independent evidence. Individuals
  whose curves stand out are reported in `metadata(res)$outlierIndividuals`.
  `simulateCurves(individualSD = )` simulates individual effects.
* `permuteIndividuals()` and `leaveOneOut()`: diagnostics for repeated-measures
  designs. The first refits with whole individuals reassigned between the
  groups (DiffR calls that individual differences alone produce: `falseShare`,
  empirical `p`, per-feature `nullFreq`); the second refits without each
  individual in turn and reports DiffR calls that hinge on one individual
  (`stable`, `driver`).
