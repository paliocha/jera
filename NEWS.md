# jera 0.99.0

* Initial Bioconductor submission.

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
