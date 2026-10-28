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
* `comparePeriods()`: `K` harmonics with a free period (mFourfit-like, for
  peaked waveforms), more than two groups (`contrast`; `groupPeriod` for all),
  and a warning below three cycles (Zielinski et al. 2014).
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
