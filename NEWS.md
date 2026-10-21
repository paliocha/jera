# diffFDA 0.99.0

* Initial Bioconductor submission.

* `curveTimes()`: on, off, steepest-rise and steepest-fall times of the fitted
  curves with Monte Carlo intervals and p-values and q-values of their
  difference between the groups; `plotCurves(deriv =)` plots derivatives with
  simultaneous bands. Draws of `curveUncertainty()` and `curveTimes()` are
  multivariate t on the residual degrees of freedom when the fit stored them
  (wider intervals for few replicates).
* `shift` and `l2Registered` for B-spline bases: translation registration
  within `timeBasis(maxShift =)` (default a quarter of the time range).
* `clusterCurves()`: clustering of fitted curves by extreme deconvolution, with per-feature uncertainty.
