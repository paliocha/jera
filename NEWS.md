# diffFDA 0.99.0

* Initial Bioconductor submission.
* `compareCurves(individual = )`: random curves for repeated individuals
  (trees, plants). The covariance of the coefficients, the degrees of
  freedom (`metadata(res)$df`), the F-tests and the mash likelihoods
  account for the persistent deviations of an individual, which treating
  its samples as replicates counts as independent evidence.
  `simulateCurves(individualSD = )` simulates individual effects.
