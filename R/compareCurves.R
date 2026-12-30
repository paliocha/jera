#' Compare time courses between conditions
#'
#' Models each feature's log expression as `group + group:basis(time)`,
#' with a negative binomial GLM fitted by edgeR or DESeq2 (counts) or a
#' linear model fitted by limma (log-scale data such as qPCR), and classifies
#' features as `arrhythmic`, `unchanged`, `change`, `gain` (time-varying
#' only
#' in the second group) or `loss` (time-varying only in the first group).
#'
#' In the terms of functional data analysis this is a generalized
#' function-on-scalar regression (Ramsay and Silverman 2005, ch. 13;
#' Crainiceanu et al. 2024, ch. 5) fitted to every feature: the curve is
#' the response, each group has its own coefficient function, and with
#' `individual` it becomes a functional mixed model with a functional
#' random intercept (a curve per individual, not a scalar level). The
#' basis is fixed and low-dimensional rather than penalised, as the
#' sampling times are few (often 6 to 12), so the tests and bands do not
#' condition on an estimated smoothing parameter, as those of penalised
#' fits do. What jēra adds to generalized functional mixed models fitted
#' one response at a time (Scheipl et al. 2016) is the borrowing of
#' strength across thousands of features: moderated variances, the mash
#' prior over curve categories and a random-curve shape shared by all
#' features.
#'
#' With `method = "test"` (after the hypothesis-testing approach of
#' Pelikan et al. 2022) the group curves are compared with a joint test of
#' the group-by-basis interaction at `compareFDR`, among all features:
#' differing curves imply time variation in at least one group, so no
#' rhythm prefilter is needed, and one would bias the q-values (its
#' statistic contains the difference; Bourgon et al. 2010).
#' The tests are Wald F-tests of the coefficients with their covariance
#' (`metadata(res)$vcov`) and degrees of freedom (`metadata(res)$df`;
#' edgeR: the empirical Bayes quasi-likelihood variance and its residual
#' plus prior degrees of freedom; DESeq2: the residual degrees of freedom
#' of the design, samples minus coefficients, as
#' `DESeq2::nbinomWaldTest(useT = TRUE)`), the same as for random
#' individuals and
#' the inputs of `"mash"`. edgeR's quasi-likelihood F-test, a ratio of
#' deviances, was used before and is anti-conservative on sparse features,
#' whose spline coefficients nearly separate: in null splits of a chamber
#' experiment 35% of its p-values fell below 0.01 among features with more
#' than 75% zeros. Among the features that the default filter keeps the
#' two tests nearly agree, and the Wald test is kept there as well: on
#' real data with spiked differences (60 splits of 15 data sets) the
#' quasi-likelihood F-test found 0.7% more of them, and on real data
#' without a difference (90 splits) it made 64 false calls where the
#' Wald test made 29.
#' A group without counts of a feature does not express
#' it, so a rhythm in the other group is `gain` or `loss` (as for limma).
#'
#' Each Wald statistic \eqn{W = b^\top (L^\top V L)^{-1} b} of r contrasts
#' \eqn{b = L^\top \hat\beta} is a studentised Mahalanobis distance
#' \eqn{D^2} of the estimated curve coefficients from zero: studentised
#' because \eqn{V} is estimated (Bose and Roy 1938), per feature from its
#' own replicates and moderated across features. Only scalars of \eqn{V}
#' are estimated, the quasi-likelihood dispersion and, with `individual`,
#' the variance of the random curves times a shape shared by all
#' features, so \eqn{W / r} is referred to F(r, df) as in an ordinary
#' regression F-test, with df those of the moderated variance (Smyth
#' 2004) or Satterthwaite's. A covariance matrix estimated freely per
#' feature from \eqn{\nu} degrees of freedom would make \eqn{W}
#' Hotelling's \eqn{T^2} (Hotelling 1931), referred to
#' F(r, \eqn{\nu - r + 1}): with two individuals per group, one
#' denominator degree of freedom or none.
#' `"mash"` assumes the covariance known, so it is inflated until the
#' chi-square p-value of each feature equals its F p-value.
#'
#' Features with a difference and a minimum amplitude are `gain`
#' (`loss`) when the second (first) group is time-varying at `rhythmFDR`,
#' the other is not, and the data favour a flat curve in the other group
#' over a curve: by the Schwarz criterion (the chi-square statistic that
#' has the p-value of the test of that group's curve, below its degrees
#' of freedom times log n). A
#' rhythm that is missed but supported (e.g. a weak but large curve)
#' leaves the call `change`; the others are `unchanged` if time-varying
#' in either group, else `arrhythmic`. Strict evidence of absence, an
#' equivalence test of H0: the L2 norm of a group's centred curve is at
#' least `ampCutoff / sqrt(2)`, is reported as Storey q-values
#' `qFlatA`/`qFlatB`; with few replicates it is rarely reached.
#' A group without expression has no estimable curve, so a difference is
#' undefined: a feature time-varying in the other group, with a different
#' mean level (`qLevel` below `compareFDR`, or no counts in one
#' group), is then `loss` (or `gain`), for both methods. The
#' equivalence tests are not defined for it either: `pEquiv`, `qSame` and
#' the `qFlatA` or `qFlatB` of that group are `NA`. With `method = "mash"`
#' the posterior of such a feature would be the prior, so it gets no
#' posterior statement: `pArrhythmic`, `pSame`, `pGain`, `pLoss`,
#' `pChange`, `qDiff`, `qSame`, `lfsrMin`, `hoursDiff` and `l2Shrunk` are
#' `NA`, with its rows of `metadata(res)$mash`, and it is not in the family
#' of the Bayesian FDRs. It takes no part in the mixtures either: neither
#' in the fit of their weights nor in the null draws that calibrate
#' `qDiff`. With more than two groups `qDiffAny` and `pattern`
#' are `NA` where any group has no estimable curve; a feature with a curve
#' in both groups of the pair and none in a further group keeps its
#' statements on the pair: it takes part in the mixtures that decide on
#' the pair, and not in the fit of the joint weights of all groups, which
#' the other features give. (With `engine = "limma"` a feature without any value
#' in a further group has no coefficients there and no statement from
#' `"mash"`.) Where no feature has an estimable curve in a group of the
#' pair, the statements of `"mash"` are `NA` for all.
#' A group with reads can still lack an estimable curve: the standard
#' error of its fitted curve is above 10 (log2), or not finite, at one of
#' the times at which the group was sampled, as when it has no or almost
#' no counts at some of them (a complete off-phase, whose log-scale curve
#' has no finite trough). The curve is taken about its mean over these
#' times (the differences among the fitted values, without the level).
#' These do not depend on how one and the same model is written, so the
#' same features have such a curve when the origin or the unit of time
#' changes; the standard error of a single coefficient, which decided
#' before, does depend on it. (Another axis, as the logarithm of time,
#' gives another model with a spline basis, and with it other curves.)
#' With a `"bspline"`
#' basis the two ends of its range count as times of every group: where a
#' group was not sampled up to an end its curve is an extrapolation, and
#' its standard error there decides. When more than 10% of the analysed
#' features have reads in a
#' group and no estimable curve there, a warning gives their number, the
#' times of the group and the basis. The amplitude and peak of such a
#' group, `l2`,
#' `shift` and `levelDiff` are then `NA`, and its rhythm cannot be
#' assessed, so only a tested difference is called: `change` stays, with
#' these summaries `NA`; `gain` and `loss` become `change` where `qDiff`
#' is below `compareFDR` (with the minimum amplitude) and `NA` otherwise;
#' `unchanged` and `arrhythmic` become `NA` ("no claim", not "no
#' difference"). Their tests are as they were: the p-values and q-values
#' are reported, and those that need the curve stay `NA` (`qFlatA` or
#' `qFlatB` of the group, `pEquiv`, `qSame`). `method = "mash"` needs the
#' curve estimates and so calls none of these features (`category` `NA`;
#' `qDiff` is `NA` as well); use `"test"` for them. A feature with a group
#' of the pair without any read is called as before.
#' `unchanged` (the `same` of Pelikan et al. and of compareRhythms) means
#' that no change was detected, and `arrhythmic` that no variation over
#' time was detected; the evidence that a curve is flat is in `qFlatA`
#' and `qFlatB`. Evidence that the curves are the same comes from an
#' equivalence test of H0: the L2 norm of the change curve is at least
#' `ampCutoff / sqrt(2)` (that of a cosine of amplitude `ampCutoff`),
#' after Dette et al. (2018), computed exactly for Gaussian coefficient
#' estimates (by the series of Ruben 1962, with the recursion of Ruben
#' 1974, and by the integral of Imhof 1961 for the few features on which
#' the series gives up): `pEquiv`, with Storey q-values `qSame`; features
#' with `qSame < compareFDR` are shown to be the same.
#'
#' `method = "mash"` is the empirical Bayes counterpart of model
#' selection, by multivariate adaptive shrinkage (Urbut et al. 2019) of
#' both group curves jointly. Each feature's pair of curves is expressed
#' in L2-orthonormal coordinates with its own error covariance, and the
#' prior is a mixture whose covariance classes are the five categories:
#' a point mass (`arrhythmic`), equal curves (the class `same`, behind the
#' category `unchanged`), a curve in one
#' group only (`gain`, `loss`), and changes (`change`): independent curves
#' and changes of a shared curve (partly shared, rescaled, phase-shifted
#' by 3 or 6 h), each on a grid of scales. No class singles out a basis
#' coefficient, so moving the origin of time does not change the calls
#' (rank-one prior covariances also give poorly calibrated local false
#' sign rates; Yang et al. 2024).
#' The mixture weights, learned
#' across features, say how often curves are shared, and every feature
#' gets posterior probabilities of the categories (`pArrhythmic`,
#' `pSame`, `pGain`, `pLoss`, `pChange`). Whether the curves differ is
#' decided by a second mixture on the change of the curves alone (as
#' mashr's analysis of deviations from a common baseline; the likelihood
#' of error contrasts, Patterson and Thompson 1971): the change with its
#' own covariance, against the joint prior classes projected on it. The
#' joint fit only splits each side into arrhythmic or same, and gain, loss
#' or change. The joint fit weighs one group's covariance against the
#' other's, and where one group's curves are noisier than their
#' covariance says and the other's quieter (shared deviations of a few
#' samples, nuisance covariates with high leverage), it read the excess as
#' a rescaled curve and called thousands of features in null splits whose
#' change was unremarkable; the covariance of the change stays right then.
#' The change is judged in the frame of the shared curve of the groups
#' it involves (the pair, or all groups for `qDiffAny`), estimated under
#' "same curve" and so uncorrelated with the change under the null:
#' amplitude and phase changes are fixed directions
#' with prior classes of their own, and the mixture weights are learned
#' separately for features with and without a shared rhythm (Wald F-test
#' p < 0.05 on the degrees of freedom of the fit),
#' as in covariate-weighted testing (Ignatiadis et al. 2016), so
#' that an arrhythmic majority does not dilute the prior odds of a change.
#' A feature with a singular joint covariance is left undecided.
#' Each feature's covariance is
#' estimated, so its statistics are heavier-tailed than normal, most with
#' few replicates: it is inflated so that the Wald statistic for no time
#' variation matches the exact test (as mashr does with
#' `Shat = Bhat / qnorm(p / 2)`). The weight of no difference
#' (`arrhythmic` or `same`) is raised to a conservative Bayes-factor bound
#' (Zhang, Carbonetto and Stephens 2026). Their Theorem 1 shows that the
#' bound is conservative when the features without a difference are
#' independent and many, whatever the prior on the differences, and with
#' a small buffer added, which jēra leaves at zero. The theorem does not
#' cover noise that features share through a few samples' deviations.
#' That the bound protects there is an empirical finding: on real null
#' splits, where samples share such noise, it held the false calls down
#' in jēra's checks (vignette, section "How strict is `compareFDR`?").
#' With this bound mash needs more than one difference in a stratum (the
#' features with a shared rhythm, and those without, are decided apart).
#' A feature that differs alone among features without a difference has
#' the largest Bayes factor. Unless the Bayes factors of the others reach
#' a mean of 1 before it, the weight of no difference is 1 and the
#' feature is not called whatever its evidence (`qDiff` is 1): in
#' simulations mash called 1 of 9 such features, and of two or three
#' some were missed in the same way. Where one or very few differences
#' are expected (a knock-out or a transgene with no other effect, a
#' panel in which one reporter differs), use `method = "test"`, which
#' tests each feature on its own.
#' `qDiff` and `qSame` are
#' Bayesian FDRs (running means of the sorted posterior probabilities of
#' the complement) for a difference and for the same curves.
#' `qDiff` (and `qDiffAny`) is also not below the plug-in FDR of null
#' draws: the number of features without a difference expected at or
#' below a feature's probability of no difference, over the number of
#' features there. The expected number is the null weight of the mixture
#' times the share of null statistics that the fitted mixture places
#' there, from 5 to 25 draws per feature from N(0, V) with the feature's
#' own covariance V of the change (inflated as above), in the frame and
#' stratum of its shared curve. The draws come from a fixed stream of
#' their own, so results are reproducible and R's random numbers are not
#' used. The bound needs the null model only, and can only raise `qDiff`.
#' It matters where nearly every true difference is several standard
#' errors large and the other features do not differ. The prior classes
#' are centred at zero and cannot describe "no change or a large one":
#' features with moderate statistics then get too small a probability of
#' no difference, and the running mean alone is liberal. On
#' `simulateCurves()`, where every true difference has an amplitude of at
#' least 0.4 log2, the true FDR at 0.05 was 0.088 without the bound and is
#' 0.051 with it (at 0.1: 0.152 and 0.097), with 6 of 3,614 true calls
#' lost; with differences of every size down to zero
#' (`simulateCurves(minDiff = c(0, 0))`) it was 0.049 and is 0.045. Time
#' variation is called from the rhythm test as in `"test"` (`pRhythm`,
#' `qRhythm`).
#' DiffR features (`qDiff < compareFDR` and a minimum amplitude) are
#' `change`, `gain` or `loss` from the per-group rhythm tests, as in
#' `"test"`, with a flat curve in the other group favoured when
#' `pGain` (`pLoss`) exceeds `pChange`; in simulations this names the
#' class more often than either the rhythm tests alone or the most
#' probable mash class.
#' `lfsrMin` is the smallest local false sign rate (Stephens 2017) of the
#' centred change curve over the time grid (the full curves in
#' `metadata(res)$mash$lfsr`). `hoursDiff` is the time over which the
#' curves credibly differ by more than `ampCutoff`: of the posterior
#' probabilities that the size of the centred change exceeds `ampCutoff`
#' at each time (`metadata(res)$mash$exceed`), the largest set of times
#' whose mean probability of a smaller change is at most `compareFDR` (a
#' Bayesian FDR over that feature's times, after Morris et al. 2008 and
#' Newton et al. 2004); [plotCurves()] shades these times. A change that is
#' credible in sign but small does not count, and `hoursDiff` is 0 for
#' features not called DiffR.
#' `metadata(res)$timeDiff` sums these flags over the DiffR features: at
#' each grid time, the number whose change credibly exceeds `ampCutoff`
#' with the second curve of the contrast pair above (`higher`) or below
#' (`lower`) the first. It shows when in the cycle the groups differ, the
#' curve analogue of the time profiles of variable importance of
#' multiway PLS (Giordano et al. 2026). It counts calls, so it is a
#' lower bound on the number of features that differ at each time.
#' For `"test"`, `hoursDiff` is the time over which the simultaneous band
#' of the change curve at level `1 - compareFDR` excludes
#' `[-ampCutoff, ampCutoff]` (0 for features not called DiffR). With
#' `band = "scheffe"` it is the Wald
#' ellipsoid of the coefficients projected on each time: it covers every
#' linear functional of the coefficients, so it is conservative for the
#' curve, and it excludes zero somewhere only if the Wald test of the
#' change rejects at that level. `band = "maxt"` takes the critical value
#' of the maximum of the standardised change over the times instead (a
#' correlation and multiplicity adjusted band, Crainiceanu et al. 2024,
#' sec. 2.4; Cui et al. 2022), from the tube formula of Sun and Loader
#' (1994): narrower, the same for one harmonic, but
#' it may then exclude zero where the Wald test does not reject. Unadjusted
#' (pointwise) bands are not used. The variances are estimated, so both
#' bands take their critical values at the degrees of freedom of the Wald
#' tests (`metadata(res)$df`): the F quantile of the Wald test for
#' `"scheffe"`, and for `"maxt"` the tube formula of a t-process (Liebl
#' and Reimherr 2023), an upper bound that is close with many degrees of
#' freedom and conservative with few (a nominal 95% band covered 97% of
#' simulated t-processes on 8 degrees of freedom; with normal critical
#' values 88-92%). A band at level `1 - compareFDR` would
#' cover less often than that among the features selected by their
#' q-values, so the level is adjusted for the selection: with R DiffR
#' features among m, the bands are at level `1 - compareFDR * R / m`, which
#' keeps the false coverage rate of the selected features at `compareFDR`
#' (Benjamini and Yekutieli 2005). In simulations the adjusted bands
#' covered the whole true change curve of 94-98% of the DiffR features at
#' `compareFDR = 0.05`, the unadjusted ones 90-95%. The mash statements
#' need no such adjustment: posterior probabilities do not depend on
#' which features were selected when the prior fits (Dawid 1994;
#' Yekutieli 2012), and in the same simulations 4-6% of the times counted
#' in `hoursDiff` had a true change smaller than `ampCutoff`.
#' `l2Shrunk` is the L2 norm of the posterior mean change curve; posterior
#' mean change curves are stored for [functionalPCA()] with
#' `curves = "mash"`. Likelihoods and
#' posteriors with feature-specific error covariances run in compiled
#' code.
#'
#' Calls are not prevalences (Ananthasubramaniam 2026, rules 4 and 6).
#' The numbers of features called `unchanged`, `change`, `gain` or `loss`
#' reflect the power of each call as much as the biology: DiffR calls
#' at `compareFDR = 0.05` miss changes that are small or rest on few
#' replicates, and those features end up `unchanged` or, in one group only,
#' `gain` or `loss`. To compare the extent of rhythmicity or of
#' differences between conditions, datasets or groups, use
#' `metadata(res)$prevalence` (`"mash"` and `"test"`): the shares of the
#' analysed features with any rhythm (`rhythm`), a rhythm in group A or B
#' (`A`, `B`), and any difference between the curves (`diff`), each
#' `1 - pi0` of the p-values of that test by Storey's (2002) estimator at
#' lambda = 0.5. On eight
#' fauxseq datasets (Ananthasubramaniam's simulator, true DiffR share
#' 0.05-0.17) the share from the calls was off by 0.04 on average and
#' always too low, at worst by half; `prevalence["diff"]` was off by
#' 0.01 (at most 0.02, mostly slightly too low). The share of the same
#' rhythm as a difference of
#' two such estimates is noisier than the count of `unchanged` calls. The
#' mash posterior probabilities summed over features also do worse (the
#' null weight is bounded from below, and flat and shared curves are hard
#' to tell apart with small amplitudes). The estimates assume calibrated
#' p-values, as the q-values do. For enrichment of gene sets,
#' rank all features instead of testing the DiffR calls: by `l2Shrunk`
#' or `1 - pArrhythmic - pSame` (mash) or `pDiff` (test), or use
#' [rotationSets()], which also keeps the correlation between features.
#' On the same
#' data the mash rankings separated true DiffR features from the rest
#' better than the test p-values (area under the ROC curve 0.86-1.00
#' against 0.80-0.99).
#'
#' Repeated individuals (`individual`): columns from the same tree or
#' plant share its own deviations from the group curve, so treating them
#' as independent replicates counts them as more evidence than they are
#' (pseudo-replication), and the tests and posteriors are
#' anti-conservative. With `individual`, each individual has a random
#' curve, `u_i ~ N(0, tau2 * Sigma0)` in the intercept and the basis (in
#' L2-orthonormal coordinates, Sigma0 of trace `1 + K`, shared by all
#' features) with a variance `tau2` per feature; the working model of the
#' fitted negative binomial regression is linear in it (Breslow and
#' Clayton 1993). It is estimated from moments of the individuals' own
#' fitted curves, within and between individuals as in a split-plot
#' analysis of variance: the shape `Sigma0` from the individuals sampled
#' over the whole course (Jackson et al. 2010 for the between-individual
#' covariance), and `tau2` by Henderson's method 3 (Searle et al. 1992,
#' sec. 5.5) over all individuals, each in the directions of the basis its
#' own samples determine, so that a tree missed for part of a season adds
#' what it was sampled for (as PACE pools sparse curves, Yao et al. 2005),
#' with Satterthwaite degrees of freedom, and moderated across features
#' (`limma::squeezeVar()`,
#' Smyth 2004; Phipson et al. 2016): a fit by maximum likelihood per feature
#' would have as few as four degrees of freedom for `tau2`. The eigenvalues
#' of `Sigma0` have a floor: each is raised to at least 5% of the largest.
#' Where the individuals differ mostly in level and hardly in the shape of
#' their curves, the floor gives the curves more variance between
#' individuals than the data show, and the tests of the curves are
#' conservative. In simulations with individuals that differed in level
#' only (3 to 12 per group), 0.013 to 0.021 of the features without a
#' difference had `pDiff` < 0.05; the 95% band of the difference curve was
#' 10 to 15% wider than with a floor of 1% or 0.1% and held the true curve
#' in 0.99 of the features; and with 3 individuals per group 31 to 34 of
#' 200 differences were found where a floor of 1% found 52. For
#' luciferase readings of 96 seedlings per genotype, the band of the
#' difference curve was 5 times as wide as bands built on the seedlings
#' themselves. The floor stays because with few individuals it guards the
#' error rate: when the Douglas-fir trees of one population (5 or 6 trees)
#' were dealt into two groups in 35 ways, so that every call was false, a
#' floor of 1% gave 2.4 times and a floor of 0.1% 3.5 times the false
#' calls of the floor of 5%.
#' The groups need not vary alike between their individuals: an individual
#' of group `g` has the variance `tau2` times the factor of its group,
#' which all features share (`metadata(res)$random$groupFactors`, with
#' geometric mean 1 over the individuals), as `groupVariance` gives the
#' noise a factor per group. The scale of a group is the sum over the
#' features of its sum of squares between individuals less the noise,
#' over the sum of the coefficients of `tau2` in it; the factors are
#' these scales relative to their geometric mean, and `tau2` comes from
#' the sums of squares of the groups, each divided by its factor. A
#' group whose individuals give no such sum of squares (fewer than two
#' individuals), or give one in half of the features or fewer, has the
#' factor 1, and no two factors differ by more than 100. The
#' degrees of freedom take the factors as known, so a group has a factor
#' only when its sums of squares have 50 or more degrees of freedom over
#' the features: a fit of a few features keeps one variance for all
#' groups (with 3 individuals in a group and `K = 1`, fewer than 9
#' features; factors from 1 or 3 features alone raised the share of null
#' p-values below 0.05 by 0.02 and 0.01 at equal variances). One variance
#' for all
#' groups made the tests liberal when the group with fewer individuals
#' varied more: in simulations with 3 + 6 individuals at a variance ratio
#' of 4, 0.18 to 0.22 of the features without a difference had `pDiff` <
#' 0.05 and 51 to 157 of 2,000 were called; with the factors it is 0.05
#' to 0.09 and none is called, and the designs with equal variances keep
#' their level and their true calls. Where the variances differ, fewer
#' true differences are found, as the tests then ask: of 200 in that
#' design 5 to 18, where one variance found 68 to 86 next to 111 to 224
#' false calls. With edgeR and DESeq2, 0.08 to 0.09
#' of the features without a difference still have `pDiff` < 0.05 when
#' the group that varies more has the 3 individuals (the ratio of the
#' two factors is found too low: 3.3 for a true 4), with at most one
#' feature called in a data set.
#' A fit of very few features is liberal for another reason, with equal
#' variances too, and the factors would not mend it. When the 2,000
#' features of such data sets (3 + 6 individuals with a random curve
#' each, equal variances, three data sets) were fitted one at a time,
#' 0.107 of them had `pDiff` < 0.05, and three at a time 0.076 (limma;
#' edgeR 0.097 and DESeq2 0.093 with three), where the fits of all 2,000
#' had 0.048 to 0.057. Most
#' of the excess comes from the shape `Sigma0`, which is estimated from
#' the features of the fit and taken as known: with the shape of the fit
#' of all features the same small fits had 0.056 (limma) to 0.068
#' (DESeq2). The floor of its eigenvalues is not a cause (without it
#' 0.125 for one feature), nor is a variance cut at 0 (in none of these
#' fits). Referring the
#' statistic to Hotelling's T-squared, which takes the covariance of
#' the individuals' curves as unknown, gave 0.029 for one feature and 0.053
#' (limma) to 0.071 (edgeR) for three, so it is no correction that holds
#' in all engines. A few features are therefore best fitted together
#' with the other features measured on the same libraries. Where there
#' are none (a single reporter, a small panel) and there is no
#' difference, a `pDiff` below 0.05 came about twice as often as it
#' should for one feature when the groups varied alike, and more often
#' when the group of 3 varied more, since these fits have one variance
#' for all groups: 0.235 for one feature and 0.186 for three at a
#' variance ratio of 4.
#' A random level per individual (`individualEffect = "level"`) has no
#' shape to estimate; it was not part of these runs.
#' With 2 to 4 individuals per group the factors are uncertain: when the
#' Douglas-fir trees of one population were dealt into two groups, the
#' ratio of the two factors was 0.53 to 1.70. The covariance
#' of the coefficients (`metadata(res)$vcov`) becomes the covariance with
#' the random curves, with a degrees of freedom per feature
#' (`metadata(res)$df`, that of the joint test of both curves) by
#' Satterthwaite (1946), and replaces the quasi-likelihood or likelihood
#' ratio tests by F-tests (for all engines) and the covariance in `mash`.
#' The equivalence tests (`qFlatA`, `qFlatB`, `qSame` for `"test"`)
#' multiply the covariance by the variance of a
#' t distribution, `df / (df - 2)`, an approximation. It is small in the
#' designs checked: at most 1.19 in simulations with 2 to 5 individuals
#' per group and on real splits of 6 individuals without a difference,
#' where leaving it out changed no category. The bands of `hoursDiff` take
#' t critical values with these degrees of freedom instead. `sdIndividual`
#' is the root mean square L2
#' norm (log2) of an
#' individual's random curve at the factor 1, so that in group `g` it is
#' `sdIndividual` times the square root of the factor of the group
#' (`NA` above 10, where near-zero counts in
#' some individual drive it; an individual without counts of a feature has
#' no curve of its own for that feature and is left out of its moments).
#' The removal of unwanted variation (`ruv`) is not used with repeated
#' individuals: its factors come from replicates in the same cell, which
#' are then different individuals, so the factors found are the
#' individuals themselves, which the random curves already model. Batch
#' columns are removed from the response before the individuals' curves
#' are fitted.
#' Without any individual with repeated samples (e.g. one plant per
#' library) the fit is unchanged and `metadata(res)$random$why` says so.
#' `metadata(res)$outlierIndividuals` flags an individual whose curve
#' stands out from the others across features, as a table of `level`
#' (intercept) and `shape` (the basis coefficients; the split into level
#' and shape of the outlyingness follows Dai and Genton 2018): the median
#' over features of the squared deviation from the group curve relative to
#' its noise variance (1 under noise alone; the same value above 1 for all
#' individuals when the individual effects are persistent, a readout like
#' an intraclass correlation), and `levelRatio`, `shapeRatio`: the ratio
#' to the median of the same statistic of the other individuals of its
#' group, flagged at 2.5 or more (`NA` where fewer than three
#' individuals of the group have the statistic). Its group, because the
#' individuals of one group may vary more than those of another
#' (`metadata(res)$random$groupFactors`); and the others are taken around
#' their own curve, the mean of their curves weighted by their
#' information, because an atypical individual pulls the curve of a small
#' group towards itself. In simulations with three to six individuals per
#' group, the 99th percentile of the largest ratio between exchangeable
#' individuals was at most 1.4, also where the individuals of one group
#' had 4 times the variance of those of the other, and 2.3 to 3.1 with 20
#' co-expression modules that each carry a strong individual effect (the
#' largest in groups of three, where 8% of such fits had a flag); a shift
#' of 0.4 to 0.6 (log2) in a quarter to half of the features of one
#' individual of three or four gave 2.7 to 11.6 on average and a flag in
#' 36 of 40 data sets. A shift in all features is removed by the
#' normalisation. The statistics are relative to the noise of a curve:
#' where the individuals differ persistently and one is sampled more
#' densely at the same times and weights, it has less noise and the
#' larger statistic. It is a diagnostic, not a test; refit without the
#' individual to see its influence.
#'
#' Groups often differ in noise (field seasons, tissues, library quality),
#' and one variance per feature pooled over groups then gives too many
#' calls between noisy groups and too few between quiet ones (You et al.
#' 2023). With `groupVariance = TRUE` (default; engines edgeR and limma)
#' each group gets one variance factor, shared by all features and
#' estimated from the residuals of the full design (Liu et al. 2015): the
#' group's negative binomial dispersion (edgeR: its pooled dispersion times
#' group ratios at which the mean squared Pearson residual is 1 per
#' residual degree of freedom, iterated with the fit; equal groups give the
#' pooled fit), or a
#' variance factor that weights the samples (limma:
#' `limma::arrayWeights(var.group = )`). The covariances of the curves, the
#' tests, the mash prior and the bands carry it; the per-feature empirical
#' Bayes quasi-likelihood variance stays on top. The dispersions (edgeR)
#' or factors (limma) are in `metadata(res)$groupFactors`. Batches, random
#' individual curves and RUV factors stay in the fit.
#' With `individual` and repeated samples the factors are the noise of a
#' library around the curve of its own individual: the residuals are
#' those of a curve per individual (limma: the design with all these
#' curves; edgeR: one negative binomial fit per individual, with the
#' columns beside the curves (batches, a trend, and the curves of the
#' groups where the individuals have a level only) at the coefficients of
#' the fit, and the leverages of the design with all curves), as weights
#' are estimated around the model that holds the unit
#' (`edgeR::voomLmFit()` with `block`). What the
#' individuals of a group differ by among themselves is then left to
#' `metadata(res)$random$groupFactors`. Around the group curves the noise
#' factors took up part of it: in simulations with equal noise and the
#' individuals of one group at 4 times the variance of those of the
#' other, the noise factors of the two groups had a ratio of 2.2 to 3.2;
#' they have 1.0 now, and a noise that is 4 times as large in one group
#' comes back as 3.7 to 3.9. A group whose individuals' curves leave no
#' residual degrees of freedom (as many coefficients as libraries in each
#' individual) has the noise of the other groups.
#'
#' The factors are one number per group. Where the groups differ in noise
#' feature by feature is in `noiseDiff`: the log2 ratio of the noise
#' variance of the second group of the pair to that of the first, from
#' the residuals the factors are made of (limma: the residual variance;
#' edgeR: the squared residuals of the counts over the variance that the
#' dispersion the groups share gives at their fitted means, so the ratio
#' is that of the variances relative to this one, sampling noise
#' included, and not that of the dispersions),
#' each variance moderated over the features that have a ratio
#' (`limma::squeezeVar()`, Smyth 2004), with a 95% interval,
#' `noiseDiffLower` and `noiseDiffUpper`. It is an estimate with an
#' interval, and there is no test, q-value or call: the variance of one
#' feature rests on few degrees of freedom (Robinson and Smyth 2008), the
#' intervals are wide, and the column serves to rank features and to read
#' a call with, since a gain or loss of rhythm can be a change of noise as
#' much as of amplitude (Thaben and Westermark 2016). What the data can
#' carry is the statement for all features, `metadata(res)$noise`: the
#' mean over the features of the log2 ratios of the variances before
#' moderation, each less what an F ratio on its degrees of freedom has
#' on average, so that equal noise gives 0 (row `all`), and over the
#' quarters of the features by abundance (`q1`, the lowest, to `q4`; with
#' 40 features or more that have an abundance; the mean of a row's
#' features is in `abundance`), each with a 95% interval. The features of a
#' library share what makes it noisy, so this interval rests on the units
#' that were sampled independently (libraries, or individuals sampled
#' repeatedly), by a jackknife over them, corrected for the leverages
#' of the libraries (Hinkley 1977). A group of one unit has no interval,
#' nor one in which leaving out a unit takes the ratio from more than
#' half of the features that unit has residuals in; where all features
#' have none, a feature that rests on the prior has none either. The
#' features are those of the fit that have a ratio (their number is in
#' `features`). The ratio
#' needs residuals of a group that those of the other do not fix: a
#' batch for every pair of one library of each group leaves none, which
#' is not checked.
#' DESeq2 fits one dispersion per feature for all groups, so with DESeq2
#' the three columns are `NA` and the entry is `NULL`, as with
#' `groupVariance = FALSE`. A group needs two residual degrees of
#' freedom in a feature to have a noise there: one is the lack of fit of
#' its curve as much as noise (6 libraries at 6 times with `K = 2`), and
#' with fewer in every feature the columns are `NA` and the entry is
#' `NULL`. A count of zero that the fit meets with zero is no residual
#' (the rule of edgeR for its degrees of freedom), and a feature added
#' by the rule of a silent group has `NA`. What a curve does not fit
#' counts as noise, and more so in the group with fewer libraries, so a
#' difference in noise is read from a fit with enough harmonics.
#'
#' In simulations with the noise of one group at 1, 2 and 4 times that
#' of the other, the interval of a feature held the true ratio in 0.96 of
#' the features with limma and in 0.97 to 1.00 with edgeR; the interval
#' for all features held it in 37 of 40 data sets with limma and, at
#' equal noise, in 20 of 20 with edgeR. It is short with very few
#' residual degrees of freedom: with three in a group (6 libraries,
#' `K = 1`) it held 0 in 0.93 of 1,500 simulated data sets, with five or
#' more in both in 0.95 to 0.97. Where the noise differs, the
#' ratio of edgeR for all features is 1 to 2% short on the log scale
#' (1.94 to 1.96 for 1.98 at a ratio of 4), and its interval held the
#' truth in 19 of 20 data sets at a ratio of 2 and in 14 of 20 at 4: with
#' edgeR the interval says whether the noise differs, and a large
#' difference is slightly larger than stated. When the samples of one
#' group of real data sets were dealt into two halves at random, the
#' interval for all features held 0 in all 12 fits with `K = 2` (log2
#' ratios -0.30 to 0.24, half-widths 0.37 to 0.67: with 15 libraries or 3
#' individuals per half a difference in noise below about a third is not
#' seen) and in 28 of 30 with `K = 1` (the two: edgeR, a half of 6
#' libraries, low counts); extra noise put into one half was above 0 in
#' all 12 and in 28 of 30.
#'
#' More than two groups: all groups are fitted together, so the
#' dispersions, variances and the mash prior are pooled over all of them
#' (up to the group factors above),
#' and the categories and curve summaries are those of the `contrast`
#' pair (by default the first two levels; A is the first). The prior of
#' `"mash"` is then over all curves at once: its classes are the patterns
#' of shared, separate and flat curves, the set partitions enumerated by
#' dryR (Weger et al. 2021; 5 patterns for two groups, 15 for three, 52
#' for four), with the same changes of a shared curve between two curves.
#' The five categories of the pair are read off the joint posterior.
#' `qDiffAny` is the Bayesian FDR of any difference among the groups (a
#' change of any curve against the first, from the mixture on those
#' changes), and `pattern` the most probable
#' pattern, with the probabilities of all patterns in
#' `metadata(res)$mash$patterns` and their prior weights in
#' `metadata(res)$mash$patternPi`. With `"test"`, `pDiffAny` and
#' `qDiffAny` come from the joint test of every group's curve against the
#' reference. For another pair, refit with another `contrast`.
#'
#' Curve summaries are computed on a grid from the fitted full model:
#' `ampA`/`ampB` (half the peak-to-trough range, log2 scale; equals the
#' cosinor amplitude for a one-harmonic Fourier basis), `peakA`/`peakB`
#' (time of the maximum), `l2` (the L2 distance between the mean-centred
#' curves, \eqn{(|T|^{-1}\int_T (f_A - f_B - \bar f_A + \bar f_B)^2
#' dt)^{1/2}}{sqrt(mean over T of (fA - fB - mean difference)^2)},
#' integrated exactly by quadrature, not as an average over sample
#' points or coefficients) and, for periodic bases, `shift` (the circular
#' shift that best aligns curve B onto curve A; positive means B peaks
#' later) with `l2Registered`, the distance left after that shift.
#' `l2Registered` close to `l2` means a change in shape or amplitude
#' rather than phase.
#'
#' `levelDiff` is the difference in mean level between the groups of the pair
#' (B minus A, log2): the time mean of curve B minus that of curve A, over
#' the period, or over the range of a `"bspline"` basis. With a Fourier basis
#' it is the group coefficient of the design; spline basis functions do not
#' have mean zero, so their time means enter as well. `pLevel` is its test,
#' as for `pDiff` (a Wald F-test), and `qLevel` its Storey q-value, the
#' same for both methods.
#' `levelDiff` is `NA` where the curve of a group is not estimable. With
#' `trend = TRUE` the drifts are left out (they are zero at the mean sampling
#' time). Of the categories, only the call of a feature without counts in a
#' group (below) uses `qLevel`.
#'
#' With several periods in the basis (e.g. `timeBasis("fourier", K = c(2,
#' 1), period = c(24, 12.42))`) the tests, categories, `l2`, the bands and
#' `hoursDiff` are of the whole curve. The curve repeats with no single
#' period, so `ampA`/`ampB`, `peakA`/`peakB`, `hoursDiff`,
#' `metadata(res)$timeDiff` and [plotCurves()] are over the observed time
#' range, and there is no `shift`. Each period's component gets its own
#' columns, suffixed with the period (e.g. `ampA_12.42`): the summaries
#' above on its own cycle (`ampA`, `ampB`, `peakA`, `peakB`, `l2`, `shift`,
#' `l2Registered`), and tests of its coefficients alone: time variation in
#' each group (`pA`, `pB`) and a difference (`pDiff`, with Storey q-values
#' `qDiff`). The squared `l2` is the sum of those of the components.
#' [curveUncertainty()] gives intervals for the component columns too.
#'
#' Sample columns of the assay that are identical give a warning (class
#' `jeraIdenticalSamples`) that names them. A copy of a sample is not a
#' replicate, and a time series is not made longer by copies of itself
#' (Hughes et al. 2017): the copies add no information, while every test
#' takes the samples as measured on their own. Whole columns of the
#' assay as given are compared, the features that the filter drops
#' included, and the fit is that of the data as given. The warning comes
#' before the fit, after the checks of the input, of the filter and of
#' `ruv`. A sample without a name is named by its column number, and a
#' name that another sample has is followed by the number. No warning is
#' given where identical columns are what chance gives: when the number
#' of pairs of samples expected to agree in every feature is 1 or more.
#' That number is the number of pairs of samples times the product over
#' the features of the chance that two samples have the same value of
#' the feature, taken from how often each of its values occurs in the
#' assay as it is. The product takes the features as independent;
#' features that go together make equal columns more likely than it
#' says, and the warning is then given sooner. The number is far below 1
#' for sequencing data, and can be above 1 for a few features with
#' values that repeat (some traits recorded at many times), where two
#' samples can be equal without one being a copy. The copies count among
#' the values: with a single feature the number is the number of equal
#' pairs that are there, so an assay of one feature never gives the
#' warning, and neither does one of two or three features when most
#' samples are copies of one.
#'
#' @param se A `SummarizedExperiment` with counts, or for
#'     `engine = "limma"` log-scale expression (e.g. log2 relative qPCR
#'     expression, microarray intensities, log CPM), `NA` where missing or
#'     not detected. Technical replicates (several libraries of one
#'     biological sample) are summed before the call:
#'     `t(rowsum(t(assay(se)), se$sample))` gives the counts per sample.
#' @param time,group,batch Names of `colData` columns: numeric sampling
#'     time, a grouping of two or more levels, and
#'     optional nuisance covariates. `batch` may name several columns:
#'     a factor enters as a batch effect and may be nested in the groups,
#'     e.g. individuals sampled at every time (as fixed effects); a
#'     numeric column (e.g. genetic principal components) enters centred,
#'     so the curves are those of a sample at its mean. A typical
#'     batch is a factor of the handling that the groups and times share,
#'     such as an extraction or library preparation batch (sequencing
#'     lanes of one library are summed instead). Batch columns that the
#'     groups or the curves already span cannot be estimated and are
#'     dropped, with a
#'     message that names what they are confounded with, and a warning
#'     when a whole variable goes (`metadata()$batchDropped`). A batch
#'     that is partly confounded with the groups stays in the model but
#'     costs precision: `metadata()$batchInflation` holds the factor by
#'     which the batch term multiplies the variance of the difference
#'     between the groups (the pair of the contrast), with a message
#'     from 2.
#'     Without `individual`, every column is taken to come from a
#'     different individual (a cross-sectional design).
#' @param individual Optional `colData` column identifying the individual
#'     (tree, plant) each column comes from, for individuals sampled
#'     repeatedly: each gets a random curve (see Details), so that the
#'     columns of one individual are not counted as independent replicates.
#'     Individuals must be nested in the groups (a unit that cannot be told
#'     apart, such as two trees swapped between dates, is one level), there
#'     must be at least three, and `batch` must not be the same factor.
#'     Without repeated individuals the fit is unchanged.
#'     An individual not sampled over part of the time course (a gap
#'     between its sampling times more than twice that of the median
#'     individual, or more than half the course) is warned about. It adds
#'     to `tau2` only in the directions its samples determine and not to
#'     the shape `Sigma0`: extrapolating its curve over the gap kept false
#'     calls in the hundreds in null splits of unevenly sampled trees
#'     (Douglas-fir annual, median 527 per split with `"test"`; 5.5 with
#'     the projection). The between-individual variance has a factor
#'     per group (see Details) and needs two individuals with their own
#'     curve (sampled over the whole course at enough distinct times for
#'     the basis) in a group. A group with fewer than two individuals
#'     takes the variance of the other groups (factor 1): the tests then
#'     rely on its individuals varying as those of the other groups do
#'     and are anti-conservative where they vary more. A group with
#'     fewer than two individuals with their own curve, and others
#'     sampled over part of the course, has a factor that rests on the
#'     times at which these are sampled (both warned, for curves per
#'     individual).
#' @param basis A [timeBasis()].
#' @param method `"mash"` (default) or `"test"`.
#' @param engine `"edgeR"` (quasi-likelihood fit) or `"DESeq2"` for
#'     counts, both with Wald F-tests; `"limma"` for log-scale data:
#'     least squares on each feature's observed samples with empirical
#'     Bayes variances (`limma::eBayes()`) and F-tests. A group in which a
#'     feature has no observations (e.g. not detected by qPCR in any of its
#'     samples) counts as not expressed, so a rhythm in the other group is
#'     `loss` or `gain`. `filter` only drops features without
#'     observations. A message says so when the assay looks like counts
#'     (whole numbers, none negative, over a range of more than 50): on
#'     counts the standard errors are not in log2 units and many curves
#'     are judged not estimable. With a few features (e.g. a qPCR panel) use
#'     `"test"`: `"mash"` learns its prior from many features, and
#'     stops with fewer than three. A single feature (one reporter, one
#'     qPCR target) is fitted with `"limma"` and `"test"` only. Counts
#'     are normalised across the features that are fitted (`"edgeR"`:
#'     the library size, the sum of a sample's counts over them, with a
#'     TMM factor; `"DESeq2"`: the median of the ratios to each
#'     feature's geometric mean), and with one feature the normalised
#'     counts are constant. So `"edgeR"` needs more than one feature and
#'     `"DESeq2"` at least three (its dispersion trend is fitted across
#'     features), and the curves of a handful of features are relative
#'     to those few, not to the library they were counted in.
#'     `"DESeq2"` needs the DESeq2 package (in Suggests). Its
#'     dispersions are estimated once under the full design, and its
#'     tests, intervals and bands take the residual degrees of freedom
#'     of the design (samples minus coefficients, as
#'     `DESeq2::nbinomWaldTest(useT = TRUE)`; with random curves of
#'     `individual` those of that fit, as for edgeR). A group without
#'     any read of a feature has no curve there, as with edgeR: DESeq2
#'     keeps its fitted means off zero, and the covariance is taken at
#'     means next to zero for such a group. `groupVariance` is ignored.
#' @param assay Assay name or index.
#' @param rhythmFDR,compareFDR FDR levels for detecting time variation
#'     and differences between curves. For `"test"` they apply to Storey
#'     q-values among all (kept) features (Storey and Tibshirani 2003, via
#'     the qvalue package; \eqn{\pi_0} is stored in `metadata(res)$pi0`,
#'     and where it cannot be estimated \eqn{\pi_0 = 1} is used, which
#'     equals Benjamini-Hochberg); for `"mash"` to Bayesian FDRs.
#' @param individualEffect With `individual`: `"curve"` (default), a
#'     random curve per individual as above, or `"level"`, a random level
#'     only: each individual's offset from the fitted group curves, with
#'     its variance estimated and moderated across features as for the
#'     curves. A level needs no coverage of the time course, so it suits
#'     individuals sampled at a few times each (plants harvested at some
#'     dates of a season, chamber lines), where a curve per individual is
#'     not estimable; it assumes the individuals share the group's curve
#'     shape. The variance of the level has a factor per group as that
#'     of the curves (`metadata(res)$random$groupFactors`), and
#'     `sdIndividual` is then the standard deviation of the level,
#'     and `outlierIndividuals` and [switchIndividuals()] are not
#'     available.
#' @param ampCutoff Minimum amplitude (log2, half the peak-to-trough
#'     range as `ampA`/`ampB`) for a feature to count as time-varying. The
#'     default 0.25 equals compareRhythms' `amp_cutoff = 0.5`, which is a
#'     peak-to-trough range.
#' @param ngrid Number of grid points for curve summaries: per cycle for
#'     periodic bases, over the time range for `"bspline"`, and per cycle
#'     of the shortest period over the time range for several periods.
#' @param ruv Removal of unwanted variation from replicate sets (RUVs,
#'     Risso et al. 2014): `FALSE` (default), `"auto"` or a number of
#'     factors. Off by default: on real data the factors can line up with
#'     the design (R^2 up to 0.6 in a wheat time course where each time
#'     point is a separate batch of plants), and RUV cannot tell such a
#'     batch from biology; a factor that lines up with the design more
#'     than chance (F-test, p < 0.01) is warned about. Replicates in the
#'     same time x group (x batch) cell differ
#'     only by noise, so the leading factors of their differences are
#'     deviations that a few samples share across many features (RNA
#'     quality, harvest time); left in, they look like small effects in
#'     many features and make the calls anti-conservative. Their sample
#'     scores, as in RUVs every sample's profile projected on the factor
#'     loadings, enter the design as covariates. The projection includes
#'     the factor's shift of the cell means (a harvest that differs
#'     between the groups at one time), which otherwise reads as a
#'     difference in the curves. `"auto"` is used with `method = "mash"` only:
#'     with the hypothesis test, factors estimated from the same data made
#'     the calls anti-conservative (false discovery proportion 0.08-0.13 at
#'     0.05 in spike-ins), while mash stayed calibrated; give a number to
#'     use RUV with `"test"`. `"auto"` keeps the factors whose within-cell
#'     eigenvalue exceeds the 95% quantile after permuting each feature's
#'     residuals within cells (parallel analysis), at most 5 and leaving
#'     residual degrees of freedom. Needs cells with two or more
#'     replicates; without them nothing is removed. Not used with repeated
#'     individuals (`individual`): the replicates of a cell are then the
#'     individuals, which the random effects already model, so `"auto"`
#'     keeps no factor and a number is an error. The number of factors,
#'     the scores and the reason for none are in `metadata(res)$ruv`.
#'     The permutations and the cluster check draw random numbers: call
#'     [set.seed()] first for a reproducible number of factors.
#'     A diagnostic is stored there and warned about: `clusters`, the
#'     number of discrete sample groups in each factor's scores by the
#'     gap statistic (Tibshirani et al. 2001; more than one
#'     points to a hidden technical batch, such as library preparation or
#'     sequencing lane, best given as `batch` if known).
#'     Libraries whose residual profiles stand out from the others are
#'     reported in `metadata(res)$outliers` and warned about, by two
#'     scores of each library's residuals (corrected for leverage) with
#'     per-feature variances: a Mahalanobis distance, as the median
#'     squared standardised residual relative to the median library
#'     (`distance`, 1 for a typical library), and the share of features
#'     whose residual lies beyond 3 SD (`tail`, about 0.003 for normal
#'     residuals), which a library odd in a minority of features raises
#'     while its median hardly moves. Each is compared across libraries
#'     by a robust z-score on the log scale (`z` and `p`, `zTail` and
#'     `pTail`); a library is `flagged` when, for either score, it is at
#'     least 2 times the median library and p < 0.05 / samples.
#'     RUV removes deviations several libraries share; this flags single
#'     ones (degraded RNA, a failed library).
#'     With `individual` and a curve per individual, the residuals of a
#'     library are taken around the least-squares curve of its own
#'     individual when that individual has two or more residual degrees of
#'     freedom (its samples less the rank of its own design, and less what
#'     a batch or trend column takes from it), and these
#'     libraries are compared among themselves (`judged` is
#'     `"individual"`). Around the group curve, a deviation of a whole
#'     individual that the features share stays in the residuals of its
#'     libraries: in simulations without an odd library, 0.20 to 0.65 of
#'     the fits then flagged libraries, mostly of one individual, and none
#'     with the own curves. An individual that deviates is the matter of
#'     `metadata(res)$outlierIndividuals`. Every other library is judged
#'     around the curve of its group and compared among all libraries
#'     (`judged` is `"group"`): without `individual`, with a random level,
#'     for individuals with too few samples (with 6 times and `K = 2`
#'     every individual has one residual degree of freedom, and no
#'     library can be scored around an own curve), and when fewer than 10
#'     libraries can be. There a run of flagged libraries of one
#'     individual, often at consecutive times, points to an individual
#'     that deviates as a whole rather than to bad libraries. `judged`
#'     is `NA` for a library that cannot be judged (a leverage of 0.95 or
#'     more), `individual` is the individual of the library, and
#'     `leverage` is that of the fit its residual comes from. The score
#'     around the own curve has two costs. An odd library pulls the curve
#'     of its individual, so that one or two other libraries of the same
#'     individual are flagged with it (in simulations 0.6 to 1.2 others
#'     when the library was odd in 5% of the features, and 2 when in
#'     30%). And a library of Douglas-fir needles that the score around
#'     the group curve flagged in 68 of 75 fits (three engines) is
#'     flagged with limma only; whether that library is odd is not known.
#'     The score
#'     is not the usual residual of a mixed model, which is taken around
#'     the fixed curve plus the shrunken deviation of the individual:
#'     that one flagged a library in up to 0.25 of the simulated fits
#'     without an odd library. When more than half of the flagged
#'     libraries, and at least two, are of one individual, a warning
#'     names the individual and says which of the two it points to: an
#'     odd library that pulls the own curve, or an individual that
#'     deviates as a whole (not when more than a fifth of all libraries
#'     are flagged: that warning speaks of a shared factor).
#'     With `method = "mash"` the table also says what a flagged library
#'     does to the calls. A library that is odd in some features bends
#'     the curve of its group at its time in these features; the
#'     mixtures that decide whether curves differ learn from them that
#'     differences are common (a lower null weight), and that adds calls
#'     among all features, which were false calls in simulation. For
#'     each flagged library the weights of these mixtures are fitted
#'     once more without the features in which the library lies beyond
#'     3 SD (these features keep their place and are judged with the
#'     weights of the others; the counts are not fitted again): `odd`
#'     is the number of these features, `calls` the number of features
#'     called different (`gain`, `loss` or `change`) with these weights,
#'     `callsLost` the calls of the fit that are no calls with them, and
#'     `nullContrast`, `nullRhythmic` and `nullArrhythmic` the null
#'     weights of the three mixtures, to be read against those of the
#'     fit in `metadata(res)$mash$piDecide` (`NA` for a mixture that
#'     the fit does not have, `NULL` there, and for one of which no
#'     feature is left to learn the weights from). Flagged libraries
#'     of one group and time are taken together and have the same values
#'     (where a design leaves few degrees of freedom per time, the two
#'     libraries of a group and time have nearly opposite residuals and
#'     both can be flagged). The columns are `NA` for a library that is
#'     not flagged, and for all when more than a fifth of the libraries
#'     are flagged (a shared factor, not single libraries). `calls` and
#'     `callsLost` count the features that the mixtures decide, not
#'     those without an estimable curve in a group. This is a report:
#'     the calls of the fit stay as they are, and a library that is odd
#'     without being flagged gets none.
#'     A fit without a flagged library takes no longer; each flagged
#'     group and time adds one pass of these mixtures, about a quarter
#'     of the time of the fit in simulated data of 2,000 and of 10,000
#'     features.
#' @param trend If `TRUE`, a linear drift of each group over the time
#'     course enters the model as a nuisance and is left out of the curves,
#'     their tests and summaries. Use it when the samples span only one or
#'     two cycles in free-running conditions (constant light or darkness)
#'     or another drifting background, where a drift adds to the residual
#'     variance and can be read in part as a rhythm. It can change the
#'     calls a lot: in barley under constant light (1.5 cycles) it roughly
#'     doubled the genes found time-varying, by removing a drift that all
#'     genotypes share. Not for a full cycle of an entrained rhythm, whose
#'     own shape a trend would absorb in part; over few cycles the drift
#'     and the rhythm are separated only by the model, so compare both
#'     fits. [plotCurves()] then shows the data without the drift.
#' @param band Simultaneous band of the change curve for `hoursDiff` with
#'     `method = "test"` and for [plotCurves()]: `"scheffe"` (default,
#'     coherent with the Wald test) or `"maxt"` (narrower; see Details).
#'     Both use the degrees of freedom of the Wald tests.
#' @param groupVariance If `TRUE` (default), one negative binomial
#'     dispersion (edgeR) or variance factor (limma) per group, shared by
#'     all features, instead of one pooled over the groups (see Details);
#'     ignored by `engine = "DESeq2"`.
#' @param contrast Two levels of `group`, the reference (A) first, whose
#'     curves are compared and classified; by default the first two
#'     levels. The group factor is relevelled to put them first.
#' @param BPPARAM A [BiocParallel::BiocParallelParam]; its number of
#'     workers is the number of threads for the compiled computations
#'     (likelihoods, posteriors, covariances), which run in parallel over
#'     features where OpenMP is available. Results do not depend on it
#'     beyond rounding.
#' @param filter If `TRUE`, fit only features with enough counts to be
#'     analysed, by `edgeR::filterByExpr()` with the model design and
#'     with counts in at least half the samples of every group (or in none
#'     of a group's samples: not expressed there). Sparser groups give
#'     near-separated coefficients, whose tests were anti-conservative
#'     in null splits of real data. The others keep their rows with `NA`
#'     results (as in DESeq2's independent filtering), and q-values are
#'     computed among the kept
#'     features. Such a feature has `NA` in every column, and `NA`
#'     means "not tested", not "no difference": the filter sets aside
#'     a feature that a group expresses in fewer than half its samples,
#'     such as a gene that is off in one group but for a few reads in a
#'     few samples, and that can be one of the clearest differences in
#'     the data. A group without any read counts as not expressed,
#'     with `gain` or `loss` for a rhythm in the other. A group with
#'     reads in some, but fewer than half, of its
#'     samples, where the other has reads in at least half of its own
#'     and `filterByExpr()` keeps the feature, counts as not expressed
#'     (silent) too where its absence is replicated: with
#'     `engine = "edgeR"`, two groups, no repeated individuals,
#'     `filter = TRUE` and at least three samples of each group at every
#'     time of day (time modulo the period; the sampled times without
#'     one). It is silent when the highest of its medians over the times
#'     of day (counts per million) is at most 1/32 of that of the other
#'     group and the level is lower in it: the quasi-likelihood F test of
#'     the group with one common curve (edgeR, on the real counts) at
#'     q < 0.05, Benjamini-Hochberg over the silent features. Such a
#'     feature is fitted with the reads of that group taken as none, so it
#'     is `gain` or `loss` where the other group is rhythmic, and the
#'     column `silentGroup` names the group. These calls are made by rule
#'     and carry no error rate of their own: the test of the level is a
#'     condition, not a reported q-value, since the features were selected
#'     for the difference it tests, and for the same reason any size of
#'     their difference read from the data is overestimated. They join
#'     the fit after the other features, with their normalisation, NB
#'     dispersion and RUV factors, and their q-values are read off the
#'     families of the other features without joining them (as is the
#'     mash prior), so the results of the other features are as without
#'     them. The share of rhythmic features (`metadata()$prevalence`) and
#'     the selection of the bands (`bandSelect`) count the other features
#'     only, and the coverage of the bands does not extend to these
#'     calls. A feature stays `NA` where the ratio is above 1/32 (a deep
#'     trough with expression at some time of day) or the level test does
#'     not hold, and every such feature where the rule does not apply
#'     (fewer than three samples of a group at a time of day,
#'     `engine = "DESeq2"`, repeated individuals, more than two groups, a
#'     filter of the caller's); there one message gives their number and
#'     the reason.
#'     `metadata()$silentGroup` holds the rule (`cutoff`, `minSamples`,
#'     `applied`, `why` not) and the `candidates` (`feature`, the sparse
#'     `group`, its `ratio`, whether it was `added`), so that the ratio
#'     can be read against another cutoff (the test of the level, adjusted
#'     over the features silent at the cutoff, would change with it). A
#'     feature added so whose other group has no estimable curve either is
#'     `NA`. Their log CPM in `metadata()` are of the reads as observed. If
#'     `FALSE`,
#'     features with zero counts in all samples are
#'     an error; sparse features are then fitted and their tests can be
#'     anti-conservative. A logical vector with one value per feature
#'     fits the features chosen by the caller (those with no counts are
#'     still dropped), e.g.
#'     `filter = edgeR::filterByExpr(assay(se), group = se$group)` for
#'     the looser edgeR rule alone.
#'
#' @return A `DataFrame` with one row per feature: `category`, test
#'     p-values (`pRhythm`, `pA`, `pB`, `pDiff`, `pLevel`; Storey q-values
#'     `qRhythm`, `qDiff`, `qLevel`), the difference in mean level
#'     `levelDiff`, the difference in noise `noiseDiff` with its interval
#'     (`noiseDiffLower`, `noiseDiffUpper`; with the statement for all
#'     features in `metadata()$noise`), the curve summaries and
#'     `silentGroup` (the group that
#'     is silent in a feature added by the rule of `filter`, `NA`
#'     otherwise). The row names are those of `se`; the result of an
#'     input without row names has its row numbers, `"1"`, `"2"`, ...,
#'     and `metadata()$rowNumbers` is then `TRUE` (two such fits are not
#'     matched by [compareResponses()], as row numbers are not names of
#'     features). Keep the result whole:
#'     `metadata()` holds the fit of every feature in the order of the
#'     rows, and the table and the fit are not kept together when the
#'     rows are sorted, subsetted or renamed. The functions that take the
#'     result ([curveValues()], [plotCurves()], [curveShift()],
#'     [curveTimes()], [curveUncertainty()], [functionalPCA()],
#'     [clusterCurves()], [rotationSets()], [switchIndividuals()],
#'     [compareResponses()]) stop on such a table. Where they select
#'     features, they have an argument for it (`features` or
#'     `sets`); a sorted or filtered copy is for reading. The check
#'     compares row names, so it does not see rows of the same name that
#'     change places: give the features unique names. `metadata()` holds
#'     the fit, including, with
#'     `method = "mash"`, the weights of the mixtures (`mash`: `pi`,
#'     the weights of the five categories in the joint mixture of the
#'     curves, and `piDecide`, a list of the weights of the three
#'     mixtures on the change of the curve that decide whether the
#'     curves of the pair differ, each a vector with the weight of no
#'     change first (`null`) and then the classes of change, summed over
#'     their scales: `contrast`, the mixture of all features, which
#'     gives the posterior change curve and its sign rates, and
#'     `rhythmic` and `arrhythmic`, the mixtures of the features with
#'     and without a rhythm shared by the groups, which give the
#'     probability of no difference behind `qDiff`; a stratum of fewer
#'     than 50 features is decided by one mixture of all features, whose
#'     weights it then holds, and both are `NULL` for a basis that is
#'     not Fourier, where `contrast` decides. The classes are those of
#'     the joint mixture projected on the change (`class1`, a change of
#'     any shape, and further ones), a change in one harmonic
#'     (`harmonic1`, ...), and in the two strata a change of amplitude
#'     or of phase of the shared curve (`amplitude`, `phase`, and
#'     per harmonic `amplitude1`, `phase1`, ...); a class that equals
#'     an earlier one is left out, and with several periods the harmonics
#'     are those of each period and carry it in their names, as the
#'     columns of the basis do: `harmonic1_24`, `amplitude1_12.42`,
#'     `phase1_12.42`), the per-feature
#'     covariance of the log2 coefficients (`vcov`, features x p x p), used by
#'     [plotCurves()], [curveUncertainty()] and [functionalPCA()], the
#'     degrees of freedom per feature (`df`),
#'     and the design matrix (`design`), with the batch columns that
#'     were dropped as confounded (`batchDropped`: per variable the number
#'     of columns, how many were dropped and what spans them; `NULL` if
#'     none), the factor by which the batch term multiplies the variance
#'     of the difference between the groups in `level` and in the `curve`
#'     (`batchInflation`: a generalised variance inflation factor of the
#'     design after Fox and Monette 1992, 1 for a batch that is balanced
#'     over groups and times; `NULL` without batch columns), whether
#'     the reference (first) level of every factor batch variable of the
#'     model has data for the feature (`batchReference`, a logical value
#'     per feature: a value that is not `NA` with `engine = "limma"`, at
#'     least one read with the count engines; `NA` for a feature set
#'     aside by the filter and `NULL` without a factor batch variable;
#'     where it is `FALSE` the level of the curves is not identified for
#'     the reference batch, and [curveValues()] and [plotCurves()] give
#'     no curve), and the
#'     residual degrees of freedom of the design (`dfResidual`: `model`,
#'     the samples minus the coefficients, and per group those from
#'     replicates alone, the samples minus their distinct times (with
#'     `trend`, combinations of time and trend), where times
#'     a period apart are the same time for a periodic basis without
#'     `trend`; Churchill 2002). The batch columns are not counted
#'     there: the model's degrees of freedom pay for them, one per
#'     column, so a covariate with a value per sample costs one degree
#'     of freedom and not every replicate. The group counts are the
#'     replicates before the batch: a batch can take some of them, as a
#'     level of its own for each extra sample of a time takes them all,
#'     and the model's count is the one that says what is left. A group without
#'     replicates gives
#'     a message, since its residual variation is lack of fit as much as
#'     biological variation, and fewer than 5 for the model a warning;
#'     neither with repeated individuals. For a periodic basis with one
#'     period, `largestGap` has a row per group with the largest gap in
#'     its sampling (a flagged group a row for each of its longest gaps,
#'     below) around the cycle (the distinct times of the group
#'     modulo the period, pooled over individuals and cycles): the gap
#'     runs from `start` forward to `end`, across the end of the period
#'     when `end` is the smaller, with its `length` and the `median` gap
#'     of the group. A group is `flagged`, with one warning for all
#'     groups, when its gap is at least 1.9 times its median gap and more
#'     than 1/8 of the period: the periodic basis joins the curve across
#'     the gap as if the cycle repeated (see
#'     [timeBasis()]), so a peak or trough inside it rests
#'     on that assumption and not on samples (`peakInGapA` and
#'     `peakInGapB` of [curveUncertainty()] and
#'     [curveTimes()]). One missing time of four or more
#'     evenly spaced times leaves a gap of twice the median and
#'     is flagged when that gap is more than 1/8 of the period, also
#'     when the times are recorded as sampled (0, 4.1, 8, 12.05, 16 and
#'     19.9 h: the gap is 1.91 to 2.08 times the median, which is why
#'     the factor is 1.9 and not 2). The factor is a rule of thumb: times
#'     recorded with more jitter can stay below it, and two cycles
#'     sampled a few minutes apart at every time (0, 4, ..., 20 and 24.1,
#'     28.1, ..., 44.1 h) pool into gaps of 0.1 and 3.9 h around a median
#'     of 2 and are flagged; evenly
#'     spaced times are not. A design sampled at two rates is flagged
#'     as well when the short spacing makes up the median and the long
#'     one is at least 1.9 times as long and more than 1/8 of the period
#'     (every 2 h by day and every 4 h at night). The flag stays silent
#'     where the long gaps
#'     make up the median, with two times in a cycle (0 and 4 of 24 h)
#'     and with two clusters of times (0, 1, 12 and 13): read `length`
#'     against the period there. A flagged group has a row for each of
#'     its longest gaps, those of at least 0.95 (1.9 / 2) of its largest,
#'     each flagged and named in the warning (the largest passes both
#'     thresholds, the others are nearly as long), and a peak or trough in any
#'     of them is marked; a group that is not flagged has one row, its
#'     largest gap (of gaps of equal length the first). There is no such
#'     element
#'     for
#'     `"bspline"` bases and for several periods. With `individual`,
#'     `permutation` holds `splits`, the number of distinct ways to deal
#'     the individuals of the pair of the contrast into two groups of the
#'     same sizes (the real one included, as
#'     [permuteIndividuals()] counts them), and
#'     `minP`, 1 / `splits`: the smallest p-value that
#'     a permutation over individuals can give. With three individuals
#'     per group there are 10 splits, so no permutation p-value can be
#'     below 0.1, while the q-values of the features, which rest on the
#'     model, can be far smaller; a message says so when `minP` is above
#'     0.05. Also with `individual`: the individual
#'     per column (`individual`), `random` (the shared shape `Sigma0`, per
#'     feature `tau2`, `groupFactors`, the variance factor of each group
#'     that multiplies `tau2` for its individuals (named by group), the
#'     noise variance `s2`, the degrees of freedom of
#'     the two strata `nuS` and `nuTau`, those of the test of `levelDiff`
#'     `dfLevel` (Satterthwaite), the prior degrees of freedom `d0`,
#'     or `why` if nothing was estimated, and `coef`, features x
#'     individuals x (1 + K) coefficients of each individual's curve in
#'     L2-orthonormal coordinates, `cov`, their covariance up to the factor
#'     `s2` (features x individuals x (1 + K) x (1 + K)), `ok`, whether
#'     the curve is estimable (features x individuals), and `group`, the
#'     group of each individual) and `outlierIndividuals`; the column
#'     `sdIndividual` is added to the table. With more than two groups the
#'     columns `qDiffAny` (and `pDiffAny` for `"test"`) and, for
#'     `"mash"`, `pattern` are added; `metadata()` also holds `contrast` and
#'     `gcols`, the design columns of every group's level and curve.
#'
#' @references Ramsay JO, Silverman BW (2005). Functional Data Analysis,
#'     2nd ed. Springer.
#'
#'     Crainiceanu CM, Goldsmith J, Leroux A, Cui E (2024). Functional
#'     Data Analysis with R. CRC Press. doi:10.1201/9781003278726
#'
#'     Scheipl F, Gertheiss J, Greven S (2016). Generalized functional
#'     additive mixed models. Electron J Stat 10:1455-1492.
#'     doi:10.1214/16-EJS1145
#'
#'     Cui E, Leroux A, Smirnova E, Crainiceanu CM (2022). Fast univariate
#'     inference for longitudinal functional models. J Comput Graph Stat
#'     31:219-230. doi:10.1080/10618600.2021.1950006
#'
#'     Sun J, Loader CR (1994). Simultaneous confidence bands for linear
#'     regression and smoothing. Ann Stat 22:1328-1345.
#'     doi:10.1214/aos/1176325631
#'
#'     Liebl D, Reimherr M (2023). Fast and fair simultaneous confidence
#'     bands for functional parameters. J R Stat Soc B 85:842-868.
#'     doi:10.1093/jrsssb/qkad026
#'
#'     Morris JS, Brown PJ, Herrick RC, Baggerly KA, Coombes KR (2008).
#'     Bayesian analysis of mass spectrometry proteomic data using
#'     wavelet-based functional mixed models. Biometrics 64:479-489.
#'     doi:10.1111/j.1541-0420.2007.00895.x
#'
#'     Newton MA, Noueiry A, Sarkar D, Ahlquist P (2004). Detecting
#'     differential gene expression with a semiparametric hierarchical
#'     mixture method. Biostatistics 5:155-176.
#'     doi:10.1093/biostatistics/5.2.155
#'
#'     Churchill GA (2002). Fundamentals of experimental design for cDNA
#'     microarrays. Nat Genet 32:490-495. doi:10.1038/ng1031
#'
#'     Hughes ME, Abruzzi KC, Allada R, et al. (2017). Guidelines for
#'     genome-scale analysis of biological rhythms. J Biol Rhythms
#'     32:380-393. doi:10.1177/0748730417728663
#'
#'     Fox J, Monette G (1992). Generalized collinearity diagnostics. J Am
#'     Stat Assoc 87:178-183. doi:10.1080/01621459.1992.10475190
#'
#'     Ananthasubramaniam B (2026). Different, same, or arrhythmic: an
#'     empirically informed benchmark of differential rhythmicity
#'     methods. bioRxiv. doi:10.64898/2026.10.21.760649
#'
#'     Benjamini Y, Yekutieli D (2005). False discovery rate-adjusted
#'     multiple confidence intervals for selected parameters. J Am Stat
#'     Assoc 100:71-81. doi:10.1198/016214504000001907
#'
#'     Dawid AP (1994). Selection paradoxes of Bayesian inference. In
#'     Multivariate Analysis and Its Applications, IMS Lecture Notes
#'     Monograph Series 24:211-220.
#'     doi:10.1214/lnms/1215463797
#'
#'     Yekutieli D (2012). Adjusted Bayesian inference for selected
#'     parameters. J R Stat Soc B 74:515-541.
#'     doi:10.1111/j.1467-9868.2011.01016.x
#'
#'     Weger BD, Gobet C, David FPA, Atger F, Martin E, Phillips
#'     NE, Charpagne A, Weger M, Naef F, Gachon F (2021). Systematic analysis
#'     of differential rhythmic liver gene expression mediated by the
#'     circadian clock and feeding rhythms. PNAS 118:e2015803118.
#'
#'     Stephens M (2017). False discovery rates: a new deal.
#'     Biostatistics 18:275-294.
#'
#'     Breslow NE, Clayton DG (1993). Approximate inference in generalized
#'     linear mixed models. J Am Stat Assoc 88:9-25.
#'
#'     Jackson D, White IR, Thompson SG (2010). Extending DerSimonian and
#'     Laird's methodology to perform multivariate random effects
#'     meta-analyses. Stat Med 29:1282-1297.
#'
#'     Searle SR, Casella G, McCulloch CE (1992). Variance Components.
#'     Wiley, New York.
#'
#'     Yao F, Müller HG, Wang JL (2005). Functional data analysis for
#'     sparse longitudinal data. J Am Stat Assoc 100:577-590.
#'
#'     Bose RC, Roy SN (1938). The distribution of studentized
#'     D²-statistics. Sankhyā 4:19-38.
#'
#'     Hotelling H (1931). The generalization of Student's ratio. Ann Math
#'     Stat 2:360-378. doi:10.1214/aoms/1177732979
#'
#'     Smyth GK (2004). Linear models and empirical Bayes methods for
#'     assessing differential expression in microarray experiments. Stat
#'     Appl Genet Mol Biol 3:Article 3.
#'
#'     Phipson B, Lee S, Majewski IJ, Alexander WS, Smyth GK (2016). Robust
#'     hyperparameter estimation protects against hypervariable genes and
#'     improves power to detect differential expression. Ann Appl Stat
#'     10:946-963.
#'
#'     Satterthwaite FE (1946). An approximate distribution of estimates of
#'     variance components. Biometrics Bulletin 2:110-114.
#'
#'     Dai W, Genton MG (2018). Multivariate functional data visualization
#'     and outlier detection. J Comput Graph Stat 27:923-934.
#'
#'     Dette H, Moellenhoff K, Volgushev S, Bretz F (2018).
#'     Equivalence of regression curves. JASA 113:711-729.
#'
#'     Ruben H (1962). Probability content of regions under spherical
#'     normal distributions, IV: the distribution of homogeneous and
#'     non-homogeneous quadratic functions of normal variables. Ann Math
#'     Stat 33:542-570. doi:10.1214/aoms/1177704580
#'
#'     Ruben H (1974). Non-central chi-square and gamma revisited. Commun
#'     Stat 3:607-633. doi:10.1080/03610927408827163
#'
#'     Farebrother RW (1984). Algorithm AS 204: the distribution of a
#'     positive linear combination of chi-squared random variables. Appl
#'     Stat 33:332-339. doi:10.2307/2347721
#'
#'     Imhof JP (1961). Computing the distribution of quadratic forms in
#'     normal variables. Biometrika 48:419-426.
#'     doi:10.1093/biomet/48.3-4.419
#'
#'     Bourgon R, Gentleman R, Huber W (2010). Independent
#'     filtering increases detection power for high-throughput
#'     experiments. PNAS 107:9546-9551.
#'
#'     Urbut SM, Wang G, Carbonetto P, Stephens M (2019). Flexible
#'     statistical methods for estimating and testing effects in genomic
#'     studies with multiple conditions. Nat Genet 51:187-195.
#'
#'     Yang Y, Carbonetto P, Gerard D, Stephens M (2024). Improved methods
#'     for empirical Bayes multivariate multiple testing and effect size
#'     estimation. arXiv:2406.08784. doi:10.48550/arXiv.2406.08784
#'
#'     Zhang Z, Carbonetto P, Stephens M (2026). Empirical Bayes shrinkage
#'     of functional effects, with application to analysis of dynamic
#'     eQTLs. arXiv:2602.03077. doi:10.48550/arXiv.2602.03077
#'
#'     Ignatiadis N, Klaus B, Zaugg JB, Huber W (2016). Data-driven
#'     hypothesis weighting increases detection power in genome-scale
#'     multiple testing. Nat Methods 13:577-580.
#'
#'     Patterson HD, Thompson R (1971). Recovery of inter-block information
#'     when block sizes are unequal. Biometrika 58:545-554.
#'
#'     Risso D, Ngai J, Speed TP, Dudoit S (2014). Normalization of
#'     RNA-seq data using factor analysis of control genes or samples.
#'     Nat Biotechnol 32:896-902.
#'
#'     Tibshirani R, Walther G, Hastie T (2001). Estimating the number of
#'     clusters in a data set via the gap statistic. J R Stat Soc B
#'     63:411-423.
#'
#'     Buja A, Eyuboglu N (1992). Remarks on parallel analysis.
#'     Multivariate Behav Res 27:509-540.
#'
#'     Giordano A, Conesa A, Balzano-Nogueira L (2026). TensorPLS: an R
#'     package for exploring molecular and temporal patterns in
#'     longitudinal omics data using PLS-DA. bioRxiv.
#'     doi:10.64898/2026.11.03.763745
#'
#'     Storey JD (2002). A direct approach to false discovery rates. J R
#'     Stat Soc B 64:479-498. doi:10.1111/1467-9868.00346
#'
#'     Storey JD, Tibshirani R (2003). Statistical significance
#'     for genomewide studies. PNAS 100:9440-9445.
#'
#'     Pelikan A, Herzel H, Kramer A, Ananthasubramaniam B (2022).
#'     Venn diagram analysis overestimates the extent of circadian rhythm
#'     reprogramming. FEBS J 289:6605-6621. doi:10.1111/febs.16095
#'
#'     Liu R, Holik AZ, Su S, Jansz N, Chen K, Leong HS, Blewitt ME,
#'     Asselin-Labat ML, Smyth GK, Ritchie ME (2015). Why weight? Modelling
#'     sample and observational level variability improves power in RNA-seq
#'     analyses. Nucleic Acids Res 43:e97. doi:10.1093/nar/gkv412
#'
#'     You Y, Dong X, Wee YK, Maxwell MJ, Alhamdoosh M, Smyth GK, Hickey PF,
#'     Ritchie ME, Law CW (2023). Modeling group heteroscedasticity in
#'     single-cell RNA-seq pseudo-bulk data. Genome Biol 24:107.
#'     doi:10.1186/s13059-023-02949-2
#'
#'     Hinkley DV (1977). Jackknifing in unbalanced situations.
#'     Technometrics 19:285-292. doi:10.1080/00401706.1977.10489550
#'
#'     Robinson MD, Smyth GK (2008). Small-sample estimation of negative
#'     binomial dispersion, with applications to SAGE data. Biostatistics
#'     9:321-332. doi:10.1093/biostatistics/kxm030
#'
#'     Thaben PF, Westermark PO (2016). Differential rhythmicity: detecting
#'     altered rhythmicity in biological data. Bioinformatics 32:2800-2808.
#'     doi:10.1093/bioinformatics/btw309
#'
#' @examples
#' set.seed(1)
#' se <- simulateCurves(200)
#' res <- compareCurves(se)
#' table(truth = SummarizedExperiment::rowData(se)$truth, res$category)
#' ## the difference in mean level, B minus A, and its test
#' head(res[, c("levelDiff", "pLevel", "qLevel")])
#' ## the difference in noise between the groups: all features together
#' ## and by abundance, then feature by feature
#' S4Vectors::metadata(res)$noise
#' head(res[, c("noiseDiff", "noiseDiffLower", "noiseDiffUpper")])
#'
#' @useDynLib jera, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @export
compareCurves <- function(
    se,
    time = "time",
    group = "group",
    batch = NULL,
    individual = NULL,
    basis = timeBasis(),
    method = c("mash", "test"),
    engine = c("edgeR", "DESeq2", "limma"),
    assay = 1L,
    rhythmFDR = 0.05,
    compareFDR = 0.05,
    ampCutoff = 0.25,
    ngrid = 96L,
    filter = TRUE,
    ruv = FALSE,
    trend = FALSE,
    contrast = NULL,
    band = c("scheffe", "maxt"),
    groupVariance = TRUE,
    individualEffect = c("curve", "level"),
    BPPARAM = BiocParallel::SerialParam()
) {
    method <- match.arg(method)
    individualEffect <- match.arg(individualEffect)
    engine <- match.arg(engine)
    if (engine == "DESeq2" && !requireNamespace("DESeq2", quietly = TRUE)) {
        stop("engine = \"DESeq2\" needs the DESeq2 package")
    }
    band <- match.arg(band)
    nthreads <- BiocParallel::bpnworkers(BPPARAM)
    d <- .ccData(se, time, group, batch, contrast, engine, assay)
    cd <- d$cd
    tt <- d$tt
    g <- d$g
    G <- nlevels(g)
    id <- .ccIndividual(cd, individual, g, batch)
    ## too few features as given (#198): before K = "auto" normalises
    .ccFewFeatures(nrow(d$y), engine, method)
    b <- .ccBasis(basis, d$y, tt, g, cd, batch, trend, engine)
    basis <- b$basis
    B <- .evalBasis(basis, tt)
    K <- ncol(B)
    rd <- .ccRandomDesign(id, g, tt, basis, B, individualEffect)
    X <- .ccDesign(B, g, cd, batch, trend, tt, basis)
    batchDropped <- attr(X, "batchDropped")
    attr(X, "batchDropped") <- NULL
    keep <- .ccFilter(d$y, X, g, filter, engine)
    ## too few features left by the filter, before the kept ones are
    ## normalised (#198)
    .ccFewFeatures(sum(keep), engine, method)
    y <- d$y[keep, , drop = FALSE]
    ## a batch that was dropped whole takes no part in the replicate sets
    whole <- batchDropped$batch[batchDropped$dropped == batchDropped$columns]
    W <- .ccRuv(
        y,
        X,
        tt,
        g,
        cd,
        setdiff(batch, whole),
        ruv,
        method,
        engine,
        rd$repeated
    )
    ## a copy of a sample is not a replicate (#118): whole columns of the
    ## assay, after the checks of the input, the filter and 'ruv'
    if (!is.null(copies <- .ccCopies(d$y))) {
        warning(copies)
    }
    info <- .designReport(X, ncol(W), K, g, rd$repeated)
    info$batchDropped <- batchDropped
    info$largestGap <- .largestGap(tt, g, basis)
    info$permutation <- .permutationFloor(id, g)
    X <- cbind(X, W)
    ## a group that is silent where the other expresses the feature (#173):
    ## such features join the fit as passengers of the kept ones
    sg <- .silentGroup(
        d$y,
        X,
        ncol(W),
        B,
        tt,
        g,
        keep,
        basis,
        engine,
        rd$repeated,
        filter
    )
    if (!is.null(sg$family)) {
        y <- sg$y
        keep <- sg$keep
    }
    info$batchReference <- .batchReference(
        y,
        cd,
        setdiff(batch, whole),
        engine
    )
    cn <- .ccContrasts(X, K, G, basis)
    iA <- cn$iA
    iB <- cn$iB
    f <- .ccFit(
        engine,
        y,
        X,
        g,
        groupVariance,
        id,
        rd$repeated,
        rd$D,
        rd$covered,
        individualEffect,
        cn$gcols,
        iA,
        iB,
        nthreads,
        sg$family
    )
    if (!is.null(sg$family)) {
        ## the passengers were fitted without the reads of their silent
        ## group; their log CPM are of the reads as observed
        f$fit$logNorm[!sg$family, ] <- sg$logNorm
        f$fitT$logNorm <- f$fit$logNorm
    }
    fit <- f$fit
    fitT <- f$fitT
    ## whether each group has an estimable curve, for everything below
    est <- .estimable(fit, cn$gcols$basis, basis, tt, g)
    ## whether each group has a read (limma: an observation) of a feature
    has <- vapply(
        levels(g),
        \(l) {
            yl <- y[, g == l, drop = FALSE]
            rowSums(if (engine == "limma") !is.na(yl) else yl > 0) > 0
        },
        logical(nrow(y))
    ) |>
        matrix(nrow = nrow(y))
    .estimableReport(
        est | !has,
        basis,
        tt,
        g,
        time,
        engine
    )
    cf <- list(
        A = .naRows(fit$coef, iA, !est[, 1L]),
        B = .naRows(fit$coef, iB, !est[, 2L])
    )
    eff <- if (is.null(fit$family)) {
        .curveEffects(basis, cf$A, cf$B, ngrid)
    } else {
        ## the features of the family on their own rows, as without the
        ## rule: a BLAS may round a row by the number of rows (OpenBLAS)
        fam <- fit$family
        e <- rbind(
            .curveEffects(
                basis,
                cf$A[fam, , drop = FALSE],
                cf$B[fam, , drop = FALSE],
                ngrid
            ),
            .curveEffects(
                basis,
                cf$A[!fam, , drop = FALSE],
                cf$B[!fam, , drop = FALSE],
                ngrid
            )
        )
        e <- e[order(c(which(fam), which(!fam))), , drop = FALSE]
        rownames(e) <- rownames(cf$A)
        e
    }
    ## evidence of absence of a group's rhythm, for gain and loss; none for
    ## a group whose curve is not estimable (no counts)
    qFlat <- Map(
        \(i, cf) {
            .flatP(fitT, basis, i, ampCutoff, nthreads) |>
                replace(is.na(cf[, 1]), NA_real_) |>
                .qvalue(fit$family)
        },
        list(A = iA, B = iB),
        cf
    )
    ## the Wald tests that both methods use, and the shares they imply
    p <- lapply(cn$L, fit$test)
    prevalence <- .prevalence(lapply(
        p[c("rhythm", "A", "B", "diff")],
        \(x) x[fit$family %||% TRUE]
    ))
    res <- if (method == "mash") {
        .ccMash(
            fit,
            p,
            basis,
            cn$gcols,
            g,
            eff,
            est,
            qFlat,
            ngrid,
            rhythmFDR,
            compareFDR,
            ampCutoff,
            nthreads
        )
    } else {
        .ccTest(
            fit,
            fitT,
            f$random,
            p,
            cn$L,
            cn$I,
            basis,
            cn$gcols,
            iA,
            iB,
            G,
            eff,
            qFlat,
            band,
            ngrid,
            rhythmFDR,
            compareFDR,
            ampCutoff,
            nthreads
        )
    }
    ## a group with reads but without an estimable curve: only a tested
    ## difference keeps its category (#157). After the calls, so that the
    ## bands and hoursDiff of the other features are as they were
    res$category <- .noCurve(
        res$category,
        is.na(eff$ampA) | is.na(eff$ampB),
        !has[, 1L] | !has[, 2L],
        res$qDiff < compareFDR &
            pmax(eff$ampA, eff$ampB, na.rm = TRUE) >= ampCutoff
    )
    ## a feature added by the rule of a silent group (#173) whose other
    ## group has no estimable curve either: nothing can be said
    if (!is.null(fit$family)) {
        res$category[!fit$family & is.na(eff$ampA) & is.na(eff$ampB)] <- NA
    }
    ## the difference in mean level (B minus A) and its test, the same for
    ## both methods; NA where the curve of a group is not estimable. Only
    ## the columns of the pair: a third group without observations (limma)
    ## has NA coefficients
    Lm <- cn$L$level
    nz <- Lm[, 1] != 0
    lv <- \(i) drop(fit$coef[i, nz, drop = FALSE] %*% Lm[nz, ])
    res$levelDiff <- lv(TRUE)
    if (!is.null(fit$family)) {
        ## the family on its own rows, as for the curve summaries
        res$levelDiff[fit$family] <- lv(fit$family)
        res$levelDiff[!fit$family] <- lv(!fit$family)
    }
    res$levelDiff <- replace(
        res$levelDiff,
        is.na(cf$A[, 1]) | is.na(cf$B[, 1]),
        NA_real_
    )
    res$pLevel <- p$level
    res$qLevel <- as.vector(.qvalue(res$pLevel, fit$family))
    ## the difference in noise between the groups of the pair (#56)
    nd <- .noiseDiff(fit$noise, nrow(res))
    res[names(nd)] <- nd
    ## random individuals: the Satterthwaite df of this contrast, for the
    ## interval of curveUncertainty()
    if (!is.null(fit$satt)) {
        f$random$dfLevel <- fit$satt(Lm)
    }
    res <- .ccComponents(res, fit, basis, iA, iB, cn$I)
    out <- .ccAssemble(
        se,
        res,
        eff,
        fit,
        f$random,
        keep,
        basis,
        tt,
        g,
        id,
        X,
        W,
        b$harmonics,
        d$contrast,
        cn$gcols,
        rd$gr,
        method,
        engine,
        band,
        ampCutoff,
        individualEffect,
        prevalence,
        info,
        nthreads
    )
    out$silentGroup <- sg$column
    S4Vectors::metadata(out)$silentGroup <- sg$info
    out
}

## The steps of compareCurves(), in the order they run.

## The pair of the contrast: two different levels of the group factor g
## (the colData column `group`), by default the first two.
.contrastPair <- function(contrast, g, group) {
    contrast <- contrast %||% levels(g)[1:2]
    if (
        length(contrast) != 2L ||
            !all(contrast %in% levels(g)) ||
            contrast[1] == contrast[2]
    ) {
        stop(
            "'contrast' must name two different levels of '",
            group,
            "'",
            call. = FALSE
        )
    }
    contrast
}

## The assay, time and groups, checked; the contrast pair first.
.ccData <- function(se, time, group, batch, contrast, engine, assay) {
    if (!inherits(se, "SummarizedExperiment")) {
        stop("'se' must be a SummarizedExperiment", call. = FALSE)
    }
    cd <- SummarizedExperiment::colData(se)
    y <- as.matrix(SummarizedExperiment::assay(se, assay))
    tt <- cd[[time]]
    g <- factor(cd[[group]])
    if (!is.numeric(tt) || anyNA(tt)) {
        stop(
            "colData column '",
            time,
            "' must be numeric without NAs",
            call. = FALSE
        )
    }
    if (nlevels(g) < 2L || anyNA(g)) {
        stop(
            "colData column '",
            group,
            "' must have two or more levels",
            call. = FALSE
        )
    }
    for (v in batch) {
        if (is.null(cd[[v]]) || anyNA(cd[[v]])) {
            stop(
                "colData column '",
                v,
                "' must exist without NAs",
                call. = FALSE
            )
        }
    }
    contrast <- .contrastPair(contrast, g, group)
    ## the contrast pair first: its columns keep the two-group layout
    g <- factor(g, c(contrast, setdiff(levels(g), contrast)))
    if (engine == "limma") {
        if (!is.numeric(y) || any(is.infinite(y))) {
            stop(
                "the assay must contain finite log-scale values or NA",
                call. = FALSE
            )
        }
        .looksLikeCounts(y)
    } else if (anyNA(y) || any(y < 0) || any(y != round(y))) {
        stop(
            "the assay must contain non-negative integer counts",
            call. = FALSE
        )
    }
    list(cd = cd, y = y, tt = tt, g = g, contrast = contrast)
}

## A message when the values given to limma look like counts: whole
## numbers, none negative, over a range of more than 50 (#216). limma
## takes log-scale values; log2 values of sequencing or array data stay
## below about 30 and are not whole numbers (GEO2R takes a range above 50
## as its sign of values that are not logarithms).
.looksLikeCounts <- function(y) {
    if (all(is.na(y))) {
        return(invisible(FALSE))
    }
    r <- range(y, na.rm = TRUE)
    if (
        r[1L] < 0 ||
            r[2L] - r[1L] <= 50 ||
            any(y != round(y), na.rm = TRUE)
    ) {
        return(invisible(FALSE))
    }
    txt <- sprintf(
        paste(
            "the assay looks like counts (whole numbers from %s to %s), and",
            "engine = \"limma\" takes values on the log2 scale, such as",
            "log2 counts per million: give counts to engine = \"edgeR\" or",
            "\"DESeq2\"\n"
        ),
        format(r[1L]),
        format(r[2L])
    )
    cnd <- structure(
        class = c("jeraCountsToLimma", "message", "condition"),
        list(message = txt, call = NULL)
    )
    message(cnd)
    invisible(TRUE)
}

## The sample columns of the assay that are equal to another column: a
## list of the sets of equal columns (their numbers), empty when no two are
## equal. Equal: the same values, missing in the same places (NA and NaN
## are one, in the order as in the comparison). The sums of the columns
## are compared first, so that an assay whose column sums all differ costs
## one pass over it and no copy of a column; the columns whose sum another
## has are sorted by their values, which puts equal columns side by side.
.identicalColumns <- function(y) {
    s <- colSums(y, na.rm = TRUE)
    cand <- which(duplicated(s) | duplicated(s, fromLast = TRUE))
    if (!length(cand)) {
        return(list())
    }
    M <- y[, cand, drop = FALSE]
    o <- do.call(order, lapply(seq_len(nrow(M)), \(i) M[i, ]))
    a <- M[, o[-1L], drop = FALSE]
    b <- M[, o[-length(o)], drop = FALSE]
    ne <- a != b
    ne <- (!is.na(ne) & ne) | (is.na(a) != is.na(b))
    set <- cumsum(c(TRUE, colSums(ne) > 0))
    sets <- lapply(split(cand[o], set), sort)
    sets <- unname(sets[lengths(sets) > 1L])
    sets[order(vapply(sets, `[`, integer(1), 1L))]
}

## Whether equal sample columns are what chance gives (#118). Were the
## features independent, the number of pairs of samples expected to agree
## in every feature is choose(n, 2) times the product over the features of
## the chance that two samples have the same value of that feature: the
## sum over its values v of n_v (n_v - 1), by n (n - 1). TRUE when that
## number is at least 1: with one or two features of few distinct values,
## equal columns are no sign of a copy. The features are read in blocks,
## and the count ends once the number is below 1, which it is after a few
## features of sequencing data. NA and NaN are one value. The values are
## counted in the assay as it is, copies included: a copy adds to the
## chance of its own values, and with one feature the number is the
## number of equal pairs that are there, so one feature never has less
## than 1. The logarithm of the number is compared with 0 at the size of
## its rounding error.
.copiesByChance <- function(y, block = 256L) {
    n <- ncol(y)
    left <- size <- lchoose(n, 2)
    for (from in seq(1L, nrow(y), by = block)) {
        rows <- from:min(from + block - 1L, nrow(y))
        same <- apply(y[rows, , drop = FALSE], 1L, \(r) {
            r[is.na(r)] <- NA
            sum(tabulate(match(r, r))^2) - n
        })
        term <- log(same) - log(n * (n - 1))
        left <- left + sum(term)
        size <- size + sum(abs(term))
        if (left < -64 * .Machine$double.eps * size) {
            return(FALSE)
        }
    }
    TRUE
}

## The warning (class jeraIdenticalSamples) that names the sample columns
## of the assay that are equal, or NULL when there are none or when chance
## gives a pair of equal columns or more (#118): a copy of a sample is not
## a replicate (Hughes et al. 2017, "never duplicate and concatenate
## data"). At most five sets are named, and of a set of more than four
## columns the first three. A column without a name has its number, and
## a name that another column has is followed by the number.
.ccCopies <- function(y) {
    sets <- .identicalColumns(y)
    if (!length(sets) || .copiesByChance(y)) {
        return(NULL)
    }
    pos <- paste("column", seq_len(ncol(y)))
    nm <- colnames(y) %||% pos
    none <- is.na(nm) | !nzchar(nm)
    nm[none] <- pos[none]
    ## also a name that is the number of another column
    twice <- nm %in% nm[duplicated(nm)] & nm != pos
    nm[twice] <- sprintf("%s (%s)", nm[twice], pos[twice])
    txt <- vapply(
        sets,
        \(i) {
            if (length(i) > 4L) {
                i <- c(nm[i[1:3]], sprintf("%d more columns", length(i) - 3L))
            } else {
                i <- nm[i]
            }
            paste(i, collapse = " = ")
        },
        character(1)
    )
    more <- length(txt) - 5L
    txt <- sprintf(
        paste(
            "identical sample columns in the assay (%s%s): a copy of a",
            "sample is not a replicate. It adds no information, and the",
            "tests take every sample as measured on its own"
        ),
        paste(utils::head(txt, 5L), collapse = "; "),
        if (more > 0L) {
            sprintf("; and %d more set%s", more, if (more > 1L) "s" else "")
        } else {
            ""
        }
    )
    structure(
        class = c("jeraIdenticalSamples", "warning", "condition"),
        list(message = txt, call = NULL)
    )
}

## The individuals as a factor nested in the groups, or NULL.
.ccIndividual <- function(cd, individual, g, batch) {
    id <- NULL
    if (!is.null(individual)) {
        if (is.null(cd[[individual]]) || anyNA(cd[[individual]])) {
            stop(
                "colData column '",
                individual,
                "' must exist without NAs",
                call. = FALSE
            )
        }
        id <- factor(cd[[individual]])
        if (any(rowSums(table(id, g) > 0) > 1)) {
            stop("individuals must be nested in the groups", call. = FALSE)
        }
        for (v in batch) {
            if (
                !is.numeric(cd[[v]]) &&
                    nlevels(id) == nlevels(factor(cd[[v]])) &&
                    nlevels(interaction(id, cd[[v]], drop = TRUE)) ==
                        nlevels(id)
            ) {
                stop(
                    "'batch' must not be the same factor as 'individual'",
                    call. = FALSE
                )
            }
        }
        if (nlevels(id) < 3L) {
            stop(
                "random individual curves need at least three individuals",
                call. = FALSE
            )
        }
    }
    id
}

## The basis with its range set and, for K = "auto", its harmonics chosen.
.ccBasis <- function(basis, y, tt, g, cd, batch, trend, engine) {
    if (is.null(basis$range)) {
        basis$range <- range(tt)
    }
    harmonics <- NULL
    if (isTRUE(basis$auto) && basis$type == "fourier") {
        ## on expressed features, log scale
        La <- if (engine == "limma") {
            y[rowSums(is.na(y)) == 0, , drop = FALSE]
        } else {
            d <- edgeR::DGEList(
                y[edgeR::filterByExpr(y, group = g), , drop = FALSE]
            )
            edgeR::cpm(edgeR::normLibSizes(d), log = TRUE, prior.count = 2)
        }
        Xb <- .batchCols(cd, batch)
        if (trend) {
            Xb <- cbind(Xb, .trendCols(tt, g))
        }
        basis$K <- .autoHarmonics(basis, La, tt, g, Xb)
        harmonics <- list(
            K = as.integer(basis$K),
            share = attr(basis$K, "share")
        )
        basis$K <- as.integer(basis$K)
    }
    list(basis = basis, harmonics = harmonics)
}

## The random part of repeatedly sampled individuals: its design D, the
## individuals sampled over the whole course and the centred Gram matrix.
.ccRandomDesign <- function(id, g, tt, basis, B, individualEffect) {
    D <- covered <- gr <- NULL
    repeated <- !is.null(id) && any(tabulate(id) >= 2L)
    if (repeated && individualEffect == "level") {
        ## a random level only: every individual with a sample has one, after
        ## the fitted group curves are removed from its samples
        D <- matrix(1, length(tt), 1L)
        covered <- TRUE
        nOwn <- tapply(rep(TRUE, nlevels(id)), g[match(levels(id), id)], sum)
        if (sum(pmax(nOwn - 1L, 0L)) < 1L) {
            stop(
                "a random level per individual needs two individuals in a group",
                call. = FALSE
            )
        }
    } else if (repeated) {
        ## once K is known: the individuals with their own curve
        gr <- .centredGram(basis)
        D <- cbind(1, B %*% gr$Ghi)
        covered <- .coverage(tt, id, basis)
        if (!all(covered)) {
            warning(
                sprintf(
                    "individuals %s were not sampled over part of the time course (a gap more than twice that of the median individual, or more than half the course): they add to the between-individual variance only where they were sampled, and calls that rest on that part of the course need care",
                    paste(levels(id)[!covered], collapse = ", ")
                ),
                call. = FALSE
            )
        }
        own <- covered &
            vapply(
                levels(id),
                \(i) {
                    qr(D[id == i, , drop = FALSE])$rank == ncol(D)
                },
                TRUE
            )
        nOwn <- tapply(own, g[match(levels(id), id)], sum)
        dfB <- sum(pmax(nOwn - 1L, 0L))
        counts <- paste(names(nOwn), nOwn, sep = ": ", collapse = ", ")
        if (dfB < 1L) {
            stop(
                sprintf(
                    "random individual curves need two individuals with their own curve (sampled over the whole course at %d or more distinct times) in a group; there are %s",
                    ncol(D),
                    counts
                ),
                call. = FALSE
            )
        }
        if (any(nOwn < 2L) || dfB < 2L) {
            warning(
                sprintf(
                    "the between-individual variance rests on %d degree(s) of freedom (individuals with their own curve: %s); a group with fewer than two takes the variance of the other groups, or has a variance factor that rests on individuals sampled over part of the course (metadata(res)$random$groupFactors): the tests are anti-conservative where its individuals vary more; check with permuteIndividuals(random = TRUE)",
                    dfB,
                    counts
                ),
                call. = FALSE
            )
        }
    }
    list(repeated = repeated, D = D, covered = covered, gr = gr)
}

## A B-spline basis is cut at its knots into segments, and a group
## without a sample in the first or in the last of them leaves a function
## of the basis without data: the design is not of full rank. Stops with
## the group, its time range and that of the basis (#158). A group that
## ends inside the last segment is fitted; where its curve is an
## extrapolation, .estimable() judges it at the end of the range.
.ccSplineRange <- function(tt, g, basis) {
    if (basis$type != "bspline" || basis$df < 4L) {
        return(invisible(NULL))
    }
    r <- basis$range
    knots <- seq(r[1L], r[2L], length.out = basis$df - 1L)
    knots <- knots[-c(1L, length(knots))]
    lo <- tapply(tt, g, min)
    hi <- tapply(tt, g, max)
    short <- which(lo >= knots[1L] | hi <= knots[length(knots)])
    if (!length(short)) {
        return(invisible(NULL))
    }
    stop(
        sprintf(
            paste(
                "%s: the B-spline basis ranges from %.4g to %.4g with %s at",
                "%s (df = %d), and a group needs a sample before the first",
                "knot and after the last, or a part of its curve has no",
                "data and the design is not of full rank. Fit the times",
                "that every group covers (leave out the samples outside",
                "them; the basis takes the observed range, or 'range' of",
                "timeBasis())"
            ),
            paste(
                sprintf(
                    "group '%s' was sampled from time %.4g to %.4g",
                    names(lo)[short],
                    lo[short],
                    hi[short]
                ),
                collapse = ", "
            ),
            r[1L],
            r[2L],
            if (length(knots) > 1L) "knots" else "a knot",
            paste(sprintf("%.4g", knots), collapse = ", "),
            basis$df
        ),
        call. = FALSE
    )
}

## The design: level and curve per group, batch, trend (no RUV columns).
.ccDesign <- function(B, g, cd, batch, trend, tt, basis) {
    .ccSplineRange(tt, g, basis)
    K <- ncol(B)
    G <- nlevels(g)
    inG <- vapply(levels(g), \(l) as.numeric(g == l), numeric(length(g)))
    X <- cbind(Intercept = 1, group = inG[, 2], B * inG[, 1], B * inG[, 2])
    colnames(X)[2 + seq_len(2 * K)] <-
        paste0(rep(c("A_", "B_"), each = K), colnames(B))
    ## further groups after the pair: level and curve
    for (k in seq_len(G)[-(1:2)]) {
        Xk <- cbind(inG[, k], B * inG[, k])
        colnames(Xk) <- make.names(paste0(
            c("group_", rep("g_", K)),
            levels(g)[k],
            c("", paste0("_", colnames(B)))
        ))
        X <- cbind(X, Xk)
    }
    dropped <- NULL
    if (!is.null(batch)) {
        Xb <- .batchCols(cd, batch)
        X <- cbind(X, Xb)
        ## a batch nested in the groups (e.g. individuals sampled at every
        ## time) shares one contrast per group with the group effect: drop the
        ## batch columns that the others already span, and say so
        q <- qr(X)
        dep <- q$pivot[-seq_len(q$rank)]
        dep <- dep[dep > ncol(X) - ncol(Xb)]
        if (length(dep)) {
            dropped <- .batchDropped(
                X,
                dep,
                ncol(Xb),
                batch,
                cd,
                K,
                G,
                isTRUE(basis$auto) && basis$type == "fourier"
            )
            X <- X[, -dep, drop = FALSE]
        }
    }
    ## a linear drift per group, as a nuisance: over a cycle or two in free
    ## running conditions (LL, DD) a drift otherwise reads as a rhythm
    if (trend && basis$type == "bspline") {
        stop(
            "trend = TRUE is redundant with a B-spline basis, whose curves already contain linear drifts",
            call. = FALSE
        )
    }
    if (trend) {
        X <- cbind(X, .trendCols(tt, g))
    }
    if (qr(X)$rank < ncol(X)) {
        stop(
            "design is not of full rank: lower K/df or check 'batch'",
            call. = FALSE
        )
    }
    attr(X, "batchDropped") <- dropped
    X
}

## The batch columns `dep` of the design X (its last nb columns are those
## of `batch`) that the other columns span: per batch variable how many of
## its columns are dropped and which part of the design spans them (the
## group levels, the curves, or other batch columns). A message per
## variable; a warning for a variable that is dropped whole, since the fit
## is then the same as without it (the choice of the harmonics counts the
## rank of the design and the replicate sets of the RUV step leave such a
## variable out). The one exception is said in the warning: harmonics
## chosen by K = "auto" (`auto`) and a variable that the curves span,
## which may be free of the curves with fewer harmonics and so took part
## in the choice. Returns the table for metadata().
.batchDropped <- function(X, dep, nb, batch, cd, K, G, auto = FALSE) {
    out <- .batchDroppedTable(X, dep, nb, batch, cd, K, G)
    for (r in seq_len(nrow(out))) {
        if (out$dropped[r] == out$columns[r]) {
            warning(
                sprintf(
                    "batch '%s' cannot be estimated apart from %s and was dropped: %s",
                    out$batch[r],
                    out$confounded[r],
                    if (
                        auto &&
                            grepl("the curves", out$confounded[r], fixed = TRUE)
                    ) {
                        "with this number of harmonics the fit is the same as without it, but the batch took part in the choice of that number (K = \"auto\")"
                    } else {
                        "the fit is the same as without it"
                    }
                ),
                call. = FALSE
            )
        } else {
            message(sprintf(
                "batch '%s': %d of its %d columns cannot be estimated apart from %s and %s dropped",
                out$batch[r],
                out$dropped[r],
                out$columns[r],
                out$confounded[r],
                if (out$dropped[r] == 1L) "was" else "were"
            ))
        }
    }
    out
}

## The table of .batchDropped(): per batch variable its columns, how many
## of them are dropped and what spans those.
.batchDroppedTable <- function(X, dep, nb, batch, cd, K, G) {
    p0 <- ncol(X) - nb
    ## the batch variable of every batch column (.batchCols); `nv` is named
    ## by the variables, not by names that `batch` may carry
    batch <- unname(batch)
    nv <- vapply(
        batch,
        \(v) {
            if (is.numeric(cd[[v]])) 1L else nlevels(factor(cd[[v]])) - 1L
        },
        1L
    )
    owner <- rep(batch, nv)
    ## level columns of the groups (the pair, then one per further group);
    ## the other columns before the batch are the curves
    level <- c(
        2L,
        if (G > 2L) 2L + 2L * K + (seq_len(G - 2L) - 1L) * (K + 1L) + 1L
    )
    curve <- setdiff(seq_len(p0)[-1L], level)
    ## which kept columns a dropped one is made of: the coefficients on the
    ## scale of unit columns, so that the unit of a covariate plays no part
    kept <- seq_len(ncol(X))[-dep]
    len <- sqrt(colSums(X^2))
    co <- abs(qr.coef(qr(X[, kept, drop = FALSE]), X[, dep, drop = FALSE])) *
        outer(len[kept], len[dep], "/") >
        1e-8
    co[is.na(co)] <- FALSE
    out <- do.call(
        rbind,
        lapply(unique(owner[dep - p0]), \(v) {
            i <- owner[dep - p0] == v
            on <- kept[rowSums(co[, i, drop = FALSE]) > 0]
            other <- setdiff(owner[on[on > p0] - p0], v)
            with <- c(
                if (any(on %in% level)) "the group levels",
                if (any(on %in% curve)) "the curves",
                if (length(other)) paste0("batch '", other, "'")
            )
            if (!length(with)) {
                with <- "the other columns of the design"
            }
            data.frame(
                batch = v,
                columns = unname(nv[v]),
                dropped = sum(i),
                confounded = paste(with, collapse = " and ")
            )
        })
    )
    out
}

## The features that are kept.
.ccFilter <- function(y, X, g, filter, engine) {
    own <- !is.logical(filter) || length(filter) != 1L
    if (
        own &&
            (!is.logical(filter) || length(filter) != nrow(y) || anyNA(filter))
    ) {
        stop(
            "'filter' must be TRUE, FALSE or a logical vector with one value per feature",
            call. = FALSE
        )
    }
    keep <- if (own) {
        filter &
            (if (engine == "limma") rowSums(!is.na(y)) > 0 else rowSums(y) > 0)
    } else if (engine == "limma") {
        rowSums(!is.na(y)) > 0
    } else if (filter) {
        ## and counts in at least half the samples of every group that has
        ## any: sparser groups give near-separated coefficients and
        ## anti-conservative tests (a group without counts is not expressed)
        nz <- matrix(
            vapply(
                levels(g),
                \(l) {
                    rowMeans(y[, g == l, drop = FALSE] > 0)
                },
                numeric(nrow(y))
            ),
            nrow(y)
        )
        edgeR::filterByExpr(y, design = X) & rowSums(nz > 0 & nz < 0.5) == 0
    } else {
        rowSums(y) > 0
    }
    if (!own && !filter && !all(keep)) {
        stop(
            "remove features with zero counts (limma: no values) in all samples",
            call. = FALSE
        )
    }
    if (!any(keep)) {
        stop("no feature passes the filter: too few counts", call. = FALSE)
    }
    keep
}

## Too few features for the engine or the method (#198). n: the features
## that are fitted on their own (kept by the filter; the passengers of
## #173 join later and do not count). edgeR normalises by the library
## size, the sum of a sample's counts over these features (times a TMM
## factor, 1 for one feature): with one feature it is the count itself,
## every fitted mean equals its count and the curve is flat by
## construction (its residuals are all 0, so the noise variance of the
## individuals' curves was missing and .randomCurves() stopped with a
## message about too few individuals). DESeq2's size factor of one
## feature is its count over the geometric mean of its counts, flat as
## well; DESeq2 stopped in estimateDispersions() with one feature and in
## locfit with two. Called on the features as given, before the choice of
## K = "auto" normalises them, and on those the filter leaves, before
## .ccRuv() does: both stopped on a library without counts.
.ccFewFeatures <- function(n, engine, method) {
    has <- if (n == 1L) {
        "; the fit has 1 feature"
    } else {
        sprintf("; the fit has %d features", n)
    }
    if (engine == "DESeq2" && n < 3L) {
        stop(
            "engine = \"DESeq2\" needs at least three features: its size ",
            "factors and its dispersion trend are estimated across the ",
            "features",
            has,
            call. = FALSE
        )
    }
    if (engine == "edgeR" && n < 2L) {
        stop(
            "engine = \"edgeR\" needs more than one feature: the library ",
            "size of a sample is the sum of its counts over the features, so ",
            "the counts of one feature alone hold no curve",
            has,
            ". For a single reporter give values on the log scale with ",
            "engine = \"limma\" and method = \"test\"",
            call. = FALSE
        )
    }
    if (method == "mash" && n < 3L) {
        stop(
            "method = \"mash\" needs at least three features: the weights ",
            "of its mixtures are learned across the features",
            has,
            ". Use method = \"test\"",
            call. = FALSE
        )
    }
    invisible(NULL)
}

## A group that does not express a feature that the other expresses
## (#173). The filter sets aside a feature with reads in at least half the
## samples of one group and in some, but fewer than half, of the other
## (`edgeR::filterByExpr()` passing it): a candidate. The sparse group is
## silent when the highest of its medians over the times of day (counts
## per million, normalised as the kept features are; time modulo the
## period, the sampled times without one) is at most 1/32 of that of the
## other group, and the level differs in that direction: the
## quasi-likelihood F test of the group with one common curve, on the real
## counts of the kept features and the candidates, q < 0.05 by
## Benjamini-Hochberg over the silent ones. Absence counts only where it is
## replicated: edgeR, two groups, no individuals, the default filter and at
## least three samples of each group at every time of day; otherwise one
## message when there are candidates. A silent feature joins the fit with
## the reads of its silent group taken as none, as a passenger of the kept
## features (family). X: the design with the nW RUV factors last.
.silentGroup <- function(
    y,
    X,
    nW,
    B,
    tt,
    g,
    keep,
    basis,
    engine,
    individual,
    filter
) {
    cutoff <- 1 / 32
    least <- 3L
    out <- list(keep = keep, column = rep(NA_character_, nrow(y)))
    ## log-scale data: nothing is set aside for a sparse group
    if (engine == "limma") {
        return(out)
    }
    nz <- matrix(
        vapply(
            levels(g),
            \(l) {
                rowMeans(y[, g == l, drop = FALSE] > 0)
            },
            numeric(nrow(y))
        ),
        nrow(y)
    )
    X0 <- X[, seq_len(ncol(X) - nW), drop = FALSE]
    i <- which(
        !keep &
            rowSums(nz > 0 & nz < 0.5) > 0 &
            rowSums(nz >= 0.5) > 0 &
            edgeR::filterByExpr(y, design = X0)
    )
    tod <- if (.periodic(basis)) {
        round(tt %% basis$period, 6) %% basis$period
    } else {
        tt
    }
    why <- if (engine != "edgeR") {
        sprintf("engine = \"%s\"", engine)
    } else if (nlevels(g) > 2L) {
        "more than two groups"
    } else if (individual) {
        "individuals"
    } else if (!isTRUE(filter)) {
        "a filter of the caller's"
    } else if (any(table(tod, g) < least)) {
        "fewer than three samples of a group at a time of day"
    }
    out$info <- list(
        cutoff = cutoff,
        minSamples = least,
        applied = is.null(why),
        why = why %||% NA_character_,
        candidates = data.frame(
            feature = if (is.null(rownames(y))) i else rownames(y)[i],
            group = levels(g)[max.col(-nz[i, , drop = FALSE], "first")],
            ratio = rep(NA_real_, length(i)),
            added = rep(FALSE, length(i))
        )
    )
    if (!is.null(why) && length(i)) {
        txt <- sprintf(
            paste(
                "%d features with a group that has reads in fewer than half",
                "its samples are set aside (NA); whether that group is",
                "silent is not judged with %s (metadata()$silentGroup)\n"
            ),
            length(i),
            why
        )
        cnd <- structure(
            class = c("jeraSilentGroup", "message", "condition"),
            list(message = txt, call = NULL)
        )
        message(cnd)
    }
    if (!is.null(why) || !length(i)) {
        return(out)
    }
    sp <- match(out$info$candidates$group, levels(g))
    d0 <- edgeR::normLibSizes(edgeR::DGEList(y[keep, , drop = FALSE]))
    cp <- edgeR::cpm(
        y[i, , drop = FALSE],
        lib.size = d0$samples$lib.size * d0$samples$norm.factors
    )
    top <- matrix(
        vapply(
            1:2,
            \(k) {
                j <- which(g == levels(g)[k])
                m <- vapply(
                    split(j, tod[j]),
                    \(s) {
                        matrixStats::rowMedians(cp, cols = s)
                    },
                    numeric(length(i))
                )
                matrixStats::rowMaxs(matrix(m, length(i)))
            },
            numeric(length(i))
        ),
        length(i)
    )
    lo <- top[cbind(seq_along(i), sp)]
    hi <- top[cbind(seq_along(i), 3L - sp)]
    ratio <- ifelse(hi > 0, lo / hi, 1)
    added <- ratio <= cutoff
    if (any(added)) {
        ## the level: one common curve and the group, on the real counts
        rows <- keep | seq_along(keep) %in% i
        dl <- edgeR::DGEList(
            y[rows, , drop = FALSE],
            lib.size = d0$samples$lib.size,
            norm.factors = d0$samples$norm.factors
        )
        Xl <- cbind(X[, 1:2], B, X[, -seq_len(2L + 2L * ncol(B)), drop = FALSE])
        lt <- edgeR::glmQLFTest(edgeR::glmQLFit(dl, Xl), coef = 2)$table
        k <- match(i[added], which(rows))
        up <- lt$logFC[k] > 0
        added[added] <- stats::p.adjust(lt$PValue[k], "BH") < 0.05 &
            up == (sp[added] == 1L)
    }
    out$info$candidates$ratio <- ratio
    out$info$candidates$added <- added
    if (!any(added)) {
        return(out)
    }
    a <- i[added]
    z <- y
    for (k in 1:2) {
        z[a[sp[added] == k], g == levels(g)[k]] <- 0
    }
    out$column[a] <- levels(g)[sp[added]]
    ## the observed reads, for the points of plots and the set tests
    out$logNorm <- edgeR::cpm(
        edgeR::DGEList(
            y[a, , drop = FALSE],
            lib.size = d0$samples$lib.size,
            norm.factors = d0$samples$norm.factors
        ),
        log = TRUE
    )
    out$keep[a] <- TRUE
    out$family <- keep[out$keep]
    out$y <- z[out$keep, , drop = FALSE]
    out
}

## What the design X (before the RUV factors, of which there are nW) says
## about the comparison, for metadata() and as messages.
## batchInflation: the factor by which the batch columns multiply the
## variance of the difference in level and in the curves of the pair: the
## ratio of the determinants of the contrast's covariance with and without
## the batch columns, to the power 1/q for q coefficients (a generalised
## variance inflation factor, Fox & Monette 1992; least squares with unit
## weights, so a statement on the design, not on a feature). 1 for a batch
## that is balanced over groups and times; a message from 2.
## dfResidual: the residual degrees of freedom of the model (samples minus
## coefficients) and per group those from replicates alone (samples minus
## distinct rows of the design without the batch columns: time and trend;
## Churchill 2002). The batch columns are paid for in the model's degrees
## of freedom, once (#155).
## Without replicates the residual variation is lack of fit as much as
## biological variation (a message); fewer than 5 for the model is a
## warning. Neither with repeated individuals, where the individuals are
## the replicates.
.designReport <- function(X, nW, K, g, repeated) {
    inflation <- .batchInflation(X, K)
    for (n in names(inflation)[inflation >= 2]) {
        message(sprintf(
            "with the batch term the variance of the difference in %s between the groups is %.1f times that without it (metadata()$batchInflation)",
            c(level = "level", curve = "the curves")[[n]],
            inflation[[n]]
        ))
    }
    df <- .replicateDf(X, nW, g)
    if (!repeated) {
        none <- names(df)[-1L][df[-1L] == 0L]
        if (length(none)) {
            message(sprintf(
                "no replicates in group%s %s (one sample per time%s): the residual variation is lack of fit of the curves as much as biological variation",
                if (length(none) > 1L) "s" else "",
                paste0("'", none, "'", collapse = ", "),
                if (any(grepl("^trend", colnames(X)))) {
                    " and value of the trend"
                } else {
                    ""
                }
            ))
        }
        if (df[["model"]] < 5L) {
            warning(
                sprintf(
                    "only %d residual degrees of freedom: the conclusions rest on few samples beyond those the curves use up (metadata()$dfResidual)",
                    df[["model"]]
                ),
                call. = FALSE
            )
        }
    }
    list(batchInflation = inflation, dfResidual = df)
}

## The variance inflation of .designReport(); NULL without batch columns.
.batchInflation <- function(X, K) {
    b <- grep("^batch", colnames(X))
    inflation <- NULL
    if (length(b)) {
        ## (X'X)^-1 from the QR decomposition of the design with columns of
        ## unit length: the unit of a covariate or of the time (a trend in
        ## milliseconds) must not make a report fail
        vc <- function(X) {
            len <- sqrt(colSums(X^2))
            q <- qr(sweep(X, 2, len, "/"))
            V <- matrix(0, ncol(X), ncol(X))
            V[q$pivot, q$pivot] <- chol2inv(qr.R(q))
            V / tcrossprod(len)
        }
        i <- seq_len(2L + 2L * K)
        V1 <- vc(X)[i, i]
        V0 <- vc(X[, -b, drop = FALSE])[i, i]
        L <- rbind(0, 0, -diag(K), diag(K))
        gv <- function(V) det(crossprod(L, V %*% L))
        inflation <- c(
            level = V1[2, 2] / V0[2, 2],
            curve = (gv(V1) / gv(V0))^(1 / K)
        )
    }
    inflation
}

## The residual degrees of freedom of .designReport(): of the model, and
## per group from replicates alone.
.replicateDf <- function(X, nW, g) {
    model <- nrow(X) - ncol(X) - nW
    ## replicates are samples with the same row of the design without the
    ## batch columns, which the model's degrees of freedom pay for (#155;
    ## columns on the scale of their largest value, so that rounding is
    ## relative)
    X <- X[, grep("^batch", colnames(X), invert = TRUE), drop = FALSE]
    Xr <- round(
        sweep(X, 2, pmax(matrixStats::colMaxs(abs(X)), 1e-300), "/"),
        8
    )
    df <- c(
        model = model,
        vapply(
            split(seq_along(g), g),
            \(j) {
                length(j) - nrow(unique(Xr[j, , drop = FALSE]))
            },
            0L
        )
    )
    df
}

## The RUV factors, with their attributes. With repeated individuals the
## replicates of a time and group are the individuals, and the factors of
## their differences are the individuals themselves, which the random
## effects already model (5 of 5 factors, R^2 0.99, in simulation; issue
## 38): "auto" then keeps none, and a number is an error.
.ccRuv <- function(
    y,
    X,
    tt,
    g,
    cd,
    batch,
    ruv,
    method,
    engine,
    repeated = FALSE
) {
    auto <- identical(ruv, "auto")
    off <- isFALSE(ruv) || identical(as.numeric(ruv[!auto]), 0)
    if (repeated && !auto && !off) {
        stop(
            "'ruv' cannot be used with repeated individuals: the replicates ",
            "of a time and group are then the individuals, which ",
            "'individual' already models. Use ruv = FALSE.",
            call. = FALSE
        )
    }
    why <- if (!auto) {
        NULL
    } else if (repeated) {
        "ruv is not used with repeated individuals"
    } else if (method != "mash") {
        "ruv = \"auto\" is used with method = \"mash\" only"
    }
    ## hidden factors shared by a few samples, from the replicate sets
    W <- .ruvFactors(
        if (engine == "limma") {
            y[rowSums(is.na(y)) == 0, , drop = FALSE]
        } else {
            edgeR::normLibSizes(edgeR::DGEList(y)) |>
                edgeR::cpm(log = TRUE, prior.count = 2)
        },
        do.call(
            paste,
            c(
                list(tt, g),
                lapply(batch, \(v) if (!is.numeric(cd[[v]])) cd[[v]])
            )
        ),
        X,
        k = if (off || !is.null(why)) 0L else ruv
    )
    if (!is.null(why)) {
        attr(W, "why") <- why
    }
    W
}

## Columns of the groups in the design with its RUV columns, and the
## contrasts of the tests; level: the difference in mean level of the pair.
.ccContrasts <- function(X, K, G, basis) {
    I <- diag(ncol(X))
    iA <- 2 + seq_len(K)
    iB <- iA + K
    ## columns of every group's level (NA: the reference) and curve
    lvl <- c(NA, 2L, 2L + 2L * K + (seq_len(G)[-(1:2)] - 3L) * (K + 1L) + 1L)
    gcols <- list(
        level = lvl,
        basis = c(list(iA, iB), lapply(lvl[-(1:2)], \(l) l + seq_len(K)))
    )
    L <- list(
        rhythm = I[, c(iA, iB)],
        A = I[, iA, drop = FALSE],
        B = I[, iB, drop = FALSE],
        diff = I[, iB, drop = FALSE] - I[, iA, drop = FALSE],
        level = .levelContrast(basis, ncol(X), iA, iB)
    )
    list(I = I, iA = iA, iB = iB, gcols = gcols, L = L)
}

## The contrast of the difference in mean level between the groups of the
## pair (B minus A) among p design columns: the level column plus the time
## means of the basis functions (m of .centredGram(), zero for Fourier)
## times the difference of the curve coefficients iB and iA. The level
## column alone is the difference where all basis functions are zero, the
## start of the range for "bspline".
.levelContrast <- function(basis, p, iA, iB) {
    m <- .centredGram(basis)$m
    L <- matrix(0, p, 1L)
    L[2L, 1L] <- 1
    L[iB, 1L] <- m
    L[iA, 1L] <- -m
    L
}

## The fit, with random individual curves or levels when sampled repeatedly.
.ccFit <- function(
    engine,
    y,
    X,
    g,
    groupVariance,
    id,
    repeated,
    D,
    covered,
    individualEffect,
    gcols,
    iA,
    iB,
    nthreads,
    family = NULL
) {
    ## with repeated individuals the noise of a group is what is left
    ## around the individuals' own curves (#226)
    own <- if (!is.null(id) && repeated) {
        .ownCurves(X, id, D, individualEffect, gcols)
    }
    fit <- .engine(
        engine,
        y,
        X,
        nthreads,
        g,
        groupVariance && engine != "DESeq2",
        family,
        own
    )
    random <- NULL
    if (!is.null(id)) {
        if (!repeated) {
            random <- list(why = "no repeated individuals")
        } else {
            fit <- .randomCurves(
                fit,
                X,
                D,
                id,
                g,
                own$nuis,
                nthreads,
                covered,
                c(iA, iB)
            )
            fit$random$effect <- individualEffect
            random <- fit$random
        }
    }
    ## the estimated random-curve variance makes estimates t-distributed with
    ## few degrees of freedom: the equivalence tests, which assume normal
    ## estimates, use the variance of a t distribution (approximate). The
    ## bands take t critical values instead (.changeBand, df), on the
    ## covariance as fitted
    fitT <- fit
    if (!is.null(random$tau2)) {
        fitT$vcov <- fit$vcov * (fit$df / pmax(fit$df - 2, 1))
    }
    list(fit = fit, random = random, fitT = fitT)
}

## method = "mash": the table of calls, with timeDiff and the mash
## results as attributes.
.ccMash <- function(
    fit,
    p,
    basis,
    gcols,
    g,
    eff,
    est,
    qFlat,
    ngrid,
    rhythmFDR,
    compareFDR,
    ampCutoff,
    nthreads
) {
    G <- nlevels(g)
    ## the prior from the family only: passengers (#173) get the rows NA;
    ## and from the features with an estimable curve (est, #213)
    ms <- .mashJoint(
        .familyRows(fit),
        basis,
        gcols$basis,
        ngrid,
        nthreads,
        levels(g),
        ampCutoff,
        est[fit$family %||% TRUE, , drop = FALSE]
    )
    if (!is.null(fit$family)) {
        ms <- .padMash(ms, fit$family, rownames(fit$coef))
    }
    ## no posterior statement where the curve of a group is not estimable
    ## (no counts): the mash input of that group has a huge variance, so
    ## the posterior would be the prior and say nothing about the feature
    ## (as for the equivalence tests in .ccTest). .mashJoint() leaves such
    ## a feature out, so its rows are NA and it is not in the family of
    ## the Bayesian FDRs; its category comes from the rhythm tests and the
    ## level (.oneGroup). ne: the pair; neAny: any group
    ne <- !(est[, 1L] & est[, 2L])
    r <- .byMash(
        ms$prob,
        p,
        eff,
        rhythmFDR,
        compareFDR,
        ampCutoff,
        qFlat,
        fit$absent,
        ms$null,
        fit$family
    )
    ## what .ccWithout() needs to call the categories again with other
    ## weights of the deciding mixtures (#139), and the calls as they are
    attr(r, "decide") <- list(
        dc = ms$decide,
        ne = ne,
        p = p,
        eff = eff,
        qFlat = qFlat,
        absent = fit$absent,
        family = fit$family,
        rn = rownames(fit$coef),
        rhythmFDR = rhythmFDR,
        compareFDR = compareFDR,
        ampCutoff = ampCutoff,
        category = r$category,
        decided = !is.na(ms$prob[, 1L]),
        piDecide = ms$mash$piDecide
    )
    if (G > 2L) {
        ## any difference among all groups, and the most probable pattern
        neAny <- rowSums(!est) > 0
        ms$mash$patterns[neAny, ] <- NA
        r$qDiffAny <- .lfdrQ(ms$any$lfdr, ms$any$null)
        pat <- ms$mash$patterns
        r$pattern <- factor(
            colnames(pat)[max.col(pat, ties.method = "first")],
            colnames(pat)
        )
    }
    r$l2Shrunk <- ms$l2Shrunk
    ## when the curves differ: the time over which the change credibly
    ## exceeds ampCutoff in size (Bayesian FDR over the times)
    r$lfsrMin <- matrixStats::rowMins(ms$lfsr)
    ## (Bayesian FDR over the times: the largest set of grid times whose mean
    ## posterior probability of |change| <= ampCutoff is at most compareFDR,
    ## Morris et al. 2008)
    cred <- t(apply(1 - ms$mash$exceed, 1, .lfdrQ)) < compareFDR
    ch <- .changeHours(basis, ms$tg, cred, ms$dGrid, r$category)
    r$hoursDiff <- replace(ch$hoursDiff, ne, NA_real_)
    attr(r, "timeDiff") <- ch$timeDiff
    attr(r, "mash") <- ms$mash
    r
}

## The categories of .ccMash() when the weights of the mixtures that decide
## on a difference are fitted without the features `rows` (rows of the
## family; #139). dw: the attribute `decide` of the result of .ccMash().
.ccWithout <- function(dw, rows, nthreads = 1L) {
    w <- .mashWithout(dw$dc, rows, nthreads)
    prob <- w$prob
    if (!is.null(dw$family)) {
        prob <- matrix(
            NA_real_,
            length(dw$family),
            ncol(prob),
            dimnames = list(dw$rn, colnames(prob))
        )
        prob[dw$family, ] <- w$prob
    }
    prob[dw$ne, ] <- NA
    r <- .byMash(
        prob,
        dw$p,
        dw$eff,
        dw$rhythmFDR,
        dw$compareFDR,
        dw$ampCutoff,
        dw$qFlat,
        dw$absent,
        w$null,
        dw$family
    )
    list(category = r$category, piDecide = w$piDecide)
}

## method = "test": the table of calls, with timeDiff and bandSelect as
## attributes.
.ccTest <- function(
    fit,
    fitT,
    random,
    p,
    L,
    I,
    basis,
    gcols,
    iA,
    iB,
    G,
    eff,
    qFlat,
    band,
    ngrid,
    rhythmFDR,
    compareFDR,
    ampCutoff,
    nthreads
) {
    dc <- .diffCoords(fitT, basis, iA, iB)
    r <- .byTest(
        fit,
        p,
        L,
        eff,
        rhythmFDR,
        compareFDR,
        ampCutoff,
        qFlat,
        ## negligible change: L2 norm below that of a cosine of amplitude
        ## ampCutoff
        ## not where the curve of a group is not estimable (no counts):
        ## its nominal variance is huge, and the probability of a norm as
        ## small as the observed one says nothing about equivalence
        pEquiv = .equivP(
            dc$Z,
            aperm(dc$Vz, c(2, 3, 1)),
            ampCutoff^2 / 2,
            nthreads
        ) |>
            replace(is.na(eff$ampA) | is.na(eff$ampB), NA_real_)
    )
    ## when the curves differ: the time over which the simultaneous band
    ## of the change curve excludes [-ampCutoff, ampCutoff]
    ## at the false coverage rate adjusted level of the R DiffR features
    ## selected among m (Benjamini and Yekutieli 2005)
    dr <- r$category %in% c("change", "gain", "loss")
    fam <- fit$family %||% rep(TRUE, nrow(r))
    sel <- max(sum(dr[fam]), 1) / sum(fam)
    tg <- .grid(basis, ngrid)
    ## t critical values with the df of the Wald tests, so not also the
    ## inflated covariance of the equivalence tests
    dcB <- if (is.null(random$tau2)) dc else .diffCoords(fit, basis, iA, iB)
    bd <- .changeBand(
        basis,
        dcB$d,
        dcB$Vd,
        tg,
        1 - compareFDR * sel,
        type = band,
        df = fit$df
    )
    ch <- .changeHours(
        basis,
        tg,
        bd$lower > ampCutoff | bd$upper < -ampCutoff,
        (bd$lower > ampCutoff) - (bd$upper < -ampCutoff),
        r$category
    )
    r$hoursDiff <- ch$hoursDiff
    attr(r, "timeDiff") <- ch$timeDiff
    attr(r, "bandSelect") <- sel
    if (G > 2L) {
        ## any difference among all groups: every curve against the reference
        r$pDiffAny <- fit$test(do.call(
            cbind,
            lapply(gcols$basis[-1], \(i) I[, i] - I[, iA])
        ))
        r$qDiffAny <- .qvalue(r$pDiffAny)
    }
    r
}

## The tests of each period's component, for a basis of several periods.
.ccComponents <- function(res, fit, basis, iA, iB, I) {
    if (.multiPeriod(basis)) {
        ## each period's component: rhythm per group and difference (Wald or
        ## F-test of its coefficients), q-values of the difference
        cp <- .components(basis)
        for (k in seq_along(cp)) {
            jA <- iA[cp[[k]]]
            jB <- iB[cp[[k]]]
            s <- paste0("_", names(cp)[k])
            res[[paste0("pA", s)]] <- fit$test(I[, jA, drop = FALSE])
            res[[paste0("pB", s)]] <- fit$test(I[, jB, drop = FALSE])
            res[[paste0("pDiff", s)]] <- fit$test(
                I[, jB, drop = FALSE] - I[, jA, drop = FALSE]
            )
            res[[paste0("qDiff", s)]] <- res[[paste0("pDiff", s)]] |>
                .qvalue(fit$family) |>
                as.vector()
        }
    }
    res
}

## The DataFrame with a row per feature of `se` and its metadata.
.ccAssemble <- function(
    se,
    res,
    eff,
    fit,
    random,
    keep,
    basis,
    tt,
    g,
    id,
    X,
    W,
    harmonics,
    contrast,
    gcols,
    gr,
    method,
    engine,
    band,
    ampCutoff,
    individualEffect,
    prevalence,
    info = NULL,
    nthreads = 1L
) {
    ## with a curve per individual the libraries are scored around the own
    ## curve of their individual (#199)
    Down <- if (!is.null(id) && individualEffect == "curve" && !is.null(gr)) {
        cbind(1, .evalBasis(basis, tt) %*% gr$Ghi)
    }
    outliers <- .outlierLibraries(
        .familyRows(fit),
        X,
        id = id,
        D = Down,
        nuis = grep("^(batch|trend)", colnames(X))
    )
    if (!is.null(outliers)) {
        if (method == "mash") {
            outliers <- .libraryInfluence(
                outliers,
                attr(res, "decide"),
                tt,
                g,
                nthreads
            )
        }
        attr(outliers, "odd") <- NULL
    }
    outlierIndividuals <- NULL
    if (!is.null(random$tau2)) {
        res$sdIndividual <- random$sdIndividual
        if (individualEffect == "curve") {
            outlierIndividuals <- .outlierIndividuals(
                fit,
                gr$Gh,
                id,
                levels(g),
                gcols
            )
        }
    }
    pi0 <- attr(res, "pi0")
    mash <- attr(res, "mash")
    ## filtered features keep their rows, with NA results
    i <- match(seq_along(keep), which(keep))
    if (!is.null(mash)) {
        mash$posteriorDiff <- mash$posteriorDiff[i, , drop = FALSE]
        mash$lfsr <- mash$lfsr[i, , drop = FALSE]
        mash$exceed <- mash$exceed[i, , drop = FALSE]
        if (!is.null(mash$patterns)) {
            mash$patterns <- mash$patterns[i, , drop = FALSE]
        }
    }
    if (!is.null(random$tau2)) {
        v <- c("tau2", "s2", "nuTau", "nuS", "dfLevel") |>
            intersect(names(random))
        random[v] <- lapply(random[v], `[`, i)
        random$coef <- random$coef[i, , , drop = FALSE]
        random$cov <- random$cov[i, , , , drop = FALSE]
        random$ok <- random$ok[i, , drop = FALSE] %in% TRUE
        dim(random$ok) <- dim(random$coef)[1:2]
        random$sdIndividual <- NULL
    }
    ## the names of the features, in the order of the fit: the row names of
    ## the result and the names of metadata()$filtered, which the functions
    ## that take a result compare (.wholeResult()). An input without row
    ## names gets its row numbers, "1" to "J", and metadata()$rowNumbers
    ## says so: they tell the rows of this result apart and are not names
    ## that match features of another fit
    ids <- rownames(se) %||% as.character(seq_len(nrow(se)))
    out <- S4Vectors::DataFrame(
        cbind(res, eff)[i, , drop = FALSE],
        row.names = ids,
        check.names = FALSE
    )
    S4Vectors::metadata(out) <- list(
        basis = basis,
        coef = fit$coef[i, , drop = FALSE],
        vcov = fit$vcov[i, , , drop = FALSE],
        pi0 = pi0,
        prevalence = prevalence,
        mash = mash,
        logNorm = fit$logNorm[i, , drop = FALSE],
        time = tt,
        group = g,
        method = method,
        engine = engine,
        filtered = stats::setNames(!keep, ids),
        ruv = list(
            k = attr(W, "k"),
            W = W,
            why = attr(W, "why"),
            clusters = attr(W, "clusters"),
            overlap = attr(W, "overlap")
        ),
        harmonics = harmonics,
        outliers = outliers,
        design = X,
        batchDropped = info$batchDropped,
        batchReference = info$batchReference[i],
        batchInflation = info$batchInflation,
        dfResidual = info$dfResidual,
        largestGap = info$largestGap,
        permutation = info$permutation,
        contrast = contrast,
        gcols = gcols,
        band = band,
        ampCutoff = ampCutoff,
        bandSelect = attr(res, "bandSelect"),
        timeDiff = attr(res, "timeDiff"),
        df = fit$df[i],
        individual = id,
        random = random,
        groupFactors = fit$groupFactors,
        noise = fit$noise$genome,
        outlierIndividuals = outlierIndividuals
    )
    if (is.null(rownames(se))) {
        S4Vectors::metadata(out)$rowNumbers <- TRUE
    }
    out
}

.categories <- c("arrhythmic", "unchanged", "change", "gain", "loss")

## The width of a step of the grid `tg` of a basis.
.gridStep <- function(basis, tg) {
    if (.periodic(basis)) basis$period / length(tg) else diff(tg[1:2])
}

## From `on` (features x grid: the change credibly exceeds ampCutoff in
## size) and its sign there: the time over which each feature differs, and
## at each grid time the DiffR features that are higher or lower. The
## flags are per feature, and the error rate over features is that of the
## DiffR calls: only DiffR features count, in both, and the others have
## hoursDiff 0.
.changeHours <- function(basis, tg, on, sign, category) {
    dr <- category %in% c("change", "gain", "loss")
    hoursDiff <- rowSums(on) * .gridStep(basis, tg)
    hoursDiff[!dr] <- 0
    list(
        hoursDiff = hoursDiff,
        ## higher: the second curve of the pair above the first
        timeDiff = data.frame(
            time = tg,
            higher = colSums(dr & on & sign > 0, na.rm = TRUE),
            lower = colSums(dr & on & sign < 0, na.rm = TRUE)
        )
    )
}

## The category of every feature, for both methods. q: q-values of rhythm,
## A, B, diff and level; flatA, flatB: the group that is flat in a
## difference.
.callCategories <- function(
    q,
    eff,
    flatA,
    flatB,
    absent,
    rhythmFDR,
    compareFDR,
    ampCutoff
) {
    big <- pmax(eff$ampA, eff$ampB, na.rm = TRUE) >= ampCutoff
    rhy <- (q$rhythm < rhythmFDR & big) %in% TRUE
    diff <- (q$diff < compareFDR & big) %in% TRUE
    rhyA <- (q$A < rhythmFDR & eff$ampA >= ampCutoff) %in% TRUE
    rhyB <- (q$B < rhythmFDR & eff$ampB >= ampCutoff) %in% TRUE
    call <- .classify(diff, rhy, rhyA, rhyB, flatA, flatB)
    ## an untestable difference (NA) is not evidence of the same rhythm
    call[call == "unchanged" & is.na(q$diff)] <- NA
    call <- .oneGroup(
        call,
        eff,
        rhyA,
        rhyB,
        q$level < compareFDR | (absent %||% FALSE)
    )
    factor(call, .categories)
}

## Individuals sampled over the whole time course: their largest gap
## between sampling times (around the cycle for periodic bases) is at most
## twice that of the median individual and at most half the course. The
## individuals' own gaps, not the design's: pooled over individuals with
## staggered times the design is denser than any of them.
.coverage <- function(tt, id, basis) {
    periodic <- .periodic(basis)
    r <- basis$range %||% range(tt)
    span <- if (periodic) basis$period else diff(r)
    gap <- function(t) {
        if (periodic) {
            ## rounded as in .autoHarmonics: times typed in decimal hours
            t <- sort(unique(round(t %% basis$period, 6)))
            max(diff(c(t, t[1] + basis$period)))
        } else {
            max(diff(c(r[1], sort(unique(t)), r[2])))
        }
    }
    gi <- vapply(split(tt, id), gap, 0)
    gi <= min(2 * stats::median(gi), span / 2) + 1e-6 * span
}

## The largest gap in each group's sampling around the cycle, for a
## periodic basis (NULL otherwise): the group's distinct times, pooled
## over individuals and cycles and rounded as in .coverage(); the gap runs
## from `start` forward to `end` (across the end of the period when `end`
## is the smaller), with its `length` and the `median` gap. A group is
## flagged, with one warning for all groups, when its gap is at least
## 1.9 times its median gap and more than 1/8 of the period: 1/8 alone
## flags six evenly spaced times in 24 h, the median alone cycles sampled
## at slightly different times. 1.9, not 2: one missing time of an evenly
## spaced design leaves a gap of twice the median, and of 1.91 to 2.08
## times the median when the times are recorded as sampled (#169); 1.8
## would flag two clusters of times (0, 1, 12, 13). Silent where the long
## gaps make up the median: two times, two clusters of times (see the
## help). A flagged group has a row for each gap of at least 1.9 / 2 of
## its largest, so that a peak in any of them is marked (#167); a group
## that is not flagged one row.
.largestGap <- function(tt, g, basis) {
    if (!.periodic(basis)) {
        return(NULL)
    }
    P <- basis$period
    tol <- .gapTol(P)
    f <- 1.9
    gap <- do.call(
        rbind,
        lapply(levels(g), \(l) {
            t <- sort(unique(round(tt[g == l] %% P, 6) %% P))
            d <- diff(c(t, t[1] + P))
            m <- max(d)
            flagged <- m >= f * stats::median(d) - tol & m > P / 8 + tol
            k <- if (flagged) which(d >= f / 2 * m - tol) else which.max(d)
            data.frame(
                group = l,
                start = t[k],
                end = c(t, t[1])[k + 1L],
                length = d[k],
                median = stats::median(d),
                flagged = flagged
            )
        })
    )
    if (any(gap$flagged)) {
        f <- gap[gap$flagged, ]
        warning(
            sprintf(
                paste(
                    "no samples over a part of the cycle that is at least",
                    "1.9 times the median gap between the sampling times and more",
                    "than 1/8 of the period, or nearly as long as such a part",
                    "(%s): the periodic basis joins the",
                    "curve across this gap as if the cycle repeated, and a peak",
                    "or trough inside it rests on that assumption",
                    "(metadata()$largestGap; peakInGapA and peakInGapB of",
                    "curveUncertainty() and curveTimes())"
                ),
                paste(
                    sprintf(
                        "group '%s' from time %.4g to %.4g",
                        f$group,
                        f$start,
                        f$end
                    ),
                    collapse = ", "
                )
            ),
            call. = FALSE
        )
    }
    gap
}

## The tolerance of the gap flag and of the peaks inside a gap, in the
## unit of time. The rounding of the times to 6 decimals moves a gap by up
## to 1e-6 and its comparison with the median by up to 3e-6: 1e-6 of the
## period, never below 1e-5 (a period of 1, time in days; #161, #168).
.gapTol <- function(P) max(1e-6 * P, 1e-5)

## With individuals (NULL otherwise): the number of distinct splits of the
## individuals of the pair of the contrast into groups of their sizes, as
## permuteIndividuals() counts them, and the smallest p-value that a
## permutation over individuals can give, 1 / splits. A message when that
## is above 0.05, of a class of its own so that the refits of
## permuteIndividuals() and leaveOneOut() can leave it out.
.permutationFloor <- function(id, g) {
    if (is.null(id)) {
        return(NULL)
    }
    n <- tabulate(g[match(levels(id), id)], nlevels(g))[1:2]
    out <- list(splits = .nSplits(sum(n), n[1L]))
    out$minP <- 1 / out$splits
    if (out$minP > 0.05) {
        txt <- sprintf(
            paste(
                "%d and %d individuals in the groups give %d distinct",
                "splits of the individuals: a permutation over individuals",
                "cannot give a p-value below %.2g, however small the",
                "q-values of the features (metadata()$permutation;",
                "permuteIndividuals())\n"
            ),
            n[1L],
            n[2L],
            out$splits,
            out$minP
        )
        cnd <- structure(
            class = c("jeraFewSplits", "message", "condition"),
            list(message = txt, call = NULL)
        )
        message(cnd)
    }
    out
}

## Centred linear time per group (nuisance columns of the design)
.trendCols <- function(tt, g) {
    tc <- tt - mean(tt)
    out <- vapply(levels(g), \(l) tc * (g == l), numeric(length(tt)))
    colnames(out) <- c(
        "trendA",
        "trendB",
        make.names(sprintf("trend_%s", levels(g)[-(1:2)]))
    )
    out
}

## Categories follow Pelikan et al. (unchanged, their same: time-varying
## without a detected change); qSame, Storey q-values of the equivalence
## p-values
## pEquiv, says which of them are shown to be the same.
.byTest <- function(
    fit,
    p,
    L,
    eff,
    rhythmFDR,
    compareFDR,
    ampCutoff,
    qFlat,
    pEquiv
) {
    q <- lapply(p, .qvalue, fit$family)
    ## all q-values over all features: a difference between curves implies
    ## time variation in at least one group, so DiffR needs no rhythm
    ## prefilter, whose selection would make Storey q-values
    ## anti-conservative (the prefilter statistic contains the difference;
    ## stage-wise confirmation does not help either, as almost every gene
    ## passes the screen in rhythmic tissues)
    q$same <- .qvalue(pEquiv, fit$family)
    ## Schwarz: the flat model of a group wins when the chi-square
    ## statistic that has the p-value of its Wald F-test (what a likelihood
    ## ratio statistic is to its own p-value) is below df log n
    pen <- ncol(L$A) * log(ncol(fit$logNorm))
    flat <- function(p) {
        (stats::qchisq(p, ncol(L$A), lower.tail = FALSE) < pen) %in% TRUE
    }
    out <- data.frame(
        category = .callCategories(
            q,
            eff,
            flat(p$A),
            flat(p$B),
            fit$absent,
            rhythmFDR,
            compareFDR,
            ampCutoff
        ),
        pRhythm = p$rhythm,
        qRhythm = q$rhythm,
        pA = p$A,
        pB = p$B,
        pDiff = p$diff,
        qDiff = q$diff,
        qFlatA = qFlat$A,
        qFlatB = qFlat$B
    )
    out$pEquiv <- pEquiv
    out$qSame <- q$same
    attr(out, "pi0") <- vapply(
        q[c("rhythm", "A", "B", "diff", "same")],
        \(x) attr(x, "pi0") %||% NA_real_,
        numeric(1)
    )
    out
}

## Categories from the joint mash posterior probabilities: Bayesian FDRs
## (running means of the sorted probabilities of the complement) for a
## difference (not arrhythmic and not the same rhythm) and for the same
## rhythm; DiffR features are change, gain or loss from the per-group
## rhythm tests. Time variation is called from the rhythm test's Storey
## q-values, as in "test".
.byMash <- function(
    prob,
    p,
    eff,
    rhythmFDR,
    compareFDR,
    ampCutoff,
    qFlat,
    absent = NULL,
    null = NULL,
    family = NULL
) {
    pRhythm <- p$rhythm
    q <- lapply(p[c("rhythm", "A", "B", "level")], .qvalue, family)
    ## a difference: not below the plug-in FDR of null draws (.nullDraws)
    q$diff <- .lfdrQ(prob[, "arrhythmic"] + prob[, "same"], null)
    q$same <- .lfdrQ(1 - prob[, "same"])
    ## the kind of difference from the per-group rhythm tests, as in "test"
    ## (Pelikan et al.: gain/loss = time-varying in one group only); in
    ## simulations it names the class of a called difference more often
    ## than the most probable mash class (which reads a weak curve in one
    ## group as gain/loss), and pGain/pLoss/pChange stay available
    call <- .callCategories(
        q,
        eff,
        (prob[, "gain"] > prob[, "change"]) %in% TRUE,
        (prob[, "loss"] > prob[, "change"]) %in% TRUE,
        absent,
        rhythmFDR,
        compareFDR,
        ampCutoff
    )
    colnames(prob) <- c("pArrhythmic", "pSame", "pGain", "pLoss", "pChange")
    out <- data.frame(
        category = call,
        prob,
        pRhythm,
        qRhythm = q$rhythm,
        qDiff = q$diff,
        qSame = q$same,
        qFlatA = qFlat$A,
        qFlatB = qFlat$B
    )
    attr(out, "pi0") <- c(rhythm = attr(q$rhythm, "pi0"))
    out
}

## Shares of the features with a rhythm, a rhythm in A or B, and a
## difference: 1 - pi0 by Storey's estimator at lambda = 0.5 (Storey 2002).
## qvalue's smoothed pi0 suits q-values but strayed further from the truth
## with a few hundred features.
.prevalence <- function(p) {
    vapply(
        p,
        \(x) {
            x <- x[!is.na(x)]
            if (length(x) < 2L) NA_real_ else 1 - min(1, mean(x > 0.5) / 0.5)
        },
        numeric(1)
    )
}

## DiffR features are gain (loss) when only the second (first) group is
## time-varying and the data favour a flat curve in the other (flatA,
## flatB); a missed but supported rhythm leaves them change
.classify <- function(diff, rhy, rhyA, rhyB, flatA, flatB) {
    ifelse(
        diff,
        ifelse(
            rhyB & !rhyA & flatA,
            "gain",
            ifelse(rhyA & !rhyB & flatB, "loss", "change")
        ),
        ifelse(rhy, "unchanged", "arrhythmic")
    )
}

## A group without expression has no estimable curve (NA summaries), so a
## curve difference is undefined there and its test has no power: a
## feature time-varying in the other group has lost (or gained) its
## rhythm, when its mean level differs (level: qLevel < compareFDR, or no
## counts in one group of the pair). Without that, the missing reads may be
## sampling zeros of a low-count feature. With a spline basis the mean
## level involves the curve, so where that is not estimable the test has
## no power either and only the absence of counts calls the feature.
.oneGroup <- function(call, eff, rhyA, rhyB, level) {
    level <- level %in% TRUE
    call[is.na(eff$ampB) & !is.na(eff$ampA) & rhyA & level] <- "loss"
    call[is.na(eff$ampA) & !is.na(eff$ampB) & rhyB & level] <- "gain"
    call
}

## A group with reads (or observations) whose curve is not estimable, as
## with no counts over part of the cycle (a log-scale curve without a
## finite trough; ne: either group of the pair; none: either group of the
## pair without any read or observation, a feature that keeps its call):
## its rhythm cannot be assessed, so only a tested difference is a claim
## (#157). change stays (its summaries are NA); gain and loss, which say
## "no rhythm" in one group, become change where the difference holds
## (diff) and NA otherwise; unchanged and arrhythmic become NA. The tests
## and q-values are kept.
.noCurve <- function(category, ne, none, diff) {
    call <- as.character(category)
    held <- ne & !none
    call[held & call %in% c("unchanged", "arrhythmic")] <- NA
    gl <- held & call %in% c("gain", "loss")
    call[gl] <- ifelse(diff[gl] %in% TRUE, "change", NA)
    factor(call, .categories)
}

## Storey q-values with pi0 estimated from the p-value distribution
## (qvalue package), returned with attribute "pi0"; NAs are kept. When
## pi0 cannot be estimated (too few p-values above lambda, e.g. for small
## sets) pi0 = 1 is used, which is identical to Benjamini-Hochberg.
## With `family` (logical), the q-values are those of p[family], and the
## others are read off that family without joining it: the q-value
## function of the family, min over t >= p of pi0 m t / #{p_k <= t} (#173).
.qvalue <- function(p, family = NULL) {
    if (!is.null(family) && !all(family)) {
        qf <- .qvalue(p[family])
        q <- rep(NA_real_, length(p))
        q[family] <- qf
        pf <- p[family][!is.na(qf)]
        qs <- sort(qf[!is.na(qf)])
        pf <- sort(pf)
        i <- which(!family & !is.na(p))
        if (length(i) && length(pf)) {
            k <- findInterval(p[i], pf)
            j <- findInterval(p[i], pf, left.open = TRUE) + 1L
            q[i] <- pmin(
                1,
                ifelse(k > 0, attr(qf, "pi0") * length(pf) * p[i] / k, Inf),
                c(qs, Inf)[j]
            )
        }
        return(structure(q, pi0 = attr(qf, "pi0")))
    }
    q <- rep(NA_real_, length(p))
    ok <- !is.na(p)
    if (!any(ok)) {
        return(structure(q, pi0 = NA_real_))
    }
    if (sum(ok) < 2) {
        ## too few for qvalue's density estimate: Benjamini-Hochberg
        q[ok] <- p[ok]
        return(structure(q, pi0 = 1))
    }
    ## qvalue() stops where it cannot estimate pi0: an estimate at or
    ## below 0 (p-values that are all small) or its smoother over lambda
    ## failing (few p-values). Then pi0 = 1, the q-values of Benjamini and
    ## Hochberg
    fit <- tryCatch(qvalue::qvalue(p[ok]), error = \(e) {
        qvalue::qvalue(p[ok], pi0 = 1)
    })
    q[ok] <- fit$qvalues
    structure(q, pi0 = fit$pi0)
}

## Fit the full model once; return log2-scale coefficients (intercept on
## the log2 normalized-count scale), log2 normalized data and a test for
## contrasts.
## Covariance of the log2 coefficients per feature from the NB Fisher
## information, s2 * (X' W X)^-1 with W = w mu / (1 + phi * mu); s2 is the
## quasi-likelihood scale (1 for DESeq2), w prior weights. Returns
## features x p x p.
.nbVcov <- function(X, mu, disp, s2 = 1, nthreads = 1L, w = 1) {
    .infoInverse(X, w * mu / (1 + disp * mu), nthreads) * s2 / log(2)^2
}

## Inverses of all information matrices X' W_j X (features x p x p) for
## weights W (features x samples): W times the row-wise Kronecker products
## x_i (x) x_i (samples x p^2), i.e. Khatri-Rao, then a batched inverse;
## singular information (e.g. zero counts in a whole group) gives NA.
.infoInverse <- function(X, W, nthreads = 1L) {
    p <- ncol(X)
    info <- array(t(W %*% .rowKron(X)), c(p, p, nrow(W)))
    V <- aperm(.cholInverse(info, nthreads), c(3, 1, 2))
    dimnames(V) <- list(rownames(W), colnames(X), colnames(X))
    V
}

## Leverages of a negative binomial fit (features x samples): the diagonal
## of the hat matrix W^1/2 X (X' W X)^-1 X' W^1/2 at the working weights W.
## edgeR returned them up to version 4 (keep.unit.mat) and no longer does.
.nbLeverage <- function(X, mu, disp, nthreads = 1L, w = 1) {
    W <- w * mu / (1 + disp * mu)
    W * (matrix(.infoInverse(X, W, nthreads), nrow(W)) %*% t(.rowKron(X)))
}

## Working residuals and weights of a negative binomial fit (the last
## iteration of the iteratively reweighted least squares) on the log2
## scale: the residual variance is s2 / w and (X' W X)^-1 s2 the
## covariance of the coefficients, as in .nbVcov.
.nbWork <- function(y, mu, disp, pw = 1) {
    list(r = (y - mu) / mu / log(2), w = pw * mu / (1 + disp * mu) * log(2)^2)
}

## The noise of a group (`groupVariance`) is a factor of the variance of
## its libraries that all features share: a variance factor (limma,
## .groupWeights()) or a negative binomial dispersion (edgeR,
## .groupDispersion() of the residuals of .noiseFit()). It is the noise of
## a library around the curve it belongs to: the curve of its group, or,
## when individuals were sampled repeatedly, the own curve of its
## individual (#226). Around the group curves the factors held part of the
## variance between the individuals of a group, which belongs to the
## random part (`random$groupFactors`): with individuals of group A at 4
## times the variance of those of B and equal noise, the noise factors A
## over B were 2.2 to 3.2. The engines, rotationSets() and the library
## scores (.ownResiduals()) take the individuals' curves from here.

## The curves the noise is judged around when individuals were sampled
## repeatedly: the individual of each sample (id), the design D of an
## individual's curve, and nuis, the columns of X that stay beside the
## individuals' curves: the batch and trend columns and, with a random
## level per individual (D = 1), the curves of the groups.
.ownCurves <- function(X, id, D, individualEffect, gcols) {
    nuis <- grep("^(batch|trend)", colnames(X))
    if (identical(individualEffect, "level")) {
        nuis <- c(nuis, unlist(gcols$basis))
    }
    list(id = droplevels(as.factor(id)), D = D, nuis = nuis)
}

## The design with a curve per individual: a block D for each individual
## beside the columns N, without the columns that the others span (an
## individual with fewer samples than its curve has coefficients, a
## batch that is one individual). The attribute `beside` holds the
## indices of the columns of N that are kept.
## Of individuals that share fitted columns (a level per individual under
## the curve of its group, or batch columns beside their curves): the
## trace of the square of an individual's block of the residual
## projection over the trace of the block, from the design of all
## libraries without weights; NULL where nothing is shared and every
## block is a projection (1). The jackknife of .noiseGenome() needs it.
.ownBlockShare <- function(own, X) {
    N <- X[, own$nuis, drop = FALSE]
    if (!ncol(N)) {
        return(NULL)
    }
    Q <- qr.Q(qr(.ownDesign(own$D, own$id, N)))
    M <- diag(nrow(Q)) - tcrossprod(Q)
    vapply(
        levels(own$id),
        \(i) {
            u <- own$id == i
            sum(M[u, u]^2) / max(sum(diag(M)[u]), 1e-12)
        },
        numeric(1)
    )
}

.ownDesign <- function(D, id, N) {
    Xb <- cbind(do.call(cbind, lapply(levels(id), \(i) D * (id == i))), N)
    q <- qr(Xb)
    keep <- q$pivot[seq_len(q$rank)]
    nD <- ncol(Xb) - ncol(N)
    structure(Xb[, keep, drop = FALSE], beside = keep[keep > nD] - nD)
}

## The weight of each library by the noise of its group, for values on
## the log scale: the inverse of a variance factor per group that the
## features share (limma::arrayWeights(var.group = ), Liu et al. 2015),
## from the residuals around the design X, or with `own` (.ownCurves())
## around the individuals' own curves. A group whose libraries leave no
## residual there (all leverages 1) then has the geometric mean of the
## weights of the other groups; arrayWeights() gives it a weight that
## depends on how many libraries each group has. Judged by the design:
## missing values of single features are not looked at. Without a
## residual in any group arrayWeights() returns equal weights.
.groupWeights <- function(y, X, g, own = NULL) {
    if (is.null(own)) {
        return(limma::arrayWeights(y, X, var.group = g))
    }
    X <- .ownDesign(own$D, own$id, X[, own$nuis, drop = FALSE])
    aw <- limma::arrayWeights(y, X, var.group = g)
    full <- rowSums(qr.Q(qr(X))^2) > 1 - 1e-8
    none <- vapply(split(full, g, drop = TRUE), all, logical(1))
    if (any(none) && !all(none)) {
        lw <- vapply(split(log(aw), g, drop = TRUE), mean, numeric(1))
        aw[g %in% names(none)[none]] <- exp(mean(lw[!none]))
        ## as arrayWeights(): geometric mean 1 over the libraries
        aw <- aw / exp(mean(log(aw)))
    }
    aw
}

## The libraries of each individual and its own curve, of full rank
## (own: .ownCurves()).
.ownBlocks <- function(own) {
    lapply(levels(own$id), \(i) {
        s <- which(own$id == i)
        q <- qr(own$D[s, , drop = FALSE])
        list(s = s, D = own$D[s, q$pivot[seq_len(q$rank)], drop = FALSE])
    })
}

## The fitted means and leverages that the noise of the counts y is
## judged around: those of the edgeR fit qf (DGEList d, design X), or with
## `own` (.ownCurves()) of each individual's own curve: one negative
## binomial fit per individual, at the dispersion and prior weights of qf
## and with the columns beside the curves at the coefficients of qf (an
## offset), so that the cost grows with the number of individuals and not
## with its square. The leverages are those of the design with all
## curves and the columns beside them (.ownLeverage()); a library without
## a residual (leverage 1: its individual has as many coefficients as
## libraries, or it is the only library of its time) has NA and takes no
## part. The columns beside the curves keep the coefficients of qf, as
## they do for the individuals' curves of the fit (.individualCurves()):
## a batch that is partly one individual holds part of what that
## individual differs by.
.noiseFit <- function(qf, d, y, X, own, nthreads) {
    ## the dispersion edgeR fits with (see .edgeRParts())
    disp <- qf$dispersion / (qf$average.ql.dispersion %||% 1)
    w <- d$weights %||% 1
    if (is.null(own)) {
        mu <- qf$fitted.values
        return(list(mu = mu, h = .nbLeverage(X, mu, disp, nthreads, w)))
    }
    J <- nrow(y)
    n <- ncol(y)
    disp <- matrix(disp, J, n)
    w <- matrix(w, J, n)
    N <- X[, own$nuis, drop = FALSE]
    off <- matrix(edgeR::getOffset(d), J, n, byrow = TRUE) +
        qf$coefficients[, own$nuis, drop = FALSE] %*% t(N)
    blocks <- .ownBlocks(own)
    mu <- matrix(NA_real_, J, n)
    for (b in blocks) {
        mu[, b$s] <- edgeR::glmFit(
            y[, b$s, drop = FALSE],
            b$D,
            dispersion = disp[, b$s, drop = FALSE],
            offset = off[, b$s, drop = FALSE],
            weights = w[, b$s, drop = FALSE]
        )$fitted.values
    }
    beside <- if (ncol(N)) attr(.ownDesign(own$D, own$id, N), "beside")
    h <- .ownLeverage(
        blocks,
        N[, beside, drop = FALSE],
        w * mu / (1 + disp * mu),
        nthreads
    )
    h[which(h > 1 - 1e-6)] <- NA
    list(mu = mu, h = h)
}

## The leverages (features x samples) of the design with a block per
## individual (blocks: the samples s and the design D of each) beside the
## columns N, at the weights W: those of the blocks, plus those of N
## without what the block of each individual explains of it (the
## partitioned inverse: the information of the blocks is inverted one
## individual at a time, and that of N is one small matrix per feature).
## An individual without information on a feature (no counts: a singular
## block) has NA there and takes no part in that of N, and a column of N
## without information on a feature (it lives in a group without counts)
## adds nothing there. Two passes over the individuals, so that only the
## part of one individual is held.
.ownLeverage <- function(blocks, N, W, nthreads) {
    J <- nrow(W)
    q <- ncol(N)
    ## columns of length 1: the leverages do not depend on their units,
    ## and neither may the judgement of what has no information
    N <- sweep(N, 2L, sqrt(colSums(N^2)), `/`)
    ## of one individual: the leverages of its block, and N around its
    ## curve (features x its samples x q)
    part <- function(b) {
        Wb <- W[, b$s, drop = FALSE]
        V <- .infoInverse(b$D, Wb, nthreads)
        r <- ncol(b$D)
        Nt <- vapply(
            seq_len(q),
            \(k) {
                nk <- rep(N[b$s, k], each = J)
                sc <- (Wb * nk) %*% b$D
                cf <- vapply(
                    seq_len(r),
                    \(a) rowSums(matrix(V[, a, ], J) * sc),
                    numeric(J)
                )
                nk - matrix(cf, J) %*% t(b$D)
            },
            matrix(0, J, length(b$s))
        )
        Nt <- array(Nt, c(J, length(b$s), q))
        Nt[!is.finite(rowSums(matrix(V, J))), , ] <- 0
        list(h = Wb * (matrix(V, J) %*% t(.rowKron(b$D))), Nt = Nt, W = Wb)
    }
    h <- matrix(NA_real_, J, ncol(W))
    if (q == 0L) {
        for (b in blocks) {
            h[, b$s] <- part(b)$h
        }
        return(h)
    }
    kl <- cbind(rep(seq_len(q), q), rep(seq_len(q), each = q))
    cross <- function(p) {
        vapply(
            seq_len(nrow(kl)),
            \(e) {
                rowSums(
                    p$W *
                        matrix(p$Nt[,, kl[e, 1]], J) *
                        matrix(p$Nt[,, kl[e, 2]], J)
                )
            },
            numeric(J)
        ) |>
            matrix(nrow = J)
    }
    B <- Reduce(`+`, lapply(blocks, \(b) cross(part(b))))
    ## a column without information has a zero row and column in B: 1 on
    ## its diagonal keeps the inverse of the others
    dg <- 1L + (q + 1L) * (seq_len(q) - 1L)
    B[, dg] <- replace(
        B[, dg],
        B[, dg] < 1e-10 * rowSums(B[, dg, drop = FALSE]),
        1
    )
    Bi <- t(matrix(.cholInverse(array(t(B), c(q, q, J)), nthreads), q * q))
    for (b in blocks) {
        p <- part(b)
        add <- vapply(
            seq_along(b$s),
            \(t) rowSums(.rowKron(matrix(p$Nt[, t, ], J)) * Bi),
            numeric(J)
        )
        h[, b$s] <- p$h + p$W * replace(add, !is.finite(add), 0)
    }
    h
}

## One NB dispersion for a group, shared by all features (in the spirit of
## Liu et al. 2015 and You et al. 2023, voomQWB, on the NB scale): the phi
## at which the mean squared Pearson residual (y - mu)^2 / (1 - h) / (mu +
## phi mu^2) is 1. Residuals beyond their 99.5% quantile at phi = 0.1 are
## winsorised against outliers. NA for a group without a residual.
.groupDispersion <- function(r2, mu) {
    ok <- is.finite(r2) & mu > 0
    if (!any(ok)) {
        return(NA_real_)
    }
    r2 <- r2[ok]
    mu <- mu[ok]
    cap <- stats::quantile(r2 / (mu + 0.1 * mu^2), 0.995)
    f <- function(p) {
        mean(pmin(
            r2 / (mu + p * mu^2),
            cap * (mu + 0.1 * mu^2) / (mu + p * mu^2)
        )) -
            1
    }
    if (f(1e-6) <= 0) {
        return(1e-6)
    }
    stats::uniroot(f, c(1e-6, 100), extendInt = "downX")$root
}

## The noise of each group in each feature (#56), from the residuals the
## noise factors are made of. r2: the squared residuals around the curves
## the noise is judged around (the individuals' own curves, .ownCurves(),
## or the curves of the groups), over the variance the fit expects of them
## (limma: 1; edgeR: the variance function at the dispersion the groups
## share); h: their leverages (features x samples). A squared residual has
## the expectation 1 - h times the variance of its group, so the variance
## of a group in a feature is the sum of r2 over its libraries by the sum
## of 1 - h, its degrees of freedom (`s2` and `df`, features x groups). NA
## (no observation, or no residual: leverage 1) takes no part, and a
## group with fewer than two degrees of freedom has no variance (fewer
## than 2 - 1e-4: the leverages of a count fit are known to its
## convergence). One degree of freedom is one contrast of the libraries:
## the log of its square has the variance trigamma(1 / 2) = 4.9, and in
## a group without replicates it is the lack of fit of the curve.
## Without a feature that has a variance in both groups of the pair
## there is no `genome`.
## `genome`: the statement for all features together, and by quarter of
## the abundance with 40 features or more (.noiseGenome()). unit: what was
## sampled independently, a library or an individual sampled repeatedly;
## block: for individuals that share fitted columns, .ownBlockShare();
## tiny: the sum of squares below which the residuals of a group are the
## rounding of a fit that meets its values exactly (per feature, or one
## number).
.noiseGroups <- function(
    r2,
    h,
    g,
    unit,
    abundance,
    block = NULL,
    tiny = 0
) {
    J <- nrow(r2)
    lost <- matrix(1 - h, J, ncol(r2))
    use <- is.finite(r2) & is.finite(lost) & lost > 1e-6
    r2 <- replace(r2, !use, 0)
    lost <- replace(lost, !use, 0)
    ## sums over the libraries of each level of f (features x levels)
    by <- \(x, f) {
        vapply(
            levels(f),
            \(l) rowSums(x[, f == l, drop = FALSE]),
            numeric(J)
        ) |>
            matrix(nrow = J, dimnames = list(NULL, levels(f)))
    }
    ss <- by(r2, g)
    df <- by(lost, g)
    s2 <- ss / df
    ## two residual degrees of freedom, and residuals beyond rounding
    s2[df < 2 - 1e-4 | ss <= tiny] <- NA
    okf <- is.finite(abundance)
    sets <- list(all = okf)
    if (sum(okf) >= 40L) {
        ## quarters by rank, ties in the order of the features
        bin <- rep(NA_integer_, J)
        bin[okf] <- ceiling(
            rank(abundance[okf], ties.method = "first") * 4 / sum(okf)
        )
        sets <- c(
            sets,
            lapply(c(q1 = 1L, q2 = 2L, q3 = 3L, q4 = 4L), \(b) {
                okf & bin == b
            })
        )
    }
    unit <- droplevels(factor(unit)[g %in% levels(g)[1:2]])
    pair <- g %in% levels(g)[1:2]
    ## what a unit adds to the variance of the sum of squares of its
    ## group, over twice the squared variance: the trace of the square
    ## of its block M of the residual projection. A library: (1 - h)^2.
    ## An individual with its own curve and nothing fitted beside: M is
    ## a projection, so its degrees of freedom d_u. Individuals that
    ## share fitted columns: the share `block` of d_u.
    dfU <- by(lost[, pair, drop = FALSE], unit)
    single <- as.vector(table(unit)) == 1L
    qU <- dfU
    if (!is.null(block)) {
        qU <- sweep(dfU, 2L, block[levels(unit)], `*`)
    }
    qU[, single] <- dfU[, single]^2
    genome <- .noiseGenome(
        ss[, 1:2, drop = FALSE],
        df[, 1:2, drop = FALSE],
        by(r2[, pair, drop = FALSE], unit),
        dfU,
        qU,
        match(g[pair][match(levels(unit), unit)], levels(g)),
        sets,
        abundance,
        tiny
    )
    list(s2 = s2, df = df, genome = genome)
}

## What the jackknife over the units of a group sees of the variance of
## its residual variance s2. With d the residual degrees of freedom of
## the group, d_u those of unit u and q_u the trace of the square of its
## block of the residual projection (qU of .noiseGroups(): (1 - h)^2 of a
## library, d_u of an individual with its own curve, which is independent
## of the others), the sum over the units of the squared changes of s2
## when a unit is left out has, with Gaussian residuals, the expectation
## 2 sigma^4 sum_u (q_u - d_u^2 / d) / (d - d_u)^2 (`around`), where the
## variance of s2 is 2 sigma^4 / d: for n libraries of equal leverage
## (d - 1) / (n - 1) of it after the factor (n - 1) / n, for individuals
## of equal size all of it. The jackknife is taken around the mean of
## the delete-one variances, which takes `centre` / n off: nothing for
## units of equal size, and exactly for individuals with their own
## curves of any sizes; to first order for libraries of unequal
## leverage (within 1% of 200,000 draws in designs with 1 to 4 libraries
## per time). Returns the sum, without 2 sigma^4 and (n - 1) / n.
.jackknifeSeen <- function(dU, qU, d = sum(dU)) {
    b <- 1 / (d - dU)
    B <- sum(b * dU)
    ## around the variance of all units
    around <- sum(b^2 * (qU - dU^2 / d))
    ## and what their mean takes of it
    centre <- mean(b) * B + sum(b * (b - mean(b)) * qU) - B^2 / d
    around - centre / length(dU)
}

## The difference in noise between the two groups over a set of features
## (#56): the mean over the features of the log2 ratio of the variance of
## the second group to that of the first, each ratio less the mean of the
## log2 of an F ratio on its degrees of freedom (digamma(d / 2) -
## log(d / 2) per variance), so that equal noise gives 0 whatever the
## degrees of freedom. The features of a library share what makes it
## noisy, so the 95% interval rests on the units and not on the features:
## the jackknife that leaves out one unit of a group at a time (the sums
## of squares ssU and degrees of freedom dfU of the units, features x
## units, taken from those of their group, gu), with the degrees of
## freedom of Welch for the two groups. The jackknife of a group is
## corrected for what is known of it with Gaussian residuals (the
## delete-one jackknife of a regression is biased by the leverages:
## Hinkley 1977, doi:10.1080/00401706.1977.10489550; Wu 1986,
## doi:10.1214/aos/1176350142): its variance is divided by the share of
## the variance of s2 that it sees (.jackknifeSeen()), and multiplied by
## what the log of s2 varies more than s2 itself, trigamma(d / 2) for
## 2 / d (d, d_u and q_u the means over the features of the set). Its
## degrees of freedom are the units less one or d, whichever is less.
## The dependence between the features, which the jackknife is there
## for, is left as it finds it. Both corrections take the sum of squares
## of a group for a chi-square on d degrees of freedom: exact where the
## block of the group in the residual projection is a projection, near
## it with columns fitted across the groups (a batch) and with libraries
## of unequal leverage. A group of one unit with residuals has no
## interval, and neither has a set in which some unit, left out, takes
## the ratio from more than half of the features it has residuals in (a
## group with two residual degrees of freedom: 7 libraries and 5
## coefficients). sets: named list of logical vectors over the features;
## tiny: as in .noiseGroups(). NULL without a feature that has a ratio.
.noiseGenome <- function(
    ss,
    df,
    ssU,
    dfU,
    qU,
    gu,
    sets,
    abundance,
    tiny = 0
) {
    shift <- \(d) (digamma(d / 2) - log(d / 2)) / log(2)
    ## the log2 ratio of every feature that has a variance in both
    ## groups
    ratio <- function(ss, df) {
        v <- rep(NA_real_, nrow(ss))
        ok <- rowSums(df < 2 - 1e-4 | ss <= tiny) == 0
        v[ok] <- log2(ss[ok, 2L] / df[ok, 2L]) -
            shift(df[ok, 2L]) -
            log2(ss[ok, 1L] / df[ok, 1L]) +
            shift(df[ok, 1L])
        v
    }
    full <- ratio(ss, df)
    if (!any(is.finite(full))) {
        return(NULL)
    }
    ## without each unit in turn
    less <- vapply(
        seq_along(gu),
        \(u) {
            k <- gu[u]
            ss[, k] <- ss[, k] - ssU[, u]
            df[, k] <- df[, k] - dfU[, u]
            ratio(ss, df)
        },
        numeric(nrow(ss))
    ) |>
        matrix(nrow = nrow(ss))
    out <- lapply(sets, \(f) {
        f <- f & is.finite(full)
        if (!any(f)) {
            return(c(
                features = 0,
                abundance = NA,
                noiseDiff = NA,
                noiseDiffLower = NA,
                noiseDiffUpper = NA
            ))
        }
        est <- mean(full[f])
        ## what leaving a unit out changes, within each feature that
        ## keeps a ratio without it
        th <- colMeans(less[f, , drop = FALSE] - full[f], na.rm = TRUE)
        ## of the features a unit has residuals in, the share that
        ## keeps a ratio without it
        part <- dfU[f, , drop = FALSE] > 1e-4
        kept <- colSums(is.finite(less[f, , drop = FALSE]) & part) /
            pmax(colSums(part), 1)
        d <- colMeans(df[f, , drop = FALSE])
        dU <- colMeans(dfU[f, , drop = FALSE])
        qm <- colMeans(qU[f, , drop = FALSE])
        ## the units that have residuals
        has <- dU > 1e-4
        n <- tabulate(gu[has], 2L)
        v <- vapply(
            1:2,
            \(k) {
                x <- th[has & gu == k]
                (n[k] - 1) / n[k] * sum((x - mean(x))^2)
            },
            numeric(1)
        )
        seen <- vapply(
            1:2,
            \(k) {
                u <- has & gu == k
                (n[k] - 1) / n[k] * .jackknifeSeen(dU[u], qm[u], d[k])
            },
            numeric(1)
        )
        ## (the correction is that of the variance itself, carried to
        ## its log by the delta method: with two units of two degrees of
        ## freedom each the interval is about a quarter too wide, and
        ## less with more)
        v <- v / (d * seen) * (d / 2) * trigamma(d / 2)
        half <- NA_real_
        if (
            all(n >= 2L) &&
                all(kept[has] >= 0.5) &&
                is.finite(sum(v)) &&
                all(seen > 0)
        ) {
            half <- 0
            if (sum(v) > 0) {
                nu <- sum(v)^2 / sum(v^2 / pmin(n - 1, d))
                half <- stats::qt(0.975, nu) * sqrt(sum(v))
            }
        }
        c(
            features = sum(f),
            abundance = mean(abundance[f]),
            noiseDiff = est,
            noiseDiffLower = est - half,
            noiseDiffUpper = est + half
        )
    })
    S4Vectors::DataFrame(do.call(rbind, out), row.names = names(sets))
}

## The noise of the groups in a limma fit (.noiseGroups()). Around the
## curves of the groups: the residuals r of the fit and its leverages (Vu:
## the inverse information without the scale, features x p x p; ow: the
## weights). Around the individuals' own curves (own, .ownCurves()): least
## squares without weights on the design with all these curves (the
## design of the noise factors, .groupWeights(), which weight the groups;
## a weight per group would be estimated from the noise that is compared).
## With missing values the leverages are those of each feature on its
## observed libraries (.ownLeverage()).
.limmaNoise <- function(y, X, g, own, r, Vu, ow, nthreads) {
    J <- nrow(y)
    obs <- !is.na(y)
    if (is.null(own)) {
        h <- ow * (matrix(Vu, J) %*% t(.rowKron(X)))
        unit <- seq_len(ncol(y))
    } else {
        N <- X[, own$nuis, drop = FALSE]
        Xo <- .ownDesign(own$D, own$id, N)
        if (all(obs)) {
            q <- qr(Xo)
            r <- t(qr.resid(q, t(y)))
            h <- rep(rowSums(qr.Q(q)^2), each = J)
        } else {
            cf <- .muffle(limma::lmFit(y, Xo), "Partial NA coefficients")
            cf <- cf$coefficients
            r <- y - replace(cf, is.na(cf), 0) %*% t(Xo)
            h <- .ownLeverage(
                .ownBlocks(own),
                N[, attr(Xo, "beside"), drop = FALSE],
                obs * 1,
                nthreads
            )
        }
        unit <- own$id
    }
    .noiseGroups(
        replace(r^2, !obs, NA),
        h,
        g,
        unit,
        rowMeans(y, na.rm = TRUE),
        block = if (!is.null(own)) .ownBlockShare(own, X),
        tiny = 1e-20 * rowSums(y^2, na.rm = TRUE)
    )
}

## The difference in noise between the groups of the pair in each feature
## (#56): the log2 ratio of the variance of the second group to that of
## the first (noise: .noiseGroups()), each moderated over the features as
## limma moderates a residual variance (limma::squeezeVar(): a scaled
## inverse chi-square prior, Smyth 2004), with a 95% interval. Given the
## data the variance of a group is its moderated variance times d over a
## chi-square on d degrees of freedom, d its own plus the prior ones, so
## the ratio is that of the moderated variances times an F on the degrees
## of freedom of the first and of the second group. The prior ratio is
## itself estimated, with the uncertainty of the statement for the genome
## (the half-width of its interval, .noiseGenome()); a feature takes it in
## the share that its ratio rests on the prior (the prior degrees of
## freedom in d, averaged over the two groups), added in quadrature: where
## the features share one variance the interval of a feature is that of
## the genome and not a point, and where the genome has no interval a
## feature that rests on the prior has none. An estimate with an
## interval, and no test: the variance of one feature rests on few
## degrees of freedom. n: the rows of the result; without `noise` all NA.
.noiseDiff <- function(noise, n) {
    out <- data.frame(
        noiseDiff = rep(NA_real_, n),
        noiseDiffLower = NA_real_,
        noiseDiffUpper = NA_real_
    )
    if (is.null(noise)) {
        return(out)
    }
    ## the two priors are learnt from the same features, those with a
    ## ratio: a feature with a noise in one group only (silent in the
    ## other) would pull the ratio of all the others
    s2 <- noise$s2[, 1:2, drop = FALSE]
    ok <- rowSums(is.finite(s2) & s2 > 0) == 2L
    post <- lapply(1:2, \(k) {
        v <- s2[, k]
        d <- noise$df[, k]
        prior <- 0
        ## the prior needs features to be learnt from
        if (sum(ok) >= 3L) {
            ## limma's estimator for unequal degrees of freedom in every
            ## fit (legacy = FALSE, as edgeR::glmQLFit()). By default
            ## squeezeVar() takes another one where the degrees of freedom
            ## are identical; sums of leverages are equal up to rounding
            ## only, so the default would choose by their last bit
            sq <- limma::squeezeVar(v[ok], d[ok], legacy = FALSE)
            v[ok] <- sq$var.post
            prior <- sq$df.prior
        }
        list(
            v = replace(v, !ok, NA),
            d = d + prior,
            share = if (is.finite(prior)) prior / (d + prior) else 1
        )
    })
    a <- post[[1L]]
    b <- post[[2L]]
    ## without an interval for the genome (a group of one unit, or of
    ## two residual degrees of freedom) only a feature that takes nothing
    ## from the prior has an interval
    share <- (a$share + b$share) / 2
    half <- NA_real_
    if (!is.null(noise$genome)) {
        half <- diff(unlist(noise$genome["all", 4:5])) / 2
    }
    half <- ifelse(share > 0, half * share, 0)
    ok <- is.finite(a$v) & is.finite(b$v)
    out$noiseDiff[ok] <- log2(b$v[ok] / a$v[ok])
    half <- rep_len(half, n)[ok]
    out$noiseDiffLower[ok] <- out$noiseDiff[ok] -
        sqrt(log2(stats::qf(0.025, a$d[ok], b$d[ok]))^2 + half^2)
    out$noiseDiffUpper[ok] <- out$noiseDiff[ok] +
        sqrt(log2(stats::qf(0.975, a$d[ok], b$d[ok]))^2 + half^2)
    out
}

## Features found in one group of the contrast pair only (the reference
## and the group of column 2 of X): a group without counts, or without
## observations, is not expressed there. n: features x samples.
.absentGroup <- function(n, X, g) {
    none <- function(i) rowSums(n[, i, drop = FALSE]) == 0
    xor(none(g == levels(g)[1]), none(X[, 2] == 1))
}

.engine <- function(
    engine,
    y,
    X,
    nthreads = 1L,
    g = NULL,
    groupVariance = FALSE,
    family = NULL,
    own = NULL
) {
    if (engine == "limma") {
        return(.limmaEngine(y, X, nthreads, g, groupVariance, own))
    }
    if (engine == "edgeR") {
        return(.edgeREngine(y, X, nthreads, g, groupVariance, family, own))
    }
    .deseq2Engine(y, X, nthreads, g)
}

## The fit of .engine() for counts with edgeR (quasi-likelihood), with one
## negative binomial dispersion per group when `groupVariance`. With
## `family` (logical over the rows of y) the rows outside it are passengers
## (#173): the rows of the family are fitted alone, and the passengers with
## the library sizes, normalisation factors, NB dispersion and group factors
## of that fit, so that they move nothing of the family's. own: the
## individuals' curves the noise of a group is judged around
## (.ownCurves()).
.edgeREngine <- function(
    y,
    X,
    nthreads = 1L,
    g = NULL,
    groupVariance = FALSE,
    family = NULL,
    own = NULL
) {
    yAll <- y
    if (!is.null(family)) {
        y <- y[family, , drop = FALSE]
    }
    d <- edgeR::normLibSizes(edgeR::DGEList(y))
    ## edgeR >= 4 estimates the quasi-likelihood dispersion itself
    qf <- edgeR::glmQLFit(d, X)
    gf <- noise <- NULL
    if (groupVariance) {
        ## one NB dispersion per group, shared by all features: edgeR's pooled
        ## dispersion times group ratios from the
        ## squared Pearson residuals against their expectation 1 - leverage,
        ## refitted until they change by less than 1%. Equal groups give the
        ## pooled fit. edgeR caps dispersions at 4: the excess of a larger one
        ## goes into prior weights, which give the same variance at the
        ## fitted means. The residuals are those of .noiseFit(): around the
        ## individuals' own curves where there are such.
        base <- qf$dispersion
        rho <- NULL
        for (it in seq_len(10)) {
            mu <- qf$fitted.values
            nf <- .noiseFit(qf, d, y, X, own, nthreads)
            r2 <- (y - nf$mu)^2 / pmax(1 - nf$h, 1e-3)
            f <- vapply(
                levels(g),
                \(l) .groupDispersion(r2[, g == l], nf$mu[, g == l]),
                1
            )
            ## a group without a residual takes the mean of the others
            f[is.na(f)] <- if (all(is.na(f))) {
                1
            } else {
                exp(mean(log(f), na.rm = TRUE))
            }
            f <- f / exp(mean(log(f[g])))
            if (!is.null(rho) && max(abs(log(f / rho))) < 0.01) {
                break
            }
            rho <- f
            D <- matrix(base, nrow(y), ncol(y)) * rep(rho[g], each = nrow(y))
            Dc <- pmin(D, 4)
            d$weights <- ifelse(
                D > 4 & mu > 0,
                (mu + Dc * mu^2) / (mu + D * mu^2),
                1
            )
            qf <- edgeR::glmQLFit(d, X, dispersion = Dc)
        }
        gf <- stats::setNames(stats::median(base) * rho, levels(g))
        ## the noise of each group in each feature (#56): the residuals
        ## of the last pass, over the variance at the dispersion the
        ## groups share
        if (nlevels(g) > 1L) {
            ## a count of zero fitted by zero is no residual (the rule of
            ## edgeR::glmQLFit() for its residual degrees of freedom)
            r2n <- (y - nf$mu)^2 / (nf$mu + base * nf$mu^2)
            r2n[y < 1e-4 & nf$mu < 1e-4] <- NA
            noise <- .noiseGroups(
                r2n,
                nf$h,
                g,
                if (is.null(own)) seq_len(ncol(y)) else own$id,
                edgeR::aveLogCPM(d),
                block = if (!is.null(own)) .ownBlockShare(own, X),
                tiny = 1e-10
            )
        }
    }
    ## residual + prior df of the quasi-likelihood variances
    out <- .edgeRParts(
        qf,
        d,
        y,
        X,
        nthreads,
        edgeR::glmQLFTest(qf, coef = 2)$df.total
    )
    if (!is.null(family)) {
        pa <- .edgeRPassengers(
            yAll[!family, , drop = FALSE],
            y,
            d,
            qf,
            X,
            g,
            nthreads,
            if (groupVariance) base * rho
        )
        out <- .joinRows(out, pa, family)
        ## the passengers have no part in the noise of the family
        if (!is.null(noise)) {
            noise[c("s2", "df")] <- lapply(noise[c("s2", "df")], \(m) {
                z <- matrix(NA_real_, length(family), ncol(m))
                z[family, ] <- m
                z
            })
        }
    }
    coef <- out$coef
    V <- out$vcov
    df <- out$df
    return(list(
        coef = coef,
        logNorm = out$logNorm,
        groupFactors = gf,
        noise = noise,
        df = df,
        vcov = V,
        work = out$work,
        family = family,
        absent = .absentGroup(yAll, X, g),
        ## Wald F-tests on the coefficients and V with the quasi-likelihood
        ## df, as for random individuals and the mash inputs. edgeR's QL F
        ## test (a deviance ratio) was anti-conservative on sparse features:
        ## near-separated coefficients (SE up to 1e9) gave 34% of null
        ## p-values below 0.01 among features with more than 75% zeros
        test = \(L) .waldTest(coef, V, df, L, nthreads)
    ))
}

## Coefficients (log2 CPM), log CPM, covariances, working quantities and
## df of an edgeR quasi-likelihood fit qf of counts y (DGEList d).
.edgeRParts <- function(qf, d, y, X, nthreads, df) {
    pw <- d$weights %||% 1
    coef <- qf$coefficients / log(2)
    coef[, 1] <- coef[, 1] + log2(1e6)
    ## edgeR >= 4 fits with dispersion / average.ql.dispersion, which
    ## s2.post is relative to, but reports the unscaled dispersion
    disp <- qf$dispersion / (qf$average.ql.dispersion %||% 1)
    list(
        coef = coef,
        logNorm = edgeR::cpm(d, log = TRUE),
        df = df,
        vcov = .nbVcov(X, qf$fitted.values, disp, qf$s2.post, nthreads, pw),
        work = .nbWork(y, qf$fitted.values, disp, pw)
    )
}

## The passengers `add` of an edgeR fit qf of the counts y (DGEList d): one
## fit of y and add with the library sizes, normalisation factors and NB
## dispersion of qf (`D`: the dispersion of each group, with
## groupVariance; the excess above 4 goes into weights, as in the fit of
## y), of which the rows of add are taken. edgeR sets the average
## quasi-likelihood dispersion and the prior of the quasi-likelihood
## variances from the rows it is given, so those of the passengers are of
## this joint fit; the rows of y are not used. Returns .edgeRParts() of
## the passengers.
.edgeRPassengers <- function(add, y, d, qf, X, g, nthreads, D = NULL) {
    du <- edgeR::DGEList(
        rbind(y, add),
        lib.size = d$samples$lib.size,
        norm.factors = d$samples$norm.factors
    )
    a <- nrow(y) + seq_len(nrow(add))
    disp <- qf$dispersion
    if (!is.null(D)) {
        Dm <- matrix(D[g], nrow(du), ncol(du), byrow = TRUE)
        disp <- pmin(Dm, 4)
        du$weights <- rbind(
            d$weights %||% matrix(1, nrow(y), ncol(y)),
            matrix(1, nrow(add), ncol(y))
        )
    }
    qu <- edgeR::glmQLFit(du, X, dispersion = disp)
    if (!is.null(D) && any(D > 4)) {
        ## the weights of the passengers at their fitted means, as the
        ## family's are at theirs
        mu <- qu$fitted.values[a, , drop = FALSE]
        du$weights[a, ] <- ifelse(
            Dm[a, ] > 4 & mu > 0,
            (mu + disp[a, ] * mu^2) / (mu + Dm[a, ] * mu^2),
            1
        )
        qu <- edgeR::glmQLFit(du, X, dispersion = disp)
    }
    ## as glmQLFTest(): prior + adjusted residual df, at most their sum
    dp <- qu$df.prior
    if (length(dp) > 1L) {
        dp <- dp[a]
    }
    df <- pmin(dp + qu$df.residual.adj[a], sum(qu$df.residual))
    qa <- qu
    for (v in c("coefficients", "fitted.values")) {
        qa[[v]] <- qu[[v]][a, , drop = FALSE]
    }
    qa$s2.post <- qu$s2.post[a]
    if (is.matrix(disp)) {
        qa$dispersion <- disp[a, , drop = FALSE]
    }
    .edgeRParts(qa, du[a, ], add, X, nthreads, df)
}

## The rows of a (family) and b (the others) back in the order of
## `family`: vectors, matrices and arrays by their first dimension, lists
## element by element; each row keeps its name.
.joinRows <- function(a, b, family) {
    if (is.list(a)) {
        return(Map(\(x, z) .joinRows(x, z, family), a, b))
    }
    nm <- function(x, y) {
        if (is.null(x)) {
            return(NULL)
        }
        out <- character(length(family))
        out[family] <- x
        out[!family] <- y %||% ""
        out
    }
    if (is.null(dim(a))) {
        z <- rep(NA_real_, length(family))
        z[family] <- a
        z[!family] <- b
        names(z) <- nm(names(a), names(b))
        return(z)
    }
    z <- array(NA_real_, c(length(family), dim(a)[-1]))
    i <- rep(list(TRUE), length(dim(a)) - 1L)
    z <- do.call(`[<-`, c(list(z, family), i, list(value = a)))
    z <- do.call(`[<-`, c(list(z, !family), i, list(value = b)))
    dn <- dimnames(a)
    if (!is.null(dn)) {
        dimnames(z) <- c(list(nm(dn[[1]], dimnames(b)[[1]])), dn[-1])
    }
    z
}

## The rows of the family of a fit (#173; all rows without one), for what
## is learnt from the features together: the mash prior, the outliers.
.familyRows <- function(fit) {
    fam <- fit$family
    if (is.null(fam)) {
        return(fit)
    }
    fit$coef <- fit$coef[fam, , drop = FALSE]
    fit$vcov <- fit$vcov[fam, , , drop = FALSE]
    fit$logNorm <- fit$logNorm[fam, , drop = FALSE]
    if (length(fit$df) > 1L) {
        fit$df <- fit$df[fam]
    }
    fit$family <- NULL
    fit
}

## The results of .mashJoint() on the family rows, with NA rows for the
## passengers (rows outside `family`; rn: the names of all rows).
.padMash <- function(ms, family, rn) {
    pad <- function(x) {
        if (is.null(dim(x))) {
            z <- rep(NA_real_, length(family))
            z[family] <- x
        } else {
            z <- matrix(
                NA_real_,
                length(family),
                ncol(x),
                dimnames = list(rn, colnames(x))
            )
            z[family, ] <- x
        }
        z
    }
    for (v in c("prob", "l2Shrunk", "lfsr", "dGrid")) {
        ms[[v]] <- pad(ms[[v]])
    }
    for (v in c("lfsr", "exceed", "posteriorDiff")) {
        ms$mash[[v]] <- pad(ms$mash[[v]])
    }
    ms
}

## The fit of .engine() for counts with DESeq2. Its degrees of freedom are
## the residual ones of the design (samples minus coefficients), as
## DESeq2::nbinomWaldTest(useT = TRUE) takes them for its t statistics,
## and its tests the Wald F-tests of the other engines on them (#217): the
## dispersions are estimated, and chi-square likelihood ratio tests gave
## 399 false calls of method = "test" over 12 real null splits where the
## Wald F-tests give 3. A group without reads counts as not expressed
## (`absent`), as with edgeR, and has no estimable curve: see `muV`.
.deseq2Engine <- function(y, X, nthreads = 1L, g = NULL) {
    storage.mode(y) <- "integer"
    dds <- DESeq2::DESeqDataSetFromMatrix(
        y,
        S4Vectors::DataFrame(sample = seq_len(ncol(y))),
        ~1
    )
    dds <- DESeq2::estimateSizeFactors(dds)
    dds <- DESeq2::estimateDispersions(dds, modelMatrix = X, quiet = TRUE)
    full <- DESeq2::nbinomWaldTest(dds, modelMatrix = X, quiet = TRUE)
    coef <- stats::coef(full)
    colnames(coef) <- colnames(X)
    mu <- SummarizedExperiment::assay(full, "mu")
    ## DESeq2 keeps its fitted means off zero, which gives a group without
    ## any read of a feature a level and a flat curve with finite standard
    ## errors (1.1 log2 for the curve in a simulated design of 18 samples
    ## per group). Such a group holds no information on either: for the
    ## covariance its means are next to zero, as a fit without that floor
    ## has them (edgeR), so that its curve is not estimable (.estimable())
    muV <- mu
    for (l in levels(g)) {
        i <- g == l
        muV[rowSums(y[, i, drop = FALSE]) == 0, i] <- 1e-8
    }
    V <- .nbVcov(X, muV, DESeq2::dispersions(full))
    df <- rep(as.numeric(ncol(y) - ncol(X)), nrow(y))
    list(
        coef = coef,
        vcov = V,
        df = df,
        work = .nbWork(y, mu, DESeq2::dispersions(full)),
        logNorm = log2(DESeq2::counts(dds, normalized = TRUE) + 1),
        absent = .absentGroup(y, X, g),
        test = \(L) .waldTest(coef, V, df, L, nthreads)
    )
}

## Log-scale data (qPCR, microarrays, log-transformed abundances), NA for
## missing or not detected: least squares per feature on its observed
## samples (limma::lmFit) with empirical Bayes variances (limma::eBayes).
## Covariances s2 (X_j' X_j)^-1 use each feature's observed rows; columns
## without observations (a group with none), or aliased with others on
## them (the level of the group of the pair where the reference has none),
## are NA and the rest is inverted on its own.
## Tests are F-tests of the contrasts on these covariances with the
## moderated degrees of freedom. A group without observations counts as
## not expressed (`absent`), the analogue of a group without reads.
## Evaluates `expr` and muffles the warnings whose message matches `pattern`
.muffle <- function(expr, pattern) {
    withCallingHandlers(expr, warning = \(w) {
        if (grepl(pattern, conditionMessage(w))) invokeRestart("muffleWarning")
    })
}

## The diagonals of the slices of a p x p x J array (a matrix per
## feature), as a J x p matrix: one index in place of a loop over the
## slices
.sliceDiag <- function(A) {
    p <- dim(A)[1L]
    J <- dim(A)[3L]
    k <- rep(seq_len(p), each = J)
    matrix(A[cbind(k, k, rep(seq_len(J), p))], J, p)
}

.limmaEngine <- function(
    y,
    X,
    nthreads = 1L,
    g = NULL,
    groupVariance = FALSE,
    own = NULL
) {
    p <- ncol(X)
    obs <- !is.na(y)
    ## one variance factor per group
    aw <- if (groupVariance) {
        .groupWeights(y, X, g, own)
    } else {
        rep(1, ncol(y))
    }
    ## a group without observations gives NA coefficients; only that
    ## warning of lmFit is muffled
    lf <- .muffle(limma::lmFit(y, X, weights = aw), "Partial NA coefficients")
    ow <- obs * rep(aw, each = nrow(y))
    eb <- limma::eBayes(lf)
    info <- array(t(ow %*% .rowKron(X)), c(p, p, nrow(y)))
    ## columns not estimable for a feature: without observations (zero
    ## diagonal) or spanned by the others on its observed samples, which
    ## the pivoted QR of lmFit sets to NA (the later of aliased columns:
    ## `group`, not the intercept, where the reference has none). Their
    ## rows and columns are zeroed and their diagonal set to 1
    none <- .sliceDiag(info) == 0 | is.na(lf$coefficients)
    off <- none[, rep(seq_len(p), p)] | none[, rep(seq_len(p), each = p)]
    info[t(off)] <- 0
    ij <- which(none, arr.ind = TRUE)
    info[cbind(ij[, 2], ij[, 2], ij[, 1])] <- 1
    V <- .cholInverse(info, nthreads)
    if (any(bad <- is.na(V[1L, 1L, ]))) {
        warning(
            sum(bad),
            " features have a singular information matrix ",
            "on their observed samples and no tests",
            call. = FALSE
        )
    }
    Vu <- aperm(V, c(3, 1, 2))
    V <- Vu * eb$s2.post
    V[off] <- NA
    dimnames(V) <- list(rownames(y), colnames(X), colnames(X))
    coef <- lf$coefficients
    ## for contrasts: zeros in place of NAs, which then stay out of them
    coef0 <- replace(coef, is.na(coef), 0)
    V0 <- replace(V, is.na(V), 0)
    r <- replace(y - coef0 %*% t(X), !obs, 0)
    list(
        coef = coef,
        logNorm = y,
        df = eb$df.total,
        vcov = V,
        groupFactors = if (groupVariance) {
            stats::setNames(1 / aw[match(levels(g), g)], levels(g))
        },
        noise = if (groupVariance && nlevels(g) > 1L) {
            .limmaNoise(y, X, g, own, r, replace(Vu, off, 0), ow, nthreads)
        },
        absent = .absentGroup(obs, X, g),
        work = list(r = r, w = ow),
        test = \(L) {
            p <- .waldTest(coef0, V0, eb$df.total, L, nthreads)
            p[drop(none %*% (rowSums(L != 0) > 0)) > 0] <- NA
            p
        }
    )
}

## Quadrature rule on the time domain that integrates products of two
## basis functions exactly: the periodic trapezoid rule for Fourier
## (exact for trigonometric polynomials of degree < N), 4-point
## Gauss-Legendre per knot interval for cubic splines (exact to degree 7).
.quadrature <- function(basis) {
    P <- basis$period
    if (basis$type == "fourier") {
        N <- max(64L, 4L * basis$K)
        return(list(
            t = seq(0, P, length.out = N + 1)[-(N + 1)],
            w = rep(P / N, N)
        ))
    }
    br <- if (basis$type == "pbspline") {
        seq(0, P, length.out = basis$df + 2)
    } else {
        seq(basis$range[1], basis$range[2], length.out = basis$df - 1)
    }
    x <- c(-0.861136311594053, -0.339981043584856)
    x <- c(x, -rev(x))
    v <- c(0.347854845137454, 0.652145154862546)
    v <- c(v, rev(v))
    mid <- (br[-1] + br[-length(br)]) / 2
    half <- diff(br) / 2
    list(t = c(outer(x, half) + rep(mid, each = 4)), w = c(outer(v, half)))
}

## Curve summaries. Means and L2 norms are integrals over the time domain
## (normalised by its length, so l2 is in log2 units), computed exactly
## from the centred Gram matrix (exact quadrature); amplitude and peak time
## are sup-type features read off a dense grid.
## Whether the curve of each group is estimable in each feature: a matrix
## features x groups, FALSE where the standard error of the group's fitted
## curve is above maxSE (log2) at one of the times at which the group was
## observed, or is not finite (a failed fit or an aliased coefficient). As
## when the group has (almost) no counts at a time and its fit diverges to
## -Inf there. The curve is taken about its mean over these times: the
## differences among the fitted values, without the level, which batches
## and covariates share. These are the same for every way of writing one
## model (the origin and the unit of time, which function of a spline
## basis the intercept replaces), which the standard error of a single
## coefficient is not (#213, #216), and neither is the basis part alone:
## that is the curve about the function that was dropped. With a
## B-spline basis the two ends of its range count as times of every
## group: the curve of a group that was not sampled up to an end is an
## extrapolation there, and the summaries are taken over the whole range.
## x: a fit or the metadata() of a result (coef, features x p, and vcov,
## features x p x p); gcols: the coefficient columns of each group's
## curve; basis, tt, g: the basis, the times and the groups of the samples
## (those of the metadata by default). rows: only these features.
.estimable <- function(
    x,
    gcols = x$gcols$basis,
    basis = x$basis,
    tt = x$time,
    g = x$group,
    rows = TRUE,
    maxSE = 10
) {
    coef <- x$coef[rows, , drop = FALSE]
    ok <- vapply(
        seq_along(gcols),
        \(k) {
            i <- gcols[[k]]
            K <- length(i)
            Bt <- .evalBasis(basis, .judgedTimes(basis, tt[g == levels(g)[k]]))
            Bt <- sweep(Bt, 2L, colMeans(Bt))
            ## the variance of the curve at each time t, b_t' V b_t, as
            ## vec(V) times the products of the basis functions at t
            Q <- Bt[, rep(seq_len(K), K), drop = FALSE] *
                Bt[, rep(seq_len(K), each = K), drop = FALSE]
            V <- matrix(x$vcov[rows, i, i, drop = FALSE], nrow(coef), K * K)
            v <- abs(tcrossprod(V, Q))
            rowSums(is.na(v) | v > maxSE^2) == 0 &
                rowSums(is.na(coef[, i, drop = FALSE])) == 0
        },
        logical(nrow(coef))
    )
    matrix(
        ok,
        nrow(coef),
        length(gcols),
        dimnames = list(rownames(coef), levels(g)[seq_along(gcols)])
    )
}

## The times at which .estimable() judges the curve of a group sampled at
## the times t.
.judgedTimes <- function(basis, t) {
    unique(c(t, if (basis$type == "bspline") basis$range))
}

## A word on the basis for a warning or an error: its type and size.
.basisLabel <- function(basis) {
    if (basis$type == "fourier") {
        sprintf(
            "\"fourier\", K = %s, period %s",
            paste(basis$K, collapse = " and "),
            paste(format(basis$period), collapse = " and ")
        )
    } else if (basis$type == "pbspline") {
        sprintf(
            "\"pbspline\", df = %d, period %s",
            basis$df,
            format(basis$period)
        )
    } else {
        sprintf(
            "\"bspline\", df = %d, range %.4g to %.4g",
            basis$df,
            basis$range[1L],
            basis$range[2L]
        )
    }
}

## A warning when more than `share` of the analysed features (rows) have
## reads in a group and no estimable curve there (est: FALSE for these):
## the number, the group with its times, the basis and the likely causes
## (#213, #216). Such a feature loses the summaries of that curve and, in
## the pair of the contrast, every call but a tested difference
## (.noCurve()), so a fit that loses many says so. A group without
## any read of a feature is not expressed, which is a result.
.estimableReport <- function(
    est,
    basis,
    tt,
    g,
    time,
    engine,
    share = 0.1
) {
    n <- colSums(!est)
    many <- which(n > share * nrow(est))
    if (!length(many)) {
        return(invisible(NULL))
    }
    what <- if (engine == "limma") "values" else "counts"
    groups <- vapply(
        many,
        \(k) {
            t <- tt[g == levels(g)[k]]
            sprintf(
                "%d (%.0f%%) in group '%s' (%d distinct values of '%s' from %.4g to %.4g)",
                n[k],
                100 * n[k] / nrow(est),
                levels(g)[k],
                length(unique(t)),
                time,
                min(t),
                max(t)
            )
        },
        ""
    )
    warning(
        sprintf(
            paste(
                "of the %d analysed features, %s have %s in the group but no",
                "estimable curve there, and what the result says of that",
                "curve is NA: the standard error of the group's fitted curve",
                "is above 10 (log2), or not available, at one of the times",
                "of the group%s. The basis is %s.",
                "Likely causes: times at which the group has few or no",
                "%s%s, a basis with about as many functions as the group has",
                "times, which follows every time on its own%s"
            ),
            nrow(est),
            paste(groups, collapse = " and "),
            what,
            if (basis$type == "bspline") " or an end of the basis" else "",
            .basisLabel(basis),
            what,
            if (engine == "limma") {
                ", values that are not on the log2 scale"
            } else {
                ""
            },
            if (basis$type == "bspline") {
                ", or a group that was not sampled up to an end of the range of the basis"
            } else {
                ""
            }
        ),
        call. = FALSE
    )
}

## The coefficients `idx` of every feature, NA where `no` (as where the
## curve of their group is not estimable).
.naRows <- function(coef, idx, no) {
    cf <- coef[, idx, drop = FALSE]
    cf[no, ] <- NA
    cf
}

.curveEffects <- function(basis, cA, cB, ngrid) {
    periodic <- .periodic(basis)
    ## time means and L2 norms are linear / quadratic in the coefficients:
    ## mean(f) = c.m and ||f - mean(f)||^2 = c' G c with the centred Gram G
    gr <- .centredGram(basis)
    mA <- drop(cA %*% gr$m)
    mB <- drop(cB %*% gr$m)
    dc <- cA - cB
    tg <- .grid(basis, ngrid)
    Bg <- .evalBasis(basis, tg)
    fA <- tcrossprod(Bg, cA) - rep(mA, each = length(tg))
    fB <- tcrossprod(Bg, cB) - rep(mB, each = length(tg))
    cols <- seq_len(nrow(cA))
    tA <- t(fA)
    tB <- t(fB)
    hiA <- max.col(tA, ties.method = "first")
    hiB <- max.col(tB, ties.method = "first")
    amp <- function(f, tf, hi) {
        (f[cbind(hi, cols)] -
            f[cbind(max.col(-tf, ties.method = "first"), cols)]) /
            2
    }
    out <- data.frame(
        ampA = amp(fA, tA, hiA),
        ampB = amp(fB, tB, hiB),
        peakA = tg[hiA],
        peakB = tg[hiB],
        l2 = sqrt(pmax(rowSums((dc %*% gr$G) * dc), 0))
    )
    if (periodic) {
        ## min over tau of ||fA - fB(. + tau)||^2 = ||fA||^2 + ||fB||^2 -
        ## 2 <fA, fB(. + tau)>; the circular cross-correlation at all lags comes
        ## from one FFT per curve set. The uniform-grid rule is exact for
        ## Fourier bases; the minimum is refined between lags by fitting a
        ## parabola through the best lag and its two neighbours.
        n <- ngrid
        cc <- Re(stats::mvfft(
            Conj(stats::mvfft(fA)) * stats::mvfft(fB),
            inverse = TRUE
        )) /
            n
        nA <- colSums(fA^2)
        nB <- colSums(fB^2)
        d <- (rep(nA + nB, each = n) - 2 * cc) / n
        s0 <- max.col(-t(d), ties.method = "first")
        J <- length(s0)
        at <- function(k) d[cbind((s0 - 1L + k) %% n + 1L, seq_len(J))]
        dm <- at(-1L)
        d0 <- at(0L)
        dp <- at(1L)
        den <- dm - 2 * d0 + dp
        delta <- ifelse(
            den > 0,
            pmin(pmax(0.5 * (dm - dp) / den, -0.5), 0.5),
            0
        )
        tau <- ((s0 - 1 + delta) * basis$period / n) %% basis$period
        out$shift <- ifelse(tau > basis$period / 2, tau - basis$period, tau)
        out$l2Registered <- sqrt(pmax(d0 - 0.25 * (dm - dp) * delta, 0))
        ## no phase is defined for a flat curve
        flat <- (nA == 0 | nB == 0) %in% TRUE
        out$shift[flat] <- NA_real_
        out$l2Registered[flat] <- out$l2[flat]
    }
    if (.multiPeriod(basis)) {
        ## each period's component on its own cycle: columns suffixed _period
        cp <- .components(basis)
        for (k in seq_along(cp)) {
            e <- .curveEffects(
                timeBasis(
                    "fourier",
                    K = basis$K[k],
                    period = basis$period[k],
                    range = basis$range
                ),
                cA[, cp[[k]], drop = FALSE],
                cB[, cp[[k]], drop = FALSE],
                ngrid
            )
            out[paste0(names(e), "_", names(cp)[k])] <- e
        }
    }
    out
}

.grid <- function(basis, ngrid) {
    r <- basis$range
    if (basis$type == "bspline") {
        seq(r[1], r[2], length.out = ngrid)
    } else if (.multiPeriod(basis)) {
        ## the observed range, ngrid points per cycle of the shortest period
        seq(
            r[1],
            r[2],
            length.out = ceiling(ngrid * diff(r) / min(basis$period)) + 1
        )
    } else {
        seq(0, basis$period, length.out = ngrid + 1)[-(ngrid + 1)]
    }
}

## Nuisance columns of the design from the batch columns of colData: a factor
## (or character) gives treatment-coded indicators, a numeric column (e.g.
## genetic principal components) enters centred, so curves are drawn at the
## reference level of each factor and the mean of each covariate
.batchCols <- function(cd, batch) {
    if (is.null(batch)) {
        return(NULL)
    }
    do.call(
        cbind,
        lapply(batch, \(v) {
            x <- cd[[v]]
            if (is.numeric(x)) {
                return(matrix(
                    x - mean(x),
                    ncol = 1L,
                    dimnames = list(NULL, paste0("batch", v))
                ))
            }
            b <- factor(x)
            m <- stats::model.matrix(~b)[, -1, drop = FALSE]
            colnames(m) <- paste0(
                "batch",
                if (length(batch) > 1L) paste0(v, "_"),
                levels(b)[-1]
            )
            m
        })
    )
}

## Per feature (rows of y, the data as fitted), whether the reference
## (first) level of every factor batch variable has data: a value that is
## not NA (limma) or a read (#186). Without data there, the level of the
## curves at the reference batch is not identified: limma gives the batch
## coefficient as NA and the curve at the level of another batch, the
## count engines a curve at the floor of zero reads. NULL without a factor
## batch variable (a numeric one is centred: its reference is the mean).
.batchReference <- function(y, cd, batch, engine) {
    fb <- Filter(\(v) !is.numeric(cd[[v]]), unname(batch))
    if (!length(fb)) {
        return(NULL)
    }
    obs <- if (engine == "limma") !is.na(y) else y > 0
    has <- vapply(
        fb,
        \(v) {
            b <- factor(cd[[v]])
            rowSums(obs[, b == levels(b)[1L], drop = FALSE]) > 0
        },
        logical(nrow(y))
    )
    unname(rowSums(matrix(has, nrow(y))) == length(fb))
}
