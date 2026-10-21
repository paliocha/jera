#' Uncertainty of the curve summaries
#'
#' Propagates the estimation uncertainty of each feature's fitted curves,
#' which comes from the variation between biological replicates through
#' the negative binomial fit, to the curve summaries of [compareCurves()].
#' Coefficients are drawn from their approximate sampling distribution
#' \eqn{N(\hat\beta, \hat V)} (a multivariate t on the residual degrees of
#' freedom when the fit stored them, because the covariance is itself
#' estimated) and the summaries recomputed for each draw.
#' This handles summaries that are not smooth in the coefficients
#' (amplitude and peak time are a max/argmax) where the delta method
#' would not. Peak times and shifts of periodic bases are treated as
#' circular: their deviations from the estimate are wrapped to half a
#' period before taking standard deviations and quantiles. Amplitude
#' intervals of periodic bases are percentile intervals of signed
#' amplitudes, as in LimoRhyde2 (Obodo et al. 2023): a draw whose peak lies
#' more than a quarter period from the circular mean peak of the draws
#' counts as negative. An amplitude is biased upwards near zero, so
#' intervals of unsigned draws exclude 0 even for flat curves; signed
#' intervals reach 0 when the phase is not determined. The `shift` of a
#' B-spline basis is clamped at `+-maxShift` (see [timeBasis()]); interval
#' ends at the bound mean that the shift is larger than the search window,
#' and when the best alignment flips between distant modes the percentile
#' interval, not the standard error, is the meaningful summary.
#'
#' @param res Output of [compareCurves()].
#' @param features Logical or integer index of rows of `res`; defaults to
#'     DiffR features.
#' @param nsim Number of Monte Carlo draws per feature.
#' @param level Coverage of the percentile intervals.
#' @param ngrid Number of grid points for the summaries.
#' @param BPPARAM A [BiocParallel::BiocParallelParam] giving the parallel
#'     backend; features are processed in parallel. For results that do
#'     not depend on the backend or the number of workers, set its
#'     `RNGseed`, e.g. `MulticoreParam(4, RNGseed = 1)`.
#'
#' @return A `DataFrame` with one row per selected feature and, for each
#'     summary `x` (`ampA`, `ampB`, `peakA`, `peakB`, `l2`, and `shift`,
#'     `l2Registered` unless the search is off), columns `x` (the
#'     estimate), `xSE`, `xLower` and `xUpper`. Intervals for `l2` and
#'     `l2Registered` are bounded below by 0 and are not centred on the
#'     estimate; amplitude intervals of periodic bases can be negative.
#'
#' @references Obodo D, Outland EH, Hughey JJ (2023). LimoRhyde2:
#'     genomic analysis of biological rhythms based on effect sizes.
#'     PLoS Comput Biol 19:e1010998.
#'
#' @examples
#' set.seed(1)
#' res <- compareCurves(simulateCurves(200))
#' u <- curveUncertainty(res, nsim = 100)
#' head(u[, c("shift", "shiftSE", "shiftLower", "shiftUpper")])
#'
#' @export
curveUncertainty <- function(
  res, features = res$category %in% c("change", "gain", "loss"),
  nsim = 500L, level = 0.95, ngrid = 96L,
  BPPARAM = BiocParallel::SerialParam()
) {
  b <- S4Vectors::metadata(res)$basis
  P <- b$period
  circ <- if (b$type == "bspline") {
    character(0)
  } else {
    c("peakA", "peakB", "shift")
  }
  a <- (1 - level) / 2
  signed <- function(v, est, sim, q) {
    if (!length(circ) || !v %in% c("ampA", "ampB")) {
      return(q)
    }
    ## signed amplitude (LimoRhyde2): a draw whose peak lies more than
    ## a quarter period from the circular mean peak counts as negative,
    ## so the interval reaches 0 when the phase is not determined
    pk <- sim[[sub("amp", "peak", v)]]
    th <- 2 * pi * pk / P
    mp <- atan2(
      mean(sim[[v]] * sin(th), na.rm = TRUE),
      mean(sim[[v]] * cos(th), na.rm = TRUE)
    ) * P / (2 * pi)
    far <- abs((pk - mp + P / 2) %% P - P / 2) > P / 4
    stats::quantile(sim[[v]] * (1 - 2 * far), c(a, 1 - a),
      names = FALSE, na.rm = TRUE
    )
  }
  .mcSummary(res, features, .curveEffects, circ, nsim, level, ngrid,
    BPPARAM,
    ci = signed
  )
}

## Monte Carlo summaries of the fitted curves of the features (rows of
## res). Coefficients are drawn from N(coef, vcov), or from the
## multivariate t on the residual degrees of freedom metadata(res)$df when
## stored; fun(basis, cA, cB, ngrid) gives the summaries (a data.frame with
## one row per curve pair) at the estimate and at the draws. Returns, for
## every column x, x, xSE, xLower and xUpper: percentile intervals of the
## deviations from the estimate, wrapped to half a period for the columns
## in circ. ci(x, est, sim, q) may replace the interval q of a column;
## extra(est, sim) returns further named values per feature.
.mcSummary <- function(res, features, fun, circ, nsim, level, ngrid, BPPARAM,
                       ci = function(v, est, sim, q) q,
                       extra = function(est, sim) NULL) {
  md <- S4Vectors::metadata(res)
  b <- md$basis
  if (is.logical(features)) features <- which(rep_len(features, nrow(res)) %in% TRUE)
  K <- ncol(.evalBasis(b, .grid(b, 2L)))
  j <- 2 + seq_len(2 * K)
  P <- b$period
  a <- (1 - level) / 2
  ## ship each worker only its feature's coefficients and covariance
  ## NA coefficients mark a group whose curve is not estimable
  ok <- cbind(
    .estimable(md$coef, md$vcov, j[seq_len(K)]),
    .estimable(md$coef, md$vcov, j[K + seq_len(K)])
  )
  items <- lapply(features, function(i) {
    list(
      cf = md$coef[i, j], V = md$vcov[i, j, j], na = is.na(ok[i, ]),
      df = md$df[i]
    )
  })
  rows <- BiocParallel::bplapply(items, function(it) {
    cf <- matrix(it$cf, 1)
    cf[, it$na] <- NA
    est <- fun(
      b, cf[, seq_len(K), drop = FALSE],
      cf[, K + seq_len(K), drop = FALSE], ngrid
    )
    Z <- matrix(stats::rnorm(nsim * 2 * K), nsim)
    if (isTRUE(is.finite(it$df))) {
      Z <- Z * sqrt(it$df / stats::rchisq(nsim, it$df))
    }
    D <- sweep(Z %*% chol(it$V), 2, it$cf, "+")
    D[, it$na] <- NA
    sim <- fun(
      b, D[, seq_len(K), drop = FALSE],
      D[, K + seq_len(K), drop = FALSE], ngrid
    )
    out <- lapply(names(est), function(v) {
      d <- sim[[v]] - est[[v]]
      if (v %in% circ) d <- (d + P / 2) %% P - P / 2
      q <- est[[v]] + stats::quantile(d, c(a, 1 - a), names = FALSE, na.rm = TRUE)
      stats::setNames(
        c(est[[v]], stats::sd(d, na.rm = TRUE), ci(v, est, sim, q)),
        paste0(v, c("", "SE", "Lower", "Upper"))
      )
    })
    unlist(c(out, list(extra(est, sim))))
  }, BPPARAM = BPPARAM)
  S4Vectors::DataFrame(do.call(rbind, rows),
    row.names = rownames(res)[features], check.names = FALSE
  )
}
