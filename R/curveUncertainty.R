#' Uncertainty of the curve summaries
#'
#' Propagates the estimation uncertainty of each feature's fitted curves,
#' which comes from the variation between biological replicates through
#' the negative binomial fit, to the curve summaries of [compareCurves()].
#' Coefficients are drawn from their approximate sampling distribution
#' \eqn{N(\hat\beta, \hat V)} (a multivariate t on the residual degrees of
#' freedom when the fit stored them, because the covariance is itself
#' estimated) and the summaries recomputed for each draw, on 96 grid
#' points (laid out as `ngrid` of [compareCurves()]).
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
#' intervals reach 0 when the phase is not determined.
#' The ratio of the amplitudes, `ampRatio` (B / A), is a continuous
#' measure of damping: a damped copy of the other group's curve is called
#' `change`, not `loss`, as long as the data do not favour a flat curve.
#' Its interval is the percentile interval of the ratio of the signed
#' amplitude draws, from the draws that give the other intervals. Where
#' the amplitude interval of group A includes zero the ratio is not
#' determined (the denominator can be zero), and its bounds are `NA`.
#' That rule works for periodic bases with one period only. For the
#' other bases (B-splines, the whole curve of several periods) the draws
#' are unsigned and the amplitude interval excludes zero also for a flat
#' curve, so the rule never applies there: read the bounds only where
#' the fit calls group A rhythmic (the categories `unchanged`, `change`
#' and `loss`).
#' The scale of `curveShift(scale = TRUE)` is the other view: the factor
#' that best maps the whole curve of A onto that of B after a shift.
#' The difference in mean level, `levelDiff`, is linear in the
#' coefficients, so it needs no draws: its interval is the estimate plus
#' the quantiles of the t distribution on the degrees of freedom of its
#' test `pLevel` (normal without them) times its standard error.
#'
#' @param res Output of [compareCurves()].
#' @param features Row names, or a logical or integer index, of rows of
#'     `res`; defaults to
#'     DiffR features.
#' @param nsim Number of Monte Carlo draws per feature.
#' @param level Coverage of the percentile intervals.
#' @param BPPARAM A [BiocParallel::BiocParallelParam] giving the parallel
#'     backend; features are processed in parallel. For results that do
#'     not depend on the backend or the number of workers, set its
#'     `RNGseed`, e.g. `MulticoreParam(4, RNGseed = 1)`.
#'
#' @return A `DataFrame` with one row per selected feature and, for each
#'     summary `x` (`ampA`, `ampB`, `peakA`, `peakB`, `l2`, and `shift`,
#'     `l2Registered` unless the search is off, then `levelDiff`), columns
#'     `x` (the
#'     estimate), `xSE`, `xLower` and `xUpper`; for the ratio of the
#'     amplitudes, B / A, `ampRatio`, `ampRatioLower` and `ampRatioUpper`
#'     (no SE; the bounds are `NA` when the interval of `ampA` includes
#'     zero; the draws are signed for periodic bases with one period, as
#'     the amplitude intervals are; for the other bases that rule never
#'     applies, see Details). Intervals for `l2` and
#'     `l2Registered` are bounded below by 0 and are not centred on the
#'     estimate; amplitude intervals of periodic bases can be negative.
#'     For a periodic basis with one period, the logical columns
#'     `peakInGapA` and `peakInGapB` are `TRUE` when the peak or the
#'     trough of that group's fitted curve (on the 96 grid points) lies
#'     inside one of the group's flagged gaps in the sampling
#'     (`metadata(res)$largestGap`, see
#'     [compareCurves()]): the
#'     peak or trough then rests on the periodic basis joining the curve
#'     across the gap, not on samples. They are `FALSE` without a flagged
#'     gap and `NA` where the curve is not estimable.
#'     For the same bases, `peakDefinedA` and `peakDefinedB` are `FALSE`
#'     when the amplitude interval of that group includes zero: the curve
#'     may be flat, and the peak of a flat curve is not a time of day.
#'     Its `peakA` or `peakB` is still given, with an SE several times
#'     that of a clear rhythm, so filter tables of peaks on these columns.
#'     The signed amplitude interval excludes zero somewhat too often for
#'     flat curves, and `peakDefined` inherits that. `NA` where the curve
#'     is not estimable.
#'
#' @references Obodo D, Outland EH, Hughey JJ (2023). LimoRhyde2:
#'     genomic analysis of biological rhythms based on effect sizes.
#'     PLOS One 18:e0292089. doi:10.1371/journal.pone.0292089
#'
#' @examples
#' set.seed(1)
#' se <- simulateCurves(200)
#' res <- compareCurves(se)
#' u <- curveUncertainty(res, nsim = 100)
#' head(u[, c("shift", "shiftSE", "shiftLower", "shiftUpper")])
#' ## the ratio of the amplitudes (B / A) with its interval for the
#' ## features called change, next to the ratio that was simulated
#' ch <- rownames(res)[res$category %in% "change"]
#' rd <- SummarizedExperiment::rowData(se)[ch, ]
#' head(cbind(
#'     u[ch, c("ampRatio", "ampRatioLower", "ampRatioUpper")],
#'     simulated = rd$ampB / rd$ampA
#' ))
#'
#' @export
curveUncertainty <- function(
    res,
    features = res$category %in% c("change", "gain", "loss"),
    nsim = 500L,
    level = 0.95,
    BPPARAM = BiocParallel::SerialParam()
) {
    .wholeResult(res)
    features <- .featureRows(features, res)
    b <- S4Vectors::metadata(res)$basis
    ## circular columns and their periods (several periods: each component's)
    circ <- if (.periodic(b)) {
        c(peakA = b$period, peakB = b$period, shift = b$period)
    } else if (.multiPeriod(b)) {
        P <- rep(b$period, each = 3)
        stats::setNames(P, paste0(c("peakA", "peakB", "shift"), "_", P))
    }
    u <- .mcSummary(
        res,
        features,
        .curveEffects,
        circ,
        nsim,
        level,
        96L,
        BPPARAM,
        ci = .signedInterval,
        extra = .ampRatio,
        extraArgs = list(circ, (1 - level) / 2)
    )
    u <- .levelInterval(u, res, features, level) |>
        .peakInGap(res, features)
    ## a peak is defined where the signed amplitude interval excludes zero
    if (.periodic(b)) {
        for (k in c("A", "B")) {
            lo <- u[[paste0("amp", k, "Lower")]]
            hi <- u[[paste0("amp", k, "Upper")]]
            u[[paste0("peakDefined", k)]] <- !(lo <= 0 & hi >= 0)
        }
    }
    ## the ratio stands next to the amplitudes; without features the
    ## table has no columns of draws
    r <- c("ampRatio", "ampRatioLower", "ampRatioUpper")
    if (!all(r %in% names(u))) {
        return(u)
    }
    u[, append(setdiff(names(u), r), r, match("ampBUpper", names(u)))]
}

## peakInGapA and peakInGapB, added to the table u of curveUncertainty()
## or curveTimes(): whether the peak or the trough of the group's fitted
## curve (argmax and argmin on ngrid points) lies strictly inside one of
## the group's flagged gaps in the sampling, metadata(res)$largestGap
## (a flagged group can have several rows), with the tolerance of the
## flag. FALSE
## without a flagged gap, NA where the curve is not estimable; no columns
## for a fit without that element (B-splines, several periods).
.peakInGap <- function(u, res, features, ngrid = 96L) {
    md <- S4Vectors::metadata(res)
    if (is.null(md$largestGap)) {
        return(u)
    }
    P <- md$basis$period
    tg <- .grid(md$basis, ngrid)
    Bg <- .evalBasis(md$basis, tg)
    tol <- .gapTol(P)
    ## the pair of the contrast: the first two levels
    lv <- levels(md$group)[1:2]
    est <- .estimable(md)
    for (k in 1:2) {
        gap <- md$largestGap[md$largestGap$group == lv[k], , drop = FALSE]
        cf <- .naRows(md$coef, md$gcols$basis[[k]], !est[, k])
        cf <- cf[features, , drop = FALSE]
        ok <- !is.na(cf[, 1])
        f <- tcrossprod(cf[ok, , drop = FALSE], Bg)
        at <- cbind(
            tg[max.col(f, ties.method = "first")],
            tg[max.col(-f, ties.method = "first")]
        )
        ## time past the start of a gap, strictly inside its length
        hit <- logical(nrow(at))
        for (j in seq_len(nrow(gap))) {
            past <- (at - gap$start[j]) %% P
            hit <- hit | rowSums(past > tol & past < gap$length[j] - tol) > 0
        }
        inGap <- rep(NA, length(features))
        inGap[ok] <- gap$flagged[1L] & hit
        u[[paste0("peakInGap", c("A", "B")[k])]] <- inGap
    }
    u
}

## The difference in mean level with its standard error and exact
## interval, added to the table u of curveUncertainty(): linear in the
## coefficients, so t (or normal) quantiles on the stored df.
.levelInterval <- function(u, res, features, level) {
    md <- S4Vectors::metadata(res)
    K <- ncol(.evalBasis(md$basis, .grid(md$basis, 2L)))
    iA <- 2 + seq_len(K)
    L <- .levelContrast(md$basis, ncol(md$coef), iA, iA + K)
    est <- res$levelDiff[features]
    ## L' V L for every feature: V flattened against the outer product of
    ## L, on the columns of the pair (a third group may be NA, limma)
    nz <- L[, 1] != 0
    V <- md$vcov[features, nz, nz, drop = FALSE]
    se <- sqrt(drop(matrix(V, length(features)) %*% (L[nz, ] %x% L[nz, ])))
    se[is.na(est)] <- NA_real_
    ## the df of pLevel: its own with random individuals (Satterthwaite)
    df <- (md$random$dfLevel %||% md$df)[features] %||% Inf
    df[!is.finite(df)] <- Inf
    h <- stats::qt(1 - (1 - level) / 2, df) * se
    u$levelDiff <- est
    u$levelDiffSE <- se
    u$levelDiffLower <- est - h
    u$levelDiffUpper <- est + h
    u
}

## Monte Carlo summaries of the fitted curves of the features (rows of
## res). Coefficients are drawn from N(coef, vcov), or from the
## multivariate t on the residual degrees of freedom metadata(res)$df when
## stored; fun(basis, cA, cB, ngrid) gives the summaries (a data.frame with
## one row per curve pair) at the estimate and at the draws. Returns, for
## every column x, x, xSE, xLower and xUpper: percentile intervals of the
## deviations from the estimate, wrapped to half a period for the columns
## named in circ (their periods). ci(x, est, sim, q, circ, a), with the
## lower tail probability a, may replace the interval q of a column;
## extra(est, sim, ...) returns further named values per feature. funArgs
## and extraArgs are lists of further arguments of fun and extra. fun, ci
## and extra are top-level functions: they are sent to the workers, and a
## function made in the caller would take the caller's frame with it.
.mcSummary <- function(
    res,
    features,
    fun,
    circ,
    nsim,
    level,
    ngrid,
    BPPARAM,
    ci = NULL,
    extra = NULL,
    funArgs = list(),
    extraArgs = list()
) {
    md <- S4Vectors::metadata(res)
    b <- md$basis
    K <- ncol(.evalBasis(b, .grid(b, 2L)))
    j <- 2 + seq_len(2 * K)
    a <- (1 - level) / 2
    ## ship each worker only its feature's coefficients and covariance
    ## NA coefficients mark a group whose curve is not estimable
    est <- .estimable(md)
    ok <- cbind(
        .naRows(md$coef, j[seq_len(K)], !est[, 1L]),
        .naRows(md$coef, j[K + seq_len(K)], !est[, 2L])
    )
    items <- lapply(features, \(i) {
        list(
            cf = md$coef[i, j],
            V = md$vcov[i, j, j],
            na = is.na(ok[i, ]),
            df = md$df[i]
        )
    })
    rows <- BiocParallel::bplapply(
        items,
        .mcDraw,
        fun = fun,
        basis = b,
        K = K,
        nsim = nsim,
        ngrid = ngrid,
        a = a,
        circ = circ,
        ci = ci,
        extra = extra,
        funArgs = funArgs,
        extraArgs = extraArgs,
        BPPARAM = BPPARAM
    )
    S4Vectors::DataFrame(
        do.call(rbind, rows),
        row.names = rownames(res)[features],
        check.names = FALSE
    )
}

## The worker of .mcSummary() for one feature (an item: cf, V, na, df): the
## summaries at the estimate and their intervals from nsim draws. A
## top-level function, so that a worker is sent its items and the named
## arguments, and not the calling frame with the whole fit.
.mcDraw <- function(
    it,
    fun,
    basis,
    K,
    nsim,
    ngrid,
    a,
    circ,
    ci,
    extra,
    funArgs,
    extraArgs
) {
    cf <- matrix(it$cf, 1)
    cf[, it$na] <- NA
    est <- do.call(
        fun,
        c(
            list(
                basis,
                cf[, seq_len(K), drop = FALSE],
                cf[, K + seq_len(K), drop = FALSE],
                ngrid
            ),
            funArgs
        )
    )
    Z <- matrix(stats::rnorm(nsim * 2 * K), nsim)
    if (isTRUE(is.finite(it$df))) {
        Z <- Z * sqrt(it$df / stats::rchisq(nsim, it$df))
    }
    ## draw only the estimable groups (their block of V is finite)
    ix <- !it$na
    D <- matrix(NA_real_, nsim, 2 * K)
    if (any(ix)) {
        D[, ix] <- sweep(
            Z[, ix, drop = FALSE] %*% chol(it$V[ix, ix, drop = FALSE]),
            2,
            it$cf[ix],
            "+"
        )
    }
    sim <- do.call(
        fun,
        c(
            list(
                basis,
                D[, seq_len(K), drop = FALSE],
                D[, K + seq_len(K), drop = FALSE],
                ngrid
            ),
            funArgs
        )
    )
    out <- lapply(names(est), \(v) {
        d <- sim[[v]] - est[[v]]
        if (v %in% names(circ)) {
            P <- circ[[v]]
            d <- (d + P / 2) %% P - P / 2
        }
        q <- est[[v]] +
            stats::quantile(d, c(a, 1 - a), names = FALSE, na.rm = TRUE)
        if (!is.null(ci)) {
            q <- ci(v, est, sim, q, circ, a)
        }
        stats::setNames(
            c(est[[v]], stats::sd(d, na.rm = TRUE), q),
            paste0(v, c("", "SE", "Lower", "Upper"))
        )
    })
    unlist(c(
        out,
        if (!is.null(extra)) {
            list(do.call(extra, c(list(est, sim), extraArgs)))
        }
    ))
}

## The interval of a signed amplitude, the `ci` of .mcSummary() in
## curveUncertainty(): circ are the periods of the circular columns, a the
## lower tail probability; other columns keep their interval q.
.signedInterval <- function(v, est, sim, q, circ, a) {
    pkv <- sub("amp", "peak", v)
    if (!grepl("^amp[AB]", v) || !pkv %in% names(circ)) {
        return(q)
    }
    stats::quantile(
        .signedAmp(v, sim, circ[[pkv]]),
        c(a, 1 - a),
        names = FALSE,
        na.rm = TRUE
    )
}

## The signed amplitude draws of the column v of sim ("ampA", "ampB", ...),
## with the period P of its peak (LimoRhyde2): a draw whose peak lies more
## than a quarter period from the circular mean peak counts as negative,
## so the interval reaches 0 when the phase is not determined.
.signedAmp <- function(v, sim, P) {
    pk <- sim[[sub("amp", "peak", v)]]
    th <- 2 * pi * pk / P
    mp <- atan2(
        mean(sim[[v]] * sin(th), na.rm = TRUE),
        mean(sim[[v]] * cos(th), na.rm = TRUE)
    ) *
        P /
        (2 * pi)
    far <- abs((pk - mp + P / 2) %% P - P / 2) > P / 4
    sim[[v]] * (1 - 2 * far)
}

## The `extra` of .mcSummary() in curveUncertainty(): the ratio of the
## amplitudes, B / A, and the percentile interval of the ratio of the
## draws (lower tail probability a), signed where the amplitude intervals
## are (circ: the periods of the circular columns). The bounds are NA when
## the interval of ampA includes zero: the ratio is then not determined
## (never so for unsigned draws, whose interval excludes zero).
.ampRatio <- function(est, sim, circ, a) {
    s <- lapply(c(A = "ampA", B = "ampB"), \(v) {
        if ("peakA" %in% names(circ)) {
            .signedAmp(v, sim, circ[["peakA"]])
        } else {
            sim[[v]]
        }
    })
    q <- \(x) stats::quantile(x, c(a, 1 - a), names = FALSE, na.rm = TRUE)
    qA <- q(s$A)
    r <- if (anyNA(qA) || (qA[1] <= 0 && qA[2] >= 0)) {
        c(NA_real_, NA_real_)
    } else {
        q(s$B / s$A)
    }
    c(
        ampRatio = est$ampB / est$ampA,
        ampRatioLower = r[1],
        ampRatioUpper = r[2]
    )
}
