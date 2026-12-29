#' Timing of the fitted curves, with uncertainty
#'
#' Event times of each group's fitted curve and their difference between
#' the groups, with Monte Carlo intervals and p-values. The events are
#' `"on"` and `"off"`, the times at which the curve crosses the level
#' \eqn{\min f + \mathrm{frac}\,(\max f - \min f)} going up and going down
#' (`frac = 0.5` is the half-maximum time, T50), and `"rise"` and `"fall"`,
#' the times of the steepest increase and decrease, the extremes of the
#' first derivative (Ramsay and Silverman 2005; Dai, Mueller and Tao 2018).
#' With several crossings the one with the steepest slope is taken. Times
#' of periodic bases are circular and their shifts are wrapped to half a
#' period; a positive shift means that the event is later in group B.
#'
#' The events are not smooth functions of the coefficients (an argmax, a
#' crossing of a level defined by the range), so the delta method fails
#' where the slope is shallow, which is the regime of interest. As in
#' [curveUncertainty()], coefficients are drawn from their approximate
#' sampling distribution, a multivariate t on the residual degrees of
#' freedom when the fit stored them, and the events recomputed for each
#' draw; the intervals are percentile intervals of the deviations from the
#' estimate. An event is `NA` for a curve whose range is below `minRange`
#' (the estimate and every draw): half of the range of noise is not a
#' crossing, so flat curves, and the flat group of a gain or loss, get no
#' time. `xPDef` is the share of draws in which the event exists in that
#' group, and shifts are summarised over the draws in which it exists in
#' both. `xShiftP` is a two-sided sign p-value of the draws,
#' \eqn{2(1 + \min(\#\{d \ge 0\}, \#\{d \le 0\}))/(n + 1)}, a confidence
#' distribution p-value rather than an exact test, with resolution
#' \eqn{1/(n+1)}, so use `nsim` of at least 1000 for the Storey q-values
#' `xShiftQ` of the selected features. The curves are evaluated on 96
#' grid points (laid out as `ngrid` of [compareCurves()]).
#'
#' Which events are well determined from 6-10 time points? A level (`on`,
#' `off`) is best; the steepest slope is noisier because differentiation
#' multiplies the noise of the h-th harmonic by \eqn{2\pi h/P}, so use
#' `rise` and `fall` with at most two harmonics or a spline with `df` up to
#' 5, and do not use fractions below 0.25 or above 0.75. Events at the
#' first or last time of a B-spline are boundary events and unreliable. For
#' one harmonic all four are the peak time plus a constant and add
#' nothing to `peak`. The range \eqn{\max f - \min f} is biased upwards
#' like the amplitude, which the level inherits slightly.
#'
#' @param res Output of [compareCurves()].
#' @param events Any of `"on"`, `"off"`, `"rise"`, `"fall"`.
#' @param frac Fraction of the range of the curve above its minimum at
#'     which `"on"` and `"off"` are defined.
#' @param minRange Smallest range of a curve (log2 units) with events;
#'     the default is twice the default `ampCutoff` of [compareCurves()].
#' @param features Row names, or a logical or integer index, of rows of
#'     `res`; defaults to
#'     features with a curve in both groups.
#' @param nsim,level,BPPARAM As in [curveUncertainty()].
#'
#' @return A `DataFrame` with one row per selected feature and, for each
#'     event `e`, the columns `eA`, `eB` (event times) and `eShift` (B
#'     minus A), each with `SE`, `Lower` and `Upper` columns, `eAPDef` and
#'     `eBPDef`, `eShiftP` and `eShiftQ`. For a periodic basis with one
#'     period, `peakInGapA` and `peakInGapB` as in
#'     [curveUncertainty()]:
#'     whether the peak or the trough of the group's curve lies inside a
#'     flagged gap in its sampling. One pair of columns serves every
#'     event, because the levels of `on` and `off` are set by the minimum
#'     and the maximum of the curve. There is no `peakDefined` column as
#'     in [curveUncertainty()]: an event of a curve
#'     whose range is below `minRange` is already `NA`, and `eAPDef` and
#'     `eBPDef` give the share of draws in which it exists. A curve above
#'     `minRange` keeps its events also where its amplitude interval
#'     includes zero (the default of 0.5 is an amplitude of 0.25): take
#'     `peakDefinedA` and `peakDefinedB` from
#'     [curveUncertainty()] for those.
#'
#' @references
#' Ramsay JO, Silverman BW (2005). Functional Data Analysis, 2nd ed.
#' Springer. \doi{10.1007/b98888}
#'
#' Dai X, Mueller H-G, Tao W (2018). Derivative principal component
#' analysis for representing the time dynamics of longitudinal and
#' functional data. Statistica Sinica 28:1583-1609.
#'
#' Chaudhuri P, Marron JS (1999). SiZer for exploration of structures in
#' curves. J Am Stat Assoc 94:807-823. \doi{10.1080/01621459.1999.10474186}
#'
#' @examples
#' set.seed(1)
#' res <- compareCurves(simulateCurves(100),
#'     basis = timeBasis("fourier", K = 2))
#' tm <- curveTimes(res, features = which(res$category == "change")[1:5],
#'     nsim = 200)
#' tm[, c("onA", "onB", "onShift", "onShiftP")]
#'
#' @export
curveTimes <- function(
    res,
    events = c("on", "off"),
    frac = 0.5,
    minRange = 0.5,
    features = res$category %in% c("unchanged", "change"),
    nsim = 1000L,
    level = 0.95,
    BPPARAM = BiocParallel::SerialParam()
) {
    .wholeResult(res)
    events <- match.arg(
        events,
        c("on", "off", "rise", "fall"),
        several.ok = TRUE
    )
    features <- .featureRows(features, res)
    b <- S4Vectors::metadata(res)$basis
    if (b$type == "fourier" && identical(b$K, 1L)) {
        message(
            "with one harmonic every event is the peak time plus a constant"
        )
    }
    circ <- if (.periodic(b)) {
        stats::setNames(
            rep(b$period, 3 * length(events)),
            paste0(rep(events, each = 3), c("A", "B", "Shift"))
        )
    }
    out <- .mcSummary(
        res,
        features,
        .curveTimes,
        circ,
        nsim,
        level,
        96L,
        BPPARAM,
        extra = .eventShares,
        funArgs = list(frac, minRange, events),
        extraArgs = list(events)
    )
    for (e in events) {
        out[[paste0(e, "ShiftQ")]] <- as.vector(
            .qvalue(out[[paste0(e, "ShiftP")]])
        )
    }
    .peakInGap(out, res, features)
}

## Event times of the curve pairs (rows of cA, cB): on and off (the steepest
## crossing of min + frac * range up and down), rise and fall (argmax and
## argmin of the first derivative) for each group and their difference B - A
## (wrapped for periodic bases). The events are read off a grid, crossings
## by linear interpolation in the cell, extremes with a parabola through the
## best point and its neighbours; NA when the curve has no such event or its
## range is below minRange.
.curveTimes <- function(
    basis,
    cA,
    cB,
    ngrid,
    frac = 0.5,
    minRange = 0.5,
    events = c("on", "off")
) {
    periodic <- .periodic(basis)
    P <- basis$period
    tg <- .grid(basis, ngrid)
    h <- .gridStep(basis, tg)
    Bg <- .evalBasis(basis, tg)
    ## time of the steepest upward zero crossing of each column of s
    cross <- function(s) {
        if (periodic) {
            s <- rbind(s, s[1, , drop = FALSE])
        }
        n <- nrow(s)
        dd <- s[-1, , drop = FALSE] - s[-n, , drop = FALSE]
        slope <- dd
        slope[!(s[-n, , drop = FALSE] < 0 & s[-1, , drop = FALSE] >= 0)] <- -Inf
        i <- max.col(t(slope), ties.method = "first")
        ij <- cbind(i, seq_len(ncol(s)))
        tau <- tg[1] + (i - 1 - s[ij] / dd[ij]) * h
        tau[!is.finite(slope[ij])] <- NA_real_
        tau
    }
    peak <- function(g) {
        n <- nrow(g)
        j <- seq_len(ncol(g))
        hi <- max.col(t(g), ties.method = "first")
        im <- if (periodic) (hi - 2L) %% n + 1L else pmax(hi - 1L, 1L)
        ip <- if (periodic) hi %% n + 1L else pmin(hi + 1L, n)
        gm <- g[cbind(im, j)]
        g0 <- g[cbind(hi, j)]
        gp <- g[cbind(ip, j)]
        den <- gm - 2 * g0 + gp
        delta <- pmin(pmax(0.5 * (gm - gp) / den, -0.5), 0.5)
        ## no refinement at the ends of a non-periodic grid or on a plateau
        delta[which(!(den < 0) | im == hi | ip == hi)] <- 0
        tg[1] + (hi - 1 + delta) * h
    }
    one <- function(cf) {
        f <- tcrossprod(Bg, cf)
        j <- seq_len(ncol(f))
        tf <- t(f)
        mx <- f[cbind(max.col(tf, ties.method = "first"), j)]
        mn <- f[cbind(max.col(-tf, ties.method = "first"), j)]
        s <- f - rep(mn + frac * (mx - mn), each = length(tg))
        d1 <- if (any(events %in% c("rise", "fall"))) {
            tcrossprod(.evalBasis(basis, tg, 1L), cf)
        }
        lapply(stats::setNames(nm = events), \(e) {
            x <- switch(
                e,
                on = cross(s),
                off = cross(-s),
                rise = peak(d1),
                fall = peak(-d1)
            )
            if (periodic) {
                x <- x %% P
            }
            x[!((mx - mn >= minRange) %in% TRUE)] <- NA_real_
            x
        })
    }
    a <- one(cA)
    b <- one(cB)
    wrap <- function(d) if (periodic) (d + P / 2) %% P - P / 2 else d
    as.data.frame(unlist(
        lapply(events, \(e) {
            stats::setNames(
                list(a[[e]], b[[e]], wrap(b[[e]] - a[[e]])),
                paste0(e, c("A", "B", "Shift"))
            )
        }),
        recursive = FALSE
    ))
}

## The `extra` of .mcSummary() in curveTimes(): per event the shares of
## draws with an event in each group and the sign p-value of the shift.
.eventShares <- function(est, sim, events) {
    unlist(lapply(events, \(e) {
        d <- sim[[paste0(e, "Shift")]]
        d <- d[!is.na(d)]
        p <- if (is.na(est[[paste0(e, "Shift")]]) || !length(d)) {
            NA_real_
        } else {
            min(1, 2 * (1 + min(sum(d >= 0), sum(d <= 0))) / (length(d) + 1))
        }
        stats::setNames(
            c(
                mean(!is.na(sim[[paste0(e, "A")]])),
                mean(!is.na(sim[[paste0(e, "B")]])),
                p
            ),
            paste0(e, c("APDef", "BPDef", "ShiftP"))
        )
    }))
}
