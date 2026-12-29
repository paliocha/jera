#' Basis for the time axis
#'
#' Defines how each feature's time course is represented as a function of
#' time. `"fourier"` with `K = 1` is the cosinor model used by
#' compareRhythms; more harmonics or periodic B-splines allow
#' non-sinusoidal rhythms, and `"bspline"` drops periodicity for general
#' time courses.
#'
#' The basis is not penalised: with few sampling times its dimension is
#' the smoothing choice, and the calls can depend on it. Compare the calls
#' of two choices (for instance `K = 1` and `K = "auto"`, as in the
#' vignette) before relying on those that change.
#'
#' A periodic basis (`"fourier"`, `"pbspline"`) takes the curve to repeat
#' with the period. With one cycle sampled, the fit therefore joins the
#' end of the series to its start, and where a part of the cycle was not
#' sampled the curve across it is set by the samples on both sides and by
#' the basis alone. A peak or trough inside such a gap is an assumption
#' of the basis more than an observation.
#' [compareCurves()] reports each group's largest gap
#' around the cycle (`metadata(res)$largestGap`) and warns when it is
#' at least 1.9 times the group's median gap and more than 1/8 of the
#' period;
#' [curveUncertainty()] and
#' [curveTimes()] mark the features whose peak or trough
#' lies inside it (`peakInGapA`, `peakInGapB`).
#'
#' Several periods (`"fourier"` only, e.g. `period = c(24, 12.42)` for a
#' daily and a tidal rhythm) give a sum of Fourier series, one per period,
#' fitted jointly. Each period's component has its own coefficients, test
#' and summaries (see [compareCurves()]). Fitting them separately would
#' confound close frequencies: the second harmonic of 24 h (12 h) and
#' 12.42 h beat over 14.8 days. The fit tells them apart only over a
#' course of at least one beat period, \eqn{1 / |h_1/P_1 - h_2/P_2|}{1 /
#' |h1/P1 - h2/P2|} for the closest harmonics. The sum repeats with no
#' single period, so curve summaries, bands and `hoursDiff` are over the
#' observed time range. Norms and inner products are means over a long
#' course, in which the cross terms of different frequencies average out:
#' every cosine and sine has mean square 1/2, and the squared L2 norm of a
#' curve is the sum of those of its components.
#'
#' A `"bspline"` basis has `df - 3` knots inside its range, equally
#' spaced, and every group needs a sample before the first of them and
#' after the last: otherwise a part of its curve has no data, and
#' [compareCurves()] stops and names the group, its time range and that
#' of the basis. Fit the times that every group covers. A group that
#' ends between the last knot and the end of the range is fitted, and its
#' curve up to the end is an extrapolation: where the standard error
#' there is above 10 (log2) the feature has no estimable curve in that
#' group (see [compareCurves()]). Times that lie close together at one
#' end of the range (0, 8 hours, 4 and 9 weeks, in days) leave the curve
#' between the distant times to the basis: it is determined at the
#' sampled times and uncertain between them, which the bands show and
#' which enters every summary over the range (`l2`, the amplitudes). A
#' transformed time axis such as `log1p(hours)` spreads such times.
#'
#' @param type One of `"fourier"`, `"pbspline"` (periodic cubic B-spline)
#'     or `"bspline"` (cubic B-spline, not periodic).
#' @param K Number of harmonics (`"fourier"` only; one per period, recycled),
#'     or `"auto"` (one period only):
#'     [compareCurves()] then adds harmonics 2, 3, ... (up to `Kmax`)
#'     while the share of features in which the added harmonic varies,
#'     1 - Storey's \eqn{\pi_0} of its per-feature F-test (least
#'     squares on the log scale, which handles uneven sampling, like a
#'     Lomb-Scargle periodogram), is at least `minShare`, and every group
#'     has enough distinct times of day; the choice is in
#'     `metadata(res)$harmonics`.
#' @param Kmax,minShare Largest number of harmonics and smallest share of
#'     features for `K = "auto"`.
#' @param period Period in time units (periodic bases); several for
#'     `"fourier"`.
#' @param df Number of non-constant basis functions (spline bases), at
#'     least 3.
#' @param range Time range covered by a `"bspline"` basis. `NULL` uses the
#'     observed range. Every sample must lie inside it, and with knots
#'     inside the range (`df` of 4 or more) every group needs a sample
#'     before the first knot and after the last (see Details).
#'
#' @return A `timeBasis` object (a list) to pass to [compareCurves()].
#'
#' @examples
#' timeBasis("fourier", K = 2)
#' timeBasis("bspline", df = 4)
#' ## a daily and a tidal (lunar semidiurnal) rhythm in one basis
#' timeBasis("fourier", K = c(2, 1), period = c(24, 12.42))
#'
#' @export
timeBasis <- function(
    type = c("fourier", "pbspline", "bspline"),
    K = 1L,
    period = 24,
    df = 5L,
    range = NULL,
    Kmax = 3L,
    minShare = 0.05
) {
    type <- match.arg(type)
    auto <- identical(K, "auto")
    if (type != "fourier" && df < 3) {
        stop("'df' must be at least 3")
    }
    if (!is.numeric(period) || !length(period) || any(!(period > 0))) {
        stop("'period' must be positive")
    }
    if (length(period) > 1L) {
        if (type != "fourier") {
            stop("several periods need type = \"fourier\"")
        }
        if (auto) {
            stop("K = \"auto\" needs one period")
        }
        K <- rep_len(as.integer(K), length(period))
        fr <- unlist(lapply(seq_along(period), \(k) seq_len(K[k]) / period[k]))
        if (anyDuplicated(signif(fr, 8))) {
            stop("two harmonics of 'period' have the same frequency")
        }
    }
    structure(
        list(
            type = type,
            K = if (auto) 1L else as.integer(K),
            period = period,
            df = as.integer(df),
            range = range,
            auto = auto,
            Kmax = as.integer(Kmax),
            minShare = minShare
        ),
        class = "timeBasis"
    )
}

## Several periods: a sum of Fourier series, one per period
.multiPeriod <- function(basis) length(basis$period) > 1L

## Curves that repeat with one period (wrapped grids, circular shifts)
.periodic <- function(basis) basis$type != "bspline" && !.multiPeriod(basis)

## Columns of each period's component in the basis, named by the period
.components <- function(basis) {
    end <- cumsum(2L * basis$K)
    stats::setNames(
        lapply(
            seq_along(end),
            \(k) seq_len(2L * basis$K[k]) + end[k] - 2L * basis$K[k]
        ),
        as.character(basis$period)
    )
}

## The coordinates (cosine, sine) of each harmonic of each period among the
## coefficients of a curve: a list of pairs of columns, named by the
## harmonic and, with several periods, by the period as the columns of the
## basis are ("1", "2"; "1_24", "1_12.42"). Empty for a basis that is not
## Fourier. The mixtures that decide on a difference take their harmonics
## from here (#203).
.harmonicPairs <- function(basis) {
    if (basis$type != "fourier") {
        return(list())
    }
    cp <- .components(basis)
    several <- .multiPeriod(basis)
    pr <- lapply(seq_along(cp), \(k) {
        h <- seq_len(basis$K[k])
        stats::setNames(
            lapply(h, \(i) cp[[k]][c(i, basis$K[k] + i)]),
            if (several) paste0(h, "_", names(cp)[k]) else h
        )
    })
    do.call(c, pr)
}

## Number of harmonics for a Fourier basis with K = "auto": harmonic h is
## added while the share of features in which it varies (1 - Storey pi0
## of the F-test of its group-specific coefficients, least squares on the
## log scale L) reaches minShare and each group has 2h + 1 distinct times
## of day. The degrees of freedom are those of the rank of the design, so
## that columns of Xextra which the groups or the curves span (confounded
## batch columns, which .ccDesign() drops) do not count. Returns K with
## the table of shares.
.autoHarmonics <- function(basis, L, tt, g, Xextra = NULL) {
    ntod <- min(tapply(tt %% basis$period, g, \(x) length(unique(round(x, 6)))))
    kmax <- min(basis$Kmax, (ntod - 1L) %/% 2L)
    share <- numeric(0)
    Y <- t(L)
    inG <- vapply(levels(g), \(l) as.numeric(g == l), numeric(length(g)))
    design <- function(K) {
        B <- .evalBasis(`[[<-`(basis, "K", K), tt)
        cbind(
            1,
            inG[, -1],
            do.call(cbind, lapply(seq_len(ncol(inG)), \(k) B * inG[, k])),
            Xextra
        )
    }
    K <- 1L
    for (h in seq_len(max(kmax - 1L, 0L)) + 1L) {
        q0 <- qr(design(h - 1L))
        q1 <- qr(design(h))
        df1 <- length(tt) - q1$rank
        q <- q1$rank - q0$rank
        if (df1 < 2 || q < 1) {
            break
        }
        r0 <- colSums(qr.resid(q0, Y)^2)
        r1 <- colSums(qr.resid(q1, Y)^2)
        p <- stats::pf((r0 - r1) / q / (r1 / df1), q, df1, lower.tail = FALSE)
        ## where the smoother of qvalue() fails (all p-values small), pi0
        ## at lambda = 0.5 as in .prevalence(): the pi0 = 1 that .qvalue()
        ## falls back on is right for q-values, not for a share
        s <- tryCatch(1 - qvalue::qvalue(p[!is.na(p)])$pi0, error = \(e) {
            .prevalence(list(p))[[1]]
        })
        share[paste0("K", h)] <- if (is.na(s)) 0 else s
        if (share[[paste0("K", h)]] < basis$minShare) {
            break
        }
        K <- h
    }
    structure(K, share = share)
}

## Basis matrix at times t, without the constant function (group
## intercepts carry the mean); deriv > 0 gives its derivative of that order
## (d^m/dt^m cos(wt) = w^m cos(wt + m pi/2)).
.evalBasis <- function(basis, t, deriv = 0L) {
    P <- basis$period
    B <- switch(
        basis$type,
        fourier = do.call(
            cbind,
            lapply(seq_along(P), \(k) {
                h <- seq_len(basis$K[k])
                w <- 2 * pi * outer(t, h) / P[k] + deriv * pi / 2
                cbind(cos(w), sin(w)) *
                    rep((2 * pi * h / P[k])^deriv, each = length(t))
            })
        ),
        pbspline = {
            nb <- basis$df + 1L
            B <- splines::splineDesign(
                seq(-3, nb + 3) * P / nb,
                t %% P,
                derivs = deriv
            )
            ## splines j and j + nb are the same periodic function
            B <- B[, seq_len(nb), drop = FALSE] +
                cbind(
                    B[, nb + seq_len(3), drop = FALSE],
                    matrix(0, length(t), nb - 3)
                )
            B[, -nb, drop = FALSE]
        },
        bspline = {
            r <- basis$range
            inner <- seq(r[1], r[2], length.out = basis$df - 1)
            k <- c(rep(r[1], 4), inner[-c(1, basis$df - 1)], rep(r[2], 4))
            splines::splineDesign(k, t, derivs = deriv)[, -1, drop = FALSE]
        }
    )
    colnames(B) <- if (basis$type != "fourier") {
        paste0("s", seq_len(ncol(B)))
    } else if (.multiPeriod(basis)) {
        unlist(lapply(seq_along(P), \(k) {
            paste0(
                rep(c("cos", "sin"), each = basis$K[k]),
                seq_len(basis$K[k]),
                "_",
                P[k]
            )
        }))
    } else {
        paste0(rep(c("cos", "sin"), each = basis$K), seq_len(basis$K))
    }
    B
}
