#' Is the second curve the first one shifted in time?
#'
#' For each feature, tests whether the curve of group B is the curve of
#' group A moved by a time shift \eqn{\delta} (and, with `scale = TRUE`,
#' multiplied by a factor \eqn{s \ge 0}), and estimates \eqn{\delta} with a
#' profile interval. A shift is a rotation \eqn{R(\delta)} of each
#' harmonic's cosine and sine coefficients, so the models are, on the fitted
#' Fourier coefficients \eqn{c = (c_A, c_B)} with covariance \eqn{V}:
#' shift, \eqn{c_A = a, c_B = R(\delta) a}; shift and scale,
#' \eqn{c_B = s R(\delta) a}. For each \eqn{\delta} on a grid the
#' generalised least squares fit gives
#' \eqn{Q(\delta) = \min (c - \mu)' V^{-1} (c - \mu)}, and
#' \eqn{\hat\delta} minimises it. \eqn{Q(\hat\delta)} is a Wald statistic
#' for the shape difference left after the shift, on \eqn{2K - (K + 1)}
#' degrees of freedom (one fewer with the scale) for \eqn{K} coefficients
#' per curve, referred to an F distribution on the residual degrees of
#' freedom when the fit stored them and to a chi-squared otherwise. A
#' large p-value says the data are compatible with a pure shift, not that
#' the curves are shifted: a flat or noisy curve is compatible with any
#' shift, which its interval shows.
#'
#' The shifts of all features together are summarised by the
#' nonparametric maximum likelihood estimate of their distribution over
#' the grid (an EM over the grid weights with the profile likelihoods
#' \eqn{\exp(-Q(\delta)/2)}; Kiefer and Wolfowitz 1956; Koenker and Mizera
#' 2014). Unlike a histogram of \eqn{\hat\delta} of the features called
#' different, it uses every feature with its own precision, so the
#' selection of features with a clear change does not push the
#' distribution away from zero. Each feature's posterior under that prior
#' gives `postDelta`, its circular mean, and `postR`, its mean resultant
#' length (1: certain, near 0: uninformative).
#'
#' `sets` (e.g. co-expression modules, GO terms) get a shift and an
#' interval from their features' profiles: `delta` minimises the composite
#' profile \eqn{\sum_i Q_i(\delta)} over the set, a common shift of the
#' set in which each feature counts by its precision (flat features add
#' nothing). The interval is the arc where the composite profile stays
#' within \eqn{c F_{1,\nu}} of its minimum, with \eqn{c = J/H} for
#' features that are not independent (Chandler and Bate 2007; Pace et al.
#' 2011): H is half the curvature of the composite profile and J the
#' variance of its slope, from the features' scores (each squared score
#' divided by \eqn{1 - h_i}, \eqn{h_i} the feature's share of the
#' curvature; MacKinnon and White 1985) plus the correlated noise below,
#' and \eqn{\nu} is the effective number of features less one,
#' \eqn{(\sum w)^2 / \sum w^2 - 1} with w their curvatures
#' (Satterthwaite 1946). Neither uses the distribution of the shifts, so a
#' set's shift is not pulled towards the global one. The interval is never
#' narrower than the likelihood interval, where the composite profile stays
#' within the \eqn{\chi^2_1} quantile of its minimum, as the scores say
#' little when one feature carries most of the curvature. It is the
#' whole period when the composite profile is flat. Noise that differs
#' between the groups and that the fit does not model (individual
#' variation in one group only, say) biases the set's shift by a little
#' per feature, which adds up in large sets.
#'
#' A rotation does not see a feature's own phase or sign, so lagged and
#' anti-phased members of a process count towards the same shift (the
#' point of Laegreid et al. 2003 about processes). A set is compared with
#' all features by its shift (a competitive test): D is the set's shift
#' less the shift of all features (the minimum of their composite
#' profile), and \eqn{D^2} over its variance is referred to
#' \eqn{F_{1,\nu}} with \eqn{\nu} as for the interval. Linearised, D is
#' the set's scores less a share f of the scores of all features, f the
#' set's share of their curvature, over the set's curvature; its variance
#' takes the J of the set's interval,
#' the scores of the other features at the shift of all, and the
#' correlated noise between the two. Correlation between features
#' makes tests against random sets liberal, often by an order of magnitude
#' (Gatti et al. 2010; Wu and Smyth 2012), and for shifts its sign depends
#' on the features' phases: a sample-level deviation moves the estimated
#' shifts of in-phase features together and of anti-phased features in
#' opposite directions, so one inflation factor (CAMERA) does not apply.
#' Instead the covariance of the coefficient errors of features i and j
#' is taken as \eqn{\rho_{ij} V_i^{1/2} V_j^{1/2}}, with \eqn{\rho_{ij}} the
#' correlation of their residuals (`logNorm` after the design and the
#' group x time cell means, so the basis's lack of fit, which features of
#' similar phase share, is not counted as noise; CAMERA likewise removes
#' the full treatment model), and carried to the features' scores by their
#' derivatives (exact for the profile, by the envelope theorem:
#' \eqn{\partial Q(\delta)/\partial c = 2 V^{-1} e(\delta)}). Only the
#' noise correlation is removed: features that share a true shift because
#' they are co-regulated are the signal. The residual correlations ignore
#' the precision weights of counts, as in CAMERA. The test does not use the
#' distribution of the shifts, so it compares sets whatever the number of
#' its support points; `postR` near 1 for every feature, common when the
#' groups do not differ, reflects the prior, not the data. `stat` and `p`
#' are `NA` where the variance of D is below a thousandth of what the
#' model gives, \eqn{(1 - f)/H}: that is no noise, only rounding and the
#' error of the parabolic step (group B a copy of group A, say), and for
#' a set of all features.
#'
#' Sets must be chosen independently of the comparison. A set chosen by
#' the phase of one of the two groups (the features that peak at dawn in
#' group A, say) collects features whose phase in A was estimated too
#' close to that window; group B does not share that error, so D moves
#' away from zero although nothing has shifted. On 100 null splits of one
#' condition in each of two data sets (two pseudo-groups that do not
#' differ), sets fixed in advance gave p < 0.05 for 0.05 to 0.07 of the
#' tests and intervals that covered zero for 0.94 to 0.98, but sets of
#' 3-h windows of one group's peak gave 0.07 to 0.35, with coverage down
#' to 0.77. Take sets from annotation, from other data or from the phase
#' pooled over both groups. Choosing the features on the same data, as
#' the default `features` does, added at most 0.03.
#'
#' The approximation is that of [curveUncertainty()]: the fitted
#' coefficients are taken as normal with covariance `vcov`, which weak
#' curves of low counts satisfy poorly.
#'
#' @param res Output of [compareCurves()] with a Fourier basis of one
#'     period.
#' @param features Row names, or a logical or integer index, of rows of
#'     `res`; the default is the features with a time-varying curve in both
#'     groups.
#' @param scale Also fit the shift with a scale factor.
#' @param step Spacing of the shift grid (time units): one positive
#'     number of at most half the period. It is made to divide the
#'     period: `period / round(period / step)`, the spacing of the nearest
#'     whole number of cells (5 h of a 24-h period becomes 4.8 h, 9.8 h
#'     becomes 12 h), so that the grid is even around the cycle; a step
#'     that divides the period, up to rounding, stays as it is. A step
#'     so small that the grid would have more than `.Machine$integer.max`
#'     points is an error. A coarse grid makes the
#'     shift coarse, and the test of a pure shift can reject when the
#'     true shift falls between two grid points: check on a finer grid.
#'     A grid of two points (a step above a third of the period) gives
#'     the whole period as the interval and no test of a set.
#' @param center Shifts are reported within half a period of `center`
#'     (default 0: from `-period/2` to `period/2`). Set it near the
#'     expected shift when shifts reach half a period, so that a shift of
#'     -13 h is not reported as +11 h (e.g. `center = -6` for advances).
#' @param level Coverage of the profile intervals (F critical values on
#'     the degrees of freedom of the fit, `metadata(res)$df`; chi-square
#'     for fits without) and of the intervals of the `sets` (F critical
#'     values on the effective number of the set's features less one).
#' @param sets Optional named list of character vectors (row names of
#'     `res`) or integer indices of rows.
#' @param minSize Smallest number of analysed features in a set.
#' @param BPPARAM A `BiocParallelParam` for the per-feature fits.
#'
#' @return A `DataFrame` with one row per selected feature: `delta` (the
#'     shift of B relative to A; positive: later in B), `deltaLower`,
#'     `deltaUpper` (the profile interval, an arc that may be wide or the
#'     whole period), `pShift`, `qShift` (the pure shift), `scale`,
#'     `deltaScale`, `pShiftScale`, `qShiftScale` (with the scale),
#'     `postDelta` and `postR`. `metadata()` holds `prior`, the estimated
#'     distribution of the shifts (`delta`, `weight`), `global`, the
#'     circular mean shift of all features and its resultant length, and,
#'     with `sets`, `sets`: a `DataFrame` with `size`, `delta`, `lower`,
#'     `upper` (the set's shift from its features' profiles and its
#'     interval, an arc that may be the whole period), `R` (resultant
#'     length of the mean posterior vector), `inflation` (the variance of
#'     D with the noise correlation over that without), `stat` (\eqn{D^2}
#'     over its variance), `df` (the effective number of the set's
#'     features less one), `p` (F on 1 and `df` degrees of freedom) and
#'     `q` (Benjamini-Hochberg). A selection without features gives the
#'     table without rows, and so does the default selection when no
#'     feature of the fit has a time-varying curve in both groups;
#'     `metadata()` is then empty, as it is when no selected feature is
#'     estimable.
#'
#' @references
#' Kiefer J, Wolfowitz J (1956). Consistency of the maximum likelihood
#' estimator in the presence of infinitely many incidental parameters.
#' Ann Math Stat 27:887-906. \doi{10.1214/aoms/1177728066}
#'
#' Koenker R, Mizera I (2014). Convex optimization, shape constraints,
#' compound decisions, and empirical Bayes rules. J Am Stat Assoc
#' 109:674-685. \doi{10.1080/01621459.2013.869224}
#'
#' Laegreid A, Hvidsten TR, Midelfart H, Komorowski J, Sandvik AK (2003).
#' Predicting gene ontology biological process from temporal gene
#' expression patterns. Genome Res 13:965-979. \doi{10.1101/gr.1144503}
#'
#' Gatti DM, Barry WT, Nobel AB, Rusyn I, Wright FA (2010). Heading down
#' the wrong pathway: on the influence of correlation within gene sets.
#' BMC Genomics 11:574. \doi{10.1186/1471-2164-11-574}
#'
#' Chandler RE, Bate S (2007). Inference for clustered data using the
#' independence loglikelihood. Biometrika 94:167-183.
#' \doi{10.1093/biomet/asm015}
#'
#' MacKinnon JG, White H (1985). Some heteroskedasticity-consistent
#' covariance matrix estimators with improved finite sample properties.
#' J Econom 29:305-325. \doi{10.1016/0304-4076(85)90158-7}
#'
#' Pace L, Salvan A, Sartori N (2011). Adjusting composite likelihood ratio
#' statistics. Stat Sin 21:129-148.
#'
#' Satterthwaite FE (1946). An approximate distribution of estimates of
#' variance components. Biometrics Bull 2:110-114. \doi{10.2307/3002019}
#'
#' Wu D, Smyth GK (2012). Camera: a competitive gene set test accounting
#' for inter-gene correlation. Nucleic Acids Res 40:e133.
#' \doi{10.1093/nar/gks461}
#'
#' @examples
#' set.seed(1)
#' res <- compareCurves(simulateCurves(200),
#'     basis = timeBasis("fourier", K = 2))
#' sh <- curveShift(res, features = res$category == "change")
#' head(sh[, c("delta", "deltaLower", "deltaUpper", "pShift", "pShiftScale")])
#' S4Vectors::metadata(sh)$global
#'
#' @export
curveShift <- function(
    res,
    features = res$category %in% c("unchanged", "change"),
    scale = TRUE,
    step = 0.25,
    center = 0,
    level = 0.95,
    sets = NULL,
    minSize = 10L,
    BPPARAM = BiocParallel::SerialParam()
) {
    .wholeResult(res)
    md <- S4Vectors::metadata(res)
    b <- md$basis
    if (b$type != "fourier" || !.periodic(b)) {
        stop("curveShift() needs a Fourier basis of one period")
    }
    features <- .featureRows(features, res)
    P <- b$period
    if (
        !is.numeric(step) ||
            length(step) != 1L ||
            !is.finite(step) ||
            step <= 0 ||
            step > P / 2
    ) {
        stop("'step' must be one positive number of at most half the period")
    }
    step <- as.double(step)
    ## a step that divides the period: the nearest whole number of cells,
    ## and a step whose ratio is whole up to rounding as it is
    ## (P / (P / step) can differ from step in the last bit: 23.8 / 17
    ## for 1.4, 24.2 / 22 for 1.1)
    n <- round(P / step)
    if (n > .Machine$integer.max) {
        stop("'step' is too small for the period: ", n, " grid points")
    }
    if (abs(P / step - n) > 1e-12 * n) {
        step <- P / n
    }
    iA <- md$gcols$basis[[1]]
    iB <- md$gcols$basis[[2]]
    K <- length(iA)
    j <- c(iA, iB)
    ok <- !is.na(.estimable(md$coef, md$vcov, iA)[, 1]) &
        !is.na(.estimable(md$coef, md$vcov, iB)[, 1])
    ## chol() and solve() of the profile stop on a covariance that is not
    ## positive definite: such features are left out, as inestimable ones
    pd <- \(v) {
        all(is.finite(v)) && tryCatch(is.matrix(chol(v)), error = \(e) FALSE)
    }
    ok <- ok & apply(md$vcov[, j, j, drop = FALSE], 1, pd)
    use <- features[ok[features]]
    ## from the count of cells, which seq() can miss by one near a divisor
    ## (otherwise as seq() computes it, the last point clipped)
    grid <- center +
        pmin(-P / 2 + (0L:(as.integer(n) - 1L)) * step, P / 2 - step)
    Rm <- lapply(grid, \(t) .shiftMatrix(b, t))
    df <- md$df
    ## a worker is sent the coefficients and covariances of its features
    items <- lapply(use, \(i) list(cc = md$coef[i, j], V = md$vcov[i, j, j]))
    fits <- BiocParallel::bplapply(
        items,
        .shiftProfileItem,
        Rm = Rm,
        scale = scale,
        BPPARAM = BPPARAM
    )
    ## the profiles of the features as rows, also for a grid of one point
    ## (where vapply() returns a vector): vapply() checks that each has a
    ## value per grid point
    onGrid <- function(v) {
        matrix(
            vapply(fits, `[[`, numeric(length(grid)), v),
            length(fits),
            length(grid),
            byrow = TRUE,
            dimnames = list(names(fits), NULL)
        )
    }
    Q <- onGrid("Q")
    ## p-value of the shape difference left after a fit with k parameters:
    ## F on the residual df of the feature, chi-square at infinite df and
    ## for fits without df (DESeq2 without `individual`). Each is computed
    ## for its own features, one value per feature: a choice by element on
    ## the single Inf of a fit without df gave every feature the p-value
    ## of the first one
    pval <- function(q, df1, i) {
        if (df1 < 1) {
            return(rep(NA_real_, length(q)))
        }
        d2 <- rep_len(df[i] %||% Inf, length(q))
        fin <- is.finite(d2)
        p <- rep(NA_real_, length(q))
        p[fin] <- stats::pf(q[fin] / df1, df1, d2[fin], lower.tail = FALSE)
        p[!fin] <- stats::pchisq(q[!fin], df1, lower.tail = FALSE)
        p
    }
    ## every column at the length of the selection: a single NA beside a
    ## column of length zero stopped the table of an empty selection
    na <- rep(NA_real_, length(features))
    out <- S4Vectors::DataFrame(
        delta = na,
        deltaLower = na,
        deltaUpper = na,
        pShift = na,
        qShift = na,
        scale = na,
        deltaScale = na,
        pShiftScale = na,
        qShiftScale = na,
        postDelta = na,
        postR = na,
        row.names = rownames(res)[features]
    )
    r <- match(use, features)
    if (length(use)) {
        gi <- max.col(-Q, ties.method = "first")
        Qmin <- Q[cbind(seq_along(gi), gi)]
        out$delta[r] <- grid[gi]
        ## F(1, df) of the fit; the chi-square value at infinite df and for
        ## fits without df (one value per feature: a single one left the
        ## intervals of all features but the first undefined, an error)
        crit <- stats::qf(level, 1, rep_len(df[use] %||% Inf, length(use)))
        ## the profile region as the arc of its deviations from the estimate
        wr <- function(x) (x + P / 2) %% P - P / 2
        arc <- t(vapply(
            seq_along(gi),
            \(k) {
                d <- wr(grid[Q[k, ] <= Qmin[k] + crit[k]] - grid[gi[k]])
                if (max(d) - min(d) >= P - 2 * step - 1e-8 * P) {
                    center + c(-P / 2, P / 2)
                } else {
                    grid[gi[k]] + range(d)
                }
            },
            numeric(2)
        ))
        out$deltaLower[r] <- arc[, 1]
        out$deltaUpper[r] <- arc[, 2]
        out$pShift[r] <- pval(Qmin, K - 1L, use)
        out$qShift[r] <- as.vector(.qvalue(out$pShift[r]))
        if (scale) {
            Qs <- onGrid("Qs")
            S <- onGrid("s")
            gs <- max.col(-Qs, ties.method = "first")
            out$deltaScale[r] <- grid[gs]
            out$scale[r] <- S[cbind(seq_along(gs), gs)]
            out$pShiftScale[r] <- pval(
                Qs[cbind(seq_along(gs), gs)],
                K - 2L,
                use
            )
            if (K > 2L) {
                out$qShiftScale[r] <- as.vector(.qvalue(out$pShiftScale[r]))
            }
        }
        ds <- .shiftDistribution(Q, Qmin, grid, P)
        w <- ds$w
        cx <- ds$cx
        sx <- ds$sx
        out$postDelta[r] <- .wrapPeriod(atan2(sx, cx) * P / (2 * pi), center, P)
        out$postR[r] <- sqrt(cx^2 + sx^2)
        cm <- function(i) {
            c(
                .wrapPeriod(
                    atan2(mean(sx[i]), mean(cx[i])) * P / (2 * pi),
                    center,
                    P
                ),
                sqrt(mean(sx[i])^2 + mean(cx[i])^2)
            )
        }
        g0 <- cm(seq_along(use))
        S4Vectors::metadata(out) <- list(
            prior = data.frame(delta = grid, weight = w),
            global = c(delta = g0[1], R = g0[2])
        )
        if (!is.null(sets)) {
            E <- .shiftResiduals(md, res, use)
            ## the shift of all features, against which the sets are tested
            all <- .setProfile(Q, items, Rm, E, grid, P, center, level)
            ## a set's shift, interval and test from its features' profiles
            prof <- \(i) {
                .setProfile(
                    Q[i, , drop = FALSE],
                    items[i],
                    Rm,
                    E[i, , drop = FALSE],
                    grid,
                    P,
                    center,
                    level
                )
            }
            S4Vectors::metadata(out)$sets <- .shiftSets(
                sets,
                rownames(res)[use],
                use,
                cbind(cx, sx),
                E,
                P,
                minSize,
                prof,
                all
            )
        }
    }
    out
}

## The distribution of the shifts of curveShift(): its weights w on the
## grid, the angles of the grid and the posterior mean vector (cx, sx) of
## every feature.
.shiftDistribution <- function(Q, Qmin, grid, P) {
    ## distribution of the shifts (NPMLE on the grid) and posteriors
    L <- exp(-(Q - Qmin) / 2)
    w <- rep(1 / length(grid), length(grid))
    for (it in seq_len(1000L)) {
        Pm <- L * rep(w, each = nrow(L))
        Pm <- Pm / rowSums(Pm)
        w1 <- colMeans(Pm)
        if (max(abs(w1 - w)) < 1e-8) {
            break
        }
        w <- w1
    }
    ang <- 2 * pi * grid / P
    cx <- drop(Pm %*% cos(ang))
    sx <- drop(Pm %*% sin(ang))
    list(w = w, ang = ang, cx = cx, sx = sx)
}

## The unit residual vectors of the features `use` of a fit, for the set
## summaries of curveShift().
.shiftResiduals <- function(md, res, use) {
    ## unit residual vectors of the analysed features. By row: logNorm has
    ## the rows of the fit, which are those of res (.wholeResult()), and
    ## it has no row names when the input had none
    y <- md$logNorm[use, , drop = FALSE]
    ## pure-error residuals (after the group x time cell means too, as
    ## CAMERA removes the full treatment model): lack of fit of the
    ## basis is shared by features of similar phase and is not noise
    X0 <- md$design
    cellf <- interaction(md$group, md$time, drop = TRUE)
    X1 <- cbind(X0, stats::model.matrix(~ 0 + cellf))
    q1 <- qr(X1)
    E <- t(qr.resid(if (nrow(X1) - q1$rank >= 3) q1 else qr(X0), t(y)))
    E <- E / sqrt(rowSums(E^2))
    E
}

## The workers of curveShift() for one feature (an item: cc, V). They are
## top-level functions, so that a worker is sent its items and the named
## arguments, and not the calling frame with the whole fit.
.shiftProfileItem <- function(it, Rm, scale) {
    .shiftProfile(it$cc, it$V, Rm, scale)
}

## Profile of the shift models for one feature: Q(delta) of the pure shift
## and, with scale, of the shift with a scale factor and its s. For the
## scale, c_A = cos(phi) a and c_B = sin(phi) R a with a profiled out, and
## Q is minimised over phi in [0, pi / 2], s = tan(phi): 0 and Inf are a
## flat curve in group B and in group A. Q(phi) is the residual sum of
## squares of a least-squares fit in whitened coordinates.
##
## Q(phi) can have several minima. With X(phi) = cos(phi) XA + sin(phi) XB
## and theta = 2 phi, X'X is a trigonometric polynomial of degree 1 in
## theta, so the sum of squares that the fit explains is N(theta) /
## D(theta) with D = det(X'X) and N of degree K. Both follow from 2K + 1
## fits, and the stationary points of Q are the roots of N'D - ND', a
## polynomial of degree 4K in exp(i theta). Q is evaluated at those in
## [0, pi / 2] and at both ends, and the lowest is refined between its
## neighbours.
.shiftProfile <- function(cc, V, Rm, scale) {
    K <- length(cc) / 2
    iA <- seq_len(K)
    ## e' V^-1 e = ||U e||^2 with V = C'C, U = C^-T
    U <- backsolve(chol(V), diag(2 * K), transpose = TRUE)
    y <- drop(U %*% cc)
    yy <- sum(y^2)
    XA <- U[, iA, drop = FALSE]
    rss <- function(X) sum(stats::.lm.fit(X, y)$residuals^2)
    qA <- rss(XA)
    M <- 2L * K + 1L
    half <- pi * (seq_len(M) - 1L) / M
    neg <- c((K + 2L):M, seq_len(K + 1L))
    ik <- 1i * (-K:K)
    Q <- Qs <- s <- numeric(length(Rm))
    for (g in seq_along(Rm)) {
        XB <- U[, -iA, drop = FALSE] %*% Rm[[g]]
        Q[g] <- rss(XA + XB)
        if (scale) {
            f <- function(phi) rss(cos(phi) * XA + sin(phi) * XB)
            ## N and D at theta = 2 pi j / M, then their coefficients.
            ## Each is scaled by its largest value, which leaves the
            ## roots where they are and keeps the products finite; D
            ## from the logarithm, since the determinant can overflow
            ed <- vapply(
                half,
                \(phi) {
                    z <- stats::.lm.fit(cos(phi) * XA + sin(phi) * XB, y)
                    c(
                        yy - sum(z$residuals^2),
                        2 * sum(log(abs(diag(z$qr)[iA])))
                    )
                },
                numeric(2)
            )
            D <- exp(ed[2L, ] - max(ed[2L, ]))
            N <- ed[1L, ] * D
            pN <- stats::fft(N / max(abs(N), .Machine$double.xmin))[neg]
            pD <- stats::fft(D)[neg]
            ## N'D - ND' times exp(i 2K theta), by increasing power
            p <- complex(4L * K + 1L)
            for (k in seq_len(M)) {
                j <- k - 1L + seq_len(M)
                p[j] <- p[j] + ik[k] * pN[k] * pD - pN[k] * ik * pD
            }
            ## polyroot() stops when its iteration does not converge
            ## ("root finding code failed"): without roots an even grid
            ph <- tryCatch(
                (Arg(polyroot(p)) %% (2 * pi)) / 2,
                error = \(e) seq(0, pi / 2, length.out = 4L * K + 3L)
            )
            ph <- sort(ph[ph > 0 & ph < pi / 2])
            q <- c(qA, vapply(ph, f, 0), rss(XB))
            ph <- c(0, ph, pi / 2)
            n <- length(ph)
            i <- which.min(q)
            Qs[g] <- q[i]
            s[g] <- if (i == n) Inf else tan(ph[i])
            if (i > 1L && i < n) {
                ## a root is as exact as the root finder: one parabolic
                ## step from it, or a search around it where the root
                ## is not the lowest of three angles
                h <- min(1e-3, ph[i] - ph[i - 1L], ph[i + 1L] - ph[i])
                qm <- f(ph[i] - h)
                qp <- f(ph[i] + h)
                den <- qm - 2 * q[i] + qp
                if (qm < q[i] || qp < q[i] || den <= 0) {
                    o <- stats::optimize(
                        f,
                        c(
                            max(ph[i] - 0.01, ph[i - 1L]),
                            min(ph[i] + 0.01, ph[i + 1L])
                        ),
                        tol = 1e-8
                    )
                    x <- o$minimum
                    qx <- o$objective
                } else {
                    x <- ph[i] + 0.5 * h * (qm - qp) / den
                    qx <- f(x)
                }
                if (qx < q[i]) {
                    Qs[g] <- qx
                    s[g] <- tan(x)
                }
            }
        }
    }
    list(Q = Q, Qs = Qs, s = s)
}

## Circular values x reported within half a period P of center
.wrapPeriod <- function(x, center, P) (x - center + P / 2) %% P - P / 2 + center

## A set's shift from its features' profiles Q (features x grid, #130):
## the minimum of the composite profile CL = sum_i Q_i, refined by one
## parabolic step, and the arc where CL stays within c F(level; 1, nu) of
## it, c = J / H (Chandler and Bate 2007; Pace et al. 2011). H = CL'' / 2;
## J = Var(CL') / 4 from the features' scores Q_i' at the estimate, each
## squared score divided by 1 - h_i, h_i the feature's share of the
## curvature (HC2; MacKinnon and White 1985), plus the correlated noise of
## the residuals E carried by a_i = V_i^(1/2) dQ_i'/dc, as in the set test
## (the scores alone if J is not positive). nu = (sum w)^2 / sum w^2 - 1,
## w the features' curvatures (Satterthwaite 1946). The threshold is at
## least the chi-square quantile, the likelihood interval. The arc takes in
## every grid point below the threshold, as for features, up to the
## crossing beyond the outer one; the whole period when CL is flat or the
## arc covers it. Returns a list: ci (delta, lower, upper) and, unless CL
## is flat, what the set test takes: the estimate delta, J, Jw (its scores
## alone), H, nu and the features' derivatives at the estimate, d1, d2
## and a.
.setProfile <- function(Q, items, Rm, E, grid, P, center, level) {
    G <- length(grid)
    CL <- colSums(Q)
    g <- which.min(CL)
    nb <- (g - 1L + c(-1L, 0L, 1L)) %% G + 1L
    ## the neighbours' offsets, one step or the gap across the seam
    tn <- .wrapPeriod(grid[nb] - grid[g], 0, P)
    pc <- .parabola(tn, matrix(CL[nb], 1))
    whole <- center + c(-P / 2, P / 2)
    ## flat, or a grid of fewer than three points (no curvature)
    if (!isTRUE(pc$c > 0)) {
        return(list(ci = c(.wrapPeriod(grid[g], center, P), whole)))
    }
    x <- -pc$b / (2 * pc$c)
    ## each feature's derivatives at the estimate, from its parabola
    pq <- .parabola(tn, Q[, nb, drop = FALSE])
    d2 <- 2 * pq$c
    d1 <- pq$b + d2 * x
    a <- t(vapply(
        items,
        \(it) {
            ps <- .parabola(tn, .shiftScoreCoef(it$cc, it$V, Rm[nb]))
            ps$b + 2 * ps$c * x
        },
        numeric(length(items[[1]]$cc))
    ))
    w <- pmax(d2, 0)
    Jw <- sum(d1^2 / (1 - pmin(w / sum(w), 0.99))) / 4
    J <- Jw + (sum(crossprod(E, a)^2) - sum(a^2)) / 4
    if (!(J > 0)) {
        J <- Jw
    }
    nu <- max(sum(w)^2 / sum(w^2) - 1, 1)
    ## J / H times the quantile, H = sum(d2) / 2 = pc$c; at least the
    ## likelihood interval, as the scores say little when one feature
    ## carries most of the curvature (review of #141)
    t0 <- max(J / pc$c * stats::qf(level, 1, nu), stats::qchisq(level, 1))
    CLmin <- CL[g] + pc$b * x + pc$c * x^2
    th <- .wrapPeriod(grid[g] + x, center, P)
    arc <- .profileArc(CL, grid, P, g, x, CLmin, t0, sqrt(t0 / pc$c))
    ci <- if (anyNA(arc) || arc[2] - arc[1] >= P - 2 * (grid[2] - grid[1])) {
        c(th, whole)
    } else {
        c(th, th + arc)
    }
    list(
        ci = ci,
        delta = th,
        J = J,
        Jw = Jw,
        H = pc$c,
        nu = nu,
        d1 = d1,
        d2 = d2,
        a = a
    )
}

## The arc of a set's interval as distances (lo, hi) from its estimate
## (grid index g plus x): the crossings of CLmin + t0 on either side
## (`first`: the distance on the parabola of the estimate), widened to every
## grid point below the threshold, as for features, and to the crossing
## beyond the outer one of another component as low. NA: no crossing.
.profileArc <- function(CL, grid, P, g, x, CLmin, t0, first) {
    G <- length(CL)
    ends <- vapply(
        c(1L, -1L),
        \(dir) {
            .profileCrossing(CL, grid, P, g, x, CLmin, t0, first, dir)
        },
        numeric(1)
    )
    low <- which(CL <= CLmin + t0)
    d <- .wrapPeriod(grid[low] - grid[g] - x, 0, P)
    ## from the outer grid point k of another component to the crossing
    ## beyond it, walking from the point j inside k; k itself where it lies
    ## on the threshold (CL[j] + (thr - CL[j]) can round below thr)
    beyond <- \(k, dir) {
        j <- (k - 1L - dir) %% G + 1L
        s <- (dir * (grid[k] - grid[j])) %% P
        .profileCrossing(
            CL,
            grid,
            P,
            j,
            0,
            CL[j],
            CLmin + t0 - CL[j],
            s,
            dir
        ) -
            s
    }
    lo <- -ends[2]
    hi <- ends[1]
    if (isTRUE(max(d, hi) > hi)) {
        hi <- max(d) + beyond(low[which.max(d)], 1L)
    }
    if (isTRUE(min(d, lo) < lo)) {
        lo <- min(d) - beyond(low[which.min(d)], -1L)
    }
    c(lo, hi)
}

## Coefficients b and c of the parabolas y[, 2] + b t + c t^2 through the
## points (t[k], y[, k]), k = 1, 2, 3, t[2] = 0 (a row of y per curve)
.parabola <- function(t, y) {
    s3 <- (y[, 3] - y[, 2]) / t[3]
    s1 <- (y[, 1] - y[, 2]) / t[1]
    cc <- (s3 - s1) / (t[3] - t[1])
    list(b = s3 - cc * t[3], c = cc)
}

## Distance from a set's estimate (grid index g plus x) to where its
## composite profile CL rises t0 above its minimum CLmin in direction dir:
## in the first grid step on the parabola of the estimate (that distance is
## `first`), beyond it on the parabola through the last three points (the
## chord of a convex profile cuts the interval short). Distances between
## grid points as they lie, across the seam too. NA: never.
.profileCrossing <- function(CL, grid, P, g, x, CLmin, t0, first, dir) {
    G <- length(CL)
    thr <- CLmin + t0
    t <- c(0, 0)
    y <- c(CLmin, CLmin)
    for (k in seq_len(G - 1L)) {
        i <- (g - 1L + dir * k) %% G + 1L
        v <- CL[i]
        d <- (dir * (grid[i] - grid[g])) %% P - dir * x
        if (v > thr) {
            if (k == 1L) {
                return(first)
            }
            r <- .parabolaCross(c(t, d), c(y, v), thr)
            if (is.na(r)) {
                r <- t[2] + (thr - y[2]) / (v - y[2]) * (d - t[2])
            }
            return(r)
        }
        t <- c(t[2], d)
        y <- c(y[2], v)
    }
    NA_real_
}

## Where the parabola through the points (t, y) reaches thr between t[2]
## and t[3]; NA if it does not
.parabolaCross <- function(t, y, thr) {
    f01 <- (y[2] - y[1]) / (t[2] - t[1])
    f12 <- (y[3] - y[2]) / (t[3] - t[2])
    c2 <- (f12 - f01) / (t[3] - t[1])
    D <- t[3] - t[2]
    B <- f12 - c2 * D
    disc <- B^2 + 4 * c2 * (thr - y[2])
    ## the root at or after t[2]: valid for a slope B <= 0 at t[2] as well;
    ## with y[2] on the threshold and B < 0, the later root -B / c2
    u <- NA_real_
    den <- B + sqrt(max(disc, 0))
    if (disc >= 0 && den > 0) {
        u <- 2 * (thr - y[2]) / den
    }
    if (disc >= 0 && !(den > 0) && c2 > 0) {
        u <- (sqrt(disc) - B) / (2 * c2)
    }
    if (is.finite(u) && u >= 0 && u <= D) t[2] + u else NA_real_
}

## V^(1/2) dQ(delta)/dc = 2 V^(-1/2) e(delta) of one feature at the shift
## matrices Rm (2K x length(Rm)): the score's sensitivity to whitened noise
.shiftScoreCoef <- function(cc, V, Rm) {
    K <- length(cc) / 2
    W <- solve(V)
    ev <- eigen(V, symmetric = TRUE)
    Vh <- ev$vectors %*% (sqrt(pmax(ev$values, 0)) * t(ev$vectors))
    vapply(
        Rm,
        \(R) {
            M <- rbind(diag(K), R)
            a <- solve(crossprod(M, W %*% M), crossprod(M, W %*% cc))
            drop(Vh %*% (2 * W %*% (cc - M %*% a)))
        },
        numeric(length(cc))
    )
}

## Set summaries: from prof(i) (indices into use; .setProfile() in
## curveShift()) the set's shift and interval, and its test against the
## shift of all features (`all`, their .setProfile()); from the posterior
## vectors v (features x 2) the resultant length of the set's mean.
.shiftSets <- function(sets, ids, use, v, E, P, minSize, prof, all) {
    idx <- lapply(sets, \(s) {
        if (is.character(s)) {
            unique(stats::na.omit(match(s, ids)))
        } else {
            unique(stats::na.omit(match(s, use)))
        }
    })
    idx <- idx[lengths(idx) >= minSize]
    if (!length(idx)) {
        return(NULL)
    }
    EaA <- if (!is.null(all$a)) crossprod(E, all$a)
    st <- t(vapply(
        idx,
        \(i) {
            pr <- prof(i)
            vb <- colMeans(v[i, , drop = FALSE])
            c(
                length(i),
                pr$ci,
                sqrt(sum(vb^2)),
                .setWald(pr, all, i, E, EaA, P)
            )
        },
        numeric(8)
    ))
    colnames(st) <- c(
        "size",
        "delta",
        "lower",
        "upper",
        "R",
        "inflation",
        "stat",
        "df"
    )
    st <- S4Vectors::DataFrame(st, row.names = names(idx))
    st$p <- stats::pf(st$stat, 1, st$df, lower.tail = FALSE)
    st$q <- stats::p.adjust(st$p, "BH")
    st
}

## The competitive test of a set (#130): D = delta_S - delta_all, the set's
## shift (s, its .setProfile()) less that of all features (all). Linearised,
## D = -(U_S - f U_all) / C_S, U the sums of the scores d1, C the sums of
## the curvatures d2 and f = C_S / C_all (both at delta_all), so Var D =
## ((1 - f)^2 4 J_S + f^2 V_R - 2 f (1 - f) C_SR) / (2 H_S)^2: J_S of the
## set's interval, V_R the rest's squared scores at delta_all plus their
## correlation term, C_SR the correlated noise between set and rest (a: the
## scores' derivatives in whitened coefficients, E the residuals). F(1,
## nu_S). Returns the inflation of Var D by the correlated noise, the
## statistic and nu_S; NA where Var D is below a thousandth of the
## model's (group B a copy of group A) or 0 (a set of all features).
.setWald <- function(s, all, i, E, EaA, P) {
    if (is.null(s$J) || is.null(all$J)) {
        return(c(NA_real_, NA_real_, NA_real_))
    }
    f <- sum(all$d2[i]) / sum(all$d2)
    Ei <- E[i, , drop = FALSE]
    EaR <- EaA - crossprod(Ei, all$a[i, , drop = FALSE])
    VwR <- sum(all$d1[-i]^2)
    VR <- VwR + sum(EaR^2) - sum(all$a[-i, ]^2)
    if (!(VR > 0)) {
        VR <- VwR
    }
    CSR <- sum(crossprod(Ei, s$a) * EaR)
    den <- (2 * s$H)^2
    vw <- ((1 - f)^2 * 4 * s$Jw + f^2 * VwR) / den
    v <- ((1 - f)^2 * 4 * s$J + f^2 * VR - 2 * f * (1 - f) * CSR) / den
    if (!(v > 0)) {
        v <- vw
    }
    ## the model's variance of D, (1 - f) / H_S where the other features
    ## curve up; a thousandth of it is no noise, only rounding and the error
    ## of the parabolic step (B a copy of A); 0 for a set of all features
    HR <- max(sum(all$d2[-i]) / 2, 0)
    vm <- ((1 - f)^2 * s$H + f^2 * HR) / s$H^2
    if (!isTRUE(v > 1e-3 * vm)) {
        return(c(NA_real_, NA_real_, s$nu))
    }
    D <- .wrapPeriod(s$delta - all$delta, 0, P)
    c(v / vw, D^2 / v, s$nu)
}
