#' Compare the period of rhythms between conditions
#'
#' For free-running time courses (constant conditions, clock mutants) the
#' groups may differ in period, which a fixed-period basis reads as an
#' unexplained change. Each feature's period is estimated in each group
#' by least squares of a Fourier series with `K` harmonics at
#' \eqn{\tau/h}{tau/h} and a free period \eqn{\tau}{tau} on the log scale
#' (one harmonic: a cosinor; more harmonics fit peaked or skewed
#' waveforms, as mFourfit does): a grid search over `periods` (all
#' features at once, like a Lomb-Scargle periodogram, valid for uneven
#' sampling) refined by parabolic interpolation, with a standard error
#' from the information of the nonlinear model. Every method finds a
#' period in arrhythmic data, so only features rhythmic in both groups of
#' the `contrast` pair (F-test of the series at the nominal `period`,
#' which involves no search over periods, with Storey q-value below
#' `rhythmFDR`, and amplitude at least `ampCutoff`) get an F-test of one
#' period shared by the pair against one period per group (residual sums
#' of squares minimised over the grid, a likelihood ratio test on 1 df),
#' with Storey q-values. The standard errors are descriptive: linearised
#' in the period they are too small with more than one harmonic, so the
#' test does not use them. The test holds its size for Gaussian noise
#' up to `K = 2` (slightly liberal for `K = 3`); on real data over two
#' cycles, replicate splits gave about 0.1 at the 0.05 level for `K = 2`
#' and the nominal size for `K = 1`, so test with `K = 1` unless the
#' waveforms are peaked and the sampling covers three cycles or more. The
#' period of each group
#' as a whole is the minimiser of the residual sum of squares summed over
#' its rhythmic features (`NA` with fewer than 10: an arrhythmic group).
#'
#' Periods need several cycles: in the comparison of Zielinski et al.
#' (2014) about five cycles gave periods to +-0.5 h, three only in
#' favourable conditions, and fewer told circadian from not but resolved
#' small differences poorly; fewer than three cycles are warned about.
#' A drift of the baseline biases every method, so a linear trend is
#' fitted by default (damping of the amplitude is harmless over about
#' three cycles). Sampling every one or two hours is enough. Confirm
#' important differences with a second method built on a different
#' principle (Zielinski et al. recommend, for example, mFourfit with
#' maximum entropy spectral analysis).
#'
#' The tests treat the residuals as independent, which holds for
#' replicated time courses of a few cycles (separate samples at each time)
#' but not for one long, densely sampled series of the same individuals,
#' such as a year of hourly behaviour or activity records: there the
#' residuals are strongly autocorrelated, and the standard errors and
#' p-values are far too small (a year of hourly oyster valve data gave
#' period standard errors of 0.002-0.01 h). For such data report the
#' periods, but test between individuals with `individual`, or aggregate
#' to a few cycles per individual first.
#'
#' @inheritParams compareCurves
#' @param time,group Names of `colData` columns: numeric sampling times
#'     and the groups (two or more; each is fitted on its own).
#' @param contrast Two levels of `group`, the reference first, whose
#'     periods are compared; by default the first two levels.
#' @param period Nominal period; the default grid spans +-25% of it.
#' @param periods Grid of candidate periods.
#' @param K Number of harmonics.
#' @param engine `"edgeR"` for counts (log CPM after TMM normalisation)
#'     or `"limma"` for log-scale data (features with missing values in a
#'     group get `NA` there).
#' @param rhythmFDR FDR level for rhythmicity in each group.
#' @param trend Fit a linear trend with the series (default): over few
#'     cycles a drift otherwise looks like a long period.
#' @param individual Name of a `colData` column of individuals (nested in
#'     the groups) followed over the whole course, or `NULL`. With
#'     individuals, each one's series gets its own period, and the periods
#'     of the `contrast` pair are compared with the individuals as
#'     replicates (limma's moderated t over features; Smyth 2004): the
#'     test for one long series per individual. `periodA` and `periodB`
#'     are then the means of the individuals' periods and `sePeriodA`,
#'     `sePeriodB` their standard errors between individuals; features
#'     need two individuals per group with a period inside the grid.
#'
#' @return A `DataFrame` with one row per feature: for the `contrast`
#'     pair `periodA`, `periodB`, their standard errors `sePeriodA`,
#'     `sePeriodB`, amplitudes (log2, half the peak-to-trough range of the
#'     fitted waveform) `ampA`, `ampB`, `shift` (B minus A), `pPeriod` and
#'     `qPeriod`. `metadata()` holds the period of every group
#'     (`groupPeriod`), the grid, `contrast` and, with `individual`, the
#'     period of every individual (`individualPeriod`, features x
#'     individuals).
#'
#' @references Zielinski T, Moore AM, Troup E, Halliday KJ, Millar AJ
#'     (2014). Strengths and limitations of period estimation methods for
#'     circadian data. PLOS One 9:e96462.
#'
#'     Smyth GK (2004). Linear models and empirical Bayes methods for
#'     assessing differential expression in microarray experiments. Stat
#'     Appl Genet Mol Biol 3:3. doi:10.2202/1544-6115.1027
#'
#' @examples
#' set.seed(1)
#' tt <- rep(seq(0, 94, by = 2), 2)
#' g <- factor(rep(c("A", "B"), each = 48))
#' P <- ifelse(g == "A", 24, 26)
#' mu <- outer(rnorm(100, 5), rep(1, 96)) +
#'     outer(rep(1, 100), cos(2 * pi * tt / P))
#' y <- matrix(rnbinom(length(mu), mu = 2^mu * 10, size = 20), 100)
#' se <- SummarizedExperiment::SummarizedExperiment(list(counts = y),
#'     colData = S4Vectors::DataFrame(time = tt, group = g)
#' )
#' S4Vectors::metadata(comparePeriods(se))$groupPeriod
#'
#' @export
comparePeriods <- function(
    se,
    time = "time",
    group = "group",
    assay = 1L,
    period = 24,
    periods = period * seq(0.75, 1.25, by = 0.005),
    engine = c("edgeR", "limma"),
    ampCutoff = 0.25,
    rhythmFDR = 0.05,
    trend = TRUE,
    K = 1L,
    contrast = NULL,
    individual = NULL
) {
    engine <- match.arg(engine)
    cd <- SummarizedExperiment::colData(se)
    tt <- cd[[time]]
    g <- factor(cd[[group]])
    if (nlevels(g) < 2L) {
        stop("colData column '", group, "' must have two or more levels")
    }
    contrast <- .contrastPair(contrast, g, group)
    K <- as.integer(K)
    if (length(K) != 1L || is.na(K) || K < 1L) {
        stop("'K' must be a positive integer")
    }
    y <- as.matrix(SummarizedExperiment::assay(se, assay))
    L <- if (engine == "limma") {
        y
    } else {
        edgeR::cpm(
            edgeR::normLibSizes(edgeR::DGEList(y)),
            log = TRUE,
            prior.count = 2
        )
    }
    id <- if (!is.null(individual)) factor(cd[[individual]])
    if (!is.null(id) && any(tapply(g, id, \(x) length(unique(x))) > 1L)) {
        stop("individuals must be nested in groups (one group per individual)")
    }
    .checkCycles(tt, id, period)
    fits <- lapply(levels(g), \(l) {
        .periodFit(
            L[, g == l, drop = FALSE],
            tt[g == l],
            periods,
            trend,
            period,
            K
        )
    })
    names(fits) <- levels(g)
    ok <- function(f) {
        (.qvalue(f$pRhythm) < rhythmFDR & f$amp >= ampCutoff) %in% TRUE
    }
    fA <- fits[[contrast[1]]]
    fB <- fits[[contrast[2]]]
    both <- ok(fA) & ok(fB)
    d <- fB$period - fA$period
    p <- .periodF(fA, fB, both, g, contrast, trend, K)
    na <- function(f, x) ifelse(ok(f), x, NA_real_)
    out <- S4Vectors::DataFrame(
        periodA = na(fA, fA$period),
        periodB = na(fB, fB$period),
        sePeriodA = na(fA, fA$se),
        sePeriodB = na(fB, fB$se),
        ampA = fA$amp,
        ampB = fB$amp,
        shift = ifelse(both, d, NA_real_),
        pPeriod = p,
        qPeriod = .qvalue(p),
        row.names = rownames(se)
    )
    ind <- NULL
    if (!is.null(id)) {
        ind <- .periodIndividuals(se, L, tt, id, periods, trend, period, K)
        out <- .periodBetween(out, ind, id, g, contrast, both)
    }
    S4Vectors::metadata(out) <- list(
        groupPeriod = vapply(
            fits,
            \(f) {
                k <- ok(f)
                ## a group period needs rhythmic features (none: arrhythmic group)
                if (sum(k) < 10) {
                    NA_real_
                } else {
                    .refine(colSums(f$rss[k, , drop = FALSE]), periods)
                }
            },
            numeric(1)
        ),
        periods = periods,
        contrast = contrast,
        individualPeriod = ind
    )
    out
}

## The steps of comparePeriods(), in the order they run.

## A warning when the sampling covers fewer than three cycles (of the
## individual with the shortest series, with individuals).
.checkCycles <- function(tt, id, period) {
    cycles <- if (is.null(id)) {
        diff(range(tt)) / period
    } else {
        min(tapply(tt, id, \(x) diff(range(x)))) / period
    }
    if (cycles < 3) {
        warning(
            sprintf(
                "the sampling covers %.1f cycles: periods need about 3 (5 for +-0.5 h at 24 h; Zielinski et al. 2014), and fewer resolve small differences poorly",
                cycles
            ),
            call. = FALSE
        )
    }
}

## The p-values of the difference of the period between the groups of the
## pair, for the features rhythmic in both. fA, fB: their .periodFit().
.periodF <- function(fA, fB, both, g, contrast, trend, K) {
    ## F-test of one period shared by the pair against one per group, from
    ## the residual sums of squares over the grid (the Wald test on the
    ## linearised standard errors is too liberal for K > 1)
    rssSep <- matrixStats::rowMins(fA$rss) + matrixStats::rowMins(fB$rss)
    rssCommon <- matrixStats::rowMins(fA$rss + fB$rss)
    df <- sum(table(g)[contrast]) - 2 * (1 + trend + 2 * K + 1)
    p <- ifelse(
        both,
        stats::pf(
            pmax(rssCommon - rssSep, 0) / (rssSep / df),
            1,
            df,
            lower.tail = FALSE
        ),
        NA_real_
    )
    p
}

## The period of every individual per feature (features x individuals).
.periodIndividuals <- function(se, L, tt, id, periods, trend, period, K) {
    ## one period per individual and feature, compared between the groups
    ## with the individuals as replicates (moderated t): the residuals
    ## within an individual's long series are autocorrelated, the
    ## individuals are independent
    ind <- vapply(
        levels(id),
        \(i) {
            s <- id == i
            P <- .periodFit(
                L[, s, drop = FALSE],
                tt[s],
                periods,
                trend,
                period,
                K
            )$period
            ## a period at the end of the grid is no estimate
            replace(P, P %in% range(periods), NA_real_)
        },
        numeric(nrow(L))
    )
    ind <- matrix(ind, nrow(L), dimnames = list(rownames(se), levels(id)))
    ind
}

## The table `out` with the periods, their difference and its test
## between the individuals of the pair. ind: .periodIndividuals().
.periodBetween <- function(out, ind, id, g, contrast, both) {
    gi <- g[match(levels(id), as.character(id))]
    a <- ind[, gi == contrast[1], drop = FALSE]
    b <- ind[, gi == contrast[2], drop = FALSE]
    n <- function(x) rowSums(!is.na(x))
    est <- both & n(a) >= 2 & n(b) >= 2
    pI <- .periodT(cbind(a, b), rep(0:1, c(ncol(a), ncol(b))))
    pI[!est] <- NA_real_
    se2 <- function(x) apply(x, 1, stats::sd, na.rm = TRUE) / sqrt(n(x))
    out$periodA <- ifelse(est, rowMeans(a, na.rm = TRUE), NA_real_)
    out$periodB <- ifelse(est, rowMeans(b, na.rm = TRUE), NA_real_)
    out$sePeriodA <- ifelse(est, se2(a), NA_real_)
    out$sePeriodB <- ifelse(est, se2(b), NA_real_)
    out$shift <- out$periodB - out$periodA
    out$pPeriod <- pI
    out$qPeriod <- .qvalue(pI)
    out
}

## p-values of the difference of the period between two sets of
## individuals (columns of P, x = 0 or 1), per feature: limma's moderated t
## (robust), or the ordinary t when fewer than three features have a
## residual variance.
.periodT <- function(P, x) {
    fit <- limma::lmFit(P, stats::model.matrix(~x))
    if (sum(is.finite(fit$sigma) & fit$df.residual > 0) >= 3L) {
        return(limma::eBayes(fit, robust = TRUE)$p.value[, 2])
    }
    t <- fit$coefficients[, 2] / (fit$stdev.unscaled[, 2] * fit$sigma)
    2 * stats::pt(abs(t), fit$df.residual, lower.tail = FALSE)
}

## Fourier series of K harmonics with free period (and a linear trend)
## for every row of L (features x samples) at times t: residual sums of
## squares over the grid (features x grid), the refined period, the
## amplitude (half the peak-to-trough range of the fitted waveform) and
## the standard error of the period.
.periodFit <- function(L, t, periods, trend = TRUE, nominal = 24, K = 1L) {
    okRow <- rowSums(is.na(L)) == 0
    Y <- t(L[okRow, , drop = FALSE])
    base <- if (trend) cbind(1, t - mean(t)) else matrix(1, length(t))
    h <- seq_len(K)
    harm <- function(P) {
        w <- 2 * pi * outer(t, h) / P
        cbind(cos(w), sin(w))
    }
    ss <- colSums(Y^2)
    rss <- vapply(
        periods,
        \(P) {
            Q <- qr.Q(qr(cbind(base, harm(P))))
            ss - colSums(crossprod(Q, Y)^2)
        },
        numeric(ncol(Y))
    )
    rss <- matrix(rss, ncol(Y))
    ## rhythm F-test at the nominal period (no search, so no selection bias)
    n <- length(t)
    r0 <- ss - colSums(crossprod(qr.Q(qr(base)), Y)^2)
    Q1 <- qr.Q(qr(cbind(base, harm(nominal))))
    r1 <- ss - colSums(crossprod(Q1, Y)^2)
    d1 <- n - ncol(Q1)
    pRhythm <- stats::pf(
        (r0 - r1) / (2 * K) / (r1 / d1),
        2 * K,
        d1,
        lower.tail = FALSE
    )
    P <- apply(rss, 1, .refine, periods = periods)
    ## coefficients at each feature's period and the information of
    ## (base, cos, sin, period); the waveform on a grid of phases for the
    ## amplitude
    Yt <- t(Y)
    q <- ncol(base)
    ph <- 2 * pi * seq(0, 1, length.out = 97)[-97]
    Hg <- cbind(cos(outer(ph, h)), sin(outer(ph, h)))
    fit <- vapply(
        seq_along(P),
        \(j) {
            X <- cbind(base, harm(P[j]))
            b <- qr.coef(qr(X), Yt[j, ])
            r <- Yt[j, ] - X %*% b
            a <- b[q + h]
            bs <- b[q + K + h]
            ## derivative of the series in the period
            th <- 2 * pi * outer(t, h) / P[j]
            D <- drop((sin(th) * th) %*% a - (cos(th) * th) %*% bs) / P[j]
            J <- cbind(X, D)
            p <- ncol(J)
            ## solve() stops on a singular J'J (the derivative in the period
            ## lies in the span of the harmonics at the sampled times): no
            ## standard error of the period
            V <- tryCatch(solve(crossprod(J)), error = \(e) matrix(NA, p, p)) *
                sum(r^2) /
                (n - p)
            amp <- if (K == 1L) {
                sqrt(a^2 + bs^2)
            } else {
                diff(range(Hg %*% c(a, bs))) / 2
            }
            c(amp, sqrt(V[p, p]))
        },
        numeric(2)
    )
    nr <- nrow(L)
    full <- function(x) replace(rep(NA_real_, nr), which(okRow), x)
    R <- matrix(NA_real_, nr, length(periods))
    R[okRow, ] <- rss
    list(
        period = full(P),
        amp = full(fit[1, ]),
        pRhythm = full(pRhythm),
        se = full(fit[2, ]),
        rss = R
    )
}

## Minimiser of a curve on a grid, refined by a parabola through the grid
## minimum and its neighbours (the grid point at the ends).
.refine <- function(r, periods) {
    i <- which.min(r)
    if (!length(i)) {
        return(NA_real_)
    }
    if (i == 1L || i == length(r)) {
        return(periods[i])
    }
    x <- periods[i + -1:1]
    f <- r[i + -1:1]
    den <- (x[1] - x[2]) * (x[1] - x[3]) * (x[2] - x[3])
    a <- (x[3] * (f[2] - f[1]) + x[2] * (f[1] - f[3]) + x[1] * (f[3] - f[2])) /
        den
    b <- (x[3]^2 *
        (f[1] - f[2]) +
        x[2]^2 * (f[3] - f[1]) +
        x[1]^2 * (f[2] - f[3])) /
        den
    if (a <= 0) periods[i] else -b / (2 * a)
}
