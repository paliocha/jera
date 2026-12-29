## curveUncertainty(), curveTimes() and curveShift() on a fit with one
## harmonic, where every summary has a closed form in the coefficients.

## a limma fit of strong cosines (one harmonic), different in B
fitCosines <- function(n = 40, K = 1) {
    tt <- rep(rep(seq(0, 20, by = 4), each = 3), 2)
    g <- rep(c("A", "B"), each = 18)
    amp <- cbind(stats::runif(n, 1, 2), stats::runif(n, 1, 2))
    ph <- cbind(stats::runif(n, 0, 24), stats::runif(n, 0, 24))
    k <- ifelse(g == "A", 1L, 2L)
    y <- 6 +
        amp[, k] * cos(2 * pi * (rep(tt, each = n) - ph[, k]) / 24) +
        matrix(stats::rnorm(n * length(tt), 0, 0.2), n)
    dimnames(y) <- list(paste0("f", seq_len(n)), paste0("s", seq_along(tt)))
    se <- SummarizedExperiment::SummarizedExperiment(
        list(expr = y),
        colData = S4Vectors::DataFrame(time = tt, group = g)
    )
    compareCurves(
        se,
        engine = "limma",
        method = "test",
        groupVariance = FALSE,
        basis = timeBasis("fourier", K = K)
    )
}

## circular difference within half a period
cdiff <- function(a, b, P = 24) (a - b + P / 2) %% P - P / 2

test_that("curveUncertainty: estimates of the table, delta-method SEs", {
    set.seed(401)
    res <- fitCosines()
    md <- S4Vectors::metadata(res)
    u <- curveUncertainty(
        res,
        features = TRUE,
        nsim = 4000L,
        BPPARAM = BiocParallel::SerialParam(RNGseed = 1L)
    )
    expect_identical(rownames(u), rownames(res))
    for (v in c(
        "ampA",
        "ampB",
        "peakA",
        "peakB",
        "l2",
        "shift",
        "l2Registered"
    )) {
        expect_equal(u[[v]], res[[v]], tolerance = 1e-10)
        expect_true(all(u[[paste0(v, "Lower")]] <= u[[paste0(v, "Upper")]]))
    }
    expect_true(all(u$l2Lower >= 0))
    ## delta method for amplitude and peak of group A (sqrt(a^2 + b^2),
    ## atan2(b, a)), draws are multivariate t: variance df / (df - 2)
    iA <- md$gcols$basis[[1]]
    cf <- md$coef[, iA]
    a <- sqrt(rowSums(cf^2))
    tfac <- md$df / (md$df - 2)
    seAmp <- vapply(
        seq_len(nrow(cf)),
        \(i) {
            g <- cf[i, ] / a[i]
            sqrt(drop(g %*% md$vcov[i, iA, iA] %*% g) * tfac[i])
        },
        0
    )
    sePeak <- vapply(
        seq_len(nrow(cf)),
        \(i) {
            g <- c(-cf[i, 2], cf[i, 1]) / a[i]^2 * 24 / (2 * pi)
            sqrt(drop(g %*% md$vcov[i, iA, iA] %*% g) * tfac[i])
        },
        0
    )
    ## Monte Carlo error of an SD from 4000 draws: about 1-2%. The peak of
    ## each draw is read off the grid (step h = 24 / 96), which adds the
    ## variance of rounding, h^2 / 12.
    expect_equal(u$ampASE, seAmp, tolerance = 0.06)
    expect_equal(u$peakASE, sqrt(sePeak^2 + (24 / 96)^2 / 12), tolerance = 0.06)
    ## a narrower level gives narrower intervals from the same draws
    u8 <- curveUncertainty(
        res,
        features = 1:10,
        nsim = 4000L,
        level = 0.8,
        BPPARAM = BiocParallel::SerialParam(RNGseed = 1L)
    )
    expect_true(all(
        u8$l2Upper - u8$l2Lower < u$l2Upper[1:10] - u$l2Lower[1:10]
    ))
    ## intervals of +-1.96 delta SEs (t quantiles on the df) for the peak
    w <- (u$peakAUpper - u$peakALower) /
        (2 * stats::qt(0.975, md$df) * sePeak / sqrt(tfac))
    expect_equal(median(w), 1, tolerance = 0.05)
})

test_that("curveTimes: one harmonic puts every event a quarter period from the peak", {
    set.seed(402)
    res <- fitCosines()
    expect_message(
        tm <- curveTimes(
            res,
            events = c("on", "off", "rise", "fall"),
            features = TRUE,
            nsim = 200L
        ),
        "peak time plus a constant"
    )
    ## the grid peak is within half a grid step (0.125 h) of the true peak;
    ## the events are interpolated, so they are within that of peak -+ 6
    tol <- 0.13
    expect_lt(max(abs(cdiff(tm$onA, res$peakA - 6))), tol)
    expect_lt(max(abs(cdiff(tm$offA, res$peakA + 6))), tol)
    expect_lt(max(abs(cdiff(tm$riseA, res$peakA - 6))), tol)
    expect_lt(max(abs(cdiff(tm$fallB, res$peakB + 6))), tol)
    ## the shift of every event is the shift of the curve
    expect_lt(max(abs(cdiff(tm$onShift, res$shift))), 0.01)
    expect_lt(max(abs(cdiff(tm$fallShift, res$shift))), 0.01)
    expect_true(all(tm$onAPDef >= 0 & tm$onAPDef <= 1))
    expect_true(all(tm$onShiftP > 0 & tm$onShiftP <= 1))
    ## at a quarter of the range: cos = -1/2, a third of a period early
    md <- S4Vectors::metadata(res)
    cf <- md$coef[, md$gcols$basis[[1]]]
    pk <- (atan2(cf[, 2], cf[, 1]) * 12 / pi) %% 24
    q <- curveTimes(res, "on", frac = 0.25, features = TRUE, nsim = 20L)
    expect_lt(max(abs(cdiff(q$onA, pk - 8))), 0.01)
    ## curves with a range below minRange have no events
    big <- curveTimes(res, "on", minRange = 10, features = 1:3, nsim = 20L)
    expect_true(all(is.na(big$onA) & is.na(big$onShift)))
    expect_true(all(big$onAPDef == 0))
})

test_that("curveShift: with the scale, the shift and scale of one harmonic are exact", {
    set.seed(403)
    res <- fitCosines()
    md <- S4Vectors::metadata(res)
    cA <- md$coef[, md$gcols$basis[[1]]]
    cB <- md$coef[, md$gcols$basis[[2]]]
    sh <- curveShift(res, features = TRUE, step = 0.05)
    expect_identical(rownames(sh), rownames(res))
    ## two coefficients per curve: B = s R(delta) A fits exactly
    dph <- (atan2(cB[, 2], cB[, 1]) - atan2(cA[, 2], cA[, 1])) * 12 / pi
    ## on the grid of shifts: within half a step
    expect_lt(max(abs(cdiff(sh$deltaScale, dph))), 0.026)
    ## the scale is the least-squares one at the shift on the grid, also
    ## far from 1 (here 0.6 to 2)
    expect_equal(
        sh$scale,
        unname(sqrt(rowSums(cB^2) / rowSums(cA^2))),
        tolerance = 1e-3
    )
    expect_true(all(sh$deltaLower <= sh$delta & sh$delta <= sh$deltaUpper))
    expect_equal(sum(S4Vectors::metadata(sh)$prior$weight), 1, tolerance = 1e-8)
    expect_true(all(sh$postR >= 0 & sh$postR <= 1))
})

## Ten times with one gap of a fifth of the period (from 19.2 to 24 h),
## three replicates: strong cosines whose peaks in group A are spread
## evenly around the cycle; feature 1 has no observations in group B.
gapData <- function(n = 120) {
    tt <- rep(rep(seq(0, 19.2, length.out = 10), each = 3), 2)
    g <- rep(c("A", "B"), each = 30)
    ph <- cbind(seq(0, 24, length.out = n + 1)[-1], stats::runif(n, 0, 24))
    k <- ifelse(g == "A", 1L, 2L)
    y <- 6 +
        1.5 * cos(2 * pi * (rep(tt, each = n) - ph[, k]) / 24) +
        matrix(stats::rnorm(n * length(tt), 0, 0.2), n)
    y[1, g == "B"] <- NA
    dimnames(y) <- list(paste0("f", seq_len(n)), paste0("s", seq_along(tt)))
    se <- SummarizedExperiment::SummarizedExperiment(
        list(expr = y),
        colData = S4Vectors::DataFrame(time = tt, group = g)
    )
    list(se = se, phase = ph)
}

test_that("largestGap: each group's largest gap around the cycle, flagged by both rules", {
    gap <- \(t, g = rep("A", length(t)), basis = timeBasis()) {
        jera:::.largestGap(t, factor(g), basis)
    }
    ## evenly spaced: never flagged, though 4 h is more than 1/8 of 24 h
    even <- gap(seq(0, 20, by = 4))
    expect_identical(even$length, 4)
    expect_identical(even$median, 4)
    expect_false(even$flagged)
    expect_no_warning(gap(seq(0, 22, by = 2)))
    ## two cycles at slightly different times of day: more than twice the
    ## smallest gap, but not twice the median
    expect_false(gap(c(seq(0, 20, 4), 24.5 + seq(0, 20, 4)))$flagged)
    ## a gap across the end of the period, less than twice the median
    late <- gap(c(2, 6, 10, 14, 18, 24))
    expect_identical(
        unlist(late[1, -1]),
        c(start = 18, end = 0, length = 6, median = 4, flagged = 0)
    )
    ## the gap of a fifth of the period in one group only, times pooled
    ## over two cycles
    tm <- seq(0, 19.2, length.out = 10)
    expect_warning(
        two <- gap(
            c(tm, tm + 24, seq(0, 22, by = 2)),
            rep(c("A", "B"), c(20, 12))
        ),
        "no samples over a part of the cycle.*group 'A' from time 19.2 to 0\\)"
    )
    expect_identical(two$group, c("A", "B"))
    expect_equal(two$start, c(19.2, 0))
    expect_equal(two$end, c(0, 2))
    expect_equal(two$length, c(4.8, 2))
    ## the times are rounded to 6 decimals
    expect_equal(two$median, c(19.2 / 9, 2), tolerance = 1e-6)
    expect_identical(two$flagged, c(TRUE, FALSE))
    ## long, but not more than 1/8 of the period
    expect_false(gap(c(seq(0, 21, by = 0.5), 23.5))$flagged)
    ## a gap of exactly twice the median is flagged: half a cycle after
    ## three times, and one missing time of six, eight or twelve evenly
    ## spaced ones
    expect_warning(
        half <- gap(c(0, 6, 12)),
        "at least 1.9 times the median gap.*from time 12 to 0\\)"
    )
    expect_identical(
        unlist(half[1, -1]),
        c(start = 12, end = 0, length = 12, median = 6, flagged = 1)
    )
    expect_warning(gap(seq(0, 16, by = 4)), "from time 16 to 0\\)")
    expect_warning(gap(setdiff(seq(0, 21, by = 3), 9)), "from time 6 to 12\\)")
    expect_warning(gap(seq(0, 20, by = 2)), "from time 20 to 0\\)")
    expect_warning(gap(seq(0, 12, by = 3)), "from time 12 to 0\\)")
    ## whatever the missing time and the unit of time: with a period of 1
    ## (time in days) the times are not multiples of 1e-6, and the
    ## tolerance covers their rounding
    day <- timeBasis(period = 1)
    for (n in c(6, 8, 12)) {
        at <- (seq_len(n) - 1) / n
        one <- vapply(
            at,
            \(m) {
                suppressWarnings(gap(setdiff(at, m), basis = day))$flagged
            },
            NA
        )
        expect_identical(one, rep(TRUE, n))
        expect_false(gap(at, basis = day)$flagged)
    }
    ## two rates, every 2 h and every 4 h: the 4 h are twice the median,
    ## and the three gaps of 4 h are given
    expect_warning(
        two <- gap(c(seq(0, 12, by = 2), 16, 20)),
        "from time 12 to 16, group 'A' from time 16 to 20, group 'A' from time 20 to 0\\)"
    )
    expect_identical(two$start, c(12, 16, 20))
    expect_identical(two$flagged, rep(TRUE, 3))
    ## but not at 1/8 of the period and no more: one of sixteen times
    one16 <- gap(setdiff(seq(0, 22.5, by = 1.5), 9))
    expect_identical(c(one16$length, one16$median), c(3, 1.5))
    expect_false(one16$flagged)
    ## at every position, also where the times are not multiples of 1e-6
    ## (a period of 1/3: rounding flagged seven of the sixteen)
    at <- (0:15) / 48
    third <- timeBasis(period = 1 / 3)
    expect_false(any(vapply(
        at,
        \(m) {
            gap(setdiff(at, m), basis = third)$flagged
        },
        NA
    )))
    ## silent where the long gaps make up the median: two times in a
    ## cycle, two clusters of times (help)
    expect_false(gap(c(0, 4))$flagged)
    expect_false(gap(c(0, 8))$flagged)
    expect_false(gap(c(0, 1, 12, 13))$flagged)
    ## two gaps of equal length, both given
    expect_warning(
        gap(c(0, 1, 2, 12, 13, 14)),
        "from time 2 to 12, group 'A' from time 14 to 0\\)"
    )
    ## times recorded as sampled (#169): one missing time is flagged at
    ## every position, the gap 1.91 to 2.08 times the median
    s <- c(0, 4.1, 8, 12.05, 16, 19.9)
    rec <- lapply(seq_along(s), \(i) suppressWarnings(gap(s[-i])))
    expect_identical(vapply(rec, \(x) all(x$flagged), NA), rep(TRUE, 6))
    expect_identical(vapply(rec, nrow, 1L), rep(1L, 6))
    ## eight times every 3 h, recorded as sampled, two missing: both gaps
    ## of 6 h (1.95 times the median) are given
    two <- suppressWarnings(gap(c(0, 6, 9.05, 12, 18, 21.1)))
    expect_identical(two$start, c(0, 12))
    expect_identical(two$flagged, c(TRUE, TRUE))
    ## a gap of 0.95 of the largest is among the longest, one shorter not
    expect_identical(
        suppressWarnings(gap(c(0, 6, 9, 12, 15, 18.3)))$start,
        c(0, 18.3)
    )
    short <- suppressWarnings(gap(c(0, 6, 9, 12, 15, 18.31)))
    expect_identical(short$start, 0)
    expect_true(short$flagged)
    ## a group that is not flagged keeps one row, the first largest gap
    expect_identical(nrow(gap(c(0, 4, 12, 16))), 1L)
    ## no cycle to go around
    expect_null(gap(1:10, basis = timeBasis("bspline")))
    expect_null(gap(
        1:10,
        basis = timeBasis(K = c(1, 1), period = c(24, 12.42))
    ))
})

test_that("largestGap: the warning of a fit, and the peaks and troughs inside the gap", {
    set.seed(404)
    d <- gapData()
    expect_warning(
        res <- compareCurves(
            d$se,
            engine = "limma",
            method = "test",
            groupVariance = FALSE
        ),
        "group 'A' from time 19.2 to 0, group 'B' from time 19.2 to 0"
    )
    lg <- S4Vectors::metadata(res)$largestGap
    expect_identical(
        names(lg),
        c("group", "start", "end", "length", "median", "flagged")
    )
    expect_equal(lg$length, c(4.8, 4.8))
    expect_identical(lg$flagged, c(TRUE, TRUE))
    u <- curveUncertainty(res, features = TRUE, nsim = 20L)
    ## the true peak or trough at least 1 h inside the gap (19.2 to 24),
    ## and both at least 1 h outside it
    past <- cbind(d$phase - 19.2, d$phase - 19.2 + 12) %% 24
    inside <- cbind(
        A = rowSums(past[, c(1, 3)] > 1 & past[, c(1, 3)] < 3.8) > 0,
        B = rowSums(past[, c(2, 4)] > 1 & past[, c(2, 4)] < 3.8) > 0
    )
    outside <- cbind(
        A = rowSums(past[, c(1, 3)] > 5.8 & past[, c(1, 3)] < 23) == 2,
        B = rowSums(past[, c(2, 4)] > 5.8 & past[, c(2, 4)] < 23) == 2
    )
    expect_gt(sum(inside[, "A"]), 20)
    expect_true(all(u$peakInGapA[inside[, "A"]]))
    expect_false(any(u$peakInGapA[outside[, "A"]]))
    expect_true(all(u$peakInGapB[inside[, "B"] & seq_len(nrow(u)) > 1L]))
    expect_false(any(u$peakInGapB[outside[, "B"] & seq_len(nrow(u)) > 1L]))
    ## no curve in group B of feature 1
    expect_identical(is.na(u$peakInGapB), seq_len(nrow(u)) == 1L)
    expect_false(anyNA(u$peakInGapA))
    ## curveTimes() has the same two columns, for the features asked for
    tm <- suppressMessages(curveTimes(res, features = 1:30, nsim = 20L))
    expect_identical(tm$peakInGapA, u$peakInGapA[1:30])
    expect_identical(tm$peakInGapB, u$peakInGapB[1:30])
    ## a basis that is not periodic: no element, no warning, no columns
    expect_no_warning(
        sp <- compareCurves(
            d$se,
            engine = "limma",
            method = "test",
            groupVariance = FALSE,
            basis = timeBasis("bspline", df = 3)
        ),
        message = "no samples over"
    )
    expect_null(S4Vectors::metadata(sp)$largestGap)
    expect_false(any(grepl(
        "peakInGap",
        names(curveUncertainty(sp, 2:6, nsim = 20L))
    )))
})

## Peaks and troughs on the 96 grid points of the period P (one feature
## per grid point, both groups alike) at the times `tt` (in hours of a
## 24-h cycle, scaled to P), two replicates; little noise, so that the
## fitted peak is the true one.
gridPeaks <- function(tt, P = 24, peak = (0:95) / 96 * 24, ttB = tt) {
    g <- rep(c("A", "B"), 2 * c(length(tt), length(ttB)))
    tt <- rep(c(tt, ttB), each = 2) * P / 24
    y <- 6 +
        cos(2 * pi * outer(peak * P / 24, tt, \(p, t) t - p) / P) +
        matrix(stats::rnorm(length(peak) * length(tt), 0, 1e-3), length(peak))
    dimnames(y) <- list(
        paste0("f", seq_along(peak)),
        paste0("s", seq_along(tt))
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        list(expr = y),
        colData = S4Vectors::DataFrame(time = tt, group = g)
    )
    compareCurves(
        se,
        engine = "limma",
        method = "test",
        groupVariance = FALSE,
        basis = timeBasis(K = 1, period = P)
    )
}

test_that("largestGap: several gaps of the largest length, a peak in any is marked (#167)", {
    set.seed(406)
    ## gaps 9 to 15 and 18 to 0; peaks at 12, 21 and 3 (trough at 15, on
    ## the edge)
    expect_warning(
        res <- gridPeaks(c(0, 3, 6, 9, 15, 18), peak = c(12, 21, 3)),
        "group 'A' from time 9 to 15, group 'A' from time 18 to 0, group 'B'"
    )
    lg <- S4Vectors::metadata(res)$largestGap
    expect_identical(lg$group, c("A", "A", "B", "B"))
    expect_identical(lg$start, c(9, 18, 9, 18))
    expect_identical(lg$flagged, rep(TRUE, 4))
    u <- curveUncertainty(res, features = TRUE, nsim = 20L)
    expect_identical(u$peakInGapA, c(TRUE, TRUE, FALSE))
    expect_identical(u$peakInGapB, c(TRUE, TRUE, FALSE))
    tm <- suppressMessages(curveTimes(res, features = 1:3, nsim = 20L))
    expect_identical(tm$peakInGapA, c(TRUE, TRUE, FALSE))
    ## two rates: gaps 12 to 16, 16 to 20 and 20 to 0; peaks at 14, 18
    ## and 22, and at 4 (trough at 16, on the edge)
    res <- suppressWarnings(
        gridPeaks(c(seq(0, 12, by = 2), 16, 20), peak = c(14, 18, 22, 4))
    )
    expect_identical(
        S4Vectors::metadata(res)$largestGap$start,
        c(12, 16, 20, 12, 16, 20)
    )
    u <- curveUncertainty(res, features = TRUE, nsim = 20L)
    expect_identical(u$peakInGapA, c(TRUE, TRUE, TRUE, FALSE))
    ## each group its own gaps: A with gaps 9 to 15 and 18 to 0, B every
    ## 3 h with one gap, 9 to 15
    res <- suppressWarnings(gridPeaks(
        c(0, 3, 6, 9, 15, 18),
        peak = c(21, 12),
        ttB = setdiff(seq(0, 21, by = 3), 12)
    ))
    expect_identical(
        S4Vectors::metadata(res)$largestGap$group,
        c("A", "A", "B")
    )
    u <- curveUncertainty(res, features = TRUE, nsim = 20L)
    expect_identical(u$peakInGapA, c(TRUE, TRUE))
    expect_identical(u$peakInGapB, c(FALSE, TRUE))
    tm <- suppressMessages(curveTimes(res, features = 1:2, nsim = 20L))
    expect_identical(tm$peakInGapB, c(FALSE, TRUE))
})

test_that("peakInGap: the same at every unit of time (#168)", {
    ## twelve evenly spaced times, the eighth missing: the gap 12 to 16 h
    ## holds 15 grid points strictly inside, for the peak and the trough
    tt <- seq(0, 22, by = 2)[-8]
    at <- lapply(c(24, 1, 0.25), \(P) {
        set.seed(407)
        res <- suppressWarnings(gridPeaks(tt, P = P))
        u <- curveUncertainty(res, features = TRUE, nsim = 20L)
        u[, c("peakInGapA", "peakInGapB")]
    })
    expect_identical(sum(at[[1]]$peakInGapA), 30L)
    expect_identical(at[[2]], at[[1]])
    expect_identical(at[[3]], at[[1]])
})

test_that("largestGap: evenly spaced times give no warning and no peak in a gap", {
    set.seed(405)
    expect_no_warning(res <- fitCosines(), message = "no samples over")
    expect_false(any(S4Vectors::metadata(res)$largestGap$flagged))
    u <- curveUncertainty(res, features = TRUE, nsim = 20L)
    expect_false(any(u$peakInGapA | u$peakInGapB))
    ## melica: gaps of 4 h, all equal
    data(melica, package = "jera", envir = environment())
    lg <- jera:::.largestGap(melica$ZT, factor(melica$photoperiod), timeBasis())
    expect_identical(lg$length, c(4, 4))
    expect_identical(lg$flagged, c(FALSE, FALSE))
})

## Six times, three replicates: group A a strong cosine in every feature;
## group B at `ratio` times its amplitude, 3 h later, and flat in the
## features `flatB`; group A flat in the features `flatA`.
ratioData <- function(n = 60, ratio = 1, flatA = NULL, flatB = NULL) {
    tt <- rep(rep(seq(0, 20, by = 4), each = 3), 2)
    g <- rep(c("A", "B"), each = 18)
    amp <- stats::runif(n, 1, 2)
    amp <- cbind(replace(amp, flatA, 0), replace(ratio * amp, flatB, 0))
    ph <- stats::runif(n, 0, 24)
    ph <- cbind(ph, ph + 3)
    k <- ifelse(g == "A", 1L, 2L)
    y <- 6 +
        amp[, k] * cos(2 * pi * (rep(tt, each = n) - ph[, k]) / 24) +
        matrix(stats::rnorm(n * length(tt), 0, 0.2), n)
    dimnames(y) <- list(paste0("f", seq_len(n)), paste0("s", seq_along(tt)))
    SummarizedExperiment::SummarizedExperiment(
        list(expr = y),
        colData = S4Vectors::DataFrame(time = tt, group = g)
    )
}

test_that("peakDefined: FALSE where the amplitude interval includes zero", {
    set.seed(406)
    se <- ratioData(flatB = 1:20)
    res <- compareCurves(
        se,
        engine = "limma",
        method = "test",
        groupVariance = FALSE
    )
    u <- curveUncertainty(
        res,
        features = TRUE,
        BPPARAM = BiocParallel::SerialParam(RNGseed = 1L)
    )
    expect_identical(u$peakDefinedA, !(u$ampALower <= 0 & u$ampAUpper >= 0))
    expect_identical(u$peakDefinedB, !(u$ampBLower <= 0 & u$ampBUpper >= 0))
    expect_true(all(u$peakDefinedA))
    expect_true(all(u$peakDefinedB[21:60]))
    ## flat in B: the interval includes zero in most (it is liberal at
    ## zero), and the peak, still given, has an SE several times that of
    ## the clear curves
    expect_lt(mean(u$peakDefinedB[1:20]), 0.25)
    expect_false(anyNA(u$peakB))
    expect_gt(median(u$peakBSE[1:20]), 3 * median(u$peakBSE[21:60]))
    ## not in curveTimes(), whose events of flat curves are NA
    tm <- suppressMessages(curveTimes(res, features = 1:25, nsim = 50L))
    expect_false(any(grepl("peakDefined", names(tm))))
    expect_true(all(is.na(tm$onB[1:20])))
    ## nor for a basis whose amplitude intervals are not signed
    sp <- compareCurves(
        se,
        engine = "limma",
        method = "test",
        groupVariance = FALSE,
        basis = timeBasis("bspline", df = 3)
    )
    expect_false(any(grepl(
        "peakDefined",
        names(curveUncertainty(sp, 1:5, nsim = 20L))
    )))
})

test_that("ampRatio: the ratio of the amplitudes, with an interval that covers the truth", {
    set.seed(407)
    ## group B at 0.3 times the amplitude of A; features 1 to 20 are flat
    ## in A
    res <- compareCurves(
        ratioData(120, ratio = 0.3, flatA = 1:20),
        engine = "limma",
        method = "test",
        groupVariance = FALSE
    )
    u <- curveUncertainty(
        res,
        features = TRUE,
        BPPARAM = BiocParallel::SerialParam(RNGseed = 1L)
    )
    expect_equal(u$ampRatio, u$ampB / u$ampA)
    expect_false("ampRatioSE" %in% names(u))
    ## next to the amplitudes
    after <- \(u) names(u)[match("ampBUpper", names(u)) + 1:3]
    expect_identical(after(u), c("ampRatio", "ampRatioLower", "ampRatioUpper"))
    ## no features (the default selection of a fit without calls): a table
    ## without rows and without the columns of draws, as before
    none <- curveUncertainty(res, features = integer(0))
    expect_identical(nrow(none), 0L)
    expect_false(any(c("ampA", "ampRatio") %in% names(none)))
    expect_identical(nrow(curveUncertainty(res, features = FALSE)), 0L)
    i <- 21:120
    expect_equal(median(u$ampRatio[i]), 0.3, tolerance = 0.05)
    expect_gt(mean(u$ampRatioLower[i] <= 0.3 & u$ampRatioUpper[i] >= 0.3), 0.9)
    expect_true(all(
        u$ampRatioLower[i] < u$ampRatio[i] & u$ampRatio[i] < u$ampRatioUpper[i]
    ))
    ## no bounds where the interval of ampA includes zero: in most of the
    ## features that are flat in A (the interval is liberal at zero), in
    ## none of the others
    expect_identical(
        is.na(u$ampRatioLower),
        u$ampALower <= 0 & u$ampAUpper >= 0
    )
    expect_identical(is.na(u$ampRatioUpper), is.na(u$ampRatioLower))
    expect_gt(mean(is.na(u$ampRatioLower[1:20])), 0.75)
    expect_false(anyNA(u$ampRatioLower[i]))
    ## a narrower level gives a narrower interval
    u8 <- curveUncertainty(
        res,
        features = 21:30,
        level = 0.8,
        BPPARAM = BiocParallel::SerialParam(RNGseed = 1L)
    )
    expect_true(all(
        u8$ampRatioUpper - u8$ampRatioLower <
            (u$ampRatioUpper - u$ampRatioLower)[21:30]
    ))
    ## a basis without signed amplitudes: the ratio of the unsigned draws
    sp <- compareCurves(
        ratioData(20, ratio = 0.3),
        engine = "limma",
        method = "test",
        groupVariance = FALSE,
        basis = timeBasis("bspline", df = 3)
    )
    us <- curveUncertainty(sp, features = TRUE, nsim = 100L)
    expect_equal(us$ampRatio, us$ampB / us$ampA)
    expect_identical(after(us), after(u))
    expect_true(all(us$ampRatioLower > 0 & us$ampRatioLower < us$ampRatioUpper))
})
