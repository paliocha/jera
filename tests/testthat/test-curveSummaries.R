## curveUncertainty(), curveTimes() and curveShift() on a fit with one
## harmonic, where every summary has a closed form in the coefficients.

## a limma fit of strong cosines (one harmonic), different in B
fitCosines <- function(n = 40, K = 1) {
    tt <- rep(rep(seq(0, 20, by = 4), each = 3), 2)
    g <- rep(c("A", "B"), each = 18)
    amp <- cbind(stats::runif(n, 1, 2), stats::runif(n, 1, 2))
    ph <- cbind(stats::runif(n, 0, 24), stats::runif(n, 0, 24))
    k <- ifelse(g == "A", 1L, 2L)
    y <- 6 + amp[, k] * cos(2 * pi * (rep(tt, each = n) - ph[, k]) / 24) +
        matrix(stats::rnorm(n * length(tt), 0, 0.2), n)
    dimnames(y) <- list(paste0("f", seq_len(n)), paste0("s", seq_along(tt)))
    se <- SummarizedExperiment::SummarizedExperiment(list(expr = y),
        colData = S4Vectors::DataFrame(time = tt, group = g)
    )
    compareCurves(se,
        engine = "limma", method = "test", groupVariance = FALSE,
        basis = timeBasis("fourier", K = K)
    )
}

## circular difference within half a period
cdiff <- function(a, b, P = 24) (a - b + P / 2) %% P - P / 2

test_that("curveUncertainty: estimates of the table, delta-method SEs", {
    set.seed(401)
    res <- fitCosines()
    md <- S4Vectors::metadata(res)
    u <- curveUncertainty(res,
        features = TRUE, nsim = 4000L,
        BPPARAM = BiocParallel::SerialParam(RNGseed = 1L)
    )
    expect_identical(rownames(u), rownames(res))
    for (v in c("ampA", "ampB", "peakA", "peakB", "l2", "shift", "l2Registered")) {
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
    seAmp <- vapply(seq_len(nrow(cf)), function(i) {
        g <- cf[i, ] / a[i]
        sqrt(drop(g %*% md$vcov[i, iA, iA] %*% g) * tfac[i])
    }, 0)
    sePeak <- vapply(seq_len(nrow(cf)), function(i) {
        g <- c(-cf[i, 2], cf[i, 1]) / a[i]^2 * 24 / (2 * pi)
        sqrt(drop(g %*% md$vcov[i, iA, iA] %*% g) * tfac[i])
    }, 0)
    ## Monte Carlo error of an SD from 4000 draws: about 1-2%. The peak of
    ## each draw is read off the grid (step h = 24 / 96), which adds the
    ## variance of rounding, h^2 / 12.
    expect_equal(u$ampASE, seAmp, tolerance = 0.06)
    expect_equal(u$peakASE, sqrt(sePeak^2 + (24 / 96)^2 / 12), tolerance = 0.06)
    ## a narrower level gives narrower intervals from the same draws
    u8 <- curveUncertainty(res,
        features = 1:10, nsim = 4000L, level = 0.8,
        BPPARAM = BiocParallel::SerialParam(RNGseed = 1L)
    )
    expect_true(all(u8$l2Upper - u8$l2Lower < u$l2Upper[1:10] - u$l2Lower[1:10]))
    ## intervals of +-1.96 delta SEs (t quantiles on the df) for the peak
    w <- (u$peakAUpper - u$peakALower) / (2 * stats::qt(0.975, md$df) * sePeak / sqrt(tfac))
    expect_equal(median(w), 1, tolerance = 0.05)
})

test_that("curveTimes: one harmonic puts every event a quarter period from the peak", {
    set.seed(402)
    res <- fitCosines()
    expect_message(
        tm <- curveTimes(res,
            events = c("on", "off", "rise", "fall"),
            features = TRUE, nsim = 200L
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
    ## the scale comes from a fixed number of alternating least-squares
    ## steps from s = 1, close but not exact for scales far from 1
    re <- abs(sh$scale / sqrt(rowSums(cB^2) / rowSums(cA^2)) - 1)
    expect_lt(median(re), 1e-3)
    expect_lt(max(re), 0.05)
    expect_true(all(sh$deltaLower <= sh$delta & sh$delta <= sh$deltaUpper))
    expect_equal(sum(S4Vectors::metadata(sh)$prior$weight), 1, tolerance = 1e-8)
    expect_true(all(sh$postR >= 0 & sh$postR <= 1))
})
