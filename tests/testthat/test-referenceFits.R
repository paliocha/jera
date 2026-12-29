## Values of compareCurves(method = "test") against fits made here with
## limma and stats, for log-scale data (engine = "limma", one variance for
## both groups). The curves are invariant to the parametrisation of the
## basis, so a basis built here spans the same space as the package's.

## log-scale data: features with a cosine of their own in each group
simLog <- function(n = 120, times = seq(0, 22, by = 2), nRep = 2) {
    tt <- rep(rep(times, each = nRep), 2)
    g <- rep(c("A", "B"), each = length(times) * nRep)
    amp <- matrix(stats::runif(2 * n, 0, 1.5), n)
    amp[seq_len(n / 3), ] <- 0
    ph <- matrix(stats::runif(2 * n, 0, 24), n)
    k <- ifelse(g == "A", 1L, 2L)
    y <- 6 +
        amp[, k] * cos(2 * pi * (rep(tt, each = n) - ph[, k]) / 24) +
        0.3 * cos(4 * pi * (rep(tt, each = n) - ph[, k]) / 24) +
        matrix(stats::rnorm(n * length(tt)), n) * stats::runif(n, 0.15, 0.6)
    dimnames(y) <- list(paste0("f", seq_len(n)), paste0("s", seq_along(tt)))
    SummarizedExperiment::SummarizedExperiment(
        list(expr = y),
        colData = S4Vectors::DataFrame(time = tt, group = g)
    )
}

## Storey q-values, Benjamini-Hochberg where pi0 cannot be estimated
qv <- function(p) {
    tryCatch(qvalue::qvalue(p), error = \(e) qvalue::qvalue(p, pi0 = 1))
}

## Fourier basis of K harmonics, cosines first
fourier <- function(t, K, P = 24) {
    w <- 2 * pi * outer(t, seq_len(K)) / P
    cbind(cos(w), sin(w))
}

## per-feature F-test of contrasts C (columns) of a limma fit
limmaF <- function(fit, C) {
    unname(limma::eBayes(limma::contrasts.fit(fit, C))$F.p.value)
}

test_that("Fourier fits: coefficients, covariances, tests and summaries", {
    set.seed(101)
    se <- simLog()
    y <- SummarizedExperiment::assay(se)
    for (K in 1:2) {
        res <- compareCurves(
            se,
            engine = "limma",
            method = "test",
            groupVariance = FALSE,
            basis = timeBasis("fourier", K = K),
            ngrid = 960L
        )
        md <- S4Vectors::metadata(res)
        inB <- as.numeric(se$group == "B")
        B <- fourier(se$time, K)
        X <- cbind(1, inB, B * (1 - inB), B * inB)
        fit <- limma::lmFit(y, X)
        eb <- limma::eBayes(fit)
        iA <- 2 + seq_len(2 * K)
        iB <- 2 + 2 * K + seq_len(2 * K)
        expect_identical(md$gcols$basis[[1]], iA)
        expect_identical(md$gcols$basis[[2]], iB)
        ## coefficients, their covariance and degrees of freedom
        expect_equal(
            unname(md$coef),
            unname(fit$coefficients),
            tolerance = 1e-8
        )
        V <- outer(eb$s2.post, fit$cov.coefficients)
        expect_equal(unname(md$vcov), unname(V), tolerance = 1e-8)
        expect_equal(unname(md$df), unname(eb$df.total), tolerance = 1e-8)
        expect_true(is.finite(eb$df.prior))
        ## moderated F-tests of each group's curve, of both, of the change
        p <- ncol(X)
        sel <- function(i) diag(p)[, i, drop = FALSE]
        expect_equal(res$pA, limmaF(fit, sel(iA)), tolerance = 1e-8)
        expect_equal(res$pB, limmaF(fit, sel(iB)), tolerance = 1e-8)
        expect_equal(res$pRhythm, limmaF(fit, sel(c(iA, iB))), tolerance = 1e-8)
        expect_equal(
            res$pDiff,
            limmaF(fit, sel(iB) - sel(iA)),
            tolerance = 1e-8
        )
        ## Storey q-values among all features
        expect_equal(res$qDiff, qv(res$pDiff)$qvalues, tolerance = 1e-8)
        expect_equal(res$qRhythm, qv(res$pRhythm)$qvalues, tolerance = 1e-8)
        expect_equal(
            unname(md$pi0["diff"]),
            qv(res$pDiff)$pi0,
            tolerance = 1e-8
        )
        ## summaries: amplitude and peak on the grid of ngrid points per
        ## cycle, l2 exactly (every cosine and sine has mean square 1/2)
        tg <- seq(0, 24, length.out = 961)[-961]
        Bg <- fourier(tg, K)
        cA <- fit$coefficients[, iA]
        cB <- fit$coefficients[, iB]
        fA <- cA %*% t(Bg)
        fB <- cB %*% t(Bg)
        half <- function(f) (apply(f, 1, max) - apply(f, 1, min)) / 2
        expect_equal(res$ampA, unname(half(fA)), tolerance = 1e-8)
        expect_equal(res$ampB, unname(half(fB)), tolerance = 1e-8)
        expect_equal(res$peakA, tg[apply(fA, 1, which.max)])
        expect_equal(res$peakB, tg[apply(fB, 1, which.max)])
        expect_equal(
            res$l2,
            unname(sqrt(rowSums((cB - cA)^2) / 2)),
            tolerance = 1e-8
        )
        ## registration: the shift of B onto A minimising the L2 distance,
        ## by a direct search; the package refines its grid search by a
        ## parabola, hence the looser tolerance
        reg <- t(vapply(
            seq_len(nrow(y)),
            \(i) {
                d <- function(tau) {
                    fb <- drop(fourier(tg + tau, K) %*% cB[i, ])
                    mean((fA[i, ] - fb)^2)
                }
                t0 <- seq(0, 23.75, by = 0.25)
                o <- stats::optimize(
                    d,
                    t0[which.min(vapply(t0, d, 0))] + c(-0.25, 0.25),
                    tol = 1e-10
                )
                c(((o$minimum + 12) %% 24) - 12, sqrt(max(o$objective, 0)))
            },
            numeric(2)
        ))
        expect_equal(res$shift, reg[, 1], tolerance = 1e-3)
        expect_equal(res$l2Registered, reg[, 2], tolerance = 1e-4)
        if (K == 1) {
            ## one harmonic: the shift is the difference of the peaks and
            ## what is left is the difference of the amplitudes
            a <- sqrt(rowSums(cA^2))
            b <- sqrt(rowSums(cB^2))
            dph <- (atan2(cB[, 2], cB[, 1]) - atan2(cA[, 2], cA[, 1])) * 12 / pi
            expect_equal(
                res$shift,
                unname((dph + 12) %% 24 - 12),
                tolerance = 1e-3
            )
            expect_equal(
                res$l2Registered,
                unname(abs(a - b) / sqrt(2)),
                tolerance = 1e-4
            )
        }
    }
})

test_that("the categories of method test follow the documented rule", {
    set.seed(102)
    se <- simLog(240)
    n <- ncol(se)
    for (K in 1:2) {
        res <- compareCurves(
            se,
            engine = "limma",
            method = "test",
            groupVariance = FALSE,
            basis = timeBasis("fourier", K = K)
        )
        cut <- 0.25
        q <- function(p) qv(p)$qvalues
        big <- pmax(res$ampA, res$ampB) >= cut
        rhy <- res$qRhythm < 0.05 & big
        diff <- res$qDiff < 0.05 & big
        rhyA <- q(res$pA) < 0.05 & res$ampA >= cut
        rhyB <- q(res$pB) < 0.05 & res$ampB >= cut
        ## Schwarz: a flat curve wins when the chi-square statistic of the
        ## group's curve is below its degrees of freedom times log n
        flat <- function(p) {
            stats::qchisq(p, 2 * K, lower.tail = FALSE) < 2 * K * log(n)
        }
        ref <- ifelse(
            diff,
            ifelse(
                rhyB & !rhyA & flat(res$pA),
                "gain",
                ifelse(rhyA & !rhyB & flat(res$pB), "loss", "change")
            ),
            ifelse(rhy, "unchanged", "arrhythmic")
        )
        expect_identical(as.character(res$category), ref)
        expect_gte(length(unique(ref)), 3L)
    }
})

test_that("B-spline fits: summaries against an independent spline fit", {
    set.seed(103)
    se <- simLog(90, times = seq(0, 44, by = 4))
    y <- SummarizedExperiment::assay(se)
    df <- 5L
    res <- compareCurves(
        se,
        engine = "limma",
        method = "test",
        groupVariance = FALSE,
        basis = timeBasis("bspline", df = df),
        ngrid = 501L
    )
    ## the same space: cubic splines with df - 3 equally spaced inner knots
    r <- range(se$time)
    kn <- seq(r[1], r[2], length.out = df - 1)[-c(1, df - 1)]
    bsx <- splines::bs(se$time, knots = kn, Boundary.knots = r)
    inB <- as.numeric(se$group == "B")
    X <- cbind(1, inB, bsx * (1 - inB), bsx * inB)
    fit <- limma::lmFit(y, X)
    cA <- fit$coefficients[, 2 + seq_len(df)]
    cB <- fit$coefficients[, 2 + df + seq_len(df)]
    ## the same tests in another parametrisation
    sel <- function(i) diag(ncol(X))[, i, drop = FALSE]
    iA <- 2 + seq_len(df)
    expect_equal(
        res$pDiff,
        limmaF(fit, sel(iA + df) - sel(iA)),
        tolerance = 1e-8
    )
    expect_equal(res$pA, limmaF(fit, sel(iA)), tolerance = 1e-8)
    ## amplitude and peak on the grid of ngrid points over the time range
    tg <- seq(r[1], r[2], length.out = 501)
    Bg <- stats::predict(bsx, tg)
    fA <- cA %*% t(Bg)
    fB <- cB %*% t(Bg)
    half <- function(f) (apply(f, 1, max) - apply(f, 1, min)) / 2
    expect_equal(res$ampA, unname(half(fA)), tolerance = 1e-8)
    expect_equal(res$ampB, unname(half(fB)), tolerance = 1e-8)
    expect_equal(res$peakA, tg[apply(fA, 1, which.max)])
    ## l2: the L2 norm of the centred change curve over the range, by
    ## Simpson's rule on a fine grid
    m <- 6000
    tf <- seq(r[1], r[2], length.out = m + 1)
    wts <- c(1, rep(c(4, 2), length.out = m - 1), 1) / (3 * m)
    d <- (cB - cA) %*% t(stats::predict(bsx, tf))
    l2 <- sqrt(drop((d^2) %*% wts) - drop(d %*% wts)^2)
    expect_equal(res$l2, unname(l2), tolerance = 1e-8)
    expect_false("shift" %in% colnames(res))
})

test_that("periodic B-splines are invariant to a shift by one knot spacing", {
    ## df = 5: six periodic cubic B-splines with knots every 4 h; data
    ## sampled every 2 h. Group B is group A delayed by 4 h, exactly, so its
    ## fitted curve is A's moved by 4 h.
    set.seed(104)
    n <- 60
    times <- seq(0, 22, by = 2)
    tt <- rep(times, 2)
    g <- rep(c("A", "B"), each = length(times))
    f <- function(t, ph) {
        cos(2 * pi * (t - ph) / 24) + 0.6 * pmax(0, sin(2 * pi * (t - ph) / 12))
    }
    ph <- stats::runif(n, 0, 24)
    yA <- t(vapply(seq_len(n), \(i) f(times, ph[i]), numeric(12)))
    yA <- yA + matrix(stats::rnorm(length(yA), 0, 0.2), n)
    ## B at time t is A at time t - 4
    yB <- yA[, (seq_along(times) - 3L) %% 12L + 1L]
    y <- cbind(yA, yB) + 5
    dimnames(y) <- list(paste0("f", seq_len(n)), paste0("s", seq_along(tt)))
    se <- SummarizedExperiment::SummarizedExperiment(
        list(expr = y),
        colData = S4Vectors::DataFrame(time = tt, group = g)
    )
    b <- timeBasis("pbspline", df = 5)
    ## every sample of B is a sample of A: the warning of #118, with five
    ## of the twelve pairs named
    w <- "(s1 = s15; s2 = s16; s3 = s17; s4 = s18; s5 = s19; and 7 more sets)"
    expect_warning(
        res <- compareCurves(
            se,
            engine = "limma",
            method = "test",
            groupVariance = FALSE,
            basis = b
        ),
        w,
        fixed = TRUE,
        class = "jeraIdenticalSamples"
    )
    expect_equal(res$shift, rep(4, n), tolerance = 1e-6)
    expect_equal(res$l2Registered, rep(0, n), tolerance = 1e-6)
    expect_equal(res$ampA, res$ampB, tolerance = 1e-8)
    expect_equal((res$peakB - res$peakA) %% 24, rep(4, n), tolerance = 1e-8)
    expect_true(all(res$l2 > 0.1))
    ## moving the time origin by a knot spacing moves the peaks only
    se2 <- se
    se2$time <- (se$time + 8) %% 24
    expect_warning(
        r2 <- compareCurves(
            se2,
            engine = "limma",
            method = "test",
            groupVariance = FALSE,
            basis = b
        ),
        w,
        fixed = TRUE,
        class = "jeraIdenticalSamples"
    )
    for (v in c("ampA", "ampB", "l2", "shift", "l2Registered", "pA", "pDiff")) {
        expect_equal(r2[[v]], res[[v]], tolerance = 1e-6)
    }
    expect_equal((r2$peakA - res$peakA) %% 24, rep(8, n), tolerance = 1e-8)
})
