## Gaussian log-scale data, balanced: 3 + 3 individuals sampled at 12 times
balancedSE <- function(nf = 150, tau = 0.4, seed = 1) {
    set.seed(seed)
    times <- seq(0, 44, by = 4)
    ind <- rep(c("A1", "A2", "A3", "B1", "B2", "B3"), each = length(times))
    tt <- rep(times, 6)
    grp <- substr(ind, 1, 1)
    ii <- as.integer(factor(ind))
    u <- array(
        stats::rnorm(nf * 6 * 3, 0, tau * sqrt(8 / stats::rchisq(nf, 8))),
        c(nf, 6, 3)
    )
    w <- 2 * pi * rep(tt, each = nf) / 24
    y <- matrix(stats::rnorm(nf, 5), nf, length(tt)) +
        (grp == "B") * rep(stats::rnorm(nf, 0, 0.3), length(tt)) +
        u[, ii, 1] +
        u[, ii, 2] * cos(w) +
        u[, ii, 3] * sin(w) +
        matrix(stats::rnorm(nf * length(tt), 0, 0.3), nf)
    SummarizedExperiment::SummarizedExperiment(
        list(logc = y),
        colData = S4Vectors::DataFrame(time = tt, group = grp, individual = ind)
    )
}

test_that("balanced split-plot case equals the hand-computed analysis of variance", {
    se <- balancedSE()
    res <- compareCurves(
        se,
        individual = "individual",
        engine = "limma",
        method = "test",
        ruv = FALSE,
        groupVariance = FALSE
    )
    md <- S4Vectors::metadata(res)
    rd <- md$random
    y <- SummarizedExperiment::assay(se)
    gr <- .centredGram(md$basis)
    Bz <- .evalBasis(md$basis, unique(md$time)) %*% gr$Ghi
    D <- cbind(1, Bz)
    Ainv <- solve(crossprod(D))
    ## each individual's curve is its own least squares fit
    for (i in 1:6) {
        cols <- which(
            SummarizedExperiment::colData(se)$individual ==
                c(
                    "A1",
                    "A2",
                    "A3",
                    "B1",
                    "B2",
                    "B3"
                )[i]
        )
        ls <- t(qr.solve(D, t(y[, cols])))
        expect_equal(rd$coef[, i, ], ls, ignore_attr = TRUE)
    }
    ## split-plot: the means of the individuals' curves of group g have
    ## covariance (tau2 rho_g Sigma0 + s2 A^-1) / n, rho_g the variance
    ## factor of the group (#202); the coefficients are linear in the two
    ## group means
    TA <- cbind(0, gr$Ghi, matrix(0, 2, 3))
    TB <- cbind(matrix(0, 2, 3), 0, gr$Ghi)
    Tm <- rbind(c(1, 0, 0, 0, 0, 0), c(-1, 0, 0, 1, 0, 0), TA, TB)
    rho <- diag(unname(rd$groupFactors))
    expect_equal(prod(rd$groupFactors), 1)
    for (j in c(1, 40, 150)) {
        S <- rho %x%
            (rd$tau2[j] * rd$Sigma0 / 3) +
            diag(2) %x% (rd$s2[j] * Ainv / 3)
        Vh <- Tm %*% S %*% t(Tm)
        expect_equal(md$vcov[j, , ], Vh, ignore_attr = TRUE)
    }
    ## F-test of a set of coefficients (columns idx of coef; rows Tc of Tm)
    ## with the Satterthwaite degrees of freedom of the two strata
    satt <- function(j, Tc, idx) {
        r <- nrow(Tc)
        Cs <- Tc %*% (diag(2) %x% (rd$s2[j] * Ainv / 3)) %*% t(Tc)
        Ct <- Tc %*% (rho %x% (rd$tau2[j] * rd$Sigma0 / 3)) %*% t(Tc)
        sh <- sum(solve(Cs + Ct) * Cs) / r
        nu <- 1 / (sh^2 / rd$nuS[j] + (1 - sh)^2 / rd$nuTau[j])
        b <- md$coef[j, idx]
        c(
            p = stats::pf(
                drop(b %*% solve(Cs + Ct) %*% b) / r,
                r,
                nu,
                lower.tail = FALSE
            ),
            nu = nu
        )
    }
    hA <- vapply(1:150, satt, numeric(2), Tc = TA, idx = 3:4)
    hR <- vapply(1:150, satt, numeric(2), Tc = rbind(TA, TB), idx = 3:6)
    expect_equal(res$pA, hA["p", ])
    expect_equal(res$pRhythm, hR["p", ])
    expect_equal(unname(md$df), unname(hR["nu", ]))
})

test_that("tests with an individual x basis effect are calibrated, the plain fit is not", {
    set.seed(11)
    nf <- 500
    sdTrue <- 0.15 * sqrt(8 / stats::rchisq(nf, 8))
    se <- simulateCurves(
        nf,
        nRep = 3,
        individualSD = sdTrue,
        prop = c(
            arrhythmic = 0.5,
            unchanged = 0.5,
            change = 0,
            gain = 0,
            loss = 0
        )
    )
    arr <- SummarizedExperiment::rowData(se)$truth == "arrhythmic"
    r1 <- compareCurves(
        se,
        individual = "individual",
        method = "test",
        ruv = FALSE
    )
    r0 <- compareCurves(se, method = "test", ruv = FALSE)
    ## group difference in all features, rhythm in the arrhythmic ones
    expect_lt(mean(r1$pDiff < 0.05), 0.1)
    expect_lt(mean(r1$pRhythm[arr] < 0.05), 0.1)
    expect_gt(mean(r0$pDiff < 0.05), 0.12)
    expect_gt(mean(r0$pRhythm[arr] < 0.05), 0.2)
    expect_gt(cor(log(sdTrue), log(r1$sdIndividual)), 0.3)
    ## mash with the corrected covariance calls no false differences
    r2 <- suppressWarnings(compareCurves(se, individual = "individual"))
    expect_equal(sum(r2$category %in% c("change", "gain", "loss")), 0)
})

test_that("without repeated individuals the fit is unchanged", {
    set.seed(3)
    se <- simulateCurves(150, nRep = 1)
    se$plant <- paste0("p", seq_len(ncol(se)))
    for (m in c("test", "mash")) {
        r0 <- compareCurves(se, method = m)
        expect_no_warning(
            r1 <- compareCurves(se, method = m, individual = "plant"),
            message = "individual|time course"
        )
        expect_identical(as.data.frame(r1), as.data.frame(r0))
        drop <- c("individual", "random", "permutation")
        m0 <- S4Vectors::metadata(r0)
        m1 <- S4Vectors::metadata(r1)
        ## the table of libraries names the individual of each library
        ## (#199); its scores are those of the fit without `individual`
        expect_identical(m1$outliers$individual, se$plant)
        m1$outliers$individual <- m0$outliers$individual
        expect_identical(
            m1[setdiff(names(m1), drop)],
            m0[setdiff(names(m0), drop)]
        )
        expect_match(m1$random$why, "no repeated individuals")
        expect_null(m1$outlierIndividuals)
    }
})

test_that("a planted atypical individual is the only one flagged", {
    set.seed(21)
    se <- simulateCurves(
        300,
        nRep = 4,
        individualSD = 0.05,
        prop = c(
            arrhythmic = 0.5,
            unchanged = 0.5,
            change = 0,
            gain = 0,
            loss = 0
        )
    )
    expect_no_warning(
        r <- compareCurves(
            se,
            individual = "individual",
            method = "test",
            ruv = FALSE
        )
    )
    o <- S4Vectors::metadata(r)$outlierIndividuals
    expect_equal(o$nLib, rep(12L, 8))
    expect_false(any(o$flagged))
    ## a level shift of 2^0.6 in half the features of one individual
    y <- SummarizedExperiment::assay(se)
    i <- which(se$individual == "B4")
    hit <- seq_len(nrow(y)) %% 2 == 0
    y[hit, i] <- round(y[hit, i] * 2^0.6)
    SummarizedExperiment::assay(se) <- y
    expect_warning(
        r <- compareCurves(
            se,
            individual = "individual",
            method = "test",
            ruv = FALSE
        ),
        "B4"
    )
    o <- S4Vectors::metadata(r)$outlierIndividuals
    expect_equal(o$individual[o$flagged], "B4")
})

test_that("individual is validated", {
    set.seed(1)
    se <- simulateCurves(30, nRep = 3, individualSD = 0.1)
    expect_error(compareCurves(se, individual = "nope"), "colData column")
    se$both <- paste0("i", rep(1:3, length.out = ncol(se)))
    expect_error(compareCurves(se, individual = "both"), "nested")
    expect_error(
        compareCurves(se, individual = "individual", batch = "individual"),
        "same factor"
    )
    se$two <- ifelse(se$group == "A", "a", "b")
    expect_error(compareCurves(se, individual = "two"), "three")
})

test_that("an individual sampled over part of the course is warned about and adds to tau2 where sampled", {
    set.seed(11)
    ## the second half of the day missing for one individual
    se <- simulateCurves(
        300,
        times = seq(0, 22, 2),
        nRep = 4,
        individualSD = 0.3,
        gaps = list(A1 = c(12, 22))
    )
    expect_false(any(se$individual == "A1" & se$time >= 12))
    expect_warning(
        r <- compareCurves(
            se,
            individual = "individual",
            method = "test",
            ruv = FALSE
        ),
        "not sampled over part of the time course"
    )
    rd <- S4Vectors::metadata(r)$random
    expect_true(all(rd$tau2 >= 0, na.rm = TRUE))
    expect_gt(mean(is.finite(rd$tau2)), 0.9)
})

test_that("trend with a B-spline basis stops with a clear message", {
    se <- simulateCurves(50)
    expect_error(
        compareCurves(se, basis = timeBasis("bspline", df = 5), trend = TRUE),
        "redundant"
    )
})

## the columns of individuals `u` restricted to the first half of the day
halfDay <- function(se, u) se[, !(se$individual %in% u & se$time %% 24 >= 12)]

test_that("few individuals with their own curve are warned about, counted from the curves", {
    set.seed(12)
    fit <- function(se) {
        compareCurves(
            se,
            individual = "individual",
            method = "test",
            ruv = FALSE
        )
    }
    ## 3 + 3 and 2 + 2: silent
    expect_no_warning(
        fit(simulateCurves(100, nRep = 3, individualSD = 0.3)),
        message = "degree"
    )
    se <- simulateCurves(100, nRep = 2, individualSD = 0.3)
    expect_no_warning(fit(se), message = "degree")
    ## 2 + 1 with their own curve, out of 2 + 2
    expect_warning(
        expect_warning(fit(halfDay(se, "B1")), "1 degree.*A: 2, B: 1"),
        "B1 were not sampled"
    )
    ## the individual sampled over half the day gives group B a sum of
    ## squares where it is sampled, and so a variance factor of its own
    ## (#202)
    gf <- S4Vectors::metadata(suppressWarnings(fit(halfDay(
        se,
        "B1"
    ))))$random$groupFactors
    expect_named(gf, c("A", "B"))
    expect_false(isTRUE(all.equal(gf[["B"]], 1)))
    expect_equal(prod(gf), 1)
    ## 1 + 1: no between-individual variance at all, an error before the fit
    expect_error(
        suppressWarnings(fit(halfDay(se, c("A1", "B1")))),
        "two individuals with their own curve"
    )
    ## 3 + 3 trees at three phases each: no curve with K = 2 (5 coefficients)
    se3 <- simulateCurves(100, nRep = 3, individualSD = 0.3)
    se3 <- se3[, se3$time %% 8 == (as.integer(factor(se3$individual)) %% 2) * 4]
    expect_error(
        suppressWarnings(compareCurves(
            se3,
            individual = "individual",
            method = "test",
            ruv = FALSE,
            basis = timeBasis(K = 2)
        )),
        "5 or more distinct times"
    )
})

test_that("coverage compares individuals with each other, robust to rounding", {
    b <- timeBasis()
    ## 3 + 3 every 6 h, staggered by 2 h: the pooled design is denser than any
    t1 <- seq(0, 46, by = 6)
    tt <- c(t1, t1 + 2, t1 + 4, t1, t1 + 2, t1 + 4)
    id <- factor(rep(c("A1", "A2", "A3", "B1", "B2", "B3"), each = length(t1)))
    expect_true(all(.coverage(tt, id, b)))
    ## every 4 h from ZT 0.2 in group A, 2 h later in group B
    t2 <- seq(0.2, 44.2, by = 4)
    tt <- c(rep(t2, 3), rep(t2 + 2, 3))
    id <- factor(rep(c("A1", "A2", "A3", "B1", "B2", "B3"), each = length(t2)))
    expect_true(all(.coverage(tt, id, b)))
    ## one individual over half of the day
    tt[id == "A1"] <- tt[id == "A1"] %% 12
    expect_identical(unname(.coverage(tt, id, b)), c(FALSE, rep(TRUE, 5)))
})

test_that("an individual without a curve does not make the variances NA", {
    set.seed(12)
    se <- simulateCurves(150, nRep = 3, individualSD = 0.3)
    ## a replacement plant with one library
    se$individual <- as.character(se$individual)
    se$individual[se$individual == "A3" & se$time == 20] <- "A3b"
    r <- suppressWarnings(
        compareCurves(
            se,
            individual = "individual",
            method = "test",
            ruv = FALSE
        )
    )
    expect_lt(mean(is.na(r$pDiff)), 0.05)
    ## its curve is not estimable: zero coefficients
    cf <- S4Vectors::metadata(r)$random$coef
    expect_true(all(
        cf[, levels(factor(se$individual)) == "A3b", ] == 0,
        na.rm = TRUE
    ))
})

test_that("permuteIndividuals leaves out splits that cannot be fitted", {
    set.seed(1)
    ## only A2 and A3 have their own curve: the splits that part them fail
    se <- halfDay(
        simulateCurves(60, nRep = 3, individualSD = 0.3),
        c("A1", "B1", "B2", "B3")
    )
    expect_warning(
        r <- permuteIndividuals(
            se,
            "individual",
            method = "test",
            ruv = FALSE,
            random = TRUE
        ),
        "refits failed"
    )
    md <- S4Vectors::metadata(r)
    expect_length(md$failed, 6L)
    expect_identical(nrow(r), 4L)
})

test_that("missing samples of a partly sampled individual change nothing", {
    ## an individual that stops early: with a B-spline basis its observed
    ## samples have a rank-deficient design; NA columns carry no information
    set.seed(2)
    tt <- rep(0:51, 8)
    id <- rep(sprintf("i%d", 1:8), each = 52)
    g <- factor(rep(c("A", "B"), each = 208))
    y <- matrix(rnorm(3 * 416, 10 + sin(2 * pi * tt / 52), 0.3), 3)
    y[, id == "i1" & tt > 15] <- NA
    se <- SummarizedExperiment::SummarizedExperiment(
        list(y = y),
        colData = S4Vectors::DataFrame(time = tt, group = g, id = id)
    )
    f <- function(x) {
        suppressWarnings(compareCurves(
            x,
            individual = "id",
            engine = "limma",
            method = "test",
            basis = timeBasis("bspline", df = 8)
        ))
    }
    a <- S4Vectors::metadata(f(se))$random$s2
    b <- S4Vectors::metadata(f(se[, !is.na(y[1, ])]))$random$s2
    expect_lt(max(abs(a / b - 1)), 0.005)
})

test_that("a single feature fits with random individual curves", {
    set.seed(3)
    tt <- rep(seq(0, 20, 4), 6)
    id <- rep(sprintf("i%d", 1:6), each = 6)
    g <- factor(rep(c("A", "B"), each = 18))
    y <- matrix(10 + rnorm(36, sin(2 * pi * tt / 24), 0.3), 1)
    se <- SummarizedExperiment::SummarizedExperiment(
        list(y = y),
        colData = S4Vectors::DataFrame(time = tt, group = g, id = id)
    )
    r <- compareCurves(se, individual = "id", engine = "limma", method = "test")
    expect_equal(nrow(r), 1L)
    expect_false(is.na(r$category))
})

test_that("a random level per individual: plants sampled at a few times each", {
    ## 12 plants per group, each sampled at 3 of 6 times, plant level SD 0.5;
    ## half the features the same rhythm in both groups, a tenth shifted
    set.seed(7)
    n <- 800
    times <- seq(0, 20, 4)
    g <- rep(c("A", "B"), each = 12)
    plant <- paste0(g, seq_len(12))
    smp <- do.call(
        rbind,
        lapply(seq_along(plant), \(i) {
            data.frame(
                plant = plant[i],
                group = g[i],
                time = sort(sample(times, 3))
            )
        })
    )
    truth <- sample(c("arr", "same", "change"), n, TRUE, c(0.4, 0.5, 0.1))
    amp <- ifelse(truth == "arr", 0, stats::runif(n, 0.5, 1.2))
    ph <- stats::runif(n, 0, 24)
    dph <- ifelse(truth == "change", 6, 0)
    u <- matrix(
        stats::rnorm(n * length(plant), 0, 0.5),
        n,
        dimnames = list(NULL, plant)
    )
    eta <- vapply(
        seq_len(nrow(smp)),
        \(s) {
            7 +
                u[, smp$plant[s]] +
                amp *
                    cos(
                        2 *
                            pi *
                            (smp$time[s] - ph - (smp$group[s] == "B") * dph) /
                            24
                    )
        },
        numeric(n)
    )
    y <- matrix(
        stats::rnbinom(length(eta), mu = 2^eta, size = 20),
        n,
        dimnames = list(
            paste0("f", seq_len(n)),
            paste0("s", seq_len(nrow(smp)))
        )
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        list(counts = y),
        colData = S4Vectors::DataFrame(smp)
    )
    b <- timeBasis("fourier", K = 1, period = 24)
    ## a curve per plant is not estimable from three times
    expect_error(suppressWarnings(compareCurves(
        se,
        method = "test",
        basis = b,
        individual = "plant"
    )))
    r <- suppressWarnings(compareCurves(
        se,
        method = "test",
        basis = b,
        individual = "plant",
        individualEffect = "level"
    ))
    expect_equal(S4Vectors::metadata(r)$random$effect, "level")
    expect_equal(
        stats::median(r$sdIndividual, na.rm = TRUE),
        0.5,
        tolerance = 0.2
    )
    ## calibrated for the curves' difference, and powerful
    expect_lt(mean(r$pDiff[truth == "same"] < 0.05, na.rm = TRUE), 0.08)
    expect_gt(
        mean(r$category[truth == "change"] %in% c("change", "gain", "loss")),
        0.6
    )
    expect_error(switchIndividuals(r), "random level")
})

test_that("the shape of the random curves is the regularised trimmed mean of the moments", {
    set.seed(3)
    J <- 40L
    gi <- rep(1:2, each = 3L)
    m <- 2L
    coef <- array(rnorm(J * 6L * m), c(J, 6L, m))
    A <- array(0, c(J, 6L, m, m))
    A[,, 1, 1] <- runif(J * 6L, 0.1, 0.3)
    A[,, 2, 2] <- runif(J * 6L, 0.1, 0.3)
    ok <- matrix(TRUE, J, 6L)
    s2 <- runif(J, 0.5, 1)
    ## by hand: deviations from the group means, less the noise, on 4 df
    M <- t(vapply(
        seq_len(J),
        \(j) {
            Q <- Cn <- 0
            for (k in 1:2) {
                cj <- matrix(coef[j, gi == k, ], 3L)
                Q <- Q + crossprod(sweep(cj, 2, colMeans(cj)))
                Cn <- Cn + (1 - 1 / 3) * apply(A[j, gi == k, , ], 2:3, sum)
            }
            c((Q - s2[j] * Cn) / 4 / s2[j])
        },
        numeric(m * m)
    ))
    shape <- function(M) {
        S <- matrix(apply(M, 2, mean, trim = 0.1), m)
        e <- eigen((S + t(S)) / 2, symmetric = TRUE)
        ev <- pmax(e$values, 0.05 * max(e$values))
        e$vectors %*% (ev * m / sum(ev) * t(e$vectors))
    }
    sh <- .shapeSigma0(coef, A, ok, gi, 2L, s2)
    expect_equal(sh$S0, shape(M), tolerance = 1e-12)
    expect_equal(sh$L %*% t(sh$L), sh$S0, tolerance = 1e-12)
    expect_equal(sum(diag(sh$S0)), m)
    ## moments given for some features replace those of the fit
    M1 <- matrix(rep(c(2, 0.5, 0.5, 1), each = 5L), 5L)
    M2 <- M
    M2[1:5, ] <- M1
    expect_equal(
        .shapeSigma0(coef, A, ok, gi, 2L, s2, 1:5, M1)$S0,
        shape(M2),
        tolerance = 1e-12
    )
    ## no group with two individuals with their own curve: no shape
    ok[, c(2:3, 5:6)] <- FALSE
    expect_null(.shapeSigma0(coef, A, ok, gi, 2L, s2))
})

test_that("row-wise quadratic forms equal x' A x, also for A that is not symmetric", {
    set.seed(1)
    X <- matrix(rnorm(12), 4L)
    A <- array(rnorm(36), c(3L, 3L, 4L))
    expect_equal(
        .rowQuad(X, A),
        vapply(1:4, \(j) drop(X[j, ] %*% A[,, j] %*% X[j, ]), 1)
    )
    expect_equal(
        .rowQuad(X[1, , drop = FALSE], A[,, 1]),
        drop(X[1, ] %*% A[,, 1] %*% X[1, ])
    )
})
