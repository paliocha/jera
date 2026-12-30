## The variance between individuals when it differs between the groups
## (#202): a variance factor per group, shared by the features.

## Log-scale values: n individuals per group at 12 times, each with a curve
## of its own (level and first harmonic, SD sd per group; curve = FALSE: the
## individuals differ in level only); noise SD 0.3.
unequalSE <- function(
    n = c(3, 6),
    sd = c(0.6, 0.3),
    nf = 400,
    seed = 1,
    curve = TRUE
) {
    set.seed(seed)
    tt <- seq(0, 22, by = 2)
    D <- cbind(1, cos(2 * pi * tt / 24), sin(2 * pi * tt / 24))
    gI <- rep(seq_along(n), n)
    mu <- cbind(stats::rnorm(nf, 5), matrix(stats::rnorm(2 * nf, 0, 0.4), nf))
    y <- do.call(
        cbind,
        lapply(seq_along(gI), \(i) {
            s <- sd[gI[i]] * c(1, curve, curve)
            (mu + matrix(stats::rnorm(3 * nf), nf) * rep(s, each = nf)) %*% t(D)
        })
    )
    y <- y + stats::rnorm(length(y), 0, 0.3)
    dimnames(y) <- list(paste0("f", seq_len(nf)), paste0("s", seq_len(ncol(y))))
    SummarizedExperiment::SummarizedExperiment(
        list(logc = y),
        colData = S4Vectors::DataFrame(
            time = rep(tt, length(gI)),
            group = rep(LETTERS[gI], each = 12),
            individual = rep(paste0("i", seq_along(gI)), each = 12)
        )
    )
}
fitUnequal <- function(se, ...) {
    suppressMessages(suppressWarnings(compareCurves(
        se,
        individual = "individual",
        engine = "limma",
        method = "test",
        basis = timeBasis("fourier", K = 1, period = 24),
        ...
    )))
}
## one variance for all groups, as before #202
noFactors <- function(gm, has, s2, nInd) rep(1, ncol(has))
factors <- function(res) S4Vectors::metadata(res)$random$groupFactors

test_that("a smaller group that varies more does not make the test of the curves liberal", {
    ## 3 + 6 individuals, variance ratio 4. In 20 seeds the share of
    ## pDiff < 0.05 was 0.030 to 0.068 with the factors and 0.150 to 0.222
    ## with one variance for all groups; the ratio of the factors 3.5 to 4.3
    se <- unequalSE()
    res <- fitUnequal(se)
    f <- factors(res)
    expect_named(f, c("A", "B"))
    expect_lt(mean(res$pDiff < 0.05), 0.08)
    expect_gt(f[["A"]] / f[["B"]], 2.5)
    expect_lt(f[["A"]] / f[["B"]], 5.5)
    ## geometric mean 1 over the 3 + 6 individuals
    expect_equal(3 * log(f[["A"]]) + 6 * log(f[["B"]]), 0, tolerance = 1e-10)
    testthat::local_mocked_bindings(.rcFactors = noFactors, .package = "jera")
    old <- fitUnequal(se)
    expect_equal(factors(old), c(A = 1, B = 1))
    expect_gt(mean(old$pDiff < 0.05), 0.12)
})

test_that("groups that vary alike have factors near 1, and the covariance is that of the factors", {
    ## in 20 seeds the ratio of the factors was 0.92 to 1.16
    se <- unequalSE(sd = c(0.3, 0.3))
    res <- fitUnequal(se, groupVariance = FALSE)
    f <- factors(res)
    expect_gt(f[["A"]] / f[["B"]], 0.7)
    expect_lt(f[["A"]] / f[["B"]], 1.4)
    ## all individuals at the same times: the mean curve of group g has the
    ## covariance (tau2 rho_g Sigma0 + s2 (D'D)^-1) / n_g
    md <- S4Vectors::metadata(res)
    rd <- md$random
    gr <- .centredGram(md$basis)
    D <- cbind(1, .evalBasis(md$basis, unique(md$time)) %*% gr$Ghi)
    Ainv <- solve(crossprod(D))
    TA <- cbind(0, gr$Ghi, matrix(0, 2, 3))
    TB <- cbind(matrix(0, 2, 3), 0, gr$Ghi)
    Tm <- rbind(c(1, 0, 0, 0, 0, 0), c(-1, 0, 0, 1, 0, 0), TA, TB)
    for (j in c(1, 200, 400)) {
        S <- matrix(0, 6, 6)
        S[1:3, 1:3] <- (rd$tau2[j] * f[["A"]] * rd$Sigma0 + rd$s2[j] * Ainv) / 3
        S[4:6, 4:6] <- (rd$tau2[j] * f[["B"]] * rd$Sigma0 + rd$s2[j] * Ainv) / 6
        expect_equal(md$vcov[j, , ], Tm %*% S %*% t(Tm), ignore_attr = TRUE)
    }
})

test_that("a group without a moment has the factor 1 and the others keep theirs", {
    ## 3, 3 and 1 individuals: group C has no variance of its own
    res <- fitUnequal(unequalSE(n = c(3, 3, 1), sd = c(0.6, 0.3, 0.3)))
    f <- factors(res)
    expect_named(f, c("A", "B", "C"))
    expect_identical(f[["C"]], 1)
    expect_gt(f[["A"]] / f[["B"]], 2)
    expect_equal(log(f[["A"]]) + log(f[["B"]]), 0, tolerance = 1e-10)
})

test_that("the factors are ratios of sums of the groups' moments", {
    ## five features with one degree of freedom per group: without the
    ## minimum of degrees of freedom
    fac <- function(...) .rcFactors(..., minDf = 0)
    ## scales 7 and 1 from SS - s2 d over cS, summed over the features
    gm <- list(
        SS = cbind(rep(8, 5), rep(2, 5)),
        cS = matrix(1, 5, 2),
        d = matrix(1, 5, 2)
    )
    has <- matrix(TRUE, 5, 2)
    s2 <- rep(1, 5)
    expect_equal(fac(gm, has, s2, c(2, 2)), c(sqrt(7), 1 / sqrt(7)))
    ## weighted by the individuals of each group
    expect_equal(
        fac(gm, has, s2, c(1, 3)),
        c(7, 1) / exp(log(7) / 4)
    )
    ## a feature without a moment in one group is left out of both sums
    gm2 <- gm
    gm2$SS[1, ] <- c(100, NA)
    has2 <- has
    has2[1, 2] <- FALSE
    expect_equal(fac(gm2, has2, s2, c(2, 2)), c(sqrt(7), 1 / sqrt(7)))
    ## a scale at or below 0 is 1% of the largest
    gm$SS[, 2] <- 0.5
    expect_equal(fac(gm, has, s2, c(2, 2)), c(10, 0.1))
    ## none above 0, or one group with a moment: no factors
    gm$SS[, 1] <- 0.5
    expect_identical(fac(gm, has, s2, c(2, 2)), c(1, 1))
    has[, 2] <- FALSE
    expect_identical(fac(gm, has, s2, c(2, 2)), c(1, 1))
    ## a third group without a moment: 1, and not in the mean
    gm3 <- list(
        SS = cbind(rep(8, 5), rep(2, 5), 0),
        cS = cbind(matrix(1, 5, 2), 0),
        d = cbind(matrix(1, 5, 2), 0)
    )
    has3 <- cbind(matrix(TRUE, 5, 2), FALSE)
    expect_equal(
        fac(gm3, has3, s2, c(2, 2, 1)),
        c(sqrt(7), 1 / sqrt(7), 1)
    )
    ## a third group with a moment in 2 of 5 features (missing values):
    ## 1 too, and the other factors rest on all features, not on these 2
    ## (scale of the first group 12.6 over the five, 21 over the two)
    gm3$SS[1:2, ] <- c(22, 22, 2, 2, 3, 3)
    gm3$cS[1:2, 3] <- 1
    gm3$d[1:2, 3] <- 1
    has3[1:2, 3] <- TRUE
    expect_equal(
        fac(gm3, has3, s2, c(2, 2, 2)),
        c(sqrt(12.6), 1 / sqrt(12.6), 1)
    )
    ## two groups with a moment in 3 of 5 features each, together in 1:
    ## no factors (they would rest on that feature alone)
    gmX <- lapply(gm3, \(x) x[, 1:2])
    hasX <- cbind(1:5 <= 3, 1:5 >= 3)
    expect_identical(fac(gmX, hasX, s2, c(2, 2)), c(1, 1))
    ## features without a noise variance do not count
    expect_equal(
        fac(gmX, has3[, 1:2], replace(s2, 5, NA), c(2, 2)),
        c(sqrt(14), 1 / sqrt(14))
    )
    ## in 3 of 5 it takes part, and the factors rest on these 3
    gm3$SS[3, 3] <- 3
    gm3$cS[3, 3] <- 1
    gm3$d[3, 3] <- 1
    has3[3, 3] <- TRUE
    t3 <- c((21 + 21 + 7) / 3, 1, 2)
    expect_equal(
        fac(gm3, has3, s2, c(2, 2, 2)),
        t3 / exp(mean(log(t3)))
    )
    ## a group takes part with 50 degrees of freedom over the features:
    ## 5 here, no factors; and none when the features the groups have
    ## together hold fewer (20 + 20 + 20 of 60 by group, 20 together)
    gmD <- lapply(gmX, \(x) x * 0 + 1)
    gmD$d <- gmD$d * 20
    gmD$SS <- gmX$SS * 20
    expect_identical(
        .rcFactors(gmD, cbind(1:5 <= 3, 1:5 >= 3), s2, c(2, 2)),
        c(1, 1)
    )
    hasD <- cbind(1:5 <= 4, 1:5 >= 2)
    expect_identical(.rcFactors(gmD, hasD, s2, c(2, 2), minDf = 61), c(1, 1))
    expect_false(identical(
        .rcFactors(gmD, hasD, s2, c(2, 2), minDf = 60),
        c(1, 1)
    ))
    expect_identical(.rcFactors(gmX, has3[, 1:2], s2, c(2, 2)), c(1, 1))
    gmX$d <- gmX$d * 10
    gmX$SS <- gmX$SS + 9
    expect_equal(
        .rcFactors(gmX, has3[, 1:2], s2, c(2, 2)),
        c(sqrt(12.6), 1 / sqrt(12.6))
    )
})

test_that("a random level per individual takes the factors", {
    ## level-only data, 3 + 6 at ratio 4. In 20 seeds the share of
    ## pLevel < 0.05 was 0.025 to 0.065 with the factors and 0.112 to 0.178
    ## with one variance; the ratio of the factors 3.5 to 4.7
    se <- unequalSE(curve = FALSE)
    res <- fitUnequal(se, individualEffect = "level")
    f <- factors(res)
    expect_gt(f[["A"]] / f[["B"]], 2.5)
    expect_lt(f[["A"]] / f[["B"]], 5.5)
    expect_lt(mean(res$pLevel < 0.05), 0.08)
    testthat::local_mocked_bindings(.rcFactors = noFactors, .package = "jera")
    old <- fitUnequal(se, individualEffect = "level")
    expect_gt(mean(old$pLevel < 0.05), 0.095)
})

test_that("switchIndividuals() and rotationSets() take the factors of the fit", {
    se <- unequalSE(n = c(5, 5), nf = 120)
    res <- fitUnequal(se)
    expect_gt(factors(res)[["A"]] / factors(res)[["B"]], 2)
    ## the same fit with its factors set to 1, and without factors (a fit
    ## with one variance for all groups)
    one <- none <- res
    S4Vectors::metadata(one)$random$groupFactors[] <- 1
    S4Vectors::metadata(none)$random$groupFactors <- NULL
    sw <- function(r) {
        switchIndividuals(
            r,
            B = 5L,
            BPPARAM = BiocParallel::SerialParam(RNGseed = 3L)
        )
    }
    s <- sw(res)
    s1 <- sw(one)
    expect_gt(sum(!is.na(s$lrt)), 100)
    expect_gt(max(abs(s$lrt - s1$lrt), na.rm = TRUE), 1e-3)
    expect_identical(s1, sw(none))
    ## the factor enters as the scale of an individual, tau2 times the
    ## factor of its group, and nowhere else: factors 4 times as large with
    ## a scale 4 times as small are the same model, start and bins
    ## included
    same <- res
    S4Vectors::metadata(same)$random$groupFactors <- 4 * factors(res)
    S4Vectors::metadata(same)$random$tau2 <-
        S4Vectors::metadata(res)$random$tau2 / 4
    s4 <- sw(same)
    expect_equal(s4$lrt, s$lrt, tolerance = 1e-8)
    expect_equal(s4$pSwitch, s$pSwitch, tolerance = 1e-8)
    expect_equal(
        S4Vectors::metadata(s4)$posteriorOn,
        S4Vectors::metadata(s)$posteriorOn,
        tolerance = 1e-6
    )
    ## a feature without a curve in one group is not tested: its state
    ## curves are at the mean of the group curves
    gone <- res
    S4Vectors::metadata(gone)$random$ok[
        2,
        S4Vectors::metadata(res)$random$group == 2
    ] <- FALSE
    sw5 <- function(r) {
        suppressWarnings(switchIndividuals(
            r,
            B = 2L,
            minIndividuals = 5L,
            BPPARAM = BiocParallel::SerialParam(RNGseed = 3L)
        ))
    }
    expect_identical(which(is.na(sw5(gone)$lrt) & !is.na(sw5(res)$lrt)), 2L)
    ## rotationSets() reads them as well (#226): the factor of the group
    ## of an individual scales its part of the covariance of the samples,
    ## beside the noise factors, which are those around the individuals'
    ## own curves. As a scale of tau2 and nowhere else, and 1 without
    sets <- split(rownames(res), rep(1:6, 20))
    rs <- function(r) {
        set.seed(4)
        rotationSets(r, sets, nrot = 49L)
    }
    expect_gt(max(abs(rs(res)$p - rs(one)$p)), 1e-3)
    expect_equal(rs(same), rs(res), tolerance = 1e-8)
    expect_identical(rs(one), rs(none))
})

test_that("a feature without a moment in one group takes the scale of the others", {
    ## the moments of 60 features and two groups of two individuals; in
    ## feature 1 the individuals of group B give none (no reads there: a
    ## singular information matrix, NA)
    J <- 60L
    set.seed(1)
    gm <- list(
        SS = cbind(6 * 5 * rchisq(J, 6) / 6, 6 * 2 * rchisq(J, 6) / 6),
        cS = matrix(6, J, 2),
        qS = matrix(4, J, 2),
        d = matrix(6, J, 2)
    )
    gmNA <- gm
    gmNA$SS[1, 2] <- NA
    ## the same feature with a group that has no individuals to compare
    gm0 <- gm
    for (v in names(gm0)) {
        gm0[[v]][1, 2] <- 0
    }
    scale <- function(gm) {
        testthat::local_mocked_bindings(
            .rcMoments = function(...) gm,
            .package = "jera"
        )
        .rcScale(
            list(ok = matrix(TRUE, J, 4)),
            c(1L, 1L, 2L, 2L),
            factor(c("A", "B")),
            diag(2),
            rep(1, J),
            seq(5, 10, length.out = J),
            1L
        )
    }
    a <- scale(gmNA)
    b <- scale(gm0)
    expect_true(is.finite(a$tau2[1]))
    expect_equal(a, b)
    ## the moment of group A alone, divided by its factor: its degrees of
    ## freedom by hand
    rA <- a$rho[1]
    rB <- a$rho[2]
    t0 <- max(gm$SS[1, 1] / rA / 6 - 1 / rA, 0)
    expect_equal(
        a$dfM[1],
        (6 * t0 + 6 / rA)^2 / (4 * t0^2 + 12 * t0 / rA + 6 / rA^2)
    )
    ## a feature with both groups: the sums of squares each divided by its
    ## factor, and the degrees of freedom with the factors in the noise
    ## terms
    dR <- 6 / rA + 6 / rB
    t0 <- max((gm$SS[2, 1] / rA + gm$SS[2, 2] / rB) / 12 - dR / 12, 0)
    expect_gt(t0, 0)
    expect_equal(
        a$dfM[2],
        (12 * t0 + dR)^2 /
            (8 * t0^2 + 2 * t0 * dR + 6 / rA^2 + 6 / rB^2)
    )
    ## the factors rest on the other 59 features
    t <- colSums(gm$SS[-1, ] - 6) / (6 * 59)
    expect_equal(a$rho, t / sqrt(prod(t)))
})
