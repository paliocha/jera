## a daily and a tidal rhythm, hourly over 20 days, two groups; the tidal
## component of the first nDiff features is shifted by 3 h in group B, and
## the last nFlat features are flat
simTwoPeriods <- function(
    n = 200L,
    nDiff = 40L,
    nFlat = 0L,
    days = 20,
    nRep = 2L,
    sd = 0.4
) {
    tt <- rep(seq(0, 24 * days - 1), each = 2L * nRep)
    g <- rep(rep(c("A", "B"), each = nRep), length.out = length(tt))
    ph24 <- stats::runif(n, 0, 24)
    ph12 <- stats::runif(n, 0, 12.42)
    shift <- c(rep(3, nDiff), rep(0, n - nDiff))
    a <- c(rep(0.8, n - nFlat), rep(0, nFlat))
    y <- t(vapply(
        seq_len(n),
        \(i) {
            p12 <- ph12[i] + shift[i] * (g == "B")
            5 +
                a[i] * cos(2 * pi * (tt - ph24[i]) / 24) +
                a[i] * cos(2 * pi * (tt - p12) / 12.42) +
                stats::rnorm(length(tt), 0, sd)
        },
        numeric(length(tt))
    ))
    rownames(y) <- paste0("f", seq_len(n))
    SummarizedExperiment::SummarizedExperiment(
        list(expr = y),
        colData = S4Vectors::DataFrame(time = tt, group = g),
        rowData = S4Vectors::DataFrame(diff = shift != 0)
    )
}

test_that("one period keeps the basis as before", {
    b <- timeBasis("fourier", K = 2)
    expect_identical(b$K, 2L)
    expect_identical(b$period, 24)
    expect_identical(
        colnames(.evalBasis(b, 0)),
        c("cos1", "cos2", "sin1", "sin2")
    )
    expect_true(.periodic(b))
})

test_that("several periods: basis, Gram and argument checks", {
    b <- timeBasis("fourier", K = c(2, 1), period = c(24, 12.42))
    expect_identical(b$K, c(2L, 1L))
    expect_false(.periodic(b))
    B <- .evalBasis(b, 0:5)
    expect_equal(
        unname(B),
        unname(cbind(
            .evalBasis(timeBasis("fourier", K = 2), 0:5),
            .evalBasis(timeBasis("fourier", K = 1, period = 12.42), 0:5)
        ))
    )
    expect_identical(colnames(B)[5:6], c("cos1_12.42", "sin1_12.42"))
    ## the long-course Gram matrix against the mean over 2000 days
    t <- seq(0, 48000, by = 0.25)
    Bc <- .evalBasis(b, t)
    expect_lt(max(abs(crossprod(Bc) / length(t) - .centredGram(b)$G)), 1e-3)
    ## a time shift rotates each component by its own phase
    expect_equal(
        drop(.evalBasis(b, 2) %*% .shiftMatrix(b, 1.5) %*% 1:6),
        drop(.evalBasis(b, 2 - 1.5) %*% 1:6)
    )
    expect_error(
        timeBasis("fourier", K = c(2, 1), period = c(24, 12)),
        "same frequency"
    )
    expect_error(
        timeBasis("fourier", K = "auto", period = c(24, 12.42)),
        "one period"
    )
    expect_error(timeBasis("bspline", period = c(24, 12.42)), "fourier")
})

test_that("a tidal phase change is found in the tidal component only", {
    set.seed(1)
    se <- simTwoPeriods()
    truth <- SummarizedExperiment::rowData(se)$diff
    res <- compareCurves(
        se,
        engine = "limma",
        method = "test",
        basis = timeBasis("fourier", K = c(2, 1), period = c(24, 12.42)),
        ngrid = 24L
    )
    expect_true(all(
        c("pDiff_24", "qDiff_12.42", "ampA_12.42", "shift_24") %in% names(res)
    ))
    expect_true(mean(res$qDiff_12.42[truth] < 0.05) > 0.9)
    expect_true(mean(res$qDiff_12.42[!truth] < 0.05) < 0.1)
    expect_true(mean(res$qDiff_24 < 0.05) < 0.1)
    expect_true(mean(res$qDiff[truth] < 0.05) > 0.9)
    ## the tidal shift is 3 h, the daily one none
    expect_equal(stats::median(res$shift_12.42[truth]), 3, tolerance = 0.1)
    expect_lt(stats::median(abs(res$shift_24)), 0.3)
    expect_equal(res$ampA_12.42, res$ampB_12.42, tolerance = 0.1)
    ## squared L2 norms add over the components
    expect_equal(res$l2^2, res$l2_24^2 + res$l2_12.42^2)
    ## hoursDiff over the observed course (480 h)
    expect_true(all(res$hoursDiff <= 480))
    expect_gt(stats::median(res$hoursDiff[truth]), 0)
    expect_equal(
        nrow(S4Vectors::metadata(res)$timeDiff),
        ceiling(24 * 479 / 12.42) + 1
    )
    u <- curveUncertainty(res, features = 1:3, nsim = 50)
    expect_true(all(c("shift_12.42Lower", "ampA_24Upper") %in% names(u)))
    expect_silent(b <- .built(plotCurves(res, 1)))
    ## enough points for the shortest cycle, between the samples
    expect_identical(range(b$curves$x), c(0, 479))
    expect_gt(nrow(b$curves) / 2, 16 * 479 / 12.42 - 1)
})

test_that("mash with several periods", {
    set.seed(2)
    se <- simTwoPeriods(
        n = 300L,
        nDiff = 60L,
        nFlat = 100L,
        days = 15,
        nRep = 1L
    )
    truth <- SummarizedExperiment::rowData(se)$diff
    res <- compareCurves(
        se,
        engine = "limma",
        basis = timeBasis("fourier", K = 1, period = c(24, 12.42)),
        ngrid = 12L
    )
    expect_true(mean(res$qDiff[truth] < 0.05) > 0.8)
    expect_true(mean(res$qDiff[!truth] < 0.05) < 0.1)
    expect_true(mean(res$qDiff_24 < 0.05) < 0.1)
    expect_true(all(res$hoursDiff <= 15 * 24))
})

## #203: the mixtures that decide on a difference pair the coordinates
## (cosine, sine) of each harmonic of each period. They took the pairs of
## one period, (h, H + h) among 2H coordinates, which with several periods
## are coordinates of different periods.
test_that("the harmonics of the mash decision are those of each period (#203)", {
    hp <- jera:::.harmonicPairs
    expect_identical(hp(timeBasis(K = 1)), list(`1` = c(1L, 2L)))
    expect_identical(
        hp(timeBasis(K = 3)),
        list(`1` = c(1L, 4L), `2` = c(2L, 5L), `3` = c(3L, 6L))
    )
    expect_identical(
        hp(timeBasis("fourier", K = c(1, 1), period = c(24, 12.42))),
        list(`1_24` = c(1L, 2L), `1_12.42` = c(3L, 4L))
    )
    two <- timeBasis("fourier", K = c(2, 1), period = c(24, 12.42))
    expect_identical(
        hp(two),
        list(`1_24` = c(1L, 3L), `2_24` = c(2L, 4L), `1_12.42` = c(5L, 6L))
    )
    expect_identical(hp(timeBasis("bspline", df = 5)), list())
    ## the pairs are the columns of the basis: cos h and sin h of a period
    cn <- colnames(jera:::.evalBasis(two, 0:3))
    for (n in names(hp(two))) {
        expect_identical(cn[hp(two)[[n]]], paste0(c("cos", "sin"), n))
    }
})

test_that("two periods: a change of amplitude or phase of one component is a fixed direction in the frame of the shared curve (#203)", {
    b <- timeBasis("fourier", K = c(2, 1), period = c(24, 12.42))
    pairs <- jera:::.harmonicPairs(b)
    K <- 2L * length(pairs)
    set.seed(203)
    J <- 40L
    ## curves of group A; group B changes one harmonic of one period: its
    ## amplitude (rows 1 to 20) or its phase (rows 21 to 40)
    zA <- matrix(rnorm(J * K), J)
    zB <- zA
    hj <- rep_len(seq_along(pairs), J)
    f <- runif(J, 0.3, 0.8)
    th <- runif(J, 0.2, 1)
    for (j in seq_len(J)) {
        p <- pairs[[hj[j]]]
        zB[j, p] <- if (j <= 20L) {
            f[j] * zA[j, p]
        } else {
            c(
                cos(th[j]) * zA[j, p[1]] - sin(th[j]) * zA[j, p[2]],
                sin(th[j]) * zA[j, p[1]] + cos(th[j]) * zA[j, p[2]]
            )
        }
    }
    Z <- cbind(zA, zB)
    V <- array(diag(0.01, 2L * K), c(2L * K, 2L * K, J))
    D <- rbind(-diag(K), diag(K))
    Zd <- Z %*% D
    Vd <- array(diag(0.02, K), c(K, K, J))
    r <- jera:::.mcRotate(Z, V, Zd, Vd, D, pairs)
    ci <- vapply(pairs, `[`, 0L, 1L)[hj]
    si <- vapply(pairs, `[`, 0L, 2L)[hj]
    at <- function(col) r$Zr[cbind(seq_len(J), col)]
    amp <- sqrt(rowSums(matrix(zA[cbind(rep(seq_len(J), 2), c(ci, si))], J)^2))
    ## amplitude: the whole change on the cosine of its harmonic, signed
    expect_equal(at(ci)[1:20], ((f - 1) * amp)[1:20], tolerance = 1e-10)
    expect_equal(at(si)[1:20], rep(0, 20), tolerance = 1e-10)
    ## phase: the whole change on the sine of its harmonic (a chord)
    expect_equal(
        at(si)[21:40],
        (2 * amp * sin(th / 2))[21:40],
        tolerance = 1e-10
    )
    expect_equal(at(ci)[21:40], rep(0, 20), tolerance = 1e-10)
    ## nothing in the other harmonics, and the size of the change is kept
    expect_equal(rowSums(r$Zr^2), at(ci)^2 + at(si)^2, tolerance = 1e-10)
    expect_equal(rowSums(r$Zr^2), rowSums(Zd^2), tolerance = 1e-10)
    ## the classes of the decision name these directions
    Ud <- jera:::.mcClasses(D, list(diag(2L * K)), pairs)
    expect_identical(names(Ud), c("class1", paste0("harmonic", names(pairs))))
    for (n in names(pairs)) {
        expect_identical(
            which(diag(Ud[[paste0("harmonic", n)]]) == 1),
            pairs[[n]]
        )
    }
})

test_that("compareResponses(method = \"mash\") with two periods finds a change of the tidal phase (#203)", {
    set.seed(9)
    tt <- rep(seq(0, 141, by = 3), each = 6)
    g <- rep(c("A", "A", "B", "B", "C", "C"), length.out = length(tt))
    J <- 150L
    ## group C shifts the tidal component of features 1 to 30 by 2 h
    y <- t(vapply(
        seq_len(J),
        \(i) {
            5 +
                cos(2 * pi * (tt - i) / 24) +
                0.8 *
                    cos(2 * pi * (tt - i - 2 * (g == "C" & i <= 30)) / 12.42) +
                stats::rnorm(length(tt), 0, 0.5)
        },
        numeric(length(tt))
    ))
    rownames(y) <- paste0("f", seq_len(J))
    se <- SummarizedExperiment::SummarizedExperiment(
        list(expr = y),
        colData = S4Vectors::DataFrame(time = tt, group = g)
    )
    res <- suppressMessages(compareCurves(
        se,
        engine = "limma",
        method = "test",
        basis = timeBasis("fourier", K = c(1, 1), period = c(24, 12.42))
    ))
    cn <- c("A", "B", "A", "C")
    ri <- compareResponses(res, cn, method = "mash")
    expect_gte(sum(ri$differs[1:30]), 28L)
    expect_lte(sum(ri$differs[-(1:30)]), 3L)
    ## and not between A and B, which do not differ
    rn <- compareResponses(res, c("A", "A", "A", "B"), method = "mash")
    expect_lte(sum(rn$differs), 3L)
    ## the mixtures get the pairs of the basis: the lfdr is that of the
    ## decision with the pairs (cos, sin) of each period given by hand,
    ## and not that of the pairs of one period, (1, 3) and (2, 4)
    md <- S4Vectors::metadata(res)
    inp <- jera:::.crInputs(res, NULL, cn)
    G <- length(inp$w)
    cc <- jera:::.curveCoords(
        list(coef = unname(inp$coef), vcov = inp$V),
        kronecker(diag(G), jera:::.centredGram(md$basis)$Gh),
        seq_len(ncol(inp$coef))
    )
    decide <- function(pairs) {
        jera:::.mashContrast(
            cc$Z,
            cc$V,
            kronecker(inp$w, diag(4)),
            jera:::.jointClasses(md$basis, G, 4L)$Ul,
            inp$df,
            1L,
            pairs
        )$lfdr
    }
    expect_equal(ri$lfdr, decide(list(c(1L, 2L), c(3L, 4L))), tolerance = 1e-12)
    expect_gt(max(abs(ri$lfdr - decide(list(c(1L, 3L), c(2L, 4L))))), 1e-3)
})

test_that("three groups and two periods with two harmonics: the decision and its classes (#203)", {
    set.seed(11)
    tt <- rep(seq(0, 141, by = 3), each = 6)
    g <- rep(c("A", "A", "B", "B", "C", "C"), length.out = length(tt))
    J <- 150L
    ## group B shifts the daily phase of features 1 to 30 by 3 h; group C
    ## halves the tidal amplitude of features 31 to 60
    y <- t(vapply(
        seq_len(J),
        \(i) {
            5 +
                cos(2 * pi * (tt - i - 3 * (g == "B" & i <= 30)) / 24) +
                0.3 * cos(4 * pi * (tt - i) / 24) +
                (1 - 0.5 * (g == "C" & i > 30 & i <= 60)) *
                    cos(2 * pi * (tt - i) / 12.42) +
                stats::rnorm(length(tt), 0, 0.4)
        },
        numeric(length(tt))
    ))
    rownames(y) <- paste0("f", seq_len(J))
    se <- SummarizedExperiment::SummarizedExperiment(
        list(expr = y),
        colData = S4Vectors::DataFrame(time = tt, group = g)
    )
    b <- timeBasis("fourier", K = c(2, 1), period = c(24, 12.42))
    res <- suppressMessages(compareCurves(se, engine = "limma", basis = b))
    ## the pair A, B: a change of the daily phase, named as such
    pd <- S4Vectors::metadata(res)$mash$piDecide
    hp <- c("1_24", "2_24", "1_12.42")
    expect_true(all(
        c(
            paste0("harmonic", hp),
            "amplitude",
            "phase",
            paste0("amplitude", hp),
            paste0("phase", hp)
        ) %in%
            names(pd$rhythmic)
    ))
    expect_gt(pd$rhythmic[["phase1_24"]], 0.1)
    expect_lt(
        pd$rhythmic[["amplitude1_12.42"]] +
            pd$rhythmic[["phase1_12.42"]] +
            pd$rhythmic[["phase2_24"]],
        0.03
    )
    expect_gte(sum(res$qDiff[1:30] < 0.05), 28L)
    expect_lte(sum(res$qDiff[-(1:30)] < 0.05), 3L)
    ## any difference among the three groups: both sets of features
    expect_gte(sum(res$qDiffAny[1:60] < 0.05), 55L)
    expect_lte(sum(res$qDiffAny[-(1:60)] < 0.05), 4L)
    ## the pair A, C through the contrast: a change of the tidal amplitude
    rc <- suppressMessages(compareCurves(
        se,
        engine = "limma",
        basis = b,
        contrast = c("A", "C")
    ))
    pc <- S4Vectors::metadata(rc)$mash$piDecide
    expect_gt(pc$rhythmic[["amplitude1_12.42"]], 0.1)
    expect_lt(
        pc$rhythmic[["phase1_24"]] +
            pc$rhythmic[["phase1_12.42"]] +
            pc$rhythmic[["amplitude1_24"]],
        0.03
    )
})
