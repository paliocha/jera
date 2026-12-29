## Three groups, log-scale data for limma; C has a curve of its own, and
## the first feature has no observations in C.
.threeGroups <- function() {
    tt <- rep(rep(seq(0, 20, by = 4), each = 3), 3)
    g <- factor(rep(c("A", "B", "C"), each = 18))
    y <- matrix(
        8 +
            0.5 * rep(cos(2 * pi * tt / 24), each = 40) +
            rep(0.6 * sin(2 * pi * tt / 24) * (g == "C"), each = 40) +
            stats::rnorm(40 * 54, 0, 0.3),
        40,
        dimnames = list(paste0("f", 1:40), paste0("s", 1:54))
    )
    y[1, g == "C"] <- NA
    SummarizedExperiment::SummarizedExperiment(
        list(y = y),
        colData = S4Vectors::DataFrame(time = tt, group = g)
    )
}

test_that("curveValues() gives the curves and bands that plotCurves() draws", {
    set.seed(11)
    se <- simulateCurves(40)
    for (b in list(timeBasis(), timeBasis("bspline", df = 6))) {
        res <- compareCurves(se, basis = b, method = "test")
        z <- stats::qt(0.975, S4Vectors::metadata(res)$df[3])
        for (d in 0:1) {
            dr <- .drawnCurves(res, 3L, deriv = d)
            cv <- curveValues(res, dr$t, features = 3L, deriv = d)
            expect_identical(dim(cv$curve), c(length(dr$t), 2L))
            expect_equal(unname(cv$curve), dr$curve, tolerance = 1e-10)
            expect_equal(
                unname(cv$curveSE),
                (dr$upper - dr$curve) / z,
                tolerance = 1e-8
            )
        }
    }
})

test_that("the derivatives agree with finite differences", {
    set.seed(12)
    se <- simulateCurves(30)
    for (b in list(timeBasis(K = 2L), timeBasis("bspline", df = 6))) {
        res <- compareCurves(se, basis = b, method = "test")
        t0 <- c(5.3, 13.7, 30.1)
        h <- 1e-4
        f <- \(t, d) curveValues(res, t, ref = "A", deriv = d)
        for (d in 1:2) {
            up <- f(t0 + h, d - 1L)
            dn <- f(t0 - h, d - 1L)
            at <- f(t0, d)
            expect_equal(
                at$curve,
                (up$curve - dn$curve) / (2 * h),
                tolerance = 1e-5
            )
            expect_equal(
                at$diff,
                (up$diff - dn$diff) / (2 * h),
                tolerance = 1e-5
            )
        }
    }
})

test_that("curveValues() gives every group and both kinds of differences", {
    set.seed(13)
    se3 <- .threeGroups()
    r1 <- compareCurves(se3, engine = "limma", method = "test")
    r2 <- compareCurves(
        se3,
        engine = "limma",
        method = "test",
        contrast = c("C", "B")
    )
    t0 <- seq(0, 24, by = 3)
    v1 <- curveValues(r1, t0, features = -1)
    v2 <- curveValues(r2, t0, features = -1)
    expect_identical(colnames(v1$curve), c("A", "B", "C"))
    expect_identical(v1$feature[1:10], rep(c("f2", "f3"), each = 9)[1:10])
    expect_identical(v1$time[1:10], c(t0, 0))
    ## the curves do not depend on the pair put first in the design, and
    ## the third group of one fit is what plotCurves() draws in the other
    expect_equal(v1$curve, v2$curve[, c("A", "B", "C")], tolerance = 1e-8)
    expect_equal(v1$curveSE, v2$curveSE[, c("A", "B", "C")], tolerance = 1e-8)
    dr <- .drawnCurves(r2, 2L)
    expect_equal(
        unname(curveValues(r1, dr$t, features = 2L)$curve[, c("C", "B")]),
        dr$curve,
        tolerance = 1e-8
    )
    ## sum to zero by default; a reference level when one is given
    expect_identical(colnames(v1$diff), c("A", "B", "C"))
    expect_equal(unname(rowSums(v1$diff)), rep(0, nrow(v1)), tolerance = 1e-10)
    expect_equal(v1$diff, v1$curve - rowMeans(v1$curve))
    w1 <- curveValues(r1, t0, features = -1, ref = "B")
    w2 <- curveValues(r2, t0, features = -1, ref = "B")
    expect_identical(colnames(w1$diff), c("A", "C"))
    expect_equal(w1$diff[, "C"], v1$curve[, "C"] - v1$curve[, "B"])
    expect_equal(w1$diffSE, w2$diffSE[, c("A", "C")], tolerance = 1e-8)
    ## two groups: B minus the mean curve is half of B minus A
    set.seed(14)
    r <- compareCurves(simulateCurves(30))
    a <- curveValues(r, t0)
    b <- curveValues(r, t0, ref = "A")
    expect_identical(colnames(b$diff), "B")
    expect_equal(a$diff[, "B"], b$diff[, "B"] / 2)
    expect_equal(a$diff[, "A"], -a$diff[, "B"])
    expect_equal(a$diffSE[, "B"], b$diffSE[, "B"] / 2)
    ## a group without observations: its curve is NA, and the differences
    ## that need it
    v <- curveValues(r1, t0, features = "f1")
    expect_true(all(is.na(v$curve[, "C"])) && all(is.finite(v$curve[, 1:2])))
    expect_true(all(is.na(v$diff)))
    w <- curveValues(r1, t0, features = "f1", ref = "A")
    expect_true(all(is.finite(w$diff[, "B"])) && all(is.na(w$diff[, "C"])))
})

test_that("curveValues() takes a single time with every basis", {
    set.seed(16)
    se <- simulateCurves(20)
    for (b in list(timeBasis(), timeBasis("pbspline"), timeBasis("bspline"))) {
        res <- compareCurves(se, basis = b, method = "test")
        one <- curveValues(res, 6, features = 1:3)
        two <- curveValues(res, c(6, 7), features = 1:3)
        expect_identical(dim(one$curve), c(3L, 2L))
        expect_equal(one$curve, two$curve[two$time == 6, ])
        expect_equal(one$diffSE, two$diffSE[two$time == 6, ])
    }
})

test_that("curveValues() rejects wrong references, features and times", {
    set.seed(15)
    se <- simulateCurves(20)
    res <- compareCurves(se, basis = timeBasis("bspline", df = 6))
    expect_error(curveValues(res, 1, ref = "D"), "one level")
    expect_error(curveValues(res, 1, features = "nope"), "identify rows")
    expect_error(curveValues(res, 1, features = 21), "identify rows")
    expect_error(curveValues(res, 50), "range of the basis")
    expect_error(curveValues(res, NA_real_))
    expect_error(curveValues(res, 1, deriv = 0.5))
})

test_that("curveValues() gives a table without rows when no feature is selected", {
    set.seed(15)
    res <- compareCurves(simulateCurves(20), method = "test")
    full <- curveValues(res, c(0, 6), features = 1:2)
    for (f in list(integer(0), FALSE)) {
        for (ref in list(NULL, "A")) {
            cv <- curveValues(res, c(0, 6), features = f, ref = ref)
            expect_identical(nrow(cv), 0L)
            expect_identical(colnames(cv), colnames(full))
            expect_identical(dimnames(cv$curve), list(NULL, c("A", "B")))
            expect_identical(dimnames(cv$curveSE), list(NULL, c("A", "B")))
            expect_identical(dim(cv$diff), c(0L, if (is.null(ref)) 2L else 1L))
            expect_identical(dim(cv$diffSE), dim(cv$diff))
        }
    }
})

test_that("a group without a curve: no line, no band, NA values (#175)", {
    set.seed(175)
    n <- 300
    cd <- expand.grid(
        rep = 1:3,
        time = seq(3, 23, 4),
        group = factor(c("A", "B", "C"))
    )
    amp <- stats::runif(n, 0, 1.5)
    ph <- stats::runif(n, 0, 24)
    lev <- stats::runif(n, 4, 10)
    amp[1:3] <- 1.5
    lev[1:3] <- 5
    mu <- 2^(lev + amp * cos(2 * pi * outer(-ph, cd$time, "+") / 24))
    mu[1:2, cd$group == "A"] <- 0
    y <- matrix(
        stats::rnbinom(length(mu), mu = mu, size = 10),
        n,
        dimnames = list(paste0("f", 1:n), NULL)
    )
    ## feature 5: no reads in C only
    y[5, cd$group == "C"] <- 0
    ## feature 3: reads in one sample of A only, no estimable curve (#157)
    y[3, cd$group == "A"] <- 0
    y[3, which(cd$group == "A")[1]] <- 40
    se <- SummarizedExperiment::SummarizedExperiment(
        list(counts = y),
        colData = cd
    )
    res <- compareCurves(
        se,
        basis = timeBasis(K = 2),
        method = "test",
        filter = rowSums(y) > 0
    )
    expect_true(all(is.na(res$ampA[1:3])))
    ## no reads in C: its curve and every default difference NA, B - A
    ## with ref = "A" as given
    c4 <- curveValues(res, c(0, 12), features = 5)
    expect_true(all(is.na(c4$curve[, "C"]) & is.na(c4$curveSE[, "C"])))
    expect_true(all(is.na(c4$diff)) && all(is.na(c4$diffSE)))
    a4 <- curveValues(res, c(0, 12), features = 5, ref = "A")
    expect_false(anyNA(a4$diff[, "B"]) || anyNA(a4$diffSE[, "B"]))
    expect_true(all(is.na(a4$diff[, "C"])))
    expect_false(anyNA(res$ampB[1:3]))
    ## curveValues(): NA where the table has no curve, curve and
    ## difference, also for the derivative; the other groups as before
    for (d in 0:1) {
        cv <- curveValues(res, c(0, 6, 12), features = -5, deriv = d)
        noA <- rep(is.na(res$ampA[-5]), each = 3)
        expect_identical(is.na(cv$curve[, "A"]), noA)
        expect_identical(is.na(cv$curveSE[, "A"]), noA)
        expect_false(anyNA(cv$curve[, c("B", "C")]))
        for (j in c("A", "B", "C")) {
            expect_identical(is.na(cv$diff[, j]), noA)
            expect_identical(is.na(cv$diffSE[, j]), noA)
        }
        w <- curveValues(res, c(0, 6, 12), features = -5, ref = "B", deriv = d)
        expect_identical(is.na(w$diff[, "A"]), noA)
        expect_identical(is.na(w$diffSE[, "A"]), noA)
        expect_false(anyNA(w$diff[, "C"]))
        ## a reference without a curve: every difference
        a <- curveValues(res, c(0, 6, 12), features = -5, ref = "A", deriv = d)
        expect_identical(is.na(a$diff), cbind(B = noA, C = noA))
        expect_identical(is.na(a$diffSE), cbind(B = noA, C = noA))
    }
    ## plotCurves(): one line and one band, the axis from the points and
    ## the curve of B, and the legend says so
    for (f in c("f1", "f3")) {
        dc <- .drawnCurves(res, f)
        expect_identical(ncol(dc$curve), 1L)
        expect_identical(ncol(dc$upper), 1L)
        ## the line drawn is the curve of B, the band its pointwise band
        cb <- curveValues(res, dc$t, features = f)
        expect_equal(dc$curve[, 1], cb$curve[, "B"], tolerance = 1e-10)
        z <- stats::qt(
            0.975,
            S4Vectors::metadata(res)$df[match(f, rownames(res))] %||% Inf
        )
        expect_equal(
            dc$upper[, 1],
            cb$curve[, "B"] + z * cb$curveSE[, "B"],
            tolerance = 1e-8
        )
        b <- .built(plotCurves(res, f))
        expect_lt(diff(b$y), 30)
        ## the points of A are drawn, and the axis takes them
        lnA <- S4Vectors::metadata(res)$logNorm[f, cd$group == "A"]
        expect_true(all(round(lnA, 8) %in% round(b$points$y, 8)))
        expect_lte(b$y[1], min(lnA))
        expect_identical(b$labels, c("A (no curve)", "B"))
        ## the derivative: the line of B alone, its derivative
        d1 <- .drawnCurves(res, f, deriv = 1L)
        expect_identical(ncol(d1$curve), 1L)
        expect_equal(
            d1$curve[, 1],
            curveValues(res, d1$t, features = f, deriv = 1L)$curve[, "B"],
            tolerance = 1e-10
        )
    }
    ## a feature with two curves: both drawn
    expect_identical(
        ncol(.drawnCurves(res, which(!is.na(res$ampA))[1])$curve),
        2L
    )
    ## a derivative where neither group of the pair has a curve
    y[4, cd$group %in% c("A", "B")] <- 0
    se4 <- SummarizedExperiment::SummarizedExperiment(
        list(counts = y),
        colData = cd
    )
    r4 <- compareCurves(
        se4,
        basis = timeBasis(K = 2),
        method = "test",
        filter = rowSums(y) > 0
    )
    b <- .built(plotCurves(r4, "f4", deriv = 1L))
    expect_identical(
        c(nrow(b$bands), nrow(b$curves), nrow(b$points)),
        c(0L, 0L, 0L)
    )
    expect_identical(b$labels, c("A (no curve)", "B (no curve)"))
    expect_true(b$y[1] < -0.9 && b$y[1] > -1.2 && b$y[2] > 0.9 && b$y[2] < 1.2)
    ## the time axis is that of the curves, which are not drawn
    expect_true(b$x[1] <= 0 && b$x[2] >= 24)
    ## a feature set aside by the filter has no fit to draw
    rf <- compareCurves(se, basis = timeBasis(K = 2), method = "test")
    gone <- which(S4Vectors::metadata(rf)$filtered)[1]
    expect_error(plotCurves(rf, gone), "set aside by the filter")
    ## among several features too, by its name
    expect_error(
        plotCurves(rf, c(which(!S4Vectors::metadata(rf)$filtered)[1], gone)),
        paste0("set aside by the filter.*'", rownames(rf)[gone], "'")
    )
    ## a B-spline basis, at its left boundary only (a row of zeros)
    rb <- compareCurves(
        se,
        basis = timeBasis("bspline", df = 4),
        method = "test",
        filter = rowSums(y) > 0
    )
    expect_true(is.na(rb$ampA[1]))
    b1 <- curveValues(rb, min(cd$time), features = 1)
    expect_true(is.na(b1$curve[, "A"]) && is.na(b1$curveSE[, "A"]))
    expect_true(all(is.na(b1$diff)) && all(is.na(b1$diffSE)))
    bA <- curveValues(rb, min(cd$time), features = 1, ref = "A")
    expect_true(all(is.na(bA$diff)))
    bB <- curveValues(rb, min(cd$time), features = 1, ref = "B")
    expect_false(is.na(bB$diff[, "C"]) || is.na(bB$diffSE[, "C"]))
})

test_that("plotCurves() with limma: the curve of the group with observations (#175)", {
    set.seed(1751)
    se <- .threeGroups()
    ## no observations in the third group: both curves of the pair drawn
    r3 <- compareCurves(
        se,
        engine = "limma",
        method = "test",
        groupVariance = FALSE
    )
    d3 <- .drawnCurves(r3, 1)
    expect_identical(ncol(d3$curve), 2L)
    expect_false(anyNA(d3$curve))
    expect_equal(
        unname(d3$curve),
        unname(curveValues(r3, d3$t, features = 1)$curve[, c("A", "B")]),
        tolerance = 1e-10
    )
    y <- SummarizedExperiment::assay(se)
    y[1, se$group == "B"] <- NA
    SummarizedExperiment::assay(se) <- y
    res <- compareCurves(
        se,
        engine = "limma",
        method = "test",
        groupVariance = FALSE
    )
    dc <- .drawnCurves(res, 1)
    expect_identical(ncol(dc$curve), 1L)
    expect_false(anyNA(dc$curve))
    expect_false(anyNA(dc$upper))
    expect_equal(
        dc$curve[, 1],
        curveValues(res, dc$t, features = 1)$curve[, "A"],
        tolerance = 1e-10
    )
    expect_equal(
        dc$upper[, 1],
        curveValues(res, dc$t, features = 1)$curve[, "A"] +
            stats::qt(0.975, S4Vectors::metadata(res)$df[1]) *
                curveValues(res, dc$t, features = 1)$curveSE[, "A"],
        tolerance = 1e-8
    )
    ## and the other way round: with A and C without observations, the
    ## coefficient of B's level is aliased with the intercept, and neither
    ## function gives B's curve (as before; their sum is estimable)
    y <- SummarizedExperiment::assay(.threeGroups())
    y[1, se$group == "A"] <- NA
    SummarizedExperiment::assay(se) <- y
    res <- compareCurves(
        se,
        engine = "limma",
        method = "test",
        groupVariance = FALSE
    )
    cb <- curveValues(res, c(0, 6, 12), features = 1)
    expect_true(all(is.na(cb$curve[, c("A", "B")])))
    b <- .built(plotCurves(res, 1))
    expect_identical(c(nrow(b$bands), nrow(b$curves)), c(0L, 0L))
    expect_identical(b$labels, c("A (no curve)", "B (no curve)"))
})

test_that("plotCurves() with limma: an estimable curve and its points are drawn past an NA of another group (#184)", {
    ## the data points of the first point call (the samples) and the labels
    shown <- function(res, feature) {
        b <- .built(plotCurves(res, feature, lfsrLevel = NA))
        list(
            points = b$points,
            lines = length(unique(b$curves$group)),
            labels = grepv("(no curve)", b$labels, fixed = TRUE)
        )
    }
    set.seed(184)
    tt <- rep(rep(seq(0, 20, by = 4), each = 3), 3)
    g <- factor(rep(c("A", "B", "C"), each = 18))
    y <- matrix(
        8 +
            0.5 * rep(cos(2 * pi * tt / 24), each = 40) +
            stats::rnorm(40 * 54, 0, 0.3),
        40,
        dimnames = list(paste0("f", 1:40), NULL)
    )
    cd <- S4Vectors::DataFrame(time = tt, group = g)
    pair <- g != "C"

    ## three groups, limma: A without reads in feature 1; the curve and the
    ## points of B are drawn, and only A has no curve
    y1 <- y
    y1[1, g == "A"] <- NA
    r1 <- compareCurves(
        SummarizedExperiment::SummarizedExperiment(list(y = y1), colData = cd),
        engine = "limma",
        method = "test",
        groupVariance = FALSE
    )
    expect_false(anyNA(curveValues(r1, c(0, 6, 12), features = 1)$curve[, "B"]))
    s1 <- shown(r1, 1)
    expect_identical(s1$lines, 1L)
    expect_identical(nrow(s1$points), 18L)
    expect_true("A (no curve)" %in% s1$labels)
    expect_false("B (no curve)" %in% s1$labels)
    d1 <- .drawnCurves(r1, 1)
    c1 <- curveValues(r1, d1$t, features = 1)
    expect_equal(
        unname(d1$curve[, 1]),
        unname(c1$curve[, "B"]),
        tolerance = 1e-10
    )
    z1 <- stats::qt(0.975, S4Vectors::metadata(r1)$df[1])
    expect_equal(
        unname(d1$upper[, 1]),
        unname(c1$curve[, "B"] + z1 * c1$curveSE[, "B"]),
        tolerance = 1e-8
    )

    ## trend = TRUE, limma: C without reads in feature 1; the points of A and
    ## B are drawn, each without the drift of its own group
    y2 <- y
    y2[1, g == "C"] <- NA
    r2 <- compareCurves(
        SummarizedExperiment::SummarizedExperiment(list(y = y2), colData = cd),
        engine = "limma",
        method = "test",
        trend = TRUE,
        groupVariance = FALSE
    )
    s2 <- shown(r2, 1)
    expect_identical(s2$lines, 2L)
    expect_identical(nrow(s2$points), 36L)
    md2 <- S4Vectors::metadata(r2)
    drift <- drop(
        md2$design[pair, c("trendA", "trendB")] %*%
            md2$coef[1, c("trendA", "trendB")]
    )
    ## the points are in the order of the samples
    expect_identical(s2$points$x, tt[pair])
    expect_equal(
        s2$points$y,
        unname(md2$logNorm[1, pair] - drift),
        tolerance = 1e-10
    )

    ## trend = TRUE, limma: feature 1 has reads in B at three times only, so
    ## its drift is NA. The curve of B is estimable and drawn; the points of B
    ## are not (their drift is not), and A is drawn with its points.
    tt3 <- rep(rep(seq(0, 20, by = 4), each = 3), 2)
    g3 <- factor(rep(c("A", "B"), each = 18))
    y3 <- matrix(
        8 +
            0.5 * rep(cos(2 * pi * tt3 / 24), each = 40) +
            stats::rnorm(40 * 36, 0, 0.3),
        40,
        dimnames = list(paste0("f", 1:40), NULL)
    )
    y3[1, g3 == "B" & !(tt3 %in% c(0, 8, 16))] <- NA
    r3 <- compareCurves(
        SummarizedExperiment::SummarizedExperiment(
            list(y = y3),
            colData = S4Vectors::DataFrame(time = tt3, group = g3)
        ),
        engine = "limma",
        method = "test",
        basis = timeBasis(K = 1),
        trend = TRUE,
        groupVariance = FALSE
    )
    expect_false(anyNA(curveValues(r3, c(0, 6, 12), features = 1)$curve))
    s3 <- shown(r3, 1)
    expect_identical(s3$lines, 2L)
    expect_identical(nrow(s3$points), 18L)
    expect_identical(length(s3$labels), 0L)
    ## B's points are hidden; A's are its data without A's own drift
    md3 <- S4Vectors::metadata(r3)
    isA <- g3 == "A"
    expect_identical(s3$points$x, tt3[isA])
    expect_equal(
        s3$points$y,
        unname(
            md3$logNorm[1, isA] -
                md3$design[isA, "trendA"] * md3$coef[1, "trendA"]
        ),
        tolerance = 1e-10
    )
    d3 <- .drawnCurves(r3, 1)
    c3 <- curveValues(r3, d3$t, features = 1)
    expect_equal(
        unname(d3$curve),
        unname(c3$curve[, c("A", "B")]),
        tolerance = 1e-10
    )
    expect_equal(
        unname(d3$upper),
        unname(
            c3$curve[, c("A", "B")] +
                stats::qt(0.975, md3$df[1]) *
                    c3$curveSE[, c("A", "B")]
        ),
        tolerance = 1e-8
    )
})

test_that("a feature without data in the reference batch has no curve at that level, with each engine (#186)", {
    ## what plotCurves() draws: the points, lines, bands and legend labels
    shown <- function(res, feature, ...) {
        b <- .built(plotCurves(res, feature, lfsrLevel = NA, ...))
        list(
            points = nrow(b$points),
            lines = length(unique(b$curves$group)),
            bands = length(unique(b$bands$group)),
            labels = grepv("(no curve)", b$labels, fixed = TRUE)
        )
    }
    md <- S4Vectors::metadata
    tt <- rep(rep(seq(0, 20, by = 4), each = 4), 2)
    g <- factor(rep(c("A", "B"), each = 24))
    b <- factor(rep(rep(c("b1", "b2"), 12), 2))
    mk <- \(y, ...) {
        SummarizedExperiment::SummarizedExperiment(
            list(y = y),
            colData = S4Vectors::DataFrame(time = tt, group = g, ...)
        )
    }
    set.seed(186)
    yl <- matrix(
        8 +
            0.5 * rep(cos(2 * pi * tt / 24), each = 30) +
            stats::rnorm(30 * 48, 0, 0.3),
        30,
        dimnames = list(paste0("f", 1:30), NULL)
    )
    yc <- matrix(
        stats::rnbinom(
            60 * 48,
            mu = 200 * 2^(0.5 * rep(cos(2 * pi * tt / 24), each = 60)),
            size = 20
        ),
        60,
        dimnames = list(paste0("f", 1:60), NULL)
    )
    ## feature 1 has nothing in the reference batch b1: no value (limma),
    ## no read (the count engines)
    yl[1, b == "b1"] <- NA
    yc[1, b == "b1"] <- 0
    ## feature 3 has one sample with data there, which is enough: a value
    ## of zero (limma), a few reads (the count engines)
    yl[3, b == "b1"] <- NA
    yl[3, which(b == "b1")[5]] <- 0
    yc[3, b == "b1"] <- 0L
    yc[3, which(b == "b1")[5]] <- 7L
    tm <- c(0, 6, 12)
    ## DESeq2 is suggested: without it the other engines are still tested
    engines <- c(
        "limma",
        "edgeR",
        if (requireNamespace("DESeq2", quietly = TRUE)) "DESeq2"
    )
    for (e in engines) {
        y <- if (e == "limma") yl else yc
        fit <- \(b) {
            suppressWarnings(compareCurves(
                mk(y, batch = b),
                engine = e,
                method = "test",
                batch = "batch",
                groupVariance = FALSE
            ))
        }
        r <- fit(b)
        ## the same data with b2 as the reference: its level has data
        r2 <- fit(stats::relevel(b, "b2"))
        expect_identical(
            md(r)$batchReference,
            c(FALSE, rep(TRUE, nrow(y) - 1L))
        )
        expect_identical(md(r2)$batchReference, rep(TRUE, nrow(y)))
        expect_false(anyNA(curveValues(r, tm, features = 3)$curve))
        cv <- curveValues(r, tm, features = 1:2)
        cv2 <- curveValues(r2, tm, features = 1:2)
        ## the level-dependent values of feature 1 are NA for every group,
        ## those of feature 2 are given
        expect_true(
            all(is.na(cv$curve[1:3, ])) && all(is.na(cv$curveSE[1:3, ]))
        )
        expect_false(anyNA(cv$curve[4:6, ]) || anyNA(cv$curveSE[4:6, ]))
        expect_false(anyNA(cv2$curve) || anyNA(cv2$curveSE))
        ## the differences are kept and are those of the fit whose
        ## reference batch has data, as are the derivatives
        expect_false(anyNA(cv$diff) || anyNA(cv$diffSE))
        expect_equal(cv$diff, cv2$diff, tolerance = 1e-6)
        expect_equal(cv$diffSE, cv2$diffSE, tolerance = 1e-6)
        expect_equal(
            curveValues(r, tm, features = 1, ref = "A")$diff,
            curveValues(r2, tm, features = 1, ref = "A")$diff,
            tolerance = 1e-6
        )
        d1 <- curveValues(r, tm, features = 1, deriv = 1L)
        d2 <- curveValues(r2, tm, features = 1, deriv = 1L)
        expect_false(anyNA(d1$curve) || anyNA(d1$curveSE) || anyNA(d1$diff))
        expect_gt(max(abs(d1$curve)), 0)
        for (v in c("curve", "curveSE", "diff", "diffSE")) {
            expect_equal(d1[[v]], d2[[v]], tolerance = 1e-6)
        }
        ## plotCurves(): the points, no line and no band, and the legend
        ## says so for both groups; the derivative and feature 2 are drawn
        s <- shown(r, "f1")
        ## the time axis is that of the whole cycle also without curves
        b1 <- .built(plotCurves(r, "f1"))
        expect_identical(max(b1$points$x), 20)
        expect_true(b1$x[1] <= 0 && b1$x[2] >= 24)
        expect_identical(s$points, sum(!is.na(y[1, ])))
        expect_identical(c(s$lines, s$bands), c(0L, 0L))
        expect_identical(s$labels, c("A (no curve)", "B (no curve)"))
        for (s in list(
            shown(r, "f1", deriv = 1L),
            shown(r, "f2"),
            shown(r2, "f1")
        )) {
            expect_identical(c(s$lines, s$bands), c(2L, 2L))
            expect_identical(s$labels, character(0))
        }
    }
    ## three groups: no curve for any of them, the differences are kept
    g3 <- factor(rep(c("A", "B", "C"), each = 16))
    r <- suppressWarnings(compareCurves(
        SummarizedExperiment::SummarizedExperiment(
            list(y = yl),
            colData = S4Vectors::DataFrame(
                time = rep(rep(seq(0, 18, by = 6), each = 4), 3),
                group = g3,
                batch = factor(rep(c("b1", "b2"), 24))
            )
        ),
        engine = "limma",
        batch = "batch",
        groupVariance = FALSE
    ))
    expect_identical(md(r)$batchReference, c(FALSE, rep(TRUE, 29)))
    cv <- curveValues(r, tm, features = 1:2, ref = "A")
    expect_identical(dim(cv$curve), c(6L, 3L))
    expect_true(all(is.na(cv$curve[1:3, ])) && !anyNA(cv$curve[4:6, ]))
    expect_false(anyNA(cv$diff))
    ## no element without a factor batch variable: none at all, a numeric
    ## one (its reference is the mean), or one that was dropped whole
    num <- as.numeric(b == "b2")
    lim <- \(se, ...) {
        suppressWarnings(compareCurves(
            se,
            engine = "limma",
            method = "test",
            groupVariance = FALSE,
            ...
        ))
    }
    expect_null(md(lim(mk(yl)))$batchReference)
    r <- lim(mk(yl, x = num), batch = "x")
    expect_null(md(r)$batchReference)
    expect_false(anyNA(curveValues(r, tm, features = 1)$curve))
    expect_null(md(lim(mk(yl, lane = g), batch = "lane"))$batchReference)
    ## every factor batch variable counts, a numeric one beside it does
    ## not, and a feature set aside by the filter has NA
    b2 <- factor(rep(c("p", "q", "q", "p"), 12))
    yl[2, b2 == "p"] <- NA
    r <- lim(
        mk(yl, batch = b, prep = b2, x = stats::rnorm(48)),
        batch = c("batch", "prep", "x"),
        filter = seq_len(30) != 3L
    )
    expect_identical(
        md(r)$batchReference,
        c(FALSE, FALSE, NA, rep(TRUE, 27))
    )
    cv <- curveValues(r, tm, features = c(2, 4))
    expect_true(all(is.na(cv$curve[1:3, ])) && !anyNA(cv$curve[4:6, ]))
    expect_false(anyNA(cv$diff))
})
