## Means of the counts in each cell of group and time (features x cells),
## and the expected means 2^curve in the same order.
.cellMoments <- function(se) {
    y <- SummarizedExperiment::assay(se)
    rd <- SummarizedExperiment::rowData(se)
    cell <- paste(se$group, se$time)
    m <- t(rowsum(t(y), cell)) / rep(as.vector(table(cell)), each = nrow(y))
    v <- vapply(
        colnames(m),
        \(k) {
            apply(y[, cell == k, drop = FALSE], 1, stats::var)
        },
        numeric(nrow(y))
    )
    cv <- cbind(rd$curveA, rd$curveB)
    colnames(cv) <- rep(c("A", "B"), each = ncol(rd$curveA)) |>
        paste(colnames(cv))
    list(mean = m, var = v, mu = 2^cv[, colnames(m)])
}

test_that("the defaults give the draws of the earlier version", {
    ## counts and truth recorded from the version before levelRange, waveform,
    ## a period per group and individualAmpSD (main 6e2673e)
    set.seed(1)
    se <- simulateCurves(20, times = c(0, 8, 16))
    expect_identical(
        unname(colSums(SummarizedExperiment::assay(se))),
        c(
            6551,
            7075,
            5575,
            5566,
            6326,
            5489,
            7824,
            7505,
            5406,
            5234,
            5320,
            5785
        )
    )
    expect_equal(
        SummarizedExperiment::rowData(se)$phaseA[1:3],
        c(19.70271106, 15.52944465, 18.79038629),
        tolerance = 1e-9
    )
    set.seed(2)
    se <- simulateCurves(10, times = c(0, 12), individualSD = 0.2)
    expect_identical(
        unname(colSums(SummarizedExperiment::assay(se))),
        c(2252, 3018, 2811, 2664, 2546, 2617, 3608, 2745)
    )
    expect_identical(
        as.character(se$individual),
        c(
            "A1",
            "A2",
            "A1",
            "A2",
            "B1",
            "B2",
            "B1",
            "B2"
        )
    )
})

test_that("the expected curves and the counts follow the arguments", {
    set.seed(3)
    ## levelRange: sparse flat features; means, variances and zeros of the
    ## negative binomial
    se <- simulateCurves(
        300,
        times = c(0, 12),
        nRep = 100,
        levelRange = c(0, 2),
        dispersion = 0.1,
        prop = c(
            arrhythmic = 1,
            unchanged = 0,
            change = 0,
            gain = 0,
            loss = 0
        )
    )
    mo <- .cellMoments(se)
    expect_true(all(mo$mu >= 1 & mo$mu <= 4))
    expect_lt(abs(mean(mo$mean / mo$mu) - 1), 0.02)
    expect_lt(abs(mean(mo$var / (mo$mu + 0.1 * mo$mu^2)) - 1), 0.05)
    y <- SummarizedExperiment::assay(se)
    lev <- SummarizedExperiment::rowData(se)$curveA[, 1]
    p0 <- stats::dnbinom(0, size = 10, mu = 2^lev)
    expect_lt(abs(mean(y == 0) - mean(p0)), 0.01)
    ## waveform: scaled to the range -1 to 1, so that the amplitude is half
    ## the peak-to-trough range of the expected curve
    wf <- \(x) exp(cos(x))
    se <- simulateCurves(
        100,
        times = seq(0, 24, by = 0.05),
        nRep = 1,
        waveform = wf
    )
    rd <- SummarizedExperiment::rowData(se)
    half <- (apply(rd$curveA, 1, max) - apply(rd$curveA, 1, min)) / 2
    expect_equal(half, rd$ampA, tolerance = 1e-4)
    k <- which(rd$ampA > 0)[1]
    ## exp(cos(x)) spans exp(-1) to exp(1): midpoint cosh(1), half-range
    ## sinh(1)
    sc <- \(t) (wf(2 * pi * (t - rd$phaseA[k]) / 24) - cosh(1)) / sinh(1)
    expect_equal(
        unname(rd$curveA[k, "0"] - rd$curveA[k, "12"]),
        rd$ampA[k] * (sc(0) - sc(12))
    )
    se <- simulateCurves(
        200,
        times = seq(0, 22, by = 2),
        nRep = 50,
        waveform = wf
    )
    mo <- .cellMoments(se)
    expect_lt(abs(mean(mo$mean / mo$mu) - 1), 0.02)
    expect_lt(abs(mean(mo$var / (mo$mu + 0.05 * mo$mu^2)) - 1), 0.05)
    ## a period per group: each expected curve repeats with its own
    se <- simulateCurves(
        100,
        times = seq(0, 48, by = 2),
        nRep = 50,
        period = c(24, 20)
    )
    rd <- SummarizedExperiment::rowData(se)
    expect_equal(rd$curveA[, "24"], rd$curveA[, "0"])
    expect_equal(rd$curveB[, "20"], rd$curveB[, "0"])
    expect_equal(rd$curveB[, "42"], rd$curveB[, "2"])
    r <- rd$ampB > 0
    expect_gt(mean(abs(rd$curveB[r, "24"] - rd$curveB[r, "0"])), 0.1)
    expect_true(all(rd$phaseB < 20))
    mo <- .cellMoments(se)
    expect_lt(abs(mean(mo$mean / mo$mu) - 1), 0.02)
    ## with two periods no rhythmic feature keeps the same curve
    expect_false("unchanged" %in% rd$truth)
    expect_true(all(rd$truth[rd$ampA > 0 & rd$ampB > 0] == "change"))
    ## a waveform that drops the shape of its argument (pmax)
    se <- simulateCurves(20, times = c(0, 6, 12), waveform = \(x) {
        pmax(0, cos(x))
    })
    rd <- SummarizedExperiment::rowData(se)
    expect_identical(dim(rd$curveA), c(20L, 3L))
    ## pmax(0, cos) spans 0 to 1: the scaled wave is 2 pmax(0, cos) - 1
    h <- \(t) pmax(0, cos(2 * pi * (t - rd$phaseA) / 24))
    expect_equal(
        unname(rd$curveA[, "0"] - rd$curveA[, "12"]),
        2 * rd$ampA * (h(0) - h(12))
    )
})

test_that("individualAmpSD gives one amplitude factor per individual", {
    set.seed(4)
    se <- simulateCurves(
        300,
        times = seq(0, 22, by = 2),
        nRep = 100,
        levelRange = c(10, 11),
        dispersion = 1e-4,
        individualAmpSD = 0.2,
        prop = c(
            arrhythmic = 0,
            unchanged = 1,
            change = 0,
            gain = 0,
            loss = 0
        )
    )
    expect_identical(nlevels(se$individual), 200L)
    rd <- SummarizedExperiment::rowData(se)
    ## the rhythm of the expected curve (12 times over one period of a
    ## cosine: its mean is the level), and each individual's factor as the
    ## least-squares slope of its log counts on it, over features and times
    cv <- cbind(rd$curveA, rd$curveB)
    r <- cv - rowMeans(rd$curveA)
    j <- match(
        paste(se$group, se$time),
        paste(
            rep(c("A", "B"), each = 12),
            colnames(cv)
        )
    )
    z <- log2(SummarizedExperiment::assay(se)) - rowMeans(rd$curveA)
    f <- vapply(
        levels(se$individual),
        \(i) {
            s <- se$individual == i
            sum(z[, s] * r[, j[s]]) / sum(r[, j[s]]^2)
        },
        numeric(1)
    )
    expect_lt(abs(mean(f) - 1), 0.04)
    expect_lt(abs(stats::sd(f) - 0.2), 0.03)
    ## without the factor and random curves there are no individuals
    set.seed(4)
    se0 <- simulateCurves(
        300,
        times = seq(0, 22, by = 2),
        nRep = 2,
        levelRange = c(10, 11),
        dispersion = 1e-4,
        individualSD = 0,
        prop = c(
            arrhythmic = 0,
            unchanged = 1,
            change = 0,
            gain = 0,
            loss = 0
        )
    )
    expect_false("individual" %in% names(SummarizedExperiment::colData(se0)))
})

test_that("simulateCurves() rejects wrong waveforms, periods and levels", {
    expect_error(simulateCurves(10, waveform = \(x) 1), "one number")
    expect_error(simulateCurves(10, waveform = \(x) 0 * x), "non-constant")
    expect_error(simulateCurves(10, period = c(24, 20, 12)))
    expect_error(simulateCurves(10, levelRange = c(5, 2)))
    expect_error(simulateCurves(10, individualAmpSD = -1))
    expect_error(simulateCurves(10, gaps = list(A1 = c(0, 4))))
})
