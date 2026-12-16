## Wrong input stops with a message that names the problem.

test_that("timeBasis rejects impossible bases", {
    expect_error(timeBasis("bspline", df = 2), "'df' must be at least 3")
    expect_error(timeBasis("pbspline", df = 2), "'df' must be at least 3")
    expect_error(timeBasis(period = 0), "'period' must be positive")
    expect_error(timeBasis(period = -24), "'period' must be positive")
    expect_error(timeBasis(period = "24"), "'period' must be positive")
    expect_error(timeBasis("nope"))
    b <- timeBasis("fourier", K = 2, period = c(24, 12.42))
    expect_identical(b$K, c(2L, 2L))
    a <- timeBasis(K = "auto", Kmax = 4)
    expect_true(a$auto)
    expect_identical(a$K, 1L)
    expect_identical(a$Kmax, 4L)
})

test_that("features: row names, and an error for what is not a row of res (#170)", {
    set.seed(170)
    res <- compareCurves(simulateCurves(60), method = "test")
    i <- head(which(res$category %in% c("unchanged", "change")), 12L)
    seeded <- \() BiocParallel::SerialParam(RNGseed = 1L)
    run <- list(
        curveShift = \(x) curveShift(res, features = x),
        curveUncertainty = \(x) curveUncertainty(res, features = x, nsim = 20L, BPPARAM = seeded()),
        curveTimes = \(x) suppressMessages(curveTimes(res, features = x, nsim = 20L, BPPARAM = seeded())),
        curveValues = \(x) curveValues(res, c(0, 12), features = x),
        clusterCurves = \(x) {
            set.seed(1)
            clusterCurves(res, features = x, K = 2, nstart = 1)
        },
        functionalPCA = \(x) functionalPCA(res, features = x)
    )
    lgl <- seq_len(nrow(res)) %in% i
    expect_identical(rownames(curveShift(res, features = rownames(res)[rev(i)])), rownames(res)[rev(i)])
    expect_identical(unique(curveValues(res, 0, features = rownames(res)[rev(i)])$feature), rownames(res)[rev(i)])
    for (f in names(run)) {
        byIndex <- run[[f]](i)
        expect_identical(run[[f]](rownames(res)[i]), byIndex, label = f)
        expect_identical(run[[f]](lgl), byIndex, label = f)
        ## in the order asked for
        expect_identical(run[[f]](rownames(res)[rev(i)]), run[[f]](rev(i)), label = f)
        expect_error(run[[f]](c(i, nrow(res) + 1L)), "'features' must identify rows of 'res'")
        expect_error(run[[f]](c(i, NA)), "'features' must identify rows of 'res'")
        expect_error(run[[f]](c(rownames(res)[i], "nope")), "'features' must identify rows of 'res'")
    }
})

test_that("curveShift: 'step' is one positive number of at most half the period (#171)", {
    set.seed(171)
    res <- compareCurves(simulateCurves(40), method = "test")
    i <- head(which(res$category %in% c("unchanged", "change")), 4L)
    msg <- "'step' must be one positive number of at most half the period"
    for (s in list(24, 13, 0, -1, NA, NA_real_, Inf, c(1, 2), "1", numeric(0))) {
        expect_error(curveShift(res, features = i, step = s), msg)
    }
    ## half the period is allowed; a step that does not divide the period
    ## has the nearest whole number of cells
    expect_identical(nrow(curveShift(res, features = i, step = 12)), 4L)
    expect_identical(
        curveShift(res, features = i, step = 5),
        curveShift(res, features = i, step = 4.8)
    )
    ## the grids, against values given here
    grid <- \(s) S4Vectors::metadata(curveShift(res, features = i, step = s))$prior$delta
    expect_equal(grid(5), c(-12, -7.2, -2.4, 2.4, 7.2), tolerance = 1e-12)
    expect_equal(grid(9.8), c(-12, 0), tolerance = 1e-12)
    ## a step just off a divisor keeps every cell
    expect_equal(grid(8.00000001), c(-12, -4, 4), tolerance = 1e-12)
    ## a step within rounding of a divisor stays, and keeps every cell
    g <- grid(0.10000000000008)
    expect_identical(length(g), 240L)
    expect_identical(g[240], 12 - 0.10000000000008)
    expect_error(curveShift(res, features = i, step = 1e-8), "'step' is too small")
    ## an integer step as a double (no overflow of the offsets)
    expect_identical(grid(3L), grid(3))
    expect_identical(grid(0.25), seq(-12, 11.75, by = 0.25))
    expect_identical(grid(3), seq(-12, 9, by = 3))
    ## a step whose ratio to the period is whole stays as given
    r23 <- compareCurves(simulateCurves(40, times = seq(0, 22.4, by = 1.4)),
        method = "test", basis = timeBasis(period = 23.8)
    )
    j <- head(which(r23$category %in% c("unchanged", "change")), 2L)
    expect_identical(
        S4Vectors::metadata(curveShift(r23, features = j, step = 1.4))$prior$delta,
        -11.9 + seq(0, 23.8 - 1.4, by = 1.4)
    )
    r24 <- compareCurves(simulateCurves(40, times = seq(0, 23.1, by = 1.1)),
        method = "test", basis = timeBasis(period = 24.2)
    )
    j <- head(which(r24$category %in% c("unchanged", "change")), 2L)
    expect_identical(
        S4Vectors::metadata(curveShift(r24, features = j, step = 1.1))$prior$delta,
        seq(-12.1, 12.1 - 1.1, by = 1.1)
    )
})

test_that("compareCurves names the column or argument that is wrong", {
    set.seed(501)
    se <- simulateCurves(30)
    expect_error(compareCurves(SummarizedExperiment::assay(se)), "SummarizedExperiment")
    ## a class that extends SummarizedExperiment is accepted
    rse <- as(se, "RangedSummarizedExperiment")
    expect_s4_class(rse, "RangedSummarizedExperiment")
    expect_identical(
        as.data.frame(compareCurves(rse, method = "test")),
        as.data.frame(compareCurves(se, method = "test"))
    )
    one <- se
    one$group <- "A"
    expect_error(compareCurves(one), "two or more levels")
    na <- se
    na$time[1] <- NA
    expect_error(compareCurves(na), "numeric without NAs")
    expect_error(compareCurves(se, contrast = c("A", "Z")), "'contrast' must name")
    expect_error(compareCurves(se, contrast = c("A", "A")), "'contrast' must name")
    neg <- se
    SummarizedExperiment::assay(neg)[1, 1] <- -1L
    expect_error(compareCurves(neg), "non-negative integer counts")
    frac <- se
    SummarizedExperiment::assay(frac) <- SummarizedExperiment::assay(frac) + 0.5
    expect_error(compareCurves(frac), "non-negative integer counts")
    inf <- se
    SummarizedExperiment::assay(inf) <- log2(SummarizedExperiment::assay(inf) + 1)
    SummarizedExperiment::assay(inf)[1, 1] <- Inf
    expect_error(compareCurves(inf, engine = "limma"), "finite log-scale")
    expect_error(compareCurves(se, individual = "nope"), "must exist")
    ## an individual in both groups is not nested
    se$ind <- rep_len(c("i1", "i2", "i3"), ncol(se))
    expect_error(compareCurves(se, individual = "ind"), "nested in the groups")
    se$ind2 <- paste0(se$group, rep_len(1:2, ncol(se)))
    se$ind2[se$ind2 == "A2"] <- "A1"
    se$ind2[se$ind2 == "B2"] <- "B1"
    expect_error(compareCurves(se, individual = "ind2"), "at least three individuals")
    expect_error(compareCurves(se, method = "nope"))
    expect_error(compareCurves(se, band = "nope"))
})

test_that("the category is `unchanged`, and `same` in `prop` is an error", {
    lev <- c("arrhythmic", "unchanged", "change", "gain", "loss")
    expect_error(
        simulateCurves(20, prop = c(arrhythmic = 0.5, same = 0.5)),
        "`same` is now `unchanged`"
    )
    set.seed(1)
    se <- simulateCurves(60)
    expect_setequal(SummarizedExperiment::rowData(se)$truth, lev)
    for (m in c("test", "mash")) {
        res <- compareCurves(se, method = m)
        expect_identical(levels(res$category), lev)
        expect_false("same" %in% res$category)
    }
})

test_that("the contrast is checked in the same way wherever it is given", {
    set.seed(1)
    se <- simulateCurves(30, nRep = 3, individualSD = 0.1)
    msg <- "'contrast' must name two different levels of 'group'"
    for (f in list(compareCurves, comparePeriods)) {
        expect_error(f(se, contrast = c("A", "A")), msg, fixed = TRUE)
        expect_error(f(se, contrast = c("A", "Z")), msg, fixed = TRUE)
    }
    ## permuteIndividuals() and leaveOneOut() said "two levels" and let a
    ## level named twice pass the check
    for (f in list(permuteIndividuals, leaveOneOut)) {
        expect_error(f(se, "individual", contrast = c("A", "A")), msg, fixed = TRUE)
        expect_error(f(se, "individual", contrast = c("A", "Z")), msg, fixed = TRUE)
        expect_error(f(se, "individual", contrast = "A"), msg, fixed = TRUE)
    }
    ## by default the first two levels
    expect_identical(.contrastPair(NULL, factor(c("b", "a", "c")), "group"), c("a", "b"))
    expect_identical(.contrastPair(c("c", "a"), factor(c("b", "a", "c")), "group"), c("c", "a"))
})
