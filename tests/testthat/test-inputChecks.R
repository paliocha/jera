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
        curveUncertainty = \(x) {
            curveUncertainty(res, features = x, nsim = 20L, BPPARAM = seeded())
        },
        curveTimes = \(x) {
            suppressMessages(curveTimes(
                res,
                features = x,
                nsim = 20L,
                BPPARAM = seeded()
            ))
        },
        curveValues = \(x) curveValues(res, c(0, 12), features = x),
        clusterCurves = \(x) {
            set.seed(1)
            clusterCurves(res, features = x, K = 2, nstart = 1)
        },
        functionalPCA = \(x) functionalPCA(res, features = x)
    )
    lgl <- seq_len(nrow(res)) %in% i
    expect_identical(
        rownames(curveShift(res, features = rownames(res)[rev(i)])),
        rownames(res)[rev(i)]
    )
    expect_identical(
        unique(curveValues(res, 0, features = rownames(res)[rev(i)])$feature),
        rownames(res)[rev(i)]
    )
    for (f in names(run)) {
        byIndex <- run[[f]](i)
        expect_identical(run[[f]](rownames(res)[i]), byIndex, label = f)
        expect_identical(run[[f]](lgl), byIndex, label = f)
        ## in the order asked for
        expect_identical(
            run[[f]](rownames(res)[rev(i)]),
            run[[f]](rev(i)),
            label = f
        )
        expect_error(
            run[[f]](c(i, nrow(res) + 1L)),
            "'features' must identify rows of 'res'"
        )
        expect_error(
            run[[f]](c(i, NA)),
            "'features' must identify rows of 'res'"
        )
        expect_error(
            run[[f]](c(rownames(res)[i], "nope")),
            "'features' must identify rows of 'res'"
        )
    }
})

test_that("curveShift: 'step' is one positive number of at most half the period (#171)", {
    set.seed(171)
    res <- compareCurves(simulateCurves(40), method = "test")
    i <- head(which(res$category %in% c("unchanged", "change")), 4L)
    msg <- "'step' must be one positive number of at most half the period"
    for (s in list(
        24,
        13,
        0,
        -1,
        NA,
        NA_real_,
        Inf,
        c(1, 2),
        "1",
        numeric(0)
    )) {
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
    grid <- \(s) {
        S4Vectors::metadata(curveShift(res, features = i, step = s))$prior$delta
    }
    expect_equal(grid(5), c(-12, -7.2, -2.4, 2.4, 7.2), tolerance = 1e-12)
    expect_equal(grid(9.8), c(-12, 0), tolerance = 1e-12)
    ## a step just off a divisor keeps every cell
    expect_equal(grid(8.00000001), c(-12, -4, 4), tolerance = 1e-12)
    ## a step within rounding of a divisor stays, and keeps every cell
    g <- grid(0.10000000000008)
    expect_identical(length(g), 240L)
    expect_identical(g[240], 12 - 0.10000000000008)
    expect_error(
        curveShift(res, features = i, step = 1e-8),
        "'step' is too small"
    )
    ## an integer step as a double (no overflow of the offsets)
    expect_identical(grid(3L), grid(3))
    expect_identical(grid(0.25), seq(-12, 11.75, by = 0.25))
    expect_identical(grid(3), seq(-12, 9, by = 3))
    ## a step whose ratio to the period is whole stays as given
    r23 <- compareCurves(
        simulateCurves(40, times = seq(0, 22.4, by = 1.4)),
        method = "test",
        basis = timeBasis(period = 23.8)
    )
    j <- head(which(r23$category %in% c("unchanged", "change")), 2L)
    expect_identical(
        S4Vectors::metadata(curveShift(
            r23,
            features = j,
            step = 1.4
        ))$prior$delta,
        -11.9 + seq(0, 23.8 - 1.4, by = 1.4)
    )
    r24 <- compareCurves(
        simulateCurves(40, times = seq(0, 23.1, by = 1.1)),
        method = "test",
        basis = timeBasis(period = 24.2)
    )
    j <- head(which(r24$category %in% c("unchanged", "change")), 2L)
    expect_identical(
        S4Vectors::metadata(curveShift(
            r24,
            features = j,
            step = 1.1
        ))$prior$delta,
        seq(-12.1, 12.1 - 1.1, by = 1.1)
    )
})

test_that("compareCurves names the column or argument that is wrong", {
    set.seed(501)
    se <- simulateCurves(30)
    expect_error(
        compareCurves(SummarizedExperiment::assay(se)),
        "SummarizedExperiment"
    )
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
    expect_error(
        compareCurves(se, contrast = c("A", "Z")),
        "'contrast' must name"
    )
    expect_error(
        compareCurves(se, contrast = c("A", "A")),
        "'contrast' must name"
    )
    neg <- se
    SummarizedExperiment::assay(neg)[1, 1] <- -1L
    expect_error(compareCurves(neg), "non-negative integer counts")
    frac <- se
    SummarizedExperiment::assay(frac) <- SummarizedExperiment::assay(frac) + 0.5
    expect_error(compareCurves(frac), "non-negative integer counts")
    inf <- se
    SummarizedExperiment::assay(inf) <- log2(
        SummarizedExperiment::assay(inf) + 1
    )
    SummarizedExperiment::assay(inf)[1, 1] <- Inf
    expect_error(compareCurves(inf, engine = "limma"), "finite log-scale")
    expect_error(compareCurves(se, individual = "nope"), "must exist")
    ## an individual in both groups is not nested
    se$ind <- rep_len(c("i1", "i2", "i3"), ncol(se))
    expect_error(compareCurves(se, individual = "ind"), "nested in the groups")
    se$ind2 <- paste0(se$group, rep_len(1:2, ncol(se)))
    se$ind2[se$ind2 == "A2"] <- "A1"
    se$ind2[se$ind2 == "B2"] <- "B1"
    expect_error(
        compareCurves(se, individual = "ind2"),
        "at least three individuals"
    )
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
        expect_error(
            f(se, "individual", contrast = c("A", "A")),
            msg,
            fixed = TRUE
        )
        expect_error(
            f(se, "individual", contrast = c("A", "Z")),
            msg,
            fixed = TRUE
        )
        expect_error(f(se, "individual", contrast = "A"), msg, fixed = TRUE)
    }
    ## by default the first two levels
    expect_identical(
        .contrastPair(NULL, factor(c("b", "a", "c")), "group"),
        c("a", "b")
    )
    expect_identical(
        .contrastPair(c("c", "a"), factor(c("b", "a", "c")), "group"),
        c("c", "a")
    )
})

## #206: metadata() holds the fit by row position, so a table whose rows
## were sorted, subsetted or renamed pairs a feature with the fit of
## another one. Every function that takes a result stops on it.
wholeMsg <- "is not a result as compareCurves\\(\\) returned it"

test_that("a sorted or subsetted result stops every function that takes it (#206)", {
    seeded <- \() BiocParallel::SerialParam(RNGseed = 1L)
    run <- list(
        curveValues = \(r, i) curveValues(r, c(0, 12), features = i),
        plotCurves = \(r, i) .built(plotCurves(r, i[1])),
        curveShift = \(r, i) curveShift(r, features = i),
        curveTimes = \(r, i) {
            curveTimes(r, features = i, nsim = 20L, BPPARAM = seeded())
        },
        curveUncertainty = \(r, i) {
            curveUncertainty(r, features = i, nsim = 20L, BPPARAM = seeded())
        },
        functionalPCA = \(r, i) functionalPCA(r, features = i),
        clusterCurves = \(r, i) {
            clusterCurves(r, K = 2, nstart = 1, features = i)
        },
        rotationSets = \(r, i) {
            rotationSets(r, list(s = i), nrot = 19L, minSize = 2L)
        },
        switchIndividuals = \(r, i) switchIndividuals(r, B = 2L),
        compareResponses = \(r, i) {
            compareResponses(r, c("A", "B", "A", "B"), res2 = r)
        }
    )
    fits <- list(
        edgeR = list(engine = "edgeR", method = "test"),
        limma = list(engine = "limma", method = "test"),
        DESeq2 = list(engine = "DESeq2", method = "test"),
        mash = list(engine = "edgeR", method = "mash")
    )
    if (!requireNamespace("DESeq2", quietly = TRUE)) {
        fits$DESeq2 <- NULL
    }
    set.seed(206)
    se <- simulateCurves(60)
    SummarizedExperiment::assay(se, "l") <- log2(
        SummarizedExperiment::assay(se) + 1
    )
    for (f in fits) {
        res <- compareCurves(
            se,
            engine = f$engine,
            method = f$method,
            assay = if (f$engine == "limma") "l" else 1L
        )
        ## the names of the features, in the order of the fit
        expect_identical(names(S4Vectors::metadata(res)$filtered), rownames(se))
        expect_identical(rownames(res), rownames(se))
        sorted <- res[order(res$qDiff), ]
        hits <- res[which(res$qDiff < 0.2), ]
        expect_false(identical(rownames(sorted), rownames(res)))
        expect_gt(nrow(hits), 2L)
        expect_lt(nrow(hits), nrow(res))
        for (n in names(run)) {
            expect_error(
                run[[n]](sorted, rownames(sorted)[1:3]),
                wholeMsg,
                info = paste(f$engine, f$method, n)
            )
            expect_error(
                run[[n]](hits, rownames(hits)[1:3]),
                wholeMsg,
                info = paste(f$engine, f$method, n)
            )
        }
    }
    ## the second fit of compareResponses(), named in the message
    expect_error(
        compareResponses(res, c("A", "B", "A", "B"), res2 = sorted),
        "'res2' is not a result"
    )
    expect_error(
        compareResponses(sorted, c("A", "B", "A", "B"), res2 = res),
        "'res' is not a result"
    )
    ## renamed rows, a table without the fit, and a fit without the names
    renamed <- res
    rownames(renamed) <- paste0("g", seq_len(nrow(res)))
    expect_error(curveValues(renamed, 0), wholeMsg)
    expect_error(curveValues(as.data.frame(res), 0), wholeMsg)
    old <- res
    names(S4Vectors::metadata(old)$filtered) <- NULL
    expect_error(curveValues(old, 0), wholeMsg)
    ## columns may be added or dropped: the rows are those of the fit
    wide <- res
    wide$mine <- seq_len(nrow(res))
    expect_identical(
        curveValues(wide, c(0, 12), features = 1:3),
        curveValues(res, c(0, 12), features = 1:3)
    )
    expect_identical(
        curveValues(res[, c("category", "qDiff")], c(0, 12), features = 1:3),
        curveValues(res, c(0, 12), features = 1:3)
    )
})

test_that("the result of an input without row names has its row numbers as row names (#206)", {
    set.seed(206)
    se <- simulateCurves(60)
    SummarizedExperiment::assay(se, "l") <- log2(
        SummarizedExperiment::assay(se) + 1
    )
    J <- nrow(se)
    ids <- as.character(seq_len(J))
    bare <- se
    rownames(bare) <- NULL
    md <- S4Vectors::metadata
    ## a filter of the user that sets every third feature aside: without
    ## names, and with names in another order (the flags are by position)
    keep <- rep_len(c(TRUE, TRUE, FALSE), J)
    for (flt in list(keep, stats::setNames(keep, rev(rownames(se))))) {
        res <- compareCurves(se, method = "test", filter = flt)
        r0 <- compareCurves(bare, method = "test", filter = flt)
        expect_identical(rownames(r0), ids)
        expect_identical(md(r0)$filtered, stats::setNames(!keep, ids))
        expect_identical(md(res)$filtered, stats::setNames(!keep, rownames(se)))
        expect_identical(is.na(r0$category), !keep)
        expect_equal(
            as.data.frame(r0),
            as.data.frame(res),
            ignore_attr = TRUE,
            tolerance = 0
        )
        expect_true(md(r0)$rowNumbers)
        expect_null(md(res)$rowNumbers)
    }
    ## every engine and mash: the table of the fit of the named input, and
    ## the sets of curveShift(), whose residuals are read by row (an input
    ## without row names failed there)
    sets <- list(s1 = 1:30, s2 = 31:60)
    fits <- list(
        edgeR = list(engine = "edgeR", method = "test"),
        limma = list(engine = "limma", method = "test"),
        DESeq2 = list(engine = "DESeq2", method = "test"),
        mash = list(engine = "edgeR", method = "mash")
    )
    if (!requireNamespace("DESeq2", quietly = TRUE)) {
        fits$DESeq2 <- NULL
    }
    for (f in fits) {
        a <- if (f$engine == "limma") "l" else 1L
        res <- compareCurves(
            se,
            method = f$method,
            engine = f$engine,
            assay = a
        )
        r0 <- compareCurves(
            bare,
            method = f$method,
            engine = f$engine,
            assay = a
        )
        info <- paste(f$engine, f$method)
        expect_identical(rownames(r0), ids, info = info)
        ## the columns that do not rest on the null draws of mash, whose
        ## streams go by name, or by position without names
        same <- intersect(
            c(
                "pRhythm",
                "pA",
                "pB",
                "pDiff",
                "levelDiff",
                "pLevel",
                "ampA",
                "peakB",
                "l2"
            ),
            names(res)
        )
        expect_gt(length(same), 5L)
        expect_equal(
            as.data.frame(r0[, same]),
            as.data.frame(res[, same]),
            ignore_attr = TRUE,
            tolerance = 1e-10,
            info = info
        )
        all <- which(!is.na(res$category))
        s0 <- as.data.frame(
            md(curveShift(r0, features = all, sets = sets, minSize = 3L))$sets
        )
        s1 <- as.data.frame(
            md(curveShift(res, features = all, sets = sets, minSize = 3L))$sets
        )
        expect_identical(rownames(s0), c("s1", "s2"), info = info)
        expect_true(
            all(is.finite(s0$delta)) && all(is.finite(s0$inflation)),
            info = info
        )
        expect_equal(s0, s1, tolerance = 1e-10, info = info)
    }
    ## features set aside by the filter, and sets given by the row numbers
    ## as names: the residuals of the right rows
    res <- compareCurves(se, method = "test", filter = keep)
    r0 <- compareCurves(bare, method = "test", filter = keep)
    byName <- list(s1 = as.character(1:30), s2 = as.character(31:60))
    s0 <- as.data.frame(
        md(curveShift(
            r0,
            features = which(keep),
            sets = byName,
            minSize = 3L
        ))$sets
    )
    s1 <- as.data.frame(
        md(curveShift(
            res,
            features = which(keep),
            sets = sets,
            minSize = 3L
        ))$sets
    )
    expect_equal(s0$size, c(20, 20))
    expect_equal(s0, s1, tolerance = 1e-10)
    set.seed(1)
    rs0 <- rotationSets(r0, list(s = as.character(1:20)), nrot = 19L)
    set.seed(1)
    rs1 <- rotationSets(res, list(s = 1:20), nrot = 19L)
    expect_equal(as.data.frame(rs0), as.data.frame(rs1), tolerance = 1e-10)
    set.seed(1)
    cl <- clusterCurves(r0, K = 2, nstart = 1, features = which(keep))
    expect_identical(rownames(cl), ids[keep])
    i <- which(!is.na(r0$category))[1:3]
    expect_identical(
        curveValues(r0, c(0, 12), features = as.character(i))$curve,
        curveValues(r0, c(0, 12), features = i)$curve
    )
    expect_error(curveValues(r0[order(r0$qDiff), ], 0), wholeMsg)
    expect_error(curveValues(r0[which(r0$qDiff < 0.2), ], 0), wholeMsg)
    ## two fits are matched by the names of their features, and row
    ## numbers are not names; names that are numbers are names
    cn <- c("A", "B", "A", "B")
    expect_error(compareResponses(r0, cn, res2 = r0), "row numbers")
    expect_error(compareResponses(res, cn, res2 = r0), "row numbers")
    expect_error(compareResponses(r0, cn, res2 = res), "row numbers")
    numbered <- se
    rownames(numbered) <- ids
    rn <- compareCurves(numbered, method = "test")
    expect_null(md(rn)$rowNumbers)
    ri <- compareResponses(rn, cn, res2 = rn)
    expect_identical(rownames(ri), ids)
    ## one fit of an input without row names: its rows, by their numbers
    expect_identical(rownames(compareResponses(r0, c("A", "A", "A", "B"))), ids)
})
