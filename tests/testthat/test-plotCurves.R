## plotCurves() returns a ggplot (#207). The numbers that it draws are
## held against curveValues() and the data of the fit; .built() (in
## helper-plotCurves.R) builds every plot.
.plotFit <- function(method = "test", ...) {
    set.seed(2070)
    compareCurves(simulateCurves(60), method = method, ...)
}

test_that("plotCurves() returns a ggplot of one feature: points, curves, bands, labels", {
    res <- .plotFit()
    md <- S4Vectors::metadata(res)
    p <- plotCurves(res, "f3")
    b <- .built(p)
    expect_identical(b$title, paste0("f3: ", res$category[3]))
    expect_identical(b$labels, c("A", "B"))
    expect_identical(p$labels$y, "log2 normalized expression")
    expect_identical(b$panels, character(0))
    ## the points are the data of the fit, in the order of the samples
    expect_identical(b$points$x, md$time)
    expect_identical(b$points$y, unname(md$logNorm[3, ]))
    expect_identical(as.vector(b$points$group), as.integer(md$group))
    ## 200 times over whole cycles, the curves of curveValues()
    tg <- seq(0, 48, length.out = 200)
    expect_equal(b$curves$x, rep(tg, 2))
    cv <- curveValues(res, tg, "f3")
    expect_identical(b$curves$y, as.vector(cv$curve))
    ## by name, by number and by a logical index: the same plot
    for (f in list(3L, seq_len(nrow(res)) == 3L)) {
        expect_identical(.built(plotCurves(res, f))[1:4], b[1:4])
    }
    ## the derivative has its own axis title
    expect_identical(plotCurves(res, 3, deriv = 2L)$labels$y, "derivative of order 2")
})

test_that("each group's band is its own curve plus and minus the t quantile times its standard error", {
    res <- .plotFit()
    md <- S4Vectors::metadata(res)
    col <- c("#111111", "#eeeeee")
    for (level in c(0.95, 0.8)) {
        b <- .built(plotCurves(res, 5, col = col, level = level))
        tg <- b$curves$x[1:200]
        cv <- curveValues(res, tg, 5)
        z <- stats::qt(1 - (1 - level) / 2, md$df[5])
        ## the standard errors of the two groups differ, so that a band
        ## given to the other group is seen
        expect_gt(max(abs(cv$curveSE[, "A"] - cv$curveSE[, "B"])), 1e-3)
        for (k in 1:2) {
            ## the band and the line of a group, by its colour
            bd <- b$bands[b$bands$fill == col[k], ]
            ln <- b$curves[b$curves$colour == col[k], ]
            expect_identical(nrow(bd), 200L)
            expect_identical(ln$y, unname(cv$curve[, k]))
            expect_equal(bd$ymax, unname(cv$curve[, k] + z * cv$curveSE[, k]),
                tolerance = 1e-12
            )
            expect_equal(bd$ymin, unname(cv$curve[, k] - z * cv$curveSE[, k]),
                tolerance = 1e-12
            )
        }
    }
    ## no band without a level
    b <- .built(plotCurves(res, 5, level = NA))
    expect_identical(nrow(b$bands), 0L)
    expect_identical(nrow(b$curves), 400L)
})

test_that("several features give panels in the order asked for", {
    res <- .plotFit()
    md <- S4Vectors::metadata(res)
    ask <- c("f9", "f2", "f30", "f4")
    p <- plotCurves(res, ask)
    b <- .built(p)
    ## the panels, in the order of the layout, and no title above them
    expect_identical(b$panels, paste0(ask, ": ", res$category[match(ask, rownames(res))]))
    expect_null(b$title)
    tg <- seq(0, 48, length.out = 200)
    for (k in seq_along(ask)) {
        ln <- b$curves[b$curves$PANEL == k, ]
        expect_identical(ln$y, as.vector(curveValues(res, tg, ask[k])$curve))
        pt <- b$points[b$points$PANEL == k, ]
        expect_identical(pt$y, unname(md$logNorm[ask[k], ]))
    }
    ## a feature asked for twice is drawn once; an index works as names do
    i <- match(ask, rownames(res))
    expect_identical(.built(plotCurves(res, c(i, i[1])))$panels, b$panels)
    ## every panel has its own y-axis
    lay <- ggplot2::ggplot_build(p)$layout
    yr <- vapply(lay$panel_params, \(pp) pp$y.range, numeric(2))
    expect_gt(length(unique(yr[1, ])), 1L)
    ## the shaded times of a panel are those of its feature drawn alone
    dr <- which(res$category %in% c("change", "gain", "loss") & res$hoursDiff > 0)
    expect_gt(length(dr), 1L)
    both <- .built(plotCurves(res, c(1L, dr[1:2])))
    for (k in 1:2) {
        alone <- .built(plotCurves(res, dr[k]))$shade
        expect_gt(nrow(alone), 0L)
        sh <- both$shade[both$shade$PANEL == k + 1L, ]
        expect_identical(sh[c("xmin", "xmax")], alone[c("xmin", "xmax")], ignore_attr = TRUE)
    }
    expect_identical(sum(both$shade$PANEL == 1L), 0L)
})

test_that("the shaded times are intervals within the range of the curves", {
    expect_identical(
        .plotRuns(c(4, 0, 1, 10, 30), c(5, 1, 2, 11, 31), c(0.5, 20)),
        data.frame(xmin = c(0.5, 4, 10), xmax = c(2, 5, 11))
    )
    expect_identical(nrow(.plotRuns(numeric(0), numeric(0), c(0, 24))), 0L)
    for (m in c("test", "mash")) {
        res <- .plotFit(m)
        md <- S4Vectors::metadata(res)
        dr <- which(res$category %in% c("change", "gain", "loss") & res$hoursDiff > 0)
        for (i in dr[1:3]) {
            s <- .built(plotCurves(res, i))$shade
            expect_true(all(s$xmin >= 0 & s$xmax <= 48 & s$xmax > s$xmin))
            ## apart from each other
            expect_true(all(s$xmin[-1] > s$xmax[-nrow(s)]))
            ## the same in both cycles; their length over one is that of
            ## hoursDiff: with "mash" on its grid, with "test" on the 200
            ## times of the plot, where every end of an interval may lie
            ## a step of either grid (24 / 96 h) from that of hoursDiff
            day <- pmin(s$xmax, 24) - pmin(s$xmin, 24)
            expect_equal(sum(s$xmax - s$xmin), 2 * sum(day), tolerance = 1e-8)
            if (m == "mash") {
                expect_equal(sum(day), res$hoursDiff[i], tolerance = 1e-8)
            } else {
                expect_lt(abs(sum(day) - res$hoursDiff[i]), nrow(s) * 0.25)
            }
        }
        ## none with lfsrLevel = NA, and none for a feature not called
        expect_identical(nrow(.built(plotCurves(res, dr[1], lfsrLevel = NA))$shade), 0L)
        un <- which(res$category %in% "unchanged")[1]
        expect_identical(nrow(.built(plotCurves(res, un))$shade), 0L)
    }
})

test_that("the plot does not hold the fit", {
    res <- .plotFit()
    size <- \(x) length(serialize(x, NULL))
    ## the same fit with 20 MB more in its metadata
    big <- res
    S4Vectors::metadata(big)$ballast <- raw(2e7)
    p <- plotCurves(res, 1:2)
    ## made inside a function whose frame holds the fit
    q <- (\(r, i) plotCurves(r, i))(big, 1:2)
    expect_identical(size(q), size(p))
    expect_lt(size(q), size(big) / 2)
    ## no environment of the plot holds the result
    envs <- c(
        list(p$plot_env),
        lapply(p$layers, \(l) environment(l$mapping[[1L]])),
        lapply(p$layers, \(l) environment(l$super))
    )
    for (e in envs) {
        expect_false(any(c("res", "md") %in% ls(e, all.names = TRUE)))
    }
    ## a plot that is saved and read again draws the same
    f <- tempfile(fileext = ".rds")
    on.exit(unlink(f))
    saveRDS(p, f)
    expect_identical(.built(readRDS(f))[1:4], .built(p)[1:4])
})

test_that("plotCurves() leaves the theme and the options of the session as they are", {
    res <- .plotFit()
    th <- ggplot2::theme_get()
    op <- options()
    dv <- grDevices::dev.list()
    p <- plotCurves(res, 1:3)
    expect_identical(ggplot2::theme_get(), th)
    expect_identical(options(), op)
    expect_identical(grDevices::dev.list(), dv)
    ## and its look does not depend on the theme of the session
    old <- ggplot2::theme_set(ggplot2::theme_dark(base_size = 20))
    on.exit(ggplot2::theme_set(old))
    q <- plotCurves(res, 1:3)
    expect_identical(q$theme, p$theme)
    expect_true(attr(q$theme, "complete"))
    expect_identical(q$theme$text$size, 11)
    ## a theme of the user replaces it
    expect_identical((q + ggplot2::theme_minimal(base_size = 9))$theme$text$size, 9)
})

test_that("col gives the colours of the two groups; the groups differ in line type and shape too", {
    res <- .plotFit()
    b <- .built(plotCurves(res, 2))
    expect_identical(unique(b$points$colour), c("#1b6ca8", "#d1495b"))
    expect_identical(unique(b$curves$colour), c("#1b6ca8", "#d1495b"))
    expect_identical(unique(b$bands$fill), c("#1b6ca8", "#d1495b"))
    expect_identical(unique(b$curves$linetype), c("solid", "dashed"))
    expect_identical(unique(b$points$shape), c(16L, 17L), ignore_attr = TRUE)
    b <- .built(plotCurves(res, 2, col = c(B = "black", A = "orange")))
    ## by position, as before: the first colour is that of the first group
    expect_identical(unique(b$points$colour), c("black", "orange"))
    expect_identical(unique(b$curves$colour[b$curves$group == 1L]), "black")
    expect_identical(unique(b$bands$fill), c("black", "orange"))
})

test_that("'features' must identify rows; a group without a curve in some panels is named there", {
    res <- .plotFit()
    msg <- "'features' must identify at least one row of 'res'"
    expect_error(plotCurves(res), msg)
    expect_error(plotCurves(res, NULL), msg)
    expect_error(plotCurves(res, character(0)), msg)
    expect_error(plotCurves(res, rep(FALSE, nrow(res))), msg)
    expect_error(plotCurves(res, "nope"), "'features' must identify rows of 'res'")
    expect_error(plotCurves(res, c(1, 999)), "'features' must identify rows of 'res'")
    ## counts without reads of A in the first feature
    set.seed(2071)
    se <- simulateCurves(60)
    y <- SummarizedExperiment::assay(se)
    y[1, se$group == "A"] <- 0L
    SummarizedExperiment::assay(se) <- y
    r <- compareCurves(se, method = "test")
    expect_true(is.na(r$ampA[1]))
    one <- .built(plotCurves(r, 1))
    expect_identical(one$labels, c("A (no curve)", "B"))
    expect_false(grepl("no curve", one$title, fixed = TRUE))
    two <- .built(plotCurves(r, 2:1))
    expect_identical(two$labels, c("A", "B"))
    expect_identical(grepl("(no curve: A)", two$panels, fixed = TRUE), c(FALSE, TRUE))
    ## its points are drawn, its line and band are not
    expect_identical(sort(unique(two$points$group[two$points$PANEL == 2L])), 1:2)
    expect_identical(unique(two$curves$group[two$curves$PANEL == 2L]), 2L)
    expect_identical(unique(two$bands$group[two$bands$PANEL == 2L]), 2L)
})
