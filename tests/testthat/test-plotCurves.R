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
    expect_identical(
        plotCurves(res, 3, deriv = 2L)$labels$y,
        "derivative of order 2"
    )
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
            expect_equal(
                bd$ymax,
                unname(cv$curve[, k] + z * cv$curveSE[, k]),
                tolerance = 1e-12
            )
            expect_equal(
                bd$ymin,
                unname(cv$curve[, k] - z * cv$curveSE[, k]),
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
    expect_identical(
        b$panels,
        paste0(ask, ": ", res$category[match(ask, rownames(res))])
    )
    expect_null(b$title)
    tg <- seq(0, 48, length.out = 200)
    for (k in seq_along(ask)) {
        ln <- b$curves[b$curves$PANEL == k, ]
        ## at a tolerance: the plot takes the curves of the four features
        ## in one call, and a product over other rows can differ by a bit
        expect_equal(
            ln$y,
            as.vector(curveValues(res, tg, ask[k])$curve),
            tolerance = 1e-12
        )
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
    dr <- which(
        res$category %in% c("change", "gain", "loss") & res$hoursDiff > 0
    )
    expect_gt(length(dr), 1L)
    both <- .built(plotCurves(res, c(1L, dr[1:2])))
    for (k in 1:2) {
        alone <- .built(plotCurves(res, dr[k]))$shade
        expect_gt(nrow(alone), 0L)
        sh <- both$shade[both$shade$PANEL == k + 1L, ]
        expect_identical(
            sh[c("xmin", "xmax")],
            alone[c("xmin", "xmax")],
            ignore_attr = TRUE
        )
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
        dr <- which(
            res$category %in% c("change", "gain", "loss") & res$hoursDiff > 0
        )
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
        expect_identical(
            nrow(.built(plotCurves(res, dr[1], lfsrLevel = NA))$shade),
            0L
        )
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
    expect_identical(
        (q + ggplot2::theme_minimal(base_size = 9))$theme$text$size,
        9
    )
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
    expect_error(
        plotCurves(res, "nope"),
        "'features' must identify rows of 'res'"
    )
    expect_error(
        plotCurves(res, c(1, 999)),
        "'features' must identify rows of 'res'"
    )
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
    expect_identical(
        grepl("(no curve: A)", two$panels, fixed = TRUE),
        c(FALSE, TRUE)
    )
    ## its points are drawn, its line and band are not
    expect_identical(
        sort(unique(two$points$group[two$points$PANEL == 2L])),
        1:2
    )
    expect_identical(unique(two$curves$group[two$curves$PANEL == 2L]), 2L)
    expect_identical(unique(two$bands$group[two$bands$PANEL == 2L]), 2L)
})

test_that("the bands are those of the design rows and the coefficient covariance, per feature", {
    ## not through curveValues(): the rows of the design of each group at
    ## the times of the plot, the coefficients and their covariance, and
    ## the t quantile on the degrees of freedom of each feature
    res <- .plotFit(basis = timeBasis(K = 2))
    ask <- c(4L, 11L)
    ## other degrees of freedom for the second feature, so that the
    ## quantile of the first given to both panels is seen
    S4Vectors::metadata(res)$df[11] <- 4
    md <- S4Vectors::metadata(res)
    b <- .built(plotCurves(res, ask, level = 0.9))
    tg <- seq(0, 48, length.out = 200)
    Bg <- .evalBasis(md$basis, tg)
    K <- ncol(Bg)
    zero <- matrix(0, 200, ncol(md$coef) - 2 - 2 * K)
    X <- list(cbind(1, 0, Bg, 0 * Bg, zero), cbind(1, 1, 0 * Bg, Bg, zero))
    for (k in 1:2) {
        cf <- md$coef[ask[k], ]
        V <- md$vcov[ask[k], , ]
        z <- stats::qt(0.95, md$df[ask[k]])
        for (g in 1:2) {
            f <- drop(X[[g]] %*% cf)
            se <- sqrt(rowSums((X[[g]] %*% V) * X[[g]]))
            ln <- b$curves[b$curves$PANEL == k & b$curves$group == g, ]
            bd <- b$bands[b$bands$PANEL == k & b$bands$group == g, ]
            expect_equal(ln$x, tg)
            expect_equal(ln$y, f, tolerance = 1e-10)
            expect_equal(bd$ymin, f - z * se, tolerance = 1e-8)
            expect_equal(bd$ymax, f + z * se, tolerance = 1e-8)
        }
    }
})

test_that("the shaded times are the flagged times of the grid, for the curve and its derivative", {
    ## whether time t lies in a shaded interval
    inside <- \(s, t) vapply(t, \(u) any(s$xmin <= u & u < s$xmax), NA)
    ## method "mash": the times of the grid of the fit whose Bayesian
    ## FDR of a change is below the level, in both cycles
    res <- .plotFit("mash")
    md <- S4Vectors::metadata(res)
    tl <- md$mash$lfsrTime
    mid <- tl + 12 / length(tl)
    diffR <- c("change", "gain", "loss")
    dr <- which(res$category %in% diffR & res$hoursDiff > 0)
    seen <- NULL
    for (i in dr[1:3]) {
        for (lv in c(0.05, 0.3)) {
            flag <- .lfdrQ(1 - md$mash$exceed[i, ]) < lv
            seen <- c(seen, flag)
            s <- .built(plotCurves(res, i, lfsrLevel = lv))$shade
            expect_identical(inside(s, mid), flag)
            expect_identical(inside(s, mid + 24), flag)
        }
    }
    ## both kinds of times were among them
    expect_gt(min(table(seen)), 20L)
    ## method "test": where the simultaneous band of the change curve, or
    ## of its derivative, excludes the cutoff, or zero; the derivative is
    ## flagged at other times than the curve
    res <- .plotFit("test")
    md <- S4Vectors::metadata(res)
    tl <- .grid(md$basis, 200L)
    mid <- tl + 12 / 200
    iA <- 3:4
    iB <- 5:6
    dr <- which(res$category %in% diffR & res$hoursDiff > 0)
    for (i in dr[1:3]) {
        V <- md$vcov[i, , ]
        Vd <- V[iB, iB] + V[iA, iA] - V[iA, iB] - V[iB, iA]
        d <- matrix(md$coef[i, iB] - md$coef[i, iA], 1)
        flags <- lapply(0:1, \(deriv) {
            bd <- .changeBand(
                md$basis,
                d,
                array(Vd, c(1, 2, 2)),
                tl,
                1 - 0.05 * md$bandSelect,
                deriv,
                type = md$band,
                df = md$df[i]
            )
            cut <- if (deriv) 0 else md$ampCutoff
            as.vector(bd$lower > cut | bd$upper < -cut)
        })
        for (deriv in 0:1) {
            s <- .built(plotCurves(res, i, deriv = deriv))$shade
            expect_identical(inside(s, mid), flags[[deriv + 1L]])
            expect_identical(inside(s, mid + 24), flags[[deriv + 1L]])
        }
        expect_false(identical(flags[[1]], flags[[2]]))
    }
})

test_that("with a basis that is not periodic the last time of the grid is shaded past the curves", {
    ## method "mash", a B-spline basis and one of two periods: the last
    ## time of the grid alone, then the first, then both
    bases <- list(
        timeBasis("bspline", df = 5),
        timeBasis("fourier", K = c(1, 1), period = c(24, 12))
    )
    for (basis in bases) {
        set.seed(2074)
        res <- compareCurves(simulateCurves(80), basis = basis)
        md <- S4Vectors::metadata(res)
        expect_false(.periodic(md$basis))
        i <- which(res$category %in% c("change", "gain", "loss"))[1]
        tl <- md$mash$lfsrTime
        step <- diff(tl[1:2])
        expect_identical(range(tl), c(0, 44))
        ex <- md$mash$exceed
        for (on in list(length(tl), 1L, c(1L, length(tl)))) {
            ex[i, ] <- 0
            ex[i, on] <- 1
            S4Vectors::metadata(res)$mash$exceed <- ex
            b <- .built(plotCurves(res, i))
            expect_equal(b$shade$xmin, tl[on])
            expect_equal(b$shade$xmax, tl[on] + step)
            expect_identical(range(b$curves$x), c(0, 44))
        }
    }
    ## method "test": the times at which the simultaneous band of the
    ## change curve excludes the cutoff, the last of the grid among them
    set.seed(2074)
    res <- compareCurves(
        simulateCurves(80),
        basis = timeBasis("bspline", df = 5),
        method = "test"
    )
    md <- S4Vectors::metadata(res)
    tl <- .grid(md$basis, 200L)
    K <- 5L
    iA <- 2L + seq_len(K)
    iB <- iA + K
    V <- md$vcov[75, , ]
    Vd <- V[iB, iB] + V[iA, iA] - V[iA, iB] - V[iB, iA]
    bd <- .changeBand(
        md$basis,
        matrix(md$coef[75, iB] - md$coef[75, iA], 1),
        array(Vd, c(1, K, K)),
        tl,
        1 - 0.05 * md$bandSelect,
        0L,
        type = md$band,
        df = md$df[75]
    )
    flag <- as.vector(bd$lower > md$ampCutoff | bd$upper < -md$ampCutoff)
    expect_true(flag[200] && !all(flag))
    s <- .built(plotCurves(res, 75))$shade
    mid <- tl + diff(tl[1:2]) / 2
    expect_gt(mid[200], 44)
    expect_identical(
        vapply(mid, \(u) any(s$xmin <= u & u < s$xmax), NA),
        flag
    )
    expect_equal(max(s$xmax), 44 + diff(tl[1:2]))
})

test_that("the derivative of a mash fit is shaded by the band, and DESeq2 bands use the normal quantile", {
    ## the derivative has no Bayesian FDR per time: the band of the fit
    res <- .plotFit("mash")
    md <- S4Vectors::metadata(res)
    expect_false(is.null(md$mash$exceed))
    ## no screen of the features before the band: its level is 0.95
    expect_null(md$bandSelect)
    tl <- .grid(md$basis, 200L)
    mid <- tl + 12 / 200
    dr <- which(res$category %in% c("change", "gain", "loss"))
    seen <- NULL
    for (i in dr[1:3]) {
        V <- md$vcov[i, , ]
        Vd <- V[5:6, 5:6] + V[3:4, 3:4] - V[3:4, 5:6] - V[5:6, 3:4]
        bd <- .changeBand(
            md$basis,
            matrix(md$coef[i, 5:6] - md$coef[i, 3:4], 1),
            array(Vd, c(1, 2, 2)),
            tl,
            0.95,
            1L,
            type = md$band,
            df = md$df[i]
        )
        flag <- as.vector(bd$lower > 0 | bd$upper < 0)
        seen <- c(seen, flag)
        s <- .built(plotCurves(res, i, deriv = 1L))$shade
        expect_identical(
            vapply(mid, \(u) any(s$xmin <= u & u < s$xmax), NA),
            flag
        )
    }
    expect_gt(min(table(seen)), 20L)
    ## DESeq2: the residual degrees of freedom of the design (#217)
    rq <- .plotFit(engine = "DESeq2")
    dfq <- S4Vectors::metadata(rq)$df
    expect_true(all(is.finite(dfq)) && length(unique(dfq)) == 1L)
    b <- .built(plotCurves(rq, 2, level = 0.9))
    cv <- curveValues(rq, b$curves$x[b$curves$group == 1], 2)
    for (g in 1:2) {
        bd <- b$bands[b$bands$group == g, ]
        expect_equal(
            bd$ymax,
            cv$curve[, g] + stats::qt(0.95, dfq[2]) * cv$curveSE[, g],
            tolerance = 1e-10
        )
        expect_equal(
            bd$ymin,
            cv$curve[, g] - stats::qt(0.95, dfq[2]) * cv$curveSE[, g],
            tolerance = 1e-10
        )
    }
})

test_that("the time axis has its breaks at parts or multiples of the period of a periodic basis", {
    expect_identical(.cycleBreaks(c(0, 24), 24), seq(0, 24, by = 6))
    expect_identical(.cycleBreaks(c(24, 72), 24), seq(24, 72, by = 12))
    expect_identical(.cycleBreaks(c(0, 72), 24), seq(0, 72, by = 12))
    expect_identical(.cycleBreaks(c(0, 96), 24), seq(0, 96, by = 24))
    expect_identical(.cycleBreaks(c(0, 168), 24), seq(0, 168, by = 48))
    ## not whole numbers, or no period: the breaks of ggplot2
    expect_null(.cycleBreaks(c(0, 12.42), 12.42))
    expect_null(.cycleBreaks(c(0, 10), 10))
    ## a whole step from a start that is not whole
    expect_null(.cycleBreaks(c(12.5, 112.5), 12.5))
    expect_null(.cycleBreaks(c(0, 44), NULL))
    breaks <- \(p) {
        ggplot2::ggplot_build(p)$layout$panel_params[[1L]]$x$get_breaks()
    }
    res <- .plotFit()
    br <- breaks(plotCurves(res, 1))
    expect_identical(br[!is.na(br)], seq(0, 48, by = 12))
    rb <- .plotFit(basis = timeBasis("bspline", df = 4))
    p <- plotCurves(rb, 1)
    expect_null(p$scales$get_scales("x"))
    expect_identical(range(.built(p)$curves$x), c(0, 44))
})

test_that("panels: one without anything to draw, a feature without a category, another layout, rows of one name", {
    ## counts without reads of A and B in feature 4 (three groups), and
    ## with reads of A in one sample only in feature 3
    set.seed(2075)
    cd <- expand.grid(
        rep = 1:3,
        time = seq(3, 23, 4),
        group = factor(c("A", "B", "C"))
    )
    ph <- outer(stats::runif(50, 0, 24), cd$time, "+")
    mu <- 2^(7 + cos(2 * pi * ph / 24))
    y <- matrix(
        stats::rnbinom(length(mu), mu = mu, size = 10),
        50,
        dimnames = list(paste0("f", 1:50), NULL)
    )
    y[4, cd$group != "C"] <- 0
    y[3, cd$group == "A"] <- 0
    y[3, which(cd$group == "A")[1]] <- 40
    se <- SummarizedExperiment::SummarizedExperiment(
        list(counts = y),
        colData = cd
    )
    res <- compareCurves(se, method = "test", filter = rowSums(y) > 0)
    expect_true(is.na(res$category[3]) && !is.na(res$category[4]))
    ## the derivative: the panel of feature 4 has nothing to draw and an
    ## axis around zero; that of feature 6 has its curves and its own axis
    p <- plotCurves(res, c("f4", "f6"), deriv = 1L)
    b <- .built(p)
    expect_identical(
        b$panels,
        paste0(
            c("f4: ", "f6: "),
            res$category[c(4, 6)],
            c(" (no curve: A, B)", "")
        )
    )
    expect_identical(b$labels, c("A", "B"))
    expect_identical(unique(as.integer(b$curves$PANEL)), 2L)
    yr <- vapply(
        ggplot2::ggplot_build(p)$layout$panel_params,
        \(pp) pp$y.range,
        numeric(2)
    )
    expect_equal(yr[, 1], c(-1.1, 1.1))
    expect_lt(max(abs(yr[, 2])), 1)
    ## a feature without a category has its name as the title
    b3 <- .built(plotCurves(res, "f3"))
    expect_identical(b3$title, "f3")
    expect_identical(b3$labels, c("A (no curve)", "B"))
    ## another layout of the panels, as the help gives it
    q <- plotCurves(res, c("f6", "f7", "f8")) +
        ggplot2::facet_wrap(~feature, ncol = 1, scales = "free_y")
    lay <- ggplot2::ggplot_build(q)$layout$layout
    expect_identical(lay$ROW, 1:3)
    expect_identical(as.character(lay$feature), .built(q)$panels)
    expect_identical(sub(":.*", "", .built(q)$panels), c("f6", "f7", "f8"))
    ## two rows of one name and category are two panels
    set.seed(2076)
    se <- simulateCurves(40)
    cat0 <- compareCurves(se, method = "test")$category
    pair <- which(cat0 == cat0[1])[1:2]
    rownames(se)[pair[2]] <- rownames(se)[pair[1]]
    rd <- compareCurves(se, method = "test")
    expect_identical(rd$category[pair[1]], rd$category[pair[2]])
    two <- .built(plotCurves(rd, pair))
    expect_identical(length(unique(two$panels)), 2L)
    expect_identical(unique(sub(":.*", "", two$panels)), rownames(rd)[1])
    for (k in 1:2) {
        expect_identical(
            two$points$y[two$points$PANEL == k],
            unname(S4Vectors::metadata(rd)$logNorm[pair[k], ])
        )
    }
    ## a group whose name is the label of the other without a curve: two
    ## entries in the legend, and the curve is that of the second group
    levels(se$group) <- c("A", "A (no curve)")
    y <- SummarizedExperiment::assay(se)
    y[5, se$group == "A"] <- 0
    SummarizedExperiment::assay(se) <- y
    rl <- compareCurves(se, method = "test", filter = rowSums(y) > 0)
    bl <- .built(plotCurves(rl, 5))
    expect_identical(bl$labels, c("A (no curve)", "A (no curve).1"))
    expect_identical(unique(bl$curves$linetype), "dashed")
    ## two colours are needed
    expect_error(
        plotCurves(res, "f6", col = "black"),
        "'col' must give two colours"
    )
})
