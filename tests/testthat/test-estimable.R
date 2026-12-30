## Whether a curve is estimable is judged on the fitted curve at the times
## of its group, not on single coefficients (#213, #216), and a group that
## leaves a part of a B-spline basis without a sample is named (#158).

.hasResult <- \(r) !is.na(r$category)

test_that("a B-spline basis on times that lie close together at one end: the curves are estimable (#213)", {
    ## times 0, 8 h, 4 weeks and 9 weeks, in days: two coefficients of the
    ## basis have a standard error above 15 in every feature, the curve at
    ## the four times one of 0.15
    set.seed(1)
    se <- simulateCurves(
        300,
        times = c(0, 1 / 3, 28, 63),
        nRep = 4,
        period = 126
    )
    basis <- timeBasis("bspline", df = 3)
    res <- expect_no_warning(compareCurves(se, basis = basis))
    md <- S4Vectors::metadata(res)
    i <- md$gcols$basis[[1]]
    se1 <- sqrt(apply(md$vcov[, i, i], 1, diag))
    expect_gt(median(se1[1, ], na.rm = TRUE), 10)
    fitted <- !md$filtered
    expect_false(anyNA(res$category[fitted]))
    expect_false(anyNA(res$ampA[fitted]))
    expect_true(all(jera:::.estimable(md)[fitted, ]))
    ## the same features have a result on another time axis
    se$logHours <- log1p(24 * se$time)
    res2 <- compareCurves(se, time = "logHours", basis = basis)
    expect_identical(.hasResult(res), .hasResult(res2))
})

test_that("the features with a result do not move with the origin of time, in the three engines (#216)", {
    set.seed(1)
    se <- simulateCurves(200, times = c(2, 6, 10, 14, 18, 24), nRep = 3)
    ## a group with few counts: standard errors near the limit
    y <- SummarizedExperiment::assay(se)
    low <- 1:60
    y[low, se$group == "B"] <- stats::rbinom(
        length(y[low, se$group == "B"]),
        y[low, se$group == "B"],
        0.02
    )
    SummarizedExperiment::assay(se) <- y
    fit <- function(shift, engine, s = se) {
        s$time <- s$time + shift
        withCallingHandlers(
            compareCurves(
                s,
                engine = engine,
                method = "test",
                filter = FALSE,
                basis = timeBasis(K = 2, period = 24)
            ),
            warning = \(w) invokeRestart("muffleWarning"),
            message = \(m) invokeRestart("muffleMessage")
        )
    }
    ## DESeq2 is suggested: without it the other engines are still tested
    engines <- c(
        "edgeR",
        if (requireNamespace("DESeq2", quietly = TRUE)) "DESeq2",
        "limma"
    )
    for (engine in engines) {
        r0 <- fit(0, engine)
        r4 <- fit(4, engine)
        expect_identical(.hasResult(r0), .hasResult(r4), info = engine)
        expect_identical(is.na(r0$ampB), is.na(r4$ampB), info = engine)
        ## not because every curve is lost
        expect_lt(sum(is.na(r0$ampB)), 180)
    }
    ## counts given to limma, as in the issue: some features have no
    ## estimable curve (values in the thousands), the same ones after the
    ## move
    expect_gt(sum(is.na(r0$ampB)), 20)
    expect_lt(sum(is.na(r0$ampB)), 180)
    expect_equal(
        jera:::.estimable(S4Vectors::metadata(r0)),
        jera:::.estimable(S4Vectors::metadata(r4))
    )
})

test_that("the standard error of the curve at the times of the group decides", {
    b <- timeBasis("fourier", K = 1)
    b$range <- c(0, 20)
    tt <- rep(seq(0, 20, 4), 2)
    g <- factor(rep(c("A", "B"), each = 6))
    coef <- matrix(0, 4, 6, dimnames = list(paste0("f", 1:4), NULL))
    vcov <- array(0, c(4, 6, 6))
    for (j in 1:4) {
        vcov[j, , ] <- diag(0.01, 6)
    }
    gcols <- list(3:4, 5:6)
    ## f2: a curve of A with a standard error of 11; f3: a variance that
    ## is not finite in B; f4: a coefficient of B that is NA
    vcov[2, 3:4, 3:4] <- diag(121, 2)
    vcov[3, 5, 5] <- Inf
    coef[4, 6] <- NA
    x <- list(coef = coef, vcov = vcov)
    est <- jera:::.estimable(x, gcols, b, tt, g)
    expect_identical(
        est,
        matrix(
            c(TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE),
            4,
            dimnames = list(paste0("f", 1:4), c("A", "B"))
        )
    )
    ## coefficients with a standard error above 10 whose curve is known:
    ## cos and sin estimated with a correlation near -1 where the group
    ## was sampled at one phase only does not arise in a fit of full rank,
    ## so here by hand at the times 0 and 12 (sin is 0 there)
    vcov[2, 3:4, 3:4] <- diag(c(0.01, 400))
    x$vcov <- vcov
    at <- rep(c(0, 12), 6)
    expect_true(jera:::.estimable(x, gcols, b, at, g)["f2", "A"])
    expect_false(jera:::.estimable(x, gcols, b, tt, g)["f2", "A"])
    ## the times of the group itself, not those of the other group: A at
    ## 0 and 12 has a curve though B was sampled at 6 and 18, where the
    ## sine of A would count, and not the other way round
    own <- c(rep(c(0, 12), 3), rep(c(6, 18), 3))
    expect_true(jera:::.estimable(x, gcols, b, own, g)["f2", "A"])
    expect_false(jera:::.estimable(x, gcols, b, rev(own), g)["f2", "A"])
    ## rows: only these features, none included
    expect_identical(
        jera:::.estimable(x, gcols, b, tt, g, rows = 2:3),
        est[2:3, ]
    )
    expect_identical(
        dim(jera:::.estimable(x, gcols, b, tt, g, rows = integer(0))),
        c(0L, 2L)
    )
    ## a B-spline basis: the ends of its range are judged too
    bs <- timeBasis("bspline", df = 3, range = c(0, 44))
    expect_identical(jera:::.judgedTimes(bs, c(0, 4, 4, 20)), c(0, 4, 20, 44))
    expect_identical(jera:::.judgedTimes(b, c(0, 4, 4, 20)), c(0, 4, 20))
})

test_that("a periodic spline: the judgement does not depend on which function the intercept replaces", {
    ## four times, the first with two samples and the others with eight,
    ## a residual standard deviation of 8. A move of all times by one or
    ## more knot intervals (6 h) gives the same model and the same fitted
    ## values; the basis part alone, which is the curve about the function
    ## that .evalBasis() drops, had standard errors from 6.8 to 10.9
    b <- timeBasis("pbspline", df = 3, period = 24)
    g <- factor(rep("A", 26))
    se <- vapply(
        c(0, 6, 12, 18),
        \(shift) {
            tt <- rep(c(0, 6, 12, 18), c(2, 8, 8, 8)) + shift
            X <- cbind(1, jera:::.evalBasis(b, tt))
            V <- 64 * solve(crossprod(X))
            x <- list(
                coef = matrix(0, 1, 4),
                vcov = array(V, c(1, 4, 4))
            )
            c(
                jera:::.estimable(x, list(2:4), b, tt, g),
                jera:::.estimable(x, list(2:4), b, tt, g, maxSE = 4.4),
                jera:::.estimable(x, list(2:4), b, tt, g, maxSE = 4.5)
            )
        },
        logical(3)
    )
    ## the largest standard error is 4.416 for every origin
    expect_identical(se[1, ], rep(TRUE, 4))
    expect_identical(se[2, ], rep(FALSE, 4))
    expect_identical(se[3, ], rep(TRUE, 4))
})

test_that("a fit in which many curves are not estimable says so: the number, the group, the basis (#213, #216)", {
    set.seed(1)
    se <- simulateCurves(200, times = c(2, 6, 10, 14, 18, 24), nRep = 3)
    w <- NULL
    r <- withCallingHandlers(
        compareCurves(
            se,
            engine = "limma",
            basis = timeBasis(K = 2, period = 24)
        ),
        warning = \(c) {
            w <<- c(w, conditionMessage(c))
            invokeRestart("muffleWarning")
        },
        message = \(m) invokeRestart("muffleMessage")
    )
    w <- grep("no estimable curve", w, value = TRUE, fixed = TRUE)
    expect_length(w, 1L)
    nA <- sum(is.na(r$ampA))
    nB <- sum(is.na(r$ampB))
    expect_match(
        w,
        sprintf(
            "of the 200 analysed features, %d \\(%.0f%%\\) in group 'A'",
            nA,
            nA / 2
        )
    )
    expect_match(w, sprintf("%d \\(%.0f%%\\) in group 'B'", nB, nB / 2))
    expect_match(w, "6 distinct values of 'time' from 2 to 24", fixed = TRUE)
    expect_match(w, "\"fourier\", K = 2, period 24", fixed = TRUE)
    expect_match(w, "not on the log2 scale", fixed = TRUE)
    ## few such features: no warning
    expect_no_warning(compareCurves(
        se,
        method = "test",
        basis = timeBasis(K = 2, period = 24)
    ))
})

test_that("counts given to limma: a message (#216)", {
    set.seed(1)
    se <- simulateCurves(60, times = seq(0, 20, 4), nRep = 3)
    fit <- \(s) {
        withCallingHandlers(
            compareCurves(s, engine = "limma", method = "test"),
            warning = \(w) invokeRestart("muffleWarning")
        )
    }
    expect_message(fit(se), "looks like counts", class = "jeraCountsToLimma")
    expect_message(fit(se), "whole numbers from [0-9]+ to [0-9]+\\)")
    ## values on the log scale, and whole numbers over a small range
    y <- SummarizedExperiment::assay(se)
    sl <- se
    SummarizedExperiment::assay(sl) <- log2(y + 1)
    expect_no_message(fit(sl), class = "jeraCountsToLimma")
    SummarizedExperiment::assay(sl) <- round(log2(y + 1))
    expect_no_message(fit(sl), class = "jeraCountsToLimma")
    expect_false(jera:::.looksLikeCounts(matrix(c(-1, 200, 3, NA), 2)))
    expect_false(jera:::.looksLikeCounts(matrix(c(0.5, 200, 3, NA), 2)))
    expect_message(
        expect_true(jera:::.looksLikeCounts(matrix(c(0, 200, 3, NA), 2))),
        class = "jeraCountsToLimma"
    )
    expect_false(jera:::.looksLikeCounts(matrix(NA_real_, 2, 2)))
})

test_that("a group that leaves a part of a B-spline basis without a sample is named (#158)", {
    set.seed(1)
    se <- simulateCurves(60, times = seq(0, 44, 4), nRep = 2)
    short <- se[, !(se$group == "B" & se$time > 20)]
    expect_error(
        compareCurves(short, basis = timeBasis("bspline", df = 4)),
        "group 'B' was sampled from time 0 to 20: the B-spline basis ranges from 0 to 44 with a knot at 22 \\(df = 4\\)"
    )
    expect_error(
        compareCurves(short, basis = timeBasis("bspline", df = 4)),
        "'range' of timeBasis()",
        fixed = TRUE
    )
    ## several knots, the start of the range, two groups
    late <- se[,
        !(se$group == "A" & se$time < 12) & !(se$group == "B" & se$time > 32)
    ]
    expect_error(
        compareCurves(late, basis = timeBasis("bspline", df = 6)),
        "group 'A' was sampled from time 12 to 44, group 'B' was sampled from time 0 to 32: the B-spline basis ranges from 0 to 44 with knots at 11, 22, 33 \\(df = 6\\)"
    )
    ## a design in which every group has samples at both ends fits, as
    ## does a group that ends inside the last segment
    expect_s4_class(
        compareCurves(
            se,
            basis = timeBasis("bspline", df = 4),
            method = "test"
        ),
        "DFrame"
    )
    inside <- se[, !(se$group == "B" & se$time > 40)]
    r <- compareCurves(
        inside,
        basis = timeBasis("bspline", df = 4),
        method = "test"
    )
    expect_false(anyNA(r$ampB[!S4Vectors::metadata(r)$filtered]))
    expect_null(jera:::.ccSplineRange(
        inside$time,
        inside$group,
        S4Vectors::metadata(r)$basis
    ))
    ## a periodic basis has no ends
    expect_null(jera:::.ccSplineRange(
        short$time,
        short$group,
        timeBasis("pbspline", df = 4)
    ))
})

test_that("a group that ends far before the range of a B-spline basis: its extrapolated curve is not estimable", {
    ## no knot inside the range (df = 3), so the design is of full rank and
    ## the curve of B from 20 to 44 h is an extrapolation of a cubic
    set.seed(1)
    se <- simulateCurves(100, times = seq(0, 44, 4), nRep = 3)
    short <- se[, !(se$group == "B" & se$time > 20)]
    w <- NULL
    r <- withCallingHandlers(
        compareCurves(
            short,
            basis = timeBasis("bspline", df = 3),
            method = "test"
        ),
        warning = \(c) {
            w <<- c(w, conditionMessage(c))
            invokeRestart("muffleWarning")
        }
    )
    fitted <- !S4Vectors::metadata(r)$filtered
    expect_gt(mean(is.na(r$ampB[fitted])), 0.5)
    expect_false(anyNA(r$ampA[fitted]))
    w <- grep("no estimable curve", w, value = TRUE, fixed = TRUE)
    expect_match(
        w,
        "in group 'B' \\(6 distinct values of 'time' from 0 to 20\\)"
    )
    expect_match(w, "\"bspline\", df = 3, range 0 to 44", fixed = TRUE)
    expect_match(
        w,
        "not sampled up to an end of the range of the basis",
        fixed = TRUE
    )
    ## and a group that starts far after the start of the range
    late <- se[, !(se$group == "B" & se$time < 24)]
    r <- suppressWarnings(compareCurves(
        late,
        basis = timeBasis("bspline", df = 3),
        method = "test"
    ))
    fitted <- !S4Vectors::metadata(r)$filtered
    expect_gt(mean(is.na(r$ampB[fitted])), 0.5)
    expect_false(anyNA(r$ampA[fitted]))
})

## Features without an estimable curve take no part in the mixtures of
## method = "mash" or in their null draws (#213).

## reprex 2 of #213: four times on log1p(hours), a B-spline basis, and 20
## features without counts in one group at one time
.noCountsAtOneTime <- function() {
    tt <- log1p(24 * c(0, 1 / 3, 28, 63))
    set.seed(1)
    se <- simulateCurves(300, times = tt, nRep = 4, period = 2 * max(tt))
    y <- SummarizedExperiment::assay(se)
    y[1:20, se$group == levels(se$group)[1] & se$time == tt[3]] <- 0L
    SummarizedExperiment::assay(se) <- y
    se
}

## the mixtures of the fit behind metadata md, on some of its rows
.jointOf <- function(md, rows, est = NULL) {
    jera:::.mashJoint(
        list(
            coef = md$coef[rows, , drop = FALSE],
            vcov = md$vcov[rows, , , drop = FALSE],
            df = md$df[rows]
        ),
        md$basis,
        md$gcols$basis,
        96L,
        1L,
        levels(md$group),
        md$ampCutoff,
        est
    )
}

test_that("features without an estimable curve are out of the mixture fit and the null draws: no bare warning, the weights of a fit without them (#213)", {
    se <- .noCountsAtOneTime()
    w <- NULL
    res <- withCallingHandlers(
        compareCurves(se, basis = timeBasis("bspline", df = 3)),
        warning = \(c) {
            w <<- c(w, conditionMessage(c))
            invokeRestart("muffleWarning")
        }
    )
    expect_false(any(grepl("NaN", w, fixed = TRUE)))
    expect_false(any(grepl("positive definite", w, fixed = TRUE)))
    md <- S4Vectors::metadata(res)
    est <- jera:::.estimable(md)
    expect_identical(unname(which(!est[, 1])), 1:20)
    expect_true(all(is.na(res$qDiff[1:20])))
    expect_true(all(is.na(md$mash$posteriorDiff[1:20, ])))
    expect_false(anyNA(res$qDiff[-(1:20)]))
    ## the mixtures of the fit are those of the same coefficients and
    ## covariances without the 20 features, up to the tolerance at which
    ## the weights are solved (1e-6, mixsqp): the two fits differ in their
    ## rows, and the weights by 1e-8 on macOS x86_64
    joint <- \(rows, est = NULL) .jointOf(md, rows, est)
    with <- joint(TRUE, est)
    without <- joint(-(1:20))
    expect_equal(
        as.vector(with$mash$pi),
        as.vector(md$mash$pi),
        tolerance = 1e-12
    )
    expect_equal(with$mash$pi, without$mash$pi, tolerance = 1e-6)
    expect_equal(with$mash$piDecide, without$mash$piDecide, tolerance = 1e-6)
    expect_equal(with$null, without$null, tolerance = 1e-6)
    expect_equal(with$prob[-(1:20), ], without$prob, tolerance = 1e-6)
    expect_true(all(is.na(with$prob[1:20, ])))
    ## left in, as before, they move the weights. (Whether their
    ## covariances also have no Cholesky factor, which gave the bare
    ## warning, depends on the rounding of the platform: the warning for
    ## such a matrix has its own test below.)
    inn <- suppressWarnings(joint(TRUE))
    expect_gt(max(abs(inn$mash$pi - without$mash$pi)), 1e-3)
})

test_that("a third group without an estimable curve: the pair keeps its statements, and the feature is out of the joint weights", {
    set.seed(3)
    ## three times and one harmonic: the curve follows every time
    tm <- c(0, 8, 16)
    s <- simulateCurves(300, times = tm, nRep = 4)
    s2 <- simulateCurves(300, times = tm, nRep = 4)
    s2 <- s2[, s2$group == "B"]
    y3 <- SummarizedExperiment::assay(s2)
    ## no counts of 15 features in the third group at one of its times
    y3[1:15, s2$time == 8] <- 0L
    se <- SummarizedExperiment::SummarizedExperiment(
        list(counts = cbind(SummarizedExperiment::assay(s), y3)),
        colData = S4Vectors::DataFrame(
            time = c(s$time, s2$time),
            group = factor(c(as.character(s$group), rep("C", ncol(s2))))
        )
    )
    colnames(se) <- paste0("s", seq_len(ncol(se)))
    w <- NULL
    res <- withCallingHandlers(
        compareCurves(se, basis = timeBasis(K = 1), filter = FALSE),
        warning = \(c) {
            w <<- c(w, conditionMessage(c))
            invokeRestart("muffleWarning")
        }
    )
    expect_false(any(grepl("NaN|positive definite", w)))
    md <- S4Vectors::metadata(res)
    est <- jera:::.estimable(md)
    noC <- which(est[, 1] & est[, 2] & !est[, 3])
    expect_gte(length(noC), 5L)
    expect_true(all(noC %in% 1:15))
    expect_false(anyNA(res$qDiff[noC]))
    expect_false(anyNA(res$category[noC]))
    expect_true(all(is.na(res$qDiffAny[noC])))
    expect_true(all(is.na(res$pattern[noC])))
    expect_false(anyNA(res$qDiffAny[rowSums(!est) == 0]))
    ## the joint weights are those of the fit without these features
    with <- .jointOf(md, TRUE, est)
    without <- .jointOf(md, -noC, est[-noC, ])
    expect_equal(
        as.vector(with$mash$pi),
        as.vector(md$mash$pi),
        tolerance = 1e-12
    )
    expect_equal(with$mash$pi, without$mash$pi, tolerance = 1e-6)
    expect_identical(dim(with$mash$patterns), dim(md$mash$patterns))
    ## and so are the mixture of a difference between any two groups and
    ## its null draws
    expect_named(with$any, c("lfdr", "null"))
    expect_equal(with$any$null, without$any$null, tolerance = 1e-6)
    expect_equal(with$any$lfdr[-noC], without$any$lfdr, tolerance = 1e-6)
    ## whether the pair differs is decided on the pair: these features have
    ## its curves and take part
    expect_gt(
        max(abs(
            unlist(with$mash$piDecide) - unlist(without$mash$piDecide)
        )),
        1e-6
    )
    inn <- suppressWarnings(.jointOf(md, TRUE))
    expect_false(isTRUE(all.equal(
        as.vector(inn$mash$pi),
        as.vector(without$mash$pi),
        tolerance = 1e-4
    )))
    ## nor does such a feature set an end of the grid of scales, which
    ## covers all features: its variance in the third group keeps it from
    ## both ends. With the largest curve of all in group B the joint
    ## mixture is still the one without it
    big <- md
    big$coef[noC[1], md$gcols$basis[[2]]] <- 30
    with <- .jointOf(big, TRUE, est)
    without <- .jointOf(big, -noC, est[-noC, ])
    expect_equal(with$mash$pi, without$mash$pi, tolerance = 1e-6)
    expect_equal(with$any$null, without$any$null, tolerance = 1e-6)
    expect_equal(with$any$lfdr[-noC], without$any$lfdr, tolerance = 1e-6)
})

test_that("no feature with an estimable curve in a group: results of NA, not an error", {
    tm <- c(0, 8, 16)
    set.seed(3)
    s <- simulateCurves(120, times = tm, nRep = 4)
    odd <- seq(1, 120, by = 2)
    ## every feature without counts at one time of the group
    blank <- function(y, time) {
        y[odd, time == 8] <- 0L
        y[-odd, time == 0] <- 0L
        y
    }
    y <- SummarizedExperiment::assay(s)
    y[, s$group == "B"] <- blank(y[, s$group == "B"], s$time[s$group == "B"])
    two <- s
    SummarizedExperiment::assay(two) <- y
    res <- suppressWarnings(
        compareCurves(two, basis = timeBasis(K = 1), filter = FALSE)
    )
    expect_false(any(jera:::.estimable(S4Vectors::metadata(res))[, 2]))
    expect_true(all(is.na(res$qDiff)))
    expect_true(all(is.na(res$category)))
    expect_true(all(is.na(res$l2Shrunk)))
    expect_true(all(is.na(res$ampB)))
    ## three groups, the third without: the pair keeps its statements
    s2 <- simulateCurves(120, times = tm, nRep = 4)
    s2 <- s2[, s2$group == "B"]
    three <- SummarizedExperiment::SummarizedExperiment(
        list(
            counts = cbind(
                SummarizedExperiment::assay(s),
                blank(SummarizedExperiment::assay(s2), s2$time)
            )
        ),
        colData = S4Vectors::DataFrame(
            time = c(s$time, s2$time),
            group = factor(c(as.character(s$group), rep("C", ncol(s2))))
        )
    )
    colnames(three) <- paste0("s", seq_len(ncol(three)))
    res <- suppressWarnings(
        compareCurves(three, basis = timeBasis(K = 1), filter = FALSE)
    )
    est <- jera:::.estimable(S4Vectors::metadata(res))
    expect_false(any(est[, 3]))
    pair <- est[, 1] & est[, 2]
    expect_gt(sum(pair), 30)
    expect_false(anyNA(res$qDiff[pair]))
    expect_false(anyNA(res$category[pair]))
    expect_true(all(is.na(res$qDiffAny)))
    expect_true(all(is.na(res$pattern)))
    ## a response through the third group has no estimable contrast
    cr <- compareResponses(res, c("A", "B", "A", "C"), method = "mash")
    expect_true(all(is.na(cr$lfdr)))
    expect_false(any(cr$differs))
})

test_that(".batchChol(): the factors of chol(), and NaN without a warning where a matrix is not positive definite", {
    set.seed(2)
    V <- array(0, c(3, 3, 4))
    for (j in 1:4) {
        V[,, j] <- crossprod(matrix(stats::rnorm(12), 4))
    }
    ## the third matrix has a negative eigenvalue
    V[,, 3] <- V[,, 3] - diag(2 * max(eigen(V[,, 3])$values), 3)
    L <- expect_no_warning(jera:::.batchChol(V))
    for (j in c(1, 2, 4)) {
        expect_equal(L[j, , ], t(chol(V[,, j])))
    }
    expect_true(anyNA(L[3, , ]))
    ## a singular matrix (a pivot of exactly 0) has no factor either, as
    ## the likelihood has none for it
    expect_true(anyNA(jera:::.batchChol(array(1, c(2, 2, 1)))))
    ## .nullDraws() says how many features have no draws
    m <- list(
        idx = 1:4,
        pi = c(0.5, 0.5),
        U = array(c(0, 0, 0, 0, 0, 0, 0, 0, 0, diag(3)), c(3, 3, 2))
    )
    expect_warning(
        nd <- jera:::.nullDraws(m, V, rep(Inf, 4), 1L, paste0("f", 1:4)),
        "the covariance of the change of 1 feature is not positive definite in floating point"
    )
    expect_length(nd$lfdr, 4L * 25L)
    expect_identical(sum(is.na(nd$lfdr)), 25L)
    expect_no_warning(jera:::.nullDraws(
        list(idx = c(1L, 2L, 4L), pi = m$pi, U = m$U),
        V,
        rep(Inf, 4),
        1L,
        paste0("f", 1:4)
    ))
    ## also when only the null has weight, where the likelihood of a
    ## feature without a factor would read as an lfdr of 1
    m$pi <- c(1, 0)
    nd <- suppressWarnings(
        jera:::.nullDraws(m, V, rep(Inf, 4), 1L, paste0("f", 1:4))
    )
    expect_identical(sum(is.na(nd$lfdr)), 25L)
    expect_identical(which(is.na(matrix(nd$lfdr, 4)[, 1])), 3L)
    ## one feature alone
    one <- list(idx = 1L, pi = c(0.5, 0.5), U = m$U)
    nd <- jera:::.nullDraws(one, V, rep(Inf, 4), 1L, paste0("f", 1:4))
    expect_length(nd$lfdr, 25L)
    expect_false(anyNA(nd$lfdr))
})

test_that("compareResponses(): the mixture of a contrast is that of the features with every curve of it (#213)", {
    set.seed(3)
    tm <- seq(0, 20, by = 4)
    s <- simulateCurves(150, times = tm, nRep = 4)
    sC <- simulateCurves(150, times = tm, nRep = 4)
    sC <- sC[, sC$group == "B"]
    y <- cbind(
        SummarizedExperiment::assay(s),
        SummarizedExperiment::assay(sC)
    )
    colnames(y) <- paste0("s", seq_len(ncol(y)))
    g <- c(as.character(s$group), rep("C", ncol(sC)))
    y[4:6, g == "B"] <- 0L
    y[7:9, g == "C"] <- 0L
    se <- SummarizedExperiment::SummarizedExperiment(
        list(counts = y),
        colData = S4Vectors::DataFrame(time = c(s$time, sC$time), group = g)
    )
    res <- compareCurves(se, method = "test")
    ## the same fit without the six features
    sub <- res[-(4:9), ]
    md <- S4Vectors::metadata(res)
    md$coef <- md$coef[-(4:9), , drop = FALSE]
    md$vcov <- md$vcov[-(4:9), , , drop = FALSE]
    md$df <- md$df[-(4:9)]
    md$filtered <- md$filtered[-(4:9)]
    S4Vectors::metadata(sub) <- md
    contrast <- c("A", "B", "A", "C")
    cr <- expect_no_warning(
        compareResponses(res, contrast, method = "mash")
    )
    crSub <- compareResponses(sub, contrast, method = "mash")
    expect_equal(
        S4Vectors::metadata(cr)$pi,
        S4Vectors::metadata(crSub)$pi,
        tolerance = 1e-6
    )
    expect_equal(cr$lfdr[-(4:9)], crSub$lfdr, tolerance = 1e-6)
    expect_true(all(is.na(cr$lfdr[4:9])))
    expect_true(all(is.na(cr$l2Interaction[4:9])))
    expect_false(any(cr$differs[4:9]))
})
