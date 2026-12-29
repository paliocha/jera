## Conditions (#102). An error or warning about the user's input has no
## call when an internal helper raises it, so that the message does not
## name a function the user never called, and keeps the call of the
## exported function when that function raises it. The messages keep
## their words.

## the error or warning that an expression raises
.cnd <- function(expr) tryCatch(expr, error = identity, warning = identity)

## the message of an error raised by a helper: it has no call
.helperMessage <- function(expr) {
    cnd <- .cnd(expr)
    expect_s3_class(cnd, "error")
    expect_null(conditionCall(cnd))
    conditionMessage(cnd)
}

## DESeq2 is suggested: without it the other engines are still tested
.engines <- function() {
    c(
        "limma",
        "edgeR",
        if (requireNamespace("DESeq2", quietly = TRUE)) "DESeq2"
    )
}

test_that("every stop() and warning(): call. = FALSE in an internal helper, the call kept in an exported function (#102)", {
    ns <- asNamespace("jera")
    exported <- getNamespaceExports(ns)
    ## for each stop() or warning() in an expression, whether it has
    ## call. = FALSE
    noCall <- function(x) {
        if (!is.call(x)) {
            return(logical(0))
        }
        own <- if (
            deparse(x[[1L]])[1L] %in%
                c("stop", "warning", "base::stop", "base::warning")
        ) {
            isFALSE(x[["call."]])
        }
        for (el in as.list(x)) {
            if (!missing(el)) own <- c(own, noCall(el))
        }
        own
    }
    fns <- Filter(is.function, mget(ls(ns, all.names = TRUE), envir = ns))
    ## the body and the default values of the arguments
    nc <- lapply(fns, \(f) {
        unlist(lapply(c(as.list(formals(f)), body(f)), noCall))
    })
    ## the walk finds them: 61 stop() and 17 warning() when this was written
    expect_gte(sum(lengths(nc)), 70L)
    isExported <- names(nc) %in% exported
    expect_gte(sum(lengths(nc[isExported])), 25L)
    expect_identical(
        names(nc)[!isExported & !vapply(nc, all, NA)],
        character(0)
    )
    expect_identical(
        names(nc)[isExported & vapply(nc, any, NA)],
        character(0)
    )
})

test_that("the input checks of compareCurves() have no call and keep their words, with each engine (#102)", {
    set.seed(102)
    se <- simulateCurves(30, nRep = 3, individualSD = 0.1)
    lg <- se
    SummarizedExperiment::assay(lg) <- log2(SummarizedExperiment::assay(lg) + 1)
    for (e in .engines()) {
        s <- if (e == "limma") lg else se
        cc <- \(se, ...) compareCurves(se, engine = e, method = "test", ...)
        msg <- \(expr) .helperMessage(expr)
        expect_identical(msg(cc(1)), "'se' must be a SummarizedExperiment")
        expect_identical(
            msg(cc(s, contrast = c("A", "A"))),
            "'contrast' must name two different levels of 'group'"
        )
        chr <- s
        chr$time <- as.character(chr$time)
        expect_identical(
            msg(cc(chr)),
            "colData column 'time' must be numeric without NAs"
        )
        one <- s
        one$group <- "A"
        expect_identical(
            msg(cc(one)),
            "colData column 'group' must have two or more levels"
        )
        expect_identical(
            msg(cc(s, batch = "nope")),
            "colData column 'nope' must exist without NAs"
        )
        bad <- s
        SummarizedExperiment::assay(bad)[1, 1] <- if (e == "limma") Inf else -1L
        expect_identical(
            msg(cc(bad)),
            if (e == "limma") {
                "the assay must contain finite log-scale values or NA"
            } else {
                "the assay must contain non-negative integer counts"
            }
        )
        expect_identical(
            msg(cc(s, individual = "nope")),
            "colData column 'nope' must exist without NAs"
        )
        s$both <- rep_len(c("i1", "i2", "i3"), ncol(s))
        expect_identical(
            msg(cc(s, individual = "both")),
            "individuals must be nested in the groups"
        )
        expect_identical(
            msg(cc(s, individual = "individual", batch = "individual")),
            "'batch' must not be the same factor as 'individual'"
        )
        s$two <- ifelse(s$group == "A", "A1", "B1")
        expect_identical(
            msg(cc(s, individual = "two")),
            "random individual curves need at least three individuals"
        )
        ## one individual with its own curve in each group
        half <- s[,
            !(s$individual %in% c("A1", "A2", "B1", "B2") & s$time %% 24 >= 12)
        ]
        expect_match(
            msg(suppressWarnings(cc(half, individual = "individual"))),
            "random individual curves need two individuals with their own curve (sampled over the whole course at 3 or more distinct times) in a group",
            fixed = TRUE
        )
        expect_identical(
            msg(cc(s, basis = timeBasis("bspline", df = 5), trend = TRUE)),
            "trend = TRUE is redundant with a B-spline basis, whose curves already contain linear drifts"
        )
        expect_identical(
            msg(cc(s, filter = "yes")),
            "'filter' must be TRUE, FALSE or a logical vector with one value per feature"
        )
        zero <- s
        SummarizedExperiment::assay(zero)[1, ] <- if (e == "limma") NA else 0L
        expect_identical(
            msg(cc(zero, filter = FALSE)),
            "remove features with zero counts (limma: no values) in all samples"
        )
        expect_match(
            msg(cc(s, individual = "individual", ruv = 1)),
            "'ruv' cannot be used with repeated individuals",
            fixed = TRUE
        )
    }
    ## no value at all (limma)
    SummarizedExperiment::assay(lg)[] <- NA_real_
    expect_identical(
        .helperMessage(compareCurves(lg, engine = "limma")),
        "no feature passes the filter: too few counts"
    )
})

test_that("the input checks of the other helpers have no call, those of the exported functions keep theirs (#102)", {
    set.seed(102)
    se <- simulateCurves(30, nRep = 3, individualSD = 0.1)
    r <- compareCurves(se, method = "test")
    msg <- \(expr) .helperMessage(expr)
    expect_identical(
        msg(curveValues(r, 0, features = "nope")),
        "'features' must identify rows of 'res'"
    )
    expect_identical(
        msg(functionalPCA(r, curves = "mash")),
        "curves = \"mash\" needs method = \"mash\""
    )
    expect_identical(
        msg(permuteIndividuals(se, "nope")),
        "colData column 'nope' must exist without NAs"
    )
    one <- se
    one$group <- "A"
    expect_identical(
        msg(permuteIndividuals(one, "individual")),
        "colData column 'group' must have two or more levels"
    )
    se$both <- rep_len(c("i1", "i2", "i3"), ncol(se))
    expect_identical(
        msg(leaveOneOut(se, "both")),
        "individuals must be nested in the groups"
    )
    expect_identical(
        msg(simulateCurves(10, waveform = \(x) 1)),
        "'waveform' must return one number for each phase angle"
    )
    expect_identical(
        msg(simulateCurves(10, waveform = \(x) 0 * x)),
        "'waveform' must be a non-constant function of the phase angle"
    )
    ## four groups: the contrasts of compareResponses()
    se4 <- simulateCurves(30)
    se4$group <- factor(paste0(se4$group, rep_len(1:2, ncol(se4))))
    r4 <- suppressWarnings(compareCurves(se4, method = "test"))
    expect_identical(
        msg(compareResponses(r4, c("A1", "B1", "A1", "X"))),
        "group levels not in the fit: X"
    )
    expect_identical(
        msg(compareResponses(r4, c("A1", "A1", "A2", "B2"), res2 = r4)),
        "with res2, A and B (and C and D) must differ"
    )
    ## raised by the exported function: its call is kept
    kept <- function(expr, f, message, class = "error") {
        cnd <- .cnd(expr)
        expect_s3_class(cnd, class)
        expect_match(conditionMessage(cnd), message, fixed = TRUE)
        expect_identical(conditionCall(cnd)[[1L]], as.name(f))
    }
    kept(timeBasis("bspline", df = 2), "timeBasis", "'df' must be at least 3")
    kept(
        curveValues(r, 0, ref = "Z"),
        "curveValues",
        "'ref' must be one level of the groups: A, B"
    )
    kept(
        plotCurves(r),
        "plotCurves",
        "'features' must identify at least one row of 'res'"
    )
    kept(
        simulateCurves(20, prop = c(arrhythmic = 0.5, same = 0.5)),
        "simulateCurves",
        "the category `same` is now `unchanged`: rename it in `prop`"
    )
    kept(
        leaveOneOut(
            simulateCurves(30, nRep = 2, individualSD = 0.1),
            "individual"
        ),
        "leaveOneOut",
        "leaving out an individual would leave fewer than 2 in a group"
    )
    kept(
        compareResponses(r4, c("A1", "B1")),
        "compareResponses",
        "contrast must be four group levels c(A, B, C, D)"
    )
    kept(
        switchIndividuals(r),
        "switchIndividuals",
        "needs a fit of compareCurves(individual = ) with random individual curves"
    )
    ## a warning of an exported function keeps its call too
    lg <- se
    SummarizedExperiment::assay(lg) <- log2(SummarizedExperiment::assay(lg) + 1)
    small <- compareCurves(
        lg,
        individual = "individual",
        engine = "limma",
        method = "test",
        ruv = FALSE,
        groupVariance = FALSE
    )
    kept(
        switchIndividuals(small, B = 1L, minIndividuals = 6L),
        "switchIndividuals",
        "'minIndividuals' is below the default of 8",
        class = "warning"
    )
})

test_that("the error of a failed refit reaches the user, with each engine (#102)", {
    set.seed(1)
    ## only A2 and A3 have their own curve: a refit that parts them, or
    ## leaves one of them out, cannot be fitted with random curves
    se <- simulateCurves(60, nRep = 3, individualSD = 0.3)
    se <- se[,
        !(se$individual %in% c("A1", "B1", "B2", "B3") & se$time %% 24 >= 12)
    ]
    lg <- se
    SummarizedExperiment::assay(lg) <- log2(SummarizedExperiment::assay(lg) + 1)
    why <- "random individual curves need two individuals with their own curve"
    for (e in .engines()) {
        s <- if (e == "limma") lg else se
        w <- NULL
        r <- withCallingHandlers(
            leaveOneOut(
                s,
                "individual",
                method = "test",
                ruv = FALSE,
                random = TRUE,
                engine = e
            ),
            warning = \(cnd) {
                w <<- c(w, conditionMessage(cnd))
                invokeRestart("muffleWarning")
            }
        )
        ## the warning names the refits and gives the error of the refit
        w <- grepv("refits failed", w, fixed = TRUE)
        expect_length(w, 1L)
        expect_match(
            w,
            "2 of 6 refits failed and are left out (A2, A3): ",
            fixed = TRUE
        )
        expect_match(w, why, fixed = TRUE)
        expect_identical(S4Vectors::metadata(r)$failed, c("A2", "A3"))
    }
    ## the real design fails: its error, as the user's own call gives it
    ## (A3 alone has its own curve in A)
    e1 <- .cnd(suppressWarnings(permuteIndividuals(
        se[, !(se$individual == "A2" & se$time %% 24 >= 12)],
        "individual",
        method = "test",
        ruv = FALSE,
        random = TRUE,
        nmax = 3L
    )))
    expect_s3_class(e1, "error")
    expect_match(conditionMessage(e1), why, fixed = TRUE)
    expect_null(conditionCall(e1))
})

test_that("only the refit is caught: an error of the steps around it is not a failed refit (#102)", {
    set.seed(1)
    se <- simulateCurves(30, nRep = 3, individualSD = 0.1)
    real <- compareCurves
    calls <- new.env()
    calls$n <- 0L
    ## the second refit stops
    local_mocked_bindings(
        compareCurves = function(...) {
            calls$n <- calls$n + 1L
            if (calls$n == 2L) {
                stop("this refit cannot be fitted")
            }
            real(...)
        },
        .package = "jera"
    )
    w <- .cnd(permuteIndividuals(se, "individual", method = "test", nmax = 3L))
    expect_s3_class(w, "warning")
    expect_match(
        conditionMessage(w),
        "^1 of 2 refits failed and are left out \\(.*\\): this refit cannot be fitted$"
    )
    ## the second refit returns a table that cannot be read: an error of
    ## jera's own step after the refit, which is not left out with a warning
    calls$n <- 0L
    local_mocked_bindings(
        compareCurves = function(...) {
            calls$n <- calls$n + 1L
            res <- real(...)
            if (calls$n == 2L) {
                res <- list(category = 1:3, qDiff = 1:2)
            }
            res
        },
        .package = "jera"
    )
    ## (it reaches the user through BiocParallel, with its own words)
    for (f in list(
        \() permuteIndividuals(se, "individual", method = "test", nmax = 3L),
        \() leaveOneOut(se, "individual", method = "test")
    )) {
        calls$n <- 0L
        e <- .cnd(f())
        expect_s3_class(e, "error")
        expect_no_match(conditionMessage(e), "refits failed")
        expect_match(
            conditionMessage(e),
            "different row counts implied by arguments",
            fixed = TRUE
        )
    }
})

test_that("sample columns that are equal are found, whole columns only (#118)", {
    set.seed(118)
    y <- matrix(
        stats::rpois(60 * 8, 20),
        60,
        dimnames = list(NULL, paste0("s", 1:8))
    )
    expect_identical(.identicalColumns(y), list())
    expect_null(.ccCopies(y))
    ## a column with the sum of another and two other values is no copy
    y2 <- y
    y2[, 2] <- y[, 1]
    y2[1:2, 2] <- y2[1:2, 2] + c(1L, -1L)
    expect_identical(sum(y2[, 1]), sum(y2[, 2]))
    expect_identical(.identicalColumns(y2), list())
    ## two sets of copies, by the numbers of their columns
    y3 <- y
    y3[, c(5, 7)] <- y[, 2]
    y3[, 8] <- y[, 1]
    expect_identical(.identicalColumns(y3), list(c(1L, 8L), c(2L, 5L, 7L)))
    ## log-scale values with missing values (limma): equal where the same
    ## values are missing, not where one has a 0 for the NA of the other
    z <- log2(y + 0.5)
    z[3, 1] <- NA
    z[, 4] <- z[, 1]
    expect_identical(.identicalColumns(z), list(c(1L, 4L)))
    z[3, 1] <- 0
    expect_identical(sum(z[, 1], na.rm = TRUE), sum(z[, 4], na.rm = TRUE))
    expect_identical(.identicalColumns(z), list())
    ## every column the same; one column
    expect_identical(.identicalColumns(matrix(1, 5, 4)), list(1:4))
    expect_identical(.identicalColumns(matrix(1, 5, 1)), list())
    ## few features and many ties (as two features of 280,000 samples
    ## have): the sets of a search that compares every pair of columns
    pairs <- function(y) {
        k <- ncol(y)
        set <- integer(k)
        for (i in seq_len(k)) {
            if (set[i]) {
                next
            }
            eq <- vapply(
                seq_len(k),
                \(j) {
                    identical(is.na(y[, i]), is.na(y[, j])) &&
                        all(y[, i] == y[, j], na.rm = TRUE)
                },
                NA
            )
            set[eq] <- i
        }
        s <- unname(split(seq_len(k), set))
        s[lengths(s) > 1L]
    }
    some <- 0L
    for (i in 1:60) {
        y <- matrix(sample(c(0:2, NA), sample(1:4, 1) * 30, TRUE), ncol = 30)
        sets <- .identicalColumns(y)
        expect_identical(sets, pairs(y))
        some <- some + (length(sets) > 0L)
    }
    expect_gt(some, 20L)
    ## linear in the samples: 100,000 samples of two features in well
    ## under the 10 s that comparing the columns in pairs took for 30,000
    y <- matrix(as.numeric(sample(0:300, 2e5, TRUE)), 2)
    t0 <- proc.time()[["elapsed"]]
    sets <- .identicalColumns(y)
    expect_lt(proc.time()[["elapsed"]] - t0, 5)
    expect_gt(length(sets), 1000L)
    expect_true(all(vapply(
        sets[1:50],
        \(i) {
            all(y[, i] == y[, i[1]])
        },
        NA
    )))
})

test_that("compareCurves() warns of identical sample columns and names them (#118)", {
    set.seed(118)
    se <- simulateCurves(60)
    colnames(se) <- paste0("s", seq_len(ncol(se)))
    muffled <- function(expr) {
        withCallingHandlers(expr, jeraIdenticalSamples = \(w) {
            invokeRestart("muffleWarning")
        })
    }
    caught <- function(expr) {
        tryCatch(expr, jeraIdenticalSamples = identity)
    }
    tail <- paste(
        "a copy of a sample is not a replicate. It adds no information,",
        "and the tests take every sample as measured on its own"
    )
    for (e in .engines()) {
        s <- se
        if (e == "limma") {
            SummarizedExperiment::assay(s) <-
                log2(SummarizedExperiment::assay(s) + 1)
        }
        cc <- \(x) compareCurves(x, engine = e, method = "test")
        ## the data as simulated: no such warning
        expect_no_warning(res <- cc(s), class = "jeraIdenticalSamples")
        cp <- s
        y <- SummarizedExperiment::assay(cp)
        y[, 5] <- y[, 2]
        SummarizedExperiment::assay(cp) <- y
        w <- caught(cc(cp))
        expect_s3_class(
            w,
            c("jeraIdenticalSamples", "warning", "condition"),
            exact = TRUE
        )
        expect_identical(
            conditionMessage(w),
            paste0("identical sample columns in the assay (s2 = s5): ", tail)
        )
        expect_null(conditionCall(w))
        ## a warning, not an error: the fit of the data as given
        ## (the copy can stand out as a library: a warning of its own)
        r <- suppressWarnings(muffled(cc(cp)), classes = "simpleWarning")
        expect_identical(dim(r), dim(res))
        expect_false(identical(r$pDiff, res$pDiff))
        ## ... of all its samples: the result is that of the same assay
        ## when no warning is made
        testthat::with_mocked_bindings(
            r0 <- suppressWarnings(cc(cp), classes = "simpleWarning"),
            .ccCopies = function(y) NULL
        )
        expect_identical(r, r0)
        expect_false(any(S4Vectors::metadata(r)$filtered))
        ## whole columns are compared, the features that the filter drops
        ## included: a copy of the kept features alone is not reported,
        ## and a copy of all features is, whatever the filter keeps
        keep <- rep(c(TRUE, FALSE), c(50, 10))
        y <- SummarizedExperiment::assay(s)
        y[keep, 5] <- y[keep, 2]
        expect_false(identical(y[, 5], y[, 2]))
        SummarizedExperiment::assay(cp) <- y
        ck <- \(x) compareCurves(x, engine = e, method = "test", filter = keep)
        ## (the half copy can stand out as a library: a warning of its own)
        expect_no_warning(
            rk <- suppressWarnings(ck(cp), classes = "simpleWarning"),
            class = "jeraIdenticalSamples"
        )
        expect_identical(unname(S4Vectors::metadata(rk)$filtered), !keep)
        y[, 5] <- y[, 2]
        SummarizedExperiment::assay(cp) <- y
        expect_identical(
            conditionMessage(caught(ck(cp))),
            paste0("identical sample columns in the assay (s2 = s5): ", tail)
        )
    }
    ## without column names the columns are numbered; three of a kind
    cp <- se
    y <- SummarizedExperiment::assay(cp)
    y[, c(3, 9)] <- y[, 1]
    colnames(y) <- NULL
    colnames(cp) <- NULL
    SummarizedExperiment::assay(cp, withDimnames = FALSE) <- y
    expect_identical(
        conditionMessage(caught(compareCurves(cp, method = "test"))),
        paste0(
            "identical sample columns in the assay (column 1 = column 3 = ",
            "column 9): ",
            tail
        )
    )
    ## a set of more than four columns: three are named
    y <- matrix(
        stats::rpois(40 * 8, 30),
        40,
        dimnames = list(NULL, letters[1:8])
    )
    y[, c(2, 4:7)] <- y[, 1]
    expect_identical(
        conditionMessage(.ccCopies(y)),
        paste0(
            "identical sample columns in the assay (a = b = d = 3 more ",
            "columns): ",
            tail
        )
    )
    ## exactly four columns are all named; five sets are all named, a
    ## sixth is "1 more set"
    y <- matrix(
        stats::rpois(40 * 12, 30),
        40,
        dimnames = list(NULL, letters[1:12])
    )
    y4 <- y
    y4[, c(2, 4, 7)] <- y[, 1]
    expect_identical(
        conditionMessage(.ccCopies(y4)),
        paste0("identical sample columns in the assay (a = b = d = g): ", tail)
    )
    y5 <- y
    y5[, 6:10] <- y[, 1:5]
    expect_identical(
        conditionMessage(.ccCopies(y5)),
        paste0(
            "identical sample columns in the assay (a = f; b = g; c = h; ",
            "d = i; e = j): ",
            tail
        )
    )
    y5[, 12] <- y5[, 11]
    expect_identical(
        conditionMessage(.ccCopies(y5)),
        paste0(
            "identical sample columns in the assay (a = f; b = g; c = h; ",
            "d = i; e = j; and 1 more set): ",
            tail
        )
    )
    ## a sample without a name of its own has its column number
    y <- matrix(
        stats::rpois(40 * 5, 30),
        40,
        dimnames = list(NULL, c("A", "A", "", NA, "B"))
    )
    y[, 3] <- y[, 1]
    y[, 5] <- y[, 4]
    expect_identical(
        conditionMessage(.ccCopies(y)),
        paste0(
            "identical sample columns in the assay (A (column 1) = column ",
            "3; column 4 = B): ",
            tail
        )
    )
    ## many features (the columns are sorted by all of them): equal sums
    ## in every column, one copy
    y <- matrix(
        as.numeric(stats::rpois(3000 * 6, 30)),
        3000,
        dimnames = list(NULL, letters[1:6])
    )
    y[1, ] <- y[1, ] - colSums(y) + 1e5
    expect_identical(.identicalColumns(y), list())
    y[, 4] <- y[, 2]
    expect_identical(.identicalColumns(y), list(c(2L, 4L)))
    ## NA and NaN in one place are the same missing value, also with a
    ## third column of the same sum that sorts by its later values
    z <- matrix(
        c(1, NA, 3, 1, NaN, 3, 2, 2, 0),
        3,
        dimnames = list(NULL, c("a", "b", "c"))
    )
    expect_identical(.identicalColumns(z), list(1:2))
    z <- cbind(c(1, NA, 5, 7), c(1, NaN, 5, 7), c(1, NA, 6, 6))
    expect_identical(.identicalColumns(z), list(1:2))
    expect_identical(.identicalColumns(z[, c(1, 3, 2)]), list(c(1L, 3L)))
    ## a name that is the number of another column
    y <- matrix(
        stats::rpois(40 * 4, 30),
        40,
        dimnames = list(NULL, c("", "column 1", "C", "D"))
    )
    y[, 2] <- y[, 1]
    expect_identical(
        conditionMessage(.ccCopies(y)),
        paste0(
            "identical sample columns in the assay (column 1 = column 1 ",
            "(column 2)): ",
            tail
        )
    )
    ## the warning comes after the checks of the input, the filter and
    ## 'ruv': a call that stops on one of them stops without it, with an
    ## assay whose copy is reported when the call is right
    cp <- se
    y <- SummarizedExperiment::assay(cp)
    y[, 5] <- y[, 2]
    SummarizedExperiment::assay(cp) <- y
    expect_s3_class(
        caught(compareCurves(cp, method = "test")),
        "jeraIdenticalSamples"
    )
    first <- function(expr) {
        withCallingHandlers(expr, jeraIdenticalSamples = \(w) {
            stop("the warning came first")
        })
    }
    expect_error(
        first(compareCurves(cp, method = "test", filter = c(TRUE, FALSE))),
        "filter"
    )
    set.seed(118)
    cp <- simulateCurves(60, nRep = 3, individualSD = 0.1)
    y <- SummarizedExperiment::assay(cp)
    y[, 5] <- y[, 2]
    SummarizedExperiment::assay(cp) <- y
    expect_s3_class(
        caught(compareCurves(cp, method = "test", individual = "individual")),
        "jeraIdenticalSamples"
    )
    expect_error(
        first(compareCurves(
            cp,
            method = "test",
            individual = "individual",
            ruv = 1
        )),
        "'ruv' cannot be used with repeated individuals",
        fixed = TRUE
    )
    ## more than five sets: five are named and the others counted
    y <- matrix(
        stats::rpois(40 * 14, 30),
        40,
        dimnames = list(NULL, letters[1:14])
    )
    y[, 8:14] <- y[, 1:7]
    expect_identical(
        conditionMessage(.ccCopies(y)),
        paste0(
            "identical sample columns in the assay (a = h; b = i; c = j; ",
            "d = k; e = l; and 2 more sets): ",
            tail
        )
    )
})

test_that("identical columns that chance gives are not reported (#118)", {
    ## the number of pairs of samples expected to agree in every feature,
    ## from the definition (two different samples)
    pairs <- function(y) {
        n <- ncol(y)
        choose(n, 2) *
            prod(
                apply(y, 1L, \(r) {
                    sum(
                        table(r, useNA = "ifany") *
                            (table(r, useNA = "ifany") - 1)
                    )
                }) /
                    (n * (n - 1))
            )
    }
    ## one feature: the expected number is the number of equal pairs
    y1 <- matrix(c(1, 1, 2, 2), 1)
    expect_equal(pairs(y1), 2)
    expect_true(.copiesByChance(y1))
    expect_null(.ccCopies(y1))
    ## a second feature that splits every pair: 6 / 9 of a pair
    y2 <- rbind(y1, c(1, 2, 1, 2))
    expect_equal(pairs(y2), 2 / 3)
    expect_false(.copiesByChance(y2))
    ## exactly one pair expected (3 samples, values 1, 1, 2): chance
    y3 <- matrix(c(1, 1, 2), 1)
    expect_equal(pairs(y3), 1)
    expect_true(.copiesByChance(y3))
    ## less than one pair by 3 parts in a thousand million: not chance
    ## (194 samples; 23, 37 and 65 samples share a value of the features)
    lead <- function(k) c(rep(0, k), seq_len(194 - k))
    yb <- rbind(lead(23), lead(37), lead(65))
    expect_equal(1 - pairs(yb), 1 / 350475841, tolerance = 1e-4)
    expect_false(.copiesByChance(yb))
    ## one feature: the number is the number of equal pairs that are
    ## there, so a copy is not told from a repeat; with a second feature
    ## it is (6 pairs, each feature 2 / 12: a sixth of a pair)
    one <- matrix(c(1.1, 2.3, 3.7, 1.1), 1)
    expect_equal(pairs(one), 1)
    expect_null(.ccCopies(one))
    two <- rbind(one, c(5, 6, 7, 5))
    expect_equal(pairs(two), 1 / 6)
    expect_match(
        conditionMessage(.ccCopies(two)),
        "(column 1 = column 4)",
        fixed = TRUE
    )
    ## most samples copies of one, two features: the copies count among
    ## the values and no warning is given (15 pairs, each feature 20 / 30)
    most <- cbind(matrix(c(1.23, 4.56), 2, 5), c(7.89, 0.12))
    expect_equal(pairs(most), 20 / 3)
    expect_null(.ccCopies(most))
    ## against the definition, in blocks of 1, 2 and all features; NA and
    ## NaN are one value
    set.seed(11)
    seen <- c(chance = 0L, copy = 0L)
    for (i in 1:60) {
        y <- matrix(
            sample(c(0:3, NA, NaN), sample(1:6, 1) * 12, TRUE),
            ncol = 12
        )
        y[is.na(y) & stats::runif(length(y)) < 0.5] <- NA
        want <- pairs(`[<-`(y, is.na(y), NA)) >= 1
        for (b in c(1L, 2L, 256L)) {
            expect_identical(.copiesByChance(y, block = b), want)
        }
        seen <- seen + c(want, !want)
    }
    expect_gt(min(seen), 10L)
    ## features that say nothing first (one value each), then counts: the
    ## blocks after the first are read
    y <- rbind(
        matrix(7, 300, 6),
        matrix(as.numeric(stats::rpois(20 * 6, 30)), 20)
    )
    y[, 4] <- y[, 2]
    expect_false(.copiesByChance(y))
    expect_identical(
        conditionMessage(.ccCopies(y)),
        paste(
            "identical sample columns in the assay (column 2 = column 4):",
            "a copy of a sample is not a replicate. It adds no information,",
            "and the tests take every sample as measured on its own"
        )
    )
    expect_true(.copiesByChance(y[1:300, ]))
    expect_null(.ccCopies(y[1:300, ]))
    ## two traits with few values at many times, as fitted: many equal
    ## columns, no warning
    set.seed(12)
    tt <- rep(seq(0, 22, by = 2), 20)
    g <- rep(c("A", "B"), each = 120)
    y <- rbind(
        round(2 * cos(2 * pi * tt / 24)) + sample(0:1, 240, TRUE),
        round(2 * sin(2 * pi * tt / 24)) + sample(0:1, 240, TRUE)
    )
    dimnames(y) <- list(c("f1", "f2"), paste0("s", 1:240))
    se <- SummarizedExperiment::SummarizedExperiment(
        list(expr = y),
        colData = S4Vectors::DataFrame(time = tt, group = g)
    )
    expect_gt(length(.identicalColumns(y)), 10L)
    expect_gt(pairs(y), 100)
    expect_no_warning(
        res <- compareCurves(se, engine = "limma", method = "test"),
        class = "jeraIdenticalSamples"
    )
    expect_identical(nrow(res), 2L)
})
