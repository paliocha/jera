## Few features (#198). The library size of a sample is the sum of its
## counts over the features, so the count engines cannot fit one feature;
## `method = "mash"` learns the weights of its mixtures across features.
## Each case that cannot be fitted stops with a message that names why,
## and one feature on the log scale is fitted as least squares fits it.

fewSe <- function(n, log = FALSE) {
    set.seed(198)
    se <- simulateCurves(
        40,
        times = seq(0, 22, by = 2),
        nRep = 3,
        period = 24,
        individualSD = 0.1
    )[seq_len(n), ]
    if (log) {
        SummarizedExperiment::assay(se) <- log2(
            SummarizedExperiment::assay(se) + 1
        )
    }
    se
}
fewFit <- function(se, ...) {
    suppressWarnings(suppressMessages(compareCurves(
        se,
        basis = timeBasis("fourier", K = 2, period = 24),
        filter = FALSE,
        ...
    )))
}

test_that("one feature of counts: edgeR stops and names the library size", {
    se <- fewSe(1)
    for (method in c("mash", "test")) {
        for (individual in list(NULL, "individual")) {
            e <- tryCatch(
                fewFit(se, method = method, individual = individual),
                error = conditionMessage
            )
            expect_type(e, "character")
            expect_match(
                e,
                "engine = \"edgeR\" needs more than one feature",
                fixed = TRUE
            )
            expect_match(e, "library size", fixed = TRUE)
            expect_match(e, "the fit has 1 feature.", fixed = TRUE)
            expect_match(
                e,
                "engine = \"limma\" and method = \"test\"",
                fixed = TRUE
            )
            ## not the message about the individuals, nor an internal one
            expect_no_match(e, "individuals")
            expect_no_match(e, "array of at least two dimensions")
        }
    }
})

test_that("fewer than three features: DESeq2 stops before it is called", {
    skip_if_not_installed("DESeq2")
    for (n in 1:2) {
        for (method in c("mash", "test")) {
            for (individual in list(NULL, "individual")) {
                e <- tryCatch(
                    fewFit(
                        fewSe(n),
                        method = method,
                        engine = "DESeq2",
                        individual = individual
                    ),
                    error = conditionMessage
                )
                expect_type(e, "character")
                expect_match(
                    e,
                    "engine = \"DESeq2\" needs at least three features",
                    fixed = TRUE
                )
                expect_match(
                    e,
                    sprintf("the fit has %d feature", n),
                    fixed = TRUE
                )
            }
        }
    }
    for (method in c("mash", "test")) {
        for (individual in list(NULL, "individual")) {
            res <- fewFit(
                fewSe(3),
                method = method,
                engine = "DESeq2",
                individual = individual
            )
            expect_identical(nrow(res), 3L)
            expect_false(anyNA(res$ampA))
        }
    }
})

test_that("fewer than three features: method = \"mash\" stops and points to \"test\"", {
    cases <- list(
        list(n = 1L, engine = "limma", log = TRUE),
        list(n = 2L, engine = "limma", log = TRUE),
        list(n = 2L, engine = "edgeR", log = FALSE)
    )
    for (k in cases) {
        for (individual in list(NULL, "individual")) {
            e <- tryCatch(
                fewFit(
                    fewSe(k$n, k$log),
                    method = "mash",
                    engine = k$engine,
                    individual = individual
                ),
                error = conditionMessage
            )
            expect_type(e, "character")
            expect_match(
                e,
                "method = \"mash\" needs at least three features",
                fixed = TRUE
            )
            expect_match(
                e,
                sprintf("the fit has %d feature", k$n),
                fixed = TRUE
            )
            expect_match(e, "Use method = \"test\"", fixed = TRUE)
        }
    }
    ## three features are fitted, by both engines
    for (engine in c("edgeR", "limma")) {
        for (individual in list(NULL, "individual")) {
            res <- fewFit(
                fewSe(3, engine == "limma"),
                method = "mash",
                engine = engine,
                individual = individual
            )
            expect_identical(nrow(res), 3L)
            expect_false(anyNA(res$category))
            pr <- as.matrix(as.data.frame(
                res[, c("pArrhythmic", "pSame", "pGain", "pLoss", "pChange")]
            ))
            expect_equal(unname(rowSums(pr)), rep(1, 3), tolerance = 1e-8)
            expect_true(all(is.finite(res$lfsrMin)) && all(is.finite(res$ampA)))
        }
    }
})

test_that("the features that count are those left by the filter", {
    se <- fewSe(3)
    b <- timeBasis("fourier", K = 2, period = 24)
    expect_error(
        suppressMessages(compareCurves(
            se,
            basis = b,
            method = "test",
            filter = c(TRUE, FALSE, FALSE)
        )),
        "the fit has 1 feature.",
        fixed = TRUE
    )
    expect_error(
        suppressMessages(compareCurves(
            se,
            basis = b,
            method = "mash",
            filter = c(TRUE, TRUE, FALSE)
        )),
        "method = \"mash\" needs at least three features",
        fixed = TRUE
    )
    ## the one feature kept has no count in a sample: the check comes
    ## before the normalisation, which stopped on the empty library
    y <- SummarizedExperiment::assay(se)
    y[1, 3] <- 0L
    zero <- se
    SummarizedExperiment::assay(zero) <- y
    expect_error(
        suppressMessages(compareCurves(
            zero,
            basis = b,
            method = "test",
            filter = c(TRUE, FALSE, FALSE)
        )),
        "engine = \"edgeR\" needs more than one feature",
        fixed = TRUE
    )
    ## and one feature as given, before K = "auto" normalises it
    for (engine in c("edgeR", "DESeq2")) {
        expect_error(
            suppressMessages(compareCurves(
                zero[1, ],
                basis = timeBasis("fourier", K = "auto", Kmax = 3, period = 24),
                method = "test",
                engine = engine,
                filter = FALSE
            )),
            sprintf("engine = \"%s\" needs", engine),
            fixed = TRUE
        )
    }
})

test_that("a feature that joins by the rule of a silent group does not count", {
    ## group B has a read in two of its 36 samples: the default filter sets
    ## the feature aside and the rule of #173 adds it as a passenger of the
    ## kept ones, which are two (mash) or three
    passenger <- function(kept) {
        se <- fewSe(kept + 1L)
        y <- SummarizedExperiment::assay(se)
        inB <- which(se$group == "B")
        y[kept + 1L, inB] <- 0L
        y[kept + 1L, inB[c(2, 9)]] <- 1L
        SummarizedExperiment::assay(se) <- y
        se
    }
    b <- timeBasis("fourier", K = 2, period = 24)
    expect_error(
        suppressWarnings(suppressMessages(
            compareCurves(passenger(2L), basis = b)
        )),
        "method = \"mash\" needs at least three features: the weights of its mixtures are learned across the features; the fit has 2 features.",
        fixed = TRUE
    )
    res <- suppressWarnings(suppressMessages(
        compareCurves(passenger(3L), basis = b)
    ))
    expect_identical(as.character(res$silentGroup), c(NA, NA, NA, "B"))
    expect_identical(sum(!is.na(res$pSame)), 3L)
})

test_that("one feature on the log scale is the least squares fit of that feature", {
    se <- fewSe(1, log = TRUE)
    res <- fewFit(se, method = "test", engine = "limma", groupVariance = FALSE)
    expect_identical(nrow(res), 1L)
    y <- drop(SummarizedExperiment::assay(se))
    g <- se$group
    w <- 2 * pi * se$time / 24
    H <- cbind(c1 = cos(w), c2 = cos(2 * w), s1 = sin(w), s2 = sin(2 * w))
    full <- stats::lm(y ~ g + g:H)
    same <- stats::lm(y ~ g + H)
    flat <- stats::lm(y ~ g)
    expect_equal(
        res$pDiff,
        stats::anova(same, full)[2, "Pr(>F)"],
        tolerance = 1e-8
    )
    expect_equal(
        res$pRhythm,
        stats::anova(flat, full)[2, "Pr(>F)"],
        tolerance = 1e-8
    )
    ## the fitted curves at the sampling times
    times <- sort(unique(se$time))
    cv <- curveValues(res, times)
    fitted <- tapply(stats::fitted(full), list(se$time, g), mean)
    expect_identical(cv$time, times)
    expect_equal(
        unname(cv$curve),
        unname(unclass(fitted)),
        tolerance = 1e-8,
        ignore_attr = TRUE
    )
    ## with the individuals followed over time the feature is fitted too
    resI <- fewFit(
        se,
        method = "test",
        engine = "limma",
        individual = "individual"
    )
    expect_identical(nrow(resI), 1L)
    expect_true(is.finite(resI$pDiff) && is.finite(resI$pRhythm))
    expect_equal(resI$ampA, res$ampA, tolerance = 0.05)
    ## and the individuals are in the model: a curve per individual (six,
    ## level and four coefficients), their variance, other tests
    rd <- S4Vectors::metadata(resI)$random
    expect_identical(dim(rd$coef), c(1L, 6L, 5L))
    expect_true(all(rd$ok))
    expect_true(is.finite(rd$tau2) && rd$tau2 >= 0)
    expect_true(is.finite(resI$sdIndividual))
    expect_null(S4Vectors::metadata(res)$random)
    expect_gt(abs(log10(resI$pDiff / res$pDiff)), 0.3)
    ## a level per individual in place of a curve (it stopped in the
    ## generalised least squares step, whose coefficients were a vector)
    resL <- fewFit(
        se,
        method = "test",
        engine = "limma",
        individual = "individual",
        individualEffect = "level"
    )
    rl <- S4Vectors::metadata(resL)$random
    expect_identical(dim(rl$coef), c(1L, 6L, 1L))
    expect_true(is.finite(resL$pDiff) && is.finite(resL$pRhythm))
    expect_equal(resL$ampA, res$ampA, tolerance = 0.05)
    ## the default, a variance factor per group, and missing values
    resG <- fewFit(se, method = "test", engine = "limma")
    expect_named(S4Vectors::metadata(resG)$groupFactors, c("A", "B"))
    expect_identical(resG$ampA, res$ampA)
    ## limma estimates the factors across the features: with one they are 1
    ## and the fit is the one without them
    expect_equal(unname(S4Vectors::metadata(resG)$groupFactors), c(1, 1))
    expect_equal(resG$pDiff, res$pDiff)
    y <- SummarizedExperiment::assay(se)
    y[1, c(4, 20)] <- NA
    SummarizedExperiment::assay(se) <- y
    resN <- fewFit(se, method = "test", engine = "limma", groupVariance = FALSE)
    w <- 2 * pi * se$time / 24
    H <- cbind(c1 = cos(w), c2 = cos(2 * w), s1 = sin(w), s2 = sin(2 * w))
    yy <- drop(y)
    expect_equal(
        resN$pDiff,
        stats::anova(
            stats::lm(yy ~ se$group + H),
            stats::lm(yy ~ se$group + se$group:H)
        )[2, "Pr(>F)"],
        tolerance = 1e-8
    )
    ## no more hidden factors than features: one, where two were asked for
    resR <- fewFit(
        fewSe(1, log = TRUE),
        method = "test",
        engine = "limma",
        ruv = 2
    )
    expect_identical(S4Vectors::metadata(resR)$ruv$k, 1L)
})

test_that("two features of counts are fitted by edgeR with method = \"test\"", {
    for (individual in list(NULL, "individual")) {
        res <- fewFit(fewSe(2), method = "test", individual = individual)
        expect_identical(nrow(res), 2L)
        expect_true(all(is.finite(res$pDiff)) && all(is.finite(res$pRhythm)))
        ## curves, not the flat fit that one feature gave
        expect_gt(min(pmax(res$ampA, res$ampB)), 0.05)
        expect_lt(min(res$pRhythm), 0.01)
        rd <- S4Vectors::metadata(res)$random
        if (is.null(individual)) {
            expect_null(rd)
        } else {
            expect_identical(dim(rd$coef), c(2L, 6L, 5L))
            expect_true(all(is.finite(res$sdIndividual)))
        }
    }
})
