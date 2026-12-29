test_that("splits keep the group sizes and include the real one once", {
    ## 3 + 3 units: choose(6, 3) / 2 splits, one of them the real one
    expect_length(.splits(6L, 1:3, 50L), 10L)
    expect_length(.splits(6L, c(1L, 4L), 50L), 15L)
    s <- .splits(8L, c(2L, 3L, 5L, 8L), 20L)
    expect_length(s, 20L)
    expect_identical(s[[1L]], c(1L, 4L, 6L, 7L))
    expect_false(anyDuplicated(vapply(s, paste, "", collapse = " ")) > 0)
    expect_true(all(lengths(s) == 4L))
})

test_that("permuteIndividuals fits every split and is reproducible", {
    set.seed(1)
    se <- simulateCurves(60, nRep = 3, individualSD = 0.3)
    set.seed(5)
    r1 <- permuteIndividuals(
        se,
        "individual",
        method = "test",
        ruv = FALSE,
        nmax = 4L
    )
    set.seed(5)
    r2 <- permuteIndividuals(
        se,
        "individual",
        method = "test",
        ruv = FALSE,
        nmax = 4L
    )
    expect_identical(r1, r2)
    expect_identical(nrow(r1), 4L)
    expect_identical(r1$real, c(TRUE, FALSE, FALSE, FALSE))
    expect_identical(r1$units[1L], "A1+A2+A3")
    md <- S4Vectors::metadata(r1)
    expect_length(md$nullFreq, 60L)
    expect_true(md$p > 0 && md$p <= 1)
    ## the real split is the plain fit
    r <- compareCurves(se, method = "test", ruv = FALSE)
    expect_equal(unname(unlist(r1[1L, 3:7])), as.vector(table(r$category)))
})

test_that("leaveOneOut finds a planted atypical individual", {
    set.seed(7)
    se <- simulateCurves(
        300,
        nRep = 4,
        individualSD = 0.1,
        prop = c(
            arrhythmic = 0.4,
            unchanged = 0.3,
            change = 0.1,
            gain = 0.1,
            loss = 0.1
        )
    )
    truth <- SummarizedExperiment::rowData(se)$truth
    ## one individual of group A has its own curve in 15 of the arrhythmic
    ## and same genes
    y <- SummarizedExperiment::assay(se)
    i <- which(se$individual == "A1")
    planted <- sample(which(truth %in% c("arrhythmic", "unchanged")), 15)
    w <- 2 * pi * se$time[i] / 24
    y[planted, i] <- round(
        y[planted, i] * 2^(2 * rep(cos(w), each = length(planted)))
    )
    SummarizedExperiment::assay(se) <- y
    res <- leaveOneOut(se, "individual", method = "test", ruv = FALSE)
    diffR <- res$category %in% c("change", "gain", "loss")
    p <- planted[diffR[planted]]
    expect_gte(length(p), 8L)
    expect_gt(mean(!res$stable[p] & res$driver[p] %in% "A1"), 0.6)
    t <- setdiff(which(truth %in% c("change", "gain", "loss") & diffR), planted)
    expect_gt(mean(res$stable[t]), 0.6)
    expect_true(all(is.na(res$driver[res$stable])))
})

test_that("crossed designs and too few individuals are errors", {
    set.seed(1)
    se <- simulateCurves(30, nRep = 3, individualSD = 0.1)
    se$both <- paste0("i", rep(1:3, length.out = ncol(se)))
    expect_error(permuteIndividuals(se, "both"), "nested")
    expect_error(leaveOneOut(se, "both"), "nested")
    expect_error(leaveOneOut(se, "nope"), "colData column")
    expect_error(
        leaveOneOut(
            simulateCurves(30, nRep = 2, individualSD = 0.1),
            "individual"
        ),
        "fewer than 2"
    )
})

test_that("compareCurves(individual = ) gives the splits of the individuals and the smallest permutation p", {
    set.seed(1)
    se <- simulateCurves(60, nRep = 3, individualSD = 0.3)
    expect_message(
        res <- compareCurves(
            se,
            individual = "individual",
            method = "test",
            ruv = FALSE
        ),
        "3 and 3 individuals in the groups give 10 distinct splits.*a p-value below 0.1,",
        class = "jeraFewSplits"
    )
    pm <- S4Vectors::metadata(res)$permutation
    expect_identical(pm, list(splits = 10, minP = 0.1))
    ## as permuteIndividuals() counts them
    expect_length(.splits(6L, 1:3, Inf), pm$splits)
    ## its refits with random curves do not repeat the message
    set.seed(5)
    expect_no_message(
        permuteIndividuals(
            se,
            "individual",
            method = "test",
            ruv = FALSE,
            nmax = 3L,
            random = TRUE
        ),
        class = "jeraFewSplits"
    )
    ## 4 + 3 individuals: 35 splits, a smallest p below 0.05, no message
    set.seed(2)
    s43 <- simulateCurves(60, nRep = 4, individualSD = 0.3)
    s43 <- s43[, s43$individual != "B4"]
    expect_no_message(
        r43 <- compareCurves(
            s43,
            individual = "individual",
            method = "test",
            ruv = FALSE
        ),
        class = "jeraFewSplits"
    )
    expect_identical(
        S4Vectors::metadata(r43)$permutation,
        list(splits = 35, minP = 1 / 35)
    )
    expect_length(.splits(7L, 1:4, Inf), 35L)
    ## the pair of the contrast: B (3) against A (4) is the same count
    expect_identical(.nSplits(7L, 3L), 35)
    ## 4 + 4: mirror images count once
    expect_identical(.nSplits(8L, 4L), 35)
    ## without individuals there is no such element
    expect_null(
        S4Vectors::metadata(compareCurves(
            se,
            method = "test",
            ruv = FALSE
        ))$permutation
    )
})

test_that("leaveOneOut: qDiffMax is the largest qDiff of the fits without one individual", {
    set.seed(11)
    se <- simulateCurves(60, nRep = 3, individualSD = 0.1)
    res <- leaveOneOut(se, "individual", method = "test", ruv = FALSE)
    q <- vapply(
        unique(as.character(se$individual)),
        \(i) {
            compareCurves(
                se[, se$individual != i],
                method = "test",
                ruv = FALSE
            )$qDiff
        },
        numeric(nrow(se))
    )
    expect_identical(dim(q), c(60L, 6L))
    expect_equal(res$qDiffMax, vapply(seq_len(60), \(j) max(q[j, ]), 0))
    expect_gt(sum(res$qDiffMax < 0.05, na.rm = TRUE), 0)
})

test_that("a misspelled argument in ... stops with a message that names it, with each engine (#106)", {
    set.seed(1)
    se <- simulateCurves(30, nRep = 3, individualSD = 0.1)
    msg <- "unused argument (metod = \"test\")"
    for (e in c("limma", "edgeR", "DESeq2")) {
        for (random in c(FALSE, TRUE)) {
            expect_error(
                permuteIndividuals(
                    se,
                    "individual",
                    metod = "test",
                    engine = e,
                    random = random,
                    nmax = 3L
                ),
                msg,
                fixed = TRUE
            )
            expect_error(
                leaveOneOut(
                    se,
                    "individual",
                    metod = "test",
                    engine = e,
                    random = random
                ),
                msg,
                fixed = TRUE
            )
        }
    }
    ## an argument of compareCurves() given by an abbreviation is an
    ## argument that is matched, not a misspelling: it is not reported,
    ## and it reaches the refits (the result is that of method = "test",
    ## which is not that of the default method)
    ## (the same seed: permuteIndividuals() draws its splits)
    for (f in list(
        \(...) permuteIndividuals(se, "individual", nmax = 2L, ...),
        \(...) leaveOneOut(se, "individual", ...)
    )) {
        g <- \(...) {
            set.seed(106)
            suppressWarnings(f(...))
        }
        r <- g(method = "test")
        expect_identical(g(meth = "test"), r)
        expect_false(identical(g(), r))
    }
})
