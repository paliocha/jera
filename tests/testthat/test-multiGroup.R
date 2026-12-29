## three groups with known patterns of (A, B, C): 0 flat, equal digits
## share one curve
sim3 <- function(n = 500, times = seq(0, 44, 4), nRep = 2) {
    pats <- list(c(0, 0, 0), c(1, 1, 1), c(1, 1, 2), c(1, 2, 1), c(0, 1, 1))
    k <- sample(length(pats), n, TRUE, c(0.5, 0.2, 0.1, 0.1, 0.1))
    cd <- expand.grid(
        rep = seq_len(nRep),
        time = times,
        group = c("A", "B", "C")
    )
    gi <- as.integer(cd$group)
    mu <- matrix(rnorm(n, 6, 1), n, nrow(cd))
    for (j in seq_len(n)) {
        p <- pats[[k[j]]]
        ph <- runif(max(p), 0, 24)
        am <- runif(max(p), 0.7, 1.5)
        on <- p[gi] > 0
        mu[j, on] <- mu[j, on] +
            am[p[gi][on]] * cos(2 * pi * (cd$time[on] - ph[p[gi][on]]) / 24)
    }
    se <- SummarizedExperiment::SummarizedExperiment(
        list(counts = matrix(rnbinom(length(mu), mu = 2^mu, size = 20), n)),
        colData = S4Vectors::DataFrame(cd)
    )
    SummarizedExperiment::rowData(se)$truth <- vapply(
        pats,
        paste,
        "",
        collapse = ""
    )[k]
    se
}

test_that("patterns of shared curves: G = 2 gives the five categories in order", {
    expect_identical(
        .setPartitions(2),
        list(c(1L, 1L), c(0L, 1L), c(1L, 0L), c(1L, 2L))
    )
    ## Bell numbers minus the all-flat pattern
    expect_length(.setPartitions(3), 14L)
    expect_length(.setPartitions(4), 51L)
    expect_identical(
        .patternLabel(c(1L, 1L, 0L), c("LD", "SD", "LL")),
        "LD=SD, LL flat"
    )
})

test_that("three groups: omnibus difference, patterns and pair marginals", {
    set.seed(31)
    se <- sim3()
    tr <- SummarizedExperiment::rowData(se)$truth
    res <- compareCurves(se)
    pr <- as.matrix(res[, c(
        "pArrhythmic",
        "pSame",
        "pGain",
        "pLoss",
        "pChange"
    )])
    expect_equal(unname(rowSums(pr)), rep(1, nrow(res)), tolerance = 1e-8)
    pat <- S4Vectors::metadata(res)$mash$patterns
    expect_equal(unname(rowSums(pat)), rep(1, nrow(res)), tolerance = 1e-8)
    ## any difference: FDR near the level, the differing patterns found
    call <- res$qDiffAny < 0.05
    expect_lt(sum(call & tr %in% c("000", "111")) / max(sum(call), 1), 0.1)
    expect_gt(mean(call[tr %in% c("112", "121", "011")]), 0.8)
    ## qDiff and qDiffAny are not below the running mean of their lfdr
    ## (the plug-in FDR of null draws bounds them from below)
    expect_true(all(
        res$qDiff >= .lfdrQ(res$pArrhythmic + res$pSame),
        na.rm = TRUE
    ))
    md <- S4Vectors::metadata(res)
    K <- length(md$gcols$basis[[1]])
    cc <- .curveCoords(
        md,
        kronecker(diag(3), .centredGram(md$basis)$Gh),
        unlist(md$gcols$basis)
    )
    m <- .mashContrast(
        cc$Z,
        cc$V,
        kronecker(rbind(-1, diag(2)), diag(K)),
        .jointClasses(md$basis, 3L, K)$Ul,
        md$df,
        1L,
        .harmonicPairs(md$basis)
    )
    expect_equal(res$qDiffAny, .lfdrQ(m$lfdr, m$null))
    expect_true(all(res$qDiffAny >= .lfdrQ(m$lfdr), na.rm = TRUE))
    expect_gt(length(m$null$lfdr), 5 * nrow(res) - 1)
    ## the most probable pattern of the differing features
    expect_gt(mean(res$pattern[tr == "112"] == "A=B, C"), 0.7)
    expect_gt(mean(res$pattern[tr == "121"] == "A=C, B"), 0.7)
    ## the pair A, B: 112 is the same curve, 121 a change
    expect_gt(mean(res$category[tr == "112"] == "unchanged"), 0.7)
    expect_gt(mean(res$category[tr == "121"] == "change"), 0.7)
    ## another contrast: A, C
    r2 <- compareCurves(se, contrast = c("A", "C"), method = "test")
    expect_identical(levels(S4Vectors::metadata(r2)$group), c("A", "C", "B"))
    expect_gt(mean(r2$category[tr == "121"] == "unchanged"), 0.7)
    expect_gt(mean(r2$category[tr == "112"] == "change"), 0.7)
    expect_lt(mean(r2$qDiffAny[tr %in% c("000", "111")] < 0.05), 0.05)
    expect_error(compareCurves(se, contrast = c("A", "A")), "contrast")
})

test_that("comparePeriods: harmonics for peaked waveforms, more than two groups", {
    set.seed(32)
    tt <- rep(seq(0, 94, by = 2), 3)
    g <- factor(rep(c("A", "B", "C"), each = 48))
    P <- c(A = 24, B = 25.5, C = 23)[as.character(g)]
    ph <- runif(300, 0, 2 * pi)
    mu <- outer(rnorm(300, 5), rep(1, 144)) +
        2 *
            exp(
                3 *
                    cos(
                        outer(ph, rep(1, 144)) +
                            outer(rep(1, 300), 2 * pi * tt / P)
                    ) -
                    3
            )
    se <- SummarizedExperiment::SummarizedExperiment(
        list(
            counts = matrix(rnbinom(length(mu), mu = 2^mu * 10, size = 20), 300)
        ),
        colData = S4Vectors::DataFrame(time = tt, group = g)
    )
    rmse <- function(r) sqrt(mean((r$periodA - 24)^2, na.rm = TRUE))
    r1 <- comparePeriods(se)
    r2 <- comparePeriods(se, K = 2)
    expect_lt(rmse(r2), 0.8 * rmse(r1))
    expect_equal(
        unname(S4Vectors::metadata(r2)$groupPeriod),
        c(24, 25.5, 23),
        tolerance = 0.01
    )
    rc <- comparePeriods(se, K = 2, contrast = c("A", "C"))
    expect_equal(stats::median(rc$shift, na.rm = TRUE), -1, tolerance = 0.1)
})

test_that("comparePeriods with individuals tests between individuals", {
    ## long autocorrelated series per individual: pooled residuals make the
    ## test liberal, individuals as replicates hold its size and find a shift
    sim <- function(dP, J = 60, n = 5, days = 8) {
        tt <- seq(0, days * 24 - 1)
        cols <- expand.grid(t = tt, i = seq_len(2 * n))
        g <- factor(ifelse(cols$i <= n, "A", "B"))
        P <- ifelse(g == "A", 24, 24 + dP)
        y <- t(vapply(
            seq_len(J),
            \(j) {
                e <- unlist(lapply(seq_len(2 * n), \(i) {
                    stats::arima.sim(list(ar = 0.8), length(tt), sd = 0.5)
                }))
                5 +
                    cos(
                        2 *
                            pi *
                            cols$t /
                            P +
                            stats::rnorm(2 * n, 0, 0.3)[cols$i]
                    ) +
                    e
            },
            numeric(nrow(cols))
        ))
        SummarizedExperiment::SummarizedExperiment(
            list(y = y),
            colData = S4Vectors::DataFrame(
                time = cols$t,
                group = g,
                id = factor(cols$i)
            )
        )
    }
    set.seed(5)
    se <- sim(0)
    b <- suppressWarnings(comparePeriods(
        se,
        engine = "limma",
        individual = "id"
    ))
    expect_lt(mean(b$pPeriod < 0.05, na.rm = TRUE), 0.15)
    expect_equal(dim(S4Vectors::metadata(b)$individualPeriod), c(60L, 10L))
    set.seed(6)
    b <- suppressWarnings(comparePeriods(
        sim(1),
        engine = "limma",
        individual = "id"
    ))
    expect_gt(mean(b$pPeriod < 0.05, na.rm = TRUE), 0.9)
    expect_equal(stats::median(b$shift, na.rm = TRUE), 1, tolerance = 0.15)
    se$id2 <- factor(rep(1:2, length.out = ncol(se)))
    expect_error(
        comparePeriods(se, engine = "limma", individual = "id2"),
        "nested"
    )
})

test_that(".periodF: one period against one per group, from the sums of squares on the grid", {
    set.seed(4)
    rA <- matrix(rexp(6 * 7), 6, 7)
    rB <- matrix(rexp(6 * 7), 6, 7)
    ## a feature without a fit in group A, one with a period missing in B
    rA[2, ] <- NA
    rB[3, 4] <- NA
    ## the same period is best in both groups: no difference
    rB[6, ] <- rA[6, ] + 1
    g <- factor(rep(c("A", "B", "C"), c(10, 12, 5)))
    both <- c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE)
    p <- .periodF(
        list(rss = rA),
        list(rss = rB),
        both,
        g,
        c("A", "B"),
        trend = FALSE,
        K = 1L
    )
    ## 22 samples in the pair, 4 coefficients per group
    df <- 22 - 2 * 4
    want <- vapply(
        seq_len(6),
        \(j) {
            sep <- min(rA[j, ]) + min(rB[j, ])
            stats::pf(
                max(min(rA[j, ] + rB[j, ]) - sep, 0) / (sep / df),
                1,
                df,
                lower.tail = FALSE
            )
        },
        0
    )
    expect_equal(p[c(1, 5, 6)], want[c(1, 5, 6)])
    expect_identical(is.na(p), c(FALSE, TRUE, TRUE, TRUE, FALSE, FALSE))
    expect_identical(p[6], 1)
    expect_true(all(p[c(1, 5)] > 0 & p[c(1, 5)] < 1))
})
