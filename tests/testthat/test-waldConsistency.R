## The p-values of method "test" are Wald F-tests of the stored
## coefficients with the stored covariance and degrees of freedom
## (metadata(res): coef, vcov, df, gcols); recomputed here by explicit
## matrix algebra.

## p-values of the contrasts L (coefficients x r) of every feature
wald <- function(md, L, df = md$df) {
    vapply(
        seq_len(nrow(md$coef)),
        \(i) {
            b <- drop(crossprod(L, md$coef[i, ]))
            if (anyNA(b)) {
                return(NA_real_)
            }
            S <- crossprod(L, md$vcov[i, , ] %*% L)
            W <- drop(crossprod(b, solve(S, b)))
            stats::pf(W / ncol(L), ncol(L), df[i], lower.tail = FALSE)
        },
        0
    )
}

## Storey q-values, Benjamini-Hochberg where pi0 cannot be estimated
qv <- function(p) {
    tryCatch(qvalue::qvalue(p), error = \(e) qvalue::qvalue(p, pi0 = 1))
}

## indicator columns of the coefficients i
sel <- function(md, i) diag(ncol(md$coef))[, i, drop = FALSE]

test_that("edgeR fits: p-values are Wald F-tests of coef, vcov and df", {
    set.seed(201)
    se <- simulateCurves(150)
    for (gv in c(TRUE, FALSE)) {
        res <- compareCurves(se, method = "test", groupVariance = gv)
        md <- S4Vectors::metadata(res)
        iA <- md$gcols$basis[[1]]
        iB <- md$gcols$basis[[2]]
        expect_length(md$df, nrow(res))
        expect_true(all(md$df > 0))
        expect_equal(res$pA, wald(md, sel(md, iA)), tolerance = 1e-8)
        expect_equal(res$pB, wald(md, sel(md, iB)), tolerance = 1e-8)
        expect_equal(
            res$pRhythm,
            wald(md, sel(md, c(iA, iB))),
            tolerance = 1e-8
        )
        expect_equal(
            res$pDiff,
            wald(md, sel(md, iB) - sel(md, iA)),
            tolerance = 1e-8
        )
        ## covariances are symmetric and positive definite
        for (i in seq_len(5)) {
            V <- md$vcov[i, , ]
            expect_equal(V, t(V), tolerance = 1e-12)
            expect_true(all(eigen(V, only.values = TRUE)$values > 0))
        }
    }
})

test_that("three groups: the pair and the omnibus test of all curves", {
    set.seed(202)
    s <- simulateCurves(150, nRep = 3)
    s2 <- simulateCurves(150, nRep = 3)
    s2 <- s2[, s2$group == "B"]
    se <- SummarizedExperiment::SummarizedExperiment(
        list(
            counts = cbind(
                SummarizedExperiment::assay(s),
                SummarizedExperiment::assay(s2)
            )
        ),
        colData = S4Vectors::DataFrame(
            time = c(s$time, s2$time),
            group = factor(c(as.character(s$group), rep("C", ncol(s2))))
        )
    )
    colnames(se) <- paste0("s", seq_len(ncol(se)))
    res <- compareCurves(se, method = "test")
    md <- S4Vectors::metadata(res)
    gb <- md$gcols$basis
    expect_length(gb, 3L)
    expect_equal(
        res$pDiff,
        wald(md, sel(md, gb[[2]]) - sel(md, gb[[1]])),
        tolerance = 1e-8
    )
    L <- cbind(
        sel(md, gb[[2]]) - sel(md, gb[[1]]),
        sel(md, gb[[3]]) - sel(md, gb[[1]])
    )
    expect_equal(res$pDiffAny, wald(md, L), tolerance = 1e-8)
    expect_equal(res$qDiffAny, qv(res$pDiffAny)$qvalues, tolerance = 1e-8)
    ## another contrast: the same fit with the groups relevelled, so the
    ## curve of C and its covariance are those of the first fit
    rc <- compareCurves(se, method = "test", contrast = c("A", "C"))
    mc <- S4Vectors::metadata(rc)
    cC <- md$coef[, gb[[3]]] - md$coef[, gb[[1]]]
    expect_equal(rc$l2, unname(sqrt(rowSums(cC^2) / 2)), tolerance = 1e-6)
    expect_equal(
        rc$pDiff,
        wald(md, sel(md, gb[[3]]) - sel(md, gb[[1]])),
        tolerance = 1e-6
    )
    expect_equal(rc$pDiffAny, res$pDiffAny, tolerance = 1e-6)
})

test_that("random individual curves and levels: F-tests on stored df", {
    set.seed(203)
    se <- simulateCurves(120, nRep = 4, individualSD = 0.3)
    for (eff in c("curve", "level")) {
        res <- suppressWarnings(compareCurves(
            se,
            method = "test",
            individual = "individual",
            individualEffect = eff
        ))
        md <- S4Vectors::metadata(res)
        iA <- md$gcols$basis[[1]]
        iB <- md$gcols$basis[[2]]
        expect_true(all(md$df > 0 & is.finite(md$df)))
        expect_equal(
            res$pRhythm,
            wald(md, sel(md, c(iA, iB))),
            tolerance = 1e-8
        )
        expect_true(all(res$sdIndividual >= 0, na.rm = TRUE))
    }
})

test_that("compareResponses: the interaction is a Wald test of both fits", {
    set.seed(204)
    r1 <- compareCurves(simulateCurves(150), method = "test")
    r2 <- compareCurves(simulateCurves(150), method = "test")
    ri <- compareResponses(r1, c("A", "B", "A", "B"), res2 = r2)
    m1 <- S4Vectors::metadata(r1)
    m2 <- S4Vectors::metadata(r2)
    iA <- m1$gcols$basis[[1]]
    iB <- m1$gcols$basis[[2]]
    ## (B1 - A1) - (B2 - A2), with independent errors
    d <- (m1$coef[, iB] - m1$coef[, iA]) - (m2$coef[, iB] - m2$coef[, iA])
    L <- sel(m1, iB) - sel(m1, iA)
    p <- vapply(
        seq_len(nrow(d)),
        \(i) {
            S <- crossprod(L, m1$vcov[i, , ] %*% L) +
                crossprod(L, m2$vcov[i, , ] %*% L)
            W <- drop(crossprod(d[i, ], solve(S, d[i, ])))
            stats::pf(W / 2, 2, min(m1$df[i], m2$df[i]), lower.tail = FALSE)
        },
        0
    )
    expect_equal(ri$pInteraction, p, tolerance = 1e-8)
    expect_equal(ri$qInteraction, qv(p)$qvalues, tolerance = 1e-8)
    ## the L2 norm of the centred interaction curve (one harmonic)
    expect_equal(
        unname(ri$l2Interaction),
        unname(sqrt(rowSums(d^2) / 2)),
        tolerance = 1e-8
    )
    expect_equal(
        unname(S4Vectors::metadata(ri)$coef),
        unname(d),
        tolerance = 1e-8
    )
    ## differs: q-value below compareFDR and an amplitude of at least
    ## ampCutoff in one of the four curves
    tg <- seq(0, 24, length.out = 101)[-101]
    Bg <- cbind(cos(2 * pi * tg / 24), sin(2 * pi * tg / 24))
    amp <- function(cf) {
        (apply(cf %*% t(Bg), 1, max) - apply(cf %*% t(Bg), 1, min)) / 2
    }
    big <- pmax(
        amp(m1$coef[, iA]),
        amp(m1$coef[, iB]),
        amp(m2$coef[, iA]),
        amp(m2$coef[, iB])
    ) >=
        0.25
    expect_identical(
        ri$differs,
        unname((ri$qInteraction < 0.05 & big) %in% TRUE)
    )
    ## the same pairs in the other order: the same test, the opposite sign
    rs <- compareResponses(r2, c("A", "B", "A", "B"), res2 = r1)
    expect_equal(rs$pInteraction, ri$pInteraction, tolerance = 1e-8)
    expect_equal(
        unname(S4Vectors::metadata(rs)$coef),
        -unname(d),
        tolerance = 1e-8
    )
    ## within one fit: (B - A) - (A - B) is twice the change of the pair
    rw <- compareResponses(r1, c("A", "B", "B", "A"))
    expect_equal(rw$pInteraction, r1$pDiff, tolerance = 1e-8)
    expect_equal(unname(rw$l2Interaction), 2 * r1$l2, tolerance = 1e-8)
})

test_that("DESeq2 engine: the Wald tests of DESeq2 itself on the residual degrees of freedom (#217)", {
    skip_if_not_installed("DESeq2")
    set.seed(205)
    se <- simulateCurves(60)
    res <- suppressMessages(compareCurves(
        se,
        engine = "DESeq2",
        method = "test"
    ))
    md <- S4Vectors::metadata(res)
    ## samples minus coefficients, for every feature
    expect_identical(
        unname(md$df),
        rep(as.numeric(ncol(se) - ncol(md$design)), nrow(res))
    )
    se$c1 <- cos(2 * pi * se$time / 24)
    se$s1 <- sin(2 * pi * se$time / 24)
    dds <- suppressMessages(DESeq2::DESeq(
        DESeq2::DESeqDataSet(se, ~ group + group:c1 + group:s1),
        test = "Wald",
        useT = TRUE,
        minReplicatesForReplace = Inf,
        quiet = TRUE
    ))
    ## the level difference is the group coefficient of a Fourier design:
    ## its t-test in DESeq2 is the Wald F-test on one coefficient
    w <- DESeq2::results(
        dds,
        name = "group_B_vs_A",
        cooksCutoff = FALSE,
        independentFiltering = FALSE
    )
    expect_equal(unique(S4Vectors::mcols(dds)$tDegreesFreedom), md$df[1])
    expect_equal(res$pLevel, w$pvalue, tolerance = 1e-4)
    ## and the difference of the curves is tested on the same covariance:
    ## the two coefficients of B against those of A
    L <- matrix(0, ncol(md$design), 2)
    L[cbind(md$gcols$basis[[2]], 1:2)] <- 1
    L[cbind(md$gcols$basis[[1]], 1:2)] <- -1
    d <- md$coef %*% L
    W <- vapply(
        seq_len(nrow(res)),
        \(j) drop(d[j, ] %*% solve(t(L) %*% md$vcov[j, , ] %*% L, d[j, ])),
        0
    )
    expect_equal(
        res$pDiff,
        stats::pf(W / 2, 2, md$df, lower.tail = FALSE),
        tolerance = 1e-8
    )
})

test_that("DESeq2 engine: a group without any read of a feature has no curve, and a rhythm in the other group is lost or gained", {
    skip_if_not_installed("DESeq2")
    set.seed(4)
    se <- simulateCurves(200, times = seq(0, 20, by = 4), nRep = 3)
    y <- SummarizedExperiment::assay(se)
    ## strongly rhythmic features, without any read in one group
    mu <- round(200 * 2^(2 * cos(2 * pi * se$time / 24)))
    for (j in 1:10) {
        y[j, ] <- stats::rnbinom(ncol(y), mu = mu, size = 20)
    }
    y[1:5, se$group == "B"] <- 0L
    y[6:10, se$group == "A"] <- 0L
    SummarizedExperiment::assay(se) <- y
    for (m in c("test", "mash")) {
        res <- suppressWarnings(suppressMessages(
            compareCurves(se, engine = "DESeq2", method = m)
        ))
        expect_identical(as.character(res$category[1:5]), rep("loss", 5))
        expect_identical(as.character(res$category[6:10]), rep("gain", 5))
        expect_true(all(is.na(res$ampB[1:5])) && !anyNA(res$ampA[1:5]))
        expect_true(all(is.na(res$ampA[6:10])) && !anyNA(res$ampB[6:10]))
    }
    ## DESeq2 keeps its fitted means off zero: the covariance must not
    ## read that as information on the group (a standard error of 1.1 for
    ## its curve before, which every reader of the fit took for a curve)
    md <- S4Vectors::metadata(res)
    est <- .estimable(md)
    expect_identical(unname(est[1:10, 1]), rep(c(TRUE, FALSE), each = 5))
    expect_identical(unname(est[1:10, 2]), rep(c(FALSE, TRUE), each = 5))
    expect_true(all(est[-(1:10), ]))
    cv <- curveValues(res, c(0, 8), c(1, 6))
    expect_identical(is.na(cv$curve[, 2]), c(TRUE, TRUE, FALSE, FALSE))
    expect_identical(is.na(cv$curve[, 1]), c(FALSE, FALSE, TRUE, TRUE))
    ## the curve of the group with reads keeps its standard error
    se1 <- sqrt(md$vcov[1, md$gcols$basis[[1]][1], md$gcols$basis[[1]][1]])
    expect_lt(se1, 0.5)
})

test_that("a result without degrees of freedom, as an earlier version stored for DESeq2, stops with a message", {
    set.seed(3)
    res <- compareCurves(simulateCurves(40), method = "test")
    S4Vectors::metadata(res)["df"] <- list(NULL)
    msg <- "'res' has no degrees of freedom.*fit again with compareCurves"
    expect_error(curveValues(res, 0, 1), msg)
    expect_error(plotCurves(res, 1), msg)
    expect_error(curveShift(res), msg)
    expect_error(curveUncertainty(res, features = 1:2), msg)
    expect_error(clusterCurves(res), msg)
})
