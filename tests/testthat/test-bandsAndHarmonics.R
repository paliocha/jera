## hoursDiff of method "test" from the Scheffe band computed here, the
## share behind K = "auto", the group variance factors of limma, and the
## mirror symmetry of mash.

fourier <- function(t, K, P = 24) {
    w <- 2 * pi * outer(t, seq_len(K)) / P
    cbind(cos(w), sin(w))
}

## log-scale data: a 24 h cosine in every feature, different in B for a
## third, and a 12 h cosine in a share h2 of the features
simHarmonics <- function(n = 200, h2 = 0.5, sdB = 0.3) {
    tt <- rep(rep(seq(0, 22, by = 2), each = 2), 2)
    g <- rep(c("A", "B"), each = 24)
    has2 <- stats::runif(n) < h2
    ph <- stats::runif(n, 0, 24) + outer(stats::runif(n) < 1 / 3, g == "B") * 6
    y <- 6 +
        stats::runif(n, 0.5, 1.5) *
            cos(2 * pi * (rep(tt, each = n) - ph) / 24) +
        outer(0.8 * has2, cos(4 * pi * (tt - 3) / 24)) +
        matrix(stats::rnorm(n * 48), n) *
            rep(ifelse(g == "B", sdB, 0.3), each = n)
    dimnames(y) <- list(paste0("f", seq_len(n)), paste0("s", seq_len(48)))
    SummarizedExperiment::SummarizedExperiment(
        list(expr = y),
        colData = S4Vectors::DataFrame(time = tt, group = g)
    )
}

test_that("K = 'auto' adds a harmonic that every feature has", {
    set.seed(602)
    se <- simHarmonics(h2 = 1)
    res <- compareCurves(
        se,
        engine = "limma",
        method = "test",
        basis = timeBasis(K = "auto")
    )
    hm <- S4Vectors::metadata(res)$harmonics
    expect_identical(hm$K, 2L)
    expect_gt(hm$share[["K2"]], 0.9)
})

test_that("hoursDiff is the time the Scheffe band excludes [-ampCutoff, ampCutoff]", {
    set.seed(601)
    se <- simHarmonics(h2 = 0)
    for (K in 1:2) {
        r <- compareCurves(
            se,
            engine = "limma",
            method = "test",
            groupVariance = FALSE,
            basis = timeBasis("fourier", K = K)
        )
        md <- S4Vectors::metadata(r)
        iA <- md$gcols$basis[[1]]
        iB <- md$gcols$basis[[2]]
        L <- diag(ncol(md$coef))[, iB] - diag(ncol(md$coef))[, iA]
        tg <- seq(0, 24, length.out = 97)[-97]
        Bg <- fourier(tg, K)
        ## level adjusted for the R of m features selected
        dr <- r$category %in% c("change", "gain", "loss")
        lev <- 1 - 0.05 * max(sum(dr), 1) / nrow(r)
        hd <- vapply(
            seq_len(nrow(r)),
            \(i) {
                d <- drop(Bg %*% crossprod(L, md$coef[i, ]))
                Vd <- crossprod(L, md$vcov[i, , ] %*% L)
                s <- sqrt(rowSums((Bg %*% Vd) * Bg))
                cr <- sqrt(2 * K * stats::qf(lev, 2 * K, md$df[i]))
                sum(d - cr * s > 0.25 | d + cr * s < -0.25) * 24 / 96
            },
            0
        )
        hd[!dr] <- 0
        expect_equal(r$hoursDiff, hd, tolerance = 1e-8)
        expect_gt(sum(hd > 0), 20L)
        expect_equal(md$bandSelect, max(sum(dr), 1) / nrow(r))
        ## the max-t band is the Scheffe band for one harmonic
        if (K == 1L) {
            rm <- compareCurves(
                se,
                engine = "limma",
                method = "test",
                groupVariance = FALSE,
                band = "maxt"
            )
            expect_equal(rm$hoursDiff, r$hoursDiff, tolerance = 1e-8)
        }
    }
})

test_that("K = 'auto': the share of features in which a harmonic varies", {
    set.seed(602)
    se <- simHarmonics(h2 = 0.5)
    y <- SummarizedExperiment::assay(se)
    res <- compareCurves(
        se,
        engine = "limma",
        method = "test",
        basis = timeBasis(K = "auto")
    )
    hm <- S4Vectors::metadata(res)$harmonics
    ## F-test of harmonic h in both groups, least squares, then 1 - Storey's
    ## pi0; harmonics are added while the share reaches minShare = 0.05
    inB <- as.numeric(se$group == "B")
    des <- function(K) {
        B <- fourier(se$time, K)
        cbind(1, inB, B * (1 - inB), B * inB)
    }
    rss <- function(X) colSums(qr.resid(qr(X), t(y))^2)
    share <- vapply(
        seq_along(hm$share) + 1L,
        \(h) {
            X1 <- des(h)
            df1 <- nrow(X1) - ncol(X1)
            p <- stats::pf(
                (rss(des(h - 1L)) - rss(X1)) / 4 / (rss(X1) / df1),
                4,
                df1,
                lower.tail = FALSE
            )
            1 - qvalue::qvalue(p)$pi0
        },
        0
    )
    expect_equal(unname(hm$share), share, tolerance = 1e-8)
    ## a batch that is the group is dropped whole and does not count in the
    ## degrees of freedom (the rank of the design): the shares stay the same
    se$lane <- as.character(se$group)
    r1 <- suppressWarnings(compareCurves(
        se,
        batch = "lane",
        engine = "limma",
        method = "test",
        basis = timeBasis(K = "auto")
    ))
    expect_equal(S4Vectors::metadata(r1)$harmonics, hm, tolerance = 1e-12)
    expect_equal(r1$pDiff, res$pDiff, tolerance = 1e-12)
    ## a covariate that the curves span with two harmonics but not with one
    ## takes part in the choice: the warning says so
    se$wave <- cos(4 * pi * se$time / 24)
    expect_warning(
        r2 <- compareCurves(
            se,
            batch = "wave",
            engine = "limma",
            method = "test",
            basis = timeBasis(K = "auto")
        ),
        "batch 'wave' cannot be estimated apart from the curves and was dropped: with this number of harmonics the fit is the same as without it, but the batch took part in the choice"
    )
    expect_identical(S4Vectors::metadata(r2)$harmonics$K, 2L)
    expect_false(isTRUE(all.equal(
        S4Vectors::metadata(r2)$harmonics$share,
        hm$share
    )))
    expect_equal(r2$pDiff, res$pDiff, tolerance = 1e-12)
    expect_identical(names(hm$share)[1], "K2")
    expect_identical(hm$K, as.integer(sum(cumprod(share >= 0.05)) + 1L))
    expect_identical(hm$K, 2L)
    expect_identical(S4Vectors::metadata(res)$basis$K, 2L)
    expect_equal(hm$share[[1]], 0.5, tolerance = 0.2)
})

test_that("limma group variance factors are those of arrayWeights", {
    set.seed(603)
    se <- simHarmonics(h2 = 0, sdB = 0.9)
    y <- SummarizedExperiment::assay(se)
    res <- compareCurves(se, engine = "limma", method = "test")
    md <- S4Vectors::metadata(res)
    inB <- as.numeric(se$group == "B")
    B <- fourier(se$time, 1)
    X <- cbind(1, inB, B * (1 - inB), B * inB)
    w <- limma::arrayWeights(y, X, var.group = factor(se$group))
    expect_equal(
        unname(md$groupFactors),
        1 / unname(w[c(1, 25)]),
        tolerance = 1e-6
    )
    expect_gt(md$groupFactors[["B"]] / md$groupFactors[["A"]], 4)
    ## the fit is the weighted least squares fit
    fit <- limma::lmFit(y, X, weights = w)
    eb <- limma::eBayes(fit)
    expect_equal(unname(md$coef), unname(fit$coefficients), tolerance = 1e-6)
    expect_equal(
        unname(md$vcov[, 3, 3]),
        unname(eb$s2.post * fit$stdev.unscaled[, 3]^2),
        tolerance = 1e-6
    )
})

test_that("mash: swapping the reference group swaps gain and loss", {
    set.seed(604)
    se <- simulateCurves(200)
    m0 <- compareCurves(se)
    m1 <- compareCurves(se, contrast = c("B", "A"))
    mirror <- c(
        arrhythmic = "arrhythmic",
        unchanged = "unchanged",
        change = "change",
        gain = "loss",
        loss = "gain"
    )
    expect_identical(
        as.character(m1$category),
        unname(mirror[as.character(m0$category)])
    )
    expect_equal(m1$pGain, m0$pLoss, tolerance = 1e-6)
    expect_equal(m1$pLoss, m0$pGain, tolerance = 1e-6)
    for (v in c(
        "pArrhythmic",
        "pSame",
        "pChange",
        "l2Shrunk",
        "lfsrMin",
        "pRhythm"
    )) {
        expect_equal(m1[[v]], m0[[v]], tolerance = 1e-6)
    }
    p <- as.matrix(as.data.frame(m0)[, c(
        "pArrhythmic",
        "pSame",
        "pGain",
        "pLoss",
        "pChange"
    )])
    expect_equal(unname(rowSums(p)), rep(1, nrow(p)), tolerance = 1e-8)
})
