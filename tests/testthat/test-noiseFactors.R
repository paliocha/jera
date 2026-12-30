## The noise of a group with repeated individuals (#226): the factors of
## `groupVariance` come from the residuals around the individuals' own
## curves, so that the variance between the individuals of a group stays
## in the random part (`random$groupFactors`).

## n individuals per group at nT times, each with a curve of its own
## (level and first harmonic, SD sdInd per group). counts = FALSE: values
## on the log scale with noise SD sdNoise per group; counts = TRUE:
## negative binomial counts with the dispersion 1 / size per group.
noiseSE <- function(
    n = c(3, 6),
    sdInd = c(0.3, 0.3),
    sdNoise = c(0.3, 0.3),
    size = c(20, 20),
    counts = FALSE,
    nf = 300,
    nT = c(12, 12),
    seed = 1
) {
    set.seed(seed)
    gI <- rep(seq_along(n), n)
    tt <- lapply(nT, \(k) seq(0, 24 - 24 / k, length.out = k))
    D <- lapply(tt, \(x) cbind(1, cos(2 * pi * x / 24), sin(2 * pi * x / 24)))
    mu <- cbind(
        stats::runif(nf, 6, 9),
        matrix(stats::rnorm(2 * nf, 0, 0.4), nf)
    )
    eta <- do.call(
        cbind,
        lapply(seq_along(gI), \(i) {
            u <- matrix(stats::rnorm(3 * nf, 0, sdInd[gI[i]]), nf)
            (mu + u) %*% t(D[[gI[i]]])
        })
    )
    gS <- rep(gI, nT[gI])
    y <- if (counts) {
        matrix(
            stats::rnbinom(
                length(eta),
                mu = 2^eta,
                size = rep(size[gS], each = nf)
            ),
            nf
        )
    } else {
        eta + stats::rnorm(length(eta), 0, rep(sdNoise[gS], each = nf))
    }
    dimnames(y) <- list(paste0("f", seq_len(nf)), paste0("s", seq_len(ncol(y))))
    SummarizedExperiment::SummarizedExperiment(
        list(y = y),
        colData = S4Vectors::DataFrame(
            time = unlist(tt[gI]),
            group = LETTERS[gS],
            individual = rep(paste0("i", seq_along(gI)), nT[gI])
        )
    )
}
## the design of an individual's curve: level and first harmonic
ownD <- function(t) cbind(1, cos(2 * pi * t / 24), sin(2 * pi * t / 24))
fitNoise <- function(se, engine = "limma", ...) {
    suppressMessages(suppressWarnings(compareCurves(
        se,
        individual = "individual",
        engine = engine,
        method = "test",
        basis = timeBasis("fourier", K = 1, period = 24),
        ...
    )))
}
ratioAB <- function(f) f[["A"]] / f[["B"]]

test_that("individuals that vary more in one group leave its noise factor alone", {
    ## the variance between the individuals of A is 4 times that of B, the
    ## noise is equal. Around the group curves the noise factors A over B
    ## were 2.1 (limma) and 2.2 (edgeR) here
    se <- noiseSE(sdInd = c(0.6, 0.3))
    md <- S4Vectors::metadata(fitNoise(se))
    expect_equal(ratioAB(md$groupFactors), 1, tolerance = 0.1)
    expect_equal(ratioAB(md$random$groupFactors), 4, tolerance = 0.25)
    sc <- noiseSE(sdInd = c(0.6, 0.3), counts = TRUE)
    mc <- S4Vectors::metadata(fitNoise(sc, "edgeR"))
    expect_equal(ratioAB(mc$groupFactors), 1, tolerance = 0.1)
    expect_gt(ratioAB(mc$random$groupFactors), 2.5)
})

test_that("unequal noise with equal individuals gives the noise ratio back", {
    ## limma::arrayWeights() has a prior of equal factors worth 10
    ## features: 3.6 of a true 4 with 300 features
    se <- noiseSE(sdNoise = c(0.6, 0.3))
    md <- S4Vectors::metadata(fitNoise(se))
    expect_equal(ratioAB(md$groupFactors), 4, tolerance = 0.15)
    expect_equal(ratioAB(md$random$groupFactors), 1, tolerance = 0.25)
    ## counts: the dispersions 1 / 5 and 1 / 20
    sc <- noiseSE(size = c(5, 20), counts = TRUE)
    mc <- S4Vectors::metadata(fitNoise(sc, "edgeR"))
    expect_equal(ratioAB(mc$groupFactors), 4, tolerance = 0.15)
    expect_equal(ratioAB(mc$random$groupFactors), 1, tolerance = 0.35)
})

test_that("the limma factors are those of arrayWeights around the individuals' curves", {
    se <- noiseSE(sdInd = c(0.6, 0.3), sdNoise = c(0.45, 0.3))
    md <- S4Vectors::metadata(fitNoise(se))
    id <- factor(se$individual)
    D <- ownD(se$time)
    Xo <- do.call(cbind, lapply(levels(id), \(i) D * (id == i)))
    w <- limma::arrayWeights(
        SummarizedExperiment::assay(se),
        Xo,
        var.group = factor(se$group)
    )
    expect_equal(
        unname(md$groupFactors),
        1 / unname(w[match(c("A", "B"), se$group)]),
        tolerance = 1e-8
    )
    ## a random level per individual: the curves of the groups stay
    ## beside the levels
    ml <- S4Vectors::metadata(fitNoise(se, individualEffect = "level"))
    B <- se$group == "B"
    wl <- limma::arrayWeights(
        SummarizedExperiment::assay(se),
        cbind(
            stats::model.matrix(~ 0 + id),
            D[, -1] * !B,
            D[, -1] * B
        ),
        var.group = factor(se$group)
    )
    expect_equal(
        unname(ml$groupFactors),
        1 / unname(wl[match(c("A", "B"), se$group)]),
        tolerance = 1e-8
    )
    ## a batch column stays beside the individuals' curves
    se$run <- rep_len(c("r1", "r2"), ncol(se))
    mb <- S4Vectors::metadata(fitNoise(se, batch = "run"))
    wb <- limma::arrayWeights(
        SummarizedExperiment::assay(se),
        cbind(Xo, se$run == "r2"),
        var.group = factor(se$group)
    )
    expect_equal(
        unname(mb$groupFactors),
        1 / unname(wb[match(c("A", "B"), se$group)]),
        tolerance = 1e-8
    )
})

test_that("the fits around the individuals' curves are those of one fit of all curves", {
    ## .noiseFit() fits the individuals one at a time; without columns
    ## beside the curves that is the fit of the design with all of them
    sc <- noiseSE(sdInd = c(0.6, 0.3), counts = TRUE, nf = 60)
    y <- SummarizedExperiment::assay(sc)
    id <- factor(sc$individual)
    D <- ownD(sc$time)
    X <- cbind(1, sc$group == "B", D[, -1])
    d <- edgeR::normLibSizes(edgeR::DGEList(y))
    qf <- edgeR::glmQLFit(d, X)
    own <- .ownCurves(X, id, D, "curve", NULL)
    expect_identical(own$nuis, integer(0))
    nf <- .noiseFit(qf, d, y, X, own, 1L)
    Xo <- .ownDesign(D, id, X[, integer(0)])
    expect_identical(dim(Xo), c(ncol(y), 27L))
    disp <- qf$dispersion / (qf$average.ql.dispersion %||% 1)
    full <- edgeR::glmFit(d, Xo, dispersion = disp)
    expect_equal(nf$mu, unname(full$fitted.values), tolerance = 1e-5)
    expect_equal(
        nf$h,
        unname(.nbLeverage(Xo, full$fitted.values, disp)),
        tolerance = 1e-5
    )
    ## without individuals: the fit itself
    n0 <- .noiseFit(qf, d, y, X, NULL, 1L)
    expect_identical(n0$mu, qf$fitted.values)
    expect_identical(n0$h, .nbLeverage(X, qf$fitted.values, disp))
})

test_that("the leverages are those of the design with all curves and the columns beside them", {
    sc <- noiseSE(sdInd = c(0.6, 0.3), counts = TRUE, nf = 60)
    y <- SummarizedExperiment::assay(sc)
    id <- factor(sc$individual)
    D <- ownD(sc$time)
    d <- edgeR::normLibSizes(edgeR::DGEList(y))
    full <- function(X, own) {
        qf <- edgeR::glmQLFit(d, X)
        nf <- .noiseFit(qf, d, y, X, own, 1L)
        disp <- qf$dispersion / (qf$average.ql.dispersion %||% 1)
        Xo <- .ownDesign(own$D, own$id, X[, own$nuis, drop = FALSE])
        list(nf = nf, h = unname(.nbLeverage(Xo, nf$mu, disp)), Xo = Xo)
    }
    ## two batch columns beside the curves; the second is one individual,
    ## which its own curve spans
    X <- cbind(
        1,
        sc$group == "B",
        D[, -1],
        batchrun = rep_len(0:1, ncol(y)),
        batchone = as.numeric(id == "i2")
    )
    own <- .ownCurves(X, id, D, "curve", NULL)
    expect_identical(own$nuis, 5:6)
    f <- full(X, own)
    expect_identical(attr(f$Xo, "beside"), 1L)
    expect_equal(f$nf$h, f$h, tolerance = 1e-8)
    ## the fitted means of an individual: its own curve, with the batch
    ## columns at the coefficients of the fit as an offset
    qf <- edgeR::glmQLFit(d, X)
    s1 <- which(id == "i1")
    byHand <- function(cols) {
        edgeR::glmFit(
            y[, s1],
            D[s1, ],
            dispersion = qf$dispersion / (qf$average.ql.dispersion %||% 1),
            offset = matrix(edgeR::getOffset(d)[s1], 60, 12, byrow = TRUE) +
                qf$coefficients[, cols, drop = FALSE] %*% t(X[s1, cols])
        )$fitted.values
    }
    expect_equal(f$nf$mu[, s1], unname(byHand(5:6)), tolerance = 1e-8)
    expect_gt(max(abs(log(f$nf$mu[, s1] / byHand(integer(0))))), 1e-3)
    ## an individual without counts of a feature has no leverage there,
    ## and the others keep theirs
    y0 <- y
    y0[1, s1] <- 0L
    d0 <- edgeR::normLibSizes(edgeR::DGEList(y0))
    n0 <- .noiseFit(edgeR::glmQLFit(d0, X), d0, y0, X, own, 1L)
    expect_true(all(is.na(n0$h[1, s1])))
    expect_true(all(is.finite(n0$h[1, -s1])))
    expect_true(all(is.finite(n0$h[-1, ])))
    expect_equal(sum(n0$h[1, -s1]), 25, tolerance = 1e-8)
    ## the curve of 27 coefficients alone has smaller leverages
    expect_equal(rowSums(f$h), rep(28, 60), tolerance = 1e-8)
    ## a random level: the curves of the groups are beside the levels
    X1 <- cbind(1, sc$group == "B", D[, -1])
    own1 <- list(id = id, D = D[, 1, drop = FALSE], nuis = 3:4)
    f1 <- full(X1, own1)
    expect_equal(f1$nf$h, f1$h, tolerance = 1e-8)
    expect_equal(rowSums(f1$h), rep(11, 60), tolerance = 1e-8)
    ## with a curve per group beside the levels, a feature without counts
    ## in B keeps the leverages of the curve of A: 3 levels and 2
    ## coefficients over the libraries of A
    gB <- sc$group == "B"
    X2 <- cbind(1, gB, D[, -1] * !gB, D[, -1] * gB)
    own2 <- list(id = id, D = D[, 1, drop = FALSE], nuis = 3:6)
    yB <- y
    yB[1, gB] <- 0L
    dB <- edgeR::normLibSizes(edgeR::DGEList(yB))
    nB <- .noiseFit(edgeR::glmQLFit(dB, X2), dB, yB, X2, own2, 1L)
    expect_true(all(is.na(nB$h[1, gB])))
    expect_equal(sum(nB$h[1, !gB]), 5, tolerance = 1e-8)
    expect_equal(rowSums(nB$h[-1, ]), rep(13, 59), tolerance = 1e-8)
    ## nor do the leverages depend on the units of a column (to the
    ## convergence of the two fits)
    X3 <- X2
    X3[, 3:4] <- X3[, 3:4] * 1e-6
    n3 <- .noiseFit(edgeR::glmQLFit(dB, X3), dB, yB, X3, own2, 1L)
    expect_equal(n3$h, nB$h, tolerance = 0.01)
    expect_equal(rowSums(n3$h[-1, ]), rep(13, 59), tolerance = 1e-8)
    ## a library that is alone at its time in a curve of three
    ## coefficients over three distinct times leaves no residual: the first
    ## individual sampled at 0, 0, 8 and 16 h
    keep <- c(1:4, which(id != "i1"))
    tt <- replace(sc$time[keep], 1:4, c(0, 0, 8, 16))
    D4 <- ownD(tt)
    id4 <- id[keep]
    X4 <- cbind(1, sc$group[keep] == "B", D4[, -1])
    d4 <- edgeR::normLibSizes(edgeR::DGEList(y[, keep]))
    q4 <- edgeR::glmQLFit(d4, X4)
    n4 <- .noiseFit(
        q4,
        d4,
        y[, keep],
        X4,
        .ownCurves(X4, id4, D4, "curve", NULL),
        1L
    )
    expect_true(all(is.na(n4$h[, 3:4])))
    expect_true(all(is.finite(n4$h[, -(3:4)])))
    expect_equal(rowSums(n4$h[, 1:2]), rep(1, 60), tolerance = 1e-8)
})

test_that("a group without a residual around its individuals' curves has the noise of the others", {
    ## the individuals of A at 3 times each: a curve of 3 coefficients
    ## leaves nothing
    for (e in c("limma", "edgeR")) {
        se <- noiseSE(n = c(3, 3), nT = c(3, 12), counts = e == "edgeR")
        md <- S4Vectors::metadata(fitNoise(se, e))
        expect_equal(ratioAB(md$groupFactors), 1, tolerance = 1e-8, info = e)
        expect_true(all(is.finite(md$random$groupFactors)), info = e)
    }
    expect_identical(.groupDispersion(c(NA, NaN), c(1, 2)), NA_real_)
    ## of the others: with three groups, the geometric mean of the two
    ## that have residuals, not the factor 1 of the first
    for (e in c("limma", "edgeR")) {
        se <- noiseSE(
            n = c(3, 3, 3),
            sdInd = rep(0.3, 3),
            sdNoise = c(0.3, 0.6, 0.3),
            size = c(20, 5, 20),
            nT = c(3, 12, 12),
            counts = e == "edgeR"
        )
        f <- S4Vectors::metadata(fitNoise(se, e))$groupFactors
        expect_gt(f[["B"]] / f[["C"]], 2.5)
        expect_equal(
            log(f[["A"]]),
            mean(log(f[c("B", "C")])),
            tolerance = 1e-6,
            info = e
        )
        ## and the factors of limma keep the geometric mean 1 over the
        ## libraries (those of edgeR are dispersions)
        if (e == "limma") {
            expect_equal(sum(table(se$group) * log(f)), 0, tolerance = 1e-8)
        }
    }
})

test_that("rotationSets() whitens by the noise and the individuals of each group", {
    se <- noiseSE(sdInd = c(0.6, 0.3), sdNoise = c(0.45, 0.3))
    res <- fitNoise(se)
    md <- S4Vectors::metadata(res)
    Wh <- .rsWhiten(md, md$logNorm, md$design)
    V <- solve(Wh %*% Wh)
    D <- cbind(1, .evalBasis(md$basis, md$time) %*% .centredGram(md$basis)$Ghi)
    ## the block of an individual: its noise times the identity plus the
    ## individuals' part D Sigma0 D'
    parts <- vapply(
        c(A = "i1", B = "i4"),
        \(i) {
            s <- which(md$individual == i)
            P <- D[s, ] %*% md$random$Sigma0 %*% t(D[s, ])
            stats::coef(stats::lm.fit(cbind(c(diag(12)), c(P)), c(V[s, s])))
        },
        numeric(2)
    )
    expect_equal(
        parts[1, "A"] / parts[1, "B"],
        ratioAB(md$groupFactors),
        tolerance = 1e-6
    )
    expect_equal(
        parts[2, "A"] / parts[2, "B"],
        ratioAB(md$random$groupFactors),
        tolerance = 1e-6
    )
    ## and their sizes: the noise factor of the group, and the factor of
    ## its individuals at the median ratio of tau2 to s2
    expect_equal(parts[1, ], md$groupFactors, tolerance = 1e-6)
    expect_equal(
        parts[2, ],
        stats::median(md$random$tau2 / md$random$s2) * md$random$groupFactors,
        tolerance = 1e-6
    )
    ## no covariance between individuals
    expect_equal(max(abs(V[md$individual == "i1", md$individual == "i4"])), 0)
    ## a fit saved before `effect` was stored is a fit of curves
    old <- md
    old$random$effect <- NULL
    expect_identical(.rsWhiten(old, md$logNorm, md$design), Wh)
    expect_gt(ratioAB(md$groupFactors), 1.8)
    expect_gt(ratioAB(md$random$groupFactors), 2.5)
})
