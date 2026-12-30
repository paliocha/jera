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

## The statistics of the other individuals of the group of individual a
## (ik: the individuals of the group) around their own curve, feature by
## feature: the mean of their curves weighted by their information, and
## the covariance of a curve around it. Medians over the others of the
## level and of the shape statistic.
othersByHand <- function(rd, a, ik) {
    oth <- setdiff(ik, a)
    J <- dim(rd$coef)[1]
    st <- vapply(
        oth,
        \(l) {
            q <- vapply(
                seq_len(J),
                \(j) {
                    A <- lapply(oth, \(o) solve(rd$cov[j, o, , ]))
                    C <- solve(Reduce(`+`, A))
                    Ab <- Map(\(Ao, o) Ao %*% rd$coef[j, o, ], A, oth)
                    d <- rd$coef[j, l, ] - C %*% Reduce(`+`, Ab)
                    S <- (rd$cov[j, l, , ] - C) * rd$s2[j]
                    c(d[1]^2 / S[1, 1], d[-1] %*% solve(S[-1, -1], d[-1]))
                },
                numeric(2)
            )
            c(
                stats::median(q[1, ]) / stats::qchisq(0.5, 1),
                stats::median(q[2, ]) / stats::qchisq(0.5, 2)
            )
        },
        numeric(2)
    )
    apply(st, 1, stats::median)
}

test_that("a group whose individuals vary more is not a group of atypical individuals", {
    ## each individual is compared with the others of its group. Against
    ## the individuals of both groups all three of A stood out here (ratios
    ## 2.7 to 4.8)
    se <- noiseSE(sdInd = c(0.6, 0.3))
    expect_no_warning(
        res <- compareCurves(
            se,
            individual = "individual",
            engine = "limma",
            method = "test",
            basis = timeBasis("fourier", K = 1, period = 24)
        ),
        message = "stand out"
    )
    md <- S4Vectors::metadata(res)
    o <- md$outlierIndividuals
    expect_false(any(o$flagged))
    expect_lt(max(o$levelRatio, o$shapeRatio), 2)
    all3 <- vapply(1:3, \(i) o$level[i] / stats::median(o$level[-i]), 1)
    expect_gt(min(all3), 2.5)
    ## the ratios by hand, for an individual of each group
    for (a in c(1L, 5L)) {
        ik <- which(md$random$group == md$random$group[a])
        expect_equal(
            c(o$levelRatio[a], o$shapeRatio[a]),
            c(o$level[a], o$shape[a]) / othersByHand(md$random, a, ik),
            tolerance = 1e-8
        )
    }
})

test_that("an atypical individual of a group of three is flagged alone", {
    ## a shift of the level in half of the features of one individual of A
    ## pulls the curve of its group: around that curve the other two
    ## deviate as well and the ratio to them is 3.3; around their own curve
    ## they do not, and it is 8.5
    planted <- function(column, size = 0.5) {
        se <- noiseSE(sdInd = c(0.1, 0.1), n = c(3, 3))
        y <- SummarizedExperiment::assay(se)
        hit <- seq_len(nrow(y)) %% 2 == 0
        i2 <- se$individual == "i2"
        y[hit, i2] <- y[hit, i2] +
            rep(size * ownD(se$time[i2])[, column], each = sum(hit))
        SummarizedExperiment::assay(se) <- y
        se
    }
    expect_warning(
        res <- compareCurves(
            planted(1),
            individual = "individual",
            engine = "limma",
            method = "test",
            basis = timeBasis("fourier", K = 1, period = 24)
        ),
        "individuals i2 stand out from the other individuals of their group"
    )
    o <- S4Vectors::metadata(res)$outlierIndividuals
    expect_identical(o$individual[o$flagged], "i2")
    expect_gt(o$levelRatio[2], 5)
    expect_lt(max(o$levelRatio[-2], o$shapeRatio), 1.5)
    with <- o$level[2] / stats::median(o$level[c(1, 3)])
    expect_lt(with, o$levelRatio[2] / 2)
    ## a shift of the first harmonic at an unchanged level: the shape
    md <- S4Vectors::metadata(fitNoise(planted(2, 0.8)))
    o <- md$outlierIndividuals
    expect_identical(o$individual[o$flagged], "i2")
    expect_gt(o$shapeRatio[2], 4)
    expect_lt(max(o$shapeRatio[-2], o$levelRatio), 1.5)
    expect_equal(
        c(o$levelRatio[2], o$shapeRatio[2]),
        c(o$level[2], o$shape[2]) / othersByHand(md$random, 2L, 1:3),
        tolerance = 1e-8
    )
})

test_that("individuals with unequal numbers of samples are centred by their information", {
    ## A: one individual at 24 times and two at 6, the first with a shift
    ## of the level in half of the features. The curve of the group is
    ## then mostly that of the first; the others are judged around their
    ## own mean, each weighted by its information
    se <- noiseSE(sdInd = c(0.1, 0.1), n = c(3, 3), nT = c(24, 12), nf = 120)
    se <- se[, !(se$individual %in% c("i2", "i3")) | se$time %% 4 == 0]
    expect_identical(as.vector(table(se$individual)[1:3]), c(24L, 6L, 6L))
    y <- SummarizedExperiment::assay(se)
    hit <- seq_len(nrow(y)) %% 2 == 0
    y[hit, se$individual == "i1"] <- y[hit, se$individual == "i1"] + 0.5
    SummarizedExperiment::assay(se) <- y
    md <- S4Vectors::metadata(fitNoise(se))
    o <- md$outlierIndividuals
    expect_identical(o$individual[o$flagged], "i1")
    for (a in 1:3) {
        expect_equal(
            c(o$levelRatio[a], o$shapeRatio[a]),
            c(o$level[a], o$shape[a]) / othersByHand(md$random, a, 1:3),
            tolerance = 1e-8
        )
    }
    ## the others of i2 are i1 (24 times) and i3 (6): not their plain mean
    rd <- md$random
    plain <- rd$coef[, 3, 1] - rowMeans(rd$coef[, c(1, 3), 1])
    C <- vapply(
        seq_len(nrow(y)),
        \(j) solve(solve(rd$cov[j, 1, , ]) + solve(rd$cov[j, 3, , ]))[1, 1],
        1
    )
    lev <- stats::median(plain^2 / ((rd$cov[, 3, 1, 1] - C) * rd$s2)) /
        stats::qchisq(0.5, 1)
    expect_gt(abs(log(o$level[2] / lev / o$levelRatio[2])), 0.1)
    ## under noise alone the statistics are near 1 for the individual with
    ## 24 times as for those with 6 (with the factor 1 - 1 / 3 of equal
    ## individuals: 0.5 and 1.3)
    se0 <- noiseSE(sdInd = c(0, 0), n = c(3, 3), nT = c(24, 12), nf = 400)
    se0 <- se0[, !(se0$individual %in% c("i2", "i3")) | se0$time %% 4 == 0]
    o0 <- S4Vectors::metadata(fitNoise(se0))$outlierIndividuals
    expect_lt(max(abs(log(c(o0$level[1:3], o0$shape[1:3])))), 0.25)
})
