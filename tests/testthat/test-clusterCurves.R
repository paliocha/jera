test_that("heteroscedastic clusters are recovered better than by k-means", {
    f <- fakeFit(600, shapes, c(0.4, 0.3, 0.3), sdrange = c(0.05, 1))
    set.seed(1)
    cl <- clusterCurves(f$res, K = 2:5, flat = FALSE, nstart = 2)
    md <- S4Vectors::metadata(cl)
    expect_equal(nlevels(cl$cluster), 3L)
    expect_equal(md$criteria$Keff[which.min(md$criteria$BIC)], 3L)
    ## numbered around the cycle by the peak time of the mean curve
    pk <- md$grid[max.col(t(md$meanCurve))]
    expect_identical(
        .peakOrder(pk, S4Vectors::metadata(f$res)$basis),
        seq_along(pk)
    )
    ## a fit with names of features: no 'rowNumbers'; one of an input
    ## without row names passes it on
    expect_null(md$rowNumbers)
    rn <- f$res
    S4Vectors::metadata(rn)$rowNumbers <- TRUE
    set.seed(1)
    cn <- clusterCurves(rn, K = 3, flat = FALSE, nstart = 1)
    expect_true(S4Vectors::metadata(cn)$rowNumbers)
    expect_identical(
        setdiff(names(S4Vectors::metadata(cn)), names(md)),
        "rowNumbers"
    )
    expect_equal(unname(rowSums(cl$prob)), rep(1, nrow(cl)))
    ## k-means on the curve coordinates, plain and scaled to unit norm
    gr <- .centredGram(S4Vectors::metadata(f$res)$basis)
    Z <- .curveCoords(S4Vectors::metadata(f$res), gr$Gh, 7:10)$Z
    set.seed(2)
    km <- kmeans(Z, 3, nstart = 5)$cluster
    kn <- kmeans(Z / sqrt(rowSums(Z^2)), 3, nstart = 5)$cluster
    a <- ari(f$truth, cl$cluster)
    expect_gt(a, 0.9)
    expect_gt(a, ari(f$truth, km) + 0.1)
    expect_gt(a, ari(f$truth, kn) + 0.1)
    ## mean curves and the lists for enrichment
    expect_equal(dim(md$meanCurve), c(96L, 3L))
    expect_true(all(md$lower <= md$meanCurve & md$meanCurve <= md$upper))
    expect_equal(length(md$universe), 600L)
    expect_true(all(unlist(md$members) %in% md$universe))
})

test_that("results are reproducible and do not depend on the number of threads", {
    f <- fakeFit(300, shapes, c(0.4, 0.3, 0.3), seed = 3)
    run <- function(...) {
        set.seed(5)
        clusterCurves(f$res, K = 3, nstart = 1, ...)
    }
    a <- run()
    expect_identical(a, run())
    ## only the number of workers is read: no cluster is started
    two <- BiocParallel::SnowParam(2)
    b <- run(BPPARAM = two)
    expect_identical(a$prob, b$prob)
    expect_identical(
        S4Vectors::metadata(a)$centers,
        S4Vectors::metadata(b)$centers
    )
})

test_that("a single cloud is one cluster and zero curves go to cluster 0", {
    f <- fakeFit(500, shapes[, 1, drop = FALSE], 1, seed = 4)
    set.seed(1)
    cl <- clusterCurves(f$res, K = 1:4, flat = FALSE, nstart = 2)
    expect_equal(nlevels(cl$cluster), 1L)
    ## half of the features have a zero curve
    g <- fakeFit(
        600,
        cbind(shapes[, 2], 0 * shapes[, 1]),
        c(0.5, 0.5),
        seed = 6
    )
    set.seed(1)
    cl <- clusterCurves(g$res, K = 1, flat = TRUE, nstart = 1)
    expect_gt(mean(cl$cluster[g$truth == 2] %in% "0"), 0.8)
    expect_lt(mean(cl$cluster[g$truth == 1] %in% "0"), 0.1)
})

test_that("clusterCurves runs on compareCurves output", {
    set.seed(1)
    res <- suppressMessages(compareCurves(simulateCurves(300)))
    cl <- clusterCurves(res, K = 2, nstart = 1)
    expect_equal(nrow(cl), sum(res$category %in% c("change", "gain", "loss")))
    expect_s4_class(cl, "DataFrame")
    ## band = "features": pointwise bands with normal quantiles
    hw <- function(level) {
        set.seed(2)
        m <- S4Vectors::metadata(clusterCurves(
            res,
            K = 2,
            nstart = 1,
            level = level,
            band = "features"
        ))
        m$upper - m$meanCurve
    }
    expect_equal(hw(0.95) / hw(0.5), 0 * hw(0.5) + qnorm(0.975) / qnorm(0.75))
})

test_that("shape = TRUE recovers shapes across amplitudes, shape = FALSE does not", {
    sh <- cbind(
        shapes[, 2],
        shapes[, 2] + 0.5 * shapes[, 3],
        shapes[, 2] - 0.5 * shapes[, 3]
    )
    f <- fakeFit(900, sh, c(0.4, 0.3, 0.3), sdrange = c(0.03, 0.3), amp = 1)
    set.seed(1)
    a <- clusterCurves(f$res, K = 2:5, shape = TRUE, nstart = 2)
    set.seed(1)
    b <- clusterCurves(f$res, K = 3, flat = FALSE, nstart = 2)
    md <- S4Vectors::metadata(a)
    g <- a$cluster %in% "0" # curves too small to have a direction
    expect_gt(mean(g), 0.05)
    expect_lt(mean(g), 0.4)
    expect_equal(nlevels(a$cluster), 4L)
    expect_gt(ari(f$truth[!g], droplevels(a$cluster[!g])), 0.8)
    nb <- !is.na(b$cluster)
    expect_lt(ari(f$truth[nb], b$cluster[nb]), 0.5)
    ## unit-norm mean curves
    expect_equal(unname(colMeans(md$meanCurve^2)), rep(1, 3), tolerance = 0.02)
    expect_equal(length(md$universe), 900L)
})

test_that("misfit flags curves that no cluster explains and is conservative otherwise", {
    ## a fourth shape on 5 of 800 features: too few for a cluster of its own
    f <- fakeFit(
        800,
        cbind(shapes, c(0, 1, 0, -1)),
        c(0.4, 0.3, 0.3, 0.005),
        sdrange = c(0.03, 0.6),
        seed = 2
    )
    set.seed(1)
    cl <- clusterCurves(f$res, K = 2:5, flat = FALSE, nstart = 2)
    expect_equal(nlevels(cl$cluster), 3L)
    orph <- f$truth == 4
    expect_equal(sum(orph), 5L)
    expect_lt(stats::median(cl$pMisfit[orph]), 0.01)
    expect_lte(mean(cl$pMisfit[!orph] < 0.05), 0.05)
    ## the distance of one curve, by hand
    md <- S4Vectors::metadata(cl)
    gr <- .centredGram(S4Vectors::metadata(f$res)$basis)
    ev <- eigen(gr$G, symmetric = TRUE)
    GE <- gr$Gh %*%
        ev$vectors[, ev$values > 1e-10 * max(ev$values), drop = FALSE]
    cc <- .curveCoords(S4Vectors::metadata(f$res), rbind(-GE, GE), c(3:6, 7:10))
    j <- which(!is.na(cl$cluster))[1]
    k <- as.character(cl$cluster[j])
    ## (from the centre of the mixture, which `centers` is up to the
    ## convergence of the fit where the covariances are known)
    expect_equal(
        cl$misfit[j],
        stats::mahalanobis(
            cc$Z[j, ],
            md$centers[k, ],
            md$cov[,, k] + cc$V[,, j]
        ),
        tolerance = 1e-4
    )
})

test_that("misfit uses the flat component and skips gated curves", {
    f <- fakeFit(300, shapes, c(0.4, 0.3, 0.3), seed = 3)
    set.seed(2)
    a <- clusterCurves(f$res, K = 2:4, flat = TRUE, nstart = 1)
    expect_false(anyNA(a$misfit))
    expect_true(all(a$pMisfit >= 0 & a$pMisfit <= 1))
    set.seed(2)
    b <- clusterCurves(f$res, K = 2:4, shape = TRUE, nstart = 1)
    expect_identical(is.na(b$misfit), b$cluster %in% "0")
})

test_that("a B-spline basis whose time range does not hold 0 is clustered (#192)", {
    set.seed(192)
    se <- simulateCurves(200, times = seq(14, 58, by = 4))
    res <- compareCurves(
        se,
        basis = timeBasis("bspline", df = 4),
        method = "test"
    )
    cl <- clusterCurves(
        res,
        K = 2,
        features = res$category != "arrhythmic",
        nstart = 1
    )
    md <- S4Vectors::metadata(cl)
    expect_identical(colnames(md$coef), paste0("s", 1:4))
    expect_identical(range(md$grid), c(14, 58))
    ## the coefficients are those of the mean curves on the grid: the basis
    ## functions centred over the time range, as the curves are
    b <- S4Vectors::metadata(res)$basis
    cu <- sweep(jera:::.evalBasis(b, md$grid), 2, jera:::.centredGram(b)$m) %*%
        t(md$coef)
    expect_equal(unname(cu), unname(md$meanCurve), tolerance = 1e-10)
})

## Normal data for the bands of the mean curves (#132): two groups of n
## individuals, each sampled at 12 times; every individual has a deviation
## (level, cosine, sine), the same in all features (shared) or drawn per
## feature.
bandData <- function(J, n, shared) {
    tt <- rep(seq(0, 44, 4), 2 * n)
    ind <- rep(seq_len(2 * n), each = 12)
    g <- factor(rep(c("A", "B"), each = 12 * n))
    w <- 2 * pi * tt / 24
    B <- cbind(1, cos(w), sin(w))
    y <- 8 +
        runif(J, 0.5, 1.5) * cos(outer(-runif(J, 0, 2 * pi), w, "+")) +
        outer(runif(J, 0.5, 1.5), 0.5 * cos(w - 2.6) * (g == "B"))
    U <- array(rnorm(J * 2 * n * 3, 0, 0.25), c(J, 2 * n, 3))
    if (shared) {
        U[] <- rep(matrix(rnorm(2 * n * 3, 0, 0.25), 2 * n), each = J)
    }
    for (k in 1:3) {
        y <- y + U[, ind, k] * rep(B[, k], each = J)
    }
    y <- y + rnorm(length(y), 0, 0.2)
    dimnames(y) <- list(paste0("f", seq_len(J)), paste0("s", seq_along(tt)))
    SummarizedExperiment::SummarizedExperiment(
        list(expr = y),
        colData = S4Vectors::DataFrame(
            time = tt,
            group = g,
            individual = factor(ind)
        )
    )
}

## The band of band = "samples" written out feature by feature and unit by
## unit from lm.fit() residuals: lower and upper, and the degrees of
## freedom of cluster k (cl: clusterCurves() on the fit res).
bandByHand <- function(res, cl, level = 0.95, k = 1L) {
    md <- S4Vectors::metadata(res)
    mc <- S4Vectors::metadata(cl)
    gr <- jera:::.centredGram(md$basis)
    ev <- eigen(gr$G, symmetric = TRUE)
    E <- ev$vectors[, ev$values > 1e-10 * max(ev$values), drop = FALSE]
    Kb <- nrow(gr$G)
    GE <- gr$Gh %*% E
    R <- ncol(GE)
    M <- matrix(0, ncol(md$coef), R)
    iA <- 2 + seq_len(Kb)
    if (mc$curves != "B") {
        M[iA, ] <- if (mc$curves == "A") GE else -GE
    }
    if (mc$curves != "A") {
        M[iA + Kb, ] <- GE
    }
    ## the clustered features (with shape = TRUE not those of cluster 0)
    inC <- !is.na(cl$maxProb) & !(mc$shape & cl$prob[, 1] == 1)
    rows <- match(rownames(cl), rownames(res))[inC]
    Z <- md$coef[rows, ] %*% M
    ## the covariances as the fit gives them, without the inflation to the
    ## F test (#194)
    V <- aperm(jera:::.sandwich(md$vcov[rows, , ], t(M)), c(2, 3, 1))
    ## shape = TRUE: curve, covariance and residuals over the norm of the curve
    nrm <- if (mc$shape) sqrt(rowSums(Z^2)) else rep(1, length(rows))
    Z <- Z / nrm
    V <- V / rep(nrm^2, each = R^2)
    H <- sweep(jera:::.evalBasis(md$basis, mc$grid), 2, gr$m) %*% gr$Ghi %*% E
    X <- md$design
    XtXi <- solve(crossprod(X))
    e <- stats::lm.fit(X, t(md$logNorm[rows, ]))$residuals /
        rep(nrm, each = nrow(X))
    id <- if (is.null(md$individual)) {
        seq_len(nrow(X))
    } else {
        as.character(md$individual)
    }
    Tk <- mc$cov[,, k]
    ## as the mixture, without the features below a probability of 1e-8
    r <- cl$prob[inC, as.character(k)]
    r[r < 1e-8] <- 0
    W <- lapply(seq_along(rows), \(j) r[j] * solve(Tk + V[,, j]))
    Finv <- solve(Reduce(`+`, W))
    CT <- Finv %*%
        Reduce(
            `+`,
            lapply(seq_along(rows), \(j) W[[j]] %*% Tk %*% solve(Tk + V[,, j]))
        ) %*%
        Finv
    ## A_i X_i (X'X)^-1 M of every unit, stacked over the samples
    P <- matrix(0, nrow(X), R)
    D <- NULL
    for (i in unique(id)) {
        s <- which(id == i)
        Xi <- X[s, , drop = FALSE]
        ei <- eigen(diag(length(s)) - Xi %*% XtXi %*% t(Xi), symmetric = TRUE)
        ok <- ei$values > 1e-8
        A <- ei$vectors[, ok, drop = FALSE] %*%
            diag(1 / sqrt(ei$values[ok]), sum(ok)) %*%
            t(ei$vectors[, ok, drop = FALSE])
        P[s, ] <- A %*% Xi %*% XtXi %*% M
        psi <- lapply(seq_along(rows), \(j) {
            W[[j]] %*% crossprod(P[s, , drop = FALSE], e[s, j])
        })
        D <- rbind(D, drop(Finv %*% Reduce(`+`, psi)))
    }
    vT <- diag(H %*% CT %*% t(H))
    vI <- diag(H %*% crossprod(D) %*% t(H))
    ## Bell and McCaffrey: G = g' (I - H) g with g the block-diagonal matrix
    ## of the vectors g_i = A_i X_i (X'X)^-1 M H_t' of the units
    Q <- diag(nrow(X)) - X %*% XtXi %*% t(X)
    df <- vapply(
        seq_along(mc$grid),
        \(t) {
            g <- stats::model.matrix(~ 0 + factor(id, unique(id))) *
                drop(P %*% H[t, ])
            G <- t(g) %*% Q %*% g
            sum(diag(G))^2 / sum(G^2)
        },
        0
    )
    df <- (vT + vI)^2 / (vI^2 / df)
    hw <- stats::qt((1 + level) / 2, df) * sqrt(vT + vI)
    ## shape = TRUE: the band is scaled as the mean curve is, to unit norm
    if (mc$shape) {
        mu <- Finv %*%
            Reduce(`+`, lapply(seq_along(rows), \(j) W[[j]] %*% Z[j, ]))
        hw <- hw / sqrt(sum(mu^2))
    }
    list(
        lower = mc$meanCurve[, k] - hw,
        upper = mc$meanCurve[, k] + hw,
        df = df
    )
}

test_that("band = \"samples\" is the band from the residuals of the fit, written out (#132)", {
    one <- \(cl) {
        S4Vectors::metadata(cl)[c("lower", "upper", "bandDf")] |>
            lapply(drop) |>
            unname()
    }
    ## individuals sampled over the whole course (edgeR): the units are the
    ## individuals
    set.seed(132)
    se <- simulateCurves(120, nRep = 3, individualSD = 0.25)
    res <- suppressWarnings(suppressMessages(compareCurves(
        se,
        individual = "individual",
        method = "test"
    )))
    for (cv in c("difference", "A")) {
        cl <- clusterCurves(
            res,
            K = 1,
            curves = cv,
            features = !is.na(res$category),
            flat = FALSE,
            nstart = 1,
            level = 0.9
        )
        expect_equal(
            one(cl),
            unname(bandByHand(res, cl, 0.9)),
            tolerance = 1e-8
        )
        expect_identical(S4Vectors::metadata(cl)$band, c("1" = "samples"))
    }
    ## two clusters and the flat component: every feature enters every
    ## cluster with its probability, and the clusters are in their order
    set.seed(133)
    res <- suppressWarnings(suppressMessages(compareCurves(
        simulateCurves(150, nRep = 3),
        method = "test"
    )))
    cl <- clusterCurves(res, K = 2, nstart = 1)
    pr <- cl$prob[, c("1", "2")]
    expect_gt(sum(pr > 0.01 & pr < 0.99), 10)
    mc <- S4Vectors::metadata(cl)
    for (k in 1:2) {
        hand <- bandByHand(res, cl, k = k)
        expect_equal(
            list(mc$lower[, k], mc$upper[, k], mc$bandDf[, k]),
            unname(hand),
            tolerance = 1e-6
        )
    }
    ## units of one, two and three samples
    mix <- res
    n <- ncol(S4Vectors::metadata(res)$logNorm)
    S4Vectors::metadata(mix)$individual <- factor(paste(
        S4Vectors::metadata(res)$group,
        rep_len(c(1, 1, 2, 3, 3, 3, 4), n)
    ))
    cl <- clusterCurves(
        mix,
        K = 1,
        features = !is.na(res$category),
        flat = FALSE,
        nstart = 1
    )
    expect_equal(one(cl), unname(bandByHand(mix, cl)), tolerance = 1e-8)
    expect_false(isTRUE(all.equal(
        one(cl),
        one(clusterCurves(
            res,
            K = 1,
            features = !is.na(res$category),
            flat = FALSE,
            nstart = 1
        ))
    )))
    ## shape = TRUE: the residuals over the norm of the curve, the band
    ## scaled as the mean curve
    set.seed(135)
    res <- suppressWarnings(suppressMessages(compareCurves(
        bandData(100, 3, TRUE),
        individual = "individual",
        method = "test",
        engine = "limma",
        basis = timeBasis("fourier", K = 1, period = 24)
    )))
    cl <- clusterCurves(
        res,
        K = 1,
        curves = "A",
        features = 1:100,
        shape = TRUE,
        nstart = 1
    )
    expect_gt(sum(cl$cluster %in% "1"), 50)
    expect_equal(one(cl), unname(bandByHand(res, cl)), tolerance = 1e-8)
    ## a B-spline basis with times that start above 0 (limma), individuals
    se <- bandData(60, 3, TRUE)
    se$time <- se$time + 14
    res <- suppressWarnings(suppressMessages(compareCurves(
        se,
        individual = "individual",
        method = "test",
        engine = "limma",
        basis = timeBasis("bspline", df = 4)
    )))
    cl <- clusterCurves(res, K = 1, features = 1:60, flat = FALSE, nstart = 1)
    expect_equal(one(cl), unname(bandByHand(res, cl)), tolerance = 1e-8)
})

test_that("band = \"samples\" with one sample per individual: the units are the samples (#132)", {
    skip_if_not_installed("DESeq2")
    set.seed(134)
    se <- simulateCurves(80, nRep = 3)
    res <- suppressWarnings(suppressMessages(compareCurves(
        se,
        method = "test",
        engine = "DESeq2"
    )))
    expect_null(S4Vectors::metadata(res)$individual)
    cl <- clusterCurves(
        res,
        K = 1,
        curves = "B",
        features = !is.na(res$category),
        flat = FALSE,
        nstart = 1
    )
    mc <- S4Vectors::metadata(cl)
    expect_equal(
        list(mc$lower[, 1], mc$upper[, 1], mc$bandDf[, 1]),
        unname(bandByHand(res, cl)),
        tolerance = 1e-8
    )
    ## the same band when every sample is named as its own individual
    id <- res
    S4Vectors::metadata(id)$individual <- factor(colnames(se))
    expect_equal(
        S4Vectors::metadata(clusterCurves(
            id,
            K = 1,
            curves = "B",
            features = !is.na(res$category),
            flat = FALSE,
            nstart = 1
        )),
        mc
    )
})

test_that("band = \"features\" is the band from the information of the mixture (#132)", {
    set.seed(3)
    res <- suppressMessages(compareCurves(simulateCurves(300)))
    set.seed(4)
    cl <- clusterCurves(res, K = 2, nstart = 1, band = "features")
    set.seed(4)
    cs <- clusterCurves(res, K = 2, nstart = 1)
    md <- S4Vectors::metadata(res)
    mc <- S4Vectors::metadata(cl)
    ms <- S4Vectors::metadata(cs)
    ## the two calls differ in the band only
    differ <- c("lower", "upper", "band", "bandDf")
    expect_identical(as.data.frame(cl), as.data.frame(cs))
    expect_identical(
        mc[setdiff(names(mc), differ)],
        ms[setdiff(names(ms), differ)]
    )
    expect_identical(names(mc), names(ms))
    expect_identical(mc$band, c("1" = "features", "2" = "features"))
    expect_true(all(is.na(mc$bandDf)))
    expect_identical(dim(ms$bandDf), dim(ms$lower))
    expect_identical(ms$band, c("1" = "samples", "2" = "samples"))
    ## meanCurve -+ qnorm * sqrt(h' F^-1 h), F = sum_j r_jk (T_k + V_j)^-1
    gr <- jera:::.centredGram(md$basis)
    E <- eigen(gr$G, symmetric = TRUE)$vectors
    GE <- gr$Gh %*% E
    Kb <- nrow(gr$G)
    rows <- match(rownames(cl), rownames(res))
    cc <- jera:::.curveCoords(md, rbind(-GE, GE), 2 + seq_len(2 * Kb), rows)
    ## V_j as the fit gives it, without the inflation to the F test (#194)
    expect_false(is.null(md$df))
    V <- cc$V
    H <- sweep(jera:::.evalBasis(md$basis, mc$grid), 2, gr$m) %*% gr$Ghi %*% E
    for (k in 1:2) {
        r <- ifelse(cl$prob[, k + 1L] < 1e-8, 0, cl$prob[, k + 1L])
        Fk <- Reduce(
            `+`,
            lapply(seq_along(rows), \(j) r[j] * solve(mc$cov[,, k] + V[,, j]))
        )
        se <- sqrt(diag(H %*% solve(Fk) %*% t(H)))
        expect_equal(
            mc$upper[, k],
            mc$meanCurve[, k] + qnorm(0.975) * se,
            tolerance = 1e-8
        )
        expect_equal(
            mc$lower[, k],
            mc$meanCurve[, k] - qnorm(0.975) * se,
            tolerance = 1e-8
        )
    }
    expect_error(
        clusterCurves(res, K = 2, band = "individuals"),
        "should be one of"
    )
})

test_that("the band of the samples is wide where features share deviations and about that of the features where not (#132)", {
    fit <- \(n, shared) {
        suppressWarnings(suppressMessages(compareCurves(
            bandData(150, n, shared),
            individual = "individual",
            method = "test",
            engine = "limma",
            basis = timeBasis("fourier", K = 1, period = 24)
        )))
    }
    band <- \(res, ...) {
        S4Vectors::metadata(clusterCurves(
            res,
            K = 1,
            features = 1:150,
            flat = FALSE,
            nstart = 1,
            ...
        ))
    }
    ratio <- \(res, ...) {
        mean(band(res, ...)$upper - band(res, ...)$lower) /
            mean(
                band(res, band = "features", ...)$upper -
                    band(res, band = "features", ...)$lower
            )
    }
    ## three individuals per group share their deviations over the features:
    ## the band of "features" is several times too narrow (over eight seeds
    ## the ratio was 11 to 14 for the difference curve and 2.3 to 5.9 for
    ## the curve of a group, which has 2 degrees of freedom)
    set.seed(2)
    res <- fit(3, TRUE)
    expect_gt(ratio(res), 3)
    expect_gt(ratio(res, curves = "A"), 2)
    expect_gt(ratio(res, curves = "A", shape = TRUE), 2)
    ## a difference curve from 3 + 3 individuals has 4 degrees of freedom
    ## (a little more with the spread of the true curves taken as known),
    ## the curve of a group at least 2
    df <- band(res)$bandDf
    expect_true(all(df >= 4 & df < 4.5), info = toString(range(df)))
    ## (more at the times where the units differ little: the part taken
    ## as known then makes up the variance)
    df <- band(res, curves = "A")$bandDf
    expect_true(all(df >= 2) && min(df) < 2.5, info = toString(range(df)))
    ## six per group with deviations drawn per feature: about the band of
    ## "features" (0.81 to 1.15 over eight seeds for the difference curve)
    res <- fit(6, FALSE)
    r <- c(
        ratio(res),
        ratio(res, curves = "A"),
        ratio(res, curves = "A", shape = TRUE)
    )
    expect_true(all(r > 0.8 & r < 1.3), info = toString(round(r, 2)))
})

test_that("a cluster without the band of the samples gets that of the features, with a message (#132)", {
    set.seed(5)
    res <- suppressMessages(compareCurves(simulateCurves(300), method = "test"))
    ft <- res$category %in% c("change", "gain", "loss")
    set.seed(6)
    ref <- S4Vectors::metadata(clusterCurves(
        res,
        K = 2,
        features = ft,
        nstart = 1,
        band = "features"
    ))
    ## a missing value in logNorm of a clustered feature
    na <- res
    S4Vectors::metadata(na)$logNorm[which(ft)[1], 1] <- NA
    set.seed(6)
    expect_message(
        cl <- clusterCurves(na, K = 2, features = ft, nstart = 1),
        "2 of 2 clusters have no band from the samples \\(missing values",
        class = "jeraClusterBand"
    )
    expect_identical(S4Vectors::metadata(cl), ref)
    ## a design that is not that of the coefficients; one that is not of
    ## full rank; and a saturated one, square and of full rank (p of the
    ## samples, with linearly independent rows)
    X <- S4Vectors::metadata(res)$design
    keep <- qr(t(X))$pivot[seq_len(ncol(X))]
    none <- res
    S4Vectors::metadata(none)$logNorm <- NULL
    set.seed(6)
    expect_message(
        cl <- clusterCurves(none, K = 2, features = ft, nstart = 1),
        "no 'logNorm' and 'design'",
        class = "jeraClusterBand"
    )
    expect_identical(S4Vectors::metadata(cl), ref)
    cases <- list(
        list(X[, -1], NULL, "no 'logNorm' and 'design'"),
        list(cbind(X[, -1], X[, 2]), NULL, "no residual degrees of freedom"),
        list(X[keep, ], keep, "no residual degrees of freedom")
    )
    for (case in cases) {
        bad <- res
        S4Vectors::metadata(bad)$design <- case[[1]]
        if (!is.null(case[[2]])) {
            S4Vectors::metadata(bad)$logNorm <- S4Vectors::metadata(
                res
            )$logNorm[, case[[2]]]
        }
        set.seed(6)
        expect_message(
            cl <- clusterCurves(bad, K = 2, features = ft, nstart = 1),
            case[[3]],
            class = "jeraClusterBand"
        )
        expect_identical(S4Vectors::metadata(cl), ref)
    }
    ## none with band = "features" or where the band exists
    set.seed(6)
    expect_no_message(clusterCurves(
        res,
        K = 2,
        features = ft,
        nstart = 1,
        band = "features"
    ))
    expect_no_message(clusterCurves(res, K = 2, features = ft, nstart = 1))
})

test_that("one cluster without the band of the samples leaves the other with it (#132)", {
    ## two sets of features with opposite curves in group B: two clusters
    set.seed(8)
    se <- bandData(120, 3, FALSE)
    y <- SummarizedExperiment::assay(se)
    y[61:120, se$group == "B"] <- y[61:120, se$group == "B"] -
        4 *
            outer(
                rep(1, 60),
                0.5 * cos(2 * pi * se$time[se$group == "B"] / 24 - 2.6)
            )
    SummarizedExperiment::assay(se) <- y
    res <- suppressWarnings(suppressMessages(compareCurves(
        se,
        individual = "individual",
        method = "test",
        engine = "limma",
        basis = timeBasis("fourier", K = 1, period = 24)
    )))
    cl <- clusterCurves(res, K = 2, features = 1:120, flat = FALSE, nstart = 1)
    ms <- S4Vectors::metadata(cl)
    expect_identical(unname(ms$band), c("samples", "samples"))
    ## a feature that enters the information of one cluster only (its
    ## probability of the other is below 1e-8) loses a value
    only <- which(cl$prob[, 2] < 1e-8)
    expect_gt(length(only), 0)
    expect_gt(sum(cl$prob[, 1] >= 1e-8 & cl$prob[, 2] >= 1e-8), 0)
    na <- res
    S4Vectors::metadata(na)$logNorm[only[1], 3] <- NA
    expect_message(
        cn <- clusterCurves(
            na,
            K = 2,
            features = 1:120,
            flat = FALSE,
            nstart = 1
        ),
        "1 of 2 clusters have no band from the samples \\(missing values",
        class = "jeraClusterBand"
    )
    mn <- S4Vectors::metadata(cn)
    mf <- S4Vectors::metadata(clusterCurves(
        res,
        K = 2,
        features = 1:120,
        flat = FALSE,
        nstart = 1,
        band = "features"
    ))
    expect_identical(mn$band, c("1" = "features", "2" = "samples"))
    expect_identical(mn$lower[, 1], mf$lower[, 1])
    expect_identical(mn$upper[, 1], mf$upper[, 1])
    expect_true(all(is.na(mn$bandDf[, 1])))
    ## equal, not identical: with a missing value in a matrix R computes
    ## its products itself and not by the BLAS, and the residuals of the
    ## other features can differ in their last bit
    expect_equal(mn$lower[, 2], ms$lower[, 2], tolerance = 1e-12)
    expect_equal(mn$upper[, 2], ms$upper[, 2], tolerance = 1e-12)
    expect_equal(mn$bandDf[, 2], ms$bandDf[, 2], tolerance = 1e-12)
})

test_that("a group with one individual has no band of the samples; a design on another scale has (#132)", {
    ## one individual in group A, three in B: nothing says how individuals
    ## of A differ, so the difference and the curve of A fall back, and the
    ## curve of B keeps its band
    set.seed(9)
    se <- bandData(100, 3, TRUE)
    se <- se[, !se$individual %in% c("2", "3")]
    res <- suppressWarnings(suppressMessages(compareCurves(
        se,
        individual = "individual",
        method = "test",
        engine = "limma",
        basis = timeBasis("fourier", K = 1, period = 24)
    )))
    for (cv in c("difference", "A")) {
        expect_message(
            cl <- clusterCurves(
                res,
                K = 1,
                curves = cv,
                features = 1:100,
                flat = FALSE,
                nstart = 1
            ),
            "a unit that determines a part of the curve alone",
            class = "jeraClusterBand"
        )
        expect_identical(
            S4Vectors::metadata(cl),
            S4Vectors::metadata(clusterCurves(
                res,
                K = 1,
                curves = cv,
                features = 1:100,
                flat = FALSE,
                nstart = 1,
                band = "features"
            ))
        )
    }
    expect_no_message(
        cl <- clusterCurves(
            res,
            K = 1,
            curves = "B",
            features = 1:100,
            flat = FALSE,
            nstart = 1
        )
    )
    expect_identical(S4Vectors::metadata(cl)$band, c("1" = "samples"))
    ## samples as units. Group A with one sample at each of three times
    ## (leverage 1): no band of the samples, and no warning. Group A at 0,
    ## 0, 6, 12 and 12.001 h (the sample at 6 h has a leverage of
    ## 1 - 3e-8): the degrees of freedom are those of the matrix G written
    ## out, where the short forms of its traces cancel
    lev <- \(tA) {
        tt <- c(tA, rep(seq(0, 18, 6), 3))
        y <- 8 +
            outer(runif(60, 0.5, 1.5), cos(2 * pi * tt / 24 - 1)) +
            rnorm(60 * length(tt), 0, 0.2)
        dimnames(y) <- list(paste0("f", 1:60), paste0("s", seq_along(tt)))
        se <- SummarizedExperiment::SummarizedExperiment(
            list(expr = y),
            colData = S4Vectors::DataFrame(
                time = tt,
                group = factor(rep(c("A", "B"), c(length(tA), 12)))
            )
        )
        suppressWarnings(suppressMessages(compareCurves(
            se,
            method = "test",
            engine = "limma",
            basis = timeBasis("fourier", K = 1, period = 24)
        )))
    }
    res <- lev(c(0, 8, 16))
    expect_no_warning(expect_message(
        cl <- clusterCurves(
            res,
            K = 1,
            curves = "A",
            features = 1:60,
            flat = FALSE,
            nstart = 1
        ),
        "a unit that determines a part of the curve alone",
        class = "jeraClusterBand"
    ))
    expect_identical(S4Vectors::metadata(cl)$band, c("1" = "features"))
    res <- lev(c(0, 0, 6, 12, 12.001))
    for (cv in c("difference", "A")) {
        cl <- clusterCurves(
            res,
            K = 1,
            curves = cv,
            features = 1:60,
            flat = FALSE,
            nstart = 1
        )
        expect_identical(S4Vectors::metadata(cl)$band, c("1" = "samples"))
        expect_equal(
            S4Vectors::metadata(cl)$bandDf[, 1],
            bandByHand(res, cl)$df,
            tolerance = 1e-6
        )
    }
    ## times in milliseconds with a trend: the columns of the design differ
    ## by eight orders of magnitude, and the band is that of the hours
    set.seed(10)
    se <- bandData(100, 3, TRUE)
    fit <- \(se, period) {
        res <- suppressWarnings(suppressMessages(compareCurves(
            se,
            individual = "individual",
            method = "test",
            engine = "limma",
            trend = TRUE,
            basis = timeBasis("fourier", K = 1, period = period)
        )))
        S4Vectors::metadata(clusterCurves(
            res,
            K = 1,
            features = 1:100,
            flat = FALSE,
            nstart = 1
        ))
    }
    h <- fit(se, 24)
    se$time <- se$time * 3.6e6
    ms <- fit(se, 24 * 3.6e6)
    expect_identical(ms$band, c("1" = "samples"))
    expect_equal(
        ms[c("lower", "upper", "bandDf")],
        h[c("lower", "upper", "bandDf")],
        tolerance = 1e-6
    )
})

## The pieces of a clustering that the tests of the mean (#194) write out:
## the coordinates Z of the clustered curves, their covariances as the fit
## gives them (V, from metadata(res)$vcov) and inflated to the F test (Vi),
## the grid in coordinates (H) and the map from coordinates to coefficients.
meanPieces <- function(res, cl) {
    md <- S4Vectors::metadata(res)
    mc <- S4Vectors::metadata(cl)
    gr <- jera:::.centredGram(md$basis)
    ev <- eigen(gr$G, symmetric = TRUE)
    E <- ev$vectors[, ev$values > 1e-10 * max(ev$values), drop = FALSE]
    Kb <- nrow(gr$G)
    GE <- gr$Gh %*% E
    M <- matrix(0, ncol(md$coef), ncol(GE))
    iA <- 2 + seq_len(Kb)
    if (mc$curves != "B") {
        M[iA, ] <- if (mc$curves == "A") GE else -GE
    }
    if (mc$curves != "A") {
        M[iA + Kb, ] <- GE
    }
    inC <- !is.na(cl$maxProb) & !(mc$shape & cl$prob[, 1] == 1)
    rows <- match(rownames(cl), rownames(res))[inC]
    Z <- md$coef[rows, ] %*% M
    V <- lapply(rows, \(j) t(M) %*% md$vcov[j, , ] %*% M)
    ## the inflation: the Wald statistic of the curve keeps the p-value of
    ## its F test
    R <- ncol(Z)
    Vi <- lapply(seq_along(rows), \(j) {
        if (is.null(md$df)) {
            return(V[[j]])
        }
        w <- drop(Z[j, ] %*% solve(V[[j]], Z[j, ]))
        k <- w /
            stats::qchisq(
                stats::pf(w / R, R, md$df[rows[j]], lower.tail = FALSE),
                R,
                lower.tail = FALSE
            )
        V[[j]] * max(k, 1)
    })
    if (mc$shape) {
        n2 <- rowSums(Z^2)
        V <- Map(`/`, V, n2)
        Vi <- Map(`/`, Vi, n2)
        Z <- Z / sqrt(n2)
    }
    list(
        Z = Z,
        V = V,
        Vi = Vi,
        inC = inC,
        H = sweep(jera:::.evalBasis(md$basis, mc$grid), 2, gr$m) %*%
            gr$Ghi %*%
            E,
        toCoef = gr$Ghi %*% E
    )
}
## F^-1 sum_j W_j z_j with W_j = r_j (Tk + V_j)^-1, feature by feature
meanByHand <- function(Z, V, r, Tk) {
    r[r < 1e-8] <- 0
    W <- lapply(seq_along(V), \(j) r[j] * solve(Tk + V[[j]]))
    S <- Reduce(`+`, lapply(seq_along(V), \(j) W[[j]] %*% Z[j, ]))
    drop(solve(Reduce(`+`, W), S))
}

test_that("the mean of a cluster is the weighted mean on the covariances of the fit, without the inflation (#194)", {
    set.seed(194)
    se <- simulateCurves(150, nRep = 3, individualSD = 0.25)
    res <- suppressWarnings(suppressMessages(compareCurves(
        se,
        individual = "individual",
        method = "test"
    )))
    expect_false(is.null(S4Vectors::metadata(res)$df))
    all <- !is.na(res$category)
    calls <- list(
        "flat = TRUE" = list(K = 2),
        "flat = FALSE" = list(K = 2, flat = FALSE),
        "group A" = list(K = 2, flat = FALSE, curves = "A"),
        "group B" = list(K = 2, flat = FALSE, curves = "B"),
        "shape = TRUE" = list(K = 2, shape = TRUE)
    )
    for (nm in names(calls)) {
        set.seed(1)
        cl <- suppressMessages(do.call(
            clusterCurves,
            c(list(res, features = all, nstart = 1), calls[[nm]])
        ))
        mc <- S4Vectors::metadata(cl)
        p <- meanPieces(res, cl)
        expect_identical(ncol(mc$meanCurve), 2L, info = nm)
        away <- 0
        for (k in 1:2) {
            r <- cl$prob[p$inC, as.character(k)]
            mu <- meanByHand(p$Z, p$V, r, mc$cov[,, k])
            ## shape = TRUE: the direction of the mean, a unit-norm curve
            sc <- if (mc$shape) 1 / sqrt(sum(mu^2)) else 1
            expect_equal(
                unname(mc$centers[k, ]),
                mu * sc,
                tolerance = 1e-8,
                info = nm
            )
            expect_equal(
                unname(mc$meanCurve[, k]),
                drop(p$H %*% mu) * sc,
                tolerance = 1e-8,
                info = nm
            )
            expect_equal(
                unname(mc$coef[k, ]),
                drop(p$toCoef %*% mu) * sc,
                tolerance = 1e-8,
                info = nm
            )
            ## the spread of the true curves on the scale of that mean
            sp <- sc * sqrt(diag(p$H %*% mc$cov[,, k] %*% t(p$H)))
            expect_equal(
                unname(mc$spread[, k]),
                sp,
                tolerance = 1e-8,
                info = nm
            )
            ## the mean on the inflated covariances is the centre of the
            ## mixture, up to the tolerance of its fit
            mi <- meanByHand(p$Z, p$Vi, r, mc$cov[,, k])
            away <- max(away, max(abs(mi - mu)) / max(abs(mu)))
            ## the misfit is the distance from the centre of the mixture,
            ## with the inflated covariances
            j <- which(
                max.col(cl$prob[p$inC, , drop = FALSE]) ==
                    match(as.character(k), colnames(cl$prob))
            )
            d2 <- vapply(
                j,
                \(i) stats::mahalanobis(p$Z[i, ], mi, mc$cov[,, k] + p$Vi[[i]]),
                0
            )
            expect_equal(cl$misfit[p$inC][j], d2, tolerance = 0.02, info = nm)
        }
        ## the mean that is returned is not that centre (on main it was)
        expect_gt(away, 1e-3)
    }
    ## the misfit at numerical precision: the mixture fitted again as
    ## clusterCurves() fits it (the same seed, the inflated covariances),
    ## and the distance from its centre, which is not `centers`
    set.seed(1)
    cl <- suppressMessages(clusterCurves(
        res,
        K = 2,
        features = all,
        nstart = 1
    ))
    mc <- S4Vectors::metadata(cl)
    p <- meanPieces(res, cl)
    R <- ncol(p$Z)
    Vi <- array(unlist(p$Vi), c(R, R, length(p$Vi)))
    tau2 <- stats::median(vapply(p$Vi, \(v) mean(diag(v)), 0))
    set.seed(1)
    fit <- jera:::.clChooseK(p$Z, Vi, 2L, TRUE, tau2, "ICL", 1L, 1L)$fit
    ## the clusters are numbered by the peaks of their mean curves: o[k]
    ## is the component of the mixture that is cluster k
    pr <- unname(cl$prob[p$inC, ])
    o <- if (max(abs(fit$resp[, 1] - pr[, 2])) < 1e-6) 1:2 else 2:1
    expect_equal(unname(fit$resp[, c(3L, o)]), pr, tolerance = 1e-8)
    expect_gt(max(abs(fit$mu[, o] - t(mc$centers))) / max(abs(fit$mu)), 1e-3)
    comp <- max.col(pr, ties.method = "first")
    d2 <- vapply(
        seq_along(comp),
        \(i) {
            if (comp[i] == 1L) {
                return(stats::mahalanobis(p$Z[i, ], 0, p$Vi[[i]]))
            }
            k <- o[comp[i] - 1L]
            stats::mahalanobis(p$Z[i, ], fit$mu[, k], fit$Tc[,, k] + p$Vi[[i]])
        },
        0
    )
    expect_equal(cl$misfit[p$inC], d2, tolerance = 1e-8)
    ## the clusters are numbered by the peaks of the mean curves that are
    ## returned, not by those of the centres of the mixture: with the means
    ## of the two clusters exchanged, the numbers are exchanged
    means <- jera:::.clMeans
    local({
        local_mocked_bindings(
            .clMeans = function(Z, V, fit, nthreads) {
                m <- means(Z, V, fit, nthreads)
                list(mu = m$mu[, 2:1], Fc = m$Fc[,, 2:1])
            },
            .package = "jera"
        )
        set.seed(1)
        cx <- suppressWarnings(suppressMessages(clusterCurves(
            res,
            K = 2,
            features = all,
            nstart = 1
        )))
        expect_identical(S4Vectors::metadata(cx)$centers, mc$centers)
        expect_identical(unname(cx$prob[, c("0", "2", "1")]), unname(cl$prob))
    })
    ## the same result with two threads (only the number of workers is
    ## read: no cluster is started)
    set.seed(1)
    c2 <- suppressMessages(clusterCurves(
        res,
        K = 2,
        features = all,
        nstart = 1,
        BPPARAM = BiocParallel::SnowParam(2)
    ))
    expect_identical(c2, cl)
    ## the band of the features is around that mean, from its information;
    ## with shape = TRUE on the scale of the unit-norm mean
    for (sh in c(FALSE, TRUE)) {
        set.seed(1)
        cf <- suppressMessages(clusterCurves(
            res,
            K = 2,
            features = all,
            flat = FALSE,
            shape = sh,
            nstart = 1,
            band = "features"
        ))
        mc <- S4Vectors::metadata(cf)
        p <- meanPieces(res, cf)
        for (k in 1:2) {
            r <- cf$prob[p$inC, as.character(k)]
            r[r < 1e-8] <- 0
            Fk <- Reduce(
                `+`,
                lapply(seq_along(p$V), \(j) {
                    r[j] * solve(mc$cov[,, k] + p$V[[j]])
                })
            )
            se <- sqrt(diag(p$H %*% solve(Fk) %*% t(p$H)))
            sc <- if (sh) {
                1 / sqrt(sum(meanByHand(p$Z, p$V, r, mc$cov[,, k])^2))
            } else {
                1
            }
            expect_equal(
                unname(mc$upper[, k] - mc$meanCurve[, k]),
                sc * stats::qnorm(0.975) * se,
                tolerance = 1e-8
            )
            expect_identical(unname(mc$band[k]), "features")
        }
    }
    ## DESeq2 with 'individual' stores degrees of freedom: the same mean
    skip_if_not_installed("DESeq2")
    set.seed(195)
    rd <- suppressWarnings(suppressMessages(compareCurves(
        simulateCurves(80, nRep = 3, individualSD = 0.25),
        individual = "individual",
        method = "test",
        engine = "DESeq2"
    )))
    expect_false(is.null(S4Vectors::metadata(rd)$df))
    set.seed(1)
    cl <- suppressMessages(clusterCurves(
        rd,
        K = 1,
        features = !is.na(rd$category),
        flat = FALSE,
        nstart = 1
    ))
    mc <- S4Vectors::metadata(cl)
    p <- meanPieces(rd, cl)
    mu <- meanByHand(p$Z, p$V, cl$prob[p$inC, "1"], mc$cov[,, 1])
    expect_equal(unname(mc$centers[1, ]), mu, tolerance = 1e-8)
    expect_gt(
        max(abs(
            meanByHand(p$Z, p$Vi, cl$prob[p$inC, "1"], mc$cov[,, 1]) - mu
        )) /
            max(abs(mu)),
        1e-3
    )
})

test_that("covariances that are known (infinitely many degrees of freedom): the mean of a cluster is that of the mixture (#194)", {
    ## a fabricated fit has infinite 'df', so nothing is inflated and the
    ## weighted mean of the curves at the assignments of the mixture is its
    ## centre, up to the convergence of the fit (differences below 1e-5).
    ## The values are the centres of the mixture on main e3c4b50
    f <- fakeFit(300, shapes, c(0.4, 0.3, 0.3), seed = 3)
    expect_identical(S4Vectors::metadata(f$res)$df, rep(Inf, 300))
    set.seed(5)
    cl <- suppressMessages(clusterCurves(f$res, K = 3, nstart = 1))
    mc <- S4Vectors::metadata(cl)
    ## (not `centers`: the coordinates are those of eigenvectors of a Gram
    ## matrix with equal eigenvalues, which another LAPACK may rotate)
    expect_equal(
        unname(mc$coef),
        matrix(
            c(
                1.03792662158,
                -0.509378949528,
                -0.504668109434,
                -0.00862402745061,
                0.292687855256,
                -0.298050371008,
                -0.00311019474008,
                0.867228392987,
                -0.874947029127,
                0.320151577842,
                0.00931186464198,
                0.266525456337
            ),
            3
        ),
        tolerance = 1e-4
    )
    expect_equal(
        unname(mc$meanCurve[c(1, 40), ]),
        matrix(
            c(
                1.02930259413,
                -1.16381413976,
                -0.216691094272,
                1.00874314996,
                -0.802718480442,
                -0.426774680557
            ),
            2
        ),
        tolerance = 1e-4
    )
    expect_equal(
        unname(mc$upper[c(1, 40), ]),
        matrix(
            c(
                1.07892814327,
                -1.11098803919,
                -0.158709830973,
                1.07530757736,
                -0.725631390239,
                -0.360550126115
            ),
            2
        ),
        tolerance = 1e-4
    )
    ## shape mode, on the curves that passed the gate of e3c4b50 (a
    ## squared norm of at least 4 times the trace of the covariance), with
    ## the gate open: the gate has changed since (#217), the mixture of
    ## the curves that are clustered has not
    md <- S4Vectors::metadata(f$res)
    gr <- .centredGram(md$basis)
    ev <- eigen(gr$G, symmetric = TRUE)
    GE <- gr$Gh %*% ev$vectors
    cc <- .curveCoords(md, rbind(-GE, GE), 3:10)
    old <- rowSums(cc$Z^2) >= 4 * colSums(matrix(cc$V, 16)[c(1, 6, 11, 16), ])
    expect_gt(sum(!old), 20)
    set.seed(5)
    cs <- suppressMessages(clusterCurves(
        f$res,
        features = old,
        K = 2:3,
        nstart = 1,
        shape = TRUE,
        gate = 1
    ))
    ms <- S4Vectors::metadata(cs)
    expect_equal(
        unname(ms$coef),
        matrix(
            c(
                1.35207566312,
                -0.682319230409,
                -0.665134217731,
                -0.00890163302853,
                0.399601987255,
                -0.39979461053,
                -0.00924958479739,
                1.17249115081,
                -1.12830038974,
                0.414399091839,
                0.00481880405848,
                0.353127416529
            ),
            3
        ),
        tolerance = 1e-4
    )
    expect_equal(
        unname(ms$lower[c(1, 40), ]),
        matrix(
            c(
                1.29994376816,
                -1.55866164152,
                -0.341696474324,
                1.30779936698,
                -1.13692083477,
                -0.620571356602
            ),
            2
        ),
        tolerance = 1e-4
    )
    expect_equal(
        unname(ms$spread[c(1, 40), ]),
        matrix(
            c(
                0.109526036557,
                0.105546049477,
                0.140505182336,
                0.133824715507,
                0.15055680958,
                0.13332814739
            ),
            2
        ),
        tolerance = 1e-4
    )
})

test_that(".clMeans() leaves out what .xdStep() leaves out and keeps the mean of the mixture where a cluster has no information (#194)", {
    set.seed(2)
    J <- 12L
    Z <- matrix(rnorm(J * 2L), J)
    V <- array(
        vapply(seq_len(J), \(j) diag(runif(2, 0.5, 2)), diag(2)),
        c(2, 2, J)
    )
    ## the first feature: T_k + V_j has no inverse; the second: a
    ## probability below 1e-8
    V[,, 1] <- diag(-3, 2)
    ## three clusters: one with members, one that no feature belongs to,
    ## and one in which no feature has an inverse
    resp <- cbind(c(0.9, 1e-9, runif(J - 2L, 0.2, 1)), 1e-9, 0.5)
    fit <- list(
        mu = matrix(c(1, 2, 3, 4, 5, 6), 2),
        resp = resp,
        Tc = array(c(diag(2), diag(2), diag(NaN, 2)), c(2, 2, 3)),
        Fc = array(-1, c(2, 2, 3))
    )
    m <- jera:::.clMeans(Z, V, fit, 1L)
    W <- lapply(3:J, \(j) resp[j, 1] * solve(diag(2) + V[,, j]))
    Fm <- Reduce(`+`, W)
    mu <- solve(Fm, Reduce(`+`, Map(\(w, j) w %*% Z[j, ], W, 3:J)))
    expect_equal(m$mu[, 1], drop(mu), tolerance = 1e-12)
    expect_equal(m$Fc[,, 1], Fm, tolerance = 1e-12)
    ## no member: mean and information of the mixture as they were
    expect_identical(m$mu[, 2], fit$mu[, 2])
    expect_identical(m$Fc[,, 2], fit$Fc[,, 2])
    ## no feature with an inverse: the mean of the mixture, and an
    ## information of 0, which gives no band
    expect_identical(m$mu[, 3], fit$mu[, 3])
    expect_identical(m$Fc[,, 3], matrix(0, 2, 2))
})

test_that("shape mode: the gate is the F test of the curve at a level, and a curve twice its noise (#217)", {
    ## three shapes on half of the features, and no curve on the others
    f <- fakeFit(
        600,
        cbind(shapes, 0),
        c(0.2, 0.15, 0.15, 0.5),
        seed = 4
    )
    set.seed(1)
    cl <- suppressMessages(clusterCurves(
        f$res,
        K = 2:4,
        shape = TRUE,
        nstart = 1
    ))
    ## by hand: the Wald statistic of every curve on its covariance (known,
    ## so chi-square), Storey q-values over the features offered
    md <- S4Vectors::metadata(f$res)
    gr <- .centredGram(md$basis)
    ev <- eigen(gr$G, symmetric = TRUE)
    GE <- gr$Gh %*%
        ev$vectors[, ev$values > 1e-10 * max(ev$values), drop = FALSE]
    cc <- .curveCoords(md, rbind(-GE, GE), c(3:6, 7:10))
    W <- vapply(
        seq_len(600),
        \(j) drop(cc$Z[j, ] %*% solve(cc$V[,, j], cc$Z[j, ])),
        0
    )
    p <- stats::pchisq(W, 4, lower.tail = FALSE)
    q <- .qvalue(p)
    ## and a direction: the squared norm at least 4 times the trace
    tr <- \(V) colSums(matrix(V, 16)[c(1, 6, 11, 16), ])
    dir <- rowSums(cc$Z^2) >= 4 * tr(cc$V)
    out <- cl$prob[, "0"] == 1
    expect_identical(unname(out), !(q < 0.05 & p < 0.05 & dir))
    ## each of the two parts holds back curves that the other lets pass
    expect_gt(sum(q < 0.05 & p < 0.05 & !dir), 0)
    expect_gt(sum(dir & !(q < 0.05 & p < 0.05)), 0)
    ## half of the features have no curve: the q-value decides
    expect_true(all(p[q < 0.05] < 0.05))
    expect_gt(sum(out), 200)
    expect_lt(sum(out), 450)
    ## among the curves that pass, the share without a curve is near the
    ## level, and the three shapes are found
    expect_lt(mean(f$truth[!out] == 4), 0.1)
    expect_identical(ncol(S4Vectors::metadata(cl)$meanCurve), 3L)
    expect_equal(unname(S4Vectors::metadata(cl)$pi[1]), mean(out))
    ## another level; 1 lets every curve pass
    set.seed(1)
    strict <- suppressMessages(clusterCurves(
        f$res,
        K = 3,
        shape = TRUE,
        gate = 0.001,
        nstart = 1
    ))
    expect_identical(
        unname(strict$prob[, "0"] == 1),
        !(q < 0.001 & p < 0.001 & dir)
    )
    ## where every feature offered has a curve the q-values are below the
    ## p-values, and the p-value decides
    f1 <- fakeFit(
        600,
        shapes,
        c(0.4, 0.3, 0.3),
        sdrange = c(0.03, 0.3),
        amp = 1
    )
    ## ten curves whose noise lies along the curve itself: a Wald
    ## statistic of 9 (p = 0.06) and a squared norm of 9 times the trace,
    ## so that of the two parts only the p-value holds them back
    m1 <- S4Vectors::metadata(f1$res)
    for (j in 1:10) {
        b1 <- m1$coef[j, 7:10]
        m1$vcov[j, 7:10, 7:10] <- tcrossprod(b1) / 9 + 1e-8 * diag(4)
    }
    S4Vectors::metadata(f1$res) <- m1
    set.seed(1)
    c1 <- suppressMessages(
        clusterCurves(f1$res, K = 3, shape = TRUE, nstart = 1)
    )
    cc1 <- .curveCoords(S4Vectors::metadata(f1$res), rbind(-GE, GE), 3:10)
    p1 <- stats::pchisq(
        vapply(
            seq_len(600),
            \(j) drop(cc1$Z[j, ] %*% solve(cc1$V[,, j], cc1$Z[j, ])),
            0
        ),
        4,
        lower.tail = FALSE
    )
    expect_gt(sum(.qvalue(p1) < 0.05 & p1 >= 0.05), 20)
    dir1 <- rowSums(cc1$Z^2) >= 4 * tr(cc1$V)
    expect_true(all((.qvalue(p1) < 0.05 & p1 >= 0.05 & dir1)[1:10]))
    expect_identical(unname(c1$prob[, "0"] == 1), !(p1 < 0.05 & dir1))
    set.seed(1)
    all <- suppressMessages(clusterCurves(
        f$res,
        K = 3,
        shape = TRUE,
        gate = 1,
        nstart = 1
    ))
    expect_false(any(all$prob[, "0"] == 1))
    ## but a curve that is exactly zero has no direction: cluster 0, and
    ## the others are clustered as without it
    f0 <- f
    m0 <- S4Vectors::metadata(f0$res)
    m0$coef[5, ] <- 0
    S4Vectors::metadata(f0$res) <- m0
    set.seed(1)
    zero <- suppressMessages(clusterCurves(
        f0$res,
        K = 3,
        shape = TRUE,
        gate = 1,
        nstart = 1
    ))
    expect_identical(unname(which(zero$prob[, "0"] == 1)), 5L)
    expect_false(anyNA(zero$maxProb))
    ## a curve without degrees of freedom has no test: it is not judged
    m0 <- S4Vectors::metadata(f$res)
    m0$df[7] <- NA
    S4Vectors::metadata(f0$res) <- m0
    set.seed(1)
    nodf <- suppressMessages(clusterCurves(
        f0$res,
        K = 2:4,
        shape = TRUE,
        nstart = 1
    ))
    expect_true(is.na(nodf$cluster[7]) && all(is.na(nodf$prob[7, ])))
    ## nor with the gate off
    set.seed(1)
    nodf1 <- suppressMessages(clusterCurves(
        f0$res,
        K = 3,
        shape = TRUE,
        gate = 1,
        nstart = 1
    ))
    expect_true(is.na(nodf1$cluster[7]) && all(is.na(nodf1$prob[7, ])))
    expect_false(anyNA(nodf1$prob[-7, ]))
    ## and a feature without a usable curve has no cluster among clusters
    mu <- S4Vectors::metadata(f$res)
    mu$coef[9, 8] <- NA
    S4Vectors::metadata(f0$res) <- mu
    set.seed(1)
    nouse <- suppressMessages(clusterCurves(
        f0$res,
        K = 2:4,
        shape = TRUE,
        nstart = 1
    ))
    expect_gt(nlevels(nouse$cluster), 2L)
    expect_true(is.na(nouse$cluster[9]) && is.na(nouse$maxProb[9]))
    expect_false(
        rownames(f$res)[9] %in% unlist(S4Vectors::metadata(nouse)$members)
    )
    expect_false(
        rownames(f$res)[7] %in% unlist(S4Vectors::metadata(nodf)$members)
    )
    expect_false(rownames(f$res)[7] %in% S4Vectors::metadata(nodf)$universe)
    expect_identical(
        unname(nodf$prob[-7, "0"] == 1),
        !(.qvalue(p[-7]) < 0.05 & p[-7] < 0.05 & dir[-7])
    )
    ## the gate as it was, a multiple of the trace: stops and says so
    expect_error(
        clusterCurves(f$res, K = 3, shape = TRUE, gate = 4),
        "gate = 4: 'gate' is a level now, at most 1.*the p-value of its F test and its q-value among the features offered are below 'gate'.*at least 4 times the trace of its covariance. 'gate' was that multiple"
    )
    for (g in list(0, -1, NA_real_, c(0.05, 0.1), "0.05")) {
        expect_error(
            clusterCurves(f$res, K = 3, shape = TRUE, gate = g),
            "'gate' must be one number above 0 and at most 1"
        )
    }
    ## without shape the argument is not read
    set.seed(1)
    expect_no_error(suppressMessages(
        clusterCurves(f$res, K = 3, gate = 4, nstart = 1)
    ))
})

test_that("shape mode: when no curve passes the gate the result has no clusters, with a message (#217)", {
    ## curves of noise only
    f <- fakeFit(300, cbind(rep(0, 4)), 1, seed = 6)
    expect_message(
        cl <- clusterCurves(f$res, K = 1:4, shape = TRUE),
        class = "jeraNoClusters"
    )
    expect_message(
        clusterCurves(f$res, K = 1:4, shape = TRUE),
        "shape = TRUE: 0 of the 300 usable curves offered pass the gate \\(the p-value and the q-value of the F test of the curve below gate = 0.05, and a squared norm of at least 4 times the trace of the covariance\\) and a clustering needs 12: the result has no clusters, and these curves are in cluster 0\n$"
    )
    ## the table and the metadata of a result, without a cluster
    expect_identical(
        colnames(cl),
        c("cluster", "maxProb", "prob", "misfit", "pMisfit")
    )
    expect_identical(levels(cl$cluster), "0")
    expect_true(all(cl$cluster == "0"))
    expect_identical(unname(cl$prob[, "0"]), rep(1, 300))
    expect_true(all(is.na(cl$misfit)))
    mc <- S4Vectors::metadata(cl)
    full <- S4Vectors::metadata(suppressMessages(
        clusterCurves(f$res, K = 1, flat = FALSE, nstart = 1)
    ))
    expect_identical(names(mc), names(full))
    expect_identical(dim(mc$meanCurve), c(96L, 0L))
    expect_identical(dim(mc$coef), c(0L, 4L))
    expect_identical(colnames(mc$coef), colnames(full$coef))
    expect_identical(mc$grid, full$grid)
    expect_identical(mc$pi, c("0" = 1))
    expect_identical(names(mc$criteria), names(full$criteria))
    expect_identical(nrow(mc$criteria), 0L)
    expect_identical(mc$universe, rownames(f$res))
    expect_identical(mc$members, list("0" = rownames(f$res)))
    expect_true(mc$shape)
    ## nothing to pair, on either side
    expect_error(
        matchClusters(cl, cl),
        "'a' has no clusters \\(shape = TRUE: too few curves passed the gate\\)"
    )
    set.seed(1)
    two <- suppressMessages(clusterCurves(
        fakeFit(300, shapes, c(0.4, 0.3, 0.3), seed = 2)$res,
        K = 3,
        nstart = 1
    ))
    expect_error(matchClusters(two, cl), "'b' has no clusters")
    ## a feature without a usable curve is not in cluster 0
    fn <- f
    mn <- S4Vectors::metadata(fn$res)
    mn$coef[3, 8] <- NA
    S4Vectors::metadata(fn$res) <- mn
    cn <- suppressMessages(clusterCurves(fn$res, K = 1:4, shape = TRUE))
    expect_true(is.na(cn$cluster[3]) && is.na(cn$maxProb[3]))
    expect_identical(S4Vectors::metadata(cn)$universe, rownames(f$res)[-3])
    expect_true(all(cn$cluster[-3] == "0"))
    ## the same curves without the gate are clustered as before
    set.seed(1)
    expect_no_message(
        clusterCurves(f$res, K = 1, shape = TRUE, gate = 1, nstart = 1),
        class = "jeraNoClusters"
    )
})

test_that("shape mode: 11 curves that pass are counted and stay in cluster 0, 12 are clustered (#217)", {
    ## curves of noise, and strong curves of one shape with little noise
    ## in the first rows: with 4 coordinates a clustering needs 12
    strong <- function(n) {
        f <- fakeFit(300, cbind(rep(0, 4)), 1, seed = 6)
        md <- S4Vectors::metadata(f$res)
        for (j in seq_len(n)) {
            md$coef[j, 7:10] <- shapes[, 1] * (1 + j / 20)
            md$vcov[j, 7:10, 7:10] <- diag(4) * 1e-4
        }
        S4Vectors::metadata(f$res) <- md
        f$res
    }
    expect_message(
        c11 <- clusterCurves(strong(11), K = 1:3, shape = TRUE),
        "shape = TRUE: 11 of the 300 usable curves offered pass the gate"
    )
    expect_identical(levels(c11$cluster), "0")
    expect_true(all(c11$cluster == "0") && all(c11$maxProb == 1))
    expect_identical(S4Vectors::metadata(c11)$members[["0"]], rownames(c11))
    set.seed(1)
    expect_no_message(
        c12 <- clusterCurves(strong(12), K = 1:3, shape = TRUE, nstart = 1),
        class = "jeraNoClusters"
    )
    expect_identical(levels(c12$cluster), c("0", "1"))
    expect_identical(unname(which(c12$cluster == "1")), 1:12)
    ## a K that the curves that pass cannot carry: the error says so
    expect_error(
        clusterCurves(strong(12), K = 3, shape = TRUE),
        "'K' is too large for the number of features \\(shape = TRUE: 12 curves pass the gate, and a cluster needs 6\\)"
    )
    ## gate = 1: only a zero curve is held back, and the message says so
    f <- fakeFit(20, shapes, c(0.4, 0.3, 0.3), seed = 2)
    md <- S4Vectors::metadata(f$res)
    md$coef[1:12, ] <- 0
    ## equal curves of the two groups, not zero: zero within rounding
    md$coef[1:3, 3:6] <- md$coef[1:3, 7:10] <- pi / 3
    S4Vectors::metadata(f$res) <- md
    expect_message(
        c1 <- clusterCurves(f$res, K = 1, shape = TRUE, gate = 1),
        "shape = TRUE: 8 of the 20 usable curves offered pass the gate \\(gate = 1: every curve that is not zero\\) and a clustering needs 12"
    )
    expect_true(all(c1$cluster == "0"))
})

test_that("shape mode: the gate on a fit with finite degrees of freedom, and on a subset of the features in another order (#217)", {
    set.seed(11)
    res <- compareCurves(
        simulateCurves(400, times = seq(0, 20, by = 4), nRep = 2),
        method = "test"
    )
    ## few degrees of freedom, and other ones for every feature (those of
    ## this simulated fit are in the thousands, where the F test is a
    ## chi-square test and nothing is inflated)
    md <- S4Vectors::metadata(res)
    md$df <- seq(4, 40, length.out = nrow(res))
    S4Vectors::metadata(res)$df <- md$df
    ## 300 of the features, not in the order of the fit
    set.seed(2)
    f <- sample(rownames(res), 300)
    i <- match(f, rownames(res))
    set.seed(1)
    cl <- suppressMessages(clusterCurves(
        res,
        features = f,
        K = 1:3,
        shape = TRUE,
        nstart = 1
    ))
    ## by hand: the F test on the covariance of the fit and the degrees of
    ## freedom of each feature; the trace of the covariance inflated by
    ## the factor that gives the chi-square the p-value of the F test
    gr <- .centredGram(md$basis)
    ev <- eigen(gr$G, symmetric = TRUE)
    GE <- gr$Gh %*%
        ev$vectors[, ev$values > 1e-10 * max(ev$values), drop = FALSE]
    R <- ncol(GE)
    M <- rbind(-GE, GE)
    cols <- unlist(md$gcols$basis)
    one <- \(j) {
        z <- drop(md$coef[j, cols] %*% M)
        V <- t(M) %*% md$vcov[j, cols, cols] %*% M
        W <- drop(z %*% solve(V, z))
        p <- stats::pf(W / R, R, md$df[j], lower.tail = FALSE)
        k <- W / stats::qchisq(p, R, lower.tail = FALSE)
        c(p = p, ratio = sum(z^2) / (k * sum(diag(V))), k = k, W = W)
    }
    h <- t(vapply(i, one, c(p = 0, ratio = 0, k = 0, W = 0)))
    expect_true(all(h[, "k"] >= 1) && max(h[, "k"]) > 2)
    pass <- h[, "p"] < 0.05 & .qvalue(h[, "p"]) < 0.05 & h[, "ratio"] >= 4
    expect_identical(unname(cl[f, ]$prob[, "0"] == 1), unname(!pass))
    expect_gt(sum(pass), 30)
    ## curves on either side of each part: the trace of the covariance
    ## without the inflation would let more pass, and so would a chi-square
    expect_gt(sum(h[, "ratio"] < 4 & h[, "ratio"] * h[, "k"] >= 4), 0)
    expect_gt(sum(!pass & h[, "p"] < 0.05), 0)
    ## a chi-square test in place of the F test, with the same second
    ## condition, lets other curves pass
    pc <- stats::pchisq(h[, "W"], R, lower.tail = FALSE)
    passChi <- pc < 0.05 & .qvalue(pc) < 0.05 & h[, "ratio"] >= 4
    expect_gt(sum(passChi & !pass), 0)
    expect_setequal(S4Vectors::metadata(cl)$universe, f)
})

test_that("a feature without a usable curve has no cluster, with or without the flat component", {
    f <- fakeFit(300, shapes, c(0.4, 0.3, 0.3), seed = 2)
    md <- S4Vectors::metadata(f$res)
    md$coef[4, 8] <- NA
    S4Vectors::metadata(f$res) <- md
    for (flat in c(TRUE, FALSE)) {
        set.seed(1)
        cl <- suppressMessages(
            clusterCurves(f$res, K = 3, flat = flat, nstart = 1)
        )
        mc <- S4Vectors::metadata(cl)
        expect_true(is.na(cl$cluster[4]) && is.na(cl$maxProb[4]))
        expect_false("g4" %in% unlist(mc$members))
        expect_false("g4" %in% mc$universe)
        expect_false(anyNA(cl$maxProb[-4]))
    }
})
