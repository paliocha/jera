## The difference in noise between the groups (#56): `noiseDiff` with its
## interval per feature, and `metadata(res)$noise` for all features.

## Values on the log scale for two groups: `reps` libraries per time and
## group at 6 times, or `n` individuals per group at 12 times each with a
## curve of their own (SD sdInd per group). The noise variance of a
## feature in A is drawn as limma assumes (scaled inverse chi-square, 4
## degrees of freedom), that of B is `ratio` times it.
noiseDiffSE <- function(
    ratio = 1,
    reps = c(3, 3),
    n = NULL,
    sdInd = c(0.3, 0.3),
    nf = 300,
    seed = 1
) {
    set.seed(seed)
    if (is.null(n)) {
        tt <- rep(seq(0, 20, 4), 2)
        time <- rep(tt, rep(reps, each = 6))
        group <- rep(rep(c("A", "B"), each = 6), rep(reps, each = 6))
        ind <- NULL
    } else {
        tt <- seq(0, 22, 2)
        ind <- rep(paste0("i", seq_len(sum(n))), each = 12)
        time <- rep(tt, sum(n))
        group <- rep(c("A", "B"), n * 12)
    }
    D <- cbind(1, cos(2 * pi * time / 24), sin(2 * pi * time / 24))
    eta <- cbind(
        stats::runif(nf, 5, 9),
        matrix(stats::rnorm(2 * nf, 0, 0.4), nf)
    ) %*%
        t(D)
    for (i in unique(ind)) {
        s <- ind == i
        u <- matrix(stats::rnorm(3 * nf), nf) * sdInd[1 + (group[s][1] == "B")]
        eta[, s] <- eta[, s] + u %*% t(D[s, ])
    }
    vA <- 4 * 0.04 / stats::rchisq(nf, 4)
    sdS <- sqrt(vA) %o% sqrt(ifelse(group == "B", ratio, 1))
    y <- eta + matrix(stats::rnorm(length(eta)), nf) * sdS
    dimnames(y) <- list(paste0("f", seq_len(nf)), paste0("s", seq_along(time)))
    cd <- S4Vectors::DataFrame(time = time, group = group)
    cd$individual <- ind
    SummarizedExperiment::SummarizedExperiment(list(expr = y), colData = cd)
}

fitDiff <- function(
    se,
    engine = "limma",
    basis = timeBasis("fourier", K = 1, period = 24),
    ...
) {
    suppressMessages(suppressWarnings(compareCurves(
        se,
        engine = engine,
        method = "test",
        basis = basis,
        individual = if (!is.null(se$individual)) "individual",
        filter = FALSE,
        ruv = FALSE,
        ...
    )))
}

## By hand, from sums of squares ss and degrees of freedom df (features x
## 2): the moderated log2 ratio with its interval, `half` the half-width
## of the statement for all features.
diffByHand <- function(ss, df, half) {
    sq <- lapply(1:2, \(k) {
        limma::squeezeVar(ss[, k] / df[, k], df[, k], legacy = FALSE)
    })
    d <- lapply(1:2, \(k) df[, k] + sq[[k]]$df.prior)
    est <- log2(sq[[2]]$var.post / sq[[1]]$var.post)
    share <- (sq[[1]]$df.prior / d[[1]] + sq[[2]]$df.prior / d[[2]]) / 2
    cbind(
        est,
        est - sqrt(log2(stats::qf(0.025, d[[1]], d[[2]]))^2 + (half * share)^2),
        est + sqrt(log2(stats::qf(0.975, d[[1]], d[[2]]))^2 + (half * share)^2)
    )
}

## The statement for all features by hand: the mean of the log2 ratios,
## each less the mean log2 of an F ratio on its degrees of freedom, and
## the jackknife over the units (r2, lost: features x samples), its
## variance per group corrected for the leverages and for the log (here
## for units of equal degrees of freedom: n libraries of equal leverage
## see (n - 1) / (d - 1) too little, individuals with their own curves
## see it right).
genomeByHand <- function(r2, lost, g, unit, q = NULL) {
    shift <- \(d) (digamma(d / 2) - log(d / 2)) / log(2)
    theta <- function(keep) {
        v <- vapply(
            c("A", "B"),
            \(l) {
                s <- keep & g == l
                d <- rowSums(lost[, s, drop = FALSE])
                log2(rowSums(r2[, s, drop = FALSE]) / d) - shift(d)
            },
            numeric(nrow(r2))
        )
        mean(v[, 2] - v[, 1])
    }
    est <- theta(rep(TRUE, ncol(r2)))
    us <- unique(unit)
    th <- vapply(us, \(u) theta(unit != u), numeric(1))
    gu <- g[match(us, unit)]
    v <- vapply(
        c("A", "B"),
        \(l) {
            x <- th[gu == l]
            (length(x) - 1) / length(x) * sum((x - mean(x))^2)
        },
        numeric(1)
    )
    n <- as.vector(table(gu)[c("A", "B")])
    one <- length(us) == length(unit)
    d <- vapply(c("A", "B"), \(l) sum(lost[1, g == l]), numeric(1))
    ## q: of the n equal units of a group, the trace of the square of a
    ## unit's block of the residual projection. A library: (d / n)^2, and
    ## the jackknife sees (d - 1) / (n - 1) of the variance; an individual
    ## with its own curve: d / n, and it sees all of it.
    if (is.null(q)) {
        q <- if (one) (d / n)^2 else d / n
    }
    v <- v * d * (n - 1) / (n^2 * q - d)
    v <- v * (d / 2) * trigamma(d / 2)
    nu <- pmin(n - 1, d)
    half <- stats::qt(0.975, sum(v)^2 / sum(v^2 / nu)) * sqrt(sum(v))
    c(est, est - half, est + half)
}

test_that("noiseDiff is the moderated ratio of the residual variances", {
    se <- noiseDiffSE(ratio = 4, reps = c(3, 4))
    res <- fitDiff(se)
    md <- S4Vectors::metadata(res)
    expect_named(
        md$noise,
        c(
            "features",
            "abundance",
            "noiseDiff",
            "noiseDiffLower",
            "noiseDiffUpper"
        )
    )
    expect_identical(rownames(md$noise), c("all", "q1", "q2", "q3", "q4"))
    ## by hand: the weighted fit of every feature, its residuals and
    ## leverages
    y <- SummarizedExperiment::assay(se)
    X <- md$design
    g <- factor(se$group)
    w <- 1 / md$groupFactors[as.character(g)]
    Q <- qr.Q(qr(sqrt(w) * X))
    lost <- matrix(1 - rowSums(Q^2), nrow(y), ncol(y), byrow = TRUE)
    r2 <- t(vapply(
        seq_len(nrow(y)),
        \(j) stats::lm.wfit(X, y[j, ], w)$residuals^2,
        numeric(ncol(y))
    ))
    ss <- cbind(rowSums(r2[, g == "A"]), rowSums(r2[, g == "B"]))
    df <- cbind(rowSums(lost[, g == "A"]), rowSums(lost[, g == "B"]))
    all <- unlist(md$noise["all", 3:5])
    expect_equal(
        unname(all),
        genomeByHand(r2, lost, g, seq_len(ncol(y))),
        tolerance = 1e-8
    )
    hand <- diffByHand(ss, df, (all[[3]] - all[[2]]) / 2)
    expect_equal(res$noiseDiff, hand[, 1], tolerance = 1e-8)
    expect_equal(res$noiseDiffLower, hand[, 2], tolerance = 1e-8)
    expect_equal(res$noiseDiffUpper, hand[, 3], tolerance = 1e-8)
    ## the quarters by abundance hold all features, the lowest first
    expect_identical(sum(md$noise$features[-1]), 300)
    ## and each has the statement of its own features
    quarter <- ceiling(rank(rowMeans(y)) * 4 / nrow(y))
    for (k in 1:4) {
        f <- quarter == k
        expect_equal(
            unname(unlist(md$noise[k + 1L, 3:5])),
            genomeByHand(r2[f, ], lost[f, ], g, seq_len(ncol(y))),
            tolerance = 1e-8
        )
    }
    expect_false(isTRUE(all.equal(md$noise[2, 3], md$noise[5, 3])))
    expect_false(is.unsorted(md$noise$abundance[-1]))
})

test_that("with three groups the ratio is that of the first two", {
    se <- noiseDiffSE(ratio = 4, reps = c(3, 4), nf = 80, seed = 7)
    ya <- SummarizedExperiment::assay(se)
    isA <- se$group == "A"
    yc <- ya[, isA] + stats::rnorm(sum(isA) * nrow(ya), 0, 0.5)
    colnames(yc) <- paste0("c", seq_len(ncol(yc)))
    three <- SummarizedExperiment::SummarizedExperiment(
        list(expr = cbind(ya, yc)),
        colData = S4Vectors::DataFrame(
            time = c(se$time, se$time[isA]),
            group = c(se$group, rep("C", sum(isA)))
        )
    )
    res <- fitDiff(three)
    md <- S4Vectors::metadata(res)
    y <- SummarizedExperiment::assay(three)
    X <- md$design
    g <- factor(three$group)
    w <- 1 / md$groupFactors[as.character(g)]
    Q <- qr.Q(qr(sqrt(w) * X))
    lost <- matrix(1 - rowSums(Q^2), nrow(y), ncol(y), byrow = TRUE)
    r2 <- t(vapply(
        seq_len(nrow(y)),
        \(j) stats::lm.wfit(X, y[j, ], w)$residuals^2,
        numeric(ncol(y))
    ))
    all <- unlist(md$noise["all", 3:5])
    ab <- g != "C"
    expect_equal(
        unname(all),
        genomeByHand(r2[, ab], lost[, ab], g[ab], seq_len(sum(ab))),
        tolerance = 1e-8
    )
    ss <- cbind(rowSums(r2[, g == "A"]), rowSums(r2[, g == "B"]))
    df <- cbind(rowSums(lost[, g == "A"]), rowSums(lost[, g == "B"]))
    hand <- diffByHand(ss, df, (all[[3]] - all[[2]]) / 2)
    expect_equal(res$noiseDiff, hand[, 1], tolerance = 1e-8)
    expect_gt(all[[1]], 1.5)
})

test_that("a known ratio of the noise comes back", {
    for (ratio in c(1, 4)) {
        ## unequal numbers of libraries: equal noise must still give 0
        se <- noiseDiffSE(ratio = ratio, reps = c(2, 4), nf = 400, seed = 3)
        res <- fitDiff(se)
        all <- unlist(S4Vectors::metadata(res)$noise["all", 3:5])
        expect_lt(abs(all[[1]] - log2(ratio)), 0.1)
        expect_true(all[[2]] < log2(ratio) && log2(ratio) < all[[3]])
        holds <- res$noiseDiffLower < log2(ratio) &
            log2(ratio) < res$noiseDiffUpper
        expect_gt(mean(holds), 0.92)
        expect_lt(mean(holds), 0.99)
    }
    ## and the test of the curves makes no call from the noise
    expect_false(any(res$category %in% c("change", "gain", "loss")))
})

test_that("repeated individuals: the noise around their own curves", {
    ## the individuals of A vary 4 times as much, the noise of B is twice
    ## that of A
    se <- noiseDiffSE(ratio = 2, n = c(4, 4), sdInd = c(0.6, 0.3), seed = 1)
    res <- fitDiff(se)
    md <- S4Vectors::metadata(res)
    y <- SummarizedExperiment::assay(se)
    g <- factor(se$group)
    id <- factor(se$individual, unique(se$individual))
    D <- cbind(1, cos(2 * pi * se$time / 24), sin(2 * pi * se$time / 24))
    Xo <- do.call(cbind, lapply(levels(id), \(i) D * (id == i)))
    f <- stats::lm.fit(Xo, t(y))
    r2 <- t(f$residuals)^2
    lost <- matrix(1 - rowSums(qr.Q(f$qr)^2), nrow(y), ncol(y), byrow = TRUE)
    all <- unlist(md$noise["all", 3:5])
    ## the units of the jackknife are the individuals
    expect_equal(unname(all), genomeByHand(r2, lost, g, id), tolerance = 1e-8)
    ss <- cbind(rowSums(r2[, g == "A"]), rowSums(r2[, g == "B"]))
    df <- cbind(rowSums(lost[, g == "A"]), rowSums(lost[, g == "B"]))
    hand <- unname(diffByHand(ss, df, (all[[3]] - all[[2]]) / 2))
    expect_equal(res$noiseDiff, hand[, 1], tolerance = 1e-8)
    expect_equal(res$noiseDiffLower, hand[, 2], tolerance = 1e-8)
    expect_equal(res$noiseDiffUpper, hand[, 3], tolerance = 1e-8)
    ## the ratio of the noise, not of the individuals
    expect_lt(abs(all[[1]] - 1), 0.1)
    expect_true(all[[2]] < 1 && 1 < all[[3]])
    ## nothing is fitted beside the individuals' curves: every block of
    ## the residual projection is a projection
    X <- md$design
    expect_null(.ownBlockShare(.ownCurves(X, id, D, "curve", NULL), X))
})

test_that("individuals that share the curve of their group", {
    ## a level per individual under the curve of its group: the residual
    ## blocks of the individuals are no projections, and the jackknife is
    ## corrected by the trace of their squares
    ## (the individuals of this simulation differ in level and curve by
    ## nothing, so that what the level leaves is the noise)
    se <- noiseDiffSE(ratio = 2, n = c(3, 3), sdInd = c(0, 0), seed = 2)
    res <- fitDiff(se, individualEffect = "level")
    md <- S4Vectors::metadata(res)
    y <- SummarizedExperiment::assay(se)
    g <- factor(se$group)
    id <- factor(se$individual, unique(se$individual))
    cs <- cbind(cos(2 * pi * se$time / 24), sin(2 * pi * se$time / 24))
    Xo <- cbind(
        vapply(levels(id), \(i) as.numeric(id == i), numeric(ncol(y))),
        cs * (g == "A"),
        cs * (g == "B")
    )
    f <- stats::lm.fit(Xo, t(y))
    M <- diag(ncol(y)) - tcrossprod(qr.Q(f$qr))
    r2 <- t(f$residuals)^2
    lost <- matrix(diag(M), nrow(y), ncol(y), byrow = TRUE)
    q <- vapply(
        c(1L, 4L),
        \(i) sum(M[id == levels(id)[i], id == levels(id)[i]]^2),
        numeric(1)
    )
    ## 36 libraries, 3 levels and 2 columns of the curve: 31 degrees of
    ## freedom, and less than a third of them in the square of a block
    expect_equal(sum(lost[1, g == "A"]), 31)
    expect_lt(q[1], 31 / 3 - 0.3)
    all <- unlist(md$noise["all", 3:5])
    expect_equal(
        unname(all),
        genomeByHand(r2, lost, g, id, q),
        tolerance = 1e-8
    )
    expect_true(all[[2]] < 1 && 1 < all[[3]])
    ss <- cbind(rowSums(r2[, g == "A"]), rowSums(r2[, g == "B"]))
    df <- cbind(rowSums(lost[, g == "A"]), rowSums(lost[, g == "B"]))
    hand <- unname(diffByHand(ss, df, (all[[3]] - all[[2]]) / 2))
    expect_equal(res$noiseDiff, hand[, 1], tolerance = 1e-8)
    expect_equal(res$noiseDiffLower, hand[, 2], tolerance = 1e-8)
    expect_equal(res$noiseDiffUpper, hand[, 3], tolerance = 1e-8)
    ## the share itself: 3 individuals at 3 times with K = 1 have blocks
    ## of trace 4/3 whose squares have trace 8/9
    t3 <- rep(c(0, 8, 16), 3)
    D3 <- cbind(1, cos(2 * pi * t3 / 24), sin(2 * pi * t3 / 24))
    own <- list(
        id = factor(rep(1:3, each = 3)),
        D = D3[, 1, drop = FALSE],
        nuis = 2:3
    )
    expect_equal(unname(.ownBlockShare(own, D3)), rep(2 / 3, 3))
    ## one feature, with a missing value: the fit runs
    one <- noiseDiffSE(ratio = 1, n = c(3, 3), nf = 1, seed = 2)
    y1 <- SummarizedExperiment::assay(one)
    y1[1, 5] <- NA
    SummarizedExperiment::assay(one) <- y1
    r1 <- fitDiff(one, individualEffect = "level")
    ## by hand: the fit of its observed libraries; one feature has no
    ## prior, so the interval is that of an F ratio
    o <- !is.na(y1[1, ])
    g1 <- factor(one$group)[o]
    i1 <- factor(one$individual, unique(one$individual))
    c1 <- cbind(cos(2 * pi * one$time / 24), sin(2 * pi * one$time / 24))
    X1 <- cbind(
        vapply(levels(i1), \(i) as.numeric(i1 == i), numeric(ncol(y1))),
        c1 * (one$group == "A"),
        c1 * (one$group == "B")
    )[o, ]
    f1 <- stats::lm.fit(X1, y1[1, o])
    l1 <- 1 - rowSums(qr.Q(f1$qr)^2)
    dA <- sum(l1[g1 == "A"])
    dB <- sum(l1[g1 == "B"])
    r <- log2(
        sum(f1$residuals[g1 == "B"]^2) /
            dB /
            (sum(f1$residuals[g1 == "A"]^2) / dA)
    )
    expect_equal(r1$noiseDiff, r, tolerance = 1e-6)
    expect_equal(
        r1$noiseDiffUpper,
        r + log2(stats::qf(0.975, dA, dB)),
        tolerance = 1e-6
    )
    expect_equal(
        r1$noiseDiffLower,
        r + log2(stats::qf(0.025, dA, dB)),
        tolerance = 1e-6
    )
})

test_that("counts with a dispersion per group (edgeR)", {
    sim <- function(ratio, seed) {
        set.seed(seed)
        time <- rep(rep(seq(0, 20, 4), each = 3), 2)
        group <- rep(c("A", "B"), each = 18)
        D <- cbind(1, cos(2 * pi * time / 24), sin(2 * pi * time / 24))
        eta <- cbind(
            stats::runif(300, 9, 12),
            matrix(stats::rnorm(600, 0, 0.4), 300)
        ) %*%
            t(D)
        phi <- rep(ifelse(group == "B", 0.05 * ratio, 0.05), each = 300)
        y <- matrix(
            stats::rnbinom(length(eta), mu = 2^eta, size = 1 / phi),
            300
        )
        dimnames(y) <- list(paste0("f", 1:300), paste0("s", seq_along(time)))
        SummarizedExperiment::SummarizedExperiment(
            list(counts = y),
            colData = S4Vectors::DataFrame(time = time, group = group)
        )
    }
    one <- fitDiff(sim(1, 1), engine = "edgeR")
    all <- unlist(S4Vectors::metadata(one)$noise["all", 3:5])
    expect_true(all[[2]] < 0 && 0 < all[[3]])
    expect_lt(abs(all[[1]]), 0.15)
    ## the residuals are taken over the variance at the fitted mean: a
    ## group at 4 times the counts has the same noise
    up <- sim(1, 2)
    yu <- SummarizedExperiment::assay(up)
    yu[, up$group == "B"] <- 4 * yu[, up$group == "B"]
    SummarizedExperiment::assay(up) <- yu
    all <- unlist(
        S4Vectors::metadata(fitDiff(up, engine = "edgeR"))$noise["all", 3:5]
    )
    expect_true(all[[2]] < 0 && 0 < all[[3]])
    expect_lt(abs(all[[1]]), 0.15)
    four <- fitDiff(sim(4, 1), engine = "edgeR")
    all <- unlist(S4Vectors::metadata(four)$noise["all", 3:5])
    ## at these counts nearly the ratio of the dispersions
    expect_gt(all[[1]], 1.7)
    expect_lt(all[[1]], 2.1)
    expect_gt(stats::median(four$noiseDiff), 1.7)
    expect_true(all(four$noiseDiffLower < four$noiseDiff))
    expect_true(all(four$noiseDiff < four$noiseDiffUpper))
    ## the residuals over the variance at the shared dispersion, by hand
    ## from the helper: sums by group over the sum of 1 - leverage
    set.seed(5)
    r2 <- matrix(stats::rchisq(60, 1), 5)
    h <- matrix(stats::runif(60, 0.1, 0.4), 5)
    r2[1, 2] <- NA
    h[2, 3] <- 1
    g <- factor(rep(c("A", "B"), each = 6))
    ng <- .noiseGroups(r2, h, g, seq_len(12), 1:5)
    okA <- !(is.na(r2[, 1:6]) | h[, 1:6] == 1)
    expect_equal(
        ng$s2[, "A"],
        rowSums(r2[, 1:6] * okA, na.rm = TRUE) /
            rowSums((1 - h[, 1:6]) * okA)
    )
    expect_equal(ng$df[, "B"], rowSums(1 - h[, 7:12]))
    expect_identical(rownames(ng$genome), "all")
    ## units of unequal sizes: the expectation of the jackknife sum of
    ## squares of the variance, against 40,000 draws
    set.seed(8)
    dU <- c(2, 8, 5)
    ssU <- vapply(dU, \(k) stats::rchisq(4e4, k), numeric(4e4))
    less <- (rowSums(ssU) - ssU) / rep(15 - dU, each = 4e4)
    drawn <- mean(rowSums((less - rowMeans(less))^2))
    expect_equal(drawn, 2 * .jackknifeSeen(dU, dU), tolerance = 0.03)
    ## (the sum for units of equal size is 4% above it)
    expect_gt(2 * sum((dU - dU^2 / 15) / (15 - dU)^2), 1.02 * drawn)
    ## libraries of unequal leverage: 3 at one time and 1 at five others
    tu <- c(0, 0, 0, 4, 8, 12, 16, 20)
    Xu <- cbind(1, cos(2 * pi * tu / 24), sin(2 * pi * tu / 24))
    M <- diag(8) - tcrossprod(qr.Q(qr(Xu)))
    e <- matrix(stats::rnorm(8 * 4e4), 4e4) %*% M
    less <- (rowSums(e^2) - e^2) / rep(5 - diag(M), each = 4e4)
    expect_equal(
        mean(rowSums((less - rowMeans(less))^2)),
        2 * .jackknifeSeen(diag(M), diag(M)^2),
        tolerance = 0.03
    )
    ## and a unit without residuals is no unit: the interval is that of
    ## the group without it
    gn <- function(k) {
        .noiseGenome(
            ss = cbind(rowSums(ssU[1:50, ]), rowSums(ssU[51:100, ])),
            df = matrix(15, 50, 2),
            ssU = cbind(ssU[1:50, ], ssU[51:100, ], matrix(0, 50, k)),
            dfU = matrix(c(dU, dU, rep(0, k)), 50, 6 + k, byrow = TRUE),
            qU = matrix(c(dU, dU, rep(0, k)), 50, 6 + k, byrow = TRUE),
            gu = c(1L, 1L, 1L, 2L, 2L, 2L, rep(2L, k)),
            sets = list(all = rep(TRUE, 50)),
            abundance = rep(1, 50)
        )
    }
    expect_equal(gn(1), gn(0))
    ## a unit whose deletion takes the ratio from the features it has
    ## residuals in leaves no interval, whatever the other features do:
    ## the first unit of B is all there is of B in features 1 to 30
    part <- function(lone) {
        dB <- matrix(c(2, 4, 4), 50, 3, byrow = TRUE)
        sB <- ssU[51:100, ] * 0 + stats::rchisq(150, 3)
        if (lone) {
            dB[1:30, 2:3] <- 0
            sB[1:30, 2:3] <- 0
        }
        .noiseGenome(
            ss = cbind(rowSums(ssU[1:50, ]), rowSums(sB)),
            df = cbind(15, rowSums(dB)),
            ssU = cbind(ssU[1:50, ], sB),
            dfU = cbind(matrix(dU, 50, 3, byrow = TRUE), dB),
            qU = cbind(matrix(dU, 50, 3, byrow = TRUE), dB),
            gu = c(1L, 1L, 1L, 2L, 2L, 2L),
            sets = list(all = rep(TRUE, 50)),
            abundance = rep(1, 50)
        )
    }
    expect_true(is.finite(part(FALSE)$noiseDiffLower))
    expect_true(is.finite(part(TRUE)$noiseDiff))
    expect_true(is.na(part(TRUE)$noiseDiffLower))
    ## degrees of freedom that are equal up to rounding: the prior does
    ## not turn on their last bit (by default limma::squeezeVar() has one
    ## estimator for identical and another for unequal degrees of freedom)
    v <- matrix(0.5 * stats::rchisq(240, 13) / 13, 120)
    flat <- list(s2 = v, df = matrix(13, 120, 2), genome = NULL)
    bit <- flat
    bit$df[7, ] <- 13 + 4e-15
    expect_false(identical(bit$df[7, 1], 13))
    expect_equal(
        .noiseDiff(bit, 120)$noiseDiff,
        .noiseDiff(flat, 120)$noiseDiff,
        tolerance = 1e-10
    )
    expect_equal(
        as.matrix(.noiseDiff(flat, 120)),
        diffByHand(13 * v, flat$df, NA),
        ignore_attr = TRUE
    )
    ## one variance for all features: the interval of a feature is that
    ## of the statement for all features (0.2 either side), not a point
    all0 <- S4Vectors::DataFrame(
        features = 120,
        abundance = 1,
        noiseDiff = 0,
        noiseDiffLower = -0.2,
        noiseDiffUpper = 0.2,
        row.names = "all"
    )
    same <- .noiseDiff(
        list(s2 = matrix(0.5, 120, 2), df = matrix(13, 120, 2), genome = all0),
        120
    )
    expect_equal(same$noiseDiff, rep(0, 120))
    expect_true(all(same$noiseDiffUpper > 0.19 & same$noiseDiffUpper < 0.23))
    expect_equal(same$noiseDiffLower, -same$noiseDiffUpper)
    ## features with a noise in one group only do not move the ratio of
    ## the others: both priors are learnt from the features with a ratio
    lone <- flat
    lone$s2 <- rbind(v, cbind(rep(40, 60), NA))
    lone$df <- matrix(13, 180, 2)
    one <- .noiseDiff(lone, 180)
    expect_equal(one[1:120, ], .noiseDiff(flat, 120), tolerance = 1e-12)
    expect_true(all(is.na(one[121:180, ])))
    ## the quarters are by rank: equal abundances give four quarters, and
    ## a quarter without a ratio is empty, not an error
    r2 <- matrix(stats::rchisq(480, 1), 40)
    h <- matrix(0.25, 40, 12)
    tied <- .noiseGroups(r2, h, g, seq_len(12), rep(1, 40))$genome
    expect_equal(tied$features, c(40, 10, 10, 10, 10))
    r2[1:10, 7:12] <- 0
    gap <- .noiseGroups(r2, h, g, seq_len(12), 1:40)$genome
    expect_equal(gap$features, c(30, 0, 10, 10, 10))
    expect_true(
        is.na(gap["q1", "noiseDiff"]) && is.na(gap["q1", "noiseDiffLower"])
    )
    expect_true(all(is.finite(unlist(gap[c("all", "q2"), 3:5]))))
})

test_that("missing values: the noise of the observed libraries", {
    se <- noiseDiffSE(ratio = 1, reps = c(3, 3), nf = 60, seed = 4)
    y <- SummarizedExperiment::assay(se)
    y[1, c(2, 20)] <- NA
    SummarizedExperiment::assay(se) <- y
    res <- fitDiff(se)
    md <- S4Vectors::metadata(res)
    ## by hand: the weighted fit of every feature on its observed
    ## libraries
    X <- md$design
    gl <- factor(se$group)
    w <- 1 / md$groupFactors[as.character(gl)]
    r2 <- lost <- matrix(0, nrow(y), ncol(y))
    for (j in seq_len(nrow(y))) {
        o <- !is.na(y[j, ])
        fj <- stats::lm.wfit(X[o, ], y[j, o], w[o])
        r2[j, o] <- fj$residuals^2
        lost[j, o] <- 1 - rowSums(qr.Q(fj$qr)^2)
    }
    ss <- cbind(rowSums(r2[, gl == "A"]), rowSums(r2[, gl == "B"]))
    df <- cbind(rowSums(lost[, gl == "A"]), rowSums(lost[, gl == "B"]))
    ## one library less in each group: one degree of freedom less
    expect_equal(df[1, ], df[2, ] - 1)
    expect_equal(df[2, ], c(15, 15))
    hand <- diffByHand(ss, df, diff(unlist(md$noise["all", 4:5])) / 2)
    expect_equal(res$noiseDiff, hand[, 1], tolerance = 1e-8)
    expect_equal(res$noiseDiffUpper, hand[, 3], tolerance = 1e-8)
    ## a feature without a value in a group has no ratio, and the fit
    ## gives no warning for it
    y0 <- y
    y0[3, se$group == "A"] <- NA
    SummarizedExperiment::assay(se) <- y0
    expect_no_warning(
        r0 <- suppressMessages(compareCurves(
            se,
            engine = "limma",
            method = "test",
            basis = timeBasis("fourier", K = 1, period = 24),
            filter = FALSE,
            ruv = FALSE
        ))
    )
    expect_true(is.na(r0$noiseDiff[3]) && is.finite(r0$noiseDiff[2]))
    ## values that the curve of a group meets exactly leave the rounding
    ## of the fit, which is no noise: in both groups, in one, and a
    ## feature that is constant
    y1 <- y
    wave <- 5 + sin(2 * pi * se$time / 24)
    y1[4, ] <- wave
    y1[5, se$group == "A"] <- wave[se$group == "A"]
    y1[6, ] <- 3
    SummarizedExperiment::assay(se) <- y1
    r1 <- fitDiff(se)
    expect_true(all(is.na(r1$noiseDiff[4:6])))
    expect_true(all(is.finite(r1$noiseDiff[c(2, 7:60)])))
    expect_identical(S4Vectors::metadata(r1)$noise$features[1], 57)
    ## individuals: the leverages of the feature on its observed libraries
    si <- noiseDiffSE(ratio = 1, n = c(3, 3), nf = 60, seed = 4)
    yi <- SummarizedExperiment::assay(si)
    yi[1, c(2, 40)] <- NA
    SummarizedExperiment::assay(si) <- yi
    id <- factor(si$individual, unique(si$individual))
    D <- cbind(1, cos(2 * pi * si$time / 24), sin(2 * pi * si$time / 24))
    X <- cbind(
        1,
        si$group == "B",
        D[, -1] * (si$group == "A"),
        D[, -1] * (si$group == "B")
    )
    own <- .ownCurves(X, id, D, "curve", NULL)
    g <- factor(si$group)
    ng <- .limmaNoise(yi, X, g, own, NULL, NULL, NULL, 1L)
    obs <- !is.na(yi[1, ])
    Xo <- do.call(cbind, lapply(levels(id), \(i) D * (id == i)))
    f <- stats::lm.fit(Xo[obs, ], yi[1, obs])
    lost <- 1 - rowSums(qr.Q(f$qr)^2)
    gA <- g[obs] == "A"
    expect_equal(ng$s2[[1, "A"]], sum(f$residuals[gA]^2) / sum(lost[gA]))
    expect_equal(ng$df[[1, "B"]], sum(lost[!gA]))
    ## and the complete features are as by one decomposition
    f2 <- stats::lm.fit(Xo, yi[2, ])
    expect_equal(
        ng$s2[[2, "B"]],
        sum(f2$residuals[g == "B"]^2) /
            sum(1 - rowSums(qr.Q(f2$qr)^2)[g == "B"])
    )
})

test_that("the noise of a group needs two residual degrees of freedom", {
    ## 12 libraries in A and 6 in B at 6 times, K = 2: 5 coefficients per
    ## group, so B has one residual degree of freedom, the lack of fit of
    ## its curve
    K2 <- timeBasis("fourier", K = 2, period = 24)
    counts <- function(se) {
        y <- SummarizedExperiment::assay(se)
        SummarizedExperiment::SummarizedExperiment(
            list(
                counts = matrix(
                    stats::rnbinom(length(y), mu = 2^(y + 4), size = 20),
                    nrow(y),
                    dimnames = dimnames(y)
                )
            ),
            colData = SummarizedExperiment::colData(se)
        )
    }
    one <- noiseDiffSE(ratio = 1, reps = c(2, 1), nf = 80, seed = 6)
    for (res in list(
        fitDiff(one, basis = K2),
        fitDiff(counts(one), engine = "edgeR", basis = K2)
    )) {
        expect_true(all(is.na(res$noiseDiff)))
        expect_null(S4Vectors::metadata(res)$noise)
    }
    ## 7 libraries in B (two at the first time): two degrees of freedom.
    ## A ratio, and no interval: without one of its libraries B has
    ## fewer than two, and the features rest on a prior whose
    ## uncertainty is then unknown
    two <- noiseDiffSE(ratio = 1, reps = c(2, 2), nf = 80, seed = 6)
    two <- two[, c(1:12, 13, 14, 15, 17, 19, 21, 23)]
    res <- fitDiff(two, basis = K2)
    all <- S4Vectors::metadata(res)$noise["all", ]
    expect_identical(all$features, 80)
    expect_lt(abs(all$noiseDiff), 1)
    expect_true(is.na(all$noiseDiffLower) && is.na(all$noiseDiffUpper))
    expect_true(all(is.finite(res$noiseDiff)))
    expect_true(all(is.na(res$noiseDiffLower) & is.na(res$noiseDiffUpper)))
    ## counts of zero that the curve of B fits by zero are no residuals
    ## (edgeR): with zeros at two times the curve passes through the
    ## means of the four others, B keeps one degree of freedom, and the
    ## feature has no noise in B
    sc <- counts(two)
    SummarizedExperiment::assay(sc)[1, 15:16] <- 0
    rc <- fitDiff(sc, engine = "edgeR", basis = K2)
    allc <- S4Vectors::metadata(rc)$noise["all", ]
    expect_identical(allc$features, 79)
    expect_lt(abs(allc$noiseDiff), 1)
    expect_true(is.na(rc$noiseDiff[1]))
    expect_true(all(is.finite(rc$noiseDiff[-1])))
})

test_that("without a noise per group there is no noiseDiff", {
    se <- noiseDiffSE(ratio = 2, nf = 60)
    off <- fitDiff(se, groupVariance = FALSE)
    expect_true(all(is.na(off$noiseDiff)))
    expect_true(all(is.na(off$noiseDiffLower) & is.na(off$noiseDiffUpper)))
    expect_null(S4Vectors::metadata(off)$noise)
    ## fewer than 40 features: the statement for all features only, and a
    ## group of one unit has no interval
    few <- fitDiff(noiseDiffSE(ratio = 1, nf = 30))
    expect_identical(rownames(S4Vectors::metadata(few)$noise), "all")
    expect_identical(
        unname(
            .noiseGenome(
                cbind(4, 4),
                cbind(2, 2),
                cbind(4, 2, 2),
                cbind(2, 1, 1),
                cbind(2, 1, 1),
                c(1L, 2L, 2L),
                list(all = TRUE),
                1
            )$noiseDiffLower
        ),
        NA_real_
    )
})

test_that("DESeq2 has no noise per group: NA and no entry", {
    skip_if_not_installed("DESeq2")
    ## DESeq2 fits one dispersion per feature for all groups
    se <- noiseDiffSE(ratio = 2, nf = 60)
    sc <- se
    SummarizedExperiment::assay(sc) <- round(2^SummarizedExperiment::assay(se))
    names(SummarizedExperiment::assays(sc)) <- "counts"
    d2 <- fitDiff(sc, engine = "DESeq2")
    expect_true(all(is.na(d2$noiseDiff)))
    expect_true(all(is.na(d2$noiseDiffLower) & is.na(d2$noiseDiffUpper)))
    expect_null(S4Vectors::metadata(d2)$noise)
    expect_true(all(
        c("noiseDiff", "noiseDiffLower", "noiseDiffUpper") %in% names(d2)
    ))
})

test_that("counts of repeated individuals (edgeR)", {
    set.seed(11)
    se <- simulateCurves(
        200,
        times = seq(0, 22, by = 2),
        nRep = 4,
        period = 24,
        individualSD = 0.2
    )
    res <- fitDiff(se, engine = "edgeR")
    all <- unlist(S4Vectors::metadata(res)$noise["all", 3:5])
    ## equal dispersions in the two groups
    expect_true(all(is.finite(all)))
    expect_true(all[[2]] < 0 && 0 < all[[3]])
    expect_lt(abs(all[[1]]), 0.3)
    expect_gt(mean(is.finite(res$noiseDiff)), 0.9)
    ok <- is.finite(res$noiseDiffLower)
    expect_gt(mean((res$noiseDiffLower < 0 & 0 < res$noiseDiffUpper)[ok]), 0.9)
})
