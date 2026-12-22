## Fabricated fit: difference curves of J features from known shapes
## (columns of `shapes`, cos1 cos2 sin1 sin2 coefficients), lognormal
## amplitudes and error covariances whose scale varies 20-fold.
fakeFit <- function(J, shapes, wts, sdrange = c(0.03, 0.6), amp = 0.15,
    seed = 1) {
    set.seed(seed)
    truth <- sample(ncol(shapes), J, TRUE, wts)
    s <- exp(stats::runif(J, log(sdrange[1]), log(sdrange[2])))
    coef <- matrix(0, J, 10)
    vcov <- array(0, c(J, 10, 10))
    for (j in seq_len(J)) {
        Q <- crossprod(matrix(stats::rnorm(16), 4)) / 4 + diag(4)
        vcov[j, 7:10, 7:10] <- Q * s[j]^2
        coef[j, 7:10] <- shapes[, truth[j]] * exp(stats::rnorm(1, 0, amp)) +
            drop(stats::rnorm(4) %*% chol(Q)) * s[j]
    }
    res <- S4Vectors::DataFrame(
        category = factor(rep("change", J)), row.names = paste0("g", seq_len(J))
    )
    S4Vectors::metadata(res) <- list(
        basis = timeBasis("fourier", K = 2), coef = coef, vcov = vcov
    )
    list(res = res, truth = truth)
}

ari <- function(a, b) {
    t <- table(a, b)
    s <- function(x) sum(choose(x, 2))
    e <- s(rowSums(t)) * s(colSums(t)) / choose(sum(t), 2)
    (s(t) - e) / ((s(rowSums(t)) + s(colSums(t))) / 2 - e)
}

w <- 2 * pi / 24
shapes <- cbind(
    c(1, 0, 0, 0.3),
    c(cos(8 * w), 0.3, sin(8 * w), 0),
    c(cos(16 * w), -0.3, sin(16 * w), 0.3)
)

test_that("heteroscedastic clusters are recovered better than by k-means", {
    f <- fakeFit(600, shapes, c(0.4, 0.3, 0.3), sdrange = c(0.05, 1))
    set.seed(1)
    cl <- clusterCurves(f$res, K = 2:5, flat = FALSE, nstart = 2)
    md <- S4Vectors::metadata(cl)
    expect_equal(nlevels(cl$cluster), 3L)
    expect_equal(md$criteria$Keff[which.min(md$criteria$BIC)], 3L)
    ## numbered by the peak time of the mean curve
    expect_false(is.unsorted(md$grid[max.col(t(md$meanCurve))]))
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
        S4Vectors::metadata(a)$centers, S4Vectors::metadata(b)$centers
    )
})

test_that("a single cloud is one cluster and zero curves go to cluster 0", {
    f <- fakeFit(500, shapes[, 1, drop = FALSE], 1, seed = 4)
    set.seed(1)
    cl <- clusterCurves(f$res, K = 1:4, flat = FALSE, nstart = 2)
    expect_equal(nlevels(cl$cluster), 1L)
    ## half of the features have a zero curve
    g <- fakeFit(600, cbind(shapes[, 2], 0 * shapes[, 1]), c(0.5, 0.5), seed = 6)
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
    ## pointwise bands of the mean curves: normal quantiles (no df stored)
    hw <- function(level) {
        set.seed(2)
        m <- S4Vectors::metadata(clusterCurves(res, K = 2, nstart = 1, level = level))
        m$upper - m$meanCurve
    }
    expect_equal(hw(0.95) / hw(0.5), 0 * hw(0.5) + qnorm(0.975) / qnorm(0.75))
})

test_that("shape = TRUE recovers shapes across amplitudes, shape = FALSE does not", {
    sh <- cbind(
        shapes[, 2], shapes[, 2] + 0.5 * shapes[, 3], shapes[, 2] - 0.5 * shapes[, 3]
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
    f <- fakeFit(800, cbind(shapes, c(0, 1, 0, -1)), c(0.4, 0.3, 0.3, 0.005),
        sdrange = c(0.03, 0.6), seed = 2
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
    GE <- gr$Gh %*% ev$vectors[, ev$values > 1e-10 * max(ev$values), drop = FALSE]
    cc <- .curveCoords(S4Vectors::metadata(f$res), rbind(-GE, GE), c(3:6, 7:10))
    j <- which(!is.na(cl$cluster))[1]
    k <- as.character(cl$cluster[j])
    expect_equal(
        cl$misfit[j],
        stats::mahalanobis(cc$Z[j, ], md$centers[k, ], md$cov[, , k] + cc$V[, , j])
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
    res <- compareCurves(se, basis = timeBasis("bspline", df = 4), method = "test")
    cl <- clusterCurves(res, K = 2, features = res$category != "arrhythmic", nstart = 1)
    md <- S4Vectors::metadata(cl)
    expect_identical(colnames(md$coef), paste0("s", 1:4))
    expect_identical(range(md$grid), c(14, 58))
    ## the coefficients are those of the mean curves on the grid: the basis
    ## functions centred over the time range, as the curves are
    b <- S4Vectors::metadata(res)$basis
    cu <- sweep(jera:::.evalBasis(b, md$grid), 2, jera:::.centredGram(b)$m) %*% t(md$coef)
    expect_equal(unname(cu), unname(md$meanCurve), tolerance = 1e-10)
})
