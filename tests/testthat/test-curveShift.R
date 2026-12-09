test_that("curveShift recovers a known shift, its sign and a rescaling", {
    set.seed(1)
    res <- compareCurves(simulateCurves(40), method = "test", basis = timeBasis("fourier", K = 2))
    md <- S4Vectors::metadata(res)
    iA <- md$gcols$basis[[1]]
    iB <- md$gcols$basis[[2]]
    ## feature 1: B = A shifted 3 h later; 2: shifted -5 h and halved;
    ## 3: B an unrelated curve; small covariances
    a <- c(1, 0.3, 0.5, -0.2)
    md$coef[1, iA] <- md$coef[2, iA] <- md$coef[3, iA] <- a
    md$coef[1, iB] <- .shiftMatrix(md$basis, 3) %*% a
    md$coef[2, iB] <- 0.5 * .shiftMatrix(md$basis, -5) %*% a
    md$coef[3, iB] <- c(-0.2, 1, -0.6, 0.4)
    for (i in 1:3) md$vcov[i, , ] <- diag(0.002, dim(md$vcov)[2])
    S4Vectors::metadata(res) <- md
    sh <- curveShift(res, features = 1:3)
    expect_equal(sh$delta[1], 3)
    expect_gt(sh$pShift[1], 0.5)
    expect_lt(sh$pShift[2], 1e-4) # the amplitude differs
    expect_equal(sh$deltaScale[2], -5)
    expect_equal(sh$scale[2], 0.5, tolerance = 0.01)
    expect_gt(sh$pShiftScale[2], 0.5)
    expect_lt(sh$pShiftScale[3], 1e-4)
    expect_true(sh$deltaLower[1] <= 3 && sh$deltaUpper[1] >= 3)
    expect_true(sh$deltaUpper[1] - sh$deltaLower[1] < 2)
    ## profile intervals: F critical values on the df of the fit, the
    ## chi-square ones without or at infinite df
    ci <- function(df, level = 0.95) {
        S4Vectors::metadata(res)["df"] <- list(df)
        as.matrix(curveShift(res, features = 1:3, level = level)[, c("deltaLower", "deltaUpper")])
    }
    expect_equal(ci(NULL), ci(rep(Inf, 40)))
    expect_equal(ci(rep(4, 40)), ci(NULL, pchisq(qf(0.95, 1, 4), 1)))
    expect_gt(diff(ci(rep(4, 40))[1, ]), diff(ci(NULL)[1, ]))
    S4Vectors::metadata(res) <- md
    ## the same sign as curveTimes: positive is later in B
    ct <- curveTimes(res, "on", features = 1, nsim = 20)
    expect_equal(ct$onShift, 3, tolerance = 0.1)
    pr <- S4Vectors::metadata(sh)$prior
    expect_equal(sum(pr$weight), 1)
    ## a shift of -13 h: +11 within (-12, 12], -13 within half a period of -6
    md$coef[1, iB] <- .shiftMatrix(md$basis, -13) %*% a
    S4Vectors::metadata(res) <- md
    expect_equal(curveShift(res, features = 1, scale = FALSE)$delta, 11)
    s6 <- curveShift(res, features = 1, scale = FALSE, center = -6)
    expect_equal(s6$delta, -13)
    expect_equal(s6$postDelta, -13, tolerance = 0.1)
    expect_true(s6$deltaLower <= -13 && s6$deltaUpper >= -13)
})

test_that("the shift-and-scale fit finds the least-squares scale in hard cases", {
    ## group B measured 1e8 times more precisely: alternating steps in the
    ## curve and the scale barely move at s = 1, the exact fit is s = 2
    o <- .shiftProfile(c(1, 0, 2, 0), diag(c(1, 1, 1e-8, 1e-8)), list(diag(2)), TRUE)
    expect_equal(o$s, 2, tolerance = 1e-6)
    expect_lt(o$Qs, 1e-10)
    expect_equal(o$Q, 1, tolerance = 1e-6)
    ## scales far from 1, with a shift and unequal variances
    a <- c(1, 0.3)
    R <- .shiftMatrix(timeBasis("fourier", K = 1), 5)
    for (sc in c(0.02, 50)) {
        o <- .shiftProfile(c(a, sc * R %*% a), diag(c(0.01, 0.01, 1e-4, 1)), list(R), TRUE)
        expect_equal(o$s, sc, tolerance = 1e-6)
        expect_lt(o$Qs, 1e-10)
    }
    ## two minima of the residual: the lower one is found (near 0.02;
    ## the other, near 1.95, has a residual of 9.8)
    o <- .shiftProfile(c(1, 1, 0.02, 2), diag(c(0.1, 0.001, 1e-6, 1)), list(diag(2)), TRUE)
    expect_equal(o$s, 0.02, tolerance = 0.01)
    expect_lt(o$Qs, 3.9205)
    ## two minima of nearly the same depth, the higher one at scale 0
    o <- .shiftProfile(
        c(-1.934, 1.176, 1.618, 1.287),
        diag(c(7.09537, 0.66182, 3.05478, 7.82586)), list(diag(2)), TRUE
    )
    expect_equal(o$s, 1.925965, tolerance = 1e-5)
    expect_equal(o$Qs, 1.064827, tolerance = 1e-6)
    ## ten coefficients per curve and tiny variances: the determinants
    ## behind the stationary points are of the order of 1e180
    o <- .shiftProfile(c(rep(1, 10), rep(2, 10)), diag(1e-18, 20), list(diag(10)), TRUE)
    expect_equal(o$s, 2, tolerance = 1e-6)
    ## a flat curve in one group is the end of the range: scale 0 or Inf
    o <- .shiftProfile(c(1, 0, 1, 0, 0, 0, 0, 0), diag(1e-18, 8), list(diag(4)), TRUE)
    expect_identical(c(o$s, o$Qs), c(0, 0))
    o <- .shiftProfile(c(0, 0, 1, 0.5), diag(0.01, 4), list(diag(2)), TRUE)
    expect_identical(o$s, Inf)
    expect_lt(o$Qs, 1e-10)
    ## the residual with the scale is never above that of the pure shift,
    ## and it is the lowest over a fine grid of scales, ends included
    ## (c_A = cos(phi) a, c_B = sin(phi) R a, scale = tan(phi))
    set.seed(9)
    V <- crossprod(matrix(stats::rnorm(64), 8)) / 50
    cc <- stats::rnorm(8)
    Rm <- lapply(c(0, 3, 9, 15), \(d) {
        .shiftMatrix(timeBasis("fourier", K = 2), d)
    })
    o <- .shiftProfile(cc, V, Rm, TRUE)
    expect_true(all(o$Qs <= o$Q + 1e-10))
    W <- solve(V)
    brute <- vapply(Rm, \(R) {
        min(vapply(seq(0, pi / 2, length.out = 2001), \(phi) {
            M <- rbind(cos(phi) * diag(4), sin(phi) * R)
            e <- cc - M %*% solve(crossprod(M, W %*% M), crossprod(M, W %*% cc))
            drop(crossprod(e, W %*% e))
        }, 0))
    }, 0)
    expect_true(all(o$Qs <= brute * (1 + 1e-8)))
    expect_equal(o$Qs, brute, tolerance = 1e-4)
})

test_that("curveShift summarises sets and refuses non-Fourier bases", {
    set.seed(2)
    res <- compareCurves(simulateCurves(150), method = "test", basis = timeBasis("fourier", K = 2))
    f <- which(res$category %in% c("unchanged", "change"))
    sets <- list(a = rownames(res)[f[1:20]], b = f[21:40], tiny = rownames(res)[f[1:3]])
    sh <- curveShift(res, features = f, sets = sets)
    st <- S4Vectors::metadata(sh)$sets
    expect_identical(rownames(st), c("a", "b"))
    expect_true(all(st$p > 0 & st$p <= 1))
    expect_true(all(st$lower <= st$delta & st$delta <= st$upper))
    expect_true(all(st$inflation > 0))
    expect_true(all(abs(sh$postDelta) <= 12, na.rm = TRUE))
    rb <- compareCurves(simulateCurves(30), method = "test", basis = timeBasis("bspline", df = 4))
    expect_error(curveShift(rb), "Fourier basis of one period")
})

test_that("the set variance adds correlated noise with the sign of the phases", {
    ## 20 features, posterior vectors v, derivatives A (2 x 4 each)
    set.seed(3)
    n <- 20
    v <- matrix(rnorm(2 * n, 0, 0.3), n)
    a <- matrix(rnorm(8), 2)
    E0 <- matrix(rnorm(n * 12), n)
    E0 <- E0 / sqrt(rowSums(E0^2))
    same <- array(rep(a, each = n), c(n, 2, 4))
    ## independent residuals: inflation near 1
    s0 <- .shiftSets(list(s = 1:10), as.character(1:n), 1:n, v, same, E0, 24, 0, 5, 0.95)
    ## identical residuals (rho = 1), in phase: noise adds m^2 - m terms
    E1 <- E0
    E1[1:10, ] <- rep(E0[1, ], each = 10)
    s1 <- .shiftSets(list(s = 1:10), as.character(1:n), 1:n, v, same, E1, 24, 0, 5, 0.95)
    expect_gt(s1$inflation, s0$inflation + 1)
    ## half of the set anti-phased (A_j = -A_i): the correlated noise cancels
    anti <- same
    anti[6:10, , ] <- -anti[6:10, , ]
    s2 <- .shiftSets(list(s = 1:10), as.character(1:n), 1:n, v, anti, E1, 24, 0, 5, 0.95)
    expect_lt(s2$inflation, s1$inflation)
    expect_true(s2$inflation < s0$inflation + 0.5)
})

test_that("circular values are reported within half a period of the centre", {
    expect_equal(.wrapPeriod(c(-13, -12, 0, 11.5, 12, 25), 0, 24), c(11, -12, 0, 11.5, -12, 1))
    expect_equal(.wrapPeriod(c(-13, 5.9, 6, 11), -6, 24), c(-13, 5.9, -18, -13))
})
