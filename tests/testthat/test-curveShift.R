test_that("curveShift recovers a known shift, its sign and a rescaling", {
    set.seed(1)
    res <- compareCurves(
        simulateCurves(40),
        method = "test",
        basis = timeBasis("fourier", K = 2)
    )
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
    for (i in 1:3) {
        md$vcov[i, , ] <- diag(0.002, dim(md$vcov)[2])
    }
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
        as.matrix(curveShift(res, features = 1:3, level = level)[, c(
            "deltaLower",
            "deltaUpper"
        )])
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
    o <- .shiftProfile(
        c(1, 0, 2, 0),
        diag(c(1, 1, 1e-8, 1e-8)),
        list(diag(2)),
        TRUE
    )
    expect_equal(o$s, 2, tolerance = 1e-6)
    expect_lt(o$Qs, 1e-10)
    expect_equal(o$Q, 1, tolerance = 1e-6)
    ## scales far from 1, with a shift and unequal variances
    a <- c(1, 0.3)
    R <- .shiftMatrix(timeBasis("fourier", K = 1), 5)
    for (sc in c(0.02, 50)) {
        o <- .shiftProfile(
            c(a, sc * R %*% a),
            diag(c(0.01, 0.01, 1e-4, 1)),
            list(R),
            TRUE
        )
        expect_equal(o$s, sc, tolerance = 1e-6)
        expect_lt(o$Qs, 1e-10)
    }
    ## two minima of the residual: the lower one is found (near 0.02;
    ## the other, near 1.95, has a residual of 9.8)
    o <- .shiftProfile(
        c(1, 1, 0.02, 2),
        diag(c(0.1, 0.001, 1e-6, 1)),
        list(diag(2)),
        TRUE
    )
    expect_equal(o$s, 0.02, tolerance = 0.01)
    expect_lt(o$Qs, 3.9205)
    ## two minima of nearly the same depth, the higher one at scale 0
    o <- .shiftProfile(
        c(-1.934, 1.176, 1.618, 1.287),
        diag(c(7.09537, 0.66182, 3.05478, 7.82586)),
        list(diag(2)),
        TRUE
    )
    expect_equal(o$s, 1.925965, tolerance = 1e-5)
    expect_equal(o$Qs, 1.064827, tolerance = 1e-6)
    ## ten coefficients per curve and tiny variances: the determinants
    ## behind the stationary points are of the order of 1e180
    o <- .shiftProfile(
        c(rep(1, 10), rep(2, 10)),
        diag(1e-18, 20),
        list(diag(10)),
        TRUE
    )
    expect_equal(o$s, 2, tolerance = 1e-6)
    ## a flat curve in one group is the end of the range: scale 0 or Inf
    o <- .shiftProfile(
        c(1, 0, 1, 0, 0, 0, 0, 0),
        diag(1e-18, 8),
        list(diag(4)),
        TRUE
    )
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
    brute <- vapply(
        Rm,
        \(R) {
            min(vapply(
                seq(0, pi / 2, length.out = 2001),
                \(phi) {
                    M <- rbind(cos(phi) * diag(4), sin(phi) * R)
                    e <- cc -
                        M %*%
                            solve(crossprod(M, W %*% M), crossprod(M, W %*% cc))
                    drop(crossprod(e, W %*% e))
                },
                0
            ))
        },
        0
    )
    expect_true(all(o$Qs <= brute * (1 + 1e-8)))
    expect_equal(o$Qs, brute, tolerance = 1e-4)
})

test_that("curveShift summarises sets and refuses non-Fourier bases", {
    set.seed(2)
    res <- compareCurves(
        simulateCurves(150),
        method = "test",
        basis = timeBasis("fourier", K = 2)
    )
    f <- which(res$category %in% c("unchanged", "change"))
    sets <- list(
        a = rownames(res)[f[1:20]],
        b = f[21:40],
        tiny = rownames(res)[f[1:3]],
        every = f
    )
    sh <- curveShift(res, features = f, sets = sets)
    st <- S4Vectors::metadata(sh)$sets
    expect_identical(rownames(st), c("a", "b", "every"))
    expect_true(all(st$p[1:2] > 0 & st$p[1:2] <= 1))
    expect_true(all(st$lower <= st$delta & st$delta <= st$upper))
    expect_true(all(st$inflation[1:2] > 0))
    ## a set of every feature: D = 0 with no variance, no test
    expect_true(all(is.na(unlist(st["every", c("inflation", "stat", "p")]))))
    expect_true(all(abs(sh$postDelta) <= 12, na.rm = TRUE))
    rb <- compareCurves(
        simulateCurves(30),
        method = "test",
        basis = timeBasis("bspline", df = 4)
    )
    expect_error(curveShift(rb), "Fourier basis of one period")
})

test_that("curveShift keeps the features' results of main where the shifts have three or more support points", {
    ## #129: values of main 63d8926 for a fit whose distribution of the
    ## shifts has seven support points; the snapshot harness checks that
    ## they are identical. limma on log counts, so that the stored values
    ## do not depend on the version of edgeR (cf. #60)
    set.seed(2)
    se <- simulateCurves(150)
    SummarizedExperiment::assay(se, "logc") <- log2(
        SummarizedExperiment::assay(se) + 1
    )
    res <- compareCurves(
        se,
        assay = "logc",
        engine = "limma",
        method = "test",
        basis = timeBasis("fourier", K = 2)
    )
    f <- which(res$category %in% c("unchanged", "change"))
    sh <- curveShift(res, features = f, sets = list(a = f[1:20], b = f[21:40]))
    x <- as.data.frame(sh)
    expect_equal(
        colSums(x),
        c(
            delta = -51,
            deltaLower = -118.5,
            deltaUpper = 27.75,
            pShift = 15.0439190108756,
            qShift = 15.7146712296577,
            scale = 43.9930305234958,
            deltaScale = -51,
            pShiftScale = 18.0760253765567,
            qShiftScale = 21.5871539500117,
            postDelta = -50.7880918895154,
            postR = 36.7099749185143
        ),
        tolerance = 1e-8
    )
    expect_equal(
        unlist(x[
            c(1, 25),
            c("pShift", "scale", "pShiftScale", "postDelta", "postR")
        ]),
        c(
            pShift1 = 0.000158692645149757,
            pShift2 = 0.990252375216877,
            scale1 = 1.73170998417704,
            scale2 = 1.00575104469857,
            pShiftScale1 = 0.0551918329134977,
            pShiftScale2 = 0.946498146197109,
            postDelta1 = -5.34127799632647,
            postDelta2 = -0.179320645016347,
            postR1 = 0.99946019340736,
            postR2 = 0.998816823699815
        ),
        tolerance = 1e-8
    )
    md <- S4Vectors::metadata(sh)
    w <- md$prior$weight
    expect_identical(
        which(w > 1e-6),
        c(9L, 10L, 27L, 28L, 35L, 47L, 48L, 49L, 50L, 51L, 65L, 66L)
    )
    expect_equal(
        w[w > 1e-6],
        c(
            0.0144379839137655,
            0.0218532419077968,
            0.0435881181065881,
            0.0964794520034735,
            0.0900697874889245,
            0.00293950954459449,
            0.395728935344998,
            1.71702022224285e-05,
            0.226253196788084,
            0.0797896572810878,
            8.15229704947122e-05,
            0.0287614244477537
        ),
        tolerance = 1e-8
    )
    expect_equal(
        md$global,
        c(delta = -0.995802208069373, R = 0.790842062558818),
        tolerance = 1e-8
    )
    st <- md$sets
    ## the sets from the composite profile and its test (#130), R as in main
    ## 63d8926; the test as in the prototype of jera-analysis bench_shift
    expect_equal(
        as.list(st[, c(
            "delta",
            "lower",
            "upper",
            "R",
            "inflation",
            "stat",
            "df",
            "p",
            "q"
        )]),
        list(
            delta = c(-0.754952371789622, -1.31591108113993),
            lower = c(-2.41611587257998, -2.75074800862349),
            upper = c(0.89825640323637, 0.120082601777247),
            R = c(0.715481074262252, 0.874618273518816),
            inflation = c(1.01148068144558, 1.01094424695833),
            stat = c(0.35151374333727, 0.334594024952442),
            df = c(8.8076785249876, 10.7514994290384),
            p = c(0.568165868527973, 0.574882767174294),
            q = c(0.574882767174294, 0.574882767174294)
        ),
        tolerance = 1e-8
    )
})

test_that("the set variance adds correlated noise with the sign of the phases", {
    ## 20 features of one harmonic, group B shifted by about 1 h; the set
    ## 1:10 in phase, the others spread; residuals over 12 samples
    set.seed(3)
    n <- 20
    P <- 24
    grid <- seq(-12, 11.75, by = 0.25)
    rot <- \(t) {
        matrix(
            c(
                cos(2 * pi * t / P),
                sin(2 * pi * t / P),
                -sin(2 * pi * t / P),
                cos(2 * pi * t / P)
            ),
            2
        )
    }
    Rm <- lapply(grid, rot)
    ph <- c(rep(0, 10), runif(10, 0, 2 * pi))
    items <- lapply(ph, \(a) {
        u <- c(cos(a), sin(a))
        list(cc = c(u, rot(1) %*% u) + rnorm(4, 0, 0.1), V = diag(4) * 0.01)
    })
    test <- \(items, E) {
        Q <- t(vapply(
            items,
            \(it) .shiftProfile(it$cc, it$V, Rm, FALSE)$Q,
            grid
        ))
        prof <- \(i) {
            .setProfile(
                Q[i, , drop = FALSE],
                items[i],
                Rm,
                E[i, , drop = FALSE],
                grid,
                P,
                0,
                0.95
            )
        }
        all <- prof(seq_len(n))
        .shiftSets(
            list(s = 1:10),
            as.character(1:n),
            1:n,
            matrix(0, n, 2),
            E,
            P,
            5,
            prof,
            all
        )
    }
    E0 <- matrix(rnorm(n * 12), n)
    E0 <- E0 / sqrt(rowSums(E0^2))
    ## independent residuals: inflation near 1
    s0 <- test(items, E0)
    ## identical residuals (rho = 1), in phase: the noise adds up
    E1 <- E0
    E1[1:10, ] <- rep(E0[1, ], each = 10)
    s1 <- test(items, E1)
    expect_gt(s1$inflation, s0$inflation + 1)
    ## half of the set anti-phased (c_j = -c_i, the same profile, scores of
    ## opposite sign): the correlated noise cancels
    anti <- items
    for (i in 6:10) {
        anti[[i]]$cc <- -anti[[i]]$cc
    }
    s2 <- test(anti, E1)
    expect_lt(s2$inflation, s1$inflation)
    expect_true(s2$inflation < s0$inflation + 0.5)
})

test_that("the set test holds where the other features curve down", {
    ## f = 2: the other features' curvature at the shift of all is negative;
    ## Var D = ((1 - f)^2 4 J + f^2 V_R) / (2 H)^2 = 6 / 16, D = 0.5
    all <- list(
        J = 1,
        delta = 0,
        d1 = c(1, -1, 0.5, 0.5),
        d2 = c(2, 2, -1, -1),
        a = matrix(0, 4, 2)
    )
    s <- list(J = 1, Jw = 1, H = 2, nu = 3, delta = 0.5, a = matrix(0, 2, 2))
    E <- matrix(0, 4, 3)
    expect_equal(
        .setWald(s, all, 1:2, E, crossprod(E, all$a), 24),
        c(1, 0.25 / 0.375, 3)
    )
})

test_that("circular values are reported within half a period of the centre", {
    expect_equal(
        .wrapPeriod(c(-13, -12, 0, 11.5, 12, 25), 0, 24),
        c(11, -12, 0, 11.5, -12, 1)
    )
    expect_equal(.wrapPeriod(c(-13, 5.9, 6, 11), -6, 24), c(-13, 5.9, -18, -13))
})

test_that("sets are compared whatever the support of the distribution of the shifts", {
    ## no shift at all (#129): with step 1 and center 0.5 the grid has no
    ## point at 0 and the distribution of the shifts sits on -0.5 and 0.5;
    ## the test on the profiles does not use it
    res <- noShiftFit()
    sh <- curveShift(res, step = 1, center = 0.5, sets = noShiftHalves(res))
    st <- S4Vectors::metadata(sh)$sets
    expect_true(all(st$p > 0.05 & st$p <= 1))
    expect_true(all(st$df > 10))
    expect_true(all(st$inflation > 0))
    ## group B a copy of group A: one support point and scores of 0; the
    ## sets' shifts are 0, with an arc, and the test has no noise to use
    res <- noShiftFit(copy = TRUE)
    for (g in list(c(1, 0.25), c(0.25, 0))) {
        expect_no_warning(
            sh <- curveShift(
                res,
                step = g[1],
                center = g[2],
                sets = noShiftHalves(res)
            )
        )
        st <- S4Vectors::metadata(sh)$sets
        expect_equal(st$size, c(150, 149))
        expect_true(all(is.na(as.matrix(st[, c(
            "inflation",
            "stat",
            "p",
            "q"
        )]))))
        expect_true(all(abs(st$delta) < 0.1))
        expect_true(all(st$lower <= st$delta & st$delta <= st$upper))
    }
})

test_that("the crossing of a set's profile is exact on a parabola", {
    ## CL = 10 (t - 0.3)^2 on the grid of step 0.25: from the estimate 0.3
    ## a rise of 10 is reached at distance 1 on each side, between grid
    ## points (the chord would stop short)
    grid <- seq(-12, 11.75, by = 0.25)
    CL <- 10 * .wrapPeriod(grid - 0.3, 0, 24)^2
    g <- which(grid == 0.25)
    for (dir in c(1L, -1L)) {
        expect_equal(.profileCrossing(CL, grid, 24, g, 0.05, 0, 10, NA, dir), 1)
    }
    ## within the first step the distance from the estimate's parabola
    expect_identical(
        .profileCrossing(CL, grid, 24, g, 0.05, 0, 0.01, 0.0316, 1L),
        0.0316
    )
    ## never reached
    expect_true(is.na(.profileCrossing(CL, grid, 24, g, 0.05, 0, 1e4, NA, 1L)))
    expect_equal(
        .parabolaCross(c(0, 0.5, 1), 3 * c(0, 0.5, 1)^2, 2),
        sqrt(2 / 3)
    )
    expect_true(is.na(.parabolaCross(c(0, 0.5, 1), c(0, 1, 2), 5)))
    ## falling at t[2] on uneven points: the root of the parabola, not the chord
    expect_equal(
        .parabolaCross(c(0, 0.25, 1.5), c(0.2, 0, 2), 1),
        0.25 + (0.4 + sqrt(6.56)) / 3.2
    )
    ## t[2] on the threshold, falling there: the later root (1 + 1.25 u^2 -
    ## 0.75 u stays below 1 up to u = 0.6), not t[2]
    expect_equal(.parabolaCross(c(0, 1, 2), c(3, 1, 1.5), 1), 1.6)
    ## a flat profile: the whole period
    expect_equal(
        .setProfile(matrix(5, 4, 96), NULL, NULL, NULL, grid, 24, 0, 0.95)$ci,
        c(-12, -12, 12)
    )
    ## a grid of two points: no curvature, the whole period
    expect_equal(
        .setProfile(
            rbind(c(1, 0)),
            NULL,
            NULL,
            NULL,
            c(-12, 0),
            24,
            0,
            0.95
        )$ci,
        c(0, -12, 12)
    )
})

test_that("a set's profile has the seam's gap and every low point", {
    ## a period the step does not divide: the gap across the seam is 1.5
    P <- 24.5
    grid <- seq(-P / 2, P / 2 - 1, by = 1)
    expect_equal(
        .parabola(
            c(-1.5, 0, 1),
            rbind(3 * c(-1.5, 0, 1)^2 + 2 * c(-1.5, 0, 1))
        ),
        list(b = 2, c = 3)
    )
    CL <- 10 * .wrapPeriod(grid + P / 2, 0, P)^2
    ## a rise of 90 at distance 3 on each side, the left one across the seam
    for (dir in c(1L, -1L)) {
        expect_equal(.profileCrossing(CL, grid, P, 1L, 0, 0, 90, NA, dir), 3)
    }
    ## two features, one harmonic, no correlated noise
    rot <- \(t) {
        matrix(
            c(
                cos(2 * pi * t / P),
                sin(2 * pi * t / P),
                -sin(2 * pi * t / P),
                cos(2 * pi * t / P)
            ),
            2
        )
    }
    it <- list(cc = c(1, 0, 1, 0), V = diag(4))
    prof <- \(Q, grid, P) {
        .setProfile(
            Q,
            list(it, it),
            lapply(grid, rot),
            matrix(0, 2, 3),
            grid,
            P,
            0,
            0.95
        )$ci
    }
    ## the minimum at the seam stays there
    u <- .wrapPeriod(grid + P / 2, 0, P)
    expect_equal(
        prof(rbind(10 * u^2, 20 * u^2 - u), grid, P)[1],
        -P / 2 + 1 / 60
    )
    ## a second minimum as low, 6 h away, is in the arc
    P <- 24
    grid <- seq(-12, 11.75, by = 0.25)
    Q <- t(vapply(
        c(0.2, -0.2),
        \(m) {
            10 *
                pmin(
                    .wrapPeriod(grid - m, 0, P)^2,
                    .wrapPeriod(grid - m - 6, 0, P)^2
                )
        },
        grid
    ))
    pr <- prof(Q, grid, P)
    expect_equal(pr[1], 0)
    expect_true(pr[2] < 0 && pr[3] >= 6 && pr[3] - pr[2] < 24)
    ## two identical profiles with minima 6 h apart (the review of #141):
    ## the arc ends where the second component crosses, not at a grid point
    q <- 10 * pmin(.wrapPeriod(grid, 0, P)^2, .wrapPeriod(grid - 6, 0, P)^2)
    h <- sqrt(stats::qchisq(0.95, 1) / 20)
    expect_equal(prof(rbind(q, q), grid, P), c(0, -h, 6 + h))
    ## a second component whose outer point lies on the threshold, where the
    ## walk from the point inside rounds the threshold below it: the arc
    ## ends at that point (it was NA, the whole period)
    CL <- rep(100, 24)
    CL[c(13, 18, 19)] <- c(0, 0.55, 2.97)
    expect_lt(0.55 + (2.97 - 0.55), 2.97)
    expect_equal(.profileArc(CL, -12:11, 24, 13L, 0, 0, 2.97, 0.5), c(-0.5, 6))
    ## identical profiles have scores 0 at the minimum: the likelihood
    ## interval, where CL = 20 u^2 rises by the chi-square quantile
    h <- sqrt(stats::qchisq(0.95, 1) / 20)
    expect_equal(prof(rbind(10 * grid^2, 10 * grid^2), grid, P), c(0, -h, h))
})

test_that("a set's interval widens with correlated noise in phase", {
    ## 10 features of one harmonic in phase, group B shifted by about 1 h,
    ## residuals over 12 samples. The profiles stay the same, so any change
    ## of the width comes from J's correlation term, not from the floor
    set.seed(3)
    P <- 24
    grid <- seq(-12, 11.75, by = 0.25)
    rot <- \(t) {
        matrix(
            c(
                cos(2 * pi * t / P),
                sin(2 * pi * t / P),
                -sin(2 * pi * t / P),
                cos(2 * pi * t / P)
            ),
            2
        )
    }
    Rm <- lapply(grid, rot)
    items <- lapply(1:10, \(i) {
        list(
            cc = c(1, 0, rot(1) %*% c(1, 0)) + rnorm(4, 0, 0.1),
            V = diag(4) * 0.01
        )
    })
    Q <- t(vapply(items, \(it) .shiftProfile(it$cc, it$V, Rm, FALSE)$Q, grid))
    width <- \(items, E) {
        diff(.setProfile(Q, items, Rm, E, grid, P, 0, 0.95)$ci[2:3])
    }
    E0 <- matrix(rnorm(120), 10)
    E0 <- E0 / sqrt(rowSums(E0^2))
    ## identical residuals (rho = 1): the noise of the set adds up
    E1 <- matrix(rep(E0[1, ], each = 10), 10)
    expect_gt(width(items, E1), 1.5 * width(items, E0))
    ## half of the set anti-phased (c_j = -c_i: the same profile, scores of
    ## opposite sign): the correlated noise cancels
    anti <- items
    for (i in 6:10) {
        anti[[i]]$cc <- -anti[[i]]$cc
    }
    expect_lt(width(anti, E1), width(items, E0) * 1.1)
})

test_that("a set's shift and interval come from its features' profiles", {
    ## #130: half of the features shifted by 2 h in group B; the mean
    ## posterior vectors were pulled towards the global shift (1.88 and
    ## 0.11 with intervals that missed 2 and 0), the profiles are not
    set.seed(1)
    se <- simulateCurves(
        300,
        times = seq(0, 22, by = 2),
        nRep = 3,
        period = 24,
        individualSD = 0.1,
        prop = c(arrhythmic = 0, unchanged = 1, change = 0, gain = 0, loss = 0)
    )
    rd <- SummarizedExperiment::rowData(se)
    B <- se$group == "B"
    f <- seq(1, 300, by = 2)
    w <- 2 * pi * se$time[B] / 24
    eta <- rowMeans(rd$curveA[f, ]) +
        rd$ampA[f] *
            cos(2 * pi * outer(-(rd$phaseA[f] + 2), se$time[B], "+") / 24)
    ## the individual effects of simulateCurves() (sd 0.1 on level, cos and
    ## sin), so that both groups have the noise the fit assumes
    ib <- as.integer(factor(se$individual[B]))
    u <- array(rnorm(150 * 9, 0, 0.1), c(150, 3, 3))
    eta <- eta +
        u[, ib, 1] +
        u[, ib, 2] * rep(cos(w), each = 150) +
        u[, ib, 3] * rep(sin(w), each = 150)
    SummarizedExperiment::assay(se)[f, B] <- rnbinom(
        length(eta),
        mu = 2^eta,
        size = 20
    )
    res <- compareCurves(
        se,
        basis = timeBasis("fourier", K = 2),
        individual = "individual",
        method = "mash"
    )
    use <- rownames(res)[res$category %in% c("unchanged", "change")]
    sets <- list(
        shifted = intersect(rownames(res)[f], use),
        unshifted = intersect(rownames(res)[-f], use)
    )
    st <- S4Vectors::metadata(curveShift(res, sets = sets))$sets
    expect_equal(st$delta, c(2, 0), tolerance = 0.06)
    expect_true(all(st$lower <= c(2, 0) & c(2, 0) <= st$upper))
    expect_true(all(st$upper - st$lower < 0.5))
    ## each half differs from the shift of all features, about 1 h
    expect_true(all(st$p < 1e-3))
})

test_that("curveShift leaves out a feature whose covariance is not positive definite", {
    set.seed(5)
    res <- compareCurves(
        simulateCurves(40),
        method = "test",
        basis = timeBasis("fourier", K = 2)
    )
    md <- S4Vectors::metadata(res)
    ## feature 2: positive variances, a correlation of 2 between them
    j <- c(md$gcols$basis[[1]][1], md$gcols$basis[[2]][1])
    md$vcov[2, j[1], j[2]] <- md$vcov[2, j[2], j[1]] <- 2 *
        sqrt(prod(diag(md$vcov[2, j, j])))
    bad <- res
    S4Vectors::metadata(bad) <- md
    sh <- curveShift(bad, features = 1:6, scale = FALSE)
    expect_true(is.na(sh$delta[2]))
    cols <- c("delta", "deltaLower", "deltaUpper", "pShift")
    ## the other features keep their profile results (the prior changes)
    good <- curveShift(res, features = 1:6, scale = FALSE)
    expect_equal(as.data.frame(sh)[-2, cols], as.data.frame(good)[-2, cols])
})

test_that("curveShift gives a table without rows when no feature is selected", {
    set.seed(1)
    se <- simulateCurves(60)
    K2 <- timeBasis("fourier", K = 2)
    res <- compareCurves(se, method = "test", basis = K2)
    full <- curveShift(res, features = 1:3)
    ## a fit without rhythmic features: its default selection is empty
    y <- SummarizedExperiment::assay(se)
    SummarizedExperiment::assay(se) <- array(
        rpois(length(y), 200),
        dim(y),
        dimnames(y)
    )
    flat <- compareCurves(se, method = "test", basis = K2)
    expect_true(all(flat$category == "arrhythmic"))
    none <- list(
        curveShift(res, features = integer(0)),
        curveShift(res, features = FALSE),
        curveShift(flat)
    )
    for (sh in none) {
        expect_s4_class(sh, "DataFrame")
        expect_identical(nrow(sh), 0L)
        expect_identical(colnames(sh), colnames(full))
        expect_identical(vapply(sh, class, ""), vapply(full, class, ""))
        ## as for features of which none is estimable
        expect_identical(S4Vectors::metadata(sh), list())
    }
})

test_that("curveShift: a p-value per feature in a fit without residual df", {
    set.seed(5)
    res <- compareCurves(
        simulateCurves(40),
        method = "test",
        basis = timeBasis("fourier", K = 2)
    )
    md <- S4Vectors::metadata(res)
    expect_true(all(is.finite(md$df)))
    f <- 1:20
    ## a fit without df, as of engine "DESeq2" (the element is there and
    ## NULL), and one with infinite df for every feature: the same
    ## chi-square tests and intervals
    none <- inf <- res
    mdNone <- md
    mdNone["df"] <- list(NULL)
    S4Vectors::metadata(none) <- mdNone
    S4Vectors::metadata(inf)$df <- rep(Inf, nrow(res))
    shNone <- curveShift(none, features = f)
    shInf <- curveShift(inf, features = f)
    expect_identical(as.data.frame(shNone), as.data.frame(shInf))
    expect_false(anyNA(shNone$pShift))
    expect_identical(anyDuplicated(shNone$pShift), 0L)
    expect_identical(anyDuplicated(shNone$pShiftScale), 0L)
    ## the statistic is that of the F-test of the fit with df: Q = df1 F,
    ## with the four coefficients of a curve less one for the shift
    sh <- curveShift(res, features = f)
    df1 <- length(md$gcols$basis[[1]]) - 1L
    expect_identical(df1, 3L)
    Q <- df1 * stats::qf(sh$pShift, df1, md$df[f], lower.tail = FALSE)
    expect_equal(
        shNone$pShift,
        stats::pchisq(Q, df1, lower.tail = FALSE),
        tolerance = 1e-6
    )
    ## features with and without finite df in one fit
    mix <- res
    S4Vectors::metadata(mix)$df[1:3] <- Inf
    shMix <- curveShift(mix, features = f)
    expect_identical(shMix$pShift[1:3], shInf$pShift[1:3])
    expect_identical(shMix$pShift[-(1:3)], sh$pShift[-(1:3)])
})

test_that("curveShift: a shift grid of two points, a row per feature", {
    set.seed(5)
    res <- compareCurves(
        simulateCurves(60),
        basis = timeBasis("fourier", K = 2)
    )
    f <- which(res$category %in% c("unchanged", "change"))[1:4]
    expect_false(anyNA(f))
    ## a grid of one point (step above half the period) is an error (#171)
    ## two points: the row of a feature is the one it has when it is
    ## selected alone (its profile, not that of another feature)
    two <- curveShift(res, features = f, step = 12)
    expect_identical(nrow(two), 4L)
    expect_gt(length(unique(two$delta)), 1L)
    for (v in c("delta", "pShift", "pShiftScale")) {
        alone <- vapply(
            f,
            \(i) curveShift(res, features = i, step = 12)[[v]],
            0
        )
        expect_identical(two[[v]], alone)
    }
})
