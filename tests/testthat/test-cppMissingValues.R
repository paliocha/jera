## Missing values in the seven routines of src/mash.cpp (#107): a feature
## with a missing value gets the value the routine defines for it, the
## other features are as without it, and the number of threads plays no
## part.

## 600 features (more than one block of .xdStep()), two coordinates, three
## prior covariances; feature 2 has a missing effect and feature 4 a
## missing variance
.cppInputs <- function() {
    set.seed(107)
    J <- 600L
    R <- 2L
    Z <- matrix(stats::rnorm(J * R), J)
    V <- array(
        c(1, 0.2, 0.2, 1) * rep(stats::runif(J, 0.2, 1), each = 4L),
        c(R, R, J)
    )
    U <- array(c(diag(2), 4 * diag(2), matrix(1, 2, 2)), c(R, R, 3L))
    W <- matrix(stats::runif(J * 3L), J)
    Zn <- Z
    Zn[2L, 1L] <- NA
    Vn <- V
    Vn[1L, 1L, 4L] <- NA
    list(
        J = J,
        Z = Z,
        V = V,
        U = U,
        W = W / rowSums(W),
        Zn = Zn,
        Vn = Vn,
        A = rbind(c(1, 0), c(0, 1), c(1, -1))
    )
}

test_that(".unifStream(): an n or seed that is missing or not from 0 to 2^53 is an error (#107)", {
    msg <- "'n' and 'seed' must be numbers from 0 to 2^53"
    expect_error(.unifStream(Inf, 1), msg, fixed = TRUE)
    expect_error(.unifStream(3, Inf), msg, fixed = TRUE)
    expect_error(.unifStream(3, -Inf), msg, fixed = TRUE)
    expect_error(.unifStream(3, 2^60), msg, fixed = TRUE)
    expect_error(.unifStream(2^60, 1), msg, fixed = TRUE)
    ## the stream itself: in (0, 1), the same for a seed, another for another
    u <- .unifStream(1000, 7)
    expect_true(all(u > 0 & u < 1))
    expect_identical(.unifStream(1000, 7), u)
    expect_false(identical(.unifStream(1000, 8), u))
    expect_error(.unifStream(NA_real_, 1), msg, fixed = TRUE)
    expect_error(.unifStream(3, NA_real_), msg, fixed = TRUE)
    expect_error(.unifStream(-1, 1), msg, fixed = TRUE)
    expect_error(.unifStream(3, -1), msg, fixed = TRUE)
    expect_identical(.unifStream(0, 1), numeric(0))
    expect_length(.unifStream(3, 0), 3L)
})

test_that(".mixLoglik(): NA for a missing effect, -Inf for a missing variance (#107)", {
    d <- .cppInputs()
    ref <- .mixLoglik(d$Z, d$V, d$U)
    expect_false(anyNA(ref))
    for (nt in c(1L, 4L)) {
        expect_identical(.mixLoglik(d$Z, d$V, d$U, nt), ref)
        ll <- .mixLoglik(d$Zn, d$Vn, d$U, nt)
        expect_true(all(is.na(ll[2L, ])))
        ## no component can have produced it: its posterior weight is 0
        expect_identical(ll[4L, ], rep(-Inf, 3L))
        expect_identical(ll[-c(2L, 4L), ], ref[-c(2L, 4L), ])
    }
})

test_that(".mixPosteriorMean(): NA for a feature with a missing effect, variance or weight (#107)", {
    d <- .cppInputs()
    Wn <- d$W
    Wn[6L, 3L] <- NA
    ref <- .mixPosteriorMean(d$Z, d$V, d$U, d$W)
    expect_false(anyNA(ref))
    for (nt in c(1L, 4L)) {
        expect_identical(.mixPosteriorMean(d$Z, d$V, d$U, d$W, nt), ref)
        pm <- .mixPosteriorMean(d$Zn, d$Vn, d$U, Wn, nt)
        expect_true(all(is.na(pm[c(2L, 4L, 6L), ])))
        expect_identical(pm[-c(2L, 4L, 6L), ], ref[-c(2L, 4L, 6L), ])
    }
})

test_that(".cholInverse(): NA for a matrix with a missing value (#107)", {
    d <- .cppInputs()
    ref <- .cholInverse(d$V)
    expect_false(anyNA(ref))
    expect_equal(ref[,, 1L], solve(d$V[,, 1L]), tolerance = 1e-12)
    for (nt in c(1L, 4L)) {
        expect_identical(.cholInverse(d$V, nt), ref)
        inv <- .cholInverse(d$Vn, nt)
        expect_true(all(is.na(inv[,, 4L])))
        expect_identical(inv[,, -4L], ref[,, -4L])
    }
})

test_that(".equivP(): NA for a missing effect, variance or bound, with one and with two coordinates (#107)", {
    d <- .cppInputs()
    ## one coordinate: the noncentral chi-square; two: saddlepoint and series
    for (R in 1:2) {
        r <- seq_len(R)
        Z <- d$Z[, r, drop = FALSE]
        Zn <- d$Zn[, r, drop = FALSE]
        V <- d$V[r, r, , drop = FALSE]
        Vn <- d$Vn[r, r, , drop = FALSE]
        ref <- .equivP(Z, V, 0.25)
        expect_false(anyNA(ref))
        expect_true(all(ref >= 0 & ref <= 1))
        for (nt in c(1L, 4L)) {
            expect_identical(.equivP(Z, V, 0.25, nt), ref)
            p <- .equivP(Zn, Vn, 0.25, nt)
            expect_identical(is.na(p), seq_len(d$J) %in% c(2L, 4L))
            expect_identical(p[-c(2L, 4L)], ref[-c(2L, 4L)])
            expect_identical(.equivP(Z, V, NA_real_, nt), rep(NA_real_, d$J))
        }
    }
})

test_that(".mixLfsr(): NA for a feature with a missing effect, variance or weight (#107)", {
    d <- .cppInputs()
    Wn <- d$W
    Wn[6L, 3L] <- NA
    ref <- .mixLfsr(d$Z, d$V, d$U, d$W, d$A, 0.2)
    expect_false(anyNA(ref$lfsr) || anyNA(ref$exceed))
    for (nt in c(1L, 4L)) {
        expect_identical(.mixLfsr(d$Z, d$V, d$U, d$W, d$A, 0.2, nt), ref)
        lf <- .mixLfsr(d$Zn, d$Vn, d$U, Wn, d$A, 0.2, nt)
        for (v in c("lfsr", "exceed")) {
            expect_true(all(is.na(lf[[v]][c(2L, 4L, 6L), ])))
            expect_identical(
                lf[[v]][-c(2L, 4L, 6L), ],
                ref[[v]][-c(2L, 4L, 6L), ]
            )
        }
        ## a missing size: no probability of exceeding it, the sign as before
        l0 <- .mixLfsr(d$Z, d$V, d$U, d$W, d$A, NA_real_, nt)
        expect_true(all(is.na(l0$exceed)))
        expect_identical(l0$lfsr, ref$lfsr)
    }
})

test_that("a missing value gives NA also where no component has a variance or a weight (#107)", {
    d <- .cppInputs()
    ## the point mass at zero alone: no variance along any contrast
    U0 <- array(0, c(2L, 2L, 1L))
    W1 <- matrix(1, d$J, 1L)
    ref <- .mixLfsr(d$Z, d$V, U0, W1, d$A, 0.2)
    expect_identical(unique(c(ref$lfsr)), 1)
    expect_identical(unique(c(ref$exceed)), 0)
    for (nt in c(1L, 4L)) {
        lf <- .mixLfsr(d$Zn, d$V, U0, W1, d$A, 0.2, nt)
        for (v in c("lfsr", "exceed")) {
            expect_true(all(is.na(lf[[v]][2L, ])))
            expect_identical(lf[[v]][-2L, ], ref[[v]][-2L, ])
        }
        l0 <- .mixLfsr(d$Z, d$V, U0, W1, d$A, NA_real_, nt)
        expect_true(all(is.na(l0$exceed)))
        expect_identical(l0$lfsr, ref$lfsr)
        ## every weight below the cut: the mean is 0, NA with a missing effect
        pm <- .mixPosteriorMean(d$Zn, d$V, d$U, 0 * d$W, nt)
        expect_true(all(is.na(pm[2L, ])))
        expect_identical(unique(c(pm[-2L, ])), 0)
    }
})

test_that(".xdStep(): a feature with a missing effect or variance takes no part (#107)", {
    d <- .cppInputs()
    Mu <- matrix(c(0, 0, 1, -1), 2L)
    Tc <- d$U[,, 1:2]
    pi <- c(0.4, 0.4, 0.2)
    out <- c(2L, 4L)
    ## the step without the two features
    ref <- .xdStep(d$Z[-out, ], d$V[,, -out], Mu, Tc, pi, TRUE)
    expect_false(anyNA(unlist(ref)))
    full <- .xdStep(d$Z, d$V, Mu, Tc, pi, TRUE)
    for (nt in c(1L, 4L)) {
        expect_identical(.xdStep(d$Z, d$V, Mu, Tc, pi, TRUE, nt), full)
        s <- .xdStep(d$Zn, d$Vn, Mu, Tc, pi, TRUE, nt)
        ## no component can have produced them: no likelihood, no weight
        expect_identical(s$ll[out], c(-Inf, -Inf))
        expect_identical(s$resp[out, ], matrix(0, 2L, 3L))
        expect_identical(s$ll[-out], ref$ll)
        expect_identical(s$resp[-out, ], ref$resp)
        ## and nothing in the sums of the M-step (to rounding: the blocks
        ## of the sums hold other features)
        expect_false(anyNA(unlist(s)))
        for (v in c("S1", "Sbb", "F")) {
            expect_equal(s[[v]], ref[[v]], tolerance = 1e-12)
        }
    }
})

## The normal distribution function and density of the C++ library, which
## replace R's in the threads (#107), against R's.

test_that(".mixLfsr() agrees with R's pnorm() for one coordinate and one component (#107)", {
    z <- c(-6, -2.5, -0.3, 0, 0.1, 1.7, 4, 9)
    v <- c(0.5, 1, 2, 0.1, 3, 0.7, 1.5, 1)
    u <- 2
    lf <- .mixLfsr(
        matrix(z),
        array(v, c(1, 1, 8)),
        array(u, c(1, 1, 1)),
        matrix(1, 8, 1),
        matrix(1),
        delta = 0.4
    )
    ## the posterior is N(m, s^2)
    m <- u / (u + v) * z
    s <- sqrt(u - u^2 / (u + v))
    expect_equal(
        drop(lf$lfsr),
        pmin(stats::pnorm(m / s), 1 - stats::pnorm(m / s)),
        tolerance = 1e-13
    )
    expect_equal(
        drop(lf$exceed),
        stats::pnorm((-0.4 - m) / s) +
            stats::pnorm((0.4 - m) / s, lower.tail = FALSE),
        tolerance = 1e-13
    )
    ## a small probability in relative terms: the upper tail is computed
    ## as such, not as one minus the lower tail (2.3e-19 here)
    far <- .mixLfsr(
        matrix(0),
        array(1, c(1, 1, 1)),
        array(1, c(1, 1, 1)),
        matrix(1),
        matrix(1),
        delta = 9 / sqrt(2)
    )$exceed
    expect_equal(drop(far) / (2 * stats::pnorm(-9)), 1, tolerance = 1e-10)
})

test_that("the saddlepoint of .equivP() agrees with one written with R's pnorm() and dnorm() (#107)", {
    ## Lugannani and Rice for sum lam (x + b)^2, as spaCdf() of src/mash.cpp
    spa <- function(lam, b2, x) {
        K1 <- \(s) sum(lam / (1 - 2 * lam * s) + lam * b2 / (1 - 2 * lam * s)^2)
        K2 <- \(s) {
            sum(
                2 *
                    lam^2 /
                    (1 - 2 * lam * s)^2 +
                    4 * lam^2 * b2 / (1 - 2 * lam * s)^3
            )
        }
        s <- stats::uniroot(
            \(s) K1(s) - x,
            c(-1e4 / max(lam), 0.5 / max(lam) * (1 - 1e-10)),
            tol = 1e-12 / max(lam)
        )$root
        for (it in 1:5) {
            s <- s - (K1(s) - x) / K2(s)
        }
        k <- sum(-0.5 * log(1 - 2 * lam * s) + lam * b2 * s / (1 - 2 * lam * s))
        w <- sign(s) * sqrt(2 * (s * x - k))
        stats::pnorm(w) + stats::dnorm(w) * (1 / w - 1 / (s * sqrt(K2(s))))
    }
    set.seed(107)
    J <- 200L
    delta2 <- 0.25^2 / 2
    l1 <- stats::rexp(J, 20) + 1e-3
    l2 <- l1 * 10^stats::runif(J, 0, 2)
    ## observed squared norms around and above the bound
    x <- (delta2 + l1 + l2) * 10^stats::runif(J, -0.3, 1)
    ref <- vapply(
        seq_len(J),
        \(j) {
            lam <- c(l1[j], l2[j])
            max(
                spa(lam, c(delta2 / l1[j], 0), x[j]),
                spa(lam, c(0, delta2 / l2[j]), x[j])
            )
        },
        0
    )
    p <- .equivP(
        cbind(sqrt(x), 0),
        vapply(seq_len(J), \(j) diag(c(l1[j], l2[j])), diag(2)),
        delta2
    )
    ## the p-values that keep the saddlepoint value (0.3 or more), away
    ## from the mean, where the formula has its limit
    keep <- ref >= 0.31 & ref < 1 & abs(ref - 0.5) > 0.05
    expect_gt(sum(keep), 80L)
    expect_equal(p[keep], ref[keep], tolerance = 1e-9)
})
