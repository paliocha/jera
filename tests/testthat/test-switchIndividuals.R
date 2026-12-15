## Gaussian log-scale data: 12 + 12 individuals sampled every 4 h over
## two days, a 24 h rhythm per feature. Null features vary between
## individuals continuously (normal level and cosine and sine); in switch
## features the individuals are on or off, independently of the group:
## 1.5 higher in level, or rhythmic (amplitude 1.5) against flat.
switchSE <- function(nf = 240, nInd = 12, seed = 1) {
    set.seed(seed)
    times <- seq(0, 44, by = 4)
    ids <- c(paste0("A", seq_len(nInd)), paste0("B", seq_len(nInd)))
    ind <- rep(ids, each = length(times))
    tt <- rep(times, length(ids))
    ii <- match(ind, ids)
    I <- length(ids)
    type <- rep(c("null", "level", "amp"), c(nf - 2 * (nf %/% 6), nf %/% 6, nf %/% 6))
    state <- matrix(stats::rbinom(nf * I, 1, 0.5), nf, I)
    u <- array(stats::rnorm(nf * I * 3, 0, 0.3), c(nf, I, 3))
    ph <- 2 * pi * stats::runif(nf)
    amp <- stats::runif(nf, 0.3, 1)
    amp <- amp + (type == "amp") * (1.5 * state - amp)
    lev <- (type == "level") * 1.5 * state
    w <- 2 * pi * rep(tt, each = nf) / 24
    y <- stats::rnorm(nf, 5) + rep(substr(ind, 1, 1) == "B", each = nf) * stats::rnorm(nf, 0, 0.3) +
        lev[, ii] + u[, ii, 1] + (amp[, ii] * cos(ph) + u[, ii, 2]) * cos(w) +
        (amp[, ii] * sin(ph) + u[, ii, 3]) * sin(w) +
        stats::rnorm(nf * length(tt), 0, 0.3)
    y <- matrix(y, nf, dimnames = list(paste0("f", seq_len(nf)), NULL))
    colnames(state) <- ids
    list(
        se = SummarizedExperiment::SummarizedExperiment(list(logc = y),
            colData = S4Vectors::DataFrame(time = tt, group = substr(ind, 1, 1), individual = ind)
        ),
        type = type, state = state
    )
}

## the data seed (the bootstrap seed is one more), to check other seeds
switchSeed <- 1L

test_that("switchIndividuals keeps its size, finds switch features and their states", {
    s <- switchSE(seed = switchSeed)
    res <- compareCurves(s$se,
        individual = "individual", engine = "limma", method = "test",
        ruv = FALSE, groupVariance = FALSE
    )
    seeded <- function() BiocParallel::SerialParam(RNGseed = switchSeed + 1L)
    sw <- switchIndividuals(res, B = 10L, BPPARAM = seeded())
    expect_named(sw, c(
        "pSwitch", "qSwitch", "lrt", "nIndividuals", "piOn", "levelDiff",
        "ampOn", "ampOff", "peakOn", "peakOff", "l2"
    ))
    null <- s$type == "null"
    ## 160 null features: 0.1 is two standard errors above 0.06
    expect_lt(mean(sw$pSwitch[null] < 0.05), 0.1)
    ## the shape is re-estimated with the flagged switch features
    md <- S4Vectors::metadata(sw)
    expect_equal(dim(md$Sigma0), c(3L, 3L))
    expect_gt(mean(rownames(res)[!null] %in% md$flagged), 0.8)
    expect_gt(mean(sw$qSwitch[!null] < 0.1), 0.8)
    ## posterior memberships recover the states; "on" is the higher level
    ## or the rhythmic state
    post <- S4Vectors::metadata(sw)$posteriorOn
    expect_equal(dim(post), c(nrow(res), 24L))
    st <- s$state[, colnames(post)]
    acc <- vapply(which(!null), \(j) mean((post[j, ] > 0.5) == st[j, ]), 1)
    expect_gt(mean(acc), 0.9)
    expect_true(all(sw$levelDiff[s$type == "level"] > 1))
    expect_true(all(sw$ampOn[s$type == "amp"] > sw$ampOff[s$type == "amp"]))
    ## the bootstrap follows RNGseed and leaves the session's stream where
    ## it was; the backend does not matter
    set.seed(99)
    state <- .Random.seed
    one <- switchIndividuals(res, B = 3L, BPPARAM = seeded())
    expect_identical(.Random.seed, state)
    expect_identical(one$pSwitch, switchIndividuals(res, B = 3L, BPPARAM = seeded())$pSwitch)
    two <- BiocParallel::SnowParam(2, RNGseed = switchSeed + 1L)
    expect_identical(one$pSwitch, switchIndividuals(res, B = 3L, BPPARAM = two)$pSwitch)
    ## too few individuals: not tested
    sw2 <- switchIndividuals(res, B = 2L, minIndividuals = 30L)
    expect_true(all(is.na(sw2$pSwitch)))
    ## below the default the calibration is uncertain: a warning (on a
    ## small fit, to be quick)
    small <- compareCurves(s$se[1:40, ],
        individual = "individual", engine = "limma", method = "test",
        ruv = FALSE, groupVariance = FALSE
    )
    expect_warning(
        switchIndividuals(small, B = 1L, minIndividuals = 6L, BPPARAM = seeded()),
        "'minIndividuals' is below the default of 8"
    )
    expect_no_warning(switchIndividuals(small, B = 1L, BPPARAM = seeded()))
    expect_error(switchIndividuals(compareCurves(s$se[1:20, ], engine = "limma", method = "test", ruv = FALSE)), "random")
})
