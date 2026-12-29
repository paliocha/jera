## What must not change when the input is only relabelled: the order of
## samples and features, which group is the reference, the origin of time.

test_that("results do not depend on the order of samples", {
    set.seed(301)
    se <- simulateCurves(150)
    o <- sample(ncol(se))
    for (m in c("test", "mash")) {
        r0 <- compareCurves(se, method = m)
        r1 <- compareCurves(se[, o], method = m)
        expect_identical(as.character(r1$category), as.character(r0$category))
        num <- vapply(as.data.frame(r0), is.numeric, TRUE)
        ## mash q-values of features whose probability of no difference is
        ## within rounding of 1 jump with that rounding (the plug-in bound
        ## counts null draws at exactly 1): compared where they matter
        num[c("qDiff", "qSame")] <- FALSE
        expect_equal(
            as.data.frame(r1)[num],
            as.data.frame(r0)[num],
            tolerance = 1e-6
        )
        for (v in c("qDiff", "qSame")) {
            k <- which(r0[[v]] < 0.25 | r1[[v]] < 0.25)
            expect_gt(length(k), 10L)
            expect_equal(r1[[v]][k], r0[[v]][k], tolerance = 1e-6)
        }
    }
})

test_that("method test: results follow the features when they are reordered", {
    set.seed(302)
    se <- simulateCurves(150)
    o <- sample(nrow(se))
    r0 <- compareCurves(se, method = "test")
    r1 <- compareCurves(se[o, ], method = "test")
    expect_identical(rownames(r1), rownames(r0)[o])
    expect_equal(as.data.frame(r1), as.data.frame(r0)[o, ], tolerance = 1e-6)
})

test_that("method mash: results follow the features when they are reordered", {
    set.seed(302)
    se <- simulateCurves(150)
    o <- sample(nrow(se))
    r0 <- compareCurves(se)
    r1 <- compareCurves(se[o, ])
    expect_identical(rownames(r1), rownames(r0)[o])
    r0 <- as.data.frame(r0)[o, ]
    r1 <- as.data.frame(r1)
    ## also qDiff: the null draws of its bound are those of the feature's
    ## name, not of its position
    expect_gt(sum(r0$qDiff < 0.25), 10L)
    expect_equal(r1$qDiff, r0$qDiff, tolerance = 1e-6)
    ## qSame is a running mean over the sorted probabilities: features
    ## tied within rounding take each other's place in it, far above any
    ## threshold (compared where it matters, as for the order of samples)
    k <- which(r0$qSame < 0.25 | r1$qSame < 0.25)
    expect_gt(length(k), 10L)
    expect_equal(r1$qSame[k], r0$qSame[k], tolerance = 1e-6)
    v <- setdiff(names(r0), "qSame")
    expect_equal(r1[v], r0[v], tolerance = 1e-6)
    ## the seeds of the streams: one per name, the same for the same name
    s <- .nameSeeds(c("f1", "f2", "f10", "f1", ""))
    expect_identical(s[1], s[4])
    expect_identical(anyDuplicated(s[1:3]), 0L)
    expect_identical(s[5], 0)
    expect_true(all(s >= 0 & s < 2^31 - 1 & s == round(s)))
})

test_that("mash: the bound of the q-values follows the features on every path", {
    ## a basis without harmonics takes the other path through the null
    ## draws (no rotation to the frame of the shared curve)
    set.seed(304)
    se <- simulateCurves(150)
    o <- sample(nrow(se))
    b <- timeBasis("bspline", df = 4, period = 24)
    r0 <- compareCurves(se, basis = b)
    r1 <- compareCurves(se[o, ], basis = b)
    expect_gt(sum(r0$qDiff < 0.25, na.rm = TRUE), 10L)
    expect_equal(r1$qDiff, r0$qDiff[o], tolerance = 1e-6)
    ## qInteraction of compareResponses(), two fits
    e2 <- simulateCurves(150)
    fc <- timeBasis("fourier", K = 1, period = 24)
    ri <- function(i) {
        compareResponses(
            compareCurves(se[i, ], basis = fc),
            c("A", "B", "A", "B"),
            res2 = compareCurves(e2[i, ], basis = fc),
            method = "mash"
        )
    }
    i0 <- ri(seq_len(nrow(se)))
    i1 <- ri(o)
    expect_identical(rownames(i1), rownames(i0)[o])
    expect_gt(sum(i0$qInteraction < 0.25, na.rm = TRUE), 10L)
    expect_equal(i1$qInteraction, i0$qInteraction[o], tolerance = 1e-6)
    ## the draws themselves: the same set for the same features, in any
    ## order and next to any other features (three coordinates, as the
    ## contrasts among three groups have more than two)
    R <- 3L
    J <- 40L
    V <- array(
        apply(matrix(rnorm(J * R * R), J), 1, \(a) {
            crossprod(matrix(a, R)) + diag(R)
        }),
        c(R, R, J)
    )
    m <- list(
        idx = seq_len(J),
        pi = c(0.6, 0.4),
        U = array(c(matrix(0, R, R), diag(R)), c(R, R, 2L))
    )
    id <- paste0("g", seq_len(J))
    d0 <- .nullDraws(m, V, 12, id = id)
    p <- sample(J)
    d1 <- .nullDraws(m, V[,, p], 12, id = id[p])
    expect_equal(sort(d1$lfdr), sort(d0$lfdr), tolerance = 1e-12)
    m$idx <- 1:10
    d2 <- .nullDraws(m, V, 12, id = id)
    m$idx <- match(id[1:10], id[p])
    d3 <- .nullDraws(m, V[,, p], 12, id = id[p])
    expect_equal(sort(d3$lfdr), sort(d2$lfdr), tolerance = 1e-12)
})

test_that("swapping the reference group mirrors the summaries and calls", {
    set.seed(303)
    se <- simulateCurves(200)
    r0 <- compareCurves(se, method = "test")
    r1 <- compareCurves(se, method = "test", contrast = c("B", "A"))
    for (v in c("pRhythm", "pDiff", "qDiff", "l2", "l2Registered")) {
        expect_equal(r1[[v]], r0[[v]], tolerance = 1e-6)
    }
    expect_equal(r1$ampA, r0$ampB, tolerance = 1e-6)
    expect_equal(r1$pA, r0$pB, tolerance = 1e-6)
    expect_equal(r1$peakA, r0$peakB, tolerance = 1e-6)
    ## the shift of A onto B is minus that of B onto A (away from +-12 h)
    ok <- abs(abs(r0$shift) - 12) > 0.01
    expect_equal(r1$shift[ok], -r0$shift[ok], tolerance = 1e-6)
    mirror <- c(
        arrhythmic = "arrhythmic",
        unchanged = "unchanged",
        change = "change",
        gain = "loss",
        loss = "gain"
    )
    expect_identical(
        as.character(r1$category),
        unname(mirror[as.character(r0$category)])
    )
})

test_that("method test with a Fourier basis: the time origin moves the peaks only", {
    set.seed(304)
    se <- simulateCurves(150)
    b <- timeBasis("fourier", K = 2)
    r0 <- compareCurves(se, method = "test", basis = b)
    ## a whole period: the same basis
    s24 <- se
    s24$time <- se$time + 24
    r24 <- compareCurves(s24, method = "test", basis = b)
    expect_equal(as.data.frame(r24), as.data.frame(r0), tolerance = 1e-6)
    ## 5 h, a multiple of the grid step: a rotation of each harmonic
    s5 <- se
    s5$time <- se$time + 5
    r5 <- compareCurves(s5, method = "test", basis = b)
    for (v in c(
        "pRhythm",
        "pA",
        "pB",
        "pDiff",
        "qDiff",
        "ampA",
        "ampB",
        "l2",
        "shift",
        "l2Registered",
        "pEquiv"
    )) {
        expect_equal(r5[[v]], r0[[v]], tolerance = 1e-5)
    }
    expect_identical(as.character(r5$category), as.character(r0$category))
    dp <- (r5$peakA - r0$peakA) %% 24
    expect_equal(
        dp[!is.na(dp) & r0$ampA > 0.3],
        rep(5, sum(!is.na(dp) & r0$ampA > 0.3)),
        tolerance = 1e-8
    )
})

test_that("individuals: relabelling them changes nothing", {
    set.seed(305)
    se <- simulateCurves(100, nRep = 4, individualSD = 0.3)
    r0 <- suppressWarnings(compareCurves(
        se,
        method = "test",
        individual = "individual"
    ))
    lv <- levels(se$individual)
    se$individual <- factor(
        se$individual,
        levels = rev(lv),
        labels = paste0("x", seq_along(lv))
    )
    r1 <- suppressWarnings(compareCurves(
        se,
        method = "test",
        individual = "individual"
    ))
    expect_equal(as.data.frame(r1), as.data.frame(r0), tolerance = 1e-6)
})
