## A result as clusterCurves() returns it, as far as matchClusters() reads
## it: `prob` (features x clusters, named) and, in metadata(), the mean
## curves on a grid and `shape`.
fakeClusters <- function(
    prob,
    meanCurve = NULL,
    shape = FALSE,
    grid = seq(0, 24, length.out = 97)[-97]
) {
    k <- setdiff(colnames(prob), "0")
    if (is.null(meanCurve)) {
        meanCurve <- matrix(
            0,
            length(grid),
            length(k),
            dimnames = list(NULL, k)
        )
    }
    out <- S4Vectors::DataFrame(
        cluster = factor(
            colnames(prob)[max.col(prob)],
            levels = colnames(prob)
        ),
        row.names = rownames(prob)
    )
    out$prob <- prob
    S4Vectors::metadata(out) <- list(
        grid = grid,
        meanCurve = meanCurve,
        shape = shape
    )
    out
}

## rows of probabilities that sum to 1
probs <- function(J, lab, seed = 1) {
    set.seed(seed)
    p <- matrix(stats::rexp(J * length(lab)), J)^3
    `dimnames<-`(p / rowSums(p), list(paste0("g", seq_len(J)), lab))
}

## every assignment of the rows of a cost matrix to columns of their own:
## the smallest sum and the first assignment that has it
allAssignments <- function(C) {
    best <- Inf
    arg <- NULL
    rec <- function(r, to, cost) {
        if (r > nrow(C)) {
            if (cost < best) {
                best <<- cost
                arg <<- to
            }
            return(invisible())
        }
        for (j in setdiff(seq_len(ncol(C)), to)) {
            rec(r + 1L, c(to, j), cost + C[r, j])
        }
    }
    rec(1L, integer(0), 0)
    list(cost = best, to = arg)
}

## The coefficients (cos1, cos2, sin1, sin2) of a curve after the origin
## of the time axis is moved by d hours (period 24): harmonic h turns by
## the angle h w d.
turn <- function(d) {
    th <- 2 * pi / 24 * d * 1:2
    rbind(
        cbind(diag(cos(th)), -diag(sin(th))),
        cbind(diag(sin(th)), diag(cos(th)))
    )
}
moved <- function(res, d) {
    md <- S4Vectors::metadata(res)
    Tm <- turn(d)
    for (i in list(3:6, 7:10)) {
        md$coef[, i] <- md$coef[, i] %*% t(Tm)
        for (j in seq_len(nrow(md$coef))) {
            md$vcov[j, i, i] <- Tm %*% md$vcov[j, i, i] %*% t(Tm)
        }
    }
    S4Vectors::metadata(res) <- md
    res
}

test_that("the subsets of a size are all there, in increasing order", {
    for (m in 1:7) {
        for (r in 1:m) {
            ref <- sort(vapply(
                utils::combn(m, r, simplify = FALSE),
                \(x) sum(2^(x - 1)),
                numeric(1)
            ))
            expect_identical(.subsetsOfSize(m, r), as.integer(ref))
        }
    }
    ## 16 elements: every set once, each with its number of elements
    bits <- function(x) {
        colSums(matrix(bitwAnd(rep(x, each = 16L), 2^(0:15)) > 0, 16L))
    }
    for (r in c(1L, 8L, 15L, 16L)) {
        s <- .subsetsOfSize(16L, r)
        expect_length(s, choose(16, r))
        expect_false(is.unsorted(s, strictly = TRUE))
        expect_true(all(bits(s) == r))
    }
})

test_that("the assignment is that of the search over all assignments", {
    set.seed(11)
    for (i in 1:120) {
        n <- sample(1:6, 1)
        m <- sample(n:7, 1)
        C <- matrix(stats::runif(n * m), n, m)
        ref <- allAssignments(C)
        to <- .assignSubsets(C)
        expect_identical(to, ref$to)
        expect_equal(sum(C[cbind(seq_len(n), to)]), ref$cost, tolerance = 1e-12)
    }
    ## costs with ties (integers): of the assignments with the smallest
    ## sum the first by the column of row 1, then of row 2, ..., as the
    ## search over all assignments finds it
    for (i in 1:80) {
        n <- sample(1:5, 1)
        m <- sample(n:6, 1)
        C <- matrix(sample(0:3, n * m, TRUE), n, m)
        ref <- allAssignments(C)
        to <- .assignSubsets(C)
        expect_identical(to, ref$to)
        expect_equal(sum(C[cbind(seq_len(n), to)]), ref$cost)
    }
    expect_identical(.assignSubsets(matrix(0, 2, 2)), 1:2)
    expect_identical(.assignSubsets(matrix(0, 4, 4)), 1:4)
    expect_identical(.assignSubsets(matrix(0, 2, 5)), 1:2)
    expect_identical(.assignSubsets(rbind(c(1, 0, 0), c(0, 0, 0))), 2:1)
    expect_identical(.assignSubsets(rbind(c(1, 0, 0), c(1, 0, 0))), 2:3)
    ## sums that differ by rounding only are not ties: 0.1 + (0.2 + 0.4)
    ## is one bit above 0.2 + (0.1 + 0.4), so the first row takes column 2
    C <- matrix(rep(c(0.1, 0.2, 0.4), 3), 3, byrow = TRUE)
    expect_gt(0.1 + (0.2 + 0.4), 0.2 + (0.1 + 0.4))
    expect_identical(.assignSubsets(C), c(2L, 1L, 3L))
    ## the greedy choice by rows is not the best assignment here
    C <- rbind(c(1, 2), c(1, 10))
    expect_identical(.assignSubsets(C), 2:1)
    expect_identical(.assignSubsets(matrix(0, 0, 3)), integer(0))
    expect_error(.assignSubsets(matrix(c(1, NA), 1)), "not finite")
    ## 16 clusters: the assignment of a permuted diagonal
    p <- c(7, 3, 16, 1, 12, 9, 2, 14, 5, 11, 8, 15, 4, 10, 6, 13)
    C <- matrix(1, 16, 16)
    C[cbind(1:16, p)] <- 0
    expect_identical(.assignSubsets(C), as.integer(p))
})

test_that("a known permutation of the clusters is recovered", {
    P <- probs(40, c("0", 1:4))
    a <- fakeClusters(P)
    perm <- c(3, 1, 4, 2)
    ## cluster i of b is cluster perm[i] of a
    Q <- `colnames<-`(P[, c("0", perm)], colnames(P))
    m <- matchClusters(a, fakeClusters(Q))
    expect_s4_class(m, "DataFrame")
    expect_identical(colnames(m), c("a", "b", "distance", "kind"))
    expect_identical(m$a, c("0", "1", "2", "3", "4"))
    expect_identical(m$b, c("0", as.character(order(perm))))
    expect_equal(m$distance, rep(0, 5), tolerance = 1e-14)
    expect_identical(m$kind, rep("KL", 5))
    expect_identical(S4Vectors::metadata(m)$features, 40L)
    ## the features of b in another order: aligned by name
    o <- sample(40)
    b <- fakeClusters(Q[o, ])
    expect_identical(matchClusters(a, b)$b, m$b)
    expect_equal(matchClusters(a, b)$distance, rep(0, 5), tolerance = 1e-14)
    ## the flat component is paired with the flat component, also where
    ## its features are those of another cluster of the other result
    b0 <- fakeClusters(`colnames<-`(
        P[, c("1", "0", "2", "3", "4")],
        colnames(P)
    ))
    m0 <- matchClusters(a, b0)
    expect_identical(m0$b, c("0", "1", "2", "3", "4"))
    part <- function(p, q) sum(p * log(p / q) - p + q) / 40
    expect_equal(
        m0$distance[1:2],
        c(part(P[, "0"], P[, "1"]), part(P[, "1"], P[, "0"])),
        tolerance = 1e-12
    )
    expect_gt(min(m0$distance[1:2]), 0.5)
    expect_equal(m0$distance[3:5], rep(0, 3), tolerance = 1e-14)
    ## the clusters of b under the numbers of a are the clusters of a
    expect_identical(
        m$a[match(b$cluster, m$b, incomparables = NA)],
        as.character(a$cluster)[o]
    )
    ## a feature of b without a cluster stays without one, also where a
    ## cluster of a has no counterpart (match() pairs NA with NA)
    b1 <- fakeClusters(Q[, c("0", "1", "2")])
    b1$cluster[2:3] <- NA
    m1 <- matchClusters(a, b1)
    expect_identical(sum(is.na(m1$b)), 2L)
    inA <- m1$a[match(b1$cluster, m1$b, incomparables = NA)]
    expect_identical(is.na(inA), is.na(b1$cluster))
    expect_false(anyNA(m1$a[match(b1$cluster, m1$b)]))
    ## row numbers in place of names are not names of features: such
    ## results are matched on their mean curves
    an <- a
    S4Vectors::metadata(an)$rowNumbers <- TRUE
    expect_identical(matchClusters(an, b)$kind, rep("L2", 5))
    expect_identical(matchClusters(b, an)$kind, rep("L2", 5))
    ## both of fits without names, with the same row numbers: paired by
    ## the mean curves (1 with 3, 2 with 1, 3 with 2), where the members
    ## would pair 1 with 1, 2 with 2 and 3 with 3
    g <- seq(0, 24, length.out = 97)[-97]
    A <- cbind(
        `1` = sin(2 * pi * g / 24),
        `2` = cos(2 * pi * g / 24),
        `3` = g / 24
    )
    P3 <- `rownames<-`(probs(30, 1:3, seed = 4), 1:30)
    un <- function(curves) {
        x <- fakeClusters(P3, meanCurve = `colnames<-`(curves, 1:3))
        S4Vectors::metadata(x)$rowNumbers <- TRUE
        x
    }
    mn <- matchClusters(un(A), un(A[, c(2, 3, 1)]))
    expect_identical(mn$kind, rep("L2", 3))
    expect_identical(mn$b, c("3", "1", "2"))
    expect_identical(mn$distance, rep(0, 3))
    named <- matchClusters(
        fakeClusters(P3, meanCurve = A),
        fakeClusters(P3, meanCurve = `colnames<-`(A[, c(2, 3, 1)], 1:3))
    )
    expect_identical(named$kind, rep("KL", 3))
    expect_identical(named$b, c("1", "2", "3"))
    expect_identical(
        S4Vectors::metadata(matchClusters(an, b))$features,
        NA_integer_
    )
})

test_that("the distance of a pair is its part of the divergence", {
    P <- probs(25, c("0", 1:3), seed = 2)
    Q <- probs(25, c("0", 1:3), seed = 3)
    m <- matchClusters(fakeClusters(P), fakeClusters(Q))
    D <- S4Vectors::metadata(m)$distances
    ref <- outer(
        1:4,
        1:4,
        Vectorize(\(i, k) {
            sum(P[, i] * log(P[, i] / Q[, k]) - P[, i] + Q[, k]) / 25
        })
    )
    expect_equal(unname(D), ref, tolerance = 1e-12)
    expect_identical(dimnames(D), list(colnames(P), colnames(Q)))
    expect_true(all(D >= 0))
    expect_equal(m$distance, D[cbind(m$a, m$b)], tolerance = 1e-12)
    ## the best pairing of the clusters 1 to 3 among the six there are
    pm <- rbind(1:3, c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), 3:1)
    tot <- apply(pm, 1, \(p) sum(ref[cbind(2:4, p + 1)]))
    expect_identical(m$b[-1], as.character(pm[which.min(tot), ]))
    ## all clusters paired: the parts sum to the Kullback-Leibler
    ## divergence of the probabilities of b, in the order of a, from a
    expect_equal(
        sum(m$distance),
        sum(P * log(P / Q[, m$b])) / 25,
        tolerance = 1e-12
    )
    ## not symmetric: the divergence of a from b is another number
    m2 <- matchClusters(fakeClusters(Q), fakeClusters(P))
    expect_false(isTRUE(all.equal(sum(m2$distance), sum(m$distance))))
    ## a feature that is certain of one cluster in a and of another in b
    ## adds -log(eps) - 1 + eps to the cluster it has in a (p = 1, q = 0)
    ## and 1 - eps + eps log(eps) to the one it has in b (p = 0, q = 1):
    ## together -log(eps), about 36
    one <- function(k) {
        p <- matrix(0, 4, 2, dimnames = list(paste0("g", 1:4), 1:2))
        p[cbind(1:4, k)] <- 1
        fakeClusters(p)
    }
    m <- matchClusters(one(c(1, 1, 2, 2)), one(c(1, 1, 2, 1)))
    e <- .Machine$double.eps
    expect_identical(m$b, c("1", "2"))
    ## g4: p = 1, q = 0 in cluster 2; p = 0, q = 1 in cluster 1
    expect_equal(
        m$distance,
        c(1 - e + e * log(e), -log(e) - 1 + e) / 4,
        tolerance = 1e-14
    )
    expect_equal(sum(m$distance), -log(e) / 4, tolerance = 1e-14)
    ## features without probabilities in one result are left out
    P[3, ] <- NA
    Q[7:8, ] <- NA
    m <- matchClusters(fakeClusters(P), fakeClusters(Q))
    expect_identical(S4Vectors::metadata(m)$features, 22L)
    k <- -c(3, 7, 8)
    expect_equal(
        S4Vectors::metadata(m)$distances[2, 3],
        sum(P[k, 2] * log(P[k, 2] / Q[k, 3]) - P[k, 2] + Q[k, 3]) / 22,
        tolerance = 1e-12
    )
    P[] <- NA
    expect_error(
        matchClusters(fakeClusters(P), fakeClusters(Q)),
        "no feature has probabilities in both 'a' and 'b'"
    )
})

test_that("results with other features are matched on their mean curves", {
    g <- seq(0, 24, length.out = 97)[-97]
    w <- 2 * pi / 24
    A <- `colnames<-`(cbind(cos(w * g), sin(w * g), 0.5 * cos(2 * w * g)), 1:3)
    ## b: the curves of a in the order 3, 1, 2, a little changed
    B <- `colnames<-`(
        cbind(A[, 3] + 0.1, A[, 1] * 1.2, A[, 2] - 0.05 * g / 24),
        1:3
    )
    a <- fakeClusters(probs(10, c("0", 1:3)), A)
    b <- fakeClusters(probs(12, c("0", 1:3), seed = 4), B)
    m <- matchClusters(a, b)
    expect_identical(m$kind, rep("L2", 4))
    expect_identical(m$a, c("0", "1", "2", "3"))
    expect_identical(m$b, c("0", "2", "3", "1"))
    expect_identical(S4Vectors::metadata(m)$features, NA_integer_)
    rms <- function(x) sqrt(mean(x^2))
    expect_equal(
        m$distance,
        c(0, rms(A[, 1] - B[, 2]), rms(A[, 2] - B[, 3]), rms(A[, 3] - B[, 1])),
        tolerance = 1e-12
    )
    ## a cosine of amplitude 1 has the norm sqrt(1/2), and that is the
    ## distance 0.2 * sqrt(1/2) of cos to 1.2 cos
    expect_equal(m$distance[2], 0.2 * sqrt(0.5), tolerance = 1e-12)
    D <- S4Vectors::metadata(m)$distances
    expect_identical(dimnames(D), list(c("0", 1:3), c("0", 1:3)))
    ## the flat component is the curve that is 0
    expect_equal(D["0", "2"], rms(B[, 2]), tolerance = 1e-12)
    expect_equal(D["1", "0"], sqrt(0.5), tolerance = 1e-12)
    expect_equal(
        unname(D[2:4, 2:4]),
        outer(
            1:3,
            1:3,
            Vectorize(\(i, k) {
                rms(A[, i] - B[, k])
            })
        ),
        tolerance = 1e-12
    )
    ## the same features under other names are other features
    b2 <- fakeClusters(
        `rownames<-`(probs(10, c("0", 1:3)), paste0("h", 1:10)),
        B
    )
    expect_identical(matchClusters(a, b2)$kind, rep("L2", 4))
    ## one name twice: no alignment by name
    b3 <- fakeClusters(probs(10, c("0", 1:3)), B)[c(1, 1:9), ]
    expect_identical(matchClusters(a, b3)$kind, rep("L2", 4))
    ## shape: cluster 0 has no curve
    as <- fakeClusters(probs(10, c("0", 1:3)), A, shape = TRUE)
    bs <- fakeClusters(probs(12, c("0", 1:3), seed = 4), B, shape = TRUE)
    ms <- matchClusters(as, bs)
    expect_identical(ms$b, m$b)
    expect_identical(ms$distance[1], NA_real_)
    expect_equal(ms$distance[-1], m$distance[-1], tolerance = 1e-12)
})

test_that("a cluster without a counterpart shows", {
    g <- seq(0, 24, length.out = 97)[-97]
    w <- 2 * pi / 24
    A <- `colnames<-`(cbind(cos(w * g), sin(w * g), 0.5 * cos(2 * w * g)), 1:3)
    a <- fakeClusters(probs(10, c("0", 1:3)), A)
    ## b has the clusters 3 and 1 of a, and no flat component
    b <- fakeClusters(
        probs(12, 1:2, seed = 4),
        `colnames<-`(A[, c(3, 1)] + 0.01, 1:2)
    )
    m <- matchClusters(a, b)
    expect_identical(m$a, c("0", "1", "2", "3"))
    expect_identical(m$b, c(NA, "2", NA, "1"))
    expect_equal(m$distance, c(NA, 0.01, NA, 0.01), tolerance = 1e-12)
    ## the other way round: the clusters of b left over come last
    m <- matchClusters(b, a)
    expect_identical(m$a, c("1", "2", NA, NA))
    expect_identical(m$b, c("3", "1", "0", "2"))
    expect_equal(m$distance, c(0.01, 0.01, NA, NA), tolerance = 1e-12)
    expect_identical(m$kind, rep("L2", 4))
    ## the same features and unequal numbers of clusters: every cluster
    ## of the smaller result is paired
    P <- probs(30, c("0", 1:3), seed = 5)
    Q <- cbind(
        P[, c("0", "3")],
        `4` = P[, "1"] / 4,
        P[, "2", drop = FALSE],
        `1` = 3 * P[, "1"] / 4
    )
    colnames(Q) <- c("0", 1:4)
    m <- matchClusters(fakeClusters(P), fakeClusters(Q))
    expect_identical(m$a, c("0", "1", "2", "3", NA))
    expect_identical(m$b, c("0", "4", "3", "1", "2"))
    expect_equal(m$distance[c(1, 3, 4)], rep(0, 3), tolerance = 1e-14)
    expect_gt(m$distance[2], 0)
    expect_identical(m$distance[5], NA_real_)
    m <- matchClusters(fakeClusters(Q), fakeClusters(P))
    expect_identical(m$a, c("0", "1", "2", "3", "4"))
    expect_identical(m$b, c("0", "3", NA, "2", "1"))
})

test_that("matchClusters() says what it cannot match", {
    a <- fakeClusters(probs(10, c("0", 1:3)))
    expect_error(
        matchClusters(1, a),
        "'a' must be a result of clusterCurves()",
        fixed = TRUE
    )
    expect_error(
        matchClusters(a, S4Vectors::DataFrame(cluster = 1)),
        "'b' must be a result of clusterCurves()",
        fixed = TRUE
    )
    ## other features on another grid
    b <- fakeClusters(
        probs(12, c("0", 1:3)),
        grid = seq(0, 12, length.out = 97)[-97]
    )
    expect_error(
        matchClusters(a, b),
        paste(
            "different grids (metadata()$grid): fit the two with the same",
            "basis (a periodic basis of one period: the same period; any",
            "other basis: also the same time range)"
        ),
        fixed = TRUE
    )
    ## times that are large numbers (seconds of a date): grids ten steps
    ## apart are different grids, and the same grid is the same
    big <- 1.7e9 + 0:95
    b <- fakeClusters(probs(12, c("0", 1:3)), grid = big)
    expect_error(
        matchClusters(fakeClusters(probs(10, c("0", 1:3)), grid = big + 10), b),
        "different grids"
    )
    expect_identical(
        matchClusters(fakeClusters(probs(10, c("0", 1:3)), grid = big), b)$kind,
        rep("L2", 4)
    )
    ## near the tolerance the order of the two results is of no account
    ## (the difference is 9.5e-7, the spans are 95 and 95.00000095)
    x <- fakeClusters(probs(10, c("0", 1:3)), grid = 0:95 + 0)
    y <- fakeClusters(
        probs(12, c("0", 1:3)),
        grid = seq(0, 95.00000095, length.out = 96)
    )
    expect_identical(matchClusters(x, y)$kind, rep("L2", 4))
    expect_identical(matchClusters(y, x)$kind, rep("L2", 4))
    y <- fakeClusters(
        probs(12, c("0", 1:3)),
        grid = seq(0, 95.0000011, length.out = 96)
    )
    expect_error(matchClusters(x, y), "different grids")
    expect_error(matchClusters(y, x), "different grids")
    b <- fakeClusters(probs(12, c("0", 1:3)), shape = TRUE)
    expect_error(matchClusters(a, b), "'a' and 'b' differ in 'shape'")
    ## the same features: the grid and 'shape' are not read
    b <- fakeClusters(probs(10, c("0", 1:3)), shape = TRUE, grid = 1:96)
    expect_identical(matchClusters(a, b)$kind, rep("KL", 4))
    big <- fakeClusters(probs(10, c("0", 1:17)))
    expect_error(
        matchClusters(a, big),
        "at most 16 clusters a result ('a' has 3, 'b' has 17)",
        fixed = TRUE
    )
    ## one cluster a result, by members and by mean curves
    one <- fakeClusters(probs(10, "1"))
    expect_identical(
        as.list(matchClusters(one, one)),
        list(
            a = "1",
            b = "1",
            distance = 0,
            kind = "KL"
        )
    )
    oth <- fakeClusters(probs(7, "1"))
    expect_identical(
        as.list(matchClusters(one, oth)),
        list(
            a = "1",
            b = "1",
            distance = 0,
            kind = "L2"
        )
    )
    ## the same features, cluster 0 in one result only: without counterpart
    P0 <- probs(20, c("0", 1:2), seed = 8)
    P1 <- P0[, 2:3] / rowSums(P0[, 2:3])
    m <- matchClusters(fakeClusters(P0), fakeClusters(P1))
    expect_identical(m$a, c("0", "1", "2"))
    expect_identical(m$b, c(NA, "1", "2"))
    expect_identical(m$kind, rep("KL", 3))
    m <- matchClusters(fakeClusters(P1), fakeClusters(P0))
    expect_identical(m$a, c("1", "2", NA))
    expect_identical(m$b, c("1", "2", "0"))
    expect_identical(m$distance[3], NA_real_)
    ## 16 are matched
    P <- probs(40, 1:16, seed = 6)
    p <- sample(16)
    m <- matchClusters(
        fakeClusters(P),
        fakeClusters(`colnames<-`(P[, p], 1:16))
    )
    expect_identical(m$b, as.character(order(p)))
})

## A fit with curves of both groups: the features have one of three
## shapes in group A (LD) and one in group B (SD), where the features of
## shape i in A have shape nxt[i] in B.
twoGroups <- function(J, sh, nxt, seed = 1) {
    fa <- fakeFit(J, sh, c(0.4, 0.3, 0.3), seed = seed)
    fb <- fakeFit(J, sh[, nxt], c(0.4, 0.3, 0.3), seed = seed)
    stopifnot(identical(fa$truth, fb$truth))
    set.seed(seed + 100)
    res <- fa$res
    md <- S4Vectors::metadata(res)
    mb <- S4Vectors::metadata(fb$res)
    ## A in the coefficients 3:6, with errors of its own
    md$coef[, 3:6] <- md$coef[, 7:10]
    md$vcov[, 3:6, 3:6] <- md$vcov[, 7:10, 7:10]
    md$coef[, 7:10] <- mb$coef[, 7:10] +
        matrix(stats::rnorm(4 * J, 0, 0.02), J)
    S4Vectors::metadata(res) <- md
    list(res = res, truthA = fa$truth, truthB = nxt[fa$truth])
}
## shapes with peaks near 3, 8 and 21 h: a move of the origin by 4 h takes
## the last peak over the end of the cycle
sh3 <- cbind(
    c(cos(3 * w), 0.2, sin(3 * w), 0),
    c(cos(8 * w), 0, sin(8 * w), 0.2),
    c(cos(21 * w), -0.2, sin(21 * w), 0)
)
## the shape most of the members of each cluster have
shapeOf <- function(cl, truth) {
    vapply(
        split(truth, cl$cluster)[setdiff(levels(cl$cluster), "0")],
        \(x) as.integer(names(which.max(table(x)))),
        integer(1)
    )
}

test_that("long and short days: clusters matched by members and by curves", {
    nxt <- c(2L, 3L, 1L)
    f <- twoGroups(400, sh3, nxt)
    set.seed(1)
    a <- clusterCurves(
        f$res,
        K = 3,
        flat = FALSE,
        nstart = 2,
        curves = "A",
        band = "features"
    )
    b <- clusterCurves(f$res, K = 3, flat = FALSE, nstart = 2, curves = "B")
    sa <- shapeOf(a, f$truthA)
    sb <- shapeOf(b, f$truthB)
    expect_setequal(sa, 1:3)
    expect_setequal(sb, 1:3)
    ## the same features: a cluster of A is paired with the cluster of B
    ## that holds its features, which have the shape nxt[] there
    m <- matchClusters(a, b)
    expect_identical(m$kind, rep("KL", 3))
    expect_identical(unname(sb[m$b]), nxt[sa[m$a]])
    expect_lt(max(m$distance), 0.5)
    ## other features (the first 250 against the last 250): a cluster of A
    ## is paired with the cluster of B of the same shape
    a2 <- clusterCurves(
        f$res,
        K = 3,
        flat = FALSE,
        nstart = 2,
        curves = "A",
        features = 1:250
    )
    b2 <- clusterCurves(
        f$res,
        K = 3,
        flat = FALSE,
        nstart = 2,
        curves = "B",
        features = 151:400
    )
    m2 <- matchClusters(a2, b2)
    expect_identical(m2$kind, rep("L2", 3))
    expect_identical(
        unname(shapeOf(b2, f$truthB[151:400])[m2$b]),
        unname(shapeOf(a2, f$truthA[1:250])[m2$a])
    )
    ## the curves of a pair are close, those of other pairs are not
    D <- S4Vectors::metadata(m2)$distances
    expect_lt(max(m2$distance), 0.1)
    expect_gt(min(D[-(match(m2$b, colnames(D)) - 1) * 3 - 1:3]), 0.5)
})

test_that("a time axis moved by 4 h: the same numbers and the same matching", {
    f <- twoGroups(400, sh3, c(2L, 3L, 1L))
    r4 <- moved(f$res, 4)
    run <- function(res, ...) {
        set.seed(3)
        clusterCurves(res, K = 3, flat = FALSE, nstart = 2, ...)
    }
    a <- run(f$res, curves = "A")
    a4 <- run(r4, curves = "A")
    ma <- S4Vectors::metadata(a)
    ma4 <- S4Vectors::metadata(a4)
    ## the peaks are 4 h later, and the last of the cycle is now the first
    pk <- ma$grid[max.col(t(ma$meanCurve))]
    pk4 <- ma4$grid[max.col(t(ma4$meanCurve))]
    expect_equal(pk4, (pk + 4) %% 24)
    expect_true(is.unsorted(pk) || is.unsorted(pk4))
    ## the clusters keep their numbers
    expect_identical(a4$cluster, a$cluster)
    expect_equal(a4$prob, a$prob, tolerance = 1e-6)
    expect_equal(ma4$pi, ma$pi, tolerance = 1e-6)
    expect_equal(
        ma4$meanCurve[(seq_len(96) + 15) %% 96 + 1, ],
        ma$meanCurve,
        tolerance = 1e-6
    )
    m <- matchClusters(a, a4)
    expect_identical(m$b, m$a)
    expect_lt(max(m$distance), 1e-6)
    ## A against B before and after the move: the same pairs and distances
    b <- run(f$res, curves = "B")
    b4 <- run(r4, curves = "B")
    m <- matchClusters(a, b)
    m4 <- matchClusters(a4, b4)
    expect_identical(m4$a, m$a)
    expect_identical(m4$b, m$b)
    expect_equal(m4$distance, m$distance, tolerance = 1e-6)
    ## and on the mean curves, with other features
    a2 <- run(f$res, curves = "A", features = 1:250)
    b2 <- run(f$res, curves = "B", features = 151:400)
    m <- matchClusters(a2, b2)
    m4 <- matchClusters(
        run(r4, curves = "A", features = 1:250),
        run(r4, curves = "B", features = 151:400)
    )
    expect_identical(m4$b, m$b)
    expect_equal(m4$distance, m$distance, tolerance = 1e-6)
})

test_that("clusters are numbered around the cycle of a periodic basis", {
    b <- timeBasis("fourier", K = 2)
    ## the largest gap is the one over the end of the cycle: by peak time
    expect_identical(.peakOrder(c(16, 3, 8), b), c(2L, 3L, 1L))
    ## the largest gap (8 to 21) is inside: from the peak after it
    expect_identical(.peakOrder(c(3, 8, 21), b), c(3L, 1L, 2L))
    ## the origin moved by any time: the same order
    for (d in c(0.25, 4, 10, 15.5, 23)) {
        expect_identical(.peakOrder((c(3, 8, 21) + d) %% 24, b), c(3L, 1L, 2L))
        expect_identical(.peakOrder((c(16, 3, 8) + d) %% 24, b), c(2L, 3L, 1L))
    }
    ## gaps that are equally large: from the earliest peak after one
    expect_identical(.peakOrder(c(15, 3), b), 2:1)
    expect_identical(.peakOrder(c(20, 4, 12), b), c(2L, 3L, 1L))
    expect_identical(.peakOrder(c(2, 8, 14), b), 1:3)
    expect_identical(.peakOrder(c(14, 2, 8), b), c(2L, 3L, 1L))
    expect_identical(.peakOrder(7, b), 1L)
    ## the exception: with gaps that are equally large the first cluster
    ## depends on the origin (two peaks half a period apart, moved by 10 h)
    expect_identical(.peakOrder((c(15, 3) + 10) %% 24, b), 1:2)
    ## another period
    expect_identical(
        .peakOrder(c(1, 5, 11), timeBasis(period = 12.42)),
        c(3L, 1L, 2L)
    )
    ## not periodic, or several periods: by peak time
    expect_identical(.peakOrder(c(3, 8, 21), timeBasis("bspline")), 1:3)
    expect_identical(
        .peakOrder(c(21, 3, 8), timeBasis("bspline")),
        c(2L, 3L, 1L)
    )
    expect_identical(
        .peakOrder(c(3, 8, 21), timeBasis(period = c(24, 12.42))),
        1:3
    )
})

test_that("ties of matchClusters() follow the result with fewer clusters", {
    g <- seq(0, 24, length.out = 97)[-97]
    f <- sin(2 * pi * g / 24)
    three <- fakeClusters(
        probs(9, 1:3),
        meanCurve = cbind(`1` = f + 1, `2` = f, `3` = f)
    )
    two <- fakeClusters(probs(7, 1:2), meanCurve = cbind(`1` = f, `2` = f))
    ## distances 1, 1 (cluster 1 of three) and 0 elsewhere: the clusters
    ## of 'two' take their partners in order, 2 then 3
    m <- matchClusters(three, two)
    expect_identical(m$a, c("1", "2", "3"))
    expect_identical(m$b, c(NA, "1", "2"))
    expect_equal(m$distance, c(NA, 0, 0))
    m <- matchClusters(two, three)
    expect_identical(m$a, c("1", "2", NA))
    expect_identical(m$b, c("2", "3", "1"))
    ## all distances 0: in order, the last cluster without a counterpart
    flat <- fakeClusters(
        probs(9, 1:3),
        meanCurve = cbind(`1` = f, `2` = f, `3` = f)
    )
    expect_identical(matchClusters(flat, two)$b, c("1", "2", NA))
    expect_identical(matchClusters(two, flat)$b, c("1", "2", "3"))
    expect_identical(matchClusters(two, flat)$a, c("1", "2", NA))
})

test_that("two fits of inputs without row names are matched by curves", {
    se <- simulateCurves(300)
    rownames(se) <- NULL
    res <- suppressWarnings(suppressMessages(compareCurves(se)))
    expect_true(S4Vectors::metadata(res)$rowNumbers)
    set.seed(1)
    cl <- suppressWarnings(suppressMessages(clusterCurves(res, K = 2)))
    expect_true(S4Vectors::metadata(cl)$rowNumbers)
    m <- matchClusters(cl, cl)
    expect_identical(m$kind, rep("L2", nrow(m)))
    expect_identical(m$a, m$b)
    expect_identical(S4Vectors::metadata(m)$features, NA_integer_)
})
