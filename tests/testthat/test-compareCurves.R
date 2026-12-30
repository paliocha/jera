test_that("periodic bases are periodic and spline bases have full rank", {
    t <- c(0, 5.5, 13, 23.9)
    for (type in c("fourier", "pbspline")) {
        b <- timeBasis(type, K = 2)
        expect_equal(.evalBasis(b, t), .evalBasis(b, t + 24))
    }
    b <- timeBasis("bspline", df = 4, range = c(0, 48))
    B <- .evalBasis(b, seq(0, 48, by = 4))
    expect_equal(dim(B), c(13L, 4L))
    expect_equal(qr(cbind(1, B))$rank, 5L)
})

test_that("registered shift recovers a known phase difference", {
    b <- timeBasis("fourier", period = 24)
    w <- 2 * pi / 24
    coefs <- function(a, ph) cbind(a * cos(w * ph), a * sin(w * ph))
    e <- .curveEffects(b, coefs(1, 6), coefs(1, 10), ngrid = 96)
    expect_equal(e$shift, 4)
    expect_equal(e$ampA, 1, tolerance = 1e-3)
    expect_lt(e$l2Registered, 1e-6)
})

test_that("both count engines find true DiffR with few false hits", {
    set.seed(42)
    se <- simulateCurves(300)
    truth <- SummarizedExperiment::rowData(se)$truth
    deseq2 <- if (requireNamespace("DESeq2", quietly = TRUE)) "DESeq2"
    for (engine in c("edgeR", deseq2)) {
        res <- suppressMessages(compareCurves(
            se,
            engine = engine,
            method = "test"
        ))
        hit <- res$category %in% c("change", "gain", "loss")
        trueDiff <- truth %in% c("change", "gain", "loss")
        expect_gt(mean(trueDiff[hit]), 0.9)
        expect_gt(mean(hit[trueDiff]), 0.8)
    }
    ## removed: model selection and summing of technical replicates
    expect_error(compareCurves(se, method = "select"))
    expect_error(compareCurves(se, techRep = "time"))
})

test_that("no DiffR is called when both groups share rhythms", {
    set.seed(7)
    se <- simulateCurves(
        300,
        prop = c(
            arrhythmic = 0.5,
            unchanged = 0.5,
            change = 0,
            gain = 0,
            loss = 0
        )
    )
    res <- compareCurves(se)
    rhythmic <- res$category != "arrhythmic"
    expect_lt(mean(res$category[rhythmic] != "unchanged"), 0.05)
})

test_that("inputs are validated", {
    set.seed(1)
    se <- simulateCurves(20)
    expect_error(compareCurves(se, time = "group"), "numeric")
    SummarizedExperiment::assay(se)[1, ] <- 0L
    expect_error(compareCurves(se, filter = FALSE), "zero counts")
    ## filtered features keep their rows, with NA results
    res <- compareCurves(se)
    expect_identical(rownames(res), rownames(se))
    expect_true(is.na(res$category[1]) && S4Vectors::metadata(res)$filtered[1])
    expect_true(all(is.na(S4Vectors::metadata(res)$coef[1, ])))
})

test_that("L2 summaries are exact integrals over the time domain", {
    ## Gram matrix by quadrature matches a fine Riemann sum
    for (b in list(
        timeBasis("pbspline", df = 5),
        timeBasis("bspline", df = 6, range = c(0, 44))
    )) {
        q <- .quadrature(b)
        Bq <- .evalBasis(b, q$t)
        r <- if (b$type == "pbspline") c(0, 24) else b$range
        tf <- seq(r[1], r[2], length.out = 2e5)
        Bf <- .evalBasis(b, tf)
        expect_equal(
            crossprod(Bq, q$w * Bq),
            crossprod(Bf) * diff(r) / 2e5,
            tolerance = 1e-4
        )
    }
    ## ||cos||_L2 over one period, normalised, is 1/sqrt(2)
    e <- .curveEffects(timeBasis("fourier"), cbind(1, 0), cbind(0, 0), 96)
    expect_equal(e$l2, 1 / sqrt(2))
})

test_that("functional PCA is orthonormal in L2 and reconstructs curves", {
    set.seed(3)
    se <- simulateCurves(300)
    ## B-splines: coefficient-space PCA would not be orthonormal in L2
    res <- compareCurves(se, basis = timeBasis("bspline", df = 6))
    fp <- functionalPCA(res, nComp = 6, ngrid = 2e4)
    H <- fp$harmonics
    tw <- c(0.5, rep(1, nrow(H) - 2), 0.5) / (nrow(H) - 1)
    expect_equal(
        crossprod(H, tw * H),
        diag(ncol(H)),
        tolerance = 1e-3,
        ignore_attr = TRUE
    )
    expect_equal(sum(fp$varExplained), 1)

    ## cosinor curves span exactly two dimensions; scores reconstruct them
    res <- compareCurves(se)
    fp <- functionalPCA(res, nComp = 2, denoise = FALSE)
    expect_equal(sum(fp$varExplained), 1)
    i <- which(res$category %in% c("change", "gain", "loss"))[1]
    cf <- S4Vectors::metadata(res)$coef[i, ]
    Bg <- .evalBasis(timeBasis(), fp$grid)
    d <- Bg %*% (cf[5:6] - cf[3:4])
    expect_equal(
        drop(fp$meanCurve + fp$harmonics %*% fp$scores[1, ]),
        drop(d - mean(d)),
        tolerance = 1e-8,
        ignore_attr = TRUE
    )
})

test_that("coefficient covariance matches DESeq2 standard errors", {
    skip_if_not_installed("DESeq2")
    set.seed(5)
    se <- simulateCurves(50)
    res <- suppressMessages(compareCurves(se, engine = "DESeq2"))
    se$c1 <- cos(2 * pi * se$time / 24)
    se$s1 <- sin(2 * pi * se$time / 24)
    dds <- DESeq2::DESeqDataSet(se, ~ group + group:c1 + group:s1)
    dds <- suppressMessages(DESeq2::DESeq(dds, quiet = TRUE))
    se1 <- unlist(S4Vectors::mcols(dds)[
        1,
        grep(
            "^SE_",
            names(S4Vectors::mcols(dds))
        )
    ])
    V <- S4Vectors::metadata(res)$vcov[1, , ]
    ## same model, different parametrisation: compare the group-B intercept
    expect_equal(sqrt(V[2, 2]), unname(se1[2]), tolerance = 1e-2)
})

test_that("coefficient covariance matches edgeR quasi-likelihood F-tests", {
    set.seed(5)
    se <- simulateCurves(200)
    md <- S4Vectors::metadata(compareCurves(se))
    inB <- as.numeric(md$group == levels(md$group)[2])
    B <- .evalBasis(md$basis, md$time)
    X <- cbind(1, inB, B * (1 - inB), B * inB)
    d <- edgeR::estimateDisp(
        edgeR::normLibSizes(edgeR::DGEList(SummarizedExperiment::assay(se))),
        X
    )
    F <- edgeR::glmQLFTest(edgeR::glmQLFit(d, X), coef = 5)$table$F
    ## one-coefficient Wald statistics from vcov reproduce the QL F
    expect_equal(
        median(md$coef[, 5]^2 / md$vcov[, 5, 5] / F),
        1,
        tolerance = 0.05
    )
})

test_that("propagated intervals cover the true values", {
    ## mostly arrhythmic features, as in real data: with only rhythmic ones,
    ## library-size normalisation picks up their joint rhythm and shifts all
    ## coefficients alike
    set.seed(11)
    se <- simulateCurves(
        1000,
        prop = c(
            arrhythmic = 0.6,
            unchanged = 0.2,
            change = 0.2,
            gain = 0,
            loss = 0
        )
    )
    rd <- SummarizedExperiment::rowData(se)
    res <- compareCurves(se)
    i <- which(rd$truth != "arrhythmic")[1:150]
    u <- curveUncertainty(res, features = i, nsim = 300)
    expect_gt(mean(u$ampALower <= rd$ampA[i] & rd$ampA[i] <= u$ampAUpper), 0.85)
    ch <- rd$truth[i] == "change"
    shift <- ((rd$phaseB - rd$phaseA + 12) %% 24 - 12)[i][ch]
    expect_gt(mean(u$shiftLower[ch] <= shift & shift <= u$shiftUpper[ch]), 0.9)
    ## signed amplitudes: intervals of flat curves reach 0
    f <- which(rd$truth == "arrhythmic")[1:100]
    u0 <- curveUncertainty(res, features = f, nsim = 300)
    expect_gt(mean(u0$ampALower <= 0), 0.75)
})

test_that("denoised fPCA removes estimation variance", {
    set.seed(3)
    res <- compareCurves(simulateCurves(300))
    raw <- functionalPCA(res, denoise = FALSE)
    dn <- functionalPCA(res, denoise = TRUE)
    expect_lt(sum(dn$values), sum(raw$values))
    expect_true(all(dn$scoreSE > 0))
})

test_that("q-values follow Storey and fall back to BH", {
    set.seed(9)
    p <- c(runif(800), rbeta(200, 0.1, 5))
    q <- .qvalue(p)
    expect_equal(q, qvalue::qvalue(p)$qvalues, ignore_attr = TRUE)
    expect_lt(attr(q, "pi0"), 1)
    ## too few p-values to estimate pi0: BH
    p <- runif(20) * 0.5
    expect_equal(
        .qvalue(c(p, NA)),
        c(p.adjust(p, "BH"), NA),
        ignore_attr = TRUE
    )
    res <- compareCurves(simulateCurves(200), method = "test")
    pi0 <- S4Vectors::metadata(res)$pi0
    expect_named(pi0, c("rhythm", "A", "B", "diff", "same"))
    expect_false(anyNA(pi0))
})

test_that("mash finds true DiffR and gives shrunk change curves", {
    set.seed(8)
    se <- simulateCurves(300, times = seq(0, 20, by = 4), nRep = 4)
    truth <- SummarizedExperiment::rowData(se)$truth
    res <- compareCurves(se, method = "mash")
    hit <- res$category %in% c("change", "gain", "loss")
    trueDiff <- truth %in% c("change", "gain", "loss")
    expect_gt(mean(trueDiff[hit]), 0.9)
    expect_gt(mean(hit[trueDiff]), 0.8)
    pr <- as.matrix(res[, c(
        "pArrhythmic",
        "pSame",
        "pGain",
        "pLoss",
        "pChange"
    )])
    expect_equal(unname(rowSums(pr)), rep(1, nrow(pr)), tolerance = 1e-8)
    pNo <- res$pArrhythmic + res$pSame
    expect_lt(mean(pNo[trueDiff]), mean(pNo[!trueDiff]))
    ## shrinkage: posterior change curves are no longer than the raw ones
    expect_lt(median(res$l2Shrunk / res$l2), 1)
    ## Storey shares estimate prevalence: any rhythm, per group, any difference
    pr <- S4Vectors::metadata(res)$prevalence
    expect_named(pr, c("rhythm", "A", "B", "diff"))
    expect_lt(abs(pr[["diff"]] - mean(trueDiff)), 0.08)
    expect_lt(
        abs(pr[["A"]] - mean(truth %in% c("unchanged", "change", "loss"))),
        0.08
    )
    te <- compareCurves(se, method = "test")
    expect_equal(S4Vectors::metadata(te)$prevalence, pr)
    ## when the groups differ: counts of credible changes over the grid
    for (r in list(res, te)) {
        td <- S4Vectors::metadata(r)$timeDiff
        expect_named(td, c("time", "higher", "lower"))
        n <- td$higher + td$lower
        expect_gt(max(n), 0)
        expect_lte(max(n), sum(r$category %in% c("change", "gain", "loss")))
    }
    fp <- functionalPCA(res, curves = "mash")
    expect_equal(nrow(fp$scores), sum(hit))
    expect_error(
        functionalPCA(compareCurves(se, method = "test"), curves = "mash"),
        "mash"
    )
})

test_that("lfdr-based q-values are running means of sorted lfdr", {
    expect_equal(.lfdrQ(c(0.3, 0.1, 0.2)), c(0.2, 0.1, 0.15))
    ## not below the plug-in FDR of null draws: 0, 1 and 2 features without
    ## a difference expected among the first 1, 2 and 3
    nl <- list(lfdr = c(0.15, 0.25), n = c(1, 2))
    expect_equal(.lfdrQ(c(0.3, 0.1, 0.2, NA), nl), c(2 / 3, 0.1, 0.5, NA))
    expect_equal(
        .lfdrQ(c(0.3, 0.1, 0.2), list(lfdr = NULL, n = numeric(0))),
        c(0.2, 0.1, 0.15)
    )
})

test_that("the stream of the null draws is its own and leaves R's alone", {
    set.seed(1)
    s <- .Random.seed
    u <- .unifStream(1000, 1)
    expect_identical(.Random.seed, s)
    expect_identical(u, .unifStream(1000, 1))
    expect_true(all(u > 0 & u < 1))
    expect_lt(abs(mean(u) - 0.5), 0.03)
    expect_false(identical(u, .unifStream(1000, 2)))
})

test_that("mash qDiff holds the FDR when every true difference is large", {
    dr <- c("change", "gain", "loss")
    set.seed(1)
    se <- simulateCurves(4000)
    truth <- SummarizedExperiment::rowData(se)$truth
    s <- .Random.seed
    res <- compareCurves(se)
    ## reproducible, and the caller's random numbers are not used
    expect_identical(.Random.seed, s)
    call <- res$category %in% dr
    ## 62 false calls of 1269 (0.049); the running mean of the lfdr alone
    ## gave 118 of 1327 (0.089). Monte Carlo error of the proportion: 0.006
    expect_lte(sum(call & !truth %in% dr) / sum(call), 0.05 + 2 * 0.006)
    expect_gt(mean(call[truth %in% dr]), 0.98)
    ## never below the running mean, and above it near the threshold
    q0 <- .lfdrQ(res$pArrhythmic + res$pSame)
    expect_true(all(res$qDiff >= q0, na.rm = TRUE))
    expect_gt(sum(res$qDiff >= 0.05 & q0 < 0.05, na.rm = TRUE), 30)
    ## two harmonics: 0.051 (0.090)
    set.seed(1)
    se <- simulateCurves(2000)
    truth <- SummarizedExperiment::rowData(se)$truth
    b <- timeBasis("fourier", K = 2, period = 24)
    res <- suppressWarnings(compareCurves(se, basis = b))
    call <- res$category %in% dr
    expect_lte(sum(call & !truth %in% dr) / sum(call), 0.05 + 2 * 0.009)
    expect_true(all(
        res$qDiff >= .lfdrQ(res$pArrhythmic + res$pSame),
        na.rm = TRUE
    ))
    ## no differences: no calls
    set.seed(2)
    se <- simulateCurves(
        1000,
        prop = c(
            arrhythmic = 0.6,
            unchanged = 0.4,
            change = 0,
            gain = 0,
            loss = 0
        )
    )
    for (K in 1:2) {
        res <- suppressWarnings(compareCurves(
            se,
            basis = timeBasis("fourier", K = K, period = 24)
        ))
        expect_identical(sum(res$category %in% dr), 0L)
    }
})

test_that("compiled mixture fit reproduces mashr::mash", {
    skip_if_not_installed("mashr")
    set.seed(1)
    J <- 300
    R <- 3
    V <- array(0, c(R, R, J))
    for (j in seq_len(J)) {
        A <- matrix(rnorm(R * R, sd = 0.3), R)
        V[,, j] <- crossprod(A) + diag(R)
    }
    B <- rbind(matrix(0, 200, R), matrix(rnorm(100 * R, sd = 2), 100)) +
        t(vapply(
            seq_len(J),
            \(j) {
                drop(t(chol(V[,, j])) %*% rnorm(R))
            },
            numeric(R)
        ))
    S <- t(vapply(seq_len(J), \(j) sqrt(diag(V[,, j])), numeric(R)))
    d <- mashr::mash_set_data(
        B,
        S,
        V = array(apply(V, 3, stats::cov2cor), c(R, R, J))
    )
    U <- mashr::cov_canonical(d, c("identity", "singletons"))
    ## the grid of scales of .mixFit (from sums over the coordinates)
    s2 <- rowSums(S^2)
    gmax <- 2 * sqrt(max(rowSums(B^2) - s2))
    gmin <- sqrt(min(s2) / R) / 10
    grid <- sqrt(2)^(-ceiling(log2(gmax / gmin) / log2(sqrt(2))):0) * gmax
    m <- mashr::mash(
        d,
        U,
        grid = grid,
        algorithm.version = "R",
        verbose = FALSE
    )
    f <- .mixFit(B, V, U, calibrate = FALSE)
    expect_equal(
        f$lfdr,
        unname(m$posterior_weights[, "null"]),
        tolerance = 1e-6
    )
    expect_equal(
        f$posteriorMean,
        m$result$PosteriorMean,
        tolerance = 1e-6,
        ignore_attr = TRUE
    )
})

test_that("every row of .mixFit() is normalised: no lfdr is NaN (#204)", {
    ## one feature so far out that its null likelihood underflows relative
    ## to its best class, among features without a difference. Where the
    ## bound on the null weight takes all weight from that class (seed 3;
    ## in seed 1 the bound does not bind) the likelihoods of the feature
    ## are 0 in every component that is left: its row is normalised on
    ## the log scale, and under a mixture without any weight off the
    ## null it has no difference (lfdr 1; it was NaN)
    V <- array(diag(2), c(2L, 2L, 2000L))
    for (seed in c(1, 3)) {
        set.seed(seed)
        Z <- matrix(stats::rnorm(4000), 2000)
        Z[1, ] <- c(30, 30)
        m <- .mixFit(Z, V, list(diag(2)))
        expect_false(anyNA(m$lfdr))
        expect_true(all(m$lfdr >= 0 & m$lfdr <= 1))
        expect_equal(rowSums(m$W), rep(1, 2000L), tolerance = 1e-12)
        expect_true(all(is.finite(m$posteriorMean)))
        expect_gt(min(m$lfdr[-1]), 0.5)
        if (seed == 1) {
            expect_lt(m$lfdr[1], 1e-10)
        }
        if (seed == 3) {
            expect_identical(m$pi[1], 1)
            expect_identical(m$lfdr, rep(1, 2000L))
            expect_identical(unname(m$posteriorMean), matrix(0, 2000L, 2L))
        }
    }
    ## without the bound the feature is called
    expect_lt(.mixFit(Z, V, list(diag(2)), calibrate = FALSE)$lfdr[1], 1e-10)
    ## the same where the weights themselves leave nothing off the null
    ## (a prior weight on the null that the data cannot outweigh)
    m <- .mixFit(Z, V, list(diag(2)), nullweight = 1e8, calibrate = FALSE)
    expect_identical(m$pi[1], 1)
    expect_identical(m$lfdr, rep(1, 2000L))
})

test_that("the log-scale normalisation of .mixFit() gives the posterior weights (#204)", {
    ## the weights of rows whose likelihoods underflow, against the
    ## likelihoods times the mixture weights worked out here
    byHand <- function(m, Z, V, rows) {
        on <- m$pi > 0
        lw <- .mixLoglik(
            Z[rows, , drop = FALSE],
            V[,, rows, drop = FALSE],
            m$U,
            1L
        )
        lw <- lw[, on, drop = FALSE] + rep(log(m$pi[on]), each = length(rows))
        w <- exp(lw - apply(lw, 1, max))
        W <- matrix(0, length(rows), length(m$pi))
        W[, on] <- w / rowSums(w)
        W
    }
    J <- 400L
    Ul <- list(any = diag(2), first = diag(c(1, 0)))
    ## two rows outside the fit, with covariances of their own, among
    ## features that give weight to both classes at several scales
    set.seed(5)
    Z <- matrix(stats::rnorm(2 * J), J)
    Z[1:40, ] <- Z[1:40, ] * 4
    Z[41:80, 1] <- Z[41:80, 1] * 4
    Z[J - 1, ] <- c(150, 0.5)
    Z[J, ] <- c(-200, 2)
    V <- array(diag(2), c(2L, 2L, J))
    V[,, J] <- diag(c(1, 3))
    far <- (J - 1):J
    m <- .mixFit(Z, V, Ul, fitRows = seq_len(J) <= J - 2L)
    expect_gt(sum(m$pi > 0), 3L)
    expect_equal(m$W[far, ], byHand(m, Z, V, far), tolerance = 1e-10)
    ## the weight of each row is shared between two components, and not
    ## in the same way
    top <- apply(m$W[far, ], 1, max)
    expect_true(all(top > 0.55 & top < 0.7))
    expect_gt(abs(m$W[far[1], which.max(m$W[far[2], ])] - top[2]), 0.1)
    ## no rows left out: a class in the null set keeps weight at several
    ## scales when the bound takes the weight from the other class, in
    ## which the one far feature lies (its weights were NaN)
    set.seed(5)
    Z <- matrix(stats::rnorm(2 * J), J)
    Z[1:60, 1] <- Z[1:60, 1] * 4
    Z[J, ] <- c(150, 150)
    V <- array(diag(2), c(2L, 2L, J))
    m <- .mixFit(Z, V, Ul, null = 2L)
    expect_gt(sum(m$pi > 0), 2L)
    expect_identical(sum(m$pi[m$comp == 1L]), 0)
    expect_false(anyNA(m$W))
    expect_equal(m$W[J, ], byHand(m, Z, V, J)[1, ], tolerance = 1e-10)
    expect_equal(sum(m$W[J, m$comp == 2L]), 1, tolerance = 1e-12)
})

test_that("a difference that is alone: mash gives a q-value, method = \"test\" calls it (#204)", {
    J <- 400L
    tt <- rep(seq(0, 44, by = 4), each = 2)
    g <- rep(c("A", "B"), each = length(tt))
    tm <- c(tt, tt)
    i <- J / 2 + 1L
    set.seed(1)
    amp <- c(rep(0, J / 2), stats::runif(J / 2, 0.4, 1.5))
    ph <- stats::runif(J, 0, 24)
    mu <- 6 + amp * cos(2 * pi * outer(ph, tm, \(p, t) t - p) / 24)
    ## one feature in antiphase between the groups, amplitude 1
    mu[i, ] <- 6 + ifelse(g == "A", 1, -1) * cos(2 * pi * (tm - ph[i]) / 24)
    y <- mu + stats::rnorm(length(mu), 0, 0.3)
    rownames(y) <- paste0("f", seq_len(J))
    se <- SummarizedExperiment::SummarizedExperiment(
        list(expr = y),
        colData = S4Vectors::DataFrame(time = tm, group = g)
    )
    ## the route that ?compareCurves names for one or very few differences
    rt <- suppressMessages(compareCurves(se, engine = "limma", method = "test"))
    expect_lt(rt$qDiff[i], 1e-10)
    expect_false(any(rt$qDiff[-i] < 0.05))
    ## mash: every q-value is a number and no feature without a
    ## difference is called. The bound on the null weight leaves the
    ## feature itself uncalled, as the help says (this expectation fails
    ## when that changes, and the help is then to be changed with it)
    res <- suppressMessages(compareCurves(se, engine = "limma"))
    expect_false(anyNA(res$qDiff))
    expect_false(any(res$qDiff[-i] < 0.05))
    expect_gt(res$qDiff[i], 0.5)
})

test_that("tensor sandwich equals the per-slice product", {
    set.seed(1)
    A <- array(0, c(5, 3, 3))
    for (j in 1:5) {
        A[j, , ] <- crossprod(matrix(rnorm(9), 3))
    }
    M <- matrix(rnorm(6), 2)
    X <- .sandwich(A, M)
    for (j in 1:5) {
        expect_equal(X[j, , ], M %*% A[j, , ] %*% t(M))
    }
})

test_that("FFT shift search resolves sub-grid shifts and flat curves", {
    b <- timeBasis("fourier", period = 24)
    w <- 2 * pi / 24
    coefs <- function(a, ph) cbind(a * cos(w * ph), a * sin(w * ph))
    ## 4.1 h is between lags of the 0.25 h grid
    e <- .curveEffects(b, coefs(1, 6), coefs(1, 10.1), ngrid = 96)
    expect_equal(e$shift, 4.1, tolerance = 1e-3)
    expect_lt(e$l2Registered, 1e-3)
    ## wrapping across the period boundary
    e <- .curveEffects(b, coefs(1, 22), coefs(1, 1), ngrid = 96)
    expect_equal(e$shift, 3, tolerance = 1e-3)
    e <- .curveEffects(b, coefs(1, 6), coefs(0, 0), ngrid = 96)
    expect_true(is.na(e$shift))
    expect_equal(e$l2Registered, e$l2)
})

test_that("a gene with zero counts in one group does not break any method", {
    set.seed(6)
    se <- simulateCurves(200, times = seq(0, 20, by = 4), nRep = 4)
    y <- SummarizedExperiment::assay(se)
    y[1, se$group == "B"] <- 0L
    SummarizedExperiment::assay(se) <- y
    for (m in c("test", "mash")) {
        res <- compareCurves(se, method = m)
        expect_equal(nrow(res), 200L)
        ## no curve in group B, so no equivalence test that involves it
        expect_true(is.na(res$ampB[1]))
        expect_true(is.na(res$qFlatB[1]))
        expect_false(is.na(res$qFlatA[1]))
        if (m == "test") {
            expect_true(is.na(res$pEquiv[1]) && is.na(res$qSame[1]))
            expect_false(anyNA(res$pEquiv[!is.na(res$ampB)]))
        }
    }
    expect_true(all(is.na(res$pSame) | (res$pSame >= 0 & res$pSame <= 1)))
})

test_that("non-positive-definite components get zero likelihood", {
    V <- array(diag(2), c(2, 2, 1))
    U <- array(c(diag(2), -2 * diag(2)), c(2, 2, 2))
    ll <- .mixLoglik(matrix(c(0.5, -0.5), 1), V, U)
    expect_true(is.finite(ll[1, 1]))
    expect_equal(ll[1, 2], -Inf)
})

test_that("curveUncertainty is reproducible across BiocParallel backends", {
    set.seed(4)
    res <- compareCurves(simulateCurves(100))
    i <- which(res$category %in% c("change", "gain", "loss"))[1:6]
    a <- curveUncertainty(
        res,
        i,
        nsim = 50,
        BPPARAM = BiocParallel::SerialParam(RNGseed = 1)
    )
    b <- curveUncertainty(
        res,
        i,
        nsim = 50,
        BPPARAM = BiocParallel::MulticoreParam(2, RNGseed = 1)
    )
    expect_identical(a, b)
})

test_that("the melica example data are clean counts with clock and ZT axes", {
    data(melica, package = "jera", envir = environment())
    y <- SummarizedExperiment::assay(melica)
    expect_type(y, "integer")
    expect_true(all(rowSums(y) > 0))
    expect_setequal(melica$clock, c(3, 7, 11, 15, 19, 23))
    expect_identical(
        unname(melica$ZT[melica$clock == 3]),
        rep(c(23, 19), table(melica$photoperiod[melica$clock == 3]))
    )
    expect_identical(levels(melica$photoperiod), c("LD", "SD"))
})

test_that("a group without counts gets NA curve summaries, not numbers", {
    set.seed(3)
    se <- simulateCurves(100)
    inB <- se$group == levels(factor(se$group))[2]
    y <- SummarizedExperiment::assay(se)
    y[1, inB] <- 0L
    y[1, which(inB)[1]] <- 1L
    SummarizedExperiment::assay(se) <- y
    res <- compareCurves(se, filter = FALSE)
    expect_true(is.finite(res$ampA[1]))
    expect_true(all(is.na(c(res$ampB[1], res$peakB[1], res$shift[1]))))
    expect_true(is.na(res$levelDiff[1]))
    u <- curveUncertainty(res, features = 1:2, nsim = 50)
    expect_true(all(is.na(u[1, c("ampB", "ampBLower", "ampBUpper")])))
    v <- c("levelDiff", "levelDiffSE", "levelDiffUpper")
    expect_true(all(is.na(u[1, v])))
    expect_true(all(is.finite(unlist(u[2, ]))))
})

test_that("mash makes no posterior statement without counts in a group", {
    set.seed(6)
    se <- simulateCurves(300, times = seq(0, 20, by = 4), nRep = 4)
    y <- SummarizedExperiment::assay(se)
    y[1:5, se$group == "B"] <- 0L
    y[6:10, se$group == "A"] <- 0L
    SummarizedExperiment::assay(se) <- y
    ne <- 1:10
    res <- compareCurves(se)
    post <- c(
        "pArrhythmic",
        "pSame",
        "pGain",
        "pLoss",
        "pChange",
        "qDiff",
        "qSame",
        "lfsrMin",
        "hoursDiff",
        "l2Shrunk"
    )
    tab <- as.matrix(as.data.frame(res[, post]))
    expect_true(all(is.na(tab[ne, ])))
    expect_false(anyNA(tab[-ne, ]))
    md <- S4Vectors::metadata(res)$mash
    for (k in c("lfsr", "exceed", "posteriorDiff")) {
        expect_true(all(is.na(md[[k]][ne, ])))
        expect_false(anyNA(md[[k]][-ne, ]))
    }
    ## the category stays, by the rhythm tests and the level as in "test"
    rt <- compareCurves(se, method = "test")
    expect_identical(res$category[ne], rt$category[ne])
    expect_identical(
        as.character(res$category[c(1, 5, 6, 7)]),
        c("loss", "loss", "gain", "gain")
    )
    expect_true(all(res$category[ne] %in% c("arrhythmic", "gain", "loss")))
    ## these features are out of the family: qSame is the running mean of
    ## the sorted probabilities of the others, and qDiff is not below its own
    run <- function(lfdr) {
        o <- order(lfdr, na.last = NA)
        list(o = o, q = cumsum(lfdr[o]) / seq_along(o))
    }
    rs <- run(1 - res$pSame)
    expect_length(rs$o, nrow(res) - length(ne))
    expect_equal(res$qSame[rs$o], rs$q, tolerance = 1e-12)
    rd <- run(res$pArrhythmic + res$pSame)
    expect_true(all(res$qDiff[rd$o] >= rd$q - 1e-12))
    ## functions of the fit: no statement either, and no error
    set.seed(9)
    s2 <- simulateCurves(300, times = seq(0, 20, by = 4), nRep = 4)
    r2 <- compareCurves(s2)
    cr <- compareResponses(
        res,
        c("A", "B", "A", "B"),
        res2 = r2,
        method = "mash"
    )
    int <- c("lfdr", "qInteraction", "l2Interaction")
    int <- as.matrix(as.data.frame(cr[, int]))
    expect_true(all(is.na(int[ne, ])))
    expect_false(anyNA(int[-ne, ]))
    expect_false(any(cr$differs[ne]))
    dr <- which(res$category %in% c("change", "gain", "loss"))
    fp <- functionalPCA(res, curves = "mash")
    expect_identical(nrow(fp$scores), length(setdiff(dr, ne)))
    expect_false(anyNA(fp$scores))
})

test_that("the L2 equivalence test holds its size on the boundary", {
    set.seed(6)
    R <- 4
    V <- crossprod(matrix(stats::rnorm(R * R), R)) * 0.01
    e <- eigen(V, symmetric = TRUE)
    L <- t(chol(V))
    ## worst case on the boundary ||theta|| = delta, and theta = 0
    rate <- vapply(
        list(e$vectors[, 1] * 0.25, e$vectors[, R] * 0.25),
        \(th) {
            Z <- t(th + L %*% matrix(stats::rnorm(R * 5000), R))
            mean(.equivP(Z, array(V, c(R, R, 5000)), 0.25^2) < 0.05)
        },
        1
    )
    expect_true(all(rate < 0.06))
    Z0 <- t(L %*% matrix(stats::rnorm(R * 2000), R)) * 0.2
    expect_gt(
        mean(.equivP(Z0, array(V * 0.04, c(R, R, 2000)), 0.25^2) < 0.05),
        0.5
    )
})

test_that("the L2 equivalence test of one dimension is the noncentral chi-square", {
    set.seed(8)
    J <- 500
    z <- stats::rnorm(J, sd = 0.3)
    v <- stats::rexp(J, 20) + 0.001
    ref <- stats::pchisq(z^2 / v, 1, ncp = 0.25 / v)
    for (nt in c(1L, 2L)) {
        p <- .equivP(matrix(z), array(v, c(1, 1, J)), 0.25, nt)
        expect_equal(p, ref, tolerance = 1e-12)
    }
    ## a covariance of rank one in two dimensions takes the same path
    u <- c(3, 4) / 5
    V <- vapply(v, \(x) x * tcrossprod(u), matrix(0, 2, 2))
    Z <- cbind(z * u[1], z * u[2])
    expect_equal(.equivP(Z, V, 0.25, 2L), ref, tolerance = 1e-8)
})

## References for the generalised chi-square that are accurate in relative
## terms in the lower tail: a convolution of two (noncentral) chi-squares,
## integrated over a positive function.
## l1 (x1 + b1)^2 + l2 (x2 + b2)^2 <= x, with y = u^2 for the second term
refCdf2 <- function(lam, b2, x) {
    stats::integrate(
        \(u) {
            stats::pchisq((x - u^2) / lam[1], 1, b2[1]) *
                stats::dchisq(u^2 / lam[2], 1, b2[2]) /
                lam[2] *
                2 *
                u
        },
        0,
        sqrt(x),
        rel.tol = 1e-12,
        abs.tol = 0,
        subdivisions = 2000L
    )$value
}
## eigenvalues (l1, l1, l2, l2), the noncentrality on one direction of l1
refCdf4 <- function(l1, l2, ncp, x) {
    stats::integrate(
        \(y) {
            stats::pchisq((x - y) / l1, 2, ncp) * stats::dchisq(y / l2, 2) / l2
        },
        0,
        x,
        rel.tol = 1e-12,
        abs.tol = 0,
        subdivisions = 2000L
    )$value
}

test_that("the L2 equivalence p-values are exact in the lower tail", {
    set.seed(11)
    J <- 80
    delta2 <- 0.25^2 / 2
    l1 <- stats::rexp(J, 20) + 1e-3
    l2 <- l1 * 10^stats::runif(J, 0, 4)
    ## observed squared norms from far below the boundary up to it
    x <- (delta2 + l1 + l2) * 10^stats::runif(J, -12, -0.5)
    u <- c(3, 4) / 5
    Q <- cbind(u, c(-u[2], u[1]))
    ## two dimensions, in a rotated frame
    V <- vapply(seq_len(J), \(j) Q %*% (c(l1[j], l2[j]) * t(Q)), diag(2))
    ref <- vapply(
        seq_len(J),
        \(j) {
            max(
                refCdf2(c(l1[j], l2[j]), c(delta2 / l1[j], 0), x[j]),
                refCdf2(c(l1[j], l2[j]), c(0, delta2 / l2[j]), x[j])
            )
        },
        0
    )
    p <- .equivP(sqrt(x) %o% u, V, delta2)
    ## where the saddlepoint is refined (p below 0.3)
    s <- ref < 0.2
    expect_gt(sum(s), 60)
    expect_lt(min(ref[s]), 1e-10)
    expect_lt(max(abs(p[s] / ref[s] - 1)), 1e-8)
    ## four dimensions with two pairs of equal eigenvalues
    V4 <- vapply(seq_len(J), \(j) diag(c(l1[j], l1[j], l2[j], l2[j])), diag(4))
    x4 <- (delta2 + 2 * l1 + 2 * l2) * 10^stats::runif(J, -6, -0.5)
    ref4 <- vapply(
        seq_len(J),
        \(j) {
            max(
                refCdf4(l1[j], l2[j], delta2 / l1[j], x4[j]),
                refCdf4(l2[j], l1[j], delta2 / l2[j], x4[j])
            )
        },
        0
    )
    p4 <- .equivP(cbind(sqrt(x4), 0, 0, 0), V4, delta2)
    s <- ref4 < 0.2
    expect_gt(sum(s), 60)
    expect_lt(min(ref4[s]), 1e-10)
    expect_lt(max(abs(p4[s] / ref4[s] - 1)), 1e-8)
})

test_that("the L2 equivalence p-values hold where the series gives up", {
    ## a noncentrality above 1300 underflows the first coefficient of the
    ## series; these features take Imhof's integral (absolute error 1e-6)
    delta2 <- 0.25^2 / 2
    lam <- c(2e-5, 3e-5)
    x <- delta2 * c(0.9, 0.92, 0.94, 0.96)
    ref <- vapply(
        x,
        \(x) {
            max(
                refCdf2(lam, c(delta2 / lam[1], 0), x),
                refCdf2(lam, c(0, delta2 / lam[2]), x)
            )
        },
        0
    )
    ## small enough to be refined (below 0.3) and far above the error
    expect_true(all(ref > 1e-3 & ref < 0.28))
    p <- .equivP(cbind(sqrt(x), 0), array(diag(lam), c(2, 2, 4)), delta2)
    expect_equal(p, ref, tolerance = 1e-5)
})

test_that("the L2 equivalence test does not depend on the number of threads", {
    set.seed(7)
    R <- 4
    J <- 2000
    Z <- matrix(stats::rnorm(J * R, sd = 0.3), J, R)
    V <- vapply(
        seq_len(J),
        \(j) {
            crossprod(matrix(stats::rnorm(R * R), R) / 4) + diag(0.01, R)
        },
        matrix(0, R, R)
    )
    p1 <- .equivP(Z, V, 0.5, 1L)
    ## most features take the exact series (p below 0.3)
    expect_gt(mean(p1 < 0.3), 0.5)
    for (nt in c(2L, 4L)) {
        expect_identical(.equivP(Z, V, 0.5, nt), p1)
    }
})

test_that("lfsr of curve functionals matches the mixture posterior", {
    set.seed(9)
    R <- 4
    V <- array(diag(R) * 0.05, c(R, R, 2))
    S <- diag(2) * 0.3
    U <- array(0, c(R, R, 3))
    U[,, 2] <- kronecker(matrix(1, 2, 2), S) # equal curves: difference 0
    U[,, 3] <- diag(R) * 0.3
    Z <- matrix(c(0.5, -0.2, 0.1, 0.4, 0.3, 0.3, 0.3, 0.3), 2, byrow = TRUE)
    W <- matrix(c(0.1, 0.4, 0.5), 2, 3, byrow = TRUE)
    A <- cbind(-diag(2), diag(2))[c(1, 2, 1), ]
    A[3, ] <- A[3, ] + c(0, -0.5, 0, 0.5)
    mc <- t(vapply(
        1:2,
        \(j) {
            d <- do.call(
                rbind,
                lapply(1:3, \(p) {
                    n <- round(2e5 * W[j, p])
                    Up <- U[,, p]
                    m <- Up %*% solve(Up + V[,, j], Z[j, ])
                    Sp <- Up - Up %*% solve(Up + V[,, j], Up)
                    e <- eigen((Sp + t(Sp)) / 2, symmetric = TRUE)
                    x <- sweep(
                        matrix(stats::rnorm(n * R), n) %*%
                            (t(e$vectors) * sqrt(pmax(e$values, 0))),
                        2,
                        m,
                        "+"
                    )
                    x %*% t(A)
                })
            )
            c(
                pmin(colMeans(d <= 1e-6), colMeans(d >= -1e-6)), # rank-deficient draws: ~1e-9
                colMeans(abs(d) > 0.2)
            )
        },
        numeric(6)
    ))
    lf <- .mixLfsr(Z, V, U, W, A, delta = 0.2)
    expect_equal(lf$lfsr, mc[, 1:3], tolerance = 0.01)
    expect_equal(lf$exceed, mc[, 4:6], tolerance = 0.01)
})

test_that("a rhythm in one group only is loss even without reads in the other", {
    set.seed(13)
    se <- simulateCurves(
        400,
        prop = c(
            arrhythmic = 0.5,
            unchanged = 0.2,
            change = 0.1,
            gain = 0,
            loss = 0.2
        )
    )
    rd <- SummarizedExperiment::rowData(se)
    y <- SummarizedExperiment::assay(se)
    i <- which(rd$truth == "loss" & rd$ampA > 1)[1]
    y[i, se$group == "B"] <- 0L # no reads at all in group B
    SummarizedExperiment::assay(se) <- y
    res <- compareCurves(se, filter = FALSE)
    expect_true(is.na(res$ampB[i]))
    expect_identical(as.character(res$category[i]), "loss")
})

test_that("loss without a curve rests on the mean level, not the start", {
    ## group B has no counts in the second cycle and four times the counts
    ## in the first: its level at time 0 (the level column of a "bspline"
    ## basis) differs from A's, while its curve and mean level are not
    ## estimable. Before, the level column alone called 17 of these loss
    set.seed(1)
    se <- simulateCurves(300, nRep = 3)
    rd <- SummarizedExperiment::rowData(se)
    f <- which(rd$truth %in% c("unchanged", "loss", "change"))[1:20]
    y <- SummarizedExperiment::assay(se)
    B <- se$group == "B"
    y[f, B & se$time >= 24] <- 0L
    y[f, B & se$time < 24] <- 4L * y[f, B & se$time < 24]
    SummarizedExperiment::assay(se) <- y
    b <- timeBasis("bspline", df = 4)
    ## B's libraries stand out in these 20 of 300 features
    expect_warning(
        res <- compareCurves(se, basis = b, method = "test"),
        "in a minority of features"
    )
    md <- S4Vectors::metadata(res)
    z <- md$coef[f, 2] / sqrt(md$vcov[f, 2, 2])
    expect_true(all(is.na(res$ampB[f]) & !is.na(res$ampA[f])))
    expect_gte(sum(2 * pnorm(-abs(z)) < 0.01), 10)
    expect_true(all(res$qLevel[f] > 0.5))
    expect_false(any(res$category[f] %in% c("loss", "gain")))
    ## the rule for every feature with a curve in one group only
    one <- xor(is.na(res$ampA), is.na(res$ampB))
    lg <- res$category %in% c("loss", "gain")
    expect_true(all(res$qLevel[one & lg] < 0.05))
    expect_warning(
        r2 <- compareCurves(se, basis = b, method = "mash"),
        "in a minority of features"
    )
    expect_false(any(r2$category[f] %in% c("loss", "gain")))
    expect_equal(r2$qLevel, res$qLevel)
})

test_that("lfsr shading follows features when some are filtered", {
    set.seed(14)
    se <- simulateCurves(300)
    y <- SummarizedExperiment::assay(se)
    y[1:5, ] <- 0L # filtered out
    SummarizedExperiment::assay(se) <- y
    res <- compareCurves(se, method = "mash")
    lf <- S4Vectors::metadata(res)$mash$lfsr
    expect_identical(nrow(lf), nrow(res))
    expect_true(all(is.na(lf[1:5, ])))
    expect_equal(unname(apply(lf, 1, min)), res$lfsrMin)
    for (i in c(6, which(res$lfsrMin > 0.5)[1])) {
        .built(plotCurves(res, i))
    }
})

test_that("limma engine reproduces limma's moderated F-tests", {
    set.seed(15)
    se <- simulateCurves(200)
    y <- log2(SummarizedExperiment::assay(se) + 1)
    SummarizedExperiment::assay(se) <- y
    res <- compareCurves(
        se,
        engine = "limma",
        method = "test",
        groupVariance = FALSE
    )
    B <- .evalBasis(timeBasis(), se$time)
    inB <- as.numeric(se$group == "B")
    X <- cbind(1, inB, B * (1 - inB), B * inB)
    C <- rbind(0, 0, -diag(2), diag(2))
    f <- limma::eBayes(limma::contrasts.fit(limma::lmFit(y, X), C))
    expect_equal(res$pDiff, unname(f$F.p.value), tolerance = 1e-8)
})

test_that("limma engine calls a rhythm undetected in the other group loss", {
    set.seed(16)
    se <- simulateCurves(200)
    y <- log2(SummarizedExperiment::assay(se) + 1)
    inA <- se$group == "A"
    y[1, inA] <- 5 +
        2 * cos(2 * pi * se$time[inA] / 24) +
        rnorm(sum(inA), sd = 0.2)
    y[1, !inA] <- NA # not detected
    y[2, sample(ncol(y), 3)] <- NA # scattered missing values
    SummarizedExperiment::assay(se) <- y
    for (method in c("test", "mash")) {
        res <- compareCurves(se, engine = "limma", method = method)
        expect_identical(as.character(res$category[1]), "loss")
        expect_true(is.na(res$ampB[1]))
        expect_false(is.na(res$pDiff[2] %||% res$qDiff[2]))
    }
})

test_that("a batch nested in the groups is fitted, not rejected", {
    set.seed(17)
    se <- simulateCurves(200, nRep = 3)
    se$ind <- paste0(se$group, rep_len(1:3, ncol(se)))
    ## one of its five columns is the difference in level between the groups
    expect_message(
        res <- compareCurves(se, batch = "ind"),
        "batch 'ind': 1 of its 5 columns cannot be estimated apart from the group levels and was dropped"
    )
    expect_identical(ncol(S4Vectors::metadata(res)$coef), 6L + 4L)
    expect_gt(
        mean(res$category == SummarizedExperiment::rowData(se)$truth),
        0.7
    )
    expect_identical(
        S4Vectors::metadata(res)$batchDropped,
        data.frame(
            batch = "ind",
            columns = 5L,
            dropped = 1L,
            confounded = "the group levels"
        )
    )
})

test_that("confounded batch columns are reported, a crossed batch is silent", {
    set.seed(18)
    se <- simulateCurves(100, nRep = 2)
    r0 <- compareCurves(se, method = "test")
    expect_null(S4Vectors::metadata(r0)$batchDropped)
    ## a batch that is the group: dropped whole, the fit is that without it
    se$lane <- as.character(se$group)
    expect_warning(
        r1 <- compareCurves(se, batch = "lane", method = "test"),
        "batch 'lane' cannot be estimated apart from the group levels and was dropped: the fit is the same as without it"
    )
    expect_identical(r1$pDiff, r0$pDiff)
    expect_identical(S4Vectors::metadata(r1)$batchDropped$dropped, 1L)
    ## names on `batch` play no part
    expect_warning(
        r1n <- compareCurves(se, batch = c(b = "lane"), method = "test"),
        "batch 'lane' cannot be estimated apart from the group levels"
    )
    expect_identical(
        S4Vectors::metadata(r1n)$batchDropped,
        S4Vectors::metadata(r1)$batchDropped
    )
    ## a covariate that the group and another covariate span: both are named
    se$x <- rnorm(ncol(se))
    se$z <- se$x + as.numeric(se$group == levels(factor(se$group))[2])
    expect_warning(
        r4 <- compareCurves(se, batch = c("x", "z"), method = "test"),
        "batch 'z' cannot be estimated apart from the group levels and batch 'x' and was dropped"
    )
    expect_identical(
        S4Vectors::metadata(r4)$batchDropped$confounded,
        "the group levels and batch 'x'"
    )
    ## the unit of a covariate plays no part in what is named
    se$tiny <- 1e-9 * as.numeric(se$group == levels(factor(se$group))[2])
    expect_warning(
        compareCurves(se, batch = "tiny", method = "test"),
        "batch 'tiny' cannot be estimated apart from the group levels and was dropped"
    )
    ## a factor that a covariate spans is dropped whole and does not split
    ## the replicate sets of the RUV step either
    se$half <- ave(seq_len(ncol(se)), se$time, se$group, FUN = seq_along) - 1
    se$lane <- factor(se$half)
    r5 <- compareCurves(se, batch = "half", method = "test", ruv = 1)
    expect_warning(
        r6 <- compareCurves(
            se,
            batch = c("half", "lane"),
            method = "test",
            ruv = 1
        ),
        "batch 'lane' cannot be estimated apart from batch 'half' and was dropped"
    )
    expect_identical(ncol(S4Vectors::metadata(r5)$ruv$W), 1L)
    expect_identical(r6$pDiff, r5$pDiff)
    ## one batch per sampling time: the columns that the curves span go
    se$harvest <- paste0("h", se$time)
    expect_message(
        r2 <- compareCurves(se, batch = "harvest", method = "test"),
        "batch 'harvest': 2 of its 11 columns cannot be estimated apart from the curves and were dropped"
    )
    bd <- S4Vectors::metadata(r2)$batchDropped
    expect_identical(bd$confounded, "the curves")
    expect_identical(ncol(S4Vectors::metadata(r2)$design), 6L + 9L)
    ## a batch crossed with group and time: nothing is dropped, nothing said
    se$prep <- rep_len(c("p1", "p2", "p2", "p1"), ncol(se))
    expect_no_message(r3 <- compareCurves(se, batch = "prep", method = "test"))
    expect_null(S4Vectors::metadata(r3)$batchDropped)
    expect_true("batchp2" %in% colnames(S4Vectors::metadata(r3)$design))
})

test_that("the design report: variance inflation by batch, residual degrees of freedom", {
    set.seed(18)
    se <- simulateCurves(100, nRep = 2)
    md <- \(r) S4Vectors::metadata(r)
    ## no batch: no inflation; 12 times over two days are 6 times of day,
    ## four samples each per group
    m0 <- md(compareCurves(se, method = "test"))
    expect_null(m0$batchInflation)
    expect_identical(
        m0$dfResidual,
        c(model = 48L - 6L, A = 24L - 6L, B = 24L - 6L)
    )
    ## a balanced batch costs nothing, and the replicates are counted
    ## against the time alone (#155)
    se$prep <- rep_len(c("p1", "p2", "p2", "p1"), ncol(se))
    m1 <- md(compareCurves(se, batch = "prep", method = "test"))
    expect_equal(m1$batchInflation, c(level = 1, curve = 1), tolerance = 1e-10)
    expect_identical(m1$dfResidual, c(model = 41L, A = 18L, B = 18L))
    ## a batch that is nearly the group: estimable, at a price in the level
    se$part <- ifelse(se$group == "B", "b2", "b1")
    se$part[c(1, 2, ncol(se))] <- c("b2", "b2", "b1")
    expect_message(
        m2 <- md(compareCurves(se, batch = "part", method = "test")),
        "with the batch term the variance of the difference in level between the groups is 4.9 times that without it"
    )
    expect_null(m2$batchDropped)
    ## the same from the design, coefficient by coefficient
    X <- m2$design
    V1 <- solve(crossprod(X))
    V0 <- solve(crossprod(X[, colnames(X) != "batchb2"]))
    d <- rbind(0, -diag(2), diag(2))
    gv <- \(V) det(t(d) %*% V[1:5 + 1, 1:5 + 1] %*% d)
    expect_equal(
        m2$batchInflation[["level"]],
        V1[2, 2] / V0[2, 2],
        tolerance = 1e-10
    )
    expect_equal(
        m2$batchInflation[["curve"]],
        sqrt(gv(V1) / gv(V0)),
        tolerance = 1e-10
    )
    expect_gt(m2$batchInflation[["level"]], 4)
    expect_lt(m2$batchInflation[["curve"]], 1.2)
    ## the unit of a covariate plays no part
    se$x <- rnorm(ncol(se)) + (se$group == "B")
    se$xs <- 1e-6 * se$x
    expect_equal(
        md(compareCurves(se, batch = "xs", method = "test"))$batchInflation,
        md(compareCurves(se, batch = "x", method = "test"))$batchInflation,
        tolerance = 1e-8
    )
    ## a covariate with its own value per sample costs the model one degree
    ## of freedom and the replicates none (#155), and a trend tells apart
    ## the samples that are a period apart
    expect_no_message(
        m4 <- md(compareCurves(se, batch = "x", method = "test")),
        message = "no replicates"
    )
    expect_identical(m4$dfResidual, c(model = 41L, A = 18L, B = 18L))
    m5 <- md(compareCurves(se, method = "test", trend = TRUE))
    expect_identical(m5$dfResidual, c(model = 40L, A = 12L, B = 12L))
    ## a covariate and a trend: the trend still counts, the covariate not
    m7 <- md(compareCurves(se, batch = "x", method = "test", trend = TRUE))
    expect_identical(m7$dfResidual, c(model = 39L, A = 12L, B = 12L))
    ## the unit of the time plays no part either (a trend in milliseconds)
    ms <- se
    ms$time <- se$time * 3.6e6
    expect_equal(
        md(compareCurves(
            ms,
            batch = "part",
            method = "test",
            trend = TRUE,
            basis = timeBasis(period = 24 * 3.6e6)
        ))$batchInflation,
        md(compareCurves(
            se,
            batch = "part",
            method = "test",
            trend = TRUE
        ))$batchInflation,
        tolerance = 1e-6
    )
    ## one sample per time of day: no replicates, and with two harmonics few
    ## degrees of freedom
    s1 <- se[, se$time < 24 & !duplicated(paste(se$time, se$group))]
    expect_message(
        m3 <- md(compareCurves(s1, method = "test")),
        "no replicates in groups 'A', 'B' \\(one sample per time\\)"
    )
    expect_identical(m3$dfResidual, c(model = 6L, A = 0L, B = 0L))
    ## with a covariate as well: still no replicates, and the trend named
    s1$x <- seq_len(ncol(s1))
    expect_message(
        m6 <- md(compareCurves(s1, batch = "x", method = "test")),
        "no replicates in groups 'A', 'B' \\(one sample per time\\)"
    )
    expect_identical(m6$dfResidual, c(model = 5L, A = 0L, B = 0L))
    expect_warning(
        expect_message(
            compareCurves(s1, method = "test", trend = TRUE),
            "\\(one sample per time and value of the trend\\)"
        ),
        "only 4 residual degrees of freedom"
    )
    expect_warning(
        suppressMessages(compareCurves(
            s1,
            method = "test",
            basis = timeBasis(K = 2)
        )),
        "only 2 residual degrees of freedom"
    )
})

test_that("numeric batch covariates are fitted centred, next to factors", {
    set.seed(19)
    se <- simulateCurves(300, nRep = 3)
    ## a genetic score confounded with time: shifts expression of every
    ## feature by its own loading
    gs <- ifelse(se$time %% 24 < 12, 1, -1) + stats::rnorm(ncol(se), sd = 0.3)
    y <- SummarizedExperiment::assay(se)
    lo <- stats::rnorm(nrow(se), sd = 0.8)
    SummarizedExperiment::assay(se) <- matrix(
        stats::rpois(length(y), y * exp(outer(lo, gs))),
        nrow(y),
        dimnames = dimnames(y)
    )
    se$gs <- gs
    se$f <- factor(rep_len(c("a", "b"), ncol(se)))
    truth <- SummarizedExperiment::rowData(se)$truth
    r0 <- compareCurves(se)
    r1 <- compareCurves(se, batch = "gs")
    r2 <- compareCurves(se, batch = c("gs", "f"))
    cn <- colnames(S4Vectors::metadata(r2)$coef)
    expect_true(all(c("batchgs", "batchf_b") %in% cn))
    expect_gt(mean(r1$category == truth), mean(r0$category == truth) + 0.1)
    ## one factor given alone keeps its old column names
    r3 <- compareCurves(se, batch = "f")
    expect_true("batchb" %in% colnames(S4Vectors::metadata(r3)$coef))
    expect_error(compareCurves(se, batch = "nope"), "must exist")
})

test_that("K = 'auto' keeps one harmonic for cosines and adds one for square waves", {
    set.seed(18)
    se <- simulateCurves(400)
    res <- compareCurves(
        se,
        basis = timeBasis("fourier", K = "auto"),
        ruv = FALSE
    )
    expect_identical(S4Vectors::metadata(res)$harmonics$K, 1L)
    y <- SummarizedExperiment::assay(se)
    ## 16:8 on/off waveforms with random phases (a symmetric square wave has
    ## no even harmonics at six times of day)
    ph <- sample(seq(0, 20, 4), 200, TRUE)
    on <- outer(ph, se$time, \(p, t) as.numeric((t - p) %% 24 < 16))
    y[1:200, ] <- rnbinom(200 * ncol(y), mu = 2^(6 + 2 * on), size = 20)
    SummarizedExperiment::assay(se) <- y
    res <- compareCurves(
        se,
        basis = timeBasis("fourier", K = "auto"),
        ruv = FALSE
    )
    expect_gte(S4Vectors::metadata(res)$harmonics$K, 2L)
})

test_that("comparePeriods recovers group periods and holds its size", {
    set.seed(19)
    n <- 600
    tt <- rep(rep(seq(0, 46, by = 2), each = 2), 2)
    g <- factor(rep(c("A", "B"), each = 48))
    sim <- function(PB, K = 1L) {
        ## random phases: rhythms in phase in all features would move the
        ## library size, which normalisation removes
        P <- matrix(ifelse(g == "B", PB, 24), n, length(g), byrow = TRUE)
        ph <- runif(n, 0, 2 * pi)
        mu <- 6 +
            runif(n, 0.8, 1.5) * cos(2 * pi * outer(rep(1, n), tt) / P + ph)
        y <- matrix(rnbinom(length(mu), mu = 2^mu, size = 50), n)
        ## two cycles: warned (periods need about three)
        expect_warning(
            r <- comparePeriods(
                SummarizedExperiment::SummarizedExperiment(
                    list(counts = y),
                    colData = S4Vectors::DataFrame(time = tt, group = g)
                ),
                K = K
            ),
            "cycles"
        )
        r
    }
    r <- sim(27)
    expect_equal(
        unname(S4Vectors::metadata(r)$groupPeriod),
        c(24, 27),
        tolerance = 0.02
    )
    expect_gt(mean(r$qPeriod < 0.05, na.rm = TRUE), 0.5)
    r0 <- sim(24)
    expect_lt(mean(r0$pPeriod < 0.05, na.rm = TRUE), 0.1)
    ## the F-test holds its size with two harmonics too
    r2 <- sim(24, K = 2L)
    expect_lt(mean(r2$pPeriod < 0.05, na.rm = TRUE), 0.1)
})

test_that("native RUV finds an injected sample factor and none in clean data", {
    set.seed(20)
    se <- simulateCurves(1500, nRep = 3)
    res <- compareCurves(se, ruv = "auto")
    expect_identical(S4Vectors::metadata(res)$ruv$k, 0L)
    y <- SummarizedExperiment::assay(se)
    w <- rnorm(ncol(y)) * (seq_len(ncol(y)) %in% sample(ncol(y), 8))
    y[] <- rnbinom(
        length(y),
        mu = y * exp(outer(rnorm(nrow(y), 0, 0.5), w)),
        size = 50
    )
    SummarizedExperiment::assay(se) <- y
    ## off by default (the factor's libraries then stand out as outliers,
    ## by their median and by their tail)
    expect_warning(
        expect_warning(r0 <- compareCurves(se), "stand out from the others"),
        "in a minority of features"
    )
    expect_identical(S4Vectors::metadata(r0)$ruv$k, 0L)
    res <- compareCurves(se, ruv = "auto")
    expect_gte(S4Vectors::metadata(res)$ruv$k, 1L)
    expect_gt(abs(cor(S4Vectors::metadata(res)$ruv$W[, 1], w)), 0.8)
})

test_that("RUV removes a harvest factor that shifts the cell means", {
    ## no DiffR at all; a factor shared by the libraries of a time x group
    ## cell (harvest) plus a per-library part. Scores kept within cells left
    ## the cell-mean part in the curves and called many false DiffR
    set.seed(3)
    se <- simulateCurves(
        2000,
        times = seq(0, 20, 4),
        nRep = 3,
        prop = c(
            arrhythmic = 0.6,
            unchanged = 0.4,
            change = 0,
            gain = 0,
            loss = 0
        )
    )
    y <- SummarizedExperiment::assay(se)
    cell <- factor(paste(se$time, se$group))
    u <- rnorm(nlevels(cell), 0, 0.6)[cell] + rnorm(ncol(y), 0, 0.6)
    y[] <- rnbinom(
        length(y),
        mu = y * 2^outer(rnorm(nrow(y), 0, 0.5), u),
        size = 50
    )
    SummarizedExperiment::assay(se) <- y
    ## a harvest factor shifts whole cells, so it lines up with the design
    expect_warning(
        res <- compareCurves(
            se,
            basis = timeBasis("fourier", K = 2),
            ruv = "auto"
        ),
        "lines up with the design"
    )
    expect_gte(S4Vectors::metadata(res)$ruv$k, 1L)
    expect_lt(sum(res$category %in% c("change", "gain", "loss")), 20)
})

test_that("RUV warns about a factor that lines up with the design", {
    set.seed(4)
    se <- simulateCurves(1500, nRep = 3)
    y <- SummarizedExperiment::assay(se)
    u <- (se$group == "B") + rnorm(ncol(y), 0, 0.5)
    y[] <- rnbinom(
        length(y),
        mu = y * 2^outer(rnorm(nrow(y), 0, 0.5), u),
        size = 50
    )
    SummarizedExperiment::assay(se) <- y
    expect_warning(
        res <- compareCurves(se, ruv = 1),
        "lines up with the design"
    )
    expect_lt(S4Vectors::metadata(res)$ruv$overlap$p[1], 0.01)
})

test_that("RUV auto is mash-only and flags discrete sample groups", {
    set.seed(20)
    se <- simulateCurves(1500, nRep = 3)
    y <- SummarizedExperiment::assay(se)
    w <- rep(c(-1, 1), length.out = ncol(y))
    y[] <- rnbinom(
        length(y),
        mu = y * exp(outer(rnorm(nrow(y), 0, 0.5), w)),
        size = 50
    )
    SummarizedExperiment::assay(se) <- y
    expect_warning(res <- compareCurves(se, ruv = "auto"), "discrete groups")
    expect_gt(max(S4Vectors::metadata(res)$ruv$clusters), 1L)
    r <- compareCurves(se, method = "test", ruv = "auto")
    expect_identical(S4Vectors::metadata(r)$ruv$k, 0L)
})

test_that("gain and loss need support for a flat curve in the other group", {
    call <- jera:::.classify(
        rep(TRUE, 3),
        rep(TRUE, 3),
        rep(FALSE, 3),
        rep(TRUE, 3),
        c(TRUE, FALSE, FALSE),
        rep(FALSE, 3)
    )
    expect_identical(call, c("gain", "change", "change"))
})

test_that("the simultaneous band of the change curve matches the Wald test", {
    set.seed(4)
    b <- timeBasis("fourier", K = 1, period = 24)
    d <- matrix(c(0.5, 0.2, 0.05, 0), 2)
    Vd <- array(0, c(2, 2, 2))
    Vd[1, , ] <- Vd[2, , ] <- diag(0.04, 2)
    tg <- seq(0, 24, length.out = 97)[-97]
    bd <- jera:::.changeBand(b, d, Vd, tg, 0.95)
    ## band excludes zero somewhere iff the Wald statistic exceeds its quantile
    wald <- rowSums(d^2) / 0.04
    expect_identical(
        apply(bd$lower > 0 | bd$upper < 0, 1, any),
        wald > qchisq(0.95, 2) * 1.0005 | FALSE
    )
})

test_that("a degraded library is flagged by its residual profile", {
    set.seed(5)
    se <- simulateCurves(1500, nRep = 3)
    y <- SummarizedExperiment::assay(se)
    y[, 7] <- rnbinom(
        nrow(y),
        mu = y[, 7] * exp(rnorm(nrow(y), 0, 0.8)),
        size = 50
    )
    SummarizedExperiment::assay(se) <- y
    res <- suppressWarnings(compareCurves(se, method = "test"))
    o <- S4Vectors::metadata(res)$outliers
    expect_identical(which(o$flagged), 7L)
})

## .oddLibrary(): the repro of #131, in helper-oddLibrary.R

test_that("a library odd in a minority of features is flagged by its tail", {
    b <- timeBasis("fourier", K = 2, period = 24)
    fitOdd <- \(frac) {
        w <- character()
        res <- withCallingHandlers(
            compareCurves(
                .oddLibrary(frac),
                basis = b,
                individual = "individual",
                method = "test"
            ),
            warning = \(c) {
                w <<- c(w, conditionMessage(c))
                invokeRestart("muffleWarning")
            }
        )
        list(o = S4Vectors::metadata(res)$outliers, w = w)
    }
    f0 <- fitOdd(0)
    expect_false(any(f0$o$flagged))
    expect_false(any(grepl("stand out", f0$w)))
    f5 <- fitOdd(0.05)
    o <- f5$o
    expect_identical(
        names(o),
        c(
            "library",
            "leverage",
            "distance",
            "z",
            "p",
            "tail",
            "zTail",
            "pTail",
            "flagged",
            "individual",
            "judged"
        )
    )
    ## the median score misses it (#131); the tail score flags it. Around
    ## the own curves (#199) the odd library pulls the curve of its
    ## individual, and one or two more of its libraries are flagged
    expect_true(o$flagged[5])
    expect_identical(unique(o$individual[o$flagged]), o$individual[5])
    expect_gt(o$p[5], 0.05 / nrow(o))
    expect_lt(o$pTail[5], 0.05 / nrow(o))
    expect_gt(o$tail[5], 0.04)
    expect_match(
        f5$w,
        "^libraries (.*, )?s5 \\(0\\.0[0-9]+\\).* stand out in a minority",
        all = FALSE
    )
    expect_false(any(grepl("stand out from the others", f5$w)))
})

test_that("the tail score flags in at most 1 of 20 data sets without one", {
    ## direct calls on log counts per million fitted by cell means
    flags <- vapply(
        1:20,
        \(seed) {
            se <- .oddLibrary(0, seed)
            y <- SummarizedExperiment::assay(se)
            L <- log2(t(t(y + 0.5) / (colSums(y) + 1) * 1e6))
            X <- stats::model.matrix(~ 0 + interaction(se$group, se$time))
            fit <- list(logNorm = L, coef = t(qr.coef(qr(X), t(L))))
            o <- suppressWarnings(jera:::.outlierLibraries(fit, X))
            any(o$flagged)
        },
        logical(1)
    )
    expect_lte(sum(flags), 1)
})

test_that("mash results are those of the inline coordinate code", {
    ## reference values from before .curveCoords, .tInflate and
    ## .shiftMatrix were extracted from .mashJoint, updated when the
    ## single-coefficient classes were dropped and the grid made invariant,
    ## and when same/differ moved to the mixture on the change alone.
    ## The values are those with edgeR 5.0.0. The tolerance leaves room for
    ## the engine: edgeR 5.1.3 (Bioconductor devel, 2026-12-07) gives
    ## coefficients that differ by 1e-5 and these values by up to 2e-5
    ## (relative); a change of the mash code moves them by far more
    set.seed(1)
    res <- suppressMessages(compareCurves(
        simulateCurves(150),
        groupVariance = FALSE
    ))
    m <- S4Vectors::metadata(res)$mash
    expect_equal(
        as.vector(m$pi),
        c(
            0.5006656733,
            0.2193343267,
            0.0684406766,
            0.0766566135,
            0.1349027100
        ),
        tolerance = 1e-4
    )
    expect_equal(
        sum(res$l2Shrunk, na.rm = TRUE),
        34.3239512844,
        tolerance = 1e-4
    )
    expect_equal(sum(m$lfsr, na.rm = TRUE), 10179.0947824954, tolerance = 1e-4)
    expect_equal(
        sum(abs(m$posteriorDiff), na.rm = TRUE),
        62.0997301935,
        tolerance = 1e-4
    )
})

test_that("mash decides same or different on the change, not on the group blocks", {
    ## one curve per feature in both groups; A noisier than the pooled
    ## variance says and B quieter. The joint mixture read the excess as a
    ## rescaled curve (hundreds of false calls); the contrast mixture does not
    set.seed(1)
    J <- 2000
    tt <- rep(seq(0, 22, by = 2), each = 2)
    t2 <- c(tt, tt)
    g <- factor(rep(c("A", "B"), each = length(tt)))
    amp <- rbinom(J, 1, 0.4) * runif(J, 0.2, 1)
    m <- 6 + amp * cos(2 * pi * (outer(rep(1, J), t2) - runif(J, 0, 24)) / 24)
    s <- 0.3 * ifelse(g == "A", sqrt(1.7), sqrt(0.55))
    y <- m + matrix(rnorm(length(m)), J) * rep(s, each = J)
    se <- SummarizedExperiment::SummarizedExperiment(
        list(logcpm = y),
        colData = S4Vectors::DataFrame(time = t2, group = g)
    )
    r <- suppressWarnings(compareCurves(
        se,
        engine = "limma",
        groupVariance = FALSE,
        basis = timeBasis("fourier", K = 2, period = 24)
    ))
    expect_lte(sum(r$category %in% c("change", "gain", "loss")), 3)
    expect_gt(sum(r$category == "unchanged"), 500)
})

test_that("mash calls a change confined to one harmonic", {
    set.seed(7)
    tt <- rep(seq(0, 20, by = 4), each = 3)
    g <- factor(rep(c("A", "B"), each = length(tt)), c("A", "B"))
    t2 <- c(tt, tt)
    J <- 2000
    m <- 6 + cos(2 * pi * (outer(rep(1, J), t2) - runif(J, 0, 24)) / 24)
    ## 30%: B adds a second harmonic, the first unchanged
    ch <- seq_len(J) <= 0.3 * J
    a2 <- ifelse(ch, runif(J, 0.3, 0.6), 0)
    m <- m +
        outer(a2, as.numeric(g == "B")) *
            cos(4 * pi * (outer(rep(1, J), t2) - runif(J, 0, 12)) / 24)
    y <- m + matrix(rnorm(length(m), sd = 0.3), J)
    se <- SummarizedExperiment::SummarizedExperiment(
        list(logcpm = y),
        colData = S4Vectors::DataFrame(time = t2, group = g)
    )
    r <- suppressWarnings(compareCurves(
        se,
        engine = "limma",
        basis = timeBasis("fourier", K = 2, period = 24)
    ))
    d <- r$category %in% c("change", "gain", "loss")
    ## without the one-harmonic classes: 251 of 600 (1 false)
    expect_gte(sum(d & ch), 265)
    expect_lte(sum(d & !ch), 3)
})

test_that("mash finds amplitude changes when most features are arrhythmic", {
    set.seed(11)
    tt <- rep(seq(0, 20, by = 4), each = 2)
    g <- factor(rep(c("A", "B"), each = length(tt)), c("A", "B"))
    t2 <- c(tt, tt)
    J <- 3000
    ## 10% rhythmic, half of these 80% larger in B
    rh <- seq_len(J) <= 300
    ch <- seq_len(J) <= 150
    a <- outer(ifelse(rh, 0.8, 0), rep(1, length(t2))) *
        (1 + outer(0.8 * ch, as.numeric(g == "B")))
    m <- 6 + a * cos(2 * pi * (outer(rep(1, J), t2) - runif(J, 0, 24)) / 24)
    y <- m + matrix(rnorm(length(m), sd = 0.4), J)
    se <- SummarizedExperiment::SummarizedExperiment(
        list(logcpm = y),
        colData = S4Vectors::DataFrame(time = t2, group = g)
    )
    r <- suppressWarnings(compareCurves(
        se,
        engine = "limma",
        basis = timeBasis("fourier", K = 1, period = 24)
    ))
    d <- r$category %in% c("change", "gain", "loss")
    ## deciding among all features, without the shared-curve frame and the
    ## rhythm strata: 10 of 150
    expect_gte(sum(d & ch), 50)
    expect_lte(sum(d & !ch), 3)
})

test_that("the plot of plotCurves() takes a title, axis labels and limits from ggplot2", {
    set.seed(1)
    res <- compareCurves(simulateCurves(50), method = "test")
    p <- plotCurves(res, 1)
    expect_identical(.built(p)$title, paste0("f1: ", res$category[1]))
    expect_identical(p$labels$x, "time")
    q <- p +
        ggplot2::labs(title = "my title", x = "ZT") +
        ggplot2::coord_cartesian(xlim = c(0, 20), expand = FALSE)
    b <- .built(q)
    expect_identical(b$title, "my title")
    expect_identical(q$labels$x, "ZT")
    expect_equal(b$x, c(0, 20))
    ## the arguments of graphics::plot() are no longer taken
    expect_error(plotCurves(res, 1, main = "my title"), "unused argument")
})

test_that("plotCurves draws pointwise bands with t quantiles on the df of the fit", {
    set.seed(1)
    res <- compareCurves(simulateCurves(50), method = "test")
    ## the limits of the bands of both groups, and of the y-axis: without
    ## data it spans the bands
    S4Vectors::metadata(res)$logNorm[] <- NA
    usr <- function(df, level = 0.95) {
        S4Vectors::metadata(res)["df"] <- list(df)
        b <- .built(plotCurves(res, 1, level = level, lfsrLevel = NA))
        expect_identical(nrow(b$points), 0L)
        expect_true(b$y[1] <= min(b$bands$ymin) && b$y[2] >= max(b$bands$ymax))
        c(b$bands$ymin, b$bands$ymax)
    }
    ## 4 df: the band of normal quantiles (infinite df) at the level with
    ## the same critical value
    inf <- rep(Inf, 50)
    expect_equal(usr(rep(4, 50)), usr(inf, 2 * pnorm(qt(0.975, 4)) - 1))
    expect_gt(diff(range(usr(rep(4, 50)))), diff(range(usr(inf))))
})

test_that("plotCurves draws whole cycles for a periodic basis", {
    set.seed(1)
    se <- simulateCurves(50, times = seq(0, 20, by = 4))
    b <- timeBasis("fourier", K = 1, period = 24)
    res <- compareCurves(se, basis = b, method = "test")
    ## the limits of the axes as they are drawn, without the margin that
    ## ggplot2 adds; level = NA: no band is drawn
    usr <- function(res, ...) {
        p <- plotCurves(res, 1, level = NA, lfsrLevel = NA) +
            ggplot2::coord_cartesian(expand = FALSE, ...)
        b <- .built(p)
        expect_identical(nrow(b$bands), 0L)
        c(b$x, b$y)
    }
    ## samples at 0 to 20 h: the curves and the axis reach 24 h
    expect_equal(usr(res)[1:2], c(0, 24))
    expect_equal(range(.built(plotCurves(res, 1))$curves$x), c(0, 24))
    ## xlim from the user decides
    expect_equal(usr(res, xlim = c(0, 20))[1:2], c(0, 20))
    ## and so do the curves: a curve of height 1 with its peak at 22 h,
    ## where there are no samples (0.87 at 20 h), sets the y-axis
    md <- S4Vectors::metadata(res)
    B22 <- .evalBasis(b, 22)
    md$logNorm[] <- NA
    md$coef[1, ] <- 0
    md$coef[1, 2 + seq_len(ncol(B22))] <- B22
    S4Vectors::metadata(res) <- md
    expect_gt(usr(res)[4], 0.99)
    ## days sampled in part are drawn whole
    S4Vectors::metadata(res)$time <- md$time + 28
    expect_equal(usr(res)[1:2], c(24, 48))
    ## a basis that is not periodic is drawn between the samples
    rs <- compareCurves(
        se,
        basis = timeBasis("bspline", df = 4),
        method = "test"
    )
    expect_equal(usr(rs)[1:2], c(0, 20))
})

test_that("trend = TRUE estimates a drift apart from the curves", {
    set.seed(9)
    tt <- rep(seq(36, 72, by = 4), each = 3)
    g <- factor(rep(c("A", "B"), each = length(tt)), c("A", "B"))
    t2 <- c(tt, tt)
    J <- 300
    amp <- c(rep(1, J / 2), rep(0, J / 2))
    ## A: rhythmic in every feature; B: no rhythm, but a strong drift
    ## gene-specific drifts in B (a drift shared by all genes would be
    ## absorbed by the library-size normalisation)
    slope <- stats::rnorm(J, 0, 0.04)
    mu <- exp(
        5 +
            outer(amp, cos(2 * pi * t2 / 24) * (g == "A")) +
            outer(slope, (t2 - 54) * (g == "B"))
    )
    y <- matrix(rnbinom(length(mu), mu = mu, size = 20), J)
    se <- SummarizedExperiment::SummarizedExperiment(
        list(counts = y),
        colData = S4Vectors::DataFrame(time = t2, group = g)
    )
    b <- timeBasis("fourier", K = 1, period = 24)
    r0 <- compareCurves(se, basis = b, method = "test", ruv = FALSE)
    r1 <- compareCurves(
        se,
        basis = b,
        method = "test",
        ruv = FALSE,
        trend = TRUE
    )
    ## the drifts go to the nuisance columns (log2 slopes), not into the
    ## curves: B's apparent rhythms shrink, and A's rhythms are lost in B
    cf <- S4Vectors::metadata(r1)$coef
    expect_gt(cor(cf[, "trendB"], slope / log(2)), 0.95)
    expect_lt(median(r1$ampB), median(r0$ampB))
    expect_gt(mean(r1$category[seq_len(J / 2)] == "loss"), 0.8)
    expect_silent(b <- .built(plotCurves(r1, 1)))
    expect_identical(
        nrow(b$points),
        sum(is.finite(S4Vectors::metadata(r1)$logNorm[1, ]))
    )
})

test_that("max-t band: exact for one harmonic, valid and narrower otherwise", {
    set.seed(41)
    crit <- function(b, V, type) {
        tg <- .grid(b, 96)
        K <- ncol(V)
        gr <- .centredGram(b)
        Bc <- sweep(.evalBasis(b, tg), 2, gr$m)
        bd <- .changeBand(
            b,
            matrix(0, 1, K),
            array(V, c(1, K, K)),
            tg,
            0.95,
            type = type
        )
        bd$upper[1, ] / sqrt(rowSums((Bc %*% V) * Bc))
    }
    ## one harmonic: the standardised curve is a great circle, both exact
    b1 <- timeBasis(K = 1)
    V1 <- crossprod(matrix(rnorm(4), 2)) + diag(2)
    expect_equal(crit(b1, V1, "maxt"), crit(b1, V1, "scheffe"))
    for (b in list(timeBasis(K = 2), timeBasis("pbspline", df = 5))) {
        tg <- .grid(b, 96)
        Bc <- sweep(.evalBasis(b, tg), 2, .centredGram(b)$m)
        K <- ncol(Bc)
        V <- crossprod(matrix(rnorm(K * K), K)) + 0.3 * diag(K)
        cm <- crit(b, V, "maxt")[1]
        expect_lt(cm, crit(b, V, "scheffe")[1])
        ## simultaneous coverage of the maximum over the grid
        X <- matrix(rnorm(2e4 * K), ncol = K) %*% chol(V)
        se <- sqrt(rowSums((Bc %*% V) * Bc))
        mx <- apply(abs(X %*% t(Bc)) / rep(se, each = nrow(X)), 1, max)
        expect_gt(mean(mx <= cm), 0.94)
    }
})

test_that("band critical values: Gaussian at df = Inf, t otherwise", {
    b <- timeBasis(K = 2)
    tg <- .grid(b, 96)
    V1 <- diag(c(1, 2, 0.5, 1.5)) + 0.3
    d <- matrix(c(1, 0.5, -0.3, 0.2), 3, 4, byrow = TRUE)
    V <- aperm(array(V1, c(4, 4, 3)), c(3, 1, 2))
    Bc <- .evalBasis(b, tg)
    se <- sqrt(rowSums((Bc %*% V1) * Bc))
    ## the critical values before the argument df (8fd70ca)
    ref <- c(scheffe = 3.080215745168049, maxt = 2.9117652931171603)
    for (type in names(ref)) {
        z <- .changeBand(b, d, V, tg, 0.95, type = type)
        expect_equal(
            ((z$upper - z$fit)[1, ] / se)[1],
            ref[[type]],
            tolerance = 1e-13
        )
        expect_identical(
            .changeBand(b, d, V, tg, 0.95, type = type, df = rep(Inf, 3)),
            z
        )
        ## one df per feature: fewer df, wider band; Inf stays as it was
        w <- .changeBand(b, d, V, tg, 0.95, type = type, df = c(5, 10, Inf))
        expect_identical(w$fit, z$fit)
        expect_identical(w$upper[3, ], z$upper[3, ])
        cr <- (w$upper - w$fit)[, 1] / se[1]
        expect_gt(cr[1], cr[2])
        expect_gt(cr[2], 1.15 * cr[3])
        if (type == "scheffe") {
            expect_equal(cr[1:2], sqrt(4 * qf(0.95, 4, c(5, 10))))
        }
    }
    ## one harmonic: the Scheffe value is exact, max-t the same, and the band
    ## excludes zero somewhere only if the Wald F-test rejects
    set.seed(43)
    b1 <- timeBasis(K = 1)
    d1 <- matrix(rnorm(80, 0, 1.5), 40)
    W1 <- aperm(
        array(crossprod(matrix(rnorm(4), 2)) + diag(2), c(2, 2, 40)),
        c(3, 1, 2)
    )
    s1 <- .changeBand(b1, d1, W1, tg, 0.95, df = 6)
    expect_equal(.changeBand(b1, d1, W1, tg, 0.95, type = "maxt", df = 6), s1)
    p <- .waldTest(d1, W1, 6, diag(2))
    expect_identical(rowSums(s1$lower > 0 | s1$upper < 0) > 0, p < 0.05)
    ## both outcomes occur, some of which a chi-square band got wrong
    W <- 2 * qf(p, 2, 6, lower.tail = FALSE)
    expect_true(any(p < 0.05) && any(p > 0.05 & W > qchisq(0.95, 2)))
})

test_that("the max-t band covers a t-process, Gaussian critical values do not", {
    set.seed(8)
    n <- 2000
    nu <- 8
    for (b in list(
        timeBasis(K = 2),
        timeBasis(K = 3),
        timeBasis("bspline", df = 5, range = c(0, 48))
    )) {
        tg <- .grid(b, 96)
        K <- ncol(.evalBasis(b, tg))
        S <- crossprod(matrix(rnorm(K * K), K)) / K
        ## estimates N(0, S), and S known up to a factor chi-square / nu
        d <- matrix(rnorm(n * K), n) %*% chol(S)
        Vd <- outer(rchisq(n, nu) / nu, S)
        cover <- function(df, type = "maxt") {
            bd <- .changeBand(b, d, Vd, tg, 0.95, type = type, df = df)
            mean(rowSums(bd$lower > 0 | bd$upper < 0) == 0)
        }
        ## one-sided: the bound is conservative at few df (Liebl and Reimherr
        ## 2023, about 0.97 at 8 df); 3 Monte Carlo standard errors
        mc <- 3 * sqrt(0.05 * 0.95 / n)
        expect_gt(cover(nu), 0.95 - mc)
        expect_lte(cover(nu), cover(nu, "scheffe"))
        expect_lt(cover(Inf), 0.95 - mc)
    }
})

## The band behind hoursDiff over all features at `level`, rebuilt from
## the result as plotCurves() does, and whether it holds the true change
## curve of simulateCurves() (centred: the levels are equal).
resultBand <- function(
    res,
    level,
    df = S4Vectors::metadata(res)$df,
    inflate = 1
) {
    md <- S4Vectors::metadata(res)
    dc <- .diffCoords(md, md$basis, md$gcols$basis[[1]], md$gcols$basis[[2]])
    .changeBand(
        md$basis,
        dc$d,
        dc$Vd * inflate,
        .grid(md$basis, 96L),
        level,
        type = md$band,
        df = df
    )
}
covers <- function(bd, se) {
    rd <- SummarizedExperiment::rowData(se)
    w <- 2 * pi * outer(rep(1, nrow(se)), seq(0, 24, length.out = 97)[-97]) / 24
    tr <- rd$ampB *
        cos(w - 2 * pi * rd$phaseB / 24) -
        rd$ampA * cos(w - 2 * pi * rd$phaseA / 24)
    mean(rowSums(tr < bd$lower | tr > bd$upper) == 0, na.rm = TRUE)
}

test_that("bands of the change curve cover it with few replicates and few df", {
    ## 4 times x 2 replicates, and a dispersion per feature (scaled inverse
    ## chi-square, 3 df): as it comes, simulateCurves() has one dispersion
    ## for all features, which edgeR learns (several hundred prior df)
    set.seed(46)
    n <- 1500
    se <- simulateCurves(n, times = seq(0, 18, 6))
    rd <- SummarizedExperiment::rowData(se)
    amp <- cbind(rd$ampA, rd$ampB)[, as.integer(se$group)]
    ph <- cbind(rd$phaseA, rd$phaseB)[, as.integer(se$group)]
    eta <- runif(n, 5, 10) +
        amp * cos(2 * pi * (rep(se$time, each = n) - ph) / 24)
    SummarizedExperiment::assay(se)[] <- rnbinom(
        length(eta),
        mu = 2^eta,
        size = rchisq(n, 3) / 3 / 0.05
    )
    res <- compareCurves(se, method = "test")
    md <- S4Vectors::metadata(res)
    expect_lt(median(md$df, na.rm = TRUE), 20)
    ## hoursDiff is of the band with the df of the Wald tests
    flag <- function(bd) {
        rowSums(bd$lower > md$ampCutoff | bd$upper < -md$ampCutoff) * 0.25
    }
    dr <- res$category %in% c("change", "gain", "loss")
    lv <- 1 - 0.05 * md$bandSelect
    expect_equal(
        res$hoursDiff[dr],
        flag(resultBand(res, lv))[dr],
        ignore_attr = TRUE
    )
    expect_lt(
        sum(res$hoursDiff[dr]),
        0.9 * sum(flag(resultBand(res, lv, Inf))[dr])
    )
    ## coverage at 95% over all features (Monte Carlo standard error 0.006):
    ## 0.94 with t critical values, as the Wald test here has 6% of null
    ## p-values below 0.05, and 0.91 with Gaussian ones (6 seeds)
    expect_gt(covers(resultBand(res, 0.95), se), 0.93)
    expect_lt(covers(resultBand(res, 0.95, Inf), se), 0.92)
})

test_that("with random curves the band takes t critical values on the fitted covariance", {
    set.seed(45)
    se <- simulateCurves(300, nRep = 3, individualSD = 0.2)
    res <- compareCurves(
        se,
        individual = "individual",
        method = "test",
        ruv = FALSE
    )
    md <- S4Vectors::metadata(res)
    dr <- which(res$category %in% c("change", "gain", "loss"))
    flag <- function(bd) {
        (rowSums(bd$lower > md$ampCutoff | bd$upper < -md$ampCutoff) * 0.25)[dr]
    }
    lv <- 1 - 0.05 * md$bandSelect
    expect_equal(
        res$hoursDiff[dr],
        flag(resultBand(res, lv)),
        ignore_attr = TRUE
    )
    ## not also the covariance times df / (df - 2) of the equivalence tests
    expect_gt(
        sum(res$hoursDiff[dr]),
        sum(flag(resultBand(res, lv, inflate = md$df / (md$df - 2))))
    )
})

test_that("hoursDiff counts only changes larger than ampCutoff", {
    set.seed(42)
    se <- simulateCurves(600)
    tr <- SummarizedExperiment::rowData(se)$truth
    res <- compareCurves(se)
    ex <- S4Vectors::metadata(res)$mash$exceed
    lf <- S4Vectors::metadata(res)$mash$lfsr
    ## P(|change| > ampCutoff) is below P(the sign is credible)
    expect_true(all(ex <= 1 - lf + 1e-8, na.rm = TRUE))
    nod <- tr %in% c("arrhythmic", "unchanged")
    expect_lt(mean(res$hoursDiff[nod] > 0, na.rm = TRUE), 0.02)
    expect_gt(mean(res$hoursDiff[tr == "change"] > 0, na.rm = TRUE), 0.8)
    ## the flagged times of every feature, from the stored probabilities:
    ## hoursDiff is their sum for the DiffR calls and 0 for the others,
    ## also where times are flagged (one feature called same here)
    md <- S4Vectors::metadata(res)
    hd <- rowSums(t(apply(1 - ex, 1, .lfdrQ)) < 0.05) * 24 / ncol(ex)
    dr <- res$category %in% c("change", "gain", "loss")
    expect_gt(sum(hd[!dr] > 0), 0)
    expect_identical(res$hoursDiff[!dr], rep(0, sum(!dr)))
    expect_equal(res$hoursDiff[dr], hd[dr], ignore_attr = TRUE)
    expect_equal(
        sum(md$timeDiff$higher + md$timeDiff$lower) * 24 / ncol(ex),
        sum(hd[dr])
    )
    ## plotCurves() shades the hours of hoursDiff: none for a feature that
    ## is not called, also where times are flagged
    shaded <- function(res, i) nrow(.built(plotCurves(res, i))$shade) > 0L
    expect_false(shaded(res, which(!dr & hd > 0)[1]))
    expect_true(shaded(res, which(dr & hd > 0)[1]))
    rt <- compareCurves(
        se,
        method = "test",
        basis = timeBasis(K = 2),
        band = "maxt"
    )
    r2 <- compareCurves(se, method = "test", basis = timeBasis(K = 2))
    expect_identical(S4Vectors::metadata(rt)$band, "maxt")
    expect_true(all(rt$hoursDiff >= r2$hoursDiff, na.rm = TRUE))
    expect_lt(mean(rt$hoursDiff[nod] > 0, na.rm = TRUE), 0.02)
    ## the same with method "test" (a guard: there the band of a feature
    ## that is not called hardly ever excludes the cutoff)
    drT <- r2$category %in% c("change", "gain", "loss")
    expect_true(shaded(r2, which(drT & r2$hoursDiff > 0)[1]))
    expect_false(any(vapply(which(!drT), \(i) shaded(r2, i), NA)))
})

test_that("leverages of the negative binomial fit are the hat diagonal", {
    ## edgeR returned them up to version 4 and not from 5; the engine
    ## computes them itself and must not depend on the edgeR version
    set.seed(4)
    X <- stats::model.matrix(~ gl(2, 6) * cos(2 * pi * rep(0:5, 2) / 6))
    mu <- matrix(stats::rexp(5 * 12, 1 / 50), 5)
    w <- matrix(stats::runif(5 * 12, 0.5, 1), 5)
    h <- .nbLeverage(X, mu, 0.2, w = w)
    expect_equal(dim(h), dim(mu))
    expect_equal(rowSums(h), rep(ncol(X), 5))
    ref <- t(vapply(
        seq_len(5),
        \(i) {
            W <- w[i, ] * mu[i, ] / (1 + 0.2 * mu[i, ])
            rowSums(qr.Q(qr(sqrt(W) * X))^2)
        },
        numeric(12)
    ))
    expect_equal(h, ref, ignore_attr = TRUE)
    ## the default engine with group dispersions runs on the installed edgeR
    r <- compareCurves(simulateCurves(200), method = "test")
    expect_named(S4Vectors::metadata(r)$groupFactors, c("A", "B"))
})

test_that("groupVariance recovers group dispersions and calibrates rhythm tests", {
    set.seed(2)
    se <- simulateCurves(
        1500,
        dispersion = c(0.05, 0.9),
        prop = c(
            arrhythmic = 1,
            unchanged = 0,
            change = 0,
            gain = 0,
            loss = 0
        )
    )
    res <- compareCurves(se, method = "test")
    gf <- S4Vectors::metadata(res)$groupFactors
    ## the ratio; the level is edgeR's pooled dispersion
    expect_equal(unname(gf[2] / gf[1]), 18, tolerance = 0.3)
    ## pooled: the noisy group's rhythm test is liberal, the quiet one's not
    expect_gt(mean(res$pB < 0.05), 0.02)
    expect_lt(mean(res$pB < 0.05), 0.09)
    expect_gt(mean(res$pA < 0.05), 0.02)
    r0 <- compareCurves(se, method = "test", groupVariance = FALSE)
    expect_gt(mean(r0$pB < 0.05), 0.12)
    expect_null(S4Vectors::metadata(r0)$groupFactors)
})

test_that("test-method bands are adjusted for the selection of DiffR features", {
    set.seed(4)
    res <- compareCurves(simulateCurves(400), method = "test")
    md <- S4Vectors::metadata(res)
    dr <- res$category %in% c("change", "gain", "loss")
    expect_equal(md$bandSelect, sum(dr) / sum(!is.na(res$category)))
    expect_true(all(res$hoursDiff[!dr] == 0, na.rm = TRUE))
})

test_that("ruv is not used with repeated individuals", {
    set.seed(5)
    se <- simulateCurves(
        200,
        times = seq(0, 22, 2),
        nRep = 3,
        individualSD = 0.3
    )
    set.seed(6)
    r0 <- compareCurves(se, individual = "individual", ruv = FALSE)
    set.seed(6)
    res <- compareCurves(se, individual = "individual", ruv = "auto")
    md <- S4Vectors::metadata(res)$ruv
    expect_identical(md$k, 0L)
    expect_match(md$why, "repeated individuals")
    expect_identical(as.data.frame(res), as.data.frame(r0))
    expect_error(
        compareCurves(se, individual = "individual", ruv = 2),
        "cannot be used with repeated individuals"
    )
    ## a column with one sample per individual is no repeated design
    se$one <- colnames(se)
    r1 <- suppressWarnings(compareCurves(se, individual = "one", ruv = "auto"))
    expect_null(S4Vectors::metadata(r1)$ruv$why)
})

test_that("rotation set test finds DiffR sets and keeps its level", {
    set.seed(1)
    se <- simulateCurves(300)
    truth <- SummarizedExperiment::rowData(se)$truth
    res <- compareCurves(se, method = "test")
    rs <- rotationSets(res, split(rownames(se), truth), nrot = 199)
    expect_true(all(rs$p[rs$set %in% c("change", "gain", "loss")] < 0.05))
    expect_true(all(rs$p[rs$set %in% c("arrhythmic", "unchanged")] > 0.5))
    ## random sets under the null: p-values roughly uniform
    null <- split(sample(rownames(se)), rep(1:30, 10))
    expect_lt(mean(rotationSets(res, null, nrot = 99)$p < 0.05), 0.2)
    ## repeated individuals: decorrelated by the random curves
    se2 <- simulateCurves(
        300,
        times = seq(0, 22, 2),
        nRep = 4,
        individualSD = 0.3
    )
    r2 <- suppressWarnings(compareCurves(
        se2,
        individual = "individual",
        method = "test"
    ))
    t2 <- SummarizedExperiment::rowData(se2)$truth
    rs2 <- rotationSets(r2, split(rownames(se2), t2), nrot = 99)
    expect_lt(rs2$p[rs2$set == "change"], 0.05)
})

test_that("rotationSets() ranks features that fit almost exactly", {
    set.seed(3)
    se <- simulateCurves(300)
    res <- compareCurves(se, method = "test")
    md <- S4Vectors::metadata(res)
    ## ten features in the span of the design but for a residual of size
    ## 1e-9 to 1e-8: their F ratios are huge and all different
    X <- md$design
    e <- qr.resid(qr(X), stats::rnorm(nrow(X)))
    b <- matrix(stats::rnorm(10 * ncol(X)), 10)
    md$logNorm[1:10, ] <- b %*% t(X) + outer(1e-9 * (1:10), e)
    S4Vectors::metadata(res) <- md
    f <- rownames(res)
    rs <- rotationSets(res, list(tight = f[1:5], loose = f[6:10]), nrot = 49)
    expect_gt(rs$score[rs$set == "tight"], rs$score[rs$set == "loose"])
})

test_that("the rotated F ratios are those of the full rotation", {
    set.seed(4)
    m <- 12
    k <- 3
    R <- qr.Q(qr(matrix(stats::rnorm(m * m), m)))
    ## ordinary features, and five that this rotation fits almost exactly:
    ## their residual columns after it are of size 1e-9 to 5e-9
    A <- matrix(stats::rnorm(40 * m), 40)
    A[1:5, -(1:k)] <- 1e-9 * (1:5) * matrix(stats::rnorm(5 * (m - k)), 5)
    G <- A %*% t(R)
    full <- rowMeans(A[, 1:k]^2) / rowMeans(A[, -(1:k)]^2)
    f <- .rotatedF(G, rowSums(G^2), k, R)
    expect_true(all(is.finite(f)))
    expect_equal(f[6:40], full[6:40], tolerance = 1e-10)
    expect_equal(f[1:5], full[1:5], tolerance = 1e-6)
    expect_identical(order(f[1:5]), order(full[1:5]))
    ## without a rotation: the observed ratios
    expect_equal(.rotatedF(A, rowSums(A^2), k), full, tolerance = 1e-10)
})

test_that("rotationSets(test = \"rhythm\") finds rhythmic sets, with or without a difference", {
    set.seed(1)
    se <- simulateCurves(300)
    truth <- SummarizedExperiment::rowData(se)$truth
    res <- compareCurves(se, method = "test")
    sets <- split(rownames(se), truth)
    rs <- rotationSets(res, sets, test = "rhythm", nrot = 199)
    p <- stats::setNames(rs$p, rs$set)
    prev <- stats::setNames(rs$prevalence, rs$set)
    ## a rhythm in one group or both: every feature of the set varies
    expect_gt(min(prev[c("unchanged", "change", "gain", "loss")]), 0.8)
    expect_lt(prev[["arrhythmic"]], 0.3)
    ## competitive: the sets rhythmic in both groups rank above the others
    expect_lt(p[["change"]], 0.05)
    expect_lt(p[["unchanged"]], 0.1)
    expect_gt(p[["arrhythmic"]], 0.5)
    ## the shared rhythm is no difference
    rd <- rotationSets(res, sets, nrot = 199)
    expect_gt(rd$p[rd$set == "unchanged"], 0.5)
    expect_lt(rd$prevalence[rd$set == "unchanged"], 0.3)
    ## random sets under the null: p-values roughly uniform
    null <- split(sample(rownames(se)), rep(1:30, 10))
    expect_lt(
        mean(rotationSets(res, null, test = "rhythm", nrot = 99)$p < 0.05),
        0.2
    )
})

test_that("compareCurves does not depend on the number of threads", {
    set.seed(12)
    se <- simulateCurves(300, nRep = 4, individualSD = 0.3)
    ## only the number of workers is used (threads of the compiled kernels)
    two <- BiocParallel::SnowParam(2)
    for (m in c("mash", "test")) {
        r1 <- suppressWarnings(compareCurves(
            se,
            method = m,
            basis = timeBasis(K = 2)
        ))
        r2 <- suppressWarnings(compareCurves(
            se,
            method = m,
            basis = timeBasis(K = 2),
            BPPARAM = two
        ))
        expect_identical(r1$category, r2$category)
        expect_equal(as.data.frame(r1), as.data.frame(r2))
        expect_equal(S4Vectors::metadata(r1), S4Vectors::metadata(r2))
    }
    r1 <- suppressWarnings(compareCurves(
        se,
        individual = "individual",
        method = "test"
    ))
    r2 <- suppressWarnings(compareCurves(
        se,
        individual = "individual",
        method = "test",
        BPPARAM = two
    ))
    expect_identical(r1$category, r2$category)
    expect_equal(as.data.frame(r1), as.data.frame(r2))
    expect_equal(S4Vectors::metadata(r1)$random, S4Vectors::metadata(r2)$random)
})

test_that("mash calls do not depend on the origin of time", {
    set.seed(3)
    se <- simulateCurves(600, times = seq(0, 20, 4), nRep = 3)
    a <- suppressWarnings(compareCurves(
        se,
        basis = timeBasis("fourier", K = 2, period = 24)
    ))
    se$time <- (se$time + 4) %% 24
    b <- suppressWarnings(compareCurves(
        se,
        basis = timeBasis("fourier", K = 2, period = 24)
    ))
    expect_identical(a$category, b$category)
    expect_equal(a$qDiff, b$qDiff, tolerance = 1e-8)
    expect_equal(
        (b$peakA - a$peakA) %% 24,
        rep(4, nrow(a)),
        tolerance = 1e-6,
        ignore_attr = TRUE
    )
})

test_that("mash judges each pair in the shared-curve frame with three groups", {
    set.seed(2)
    tt <- rep(seq(0, 20, by = 4), each = 2)
    g <- factor(rep(c("A", "B", "C"), each = length(tt)))
    t3 <- rep(tt, 3)
    J <- 1500
    ## 10% rhythmic, half of these 4 h later in B
    rh <- seq_len(J) <= 150
    ch <- seq_len(J) <= 75
    sh <- outer(4 * ch, as.numeric(g == "B"))
    m <- 6 +
        outer(ifelse(rh, 0.8, 0), rep(1, length(t3))) *
            cos(2 * pi * (outer(rep(1, J), t3) - runif(J, 0, 24) - sh) / 24)
    y <- m + matrix(rnorm(length(m), sd = 0.4), J)
    se <- SummarizedExperiment::SummarizedExperiment(
        list(logcpm = y),
        colData = S4Vectors::DataFrame(time = t3, group = g)
    )
    r <- suppressWarnings(compareCurves(
        se,
        engine = "limma",
        basis = timeBasis("fourier", K = 1, period = 24)
    ))
    d <- r$category %in% c("change", "gain", "loss")
    q <- r$qDiffAny < 0.05 & !is.na(r$qDiffAny)
    ## 56 of 75 pair calls and 69 any-difference calls (5 false); without
    ## the frame and strata about a quarter as many (three-group simulation)
    expect_gte(sum(d & ch), 40)
    expect_lte(sum(d & !ch), 3)
    expect_gte(sum(q & ch), 50)
    expect_lte(sum(q & !ch), 8)
})

test_that("sparse overdispersed features keep the null rate of method test", {
    ## no group effect; sparse, heavy-tailed counts (dispersion 10). edgeR's
    ## quasi-likelihood F-test (used before #7) gave 8% of p-values below
    ## 0.01 and 28 pair calls here; the Wald test none
    set.seed(3)
    n <- 400
    tt <- rep(rep(seq(0, 22, 2), each = 3), 2)
    g <- factor(rep(c("A", "B"), each = length(tt) / 2))
    y <- matrix(
        stats::rnbinom(
            n * length(tt),
            mu = 2^stats::runif(n, -2, 3),
            size = 0.1
        ),
        n,
        dimnames = list(paste0("f", seq_len(n)), paste0("s", seq_along(tt)))
    )
    ## and 100 dense features, which the filter keeps
    y <- rbind(
        y,
        matrix(
            stats::rnbinom(100 * length(tt), mu = 200, size = 10),
            100,
            dimnames = list(paste0("d", 1:100), NULL)
        )
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        list(counts = y[rowSums(y) > 0, ]),
        colData = S4Vectors::DataFrame(time = tt, group = g)
    )
    b <- timeBasis("bspline", df = 5)
    r <- suppressWarnings(compareCurves(
        se,
        method = "test",
        basis = b,
        filter = FALSE
    ))
    yy <- SummarizedExperiment::assay(se)
    sparse <- rowMeans(yy == 0) > 0.75
    ## (near-separated fits with a singular covariance are untestable: NA)
    expect_gt(sum(sparse & !is.na(r$pDiff)), 150)
    expect_lte(mean(r$pDiff[sparse] < 0.01, na.rm = TRUE), 0.02)
    expect_lte(mean(r$pDiff < 0.05, na.rm = TRUE), 0.07)
    expect_lte(sum(r$category %in% c("change", "gain", "loss")), 2)
    ## the filter drops groups with counts in fewer than half their samples
    rf <- suppressWarnings(compareCurves(se, method = "test", basis = b))
    half <- pmin(rowMeans(yy[, g == "A"] > 0), rowMeans(yy[, g == "B"] > 0)) >=
        0.5
    expect_true(all(is.na(rf$pDiff[!half])))
    expect_false(anyNA(rf$pDiff[grepl("^d", rownames(se))]))
})

test_that("filter takes the caller's own selection of features", {
    set.seed(4)
    tt <- rep(rep(seq(0, 20, 4), each = 3), 2)
    g <- factor(rep(c("A", "B"), each = length(tt) / 2))
    y <- matrix(
        stats::rnbinom(60 * length(tt), mu = 100, size = 10),
        60,
        dimnames = list(paste0("f", 1:60), NULL)
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        list(counts = y),
        colData = S4Vectors::DataFrame(time = tt, group = g)
    )
    own <- rep(c(TRUE, FALSE), 30)
    r <- compareCurves(se, method = "test", filter = own)
    expect_identical(!is.na(r$pDiff), own)
    expect_error(
        compareCurves(se, method = "test", filter = own[-1]),
        "one value per feature"
    )
    expect_error(
        compareCurves(se, method = "test", filter = c(own[-1], NA)),
        "one value per feature"
    )
})

test_that("simulateCurves: dispersionSD and minDiff are off by default", {
    ## the recipe before the two arguments
    old <- function(
        n,
        times = seq(0, 44, by = 4),
        nRep = 2L,
        period = 24,
        dispersion = 0.05
    ) {
        prop <- c(
            arrhythmic = 0.5,
            unchanged = 0.2,
            change = 0.1,
            gain = 0.1,
            loss = 0.1
        )
        tt <- rep(rep(times, each = nRep), 2)
        g <- factor(rep(c("A", "B"), each = length(times) * nRep))
        truth <- sample(names(prop), n, replace = TRUE, prob = prop)
        ampA <- stats::runif(n, 0.5, 1.5)
        phA <- stats::runif(n, 0, period)
        ch <- truth == "change"
        ampB <- ampA * ifelse(ch, stats::runif(n, 0.5, 2), 1)
        phB <- (phA +
            ifelse(ch, sample(c(-1, 1), n, TRUE) * stats::runif(n, 3, 8), 0)) %%
            period
        ampA[truth %in% c("arrhythmic", "gain")] <- 0
        ampB[truth %in% c("arrhythmic", "loss")] <- 0
        a <- cbind(ampA, ampB)[, as.integer(g)]
        ph <- cbind(phA, phB)[, as.integer(g)]
        eta <- stats::runif(n, 5, 10) +
            a * cos(2 * pi * (rep(tt, each = n) - ph) / period)
        size <- 1 / rep(rep_len(dispersion, 2L)[as.integer(g)], each = n)
        list(
            counts = matrix(
                stats::rnbinom(length(eta), mu = 2^eta, size = size),
                n
            ),
            truth = truth,
            ampA = ampA,
            ampB = ampB,
            phaseA = phA,
            phaseB = phB
        )
    }
    rd <- SummarizedExperiment::rowData
    for (a in list(
        list(300),
        list(200, nRep = 3L, dispersion = c(0.05, 0.1))
    )) {
        set.seed(7)
        o <- do.call(old, a)
        set.seed(7)
        se <- do.call(simulateCurves, a)
        expect_identical(unname(SummarizedExperiment::assay(se)), o$counts)
        for (v in names(o)[-1]) {
            expect_identical(rd(se)[[v]], o[[v]])
        }
    }
    ## default: no gained or lost rhythm below 0.5, no shift below 3 h
    shift <- function(se) {
        abs((rd(se)$phaseB - rd(se)$phaseA + 12) %% 24 - 12)[
            rd(se)$truth == "change"
        ]
    }
    gl <- function(se) {
        pmax(rd(se)$ampA, rd(se)$ampB)[rd(se)$truth %in% c("gain", "loss")]
    }
    expect_gte(min(gl(se)), 0.5)
    expect_gte(min(shift(se)), 3)
    ## minDiff: differences down to zero, up to the same largest ones
    set.seed(7)
    s0 <- simulateCurves(2000, minDiff = c(0, 0))
    expect_lt(min(gl(s0)), 0.02)
    expect_lt(min(shift(s0)), 0.1)
    expect_gt(max(gl(s0)), 1.4)
    expect_lte(max(gl(s0)), 1.5)
    expect_gt(max(shift(s0)), 7.5)
    expect_identical(
        rd(s0)$truth,
        rd({
            set.seed(7)
            simulateCurves(2000)
        })$truth
    )
    expect_error(simulateCurves(10, minDiff = 0.5))
    expect_error(simulateCurves(10, minDiff = c(2, 3)))
    expect_error(simulateCurves(10, dispersionSD = -1))
    ## dispersionSD: a dispersion per feature, so edgeR no longer learns one
    ## value for all (prior df about 1000 against about 12)
    dfOf <- function(sd) {
        set.seed(1)
        r <- compareCurves(
            simulateCurves(1000, dispersionSD = sd),
            method = "test"
        )
        stats::median(S4Vectors::metadata(r)$df)
    }
    expect_gt(dfOf(0), 300)
    expect_lt(dfOf(0.5), 100)
})

test_that("the shared-rhythm stratum of mash keeps its level at few degrees of freedom", {
    ## under the null W = r F(r, df): the gate admits 5% at any df, where a
    ## chi-square on r admitted 7-14% at 8-30 df
    set.seed(3)
    for (r in c(2L, 4L)) {
        for (df in c(8, 30)) {
            W <- r * stats::rf(2e5, r, df)
            expect_equal(mean(.rhythmGate(W, r, df)), 0.05, tolerance = 0.05)
            expect_gt(
                mean(stats::pchisq(W, r, lower.tail = FALSE) < 0.05),
                0.06
            )
        }
    }
    ## infinitely many degrees of freedom: chi-square
    W <- stats::rchisq(2e5, 2)
    expect_equal(mean(.rhythmGate(W, 2, Inf)), 0.05, tolerance = 0.05)
    expect_identical(
        .rhythmGate(W, 2, Inf),
        stats::pchisq(W, 2, lower.tail = FALSE) < 0.05
    )
    ## one df per feature
    expect_identical(
        .rhythmGate(c(7, 7), 2, c(8, 1e6)),
        c(FALSE, TRUE)
    )
})

test_that("mash: qDiff does not depend on the order of the samples", {
    ## the features of a stratum without differences have probability 1 of
    ## no difference, and so have its null draws. Summed from its two
    ## shares, the probability was one rounding step below 1 for some
    ## features, whose qDiff then moved by up to 0.26 with the order
    set.seed(301)
    se <- simulateCurves(150)
    r0 <- compareCurves(se)
    r1 <- compareCurves(se[, sample(ncol(se))])
    expect_lt(max(abs(r1$qDiff - r0$qDiff), na.rm = TRUE), 1e-8)
    expect_lt(max(abs(r1$qSame - r0$qSame), na.rm = TRUE), 1e-8)
    expect_identical(r1$category, r0$category)
})

test_that("a feature found in one group of the pair only is flagged, whatever a third group has", {
    g <- factor(rep(c("A", "B", "C"), each = 2L))
    X <- cbind(1, g == "B", g == "C")
    n <- rbind(
        c(1, 2, 0, 0, 5, 5),
        c(0, 0, 3, 1, 0, 0),
        c(0, 0, 0, 0, 4, 4),
        c(1, 0, 0, 2, 0, 0)
    )
    expect_identical(.absentGroup(n, X, g), c(TRUE, TRUE, FALSE, FALSE))
    ## observed or not, as for log-scale data
    expect_identical(.absentGroup(n > 0, X, g), c(TRUE, TRUE, FALSE, FALSE))
})

## Log-scale data with the reference A (#148): features 1 to na are not
## observed in A, na + 1 to 2 na not in B, all of them rhythmic; the rest
## are observed in both groups, half of them rhythmic. A third group C has
## the curves of B, plus a cosine in the features not observed in A.
.absentData <- function(seed, groups = c("A", "B"), n = 300, na = 30) {
    set.seed(seed)
    tt <- c(seq(0, 24, 3), seq(30, 48, 6))
    cd <- expand.grid(rep = 1:3, time = tt, group = groups)
    ph <- runif(n, 0, 24)
    amp <- c(rep(1, 2 * na), rep(c(0, 0.5), length.out = n - 2 * na))
    y <- 5 +
        amp * cos(2 * pi * outer(-ph, cd$time, "+") / 24) +
        matrix(rnorm(n * nrow(cd), sd = 0.3), n)
    iC <- cd$group == "C"
    y[seq_len(na), iC] <- y[seq_len(na), iC] +
        0.5 * rep(cos(2 * pi * cd$time[iC] / 24), each = na)
    y[seq_len(na), cd$group == "A"] <- NA
    y[na + seq_len(na), cd$group == "B"] <- NA
    cd$group <- factor(cd$group, groups)
    SummarizedExperiment::SummarizedExperiment(
        list(logexpr = y),
        colData = S4Vectors::DataFrame(cd)
    )
}

## the fits of the tests of #148: limma, method "test", K = 2
.absentFit <- function(se, ...) {
    compareCurves(
        se,
        engine = "limma",
        method = "test",
        filter = FALSE,
        basis = timeBasis("fourier", K = 2, period = 24),
        ...
    )
}

test_that("limma: a feature not observed in one group is tested in the other", {
    ## #148: not observed in the reference A, the intercept and the group
    ## column coincide on its samples, the information matrix was singular,
    ## and pB NA (always with unit weights) or not, by rounding
    se <- .absentData(2)
    for (gv in c(TRUE, FALSE)) {
        for (tr in c(FALSE, TRUE)) {
            expect_no_warning(
                r <- .absentFit(se, groupVariance = gv, trend = tr)
            )
            expect_false(anyNA(r$pB[1:30]))
            expect_false(anyNA(r$pA[31:60]))
            expect_true(all(r$category[1:30] == "gain"))
            expect_true(all(r$category[31:60] == "loss"))
        }
    }
})

test_that("limma: swapping the reference swaps the tests of absent features", {
    se <- .absentData(2)
    sw <- se
    sw$group <- factor(ifelse(se$group == "A", "B", "A"))
    swap <- c(gain = "loss", loss = "gain")
    for (gv in c(TRUE, FALSE)) {
        r <- .absentFit(se, groupVariance = gv)
        s <- .absentFit(sw, groupVariance = gv)
        expect_equal(log(r$pB), log(s$pA), tolerance = 1e-8)
        expect_equal(log(r$pA), log(s$pB), tolerance = 1e-8)
        expect_equal(r$ampB, s$ampA, tolerance = 1e-8)
        expect_equal(r$peakB, s$peakA, tolerance = 1e-8)
        x <- as.character(r$category)
        x[x %in% names(swap)] <- swap[x[x %in% names(swap)]]
        expect_identical(x, as.character(s$category))
    }
})

test_that("limma: three groups with the reference not observed", {
    ## the level of C is aliased (intercept = B + C on the observed
    ## samples); the tests of B, of C and of B against C equal those of the
    ## fit with B as the reference (before the fix seed 3 gave no tests
    ## with groupVariance = TRUE)
    se <- .absentData(3, c("A", "B", "C"))
    i <- 1:30
    z <- \(x) replace(x, is.na(x), 0)
    for (gv in c(TRUE, FALSE)) {
        r <- .absentFit(se, groupVariance = gv)
        rC <- .absentFit(se, groupVariance = gv, contrast = c("A", "C"))
        rB <- .absentFit(se, groupVariance = gv, contrast = c("B", "C"))
        md <- S4Vectors::metadata(r)
        I <- diag(ncol(md$coef))
        L <- I[, md$gcols$basis[[3]]] - I[, md$gcols$basis[[2]]]
        pBC <- .waldTest(z(md$coef), z(md$vcov), md$df, L)[i]
        expect_false(anyNA(c(r$pB[i], rC$pB[i], pBC)))
        expect_equal(log(r$pB[i]), log(rB$pA[i]), tolerance = 1e-8)
        expect_equal(log(rC$pB[i]), log(rB$pB[i]), tolerance = 1e-8)
        expect_equal(log(pBC), log(rB$pDiff[i]), tolerance = 1e-8)
    }
})

test_that("limma: features observed in both groups do not move (#148)", {
    ## the values of main f876d87, before the fix (where these data gave
    ## no pB for features 1 to 30); qFlatB moves, as those features join
    ## its family
    r <- .absentFit(.absentData(2), groupVariance = FALSE)
    i <- 61:64
    expect_equal(
        r$pA[i],
        c(
            0.232845824783,
            4.34787729842e-11,
            0.719584332192,
            2.58663809402e-09
        ),
        tolerance = 1e-8
    )
    expect_equal(
        r$pB[i],
        c(
            0.106464686594,
            1.92262086927e-10,
            0.71964551743,
            1.45740384843e-11
        ),
        tolerance = 1e-8
    )
    expect_equal(
        r$pDiff[i],
        c(
            0.108135147182,
            0.530575799092,
            0.78954492517,
            0.835017422442
        ),
        tolerance = 1e-8
    )
    expect_equal(
        r$ampB[i],
        c(
            0.22194251804,
            0.482634977855,
            0.126340468939,
            0.537017119545
        ),
        tolerance = 1e-8
    )
    expect_equal(r$peakB[i], c(16.25, 22.25, 14.5, 6.5))
    expect_identical(
        as.vector(table(factor(r$category[61:300], levels(r$category)))),
        c(111L, 129L, 0L, 0L, 0L)
    )
})

## Counts whose log2 means are a level, a cosine of random amplitude and
## phase (in 30% of the features), and in group B a difference d plus
## s * ramp(t). Most features are flat and the differences take both
## signs, so that library-size normalisation is not moved by them.
.levelData <- function(n, d = 0, s = 0, ramp = \(t) 0 * t) {
    tt <- rep(rep(seq(0, 44, by = 4), each = 2), 2)
    g <- factor(rep(c("A", "B"), each = 24))
    amp <- stats::runif(n, 0.3, 1) * (stats::runif(n) < 0.3)
    w <- 2 * pi * outer(-stats::runif(n, 0, 24), tt, "+") / 24
    eta <- stats::runif(n, 5, 9) +
        amp * cos(w) +
        outer(rep_len(d, n), as.numeric(g == "B")) +
        outer(rep_len(s, n), ramp(tt) * (g == "B"))
    y <- matrix(
        stats::rnbinom(length(eta), mu = 2^eta, size = 20),
        n,
        dimnames = list(paste0("f", seq_len(n)), paste0("s", seq_along(tt)))
    )
    SummarizedExperiment::SummarizedExperiment(
        list(counts = y),
        colData = S4Vectors::DataFrame(time = tt, group = g)
    )
}

test_that("levelDiff recovers a known difference in mean level", {
    set.seed(8)
    ## Fourier: the group coefficient of the design, for both methods
    d <- sample(c(-0.8, 0, 0, 0.8), 400, replace = TRUE)
    se <- .levelData(400, d = d)
    res <- compareCurves(se, method = "test")
    expect_equal(
        res$levelDiff,
        unname(S4Vectors::metadata(res)$coef[, 2]),
        tolerance = 1e-12
    )
    expect_lt(mean(abs(res$levelDiff - d)), 0.12)
    expect_gt(mean(res$qLevel[d != 0] < 0.05), 0.95)
    rm <- compareCurves(se)
    v <- c("levelDiff", "pLevel", "qLevel")
    expect_identical(as.data.frame(rm[, v]), as.data.frame(res[, v]))
    ## B-spline: a ramp in B from 0 at the start to 1.5 at the end, of
    ## either sign, is a difference of 0.75 in mean level; the group
    ## coefficient alone is the difference at the start, 0
    s <- sample(c(-1, 0, 0, 1), 400, replace = TRUE)
    se <- .levelData(400, s = s, ramp = \(t) 1.5 * t / 44)
    res <- compareCurves(
        se,
        basis = timeBasis("bspline", df = 4),
        method = "test"
    )
    expect_lt(mean(abs(res$levelDiff - 0.75 * s)), 0.12)
    cf <- S4Vectors::metadata(res)$coef
    expect_lt(abs(mean(cf[s != 0, 2] * s[s != 0])), 0.1)
    expect_gt(mean(res$qLevel[s != 0] < 0.05), 0.95)
    ## the time mean of the fitted curves: levelDiff of the same fit
    b <- S4Vectors::metadata(res)$basis
    tg <- seq(0, 44, length.out = 2001)
    Bg <- .evalBasis(b, tg)
    cf <- cf[1:5, ]
    fA <- cf[, 1] + tcrossprod(cf[, 2 + 1:4], Bg)
    fB <- cf[, 1] + cf[, 2] + tcrossprod(cf[, 6 + 1:4], Bg)
    expect_equal(
        unname(rowMeans(fB - fA)),
        res$levelDiff[1:5],
        tolerance = 1e-3
    )
    ## its interval: exact, and covers the truth
    u <- curveUncertainty(res, features = which(s != 0)[1:60], nsim = 20)
    expect_identical(u$levelDiff, res$levelDiff[which(s != 0)[1:60]])
    expect_gt(
        mean(
            u$levelDiffLower <= 0.75 * s[s != 0][1:60] &
                0.75 * s[s != 0][1:60] <= u$levelDiffUpper
        ),
        0.85
    )
})

test_that("the test of levelDiff holds its size under a null", {
    set.seed(9)
    se <- .levelData(1000)
    for (b in list(timeBasis(), timeBasis("bspline", df = 5))) {
        res <- compareCurves(se, basis = b, method = "test")
        expect_gt(mean(res$pLevel < 0.05), 0.02)
        expect_lt(mean(res$pLevel < 0.05), 0.08)
    }
})

test_that("the interval of levelDiff agrees with pLevel, a third group aside", {
    set.seed(12)
    ## edgeR, and random individuals with the Satterthwaite df of the level
    se <- simulateCurves(200, individualSD = 0.2)
    for (ind in list(NULL, "individual")) {
        res <- compareCurves(se, individual = ind, method = "test")
        md <- S4Vectors::metadata(res)
        u <- curveUncertainty(res, features = 1:40, nsim = 20)
        df <- (md$random$dfLevel %||% md$df)[1:40]
        ok <- !is.na(u$levelDiff)
        expect_equal(
            2 * pt(-abs(u$levelDiff / u$levelDiffSE), df)[ok],
            res$pLevel[1:40][ok],
            tolerance = 1e-8
        )
        expect_equal(
            (u$levelDiffUpper - u$levelDiff)[ok],
            (qt(0.975, df) * u$levelDiffSE)[ok]
        )
    }
    expect_false(isTRUE(all.equal(md$random$dfLevel, md$df)))
    ## limma: a third group without observations of a feature leaves the
    ## difference of the pair estimable
    tt <- rep(rep(seq(0, 20, by = 4), each = 3), 3)
    g <- factor(rep(c("A", "B", "C"), each = 18))
    y <- matrix(
        8 +
            0.5 * rep(cos(2 * pi * tt / 24), each = 60) +
            rnorm(60 * 54, 0, 0.3),
        60,
        dimnames = list(paste0("f", 1:60), paste0("s", 1:54))
    )
    y[1:20, g == "B"] <- y[1:20, g == "B"] + 1
    y[1, g == "C"] <- NA
    se3 <- SummarizedExperiment::SummarizedExperiment(
        list(y = y),
        colData = S4Vectors::DataFrame(time = tt, group = g)
    )
    res <- compareCurves(se3, engine = "limma", method = "test")
    expect_lt(abs(res$levelDiff[1] - 1), 0.4)
    expect_true(is.finite(res$pLevel[1]))
    u <- curveUncertainty(res, features = 1, nsim = 20)
    expect_true(is.finite(u$levelDiffSE))
})

test_that("mash calls nothing without differences, with individuals", {
    ## #129: the same curves in both groups, three individuals per group;
    ## then group B an exact copy of group A
    for (copy in c(FALSE, TRUE)) {
        res <- noShiftFit(copy)
        expect_false(any(res$category %in% c("change", "gain", "loss")))
    }
})

test_that("the rotation of the mash prior skips a feature without information", {
    ## the covariance of feature 1 is invertible but indefinite, with
    ## X' V^-1 X = 0 exactly for the shared curve (the values are exact in
    ## binary); feature 2 is regular
    Vi <- kronecker(matrix(c(4, -2, -2, 0), 2), diag(2))
    V <- array(c(solve(Vi), diag(4) / 10), c(4, 4, 2))
    D <- rbind(-diag(2), diag(2))
    Z <- rbind(c(1, 0.5, 0.2, 0.1), c(0.3, 0.4, 1, -0.2))
    Zd <- Z %*% D
    Vd <- array(apply(V, 3, \(v) crossprod(D, v %*% D)), c(2, 2, 2))
    r <- .mcRotate(Z, V, Zd, Vd, D, .harmonicPairs(timeBasis(K = 1)))
    expect_true(is.na(r$Wm[1]))
    expect_identical(r$Zr[1, ], Zd[1, ])
    expect_true(is.finite(r$Wm[2]))
})

test_that(".sliceDiag reads the diagonal of the matrix of every feature", {
    set.seed(4)
    A <- array(rnorm(3 * 3 * 7), c(3, 3, 7))
    A[2, 2, 5] <- NA
    A[1, 1, 2] <- -Inf
    A[3, 3, 6] <- 0
    byFeature <- t(vapply(1:7, \(j) diag(A[,, j]), numeric(3)))
    expect_identical(jera:::.sliceDiag(A), byFeature)
    expect_identical(jera:::.sliceDiag(A), t(apply(A, 3, diag)))
    ## one coefficient, one feature, no feature
    one <- array(c(2, 5, 7), c(1, 1, 3))
    expect_identical(jera:::.sliceDiag(one), matrix(c(2, 5, 7), 3, 1))
    expect_identical(
        jera:::.sliceDiag(A[,, 4, drop = FALSE]),
        matrix(diag(A[,, 4]), 1, 3)
    )
    expect_identical(dim(jera:::.sliceDiag(A[,, 0, drop = FALSE])), c(0L, 3L))
})

## Two groups, six times, three replicates (#157). Features 1 to m: B has
## no reads at 8, 12 and 16 h and reads at the other times, so its
## log-scale curve has no finite trough and is not estimable; A varies.
## m + 1 to 2 m: A so, lower, and B rhythmic; 2 m + 1 to 3 m the mirror.
## 3 m + 1 to 3 m + 20: no read in B, A rhythmic. The rest: the same
## curve in both groups.
.offPhaseData <- function(seed, n = 600, m = 100) {
    set.seed(seed)
    cd <- expand.grid(rep = 1:3, time = seq(0, 20, 4), group = c("A", "B"))
    cd$group <- factor(cd$group)
    inA <- cd$group == "A"
    off <- cd$time %in% c(8, 12, 16)
    amp <- runif(n, 0, 1.5)
    ph <- runif(n, 0, 24)
    lev <- runif(n, 4, 9)
    cosine <- \(i, a, p, at) {
        2^(lev[i] + a * cos(2 * pi * outer(-p, at, "+") / 24))
    }
    mu <- cosine(seq_len(n), amp, ph, cd$time)
    mu[seq_len(m), !inA & off] <- 0
    for (b in 1:2) {
        i <- b * m + seq_len(m)
        on <- if (b == 1) !inA else inA
        mu[i, on] <- cosine(i, 1.5, ph[i], cd$time[on])
        mu[i, !on] <- cosine(i, amp[i], ph[i] + runif(m, -6, 6), cd$time[!on]) /
            2^runif(m, 0, 3)
        mu[i, !on & off] <- 0
    }
    i <- 3 * m + 1:20
    mu[i, inA] <- cosine(i, 1.5, ph[i], cd$time[inA])
    mu[i, !inA] <- 0
    y <- matrix(stats::rnbinom(length(mu), mu = mu, size = 10), n)
    SummarizedExperiment::SummarizedExperiment(
        list(counts = y),
        colData = S4Vectors::DataFrame(cd)
    )
}

test_that("a group with reads but no curve: only a tested difference is called (#157)", {
    se <- .offPhaseData(1)
    none <- 3 * 100 + 1:20
    ## the fit says how many features have reads and no curve in B (#213)
    compareCurves <- \(...) {
        expect_warning(
            r <- jera::compareCurves(...),
            "in group 'B' \\(6 distinct values of 'time' from 0 to 20\\) have counts in the group but no estimable curve"
        )
        r
    }
    for (m in c("test", "mash")) {
        r <- suppressMessages(compareCurves(
            se,
            basis = timeBasis("fourier", K = 2, period = 24),
            method = m
        ))
        fitted <- !S4Vectors::metadata(r)$filtered
        ## a group without any read: called as before, loss
        expect_true(all(is.na(r$ampB[none])))
        expect_identical(as.character(r$category[none]), rep("loss", 20))
        ne <- (is.na(r$ampA) | is.na(r$ampB)) & fitted
        ne[none] <- FALSE
        expect_gt(sum(ne), 250)
        call <- as.character(r$category[ne])
        ## the tests are kept
        expect_false(anyNA(r$pRhythm[ne]))
        expect_false(anyNA(r$qRhythm[ne]))
        if (m == "test") {
            expect_false(anyNA(r$qDiff[ne]))
            ## change exactly where the difference holds, at two thresholds
            for (th in list(c(0.05, 0.25), c(0.01, 0.5))) {
                if (th[1] != 0.05) {
                    r <- suppressMessages(compareCurves(
                        se,
                        basis = timeBasis("fourier", K = 2, period = 24),
                        method = m,
                        compareFDR = th[1],
                        ampCutoff = th[2]
                    ))
                    call <- as.character(r$category[ne])
                }
                diff <- (r$qDiff < th[1] &
                    pmax(r$ampA, r$ampB, na.rm = TRUE) >= th[2])[ne] %in%
                    TRUE
                expect_true(all(call %in% c("change", NA)))
                expect_identical(call %in% "change", diff)
                expect_gt(sum(diff), 5)
                expect_gt(sum(!diff), 150)
            }
        } else {
            ## mash needs the curve estimates
            expect_true(all(is.na(call)))
            expect_true(all(is.na(r$qDiff[ne])))
        }
        ## features with both curves keep their calls
        expect_false(anyNA(r$category[!ne & fitted]))
    }
})

test_that("no read in either group of the pair: the call of main stays (#157)", {
    ## three groups; features 1 to 10 have reads in C only
    set.seed(157)
    cd <- expand.grid(rep = 1:3, time = seq(0, 20, 4), group = c("A", "B", "C"))
    mu <- 2^(runif(300, 4, 9) +
        runif(300, 0, 1.5) *
            cos(2 * pi * outer(-runif(300, 0, 24), cd$time, "+") / 24))
    mu[1:10, cd$group != "C"] <- 0
    y <- matrix(stats::rnbinom(length(mu), mu = mu, size = 10), 300)
    se <- SummarizedExperiment::SummarizedExperiment(
        list(counts = y),
        colData = S4Vectors::DataFrame(cd)
    )
    for (ct in list(c("A", "B"), c("B", "A"))) {
        r <- suppressMessages(compareCurves(
            se,
            method = "test",
            contrast = ct,
            basis = timeBasis("fourier", K = 2, period = 24)
        ))
        expect_true(all(is.na(r$ampA[1:10]) & is.na(r$ampB[1:10])))
        expect_identical(as.character(r$category[1:10]), rep("arrhythmic", 10))
    }
})

test_that(".noCurve keeps only a tested difference where a group with reads has no curve", {
    call <- factor(
        c(
            "change",
            "unchanged",
            "arrhythmic",
            "gain",
            "loss",
            "gain",
            "loss",
            "unchanged",
            NA
        ),
        .categories
    )
    ne <- c(rep(TRUE, 7), FALSE, TRUE)
    absent <- c(rep(FALSE, 5), TRUE, FALSE, FALSE, FALSE)
    diff <- c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, NA, FALSE, TRUE)
    expect_identical(
        as.character(.noCurve(call, ne, absent, diff)),
        c("change", NA, NA, "change", NA, "gain", NA, "unchanged", NA)
    )
})

## The example of #173: features 1 to 60 are on in B and off in A but for
## a stray read in some samples of A; 61 to 70 have reads in A only at
## 3 h, where its median is high (a deep trough, not silence); 71 to 80
## have reads in A only in replicate 1, with more reads there than B has
## (silent by the ratio, but the level is higher in A); 81 to 90 have one
## read in A and reads in B at 3, 7 and 11 h only (no curve in either
## group once A is silent); `rep` samples per time and group.
.silentData <- function(seed = 1, n = 1000, rep = 4) {
    set.seed(seed)
    on <- 1:60
    cd <- expand.grid(
        rep = seq_len(rep),
        time = seq(3, 23, 4),
        group = c("A", "B")
    )
    cd$group <- factor(cd$group)
    amp <- runif(n, 0, 1.5)
    ph <- runif(n, 0, 24)
    lev <- runif(n, 4, 10)
    amp[on] <- 1.5
    lev[on] <- 5
    mu <- 2^(lev + amp * cos(2 * pi * outer(-ph, cd$time, "+") / 24))
    mu[on, cd$group == "A"] <- 0.2
    mu[61:70, cd$group == "A" & cd$time != 3] <- 0
    y <- matrix(stats::rnbinom(length(mu), mu = mu, size = 10), n)
    i <- 71:80
    mu <- 2^(4 + cos(2 * pi * outer(-ph[i], cd$time, "+") / 24))
    mu[, cd$group == "A"] <- rep(
        ifelse(cd$rep[cd$group == "A"] == 1, 2^7, 0),
        each = 10
    )
    y[i, ] <- stats::rnbinom(length(mu), mu = mu, size = 10)
    i <- 81:90
    inB <- cd$group == "B"
    y[i, ] <- 0
    y[i, inB & cd$time < 12] <- stats::rnbinom(
        10 * sum(inB & cd$time < 12),
        mu = 2^7,
        size = 10
    )
    y[i, which(!inB)[1]] <- 1
    rownames(y) <- sprintf("f%04d", seq_len(n))
    SummarizedExperiment::SummarizedExperiment(
        list(counts = y),
        colData = S4Vectors::DataFrame(cd)
    )
}

.silentFit <- function(se, ...) {
    compareCurves(se, basis = timeBasis("fourier", K = 2, period = 24), ...)
}

test_that("a silent group gives gain by rule, and the other features are as without it (#173)", {
    se <- .silentData()
    for (m in c("test", "mash")) {
        r <- .silentFit(se, method = m)
        sg <- S4Vectors::metadata(r)$silentGroup
        expect_true(sg$applied)
        expect_identical(sg$cutoff, 1 / 32)
        expect_identical(as.character(r$category[1:60]), rep("gain", 60))
        expect_identical(r$silentGroup[1:60], rep("A", 60))
        expect_true(all(is.na(r$silentGroup[-c(1:60, 81:90)])))
        ## the deep trough has a ratio far above the cutoff and stays NA
        cand <- sg$candidates
        expect_true(all(sprintf("f%04d", 61:70) %in% cand$feature))
        expect_true(all(
            cand$ratio[cand$feature %in% sprintf("f%04d", 61:70)] > 0.25
        ))
        expect_true(all(is.na(r$category[61:70])))
        expect_identical(
            sort(cand$feature[cand$added]),
            sprintf("f%04d", c(1:60, 81:90))
        )
        ## added, but without a curve in B either: no call
        nc <- sprintf("f%04d", 81:90)
        expect_true(all(cand$added[cand$feature %in% nc]))
        expect_true(all(is.na(r[nc, "ampB"]) & is.na(r[nc, "category"])))
        expect_identical(r[nc, "silentGroup"], rep("A", 10))
        ## the features added by the rule have no part in the noise of the
        ## groups (#56), and the others have their ratio
        added <- !is.na(r$silentGroup)
        expect_true(all(is.na(r$noiseDiff[added])))
        fitted <- !S4Vectors::metadata(r)$filtered & !added
        expect_true(all(is.finite(r$noiseDiff[fitted])))
        ## silent by the ratio, but higher in A: not added
        hi <- cand$feature %in% sprintf("f%04d", 71:80)
        expect_gt(sum(hi), 5)
        expect_true(all(cand$ratio[hi] <= 1 / 32 & !cand$added[hi]))
        ## the test of the level, computed here with edgeR alone
        y <- SummarizedExperiment::assay(se)
        kept <- !S4Vectors::metadata(r)$filtered & is.na(r$silentGroup)
        rows <- kept | rownames(y) %in% cand$feature
        d0 <- edgeR::normLibSizes(edgeR::DGEList(y[kept, ]))
        w <- 2 * pi * se$time / 24
        Xl <- cbind(1, se$group == "B", cos(w), cos(2 * w), sin(w), sin(2 * w))
        lt <- edgeR::glmQLFTest(
            edgeR::glmQLFit(
                edgeR::DGEList(
                    y[rows, ],
                    lib.size = d0$samples$lib.size,
                    norm.factors = d0$samples$norm.factors
                ),
                Xl
            ),
            coef = 2
        )$table
        s <- cand$ratio <= 1 / 32
        lt <- lt[cand$feature[s], ]
        expect_identical(
            cand$added,
            s &
                cand$feature %in%
                    rownames(lt)[
                        stats::p.adjust(lt$PValue, "BH") < 0.05 &
                            (lt$logFC > 0) == (cand$group[s] == "A")
                    ]
        )
        ## the log CPM of an added feature are of its reads as observed
        expect_equal(
            S4Vectors::metadata(r)$logNorm["f0001", ],
            edgeR::cpm(
                edgeR::DGEList(
                    y["f0001", , drop = FALSE],
                    lib.size = d0$samples$lib.size,
                    norm.factors = d0$samples$norm.factors
                ),
                log = TRUE
            )[1, ]
        )
        ## the same features without the rule (an own filter): every
        ## column and the fit of the other features identical
        k <- !S4Vectors::metadata(r)$filtered & is.na(r$silentGroup)
        expect_message(
            r0 <- .silentFit(se, method = m, filter = k),
            class = "jeraSilentGroup"
        )
        expect_false(S4Vectors::metadata(r0)$silentGroup$applied)
        for (v in setdiff(names(r0), "silentGroup")) {
            expect_identical(r[[v]][k], r0[[v]][k], info = v)
        }
        md <- S4Vectors::metadata(r)
        md0 <- S4Vectors::metadata(r0)
        expect_identical(md$coef[k, ], md0$coef[k, ])
        expect_identical(md$vcov[k, , ], md0$vcov[k, , ])
        expect_identical(md$pi0, md0$pi0)
        expect_identical(md$prevalence, md0$prevalence)
        expect_identical(md$outliers, md0$outliers)
        expect_identical(md$bandSelect, md0$bandSelect)
        expect_identical(md$mash$pi, md0$mash$pi)
    }
    ## the other direction of the contrast: loss, A still the silent group
    r <- .silentFit(se, method = "test", contrast = c("B", "A"))
    expect_identical(as.character(r$category[1:60]), rep("loss", 60))
    expect_identical(r$silentGroup[1:60], rep("A", 60))
    expect_true(all(is.na(r$ampB[1:60]) & !is.na(r$ampA[1:60])))
    ## a time a hair below the period is the time of day 0
    se$time <- se$time - 3
    se$time[se$time == 0 & se$rep == 1] <- 24 - 1e-10
    r <- .silentFit(se, method = "test")
    expect_true(S4Vectors::metadata(r)$silentGroup$applied)
    expect_identical(as.character(r$category[1:60]), rep("gain", 60))
})

test_that("the rule of a silent group is not applied where absence is not replicated (#173)", {
    se <- .silentData(rep = 2)
    expect_message(
        r <- .silentFit(se, method = "test"),
        class = "jeraSilentGroup"
    )
    sg <- S4Vectors::metadata(r)$silentGroup
    expect_false(sg$applied)
    expect_match(sg$why, "three samples")
    ## the sparse group is named in the candidates all the same
    i <- sg$candidates$feature %in% sprintf("f%04d", 1:60)
    expect_gt(sum(i), 20)
    expect_true(all(sg$candidates$group[i] == "A"))
    expect_true(all(is.na(r$silentGroup)))
    ## only a group without any read is a gain
    a <- S4Vectors::metadata(r)$filtered[1:60]
    expect_gt(sum(a), 30)
    expect_true(all(is.na(r$category[1:60][a])))
    se <- .silentData()
    se$tree <- paste(se$group, se$rep)
    expect_message(
        r <- .silentFit(se, method = "test", individual = "tree"),
        class = "jeraSilentGroup"
    )
    expect_identical(S4Vectors::metadata(r)$silentGroup$why, "individuals")
    expect_true(all(is.na(r$category[1:60])))
})

test_that(".qvalue reads features outside the family off its q-values", {
    set.seed(3)
    p <- c(runif(200)^2, 0.5, 1e-6, 0, 1)
    fam <- c(rep(TRUE, 200), rep(FALSE, 4))
    q <- .qvalue(p, fam)
    q0 <- .qvalue(p[fam])
    expect_identical(q[fam], as.vector(q0))
    expect_identical(attr(q, "pi0"), attr(q0, "pi0"))
    ## at the p-value of a member, its q-value
    p2 <- c(p[fam], p[17])
    expect_equal(.qvalue(p2, c(fam[1:200], FALSE))[201], q0[17])
    expect_true(all(q[201:204] >= 0 & q[201:204] <= 1))
    ## between members: pi0 m t / #{p <= t}, at t = p
    q3 <- .qvalue(c(0.1, 0.5, 0.2), c(TRUE, TRUE, FALSE))
    expect_equal(q3[3], 0.4 * attr(q3, "pi0"))
    ## the q-value function at 1 is pi0
    expect_equal(q[204], attr(q0, "pi0"))
    expect_lte(q[203], q[202])
})
