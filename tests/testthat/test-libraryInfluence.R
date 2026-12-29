## The weights of the mixtures that decide on a difference are kept
## (metadata(res)$mash$piDecide), and the table of outlying libraries says
## what a flagged library does to the calls (#139, the last part of #131).

## A fit, and what compareCurves() hands to the report of a flagged library
## (dw) and to each pass of the mixtures (the rows left out of the weights).
.withDecide <- function(fit) {
    dw <- NULL
    left <- list()
    report <- jera:::.libraryInfluence
    without <- jera:::.ccWithout
    testthat::local_mocked_bindings(
        .libraryInfluence = function(o, dw, tt, g, nthreads = 1L) {
            dw <<- dw
            report(o, dw, tt, g, nthreads)
        },
        .ccWithout = function(dw, rows, nthreads = 1L) {
            left <<- c(left, list(rows))
            without(dw, rows, nthreads)
        },
        .package = "jera"
    )
    res <- suppressWarnings(suppressMessages(fit()))
    list(res = res, dw = dw, rows = left)
}

test_that("mixture weights fitted without some features: .mixFit(fitRows = )", {
    set.seed(139)
    J <- 400L
    R <- 2L
    V <- array(rep(diag(R) * 0.04, J), c(R, R, J))
    Z <- matrix(rnorm(J * R, 0, 0.2), J)
    Z[1:60, ] <- Z[1:60, ] + matrix(rnorm(60 * R, 0, 1), 60)
    rownames(Z) <- paste0("f", seq_len(J))
    Ul <- list(any = diag(R), first = diag(c(1, 0)))
    all <- jera:::.mixFit(Z, V, Ul)
    ## every feature takes part: the fit as it is
    expect_identical(jera:::.mixFit(Z, V, Ul, fitRows = rep(TRUE, J)), all)
    ## the features with the largest and the smallest statistic stay in, so
    ## the grid of scales is that of all features
    z2 <- rowSums(Z^2)
    out <- setdiff(61:160, c(which.max(z2), which.min(z2)))
    fr <- !(seq_len(J) %in% out)
    part <- jera:::.mixFit(Z, V, Ul, fitRows = fr)
    sub <- jera:::.mixFit(Z[fr, ], V[,, fr], Ul)
    expect_identical(dim(part$U), dim(sub$U))
    expect_equal(part$U, sub$U, tolerance = 1e-12)
    ## the weights are those of the features that take part
    expect_equal(part$pi, sub$pi, tolerance = 1e-10)
    expect_false(isTRUE(all.equal(part$pi, all$pi, tolerance = 1e-4)))
    ## these features have the posterior of their own fit, and the others
    ## are judged with the same weights: their likelihoods times the weights
    expect_equal(part$lfdr[fr], sub$lfdr, tolerance = 1e-10)
    ll <- jera:::.mixLoglik(Z[out, ], V[,, out], part$U, 1L)
    w <- exp(ll - apply(ll, 1, max)) * rep(part$pi, each = length(out))
    expect_equal(part$lfdr[out], w[, 1] / rowSums(w), tolerance = 1e-10)
    expect_identical(rownames(part$posteriorMean), rownames(Z))
    ## no feature left: all take part, the fit says so, and its weights
    ## by class are NA (they are not weights without these features)
    none <- jera:::.mixFit(Z, V, Ul, fitRows = rep(FALSE, J))
    expect_true(none$noFit)
    expect_identical(none[names(all)], all)
    expect_null(all$noFit)
    expect_identical(
        jera:::.piClasses(none, Ul),
        c(null = NA_real_, any = NA_real_, first = NA_real_)
    )
    expect_equal(sum(jera:::.piClasses(part, Ul)), 1, tolerance = 1e-12)
    ## a feature outside the fit, far from every component with weight:
    ## the others are all null, so it is judged null, not left without a
    ## probability (its likelihoods relative to its best component are 0)
    Z0 <- matrix(0, 201L, 2L, dimnames = list(paste0("f", 1:201), NULL))
    Z0[201L, 1L] <- 50
    V0 <- array(rep(diag(2), 201L), c(2L, 2L, 201L))
    far <- jera:::.mixFit(
        Z0,
        V0,
        list(any = diag(2)),
        fitRows = seq_len(201L) < 201L
    )
    expect_identical(far$lfdr, rep(1, 201L))
})

test_that("the decision is shared among the categories, also for one feature", {
    lev <- c("arrhythmic", "same", "gain", "loss", "change")
    prob <- matrix(
        c(0.1, 0.3, 0.3, 0.2, 0.1, 0, 0, 0.5, 0.5, 0),
        2,
        5,
        byrow = TRUE,
        dimnames = list(c("f1", "f2"), lev)
    )
    p <- jera:::.shareProb(prob, c(0.8, 0.4))
    expect_identical(dimnames(p), dimnames(prob))
    ## arrhythmic and same share the probability of no difference in the
    ## proportions of the joint fit (evenly where it gives them none), and
    ## gain, loss and change the rest
    expect_equal(
        unname(p[1, ]),
        c(0.2, 0.6, 0.1, 0.2 / 3, 0.1 / 3),
        tolerance = 1e-12
    )
    expect_equal(unname(p[2, ]), c(0.2, 0.2, 0.3, 0.3, 0), tolerance = 1e-12)
    ## one feature: a matrix of one row, not a vector (#198)
    p1 <- jera:::.shareProb(prob[1, , drop = FALSE], 0.8)
    expect_identical(dim(p1), c(1L, 5L))
    expect_equal(p1[1, ], p[1, ], tolerance = 1e-12)
    expect_equal(sum(p1), 1, tolerance = 1e-12)
})

test_that("metadata()$mash$piDecide holds the weights of the deciding mixtures", {
    set.seed(11)
    se <- simulateCurves(600)
    res <- suppressMessages(compareCurves(se))
    m <- S4Vectors::metadata(res)$mash
    expect_identical(names(m)[1:2], c("pi", "piDecide"))
    pd <- m$piDecide
    expect_identical(names(pd), c("contrast", "rhythmic", "arrhythmic"))
    for (w in pd) {
        expect_identical(names(w)[1:2], c("null", "class1"))
        expect_true(all(c("amplitude", "phase") %in% names(pd$rhythmic)))
        expect_equal(sum(w), 1, tolerance = 1e-8)
        expect_true(all(w >= 0))
    }
    expect_false(any(c("amplitude", "phase") %in% names(pd$contrast)))
    ## half the simulated features are arrhythmic in both groups and three
    ## in ten differ: the stratum without a shared rhythm holds few
    ## differences that its mixture can see, the rhythmic one many
    expect_gt(pd$arrhythmic[["null"]], 0.8)
    expect_lt(pd$rhythmic[["null"]], pd$arrhythmic[["null"]])
    ## no differences in the data: null weights near 1 in every mixture
    set.seed(12)
    se0 <- simulateCurves(
        600,
        prop = c(
            arrhythmic = 0.5,
            unchanged = 0.5,
            change = 0,
            gain = 0,
            loss = 0
        )
    )
    pd0 <- S4Vectors::metadata(suppressMessages(compareCurves(
        se0
    )))$mash$piDecide
    for (w in pd0) {
        expect_gt(w[["null"]], 0.95)
    }
    expect_gt(pd0$rhythmic[["null"]], pd$rhythmic[["null"]] + 0.2)
    ## fewer than 50 features in a stratum: one mixture of all features
    ## decides it, and the stratum holds its weights
    few <- suppressMessages(compareCurves(se[1:60, ], filter = FALSE))
    pf <- S4Vectors::metadata(few)$mash$piDecide
    expect_identical(pf$rhythmic, pf$arrhythmic)
    expect_equal(sum(pf$rhythmic), 1, tolerance = 1e-8)
    expect_true("amplitude" %in% names(pf$rhythmic))
    ## two harmonics: a class per harmonic, and in the strata amplitude and
    ## phase of each
    k2 <- suppressMessages(compareCurves(
        se[1:300, ],
        basis = timeBasis(K = 2),
        filter = FALSE
    ))
    p2 <- S4Vectors::metadata(k2)$mash$piDecide
    expect_true(all(c("harmonic1", "harmonic2") %in% names(p2$contrast)))
    expect_true(all(
        c(
            "harmonic1",
            "harmonic2",
            "amplitude",
            "phase",
            "amplitude1",
            "amplitude2",
            "phase1",
            "phase2"
        ) %in%
            names(p2$rhythmic)
    ))
    ## two periods: the harmonics are those of each period and carry it
    ## in their names (#203). Features 1 to 20 shift the phase of the
    ## tidal component, and the mixtures put their weight there
    set.seed(8)
    tt <- rep(seq(0, 239, by = 3), each = 4)
    g <- rep(c("A", "A", "B", "B"), length.out = length(tt))
    y <- t(vapply(
        seq_len(100),
        \(i) {
            5 +
                cos(2 * pi * (tt - i) / 24) +
                cos(2 * pi * (tt - i - 3 * (g == "B" & i <= 20)) / 12.42) +
                rnorm(length(tt), 0, 0.4)
        },
        numeric(length(tt))
    ))
    two2 <- .withDecide(\() {
        compareCurves(
            SummarizedExperiment::SummarizedExperiment(
                list(expr = y),
                colData = S4Vectors::DataFrame(time = tt, group = g)
            ),
            engine = "limma",
            basis = timeBasis("fourier", K = c(1, 1), period = c(24, 12.42))
        )
    })
    two <- two2$res
    pt <- S4Vectors::metadata(two)$mash$piDecide
    hp <- c("1_24", "1_12.42")
    expect_true(all(paste0("harmonic", hp) %in% names(pt$contrast)))
    expect_true(all(
        c(
            paste0("harmonic", hp),
            "amplitude",
            "phase",
            paste0("amplitude", hp),
            paste0("phase", hp)
        ) %in%
            names(pt$rhythmic)
    ))
    for (w in Filter(Negate(is.null), pt)) {
        expect_identical(names(w)[1:2], c("null", "class1"))
        expect_equal(sum(w), 1, tolerance = 1e-8)
    }
    expect_gt(pt$contrast[["harmonic1_12.42"]], 0.15)
    expect_gt(pt$rhythmic[["phase1_12.42"]], 0.15)
    expect_lt(pt$rhythmic[["phase1_24"]] + pt$rhythmic[["amplitude1_24"]], 0.02)
    ## and the same names from a pass of the mixtures
    expect_identical(jera:::.ccWithout(two2$dw, integer(0))$piDecide, pt)
    ## a basis that is not Fourier: the mixture on the change decides alone
    bs <- suppressWarnings(suppressMessages(compareCurves(
        se[1:200, ],
        basis = timeBasis("pbspline", df = 5),
        filter = FALSE
    )))
    pb <- S4Vectors::metadata(bs)$mash$piDecide
    expect_identical(names(pb), c("contrast", "rhythmic", "arrhythmic"))
    expect_null(pb$rhythmic)
    expect_null(pb$arrhythmic)
    expect_equal(sum(pb$contrast), 1, tolerance = 1e-8)
})

## Design 25 of the prototype of #138 (jera-analysis,
## prototypes/odd_library/sim.R), seed 1: 2,000 features of which 2% change,
## six times, three individuals per group with a curve of their own in every
## feature. Library 5 (individual A2 at 4 h) is one of two of its group at
## its time (library 6 is left out) and is high by 2 log2 in 5% of the
## features. `odd = FALSE`: the data before the library was made odd.
.oddLibraryDesign <- function(odd = TRUE) {
    set.seed(12001)
    n <- 2000L
    times <- seq(0, 20, 4)
    base <- simulateCurves(
        n,
        times = times,
        nRep = 3L,
        period = 24,
        prop = c(
            arrhythmic = 0.1,
            unchanged = 0.88,
            change = 0.02,
            gain = 0,
            loss = 0
        )
    )
    rd <- SummarizedExperiment::rowData(base)
    tt <- base$time
    g <- base$group
    ind <- factor(paste0(g, rep(1:3, length(tt) / 3L)))
    ii <- as.integer(ind)
    eta <- cbind(rd$curveA, rd$curveB)[,
        match(tt, times) + length(times) * (g == "B")
    ]
    u <- array(
        stats::rnorm(n * nlevels(ind) * 3L, 0, 0.1),
        c(n, nlevels(ind), 3L)
    )
    w <- 2 * pi * tt / 24
    eta <- eta +
        u[, ii, 1] +
        u[, ii, 2] * rep(cos(w), each = n) +
        u[, ii, 3] * rep(sin(w), each = n)
    y <- matrix(
        stats::rnbinom(length(eta), mu = 2^eta, size = 20),
        n,
        dimnames = dimnames(SummarizedExperiment::assay(base))
    )
    hit <- sample(n)[seq_len(0.05 * n)]
    high <- stats::rnbinom(n, mu = 2^(eta[, 5L] + 2), size = 20)
    if (odd) {
        y[hit, 5L] <- high[hit]
    }
    se <- SummarizedExperiment::SummarizedExperiment(
        list(counts = y[, -6L]),
        colData = S4Vectors::DataFrame(
            time = tt,
            group = g,
            individual = ind,
            row.names = colnames(y)
        )[-6L, ]
    )
    list(se = se, differ = rd$truth %in% c("change", "gain", "loss"), hit = hit)
}

test_that("a flagged library: the false calls it adds, and what the table says", {
    isCall <- \(res) res$category %in% c("gain", "loss", "change")
    fitIt <- \(se) {
        suppressWarnings(suppressMessages(compareCurves(
            se,
            basis = timeBasis("fourier", K = 2, period = 24),
            individual = "individual"
        )))
    }
    d <- .oddLibraryDesign()
    res <- fitIt(d$se)
    before <- fitIt(.oddLibraryDesign(odd = FALSE)$se)
    ## the rise of the false calls (#131): 11 with the odd library, 2 before
    ## (R 4.6, macOS arm64), and most of the new ones are odd features
    false <- sum(isCall(res) & !d$differ)
    expect_gte(false, sum(isCall(before) & !d$differ) + 4)
    expect_gte(sum(isCall(res) & !d$differ & seq_along(d$differ) %in% d$hit), 5)
    ## the library and the other one of its cell are flagged, and no other
    o <- S4Vectors::metadata(res)$outliers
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
            "judged",
            "odd",
            "calls",
            "callsLost",
            "nullContrast",
            "nullRhythmic",
            "nullArrhythmic"
        )
    )
    fl <- which(o$flagged)
    expect_identical(o$library[fl], c("s4", "s5"))
    expect_true(all(d$se$time[fl] == 4 & d$se$group[fl] == "A"))
    ## the report: only for the flagged, the same for the libraries of a cell
    new <- c(
        "odd",
        "calls",
        "callsLost",
        "nullContrast",
        "nullRhythmic",
        "nullArrhythmic"
    )
    expect_true(all(is.na(o[-fl, new])))
    expect_false(anyNA(o[fl, new]))
    expect_identical(nrow(unique(o[fl, new])), 1L)
    r <- o[fl[1], ]
    ## about half the odd features lie beyond 3 SD in the library
    expect_gt(r$odd, 40)
    expect_lt(r$odd, 200)
    ## without them in the weights the mixtures see fewer differences, and
    ## calls of the fit are no calls (5 of 48; all five are false calls)
    pd <- S4Vectors::metadata(res)$mash$piDecide
    expect_gt(r$nullRhythmic, pd$rhythmic[["null"]] + 0.003)
    expect_gt(r$nullContrast, pd$contrast[["null"]] + 0.003)
    expect_gte(r$callsLost, 3)
    expect_lte(r$calls, sum(isCall(res)) - 3)
    expect_gte(r$calls, sum(isCall(res)) - r$callsLost)
    ## nearer to the fit of the data before: fewer calls than the fit, not
    ## fewer than the true differences found
    expect_gte(r$calls, sum(isCall(res) & d$differ))
    ## no flag, no report, and the weights of a fit as before
    ob <- S4Vectors::metadata(before)$outliers
    expect_false(any(ob$flagged))
    expect_true(all(is.na(ob[, new])))
    expect_identical(names(ob), names(o))
})

test_that("the report: libraries of a cell together, lost and gained calls", {
    n <- 30L
    o <- data.frame(
        library = paste0("s", seq_len(n)),
        flagged = seq_len(n) %in% c(2L, 3L, 11L, 15L, 16L)
    )
    ## libraries 2 and 3 are of one group and time, and their odd features
    ## overlap in part; library 11 is flagged without an odd feature;
    ## libraries 15 and 16 are of one time and of two groups
    attr(o, "odd") <- list(
        `2` = 1:4,
        `3` = 3:6,
        `11` = integer(0),
        `15` = 9:10,
        `16` = 11:12
    )
    tt <- replace(seq_len(n), c(3L, 16L), c(2L, 15L))
    g <- factor(replace(rep("A", n), 16L, "B"))
    base <- factor(
        rep(c("change", "unchanged"), c(6, 6)),
        c("arrhythmic", "unchanged", "change", "gain", "loss")
    )
    dw <- list(
        category = base,
        decided = !(seq_len(12) %in% c(6L, 12L)),
        piDecide = list(
            contrast = c(null = 0.7, class1 = 0.3),
            rhythmic = NULL,
            arrhythmic = c(null = 0.95, class1 = 0.05)
        )
    )
    asked <- list()
    testthat::local_mocked_bindings(
        .ccWithout = function(dw, rows, nthreads) {
            asked[[length(asked) + 1L]] <<- rows
            cat <- dw$category
            if (identical(rows, 1:6)) {
                ## three calls lost, two gained, one lost outside the decision
                cat[c(1:3, 6L)] <- "unchanged"
                cat[7:8] <- "gain"
            }
            list(
                category = cat,
                piDecide = list(
                    contrast = c(null = 0.8, class1 = 0.2),
                    rhythmic = NULL,
                    arrhythmic = c(null = NA_real_, class1 = NA_real_)
                )
            )
        },
        .package = "jera"
    )
    r <- jera:::.libraryInfluence(o, dw, tt, g)
    ## one pass per cell with odd features, on the union of the cell
    expect_identical(
        asked[order(vapply(asked, min, 1L))],
        list(1:6, 9:10, 11:12)
    )
    new <- c(
        "odd",
        "calls",
        "callsLost",
        "nullContrast",
        "nullRhythmic",
        "nullArrhythmic"
    )
    expect_true(all(is.na(r[!o$flagged, new])))
    expect_identical(r$odd[c(2, 3, 11, 15, 16)], c(6L, 6L, 0L, 2L, 2L))
    ## five calls are decided by the mixtures in the fit; in the cell of 2
    ## and 3 three of them are lost and two others gained
    expect_identical(r$callsLost[c(2, 3, 11, 15)], c(3L, 3L, 0L, 0L))
    expect_identical(r$calls[c(2, 3, 11, 15)], c(4L, 4L, 5L, 5L))
    expect_identical(r$nullContrast[c(2, 3, 11, 15)], c(0.8, 0.8, 0.7, 0.8))
    expect_true(all(is.na(r$nullRhythmic)))
    expect_identical(r$nullArrhythmic[c(2, 3, 11, 15)], c(NA, NA, 0.95, NA))
})

test_that("the calls again: passengers and features without a decision", {
    ## counts in which 40 features are silent in group A (passengers of the
    ## fit, #173) and 10 have no read in group B (no curve of B, so no
    ## decision of the mixtures)
    set.seed(139)
    n <- 400L
    cd <- expand.grid(rep = 1:4, time = seq(3, 23, 4), group = c("A", "B"))
    cd$group <- factor(cd$group)
    ph <- runif(n, 0, 24)
    amp <- runif(n, 0, 1.5)
    shift <- ifelse(seq_len(n) > 350L, 6, 0)
    mu <- 2^(runif(n, 4, 10) +
        amp *
            cos(
                2 *
                    pi *
                    (outer(-ph, cd$time, "+") - outer(shift, cd$group == "B")) /
                    24
            ))
    mu[1:40, cd$group == "A"] <- 0.2
    mu[41:50, cd$group == "B"] <- 0
    y <- matrix(
        stats::rnbinom(length(mu), mu = mu, size = 10),
        n,
        dimnames = list(sprintf("f%03d", seq_len(n)), NULL)
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        list(counts = y),
        colData = S4Vectors::DataFrame(cd)
    )
    ## the data of the report, as compareCurves() hands them over
    wd <- .withDecide(\() compareCurves(se))
    res <- wd$res
    dw <- wd$dw
    expect_length(wd$rows, 0L)
    expect_false(is.null(dw))
    ## the fitted features (the filter drops some), in the order of the fit
    res <- res[dw$rn, ]
    expect_gt(sum(!dw$family), 10L)
    expect_gt(sum(dw$ne), 5L)
    expect_identical(unname(dw$decided), !is.na(res$pSame))
    expect_false(any(dw$decided[dw$ne | !dw$family]))
    ## with every feature in the weights the calls are those of the fit:
    ## of the table for the features that the mixtures decide (the others
    ## get their category afterwards, from the rhythm tests), and of the
    ## step itself for all
    all <- jera:::.ccWithout(dw, integer(0))
    expect_identical(all$category, dw$category)
    expect_identical(all$category[dw$decided], res$category[dw$decided])
    expect_identical(all$piDecide, S4Vectors::metadata(res)$mash$piDecide)
    ## without the features that differ in the weights, fewer of them are
    ## called; the rows are those of the family
    rows <- which(dw$rn[dw$family] %in% sprintf("f%03d", 351:400))
    expect_gt(length(rows), 45L)
    part <- jera:::.ccWithout(dw, rows)
    expect_length(part$category, nrow(res))
    expect_identical(part$category[!dw$decided], dw$category[!dw$decided])
    isCall <- \(x) x %in% c("gain", "loss", "change")
    expect_lt(
        sum(isCall(part$category) & dw$decided),
        sum(isCall(res$category) & dw$decided)
    )
    expect_gt(part$piDecide$contrast[["null"]], all$piDecide$contrast[["null"]])
    ## a library that is high in 40 of the features: it is flagged, and the
    ## features left out of the weights are these, by their rows in the
    ## family (the passengers come first in the fit, so rows of the whole
    ## fit would name other features)
    hit <- seq(60L, 340L, length.out = 40L)
    y[hit, 6L] <- y[hit, 6L] * 8L + 50L
    SummarizedExperiment::assay(se) <- y
    wo <- .withDecide(\() compareCurves(se))
    o <- S4Vectors::metadata(wo$res)$outliers
    expect_true(o$flagged[6L])
    expect_length(wo$rows, 1L)
    left <- wo$dw$rn[wo$dw$family][wo$rows[[1L]]]
    expect_gt(mean(left %in% rownames(y)[hit]), 0.8)
    expect_gt(mean(rownames(y)[hit] %in% left), 0.8)
    expect_identical(o$odd[6L], length(left))
    expect_false(anyNA(o[6L, c("calls", "callsLost", "nullContrast")]))
})

test_that("the report of a flagged library: when there is none", {
    o <- data.frame(
        library = paste0("s", 1:10),
        flagged = rep(c(TRUE, FALSE), c(3, 7))
    )
    attr(o, "odd") <- list(`1` = 1:3, `2` = 2:4, `3` = 5L)
    ## more than a fifth of the libraries flagged: a shared factor, and no
    ## pass of the mixtures (dw is not touched)
    r <- jera:::.libraryInfluence(o, NULL, rep(0, 10), factor(rep("A", 10)))
    new <- c(
        "odd",
        "calls",
        "callsLost",
        "nullContrast",
        "nullRhythmic",
        "nullArrhythmic"
    )
    expect_identical(names(r), c("library", "flagged", new))
    expect_true(all(is.na(r[, new])))
    expect_type(r$odd, "integer")
    expect_type(r$nullContrast, "double")
    ## method = "test" has no mixtures and no such columns
    set.seed(5)
    res <- suppressWarnings(suppressMessages(compareCurves(
        simulateCurves(200),
        method = "test"
    )))
    expect_false(any(new %in% names(S4Vectors::metadata(res)$outliers)))
    expect_null(S4Vectors::metadata(res)$mash)
})
