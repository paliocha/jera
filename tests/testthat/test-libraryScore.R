## With a curve per individual the library check scores a library around
## the own curve of its individual (#199).

## Counts of 3 + 3 individuals at `times`, no odd library. Every individual
## deviates from its group by a curve (a level, a cosine and a sine
## coefficient, each N(0, sd^2)) that all features share up to a factor of
## random sign and size U(0.5, 1.5): the simulation of #199.
sharedDeviations <- function(
    n = 300,
    sd = 0.25,
    times = seq(0, 22, by = 2),
    seed = 1
) {
    set.seed(seed)
    base <- simulateCurves(n, times = times, nRep = 3L, period = 24)
    tt <- base$time
    g <- base$group
    ind <- factor(paste0(g, rep(1:3, length(tt) / 3L)))
    k <- match(tt, times)
    rd <- SummarizedExperiment::rowData(base)
    eta <- cbind(rd$curveA, rd$curveB)[, k + length(times) * (g == "B")]
    U <- matrix(stats::rnorm(nlevels(ind) * 3L, 0, sd), nlevels(ind))
    gj <- sample(c(-1, 1), n, TRUE) * stats::runif(n, 0.5, 1.5)
    w <- 2 * pi * tt / 24
    dev <- U[as.integer(ind), 1] +
        U[as.integer(ind), 2] * cos(w) +
        U[as.integer(ind), 3] * sin(w)
    eta <- eta + outer(gj, dev)
    y <- matrix(
        stats::rnbinom(length(eta), mu = 2^eta, size = 1 / 0.05),
        n,
        dimnames = dimnames(SummarizedExperiment::assay(base))
    )
    SummarizedExperiment::SummarizedExperiment(
        list(counts = y),
        colData = S4Vectors::DataFrame(
            time = tt,
            group = g,
            individual = ind,
            row.names = colnames(y)
        )
    )
}
## limma takes log2 counts per million
asLogCpm <- function(se) {
    y <- SummarizedExperiment::assay(se)
    SummarizedExperiment::SummarizedExperiment(
        list(expr = log2(t((t(y) + 0.5) / (colSums(y) + 1)) * 1e6)),
        colData = SummarizedExperiment::colData(se)
    )
}
## a fit with its warnings kept
fitKeep <- function(se, engine = "edgeR", ...) {
    w <- character()
    res <- withCallingHandlers(
        suppressMessages(compareCurves(
            if (engine == "limma") asLogCpm(se) else se,
            basis = timeBasis("fourier", K = 2, period = 24),
            method = "test",
            engine = engine,
            ...
        )),
        warning = \(c) {
            w <<- c(w, conditionMessage(c))
            invokeRestart("muffleWarning")
        }
    )
    list(res = res, md = S4Vectors::metadata(res), w = w)
}
## the table of the libraries around the group curves, as before #199
groupScore <- function(md) {
    suppressWarnings(.outlierLibraries(
        list(logNorm = md$logNorm, coef = md$coef),
        md$design
    ))
}
engines <- c("edgeR", "limma", "DESeq2")

test_that("an individual that deviates in all features gives no flagged library", {
    skip_if_not_installed("DESeq2")
    ## (seed 2: around the group curves a library of individual A2 is
    ## flagged, in the three engines)
    se <- sharedDeviations(seed = 2)
    for (e in engines) {
        f <- fitKeep(se, e, individual = "individual")
        o <- f$md$outliers
        expect_identical(o$judged, rep("individual", 72L), info = e)
        expect_identical(o$individual, as.character(se$individual), info = e)
        expect_false(any(o$flagged), info = e)
        expect_false(any(startsWith(f$w, "librar")), info = e)
        ## the individual is named where it belongs
        expect_match(f$w, "^individuals A2.* stand out", all = FALSE, info = e)
        ## around the group curves, as before #199, a library of it is
        ## flagged
        old <- groupScore(f$md)
        expect_identical(
            as.character(se$individual)[old$flagged],
            "A2",
            info = e
        )
        ## without `individual` the score is that around the group curves
        f0 <- fitKeep(se, e)
        o0 <- f0$md$outliers
        expect_identical(o0$judged, rep("group", 72L), info = e)
        expect_true(all(is.na(o0$individual)), info = e)
        expect_identical(o0[1:9], groupScore(f0$md)[1:9], info = e)
    }
})

test_that("a library odd in a minority of features is flagged around the own curves", {
    ## the repro of #131 and #137: library 5 times 4 in 5% of the features
    skip_if_not_installed("DESeq2")
    for (e in engines) {
        f <- fitKeep(.oddLibrary(0.05), e, individual = "individual")
        o <- f$md$outliers
        expect_true(o$flagged[5], info = e)
        ## what is flagged with it is of its individual
        expect_true(
            all(o$individual[o$flagged] == o$individual[5]),
            info = e
        )
        expect_lte(sum(o$flagged), 3L)
        ## the odd library has the largest share of features beyond 3 SD
        expect_identical(which.max(o$tail), 5L, info = e)
    }
})

test_that("individuals with too few samples keep the score around the group curve", {
    ## individual A1 keeps 6 of its 12 times: one residual degree of
    ## freedom around a curve of five coefficients
    se <- sharedDeviations(sd = 0.1)
    se <- se[, !(se$individual == "A1" & se$time %% 4 == 2)]
    f <- fitKeep(se, "limma", individual = "individual")
    o <- f$md$outliers
    a1 <- as.character(se$individual) == "A1"
    expect_identical(o$judged[a1], rep("group", 6L))
    expect_identical(o$judged[!a1], rep("individual", 60L))
    ## these keep the row they have around the group curves
    old <- groupScore(f$md)
    expect_identical(o[a1, 1:9], old[a1, 1:9])
    expect_false(isTRUE(all.equal(o$distance[!a1], old$distance[!a1])))
    ## 6 times for all: no library can be scored around an own curve
    se6 <- sharedDeviations(sd = 0.1, times = seq(0, 20, by = 4))
    f6 <- fitKeep(se6, "limma", individual = "individual")
    expect_identical(f6$md$outliers$judged, rep("group", 36L))
    expect_identical(f6$md$outliers[1:9], groupScore(f6$md)[1:9])
})

test_that("a random level per individual keeps the score around the group curves", {
    se <- sharedDeviations(sd = 0.1)
    f <- fitKeep(
        se,
        "limma",
        individual = "individual",
        individualEffect = "level"
    )
    o <- f$md$outliers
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
    expect_identical(o$judged, rep("group", 72L))
    expect_identical(o$individual, as.character(se$individual))
    expect_identical(o[1:9], groupScore(f$md)[1:9])
})

test_that("residuals around the own curves are those of a fit per individual", {
    set.seed(2)
    tt <- rep(seq(0, 22, by = 2), 4)
    id <- factor(rep(c("a", "b", "c", "d"), each = 12))
    keep <- !(id == "d" & tt > 6)
    tt <- tt[keep]
    id <- id[keep]
    D <- cbind(1, cos(2 * pi * tt / 24), sin(2 * pi * tt / 24))
    L <- matrix(stats::rnorm(5 * length(tt)), 5)
    own <- .ownResiduals(L, D, id, matrix(0, length(tt), 0))
    ## d has 4 samples and 3 coefficients: one residual degree of freedom
    expect_identical(own$judged, id != "d")
    for (i in c("a", "b", "c")) {
        s <- which(id == i)
        q <- qr(D[s, ])
        h <- rowSums(qr.Q(q)^2)
        expect_equal(own$h[s], h)
        expect_equal(
            own$R[, match(s, which(own$judged))],
            sweep(t(qr.resid(q, t(L[, s]))), 2, sqrt(1 - h), "/")
        )
    }
    ## a nuisance column takes degrees of freedom: 7 times and 5
    ## coefficients leave two per individual, a trend shared by the three
    ## individuals takes a third from each, and 1.67 is not two
    t7 <- rep(seq(0, 18, by = 3), 3)
    id7 <- factor(rep(c("a", "b", "c"), each = 7))
    w <- 2 * pi * t7 / 24
    D7 <- cbind(1, cos(w), sin(w), cos(2 * w), sin(2 * w))
    L7 <- matrix(stats::rnorm(5 * 21), 5)
    expect_true(all(.ownResiduals(L7, D7, id7, matrix(0, 21, 0))$judged))
    tr <- .ownResiduals(
        L7,
        D7,
        id7,
        cbind(trend = rep(1:7, 3) + rep(0:2, each = 7))
    )
    expect_equal(sum(1 - tr$h), 21 - 16)
    expect_false(any(tr$judged))
    ## a batch within one individual takes one from it alone
    b <- .ownResiduals(
        L7,
        D7,
        id7,
        cbind(batch = as.numeric(seq_len(21) %in% c(1, 3)))
    )
    expect_identical(b$judged, id7 != "a")
})

test_that("the warning names an individual that holds most flagged libraries", {
    lib <- paste0("s", 1:20)
    ind <- rep(c("A1", "A2", "B1", "B2"), each = 5)
    tl <- rep(0.003, 20)
    med <- rep(0.003, 20)
    warns <- function(
        flag,
        tFlag = integer(0),
        who = ind,
        judged = rep("individual", 20),
        curves = TRUE
    ) {
        w <- character()
        withCallingHandlers(
            .outlierWarn(lib, flag, tFlag, tl, 2, med, who, judged, curves),
            warning = \(c) {
                w <<- c(w, conditionMessage(c))
                invokeRestart("muffleWarning")
            }
        )
        w
    }
    ## two of three flagged libraries are of A2: judged around its own
    ## curve, an odd library pulls the curve
    expect_match(
        warns(c(6L, 11L), 7L),
        "2 of the 3 flagged libraries are of individual A2: an odd library pulls",
        all = FALSE
    )
    ## judged around the group curve: the individual may deviate as a
    ## whole; the table of individuals is named only when the fit has it
    grp <- rep("group", 20)
    expect_match(
        warns(6:7, judged = grp),
        "deviate from its group as a whole.*outlierIndividuals",
        all = FALSE
    )
    w <- warns(6:7, judged = grp, curves = FALSE)
    expect_match(w, "deviate from its group as a whole", all = FALSE)
    expect_false(any(grepl("outlierIndividuals", w, fixed = TRUE)))
    ## more than a fifth of the libraries: a shared factor, no individual
    w <- warns(6:10)
    expect_match(w, "stand out together")
    expect_length(w, 1L)
    ## one library, or libraries of different individuals: no such warning
    named <- function(w) any(grepl("of individual", w, fixed = TRUE))
    expect_false(named(warns(6L)))
    expect_false(named(warns(c(1L, 6L))))
    expect_false(named(warns(c(1L, 2L, 6L, 11L))))
    ## without `individual` no individual is known
    expect_false(named(warns(6:7, who = rep(NA_character_, 20))))
})

test_that("with method = \"mash\" the odd features of a library come from its own score", {
    w <- character()
    res <- withCallingHandlers(
        suppressMessages(compareCurves(
            .oddLibrary(0.05),
            basis = timeBasis("fourier", K = 2, period = 24),
            individual = "individual",
            method = "mash"
        )),
        warning = \(c) {
            w <<- c(w, conditionMessage(c))
            invokeRestart("muffleWarning")
        }
    )
    o <- S4Vectors::metadata(res)$outliers
    expect_true(o$flagged[5])
    expect_identical(unique(o$judged), "individual")
    ## the features beyond 3 SD around the own curves, of 2,000
    expect_equal(o$odd[o$flagged], (o$tail * 2000)[o$flagged])
    expect_true(all(is.na(o$odd[!o$flagged])))
    ## the flagged libraries are of the individual of the odd one, and the
    ## warning says so
    expect_identical(unique(o$individual[o$flagged]), "A2")
    expect_match(
        w,
        "flagged libraries are of individual A2: an odd library",
        all = FALSE
    )
})
