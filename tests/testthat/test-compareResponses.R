## Two experiments (e.g. species) x two conditions: the response B - A is a
## 6 h advance in both, except for `int` features, whose response in the
## second experiment is no shift.
simResponses <- function(n = 600, fI = 0.15, nRep = 3, times = seq(0, 20, 4)) {
    amp <- stats::runif(n, 0.6, 1.2)
    ph <- stats::runif(n, 0, 24)
    lev <- stats::runif(n, 6, 9)
    int <- stats::runif(n) < fI
    tt <- rep(rep(times, each = nRep), 2)
    g <- factor(rep(c("A", "B"), each = length(times) * nRep))
    mk <- function(e) {
        phB <- ph - 6 + ifelse(e == 2 & int, 6, 0)
        P <- cbind(ph, phB)[, as.integer(g)]
        eta <- lev + amp * cos(2 * pi * (rep(tt, each = n) - P) / 24)
        y <- matrix(
            stats::rnbinom(length(eta), mu = 2^eta, size = 20),
            n,
            dimnames = list(
                paste0("f", seq_len(n)),
                paste0(e, "_", seq_along(tt))
            )
        )
        SummarizedExperiment::SummarizedExperiment(
            list(counts = y),
            colData = S4Vectors::DataFrame(time = tt, group = g)
        )
    }
    list(e1 = mk(1), e2 = mk(2), int = int)
}

test_that("compareResponses finds features whose response differs between two fits", {
    set.seed(4)
    d <- simResponses()
    b <- timeBasis("fourier", K = 1, period = 24)
    for (m in c("test", "mash")) {
        r1 <- suppressWarnings(compareCurves(d$e1, method = m, basis = b))
        r2 <- suppressWarnings(compareCurves(d$e2, method = m, basis = b))
        ri <- compareResponses(r1, c("A", "B", "A", "B"), res2 = r2, method = m)
        expect_equal(rownames(ri), rownames(r1))
        expect_true(all(
            c("l2Interaction", "qInteraction", "differs") %in% colnames(ri)
        ))
        expect_gte(sum(ri$differs & d$int), 0.6 * sum(d$int))
        expect_lte(sum(ri$differs & !d$int), 0.1 * sum(ri$differs))
    }
    ## mash: qInteraction is not below the running mean of the lfdr (the
    ## plug-in FDR of null draws bounds it from below)
    expect_true(all(ri$qInteraction >= .lfdrQ(ri$lfdr), na.rm = TRUE))
    ## the same response in both: an experiment against itself gives no calls
    r1 <- suppressWarnings(compareCurves(d$e1, method = "test", basis = b))
    ri <- compareResponses(r1, c("A", "B", "A", "B"), res2 = r1)
    expect_true(all(ri$pInteraction > 0.999 | is.na(ri$pInteraction)))
})

test_that("compareResponses works within one fit and with a shared reference", {
    set.seed(5)
    d <- simResponses()
    cd <- rbind(
        SummarizedExperiment::colData(d$e1),
        SummarizedExperiment::colData(d$e2)
    )
    cd$group <- factor(
        paste0(cd$group, rep(1:2, each = ncol(d$e1))),
        c("A1", "B1", "A2", "B2")
    )
    se <- SummarizedExperiment::SummarizedExperiment(
        list(
            counts = cbind(
                SummarizedExperiment::assay(d$e1),
                SummarizedExperiment::assay(d$e2)
            )
        ),
        colData = cd
    )
    r <- suppressWarnings(compareCurves(
        se,
        method = "test",
        basis = timeBasis("fourier", K = 1, period = 24)
    ))
    ri <- compareResponses(r, c("A1", "B1", "A2", "B2"))
    expect_gte(sum(ri$differs & d$int), 0.6 * sum(d$int))
    expect_lte(sum(ri$differs & !d$int), 0.1 * sum(ri$differs))
    ## a shared reference merges the repeated level
    rs <- compareResponses(r, c("A1", "B1", "A1", "B2"))
    expect_equal(unname(S4Vectors::metadata(rs)$weights), c(0, 1, -1))
    expect_error(compareResponses(r, c("A1", "B1", "A1", "B1")), "zero")
    expect_error(
        compareResponses(r, c("A1", "B1", "A1", "X")),
        "not in the fit"
    )
})

test_that("mash: a shared reference without counts does not hide the contrast", {
    set.seed(3)
    tm <- seq(0, 20, by = 4)
    s <- simulateCurves(150, times = tm, nRep = 4)
    sC <- simulateCurves(150, times = tm, nRep = 4)
    sC <- sC[, sC$group == "B"]
    y <- cbind(
        SummarizedExperiment::assay(s),
        SummarizedExperiment::assay(sC)
    )
    colnames(y) <- paste0("s", seq_len(ncol(y)))
    g <- c(as.character(s$group), rep("C", ncol(sC)))
    y[1:3, g == "A"] <- 0L
    y[4:6, g == "B"] <- 0L
    y[7:9, g == "C"] <- 0L
    se <- SummarizedExperiment::SummarizedExperiment(
        list(counts = y),
        colData = S4Vectors::DataFrame(time = c(s$time, sC$time), group = g)
    )
    res <- compareCurves(se, method = "test")
    int <- c("lfdr", "qInteraction", "l2Interaction")
    ## (B - A) - (C - A) is B - C: A has weight zero
    cr <- compareResponses(res, c("A", "B", "A", "C"), method = "mash")
    expect_identical(unname(S4Vectors::metadata(cr)$weights), c(0, 1, -1))
    tab <- as.matrix(as.data.frame(cr[, int]))
    expect_false(anyNA(tab[-(4:9), ]))
    expect_true(all(is.na(tab[4:9, ])))
    expect_false(any(cr$differs[4:9]))
    ## (B - A) - (B - C) is C - A: now B cancels
    cr <- compareResponses(res, c("A", "B", "C", "B"), method = "mash")
    tab <- as.matrix(as.data.frame(cr[, int]))
    expect_false(anyNA(tab[-c(1:3, 7:9), ]))
    expect_true(all(is.na(tab[c(1:3, 7:9), ])))
})

test_that("compareResponses: differs needs a curve of the contrast of at least ampCutoff", {
    set.seed(6)
    d <- simResponses(n = 150, fI = 0.4)
    b <- timeBasis("fourier", K = 1, period = 24)
    r1 <- suppressWarnings(compareCurves(d$e1, method = "test", basis = b))
    r2 <- suppressWarnings(compareCurves(d$e2, method = "test", basis = b))
    ## half the range of every fitted curve on the grid of 100 times
    tg <- seq(0, 24, length.out = 101)[-101]
    amp <- \(r) {
        cv <- curveValues(r, tg)$curve
        vapply(
            c("A", "B"),
            \(g) {
                y <- matrix(cv[, g], length(tg))
                vapply(seq_len(ncol(y)), \(j) diff(range(y[, j])) / 2, 0)
            },
            numeric(nrow(r))
        )
    }
    a1 <- amp(r1)
    a2 <- amp(r2)
    largest <- pmax(a1[, 1], a1[, 2], a2[, 1], a2[, 2])
    ## a cut between two features, so that rounding plays no part
    cut <- mean(sort(largest)[75:76])
    ri <- compareResponses(
        r1,
        c("A", "B", "A", "B"),
        res2 = r2,
        ampCutoff = cut
    )
    sig <- ri$qInteraction < 0.05
    expect_identical(ri$differs, (sig & largest >= cut) %in% TRUE)
    ## the cut has teeth: a difference of smaller curves is not called
    expect_gt(sum(sig & largest < cut, na.rm = TRUE), 0)
    expect_gt(sum(ri$differs), 0)
})
