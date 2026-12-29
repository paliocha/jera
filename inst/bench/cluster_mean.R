# The mean curve of a cluster of clusterCurves() against a known truth: its
# size, its error and the coverage of its two bands (issue #194).
# Rscript inst/bench/cluster_mean.R [simulations] [out.rds] [engine] [ref.rds]
#   default: 60 simulations with 3 and with 6 individuals per group, no
#   file, edgeR. ref.rds: the file of another build of jera, for the error
#   relative to it. One thread (OMP_NUM_THREADS=1); 60 simulations take
#   about 3 minutes with edgeR, 1 with limma and 12 with DESeq2.
#
# The data are those of cluster_band.R, arm "independent", with one
# change: no feature of the background differs between the groups. 12
# times (0 to 44 h by 4), two groups, n individuals per group sampled at
# every time, 2,000 features. The set (500): level U(5, 10), a cosine of
# amplitude U(0.5, 1.5) and a phase U(0, 24) in both groups, and in group B
# in addition g_j c(t), c(t) = 0.5 cos(2 pi (t - 10) / 24), g_j U(0.5,
# 1.5). The mirror (500): the same with -g_j c(t), so that the differences
# of the two sets balance and the reference of the normalisation stays in
# place. The truth is the mean curve of the population that the features
# of a set are drawn from: c(t) for the difference curve of the set, -c(t)
# for the mirror, and 0 for the centred curve of group A (phases uniform
# over the day). The mean over the 500 features that were drawn differs
# from it (the mean gain by 0.013, a group's curve by 0.03 at a time, as
# standard deviations); the bands hold the spread of the true curves of
# the cluster and are compared with the truth of the population, and the
# error of a group's curve is mostly that draw. Every individual has a
# deviation (a level, a cosine and a sine coefficient, each N(0, 0.25^2))
# in every feature, drawn per feature. Negative binomial counts,
# dispersion 0.05. The background (1,000): simulateCurves(individualSD =
# 0.25) with half of the features arrhythmic and half with the same rhythm
# in both groups.
#
# Why the background has no differences. A curve of jera is relative to
# the reference of the library-size normalisation, the bulk of the
# features. With its default proportions simulateCurves() gives 30% of the
# features a difference between the groups; their mean difference is a
# curve that is not 0 in a finite background, the normalisation takes it
# out of every curve, and the truth above, which is on the absolute scale,
# is then not what is estimated (72 to 89% of the error that the features
# of a cluster share was that in the prototype of #194).
#
# Per simulation: compareCurves(individual =, method = "test") with one
# harmonic, then clusterCurves(K = 1, flat = FALSE) on the set and on the
# mirror, for the difference curve and for group A, with both bands.
# Reported per number of individuals: the size of the mean difference
# curve over the true one minus 1 (the projection on c(t); mean and
# standard error over the simulations), the root mean square error of the
# mean curves, and the share of the grid at which the 95% band holds the
# true curve.
suppressMessages({
    library(jera)
    library(SummarizedExperiment)
})
args <- commandArgs(TRUE)
nsim <- if (length(args)) as.integer(args[1]) else 60L
engine <- if (length(args) >= 3L) args[3] else "edgeR"
cfun <- \(t) 0.5 * cos(2 * pi * (t - 10) / 24)

simulate <- function(n, nset = 500L, nbg = 1000L, SD = 0.25) {
    bg <- simulateCurves(
        nbg,
        times = seq(0, 44, 4),
        nRep = n,
        individualSD = SD,
        prop = c(
            arrhythmic = 0.5,
            unchanged = 0.5,
            change = 0,
            gain = 0,
            loss = 0
        )
    )
    cd <- colData(bg)
    tt <- cd$time
    ii <- as.integer(cd$individual)
    I <- nlevels(cd$individual)
    w <- 2 * pi * tt / 24
    m <- 2L * nset
    lev <- stats::runif(m, 5, 10)
    amp <- stats::runif(m, 0.5, 1.5)
    ph <- stats::runif(m, 0, 24)
    gain <- stats::runif(m, 0.5, 1.5) * rep(c(1, -1), each = nset)
    eta <- lev +
        amp * cos(2 * pi * outer(-ph, tt, "+") / 24) +
        outer(gain, cfun(tt) * (cd$group == "B"))
    u <- array(stats::rnorm(m * I * 3L, 0, SD), c(m, I, 3L))
    eta <- eta +
        u[, ii, 1] +
        u[, ii, 2] * rep(cos(w), each = m) +
        u[, ii, 3] * rep(sin(w), each = m)
    y <- matrix(stats::rnbinom(length(eta), mu = 2^eta, size = 1 / 0.05), m)
    y <- rbind(y, assay(bg))
    ids <- c(paste0("set", seq_len(nset)), paste0("mirror", seq_len(nset)))
    dimnames(y) <- list(c(ids, rownames(bg)), colnames(bg))
    list(
        se = SummarizedExperiment(list(counts = y), colData = cd),
        sets = list(
            set = ids[seq_len(nset)],
            mirror = ids[nset + seq_len(nset)]
        )
    )
}

one <- function(n) {
    d <- simulate(n)
    se <- d$se
    if (engine == "limma") {
        y <- assay(se)
        y <- log2(t((t(y) + 0.5) / (colSums(y) + 1)) * 1e6)
        se <- SummarizedExperiment(list(expr = y), colData = colData(se))
    }
    res <- suppressMessages(compareCurves(
        se,
        individual = "individual",
        method = "test",
        engine = engine,
        basis = timeBasis("fourier", K = 1, period = 24)
    ))
    grid <- expand.grid(
        set = names(d$sets),
        curves = c("difference", "A"),
        band = c("samples", "features"),
        stringsAsFactors = FALSE
    )
    do.call(
        rbind,
        lapply(seq_len(nrow(grid)), \(i) {
            g <- grid[i, ]
            mc <- clusterCurves(
                res,
                K = 1,
                curves = g$curves,
                features = d$sets[[g$set]],
                flat = FALSE,
                nstart = 1,
                band = g$band
            ) |>
                S4Vectors::metadata()
            sgn <- if (g$set == "set") 1 else -1
            cu <- sgn * cfun(mc$grid)
            tr <- if (g$curves == "difference") cu else 0 * cu
            m <- mc$meanCurve[, 1]
            data.frame(
                g,
                size = if (g$curves == "difference") {
                    sum(m * cu) / sum(cu^2) - 1
                } else {
                    NA
                },
                mse = mean((m - tr)^2),
                point = mean(mc$lower[, 1] <= tr & tr <= mc$upper[, 1])
            )
        })
    )
}

out <- NULL
for (n in c(3L, 6L)) {
    t0 <- proc.time()[[3]]
    r <- lapply(seq_len(nsim), \(s) {
        ## one seed per simulation, the same data for every engine (and
        ## the seeds of cluster_band.R, arm "independent")
        set.seed(1000L * n + s + 100000L)
        cbind(n = n, sim = s, one(n))
    })
    out <- rbind(out, do.call(rbind, r))
    message(sprintf(
        "%d per group: %d simulations in %.1f min",
        n,
        nsim,
        (proc.time()[[3]] - t0) / 60
    ))
}
attr(out, "jera") <- as.character(utils::packageVersion("jera"))
if (length(args) >= 2L && nzchar(args[2])) {
    saveRDS(out, args[2])
}

## per simulation the mean of the set and the mirror, then the mean over
## the simulations
summarise <- function(out) {
    do.call(
        rbind,
        lapply(split(out, out$n), \(g) {
            per <- \(x, v) tapply(x[[v]], x$sim, mean)
            pick <- \(cv, b) g[g$curves == cv & g$band == b, ]
            d <- pick("difference", "samples")
            size <- per(d, "size")
            data.frame(
                n = g$n[1],
                simulations = length(size),
                size = mean(size),
                sizeSE = stats::sd(size) / sqrt(length(size)),
                rmseDifference = sqrt(mean(d$mse)),
                rmseA = sqrt(mean(pick("A", "samples")$mse)),
                differenceSamples = mean(d$point),
                differenceFeatures = mean(pick("difference", "features")$point),
                ASamples = mean(pick("A", "samples")$point),
                AFeatures = mean(pick("A", "features")$point)
            )
        })
    )
}
tab <- summarise(out)
if (length(args) >= 4L) {
    ref <- summarise(readRDS(args[4]))
    tab$rmseDifferenceOverRef <- tab$rmseDifference / ref$rmseDifference
    tab$rmseAOverRef <- tab$rmseA / ref$rmseA
    tab$sizeRef <- ref$size
}
cat(sprintf(
    "jera %s, engine %s, %d simulations, 95%% bands\n",
    utils::packageVersion("jera"),
    engine,
    nsim
))
print(format(tab, digits = 3), row.names = FALSE)
