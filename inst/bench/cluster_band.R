# Coverage of the bands of the mean curve of a cluster (clusterCurves(),
# band = "samples" and band = "features"; issue #132).
# Rscript inst/bench/cluster_band.R [simulations] [out.rds] [engine]
#   default: 200 simulations per arm, no file, edgeR. One thread
#   (OMP_NUM_THREADS=1); 200 simulations of the four arms take about 20
#   minutes with edgeR.
#
# The data. 12 times (0 to 44 h by 4), two groups, n individuals per group
# (3 or 6) sampled at every time, 2,000 features. 1,000 come from
# simulateCurves(individualSD = 0.25). The set (500): level U(5, 10), a
# cosine of amplitude U(0.5, 1.5) and a phase U(0, 24) in both groups, and
# in group B in addition g_j c(t), c(t) = 0.5 cos(2 pi (t - 10) / 24), g_j
# U(0.5, 1.5). The true mean difference curve of the set is c(t), the true
# mean curve of group A is 0 after centring. 500 further features (the
# mirror) are made like the set with -g_j c(t): without them a difference
# shared by a quarter of the features shifts the library-size normalisation
# and the estimated curve of the set is no longer the simulated one. Every
# individual has a deviation (a level, a cosine and a sine coefficient,
# each N(0, 0.25^2)) added to the log2 mean: in the arm "shared" the same
# in all features of the set (the premise of the issue), in the arm
# "independent" drawn per feature. The counts are negative binomial draws
# from these means (dispersion 0.05). limma gets log2 counts per million.
#
# Per simulation: compareCurves(individual =, method = "test") with one
# harmonic, then
# clusterCurves(K = 1, features = the set, flat = FALSE) for the difference
# curve and for group A with both bands. Reported per arm and curve: the
# share of the grid at which the 95% band holds the true mean curve (mean
# over the simulations), the share of simulations with the whole curve
# inside, and the width of "samples" over "features" (median).
suppressMessages({
    library(jera)
    library(SummarizedExperiment)
})
args <- commandArgs(TRUE)
nsim <- if (length(args)) as.integer(args[1]) else 200L
engine <- if (length(args) >= 3L) args[3] else "edgeR"
cfun <- \(t) 0.5 * cos(2 * pi * (t - 10) / 24)

simulate <- function(n, case, nset = 500L, nbg = 1000L, SD = 0.25) {
    bg <- simulateCurves(
        nbg,
        times = seq(0, 44, 4),
        nRep = n,
        individualSD = SD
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
    if (case == "shared") {
        U <- matrix(stats::rnorm(I * 3L, 0, SD), I)
        u[seq_len(nset), , ] <- rep(U, each = nset)
    }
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
        set = ids[seq_len(nset)],
        truth = \(tg) list(difference = cfun(tg), A = 0 * tg)
    )
}

one <- function(n, case) {
    d <- simulate(n, case)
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
    do.call(
        rbind,
        lapply(c("difference", "A"), \(cv) {
            do.call(
                rbind,
                lapply(c("samples", "features"), \(b) {
                    mc <- clusterCurves(
                        res,
                        K = 1,
                        curves = cv,
                        features = d$set,
                        flat = FALSE,
                        nstart = 1,
                        band = b
                    ) |>
                        S4Vectors::metadata()
                    tr <- d$truth(mc$grid)[[cv]]
                    inside <- mc$lower[, 1] <= tr & tr <= mc$upper[, 1]
                    data.frame(
                        curves = cv,
                        band = b,
                        point = mean(inside),
                        whole = as.numeric(all(inside)),
                        width = mean(mc$upper - mc$lower),
                        df = stats::median(mc$bandDf)
                    )
                })
            )
        })
    )
}

out <- NULL
for (case in c("shared", "independent")) {
    for (n in c(3L, 6L)) {
        t0 <- proc.time()[[3]]
        r <- lapply(seq_len(nsim), \(s) {
            ## one seed per simulation, the same data for every engine
            set.seed(1000L * n + s + 100000L * (case == "independent"))
            cbind(case = case, n = n, sim = s, one(n, case))
        })
        out <- rbind(out, do.call(rbind, r))
        message(sprintf(
            "%s, %d per group: %d simulations in %.1f min",
            case,
            n,
            nsim,
            (proc.time()[[3]] - t0) / 60
        ))
    }
}
if (length(args) >= 2L) {
    saveRDS(out, args[2])
}

key <- c("case", "n", "curves")
tab <- do.call(
    rbind,
    lapply(split(out, out[key], drop = TRUE), \(g) {
        s <- g[g$band == "samples", ]
        f <- g[g$band == "features", ]
        data.frame(
            g[1, key],
            simulations = nrow(s),
            pointSamples = mean(s$point),
            pointFeatures = mean(f$point),
            wholeSamples = mean(s$whole),
            wholeFeatures = mean(f$whole),
            widthRatio = stats::median(s$width / f$width),
            df = stats::median(s$df)
        )
    })
)
tab <- tab[order(tab$case != "shared", tab$n, tab$curves != "difference"), ]
cat(sprintf(
    "jera %s, engine %s, %d simulations per arm, 95%% bands\n",
    utils::packageVersion("jera"),
    engine,
    nsim
))
print(format(tab, digits = 3), row.names = FALSE)
