# Calls of method = "mash" with two periods in the basis (issue #203).
# Rscript inst/bench/several_periods.R [seeds] [out.rds] [engines]
#   default: 5 seeds, no file, edgeR,limma,DESeq2. One thread
#   (OMP_NUM_THREADS=1); 5 seeds of the three engines take about 4 minutes.
#
# The mixtures that decide whether the curves of a pair differ have a class
# per harmonic and, in the frame of the shared curve, per change of
# amplitude and of phase. Each rests on the pair of coordinates (cosine,
# sine) of a harmonic. Until #203 the pairs were those of one period, (h,
# H + h) among the 2H coordinates of a curve; with several periods the
# coordinates are in blocks per period, so the classes paired coordinates
# of different periods (or, with several harmonics in a period, of
# different harmonics). In the design below that cost true calls and
# gave no fewer false ones.
#
# The data. Two groups, 48 times (0 to 94 h by 2), one sample per time and
# group, a daily (24 h) and a tidal (12.42 h) component, 2,000 features:
# 1,000 flat, 500 with the same curve in both groups, and 125 each with
# another amplitude of the daily component (times 0.5 or 1.6), another
# phase of it (2 h earlier or later), another amplitude of the tidal
# component and another phase of it (1 h). Amplitudes U(0.4, 1.2) per
# component, level U(5, 9) on the log2 scale, negative binomial counts
# with dispersion 0.15; limma gets log2 counts per million. The null arm
# has no changed feature (the 500 are "same").
#
# Per fit: compareCurves(basis = timeBasis("fourier", K = c(1, 1), period =
# c(24, 12.42))), calls at qDiff < 0.05 among the 500 changed features
# (true) and among the 1,500 others (false).
#
# Means of 5 seeds, main 7a7ea12 (the old pairs) against the build with
# #203 (the pairs of the basis), 2026-12-23:
#
#   engine  true, old  true, new  false, old  false, new
#   edgeR        82.8       95.6         1.4         0.4
#   limma        65.2       78.4         1.2         0.4
#   DESeq2       94.0      103.4         3.2         2.0
#
# More true calls in each of the 15 fits (3 to 22; 1,387 against 1,210 in
# all) and 14 false calls against 29. Without any change (15 fits) 0 false
# calls with the old pairs and 1 with the new.
suppressPackageStartupMessages({
    library(jera)
    library(SummarizedExperiment)
})
a <- commandArgs(TRUE)
seeds <- seq_len(if (length(a) >= 1L) as.integer(a[1]) else 5L)
out <- if (length(a) >= 2L && nzchar(a[2])) a[2]
engines <- if (length(a) >= 3L) {
    strsplit(a[3], ",")[[1]]
} else {
    c("edgeR", "limma", "DESeq2")
}
changed <- c("ampDay", "phaseDay", "ampTide", "phaseTide")

simTwo <- function(J = 2000L, seed = 1L, null = FALSE) {
    set.seed(seed)
    tt <- seq(0, 94, by = 2)
    P <- c(24, 12.42)
    cls <- rep(
        c("flat", "same", changed),
        c(1000, 500, 125, 125, 125, 125) * J / 2000
    )
    if (null) {
        cls[cls %in% changed] <- "same"
    }
    amp <- cbind(day = runif(J, 0.4, 1.2), tide = runif(J, 0.4, 1.2))
    amp[cls == "flat", ] <- 0
    ph <- cbind(runif(J, 0, 24), runif(J, 0, 12.42))
    ampB <- amp
    phB <- ph
    f <- sample(c(0.5, 1.6), J, TRUE)
    ampB[cls == "ampDay", 1] <- (amp[, 1] * f)[cls == "ampDay"]
    ampB[cls == "ampTide", 2] <- (amp[, 2] * f)[cls == "ampTide"]
    sh <- sample(c(-1, 1), J, TRUE)
    phB[cls == "phaseDay", 1] <- (ph[, 1] + 2 * sh)[cls == "phaseDay"]
    phB[cls == "phaseTide", 2] <- (ph[, 2] + 1 * sh)[cls == "phaseTide"]
    curve <- function(a, p) {
        a[, 1] *
            cos(2 * pi * outer(p[, 1], tt, \(x, y) y - x) / P[1]) +
            a[, 2] * cos(2 * pi * outer(p[, 2], tt, \(x, y) y - x) / P[2])
    }
    lev <- runif(J, 5, 9)
    eta <- cbind(lev + curve(amp, ph), lev + curve(ampB, phB))
    y <- matrix(rnbinom(length(eta), mu = 2^eta, size = 1 / 0.15), J)
    dimnames(y) <- list(paste0("f", seq_len(J)), paste0("s", seq_len(ncol(y))))
    se <- SummarizedExperiment(
        list(counts = y),
        colData = DataFrame(
            time = rep(tt, 2),
            group = rep(c("A", "B"), each = length(tt))
        )
    )
    rowData(se)$truth <- cls
    se
}

basis <- timeBasis("fourier", K = c(1L, 1L), period = c(24, 12.42))
res <- NULL
for (null in c(FALSE, TRUE)) {
    for (e in engines) {
        for (seed in seeds) {
            se <- simTwo(seed = seed, null = null)
            cls <- rowData(se)$truth
            if (e == "limma") {
                y <- assay(se)
                assay(se) <- log2(t(t(y + 0.5) / (colSums(y) + 1)) * 1e6)
            }
            r <- suppressWarnings(suppressMessages(compareCurves(
                se,
                basis = basis,
                engine = e
            )))
            call <- (r$qDiff < 0.05) %in% TRUE
            tab <- tapply(call, factor(cls, c("flat", "same", changed)), sum)
            tab[is.na(tab)] <- 0
            res <- rbind(
                res,
                data.frame(
                    null = null,
                    engine = e,
                    seed = seed,
                    t(tab),
                    false = sum(call & !cls %in% changed),
                    true = sum(call & cls %in% changed)
                )
            )
            if (!is.null(out)) saveRDS(res, out)
        }
    }
}
cat("jera", as.character(packageVersion("jera")), "\n")
cat(
    "calls at qDiff < 0.05, means of",
    length(seeds),
    "seeds; 125 features per kind of change, 1,500 without\n"
)
m <- aggregate(
    cbind(ampDay, phaseDay, ampTide, phaseTide, true, false) ~ engine + null,
    res,
    mean
)
m$arm <- ifelse(m$null, "no change", "500 changed")
print(m[, c("arm", "engine", changed, "true", "false")], row.names = FALSE)
s <- aggregate(cbind(true, false) ~ engine + null, res, sum)
s$arm <- ifelse(s$null, "no change", "500 changed")
cat("\nsums over the seeds\n")
print(s[, c("arm", "engine", "true", "false")], row.names = FALSE)
