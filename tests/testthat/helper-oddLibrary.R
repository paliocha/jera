## The repro of #131: data with individuals in which library 5 is odd
## (+2 log2) in a share `frac` of the features.
.oddLibrary <- function(frac, seed = 1) {
    set.seed(seed)
    se <- simulateCurves(
        2000,
        times = seq(0, 22, by = 2),
        nRep = 3,
        period = 24,
        individualSD = 0.1
    )
    hit <- sample(nrow(se), round(frac * nrow(se)))
    y <- SummarizedExperiment::assay(se)
    y[hit, 5] <- round(y[hit, 5] * 4)
    SummarizedExperiment::assay(se) <- y
    se
}
