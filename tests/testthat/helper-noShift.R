## The data of #129: 300 features with the same curves in both groups and
## three individuals per group; with `copy`, group B an exact copy of group
## A. Each fit is made once and kept for the tests of compareCurves() and
## curveShift().
noShiftFits <- new.env()
noShiftFit <- function(copy = FALSE) {
    k <- if (copy) "copy" else "sim"
    if (is.null(noShiftFits[[k]])) {
        set.seed(1)
        se <- simulateCurves(
            300,
            times = seq(0, 22, by = 2),
            nRep = 3,
            period = 24,
            individualSD = 0.1,
            prop = c(
                arrhythmic = 0,
                unchanged = 1,
                change = 0,
                gain = 0,
                loss = 0
            )
        )
        if (copy) {
            a <- se$group == "A"
            SummarizedExperiment::assay(se)[,
                !a
            ] <- SummarizedExperiment::assay(se)[, a]
        }
        ## the copy gives the warning of identical sample columns (#118,
        ## tested in test-conditions.R)
        noShiftFits[[k]] <- suppressWarnings(
            compareCurves(
                se,
                basis = timeBasis("fourier", K = 2, period = 24),
                individual = "individual",
                method = "mash"
            ),
            classes = "jeraIdenticalSamples"
        )
    }
    noShiftFits[[k]]
}

## Two halves of the features that curveShift() takes by default
noShiftHalves <- function(res) {
    f <- rownames(res)[res$category %in% c("unchanged", "change")]
    ## an index of the full length: R-devel warns when a logical index is
    ## recycled over a length it does not divide (299 features here)
    odd <- seq_along(f) %% 2L == 1L
    list(first = f[odd], second = f[!odd])
}
