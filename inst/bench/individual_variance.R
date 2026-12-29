# The variance between individuals when it differs between the groups
# (issue #202).
# Rscript inst/bench/individual_variance.R [seeds] [out.rds] [engines] [sets]
#   default: 4 seeds, no file, edgeR,limma,DESeq2, sets null,diff,level.
#   One thread (OMP_NUM_THREADS=1); the 432 fits of the default take about
#   20 minutes.
#
# Until #202 the scale of the variance between individuals was one number
# per feature for all groups. When the individuals of the group with fewer
# individuals differ more among themselves than those of the other, that
# group got a covariance that was too small: `pDiff` was too small, and with
# 3 + 6 individuals at a variance ratio of 4 a null data set had 51 to 157
# false calls. Since #202 every group has a variance factor shared by the
# features (`metadata(res)$random$groupFactors`).
#
# The data. Two groups A and B, 12 times per individual (0 to 22 h by 2),
# 2,000 features, Fourier K = 1. Mean curves: level U(5, 9) on the log2
# scale, each Fourier coefficient N(0, 0.4^2). Every individual has a curve
# of its own: level and both Fourier coefficients N(0, sd^2) per feature,
# sd = 0.3 in group B and 0.3, 0.42 or 0.6 in group A (variance ratio 1, 2,
# 4). Negative binomial counts with size 20; limma gets log2 counts per
# million. The sets:
#   null   no difference between the groups: 3 + 6, 6 + 3, 3 + 3 and 6 + 6
#          individuals (A + B) at ratio 1, 2 and 4;
#   diff   in 200 features both Fourier coefficients of group B get
#          N(0, 0.5^2) added: 3 + 6 at ratio 1 and 4, 3 + 3 at ratio 1;
#   level  the individuals differ in level only (no curve of their own) and
#          the fit has `individualEffect = "level"`: 3 + 6 and 6 + 3 at
#          ratio 4, 3 + 6 at ratio 1.
#
# Per fit, both methods: the share of null features with `pDiff` < 0.05
# (`"test"`; `"mash"` has no p-value of the difference: NA) and
# with `pLevel` < 0.05, the calls at `qDiff` < 0.05 among the features that
# differ (true) and the others (false), the calls at `qLevel` < 0.05 (all
# false), and the factor of group A over that of group B.
#
# Results (4 seeds, means; 2026-12-28; edgeR, limma, DESeq2). "before":
# main c2daa70, one variance for all groups; "now": with the factors.
#
# No difference, method "test": share of `pDiff` < 0.05 (false calls)
#   3 + 6, ratio 1  before  0.056 (0), 0.051 (0), 0.054 (0)
#                   now     0.057 (0), 0.050 (0), 0.057 (0)
#   3 + 6, ratio 2  before  0.106 (0.2), 0.091 (0), 0.106 (0.2)
#                   now     0.065 (0), 0.048 (0), 0.069 (0)
#   3 + 6, ratio 4  before  0.217 (157), 0.178 (51), 0.186 (66)
#                   now     0.081 (0), 0.047 (0), 0.090 (0)
#   6 + 3, ratio 4  before  0.038 (0), 0.029 (0), 0.017 (0)
#                   now     0.062 (0), 0.046 (0), 0.064 (0.2)
#   3 + 3, ratio 4  before  0.117 (0.8), 0.079 (0.2), 0.076 (0)
#                   now     0.071 (0), 0.042 (0), 0.079 (0)
#   6 + 6, ratio 4  before  0.119 (2), 0.091 (1), 0.070 (0.2)
#                   now     0.066 (0), 0.050 (0), 0.070 (0.2)
#   At ratio 1 no design is more than 0.003 above its share before. The
#   factor of A over B at a true ratio of 1, 2 and 4: 1.00, 1.86 and 3.59
#   in the mean of the designs and engines (3 + 6 at 4: 3.26, 3.76, 3.25).
# No difference, method "mash": false calls at 3 + 6, ratio 4: 10.2, 2.2,
#   1.2 before, none now; none in any other design.
# 200 of 2,000 differ, method "test": true / false calls
#   3 + 6, ratio 1  before  55 / 2.8, 51.8 / 2.2, 54.5 / 2.8
#                   now     54.5 / 2.8, 51.2 / 2.2, 54.8 / 2.8
#   3 + 6, ratio 4  before  85.8 / 224, 71.5 / 111, 67.8 / 128
#                   now     15.8 / 2, 5 / 0, 18 / 3
#   3 + 3, ratio 1  before  30 / 1.5, 25.5 / 0.5, 30.5 / 1.5
#                   now     30 / 1.5, 25.8 / 0.5, 30.2 / 1.5
# A random level (level-only data): share of `pLevel` < 0.05 (calls)
#   3 + 6, ratio 4  before  0.154 (7.8), 0.147 (9.2), 0.136 (1.5)
#                   now     0.058 (0), 0.048 (0), 0.068 (0)
#   6 + 3, ratio 4  before  0.029 (0), 0.028 (0), 0.020 (0)
#                   now     0.047 (0), 0.052 (0), 0.049 (0)
#   3 + 6, ratio 1  before  0.051 (0), 0.048 (0), 0.051 (0)
#                   now     0.051 (0), 0.047 (0), 0.051 (0)
#   `pDiff` of these fits does not move (the curves do not take the level).
suppressPackageStartupMessages({
    library(jera)
    library(SummarizedExperiment)
})
a <- commandArgs(TRUE)
seeds <- seq_len(if (length(a) >= 1L) as.integer(a[1]) else 4L)
out <- if (length(a) >= 2L && nzchar(a[2])) a[2]
engines <- if (length(a) >= 3L && nzchar(a[3])) {
    strsplit(a[3], ",")[[1]]
} else {
    c("edgeR", "limma", "DESeq2")
}
sets <- c("null", "diff", "level")
if (length(a) >= 4L) {
    sets <- strsplit(a[4], ",")[[1]]
}

designs <- rbind(
    data.frame(
        set = "null",
        nA = rep(c(3, 6, 3, 6), each = 3),
        nB = rep(c(6, 3, 3, 6), each = 3),
        ratio = c(1, 2, 4)
    ),
    data.frame(set = "diff", nA = 3, nB = c(6, 6, 3), ratio = c(1, 4, 1)),
    data.frame(
        set = "level",
        nA = c(3, 6, 3),
        nB = c(6, 3, 6),
        ratio = c(4, 4, 1)
    )
)
designs$sdA <- c(0.3, 0.42, NA, 0.6)[designs$ratio]

## n: individuals of A and B; sd: the SD between individuals per group, of
## the level and (curve = TRUE) of both Fourier coefficients. The draws of
## the script in issue #202, in its order.
simIndividuals <- function(
    n,
    sd,
    curve = TRUE,
    diff = 0,
    J = 2000L,
    seed = 1L
) {
    set.seed(seed)
    tt <- seq(0, 22, length.out = 12)
    D <- cbind(1, cos(2 * pi * tt / 24), sin(2 * pi * tt / 24))
    gI <- rep(1:2, n)
    mu <- cbind(runif(J, 5, 9), matrix(rnorm(2 * J, 0, 0.4), J))
    eta <- do.call(
        cbind,
        lapply(seq_len(sum(n)), \(i) {
            s <- sd[gI[i]] * c(1, curve, curve)
            (mu + matrix(rnorm(3 * J), J) * rep(s, each = J)) %*% t(D)
        })
    )
    differs <- seq_len(J) <= round(diff * J)
    if (any(differs)) {
        delta <- matrix(0, J, 3)
        delta[differs, -1] <- rnorm(2 * sum(differs), 0, 0.5)
        cols <- which(rep(gI, each = 12) == 2L)
        eta[, cols] <- eta[, cols] + delta %*% t(D[rep(1:12, n[2]), ])
    }
    y <- matrix(rnbinom(length(eta), mu = 2^eta, size = 20), J)
    dimnames(y) <- list(paste0("f", seq_len(J)), paste0("s", seq_len(ncol(y))))
    se <- SummarizedExperiment(
        list(counts = y),
        colData = DataFrame(
            time = rep(tt, sum(n)),
            group = rep(c("A", "B"), n * 12),
            individual = rep(paste0("i", seq_len(sum(n))), each = 12)
        )
    )
    rowData(se)$differs <- differs
    se
}

basis <- timeBasis("fourier", K = 1, period = 24)
res <- list()
t0 <- proc.time()[[3]]
for (s in seeds) {
    for (i in which(designs$set %in% sets)) {
        d <- designs[i, ]
        counts <- simIndividuals(
            c(d$nA, d$nB),
            c(d$sdA, 0.3),
            curve = d$set != "level",
            diff = 0.1 * (d$set == "diff"),
            seed = s
        )
        for (e in engines) {
            se <- counts
            if (e == "limma") {
                y <- assay(se)
                assay(se) <- log2(t(t(y + 0.5) / (colSums(y) + 1)) * 1e6)
            }
            for (m in c("test", "mash")) {
                r <- suppressWarnings(suppressMessages(compareCurves(
                    se,
                    basis = basis,
                    individual = "individual",
                    method = m,
                    engine = e,
                    individualEffect = c("curve", "level")[
                        1L + (d$set == "level")
                    ]
                )))
                dif <- rowData(se)$differs
                call <- (r$qDiff < 0.05) %in% TRUE
                f <- metadata(r)$random$groupFactors
                res[[length(res) + 1L]] <- data.frame(
                    d[c("set", "nA", "nB", "ratio")],
                    seed = s,
                    engine = e,
                    method = m,
                    pDiff05 = if (m == "test") {
                        mean(r$pDiff[!dif] < 0.05, na.rm = TRUE)
                    } else {
                        NA_real_
                    },
                    pLevel05 = mean(r$pLevel[!dif] < 0.05, na.rm = TRUE),
                    false = sum(call & !dif),
                    true = sum(call & dif),
                    falseLevel = sum(r$qLevel < 0.05, na.rm = TRUE),
                    factorAB = if (is.null(f)) NA else f[["A"]] / f[["B"]],
                    tau2 = mean(metadata(r)$random$tau2, na.rm = TRUE),
                    row.names = NULL
                )
            }
        }
        if (!is.null(out)) saveRDS(do.call(rbind, res), out)
    }
    cat(sprintf(
        "seed %d: %d fits, %.1f min\n",
        s,
        length(res),
        (proc.time()[[3]] - t0) / 60
    ))
}
res <- do.call(rbind, res)
res$design <- sprintf(
    "%s, %d + %d, ratio %d",
    res$set,
    res$nA,
    res$nB,
    res$ratio
)
res$design <- factor(res$design, unique(res$design))
num <- c("pDiff05", "pLevel05", "false", "true", "falseLevel", "factorAB")
options(width = 120)
print(
    aggregate(res[num], res[c("design", "engine", "method")], mean) |>
        (\(x) x[order(x$method, x$design, x$engine), ])() |>
        format(digits = 3),
    row.names = FALSE
)
