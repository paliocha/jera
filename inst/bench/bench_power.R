# Power at matched true FDR for differential rhythmicity, against
# compareRhythms, on fauxseq data with known truth.
# Rscript inst/bench/bench_power.R [reps ...]   (default 2 3 4)
# Each method ranks features by its own evidence for DiffR (features it
# never calls rank last); power is read off where the true FDP of the top
# features reaches 5% and 10%, and at the method's own nominal 5% calls.
# Needs fauxseq and compareRhythms (github.com/bharathananth) and jera
# installed (R CMD INSTALL .).
suppressMessages({
    library(jera)
    library(SummarizedExperiment)
})
reps <- as.integer(commandArgs(TRUE))
if (!length(reps)) {
    reps <- c(2L, 3L, 4L)
}
basis <- timeBasis("fourier", K = 1, period = 24)
diffR <- c("change", "gain", "loss")

## each returns a score (smaller = stronger evidence) and the method's calls
methods <- list(
    test = function(se) {
        r <- compareCurves(se, basis = basis, method = "test")
        big <- pmax(r$ampA, r$ampB) >= 0.25
        list(
            score = ifelse(big %in% TRUE, r$qDiff, Inf),
            call = r$category %in% diffR
        )
    },
    mash = function(se) {
        r <- compareCurves(se, basis = basis, method = "mash")
        big <- pmax(r$ampA, r$ampB) >= 0.25
        list(
            score = ifelse(big %in% TRUE, r$qDiff, Inf),
            call = r$category %in% diffR
        )
    },
    cr_edger = function(se) .cr(se, "edger"),
    cr_deseq2 = function(se) .cr(se, "deseq2")
)
.cr <- function(se, m) {
    d <- data.frame(group = se$group, time = se$time)
    r <- compareRhythms::compareRhythms(
        assay(se),
        d,
        method = m,
        just_classify = FALSE
    )
    i <- match(r$id, rownames(se))
    score <- rep(Inf, nrow(se))
    score[i] <- r$adj_p_val_DR
    call <- rep(FALSE, nrow(se))
    call[i] <- r$category %in% diffR
    list(score = score, call = call)
}

## power where the true FDP of the top-ranked features first exceeds a
## level (the largest prefix with FDP <= level)
powerAt <- function(score, truth, level) {
    o <- order(score)
    o <- o[is.finite(score[o])]
    tp <- cumsum(truth[o])
    fdp <- cumsum(!truth[o]) / seq_along(o)
    ok <- which(fdp <= level)
    if (!length(ok)) {
        return(0)
    }
    max(tp[ok]) / sum(truth)
}

out <- NULL
for (n in reps) {
    for (seed in 1:3) {
        x <- fauxseq::generate_diffrhythmic_rnaseq(
            t = seq(0, 20, 4),
            reps = n,
            n_genes = 10000,
            rhy_frac = 0.2,
            DR_probs = c(4, 1, 1, 1),
            seed = seed
        )
        y <- round(x$counts)
        storage.mode(y) <- "integer"
        keep <- rowSums(y) > 0
        se <- SummarizedExperiment(
            list(counts = y[keep, ]),
            colData = DataFrame(
                time = x$exp_design$time,
                group = factor(x$exp_design$group)
            )
        )
        truth <- x$params$category[match(rownames(se), x$params$id)] %in% diffR
        for (m in names(methods)) {
            r <- methods[[m]](se)
            out <- rbind(
                out,
                data.frame(
                    reps = n,
                    seed,
                    method = m,
                    power5 = powerAt(r$score, truth, 0.05),
                    power10 = powerAt(r$score, truth, 0.10),
                    nominalFDR = mean(!truth[r$call]),
                    nominalPower = mean(r$call[truth])
                )
            )
        }
    }
}
print(
    aggregate(
        cbind(power5, power10, nominalFDR, nominalPower) ~ reps + method,
        out,
        mean
    ),
    digits = 3
)
