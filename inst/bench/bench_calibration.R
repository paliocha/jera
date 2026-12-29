# Calibration and power benchmark for differential rhythmicity calls.
# Rscript inst/bench/bench_calibration.R [arm ...]
#   arms: fauxseq (ground truth from the simulator of Pelikan et al.),
#   null_melica_SD, null_melica_LD (also *_hiRIN without the two
#   libraries with RIN < 3), null_hfd, and with PELIKAN_DATA set
#   null_428303_control, null_428303_hfd, null_449625_WT, null_449625_KO
#   (within-condition splits of real data: every DiffR call is false).
#   Default: all available.
# PELIKAN_DATA: directory with PRJNA428303.RDS, PRJNA449625.RDS and their
#   *_SraRunTable.csv from github.com/bharathananth/FEBSJ-VDA-overestimates
#   (data/; no licence, so not distributed here).
# Needs fauxseq and compareRhythms (github.com/bharathananth), and
# jera installed (R CMD INSTALL .): load_all() compiles without
# optimisation.
suppressMessages({
    library(jera)
    library(SummarizedExperiment)
})
arms <- commandArgs(TRUE)
pdir <- Sys.getenv("PELIKAN_DATA")
if (!length(arms)) {
    arms <- c(
        "fauxseq",
        "null_melica_SD",
        "null_melica_LD",
        "null_melica_SD_hiRIN",
        "null_melica_LD_hiRIN",
        "null_hfd",
        if (nzchar(pdir)) {
            c(
                "null_428303_control",
                "null_428303_hfd",
                "null_449625_WT",
                "null_449625_KO"
            )
        }
    )
}
basis <- timeBasis("fourier", K = 1, period = 24)
diffR <- c("change", "gain", "loss")

methods <- list(
    test = function(se) {
        compareCurves(se, basis = basis, method = "test")$category
    },
    mash = function(se) {
        compareCurves(se, basis = basis, method = "mash")$category
    },
    cr_edger = function(se) .cr(se, "edger"),
    cr_deseq2 = function(se) .cr(se, "deseq2")
)
.cr <- function(se, m) {
    d <- data.frame(group = se$group, time = se$time)
    r <- compareRhythms::compareRhythms(assay(se), d, method = m)
    out <- rep("arrhythmic", nrow(se))
    out[match(r$id, rownames(se))] <- as.character(r$category)
    out
}

## within-condition split: in each time (x batch) cell, alternate the
## replicates between pseudo-groups a and b, starting at random
.split <- function(se, cell, seed) {
    set.seed(seed)
    se$group <- factor(
        ave(seq_along(cell), cell, FUN = function(i) {
            c("a", "b")[(seq_along(i) + sample(0:1, 1)) %% 2 + 1]
        }),
        c("a", "b")
    )
    se[rowSums(assay(se)) > 0, ]
}
data(melica)
melica$time <- melica$ZT
nullArm <- function(se, cell) {
    function(seed) {
        s <- .split(se, cell(se), seed)
        lapply(methods, function(f) {
            cl <- f(s)
            c(
                falseDiffR = sum(cl %in% diffR),
                rhythmic = sum(!cl %in% c("arrhythmic", NA))
            )
        })
    }
}
hfd <- function() {
    e <- new.env()
    utils::data("high_fat_diet_rnaseq", package = "compareRhythms", envir = e)
    y <- e$high_fat_diet_rnaseq
    nc <- grepl("^NC_", colnames(y))
    SummarizedExperiment(
        list(counts = y[, nc]),
        colData = DataFrame(
            time = as.numeric(sub(".*_ZT([0-9]+)_.*", "\\1", colnames(y)[nc]))
        )
    )
}
## Pelikan et al.'s mouse liver RNA-seq: control vs high-fat diet
## (PRJNA428303; Salmon counts, rounded) and wild type vs P66 knockout
## (PRJNA449625), one condition at a time
pel <- function(f, keep, time) {
    x <- readRDS(file.path(pdir, paste0(f, ".RDS")))
    y <- round(SummarizedExperiment::assay(x, "counts"))
    storage.mode(y) <- "integer"
    SummarizedExperiment(
        list(counts = y[, keep]),
        colData = DataFrame(time = time[keep])
    )
}
pel428303 <- function(g) {
    rt <- read.csv(file.path(pdir, "PRJNA428303_SraRunTable.csv"))
    x <- readRDS(file.path(pdir, "PRJNA428303.RDS"))
    rt <- rt[match(colnames(x), rt$Run), ]
    pel("PRJNA428303", rt$group == g, as.numeric(sub("ZT", "", rt$time)))
}
pel449625 <- function(g) {
    rt <- read.csv(file.path(pdir, "PRJNA449625_SraRunTable.csv"))
    x <- readRDS(file.path(pdir, "PRJNA449625.RDS"))
    rt <- rt[match(colnames(x), rt$Run), ]
    pel(
        "PRJNA449625",
        rt$Genotype == g,
        as.numeric(sub(".*_CT([0-9]+)_.*", "\\1", rt$Library.Name))
    )
}
runs <- list(
    fauxseq = function(seed) {
        x <- fauxseq::generate_diffrhythmic_rnaseq(
            t = seq(0, 20, 4),
            reps = 3,
            n_genes = 10000,
            rhy_frac = 0.2,
            DR_probs = c(4, 1, 1, 1),
            seed = seed
        )
        y <- round(x$counts)
        storage.mode(y) <- "integer"
        se <- SummarizedExperiment(
            list(counts = y),
            colData = DataFrame(
                time = x$exp_design$time,
                group = factor(x$exp_design$group)
            )
        )
        truth <- x$params$category[match(rownames(y), x$params$id)]
        truth[is.na(truth)] <- "arrhythmic"
        keep <- rowSums(y) > 0
        se <- se[keep, ]
        truth <- truth[keep]
        lapply(methods, function(f) {
            cl <- f(se)
            called <- cl %in% diffR
            c(
                calls = sum(called),
                FDR = mean(!truth[called] %in% diffR),
                power = mean(called[truth %in% diffR]),
                accuracy = mean(
                    (cl == truth)[truth != "arrhythmic"],
                    na.rm = TRUE
                )
            )
        })
    },
    null_melica_SD = nullArm(
        melica[, melica$photoperiod == "SD"],
        function(s) paste(s$ZT, s$chamber)
    ),
    null_melica_LD = nullArm(
        melica[, melica$photoperiod == "LD"],
        function(s) paste(s$ZT, s$chamber)
    ),
    null_melica_SD_hiRIN = nullArm(
        melica[, melica$photoperiod == "SD" & melica$RIN >= 3],
        function(s) paste(s$ZT, s$chamber)
    ),
    null_melica_LD_hiRIN = nullArm(
        melica[, melica$photoperiod == "LD" & melica$RIN >= 3],
        function(s) paste(s$ZT, s$chamber)
    ),
    null_hfd = function(seed) nullArm(hfd(), function(s) s$time)(seed),
    null_428303_control = function(seed) {
        nullArm(pel428303("control"), function(s) s$time)(seed)
    },
    null_428303_hfd = function(seed) {
        nullArm(pel428303("HFD"), function(s) s$time)(seed)
    },
    null_449625_WT = function(seed) {
        nullArm(pel449625("WT"), function(s) s$time)(seed)
    },
    null_449625_KO = function(seed) {
        nullArm(pel449625("P66KO"), function(s) s$time)(seed)
    }
)

for (a in arms) {
    res <- lapply(1:3, runs[[a]])
    tab <- Reduce(`+`, lapply(res, function(r) do.call(rbind, r))) / length(res)
    cat("\n==", a, "(mean of 3 seeds)\n")
    print(round(tab, 3))
}
