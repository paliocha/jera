# Calibration and power benchmark for differential rhythmicity calls.
# Rscript inst/bench/bench_calibration.R [arm ...]
#   arms: fauxseq (ground truth from the simulator of Pelikan et al.),
#   null_melica_SD, null_melica_LD, null_hfd (within-condition splits of
#   real data: every DiffR call is false). Default: all.
# Needs fauxseq and compareRhythms (github.com/bharathananth), and
# diffFDA installed (R CMD INSTALL .): load_all() compiles without
# optimisation.
suppressMessages({
  library(diffFDA)
  library(SummarizedExperiment)
})
arms <- commandArgs(TRUE)
if (!length(arms)) {
  arms <- c("fauxseq", "null_melica_SD", "null_melica_LD", "null_hfd")
}
basis <- timeBasis("fourier", K = 1, period = 24)
diffR <- c("change", "gain", "loss")

methods <- list(
  test = function(se) compareCurves(se, basis = basis)$category,
  mash = function(se) compareCurves(se, basis = basis, method = "mash")$category,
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
  se$group <- factor(ave(seq_along(cell), cell, FUN = function(i) {
    c("a", "b")[(seq_along(i) + sample(0:1, 1)) %% 2 + 1]
  }), c("a", "b"))
  se[rowSums(assay(se)) > 0, ]
}
data(melica)
melica$time <- melica$ZT
nullArm <- function(se, cell) {
  function(seed) {
    s <- .split(se, cell(se), seed)
    lapply(methods, function(f) {
      cl <- f(s)
      c(falseDiffR = sum(cl %in% diffR), rhythmic = sum(!cl %in% c("arrhythmic", NA)))
    })
  }
}
hfd <- function() {
  e <- new.env()
  utils::data("high_fat_diet_rnaseq", package = "compareRhythms", envir = e)
  y <- e$high_fat_diet_rnaseq
  nc <- grepl("^NC_", colnames(y))
  SummarizedExperiment(list(counts = y[, nc]),
    colData = DataFrame(time = as.numeric(sub(".*_ZT([0-9]+)_.*", "\\1", colnames(y)[nc])))
  )
}
runs <- list(
  fauxseq = function(seed) {
    x <- fauxseq::generate_diffrhythmic_rnaseq(
      t = seq(0, 20, 4), reps = 3, n_genes = 10000, rhy_frac = 0.2,
      DR_probs = c(4, 1, 1, 1), seed = seed
    )
    y <- round(x$counts)
    storage.mode(y) <- "integer"
    se <- SummarizedExperiment(list(counts = y), colData = DataFrame(
      time = x$exp_design$time, group = factor(x$exp_design$group)
    ))
    truth <- x$params$category[match(rownames(y), x$params$id)]
    truth[is.na(truth)] <- "arrhythmic"
    keep <- rowSums(y) > 0
    se <- se[keep, ]
    truth <- truth[keep]
    lapply(methods, function(f) {
      cl <- f(se)
      called <- cl %in% diffR
      c(
        calls = sum(called), FDR = mean(!truth[called] %in% diffR),
        power = mean(called[truth %in% diffR]),
        accuracy = mean((cl == truth)[truth != "arrhythmic"], na.rm = TRUE)
      )
    })
  },
  null_melica_SD = nullArm(
    melica[, melica$photoperiod == "SD"], function(s) paste(s$ZT, s$chamber)
  ),
  null_melica_LD = nullArm(
    melica[, melica$photoperiod == "LD"], function(s) paste(s$ZT, s$chamber)
  ),
  null_hfd = function(seed) nullArm(hfd(), function(s) s$time)(seed)
)

for (a in arms) {
  res <- lapply(1:3, runs[[a]])
  tab <- Reduce(`+`, lapply(res, function(r) do.call(rbind, r))) / length(res)
  cat("\n==", a, "(mean of 3 seeds)\n")
  print(round(tab, 3))
}
