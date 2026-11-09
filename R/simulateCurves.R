#' Simulate two-condition rhythmic count data
#'
#' Negative binomial counts whose log2 means follow cosine rhythms, with a
#' known category per feature: `arrhythmic`, `same`, `change` (phase
#' shifted by 3-8 h and amplitude scaled by 0.5-2), `gain` or `loss`.
#'
#' @param nFeatures Number of features.
#' @param times Sampling times per group.
#' @param nRep Replicates per time point and group.
#' @param period Rhythm period.
#' @param prop Proportions of the five categories.
#' @param dispersion Negative binomial dispersion; two values for groups A
#'     and B.
#' @param individualSD If positive, the `nRep` replicates of a group are
#'     individuals sampled at every time, each with a random level and
#'     cosine and sine coefficient (independent normal, this standard
#'     deviation on the log2 scale; a number or one per feature) in every
#'     feature, for
#'     `compareCurves(individual = "individual")`.
#' @param gaps Samples left out, as a named list of time intervals
#'     `c(from, to)` per individual (labels `A1`, `A2`, ..., `B1`, ...):
#'     that individual is not sampled at times in the interval, as a tree
#'     missed for part of a season. Needs `individualSD > 0`.
#'
#' @return A `SummarizedExperiment` with assay `counts`, `colData` columns
#'     `time`, `group` (and `individual` if `individualSD > 0`), and `rowData` with `truth`, `ampA`, `ampB`,
#'     `phaseA`, `phaseB`.
#'
#' @examples
#' set.seed(1)
#' se <- simulateCurves(100)
#' table(SummarizedExperiment::rowData(se)$truth)
#'
#' @export
simulateCurves <- function(
  nFeatures = 1000L, times = seq(0, 44, by = 4),
  nRep = 2L, period = 24,
  prop = c(
    arrhythmic = 0.5, same = 0.2, change = 0.1, gain = 0.1,
    loss = 0.1
  ),
  dispersion = 0.05, individualSD = 0, gaps = NULL
) {
  n <- nFeatures
  tt <- rep(rep(times, each = nRep), 2)
  g <- factor(rep(c("A", "B"), each = length(times) * nRep))
  truth <- sample(names(prop), n, replace = TRUE, prob = prop)
  ampA <- stats::runif(n, 0.5, 1.5)
  phA <- stats::runif(n, 0, period)
  ch <- truth == "change"
  ampB <- ampA * ifelse(ch, stats::runif(n, 0.5, 2), 1)
  phB <- (phA + ifelse(ch, sample(c(-1, 1), n, TRUE) *
    stats::runif(n, 3, 8), 0)) %% period
  ampA[truth %in% c("arrhythmic", "gain")] <- 0
  ampB[truth %in% c("arrhythmic", "loss")] <- 0
  a <- cbind(ampA, ampB)[, as.integer(g)]
  ph <- cbind(phA, phB)[, as.integer(g)]
  eta <- stats::runif(n, 5, 10) +
    a * cos(2 * pi * (rep(tt, each = n) - ph) / period)
  ## the nRep replicates of a group are individuals sampled at every time,
  ## each with a random level and cosine and sine coefficient
  ind <- factor(paste0(g, rep(seq_len(nRep), length(times) * 2L)))
  if (any(individualSD > 0)) {
    u <- array(stats::rnorm(n * nlevels(ind) * 3L, 0, individualSD), c(n, nlevels(ind), 3L))
    w <- 2 * pi * rep(tt, each = n) / period
    ii <- as.integer(ind)
    eta <- eta + u[, ii, 1] + u[, ii, 2] * cos(w) + u[, ii, 3] * sin(w)
  }
  y <- matrix(
    stats::rnbinom(length(eta),
      mu = 2^eta,
      size = 1 / rep(rep_len(dispersion, 2L)[as.integer(g)], each = n)
    ), n,
    dimnames = list(paste0("f", seq_len(n)), paste0("s", seq_along(tt)))
  )
  se <- SummarizedExperiment::SummarizedExperiment(list(counts = y),
    colData = if (any(individualSD > 0)) {
      S4Vectors::DataFrame(time = tt, group = g, individual = ind)
    } else {
      S4Vectors::DataFrame(time = tt, group = g)
    },
    rowData = S4Vectors::DataFrame(truth, ampA, ampB,
      phaseA = phA,
      phaseB = phB
    )
  )
  if (length(gaps)) {
    stopifnot(any(individualSD > 0), all(names(gaps) %in% levels(ind)))
    drop <- Reduce(`|`, lapply(names(gaps), function(i) {
      ind == i & tt >= gaps[[i]][1] & tt <= gaps[[i]][2]
    }))
    se <- se[, !drop]
  }
  se
}
