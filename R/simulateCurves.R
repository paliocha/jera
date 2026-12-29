#' Simulate two-condition rhythmic count data
#'
#' Negative binomial counts whose log2 means follow periodic rhythms
#' (cosines by default), with a known category per feature: `arrhythmic`,
#' `unchanged` (the same curve in both groups), `change` (phase shifted by
#' 3-8 h and amplitude scaled by 0.5-2), `gain` or `loss`. With two
#' different periods the curves of a feature rhythmic in both groups
#' always differ, so those drawn as `unchanged` (same amplitude and phase)
#' are labelled `change`.
#'
#' @param nFeatures Number of features.
#' @param times Sampling times per group.
#' @param nRep Replicates per time point and group.
#' @param period Rhythm period; two values for groups A and B, whose
#'     curves then repeat with periods of their own (as
#'     [comparePeriods()] estimates them). The phase of each group lies
#'     in its own period.
#' @param prop Proportions of the five categories, named `arrhythmic`,
#'     `unchanged`, `change`, `gain` and `loss`.
#' @param dispersion Negative binomial dispersion; two values for groups A
#'     and B.
#' @param dispersionSD Standard deviation of the log dispersion across
#'     features: each feature's dispersion is `dispersion` times a
#'     log-normal factor with median 1. With the default 0 every feature
#'     has the same dispersion, which edgeR learns (about 1,000 prior
#'     degrees of freedom on 2,000 features); with 0.5 it learns about 12.
#' @param minDiff The smallest true differences, two values: the
#'     amplitude of a gained or lost rhythm (log2; uniform from this value
#'     to 1.5) and the phase shift of a `change` (hours; uniform from this
#'     value to 8, earlier or later). With the default `c(0.5, 3)` no true
#'     change curve has an amplitude between 0 and about 0.4 log2, the
#'     hardest case for `compareCurves(method = "mash")`; `c(0, 0)` gives
#'     differences of every size down to zero, as real data are expected
#'     to have.
#' @param individualSD If positive, the `nRep` replicates of a group are
#'     individuals sampled at every time, each with a random level and
#'     cosine and sine coefficient (independent normal, this standard
#'     deviation on the log2 scale; a number or one per feature) in every
#'     feature, for
#'     `compareCurves(individual = "individual")`.
#' @param gaps Samples left out, as a named list of time intervals
#'     `c(from, to)` per individual (labels `A1`, `A2`, ..., `B1`, ...):
#'     that individual is not sampled at times in the interval, as a tree
#'     missed for part of a season. Needs individuals (`individualSD > 0`
#'     or `individualAmpSD > 0`).
#' @param levelRange The range (log2) from which the level of each feature,
#'     the midpoint between the peak and the trough of its curves, is
#'     drawn uniformly. For a waveform that is symmetric about its
#'     midpoint, such as the cosine, it is the mean level. A low range
#'     such as `c(0, 2)` gives sparse features with many zeros.
#' @param waveform The shape of the rhythm: a function of the phase angle
#'     with period \eqn{2\pi}, scaled to the range -1 to 1 (on 1024 points
#'     of a period), so that an amplitude is half the peak-to-trough range
#'     whatever the shape, as `ampA` and `ampB` of [compareCurves()]. A
#'     feature's phase is the time at which the angle is 0, the peak of
#'     the cosine.
#' @param individualAmpSD If positive, the replicates are individuals (as
#'     for `individualSD`), and each multiplies the rhythm of every feature
#'     by its own factor 1 + u, with u normal with mean 0 and standard
#'     deviation `individualAmpSD`: a factor shared by all features, such as
#'     Saint-Antoine and Anafi (2026) describe for the amplitudes of human
#'     subjects. Its mean is 1, so the expected curves of the groups do not
#'     change. A factor below 0 inverts the rhythm of an individual; keep
#'     `individualAmpSD` below about 0.3.
#'
#' @return A `SummarizedExperiment` with assay `counts`, `colData` columns
#'     `time`, `group` (and `individual` with individuals), and `rowData`
#'     with `truth`, `ampA`, `ampB`, `phaseA`, `phaseB` and the expected
#'     curves `curveA` and `curveB`: the log2 mean of each group at
#'     `times` (features x times, matrix columns), the level plus the
#'     scaled waveform, without the deviations of individuals.
#'
#' @references Saint-Antoine MM, Anafi RC (2026). Defining and detecting
#'     global transcriptional amplitude in circadian gene expression. J
#'     Biol Rhythms 41:689-703. doi:10.1177/07487304261456976
#'
#' @examples
#' set.seed(1)
#' se <- simulateCurves(100)
#' table(SummarizedExperiment::rowData(se)$truth)
#' ## closer to real data: a dispersion per feature, and true differences
#' ## of every size down to zero
#' se <- simulateCurves(100, dispersionSD = 0.5, minDiff = c(0, 0))
#' range(SummarizedExperiment::rowData(se)$ampB[
#'     SummarizedExperiment::rowData(se)$truth == "gain"
#' ])
#' ## a flattened wave with a period of 20 h in group B, and sparse
#' ## features: the expected curve of group B of the first feature
#' se <- simulateCurves(100,
#'     period = c(24, 20), levelRange = c(0, 3),
#'     waveform = \(x) tanh(3 * cos(x))
#' )
#' round(SummarizedExperiment::rowData(se)$curveB[1, ], 2)
#'
#' @export
simulateCurves <- function(
    nFeatures = 1000L,
    times = seq(0, 44, by = 4),
    nRep = 2L,
    period = 24,
    prop = c(
        arrhythmic = 0.5,
        unchanged = 0.2,
        change = 0.1,
        gain = 0.1,
        loss = 0.1
    ),
    dispersion = 0.05,
    individualSD = 0,
    gaps = NULL,
    dispersionSD = 0,
    minDiff = c(0.5, 3),
    levelRange = c(5, 10),
    waveform = cos,
    individualAmpSD = 0
) {
    stopifnot(
        length(dispersionSD) == 1L,
        dispersionSD >= 0,
        length(minDiff) == 2L,
        minDiff >= 0,
        minDiff <= c(1.5, 8),
        length(levelRange) == 2L,
        levelRange[1] <= levelRange[2],
        is.function(waveform),
        length(period) %in% 1:2,
        period > 0,
        length(individualAmpSD) == 1L,
        individualAmpSD >= 0
    )
    if ("same" %in% names(prop)) {
        stop("the category `same` is now `unchanged`: rename it in `prop`")
    }
    wave <- .scaleWaveform(waveform)
    P <- rep_len(period, 2L)
    n <- nFeatures
    tt <- rep(rep(times, each = nRep), 2)
    g <- factor(rep(c("A", "B"), each = length(times) * nRep))
    truth <- sample(names(prop), n, replace = TRUE, prob = prop)
    ampA <- stats::runif(n, 0.5, 1.5)
    phA <- stats::runif(n, 0, P[1])
    ch <- truth == "change"
    ampB <- ampA * ifelse(ch, stats::runif(n, 0.5, 2), 1)
    phB <- (phA +
        ifelse(
            ch,
            sample(c(-1, 1), n, TRUE) *
                stats::runif(n, minDiff[2], 8),
            0
        )) %%
        P[2]
    ## a gained or lost rhythm: its amplitude from (0.5, 1.5) to
    ## (minDiff[1], 1.5); exact at the default
    gl <- truth %in% c("gain", "loss")
    ampA[gl] <- ampB[gl] <- minDiff[1] + (ampA[gl] - 0.5) * (1.5 - minDiff[1])
    ampA[truth %in% c("arrhythmic", "gain")] <- 0
    ampB[truth %in% c("arrhythmic", "loss")] <- 0
    ## two periods: the curves differ even with the same amplitude and phase
    if (P[1] != P[2]) {
        truth[truth == "unchanged"] <- "change"
    }
    a <- cbind(ampA, ampB)[, as.integer(g)]
    ph <- cbind(phA, phB)[, as.integer(g)]
    Pg <- rep(P[as.integer(g)], each = n)
    lev <- stats::runif(n, levelRange[1], levelRange[2])
    ## the nRep replicates of a group are individuals sampled at every time
    ind <- factor(paste0(g, rep(seq_len(nRep), length(times) * 2L)))
    ii <- as.integer(ind)
    hasInd <- any(individualSD > 0) || individualAmpSD > 0
    ## one amplitude factor per individual, shared by all features
    fi <- rep(1, nlevels(ind))
    if (individualAmpSD > 0) {
        fi <- 1 + stats::rnorm(nlevels(ind), 0, individualAmpSD)
    }
    eta <- lev +
        a * wave(2 * pi * (rep(tt, each = n) - ph) / Pg) * rep(fi[ii], each = n)
    ## each individual with a random level and cosine and sine coefficient
    if (any(individualSD > 0)) {
        u <- array(
            stats::rnorm(n * nlevels(ind) * 3L, 0, individualSD),
            c(n, nlevels(ind), 3L)
        )
        w <- 2 * pi * rep(tt, each = n) / Pg
        eta <- eta + u[, ii, 1] + u[, ii, 2] * cos(w) + u[, ii, 3] * sin(w)
    }
    disp <- rep(rep_len(dispersion, 2L)[as.integer(g)], each = n)
    ## a dispersion per feature: log-normal around the common value
    if (dispersionSD > 0) {
        disp <- disp * exp(stats::rnorm(n, 0, dispersionSD))
    }
    y <- matrix(
        stats::rnbinom(length(eta), mu = 2^eta, size = 1 / disp),
        n,
        dimnames = list(paste0("f", seq_len(n)), paste0("s", seq_along(tt)))
    )
    rd <- S4Vectors::DataFrame(truth, ampA, ampB, phaseA = phA, phaseB = phB)
    ## the expected log2 mean of each group at the sampling times
    expected <- function(amp, phase, p) {
        f <- lev + amp * wave(2 * pi * outer(-phase, times, "+") / p)
        dimnames(f) <- list(NULL, as.character(times))
        f
    }
    rd$curveA <- expected(ampA, phA, P[1])
    rd$curveB <- expected(ampB, phB, P[2])
    se <- SummarizedExperiment::SummarizedExperiment(
        list(counts = y),
        colData = if (hasInd) {
            S4Vectors::DataFrame(time = tt, group = g, individual = ind)
        } else {
            S4Vectors::DataFrame(time = tt, group = g)
        },
        rowData = rd
    )
    if (length(gaps)) {
        stopifnot(hasInd, all(names(gaps) %in% levels(ind)))
        drop <- Reduce(
            `|`,
            lapply(names(gaps), \(i) {
                ind == i & tt >= gaps[[i]][1] & tt <= gaps[[i]][2]
            })
        )
        se <- se[, !drop]
    }
    se
}

## The waveform, a function of the phase angle, scaled to the range -1 to
## 1 on 1024 points of its period, so that an amplitude is half the
## peak-to-trough range. The values keep the shape of the angles (a matrix
## stays a matrix, whatever the waveform returns). The cosine stays the
## cosine, bit for bit.
.scaleWaveform <- function(waveform) {
    x <- seq(0, 2 * pi, length.out = 1025L)[-1025L]
    v <- waveform(x)
    if (!is.numeric(v) || length(v) != length(x)) {
        stop(
            "'waveform' must return one number for each phase angle",
            call. = FALSE
        )
    }
    r <- range(v)
    if (!all(is.finite(r)) || r[2] <= r[1]) {
        stop(
            "'waveform' must be a non-constant function of the phase angle",
            call. = FALSE
        )
    }
    \(x) {
        x[] <- (waveform(x) - (r[1] + r[2]) / 2) / ((r[2] - r[1]) / 2)
        x
    }
}
