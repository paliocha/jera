## Fits compareCurves() on `se` with the group column relabelled (`labels`)
## and/or the columns `keep`; returns only category and qDiff, and the
## messages of its warnings as the attribute "warnings". A refit that
## fails is returned as its error, for .keepFits()
.refitLabels <- function(se, args, group, labels = NULL, keep = NULL) {
    if (!is.null(keep)) {
        se <- se[, keep]
    }
    if (!is.null(labels)) {
        se[[group]] <- labels
    }
    w <- new.env()
    res <- withCallingHandlers(
        ## the failure meant: compareCurves() stops on the design of this
        ## refit (e.g. a split that leaves a group without two individuals
        ## with their own curve) or on an argument in `...`. Only its call
        ## is caught: an error of the steps around it is not a failed
        ## refit and reaches the user as it is
        tryCatch(
            do.call(compareCurves, c(list(se), args, list(group = group))),
            error = identity
        ),
        ## the refits repeat the message about the number of splits
        jeraFewSplits = \(cnd) invokeRestart("muffleMessage"),
        jeraSilentGroup = \(cnd) invokeRestart("muffleMessage"),
        warning = \(cnd) {
            w$messages <- c(w$messages, conditionMessage(cnd))
            invokeRestart("muffleWarning")
        }
    )
    if (inherits(res, "error")) {
        return(res)
    }
    out <- S4Vectors::DataFrame(
        category = res$category,
        qDiff = res$qDiff,
        l2 = res$l2,
        row.names = rownames(res)
    )
    attr(out, "warnings") <- as.character(w$messages)
    out
}

## The worker of permuteIndividuals() and leaveOneOut(): the refit of an
## item (new group labels, or the columns to keep); the error of a refit
## that failed is returned for .keepFits(). A top-level function, so that
## a worker is not sent the calling frame.
.refitItem <- function(it, se, args, group) {
    .refitLabels(se, args, group, it$labels, it$keep)
}

## The refits of a diagnostic: the first (the real design) must succeed;
## the others that fail (e.g. a split leaving a group without two
## individuals with their own curve, for random = TRUE) are left out, with
## a warning. Returns the successful fits and the labels of the failed ones.
.keepFits <- function(fits, labels) {
    bad <- vapply(fits, inherits, TRUE, "error")
    if (bad[1L]) {
        stop(conditionMessage(fits[[1L]]), call. = FALSE)
    }
    if (all(bad[-1L])) {
        stop("all refits failed: ", conditionMessage(fits[[2L]]), call. = FALSE)
    }
    if (any(bad)) {
        warning(
            sprintf(
                "%d of %d refits failed and are left out (%s): %s",
                sum(bad),
                length(bad) - 1L,
                paste(labels[bad], collapse = ", "),
                paste(
                    unique(vapply(fits[bad], conditionMessage, "")),
                    collapse = "; "
                )
            ),
            call. = FALSE
        )
    }
    list(fits = fits[!bad], failed = labels[bad], ok = !bad)
}

## Individuals (units) of a design nested in the groups; `pair` marks
## the units of the contrast pair (compareCurves' `contrast`, by default
## the first two levels), the only ones resampled: the other groups stay
## in every refit
.units <- function(se, individual, group, contrast = NULL) {
    cd <- SummarizedExperiment::colData(se)
    if (is.null(cd[[individual]]) || anyNA(cd[[individual]])) {
        stop(
            "colData column '",
            individual,
            "' must exist without NAs",
            call. = FALSE
        )
    }
    ind <- factor(cd[[individual]])
    g <- factor(cd[[group]])
    if (nlevels(g) < 2L || anyNA(g)) {
        stop(
            "colData column '",
            group,
            "' must have two or more levels",
            call. = FALSE
        )
    }
    if (any(rowSums(table(ind, g) > 0) > 1)) {
        stop("individuals must be nested in the groups", call. = FALSE)
    }
    contrast <- .contrastPair(contrast, g, group)
    ug <- g[match(levels(ind), ind)]
    list(
        ind = ind,
        unitGroup = ug,
        contrast = contrast,
        pair = ug %in% contrast
    )
}

## The number of distinct splits of n units into groups of n1 and n - n1,
## the real one included; mirror images of equal sizes count once.
.nSplits <- function(n, n1) choose(n, n1) / (1 + (2L * n1 == n))

## Units (indices) of the first group in the real split, then in the other
## splits with the same group sizes: all of them if there are at most nmax
## (without mirror images for equal sizes, which keep unit 1 in the first
## group), else nmax - 1 random ones
.splits <- function(n, real, nmax) {
    n1 <- length(real)
    half <- 2L * n1 == n
    canon <- function(s) sort(if (half && !1L %in% s) seq_len(n)[-s] else s)
    real <- canon(real)
    if (.nSplits(n, n1) <= nmax) {
        all <- if (half) {
            lapply(
                utils::combn(seq_len(n - 1L) + 1L, n1 - 1L, simplify = FALSE),
                \(s) c(1L, s)
            )
        } else {
            utils::combn(n, n1, simplify = FALSE)
        }
        return(c(list(real), Filter(\(s) !identical(s, real), all)))
    }
    out <- list(real)
    keys <- paste(real, collapse = " ")
    while (length(out) < nmax) {
        s <- canon(sample.int(n, n1))
        k <- paste(s, collapse = " ")
        if (!k %in% keys) {
            out[[length(out) + 1L]] <- s
            keys <- c(keys, k)
        }
    }
    out
}

#' Permuting individuals between the groups
#'
#' A diagnostic for repeated-measures designs: refits [compareCurves()]
#' with whole individuals (trees, plants; or single samples) reassigned to
#' the two groups, keeping the group sizes. Individuals keep their own
#' curves, so the DiffR calls in these mixed splits come from differences
#' between individuals and not from the groups; their number says how many
#' calls such differences alone can give.
#'
#' The units are the levels of the `colData` column `individual`, which
#' must be nested in the groups; for a design without repeated individuals
#' pass a column of sample ids. All reassignments of the units that keep
#' the group sizes are fitted (without mirror images for equal sizes) if
#' there are at most `nmax` of them; otherwise `nmax - 1` random ones and
#' the real split (drawn from the random number stream: call [set.seed()]
#' first for reproducible splits).
#'
#' Mixed splits keep part of any true group effect (a mixed group still
#' contains some units of each group), so `falseShare` is an upper bound
#' of the share of calls that individual differences can explain. It is a
#' diagnostic, not a correction, and `p` is an empirical p-value of the
#' number of DiffR features, not of any one feature.
#'
#' @param se A `SummarizedExperiment` for [compareCurves()].
#' @param individual Name of the `colData` column of the units.
#' @param group Name of the `colData` column of the two groups.
#' @param ... Further arguments of [compareCurves()] (for example `method`,
#'     `engine`, `ruv`).
#' @param random If `TRUE`, `individual` is also passed to
#'     [compareCurves()] for random individual curves (it cannot be
#'     given in `...`).
#' @param nmax Maximum number of splits, including the real one.
#' @param BPPARAM A [BiocParallel::BiocParallelParam] for the fits.
#'
#' @return A `DataFrame` with one row per split: `units` (the units of the
#'     first group, collapsed with `+`), `real`, the number of features
#'     per category and `diffR` (change, gain and loss). `metadata()`
#'     holds `falseShare` (median `diffR` of the mixed splits over the
#'     real `diffR`), `p` (empirical: (1 + mixed splits with `diffR` at
#'     least the real one) / (1 + mixed splits)), `nullFreq` (per feature,
#'     the share of mixed splits in which it is DiffR), `warnings`
#'     (messages of the warnings of the fits) and `failed` (the splits
#'     whose fit failed, e.g. with `random = TRUE` a split that leaves a
#'     group without two individuals with their own curve; they are left
#'     out and warned about).
#'
#' @examples
#' set.seed(1)
#' se <- simulateCurves(300, nRep = 3, individualSD = 0.3)
#' res <- permuteIndividuals(se, "individual",
#'     method = "test", ruv = FALSE, nmax = 5
#' )
#' res
#' S4Vectors::metadata(res)$falseShare
#'
#' @export
permuteIndividuals <- function(
    se,
    individual,
    group = "group",
    ...,
    random = FALSE,
    nmax = 50L,
    BPPARAM = BiocParallel::SerialParam()
) {
    u <- .units(se, individual, group, list(...)$contrast)
    pu <- which(u$pair)
    n <- length(pu)
    lev <- u$contrast
    sp <- .splits(n, which(u$unitGroup[pu] == lev[1L]), nmax)
    if (length(sp) < 2L) {
        stop("the design has no other split of the individuals")
    }
    args <- c(list(...), if (random) list(individual = individual))
    labels <- lapply(sp, \(s) {
        lab <- u$unitGroup
        lab[pu] <- ifelse(seq_len(n) %in% s, lev[1L], lev[2L])
        list(labels = lab[u$ind])
    })
    fits <- BiocParallel::bplapply(
        labels,
        .refitItem,
        se = se,
        args = args,
        group = group,
        BPPARAM = BPPARAM
    )
    kf <- .keepFits(
        fits,
        vapply(
            sp,
            \(s) paste(levels(u$ind)[pu][s], collapse = "+"),
            ""
        )
    )
    fits <- kf$fits
    sp <- sp[kf$ok]
    cnt <- t(vapply(fits, \(f) tabulate(f$category, 5L), integer(5L)))
    colnames(cnt) <- .categories
    res <- S4Vectors::DataFrame(
        units = vapply(
            sp,
            \(s) paste(levels(u$ind)[pu][s], collapse = "+"),
            ""
        ),
        real = seq_along(sp) == 1L,
        cnt,
        diffR = rowSums(cnt[, 3:5])
    )
    mixed <- !res$real
    S4Vectors::metadata(res) <- list(
        falseShare = stats::median(res$diffR[mixed]) / res$diffR[1L],
        p = (1 + sum(res$diffR[mixed] >= res$diffR[1L])) / (1 + sum(mixed)),
        nullFreq = rowMeans(vapply(
            fits[mixed],
            \(f) f$category %in% .categories[3:5],
            logical(nrow(fits[[1L]]))
        )),
        warnings = unique(unlist(lapply(fits, attr, "warnings"))),
        failed = kf$failed
    )
    res
}

#' Leaving out one individual at a time
#'
#' A diagnostic for repeated-measures designs: fits [compareCurves()] on
#' the full data and again without each individual in turn, and reports
#' which DiffR calls hinge on a single individual (an atypical tree or
#' plant) and which individual that is. Every group must keep at least two
#' individuals in each leave-out.
#'
#' @inheritParams permuteIndividuals
#'
#' @param minRatio Smallest share of the difference between the curves
#'     that must remain in every leave-out for a feature to count as stable.
#' @return A `DataFrame` with one row per feature: `category` (full fit),
#'     `qDiffMax` (largest `qDiff` over the leave-outs; `NA` if the feature
#'     was filtered in one of them), `l2Ratio` (for DiffR features, i.e.
#'     change, gain or loss, the smallest ratio over the leave-outs of the
#'     difference between the curves, `l2`, to that of the full fit),
#'     `stable` (DiffR and `l2Ratio >= minRatio`: the difference persists
#'     whichever individual is left out) and `driver` (for DiffR features
#'     that are not stable, the individual whose removal shrinks the
#'     difference most; otherwise `NA`). Stability is judged on the size of
#'     the difference, not on its significance: with few individuals,
#'     leaving one out costs power, and a lost call alone does not show
#'     that one individual makes the difference. `metadata()` holds
#'     `warnings`, the messages of the warnings of the fits, and `failed`,
#'     the individuals whose leave-out fit failed (left out, warned).
#'
#' @examples
#' set.seed(1)
#' se <- simulateCurves(300, nRep = 3, individualSD = 0.3)
#' res <- leaveOneOut(se, "individual", method = "test", ruv = FALSE)
#' table(res$stable, res$driver, useNA = "ifany")
#'
#' @export
leaveOneOut <- function(
    se,
    individual,
    group = "group",
    ...,
    random = FALSE,
    minRatio = 0.5,
    BPPARAM = BiocParallel::SerialParam()
) {
    u <- .units(se, individual, group, list(...)$contrast)
    units <- levels(u$ind)[u$pair]
    if (any(table(u$unitGroup[u$pair])[u$contrast] < 3L)) {
        stop("leaving out an individual would leave fewer than 2 in a group")
    }
    args <- c(list(...), if (random) list(individual = individual))
    keep <- lapply(c(list(NULL), units), \(i) {
        list(keep = if (!is.null(i)) u$ind != i)
    })
    fits <- BiocParallel::bplapply(
        keep,
        .refitItem,
        se = se,
        args = args,
        group = group,
        BPPARAM = BPPARAM
    )
    kf <- .keepFits(fits, c("none", units))
    fits <- kf$fits
    units <- units[kf$ok[-1L]]
    full <- fits[[1L]]
    diffR <- function(f) f$category %in% .categories[3:5]
    Q <- matrix(
        vapply(fits[-1L], \(f) f$qDiff, numeric(nrow(full))),
        nrow(full)
    )
    ## effect, not significance: with few individuals, leaving one out costs
    ## power, so a lost call alone does not show that one individual makes
    ## the difference; its removal shrinking the change curve does
    R <- matrix(
        vapply(fits[-1L], \(f) f$l2, numeric(nrow(full))),
        nrow(full)
    ) /
        full$l2
    R[is.na(R)] <- 0
    low <- max.col(-R, "first")
    ratio <- R[cbind(seq_len(nrow(R)), low)]
    stable <- diffR(full) & ratio >= minRatio
    res <- S4Vectors::DataFrame(
        category = full$category,
        qDiffMax = matrixStats::rowMaxs(Q),
        l2Ratio = ifelse(diffR(full), ratio, NA_real_),
        stable = stable,
        driver = ifelse(diffR(full) & !stable, units[low], NA_character_),
        row.names = rownames(full)
    )
    S4Vectors::metadata(res) <- list(
        warnings = unique(unlist(lapply(fits, attr, "warnings"))),
        failed = kf$failed
    )
    res
}
