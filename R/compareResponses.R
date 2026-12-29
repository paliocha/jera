#' Do two groups respond alike? Interaction contrasts of curves
#'
#' Tests, for each feature, whether the change of the curve from group A
#' to group B equals the change from C to D: the interaction contrast
#' \eqn{(f_B - f_A) - (f_D - f_C)} of a factorial design, such as
#' photoperiod x genotype ("is the response to short days the same in both
#' lines?"). The four curves come from one fit of [compareCurves()] with
#' all four groups, or from two fits with the same basis (`res2`, e.g. one
#' per species, features matched by row names such as orthogroups), whose
#' errors are then independent. Repeated levels within one fit are one
#' curve: a shared reference reduces the contrast to a pair, as
#' \eqn{(B - A) - (C - A) = B - C}.
#'
#' The contrast is additive on the log scale: two responses are the same
#' when the change curves are, as in a factorial linear model. Where the
#' reference curves themselves differ (one line peaks 3 h later than the
#' other), the same transformation of each line's own curve, such as both
#' advancing by 6 h, gives different change curves and so an interaction;
#' to compare responses as shifts and rescalings, compare the estimates
#' of [curveShift()] from the two fits instead.
#'
#' `method = "test"`: a Wald F-test of the interaction coefficients with
#' the quasi-likelihood covariance of the fit (`vcov`), on the fit's
#' residual degrees of freedom (the smaller of the two fits' for `res2`),
#' and Storey q-values. `method = "mash"`: the mixture on the interaction
#' contrast alone as for the change of a pair in [compareCurves()], with
#' the joint prior classes of the curves involved projected on it, judged
#' in the frame of their shared curve (amplitude and phase changes as
#' fixed directions; Patterson and Thompson 1971) with mixture weights by
#' rhythm stratum; `lfdr` is the posterior probability of no interaction
#' and `qInteraction` its running mean, not below the plug-in FDR of null
#' draws (as `qDiff` of [compareCurves()]; in simulations where every
#' interaction is large the true FDR at 0.05 was 0.073 without that bound
#' and is 0.048 with it). A feature `differs` when
#' `qInteraction < compareFDR` and the largest amplitude of the curves
#' involved is at least `ampCutoff`. Where a curve of the contrast is not
#' estimable (a group without counts), `"mash"` makes no statement:
#' `lfdr`, `qInteraction` and `l2Interaction` are `NA`, as the posterior
#' columns of [compareCurves()], and the feature takes no part in the
#' mixtures or their null draws. A shared reference, as A in
#' `c("A", "B", "A", "C")`, cancels and is not a curve of the contrast.
#'
#' @param res Output of [compareCurves()].
#' @param contrast Four group levels `c(A, B, C, D)`: the interaction
#'     \eqn{(B - A) - (D - C)}. Without `res2` all are levels of `res`;
#'     with `res2`, A and B are levels of `res` and C and D of `res2`.
#' @param res2 Optional second fit with the same basis.
#' @param method `"test"` or `"mash"`.
#' @param compareFDR FDR for `differs`.
#' @param ampCutoff Minimum amplitude (log2) of at least one curve
#'     involved; by default that of `res`.
#' @param BPPARAM A [BiocParallel::BiocParallelParam]; its number of
#'     workers is the number of threads.
#' @return A `DataFrame` with one row per feature: `l2Interaction` (the L2
#'     norm of the centred interaction curve, posterior mean for `"mash"`),
#'     `pInteraction` (`"test"`) or `lfdr` (`"mash"`), `qInteraction` and
#'     `differs`. `metadata()` holds `contrast`, `weights` (of the distinct
#'     curves), `method`, `coef` (the interaction coefficients, features x
#'     basis, posterior means for `"mash"`) and `pi0` (`"test"`) or `pi`
#'     (the mixture weights, `"mash"`).
#' @references
#' Patterson HD, Thompson R (1971). Recovery of inter-block information
#' when block sizes are unequal. Biometrika 58:545-554.
#'
#' Storey JD, Tibshirani R (2003). Statistical significance for genomewide
#' studies. Proc Natl Acad Sci USA 100:9440-9445.
#' @examples
#' set.seed(1)
#' ## two independent experiments with the same features: does B respond
#' ## to A alike in both?
#' a <- simulateCurves(300, nRep = 3)
#' b <- simulateCurves(300, nRep = 3)
#' ra <- compareCurves(a, method = "test")
#' rb <- compareCurves(b, method = "test")
#' ri <- compareResponses(ra, c("A", "B", "A", "B"), res2 = rb)
#' table(ri$differs)
#' @export
compareResponses <- function(
    res,
    contrast,
    res2 = NULL,
    method = c("test", "mash"),
    compareFDR = 0.05,
    ampCutoff = NULL,
    BPPARAM = BiocParallel::SerialParam()
) {
    .wholeResult(res)
    if (!is.null(res2)) {
        .wholeResult(res2, "res2")
    }
    method <- match.arg(method)
    if (!is.character(contrast) || length(contrast) != 4L) {
        stop("contrast must be four group levels c(A, B, C, D)")
    }
    md <- S4Vectors::metadata(res)
    basis <- md$basis
    ampCutoff <- ampCutoff %||% md$ampCutoff %||% 0.25
    nthreads <- BiocParallel::bpnworkers(BPPARAM)
    inp <- .crInputs(res, res2, contrast)
    w <- inp$w
    ids <- inp$ids
    coef <- inp$coef
    V <- inp$V
    df <- inp$df
    if (all(w == 0)) {
        stop("the contrast is zero: (B - A) equals (D - C) by construction")
    }
    K <- length(md$gcols$basis[[1]])
    G <- length(w)
    colnames(coef) <- NULL
    L <- kronecker(w, diag(K))
    gr <- .centredGram(basis)
    J <- length(ids)
    ok <- is.finite(rowSums(coef)) & rowSums(!is.finite(V)) == 0
    ## the largest amplitude (half the range on the grid) of the curves involved
    H <- .evalBasis(basis, .grid(basis, 100L))
    amp <- vapply(
        seq_len(G),
        \(k) {
            y <- coef[, (k - 1L) * K + seq_len(K), drop = FALSE] %*% t(H)
            (matrixStats::rowMaxs(y) - matrixStats::rowMins(y)) / 2
        },
        numeric(J)
    )
    big <- matrixStats::rowMaxs(matrix(amp, J)) >= ampCutoff
    out <- S4Vectors::DataFrame(
        l2Interaction = rep(NA_real_, J),
        row.names = ids
    )
    meta <- list(
        contrast = contrast,
        weights = stats::setNames(w, if (is.null(res2)) names(w) else contrast),
        method = method
    )
    dcoef <- matrix(
        NA_real_,
        J,
        K,
        dimnames = list(ids, colnames(md$coef)[md$gcols$basis[[1]]])
    )
    if (method == "test") {
        p <- rep(NA_real_, J)
        if (any(ok)) {
            dfo <- if (is.null(df)) Inf else df[ok]
            p[ok] <- .waldTest(
                coef[ok, , drop = FALSE],
                V[ok, , , drop = FALSE],
                dfo,
                L,
                nthreads
            )
        }
        dcoef[ok, ] <- coef[ok, , drop = FALSE] %*% L
        q <- .qvalue(p)
        out$pInteraction <- p
        out$qInteraction <- as.vector(q)
        meta$pi0 <- attr(q, "pi0")
    } else {
        cc <- .curveCoords(
            list(coef = coef, vcov = V),
            kronecker(diag(G), gr$Gh),
            seq_len(ncol(coef))
        )
        Ul <- .jointClasses(basis, G, K)$Ul
        ## no posterior statement where a curve of the contrast is not
        ## estimable (no counts in a group): its input has a huge variance
        ## and the posterior would be the prior. Such a feature takes no
        ## part in the mixtures or their null draws (as in compareCurves(),
        ## #213). A group with weight zero (a shared reference) is not in
        ## the contrast
        ne <- rowSums(!inp$est[, w != 0, drop = FALSE]) > 0
        cc$Z[ne, ] <- NA
        cc$V[,, ne] <- NA
        m <- .mashContrast(
            cc$Z,
            cc$V,
            L,
            Ul,
            df,
            nthreads,
            .harmonicPairs(basis)
        )
        out$lfdr <- m$lfdr
        out$qInteraction <- .lfdrQ(out$lfdr, m$null)
        dcoef[] <- m$posteriorMean %*% gr$Ghi
        meta$pi <- m$pi
    }
    out$l2Interaction <- sqrt(rowSums((dcoef %*% gr$Gh)^2))
    out$differs <- (out$qInteraction < compareFDR & big) %in% TRUE
    meta$coef <- dcoef
    S4Vectors::metadata(out) <- meta
    out
}

## Features of two fits (metadata md and m2) are matched by name, and the
## row numbers that the result of an input without row names has
## (metadata()$rowNumbers) are not names: stop on them.
.crNamed <- function(md, m2) {
    if (isTRUE(md$rowNumbers) || isTRUE(m2$rowNumbers)) {
        stop(
            "res and res2 need the names of their features as row ",
            "names: the row numbers of a fit of an input without row ",
            "names do not match features between two fits",
            call. = FALSE
        )
    }
}

## The inputs of compareResponses() from one fit or two: the weight w of
## each curve of the contrast, the features ids, and the coefficients
## coef of the curves with their covariance V and degrees of freedom df.
.crInputs <- function(res, res2, contrast) {
    md <- S4Vectors::metadata(res)
    basis <- md$basis
    w4 <- c(-1, 1, 1, -1)
    cols <- function(m, lev) {
        k <- match(lev, levels(m$group))
        if (anyNA(k)) {
            stop(
                sprintf(
                    "group levels not in the fit: %s",
                    paste(lev[is.na(k)], collapse = ", ")
                ),
                call. = FALSE
            )
        }
        m$gcols$basis[k]
    }
    if (is.null(res2)) {
        ## repeated levels (a shared reference) are one curve
        u <- unique(contrast)
        w <- vapply(u, \(l) sum(w4[contrast == l]), 0)
        cl <- cols(md, u)
        ids <- rownames(res)
        coef <- md$coef[, unlist(cl), drop = FALSE]
        V <- md$vcov[, unlist(cl), unlist(cl), drop = FALSE]
        df <- md$df
        est <- .estimable(md)[, match(u, levels(md$group)), drop = FALSE]
    } else {
        m2 <- S4Vectors::metadata(res2)
        if (!isTRUE(all.equal(basis, m2$basis))) {
            stop("res and res2 need the same basis", call. = FALSE)
        }
        if (contrast[1] == contrast[2] || contrast[3] == contrast[4]) {
            stop("with res2, A and B (and C and D) must differ", call. = FALSE)
        }
        .crNamed(md, m2)
        ids <- intersect(rownames(res), rownames(res2))
        if (!length(ids)) {
            stop("res and res2 share no row names", call. = FALSE)
        }
        i1 <- match(ids, rownames(res))
        i2 <- match(ids, rownames(res2))
        c1 <- unlist(cols(md, contrast[1:2]))
        c2 <- unlist(cols(m2, contrast[3:4]))
        w <- w4
        coef <- cbind(
            md$coef[i1, c1, drop = FALSE],
            m2$coef[i2, c2, drop = FALSE]
        )
        p1 <- length(c1)
        p <- p1 + length(c2)
        V <- array(0, c(length(ids), p, p))
        V[, seq_len(p1), seq_len(p1)] <- md$vcov[i1, c1, c1, drop = FALSE]
        V[, p1 + seq_along(c2), p1 + seq_along(c2)] <-
            m2$vcov[i2, c2, c2, drop = FALSE]
        est <- cbind(
            .estimable(md)[
                i1,
                match(contrast[1:2], levels(md$group)),
                drop = FALSE
            ],
            .estimable(m2)[
                i2,
                match(contrast[3:4], levels(m2$group)),
                drop = FALSE
            ]
        )
        df <- if (is.null(md$df) && is.null(m2$df)) {
            NULL
        } else {
            pmin(md$df[i1] %||% Inf, m2$df[i2] %||% Inf)
        }
    }
    list(w = w, ids = ids, coef = coef, V = V, df = df, est = est)
}
