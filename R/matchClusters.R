#' Match the clusters of two results of clusterCurves()
#'
#' The numbers that [clusterCurves()] gives its clusters belong to one
#' result: a second fit (another group or condition, other features,
#' another `K` or seed) numbers its
#' clusters anew, and cluster 2 of one is not cluster 2 of the other
#' (the label switching of mixtures, Stephens 2000). `matchClusters()`
#' pairs the clusters of two results so that the sum of the distances
#' between the pairs is the smallest possible.
#'
#' Which distance is used depends on the features. When both results
#' have the same features (the same row names, none twice), clusters are
#' compared by their members: the posterior probabilities `prob` of the
#' features in a cluster of `a` and in a cluster of `b`, by the
#' Kullback-Leibler divergence of the second from the first, as in the
#' relabelling of Stephens (2000). The distance of a pair is its part of
#' the divergence, \eqn{\sum_j [p_j \log(p_j / q_j) - p_j + q_j] / J}
#' over the \eqn{J} features with probabilities in both results. It is
#' not negative and 0 for equal columns, and the parts sum to the
#' divergence between the two results when all clusters are paired.
#' Probabilities are bounded below at `.Machine$double.eps`, so a feature
#' that is certain of one cluster in `a` and of another in `b` adds about
#' \eqn{36 / J}. Otherwise clusters are compared by their mean curves
#' (`metadata()$meanCurve`): the distance is the root of the mean squared
#' difference of the two curves over the grid, every point of the grid
#' with the same weight. For a periodic basis of one period this
#' approximates the L2 distance of the curves in the scale of
#' [clusterCurves()] (it is that distance for a Fourier basis of fewer
#' than 48 harmonics). The two results must then have the same grid
#' (`metadata()$grid`) and the same `shape`. Two fits with the same
#' basis have the same grid: that of a periodic basis of one period is
#' its cycle, any other grid is over the range of the times. Only the
#' grid is compared, not the bases. Whether the curves
#' of the two results are of one kind (`curves`) is not checked: those of
#' one group are matched with those of another, and it is for the user
#' to say whether a difference curve compares with the curve of a group.
#' The row numbers that a fit of an input without row names has as row
#' names do not identify features, so results of such fits are always
#' compared by their mean curves.
#'
#' The assignment is exact: dynamic programming over the subsets of the
#' clusters of the result that has more of them, with at most 16
#' clusters in a result. With unequal numbers of clusters every cluster of the
#' smaller result is paired, and the clusters of the other that are left
#' over have no counterpart. A pair with a large distance is no
#' counterpart either: every cluster is given the best partner there is,
#' whether or not the two are alike, so read the distances
#' (`metadata()$distances` has those of all pairs). Of several pairings
#' whose sums are equal as computed (all distances 0, say), the first in
#' the order of the clusters of the result with fewer clusters (of `a`
#' when the numbers are equal) is returned: its first cluster has the
#' lowest partner that a best pairing allows, then its second, and so
#' on. Sums that differ by rounding only are not taken as equal.
#'
#' Cluster `0` takes no part in the assignment and does not count among
#' the 16: it is paired with cluster `0` of the other result, and has no
#' counterpart where the other result has none. It is the flat component,
#' or with `shape = TRUE` the curves without a usable shape, which have
#' no mean curve: their distance by mean curves is `NA`.
#'
#' The labels of `b` are not changed. With `m <- matchClusters(a, b)`,
#' `m$a[match(b$cluster, m$b, incomparables = NA)]` gives the clusters of
#' `b` under the numbers of `a` (`incomparables`, so that a feature
#' without a cluster is not given a cluster of `a` that has no
#' counterpart).
#'
#' @param a,b Two results of [clusterCurves()].
#'
#' @return A `DataFrame` with a row per cluster of `a`, followed by the
#'     clusters of `b` without a counterpart: `a` and `b` (the labels of
#'     the two clusters of a pair; `NA` where a cluster has no
#'     counterpart), `distance` and `kind` (`"KL"`, the part of the
#'     Kullback-Leibler divergence, for results with the same features,
#'     or `"L2"`, the distance of the mean curves). `metadata()` holds
#'     `distances` (the distances of all pairs, clusters of `a` by
#'     clusters of `b`) and `features` (the number of features the
#'     divergence is taken over; `NA` with `"L2"`).
#'
#' @references Stephens M (2000). Dealing with label switching in mixture
#'     models. J R Stat Soc B 62:795-809.
#'     doi:10.1111/1467-9868.00265
#'
#' @examples
#' set.seed(1)
#' res <- compareCurves(simulateCurves(300))
#' ## the same features in two and in three clusters
#' a <- clusterCurves(res, K = 2, nstart = 1)
#' b <- clusterCurves(res, K = 3, nstart = 1)
#' m <- matchClusters(a, b)
#' m
#' S4Vectors::metadata(m)$distances
#' ## the clusters of b under the numbers of a
#' inA <- m$a[match(b$cluster, m$b, incomparables = NA)]
#' table(a = a$cluster, b = inA, useNA = "ifany")
#'
#' @export
matchClusters <- function(a, b) {
    ma <- .mcResult(a, "a")
    mb <- .mcResult(b, "b")
    la <- setdiff(colnames(a$prob), "0")
    lb <- setdiff(colnames(b$prob), "0")
    if (max(length(la), length(lb)) > 16L) {
        stop(
            "matchClusters() pairs at most 16 clusters a result ('a' has ",
            length(la),
            ", 'b' has ",
            length(lb),
            ")"
        )
    }
    at <- .mcAlign(a, ma, b, mb)
    features <- NA_integer_
    if (is.null(at)) {
        D <- .mcCurveDistance(a, ma, b, mb)
    } else {
        ok <- !rowSums(is.na(a$prob)) & !rowSums(is.na(b$prob))[at]
        features <- sum(ok)
        if (!features) {
            stop("no feature has probabilities in both 'a' and 'b'")
        }
        D <- .mcDivergence(
            a$prob[ok, , drop = FALSE],
            b$prob[at[ok], , drop = FALSE]
        )
    }
    ## the clusters of the smaller result are the rows of the assignment
    C <- D[la, lb, drop = FALSE]
    wide <- length(la) <= length(lb)
    to <- .assignSubsets(if (wide) C else t(C))
    allA <- colnames(a$prob)
    allB <- colnames(b$prob)
    partner <- stats::setNames(rep(NA_character_, length(allA)), allA)
    if (wide) {
        partner[la] <- lb[to]
    } else {
        partner[la[to]] <- lb
    }
    if ("0" %in% allA && "0" %in% allB) {
        partner["0"] <- "0"
    }
    ## the clusters of 'a' in their order, then those of 'b' left over
    rest <- setdiff(allB, partner)
    ca <- c(allA, rep(NA_character_, length(rest)))
    cb <- c(unname(partner), rest)
    out <- S4Vectors::DataFrame(
        a = ca,
        b = cb,
        distance = D[cbind(match(ca, allA), match(cb, allB))],
        kind = rep(if (is.null(at)) "L2" else "KL", length(ca))
    )
    S4Vectors::metadata(out) <- list(distances = D, features = features)
    out
}

## The rows of 'b' in the order of those of 'a' when the two results have
## the same features (the same row names, none twice), otherwise NULL.
## The row numbers of a fit of an input without row names
## (metadata()$rowNumbers) are not names of features.
.mcAlign <- function(a, ma, b, mb) {
    ia <- rownames(a)
    ib <- rownames(b)
    if (
        isTRUE(ma$rowNumbers) ||
            isTRUE(mb$rowNumbers) ||
            is.null(ia) ||
            anyDuplicated(ia) ||
            anyDuplicated(ib) ||
            length(ia) != length(ib) ||
            !all(ia %in% ib)
    ) {
        return(NULL)
    }
    match(ia, ib)
}

## The metadata() of a result of clusterCurves(), or an error that names
## the argument.
.mcResult <- function(x, arg) {
    md <- if (inherits(x, "DataFrame")) S4Vectors::metadata(x)
    if (
        is.null(md$meanCurve) ||
            is.null(md$grid) ||
            !is.matrix(x$prob) ||
            is.null(colnames(x$prob))
    ) {
        stop("'", arg, "' must be a result of clusterCurves()", call. = FALSE)
    }
    if (!ncol(md$meanCurve)) {
        stop(
            "'",
            arg,
            "' has no clusters (shape = TRUE: too few curves passed the gate), ",
            "so there is nothing to pair",
            call. = FALSE
        )
    }
    md
}

## The parts of the Kullback-Leibler divergence of the columns of Q from
## those of P (features x clusters, the same features in the rows): for
## every pair of columns sum_j [p log(p / q) - p + q] / J, with p and q
## bounded below at the machine epsilon. Each part is at least 0, and over
## a pairing of all columns of two matrices with rows that sum to 1 the
## parts sum to the divergence sum_jk p_jk log(p_jk / q_jk) / J.
.mcDivergence <- function(P, Q) {
    P <- pmax(P, .Machine$double.eps)
    Q <- pmax(Q, .Machine$double.eps)
    D <- colSums(P * log(P)) -
        colSums(P) -
        crossprod(P, log(Q)) +
        rep(colSums(Q), each = ncol(P))
    pmax(D, 0) / nrow(P)
}

## The distances between the mean curves of two results (clusters of a x
## clusters of b): the root of the mean squared difference over the grid,
## every point of the grid with the same weight. For a periodic basis of
## one period this approximates the L2 distance as .centredGram()
## normalises it (a Fourier basis of fewer than 48 harmonics: equal).
## The flat component (cluster 0 without 'shape') is the curve that is 0;
## cluster 0 of 'shape' has no curve.
.mcCurveDistance <- function(a, ma, b, mb) {
    ## relative to the span of the grids (the larger of the two, so that
    ## the order of 'a' and 'b' is of no account), not to the size of
    ## their times
    ga <- ma$grid
    gb <- mb$grid
    span <- max(diff(range(ga)), diff(range(gb)))
    if (length(ga) != length(gb) || any(abs(ga - gb) > 1e-8 * span)) {
        stop(
            "the mean curves of 'a' and 'b' are on different grids ",
            "(metadata()$grid): fit the two with the same basis (a ",
            "periodic basis of one period: the same period; any other ",
            "basis: also the same time range)",
            call. = FALSE
        )
    }
    if (!identical(isTRUE(ma$shape), isTRUE(mb$shape))) {
        stop(
            "'a' and 'b' differ in 'shape': their mean curves are not on ",
            "one scale",
            call. = FALSE
        )
    }
    curves <- function(x, md) {
        z <- if (isTRUE(md$shape)) NA_real_ else 0
        cbind(if ("0" %in% colnames(x$prob)) z, md$meanCurve)
    }
    A <- curves(a, ma)
    B <- curves(b, mb)
    D <- vapply(
        seq_len(ncol(B)),
        \(k) sqrt(colMeans((A - B[, k])^2)),
        numeric(ncol(A))
    )
    matrix(
        D,
        ncol(A),
        ncol(B),
        dimnames = list(colnames(a$prob), colnames(b$prob))
    )
}

## The assignment of every row of a cost matrix to a column of its own
## with the smallest sum of costs (rows <= columns <= 16), exact, by
## dynamic programming over the subsets of the columns: h(U), the cost of
## the best assignment of the rows after the first r to columns outside
## the set U of r columns, is the smallest cost[r + 1, j] + h(U + j) over
## the columns j outside U, and 0 when U has as many columns as there are
## rows. U is a bit mask (column j is bit j - 1) and h is stored at U + 1.
## The rows then take their columns in order, each the first column that
## attains h: of several assignments with the smallest sum (equal as
## computed; sums that differ by rounding are not ties) this is the first
## by the column of row 1, then of row 2, and so on. Unequal numbers
## of rows and columns need no case of their own. Returns the column of
## each row.
.assignSubsets <- function(cost) {
    n <- nrow(cost)
    m <- ncol(cost)
    if (!n) {
        return(integer(0))
    }
    if (!all(is.finite(cost))) {
        stop("a distance between clusters is not finite", call. = FALSE)
    }
    bit <- bitwShiftL(1L, seq_len(m) - 1L)
    h <- numeric(2^m)
    nxt <- integer(2^m)
    for (r in rev(seq_len(n)) - 1L) {
        U <- if (r) .subsetsOfSize(m, r) else 0L
        best <- rep(Inf, length(U))
        arg <- integer(length(U))
        for (j in seq_len(m)) {
            free <- which(bitwAnd(U, bit[j]) == 0L)
            v <- cost[r + 1L, j] + h[U[free] + bit[j] + 1L]
            less <- v < best[free]
            best[free[less]] <- v[less]
            arg[free[less]] <- j
        }
        h[U + 1L] <- best
        nxt[U + 1L] <- arg
    }
    to <- integer(n)
    u <- 0L
    for (r in seq_len(n)) {
        to[r] <- nxt[u + 1L]
        u <- u + bit[to[r]]
    }
    to
}

## All sets of r of m elements as bit masks, in increasing order, by
## Gosper's hack: the next larger number with the same count of bits. With
## c the lowest bit of x and y = x + c, it is y | (((x ^ y) >> 2) / c).
.subsetsOfSize <- function(m, r) {
    out <- integer(choose(m, r))
    x <- bitwShiftL(1L, r) - 1L
    for (i in seq_along(out)) {
        out[i] <- x
        c <- bitwAnd(x, -x)
        y <- x + c
        x <- bitwOr(bitwShiftR(bitwXor(x, y), 2L) %/% c, y)
    }
    out
}
