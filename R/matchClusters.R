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
#' (`metadata()$meanCurve`): the distance is the L2 distance of the two
#' curves in the scale of [clusterCurves()], the root of the mean squared
#' difference over the grid. The two results must then have the same
#' grid, that is bases of the same period (for a basis that is not
#' periodic: the same time range), and the same `shape`.
#'
#' The assignment is exact: dynamic programming over the subsets of the
#' clusters of the result that has more of them (the best assignment of
#' the first \eqn{r} clusters of the other result to a subset of
#' \eqn{r} clusters, for every such subset), with at most 16 clusters in
#' a result. With unequal numbers of clusters every cluster of the
#' smaller result is paired, and the clusters of the other that are left
#' over have no counterpart. A pair with a large distance is no
#' counterpart either: every cluster is given the best partner there is,
#' whether or not the two are alike, so read the distances
#' (`metadata()$distances` has those of all pairs). The flat component
#' (cluster `0`) is paired with cluster `0` only.
#'
#' The labels of `b` are not changed. With `m <- matchClusters(a, b)`,
#' `m$a[match(b$cluster, m$b)]` gives the clusters of `b` under the
#' numbers of `a`.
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
#' table(a = a$cluster, b = m$a[match(b$cluster, m$b)], useNA = "ifany")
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
            length(la), ", 'b' has ", length(lb), ")"
        )
    }
    at <- .mcAlign(a, b)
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
            a$prob[ok, , drop = FALSE], b$prob[at[ok], , drop = FALSE]
        )
    }
    ## the clusters of the smaller result are the rows of the assignment
    C <- D[la, lb, drop = FALSE]
    wide <- length(la) <= length(lb)
    to <- .assignSubsets(if (wide) C else t(C))
    allA <- colnames(a$prob)
    allB <- colnames(b$prob)
    partner <- stats::setNames(rep(NA_character_, length(allA)), allA)
    if (wide) partner[la] <- lb[to] else partner[la[to]] <- lb
    if ("0" %in% allA && "0" %in% allB) partner["0"] <- "0"
    ## the clusters of 'a' in their order, then those of 'b' left over
    rest <- setdiff(allB, partner)
    ca <- c(allA, rep(NA_character_, length(rest)))
    cb <- c(unname(partner), rest)
    out <- S4Vectors::DataFrame(
        a = ca, b = cb,
        distance = D[cbind(match(ca, allA), match(cb, allB))],
        kind = rep(if (is.null(at)) "L2" else "KL", length(ca))
    )
    S4Vectors::metadata(out) <- list(distances = D, features = features)
    out
}

## The rows of 'b' in the order of those of 'a' when the two results have
## the same features (the same row names, none twice), otherwise NULL.
.mcAlign <- function(a, b) {
    ia <- rownames(a)
    ib <- rownames(b)
    if (
        is.null(ia) || anyDuplicated(ia) || anyDuplicated(ib) ||
            length(ia) != length(ib) || !all(ia %in% ib)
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
        is.null(md$meanCurve) || is.null(md$grid) || !is.matrix(x$prob) ||
            is.null(colnames(x$prob))
    ) {
        stop("'", arg, "' must be a result of clusterCurves()", call. = FALSE)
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
    D <- colSums(P * log(P)) - colSums(P) - crossprod(P, log(Q)) +
        rep(colSums(Q), each = ncol(P))
    pmax(D, 0) / nrow(P)
}

## The L2 distances between the mean curves of two results (clusters of a
## x clusters of b), normalised as in .centredGram(): the root of the mean
## squared difference over the grid. The flat component (cluster 0 without
## 'shape') is the curve that is 0; cluster 0 of 'shape' has no curve.
.mcCurveDistance <- function(a, ma, b, mb) {
    if (!isTRUE(all.equal(ma$grid, mb$grid))) {
        stop(
            "the mean curves of 'a' and 'b' are on different grids: the two",
            " fits need bases of the same period (a basis that is not",
            " periodic: the same time range)",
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
        seq_len(ncol(B)), \(k) sqrt(colMeans((A - B[, k])^2)),
        numeric(ncol(A))
    )
    matrix(D, ncol(A), ncol(B),
        dimnames = list(colnames(a$prob), colnames(b$prob))
    )
}

## The assignment of every row of a cost matrix to a column of its own
## with the smallest sum of costs (rows <= columns <= 16), exact, by
## dynamic programming over the subsets of the columns: f(S), the cost of
## the best assignment of the first r rows to the r columns of S, is the
## smallest f(S - j) + cost[r, j] over the columns j of S. S is a bit mask
## (column j is bit j - 1) and f is stored at S + 1. The best set of the
## last layer serves unequal numbers of rows and columns. Ties: the column
## of the lowest number, then the first set. Returns the column of each row.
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
    f <- rep(Inf, 2^m)
    from <- integer(2^m)
    f[1L] <- 0
    for (r in seq_len(n)) {
        S <- .subsetsOfSize(m, r)
        best <- rep(Inf, length(S))
        arg <- integer(length(S))
        for (j in seq_len(m)) {
            has <- which(bitwAnd(S, bit[j]) != 0L)
            v <- f[S[has] - bit[j] + 1L] + cost[r, j]
            less <- v < best[has]
            best[has[less]] <- v[less]
            arg[has[less]] <- j
        }
        f[S + 1L] <- best
        from[S + 1L] <- arg
    }
    s <- S[which.min(best)]
    to <- integer(n)
    for (r in rev(seq_len(n))) {
        to[r] <- from[s + 1L]
        s <- s - bit[to[r]]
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
