#' Values of the fitted curves at chosen times
#'
#' The fitted curve of every group at the times asked for, with pointwise
#' standard errors, and the differences between the groups. By default
#' each difference is a group's curve minus the mean curve of all groups,
#' so that they sum to zero at every time; with `ref`, they are each other
#' group's curve minus that of `ref`. The curves are those of
#' [plotCurves()]: of the fit (for `method = "mash"` too, not posterior
#' ones), for the reference batch and without the drift of
#' `trend = TRUE`.
#'
#' @param res Output of [compareCurves()].
#' @param times Times at which the curves are evaluated; with a
#'     `"bspline"` basis, within its range.
#' @param features Row names, or a logical or integer index, of rows of
#'     `res`; `NULL` for all.
#' @param ref `NULL`, or one level of the group factor: the reference of
#'     the differences (see Description).
#' @param deriv Order of the derivative, as in [plotCurves()]: the
#'     derivatives with respect to time of the curves and of their
#'     differences.
#'
#' @return A `DataFrame` with one row per feature and time, ordered by
#'     feature, with columns `feature` and `time` and four matrix columns:
#'     `curve` and `curveSE`, one column per group named by its level (the
#'     fitted log2 normalized expression and its standard error), and
#'     `diff` and `diffSE`, one column per group, or per group other than
#'     `ref`. The standard errors come from the coefficient covariance of
#'     the fit. A pointwise interval is the value plus or minus
#'     `qt(1 - (1 - level) / 2, df)` standard errors, with the degrees of
#'     freedom of the feature in `metadata(res)$df` (normal quantiles
#'     where there are none), as the bands of [plotCurves()]. `NA` where a
#'     group's curve is not estimable (a group without reads, or with
#'     too few for a curve: `NA` in the table, as `ampA`), for that
#'     group's curve and the differences with it, and without `ref` then
#'     for every difference of the feature. A selection without features gives
#'     the
#'     table without rows.
#'
#' @examples
#' set.seed(1)
#' res <- compareCurves(simulateCurves(100))
#' cv <- curveValues(res, times = c(0, 6, 12, 18), features = 1:2)
#' cv
#' cv$curve[, "B"]
#' ## the rate of change (log2 per hour) of the difference B minus A
#' curveValues(res, 6, features = 1:2, ref = "A", deriv = 1L)$diff
#'
#' @export
curveValues <- function(res, times, features = NULL, ref = NULL, deriv = 0L) {
    md <- S4Vectors::metadata(res)
    b <- md$basis
    stopifnot(
        is.numeric(times), length(times) > 0L, all(is.finite(times)),
        length(deriv) == 1L, deriv >= 0, deriv == round(deriv)
    )
    if (b$type == "bspline" && any(times < b$range[1] | times > b$range[2])) {
        stop(
            "'times' must lie within the range of the basis, ",
            b$range[1], " to ", b$range[2]
        )
    }
    i <- .featureRows(features, res)
    lv <- levels(md$group)
    if (!is.null(ref) && !(length(ref) == 1L && ref %in% lv)) {
        stop("'ref' must be one level of the groups: ", toString(lv))
    }
    Bg <- .evalBasis(b, times, deriv)
    ## the design rows of each group at the times, for the reference batch
    X <- lapply(seq_along(lv), \(k) {
        x <- matrix(0, length(times), ncol(md$coef))
        if (!deriv) x[, stats::na.omit(c(1L, md$gcols$level[k]))] <- 1
        x[, md$gcols$basis[[k]]] <- Bg
        x
    })
    D <- if (is.null(ref)) {
        m <- Reduce(`+`, X) / length(X)
        lapply(X, \(x) x - m)
    } else {
        r <- match(ref, lv)
        lapply(X[-r], \(x) x - X[[r]])
    }
    md$coef <- md$coef[i, , drop = FALSE]
    md$vcov <- md$vcov[i, , , drop = FALSE]
    ## a group without a curve (no reads, or a curve that is not
    ## estimable, as ampA and ampB of the table are NA): NA for its curve
    ## and the differences with it, without ref for every difference
    ## (#175); on the values, since a time where the basis is zero leaves
    ## the curve's coefficients out of .curveRows()
    no <- if (!length(i)) logical(0) else vapply(md$gcols$basis, \(j) {
        is.na(.estimable(md$coef, md$vcov, j)[, 1L])
    }, logical(length(i)))
    ## the NA coefficients of a group without observations (limma) do not
    ## reach the other groups (an aliased group level); those of a batch do
    gc <- c(stats::na.omit(md$gcols$level), unlist(md$gcols$basis))
    na <- is.na(md$coef)
    na[, -gc] <- FALSE
    md$coef[na] <- 0
    nv <- is.na(md$vcov)
    nv[, -gc, -gc] <- FALSE
    md$vcov[nv] <- 0
    cv <- .curveRows(md, seq_along(i), X, lv)
    dv <- .curveRows(md, seq_along(i), D,
        if (is.null(ref)) lv else setdiff(lv, ref)
    )
    no <- matrix(no, length(i), length(lv))
    no <- no[rep(seq_along(i), each = length(times)), , drop = FALSE]
    nd <- if (is.null(ref)) {
        matrix(rowSums(no) > 0, nrow(no), length(lv))
    } else {
        no[, -match(ref, lv), drop = FALSE] | no[, match(ref, lv)]
    }
    cv$value[no] <- NA
    cv$se[no] <- NA
    dv$value[nd] <- NA
    dv$se[nd] <- NA
    out <- S4Vectors::DataFrame(
        feature = rep(rownames(res)[i] %||% as.character(i),
            each = length(times)
        ),
        time = rep(times, length(i))
    )
    out$curve <- cv$value
    out$curveSE <- cv$se
    out$diff <- dv$value
    out$diffSE <- dv$se
    out
}

## The rows of res that features names: NULL for all, row names, a logical
## or an integer index (negative too).
.featureRows <- function(features, res) {
    i <- if (is.null(features)) {
        seq_len(nrow(res))
    } else if (is.character(features)) {
        match(features, rownames(res))
    } else if (is.logical(features)) {
        which(rep_len(features, nrow(res)) %in% TRUE)
    } else {
        seq_len(nrow(res))[features]
    }
    if (anyNA(i) || any(i < 1L | i > nrow(res))) {
        stop("'features' must identify rows of 'res'")
    }
    i
}

## Values and standard errors of the design rows L[[k]] (times x
## coefficients) for features i, one column per element of L, rows by
## feature and then time. Only the columns that a row set uses enter, so
## that the NA coefficients of a group without observations (limma) reach
## only what involves that group.
.curveRows <- function(md, i, L, nm) {
    n <- length(i) * nrow(L[[1]])
    r <- lapply(L, \(x) {
        nz <- which(colSums(x != 0) > 0)
        x <- x[, nz, drop = FALSE]
        q <- length(nz)
        ## the quadratic forms x V x' of all times at once: vec(V) times
        ## the row-wise products of x with itself
        xx <- x[, rep(seq_len(q), q), drop = FALSE] *
            x[, rep(seq_len(q), each = q), drop = FALSE]
        ## both dimensions given: without features a matrix of no rows
        v <- matrix(md$vcov[i, nz, nz, drop = FALSE], length(i), q * q) %*%
            t(xx)
        list(
            value = as.vector(t(md$coef[i, nz, drop = FALSE] %*% t(x))),
            se = as.vector(t(sqrt(pmax(v, 0))))
        )
    })
    list(
        value = matrix(unlist(lapply(r, `[[`, "value")), n, length(nm),
            dimnames = list(NULL, nm)
        ),
        se = matrix(unlist(lapply(r, `[[`, "se")), n, length(nm),
            dimnames = list(NULL, nm)
        )
    )
}
