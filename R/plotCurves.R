#' Plot a feature's data and fitted curves
#'
#' @param res Output of [compareCurves()].
#' @param feature Row name or index.
#' @param col Colours for the two groups.
#' @param level Coverage of the pointwise confidence bands, from the
#'     coefficient covariance of the fit with t quantiles on its degrees
#'     of freedom (`metadata(res)$df`; normal quantiles for fits without,
#'     as DESeq2's); `NA` for none. The curves and bands are those of the
#'     fit for `"mash"` too, not posterior ones.
#' @param lfsrLevel Shade the times at which the curves credibly differ by
#'     more than `ampCutoff` (as `hoursDiff` of [compareCurves()]): for
#'     `method = "mash"` the times whose Bayesian FDR of a change of that
#'     size is below this level, otherwise where the simultaneous band of
#'     the change curve (Scheffe or max-t and the degrees of freedom, as
#'     in the fit) at level
#'     `1 - lfsrLevel`, adjusted for the selection of the DiffR features as
#'     `hoursDiff` is, excludes `[-ampCutoff, ampCutoff]`; `NA` for none.
#'     Only features called DiffR (categories change, gain and loss) are
#'     shaded, as `hoursDiff` is 0 for the others: the times are flagged
#'     within a feature, and only the calls control the error rate over
#'     features.
#' @param deriv Order of the derivative to plot (Ramsay and Silverman
#'     2005, ch. 5). For `deriv > 0` the data are not drawn and the shading
#'     marks where the simultaneous band of the derivative of the change
#'     curve excludes zero (the mash probabilities are of the curve itself).
#' @param ... Passed to [graphics::plot()].
#'
#' @details With a periodic basis of one period the curves and bands are
#'     drawn over whole cycles, from the start of the cycle of the first
#'     sample to the end of that of the last. The basis defines the curves
#'     there too, and the bands show how well the samples determine them.
#'     With another basis they are drawn between the first and the last
#'     sample. `xlim` in `...` sets the axis.
#'
#' @return `NULL`, invisibly; called for the plot. With a batch term the
#'     curves are drawn for the reference batch. A group without a curve
#'     (no reads, or too few for a curve: `NA` in the table, as `ampA`)
#'     has its points (unless a drift of the fit is not estimable) but
#'     no line and no band, and "(no curve)" in the
#'     legend; the axis is taken from what is drawn.
#'
#' @examples
#' set.seed(1)
#' res <- compareCurves(simulateCurves(100))
#' plotCurves(res, which(res$category == "change")[1])
#'
#' @export
plotCurves <- function(
      res, feature,
      col = c("#1b6ca8", "#d1495b"), level = 0.95, lfsrLevel = 0.05, deriv = 0L, ...
) {
    md <- S4Vectors::metadata(res)
    i <- if (is.character(feature)) match(feature, rownames(res)) else feature
    if (length(i) != 1L || is.na(i)) {
        stop("'feature' must identify one row of 'res'")
    }
    if (isTRUE(md$filtered[i])) {
        stop("feature '", rownames(res)[i], "' was set aside by the filter ",
            "of compareCurves(): it has no fit to draw")
    }
    ngrid <- 200L
    ## several periods: enough points to draw the shortest cycle
    if (.multiPeriod(md$basis)) ngrid <- max(ngrid, ceiling(16 * diff(range(md$time)) / min(md$basis$period)))
    ## a periodic basis defines the curves over whole cycles
    rng <- range(md$time)
    if (.periodic(md$basis)) {
        P <- md$basis$period
        rng <- P * c(floor(rng[1] / P), ceiling(rng[2] / P))
    }
    tg <- seq(rng[1], rng[2], length.out = ngrid)
    Bg <- .evalBasis(md$basis, tg, deriv)
    K <- ncol(Bg)
    p <- ncol(md$coef)
    ## rows of the design for each group (reference batch)
    XA <- cbind(deriv == 0, 0, Bg, 0 * Bg, matrix(0, ngrid, p - 2 - 2 * K))
    XB <- cbind(deriv == 0, deriv == 0, 0 * Bg, Bg, matrix(0, ngrid, p - 2 - 2 * K))
    cf <- md$coef[i, ]
    V <- md$vcov[i, , ]
    z <- stats::qt(1 - (1 - level) / 2, md$df[i] %||% Inf)
    ## the columns of the groups without a curve (level, curve, drift):
    ## their NA coefficients (limma, a group without observations) do not
    ## reach the other group's curve (0 * NA); any other NA coefficient
    ## (a batch, a group's own aliased drift) keeps the curve NA
    lv <- levels(md$group)
    trn <- c("trendA", "trendB", make.names(sprintf("trend_%s", lv[-(1:2)])))
    free <- unlist(lapply(seq_along(lv), \(k) {
        j <- md$gcols$basis[[k]]
        if (!is.na(.estimable(md$coef[i, , drop = FALSE],
            md$vcov[i, , , drop = FALSE], j
        )[1L, 1L])) {
            return(NULL)
        }
        c(stats::na.omit(md$gcols$level[k]), j,
            which(colnames(md$coef) == trn[k])
        )
    }))
    band <- function(X) {
        zero <- colSums(X != 0) == 0
        unused <- which(zero & is.na(cf))
        if (length(unused) && all(unused %in% free)) {
            nz <- colSums(X != 0) > 0
            X <- X[, nz, drop = FALSE]
            f <- drop(X %*% cf[nz])
            se <- if (is.na(level)) 0 else sqrt(rowSums((X %*% V[nz, nz]) * X))
        } else {
            f <- drop(X %*% cf)
            se <- if (is.na(level)) 0 else sqrt(rowSums((X %*% V) * X))
        }
        cbind(f, f - z * se, f + z * se)
    }
    fA <- band(XA)
    fB <- band(XB)
    ## a group without a curve (no reads, or a curve that is not
    ## estimable: NA in the table) has no line and no band (#175)
    has <- vapply(1:2, \(k) {
        !is.na(.estimable(md$coef[i, , drop = FALSE],
            md$vcov[i, , , drop = FALSE], 2L + (k - 1L) * K + seq_len(K)
        )[1L, 1L])
    }, NA) & c(!anyNA(fA[, 1]), !anyNA(fB[, 1]))
    y <- md$logNorm[i, ]
    ## compareCurves(trend = TRUE): the data without the fitted drift
    tr <- grep("^trend", colnames(md$coef))
    if (length(tr)) y <- y - drop(md$design[, tr, drop = FALSE] %*% md$coef[i, tr])
    if (deriv) y[] <- NA
    ## the samples of the contrast pair (the first two groups)
    pair <- as.integer(md$group) <= 2L
    y[!pair] <- NA
    ## the axis from what is drawn; nothing to draw (a derivative where
    ## neither group has a curve): an axis around zero
    v <- c(y, if (has[1]) fA, if (has[2]) fB)
    yl <- if (any(is.finite(v))) range(v, na.rm = TRUE) else c(-1, 1)
    ## defaults that ... may override (main, xlab, ...)
    do.call(graphics::plot, utils::modifyList(list(
        x = md$time, y = y, col = col[md$group], pch = 16, xlim = rng,
        ylim = yl, xlab = "time",
        ylab = if (deriv) paste("derivative of order", deriv) else "log2 normalized expression",
        main = paste(c(rownames(res)[i], as.character(res$category[i])),
            collapse = ": "
        )
    ), list(...)))
    ## only DiffR features are shaded, as only they have hours in hoursDiff
    dr <- res$category[i] %in% c("change", "gain", "loss")
    if (dr && !is.na(lfsrLevel) && !anyNA(cf[c(3:(2 + 2 * K))])) {
        .plotShading(md, i, cf, V, K, ngrid, lfsrLevel, deriv)
    }
    for (k in which(has)) {
        f <- list(fA, fB)[[k]]
        graphics::polygon(c(tg, rev(tg)), c(f[, 2], rev(f[, 3])),
            col = grDevices::adjustcolor(col[k], 0.2), border = NA
        )
        graphics::lines(tg, f[, 1], col = col[k], lwd = 2)
    }
    lab <- levels(md$group)[1:2]
    lab[!has] <- paste(lab[!has], "(no curve)")
    graphics::legend("topright", lab,
        col = col, pch = 16,
        lwd = 2, bty = "n"
    )
    invisible(NULL)
}

## The shading of plotCurves(): the times at which the curves of feature
## i differ, as grey bands in the open plot.
.plotShading <- function(md, i, cf, V, K, ngrid, lfsrLevel, deriv) {
    ex <- if (!deriv) md$mash$exceed
    ## the size the change must credibly exceed (as hoursDiff; 0 for
    ## derivatives, which are on another scale)
    delta <- if (deriv) 0 else md$ampCutoff %||% 0
    b <- md$basis
    periodic <- .periodic(b)
    if (!is.null(ex)) {
        tl <- md$mash$lfsrTime
        on <- which(.lfdrQ(1 - ex[i, ]) < lfsrLevel)
    } else {
        tl <- .grid(b, ngrid)
        iA <- 2 + seq_len(K)
        iB <- iA + K
        Vd <- V[iB, iB] + V[iA, iA] - V[iA, iB] - V[iB, iA]
        bd <- .changeBand(b, matrix(cf[iB] - cf[iA], 1), array(Vd, c(1, K, K)), tl,
            1 - lfsrLevel * (md$bandSelect %||% 1), deriv,
            type = md$band %||% "scheffe", df = md$df[i] %||% Inf
        )
        on <- which(bd$lower > delta | bd$upper < -delta)
    }
    step <- .gridStep(b, tl)
    off <- if (!length(on)) {
        numeric(0)
    } else if (periodic) {
        b$period * seq(floor(min(md$time) / b$period), ceiling(max(md$time) / b$period))
    } else {
        0
    }
    u <- graphics::par("usr")
    for (o in off) {
        graphics::rect(tl[on] + o, u[3], tl[on] + o + step, u[4],
            col = grDevices::adjustcolor("grey50", 0.15), border = NA
        )
    }
}
