#' Plot the data and fitted curves of features
#'
#' @param res Output of [compareCurves()].
#' @param features Row names, or a logical or integer index, of rows of
#'     `res`, as in [curveValues()]. One feature gives one plot; several
#'     give one panel each, in the order asked for, each with its own
#'     y-axis.
#' @param col Colours of the two groups.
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
#'
#' @details The curves and their standard errors are those of
#'     [curveValues()] on a grid of 200 times (more with several periods).
#'     With a periodic basis of one period the curves and bands are
#'     drawn over whole cycles, from the start of the cycle of the first
#'     sample to the end of that of the last. The basis defines the curves
#'     there too, and the bands show how well the samples determine them.
#'     With another basis they are drawn between the first and the last
#'     sample. With more than two groups the two of the contrast are
#'     drawn. The groups differ in colour and, for print in grey and for
#'     readers who do not tell the colours apart, in line type and point
#'     shape.
#'
#' @section Changing the plot:
#' The value is a ggplot, so it is changed by adding to it:
#' `+ ggplot2::labs(title = "LHY", x = "ZT (h)")` sets the title and the
#' axis labels, `+ ggplot2::coord_cartesian(xlim = c(0, 24))` the range of
#' an axis, `+ ggplot2::theme_minimal()` another theme, and
#' `+ ggplot2::facet_wrap(~feature, ncol = 1, scales = "free_y")` another
#' layout of the panels. The layers are, in this order, the shaded times,
#' the bands, the points and the curves; `ggplot2::layer_data()` returns
#' what each draws. The plot does not hold the fit, so it is small when
#' saved with `saveRDS()`.
#'
#' A plot is drawn when it is printed. At the top level that happens by
#' itself; inside a loop or a function it needs `print()`:
#' `for (f in ids) print(plotCurves(res, f))`.
#'
#' @return A ggplot. With a batch term the
#'     curves are drawn for the reference batch. A group without a curve
#'     (no reads, or too few for a curve: `NA` in the table, as `ampA`)
#'     has its points (unless its own drift is not estimable) but
#'     no line and no band, and "(no curve)" in the
#'     legend, or in the title of its panel when it has a curve in another
#'     panel; the axis is taken from what is drawn. The same holds for
#'     both groups of a feature without data in the reference level of a
#'     factor batch variable (`metadata(res)$batchReference` is `FALSE`):
#'     the level of its curves is not identified there, so the points are
#'     drawn without curves; their derivatives (`deriv` of 1 or more) are
#'     drawn.
#'
#' @examples
#' set.seed(1)
#' res <- compareCurves(simulateCurves(100))
#' plotCurves(res, which(res$category == "change")[1])
#' ## several features as panels, with another title of the x-axis
#' p <- plotCurves(res, which(res$category == "change")[1:4])
#' p + ggplot2::labs(x = "time (h)")
#'
#' @importFrom ggplot2 .data
#' @export
plotCurves <- function(
    res,
    features,
    col = c("#1b6ca8", "#d1495b"),
    level = 0.95,
    lfsrLevel = 0.05,
    deriv = 0L
) {
    .wholeResult(res)
    stopifnot("'col' must give two colours" = length(col) >= 2L)
    md <- S4Vectors::metadata(res)
    i <- if (!missing(features) && !is.null(features)) {
        unique(.featureRows(features, res))
    }
    if (!length(i)) {
        stop("'features' must identify at least one row of 'res'")
    }
    gone <- md$filtered[i] %in% TRUE
    if (any(gone)) {
        stop(
            "set aside by the filter of compareCurves(), without a fit to ",
            "draw: ",
            toString(sQuote(rownames(res)[i[gone]], FALSE))
        )
    }
    g <- .plotGrid(md)
    d <- .plotData(res, md, i, g$time, level, deriv)
    ## only DiffR features are shaded, as only they have hours in hoursDiff
    K <- length(md$gcols$basis[[1L]])
    dr <- res$category[i] %in%
        c("change", "gain", "loss") &
        !is.na(lfsrLevel) &
        !rowSums(is.na(md$coef[i, 2L + seq_len(2L * K), drop = FALSE]))
    shade <- do.call(
        rbind,
        lapply(which(dr), \(j) {
            s <- .plotShading(md, i[j], K, g, lfsrLevel, deriv)
            cbind(feature = rep(j, nrow(s)), s)
        })
    )
    ## a group without a curve in any panel says so in the legend, one
    ## with a curve in some panels in the titles of the others
    lab <- levels(md$group)[1:2]
    none <- !colSums(d$has)
    part <- !d$has & rep(!none, each = length(i))
    strip <- paste0(
        rownames(res)[i],
        ifelse(is.na(res$category[i]), "", paste0(": ", res$category[i])),
        apply(part, 1L, \(p) {
            if (any(p)) paste0(" (no curve: ", toString(lab[p]), ")") else ""
        })
    )
    lab[none] <- paste(lab[none], "(no curve)")
    .curvePlot(
        d$points,
        d$curves,
        shade,
        make.unique(strip),
        make.unique(lab),
        unname(col)[1:2],
        deriv,
        g$range,
        if (.periodic(md$basis)) md$basis$period
    )
}

## The times at which plotCurves() evaluates the curves, and their range.
.plotGrid <- function(md) {
    b <- md$basis
    ngrid <- 200L
    rng <- range(md$time)
    ## several periods: enough points to draw the shortest cycle
    if (.multiPeriod(b)) {
        ngrid <- max(ngrid, ceiling(16 * diff(rng) / min(b$period)))
    }
    ## a periodic basis defines the curves over whole cycles
    if (.periodic(b)) {
        P <- b$period
        rng <- P * c(floor(rng[1] / P), ceiling(rng[2] / P))
    }
    list(time = seq(rng[1], rng[2], length.out = ngrid), range = rng)
}

## What plotCurves() draws of features i, as long tables with the number
## of the panel in `feature` and of the group (of the contrast pair) in
## `group`: the curves of curveValues() at times tg with their pointwise
## bands, and the samples. has: whether a feature (row) has a curve of a
## group (column); a group without one (#175, #184, #186: NA from
## curveValues()) has no row in `curves`.
.plotData <- function(res, md, i, tg, level, deriv) {
    n <- length(i)
    cv <- curveValues(res, tg, features = i, deriv = deriv)
    f <- rep(seq_len(n), each = length(tg))
    z <- stats::qt(1 - (1 - level) / 2, if (is.null(md$df)) Inf else md$df[i])
    half <- rep_len(z, n)[f] * cv$curveSE[, 1:2]
    cur <- data.frame(
        feature = rep(f, 2L),
        time = rep(cv$time, 2L),
        group = rep(1:2, each = length(f)),
        curve = as.vector(cv$curve[, 1:2]),
        lower = as.vector(cv$curve[, 1:2] - half),
        upper = as.vector(cv$curve[, 1:2] + half)
    )
    has <- rowsum(+is.na(cv$curve[, 1:2, drop = FALSE]), f) == 0
    y <- md$logNorm[i, , drop = FALSE]
    g <- as.integer(md$group)
    ## compareCurves(trend = TRUE): the data without the fitted drift of
    ## each sample's own group; another group's drift (NA, aliased) is not
    ## used for these samples (#184)
    tr <- grep("^trend", colnames(md$coef))
    for (k in seq_along(tr)) {
        s <- g == k
        y[, s] <- y[, s] - outer(md$coef[i, tr[k]], md$design[s, tr[k]])
    }
    ## no data for a derivative; the samples of the contrast pair (the
    ## first two groups)
    if (deriv) {
        y[] <- NA
    }
    pts <- data.frame(
        feature = rep(seq_len(n), ncol(y)),
        time = rep(md$time, each = n),
        group = rep(g, each = n),
        value = as.vector(y)
    )
    list(
        curves = cur[!is.na(cur$curve), ],
        has = unname(has),
        points = pts[is.finite(pts$value) & pts$group <= 2L, ]
    )
}

## The shading of plotCurves(): the times at which the curves of feature
## i differ, as intervals (xmin, xmax) within the range of the grid of
## .plotGrid().
.plotShading <- function(md, i, K, grid, lfsrLevel, deriv) {
    rng <- grid$range
    ex <- if (!deriv) md$mash$exceed
    ## the size the change must credibly exceed (as hoursDiff; 0 for
    ## derivatives, which are on another scale)
    delta <- if (deriv) 0 else md$ampCutoff %||% 0
    b <- md$basis
    if (!is.null(ex)) {
        tl <- md$mash$lfsrTime
        on <- which(.lfdrQ(1 - ex[i, ]) < lfsrLevel)
    } else {
        tl <- .grid(b, length(grid$time))
        iA <- 2 + seq_len(K)
        iB <- iA + K
        cf <- md$coef[i, ]
        V <- md$vcov[i, , ]
        Vd <- V[iB, iB] + V[iA, iA] - V[iA, iB] - V[iB, iA]
        bd <- .changeBand(
            b,
            matrix(cf[iB] - cf[iA], 1),
            array(Vd, c(1, K, K)),
            tl,
            1 - lfsrLevel * (md$bandSelect %||% 1),
            deriv,
            type = md$band %||% "scheffe",
            df = md$df[i] %||% Inf
        )
        on <- which(bd$lower > delta | bd$upper < -delta)
    }
    ## a time is drawn as the step of the grid that starts at it. A
    ## periodic basis: the flagged times of the cycle, in every cycle that
    ## the curves cover. Another basis: the step of the last time of the
    ## grid, which hoursDiff counts, lies past the curves and is kept
    step <- .gridStep(b, tl)
    off <- 0
    if (.periodic(b)) {
        P <- b$period
        off <- P * seq(floor(rng[1] / P), ceiling(rng[2] / P))
    } else {
        rng[2] <- rng[2] + step
    }
    left <- as.vector(outer(tl[on], off, "+"))
    .plotRuns(left, left + step, rng)
}

## Intervals (left, right) cut to rng, those that touch joined into one.
.plotRuns <- function(left, right, rng) {
    left <- pmax(left, rng[1])
    right <- pmin(right, rng[2])
    o <- order(left)[(right > left)[order(left)]]
    left <- left[o]
    right <- right[o]
    if (!length(o)) {
        return(data.frame(xmin = numeric(0), xmax = numeric(0)))
    }
    new <- c(TRUE, left[-1L] > cummax(right)[-length(o)] + 1e-8 * diff(rng))
    data.frame(
        xmin = left[new],
        xmax = as.vector(tapply(right, cumsum(new), max))
    )
}

## The ggplot of plotCurves(), from the tables of .plotData() and the
## shaded intervals; strip: the titles of the panels, lab: the legend
## labels of the two groups. The layers, always in this order: shaded
## times, bands, points, curves, and one that draws nothing and holds
## the range of the axes. The plot must not hold the fit: a ggplot keeps
## the environment it is made in and that of every aes(), so the plot
## gets the base environment and the mappings come from .plotAes().
.curvePlot <- function(pts, cur, shade, strip, lab, col, deriv, rng, period) {
    ylab <- "log2 normalized expression"
    if (deriv) {
        ylab <- paste("derivative of order", deriv)
    }
    lv <- \(d) {
        d$feature <- factor(strip[d$feature], strip)
        d$group <- factor(lab[d$group], lab)
        d
    }
    shade <- shade %||% data.frame(feature = 0L, xmin = 0, xmax = 0)[0L, ]
    shade$feature <- factor(strip[shade$feature], strip)
    ## the times of the curves on the axis also where none is drawn, and
    ## an axis around zero in a panel with nothing to draw
    y0 <- ifelse(seq_along(strip) %in% c(pts$feature, cur$feature), NA_real_, 1)
    frame <- data.frame(
        feature = factor(rep(strip, each = 2L), strip),
        time = rng,
        value = as.vector(rbind(-y0, y0))
    )
    a <- .plotAes()
    band <- lv(cur[is.finite(cur$lower) & is.finite(cur$upper), ])
    br <- .cycleBreaks(rng, period)
    ## one expression, without a variable for the plot: every layer
    ## keeps this frame, and would keep a copy of the plot with it
    ggplot2::ggplot(mapping = a$all, environment = baseenv()) +
        ggplot2::geom_rect(
            a$shade,
            shade,
            ymin = -Inf,
            ymax = Inf,
            fill = "grey50",
            alpha = 0.15,
            inherit.aes = FALSE
        ) +
        ggplot2::geom_ribbon(
            a$band,
            band,
            alpha = 0.2,
            colour = NA,
            show.legend = FALSE
        ) +
        ggplot2::geom_point(
            a$points,
            lv(pts),
            size = 1.7,
            show.legend = nrow(pts) > 0L
        ) +
        ggplot2::geom_line(
            a$curves,
            lv(cur),
            linewidth = 0.8,
            show.legend = TRUE
        ) +
        ggplot2::geom_blank(a$frame, frame, inherit.aes = FALSE) +
        .plotScales(col, lab) +
        ggplot2::labs(
            x = "time",
            y = ylab,
            colour = NULL,
            fill = NULL,
            linetype = NULL,
            shape = NULL,
            title = if (length(strip) == 1L) strip
        ) +
        .plotTheme() +
        (if (!is.null(br)) ggplot2::scale_x_continuous(breaks = br)) +
        (if (length(strip) > 1L) {
            ggplot2::facet_wrap(a$panel, scales = "free_y")
        })
}

## The scales of the two groups: their colours, and the line types and
## point shapes that tell them apart without colour.
.plotScales <- function(col, lab) {
    lt <- c("solid", "dashed")
    list(
        ggplot2::scale_colour_manual(values = col, limits = lab),
        ggplot2::scale_fill_manual(values = col, limits = lab),
        ggplot2::scale_linetype_manual(values = lt, limits = lab),
        ggplot2::scale_shape_manual(values = c(16L, 17L), limits = lab)
    )
}

## The mappings of the layers of .curvePlot() and the variable of its
## panels. Made in a function of their own: aes() and vars() keep the
## frame they are called in, and this one holds nothing.
.plotAes <- function() {
    list(
        all = ggplot2::aes(x = .data$time, colour = .data$group),
        shade = ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax),
        band = ggplot2::aes(
            ymin = .data$lower,
            ymax = .data$upper,
            fill = .data$group
        ),
        points = ggplot2::aes(y = .data$value, shape = .data$group),
        curves = ggplot2::aes(y = .data$curve, linetype = .data$group),
        frame = ggplot2::aes(x = .data$time, y = .data$value),
        panel = ggplot2::vars(.data$feature)
    )
}

## Axis breaks at quarters, halves or multiples of the period of a
## periodic basis, by the number of cycles drawn (0, 6, 12, 18, 24 for
## one day); NULL, for the breaks of ggplot2, with another basis or
## where these are not whole numbers.
.cycleBreaks <- function(rng, period) {
    if (is.null(period)) {
        return(NULL)
    }
    n <- diff(rng) / period
    by <- period *
        if (n <= 1) {
            1 / 4
        } else if (n <= 3) {
            1 / 2
        } else {
            ceiling(n / 6)
        }
    br <- seq(rng[1], rng[2], by = by)
    if (all(br == round(br))) br
}

## The theme of plotCurves(): complete, so that the plot does not depend
## on the theme set in the session, and added to the plot, so that the
## session's theme is not touched.
.plotTheme <- function() {
    e <- ggplot2::element_text
    line <- ggplot2::element_line
    ggplot2::theme_bw(base_size = 11) +
        ggplot2::theme(
            panel.grid.minor = ggplot2::element_blank(),
            panel.grid.major = line(colour = "grey92", linewidth = 0.3),
            panel.border = ggplot2::element_rect(
                colour = "grey45",
                fill = NA,
                linewidth = 0.4
            ),
            axis.ticks = line(colour = "grey45", linewidth = 0.3),
            strip.background = ggplot2::element_blank(),
            strip.text = e(hjust = 0, face = "bold", size = ggplot2::rel(0.95)),
            plot.title = e(face = "bold", size = ggplot2::rel(1)),
            legend.position = "top",
            legend.justification = "right",
            legend.key.width = ggplot2::unit(2.2, "lines"),
            legend.margin = ggplot2::margin(0, 0, 0, 0),
            legend.box.spacing = ggplot2::unit(0.3, "lines")
        )
}
