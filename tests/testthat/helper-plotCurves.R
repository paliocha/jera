## What a plot of plotCurves() draws, read from its built layers. A
## ggplot fails when it is built and not when it is made, so every test
## that calls plotCurves() builds its plot here (ggplot2::ggplotGrob(), on
## a device that writes no file). The layers in the order of the plot:
## shaded times, bands, points, curves. A layer without rows is a data
## frame without rows.
.built <- function(p) {
    expect_s3_class(p, "ggplot")
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    ## no warning of ggplot2 (rows left out, a scale replaced)
    expect_no_warning(g <- ggplot2::ggplotGrob(p))
    ## the legend is drawn: a guide box that is not empty
    box <- g$grobs[grep("guide-box", g$layout$name, fixed = TRUE)]
    expect_false(all(vapply(box, inherits, NA, "zeroGrob")))
    b <- ggplot2::ggplot_build(p)
    L <- stats::setNames(b$data[1:4], c("shade", "bands", "points", "curves"))
    pp <- b$layout$panel_params[[1L]]
    c(
        L,
        list(
            ## the labels of the legend as it is drawn, the title, and the
            ## axes of the first panel
            labels = ggplot2::get_guide_data(p, "colour")$.label,
            title = p$labels$title,
            x = pp$x.range,
            y = pp$y.range,
            panels = as.character(b$layout$layout$feature)
        )
    )
}

## The curves and band limits that plotCurves() draws for one feature:
## the lines and the upper limits of their bands, one column per group
## that has a curve, in the order of the groups.
.drawnCurves <- function(res, features, ...) {
    b <- .built(plotCurves(res, features, lfsrLevel = NA, ...))
    wide <- \(d, v) {
        if (!nrow(d)) {
            return(matrix(0, 0L, 0L))
        }
        unname(do.call(cbind, split(d[[v]], d$group)))
    }
    list(
        t = b$curves$x[b$curves$group == b$curves$group[1L]],
        curve = wide(b$curves, "y"),
        upper = wide(b$bands, "ymax")
    )
}
