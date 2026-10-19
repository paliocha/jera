#' Plot a feature's data and fitted curves
#'
#' @param res Output of [compareCurves()].
#' @param feature Row name or index.
#' @param ngrid Number of points for the fitted curves.
#' @param col Colours for the two groups.
#' @param ... Passed to [graphics::plot()].
#'
#' @return `NULL`, invisibly; called for the plot. With a batch term the
#'     curves are drawn for the reference batch.
#'
#' @examples
#' set.seed(1)
#' res <- compareCurves(simulateCurves(100))
#' plotCurves(res, which(res$category == "change")[1])
#'
#' @export
plotCurves <- function(
  res, feature, ngrid = 200L,
  col = c("#1b6ca8", "#d1495b"), ...
) {
  md <- S4Vectors::metadata(res)
  i <- if (is.character(feature)) match(feature, rownames(res)) else feature
  if (length(i) != 1L || is.na(i)) {
    stop("'feature' must identify one row of 'res'")
  }
  tg <- seq(min(md$time), max(md$time), length.out = ngrid)
  Bg <- .evalBasis(md$basis, tg)
  K <- ncol(Bg)
  cf <- md$coef[i, ]
  fA <- cf[1] + Bg %*% cf[2 + seq_len(K)]
  fB <- cf[1] + cf[2] + Bg %*% cf[2 + K + seq_len(K)]
  y <- md$logNorm[i, ]
  graphics::plot(md$time, y,
    col = col[md$group], pch = 16,
    ylim = range(y, fA, fB), xlab = "time",
    ylab = "log2 normalized expression",
    main = paste(c(rownames(res)[i], as.character(res$category[i])),
      collapse = ": "
    ), ...
  )
  graphics::lines(tg, fA, col = col[1], lwd = 2)
  graphics::lines(tg, fB, col = col[2], lwd = 2)
  graphics::legend("topright", levels(md$group),
    col = col, pch = 16,
    lwd = 2, bty = "n"
  )
  invisible(NULL)
}
