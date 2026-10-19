#' Basis for the time axis
#'
#' Defines how each feature's time course is represented as a function of
#' time. `"fourier"` with `K = 1` is the cosinor model used by
#' compareRhythms; more harmonics or periodic B-splines allow
#' non-sinusoidal rhythms, and `"bspline"` drops periodicity for general
#' time courses.
#'
#' @param type One of `"fourier"`, `"pbspline"` (periodic cubic B-spline)
#'     or `"bspline"` (cubic B-spline, not periodic).
#' @param K Number of harmonics (`"fourier"` only).
#' @param period Period in time units (periodic bases).
#' @param df Number of non-constant basis functions (spline bases), at
#'     least 3.
#' @param range Time range covered by a `"bspline"` basis. `NULL` uses the
#'     observed range.
#'
#' @return A `timeBasis` object (a list) to pass to [compareCurves()].
#'
#' @examples
#' timeBasis("fourier", K = 2)
#' timeBasis("bspline", df = 4)
#'
#' @export
timeBasis <- function(
  type = c("fourier", "pbspline", "bspline"), K = 1L,
  period = 24, df = 5L, range = NULL
) {
  type <- match.arg(type)
  if (type != "fourier" && df < 3) {
    stop("'df' must be at least 3")
  }
  structure(list(
    type = type, K = as.integer(K), period = period,
    df = as.integer(df), range = range
  ), class = "timeBasis")
}

## Basis matrix at times t, without the constant function (group
## intercepts carry the mean).
.evalBasis <- function(basis, t) {
  P <- basis$period
  B <- switch(basis$type,
    fourier = {
      w <- 2 * pi * outer(t, seq_len(basis$K)) / P
      cbind(cos(w), sin(w))
    },
    pbspline = {
      nb <- basis$df + 1L
      B <- splines::splineDesign(seq(-3, nb + 3) * P / nb, t %% P)
      ## splines j and j + nb are the same periodic function
      B <- B[, seq_len(nb)] +
        cbind(B[, nb + seq_len(3)], matrix(0, length(t), nb - 3))
      B[, -nb, drop = FALSE]
    },
    bspline = {
      r <- basis$range
      inner <- seq(r[1], r[2], length.out = basis$df - 1)
      k <- c(rep(r[1], 4), inner[-c(1, basis$df - 1)], rep(r[2], 4))
      splines::splineDesign(k, t)[, -1, drop = FALSE]
    }
  )
  colnames(B) <- if (basis$type == "fourier") {
    paste0(rep(c("cos", "sin"), each = basis$K), seq_len(basis$K))
  } else {
    paste0("s", seq_len(ncol(B)))
  }
  B
}
