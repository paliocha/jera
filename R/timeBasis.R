#' Basis for the time axis
#'
#' Defines how each feature's time course is represented as a function of
#' time. `"fourier"` with `K = 1` is the cosinor model used by
#' compareRhythms; more harmonics or periodic B-splines allow
#' non-sinusoidal rhythms, and `"bspline"` drops periodicity for general
#' time courses.
#'
#' The basis is not penalised: with few sampling times its dimension is
#' the smoothing choice, and the calls can depend on it. Compare the calls
#' of two choices (for instance `K = 1` and `K = "auto"`, as in the
#' vignette) before relying on those that change.
#'
#' @param type One of `"fourier"`, `"pbspline"` (periodic cubic B-spline)
#'     or `"bspline"` (cubic B-spline, not periodic).
#' @param K Number of harmonics (`"fourier"` only), or `"auto"`:
#'     [compareCurves()] then adds harmonics 2, 3, ... (up to `Kmax`)
#'     while the share of features in which the added harmonic varies,
#'     1 - Storey's \eqn{\pi_0} of its per-feature F-test (least
#'     squares on the log scale, which handles uneven sampling, like a
#'     Lomb-Scargle periodogram), is at least `minShare`, and every group
#'     has enough distinct times of day; the choice is in
#'     `metadata(res)$harmonics`.
#' @param Kmax,minShare Largest number of harmonics and smallest share of
#'     features for `K = "auto"`.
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
  period = 24, df = 5L, range = NULL, Kmax = 3L, minShare = 0.05
) {
  type <- match.arg(type)
  auto <- identical(K, "auto")
  if (type != "fourier" && df < 3) {
    stop("'df' must be at least 3")
  }
  structure(list(
    type = type, K = if (auto) 1L else as.integer(K), period = period,
    df = as.integer(df), range = range, auto = auto,
    Kmax = as.integer(Kmax), minShare = minShare
  ), class = "timeBasis")
}

## Number of harmonics for a Fourier basis with K = "auto": harmonic h is
## added while the share of features in which it varies (1 - Storey pi0
## of the F-test of its group-specific coefficients, least squares on the
## log scale L) reaches minShare and each group has 2h + 1 distinct times
## of day. Returns K with the table of shares.
.autoHarmonics <- function(basis, L, tt, g, Xextra = NULL) {
  ntod <- min(tapply(tt %% basis$period, g, function(x) length(unique(round(x, 6)))))
  kmax <- min(basis$Kmax, (ntod - 1L) %/% 2L)
  share <- numeric(0)
  Y <- t(L)
  inG <- vapply(levels(g), function(l) as.numeric(g == l), numeric(length(g)))
  design <- function(K) {
    B <- .evalBasis(`[[<-`(basis, "K", K), tt)
    cbind(1, inG[, -1], do.call(cbind, lapply(seq_len(ncol(inG)), function(k) B * inG[, k])), Xextra)
  }
  rss <- function(X) colSums(qr.resid(qr(X), Y)^2)
  K <- 1L
  for (h in seq_len(max(kmax - 1L, 0L)) + 1L) {
    X1 <- design(h)
    df1 <- nrow(X1) - ncol(X1)
    if (df1 < 2) break
    r0 <- rss(design(h - 1L))
    r1 <- rss(X1)
    q <- 2L * ncol(inG)
    p <- stats::pf((r0 - r1) / q / (r1 / df1), q, df1, lower.tail = FALSE)
    share[paste0("K", h)] <- 1 - attr(.qvalue(p), "pi0")
    if (share[[paste0("K", h)]] < basis$minShare) break
    K <- h
  }
  structure(K, share = share)
}

## Basis matrix at times t, without the constant function (group
## intercepts carry the mean); deriv > 0 gives its derivative of that order
## (d^m/dt^m cos(wt) = w^m cos(wt + m pi/2)).
.evalBasis <- function(basis, t, deriv = 0L) {
  P <- basis$period
  B <- switch(basis$type,
    fourier = {
      w <- 2 * pi * outer(t, seq_len(basis$K)) / P + deriv * pi / 2
      cbind(cos(w), sin(w)) *
        rep((2 * pi * seq_len(basis$K) / P)^deriv, each = length(t))
    },
    pbspline = {
      nb <- basis$df + 1L
      B <- splines::splineDesign(seq(-3, nb + 3) * P / nb, t %% P, derivs = deriv)
      ## splines j and j + nb are the same periodic function
      B <- B[, seq_len(nb)] +
        cbind(B[, nb + seq_len(3)], matrix(0, length(t), nb - 3))
      B[, -nb, drop = FALSE]
    },
    bspline = {
      r <- basis$range
      inner <- seq(r[1], r[2], length.out = basis$df - 1)
      k <- c(rep(r[1], 4), inner[-c(1, basis$df - 1)], rep(r[2], 4))
      splines::splineDesign(k, t, derivs = deriv)[, -1, drop = FALSE]
    }
  )
  colnames(B) <- if (basis$type == "fourier") {
    paste0(rep(c("cos", "sin"), each = basis$K), seq_len(basis$K))
  } else {
    paste0("s", seq_len(ncol(B)))
  }
  B
}
