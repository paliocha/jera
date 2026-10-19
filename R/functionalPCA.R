#' Functional PCA of fitted curves
#'
#' Principal components of the fitted time courses as elements of
#' \eqn{L^2(T)}, for instance to cluster the waveforms of changed genes.
#' Each curve is centred over time (its mean level is ignored, as in
#' [compareCurves()]); the cross-feature mean curve is then removed. With
#' \eqn{\Phi} the basis (plus the constant function), \eqn{G = \int_T
#' \Phi\Phi^\top dt / |T|} its Gram matrix (computed exactly by
#' quadrature) and \eqn{\Sigma} the covariance of the coefficients, the
#' covariance operator's eigenproblem is the matrix problem
#' \eqn{G^{1/2} \Sigma G^{1/2} u = \lambda u}, with eigenfunctions
#' \eqn{\psi = \Phi^\top G^{-1/2} u} orthonormal in \eqn{L^2(T)}. This
#' differs from PCA on basis coefficients or on sampled values whenever
#' the basis is not orthonormal (e.g. B-splines).
#'
#' @param res Output of [compareCurves()].
#' @param features Logical or integer index of rows of `res` to include;
#'     defaults to DiffR features.
#' @param curves Which curve per feature: `"difference"` (group B minus
#'     group A, the change itself), `"A"` or `"B"`.
#' @param nComp Number of components to return.
#' @param scale If `TRUE`, scale each centred curve to unit L2 norm so the
#'     components describe waveform shape regardless of amplitude.
#' @param ngrid Number of grid points at which eigenfunctions are returned.
#'
#' @return A list with `values` (eigenvalues), `varExplained` (fraction of
#'     total variance), `scores` (features x components), `grid`,
#'     `harmonics` (eigenfunctions on `grid`, one column per component)
#'     and `meanCurve`. Scores can be clustered directly, e.g. with
#'     [stats::kmeans()].
#'
#' @examples
#' set.seed(1)
#' res <- compareCurves(simulateCurves(300))
#' fp <- functionalPCA(res)
#' round(fp$varExplained, 2)
#' cl <- kmeans(fp$scores[, 1:2], centers = 3)$cluster
#' matplot(fp$grid, fp$harmonics, type = "l", xlab = "time")
#'
#' @export
functionalPCA <- function(
  res,
  features = res$category %in% c("change", "gain", "loss"),
  curves = c("difference", "A", "B"), nComp = 3L, scale = FALSE,
  ngrid = 96L
) {
  curves <- match.arg(curves)
  md <- S4Vectors::metadata(res)
  b <- md$basis
  if (is.logical(features)) features <- which(features %in% TRUE)
  if (length(features) < 2L) stop("need at least two features")
  K <- ncol(.evalBasis(b, .grid(b, 2L)))
  cf <- md$coef[features, , drop = FALSE]
  cA <- cf[, 2 + seq_len(K), drop = FALSE]
  cB <- cf[, 2 + K + seq_len(K), drop = FALSE]
  C <- switch(curves,
    difference = cB - cA,
    A = cA,
    B = cB
  )

  q <- .quadrature(b)
  Phi <- cbind(1, .evalBasis(b, q$t))
  w <- q$w / sum(q$w)
  G <- crossprod(Phi, w * Phi)
  ## constant coefficient set so that each curve has time-mean zero
  C <- cbind(-(C %*% colSums(w * Phi[, -1, drop = FALSE])), C)
  if (scale) {
    nrm <- sqrt(rowSums((C %*% G) * C))
    C <- C / ifelse(nrm > 0, nrm, 1)
  }
  mu <- colMeans(C)
  Cc <- sweep(C, 2, mu)

  e <- eigen(G, symmetric = TRUE)
  Gh <- e$vectors %*% (sqrt(e$values) * t(e$vectors))
  Ghi <- e$vectors %*% (t(e$vectors) / sqrt(e$values))
  s <- svd(Cc %*% Gh, nu = 0)
  values <- s$d^2 / (nrow(Cc) - 1)
  k <- seq_len(min(nComp, length(values)))
  harm <- Ghi %*% s$v[, k, drop = FALSE]
  scores <- Cc %*% G %*% harm
  dimnames(scores) <- list(rownames(res)[features], paste0("PC", k))
  tg <- .grid(b, ngrid)
  Pg <- cbind(1, .evalBasis(b, tg))
  list(
    values = values[k], varExplained = values[k] / sum(values),
    scores = scores, grid = tg,
    harmonics = `colnames<-`(Pg %*% harm, paste0("PC", k)),
    meanCurve = drop(Pg %*% mu)
  )
}
