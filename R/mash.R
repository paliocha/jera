## Gram matrix of the time-centred basis phi_j - mean(phi_j) on L2(T)
## (normalised by |T|), with its symmetric square root and inverse root.
## Coefficients c map to L2-orthonormal coordinates z = Gh c, so that
## ||z|| is the L2 norm of the centred curve.
.centredGram <- function(basis) {
  q <- .quadrature(basis)
  w <- q$w / sum(q$w)
  Bq <- .evalBasis(basis, q$t)
  m <- colSums(w * Bq)
  Bq <- sweep(Bq, 2, m)
  G <- crossprod(Bq, w * Bq)
  e <- eigen(G, symmetric = TRUE)
  list(
    G = G, m = m,
    Gh = e$vectors %*% (sqrt(e$values) * t(e$vectors)),
    Ghi = e$vectors %*% (t(e$vectors) / sqrt(e$values))
  )
}

## Estimated FDR of the set {lfdr <= lfdr_i}: the running mean of the
## sorted local false discovery rates.
.lfdrQ <- function(lfdr) {
  o <- order(lfdr)
  q <- numeric(length(lfdr))
  q[o] <- cumsum(lfdr[o]) / seq_along(o)
  q
}

## Multivariate adaptive shrinkage of each feature's change curve
## (group B minus group A) in L2-orthonormal coordinates, with the
## feature's own error covariance. Prior covariances: identity and
## singletons, plus data-driven ones (flashier factors and PCA refined by
## extreme deconvolution) learned from the strongest changes.
.mashDiff <- function(fit, L, basis, iA, iB) {
  for (pkg in c("mashr", "flashier", "mixsqp")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("method = \"mash\" needs the '", pkg, "' package")
    }
  }
  gr <- .centredGram(basis)
  V <- fit$vcov
  d <- fit$coef[, iB, drop = FALSE] - fit$coef[, iA, drop = FALSE]
  Vd <- V[, iB, iB, drop = FALSE] + V[, iA, iA, drop = FALSE] -
    V[, iA, iB, drop = FALSE] - V[, iB, iA, drop = FALSE]
  Z <- d %*% gr$Gh
  J <- nrow(Z)
  R <- ncol(Z)
  Vz <- array(vapply(seq_len(J), function(j) {
    v <- gr$Gh %*% Vd[j, , ] %*% gr$Gh
    (v + t(v)) / 2
  }, matrix(0, R, R)), c(R, R, J))
  S <- matrix(t(apply(Vz, 3, function(v) sqrt(diag(v)))), J, R)
  Cr <- array(apply(Vz, 3, stats::cov2cor), c(R, R, J))
  dat <- function(i) {
    mashr::mash_set_data(Z[i, , drop = FALSE], S[i, , drop = FALSE],
      V = Cr[, , i, drop = FALSE]
    )
  }
  all <- dat(seq_len(J))
  U <- mashr::cov_canonical(all, c("identity", "singletons"))
  strong <- which(.qvalue(fit$test(L$diff)) < 0.1)
  if (length(strong) >= max(20L, 2L * R)) {
    ds <- dat(strong)
    Uf <- suppressWarnings(suppressMessages(mashr::cov_flash(ds,
      greedy_args = list(verbose = 0), backfit_args = list(verbose = 0)
    )))
    U <- c(U, mashr::cov_ed(ds, c(Uf, mashr::cov_pca(ds, min(3L, R)))))
  }
  m <- .mixFit(Z, Vz, U)
  post <- m$posteriorMean
  list(
    lfdr = m$lfdr,
    l2Shrunk = sqrt(rowSums(post^2)),
    mash = list(
      pi = m$pi,
      posteriorDiff = `dimnames<-`(post %*% gr$Ghi, dimnames(d))
    )
  )
}

## The mash mixture fit with mashr's defaults (normalised prior
## covariances, sqrt(2) grid, point mass at zero with null-biased prior
## weight 10, mixture weights by mixsqp), but with likelihoods and
## posteriors computed in C++ for per-feature error covariances V.
.mixFit <- function(Z, V, Ulist, nullweight = 10) {
  R <- ncol(Z)
  S <- matrix(t(apply(V, 3, function(v) sqrt(diag(v)))), nrow(Z), R)
  gmin <- min(S) / 10
  gmax <- if (all(Z^2 <= S^2)) 8 * gmin else 2 * sqrt(max(Z^2 - S^2))
  grid <- sqrt(2)^(-ceiling(log2(gmax / gmin) / log2(sqrt(2))):0) * gmax
  Ulist <- lapply(Ulist, function(u) u / max(diag(u)))
  U <- c(list(matrix(0, R, R)), unlist(lapply(grid^2, function(g) {
    lapply(Ulist, `*`, g)
  }), recursive = FALSE))
  U <- array(unlist(U), c(R, R, length(U)))
  ll <- .mixLoglik(Z, V, U)
  lik <- exp(ll - apply(ll, 1, max))
  P <- ncol(lik)
  prior <- c(nullweight, rep(1, P - 1))
  A <- rbind(diag(P), lik)
  w <- c(prior - 1, rep(1, nrow(lik)))
  pi <- mixsqp::mixsqp(A[w != 0, , drop = FALSE], w[w != 0], rep(1, P),
    control = list(verbose = FALSE, eps = 1e-6, numiter.em = 20)
  )$x
  pi <- pi / sum(pi)
  W <- lik * rep(pi, each = nrow(lik))
  W <- W / rowSums(W)
  list(
    lfdr = W[, 1], pi = pi,
    posteriorMean = .mixPosteriorMean(Z, V, U, W)
  )
}
