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
## extreme deconvolution) learned from the strongest changes. The mixture
## is fitted on at most nFit evenly spaced features, then posteriors are
## computed for all with the prior fixed.
.mashDiff <- function(fit, L, basis, iA, iB, nFit) {
  for (pkg in c("mashr", "flashier")) {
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
  i <- unique(round(seq(1, J, length.out = min(J, nFit))))
  m <- if (length(i) == J) {
    mashr::mash(all, U, algorithm.version = "R", verbose = FALSE)
  } else {
    g <- mashr::mash(dat(i), U,
      algorithm.version = "R", verbose = FALSE,
      outputlevel = 1
    )$fitted_g
    mashr::mash(all,
      g = g, fixg = TRUE, algorithm.version = "R",
      verbose = FALSE
    )
  }
  # ponytail: mashr's compiled likelihood does not support per-feature
  # error covariances, so the R path costs ~10-30 ms per feature; a
  # vectorised likelihood for small R would be the upgrade if it matters.
  post <- m$result$PosteriorMean
  list(
    lfdr = unname(m$posterior_weights[, "null"]),
    l2Shrunk = sqrt(rowSums(post^2)),
    mash = list(
      g = m$fitted_g,
      posteriorDiff = `dimnames<-`(post %*% gr$Ghi, dimnames(d))
    )
  )
}
