## Removal of unwanted variation from replicate sets (RUVs; Risso et al.
## 2014), natively. Replicates in the same time x group (x batch) cell
## differ only by noise, so the differences within cells hold no rhythm
## and no group effect: their leading factors are the deviations that a
## few samples share across many features (RNA quality, harvest), which
## would otherwise be read as small effects in many features. Each
## factor's sample scores W (projection of the centred log data on the
## factor loadings, as RUVs) enter the design as covariates. W comes from
## within-cell loadings, so it does not absorb effects even when the
## nuisance itself goes with time or group; only exactly collinear scores
## (R^2 > maxR2 on the design) are dropped.
##
## L: features x samples, log scale (no NA); cell: replicate-set id per
## sample; X: the design without W. The number of factors is chosen by
## parallel analysis (Buja and Eyuboglu 1992) of the within-cell residuals
## of the standardised features: factor j is kept while its eigenvalue
## exceeds the 95% quantile of the j-th eigenvalue after permuting each
## feature's residuals within each cell independently (exchangeable under
## no shared factor; unlike sign flips it also breaks a factor carried by
## a single library), at most `kmax`, leaving residual degrees of freedom.
.ruvFactors <- function(L, cell, X, k = "auto", kmax = 5L, maxR2 = 0.99,
                        nperm = 50L, seed = 1L) {
  none <- function(why) structure(matrix(0, ncol(L), 0), k = 0L, why = why)
  if (identical(k, 0L) || identical(k, 0)) {
    return(none("ruv = FALSE"))
  }
  cell <- factor(cell)
  rep <- cell %in% names(which(table(cell) >= 2))
  dfRes <- sum(rep) - nlevels(droplevels(cell[rep]))
  kmax <- min(kmax, ncol(L) - ncol(X) - 2L, dfRes - 1L)
  if (kmax < 1) {
    return(none("too few replicates or degrees of freedom"))
  }
  Lc <- L - rowMeans(L)
  cr <- droplevels(cell[rep])
  M <- t(rowsum(t(Lc[, rep, drop = FALSE]), cr)) / rep(tabulate(cr), each = nrow(L))
  R <- Lc[, rep, drop = FALSE] - M[, cr, drop = FALSE]
  s <- sqrt(rowSums(R^2) / dfRes)
  ok <- s > 0
  R <- R[ok, , drop = FALSE]
  if (identical(k, "auto")) {
    Z <- R / s[ok]
    ev <- eigen(crossprod(Z), symmetric = TRUE, only.values = TRUE)$values
    ## the seed is local, so results are reproducible and the caller's
    ## RNG state is kept
    old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
    on.exit(if (is.null(old)) {
      rm(".Random.seed", envir = globalenv())
    } else {
      assign(".Random.seed", old, globalenv())
    })
    set.seed(seed)
    J <- nrow(Z)
    cols <- split(seq_len(ncol(Z)), cr)
    ## all orders of small cells, drawn per feature (fast); larger cells by
    ## sorting random keys within each feature
    perms <- lapply(lengths(cols), function(r) if (r <= 5) .allPerms(r))
    null <- vapply(seq_len(nperm), function(b) {
      for (i in seq_along(cols)) {
        idx <- cols[[i]]
        r <- length(idx)
        o <- if (!is.null(perms[[i]])) {
          perms[[i]][sample.int(nrow(perms[[i]]), J, TRUE), , drop = FALSE]
        } else {
          matrix(rep(seq_len(r), each = J)[order(rep(seq_len(J), r), stats::runif(J * r))],
            J,
            byrow = TRUE
          )
        }
        Z[, idx] <- matrix(Z[, idx][cbind(rep(seq_len(J), r), as.vector(o))], J)
      }
      eigen(crossprod(Z), symmetric = TRUE, only.values = TRUE)$values[seq_len(kmax)]
    }, numeric(kmax))
    above <- ev[seq_len(kmax)] > apply(matrix(null, kmax), 1, stats::quantile, 0.95)
    k <- if (all(above)) kmax else which(!above)[1] - 1L
  }
  k <- min(as.integer(k), kmax)
  if (k < 1) {
    return(none("no shared factor"))
  }
  ## R = U D V' (samples U); loadings alpha = D V'; scores of all samples
  ## W = Lc' alpha' (alpha alpha')^-1 = Lc' V D^-1 = Lc' R' U D^-2
  e <- eigen(crossprod(R), symmetric = TRUE)
  U <- e$vectors[, seq_len(k), drop = FALSE]
  W <- scale(crossprod(Lc[ok, , drop = FALSE], R %*% sweep(U, 2, e$values[seq_len(k)], "/")))
  r2 <- 1 - colSums(qr.resid(qr(X), W)^2) / colSums(W^2)
  W <- W[, r2 <= maxR2, drop = FALSE]
  colnames(W) <- if (ncol(W)) paste0("ruvW", seq_len(ncol(W)))
  structure(W, k = ncol(W), r2 = r2, why = if (!ncol(W)) "collinear with the design")
}

## All orders of 1..r (r! x r)
.allPerms <- function(r) {
  if (r == 1L) return(matrix(1L))
  do.call(rbind, lapply(seq_len(r), function(i) {
    cbind(i, matrix(setdiff(seq_len(r), i)[.allPerms(r - 1L)], ncol = r - 1L))
  }))
}
