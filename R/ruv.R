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
                        nperm = 50L, seed = 1L, bio = cell) {
  none <- function(why) structure(matrix(0, ncol(L), 0), k = 0L, why = why)
  if (identical(k, 0L) || identical(k, 0)) {
    return(none("ruv = FALSE"))
  }
  ## permutations and the gap statistic: reproducible, user's RNG kept
  .withSeed(seed)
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
  if (!ncol(W)) {
    return(structure(W, k = 0L, r2 = r2, why = "collinear with the design"))
  }
  ## diagnostics: factors that go with the time x group cells `bio`
  ## (chance R^2 is (cells - 1) / (samples - 1)), and discrete sample
  ## groups in each factor (a continuous factor next to a batch would
  ## hide it in a joint clustering)
  n <- nrow(W)
  bio <- factor(bio)
  nc <- nlevels(bio)
  cellR2 <- 1 - colSums(qr.resid(qr(stats::model.matrix(~bio)), W)^2) / colSums(W^2)
  cellP <- if (nc > 1 && n > nc) {
    stats::pf(cellR2 / (nc - 1) / ((1 - cellR2) / (n - nc)), nc - 1, n - nc,
      lower.tail = FALSE
    )
  } else {
    rep(NA_real_, ncol(W))
  }
  for (j in which(cellP < 0.05)) {
    warning(sprintf(
      "RUV factor %s goes with the time x group cells (R^2 %.2f, %.2f by chance): it may be a confounded batch or carry biology; see metadata(res)$ruv",
      colnames(W)[j], cellR2[j], (nc - 1) / (n - 1)
    ), call. = FALSE)
  }
  clusters <- vapply(seq_len(ncol(W)), function(j) {
    gap <- cluster::clusGap(W[, j, drop = FALSE], stats::kmeans,
      K.max = min(5L, n - 1L), B = 50L, nstart = 5L, verbose = FALSE
    )$Tab
    cluster::maxSE(gap[, "gap"], gap[, "SE.sim"], "Tibs2001SEmax")
  }, integer(1))
  names(clusters) <- colnames(W)
  for (j in which(clusters > 1)) {
    warning(sprintf(
      "RUV factor %s splits the samples into %d discrete groups, which points to a hidden technical batch (library preparation, lane); give it as batch if known",
      colnames(W)[j], clusters[j]
    ), call. = FALSE)
  }
  structure(W,
    k = ncol(W), r2 = r2, cellR2 = cellR2, cellP = cellP,
    clusters = clusters
  )
}

## Sets the seed in the caller and restores the user's RNG state when the
## caller exits, so results are reproducible and the caller's RNG state is
## kept
.withSeed <- function(seed, envir = parent.frame()) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  do.call(on.exit, list(substitute(
    if (is.null(old)) {
      rm(".Random.seed", envir = globalenv())
    } else {
      assign(".Random.seed", old, globalenv())
    },
    list(old = old)
  ), add = TRUE), envir = envir)
  set.seed(seed)
}

## All orders of 1..r (r! x r)
.allPerms <- function(r) {
  if (r == 1L) return(matrix(1L))
  do.call(rbind, lapply(seq_len(r), function(i) {
    cbind(i, matrix(setdiff(seq_len(r), i)[.allPerms(r - 1L)], ncol = r - 1L))
  }))
}
