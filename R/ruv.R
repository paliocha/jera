## Removal of unwanted variation from replicate sets (RUVs; Risso et al.
## 2014), natively. Replicates in the same time x group (x batch) cell
## differ only by noise, so the differences within cells hold no rhythm
## and no group effect: their leading factors are the deviations that a
## few samples share across many features (RNA quality, harvest), which
## would otherwise be read as small effects in many features. Each
## factor's sample scores W enter the design as covariates. Unlike RUVs,
## which projects all samples (cell means included) on the factor
## loadings, W keeps only the within-cell part of the scores (zero for
## samples without replicates): RUVs scores absorb biology whenever the
## unwanted loadings correlate with the effects, while these are
## orthogonal to every cell-level term of the design (group, time curves,
## batch), so RUV only removes noise. A nuisance that goes with the cells
## is confounded with the design and is not removed.
##
## L: features x samples, log scale (no NA); cell: replicate-set id per
## sample; X: the design without W. The number of factors is chosen by
## parallel analysis (Buja and Eyuboglu 1992) of the within-cell residuals
## of the standardised features: factor j is kept while its eigenvalue
## exceeds the 95% quantile of the j-th eigenvalue after permuting each
## feature's residuals within each cell independently (exchangeable under
## no shared factor; unlike sign flips it also breaks a factor carried by
## a single library), at most `kmax`, leaving residual degrees of freedom.
.ruvFactors <- function(L, cell, X, k = "auto", kmax = 5L, nperm = 50L,
                        seed = 1L) {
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
  ## within-cell scores: R = U D V' (samples U), so projecting the
  ## residuals on the loadings D V' gives U; zero outside replicate sets
  e <- eigen(crossprod(R), symmetric = TRUE)
  W <- matrix(0, ncol(L), k, dimnames = list(NULL, paste0("ruvW", seq_len(k))))
  W[rep, ] <- e$vectors[, seq_len(k)] * sqrt(ncol(L) - 1)
  ## discrete sample groups in each factor (a continuous factor next to a
  ## batch would hide it in a joint clustering)
  n <- nrow(W)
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
  structure(W, k = k, clusters = clusters)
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

## Libraries whose residual profile stands out: a Mahalanobis distance with
## per-feature (diagonal) residual variances, i.e. each library's typical
## squared standardised residual over all features (median over features,
## robust variances), compared across libraries on the log scale by a
## robust z-score; flagged above the normal quantile at alpha / n and at
## least `ratio` times the median library (with many features small,
## harmless differences in depth are significant). A full
## covariance on leading principal components is miscalibrated here: the
## leading components of noise are pulled by the most extreme libraries.
## Residuals are corrected for leverage; libraries alone in their cell
## (leverage near 1) cannot be judged and get NA.
.outlierLibraries <- function(fit, X, alpha = 0.05, ratio = 2) {
  L <- fit$logNorm
  n <- ncol(L)
  h <- rowSums(qr.Q(qr(X))^2)
  keep <- h < 0.95
  ok <- stats::complete.cases(L) & stats::complete.cases(fit$coef)
  if (sum(keep) < 10 || sum(ok) < 50) {
    return(NULL)
  }
  R <- sweep(L[ok, keep, drop = FALSE] - fit$coef[ok, , drop = FALSE] %*% t(X[keep, , drop = FALSE]),
    2, sqrt(1 - h[keep]), "/"
  )
  v <- apply(R^2, 1, stats::median)
  Z2 <- R[v > 0, , drop = FALSE]^2 / v[v > 0]
  m <- log(apply(Z2, 2, stats::median))
  z <- p <- d <- rep(NA_real_, n)
  d[keep] <- exp(m - stats::median(m))
  z[keep] <- (m - stats::median(m)) / stats::mad(m)
  p[keep] <- stats::pnorm(z[keep], lower.tail = FALSE)
  lib <- colnames(L) %||% as.character(seq_len(n))
  flag <- which(p < alpha / n & d >= ratio)
  if (length(flag) > n / 5) {
    warning(sprintf(
      "%d of %d libraries stand out together: a shared factor (batch) rather than single outliers; see metadata(res)$ruv",
      length(flag), n
    ), call. = FALSE)
  } else if (length(flag)) {
    warning(sprintf(
      "libraries %s stand out from the others (residuals at least %g times the typical squared size); see metadata(res)$outliers",
      paste(lib[flag], collapse = ", "), ratio
    ), call. = FALSE)
  }
  data.frame(library = lib, leverage = h, distance = d, z = z, p = p, flagged = seq_len(n) %in% flag)
}
