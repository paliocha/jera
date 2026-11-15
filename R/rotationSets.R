#' Rotation gene-set test of curve differences
#'
#' Competitive test of whether the features of a set differ between the
#' groups' curves (or are rhythmic) more than the other features do, with
#' significance from rotations of the residual space (Dørum et al. 2009,
#' 2014; Langsrud 2005), which keep the correlation between features.
#'
#' The model is that of the fit, on the log2 CPM scale of
#' `metadata(res)$logNorm`: samples are first decorrelated by
#' \eqn{V^{-1/2}}, with one variance factor per group
#' (`limma::arrayWeights(var.group = )`) and, for a fit with `individual`,
#' the random curves of the individuals (`Sigma0` of the fit, at the
#' median ratio of `tau2` to `s2` over features). A QR decomposition then
#' splits the samples into nuisance directions, the `k` tested directions
#' (the `K` coefficients of the difference of the contrast pair's curves
#' for `test = "diff"`, the `2K` of their curves for `"rhythm"`) and the
#' error directions (Langsrud 2005). Each feature gets an F statistic
#' with its own residual variance (a moderated variance, as in
#' `limma::squeezeVar()`, keeps features with a large real change ranked
#' high in the rotations too, which made strongly changing sets look
#' ordinary in simulations; Ignatiadis and Roquain 2026), turned into
#' a normal score of its rank among all features, and a set the mean of
#' the top half of its features' scores (`mean50`, Wu et al. 2010), which
#' detects sets in which only part of the features change. The
#' null distribution comes from random rotations of the tested and error
#' directions, the same rotation for every feature, so correlation between
#' features (a shared harvest deviation, co-regulated genes) is kept,
#' which permuting features ignores (Efron and Tibshirani 2007; Dørum et
#' al. 2009). Testing several coefficients at once is what Dørum et al.
#' (2014) add to the single contrasts of ROAST and romer (Wu et al. 2010;
#' Majewski et al. 2010). Ranks of all features are used, not the calls,
#' which suits enrichment better (Ananthasubramaniam 2026, rule 4).
#'
#' Rotation invariance holds exactly only for the true \eqn{V}; an
#' estimated \eqn{V} makes the test approximate (Dørum et al. 2014).
#' Precision weights of the counts (voom) are not used.
#'
#' @param res Result of [compareCurves()].
#' @param sets Named list of feature sets (row names or indices of `res`).
#' @param test `"diff"` (the curves of the contrast pair differ) or
#'     `"rhythm"` (time variation in either).
#' @param nrot Number of rotations.
#' @param minSize,maxSize Sets with fewer or more analysed features are
#'     left out.
#'
#' On Melica null splits (replicates split at random within each time, 1000
#' sets of co-expressed genes) 5-9% of the sets had p < 0.05, at most
#' 2.4% p < 0.01 and none FDR < 0.1; testing sets against random sets of
#' features instead (feature permutation) called 46-61 of 200
#' co-expression sets at FDR < 0.1. With
#' 30 of 300 sets enriched for DiffR features in fauxseq data (30 or 50%
#' of their features), in the three settings where any method found them,
#' this test found 90-100% where the mean rank of moderated F statistics
#' found 30-97%, a Fisher test of the mash DiffR calls 73-100% and a rank
#' test of `l2Shrunk` 23-97% (features there are independent, which
#' favours the last two).
#' Empirical Bayes posterior probabilities as feature statistics (a
#' two-group model with a prior from the rhythm of the mean curve) ranked
#' features almost as well as mash but made the test liberal on the
#' Melica null splits, through a few extreme samples.
#'
#' @return A `data.frame` with one row per set, ordered by `p`: `set`,
#'     `size` (analysed features), `score` (the mean of the top half of
#'     the set's normal scores; about 0.8 for a large set like the rest), `z`
#'     (the score standardised by the mean and standard deviation of
#'     its rotation distribution), `p` (one-sided, normal, from `z`), `fdr`
#'     (Benjamini-Hochberg) and `pRotation` (the share of rotations at
#'     least as extreme, at least `1 / (nrot + 1)`).
#'
#' @references Dørum G, Snipen L, Solheim M, Sæbø S (2009). Rotation
#'     testing in gene set enrichment analysis for small direct comparison
#'     experiments. Stat Appl Genet Mol Biol 8:34.
#'     doi:10.2202/1544-6115.1418
#'
#'     Dørum G, Snipen L, Solheim M, Sæbø S (2014). Rotation gene set
#'     testing for longitudinal expression data. Biom J 56:1055-1075.
#'     doi:10.1002/bimj.201100178
#'
#'     Langsrud Ø (2005). Rotation tests. Stat Comput 15:53-60.
#'     doi:10.1007/s11222-005-4789-5
#'
#'     Wu D, Lim E, Vaillant F, Asselin-Labat ML, Visvader JE, Smyth GK
#'     (2010). ROAST: rotation gene set tests for complex microarray
#'     experiments. Bioinformatics 26:2176-2182.
#'     doi:10.1093/bioinformatics/btq401
#'
#'     Majewski IJ, Ritchie ME, Phipson B, et al. (2010). Opposing roles of
#'     polycomb repressive complexes in hematopoietic stem and progenitor
#'     cells. Blood 116:731-739. doi:10.1182/blood-2009-12-260760
#'
#'     Ignatiadis N, Roquain E (2026). Empirical Bayes prepivoting under
#'     group invariance: false discovery rate control and moderated
#'     t-tests. arXiv:2609.26764
#'
#'     Efron B, Tibshirani R (2007). On testing the significance of sets of
#'     genes. Ann Appl Stat 1:107-129. doi:10.1214/07-AOAS101
#'
#' @examples
#' set.seed(1)
#' se <- simulateCurves(300)
#' res <- compareCurves(se, method = "test")
#' truth <- SummarizedExperiment::rowData(se)$truth
#' sets <- split(rownames(se), truth)
#' rotationSets(res, sets, nrot = 199)
#'
#' @export
rotationSets <- function(res, sets, test = c("diff", "rhythm"), nrot = 999L,
                         minSize = 5L, maxSize = 500L) {
  test <- match.arg(test)
  md <- S4Vectors::metadata(res)
  y <- md$logNorm
  ok <- stats::complete.cases(y)
  y <- y[ok, , drop = FALSE]
  X <- md$design
  ## tested coefficients: the contrast pair's curves (or their difference)
  iA <- md$gcols$basis[[1]]
  iB <- md$gcols$basis[[2]]
  C <- diag(ncol(X))
  C <- if (test == "diff") C[, iB, drop = FALSE] - C[, iA, drop = FALSE] else C[, c(iA, iB)]
  ## decorrelate the samples: group variance factors, random curves
  g <- md$group
  aw <- if (nlevels(droplevels(g)) > 1L) {
    limma::arrayWeights(y, X, var.group = g)
  } else {
    rep(1, ncol(y))
  }
  V <- diag(ncol(y))
  rd <- md$random
  if (!is.null(rd$Sigma0)) {
    gr <- .centredGram(md$basis)
    D <- cbind(1, .evalBasis(md$basis, md$time) %*% gr$Ghi)
    Z <- stats::model.matrix(~ 0 + md$individual)
    ## sum over individuals of D_i Sigma0 D_i' (zero between individuals)
    V <- V + stats::median(rd$tau2 / rd$s2, na.rm = TRUE) *
      (D %*% rd$Sigma0 %*% t(D)) * tcrossprod(Z)
  }
  V <- V / sqrt(tcrossprod(aw))
  e <- eigen(V, symmetric = TRUE)
  Wh <- e$vectors %*% (t(e$vectors) / sqrt(e$values))
  y <- y %*% Wh
  X <- Wh %*% X
  ## Langsrud: orthonormal bases of the nuisance, tested and error spaces
  N <- X %*% .nullSpace(t(C))
  B <- qr.resid(qr(N), X %*% C %*% solve(crossprod(C)))
  Q <- qr.Q(qr(cbind(N, B)), complete = TRUE)
  k <- ncol(C)
  pN <- qr(N)$rank
  dfE <- nrow(Q) - pN - k
  if (dfE < 1L) stop("no residual degrees of freedom")
  G <- y %*% Q[, -seq_len(pN), drop = FALSE]
  ## sets as row indices among the analysed features
  idx <- lapply(sets, function(s) {
    i <- if (is.character(s)) match(s, rownames(res)) else s
    match(intersect(i, which(ok)), which(ok))
  })
  size <- lengths(idx)
  keep <- size >= minSize & size <= maxSize
  if (!any(keep)) stop("no set with between minSize and maxSize analysed features")
  idx <- idx[keep]
  ## set statistic: the mean of the top half of the set's normal scores
  ## (mean50 of Wu et al. 2010), in one pass over all memberships
  gi <- unlist(idx, use.names = FALSE)
  si <- rep(seq_along(idx), lengths(idx))
  n <- lengths(idx)
  h <- ceiling(n / 2)
  start <- cumsum(c(1L, n[-length(n)]))
  stat <- function(G) {
    ## the feature's own residual variance: under rotation F is then a
    ## pivot whatever the feature's total variance, while a moderated
    ## variance keeps features with a large real change ranked high
    Fs <- rowMeans(G[, seq_len(k), drop = FALSE]^2) /
      rowMeans(G[, -seq_len(k), drop = FALSE]^2)
    v <- stats::qnorm((rank(Fs) - 0.5) / length(Fs))[gi]
    o <- order(si, -v)
    top <- seq_along(o) - start[si] + 1L <= h[si]
    drop(rowsum(v[o][top], si[top], reorder = FALSE)) / h
  }
  obs <- stat(G)
  m <- ncol(G)
  null <- vapply(seq_len(nrot), function(b) {
    R <- qr.Q(qr(matrix(stats::rnorm(m * m), m)))
    stat(G %*% R)
  }, numeric(length(obs)))
  null <- matrix(null, length(obs))
  ## each set standardised by its own rotation distribution, so that
  ## p-values are not bounded below by 1 / (nrot + 1)
  z <- (obs - rowMeans(null)) / apply(null, 1, stats::sd)
  p <- stats::pnorm(z, lower.tail = FALSE)
  out <- data.frame(
    set = names(idx), size = size[keep],
    score = obs, z = z, p = p,
    fdr = stats::p.adjust(p, "BH"),
    pRotation = (rowSums(null >= obs) + 1) / (nrot + 1), row.names = NULL
  )
  out[order(out$p), , drop = FALSE]
}

## Orthonormal basis of the null space of A (columns).
.nullSpace <- function(A) {
  s <- svd(A, nv = ncol(A))
  r <- sum(s$d > max(dim(A)) * max(s$d) * .Machine$double.eps)
  s$v[, setdiff(seq_len(ncol(A)), seq_len(r)), drop = FALSE]
}
