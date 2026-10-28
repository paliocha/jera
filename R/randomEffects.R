## Random individual curves for repeated individuals (trees, plants) in
## compareCurves(individual =). The working model of the fitted negative
## binomial GLM (Breslow and Clayton 1993) is linear,
## z_s = x_s' beta + b_s' u_i(s) + e_s, with b_s = (1, B(t_s)) in
## L2-orthonormal coordinates, w_s Var(e_s) = s2_j and a random curve
## u_i ~ N(0, tau2_j Sigma0) per individual. Sigma0 is a shape shared by
## all features and tau2_j a scalar per feature: four individuals carry
## too little information for a covariance per feature, and the scalar
## times shared shape gives (n_ind - G)(1 + K) degrees of freedom to tau2_j
## instead of n_ind - G (the idea of limma::duplicateCorrelation, with a
## variance per feature). Estimation is by moments on the individuals' own
## curves (split-plot analysis of variance, closed form, batched over
## features), moderated across features by limma::squeezeVar; the
## covariance of the fitted coefficients is then the sandwich of the
## fixed-weight estimator, exact whatever the weights.

## Row-wise Kronecker products of A and B (n x ncol(A) ncol(B)): the
## outer products a_i (x) b_i stacked as rows, so that a features x n
## matrix of weights times it gives all sum_i w_ji a_i b_i' at once.
.rowKron <- function(A, B = A) {
  A[, rep(seq_len(ncol(A)), ncol(B)), drop = FALSE] *
    B[, rep(seq_len(ncol(B)), each = ncol(A)), drop = FALSE]
}

## Batched product A_j B_j of two features x p x p arrays.
.bmm <- function(A, B) {
  J <- dim(A)[1]
  p <- dim(A)[2]
  out <- 0
  for (b in seq_len(p)) {
    out <- out + matrix(A[, , b], J)[, rep(seq_len(p), p)] *
      matrix(B[, b, ], J)[, rep(seq_len(p), each = p)]
  }
  array(out, c(J, p, p))
}

## Wald F-tests of the contrasts L (p x r) of the coefficients (features
## x p) with covariance V (features x p x p) and denominator degrees of
## freedom df (a number or one per feature).
.waldTest <- function(coef, V, df, L, nthreads = 1L) {
  r <- ncol(L)
  b <- coef %*% L
  Vi <- .cholInverse(aperm(.sandwich(V, t(L)), c(2, 3, 1)), nthreads)
  W <- rowSums(b[, rep(seq_len(r), r), drop = FALSE] *
    b[, rep(seq_len(r), each = r), drop = FALSE] * t(matrix(Vi, r * r)))
  stats::pf(W / r, r, df, lower.tail = FALSE)
}

## Each individual's own curve, by weighted least squares on the working
## response without the nuisance covariates (columns nuis of X, e.g. batch
## and RUV factors), whose fitted effect is taken from the fit: its
## coefficients (features x individuals x m), their covariance up to the
## scale s2 (features x individuals x m x m), the weighted residual sum of
## squares and the number of observations. D: samples x m, the design of an
## individual's curve (the intercept and the basis). `ok` marks the curves
## that are estimable (m observations, a full-rank D_i, sampled over the
## whole course: `covered`, one per individual); the others are 0.
## ponytail: all individuals' curves and covariances are held at once
## (features x individuals x m^2 doubles: 70 MB at 30k features, 6
## individuals and K = 3); loop over blocks of features if memory binds.
.individualCurves <- function(fit, X, id, D, nuis = integer(0), nthreads = 1L,
                              covered = TRUE) {
  m <- ncol(D)
  w <- fit$work$w
  J <- nrow(w)
  main <- setdiff(seq_len(ncol(X)), nuis)
  cf <- replace(fit$coef, is.na(fit$coef), 0)
  z <- fit$work$r + cf[, main, drop = FALSE] %*% t(X[, main, drop = FALSE])
  I <- nlevels(id)
  coef <- array(0, c(J, I, m))
  cov <- array(0, c(J, I, m, m))
  ssw <- n <- matrix(0, J, I)
  ok <- matrix(FALSE, J, I)
  covered <- rep_len(covered, I)
  for (i in seq_len(I)) {
    s <- which(id == levels(id)[i])
    Di <- D[s, , drop = FALSE]
    Wi <- w[, s, drop = FALSE]
    V <- aperm(.cholInverse(array(t(Wi %*% .rowKron(Di)), c(m, m, J)), nthreads), c(3, 1, 2))
    g <- (Wi * z[, s, drop = FALSE]) %*% Di
    ci <- vapply(seq_len(m), function(a) rowSums(matrix(V[, a, ], J) * g), numeric(J))
    n[, i] <- rowSums(Wi > 0)
    ## an individual (almost) without counts of a feature has weights near
    ## 0 and a curve of no information: not estimable, as with too few times
    ## an individual not sampled over the whole course has no curve there
    ok[, i] <- covered[i] & n[, i] >= m & qr(Di)$rank == m &
      rowSums(is.finite(ci)) == m &
      V[, 1, 1] < 1e6 * stats::median(V[, 1, 1], na.rm = TRUE)
    ssw[, i] <- rowSums(Wi * (z[, s, drop = FALSE] - tcrossprod(ci, Di))^2)
    ## 0, not NA, where not estimable: the sums over individuals skip it
    ssw[!ok[, i], i] <- 0
    ci[!ok[, i], ] <- 0
    V[!ok[, i], , ] <- 0
    coef[, i, ] <- ci
    cov[, i, , ] <- V
  }
  list(coef = coef, cov = cov, ssw = ssw, n = n, ok = ok)
}

## Replaces the covariance, degrees of freedom and tests of a fit by those
## of the random individual curves model. id: individual per sample; g:
## group per sample (individuals are nested in groups); D: the design of
## an individual's curve, (1, B(t) G^(-1/2)) in L2-orthonormal coordinates
## (see .individualCurves), so that Sigma0 has trace 1 + K and tau2 is
## a variance per L2 direction. fit$work holds the working residuals and
## weights of the final fit (log2 scale). nuis: the columns of X removed
## from the response before the individuals' curves are fitted, the batch
## columns. The RUV scores are not: they follow the individuals, absorb a
## part of their curves in the fit, and the covariance of the coefficients
## needs the whole random curve (removing them underestimated tau2: with
## five factors in a null simulation 24% of the p-values were below 0.05).
##  1. Individuals' curves c_i; the noise covariance of c_i is s2 A_i^-1.
##  2. Noise: the residual sum of squares of the individual curves (within
##     stratum), moderated across features (s2~, Smyth 2004; Phipson et al.
##     2016 for the robust hyperparameters), a fit saturated in individuals
##     that quirks do not inflate.
##  3. Between individuals: with Q_g = sum_i (c_i - cbar_g)(c_i - cbar_g)',
##     Sigma-hat = [sum_g Q_g - s2~ sum_g (1 - 1/n_g) sum_i A_i^-1] /
##     (n_ind - G), the unbiased moment of Jackson et al. (2010) with equal
##     weights. Sigma0: the trimmed mean over features of Sigma-hat / s2~,
##     made positive definite and of trace m. tau2_j: moderated
##     M_j = tr(Sigma0^-1 sum_g Q_g) / ((n_ind - G) m), whose mean is tau2_j
##     plus a noise share v_j, minus v_j. Its degrees of freedom are
##     (n_ind - G) m d_eff with the effective dimension d_eff of the
##     quadratic form under noise alone (conservative for large tau2).
##  4. V = s2~ A^-1 + tau2~ A^-1 N A^-1, N = sum_i T_i Sigma0 T_i',
##     T_i = X_i' W_i D_i, with A = X' W X of the fixed fit.
##  5. F-tests with the Satterthwaite (1946) denominator degrees of freedom
##     of each contrast, from the shares of the two strata in its variance.
## ponytail: a shared shape and one scalar per feature, from at least
## 3 individuals; a second harmonic's own variance is not estimable from
## 4 df. Per-feature shapes, or a variance per harmonic, would need more
## individuals.
.randomCurves <- function(fit, X, D, id, g, nuis = integer(0), nthreads = 1L,
                          covered = TRUE) {
  m <- ncol(D)
  K <- m - 1L
  p <- ncol(X)
  J <- nrow(fit$coef)
  ic <- .individualCurves(fit, X, id, D, nuis, nthreads, covered)
  ok <- ic$ok
  gi <- as.integer(g)[match(levels(id), as.character(id))]
  if (!any(ok)) {
    fit$random <- list(why = "no individual has enough distinct times for its own curve")
    return(fit)
  }
  avg <- rowMeans(fit$logNorm, na.rm = TRUE)
  ## within stratum: noise
  dfW <- rowSums(ic$n * ok) - m * rowSums(ok) - length(nuis)
  dfW[dfW < 1] <- NA
  sq <- limma::squeezeVar(rowSums(ic$ssw) / dfW, dfW,
    covariate = avg, robust = TRUE
  )
  s2 <- sq$var.post
  ## a fit that has diverged (a fitted mean near 0 for a positive count)
  ## has no usable noise variance: not estimable
  s2[!(s2 < 1e6 * stats::median(s2, na.rm = TRUE))] <- NA
  ## between strata: moments of the individuals' curves per group
  nG <- vapply(seq_len(nlevels(g)), function(k) rowSums(ok[, gi == k, drop = FALSE]), numeric(J))
  Q <- Cn <- 0
  for (k in seq_len(nlevels(g))) {
    ik <- which(gi == k)
    cs <- Reduce(`+`, lapply(ik, function(i) ic$coef[, i, ]))
    css <- Reduce(`+`, lapply(ik, function(i) .rowKron(ic$coef[, i, ])))
    ## sum of the individuals' A^-1 (0 where not estimable)
    cn <- Reduce(`+`, lapply(ik, function(i) matrix(ic$cov[, i, , ], J)))
    n1 <- pmax(nG[, k], 1)
    Q <- Q + css - .rowKron(matrix(cs, J)) / n1
    Cn <- Cn + (1 - 1 / n1) * cn
  }
  dfB <- rowSums(pmax(nG - 1, 0))
  dfB[dfB < 1 | is.na(s2)] <- NA
  if (all(is.na(dfB))) {
    stop("fewer than three individuals with enough distinct times for random individual curves")
  }
  tm <- function(A) {
    matrix(apply(A, 2, mean, trim = 0.1, na.rm = TRUE), m)
  }
  S0 <- tm((Q - s2 * Cn) / dfB / s2)
  e <- eigen((S0 + t(S0)) / 2, symmetric = TRUE)
  ev <- if (max(e$values) > 0) {
    pmax(e$values, 0.05 * max(e$values))
  } else {
    rep(1, m)
  }
  ev <- ev * m / sum(ev)
  S0 <- e$vectors %*% (ev * t(e$vectors))
  S0i <- e$vectors %*% (t(e$vectors) / ev)
  L <- e$vectors * rep(sqrt(ev), each = m)
  ## effective dimension of the whitened noise
  Wh <- e$vectors %*% (t(e$vectors) / sqrt(ev))
  lw <- eigen(Wh %*% tm(Cn / dfB) %*% Wh, symmetric = TRUE, only.values = TRUE)$values
  deff <- min(max(sum(lw)^2 / (m * sum(lw^2)), 1 / m), 1)
  M <- drop(Q %*% c(S0i)) / dfB / m
  v <- s2 * drop(Cn %*% c(S0i)) / dfB / m
  dfM <- dfB * m * deff
  sq2 <- limma::squeezeVar(M, dfM, covariate = avg, robust = TRUE)
  ## ponytail: the prior df of tau2 capped at the residual df. With few
  ## individuals (dfM about 5) squeezeVar overestimated it (median 28, up
  ## to Inf against a true 8), which inflated nuTau and made 2 + 2 designs
  ## anti-conservative (2.6% of null p-values below 0.01; 1.4% capped, as
  ## 3 + 3). Conservative where the prior is truly stronger; an unbiased
  ## estimate of d0 at small df would replace it.
  d0 <- pmin(sq2$df.prior, dfM)
  sq2$var.post <- (d0 * sq2$var.prior + dfM * M) / (d0 + dfM)
  sq2$df.prior <- d0
  tau2 <- pmax(sq2$var.post - v, 0)
  ## covariance of the coefficients: noise plus the individuals' share
  w <- fit$work$w
  Ainv <- .infoInverse(X, w, nthreads)
  N <- 0
  for (i in seq_len(nlevels(id))) {
    s <- which(id == levels(id)[i])
    TL <- matrix(w[, s, drop = FALSE] %*% .rowKron(X[s, , drop = FALSE], D[s, , drop = FALSE]), J * p, m) %*% L
    for (cc in seq_len(m)) N <- N + .rowKron(matrix(TL[, cc], J))
  }
  Vs <- Ainv * s2
  Vt <- .bmm(.bmm(Ainv, array(N, c(J, p, p))), Ainv) * tau2
  V <- Vs + Vt
  ## a nearly separated fit (A nearly singular) times a large tau2 breaks
  ## down numerically (negative variances): such features are not estimable
  V[rowSums(matrix(V, J)[, (seq_len(p) - 1) * (p + 1) + 1, drop = FALSE] < 0, na.rm = TRUE) > 0, , ] <- NA
  nuS <- dfW + sq$df.prior
  nuT <- dfM + sq2$df.prior
  ## Satterthwaite: the strata's shares of the contrast's variance
  satt <- function(L) {
    a <- aperm(.sandwich(Vs, t(L)), c(2, 3, 1))
    b <- aperm(.sandwich(Vt, t(L)), c(2, 3, 1))
    r <- ncol(L)
    sh <- colSums(matrix(.cholInverse(a + b, nthreads) * a, r * r)) / r
    1 / (sh^2 / nuS + (1 - sh)^2 / nuT)
  }
  cf <- fit$coef
  fit$vcov <- V
  fit$df <- satt(diag(p)[, 2 + seq_len(2 * K), drop = FALSE])
  fit$test <- function(L) .waldTest(cf, V, satt(L), L, nthreads)
  ## cov: the covariance of each curve up to the factor s2
  fit$random <- list(
    Sigma0 = S0, tau2 = tau2, s2 = s2, nuTau = nuT, nuS = nuS,
    d0 = c(s2 = stats::median(sq$df.prior), tau2 = stats::median(sq2$df.prior)),
    coef = ic$coef, cov = ic$cov, ok = ok, group = gi,
    ## beyond 10 (a 1000-fold spread on log2) the variance comes from
    ## near-zero counts in some individual, not from curves: NA
    sdIndividual = replace(sqrt(tau2 * sum(diag(S0)[-1])), sqrt(tau2 * sum(diag(S0)[-1])) > 10, NA)
  )
  fit
}

## Individuals whose curves stand out from those of the others, by the
## genome-wide size of their deviation from the group curve relative to
## the noise of the curve (as .outlierLibraries does for libraries): level
## (the intercept) and shape (the basis coefficients, Mahalanobis), each
## the median over features of the squared standardised deviation relative
## to its null median (1 under independent noise and no individual effect;
## the same value > 1 for all individuals means persistent individual
## effects), and the ratio to the median of the other individuals. No
## p-values: with a few individuals and correlated features there is no
## valid null; flagged at `ratio` times the others (2.5: the 99th
## percentile of the largest ratio between exchangeable individuals was
## at most 1.6 in null simulations, 2.6 with 20 strong co-expression
## modules). The deviation of an
## individual from the fitted group curve has the noise covariance
## s2 A_i^-1 (1 - 1/n_g). Needs three individuals with a statistic, and
## three in its group: with two, their deviations from the group curve
## mirror each other and an atypical individual's partner stands out too.
.outlierIndividuals <- function(fit, Gh, id, glev, gcols, ratio = 2.5, minFeatures = 50L) {
  rd <- fit$random
  J <- dim(rd$coef)[1]
  I <- dim(rd$coef)[2]
  m <- dim(rd$coef)[3]
  K <- m - 1L
  ## each group's curve: intercept (plus its level) and basis coordinates
  mu <- lapply(seq_along(glev), function(k) {
    l <- gcols$level[k]
    cbind(
      fit$coef[, 1] + if (is.na(l)) 0 else fit$coef[, l],
      fit$coef[, gcols$basis[[k]], drop = FALSE] %*% Gh
    )
  })
  nG <- vapply(seq_along(glev), function(k) rowSums(rd$ok[, rd$group == k, drop = FALSE]), numeric(J))
  sh <- c(outer(2:m, m * seq_len(K), `+`))
  stat <- vapply(seq_len(I), function(i) {
    k <- rd$group[i]
    d <- rd$coef[, i, ] - mu[[k]]
    S <- matrix(rd$cov[, i, , ], J) * rd$s2 * (1 - 1 / nG[, k])
    use <- rd$ok[, i] & nG[, k] >= 3 & is.finite(rowSums(d)) & is.finite(rowSums(S))
    if (sum(use) < minFeatures) {
      return(c(NA_real_, NA_real_))
    }
    Si <- .cholInverse(array(t(S[use, sh, drop = FALSE]), c(K, K, sum(use))))
    dd <- d[use, -1, drop = FALSE]
    c(
      stats::median(d[use, 1]^2 / S[use, 1]) / stats::qchisq(0.5, 1),
      stats::median(rowSums(.rowKron(dd) * t(matrix(Si, K * K))), na.rm = TRUE) /
        stats::qchisq(0.5, K)
    )
  }, numeric(2))
  vs <- function(x) {
    if (sum(!is.na(x)) < 3) {
      return(rep(NA_real_, I))
    }
    vapply(seq_len(I), function(i) x[i] / stats::median(x[-i], na.rm = TRUE), numeric(1))
  }
  out <- data.frame(
    individual = levels(id), group = glev[rd$group], nLib = tabulate(id),
    level = stat[1, ], shape = stat[2, ],
    levelRatio = vs(stat[1, ]), shapeRatio = vs(stat[2, ])
  )
  out$flagged <- (pmax(out$levelRatio, out$shapeRatio, na.rm = TRUE) >= ratio) %in% TRUE
  if (sum(out$flagged) > I / 2) {
    warning(sprintf(
      "%d of %d individuals stand out together: a shared factor rather than single atypical individuals; see metadata(res)$outlierIndividuals",
      sum(out$flagged), I
    ), call. = FALSE)
  } else if (any(out$flagged)) {
    warning(sprintf(
      "individuals %s stand out from the other individuals (squared deviation of the curve at least %g times theirs); see metadata(res)$outlierIndividuals",
      paste(out$individual[out$flagged], collapse = ", "), ratio
    ), call. = FALSE)
  }
  out
}
