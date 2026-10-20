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
## sorted local false discovery rates (NA kept).
.lfdrQ <- function(lfdr) {
  q <- rep(NA_real_, length(lfdr))
  o <- order(lfdr, na.last = NA)
  q[o] <- cumsum(lfdr[o]) / seq_along(o)
  q
}

## Joint multivariate adaptive shrinkage of both group curves. Each
## feature's pair of curves (A, B) is expressed in L2-orthonormal
## coordinates with its own error covariance, and the prior is a mixture
## whose covariance classes are the categories of Pelikan et al.: no
## rhythm (point mass), the same rhythm in both groups (A = B), a rhythm
## in B only (gain) or A only (loss), and independent rhythms (change),
## each built on identity and single-coordinate covariances on a grid of
## scales. The mixture learns how often rhythms are shared, and each
## feature gets posterior probabilities of the five categories.
.mashJoint <- function(fit, basis, iA, iB, ngrid, nthreads = 1L) {
  if (!requireNamespace("mixsqp", quietly = TRUE)) {
    stop("method = \"mash\" needs the 'mixsqp' package")
  }
  gr <- .centredGram(basis)
  K <- length(iA)
  iAB <- c(iA, iB)
  M <- kronecker(diag(2), gr$Gh)
  Z <- fit$coef[, iAB, drop = FALSE] %*% M
  V <- aperm(.sandwich(fit$vcov[, iAB, iAB, drop = FALSE], t(M)), c(2, 3, 1))
  O <- matrix(0, K, K)
  base <- c(list(diag(K)), lapply(seq_len(K), function(i) `[<-`(O, i, i, 1)))
  blk <- function(a, b, c, d) rbind(cbind(a, b), cbind(c, d))
  Ul <- unlist(lapply(base, function(S) list(
    same = blk(S, S, S, S), gain = blk(O, O, O, S),
    loss = blk(S, O, O, O), change = blk(S, O, O, S)
  )), recursive = FALSE)
  cls <- names(Ul)
  m <- .mixFit(Z, V, Ul, null = which(cls == "same"), nthreads = nthreads)
  lev <- c("arrhythmic", "same", "gain", "loss", "change")
  comp <- c("arrhythmic", cls)[m$comp + 1L]
  prob <- matrix(NA_real_, nrow(Z), 5L, dimnames = list(rownames(Z), lev))
  prob[m$idx, ] <- vapply(lev, function(l) {
    rowSums(m$W[, comp == l, drop = FALSE])
  }, numeric(length(m$idx)))
  post <- m$posteriorMean
  dpost <- post[, K + seq_len(K), drop = FALSE] - post[, seq_len(K), drop = FALSE]
  ## local false sign rate of the centred change curve over the grid:
  ## d(t) = h(t)' (z_B - z_A), h(t) = (phi(t) - mean phi) G^(-1/2)
  tg <- .grid(basis, ngrid)
  H <- sweep(.evalBasis(basis, tg), 2, gr$m) %*% gr$Ghi
  lfsr <- matrix(NA_real_, nrow(Z), length(tg),
    dimnames = list(rownames(Z), NULL)
  )
  lfsr[m$idx, ] <- .mixLfsr(m$Zu, m$Vs, m$U, m$W, cbind(-H, H), nthreads)
  list(
    prob = prob, l2Shrunk = sqrt(rowSums(dpost^2)), lfsr = lfsr, tg = tg,
    mash = list(
      pi = tapply(m$pi, factor(comp, lev), sum), nullCov = m$nullCov,
      nullAdd = m$nullAdd, lfsr = lfsr, lfsrTime = tg,
      posteriorDiff = `dimnames<-`(
        dpost %*% gr$Ghi, list(rownames(Z), colnames(fit$coef)[iB])
      )
    )
  )
}

## The change curve (group B minus A) of every feature in L2-orthonormal
## coordinates, z = d G^(1/2), with its covariance (J x R x R), so that
## ||z|| is the L2 norm of the centred change curve.
.diffCoords <- function(fit, basis, iA, iB) {
  gr <- .centredGram(basis)
  V <- fit$vcov
  d <- fit$coef[, iB, drop = FALSE] - fit$coef[, iA, drop = FALSE]
  Vd <- V[, iB, iB, drop = FALSE] + V[, iA, iA, drop = FALSE] -
    V[, iA, iB, drop = FALSE] - V[, iB, iA, drop = FALSE]
  list(gr = gr, d = d, Z = d %*% gr$Gh, Vz = .sandwich(Vd, gr$Gh))
}

## M A_j M' for every slice of a J x K x K array A, as two mode products
## (two matrix multiplications) instead of a loop over j; returns
## J x R x R, symmetrised against rounding.
.sandwich <- function(A, M) {
  J <- dim(A)[1]
  K <- dim(A)[2]
  R <- nrow(M)
  X <- aperm(array(matrix(A, J * K, K) %*% t(M), c(J, K, R)), c(1, 3, 2))
  X <- array(matrix(X, J * R, K) %*% t(M), c(J, R, R))
  (X + aperm(X, c(1, 3, 2))) / 2
}

## The mash mixture fit with mashr's defaults (normalised prior
## covariances, sqrt(2) grid, point mass at zero with null-biased prior
## weight 10, mixture weights by mixsqp), but with likelihoods and
## posteriors computed in C++ for per-feature error covariances V.
## With calibrate, the error covariances are calibrated as
## L_j C L_j' + E (V_j = L_j L_j'), with the scale correction C and the
## additive noise E common to all features, estimated by maximum
## likelihood by EM jointly with the mixture weights: a multivariate
## empirical null (Efron 2004), as mashr::estimate_null_correlation()
## estimates a common V. It absorbs noise shared across features
## through sample-level variation, which would otherwise be read as
## small effects in every feature; and the null weight is raised to a
## conservative Bayes-factor bound. calibrate = FALSE reproduces mashr.
## Features whose effects or error covariance are unusable (non-finite,
## or not positive definite) get NA.
.mixFit <- function(Z, V, Ulist, nullweight = 10, calibrate = TRUE,
                    null = integer(0), nfit = 5000L, nthreads = 1L) {
  J <- nrow(Z)
  R <- ncol(Z)
  S <- matrix(t(apply(V, 3, function(v) sqrt(diag(v)))), J, R)
  ok <- rowSums(is.finite(Z)) == R & rowSums(is.finite(S)) == R
  Zo <- Z[ok, , drop = FALSE]
  So <- S[ok, , drop = FALSE]
  gmin <- min(So) / 10
  gmax <- if (all(Zo^2 <= So^2)) 8 * gmin else 2 * sqrt(max(Zo^2 - So^2))
  grid <- sqrt(2)^(-ceiling(log2(gmax / gmin) / log2(sqrt(2))):0) * gmax
  Ulist <- lapply(Ulist, function(u) u / max(diag(u)))
  U <- c(list(matrix(0, R, R)), unlist(lapply(grid^2, function(g) {
    lapply(Ulist, `*`, g)
  }), recursive = FALSE))
  U <- array(unlist(U), c(R, R, length(U)))
  ## index into Ulist of every component (0: the point mass)
  comp <- c(0L, rep(seq_along(Ulist), length(grid)))
  isNull <- comp == 0L | comp %in% null
  Vo <- V[, , ok, drop = FALSE]
  ## mixture weights by mixsqp given the error covariances Vs
  weights <- function(Vs) {
    ll <- .mixLoglik(Zo, Vs, U, nthreads)
    mx <- apply(ll, 1, max)
    ## the null component needs only V_j positive definite
    use <- is.finite(mx)
    lik <- exp(ll[use, , drop = FALSE] - mx[use])
    P <- ncol(lik)
    A <- rbind(diag(P), lik)
    w <- c(c(nullweight, rep(1, P - 1)) - 1, rep(1, nrow(lik)))
    ## exact likelihood matrix: the truncated SVD only saves time with
    ## thousands of components
    pi <- mixsqp::mixsqp(A[w != 0, , drop = FALSE], w[w != 0], rep(1, P),
      control = list(verbose = FALSE, eps = 1e-6, numiter.em = 20, tol.svd = 0)
    )$x
    pi <- pi / sum(pi)
    W <- lik * rep(pi, each = nrow(lik))
    rs <- rowSums(W)
    list(
      pi = pi, W = W / rs, use = use, Vs = Vs, lik = lik,
      loglik = sum(log(rs) + mx[use])
    )
  }
  C <- diag(R)
  E <- matrix(0, R, R)
  f <- weights(Vo)
  if (calibrate) {
    ## maximum likelihood for C = Lc Lc', E = Le Le' and the weights of the
    ## components that carry weight (softmax, with the null penalty) by
    ## L-BFGS, with exact gradients (Fisher's identity; .nullObjGrad).
    ## The outer loop refreshes the active components with mixsqp over
    ## all of them.
    low <- lower.tri(C, diag = TRUE)
    nl <- sum(low)
    Lf <- function(x) `[<-`(matrix(0, R, R), low, x)
    ## genes whose curves are not estimable carry no information on the
    ## null and make the covariances numerically singular
    g <- which(f$use & apply(So, 1, max) <= 10)
    ## the few null parameters need no more than nfit features (an evenly
    ## spaced subset, reproducible without a seed); the weights and all
    ## posteriors below use every feature
    if (length(g) > nfit) g <- g[round(seq(1, length(g), length.out = nfit))]
    Zu <- Zo[g, , drop = FALSE]
    Vu <- Vo[, , g, drop = FALSE]
    th <- c(diag(R)[low], diag(min(So), R)[low])
    for (it in seq_len(3L)) {
      act <- union(1L, which(f$pi > 1e-8 * max(f$pi)))
      Ua <- U[, , act, drop = FALSE]
      nw <- c(nullweight - 1, rep(0, length(act) - 1))
      cache <- new.env()
      obj <- function(x) {
        if (!identical(x, cache$x)) {
          Lc <- Lf(x[seq_len(nl)])
          Le <- Lf(x[nl + seq_len(nl)])
          eta <- x[-seq_len(2 * nl)]
          pa <- exp(eta - max(eta))
          pa <- pa / sum(pa)
          Vs <- .scaleCov(Vu, tcrossprod(Lc), nthreads) +
            as.vector(tcrossprod(Le))
          o <- .nullObjGrad(Zu, Vu, Vs, Ua, log(pa), nthreads)
          v <- -o$loglik - sum(nw * log(pa))
          M <- o$M * -nrow(Zu)
          list2env(list(
            x = x, value = if (is.finite(v)) v else .Machine$double.xmax,
            grad = c(
              (M[, , 1] %*% Lc)[low], (M[, , 2] %*% Le)[low],
              -(o$ws - nrow(Zu) * pa + nw - sum(nw) * pa)
            )
          ), cache)
        }
        cache
      }
      x0 <- c(th, log(pmax(f$pi[act], 1e-12)))
      op <- stats::optim(x0,
        function(x) obj(x)$value, function(x) obj(x)$grad,
        method = "L-BFGS-B",
        ## changes of the (subset) log-likelihood below ~0.01 do not matter
        control = list(
          maxit = 200L,
          factr = 1e-2 / .Machine$double.eps / abs(obj(x0)$value),
          parscale = c(rep(1, nl), rep(stats::median(So), nl), rep(1, length(act)))
        )
      )
      th <- op$par[seq_len(2 * nl)]
      C <- tcrossprod(Lf(th[seq_len(nl)]))
      E <- tcrossprod(Lf(th[nl + seq_len(nl)]))
      f <- weights(.scaleCov(Vo, C, nthreads) + as.vector(E))
      ## log-likelihood units on the subset: smaller changes do not move
      ## the null parameters noticeably
      if (it > 1L && abs(op$value - prev) < 1) break
      prev <- op$value
    }
  }
  ## conservative null weight from Bayes factors (Zhang, Carbonetto and
  ## Stephens 2026): under the null a Bayes factor has mean 1 whatever the
  ## prior, so the largest share of features whose sorted Bayes factors
  ## average below 1 bounds pi0 from below. The null is the point mass and
  ## the components listed in null.
  pi <- f$pi
  p0 <- sum(pi[isNull])
  bf <- sort(drop(f$lik[, !isNull, drop = FALSE] %*% pi[!isNull]) /
    drop(f$lik[, isNull, drop = FALSE] %*% pi[isNull]) * p0 / (1 - p0))
  hit <- which(cumsum(bf) / seq_along(bf) >= 1)
  pi0 <- if (length(hit)) hit[1] / length(bf) else 1
  W <- f$W
  if (calibrate && pi0 > p0 && p0 < 1) {
    pi <- ifelse(isNull, pi * pi0 / p0, pi * (1 - pi0) / (1 - p0))
    W <- f$lik * rep(pi, each = nrow(f$lik))
    W <- W / rowSums(W)
  }
  use <- f$use
  Vs <- f$Vs
  idx <- which(ok)[use]
  lfdr <- rep(NA_real_, J)
  lfdr[idx] <- W[, 1]
  post <- matrix(NA_real_, J, R, dimnames = dimnames(Z))
  post[idx, ] <- .mixPosteriorMean(
    Zo[use, , drop = FALSE], Vs[, , use, drop = FALSE], U, W
  )
  list(
    lfdr = lfdr, pi = pi, posteriorMean = post, nullCov = C,
    nullAdd = E, W = W, idx = idx, comp = comp, U = U,
    Vs = Vs[, , use, drop = FALSE], Zu = Zo[use, , drop = FALSE]
  )
}
