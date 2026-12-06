#' Cluster fitted curves by shape, accounting for their uncertainty
#'
#' Groups the fitted time courses of features into clusters of similar
#' curves by extreme deconvolution (Bovy, Hogg and Roweis 2011): a mixture
#' of Gaussians for the true curves, observed with the known error
#' covariance of each feature. A noisy feature is therefore assigned
#' softly, not forced into the nearest centre, and the clusters are not
#' inflated by the average estimation noise, as with [stats::kmeans()] on
#' curve coordinates or on [functionalPCA()] scores.
#'
#' Each curve \eqn{f_j = \phi^\top c_j} is expressed in L2-orthonormal
#' coordinates \eqn{z_j} (as in [compareCurves()] with `method = "mash"`),
#' so that Euclidean distance is the L2 distance of the centred curves,
#' with error covariance \eqn{V_j} from the fit, inflated to the F-test
#' where `metadata(res)$df` is available. The model is \eqn{z_j \sim
#' \sum_k \pi_k N(\mu_k, T_k + V_j)}, fitted by EM from a k-means start
#' (the best of `nstart` k-means runs). The covariance \eqn{T_k} has
#' an inverse-Wishart prior centred at the typical error variance (a
#' penalised fit, which Yang et al. 2024 found more accurate), and a
#' cluster with fewer than \eqn{r + 2} effective members (\eqn{r} the
#' dimension of the coordinates) is dropped. Cluster covariances are full,
#' so the amplitude of a curve varies within a cluster: a cluster is a
#' family of shapes, not a single curve. With `flat = TRUE` an extra
#' component, a flat curve with no spread (cluster `0`), absorbs
#' non-varying features.
#'
#' The number of clusters is chosen from `K` by the integrated completed
#' likelihood (Biernacki et al. 2000), which adds the entropy of the
#' assignments to the BIC and so prefers well separated clusters; the BIC
#' is reported too. The choice is made on a random subsample of `nfit`
#' features (use [set.seed()] for reproducibility), followed by one refit
#' on all features. Clusters are numbered by the time of the peak of their
#' mean curve. Results do not depend on the number of threads.
#'
#' `misfit` is the squared Mahalanobis distance of each curve from its
#' most probable cluster,
#' \eqn{(z_j - \mu_k)^\top (T_k + V_j)^{-1} (z_j - \mu_k)}
#' (for the flat component \eqn{z_j^\top V_j^{-1} z_j}), and `pMisfit`
#' its upper tail on a chi-square with \eqn{r} degrees of freedom, its
#' distribution if the curve came from that cluster (with stored degrees
#' of freedom \eqn{V_j} is inflated to the F-test, so the chi-square
#' still applies; with `shape = TRUE` only approximately, the directions
#' lying on a sphere). Small
#' values mark curves that no cluster explains, such as a response shape
#' shared by too few features to form a cluster of their own. When the
#' clusters fit, at most about a fraction \eqn{\alpha} of curves fall
#' below \eqn{\alpha}: in simulations with three clusters 1-2.4% fell
#' below 0.05, as each curve is measured from the cluster it fits best.
#'
#' The bands of the mean curves are pointwise and use the information
#' \eqn{\sum_j r_{jk} (T_k + V_j)^{-1}} given the assignments, so they
#' ignore uncertainty in the assignments themselves and are somewhat
#' narrow. Shape is not separated from size and curves are not aligned in
#' time; see [compareCurves()] for phase shifts. Errors are taken as
#' independent between features. Like mash, the method uses the curves'
#' estimates and covariances only, not their posterior (shrunk) versions.
#'
#' @param res Output of [compareCurves()].
#' @param K Numbers of clusters to try (excluding the flat component), or
#'     a single number.
#' @param curves Which curve per feature: `"difference"` (group B minus
#'     group A), `"A"` or `"B"`.
#' @param features Logical or integer index of rows of `res` to cluster;
#'     defaults to DiffR features.
#' @param flat Add the flat component (not with `shape = TRUE`).
#' @param shape Cluster the shape of the curves, not their size: each
#'     curve is divided by its L2 norm and its covariance by the squared
#'     norm (the noise relative to the size, radial part included: the
#'     projected form is singular and over-splits the curved set of
#'     directions). Curves with a squared norm
#'     below `gate` times the trace of their covariance have no usable
#'     direction and go to cluster `0`, which has no flat component here.
#'     The mean curves are then unit-norm directions.
#' @param gate Squared signal-to-noise below which a curve is not
#'     normalised (`shape = TRUE`).
#' @param criterion `"ICL"` or `"BIC"`, the criterion that picks `K`.
#' @param nstart Number of k-means starts for the initial clusters.
#' @param nfit Number of features used to choose `K`.
#' @param minProb Smallest posterior probability for a feature to be
#'     given a cluster; below it `cluster` is `NA`.
#' @param level Level of the pointwise bands of the mean curves (normal
#'     quantiles: the standard errors come from the information of the
#'     mixture fit over the features, which has no degrees of freedom).
#' @param ngrid Number of time points of the returned curves.
#' @param maxit,tol Maximum number of EM iterations and the smallest
#'     change in the mean log-likelihood per feature.
#' @param BPPARAM A [BiocParallel::BiocParallelParam]; its number of
#'     workers is the number of OpenMP threads, as in [compareCurves()].
#' @param nthreads Deprecated: give the number of threads as the number
#'     of workers of `BPPARAM`.
#'
#' @return A `DataFrame` with a row per feature in `features`: `cluster`
#'     (factor; `0` is the flat component; `NA` below `minProb` and for
#'     features without a usable curve), `maxProb`, `prob` (matrix of
#'     the posterior probability of every cluster), `misfit` and
#'     `pMisfit` (see Details). `metadata()` holds
#'     `centers` (clusters x coordinates) and `coef` (mean curves as basis
#'     coefficients), `cov` (the covariance \eqn{T_k} of the true curves),
#'     `pi`, `grid`, `meanCurve`, `lower` and `upper` (grid x clusters),
#'     `spread` (pointwise standard deviation of the true curves in the
#'     cluster), `criteria` (log-likelihood, BIC and ICL per `K`, on the
#'     `nfit` features), `members` (IDs with probability of at least
#'     `minProb` per cluster) and `universe` (all clustered IDs). For GO
#'     enrichment use `members` against `universe`, not the genome.
#'
#' @references Bovy J, Hogg DW, Roweis ST (2011). Extreme deconvolution:
#'     inferring complete distribution functions from noisy, heterogeneous
#'     and incomplete observations. Ann Appl Stat 5:1657-1677.
#'
#'     Chiou JM, Li PL (2007). Functional clustering and identifying
#'     substructures of longitudinal data. J R Stat Soc B 69:679-699.
#'
#'     James GM, Sugar CA (2003). Clustering for sparsely sampled
#'     functional data. J Am Stat Assoc 98:397-408.
#'
#'     Yang Y, Carbonetto P, Gerard D, Stephens M (2024). Improved methods
#'     for empirical Bayes multivariate multiple testing and effect size
#'     estimation. arXiv:2406.08784. doi:10.48550/arXiv.2406.08784
#'
#'     Biernacki C, Celeux G, Govaert G (2000). Assessing a mixture model
#'     for clustering with the integrated completed likelihood. IEEE Trans
#'     Pattern Anal Mach Intell 22:719-725.
#'
#' @examples
#' set.seed(1)
#' res <- compareCurves(simulateCurves(300))
#' cl <- clusterCurves(res, K = 2:3, nstart = 1)
#' table(cl$cluster, useNA = "ifany")
#' md <- S4Vectors::metadata(cl)
#' matplot(md$grid, md$meanCurve, type = "l", xlab = "time")
#'
#' @export
clusterCurves <- function(
      res, K = 2:8, curves = c("difference", "A", "B"),
      features = res$category %in% c("change", "gain", "loss"), flat = TRUE,
      shape = FALSE, gate = 4, criterion = c("ICL", "BIC"), nstart = 3L, nfit = 5000L, minProb = 0.8,
      level = 0.95, ngrid = 96L, maxit = 100L, tol = 1e-5,
      BPPARAM = BiocParallel::SerialParam(), nthreads = NULL
) {
    curves <- match.arg(curves)
    criterion <- match.arg(criterion)
    if (is.null(nthreads)) {
        nthreads <- BiocParallel::bpnworkers(BPPARAM)
    } else {
        .Deprecated(msg = paste(
            "clusterCurves(): 'nthreads' is deprecated; give the number of",
            "threads as the number of workers of 'BPPARAM'"
        ))
    }
    md <- S4Vectors::metadata(res)
    b <- md$basis
    if (is.logical(features)) features <- which(features %in% TRUE)
    ids <- rownames(res)[features]
    gr <- .centredGram(b)
    ev <- eigen(gr$G, symmetric = TRUE)
    E <- ev$vectors[, ev$values > 1e-10 * max(ev$values), drop = FALSE]
    Kb <- nrow(gr$G)
    iA <- 2 + seq_len(Kb)
    iB <- iA + Kb
    GE <- gr$Gh %*% E
    cc <- switch(curves,
        difference = .curveCoords(md, rbind(-GE, GE), c(iA, iB), features),
        A = .curveCoords(md, GE, iA, features),
        B = .curveCoords(md, GE, iB, features)
    )
    Z <- cc$Z
    V <- .tInflate(Z, cc$V, md$df[features], nthreads)
    R <- ncol(Z)
    ## usable features: finite curve and a positive definite covariance
    ok <- rowSums(is.finite(Z)) == R & colSums(is.finite(matrix(V, R * R))) == R * R
    ok[ok] <- !is.na(.cholInverse(V[, , ok, drop = FALSE], nthreads)[1L, 1L, ])
    ## shape: curves too close to zero to have a direction go to cluster 0
    gated <- rep(FALSE, length(ok))
    if (shape) {
        flat <- FALSE
        n2 <- rowSums(Z^2)
        gated <- ok & !(n2 >= gate * colSums(matrix(V, R * R)[1L + (seq_len(R) - 1L) * (R + 1L), ]))
        ok <- ok & !gated
    }
    if (sum(ok) < 2 * (R + 2)) stop("too few usable features")
    Zo <- Z[ok, , drop = FALSE]
    Vo <- V[, , ok, drop = FALSE]
    if (shape) {
        u <- .unitShape(Zo, Vo)
        Zo <- u$Z
        Vo <- u$V
    }
    J <- nrow(Zo)
    ## typical error variance: median over features of the mean variance
    tau2 <- stats::median(colMeans(matrix(Vo, R * R)[1L + (seq_len(R) - 1L) * (R + 1L), , drop = FALSE]))
    K <- sort(unique(as.integer(K[K >= 1 & K * (R + 2) <= J])))
    if (!length(K)) stop("'K' is too large for the number of features")

    sub <- if (J > nfit) sort(sample.int(J, nfit)) else seq_len(J)
    fits <- lapply(K, \(k) {
        Zs <- Zo[sub, , drop = FALSE]
        Vs <- Vo[, , sub, drop = FALSE]
        .xdFit(Zs, Vs, .xdInit(Zs, Vs, k, flat, tau2, nstart), flat, tau2, maxit, tol, nthreads)
    })
    crit <- do.call(rbind, lapply(seq_along(fits), \(i) {
        f <- fits[[i]]
        k <- ncol(f$mu)
        npar <- k * (R + R * (R + 1) / 2) + k + flat - 1
        bic <- -2 * f$ll + npar * log(length(sub))
        ent <- -sum(f$resp * log(pmax(f$resp, 1e-300)))
        data.frame(K = K[i], Keff = k, logLik = f$ll, BIC = bic, ICL = bic + 2 * ent)
    }))
    ## the best criterion; among ties (a larger K that lost components) the
    ## fewest clusters
    cr <- crit[[criterion]]
    top <- which(cr <= min(cr) + 0.01)
    fit <- fits[[top[which.min(crit$Keff[top])]]]
    if (length(sub) < J) {
        fit <- .xdFit(Zo, Vo, fit, flat, tau2, maxit, tol, nthreads)
    }

    ## clusters in order of the peak time of their mean curve
    k <- ncol(fit$mu)
    tg <- .grid(b, ngrid)
    H <- sweep(.evalBasis(b, tg), 2, gr$m) %*% gr$Ghi %*% E
    meanCurve <- H %*% fit$mu
    o <- order(tg[max.col(t(meanCurve), ties.method = "first")])
    lab <- c(if (flat || shape) "0", seq_len(k))
    prob <- matrix(NA_real_, length(features), length(lab), dimnames = list(ids, lab))
    prob[ok, ] <- if (shape) {
        cbind(0, fit$resp[, o, drop = FALSE])
    } else {
        fit$resp[, c(if (flat) k + 1L, o), drop = FALSE]
    }
    prob[gated, ] <- rep(c(1, rep(0, k)), each = sum(gated))
    pm <- replace(prob, is.na(prob), -1)
    w <- max.col(pm, ties.method = "first")
    maxProb <- ifelse(ok | gated, pm[cbind(seq_along(w), w)], NA_real_)
    cl <- factor(lab[w], levels = lab)
    cl[!(maxProb >= minProb)] <- NA
    out <- S4Vectors::DataFrame(cluster = cl, maxProb = maxProb, row.names = ids)
    out$prob <- prob
    ## misfit: D^2 of each curve from its most probable cluster, with that
    ## cluster's covariance plus the curve's own (the flat component: V_j
    ## alone); chi-square on R under the model, as V_j is inflated to the F-test
    colmap <- if (shape) c(NA_integer_, o) else c(if (flat) k + 1L, o)
    d2 <- .xdMisfit(Zo, Vo, fit, colmap[w[ok]], nthreads)
    out$misfit <- NA_real_
    out$misfit[ok] <- d2
    out$pMisfit <- stats::pchisq(out$misfit, R, lower.tail = FALSE)

    z <- stats::qnorm((1 + level) / 2)
    Finv <- lapply(o, \(i) tryCatch(solve(fit$Fc[, , i]), error = \(e) NULL))
    se <- vapply(seq_len(k), \(i) {
        if (is.null(Finv[[i]])) {
            return(rep(NA_real_, length(tg)))
        }
        sqrt(pmax(rowSums((H %*% Finv[[i]]) * H), 0))
    }, numeric(length(tg)))
    Tk <- fit$Tc[, , o, drop = FALSE]
    mu <- fit$mu[, o, drop = FALSE]
    ## shape: the mean of unit directions is shorter than 1; report the
    ## direction, a unit-norm curve
    sc <- if (shape) 1 / sqrt(colSums(mu^2)) else rep(1, k)
    lab1 <- as.character(seq_len(k))
    nm <- function(m) `colnames<-`(m, lab1)
    S4Vectors::metadata(out) <- list(
        centers = `rownames<-`(t(mu) * sc, lab1),
        coef = `dimnames<-`(t(gr$Ghi %*% E %*% mu) * sc, list(lab1, colnames(.evalBasis(b, 0)))),
        cov = `dimnames<-`(Tk, list(NULL, NULL, lab1)),
        pi = `names<-`(if (shape) {
            g <- sum(gated) / sum(ok | gated)
            c(g, (1 - g) * fit$pi[o])
        } else {
            fit$pi[c(if (flat) k + 1L, o)]
        }, lab),
        grid = tg, meanCurve = nm(H %*% mu * rep(sc, each = length(tg))),
        lower = nm((H %*% mu - z * se) * rep(sc, each = length(tg))),
        upper = nm((H %*% mu + z * se) * rep(sc, each = length(tg))),
        spread = nm(vapply(seq_len(k), \(i) {
            sc[i] * sqrt(pmax(rowSums((H %*% Tk[, , i]) * H), 0))
        }, numeric(length(tg)))),
        criteria = crit, curves = curves, shape = shape, minProb = minProb,
        members = split(ids, cl), universe = ids[ok | gated]
    )
    out
}

## Squared Mahalanobis distance of each curve z_j (rows of Z) from the
## centre of its component a_j, with covariance T_a + V_j (components
## beyond ncol(fit$mu): the flat one, centre 0 and no spread).
.xdMisfit <- function(Z, V, fit, a, nthreads = 1L) {
    R <- ncol(Z)
    k <- ncol(fit$mu)
    d2 <- rep(NA_real_, nrow(Z))
    for (cc in unique(a[!is.na(a)])) {
        i <- which(a == cc)
        flatC <- cc > k
        D <- sweep(Z[i, , drop = FALSE], 2, if (flatC) rep(0, R) else fit$mu[, cc])
        A <- V[, , i, drop = FALSE] + if (flatC) 0 else as.vector(fit$Tc[, , cc])
        Ai <- .cholInverse(A, nthreads)
        d2[i] <- rowSums(D[, rep(seq_len(R), R), drop = FALSE] *
            D[, rep(seq_len(R), each = R), drop = FALSE] * t(matrix(Ai, R * R)))
    }
    d2
}

## Directions z / ||z|| with covariance V / ||z||^2: the noise of the
## curve relative to its size, radial component included (the projected
## delta-method form is singular on the sphere and, with a small radial
## ridge, over-splits the curved set of directions).
.unitShape <- function(Z, V) {
    n2 <- rowSums(Z^2)
    list(Z = Z / sqrt(n2), V = V / rep(n2, each = prod(dim(V)[1:2])))
}

## k-means start for the mixture: cluster covariances are the within-cluster
## covariances (overdispersed, which EM tightens faster than it widens
## narrow ones), floored at the typical error variance tau2; the flat
## component starts with a tenth of the weight.
.xdInit <- function(Z, V, k, flat, tau2, nstart) {
    R <- ncol(Z)
    ## start values only: MacQueen avoids Hartigan-Wong's Quick-TRANSfer
    ## warnings on large sets of nearly tied directions
    cl <- stats::kmeans(Z, k, nstart = nstart, iter.max = 200L, algorithm = "MacQueen")$cluster
    Tc <- vapply(seq_len(k), \(i) {
        S <- if (sum(cl == i) > R) stats::cov(Z[cl == i, , drop = FALSE]) else diag(tau2, R)
        e <- eigen(S, symmetric = TRUE)
        e$vectors %*% (pmax(e$values, tau2) * t(e$vectors))
    }, matrix(0, R, R))
    w <- tabulate(cl, k) / nrow(Z)
    list(
        mu = vapply(seq_len(k), \(i) colMeans(Z[cl == i, , drop = FALSE]), numeric(R)),
        Tc = array(Tc, c(R, R, k)), pi = if (flat) c(0.9 * w, 0.1) else w
    )
}

## EM for the mixture from start p (mu, Tc, pi), with the regularised M-step
## of Bovy et al. (2011, eq. 19): the MAP estimate under an inverse-Wishart
## prior on every T_k with mode tau2 I that counts as R + 2 observations
## (1 degree of freedom, scale (R + 2) tau2 I; the penalty of Yang et al.
## 2024 with lambda = R + 2). Components with fewer than R + 2 effective
## members are dropped. Returns the final parameters, the responsibilities
## and information of the last E-step, and its log-likelihood.
.xdFit <- function(Z, V, p, flat, tau2, maxit, tol, nthreads) {
    R <- ncol(Z)
    J <- nrow(Z)
    nu <- R + 2
    mu <- p$mu
    Tc <- p$Tc
    pi <- p$pi
    ll0 <- -Inf
    for (it in seq_len(maxit)) {
        k <- ncol(mu)
        s <- .xdStep(Z, V, mu, Tc, pi, flat, nthreads)
        ll <- sum(s$ll)
        done <- abs(ll - ll0) < tol * J
        ll0 <- ll
        if (done || it == maxit) break
        n <- colSums(s$resp)
        keep <- n[seq_len(k)] >= nu
        if (!any(keep)) break
        if (!all(keep)) ll0 <- -Inf
        mu <- s$S1[, keep, drop = FALSE] / rep(n[seq_len(k)][keep], each = R)
        Tc <- array(vapply(which(keep), \(i) {
            m <- mu[, match(i, which(keep))]
            S <- (s$Sbb[, , i] - n[i] * tcrossprod(m) + nu * tau2 * diag(R)) / (n[i] + nu)
            (S + t(S)) / 2
        }, matrix(0, R, R)), c(R, R, sum(keep)))
        pi <- n[c(which(keep), if (flat) k + 1L)]
        pi <- pi / sum(pi)
    }
    list(mu = mu, Tc = Tc, pi = pi, resp = s$resp, Fc = s$F, ll = ll)
}
