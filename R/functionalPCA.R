#' Functional PCA of fitted curves
#'
#' Principal components of the fitted time courses as elements of
#' \eqn{L^2(T)}, for instance to cluster the waveforms of changed genes,
#' with the estimation uncertainty of each curve propagated into the
#' components and scores.
#'
#' Each curve \eqn{f_i = \phi^\top c_i} is centred over time (its mean
#' level is ignored, as in [compareCurves()]). With \eqn{G} the Gram
#' matrix of the centred basis, \eqn{G_{jk} = |T|^{-1} \int_T
#' \tilde\phi_j \tilde\phi_k dt} (computed exactly by quadrature), the
#' covariance operator's eigenproblem becomes the matrix problem
#' \eqn{G^{1/2} \Sigma G^{1/2} u = \lambda u}, with eigenfunctions
#' \eqn{\psi = \tilde\phi^\top G^{-1/2} u}, orthonormal in \eqn{L^2(T)}.
#' This differs from PCA on basis coefficients or on sampled values
#' whenever the basis is not orthonormal (e.g. B-splines). That the
#' principal components of functions are those of their sampled values or
#' coefficients in a metric goes back to Besse and Ramsay (1986) and
#' Ramsay and Dalzell (1991).
#'
#' Fitted curves are estimates: \eqn{\hat c_i = c_i + e_i} with
#' \eqn{e_i \sim N(0, V_i)} from the replicate-level fit. The covariance
#' of the \eqn{\hat c_i} therefore overstates the variation of the true
#' curves by the mean \eqn{\bar V}. With `denoise = TRUE` the
#' eigenproblem uses \eqn{\Sigma = \widehat{\mathrm{Cov}}(\hat c) -
#' \bar V} (negative eigenvalues set to 0), and scores are conditional
#' expectations \eqn{E[\xi_i \mid \hat c_i] = \Lambda H^\top (\Sigma +
#' V_i)^{-1} (\hat c_i - \mu)} as in PACE (Yao, Müller and Wang 2005),
#' which shrinks poorly estimated curves towards the mean; `scoreSE` are
#' the conditional standard deviations. With `denoise = FALSE` scores are
#' projections \eqn{\langle f_i - \mu, \psi_k \rangle} and `scoreSE` their
#' standard errors given the eigenfunctions.
#'
#' The units of the PCA are the features, not individuals as in most
#' functional PCA, and the curves are on the scale of the linear predictor
#' (log2 expression), as in functional PCA of non-Gaussian data
#' (Crainiceanu et al. 2024, sec. 3.2). Scores are estimates: used as
#' covariates of a further regression they carry measurement error that
#' attenuates its coefficients (Crainiceanu, Staicu and Di 2009); use
#' `scoreSE` there.
#'
#' The scores weighted by the eigenvalues,
#' \eqn{\sum_k \xi_{ik}^2 / \lambda_k} (a Mahalanobis distance of a
#' curve from the mean of all features), measure poorly how unusual a curve
#' is: the eigenvalues can
#' be 0 after denoising (negative ones are set to 0), and the smallest
#' get the largest weight although they are the least well estimated.
#' For curves in an infinite-dimensional space the sum diverges, and
#' functional versions of the distance truncate it to a few components
#' (Galeano, Joseph and Lillo
#' 2015) or regularise it (Ghiglietti, Ieva and Paganoni 2017; Berrendero,
#' Bueno-Larraz and Cuevas 2020). To compare a curve with the others
#' given its own uncertainty, use [clusterCurves()], which models the
#' curves as draws from clusters observed with their covariances.
#'
#' @param res Output of [compareCurves()].
#' @param features Row names, or a logical or integer index, of rows of
#'     `res` to include;
#'     defaults to DiffR features.
#' @param curves Which curve per feature: `"difference"` (group B minus
#'     group A, the change itself), `"A"`, `"B"`, or `"mash"` (posterior
#'     mean change curves from `compareCurves(method = "mash")`, already
#'     shrunk, so no further denoising is applied; features without one,
#'     as with a group without counts, are left out).
#' @param nComp Number of components to return.
#' @param scale If `TRUE`, scale each centred curve to unit L2 norm so the
#'     components describe waveform shape regardless of amplitude.
#' @param denoise Remove estimation noise as described above.
#' @param ngrid Number of grid points at which eigenfunctions are returned.
#'
#' @return A list with `values` (eigenvalues), `varExplained` (fraction of
#'     total variance), `scores` and `scoreSE` (features x components),
#'     `grid`, `harmonics` (eigenfunctions on `grid`, one column per
#'     component) and `meanCurve`. Scores can be clustered directly, e.g.
#'     with [stats::kmeans()], which ignores the scores' uncertainty;
#'     [clusterCurves()] clusters the curves with it.
#'
#' @references Besse P, Ramsay JO (1986). Principal components analysis
#'     of sampled functions. Psychometrika 51:285-311.
#'     doi:10.1007/BF02293986
#'
#'     Ramsay JO, Dalzell CJ (1991). Some tools for functional data
#'     analysis. J R Stat Soc B 53:539-572.
#'     doi:10.1111/j.2517-6161.1991.tb01844.x
#'
#'     Yao F, Müller HG, Wang JL (2005). Functional data analysis
#'     for sparse longitudinal data. J Am Stat Assoc 100:577-590.
#'
#'     Crainiceanu CM, Goldsmith J, Leroux A, Cui E (2024). Functional
#'     Data Analysis with R. CRC Press. doi:10.1201/9781003278726
#'
#'     Crainiceanu CM, Staicu AM, Di CZ (2009). Generalized multilevel
#'     functional regression. J Am Stat Assoc 104:1550-1561.
#'     doi:10.1198/jasa.2009.tm08564
#'
#'     Galeano P, Joseph E, Lillo RE (2015). The Mahalanobis distance for
#'     functional data with applications to classification. Technometrics
#'     57:281-291.
#'
#'     Ghiglietti A, Ieva F, Paganoni AM (2017). Statistical inference for
#'     stochastic processes: two-sample hypothesis tests. J Stat Plan
#'     Inference 180:49-68. doi:10.1016/j.jspi.2016.08.004
#'
#'     Berrendero JR, Bueno-Larraz B, Cuevas A (2020). On Mahalanobis
#'     distance in functional settings. J Mach Learn Res 21(9):1-33.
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
    curves = c("difference", "A", "B", "mash"),
    nComp = 3L,
    scale = FALSE,
    denoise = TRUE,
    ngrid = 96L
) {
    .wholeResult(res)
    curves <- match.arg(curves)
    md <- S4Vectors::metadata(res)
    b <- md$basis
    features <- .featureRows(features, res)
    if (curves == "mash" && !is.null(md$mash)) {
        ## a feature without a posterior change curve (no counts in a group)
        ## takes no part
        features <- features[!is.na(md$mash$posteriorDiff[features, 1])]
    }
    n <- length(features)
    if (n < 2L) {
        stop("need at least two features")
    }
    cv <- .fpcaCurves(md, features, curves)
    C <- cv$C
    V <- cv$V
    K <- cv$K

    gr <- .centredGram(b)
    G <- gr$G
    m <- gr$m
    if (scale) {
        # ponytail: V is rescaled by the estimated norm, ignoring the norm's
        # own uncertainty; fine unless curves are close to flat.
        nrm <- sqrt(rowSums((C %*% G) * C))
        nrm <- ifelse(nrm > 0, nrm, 1)
        C <- C / nrm
        V <- V / nrm^2
    }
    mu <- colMeans(C)
    Cc <- sweep(C, 2, mu)
    S <- crossprod(Cc) / (n - 1)
    if (denoise) {
        S <- S - matrix(colMeans(matrix(V, n), na.rm = TRUE), K)
    }

    Gh <- gr$Gh
    Ghi <- gr$Ghi
    ev <- eigen(Gh %*% S %*% Gh, symmetric = TRUE)
    values <- pmax(ev$values, 0)
    k <- seq_len(min(nComp, K))
    H <- Ghi %*% ev$vectors[, k, drop = FALSE]
    sc <- .fpcaScores(Cc, V, H, gr, ev, values, k, denoise)
    scores <- sc$scores
    scoreSE <- sc$scoreSE
    dn <- list(rownames(res)[features], paste0("PC", k))
    scores <- matrix(scores, n, length(k), dimnames = dn)
    scoreSE <- matrix(scoreSE, n, length(k), dimnames = dn)
    tg <- .grid(b, ngrid)
    Pg <- sweep(.evalBasis(b, tg), 2, m)
    list(
        values = values[k],
        varExplained = values[k] / sum(values),
        scores = scores,
        scoreSE = scoreSE,
        grid = tg,
        harmonics = `colnames<-`(Pg %*% H, paste0("PC", k)),
        meanCurve = drop(Pg %*% mu)
    )
}

## The curves of functionalPCA(): the coefficients C of the chosen curve
## of every feature, their covariance V and the number K of coefficients.
.fpcaCurves <- function(md, features, curves) {
    b <- md$basis
    K <- ncol(.evalBasis(b, .grid(b, 2L)))
    iA <- 2 + seq_len(K)
    iB <- iA + K
    cf <- md$coef[features, , drop = FALSE]
    V <- md$vcov[features, , , drop = FALSE]
    if (curves == "mash") {
        if (is.null(md$mash)) {
            stop("curves = \"mash\" needs method = \"mash\"", call. = FALSE)
        }
        ## posterior means are already shrunk: no further denoising
        cf[, iB] <- md$mash$posteriorDiff[features, ]
        cf[, iA] <- 0
        V[] <- 0
        curves <- "difference"
    }
    C <- switch(
        curves,
        difference = cf[, iB, drop = FALSE] - cf[, iA, drop = FALSE],
        A = cf[, iA, drop = FALSE],
        B = cf[, iB, drop = FALSE]
    )
    V <- switch(
        curves,
        difference = V[, iB, iB, drop = FALSE] +
            V[, iA, iA, drop = FALSE] -
            V[, iA, iB, drop = FALSE] -
            V[, iB, iA, drop = FALSE],
        A = V[, iA, iA, drop = FALSE],
        B = V[, iB, iB, drop = FALSE]
    )
    list(C = C, V = V, K = K)
}

## The scores of the components H and their standard errors, with
## denoising (the conditional expectation given the noise of each curve)
## or without (the projection).
.fpcaScores <- function(Cc, V, H, gr, ev, values, k, denoise) {
    n <- nrow(Cc)
    K <- ncol(Cc)
    G <- gr$G
    Ghi <- gr$Ghi
    if (denoise) {
        Sd <- Ghi %*% ev$vectors %*% (values * t(ev$vectors)) %*% Ghi
        lam <- rep(values[k], each = n)
        ## batched M_i = (Sd + V_i)^-1, then y_i = M_i (c_i - mu) for all i
        M <- aperm(
            .cholInverse(aperm(V, c(2, 3, 1)) + as.vector(Sd)),
            c(3, 1, 2)
        )
        y <- matrix(
            vapply(
                seq_len(K),
                \(r) {
                    rowSums(M[, r, ] * Cc)
                },
                numeric(n)
            ),
            n
        )
        scores <- (y %*% H) * lam
        ## h_k' M_i h_k = <vec(M_i), vec(h_k h_k')> for all i and k at once
        scoreSE <- sqrt(pmax(lam - lam^2 * (matrix(M, n) %*% .outerCols(H)), 0))
    } else {
        GH <- G %*% H
        scores <- Cc %*% GH
        scoreSE <- sqrt(pmax(matrix(V, n) %*% .outerCols(GH), 0))
    }
    list(scores = scores, scoreSE = scoreSE)
}

## vec(h h') for each column h of H, as the columns of a K^2 x k matrix
.outerCols <- function(H) {
    H[rep(seq_len(nrow(H)), nrow(H)), , drop = FALSE] *
        H[rep(seq_len(nrow(H)), each = nrow(H)), , drop = FALSE]
}
