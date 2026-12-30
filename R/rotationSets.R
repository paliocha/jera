#' Rotation gene-set test of curve differences
#'
#' Competitive test of whether the features of a set differ between the
#' groups' curves (or are rhythmic) more than the other features do, with
#' significance from rotations of the residual space (Dørum et al. 2009,
#' 2014; Langsrud 2005), which keep the correlation between features.
#'
#' The model is that of the fit, on the log2 CPM scale of
#' `metadata(res)$logNorm`: samples are first decorrelated by
#' \eqn{V^{-1/2}}, with one variance factor per group for the noise
#' (`limma::arrayWeights(var.group = )`) and, for a fit with `individual`,
#' the random curves of the individuals (`Sigma0` of the fit, at the
#' median ratio of `tau2` to `s2` over features, times the variance
#' factor of the group of each individual,
#' `metadata(res)$random$groupFactors`). With individuals the noise
#' factors are estimated around the individuals' own curves, as in
#' [compareCurves()], so that the two kinds of factors do not hold the
#' same variance twice: in simulations with the individuals of one group
#' at 4 times the variance of those of the other and equal noise, the two
#' parts of \eqn{V} had ratios of 1.0 (noise) and 3.5 to 4.2
#' (individuals) between the groups in fits of edgeR and limma, and with
#' 4 times the noise in one group 3.7 and 0.9 to 1.0. Sets of features
#' without a difference had p < 0.05 in 0.03 to 0.06 of the cases in both
#' settings. A QR decomposition then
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
#' On null splits (replicates split at random within one condition, 3
#' seeds, 200 co-expression clusters as sets) of Melica, Leung, Greenham,
#' wheat cold, *A. halleri* (spring) and Douglas-fir (whole trees split,
#' fitted with `individual`) 2.5-6.5% of the sets had p < 0.05 and none
#' FDR < 0.1 (Melica, Leung, *A. halleri*; the others were checked
#' without the skewness correction, 3-7% and at most one set). Testing sets
#' against random sets of features instead
#' (feature permutation) called 46-61 of 200 Melica co-expression sets
#' at FDR < 0.1. With 30 of 300 sets enriched for DiffR features in
#' fauxseq data (30 or 50% of their features), in the three settings
#' where any method found them, this test found 87-100% where the mean
#' rank of moderated F statistics found 30-97%, a Fisher test of the
#' mash DiffR calls 73-100% and a rank test of `l2Shrunk` 23-97%
#' (features there are independent, which favours the last two).
#'
#' Alternatives that did no better: an F moderated on the
#' rotation-invariant sum of squares (Ignatiadis and Roquain 2026) had
#' the same power and calibration; empirical Bayes posterior odds as
#' feature statistics (a two-group model with a prior from the rhythm of
#' the mean curve) and CAMERA's variance inflation instead of rotations
#' (Wu and Smyth 2012) lost power and called more random sets. Self-
#' contained tests such as dearseq (Gauthier et al. 2020) ask whether a
#' set holds any changing features, so they call most sets in a
#' transcriptome with many changes (24% of random fauxseq sets).
#'
#' @param res Result of [compareCurves()].
#' @param sets Named list of feature sets (row names or indices of `res`).
#' @param test `"diff"` (the curves of the contrast pair differ) or
#'     `"rhythm"` (time variation in either).
#' @param nrot Number of rotations.
#' @param minSize,maxSize Sets with fewer or more analysed features are
#'     left out.
#'
#' @return A `data.frame` with one row per set, ordered by `p`: `set`,
#'     `size` (analysed features), `prevalence` (the estimated share of
#'     the set's features that change, Storey's \eqn{1 - \pi_0} at
#'     \eqn{\lambda = 0.5} on their F p-values; compare with
#'     `metadata(res)$prevalence`), `score` (the mean of the top half of
#'     the set's normal scores; about 0.8 for a large set like the rest), `z`
#'     (the score standardised by the mean and standard deviation of
#'     its rotation distribution), `p` (one-sided, from `z` with a
#'     Cornish-Fisher correction for the skewness of the rotation
#'     distribution), `fdr`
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
#'     Wu D, Smyth GK (2012). Camera: a competitive gene set test
#'     accounting for inter-gene correlation. Nucleic Acids Res 40:e133.
#'     doi:10.1093/nar/gks461
#'
#'     Gauthier M, Agniel D, Thiébaut R, Hejblum BP (2020). dearseq: a
#'     variance component score test for RNA-seq differential analysis
#'     that effectively controls the false discovery rate. NAR Genom
#'     Bioinform 2:lqaa093. doi:10.1093/nargab/lqaa093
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
rotationSets <- function(
    res,
    sets,
    test = c("diff", "rhythm"),
    nrot = 999L,
    minSize = 5L,
    maxSize = 500L
) {
    .wholeResult(res)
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
    C <- if (test == "diff") {
        C[, iB, drop = FALSE] - C[, iA, drop = FALSE]
    } else {
        C[, c(iA, iB)]
    }
    Wh <- .rsWhiten(md, y, X)
    y <- y %*% Wh
    X <- Wh %*% X
    rb <- .rsBases(X, C)
    Q <- rb$Q
    pN <- rb$pN
    k <- rb$k
    dfE <- rb$dfE
    if (dfE < 1L) {
        stop("no residual degrees of freedom")
    }
    G <- y %*% Q[, -seq_len(pN), drop = FALSE]
    ## sets as row indices among the analysed features
    idx <- lapply(sets, \(s) {
        i <- if (is.character(s)) match(s, rownames(res)) else s
        match(intersect(i, which(ok)), which(ok))
    })
    size <- lengths(idx)
    keep <- size >= minSize & size <= maxSize
    if (!any(keep)) {
        stop("no set with between minSize and maxSize analysed features")
    }
    idx <- idx[keep]
    st <- .rsStatistic(G, k, idx, nrot)
    obs <- st$obs
    null <- st$null
    ## share of changing features per set (Storey pi0 at lambda = 0.5 on
    ## the features' F p-values), an effect size next to p
    pg <- stats::pf(
        rowMeans(G[, seq_len(k), drop = FALSE]^2) /
            rowMeans(G[, -seq_len(k), drop = FALSE]^2),
        k,
        dfE,
        lower.tail = FALSE
    )
    out <- data.frame(
        set = names(idx),
        size = size[keep],
        prevalence = 1 - pmin(1, vapply(idx, \(i) mean(pg[i] > 0.5), 1) / 0.5),
        score = obs,
        z = st$z,
        p = st$p,
        fdr = stats::p.adjust(st$p, "BH"),
        pRotation = (rowSums(null >= obs) + 1) / (nrot + 1),
        row.names = NULL
    )
    out[order(out$p), , drop = FALSE]
}

## The steps of rotationSets(), in the order they run.

## The matrix that decorrelates the samples of a fit (metadata md): the
## inverse square root of their covariance from the group variance factors
## and the random curves of the individuals.
.rsWhiten <- function(md, y, X) {
    g <- md$group
    rd <- md$random
    own <- NULL
    Vi <- 0
    ## a fit with individuals sampled repeatedly (`effect` is then set,
    ## also where no individual had a curve of its own)
    if (!is.null(rd$effect) || !is.null(rd$Sigma0)) {
        gr <- .centredGram(md$basis)
        D <- if (identical(rd$effect, "level")) {
            matrix(1, length(md$time), 1L)
        } else {
            cbind(1, .evalBasis(md$basis, md$time) %*% gr$Ghi)
        }
        own <- .ownCurves(X, md$individual, D, rd$effect, md$gcols)
    }
    if (!is.null(rd$Sigma0)) {
        Z <- stats::model.matrix(~ 0 + md$individual)
        ## the individuals: sum over them of rho_g D_i Sigma0 D_i' (zero
        ## between individuals), rho_g the variance factor of the group
        Vi <- stats::median(rd$tau2 / rd$s2, na.rm = TRUE) *
            (D %*% rd$Sigma0 %*% t(D)) *
            (Z %*% (.switchFactors(rd) * t(Z)))
    }
    ## the noise: one variance factor per group, around the curves of the
    ## fit (the individuals' own where it has them)
    aw <- if (nlevels(droplevels(g)) > 1L) {
        .groupWeights(y, X, g, own)
    } else {
        rep(1, ncol(y))
    }
    V <- diag(ncol(y)) / sqrt(tcrossprod(aw)) + Vi
    e <- eigen(V, symmetric = TRUE)
    Wh <- e$vectors %*% (t(e$vectors) / sqrt(e$values))
    Wh
}

## Orthonormal bases of the nuisance, tested and error spaces (Q, whose
## first pN columns span the nuisance and the next k the tested space), with
## the error degrees of freedom dfE.
.rsBases <- function(X, C) {
    ## Langsrud: orthonormal bases of the nuisance, tested and error spaces
    N <- X %*% .nullSpace(t(C))
    B <- qr.resid(qr(N), X %*% C %*% solve(crossprod(C)))
    Q <- qr.Q(qr(cbind(N, B)), complete = TRUE)
    k <- ncol(C)
    pN <- qr(N)$rank
    dfE <- nrow(Q) - pN - k
    list(Q = Q, pN = pN, k = k, dfE = dfE)
}

## The statistic of every set (obs), its values under nrot rotations
## (null), and the z-score and p-value from them.
.rsStatistic <- function(G, k, idx, nrot) {
    ## set statistic: the mean of the top half of the set's normal scores
    ## (mean50 of Wu et al. 2010), in one pass over all memberships
    gi <- unlist(idx, use.names = FALSE)
    si <- rep(seq_along(idx), lengths(idx))
    n <- lengths(idx)
    h <- ceiling(n / 2)
    start <- cumsum(c(1L, n[-length(n)]))
    tot <- rowSums(G^2)
    m <- ncol(G)
    stat <- function(Fs) {
        ## the feature's own residual variance: under rotation F is then a
        ## pivot whatever the feature's total variance, while a moderated
        ## variance keeps features with a large real change ranked high
        v <- stats::qnorm((rank(Fs) - 0.5) / length(Fs))[gi]
        o <- order(si, -v)
        top <- seq_along(o) - start[si] + 1L <= h[si]
        drop(rowsum(v[o][top], si[top], reorder = FALSE)) / h
    }
    obs <- stat(.rotatedF(G, tot, k))
    null <- vapply(
        seq_len(nrot),
        \(b) {
            R <- qr.Q(qr(matrix(stats::rnorm(m * m), m)))
            stat(.rotatedF(G, tot, k, R))
        },
        numeric(length(obs))
    )
    null <- matrix(null, length(obs))
    ## each set standardised by its own rotation distribution, so that
    ## p-values are not bounded below by 1 / (nrot + 1); the top-half mean
    ## is right-skewed, so the normal tail gets a first-order
    ## Cornish-Fisher correction for the skewness of the rotations
    mu <- rowMeans(null)
    sdv <- apply(null, 1, stats::sd)
    z <- (obs - mu) / sdv
    g1 <- rowMeans(((null - mu) / sdv)^3)
    p <- stats::pnorm(z - g1 / 6 * (z^2 - 1), lower.tail = FALSE)
    list(obs = obs, null = null, z = z, p = p)
}

## Orthonormal basis of the null space of A (columns).
.nullSpace <- function(A) {
    s <- svd(A, nv = ncol(A))
    r <- sum(s$d > max(dim(A)) * max(s$d) * .Machine$double.eps)
    s$v[, setdiff(seq_len(ncol(A)), seq_len(r)), drop = FALSE]
}

## F ratios of the features (rows of G) after the rotation R, or as
## observed without one: mean square of the k tested columns of G %*% R
## over that of the other columns. A rotation leaves a feature's sum of
## squares tot unchanged, so only the tested columns are rotated and the
## residual is the difference. The difference loses the residual of a
## nearly exact fit; such features get it from their residual columns.
.rotatedF <- function(G, tot, k, R = NULL) {
    j <- seq_len(k)
    Gk <- if (is.null(R)) G[, j, drop = FALSE] else G %*% R[, j, drop = FALSE]
    num <- rowSums(Gk^2)
    den <- tot - num
    i <- which(den < 1e-8 * tot)
    if (length(i)) {
        Gi <- G[i, , drop = FALSE]
        if (!is.null(R)) {
            Gi <- Gi %*% R
        }
        den[i] <- rowSums(Gi[, -j, drop = FALSE]^2)
    }
    (num / k) / (den / (ncol(G) - k))
}
