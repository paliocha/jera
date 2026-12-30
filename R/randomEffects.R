## Random individual curves for repeated individuals (trees, plants) in
## compareCurves(individual =). The working model of the fitted negative
## binomial GLM (Breslow and Clayton 1993) is linear,
## z_s = x_s' beta + b_s' u_i(s) + e_s, with b_s = (1, B(t_s)) in
## L2-orthonormal coordinates, w_s Var(e_s) = s2_j and a random curve
## u_i ~ N(0, tau2_j rho_g Sigma0) per individual of group g. Sigma0 is a
## shape and rho_g a factor per group (#202) shared by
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

## Row-wise quadratic forms x_j' A_j x_j (X: n x r; A: r x r x n)
.rowQuad <- function(X, A) rowSums(.rowKron(X) * t(matrix(A, ncol(X)^2)))

## Batched product A_j B_j of two features x p x p arrays.
.bmm <- function(A, B) {
    J <- dim(A)[1]
    p <- dim(A)[2]
    out <- 0
    for (b in seq_len(p)) {
        out <- out +
            matrix(A[,, b], J)[, rep(seq_len(p), p)] *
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
    W <- .rowQuad(b, Vi)
    stats::pf(W / r, r, df, lower.tail = FALSE)
}

## Each individual's own curve, by weighted least squares on the working
## response without the nuisance covariates (columns nuis of X, the batch
## columns), whose fitted effect is taken from the fit: its
## coefficients (features x individuals x m), their covariance up to the
## scale s2 (features x individuals x m x m), the weighted residual sum of
## squares and the number of observations. D: samples x m, the design of an
## individual's curve (the intercept and the basis). `ok` marks the curves
## that are estimable (m observations, a full-rank D_i, sampled over the
## whole course: `covered`, one per individual); the others are 0.
## ponytail: all individuals' curves and covariances are held at once
## (features x individuals x m^2 doubles: 70 MB at 30k features, 6
## individuals and K = 3); loop over blocks of features if memory binds.
.individualCurves <- function(
    fit,
    X,
    id,
    D,
    nuis = integer(0),
    nthreads = 1L,
    covered = TRUE
) {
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
    ## every individual, also one sampled over part of the course: its
    ## information A_i = D_i' W_i D_i, score g_i = D_i' W_i z_i and, at the
    ## rank r_i of D_i, the fit g_i' A_i^+ g_i and residual sum of squares of
    ## its own curve (0 where the individual has no usable counts)
    A <- array(0, c(J, I, m, m))
    sc <- array(0, c(J, I, m))
    own <- rss <- r <- matrix(0, J, I)
    covered <- rep_len(covered, I)
    for (i in seq_len(I)) {
        s <- which(id == levels(id)[i])
        Di <- D[s, , drop = FALSE]
        Wi <- w[, s, drop = FALSE]
        Ai <- Wi %*% .rowKron(Di)
        V <- aperm(.cholInverse(array(t(Ai), c(m, m, J)), nthreads), c(3, 1, 2))
        g <- (Wi * z[, s, drop = FALSE]) %*% Di
        ## rank and projection from the samples a feature observes (weight > 0):
        ## missing samples carry no information, and with a local basis
        ## (B-spline) an individual that stops early has a rank-deficient design
        ## there. One QR per pattern of observed samples (usually one).
        obs <- Wi > 0
        key <- do.call(paste0, as.data.frame(obs * 1L))
        fi <- hmax <- rep(NA_real_, J)
        ri <- integer(J)
        for (k in unique(key)) {
            rows <- which(key == k)
            o <- obs[rows[1], ]
            if (!any(o)) {
                next
            }
            q <- qr(Di[o, , drop = FALSE])
            rk <- q$rank
            Fi <- qr.Q(q)[, seq_len(rk), drop = FALSE]
            Wk <- Wi[rows, o, drop = FALSE]
            h <- (Wk * z[rows, s[o], drop = FALSE]) %*% Fi
            Hi <- .cholInverse(
                array(t(Wk %*% .rowKron(Fi)), c(rk, rk, length(rows))),
                nthreads
            )
            fi[rows] <- rowSums(.rowKron(h) * t(matrix(Hi, rk * rk)))
            hmax[rows] <- matrix(Hi, rk * rk)[1, ]
            ri[rows] <- rk
        }
        use <- ri > 0 &
            rowSums(obs) >= ri &
            is.finite(fi) &
            hmax < 1e6 * stats::median(hmax, na.rm = TRUE)
        use[is.na(use)] <- FALSE
        A[use, i, , ] <- Ai[use, ]
        sc[use, i, ] <- g[use, ]
        own[use, i] <- fi[use]
        rss[use, i] <- rowSums(Wi * z[, s, drop = FALSE]^2)[use] - fi[use]
        r[use, i] <- ri[use]
        ci <- matrix(
            vapply(
                seq_len(m),
                \(a) rowSums(matrix(V[, a, ], J) * g),
                numeric(J)
            ),
            J,
            m
        )
        n[, i] <- rowSums(obs)
        ## an individual (almost) without counts of a feature has weights near
        ## 0 and a curve of no information: not estimable, as with too few times
        ## an individual not sampled over the whole course has no curve there
        ok[, i] <- covered[i] &
            n[, i] >= m &
            ri == m &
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
    list(
        coef = coef,
        cov = cov,
        ssw = ssw,
        n = n,
        ok = ok,
        A = A,
        score = sc,
        own = own,
        rss = rss,
        rank = r
    )
}

## limma::squeezeVar (robust, trended on the mean), or no moderation (prior
## df 0) when fewer than three features have a variance to borrow from.
.squeeze <- function(x, df, covariate) {
    if (sum(is.finite(x) & is.finite(df)) < 3L) {
        return(list(var.post = x, var.prior = x, df.prior = rep(0, length(x))))
    }
    limma::squeezeVar(x, df, covariate = covariate, robust = TRUE)
}

## Replaces the covariance, degrees of freedom and tests of a fit by those
## of the random individual curves model. id: individual per sample; g:
## group per sample (individuals are nested in groups); D: the design of
## an individual's curve, (1, B(t) G^(-1/2)) in L2-orthonormal coordinates
## (see .individualCurves), so that Sigma0 has trace 1 + K and tau2 is
## a variance per L2 direction. fit$work holds the working residuals and
## weights of the final fit (log2 scale). nuis: the columns of X removed
## from the response before the individuals' curves are fitted, the batch
## columns. There are no RUV scores here: compareCurves() does not use
## `ruv` with repeated individuals, because the scores followed the
## individuals (when they were removed like batch columns, tau2 was
## underestimated: with five factors in a null simulation 24% of the
## p-values were below 0.05).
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
##     The individuals of group g have the variance tau2_j rho_g, with a
##     factor rho_g per group that the features share (.rcFactors(); #202):
##     one tau2 for all groups made the tests liberal when the group with
##     fewer individuals varied more.
##  4. V = s2~ A^-1 + tau2~ A^-1 N A^-1, N = sum_i rho_g(i) T_i Sigma0 T_i',
##     T_i = X_i' W_i D_i, with A = X' W X of the fixed fit.
##  5. F-tests with the Satterthwaite (1946) denominator degrees of freedom
##     of each contrast, from the shares of the two strata in its variance.
## A random level per individual (compareCurves(individualEffect =
## "level")) is the case D = (1), with the group curves among nuis: each
## individual's level is then its mean around the fitted curves, which an
## individual sampled at a few times estimates as well as one sampled at
## all, and Sigma0 = 1. curveCols: the curve columns whose Satterthwaite
## df is stored as fit$df.
## ponytail: a shared shape and one scalar per feature, from at least
## 3 individuals; a second harmonic's own variance is not estimable from
## 4 df. Per-feature shapes, or a variance per harmonic, would need more
## individuals.
.randomCurves <- function(
    fit,
    X,
    D,
    id,
    g,
    nuis = integer(0),
    nthreads = 1L,
    covered = TRUE,
    curveCols = 2 + seq_len(2L * (ncol(D) - 1L))
) {
    m <- ncol(D)
    ic <- .individualCurves(fit, X, id, D, nuis, nthreads, covered)
    ok <- ic$ok
    gi <- as.integer(g)[match(levels(id), as.character(id))]
    if (!any(ok)) {
        fit$random <- list(
            why = "no individual has enough distinct times for its own curve"
        )
        return(fit)
    }
    avg <- rowMeans(fit$logNorm, na.rm = TRUE)
    nz <- .rcNoise(ic, nuis, avg)
    s2 <- nz$s2
    ## the shape Sigma0: moments of the curves of the individuals sampled over
    ## the whole course, per group
    sh <- .shapeSigma0(ic$coef, ic$cov, ok, gi, nlevels(g), s2)
    if (is.null(sh)) {
        stop(
            "fewer than three individuals with enough distinct times for random individual curves",
            call. = FALSE
        )
    }
    S0 <- sh$S0
    sc <- .rcScale(ic, gi, g, S0, s2, avg, nthreads)
    tau2 <- sc$tau2
    ## the variance of an individual of group g is tau2 times the factor
    ## of its group
    rhoI <- sc$rho[gi]
    vc <- .rcVcov(fit, X, D, id, sh$L, s2, tau2, nthreads, rhoI)
    V <- vc$V
    if (m == 1L) {
        lv <- .rcLevel(fit, X, id, V, s2, tau2, nthreads, rhoI)
        fit <- lv$fit
        V <- lv$V
    }
    nuS <- nz$dfW + nz$d0
    nuT <- sc$dfM + sc$d0
    fit <- .rcTests(fit, V, vc$Vs, vc$Vt, nuS, nuT, curveCols, nthreads)
    ## cov: the covariance of each curve up to the factor s2
    fit$random <- list(
        Sigma0 = S0,
        tau2 = tau2,
        s2 = s2,
        nuTau = nuT,
        nuS = nuS,
        groupFactors = stats::setNames(sc$rho, levels(g)),
        d0 = c(s2 = stats::median(nz$d0), tau2 = stats::median(sc$d0)),
        coef = ic$coef,
        cov = ic$cov,
        ok = ok,
        group = gi,
        ## beyond 10 (a 1000-fold spread on log2) the variance comes from
        ## near-zero counts in some individual, not from curves: NA
        ## (a random level: the SD of the level); at the factor 1, the
        ## geometric mean of the groups' factors over the individuals
        sdIndividual = local({
            sd <- sqrt(tau2 * if (m > 1L) sum(diag(S0)[-1]) else S0[1, 1])
            replace(sd, sd > 10, NA)
        })
    )
    fit
}

## The steps of .randomCurves(), in the order they run; the shape Sigma0
## (.shapeSigma0(), below) comes after the first.

## The noise variance s2 per feature, moderated, with its degrees of
## freedom dfW and their prior d0. ic: the curves of .individualCurves().
.rcNoise <- function(ic, nuis, avg) {
    ## within stratum: noise, from every individual's own curve at its rank
    dfW <- rowSums(ic$n * (ic$rank > 0)) - rowSums(ic$rank) - length(nuis)
    dfW[dfW < 1] <- NA
    sq <- .squeeze(rowSums(ic$rss) / dfW, dfW, avg)
    s2 <- sq$var.post
    ## a fit that has diverged (a fitted mean near 0 for a positive count)
    ## has no usable noise variance: not estimable
    s2[!(s2 < 1e6 * stats::median(s2, na.rm = TRUE))] <- NA
    list(s2 = s2, dfW = dfW, d0 = sq$df.prior)
}

## The moments of the scale by group, features x groups: SS, its
## coefficient cS of tau2 and qS of tau2^2 in Var(SS) / 2, and the degrees
## of freedom d. gi: the group, of G, of each individual.
.rcMoments <- function(ic, gi, G, S0, nthreads) {
    J <- nrow(ic$ok)
    m <- ncol(S0)
    ## the scale tau2_j by the analysis of variance of Henderson's method 3
    ## (Searle, Casella and McCulloch 1992, 5.5) over all individuals, also
    ## those sampled over part of the course (as PACE pools the time pairs
    ## each curve was observed at; Yao, Mueller and Wang 2005): in group g,
    ## SS_g = sum_i g_i' A_i^+ g_i - (sum_i g_i)' (sum_i A_i)^-1 (sum_i g_i),
    ## own curves against the group curve, has mean
    ## s2 d_g + tau2 rho_g tr(Sigma0 C_g) (rho_g the factor of the group,
    ## .rcFactors(); cS is the trace),
    ## d_g = sum_i r_i - m, C_g = sum_i A_i - sum_i A_i Abar^-1 A_i. An
    ## individual enters in its information metric A_i: only in the
    ## directions its samples estimate.
    Sx <- function(X) array(matrix(X, J * m, m) %*% S0, c(J, m, m))
    tr2 <- function(X, Y) {
        rowSums(matrix(X, J) * matrix(aperm(Y, c(1, 3, 2)), J))
    }
    dg <- (seq_len(m) - 1) * (m + 1) + 1
    SS <- cS <- qS <- d <- matrix(0, J, G)
    for (k in seq_len(G)) {
        ik <- which(gi == k)
        if (!length(ik)) {
            next
        }
        Ab <- Reduce(`+`, lapply(ik, \(i) matrix(ic$A[, i, , ], J)))
        Abi <- array(
            t(matrix(.cholInverse(array(t(Ab), c(m, m, J)), nthreads), m * m)),
            c(J, m, m)
        )
        sg <- Reduce(`+`, lapply(ik, \(i) matrix(ic$score[, i, ], J)))
        Ak <- lapply(ik, \(i) array(ic$A[, i, , ], c(J, m, m)))
        H <- lapply(Ak, \(a) .bmm(a, Abi))
        ## Q_il = delta_il A_i - A_i Abar^-1 A_l, times Sigma0
        QS <- lapply(seq_along(ik), \(a) {
            lapply(seq_along(ik), \(b) {
                Sx((a == b) * Ak[[a]] - .bmm(H[[a]], Ak[[b]]))
            })
        })
        SS[, k] <- rowSums(ic$own[, ik, drop = FALSE]) -
            rowSums(.rowKron(matrix(sg, J)) * matrix(Abi, J))
        cS[, k] <- Reduce(
            `+`,
            lapply(seq_along(ik), \(a) {
                rowSums(matrix(QS[[a]][[a]], J)[, dg, drop = FALSE])
            })
        )
        qS[, k] <- Reduce(
            `+`,
            lapply(seq_along(ik), \(a) {
                Reduce(
                    `+`,
                    lapply(
                        seq_along(ik),
                        \(b) tr2(QS[[a]][[b]], QS[[b]][[a]])
                    )
                )
            })
        )
        d[, k] <- pmax(rowSums(ic$rank[, ik, drop = FALSE]) - m, 0)
    }
    list(SS = SS, cS = cS, qS = qS, d = d)
}

## The variance factor of each group, shared by the features (#202): the
## scale of group g is the ratio of sums
## t_g = sum_j (SS_gj - s2_j d_gj) / sum_j cS_gj over the features in which
## every group with a moment has one (linear in the sums of squares, so
## that the skewed sum of squares of a group of two or three individuals
## is not pulled down as by a trimmed mean), and the factors are the t_g
## over their geometric mean weighted by the individuals of each group,
## nInd. A scale below 1% of the largest (at or below 0: no variance
## between the individuals of a group beyond the noise) is set to 1% of
## the largest, so no two factors differ by more than 100; none above 0:
## no factors. A group without a moment (fewer than two individuals with
## information) has the factor 1 and is left out of the mean; so has a
## group with a moment in half of the features or fewer (missing values:
## the factors of all groups would rest on these few features alone), and
## when the groups that take part have their moments together in half of
## the features or fewer, there are no factors.
## The factors are taken as known in the degrees of freedom of tau2, so
## a group takes part only when its sums of squares have minDf or more
## degrees of freedom over the features (with 3 individuals and K = 1, 9
## features), and there are factors only when every group that takes
## part has as many over the features the factors rest on. In fits of 1 and 3 features (3 + 6 individuals, equal
## variances) factors from these features alone raised the share of null
## p-values below 0.05 from 0.107 to 0.127 and from 0.074 to 0.084; with
## 10 features (60 degrees of freedom) from 0.057 to 0.058 (the runs of
## #202; those of #227 in ?compareCurves have 0.107 and 0.076 without
## factors).
## gm: .rcMoments(); has: where a group has a moment.
.rcFactors <- function(gm, has, s2, nInd, minDf = 50) {
    rho <- rep(1, ncol(has))
    fin <- is.finite(s2)
    use <- colSums(has[fin, , drop = FALSE]) > sum(fin) / 2 &
        colSums((gm$d * has)[fin, , drop = FALSE], na.rm = TRUE) >= minDf
    if (sum(use) < 2L) {
        return(rho)
    }
    ok <- fin & rowSums(!has[, use, drop = FALSE]) == 0
    if (
        sum(ok) <= sum(fin) / 2 ||
            any(colSums(gm$d[ok, use, drop = FALSE]) < minDf)
    ) {
        return(rho)
    }
    t <- colSums((gm$SS - s2 * gm$d)[ok, use, drop = FALSE]) /
        colSums(gm$cS[ok, use, drop = FALSE])
    if (anyNA(t) || !any(t > 0)) {
        return(rho)
    }
    t <- pmax(t, 0.01 * max(t))
    rho[use] <- t / exp(sum(nInd[use] * log(t)) / sum(nInd[use]))
    rho
}

## The scale tau2 per feature, moderated, with the degrees of freedom dfM
## of its moment and their prior d0, and the variance factor rho of each
## group: the individuals of group g have the variance tau2 rho_g. gi: the
## group of each individual.
.rcScale <- function(ic, gi, g, S0, s2, avg, nthreads) {
    J <- nrow(ic$ok)
    G <- nlevels(g)
    gm <- .rcMoments(ic, gi, G, S0, nthreads)
    has <- matrix((gm$d >= 1 & gm$cS > 0 & is.finite(gm$SS)) %in% TRUE, J)
    rho <- .rcFactors(gm, has, s2, tabulate(gi, G))
    ## one scale per feature from the groups' sums of squares, each divided
    ## by its factor: M = sum_g (SS_g / rho_g) / sum_g cS_g has the mean
    ## tau2 + s2 sum_g (d_g / rho_g) / sum_g cS_g. With one group, or all
    ## factors 1, the pooled moment over the groups.
    r <- rep(rho, each = J)
    z <- function(x) replace(x, !has, 0)
    cS <- rowSums(z(gm$cS))
    dR <- rowSums(z(gm$d / r))
    M <- rowSums(z(gm$SS / r)) / cS
    M[!((rowSums(z(gm$d)) >= 1 & cS > 0) %in% TRUE) | is.na(s2)] <- NA
    v <- s2 * dR / cS
    ## Satterthwaite degrees of freedom of the sum, from Var / 2 =
    ## tau2^2 sum_g q_g + 2 tau2 s2 sum_g c_g / rho_g +
    ## s2^2 sum_g d_g / rho_g^2 (d under noise alone); the factors are
    ## taken as known
    t0 <- pmax(M - v, 0)
    dfM <- (t0 * cS + s2 * dR)^2 /
        (t0^2 *
            rowSums(z(gm$qS)) +
            2 * t0 * s2 * rowSums(z(gm$cS / r)) +
            s2^2 * rowSums(z(gm$d / r^2)))
    sq2 <- .squeeze(M, dfM, avg)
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
    list(tau2 = tau2, dfM = dfM, d0 = sq2$df.prior, rho = rho)
}

## The covariance V of the coefficients and its two shares, of the noise
## (Vs) and of the individuals (Vt). L: Sigma0 = L L'; rho: the variance
## factor of each individual (that of its group).
.rcVcov <- function(
    fit,
    X,
    D,
    id,
    L,
    s2,
    tau2,
    nthreads,
    rho = rep(1, nlevels(id))
) {
    m <- ncol(D)
    p <- ncol(X)
    J <- nrow(fit$coef)
    ## covariance of the coefficients: noise plus the individuals' share
    w <- fit$work$w
    Ainv <- .infoInverse(X, w, nthreads)
    N <- 0
    for (i in seq_len(nlevels(id))) {
        s <- which(id == levels(id)[i])
        TL <- matrix(
            w[, s, drop = FALSE] %*%
                .rowKron(X[s, , drop = FALSE], D[s, , drop = FALSE]),
            J * p,
            m
        ) %*%
            L
        for (cc in seq_len(m)) {
            N <- N + rho[i] * .rowKron(matrix(TL[, cc], J))
        }
    }
    Vs <- Ainv * s2
    Vt <- .bmm(.bmm(Ainv, array(N, c(J, p, p))), Ainv) * tau2
    V <- Vs + Vt
    ## a nearly separated fit (A nearly singular) times a large tau2 breaks
    ## down numerically (negative variances): such features are not estimable
    V[
        rowSums(
            matrix(V, J)[, (seq_len(p) - 1) * (p + 1) + 1, drop = FALSE] < 0,
            na.rm = TRUE
        ) >
            0,
        ,
    ] <- NA
    list(V = V, Vs = Vs, Vt = Vt)
}

## A random level per individual: the fit with the coefficients and
## working residuals of generalised least squares, and their covariance V.
## rho: the variance factor of each individual (that of its group).
.rcLevel <- function(
    fit,
    X,
    id,
    V,
    s2,
    tau2,
    nthreads,
    rho = rep(1, nlevels(id))
) {
    p <- ncol(X)
    J <- nrow(fit$coef)
    w <- fit$work$w
    ## a random level: generalised least squares on the working response,
    ## which recovers the information between individuals as well as
    ## within (Patterson and Thompson 1971); the fixed-weight fit with the
    ## sandwich lost a sixth of the power of plant fixed effects in
    ## simulations with plants sampled at half the times. Per individual
    ## V_i = s2 W_i^-1 + t_i 1 1', t_i = tau2 rho_i, whose inverse
    ## (Sherman-Morrison) is (W_i - a_i w_i w_i') / s2 with
    ## a_i = t_i / (s2 + t_i sum(w_i)).
    use <- is.finite(s2) & is.finite(tau2) & rowSums(is.finite(fit$coef)) == p
    cf0 <- replace(fit$coef, is.na(fit$coef), 0)
    z <- fit$work$r + cf0 %*% t(X)
    G <- w %*% .rowKron(X)
    h <- (w * z) %*% X
    for (i in seq_len(nlevels(id))) {
        s <- which(id == levels(id)[i])
        ti <- w[, s, drop = FALSE] %*% X[s, , drop = FALSE]
        t2 <- tau2 * rho[i]
        a <- t2 / (s2 + t2 * rowSums(w[, s, drop = FALSE]))
        a[!use] <- 0
        G <- G - a * .rowKron(ti)
        h <- h - a * ti * rowSums(w[, s, drop = FALSE] * z[, s, drop = FALSE])
    }
    Gi <- aperm(.cholInverse(array(t(G), c(p, p, J)), nthreads), c(3, 1, 2))
    ## (a matrix also for one feature, #198)
    b <- matrix(
        vapply(seq_len(p), \(a) rowSums(matrix(Gi[, a, ], J) * h), numeric(J)),
        J
    )
    ok1 <- use & is.finite(rowSums(b))
    fit$coef[ok1, ] <- b[ok1, ]
    V[ok1, , ] <- Gi[ok1, , , drop = FALSE] * s2[ok1]
    fit$work$r[ok1, ] <- (z - b %*% t(X))[ok1, ]
    list(fit = fit, V = V)
}

## The fit with the covariance V, the Satterthwaite degrees of freedom of
## the curve columns and the tests of contrasts.
.rcTests <- function(fit, V, Vs, Vt, nuS, nuT, curveCols, nthreads) {
    p <- ncol(fit$coef)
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
    fit$df <- satt(diag(p)[, curveCols, drop = FALSE])
    fit$test <- function(L) .waldTest(cf, V, satt(L), L, nthreads)
    fit$satt <- satt
    fit
}

## The shape Sigma0: per feature the moment of the individuals' curves
## around their group curves, less the noise and in units of it (Jackson
## et al. 2010), then the 10% trimmed mean over the features, made positive
## definite and of trace m. gi: the group, of G, of each individual. Mrows
## replaces the moments of the features `rows` (.switchShape()). Returns
## Sigma0 and L with Sigma0 = L L', or NULL when no feature has a group
## with two individuals with their own curve.
.shapeSigma0 <- function(coef, cov, ok, gi, G, s2, rows = NULL, Mrows = NULL) {
    J <- nrow(ok)
    m <- dim(coef)[3]
    nG <- matrix(
        vapply(
            seq_len(G),
            \(k) rowSums(ok[, gi == k, drop = FALSE]),
            numeric(J)
        ),
        J
    )
    Q <- Cn <- 0
    for (k in seq_len(G)) {
        ik <- which(gi == k)
        cs <- Reduce(`+`, lapply(ik, \(i) matrix(coef[, i, ], J)))
        css <- Reduce(`+`, lapply(ik, \(i) .rowKron(matrix(coef[, i, ], J))))
        ## sum of the individuals' A^-1 (0 where not estimable)
        cn <- Reduce(`+`, lapply(ik, \(i) matrix(cov[, i, , ], J)))
        n1 <- pmax(nG[, k], 1)
        Q <- Q + css - .rowKron(matrix(cs, J)) / n1
        Cn <- Cn + (1 - 1 / n1) * cn
    }
    dfB <- rowSums(pmax(nG - 1, 0))
    dfB[dfB < 1 | is.na(s2)] <- NA
    if (all(is.na(dfB))) {
        return(NULL)
    }
    M <- (Q - s2 * Cn) / dfB / s2
    if (length(rows)) {
        M[rows, ] <- Mrows
    }
    S0 <- matrix(apply(M, 2, mean, trim = 0.1, na.rm = TRUE), m)
    e <- eigen((S0 + t(S0)) / 2, symmetric = TRUE)
    ev <- if (max(e$values) > 0) {
        pmax(e$values, 0.05 * max(e$values))
    } else {
        rep(1, m)
    }
    ev <- ev * m / sum(ev)
    list(
        S0 = e$vectors %*% (ev * t(e$vectors)),
        L = e$vectors * rep(sqrt(ev), each = m)
    )
}

## Individuals whose curves stand out from those of the others, by the
## genome-wide size of their deviation from the group curve relative to
## the noise of the curve (as .outlierLibraries does for libraries): level
## (the intercept) and shape (the basis coefficients, Mahalanobis), each
## the median over features of the squared standardised deviation relative
## to its null median (1 under independent noise and no individual effect;
## the same value > 1 for all individuals means persistent individual
## effects), and the ratio to the median of the other individuals of its
## group (.outlierStats()). Its group, because the individuals of one
## group may vary more than those of another (`random$groupFactors`):
## against the individuals of all groups every individual of such a group
## stood out (#226: at a variance ratio of 4, all 3 of 3 and all 6 of 6).
## No p-values: with a few individuals and correlated features there is no
## valid null; flagged at `ratio` times the others (2.5: see
## ?compareCurves for the largest ratio between exchangeable
## individuals). Needs three individuals with a statistic in its group:
## with two, their deviations from the group curve mirror each other and
## an atypical individual's partner stands out too.
.outlierIndividuals <- function(
    fit,
    Gh,
    id,
    glev,
    gcols,
    ratio = 2.5,
    minFeatures = 50L
) {
    rd <- fit$random
    J <- dim(rd$coef)[1]
    ## a genome-wide diagnostic: nothing to say from fewer features
    if (J < minFeatures) {
        return(NULL)
    }
    I <- dim(rd$coef)[2]
    os <- .outlierStats(fit, Gh, glev, gcols, minFeatures)
    out <- data.frame(
        individual = levels(id),
        group = glev[rd$group],
        nLib = tabulate(id),
        level = os$stat[1, ],
        shape = os$stat[2, ],
        levelRatio = os$ratio[1, ],
        shapeRatio = os$ratio[2, ]
    )
    out$flagged <-
        (pmax(out$levelRatio, out$shapeRatio, na.rm = TRUE) >= ratio) %in% TRUE
    if (sum(out$flagged) > I / 2) {
        warning(
            sprintf(
                "%d of %d individuals stand out together: a shared factor rather than single atypical individuals; see metadata(res)$outlierIndividuals",
                sum(out$flagged),
                I
            ),
            call. = FALSE
        )
    } else if (any(out$flagged)) {
        warning(
            sprintf(
                "individuals %s stand out from the other individuals of their group (squared deviation of the curve at least %g times theirs); see metadata(res)$outlierIndividuals",
                paste(out$individual[out$flagged], collapse = ", "),
                ratio
            ),
            call. = FALSE
        )
    }
    out
}

## The statistics of .outlierIndividuals(): `stat`, per individual
## (columns) the level and the shape statistic (rows), NA where too few
## features have both, and `ratio`, each over the median of the same
## statistic of the other individuals of its group (NA with fewer than
## two others that have one). The noise covariance of a curve b_l around
## the mean of a set of curves weighted by their information,
## mu = (sum_l A_l)^-1 sum_l A_l b_l (A_l the inverse of `cov`), is
## s2 (A_l^-1 - (sum_l A_l)^-1): for the statistic of an individual the
## set is its group and mu the fitted curve of the group (which is that
## mean where every individual of the group has a curve); for the ratio
## of individual i the others are taken around their own curve, the mean
## over the others. Around the fitted curve of the group,
## which holds i, an atypical individual pulls the curve of a small group
## and the others deviate from it as well: a level shift of 0.4 to 0.6 in
## a quarter of the features of one of three individuals then gave ratios
## of 1.8 to 2.2 where the ratio to the individuals of all groups gave
## 2.4 to 4.1.
## ponytail: the information of every individual of one group is held at
## a time (features x individuals x (1 + K)^2 doubles), and the shape
## takes one K x K inverse per feature and pair of individuals of a group.
.outlierStats <- function(fit, Gh, glev, gcols, minFeatures) {
    rd <- fit$random
    J <- dim(rd$coef)[1]
    I <- dim(rd$coef)[2]
    m <- dim(rd$coef)[3]
    K <- m - 1L
    sh <- c(outer(2:m, m * seq_len(K), `+`))
    ## the two statistics of the deviations d (features x m) with the
    ## noise covariance S (features x m^2), over the features `on`
    stat <- function(d, S, on) {
        on <- on & is.finite(rowSums(d)) & is.finite(rowSums(S))
        if (sum(on) < minFeatures) {
            return(c(NA_real_, NA_real_))
        }
        Si <- .cholInverse(array(t(S[on, sh, drop = FALSE]), c(K, K, sum(on))))
        dd <- d[on, -1, drop = FALSE]
        c(
            stats::median(d[on, 1]^2 / S[on, 1]) / stats::qchisq(0.5, 1),
            stats::median(
                rowSums(.rowKron(dd) * t(matrix(Si, K * K))),
                na.rm = TRUE
            ) /
                stats::qchisq(0.5, K)
        )
    }
    ## row-wise: the inverse of the m x m matrices M (features x m^2), and
    ## their product with the vectors v (features x m)
    inv <- function(M) t(matrix(.cholInverse(array(t(M), c(m, m, J))), m * m))
    mv <- function(M, v) {
        vapply(
            seq_len(m),
            \(a) rowSums(M[, a + m * (seq_len(m) - 1L), drop = FALSE] * v),
            numeric(J)
        )
    }
    own <- ratio <- matrix(NA_real_, 2L, I)
    for (k in seq_along(glev)) {
        ik <- which(rd$group == k)
        nk <- rowSums(rd$ok[, ik, drop = FALSE])
        ## the fitted curve of the group: intercept (plus its level) and
        ## basis coordinates
        l <- gcols$level[k]
        mu <- cbind(
            fit$coef[, 1] + if (is.na(l)) 0 else fit$coef[, l],
            fit$coef[, gcols$basis[[k]], drop = FALSE] %*% Gh
        )
        if (length(ik) < 3L) {
            next
        }
        b <- lapply(ik, \(i) matrix(rd$coef[, i, ], J))
        S <- lapply(ik, \(i) matrix(rd$cov[, i, , ], J))
        use <- lapply(ik, \(i) rd$ok[, i] & nk >= 3)
        ## the information A of each individual (0 where it has no curve)
        ## and A b
        A <- lapply(seq_along(ik), \(a) {
            Aa <- inv(S[[a]])
            replace(Aa, !(use[[a]] & is.finite(rowSums(Aa))), 0)
        })
        Ab <- lapply(seq_along(ik), \(a) mv(A[[a]], b[[a]]))
        At <- Reduce(`+`, A)
        Abt <- Reduce(`+`, Ab)
        Call <- inv(At)
        for (a in seq_along(ik)) {
            own[, ik[a]] <- stat(b[[a]] - mu, (S[[a]] - Call) * rd$s2, use[[a]])
        }
        for (a in seq_along(ik)) {
            C <- inv(At - A[[a]])
            centre <- mv(C, Abt - Ab[[a]])
            others <- vapply(
                seq_along(ik)[-a],
                \(o) {
                    stat(
                        b[[o]] - centre,
                        (S[[o]] - C) * rd$s2,
                        use[[o]] & use[[a]]
                    )
                },
                numeric(2)
            )
            enough <- rowSums(!is.na(others)) >= 2
            ratio[enough, ik[a]] <- own[enough, ik[a]] /
                apply(
                    others[enough, , drop = FALSE],
                    1,
                    stats::median,
                    na.rm = TRUE
                )
        }
    }
    list(stat = own, ratio = ratio)
}
