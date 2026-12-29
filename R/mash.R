## Gram matrix of the time-centred basis phi_j - mean(phi_j) on L2(T)
## (normalised by |T|), with its symmetric square root and inverse root.
## Coefficients c map to L2-orthonormal coordinates z = Gh c, so that
## ||z|| is the L2 norm of the centred curve. Several periods: the mean
## over a long course, in which harmonics of different frequencies are
## orthogonal with mean 0 and mean square 1/2.
.centredGram <- function(basis) {
    if (.multiPeriod(basis)) {
        m <- rep(0, sum(2L * basis$K))
        G <- diag(0.5, length(m))
    } else {
        q <- .quadrature(basis)
        w <- q$w / sum(q$w)
        Bq <- .evalBasis(basis, q$t)
        m <- colSums(w * Bq)
        Bq <- sweep(Bq, 2, m)
        G <- crossprod(Bq, w * Bq)
    }
    e <- eigen(G, symmetric = TRUE)
    list(
        G = G,
        m = m,
        Gh = e$vectors %*% (sqrt(e$values) * t(e$vectors)),
        Ghi = e$vectors %*% (t(e$vectors) / sqrt(e$values))
    )
}

## Estimated FDR of the set {lfdr <= lfdr_i}: the running mean of the
## sorted local false discovery rates (NA kept). With null (.nullDraws),
## not below the plug-in FDR of null draws: the number of features
## without a difference expected at lfdr <= lfdr_i (null$n at the sorted
## null$lfdr) over the number of features there, made monotone. Null
## draws within rounding of lfdr_i count as equal to it: a stratum
## without differences has its features and its draws at 1, and a feature
## one rounding step below (lfdr is a sum of two probabilities) otherwise
## fell beside those draws, which moved its q by up to 0.26.
.lfdrQ <- function(lfdr, null = NULL) {
    q <- rep(NA_real_, length(lfdr))
    o <- order(lfdr, na.last = NA)
    q[o] <- cumsum(lfdr[o]) / seq_along(o)
    if (length(null$lfdr)) {
        at <- findInterval(lfdr[o] * (1 + 1e-12), null$lfdr)
        v <- c(0, null$n)[at + 1L]
        q[o] <- pmax(q[o], pmin(rev(cummin(rev(v / seq_along(o)))), 1))
    }
    q
}

## Local false discovery rates that the fitted mixture m (.mixFit) gives
## to statistics without a difference, for the plug-in FDR of .lfdrQ.
## V: the covariances of the features of the fit before .tInflate
## (R x R x J), df their degrees of freedom. Each feature gets draws
## z* = L_j u sqrt(k), u ~ N(0, I), V_j = L_j L_j', with the covariance
## k V_j, where k inflates as .tInflate does a statistic with Wald value
## R F(R, df) at the quantile of |u|^2 (chi-square on R): the null
## distribution of what the mixture is given. 5 to 25 draws per feature
## (1e5 per fit at most from 4000 features on), each feature from the
## stream of its name (id: the names of the features of V; .nameSeeds,
## .unifStream), so results are reproducible, do not depend on the order of
## the features, and R's random numbers are untouched. Without names the
## streams are those of the positions. Returns the draws and the expected
## number of features each stands for (null weight / draws per feature).
## The zero-centred classes cannot fit "no change or a large change":
## with only large differences the lfdr of moderate statistics is too
## small and the running mean admits them (simulateCurves: FDR 0.088 at
## 0.05); the null draws need the null model N(0, V_j) only.
## A feature whose covariance has no Cholesky factor (not positive
## definite in floating point) has no draws; a warning counts them (#213).
.nullDraws <- function(m, V, df, nthreads = 1L, id = NULL) {
    J <- length(m$idx)
    if (!J || m$pi[1] <= 0) {
        return(NULL)
    }
    id <- as.character(if (is.null(id)) m$idx else id[m$idx])
    V <- V[,, m$idx, drop = FALSE]
    if (length(df) > 1L) {
        df <- df[m$idx]
    }
    R <- dim(V)[1]
    L <- .batchChol(V)
    none <- rowSums(!is.finite(matrix(L, J))) > 0
    if (any(none)) {
        warning(
            sprintf(
                paste(
                    "the covariance of the change of %d feature%s is not",
                    "positive definite in floating point, as with a",
                    "coefficient that is close to not estimable: %s no part in",
                    "the null draws that calibrate the q-values of method =",
                    "\"mash\""
                ),
                sum(none),
                if (sum(none) > 1L) "s" else "",
                if (sum(none) > 1L) "they take" else "it takes"
            ),
            call. = FALSE
        )
    }
    on <- m$pi > 0
    r <- m$pi[on][-1] / m$pi[1]
    U <- m$U[,, on, drop = FALSE]
    nB <- min(25L, max(5L, ceiling(1e5 / J)))
    ## per feature R * nB uniforms (coordinate fastest, then draw)
    u <- vapply(.nameSeeds(id), \(s) .unifStream(R * nB, s), numeric(R * nB))
    u <- array(stats::qnorm(t(u)), c(J, R, nB))
    lf <- vapply(
        seq_len(nB),
        \(b) {
            ub <- matrix(u[,, b], J)
            Zs <- matrix(0, J, R)
            for (j in seq_len(R)) {
                Zs <- Zs + L[,, j] * ub[, j]
            }
            k <- 1
            if (!is.null(df)) {
                W <- rowSums(ub^2)
                k <- R *
                    stats::qf(
                        stats::pchisq(W, R, lower.tail = FALSE, log.p = TRUE),
                        R,
                        df,
                        lower.tail = FALSE,
                        log.p = TRUE
                    ) /
                    W
                k <- ifelse(is.finite(k) & k > 1, k, 1)
            }
            ll <- .mixLoglik(
                Zs * sqrt(k),
                V * rep(k, each = R * R),
                U,
                nthreads
            )
            1 / (1 + drop(exp(ll[, -1, drop = FALSE] - ll[, 1]) %*% r))
        },
        numeric(J)
    )
    ## a feature without a factor has no draws, whatever the likelihood
    ## made of its NaN (with the null alone on, an lfdr of 1)
    lf <- matrix(lf, J)
    lf[none, ] <- NA_real_
    list(lfdr = as.vector(lf), n = m$pi[1] / nB)
}

## Seeds of the features' streams of null draws, from their names: a
## polynomial hash of the characters modulo 2^31 - 1. A feature then has
## the same draws wherever it stands among the features. Two names with
## the same hash share their draws, which does no harm.
.nameSeeds <- function(id) {
    code <- lapply(id, utf8ToInt)
    n <- lengths(code)
    h <- numeric(length(id))
    for (k in seq_len(max(n, 0L))) {
        i <- which(n >= k)
        h[i] <- (h[i] * 31 + vapply(code[i], `[`, 0L, k)) %% 2147483647
    }
    h
}

## Lower Cholesky factors of all features at once: V is R x R x J, the
## result J x R x R. A feature whose matrix is not positive definite has
## NaN from its first pivot that is not above 0 on, without a warning of
## sqrt(): the likelihood (cholLogdet() in src/mash.cpp) refuses the same
## matrices.
.batchChol <- function(V) {
    J <- dim(V)[3]
    R <- dim(V)[1]
    L <- array(0, c(J, R, R))
    for (j in seq_len(R)) {
        b <- seq_len(j - 1L)
        d <- V[j, j, ] - rowSums(L[, j, b, drop = FALSE]^2)
        d[which(d <= 0)] <- NaN
        L[, j, j] <- sqrt(d)
        for (i in seq_len(R)[-seq_len(j)]) {
            L[, i, j] <- (V[i, j, ] -
                rowSums(L[, i, b, drop = FALSE] * L[, j, b, drop = FALSE])) /
                L[, j, j]
        }
    }
    L
}

## Orthonormal coordinates z = c M of the coefficients i of every feature
## (rows) and their covariances t(M) V M as an R x R x J array. fit holds
## coef (J x p) and vcov (J x p x p), as in the fit and in metadata(res).
.curveCoords <- function(fit, M, i, rows = TRUE) {
    list(
        Z = fit$coef[rows, i, drop = FALSE] %*% M,
        V = aperm(
            .sandwich(fit$vcov[rows, i, i, drop = FALSE], t(M)),
            c(2, 3, 1)
        )
    )
}

## The covariance is estimated (quasi-likelihood scale on df_j residual +
## prior degrees of freedom), so z_j is heavier-tailed than N(0, V_j):
## inflate V_j (R x R x J) so that its Wald statistic W_j keeps the
## p-value it has as F(R, df_j) (the multivariate form of mashr's
## Shat = Bhat / qnorm(p / 2) for t statistics). NULL df: no inflation.
## D (R x r) takes W_j for the contrast z_j D instead: the statistic the
## mixture decides on. Matching a huge W_j (strong rhythms) would inflate
## by the ratio of F to chi-square tails far out, up to several-fold at
## 20 df, and drown the contrast.
.tInflate <- function(Z, V, df, nthreads = 1L, D = NULL) {
    if (is.null(df)) {
        return(V)
    }
    Zw <- Z
    Vw <- V
    if (!is.null(D)) {
        Zw <- Z %*% D
        Vw <- aperm(.sandwich(aperm(V, c(3, 1, 2)), t(D)), c(2, 3, 1))
    }
    R <- ncol(Zw)
    W <- .rowQuad(Zw, .cholInverse(Vw, nthreads))
    k <- W /
        stats::qchisq(
            stats::pf(W / R, R, df, lower.tail = FALSE, log.p = TRUE),
            R,
            lower.tail = FALSE,
            log.p = TRUE
        )
    V * rep(ifelse(is.finite(k) & k > 1, k, 1), each = ncol(Z)^2)
}

## Rotation of the Fourier coefficients (cos, sin per harmonic) that shifts
## the curve in time by tau (each period's component by its own phase).
.shiftMatrix <- function(basis, tau) {
    cp <- .components(basis)
    Rm <- diag(sum(2L * basis$K))
    for (k in seq_along(cp)) {
        Kk <- basis$K[k]
        for (h in seq_len(Kk)) {
            th <- 2 * pi * h * tau / basis$period[k]
            i <- cp[[k]][c(h, Kk + h)]
            Rm[i, i] <- matrix(c(cos(th), sin(th), -sin(th), cos(th)), 2)
        }
    }
    Rm
}

## Patterns of G curves, as in dryR (Weger et al. 2021): each group is
## flat (0) or in a block of groups sharing one curve (1, 2, ... in order
## of first appearance), without the all-flat pattern (the point mass).
## Ordered by the number of blocks, then of flat groups, so that G = 2
## gives same (1 1), gain (0 1), loss (1 0), change (1 2).
.setPartitions <- function(G) {
    pats <- list(integer(0))
    for (i in seq_len(G)) {
        pats <- unlist(
            lapply(pats, \(p) {
                lapply(0:(max(c(0L, p)) + 1L), \(l) c(p, l))
            }),
            recursive = FALSE
        )
    }
    pats <- Filter(\(p) any(p > 0), pats)
    nb <- vapply(pats, max, 0L)
    nf <- vapply(pats, \(p) sum(p == 0), 0L)
    pats[order(nb, nf, vapply(pats, paste, "", collapse = " "))]
}

## A pattern's name from the group levels, e.g. "LD=SD, LL flat"
.patternLabel <- function(p, glev) {
    b <- vapply(seq_len(max(p)), \(k) paste(glev[p == k], collapse = "="), "")
    paste(c(b, if (any(p == 0)) paste(glev[p == 0], "flat")), collapse = ", ")
}

## The stratum of features with a shared rhythm: Wald statistics W on r
## degrees of freedom with p < level. W uses the estimated covariance, so
## it is referred to F(r, df) as .waldTest does (a chi-square on r put the
## gate at 0.07-0.14 instead of 0.05 for 8-30 df); chi-square only
## without degrees of freedom (DESeq2).
.rhythmGate <- function(W, r, df, level = 0.05) {
    p <- if (is.null(df)) {
        stats::pchisq(W, r, lower.tail = FALSE)
    } else {
        stats::pf(W / r, r, df, lower.tail = FALSE)
    }
    p < level
}

## The mixture on changes of the curves alone: the contrasts z D with their
## covariance t(D) V D, inflated on their own Wald statistic, and the joint
## prior covariances projected on them (t(D) U D; those of a shared curve
## vanish into the point mass). As mashr's analysis of deviations from a
## common baseline: the likelihood of the error contrasts, which assumes
## nothing about the shared curve (Patterson and Thompson 1971; Harville
## 1974).
.mashContrast <- function(
    Z,
    V,
    D,
    Ul,
    df,
    nthreads = 1L,
    pairs = list(),
    full = TRUE,
    fitRows = NULL
) {
    Zd <- Z %*% D
    Vd <- aperm(.sandwich(aperm(V, c(3, 1, 2)), t(D)), c(2, 3, 1))
    Ud <- .mcClasses(D, Ul, pairs)
    K <- 2L * length(pairs)
    rotate <- length(pairs) >= 1L && nrow(D) %% K == 0L && ncol(D) %% K == 0L
    ## full = FALSE: only lfdr and null are wanted, which the rotated fits
    ## below give alone; the unrotated fit is then skipped
    m <- if (full || !rotate) {
        .mixFit(
            Zd,
            .tInflate(Zd, Vd, df, nthreads),
            Ud,
            nthreads = nthreads,
            fitRows = fitRows
        )
    } else {
        list()
    }
    ## the weights of the mixtures that decide on a difference, by class
    ## (#139): the mixture on the changes, and below those of the two strata
    pd <- list(contrast = NULL, rhythmic = NULL, arrhythmic = NULL)
    if (length(m$pi)) {
        pd["contrast"] <- list(.piClasses(m, Ud))
    }
    m$piDecide <- pd
    if (!rotate) {
        m$null <- .mcPool(list(.nullDraws(m, Vd, df, nthreads, rownames(Z))))
        return(m)
    }
    r <- .mcRotate(Z, V, Zd, Vd, D, pairs)
    dec <- .mcDecide(
        Z,
        r$Zr,
        r$Vr,
        r$Wm,
        Ud,
        D,
        df,
        pairs,
        nthreads,
        fitRows
    )
    ## a singular joint covariance (no shared-curve estimate) leaves the
    ## difference undecided, as for any untestable difference
    m$lfdr <- dec$lfdr
    m$null <- dec$null
    m$piDecide[names(dec$pi)] <- dec$pi
    m
}

## The weights of a fitted mixture m (.mixFit) by class, summed over the
## scales: the point mass first (`null`), then the classes Ulist by name.
## NA where the weights were to be fitted without some features and none
## was left (m$noFit).
.piClasses <- function(m, Ulist) {
    w <- tapply(m$pi, factor(m$comp, c(0L, seq_along(Ulist))), sum)
    w[is.na(w)] <- 0
    if (isTRUE(m$noFit)) {
        w[] <- NA_real_
    }
    stats::setNames(as.vector(w), c("null", names(Ulist)))
}

## The steps of .mashContrast(), in the order they run.

## The prior classes of the changes: the joint covariances Ul projected on
## the contrasts D, and one class per harmonic. pairs: the coordinates
## (cosine, sine) of each harmonic among those of a curve
## (.harmonicPairs()).
.mcClasses <- function(D, Ul, pairs) {
    Ud <- lapply(Ul, \(u) crossprod(D, u %*% D))
    Ud <- lapply(
        Ud[vapply(Ud, \(u) max(diag(u)) > 1e-8, TRUE)],
        \(u) u / max(diag(u))
    )
    ## names for the weights by class (.piClasses): the projected classes
    ## in their order (the first is a change of any shape), then the
    ## harmonics
    Ud <- unname(Ud[!duplicated(lapply(Ud, round, 8))])
    names(Ud) <- sprintf("class%d", seq_along(Ud))
    ## changes in one harmonic only: the projector on its coordinates
    ## (cos h, sin h), invariant to the origin of time. With several
    ## periods the coordinates are in blocks per period, and the pairs
    ## are those of each harmonic of each period (#203). A change confined
    ## to one harmonic was otherwise
    ## spread over full-rank classes and often called unchanged (7-11% more
    ## calls
    ## on the Stipeae and Melica LD vs SD fits, 35 -> 38 false calls on their
    ## 36 null splits)
    K <- 2L * length(pairs)
    if (length(pairs) > 1L) {
        Uh <- lapply(pairs, \(p) {
            kronecker(diag(ncol(D) %/% K), diag(as.numeric(seq_len(K) %in% p)))
        })
        names(Uh) <- paste0("harmonic", names(pairs))
        Ud <- c(Ud, Uh)
    }
    Ud <- Ud[!duplicated(lapply(Ud, round, 8))]
    Ud
}

## the null draws of every fit that decides, pooled and sorted: m$null
.mcPool <- function(nd) {
    nd <- Filter(length, nd)
    l <- unlist(lapply(nd, `[[`, "lfdr"))
    o <- order(l, na.last = NA)
    list(
        lfdr = l[o],
        n = cumsum(
            rep(vapply(nd, `[[`, 0, "n"), lengths(lapply(nd, `[[`, "lfdr")))[o]
        )
    )
}

## The changes in the frame of each feature's shared curve (Zr, Vr), and
## the Wald statistic Wm of that curve.
.mcRotate <- function(Z, V, Zd, Vd, D, pairs) {
    K <- 2L * length(pairs)
    ## same or different, decided in the frame of each feature's
    ## shared curve. Its estimate under "same curve" (generalised least
    ## squares) is uncorrelated with every error contrast (Patterson and
    ## Thompson 1971), so under the null it carries no information about the
    ## change and may orient it and set its prior:
    ## - harmonic by harmonic the change is rotated so that the shared curve
    ##   lies along cos: amplitude and phase changes become fixed directions,
    ##   which the mixture gets as classes;
    ## - the mixture weights are fitted separately for features with and
    ##   without a shared rhythm (Wald F p < 0.05), as the joint fit judged a
    ##   difference among rhythmic features, not among all (an arrhythmic
    ##   majority otherwise dilutes the prior odds of a change: fauxseq
    ##   recall 0.56, now 0.72; old joint decision 0.70). The posterior
    ##   change curve and its sign rates stay those of the unrotated mixture.
    ## the shared curve of the groups the contrasts involve (the pair, or all
    ## groups for "any difference"); each change block is rotated alike
    B <- ncol(D) %/% K
    gi <- which(tapply(
        rowSums(abs(D)) > 0,
        rep(seq_len(nrow(D) %/% K), each = K),
        any
    ))
    idx <- as.vector(outer(seq_len(K), (gi - 1L) * K, `+`))
    X <- kronecker(rep(1, length(gi)), diag(K))
    Zr <- Zd
    Vr <- Vd
    Wm <- rep(NA_real_, nrow(Z))
    for (j in which(
        rowSums(is.finite(Z[, idx, drop = FALSE])) == length(idx)
    )) {
        ## solve() stops on a singular matrix, here the covariance of the
        ## feature and below the information on its shared curve: the
        ## feature is then not rotated and has no statistic
        Vi <- tryCatch(solve(V[idx, idx, j]), error = \(e) NULL)
        if (is.null(Vi) || !all(is.finite(Vi))) {
            next
        }
        Im <- crossprod(X, Vi %*% X)
        b <- crossprod(X, Vi %*% Z[j, idx])
        s <- tryCatch(solve(Im, b), error = \(e) NULL)
        if (is.null(s)) {
            next
        }
        Wm[j] <- drop(crossprod(s, Im %*% s))
        Rm <- diag(K)
        for (p in pairs) {
            th <- atan2(s[p[2]], s[p[1]])
            Rm[p, p] <- matrix(c(cos(th), -sin(th), sin(th), cos(th)), 2L)
        }
        Rm <- kronecker(diag(B), Rm)
        Zr[j, ] <- Rm %*% Zd[j, ]
        Vr[,, j] <- Rm %*% Vd[,, j] %*% t(Rm)
    }
    list(Zr = Zr, Vr = Vr, Wm = Wm)
}

## The decision in the rotated frame, with mixture weights per stratum
## (a shared rhythm, or none): the lfdr of every feature and the pooled
## null draws.
.mcDecide <- function(
    Z,
    Zr,
    Vr,
    Wm,
    Ud,
    D,
    df,
    pairs,
    nthreads,
    fitRows = NULL
) {
    K <- 2L * length(pairs)
    B <- ncol(D) %/% K
    e <- function(i) kronecker(diag(B), diag(as.numeric(seq_len(K) %in% i), K))
    ## in the frame of the shared curve the cos coordinates are changes of
    ## amplitude and the sin coordinates changes of phase
    ci <- vapply(pairs, `[`, 0L, 1L)
    si <- vapply(pairs, `[`, 0L, 2L)
    Ur <- c(Ud, list(amplitude = e(ci), phase = e(si)))
    if (length(pairs) > 1L) {
        Uk <- lapply(unname(c(ci, si)), e)
        names(Uk) <- c(
            paste0("amplitude", names(pairs)),
            paste0("phase", names(pairs))
        )
        Ur <- c(Ur, Uk)
    }
    Ur <- Ur[!duplicated(lapply(Ur, round, 8))]
    Vt <- .tInflate(Zr, Vr, df, nthreads)
    rh <- .rhythmGate(Wm, K, df)
    lf <- rep(NA_real_, nrow(Z))
    nd <- list()
    ## the fit of the features i: their lfdr and null draws. The frame and
    ## the stratum come from the shared curve, so they stay as they are in
    ## the null draws of the change
    decide <- function(i, rows = i) {
        mi <- .mixFit(
            Zr[rows, , drop = FALSE],
            Vt[,, rows, drop = FALSE],
            Ur,
            nthreads = nthreads,
            fitRows = fitRows[rows]
        )
        pi <- .piClasses(mi, Ur)
        at <- match(i, rows)
        lfdr <- mi$lfdr[at]
        mi$idx <- intersect(mi$idx, at)
        list(
            lfdr = lfdr,
            pi = pi,
            draws = .nullDraws(
                mi,
                Vr[,, rows, drop = FALSE],
                if (length(df) > 1L) df[rows] else df,
                nthreads,
                rownames(Z)[rows]
            )
        )
    }
    ## the weights by class of the mixture that decides each stratum (#139)
    strata <- list(rhythmic = which(rh), arrhythmic = which(!rh))
    pd <- list(rhythmic = NULL, arrhythmic = NULL)
    for (s in names(strata)) {
        i <- strata[[s]]
        if (length(i) >= 50L) {
            d <- decide(i)
            lf[i] <- d$lfdr
            nd <- c(nd, list(d$draws))
            pd[s] <- list(d$pi)
        }
    }
    ## too few features for a stratum of their own: the pooled rotated fit
    if (anyNA(lf[!is.na(Wm)])) {
        i <- which(is.na(lf) & !is.na(Wm))
        d <- decide(i, seq_len(nrow(Z)))
        lf[i] <- d$lfdr
        nd <- c(nd, list(d$draws))
        for (s in names(strata)) {
            if (is.null(pd[[s]]) && length(strata[[s]])) pd[s] <- list(d$pi)
        }
    }
    list(lfdr = lf, null = .mcPool(nd), pi = pd)
}

## Joint multivariate adaptive shrinkage of all group curves. Each
## feature's curves are expressed in L2-orthonormal coordinates with
## their own error covariance, and the prior is a mixture whose
## covariance classes are the patterns of shared, separate and flat curves
## (.setPartitions; for two groups the categories of Pelikan et al.: no
## rhythm (point mass), the same curve in both groups, a curve in B only
## (gain) or A only (loss), and changes): independent curves and changes
## of a shared curve (partly shared, rescaled, phase-shifted), each on a
## grid of scales. The mixture learns how often curves are shared, and
## each feature gets posterior probabilities of the five categories of
## the contrast pair (the first two groups) and, with more groups, of the
## patterns. cols: the coefficient columns of each group's curve.
## est (features x groups, .estimable(); all TRUE without it): a feature
## without an estimable curve takes no part in a mixture or in its null
## draws (#213). Its coordinates carry a variance of up to 1e18, of which
## the mixtures learned (20 such features of 500 raised the weight of
## `loss` from 0.075 to 0.089), and its covariance need not have a
## Cholesky factor. Without a curve in a group of the pair it is left out
## whole and gets NA; with a curve in both and none in a further group it
## is out of the fit of the joint weights (fitRows) and of the mixture on
## any difference. It takes part in the mixtures that decide on the pair,
## which read the pair alone.
## The classes for G curves of K coordinates each (Ul), the pattern of each
## class (pat, indices into pats = .setPartitions(G)).
.jointClasses <- function(basis, G, K) {
    O <- matrix(0, K, K)
    S <- diag(K)
    pats <- .setPartitions(G)
    nb <- vapply(pats, max, 0L)
    Pm <- lapply(pats, \(p) outer(p, p, "==") * outer(p > 0, p > 0))
    ## no rank-one components along single coefficients: for a Fourier basis
    ## they made the calls depend on the origin of time (relabelling Melica by
    ## 4 h changed 10% of them), and leaving them out also gave fewer false
    ## calls on null splits and as many true calls in simulations
    Ul <- lapply(Pm, kronecker, S)
    pat <- seq_along(pats)
    ## changes of a shared curve: partly shared (patterns of two or more
    ## curves), rescaled and phase-shifted (the second of two curves)
    for (r in c(0.5, 0.9)) {
        for (j in which(nb >= 2L)) {
            nf <- pats[[j]] > 0
            Ul <- c(
                Ul,
                list(
                    kronecker(Pm[[j]] + r * (outer(nf, nf) - Pm[[j]]), S)
                )
            )
            pat <- c(pat, j)
        }
    }
    Tm <- c(
        lapply(c(0.5, 2), `*`, S),
        if (basis$type == "fourier") {
            lapply(
                c(-6, -3, 3, 6),
                \(tau) .shiftMatrix(basis, tau * basis$period[1] / 24)
            )
        }
    )
    for (Ti in Tm) {
        for (j in which(nb == 2L)) {
            M <- do.call(
                rbind,
                lapply(pats[[j]], \(l) list(O, S, Ti)[[l + 1L]])
            )
            Ul <- c(Ul, list(M %*% S %*% t(M)))
            pat <- c(pat, j)
        }
    }
    list(Ul = Ul, pat = pat, pats = pats)
}

.mashJoint <- function(
    fit,
    basis,
    cols,
    ngrid,
    nthreads = 1L,
    glev = NULL,
    delta = 0,
    est = NULL
) {
    gr <- .centredGram(basis)
    G <- length(cols)
    K <- length(cols[[1]])
    cc <- .curveCoords(fit, kronecker(diag(G), gr$Gh), unlist(cols))
    Z <- cc$Z
    est <- est %||% matrix(TRUE, nrow(Z), G)
    pair <- est[, 1L] & est[, 2L]
    every <- rowSums(!est) == 0
    Z[!pair, ] <- NA
    cc$V[,, !pair] <- NA
    ## with random individual curves the uncertainty of the curves is
    ## modelled and the degrees of freedom are few: inflate from the changes
    ## z_g - z_A, which the mixture decides on. Without them, matching the
    ## joint statistic is kept: its extra penalty on strong rhythms absorbs
    ## sample quirks the model lacks (difference-based inflation raised the
    ## false calls in real-data null splits from at most 31 to 86 of 20,000)
    D <- if (!is.null(fit$random$tau2)) {
        kronecker(rbind(-1, diag(G - 1L)), diag(K))
    }
    V <- .tInflate(Z, cc$V, fit$df, nthreads, D = D)
    S <- diag(K)
    jc <- .jointClasses(basis, G, K)
    Ul <- jc$Ul
    pat <- jc$pat
    pats <- jc$pats
    pr <- .mjPair(Z, V, Ul, pat, pats, nthreads, if (!all(every)) every)
    m <- pr$m
    lev <- pr$lev
    comp <- pr$comp
    prob <- pr$prob
    ## whether the pair's curves differ is decided on their change z_B - z_A
    ## alone. The joint fit weighs each group's covariance against the
    ## other's: where a group's curve is noisier than its covariance says and
    ## the other's quieter (few replicates per time, unequal individuals,
    ## nuisance covariates), it read the excess as a rescaled curve and called
    ## thousands of features in null splits whose own change was unremarkable.
    ## The covariance of the change stays right then (as a pooled variance
    ## does for a balanced comparison). The joint fit splits each side:
    ## arrhythmic or same, and gain, loss or change.
    Dp <- rbind(-S, S, matrix(0, (G - 2L) * K, K))
    ## the coordinates (cos, sin) of each harmonic of each period: with
    ## several periods they are in blocks per period, not cos1..cosH,
    ## sin1..sinH
    pairs <- .harmonicPairs(basis)
    md <- .mashContrast(Z, cc$V, Dp, Ul, fit$df, nthreads, pairs)
    prob <- .shareProb(prob, md$lfdr)
    dpost <- md$posteriorMean
    gd <- .mjGrid(Z, md, basis, gr, ngrid, delta, nthreads)
    tg <- gd$tg
    lfsr <- gd$lfsr
    exceed <- gd$exceed
    dGrid <- gd$dGrid
    out <- list(
        prob = prob,
        l2Shrunk = sqrt(rowSums(dpost^2)),
        lfsr = lfsr,
        tg = tg,
        dGrid = dGrid,
        null = md$null,
        ## what .mashWithout() needs to decide again with other weights
        decide = list(
            Z = Z,
            V = cc$V,
            D = Dp,
            Ul = Ul,
            df = fit$df,
            pairs = pairs,
            prob = pr$prob
        ),
        mash = list(
            pi = tapply(m$pi, factor(comp, lev), sum),
            piDecide = md$piDecide,
            lfsr = lfsr,
            exceed = exceed,
            lfsrTime = tg,
            posteriorDiff = `dimnames<-`(
                dpost %*% gr$Ghi,
                list(rownames(Z), colnames(fit$coef)[cols[[2]]])
            )
        )
    )
    if (G > 2L) {
        out <- .mjPatterns(out, m, pat, pats, glev, Z)
        ## no difference among the groups: no change of any curve against the
        ## first
        out$any <- .mashContrast(
            replace(Z, !every, NA_real_),
            cc$V,
            kronecker(rbind(-1, diag(G - 1L)), S),
            Ul,
            fit$df,
            nthreads,
            pairs,
            full = FALSE
        )[c("lfdr", "null")]
    }
    if (G > 5L) {
        warning(
            sprintf(
                "%d groups give %d patterns of shared curves: the mixture is large and slow",
                G,
                length(pats) + 1L
            ),
            call. = FALSE
        )
    }
    out
}

## The steps of .mashJoint(), in the order they run.

## The probabilities of the five categories of the joint fit (prob), with
## the decision of the mixtures on the change: arrhythmic and same share
## lfdr, the probability of no difference, and gain, loss and change the
## rest, each in the proportions of the joint fit.
.shareProb <- function(prob, lfdr) {
    share <- function(p, total) {
        w <- p / rowSums(p)
        w[is.nan(w)] <- 1 / ncol(p)
        w * total
    }
    prob[] <- cbind(
        share(prob[, 1:2, drop = FALSE], lfdr),
        share(prob[, 3:5, drop = FALSE], 1 - lfdr)
    )
    prob
}

## The decision on a difference when the weights of the deciding mixtures
## are fitted without the features `rows` (#139; dc: the element `decide`
## of .mashJoint()). These features keep their place in the mixtures and
## are decided under the weights that the other features give. One more
## pass of the mixtures on the changes; the joint fit and the fit of the
## counts stay as they are.
.mashWithout <- function(dc, rows, nthreads = 1L) {
    md <- .mashContrast(
        dc$Z,
        dc$V,
        dc$D,
        dc$Ul,
        dc$df,
        nthreads,
        dc$pairs,
        fitRows = !(seq_len(nrow(dc$Z)) %in% rows)
    )
    list(
        prob = .shareProb(dc$prob, md$lfdr),
        null = md$null,
        piDecide = md$piDecide
    )
}

## The joint fit m and the posterior probabilities of the five categories
## of the pair (levels lev; comp: the category of each component).
.mjPair <- function(Z, V, Ul, pat, pats, nthreads, fitRows = NULL) {
    ## the five categories of the pair (groups 1 and 2) for each pattern
    pairCat <- vapply(
        pats,
        \(p) {
            if (p[1] == 0 && p[2] == 0) {
                "arrhythmic"
            } else if (p[1] == p[2]) {
                "same"
            } else if (p[1] == 0) {
                "gain"
            } else if (p[2] == 0) {
                "loss"
            } else {
                "change"
            }
        },
        ""
    )
    cls <- pairCat[pat]
    ## the null set: all groups share one curve (pattern 1)
    m <- .mixFit(
        Z,
        V,
        Ul,
        null = which(pat == 1L),
        nthreads = nthreads,
        prune = if (length(pats[[1]]) > 2L) 0L else 2000L,
        fitRows = fitRows
    )
    lev <- c("arrhythmic", "same", "gain", "loss", "change")
    comp <- c("arrhythmic", cls)[m$comp + 1L]
    prob <- matrix(NA_real_, nrow(Z), 5L, dimnames = list(rownames(Z), lev))
    prob[m$idx, ] <- vapply(
        lev,
        \(l) {
            rowSums(m$W[, comp == l, drop = FALSE])
        },
        numeric(length(m$idx))
    )
    list(m = m, lev = lev, comp = comp, prob = prob)
}

## The change curve of the pair on the grid tg: its posterior mean, local
## false sign rate and probability of exceeding delta. md: the fit of
## .mashContrast().
.mjGrid <- function(Z, md, basis, gr, ngrid, delta, nthreads) {
    dpost <- md$posteriorMean
    ## local false sign rate of the centred change curve of the pair over
    ## the grid: d(t) = h(t)' d, h(t) = (phi(t) - mean phi) G^(-1/2)
    tg <- .grid(basis, ngrid)
    H <- sweep(.evalBasis(basis, tg), 2, gr$m) %*% gr$Ghi
    ## and the probability that it exceeds delta in size (Morris et al. 2008)
    lfsr <- exceed <- matrix(
        NA_real_,
        nrow(Z),
        length(tg),
        dimnames = list(rownames(Z), NULL)
    )
    lf <- .mixLfsr(md$Zu, md$Vu, md$U, md$W, H, delta, nthreads)
    lfsr[md$idx, ] <- lf$lfsr
    exceed[md$idx, ] <- lf$exceed
    dGrid <- dpost %*% t(H)
    list(tg = tg, lfsr = lfsr, exceed = exceed, dGrid = dGrid)
}

## More than two groups: the posterior probabilities of the patterns, in
## out$mash.
.mjPatterns <- function(out, m, pat, pats, glev, Z) {
    ## posterior probabilities of the patterns (all flat: the point mass)
    po <- c(0L, pat)[m$comp + 1L]
    plab <- c("all flat", vapply(pats, .patternLabel, "", glev = glev))
    pp <- matrix(
        NA_real_,
        nrow(Z),
        length(plab),
        dimnames = list(rownames(Z), plab)
    )
    pp[m$idx, ] <- vapply(
        seq_along(plab) - 1L,
        \(k) {
            rowSums(m$W[, po == k, drop = FALSE])
        },
        numeric(length(m$idx))
    )
    out$mash$patterns <- pp
    out$mash$patternPi <- tapply(
        m$pi,
        factor(po, seq_along(plab) - 1L, plab),
        sum
    )
    out
}

## The change curve (group B minus A) of every feature in L2-orthonormal
## coordinates, z = d G^(1/2), with its covariance (J x R x R), so that
## ||z|| is the L2 norm of the centred change curve.
## Equivalence p-values for a negligible curve of one group (coefficients
## i): H0 its centred L2 norm is at least that of a cosine of amplitude
## ampCutoff; NA where the group has no estimable curve
.flatP <- function(fit, basis, i, ampCutoff, nthreads) {
    Gh <- .centredGram(basis)$Gh
    .equivP(
        fit$coef[, i, drop = FALSE] %*% Gh,
        aperm(.sandwich(fit$vcov[, i, i, drop = FALSE], Gh), c(2, 3, 1)),
        ampCutoff^2 / 2,
        nthreads
    )
}

.diffCoords <- function(fit, basis, iA, iB) {
    gr <- .centredGram(basis)
    V <- fit$vcov
    d <- fit$coef[, iB, drop = FALSE] - fit$coef[, iA, drop = FALSE]
    Vd <- V[, iB, iB, drop = FALSE] +
        V[, iA, iA, drop = FALSE] -
        V[, iA, iB, drop = FALSE] -
        V[, iB, iA, drop = FALSE]
    list(gr = gr, d = d, Vd = Vd, Z = d %*% gr$Gh, Vz = .sandwich(Vd, gr$Gh))
}

## Scheffe band of the centred change curves (features x times): the Wald
## ellipsoid of the coefficients, r F(r, df) on the rank r of the centred
## basis (chi-square at df = Inf), projected on each time, so the band
## covers the whole curve at `level` and excludes zero somewhere only if
## the Wald F-test of the change (.waldTest, the same df) rejects at that
## level. d: features x K, Vd: features x K x K, df: the degrees of
## freedom of the variance in Vd, one value or one per feature (Inf: a
## known variance). With deriv > 0 the band is of the derivative of that
## order (the constant drops out of centring), on the rank of the
## derivative basis. type = "maxt": the critical value of the maximum
## over the grid of |change| / se instead (narrower), per feature by the
## tube formula of Sun and Loader (1994) for the standardised process on
## the unit sphere with length kappa: alpha = kappa / pi exp(-c^2 / 2),
## plus 2 (1 - Phi(c)) for an open curve (B-splines; periodic bases give
## a closed one). With finite df the process is a t-process (the Gaussian
## one over a root of chi-square / df, one draw per feature) and the tail
## is that of Liebl and Reimherr (2023, eq. 8), for two sides:
## kappa / pi (1 + c^2 / df)^(-df / 2) + 2 P(t_df > c); kappa does not
## depend on df. It is an upper bound, close at df = Inf and conservative
## at few df. Where the formula exceeds the Scheffe value the Scheffe
## value is used (one harmonic: a great circle, where the Scheffe value is
## exact and the two-sided formula gives twice its tail).
.changeBand <- function(
    basis,
    d,
    Vd,
    tg,
    level,
    deriv = 0L,
    type = "scheffe",
    df = Inf
) {
    gr <- .centredGram(basis)
    Bc <- if (deriv) {
        .evalBasis(basis, tg, deriv)
    } else {
        sweep(.evalBasis(basis, tg), 2, gr$m)
    }
    K <- ncol(Bc)
    ev <- eigen(gr$G, symmetric = TRUE, only.values = TRUE)$values
    r <- if (deriv) qr(Bc)$rank else sum(ev > 1e-10 * max(ev))
    f <- d %*% t(Bc)
    Vm <- matrix(Vd, nrow(d))
    se <- sqrt(pmax(Vm %*% t(.rowKron(Bc)), 0))
    df <- rep_len(df, nrow(d))
    inf <- is.infinite(df)
    crit <- sqrt(ifelse(
        inf,
        stats::qchisq(level, r),
        r * stats::qf(level, r, df)
    ))
    if (type == "maxt") {
        open <- !.periodic(basis)
        nxt <- if (open) seq_len(nrow(Bc))[-1] else c(seq_len(nrow(Bc))[-1], 1L)
        cur <- seq_along(nxt)
        ## angles between neighbouring standardised directions: the length of
        ## the curve on the unit sphere
        cosA <- (Vm %*%
            t(.rowKron(
                Bc[cur, , drop = FALSE],
                Bc[nxt, , drop = FALSE]
            ))) /
            (se[, cur, drop = FALSE] * se[, nxt, drop = FALSE])
        kappa <- rowSums(acos(pmin(pmax(cosA, -1), 1)), na.rm = TRUE)
        alpha <- 1 - level
        tail <- function(cc) {
            g <- ifelse(inf, exp(-cc^2 / 2), exp(-df / 2 * log1p(cc^2 / df)))
            kappa / pi * g + open * 2 * stats::pt(-cc, df)
        }
        lo <- stats::qt(1 - alpha / 2, df)
        hi <- crit
        for (it in seq_len(60)) {
            mid <- (lo + hi) / 2
            big <- (tail(mid) > alpha) %in% TRUE # NA df: an NA band
            lo[big] <- mid[big]
            hi[!big] <- mid[!big]
        }
        crit <- hi
    }
    w <- crit * se
    list(fit = f, lower = f - w, upper = f + w)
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

## The result of .mixFit() when no feature is usable: the point mass alone,
## and NA for every feature.
.mixNone <- function(Z, V) {
    R <- ncol(Z)
    list(
        lfdr = rep(NA_real_, nrow(Z)),
        pi = 1,
        posteriorMean = matrix(NA_real_, nrow(Z), R, dimnames = dimnames(Z)),
        W = matrix(0, 0L, 1L),
        idx = integer(0),
        comp = 0L,
        U = array(0, c(R, R, 1L)),
        Zu = Z[0L, , drop = FALSE],
        Vu = V[,, 0L, drop = FALSE]
    )
}

## The mash mixture fit with mashr's defaults (normalised prior
## covariances, sqrt(2) grid, point mass at zero with null-biased prior
## weight 10, mixture weights by mixsqp), but with likelihoods and
## posteriors computed in C++ for per-feature error covariances V. The
## null-biased prior (pseudo-count nullweight) is on the null set: the
## point mass and the components listed in null (mashr: the point mass
## only); with calibrate, the null weight is then raised to a
## conservative Bayes-factor bound (calibrate = FALSE reproduces mashr).
## Features whose effects or error covariance are unusable (non-finite,
## or not positive definite) get NA. prune: the number of components above
## which EM steps choose those that mixsqp fits.
.mixFit <- function(
    Z,
    V,
    Ulist,
    nullweight = 10,
    null = integer(0),
    calibrate = TRUE,
    nthreads = 1L,
    prune = 2000L,
    fitRows = NULL
) {
    J <- nrow(Z)
    R <- ncol(Z)
    S <- sqrt(.sliceDiag(V))
    ok <- rowSums(is.finite(Z)) == R & rowSums(is.finite(S)) == R
    if (!any(ok)) {
        return(.mixNone(Z, V))
    }
    Zo <- Z[ok, , drop = FALSE]
    So <- S[ok, , drop = FALSE]
    ## the grid of scales from rotation-invariant sizes (sums over the
    ## coordinates), so that a shift of the time origin leaves it unchanged.
    ## It covers every feature that gets a posterior, those outside the
    ## fit of the weights (fitRows) too
    s2 <- rowSums(So^2)
    z2 <- rowSums(Zo^2)
    gmin <- sqrt(min(s2) / R) / 10
    gmax <- if (all(z2 <= s2)) 8 * gmin else 2 * sqrt(max(z2 - s2))
    grid <- sqrt(2)^(-ceiling(log2(gmax / gmin) / log2(sqrt(2))):0) * gmax
    Ulist <- lapply(Ulist, \(u) u / max(diag(u)))
    U <- c(
        list(matrix(0, R, R)),
        unlist(
            lapply(grid^2, \(g) {
                lapply(Ulist, `*`, g)
            }),
            recursive = FALSE
        )
    )
    U <- array(unlist(U), c(R, R, length(U)))
    ## index into Ulist of every component (0: the point mass)
    comp <- c(0L, rep(seq_along(Ulist), length(grid)))
    Vo <- V[,, ok, drop = FALSE]
    if (length(comp) > prune) {
        ## more than two groups give thousands of components (375 covariances
        ## on a grid of 24 scales for four), and mixsqp's cost grows with
        ## their square (572 min for 31,000 features). EM steps (300) on an
        ## evenly spaced subset of 4000 features find the components that carry
        ## weight: the largest that hold 99.9% of it; mixsqp then fits those
        ## and the null set on all features. (A cut on each weight kept 4400 of
        ## 9001 on the 31,000 Nagano features, EM's slowly decaying tail.)
        ## The joint fit of three or more groups prunes at any size (prune =
        ## 0, #61): with 1,089 to 1,601 components, below 2,000, mixsqp took
        ## 98-99% of a fit (69 to 454 s); pruned to 81 to 330, the fits were
        ## 6 to 14 times faster, with the same categories and patterns.
        ## ponytail: a coarser grid or accelerated EM (SQUAREM) if this step
        ## binds.
        sub <- unique(round(
            seq(1, nrow(Zo), length.out = min(nrow(Zo), 4000L))
        ))
        l <- .mixLoglik(
            Zo[sub, , drop = FALSE],
            Vo[,, sub, drop = FALSE],
            U,
            nthreads
        )
        l <- exp(l - matrixStats::rowMaxs(l))
        l <- l[is.finite(rowSums(l)), , drop = FALSE]
        p <- rep(1 / ncol(l), ncol(l))
        for (it in seq_len(300L)) {
            w <- l * rep(p, each = nrow(l))
            p <- colMeans(w / rowSums(w))
        }
        o <- order(p, decreasing = TRUE)
        keep <- comp == 0L | comp %in% null
        keep[o[seq_len(which(cumsum(p[o]) >= 0.999)[1])]] <- TRUE
        U <- U[,, keep, drop = FALSE]
        comp <- comp[keep]
    }
    ll <- .mixLoglik(Zo, Vo, U, nthreads)
    mx <- matrixStats::rowMaxs(ll)
    ## the null component needs only V_j positive definite
    use <- is.finite(mx)
    lik <- exp(ll[use, , drop = FALSE] - mx[use])
    P <- ncol(lik)
    ## penalty (nullweight - 1) log(sum of the null weights) as one extra row
    isNull <- comp == 0L | comp %in% null
    ## fitRows (logical over the rows of Z, #139): the features that take
    ## part in fitting the weights; the others get their posterior under
    ## the weights of these. When none of them is left the weights cannot
    ## be learned without the others: all take part, and `noFit` says so.
    likAll <- lik
    noFit <- FALSE
    if (!is.null(fitRows)) {
        fr <- fitRows[which(ok)[use]]
        noFit <- !any(fr)
        if (!noFit) lik <- lik[fr, , drop = FALSE]
    }
    A <- rbind(as.numeric(isNull), lik)
    w <- c(nullweight - 1, rep(1, nrow(lik)))
    ## exact likelihood matrix: the truncated SVD only saves time with
    ## thousands of components
    pi <- mixsqp::mixsqp(
        A[w != 0, , drop = FALSE],
        w[w != 0],
        rep(1, P),
        control = list(
            verbose = FALSE,
            eps = 1e-6,
            numiter.em = 20,
            tol.svd = 0
        )
    )$x
    pi <- pi / sum(pi)
    if (calibrate) {
        ## conservative null weight from Bayes factors (Zhang, Carbonetto and
        ## Stephens 2026): under the null a Bayes factor has mean 1 whatever
        ## the prior, so the largest share of features whose sorted Bayes
        ## factors average below 1 bounds the null weight from below.
        ## Their Theorem 1: the bound is conservative for independent null
        ## features, as their number grows, whatever the prior on the
        ## alternative, with a buffer above zero; the buffer (their
        ## epsilon) is zero here. The theorem does not cover noise shared
        ## across features (a few samples' deviations), which pooling over
        ## features reads as an effect in many of them. That the bound
        ## holds the false calls down there is an empirical finding, on
        ## real null splits (vignette, "How strict is `compareFDR`?").
        ## The share counts the first feature whose Bayes factor brings
        ## the running mean to 1 (their Algorithm 1). A feature that
        ## differs alone among features without a difference is the last
        ## of the sorted ones: unless the mean reaches 1 before it, the
        ## null weight is 1 and its lfdr 1 whatever its Bayes factor
        ## (#204; ?compareCurves says so).
        ## Counting one feature fewer, (hit[1] - 1) / length(bf), calls
        ## such a feature and gave the same calls on 90 real null splits,
        ## but one more false call in two simulated reference fits (4 to
        ## 5 and 3 to 4), so it was not taken.
        p0 <- sum(pi[isNull])
        bf <- sort(
            drop(lik[, !isNull, drop = FALSE] %*% pi[!isNull]) /
                drop(lik[, isNull, drop = FALSE] %*% pi[isNull]) *
                p0 /
                (1 - p0)
        )
        hit <- which(cumsum(bf) / seq_along(bf) >= 1)
        pi0 <- if (length(hit)) hit[1] / length(bf) else 1
        if (pi0 > p0 && p0 < 1) {
            pi <- ifelse(isNull, pi * pi0 / p0, pi * (1 - pi0) / (1 - p0))
        }
    }
    lik <- likAll
    W <- lik * rep(pi, each = nrow(lik))
    sw <- rowSums(W)
    if (!all(sw > 0)) {
        ## a feature can lie far from every component that has weight, so
        ## that its likelihoods relative to its best component are all 0
        ## there and its row cannot be normalised (NaN, #204): a feature
        ## outside the fit (fitRows), or one so far out that its null
        ## likelihood underflows while the bound above has taken the
        ## weight from its best class. These rows are normalised on the
        ## log scale, among the components with weight
        bad <- which(!(sw > 0))
        on <- pi > 0
        lw <- ll[use, on, drop = FALSE][bad, , drop = FALSE] +
            rep(log(pi[on]), each = length(bad))
        W[bad, ] <- 0
        W[bad, on] <- exp(lw - matrixStats::rowMaxs(lw))
        sw[bad] <- rowSums(W[bad, , drop = FALSE])
    }
    W <- W / sw
    idx <- which(ok)[use]
    Zu <- Zo[use, , drop = FALSE]
    Vu <- Vo[,, use, drop = FALSE]
    lfdr <- rep(NA_real_, J)
    lfdr[idx] <- W[, 1]
    post <- matrix(NA_real_, J, R, dimnames = dimnames(Z))
    post[idx, ] <- .mixPosteriorMean(Zu, Vu, U, W, nthreads)
    out <- list(
        lfdr = lfdr,
        pi = pi,
        posteriorMean = post,
        W = W,
        idx = idx,
        comp = comp,
        U = U,
        Zu = Zu,
        Vu = Vu
    )
    if (noFit) {
        out$noFit <- TRUE
    }
    out
}
