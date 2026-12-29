#' Switch-like individuals: two states rather than continuous variation
#'
#' Tests, per feature, whether the individuals of a fit with random
#' individual curves fall into two states (an "on" and an "off" curve)
#' rather than varying continuously around their group's curve. It is the
#' analogue for curves of the switch-like genes of Aqil et al. (2025),
#' whose expression across individuals is bimodal, with a likelihood
#' ratio test in place of their dip test.
#'
#' Each individual's own curve `c_i` (`metadata(res)$random$coef`, in the
#' L2-orthonormal coordinates of the level and the basis) has the known
#' noise covariance `V_i = s2 * cov_i` of its fit. Under the null
#' hypothesis, the model of [compareCurves()],
#' \eqn{c_i \sim N(\mu_g, a \Sigma_0 + V_i)}{c_i ~ N(mu_g, a Sigma0 + V_i)}
#' with the group curve `mu_g`, the shape `Sigma0` shared by all features
#' and a scale `a` per feature. In both models the scale of an individual
#' is `a` (or `a1`) times the variance factor of its group in the fit
#' (`metadata(res)$random$groupFactors`), as in [compareCurves()]. Under
#' the alternative the individuals are
#' in one of two states, the same in all groups:
#' \eqn{c_i \sim \pi N(\mu_g + d_1, a_1 \Sigma_0 + V_i) + (1 - \pi)
#' N(\mu_g + d_2, a_1 \Sigma_0 + V_i)}{c_i ~ pi N(mu_g + d1, a1 Sigma0 +
#' V_i) + (1 - pi) N(mu_g + d2, a1 Sigma0 + V_i)}, with
#' \eqn{\pi d_1 + (1 - \pi) d_2 = 0}{pi d1 + (1 - pi) d2 = 0}: the state
#' difference `d2 - d1` is shared by the groups, and `a1` is the spread
#' within a state. Both models are fitted by maximum likelihood, with the
#' scales `a` and `a1` free: a fixed scale (the moderated `tau2` of the
#' fit) that is too small lets the second state absorb the excess spread.
#' The alternative is fitted by EM (McLachlan and Peel 2000), with the
#' exact noise covariance of each individual, from three starts (splits
#' of the individuals by two-means and at the median along the first
#' principal direction of their deviations from the group curves, and by
#' two-means of their levels); the mixing proportion is kept within
#' `[2 / n, 1 - 2 / n]` for `n` individuals.
#'
#' The likelihood ratio statistic `lrt = 2 (l1 - l0)` has no chi-squared
#' limit (the null is on the boundary of the alternative), so it is
#' calibrated by a parametric bootstrap from the fitted null (McLachlan
#' 1987): `B` data sets per feature are simulated from its own null fit
#' (its group curves, scale and noise covariances, the same individuals)
#' and refitted the same way. To give p-values finer than `1 / (B + 1)`,
#' the null statistics are pooled over features of similar reliability,
#' the median over individuals of `tr(tau2 Sigma0) / tr(V_i)` (with
#' `tau2` times the factor of the individual's group), in up to
#' ten bins of equal size (at least 50 features each). The p-value is
#' `(1 + #{null >= lrt}) / (1 + #null)` within the bin, and `qSwitch`
#' its Storey q-value.
#'
#' Switch features inflate the shape of the fit: their state difference
#' adds to the spread of their individuals, in its own direction, and the
#' null features then look two-state in the directions it lacks. So the
#' test runs twice. A first pass with the shape of the fit (and at most
#' five bootstrap data sets per feature) flags the features with a
#' q-value below 0.1. The shape is then estimated as in the fit (the
#' trimmed mean over features of the moments of the individual curves,
#' Jackson et al. 2010), but with the moments of the flagged features
#' taken within their two states, around the state curves and weighted by
#' the posterior memberships. Under the alternative this is the spread
#' the shape describes. The second pass, with this shape, gives the
#' results. Without flagged features the shape is that of the fit.
#'
#' The "on" state is the one with the higher level when the state
#' difference is mainly in level (the absolute level difference at least
#' the L2 norm of the difference in shape), else the one with the larger
#' amplitude: an "off" individual has lost (or damped) the rhythm.
#'
#' Only features with `tau2 > 0` and at least `minIndividuals` individuals
#' with their own curve are tested; the others are `NA`, as is a feature
#' without observations in one of the groups (the state curves are at the
#' mean of the group curves). A single outlying
#' individual can make a state of its own: check `piOn` and the posterior
#' memberships. The shape is shared by all features, so a feature whose
#' individuals vary in a very different shape (e.g. in level only) can
#' look like two states.
#'
#' @param res Output of [compareCurves()] with `individual`.
#' @param B Number of bootstrap data sets per feature.
#' @param minIndividuals Minimum number of individuals with their own
#'     curve. Below the default of 8 the bootstrap calibration of the
#'     test is uncertain, and a warning says so.
#' @param BPPARAM A [BiocParallel::BiocParallelParam]; blocks of features
#'     are processed in parallel. The bootstrap draws from BiocParallel's
#'     random number streams, which [set.seed()] does not reach: for
#'     p-values that can be reproduced, and that do not depend on the
#'     backend or the number of workers, set its `RNGseed`, e.g.
#'     `SerialParam(RNGseed = 1)`.
#'
#' @return A `DataFrame` with a row per feature of `res`: `pSwitch`,
#'     `qSwitch`, `lrt`, `nIndividuals` (with their own curve), `piOn` (the
#'     mean posterior probability of the "on" state), and summaries of the
#'     two state curves at the mean of the group curves: `levelDiff` (time
#'     mean, on minus off), `ampOn`, `ampOff`, `peakOn`, `peakOff` and
#'     `l2` (L2 norm of the difference in shape), on 48 grid points (laid
#'     out as `ngrid` of [compareCurves()]). `metadata()` holds
#'     `posteriorOn`, the posterior probability that each individual is
#'     "on" (features x individuals), `bin`, the reliability bin of each
#'     feature, `B`, `Sigma0`, the shape used, and `flagged`, the
#'     features flagged in the first pass.
#'
#' @references Aqil A, et al. (2025). Switch-like gene expression
#'     modulates disease risk. Nat Commun 16:5323.
#'     doi:10.1038/s41467-025-60513-x
#'
#'     Jackson D, White IR, Thompson SG (2010). Extending DerSimonian and
#'     Laird's methodology to perform multivariate random effects
#'     meta-analyses. Stat Med 29:1282-1297.
#'
#'     McLachlan GJ (1987). On bootstrapping the likelihood ratio test
#'     statistic for the number of components in a normal mixture. Appl
#'     Stat 36:318-324.
#'
#'     McLachlan GJ, Peel D (2000). Finite Mixture Models. Wiley.
#'
#' @examples
#' set.seed(1)
#' se <- simulateCurves(100, nRep = 4, individualSD = 0.3)
#' res <- compareCurves(se, individual = "individual", method = "test")
#' sw <- switchIndividuals(res,
#'     B = 5, BPPARAM = BiocParallel::SerialParam(RNGseed = 1)
#' )
#' head(sw)
#'
#' @export
switchIndividuals <- function(
    res,
    B = 20L,
    minIndividuals = 8L,
    BPPARAM = BiocParallel::SerialParam()
) {
    .wholeResult(res)
    md <- S4Vectors::metadata(res)
    rd <- md$random
    if (is.null(rd$tau2) || is.null(rd$cov)) {
        stop(
            "needs a fit of compareCurves(individual = ) with random individual curves"
        )
    }
    if (identical(rd$effect, "level")) {
        stop(
            "needs random individual curves, not a random level (individualEffect = \"curve\")"
        )
    }
    ## 8: the default
    if (minIndividuals < 8L) {
        warning(
            "'minIndividuals' is below the default of 8: with so few ",
            "individuals the bootstrap calibration of the test is uncertain"
        )
    }
    J <- dim(rd$coef)[1]
    I <- dim(rd$coef)[2]
    m <- dim(rd$coef)[3]
    G <- max(rd$group)
    nI <- rowSums(rd$ok)
    ## a feature without a curve in a group that has curves in others (no
    ## observations there) is left out: the state curves are at the mean
    ## of the group curves. Until #202 its tau2 was NA
    nG <- rowsum(t(rd$ok) + 0, rd$group)
    allG <- colSums(nG == 0 & rowSums(nG) > 0) == 0
    test <- which(
        rd$tau2 > 0 & is.finite(rd$s2) & nI >= minIndividuals & allG
    )
    out <- S4Vectors::DataFrame(
        pSwitch = NA_real_,
        qSwitch = NA_real_,
        lrt = NA_real_,
        nIndividuals = nI,
        piOn = NA_real_,
        levelDiff = NA_real_,
        ampOn = NA_real_,
        ampOff = NA_real_,
        peakOn = NA_real_,
        peakOff = NA_real_,
        l2 = NA_real_,
        row.names = rownames(res)
    )
    post <- matrix(
        NA_real_,
        J,
        I,
        dimnames = list(rownames(res), levels(md$individual))
    )
    bin <- rep(NA_integer_, J)
    if (!length(test)) {
        S4Vectors::metadata(out) <- list(
            posteriorOn = post,
            bin = bin,
            B = B,
            Sigma0 = rd$Sigma0,
            flagged = character(0)
        )
        return(out)
    }
    ## a first pass with the shape of the fit flags switch-like features;
    ## the shape is then re-estimated with their within-state deviations
    pass <- .switchRun(rd, test, rd$Sigma0, min(B, 5L), BPPARAM)
    flag <- test[(.qvalue(pass$p) < 0.1) %in% TRUE]
    S0 <- if (length(flag)) .switchShape(rd, test, pass, flag) else rd$Sigma0
    if (length(flag) || B > 5L) {
        pass <- .switchRun(rd, test, S0, B, BPPARAM)
    }
    fits <- pass$fits
    L <- pass$L
    bt <- pass$bin
    out$lrt[test] <- pass$lrt
    out$pSwitch[test] <- pass$p
    out$qSwitch <- as.vector(.qvalue(out$pSwitch))
    bin[test] <- bt
    ## state curves at the mean of the group curves, back in coordinates D
    h1 <- lapply(
        c("beta", "delta", "r"),
        \(v) do.call(rbind, lapply(fits, \(f) f$h1[[v]]))
    )
    names(h1) <- c("beta", "delta", "r")
    c1 <- matrix(h1$beta, length(test)) %*%
        (diag(G) %x% t(L)) %*%
        (rep(1, G) %x% diag(m)) /
        G
    dd <- h1$delta %*% t(L)
    c2 <- c1 + dd
    gr <- .centredGram(md$basis)
    lev <- function(cc) {
        cc[, 1] + drop(cc[, -1, drop = FALSE] %*% gr$Ghi %*% gr$m)
    }
    e <- .curveEffects(
        md$basis,
        c1[, -1, drop = FALSE] %*% gr$Ghi,
        c2[, -1, drop = FALSE] %*% gr$Ghi,
        48L
    )
    dL <- lev(c2) - lev(c1)
    on2 <- ifelse(
        abs(dL) >= sqrt(rowSums(dd[, -1, drop = FALSE]^2)),
        dL > 0,
        e$ampB > e$ampA
    )
    on2[is.na(on2)] <- TRUE
    r <- h1$r
    r[!on2, ] <- 1 - r[!on2, ]
    r[!rd$ok[test, , drop = FALSE]] <- NA
    post[test, ] <- r
    out$piOn[test] <- rowMeans(r, na.rm = TRUE)
    out$levelDiff[test] <- ifelse(on2, dL, -dL)
    out$ampOn[test] <- ifelse(on2, e$ampB, e$ampA)
    out$ampOff[test] <- ifelse(on2, e$ampA, e$ampB)
    out$peakOn[test] <- ifelse(on2, e$peakB, e$peakA)
    out$peakOff[test] <- ifelse(on2, e$peakA, e$peakB)
    out$l2[test] <- e$l2
    S4Vectors::metadata(out) <- list(
        posteriorOn = post,
        bin = bin,
        B = B,
        Sigma0 = S0,
        flagged = rownames(res)[flag]
    )
    out
}

## The test of features test with the shape S0: the fits, the observed
## and bootstrap statistics, p-values pooled within reliability bins.
.switchRun <- function(rd, test, S0, B, BPPARAM) {
    m <- dim(rd$coef)[3]
    G <- max(rd$group)
    ## whitened by Sigma0 = L L' (L lower triangular): the first coordinate
    ## is the level, scaled
    L <- t(chol(S0))
    Li <- solve(L)
    f <- .switchFactors(rd)
    blocks <- split(test, ceiling(seq_along(test) / 500))
    ## a worker is sent the fits of its blocks only; each block draws from
    ## its own BiocParallel stream (RNGseed of BPPARAM)
    items <- lapply(unname(blocks), \(j) {
        list(
            coef = rd$coef[j, , , drop = FALSE],
            cov = rd$cov[j, , , , drop = FALSE],
            s2 = rd$s2[j],
            ok = rd$ok[j, , drop = FALSE]
        )
    })
    fits <- BiocParallel::bplapply(
        items,
        .switchBlock,
        group = rd$group,
        Li = Li,
        B = B,
        G = G,
        f = f,
        BPPARAM = BPPARAM
    )
    lrt <- unlist(lapply(fits, `[[`, "lrt"))
    null <- do.call(rbind, lapply(fits, `[[`, "null"))
    ## pooled null within bins of reliability tr(T) / tr(V_i)
    trV <- rd$s2[test] *
        Reduce(
            `+`,
            lapply(
                seq_len(m),
                \(l) matrix(rd$cov[test, , l, l], length(test))
            )
        )
    trV[!rd$ok[test, , drop = FALSE]] <- NA
    ## the scale of an individual: tau2 times the factor of its group
    rel <- apply(
        rd$tau2[test] * sum(diag(S0)) * rep(f, each = length(test)) / trV,
        1,
        stats::median,
        na.rm = TRUE
    )
    nb <- max(1L, min(10L, length(test) %/% 50L))
    bt <- if (nb > 1L) {
        findInterval(
            rel,
            stats::quantile(rel, seq_len(nb - 1) / nb),
            left.open = TRUE
        ) +
            1L
    } else {
        rep(1L, length(test))
    }
    p <- numeric(length(test))
    for (k in unique(bt)) {
        s <- sort(null[bt == k, ])
        p[bt == k] <- (1 +
            length(s) -
            findInterval(lrt[bt == k], s, left.open = TRUE)) /
            (1 + length(s))
    }
    list(fits = fits, lrt = lrt, p = p, bin = bt, L = L)
}

## The worker of .switchRun() for a block of features (rd: their coef,
## cov, s2 and ok): the observed fit and B bootstrap statistics from the
## fitted null, with the same individuals. A top-level function, so that a
## worker is not sent the calling frame. f: the variance factor of each
## individual.
.switchBlock <- function(rd, group, Li, B, G, f = rep(1, length(group))) {
    J <- length(rd$s2)
    d <- .switchData(rd, seq_len(J), Li, f)
    obs <- .switchFit(d$y, d, group, G)
    null <- vapply(
        seq_len(B),
        \(k) {
            .switchFit(.switchDraw(obs$h0, d), d, group, G)$lrt
        },
        numeric(J)
    )
    c(obs, list(null = matrix(null, J)))
}

## The shape Sigma0 as in the fit (the 10% trimmed mean over features of
## the moments Sigma-hat_j / s2_j, made positive definite and of trace
## m), with the moment of each flagged feature taken within its two
## states (posterior weights of the first pass, deviations from the state
## curves) instead of around the group curves. pass: the first pass over
## the features test, with the shape L L'.
.switchShape <- function(rd, test, pass, flag) {
    I <- dim(rd$coef)[2]
    m <- dim(rd$coef)[3]
    G <- max(rd$group)
    ## within the states, whitened: (1 - r) e1 e1' + r e2 e2' less the
    ## noise, on n - G - 1 degrees of freedom
    L <- pass$L
    Li <- solve(L)
    f <- match(flag, test)
    h1 <- lapply(c("beta", "delta", "r"), \(v) {
        do.call(rbind, lapply(pass$fits, \(x) x$h1[[v]]))[f, , drop = FALSE]
    })
    d <- .switchData(rd, flag, Li, .switchFactors(rd))
    Jf <- length(flag)
    gN <- rep(rd$group, each = Jf)
    nu <- matrix(0, Jf * I, m)
    for (g in seq_len(G)) {
        nu[gN == g, ] <-
            h1[[1]][d$jN[gN == g], (g - 1L) * m + seq_len(m), drop = FALSE]
    }
    e1 <- d$y - nu
    e2 <- e1 - h1[[2]][d$jN, , drop = FALSE]
    r <- c(h1[[3]])
    Vw <- (matrix(rd$cov[flag, , , , drop = FALSE], Jf * I) * rd$s2[flag]) %*%
        t(Li %x% Li)
    n <- rowSums(rd$ok[flag, , drop = FALSE])
    Sw <- (1 - r) *
        .rowKron(e1) +
        r * .rowKron(e2) -
        (1 - (G + 1) / n[d$jN]) * Vw
    Sw[d$w == 0, ] <- 0
    M1 <- rowsum(Sw, d$jN, reorder = TRUE) / (n - G - 1)
    ## the other features keep the moment of the fit, around the group curves
    .shapeSigma0(
        rd$coef,
        rd$cov,
        rd$ok,
        rd$group,
        G,
        rd$s2,
        flag,
        M1 %*% t(L %x% L) / rd$s2[flag]
    )$S0
}

## The data of features j, whitened by Sigma0 = L L' and rotated per
## individual to the eigenvectors of its whitened noise covariance
## L^-1 V_i L^-T = U_i diag(v_i) U_i'. Rows are (feature, individual),
## feature fastest; U is rows x m^2 (column p + (l - 1) m: coordinate p of
## eigenvector l). Individuals without their own curve get weight 0. f:
## the variance factor of each individual (that of its group), per row.
.switchData <- function(rd, j, Li, f = rep(1, dim(rd$coef)[2])) {
    J <- length(j)
    I <- dim(rd$coef)[2]
    m <- dim(rd$coef)[3]
    N <- J * I
    y <- matrix(rd$coef[j, , , drop = FALSE], N) %*% t(Li)
    V <- matrix(rd$cov[j, , , , drop = FALSE], N) * rd$s2[j]
    w <- c(rd$ok[j, , drop = FALSE]) * 1
    U <- matrix(diag(m), N, m * m, byrow = TRUE)
    v <- matrix(1, N, m)
    for (k in which(w > 0)) {
        e <- eigen(Li %*% matrix(V[k, ], m) %*% t(Li), symmetric = TRUE)
        U[k, ] <- e$vectors
        v[k, ] <- pmax(e$values, 1e-12 * max(e$values))
    }
    list(
        y = y,
        U = U,
        v = v,
        w = w,
        jN = rep(seq_len(J), I),
        J = J,
        I = I,
        m = m,
        f = rep(f, each = J)
    )
}

## The variance factor of each individual: that of its group in the fit
## (metadata(res)$random$groupFactors), 1 in a fit without factors.
.switchFactors <- function(rd) {
    if (is.null(rd$groupFactors)) {
        return(rep(1, length(rd$group)))
    }
    unname(rd$groupFactors)[rd$group]
}

## U_i' x (rows x m): x in the eigen coordinates of each row
.switchProj <- function(U, x, m) {
    vapply(
        seq_len(m),
        \(l) rowSums(U[, (l - 1) * m + seq_len(m), drop = FALSE] * x),
        numeric(nrow(x))
    )
}

## A null data set: mean plus N(0, a f I) plus N(0, U diag(v) U')
.switchDraw <- function(h0, d) {
    N <- nrow(d$y)
    m <- d$m
    e <- matrix(stats::rnorm(N * m), N) * sqrt(d$v)
    h0$nu +
        matrix(stats::rnorm(N * m), N) * sqrt(h0$a[d$jN] * d$f) +
        vapply(
            seq_len(m),
            \(p) rowSums(d$U[, p + (seq_len(m) - 1) * m, drop = FALSE] * e),
            numeric(N)
        )
}

## Fits of the null (one state) and the alternative (two states, three
## starts) to data y of the features in d; lrt = 2 (l1 - l0) >= 0.
.switchFit <- function(y, d, gi, G) {
    h0 <- .switchEM(y, d, gi, G)
    ## starts: splits along the first principal direction of the
    ## deviations from the group curves, and by level
    e <- (y - h0$nu) * d$w
    S <- rowsum(.rowKron(e), d$jN, reorder = TRUE)
    pc <- matrix(1, d$J, d$m)
    for (k in 1:30) {
        pc <- vapply(
            seq_len(d$m),
            \(p) rowSums(S[, (p - 1) * d$m + seq_len(d$m), drop = FALSE] * pc),
            numeric(d$J)
        )
        pc <- pc / sqrt(rowSums(pc^2))
    }
    sc <- matrix(rowSums(e * pc[d$jN, , drop = FALSE]), d$J)
    lv <- matrix(e[, 1], d$J)
    sc[d$w == 0] <- lv[d$w == 0] <- NA
    starts <- list(
        .split2(sc),
        sc > apply(sc, 1, stats::median, na.rm = TRUE),
        .split2(lv)
    )
    best <- NULL
    for (s in starts) {
        f <- .switchEM(y, d, gi, G, r = c(s %in% TRUE) * 1, a = h0$a)
        if (is.null(best)) {
            best <- f
        } else {
            b <- f$ll > best$ll
            best$ll[b] <- f$ll[b]
            best$beta[b, ] <- f$beta[b, ]
            best$delta[b, ] <- f$delta[b, ]
            best$r[b, ] <- f$r[b, ]
        }
    }
    list(lrt = pmax(2 * (best$ll - h0$ll), 0), h0 = h0, h1 = best)
}

## Rows (features) of the score matrix S split in two by two-means (the
## split of the sorted scores with the largest between sum of squares, at
## least two on each side): TRUE above the split. NA: not used.
.split2 <- function(S, minSize = 2L) {
    J <- nrow(S)
    I <- ncol(S)
    ## every row sorted, NA last: one order() by row and then by score
    ss <- matrix(S[order(row(S), S, na.last = TRUE)], J, byrow = TRUE)
    n <- rowSums(!is.na(S))
    ## the loop stays: cumsum() adds in long double where there is one
    ## (x86-64), matrixStats::rowCumsums() in double
    cs <- t(apply(replace(ss, is.na(ss), 0), 1, cumsum))
    if (J == 1L) {
        cs <- matrix(cs, 1L)
    }
    k <- matrix(seq_len(I), J, I, byrow = TRUE)
    bss <- (cs / k - (cs[, I] - cs) / (n - k))^2 * k * (n - k) / n
    bss[!(k >= minSize & k <= n - minSize) | !is.finite(bss)] <- -Inf
    S > ss[cbind(seq_len(J), max.col(bss, ties.method = "first"))]
}

## EM for the group curves beta_g, the state difference delta (state 2
## minus state 1), the scale a (Fisher scoring; an individual has the
## variance a times its factor d$f) and the mixing proportion,
## from initial responsibilities r of state 2; r = NULL fits the null.
## nu: the fitted mean (null) of each row. In rounds of 10 iterations,
## each on the features not yet converged (EM is continued exactly from
## r and a).
.switchEM <- function(
    y,
    d,
    gi,
    G,
    r = NULL,
    a = NULL,
    maxit = 200L,
    tol = 1e-6
) {
    mix <- !is.null(r)
    if (!mix) {
        r <- rep(0, nrow(y))
    }
    if (is.null(a)) {
        a <- rep(stats::median(d$v), d$J)
    }
    act <- seq_len(d$J)
    out <- NULL
    it <- 0L
    while (length(act) && it < maxit) {
        rows <- which(d$jN %in% act)
        ds <- list(
            U = d$U[rows, , drop = FALSE],
            v = d$v[rows, , drop = FALSE],
            w = d$w[rows],
            jN = match(d$jN[rows], act),
            J = length(act),
            m = d$m,
            f = d$f[rows]
        )
        f <- .switchSteps(
            y[rows, , drop = FALSE],
            ds,
            gi,
            G,
            r[rows],
            a[act],
            mix,
            10L,
            tol
        )
        if (is.null(out)) {
            out <- f
        } else {
            for (v in c("ll", "a", "pi")) {
                out[[v]][act] <- f[[v]]
            }
            for (v in c("beta", "delta")) {
                out[[v]][act, ] <- f[[v]]
            }
            out$nu[rows, ] <- f$nu
        }
        r[rows] <- f$r
        a[act] <- f$a
        act <- act[!f$conv]
        it <- it + 10L
    }
    out$r <- matrix(r, d$J)
    out
}

## k EM iterations on the features in d; conv: the last change of the
## log-likelihood is below tol (relative)
.switchSteps <- function(y, d, gi, G, r, a, mix, k, tol) {
    m <- d$m
    J <- d$J
    w <- d$w
    jN <- d$jN
    gN <- rep(gi, each = J)
    n <- as.vector(rowsum(w, jN, reorder = TRUE))
    q <- (G + 1L) * m
    blk <- function(g) (g - 1L) * m + seq_len(m)
    ll <- rep(-Inf, J)
    pr <- pmin(
        pmax(as.vector(rowsum(w * r, jN, reorder = TRUE)) / n, 2 / n),
        1 - 2 / n
    )
    f <- d$f
    for (it in seq_len(k)) {
        ## M-step: beta_g and delta by weighted least squares
        h <- 1 / (a[jN] * f + d$v)
        Uh <- d$U * h[, rep(seq_len(m), each = m)]
        P <- vapply(
            seq_len(m * m),
            \(c) {
                p <- (c - 1L) %% m + 1L
                s <- (c - 1L) %/% m + 1L
                rowSums(
                    Uh[, p + (seq_len(m) - 1L) * m, drop = FALSE] *
                        d$U[, s + (seq_len(m) - 1L) * m, drop = FALSE]
                )
            },
            numeric(nrow(y))
        )
        Py <- vapply(
            seq_len(m),
            \(p) rowSums(P[, (p - 1L) * m + seq_len(m), drop = FALSE] * y),
            numeric(nrow(y))
        )
        A <- array(0, c(J, q, q))
        b <- matrix(0, J, q)
        RD <- 0
        for (g in seq_len(G)) {
            ig <- gN == g
            Sg <- rowsum(w[ig] * P[ig, , drop = FALSE], jN[ig], reorder = TRUE)
            Rg <- rowsum(
                (w * r)[ig] * P[ig, , drop = FALSE],
                jN[ig],
                reorder = TRUE
            )
            A[, blk(g), blk(g)] <- Sg
            A[, blk(g), blk(G + 1L)] <- Rg
            A[, blk(G + 1L), blk(g)] <- Rg
            RD <- RD + Rg
            b[, blk(g)] <- rowsum(
                w[ig] * Py[ig, , drop = FALSE],
                jN[ig],
                reorder = TRUE
            )
            b[, blk(G + 1L)] <- b[, blk(G + 1L)] +
                rowsum(
                    (w * r)[ig] * Py[ig, , drop = FALSE],
                    jN[ig],
                    reorder = TRUE
                )
        }
        A[, blk(G + 1L), blk(G + 1L)] <- RD
        ## a small ridge: a group or state without individuals has no curve
        rg <- 1e-8 *
            pmax(do.call(pmax, lapply(seq_len(q), \(k) A[, k, k])), 1e-8)
        for (k in seq_len(q)) {
            A[, k, k] <- A[, k, k] + rg
        }
        Ai <- .cholInverse(aperm(A, c(2, 3, 1)))
        th <- matrix(
            vapply(
                seq_len(q),
                \(k) colSums(matrix(Ai[k, , ], q) * t(b)),
                numeric(J)
            ),
            J
        )
        beta <- th[, seq_len(G * m), drop = FALSE]
        delta <- if (mix) th[, blk(G + 1L), drop = FALSE] else matrix(0, J, m)
        nu <- do.call(
            rbind,
            lapply(seq_along(gi), \(i) beta[, blk(gi[i]), drop = FALSE])
        )
        w0 <- .switchProj(d$U, y - nu, m)
        w1 <- w0 - .switchProj(d$U, delta[jN, , drop = FALSE], m)
        S2 <- (1 - r) * w0^2 + r * w1^2
        ## the scale: two Fisher scoring steps
        for (k in 1:2) {
            h <- 1 / (a[jN] * f + d$v)
            a <- pmax(
                a +
                    as.vector(
                        rowsum(
                            w * f * rowSums(S2 * h^2 - h),
                            jN,
                            reorder = TRUE
                        )
                    ) /
                        as.vector(
                            rowsum(w * f^2 * rowSums(h^2), jN, reorder = TRUE)
                        ),
                0
            )
        }
        ## E-step
        h <- 1 / (a[jN] * f + d$v)
        l0 <- -0.5 * rowSums(w0^2 * h - log(h))
        if (mix) {
            l1 <- -0.5 * rowSums(w1^2 * h - log(h))
            x0 <- log(1 - pr[jN]) + l0
            x1 <- log(pr[jN]) + l1
            mx <- pmax(x0, x1)
            li <- mx + log(exp(x0 - mx) + exp(x1 - mx))
            r <- exp(x1 - li)
            pr <- pmin(
                pmax(as.vector(rowsum(w * r, jN, reorder = TRUE)) / n, 2 / n),
                1 - 2 / n
            )
        } else {
            li <- l0
        }
        llNew <- as.vector(rowsum(w * li, jN, reorder = TRUE))
        conv <- abs(llNew - ll) < tol * (1 + abs(llNew))
        ll <- llNew
        if (all(conv)) break
    }
    list(
        ll = ll,
        a = a,
        beta = beta,
        delta = delta,
        nu = nu,
        r = r,
        pi = pr,
        conv = conv
    )
}
