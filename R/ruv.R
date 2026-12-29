## Removal of unwanted variation from replicate sets (RUVs; Risso et al.
## 2014), natively. Replicates in the same time x group (x batch) cell
## differ only by noise, so the differences within cells hold no rhythm
## and no group effect: their leading factors are the deviations that a
## few samples share across many features (RNA quality, harvest), which
## would otherwise be read as small effects in many features. As in RUVs,
## every sample's centred profile is projected on the factor loadings and
## these scores W enter the design as covariates. Their cell-mean part
## matters: a factor such as the harvest of a time point also shifts the
## cell means, by chance differently in the groups. Scores kept within
## cells (an earlier version) removed the factor's variance from the
## noise but left its cell-mean part in the curves, which at K = 2 gave
## up to 885 false DiffR in a real-data null split (1 with these scores)
## and a true FDR of 0.27-0.44 with an injected harvest factor (0.01-0.02).
##
## L: features x samples, log scale (no NA); cell: replicate-set id per
## sample; X: the design without W. The number of factors is chosen by
## parallel analysis (Buja and Eyuboglu 1992) of the within-cell residuals
## of the standardised features: factor j is kept while its eigenvalue
## exceeds the 95% quantile of the j-th eigenvalue after permuting each
## feature's residuals within each cell independently (exchangeable under
## no shared factor; unlike sign flips it also breaks a factor carried by
## a single library), at most `kmax`, leaving residual degrees of freedom.
.ruvFactors <- function(L, cell, X, k = "auto", kmax = 5L, nperm = 50L) {
    none <- function(why) structure(matrix(0, ncol(L), 0), k = 0L, why = why)
    if (identical(k, 0L) || identical(k, 0)) {
        return(none("ruv = FALSE"))
    }
    ## permutations and the gap statistic draw from the user's random
    ## number stream (set.seed() for reproducible factor counts)
    cell <- factor(cell)
    rep <- cell %in% names(which(table(cell) >= 2))
    dfRes <- sum(rep) - nlevels(droplevels(cell[rep]))
    kmax <- min(kmax, ncol(L) - ncol(X) - 2L, dfRes - 1L)
    if (kmax < 1) {
        return(none("too few replicates or degrees of freedom"))
    }
    Lc <- L - rowMeans(L)
    cr <- droplevels(cell[rep])
    M <- t(rowsum(t(Lc[, rep, drop = FALSE]), cr)) /
        rep(tabulate(cr), each = nrow(L))
    R <- Lc[, rep, drop = FALSE] - M[, cr, drop = FALSE]
    s <- sqrt(rowSums(R^2) / dfRes)
    ok <- s > 0
    R <- R[ok, , drop = FALSE]
    ## no more factors than features that vary within the replicate sets
    ## (#198: two factors from one feature stopped in solve())
    kmax <- min(kmax, nrow(R))
    if (kmax < 1) {
        return(none("no feature varies within the replicate sets"))
    }
    if (identical(k, "auto")) {
        k <- .ruvNumber(R, s, ok, cr, kmax, nperm)
    }
    k <- min(as.integer(k), kmax)
    if (k < 1) {
        return(none("no shared factor"))
    }
    ## loadings from the within-cell residuals (R = U D V': R U = V D), then
    ## every sample's centred profile projected on them, standardised
    e <- eigen(crossprod(R), symmetric = TRUE)
    A <- R %*% e$vectors[, seq_len(k), drop = FALSE]
    W <- scale(crossprod(Lc, A) %*% solve(crossprod(A)))
    attributes(W) <- list(
        dim = dim(W),
        dimnames = list(NULL, paste0("ruvW", seq_len(k)))
    )
    overlap <- .ruvOverlap(W, X)
    clusters <- .ruvClusters(W)
    structure(W, k = k, clusters = clusters, overlap = overlap)
}

## The number of factors of .ruvFactors() by parallel analysis. R: the
## within-cell residuals of the features `ok`, s: the residual scale of
## every feature, cr: the cell of each sample of R.
.ruvNumber <- function(R, s, ok, cr, kmax, nperm) {
    Z <- R / s[ok]
    ev <- eigen(crossprod(Z), symmetric = TRUE, only.values = TRUE)$values
    J <- nrow(Z)
    cols <- split(seq_len(ncol(Z)), cr)
    ## all orders of small cells, drawn per feature (fast); larger cells by
    ## sorting random keys within each feature
    perms <- lapply(lengths(cols), \(r) if (r <= 5) .allPerms(r))
    null <- vapply(
        seq_len(nperm),
        \(b) {
            for (i in seq_along(cols)) {
                idx <- cols[[i]]
                r <- length(idx)
                o <- if (!is.null(perms[[i]])) {
                    perms[[i]][
                        sample.int(nrow(perms[[i]]), J, TRUE),
                        ,
                        drop = FALSE
                    ]
                } else {
                    matrix(
                        rep(seq_len(r), each = J)[
                            order(rep(seq_len(J), r), stats::runif(J * r))
                        ],
                        J,
                        byrow = TRUE
                    )
                }
                Z[, idx] <- matrix(
                    Z[, idx][cbind(rep(seq_len(J), r), as.vector(o))],
                    J
                )
            }
            eigen(
                crossprod(Z),
                symmetric = TRUE,
                only.values = TRUE
            )$values[seq_len(kmax)]
        },
        numeric(kmax)
    )
    above <- ev[seq_len(kmax)] >
        apply(matrix(null, kmax), 1, stats::quantile, 0.95)
    k <- if (all(above)) kmax else which(!above)[1] - 1L
    k
}

## The overlap of the factor scores W with the design X, with a warning
## for a factor that lines up with it.
.ruvOverlap <- function(W, X) {
    ## overlap with the design: R^2 of each factor's scores on X and its
    ## F-test; by chance R^2 is about (ncol(X) - 1) / (n - 1)
    q <- qr(X)
    r2 <- 1 - colSums(qr.resid(q, W)^2) / colSums(W^2)
    d1 <- q$rank - 1L
    d2 <- nrow(W) - q$rank
    p <- stats::pf(r2 / d1 / ((1 - r2) / d2), d1, d2, lower.tail = FALSE)
    overlap <- data.frame(
        factor = colnames(W),
        r2 = r2,
        p = p,
        row.names = NULL
    )
    for (j in which(p < 0.01)) {
        warning(
            sprintf(
                "RUV factor %s lines up with the design (R^2 %.2f, chance about %.2f, p = %.2g): it may carry biology or a batch confounded with time; compare with ruv = FALSE",
                colnames(W)[j],
                r2[j],
                d1 / (nrow(W) - 1),
                p[j]
            ),
            call. = FALSE
        )
    }
    overlap
}

## The number of discrete sample groups in each factor of W, with a
## warning for a factor that has more than one.
.ruvClusters <- function(W) {
    ## discrete sample groups in each factor (a continuous factor next to a
    ## batch would hide it in a joint clustering)
    n <- nrow(W)
    clusters <- vapply(
        seq_len(ncol(W)),
        \(j) {
            gap <- cluster::clusGap(
                W[, j, drop = FALSE],
                stats::kmeans,
                K.max = min(5L, n - 1L),
                B = 50L,
                nstart = 5L,
                verbose = FALSE
            )$Tab
            cluster::maxSE(gap[, "gap"], gap[, "SE.sim"], "Tibs2001SEmax")
        },
        integer(1)
    )
    names(clusters) <- colnames(W)
    for (j in which(clusters > 1)) {
        warning(
            sprintf(
                "RUV factor %s splits the samples into %d discrete groups, which points to a hidden technical batch (library preparation, lane); give it as batch if known",
                colnames(W)[j],
                clusters[j]
            ),
            call. = FALSE
        )
    }
    clusters
}

## All orders of 1..r (r! x r)
.allPerms <- function(r) {
    if (r == 1L) {
        return(matrix(1L))
    }
    do.call(
        rbind,
        lapply(seq_len(r), \(i) {
            cbind(
                i,
                matrix(
                    setdiff(seq_len(r), i)[.allPerms(r - 1L)],
                    ncol = r - 1L
                )
            )
        })
    )
}

## Robust z-score of x across libraries, its scale at least `floor`; NA
## where the scale is 0 (more than half the libraries tie, as the tail
## shares do with few features).
.robustZ <- function(x, floor = 0) {
    s <- max(stats::mad(x), floor)
    if (s > 0) (x - stats::median(x)) / s else x * NA
}

## Libraries whose residual profile stands out, by two scores. The median
## score is a Mahalanobis distance with per-feature (diagonal) residual
## variances, i.e. each library's typical squared standardised residual
## over all features (median over features, robust variances). The tail
## score is the library's share of features with a residual beyond 3 SD
## (2 pnorm(-3) = 0.0027 under the null; the median of R^2 is
## qchisq(0.5, 1) variances): a library odd in a minority of features
## raises it while its median hardly moves. Each is compared across
## libraries on the log scale (the share plus 1 / features) by a robust
## z-score; for the tail its scale is at least the Poisson SD of
## log(count + 1) at the median count k, sqrt(k) / (k + 1): with few
## features the counts are small and discrete and their mad falls below
## it (1,000 features: 0.20 against 0.33, two null libraries flagged).
## Flagged above the normal quantile at alpha / n and at least
## `ratio` times the median library (with many features small, harmless
## differences in depth are significant). A full covariance on leading
## principal components is miscalibrated here: the leading components of
## noise are pulled by the most extreme libraries. Residuals are
## corrected for leverage; libraries alone in their cell (leverage near
## 1) cannot be judged and get NA.
## With a curve per individual (id, its design D and the nuisance columns
## nuis of X; #199) the residuals of a library are taken around the own
## least-squares curve of its individual when that individual has two or
## more residual degrees of freedom (.ownResiduals()), and these libraries
## are compared among themselves: around the group curve a deviation of an
## individual that the features share stays in the residuals of its
## libraries, and 0.20 to 0.65 of the clean fits of a simulation flagged
## libraries of such an individual. Every other library, and all of them
## when fewer than 10 can be scored around an own curve, has the score
## around the group curve, compared among all libraries. The two kinds are
## never in one z-score: their residuals differ in scale. `judged` says
## which curve the residual of a library is around.
.outlierLibraries <- function(
    fit,
    X,
    alpha = 0.05,
    ratio = 2,
    id = NULL,
    D = NULL,
    nuis = integer(0)
) {
    L <- fit$logNorm
    n <- ncol(L)
    h <- rowSums(qr.Q(qr(X))^2)
    keep <- h < 0.95
    ok <- stats::complete.cases(L) & stats::complete.cases(fit$coef)
    if (sum(keep) < 10 || sum(ok) < 50) {
        return(NULL)
    }
    R <- sweep(
        L[ok, keep, drop = FALSE] -
            fit$coef[ok, , drop = FALSE] %*% t(X[keep, , drop = FALSE]),
        2,
        sqrt(1 - h[keep]),
        "/"
    )
    s <- .libraryScores(R)
    z <- d <- tl <- zT <- med <- rep(NA_real_, n)
    d[keep] <- s$d
    z[keep] <- s$z
    tl[keep] <- s$tl
    zT[keep] <- s$zT
    ## the tail share of the median library a library is compared with
    med[keep] <- stats::median(s$tl)
    judged <- ifelse(keep, "group", NA_character_)
    own <- if (!is.null(D)) {
        .ownResiduals(L[ok, , drop = FALSE], D, id, X[, nuis, drop = FALSE])
    }
    jo <- which(own$judged %||% FALSE)
    so <- NULL
    if (length(jo) >= 10) {
        so <- .libraryScores(own$R)
        d[jo] <- so$d
        z[jo] <- so$z
        tl[jo] <- so$tl
        zT[jo] <- so$zT
        med[jo] <- stats::median(so$tl)
        h[jo] <- own$h[jo]
        judged[jo] <- "individual"
    }
    p <- stats::pnorm(z, lower.tail = FALSE)
    pT <- stats::pnorm(zT, lower.tail = FALSE)
    lib <- colnames(L) %||% as.character(seq_len(n))
    flag <- which(p < alpha / n & d >= ratio)
    tFlag <- which(pT < alpha / n & tl >= ratio * med)
    tFlag <- setdiff(tFlag, flag)
    ind <- if (is.null(id)) rep(NA_character_, n) else as.character(id)
    .outlierWarn(lib, flag, tFlag, tl, ratio, med, ind, judged, !is.null(D))
    out <- data.frame(
        library = lib,
        leverage = h,
        distance = d,
        z = z,
        p = p,
        tail = tl,
        zTail = zT,
        pTail = pT,
        flagged = seq_len(n) %in% c(flag, tFlag),
        individual = ind,
        judged = judged
    )
    ## for .libraryInfluence() (#139): the features (rows of fit$coef) in
    ## which each flagged library lies beyond 3 SD, by its position, from
    ## the score that flagged it
    fl <- sort(c(flag, tFlag))
    rows <- which(ok)
    beyond <- function(sc, j) {
        rows[sc$rows[sc$Z2[, j] > 9 / stats::qchisq(0.5, 1)]]
    }
    attr(out, "odd") <- lapply(fl, \(j) {
        if (judged[j] == "individual") {
            beyond(so, match(j, jo))
        } else {
            beyond(s, match(j, which(keep)))
        }
    }) |>
        stats::setNames(fl)
    out
}

## The two scores of a set of libraries from their residuals R (features x
## libraries, corrected for leverage): the median score d with its robust
## z-score z, the tail score tl with its z-score zT, and Z2, the squared
## standardised residuals of the rows `rows` of R (the features with a
## positive variance).
.libraryScores <- function(R) {
    v <- apply(R^2, 1, stats::median)
    Z2 <- R[v > 0, , drop = FALSE]^2 / v[v > 0]
    m <- log(apply(Z2, 2, stats::median))
    sh <- colMeans(Z2 > 9 / stats::qchisq(0.5, 1))
    k <- stats::median(sh) * nrow(Z2)
    list(
        d = exp(m - stats::median(m)),
        z = .robustZ(m),
        tl = sh,
        zT = .robustZ(log(sh + 1 / nrow(Z2)), sqrt(k) / (k + 1)),
        Z2 = Z2,
        rows = which(v > 0)
    )
}

## The residuals of L (features x libraries, no NA) around each
## individual's own least-squares curve: one fit of a block D per
## individual and the nuisance columns N. h: the leverage of each library
## in that fit; judged: the libraries of individuals with two or more
## residual degrees of freedom and a leverage below 0.95; R: their
## residuals, corrected for leverage. The residual degrees of freedom of
## an individual are the sum of 1 - h over its libraries: its samples
## minus the rank of its own design, less what a nuisance column takes
## from it (a batch that holds some of its libraries takes one; a trend
## shared by all individuals takes a part of one from each, and 1.67 is
## not two).
## With one residual degree of freedom the residuals of an individual have
## the same size at all its times, and no library of it can be told from
## another. This is not the usual residual of a mixed model, around the
## fixed curve plus the shrunken deviation of the individual: that one
## flagged up to 0.25 of the clean fits of the simulation of #199.
.ownResiduals <- function(L, D, id, N) {
    id <- droplevels(as.factor(id))
    Xb <- cbind(do.call(cbind, lapply(levels(id), \(i) D * (id == i))), N)
    q <- qr(Xb)
    q <- qr(Xb[, q$pivot[seq_len(q$rank)], drop = FALSE])
    h <- rowSums(qr.Q(q)^2)
    dfI <- tapply(1 - h, id, sum)
    judged <- (dfI[as.integer(id)] >= 2 - 1e-8 & h < 0.95) %in% TRUE
    R <- t(qr.resid(q, t(L)))[, judged, drop = FALSE]
    list(R = sweep(R, 2, sqrt(1 - h[judged]), "/"), h = h, judged = judged)
}

## The influence of each flagged library on the calls of method = "mash"
## (#139), as columns of the table o of .outlierLibraries(). An odd
## library bends the curve of its group at its time in the features in
## which it is odd; their Wald evidence of a difference rises, and the
## mixtures that decide on a difference learn a lower null weight from
## them, which adds calls among all features (#138; the extra calls were
## false in simulation). For each flagged library the weights of these
## mixtures are fitted once more without the features in which it lies
## beyond 3 SD (.ccWithout()): `odd` such features, `calls` features called
## different with these weights, of which `callsLost` calls of the fit are
## not, and the null weights of the three mixtures (NA for a mixture of
## which no feature is left to learn from). Flagged libraries of one group
## and time are taken together (where the design leaves few degrees of
## freedom per time the residuals of two libraries of a cell are nearly
## opposite, and both are flagged), with the same values in their rows. NA
## without a flag, and when more than a fifth of the libraries are flagged:
## a shared factor, not single libraries (.outlierWarn()). dw: the
## attribute `decide` of the result of .ccMash(). `calls` and `callsLost`
## count the features that the mixtures decide (not those without an
## estimable curve in a group, nor passengers); `odd` counts every feature
## left out of the weights.
.libraryInfluence <- function(o, dw, tt, g, nthreads = 1L) {
    odd <- attr(o, "odd")
    for (v in c("odd", "calls", "callsLost")) {
        o[[v]] <- NA_integer_
    }
    for (v in c("nullContrast", "nullRhythmic", "nullArrhythmic")) {
        o[[v]] <- NA_real_
    }
    fl <- which(o$flagged)
    if (!length(fl) || length(fl) > nrow(o) / 5) {
        return(o)
    }
    isCall <- \(x) x %in% c("gain", "loss", "change")
    nulls <- \(pd) {
        vapply(pd, \(w) if (is.null(w)) NA_real_ else w[["null"]], 0)
    }
    for (cell in split(fl, paste(g[fl], tt[fl]))) {
        rows <- sort(unique(unlist(odd[as.character(cell)])))
        w <- if (length(rows)) {
            .ccWithout(dw, rows, nthreads)
        } else {
            list(category = dw$category, piDecide = dw$piDecide)
        }
        o$odd[cell] <- length(rows)
        o$calls[cell] <- sum(isCall(w$category) & dw$decided)
        o$callsLost[cell] <- sum(
            isCall(dw$category) & !isCall(w$category) & dw$decided
        )
        nl <- nulls(w$piDecide)
        o$nullContrast[cell] <- nl[["contrast"]]
        o$nullRhythmic[cell] <- nl[["rhythmic"]]
        o$nullArrhythmic[cell] <- nl[["arrhythmic"]]
    }
    o
}

## The warnings of .outlierLibraries(): libraries flagged by the median
## score are named; those flagged by the tail score alone are named with
## their share of features beyond 3 SD (med: that of the median library
## each is compared with); more than a fifth of all libraries point to a
## shared factor instead. ind: the individual of each library (NA without
## `individual`): when more than half of the flagged libraries, and at
## least two, are of one individual, it is named (#199), with what that
## means for the curve its libraries were judged around (`judged`):
## around its own curve an odd library pulls the curve, and others of the
## individual are flagged with it; around the group curve the individual
## may deviate as a whole (curves: whether the fit has a curve per
## individual and so the table `outlierIndividuals`).
.outlierWarn <- function(
    lib,
    flag,
    tFlag,
    tl,
    ratio,
    med,
    ind,
    judged,
    curves
) {
    n <- length(lib)
    nf <- length(flag) + length(tFlag)
    if (nf > n / 5) {
        warning(
            sprintf(
                "%d of %d libraries stand out together: a shared factor (batch) rather than single outliers; see metadata(res)$ruv",
                nf,
                n
            ),
            call. = FALSE
        )
        return(invisible())
    }
    if (length(flag)) {
        warning(
            sprintf(
                "libraries %s stand out from the others (residuals at least %g times the typical squared size); see metadata(res)$outliers",
                paste(lib[flag], collapse = ", "),
                ratio
            ),
            call. = FALSE
        )
    }
    if (length(tFlag)) {
        warning(
            sprintf(
                "libraries %s stand out in a minority of features (in brackets their share of features with residuals beyond 3 SD, %s in the median library); see metadata(res)$outliers",
                paste0(
                    lib[tFlag],
                    " (",
                    signif(tl[tFlag], 2),
                    ")",
                    collapse = ", "
                ),
                ## one median per kind of score among the flagged
                paste(
                    unique(formatC(med[tFlag], digits = 2, format = "g")),
                    collapse = " and "
                )
            ),
            call. = FALSE
        )
    }
    fl <- c(flag, tFlag)
    of <- table(ind[fl])
    if (!length(of) || max(of) < 2 || max(of) <= nf / 2) {
        return(invisible())
    }
    who <- names(of)[which.max(of)]
    ## what most of its flagged libraries were judged around
    own <- mean(judged[fl[ind[fl] %in% who]] == "individual") > 0.5
    warning(
        sprintf(
            "%d of the %d flagged libraries are of individual %s: %s",
            max(of),
            nf,
            who,
            if (own) {
                "an odd library pulls the curve of its individual, so that others of its libraries can be flagged with it; the one with the largest `tail` or `distance` is the first to look at"
            } else if (curves) {
                "the individual may deviate from its group as a whole rather than have bad libraries; see metadata(res)$outlierIndividuals"
            } else {
                "the individual may deviate from its group as a whole rather than have bad libraries"
            }
        ),
        call. = FALSE
    )
}
