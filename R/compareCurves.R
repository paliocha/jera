#' Compare time courses between two conditions
#'
#' Models each feature's log expression as `group + group:basis(time)`,
#' with a negative binomial GLM fitted by edgeR or DESeq2, and classifies
#' features as `arrhythmic`, `same`, `change`, `gain` (time-varying only
#' in the second group) or `loss` (time-varying only in the first group).
#'
#' With `method = "test"` (the hypothesis-testing approach of Pelikan et
#' al. 2022) features time-varying in either group are kept at
#' `rhythmFDR`, plus a minimum amplitude, then the group curves are
#' compared with a joint test of the group-by-basis interaction at
#' `compareFDR`. With `method = "select"` the five nested models are
#' compared by BIC, and the best model is reported when its Schwarz weight
#' exceeds `weightCutoff` (otherwise `unclassified`).
#'
#' `method = "mash"` keeps the first stage of `"test"` but replaces the
#' p-value test of curve differences by multivariate adaptive shrinkage
#' (mashr; Urbut et al. 2019). Each feature's change curve (group B minus
#' A) is expressed in L2-orthonormal coordinates with its own error
#' covariance, and a mixture of multivariate normal priors is learned
#' across features, including a point mass at no change and data-driven
#' covariances (flashier factors and PCA refined by extreme
#' deconvolution) from the strongest changes. `lfdr` is each feature's
#' posterior probability of no change, `qDiff` the estimated FDR (mean
#' `lfdr`) of the features at least as significant among the prefiltered
#' ones, and `l2Shrunk` the L2 norm of the posterior mean change curve.
#' Posterior mean change curves are stored for [functionalPCA()] with
#' `curves = "mash"`. Requires the mashr, flashier and mixsqp packages;
#' the mixture likelihoods and posteriors, which mashr only computes in R
#' for feature-specific error covariances, run in compiled code.
#'
#' Curve summaries are computed on a grid from the fitted full model:
#' `ampA`/`ampB` (half the peak-to-trough range, log2 scale; equals the
#' cosinor amplitude for a one-harmonic Fourier basis), `peakA`/`peakB`
#' (time of the maximum), `l2` (the L2 distance between the mean-centred
#' curves, \eqn{(|T|^{-1}\int_T (f_A - f_B - \bar f_A + \bar f_B)^2
#' dt)^{1/2}}{sqrt(mean over T of (fA - fB - mean difference)^2)},
#' integrated exactly by quadrature, not as an average over sample
#' points or coefficients) and, for periodic bases, `shift` (the circular
#' shift that best aligns curve B onto curve A; positive means B peaks
#' later) with `l2Registered`, the distance left after that shift.
#' `l2Registered` close to `l2` means a change in shape or amplitude
#' rather than phase.
#'
#' @param se A `SummarizedExperiment` with counts. Remove features with
#'     zero counts in all samples first.
#' @param time,group,batch Names of `colData` columns: numeric sampling
#'     time, a two-level grouping (the first level is the reference), and
#'     an optional batch factor.
#' @param techRep Optional `colData` column identifying the biological
#'     sample each column comes from. Technical replicates (columns with
#'     the same value) are summed before fitting, since the negative
#'     binomial dispersion models variation between biological replicates.
#'     Biological replicates need no special treatment: each is a separate
#'     column and their variation enters the coefficient covariance.
#' @param basis A [timeBasis()].
#' @param method `"test"`, `"select"` or `"mash"`.
#' @param engine `"edgeR"` (quasi-likelihood F-tests) or `"DESeq2"`
#'     (likelihood ratio tests).
#' @param assay Assay name or index.
#' @param rhythmFDR,compareFDR FDR thresholds for detecting time
#'     variation and differences between curves, applied to Storey
#'     q-values (Storey and Tibshirani 2003, via the qvalue package). The
#'     null proportion \eqn{\pi_0} is estimated from each set of p-values
#'     and stored in `metadata(res)$pi0`; where it cannot be estimated
#'     (too few tests) \eqn{\pi_0 = 1} is used, which equals
#'     Benjamini-Hochberg. Second-stage tests (`pA`, `pB`, `pDiff`) are
#'     corrected among the features kept by the first stage.
#' @param ampCutoff Minimum amplitude (log2) for a feature to count as
#'     time-varying.
#' @param weightCutoff Minimum Schwarz weight for model selection.
#' @param ngrid Number of grid points for curve summaries.
#'
#' @return A `DataFrame` with one row per feature: `category`, test
#'     p-values (`pRhythm`, `pA`, `pB`, `pDiff`; Storey q-values
#'     `qRhythm`, `qDiff`) or Schwarz weights (`w_*`), and the curve summaries.
#'     `metadata()` holds the fit, including the per-feature covariance
#'     of the log2 coefficients (`vcov`, features x p x p), used by
#'     [plotCurves()], [curveUncertainty()] and [functionalPCA()].
#'
#' @references Urbut SM, Wang G, Carbonetto P, Stephens M (2019). Flexible
#'     statistical methods for estimating and testing effects in genomic
#'     studies with multiple conditions. Nat Genet 51:187-195.
#'
#'     Storey JD, Tibshirani R (2003). Statistical significance
#'     for genomewide studies. PNAS 100:9440-9445.
#'
#'     Pelikan A, Herzel H, Kramer A, Ananthasubramaniam B (2022).
#'     Venn diagram analysis overestimates the extent of circadian rhythm
#'     reprogramming. FEBS J 289:6605-6621. doi:10.1111/febs.16095
#'
#' @examples
#' set.seed(1)
#' se <- simulateCurves(200)
#' res <- compareCurves(se)
#' table(truth = SummarizedExperiment::rowData(se)$truth, res$category)
#'
#' @useDynLib diffFDA, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @export
compareCurves <- function(
  se, time = "time", group = "group", batch = NULL, techRep = NULL,
  basis = timeBasis(), method = c("test", "select", "mash"),
  engine = c("edgeR", "DESeq2"), assay = 1L, rhythmFDR = 0.05,
  compareFDR = 0.05, ampCutoff = 0.5, weightCutoff = 0.6, ngrid = 96L
) {
  method <- match.arg(method)
  engine <- match.arg(engine)
  if (!methods::is(se, "SummarizedExperiment")) {
    stop("'se' must be a SummarizedExperiment")
  }
  cd <- SummarizedExperiment::colData(se)
  y <- as.matrix(SummarizedExperiment::assay(se, assay))
  if (!is.null(techRep)) {
    id <- factor(cd[[techRep]], unique(cd[[techRep]]))
    keep <- !duplicated(id)
    if (any(cd[[time]] != cd[[time]][keep][id]) ||
      any(cd[[group]] != cd[[group]][keep][id])) {
      stop("technical replicates must share time and group")
    }
    y <- t(rowsum(t(y), id, reorder = FALSE))
    cd <- cd[keep, , drop = FALSE]
  }
  tt <- cd[[time]]
  g <- factor(cd[[group]])
  if (!is.numeric(tt) || anyNA(tt)) {
    stop("colData column '", time, "' must be numeric without NAs")
  }
  if (nlevels(g) != 2L || anyNA(g)) {
    stop("colData column '", group, "' must have exactly two levels")
  }
  if (anyNA(y) || any(y < 0) || any(y != round(y))) {
    stop("the assay must contain non-negative integer counts")
  }
  if (any(rowSums(y) == 0)) {
    stop("remove features with zero counts in all samples")
  }
  if (is.null(basis$range)) {
    basis$range <- range(tt)
  }

  B <- .evalBasis(basis, tt)
  K <- ncol(B)
  inB <- as.numeric(g == levels(g)[2])
  X <- cbind(Intercept = 1, group = inB, B * (1 - inB), B * inB)
  colnames(X)[2 + seq_len(2 * K)] <-
    paste0(rep(c("A_", "B_"), each = K), colnames(B))
  if (!is.null(batch)) {
    b <- factor(cd[[batch]])
    Xb <- stats::model.matrix(~b)[, -1, drop = FALSE]
    colnames(Xb) <- paste0("batch", levels(b)[-1])
    X <- cbind(X, Xb)
  }
  if (qr(X)$rank < ncol(X)) {
    stop("design is not of full rank: lower K/df or check 'batch'")
  }

  I <- diag(ncol(X))
  iA <- 2 + seq_len(K)
  iB <- iA + K
  L <- list(
    rhythm = I[, c(iA, iB)], A = I[, iA, drop = FALSE],
    B = I[, iB, drop = FALSE],
    diff = I[, iB, drop = FALSE] - I[, iA, drop = FALSE]
  )

  fit <- .engine(engine, y, X)
  eff <- .curveEffects(
    basis, fit$coef[, iA, drop = FALSE],
    fit$coef[, iB, drop = FALSE], ngrid
  )
  res <- if (method == "mash") {
    ms <- .mashDiff(fit, L, basis, iA, iB)
    r <- .byTest(fit, L, eff, rhythmFDR, compareFDR, ampCutoff, ms$lfdr)
    r$lfdr <- ms$lfdr
    r$l2Shrunk <- ms$l2Shrunk
    attr(r, "mash") <- ms$mash
    r
  } else if (method == "test") {
    .byTest(fit, L, eff, rhythmFDR, compareFDR, ampCutoff)
  } else {
    .bySelection(fit, X, L, eff, ampCutoff, weightCutoff)
  }

  pi0 <- attr(res, "pi0")
  mash <- attr(res, "mash")
  out <- S4Vectors::DataFrame(res, eff,
    row.names = rownames(se),
    check.names = FALSE
  )
  S4Vectors::metadata(out) <- list(
    basis = basis, coef = fit$coef, vcov = fit$vcov, pi0 = pi0, mash = mash,
    logNorm = fit$logNorm, time = tt, group = g, method = method,
    engine = engine
  )
  out
}

.categories <- c("arrhythmic", "same", "change", "gain", "loss")

.byTest <- function(fit, L, eff, rhythmFDR, compareFDR, ampCutoff,
                    lfdr = NULL) {
  p <- lapply(L, fit$test)
  qRhythm <- .qvalue(p$rhythm)
  rhy <- (qRhythm < rhythmFDR &
    pmax(eff$ampA, eff$ampB) >= ampCutoff) %in% TRUE
  ## second-stage tests are corrected among the prefiltered features
  adj <- function(x) {
    q <- rep(NA_real_, length(x))
    qq <- .qvalue(x[rhy])
    q[rhy] <- qq
    attr(q, "pi0") <- attr(qq, "pi0")
    q
  }
  qDiff <- if (is.null(lfdr)) {
    adj(p$diff)
  } else {
    ## Bayesian FDR of the selected set: valid after any selection
    q <- rep(NA_real_, length(lfdr))
    q[rhy] <- .lfdrQ(lfdr[rhy])
    q
  }
  qA <- adj(p$A)
  qB <- adj(p$B)
  rhyA <- (qA < rhythmFDR & eff$ampA >= ampCutoff) %in% TRUE
  rhyB <- (qB < rhythmFDR & eff$ampB >= ampCutoff) %in% TRUE
  call <- ifelse(!rhy, "arrhythmic",
    ifelse(!(qDiff < compareFDR) %in% TRUE, "same",
      ifelse(rhyA == rhyB, "change", ifelse(rhyA, "loss", "gain"))
    )
  )
  out <- data.frame(
    category = factor(call, .categories), pRhythm = p$rhythm,
    qRhythm, pA = p$A, pB = p$B, pDiff = p$diff, qDiff
  )
  attr(out, "pi0") <- vapply(list(
    rhythm = qRhythm, A = qA, B = qB, diff = qDiff
  ), function(q) attr(q, "pi0") %||% NA_real_, numeric(1))
  out
}

## Storey q-values with pi0 estimated from the p-value distribution
## (qvalue package), returned with attribute "pi0"; NAs are kept. When
## pi0 cannot be estimated (too few p-values above lambda, e.g. for small
## sets) pi0 = 1 is used, which is identical to Benjamini-Hochberg.
.qvalue <- function(p) {
  q <- rep(NA_real_, length(p))
  ok <- !is.na(p)
  if (!any(ok)) return(structure(q, pi0 = NA_real_))
  fit <- tryCatch(qvalue::qvalue(p[ok]),
    error = function(e) qvalue::qvalue(p[ok], pi0 = 1)
  )
  q[ok] <- fit$qvalues
  structure(q, pi0 = fit$pi0)
}

.bySelection <- function(fit, X, L, eff, ampCutoff, weightCutoff) {
  ## each model constrains the full model: loss = flat in B, etc.
  models <- list(
    arrhythmic = L$rhythm, same = L$diff, change = NULL,
    gain = L$A, loss = L$B
  )
  bic <- vapply(models, function(Lm) {
    Xm <- if (is.null(Lm)) X else X %*% .null(Lm)
    fit$deviance(Xm) + ncol(Xm) * log(nrow(X))
  }, numeric(nrow(fit$coef)))
  bic <- matrix(bic,
    ncol = length(models),
    dimnames = list(NULL, names(models))
  )
  w <- exp(-(bic - apply(bic, 1, min)) / 2)
  w <- w / rowSums(w)
  best <- colnames(w)[max.col(w, ties.method = "first")]
  call <- ifelse(apply(w, 1, max) >= weightCutoff, best, "unclassified")
  call[is.na(call)] <- "unclassified"
  call[!call %in% c("arrhythmic", "unclassified") &
    pmax(eff$ampA, eff$ampB) < ampCutoff] <- "arrhythmic"
  colnames(w) <- paste0("w_", colnames(w))
  data.frame(category = factor(call, c(.categories, "unclassified")), w)
}

## Orthonormal basis of the null space of t(L): the reduced model is
## X %*% .null(L), i.e. the full model with t(L) %*% beta = 0.
.null <- function(L) {
  q <- qr(L)
  N <- qr.Q(q, complete = TRUE)[, -seq_len(q$rank), drop = FALSE]
  colnames(N) <- paste0("r", seq_len(ncol(N)))
  N
}

## Fit the full model once; return log2-scale coefficients (intercept on
## the log2 normalized-count scale), log2 normalized data, a test for
## contrasts and a deviance for reduced designs at fixed dispersions.
## Covariance of the log2 coefficients per feature from the NB Fisher
## information, s2 * (X' W X)^-1 with W = mu / (1 + phi * mu); s2 is the
## quasi-likelihood scale (1 for DESeq2). Returns features x p x p.
.nbVcov <- function(X, mu, disp, s2 = 1) {
  W <- mu / (1 + disp * mu)
  V <- vapply(seq_len(nrow(W)), function(j) {
    chol2inv(chol(crossprod(X, W[j, ] * X)))
  }, matrix(0, ncol(X), ncol(X)))
  V <- aperm(array(V, c(ncol(X), ncol(X), nrow(W))), c(3, 1, 2))
  dimnames(V) <- list(rownames(mu), colnames(X), colnames(X))
  V * s2 / log(2)^2
}

.engine <- function(engine, y, X) {
  if (engine == "edgeR") {
    d <- edgeR::normLibSizes(edgeR::DGEList(y))
    d <- edgeR::estimateDisp(d, X)
    qf <- edgeR::glmQLFit(d, X)
    coef <- qf$coefficients / log(2)
    coef[, 1] <- coef[, 1] + log2(1e6)
    return(list(
      coef = coef, logNorm = edgeR::cpm(d, log = TRUE),
      vcov = .nbVcov(X, qf$fitted.values, qf$dispersion, qf$s2.post),
      test = function(L) {
        edgeR::glmQLFTest(qf, contrast = L)$table$PValue
      },
      deviance = function(Xm) {
        edgeR::glmFit(d, Xm,
          dispersion = d$tagwise.dispersion
        )$deviance
      }
    ))
  }
  storage.mode(y) <- "integer"
  dds <- DESeq2::DESeqDataSetFromMatrix(
    y,
    S4Vectors::DataFrame(sample = seq_len(ncol(y))), ~1
  )
  dds <- DESeq2::estimateSizeFactors(dds)
  dds <- DESeq2::estimateDispersions(dds, modelMatrix = X, quiet = TRUE)
  wald <- function(Xm) {
    DESeq2::nbinomWaldTest(dds,
      modelMatrix = Xm,
      quiet = TRUE
    )
  }
  full <- wald(X)
  coef <- stats::coef(full)
  colnames(coef) <- colnames(X)
  list(
    coef = coef,
    vcov = .nbVcov(
      X, SummarizedExperiment::assay(full, "mu"),
      DESeq2::dispersions(full)
    ),
    logNorm = log2(DESeq2::counts(dds, normalized = TRUE) + 1),
    test = function(L) {
      S4Vectors::mcols(DESeq2::nbinomLRT(dds,
        full = X, reduced = X %*% .null(L), quiet = TRUE
      ))$LRTPvalue
    },
    deviance = function(Xm) S4Vectors::mcols(wald(Xm))$deviance
  )
}

## Quadrature rule on the time domain that integrates products of two
## basis functions exactly: the periodic trapezoid rule for Fourier
## (exact for trigonometric polynomials of degree < N), 4-point
## Gauss-Legendre per knot interval for cubic splines (exact to degree 7).
.quadrature <- function(basis) {
  P <- basis$period
  if (basis$type == "fourier") {
    N <- max(64L, 4L * basis$K)
    return(list(
      t = seq(0, P, length.out = N + 1)[-(N + 1)],
      w = rep(P / N, N)
    ))
  }
  br <- if (basis$type == "pbspline") {
    seq(0, P, length.out = basis$df + 2)
  } else {
    seq(basis$range[1], basis$range[2], length.out = basis$df - 1)
  }
  x <- c(-0.861136311594053, -0.339981043584856)
  x <- c(x, -rev(x))
  v <- c(0.347854845137454, 0.652145154862546)
  v <- c(v, rev(v))
  mid <- (br[-1] + br[-length(br)]) / 2
  half <- diff(br) / 2
  list(t = c(outer(x, half) + rep(mid, each = 4)), w = c(outer(v, half)))
}

## Curve summaries. Means and L2 norms are integrals over the time domain
## (normalised by its length, so l2 is in log2 units), computed exactly
## with .quadrature(); amplitude and peak time are sup-type features read
## off a dense grid.
.curveEffects <- function(basis, cA, cB, ngrid) {
  periodic <- basis$type != "bspline"
  q <- .quadrature(basis)
  Bq <- .evalBasis(basis, q$t)
  wq <- q$w / sum(q$w)
  mA <- colSums(wq * Bq %*% t(cA))
  mB <- colSums(wq * Bq %*% t(cB))
  dq <- Bq %*% t(cA - cB)
  dq <- sweep(dq, 2, mA - mB)
  tg <- .grid(basis, ngrid)
  Bg <- .evalBasis(basis, tg)
  fA <- sweep(Bg %*% t(cA), 2, mA)
  fB <- sweep(Bg %*% t(cB), 2, mB)
  amp <- function(f) (apply(f, 2, max) - apply(f, 2, min)) / 2
  out <- data.frame(
    ampA = amp(fA), ampB = amp(fB),
    peakA = tg[max.col(t(fA), ties.method = "first")],
    peakB = tg[max.col(t(fB), ties.method = "first")],
    l2 = sqrt(colSums(wq * dq^2))
  )
  if (periodic) {
    ## min over tau of ||fA - fB(. + tau)||; the uniform-grid rule is exact
    ## for Fourier bases.
    # ponytail: tau searched on the ngrid lattice and periodic splines use
    # the trapezoid rule; refine with optimize() if sub-grid shifts matter.
    i <- seq_len(ngrid) - 1L
    d <- matrix(vapply(
      i, function(s) {
        colMeans((fA - fB[(i + s) %% ngrid + 1L, , drop = FALSE])^2)
      },
      numeric(ncol(fA))
    ), ncol = ngrid)
    s <- max.col(-d, ties.method = "first")
    tau <- (s - 1) * basis$period / ngrid
    out$shift <- ifelse(tau > basis$period / 2, tau - basis$period, tau)
    out$l2Registered <- sqrt(d[cbind(seq_len(nrow(d)), s)])
  }
  out
}

.grid <- function(basis, ngrid) {
  if (basis$type == "bspline") {
    seq(basis$range[1], basis$range[2], length.out = ngrid)
  } else {
    seq(0, basis$period, length.out = ngrid + 1)[-(ngrid + 1)]
  }
}
