#' Compare the period of rhythms between two conditions
#'
#' For free-running time courses (constant conditions, clock mutants) the
#' groups may differ in period, which a fixed-period basis reads as an
#' unexplained change. Each feature's period is estimated in each group
#' by least squares of a cosinor with free period on the log scale: a
#' grid search over `periods` (all features at once, like a Lomb-Scargle
#' periodogram, valid for uneven sampling) refined by parabolic
#' interpolation, with a standard error from the information of the
#' nonlinear model. Features rhythmic in both groups (F-test of a cosinor
#' at the nominal `period`, which involves no search over periods, with
#' Storey q-value below `rhythmFDR`, and amplitude at least `ampCutoff`)
#' get a Wald test of the
#' difference of periods with Storey q-values. The period of each group
#' as a whole is the minimiser of the residual sum of squares summed over
#' its rhythmic features (`NA` with fewer than 10: an arrhythmic group).
#'
#' Periods are only estimable when the sampling covers more than a cycle
#' (better two) at a resolution finer than the differences of interest.
#'
#' @inheritParams compareCurves
#' @param time,group Names of `colData` columns: numeric sampling times
#'     and the two groups.
#' @param period Nominal period; the default grid spans +-25% of it.
#' @param periods Grid of candidate periods.
#' @param engine `"edgeR"` for counts (log CPM after TMM normalisation)
#'     or `"limma"` for log-scale data (features with missing values in a
#'     group get `NA` there).
#' @param rhythmFDR FDR level for rhythmicity in each group.
#' @param trend Fit a linear trend with the cosinor (default): over one or
#'     two cycles a drift or damping otherwise looks like a long period.
#'
#' @return A `DataFrame` with one row per feature: `periodA`, `periodB`,
#'     their standard errors `sePeriodA`, `sePeriodB`, amplitudes (log2,
#'     half the peak-to-trough range) `ampA`, `ampB`, `shift` (B minus A),
#'     `pPeriod` and `qPeriod`. `metadata()` holds the group periods
#'     (`groupPeriod`) and the grid.
#'
#' @examples
#' set.seed(1)
#' tt <- rep(seq(0, 46, by = 2), 2)
#' g <- factor(rep(c("A", "B"), each = 24))
#' P <- ifelse(g == "A", 24, 26)
#' mu <- outer(rnorm(100, 5), rep(1, 48)) +
#'   outer(rep(1, 100), cos(2 * pi * tt / P))
#' y <- matrix(rnbinom(length(mu), mu = 2^mu * 10, size = 20), 100)
#' se <- SummarizedExperiment::SummarizedExperiment(list(counts = y),
#'   colData = S4Vectors::DataFrame(time = tt, group = g)
#' )
#' S4Vectors::metadata(comparePeriods(se))$groupPeriod
#'
#' @export
comparePeriods <- function(
  se, time = "time", group = "group", assay = 1L, period = 24,
  periods = period * seq(0.75, 1.25, by = 0.005),
  engine = c("edgeR", "limma"), ampCutoff = 0.25, rhythmFDR = 0.05, trend = TRUE
) {
  engine <- match.arg(engine)
  cd <- SummarizedExperiment::colData(se)
  tt <- cd[[time]]
  g <- factor(cd[[group]])
  if (nlevels(g) != 2L) stop("colData column '", group, "' must have two levels")
  y <- as.matrix(SummarizedExperiment::assay(se, assay))
  L <- if (engine == "limma") {
    y
  } else {
    edgeR::cpm(edgeR::normLibSizes(edgeR::DGEList(y)), log = TRUE, prior.count = 2)
  }
  if (diff(range(tt)) < max(periods)) {
    warning("the sampling covers less than one cycle: periods are poorly ",
      "determined",
      call. = FALSE
    )
  }
  fits <- lapply(levels(g), function(l) {
    .periodFit(L[, g == l, drop = FALSE], tt[g == l], periods, trend, period)
  })
  ok <- function(f) (.qvalue(f$pRhythm) < rhythmFDR & f$amp >= ampCutoff) %in% TRUE
  both <- ok(fits[[1]]) & ok(fits[[2]])
  d <- fits[[2]]$period - fits[[1]]$period
  s <- sqrt(fits[[1]]$se^2 + fits[[2]]$se^2)
  df <- min(table(g)) - 4 - trend
  p <- ifelse(both, 2 * stats::pt(-abs(d / s), df), NA_real_)
  na <- function(f, x) ifelse(ok(f), x, NA_real_)
  out <- S4Vectors::DataFrame(
    periodA = na(fits[[1]], fits[[1]]$period), periodB = na(fits[[2]], fits[[2]]$period),
    sePeriodA = na(fits[[1]], fits[[1]]$se), sePeriodB = na(fits[[2]], fits[[2]]$se),
    ampA = fits[[1]]$amp, ampB = fits[[2]]$amp,
    shift = ifelse(both, d, NA_real_), pPeriod = p, qPeriod = .qvalue(p),
    row.names = rownames(se)
  )
  S4Vectors::metadata(out) <- list(
    groupPeriod = vapply(seq_along(fits), function(i) {
      k <- ok(fits[[i]])
      ## a group period needs rhythmic features (none: arrhythmic group)
      if (sum(k) < 10) NA_real_ else .refine(colSums(fits[[i]]$rss[k, , drop = FALSE]), periods)
    }, numeric(1)),
    periods = periods
  )
  names(S4Vectors::metadata(out)$groupPeriod) <- levels(g)
  out
}

## Cosinor with free period (and a linear trend) for every row of L
## (features x samples) at times t: residual sums of squares over the grid
## (features x grid), the refined period, amplitude and their standard
## errors.
.periodFit <- function(L, t, periods, trend = TRUE, nominal = 24) {
  okRow <- rowSums(is.na(L)) == 0
  Y <- t(L[okRow, , drop = FALSE])
  base <- if (trend) cbind(1, t - mean(t)) else matrix(1, length(t))
  ss <- colSums(Y^2)
  rss <- vapply(periods, function(P) {
    Q <- qr.Q(qr(cbind(base, cos(2 * pi * t / P), sin(2 * pi * t / P))))
    ss - colSums(crossprod(Q, Y)^2)
  }, numeric(ncol(Y)))
  rss <- matrix(rss, ncol(Y))
  ## rhythm F-test at the nominal period (no search, so no selection bias)
  n <- length(t)
  r0 <- ss - colSums(crossprod(qr.Q(qr(base)), Y)^2)
  Q1 <- qr.Q(qr(cbind(base, cos(2 * pi * t / nominal), sin(2 * pi * t / nominal))))
  r1 <- ss - colSums(crossprod(Q1, Y)^2)
  d1 <- n - ncol(Q1)
  pRhythm <- stats::pf((r0 - r1) / 2 / (r1 / d1), 2, d1, lower.tail = FALSE)
  P <- apply(rss, 1, .refine, periods = periods)
  ## coefficients at each feature's period and the information of
  ## (mean, a, b, period)
  th <- 2 * pi * outer(P, t, function(p, s) s / p)
  C <- cos(th)
  S <- sin(th)
  n <- length(t)
  Yt <- t(Y)
  fit <- vapply(seq_along(P), function(j) {
    X <- cbind(base, C[j, ], S[j, ])
    b <- qr.coef(qr(X), Yt[j, ])
    r <- Yt[j, ] - X %*% b
    q <- ncol(base)
    a <- b[q + 1:2]
    D <- (a[1] * S[j, ] - a[2] * C[j, ]) * th[j, ] / P[j]
    J <- cbind(X, D)
    p <- ncol(J)
    V <- tryCatch(solve(crossprod(J)), error = function(e) matrix(NA, p, p)) *
      sum(r^2) / (n - p)
    amp <- sqrt(sum(a^2))
    ## var(amp) by the delta method
    gr <- c(rep(0, q), a / amp, 0)
    c(amp, sqrt(drop(gr %*% V %*% gr)), sqrt(V[p, p]))
  }, numeric(3))
  nr <- nrow(L)
  full <- function(x) replace(rep(NA_real_, nr), which(okRow), x)
  R <- matrix(NA_real_, nr, length(periods))
  R[okRow, ] <- rss
  list(
    period = full(P), amp = full(fit[1, ]), seAmp = full(fit[2, ]),
    pRhythm = full(pRhythm),
    se = full(fit[3, ]), rss = R
  )
}

## Minimiser of a curve on a grid, refined by a parabola through the grid
## minimum and its neighbours (the grid point at the ends).
.refine <- function(r, periods) {
  i <- which.min(r)
  if (!length(i)) {
    return(NA_real_)
  }
  if (i == 1L || i == length(r)) {
    return(periods[i])
  }
  x <- periods[i + -1:1]
  f <- r[i + -1:1]
  den <- (x[1] - x[2]) * (x[1] - x[3]) * (x[2] - x[3])
  a <- (x[3] * (f[2] - f[1]) + x[2] * (f[1] - f[3]) + x[1] * (f[3] - f[2])) / den
  b <- (x[3]^2 * (f[1] - f[2]) + x[2]^2 * (f[3] - f[1]) + x[1]^2 * (f[2] - f[3])) / den
  if (a <= 0) periods[i] else -b / (2 * a)
}
