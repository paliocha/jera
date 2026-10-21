test_that("basis derivatives match central differences for all bases", {
  h <- 1e-5
  bases <- list(
    timeBasis("fourier", K = 3), timeBasis("pbspline", df = 5),
    timeBasis("bspline", df = 5, range = c(0, 48))
  )
  ## includes the periodic wrap and both boundaries
  tt <- c(0.3, 5.5, 13, 23.9, 47.9)
  for (b in bases) {
    t0 <- if (b$type == "bspline") tt else tt[1:4]
    for (m in 1:2) {
      fd <- (.evalBasis(b, t0 + h, m - 1L) - .evalBasis(b, t0 - h, m - 1L)) / (2 * h)
      expect_equal(.evalBasis(b, t0, m), fd, tolerance = 1e-4)
    }
  }
  ## right boundary of the spline: one-sided difference
  b <- bases[[3]]
  fd <- (.evalBasis(b, 48) - .evalBasis(b, 48 - h)) / h
  expect_equal(.evalBasis(b, 48, 1L), fd, tolerance = 1e-4)
  ## the default is the basis itself
  expect_identical(.evalBasis(bases[[1]], tt), .evalBasis(bases[[1]], tt, 0L))
})

test_that("the derivative band is the Scheffe band of the derivative", {
  b <- timeBasis("fourier", K = 2)
  d <- matrix(c(1, 0.5, -0.3, 0.2), 1)
  Vd <- array(diag(c(.02, .03, .02, .01)), c(1, 4, 4))
  tg <- .grid(b, 48)
  bd <- .changeBand(b, d, Vd, tg, 0.95, deriv = 1L)
  B1 <- .evalBasis(b, tg, 1L)
  expect_equal(drop(bd$fit), drop(B1 %*% drop(d)))
  se <- sqrt(rowSums((B1 %*% diag(c(.02, .03, .02, .01))) * B1))
  expect_equal(drop(bd$upper - bd$fit), sqrt(qchisq(0.95, 4)) * se)
})

test_that("plotCurves draws derivative curves", {
  set.seed(3)
  res <- compareCurves(simulateCurves(60), basis = timeBasis("fourier", K = 2))
  f <- which(res$category == "change")[1]
  pdf(NULL)
  on.exit(dev.off())
  expect_no_error(plotCurves(res, f, deriv = 1L))
})

test_that("event times are exact for known curves", {
  b <- timeBasis("fourier", K = 1, period = 24)
  w <- 2 * pi / 24
  co <- function(a, ph) cbind(a * cos(w * ph), a * sin(w * ph))
  ev <- c("on", "off", "rise", "fall")
  ## a cosine peaking at 3: steepest rise and half-maximum a quarter
  ## period before the peak, across t = 0
  e <- .curveTimes(b, co(1, 3), co(1, 7), 96, events = ev)
  expect_equal(unlist(e[c("onA", "offA", "riseA", "fallA")]), c(21, 9, 21, 9),
    tolerance = 1e-3, ignore_attr = TRUE
  )
  expect_equal(e$onShift, 4, tolerance = 1e-3)
  ## shifts wrap to half a period
  expect_equal(.curveTimes(b, co(1, 22), co(1, 1), 96)$onShift, 3, tolerance = 1e-3)
  ## a curve with a range below minRange has no events, nor a shift
  e <- .curveTimes(b, co(0.1, 22), co(1, 1), 96)
  expect_true(is.na(e$onA) && is.na(e$offShift))
  expect_equal(e$onB, 19, tolerance = 1e-3)
  ## a sigmoid spline: half-maximum and inflection at 50, no downward crossing
  bs <- timeBasis("bspline", df = 6, range = c(0, 100))
  tg <- seq(0, 100, length.out = 200)
  cf <- qr.solve(cbind(1, .evalBasis(bs, tg)), 3 / (1 + exp(-(tg - 50) / 5)))[-1]
  e <- .curveTimes(bs, rbind(cf), rbind(cf), 96, events = c("on", "off", "rise"))
  expect_equal(c(e$onA, e$riseA), c(50, 50), tolerance = 0.01)
  expect_true(is.na(e$offA))
})

test_that("a translation of a B-spline curve is registered, with sign and bound", {
  b <- timeBasis("bspline", df = 8, range = c(0, 100))
  tg <- seq(0, 100, length.out = 400)
  X <- cbind(1, .evalBasis(b, tg))
  fit <- function(m) rbind(qr.solve(X, 2 * exp(-(tg - m)^2 / (2 * 10^2)))[-1])
  e <- .curveEffects(b, fit(40), fit(55), 96)
  ## positive: B is later; within a grid step (1.05)
  expect_equal(e$shift, 15, tolerance = 0.07)
  expect_lt(e$l2Registered, 0.1 * e$l2)
  expect_equal(.curveEffects(b, fit(55), fit(40), 96)$shift, -15, tolerance = 0.07)
  ## the same curve: no shift, no distance
  e0 <- .curveEffects(b, fit(40), fit(40), 96)
  expect_equal(c(e0$shift, e0$l2Registered), c(0, 0), tolerance = 1e-6)
  ## a shift beyond the window is clamped at the bound
  e <- .curveEffects(b, fit(25), fit(70), 96)
  expect_equal(e$shift, 25, tolerance = 0.05)
  expect_gt(e$l2Registered, 0.1 * e$l2)
  ## flat curve: no shift
  e <- .curveEffects(b, fit(40), 0 * fit(40), 96)
  expect_true(is.na(e$shift))
  expect_equal(e$l2Registered, e$l2)
  ## maxShift = 0 switches the search off; Fourier bases are untouched
  b0 <- timeBasis("bspline", df = 8, range = c(0, 100), maxShift = 0)
  expect_null(.curveEffects(b0, fit(40), fit(55), 96)$shift)
  bf <- timeBasis("fourier", K = 2)
  cf <- rbind(c(1, .5, -.3, .2))
  bm <- `[[<-`(bf, "maxShift", 3)
  expect_identical(
    .curveEffects(bf, cf, cf[, c(2, 1, 4, 3), drop = FALSE], 96),
    .curveEffects(bm, cf, cf[, c(2, 1, 4, 3), drop = FALSE], 96)
  )
})

test_that("a known onset shift is recovered with calibrated intervals", {
  set.seed(7)
  nf <- 60
  tt <- rep(seq(0, 44, 4), each = 3)
  w <- 2 * pi / 24
  ## a non-sinusoidal rhythm, translated by 3 h in group B
  f <- function(t, ph) cos(w * (t - ph)) + 0.5 * cos(2 * w * (t - ph) + 1)
  ph <- runif(nf, 0, 24)
  y <- cbind(
    sapply(tt, function(t) 2 * f(t, ph) + rnorm(nf, 0, 0.3)),
    sapply(tt, function(t) 2 * f(t, ph + 3) + rnorm(nf, 0, 0.3))
  )
  se <- SummarizedExperiment::SummarizedExperiment(list(logexpr = y),
    colData = S4Vectors::DataFrame(
      time = c(tt, tt), group = rep(c("A", "B"), each = length(tt))
    )
  )
  res <- compareCurves(se,
    engine = "limma", method = "test", ruv = FALSE,
    basis = timeBasis("fourier", K = 2)
  )
  tm <- curveTimes(res, c("on", "off"), features = seq_len(nf), nsim = 200)
  expect_lt(abs(median(tm$onShift) - 3), 0.1)
  cover <- tm$onShiftLower <= 3 & 3 <= tm$onShiftUpper
  expect_gt(mean(cover), 0.85)
  expect_true(all(tm$onShiftQ >= 0, na.rm = TRUE))
  expect_equal(unname(tm$onAPDef[1]), 1)
  expect_error(curveTimes(res, posterior = TRUE), "not implemented")
  ## stored residual degrees of freedom: multivariate t draws are wider
  S4Vectors::metadata(res)$df <- rep(3, nf)
  set.seed(1)
  tt3 <- curveTimes(res, "on", features = 1:20, nsim = 500)
  expect_gt(median(tt3$onShiftSE), median(tm$onShiftSE[1:20]))
})

test_that("features = TRUE selects every row", {
  set.seed(1)
  res <- compareCurves(simulateCurves(30), method = "test")
  expect_identical(nrow(curveUncertainty(res, features = TRUE, nsim = 20)), nrow(res))
})
