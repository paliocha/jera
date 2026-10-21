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
