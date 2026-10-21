## Gaussian log-scale data, balanced: 3 + 3 individuals sampled at 12 times
balancedSE <- function(nf = 150, tau = 0.4, seed = 1) {
  set.seed(seed)
  times <- seq(0, 44, by = 4)
  ind <- rep(c("A1", "A2", "A3", "B1", "B2", "B3"), each = length(times))
  tt <- rep(times, 6)
  grp <- substr(ind, 1, 1)
  ii <- as.integer(factor(ind))
  u <- array(stats::rnorm(nf * 6 * 3, 0, tau * sqrt(8 / stats::rchisq(nf, 8))), c(nf, 6, 3))
  w <- 2 * pi * rep(tt, each = nf) / 24
  y <- matrix(stats::rnorm(nf, 5), nf, length(tt)) +
    (grp == "B") * rep(stats::rnorm(nf, 0, 0.3), length(tt)) +
    u[, ii, 1] + u[, ii, 2] * cos(w) + u[, ii, 3] * sin(w) +
    matrix(stats::rnorm(nf * length(tt), 0, 0.3), nf)
  SummarizedExperiment::SummarizedExperiment(list(logc = y),
    colData = S4Vectors::DataFrame(time = tt, group = grp, individual = ind)
  )
}

test_that("balanced split-plot case equals the hand-computed analysis of variance", {
  se <- balancedSE()
  res <- compareCurves(se,
    individual = "individual", engine = "limma", method = "test",
    ruv = FALSE
  )
  md <- S4Vectors::metadata(res)
  rd <- md$random
  y <- SummarizedExperiment::assay(se)
  gr <- .centredGram(md$basis)
  Bz <- .evalBasis(md$basis, unique(md$time)) %*% gr$Ghi
  D <- cbind(1, Bz)
  Ainv <- solve(crossprod(D))
  ## each individual's curve is its own least squares fit
  for (i in 1:6) {
    cols <- which(SummarizedExperiment::colData(se)$individual == c(
      "A1", "A2", "A3", "B1", "B2", "B3"
    )[i])
    ls <- t(qr.solve(D, t(y[, cols])))
    expect_equal(rd$coef[, i, ], ls, ignore_attr = TRUE)
  }
  ## split-plot: the means of the individuals' curves of a group have
  ## covariance (tau2 Sigma0 + s2 A^-1) / n; the coefficients are linear in
  ## the two group means
  TA <- cbind(0, gr$Ghi, matrix(0, 2, 3))
  TB <- cbind(matrix(0, 2, 3), 0, gr$Ghi)
  Tm <- rbind(c(1, 0, 0, 0, 0, 0), c(-1, 0, 0, 1, 0, 0), TA, TB)
  for (j in c(1, 40, 150)) {
    S <- (rd$tau2[j] * rd$Sigma0 + rd$s2[j] * Ainv) / 3
    Vh <- Tm %*% (diag(2) %x% S) %*% t(Tm)
    expect_equal(md$vcov[j, , ], Vh, ignore_attr = TRUE)
  }
  ## F-test of a set of coefficients (columns idx of coef; rows Tc of Tm)
  ## with the Satterthwaite degrees of freedom of the two strata
  satt <- function(j, Tc, idx) {
    r <- nrow(Tc)
    Cs <- Tc %*% (diag(2) %x% (rd$s2[j] * Ainv / 3)) %*% t(Tc)
    Ct <- Tc %*% (diag(2) %x% (rd$tau2[j] * rd$Sigma0 / 3)) %*% t(Tc)
    sh <- sum(solve(Cs + Ct) * Cs) / r
    nu <- 1 / (sh^2 / rd$nuS[j] + (1 - sh)^2 / rd$nuTau[j])
    b <- md$coef[j, idx]
    c(
      p = stats::pf(drop(b %*% solve(Cs + Ct) %*% b) / r, r, nu, lower.tail = FALSE),
      nu = nu
    )
  }
  hA <- vapply(1:150, satt, numeric(2), Tc = TA, idx = 3:4)
  hR <- vapply(1:150, satt, numeric(2), Tc = rbind(TA, TB), idx = 3:6)
  expect_equal(res$pA, hA["p", ])
  expect_equal(res$pRhythm, hR["p", ])
  expect_equal(unname(md$df), unname(hR["nu", ]))
})

test_that("tests with an individual x basis effect are calibrated, the plain fit is not", {
  set.seed(11)
  nf <- 500
  sdTrue <- 0.15 * sqrt(8 / stats::rchisq(nf, 8))
  se <- simulateCurves(nf,
    nRep = 3, individualSD = sdTrue,
    prop = c(arrhythmic = 0.5, same = 0.5, change = 0, gain = 0, loss = 0)
  )
  arr <- SummarizedExperiment::rowData(se)$truth == "arrhythmic"
  r1 <- compareCurves(se, individual = "individual", method = "test", ruv = FALSE)
  r0 <- compareCurves(se, method = "test", ruv = FALSE)
  ## group difference in all features, rhythm in the arrhythmic ones
  expect_lt(mean(r1$pDiff < 0.05), 0.1)
  expect_lt(mean(r1$pRhythm[arr] < 0.05), 0.1)
  expect_gt(mean(r0$pDiff < 0.05), 0.12)
  expect_gt(mean(r0$pRhythm[arr] < 0.05), 0.2)
  expect_gt(cor(log(sdTrue), log(r1$sdIndividual)), 0.3)
  ## mash with the corrected covariance calls no false differences
  r2 <- suppressWarnings(compareCurves(se, individual = "individual"))
  expect_equal(sum(r2$category %in% c("change", "gain", "loss")), 0)
})

test_that("without repeated individuals the fit is unchanged", {
  set.seed(3)
  se <- simulateCurves(150, nRep = 1)
  se$plant <- paste0("p", seq_len(ncol(se)))
  for (m in c("test", "mash")) {
    r0 <- compareCurves(se, method = m)
    r1 <- compareCurves(se, method = m, individual = "plant")
    expect_identical(as.data.frame(r1), as.data.frame(r0))
    drop <- c("individual", "random")
    m0 <- S4Vectors::metadata(r0)
    m1 <- S4Vectors::metadata(r1)
    expect_identical(m1[setdiff(names(m1), drop)], m0[setdiff(names(m0), drop)])
    expect_match(m1$random$why, "no repeated individuals")
    expect_null(m1$outlierIndividuals)
  }
})

test_that("a planted atypical individual is the only one flagged", {
  set.seed(21)
  se <- simulateCurves(300,
    nRep = 4, individualSD = 0.05,
    prop = c(arrhythmic = 0.5, same = 0.5, change = 0, gain = 0, loss = 0)
  )
  expect_no_warning(
    r <- compareCurves(se, individual = "individual", method = "test", ruv = FALSE)
  )
  o <- S4Vectors::metadata(r)$outlierIndividuals
  expect_equal(o$nLib, rep(12L, 8))
  expect_false(any(o$flagged))
  ## a level shift of 2^0.6 in half the features of one individual
  y <- SummarizedExperiment::assay(se)
  i <- which(se$individual == "B4")
  hit <- seq_len(nrow(y)) %% 2 == 0
  y[hit, i] <- round(y[hit, i] * 2^0.6)
  SummarizedExperiment::assay(se) <- y
  expect_warning(
    r <- compareCurves(se, individual = "individual", method = "test", ruv = FALSE),
    "B4"
  )
  o <- S4Vectors::metadata(r)$outlierIndividuals
  expect_equal(o$individual[o$flagged], "B4")
})

test_that("individual is validated", {
  set.seed(1)
  se <- simulateCurves(30, nRep = 3, individualSD = 0.1)
  expect_error(
    compareCurves(se, individual = "individual", method = "select"), "select"
  )
  expect_error(compareCurves(se, individual = "nope"), "colData column")
  se$both <- paste0("i", rep(1:3, length.out = ncol(se)))
  expect_error(compareCurves(se, individual = "both"), "nested")
  expect_error(
    compareCurves(se, individual = "individual", batch = "individual"), "same factor"
  )
  se$two <- ifelse(se$group == "A", "a", "b")
  expect_error(compareCurves(se, individual = "two"), "three")
})

test_that("an individual sampled over part of the course is warned about and left out of the moments", {
  set.seed(11)
  se <- simulateCurves(300, nRep = 4, individualSD = 0.3)
  ## drop the second half of the day for one individual
  u <- levels(factor(se$individual))[1]
  se <- se[, !(se$individual == u & se$time >= 12)]
  expect_warning(r <- compareCurves(se, individual = "individual", method = "test", ruv = FALSE),
    "not sampled over part of the time course")
})

test_that("trend with a B-spline basis stops with a clear message", {
  se <- simulateCurves(50)
  expect_error(compareCurves(se, basis = timeBasis("bspline", df = 5), trend = TRUE), "redundant")
})

test_that("fewer than three individuals in a group is warned about", {
  set.seed(12)
  se <- simulateCurves(100, nRep = 2, individualSD = 0.3)
  expect_warning(compareCurves(se, individual = "individual", method = "test", ruv = FALSE),
    "fewer than three individuals in a group")
})
