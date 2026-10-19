test_that("periodic bases are periodic and spline bases have full rank", {
  t <- c(0, 5.5, 13, 23.9)
  for (type in c("fourier", "pbspline")) {
    b <- timeBasis(type, K = 2)
    expect_equal(.evalBasis(b, t), .evalBasis(b, t + 24))
  }
  b <- timeBasis("bspline", df = 4, range = c(0, 48))
  B <- .evalBasis(b, seq(0, 48, by = 4))
  expect_equal(dim(B), c(13L, 4L))
  expect_equal(qr(cbind(1, B))$rank, 5L)
})

test_that("registered shift recovers a known phase difference", {
  b <- timeBasis("fourier", period = 24)
  w <- 2 * pi / 24
  coefs <- function(a, ph) cbind(a * cos(w * ph), a * sin(w * ph))
  e <- .curveEffects(b, coefs(1, 6), coefs(1, 10), ngrid = 96)
  expect_equal(e$shift, 4)
  expect_equal(e$ampA, 1, tolerance = 1e-3)
  expect_lt(e$l2Registered, 1e-6)
})

test_that("both methods and engines find true DiffR with few false hits", {
  set.seed(42)
  se <- simulateCurves(300)
  truth <- SummarizedExperiment::rowData(se)$truth
  for (engine in c("edgeR", "DESeq2")) {
    for (method in c("test", "select")) {
      res <- suppressMessages(
        compareCurves(se, engine = engine, method = method)
      )
      hit <- res$category %in% c("change", "gain", "loss")
      trueDiff <- truth %in% c("change", "gain", "loss")
      expect_gt(mean(trueDiff[hit]), 0.9)
      expect_gt(mean(hit[trueDiff]), 0.8)
    }
  }
  w <- as.matrix(compareCurves(se, method = "select")[, paste0(
    "w_",
    c("arrhythmic", "same", "change", "gain", "loss")
  )])
  expect_equal(unname(rowSums(w)), rep(1, nrow(w)))
})

test_that("no DiffR is called when both groups share rhythms", {
  set.seed(7)
  se <- simulateCurves(300, prop = c(
    arrhythmic = 0.5, same = 0.5,
    change = 0, gain = 0, loss = 0
  ))
  res <- compareCurves(se)
  rhythmic <- res$category != "arrhythmic"
  expect_lt(mean(res$category[rhythmic] != "same"), 0.05)
})

test_that("inputs are validated", {
  set.seed(1)
  se <- simulateCurves(20)
  expect_error(compareCurves(se, time = "group"), "numeric")
  SummarizedExperiment::assay(se)[1, ] <- 0L
  expect_error(compareCurves(se), "zero counts")
})

test_that("L2 summaries are exact integrals over the time domain", {
  ## Gram matrix by quadrature matches a fine Riemann sum
  for (b in list(
    timeBasis("pbspline", df = 5),
    timeBasis("bspline", df = 6, range = c(0, 44))
  )) {
    q <- .quadrature(b)
    Bq <- .evalBasis(b, q$t)
    r <- if (b$type == "pbspline") c(0, 24) else b$range
    tf <- seq(r[1], r[2], length.out = 2e5)
    Bf <- .evalBasis(b, tf)
    expect_equal(crossprod(Bq, q$w * Bq), crossprod(Bf) * diff(r) / 2e5,
      tolerance = 1e-4
    )
  }
  ## ||cos||_L2 over one period, normalised, is 1/sqrt(2)
  e <- .curveEffects(timeBasis("fourier"), cbind(1, 0), cbind(0, 0), 96)
  expect_equal(e$l2, 1 / sqrt(2))
})

test_that("functional PCA is orthonormal in L2 and reconstructs curves", {
  set.seed(3)
  se <- simulateCurves(300)
  ## B-splines: coefficient-space PCA would not be orthonormal in L2
  res <- compareCurves(se, basis = timeBasis("bspline", df = 6))
  fp <- functionalPCA(res, nComp = 6, ngrid = 2e4)
  H <- fp$harmonics
  expect_equal(crossprod(H) / nrow(H), diag(ncol(H)),
    tolerance = 1e-3, ignore_attr = TRUE
  )
  expect_equal(sum(fp$varExplained), 1)

  ## cosinor curves span exactly two dimensions; scores reconstruct them
  res <- compareCurves(se)
  fp <- functionalPCA(res, nComp = 2)
  expect_equal(sum(fp$varExplained), 1)
  i <- which(res$category %in% c("change", "gain", "loss"))[1]
  cf <- S4Vectors::metadata(res)$coef[i, ]
  Bg <- .evalBasis(timeBasis(), fp$grid)
  d <- Bg %*% (cf[5:6] - cf[3:4])
  expect_equal(drop(fp$meanCurve + fp$harmonics %*% fp$scores[1, ]),
    drop(d - mean(d)),
    tolerance = 1e-8, ignore_attr = TRUE
  )
})
