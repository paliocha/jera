## Translation registration on a bounded window (Ramsay and Li 1998): for
## the curves fA, fB (ngrid x J, on a grid of step h) the lag k, |k| <= m,
## minimising the mean over the common support of (fA(t) - fB(t + kh) - c_k)^2,
## c_k the mean difference there, so that levels do not drive the shift.
## Positive: B is later. Linear cross-correlations by FFT of the zero-padded
## curves, overlap sums by cumulative sums, the minimum refined by a
## parabola through the best lag and its neighbours (a minimum at +-m is
## not refined). Returns shift (time units) and l2Registered (root of the
## minimum). Riemann sums on the grid (end weights ignored, error O(h^2)
## for smooth curves). Processed in chunks of features to bound memory.
.shiftWindow <- function(fA, fB, m, h) {
  n <- nrow(fA)
  k <- -m:m
  kp <- pmax(k, 0)
  kn <- pmax(-k, 0)
  nk <- n - abs(k)
  ## overlap sums of x over a's (lo, hi) rows: cumulative sums from 0
  over <- function(x, lo, hi) {
    cs <- rbind(0, apply(x, 2, cumsum))
    cs[hi + 1L, , drop = FALSE] - cs[lo, , drop = FALSE]
  }
  one <- function(a, b) {
    z <- matrix(0, n, ncol(a))
    cc <- Re(stats::mvfft(Conj(stats::mvfft(rbind(a, z))) * stats::mvfft(rbind(b, z)),
      inverse = TRUE
    ))[k %% (2 * n) + 1L, , drop = FALSE] / (2 * n)
    d <- (over(a^2, 1L + kn, n - kp) + over(b^2, 1L + kp, n - kn) - 2 * cc -
      (over(a, 1L + kn, n - kp) - over(b, 1L + kp, n - kn))^2 / nk) / nk
    s0 <- max.col(-t(d), ties.method = "first")
    at <- function(o) d[cbind(pmin(pmax(s0 + o, 1L), 2L * m + 1L), seq_along(s0))]
    dm <- at(-1L)
    d0 <- at(0L)
    dp <- at(1L)
    den <- dm - 2 * d0 + dp
    delta <- pmin(pmax(0.5 * (dm - dp) / den, -0.5), 0.5)
    delta[which(!(den > 0) | s0 == 1L | s0 == 2L * m + 1L)] <- 0
    data.frame(
      shift = (s0 - m - 1 + delta) * h,
      l2Registered = sqrt(pmax(d0 - 0.25 * (dm - dp) * delta, 0))
    )
  }
  j <- seq_len(ncol(fA))
  do.call(rbind, lapply(split(j, ceiling(j / 5000)), function(i) {
    one(fA[, i, drop = FALSE], fB[, i, drop = FALSE])
  }))
}
