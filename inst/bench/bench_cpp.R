# Benchmark and regression harness for the C++ layer (src/mash.cpp).
# Rscript inst/bench/bench_cpp.R [baseline]
#   baseline: save reference outputs to inst/bench/ref.rds
#   otherwise: compare outputs with the reference and print timings.
suppressMessages(devtools::load_all(
    rprojroot::find_package_root_file(),
    quiet = TRUE
))
mode <- commandArgs(TRUE)[1]
ref_file <- file.path(rprojroot::find_package_root_file(), "inst/bench/ref.rds")

make <- function(J, R, P, seed) {
    set.seed(seed)
    V <- array(0, c(R, R, J))
    for (j in seq_len(J)) {
        A <- matrix(rnorm(R * R, sd = 0.3), R)
        V[,, j] <- crossprod(A) + diag(R)
    }
    U <- array(0, c(R, R, P)) # null component first, as in .mixFit
    for (p in 2:P) {
        U[,, p] <- tcrossprod(rnorm(R)) * 2^(p %% 9 - 4)
    }
    Z <- matrix(rnorm(J * R, sd = 2), J)
    ## edge cases: a NaN covariance slice and a non-PD component
    V[1, 1, 7] <- NaN
    U[,, P] <- -diag(R)
    list(Z = Z, V = V, U = U)
}
time <- function(f, n = 5) {
    median(vapply(seq_len(n), function(i) system.time(f())[["elapsed"]], 1))
}

cases <- list(
    small = c(J = 20000, R = 2, P = 150),
    mid = c(J = 20000, R = 4, P = 150),
    large = c(J = 10000, R = 8, P = 150)
)
out <- list()
for (nm in names(cases)) {
    k <- cases[[nm]]
    d <- make(k[["J"]], k[["R"]], k[["P"]], seed = k[["R"]])
    ll <- .mixLoglik(d$Z, d$V, d$U)
    W <- exp(ll - apply(ll, 1, max))
    W[!is.finite(W)] <- 0
    W <- W / pmax(rowSums(W), 1e-300)
    pm <- .mixPosteriorMean(d$Z, d$V, d$U, W)
    inv <- .cholInverse(d$V)
    out[[nm]] <- list(ll = ll, pm = pm, inv = inv)
    cat(sprintf(
        "%-6s J=%5d R=%d P=%d  loglik %.3fs  postmean %.3fs  inverse %.4fs\n",
        nm,
        k[["J"]],
        k[["R"]],
        k[["P"]],
        time(function() .mixLoglik(d$Z, d$V, d$U)),
        time(function() .mixPosteriorMean(d$Z, d$V, d$U, W)),
        time(function() .cholInverse(d$V))
    ))
}

if (identical(mode, "baseline")) {
    saveRDS(out, ref_file)
    cat("reference saved\n")
} else {
    ref <- readRDS(ref_file)
    worst <- 0
    for (nm in names(ref)) {
        for (f in names(ref[[nm]])) {
            a <- out[[nm]][[f]]
            b <- ref[[nm]][[f]]
            same_na <- identical(is.na(a), is.na(b)) &&
                identical(is.infinite(a), is.infinite(b))
            fin <- is.finite(b)
            rel <- max(abs(a[fin] - b[fin]) / pmax(abs(b[fin]), 1))
            worst <- max(worst, rel)
            if (!same_na || rel > 1e-10) {
                cat(sprintf(
                    "MISMATCH %s/%s: same NA/Inf pattern=%s, max rel err=%.3g\n",
                    nm,
                    f,
                    same_na,
                    rel
                ))
            }
        }
    }
    cat(sprintf("max relative difference vs reference: %.3g\n", worst))
}
