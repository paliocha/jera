## Fabricated fit: difference curves of J features from known shapes
## (columns of `shapes`, cos1 cos2 sin1 sin2 coefficients), lognormal
## amplitudes and error covariances whose scale varies 20-fold.
fakeFit <- function(
    J,
    shapes,
    wts,
    sdrange = c(0.03, 0.6),
    amp = 0.15,
    seed = 1
) {
    set.seed(seed)
    truth <- sample(ncol(shapes), J, TRUE, wts)
    s <- exp(stats::runif(J, log(sdrange[1]), log(sdrange[2])))
    coef <- matrix(0, J, 10)
    vcov <- array(0, c(J, 10, 10))
    for (j in seq_len(J)) {
        Q <- crossprod(matrix(stats::rnorm(16), 4)) / 4 + diag(4)
        vcov[j, 7:10, 7:10] <- Q * s[j]^2
        coef[j, 7:10] <- shapes[, truth[j]] *
            exp(stats::rnorm(1, 0, amp)) +
            drop(stats::rnorm(4) %*% chol(Q)) * s[j]
    }
    res <- S4Vectors::DataFrame(
        category = factor(rep("change", J)),
        row.names = paste0("g", seq_len(J))
    )
    ## `filtered`: the names of the features in the order of the fit, as
    ## every result of compareCurves() holds them (#206)
    S4Vectors::metadata(res) <- list(
        basis = timeBasis("fourier", K = 2),
        coef = coef,
        vcov = vcov,
        ## covariances that are known: infinitely many degrees of freedom
        df = rep(Inf, J),
        filtered = stats::setNames(rep(FALSE, J), rownames(res))
    )
    list(res = res, truth = truth)
}

ari <- function(a, b) {
    t <- table(a, b)
    s <- function(x) sum(choose(x, 2))
    e <- s(rowSums(t)) * s(colSums(t)) / choose(sum(t), 2)
    (s(t) - e) / ((s(rowSums(t)) + s(colSums(t))) / 2 - e)
}

w <- 2 * pi / 24
shapes <- cbind(
    c(1, 0, 0, 0.3),
    c(cos(8 * w), 0.3, sin(8 * w), 0),
    c(cos(16 * w), -0.3, sin(16 * w), 0.3)
)
