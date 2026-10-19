// Mixture-of-normals likelihoods and posteriors for multivariate adaptive
// shrinkage with a separate error covariance per feature (mashr's
// compiled code only handles a common one). Matrices are R x R with R
// small (one per basis function), so the cost is per-pair overhead: the
// Cholesky factorisation and solves below work in place on preallocated
// buffers instead of allocating Eigen temporaries for every pair.

#include <Rcpp.h>
#include <cmath>
#include <vector>

// In-place lower Cholesky of the R x R column-major matrix a; returns
// log det, or NaN if a is not positive definite.
static double cholLogdet(double* a, int R) {
    double logdet = 0;
    for (int k = 0; k < R; ++k) {
        double d = a[k + k * R];
        for (int m = 0; m < k; ++m) d -= a[k + m * R] * a[k + m * R];
        if (!(d > 0)) return NAN;  // also catches NaN entries
        d = std::sqrt(d);
        a[k + k * R] = d;
        logdet += 2 * std::log(d);
        for (int i = k + 1; i < R; ++i) {
            double s = a[i + k * R];
            for (int m = 0; m < k; ++m) s -= a[i + m * R] * a[k + m * R];
            a[i + k * R] = s / d;
        }
    }
    return logdet;
}

// Solve L y = b (forward) then, if full, L' x = y (backward), in place.
static void cholSolve(const double* l, double* b, int R, bool full) {
    for (int i = 0; i < R; ++i) {
        for (int m = 0; m < i; ++m) b[i] -= l[i + m * R] * b[m];
        b[i] /= l[i + i * R];
    }
    if (!full) return;
    for (int i = R - 1; i >= 0; --i) {
        for (int m = i + 1; m < R; ++m) b[i] -= l[m + i * R] * b[m];
        b[i] /= l[i + i * R];
    }
}

// Z: J x R effects; V: R x R x J error covariances; U: R x R x P prior
// covariances. Returns the J x P matrix of log N(z_j; 0, U_p + V_j).
// [[Rcpp::export(.mixLoglik)]]
Rcpp::NumericMatrix mixLoglik(const Rcpp::NumericMatrix& Z,
                              const Rcpp::NumericVector& V,
                              const Rcpp::NumericVector& U) {
    const int J = Z.nrow(), R = Z.ncol(), RR = R * R, P = U.size() / RR;
    const double c = R * std::log(2 * M_PI);
    std::vector<double> a(RR), y(R);
    Rcpp::NumericMatrix out(J, P);
    for (int j = 0; j < J; ++j) {
        const double* vj = V.begin() + j * RR;
        for (int p = 0; p < P; ++p) {
            const double* up = U.begin() + p * RR;
            for (int k = 0; k < RR; ++k) a[k] = up[k] + vj[k];
            for (int r = 0; r < R; ++r) y[r] = Z(j, r);
            const double logdet = cholLogdet(a.data(), R);
            // not positive definite: this component cannot have produced
            // z_j (its posterior weight becomes 0)
            if (std::isnan(logdet)) {
                out(j, p) = R_NegInf;
                continue;
            }
            cholSolve(a.data(), y.data(), R, false);
            double q = 0;
            for (int r = 0; r < R; ++r) q += y[r] * y[r];
            out(j, p) = -0.5 * (c + logdet + q);
        }
    }
    return out;
}

// Posterior mean sum_p W_jp U_p (U_p + V_j)^-1 z_j, skipping components
// with negligible posterior weight W_jp.
// [[Rcpp::export(.mixPosteriorMean)]]
Rcpp::NumericMatrix mixPosteriorMean(const Rcpp::NumericMatrix& Z,
                                     const Rcpp::NumericVector& V,
                                     const Rcpp::NumericVector& U,
                                     const Rcpp::NumericMatrix& W) {
    const int J = Z.nrow(), R = Z.ncol(), RR = R * R, P = U.size() / RR;
    std::vector<double> a(RR), x(R);
    Rcpp::NumericMatrix out(J, R);
    for (int j = 0; j < J; ++j) {
        const double* vj = V.begin() + j * RR;
        for (int p = 0; p < P; ++p) {
            if (W(j, p) < 1e-10) continue;
            const double* up = U.begin() + p * RR;
            for (int k = 0; k < RR; ++k) a[k] = up[k] + vj[k];
            for (int r = 0; r < R; ++r) x[r] = Z(j, r);
            if (std::isnan(cholLogdet(a.data(), R))) continue;
            cholSolve(a.data(), x.data(), R, true);
            for (int r = 0; r < R; ++r) {
                double s = 0;
                for (int m = 0; m < R; ++m) s += up[r + m * R] * x[m];
                out(j, r) += W(j, p) * s;
            }
        }
    }
    return out;
}

// Batched inverses of the R x R x J array A of symmetric matrices; slices
// that are not positive definite (or contain NaN) come back as NA.
// [[Rcpp::export(.cholInverse)]]
Rcpp::NumericVector cholInverse(const Rcpp::NumericVector& A) {
    const Rcpp::IntegerVector dim = A.attr("dim");
    const int R = dim[0], RR = R * R, J = A.size() / RR;
    Rcpp::NumericVector out(A.size());
    out.attr("dim") = dim;
    std::vector<double> a(RR);
    for (int j = 0; j < J; ++j) {
        std::copy(A.begin() + j * RR, A.begin() + (j + 1) * RR, a.begin());
        double* o = out.begin() + j * RR;
        if (std::isnan(cholLogdet(a.data(), R))) {
            std::fill(o, o + RR, NA_REAL);
            continue;
        }
        for (int c = 0; c < R; ++c) {
            o[c + c * R] = 1;  // out is zero-initialised: solve for e_c
            cholSolve(a.data(), o + c * R, R, true);
        }
    }
    return out;
}
