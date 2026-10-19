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

// L_j C L_j' for every slice V_j = L_j L_j' of the R x R x J array V;
// slices that are not positive definite come back as NA.
// [[Rcpp::export(.scaleCov)]]
Rcpp::NumericVector scaleCov(const Rcpp::NumericVector& V,
                             const Rcpp::NumericMatrix& C) {
    const Rcpp::IntegerVector dim = V.attr("dim");
    const int R = dim[0], RR = R * R, J = V.size() / RR;
    Rcpp::NumericVector out(V.size());
    out.attr("dim") = dim;
    std::vector<double> l(RR);
    for (int j = 0; j < J; ++j) {
        std::copy(V.begin() + j * RR, V.begin() + (j + 1) * RR, l.begin());
        double* o = out.begin() + j * RR;
        if (std::isnan(cholLogdet(l.data(), R))) {
            std::fill(o, o + RR, NA_REAL);
            continue;
        }
        for (int r = 0; r < R; ++r)
            for (int s = 0; s <= r; ++s) {
                double v = 0;  // (L C L')_rs, L lower triangular
                for (int a = 0; a <= r; ++a)
                    for (int b = 0; b <= s; ++b)
                        v += l[r + a * R] * C(a, b) * l[s + b * R];
                o[r + s * R] = o[s + r * R] = v;
            }
    }
    return out;
}

// Objective and gradient pieces for fitting the null covariance in one
// pass (see .mixFit): with S_jp = U_p + Vs_j and log weights lp, the log
// likelihood sum_j log sum_p exp(lp_p + log N(z_j; 0, S_jp)), the column
// sums of the posterior weights W, and the gradient directions for
// Vs_j = L_j C L_j' + E (V_j = L_j L_j'): M_C = mean_j L_j' G_j L_j and
// M_E = mean_j G_j, G_j = sum_p W_jp (S^-1 z z' S^-1 - S^-1); R x R x 2.
// [[Rcpp::export(.nullObjGrad)]]
Rcpp::List nullObjGrad(const Rcpp::NumericMatrix& Z,
                       const Rcpp::NumericVector& V,
                       const Rcpp::NumericVector& Vs,
                       const Rcpp::NumericVector& U,
                       const Rcpp::NumericVector& lp) {
    const int J = Z.nrow(), R = Z.ncol(), RR = R * R, P = U.size() / RR;
    const double c = R * std::log(2 * M_PI);
    std::vector<double> l(RR), a(RR), g(RR), e(R);
    std::vector<double> y(P * R), si(P * RR), ll(P);
    Rcpp::NumericVector M(2 * RR), ws(P);
    M.attr("dim") = Rcpp::IntegerVector::create(R, R, 2);
    double total = 0;
    for (int j = 0; j < J; ++j) {
        std::copy(V.begin() + j * RR, V.begin() + (j + 1) * RR, l.begin());
        if (std::isnan(cholLogdet(l.data(), R))) continue;
        const double* vs = Vs.begin() + j * RR;
        double mx = R_NegInf;
        for (int p = 0; p < P; ++p) {
            const double* up = U.begin() + p * RR;
            for (int k = 0; k < RR; ++k) a[k] = up[k] + vs[k];
            const double logdet = cholLogdet(a.data(), R);
            if (std::isnan(logdet)) {
                ll[p] = R_NegInf;
                continue;
            }
            double* yp = y.data() + p * R;
            for (int r = 0; r < R; ++r) yp[r] = Z(j, r);
            cholSolve(a.data(), yp, R, false);
            double q = 0;
            for (int r = 0; r < R; ++r) q += yp[r] * yp[r];
            ll[p] = lp[p] - 0.5 * (c + logdet + q);
            if (ll[p] > mx) mx = ll[p];
            for (int r = 0; r < R; ++r) yp[r] = Z(j, r);
            cholSolve(a.data(), yp, R, true);  // S^-1 z
            double* sp = si.data() + p * RR;
            for (int col = 0; col < R; ++col) {  // columns of S^-1
                std::fill(e.begin(), e.end(), 0.0);
                e[col] = 1;
                cholSolve(a.data(), e.data(), R, true);
                for (int r = 0; r < R; ++r) sp[r + col * R] = e[r];
            }
        }
        if (!std::isfinite(mx)) continue;
        double rs = 0;
        for (int p = 0; p < P; ++p) rs += ll[p] = std::exp(ll[p] - mx);
        total += mx + std::log(rs);
        std::fill(g.begin(), g.end(), 0.0);
        for (int p = 0; p < P; ++p) {
            const double w = ll[p] / rs;
            ws[p] += w;
            if (w < 1e-10) continue;
            const double* yp = y.data() + p * R;
            const double* sp = si.data() + p * RR;
            for (int col = 0; col < R; ++col)
                for (int r = 0; r < R; ++r)
                    g[r + col * R] += w * (yp[r] * yp[col] - sp[r + col * R]);
        }
        for (int r = 0; r < R; ++r)  // M_C += L' g L, M_E += g
            for (int s = 0; s < R; ++s) {
                double v = 0;
                for (int a2 = r; a2 < R; ++a2)
                    for (int b = s; b < R; ++b)
                        v += l[a2 + r * R] * g[a2 + b * R] * l[b + s * R];
                M[r + s * R] += v / J;
                M[RR + r + s * R] += g[r + s * R] / J;
            }
    }
    return Rcpp::List::create(Rcpp::Named("loglik") = total,
                              Rcpp::Named("ws") = ws, Rcpp::Named("M") = M);
}
