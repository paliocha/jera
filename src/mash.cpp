// Mixture-of-normals likelihoods and posteriors for multivariate adaptive
// shrinkage with a separate error covariance per feature (mashr's
// compiled code only handles a common one). Matrices are R x R with R
// small (one per basis function), so the cost is per-pair overhead: the
// Cholesky factorisation and solves below work in place on preallocated
// buffers instead of allocating Eigen temporaries for every pair.
// Features are independent, so loops over them run in parallel with
// OpenMP where available (nthreads); each thread has its own buffers, and
// sums over features are taken in feature order, so results are identical
// for any number of threads. No R API is called inside parallel regions.

#include <Rcpp.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <cmath>
#include <vector>
#include <algorithm>
#include <R_ext/Applic.h>
#include <Rmath.h>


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
                              const Rcpp::NumericVector& U, int nthreads = 1) {
    const int J = Z.nrow(), R = Z.ncol(), RR = R * R, P = U.size() / RR;
    const double c = R * std::log(2 * M_PI), ninf = R_NegInf;
    const double *zp = Z.begin(), *vp = V.begin(), *upp = U.begin();
    Rcpp::NumericMatrix out(J, P);
    double* op = out.begin();
#pragma omp parallel num_threads(nthreads)
    {
        std::vector<double> a(RR), y(R);
#pragma omp for schedule(static)
        for (int j = 0; j < J; ++j) {
            const double* vj = vp + (size_t) j * RR;
            for (int p = 0; p < P; ++p) {
                const double* up = upp + (size_t) p * RR;
                for (int k = 0; k < RR; ++k) a[k] = up[k] + vj[k];
                for (int r = 0; r < R; ++r) y[r] = zp[j + (size_t) r * J];
                const double logdet = cholLogdet(a.data(), R);
                // not positive definite: this component cannot have
                // produced z_j (its posterior weight becomes 0)
                if (std::isnan(logdet)) {
                    op[j + (size_t) p * J] = ninf;
                    continue;
                }
                cholSolve(a.data(), y.data(), R, false);
                double q = 0;
                for (int r = 0; r < R; ++r) q += y[r] * y[r];
                op[j + (size_t) p * J] = -0.5 * (c + logdet + q);
            }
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
                                     const Rcpp::NumericMatrix& W,
                                     int nthreads = 1) {
    const int J = Z.nrow(), R = Z.ncol(), RR = R * R, P = U.size() / RR;
    const double *zp = Z.begin(), *vp = V.begin(), *upp = U.begin(),
                 *wp = W.begin();
    Rcpp::NumericMatrix out(J, R);
    double* op = out.begin();
#pragma omp parallel num_threads(nthreads)
    {
        std::vector<double> a(RR), x(R);
#pragma omp for schedule(static)
        for (int j = 0; j < J; ++j) {
            const double* vj = vp + (size_t) j * RR;
            for (int p = 0; p < P; ++p) {
                const double w = wp[j + (size_t) p * J];
                if (w < 1e-10) continue;
                const double* up = upp + (size_t) p * RR;
                for (int k = 0; k < RR; ++k) a[k] = up[k] + vj[k];
                for (int r = 0; r < R; ++r) x[r] = zp[j + (size_t) r * J];
                if (std::isnan(cholLogdet(a.data(), R))) continue;
                cholSolve(a.data(), x.data(), R, true);
                for (int r = 0; r < R; ++r) {
                    double s = 0;
                    for (int m = 0; m < R; ++m) s += up[r + m * R] * x[m];
                    op[j + (size_t) r * J] += w * s;
                }
            }
        }
    }
    return out;
}

// Batched inverses of the R x R x J array A of symmetric matrices; slices
// that are not positive definite (or contain NaN) come back as NA.
// [[Rcpp::export(.cholInverse)]]
Rcpp::NumericVector cholInverse(const Rcpp::NumericVector& A, int nthreads = 1) {
    const Rcpp::IntegerVector dim = A.attr("dim");
    const int R = dim[0], RR = R * R, J = A.size() / RR;
    Rcpp::NumericVector out(A.size());
    out.attr("dim") = dim;
    const double* ap = A.begin();
    double* outp = out.begin();
    const double na = NA_REAL;
#pragma omp parallel num_threads(nthreads)
    {
        std::vector<double> a(RR);
#pragma omp for schedule(static)
        for (int j = 0; j < J; ++j) {
            std::copy(ap + (size_t) j * RR, ap + (size_t) (j + 1) * RR, a.begin());
            double* o = outp + (size_t) j * RR;
            if (std::isnan(cholLogdet(a.data(), R))) {
                std::fill(o, o + RR, na);
                continue;
            }
            for (int c = 0; c < R; ++c) {
                o[c + c * R] = 1;  // out is zero-initialised: solve for e_c
                cholSolve(a.data(), o + c * R, R, true);
            }
        }
    }
    return out;
}

// L_j C L_j' for every slice V_j = L_j L_j' of the R x R x J array V;
// slices that are not positive definite come back as NA.
// [[Rcpp::export(.scaleCov)]]
Rcpp::NumericVector scaleCov(const Rcpp::NumericVector& V,
                             const Rcpp::NumericMatrix& C, int nthreads = 1) {
    const Rcpp::IntegerVector dim = V.attr("dim");
    const int R = dim[0], RR = R * R, J = V.size() / RR;
    Rcpp::NumericVector out(V.size());
    out.attr("dim") = dim;
    const double *vp = V.begin(), *cp = C.begin();
    double* outp = out.begin();
    const double na = NA_REAL;
#pragma omp parallel num_threads(nthreads)
    {
        std::vector<double> l(RR);
#pragma omp for schedule(static)
        for (int j = 0; j < J; ++j) {
            std::copy(vp + (size_t) j * RR, vp + (size_t) (j + 1) * RR, l.begin());
            double* o = outp + (size_t) j * RR;
            if (std::isnan(cholLogdet(l.data(), R))) {
                std::fill(o, o + RR, na);
                continue;
            }
            for (int r = 0; r < R; ++r)
                for (int s = 0; s <= r; ++s) {
                    double v = 0;  // (L C L')_rs, L lower triangular
                    for (int a = 0; a <= r; ++a)
                        for (int b = 0; b <= s; ++b)
                            v += l[r + a * R] * cp[a + b * R] * l[s + b * R];
                    o[r + s * R] = o[s + r * R] = v;
                }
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
                       const Rcpp::NumericVector& lp, int nthreads = 1) {
    const int J = Z.nrow(), R = Z.ncol(), RR = R * R, P = U.size() / RR;
    const double c = R * std::log(2 * M_PI), ninf = R_NegInf;
    const double *zp = Z.begin(), *vp = V.begin(), *vsp = Vs.begin(),
                 *upp = U.begin(), *lpp = lp.begin();
    // each feature's contributions to M (2 RR), ws (P) and the log
    // likelihood (1) in its own slot, summed in feature order afterwards:
    // identical results for any number of threads
    const int S = 2 * RR + P + 1;
    std::vector<double> part((size_t) J * S, 0.0);
#pragma omp parallel num_threads(nthreads)
    {
        std::vector<double> l(RR), g(RR), e(R), y(R);
        std::vector<double> ch((size_t) P * RR), fw((size_t) P * R), ll(P);
#pragma omp for schedule(static)
        for (int j = 0; j < J; ++j) {
            double* acc = part.data() + (size_t) j * S;
            std::copy(vp + (size_t) j * RR, vp + (size_t) (j + 1) * RR, l.begin());
            if (std::isnan(cholLogdet(l.data(), R))) continue;
            const double* vs = vsp + (size_t) j * RR;
            // pass 1: likelihoods, keeping each Cholesky factor and forward
            // solve for the components that turn out to carry weight
            double mx = ninf;
            for (int p = 0; p < P; ++p) {
                const double* up = upp + (size_t) p * RR;
                double* a = ch.data() + (size_t) p * RR;
                for (int k = 0; k < RR; ++k) a[k] = up[k] + vs[k];
                const double logdet = cholLogdet(a, R);
                if (std::isnan(logdet)) {
                    ll[p] = ninf;
                    continue;
                }
                double* f = fw.data() + (size_t) p * R;
                for (int r = 0; r < R; ++r) f[r] = zp[j + (size_t) r * J];
                cholSolve(a, f, R, false);
                double q = 0;
                for (int r = 0; r < R; ++r) q += f[r] * f[r];
                ll[p] = lpp[p] - 0.5 * (c + logdet + q);
                if (ll[p] > mx) mx = ll[p];
            }
            if (!std::isfinite(mx)) continue;
            double rs = 0;
            for (int p = 0; p < P; ++p) rs += ll[p] = std::exp(ll[p] - mx);
            acc[2 * RR + P] += mx + std::log(rs);
            // pass 2: G_j = sum_p W_jp (S^-1 z z' S^-1 - S^-1), over the
            // components with weight only
            std::fill(g.begin(), g.end(), 0.0);
            for (int p = 0; p < P; ++p) {
                const double w = ll[p] / rs;
                acc[2 * RR + p] += w;
                if (w < 1e-10) continue;
                const double* a = ch.data() + (size_t) p * RR;
                const double* f = fw.data() + (size_t) p * R;
                for (int i = R - 1; i >= 0; --i) {  // backward: S^-1 z
                    double s = f[i];
                    for (int m = i + 1; m < R; ++m) s -= a[m + i * R] * y[m];
                    y[i] = s / a[i + i * R];
                }
                for (int col = 0; col < R; ++col) {  // columns of S^-1
                    std::fill(e.begin(), e.end(), 0.0);
                    e[col] = 1;
                    cholSolve(a, e.data(), R, true);
                    for (int r = 0; r < R; ++r)
                        g[r + col * R] += w * (y[r] * y[col] - e[r]);
                }
            }
            for (int r = 0; r < R; ++r)  // M_C += L' g L, M_E += g
                for (int s = 0; s < R; ++s) {
                    double v = 0;
                    for (int a2 = r; a2 < R; ++a2)
                        for (int b = s; b < R; ++b)
                            v += l[a2 + r * R] * g[a2 + b * R] * l[b + s * R];
                    acc[r + s * R] = v / J;
                    acc[RR + r + s * R] = g[r + s * R] / J;
                }
        }
    }
    Rcpp::NumericVector M(2 * RR), ws(P);
    M.attr("dim") = Rcpp::IntegerVector::create(R, R, 2);
    double total = 0;
    for (int j = 0; j < J; ++j) {  // feature order, as serially
        const double* acc = part.data() + (size_t) j * S;
        for (int k = 0; k < 2 * RR; ++k) M[k] += acc[k];
        for (int p = 0; p < P; ++p) ws[p] += acc[2 * RR + p];
        total += acc[2 * RR + P];
    }
    return Rcpp::List::create(Rcpp::Named("loglik") = total,
                              Rcpp::Named("ws") = ws, Rcpp::Named("M") = M);
}

// Eigen-decomposition of the symmetric R x R matrix a (destroyed) by cyclic
// Jacobi rotations: eigenvalues in d, eigenvectors in the columns of q.
static void jacobiEigen(double* a, double* d, double* q, int R) {
    for (int i = 0; i < R * R; ++i) q[i] = 0;
    for (int i = 0; i < R; ++i) q[i + i * R] = 1;
    for (int sweep = 0; sweep < 50; ++sweep) {
        double off = 0;
        for (int i = 0; i < R; ++i)
            for (int j = i + 1; j < R; ++j) off += a[i + j * R] * a[i + j * R];
        if (off < 1e-30) break;
        for (int p = 0; p < R; ++p)
            for (int r = p + 1; r < R; ++r) {
                const double apr = a[p + r * R];
                if (std::fabs(apr) < 1e-300) continue;
                const double th = (a[r + r * R] - a[p + p * R]) / (2 * apr);
                const double t = (th >= 0 ? 1 : -1) / (std::fabs(th) + std::sqrt(th * th + 1));
                const double c = 1 / std::sqrt(t * t + 1), s = t * c;
                for (int k = 0; k < R; ++k) {  // columns p, r
                    const double akp = a[k + p * R], akr = a[k + r * R];
                    a[k + p * R] = c * akp - s * akr;
                    a[k + r * R] = s * akp + c * akr;
                }
                for (int k = 0; k < R; ++k) {  // rows p, r
                    const double apk = a[p + k * R], ark = a[r + k * R];
                    a[p + k * R] = c * apk - s * ark;
                    a[r + k * R] = s * apk + c * ark;
                }
                for (int k = 0; k < R; ++k) {
                    const double qkp = q[k + p * R], qkr = q[k + r * R];
                    q[k + p * R] = c * qkp - s * qkr;
                    q[k + r * R] = s * qkp + c * qkr;
                }
            }
    }
    for (int i = 0; i < R; ++i) d[i] = a[i + i * R];
}

// P(sum_i lam_i (x_i + b_i)^2 > x), x_i iid N(0, 1), by Imhof's (1961)
// integral with R's QUADPACK on (0, Inf).
struct Imhof { const double *lam, *b2; int n; double x; };
static void imhofIntegrand(double* u, int m, void* ex) {
    const Imhof* h = static_cast<const Imhof*>(ex);
    for (int k = 0; k < m; ++k) {
        const double v = u[k];
        double th = -h->x * v, lr = 0;
        for (int i = 0; i < h->n; ++i) {
            const double lv = h->lam[i] * v, q = 1 + lv * lv;
            th += std::atan(lv) + h->b2[i] * lv / q;
            lr += 0.25 * std::log(q) + 0.5 * h->b2[i] * lv * lv / q;
        }
        u[k] = std::sin(0.5 * th) / (v * std::exp(lr));
    }
}
static double imhofUpper(const double* lam, const double* b2, int n, double x) {
    Imhof h{lam, b2, n, x};
    double bound = 0, res = 0, abserr = 0, epsabs = 1e-6, epsrel = 1e-5;
    int inf = 1, neval = 0, ier = 0, limit = 200, lenw = 4 * limit, last = 0;
    std::vector<int> iwork(limit);
    std::vector<double> work(lenw);
    Rdqagi(imhofIntegrand, &h, &bound, &inf, &epsabs, &epsrel, &res, &abserr,
           &neval, &ier, &limit, &lenw, &last, iwork.data(), work.data());
    const double p = 0.5 + res / M_PI;
    return p < 0 ? 0 : (p > 1 ? 1 : p);
}

// Saddlepoint (Lugannani-Rice; Kuonen 1999) CDF of sum lam_i (x_i + b_i)^2,
// x_i iid N(0, 1), b2 = b^2: fast, absolute error up to ~0.02.
static double spaCdf(const double* lam, const double* b2, int n, double x) {
    if (x <= 0) return 0;
    double lmax = 0, mean = 0;
    for (int i = 0; i < n; ++i) {
        lmax = std::max(lmax, lam[i]);
        mean += lam[i] * (1 + b2[i]);
    }
    double k1 = 0, k2 = 0;
    auto K = [&](double s) {  // cumulant generating function and derivatives
        double k = 0;
        k1 = k2 = 0;
        for (int i = 0; i < n; ++i) {
            const double a = 1 - 2 * lam[i] * s, l = lam[i];
            k += -0.5 * std::log(a) + l * b2[i] * s / a;
            k1 += l / a + l * b2[i] / (a * a);
            k2 += 2 * l * l / (a * a) + 4 * l * l * b2[i] / (a * a * a);
        }
        return k;
    };
    // Newton on K'(s) = x for s < 1 / (2 lmax), safeguarded by bisection
    double lo = -1e300, hi = 0.5 / lmax, s = 0;
    for (int it = 0; it < 100; ++it) {
        K(s);
        const double f = k1 - x;
        if (f > 0) hi = s; else lo = s;
        if (std::fabs(f) < 1e-12 * (1 + x)) break;
        double sn = s - f / k2;
        if (!(sn < hi && sn > lo)) {
            sn = lo < -1e299 ? (s < 0 ? 2 * s - 1 : -1) : 0.5 * (lo + hi);
        }
        s = sn;
    }
    const double k = K(s);
    if (std::fabs(s) < 1e-6 * (1 + 1 / lmax) || std::fabs(x - mean) < 1e-8 * mean) {
        double k3 = 0;  // at the mean: limit of Lugannani-Rice
        for (int i = 0; i < n; ++i) k3 += 8 * lam[i] * lam[i] * lam[i] * (1 + 3 * b2[i]);
        return 0.5 + k3 / (6 * std::sqrt(2 * M_PI) * std::pow(k2, 1.5));
    }
    const double w = (s > 0 ? 1 : -1) * std::sqrt(2 * (s * x - k)), u = s * std::sqrt(k2);
    const double p = R::pnorm(w, 0, 1, 1, 0) + R::dnorm(w, 0, 1, 0) * (1 / w - 1 / u);
    return p < 0 ? 0 : (p > 1 ? 1 : p);
}

// p-values for H0: ||theta_j|| >= delta given z_j ~ N(theta_j, V_j): the
// largest P(||z||^2 <= observed) over the boundary ||theta|| = delta, a
// generalised chi-square in the eigenbasis of V_j. Only the split of
// delta^2 over the eigen-directions matters, and the largest probability
// is attained with all of it on one direction (checked numerically
// against random splits), so the maximum is over the R directions.
// [[Rcpp::export(.equivP)]]
Rcpp::NumericVector equivP(const Rcpp::NumericMatrix& Z,
                           const Rcpp::NumericVector& V, double delta2,
                           int nthreads = 1) {
    const int J = Z.nrow(), R = Z.ncol(), RR = R * R;
    const double *zp = Z.begin(), *vp = V.begin();
    const double na = NA_REAL;
    Rcpp::NumericVector out(J);
    double* op = out.begin();
    std::vector<double> eig((size_t) J * R);  // positive eigenvalues
    std::vector<int> neig(J, 0);
    std::vector<double> obs(J);
    // the saddlepoint (in parallel) where the p-value is large anyway
#pragma omp parallel num_threads(nthreads)
    {
        std::vector<double> a(RR), lam(R), q(RR), b2(R);
#pragma omp for schedule(static)
        for (int j = 0; j < J; ++j) {
            double o = 0;
            bool ok = true;
            for (int r = 0; r < R; ++r) {
                const double z = zp[j + (size_t) r * J];
                o += z * z;
                ok = ok && std::isfinite(z);
            }
            std::copy(vp + (size_t) j * RR, vp + (size_t) (j + 1) * RR, a.begin());
            for (int k = 0; k < RR; ++k) ok = ok && std::isfinite(a[k]);
            if (!ok) {
                op[j] = na;
                continue;
            }
            jacobiEigen(a.data(), lam.data(), q.data(), R);
            double lmax = 0;
            for (int r = 0; r < R; ++r) lmax = std::max(lmax, lam[r]);
            int n = 0;
            for (int r = 0; r < R; ++r)
                if (lam[r] > 1e-12 * lmax) lam[n++] = lam[r];
            if (n == 1) {
                op[j] = R::pnchisq(o / lam[0], 1, delta2 / lam[0], 1, 0);
                continue;
            }
            double p = 0;
            for (int i = 0; i < n; ++i) {
                for (int r = 0; r < n; ++r) b2[r] = r == i ? delta2 / lam[r] : 0;
                p = std::max(p, spaCdf(lam.data(), b2.data(), n, o));
            }
            op[j] = p;
            if (p < 0.3) {  // refine exactly below
                neig[j] = n;
                obs[j] = o;
                std::copy(lam.begin(), lam.begin() + n, eig.begin() + (size_t) j * R);
            }
        }
    }
    // Imhof's exact integral where the p-value is small enough to matter
    // (serially: it calls R's QUADPACK)
    std::vector<double> b2(R);
    for (int j = 0; j < J; ++j) {
        const int n = neig[j];
        if (n == 0) continue;
        const double* lam = eig.data() + (size_t) j * R;
        double p = 0;
        for (int i = 0; i < n; ++i) {
            for (int r = 0; r < n; ++r) b2[r] = r == i ? delta2 / lam[r] : 0;
            p = std::max(p, 1 - imhofUpper(lam, b2.data(), n, obs[j]));
        }
        op[j] = p;
    }
    return out;
}

// Local false sign rates of linear functionals a_t' theta_j (rows of A,
// T x R) under the mixture posterior sum_p W_jp N(theta; m_jp, S_jp),
// m = U_p (U_p + V_j)^-1 z_j, S = U_p - U_p (U_p + V_j)^-1 U_p:
// lfsr_jt = min(P(a_t' theta <= 0), P(a_t' theta >= 0)), with a point mass
// at 0 counted on both sides. Returns J x T.
// [[Rcpp::export(.mixLfsr)]]
Rcpp::NumericMatrix mixLfsr(const Rcpp::NumericMatrix& Z,
                            const Rcpp::NumericVector& V,
                            const Rcpp::NumericVector& U,
                            const Rcpp::NumericMatrix& W,
                            const Rcpp::NumericMatrix& A, int nthreads = 1) {
    const int J = Z.nrow(), R = Z.ncol(), RR = R * R, P = U.size() / RR,
              T = A.nrow();
    const double *zp = Z.begin(), *vp = V.begin(), *upp = U.begin(),
                 *wp = W.begin(), *ap = A.begin();
    Rcpp::NumericMatrix out(J, T);
    double* op = out.begin();
#pragma omp parallel num_threads(nthreads)
    {
        std::vector<double> a(RR), x(R), m(R), e(R), sp(RR), pos(T), neg(T);
#pragma omp for schedule(static)
        for (int j = 0; j < J; ++j) {
            const double* vj = vp + (size_t) j * RR;
            std::fill(pos.begin(), pos.end(), 0.0);
            std::fill(neg.begin(), neg.end(), 0.0);
            double wsum = 0;
            for (int p = 0; p < P; ++p) {
                const double w = wp[j + (size_t) p * J];
                if (w < 1e-8) continue;
                wsum += w;
                const double* up = upp + (size_t) p * RR;
                for (int k = 0; k < RR; ++k) a[k] = up[k] + vj[k];
                if (std::isnan(cholLogdet(a.data(), R))) continue;
                for (int r = 0; r < R; ++r) x[r] = zp[j + (size_t) r * J];
                cholSolve(a.data(), x.data(), R, true);
                for (int r = 0; r < R; ++r) {
                    double s = 0;
                    for (int k = 0; k < R; ++k) s += up[r + k * R] * x[k];
                    m[r] = s;
                }
                for (int c = 0; c < R; ++c) {
                    for (int r = 0; r < R; ++r) e[r] = up[r + c * R];
                    cholSolve(a.data(), e.data(), R, true);
                    for (int r = 0; r < R; ++r) {
                        double s = 0;
                        for (int k = 0; k < R; ++k) s += up[r + k * R] * e[k];
                        sp[r + c * R] = up[r + c * R] - s;
                    }
                }
                double umax = 0;
                for (int r = 0; r < R; ++r) umax = std::max(umax, up[r + r * R]);
                for (int t = 0; t < T; ++t) {
                    double mu = 0, v = 0, a2 = 0;
                    for (int r = 0; r < R; ++r) {
                        const double atr = ap[t + (size_t) r * T];
                        mu += atr * m[r];
                        a2 += atr * atr;
                        double s = 0;
                        for (int k = 0; k < R; ++k) s += sp[r + k * R] * ap[t + (size_t) k * T];
                        v += atr * s;
                    }
                    // zero on the scale of the prior along a_t (rounding
                    // leaves ~1e-17 where a component fixes a_t' theta = 0)
                    const double vref = a2 * umax;
                    if (std::fabs(mu) <= 1e-8 * std::sqrt(vref)) mu = 0;
                    if (v > 1e-12 * vref) {
                        const double pp = R::pnorm(mu / std::sqrt(v), 0, 1, 1, 0);
                        pos[t] += w * pp;
                        neg[t] += w * (1 - pp);
                    } else if (mu > 0) {
                        pos[t] += w;
                    } else if (mu < 0) {
                        neg[t] += w;
                    }  // exactly 0 (e.g. equal curves): on neither side
                }
            }
            // P(<= 0) = wsum - pos, P(>= 0) = wsum - neg
            for (int t = 0; t < T; ++t)
                op[j + (size_t) t * J] = std::min(wsum - pos[t], wsum - neg[t]) / wsum;
        }
    }
    return out;
}
