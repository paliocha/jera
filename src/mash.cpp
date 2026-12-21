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
#include <cstdint>
#include <random>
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

// The standard normal distribution function and density from the C++
// library: R's pnorm() and dnorm() are part of R's API, which is not
// called in a thread (#107). pnormStd(-x) is the upper tail.
static inline double pnormStd(double x) {
    return 0.5 * std::erfc(-x * M_SQRT1_2);
}
static inline double dnormStd(double x) {
    return M_1_SQRT_2PI * std::exp(-0.5 * x * x);
}

// Whether any of the n values is NaN (R's NA is one).
static inline bool anyNaN(const double* x, int n) {
    for (int k = 0; k < n; ++k)
        if (std::isnan(x[k])) return true;
    return false;
}

// the same for row j of a J x n matrix
static inline bool rowNaN(const double* x, int j, int J, int n) {
    for (int k = 0; k < n; ++k)
        if (std::isnan(x[j + (size_t) k * J])) return true;
    return false;
}

// n uniform numbers in (0, 1) from a Mersenne Twister of its own
// (std::mt19937_64, whose output the C++ standard fixes): the same
// numbers for a seed on every platform, and R's random number stream is
// not read or advanced. n and seed must be numbers from 0 to 2^53: the
// conversion of a missing, negative or infinite number to an integer is
// not defined, and above 2^53 not every integer is a number.
// [[Rcpp::export(.unifStream)]]
Rcpp::NumericVector unifStream(double n, double seed) {
    const double top = 9007199254740992.0;  // 2^53
    if (!(n >= 0 && n <= top) || !(seed >= 0 && seed <= top)) {
        Rcpp::stop("'n' and 'seed' must be numbers from 0 to 2^53");
    }
    std::mt19937_64 gen((uint64_t) seed);
    Rcpp::NumericVector out((R_xlen_t) n);
    for (double& x : out) x = ((gen() >> 11) + 0.5) / 9007199254740992.0;  // 2^53
    return out;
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
// with negligible posterior weight W_jp. NA for a feature with a missing
// value in z_j, V_j or its weights.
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
    const double na = NA_REAL;
#pragma omp parallel num_threads(nthreads)
    {
        std::vector<double> a(RR), x(R);
#pragma omp for schedule(static)
        for (int j = 0; j < J; ++j) {
            const double* vj = vp + (size_t) j * RR;
            // a missing value: NA, and not what the components that are
            // skipped or have no variance would leave
            if (anyNaN(vj, RR) || rowNaN(zp, j, J, R) || rowNaN(wp, j, J, P)) {
                for (int r = 0; r < R; ++r) op[j + (size_t) r * J] = na;
                continue;
            }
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

// P(sum_i lam_i (x_i + b_i)^2 > x), x_i iid N(0, 1), by Imhof's (1961,
// doi:10.1093/biomet/48.3-4.419) integral with R's QUADPACK on (0, Inf).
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
// x_i iid N(0, 1), b2 = b^2: fast, absolute error up to ~0.02. Calls
// nothing of R's API, so it may run in a thread.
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
    const double p = pnormStd(w) + dnormStd(w) * (1 / w - 1 / u);
    return p < 0 ? 0 : (p > 1 ? 1 : p);
}

// P(sum_i lam_i (x_i + b_i)^2 <= x), x_i iid N(0, 1), b2 = b^2, all lam > 0,
// by Ruben's (1962, doi:10.1214/aoms/1177704580) series
// sum_k a_k G_{n+2k}(x / beta) of central chi-square distribution
// functions G (Farebrother 1984, AS 204, doi:10.2307/2347721), with
// beta = min lam, for which the series is a mixture: every a_k >= 0 and
// they sum to 1 (Ruben 1962, p. 564). By the
// recursion G_nu(z) - G_{nu+2}(z) = exp(-z/2) (z/2)^(nu/2) / Gamma(nu/2+1)
// (Ruben 1974, doi:10.1080/03610927408827163), G_{n+2k}(z) = sum_{m>=k} t_m,
// t_m = exp(-z/2) (z/2)^(n/2+m) / Gamma(n/2+m+1), so that
// the series is sum_m t_m S_m with S_m = a_0 + ... + a_m: a sum of positive
// terms, so the lower tail is accurate in relative terms, and no
// distribution function has to be evaluated. Calls nothing of R's API, so
// it may run in a thread. Buffers: a, g of kmax + 1; gam, d, pw of n.
// Returns -1 where a_0 underflows or more than kmax terms are needed (a
// very large noncentrality or x / min lam): the caller takes the integral.
static double rubenCdf(const double* lam, const double* b2, int n, double x,
                       double* a, double* g, double* gam, double* d,
                       double* pw, int kmax) {
    if (x <= 0) return 0;
    double beta = lam[0];
    for (int i = 1; i < n; ++i) beta = std::min(beta, lam[i]);
    double la0 = 0;
    for (int i = 0; i < n; ++i) {
        gam[i] = 1 - beta / lam[i];
        d[i] = beta * b2[i] / lam[i];
        pw[i] = 1;
        la0 += 0.5 * (std::log(beta / lam[i]) - b2[i]);
    }
    const double z2 = x / (2 * beta), h = 0.5 * n, lz = std::log(z2);
    if (la0 < -650 || z2 + 8 * std::sqrt(z2) + 40 > kmax) return -1;
    // log Gamma(n / 2 + 1), n an integer
    double lg = n % 2 ? 0.5 * std::log(M_PI) : 0;
    for (double v = n % 2 ? 0.5 : 1; v <= h; v += 1) lg += std::log(v);
    double lt = -z2 + h * lz - lg, S = std::exp(la0), p = std::exp(lt) * S;
    a[0] = S;
    for (int k = 1; k <= kmax; ++k) {
        // g_k = sum_i gam_i^k + k sum_i d_i gam_i^(k-1)
        double gk = 0, ak = 0;
        for (int i = 0; i < n; ++i) {
            gk += k * d[i] * pw[i];
            pw[i] *= gam[i];
            gk += pw[i];
        }
        g[k] = gk;
        for (int r = 0; r < k; ++r) ak += g[k - r] * a[r];
        a[k] = ak / (2 * k);
        S += a[k];
        lt += lz - std::log(h + k);
        const double t = std::exp(lt), rho = z2 / (h + k + 1);
        p += t * S;
        // S_m <= 1, so what is left is below t rho / (1 - rho)
        if (rho < 1 && t * rho <= 1e-11 * p * (1 - rho)) return p;
    }
    return -1;
}

// p-values for H0: ||theta_j|| >= delta given z_j ~ N(theta_j, V_j): the
// largest P(||z||^2 <= observed) over the boundary ||theta|| = delta, a
// generalised chi-square in the eigenbasis of V_j. Only the split of
// delta^2 over the eigen-directions matters, and the largest probability
// is attained with all of it on one direction (checked numerically
// against random splits), so the maximum is over the R directions.
// the saddlepoint can overflow for extreme eigenvalue ratios: a p-value
// outside [0, 1] is rounding, not information
static inline double clampP(double p) {
    return std::isnan(p) ? NA_REAL : std::min(1.0, std::max(0.0, p));
}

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
    // In parallel: the saddlepoint, which stands where the p-value is large
    // anyway, and below 0.3 Ruben's exact series
    const int kmax = 2000;
#pragma omp parallel num_threads(nthreads)
    {
        std::vector<double> a(RR), lam(R), q(RR), b2(R);
        std::vector<double> ra(kmax + 1), rg(kmax + 1), gam(R), rd(R), pw(R);
#pragma omp for schedule(static)
        for (int j = 0; j < J; ++j) {
            double o = 0;
            bool ok = !std::isnan(delta2);  // a missing bound: NA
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
            if (n == 1) {  // exact, after the threads: pnchisq uses R's API
                neig[j] = -1;
                obs[j] = o;
                eig[(size_t) j * R] = lam[0];
                continue;
            }
            double p = 0;
            for (int i = 0; i < n; ++i) {
                for (int r = 0; r < n; ++r) b2[r] = r == i ? delta2 / lam[r] : 0;
                p = std::max(p, spaCdf(lam.data(), b2.data(), n, o));
            }
            op[j] = clampP(p);
            if (p >= 0.3) continue;
            double pr = 0;
            for (int i = 0; i < n && pr >= 0; ++i) {
                for (int r = 0; r < n; ++r) b2[r] = r == i ? delta2 / lam[r] : 0;
                const double v = rubenCdf(lam.data(), b2.data(), n, o, ra.data(),
                                          rg.data(), gam.data(), rd.data(),
                                          pw.data(), kmax);
                pr = v < 0 ? -1 : std::max(pr, v);
            }
            if (pr >= 0) {
                op[j] = clampP(pr);
            } else {  // the series gave up: the integral, after the threads
                neig[j] = n;
                obs[j] = o;
                std::copy(lam.begin(), lam.begin() + n, eig.begin() + (size_t) j * R);
            }
        }
    }
    // Serially, because both call R's API: the noncentral chi-square of a
    // feature with one eigenvalue (pnchisq checks for interrupts and may
    // warn), and Imhof's integral (R's QUADPACK) for the few features on
    // which the series gave up. pnchisq stays (#107): with one degree of
    // freedom it is Phi(a - b) - Phi(-a - b), a^2 the statistic and b^2
    // the noncentrality, which agrees with it to a relative 2e-11 for
    // statistics from 1e-8 to 1e4 (on a grid of noncentralities up to
    // 1e4, probabilities near the smallest number apart: 0.4% at
    // 5e-308), but the difference cancels in the lower tail of smaller
    // statistics (a relative 1e-9 at 1e-11 and 4e-5 at 1e-20), where
    // pnchisq keeps its relative accuracy
    std::vector<double> b2(R);
    for (int j = 0; j < J; ++j) {
        const int n = neig[j];
        if (n == 0) continue;
        const double* lam = eig.data() + (size_t) j * R;
        if (n < 0) {
            op[j] = clampP(R::pnchisq(obs[j] / lam[0], 1, delta2 / lam[0], 1, 0));
            continue;
        }
        double p = 0;
        for (int i = 0; i < n; ++i) {
            for (int r = 0; r < n; ++r) b2[r] = r == i ? delta2 / lam[r] : 0;
            p = std::max(p, 1 - imhofUpper(lam, b2.data(), n, obs[j]));
        }
        op[j] = clampP(p);
    }
    return out;
}

// Local false sign rates of linear functionals a_t' theta_j (rows of A,
// T x R) under the mixture posterior sum_p W_jp N(theta; m_jp, S_jp),
// m = U_p (U_p + V_j)^-1 z_j, S = U_p - U_p (U_p + V_j)^-1 U_p:
// lfsr_jt = min(P(a_t' theta <= 0), P(a_t' theta >= 0)), with a point mass
// at 0 counted on both sides, and exceed_jt = P(|a_t' theta| > delta), the
// point mass counted as 0. Returns both, J x T. NA for a feature with a
// missing value in z_j, V_j or its weights, and for exceed with a missing
// delta.
// [[Rcpp::export(.mixLfsr)]]
Rcpp::List mixLfsr(const Rcpp::NumericMatrix& Z,
                   const Rcpp::NumericVector& V,
                   const Rcpp::NumericVector& U,
                   const Rcpp::NumericMatrix& W,
                   const Rcpp::NumericMatrix& A, double delta = 0,
                   int nthreads = 1) {
    const int J = Z.nrow(), R = Z.ncol(), RR = R * R, P = U.size() / RR,
              T = A.nrow();
    const double *zp = Z.begin(), *vp = V.begin(), *upp = U.begin(),
                 *wp = W.begin(), *ap = A.begin();
    Rcpp::NumericMatrix out(J, T), exc(J, T);
    double *op = out.begin(), *xp = exc.begin();
    const double na = NA_REAL;
#pragma omp parallel num_threads(nthreads)
    {
        std::vector<double> a(RR), x(R), m(R), e(R), sp(RR), pos(T), neg(T), big(T);
#pragma omp for schedule(static)
        for (int j = 0; j < J; ++j) {
            const double* vj = vp + (size_t) j * RR;
            // a missing value: NA, and not what the components that are
            // skipped or have no variance would leave
            if (anyNaN(vj, RR) || rowNaN(zp, j, J, R) || rowNaN(wp, j, J, P)) {
                for (int t = 0; t < T; ++t) {
                    op[j + (size_t) t * J] = xp[j + (size_t) t * J] = na;
                }
                continue;
            }
            std::fill(pos.begin(), pos.end(), 0.0);
            std::fill(neg.begin(), neg.end(), 0.0);
            std::fill(big.begin(), big.end(), 0.0);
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
                        const double sd = std::sqrt(v);
                        const double pp = pnormStd(mu / sd);
                        pos[t] += w * pp;
                        neg[t] += w * (1 - pp);
                        big[t] += w * (pnormStd((-delta - mu) / sd) +
                                       pnormStd((mu - delta) / sd));
                    } else {
                        if (mu > 0) {
                            pos[t] += w;
                        } else if (mu < 0) {
                            neg[t] += w;
                        }  // exactly 0 (e.g. equal curves): on neither side
                        if (std::fabs(mu) > delta) big[t] += w;
                    }
                }
            }
            // P(<= 0) = wsum - pos, P(>= 0) = wsum - neg
            for (int t = 0; t < T; ++t) {
                op[j + (size_t) t * J] = std::min(wsum - pos[t], wsum - neg[t]) / wsum;
                xp[j + (size_t) t * J] = std::isnan(delta) ? na : big[t] / wsum;
            }
        }
    }
    return Rcpp::List::create(Rcpp::Named("lfsr") = out, Rcpp::Named("exceed") = exc);
}

// Features per block of the sums in xdStep: blocks are summed in order,
// so the totals do not depend on the number of threads.
static const int XD_BLOCK = 512;

// E-step of one extreme-deconvolution iteration (Bovy, Hogg and Roweis
// 2011) for z_j ~ sum_k pi_k N(mu_k, T_k + V_j), with an optional extra
// "flat" component N(0, V_j) (last in pi). Z: J x R; V: R x R x J; Mu:
// R x K; T: R x R x K. Returns the responsibilities r_jk (J x (K + flat)),
// the log-likelihood of each feature, and the sufficient statistics of the
// M-step: S1 = sum_j r_jk b_jk (R x K), Sbb = sum_j r_jk (b_jk b_jk' + B_jk)
// and the information F = sum_j r_jk (T_k + V_j)^-1 (R x R x K), with
// b_jk = mu_k + T_k A_jk (z_j - mu_k), B_jk = T_k - T_k A_jk T_k and
// A_jk = (T_k + V_j)^-1. Components with r_jk < 1e-8 are skipped.
// [[Rcpp::export(.xdStep)]]
Rcpp::List xdStep(const Rcpp::NumericMatrix& Z, const Rcpp::NumericVector& V,
                  const Rcpp::NumericMatrix& Mu, const Rcpp::NumericVector& Tc,
                  const Rcpp::NumericVector& pi, bool flat, int nthreads = 1) {
    const int J = Z.nrow(), R = Z.ncol(), RR = R * R, K = Mu.ncol(),
              Kt = K + (flat ? 1 : 0), nb = (J + XD_BLOCK - 1) / XD_BLOCK;
    if (pi.size() != Kt) Rcpp::stop("pi must have K + flat elements");
    const double c = R * std::log(2 * M_PI), ninf = R_NegInf;
    const double *zp = Z.begin(), *vp = V.begin(), *mp = Mu.begin(),
                 *tp = Tc.begin(), *pip = pi.begin();
    const size_t sz = (size_t) K * (R + 2 * RR);
    std::vector<double> acc((size_t) nb * sz, 0.0);
    Rcpp::NumericMatrix resp(J, Kt);
    Rcpp::NumericVector ll(J);
    double *rp = resp.begin(), *llp = ll.begin();
#pragma omp parallel num_threads(nthreads)
    {
        std::vector<double> L((size_t) Kt * RR), lw(Kt), d(R), x(R), A(RR),
            TA(RR), bk(R), z(R);
#pragma omp for schedule(static)
        for (int blk = 0; blk < nb; ++blk) {
            double* S1 = acc.data() + (size_t) blk * sz;
            double* Sbb = S1 + (size_t) K * R;
            double* F = Sbb + (size_t) K * RR;
            for (int j = blk * XD_BLOCK; j < std::min(J, (blk + 1) * XD_BLOCK); ++j) {
                const double* vj = vp + (size_t) j * RR;
                for (int r = 0; r < R; ++r) z[r] = zp[j + (size_t) r * J];
                double mx = ninf;
                for (int k = 0; k < Kt; ++k) {
                    double* l = L.data() + (size_t) k * RR;
                    for (int m = 0; m < RR; ++m)
                        l[m] = vj[m] + (k < K ? tp[(size_t) k * RR + m] : 0.0);
                    const double logdet = cholLogdet(l, R);
                    lw[k] = ninf;
                    if (std::isnan(logdet) || !(pip[k] > 0)) continue;
                    for (int r = 0; r < R; ++r)
                        d[r] = z[r] - (k < K ? mp[r + (size_t) k * R] : 0.0);
                    cholSolve(l, d.data(), R, false);
                    double q = 0;
                    for (int r = 0; r < R; ++r) q += d[r] * d[r];
                    const double v = std::log(pip[k]) - 0.5 * (c + logdet + q);
                    if (std::isnan(v)) continue;
                    lw[k] = v;
                    mx = std::max(mx, v);
                }
                if (!(mx > ninf)) {  // no component can have produced z_j
                    llp[j] = ninf;
                    continue;
                }
                double s = 0;
                for (int k = 0; k < Kt; ++k) s += std::exp(lw[k] - mx);
                llp[j] = mx + std::log(s);
                for (int k = 0; k < Kt; ++k) {
                    const double w = std::exp(lw[k] - mx) / s;
                    rp[j + (size_t) k * J] = w;
                    if (k >= K || w < 1e-8) continue;
                    const double* l = L.data() + (size_t) k * RR;
                    const double* tk = tp + (size_t) k * RR;
                    for (int cc = 0; cc < R; ++cc) {  // A = (T + V)^-1
                        for (int r = 0; r < R; ++r) A[r + cc * R] = r == cc;
                        cholSolve(l, A.data() + cc * R, R, true);
                    }
                    for (int r = 0; r < R; ++r) {
                        double a = 0;
                        for (int m = 0; m < R; ++m)
                            a += A[r + m * R] * (z[m] - mp[m + (size_t) k * R]);
                        x[r] = a;
                    }
                    for (int r = 0; r < R; ++r) {
                        double a = mp[r + (size_t) k * R];
                        for (int m = 0; m < R; ++m) a += tk[r + m * R] * x[m];
                        bk[r] = a;
                    }
                    for (int cc = 0; cc < R; ++cc)  // TA = T A
                        for (int r = 0; r < R; ++r) {
                            double a = 0;
                            for (int m = 0; m < R; ++m) a += tk[r + m * R] * A[m + cc * R];
                            TA[r + cc * R] = a;
                        }
                    double* s1 = S1 + (size_t) k * R;
                    double* sb = Sbb + (size_t) k * RR;
                    double* f = F + (size_t) k * RR;
                    for (int r = 0; r < R; ++r) s1[r] += w * bk[r];
                    for (int cc = 0; cc < R; ++cc)
                        for (int r = 0; r < R; ++r) {
                            double tat = 0;  // (T A T)[r, cc]
                            for (int m = 0; m < R; ++m) tat += TA[r + m * R] * tk[m + cc * R];
                            sb[r + cc * R] += w * (bk[r] * bk[cc] + tk[r + cc * R] - tat);
                            f[r + cc * R] += w * A[r + cc * R];
                        }
                }
            }
        }
    }
    Rcpp::NumericMatrix S1m(R, K);
    Rcpp::NumericVector Sbb((size_t) RR * K), Fm((size_t) RR * K);
    for (int blk = 0; blk < nb; ++blk) {  // in block order
        const double* a = acc.data() + (size_t) blk * sz;
        for (int i = 0; i < K * R; ++i) S1m[i] += a[i];
        for (int i = 0; i < K * RR; ++i) {
            Sbb[i] += a[(size_t) K * R + i];
            Fm[i] += a[(size_t) K * R + (size_t) K * RR + i];
        }
    }
    Sbb.attr("dim") = Rcpp::IntegerVector::create(R, R, K);
    Fm.attr("dim") = Rcpp::IntegerVector::create(R, R, K);
    return Rcpp::List::create(
        Rcpp::Named("resp") = resp, Rcpp::Named("ll") = ll,
        Rcpp::Named("S1") = S1m, Rcpp::Named("Sbb") = Sbb,
        Rcpp::Named("F") = Fm);
}
