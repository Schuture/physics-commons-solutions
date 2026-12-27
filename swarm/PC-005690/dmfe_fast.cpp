// Implicit BDF2 solver in u = ln(t) on the Lang-Sachdev-Diehl theta-grid
// Features:
//   - 3rd-order upwind advection in uniform mapped coordinate y (exact cubic Hermite near theta=1)
//   - Analytic Jacobian with LU reuse (modified Newton). It does not differentiate clipping.
//   - Exact Volterra identity check: Delta_V(t) = C(t,0) - R(t,0) - beta * int_0^t R(t,s) f'(C(s,0)) ds
//   - Optional dump of the final (theta, t', C, R, F, X) profile.
//     F in the profile uses trapezoids, F on stdout uses mapped splines.
//     The uniform-startup row uses placeholders for F and Delta_Volt.
//
// Compile: g++ -O3 -std=c++17 dmfe_fast.cpp -o dmfe_fast
// Usage:   ./dmfe_fast p s lam T tmax [N=160] [du=0.04] [dump_prefix=""] [t0=2.0] [alpha_scale=1.0]

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <algorithm>

struct Model {
    int p, s;
    double lam, beta, omega;
    inline double f(double q) const { return lam * std::pow(q, p) + (1.0 - lam) * std::pow(q, s); }
    inline double fp(double q) const { return lam * p * std::pow(q, p - 1) + (1.0 - lam) * s * std::pow(q, s - 1); }
    inline double fpp(double q) const {
        double a = (p >= 2) ? lam * p * (p - 1) * std::pow(q, p - 2) : 0.0;
        double b = (s >= 2) ? (1.0 - lam) * s * (s - 1) * std::pow(q, s - 2) : 0.0;
        return a + b;
    }
    inline double fppp(double q) const {
        double a = (p >= 3) ? lam * p * (p - 1) * (p - 2) * std::pow(q, p - 3) : 0.0;
        double b = (s >= 3) ? (1.0 - lam) * s * (s - 1) * (s - 2) * std::pow(q, s - 3) : 0.0;
        return a + b;
    }
    void init_omega() { omega = std::sqrt(fpp(1.0)); }
};

static double compute_alpha(double tmax) {
    double target = std::log(std::max(tmax, 20.0));
    double a = target + std::log(target);
    for (int it = 0; it < 50; ++it) {
        double fv = a - std::log(a) - target;
        a -= fv / (1.0 - 1.0 / a);
    }
    return a;
}

static std::vector<double> spline_quad_weights(const std::vector<double>& x) {
    int n = (int)x.size();
    std::vector<double> w(n, 0.0);
    if (n < 2) return w;
    if (n == 2) { w[0] = w[1] = 0.5 * (x[1] - x[0]); return w; }
    std::vector<double> h(n - 1);
    for (int i = 0; i < n - 1; ++i) h[i] = x[i + 1] - x[i];
    int m = n - 2;
    std::vector<double> diag(m), sub(m, 0.0), sup(m, 0.0), rhs(m);
    for (int i = 0; i < m; ++i) {
        int k = i + 1;
        diag[i] = (h[k - 1] + h[k]) / 3.0;
        if (i > 0) sub[i] = h[k - 1] / 6.0;
        if (i < m - 1) sup[i] = h[k] / 6.0;
        rhs[i] = (h[k - 1]*h[k - 1]*h[k - 1] + h[k]*h[k]*h[k]) / 24.0;
    }
    std::vector<double> cp(m), dp(m), v(m);
    cp[0] = sup[0] / diag[0]; dp[0] = rhs[0] / diag[0];
    for (int i = 1; i < m; ++i) {
        double denom = diag[i] - sub[i] * cp[i - 1];
        cp[i] = (i < m - 1) ? sup[i] / denom : 0.0;
        dp[i] = (rhs[i] - sub[i] * dp[i - 1]) / denom;
    }
    v[m - 1] = dp[m - 1];
    for (int i = m - 2; i >= 0; --i) v[i] = dp[i] - cp[i] * v[i + 1];
    for (int i = 0; i < n - 1; ++i) { w[i] += 0.5 * h[i]; w[i + 1] += 0.5 * h[i]; }
    for (int i = 0; i < m; ++i) {
        int k = i + 1;
        double vk = v[i];
        w[k - 1] -= vk / h[k - 1];
        w[k]     += vk * (1.0 / h[k - 1] + 1.0 / h[k]);
        w[k + 1] -= vk / h[k];
    }
    return w;
}

struct Stencil4 { int i0; double c[4]; };

struct ThetaMap {
    int N;
    double alpha, A_hi, A_lo, span, dy;
    std::vector<double> theta, y, w, th_dy_dth;

    void init(int N_, double tmax, double scale = 1.0) {
        N = N_;
        alpha = compute_alpha(std::max(tmax * scale, 100.0));
        A_hi = std::atan(std::exp(alpha));
        A_lo = std::atan(std::exp(-alpha));
        span = A_hi - A_lo;
        dy = 2.0 / (double)(N - 1);
        theta.resize(N); y.resize(N); w.resize(N); th_dy_dth.resize(N);
        for (int i = 0; i < N; ++i) {
            y[i] = -1.0 + i * dy;
            theta[i] = (A_hi - std::atan(std::exp(-alpha * y[i]))) / span;
        }
        theta[0] = 0.0; theta[N - 1] = 1.0;
        std::vector<double> wy = spline_quad_weights(y);
        for (int i = 0; i < N; ++i) {
            double dth_dy = alpha / (2.0 * span * std::cosh(alpha * y[i]));
            w[i] = wy[i] * dth_dy;
            th_dy_dth[i] = theta[i] / dth_dy;
        }
    }

    inline double theta_to_y(double th) const {
        if (th <= 0.0) return -1.0;
        if (th >= 1.0) return 1.0;
        double t = std::tan(std::max(0.0, A_hi - th * span));
        if (t <= 0.0) return 1.0;
        return std::max(-1.0, std::min(1.0, -std::log(t) / alpha));
    }

    inline Stencil4 stencil_in_y(double th) const {
        Stencil4 st;
        if (th <= 0.0) { st.i0 = 0; st.c[0] = 1; st.c[1] = st.c[2] = st.c[3] = 0; return st; }
        if (th >= 1.0) { st.i0 = N - 4; st.c[0] = st.c[1] = st.c[2] = 0; st.c[3] = 1; return st; }
        double u = 0.5 * (theta_to_y(th) + 1.0) * (N - 1);
        int i0 = std::max(0, std::min(N - 4, (int)std::floor(u) - 1));
        double d = u - i0;
        st.i0 = i0;
        st.c[0] = -(d - 1.0)*(d - 2.0)*(d - 3.0) / 6.0;
        st.c[1] =  d*(d - 2.0)*(d - 3.0) / 2.0;
        st.c[2] = -d*(d - 1.0)*(d - 3.0) / 2.0;
        st.c[3] =  d*(d - 1.0)*(d - 2.0) / 6.0;
        return st;
    }
};

struct Snap {
    double u, t;
    std::vector<double> C, R, dCdu, dRdu;
};

static inline double hermite(double s, double h, double y0, double y1, double dy0, double dy1) {
    double s2 = s * s, s3 = s2 * s;
    return (2*s3 - 3*s2 + 1)*y0 + (s3 - 2*s2 + s)*h*dy0 + (-2*s3 + 3*s2)*y1 + (s3 - s2)*h*dy1;
}

// Reusable LU factorization with partial pivoting
struct LU {
    int n;
    std::vector<double> data;
    std::vector<int> piv;
    bool factor(int n_, const std::vector<double>& A) {
        n = n_;
        data = A;
        piv.resize(n);
        for (int i = 0; i < n; ++i) piv[i] = i;
        for (int k = 0; k < n; ++k) {
            int p = k;
            double mx = std::fabs(data[k * n + k]);
            for (int i = k + 1; i < n; ++i) {
                double v = std::fabs(data[i * n + k]);
                if (v > mx) { mx = v; p = i; }
            }
            if (mx < 1e-30) return false;
            if (p != k) {
                std::swap(piv[k], piv[p]);
                double* Rk = &data[k * n];
                double* Rp = &data[p * n];
                for (int j = 0; j < n; ++j) std::swap(Rk[j], Rp[j]);
            }
            double inv = 1.0 / data[k * n + k];
            const double* Rk = &data[k * n];
            for (int i = k + 1; i < n; ++i) {
                double* Ri = &data[i * n];
                double f = Ri[k] * inv;
                Ri[k] = f;
                if (f != 0.0) {
                    for (int j = k + 1; j < n; ++j) Ri[j] -= f * Rk[j];
                }
            }
        }
        return true;
    }
    void solve(const std::vector<double>& b, std::vector<double>& x) const {
        x.resize(n);
        for (int i = 0; i < n; ++i) x[i] = b[piv[i]];
        for (int i = 1; i < n; ++i) {
            const double* Ri = &data[i * n];
            double s = x[i];
            for (int j = 0; j < i; ++j) s -= Ri[j] * x[j];
            x[i] = s;
        }
        for (int i = n - 1; i >= 0; --i) {
            const double* Ri = &data[i * n];
            double s = x[i];
            for (int j = i + 1; j < n; ++j) s -= Ri[j] * x[j];
            x[i] = s / Ri[i];
        }
    }
};

int main(int argc, char** argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s p s lam T tmax [N=160] [du=0.04] [dump_prefix] [t0=2.0] [alpha_scale=1.0]\n", argv[0]);
        return 1;
    }
    Model m;
    m.p = atoi(argv[1]);
    m.s = atoi(argv[2]);
    m.lam = atof(argv[3]);
    double T = atof(argv[4]);
    m.beta = (T > 1e100 || T < 0) ? 0.0 : 1.0 / T;
    double tmax = atof(argv[5]);
    int N = (argc > 6) ? atoi(argv[6]) : 160;
    double du_target = (argc > 7) ? atof(argv[7]) : 0.04;
    std::string dump_prefix = (argc > 8) ? argv[8] : "";
    double t0 = (argc > 9) ? atof(argv[9]) : 2.0;
    double alpha_scale = (argc > 10) ? atof(argv[10]) : 1.0;
    m.init_omega();

    if (tmax < t0) t0 = tmax;
    double dt0 = std::min(0.005, 0.02 / std::max(1.0, m.omega));
    int N0 = std::max(20, (int)std::ceil(t0 / dt0));
    dt0 = t0 / N0;

    auto uidx = [](int i, int j) { return (size_t)i * (i + 1) / 2 + j; };
    size_t usz = (size_t)(N0 + 1) * (N0 + 2) / 2;
    std::vector<double> uC(usz, 0.0), uR(usz, 0.0), umu(N0 + 1, 0.0), uE(N0 + 1, 0.0);
    uC[uidx(0, 0)] = 1.0; uR[uidx(0, 0)] = 1.0;
    umu[0] = m.beta * m.fp(1.0); uE[0] = -m.beta * m.f(1.0);

    std::vector<double> fpU(N0 + 1), fppU(N0 + 1), fppRU(N0 + 1);
    std::vector<double> cn(N0 + 1), rn(N0 + 1), dC0(N0 + 1), dR0(N0 + 1), dC1(N0 + 1), dR1(N0 + 1);
    auto u_rhs = [&](int n, const double* c, const double* r, double& mu_n, double& E_n, double* dC, double* dR) {
        for (int k = 0; k <= n; ++k) {
            fpU[k] = m.fp(c[k]); fppU[k] = m.fpp(c[k]); fppRU[k] = fppU[k] * r[k];
        }
        double ms = 0.0, es = 0.0;
        if (n > 0) {
            for (int k = 0; k <= n; ++k) {
                double w = (k == 0 || k == n) ? 0.5 * dt0 : dt0;
                ms += w * (fppU[k] * c[k] + fpU[k]) * r[k];
                es += w * fpU[k] * r[k];
            }
        }
        mu_n = ms + m.beta * fpU[0] * c[0];
        E_n = -es - m.beta * m.f(c[0]);
        for (int j = 0; j <= n; ++j) {
            double I1 = 0.0, I2 = 0.0, I3 = 0.0;
            if (n > 0) {
                for (int k = 0; k <= n; ++k) {
                    double w = (k == 0 || k == n) ? 0.5 * dt0 : dt0;
                    double Ckj = (k >= j) ? ((k == n) ? c[j] : uC[uidx(k, j)]) : uC[uidx(j, k)];
                    I1 += w * fppRU[k] * Ckj;
                }
            }
            if (j > 0) {
                const double* Rj = (j == n) ? r : &uR[uidx(j, 0)];
                for (int k = 0; k <= j; ++k) {
                    double w = (k == 0 || k == j) ? 0.5 * dt0 : dt0;
                    I2 += w * fpU[k] * Rj[k];
                }
            }
            if (j < n) {
                for (int k = j; k <= n; ++k) {
                    double w = (k == j || k == n) ? 0.5 * dt0 : dt0;
                    double Rkj = (k == n) ? r[j] : uR[uidx(k, j)];
                    I3 += w * fppRU[k] * Rkj;
                }
            }
            double bc = (j == n) ? c[0] : uC[uidx(j, 0)];
            dC[j] = -mu_n * c[j] + I1 + I2 + m.beta * fpU[0] * bc;
            dR[j] = -mu_n * r[j] + I3;
        }
    };
    for (int i = 0; i < N0; ++i) {
        u_rhs(i, &uC[uidx(i, 0)], &uR[uidx(i, 0)], umu[i], uE[i], dC0.data(), dR0.data());
        for (int j = 0; j <= i; ++j) {
            cn[j] = uC[uidx(i, j)] + dt0 * dC0[j];
            rn[j] = uR[uidx(i, j)] + dt0 * dR0[j];
        }
        cn[i + 1] = 1.0; rn[i + 1] = 1.0;
        for (int it = 0; it < 10; ++it) {
            double mu_ip, E_ip;
            u_rhs(i + 1, cn.data(), rn.data(), mu_ip, E_ip, dC1.data(), dR1.data());
            double md = 0.0;
            for (int j = 0; j <= i; ++j) {
                double nc = uC[uidx(i, j)] + 0.5 * dt0 * (dC0[j] + dC1[j]);
                double nr = uR[uidx(i, j)] + 0.5 * dt0 * (dR0[j] + dR1[j]);
                md = std::max(md, std::max(std::fabs(nc - cn[j]), std::fabs(nr - rn[j])));
                cn[j] = nc; rn[j] = nr;
            }
            cn[i + 1] = 1.0; rn[i + 1] = 1.0;
            umu[i + 1] = mu_ip; uE[i + 1] = E_ip;
            if (md < 1e-13) break;
        }
        for (int j = 0; j <= i + 1; ++j) { uC[uidx(i + 1, j)] = cn[j]; uR[uidx(i + 1, j)] = rn[j]; }
    }

    auto eval_unif = [&](const std::vector<double>& A, double t, double s) -> double {
        if (s > t) std::swap(t, s);
        if (t <= 0.0) return 1.0;
        if (t > t0) t = t0;
        if (s < 0.0) s = 0.0;
        double fi = t / dt0, fj = s / dt0;
        int i = std::min(N0 - 1, std::max(0, (int)std::floor(fi)));
        int j = std::min(i, std::max(0, (int)std::floor(fj)));
        double ui = fi - i, uj = fj - j;
        if (i >= 1 && i <= N0 - 2 && j >= 1 && j <= i - 2) {
            auto lag = [](double d, double* w) {
                w[0] = -(d-1)*(d-2)*(d-3)/6.0;
                w[1] =  d*(d-2)*(d-3)/2.0;
                w[2] = -d*(d-1)*(d-3)/2.0;
                w[3] =  d*(d-1)*(d-2)/6.0;
            };
            double wi[4], wj[4];
            lag(fi - (i - 1), wi); lag(fj - (j - 1), wj);
            double v = 0.0;
            for (int a = 0; a < 4; ++a) {
                const double* row = &A[uidx(i - 1 + a, 0)];
                v += wi[a] * (wj[0]*row[j-1] + wj[1]*row[j] + wj[2]*row[j+1] + wj[3]*row[j+2]);
            }
            return v;
        }
        bool isC = (&A == &uC);
        double v00 = A[uidx(i, j)], v10 = A[uidx(i + 1, j)], v11 = A[uidx(i + 1, j + 1)];
        if (j == i) return (1.0 - ui)*v00 + (ui - uj)*v10 + uj*v11;
        double v01 = (j + 1 <= i) ? A[uidx(i, j + 1)] : (isC ? v10 : 0.0);
        return (1 - ui)*((1 - uj)*v00 + uj*v01) + ui*((1 - uj)*v10 + uj*v11);
    };

    printf("# dmfe_fast: p=%d s=%d lam=%.6f T=%.10f beta=%.10f omega=%.10f t0=%.3f N=%d du=%.5f ascale=%.3f\n",
           m.p, m.s, m.lam, T, m.beta, m.omega, t0, N, du_target, alpha_scale);
    printf("# t C(t,0) R(t,0) mu(t) E(t) F(t,0) Delta_Volt\n");

    ThetaMap tm;
    tm.init(N, tmax, alpha_scale);

    std::vector<Stencil4> st_phi1(N * N), st_phi2(N * N), st_r2(N * N);
    std::vector<double> phi2_val(N * N);
    for (int j = 0; j < N; ++j) {
        double thj = tm.theta[j];
        for (int i = 0; i < N; ++i) {
            double p1 = thj * tm.theta[i];
            double p2 = thj + (1.0 - thj) * tm.theta[i];
            double r2 = (p2 > 0.0) ? (thj / p2) : 0.0;
            phi2_val[j * N + i] = p2;
            st_phi1[j * N + i] = tm.stencil_in_y(p1);
            st_phi2[j * N + i] = tm.stencil_in_y(p2);
            st_r2[j * N + i]   = tm.stencil_in_y(r2);
        }
    }

    std::vector<Snap> hist;
    hist.reserve(4096);
    double u0 = std::log(t0);
    {
        Snap sn; sn.u = u0; sn.t = t0;
        sn.C.resize(N); sn.R.resize(N); sn.dCdu.assign(N, 0.0); sn.dRdu.assign(N, 0.0);
        for (int i = 0; i < N; ++i) {
            double sp = tm.theta[i] * t0;
            sn.C[i] = eval_unif(uC, t0, sp);
            sn.R[i] = eval_unif(uR, t0, sp);
        }
        sn.C[N - 1] = 1.0; sn.R[N - 1] = 1.0;
        double t_prev = t0 * std::exp(-0.005);
        for (int i = 0; i < N - 1; ++i) {
            sn.dCdu[i] = (sn.C[i] - eval_unif(uC, t_prev, tm.theta[i] * t_prev)) / 0.005;
            sn.dRdu[i] = (sn.R[i] - eval_unif(uR, t_prev, tm.theta[i] * t_prev)) / 0.005;
        }
        hist.push_back(std::move(sn));
    }

    int K = N - 1;
    int Mdim = 2 * K;
    std::vector<double> fp_r(N), fpp_r(N), fppp_r(N), fppR_r(N);
    std::vector<double> res(Mdim), neg_res(Mdim), delta(Mdim), Jac(Mdim * Mdim);
    std::vector<double> dmu_dC(N), dmu_dR(N);
    std::vector<double> C_try(N), R_try(N), C_best(N), R_best(N);
    LU lu;
    bool lu_valid = false;
    int lu_age = 0;

    auto eval_A = [&](bool isC, double u_s, double s, double sp, double u_next,
                      const double* C_cur, const double* R_cur, int& hint,
                      double& w_cur, Stencil4& st_out) -> double {
        w_cur = 0.0;
        if (s <= t0) return eval_unif(isC ? uC : uR, s, sp);
        double th = (s > 0.0) ? (sp / s) : 0.0;
        if (th > 1.0) th = 1.0;
        if (th < 0.0) th = 0.0;
        int M = (int)hist.size();
        const auto& sl = hist[M - 1];
        if (u_s <= sl.u) {
            int mm = hint;
            if (mm < 0 || mm >= M - 1 || hist[mm].u > u_s || hist[mm + 1].u < u_s) {
                auto it = std::upper_bound(hist.begin(), hist.end(), u_s, [](double val, const Snap& sn){ return val < sn.u; });
                mm = std::max(0, std::min(M - 2, (int)(it - hist.begin()) - 1));
                hint = mm;
            }
            const auto& s0 = hist[mm];
            const auto& s1 = hist[mm + 1];
            double h = s1.u - s0.u;
            double z = (u_s - s0.u) / h;
            Stencil4 st = tm.stencil_in_y(th);
            int k = st.i0;
            const double* A0 = isC ? s0.C.data() : s0.R.data();
            const double* A1 = isC ? s1.C.data() : s1.R.data();
            const double* d0 = isC ? s0.dCdu.data() : s0.dRdu.data();
            const double* d1 = isC ? s1.dCdu.data() : s1.dRdu.data();
            double y0  = st.c[0]*A0[k] + st.c[1]*A0[k+1] + st.c[2]*A0[k+2] + st.c[3]*A0[k+3];
            double y1  = st.c[0]*A1[k] + st.c[1]*A1[k+1] + st.c[2]*A1[k+2] + st.c[3]*A1[k+3];
            double dy0 = st.c[0]*d0[k] + st.c[1]*d0[k+1] + st.c[2]*d0[k+2] + st.c[3]*d0[k+3];
            double dy1 = st.c[0]*d1[k] + st.c[1]*d1[k+1] + st.c[2]*d1[k+2] + st.c[3]*d1[k+3];
            return hermite(z, h, y0, y1, dy0, dy1);
        }
        double h = u_next - sl.u;
        double z = (h > 1e-15) ? std::min(1.0, std::max(0.0, (u_s - sl.u) / h)) : 1.0;
        Stencil4 st = tm.stencil_in_y(th);
        int k = st.i0;
        const double* A0 = isC ? sl.C.data() : sl.R.data();
        const double* A1 = isC ? C_cur : R_cur;
        double y0 = st.c[0]*A0[k] + st.c[1]*A0[k+1] + st.c[2]*A0[k+2] + st.c[3]*A0[k+3];
        double y1 = st.c[0]*A1[k] + st.c[1]*A1[k+1] + st.c[2]*A1[k+2] + st.c[3]*A1[k+3];
        w_cur = z; st_out = st;
        return (1.0 - z) * y0 + z * y1;
    };

    auto eval_A_grid = [&](bool isC, double u_s, double s, int i_grid, double u_next,
                           const double* C_cur, const double* R_cur, int& hint, double& w_cur) -> double {
        w_cur = 0.0;
        if (s <= t0) return eval_unif(isC ? uC : uR, s, s * tm.theta[i_grid]);
        int M = (int)hist.size();
        const auto& sl = hist[M - 1];
        if (u_s <= sl.u) {
            int mm = hint;
            if (mm < 0 || mm >= M - 1 || hist[mm].u > u_s || hist[mm + 1].u < u_s) {
                auto it = std::upper_bound(hist.begin(), hist.end(), u_s, [](double val, const Snap& sn){ return val < sn.u; });
                mm = std::max(0, std::min(M - 2, (int)(it - hist.begin()) - 1));
                hint = mm;
            }
            const auto& s0 = hist[mm];
            const auto& s1 = hist[mm + 1];
            double h = s1.u - s0.u;
            double z = (u_s - s0.u) / h;
            const double* A0 = isC ? s0.C.data() : s0.R.data();
            const double* A1 = isC ? s1.C.data() : s1.R.data();
            const double* d0 = isC ? s0.dCdu.data() : s0.dRdu.data();
            const double* d1 = isC ? s1.dCdu.data() : s1.dRdu.data();
            return hermite(z, h, A0[i_grid], A1[i_grid], d0[i_grid], d1[i_grid]);
        }
        double h = u_next - sl.u;
        double z = (h > 1e-15) ? std::min(1.0, std::max(0.0, (u_s - sl.u) / h)) : 1.0;
        w_cur = z;
        const double* A0 = isC ? sl.C.data() : sl.R.data();
        const double* A1 = isC ? C_cur : R_cur;
        return (1.0 - z) * A0[i_grid] + z * A1[i_grid];
    };

    auto eval_system = [&](double u_next, double t_next, double c_cur, double c_1, double c_2,
                           const double* C_m1, const double* R_m1,
                           const double* C_m2, const double* R_m2,
                           const double* C_cur, const double* R_cur,
                           double& mu_out, double& E_out, bool need_jac) {
        if (need_jac) std::fill(Jac.begin(), Jac.end(), 0.0);
        for (int i = 0; i < N; ++i) {
            double c_cl = std::max(-1.0, std::min(1.0, C_cur[i]));
            fp_r[i] = m.fp(c_cl);
            fpp_r[i] = m.fpp(c_cl);
            fppp_r[i] = m.fppp(c_cl);
            fppR_r[i] = fpp_r[i] * R_cur[i];
        }
        double msum = 0.0, esum = 0.0;
        for (int i = 0; i < N; ++i) {
            double wi = tm.w[i];
            msum += wi * (fpp_r[i] * C_cur[i] + fp_r[i]) * R_cur[i];
            esum += wi * fp_r[i] * R_cur[i];
            dmu_dC[i] = t_next * wi * (fppp_r[i] * C_cur[i] + 2.0 * fpp_r[i]) * R_cur[i];
            dmu_dR[i] = t_next * wi * (fpp_r[i] * C_cur[i] + fp_r[i]);
        }
        dmu_dC[0] += m.beta * (fpp_r[0] * C_cur[0] + fp_r[0]);
        mu_out = t_next * msum + m.beta * fp_r[0] * C_cur[0];
        E_out = -t_next * esum - m.beta * m.f(std::max(-1.0, std::min(1.0, C_cur[0])));

        double dth_dy_hi = tm.alpha / (2.0 * tm.span * std::cosh(tm.alpha * tm.y[N - 1]));
        double inv_dy = 1.0 / tm.dy;
        double inv_6dy = inv_dy / 6.0;

        int hint_tj = (int)hist.size() - 2;
        int hint_s  = (int)hist.size() - 2;
        auto add_jac = [&](int row, int col_idx, bool isRcol, double val) {
            if (col_idx >= K) return;
            Jac[row * Mdim + (isRcol ? K + col_idx : col_idx)] += val;
        };

        for (int j = 0; j < K; ++j) {
            double thj = tm.theta[j];
            double tj = thj * t_next;
            double utj = (j > 0) ? (u_next + std::log(thj)) : -1e30;
            double I1 = 0.0, I2 = 0.0, I3 = 0.0, I4 = 0.0;

            if (j > 0) {
                for (int i = 0; i < N; ++i) {
                    const Stencil4& s1 = st_phi1[j * N + i];
                    int k = s1.i0;
                    double fppR_v = s1.c[0]*fppR_r[k] + s1.c[1]*fppR_r[k+1] + s1.c[2]*fppR_r[k+2] + s1.c[3]*fppR_r[k+3];
                    double fp_v   = s1.c[0]*fp_r[k]   + s1.c[1]*fp_r[k+1]   + s1.c[2]*fp_r[k+2]   + s1.c[3]*fp_r[k+3];
                    double wC = 0.0, wR = 0.0;
                    double C_tjs = eval_A_grid(true,  utj, tj, i, u_next, C_cur, R_cur, hint_tj, wC);
                    double R_tjs = eval_A_grid(false, utj, tj, i, u_next, C_cur, R_cur, hint_tj, wR);
                    double fac = tm.w[i] * tj;
                    I1 += fac * fppR_v * C_tjs;
                    I2 += fac * fp_v   * R_tjs;
                    if (need_jac) {
                        double neg_tf = -t_next * fac;
                        for (int a = 0; a < 4; ++a) {
                            int kk = k + a;
                            if (kk < K && s1.c[a] != 0.0) {
                                add_jac(j, kk, false, neg_tf * s1.c[a] * (fppp_r[kk] * R_cur[kk] * C_tjs + fpp_r[kk] * R_tjs));
                                add_jac(j, kk, true,  neg_tf * s1.c[a] * fpp_r[kk] * C_tjs);
                            }
                        }
                        if (wC > 0.0 && i < K) add_jac(j, i, false, neg_tf * fppR_v * wC);
                        if (wR > 0.0 && i < K) add_jac(j, i, true,  neg_tf * fp_v   * wR);
                    }
                }
            }

            double dt_rem = t_next - tj;
            for (int i = 0; i < N; ++i) {
                double p2 = phi2_val[j * N + i];
                const Stencil4& s2 = st_phi2[j * N + i];
                int k = s2.i0;
                double fppR_v = s2.c[0]*fppR_r[k] + s2.c[1]*fppR_r[k+1] + s2.c[2]*fppR_r[k+2] + s2.c[3]*fppR_r[k+3];
                double s_val = p2 * t_next;
                double fac = tm.w[i] * dt_rem;
                double C_stj, R_stj, wC = 0.0, wR = 0.0;
                Stencil4 stC, stR;
                if (i == N - 1) {
                    C_stj = C_cur[j]; R_stj = R_cur[j];
                    wC = 1.0; wR = 1.0;
                    int i0 = std::min(j, N - 4);
                    stC.i0 = i0; stC.c[0]=stC.c[1]=stC.c[2]=stC.c[3]=0; stC.c[j-i0]=1;
                    stR = stC;
                } else if (i == 0) {
                    C_stj = 1.0; R_stj = 1.0;
                } else {
                    double us = u_next + std::log(p2);
                    C_stj = eval_A(true,  us, s_val, tj, u_next, C_cur, R_cur, hint_s, wC, stC);
                    R_stj = eval_A(false, us, s_val, tj, u_next, C_cur, R_cur, hint_s, wR, stR);
                }
                I3 += fac * fppR_v * C_stj;
                I4 += fac * fppR_v * R_stj;
                if (need_jac) {
                    double neg_tf = -t_next * fac;
                    for (int a = 0; a < 4; ++a) {
                        int kk = k + a;
                        if (kk < K && s2.c[a] != 0.0) {
                            double dfC = s2.c[a] * fppp_r[kk] * R_cur[kk];
                            double dfR = s2.c[a] * fpp_r[kk];
                            add_jac(j,     kk, false, neg_tf * dfC * C_stj);
                            add_jac(j,     kk, true,  neg_tf * dfR * C_stj);
                            add_jac(K + j, kk, false, neg_tf * dfC * R_stj);
                            add_jac(K + j, kk, true,  neg_tf * dfR * R_stj);
                        }
                    }
                    if (wC > 0.0)
                        for (int a = 0; a < 4; ++a)
                            if (stC.c[a] != 0.0) add_jac(j, stC.i0 + a, false, neg_tf * fppR_v * wC * stC.c[a]);
                    if (wR > 0.0)
                        for (int a = 0; a < 4; ++a)
                            if (stR.c[a] != 0.0) add_jac(K + j, stR.i0 + a, true, neg_tf * fppR_v * wR * stR.c[a]);
                }
            }

            double wC0 = 0.0;
            double C_tj0 = (j == 0) ? 1.0 : eval_A_grid(true, utj, tj, 0, u_next, C_cur, R_cur, hint_tj, wC0);
            double rhsC = -mu_out * C_cur[j] + I1 + I3 + I2 + m.beta * fp_r[0] * C_tj0;
            double rhsR = -mu_out * R_cur[j] + I4;

            double duC = c_cur * C_cur[j] + c_1 * C_m1[j] + ((c_2 != 0.0) ? c_2 * C_m2[j] : 0.0);
            double duR = c_cur * R_cur[j] + c_1 * R_m1[j] + ((c_2 != 0.0) ? c_2 * R_m2[j] : 0.0);

            // 3rd-order upwind advection: -th_dy_dth[j] * dA/dy (exact cubic Hermite near N-1!)
            double advC = 0.0, advR = 0.0;
            double coef_adv = tm.th_dy_dth[j];
            if (j > 0) {
                if (j <= N - 4) {
                    // (-11 A[j] + 18 A[j+1] - 9 A[j+2] + 2 A[j+3]) / (6 dy)
                    advC = -coef_adv * (-11*C_cur[j] + 18*C_cur[j+1] - 9*C_cur[j+2] + 2*C_cur[j+3]) * inv_6dy;
                    advR = -coef_adv * (-11*R_cur[j] + 18*R_cur[j+1] - 9*R_cur[j+2] + 2*R_cur[j+3]) * inv_6dy;
                    if (need_jac) {
                        add_jac(j,     j,   false,  11*coef_adv*inv_6dy);
                        add_jac(j,     j+1, false, -18*coef_adv*inv_6dy);
                        add_jac(j,     j+2, false,   9*coef_adv*inv_6dy);
                        add_jac(j,     j+3, false,  -2*coef_adv*inv_6dy);
                        add_jac(K + j, j,   true,   11*coef_adv*inv_6dy);
                        add_jac(K + j, j+1, true,  -18*coef_adv*inv_6dy);
                        add_jac(K + j, j+2, true,    9*coef_adv*inv_6dy);
                        add_jac(K + j, j+3, true,   -2*coef_adv*inv_6dy);
                    }
                } else if (j == N - 3) {
                    // Exact cubic Hermite: (-2 A[N-3] + 4 A[N-2] - 2 A[N-1])/dy + dA/dy|_{N-1}
                    double dRdy_hi = dth_dy_hi * t_next * mu_out;
                    advC = -coef_adv * (-2*C_cur[N-3] + 4*C_cur[N-2] - 2*C_cur[N-1]) * inv_dy;
                    advR = -coef_adv * ((-2*R_cur[N-3] + 4*R_cur[N-2] - 2*R_cur[N-1]) * inv_dy + dRdy_hi);
                    if (need_jac) {
                        add_jac(j,     N-3, false,  2*coef_adv*inv_dy);
                        add_jac(j,     N-2, false, -4*coef_adv*inv_dy);
                        add_jac(K + j, N-3, true,   2*coef_adv*inv_dy);
                        add_jac(K + j, N-2, true,  -4*coef_adv*inv_dy);
                        double dfac = -coef_adv * dth_dy_hi * t_next;
                        for (int kk = 0; kk < K; ++kk) {
                            add_jac(K + j, kk, false, dfac * dmu_dC[kk]);
                            add_jac(K + j, kk, true,  dfac * dmu_dR[kk]);
                        }
                    }
                } else {
                    // j == N - 2: exact quadratic Hermite: 2*(A[N-1] - A[N-2])/dy - dA/dy|_{N-1}
                    double dRdy_hi = dth_dy_hi * t_next * mu_out;
                    advC = -coef_adv * (2.0 * (C_cur[N-1] - C_cur[N-2]) * inv_dy);
                    advR = -coef_adv * (2.0 * (R_cur[N-1] - R_cur[N-2]) * inv_dy - dRdy_hi);
                    if (need_jac) {
                        add_jac(j,     N-2, false, 2.0 * coef_adv * inv_dy);
                        add_jac(K + j, N-2, true,  2.0 * coef_adv * inv_dy);
                        double dfac = coef_adv * dth_dy_hi * t_next;
                        for (int kk = 0; kk < K; ++kk) {
                            add_jac(K + j, kk, false, dfac * dmu_dC[kk]);
                            add_jac(K + j, kk, true,  dfac * dmu_dR[kk]);
                        }
                    }
                }
            }

            res[j]     = duC + advC - t_next * rhsC;
            res[K + j] = duR + advR - t_next * rhsR;

            if (need_jac) {
                add_jac(j,     j, false, c_cur + t_next * mu_out);
                add_jac(K + j, j, true,  c_cur + t_next * mu_out);
                double tfC = t_next * C_cur[j], tfR = t_next * R_cur[j];
                for (int kk = 0; kk < K; ++kk) {
                    add_jac(j,     kk, false, tfC * dmu_dC[kk]);
                    add_jac(j,     kk, true,  tfC * dmu_dR[kk]);
                    add_jac(K + j, kk, false, tfR * dmu_dC[kk]);
                    add_jac(K + j, kk, true,  tfR * dmu_dR[kk]);
                }
                if (m.beta != 0.0) {
                    add_jac(j, 0, false, -t_next * m.beta * fpp_r[0] * C_tj0);
                    if (wC0 > 0.0) add_jac(j, 0, false, -t_next * m.beta * fp_r[0] * wC0);
                }
            }
        }
    };

    // Exact Volterra identity diagnostic: C(t,0) - R(t,0) - beta * int_0^t R(t,s) f'(C(s,0)) ds
    auto compute_volt = [&](double u_now, double t_now, const double* C_now, const double* R_now) -> double {
        double sum = 0.0;
        int h_v = (int)hist.size() - 2;
        for (int i = 0; i < N; ++i) {
            double s = tm.theta[i] * t_now;
            double cs0;
            if (i == 0) cs0 = 1.0;
            else if (i == N - 1) cs0 = C_now[0];
            else {
                double us = u_now + std::log(tm.theta[i]);
                double dummy = 0.0;
                cs0 = eval_A_grid(true, us, s, 0, u_now, C_now, R_now, h_v, dummy);
            }
            sum += tm.w[i] * R_now[i] * m.fp(std::max(-1.0, std::min(1.0, cs0)));
        }
        return C_now[0] - R_now[0] - m.beta * t_now * sum;
    };

    double u = u0, u_end = std::log(tmax);
    double du = std::min(du_target, 0.02);
    double next_print_u = u0 + 0.5;
    int steps = 0, n_lu = 0;

    printf("%.8e %.12f %.12e %.12f %.12f %.12f %.3e\n", t0, hist[0].C[0], hist[0].R[0], umu[N0], uE[N0], 0.0, 0.0);

    while (u < u_end - 1e-12) {
        double h = std::min(du, u_end - u);
        double u_next = u + h;
        double t_next = std::exp(u_next);

        double c_cur, c_1, c_2;
        const double* C_m1 = hist.back().C.data();
        const double* R_m1 = hist.back().R.data();
        const double* C_m2 = C_m1;
        const double* R_m2 = R_m1;
        if (hist.size() >= 2) {
            double h_prev = hist[hist.size() - 1].u - hist[hist.size() - 2].u;
            double rho = h / h_prev;
            c_cur = (1.0 + 2.0 * rho) / (h * (1.0 + rho));
            c_1   = -(1.0 + rho) / h;
            c_2   = (rho * rho) / (h * (1.0 + rho));
            C_m2  = hist[hist.size() - 2].C.data();
            R_m2  = hist[hist.size() - 2].R.data();
        } else {
            c_cur = 1.0 / h; c_1 = -1.0 / h; c_2 = 0.0;
        }

        C_try = hist.back().C; R_try = hist.back().R;
        if (hist.size() >= 2) {
            double h_prev = hist[hist.size() - 1].u - hist[hist.size() - 2].u;
            double fac = std::min(1.0, h / h_prev);
            for (int j = 0; j < K; ++j) {
                C_try[j] = std::max(-1.0, std::min(1.0, C_m1[j] + fac * (C_m1[j] - hist[hist.size()-2].C[j])));
                R_try[j] = std::max(-0.5, std::min(1.5, R_m1[j] + fac * (R_m1[j] - hist[hist.size()-2].R[j])));
            }
        }
        C_try[N - 1] = 1.0; R_try[N - 1] = 1.0;

        double tol_res = 1e-9 * std::max(1.0, t_next * 1e-2);
        double mu_next = 0.0, E_next = 0.0;
        bool converged = false;
        double prev_nrm = 1e30;
        for (int it = 0; it < 14; ++it) {
            bool recompute = (!lu_valid) || (lu_age >= 15);
            eval_system(u_next, t_next, c_cur, c_1, c_2, C_m1, R_m1, C_m2, R_m2,
                        C_try.data(), R_try.data(), mu_next, E_next, recompute);
            double nrm = 0.0;
            for (int i = 0; i < Mdim; ++i) nrm = std::max(nrm, std::fabs(res[i]));
            if (nrm < tol_res) { converged = true; break; }
            if (recompute) {
                if (!lu.factor(Mdim, Jac)) break;
                lu_valid = true; lu_age = 0; ++n_lu;
            } else if (it > 0 && nrm > 0.35 * prev_nrm) {
                eval_system(u_next, t_next, c_cur, c_1, c_2, C_m1, R_m1, C_m2, R_m2,
                            C_try.data(), R_try.data(), mu_next, E_next, true);
                if (!lu.factor(Mdim, Jac)) break;
                lu_valid = true; lu_age = 0; ++n_lu;
            }
            for (int i = 0; i < Mdim; ++i) neg_res[i] = -res[i];
            lu.solve(neg_res, delta);
            double dmax = 0.0;
            for (int i = 0; i < Mdim; ++i) dmax = std::max(dmax, std::fabs(delta[i]));
            if (dmax < 1e-9) { converged = true; break; }
            double step_sz = (dmax > 0.5) ? (0.5 / dmax) : 1.0;
            bool accepted = false;
            for (int ls = 0; ls < 8; ++ls) {
                for (int j = 0; j < K; ++j) {
                    C_best[j] = C_try[j] + step_sz * delta[j];
                    R_best[j] = R_try[j] + step_sz * delta[K + j];
                }
                C_best[N - 1] = 1.0; R_best[N - 1] = 1.0;
                double mu_b, E_b;
                eval_system(u_next, t_next, c_cur, c_1, c_2, C_m1, R_m1, C_m2, R_m2,
                            C_best.data(), R_best.data(), mu_b, E_b, false);
                double nrm_b = 0.0;
                for (int i = 0; i < Mdim; ++i) nrm_b = std::max(nrm_b, std::fabs(res[i]));
                if (nrm_b < nrm || nrm_b < tol_res) {
                    prev_nrm = nrm;
                    C_try.swap(C_best); R_try.swap(R_best);
                    mu_next = mu_b; E_next = E_b; nrm = nrm_b;
                    accepted = true; break;
                }
                step_sz *= 0.5;
            }
            if (nrm < tol_res || dmax * step_sz < 1e-9) { converged = true; break; }
            if (!accepted) {
                if (lu_age > 0) { lu_valid = false; prev_nrm = 1e30; continue; }
                break;
            }
        }
        if (!converged) {
            lu_valid = false;
            du *= 0.5;
            if (du < 1e-5) { fprintf(stderr, "# FAILED to converge at t=%.6e\n", t_next); return 2; }
            continue;
        }
        ++lu_age;

        Snap sn;
        sn.u = u_next; sn.t = t_next; sn.C = C_try; sn.R = R_try;
        sn.dCdu.assign(N, 0.0); sn.dRdu.assign(N, 0.0);
        for (int j = 0; j < K; ++j) {
            sn.dCdu[j] = c_cur * C_try[j] + c_1 * C_m1[j] + ((c_2 != 0.0) ? c_2 * C_m2[j] : 0.0);
            sn.dRdu[j] = c_cur * R_try[j] + c_1 * R_m1[j] + ((c_2 != 0.0) ? c_2 * R_m2[j] : 0.0);
        }
        hist.push_back(std::move(sn));
        u = u_next; ++steps;
        if (du < du_target) du = std::min(du_target, du * 1.15);

        if (u >= next_print_u - 1e-12 || u >= u_end - 1e-12) {
            double F0 = 0.0;
            for (int i = 0; i < N; ++i) F0 -= tm.w[i] * R_try[i] * t_next;
            double dV = compute_volt(u_next, t_next, C_try.data(), R_try.data());
            printf("%.8e %.12f %.12e %.12f %.12f %.12f %.3e\n", t_next, C_try[0], R_try[0], mu_next, E_next, F0, dV);
            fflush(stdout);
            next_print_u = u + 0.5;
        }
    }
    fprintf(stderr, "# Done: steps=%d n_lu=%d final_t=%.6e C0=%.12f R0=%.6e\n",
            steps, n_lu, hist.back().t, hist.back().C[0], hist.back().R[0]);

    if (!dump_prefix.empty()) {
        std::string fn = dump_prefix + "_profile.txt";
        FILE* fp = fopen(fn.c_str(), "w");
        if (fp) {
            const auto& sn = hist.back();
            double tf = sn.t;
            std::vector<double> F(N, 0.0);
            for (int j = N - 2; j >= 0; --j)
                F[j] = F[j + 1] - 0.5 * (sn.R[j] + sn.R[j + 1]) * (tm.theta[j + 1] - tm.theta[j]) * tf;
            fprintf(fp, "# theta t_prime C(t,tp) R(t,tp) F(t,tp) X(t,tp) [t=%.8e]\n", tf);
            for (int j = 0; j < N; ++j) {
                double dCdtp;
                if (j == 0) dCdtp = (sn.C[1] - sn.C[0]) / ((tm.theta[1] - tm.theta[0]) * tf);
                else if (j == N - 1) dCdtp = (sn.C[N-1] - sn.C[N-2]) / ((tm.theta[N-1] - tm.theta[N-2]) * tf);
                else dCdtp = (sn.C[j+1] - sn.C[j-1]) / ((tm.theta[j+1] - tm.theta[j-1]) * tf);
                double X = (std::fabs(dCdtp) > 1e-30) ? sn.R[j] / dCdtp : 0.0;
                fprintf(fp, "%.12e %.12e %.12f %.12e %.12f %.12f\n",
                        tm.theta[j], tm.theta[j] * tf, sn.C[j], sn.R[j], F[j], X);
            }
            fclose(fp);
        }
    }
    return 0;
}
