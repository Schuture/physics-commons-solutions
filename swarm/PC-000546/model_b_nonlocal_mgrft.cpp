// PC-000546 Part III — Model B: Lorentzian Nonlocal-MGRFT (Inhomogeneous Ion Correlations + Imposed Interfacial Polarization)
// Fast O(N) 2x2 block-tridiagonal Newton + Anderson-accelerated self-energy solver.
// Exact 3-zone grid alignment, exact 2-step Toeplitz UV subtraction, exact discrete reflectionless DtN BCs.
//
// Outputs: data/part3_model_b.json (or argv[1])
// Compile: g++ -O3 -std=c++17 model_b_nonlocal_mgrft.cpp -o model_b_nonlocal_mgrft
// Run:     OMP_NUM_THREADS=1 ./model_b_nonlocal_mgrft

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <array>
#include <tuple>
#include <algorithm>

static constexpr double KBT_NM3_TO_MPA = 4.1143;
static constexpr double C_M2_TO_E_NM2  = 6.24150907;
static constexpr double MOLAR_TO_NM3   = 0.602214076;
static constexpr double PI             = 3.14159265358979323846;

void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.resize(n); w.resize(n);
    for (int i = 0; i < (n + 1) / 2; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 50; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2; p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double dz = p1 / pp; z -= dz;
            if (std::abs(dz) < 1e-15) break;
        }
        x[i] = -z; x[n - 1 - i] = z;
        w[i] = 2.0 / ((1.0 - z * z) * pp * pp); w[n - 1 - i] = w[i];
    }
}

void tridiag_inv_diag(const std::vector<double>& d, const std::vector<double>& e, std::vector<double>& inv_diag) {
    int n = (int)d.size(); inv_diag.resize(n);
    std::vector<double> p(n), q(n);
    p[0] = d[0]; for (int i = 1; i < n; ++i) p[i] = d[i] - (e[i - 1] * e[i - 1]) / p[i - 1];
    q[n - 1] = d[n - 1]; for (int i = n - 2; i >= 0; --i) q[i] = d[i] - (e[i] * e[i]) / q[i + 1];
    for (int i = 0; i < n; ++i) {
        double denom = d[i];
        if (i > 0)     denom -= (e[i - 1] * e[i - 1]) / p[i - 1];
        if (i < n - 1) denom -= (e[i] * e[i]) / q[i + 1];
        inv_diag[i] = 1.0 / denom;
    }
}

using Mat2 = std::array<double, 4>;
inline Mat2 inv2(const Mat2& M) { double id = 1.0 / (M[0]*M[3] - M[1]*M[2]); return {M[3]*id, -M[1]*id, -M[2]*id, M[0]*id}; }
inline Mat2 mul2(const Mat2& A, const Mat2& B) {
    return {A[0]*B[0]+A[1]*B[2], A[0]*B[1]+A[1]*B[3], A[2]*B[0]+A[3]*B[2], A[2]*B[1]+A[3]*B[3]};
}
inline Mat2 sub2(const Mat2& A, const Mat2& B) { return {A[0]-B[0], A[1]-B[1], A[2]-B[2], A[3]-B[3]}; }
inline std::array<double, 2> mv2(const Mat2& A, const std::array<double, 2>& v) { return {A[0]*v[0]+A[1]*v[1], A[2]*v[0]+A[3]*v[1]}; }

void block_tridiag_inv_diag00(const std::vector<Mat2>& A, const std::vector<Mat2>& B, std::vector<double>& inv00) {
    int n = (int)A.size(); inv00.resize(n);
    std::vector<Mat2> P(n), Q(n);
    P[0] = A[0]; for (int i = 1; i < n; ++i) P[i] = sub2(A[i], mul2(B[i-1], mul2(inv2(P[i-1]), B[i-1])));
    Q[n-1] = A[n-1]; for (int i = n-2; i >= 0; --i) Q[i] = sub2(A[i], mul2(B[i], mul2(inv2(Q[i+1]), B[i])));
    for (int i = 0; i < n; ++i) {
        Mat2 D = A[i];
        if (i > 0)   D = sub2(D, mul2(B[i-1], mul2(inv2(P[i-1]), B[i-1])));
        if (i < n-1) D = sub2(D, mul2(B[i], mul2(inv2(Q[i+1]), B[i])));
        inv00[i] = inv2(D)[0];
    }
}

void block_tridiag_solve(const std::vector<Mat2>& L, const std::vector<Mat2>& D,
                         const std::vector<Mat2>& U, const std::vector<std::array<double, 2>>& b,
                         std::vector<std::array<double, 2>>& x) {
    int n = (int)D.size();
    std::vector<Mat2> C(n); std::vector<std::array<double, 2>> d(n);
    Mat2 Di = inv2(D[0]); C[0] = mul2(Di, U[0]); d[0] = mv2(Di, b[0]);
    for (int i = 1; i < n; ++i) {
        Mat2 Mi = inv2(sub2(D[i], mul2(L[i], C[i-1])));
        if (i < n-1) C[i] = mul2(Mi, U[i]);
        auto t = mv2(L[i], d[i-1]);
        d[i] = mv2(Mi, {b[i][0]-t[0], b[i][1]-t[1]});
    }
    x.resize(n); x[n-1] = d[n-1];
    for (int i = n-2; i >= 0; --i) { auto t = mv2(C[i], x[i+1]); x[i] = {d[i][0]-t[0], d[i][1]-t[1]}; }
}

bool small_solve(int m, std::vector<double> A, std::vector<double>& b) {
    for (int i = 0; i < m; ++i) {
        int piv = i; double mx = std::abs(A[i*m+i]);
        for (int r = i+1; r < m; ++r) if (std::abs(A[r*m+i]) > mx) { mx = std::abs(A[r*m+i]); piv = r; }
        if (mx < 1e-24) return false;
        if (piv != i) { for (int c = i; c < m; ++c) std::swap(A[i*m+c], A[piv*m+c]); std::swap(b[i], b[piv]); }
        double id = 1.0 / A[i*m+i];
        for (int r = i+1; r < m; ++r) {
            double f = A[r*m+i] * id;
            for (int c = i+1; c < m; ++c) A[r*m+c] -= f * A[i*m+c];
            b[r] -= f * b[i];
        }
    }
    for (int i = m-1; i >= 0; --i) {
        double s = b[i]; for (int c = i+1; c < m; ++c) s -= A[i*m+c] * b[c];
        b[i] = s / A[i*m+i];
    }
    return true;
}

struct MGRFTParams {
    double h, sigma1, sigma2, sigp1, sigp2;
    double qp, qm, c_salt_M, a_ion, l_B, theta, lam1_sq;
    bool use_corr, use_steric;
    int Ns, Nz, Nk, Ntau;
};

void lorentz_poles(double two_tau_I, double eps_s, double theta, double lam2,
                   double& kp, double& km, double& wp, double& wm) {
    double k2 = two_tau_I / eps_s;
    if (lam2 <= 1e-14) { kp = 1e12; km = std::sqrt(std::max(0.0, k2)); wp = 1.0 - 1.0/theta; wm = 1.0/theta; return; }
    if (k2 <= 1e-18)   { kp = std::sqrt(theta / lam2); km = 0.0; wp = 1.0 - 1.0/theta; wm = 1.0/theta; return; }
    double b = theta * (1.0 + lam2 * k2);
    double disc = std::sqrt(std::max(0.0, b*b - 4.0*lam2*theta*k2));
    double yp = (b + disc) / (2.0*lam2), ym = (2.0*theta*k2) / (b + disc);
    kp = std::sqrt(yp); km = std::sqrt(ym);
    double inv_l2 = 1.0 / lam2;
    wp = (yp - inv_l2) / (yp - ym); wm = (inv_l2 - ym) / (yp - ym);
}

inline double erfcx_acc(double x) {
    if (x < 25.0) return std::exp(x*x) * std::erfc(x);
    double ix2 = 1.0 / (x*x);
    return (1.0 / (std::sqrt(PI)*x)) * (1.0 - 0.5*ix2*(1.0 - 1.5*ix2*(1.0 - 2.5*ix2)));
}

double compute_GS_reg(double two_tau_I, double a, double eps_s, double theta, double lam2) {
    if (lam2 <= 1e-14) {
        double kap = std::sqrt(std::max(0.0, two_tau_I / eps_s));
        return (1.0 / (4.0*PI*eps_s)) * (1.0/a - kap * erfcx_acc(a*kap / std::sqrt(PI)));
    }
    double kp, km, wp, wm;
    lorentz_poles(two_tau_I, eps_s, theta, lam2, kp, km, wp, wm);
    double eps_inf = eps_s / theta;
    return (1.0 / (4.0*PI*eps_inf)) * (1.0/a - wp*kp*erfcx_acc(a*kp/std::sqrt(PI)) - wm*km*erfcx_acc(a*km/std::sqrt(PI)));
}

struct Grid { int N, iL, iR; std::vector<double> z, dz_seg, wz_tot, wz_ion; std::vector<int> is_ion; };
Grid build_grid(double h, double a, int Ns, int Nz) {
    Grid g; g.iL = Ns; g.iR = Ns + Nz; g.N = 2*Ns + Nz + 1;
    g.z.resize(g.N);
    double dz_s = (Ns > 0) ? (a / Ns) : 0.0, dz_i = (h - 2.0*a) / Nz;
    for (int i = 0; i < Ns; ++i) g.z[i] = i * dz_s;
    for (int i = 0; i <= Nz; ++i) g.z[Ns + i] = a + i * dz_i;
    for (int i = 1; i <= Ns; ++i) g.z[Ns + Nz + i] = (h - a) + i * dz_s;
    g.dz_seg.resize(g.N - 1); for (int i = 0; i < g.N - 1; ++i) g.dz_seg[i] = g.z[i+1] - g.z[i];
    g.wz_tot.assign(g.N, 0.0); g.wz_ion.assign(g.N, 0.0); g.is_ion.assign(g.N, 0);
    for (int i = 0; i < g.N - 1; ++i) {
        g.wz_tot[i] += 0.5*g.dz_seg[i]; g.wz_tot[i+1] += 0.5*g.dz_seg[i];
        if (i >= g.iL && i < g.iR) { g.wz_ion[i] += 0.5*g.dz_seg[i]; g.wz_ion[i+1] += 0.5*g.dz_seg[i]; }
    }
    for (int i = g.iL; i <= g.iR; ++i) g.is_ion[i] = 1;
    return g;
}

inline double q_disc_dtn(double q2, double dz) { return std::sqrt(q2 + 0.25*q2*q2*dz*dz); }
inline double G_disc_2step(double q2, double dzL, double dzR) { return 1.0 / (q_disc_dtn(q2, dzL) + q_disc_dtn(q2, dzR)); }

void compute_GL_diag(const MGRFTParams& p, const Grid& g, const std::vector<double>& twoI, double tau,
                     const std::vector<double>& gl_x, const std::vector<double>& gl_w,
                     std::vector<double>& GL, double bulk_outer_I = 0.0) {
    // Solve Green's function strictly on the UNIFORM ion-accessible subgrid [g.iL .. g.iR] (spacing dz = (h-2a)/Nz),
    // using exact discrete reflectionless DtN boundary matrices at z=a and z=h-a!
    // Eliminates ALL nonuniform-step artifacts at iL/iR while remaining 100% exact for uniform nonlocal solvent!
    int Ni = g.iR - g.iL + 1;
    double dz = g.dz_seg[g.iL]; // strictly uniform inside [a, h-a]!
    double eps_s = 1.0 / (4.0*PI*p.l_B), eps_inf = eps_s / p.theta;
    bool is_nl = (p.lam1_sq > 1e-14);
    GL.assign(g.N, 0.0);
    double k_scale = 2.0 / p.a_ion;
    std::vector<double> G_hat(Ni), kp_arr(Ni), km_arr(Ni), wp_arr(Ni), wm_arr(Ni);
    for (int m = 0; m < Ni; ++m) {
        int i = g.iL + m;
        lorentz_poles(tau*twoI[i], eps_s, p.theta, is_nl ? p.lam1_sq : 0.0, kp_arr[m], km_arr[m], wp_arr[m], wm_arr[m]);
    }
    double kp_out, km_out, wp_out, wm_out;
    lorentz_poles(tau*bulk_outer_I, eps_s, p.theta, is_nl ? p.lam1_sq : 0.0, kp_out, km_out, wp_out, wm_out);

    if (!is_nl) {
        std::vector<double> d(Ni), e(Ni - 1, -eps_s / dz);
        for (int ik = 0; ik < p.Nk; ++ik) {
            double t = 0.5*(gl_x[ik] + 1.0), k = k_scale * t / (1.0 - t);
            double wk = (k / (2.0*PI)) * (0.5*k_scale / ((1.0 - t)*(1.0 - t))) * gl_w[ik];
            double q_out = q_disc_dtn(k*k + km_out*km_out, dz);
            for (int m = 0; m < Ni; ++m) {
                int i = g.iL + m;
                double wz = (m == 0 || m == Ni - 1) ? 0.5*dz : dz;
                double lap = (m == 0 || m == Ni - 1) ? (eps_s/dz + eps_s*q_out) : (2.0*eps_s/dz);
                d[m] = lap + wz * (eps_s*k*k + tau*twoI[i]);
            }
            tridiag_inv_diag(d, e, G_hat);
            for (int m = 0; m < Ni; ++m) {
                GL[g.iL + m] += wk * (G_hat[m] - (1.0/eps_s) * G_disc_2step(k*k + km_arr[m]*km_arr[m], dz, dz));
            }
        }
    } else {
        double lam2 = p.lam1_sq, deps = eps_s - eps_inf, c_coup = deps / lam2;
        double v1 = 1.0 / (1.0 - lam2*km_out*km_out), v2 = 1.0 / (1.0 - lam2*kp_out*kp_out), inv_det = 1.0 / (v2 - v1);
        std::vector<Mat2> Ablk(Ni), Bblk(Ni - 1, {-eps_inf/dz, 0.0, 0.0, -deps/dz});
        for (int ik = 0; ik < p.Nk; ++ik) {
            double t = 0.5*(gl_x[ik] + 1.0), k = k_scale * t / (1.0 - t);
            double wk = (k / (2.0*PI)) * (0.5*k_scale / ((1.0 - t)*(1.0 - t))) * gl_w[ik];
            double q1 = q_disc_dtn(k*k + km_out*km_out, dz), q2 = q_disc_dtn(k*k + kp_out*kp_out, dz);
            double r00 = eps_inf*(q1*v2 - q2*v1)*inv_det;
            double r01 = eps_inf*(-q1 + q2)*inv_det;
            double r11 = deps*(-v1*q1 + v2*q2)*inv_det;
            for (int m = 0; m < Ni; ++m) {
                int i = g.iL + m;
                double wz = (m == 0 || m == Ni - 1) ? 0.5*dz : dz;
                double lap = (m == 0 || m == Ni - 1) ? (1.0/dz) : (2.0/dz);
                double a00 = eps_inf*lap + wz*(eps_inf*k*k + c_coup + tau*twoI[i]);
                double a01 = -wz*c_coup;
                double a11 = deps*lap + wz*(deps*k*k + c_coup);
                if (m == 0 || m == Ni - 1) { a00 += r00; a01 += r01; a11 += r11; }
                Ablk[m] = {a00, a01, a01, a11};
            }
            block_tridiag_inv_diag00(Ablk, Bblk, G_hat);
            for (int m = 0; m < Ni; ++m) {
                double GS_hat = (1.0/eps_inf)*(wp_arr[m]*G_disc_2step(k*k + kp_arr[m]*kp_arr[m], dz, dz)
                                             + wm_arr[m]*G_disc_2step(k*k + km_arr[m]*km_arr[m], dz, dz));
                GL[g.iL + m] += wk * (G_hat[m] - GS_hat);
            }
        }
    }
}

struct MGRFTResult { double W_ex, P_mid_PB, phi_wall, phi_mid, cp_mid, cp0, max_err; int iters; };

MGRFTResult solve_mgrft(const MGRFTParams& p) {
    bool is_local = (p.lam1_sq < 1e-14);
    int Ns_eff = is_local ? 0 : p.Ns;
    Grid g = build_grid(p.h, p.a_ion, Ns_eff, p.Nz);
    int N = g.N;

    double eps_s = 1.0 / (4.0*PI*p.l_B), eps_inf = eps_s / p.theta;
    double K_over_einf = 1.0 / ((p.theta - 1.0)*eps_inf);
    double v_ion = (4.0/3.0)*PI*p.a_ion*p.a_ion*p.a_ion;
    double cp0 = p.c_salt_M * MOLAR_TO_NM3, cm0 = cp0 * (p.qp / p.qm);
    double twoIb = p.qp*p.qp*cp0 + p.qm*p.qm*cm0;
    double lam2_G = is_local ? 0.0 : p.lam1_sq;

    double GS_b_1 = p.use_corr ? compute_GS_reg(twoIb, p.a_ion, eps_s, p.theta, lam2_G) : 0.0;
    double phis_b = 1.0 - (cp0 + cm0)*v_ion;
    double eta_b = p.use_steric ? (-std::log(phis_b) / v_ion) : 0.0;
    double mu_p = std::log(cp0*v_ion) + 0.5*p.qp*p.qp*GS_b_1 + v_ion*eta_b;
    double mu_m = std::log(cm0*v_ion) + 0.5*p.qm*p.qm*GS_b_1 + v_ion*eta_b;

    std::vector<double> gl_k_x, gl_k_w, gl_t_x, gl_t_w;
    gauss_legendre(p.Nk, gl_k_x, gl_k_w);
    gauss_legendre(p.Ntau, gl_t_x, gl_t_w);

    double corr_b = 0.0;
    if (p.use_corr) {
        for (int it = 0; it < p.Ntau; ++it) {
            double tau = 0.5*(gl_t_x[it] + 1.0), wt = 0.5*gl_t_w[it];
            corr_b += wt * (compute_GS_reg(tau*twoIb, p.a_ion, eps_s, p.theta, lam2_G) - GS_b_1);
        }
    }
    double ent_b = p.use_steric ? (std::log(phis_b) / v_ion) : (-cp0 - cm0);

    std::vector<double> phi(N, 0.0), P(N, 0.0), cp(N, 0.0), cm(N, 0.0), twoI(N, 0.0);
    int Ni = g.iR - g.iL + 1;
    std::vector<double> G1_field(Ni, GS_b_1);

    auto update_ions = [&]() {
        for (int i = 0; i < N; ++i) {
            if (!g.is_ion[i]) { cp[i] = cm[i] = twoI[i] = 0.0; continue; }
            double Gi = G1_field[i - g.iL];
            double ph = std::max(-35.0, std::min(35.0, phi[i]));
            double ap = std::exp(std::max(-60.0, std::min(60.0, mu_p - p.qp*ph - 0.5*p.qp*p.qp*Gi)));
            double am = std::exp(std::max(-60.0, std::min(60.0, mu_m + p.qm*ph - 0.5*p.qm*p.qm*Gi)));
            if (p.use_steric) { double den = 1.0 + ap + am; cp[i] = (ap/den)/v_ion; cm[i] = (am/den)/v_ion; }
            else { cp[i] = ap/v_ion; cm[i] = am/v_ion; }
            twoI[i] = p.qp*p.qp*cp[i] + p.qm*p.qm*cm[i];
        }
    };

    auto solve_elec = [&]() {
        if (is_local) {
            std::vector<double> R(N), d(N), e(N-1), ct(N), dt(N), dp(N);
            for (int i = 0; i < N-1; ++i) e[i] = -eps_s / g.dz_seg[i];
            for (int it = 0; it < 35; ++it) {
                double maxR = 0.0;
                for (int i = 0; i < N; ++i) {
                    double Gi = G1_field[i - g.iL], ph = std::max(-35.0, std::min(35.0, phi[i]));
                    double ap = std::exp(std::max(-60.0, std::min(60.0, mu_p - p.qp*ph - 0.5*p.qp*p.qp*Gi)));
                    double am = std::exp(std::max(-60.0, std::min(60.0, mu_m + p.qm*ph - 0.5*p.qm*p.qm*Gi)));
                    double rho, drho;
                    if (p.use_steric) {
                        double den = 1.0 + ap + am, cpi = (ap/den)/v_ion, cmi = (am/den)/v_ion;
                        rho = p.qp*cpi - p.qm*cmi;
                        drho = p.qp*(-p.qp*cpi + rho*v_ion*cpi) - p.qm*(p.qm*cmi + rho*v_ion*cmi);
                    } else {
                        double cpi = ap/v_ion, cmi = am/v_ion;
                        rho = p.qp*cpi - p.qm*cmi; drho = -(p.qp*p.qp*cpi + p.qm*p.qm*cmi);
                    }
                    double lp = (i > 0 ? (eps_s/g.dz_seg[i-1])*(phi[i]-phi[i-1]) : -p.sigma1)
                              + (i < N-1 ? (eps_s/g.dz_seg[i])*(phi[i]-phi[i+1]) : -p.sigma2);
                    double ld = (i > 0 ? eps_s/g.dz_seg[i-1] : 0.0) + (i < N-1 ? eps_s/g.dz_seg[i] : 0.0);
                    R[i] = lp - g.wz_ion[i]*rho; d[i] = ld - g.wz_ion[i]*drho;
                    maxR = std::max(maxR, std::abs(R[i]));
                }
                if (maxR < 1e-11) break;
                ct[0] = e[0]/d[0]; dt[0] = -R[0]/d[0];
                for (int i = 1; i < N; ++i) {
                    double m = 1.0 / (d[i] - e[i-1]*ct[i-1]);
                    if (i < N-1) ct[i] = e[i]*m;
                    dt[i] = (-R[i] - e[i-1]*dt[i-1])*m;
                }
                dp[N-1] = dt[N-1]; for (int i = N-2; i >= 0; --i) dp[i] = dt[i] - ct[i]*dp[i+1];
                double mdp = 0.0; for (double v : dp) mdp = std::max(mdp, std::abs(v));
                double st = (mdp > 2.5) ? (2.5/mdp) : 1.0;
                for (int i = 0; i < N; ++i) phi[i] += st * dp[i];
            }
        } else {
            std::vector<Mat2> L(N), D(N), U(N); std::vector<std::array<double, 2>> b(N), dx(N);
            for (int it = 0; it < 35; ++it) {
                double maxR = 0.0;
                for (int i = 0; i < N; ++i) {
                    double rho = 0.0, drho = 0.0;
                    if (g.is_ion[i]) {
                        double Gi = G1_field[i - g.iL], ph = std::max(-35.0, std::min(35.0, phi[i]));
                        double ap = std::exp(std::max(-60.0, std::min(60.0, mu_p - p.qp*ph - 0.5*p.qp*p.qp*Gi)));
                        double am = std::exp(std::max(-60.0, std::min(60.0, mu_m + p.qm*ph - 0.5*p.qm*p.qm*Gi)));
                        if (p.use_steric) {
                            double den = 1.0 + ap + am, cpi = (ap/den)/v_ion, cmi = (am/den)/v_ion;
                            rho = p.qp*cpi - p.qm*cmi;
                            drho = p.qp*(-p.qp*cpi + rho*v_ion*cpi) - p.qm*(p.qm*cmi + rho*v_ion*cmi);
                        } else {
                            double cpi = ap/v_ion, cmi = am/v_ion;
                            rho = p.qp*cpi - p.qm*cmi; drho = -(p.qp*p.qp*cpi + p.qm*p.qm*cmi);
                        }
                    }
                    double r0 = -g.wz_ion[i]*rho, d00 = -g.wz_ion[i]*drho, d01 = 0.0;
                    double l00 = 0.0, l01 = 0.0, u00 = 0.0, u01 = 0.0;
                    if (i == 0)   r0 -= p.sigma1;
                    if (i == N-1) r0 -= p.sigma2;
                    if (i > 0)   { double idz = 1.0/g.dz_seg[i-1]; r0 += eps_inf*idz*(phi[i]-phi[i-1]) - 0.5*(P[i-1]+P[i]); d00 += eps_inf*idz; l00 = -eps_inf*idz; l01 = -0.5; d01 -= 0.5; }
                    if (i < N-1) { double idz = 1.0/g.dz_seg[i];   r0 += eps_inf*idz*(phi[i]-phi[i+1]) + 0.5*(P[i]+P[i+1]); d00 += eps_inf*idz; u00 = -eps_inf*idz; u01 = +0.5; d01 += 0.5; }
                    double r1 = 0.0, l10 = 0.0, l11 = 0.0, d10 = 0.0, d11 = 0.0, u10 = 0.0, u11 = 0.0;
                    if (i == 0)        { r1 = P[0] + p.sigp1; d11 = 1.0; }
                    else if (i == N-1) { r1 = P[N-1] - p.sigp2; d11 = 1.0; }
                    else {
                        double cL = K_over_einf*p.lam1_sq/g.dz_seg[i-1], cR = K_over_einf*p.lam1_sq/g.dz_seg[i];
                        r1 = cL*(P[i]-P[i-1]) + cR*(P[i]-P[i+1]) + g.wz_tot[i]*K_over_einf*P[i] + 0.5*(phi[i+1]-phi[i-1]);
                        l10 = -0.5; l11 = -cL; d10 = 0.0; d11 = cL + cR + g.wz_tot[i]*K_over_einf; u10 = +0.5; u11 = -cR;
                    }
                    L[i]={l00,l01,l10,l11}; D[i]={d00,d01,d10,d11}; U[i]={u00,u01,u10,u11}; b[i]={-r0,-r1};
                    maxR = std::max(maxR, std::max(std::abs(r0), std::abs(r1)));
                }
                if (maxR < 1e-11) break;
                block_tridiag_solve(L, D, U, b, dx);
                double mdp = 0.0; for (int i = 0; i < N; ++i) mdp = std::max(mdp, std::abs(dx[i][0]));
                double st = (mdp > 2.5) ? (2.5/mdp) : 1.0;
                for (int i = 0; i < N; ++i) { phi[i] += st*dx[i][0]; P[i] += st*dx[i][1]; }
            }
        }
    };

    int outer_it = 0; double max_err = 0.0, best_err = 1e99;
    std::vector<double> GL_1(N, 0.0), G_eval(Ni), f_cur(Ni);
    const int M_AA = 8; const double beta_AA = 0.12;
    std::vector<std::vector<double>> X_hist, F_hist;
    int max_outer = p.use_corr ? 600 : 1;

    for (outer_it = 0; outer_it < max_outer; ++outer_it) {
        solve_elec(); update_ions();
        if (!p.use_corr) break;
        compute_GL_diag(p, g, twoI, 1.0, gl_k_x, gl_k_w, GL_1);
        max_err = 0.0;
        for (int k = 0; k < Ni; ++k) {
            int i = g.iL + k;
            G_eval[k] = compute_GS_reg(twoI[i], p.a_ion, eps_s, p.theta, lam2_G) + GL_1[i];
            f_cur[k] = G_eval[k] - G1_field[k];
            max_err = std::max(max_err, std::abs(f_cur[k]) * 0.5*std::max(p.qp*p.qp, p.qm*p.qm));
        }
        if (max_err < 1e-10) break;
        // Safeguarded Anderson restart if residual spikes or stagnates
        if (max_err > 2.5 * best_err && !X_hist.empty()) {
            X_hist.clear(); F_hist.clear();
        }
        best_err = std::min(best_err, max_err);
        X_hist.push_back(G1_field); F_hist.push_back(f_cur);
        if ((int)X_hist.size() > M_AA + 1) { X_hist.erase(X_hist.begin()); F_hist.erase(F_hist.begin()); }
        int m = (int)X_hist.size() - 1;
        double beta_use = (outer_it > 300) ? 0.05 : beta_AA;
        if (m == 0 || outer_it > 350) {
            for (int k = 0; k < Ni; ++k) G1_field[k] += beta_use * f_cur[k];
        } else {
            std::vector<double> A(m*m, 0.0), rhs(m, 0.0);
            for (int j = 0; j < m; ++j) {
                for (int l = 0; l < m; ++l) {
                    double s = 0.0; for (int k = 0; k < Ni; ++k) s += (f_cur[k]-F_hist[j][k])*(f_cur[k]-F_hist[l][k]);
                    A[j*m+l] = s;
                }
                A[j*m+j] += 1e-13;
                double sr = 0.0; for (int k = 0; k < Ni; ++k) sr += (f_cur[k]-F_hist[j][k])*f_cur[k];
                rhs[j] = sr;
            }
            if (small_solve(m, A, rhs)) {
                std::vector<double> G_next(Ni);
                for (int k = 0; k < Ni; ++k) {
                    double xb = X_hist[m][k], fb = F_hist[m][k];
                    for (int j = 0; j < m; ++j) { xb -= rhs[j]*(X_hist[m][k]-X_hist[j][k]); fb -= rhs[j]*(F_hist[m][k]-F_hist[j][k]); }
                    G_next[k] = xb + beta_use * fb;
                }
                G1_field = std::move(G_next);
            } else {
                X_hist.clear(); F_hist.clear();
                for (int k = 0; k < Ni; ++k) G1_field[k] += beta_use * f_cur[k];
            }
        }
    }
    solve_elec(); update_ions();

    double W_el = p.sigma1 * phi[0] + p.sigma2 * phi[N-1];
    if (is_local) {
        for (int i = 0; i < N-1; ++i) { double dp = (phi[i+1]-phi[i])/g.dz_seg[i]; W_el -= 0.5*eps_s*dp*dp*g.dz_seg[i]; }
    } else {
        for (int i = 0; i < N-1; ++i) {
            double dzs = g.dz_seg[i], dp = (phi[i+1]-phi[i])/dzs, dP = (P[i+1]-P[i])/dzs;
            W_el += (-0.5*eps_inf*dp*dp*dzs + 0.5*(P[i]+P[i+1])*(phi[i+1]-phi[i])
                     + 0.5*K_over_einf*0.5*(P[i]*P[i]+P[i+1]*P[i+1])*dzs + 0.5*K_over_einf*p.lam1_sq*dP*dP*dzs);
        }
    }
    double W_ent_ex = 0.0;
    for (int i = g.iL; i <= g.iR; ++i) {
        double ent_i = p.use_steric ? (std::log(std::max(1e-15, 1.0-(cp[i]+cm[i])*v_ion))/v_ion) : (-cp[i]-cm[i]);
        W_ent_ex += g.wz_ion[i] * (ent_i - ent_b);
    }
    double W_corr_ex = 0.0;
    if (p.use_corr) {
        compute_GL_diag(p, g, twoI, 1.0, gl_k_x, gl_k_w, GL_1);
        std::vector<double> G1(N, 0.0), GL_t(N, 0.0), corr_int(N, 0.0);
        for (int i = g.iL; i <= g.iR; ++i) G1[i] = compute_GS_reg(twoI[i], p.a_ion, eps_s, p.theta, lam2_G) + GL_1[i];
        for (int it = 0; it < p.Ntau; ++it) {
            double tau = 0.5*(gl_t_x[it] + 1.0), wt = 0.5*gl_t_w[it];
            compute_GL_diag(p, g, twoI, tau, gl_k_x, gl_k_w, GL_t);
            for (int i = g.iL; i <= g.iR; ++i) {
                double Gt = compute_GS_reg(tau*twoI[i], p.a_ion, eps_s, p.theta, lam2_G) + GL_t[i];
                corr_int[i] += wt * (Gt - G1[i]);
            }
        }
        for (int i = g.iL; i <= g.iR; ++i) W_corr_ex += g.wz_ion[i]*(0.5*twoI[i]*corr_int[i] - 0.5*twoIb*corr_b);
    }
    int imid = (g.iL + g.iR) / 2;
    double P_mid = p.use_steric ? (-(std::log(std::max(1e-15, 1.0-(cp[imid]+cm[imid])*v_ion))/v_ion - ent_b))
                                : ((cp[imid]+cm[imid]) - (cp0+cm0));
    return {W_el + W_ent_ex + W_corr_ex, P_mid*KBT_NM3_TO_MPA, phi[0], phi[imid], cp[imid], cp0, max_err, outer_it};
}

double compute_P_MPa(const MGRFTParams& base, double h, double dh = 1e-3, double* worst_err = nullptr) {
    MGRFTParams pm = base; pm.h = h - dh;
    MGRFTParams pp = base; pp.h = h + dh;
    auto rm = solve_mgrft(pm); auto rp = solve_mgrft(pp);
    if (worst_err) *worst_err = std::max(rm.max_err, rp.max_err);
    return -(rp.W_ex - rm.W_ex) / (2.0*dh) * KBT_NM3_TO_MPA;
}

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? std::string(argv[1]) : std::string("data/part3_model_b.json");
    MGRFTParams base;
    base.h = 1.0; base.sigma1 = base.sigma2 = -0.10 * C_M2_TO_E_NM2;
    base.sigp1 = base.sigp2 = 0.0;
    base.qp = 2.0; base.qm = 1.0; base.c_salt_M = 0.1; base.a_ion = 0.20;
    base.l_B = 0.7138; base.theta = 2.5; base.lam1_sq = 0.0;
    base.use_corr = true; base.use_steric = true;
    base.Ns = 24; base.Nz = 120; base.Nk = 40; base.Ntau = 10;

    std::ostringstream js;
    js << std::setprecision(10) << "{\n";

    // 0. SANITY CHECKS
    std::vector<double> gx, gw, GL; gauss_legendre(48, gx, gw);
    Grid g0 = build_grid(1.2, 0.15, 0, 80);
    double twoIb = 0.6 * MOLAR_TO_NM3; std::vector<double> tI(g0.N, twoIb);
    MGRFTParams pt = base; pt.Nk = 48; pt.lam1_sq = 0.0;
    compute_GL_diag(pt, g0, tI, 1.0, gx, gw, GL, twoIb);
    double gl_loc_err = 0.0; for (double v : GL) gl_loc_err = std::max(gl_loc_err, std::abs(v));
    pt.lam1_sq = 0.1225; pt.theta = 2.5;
    compute_GL_diag(pt, g0, tI, 1.0, gx, gw, GL, twoIb);
    double gl_nl_err = 0.0; for (double v : GL) gl_nl_err = std::max(gl_nl_err, std::abs(v));
    std::cout << "=== SANITY 0: max|GL_bulk| local=" << std::scientific << std::setprecision(2) << gl_loc_err
              << ", nonlocal=" << gl_nl_err << " ===\n";
    js << "  \"sanity\": {\"gl_bulk_local\": " << gl_loc_err << ", \"gl_bulk_nonlocal\": " << gl_nl_err << "},\n";

    // 1. CONVERGENCE TABLE (4 resolutions, with (240,48,64,16) beyond primary (120,24,40,10)!)
    // Uses thermodynamically single-phase hydrated radius a=0.25 nm, theta=2.0 (theta_spin=3.698)
    // Includes NL-Zero (sigma^p = 0) control alongside Local 2:1, NL-Water 2:1, and NL-Water 1:1
    std::cout << "\n=== CONVERGENCE TABLE (0.1 M, a=2.5 A, theta=2.0, lam=0.35 nm: Loc 2:1@3, NL-Zero 2:1@2.5, NL-Water 2:1@2.5, NL-Water 1:1@2) ===\n";
    js << "  \"convergence\": [\n";
    std::vector<std::array<int, 4>> res_list = {{60,12,24,6}, {120,24,40,10}, {160,32,48,12}, {240,48,64,16}};
    for (size_t ir = 0; ir < res_list.size(); ++ir) {
        auto [Nz, Ns, Nk, Nt] = res_list[ir];
        MGRFTParams p1 = base; p1.a_ion=0.25; p1.Nz=Nz; p1.Ns=Ns; p1.Nk=Nk; p1.Ntau=Nt; p1.lam1_sq=0.0;
        double e1=0, P_loc = compute_P_MPa(p1, 1.50, 1e-3, &e1); // h/2a = 3.0
        MGRFTParams pz = p1; pz.theta=2.0; pz.lam1_sq=0.35*0.35; pz.sigp1=pz.sigp2=0.0;
        double ez=0, P_nlz21 = compute_P_MPa(pz, 1.25, 1e-3, &ez); // h/2a = 2.5 (sigma^p=0 control)
        MGRFTParams p2 = pz; p2.sigp1=p2.sigp2=-0.10;
        double e2=0, P_nl21 = compute_P_MPa(p2, 1.25, 1e-3, &e2); // h/2a = 2.5 (imposed sigma^p=-0.10)
        MGRFTParams p3 = p2; p3.qp=1.0; p3.qm=1.0;
        double e3=0, P_nl11 = compute_P_MPa(p3, 1.00, 1e-3, &e3); // h/2a = 2.0 (repulsive 1:1)
        std::cout << "  (Nz=" << std::setw(3) << Nz << ",Ns=" << std::setw(2) << Ns << ",Nk=" << std::setw(2) << Nk << ",Nt=" << std::setw(2) << Nt
                  << ") | Loc2:1(3.0)=" << std::fixed << std::showpos << std::setprecision(6) << P_loc
                  << " | NLZero2:1(2.5)=" << P_nlz21 << " | NL2:1(2.5)=" << P_nl21 << " | NL1:1(2.0)=" << P_nl11
                  << " | max_err=" << std::scientific << std::noshowpos << std::setprecision(1) << std::max({e1,ez,e2,e3}) << "\n";
        js << "    {\"Nz\": " << Nz << ", \"Ns\": " << Ns << ", \"Nk\": " << Nk << ", \"Ntau\": " << Nt
           << ", \"P_loc_21_h3\": " << P_loc << ", \"P_nl_zero_21_h2p5\": " << P_nlz21
           << ", \"P_nl_21_h2p5\": " << P_nl21 << ", \"P_nl_11_h2\": " << P_nl11
           << ", \"max_err\": " << std::max({e1,ez,e2,e3}) << "}" << (ir+1 < res_list.size() ? ",\n" : "\n");
    }
    js << "  ],\n";

    // 2. BENCHMARK: Agrawal-Wang (2306.10137) Figs 1a, 2a, 3a
    std::cout << "\n=== BENCHMARKS: Agrawal-Wang (2306.10137) Figs 1a, 2a, 3a (Nz=120, Nk=40, Ntau=10) ===\n";
    js << "  \"benchmarks_agrawal2023\": [\n";
    bool first_bm = true;
    auto run_bm = [&](const std::string& tag, double sig_Cm2, double qp, double cb, double a_nm, std::vector<double> hrs) {
        MGRFTParams p = base; p.lam1_sq = 0.0; p.sigp1 = p.sigp2 = 0.0;
        p.sigma1 = p.sigma2 = sig_Cm2 * C_M2_TO_E_NM2; p.qp = qp; p.qm = 1.0; p.c_salt_M = cb; p.a_ion = a_nm;
        std::cout << "  " << std::left << std::setw(28) << tag << std::right << ":";
        for (double hr : hrs) {
            double er = 0; double P = compute_P_MPa(p, hr * 2.0 * a_nm, 1e-3, &er);
            std::cout << " " << std::fixed << std::setprecision(1) << hr << ":" << std::showpos << std::setprecision(3) << P << std::noshowpos;
            if (!first_bm) js << ",\n"; first_bm = false;
            js << "    {\"tag\": \"" << tag << "\", \"h_over_2a\": " << hr << ", \"P_MPa\": " << P << ", \"err\": " << er << "}";
        }
        std::cout << "\n";
    };
    run_bm("Fig1a_sig-0.01_2:1", -0.01, 2.0, 0.1, 0.15, {1.5, 2.0, 2.5, 3.0, 4.0, 6.0});
    run_bm("Fig1a_sig-0.10_2:1", -0.10, 2.0, 0.1, 0.15, {1.5, 2.0, 2.5, 3.0, 4.0, 6.0});
    run_bm("Fig1a_sig-0.15_2:1", -0.15, 2.0, 0.1, 0.15, {1.5, 2.0, 2.5, 3.0, 4.0, 6.0});
    run_bm("Fig2a_1:1_a2A",      -0.15, 1.0, 0.1, 0.20, {1.5, 2.0, 2.5, 3.0, 4.0, 6.0});
    run_bm("Fig2a_2:1_a2A",      -0.15, 2.0, 0.1, 0.20, {1.5, 2.0, 2.5, 3.0, 4.0, 6.0});
    run_bm("Fig2a_3:1_a2A",      -0.15, 3.0, 0.1, 0.20, {1.5, 2.0, 2.5, 3.0, 4.0, 6.0});
    run_bm("Fig3a_cb0.001_2:1",  -0.05, 2.0, 0.001, 0.15, {2.0, 3.0, 4.0, 6.0, 8.0});
    run_bm("Fig3a_cb0.100_2:1",  -0.05, 2.0, 0.100, 0.15, {2.0, 3.0, 4.0, 6.0, 8.0});
    run_bm("Fig3a_cb1.000_2:1",  -0.05, 2.0, 1.000, 0.15, {2.0, 3.0, 4.0, 6.0, 8.0});
    js << "\n  ],\n";

    // 3. MODEL B SINGLE-PHASE DIAGRAM: Strictly Single-Phase Regime (theta=2.0 < theta_spin=3.698 at hydrated a=2.5 A, lam=0.35 nm)
    std::cout << "\n=== MODEL B SINGLE-PHASE DIAGRAM (a=2.5 A, theta=2.0 [eps_inf=39.25], lam=0.35 nm; strictly single-phase) ===\n";
    js << "  \"unified_phase\": [\n";
    bool first_u = true;
    auto sweep_u = [&](const std::string& label, double sig_Cm2, double sig_p, double qp, double qm, double cb, double lam, std::vector<double> hrs) {
        MGRFTParams p = base; p.theta = 2.0; p.a_ion = 0.25;
        p.qp = qp; p.qm = qm; p.c_salt_M = cb;
        p.sigma1 = p.sigma2 = sig_Cm2 * C_M2_TO_E_NM2;
        p.sigp1 = p.sigp2 = sig_p; p.lam1_sq = lam * lam;
        double minP = 1e99, h_min = 0.0, worst_e = 0.0;
        std::vector<double> Ps;
        for (double hr : hrs) {
            double er = 0; double P = compute_P_MPa(p, hr * 2.0 * p.a_ion, 1e-3, &er);
            Ps.push_back(P); worst_e = std::max(worst_e, er);
            if (P < minP) { minP = P; h_min = hr; }
        }
        std::cout << "  " << std::left << std::setw(34) << label << std::right
                  << " sig=" << std::fixed << std::showpos << std::setprecision(2) << sig_Cm2
                  << " | P_min=" << std::setprecision(3) << minP << " MPa @h/2a=" << std::noshowpos << std::setprecision(1) << h_min
                  << " | P(2.5)=" << std::showpos << std::setprecision(3) << Ps[1]
                  << " | err=" << std::scientific << std::noshowpos << std::setprecision(1) << worst_e << "\n";
        if (!first_u) js << ",\n"; first_u = false;
        js << "    {\"label\": \"" << label << "\", \"sigma_Cm2\": " << sig_Cm2 << ", \"sig_p\": " << sig_p
           << ", \"qp\": " << qp << ", \"qm\": " << qm << ", \"cb_M\": " << cb << ", \"lam_nm\": " << lam
           << ", \"P_min_MPa\": " << minP << ", \"h_min_over_2a\": " << h_min << ", \"max_err\": " << worst_e
           << ", \"P_profile\": [";
        for (size_t i = 0; i < Ps.size(); ++i) js << (i ? ", " : "") << Ps[i];
        js << "], \"h_grid\": [";
        for (size_t i = 0; i < hrs.size(); ++i) js << (i ? ", " : "") << hrs[i];
        js << "]}";
    };

    std::vector<double> hrs_u = {2.0, 2.5, 3.0, 4.0, 6.0};
    // 3A. Multivalent threshold sweep across |sigma| in {0.02, 0.04, 0.06, 0.08, 0.10} C/m^2
    // Includes sigma^p = 0 nonlocal controls (NL_Zero_2:1_anionic and NL_Zero_1:2_cationic)
    for (double s : {0.02, 0.04, 0.06, 0.08, 0.10}) {
        sweep_u("Local_2:1_anionic",    -s,  0.00, 2.0, 1.0, 0.1, 0.00, hrs_u);
        sweep_u("NL_Zero_2:1_anionic",  -s,  0.00, 2.0, 1.0, 0.1, 0.35, hrs_u);
        sweep_u("NL_Zero_1:2_cationic", +s,  0.00, 1.0, 2.0, 0.2, 0.35, hrs_u);
        sweep_u("NL_Water_2:1_anionic", -s, -0.10, 2.0, 1.0, 0.1, 0.35, hrs_u);
        sweep_u("NL_Water_1:2_cationic",+s, -0.10, 1.0, 2.0, 0.2, 0.35, hrs_u);
        sweep_u("NL_Alcoh_1:2_cationic",+s, +0.10, 1.0, 2.0, 0.2, 0.35, hrs_u);
        sweep_u("NL_Alcoh_2:1_anionic", -s, +0.10, 2.0, 1.0, 0.1, 0.35, hrs_u);
    }
    // 3B. Monovalent 1:1 nonlocal-correlation sweep across |sigma| in {0.02, 0.05, 0.10} C/m^2 (strictly repulsive; includes sigma^p = 0 controls)
    for (double s : {0.02, 0.05, 0.10}) {
        sweep_u("Local_1:1_anionic",    -s,  0.00, 1.0, 1.0, 0.1, 0.00, hrs_u);
        sweep_u("NL_Zero_1:1_anionic",  -s,  0.00, 1.0, 1.0, 0.1, 0.35, hrs_u);
        sweep_u("NL_Zero_1:1_cationic", +s,  0.00, 1.0, 1.0, 0.1, 0.35, hrs_u);
        sweep_u("NL_Water_1:1_anionic", -s, -0.10, 1.0, 1.0, 0.1, 0.35, hrs_u);
        sweep_u("NL_Water_1:1_cationic",+s, -0.10, 1.0, 1.0, 0.1, 0.35, hrs_u);
        sweep_u("NL_Alcoh_1:1_cationic",+s, +0.10, 1.0, 1.0, 0.1, 0.35, hrs_u);
        sweep_u("NL_Alcoh_1:1_anionic", -s, +0.10, 1.0, 1.0, 0.1, 0.35, hrs_u);
    }
    // 3C. Salt concentration dependence in nonlocal water (sigma=-0.06 vs +0.06, 2:1 vs 1:2, plus sigma^p = 0 control)
    for (double cb : {0.005, 0.05, 0.1, 0.5, 1.0}) {
        sweep_u("NL_Zero_2:1_salt",   -0.06,  0.00, 2.0, 1.0, cb,       0.35, hrs_u);
        sweep_u("NL_Water_2:1_salt",  -0.06, -0.10, 2.0, 1.0, cb,       0.35, hrs_u);
        sweep_u("NL_Water_1:2_salt",  +0.06, -0.10, 1.0, 2.0, 2.0 * cb, 0.35, hrs_u);
    }
    js << "\n  ],\n";

    // 3D. SENSITIVITY TO IMPOSED INTERFACIAL POLARIZATION sigma^p (|sigma|=0.10 C/m^2, 0.1 M div, a=2.5 A, theta=2.0, lam=0.35 nm)
    std::cout << "\n=== MODEL B SENSITIVITY TO IMPOSED sigma^p (|sigma|=0.10 C/m^2, 2:1 anionic, 0.1 M) ===\n";
    js << "  \"sigp_sensitivity\": [\n";
    std::vector<double> sigps = {-0.20, -0.15, -0.10, -0.05, 0.00, +0.05, +0.10, +0.15, +0.20};
    for (size_t ip = 0; ip < sigps.size(); ++ip) {
        double sp = sigps[ip];
        MGRFTParams p = base; p.theta = 2.0; p.a_ion = 0.25; p.qp = 2.0; p.qm = 1.0; p.c_salt_M = 0.1;
        p.sigma1 = p.sigma2 = -0.10 * C_M2_TO_E_NM2; p.sigp1 = p.sigp2 = sp; p.lam1_sq = 0.35 * 0.35;
        double minP = 1e99, h_min = 0.0, worst_e = 0.0;
        std::vector<double> Ps;
        for (double hr : hrs_u) {
            double er = 0; double P = compute_P_MPa(p, hr * 2.0 * p.a_ion, 1e-3, &er);
            Ps.push_back(P); worst_e = std::max(worst_e, er);
            if (P < minP) { minP = P; h_min = hr; }
        }
        std::cout << "  sig_p=" << std::fixed << std::showpos << std::setprecision(2) << sp
                  << " e/nm^2 | P_min=" << std::setprecision(4) << minP << " MPa @h/2a=" << std::noshowpos << std::setprecision(1) << h_min
                  << " | err=" << std::scientific << std::setprecision(1) << worst_e << "\n";
        js << "    {\"sig_p_e_nm2\": " << sp << ", \"P_min_MPa\": " << minP << ", \"h_min_over_2a\": " << h_min
           << ", \"max_err\": " << worst_e << ", \"P_profile\": [";
        for (size_t i = 0; i < Ps.size(); ++i) js << (i ? ", " : "") << Ps[i];
        js << "]}" << (ip + 1 < sigps.size() ? ",\n" : "\n");
    }
    js << "  ],\n";

    // 3E. NEUTRAL-PLATE INTERFACIAL POTENTIAL CALIBRATION FOR sigma^p (sigma=0, 1:1 0.1 M, a=2.5 A, theta=2.0, lam=0.35 nm)
    std::cout << "\n=== NEUTRAL-PLATE POTENTIAL CALIBRATION FOR sigma^p (sigma=0, 1:1 0.1 M, h=4.0 nm isolated limit) ===\n";
    js << "  \"neutral_plate_reference\": [\n";
    double eps_s_ref = 1.0 / (4.0 * PI * base.l_B);
    std::vector<double> ref_sps = {-0.10, -0.05, 0.00, +0.05, +0.10};
    for (size_t ir = 0; ir < ref_sps.size(); ++ir) {
        double sp = ref_sps[ir];
        MGRFTParams p = base; p.h = 4.0; p.a_ion = 0.25; p.theta = 2.0; p.lam1_sq = 0.35 * 0.35;
        p.qp = 1.0; p.qm = 1.0; p.c_salt_M = 0.1; p.sigma1 = p.sigma2 = 0.0; p.sigp1 = p.sigp2 = sp;
        auto r = solve_mgrft(p);
        double phi_saltfree = sp * 0.35 * std::sqrt(2.0) / eps_s_ref; // exact salt-free isolated neutral wall potential (kBT/e)
        double phi_saltfree_theta15p7 = sp * 0.35 * std::sqrt(15.7) / eps_s_ref;
        std::cout << "  sig_p=" << std::fixed << std::showpos << std::setprecision(2) << sp
                  << " e/nm^2 | phi_w(0.1M)=" << std::setprecision(4) << r.phi_wall << " kBT/e (" << std::setprecision(2) << r.phi_wall * 25.69 << " mV)"
                  << " | phi_w(salt-free,th=2)=" << std::setprecision(2) << phi_saltfree * 25.69 << " mV"
                  << " | phi_w(salt-free,th=15.7)=" << phi_saltfree_theta15p7 * 25.69 << " mV" << std::noshowpos << "\n";
        js << "    {\"sig_p_e_nm2\": " << sp << ", \"phi_wall_0p1M_kBT\": " << r.phi_wall
           << ", \"phi_wall_0p1M_mV\": " << r.phi_wall * 25.69
           << ", \"phi_wall_saltfree_theta2_mV\": " << phi_saltfree * 25.69
           << ", \"phi_wall_saltfree_theta15p7_mV\": " << phi_saltfree_theta15p7 * 25.69 << "}"
           << (ir + 1 < ref_sps.size() ? ",\n" : "\n");
    }
    js << "  ],\n";

    // 3F. MECHANISM OF sigma^p SPLITTING: Mean-Field (use_corr=false) vs Full MGRFT (use_corr=true)
    //     and comparison against equivalent free-charge shift d_sigma = +-0.10 e/nm^2 at sigma^p = 0
    std::cout << "\n=== MODEL B MECHANISM OF sigma^p SPLITTING (|sigma|=0.10 C/m^2, 2:1 0.1 M, a=2.5 A, th=2, lam=0.35 nm) ===\n";
    js << "  \"sigp_mechanism_decomposition\": {\n    \"mf_vs_mgrft\": [\n";
    std::vector<double> mech_sps = {-0.10, 0.00, +0.10};
    for (size_t im = 0; im < mech_sps.size(); ++im) {
        double sp = mech_sps[im];
        MGRFTParams p = base; p.theta = 2.0; p.a_ion = 0.25; p.lam1_sq = 0.35*0.35;
        p.qp = 2.0; p.qm = 1.0; p.c_salt_M = 0.1; p.sigma1 = p.sigma2 = -0.10 * C_M2_TO_E_NM2; p.sigp1 = p.sigp2 = sp;
        p.use_corr = false;
        double P_mf_25 = compute_P_MPa(p, 2.5*2*p.a_ion, 1e-3);
        double P_mf_30 = compute_P_MPa(p, 3.0*2*p.a_ion, 1e-3);
        p.use_corr = true;
        double P_mg_25 = compute_P_MPa(p, 2.5*2*p.a_ion, 1e-3);
        double P_mg_30 = compute_P_MPa(p, 3.0*2*p.a_ion, 1e-3);
        std::cout << "  sig_p=" << std::fixed << std::showpos << std::setprecision(2) << sp
                  << " | h/2a=2.5: MF=" << std::setprecision(4) << P_mf_25 << ", MGRFT=" << P_mg_25
                  << ", corr_diff=" << (P_mg_25 - P_mf_25)
                  << " | h/2a=3.0: MF=" << P_mf_30 << ", MGRFT=" << P_mg_30
                  << ", corr_diff=" << (P_mg_30 - P_mf_30) << std::noshowpos << "\n";
        js << "      {\"sig_p_e_nm2\": " << sp
           << ", \"P_mf_h2p5\": " << P_mf_25 << ", \"P_mgrft_h2p5\": " << P_mg_25 << ", \"P_corr_diff_h2p5\": " << (P_mg_25 - P_mf_25)
           << ", \"P_mf_h3p0\": " << P_mf_30 << ", \"P_mgrft_h3p0\": " << P_mg_30 << ", \"P_corr_diff_h3p0\": " << (P_mg_30 - P_mf_30) << "}"
           << (im + 1 < mech_sps.size() ? ",\n" : "\n");
    }
    js << "    ],\n    \"free_charge_shift_control\": [\n";
    double sig0_e = -0.10 * C_M2_TO_E_NM2;
    std::vector<double> dsigs = {-0.10, 0.00, +0.10};
    for (size_t id = 0; id < dsigs.size(); ++id) {
        MGRFTParams p = base; p.theta = 2.0; p.a_ion = 0.25; p.lam1_sq = 0.35*0.35; p.use_corr = true;
        p.qp = 2.0; p.qm = 1.0; p.c_salt_M = 0.1; p.sigma1 = p.sigma2 = sig0_e + dsigs[id]; p.sigp1 = p.sigp2 = 0.0;
        double minP = 1e99, h_min = 0.0;
        for (double hr : hrs_u) { double P = compute_P_MPa(p, hr*2*p.a_ion, 1e-3); if (P < minP) { minP = P; h_min = hr; } }
        std::cout << "  free-charge control (sig_p=0): d_sig=" << std::fixed << std::showpos << std::setprecision(2) << dsigs[id]
                  << " e/nm^2 (sig=" << std::setprecision(4) << (sig0_e + dsigs[id])/C_M2_TO_E_NM2 << " C/m^2) | P_min="
                  << minP << " MPa @h/2a=" << std::noshowpos << std::setprecision(1) << h_min << "\n";
        js << "      {\"d_sigma_e_nm2\": " << dsigs[id] << ", \"sigma_Cm2\": " << (sig0_e + dsigs[id])/C_M2_TO_E_NM2
           << ", \"P_min_MPa\": " << minP << ", \"h_min_over_2a\": " << h_min << "}"
           << (id + 1 < dsigs.size() ? ",\n" : "\n");
    }
    js << "    ]\n  },\n";

    // 3G. HIGH-THETA SINGLE-PHASE 1:1 MONOVALENT CHECK (a=2.5 A, lam=0.40 nm, theta_spin=14.888, c=0.1 M)
    //     Verifies strict 1:1 repulsion all the way up to theta=14.0 (eps_inf=5.61, near water's eps_inf=5)
    std::cout << "\n=== HIGH-THETA SINGLE-PHASE 1:1 CHECK (a=2.5 A, lam=0.40 nm, theta_spin=14.888, 0.1 M) ===\n";
    js << "  \"high_theta_11_check\": [\n";
    bool first_ht = true;
    std::vector<double> hrs_11 = {1.5, 2.0, 2.5, 3.0, 4.0, 6.0};
    for (double th : {2.0, 6.0, 10.0, 12.0, 14.0}) {
        for (double sp : {-0.10, 0.00, +0.10}) {
            MGRFTParams p = base; p.a_ion = 0.25; p.theta = th; p.lam1_sq = 0.40*0.40;
            p.qp = 1.0; p.qm = 1.0; p.c_salt_M = 0.1; p.sigma1 = p.sigma2 = -0.10 * C_M2_TO_E_NM2; p.sigp1 = p.sigp2 = sp;
            double minP = 1e99, h_min = 0.0, worst_e = 0.0, P_h2 = 0.0;
            for (double hr : hrs_11) {
                double er = 0; double P = compute_P_MPa(p, hr*2*p.a_ion, 1e-3, &er);
                worst_e = std::max(worst_e, er);
                if (std::abs(hr - 2.0) < 1e-6) P_h2 = P;
                if (P < minP) { minP = P; h_min = hr; }
            }
            std::cout << "  1:1 th=" << std::fixed << std::setprecision(1) << std::setw(4) << th
                      << " (eps_inf=" << std::setw(5) << 78.5/th << ") sig_p=" << std::showpos << std::setprecision(2) << sp
                      << " | P(2.0)=" << std::setprecision(3) << P_h2 << " | P_min=" << std::setprecision(4) << minP
                      << " @" << std::noshowpos << std::setprecision(1) << h_min << " | err=" << std::scientific << worst_e << "\n";
            if (!first_ht) js << ",\n"; first_ht = false;
            js << "    {\"theta\": " << th << ", \"eps_inf\": " << (78.5/th) << ", \"sig_p_e_nm2\": " << sp
               << ", \"sigma_Cm2\": -0.10, \"P_h2_MPa\": " << P_h2 << ", \"P_min_MPa\": " << minP
               << ", \"h_min_over_2a\": " << h_min << ", \"max_err\": " << worst_e << "}";
        }
    }
    js << "\n  ],\n";

    // 3H. HIGH-SALT RESOLUTION CHECK AT (240,48,64,16) FOR c_div = 0.5-1.0 M (|sigma|=0.06 C/m^2)
    std::cout << "\n=== HIGH-SALT RESOLUTION CHECK AT (240,48,64,16) (|sigma|=0.06 C/m^2, c_div=0.5-1.0 M) ===\n";
    js << "  \"high_salt_refinement\": [\n";
    std::vector<std::tuple<std::string,double,double,double,double,double,double>> hs_cases = {
        {"NL_Water_2:1_0.5M_h3", -0.06, -0.10, 2.0, 1.0, 0.5, 3.0},
        {"NL_Zero_2:1_0.5M_h6",  -0.06,  0.00, 2.0, 1.0, 0.5, 6.0},
        {"NL_Water_1:2_0.5M_h6", +0.06, -0.10, 1.0, 2.0, 1.0, 6.0},
        {"NL_Zero_2:1_1.0M_h6",  -0.06,  0.00, 2.0, 1.0, 1.0, 6.0},
        {"NL_Water_2:1_1.0M_h6", -0.06, -0.10, 2.0, 1.0, 1.0, 6.0},
        {"NL_Water_1:2_1.0M_h6", +0.06, -0.10, 1.0, 2.0, 2.0, 6.0}
    };
    for (size_t ih = 0; ih < hs_cases.size(); ++ih) {
        auto [lbl, sig, sp, qp, qm, cb, hr] = hs_cases[ih];
        MGRFTParams p = base; p.a_ion = 0.25; p.theta = 2.0; p.lam1_sq = 0.35*0.35;
        p.Nz = 240; p.Ns = 48; p.Nk = 64; p.Ntau = 16;
        p.sigma1 = p.sigma2 = sig*C_M2_TO_E_NM2; p.sigp1 = p.sigp2 = sp; p.qp = qp; p.qm = qm; p.c_salt_M = cb;
        double er = 0; double P = compute_P_MPa(p, hr*2*p.a_ion, 1e-3, &er);
        std::cout << "  " << std::left << std::setw(22) << lbl << " | P(240)=" << std::showpos << std::fixed << std::setprecision(6) << P
                  << " MPa | err=" << std::noshowpos << std::scientific << std::setprecision(1) << er << "\n";
        js << "    {\"label\": \"" << lbl << "\", \"h_over_2a\": " << hr << ", \"P_MPa_240\": " << P << ", \"err\": " << er << "}"
           << (ih + 1 < hs_cases.size() ? ",\n" : "\n");
    }
    js << "  ],\n";

    // 3I. LAMBDA -> 0+ LOCAL-LIMIT CONTINUITY & STERN-LAYER PENETRATION (xi/a) CHECK
    std::cout << "\n=== LAMBDA -> 0+ LOCAL-LIMIT & STERN-LAYER PENETRATION CHECK (|sigma|=0.10 C/m^2, 2:1 0.1 M, a=2.5 A, th=2.0) ===\n";
    js << "  \"lambda_penetration_check\": [\n";
    bool first_lp = true;
    for (double lam_v : {0.05, 0.15, 0.25, 0.50}) {
        double xi_over_a = (lam_v / std::sqrt(2.0)) / 0.25;
        for (double sp : {-0.10, 0.00, +0.10}) {
            MGRFTParams p = base; p.a_ion = 0.25; p.theta = 2.0; p.lam1_sq = lam_v * lam_v;
            p.sigma1 = p.sigma2 = -0.10 * C_M2_TO_E_NM2; p.sigp1 = p.sigp2 = sp; p.qp = 2.0; p.qm = 1.0; p.c_salt_M = 0.1;
            double P25 = 0.0, minP = 1e9, hmin = 0.0, worst_e = 0.0;
            for (double hr : {2.0, 2.5, 3.0, 4.0, 6.0}) {
                double er = 0.0; double P = compute_P_MPa(p, hr * 2.0 * p.a_ion, 1e-3, &er);
                worst_e = std::max(worst_e, er);
                if (std::abs(hr - 2.5) < 1e-9) P25 = P;
                if (P < minP) { minP = P; hmin = hr; }
            }
            std::cout << "  lam=" << std::fixed << std::setprecision(2) << lam_v << " nm (xi/a=" << xi_over_a
                      << ") sig_p=" << std::showpos << sp << " | P(2.5)=" << std::setprecision(4) << P25
                      << " | P_min=" << minP << " @" << std::noshowpos << std::setprecision(1) << hmin
                      << " | err=" << std::scientific << worst_e << "\n";
            if (!first_lp) js << ",\n"; first_lp = false;
            js << "    {\"lam_nm\": " << lam_v << ", \"xi_over_a\": " << xi_over_a << ", \"sig_p_e_nm2\": " << sp
               << ", \"P_h2p5_MPa\": " << P25 << ", \"P_min_MPa\": " << minP
               << ", \"h_min_over_2a\": " << hmin << ", \"max_err\": " << worst_e << "}";
        }
    }
    js << "\n  ],\n";

    // 4A. EXACT BULK SPINODAL BOUNDARY theta_spin(a, lam, z) where min_{c>0} d(mu_salt)/dc = 0
    std::cout << "\n=== EXACT BULK SPINODAL BOUNDARY theta_spin(a, lam, z) FOR LORENTZIAN NONLOCAL-MGRFT ===\n";
    js << "  \"bulk_spinodal_boundary\": [\n";
    double eps_s_bulk = 1.0 / (4.0 * PI * base.l_B);
    std::vector<std::tuple<int, double, double>> spin_cases = {
        {1, 0.15, 0.40}, {1, 0.20, 0.40}, {1, 0.25, 0.40},
        {2, 0.15, 0.35}, {2, 0.20, 0.35}, {2, 0.25, 0.35}, {2, 0.30, 0.35}
    };
    for (size_t is = 0; is < spin_cases.size(); ++is) {
        auto [qp, a_sp, lam_sp] = spin_cases[is];
        double v_sp = (4.0 / 3.0) * PI * a_sp * a_sp * a_sp;
        double lo = 1.0, hi = 25.0;
        for (int bi = 0; bi < 45; ++bi) {
            double mid = 0.5 * (lo + hi);
            double min_dmu = 1e9;
            for (int ic = 1; ic < 250; ++ic) {
                double cM = 0.005 * std::pow(400.0, (double)ic / 249.0);
                double cp = cM * MOLAR_TO_NM3, cm = qp * cp;
                if ((cp + cm) * v_sp >= 0.95) break;
                double dc = cM * 1e-4;
                auto mu_s = [&](double c) {
                    double cp1 = c * MOLAR_TO_NM3, cm1 = qp * cp1;
                    double tI = qp * qp * cp1 + cm1, ph = 1.0 - (cp1 + cm1) * v_sp;
                    double g = compute_GS_reg(tI, a_sp, eps_s_bulk, mid, lam_sp * lam_sp);
                    return std::log(cp1 * v_sp) + 0.5 * qp * qp * g - std::log(ph)
                         + qp * (std::log(cm1 * v_sp) + 0.5 * g - std::log(ph));
                };
                double dmu = (mu_s(cM + dc) - mu_s(cM - dc)) / (2.0 * dc) * cM;
                if (dmu < min_dmu) min_dmu = dmu;
            }
            if (min_dmu > 0.0) lo = mid; else hi = mid;
        }
        std::cout << "  " << qp << ":1  a=" << std::fixed << std::setprecision(2) << a_sp
                  << " nm  lam=" << lam_sp << " nm  =>  theta_spin=" << std::setprecision(3) << lo
                  << " (eps_inf_min=" << std::setprecision(1) << 78.5 / lo << ")\n";
        js << "    {\"valency\": \"" << qp << ":1\", \"a_nm\": " << a_sp << ", \"lam_nm\": " << lam_sp
           << ", \"theta_spin\": " << lo << ", \"eps_inf_min\": " << (78.5 / lo) << "}"
           << (is + 1 < spin_cases.size() ? ",\n" : "\n");
    }
    js << "  ],\n";

    // 4B. SLAB DIAGNOSTIC OF NAIVE LORENTZIAN CONDENSATION INSTABILITY (theta sweep at a=1.5 A, lam=0.40 nm, 1:1 0.1 M)
    std::cout << "\n=== NAIVE LORENTZIAN DIELECTRIC SPINODAL DIAGNOSTIC (1:1 0.1 M, a=1.5 A, lam=0.40 nm, h=1.8 nm) ===\n";
    js << "  \"lorentzian_spinodal_diag\": [\n";
    std::vector<double> thetas = {1.5, 2.0, 3.0, 4.0, 6.0, 10.0, 15.7};
    for (size_t it = 0; it < thetas.size(); ++it) {
        MGRFTParams p = base; p.h = 1.8; p.a_ion = 0.15; p.qp = 1.0; p.qm = 1.0; p.c_salt_M = 0.1;
        p.sigma1 = p.sigma2 = -0.05 * C_M2_TO_E_NM2; p.sigp1 = p.sigp2 = -0.05;
        p.theta = thetas[it]; p.lam1_sq = 0.40 * 0.40;
        auto r = solve_mgrft(p);
        double ratio = r.cp_mid / r.cp0;
        std::cout << "  theta=" << std::fixed << std::setprecision(1) << std::setw(4) << p.theta
                  << " (eps_inf=" << std::setprecision(1) << std::setw(4) << 78.5/p.theta
                  << ") | c_mid/c_bulk=" << std::scientific << std::setprecision(3) << ratio
                  << " | err=" << std::setprecision(1) << r.max_err
                  << (ratio > 10.0 ? " [CONDENSED IONIC LIQUID!]" : " [homogeneous electrolyte]") << "\n";
        js << "    {\"theta\": " << p.theta << ", \"eps_inf\": " << (78.5/p.theta)
           << ", \"c_mid_over_c_bulk\": " << ratio << ", \"err\": " << r.max_err << "}"
           << (it + 1 < thetas.size() ? ",\n" : "\n");
    }
    js << "  ]\n}\n";

    std::ofstream out(out_path);
    out << js.str();
    out.close();
    std::cout << "\nSaved " << out_path << " successfully!\n";
    return 0;
}
