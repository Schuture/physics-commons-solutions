// fp2d_solver.cpp — 1D slab, 1D sphere, and 2D axisymmetric (r,theta) + frequency (x)
// resonant Lyman-alpha Fokker-Planck radiative transfer solver (Chang-Cooper in x,
// harmonic/Marshak flux limiting, exact Nebrin+2025 2p->2s + H2 destruction + recoil + div(v)).
//
// Compile: g++ -O3 -march=native -fopenmp fp2d_solver.cpp -o fp2d_solver
//
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <cmath>
#include <string>
#include <algorithm>
#include <iomanip>
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "atomic_rates.hpp"

using namespace lya;

// Build stretched symmetric frequency grid covering [-x_max, +x_max]
// Fine resolution near |x| <= 6 (core) and log-stretched in the Lorentz wings.
static void build_x_grid(int Nx, double x_max, double x_lin,
                         std::vector<double>& x_c, std::vector<double>& dx,
                         std::vector<double>& x_f) {
    // Ensure even Nx so x=0 sits at center interface (symmetric)
    int nh = Nx / 2;
    std::vector<double> xf_pos(nh + 1, 0.0);
    // Split nh: 30% up to x_lin linearly, 70% log-stretched from x_lin to x_max
    int n_lin = std::max(4, (int)(0.30 * nh));
    int n_log = nh - n_lin;
    if (x_max <= x_lin * 1.2) {
        for (int k = 0; k <= nh; ++k) xf_pos[k] = x_max * k / nh;
    } else {
        for (int k = 0; k <= n_lin; ++k) xf_pos[k] = x_lin * k / n_lin;
        double ratio = x_max / x_lin;
        for (int k = 1; k <= n_log; ++k) {
            xf_pos[n_lin + k] = x_lin * std::pow(ratio, (double)k / n_log);
        }
    }
    x_f.resize(Nx + 1);
    for (int k = 0; k <= nh; ++k) {
        x_f[nh + k] = xf_pos[k];
        x_f[nh - k] = -xf_pos[k];
    }
    x_c.resize(Nx);
    dx.resize(Nx);
    for (int k = 0; k < Nx; ++k) {
        x_c[k] = 0.5 * (x_f[k] + x_f[k + 1]);
        dx[k] = x_f[k + 1] - x_f[k];
    }
}

// Compute Chang-Cooper flux coefficients across face between k and k+1:
// Frequency flux: F_x = -( D_face * (J_{k+1} - J_k)/dx_f + A_face * (w*J_{k+1} + (1-w)*J_k) )
// written in exact exponential-fitting form using Bernoulli functions:
// F_x = -(D_face / dx_f) * [ B(-Pe) * J_{k+1} - B(Pe) * J_k ], where Pe = A_face * dx_f / D_face.
// Here D_face = 0.5 * phi_face, A_face = xbar * phi_face + div_v / (3 * b * alpha0_face).
// Multiplying by alpha0*dV gives operator on J:
//   d/dx( -F_x ) -> -(F_{k+1/2} - F_{k-1/2}) / dx_k   (Wait: PDE is -div_r(D grad J) + d_x(F_x) + alpha0*pd*phi*J = j_s)
// Let's check sign:
//   F_x = -0.5 * phi * (dJ/dx + 2*xbar*J) - (div_v / (3*b*alpha0)) * J
//   Then d_x(F_x) = -d_x(0.5*phi*dJ/dx + xbar*phi*J) - (div_v/(3*b*alpha0))*dJ/dx.
//   Matches Neufeld (1990) & Nebrin+2025! With Pe = A_face * dx_f / D_face, where A_face = xbar*phi_face + div_v/(3*b*alpha0):
//   Wait: check div_v > 0 (expansion -> redshift -> photons drift toward -x):
//   If A_face > 0, Pe > 0 -> B(-Pe) > B(Pe) -> flux F_x = -(D/dx)[B(-Pe)J_{k+1} - B(Pe)J_k] < 0 when J is flat -> drift toward -x! YES!
//   Check recoil: xbar > 0 -> A_face > 0 -> drift toward -x (red wing)! YES!
//   Check equilibrium for div_v=0: F_x = 0 => J_{k+1}/J_k = B(Pe)/B(-Pe) = exp(-Pe) = exp(-2*xbar*dx_f)! YES!

// 1D solver (mode="slab" or mode="sphere") using exact Thomas tridiagonal for x-lines + Red-Black r-sweeps
// or BiCGSTAB with exact line-in-x preconditioner!
struct Opts1D {
    std::string mode = "sphere"; // "slab" or "sphere"
    int Nr = 64;
    int Nx = 96;
    double R = 1.0e15;           // cm (half-thickness for slab, radius for sphere)
    double Rs_frac = 0.05;       // emission radius / R (0 = inner cell)
    double n_HI = 1.0e10;        // cm^-3
    double T = 1000.0;           // K
    double p_d = 0.0;            // override if >= 0
    double f_H2 = 0.0;
    double x_HII = 0.0;
    double z_red = 20.0;
    double v_edge = 0.0;         // Hubble expansion velocity at R [cm/s] (+ = expand)
    bool use_recoil = true;
    bool use_pd_micro = false;   // compute p_d from Nebrin+2025
    double sigma_inj = 0.3;      // injection line width in Doppler units
    double x_max = 0.0;          // auto if <= 0
    double tol = 1e-10;
    int max_iter = 20000;
    std::string dump_spec = "";
};

// Simple tridiagonal Thomas solver (in-place)
static void thomas(const std::vector<double>& a, const std::vector<double>& b,
                   const std::vector<double>& c, std::vector<double>& rhs, int n) {
    static thread_local std::vector<double> cp, dp;
    if ((int)cp.size() < n) { cp.resize(n); dp.resize(n); }
    double inv = 1.0 / b[0];
    cp[0] = c[0] * inv;
    dp[0] = rhs[0] * inv;
    for (int i = 1; i < n; ++i) {
        double m = 1.0 / (b[i] - a[i] * cp[i - 1]);
        cp[i] = (i < n - 1) ? c[i] * m : 0.0;
        dp[i] = (rhs[i] - a[i] * dp[i - 1]) * m;
    }
    rhs[n - 1] = dp[n - 1];
    for (int i = n - 2; i >= 0; --i) {
        rhs[i] = dp[i] - cp[i] * rhs[i + 1];
    }
}

// Helper: solve small upper-Hessenberg LS in GMRES(m)
static void gmres_solve(int m, std::vector<std::vector<double>>& H, std::vector<double>& g, std::vector<double>& y) {
    y.assign(m, 0.0);
    for (int i = m - 1; i >= 0; --i) {
        double s = g[i];
        for (int j = i + 1; j < m; ++j) s -= H[j][i] * y[j];
        y[i] = s / std::max(std::abs(H[i][i]), 1e-300) * (H[i][i] >= 0 ? 1.0 : -1.0);
    }
}

// Note: sigma(x) = sigma0 * H(a, x) = (sigma0 * sqrt(pi)) * phi(x).
// So alpha_eff = alpha0 * SQRT_PI, with phi(x) normalized to int phi(x) dx = 1!
// Check Neufeld/Nebrin+2025 Eqs. (5)-(6): alpha(x) = n_HI * sigma_0 * H(a, x).
// In the Fokker-Planck equation:
//   -div( 1/(3*alpha_eff*phi(x)) grad J ) + d_x( F_x ) + alpha_eff * p_d * phi(x) * J = j_s
// where F_x = -0.5 * phi(x) * (dJ/dx + 2*xbar*J) - (div_v / (3*b*alpha_eff)) * J.
// Check! Since sigma_0 = 5.88e-13 * T_100^-0.5 is the LINE-CENTER cross section, H(a,0)~1,
// so alpha(0) = n_HI * sigma_0 = alpha_eff * phi(0) = (alpha0*sqrt(pi))*(1/sqrt(pi)) = alpha0. EXACT!
// And in the wing, H(a,x) = a/(sqrt(pi)*x^2) => alpha(x) = alpha0 * a/(sqrt(pi)*x^2). EXACT!
// Check mean scattering cross-section in p_d term: p_d per scattering event => rate = alpha(x)*p_d = alpha_eff*p_d*phi(x). EXACT!

static void solve_1d(const Opts1D& opt) {
    auto t0 = std::chrono::steady_clock::now();
    const bool is_slab = (opt.mode == "slab");
    const double av = voigt_a(opt.T);
    const double sig0 = sigma0_HI(opt.T);
    const double bth = thermal_b(opt.T);
    const double xbar = opt.use_recoil ? recoil_xbar(opt.T) : 0.0;
    const double alpha0 = opt.n_HI * sig0;           // line-center opacity [cm^-1]
    const double alpha_eff = alpha0 * SQRT_PI;       // frequency-integrated opacity [cm^-1]
    const double tau_cl = alpha0 * opt.R;            // line-center optical depth
    const double p_d = opt.use_pd_micro ? nebrin_pd(opt.n_HI, opt.T, opt.f_H2, opt.x_HII, opt.z_red).p_d_total
                                        : std::max(opt.p_d, 0.0);
    const double div_v = (is_slab ? 1.0 : 3.0) * opt.v_edge / opt.R;

    const double x_star = std::max(5.0, std::pow(std::max(av * tau_cl, 1.0), 1.0 / 3.0));
    const double x_max = (opt.x_max > 0.0) ? opt.x_max : std::max(30.0, 14.0 * x_star);
    const double x_lin = std::min(6.0, 0.3 * x_max);

    std::vector<double> xc, dx, xf;
    build_x_grid(opt.Nx, x_max, x_lin, xc, dx, xf);
    const int Nx = opt.Nx, Nr = opt.Nr;

    // Spatial grid
    std::vector<double> rf(Nr + 1), rc(Nr), dr(Nr), vol(Nr), area(Nr + 1);
    for (int i = 0; i <= Nr; ++i) rf[i] = opt.R * i / Nr;
    for (int i = 0; i < Nr; ++i) {
        rc[i] = 0.5 * (rf[i] + rf[i + 1]);
        dr[i] = rf[i + 1] - rf[i];
        if (is_slab) {
            vol[i] = dr[i];
            area[i] = 1.0;
        } else {
            vol[i] = (4.0 * PI / 3.0) * (rf[i+1]*rf[i+1]*rf[i+1] - rf[i]*rf[i]*rf[i]);
            area[i] = 4.0 * PI * rf[i] * rf[i];
        }
    }
    area[Nr] = is_slab ? 1.0 : (4.0 * PI * rf[Nr] * rf[Nr]);

    std::vector<double> phi_c(Nx), phi_f(Nx + 1);
    for (int k = 0; k < Nx; ++k) phi_c[k] = voigt_phi(av, xc[k]);
    for (int k = 0; k <= Nx; ++k) phi_f[k] = voigt_phi(av, xf[k]);

    const double Rs = std::max(opt.Rs_frac * opt.R, rf[1]);
    std::vector<double> q(Nr * Nx, 0.0);
    double w_r_sum = 0.0;
    std::vector<double> wr(Nr, 0.0);
    for (int i = 0; i < Nr; ++i) {
        if (rf[i] < Rs) {
            if (is_slab) wr[i] = std::min(rf[i+1], Rs) - rf[i];
            else {
                double rhi = std::min(rf[i+1], Rs);
                wr[i] = (rhi*rhi*rhi - rf[i]*rf[i]*rf[i]);
            }
            w_r_sum += wr[i];
        }
    }
    double w_x_sum = 0.0;
    std::vector<double> wx(Nx, 0.0);
    for (int k = 0; k < Nx; ++k) {
        wx[k] = std::exp(-0.5 * (xc[k] / opt.sigma_inj) * (xc[k] / opt.sigma_inj)) * dx[k];
        w_x_sum += wx[k];
    }
    const double L_half = is_slab ? 0.5 : 1.0;
    for (int i = 0; i < Nr; ++i)
        for (int k = 0; k < Nx; ++k)
            q[i * Nx + k] = (L_half / (4.0 * PI)) * (wr[i] / w_r_sum) * (wx[k] / w_x_sum);

    // Spatial conductances using alpha(x) = alpha_eff * phi(x) = alpha0 * H(a, x)
    std::vector<double> Cr(Nr * Nx, 0.0);
    for (int i = 0; i < Nr; ++i) {
        for (int k = 0; k < Nx; ++k) {
            double ak = alpha_eff * phi_c[k];
            if (i < Nr - 1) {
                double d_mid = 0.5 * (dr[i] + dr[i + 1]);
                double D_r = 1.0 / (3.0 * ak);
                Cr[i * Nx + k] = area[i + 1] * D_r / d_mid * dx[k];
            } else {
                double R_diff = 0.5 * dr[i] * (3.0 * ak);
                double R_mar  = 2.0;
                Cr[i * Nx + k] = area[Nr] / (R_diff + R_mar) * dx[k];
            }
        }
    }

    // Frequency face coefficients (Chang-Cooper exponential fitting)
    std::vector<double> fp_p(Nx + 1, 0.0), fp_m(Nx + 1, 0.0);
    for (int kf = 1; kf < Nx; ++kf) {
        double dxf = xc[kf] - xc[kf - 1];
        double D_f = 0.5 * phi_f[kf];
        double A_f = xbar * phi_f[kf] + div_v / (3.0 * bth * alpha_eff);
        double Pe = A_f * dxf / std::max(D_f, 1e-300);
        double coef = D_f / dxf;
        fp_p[kf] = coef * bernoulli(-Pe);
        fp_m[kf] = coef * bernoulli(Pe);
    }

    const int N = Nr * Nx;
    std::vector<double> diagA(N, 0.0);
    for (int i = 0; i < Nr; ++i) {
        double avol = alpha_eff * vol[i];
        for (int k = 0; k < Nx; ++k) {
            double cL = (i > 0) ? Cr[(i - 1) * Nx + k] : 0.0;
            double cR = Cr[i * Nx + k];
            diagA[i * Nx + k] = cL + cR + avol * (fp_m[k + 1] + fp_p[k] + p_d * phi_c[k] * dx[k]);
        }
    }

    auto matvec = [&](const std::vector<double>& v, std::vector<double>& out) {
        for (int i = 0; i < Nr; ++i) {
            double avol = alpha_eff * vol[i];
            for (int k = 0; k < Nx; ++k) {
                int id = i * Nx + k;
                double cL = (i > 0) ? Cr[(i - 1) * Nx + k] : 0.0;
                double cR = Cr[i * Nx + k];
                double s = diagA[id] * v[id];
                if (i > 0) s -= cL * v[(i - 1) * Nx + k];
                if (i < Nr - 1) s -= cR * v[(i + 1) * Nx + k];
                if (k > 0) s -= avol * fp_m[k] * v[id - 1];
                if (k < Nx - 1) s -= avol * fp_p[k + 1] * v[id + 1];
                out[id] = s;
            }
        }
    };

    // Exact line-in-x Symmetric Gauss-Seidel preconditioner (left-preconditioned GMRES!)
    std::vector<double> aa(Nx), bb(Nx), cc(Nx), rhs(Nx);
    auto precond = [&](const std::vector<double>& in, std::vector<double>& z) {
        std::fill(z.begin(), z.end(), 0.0);
        for (int sw = 0; sw < 2; ++sw) {
            int i0 = (sw % 2 == 0) ? 0 : Nr - 1;
            int i1 = (sw % 2 == 0) ? Nr : -1;
            int step = (sw % 2 == 0) ? 1 : -1;
            for (int i = i0; i != i1; i += step) {
                double avol = alpha_eff * vol[i];
                for (int k = 0; k < Nx; ++k) {
                    int id = i * Nx + k;
                    double cL = (i > 0) ? Cr[(i - 1) * Nx + k] : 0.0;
                    double cR = Cr[i * Nx + k];
                    aa[k] = (k > 0) ? -avol * fp_m[k] : 0.0;
                    cc[k] = (k < Nx - 1) ? -avol * fp_p[k + 1] : 0.0;
                    bb[k] = diagA[id];
                    double r = in[id];
                    if (i > 0) r += cL * z[(i - 1) * Nx + k];
                    if (i < Nr - 1) r += cR * z[(i + 1) * Nx + k];
                    rhs[k] = r;
                }
                thomas(aa, bb, cc, rhs, Nx);
                for (int k = 0; k < Nx; ++k) z[i * Nx + k] = rhs[k];
            }
        }
    };

    auto dot = [&](const std::vector<double>& u, const std::vector<double>& v) {
        double s = 0.0;
        for (int i = 0; i < N; ++i) s += u[i] * v[i];
        return s;
    };

    // Left-preconditioned restarted GMRES(30) — rock-solid monotonic convergence!
    std::vector<double> J(N, 0.0);
    std::vector<double> b_pre(N), res_v(N), w(N), tmp(N);
    precond(q, b_pre);
    double bnorm = std::max(std::sqrt(dot(b_pre, b_pre)), 1e-300);
    const int m_gm = 30;
    std::vector<std::vector<double>> V(m_gm + 1, std::vector<double>(N));
    std::vector<std::vector<double>> H(m_gm, std::vector<double>(m_gm + 1, 0.0));
    std::vector<double> cs(m_gm), sn(m_gm), g(m_gm + 1), y;
    double relres = 1.0;
    int total_it = 0;
    while (total_it < opt.max_iter && relres > opt.tol) {
        matvec(J, tmp);
        for (int i = 0; i < N; ++i) tmp[i] = q[i] - tmp[i];
        precond(tmp, res_v);
        double beta = std::sqrt(dot(res_v, res_v));
        relres = beta / bnorm;
        if (relres <= opt.tol || beta < 1e-300) break;
        for (int i = 0; i < N; ++i) V[0][i] = res_v[i] / beta;
        std::fill(g.begin(), g.end(), 0.0);
        g[0] = beta;
        int j = 0;
        for (j = 0; j < m_gm && total_it < opt.max_iter; ++j) {
            ++total_it;
            matvec(V[j], tmp);
            precond(tmp, w);
            for (int i = 0; i <= j; ++i) {
                H[j][i] = dot(w, V[i]);
                for (int n = 0; n < N; ++n) w[n] -= H[j][i] * V[i][n];
            }
            // Reorthogonalize once (DGKS stability!)
            for (int i = 0; i <= j; ++i) {
                double dh = dot(w, V[i]);
                H[j][i] += dh;
                for (int n = 0; n < N; ++n) w[n] -= dh * V[i][n];
            }
            H[j][j + 1] = std::sqrt(dot(w, w));
            if (H[j][j + 1] > 1e-300) {
                double inv = 1.0 / H[j][j + 1];
                for (int n = 0; n < N; ++n) V[j + 1][n] = w[n] * inv;
            }
            for (int i = 0; i < j; ++i) {
                double t = cs[i] * H[j][i] + sn[i] * H[j][i + 1];
                H[j][i + 1] = -sn[i] * H[j][i] + cs[i] * H[j][i + 1];
                H[j][i] = t;
            }
            double r_h = std::hypot(H[j][j], H[j][j + 1]);
            if (r_h < 1e-300) { cs[j] = 1.0; sn[j] = 0.0; }
            else { cs[j] = H[j][j] / r_h; sn[j] = H[j][j + 1] / r_h; }
            H[j][j] = cs[j] * H[j][j] + sn[j] * H[j][j + 1];
            H[j][j + 1] = 0.0;
            g[j + 1] = -sn[j] * g[j];
            g[j] = cs[j] * g[j];
            relres = std::abs(g[j + 1]) / bnorm;
            if (relres <= opt.tol || r_h < 1e-300) { ++j; break; }
        }
        gmres_solve(j, H, g, y);
        for (int i = 0; i < j; ++i)
            for (int n = 0; n < N; ++n) J[n] += y[i] * V[i][n];
    }

    // Clamp tiny numerical negatives if any
    for (int i = 0; i < N; ++i) if (J[i] < 0.0 && J[i] > -1e-12) J[i] = 0.0;

    // Post-process observables (using alpha_eff = alpha0*sqrt(pi))
    double L_esc = 0.0, L_dest = 0.0;
    double P_center = 0.0, P_edge = 0.0;
    std::vector<double> F_esc_x(Nx, 0.0);
    for (int k = 0; k < Nx; ++k) {
        double flux_face = Cr[(Nr - 1) * Nx + k] * J[(Nr - 1) * Nx + k];
        F_esc_x[k] = 4.0 * PI * flux_face / dx[k];
        L_esc += 4.0 * PI * flux_face;
        double J_surf = J[(Nr - 1) * Nx + k] / (1.0 + 0.25 * dr[Nr - 1] * 3.0 * alpha_eff * phi_c[k]);
        P_edge += (4.0 * PI / (3.0 * C_LIGHT)) * J_surf * dx[k];
        P_center += (4.0 * PI / (3.0 * C_LIGHT)) * J[k] * dx[k];
    }
    for (int i = 0; i < Nr; ++i)
        for (int k = 0; k < Nx; ++k)
            L_dest += 4.0 * PI * alpha_eff * vol[i] * p_d * phi_c[k] * dx[k] * J[i * Nx + k];

    std::vector<double> P_r(Nr, 0.0);
    for (int i = 0; i < Nr; ++i)
        for (int k = 0; k < Nx; ++k)
            P_r[i] += (4.0 * PI / (3.0 * C_LIGHT)) * J[i * Nx + k] * dx[k];

    double p_dot_rad = 0.0;
    for (int i = 0; i < Nr - 1; ++i) p_dot_rad += area[i + 1] * (P_r[i] - P_r[i + 1]);
    p_dot_rad += area[Nr] * (P_r[Nr - 1] - P_edge);

    // True unpreconditioned residual
    matvec(J, tmp);
    double r2 = 0.0, q2 = 0.0;
    for (int i = 0; i < N; ++i) { double e = q[i] - tmp[i]; r2 += e * e; q2 += q[i] * q[i]; }
    double true_res = std::sqrt(r2 / std::max(q2, 1e-300));

    double M_F = p_dot_rad / (L_half / C_LIGHT);
    double f_esc = L_esc / L_half;
    double f_dest = L_dest / L_half;
    double dt_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    double MF_fit = is_slab ? 0.0 : nebrin_MF_fit(tau_cl, opt.T, p_d, opt.Rs_frac, opt.use_recoil);

    std::cout << std::setprecision(6)
              << "mode=" << opt.mode
              << " Nr=" << Nr << " Nx=" << Nx
              << " tau_cl=" << tau_cl << " av=" << av << " av_tau=" << av * tau_cl
              << " p_d=" << p_d << " xbar=" << xbar << " v_edge=" << opt.v_edge
              << " M_F=" << M_F << " M_F_nebrin=" << MF_fit
              << " f_esc=" << f_esc << " f_dest=" << f_dest
              << " f_sum=" << (f_esc + f_dest)
              << " iter=" << total_it << " res=" << true_res
              << " P_center_dimless=" << (P_center / (L_half / (area[Nr] * C_LIGHT)))
              << " dt_s=" << dt_s << "\n";

    if (!opt.dump_spec.empty()) {
        std::ofstream ofs(opt.dump_spec);
        ofs << "x,dx,F_esc_x,J_center\n";
        for (int k = 0; k < Nx; ++k) {
            ofs << std::setprecision(10) << xc[k] << "," << dx[k] << ","
                << (F_esc_x[k] / L_half) << "," << J[k] << "\n";
        }
    }
}

// =====================================================================
// Mode 2: 2D Axisymmetric (r, theta, x) Pop III Disk + Bipolar Cavity
// =====================================================================
struct Opts2D {
    int Nr = 48;
    int Nt = 32;
    int Nx = 80;
    double r_in_au = 0.2;
    double r_out_au = 2000.0;
    double r_src_au = 0.8;      // trapped H II injection radius (< H_disk)
    double M_star = 60.0;       // Msun
    double T_disk = 1000.0;     // K
    double T_pole = 1000.0;     // K
    double H_over_R = 0.20;     // disk aspect ratio at r_in..r_out
    double n_mid_1au = 1e12;    // cm^-3 at 1 au (n_mid ~ r^-p)
    double p_rho = 1.5;         // radial slope of midplane density
    double theta_c_deg = 20.0;  // cavity half-opening angle [deg]
    double N_HI_pole = 1e24;    // target total H I column along theta=0 [cm^-2]
    double f_H2_disk = 1e-3;
    double f_H2_pole = 1e-5;
    double x_HII_pole = 1e-4;
    double v_out_kms = 0.0;     // bipolar outflow speed inside cavity [km/s]
    double v_infall_scale = 0.0;// fraction of free-fall infall outside cavity
    double z_red = 20.0;
    double xi_thin = 2.0;       // optically thin flux limiter factor (2.0 gives exact J~r^-2 with scale_xi=1)
    bool include_2p2s = true;
    bool include_H2_line = true;
    bool include_HI_coll = true;
    bool use_recoil = true;
    double x_max = 0.0;
    double tol = 1e-9;
    int max_iter = 6000;
    std::string dump_map = "";
    std::string dump_prof = "";
    std::string cavity_mode = "cone"; // "cone" (sharp cavity), "smooth" (tanh wall)
    bool exact_rsrc = true;     // align faces at r_src & theta_c and normalize N_HI_pole over r >= r_src
    bool scale_xi = true;       // grid-invariant optically thin cap: xi_thin * dr/r and xi_thin * dtheta
    int bl_n = 24;              // geometrically graded radial skin-depth cells outside r_src
    double bl_dr0_au = 1e-7;    // innermost radial skin-depth cell width [au]
    int th_bl_n = 12;           // geometrically graded angular skin-depth cells outside theta_c
    double th_bl_d0_deg = 1e-5; // innermost angular skin-depth cell width [deg]
};

static void solve_2d_disk(const Opts2D& opt) {
    auto t0 = std::chrono::steady_clock::now();
    int Nr = opt.Nr, Nt = opt.Nt;
    const int Nx = opt.Nx;
    const double r_in  = opt.r_in_au * AU_CM;
    const double r_out = opt.r_out_au * AU_CM;
    const double r_src = std::max(opt.r_src_au * AU_CM, r_in * 1.5);
    const double theta_c = opt.theta_c_deg * PI / 180.0;
    const double L_lya = pop3_L_Lya(opt.M_star, 2.0 / 3.0);

    // Radial grid: r_src-aligned + geometrically graded boundary layer (default) or legacy uniform log-r
    std::vector<double> rf;
    if (!opt.exact_rsrc && opt.bl_n == 0) {
        rf.resize(Nr + 1);
        double lr = std::log(r_out / r_in);
        for (int i = 0; i <= Nr; ++i) rf[i] = r_in * std::exp(lr * i / Nr);
    } else {
        int Nr_in = std::max(4, (int)std::round(Nr * std::log(r_src / r_in) / std::log(r_out / r_in)));
        int Nr_out = std::max(8, Nr - Nr_in);
        for (int i = 0; i <= Nr_in; ++i)
            rf.push_back(r_in * std::exp(std::log(r_src / r_in) * i / Nr_in));
        std::vector<double> rf_out(Nr_out + 1);
        for (int i = 0; i <= Nr_out; ++i)
            rf_out[i] = r_src * std::exp(std::log(r_out / r_src) * i / Nr_out);
        if (opt.bl_n > 0) {
            double L = rf_out[1] - r_src;
            double d0 = std::min(opt.bl_dr0_au * AU_CM, 0.25 * L);
            double qlo = 1.0001, qhi = 1e4;
            int M = opt.bl_n + 1;
            for (int itq = 0; itq < 100; ++itq) {
                double qm = 0.5 * (qlo + qhi);
                double val = d0 * (std::pow(qm, M) - 1.0) / (qm - 1.0);
                if (val < L) qlo = qm; else qhi = qm;
            }
            double q = 0.5 * (qlo + qhi);
            double acc = 0.0, d = d0;
            for (int b = 0; b < opt.bl_n; ++b) {
                acc += d;
                rf.push_back(r_src + acc);
                d *= q;
            }
        }
        for (int i = 1; i <= Nr_out; ++i) rf.push_back(rf_out[i]);
    }
    Nr = (int)rf.size() - 1;
    std::vector<double> rc(Nr), dr(Nr);
    for (int i = 0; i < Nr; ++i) {
        rc[i] = std::sqrt(rf[i] * rf[i + 1]);
        dr[i] = rf[i + 1] - rf[i];
    }

    // Polar angle grid: theta_c-aligned + optional wall boundary layer (for sharp cone)
    std::vector<double> tf;
    bool use_th_align = (opt.exact_rsrc || opt.th_bl_n > 0) &&
                        (opt.theta_c_deg > 0.0 && opt.theta_c_deg < 89.0 && opt.cavity_mode != "smooth");
    if (!use_th_align) {
        tf.resize(Nt + 1);
        for (int j = 0; j <= Nt; ++j) tf[j] = (0.5 * PI) * j / Nt;
    } else {
        int Nt_in = std::max(4, (int)std::round(Nt * theta_c / (0.5 * PI)));
        int Nt_out = std::max(8, Nt - Nt_in);
        for (int j = 0; j <= Nt_in; ++j) tf.push_back(theta_c * j / Nt_in);
        double dth_out = (0.5 * PI - theta_c) / Nt_out;
        if (opt.th_bl_n > 0) {
            double d0 = std::min(opt.th_bl_d0_deg * PI / 180.0, 0.25 * dth_out);
            double qlo = 1.0001, qhi = 1e4;
            int M = opt.th_bl_n + 1;
            for (int itq = 0; itq < 100; ++itq) {
                double qm = 0.5 * (qlo + qhi);
                double val = d0 * (std::pow(qm, M) - 1.0) / (qm - 1.0);
                if (val < dth_out) qlo = qm; else qhi = qm;
            }
            double q = 0.5 * (qlo + qhi);
            double acc = 0.0, d = d0;
            for (int b = 0; b < opt.th_bl_n; ++b) {
                acc += d;
                tf.push_back(theta_c + acc);
                d *= q;
            }
        }
        for (int j = 1; j <= Nt_out; ++j) tf.push_back(theta_c + dth_out * j);
    }
    Nt = (int)tf.size() - 1;
    std::vector<double> tc(Nt), dt(Nt), mu_f(Nt + 1);
    for (int j = 0; j <= Nt; ++j) mu_f[j] = std::cos(tf[j]);
    for (int j = 0; j < Nt; ++j) {
        tc[j] = 0.5 * (tf[j] + tf[j + 1]);
        dt[j] = tf[j + 1] - tf[j];
    }

    // Full-sphere-equivalent volume for hemisphere [0, pi/2] * 2 (bipolar symmetry!)
    // Use factor 4*pi so total volume of spherical shell matches 4*pi/3*(r1^3 - r0^3).
    auto idx = [&](int i, int j, int k) { return (i * Nt + j) * Nx + k; };
    auto ij  = [&](int i, int j) { return i * Nt + j; };
    std::vector<double> vol(Nr * Nt), Ar( (Nr + 1) * Nt ), At(Nr * (Nt + 1));
    for (int i = 0; i < Nr; ++i) {
        double dV_r = (rf[i+1]*rf[i+1]*rf[i+1] - rf[i]*rf[i]*rf[i]) / 3.0;
        for (int j = 0; j < Nt; ++j) {
            double dmu = mu_f[j] - mu_f[j + 1]; // cos(t_j) - cos(t_{j+1}) > 0
            vol[ij(i, j)] = 4.0 * PI * dV_r * dmu;
            Ar[ij(i, j)] = 4.0 * PI * rf[i] * rf[i] * dmu;
            if (i == Nr - 1) Ar[ij(Nr, j)] = 4.0 * PI * rf[Nr] * rf[Nr] * dmu;
            At[i * (Nt + 1) + j] = 2.0 * PI * (rf[i+1]*rf[i+1] - rf[i]*rf[i]) * std::sin(tf[j]);
            if (j == Nt - 1) At[i * (Nt + 1) + Nt] = 0.0; // equator symmetry
        }
    }

    // Compute polar density normalization so int_{r_in}^{r_out} n_HI(r,0) dr = N_HI_pole
    // Shape: n_pole(r) = n0_p * (r / 1au)^(-p_pole) with p_pole = 1.5 (free-fall-like envelope)
    const double p_pole = 1.5;
    double col_unit = 0.0;
    for (int i = 0; i < Nr; ++i) {
        if (!opt.exact_rsrc || rc[i] >= r_src)
            col_unit += std::pow(rc[i] / AU_CM, -p_pole) * dr[i];
    }
    const double n0_pole = opt.N_HI_pole / std::max(col_unit, 1e-30);

    // Populate gas fields: flared isothermal-like disk + bipolar cavity
    std::vector<double> nH(Nr * Nt), nHI(Nr * Nt), Tgas(Nr * Nt), fH2(Nr * Nt), xion(Nr * Nt);
    std::vector<double> alpha0(Nr * Nt), av(Nr * Nt), bth(Nr * Nt), xbar(Nr * Nt), pd(Nr * Nt), divv(Nr * Nt);
    double max_av_tau = 1.0;

    for (int i = 0; i < Nr; ++i) {
        double r_au = rc[i] / AU_CM;
        double h_r = opt.H_over_R * std::pow(r_au, 0.25); // gentle flaring, capped at 0.35
        h_r = std::min(h_r, 0.35);
        double n_mid = opt.n_mid_1au * std::pow(r_au, -opt.p_rho);
        double n_p   = n0_pole * std::pow(r_au, -p_pole);
        // Free-fall speed [cm/s]
        double v_ff = std::sqrt(2.0 * G_GRAV * (opt.M_star * M_SUN) / rc[i]);
        for (int j = 0; j < Nt; ++j) {
            double cos_t = std::cos(tc[j]); // z / r
            double z_over_H = cos_t / h_r;
            double n_disk = n_mid * std::exp(-0.5 * z_over_H * z_over_H);
            // Smooth cavity transition around theta_c (width 3 deg if smooth, else sharp cone)
            double w_cav = 0.0;
            if (opt.theta_c_deg > 0.0) {
                if (opt.cavity_mode == "smooth") {
                    double width = 3.0 * PI / 180.0;
                    w_cav = 0.5 * (1.0 - std::tanh((tc[j] - theta_c) / width));
                } else {
                    w_cav = (tc[j] < theta_c) ? 1.0 : 0.0;
                }
            }
            // Total density = disk + polar envelope, capped down to polar envelope inside cavity
            double n_env = std::max(n_p, 1.0e2); // floor
            double nh_ij = (1.0 - w_cav) * (n_disk + n_p) + w_cav * n_env;
            // Inside trapped core r < r_src, keep dense shell? Source resides inside r < r_src;
            // leave n_HI very low inside the ionized core (r < r_src) so photons emerge from r = r_src.
            double x_i = w_cav * opt.x_HII_pole + (1.0 - w_cav) * 1.0e-7;
            double fh  = w_cav * opt.f_H2_pole + (1.0 - w_cav) * opt.f_H2_disk;
            double T_ij = w_cav * opt.T_pole + (1.0 - w_cav) * opt.T_disk;
            if (rc[i] < r_src) {
                x_i = 0.9999; // ionized cavity inside H II region
                fh = 0.0;
                T_ij = 1.0e4;
            }
            int m = ij(i, j);
            nH[m] = nh_ij;
            fH2[m] = fh;
            xion[m] = x_i;
            nHI[m] = std::max(1.0 - fh - x_i, 1e-12) * nh_ij;
            Tgas[m] = T_ij;
            alpha0[m] = nHI[m] * sigma0_HI(T_ij) * SQRT_PI; // alpha_eff so alpha(x) = alpha_eff * phi(x) = nHI*sigma0*H(a,x)
            av[m] = voigt_a(T_ij);
            bth[m] = thermal_b(T_ij);
            xbar[m] = opt.use_recoil ? recoil_xbar(T_ij) : 0.0;
            pd[m] = (rc[i] < r_src) ? 0.0 :
                nebrin_pd(nh_ij, T_ij, fh, x_i, opt.z_red,
                          opt.include_2p2s, opt.include_H2_line, opt.include_HI_coll).p_d_total;
            // Velocity divergence div(v) = (1/r^2) d(r^2 v_r)/dr
            // Outflow in cavity: const v_out -> div(v) = 2 v_out / r
            // Free-fall outside: v_r = -eps * v_ff ~ r^-0.5 -> div(v) = -1.5 * eps * v_ff / r
            double v_out = opt.v_out_kms * 1.0e5;
            double dv_out = 2.0 * v_out / rc[i];
            double dv_in  = -1.5 * opt.v_infall_scale * v_ff / rc[i];
            divv[m] = (rc[i] < r_src) ? 0.0 : (w_cav * dv_out + (1.0 - w_cav) * dv_in);
        }
    }

    // Measure actual polar and equatorial H I column densities (from r_src to r_out)
    double N_pole_act = 0.0, N_eq_act = 0.0, N_45_act = 0.0;
    int j_45 = Nt / 2;
    for (int i = 0; i < Nr; ++i) {
        if (rc[i] >= r_src) {
            N_pole_act += nHI[ij(i, 0)] * dr[i];
            N_eq_act   += nHI[ij(i, Nt - 1)] * dr[i];
            N_45_act   += nHI[ij(i, j_45)] * dr[i];
        }
    }
    max_av_tau = std::max(N_eq_act * sigma0_HI(opt.T_disk) * voigt_a(opt.T_disk),
                          N_pole_act * sigma0_HI(opt.T_pole) * voigt_a(opt.T_pole));
    double x_star_max = std::max(8.0, std::pow(std::max(max_av_tau, 1.0), 1.0 / 3.0));
    double x_max = (opt.x_max > 0.0) ? opt.x_max : std::min(std::max(40.0, 10.0 * x_star_max), 6.0e4);
    double x_lin = std::min(6.0, 0.25 * x_max);

    std::vector<double> xc, dx, xf;
    build_x_grid(Nx, x_max, x_lin, xc, dx, xf);

    // Precompute phi_c(m, k) and phi_f(m, k) — only 2 temperatures usually, fast anyway
    std::vector<double> phi_c(Nr * Nt * Nx), phi_f(Nr * Nt * (Nx + 1));
    for (int m = 0; m < Nr * Nt; ++m) {
        for (int k = 0; k < Nx; ++k) phi_c[m * Nx + k] = voigt_phi(av[m], xc[k]);
        for (int k = 0; k <= Nx; ++k) phi_f[m * (Nx + 1) + k] = voigt_phi(av[m], xf[k]);
    }

    // Normalized source inside r < r_src (total L = 1.0 erg/s -> scale force by actual L_lya!)
    std::vector<double> q(Nr * Nt * Nx, 0.0);
    double w_vol = 0.0, w_x = 0.0;
    for (int i = 0; i < Nr; ++i)
        if (rc[i] < r_src)
            for (int j = 0; j < Nt; ++j) w_vol += vol[ij(i, j)];
    if (w_vol <= 0.0) { // fallback: innermost radial shell
        for (int j = 0; j < Nt; ++j) w_vol += vol[ij(0, j)];
    }
    std::vector<double> wx(Nx, 0.0);
    for (int k = 0; k < Nx; ++k) {
        wx[k] = std::exp(-0.5 * (xc[k] / 1.0) * (xc[k] / 1.0)) * dx[k];
        w_x += wx[k];
    }
    bool placed = false;
    for (int i = 0; i < Nr; ++i) {
        if (rc[i] < r_src || (!placed && i == 0)) {
            placed = true;
            for (int j = 0; j < Nt; ++j)
                for (int k = 0; k < Nx; ++k)
                    q[idx(i, j, k)] = (1.0 / (4.0 * PI)) * (vol[ij(i, j)] / w_vol) * (wx[k] / w_x);
        }
    }

    // Precompute spatial conductances with flux-limiter cap xi_thin/dr for optically thin cavity
    // Cr_face[ij(i,j)*Nx + k] connects cell i to i+1 (for i=Nr-1, outer Marshak BC)
    // Ct_face[(i*(Nt+1)+j)*Nx + k] connects cell j-1 to j (j=1..Nt-1)
    std::vector<double> Cr(Nr * Nt * Nx, 0.0);
    std::vector<double> Ct(Nr * (Nt + 1) * Nx, 0.0);
    for (int i = 0; i < Nr; ++i) {
        for (int j = 0; j < Nt; ++j) {
            int m1 = ij(i, j);
            for (int k = 0; k < Nx; ++k) {
                if (i < Nr - 1) {
                    int m2 = ij(i + 1, j);
                    double a1 = alpha0[m1] * phi_c[m1 * Nx + k];
                    double a2 = alpha0[m2] * phi_c[m2 * Nx + k];
                    // Harmonic resistance in series with optically-thin two-stream cap
                    double R1 = 0.5 * dr[i] * (3.0 * a1) + opt.xi_thin * 0.5;
                    double R2 = 0.5 * dr[i + 1] * (3.0 * a2) + opt.xi_thin * 0.5;
                    // Subtract double-counted cap? Wait: when a1=a2=0, we want flux <= 2*pi*dJ -> R_tot = 2.0 (if F = 4*pi*dJ/R_tot)!
                    // Wait: across an opaque cell, R1+R2 = 3*a*dr. Across a transparent face, R_tot -> xi_thin (1..2).
                    // Check: R = 1.5*a1*dr1 + 1.5*a2*dr2 + xi_thin gives smooth exact transition!
                    double R_tot = 1.5 * a1 * dr[i] + 1.5 * a2 * dr[i + 1];
                    double xi_r = opt.scale_xi ? (opt.xi_thin * (rc[i + 1] - rc[i]) / rf[i + 1]) : opt.xi_thin;
                    R_tot = std::hypot(R_tot, xi_r);
                    Cr[idx(i, j, k)] = Ar[ij(i + 1, j)] * dx[k] / R_tot;
                } else {
                    double a1 = alpha0[m1] * phi_c[m1 * Nx + k];
                    double R_tot = 1.5 * a1 * dr[i] + 2.0; // Marshak BC: 1/0.5 = 2.0
                    Cr[idx(i, j, k)] = Ar[ij(Nr, j)] * dx[k] / R_tot;
                }
                if (j < Nt - 1) {
                    int m2 = ij(i, j + 1);
                    double a1 = alpha0[m1] * phi_c[m1 * Nx + k];
                    double a2 = alpha0[m2] * phi_c[m2 * Nx + k];
                    double ds1 = rc[i] * (tf[j + 1] - tc[j]);
                    double ds2 = rc[i] * (tc[j + 1] - tf[j + 1]);
                    double R_tot = 3.0 * a1 * ds1 + 3.0 * a2 * ds2;
                    double xi_t = opt.scale_xi ? (opt.xi_thin * (tc[j + 1] - tc[j])) : opt.xi_thin;
                    R_tot = std::hypot(R_tot, xi_t);
                    Ct[(i * (Nt + 1) + (j + 1)) * Nx + k] = At[i * (Nt + 1) + (j + 1)] * dx[k] / R_tot;
                }
            }
        }
    }

    // Frequency face coefficients (per cell m, face kf = 1..Nx-1)
    std::vector<double> fpp(Nr * Nt * (Nx + 1), 0.0), fpm(Nr * Nt * (Nx + 1), 0.0);
    for (int m = 0; m < Nr * Nt; ++m) {
        double a0 = alpha0[m];
        for (int kf = 1; kf < Nx; ++kf) {
            double dxf = xc[kf] - xc[kf - 1];
            double pf = phi_f[m * (Nx + 1) + kf];
            double D_f = 0.5 * pf;
            double A_f = xbar[m] * pf + divv[m] / (3.0 * bth[m] * std::max(a0, 1e-30));
            double Pe = A_f * dxf / std::max(D_f, 1e-300);
            double coef = D_f / dxf;
            fpp[m * (Nx + 1) + kf] = coef * bernoulli(-Pe);
            fpm[m * (Nx + 1) + kf] = coef * bernoulli(Pe);
        }
    }

    // Matrix-vector product & line-in-x SGS preconditioner (OpenMP parallel across (i,j) in matvec!)
    const int N = Nr * Nt * Nx;
    std::vector<double> J(N, 0.0);

    auto matvec = [&](const std::vector<double>& v, std::vector<double>& out) {
        #pragma omp parallel for collapse(2) schedule(static)
        for (int i = 0; i < Nr; ++i) {
            for (int j = 0; j < Nt; ++j) {
                int m = ij(i, j);
                double avol = alpha0[m] * vol[m];
                int foff = m * (Nx + 1);
                int poff = m * Nx;
                for (int k = 0; k < Nx; ++k) {
                    int id = poff + k;
                    double cRm = (i > 0)      ? Cr[idx(i - 1, j, k)] : 0.0;
                    double cRp = Cr[idx(i, j, k)];
                    double cTm = (j > 0)      ? Ct[(i * (Nt + 1) + j) * Nx + k] : 0.0;
                    double cTp = (j < Nt - 1) ? Ct[(i * (Nt + 1) + j + 1) * Nx + k] : 0.0;
                    double diag = cRm + cRp + cTm + cTp
                                + avol * (fpm[foff + k + 1] + fpp[foff + k] + pd[m] * phi_c[poff + k] * dx[k]);
                    double s = diag * v[id];
                    if (i > 0)      s -= cRm * v[idx(i - 1, j, k)];
                    if (i < Nr - 1) s -= cRp * v[idx(i + 1, j, k)];
                    if (j > 0)      s -= cTm * v[idx(i, j - 1, k)];
                    if (j < Nt - 1) s -= cTp * v[idx(i, j + 1, k)];
                    if (k > 0)      s -= avol * fpm[foff + k] * v[id - 1];
                    if (k < Nx - 1) s -= avol * fpp[foff + k + 1] * v[id + 1];
                    out[id] = s;
                }
            }
        }
    };

    // 3-way ADI Red-Black line Gauss-Seidel preconditioner (line-in-x + line-in-r + line-in-theta)
    // Handles steep radial/angular boundary-layer grading (dr0 ~ 1e-9 au) and stiff high-tau regimes.
    auto precond = [&](const std::vector<double>& in, std::vector<double>& z) {
        std::fill(z.begin(), z.end(), 0.0);
        for (int sw = 0; sw < 2; ++sw) {
            // 1. Line-in-x RB sweep
            for (int color = 0; color < 2; ++color) {
                #pragma omp parallel for schedule(static)
                for (int i = 0; i < Nr; ++i) {
                    std::vector<double> aa(Nx), bb(Nx), cc(Nx), rhs(Nx);
                    for (int j = (i + color) % 2; j < Nt; j += 2) {
                        int m = ij(i, j);
                        double avol = alpha0[m] * vol[m];
                        int foff = m * (Nx + 1);
                        int poff = m * Nx;
                        for (int k = 0; k < Nx; ++k) {
                            int id = poff + k;
                            double cRm = (i > 0)      ? Cr[idx(i - 1, j, k)] : 0.0;
                            double cRp = Cr[idx(i, j, k)];
                            double cTm = (j > 0)      ? Ct[(i * (Nt + 1) + j) * Nx + k] : 0.0;
                            double cTp = (j < Nt - 1) ? Ct[(i * (Nt + 1) + j + 1) * Nx + k] : 0.0;
                            aa[k] = (k > 0)      ? -avol * fpm[foff + k] : 0.0;
                            cc[k] = (k < Nx - 1) ? -avol * fpp[foff + k + 1] : 0.0;
                            bb[k] = cRm + cRp + cTm + cTp
                                  + avol * (fpm[foff + k + 1] + fpp[foff + k] + pd[m] * phi_c[poff + k] * dx[k]);
                            double r = in[id];
                            if (i > 0)      r += cRm * z[idx(i - 1, j, k)];
                            if (i < Nr - 1) r += cRp * z[idx(i + 1, j, k)];
                            if (j > 0)      r += cTm * z[idx(i, j - 1, k)];
                            if (j < Nt - 1) r += cTp * z[idx(i, j + 1, k)];
                            rhs[k] = r;
                        }
                        thomas(aa, bb, cc, rhs, Nx);
                        for (int k = 0; k < Nx; ++k) z[poff + k] = rhs[k];
                    }
                }
            }
            // 2. Line-in-r RB sweep
            for (int color = 0; color < 2; ++color) {
                #pragma omp parallel for schedule(static)
                for (int j = 0; j < Nt; ++j) {
                    std::vector<double> aa(Nr), bb(Nr), cc(Nr), rhs(Nr);
                    for (int k = (j + color) % 2; k < Nx; k += 2) {
                        for (int i = 0; i < Nr; ++i) {
                            int m = ij(i, j);
                            double avol = alpha0[m] * vol[m];
                            int foff = m * (Nx + 1);
                            int poff = m * Nx;
                            int id = poff + k;
                            double cRm = (i > 0)      ? Cr[idx(i - 1, j, k)] : 0.0;
                            double cRp = Cr[idx(i, j, k)];
                            double cTm = (j > 0)      ? Ct[(i * (Nt + 1) + j) * Nx + k] : 0.0;
                            double cTp = (j < Nt - 1) ? Ct[(i * (Nt + 1) + j + 1) * Nx + k] : 0.0;
                            aa[i] = (i > 0)      ? -cRm : 0.0;
                            cc[i] = (i < Nr - 1) ? -cRp : 0.0;
                            bb[i] = cRm + cRp + cTm + cTp
                                  + avol * (fpm[foff + k + 1] + fpp[foff + k] + pd[m] * phi_c[poff + k] * dx[k]);
                            double r = in[id];
                            if (j > 0)      r += cTm * z[idx(i, j - 1, k)];
                            if (j < Nt - 1) r += cTp * z[idx(i, j + 1, k)];
                            if (k > 0)      r += avol * fpm[foff + k] * z[id - 1];
                            if (k < Nx - 1) r += avol * fpp[foff + k + 1] * z[id + 1];
                            rhs[i] = r;
                        }
                        thomas(aa, bb, cc, rhs, Nr);
                        for (int i = 0; i < Nr; ++i) z[idx(i, j, k)] = rhs[i];
                    }
                }
            }
            // 3. Line-in-theta RB sweep
            if (Nt > 2) {
                for (int color = 0; color < 2; ++color) {
                    #pragma omp parallel for schedule(static)
                    for (int i = 0; i < Nr; ++i) {
                        std::vector<double> aa(Nt), bb(Nt), cc(Nt), rhs(Nt);
                        for (int k = (i + color) % 2; k < Nx; k += 2) {
                            for (int j = 0; j < Nt; ++j) {
                                int m = ij(i, j);
                                double avol = alpha0[m] * vol[m];
                                int foff = m * (Nx + 1);
                                int poff = m * Nx;
                                int id = poff + k;
                                double cRm = (i > 0)      ? Cr[idx(i - 1, j, k)] : 0.0;
                                double cRp = Cr[idx(i, j, k)];
                                double cTm = (j > 0)      ? Ct[(i * (Nt + 1) + j) * Nx + k] : 0.0;
                                double cTp = (j < Nt - 1) ? Ct[(i * (Nt + 1) + j + 1) * Nx + k] : 0.0;
                                aa[j] = (j > 0)      ? -cTm : 0.0;
                                cc[j] = (j < Nt - 1) ? -cTp : 0.0;
                                bb[j] = cRm + cRp + cTm + cTp
                                      + avol * (fpm[foff + k + 1] + fpp[foff + k] + pd[m] * phi_c[poff + k] * dx[k]);
                                double r = in[id];
                                if (i > 0)      r += cRm * z[idx(i - 1, j, k)];
                                if (i < Nr - 1) r += cRp * z[idx(i + 1, j, k)];
                                if (k > 0)      r += avol * fpm[foff + k] * z[id - 1];
                                if (k < Nx - 1) r += avol * fpp[foff + k + 1] * z[id + 1];
                                rhs[j] = r;
                            }
                            thomas(aa, bb, cc, rhs, Nt);
                            for (int j = 0; j < Nt; ++j) z[idx(i, j, k)] = rhs[j];
                        }
                    }
                }
            }
        }
    };

    auto dot = [&](const std::vector<double>& u, const std::vector<double>& v) {
        double s = 0.0;
        #pragma omp parallel for reduction(+:s) schedule(static)
        for (int i = 0; i < N; ++i) s += u[i] * v[i];
        return s;
    };

    // Left-preconditioned restarted GMRES(25) for rock-solid convergence in 2D disk+cavity!
    std::vector<double> b_pre(N), res_v(N), w(N), tmp(N);
    precond(q, b_pre);
    double bnorm = std::max(std::sqrt(dot(b_pre, b_pre)), 1e-300);
    const int m_gm = 60;
    std::vector<std::vector<double>> V(m_gm + 1, std::vector<double>(N));
    std::vector<std::vector<double>> H(m_gm, std::vector<double>(m_gm + 1, 0.0));
    std::vector<double> cs(m_gm), sn(m_gm), g(m_gm + 1), y;
    double relres = 1.0;
    int it = 0;
    while (it < opt.max_iter && relres > opt.tol) {
        matvec(J, tmp);
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N; ++i) tmp[i] = q[i] - tmp[i];
        precond(tmp, res_v);
        double beta = std::sqrt(dot(res_v, res_v));
        relres = beta / bnorm;
        if (relres <= opt.tol || beta < 1e-300) break;
        double inv_b = 1.0 / beta;
        #pragma omp parallel for schedule(static)
        for (int i = 0; i < N; ++i) V[0][i] = res_v[i] * inv_b;
        std::fill(g.begin(), g.end(), 0.0);
        g[0] = beta;
        int j = 0;
        for (j = 0; j < m_gm && it < opt.max_iter; ++j) {
            ++it;
            matvec(V[j], tmp);
            precond(tmp, w);
            for (int i = 0; i <= j; ++i) {
                H[j][i] = dot(w, V[i]);
                double hij = H[j][i];
                #pragma omp parallel for schedule(static)
                for (int n = 0; n < N; ++n) w[n] -= hij * V[i][n];
            }
            for (int i = 0; i <= j; ++i) {
                double dh = dot(w, V[i]);
                H[j][i] += dh;
                #pragma omp parallel for schedule(static)
                for (int n = 0; n < N; ++n) w[n] -= dh * V[i][n];
            }
            H[j][j + 1] = std::sqrt(dot(w, w));
            if (H[j][j + 1] > 1e-300) {
                double inv = 1.0 / H[j][j + 1];
                #pragma omp parallel for schedule(static)
                for (int n = 0; n < N; ++n) V[j + 1][n] = w[n] * inv;
            }
            for (int i = 0; i < j; ++i) {
                double t = cs[i] * H[j][i] + sn[i] * H[j][i + 1];
                H[j][i + 1] = -sn[i] * H[j][i] + cs[i] * H[j][i + 1];
                H[j][i] = t;
            }
            double r_h = std::hypot(H[j][j], H[j][j + 1]);
            if (r_h < 1e-300) { cs[j] = 1.0; sn[j] = 0.0; }
            else { cs[j] = H[j][j] / r_h; sn[j] = H[j][j + 1] / r_h; }
            H[j][j] = cs[j] * H[j][j] + sn[j] * H[j][j + 1];
            H[j][j + 1] = 0.0;
            g[j + 1] = -sn[j] * g[j];
            g[j] = cs[j] * g[j];
            relres = std::abs(g[j + 1]) / bnorm;
            if (relres <= opt.tol || r_h < 1e-300) { ++j; break; }
        }
        gmres_solve(j, H, g, y);
        for (int i = 0; i < j; ++i) {
            double yi = y[i];
            #pragma omp parallel for schedule(static)
            for (int n = 0; n < N; ++n) J[n] += yi * V[i][n];
        }
    }
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < N; ++i) if (J[i] < 0.0 && J[i] > -1e-12) J[i] = 0.0;

    // Post-process global energy budget and polar/disk force multipliers
    double L_esc = 0.0, L_esc_pole = 0.0, L_dest = 0.0;
    double MF_total = 0.0, MF_pole = 0.0, MF_disk = 0.0;
    double max_edd_pole = 0.0, edd_pole_mass_weighted = 0.0, mass_pole_sum = 0.0;
    double P_src_avg = 0.0, src_vol = 0.0;
    double edd_pole_at_r50 = 0.0;
    double max_fr_over_g_pole_shell = 0.0;
    double solid_pole = 0.0;

    std::vector<double> P_cell(Nr * Nt, 0.0), fr_cell(Nr * Nt, 0.0), Edd_cell(Nr * Nt, 0.0);
    std::vector<double> Fesc_theta(Nt, 0.0);

    for (int i = 0; i < Nr; ++i) {
        for (int j = 0; j < Nt; ++j) {
            int m = ij(i, j);
            double Pij = 0.0, dest_ij = 0.0;
            for (int k = 0; k < Nx; ++k) {
                double Jval = J[idx(i, j, k)];
                Pij += (4.0 * PI / (3.0 * C_LIGHT)) * Jval * dx[k];
                dest_ij += 4.0 * PI * alpha0[m] * vol[m] * pd[m] * phi_c[m * Nx + k] * dx[k] * Jval;
            }
            P_cell[m] = Pij;
            L_dest += dest_ij;
            if (rc[i] < r_src) { P_src_avg += Pij * vol[m]; src_vol += vol[m]; }
            if (i == Nr - 1) {
                double fe = 0.0;
                for (int k = 0; k < Nx; ++k) fe += 4.0 * PI * Cr[idx(i, j, k)] * J[idx(i, j, k)];
                L_esc += fe;
                Fesc_theta[j] = fe;
                if (tc[j] < std::max(theta_c, 20.0 * PI / 180.0)) L_esc_pole += fe;
            }
        }
    }
    P_src_avg /= std::max(src_vol, 1e-30);

    // Exact flux-limited radial radiation acceleration f_r = (1/c) int alpha*phi*F_r dx
    // Notice F_r / (4*pi) across face i+1/2 = (J_i - J_{i+1}) / R_tot * (3*a*dr_mid?) -> check!
    // In optically thick gas, a*F_r = (4*pi/3) * (-dJ/dr) = -dP/dr.
    // With our flux limiter, actual momentum transfer per unit volume is alpha_eff * F_r / c = (a*phi) * (4*pi*dJ/R_tot) / c!
    double M_pole_cone = 0.0;
    double p_dot_r_pole = 0.0, grav_pole = 0.0;
    double pole_ang = (opt.theta_c_deg > 0.0) ? theta_c : (20.0 * PI / 180.0);
    double M_star_g = opt.M_star * M_SUN;
    double edd_therm_max = 0.0;

    for (int i = 0; i < Nr; ++i) {
        double grav_acc = G_GRAV * M_star_g / (rc[i] * rc[i]);
        for (int j = 0; j < Nt; ++j) {
            int m = ij(i, j);
            double f_r_ij = 0.0;
            double a_sum = 0.0;
            for (int k = 0; k < Nx; ++k) {
                double a_k = alpha0[m] * phi_c[m * Nx + k];
                // Compute centered flux F_r(i, j, k) from left & right faces (normalized L=1)
                double F_L = (i > 0) ? (4.0 * PI * Cr[idx(i - 1, j, k)] * (J[idx(i - 1, j, k)] - J[idx(i, j, k)]) / (Ar[ij(i, j)] * dx[k])) : 0.0;
                double F_R = 0.0;
                if (i < Nr - 1)
                    F_R = 4.0 * PI * Cr[idx(i, j, k)] * (J[idx(i, j, k)] - J[idx(i + 1, j, k)]) / (Ar[ij(i + 1, j)] * dx[k]);
                else
                    F_R = 4.0 * PI * Cr[idx(i, j, k)] * J[idx(i, j, k)] / (Ar[ij(Nr, j)] * dx[k]);
                double F_c = 0.5 * (F_L + F_R);
                f_r_ij += (a_k / C_LIGHT) * F_c * dx[k];
                a_sum += a_k * F_c * dx[k];
            }
            (void)a_sum;
            fr_cell[m] = f_r_ij; // for L = 1 erg/s
            double rho_ij = 1.33 * M_H * nH[m]; // primordial mean molecular weight per H
            double a_rad_phys = (f_r_ij * L_lya) / rho_ij;
            double edd_ij = a_rad_phys / grav_acc;
            Edd_cell[m] = edd_ij;

            if (rc[i] >= r_src) {
                double dMF = f_r_ij * vol[m] * C_LIGHT; // since L = 1 erg/s
                MF_total += dMF;
                if (tc[j] < pole_ang) {
                    MF_pole += dMF;
                    double dm = rho_ij * vol[m];
                    p_dot_r_pole += f_r_ij * L_lya * vol[m];
                    grav_pole += dm * grav_acc;
                    edd_pole_mass_weighted += edd_ij * dm;
                    mass_pole_sum += dm;
                    if (edd_ij > max_edd_pole) max_edd_pole = edd_ij;
                    double a_therm = 2.0 * K_B * Tgas[m] / (1.33 * M_H * rc[i]);
                    if ((a_rad_phys + a_therm) / grav_acc > edd_therm_max)
                        edd_therm_max = (a_rad_phys + a_therm) / grav_acc;
                } else {
                    MF_disk += dMF;
                }
            }
        }
    }
    solid_pole = 1.0 - std::cos(pole_ang);
    double edd_global_pole = (grav_pole > 0.0) ? (p_dot_r_pole / grav_pole) : 0.0;
    double MF_pole_norm = (solid_pole > 0.0) ? (MF_pole / solid_pole) : 0.0;
    // Also compute mass-weighted Eddington fraction in the outer polar shell (r > max(5*r_src, 5 au))
    // Use exact fractional cell overlap at r_cut to eliminate discrete cell-edge jitter across Nr.
    double r_cut_out = std::max(5.0 * r_src, 5.0 * AU_CM);
    double pr_out = 0.0, g_out = 0.0;
    for (int i = 0; i < Nr; ++i) {
        if (rf[i + 1] <= r_cut_out) continue;
        double frac = (rf[i] >= r_cut_out) ? 1.0 :
            ((rf[i + 1]*rf[i + 1]*rf[i + 1] - r_cut_out*r_cut_out*r_cut_out) /
             std::max(rf[i + 1]*rf[i + 1]*rf[i + 1] - rf[i]*rf[i]*rf[i], 1e-30));
        double grav_acc = G_GRAV * M_star_g / (rc[i] * rc[i]);
        for (int j = 0; j < Nt; ++j) {
            if (tc[j] < pole_ang) {
                int m = ij(i, j);
                double rho_ij = 1.33 * M_H * nH[m];
                pr_out += frac * fr_cell[m] * L_lya * vol[m];
                g_out  += frac * rho_ij * vol[m] * grav_acc;
            }
        }
    }
    double edd_outer_pole = (g_out > 0.0) ? (pr_out / g_out) : 0.0;
    // Check average Eddington along theta=0 column directly (1D polar line of sight, shell force / shell weight)
    double p_col_pole = 0.0, g_col_pole = 0.0;
    for (int i = 0; i < Nr; ++i) {
        if (rc[i] < r_src) continue;
        int m = ij(i, 0);
        double rho_ij = 1.33 * M_H * nH[m];
        p_col_pole += fr_cell[m] * L_lya * dr[i] * rc[i] * rc[i];
        g_col_pole += rho_ij * G_GRAV * M_star_g * dr[i];
    }
    double edd_axis_pole = (g_col_pole > 0.0) ? (p_col_pole / g_col_pole) : 0.0;

    // Also compute shell-integrated Eddington at each r in pole cone (min Eddington along breakout path!)
    double min_shell_edd_pole = 1e30, median_shell_edd_pole = 0.0;
    std::vector<double> shell_edds;
    for (int i = 0; i < Nr; ++i) {
        if (rc[i] < r_src) continue;
        double pr_s = 0.0, g_s = 0.0;
        double grav_acc = G_GRAV * M_star_g / (rc[i] * rc[i]);
        for (int j = 0; j < Nt; ++j) {
            if (tc[j] < pole_ang) {
                int m = ij(i, j);
                double rho_ij = 1.33 * M_H * nH[m];
                pr_s += fr_cell[m] * L_lya * vol[m];
                g_s  += rho_ij * vol[m] * grav_acc;
            }
        }
        double e_s = (g_s > 0.0) ? (pr_s / g_s) : 0.0;
        shell_edds.push_back(e_s);
        if (e_s < min_shell_edd_pole) min_shell_edd_pole = e_s;
    }
    if (!shell_edds.empty()) {
        std::sort(shell_edds.begin(), shell_edds.end());
        median_shell_edd_pole = shell_edds[shell_edds.size() / 2];
    }
    // Check wall-layer Eddington (just outside cavity wall, theta in [theta_c, theta_c+10deg])
    double pr_wall = 0.0, g_wall = 0.0;
    if (opt.theta_c_deg > 0.0) {
        for (int i = 0; i < Nr; ++i) {
            if (rc[i] < r_src) continue;
            double grav_acc = G_GRAV * M_star_g / (rc[i] * rc[i]);
            for (int j = 0; j < Nt; ++j) {
                if (tc[j] >= theta_c && tc[j] < theta_c + 10.0 * PI / 180.0) {
                    int m = ij(i, j);
                    double rho_ij = 1.33 * M_H * nH[m];
                    pr_wall += fr_cell[m] * L_lya * vol[m];
                    g_wall  += rho_ij * vol[m] * grav_acc;
                }
            }
        }
    }
    double edd_wall = (g_wall > 0.0) ? (pr_wall / g_wall) : 0.0;

    // 2604.00197 baseline comparison: fixed M_F=50 spherical bound
    double N_HI_max_2604 = 7.0e24 * (pop3_Q_LyC(opt.M_star) / opt.M_star / 1.0e48);
    double f_edd_2604 = N_HI_max_2604 / std::max(N_pole_act, 1.0);

    // Exact conservation check: compute L_esc + L_dest (must equal 1.0000 to <1e-3!)
    // Sample radial shell-averaged Eddington at r = 2, 10, 50, 200, 1000 au via log-r interpolation
    std::vector<double> shell_edd_r(Nr, 0.0);
    for (int i = 0; i < Nr; ++i) {
        double pr_s = 0.0, g_s = 0.0;
        double ga = G_GRAV * M_star_g / (rc[i] * rc[i]);
        for (int j = 0; j < Nt; ++j) if (tc[j] < pole_ang) {
            int m = ij(i, j);
            pr_s += fr_cell[m] * L_lya * vol[m];
            g_s  += 1.33 * M_H * nH[m] * vol[m] * ga;
        }
        shell_edd_r[i] = (g_s > 0.0) ? (pr_s / g_s) : 0.0;
    }
    auto shell_edd_at = [&](double r_targ_au) -> double {
        double rt = r_targ_au * AU_CM;
        if (rt <= rc[0]) return shell_edd_r[0];
        if (rt >= rc[Nr - 1]) return shell_edd_r[Nr - 1];
        int hi = 1;
        while (hi < Nr - 1 && rc[hi] < rt) ++hi;
        int lo = hi - 1;
        double w = std::log(rt / rc[lo]) / std::max(std::log(rc[hi] / rc[lo]), 1e-30);
        return (1.0 - w) * shell_edd_r[lo] + w * shell_edd_r[hi];
    };
    double e2 = shell_edd_at(2.0), e10 = shell_edd_at(10.0), e50 = shell_edd_at(50.0),
           e200 = shell_edd_at(200.0), e1000 = shell_edd_at(1000.0);

    // Also compute equivalent 1D Nebrin+2025 MF at pole optical depth & mass-weighted pole p_d
    double tau_pole = N_pole_act * sigma0_HI(opt.T_pole);
    double pd_num = 0.0, pd_den = 0.0;
    for (int i = 0; i < Nr; ++i) if (rc[i] >= r_src) {
        pd_num += pd[ij(i, 0)] * nHI[ij(i, 0)] * dr[i];
        pd_den += nHI[ij(i, 0)] * dr[i];
    }
    double pd_pole_rep = (pd_den > 0.0) ? (pd_num / pd_den) : 0.0;
    double MF_1d_pole = nebrin_MF_fit(tau_pole, opt.T_pole, pd_pole_rep, opt.r_src_au / opt.r_out_au, opt.use_recoil);

    double dt_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << std::setprecision(5)
              << "DISK2D"
              << " Nr=" << Nr << " Nt=" << Nt << " Nx=" << Nx
              << " M*=" << opt.M_star << " thc=" << opt.theta_c_deg
              << " Np=" << N_pole_act << " Neq=" << N_eq_act << " N45=" << N_45_act
              << " fH2p=" << opt.f_H2_pole << " vout=" << opt.v_out_kms
              << " f_esc=" << L_esc << " f_esc_pole=" << L_esc_pole << " f_dest=" << L_dest
              << " f_sum=" << (L_esc + L_dest)
              << " MF_tot=" << MF_total << " MF_pole=" << MF_pole << " MF_pole_norm=" << MF_pole_norm
              << " MF_disk=" << MF_disk << " MF_1d_pole=" << MF_1d_pole
              << " Edd_pole=" << edd_global_pole << " Edd_axis=" << edd_axis_pole
              << " Edd_out=" << edd_outer_pole << " Edd_min=" << min_shell_edd_pole
              << " Edd_med=" << median_shell_edd_pole << " Edd_max=" << max_edd_pole
              << " Edd_wall=" << edd_wall << " Edd_2604=" << f_edd_2604
              << " E2=" << e2 << " E10=" << e10 << " E50=" << e50 << " E200=" << e200 << " E1000=" << e1000
              << " P_src=" << (P_src_avg * L_lya)
              << " it=" << it << " res=" << relres << " dt_s=" << dt_s << "\n";

    if (!opt.dump_map.empty()) {
        std::ofstream ofs(opt.dump_map);
        ofs << "r_au,theta_deg,nH,nHI,T,p_d,P_lya_phys,f_r_phys,Edd_rad,Edd_tot\n";
        for (int i = 0; i < Nr; ++i) {
            double grav_acc = G_GRAV * M_star_g / (rc[i] * rc[i]);
            for (int j = 0; j < Nt; ++j) {
                int m = ij(i, j);
                double rho_ij = 1.33 * M_H * nH[m];
                double a_rad = (fr_cell[m] * L_lya) / rho_ij;
                double a_th  = 2.0 * K_B * Tgas[m] / (1.33 * M_H * rc[i]);
                ofs << std::setprecision(8)
                    << rc[i] / AU_CM << "," << tc[j] * 180.0 / PI << ","
                    << nH[m] << "," << nHI[m] << "," << Tgas[m] << "," << pd[m] << ","
                    << P_cell[m] * L_lya << "," << fr_cell[m] * L_lya << ","
                    << a_rad / grav_acc << "," << (a_rad + a_th) / grav_acc << "\n";
            }
        }
    }
    if (!opt.dump_prof.empty()) {
        std::ofstream ofs(opt.dump_prof);
        ofs << "theta_deg,f_esc_per_sr\n";
        for (int j = 0; j < Nt; ++j) {
            double dOm = 4.0 * PI * (mu_f[j] - mu_f[j + 1]);
            ofs << std::setprecision(8) << tc[j] * 180.0 / PI << "," << Fesc_theta[j] / dOm << "\n";
        }
    }
    (void)M_pole_cone; (void)mass_pole_sum; (void)edd_pole_mass_weighted; (void)edd_therm_max;
}

int main(int argc, char** argv) {
    Opts1D o1; Opts2D o2;
    std::string mode = "sphere";
    for (int a = 1; a < argc; ++a) {
        std::string s(argv[a]);
        auto next = [&]() -> std::string { return (a + 1 < argc) ? argv[++a] : ""; };
        if (s == "--mode") mode = next();
        else if (s == "--Nr") { int v = std::stoi(next()); o1.Nr = v; o2.Nr = v; }
        else if (s == "--Nt") o2.Nt = std::stoi(next());
        else if (s == "--Nx") { int v = std::stoi(next()); o1.Nx = v; o2.Nx = v; }
        else if (s == "--R") o1.R = std::stod(next());
        else if (s == "--Rs_frac") o1.Rs_frac = std::stod(next());
        else if (s == "--nHI") o1.n_HI = std::stod(next());
        else if (s == "--T") { double v = std::stod(next()); o1.T = v; o2.T_disk = v; o2.T_pole = v; }
        else if (s == "--T_disk") o2.T_disk = std::stod(next());
        else if (s == "--T_pole") o2.T_pole = std::stod(next());
        else if (s == "--p_d") o1.p_d = std::stod(next());
        else if (s == "--pd_micro") o1.use_pd_micro = (std::stoi(next()) != 0);
        else if (s == "--fH2") { double v = std::stod(next()); o1.f_H2 = v; o2.f_H2_disk = v; o2.f_H2_pole = v; }
        else if (s == "--fH2_disk") o2.f_H2_disk = std::stod(next());
        else if (s == "--fH2_pole") o2.f_H2_pole = std::stod(next());
        else if (s == "--xHII") { double v = std::stod(next()); o1.x_HII = v; o2.x_HII_pole = v; }
        else if (s == "--recoil") { bool v = (std::stoi(next()) != 0); o1.use_recoil = v; o2.use_recoil = v; }
        else if (s == "--v_edge") o1.v_edge = std::stod(next());
        else if (s == "--x_max") { double v = std::stod(next()); o1.x_max = v; o2.x_max = v; }
        else if (s == "--tol") { double v = std::stod(next()); o1.tol = v; o2.tol = v; }
        else if (s == "--max_iter") { int v = std::stoi(next()); o1.max_iter = v; o2.max_iter = v; }
        else if (s == "--dump_spec") o1.dump_spec = next();
        else if (s == "--dump_map") o2.dump_map = next();
        else if (s == "--dump_prof") o2.dump_prof = next();
        else if (s == "--M_star") o2.M_star = std::stod(next());
        else if (s == "--r_in_au") o2.r_in_au = std::stod(next());
        else if (s == "--r_out_au") o2.r_out_au = std::stod(next());
        else if (s == "--r_src_au") o2.r_src_au = std::stod(next());
        else if (s == "--H_over_R") o2.H_over_R = std::stod(next());
        else if (s == "--n_mid_1au") o2.n_mid_1au = std::stod(next());
        else if (s == "--p_rho") o2.p_rho = std::stod(next());
        else if (s == "--theta_c") o2.theta_c_deg = std::stod(next());
        else if (s == "--N_HI_pole") o2.N_HI_pole = std::stod(next());
        else if (s == "--v_out_kms") o2.v_out_kms = std::stod(next());
        else if (s == "--v_infall") o2.v_infall_scale = std::stod(next());
        else if (s == "--z_red") { double v = std::stod(next()); o1.z_red = v; o2.z_red = v; }
        else if (s == "--xi_thin") o2.xi_thin = std::stod(next());
        else if (s == "--include_2p2s") o2.include_2p2s = (std::stoi(next()) != 0);
        else if (s == "--include_H2_line") o2.include_H2_line = (std::stoi(next()) != 0);
        else if (s == "--include_HI_coll") o2.include_HI_coll = (std::stoi(next()) != 0);
        else if (s == "--cavity_mode") o2.cavity_mode = next();
        else if (s == "--exact_rsrc") o2.exact_rsrc = (std::stoi(next()) != 0);
        else if (s == "--scale_xi") o2.scale_xi = (std::stoi(next()) != 0);
        else if (s == "--bl_n") o2.bl_n = std::stoi(next());
        else if (s == "--bl_dr0_au") o2.bl_dr0_au = std::stod(next());
        else if (s == "--th_bl_n") o2.th_bl_n = std::stoi(next());
        else if (s == "--th_bl_d0_deg") o2.th_bl_d0_deg = std::stod(next());
    }
    if (mode == "disk") solve_2d_disk(o2);
    else { o1.mode = mode; solve_1d(o1); }
    return 0;
}
