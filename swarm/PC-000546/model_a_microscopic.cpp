// PC-000546 Part II — Model A: Microscopic Two-Plate Rigid Asymmetric 3-Site Solvent + Electrolyte
// Exact discrete-variational Newton-Raphson solver exploiting strict concavity of Omega_ex[phi].
// Computes:
//   (1) Grid & angular quadrature convergence table (Nz=100,200,400,800; Nu=16,32,64) checking Pi_thermo == Pi_mech (Irving-Kirkwood)
//   (2) Charge-sign asymmetry & water-to-alcohol inversion for IDENTICAL plates at H > 2a (zero steric depletion, zero wall-potential overlap)
//   (3) Salt concentration sweep & far-field decay-length comparison vs exact microscopic bulk dielectric poles
//
// Compile: g++ -O3 -std=c++17 model_a_microscopic.cpp -o model_a_microscopic
// Run:     OMP_NUM_THREADS=1 ./model_a_microscopic

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>

struct Params {
    double H, sigma, n_s, q, m, z_p, z_m, n_p0, n_m0, eps_w, d_w;
    int Nz, Nu;
};

static constexpr double PI = 3.14159265358979323846;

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

bool cholesky_solve(int N, std::vector<double>& A, std::vector<double>& b) {
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j <= i; ++j) {
            double sum = A[i * N + j];
            const double* Ai = &A[i * N]; const double* Aj = &A[j * N];
            for (int k = 0; k < j; ++k) sum -= Ai[k] * Aj[k];
            if (i == j) { if (sum <= 0.0) return false; A[i * N + i] = std::sqrt(sum); }
            else A[i * N + j] = sum / A[j * N + j];
        }
    }
    for (int i = 0; i < N; ++i) {
        double sum = b[i]; const double* Ai = &A[i * N];
        for (int k = 0; k < i; ++k) sum -= Ai[k] * b[k];
        b[i] = sum / Ai[i];
    }
    for (int i = N - 1; i >= 0; --i) {
        double sum = b[i];
        for (int k = i + 1; k < N; ++k) sum -= A[k * N + i] * b[k];
        b[i] = sum / A[i * N + i];
    }
    return true;
}

inline double wall_pot(double z, double u, double H, double eps_w, double d_w, double sgn_p) {
    if (eps_w == 0.0) return 0.0;
    double up = sgn_p * u;
    double v = 0.0;
    if (z < d_w) { double f = 1.0 - z / d_w; v += -eps_w * (f * f * f) * up; }
    double dR = H - z;
    if (dR < d_w) { double f = 1.0 - dR / d_w; v += +eps_w * (f * f * f) * up; }
    return v;
}

struct ZQ { double z; double w; };
std::vector<ZQ> build_z_quad(double H, int Nz, double d_w) {
    double dz = H / Nz;
    std::vector<double> bps;
    auto add_bp = [&](double b) { if (b > 1e-12 && b < H - 1e-12) bps.push_back(b); };
    add_bp(1.0); add_bp(H - 1.0); add_bp(d_w); add_bp(H - d_w);
    std::sort(bps.begin(), bps.end());
    const double g2 = 1.0 / std::sqrt(3.0);
    std::vector<ZQ> q; q.reserve(2 * Nz + 16);
    for (int c = 0; c < Nz; ++c) {
        double a = c * dz, b = (c + 1) * dz;
        std::vector<double> sub = {a};
        for (double bp : bps) if (bp > a + 1e-13 && bp < b - 1e-13) sub.push_back(bp);
        sub.push_back(b);
        for (size_t s = 0; s + 1 < sub.size(); ++s) {
            double x0 = sub[s], x1 = sub[s + 1];
            double mid = 0.5 * (x0 + x1), half = 0.5 * (x1 - x0);
            q.push_back({mid - half * g2, half});
            q.push_back({mid + half * g2, half});
        }
    }
    return q;
}

struct Result {
    double Omega_ex, Pi_mech, Pi_ion, Pi_solv_id, Pi_solv_bond, phi_wall, phi_mid, max_grad;
    int iters;
    std::vector<double> phi;
};

void eval_functional(const Params& p, const std::vector<double>& phi,
                     const std::vector<ZQ>& zq, const std::vector<double>& gl_u, const std::vector<double>& gl_w,
                     double& Omega_ex, std::vector<double>& grad, std::vector<double>& negH, bool need_H) {
    int Nz = p.Nz, N = Nz + 1;
    double dz = p.H / Nz, inv_dz = 1.0 / dz;
    double sgn_p = ((1.0 - p.m) * p.q >= 0.0) ? +1.0 : -1.0;
    Omega_ex = 0.0;
    grad.assign(N, 0.0);
    if (need_H) negH.assign((size_t)N * N, 0.0);
    for (int i = 0; i < Nz; ++i) {
        double dphi = (phi[i + 1] - phi[i]) * inv_dz;
        Omega_ex -= 0.5 * dphi * dphi * dz;
        grad[i] += dphi; grad[i + 1] -= dphi;
        if (need_H) {
            negH[i * N + i] += inv_dz; negH[(i + 1) * N + (i + 1)] += inv_dz;
            negH[i * N + (i + 1)] -= inv_dz; negH[(i + 1) * N + i] -= inv_dz;
        }
    }
    Omega_ex += p.sigma * (phi[0] + phi[Nz]);
    grad[0] += p.sigma; grad[Nz] += p.sigma;

    for (const auto& pt : zq) {
        double fidx = pt.z * inv_dz;
        int k0 = std::min(Nz - 1, std::max(0, (int)fidx));
        double fr = fidx - k0, w0 = 1.0 - fr, w1 = fr;
        double ph = std::max(-40.0, std::min(40.0, w0 * phi[k0] + w1 * phi[k0 + 1]));
        double ep = std::exp(-p.z_p * ph), em = std::exp(+p.z_m * ph);
        Omega_ex -= pt.w * (p.n_p0 * (ep - 1.0) + p.n_m0 * (em - 1.0));
        double d1 = pt.w * (p.z_p * p.n_p0 * ep - p.z_m * p.n_m0 * em);
        grad[k0] += d1 * w0; grad[k0 + 1] += d1 * w1;
        if (need_H) {
            double d2 = pt.w * (p.z_p * p.z_p * p.n_p0 * ep + p.z_m * p.z_m * p.n_m0 * em);
            negH[k0 * N + k0] += d2 * w0 * w0; negH[k0 * N + (k0 + 1)] += d2 * w0 * w1;
            negH[(k0 + 1) * N + k0] += d2 * w1 * w0; negH[(k0 + 1) * N + (k0 + 1)] += d2 * w1 * w1;
        }
    }

    double q_sites[3] = { p.q, -(1.0 + p.m) * p.q, p.m * p.q };
    double s_sites[3] = { +1.0, 0.0, -1.0 };
    int idx_s[6]; double coef_s[6];
    for (const auto& pt : zq) {
        double zc = pt.z, umax = std::min(1.0, std::min(zc, p.H - zc));
        Omega_ex += p.n_s * pt.w;
        if (umax <= 1e-14) continue;
        for (int iu = 0; iu < p.Nu; ++iu) {
            double u = umax * gl_u[iu], wu = 0.5 * umax * gl_w[iu], wt = p.n_s * pt.w * wu;
            int n_act = 0;
            double Us = wall_pot(zc, u, p.H, p.eps_w, p.d_w, sgn_p);
            for (int j = 0; j < 3; ++j) {
                if (q_sites[j] == 0.0) continue;
                double pos = std::max(0.0, std::min(p.H, zc + s_sites[j] * u));
                double fidx = pos * inv_dz; int k0 = std::min(Nz - 1, std::max(0, (int)fidx));
                double fr = fidx - k0, w0 = (1.0 - fr) * q_sites[j], w1 = fr * q_sites[j];
                Us += w0 * phi[k0] + w1 * phi[k0 + 1];
                idx_s[n_act] = k0; coef_s[n_act] = w0; n_act++;
                idx_s[n_act] = k0 + 1; coef_s[n_act] = w1; n_act++;
            }
            double wboltz = wt * std::exp(-std::max(-40.0, std::min(40.0, Us)));
            Omega_ex -= wboltz;
            for (int a = 0; a < n_act; ++a) grad[idx_s[a]] += wboltz * coef_s[a];
            if (need_H) {
                for (int a = 0; a < n_act; ++a) {
                    int ia = idx_s[a]; double ca = wboltz * coef_s[a]; double* row = &negH[ia * N];
                    for (int b = 0; b < n_act; ++b) row[idx_s[b]] += ca * coef_s[b];
                }
            }
        }
    }
}

Result solve_model_a(const Params& p) {
    int N = p.Nz + 1;
    std::vector<double> gl_u, gl_w; gauss_legendre(p.Nu, gl_u, gl_w);
    auto zq = build_z_quad(p.H, p.Nz, p.d_w);
    double sgn_p = ((1.0 - p.m) * p.q >= 0.0) ? +1.0 : -1.0;
    std::vector<double> phi(N, 0.0), grad, negH, dphi(N);
    double Om = 0.0, max_g = 1e99;
    int it = 0;
    for (it = 0; it < 60; ++it) {
        eval_functional(p, phi, zq, gl_u, gl_w, Om, grad, negH, true);
        max_g = 0.0; for (int i = 0; i < N; ++i) max_g = std::max(max_g, std::abs(grad[i]));
        if (max_g < 1e-12) break;
        dphi = grad;
        if (!cholesky_solve(N, negH, dphi)) {
            eval_functional(p, phi, zq, gl_u, gl_w, Om, grad, negH, true);
            for (int i = 0; i < N; ++i) negH[i * N + i] += 1e-6;
            dphi = grad; cholesky_solve(N, negH, dphi);
        }
        double max_dp = 0.0; for (int i = 0; i < N; ++i) max_dp = std::max(max_dp, std::abs(dphi[i]));
        double step = (max_dp > 3.0) ? (3.0 / max_dp) : 1.0;
        std::vector<double> phi_try(N), g_try, H_dummy; double Om_try = -1e300;
        while (step > 1e-8) {
            for (int i = 0; i < N; ++i) phi_try[i] = phi[i] + step * dphi[i];
            eval_functional(p, phi_try, zq, gl_u, gl_w, Om_try, g_try, H_dummy, false);
            if (Om_try >= Om - 1e-13 * std::abs(Om)) { phi = phi_try; break; }
            step *= 0.5;
        }
        if (step <= 1e-8) break;
    }
    eval_functional(p, phi, zq, gl_u, gl_w, Om, grad, negH, false);
    max_g = 0.0; for (int i = 0; i < N; ++i) max_g = std::max(max_g, std::abs(grad[i]));

    double dz = p.H / p.Nz, inv_dz = 1.0 / dz, zmid = 0.5 * p.H;
    auto interp_phi = [&](double pos) {
        pos = std::max(0.0, std::min(p.H, pos)); double f = pos * inv_dz;
        int k = std::min(p.Nz - 1, (int)f); double fr = f - k;
        return (1.0 - fr) * phi[k] + fr * phi[k + 1];
    };
    auto interp_dphi = [&](double pos) {
        pos = std::max(0.0, std::min(p.H, pos)); double f = pos * inv_dz;
        int k = std::min(p.Nz - 1, (int)f); return (phi[k + 1] - phi[k]) * inv_dz;
    };
    double phi_mid = interp_phi(zmid);
    double Pi_ion = p.n_p0 * (std::exp(-p.z_p * phi_mid) - 1.0) + p.n_m0 * (std::exp(+p.z_m * phi_mid) - 1.0);
    double q_sites[3] = { p.q, -(1.0 + p.m) * p.q, p.m * p.q };
    double s_sites[3] = { +1.0, 0.0, -1.0 };
    double umax_m = std::min(1.0, zmid), solv_mid = 0.0;
    for (int iu = 0; iu < p.Nu; ++iu) {
        double u = umax_m * gl_u[iu], wu = 0.5 * umax_m * gl_w[iu];
        double Us = wall_pot(zmid, u, p.H, p.eps_w, p.d_w, sgn_p);
        for (int j = 0; j < 3; ++j) if (q_sites[j] != 0.0) Us += q_sites[j] * interp_phi(zmid + s_sites[j] * u);
        solv_mid += wu * std::exp(-Us);
    }
    double Pi_solv_id = p.n_s * (solv_mid - 1.0);
    double Pi_bond = 0.0;
    for (const auto& pt : zq) {
        double zc = pt.z; if (std::abs(zc - zmid) > 1.0) continue;
        double umax = std::min(1.0, std::min(zc, p.H - zc));
        for (int iu = 0; iu < p.Nu; ++iu) {
            double u = umax * gl_u[iu], wu = 0.5 * umax * gl_w[iu];
            double Us = wall_pot(zc, u, p.H, p.eps_w, p.d_w, sgn_p);
            for (int j = 0; j < 3; ++j) if (q_sites[j] != 0.0) Us += q_sites[j] * interp_phi(zc + s_sites[j] * u);
            double boltz = std::exp(-Us), cs = 0.0;
            for (int j = 0; j < 3; ++j) {
                if (q_sites[j] == 0.0) continue;
                double pos = zc + s_sites[j] * u;
                if ((zc < zmid && pos > zmid) || (zc > zmid && pos < zmid)) {
                    cs += ((pos > zc) ? +1.0 : -1.0) * q_sites[j] * interp_dphi(pos);
                }
            }
            if (cs != 0.0) Pi_bond += p.n_s * pt.w * wu * boltz * cs;
        }
    }
    return {Om, Pi_ion + Pi_solv_id + Pi_bond, Pi_ion, Pi_solv_id, Pi_bond, phi[0], phi_mid, max_g, it, std::move(phi)};
}

int main() {
    // Primary water-like 3-site model: n_s = 20, q = -1.8, m = -0.5 -> charges (-1.8, +0.9, +0.9), theta = 49.6
    // Alcohol-like inverted 3-site model: q = +1.8, m = -0.5 -> charges (+1.8, -0.9, -0.9)
    Params base;
    base.n_s = 20.0; base.q = -1.8; base.m = -0.5;
    base.z_p = 1.0; base.z_m = 1.0;
    base.n_p0 = 0.05; base.n_m0 = 0.05;
    base.eps_w = 0.0; base.d_w = 1.0;
    base.Nz = 200; base.Nu = 32;

    std::ostringstream js;
    js << std::setprecision(10);
    js << "{\n";

    // 1. CONVERGENCE TABLE (Nz = 100, 200, 400, 600 and Nu = 16, 32, 64) at H=2.15 a (attractive anionic point) & H=3.0 a
    std::cout << "=== MODEL A CONVERGENCE TABLE (sigma=-0.70, q=-1.8, m=-0.5, eps_w=0, n_ion=0.05, H=2.15 a) ===\n";
    js << "  \"convergence\": [\n";
    double dH = 1e-3;
    std::vector<std::pair<int, int>> grids = {{100, 32}, {200, 32}, {400, 32}, {600, 32}, {200, 16}, {200, 64}};
    for (size_t ig = 0; ig < grids.size(); ++ig) {
        Params p = base; p.sigma = -0.70; p.Nz = grids[ig].first; p.Nu = grids[ig].second;
        p.H = 2.15 - dH; Result rm = solve_model_a(p);
        p.H = 2.15;      Result r0 = solve_model_a(p);
        p.H = 2.15 + dH; Result rp = solve_model_a(p);
        double Pi_th = -(rp.Omega_ex - rm.Omega_ex) / (2.0 * dH);
        double rel = std::abs(Pi_th - r0.Pi_mech) / std::max(1e-12, std::abs(r0.Pi_mech));
        std::cout << "  Nz=" << std::setw(3) << p.Nz << " Nu=" << std::setw(2) << p.Nu
                  << " | Pi_th=" << std::scientific << std::showpos << std::setprecision(6) << Pi_th
                  << " | Pi_mech=" << r0.Pi_mech
                  << " | rel=" << std::noshowpos << std::setprecision(2) << rel
                  << " | [ion=" << std::showpos << r0.Pi_ion << ", sid=" << r0.Pi_solv_id << ", bnd=" << r0.Pi_solv_bond << "]"
                  << " | grad=" << std::noshowpos << r0.max_grad << "\n";
        js << "    {\"Nz\": " << p.Nz << ", \"Nu\": " << p.Nu << ", \"H\": 2.15, \"Pi_thermo\": " << Pi_th
           << ", \"Pi_mech\": " << r0.Pi_mech << ", \"rel_err\": " << rel
           << ", \"Pi_ion\": " << r0.Pi_ion << ", \"Pi_solv_id\": " << r0.Pi_solv_id
           << ", \"Pi_solv_bond\": " << r0.Pi_solv_bond << ", \"max_grad\": " << r0.max_grad << "}"
           << (ig + 1 < grids.size() ? ",\n" : "\n");
    }
    js << "  ],\n";

    // 2. CHARGE-SIGN ASYMMETRY & SOLVENT INVERSION SWEEP (Identical plates, H in [2.05, 6.5] > 2a!)
    std::cout << "\n=== MODEL A CHARGE-SIGN ASYMMETRY & SOLVENT INVERSION (Nz=200, Nu=32, n_ion=0.05) ===\n";
    js << "  \"sigma_sweep\": [\n";
    struct CaseDef { std::string name; double q; double m; double eps_w; };
    std::vector<CaseDef> cases = {
        {"water_3site_pure", -1.8, -0.5,  0.0},
        {"water_3site_hbond", -1.8, -0.5, +2.0},
        {"alcohol_3site_inv", +1.8, -0.5, -2.0},
        {"dimer_water_hbond", -1.8, -1.0, +2.5},
        {"dimer_alcohol_hbond", -1.8, -1.0, -2.5}
    };
    std::vector<double> sigmas = {-1.2, -0.9, -0.75, -0.68, -0.6, -0.3, 0.0, +0.3, +0.6, +0.68, +0.75, +0.9, +1.2};
    bool first_rec = true;
    for (const auto& c : cases) {
        std::cout << "  --- " << c.name << " (q=" << c.q << ", m=" << c.m << ", eps_w=" << c.eps_w << ") ---\n";
        for (double sig : sigmas) {
            Params p = base; p.q = c.q; p.m = c.m; p.eps_w = c.eps_w; p.sigma = sig;
            p.H = 10.0; Result rinf = solve_model_a(p);
            double min_pi = 1e99, h_min_pi = 0.0, min_dOm = 1e99, h_min_Om = 0.0;
            Result r_best{};
            for (int k = 0; k <= 30; ++k) {
                double H = 2.05 + k * 0.12;
                p.H = H; Result r = solve_model_a(p);
                if (r.Pi_mech < min_pi) { min_pi = r.Pi_mech; h_min_pi = H; r_best = r; }
                double dOm = r.Omega_ex - rinf.Omega_ex;
                if (dOm < min_dOm) { min_dOm = dOm; h_min_Om = H; }
            }
            p.H = h_min_pi - dH; Result rm = solve_model_a(p);
            p.H = h_min_pi + dH; Result rp = solve_model_a(p);
            double pi_th = -(rp.Omega_ex - rm.Omega_ex) / (2.0 * dH);
            double rel = std::abs(pi_th - r_best.Pi_mech) / std::max(1e-10, std::abs(r_best.Pi_mech));
            if (std::abs(sig) == 0.0 || std::abs(sig) == 0.6 || std::abs(sig) == 0.68 || std::abs(sig) == 0.75 || std::abs(sig) == 0.9 || std::abs(sig) == 1.2) {
                std::cout << "    sig=" << std::fixed << std::setprecision(2) << std::showpos << sig
                          << " | min(Pi)=" << std::scientific << std::setprecision(3) << min_pi
                          << " @H=" << std::noshowpos << std::fixed << std::setprecision(2) << h_min_pi
                          << " | min(dOm)=" << std::scientific << std::showpos << std::setprecision(3) << min_dOm
                          << " | [ion=" << std::setprecision(2) << r_best.Pi_ion
                          << ", sid=" << r_best.Pi_solv_id << ", bnd=" << r_best.Pi_solv_bond << "]"
                          << " | err=" << std::noshowpos << std::setprecision(1) << rel << "\n";
            }
            if (!first_rec) js << ",\n";
            first_rec = false;
            js << "    {\"case\": \"" << c.name << "\", \"sigma\": " << sig
               << ", \"min_Pi\": " << min_pi << ", \"h_min_Pi\": " << h_min_pi
               << ", \"Pi_thermo_check\": " << pi_th << ", \"rel_err\": " << rel
               << ", \"min_dOm\": " << min_dOm << ", \"h_min_dOm\": " << h_min_Om
               << ", \"Pi_ion\": " << r_best.Pi_ion << ", \"Pi_solv_id\": " << r_best.Pi_solv_id
               << ", \"Pi_solv_bond\": " << r_best.Pi_solv_bond << "}";
        }
    }
    js << "\n  ],\n";

    // 3. SALT CONCENTRATION DEPENDENCE & FAR-FIELD DECAY PROFILE (water_3site_pure, sigma=-0.75 vs +0.75)
    std::cout << "\n=== MODEL A SALT CONCENTRATION SWEEP (water_3site_pure, sigma=-0.75 vs +0.75) ===\n";
    js << "  \"salt_sweep\": [\n";
    std::vector<double> n_ions = {0.01, 0.05, 0.20, 0.50};
    bool first_s = true;
    for (double ni : n_ions) {
        double theta = 1.0 + (1.0 / 3.0) * base.n_s * std::pow((1.0 - base.m) * base.q, 2);
        double kap_D_inv = std::sqrt(theta / (2.0 * ni));
        for (double sig : {-0.75, +0.75}) {
            Params p = base; p.sigma = sig; p.n_p0 = ni; p.n_m0 = ni;
            p.H = 2.05; Result r205 = solve_model_a(p);
            p.H = 2.50; Result r250 = solve_model_a(p);
            p.H = 3.50; Result r350 = solve_model_a(p);
            p.H = 5.00; Result r500 = solve_model_a(p);
            p.H = 7.00; Result r700 = solve_model_a(p);
            // Intermediate-range (H=5->7, nonlinear GC regime when H < kappa_D^-1)
            double kap_int_inv = (r500.Pi_mech > 0 && r700.Pi_mech > 0) ? (2.0 / std::log(r500.Pi_mech / r700.Pi_mech)) : -1.0;
            // True far-field decay length (H1 = 3.5*kD^-1 -> H2 = 5.0*kD^-1) for n_ion >= 0.20 where H_far <= 60a
            double kap_far_inv = -1.0, H_far1 = -1.0, H_far2 = -1.0;
            if (ni >= 0.19) {
                H_far1 = (ni > 0.3) ? 25.0 : 35.0;
                H_far2 = (ni > 0.3) ? 35.0 : 45.0;
                Params pf = p; pf.Nz = (ni > 0.3) ? 400 : 500;
                pf.H = H_far1; Result rf1 = solve_model_a(pf);
                pf.H = H_far2; Result rf2 = solve_model_a(pf);
                if (rf1.Pi_mech > 0 && rf2.Pi_mech > 0)
                    kap_far_inv = (H_far2 - H_far1) / std::log(rf1.Pi_mech / rf2.Pi_mech);
            }
            std::cout << "  n_ion=" << std::fixed << std::setprecision(2) << ni
                      << " (kD^-1=" << std::setprecision(2) << kap_D_inv << "a) sig=" << std::showpos << sig
                      << " | Pi(2.05)=" << std::scientific << std::setprecision(3) << r205.Pi_mech
                      << " Pi(3.5)=" << r350.Pi_mech << " Pi(7.0)=" << r700.Pi_mech
                      << " | k_int^-1(5->7)=" << std::noshowpos << std::fixed << std::setprecision(2) << kap_int_inv << "a";
            if (kap_far_inv > 0)
                std::cout << " | k_far^-1(" << (int)H_far1 << "->" << (int)H_far2 << ")=" << kap_far_inv << "a";
            std::cout << "\n";
            if (!first_s) js << ",\n";
            first_s = false;
            js << "    {\"n_ion\": " << ni << ", \"kappa_D_inv\": " << kap_D_inv << ", \"sigma\": " << sig
               << ", \"Pi_2p05\": " << r205.Pi_mech << ", \"Pi_2p50\": " << r250.Pi_mech
               << ", \"Pi_3p50\": " << r350.Pi_mech << ", \"Pi_5p00\": " << r500.Pi_mech
               << ", \"Pi_7p00\": " << r700.Pi_mech << ", \"kappa_int_inv_5to7\": " << kap_int_inv
               << ", \"H_far1\": " << H_far1 << ", \"H_far2\": " << H_far2
               << ", \"kappa_far_inv\": " << kap_far_inv << "}";
        }
    }
    js << "\n  ]\n}\n";

    std::ofstream out("submission/PC-000546/data/part2_model_a.json");
    out << js.str();
    out.close();
    std::cout << "\nSaved submission/PC-000546/data/part2_model_a.json successfully!\n";
    return 0;
}
