// band3_diagnostics.cpp
// Dedicated Band III proton high-frequency sub-band controls (covering 43-1836 Omega_ci)
// and quantitative reversibility diagnostics for PC-006659.
//
// Uses the exact same 3D Maxwell-consistent background + turbulent potential field model
// and synchronized Velocity-Verlet Boris pusher as sim_reconnection.cpp, adding:
//   1. Custom frequency window (--w_lo_b3, --w_hi_b3) to test full Band III [42.85, 1836.15]
//      and upper sub-bands [80, 400] and [400, 1836.15] Omega_ci directly.
//   2. Simultaneous tracking of BOTH:
//        - mu_E  (total regularized v_E = (E x B) / (B^2 + B_reg0^2), matching sim_reconnection.cpp)
//        - mu_bg (background-only regularized v_{E,0} = (E_0 x B) / (B^2 + B_reg0^2),
//                 omitting the high-frequency wave E x B frame shift that protons cannot follow at w >> Omega_ci)
//      and their corresponding mu-breaking work integrals W_mu_E and W_mu_bg.
//   3. Exact Maxwell-consistent smooth temporal ramp a(t): 0 -> 1 -> 0 (sin^2 ramps of width T_ramp)
//      with dE_em = a(t)*dE_em_raw - a'(t)*w(z)*dA, measuring plateau (wave ON, t = T_max/2)
//      vs post-ramp (wave OFF, t = T_max) diagnostics for both Band III and irreversible Band II,
//      in (a) uniform B_0 = z_hat (zero laminar mu-breaking, zero chaos),
//         (b) strong guide-field reconnection sheet (b_g = 1.0, laminar curvature mu-breaking off), and
//         (c) baseline magnetotail reconnection sheet (b_g = 0.10, E_rec = 0.10).
//   4. Paired particle-by-particle comparison against identical-IC laminar orbits
//      (RMS |dE_wave - dE_lam|, RMS |ln(mu_bg_wave / mu_bg_lam)|, split by min kappa_B > 2 vs <= 2).
//
// Build: g++ -O3 -march=native -fno-math-errno -fno-trapping-math -std=c++17 -fopenmp
//            submission/band3_diagnostics.cpp -o ./.tmp/PC-006659/band3_diagnostics

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

struct Vec3 {
    double x, y, z;
    inline Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    inline Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    inline Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    inline Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
};
inline Vec3 operator*(double s, const Vec3& v) { return {s * v.x, s * v.y, s * v.z}; }
inline double dot(const Vec3& a, const Vec3& b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x};
}
inline double norm2(const Vec3& a) { return dot(a, a); }
inline double norm(const Vec3& a) { return std::sqrt(norm2(a)); }

struct Mat3 {
    double m[3][3];
    inline void zero() { std::memset(m, 0, sizeof(m)); }
};

struct Mode {
    Vec3 k;
    double omega;
    double phase;
    Vec3 A;
    Vec3 b;
    Vec3 zXA;
    double Phi;
    int band;
};

struct DiagParams {
    std::string field_type = "sheet"; // "sheet" or "uniform"
    double mass_ratio = 1836.15;
    double beta_i = 0.20;
    double b_g = 0.10;
    double b_z0 = 0.15;
    double b_hall = 0.15;
    double delta_cs = 1.0;
    double L_n = 4.0;
    double E_rec = 0.10;
    double L_x = 40.0;
    double w_turb = 4.0;
    double turb_scale = 1.0;
    int band_mask = 4;        // 2=Band II, 4=Band III
    int N_k = 64;
    int N_p = 1000;
    double dt_omega = 0.005;
    double T_max = 50.0;
    double T_ramp = 0.0;      // 0 = no ramp (constant a(t)=1); >0 = smooth sin^2 ramp-on [0,T_ramp] & ramp-off [T_max-T_ramp,T_max]
    int allow_exit = 1;       // 1 = standard |x|>=L_x or |z|>=8 exit; 0 = hold all particles to T_max for clean plateau vs post-ramp test
    double omega_cap = 0.0;   // 0 = auto 0.35/dt
    double w_lo_override = 0.0;
    double w_hi_override = 0.0;
    int diag_stride = 1;
    uint64_t seed = 42;
    double dB_band[4] = {0.553, 0.176, 0.00608, 0.00047};
    double dE_perp_band[4] = {0.428, 0.540, 0.332, 0.0175};
};

struct FieldEval {
    Vec3 B, E, E0, dBdt;
    Mat3 gradB;
};

struct DiagField {
    DiagParams P;
    std::vector<Mode> modes;
    double w_min_actual = 0.0, w_max_actual = 0.0;

    void init(const DiagParams& params) {
        P = params;
        modes.clear();
        if (P.turb_scale <= 0.0 || P.band_mask == 0 || P.N_k <= 0) return;

        std::vector<int> active_bands;
        for (int b = 0; b < 4; ++b) {
            if (P.band_mask & (1 << b)) active_bands.push_back(b);
        }
        if (active_bands.empty()) return;

        double omega_lh = std::sqrt(P.mass_ratio);
        double omega_ce = P.mass_ratio;
        double w_lo[4] = {0.08, 1.0, omega_lh, omega_ce};
        double w_hi[4] = {1.0, omega_lh, omega_ce, 2.0 * omega_ce};
        double k_lo[4] = {0.18, 0.8, 10.0, 45.0};
        double k_hi[4] = {1.20, 10.0, 45.0, 140.0};
        double alpha_B[4] = {1.7, 2.8, 2.8, 3.0};
        double alpha_E[4] = {1.1, 1.0, 2.8, 2.8};
        const double kpar_kperp[4] = {0.079, 0.178, 0.318, 1.38};

        double w_nyq_safe = (P.omega_cap > 0.0) ? P.omega_cap : (0.35 / P.dt_omega);
        std::mt19937_64 rng(P.seed);
        std::uniform_real_distribution<double> U01(0.0, 1.0);
        std::uniform_real_distribution<double> U2pi(0.0, 2.0 * PI);

        int n_per_band = std::max(1, P.N_k / (int)active_bands.size());
        w_min_actual = 1e30;
        w_max_actual = 0.0;

        for (int b : active_bands) {
            double wl = (P.w_lo_override > 0.0 && active_bands.size() == 1) ? P.w_lo_override : w_lo[b];
            double wh_raw = (P.w_hi_override > 0.0 && active_bands.size() == 1) ? P.w_hi_override : w_hi[b];
            double wh = std::min(wh_raw, w_nyq_safe);
            if (wh <= wl * 1.02) continue;

            std::vector<Mode> bmodes;
            bmodes.reserve(n_per_band);
            double sum_B2 = 0.0, sum_Eem_perp2 = 0.0, sum_Ees_perp2 = 0.0;

            for (int m = 0; m < n_per_band; ++m) {
                double u = (m + 0.5 + 0.4 * (U01(rng) - 0.5)) / n_per_band;
                u = std::clamp(u, 0.01, 0.99);
                double kmag = k_lo[b] * std::pow(k_hi[b] / k_lo[b], u);
                double om = wl * std::pow(wh / wl, u);
                double sgn_w = (U01(rng) < 0.5) ? 1.0 : -1.0;

                double phi_k = U2pi(rng);
                double sgn_kx = (U01(rng) < 0.5) ? 1.0 : -1.0;
                double r_ob = kpar_kperp[b] * (0.5 + U01(rng));
                double cos_th = sgn_kx * r_ob / std::sqrt(1.0 + r_ob * r_ob);
                double sin_th = 1.0 / std::sqrt(1.0 + r_ob * r_ob);
                Vec3 kvec = {kmag * cos_th, kmag * sin_th * std::cos(phi_k), kmag * sin_th * std::sin(phi_k)};

                Vec3 ref = (std::abs(kvec.x) < 0.8 * kmag) ? Vec3{1, 0, 0} : Vec3{0, 1, 0};
                Vec3 e1 = cross(kvec, ref); e1 = e1 * (1.0 / norm(e1));
                Vec3 e2 = cross(kvec, e1);  e2 = e2 * (1.0 / norm(e2));
                double mix2 = (b <= 1) ? (kpar_kperp[b] * (2.0 * U01(rng) - 1.0)) : std::sin(U2pi(rng));
                double mix1 = std::sqrt(std::max(0.0, 1.0 - mix2 * mix2)) * ((U01(rng) < 0.5) ? 1.0 : -1.0);
                Vec3 pol = mix1 * e1 + mix2 * e2;

                double wB = std::pow(kmag / k_lo[b], -0.5 * (alpha_B[b] - 1.0));
                Vec3 Avec = pol * (wB / kmag);
                Vec3 bvec = cross(kvec, Avec);

                double wE = std::pow(kmag / k_lo[b], -0.5 * (alpha_E[b] - 1.0));
                double Phi_amp = wE / kmag;

                Mode md;
                md.k = kvec; md.omega = sgn_w * om; md.phase = U2pi(rng);
                md.A = Avec; md.b = bvec; md.zXA = cross(Vec3{0, 0, 1}, Avec);
                md.Phi = Phi_amp; md.band = b;
                bmodes.push_back(md);

                sum_B2 += 0.5 * norm2(bvec);
                Vec3 Eem = Avec * om;
                sum_Eem_perp2 += 0.5 * (Eem.y*Eem.y + Eem.z*Eem.z);
                Vec3 Ees = kvec * Phi_amp;
                sum_Ees_perp2 += 0.5 * (Ees.y*Ees.y + Ees.z*Ees.z);
                w_min_actual = std::min(w_min_actual, om);
                w_max_actual = std::max(w_max_actual, om);
            }

            double target_dB = P.dB_band[b] * P.turb_scale;
            double scale_A = (sum_B2 > 0.0) ? (target_dB / std::sqrt(sum_B2)) : 0.0;
            double Eem_rms = scale_A * std::sqrt(sum_Eem_perp2);
            double target_dE = P.dE_perp_band[b] * P.turb_scale;
            double rem_E2 = std::max(0.0, target_dE * target_dE - Eem_rms * Eem_rms);
            double scale_Phi = (sum_Ees_perp2 > 0.0) ? std::sqrt(rem_E2 / sum_Ees_perp2) : 0.0;

            for (auto& md : bmodes) {
                md.A = md.A * scale_A;
                md.b = md.b * scale_A;
                md.zXA = md.zXA * scale_A;
                md.Phi *= scale_Phi;
                modes.push_back(md);
            }
        }
        if (modes.empty()) { w_min_actual = 0.0; w_max_actual = 0.0; }
    }

    inline void ramp_env(double t, double& a, double& da_dt) const {
        if (P.T_ramp <= 0.0) { a = 1.0; da_dt = 0.0; return; }
        double Tr = P.T_ramp;
        if (t <= 0.0 || t >= P.T_max) { a = 0.0; da_dt = 0.0; return; }
        if (t < Tr) {
            double s = std::sin(0.5 * PI * t / Tr);
            double c = std::cos(0.5 * PI * t / Tr);
            a = s * s;
            da_dt = (PI / Tr) * s * c;
        } else if (t > P.T_max - Tr) {
            double u = P.T_max - t;
            double s = std::sin(0.5 * PI * u / Tr);
            double c = std::cos(0.5 * PI * u / Tr);
            a = s * s;
            da_dt = -(PI / Tr) * s * c;
        } else {
            a = 1.0;
            da_dt = 0.0;
        }
    }

    inline void eval(const Vec3& r, double t, FieldEval& F, bool need_grad, bool include_waves = true) const {
        if (P.field_type == "uniform") {
            F.B = {1.0, 0.0, 0.0}; // uniform B_0 along x (same parallel axis as lobe)
            F.E0 = {0.0, 0.0, 0.0};
            F.E = F.E0;
            F.dBdt = {0.0, 0.0, 0.0};
            if (need_grad) F.gradB.zero();
        } else {
            double uz = r.z / P.delta_cs;
            double thz = std::tanh(uz);
            double sechz2 = 1.0 / (std::cosh(uz) * std::cosh(uz));
            double ux = r.x / P.L_n;
            double thx = std::tanh(ux);
            double sechx2 = 1.0 / (std::cosh(ux) * std::cosh(ux));

            F.B = {thz, P.b_g + 2.0 * P.b_hall * thx * uz * sechz2, P.b_z0 * thx};
            F.E0 = {0.0, P.E_rec, 0.0};
            F.E = F.E0;
            F.dBdt = {0.0, 0.0, 0.0};
            if (need_grad) {
                F.gradB.zero();
                F.gradB.m[2][0] = sechz2 / P.delta_cs;
                F.gradB.m[0][2] = (P.b_z0 / P.L_n) * sechx2;
                if (P.b_hall != 0.0) {
                    F.gradB.m[0][1] = (2.0 * P.b_hall / P.L_n) * sechx2 * uz * sechz2;
                    F.gradB.m[2][1] = (2.0 * P.b_hall / P.delta_cs) * thx * (1.0 - 2.0 * uz * thz) * sechz2;
                }
            }
        }

        if (!include_waves || modes.empty()) return;

        double a = 1.0, da = 0.0;
        ramp_env(t, a, da);
        if (a == 0.0 && da == 0.0) return;

        double w = 1.0, wp = 0.0, wpp = 0.0;
        if (P.field_type != "uniform") {
            double inv_w2 = 1.0 / (P.w_turb * P.w_turb);
            double z_over_w2 = r.z * inv_w2;
            w = std::exp(-0.5 * r.z * z_over_w2);
            wp = -z_over_w2 * w;
            wpp = (z_over_w2 * z_over_w2 - inv_w2) * w;
        }

        for (const auto& md : modes) {
            double th = md.k.x*r.x + md.k.y*r.y + md.k.z*r.z - md.omega*t + md.phase;
            double s, c;
            ::sincos(th, &s, &c);

            // dB = a * (w * b * c + wp * zXA * s)
            double dBx_raw = w * md.b.x * c + wp * md.zXA.x * s;
            double dBy_raw = w * md.b.y * c + wp * md.zXA.y * s;
            double dBz_raw = w * md.b.z * c;
            F.B.x += a * dBx_raw;
            F.B.y += a * dBy_raw;
            F.B.z += a * dBz_raw;

            // Exact Maxwell-consistent dE = -d_t(a w dA) - grad(a w dPhi)
            // Note dA = A * sin(th), so -d_t(a w dA) = a*w*omega*A*cos(th) - da*w*A*sin(th)
            Vec3 dE_m = {
                a * w * (md.omega * md.A.x * c + md.Phi * md.k.x * s) - da * w * md.A.x * s,
                a * w * (md.omega * md.A.y * c + md.Phi * md.k.y * s) - da * w * md.A.y * s,
                a * (w * (md.omega * md.A.z * c + md.Phi * md.k.z * s) - wp * md.Phi * c) - da * w * md.A.z * s
            };
            F.E += dE_m;

            if (need_grad) {
                F.dBdt.x += a * (w * md.b.x * s - wp * md.zXA.x * c) * md.omega + da * dBx_raw;
                F.dBdt.y += a * (w * md.b.y * s - wp * md.zXA.y * c) * md.omega + da * dBy_raw;
                F.dBdt.z += a * (w * md.b.z * s) * md.omega + da * dBz_raw;

                double kx = md.k.x, ky = md.k.y, kz = md.k.z;
                double ws = -w * s;
                double wpc = wp * c;
                F.gradB.m[0][0] += a * kx * (ws * md.b.x + wpc * md.zXA.x);
                F.gradB.m[0][1] += a * kx * (ws * md.b.y + wpc * md.zXA.y);
                F.gradB.m[0][2] += a * kx * (ws * md.b.z);

                F.gradB.m[1][0] += a * ky * (ws * md.b.x + wpc * md.zXA.x);
                F.gradB.m[1][1] += a * ky * (ws * md.b.y + wpc * md.zXA.y);
                F.gradB.m[1][2] += a * ky * (ws * md.b.z);

                F.gradB.m[2][0] += a * ((wp * c + ws * kz) * md.b.x + (wpp * s + wpc * kz) * md.zXA.x);
                F.gradB.m[2][1] += a * ((wp * c + ws * kz) * md.b.y + (wpp * s + wpc * kz) * md.zXA.y);
                F.gradB.m[2][2] += a * ((wp * c + ws * kz) * md.b.z);
            }
        }
    }
};

struct ParticleOut {
    double dE_mid, dE_fin;
    double lnmu_E_mid, lnmu_E_fin;
    double lnmu_bg_mid, lnmu_bg_fin;
    double Wmu_E_fin, Wmu_bg_fin;
    double W_wave_fin;
    double min_kappa_B;
    double max_err;
    int exited;
};

void run_ensemble(const DiagParams& P, bool include_waves, const std::vector<Vec3>& R0, const std::vector<Vec3>& V0,
                  std::vector<ParticleOut>& out, double& w_min_out, double& w_max_out, int& n_modes_out) {
    DiagField F;
    DiagParams Puse = P;
    if (!include_waves) Puse.turb_scale = 0.0;
    F.init(Puse);
    w_min_out = F.w_min_actual;
    w_max_out = F.w_max_actual;
    n_modes_out = (int)F.modes.size();

    double T0 = 0.5 * P.beta_i;
    double dt = P.dt_omega;
    int nsteps = std::max(1, (int)std::round(P.T_max / dt));
    int mid_step = nsteps / 2;
    int dstride = std::max(1, P.diag_stride);
    double dt_diag = dt * dstride;

    out.resize(P.N_p);

    #pragma omp parallel for schedule(dynamic, 32)
    for (int i = 0; i < P.N_p; ++i) {
        Vec3 r = R0[i], v = V0[i];
        double t = 0.0;
        FieldEval f0; F.eval(r, 0.0, f0, false, include_waves);
        double B0mag = std::sqrt(std::max(norm2(f0.B), 1e-24));
        Vec3 b0 = f0.B * (1.0 / B0mag);
        double B0_reg2 = B0mag * B0mag + 0.0225;
        double B0_reg = std::sqrt(B0_reg2);
        Vec3 vE0_tot = cross(f0.E, f0.B) * (1.0 / B0_reg2);
        Vec3 vE0_bg  = cross(f0.E0, f0.B) * (1.0 / B0_reg2);
        double vpar0 = dot(v, b0);
        Vec3 w0_E  = v - vpar0 * b0 - vE0_tot;
        Vec3 w0_bg = v - vpar0 * b0 - vE0_bg;
        double mu0_E  = std::max(0.5 * norm2(w0_E) / B0_reg, 1e-18 * T0);
        double mu0_bg = std::max(0.5 * norm2(w0_bg) / B0_reg, 1e-18 * T0);
        double Eperp0_E  = 0.5 * norm2(w0_E);
        double Eperp0_bg = 0.5 * norm2(w0_bg);
        double E_init = 0.5 * norm2(v);

        double W_tot = 0.0, W_wave = 0.0;
        double W_mudB_E = 0.0, W_mudB_bg = 0.0;
        double min_kb = 1e6;
        int exited = 0;

        double dE_mid = 0.0, lnmu_E_mid = 0.0, lnmu_bg_mid = 0.0;
        bool recorded_mid = false;

        for (int st = 0; st < nsteps; ++st) {
            Vec3 r_mid = r + (0.5 * dt) * v;
            double t_mid = t + 0.5 * dt;
            bool do_diag = (dstride == 1) || ((st % dstride) == 0);
            FieldEval fm; F.eval(r_mid, t_mid, fm, do_diag, include_waves);

            double h = 0.5 * dt;
            Vec3 vm = v + h * fm.E;
            Vec3 tv = h * fm.B;
            Vec3 sv = (2.0 / (1.0 + norm2(tv))) * tv;
            Vec3 v_new = vm + cross(vm + cross(vm, tv), sv) + h * fm.E;
            Vec3 v_mid = 0.5 * (v + v_new);

            W_tot += dot(fm.E, v_mid) * dt;
            W_wave += dot(fm.E - fm.E0, v_mid) * dt;

            if (do_diag) {
                double Bm = std::sqrt(std::max(norm2(fm.B), 1e-24));
                double invB = 1.0 / Bm;
                Vec3 bh = fm.B * invB;
                double Bm_reg2 = Bm * Bm + 0.0225;
                double Bm_reg = std::sqrt(Bm_reg2);
                Vec3 vEm_tot = cross(fm.E, fm.B) * (1.0 / Bm_reg2);
                Vec3 vEm_bg  = cross(fm.E0, fm.B) * (1.0 / Bm_reg2);
                double vpm = dot(v_mid, bh);
                Vec3 wm_E  = v_mid - vpm * bh - vEm_tot;
                Vec3 wm_bg = v_mid - vpm * bh - vEm_bg;
                double mum_E  = 0.5 * norm2(wm_E) / Bm_reg;
                double mum_bg = 0.5 * norm2(wm_bg) / Bm_reg;

                Vec3 gradBmag = {
                    fm.gradB.m[0][0]*bh.x + fm.gradB.m[0][1]*bh.y + fm.gradB.m[0][2]*bh.z,
                    fm.gradB.m[1][0]*bh.x + fm.gradB.m[1][1]*bh.y + fm.gradB.m[1][2]*bh.z,
                    fm.gradB.m[2][0]*bh.x + fm.gradB.m[2][1]*bh.y + fm.gradB.m[2][2]*bh.z
                };
                double dBmag_dt = dot(bh, fm.dBdt);
                double dBreg_dt = (Bm / Bm_reg) * (dBmag_dt + dot(v_mid, gradBmag));
                W_mudB_E  += mum_E  * dBreg_dt * dt_diag;
                W_mudB_bg += mum_bg * dBreg_dt * dt_diag;

                // Track background-sheet curvature adiabaticity kappa_B
                if (P.field_type != "uniform") {
                    FieldEval fbg; F.eval(r_mid, t_mid, fbg, true, false);
                    double Bbg = std::sqrt(std::max(norm2(fbg.B), 1e-24));
                    Vec3 bbg = fbg.B * (1.0 / Bbg);
                    Vec3 bg_gradB = {
                        bbg.x*fbg.gradB.m[0][0] + bbg.y*fbg.gradB.m[1][0] + bbg.z*fbg.gradB.m[2][0],
                        bbg.x*fbg.gradB.m[0][1] + bbg.y*fbg.gradB.m[1][1] + bbg.z*fbg.gradB.m[2][1],
                        bbg.x*fbg.gradB.m[0][2] + bbg.y*fbg.gradB.m[1][2] + bbg.z*fbg.gradB.m[2][2]
                    };
                    Vec3 kap = (bg_gradB - bbg * dot(bbg, bg_gradB)) * (1.0 / Bbg);
                    double kmag = norm(kap);
                    double rho_bg = norm(wm_bg) / std::sqrt(Bbg*Bbg + 0.0225);
                    if (kmag > 1e-12 && rho_bg > 1e-12) {
                        min_kb = std::min(min_kb, std::sqrt(1.0 / (kmag * rho_bg)));
                    }
                }
            }

            v = v_new;
            r = r_mid + (0.5 * dt) * v;
            t += dt;

            if (st + 1 == mid_step) {
                FieldEval fp; F.eval(r, t, fp, false, include_waves);
                double Bp = std::sqrt(std::max(norm2(fp.B), 1e-24));
                Vec3 bp = fp.B * (1.0 / Bp);
                double Bp_reg2 = Bp * Bp + 0.0225;
                double Bp_reg = std::sqrt(Bp_reg2);
                Vec3 vEp_tot = cross(fp.E, fp.B) * (1.0 / Bp_reg2);
                Vec3 vEp_bg  = cross(fp.E0, fp.B) * (1.0 / Bp_reg2);
                double vpp = dot(v, bp);
                Vec3 wp_E  = v - vpp * bp - vEp_tot;
                Vec3 wp_bg = v - vpp * bp - vEp_bg;
                double mup_E  = std::max(0.5 * norm2(wp_E) / Bp_reg, 1e-18 * T0);
                double mup_bg = std::max(0.5 * norm2(wp_bg) / Bp_reg, 1e-18 * T0);
                dE_mid = 0.5 * norm2(v) - E_init;
                lnmu_E_mid  = std::log(mup_E  / mu0_E);
                lnmu_bg_mid = std::log(mup_bg / mu0_bg);
                recorded_mid = true;
            }

            if (P.allow_exit && (std::abs(r.x) >= P.L_x || std::abs(r.z) >= 8.0)) {
                exited = 1;
                break;
            }
        }

        FieldEval ff; F.eval(r, t, ff, false, include_waves);
        double Bf = std::sqrt(std::max(norm2(ff.B), 1e-24));
        Vec3 bf = ff.B * (1.0 / Bf);
        double Bf_reg2 = Bf * Bf + 0.0225;
        double Bf_reg = std::sqrt(Bf_reg2);
        Vec3 vEf_tot = cross(ff.E, ff.B) * (1.0 / Bf_reg2);
        Vec3 vEf_bg  = cross(ff.E0, ff.B) * (1.0 / Bf_reg2);
        double vpf = dot(v, bf);
        Vec3 wf_E  = v - vpf * bf - vEf_tot;
        Vec3 wf_bg = v - vpf * bf - vEf_bg;
        double muf_E  = std::max(0.5 * norm2(wf_E) / Bf_reg, 1e-18 * T0);
        double muf_bg = std::max(0.5 * norm2(wf_bg) / Bf_reg, 1e-18 * T0);
        double E_fin = 0.5 * norm2(v);

        ParticleOut po{};
        po.dE_fin = E_fin - E_init;
        po.lnmu_E_fin  = std::log(muf_E  / mu0_E);
        po.lnmu_bg_fin = std::log(muf_bg / mu0_bg);
        po.dE_mid      = recorded_mid ? dE_mid      : po.dE_fin;
        po.lnmu_E_mid  = recorded_mid ? lnmu_E_mid  : po.lnmu_E_fin;
        po.lnmu_bg_mid = recorded_mid ? lnmu_bg_mid : po.lnmu_bg_fin;
        po.Wmu_E_fin   = (0.5 * norm2(wf_E)  - Eperp0_E)  - W_mudB_E;
        po.Wmu_bg_fin  = (0.5 * norm2(wf_bg) - Eperp0_bg) - W_mudB_bg;
        po.W_wave_fin  = W_wave;
        po.min_kappa_B = min_kb;
        po.max_err     = std::abs(po.dE_fin - W_tot);
        po.exited      = exited;
        out[i] = po;
    }
}

int main(int argc, char** argv) {
    DiagParams P;
    int run_paired_laminar = 1;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto nd = [&]() -> double { return (i + 1 < argc) ? std::atof(argv[++i]) : 0.0; };
        auto ni = [&]() -> int { return (i + 1 < argc) ? std::atoi(argv[++i]) : 0; };
        if (a == "--field_type" && i + 1 < argc) P.field_type = argv[++i];
        else if (a == "--b_g") P.b_g = nd();
        else if (a == "--E_rec") P.E_rec = nd();
        else if (a == "--L_x") P.L_x = nd();
        else if (a == "--turb_scale") P.turb_scale = nd();
        else if (a == "--band_mask") P.band_mask = ni();
        else if (a == "--N_k") P.N_k = ni();
        else if (a == "--N_p") P.N_p = ni();
        else if (a == "--dt_omega") P.dt_omega = nd();
        else if (a == "--T_max") P.T_max = nd();
        else if (a == "--T_ramp") P.T_ramp = nd();
        else if (a == "--allow_exit") P.allow_exit = ni();
        else if (a == "--omega_cap") P.omega_cap = nd();
        else if (a == "--w_lo") P.w_lo_override = nd();
        else if (a == "--w_hi") P.w_hi_override = nd();
        else if (a == "--diag_stride") P.diag_stride = ni();
        else if (a == "--seed") P.seed = (uint64_t)std::strtoull(argv[++i], nullptr, 10);
        else if (a == "--paired_laminar") run_paired_laminar = ni();
    }

    double T0 = 0.5 * P.beta_i;
    double v_std = std::sqrt(T0);
    std::vector<Vec3> R0(P.N_p), V0(P.N_p);
    std::mt19937_64 rng_init(P.seed + 99991ULL);
    std::uniform_real_distribution<double> Ux0(0.2, 8.0), Uy0(-2.0, 2.0), Uz0(-2.5, 2.5);
    std::normal_distribution<double> N01(0.0, 1.0);

    for (int i = 0; i < P.N_p; ++i) {
        Vec3 r = {Ux0(rng_init), Uy0(rng_init), Uz0(rng_init)};
        Vec3 vE0 = {0.0, 0.0, 0.0};
        if (P.field_type != "uniform") {
            Vec3 B0v = {std::tanh(r.z / P.delta_cs), P.b_g, P.b_z0 * std::tanh(r.x / P.L_n)};
            Vec3 E0v = {0.0, P.E_rec, 0.0};
            vE0 = cross(E0v, B0v) * (1.0 / (norm2(B0v) + 0.04));
        }
        R0[i] = r;
        V0[i] = vE0 + Vec3{v_std * N01(rng_init), v_std * N01(rng_init), v_std * N01(rng_init)};
    }

    std::vector<ParticleOut> wave_out, lam_out;
    double wmin = 0.0, wmax = 0.0;
    int nmodes = 0;
    run_ensemble(P, true, R0, V0, wave_out, wmin, wmax, nmodes);

    double dummy1, dummy2; int dummy3;
    if (run_paired_laminar) {
        run_ensemble(P, false, R0, V0, lam_out, dummy1, dummy2, dummy3);
    }

    auto summarize = [&](const std::vector<ParticleOut>& arr) {
        int N = (int)arr.size();
        double dE_m=0, dE_f=0, lEm2=0, lEf2=0, lbm2=0, lbf2=0, WmE=0, Wmbg=0, Ww=0, maxe=0, ex=0;
        for (const auto& p : arr) {
            dE_m += p.dE_mid; dE_f += p.dE_fin;
            lEm2 += p.lnmu_E_mid * p.lnmu_E_mid; lEf2 += p.lnmu_E_fin * p.lnmu_E_fin;
            lbm2 += p.lnmu_bg_mid * p.lnmu_bg_mid; lbf2 += p.lnmu_bg_fin * p.lnmu_bg_fin;
            WmE += p.Wmu_E_fin; Wmbg += p.Wmu_bg_fin; Ww += p.W_wave_fin;
            maxe = std::max(maxe, p.max_err);
            ex += p.exited;
        }
        double inv = 1.0 / N;
        std::cout << std::setprecision(8)
                  << "{\"mean_dE_mid\": " << dE_m * inv
                  << ", \"mean_dE_fin\": " << dE_f * inv
                  << ", \"rms_lnmu_E_mid\": " << std::sqrt(lEm2 * inv)
                  << ", \"rms_lnmu_E_fin\": " << std::sqrt(lEf2 * inv)
                  << ", \"rms_lnmu_bg_mid\": " << std::sqrt(lbm2 * inv)
                  << ", \"rms_lnmu_bg_fin\": " << std::sqrt(lbf2 * inv)
                  << ", \"W_mu_E\": " << WmE * inv
                  << ", \"W_mu_bg\": " << Wmbg * inv
                  << ", \"W_wave\": " << Ww * inv
                  << ", \"frac_exited\": " << ex * inv
                  << ", \"max_E_id_err\": " << maxe << "}";
    };

    std::cout << "{\n  \"params\": {\"field_type\": \"" << P.field_type << "\", \"b_g\": " << P.b_g
              << ", \"E_rec\": " << P.E_rec << ", \"turb_scale\": " << P.turb_scale
              << ", \"band_mask\": " << P.band_mask << ", \"N_k\": " << P.N_k
              << ", \"N_modes_active\": " << nmodes
              << ", \"w_min\": " << std::setprecision(6) << wmin << ", \"w_max\": " << wmax
              << ", \"N_p\": " << P.N_p << ", \"dt_omega\": " << P.dt_omega
              << ", \"T_max\": " << P.T_max << ", \"T_ramp\": " << P.T_ramp
              << ", \"allow_exit\": " << P.allow_exit << ", \"seed\": " << P.seed << "},\n";
    std::cout << "  \"wave\": "; summarize(wave_out);
    if (run_paired_laminar) {
        std::cout << ",\n  \"laminar\": "; summarize(lam_out);
        // Paired particle-by-particle difference diagnostics (overall & split by min kappa_B > 2 vs <= 2)
        double ddE_all2 = 0, dln_bg_all2 = 0;
        double ddE_ad2 = 0, dln_bg_ad2 = 0; int n_ad = 0;
        double ddE_ch2 = 0, dln_bg_ch2 = 0; int n_ch = 0;
        for (int i = 0; i < P.N_p; ++i) {
            double ddE = wave_out[i].dE_fin - lam_out[i].dE_fin;
            double dln = wave_out[i].lnmu_bg_fin - lam_out[i].lnmu_bg_fin;
            ddE_all2 += ddE * ddE;
            dln_bg_all2 += dln * dln;
            if (lam_out[i].min_kappa_B > 2.0) {
                ddE_ad2 += ddE * ddE; dln_bg_ad2 += dln * dln; n_ad++;
            } else {
                ddE_ch2 += ddE * ddE; dln_bg_ch2 += dln * dln; n_ch++;
            }
        }
        std::cout << ",\n  \"paired_diff\": {\"rms_ddE_all\": " << std::sqrt(ddE_all2 / P.N_p)
                  << ", \"rms_dlnmu_bg_all\": " << std::sqrt(dln_bg_all2 / P.N_p)
                  << ", \"n_adiabatic_kb_gt2\": " << n_ad
                  << ", \"rms_ddE_kb_gt2\": " << (n_ad > 0 ? std::sqrt(ddE_ad2 / n_ad) : 0.0)
                  << ", \"rms_dlnmu_bg_kb_gt2\": " << (n_ad > 0 ? std::sqrt(dln_bg_ad2 / n_ad) : 0.0)
                  << ", \"n_chaotic_kb_le2\": " << n_ch
                  << ", \"rms_ddE_kb_le2\": " << (n_ch > 0 ? std::sqrt(ddE_ch2 / n_ch) : 0.0)
                  << ", \"rms_dlnmu_bg_kb_le2\": " << (n_ch > 0 ? std::sqrt(dln_bg_ch2 / n_ch) : 0.0) << "}";
    }
    std::cout << "\n}\n";
    return 0;
}
