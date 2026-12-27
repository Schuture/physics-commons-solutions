// sim_reconnection.cpp
// Exact 3D Full-Orbit Boris & Symplectic Littlejohn Guiding-Center (GC)
// Test-Particle Solver for PC-006659:
//   - Benchmark A (bench_mallet): Mallet et al. (2025/2026) single-wavepacket
//     mu-breaking & resonant carrier-frequency generalization.
//   - Benchmark B (bench_bz): Buchner-Zelenyi (1989) curved Harris sheet
//     kappa_B mu-breaking threshold & adiabatic limit.
//   - Benchmark C (bench_conservation): Machine-precision energy identity,
//     div(B)=0, Faraday's law, W_mu -> 0, and Boris vs GC convergence in
//     the adiabatic limit.
//   - Production (run): 3D magnetotail X-line-to-outflow reconnection +
//     Maxwell-consistent 4-band broadband turbulence (calibrated to MMS) for
//     protons and electrons (at physical m_i/m_e = 1836 or arbitrary ratio),
//     computing exact trajectory work decomposition, band-resolved mu-breaking,
//     and spatial energy partition (bulk / thermal / nonthermal) vs distance
//     |x|/d_i from the X-line for BOTH Full-Orbit Boris and Adiabatic GC.
//
// Build: g++ -O3 -march=native -std=c++17 -fopenmp submission/PC-006659/sim_reconnection.cpp -o ./.tmp/PC-006659/sim_reconnection
// Run with OMP_NUM_THREADS=3.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <sstream>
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
    // m[i][j] = d_i B_j
    double m[3][3];
    inline void zero() { std::memset(m, 0, sizeof(m)); }
};

struct Mode {
    Vec3 k;
    double omega;
    double phase;
    Vec3 A;      // vector potential amplitude (k . A = 0)
    Vec3 b;      // k x A
    Vec3 zXA;    // z_hat x A (for envelope curl term)
    double Phi;  // electrostatic potential amplitude
    int band;    // 0..3
};

struct SimParams {
    std::string mode = "run";
    std::string species = "proton"; // "proton" or "electron"
    double mass_ratio = 1836.15;    // m_i / m_e for electrons
    double beta_i = 0.20;
    double beta_e = 0.05;
    double b_g = 0.10;              // guide field B_g / B_0
    double b_z0 = 0.15;             // exhaust normal field B_z0 / B_0
    double b_hall = 0.15;           // quadrupole Hall B_y amplitude
    double phi_hall = 0.0;          // optional Hall electrostatic potential
    double delta_cs = 1.0;          // Harris sheet half-thickness / d_i
    double L_n = 4.0;               // X-line B_z ramp scale / d_i
    double E_rec = 0.10;            // reconnection electric field E_y / (v_A B_0)
    double L_x = 40.0;              // half-box length in x / d_i
    double w_turb = 4.0;            // turbulent envelope half-width in z / d_i
    double turb_scale = 1.0;        // overall multiplier on MMS turbulence amplitude
    int band_mask = 15;             // bitmask: 1=B1(MHD), 2=B2(IonKin), 4=B3(LH/Whist), 8=B4(ElecKin)
    int field_mode = 0;             // 0=EM+ES, 1=EM_only (Phi=0), 2=ES_only (A=0), 3=no_Epar (project out E_par)
    int N_k = 128;                  // total spectral modes
    int N_p = 32000;                // particle count
    double dt_omega = 0.01;         // Omega_s0 * dt
    double T_max = 40.0;            // max integration time in Omega_ci^{-1}
    uint64_t seed = 42;
    int run_gc = 1;                 // 1 = run paired adiabatic GC ensemble as well
    int diag_stride = 1;            // compute gradB diagnostics every diag_stride steps (Boris orbit is ALWAYS exact!)
    // Calibrated band RMS amplitudes (cross-event median plasma-frame MMS from mms_calibration.json)
    // Order: Band 0 (MHD), Band 1 (IonKin), Band 2 (LH/Whist), Band 3 (ElecKin)
    double dB_band[4] = {0.541, 0.165, 0.0053, 0.00043};
    double dE_perp_band[4] = {0.414, 0.564, 0.349, 0.0185};
    double dE_par_band[4] = {0.033, 0.100, 0.111, 0.0256};
    // Max frequency cap (in Omega_ci) to prevent temporal aliasing when dt is large (0 = auto 0.35/dt)
    double omega_cap = 0.0;
};

struct FieldEval {
    Vec3 B, E, E0, dBdt;
    Mat3 gradB;
    Vec3 dE_band[4];
};

struct ReconnectionField {
    SimParams P;
    std::vector<Mode> modes;
    double qm; // q/m in normalized units (+1 for proton, -mass_ratio for electron)
    double mass; // m/m_i (1 for proton, 1/mass_ratio for electron)
    double q;    // +1 or -1

    void init(const SimParams& params) {
        P = params;
        if (P.species == "electron") {
            q = -1.0;
            mass = 1.0 / P.mass_ratio;
            qm = -P.mass_ratio;
        } else {
            q = +1.0;
            mass = 1.0;
            qm = +1.0;
        }
        modes.clear();
        if (P.turb_scale <= 0.0 || P.band_mask == 0 || P.N_k <= 0) return;

        // Determine active bands
        std::vector<int> active_bands;
        for (int b = 0; b < 4; ++b) {
            if (P.band_mask & (1 << b)) active_bands.push_back(b);
        }
        if (active_bands.empty()) return;

        // Band frequency and wavenumber ranges in ion units (d_i, Omega_ci)
        double omega_lh = std::sqrt(P.mass_ratio);
        double omega_ce = P.mass_ratio;
        double w_lo[4] = {0.08, 1.0, omega_lh, omega_ce};
        double w_hi[4] = {1.0, omega_lh, omega_ce, 2.0 * omega_ce};
        double k_lo[4] = {0.18, 0.8, 10.0, 45.0};
        double k_hi[4] = {1.20, 10.0, 45.0, 140.0};
        // Spectral power slopes matching empirical MMS mms_calibration.json
        double alpha_B[4] = {1.7, 2.8, 2.8, 3.0};
        double alpha_E[4] = {1.1, 1.0, 2.8, 2.8};

        double dt_phys = P.dt_omega / std::abs(qm);
        double w_nyq_safe = (P.omega_cap > 0.0) ? P.omega_cap : (0.35 / dt_phys);

        std::mt19937_64 rng(P.seed);
        std::uniform_real_distribution<double> U01(0.0, 1.0);
        std::uniform_real_distribution<double> U2pi(0.0, 2.0 * PI);

        int n_per_band = std::max(1, P.N_k / (int)active_bands.size());

        for (int b : active_bands) {
            double wh = std::min(w_hi[b], w_nyq_safe);
            double wl = w_lo[b];
            if (wh <= wl * 1.02) continue; // band above Nyquist-safe cap for this dt

            // Allocate modes log-uniformly across the band
            std::vector<Mode> bmodes;
            bmodes.reserve(n_per_band);
            double sum_B2 = 0.0, sum_Eem_perp2 = 0.0, sum_Ees_perp2 = 0.0, sum_Ees_par2 = 0.0;

            // Reference field direction in exhaust is predominantly x-z; take oblique 3D wavevectors
            for (int m = 0; m < n_per_band; ++m) {
                double u = (m + 0.5 + 0.4 * (U01(rng) - 0.5)) / n_per_band;
                u = std::clamp(u, 0.01, 0.99);
                double kmag = k_lo[b] * std::pow(k_hi[b] / k_lo[b], u);
                double om = wl * std::pow(wh / wl, u);
                // Add +/- propagation direction randomly
                double sgn_w = (U01(rng) < 0.5) ? 1.0 : -1.0;

                // Oblique 3D wavevector matching empirical MMS dE_par / dE_perp anisotropy per band:
                // Empirical cross-event MMS medians: Band I: 0.079, Band II: 0.178, Band III: 0.318, Band IV: 1.38
                // Since mean(|cos_th|^2) / mean(sin_th^2) sets E_es_par^2 / E_es_perp^2, set tan_alpha = k_par/k_perp
                const double kpar_kperp[4] = {0.079, 0.178, 0.318, 1.38};
                double phi_k = U2pi(rng);
                double sgn_kx = (U01(rng) < 0.5) ? 1.0 : -1.0;
                double r_ob = kpar_kperp[b] * (0.5 + U01(rng)); // mean = kpar_kperp[b]
                double cos_th = sgn_kx * r_ob / std::sqrt(1.0 + r_ob * r_ob);
                double sin_th = 1.0 / std::sqrt(1.0 + r_ob * r_ob);
                // x is mean reconnecting direction, (y, z) transverse
                Vec3 kvec = {kmag * cos_th, kmag * sin_th * std::cos(phi_k), kmag * sin_th * std::sin(phi_k)};

                // Construct transverse unit polarization e1, e2 perpendicular to k
                // For Alfvénic/KAW modes (Bands 0-1), polarize A primarily along x (shear B_perp) or oblique;
                // choose transverse polarization so E_em_par stays consistent with small k_par/k_perp
                Vec3 ref = (std::abs(kvec.x) < 0.8 * kmag) ? Vec3{1, 0, 0} : Vec3{0, 1, 0};
                Vec3 e1 = cross(kvec, ref);
                e1 = e1 * (1.0 / norm(e1)); // e1.x == 0 (purely perpendicular to x -> zero inductive E_x!)
                Vec3 e2 = cross(kvec, e1);
                e2 = e2 * (1.0 / norm(e2));
                // Weight e1 strongly in Bands 0-1 so inductive E_par matches MMS small E_par/E_perp
                double mix2 = (b <= 1) ? (kpar_kperp[b] * (2.0 * U01(rng) - 1.0)) : std::sin(U2pi(rng));
                double mix1 = std::sqrt(std::max(0.0, 1.0 - mix2 * mix2)) * ((U01(rng) < 0.5) ? 1.0 : -1.0);
                Vec3 pol = mix1 * e1 + mix2 * e2;

                // Raw spectral weight for A_m (so |b_m| = k |A_m| ~ k^{-(alpha_B-1)/2})
                double wB = std::pow(kmag / k_lo[b], -0.5 * (alpha_B[b] - 1.0));
                double A_amp = wB / kmag;
                Vec3 Avec = pol * A_amp;
                Vec3 bvec = cross(kvec, Avec); // |bvec| = k |Avec| = wB

                // Electrostatic potential weight (so |E_es| = k |Phi| ~ k^{-(alpha_E-1)/2})
                double wE = std::pow(kmag / k_lo[b], -0.5 * (alpha_E[b] - 1.0));
                double Phi_amp = wE / kmag;

                Mode md;
                md.k = kvec;
                md.omega = sgn_w * om;
                md.phase = U2pi(rng);
                md.A = Avec;
                md.b = bvec;
                md.zXA = cross(Vec3{0, 0, 1}, Avec);
                md.Phi = Phi_amp;
                md.band = b;
                bmodes.push_back(md);

                sum_B2 += 0.5 * norm2(bvec);
                // Mean-square E_em = 0.5 * omega^2 * |A|^2
                Vec3 Eem = Avec * om;
                sum_Eem_perp2 += 0.5 * (Eem.y*Eem.y + Eem.z*Eem.z);
                Vec3 Ees = kvec * Phi_amp;
                sum_Ees_perp2 += 0.5 * (Ees.y*Ees.y + Ees.z*Ees.z);
                sum_Ees_par2 += 0.5 * (Ees.x*Ees.x);
            }

            // Normalize A_m to hit target dB_band[b] * turb_scale (unless ES-only)
            double target_dB = (P.field_mode == 2) ? 0.0 : (P.dB_band[b] * P.turb_scale);
            double scale_A = (sum_B2 > 0.0) ? (target_dB / std::sqrt(sum_B2)) : 0.0;
            // Compute resulting inductive E_em_perp RMS
            double Eem_rms = scale_A * std::sqrt(sum_Eem_perp2);
            // Target electrostatic E_perp makes up the excess above inductive E_em (matching MMS dE/dB >> vA!)
            double target_dE_tot = (P.field_mode == 1) ? 0.0 : (P.dE_perp_band[b] * P.turb_scale);
            double rem_E2 = std::max(0.0, target_dE_tot * target_dE_tot - Eem_rms * Eem_rms);
            double scale_Phi = (sum_Ees_perp2 > 0.0 && P.field_mode != 1) ? std::sqrt(rem_E2 / sum_Ees_perp2) : 0.0;

            for (auto& md : bmodes) {
                md.A = md.A * scale_A;
                md.b = md.b * scale_A;
                md.zXA = md.zXA * scale_A;
                md.Phi *= scale_Phi;
                modes.push_back(md);
            }
        }
    }

    inline void eval(const Vec3& r, double t, FieldEval& F, bool need_grad = true) const {
        // 1. Background reconnection field B0, E0 (exact div B0 = 0, curl E0 = 0)
        double uz = r.z / P.delta_cs;
        double thz = std::tanh(uz);
        double sechz2 = 1.0 / (std::cosh(uz) * std::cosh(uz));

        double ux = r.x / P.L_n;
        double thx = std::tanh(ux);
        double sechx2 = 1.0 / (std::cosh(ux) * std::cosh(ux));

        double L_H = P.L_n;
        double d_H = P.delta_cs;
        double uxH = r.x / L_H;
        double uzH = r.z / d_H;
        double thxH = std::tanh(uxH);
        double sechxH2 = 1.0 / (std::cosh(uxH) * std::cosh(uxH));
        double thzH = std::tanh(uzH);
        double sechzH2 = 1.0 / (std::cosh(uzH) * std::cosh(uzH));

        double Bx0 = thz;
        double By0 = P.b_g + 2.0 * P.b_hall * thxH * uzH * sechzH2;
        double Bz0 = P.b_z0 * thx;

        F.B = {Bx0, By0, Bz0};
        double Ez0 = 0.0;
        if (P.phi_hall != 0.0) {
            Ez0 = -(2.0 * P.phi_hall / P.delta_cs) * sechz2 * thz;
        }
        F.E0 = {0.0, P.E_rec, Ez0};
        F.E = F.E0;
        F.dBdt = {0.0, 0.0, 0.0};
        for (int b = 0; b < 4; ++b) F.dE_band[b] = {0.0, 0.0, 0.0};

        if (need_grad) {
            F.gradB.zero();
            // gradB.m[i][j] = d_i B_j
            F.gradB.m[2][0] = sechz2 / P.delta_cs; // d_z B_x
            F.gradB.m[0][2] = (P.b_z0 / P.L_n) * sechx2; // d_x B_z
            if (P.b_hall != 0.0) {
                F.gradB.m[0][1] = (2.0 * P.b_hall / L_H) * sechxH2 * uzH * sechzH2;
                F.gradB.m[2][1] = (2.0 * P.b_hall / d_H) * thxH * (1.0 - 2.0 * uzH * thzH) * sechzH2;
            }
        }

        // 2. Turbulent modes with smooth Gaussian z-envelope w(z) = exp(-z^2 / (2 w_turb^2))
        // Exact Maxwell consistency: dB = curl(w dA), dE_em = -d_t(w dA), dE_es = -grad(w dPhi)
        if (!modes.empty()) {
            double inv_w2 = 1.0 / (P.w_turb * P.w_turb);
            double z_over_w2 = r.z * inv_w2;
            double w = std::exp(-0.5 * r.z * z_over_w2);
            double wp = -z_over_w2 * w;
            double wpp = (z_over_w2 * z_over_w2 - inv_w2) * w;

            for (const auto& md : modes) {
                double th = md.k.x*r.x + md.k.y*r.y + md.k.z*r.z - md.omega*t + md.phase;
                double s, c;
                ::sincos(th, &s, &c);

                // dB = w * b * c + wp * (zXA) * s
                F.B.x += w * md.b.x * c + wp * md.zXA.x * s;
                F.B.y += w * md.b.y * c + wp * md.zXA.y * s;
                F.B.z += w * md.b.z * c; // zXA.z == 0

                // dE = w * omega * A * c + w * Phi * k * s - wp * Phi * c * z_hat
                Vec3 dE_m = {
                    w * (md.omega * md.A.x * c + md.Phi * md.k.x * s),
                    w * (md.omega * md.A.y * c + md.Phi * md.k.y * s),
                    w * (md.omega * md.A.z * c + md.Phi * md.k.z * s) - wp * md.Phi * c
                };
                F.dE_band[md.band] += dE_m;
                F.E += dE_m;

                if (need_grad) {
                    // dBdt = w * omega * b * s - wp * omega * (zXA) * c
                    F.dBdt.x += (w * md.b.x * s - wp * md.zXA.x * c) * md.omega;
                    F.dBdt.y += (w * md.b.y * s - wp * md.zXA.y * c) * md.omega;
                    F.dBdt.z += (w * md.b.z * s) * md.omega;

                    double kx = md.k.x, ky = md.k.y, kz = md.k.z;
                    double ws = -w * s;
                    double wpc = wp * c;
                    F.gradB.m[0][0] += kx * (ws * md.b.x + wpc * md.zXA.x);
                    F.gradB.m[0][1] += kx * (ws * md.b.y + wpc * md.zXA.y);
                    F.gradB.m[0][2] += kx * (ws * md.b.z);

                    F.gradB.m[1][0] += ky * (ws * md.b.x + wpc * md.zXA.x);
                    F.gradB.m[1][1] += ky * (ws * md.b.y + wpc * md.zXA.y);
                    F.gradB.m[1][2] += ky * (ws * md.b.z);

                    F.gradB.m[2][0] += (wp * c + ws * kz) * md.b.x + (wpp * s + wpc * kz) * md.zXA.x;
                    F.gradB.m[2][1] += (wp * c + ws * kz) * md.b.y + (wpp * s + wpc * kz) * md.zXA.y;
                    F.gradB.m[2][2] += (wp * c + ws * kz) * md.b.z;
                }
            }
            if (P.field_mode == 3) {
                // Component ablation: project out turbulent E_par along local B
                double B2 = norm2(F.B);
                if (B2 > 1e-18) {
                    Vec3 bhat = F.B * (1.0 / std::sqrt(B2));
                    Vec3 dE_tot = F.E - F.E0;
                    double dE_par = dot(dE_tot, bhat);
                    F.E = F.E - dE_par * bhat;
                    for (int b = 0; b < 4; ++b) {
                        double ep = dot(F.dE_band[b], bhat);
                        F.dE_band[b] = F.dE_band[b] - ep * bhat;
                    }
                }
            }
        }
    }
};

// Compute derived local geometry quantities from (B, gradB, dBdt)
struct GeomLocal {
    double Bmag;
    Vec3 bhat;
    Vec3 gradBmag;
    Vec3 kappa;     // (b.grad)b
    Vec3 curlb;     // curl(bhat)
    double dBmag_dt;
    Vec3 dbhat_dt;
};

inline void compute_geom(const Vec3& B, const Mat3& gradB, const Vec3& dBdt, GeomLocal& G) {
    double B2 = norm2(B);
    G.Bmag = std::sqrt(std::max(B2, 1e-24));
    double invB = 1.0 / G.Bmag;
    G.bhat = B * invB;

    // grad(|B|)_i = sum_j (d_i B_j) * b_j
    G.gradBmag = {
        gradB.m[0][0]*G.bhat.x + gradB.m[0][1]*G.bhat.y + gradB.m[0][2]*G.bhat.z,
        gradB.m[1][0]*G.bhat.x + gradB.m[1][1]*G.bhat.y + gradB.m[1][2]*G.bhat.z,
        gradB.m[2][0]*G.bhat.x + gradB.m[2][1]*G.bhat.y + gradB.m[2][2]*G.bhat.z
    };

    // (b.grad)B_j = sum_i b_i * gradB[i][j]
    Vec3 b_gradB = {
        G.bhat.x*gradB.m[0][0] + G.bhat.y*gradB.m[1][0] + G.bhat.z*gradB.m[2][0],
        G.bhat.x*gradB.m[0][1] + G.bhat.y*gradB.m[1][1] + G.bhat.z*gradB.m[2][1],
        G.bhat.x*gradB.m[0][2] + G.bhat.y*gradB.m[1][2] + G.bhat.z*gradB.m[2][2]
    };
    double b_dot = dot(G.bhat, b_gradB);
    G.kappa = (b_gradB - G.bhat * b_dot) * invB;

    // curl(bhat) = curl(B)/B - (grad(B) x B)/B^2 = curl(B)/B + (bhat x gradBmag)/B
    Vec3 curlB = {
        gradB.m[1][2] - gradB.m[2][1],
        gradB.m[2][0] - gradB.m[0][2],
        gradB.m[0][1] - gradB.m[1][0]
    };
    G.curlb = (curlB + cross(G.bhat, G.gradBmag)) * invB;

    G.dBmag_dt = dot(G.bhat, dBdt);
    G.dbhat_dt = (dBdt - G.bhat * G.dBmag_dt) * invB;
}

// ============================================================================
// BENCHMARK A: Mallet et al. (2025/2026) single wavepacket + carrier frequency
// ============================================================================
void run_bench_mallet() {
    // Normalized single-particle units: q=1, m=1, B0=1, v_perp0=1 => Omega=1, rho=1.
    // Field: B = z_hat, E_y(y, t) = eps * cos(K*y - omega0*t) * g(eta*t)
    // Check 3 profiles: Lorentzian 1/(1+(eta*t)^2), Sech 1/cosh(eta*t), Gaussian exp(-(eta*t)^2/2)
    // Analytical first-order amplitude of Delta = (v_perp^2 - 1)/eps averaged over gyrophase:
    //   RMS(Delta) = sqrt(2) * (J_1(K)/K) * F_pulse(|1 - omega0|, eta)   [for omega0 in [0, 1]]
    //   Wait: check exact gyrophase average!
    //   Unperturbed orbit with arbitrary initial gyrophase phi0:
    //     y(t) = sin(t + phi0) - sin(phi0) (take guiding center at y_gc = 0 => y = sin(t + phi0), vy = cos(t + phi0))
    //   Delta = 2 * int_{-inf}^{inf} cos(t + phi0) * cos(K sin(t + phi0) - omega0 t) * g(eta t) dt
    //   Using cos(K sin u) = J0(K) + 2 sum_{m>=1} J_{2m}(K) cos(2m u) and sin(K sin u) = 2 sum J_{2m+1} sin((2m+1)u):
    //   Near n=1 harmonic: cos(u) * exp(i K sin u) has n=+1 coeff (J0(K)+J2(K))/2 = J1(K)/K!
    //   With cos(K sin(t+phi0) - omega0 t) = Re[exp(i K sin(t+phi0) - i omega0 t)]:
    //   The n=+1 (co-rotating, detuning 1-omega0) term gives:
    //     Delta_{+1} = (J1(K)/K) * cos(phi0) * F_pulse(1 - omega0, eta)   [times 2 for both +1 and -1 when omega0=0!]
    //   Specifically for omega0 = 0 (pure standing/Mallet wavepacket):
    //     cos(K sin(t+phi0)) * cos(t+phi0) = (J1(K)/K)*2*cos(t+phi0)? Wait:
    //     Let's expand carefully:
    //     cos(u) * cos(K sin u) = cos(u) * [J0(K) + 2 J2(K) cos(2u) + ...]
    //       = [J0(K) + J2(K)] cos(u) + [J2(K) + J4(K)] cos(3u) + ...
    //       = (2 J1(K)/K) cos(u) + ... !
    //     Multiply by 2 (from d(v^2)/dt = 2 eps vy Ey):
    //       Delta = (4 J1(K)/K) * cos(phi0) * F_half(1, eta)  where F_half(nu, eta) = int_{-inf}^{inf} cos(nu t) g(eta t) dt !
    //     WAIT: check factor of 2!
    //       int cos(t + phi0) g(eta t) dt = cos(phi0) * int cos(t) g(eta t) dt = cos(phi0) * F(1, eta).
    //     So for omega0 = 0:
    //       Delta_max (at phi0=0) = (4 J1(K)/K) * F(1, eta)   (Wait: 2 * (2 J1/K) = 4 J1/K? Check:
    //         At K->0: J1(K)/K -> 1/2, so 2*(2*1/2) = 2. And at K=0: Ey = eps*g(eta t),
    //         Delta = 2 int cos(t+phi0) g(eta t) dt = 2 cos(phi0) F(1, eta)! YES! Because 4*(1/2) = 2!)
    //     And for omega0 > 0: cos(K sin(t+phi0) - omega0 t) = cos(K sin u) cos(omega0 t) + sin(K sin u) sin(omega0 t).
    //       cos(u) cos(K sin u) cos(omega0 t) -> (2 J1/K) * 0.5 * [cos((1-omega0)t + phi0) + cos((1+omega0)t + phi0)]
    //       cos(u) sin(K sin u) sin(omega0 t) -> 0 at n=1 (sin(K sin u) has odd harmonics -> cos(u)*sin(u) = 0.5 sin(2u), gives n=0,2!).
    //     So for general omega0:
    //       Delta_n1(phi0=0) = (2 J1(K)/K) * [F(1 - omega0, eta) + F(1 + omega0, eta)]!
    //     (Check omega0=0: 2 * (J1/K) * 2 F(1,eta) = (4 J1/K) F(1,eta). Matches!)
    //     And RMS over uniform gyrophase phi0 in [0, 2pi) is Delta_max / sqrt(2) (for pure n=1)!

    std::cout << "{\n  \"benchmark\": \"mallet_and_carrier\",\n  \"cases\": [\n";
    double eps = 1e-4;
    double dt = 0.005;
    int N_phi = 32;

    struct Case { const char* shape; double eta; double K; double omega0; };
    std::vector<Case> cases = {
        {"lorentzian", 0.15, 1.0, 0.0},
        {"lorentzian", 0.25, 1.0, 0.0},
        {"lorentzian", 0.40, 1.0, 0.0},
        {"lorentzian", 0.70, 1.0, 0.0},
        {"lorentzian", 0.25, 0.2, 0.0},
        {"lorentzian", 0.25, 1.841, 0.0},
        {"lorentzian", 0.25, 3.8317, 0.0}, // zero of J1(K)!
        {"sech",       0.25, 1.0, 0.0},
        {"sech",       0.50, 1.0, 0.0},
        {"gaussian",   0.35, 1.0, 0.0},
        {"gaussian",   0.60, 1.0, 0.0},
        // Resonant carrier frequency generalization (omega0 -> 1 lifts exponential cutoff!)
        {"lorentzian", 0.15, 1.0, 0.5},
        {"lorentzian", 0.15, 1.0, 0.85},
        {"lorentzian", 0.15, 1.0, 1.0},
    };

    auto F_pulse = [](const char* shape, double nu, double eta) -> double {
        double a = std::abs(nu);
        if (std::strcmp(shape, "lorentzian") == 0) return (PI / eta) * std::exp(-a / eta);
        if (std::strcmp(shape, "sech") == 0) return (PI / eta) / std::cosh(0.5 * PI * a / eta);
        return (std::sqrt(2.0 * PI) / eta) * std::exp(-0.5 * (a / eta) * (a / eta));
    };
    auto g_pulse = [](const char* shape, double s) -> double {
        if (std::strcmp(shape, "lorentzian") == 0) return 1.0 / (1.0 + s * s);
        if (std::strcmp(shape, "sech") == 0) return 1.0 / std::cosh(s);
        return std::exp(-0.5 * s * s);
    };

    for (size_t ci = 0; ci < cases.size(); ++ci) {
        const auto& C = cases[ci];
        double T_half = (std::strcmp(C.shape, "lorentzian") == 0) ? (120.0 / C.eta) : (18.0 / C.eta);
        int nsteps = (int)(2.0 * T_half / dt);
        double d2_sum = 0.0;
        double d_phi0 = 0.0;

        for (int ip = 0; ip < N_phi; ++ip) {
            double phi0 = 2.0 * PI * ip / N_phi;
            double t = -T_half;
            // Start on unperturbed orbit at t = -T_half:
            // x = -cos(t+phi0), y = sin(t+phi0), vx = sin(t+phi0), vy = cos(t+phi0)
            double u0 = t + phi0;
            double x = -std::cos(u0), y = std::sin(u0);
            double vx = std::sin(u0), vy = std::cos(u0);

            for (int st = 0; st < nsteps; ++st) {
                // Synchronized Boris step (Bz = 1, Ey = eps * cos(K*y_mid - omega0*t_mid) * g(eta*t_mid))
                double y_mid = y + 0.5 * dt * vy;
                double t_mid = t + 0.5 * dt;
                double Ey = eps * std::cos(C.K * y_mid - C.omega0 * t_mid) * g_pulse(C.shape, C.eta * t_mid);

                double vmx = vx;
                double vmy = vy + 0.5 * dt * Ey;
                double tz = 0.5 * dt;
                double sz = 2.0 * tz / (1.0 + tz * tz);
                double vpx = vmx + vmy * tz;
                double vpy = vmy - vmx * tz;
                double vplus_x = vmx + vpy * sz;
                double vplus_y = vmy - vpx * sz;
                vx = vplus_x;
                vy = vplus_y + 0.5 * dt * Ey;
                x += dt * vx; // exact midpoint update
                y = y_mid + 0.5 * dt * vy;
                t += dt;
            }
            double delta = (vx*vx + vy*vy - 1.0) / eps;
            d2_sum += delta * delta;
            if (ip == 0) d_phi0 = delta;
        }
        double rms_num = std::sqrt(d2_sum / N_phi);
        double j1_over_K = (C.K > 1e-8) ? (std::cyl_bessel_j(1, C.K) / C.K) : 0.5;
        // Exact analytical prediction including n=1 (and n=3 for large eta if needed; compute n=1 & n=3):
        double j3_over_K = (C.K > 1e-8) ? (3.0 * std::cyl_bessel_j(3, C.K) / C.K) : 0.0;
        double ana_n1 = 2.0 * j1_over_K * (F_pulse(C.shape, 1.0 - C.omega0, C.eta) + F_pulse(C.shape, 1.0 + C.omega0, C.eta));
        double ana_n3 = 2.0 * j3_over_K * (F_pulse(C.shape, 3.0 - C.omega0, C.eta) + F_pulse(C.shape, 3.0 + C.omega0, C.eta));
        double ana_rms = std::sqrt(0.5 * (ana_n1 * ana_n1 + ana_n3 * ana_n3));
        double rel_err = std::abs(rms_num - ana_rms) / std::max(ana_rms, 1e-8);

        std::cout << "    {\"shape\": \"" << C.shape << "\", \"eta\": " << C.eta
                  << ", \"K\": " << C.K << ", \"omega0\": " << C.omega0
                  << ", \"rms_boris\": " << std::setprecision(8) << rms_num
                  << ", \"rms_analytic\": " << ana_rms
                  << ", \"rel_err\": " << rel_err << "}"
                  << (ci + 1 < cases.size() ? "," : "") << "\n";
    }
    std::cout << "  ]\n}\n";
}

// ============================================================================
// BENCHMARK B: Buchner-Zelenyi curved Harris sheet (deltaB = 0, E = 0)
// ============================================================================
void run_bench_bz() {
    // B = (tanh(z), 0, b_n), E = 0, v0 = 1, q/m = 1, delta = 1.
    // At z = 0: R_c = b_n, rho = 1/b_n => kappa_B = sqrt(R_c / rho) = b_n / sqrt(v0) = b_n!
    // Wait: v0 = 1 => rho(z=0) = 1/b_n, R_c(z=0) = b_n => kappa_B = b_n!
    // Let particle start in lobe z0 = 5.0 (where B = sqrt(1 + b_n^2), strictly adiabatic),
    // pitch angle alpha0 = 45 deg directed toward z=0, cross z=0 once, and return to |z| >= 5.0.
    std::cout << "{\n  \"benchmark\": \"buchner_zelenyi\",\n  \"cases\": [\n";
    std::vector<double> kappas = {0.5, 0.8, 1.0, 1.3, 1.6, 2.0, 2.5, 3.0, 4.0, 5.0};
    int N_phi = 64;

    for (size_t ki = 0; ki < kappas.size(); ++ki) {
        double kb = kappas[ki];
        // Fix bn = 0.25, v0 = 1.0, vary sheet thickness delta = (kb / bn)^2:
        // At z=0: R_c = delta * bn, rho(z=0) = v0 / bn => kappa_B = sqrt(R_c / rho) = bn * sqrt(delta) = kb!
        double bn = 0.25;
        double delta = (kb / bn) * (kb / bn);
        double v0 = 1.0;
        double z_start = 4.0 * delta;
        double dt = 0.005;
        double dmu_sq_sum = 0.0;
        double max_dE_rel = 0.0;
        int n_crossed = 0;

        for (int ip = 0; ip < N_phi; ++ip) {
            double phi0 = 2.0 * PI * ip / N_phi;
            double z = z_start;
            double Bx = std::tanh(z / delta), Bz = bn;
            double B0mag = std::sqrt(Bx*Bx + Bz*Bz);
            Vec3 bhat = {Bx/B0mag, 0.0, Bz/B0mag};
            Vec3 e1 = {-Bz/B0mag, 0.0, Bx/B0mag};
            Vec3 e2 = {0.0, 1.0, 0.0};
            // Pitch angle 45 deg moving toward z=0
            double vpar0 = -v0 * std::cos(PI / 4.0);
            double vperp0 = v0 * std::sin(PI / 4.0);
            Vec3 r = {0.0, 0.0, z};
            Vec3 v = vpar0 * bhat + vperp0 * (std::cos(phi0) * e1 + std::sin(phi0) * e2);
            double mu0 = 0.5 * vperp0 * vperp0 / B0mag;
            double E0 = 0.5 * norm2(v);

            bool crossed = false;
            int max_steps = (int)(60.0 * z_start / (bn * v0 * dt));
            for (int st = 0; st < max_steps; ++st) {
                Vec3 r_mid = r + (0.5 * dt) * v;
                Vec3 B = {std::tanh(r_mid.z / delta), 0.0, bn};
                Vec3 tvec = (0.5 * dt) * B;
                Vec3 svec = (2.0 / (1.0 + norm2(tvec))) * tvec;
                Vec3 vp = v + cross(v, tvec);
                v = v + cross(vp, svec);
                r = r_mid + (0.5 * dt) * v;
                if (r.z < 0.0) crossed = true;
                if (crossed && std::abs(r.z) > z_start) break;
            }
            if (crossed) n_crossed++;
            double Bxf = std::tanh(r.z / delta), Bzf = bn;
            double Bf = std::sqrt(Bxf*Bxf + Bzf*Bzf);
            Vec3 bf = {Bxf/Bf, 0.0, Bzf/Bf};
            double vparf = dot(v, bf);
            double vperpf2 = std::max(0.0, norm2(v) - vparf*vparf);
            double muf = 0.5 * vperpf2 / Bf;
            double rel_dmu = (muf - mu0) / mu0;
            dmu_sq_sum += rel_dmu * rel_dmu;
            double Ef = 0.5 * norm2(v);
            max_dE_rel = std::max(max_dE_rel, std::abs(Ef - E0) / E0);
        }
        double rms_dmu = std::sqrt(dmu_sq_sum / N_phi);
        std::cout << "    {\"kappa_B\": " << kb << ", \"delta\": " << std::setprecision(6) << delta
                  << ", \"n_crossed\": " << n_crossed
                  << ", \"rms_dmu_over_mu\": " << std::setprecision(8) << rms_dmu
                  << ", \"max_dE_rel\": " << max_dE_rel << "}"
                  << (ki + 1 < kappas.size() ? "," : "") << "\n";
    }
    std::cout << "  ]\n}\n";
}

// ============================================================================
// BENCHMARK C: Maxwell consistency, Energy Identity, and Boris vs GC Adiabatic Limit
// ============================================================================
void run_bench_conservation(const SimParams& P_in) {
    ReconnectionField F;
    F.init(P_in);
    std::mt19937_64 rng(12345);
    std::uniform_real_distribution<double> Ux(-10.0, 10.0), Uz(-3.0, 3.0), Ut(0.0, 20.0);

    // 1. Check div(B) == 0 and curl(E) + dB/dt == 0 numerically via 4th-order finite diff
    double max_divB = 0.0, max_faraday = 0.0, max_gradB_err = 0.0;
    double h = 1e-5;
    for (int i = 0; i < 64; ++i) {
        Vec3 r = {Ux(rng), Ux(rng), Uz(rng)};
        double t = Ut(rng);
        FieldEval fc;
        F.eval(r, t, fc, true);
        double divB_ana = fc.gradB.m[0][0] + fc.gradB.m[1][1] + fc.gradB.m[2][2];
        max_divB = std::max(max_divB, std::abs(divB_ana));

        // Finite-diff curl(E) and grad(B) check
        FieldEval fxp, fxm, fyp, fym, fzp, fzm;
        F.eval({r.x+h, r.y, r.z}, t, fxp, false); F.eval({r.x-h, r.y, r.z}, t, fxm, false);
        F.eval({r.x, r.y+h, r.z}, t, fyp, false); F.eval({r.x, r.y-h, r.z}, t, fym, false);
        F.eval({r.x, r.y, r.z+h}, t, fzp, false); F.eval({r.x, r.y, r.z-h}, t, fzm, false);

        Vec3 curlE = {
            (fyp.E.z - fym.E.z)/(2*h) - (fzp.E.y - fzm.E.y)/(2*h),
            (fzp.E.x - fzm.E.x)/(2*h) - (fxp.E.z - fxm.E.z)/(2*h),
            (fxp.E.y - fxm.E.y)/(2*h) - (fyp.E.x - fym.E.x)/(2*h)
        };
        Vec3 far = curlE + fc.dBdt;
        max_faraday = std::max(max_faraday, norm(far));

        Vec3 dBdx = (fxp.B - fxm.B)*(0.5/h);
        Vec3 dBdy = (fyp.B - fym.B)*(0.5/h);
        Vec3 dBdz = (fzp.B - fzm.B)*(0.5/h);
        max_gradB_err = std::max(max_gradB_err, std::abs(dBdx.x - fc.gradB.m[0][0]));
        max_gradB_err = std::max(max_gradB_err, std::abs(dBdz.x - fc.gradB.m[2][0]));
        max_gradB_err = std::max(max_gradB_err, std::abs(dBdz.y - fc.gradB.m[2][1]));
        max_gradB_err = std::max(max_gradB_err, std::abs(dBdy.z - fc.gradB.m[1][2]));
    }

    // 2. Check Boris vs Littlejohn GC in strong guide-field adiabatic limit (b_g=2.0, turb=0, small v0=0.05)
    SimParams Pad = P_in;
    Pad.b_g = 2.0; Pad.b_hall = 0.0; Pad.phi_hall = 0.0; Pad.turb_scale = 0.0;
    Pad.species = "proton";
    ReconnectionField Fad;
    Fad.init(Pad);
    double dt = 0.005;
    int nsteps = 4000; // T = 20
    double max_energy_id_err = 0.0;
    double mean_Wmu = 0.0, mean_E_boris = 0.0, mean_E_gc = 0.0;
    int N_test = 64;

    for (int ip = 0; ip < N_test; ++ip) {
        double phi0 = 2.0 * PI * ip / N_test;
        Vec3 r = {5.0, 0.0, 1.5};
        FieldEval f0; Fad.eval(r, 0.0, f0, true);
        GeomLocal g0; compute_geom(f0.B, f0.gradB, f0.dBdt, g0);
        Vec3 vE0 = cross(f0.E, f0.B) * (1.0 / norm2(f0.B));
        Vec3 ref = (std::abs(g0.bhat.x) < 0.8) ? Vec3{1,0,0} : Vec3{0,1,0};
        Vec3 e1 = cross(g0.bhat, ref); e1 = e1 * (1.0 / norm(e1));
        Vec3 e2 = cross(g0.bhat, e1);
        double vpar0 = 0.05, wperp0 = 0.05;
        Vec3 v = vpar0 * g0.bhat + vE0 + wperp0 * (std::cos(phi0)*e1 + std::sin(phi0)*e2);
        double mu0 = 0.5 * wperp0 * wperp0 / g0.Bmag;
        double E_init = 0.5 * norm2(v);
        double W_tot = 0.0, W_int_mu_dB = 0.0;
        double t = 0.0;
        for (int st = 0; st < nsteps; ++st) {
            Vec3 r_mid = r + (0.5 * dt) * v;
            double t_mid = t + 0.5 * dt;
            FieldEval fm; Fad.eval(r_mid, t_mid, fm, true);
            Vec3 vm = v + (0.5 * dt) * fm.E;
            Vec3 tv = (0.5 * dt) * fm.B;
            Vec3 sv = (2.0 / (1.0 + norm2(tv))) * tv;
            Vec3 vp = vm + cross(vm, tv);
            Vec3 vplus = vm + cross(vp, sv);
            Vec3 v_new = vplus + (0.5 * dt) * fm.E;
            Vec3 v_mid = 0.5 * (v + v_new);
            W_tot += dot(fm.E, v_mid) * dt;

            GeomLocal gm; compute_geom(fm.B, fm.gradB, fm.dBdt, gm);
            Vec3 vEm = cross(fm.E, fm.B) * (1.0 / norm2(fm.B));
            double vparm = dot(v_mid, gm.bhat);
            Vec3 wm = v_mid - vparm * gm.bhat - vEm;
            double mum = 0.5 * norm2(wm) / gm.Bmag;
            W_int_mu_dB += mum * (gm.dBmag_dt + dot(v_mid, gm.gradBmag)) * dt;

            v = v_new;
            r = r_mid + (0.5 * dt) * v;
            t += dt;
        }
        double E_fin = 0.5 * norm2(v);
        max_energy_id_err = std::max(max_energy_id_err, std::abs((E_fin - E_init) - W_tot));
        FieldEval ff; Fad.eval(r, t, ff, true);
        GeomLocal gf; compute_geom(ff.B, ff.gradB, ff.dBdt, gf);
        Vec3 vEf = cross(ff.E, ff.B) * (1.0 / norm2(ff.B));
        double vparf = dot(v, gf.bhat);
        Vec3 wf = v - vparf * gf.bhat - vEf;
        double muf = 0.5 * norm2(wf) / gf.Bmag;
        double Wmu = (muf * gf.Bmag - mu0 * g0.Bmag) - W_int_mu_dB;
        mean_Wmu += Wmu / N_test;
        mean_E_boris += (0.5 * vparf * vparf + muf * gf.Bmag) / N_test;

        // Run single GC trajectory from same R0, vpar0, mu0 (only need ip==0 since gyrophase independent)
        if (ip == 0) {
            Vec3 R = {5.0, 0.0, 1.5};
            double vp_gc = vpar0;
            auto gc_rhs = [&](const Vec3& Rq, double vpq, double tq, Vec3& dR, double& dvp) {
                FieldEval fq; Fad.eval(Rq, tq, fq, true);
                GeomLocal gq; compute_geom(fq.B, fq.gradB, fq.dBdt, gq);
                Vec3 Bstar = fq.B + vpq * gq.curlb; // q/m = +1
                double Bpar_s = dot(gq.bhat, Bstar);
                if (std::abs(Bpar_s) < 0.05 * gq.Bmag) Bpar_s = (Bpar_s >= 0 ? 1.0 : -1.0) * 0.05 * gq.Bmag;
                Vec3 Estar = fq.E - vpq * gq.dbhat_dt;
                Vec3 f_eff = Estar - mu0 * gq.gradBmag;
                dR = (vpq * Bstar + cross(gq.bhat, mu0 * gq.gradBmag - Estar)) * (1.0 / Bpar_s);
                dvp = dot(Bstar, f_eff) / Bpar_s;
            };
            double tg = 0.0;
            for (int st = 0; st < nsteps; ++st) {
                Vec3 k1R, k2R, k3R, k4R; double k1v, k2v, k3v, k4v;
                gc_rhs(R, vp_gc, tg, k1R, k1v);
                gc_rhs(R + 0.5*dt*k1R, vp_gc + 0.5*dt*k1v, tg + 0.5*dt, k2R, k2v);
                gc_rhs(R + 0.5*dt*k2R, vp_gc + 0.5*dt*k2v, tg + 0.5*dt, k3R, k3v);
                gc_rhs(R + dt*k3R, vp_gc + dt*k3v, tg + dt, k4R, k4v);
                R += (dt/6.0)*(k1R + 2.0*k2R + 2.0*k3R + k4R);
                vp_gc += (dt/6.0)*(k1v + 2.0*k2v + 2.0*k3v + k4v);
                tg += dt;
            }
            FieldEval ffg; Fad.eval(R, tg, ffg, false);
            mean_E_gc = 0.5 * vp_gc * vp_gc + mu0 * norm(ffg.B);
        }
    }

    // 4. Low-frequency adiabatic MHD wave sloshing test (omega/Omega_i=0.05, dB=dE=0.541, T0=0.10):
    //    Verifies that total-vE_reg mu_E yields near-zero W_mu (free of adiabatic ExB sloshing!)
    double mhd_Wmu_vE = 0.0, mhd_rms_lnmu_vE = 0.0;
    {
        double w_mhd = 0.05, k_mhd = 0.05, amp_mhd = 0.541;
        double dt_m = 0.02; int nst_m = 4000; // T = 80 (4 wave periods)
        int N_m = 16;
        double vperp0 = std::sqrt(0.20); // T0 = 0.10
        for (int ip = 0; ip < N_m; ++ip) {
            double ph = 2.0 * PI * ip / N_m;
            Vec3 rm = {0.0, 0.0, 0.0};
            auto eval_mhd = [&](const Vec3& rq, double tq, Vec3& Bv, Vec3& Ev, double& Bmag, double& dBdt_lag, const Vec3& vq) {
                double th = k_mhd * rq.z - w_mhd * tq;
                double cs = std::cos(th), sn = std::sin(th);
                Bv = {amp_mhd * cs, 0.0, 1.0};
                Ev = {0.0, -amp_mhd * cs, 0.0}; // Faraday: dBx/dt = -(curl E)_x = +dEy/dz = +k*amp*sin(th) == w*amp*sin(th)!
                Bmag = norm(Bv);
                double dB_dt_e = (-amp_mhd * cs * amp_mhd * sn * (-w_mhd)) / Bmag;
                double dB_dz_e = (-amp_mhd * cs * amp_mhd * sn * k_mhd) / Bmag;
                dBdt_lag = dB_dt_e + vq.z * dB_dz_e;
            };
            Vec3 B0m, E0m; double Bmag0, dum;
            eval_mhd(rm, 0.0, B0m, E0m, Bmag0, dum, {0,0,0});
            Vec3 vE0m = cross(E0m, B0m) * (1.0 / (Bmag0 * Bmag0 + 0.0225));
            Vec3 bh0 = B0m * (1.0 / Bmag0);
            Vec3 e1 = cross(bh0, Vec3{0,1,0}); e1 = e1 * (1.0 / norm(e1));
            Vec3 e2 = cross(bh0, e1);
            Vec3 vm = vE0m + vperp0 * (std::cos(ph) * e1 + std::sin(ph) * e2);
            double B0r = std::sqrt(Bmag0 * Bmag0 + 0.0225);
            Vec3 w0m = vm - dot(vm, bh0) * bh0 - (vE0m - dot(vE0m, bh0) * bh0);
            double mu0m = 0.5 * norm2(w0m) / B0r;
            double Eperp0m = 0.5 * norm2(w0m);
            double W_mudB_m = 0.0, tm = 0.0;
            for (int st = 0; st < nst_m; ++st) {
                Vec3 r_mid = rm + (0.5 * dt_m) * vm;
                Vec3 Bm, Em; double Bmg, dBdtl;
                eval_mhd(r_mid, tm + 0.5 * dt_m, Bm, Em, Bmg, dBdtl, vm);
                double h = 0.5 * dt_m;
                Vec3 v_minus = vm + h * Em;
                Vec3 tv = h * Bm;
                Vec3 sv = (2.0 / (1.0 + norm2(tv))) * tv;
                Vec3 v_new = v_minus + cross(v_minus + cross(v_minus, tv), sv) + h * Em;
                Vec3 v_mid = 0.5 * (vm + v_new);
                eval_mhd(r_mid, tm + 0.5 * dt_m, Bm, Em, Bmg, dBdtl, v_mid);
                double Br = std::sqrt(Bmg * Bmg + 0.0225);
                Vec3 bh = Bm * (1.0 / Bmg);
                Vec3 vEm = cross(Em, Bm) * (1.0 / (Bmg * Bmg + 0.0225));
                Vec3 wm = v_mid - dot(v_mid, bh) * bh - (vEm - dot(vEm, bh) * bh);
                double mum = 0.5 * norm2(wm) / Br;
                W_mudB_m += mum * (Bmg / Br) * dBdtl * dt_m;
                vm = v_new; rm = r_mid + (0.5 * dt_m) * vm; tm += dt_m;
            }
            Vec3 Bfm, Efm; double Bmgf;
            eval_mhd(rm, tm, Bfm, Efm, Bmgf, dum, vm);
            double Bfr = std::sqrt(Bmgf * Bmgf + 0.0225);
            Vec3 bhf = Bfm * (1.0 / Bmgf);
            Vec3 vEfm = cross(Efm, Bfm) * (1.0 / (Bmgf * Bmgf + 0.0225));
            Vec3 wfm = vm - dot(vm, bhf) * bhf - (vEfm - dot(vEfm, bhf) * bhf);
            double mufm = 0.5 * norm2(wfm) / Bfr;
            mhd_Wmu_vE += ((0.5 * norm2(wfm) - Eperp0m) - W_mudB_m) / N_m;
            double lnr = std::log(std::max(mufm, 1e-18) / std::max(mu0m, 1e-18));
            mhd_rms_lnmu_vE += (lnr * lnr) / N_m;
        }
        mhd_rms_lnmu_vE = std::sqrt(mhd_rms_lnmu_vE);
    }

    std::cout << "{\n  \"benchmark\": \"conservation_and_adiabatic_limit\",\n"
              << "  \"max_divB\": " << std::setprecision(10) << max_divB << ",\n"
              << "  \"max_faraday_err\": " << max_faraday << ",\n"
              << "  \"max_gradB_fd_err\": " << max_gradB_err << ",\n"
              << "  \"max_boris_energy_identity_err\": " << max_energy_id_err << ",\n"
              << "  \"adiabatic_mean_Wmu\": " << mean_Wmu << ",\n"
              << "  \"adiabatic_E_pec_boris\": " << mean_E_boris << ",\n"
              << "  \"adiabatic_E_pec_gc\": " << mean_E_gc << ",\n"
              << "  \"adiabatic_boris_vs_gc_rel_diff\": " << std::abs(mean_E_boris - mean_E_gc) / std::max(mean_E_gc, 1e-12) << ",\n"
              << "  \"mhd_wave_adiabatic_Wmu_total_vE\": " << mhd_Wmu_vE << ",\n"
              << "  \"mhd_wave_adiabatic_rms_lnmu_total_vE\": " << mhd_rms_lnmu_vE << "\n}\n";
}

// ============================================================================
// PRODUCTION SIMULATION: Full-Orbit Boris + Paired Adiabatic Littlejohn GC
// ============================================================================
struct SlabStats {
    uint64_t count = 0;
    double sum_vx = 0, sum_vy = 0, sum_vz = 0;
    double sum_v2 = 0;
    std::vector<Vec3> V_samples;
    std::vector<double> Egyro_samples; // 0 for Boris; mu*B_reg for GC (exact peculiar gyro energy)
    double sum_Wtot = 0, sum_Wpar0 = 0, sum_Wparturb = 0, sum_Wfermi = 0, sum_Wbeta = 0, sum_Wdemag = 0, sum_Wmu = 0, sum_Wnonad = 0;
    double sum_Wband[4] = {0,0,0,0};
    double sum_Wband_perp[4] = {0,0,0,0};
    double sum_lnmu2 = 0, sum_frac_demag = 0;
    uint64_t count_kappa_lt3 = 0;
};

struct GlobalSummary {
    double mean_E0 = 0, mean_Ef = 0, mean_dE = 0, max_E_id_err = 0;
    double mean_Wtot = 0, mean_Wpar0 = 0, mean_Wparturb = 0, mean_Wfermi = 0, mean_Wbeta = 0, mean_Wdemag = 0, mean_Wmu = 0, mean_Wnonad = 0;
    double mean_Wband[4] = {0,0,0,0};
    double mean_Wband_perp[4] = {0,0,0,0};
    double rms_lnmu = 0, mean_abs_dmu_rel = 0, mean_frac_demag = 0;
    double frac_exited = 0;
    uint64_t gc_floor_hits = 0;
    double E_bulk_all = 0, E_pec_all = 0, E_th_core_all = 0, E_nt_core_all = 0;
    double frac_nt5_num = 0, frac_nt5_E = 0, frac_nt10_num = 0, frac_nt10_E = 0;
    double frac_nt5c_num = 0, frac_nt5c_E = 0;
    double E_p50 = 0, E_p95 = 0, E_p99 = 0, E_max = 0;
    double T0_norm = 0;
    std::vector<double> slab_edges;
    std::vector<SlabStats> slabs;
};

struct SlabOutput {
    double x_lo, x_hi;
    uint64_t n_samp;
    double u_x, E_bulk, E_pec, E_th_core, E_nt_core;
    double frac_bulk, frac_th_core, frac_nt_core;
    double frac_nt5_num, frac_nt5_E, frac_nt10_num, frac_nt10_E;
    double frac_nt5c_num, frac_nt5c_E;
    double W_tot, W_par0, W_parturb, W_fermi, W_beta, W_demag, W_mu, W_nonad;
    double W_band[4], W_band_perp[4];
    double rms_lnmu, frac_kappa_lt3, frac_demag;
};

// Estimate core temperature T_core from lower-half quantile K_25 / 0.60619 (3D Maxwellian: Q25 = 0.6061907*T, Q50 = 1.1829869*T)
// Using Q25 is far more robust to nonthermal tails than Q50!
SlabOutput finalize_slab(const SlabStats& S, double x_lo, double x_hi, double mass, double T0) {
    SlabOutput O{};
    O.x_lo = x_lo; O.x_hi = x_hi; O.n_samp = S.count;
    if (S.count == 0) return O;
    double invN = 1.0 / (double)S.count;
    double ux = S.sum_vx * invN, uy = S.sum_vy * invN, uz = S.sum_vz * invN;
    double u2 = ux*ux + uy*uy + uz*uz;
    O.u_x = ux;
    O.E_bulk = 0.5 * mass * u2;
    double E_tot = 0.5 * mass * (S.sum_v2 * invN);
    O.E_pec = std::max(0.0, E_tot - O.E_bulk);

    if (!S.V_samples.empty()) {
        Vec3 u_sl = {ux, uy, uz};
        std::vector<double> ks;
        ks.reserve(S.V_samples.size());
        bool has_gyro = (S.Egyro_samples.size() == S.V_samples.size());
        for (size_t idx = 0; idx < S.V_samples.size(); ++idx) {
            double k_pec = 0.5 * mass * norm2(S.V_samples[idx] - u_sl) + (has_gyro ? S.Egyro_samples[idx] : 0.0);
            ks.push_back(k_pec);
        }
        std::sort(ks.begin(), ks.end());
        double k_q25 = ks[ks.size() / 4];
        double T_core = k_q25 / 0.6061907;
        O.E_th_core = std::min(1.5 * T_core, O.E_pec);
        O.E_nt_core = std::max(0.0, O.E_pec - O.E_th_core);

        double sum_k = 0, sum_k5 = 0, sum_k10 = 0, sum_k5c = 0;
        uint64_t n5 = 0, n10 = 0, n5c = 0;
        for (double k : ks) {
            sum_k += k;
            if (k > 5.0 * T0) { n5++; sum_k5 += k; }
            if (k > 10.0 * T0) { n10++; sum_k10 += k; }
            if (k > 5.0 * T_core) { n5c++; sum_k5c += k; }
        }
        O.frac_nt5_num = (double)n5 / ks.size();
        O.frac_nt5_E = (sum_k > 0) ? (sum_k5 / sum_k) : 0.0;
        O.frac_nt10_num = (double)n10 / ks.size();
        O.frac_nt10_E = (sum_k > 0) ? (sum_k10 / sum_k) : 0.0;
        O.frac_nt5c_num = (double)n5c / ks.size();
        O.frac_nt5c_E = (sum_k > 0) ? (sum_k5c / sum_k) : 0.0;
    }
    double denom = std::max(O.E_bulk + O.E_pec, 1e-30);
    O.frac_bulk = O.E_bulk / denom;
    O.frac_th_core = O.E_th_core / denom;
    O.frac_nt_core = O.E_nt_core / denom;

    O.W_tot = S.sum_Wtot * invN;
    O.W_par0 = S.sum_Wpar0 * invN;
    O.W_parturb = S.sum_Wparturb * invN;
    O.W_fermi = S.sum_Wfermi * invN;
    O.W_beta = S.sum_Wbeta * invN;
    O.W_demag = S.sum_Wdemag * invN;
    O.W_mu = S.sum_Wmu * invN;
    O.W_nonad = S.sum_Wnonad * invN;
    for (int b = 0; b < 4; ++b) {
        O.W_band[b] = S.sum_Wband[b] * invN;
        O.W_band_perp[b] = S.sum_Wband_perp[b] * invN;
    }
    O.rms_lnmu = std::sqrt(S.sum_lnmu2 * invN);
    O.frac_kappa_lt3 = (double)S.count_kappa_lt3 * invN;
    O.frac_demag = S.sum_frac_demag * invN;
    return O;
}

void print_summary_json(const char* label, const GlobalSummary& G, double mass, double T0) {
    std::cout << "  \"" << label << "\": {\n";
    std::cout << std::setprecision(7);
    std::cout << "    \"T0_norm\": " << T0 << ",\n";
    std::cout << "    \"mean_E0\": " << G.mean_E0 << ", \"mean_Ef\": " << G.mean_Ef << ", \"mean_dE\": " << G.mean_dE << ",\n";
    std::cout << "    \"max_E_id_err\": " << G.max_E_id_err << ", \"frac_exited\": " << G.frac_exited << ",\n";
    std::cout << "    \"gc_floor_hits\": " << G.gc_floor_hits << ", \"mean_frac_demag\": " << G.mean_frac_demag << ",\n";
    std::cout << "    \"work\": {\"W_tot\": " << G.mean_Wtot << ", \"W_par0\": " << G.mean_Wpar0
              << ", \"W_parturb\": " << G.mean_Wparturb << ", \"W_fermi\": " << G.mean_Wfermi
              << ", \"W_beta\": " << G.mean_Wbeta << ", \"W_demag\": " << G.mean_Wdemag
              << ", \"W_mu\": " << G.mean_Wmu << ", \"W_nonad\": " << G.mean_Wnonad
              << ", \"W_band\": [" << G.mean_Wband[0] << ", " << G.mean_Wband[1] << ", " << G.mean_Wband[2] << ", " << G.mean_Wband[3] << "]"
              << ", \"W_band_perp\": [" << G.mean_Wband_perp[0] << ", " << G.mean_Wband_perp[1] << ", " << G.mean_Wband_perp[2] << ", " << G.mean_Wband_perp[3] << "]},\n";
    std::cout << "    \"mu_breaking\": {\"rms_lnmu\": " << G.rms_lnmu << ", \"mean_abs_dmu_rel\": " << G.mean_abs_dmu_rel << "},\n";
    std::cout << "    \"final_dist\": {\"E_bulk\": " << G.E_bulk_all << ", \"E_pec\": " << G.E_pec_all
              << ", \"E_th_core\": " << G.E_th_core_all << ", \"E_nt_core\": " << G.E_nt_core_all
              << ", \"frac_nt5_num\": " << G.frac_nt5_num << ", \"frac_nt5_E\": " << G.frac_nt5_E
              << ", \"frac_nt10_num\": " << G.frac_nt10_num << ", \"frac_nt10_E\": " << G.frac_nt10_E
              << ", \"frac_nt5c_num\": " << G.frac_nt5c_num << ", \"frac_nt5c_E\": " << G.frac_nt5c_E
              << ", \"E_p50_over_T0\": " << G.E_p50/T0 << ", \"E_p95_over_T0\": " << G.E_p95/T0
              << ", \"E_p99_over_T0\": " << G.E_p99/T0 << ", \"E_max_over_T0\": " << G.E_max/T0 << "},\n";
    std::cout << "    \"slabs\": [\n";
    for (size_t s = 0; s < G.slabs.size(); ++s) {
        SlabOutput O = finalize_slab(G.slabs[s], G.slab_edges[s], G.slab_edges[s+1], mass, T0);
        std::cout << "      {\"x_lo\": " << O.x_lo << ", \"x_hi\": " << O.x_hi << ", \"n_samp\": " << O.n_samp
                  << ", \"u_x\": " << O.u_x << ", \"E_bulk\": " << O.E_bulk << ", \"E_pec\": " << O.E_pec
                  << ", \"E_th_core\": " << O.E_th_core << ", \"E_nt_core\": " << O.E_nt_core
                  << ", \"frac_bulk\": " << O.frac_bulk << ", \"frac_th_core\": " << O.frac_th_core << ", \"frac_nt_core\": " << O.frac_nt_core
                  << ", \"frac_nt5_num\": " << O.frac_nt5_num << ", \"frac_nt5_E\": " << O.frac_nt5_E
                  << ", \"frac_nt10_num\": " << O.frac_nt10_num << ", \"frac_nt10_E\": " << O.frac_nt10_E
                  << ", \"frac_nt5c_num\": " << O.frac_nt5c_num << ", \"frac_nt5c_E\": " << O.frac_nt5c_E
                  << ", \"W_tot\": " << O.W_tot << ", \"W_par0\": " << O.W_par0 << ", \"W_parturb\": " << O.W_parturb
                  << ", \"W_fermi\": " << O.W_fermi << ", \"W_beta\": " << O.W_beta << ", \"W_demag\": " << O.W_demag
                  << ", \"W_mu\": " << O.W_mu << ", \"W_nonad\": " << O.W_nonad
                  << ", \"W_band\": [" << O.W_band[0] << ", " << O.W_band[1] << ", " << O.W_band[2] << ", " << O.W_band[3] << "]"
                  << ", \"W_band_perp\": [" << O.W_band_perp[0] << ", " << O.W_band_perp[1] << ", " << O.W_band_perp[2] << ", " << O.W_band_perp[3] << "]"
                  << ", \"rms_lnmu\": " << O.rms_lnmu << ", \"frac_kappa_lt3\": " << O.frac_kappa_lt3
                  << ", \"frac_demag\": " << O.frac_demag << "}"
                  << (s + 1 < G.slabs.size() ? "," : "") << "\n";
    }
    std::cout << "    ]\n  }";
}

void run_production(const SimParams& P) {
    ReconnectionField F;
    F.init(P);

    double beta_s = (P.species == "electron") ? P.beta_e : P.beta_i;
    double T0 = 0.5 * beta_s;
    double vth = std::sqrt(2.0 * T0 / F.mass);
    double v_std = std::sqrt(T0 / F.mass);

    double dt = P.dt_omega / std::abs(F.qm);
    int nsteps = std::max(1, (int)std::round(P.T_max / dt));
    int samp_every = std::max(1, nsteps / 60);

    std::vector<double> edges = {0.0, 5.0, 10.0, 20.0, 30.0, 40.0};
    if (P.L_x > 45.0) edges.push_back(60.0);
    int n_slabs = (int)edges.size() - 1;

    // Shared initial ensemble in smooth background E0xB0 drift frame
    std::vector<Vec3> R0(P.N_p), V0(P.N_p);
    std::mt19937_64 rng_init(P.seed + 99991ULL);
    std::uniform_real_distribution<double> Ux0(0.2, 8.0), Uy0(-2.0, 2.0), Uz0(-2.5, 2.5);
    std::normal_distribution<double> N01(0.0, 1.0);

    // Helper: smooth macroscopic E0xB0 drift (regularized with B_reg=0.15 so never singular at X-line null)
    auto smooth_vE0 = [&](const Vec3& r) -> Vec3 {
        double Bx0 = std::tanh(r.z / P.delta_cs);
        double By0 = P.b_g;
        double Bz0 = P.b_z0 * std::tanh(r.x / P.L_n);
        Vec3 B0v = {Bx0, By0, Bz0};
        Vec3 E0v = {0.0, P.E_rec, 0.0};
        double B2 = norm2(B0v) + 0.04;
        return cross(E0v, B0v) * (1.0 / B2);
    };

    for (int i = 0; i < P.N_p; ++i) {
        Vec3 r = {Ux0(rng_init), Uy0(rng_init), Uz0(rng_init)};
        Vec3 vE0 = smooth_vE0(r);
        Vec3 v = vE0 + Vec3{v_std * N01(rng_init), v_std * N01(rng_init), v_std * N01(rng_init)};
        R0[i] = r;
        V0[i] = v;
    }

    auto find_slab = [&](double ax) -> int {
        for (int s = 0; s < n_slabs; ++s) {
            if (ax >= edges[s] && ax < edges[s + 1]) return s;
        }
        return -1;
    };

    // -------------------- 1. FULL-ORBIT BORIS ENSEMBLE --------------------
    GlobalSummary GB;
    GB.T0_norm = T0;
    GB.slab_edges = edges;
    GB.slabs.resize(n_slabs);

    std::vector<double> final_K_boris(P.N_p);
    std::vector<Vec3> final_V_boris(P.N_p);
    int nthreads = omp_get_max_threads();
    std::vector<std::vector<SlabStats>> thr_slabs_B(nthreads, std::vector<SlabStats>(n_slabs));

    double g_E0 = 0, g_Ef = 0, g_Wtot = 0, g_Wpar0 = 0, g_Wparturb = 0, g_Wfermi = 0, g_Wbeta = 0, g_Wdemag = 0, g_Wmu = 0, g_Wnonad = 0;
    double g_Wb0 = 0, g_Wb1 = 0, g_Wb2 = 0, g_Wb3 = 0;
    double g_Wbp0 = 0, g_Wbp1 = 0, g_Wbp2 = 0, g_Wbp3 = 0;
    double g_lnmu2 = 0, g_absdmu = 0, g_exited = 0, g_max_err = 0, g_fdemag = 0;

    #pragma omp parallel reduction(+:g_E0,g_Ef,g_Wtot,g_Wpar0,g_Wparturb,g_Wfermi,g_Wbeta,g_Wdemag,g_Wmu,g_Wnonad,g_Wb0,g_Wb1,g_Wb2,g_Wb3,g_Wbp0,g_Wbp1,g_Wbp2,g_Wbp3,g_lnmu2,g_absdmu,g_exited,g_fdemag) reduction(max:g_max_err)
    {
        int tid = omp_get_thread_num();
        auto& lslabs = thr_slabs_B[tid];

        #pragma omp for schedule(dynamic, 128)
        for (int i = 0; i < P.N_p; ++i) {
            Vec3 r = R0[i];
            Vec3 v = V0[i];
            double t = 0.0;

            FieldEval f0; F.eval(r, 0.0, f0, true);
            GeomLocal g0; compute_geom(f0.B, f0.gradB, f0.dBdt, g0);
            // Total regularized local ExB drift matching Theorem 3 (B_reg0 = 0.15 -> B_reg0^2 = 0.0225)
            double B0_reg2 = g0.Bmag * g0.Bmag + 0.0225;
            double B0_reg = std::sqrt(B0_reg2);
            Vec3 vE0_tot = cross(f0.E, f0.B) * (1.0 / B0_reg2);
            double vpar0 = dot(v, g0.bhat);
            Vec3 w0 = v - vpar0 * g0.bhat - vE0_tot;
            double mu0 = std::max(0.5 * F.mass * norm2(w0) / B0_reg, 1e-18 * T0);
            double E_perp0 = 0.5 * F.mass * norm2(w0);
            double E_init = 0.5 * F.mass * norm2(v);

            double W_tot = 0, W_par0 = 0, W_parturb = 0, W_fermi = 0, W_beta = 0, W_demag = 0, W_int_mudB = 0;
            double W_b[4] = {0, 0, 0, 0};
            double W_bp[4] = {0, 0, 0, 0};
            uint64_t demag_steps = 0, total_steps = 0;
            bool exited = false;

            int dstride = std::max(1, P.diag_stride);
            double dt_diag = dt * dstride;
            double dW_accum = 0.0;
            for (int st = 0; st < nsteps; ++st) {
                Vec3 r_mid = r + (0.5 * dt) * v;
                double t_mid = t + 0.5 * dt;
                bool do_samp = ((st + 1) % samp_every == 0);
                bool do_diag = (dstride == 1) || ((st % dstride) == 0) || do_samp;
                FieldEval fm; F.eval(r_mid, t_mid, fm, do_diag);

                // Synchronized Boris velocity push
                double hqm = 0.5 * F.qm * dt;
                Vec3 vm = v + hqm * fm.E;
                Vec3 tv = hqm * fm.B;
                Vec3 sv = (2.0 / (1.0 + norm2(tv))) * tv;
                Vec3 vp = vm + cross(vm, tv);
                Vec3 vplus = vm + cross(vp, sv);
                Vec3 v_new = vplus + hqm * fm.E;
                Vec3 v_mid = 0.5 * (v + v_new);

                double qdt = F.q * dt;
                double dW_step = qdt * dot(fm.E, v_mid);
                W_tot += dW_step;
                dW_accum += dW_step;

                double Bmag_now = std::sqrt(std::max(norm2(fm.B), 1e-24));
                Vec3 bhat_now = fm.B * (1.0 / Bmag_now);
                double vparm = dot(v_mid, bhat_now);
                Vec3 vperp_m = v_mid - vparm * bhat_now;
                for (int b = 0; b < 4; ++b) {
                    W_b[b] += qdt * dot(fm.dE_band[b], v_mid);
                    double epar_b = dot(fm.dE_band[b], bhat_now);
                    Vec3 eperp_b = fm.dE_band[b] - epar_b * bhat_now;
                    W_bp[b] += qdt * dot(eperp_b, vperp_m);
                }

                GeomLocal gm{};
                double Bm_reg2 = Bmag_now * Bmag_now + 0.0225;
                double Bm_reg = std::sqrt(Bm_reg2);
                Vec3 vEm_reg = cross(fm.E, fm.B) * (1.0 / Bm_reg2);
                Vec3 wm = vperp_m - vEm_reg;
                double mum = 0.5 * F.mass * norm2(wm) / Bm_reg;
                double kb_loc = 1e6;

                if (do_diag) {
                    compute_geom(fm.B, fm.gradB, fm.dBdt, gm);
                    double rho_loc = norm(wm) / (std::abs(F.qm) * Bm_reg);
                    double kmag = norm(gm.kappa);
                    double gradB_scale = norm(gm.gradBmag) / Bm_reg;
                    kb_loc = (kmag > 1e-12 && rho_loc > 1e-12) ? std::sqrt(1.0 / (kmag * rho_loc)) : 1e6;

                    bool is_demag = (gm.Bmag < 0.15) || (rho_loc * gradB_scale >= 0.5) || (kb_loc <= 1.5);
                    if ((st % dstride) == 0) {
                        total_steps++;
                        if (is_demag) {
                            demag_steps++;
                            W_demag += dW_accum;
                        } else {
                            Vec3 vEm = cross(fm.E, fm.B) * (1.0 / (gm.Bmag * gm.Bmag));
                            double Epar0 = dot(fm.E0, gm.bhat);
                            double Eparturb = dot(fm.E - fm.E0, gm.bhat);
                            W_par0 += F.q * Epar0 * vparm * dt_diag;
                            W_parturb += F.q * Eparturb * vparm * dt_diag;
                            W_fermi += F.mass * vparm * vparm * dot(vEm, gm.kappa) * dt_diag;
                            W_beta += mum * (gm.dBmag_dt + dot(vEm, gm.gradBmag)) * dt_diag;
                        }
                        double dBreg_dt = (gm.Bmag / Bm_reg) * (gm.dBmag_dt + dot(v_mid, gm.gradBmag));
                        W_int_mudB += mum * dBreg_dt * dt_diag;
                        dW_accum = 0.0;
                    }
                }

                v = v_new;
                r = r_mid + (0.5 * dt) * v;
                t += dt;

                if (do_samp) {
                    int sl = find_slab(std::abs(r.x));
                    if (sl >= 0) {
                        auto& S = lslabs[sl];
                        S.count++;
                        double sx = (r.x >= 0.0) ? 1.0 : -1.0;
                        Vec3 v_sl = {sx * v.x, v.y, v.z};
                        S.sum_vx += v_sl.x;
                        S.sum_vy += v_sl.y;
                        S.sum_vz += v_sl.z;
                        S.sum_v2 += norm2(v_sl);
                        if (S.V_samples.size() < 200000) S.V_samples.push_back(v_sl);

                        double E_perpf = 0.5 * F.mass * norm2(wm);
                        double Wmu_now = (E_perpf - E_perp0) - W_int_mudB;
                        double W_ad_now = W_par0 + W_parturb + W_fermi + W_beta;
                        double Wnonad_now = W_tot - W_ad_now;
                        S.sum_Wtot += W_tot;
                        S.sum_Wpar0 += W_par0;
                        S.sum_Wparturb += W_parturb;
                        S.sum_Wfermi += W_fermi;
                        S.sum_Wbeta += W_beta;
                        S.sum_Wdemag += W_demag;
                        S.sum_Wmu += Wmu_now;
                        S.sum_Wnonad += Wnonad_now;
                        for (int b = 0; b < 4; ++b) {
                            S.sum_Wband[b] += W_b[b];
                            S.sum_Wband_perp[b] += W_bp[b];
                        }
                        double ln_r = std::log(std::max(mum, 1e-18 * T0) / mu0);
                        S.sum_lnmu2 += ln_r * ln_r;
                        S.sum_frac_demag += (total_steps > 0 ? (double)demag_steps / (double)total_steps : 0.0);
                        if (kb_loc < 3.0) S.count_kappa_lt3++;
                    }
                }

                if (std::abs(r.x) >= P.L_x || std::abs(r.z) >= 8.0) {
                    exited = true;
                    break;
                }
            }

            FieldEval ff; F.eval(r, t, ff, true);
            GeomLocal gf; compute_geom(ff.B, ff.gradB, ff.dBdt, gf);
            double Bf_reg2 = gf.Bmag * gf.Bmag + 0.0225;
            double Bf_reg = std::sqrt(Bf_reg2);
            Vec3 vEf_tot = cross(ff.E, ff.B) * (1.0 / Bf_reg2);
            double vparf = dot(v, gf.bhat);
            Vec3 wf = v - vparf * gf.bhat - vEf_tot;
            double muf = std::max(0.5 * F.mass * norm2(wf) / Bf_reg, 1e-18 * T0);
            double E_fin = 0.5 * F.mass * norm2(v);
            double E_perpf = 0.5 * F.mass * norm2(wf);
            double Wmu = (E_perpf - E_perp0) - W_int_mudB;
            double Wnonad = W_tot - (W_par0 + W_parturb + W_fermi + W_beta);
            double err = std::abs((E_fin - E_init) - W_tot);

            final_V_boris[i] = {(r.x >= 0 ? v.x : -v.x), v.y, v.z};

            g_E0 += E_init; g_Ef += E_fin;
            g_Wtot += W_tot; g_Wpar0 += W_par0; g_Wparturb += W_parturb;
            g_Wfermi += W_fermi; g_Wbeta += W_beta; g_Wdemag += W_demag;
            g_Wmu += Wmu; g_Wnonad += Wnonad;
            g_Wb0 += W_b[0]; g_Wb1 += W_b[1]; g_Wb2 += W_b[2]; g_Wb3 += W_b[3];
            g_Wbp0 += W_bp[0]; g_Wbp1 += W_bp[1]; g_Wbp2 += W_bp[2]; g_Wbp3 += W_bp[3];
            double ln_r = std::log(muf / mu0);
            g_lnmu2 += ln_r * ln_r;
            g_absdmu += std::abs(muf - mu0) / mu0;
            g_exited += (exited ? 1.0 : 0.0);
            g_fdemag += (total_steps > 0 ? (double)demag_steps / (double)total_steps : 0.0);
            g_max_err = std::max(g_max_err, err);
        }
    }

    for (int tid = 0; tid < nthreads; ++tid) {
        for (int s = 0; s < n_slabs; ++s) {
            auto& dst = GB.slabs[s];
            const auto& src = thr_slabs_B[tid][s];
            dst.count += src.count;
            dst.sum_vx += src.sum_vx; dst.sum_vy += src.sum_vy; dst.sum_vz += src.sum_vz; dst.sum_v2 += src.sum_v2;
            dst.sum_Wtot += src.sum_Wtot; dst.sum_Wpar0 += src.sum_Wpar0; dst.sum_Wparturb += src.sum_Wparturb;
            dst.sum_Wfermi += src.sum_Wfermi; dst.sum_Wbeta += src.sum_Wbeta; dst.sum_Wdemag += src.sum_Wdemag;
            dst.sum_Wmu += src.sum_Wmu; dst.sum_Wnonad += src.sum_Wnonad;
            for (int b = 0; b < 4; ++b) {
                dst.sum_Wband[b] += src.sum_Wband[b];
                dst.sum_Wband_perp[b] += src.sum_Wband_perp[b];
            }
            dst.sum_lnmu2 += src.sum_lnmu2;
            dst.sum_frac_demag += src.sum_frac_demag;
            dst.count_kappa_lt3 += src.count_kappa_lt3;
            if (dst.V_samples.size() < 250000) {
                dst.V_samples.insert(dst.V_samples.end(), src.V_samples.begin(), src.V_samples.end());
            }
        }
    }

    double invNp = 1.0 / (double)P.N_p;
    GB.mean_E0 = g_E0 * invNp; GB.mean_Ef = g_Ef * invNp; GB.mean_dE = (g_Ef - g_E0) * invNp;
    GB.max_E_id_err = g_max_err; GB.frac_exited = g_exited * invNp; GB.mean_frac_demag = g_fdemag * invNp;
    GB.mean_Wtot = g_Wtot * invNp; GB.mean_Wpar0 = g_Wpar0 * invNp; GB.mean_Wparturb = g_Wparturb * invNp;
    GB.mean_Wfermi = g_Wfermi * invNp; GB.mean_Wbeta = g_Wbeta * invNp; GB.mean_Wdemag = g_Wdemag * invNp;
    GB.mean_Wmu = g_Wmu * invNp; GB.mean_Wnonad = g_Wnonad * invNp;
    GB.mean_Wband[0] = g_Wb0 * invNp; GB.mean_Wband[1] = g_Wb1 * invNp; GB.mean_Wband[2] = g_Wb2 * invNp; GB.mean_Wband[3] = g_Wb3 * invNp;
    GB.mean_Wband_perp[0] = g_Wbp0 * invNp; GB.mean_Wband_perp[1] = g_Wbp1 * invNp; GB.mean_Wband_perp[2] = g_Wbp2 * invNp; GB.mean_Wband_perp[3] = g_Wbp3 * invNp;
    GB.rms_lnmu = std::sqrt(g_lnmu2 * invNp); GB.mean_abs_dmu_rel = g_absdmu * invNp;

    Vec3 u_fin = {0, 0, 0};
    for (int i = 0; i < P.N_p; ++i) u_fin += final_V_boris[i];
    u_fin = u_fin * invNp;
    GB.E_bulk_all = 0.5 * F.mass * norm2(u_fin);
    double sumK = 0, sumK5 = 0, sumK10 = 0, sumK5c = 0; uint64_t n5 = 0, n10 = 0, n5c = 0;
    for (int i = 0; i < P.N_p; ++i) {
        double K = 0.5 * F.mass * norm2(final_V_boris[i] - u_fin);
        final_K_boris[i] = K;
        sumK += K;
        if (K > 5.0 * T0) { n5++; sumK5 += K; }
        if (K > 10.0 * T0) { n10++; sumK10 += K; }
    }
    GB.E_pec_all = sumK * invNp;
    std::sort(final_K_boris.begin(), final_K_boris.end());
    double T_core_B = final_K_boris[P.N_p / 4] / 0.6061907;
    for (double K : final_K_boris) { if (K > 5.0 * T_core_B) { n5c++; sumK5c += K; } }
    GB.E_th_core_all = std::min(1.5 * T_core_B, GB.E_pec_all);
    GB.E_nt_core_all = std::max(0.0, GB.E_pec_all - GB.E_th_core_all);
    GB.frac_nt5_num = n5 * invNp; GB.frac_nt5_E = (sumK > 0) ? (sumK5 / sumK) : 0.0;
    GB.frac_nt10_num = n10 * invNp; GB.frac_nt10_E = (sumK > 0) ? (sumK10 / sumK) : 0.0;
    GB.frac_nt5c_num = n5c * invNp; GB.frac_nt5c_E = (sumK > 0) ? (sumK5c / sumK) : 0.0;
    GB.E_p50 = final_K_boris[P.N_p / 2];
    GB.E_p95 = final_K_boris[(size_t)(0.95 * P.N_p)];
    GB.E_p99 = final_K_boris[(size_t)(0.99 * P.N_p)];
    GB.E_max = final_K_boris.back();

    // -------------------- 2. PAIRED ADIABATIC LITTLEJOHN GC ENSEMBLE --------------------
    // Note: Adiabatic GC strictly enforces dmu/dt = 0 and regularizes B_min >= 0.15
    // (where 3D magnetic nulls otherwise produce unphysical 1/B^2 GC singularities).
    GlobalSummary GGC;
    GGC.T0_norm = T0;
    GGC.slab_edges = edges;
    GGC.slabs.resize(n_slabs);

    if (P.run_gc) {
        double dt_gc = (P.species == "electron") ? (0.15 / P.mass_ratio) : dt;
        int nsteps_gc = std::max(1, (int)std::round(P.T_max / dt_gc));
        int samp_gc = std::max(1, nsteps_gc / 60);

        std::vector<double> final_muB_gc(P.N_p);
        std::vector<Vec3> final_V_gc(P.N_p);
        std::vector<std::vector<SlabStats>> thr_slabs_G(nthreads, std::vector<SlabStats>(n_slabs));

        double c_E0 = 0, c_Ef = 0, c_Wtot = 0, c_Wpar0 = 0, c_Wparturb = 0, c_Wfermi = 0, c_Wbeta = 0, c_exited = 0;
        uint64_t c_floor = 0;

        #pragma omp parallel reduction(+:c_E0,c_Ef,c_Wtot,c_Wpar0,c_Wparturb,c_Wfermi,c_Wbeta,c_exited,c_floor)
        {
            int tid = omp_get_thread_num();
            auto& lslabs = thr_slabs_G[tid];

            #pragma omp for schedule(dynamic, 128)
            for (int i = 0; i < P.N_p; ++i) {
                Vec3 R = R0[i];
                Vec3 v_init = V0[i];
                double t = 0.0;

                FieldEval f0; F.eval(R, 0.0, f0, true);
                GeomLocal g0; compute_geom(f0.B, f0.gradB, f0.dBdt, g0);
                double B0_reg2 = g0.Bmag * g0.Bmag + 0.0225;
                double B0_reg = std::sqrt(B0_reg2);
                Vec3 vE0_tot = cross(f0.E, f0.B) * (1.0 / B0_reg2);
                double vpar = dot(v_init, g0.bhat);
                Vec3 w0 = v_init - vpar * g0.bhat - vE0_tot;
                const double mu = 0.5 * F.mass * norm2(w0) / B0_reg; // STRICTLY CONSERVED!
                double E_init = 0.5 * F.mass * vpar * vpar + mu * B0_reg;

                double W_tot = 0, W_par0 = 0, W_parturb = 0, W_fermi = 0, W_beta = 0;
                bool exited = false;

                auto gc_rhs = [&](const Vec3& Rq, double vpq, double tq, Vec3& dR, double& dvp,
                                  bool count_fl, uint64_t& fl, double& dWp0, double& dWpt, double& dWf, double& dWb) {
                    FieldEval fq; F.eval(Rq, tq, fq, true);
                    GeomLocal gq; compute_geom(fq.B, fq.gradB, fq.dBdt, gq);
                    // Regularized B for GC drift denominators (B_reg0 = 0.15 B0)
                    double B_reg = std::sqrt(gq.Bmag * gq.Bmag + 0.0225);
                    double scale_g = gq.Bmag / B_reg;
                    Vec3 gradB_reg = gq.gradBmag * scale_g;
                    Vec3 curlb_raw = gq.curlb * (scale_g * scale_g);
                    Vec3 dbhat_raw = gq.dbhat_dt * (scale_g * scale_g);
                    // Smooth Littlejohn asymptotic regularization: keeps |vpar*curlb/(qm)| < 0.65*B_reg
                    // so Bpar_s stays strictly positive and smooth (no discontinuous floor kink or vpar^2 runaway),
                    // while preserving exact Littlejohn GC to O(eps_GC^2) wherever magnetized!
                    double eps_c = std::abs(vpq / F.qm) * norm(curlb_raw) / (0.65 * B_reg);
                    double eps_t = std::abs(vpq / F.qm) * norm(dbhat_raw) / (0.65 * B_reg);
                    double f_c = 1.0 / std::sqrt(1.0 + eps_c * eps_c);
                    double f_t = 1.0 / std::sqrt(1.0 + eps_t * eps_t);
                    if (count_fl && (eps_c > 1.0 || eps_t > 1.0)) fl++;
                    Vec3 curlb_reg = curlb_raw * f_c;
                    Vec3 dbhat_dt_reg = dbhat_raw * f_t;

                    // Exact regularized Littlejohn symplectic E* = E - (m v_par / q) d_t(bhat)
                    Vec3 Estar = fq.E - (vpq / F.qm) * dbhat_dt_reg;
                    Vec3 Bstar = gq.bhat * B_reg + (vpq / F.qm) * curlb_reg;
                    double Bpar_s = dot(gq.bhat, Bstar); // strictly >= 0.35 * B_reg everywhere!
                    double invBs = 1.0 / Bpar_s;
                    dR = (vpq * Bstar + cross(gq.bhat, (mu / F.q) * gradB_reg - Estar)) * invBs;
                    dvp = dot(Bstar, F.q * Estar - mu * gradB_reg) * (invBs / F.mass);

                    // Exact Littlejohn work rates using ACTUAL 1/Bpar_s so sum == dH_GC/dt identically!
                    double c_par = F.q * vpq * B_reg * invBs;
                    dWp0 = c_par * dot(fq.E0, gq.bhat);
                    dWpt = c_par * dot(fq.E - fq.E0, gq.bhat);
                    dWf  = F.mass * vpq * vpq * dot(curlb_reg, Estar) * invBs;
                    dWb  = mu * (gq.dBmag_dt * scale_g + dot(cross(Estar, gq.bhat), gradB_reg) * invBs);
                };

                for (int st = 0; st < nsteps_gc; ++st) {
                    Vec3 k1R, k2R, k3R, k4R; double k1v, k2v, k3v, k4v;
                    double p01, pt1, f1, b1, p02, pt2, f2, b2, p03, pt3, f3, b3, p04, pt4, f4, b4;
                    uint64_t fl_tmp = 0;
                    gc_rhs(R, vpar, t, k1R, k1v, true, fl_tmp, p01, pt1, f1, b1);
                    c_floor += fl_tmp;
                    gc_rhs(R + 0.5*dt_gc*k1R, vpar + 0.5*dt_gc*k1v, t + 0.5*dt_gc, k2R, k2v, false, fl_tmp, p02, pt2, f2, b2);
                    gc_rhs(R + 0.5*dt_gc*k2R, vpar + 0.5*dt_gc*k2v, t + 0.5*dt_gc, k3R, k3v, false, fl_tmp, p03, pt3, f3, b3);
                    gc_rhs(R + dt_gc*k3R, vpar + dt_gc*k3v, t + dt_gc, k4R, k4v, false, fl_tmp, p04, pt4, f4, b4);

                    W_par0    += (dt_gc / 6.0) * (p01 + 2.0*p02 + 2.0*p03 + p04);
                    W_parturb += (dt_gc / 6.0) * (pt1 + 2.0*pt2 + 2.0*pt3 + pt4);
                    W_fermi   += (dt_gc / 6.0) * (f1  + 2.0*f2  + 2.0*f3  + f4);
                    W_beta    += (dt_gc / 6.0) * (b1  + 2.0*b2  + 2.0*b3  + b4);

                    R += (dt_gc / 6.0) * (k1R + 2.0*k2R + 2.0*k3R + k4R);
                    vpar += (dt_gc / 6.0) * (k1v + 2.0*k2v + 2.0*k3v + k4v);
                    t += dt_gc;

                    if ((st + 1) % samp_gc == 0) {
                        int sl = find_slab(std::abs(R.x));
                        if (sl >= 0) {
                            auto& S = lslabs[sl];
                            S.count++;
                            FieldEval fs; F.eval(R, t, fs, false);
                            double Bm = norm(fs.B);
                            double B_reg = std::sqrt(Bm * Bm + 0.0225);
                            Vec3 bh = fs.B * (1.0 / std::max(Bm, 1e-12));
                            Vec3 vE_loc = smooth_vE0(R);
                            Vec3 vE_perp = vE_loc - dot(vE_loc, bh) * bh;
                            Vec3 v_eff = vpar * bh + vE_perp;
                            double sx = (R.x >= 0.0) ? 1.0 : -1.0;
                            Vec3 v_sl = {sx * v_eff.x, v_eff.y, v_eff.z};
                            double E_gyro = mu * B_reg;
                            S.sum_vx += v_sl.x;
                            S.sum_vy += v_sl.y;
                            S.sum_vz += v_sl.z;
                            // Exact total energy = 0.5*m*|v_sl|^2 + mu*B_reg (includes all cross terms!)
                            S.sum_v2 += norm2(v_sl) + (2.0 / F.mass) * E_gyro;
                            if (S.V_samples.size() < 200000) {
                                S.V_samples.push_back(v_sl);
                                S.Egyro_samples.push_back(E_gyro);
                            }
                            double W_now = (0.5 * F.mass * vpar * vpar + E_gyro) - E_init;
                            S.sum_Wtot += W_now;
                            S.sum_Wpar0 += W_par0;
                            S.sum_Wparturb += W_parturb;
                            S.sum_Wfermi += W_fermi;
                            S.sum_Wbeta += W_beta;
                        }
                    }

                    if (std::abs(R.x) >= P.L_x || std::abs(R.z) >= 8.0) {
                        exited = true;
                        break;
                    }
                }
                FieldEval ff; F.eval(R, t, ff, false);
                double Bf = norm(ff.B);
                double Bf_reg = std::sqrt(Bf * Bf + 0.0225);
                Vec3 bhf = ff.B * (1.0 / std::max(Bf, 1e-12));
                Vec3 vEf = smooth_vE0(R);
                Vec3 vEf_perp = vEf - dot(vEf, bhf) * bhf;
                double E_fin = 0.5 * F.mass * vpar * vpar + mu * Bf_reg;
                W_tot = E_fin - E_init;

                Vec3 v_gc_tot = vpar * bhf + vEf_perp;
                final_V_gc[i] = {(R.x >= 0 ? v_gc_tot.x : -v_gc_tot.x), v_gc_tot.y, v_gc_tot.z};
                final_muB_gc[i] = mu * Bf_reg;

                c_E0 += E_init; c_Ef += E_fin;
                c_Wtot += W_tot; c_Wpar0 += W_par0; c_Wparturb += W_parturb;
                c_Wfermi += W_fermi; c_Wbeta += W_beta;
                c_exited += (exited ? 1.0 : 0.0);
            }
        }

        for (int tid = 0; tid < nthreads; ++tid) {
            for (int s = 0; s < n_slabs; ++s) {
                auto& dst = GGC.slabs[s];
                const auto& src = thr_slabs_G[tid][s];
                dst.count += src.count;
                dst.sum_vx += src.sum_vx; dst.sum_vy += src.sum_vy; dst.sum_vz += src.sum_vz; dst.sum_v2 += src.sum_v2;
                dst.sum_Wtot += src.sum_Wtot; dst.sum_Wpar0 += src.sum_Wpar0; dst.sum_Wparturb += src.sum_Wparturb;
                dst.sum_Wfermi += src.sum_Wfermi; dst.sum_Wbeta += src.sum_Wbeta;
                if (dst.V_samples.size() < 250000) {
                    dst.V_samples.insert(dst.V_samples.end(), src.V_samples.begin(), src.V_samples.end());
                    dst.Egyro_samples.insert(dst.Egyro_samples.end(), src.Egyro_samples.begin(), src.Egyro_samples.end());
                }
            }
        }
        GGC.mean_E0 = c_E0 * invNp; GGC.mean_Ef = c_Ef * invNp; GGC.mean_dE = (c_Ef - c_E0) * invNp;
        GGC.mean_Wtot = c_Wtot * invNp; GGC.mean_Wpar0 = c_Wpar0 * invNp; GGC.mean_Wparturb = c_Wparturb * invNp;
        GGC.mean_Wfermi = c_Wfermi * invNp; GGC.mean_Wbeta = c_Wbeta * invNp;
        GGC.frac_exited = c_exited * invNp; GGC.gc_floor_hits = c_floor;

        // Compute exact bulk-frame peculiar energies in GC so E_bulk + E_pec == mean(0.5*m*|v_gc|^2 + mu*B_reg) identically!
        Vec3 u_gc = {0, 0, 0};
        for (int i = 0; i < P.N_p; ++i) u_gc += final_V_gc[i];
        u_gc = u_gc * invNp;
        GGC.E_bulk_all = 0.5 * F.mass * norm2(u_gc);
        std::vector<double> final_K_gc(P.N_p);
        double sumK = 0, sumK5 = 0, sumK10 = 0, sumK5c = 0; uint64_t n5 = 0, n10 = 0, n5c = 0;
        for (int i = 0; i < P.N_p; ++i) {
            double K = 0.5 * F.mass * norm2(final_V_gc[i] - u_gc) + final_muB_gc[i];
            final_K_gc[i] = K;
            sumK += K;
            if (K > 5.0 * T0) { n5++; sumK5 += K; }
            if (K > 10.0 * T0) { n10++; sumK10 += K; }
        }
        GGC.E_pec_all = sumK * invNp;
        std::sort(final_K_gc.begin(), final_K_gc.end());
        double T_core_G = final_K_gc[P.N_p / 4] / 0.6061907;
        for (double K : final_K_gc) { if (K > 5.0 * T_core_G) { n5c++; sumK5c += K; } }
        GGC.E_th_core_all = std::min(1.5 * T_core_G, GGC.E_pec_all);
        GGC.E_nt_core_all = std::max(0.0, GGC.E_pec_all - GGC.E_th_core_all);
        GGC.frac_nt5_num = n5 * invNp; GGC.frac_nt5_E = (sumK > 0) ? (sumK5 / sumK) : 0.0;
        GGC.frac_nt10_num = n10 * invNp; GGC.frac_nt10_E = (sumK > 0) ? (sumK10 / sumK) : 0.0;
        GGC.frac_nt5c_num = n5c * invNp; GGC.frac_nt5c_E = (sumK > 0) ? (sumK5c / sumK) : 0.0;
        GGC.E_p50 = final_K_gc[P.N_p / 2];
        GGC.E_p95 = final_K_gc[(size_t)(0.95 * P.N_p)];
        GGC.E_p99 = final_K_gc[(size_t)(0.99 * P.N_p)];
        GGC.E_max = final_K_gc.back();
    }

    // Print full JSON output
    std::cout << "{\n  \"params\": {\"species\": \"" << P.species << "\", \"mass_ratio\": " << P.mass_ratio
              << ", \"beta_i\": " << P.beta_i << ", \"beta_e\": " << P.beta_e
              << ", \"b_g\": " << P.b_g << ", \"b_z0\": " << P.b_z0 << ", \"b_hall\": " << P.b_hall
              << ", \"E_rec\": " << P.E_rec << ", \"L_x\": " << P.L_x << ", \"turb_scale\": " << P.turb_scale
              << ", \"band_mask\": " << P.band_mask << ", \"field_mode\": " << P.field_mode
              << ", \"N_k\": " << P.N_k << ", \"N_modes_active\": " << F.modes.size()
              << ", \"N_p\": " << P.N_p << ", \"dt_omega\": " << P.dt_omega
              << ", \"T_max\": " << P.T_max << ", \"seed\": " << P.seed << "},\n";
    print_summary_json("boris", GB, F.mass, T0);
    if (P.run_gc) {
        std::cout << ",\n";
        print_summary_json("gc", GGC, F.mass, T0);
    }
    std::cout << "\n}\n";
}

int main(int argc, char** argv) {
    SimParams P;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_d = [&]() -> double { return (i + 1 < argc) ? std::atof(argv[++i]) : 0.0; };
        auto next_i = [&]() -> int { return (i + 1 < argc) ? std::atoi(argv[++i]) : 0; };
        if (a == "--mode" && i + 1 < argc) P.mode = argv[++i];
        else if (a == "--species" && i + 1 < argc) P.species = argv[++i];
        else if (a == "--mass_ratio") P.mass_ratio = next_d();
        else if (a == "--beta_i") P.beta_i = next_d();
        else if (a == "--beta_e") P.beta_e = next_d();
        else if (a == "--b_g") P.b_g = next_d();
        else if (a == "--b_z0") P.b_z0 = next_d();
        else if (a == "--b_hall") P.b_hall = next_d();
        else if (a == "--phi_hall") P.phi_hall = next_d();
        else if (a == "--E_rec") P.E_rec = next_d();
        else if (a == "--L_x") P.L_x = next_d();
        else if (a == "--turb_scale") P.turb_scale = next_d();
        else if (a == "--band_mask") P.band_mask = next_i();
        else if (a == "--field_mode") P.field_mode = next_i();
        else if (a == "--N_k") P.N_k = next_i();
        else if (a == "--N_p") P.N_p = next_i();
        else if (a == "--dt_omega") P.dt_omega = next_d();
        else if (a == "--T_max") P.T_max = next_d();
        else if (a == "--omega_cap") P.omega_cap = next_d();
        else if (a == "--seed") P.seed = (uint64_t)std::strtoull(argv[++i], nullptr, 10);
        else if (a == "--run_gc") P.run_gc = next_i();
        else if (a == "--diag_stride") P.diag_stride = next_i();
        else if (a == "--dB" && i + 4 < argc) {
            for (int b = 0; b < 4; ++b) P.dB_band[b] = std::atof(argv[++i]);
        } else if (a == "--dE_perp" && i + 4 < argc) {
            for (int b = 0; b < 4; ++b) P.dE_perp_band[b] = std::atof(argv[++i]);
        }
    }

    if (P.mode == "bench_mallet") run_bench_mallet();
    else if (P.mode == "bench_bz") run_bench_bz();
    else if (P.mode == "bench_conservation") run_bench_conservation(P);
    else run_production(P);
    return 0;
}
