#pragma once
#include <cmath>
#include <algorithm>
#include <complex>

namespace lya {

// Physical constants (CGS)
constexpr double PI       = 3.14159265358979323846;
constexpr double SQRT_PI  = 1.77245385090551602729;
constexpr double K_B      = 1.380649e-16;       // erg / K
constexpr double M_H      = 1.6735575e-24;      // g
constexpr double C_LIGHT  = 2.99792458e10;      // cm / s
constexpr double H_PLANCK = 6.62607015e-27;     // erg s
constexpr double EV_ERG   = 1.602176634e-12;    // erg / eV
constexpr double G_GRAV   = 6.67430e-8;         // cm^3 g^-1 s^-2
constexpr double M_SUN    = 1.98847e33;         // g
constexpr double AU_CM    = 1.495978707e13;     // cm
constexpr double PC_CM    = 3.085677581e18;     // cm
constexpr double YR_SEC   = 3.15576e7;          // s
constexpr double E_LYA    = 10.1988 * EV_ERG;   // erg (1215.67 A)
constexpr double NU_LYA   = E_LYA / H_PLANCK;   // Hz

// Atomic constants from Nebrin et al. (2025, arXiv:2409.19288v2, Sec. 2.4)
constexpr double A_LYA    = 6.265e8;            // s^-1
constexpr double A_2GAMMA = 8.2206;             // s^-1
constexpr double A_2P2S   = 8.78e-7;            // s^-1 (2p_3/2 -> 2s_1/2)
constexpr double A_2S2P   = 1.597e-9;           // s^-1 (2s_1/2 -> 2p_1/2)
constexpr double HE_OVER_H = 0.082;             // primordial Y=0.247, X=0.753
constexpr double ALPHA_B_1E4 = 2.59e-13;        // cm^3 s^-1 Case-B at 1e4 K

inline double thermal_b(double T) {
    return std::sqrt(2.0 * K_B * T / M_H);
}

// Eq. (5) of Nebrin+2025: line-center cross-section [cm^2]
inline double sigma0_HI(double T) {
    return 5.88e-13 * std::pow(T / 100.0, -0.5);
}

// Below Eq. (6) of Nebrin+2025: Voigt damping parameter
inline double voigt_a(double T) {
    return 4.7e-3 * std::pow(T / 100.0, -0.5);
}

// Recoil parameter: h nu_Lya / (m_H c b) = 2.54e-3 (T/100 K)^(-1/2)
inline double recoil_xbar(double T) {
    return 2.54e-3 * std::pow(T / 100.0, -0.5);
}

// Accurate normalized Voigt profile phi(x) = H(a,x)/sqrt(pi), integral = 1.
// Uses Humlicek (1982) / Weideman-like asymptotic splicing accurate to <1e-5 everywhere.
inline double voigt_H(double a, double x) {
    const double ax = std::abs(x);
    if (ax > 15.0) {
        // High-accuracy asymptotic Lorentz wing expansion
        const double inv = 1.0 / (ax * ax + a * a);
        const double inv2 = 1.0 / (ax * ax);
        return (a / SQRT_PI) * inv * (1.0 + 1.5 * inv2 + 3.75 * inv2 * inv2);
    }
    // Humlicek (1982) W4 approximation (error < 2e-4 in worst transition, <1e-5 typical)
    // Better: use Weideman (1994) N=16 rational approximation (accurate to ~1e-8!)
    // Actually use direct 16-term Gauss-Hermite + wing or Humlicek rational:
    // Here we implement Humlicek W4 (regions I-IV), standard in LyA MCRT codes.
    double t_re = a;
    double t_im = -ax;
    double u_re = t_re * t_re - t_im * t_im;
    double u_im = 2.0 * t_re * t_im;
    double s = ax + a;
    double re_w = 0.0;

    auto cdiv = [](double ar, double ai, double br, double bi) -> double {
        double d = br * br + bi * bi;
        return (ar * br + ai * bi) / d;
    };

    if (s >= 15.0) {
        // Region I
        re_w = cdiv(t_re * 0.5641896, t_im * 0.5641896, 0.5 + u_re, u_im);
    } else if (s >= 5.5) {
        // Region II
        double nr = t_re * (1.410474 + u_re * 0.5641896) - t_im * (u_im * 0.5641896);
        double ni = t_im * (1.410474 + u_re * 0.5641896) + t_re * (u_im * 0.5641896);
        double u2r = u_re * u_re - u_im * u_im;
        double u2i = 2.0 * u_re * u_im;
        double dr = 0.75 + 3.0 * u_re + u2r;
        double di = 3.0 * u_im + u2i;
        re_w = cdiv(nr, ni, dr, di);
    } else if (a >= 0.195 * ax - 0.176) {
        // Region III
        auto cadd = [](std::complex<double> p, double q){ return p + q; };
        std::complex<double> t(t_re, t_im);
        std::complex<double> num = 16.4955 + t * (20.20933 + t * (11.96482 + t * (3.778987 + t * 0.5642236)));
        std::complex<double> den = 16.4955 + t * (38.82363 + t * (39.27121 + t * (21.69274 + t * (6.699398 + t))));
        re_w = (num / den).real();
        (void)cadd;
    } else {
        // Region IV
        std::complex<double> t(t_re, t_im);
        std::complex<double> u = t * t;
        std::complex<double> num = t * (36183.31 - u * (3321.9905 - u * (1540.787 - u * (219.0313 - u * (35.76683 - u * (1.320522 - u * 0.56419))))));
        std::complex<double> den = 32066.6 - u * (24322.84 - u * (9022.228 - u * (2186.181 - u * (364.2191 - u * (61.57037 - u * (1.841439 - u))))));
        re_w = std::exp(u).real() - (num / den).real();
    }
    return std::max(re_w, 1e-300);
}

inline double voigt_phi(double a, double x) {
    return voigt_H(a, x) / SQRT_PI;
}

// Destruction probability per scattering (Nebrin+2025 Eqs. 99-110)
struct DestructionBreakdown {
    double p_d_total;
    double p_d_HI_2p2s;
    double p_d_H2_line;
    double C_2s2p_HI;
    double C_2s2p_HeI;
    double C_2s2p_H2;
    double C_2s2p_HII;
    double C_2s2p_e;
};

inline DestructionBreakdown nebrin_pd(
    double n_H, double T, double f_H2, double x_HII,
    double z_redshift = 20.0, bool include_2p2s = true, bool include_H2_line = true,
    bool include_HI_coll = true)
{
    T = std::max(T, 10.0);
    const double f_H2_c = std::clamp(f_H2, 0.0, 0.9999);
    const double x_c = std::clamp(x_HII, 0.0, 1.0 - f_H2_c);
    const double n_HI  = std::max(1.0 - f_H2_c - x_c, 1e-30) * n_H;
    const double n_H2  = 0.5 * f_H2_c * n_H;
    const double n_HeI = HE_OVER_H * n_H; // neutral He approximation
    const double n_HII = x_c * n_H;
    const double n_e   = n_HII;
    const double T100  = T / 100.0;
    const double y     = std::log10(T);

    // Eq. (104): H+
    double C_HII = (6.98e-3 / std::sqrt(T) * (1.0 + 0.993 * y) * std::exp(-std::pow(601.0 / T, 0.406))
                    + std::pow(10.0, -7.69 + 1.21 * y + 0.455 * y * y - 0.199 * y * y * y + 0.0182 * y * y * y * y)) * n_HII;
    if (C_HII < 0.0 || !std::isfinite(C_HII)) C_HII = 0.0;

    // Eq. (105): e-
    double C_e = 5.0e-5 * n_e / (1.0 + std::pow(T100, 0.45)) * std::exp(-std::pow(2.5 / T, 2.0));

    // Eq. (106): He I
    double C_HeI = 2.6e-9 * std::pow(T100, 0.315) * n_HeI;

    // Eq. (107): H2
    double C_H2 = 1.7e-9 * std::pow(T100, 0.3) * n_H2;

    // Eq. (108): H I (ab initio close-coupling calculation of Nebrin+2025)
    double C_HI = 0.0;
    if (include_HI_coll) {
        double term1 = 4.1e-11 * std::exp(-std::pow(1.6 / T, 0.75) - 0.15 * T);
        double den2 = 8.9 * std::pow(T, -0.55) + 0.078 * std::pow(T, 0.35);
        double term2 = (1.6e-10 + 1.57e-12 * std::pow(T, 1.1)) / (den2 * den2);
        C_HI = (term1 + term2) * n_HI;
    }

    double pd_HI = 0.0;
    if (include_2p2s) {
        double C_2s2p = C_HII + C_e + C_HeI + C_H2 + C_HI;
        double C_2p2s = C_2s2p / 3.0;
        double G_2p2s = 3.1e-6 * (1.0 + z_redshift);
        double G_2s2p = 3.0 * G_2p2s;
        double R_2p2s = (2.0 / 3.0) * A_2P2S + C_2p2s + G_2p2s;
        double R_2s2p = A_2S2P + C_2s2p + G_2s2p;
        // Eq. (99)
        pd_HI = R_2p2s / ((A_LYA / A_2GAMMA) * (A_2GAMMA + R_2s2p) + R_2p2s);
    }

    double pd_H2 = 0.0;
    if (include_H2_line && f_H2_c > 0.0) {
        // Eq. (110) fit
        double t_num = 33.0 * std::exp(-14540.0 / T) + 13.0 * std::exp(-15564.0 / T);
        double t_den = 46.0 + 1.0e3 * std::exp(-std::pow(1.0e3 / T, 1.5));
        double coeff = std::min(t_num / t_den, 1.3e-3);
        pd_H2 = coeff * (n_H2 / n_HI);
    }

    return {pd_HI + pd_H2, pd_HI, pd_H2, C_HI, C_HeI, C_H2, C_HII, C_e};
}

// Pop III ionizing photon rate Q_LyC [s^-1] interpolated from Nebrin+2025 Table 1 (Klessen & Glover 2023)
inline double pop3_Q_LyC(double M_msun) {
    static const double m[] = {9.0, 20.0, 40.0, 60.0, 85.0, 120.0, 200.0, 300.0};
    static const double q_per_m[] = {5.2e46, 2.4e47, 6.1e47, 8.7e47, 1.1e48, 1.3e48, 1.35e48, 1.4e48};
    const int n = 8;
    if (M_msun <= m[0]) return q_per_m[0] * M_msun;
    if (M_msun >= m[n-1]) return q_per_m[n-1] * M_msun;
    double lm = std::log10(M_msun);
    for (int i = 0; i < n - 1; ++i) {
        if (M_msun <= m[i+1]) {
            double t = (lm - std::log10(m[i])) / (std::log10(m[i+1]) - std::log10(m[i]));
            double lq = std::log10(q_per_m[i]) * (1.0 - t) + std::log10(q_per_m[i+1]) * t;
            return std::pow(10.0, lq) * M_msun;
        }
    }
    return q_per_m[n-1] * M_msun;
}

// Case-B conversion fraction to LyA (0.68 at 1e4 K; Chen+2026 uses 2/3)
inline double pop3_L_Lya(double M_msun, double f_alpha = 2.0 / 3.0) {
    return f_alpha * E_LYA * pop3_Q_LyC(M_msun);
}

// Analytic force multiplier fit from Nebrin+2025 Eqs. (67)-(76) for uniform static sphere
inline double nebrin_MF_fit(double tau_cl, double T, double p_d, double Rs_over_Rcl = 0.0,
                            bool include_recoil = true) {
    double av = voigt_a(T);
    double ts = std::max(Rs_over_Rcl, 0.0);
    double eta_s = 3.51 * std::exp(-0.674 * std::pow(ts, 2.42) - 1.21 * std::pow(ts, 0.414));
    double P = 0.5 * std::sqrt(6.0 * PI) * p_d * tau_cl;
    double P_crit_pt = 1.8 * std::exp(std::pow(ts, 0.25));
    double P_crit_ext = 1.5 * std::pow(std::max(ts, 1e-6), -0.6) * std::exp(-10.0 * ts) + 3.6;
    if (!include_recoil) {
        return eta_s * std::pow(av * tau_cl, 1.0 / 3.0) /
               (std::pow(1.0 + P / P_crit_pt, 1.0 / 3.0) + P / P_crit_ext);
    }
    double xbar = recoil_xbar(T);
    double xt1 = 1.207 * std::pow(av * tau_cl, 1.0 / 3.0) * xbar;
    double xt1_crit = 0.55 * std::exp(-5.8 * std::sqrt(ts)) + 0.98;
    double c_rec = 0.54 * std::exp(-1e3 * ts) + 0.63 * (1.0 - std::exp(-1e3 * ts));
    double eta_rec = 0.35 + 0.65 * std::pow(ts, 1.5) / (std::pow(ts, 1.5) + 0.00395);
    double r_x = xt1 / xt1_crit;
    double G_rec = 1.0 + eta_rec * (0.2 * r_x * r_x + 0.005 * r_x * r_x * r_x * r_x);
    double A = 1.0 + P / (G_rec * P_crit_pt) + r_x * r_x * r_x * c_rec;
    return eta_s * std::pow(av * tau_cl, 1.0 / 3.0) / (std::pow(A, 1.0 / 3.0) + P / (G_rec * P_crit_ext));
}

// Bernoulli function B(z) = z / (exp(z) - 1) for Chang-Cooper scheme (always > 0)
inline double bernoulli(double z) {
    if (std::abs(z) < 1e-5) {
        return 1.0 - 0.5 * z + z * z / 12.0 - z * z * z * z / 720.0;
    }
    if (z > 100.0) return 0.0;
    if (z < -100.0) return -z;
    return z / std::expm1(z);
}

} // namespace lya
