// PC-003809: Rapid Binary Population Synthesis X-ray & Supernova Driver using SEVN v2.17.5
// Evolves self-consistent ensembles of single stars and binaries across Z, IMF, pairing,
// and BPS parameters, integrating multi-color accretion disk SEDs (cap/slim/uncap) on the fly
// and logging exact SN event distributions (CCSN, ECSN, fallback BH, direct collapse, PPISN, PISN).

#include <sevn.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace pc {

// Physical constants (CGS)
static constexpr double PI = 3.14159265358979323846;
static constexpr double G_CGS = 6.67430e-8;
static constexpr double C_CGS = 2.99792458e10;
static constexpr double H_CGS = 6.62607015e-27;
static constexpr double KB_CGS = 1.380649e-16;
static constexpr double SIGMA_SB = 5.670374419e-5;
static constexpr double SIGMA_T = 6.6524587321e-25;
static constexpr double M_P_CGS = 1.67262192369e-24;
static constexpr double MSUN_CGS = 1.98847e33;
static constexpr double RSUN_CGS = 6.957e10;
static constexpr double YR_SEC = 3.15576e7;
static constexpr double MYR_SEC = 3.15576e13;
static constexpr double KEV_ERG = 1.602176634e-9;
static constexpr double MSUN_MYR_TO_GS = MSUN_CGS / MYR_SEC;

// Output histogram grids
static constexpr int NE = 60;          // log-spaced energy bins [0.05, 100] keV
static constexpr double E_MIN = 0.05;
static constexpr double E_MAX = 100.0;

static constexpr int NT = 24;          // log-spaced age bins [0.5, 13800] Myr
static constexpr double T_MIN = 0.5;
static constexpr double T_MAX = 13800.0;

static constexpr int N_JACK = 8;       // jackknife sub-buckets
static constexpr int N_CHAN = 6;       // BH_HMXB_RLO, BH_HMXB_WIND, NS_HMXB_RLO, NS_HMXB_WIND, BH_LMXB, NS_LMXB
static constexpr int N_EDD = 3;        // 0=cap, 1=slim, 2=uncap
static constexpr int N_LBIN = 40;      // XLF log10(L_0.5_2 [erg/s]) in [34, 42]
static constexpr int N_SNCAT = 7;      // 0=ECSN,1=NS_CCSN,2=BH_fb,3=BH_DC,4=PPISN,5=PISN,6=other/WD
static constexpr int N_MHE = 30;       // log10(M_He [Msun]) in [0.0, 2.6] (1..400 Msun)
static constexpr int N_NR = 64;        // default radial grid points for MCD integration

struct Config {
    std::string out_json = "out.json";
    std::string tables = "";
    std::string tables_he = "";
    double Z = 1e-11;
    std::string imf = "int1";
    double alpha = 1.0;
    double mmin = 2.0;
    double mmax = 180.0;
    double mtrack_min = 2.0;
    double f_b = 0.28;                 // fraction of STARS in binaries (Gessey-Jones+25 convention)
    std::string pairing = "random_imf"; // random_imf | sana_qflat
    double qmin_floor = 0.0;           // 0 uses mmin/M1; set 0.1 for Sana+12 classic
    std::string period_mode = "sana";  // sana | logflat
    double logp_min = 0.15;
    double logp_max = 5.5;
    std::string ecc_mode = "thermal";  // thermal | sana | zero
    int n_bin = 100000;
    int n_sin = 50000;
    int n_threads = 4;
    int n_r = N_NR;
    double t_end = 1000.0;             // Myr (default 1 Gyr; use 13800 for full Hubble)
    uint64_t seed = 42;
    // SEVN parameters
    double ce_alpha = 3.0;
    double ce_lambda = -1.0;
    std::string sn_kicks = "unified";
    double sn_kick_std = 265.0;
    std::string sn_mode = "delayed";
    std::string sn_pisn = "mapelli20";
    double eddf = 100.0;               // allow super-Eddington MT; apply radiation cap/slim/uncap in SED
    double rlo_f_mt = 0.5;
    std::string rlo_stability = "qcrit_Hradiative_stable";
    std::string rlo_mode = "hurley_rl";
    double walpha = 1.5;
    std::string winds_mode = "hurleyTT24mod";
    double l_min_erg = 1e33;           // numerical noise floor
    double f_sc = 0.15;                // fiducial SIMPL Compton fraction for band jackknife
    double gamma_c = 1.8;              // fiducial SIMPL photon index for band jackknife
    bool sn_only = false;
    bool tabuse_extra = true;
    bool dump_test = false;
};

struct IMF {
    std::string name;
    double alpha, mmin, mmax;
    bool is_kroupa = false;
    // Kroupa(2001) on [mmin, mmax] with break at 0.5 Msun: slope -1.3 on [0.08,0.5], -2.3 on [0.5, mmax]
    double w1 = 0.0, w2 = 0.0, c1 = 0.0, c2 = 0.0;

    void init() {
        if (name == "sal") { alpha = 2.35; mmin = 0.8; mmax = 250.0; }
        else if (name == "int2") { alpha = 2.0; mmin = 2.0; mmax = 180.0; }
        else if (name == "int1") { alpha = 1.0; mmin = 2.0; mmax = 180.0; }
        else if (name == "int05") { alpha = 0.5; mmin = 2.0; mmax = 180.0; }
        else if (name == "int0") { alpha = 0.0; mmin = 2.0; mmax = 180.0; }
        else if (name == "top") { alpha = 0.0; mmin = 10.0; mmax = 500.0; }
        else if (name == "logflat5") { alpha = 1.0; mmin = 5.0; mmax = 300.0; }
        else if (name == "kroupa") {
            is_kroupa = true;
            mmin = 0.1; mmax = 100.0;
            // phi(m) = m^-1.3 on [0.1, 0.5], 0.5 * m^-2.3 on [0.5, 100]
            double i1 = (std::pow(0.5, -0.3) - std::pow(0.1, -0.3)) / (-0.3);
            double i2 = 0.5 * (std::pow(100.0, -1.3) - std::pow(0.5, -1.3)) / (-1.3);
            double norm = i1 + i2;
            w1 = i1 / norm;
            w2 = i2 / norm;
            c1 = i1; c2 = i2;
        }
    }

    double sample(std::mt19937_64& rng) const {
        std::uniform_real_distribution<double> U(0.0, 1.0);
        double u = U(rng);
        if (is_kroupa) {
            if (u < w1) {
                double u1 = u / w1;
                double a = -0.3;
                return std::pow(std::pow(0.1, a) + u1 * (std::pow(0.5, a) - std::pow(0.1, a)), 1.0 / a);
            } else {
                double u2 = (u - w1) / w2;
                double a = -1.3;
                return std::pow(std::pow(0.5, a) + u2 * (std::pow(100.0, a) - std::pow(0.5, a)), 1.0 / a);
            }
        }
        if (std::fabs(alpha - 1.0) < 1e-8) {
            return mmin * std::pow(mmax / mmin, u);
        }
        double p = 1.0 - alpha;
        return std::pow(std::pow(mmin, p) + u * (std::pow(mmax, p) - std::pow(mmin, p)), 1.0 / p);
    }

    double mean_mass_analytic() const {
        if (is_kroupa) {
            double i1 = (std::pow(0.5, -0.3) - std::pow(0.1, -0.3)) / (-0.3);
            double i2 = 0.5 * (std::pow(100.0, -1.3) - std::pow(0.5, -1.3)) / (-1.3);
            double m1 = (std::pow(0.5, 0.7) - std::pow(0.1, 0.7)) / 0.7;
            double m2 = 0.5 * (std::pow(100.0, -0.3) - std::pow(0.5, -0.3)) / (-0.3);
            return (m1 + m2) / (i1 + i2);
        }
        double num = (std::fabs(alpha - 2.0) < 1e-8) ? std::log(mmax / mmin)
                   : (std::pow(mmax, 2.0 - alpha) - std::pow(mmin, 2.0 - alpha)) / (2.0 - alpha);
        double den = (std::fabs(alpha - 1.0) < 1e-8) ? std::log(mmax / mmin)
                   : (std::pow(mmax, 1.0 - alpha) - std::pow(mmin, 1.0 - alpha)) / (1.0 - alpha);
        return num / den;
    }
};

// Energy & time bin helpers
static std::vector<double> make_log_edges(double lo, double hi, int n) {
    std::vector<double> e(n + 1);
    double l0 = std::log10(lo), l1 = std::log10(hi);
    for (int i = 0; i <= n; ++i) e[i] = std::pow(10.0, l0 + (l1 - l0) * i / n);
    return e;
}

static inline int find_log_bin(double x, double lo, double hi, int n) {
    if (x < lo) return -1;
    if (x >= hi) return n - 1;
    double f = (std::log10(x) - std::log10(lo)) / (std::log10(hi) - std::log10(lo));
    int b = static_cast<int>(f * n);
    if (b < 0) b = 0;
    if (b >= n) b = n - 1;
    return b;
}

static inline double eggleton_rl_frac(double q) {
    double q13 = std::cbrt(q);
    double q23 = q13 * q13;
    return 0.49 * q23 / (0.6 * q23 + std::log(1.0 + q13));
}

static inline double sample_sana_logp(std::mt19937_64& rng, double lpmin, double lpmax) {
    // f(logP) propto (logP)^(-0.55) -> integral ~ (logP)^0.45
    std::uniform_real_distribution<double> U(0.0, 1.0);
    double u = U(rng);
    double a = 0.45;
    return std::pow(std::pow(lpmin, a) + u * (std::pow(lpmax, a) - std::pow(lpmin, a)), 1.0 / a);
}

static inline double sample_sana_ecc(std::mt19937_64& rng) {
    // f(e) propto e^(-0.42) on [0, 0.99] -> CDF = (e/0.99)^0.58
    std::uniform_real_distribution<double> U(0.0, 1.0);
    return 0.99 * std::pow(U(rng), 1.0 / 0.58);
}

// Compute multi-color disk L_E(E) [erg/s/keV] at NE bin centers, normalized so exact integral matches L_bol!
// Supports mode: 0=cap, 1=slim (Poutanen+07: L=Ledd(1+ln m), T~r^-1/2 inside Rsph=m*Rin), 2=uncap
static void compute_mcd_spectrum(
    double M_cgs, double mdot_gs, double R_in, double R_out,
    double mdot_edd, double L_edd, double eta, int edd_mode,
    const std::vector<double>& E_erg, const std::vector<double>& bb_geom_pref,
    int n_r, std::vector<double>& L_E_out, double& L_bol_out)
{
    std::fill(L_E_out.begin(), L_E_out.end(), 0.0);
    double m = mdot_gs / std::max(mdot_edd, 1e-99);
    if (R_out <= 1.05 * R_in) R_out = 100.0 * R_in;

    double mdot_eff = mdot_gs;
    bool use_slim = false;
    double R_sph = R_in;

    if (edd_mode == 0 && m > 1.0) {
        mdot_eff = mdot_edd;
        L_bol_out = L_edd;
    } else if (edd_mode == 1 && m > 1.0) {
        use_slim = true;
        R_sph = std::min(R_out * 0.99, m * R_in);
        double m_eff = R_sph / R_in;
        L_bol_out = L_edd * (1.0 + std::log(std::max(1.0, m_eff)));
        mdot_eff = mdot_edd * m_eff;
    } else {
        L_bol_out = eta * mdot_eff * C_CGS * C_CGS;
    }

    double pref = 3.0 * G_CGS * M_cgs * mdot_eff / (8.0 * PI * SIGMA_SB);
    double T_sph = 0.0;
    if (use_slim) {
        T_sph = std::pow(L_edd / (4.0 * PI * SIGMA_SB * R_sph * R_sph), 0.25);
    }

    double lr0 = std::log(R_in);
    double lr1 = std::log(R_out);
    double dlr = (lr1 - lr0) / n_r;
    double step_r = std::exp(dlr);
    double r = std::exp(lr0 + 0.5 * dlr);
    double r_fac = dlr;

    double num_int = 0.0;
    double inv_kb = 1.0 / KB_CGS;
    for (int ir = 0; ir < n_r; ++ir, r *= step_r) {
        double T = 0.0;
        if (use_slim && r < R_sph) {
            T = T_sph * std::sqrt(R_sph / r);
        } else {
            double f = 1.0 - std::sqrt(R_in / r);
            if (f <= 1e-12) continue;
            if (use_slim) {
                double sr = std::sqrt(R_sph / r);
                T = T_sph * sr * std::sqrt(sr);
            } else {
                double r3 = r * r * r;
                T = std::sqrt(std::sqrt(pref * f / r3));
            }
        }
        if (T <= 100.0) continue;
        double inv_kT = inv_kb / T;
        double r2_dlr = r * r * r_fac;
        double T2 = T * T;
        num_int += 4.0 * PI * SIGMA_SB * T2 * T2 * r2_dlr;
        for (int ie = 0; ie < NE; ++ie) {
            double x = E_erg[ie] * inv_kT;
            if (x > 60.0) break; // E_erg is strictly increasing!
            double denom = std::expm1(x);
            if (denom > 0.0) L_E_out[ie] += r2_dlr * bb_geom_pref[ie] / denom;
        }
    }
    if (use_slim && num_int > 0.0) {
        double sc = L_bol_out / num_int;
        for (int ie = 0; ie < NE; ++ie) L_E_out[ie] *= sc;
    }
}

// Compute band luminosity applying simple SIMPL Comptonization (for jackknife uncertainty check in C++)
static double integrate_band_simpl(
    const std::vector<double>& L_E, const std::vector<double>& E_cen, const std::vector<double>& dE,
    double elo, double ehi, double f_sc, double gamma_c)
{
    double sum = 0.0;
    for (int i = 0; i < NE; ++i) {
        double n_in = L_E[i] / E_cen[i]; // photons/s/keV
        double n_out = (1.0 - f_sc) * n_in;
        if (f_sc > 0.0) {
            double sc = 0.0;
            for (int j = 0; j < i; ++j) {
                double n_j = L_E[j] / E_cen[j];
                sc += n_j * dE[j] * (gamma_c - 1.0) * std::pow(E_cen[i] / E_cen[j], -gamma_c) / E_cen[j];
            }
            n_out += f_sc * sc;
        }
        if (E_cen[i] >= elo && E_cen[i] <= ehi) {
            sum += n_out * E_cen[i] * dE[i];
        }
    }
    return sum;
}

struct Accum {
    double M_bin_formed = 0.0;
    double M_sin_formed = 0.0;
    uint64_t n_bin_evolved = 0;
    uint64_t n_sin_evolved = 0;
    uint64_t n_bin_subtrack = 0;      // M2 < mtrack_min (primary evolved as single)
    uint64_t n_bin_both_sub = 0;      // both < mtrack_min
    uint64_t n_bin_failed = 0;
    uint64_t n_sin_failed = 0;
    uint64_t n_zams_resampled = 0;
    uint64_t n_xrb_binaries = 0;
    uint64_t n_hmxb_binaries = 0;
    double dm_jit_sum = 0.0;          // audit: (dMRLOdt+dMaccwinddt)*dt
    double dm_act_sum = 0.0;          // audit: (Mass - Mass_0)

    // Integrated Energy [erg] (divide by M_formed_total [Msun] * (t_end*1e6) [yr] to get L_X/SFR [erg/s/(Msun/yr)]!)
    // Actually: sum(L [erg/s] * dt [Myr]) * 1e6 = [erg/s * yr], dividing by M_formed [Msun] gives [erg/s / (Msun/yr)]!
    std::vector<double> dLdE_edd;      // [N_EDD * NT * NE] all XRBs
    std::vector<double> dLdE_hmxb_edd; // [N_EDD * NT * NE] HMXB only (M_donor >= 5 Msun)
    std::vector<double> dLdE_chan;     // [N_CHAN * NT * NE] (slim mode)
    std::vector<double> dLdE_jack_mcd;      // [N_JACK * NE] slim pure MCD all XRBs
    std::vector<double> dLdE_hmxb_jack_mcd; // [N_JACK * NE] slim pure MCD HMXB only
    std::vector<double> jack_05_2_sc;  // [N_JACK] slim + fiducial SIMPL 0.5-2 keV
    std::vector<double> jack_05_2_no;  // [N_JACK] slim + pure MCD 0.5-2 keV
    std::vector<double> jack_05_8_sc;  // [N_JACK] slim + fiducial SIMPL 0.5-8 keV
    std::vector<double> jack_01_2_sc;  // [N_JACK] slim + fiducial SIMPL 0.1-2 keV
    std::vector<double> jack_2_10_sc;  // [N_JACK] slim + fiducial SIMPL 2-10 keV
    std::vector<double> jack_bol;      // [N_JACK] slim bolometric
    std::vector<double> jack_hmxb_05_2_sc;
    std::vector<double> jack_hmxb_05_2_no;
    std::vector<double> jack_hmxb_05_8_sc;
    std::vector<double> jack_hmxb_01_2_sc;
    std::vector<double> jack_hmxb_2_10_sc;
    std::vector<double> jack_hmxb_bol;
    std::vector<double> jack_mass;     // [N_JACK]
    std::vector<double> xlf_05_2;      // [N_LBIN] in yr (for L_0.5_2 slim+MCD)
    std::vector<double> xrb_time_chan; // [N_CHAN] in Myr
    // SN counts & masses: [2 (0=bin,1=sin) * N_SNCAT * NT]
    std::vector<double> sn_count;
    std::vector<double> sn_mej;
    std::vector<double> sn_mpresn;
    std::vector<double> sn_mrem;
    std::vector<double> sn_mhe_sum;
    std::vector<double> sn_ep_pisn;   // Heger & Woosley 2002 proxy: [5.0 + 1.304*(M_He-64)]*1e51 erg
    std::vector<double> sn_pisn_mhe;  // [N_MHE] PISN M_He histogram (bin+sin)
    std::vector<double> sn_ppisn_mhe; // [N_MHE] PPISN M_He histogram (bin+sin)

    Accum()
        : dLdE_edd(N_EDD * NT * NE, 0.0),
          dLdE_hmxb_edd(N_EDD * NT * NE, 0.0),
          dLdE_chan(N_CHAN * NT * NE, 0.0),
          dLdE_jack_mcd(N_JACK * NE, 0.0),
          dLdE_hmxb_jack_mcd(N_JACK * NE, 0.0),
          jack_05_2_sc(N_JACK, 0.0),
          jack_05_2_no(N_JACK, 0.0),
          jack_05_8_sc(N_JACK, 0.0),
          jack_01_2_sc(N_JACK, 0.0),
          jack_2_10_sc(N_JACK, 0.0),
          jack_bol(N_JACK, 0.0),
          jack_hmxb_05_2_sc(N_JACK, 0.0),
          jack_hmxb_05_2_no(N_JACK, 0.0),
          jack_hmxb_05_8_sc(N_JACK, 0.0),
          jack_hmxb_01_2_sc(N_JACK, 0.0),
          jack_hmxb_2_10_sc(N_JACK, 0.0),
          jack_hmxb_bol(N_JACK, 0.0),
          jack_mass(N_JACK, 0.0),
          xlf_05_2(N_LBIN, 0.0),
          xrb_time_chan(N_CHAN, 0.0),
          sn_count(2 * N_SNCAT * NT, 0.0),
          sn_mej(2 * N_SNCAT * NT, 0.0),
          sn_mpresn(2 * N_SNCAT * NT, 0.0),
          sn_mrem(2 * N_SNCAT * NT, 0.0),
          sn_mhe_sum(2 * N_SNCAT * NT, 0.0),
          sn_ep_pisn(2 * N_SNCAT * NT, 0.0),
          sn_pisn_mhe(N_MHE, 0.0),
          sn_ppisn_mhe(N_MHE, 0.0) {}

    void add(const Accum& o) {
        M_bin_formed += o.M_bin_formed;
        M_sin_formed += o.M_sin_formed;
        n_bin_evolved += o.n_bin_evolved;
        n_sin_evolved += o.n_sin_evolved;
        n_bin_subtrack += o.n_bin_subtrack;
        n_bin_both_sub += o.n_bin_both_sub;
        n_bin_failed += o.n_bin_failed;
        n_sin_failed += o.n_sin_failed;
        n_zams_resampled += o.n_zams_resampled;
        n_xrb_binaries += o.n_xrb_binaries;
        n_hmxb_binaries += o.n_hmxb_binaries;
        dm_jit_sum += o.dm_jit_sum;
        dm_act_sum += o.dm_act_sum;
        auto acc_v = [](std::vector<double>& a, const std::vector<double>& b) {
            for (size_t i = 0; i < a.size(); ++i) a[i] += b[i];
        };
        acc_v(dLdE_edd, o.dLdE_edd);
        acc_v(dLdE_hmxb_edd, o.dLdE_hmxb_edd);
        acc_v(dLdE_chan, o.dLdE_chan);
        acc_v(dLdE_jack_mcd, o.dLdE_jack_mcd);
        acc_v(dLdE_hmxb_jack_mcd, o.dLdE_hmxb_jack_mcd);
        acc_v(jack_05_2_sc, o.jack_05_2_sc);
        acc_v(jack_05_2_no, o.jack_05_2_no);
        acc_v(jack_05_8_sc, o.jack_05_8_sc);
        acc_v(jack_01_2_sc, o.jack_01_2_sc);
        acc_v(jack_2_10_sc, o.jack_2_10_sc);
        acc_v(jack_bol, o.jack_bol);
        acc_v(jack_hmxb_05_2_sc, o.jack_hmxb_05_2_sc);
        acc_v(jack_hmxb_05_2_no, o.jack_hmxb_05_2_no);
        acc_v(jack_hmxb_05_8_sc, o.jack_hmxb_05_8_sc);
        acc_v(jack_hmxb_01_2_sc, o.jack_hmxb_01_2_sc);
        acc_v(jack_hmxb_2_10_sc, o.jack_hmxb_2_10_sc);
        acc_v(jack_hmxb_bol, o.jack_hmxb_bol);
        acc_v(jack_mass, o.jack_mass);
        acc_v(xlf_05_2, o.xlf_05_2);
        acc_v(xrb_time_chan, o.xrb_time_chan);
        acc_v(sn_count, o.sn_count);
        acc_v(sn_mej, o.sn_mej);
        acc_v(sn_mpresn, o.sn_mpresn);
        acc_v(sn_mrem, o.sn_mrem);
        acc_v(sn_mhe_sum, o.sn_mhe_sum);
        acc_v(sn_ep_pisn, o.sn_ep_pisn);
        acc_v(sn_pisn_mhe, o.sn_pisn_mhe);
        acc_v(sn_ppisn_mhe, o.sn_ppisn_mhe);
    }
};

static void record_sn(Accum& acc, int is_sin, Star* s, double t_ev, double weight) {
    auto sn_ptr = s->get_supernova();
    if (!sn_ptr) return;
    auto st = sn_ptr->get_sn_type();
    // Merged/destroyed stars (amiempty without explosion) have SNExplosionType::Unknown
    // and Mass_preSN==nullptr; calling get_preSN_Mass() on them throws sevnstd::sevnerr!
    if (st == Lookup::SNExplosionType::Unknown) return;
    auto rt = s->getp(RemnantType::ID);
    double m_pre = 0.0, m_he = 0.0, m_rem = 0.0, m_ej = 0.0, ffb = 0.0;
    try {
        m_pre = sn_ptr->get_preSN_Mass(Mass::ID);
        m_he = sn_ptr->get_preSN_Mass(MHE::ID);
        m_rem = sn_ptr->get_Mremnant();
        m_ej = sn_ptr->get_Mejected();
        ffb = sn_ptr->get_fallback_frac();
    } catch (...) {
        return;
    }

    int cat = 6;
    double e_pisn = 0.0;
    if (st == Lookup::SNExplosionType::ElectronCapture) cat = 0;
    else if (st == Lookup::SNExplosionType::PISN) {
        cat = 5;
        // Heger & Woosley (2002) scaling for M_He in [64, 133] Msun (~3e51 to ~1e53 erg)
        e_pisn = std::max(3.0, 5.0 + 1.304 * (m_he - 64.0)) * 1e51;
        // SEVN sets Mejected=0 for completely disrupted PISN; physical ejecta mass = M_preSN!
        if (m_ej <= 0.0) m_ej = m_pre;
        int mb = find_log_bin(std::max(1.0, m_he), 1.0, 400.0, N_MHE);
        if (mb >= 0) acc.sn_pisn_mhe[mb] += weight;
    } else if (st == Lookup::SNExplosionType::PPISN) {
        cat = 4;
        int mb = find_log_bin(std::max(1.0, m_he), 1.0, 400.0, N_MHE);
        if (mb >= 0) acc.sn_ppisn_mhe[mb] += weight;
    } else if (st == Lookup::SNExplosionType::CoreCollapse) {
        if (rt == Lookup::Remnants::NS_CCSN || rt == Lookup::Remnants::NS_ECSN) cat = 1;
        else if (rt == Lookup::Remnants::BH) {
            if (ffb >= 0.99 || m_ej <= 0.1) cat = 3; // direct collapse
            else cat = 2;                            // fallback CCSN leaving BH
        }
    }
    int tb = find_log_bin(std::max(t_ev, T_MIN * 1.001), T_MIN, T_MAX, NT);
    if (tb < 0) tb = 0;
    int idx = (is_sin * N_SNCAT + cat) * NT + tb;
    acc.sn_count[idx] += weight;
    acc.sn_mej[idx] += weight * std::max(0.0, m_ej);
    acc.sn_mpresn[idx] += weight * std::max(0.0, m_pre);
    acc.sn_mrem[idx] += weight * std::max(0.0, m_rem);
    acc.sn_mhe_sum[idx] += weight * std::max(0.0, m_he);
    acc.sn_ep_pisn[idx] += weight * e_pisn;
}

static std::string fmt_dbl(double x, int prec = 10) {
    std::ostringstream oss;
    oss << std::setprecision(prec) << x;
    return oss.str();
}

static Config parse_args(int argc, char** argv) {
    Config c;
    for (int i = 1; i < argc; ++i) {
        std::string s(argv[i]);
        auto eq = s.find('=');
        if (eq == std::string::npos) {
            if (s == "--dump_test") c.dump_test = true;
            else if (s == "--sn_only") c.sn_only = true;
            else if (s == "--no_tabuse_extra") c.tabuse_extra = false;
            continue;
        }
        std::string k = s.substr(0, eq), v = s.substr(eq + 1);
        if (k == "--out") c.out_json = v;
        else if (k == "--tables") c.tables = v;
        else if (k == "--tables_he") c.tables_he = v;
        else if (k == "--Z") c.Z = std::stod(v);
        else if (k == "--imf") c.imf = v;
        else if (k == "--alpha") c.alpha = std::stod(v);
        else if (k == "--mmin") c.mmin = std::stod(v);
        else if (k == "--mmax") c.mmax = std::stod(v);
        else if (k == "--mtrack_min") c.mtrack_min = std::stod(v);
        else if (k == "--f_b") c.f_b = std::stod(v);
        else if (k == "--pairing") c.pairing = v;
        else if (k == "--qmin_floor") c.qmin_floor = std::stod(v);
        else if (k == "--period_mode") c.period_mode = v;
        else if (k == "--ecc_mode") c.ecc_mode = v;
        else if (k == "--n_bin") c.n_bin = std::stoi(v);
        else if (k == "--n_sin") c.n_sin = std::stoi(v);
        else if (k == "--n_threads") c.n_threads = std::stoi(v);
        else if (k == "--n_r") c.n_r = std::stoi(v);
        else if (k == "--t_end") c.t_end = std::stod(v);
        else if (k == "--seed") c.seed = std::stoull(v);
        else if (k == "--ce_alpha") c.ce_alpha = std::stod(v);
        else if (k == "--ce_lambda") c.ce_lambda = std::stod(v);
        else if (k == "--sn_kicks") c.sn_kicks = v;
        else if (k == "--sn_kick_std") c.sn_kick_std = std::stod(v);
        else if (k == "--sn_mode") c.sn_mode = v;
        else if (k == "--sn_pisn") c.sn_pisn = v;
        else if (k == "--eddf") c.eddf = std::stod(v);
        else if (k == "--rlo_f_mt") c.rlo_f_mt = std::stod(v);
        else if (k == "--rlo_stability") c.rlo_stability = v;
        else if (k == "--rlo_mode") c.rlo_mode = v;
        else if (k == "--walpha") c.walpha = std::stod(v);
        else if (k == "--winds_mode") c.winds_mode = v;
        else if (k == "--l_min_erg") c.l_min_erg = std::stod(v);
        else if (k == "--f_sc") c.f_sc = std::stod(v);
        else if (k == "--gamma_c") c.gamma_c = std::stod(v);
    }
    return c;
}

static void write_vec(std::ostream& os, const std::vector<double>& v) {
    os << "[";
    for (size_t i = 0; i < v.size(); ++i) {
        if (i) os << ",";
        os << std::setprecision(8) << v[i];
    }
    os << "]";
}

} // namespace pc

int main(int argc, char** argv) {
    using namespace pc;
    Config cfg = parse_args(argc, argv);

    IMF imf;
    imf.name = cfg.imf;
    imf.alpha = cfg.alpha;
    imf.mmin = cfg.mmin;
    imf.mmax = cfg.mmax;
    imf.init();

    if (cfg.tables.empty()) {
        std::cerr << "Error: --tables=<path> required\n";
        return 1;
    }

    std::string dummy_list = cfg.out_json + ".dummy_list.txt";
    {
        std::ofstream dl(dummy_list);
        dl << "10.0 0.02 0.0 delayed zams 10.0 0.02 0.0 delayed zams 100.0 0.0 10.0 end\n";
    }
    // Build synthetic argv for SEVN IO
    std::vector<std::string> sargs = {
        "sevn_pop_driver",
        "-list", dummy_list,
        "-tables", cfg.tables,
        "-tables_HE", cfg.tables_he,
        "-log_level", "critical",
        "-io_logfile", "false",
        "-nthreads", std::to_string(cfg.n_threads),
        "-ce_alpha", fmt_dbl(cfg.ce_alpha),
        "-star_lambda", fmt_dbl(cfg.ce_lambda),
        "-sn_kicks", cfg.sn_kicks,
        "-sn_kick_velocity_stdev", fmt_dbl(cfg.sn_kick_std),
        "-sn_pairinstability", cfg.sn_pisn,
        "-eddington_factor", fmt_dbl(cfg.eddf),
        "-rlo_f_mass_accreted", fmt_dbl(cfg.rlo_f_mt),
        "-rlo_stability", cfg.rlo_stability,
        "-rlmode", cfg.rlo_mode,
        "-wmode", cfg.winds_mode,
        "-w_alpha", fmt_dbl(cfg.walpha),
        "-tabuse_rhe", cfg.tabuse_extra ? "true" : "false",
        "-tabuse_rco", cfg.tabuse_extra ? "true" : "false",
        "-tabuse_envconv", cfg.tabuse_extra ? "true" : "false",
        "-ts_check_spin", "false",
        "-initerror_stop", "false",
        "-rseed", "false"
    };
    if (cfg.tables_he.empty()) {
        auto it = std::find(sargs.begin(), sargs.end(), "-tables_HE");
        if (it != sargs.end()) sargs.erase(it, it + 2);
    }
    std::vector<char*> sargv;
    for (auto& a : sargs) sargv.push_back(&a[0]);

    IO sevnio(static_cast<int>(sargv.size()), sargv.data());
    sevnstd::SevnLogging svlog;

    // Energy & time grids
    auto E_edges = make_log_edges(E_MIN, E_MAX, NE);
    std::vector<double> E_cen(NE), dE(NE), E_erg(NE), bb_geom_pref(NE);
    for (int i = 0; i < NE; ++i) {
        E_cen[i] = std::sqrt(E_edges[i] * E_edges[i + 1]);
        dE[i] = E_edges[i + 1] - E_edges[i];
        E_erg[i] = E_cen[i] * KEV_ERG;
        double nu = E_erg[i] / H_CGS;
        bb_geom_pref[i] = (4.0 * PI * PI * (KEV_ERG / H_CGS)) * (2.0 * H_CGS / (C_CGS * C_CGS)) * nu * nu * nu;
    }
    auto T_edges = make_log_edges(T_MIN, T_MAX, NT);

    // Pre-generate reproducible initial conditions on main thread
    std::mt19937_64 rng(cfg.seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);

    struct BinIC { double m1, m2, a_rsun, e; uint64_t rseed; int bucket; };
    std::vector<BinIC> bin_ics;
    bin_ics.reserve(cfg.n_bin);

    double M_bin_total = 0.0;
    uint64_t n_subtrack = 0, n_both_sub = 0, n_resampled = 0;
    std::vector<double> jack_bin_mass(N_JACK, 0.0);
    std::vector<double> extra_singles; // primaries whose companion is < mtrack_min (for SN accounting!)

    double z_str_val = cfg.Z;
    std::string z_str = fmt_dbl(z_str_val, 12);
    std::string tend_str = fmt_dbl(cfg.t_end, 10);

    for (int i = 0; i < cfg.n_bin; ++i) {
        int bkt = i % N_JACK;
        double m1, m2;
        if (cfg.pairing == "random_imf") {
            m1 = imf.sample(rng);
            m2 = imf.sample(rng);
            if (m2 > m1) std::swap(m1, m2);
        } else {
            m1 = imf.sample(rng);
            double qlo = std::max(cfg.qmin_floor, imf.mmin / m1);
            if (qlo > 1.0) qlo = 1.0;
            double q = qlo + U(rng) * (1.0 - qlo);
            m2 = q * m1;
            if (m2 > m1) std::swap(m1, m2);
        }
        M_bin_total += (m1 + m2);
        jack_bin_mass[bkt] += (m1 + m2);

        if (m1 < cfg.mtrack_min) {
            n_both_sub++;
            continue;
        }
        if (m2 < cfg.mtrack_min) {
            n_subtrack++;
            extra_singles.push_back(m1);
            continue;
        }

        // Draw orbital period & eccentricity ensuring no ZAMS contact (up to 25 resamples)
        double r1 = std::pow(m1, 0.6), r2 = std::pow(m2, 0.6); // approximate ZAMS radii [Rsun]
        double a_rsun = 100.0, e = 0.0;
        bool ok = false;
        for (int tr = 0; tr < 25; ++tr) {
            double lp = (cfg.period_mode == "sana")
                      ? sample_sana_logp(rng, cfg.logp_min, cfg.logp_max)
                      : (cfg.logp_min + U(rng) * (cfg.logp_max - cfg.logp_min));
            double P_yr = std::pow(10.0, lp) / 365.25;
            // Kepler III: a/AU = ((M1+M2)*P_yr^2)^(1/3), 1 AU = 215.032 Rsun
            a_rsun = 215.032 * std::cbrt((m1 + m2) * P_yr * P_yr);
            if (cfg.ecc_mode == "thermal") e = std::sqrt(U(rng)) * 0.99;
            else if (cfg.ecc_mode == "sana") e = sample_sana_ecc(rng);
            else e = 0.0;
            if (a_rsun * (1.0 - e) > 1.05 * (r1 + r2)) {
                ok = true;
                if (tr > 0) n_resampled++;
                break;
            }
        }
        if (!ok) {
            e = 0.0;
            a_rsun = std::max(a_rsun, 1.5 * (r1 + r2));
            n_resampled++;
        }
        bin_ics.push_back({m1, m2, a_rsun, e, rng(), bkt});
    }

    // Single-star sample (representing the (1 - f_b) fraction of stars NOT in binaries!)
    double w_sin_per_bin_star = (cfg.f_b > 0.0 && cfg.f_b < 1.0)
        ? (2.0 * (1.0 - cfg.f_b) / cfg.f_b) * (static_cast<double>(cfg.n_bin) / std::max(1, cfg.n_sin))
        : 0.0;
    struct SinIC { double m; uint64_t rseed; double weight; };
    std::vector<SinIC> sin_ics;
    double M_sin_total = 0.0;
    if (w_sin_per_bin_star > 0.0 && cfg.n_sin > 0) {
        sin_ics.reserve(cfg.n_sin + extra_singles.size());
        for (int i = 0; i < cfg.n_sin; ++i) {
            double m = imf.sample(rng);
            M_sin_total += w_sin_per_bin_star * m;
            if (m >= cfg.mtrack_min) sin_ics.push_back({m, rng(), w_sin_per_bin_star});
        }
    }
    for (double m : extra_singles) {
        sin_ics.push_back({m, rng(), 1.0});
    }

    // Evolve binaries in parallel (OpenMP, max cfg.n_threads)
    std::vector<Accum> thread_acc(cfg.n_threads);
    auto t0_wall = std::chrono::steady_clock::now();

    #pragma omp parallel num_threads(cfg.n_threads)
    {
        int tid = omp_get_thread_num();
        Accum& acc = thread_acc[tid];
        std::vector<double> L_E_tmp(NE, 0.0);

        #pragma omp for schedule(dynamic, 128)
        for (size_t i = 0; i < bin_ics.size(); ++i) {
            const auto& ic = bin_ics[i];
            std::vector<std::string> params{
                fmt_dbl(ic.m1, 8), z_str, "0.0", cfg.sn_mode, "zams",
                fmt_dbl(ic.m2, 8), z_str, "0.0", cfg.sn_mode, "zams",
                fmt_dbl(ic.a_rsun, 8), fmt_dbl(ic.e, 8), tend_str, "end"
            };
            utilities::mtrand.seed(ic.rseed);
            bool saw_xrb = false;
            bool saw_hmxb = false;
            bool sn_done[2] = {false, false};
            try {
                Binstar binary(&sevnio, params, i, ic.rseed);
                int max_steps = 50000;
                int zero_dt_streak = 0;
                for (int step = 0; step < max_steps; ++step) {
                    if (binary.breaktrigger()) break;
                    double t_prev = binary.getp(BWorldtime::ID);
                    if (t_prev >= cfg.t_end) break;

                    binary.evolve();
                    double t_now = binary.getp(BWorldtime::ID);
                    double dt_myr = t_now - t_prev;
                    double t_mid = 0.5 * (t_prev + t_now);

                    // Record SN events (NOTE: do NOT require !amiremnant_0(), because SEVN sets
                    // amiremnant_0()=1 on the PISN destruction step! sn_done[] prevents double counting.)
                    for (int k = 0; k < 2; ++k) {
                        Star* s = binary.getstar(k);
                        if (!sn_done[k] && (s->amiremnant() || s->amiempty())) {
                            sn_done[k] = true;
                            record_sn(acc, 0, s, t_now, 1.0);
                        }
                    }

                    if (binary.broken || binary.onesurvived || binary.empty) break;
                    // Once both stars are remnants (or empty), no more XRBs or SNe
                    if (binary.getstar(0)->amiremnant() && binary.getstar(1)->amiremnant()) break;
                    if (cfg.sn_only) continue;
                    if (dt_myr <= 0.0) {
                        if (++zero_dt_streak > 20) break;
                        continue;
                    }
                    zero_dt_streak = 0;

                    double a_rsun = binary.getp(Semimajor::ID);
                    if (a_rsun <= 0.0 || !std::isfinite(a_rsun)) continue;

                    double dt_yr = dt_myr * 1e6;
                    int tb = find_log_bin(std::max(t_mid, T_MIN * 1.001), T_MIN, T_MAX, NT);
                    if (tb < 0) tb = 0;

                    // Check each component as potential accreting compact object
                    for (int k = 0; k < 2; ++k) {
                        Star* co = binary.getstar(k);
                        Star* dn = binary.getstar(1 - k);
                        if (!co->amiCompact() || !co->amiCompact_0()) continue;
                        if (dn->amiremnant() || dn->amiempty() || dn->getp(RemnantType::ID) == Lookup::Remnants::Zombie) continue;

                        double mdot_rlo = std::max(0.0, co->getp(dMRLOdt::ID));       // Msun/Myr
                        double mdot_wind = std::max(0.0, co->getp(dMaccwinddt::ID));  // Msun/Myr
                        double mdot_tot = mdot_rlo + mdot_wind;
                        double dm_act = std::max(0.0, co->getp(Mass::ID) - co->getp_0(Mass::ID));
                        acc.dm_jit_sum += mdot_tot * dt_myr;
                        acc.dm_act_sum += dm_act;

                        // If JIT reports zero while mass actually grew, fall back to dm_act/dt
                        if (mdot_tot <= 0.0) {
                            if (dm_act > 0.0) mdot_tot = dm_act / dt_myr;
                            else continue;
                        }

                        double m_co = co->getp(Mass::ID);
                        double m_dn = dn->getp(Mass::ID);
                        if (m_co <= 0.0 || m_dn <= 0.0) continue;

                        double M_cgs = m_co * MSUN_CGS;
                        double mdot_gs = mdot_tot * MSUN_MYR_TO_GS;
                        bool is_bh = co->amiBH();
                        double R_isco = 6.0 * G_CGS * M_cgs / (C_CGS * C_CGS);
                        double R_in = is_bh ? R_isco : std::max(R_isco, 1.2e6); // 12 km NS
                        double eta = G_CGS * M_cgs / (2.0 * R_in * C_CGS * C_CGS);
                        if (!is_bh) eta = std::min(eta, 0.2);

                        double X_dn = dn->aminakedhelium() ? 0.0 : 0.76;
                        double kappa_T = 0.2 * (1.0 + X_dn);
                        double L_edd = 4.0 * PI * G_CGS * M_cgs * C_CGS / kappa_T;
                        double mdot_edd = L_edd / (eta * C_CGS * C_CGS);

                        double L_bol_est = eta * mdot_gs * C_CGS * C_CGS;
                        if (L_bol_est < cfg.l_min_erg) continue;

                        double q_acc = m_co / m_dn;
                        double R_rl = eggleton_rl_frac(q_acc) * a_rsun * RSUN_CGS;
                        double R_out = std::max(10.0 * R_in, 0.9 * R_rl);

                        bool is_rlo = (mdot_rlo >= mdot_wind);
                        bool is_hmxb = (m_dn >= 5.0);
                        int chan = 0;
                        if (is_hmxb) {
                            if (is_bh) chan = is_rlo ? 0 : 1;
                            else       chan = is_rlo ? 2 : 3;
                            saw_hmxb = true;
                        } else {
                            chan = is_bh ? 4 : 5;
                        }

                        saw_xrb = true;
                        acc.xrb_time_chan[chan] += dt_myr;

                        for (int em = 0; em < N_EDD; ++em) {
                            double L_bol = 0.0;
                            compute_mcd_spectrum(M_cgs, mdot_gs, R_in, R_out, mdot_edd, L_edd, eta, em,
                                                 E_erg, bb_geom_pref, cfg.n_r, L_E_tmp, L_bol);
                            int base_e = (em * NT + tb) * NE;
                            for (int ie = 0; ie < NE; ++ie) {
                                double v = L_E_tmp[ie] * dt_yr;
                                acc.dLdE_edd[base_e + ie] += v;
                                if (is_hmxb) acc.dLdE_hmxb_edd[base_e + ie] += v;
                            }
                            if (em == 1) { // slim = fiducial
                                int base_c = (chan * NT + tb) * NE;
                                int base_j = ic.bucket * NE;
                                double l052_no = 0.0;
                                for (int ie = 0; ie < NE; ++ie) {
                                    double v = L_E_tmp[ie] * dt_yr;
                                    acc.dLdE_chan[base_c + ie] += v;
                                    acc.dLdE_jack_mcd[base_j + ie] += v;
                                    if (is_hmxb) acc.dLdE_hmxb_jack_mcd[base_j + ie] += v;
                                    if (E_cen[ie] >= 0.5 && E_cen[ie] <= 2.0) l052_no += L_E_tmp[ie] * dE[ie];
                                }
                                acc.jack_05_2_no[ic.bucket] += l052_no * dt_yr;
                                acc.jack_bol[ic.bucket] += L_bol * dt_yr;
                                if (is_hmxb) {
                                    acc.jack_hmxb_05_2_no[ic.bucket] += l052_no * dt_yr;
                                    acc.jack_hmxb_bol[ic.bucket] += L_bol * dt_yr;
                                }
                                if (l052_no >= 1e34) {
                                    int lb = find_log_bin(l052_no, 1e34, 1e42, N_LBIN);
                                    if (lb >= 0) acc.xlf_05_2[lb] += dt_yr;
                                }
                            }
                        }
                    }
                    if (t_now >= cfg.t_end) break;
                }
                if (saw_xrb) acc.n_xrb_binaries++;
                if (saw_hmxb) acc.n_hmxb_binaries++;
                acc.n_bin_evolved++;
            } catch (...) {
                acc.n_bin_failed++;
            }
        }

        // Single stars (for exact SN rate!)
        #pragma omp for schedule(dynamic, 256)
        for (size_t i = 0; i < sin_ics.size(); ++i) {
            const auto& sic = sin_ics[i];
            std::vector<std::string> sparams{
                fmt_dbl(sic.m, 8), z_str, "0.0", cfg.sn_mode, "zams", tend_str, "end"
            };
            utilities::mtrand.seed(sic.rseed);
            try {
                Star star(&sevnio, sparams, i, false, sic.rseed);
                bool sn_done = false;
                for (int step = 0; step < 50000; ++step) {
                    if (star.breaktrigger()) break;
                    double t_prev = star.getp(Worldtime::ID);
                    if (t_prev >= cfg.t_end) break;
                    star.evolve();
                    double t_now = star.getp(Worldtime::ID);
                    if (!sn_done && (star.amiremnant() || star.amiempty())) {
                        sn_done = true;
                        record_sn(acc, 1, &star, t_now, sic.weight);
                        break;
                    }
                }
                acc.n_sin_evolved++;
            } catch (...) {
                acc.n_sin_failed++;
            }
        }
    }

    auto t1_wall = std::chrono::steady_clock::now();
    double wall_s = std::chrono::duration<double>(t1_wall - t0_wall).count();

    // Reduce thread accumulators
    Accum tot;
    for (int t = 0; t < cfg.n_threads; ++t) tot.add(thread_acc[t]);
    tot.M_bin_formed = M_bin_total;
    tot.M_sin_formed = M_sin_total;
    tot.n_bin_subtrack = n_subtrack;
    tot.n_bin_both_sub = n_both_sub;
    tot.n_zams_resampled = n_resampled;
    double M_tot = M_bin_total + M_sin_total;
    // Scale jackknife mass buckets by total / binary ratio so bucket L_X/SFR is exact
    double m_scale = M_tot / std::max(M_bin_total, 1e-99);
    for (int b = 0; b < N_JACK; ++b) tot.jack_mass[b] = jack_bin_mass[b] * m_scale;

    // Apply exact linear SIMPL Comptonization once to each of the N_JACK buckets
    for (int b = 0; b < N_JACK; ++b) {
        std::vector<double> spec(tot.dLdE_jack_mcd.begin() + b * NE,
                                 tot.dLdE_jack_mcd.begin() + (b + 1) * NE);
        tot.jack_05_2_sc[b] = integrate_band_simpl(spec, E_cen, dE, 0.5, 2.0, cfg.f_sc, cfg.gamma_c);
        tot.jack_05_8_sc[b] = integrate_band_simpl(spec, E_cen, dE, 0.5, 8.0, cfg.f_sc, cfg.gamma_c);
        tot.jack_01_2_sc[b] = integrate_band_simpl(spec, E_cen, dE, 0.1, 2.0, cfg.f_sc, cfg.gamma_c);
        tot.jack_2_10_sc[b] = integrate_band_simpl(spec, E_cen, dE, 2.0, 10.0, cfg.f_sc, cfg.gamma_c);

        std::vector<double> spec_h(tot.dLdE_hmxb_jack_mcd.begin() + b * NE,
                                   tot.dLdE_hmxb_jack_mcd.begin() + (b + 1) * NE);
        tot.jack_hmxb_05_2_sc[b] = integrate_band_simpl(spec_h, E_cen, dE, 0.5, 2.0, cfg.f_sc, cfg.gamma_c);
        tot.jack_hmxb_05_8_sc[b] = integrate_band_simpl(spec_h, E_cen, dE, 0.5, 8.0, cfg.f_sc, cfg.gamma_c);
        tot.jack_hmxb_01_2_sc[b] = integrate_band_simpl(spec_h, E_cen, dE, 0.1, 2.0, cfg.f_sc, cfg.gamma_c);
        tot.jack_hmxb_2_10_sc[b] = integrate_band_simpl(spec_h, E_cen, dE, 2.0, 10.0, cfg.f_sc, cfg.gamma_c);
    }

    // Write compact JSON output
    std::ofstream os(cfg.out_json);
    os << "{\n";
    os << "  \"config\": {\n";
    os << "    \"Z\": " << fmt_dbl(cfg.Z, 12) << ",\n";
    os << "    \"imf\": \"" << cfg.imf << "\",\n";
    os << "    \"alpha\": " << fmt_dbl(imf.alpha, 6) << ",\n";
    os << "    \"mmin\": " << fmt_dbl(imf.mmin, 6) << ",\n";
    os << "    \"mmax\": " << fmt_dbl(imf.mmax, 6) << ",\n";
    os << "    \"mtrack_min\": " << fmt_dbl(cfg.mtrack_min, 6) << ",\n";
    os << "    \"f_b\": " << fmt_dbl(cfg.f_b, 6) << ",\n";
    os << "    \"pairing\": \"" << cfg.pairing << "\",\n";
    os << "    \"period_mode\": \"" << cfg.period_mode << "\",\n";
    os << "    \"ecc_mode\": \"" << cfg.ecc_mode << "\",\n";
    os << "    \"n_bin\": " << cfg.n_bin << ",\n";
    os << "    \"n_sin\": " << cfg.n_sin << ",\n";
    os << "    \"n_threads\": " << cfg.n_threads << ",\n";
    os << "    \"n_r\": " << cfg.n_r << ",\n";
    os << "    \"t_end_Myr\": " << fmt_dbl(cfg.t_end, 8) << ",\n";
    os << "    \"seed\": " << cfg.seed << ",\n";
    os << "    \"ce_alpha\": " << fmt_dbl(cfg.ce_alpha, 6) << ",\n";
    os << "    \"ce_lambda\": " << fmt_dbl(cfg.ce_lambda, 6) << ",\n";
    os << "    \"sn_kicks\": \"" << cfg.sn_kicks << "\",\n";
    os << "    \"sn_kick_std\": " << fmt_dbl(cfg.sn_kick_std, 6) << ",\n";
    os << "    \"sn_mode\": \"" << cfg.sn_mode << "\",\n";
    os << "    \"sn_pisn\": \"" << cfg.sn_pisn << "\",\n";
    os << "    \"eddf\": " << fmt_dbl(cfg.eddf, 6) << ",\n";
    os << "    \"rlo_f_mt\": " << fmt_dbl(cfg.rlo_f_mt, 6) << ",\n";
    os << "    \"rlo_stability\": \"" << cfg.rlo_stability << "\",\n";
    os << "    \"rlo_mode\": \"" << cfg.rlo_mode << "\",\n";
    os << "    \"walpha\": " << fmt_dbl(cfg.walpha, 6) << ",\n";
    os << "    \"winds_mode\": \"" << cfg.winds_mode << "\",\n";
    os << "    \"f_sc\": " << fmt_dbl(cfg.f_sc, 6) << ",\n";
    os << "    \"gamma_c\": " << fmt_dbl(cfg.gamma_c, 6) << ",\n";
    os << "    \"tables\": \"" << cfg.tables << "\"\n";
    os << "  },\n";
    os << "  \"stats\": {\n";
    os << "    \"wall_s\": " << fmt_dbl(wall_s, 6) << ",\n";
    os << "    \"M_bin_formed\": " << fmt_dbl(tot.M_bin_formed, 10) << ",\n";
    os << "    \"M_sin_formed\": " << fmt_dbl(tot.M_sin_formed, 10) << ",\n";
    os << "    \"M_total_formed\": " << fmt_dbl(M_tot, 10) << ",\n";
    os << "    \"mean_mass_analytic\": " << fmt_dbl(imf.mean_mass_analytic(), 8) << ",\n";
    os << "    \"n_bin_evolved\": " << tot.n_bin_evolved << ",\n";
    os << "    \"n_sin_evolved\": " << tot.n_sin_evolved << ",\n";
    os << "    \"n_bin_subtrack\": " << tot.n_bin_subtrack << ",\n";
    os << "    \"n_bin_both_sub\": " << tot.n_bin_both_sub << ",\n";
    os << "    \"n_bin_failed\": " << tot.n_bin_failed << ",\n";
    os << "    \"n_sin_failed\": " << tot.n_sin_failed << ",\n";
    os << "    \"n_zams_resampled\": " << tot.n_zams_resampled << ",\n";
    os << "    \"n_xrb_binaries\": " << tot.n_xrb_binaries << ",\n";
    os << "    \"n_hmxb_binaries\": " << tot.n_hmxb_binaries << ",\n";
    os << "    \"dm_jit_sum\": " << fmt_dbl(tot.dm_jit_sum, 8) << ",\n";
    os << "    \"dm_act_sum\": " << fmt_dbl(tot.dm_act_sum, 8) << "\n";
    os << "  },\n";
    os << "  \"E_edges_keV\": "; write_vec(os, E_edges); os << ",\n";
    os << "  \"E_cen_keV\": "; write_vec(os, E_cen); os << ",\n";
    os << "  \"T_edges_Myr\": "; write_vec(os, T_edges); os << ",\n";
    os << "  \"jack_mass\": "; write_vec(os, tot.jack_mass); os << ",\n";
    os << "  \"jack_05_2_sc\": "; write_vec(os, tot.jack_05_2_sc); os << ",\n";
    os << "  \"jack_05_2_no\": "; write_vec(os, tot.jack_05_2_no); os << ",\n";
    os << "  \"jack_05_8_sc\": "; write_vec(os, tot.jack_05_8_sc); os << ",\n";
    os << "  \"jack_01_2_sc\": "; write_vec(os, tot.jack_01_2_sc); os << ",\n";
    os << "  \"jack_2_10_sc\": "; write_vec(os, tot.jack_2_10_sc); os << ",\n";
    os << "  \"jack_bol\": "; write_vec(os, tot.jack_bol); os << ",\n";
    os << "  \"jack_hmxb_05_2_sc\": "; write_vec(os, tot.jack_hmxb_05_2_sc); os << ",\n";
    os << "  \"jack_hmxb_05_2_no\": "; write_vec(os, tot.jack_hmxb_05_2_no); os << ",\n";
    os << "  \"jack_hmxb_05_8_sc\": "; write_vec(os, tot.jack_hmxb_05_8_sc); os << ",\n";
    os << "  \"jack_hmxb_01_2_sc\": "; write_vec(os, tot.jack_hmxb_01_2_sc); os << ",\n";
    os << "  \"jack_hmxb_2_10_sc\": "; write_vec(os, tot.jack_hmxb_2_10_sc); os << ",\n";
    os << "  \"jack_hmxb_bol\": "; write_vec(os, tot.jack_hmxb_bol); os << ",\n";
    os << "  \"dLdE_jack_mcd_flat\": "; write_vec(os, tot.dLdE_jack_mcd); os << ",\n";
    os << "  \"dLdE_hmxb_jack_mcd_flat\": "; write_vec(os, tot.dLdE_hmxb_jack_mcd); os << ",\n";
    os << "  \"xrb_time_chan_Myr\": "; write_vec(os, tot.xrb_time_chan); os << ",\n";
    os << "  \"xlf_05_2_yr\": "; write_vec(os, tot.xlf_05_2); os << ",\n";
    os << "  \"dLdE_edd_flat\": "; write_vec(os, tot.dLdE_edd); os << ",\n";
    os << "  \"dLdE_hmxb_edd_flat\": "; write_vec(os, tot.dLdE_hmxb_edd); os << ",\n";
    os << "  \"dLdE_chan_flat\": "; write_vec(os, tot.dLdE_chan); os << ",\n";
    os << "  \"sn_count_flat\": "; write_vec(os, tot.sn_count); os << ",\n";
    os << "  \"sn_mej_flat\": "; write_vec(os, tot.sn_mej); os << ",\n";
    os << "  \"sn_mpresn_flat\": "; write_vec(os, tot.sn_mpresn); os << ",\n";
    os << "  \"sn_mrem_flat\": "; write_vec(os, tot.sn_mrem); os << ",\n";
    os << "  \"sn_mhe_sum_flat\": "; write_vec(os, tot.sn_mhe_sum); os << ",\n";
    os << "  \"sn_ep_pisn_flat\": "; write_vec(os, tot.sn_ep_pisn); os << ",\n";
    os << "  \"sn_pisn_mhe\": "; write_vec(os, tot.sn_pisn_mhe); os << ",\n";
    os << "  \"sn_ppisn_mhe\": "; write_vec(os, tot.sn_ppisn_mhe); os << "\n";
    os << "}\n";
    os.close();

    // Summary stdout line
    double sum_05_2_sc = std::accumulate(tot.jack_05_2_sc.begin(), tot.jack_05_2_sc.end(), 0.0) / M_tot;
    double sum_hmxb_05_2_sc = std::accumulate(tot.jack_hmxb_05_2_sc.begin(), tot.jack_hmxb_05_2_sc.end(), 0.0) / M_tot;
    double sum_05_8_sc = std::accumulate(tot.jack_05_8_sc.begin(), tot.jack_05_8_sc.end(), 0.0) / M_tot;
    double sum_05_2_no = std::accumulate(tot.jack_05_2_no.begin(), tot.jack_05_2_no.end(), 0.0) / M_tot;
    std::cout << "[DONE] Z=" << cfg.Z << " imf=" << cfg.imf << " n_bin=" << cfg.n_bin
              << " wall=" << wall_s << "s"
              << " n_xrb=" << tot.n_xrb_binaries
              << " n_hmxb=" << tot.n_hmxb_binaries
              << " failed=" << tot.n_bin_failed << "/" << tot.n_sin_failed
              << " L05_2(tot)=" << sum_05_2_sc
              << " L05_2(hmxb)=" << sum_hmxb_05_2_sc
              << " L05_8(tot)=" << sum_05_8_sc
              << " dm_ratio=" << (tot.dm_act_sum > 0 ? tot.dm_jit_sum / tot.dm_act_sum : 0.0)
              << std::endl;
    return 0;
}
