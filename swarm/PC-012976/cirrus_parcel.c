/*
 * cirrus_parcel.c
 *
 * Single-core compiled Lagrangian cirrus air-parcel microphysics model with:
 *   1. Exact Murphy & Koop (2005) saturation vapor pressures (ice & supercooled water).
 *   2. Non-equilibrium aqueous solution droplet growth (Petters & Kreidenweis 2007 kappa-Kohler)
 *      with gas-kinetic correction (Zhang & Harrington 2014; Karcher 2026 Eq. 3) and
 *      water-activity homogeneous freezing (Koop et al. 2000).
 *   3. Heterogeneous ice nucleation on 5 INP modes (Beer et al. 2024 Table 1:
 *      DU deposition, AmSu, glPOM, DU immersion, BC), supporting onset, central,
 *      continuous-spectrum, and cirrus-seeding modes.
 *   4. Moving-center Lagrangian ice crystal cohorts (separate hom & het origin tracking)
 *      with gas-kinetic + Howell thermal-conduction depositional growth/sublimation
 *      solved via exact mass-conserving implicit backward Euler (Jacobson 2005).
 *   5. Optional gravitational sedimentation sink (Abraham/Mitchell drag, smooth all Re)
 *      and low-frequency MTF damping (Karcher 2026 Eq. 16).
 *   6. Stochastic non-orographic gravity-wave vertical wind forcing:
 *        w_mode 0: constant w0
 *        w_mode 1: OU30 (Gaussian, exponential ACF, Bartosch 2001 exact)
 *        w_mode 2: KP19 (Laplacian boxcar, triangular ACF, Karcher & Podglajen 2019)
 *        w_mode 3: FL21 (Laplacian SDE, exponential ACF, Farah & Lindner 2021)
 *        w_mode 4: N-filtered Laplacian (4th-order Butterworth-like LPF at f_c = N/(2*pi))
 *        w_mode 5: Stretched-exponential boxcar (intermittency shape beta, unit-scaled sigma_w)
 *        w_mode 6: Two-state Markov wave-packet bursting (Laplacian in quiescent/burst states)
 *        w_mode 7: Baseline OU (sigma_ref) + KP19 non-orographic GW superposition
 *
 * Compile:
 *   gcc -O3 -shared -fPIC -Wall -Wextra -o libcirrus.so cirrus_parcel.c -lm
 */

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Physical constants (SI) */
static const double G_ACC   = 9.80665;
static const double C_P     = 1004.64;
static const double R_D     = 287.05;
static const double R_V     = 461.50;
static const double EPS_W   = 287.05 / 461.50;
static const double L_S     = 2.834e6;
static const double L_V     = 2.501e6;
static const double RHO_I   = 917.0;
static const double RHO_W   = 1000.0;
static const double A_W_KEL = 1.0e-9;  /* Kelvin coeff water [m], Karcher 2026 */
static const double A_I_KEL = 2.0e-9;  /* Kelvin coeff ice [m], Karcher 2026 */

#define MAX_DBIN 128
#define MAX_NR   640
#define N_HET    5
static const double BIN_R_LO = 10.0e-9;   /* 10 nm minimum ice radius */
static const double BIN_R_HI = 500.0e-6;  /* 500 um maximum ice radius */

/* SplitMix64 + xoshiro256** PRNG (deterministic per trajectory seed) */
typedef struct { uint64_t s[4]; } rng_t;

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static inline void rng_seed(rng_t *r, uint64_t seed) {
    uint64_t x = seed + 0x123456789abcdef0ULL;
    for (int i = 0; i < 4; i++) r->s[i] = splitmix64(&x);
}
static inline uint64_t rotl(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}
static inline uint64_t rng_u64(rng_t *r) {
    const uint64_t result = rotl(r->s[1] * 5, 7) * 9;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0]; r->s[3] ^= r->s[1]; r->s[1] ^= r->s[2]; r->s[0] ^= r->s[3];
    r->s[2] ^= t; r->s[3] = rotl(r->s[3], 45);
    return result;
}
static inline double rng_u01(rng_t *r) {
    return (rng_u64(r) >> 11) * (1.0 / 9007199254740992.0);
}
static inline double rng_u01_pos(rng_t *r) {
    double u = rng_u01(r);
    return (u < 1e-15) ? 1e-15 : u;
}
static inline double rng_normal(rng_t *r) {
    double u1 = rng_u01_pos(r);
    double u2 = rng_u01(r);
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}
static inline double rng_laplace(rng_t *r, double sigma) {
    double b = sigma / M_SQRT2;
    double sgn = (rng_u01(r) < 0.5) ? -1.0 : 1.0;
    return sgn * (-b * log(rng_u01_pos(r)));
}
/* Gamma(a, 1) via Marsaglia & Tsang (for a >= 1) and boost for a < 1 */
static double rng_gamma(rng_t *r, double a) {
    if (a < 1.0) {
        double u = rng_u01_pos(r);
        return rng_gamma(r, a + 1.0) * pow(u, 1.0 / a);
    }
    double d = a - 1.0 / 3.0;
    double c = 1.0 / sqrt(9.0 * d);
    for (;;) {
        double x = rng_normal(r);
        double v = 1.0 + c * x;
        if (v <= 0.0) continue;
        v = v * v * v;
        double u = rng_u01_pos(r);
        if (u < 1.0 - 0.0331 * x * x * x * x) return d * v;
        if (log(u) < 0.5 * x * x + d * (1.0 - v + log(v))) return d * v;
    }
}
/* Symmetric stretched exponential p(w) ~ exp(-(|w|/c)^beta), normalized to Var(w)=sigma^2 */
static inline double rng_stretched_exp(rng_t *r, double sigma, double beta) {
    if (fabs(beta - 2.0) < 1e-6) return sigma * rng_normal(r);
    if (fabs(beta - 1.0) < 1e-6) return rng_laplace(r, sigma);
    /* |w|/c ~ Gamma(1/beta, 1)^(1/beta), Var(|w|/c) = Gamma(3/beta)/Gamma(1/beta) */
    double var_unit = tgamma(3.0 / beta) / tgamma(1.0 / beta);
    double c = sigma / sqrt(var_unit);
    double g = rng_gamma(r, 1.0 / beta);
    double sgn = (rng_u01(r) < 0.5) ? -1.0 : 1.0;
    return sgn * c * pow(g, 1.0 / beta);
}

/* Thermodynamics: Murphy & Koop (2005) */
static inline double e_ice_mk(double T) {
    if (T < 110.0) T = 110.0;
    if (T > 273.15) T = 273.15;
    return exp(9.550426 - 5723.265 / T + 3.53068 * log(T) - 0.00728332 * T);
}
static inline double e_liq_mk(double T) {
    if (T < 123.0) T = 123.0;
    if (T > 332.0) T = 332.0;
    return exp(54.842763 - 6763.22 / T - 4.21 * log(T) + 0.000367 * T
               + tanh(0.0415 * (T - 218.8))
                 * (53.878 - 1331.22 / T - 9.44523 * log(T) + 0.014025 * T));
}
/* Koop et al. (2000) J_hom [m^-3 s^-1] */
static inline double J_hom_koop(double daw) {
    if (daw <= 0.255) return 0.0;
    double x = (daw > 0.34) ? 0.34 : daw;
    double log10J = -906.7 + 8502.0 * x - 26924.0 * x * x + 29180.0 * x * x * x;
    if (log10J < -30.0) return 0.0;
    if (log10J > 16.0) log10J = 16.0;
    return exp(2.3025850929940457 * (log10J + 6.0)); /* cm^-3 s^-1 -> m^-3 s^-1 */
}

/* Diffusivity, thermal conductivity, viscosity */
static inline double diff_vapor(double T, double P) {
    return 2.11e-5 * pow(T / 273.15, 1.94) * (101325.0 / P);
}
static inline double k_air(double T) {
    return 4.39e-3 + 7.1e-5 * T;
}
static inline double mu_air(double T) {
    return 1.718e-5 * pow(T / 273.15, 0.7);
}

/* Fuchs-Sutugin / Zhang & Harrington (2014) gas-kinetic correction factor */
static inline double beta_kin(double r, double Dv, double T, double alpha) {
    double vbar = sqrt(8.0 * R_V * T / M_PI);
    double ell  = 4.0 * Dv / vbar;   /* = Dv * sqrt(2*pi/(R_v*T)) */
    double lam  = 3.0 * Dv / vbar;
    double rr   = (r < 1e-10) ? 1e-10 : r;
    return 1.0 / (rr / (rr + lam) + ell / (alpha * rr));
}
/* Thermal kinetic factor */
static inline double beta_therm(double r, double Ka, double rho_a, double T, double alpha_t) {
    double vbar_a = sqrt(8.0 * R_D * T / M_PI);
    double ell_t  = 4.0 * Ka / (rho_a * C_P * vbar_a);
    double lam_t  = 3.0 * Ka / (rho_a * C_P * vbar_a);
    double rr     = (r < 1e-10) ? 1e-10 : r;
    return 1.0 / (rr / (rr + lam_t) + ell_t / (alpha_t * rr));
}
/* Abraham (1970) / Mitchell (1996) terminal velocity for volume-equivalent ice spheres */
static inline double v_term_ice(double r, double T, double P) {
    if (r < 1e-9) return 0.0;
    double rho_a = P / (R_D * T);
    double mu = mu_air(T);
    double D = 2.0 * r;
    /* Davies number X = (4/3) * g * rho_a * (rho_i - rho_a) * D^3 / mu^2 */
    double X = (4.0 / 3.0) * G_ACC * rho_a * (RHO_I - rho_a) * D * D * D / (mu * mu);
    const double C0 = 0.292;
    const double d0 = 9.06;
    double sq = sqrt(1.0 + 4.0 * sqrt(X) / (d0 * d0 * sqrt(C0))) - 1.0;
    double Re = 0.25 * d0 * d0 * sq * sq;
    double vt = Re * mu / (rho_a * D);
    /* Cunningham slip correction for submicron crystals */
    double lam_a = 6.6e-8 * (101325.0 / P) * (T / 293.15);
    double cc = 1.0 + (lam_a / r) * (1.257 + 0.4 * exp(-1.1 * r / lam_a));
    vt *= cc;
    return (vt > 2.0) ? 2.0 : vt;
}

/* Input configuration struct (passed from Python via ctypes) */
typedef struct {
    /* Initial atmospheric state */
    double T0;           /* Initial temperature [K] */
    double P0;           /* Initial pressure [Pa] */
    double Si0;          /* Initial ice saturation ratio [-] */

    /* Aqueous background aerosol (lognormal) */
    double N_aer;        /* Total number conc [m^-3] (e.g. 5e8 = 500 cm^-3) */
    double r_dry;        /* Dry modal radius [m] (e.g. 20e-9) */
    double sigma_g;      /* Geometric std dev [-] (e.g. 1.5) */
    double kappa;        /* Hygroscopicity parameter [-] (e.g. 0.5) */
    int    n_dbin;       /* Number of droplet size bins (<= MAX_DBIN) */
    int    use_eq_drop;  /* 0 = explicit kinetic droplets, 1 = equilibrium water activity */

    /* Ice microphysics */
    double alpha_d;      /* Ice deposition coeff [-] (e.g. 0.7) */
    double alpha_w;      /* Liquid condensation coeff [-] (e.g. 1.0) */
    double r0_het;       /* Initial nucleated het crystal radius [m] (e.g. 0.5e-6) */
    int    max_coh;      /* Max Lagrangian ice cohorts (<= MAX_COH) */
    int    enable_lh;    /* 1 = include latent heating in dT/dt, 0 = adiabatic only */
    double dz_col;       /* Column depth for sedimentation [m] (0 = closed parcel) */

    /* Heterogeneous INP modes (Beer et al. 2024 Table 1 order):
       0: DU_dep, 1: AmSu, 2: glPOM, 3: DU_imm, 4: BC */
    double N_pot[N_HET]; /* Potential INP conc [m^-3] at initial P0, T0 */
    double Sc_het[N_HET];
    double fact_on[N_HET];
    double fact_cen[N_HET];
    int    het_mode;     /* -1: pure HOM, 0: onset, 1: central, 2: continuous ramp, 3: seed */
    double seed_N;       /* Used if het_mode == 3 [m^-3] */
    double seed_Sc;      /* Default 1.05 */

    /* Wave forcing */
    int    w_mode;       /* 0..7 as documented */
    double w_bg;         /* Constant background/synoptic updraft [m/s] */
    double sigma_w;      /* GW vertical wind std dev [m/s] */
    double t_a;          /* Autocorrelation time [s] (e.g. 135 s) */
    double N_bv;         /* Brunt-Vaisala angular freq [rad/s] (for w_mode=4) */
    double beta_se;      /* Stretched-exp shape parameter (for w_mode=5) */
    double burst_p;      /* Duty cycle of burst state (for w_mode=6) */
    double burst_ratio;  /* sigma_burst / sigma_quiet (for w_mode=6) */
    double burst_dur;    /* Mean burst duration [s] (for w_mode=6) */
    double sigma_ref;    /* Baseline OU std dev [m/s] (for w_mode=7) */
    double ta_ref;       /* Baseline OU autocorr time [s] (for w_mode=7) */
    double lambda_mtf;   /* Low-freq MTF damping rate [s^-1] (Karcher 2026 Eq. 16) */

    /* Integration & stopping */
    double dt;           /* Microphysics timestep [s] */
    double t_max;        /* Max integration time [s] */
    int    sim_mode;     /* 0 = HFE event stop (dSi), 1 = fixed horizon t_max */
    double dSi_stop;     /* Stop when Si drops dSi_stop below peak after nuc (sim_mode=0) */
    double iwc_thresh;   /* Cirrus occurrence threshold [kg/kg] (Beer: 0.5e-6) */
    double ni_nuc_min;   /* Threshold N_i [m^-3] to count as nucleated event (e.g. 1.0 = 1e-3 L^-1) */
} parcel_cfg_t;

/* Output per trajectory (flat doubles for easy Python/ctypes) */
typedef struct {
    double event_occ;    /* 1 if nucleated N_i_max >= ni_nuc_min */
    double cirrus_occ;   /* 1 if peak IWC >= iwc_thresh */
    double cirrus_frac;  /* fraction of time steps with IWC >= iwc_thresh */
    double N_i_peak;     /* peak total N_i [m^-3] (active in parcel) */
    double N_hom_tot;    /* total cumulative hom crystals nucleated (conc at P0,T0 ref) [m^-3] */
    double N_het_tot;    /* total cumulative het crystals nucleated (conc at P0,T0 ref) [m^-3] */
    double N_het_mode[N_HET]; /* cumulative per het mode [m^-3] */
    double f_hom_cum;    /* N_hom_tot / (N_hom_tot + N_het_tot), or NaN if no nuc */
    double N_i_end;      /* final N_i [m^-3] */
    double IWC_mean;     /* time-mean IWC [kg/kg] */
    double IWC_peak;     /* peak IWC [kg/kg] */
    double r_eff_mean;   /* IWC-weighted mean r_eff [m] (0 if no cirrus) */
    double tau_mean;     /* time-mean optical depth (when dz_col > 0, else 1 km ref) */
    double tau_peak;     /* peak optical depth */
    double Si_peak;      /* peak ice saturation ratio */
    double T_min;        /* minimum temperature [K] */
    double t_end;        /* actual stop time [s] */
    double q_sed_tot;    /* cumulative sedimented ice water [kg/kg] */
    double mass_err_rel; /* max |q_tot(t) - q_tot(0)| / q_tot(0) (closed parcel check) */
} parcel_out_t;

/* Fixed log-radius moving-center bin structure (2 strictly separate pools: 0=HOM, 1=HET).
   Zero slot starvation, zero cross-origin merging, O(1) nucleation insertion. */
typedef struct {
    double eta;    /* number mixing ratio [#/kg air] */
    double q;      /* ice mass mixing ratio [kg/kg air] */
    double r;      /* exact moving-center sphere-equivalent radius [m] */
    int    active;
} icebin_t;

static inline void bin_update_r(icebin_t *x) {
    static const double INV_43PI_RHOI = 3.0 / (4.0 * M_PI * 917.0);
    x->r = cbrt(INV_43PI_RHOI * (x->q / x->eta));
}

static inline int r_to_bin(double r, double lnr_lo, double inv_dlnr, int n_r) {
    if (r <= BIN_R_LO) return 0;
    if (r >= BIN_R_HI) return n_r - 1;
    int b = (int)((log(r) - lnr_lo) * inv_dlnr);
    if (b < 0) b = 0;
    if (b >= n_r) b = n_r - 1;
    return b;
}

static inline void add_ice_bin(icebin_t *pool, int n_r, double lnr_lo, double inv_dlnr,
                               double eta_new, double q_new) {
    if (eta_new <= 0.0 || q_new <= 0.0) return;
    static const double INV_43PI_RHOI = 3.0 / (4.0 * M_PI * 917.0);
    double r_new = cbrt(INV_43PI_RHOI * (q_new / eta_new));
    int b = r_to_bin(r_new, lnr_lo, inv_dlnr, n_r);
    if (pool[b].active) {
        pool[b].eta += eta_new;
        pool[b].q   += q_new;
        bin_update_r(&pool[b]);
    } else {
        pool[b].eta = eta_new;
        pool[b].q   = q_new;
        pool[b].r   = r_new;
        pool[b].active = 1;
    }
}

/* Moving-center relocation pass within a single origin pool (no cross-origin merge). */
static void relocate_pool(icebin_t *pool, icebin_t *tmp, int n_r, double lnr_lo, double inv_dlnr) {
    int need = 0;
    for (int b = 0; b < n_r; b++) {
        if (!pool[b].active) continue;
        int bn = r_to_bin(pool[b].r, lnr_lo, inv_dlnr, n_r);
        if (bn != b) { need = 1; break; }
    }
    if (!need) return;
    memset(tmp, 0, (size_t)n_r * sizeof(icebin_t));
    for (int b = 0; b < n_r; b++) {
        if (!pool[b].active) continue;
        int bn = r_to_bin(pool[b].r, lnr_lo, inv_dlnr, n_r);
        if (tmp[bn].active) {
            tmp[bn].eta += pool[b].eta;
            tmp[bn].q   += pool[b].q;
            bin_update_r(&tmp[bn]);
        } else {
            tmp[bn] = pool[b];
        }
    }
    memcpy(pool, tmp, (size_t)n_r * sizeof(icebin_t));
}

/* Solve equilibrium droplet water volume V_w given ambient S_w = e_v / e_w, V_sol, kappa */
static double eq_drop_volume(double Sw, double V_sol, double kappa) {
    if (Sw >= 0.9999) Sw = 0.9999;
    if (Sw <= 0.01) Sw = 0.01;
    double r_d = cbrt(3.0 * V_sol / (4.0 * M_PI));
    /* Initial guess ignoring Kelvin */
    double Vw = V_sol * kappa * Sw / (1.0 - Sw);
    if (Vw < 0.05 * V_sol) Vw = 0.05 * V_sol;
    /* Fixed-point / damped iteration with Kelvin term */
    for (int it = 0; it < 20; it++) {
        double rw = cbrt(3.0 * (Vw + V_sol) / (4.0 * M_PI));
        double Kw = exp(A_W_KEL / rw);
        double aw_t = Sw / Kw;
        if (aw_t >= 0.9999) aw_t = 0.9999;
        if (aw_t <= 0.01) aw_t = 0.01;
        double Vw_new = V_sol * kappa * aw_t / (1.0 - aw_t);
        if (r_d > 0 && fabs(Vw_new - Vw) < 1e-6 * (Vw + 1e-30)) { Vw = Vw_new; break; }
        Vw = 0.5 * Vw + 0.5 * Vw_new;
    }
    return Vw;
}

/* Wave forcing state */
typedef struct {
    double w_cur;
    double w_ref;
    double t_next_box;
    int    in_burst;
    double t_next_state;
    /* 4th-order low-pass cascade (two 2nd-order Butterworth biquads) */
    double z1[2], z2[2];
    double sub_w;
    double sub_t_next;
    double sub_accum;
    double b0[2], b1[2], b2[2], a1[2], a2[2];
    double lpf_norm;
} wstate_t;

static void init_biquad_lpf(double fc, double fs, double Q,
                            double *b0, double *b1, double *b2, double *a1, double *a2) {
    double w0 = 2.0 * M_PI * fc / fs;
    if (w0 > 0.95 * M_PI) w0 = 0.95 * M_PI;
    double cw = cos(w0), sw = sin(w0);
    double alp = sw / (2.0 * Q);
    double a0 = 1.0 + alp;
    *b0 = (1.0 - cw) * 0.5 / a0;
    *b1 = (1.0 - cw) / a0;
    *b2 = (1.0 - cw) * 0.5 / a0;
    *a1 = -2.0 * cw / a0;
    *a2 = (1.0 - alp) / a0;
}

static void wstate_init(wstate_t *ws, const parcel_cfg_t *c, rng_t *r) {
    memset(ws, 0, sizeof(*ws));
    double dt = c->dt;
    double ta = (c->t_a > 1e-3) ? c->t_a : 135.0;
    switch (c->w_mode) {
        case 0: ws->w_cur = 0.0; break;
        case 1: ws->w_cur = c->sigma_w * rng_normal(r); break;
        case 2: ws->w_cur = rng_laplace(r, c->sigma_w); ws->t_next_box = ta * rng_u01_pos(r); break;
        case 3: ws->w_cur = rng_laplace(r, c->sigma_w); break;
        case 4: {
            /* 4th-order Butterworth LPF at fc = N_bv / (2*pi) on white-ish KP19 substepped at dt_sub */
            double dt_sub = (dt < 1.0) ? dt : 1.0;
            double fs = 1.0 / dt_sub;
            double fc = c->N_bv / (2.0 * M_PI);
            /* Q values for 4th-order Butterworth */
            init_biquad_lpf(fc, fs, 0.5411961, &ws->b0[0], &ws->b1[0], &ws->b2[0], &ws->a1[0], &ws->a2[0]);
            init_biquad_lpf(fc, fs, 1.3065630, &ws->b0[1], &ws->b1[1], &ws->b2[1], &ws->a1[1], &ws->a2[1]);
            /* Theoretical variance attenuation of unit-var KP19 boxcar passed through 4th-order Butterworth LPF:
               For flat PSD S(f) = ta up to 1/(2*ta), H4(f) = 1/(1+(f/fc)^8).
               Compute exact numerical spin-up variance normalization via 200*ta warmup or analytic integral! */
            double num = 0.0;
            double fmax_nyq = 0.5 * fs;
            double fmax = (8.0 * fc < fmax_nyq) ? (8.0 * fc) : fmax_nyq;
            int nf = 500;
            double df = fmax / nf;
            for (int k = 1; k <= nf; k++) {
                double f = (k - 0.5) * df;
                double x = M_PI * f * ta;
                double sinc = sin(x) / x;
                double s_kp = 2.0 * ta * sinc * sinc; /* one-sided PSD for unit var */
                double u = f / fc;
                double u2 = u * u;
                double u4 = u2 * u2;
                double h2 = 1.0 / (1.0 + u4 * u4);
                num += s_kp * h2 * df;
            }
            ws->lpf_norm = (num > 1e-12) ? (1.0 / sqrt(num)) : 1.0;
            /* Warmup filter so initial state is stationary */
            ws->sub_w = rng_laplace(r, 1.0);
            ws->sub_t_next = ta * rng_u01_pos(r);
            int nwarm = (int)(8.0 * ta / dt_sub) + 200;
            double y = 0.0;
            for (int k = 0; k < nwarm; k++) {
                ws->sub_t_next -= dt_sub;
                if (ws->sub_t_next <= 0.0) {
                    ws->sub_w = rng_laplace(r, 1.0);
                    ws->sub_t_next += ta;
                }
                double x = ws->sub_w;
                for (int b = 0; b < 2; b++) {
                    double o = ws->b0[b] * x + ws->z1[b];
                    ws->z1[b] = ws->b1[b] * x - ws->a1[b] * o + ws->z2[b];
                    ws->z2[b] = ws->b2[b] * x - ws->a2[b] * o;
                    x = o;
                }
                y = x;
            }
            ws->w_cur = c->sigma_w * ws->lpf_norm * y;
            break;
        }
        case 5:
            ws->w_cur = rng_stretched_exp(r, c->sigma_w, c->beta_se);
            ws->t_next_box = ta * rng_u01_pos(r);
            break;
        case 6: {
            /* Two-state Markov bursting: p_b = burst_p, s1/s0 = burst_ratio */
            double pb = c->burst_p;
            double rr = c->burst_ratio;
            double s0 = c->sigma_w / sqrt((1.0 - pb) + pb * rr * rr);
            double s1 = s0 * rr;
            ws->in_burst = (rng_u01(r) < pb) ? 1 : 0;
            double cur_sig = ws->in_burst ? s1 : s0;
            double mean_dur = ws->in_burst ? c->burst_dur : c->burst_dur * (1.0 - pb) / (pb + 1e-12);
            ws->t_next_state = -mean_dur * log(rng_u01_pos(r));
            ws->w_cur = rng_laplace(r, cur_sig);
            ws->t_next_box = ta * rng_u01_pos(r);
            break;
        }
        case 7:
            ws->w_ref = c->sigma_ref * rng_normal(r);
            ws->w_cur = rng_laplace(r, c->sigma_w);
            ws->t_next_box = ta * rng_u01_pos(r);
            break;
        default: ws->w_cur = 0.0;
    }
}

static double wstate_step(wstate_t *ws, const parcel_cfg_t *c, rng_t *r, double dt) {
    double ta = (c->t_a > 1e-3) ? c->t_a : 135.0;
    switch (c->w_mode) {
        case 0:
            return c->w_bg;
        case 1: {
            double ck = exp(-dt / ta);
            ws->w_cur = ck * ws->w_cur + sqrt(1.0 - ck * ck) * c->sigma_w * rng_normal(r);
            return c->w_bg + ws->w_cur;
        }
        case 2: {
            ws->t_next_box -= dt;
            if (ws->t_next_box <= 0.0) {
                ws->w_cur = rng_laplace(r, c->sigma_w);
                ws->t_next_box += ta;
                if (ws->t_next_box < 0.0) ws->t_next_box = ta;
            }
            return c->w_bg + ws->w_cur;
        }
        case 3: {
            /* FL21 SDE (Karcher 2026 Eq. 13), substepped so tau_s <= 0.005 */
            double b = c->sigma_w / M_SQRT2;
            int nsub = (int)ceil((dt / ta) / 0.005);
            if (nsub < 1) nsub = 1;
            double dt_s = dt / nsub;
            double tau_s = dt_s / ta;
            double drift = 2.5 * tau_s * b;
            double diff  = sqrt(2.5 * tau_s) * c->sigma_w;
            double w = ws->w_cur;
            for (int k = 0; k < nsub; k++) {
                double sgn = (w >= 0.0) ? 1.0 : -1.0;
                w = w - sgn * drift + diff * rng_normal(r);
            }
            ws->w_cur = w;
            return c->w_bg + ws->w_cur;
        }
        case 4: {
            double dt_sub = (dt < 1.0) ? dt : 1.0;
            int nsub = (int)llround(dt / dt_sub);
            if (nsub < 1) nsub = 1;
            double dts = dt / nsub;
            double y = 0.0;
            for (int k = 0; k < nsub; k++) {
                ws->sub_t_next -= dts;
                if (ws->sub_t_next <= 0.0) {
                    ws->sub_w = rng_laplace(r, 1.0);
                    ws->sub_t_next += ta;
                    if (ws->sub_t_next < 0.0) ws->sub_t_next = ta;
                }
                double x = ws->sub_w;
                for (int b = 0; b < 2; b++) {
                    double o = ws->b0[b] * x + ws->z1[b];
                    ws->z1[b] = ws->b1[b] * x - ws->a1[b] * o + ws->z2[b];
                    ws->z2[b] = ws->b2[b] * x - ws->a2[b] * o;
                    x = o;
                }
                y = x;
            }
            ws->w_cur = c->sigma_w * ws->lpf_norm * y;
            return c->w_bg + ws->w_cur;
        }
        case 5: {
            ws->t_next_box -= dt;
            if (ws->t_next_box <= 0.0) {
                ws->w_cur = rng_stretched_exp(r, c->sigma_w, c->beta_se);
                ws->t_next_box += ta;
                if (ws->t_next_box < 0.0) ws->t_next_box = ta;
            }
            return c->w_bg + ws->w_cur;
        }
        case 6: {
            double pb = c->burst_p;
            double rr = c->burst_ratio;
            double s0 = c->sigma_w / sqrt((1.0 - pb) + pb * rr * rr);
            double s1 = s0 * rr;
            ws->t_next_state -= dt;
            if (ws->t_next_state <= 0.0) {
                ws->in_burst = 1 - ws->in_burst;
                double mean_dur = ws->in_burst ? c->burst_dur
                                               : c->burst_dur * (1.0 - pb) / (pb + 1e-12);
                ws->t_next_state = -mean_dur * log(rng_u01_pos(r));
                ws->w_cur = rng_laplace(r, ws->in_burst ? s1 : s0);
                ws->t_next_box = ta;
            }
            ws->t_next_box -= dt;
            if (ws->t_next_box <= 0.0) {
                ws->w_cur = rng_laplace(r, ws->in_burst ? s1 : s0);
                ws->t_next_box += ta;
                if (ws->t_next_box < 0.0) ws->t_next_box = ta;
            }
            return c->w_bg + ws->w_cur;
        }
        case 7: {
            double tar = (c->ta_ref > 1e-3) ? c->ta_ref : 3600.0;
            double ck = exp(-dt / tar);
            ws->w_ref = ck * ws->w_ref + sqrt(1.0 - ck * ck) * c->sigma_ref * rng_normal(r);
            ws->t_next_box -= dt;
            if (ws->t_next_box <= 0.0) {
                ws->w_cur = rng_laplace(r, c->sigma_w);
                ws->t_next_box += ta;
                if (ws->t_next_box < 0.0) ws->t_next_box = ta;
            }
            return c->w_bg + ws->w_ref + ws->w_cur;
        }
        default: return c->w_bg;
    }
}

/* Simulate a single Lagrangian parcel trajectory */
void run_one_parcel(const parcel_cfg_t *c, uint64_t seed, parcel_out_t *out) {
    rng_t rng;
    rng_seed(&rng, seed);

    double T = c->T0;
    double P = c->P0;
    double rho_a0 = P / (R_D * T);
    double ei0 = e_ice_mk(T);
    double ew0 = e_liq_mk(T);
    double qsi0 = EPS_W * ei0 / P;
    double qv = c->Si0 * qsi0;
    double Tp = 0.0; /* perturbation T' for MTF damping */

    /* Initialize aqueous droplet bins (lognormal over dry radius) */
    int nd = c->n_dbin;
    if (nd < 1) nd = 1;
    if (nd > MAX_DBIN) nd = MAX_DBIN;
    double eta_d[MAX_DBIN], qw_d[MAX_DBIN], Vsol_d[MAX_DBIN];
    double lnsig = log(c->sigma_g);
    double lnr_min = log(c->r_dry) - 3.5 * lnsig;
    double lnr_max = log(c->r_dry) + 3.5 * lnsig;
    double dlnr = (nd == 1) ? 1.0 : (lnr_max - lnr_min) / nd;
    double norm_n = 0.0;
    for (int m = 0; m < nd; m++) {
        double lnr = (nd == 1) ? log(c->r_dry) : (lnr_min + (m + 0.5) * dlnr);
        double rd = exp(lnr);
        double z = (lnr - log(c->r_dry)) / lnsig;
        double wt = exp(-0.5 * z * z) * dlnr;
        eta_d[m] = wt;
        Vsol_d[m] = (4.0 / 3.0) * M_PI * rd * rd * rd;
        norm_n += wt;
    }
    double Sw0 = (c->Si0 * ei0) / ew0;
    double qw_tot0 = 0.0;
    for (int m = 0; m < nd; m++) {
        eta_d[m] = (c->N_aer / rho_a0) * (eta_d[m] / norm_n);
        double Vw = eq_drop_volume(Sw0, Vsol_d[m], c->kappa);
        qw_d[m] = eta_d[m] * RHO_W * Vw;
        qw_tot0 += qw_d[m];
    }

    /* Initialize heterogeneous INP state */
    double eta_pot[N_HET];
    double S_max_het[N_HET];
    int    het_done[N_HET];
    for (int s = 0; s < N_HET; s++) {
        eta_pot[s] = c->N_pot[s] / rho_a0;
        S_max_het[s] = c->Sc_het[s];
        het_done[s] = 0;
    }
    double eta_seed = (c->het_mode == 3) ? (c->seed_N / rho_a0) : 0.0;
    int seed_done = 0;

    /* Ice moving-center fixed log-radius bins: strictly separate pools 0=HOM, 1=HET */
    int n_r = c->max_coh;
    if (n_r < 16) n_r = 160;
    if (n_r > MAX_NR) n_r = MAX_NR;
    double lnr_lo = log(BIN_R_LO);
    double inv_dlnr = (double)n_r / (log(BIN_R_HI) - lnr_lo);
    icebin_t pool_hom[MAX_NR], pool_het[MAX_NR], pool_tmp[MAX_NR];
    memset(pool_hom, 0, (size_t)n_r * sizeof(icebin_t));
    memset(pool_het, 0, (size_t)n_r * sizeof(icebin_t));
    icebin_t *pools[2] = {pool_hom, pool_het};
    int pool_any[2] = {0, 0};

    /* Water conservation reference */
    double q_tot0 = qv + qw_tot0;
    double max_mass_err = 0.0;

    /* Forcing state */
    wstate_t ws;
    wstate_init(&ws, c, &rng);

    /* Accumulators */
    double N_hom_cum = 0.0, N_het_cum = 0.0;
    double N_het_mode_cum[N_HET] = {0, 0, 0, 0, 0};
    double N_i_peak = 0.0, IWC_peak = 0.0, IWC_sum = 0.0;
    double r_eff_num = 0.0, r_eff_den = 0.0;
    double tau_sum = 0.0, tau_peak = 0.0;
    double Si_peak = c->Si0, T_min = T;
    double cirrus_steps = 0.0;
    double q_sed_tot = 0.0;
    double dz_tau = (c->dz_col > 0.0) ? c->dz_col : 1000.0;
    double rho_a_ref = rho_a0;
    double m0_het = (4.0 / 3.0) * M_PI * c->r0_het * c->r0_het * c->r0_het * RHO_I;

    double dt = c->dt;
    int n_steps = (int)ceil(c->t_max / dt);
    int steps_done = 0;
    int nuc_started = 0;
    double t = 0.0;

    /* Reusable rate arrays */
    double k_ice[2][MAX_NR], Ki_ice[2][MAX_NR];
    double k_drop[MAX_DBIN], awKw_d[MAX_DBIN];

    for (int step = 0; step < n_steps; step++) {
        double w = wstate_step(&ws, c, &rng, dt);

        /* Adiabatic T, P update (plus optional low-freq MTF damping on T') */
        double dT_ad = -(G_ACC / C_P) * w * dt;
        double dT_damp = -c->lambda_mtf * Tp * dt;
        T  += dT_ad + dT_damp;
        Tp += dT_ad + dT_damp;
        if (T < 130.0) T = 130.0;
        if (T > 270.0) T = 270.0;
        P *= exp(-(G_ACC / (R_D * T)) * w * dt);
        double rho_a = P / (R_D * T);

        double ei = e_ice_mk(T);
        double ew = e_liq_mk(T);
        double qsi = EPS_W * ei / P;
        double qsw = EPS_W * ew / P;
        double Dv = diff_vapor(T, P);
        double Ka = k_air(T);
        double aw_ice = ei / ew;
        /* Hoist loop-invariant gas-kinetic & thermal factors */
        double vbar_v = sqrt(8.0 * R_V * T / M_PI);
        double ell_v  = 4.0 * Dv / vbar_v;
        double lam_v  = 3.0 * Dv / vbar_v;
        double vbar_a = sqrt(8.0 * R_D * T / M_PI);
        double ell_t  = 4.0 * Ka / (rho_a * C_P * vbar_a);
        double lam_t  = 3.0 * Ka / (rho_a * C_P * vbar_a);
        double ell_vi = ell_v / c->alpha_d;
        double ell_ti = ell_t / 0.7;
        double ell_vw = ell_v / c->alpha_w;
        double ell_tw = ell_t;
        double g_i1   = (R_V * T) / (Dv * ei);
        double g_i2   = (L_S / (Ka * T)) * (L_S / (R_V * T) - 1.0);
        double g_w1   = (R_V * T) / (Dv * ew);
        double g_w2   = (L_V / (Ka * T)) * (L_V / (R_V * T) - 1.0);
        double inv_qsi = 1.0 / qsi;
        double inv_qsw = 1.0 / qsw;
        double four_pi = 4.0 * M_PI;
        static const double INV_43PI = 3.0 / (4.0 * M_PI);
        double mu_a = mu_air(T);
        double lam_a = 6.6e-8 * (101325.0 / P) * (T / 293.15);

        double Si = qv * inv_qsi;
        if (Si > Si_peak) Si_peak = Si;
        if (T < T_min) T_min = T;

        /* === 1. Implicit vapor exchange with droplets & ice cohorts === */
        double sum_k = 0.0;
        double sum_keq = 0.0;

        /* Ice bin coefficients (separate HOM/HET pools, uses cached r & hoisted constants) */
        for (int p = 0; p < 2; p++) {
            if (!pool_any[p]) continue;
            icebin_t *pl = pools[p];
            for (int j = 0; j < n_r; j++) {
                if (!pl[j].active) { k_ice[p][j] = 0.0; continue; }
                double r = pl[j].r;
                double rr = (r < 1e-10) ? 1e-10 : r;
                double bk_inv = rr / (rr + lam_v) + ell_vi / rr;
                double bt_inv = rr / (rr + lam_t) + ell_ti / rr;
                double G_i = 1.0 / (g_i1 * bk_inv + g_i2 * bt_inv);
                double kj = (four_pi * r * pl[j].eta * G_i) * inv_qsi;
                double Ki = (rr > 1e-6) ? (1.0 + A_I_KEL / rr) : exp(A_I_KEL / ((r < 1e-9) ? 1e-9 : r));
                k_ice[p][j] = kj;
                Ki_ice[p][j] = Ki;
                sum_k   += kj;
                sum_keq += kj * Ki * qsi;
            }
        }

        /* Droplet coefficients (explicit kinetic mode, hoisted constants) */
        if (!c->use_eq_drop) {
            for (int m = 0; m < nd; m++) {
                if (eta_d[m] <= 0.0) { k_drop[m] = 0.0; continue; }
                double Vw = qw_d[m] / (RHO_W * eta_d[m]);
                if (Vw < 1e-30) Vw = 1e-30;
                double kV = c->kappa * Vsol_d[m];
                double rw = cbrt(INV_43PI * (Vw + Vsol_d[m]));
                double inv_VkV = 1.0 / (Vw + kV);
                double aw = Vw * inv_VkV;
                double rr = (rw < 1e-10) ? 1e-10 : rw;
                double Kw = exp(A_W_KEL / ((rw < 1e-9) ? 1e-9 : rw));
                double bk_inv = rr / (rr + lam_v) + ell_vw / rr;
                double bt_inv = rr / (rr + lam_t) + ell_tw / rr;
                double G_w = 1.0 / (g_w1 * bk_inv + g_w2 * bt_inv);
                double km = (four_pi * rw * eta_d[m] * G_w) * inv_qsw;
                double aw_cur = aw * Kw;
                double daw_dq = kV * inv_VkV * inv_VkV / (RHO_W * eta_d[m]);
                double km_lim = km / (1.0 + km * qsw * Kw * daw_dq * dt);
                k_drop[m] = km_lim;
                awKw_d[m] = aw_cur;
                sum_k   += km_lim;
                sum_keq += km_lim * aw_cur * qsw;
            }
        }
        (void)mu_a; (void)lam_a;

        double qv_new = (qv + dt * sum_keq) / (1.0 + dt * sum_k);
        if (qv_new < 0.0) qv_new = 0.0;

        /* Update ice bins, respecting complete sublimation, then moving-center relocate */
        double dq_dep_sum = 0.0;
        for (int p = 0; p < 2; p++) {
            if (!pool_any[p]) continue;
            icebin_t *pl = pools[p];
            int any = 0;
            for (int j = 0; j < n_r; j++) {
                if (!pl[j].active) continue;
                double dqj = dt * k_ice[p][j] * (qv_new - Ki_ice[p][j] * qsi);
                if (pl[j].q + dqj <= 1e-30) {
                    dq_dep_sum -= pl[j].q;
                    pl[j].q = 0.0;
                    pl[j].eta = 0.0;
                    pl[j].active = 0;
                } else {
                    pl[j].q += dqj;
                    dq_dep_sum += dqj;
                    bin_update_r(&pl[j]);
                    any = 1;
                }
            }
            pool_any[p] = any;
            if (any) relocate_pool(pl, pool_tmp, n_r, lnr_lo, inv_dlnr);
        }

        /* Update droplets */
        double dq_con_sum = 0.0;
        if (!c->use_eq_drop) {
            for (int m = 0; m < nd; m++) {
                if (eta_d[m] <= 0.0) continue;
                double dqm = dt * k_drop[m] * (qv_new - awKw_d[m] * qsw);
                double q_min = 0.01 * Vsol_d[m] * RHO_W * eta_d[m];
                if (qw_d[m] + dqm < q_min) {
                    dq_con_sum += (q_min - qw_d[m]);
                    qw_d[m] = q_min;
                } else {
                    qw_d[m] += dqm;
                    dq_con_sum += dqm;
                }
            }
        } else {
            double Sw_cur = (qv_new * P) / (EPS_W * ew);
            for (int m = 0; m < nd; m++) {
                if (eta_d[m] <= 0.0) continue;
                double Vw_new = eq_drop_volume(Sw_cur, Vsol_d[m], c->kappa);
                double q_new = eta_d[m] * RHO_W * Vw_new;
                dq_con_sum += (q_new - qw_d[m]);
                qw_d[m] = q_new;
            }
        }

        /* Exact water conservation update */
        qv = qv - dq_dep_sum - dq_con_sum;
        if (qv < 0.0) qv = 0.0;

        /* Optional latent heating from deposition/condensation */
        if (c->enable_lh) {
            T += (L_S * dq_dep_sum + L_V * dq_con_sum) / C_P;
            ei = e_ice_mk(T);
            ew = e_liq_mk(T);
            qsi = EPS_W * ei / P;
            aw_ice = ei / ew;
        }
        Si = qv / qsi;
        if (Si > Si_peak) Si_peak = Si;

        /* === 2. Heterogeneous ice nucleation === */
        if (c->het_mode >= 0 && c->het_mode <= 2) {
            for (int s = 0; s < N_HET; s++) {
                if (eta_pot[s] <= 0.0 || Si < c->Sc_het[s]) continue;
                double d_eta = 0.0;
                if (s == 0 && (c->het_mode == 0 || c->het_mode == 1 || c->het_mode == 2)) {
                    /* DU deposition: Beer 2024 Table 1 continuous exponential */
                    if (Si > S_max_het[s] || !het_done[s]) {
                        double a_exp = (T <= 220.0) ? 2.0 : 0.5;
                        double f_new = exp(a_exp * (Si - c->Sc_het[s])) - 1.0;
                        if (f_new > 1.0) f_new = 1.0;
                        double f_old = het_done[s] ? (exp(a_exp * (S_max_het[s] - c->Sc_het[s])) - 1.0) : 0.0;
                        if (f_old > 1.0) f_old = 1.0;
                        if (f_new > f_old) {
                            d_eta = (f_new - f_old) * eta_pot[s];
                            S_max_het[s] = Si;
                            het_done[s] = 1;
                        }
                    }
                } else if (c->het_mode == 0 || c->het_mode == 1) {
                    /* Discrete singular activation at Sc (EMAC / Karcher et al. 2006) */
                    if (!het_done[s]) {
                        double fact = (c->het_mode == 0) ? c->fact_on[s] : c->fact_cen[s];
                        d_eta = fact * eta_pot[s];
                        het_done[s] = 1;
                    }
                } else if (c->het_mode == 2) {
                    /* Continuous linear-in-Si ramp from onset at Sc to 2*fact_cen-fact_on at S_hom_est */
                    double S_hom_est = 2.349 - T / 259.0; /* Koop linear approx for ramp endpoint */
                    if (S_hom_est <= c->Sc_het[s] + 0.05) S_hom_est = c->Sc_het[s] + 0.05;
                    if (Si > S_max_het[s] || !het_done[s]) {
                        double f_max = 2.0 * c->fact_cen[s] - c->fact_on[s];
                        if (f_max > 1.0) f_max = 1.0;
                        double prog_new = (Si - c->Sc_het[s]) / (S_hom_est - c->Sc_het[s]);
                        if (prog_new > 1.0) prog_new = 1.0;
                        if (prog_new < 0.0) prog_new = 0.0;
                        double f_new = c->fact_on[s] + (f_max - c->fact_on[s]) * prog_new;
                        double f_old = 0.0;
                        if (het_done[s]) {
                            double prog_old = (S_max_het[s] - c->Sc_het[s]) / (S_hom_est - c->Sc_het[s]);
                            if (prog_old > 1.0) prog_old = 1.0;
                            if (prog_old < 0.0) prog_old = 0.0;
                            f_old = c->fact_on[s] + (f_max - c->fact_on[s]) * prog_old;
                        }
                        if (f_new > f_old) {
                            d_eta = (f_new - f_old) * eta_pot[s];
                            S_max_het[s] = Si;
                            het_done[s] = 1;
                        }
                    }
                }
                if (d_eta > 0.0) {
                    /* Ensure initial ice mass does not exceed available supersaturated vapor */
                    double q_need = d_eta * m0_het;
                    double q_avail = qv - qsi;
                    if (q_avail > 0.0) {
                        if (q_need > 0.5 * q_avail) q_need = 0.5 * q_avail;
                        qv -= q_need;
                        add_ice_bin(pool_het, n_r, lnr_lo, inv_dlnr, d_eta, q_need);
                        pool_any[1] = 1;
                        N_het_cum += d_eta * rho_a_ref;
                        N_het_mode_cum[s] += d_eta * rho_a_ref;
                    }
                }
            }
        } else if (c->het_mode == 3 && !seed_done && Si >= c->seed_Sc) {
            double d_eta = eta_seed;
            double q_need = d_eta * m0_het;
            double q_avail = qv - qsi;
            if (d_eta > 0.0 && q_avail > 0.0) {
                if (q_need > 0.5 * q_avail) q_need = 0.5 * q_avail;
                qv -= q_need;
                add_ice_bin(pool_het, n_r, lnr_lo, inv_dlnr, d_eta, q_need);
                pool_any[1] = 1;
                N_het_cum += d_eta * rho_a_ref;
                N_het_mode_cum[0] += d_eta * rho_a_ref;
                seed_done = 1;
            }
        }

        /* === 3. Homogeneous freezing of aqueous droplets (Koop et al. 2000) === */
        if (T <= 238.0) {
            for (int m = 0; m < nd; m++) {
                if (eta_d[m] <= 0.0) continue;
                double Vw = qw_d[m] / (RHO_W * eta_d[m]);
                double aw = Vw / (Vw + c->kappa * Vsol_d[m]);
                double daw = aw - aw_ice;
                if (daw <= 0.255) continue;
                double J = J_hom_koop(daw);
                if (J <= 0.0) continue;
                double jhom = Vw * J;
                double f_frz = (jhom * dt > 50.0) ? 1.0 : (1.0 - exp(-jhom * dt));
                if (f_frz > 1e-18 && (eta_d[m] * f_frz * rho_a_ref) > 1e-6) {
                    double d_eta = eta_d[m] * f_frz;
                    double d_qw  = qw_d[m] * f_frz;
                    eta_d[m] -= d_eta;
                    qw_d[m]  -= d_qw;
                    add_ice_bin(pool_hom, n_r, lnr_lo, inv_dlnr, d_eta, d_qw);
                    pool_any[0] = 1;
                    N_hom_cum += d_eta * rho_a_ref;
                }
            }
        }

        /* === 4. Gravitational sedimentation (open-parcel column, hoisted air props) === */
        if (c->dz_col > 0.0) {
            double x_pref = (4.0 / 3.0) * G_ACC * rho_a * (RHO_I - rho_a) * 8.0 / (mu_a * mu_a);
            double inv_mu_pref = mu_a / (rho_a * 2.0);
            double inv_dz_dt = -dt / c->dz_col;
            const double C0 = 0.292;
            const double d0 = 9.06;
            const double k_re = 4.0 / (d0 * d0 * sqrt(C0));
            const double d02_4 = 0.25 * d0 * d0;
            for (int p = 0; p < 2; p++) {
                if (!pool_any[p]) continue;
                icebin_t *pl = pools[p];
                int any = 0;
                for (int j = 0; j < n_r; j++) {
                    if (!pl[j].active) continue;
                    double r = pl[j].r;
                    if (r < 1e-9) { any = 1; continue; }
                    double X = x_pref * r * r * r;
                    double vt;
                    if (X < 1e-2) {
                        vt = (2.0 * G_ACC * (RHO_I - rho_a) * r * r) / (9.0 * mu_a);
                    } else {
                        double sq = sqrt(1.0 + k_re * sqrt(X)) - 1.0;
                        vt = (d02_4 * sq * sq) * inv_mu_pref / r;
                    }
                    double lr = lam_a / r;
                    if (lr > 0.01) vt *= (1.0 + lr * (1.257 + 0.4 * exp(-1.1 / lr)));
                    if (vt > 2.0) vt = 2.0;
                    double surv = exp(vt * inv_dz_dt);
                    q_sed_tot += pl[j].q * (1.0 - surv);
                    pl[j].eta *= surv;
                    pl[j].q   *= surv;
                    if (pl[j].eta * rho_a < 1e-6 || pl[j].q < 1e-30) {
                        pl[j].active = 0;
                        pl[j].eta = 0.0;
                        pl[j].q   = 0.0;
                    } else {
                        any = 1;
                    }
                }
                pool_any[p] = any;
            }
        } else {
            /* Closed parcel mass conservation check */
            double qw_sum = 0.0, qi_sum = 0.0;
            for (int m = 0; m < nd; m++) qw_sum += qw_d[m];
            for (int p = 0; p < 2; p++) {
                if (!pool_any[p]) continue;
                for (int j = 0; j < n_r; j++) if (pools[p][j].active) qi_sum += pools[p][j].q;
            }
            double rel = fabs((qv + qw_sum + qi_sum) - q_tot0) / q_tot0;
            if (rel > max_mass_err) max_mass_err = rel;
        }

        /* === 5. Diagnostics === */
        double eta_tot = 0.0, q_tot_i = 0.0;
        double sum_nr2 = 0.0, sum_nr3 = 0.0;
        for (int p = 0; p < 2; p++) {
            if (!pool_any[p]) continue;
            icebin_t *pl = pools[p];
            for (int j = 0; j < n_r; j++) {
                if (!pl[j].active) continue;
                double r = pl[j].r;
                eta_tot += pl[j].eta;
                q_tot_i += pl[j].q;
                sum_nr2 += pl[j].eta * r * r;
                sum_nr3 += pl[j].eta * r * r * r;
            }
        }
        double N_i_cur = eta_tot * rho_a;
        if (N_i_cur > N_i_peak) N_i_peak = N_i_cur;
        if (q_tot_i > IWC_peak) IWC_peak = q_tot_i;
        IWC_sum += q_tot_i;
        if (q_tot_i >= c->iwc_thresh) cirrus_steps += 1.0;

        /* Geometric-optics visible optical depth tau = 2*pi*dz*rho_a*sum(eta*r^2) */
        double tau_cur = 2.0 * M_PI * dz_tau * rho_a * sum_nr2;
        tau_sum += tau_cur;
        if (tau_cur > tau_peak) tau_peak = tau_cur;
        if (sum_nr2 > 0.0) {
            /* IWC-weighted r_eff accumulation: r_eff = sum_nr3/sum_nr2, weight = q_tot_i */
            r_eff_num += q_tot_i * (sum_nr3 / sum_nr2);
            r_eff_den += q_tot_i;
        }

        t += dt;
        steps_done = step + 1;

        /* Stopping criterion for HFE-event mode (Karcher 2026 Sect. 3.4) */
        if (c->sim_mode == 0) {
            if (N_hom_cum + N_het_cum >= c->ni_nuc_min) nuc_started = 1;
            if (nuc_started && (Si < Si_peak - c->dSi_stop)) break;
        }
    }

    double N_tot_cum = N_hom_cum + N_het_cum;
    double N_i_end = 0.0;
    double rho_end = P / (R_D * T);
    for (int p = 0; p < 2; p++) {
        if (!pool_any[p]) continue;
        for (int j = 0; j < n_r; j++) if (pools[p][j].active) N_i_end += pools[p][j].eta * rho_end;
    }

    out->event_occ   = (N_tot_cum >= c->ni_nuc_min) ? 1.0 : 0.0;
    out->cirrus_occ  = (IWC_peak >= c->iwc_thresh) ? 1.0 : 0.0;
    out->cirrus_frac = (steps_done > 0) ? (cirrus_steps / steps_done) : 0.0;
    out->N_i_peak    = N_i_peak;
    out->N_hom_tot   = N_hom_cum;
    out->N_het_tot   = N_het_cum;
    for (int s = 0; s < N_HET; s++) out->N_het_mode[s] = N_het_mode_cum[s];
    out->f_hom_cum   = (N_tot_cum > 0.0) ? (N_hom_cum / N_tot_cum) : NAN;
    out->N_i_end     = N_i_end;
    out->IWC_mean    = (steps_done > 0) ? (IWC_sum / steps_done) : 0.0;
    out->IWC_peak    = IWC_peak;
    out->r_eff_mean  = (r_eff_den > 0.0) ? (r_eff_num / r_eff_den) : 0.0;
    out->tau_mean    = (steps_done > 0) ? (tau_sum / steps_done) : 0.0;
    out->tau_peak    = tau_peak;
    out->Si_peak     = Si_peak;
    out->T_min       = T_min;
    out->t_end       = t;
    out->q_sed_tot   = q_sed_tot;
    out->mass_err_rel = max_mass_err;
}

/* Batch runner for Python/ctypes (single-threaded loop) */
void run_ensemble(const parcel_cfg_t *c, int n_ens, uint64_t base_seed, parcel_out_t *outs) {
    for (int i = 0; i < n_ens; i++) {
        uint64_t s = base_seed + (uint64_t)i * 2654435761ULL;
        run_one_parcel(c, s, &outs[i]);
    }
}

/* Diagnostic helper: generate a time series of w'(t) for PSD/ACF/PDF checks */
void gen_w_series(const parcel_cfg_t *c, uint64_t seed, int n_pts, double *w_out) {
    rng_t rng;
    rng_seed(&rng, seed);
    wstate_t ws;
    wstate_init(&ws, c, &rng);
    for (int i = 0; i < n_pts; i++) {
        w_out[i] = wstate_step(&ws, c, &rng, c->dt);
    }
}
