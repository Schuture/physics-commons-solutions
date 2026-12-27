/*
 * axisym_pond.c
 * 2D axisymmetric Extended-Boussinesq variable-viscosity Stokes +
 * thermochemical advection-diffusion + 410/660 km phase transitions +
 * Katz (2003) decompression melting model of deep mantle pond discharge.
 *
 * Compile:
 *   gcc -O3 -Wall -Wextra axisym_pond.c -o axisym_pond -llapack -lopenblas -lm
 * Run with 1 core:
 *   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ./axisym_pond key=val ...
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* LAPACK banded LU routines (Fortran ABI) */
extern void dgbtrf_(int *m, int *n, int *kl, int *ku, double *ab, int *ldab, int *ipiv, int *info);
extern void dgbtrs_(char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, int *ipiv,
                    double *b, int *ldb, int *info);

/* Physical constants */
static const double G_ACC = 9.81;        /* m/s^2 (mantle avg ~9.8-10; 9.81 near UM/TZ, test 10.0) */
static const double CP_REF = 1250.0;     /* J/(kg K) */
static const double RHO0_EQ = 3800.0;    /* kg/m^3 reference density for energy eq & Boussinesq */
static const double R_GAS = 8.314462618; /* J/(mol K) */
static const double SEC_PER_YR = 31557600.0;
static const double SEC_PER_MYR = 31557600.0e6;
static const double KM = 1000.0;

typedef struct {
    /* Grid & domain */
    int nr, nz;
    double rmax, zmax;          /* m */

    /* Pond geometry & anomaly */
    double rp;                  /* pond radius, m */
    double hp;                  /* pond thickness, m */
    double d_pond_top;          /* depth of pond top, m (default 660 km) */
    double edge_w;              /* smooth edge width, m */
    double dT_pond;             /* pond excess temperature above ambient adiabat, K */
    double dRho_c;              /* intrinsic compositional excess density (dense if >0), kg/m^3 */
    double use_B;               /* if >0, override dRho_c = B * rho_ref(660)*alpha(660)*dT_pond */
    double B_in;
    double seed_amp;            /* relative thickness bump at r=0 (Gaussian) */
    double seed_r;              /* Gaussian radius of central seed, m */
    int pond_shape;             /* 0=flat-top cylinder, 1=Gaussian bell, 2=flat-top with dimple */
    int ecl_mode;               /* 0=constant dRho_c, 1=depth-dependent eclogite (Dannberg & Sobolev style) */
    double ecl_frac;            /* eclogite fraction (used if ecl_mode=1 and for optional melt) */

    /* Rheology */
    double eta_um;              /* upper mantle background viscosity, Pa s */
    double eta_lm;              /* lower mantle background viscosity, Pa s */
    double d_visc;              /* depth of viscosity jump, m (660 km or 1000 km) */
    double w_visc;              /* smoothing half-width of viscosity jump, m */
    double eta_asth;            /* if >0, asthenosphere viscosity above d_asth */
    double d_asth;              /* asthenosphere base depth, m */
    double Ea;                  /* activation energy, J/mol (0 = iso-T) */
    double zeta_c;              /* compositional viscosity factor for pond material */
    double eta_min_fac;         /* min clip = eta_min_fac * eta_um */
    double eta_max_fac;         /* max clip = eta_max_fac * eta_um */
    int no_slip_top;            /* 0=free-slip top, 1=no-slip top */

    /* Thermodynamics & phase transitions */
    double Tp0;                 /* ambient mantle potential temp, K */
    double Tsurf;               /* surface temp, K */
    double d_lab;               /* thermal lithosphere thickness (erf half-space), m */
    double alpha0;              /* thermal expansivity at d=0, 1/K */
    double alpha_scale;         /* decay depth scale for alpha(d) = alpha0*exp(-d/alpha_scale), m (0=const) */
    double kappa;               /* thermal diffusivity, m^2/s */
    double d660;                /* 660 km depth, m */
    double gamma660;            /* Clapeyron slope, Pa/K (<0) */
    double drho660;             /* density jump, kg/m^3 (>0) */
    double d410;                /* 410 km depth, m */
    double gamma410;            /* Clapeyron slope, Pa/K (>0) */
    double drho410;             /* density jump, kg/m^3 (>0) */
    double d_gt;                /* optional majorite-garnet transition depth, m (default 700 km) */
    double gamma_gt;            /* optional majorite-garnet Clapeyron slope, Pa/K (>0) */
    double drho_gt;             /* optional majorite-garnet density jump, kg/m^3 (0 = disabled) */
    double dw_gt;               /* optional majorite-garnet half-width in depth, m */
    double rho_lm_660;          /* background lower-mantle density just below 660 km, kg/m^3 (PREM 4381) */
    double dw_phase;            /* phase transition half-width in depth, m */
    int no_phase;               /* disable phase buoyancy */
    int no_latent;              /* disable phase latent heat */
    int no_adiab;               /* disable adiabatic heating/cooling */
    int no_visc_heat;           /* disable viscous dissipation */

    /* Melting */
    double d_melt_stop;         /* stop melting above this depth (default = d_lab), m */
    double r_split;             /* radius dividing central axis plume from outer rim, m */

    /* Time stepping & markers */
    double t_end;               /* s */
    double cfl;
    double dt_max;              /* s */
    int max_steps;
    int mk_per_dir;             /* markers per cell per direction (e.g. 4 => 16/cell) */
    int print_every;
    int dump_snap;              /* if >0, dump snapshot every dump_snap Myr */
    int bench_mode;             /* 0=pond, 1=Stokes/HR sphere, 2=RT eigenmode, 3=1D phase transit */
    double bench_R;             /* sphere radius (bench 1) */
    double bench_eta_d;         /* sphere viscosity (bench 1) or lower-layer viscosity (bench 2) */
    double bench_drho;          /* density anomaly (bench 1 & 2) */
    double bench_amp;           /* RT perturbation amplitude (bench 2) */
    double bench_h1;            /* RT lower layer thickness (bench 2) */

    char out_prefix[256];
} Params;

typedef struct {
    double r, z;
    double vol;       /* exact cylindrical volume represented, m^3 */
    double c;         /* pond origin fraction in [0,1] */
    double f_peak;    /* peak dry peridotite melt fraction reached */
    double f_ecl_pk;  /* peak eclogite melt fraction reached (for ecl_frac>0 sensitivity) */
    double d_min;     /* shallowest depth reached, m */
    double T_dmin;    /* temperature at shallowest depth, K */
    int region;       /* 0=ambient, 1=pond */
} Marker;

/* Smooth depth-dependent reference properties */
static double alpha_of_d(const Params *p, double d) {
    if (p->alpha_scale <= 0.0) return p->alpha0;
    return p->alpha0 * exp(-d / p->alpha_scale);
}

static double rho_ref_of_d(const Params *p, double d) {
    /* Smooth PREM-like profile: 3350 at surface -> 3543/3723 at 410 -> 3992/4381 at 660 -> 4750 at 1320 */
    double s410 = 0.5 * (1.0 + tanh((d - p->d410) / (25.0 * KM)));
    double s660 = 0.5 * (1.0 + tanh((d - p->d660) / (25.0 * KM)));
    double rho_um = 3350.0 + 0.47 * (d / KM);
    double rho_tz = 3723.0 + 1.076 * ((d - p->d410) / KM);
    double rho_lm = p->rho_lm_660 + 0.56 * ((d - p->d660) / KM);
    return rho_um * (1.0 - s410) + rho_tz * s410 * (1.0 - s660) + rho_lm * s660;
}

static double pressure_GPa(const Params *p, double d) {
    /* Integrate PREM-like rho*g from 0 to d (fast 20-pt midpoint for d <= 400 km) */
    int n = 20;
    double dd = d / n;
    double P = 0.0;
    for (int k = 0; k < n; k++) {
        double dk = (k + 0.5) * dd;
        P += rho_ref_of_d(p, dk) * G_ACC * dd;
    }
    return P * 1.0e-9;
}

static double gamma_phase(double d, double T, double d_k, double T_k, double rho_k, double gamma_k, double dw_k) {
    double pi = rho_k * G_ACC * (d - d_k) - gamma_k * (T - T_k);
    double w = rho_k * G_ACC * dw_k;
    return 0.5 * (1.0 + tanh(pi / w));
}

static double dgamma_dpi(double d, double T, double d_k, double T_k, double rho_k, double gamma_k, double dw_k) {
    double pi = rho_k * G_ACC * (d - d_k) - gamma_k * (T - T_k);
    double w = rho_k * G_ACC * dw_k;
    double x = pi / w;
    if (fabs(x) > 18.0) return 0.0;
    double c = cosh(x);
    return 0.5 / (w * c * c);
}

/* Depth-dependent compositional density anomaly (if ecl_mode==1, per 100% eclogite -> scaled by ecl_frac) */
static double drho_comp_at_d(const Params *p, double d) {
    if (p->ecl_mode == 0) return p->dRho_c;
    /* Simplified Dannberg & Sobolev (2015) / Hirose et al. (1999) MORB/eclogite vs pyrolite:
     * UM (<300 km): +120 kg/m^3; 300-410 km (coesite->stishovite): +200 kg/m^3;
     * TZ (410-660 km): +150 kg/m^3; 660-740 km (garnetite buoyant window): -100 kg/m^3;
     * LM (>740 km): +80 kg/m^3. Scaled by ecl_frac. */
    double f = p->ecl_frac;
    double s300 = 0.5 * (1.0 + tanh((d - 300.0 * KM) / (25.0 * KM)));
    double s410 = 0.5 * (1.0 + tanh((d - p->d410) / (25.0 * KM)));
    double s660 = 0.5 * (1.0 + tanh((d - p->d660) / (20.0 * KM)));
    double s740 = 0.5 * (1.0 + tanh((d - 740.0 * KM) / (25.0 * KM)));
    double dr = 120.0 * (1.0 - s300)
              + 200.0 * s300 * (1.0 - s410)
              + 150.0 * s410 * (1.0 - s660)
              - 100.0 * s660 * (1.0 - s740)
              +  80.0 * s740;
    return f * dr;
}

/* Compute ambient adiabatic profile Ta(d) and equilibrium phase temperatures T410, T660, Tgt */
static void build_ambient(const Params *p, double *Ta, double *dT_lith_init,
                          double *T410_out, double *T660_out, double *rho410_out, double *rho660_out,
                          double *Tgt_out, double *rhogt_out) {
    /* High-res 1D integration from d=0 to zmax */
    int M = 2640;
    double dd = p->zmax / M;
    double *da = (double *)malloc((M + 1) * sizeof(double));
    double *tarr = (double *)malloc((M + 1) * sizeof(double));
    double rho410 = 3633.0; /* avg(3543, 3723) */
    double rho660 = 0.5 * (3992.0 + p->rho_lm_660); /* 4186.5 for PREM 4381 */
    double rhogt  = rho_ref_of_d(p, p->d_gt);
    da[0] = 0.0;
    tarr[0] = p->Tp0;

    /* Pass 1: estimate T410, T660, and optional Tgt iteratively */
    double T410 = p->Tp0 + 180.0;
    double T660 = p->Tp0 + 320.0;
    double Tgt  = p->Tp0 + 340.0;
    for (int it = 0; it < 4; it++) {
        tarr[0] = p->Tp0;
        for (int k = 0; k < M; k++) {
            double d = (k + 0.5) * dd;
            double T = tarr[k];
            double ad = 0.0;
            if (!p->no_adiab) ad = alpha_of_d(p, d) * G_ACC * T / CP_REF;
            double lat_num = 0.0, cp_eff = CP_REF;
            if (!p->no_latent && !p->no_phase) {
                /* Going DOWN (+dd), dGamma/dd > 0: dT/dd = +gamma*drho*T/(rho_k^2*cp_eff) * rho_k*g*Gamma' */
                double gp410 = dgamma_dpi(d, T, p->d410, T410, rho410, p->gamma410, p->dw_phase);
                double gp660 = dgamma_dpi(d, T, p->d660, T660, rho660, p->gamma660, p->dw_phase);
                cp_eff += (p->gamma410 * p->gamma410 * p->drho410 * T / (rho410 * rho410)) * gp410
                        + (p->gamma660 * p->gamma660 * p->drho660 * T / (rho660 * rho660)) * gp660;
                lat_num += (p->gamma410 * p->drho410 * T / (rho410 * rho410)) * rho410 * G_ACC * gp410
                         + (p->gamma660 * p->drho660 * T / (rho660 * rho660)) * rho660 * G_ACC * gp660;
                if (p->drho_gt > 0.0) {
                    double gpgt = dgamma_dpi(d, T, p->d_gt, Tgt, rhogt, p->gamma_gt, p->dw_gt);
                    cp_eff  += (p->gamma_gt * p->gamma_gt * p->drho_gt * T / (rhogt * rhogt)) * gpgt;
                    lat_num += (p->gamma_gt * p->drho_gt * T / (rhogt * rhogt)) * rhogt * G_ACC * gpgt;
                }
            }
            /* Note: use cp_eff carefully with ad term too (adiabatic + latent coupled) */
            double dTdd = (ad * CP_REF + lat_num) / cp_eff;
            tarr[k + 1] = T + dTdd * dd;
            da[k + 1] = (k + 1) * dd;
        }
        int i410 = (int)(p->d410 / dd);
        int i660 = (int)(p->d660 / dd);
        int igt  = (int)(p->d_gt / dd);
        if (i410 > M) i410 = M;
        if (i660 > M) i660 = M;
        if (igt  > M) igt  = M;
        T410 = tarr[i410];
        T660 = tarr[i660];
        Tgt  = tarr[igt];
    }

    double dz = p->zmax / p->nz;
    for (int j = 0; j < p->nz; j++) {
        double d = p->zmax - (j + 0.5) * dz;
        double f = d / dd;
        int k = (int)f;
        if (k >= M) k = M - 1;
        double frac = f - k;
        Ta[j] = tarr[k] * (1.0 - frac) + tarr[k + 1] * frac;
        /* Lithospheric conductive cooling perturbation (0 deep, -(Ta-Tsurf) at d=0) */
        double erf_fac = erf(d / (p->d_lab / 1.65)); /* at d=d_lab, erf(1.65)~0.98 */
        dT_lith_init[j] = (p->Tsurf - Ta[j]) * (1.0 - erf_fac);
    }

    *T410_out = T410;
    *T660_out = T660;
    *rho410_out = rho410;
    *rho660_out = rho660;
    if (Tgt_out) *Tgt_out = Tgt;
    if (rhogt_out) *rhogt_out = rhogt;
    free(da);
    free(tarr);
}

static double eta_of(const Params *p, double d, double T, double Ta_d, double c) {
    double s_lm = 0.5 * (1.0 + tanh((d - p->d_visc) / p->w_visc));
    double eta_bg = p->eta_um * (1.0 - s_lm) + p->eta_lm * s_lm;
    if (p->eta_asth > 0.0) {
        double s_a = 0.5 * (1.0 + tanh((d - p->d_asth) / (25.0 * KM)));
        eta_bg = p->eta_asth * (1.0 - s_a) + eta_bg * s_a;
    }
    double t_fac = 1.0;
    if (p->Ea > 0.0) {
        double T_clamped = (T < 500.0) ? 500.0 : T;
        double arg = (p->Ea / R_GAS) * (1.0 / T_clamped - 1.0 / Ta_d);
        if (arg > 20.0) arg = 20.0;
        if (arg < -20.0) arg = -20.0;
        t_fac = exp(arg);
    }
    double c_fac = (p->zeta_c != 1.0) ? pow(p->zeta_c, c) : 1.0;
    double eta = eta_bg * t_fac * c_fac;
    double emin = p->eta_min_fac * p->eta_um;
    double emax = p->eta_max_fac * p->eta_um;
    if (eta < emin) eta = emin;
    if (eta > emax) eta = emax;
    return eta;
}

/* Katz, Spiegelman & Langmuir (2003) anhydrous lherzolite melt fraction (isentropic equilibrium) */
static double katz2003_F_at_PT(double P_GPa, double T_K) {
    /* Valid roughly 0-10 GPa; returns equilibrium F at (P, T) without latent heat subtraction */
    if (P_GPa < 0.0 || P_GPa > 12.0) return 0.0;
    double T_C = T_K - 273.15;
    double Tsol = 1085.7 + 132.9 * P_GPa - 5.1 * P_GPa * P_GPa;
    if (T_C <= Tsol) return 0.0;
    double Tlhz = 1475.0 + 80.0 * P_GPa - 3.2 * P_GPa * P_GPa;
    double Tliq = 1780.0 + 45.0 * P_GPa - 2.0 * P_GPa * P_GPa;
    double Mcpx = 0.17;
    double rcpx = 0.5 + 0.08 * P_GPa;
    double Fcpx = Mcpx / rcpx;
    double Tprime = (T_C - Tsol) / (Tlhz - Tsol);
    if (Tprime < 0.0) return 0.0;
    double F = pow(Tprime, 1.5);
    if (F <= Fcpx) return (F > 1.0 ? 1.0 : F);
    /* cpx-out harzburgite branch */
    double Tcpx = Tsol + (Tlhz - Tsol) * pow(Fcpx, 1.0 / 1.5);
    if (Tliq <= Tcpx) return Fcpx;
    double F2 = Fcpx + (1.0 - Fcpx) * pow((T_C - Tcpx) / (Tliq - Tcpx), 1.5);
    return (F2 > 1.0 ? 1.0 : F2);
}

/* Solve latent-heat-balanced equilibrium melt fraction at (P, T_pre_melt):
 * T_eff = T_pre_melt - (T_eff * DeltaS_f / Cp) * F */
static double katz2003_F_latent(double P_GPa, double T_K) {
    double DeltaS = 407.0; /* J/(kg K), Katz et al. 2003 */
    double F0 = katz2003_F_at_PT(P_GPa, T_K);
    if (F0 <= 0.0) return 0.0;
    double lo = 0.0, hi = F0;
    for (int it = 0; it < 30; it++) {
        double mid = 0.5 * (lo + hi);
        double Teff = T_K / (1.0 + (DeltaS / CP_REF) * mid);
        double Fm = katz2003_F_at_PT(P_GPa, Teff);
        if (Fm > mid) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

/* Pertermann & Hirschmann (2003, JGR) G2 pyroxenite/eclogite melting parameterization:
 * Tsol = 920 + 130*P, Tliq = 1175 + 114*P (degC, P in GPa), F = a*T'^2 + b*T' (a=0.7368, b=0.2632).
 * Validated ~2-5 GPa; extrapolated cautiously to 8 GPa for sensitivity bound. */
static double eclogite_F_latent(double P_GPa, double T_K) {
    if (P_GPa < 0.0 || P_GPa > 10.0) return 0.0;
    double T_C = T_K - 273.15;
    double Tsol = 920.0 + 130.0 * P_GPa;
    if (T_C <= Tsol) return 0.0;
    double Tliq = 1175.0 + 114.0 * P_GPa;
    if (Tliq <= Tsol + 10.0) Tliq = Tsol + 10.0;
    double DeltaS = 300.0;
    double lo = 0.0, hi = 1.0;
    for (int it = 0; it < 28; it++) {
        double mid = 0.5 * (lo + hi);
        double Teff = T_K / (1.0 + (DeltaS / CP_REF) * mid) - 273.15;
        double Fm = 0.0;
        if (Teff > Tsol) {
            double Tp = (Teff - Tsol) / (Tliq - Tsol);
            if (Tp >= 1.0) Fm = 1.0;
            else Fm = 0.7368 * Tp * Tp + 0.2632 * Tp;
        }
        if (Fm > mid) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

static inline int dof_id(int i, int j, int k, int nz) {
    return (i * nz + j) * 3 + k;
}

static inline void band_add(double *ab, int ldab, int kl, int ku, int row, int col, double val) {
    if (val == 0.0) return;
    int idx = (kl + ku + row - col) + col * ldab;
    ab[idx] += val;
}

static void solve_stokes(const Params *p, const double *eta_c, const double *eta_v,
                         const double *drho, double *ur, double *uz, double *pres,
                         double *max_div_out, double *div_cell00_out) {
    int nr = p->nr, nz = p->nz;
    double dr = p->rmax / nr;
    double dz = p->zmax / nz;
    int n = 3 * nr * nz;
    int kl = 3 * nz + 4;
    int ku = 3 * nz + 4;
    int ldab = 2 * kl + ku + 1;

    static double *ab = NULL;
    static double *rhs = NULL;
    static int *ipiv = NULL;
    static int alloc_n = 0, alloc_ldab = 0;
    if (n != alloc_n || ldab != alloc_ldab) {
        free(ab); free(rhs); free(ipiv);
        ab = (double *)calloc((size_t)ldab * n, sizeof(double));
        rhs = (double *)calloc((size_t)n, sizeof(double));
        ipiv = (int *)malloc((size_t)n * sizeof(int));
        if (!ab || !rhs || !ipiv) {
            fprintf(stderr, "OOM allocating Stokes matrix (%zu MB)\n",
                    ((size_t)ldab * n * sizeof(double)) / (1024 * 1024));
            exit(1);
        }
        alloc_n = n; alloc_ldab = ldab;
    } else {
        memset(ab, 0, (size_t)ldab * n * sizeof(double));
        memset(rhs, 0, (size_t)n * sizeof(double));
    }

    double Lref = (dr < dz) ? dr : dz;
    double eta_ref = p->eta_um;
    double Vref = 2.0 * M_PI * (0.5 * p->rmax) * dr * dz;
    double Ascale = 1.0 / (eta_ref * Vref / (Lref * Lref));
    double p_scale = eta_ref / Lref; /* p_phys = p_scale * p_dof */

    /* 1. Normal stress terms at cell centers (i,j):
     * Psi_cell = 0.5 * Wc * 2 * eta_c * (err^2 + ezz^2 + ett^2) */
    for (int i = 0; i < nr; i++) {
        double r_c = (i + 0.5) * dr;
        for (int j = 0; j < nz; j++) {
            double Wc = 2.0 * M_PI * r_c * dr * dz;
            double coef = 2.0 * eta_c[i * nz + j] * Wc * Ascale;

            /* err = (ur[i+1,j] - ur[i,j]) / dr */
            int ids[2]; double cs[2]; int nc = 0;
            if (i > 0)      { ids[nc] = dof_id(i, j, 1, nz);     cs[nc] = -1.0 / dr; nc++; }
            if (i + 1 < nr) { ids[nc] = dof_id(i + 1, j, 1, nz); cs[nc] =  1.0 / dr; nc++; }
            for (int a = 0; a < nc; a++)
                for (int b = 0; b < nc; b++)
                    band_add(ab, ldab, kl, ku, ids[a], ids[b], coef * cs[a] * cs[b]);

            /* ett = (ur[i+1,j] + ur[i,j]) / (2 * r_c) */
            nc = 0;
            if (i > 0)      { ids[nc] = dof_id(i, j, 1, nz);     cs[nc] = 0.5 / r_c; nc++; }
            if (i + 1 < nr) { ids[nc] = dof_id(i + 1, j, 1, nz); cs[nc] = 0.5 / r_c; nc++; }
            for (int a = 0; a < nc; a++)
                for (int b = 0; b < nc; b++)
                    band_add(ab, ldab, kl, ku, ids[a], ids[b], coef * cs[a] * cs[b]);

            /* ezz = (uz[i,j+1] - uz[i,j]) / dz */
            nc = 0;
            if (j > 0)      { ids[nc] = dof_id(i, j, 2, nz);     cs[nc] = -1.0 / dz; nc++; }
            if (j + 1 < nz) { ids[nc] = dof_id(i, j + 1, 2, nz); cs[nc] =  1.0 / dz; nc++; }
            for (int a = 0; a < nc; a++)
                for (int b = 0; b < nc; b++)
                    band_add(ab, ldab, kl, ku, ids[a], ids[b], coef * cs[a] * cs[b]);
        }
    }

    /* 2. Shear stress terms at vertices (i, j): r = i*dr, z = j*dz
     * Psi_shear = 0.5 * Wv * eta_v * (du_r/dz + du_z/dr)^2 */
    for (int i = 1; i < nr; i++) {
        double r_f = i * dr;
        for (int j = 1; j < nz; j++) {
            double Wv = 2.0 * M_PI * r_f * dr * dz;
            double coef = eta_v[i * (nz + 1) + j] * Wv * Ascale;
            int ids[4]; double cs[4];
            ids[0] = dof_id(i, j, 1, nz);     cs[0] =  1.0 / dz;
            ids[1] = dof_id(i, j - 1, 1, nz); cs[1] = -1.0 / dz;
            ids[2] = dof_id(i, j, 2, nz);     cs[2] =  1.0 / dr;
            ids[3] = dof_id(i - 1, j, 2, nz); cs[3] = -1.0 / dr;
            for (int a = 0; a < 4; a++)
                for (int b = 0; b < 4; b++)
                    band_add(ab, ldab, kl, ku, ids[a], ids[b], coef * cs[a] * cs[b]);
        }
        /* Optional no-slip top at j = nz: ghost ur[i,nz] = -ur[i,nz-1], half-cell weight */
        if (p->no_slip_top) {
            double Wv = M_PI * r_f * dr * dz;
            double coef = eta_v[i * (nz + 1) + nz] * Wv * Ascale;
            int id = dof_id(i, nz - 1, 1, nz);
            double c = -2.0 / dz;
            band_add(ab, ldab, kl, ku, id, id, coef * c * c);
        }
    }

    /* 3. Pressure gradient & divergence (exact transpose: -p * Wc * div(u)) */
    for (int i = 0; i < nr; i++) {
        double r_c = (i + 0.5) * dr;
        double r_l = i * dr;
        double r_r = (i + 1) * dr;
        double Wc = 2.0 * M_PI * r_c * dr * dz;
        int ip = dof_id(i, 0, 0, nz); (void)ip;
        for (int j = 0; j < nz; j++) {
            int p_id = dof_id(i, j, 0, nz);
            int pin = (i == 0 && j == 0);
            /* flux coefficients for V*div(u) = sum q_a u_a */
            int ids[4]; double qs[4]; int nc = 0;
            if (i > 0)      { ids[nc] = dof_id(i, j, 1, nz);     qs[nc] = -2.0 * M_PI * r_l * dz; nc++; }
            if (i + 1 < nr) { ids[nc] = dof_id(i + 1, j, 1, nz); qs[nc] =  2.0 * M_PI * r_r * dz; nc++; }
            if (j > 0)      { ids[nc] = dof_id(i, j, 2, nz);     qs[nc] = -2.0 * M_PI * r_c * dr; nc++; }
            if (j + 1 < nz) { ids[nc] = dof_id(i, j + 1, 2, nz); qs[nc] =  2.0 * M_PI * r_c * dr; nc++; }
            (void)Wc;
            for (int a = 0; a < nc; a++) {
                double gval = -qs[a] * p_scale * Ascale;
                /* Momentum row gets -q * p_scale * Ascale * p */
                band_add(ab, ldab, kl, ku, ids[a], p_id, gval);
                /* Continuity row (unless pinned cell 0,0) gets symmetric entry */
                if (!pin) band_add(ab, ldab, kl, ku, p_id, ids[a], gval);
            }
            if (pin) {
                band_add(ab, ldab, kl, ku, p_id, p_id, 1.0);
                rhs[p_id] = 0.0;
            }
        }
    }

    /* 4. Dummy identity equations for fixed boundary faces ur[0,j]=0 and uz[i,0]=0 */
    for (int j = 0; j < nz; j++) {
        int id = dof_id(0, j, 1, nz);
        band_add(ab, ldab, kl, ku, id, id, 1.0);
        rhs[id] = 0.0;
    }
    for (int i = 0; i < nr; i++) {
        int id = dof_id(i, 0, 2, nz);
        band_add(ab, ldab, kl, ku, id, id, 1.0);
        rhs[id] = 0.0;
    }

    /* 5. Buoyancy RHS on z-momentum faces uz[i,j] (j=1..nz-1): f_z = -drho * g */
    for (int i = 0; i < nr; i++) {
        double r_c = (i + 0.5) * dr;
        double Wz = 2.0 * M_PI * r_c * dr * dz;
        for (int j = 1; j < nz; j++) {
            double drho_f = 0.5 * (drho[i * nz + (j - 1)] + drho[i * nz + j]);
            int id = dof_id(i, j, 2, nz);
            rhs[id] = -drho_f * G_ACC * Wz * Ascale;
        }
    }

    int info = 0;
    dgbtrf_(&n, &n, &kl, &ku, ab, &ldab, ipiv, &info);
    if (info != 0) {
        fprintf(stderr, "dgbtrf failed with info=%d\n", info);
        exit(1);
    }
    int nrhs = 1;
    char trans = 'N';
    dgbtrs_(&trans, &n, &kl, &ku, &nrhs, ab, &ldab, ipiv, rhs, &n, &info);
    if (info != 0) {
        fprintf(stderr, "dgbtrs failed with info=%d\n", info);
        exit(1);
    }

    /* Unpack */
    for (int i = 0; i <= nr; i++)
        for (int j = 0; j < nz; j++)
            ur[i * nz + j] = (i == 0 || i == nr) ? 0.0 : rhs[dof_id(i, j, 1, nz)];
    for (int i = 0; i < nr; i++)
        for (int j = 0; j <= nz; j++)
            uz[i * (nz + 1) + j] = (j == 0 || j == nz) ? 0.0 : rhs[dof_id(i, j, 2, nz)];
    double p_top_sum = 0.0, area_sum = 0.0;
    for (int i = 0; i < nr; i++) {
        double area = 2.0 * M_PI * (i + 0.5) * dr * dr;
        p_top_sum += rhs[dof_id(i, nz - 1, 0, nz)] * p_scale * area;
        area_sum += area;
    }
    double p_shift = p_top_sum / area_sum;
    for (int i = 0; i < nr; i++)
        for (int j = 0; j < nz; j++)
            pres[i * nz + j] = rhs[dof_id(i, j, 0, nz)] * p_scale - p_shift;

    /* Check max relative divergence */
    double umax = 1.0e-30;
    for (int i = 0; i <= nr; i++)
        for (int j = 0; j < nz; j++)
            if (fabs(ur[i * nz + j]) > umax) umax = fabs(ur[i * nz + j]);
    for (int i = 0; i < nr; i++)
        for (int j = 0; j <= nz; j++)
            if (fabs(uz[i * (nz + 1) + j]) > umax) umax = fabs(uz[i * (nz + 1) + j]);
    double max_div = 0.0, div00 = 0.0;
    for (int i = 0; i < nr; i++) {
        double r_c = (i + 0.5) * dr;
        double r_l = i * dr, r_r = (i + 1) * dr;
        for (int j = 0; j < nz; j++) {
            double dv = (r_r * ur[(i + 1) * nz + j] - r_l * ur[i * nz + j]) / (r_c * dr)
                      + (uz[i * (nz + 1) + j + 1] - uz[i * (nz + 1) + j]) / dz;
            double rel = fabs(dv) * Lref / umax;
            if (rel > max_div) max_div = rel;
            if (i == 0 && j == 0) div00 = rel;
        }
    }
    *max_div_out = max_div;
    *div_cell00_out = div00;
}

/* Bilinear interpolation of staggered velocities at (r, z) */
static void interp_vel(const Params *p, const double *ur, const double *uz,
                       double r, double z, double *vr, double *vz) {
    int nr = p->nr, nz = p->nz;
    double dr = p->rmax / nr, dz = p->zmax / nz;
    if (r < 0.0) r = 0.0;
    if (r > p->rmax) r = p->rmax;
    if (z < 0.0) z = 0.0;
    if (z > p->zmax) z = p->zmax;

    /* ur lives at (i*dr, (j+0.5)*dz), i=0..nr, j=0..nz-1 */
    double fr = r / dr;
    int i0 = (int)floor(fr);
    if (i0 < 0) i0 = 0;
    if (i0 >= nr) i0 = nr - 1;
    double xr = fr - i0;
    double fz = z / dz - 0.5;
    int j0 = (int)floor(fz);
    double xz = fz - j0;
    if (j0 < 0) { j0 = 0; xz = 0.0; }          /* free-slip ghost ur[i,-1]=ur[i,0] */
    if (j0 >= nz - 1) { j0 = nz - 2; xz = 1.0; } /* free-slip ghost; for no-slip clamp below */
    if (p->no_slip_top && fz > nz - 1) {
        double alpha_top = 1.0 - (z - (nz - 0.5) * dz) / (0.5 * dz);
        if (alpha_top < 0.0) alpha_top = 0.0;
        double u_top = ur[i0 * nz + (nz - 1)] * (1.0 - xr) + ur[(i0 + 1) * nz + (nz - 1)] * xr;
        *vr = u_top * alpha_top;
    } else {
        *vr = ur[i0 * nz + j0] * (1.0 - xr) * (1.0 - xz)
            + ur[(i0 + 1) * nz + j0] * xr * (1.0 - xz)
            + ur[i0 * nz + (j0 + 1)] * (1.0 - xr) * xz
            + ur[(i0 + 1) * nz + (j0 + 1)] * xr * xz;
    }

    /* uz lives at ((i+0.5)*dr, j*dz), i=0..nr-1, j=0..nz */
    fr = r / dr - 0.5;
    i0 = (int)floor(fr);
    xr = fr - i0;
    if (i0 < 0) { i0 = 0; xr = 0.0; }          /* axis symmetry uz[-1,j]=uz[0,j] */
    if (i0 >= nr - 1) { i0 = nr - 2; xr = 1.0; } /* free-slip outer wall */
    fz = z / dz;
    j0 = (int)floor(fz);
    if (j0 < 0) j0 = 0;
    if (j0 >= nz) j0 = nz - 1;
    xz = fz - j0;
    *vz = uz[i0 * (nz + 1) + j0] * (1.0 - xr) * (1.0 - xz)
        + uz[(i0 + 1) * (nz + 1) + j0] * xr * (1.0 - xz)
        + uz[i0 * (nz + 1) + (j0 + 1)] * (1.0 - xr) * xz
        + uz[(i0 + 1) * (nz + 1) + (j0 + 1)] * xr * xz;
}

static double interp_cell(const Params *p, const double *field, double r, double z) {
    int nr = p->nr, nz = p->nz;
    double dr = p->rmax / nr, dz = p->zmax / nz;
    double fr = r / dr - 0.5;
    double fz = z / dz - 0.5;
    int i0 = (int)floor(fr), j0 = (int)floor(fz);
    double xr = fr - i0, xz = fz - j0;
    if (i0 < 0) { i0 = 0; xr = 0.0; }
    if (i0 >= nr - 1) { i0 = nr - 2; xr = 1.0; }
    if (j0 < 0) { j0 = 0; xz = 0.0; }
    if (j0 >= nz - 1) { j0 = nz - 2; xz = 1.0; }
    return field[i0 * nz + j0] * (1.0 - xr) * (1.0 - xz)
         + field[(i0 + 1) * nz + j0] * xr * (1.0 - xz)
         + field[i0 * nz + (j0 + 1)] * (1.0 - xr) * xz
         + field[(i0 + 1) * nz + (j0 + 1)] * xr * xz;
}

static double van_leer(double r) {
    if (r <= 0.0) return 0.0;
    return (2.0 * r) / (1.0 + r);
}

/* One explicit conservative FV TVD advection RHS: dT/dt = -div(u T) */
static void advect_rhs(const Params *p, const double *T, const double *ur, const double *uz, double *rhs) {
    int nr = p->nr, nz = p->nz;
    double dr = p->rmax / nr, dz = p->zmax / nz;
    memset(rhs, 0, (size_t)nr * nz * sizeof(double));

    /* Radial fluxes at interior vertical faces i=1..nr-1 */
    for (int i = 1; i < nr; i++) {
        double r_f = i * dr;
        for (int j = 0; j < nz; j++) {
            double u = ur[i * nz + j];
            double Tf;
            if (u >= 0.0) {
                double Tm = (i >= 2) ? T[(i - 2) * nz + j] : T[(i - 1) * nz + j];
                double Tc = T[(i - 1) * nz + j];
                double Tp = T[i * nz + j];
                double d_up = Tc - Tm, d_dn = Tp - Tc;
                double phi = (fabs(d_dn) > 1e-14) ? van_leer(d_up / d_dn) : 0.0;
                Tf = Tc + 0.5 * phi * d_dn;
            } else {
                double Tp = (i + 1 < nr) ? T[(i + 1) * nz + j] : T[i * nz + j];
                double Tc = T[i * nz + j];
                double Tm = T[(i - 1) * nz + j];
                double d_up = Tp - Tc, d_dn = Tc - Tm;
                double phi = (fabs(d_dn) > 1e-14) ? van_leer(d_up / d_dn) : 0.0;
                Tf = Tc - 0.5 * phi * d_dn;
            }
            double flux = r_f * u * Tf;
            rhs[(i - 1) * nz + j] -= flux / (((i - 0.5) * dr) * dr);
            rhs[i * nz + j]       += flux / (((i + 0.5) * dr) * dr);
        }
    }

    /* Vertical fluxes at interior horizontal faces j=1..nz-1 */
    for (int i = 0; i < nr; i++) {
        for (int j = 1; j < nz; j++) {
            double w = uz[i * (nz + 1) + j];
            double Tf;
            if (w >= 0.0) {
                double Tm = (j >= 2) ? T[i * nz + (j - 2)] : T[i * nz + (j - 1)];
                double Tc = T[i * nz + (j - 1)];
                double Tp = T[i * nz + j];
                double d_up = Tc - Tm, d_dn = Tp - Tc;
                double phi = (fabs(d_dn) > 1e-14) ? van_leer(d_up / d_dn) : 0.0;
                Tf = Tc + 0.5 * phi * d_dn;
            } else {
                double Tp = (j + 1 < nz) ? T[i * nz + (j + 1)] : T[i * nz + j];
                double Tc = T[i * nz + j];
                double Tm = T[i * nz + (j - 1)];
                double d_up = Tp - Tc, d_dn = Tc - Tm;
                double phi = (fabs(d_dn) > 1e-14) ? van_leer(d_up / d_dn) : 0.0;
                Tf = Tc - 0.5 * phi * d_dn;
            }
            double flux = w * Tf / dz;
            rhs[i * nz + (j - 1)] -= flux;
            rhs[i * nz + j]       += flux;
        }
    }
}

/* Implicit backward-Euler diffusion + explicit source (adiabatic + phase latent heat + viscous heating) */
static void step_diff_and_sources(const Params *p, double dt, double *T, const double *Ta,
                                  const double *ur, const double *uz, const double *eta_c,
                                  double T410, double T660, double rho410, double rho660,
                                  double Tgt, double rhogt) {
    int nr = p->nr, nz = p->nz;
    double dr = p->rmax / nr, dz = p->zmax / nz;
    int m = nr * nz;
    int kl = nz, ku = nz, ldab = 2 * kl + ku + 1;

    static double *ab = NULL, *rhs = NULL;
    static int *ipiv = NULL;
    static int alloc_m = 0;
    if (m != alloc_m) {
        free(ab); free(rhs); free(ipiv);
        ab = (double *)calloc((size_t)ldab * m, sizeof(double));
        rhs = (double *)calloc((size_t)m, sizeof(double));
        ipiv = (int *)malloc((size_t)m * sizeof(int));
        alloc_m = m;
    } else {
        memset(ab, 0, (size_t)ldab * m * sizeof(double));
    }

    for (int i = 0; i < nr; i++) {
        double r_c = (i + 0.5) * dr;
        double r_l = i * dr, r_r = (i + 1) * dr;
        for (int j = 0; j < nz; j++) {
            int idx = i * nz + j;
            double d = p->zmax - (j + 0.5) * dz;
            double Tc = T[idx];
            double uc = 0.5 * (ur[i * nz + j] + ur[(i + 1) * nz + j]); (void)uc;
            double wc = 0.5 * (uz[i * (nz + 1) + j] + uz[i * (nz + 1) + j + 1]);

            /* Effective heat capacity & latent heat advection coupling (Christensen & Yuen 1985) */
            double cp_eff = CP_REF;
            double src = 0.0;
            if (!p->no_adiab) {
                src -= alpha_of_d(p, d) * G_ACC * Tc * wc; /* W/kg -> divide by cp_eff below */
            }
            if (!p->no_latent && !p->no_phase) {
                double gp410 = dgamma_dpi(d, Tc, p->d410, T410, rho410, p->gamma410, p->dw_phase);
                double gp660 = dgamma_dpi(d, Tc, p->d660, T660, rho660, p->gamma660, p->dw_phase);
                cp_eff += (p->gamma410 * p->gamma410 * p->drho410 * Tc / (rho410 * rho410)) * gp410
                        + (p->gamma660 * p->gamma660 * p->drho660 * Tc / (rho660 * rho660)) * gp660;
                /* Note sign: d(d)/dt = -wc, so -(gamma*drho*T/rho_k^2)*rho_k*g*gp*wc;
                 * for gamma660<0 and wc>0, this is POSITIVE (exothermic warming!) */
                src -= (p->gamma410 * p->drho410 * Tc / (rho410 * rho410)) * rho410 * G_ACC * gp410 * wc
                     + (p->gamma660 * p->drho660 * Tc / (rho660 * rho660)) * rho660 * G_ACC * gp660 * wc;
                if (p->drho_gt > 0.0) {
                    double gpgt = dgamma_dpi(d, Tc, p->d_gt, Tgt, rhogt, p->gamma_gt, p->dw_gt);
                    cp_eff += (p->gamma_gt * p->gamma_gt * p->drho_gt * Tc / (rhogt * rhogt)) * gpgt;
                    src    -= (p->gamma_gt * p->drho_gt * Tc / (rhogt * rhogt)) * rhogt * G_ACC * gpgt * wc;
                }
            }
            if (!p->no_visc_heat) {
                double err = (ur[(i + 1) * nz + j] - ur[i * nz + j]) / dr;
                double ezz = (uz[i * (nz + 1) + j + 1] - uz[i * (nz + 1) + j]) / dz;
                double ett = 0.5 * (ur[(i + 1) * nz + j] + ur[i * nz + j]) / r_c;
                /* cell-centered shear rate from adjacent faces */
                double ur_t = (j + 1 < nz) ? 0.5 * (ur[i * nz + j + 1] + ur[(i + 1) * nz + j + 1])
                                           : (p->no_slip_top ? -0.5 * (ur[i * nz + j] + ur[(i + 1) * nz + j])
                                                             :  0.5 * (ur[i * nz + j] + ur[(i + 1) * nz + j]));
                double ur_b = (j > 0) ? 0.5 * (ur[i * nz + j - 1] + ur[(i + 1) * nz + j - 1])
                                      : 0.5 * (ur[i * nz + j] + ur[(i + 1) * nz + j]);
                double durdz = (ur_t - ur_b) / (2.0 * dz);
                double uz_r = (i + 1 < nr) ? 0.5 * (uz[(i + 1) * (nz + 1) + j] + uz[(i + 1) * (nz + 1) + j + 1])
                                           : 0.5 * (uz[i * (nz + 1) + j] + uz[i * (nz + 1) + j + 1]);
                double uz_l = (i > 0) ? 0.5 * (uz[(i - 1) * (nz + 1) + j] + uz[(i - 1) * (nz + 1) + j + 1])
                                      : 0.5 * (uz[i * (nz + 1) + j] + uz[i * (nz + 1) + j + 1]);
                double duzdr = (uz_r - uz_l) / (2.0 * dr);
                double erz = 0.5 * (durdz + duzdr);
                double phi_v = 2.0 * eta_c[idx] * (err * err + ezz * ezz + ett * ett + 2.0 * erz * erz);
                src += phi_v / RHO0_EQ;
            }
            double k_eff = p->kappa * (CP_REF / cp_eff);
            double diag = 1.0;
            rhs[idx] = Tc + dt * (src / cp_eff);

            /* Radial diffusion: insulating at r=0 and r=rmax */
            if (i > 0) {
                double c_l = dt * k_eff * r_l / (r_c * dr * dr);
                diag += c_l;
                band_add(ab, ldab, kl, ku, idx, (i - 1) * nz + j, -c_l);
            }
            if (i + 1 < nr) {
                double c_r = dt * k_eff * r_r / (r_c * dr * dr);
                diag += c_r;
                band_add(ab, ldab, kl, ku, idx, (i + 1) * nz + j, -c_r);
            }
            /* Vertical diffusion: Dirichlet T=Tsurf at top (j=nz-1 ghost: T_surf at z=zmax),
             * insulating excess heat flux at bottom (d(T-Ta)/dz = 0) */
            if (j > 0) {
                double c_b = dt * k_eff / (dz * dz);
                diag += c_b;
                band_add(ab, ldab, kl, ku, idx, i * nz + (j - 1), -c_b);
            } else {
                /* Bottom ghost: T_{-1} = T_0 + (Ta(zmax+0.5dz) - Ta(zmax-0.5dz)) */
                double dTa_bot = (nz > 1) ? (Ta[0] - Ta[1]) : 0.0;
                rhs[idx] += dt * k_eff * dTa_bot / (dz * dz);
            }
            if (j + 1 < nz) {
                double c_t = dt * k_eff / (dz * dz);
                diag += c_t;
                band_add(ab, ldab, kl, ku, idx, i * nz + (j + 1), -c_t);
            } else {
                /* Dirichlet T = Tsurf at distance dz/2 above cell center */
                double c_t = dt * k_eff * 2.0 / (dz * dz);
                diag += c_t;
                rhs[idx] += c_t * p->Tsurf;
            }
            band_add(ab, ldab, kl, ku, idx, idx, diag);
        }
    }
    int info = 0, nrhs = 1;
    char trans = 'N';
    dgbtrf_(&m, &m, &kl, &ku, ab, &ldab, ipiv, &info);
    if (info != 0) { fprintf(stderr, "temp dgbtrf failed: %d\n", info); exit(1); }
    dgbtrs_(&trans, &m, &kl, &ku, &nrhs, ab, &ldab, ipiv, rhs, &m, &info);
    if (info != 0) { fprintf(stderr, "temp dgbtrs failed: %d\n", info); exit(1); }
    memcpy(T, rhs, (size_t)m * sizeof(double));
}

static void compute_eta_and_drho(const Params *p, const double *T, const double *Ta, const double *C,
                                 double T410, double T660, double rho410, double rho660,
                                 double Tgt, double rhogt,
                                 double *eta_c, double *eta_v, double *drho) {
    int nr = p->nr, nz = p->nz;
    double dr = p->rmax / nr, dz = p->zmax / nz;
    for (int i = 0; i < nr; i++) {
        for (int j = 0; j < nz; j++) {
            int idx = i * nz + j;
            double d = p->zmax - (j + 0.5) * dz;
            double rho_r = rho_ref_of_d(p, d);
            double al = alpha_of_d(p, d);
            double dr_th = -rho_r * al * (T[idx] - Ta[j]);
            double dr_c = drho_comp_at_d(p, d) * C[idx];
            double dr_ph = 0.0;
            if (!p->no_phase) {
                double g410 = gamma_phase(d, T[idx], p->d410, T410, rho410, p->gamma410, p->dw_phase);
                double g410a = gamma_phase(d, Ta[j], p->d410, T410, rho410, p->gamma410, p->dw_phase);
                double g660 = gamma_phase(d, T[idx], p->d660, T660, rho660, p->gamma660, p->dw_phase);
                double g660a = gamma_phase(d, Ta[j], p->d660, T660, rho660, p->gamma660, p->dw_phase);
                dr_ph = p->drho410 * (g410 - g410a) + p->drho660 * (g660 - g660a);
                if (p->drho_gt > 0.0) {
                    double ggt  = gamma_phase(d, T[idx], p->d_gt, Tgt, rhogt, p->gamma_gt, p->dw_gt);
                    double ggta = gamma_phase(d, Ta[j],  p->d_gt, Tgt, rhogt, p->gamma_gt, p->dw_gt);
                    dr_ph += p->drho_gt * (ggt - ggta);
                }
            }
            drho[idx] = dr_th + dr_c + dr_ph;
            eta_c[idx] = eta_of(p, d, T[idx], Ta[j], C[idx]);
        }
    }
    /* Geometric mean viscosity at vertices (Gerya 2010 log-mean) */
    for (int i = 0; i <= nr; i++) {
        for (int j = 0; j <= nz; j++) {
            int il = (i > 0) ? i - 1 : 0;
            int ir = (i < nr) ? i : nr - 1;
            int jb = (j > 0) ? j - 1 : 0;
            int jt = (j < nz) ? j : nz - 1;
            double ls = 0.25 * (log(eta_c[il * nz + jb]) + log(eta_c[ir * nz + jb])
                              + log(eta_c[il * nz + jt]) + log(eta_c[ir * nz + jt]));
            eta_v[i * (nz + 1) + j] = exp(ls);
        }
    }
    (void)dr;
}

static void project_markers_to_C(const Params *p, const Marker *mk, int nmk, double *C) {
    int nr = p->nr, nz = p->nz;
    double dr = p->rmax / nr, dz = p->zmax / nz;
    static double *wsum = NULL, *csum = NULL;
    static int alloc_m = 0;
    int m = nr * nz;
    if (m != alloc_m) {
        free(wsum); free(csum);
        wsum = (double *)malloc((size_t)m * sizeof(double));
        csum = (double *)malloc((size_t)m * sizeof(double));
        alloc_m = m;
    }
    memset(wsum, 0, (size_t)m * sizeof(double));
    memset(csum, 0, (size_t)m * sizeof(double));

    for (int k = 0; k < nmk; k++) {
        double fr = mk[k].r / dr - 0.5;
        double fz = mk[k].z / dz - 0.5;
        int i0 = (int)floor(fr), j0 = (int)floor(fz);
        double xr = fr - i0, xz = fz - j0;
        double wt = mk[k].vol;
        double cv = wt * mk[k].c;
        for (int di = 0; di <= 1; di++) {
            int ii = i0 + di;
            if (ii < 0 || ii >= nr) continue;
            double wx = (di == 0) ? (1.0 - xr) : xr;
            for (int dj = 0; dj <= 1; dj++) {
                int jj = j0 + dj;
                if (jj < 0 || jj >= nz) continue;
                double wz = (dj == 0) ? (1.0 - xz) : xz;
                double w = wt * wx * wz;
                wsum[ii * nz + jj] += w;
                csum[ii * nz + jj] += cv * wx * wz;
            }
        }
    }
    for (int idx = 0; idx < m; idx++) {
        C[idx] = (wsum[idx] > 0.0) ? (csum[idx] / wsum[idx]) : 0.0;
    }
}

static void init_defaults(Params *p) {
    memset(p, 0, sizeof(*p));
    p->nr = 120; p->nz = 80;
    p->rmax = 2000.0 * KM;
    p->zmax = 1320.0 * KM;

    p->rp = 1000.0 * KM;
    p->hp = 300.0 * KM;
    p->d_pond_top = 660.0 * KM;
    p->edge_w = 30.0 * KM;
    p->dT_pond = 350.0;
    p->dRho_c = 0.0;
    p->use_B = 0; p->B_in = 0.0;
    p->seed_amp = 0.05;
    p->seed_r = 250.0 * KM;
    p->pond_shape = 0;
    p->ecl_mode = 0;
    p->ecl_frac = 0.0;

    p->eta_um = 3.0e20;
    p->eta_lm = 1.0e22;
    p->d_visc = 660.0 * KM;
    p->w_visc = 25.0 * KM;
    p->eta_asth = 0.0;
    p->d_asth = 300.0 * KM;
    p->Ea = 300.0e3;
    p->zeta_c = 1.0;
    p->eta_min_fac = 0.01;
    p->eta_max_fac = 1000.0;
    p->no_slip_top = 0;

    p->Tp0 = 1600.0;
    p->Tsurf = 300.0;
    p->d_lab = 120.0 * KM;
    p->alpha0 = 3.0e-5;
    p->alpha_scale = 1800.0 * KM;
    p->kappa = 1.0e-6;
    p->d660 = 660.0 * KM;
    p->gamma660 = -2.5e6;
    p->drho660 = 260.0;
    p->d410 = 410.0 * KM;
    p->gamma410 = 3.0e6;
    p->drho410 = 180.0;
    p->d_gt = 700.0 * KM;
    p->gamma_gt = 1.5e6;
    p->drho_gt = 0.0;
    p->dw_gt = 35.0 * KM;
    p->rho_lm_660 = 4381.0;
    p->dw_phase = 15.0 * KM;
    p->no_phase = 0; p->no_latent = 0; p->no_adiab = 0; p->no_visc_heat = 0;

    p->d_melt_stop = -1.0; /* defaults to d_lab */
    p->r_split = 500.0 * KM;

    p->t_end = 15.0 * SEC_PER_MYR;
    p->cfl = 0.35;
    p->dt_max = 0.1 * SEC_PER_MYR;
    p->max_steps = 2000;
    p->mk_per_dir = 4;
    p->print_every = 10;
    p->dump_snap = 0;
    p->bench_mode = 0;
    p->bench_R = 100.0 * KM;
    p->bench_eta_d = 1.0e20;
    p->bench_drho = -30.0;
    p->bench_amp = 5.0 * KM;
    p->bench_h1 = 500.0 * KM;
    strcpy(p->out_prefix, "run");
}

static void parse_args(Params *p, int argc, char **argv) {
    for (int a = 1; a < argc; a++) {
        char *eq = strchr(argv[a], '=');
        if (!eq) continue;
        *eq = '\0';
        const char *k = argv[a];
        const char *v = eq + 1;
        if      (!strcmp(k, "nr")) p->nr = atoi(v);
        else if (!strcmp(k, "nz")) p->nz = atoi(v);
        else if (!strcmp(k, "rmax_km")) p->rmax = atof(v) * KM;
        else if (!strcmp(k, "zmax_km")) p->zmax = atof(v) * KM;
        else if (!strcmp(k, "rp_km")) p->rp = atof(v) * KM;
        else if (!strcmp(k, "hp_km")) p->hp = atof(v) * KM;
        else if (!strcmp(k, "d_pond_top_km")) p->d_pond_top = atof(v) * KM;
        else if (!strcmp(k, "edge_w_km")) p->edge_w = atof(v) * KM;
        else if (!strcmp(k, "dT_pond")) p->dT_pond = atof(v);
        else if (!strcmp(k, "dRho_c")) { p->dRho_c = atof(v); p->use_B = 0; }
        else if (!strcmp(k, "B")) { p->B_in = atof(v); p->use_B = 1; }
        else if (!strcmp(k, "seed_amp")) p->seed_amp = atof(v);
        else if (!strcmp(k, "seed_r_km")) p->seed_r = atof(v) * KM;
        else if (!strcmp(k, "pond_shape")) p->pond_shape = atoi(v);
        else if (!strcmp(k, "ecl_mode")) p->ecl_mode = atoi(v);
        else if (!strcmp(k, "ecl_frac")) p->ecl_frac = atof(v);
        else if (!strcmp(k, "eta_um")) p->eta_um = atof(v);
        else if (!strcmp(k, "eta_lm")) p->eta_lm = atof(v);
        else if (!strcmp(k, "d_visc_km")) p->d_visc = atof(v) * KM;
        else if (!strcmp(k, "w_visc_km")) p->w_visc = atof(v) * KM;
        else if (!strcmp(k, "eta_asth")) p->eta_asth = atof(v);
        else if (!strcmp(k, "d_asth_km")) p->d_asth = atof(v) * KM;
        else if (!strcmp(k, "Ea")) p->Ea = atof(v);
        else if (!strcmp(k, "zeta_c")) p->zeta_c = atof(v);
        else if (!strcmp(k, "eta_min_fac")) p->eta_min_fac = atof(v);
        else if (!strcmp(k, "eta_max_fac")) p->eta_max_fac = atof(v);
        else if (!strcmp(k, "no_slip_top")) p->no_slip_top = atoi(v);
        else if (!strcmp(k, "Tp0")) p->Tp0 = atof(v);
        else if (!strcmp(k, "d_lab_km")) p->d_lab = atof(v) * KM;
        else if (!strcmp(k, "alpha0")) p->alpha0 = atof(v);
        else if (!strcmp(k, "alpha_scale_km")) p->alpha_scale = atof(v) * KM;
        else if (!strcmp(k, "kappa")) p->kappa = atof(v);
        else if (!strcmp(k, "gamma660")) p->gamma660 = atof(v);
        else if (!strcmp(k, "drho660")) p->drho660 = atof(v);
        else if (!strcmp(k, "gamma410")) p->gamma410 = atof(v);
        else if (!strcmp(k, "drho410")) p->drho410 = atof(v);
        else if (!strcmp(k, "d_gt_km")) p->d_gt = atof(v) * KM;
        else if (!strcmp(k, "gamma_gt")) p->gamma_gt = atof(v);
        else if (!strcmp(k, "drho_gt")) p->drho_gt = atof(v);
        else if (!strcmp(k, "dw_gt_km")) p->dw_gt = atof(v) * KM;
        else if (!strcmp(k, "rho_lm_660")) p->rho_lm_660 = atof(v);
        else if (!strcmp(k, "dw_phase_km")) p->dw_phase = atof(v) * KM;
        else if (!strcmp(k, "no_phase")) p->no_phase = atoi(v);
        else if (!strcmp(k, "no_latent")) p->no_latent = atoi(v);
        else if (!strcmp(k, "no_adiab")) p->no_adiab = atoi(v);
        else if (!strcmp(k, "no_visc_heat")) p->no_visc_heat = atoi(v);
        else if (!strcmp(k, "d_melt_stop_km")) p->d_melt_stop = atof(v) * KM;
        else if (!strcmp(k, "r_split_km")) p->r_split = atof(v) * KM;
        else if (!strcmp(k, "t_end_myr")) p->t_end = atof(v) * SEC_PER_MYR;
        else if (!strcmp(k, "cfl")) p->cfl = atof(v);
        else if (!strcmp(k, "dt_max_myr")) p->dt_max = atof(v) * SEC_PER_MYR;
        else if (!strcmp(k, "max_steps")) p->max_steps = atoi(v);
        else if (!strcmp(k, "mk_per_dir")) p->mk_per_dir = atoi(v);
        else if (!strcmp(k, "print_every")) p->print_every = atoi(v);
        else if (!strcmp(k, "dump_snap")) p->dump_snap = atoi(v);
        else if (!strcmp(k, "bench_mode")) p->bench_mode = atoi(v);
        else if (!strcmp(k, "bench_R_km")) p->bench_R = atof(v) * KM;
        else if (!strcmp(k, "bench_eta_d")) p->bench_eta_d = atof(v);
        else if (!strcmp(k, "bench_drho")) p->bench_drho = atof(v);
        else if (!strcmp(k, "bench_amp_km")) p->bench_amp = atof(v) * KM;
        else if (!strcmp(k, "bench_h1_km")) p->bench_h1 = atof(v) * KM;
        else if (!strcmp(k, "out")) strncpy(p->out_prefix, v, sizeof(p->out_prefix) - 1);
        else { fprintf(stderr, "Unknown arg: %s\n", k); exit(1); }
    }
    if (p->d_melt_stop < 0.0) p->d_melt_stop = p->d_lab;
    if (p->use_B) {
        double dr_th660 = rho_ref_of_d(p, p->d660) * alpha_of_d(p, p->d660) * p->dT_pond;
        p->dRho_c = p->B_in * dr_th660;
    }
}

static void run_benchmarks(const Params *p) {
    int nr = p->nr, nz = p->nz;
    double dr = p->rmax / nr, dz = p->zmax / nz;
    double *eta_c = (double *)malloc((size_t)nr * nz * sizeof(double));
    double *eta_v = (double *)malloc((size_t)(nr + 1) * (nz + 1) * sizeof(double));
    double *drho  = (double *)malloc((size_t)nr * nz * sizeof(double));
    double *ur    = (double *)calloc((size_t)(nr + 1) * nz, sizeof(double));
    double *uz    = (double *)calloc((size_t)nr * (nz + 1), sizeof(double));
    double *pres  = (double *)calloc((size_t)nr * nz, sizeof(double));
    double max_div = 0.0, div00 = 0.0;

    if (p->bench_mode == 1) {
        /* Hadamard-Rybczynski sphere rising at domain center (0, zmax/2) with 6x6 subcell vol frac */
        double zc = 0.5 * p->zmax;
        double R = p->bench_R;
        double vol_num = 0.0;
        int ns = 6;
        for (int i = 0; i < nr; i++) {
            for (int j = 0; j < nz; j++) {
                double f_in = 0.0, w_tot = 0.0;
                for (int a = 0; a < ns; a++) {
                    double rs = i * dr + (a + 0.5) * dr / ns;
                    for (int b = 0; b < ns; b++) {
                        double zs = j * dz + (b + 0.5) * dz / ns;
                        double dist = sqrt(rs * rs + (zs - zc) * (zs - zc));
                        if (dist <= R) f_in += rs;
                        w_tot += rs;
                    }
                }
                double frac = f_in / w_tot;
                drho[i * nz + j] = frac * p->bench_drho;
                eta_c[i * nz + j] = exp(frac * log(p->bench_eta_d) + (1.0 - frac) * log(p->eta_um));
                vol_num += frac * 2.0 * M_PI * (i + 0.5) * dr * dr * dz;
            }
        }
        for (int i = 0; i <= nr; i++) {
            double r = i * dr;
            for (int j = 0; j <= nz; j++) {
                double z = j * dz;
                double dist = sqrt(r * r + (z - zc) * (z - zc));
                eta_v[i * (nz + 1) + j] = (dist <= R) ? p->bench_eta_d : p->eta_um;
            }
        }
        solve_stokes(p, eta_c, eta_v, drho, ur, uz, pres, &max_div, &div00);
        double num = 0.0, den = 0.0, uz_ctr = 0.0;
        for (int i = 0; i < nr; i++) {
            double r = (i + 0.5) * dr;
            for (int j = 0; j <= nz; j++) {
                double z = j * dz;
                if (sqrt(r * r + (z - zc) * (z - zc)) <= R) {
                    double w = 2.0 * M_PI * r * dr * dz;
                    num += w * uz[i * (nz + 1) + j];
                    den += w;
                }
            }
        }
        double vr_tmp, vz_tmp;
        interp_vel(p, ur, uz, 0.0, zc, &vr_tmp, &vz_tmp);
        uz_ctr = vz_tmp;
        double lam = p->eta_um / p->bench_eta_d;
        double R_eff = pow(3.0 * vol_num / (4.0 * M_PI), 1.0 / 3.0);
        double v_hr = (2.0 / 9.0) * (fabs(p->bench_drho) * G_ACC * R_eff * R_eff / p->eta_um)
                    * ((1.0 + lam) / (1.0 + (2.0 / 3.0) * lam));
        double v_mean = num / den;
        printf("BENCH_HR nr=%d nz=%d Rmax_km=%.1f Zmax_km=%.1f R_eff_km=%.3f eta_um=%.3e eta_d=%.3e "
               "v_HR=%.6e v_mean=%.6e v_ctr=%.6e ratio_mean=%.5f ratio_ctr=%.5f max_div=%.2e\n",
               nr, nz, p->rmax / KM, p->zmax / KM, R_eff / KM, p->eta_um, p->bench_eta_d,
               v_hr, v_mean, uz_ctr, v_mean / v_hr, uz_ctr / v_hr, max_div);
    } else if (p->bench_mode == 2) {
        /* Axisymmetric Bessel J0(k1*r) Rayleigh-Taylor linear growth rate (k1 = j_{1,1}/Rmax):
         * linearized buoyancy sheet of thickness dz centered at z = h1 to avoid subgrid aliasing */
        double k1 = 3.8317059702075123 / p->rmax;
        double h1 = p->bench_h1;
        double A = p->bench_amp;
        for (int i = 0; i < nr; i++) {
            double r = (i + 0.5) * dr;
            for (int j = 0; j < nz; j++) {
                double z = (j + 0.5) * dz;
                int is_low = (z < h1);
                eta_c[i * nz + j] = is_low ? p->bench_eta_d : p->eta_um;
                /* Distribute surface mass anomaly bench_drho * A * J0(k1*r) over the two cells straddling h1 */
                if (fabs(z - h1) <= dz) {
                    double w = (1.0 - fabs(z - h1) / dz) / dz;
                    drho[i * nz + j] = p->bench_drho * A * j0(k1 * r) * w;
                } else {
                    drho[i * nz + j] = 0.0;
                }
            }
        }
        for (int i = 0; i <= nr; i++) {
            for (int j = 0; j <= nz; j++) {
                double z = j * dz;
                if (fabs(z - h1) < 1e-6 * dz)
                    eta_v[i * (nz + 1) + j] = 0.5 * (p->bench_eta_d + p->eta_um);
                else
                    eta_v[i * (nz + 1) + j] = (z < h1) ? p->bench_eta_d : p->eta_um;
            }
        }
        solve_stokes(p, eta_c, eta_v, drho, ur, uz, pres, &max_div, &div00);
        double num = 0.0, den = 0.0;
        for (int i = 0; i < nr; i++) {
            double r = (i + 0.5) * dr;
            double vr, vz;
            interp_vel(p, ur, uz, r, h1, &vr, &vz);
            double jv = j0(k1 * r);
            num += r * vz * jv;
            den += r * jv * jv;
        }
        double uz_amp = num / den;
        double sigma_num = uz_amp / A;
        printf("BENCH_RT nr=%d nz=%d Rmax_km=%.1f Zmax_km=%.1f h1_km=%.1f k1=%.6e "
               "eta_um=%.3e eta_d=%.3e sigma_num=%.6e max_div=%.2e\n",
               nr, nz, p->rmax / KM, p->zmax / KM, h1 / KM, k1, p->eta_um, p->bench_eta_d, sigma_num, max_div);
    } else if (p->bench_mode == 3) {
        /* 1D phase buoyancy column (at fixed Tref=T660 / T410 / optional Tgt) & exact latent heat jump */
        double *Ta = (double *)malloc((size_t)nz * sizeof(double));
        double *dT_l = (double *)malloc((size_t)nz * sizeof(double));
        double T410, T660, rho410, rho660, Tgt, rhogt;
        build_ambient(p, Ta, dT_l, &T410, &T660, &rho410, &rho660, &Tgt, &rhogt);
        double int_ph660 = 0.0, int_ph410 = 0.0, int_phgt = 0.0;
        int M = 10000;
        double dd = p->zmax / M;
        for (int k = 0; k < M; k++) {
            double d = (k + 0.5) * dd;
            double g6 = gamma_phase(d, T660 + 300.0, p->d660, T660, rho660, p->gamma660, p->dw_phase)
                      - gamma_phase(d, T660,         p->d660, T660, rho660, p->gamma660, p->dw_phase);
            double g4 = gamma_phase(d, T410 + 300.0, p->d410, T410, rho410, p->gamma410, p->dw_phase)
                      - gamma_phase(d, T410,         p->d410, T410, rho410, p->gamma410, p->dw_phase);
            int_ph660 += p->drho660 * g6 * dd;
            int_ph410 += p->drho410 * g4 * dd;
            if (p->drho_gt > 0.0) {
                double gg = gamma_phase(d, Tgt + 300.0, p->d_gt, Tgt, rhogt, p->gamma_gt, p->dw_gt)
                          - gamma_phase(d, Tgt,         p->d_gt, Tgt, rhogt, p->gamma_gt, p->dw_gt);
                int_phgt += p->drho_gt * gg * dd;
            }
        }
        double ana_ph660 = -p->drho660 * p->gamma660 * 300.0 / (rho660 * G_ACC);
        double ana_ph410 = -p->drho410 * p->gamma410 * 300.0 / (rho410 * G_ACC);
        double d0 = 760.0 * KM, d1 = 560.0 * KM;
        double Tp_660 = T660 + 300.0, Tp_no_lat = Tp_660;
        double d_step = -100.0;
        int nst = (int)((d1 - d0) / d_step);
        for (int s = 0; s < nst; s++) {
            double d = d0 + (s + 0.5) * d_step;
            double gp6 = dgamma_dpi(d, Tp_660, p->d660, T660, rho660, p->gamma660, p->dw_phase);
            double cp_e = CP_REF + (p->gamma660 * p->gamma660 * p->drho660 * Tp_660 / (rho660 * rho660)) * gp6;
            double num_l = (p->gamma660 * p->drho660 * Tp_660 / (rho660 * rho660)) * rho660 * G_ACC * gp6;
            Tp_660 += (num_l / cp_e) * d_step;
        }
        double dT_lat_num = Tp_660 - Tp_no_lat;
        double dT_lat_ana = -p->gamma660 * p->drho660 * (Tp_no_lat + 0.5 * dT_lat_num) / (rho660 * rho660 * CP_REF);
        printf("BENCH_PHASE T410=%.2f T660=%.2f ph660_num=%.4e ph660_ana=%.4e rel=%.3e "
               "ph410_num=%.4e ph410_ana=%.4e rel=%.3e dT_lat660_num=%.3f dT_lat660_ana=%.3f\n",
               T410, T660, int_ph660, ana_ph660, fabs(int_ph660 - ana_ph660) / fabs(ana_ph660),
               int_ph410, ana_ph410, fabs(int_ph410 - ana_ph410) / fabs(ana_ph410),
               dT_lat_num, dT_lat_ana);
        if (p->drho_gt > 0.0) {
            double ana_phgt = -p->drho_gt * p->gamma_gt * 300.0 / (rhogt * G_ACC);
            printf("BENCH_PHASE_GT Tgt=%.2f rhogt=%.1f phgt_num=%.4e phgt_ana=%.4e rel=%.3e\n",
                   Tgt, rhogt, int_phgt, ana_phgt, fabs(int_phgt - ana_phgt) / fabs(ana_phgt));
        }
        free(Ta); free(dT_l);
    }

    free(eta_c); free(eta_v); free(drho); free(ur); free(uz); free(pres);
}

static void dump_snapshot(const Params *p, int step, double t_myr, const double *T, const double *Ta,
                          const double *C, const double *drho, const double *eta_c,
                          const double *ur, const double *uz, const double *pres) {
    char fname[512];
    snprintf(fname, sizeof(fname), "%s_snap_%04d.csv", p->out_prefix, step);
    FILE *f = fopen(fname, "w");
    if (!f) return;
    int nr = p->nr, nz = p->nz;
    double dr = p->rmax / nr, dz = p->zmax / nz;
    fprintf(f, "# t_myr=%.6f nr=%d nz=%d rmax_km=%.2f zmax_km=%.2f\n", t_myr, nr, nz, p->rmax/KM, p->zmax/KM);
    fprintf(f, "r_km,d_km,T_K,dT_K,C,drho,log10_eta,ur_myr,uz_myr,p_MPa\n");
    for (int i = 0; i < nr; i++) {
        double r_km = (i + 0.5) * dr / KM;
        for (int j = 0; j < nz; j++) {
            int idx = i * nz + j;
            double d_km = (p->zmax - (j + 0.5) * dz) / KM;
            double ur_c = 0.5 * (ur[i * nz + j] + ur[(i + 1) * nz + j]) * SEC_PER_YR;
            double uz_c = 0.5 * (uz[i * (nz + 1) + j] + uz[i * (nz + 1) + j + 1]) * SEC_PER_YR;
            fprintf(f, "%.2f,%.2f,%.2f,%.2f,%.4f,%.3f,%.3f,%.4f,%.4f,%.3f\n",
                    r_km, d_km, T[idx], T[idx] - Ta[j], C[idx], drho[idx],
                    log10(eta_c[idx]), ur_c, uz_c, pres[idx] * 1e-6);
        }
    }
    fclose(f);
}

int main(int argc, char **argv) {
    Params p;
    init_defaults(&p);
    parse_args(&p, argc, argv);

    if (p.bench_mode > 0) {
        run_benchmarks(&p);
        return 0;
    }

    int nr = p.nr, nz = p.nz;
    double dr = p.rmax / nr, dz = p.zmax / nz;
    size_t nc = (size_t)nr * nz;

    double *Ta = (double *)malloc((size_t)nz * sizeof(double));
    double *dT_lith = (double *)malloc((size_t)nz * sizeof(double));
    double T410, T660, rho410, rho660, Tgt, rhogt;
    build_ambient(&p, Ta, dT_lith, &T410, &T660, &rho410, &rho660, &Tgt, &rhogt);

    double *T    = (double *)malloc(nc * sizeof(double));
    double *Ttmp = (double *)malloc(nc * sizeof(double));
    double *rhs1 = (double *)malloc(nc * sizeof(double));
    double *rhs2 = (double *)malloc(nc * sizeof(double));
    double *C    = (double *)calloc(nc, sizeof(double));
    double *eta_c = (double *)malloc(nc * sizeof(double));
    double *eta_v = (double *)malloc((size_t)(nr + 1) * (nz + 1) * sizeof(double));
    double *drho  = (double *)malloc(nc * sizeof(double));
    double *ur    = (double *)calloc((size_t)(nr + 1) * nz, sizeof(double));
    double *uz    = (double *)calloc((size_t)nr * (nz + 1), sizeof(double));
    double *pres  = (double *)calloc(nc, sizeof(double));

    /* Precompute pressure P(d) table for fast melting lookups */
    double *P_tab = (double *)malloc((size_t)nz * sizeof(double));
    for (int j = 0; j < nz; j++) {
        double d = p.zmax - (j + 0.5) * dz;
        P_tab[j] = pressure_GPa(&p, d);
    }

    /* Pond volume helper: exact Gaussian h(r)=hp*exp(-(r/rp)^2) gives pi*rp^2*hp */
    double d_bot = p.d_pond_top + p.hp;
    for (int i = 0; i < nr; i++) {
        double r = (i + 0.5) * dr;
        for (int j = 0; j < nz; j++) {
            double d = p.zmax - (j + 0.5) * dz;
            double cf = 0.0;
            double bump = p.seed_amp * p.hp * exp(-(r * r) / (p.seed_r * p.seed_r));
            if (p.pond_shape == 0 || p.pond_shape == 2) {
                double d_top_loc = p.d_pond_top - bump;
                double s_r = 0.5 * (1.0 - tanh((r - p.rp) / p.edge_w));
                double s_t = 0.5 * (1.0 + tanh((d - d_top_loc) / p.edge_w));
                double s_b = 0.5 * (1.0 - tanh((d - d_bot) / p.edge_w));
                cf = s_r * s_t * s_b;
            } else if (p.pond_shape == 1) {
                double h_loc = p.hp * exp(-(r * r) / (p.rp * p.rp));
                double d_top_loc = p.d_pond_top - bump;
                double s_t = 0.5 * (1.0 + tanh((d - d_top_loc) / p.edge_w));
                double s_b = 0.5 * (1.0 - tanh((d - (p.d_pond_top + h_loc)) / p.edge_w));
                double s_r = 0.5 * (1.0 - tanh((r - p.rmax * 0.92) / p.edge_w));
                cf = s_r * s_t * s_b;
            } else {
                /* pond_shape=3: smooth-walled flat-top cylinder (broad taper edge_w) */
                double d_top_loc = p.d_pond_top - bump;
                double s_r = 0.5 * (1.0 - tanh((r - p.rp) / p.edge_w));
                double s_t = 0.5 * (1.0 + tanh((d - d_top_loc) / (0.25 * p.edge_w > 15.0 * KM ? 0.25 * p.edge_w : 15.0 * KM)));
                double s_b = 0.5 * (1.0 - tanh((d - d_bot) / (0.25 * p.edge_w > 15.0 * KM ? 0.25 * p.edge_w : 15.0 * KM)));
                cf = s_r * s_t * s_b;
            }
            C[i * nz + j] = cf;
            T[i * nz + j] = Ta[j] + dT_lith[j] + p.dT_pond * cf;
        }
    }

    /* Initialize markers across whole domain so C projection never hits empty cells */
    int mp = p.mk_per_dir;
    int nmk = nr * nz * mp * mp;
    Marker *mk = (Marker *)malloc((size_t)nmk * sizeof(Marker));
    if (!mk) { fprintf(stderr, "OOM markers\n"); exit(1); }
    double dmr = dr / mp, dmz = dz / mp;
    int idx_m = 0;
    double V_pond_init = 0.0;
    for (int i = 0; i < nr; i++) {
        for (int j = 0; j < nz; j++) {
            for (int a = 0; a < mp; a++) {
                double r = i * dr + (a + 0.5) * dmr;
                double vol_m = 2.0 * M_PI * r * dmr * dmz;
                for (int b = 0; b < mp; b++) {
                    double z = j * dz + (b + 0.5) * dmz;
                    double d = p.zmax - z;
                    double bump = p.seed_amp * p.hp * exp(-(r * r) / (p.seed_r * p.seed_r));
                    double cf = 0.0;
                    if (p.pond_shape == 0 || p.pond_shape == 2) {
                        double d_top_loc = p.d_pond_top - bump;
                        double s_r = 0.5 * (1.0 - tanh((r - p.rp) / p.edge_w));
                        double s_t = 0.5 * (1.0 + tanh((d - d_top_loc) / p.edge_w));
                        double s_b = 0.5 * (1.0 - tanh((d - d_bot) / p.edge_w));
                        cf = s_r * s_t * s_b;
                    } else if (p.pond_shape == 1) {
                        double h_loc = p.hp * exp(-(r * r) / (p.rp * p.rp));
                        double d_top_loc = p.d_pond_top - bump;
                        double s_t = 0.5 * (1.0 + tanh((d - d_top_loc) / p.edge_w));
                        double s_b = 0.5 * (1.0 - tanh((d - (p.d_pond_top + h_loc)) / p.edge_w));
                        double s_r = 0.5 * (1.0 - tanh((r - p.rmax * 0.92) / p.edge_w));
                        cf = s_r * s_t * s_b;
                    } else {
                        double d_top_loc = p.d_pond_top - bump;
                        double tw = (0.25 * p.edge_w > 15.0 * KM ? 0.25 * p.edge_w : 15.0 * KM);
                        double s_r = 0.5 * (1.0 - tanh((r - p.rp) / p.edge_w));
                        double s_t = 0.5 * (1.0 + tanh((d - d_top_loc) / tw));
                        double s_b = 0.5 * (1.0 - tanh((d - d_bot) / tw));
                        cf = s_r * s_t * s_b;
                    }
                    mk[idx_m].r = r;
                    mk[idx_m].z = z;
                    mk[idx_m].vol = vol_m;
                    mk[idx_m].c = cf;
                    mk[idx_m].f_peak = 0.0;
                    mk[idx_m].f_ecl_pk = 0.0;
                    mk[idx_m].d_min = d;
                    mk[idx_m].T_dmin = interp_cell(&p, T, r, z);
                    mk[idx_m].region = (cf >= 0.5) ? 1 : 0;
                    if (mk[idx_m].region) V_pond_init += vol_m;
                    idx_m++;
                }
            }
        }
    }
    project_markers_to_C(&p, mk, nmk, C);

    /* Open time series CSV */
    char ts_name[512];
    snprintf(ts_name, sizeof(ts_name), "%s_ts.csv", p.out_prefix);
    FILE *fts = fopen(ts_name, "w");
    if (!fts) { fprintf(stderr, "Cannot open %s\n", ts_name); exit(1); }
    fprintf(fts, "step,t_myr,dt_myr,umax_myr,max_div,div00,"
                 "V660_all_km3,V660_ax_km3,V410_all_km3,V250_all_km3,Vlab_all_km3,"
                 "Q660_flux_km3yr,Q660_ax_flux_km3yr,Q250_flux_km3yr,"
                 "d_top_ax_km,d_top_all_km,"
                 "dT_u410_K,drho_u410,dT_u250_K,drho_u250,C_u410_mean,"
                 "Vmelt_all_km3,Vmelt_ecl_all_km3,hdyn_ax_m,hdyn_max_m,"
                 "Vpond_tot_km3,Tmean_pond_K\n");

    /* Compute initial analytical diagnostics */
    double rho660_r = rho_ref_of_d(&p, p.d660);
    double alpha660 = alpha_of_d(&p, p.d660);
    double B_eff = p.dRho_c / (rho660_r * alpha660 * p.dT_pond);
    double P660_th = (p.drho660 * fabs(p.gamma660)) / (rho660_r * rho660_r * G_ACC * alpha660 * p.hp);
    double P660_eff = (1.0 - B_eff > 1e-6) ? P660_th / (1.0 - B_eff) : 1e9;
    fprintf(stderr, "START %s: %dx%d V_pond=%.3e km3 dT=%.0fK dRho_c=%.1f B=%.3f "
                    "P660_th=%.3f P660_eff=%.3f eta_um=%.2e eta_lm=%.2e g660=%.2fMPa/K "
                    "T410=%.1fK T660=%.1fK d_lab=%.0fkm\n",
            p.out_prefix, nr, nz, V_pond_init * 1e-9, p.dT_pond, p.dRho_c, B_eff,
            P660_th, P660_eff, p.eta_um, p.eta_lm, p.gamma660 * 1e-6, T410, T660, p.d_lab / KM);

    double t = 0.0;
    double next_snap_myr = 0.0;
    clock_t t_wall0 = clock();

    for (int step = 0; step <= p.max_steps; step++) {
        compute_eta_and_drho(&p, T, Ta, C, T410, T660, rho410, rho660, Tgt, rhogt, eta_c, eta_v, drho);
        double max_div = 0.0, div00 = 0.0;
        solve_stokes(&p, eta_c, eta_v, drho, ur, uz, pres, &max_div, &div00);

        double umax = 1e-30, ur_max = 1e-30, uz_max = 1e-30;
        for (int i = 0; i <= nr; i++)
            for (int j = 0; j < nz; j++)
                if (fabs(ur[i * nz + j]) > ur_max) ur_max = fabs(ur[i * nz + j]);
        for (int i = 0; i < nr; i++)
            for (int j = 0; j <= nz; j++)
                if (fabs(uz[i * (nz + 1) + j]) > uz_max) uz_max = fabs(uz[i * (nz + 1) + j]);
        umax = (ur_max > uz_max) ? ur_max : uz_max;

        /* Eulerian volume flux integrals across d=660 km and d=250 km (noise-free!) */
        double Q660_flux = 0.0, Q660_ax_flux = 0.0, Q250_flux = 0.0;
        double z660 = p.zmax - p.d660;
        double z250 = p.zmax - 250.0 * KM;
        for (int i = 0; i < nr; i++) {
            double r = (i + 0.5) * dr;
            double area = 2.0 * M_PI * r * dr;
            double vr, vz6, vz2;
            interp_vel(&p, ur, uz, r, z660, &vr, &vz6);
            double c6 = interp_cell(&p, C, r, z660);
            double fq6 = area * c6 * vz6 * SEC_PER_YR * 1e-9; /* km^3/yr */
            Q660_flux += fq6;
            if (r <= p.r_split) Q660_ax_flux += fq6;
            interp_vel(&p, ur, uz, r, z250, &vr, &vz2);
            double c2 = interp_cell(&p, C, r, z250);
            Q250_flux += area * c2 * vz2 * SEC_PER_YR * 1e-9;
        }

        /* Diagnostics from markers */
        double V660_all = 0.0, V660_ax = 0.0, V410_all = 0.0, V250_all = 0.0, Vlab_all = 0.0;
        double d_top_ax = p.zmax, d_top_all = p.zmax;
        double Vpond_tot = 0.0, T_pond_sum = 0.0;
        double dT_u410_s = 0.0, dr_u410_s = 0.0, C_u410_s = 0.0, w_u410 = 0.0;
        double dT_u250_s = 0.0, dr_u250_s = 0.0, w_u250 = 0.0;
        double Vmelt_all = 0.0, Vmelt_ecl_all = 0.0;

        for (int k = 0; k < nmk; k++) {
            if (!mk[k].region) continue;
            double d = p.zmax - mk[k].z;
            double v = mk[k].vol;
            double Tm = interp_cell(&p, T, mk[k].r, mk[k].z);
            Vpond_tot += v;
            T_pond_sum += v * Tm;
            if (d < d_top_all) d_top_all = d;
            int is_ax = (mk[k].r <= p.r_split);
            if (is_ax && d < d_top_ax) d_top_ax = d;
            if (d < p.d660) {
                V660_all += v;
                if (is_ax) V660_ax += v;
                if (d < p.d410 || d < 250.0 * KM) {
                    double fz = mk[k].z / dz - 0.5;
                    int j0 = (int)floor(fz); if (j0 < 0) j0 = 0; if (j0 >= nz - 1) j0 = nz - 2;
                    double xz = fz - j0; if (xz < 0.0) xz = 0.0; if (xz > 1.0) xz = 1.0;
                    double Taa = Ta[j0] * (1.0 - xz) + Ta[j0 + 1] * xz;
                    double drm = interp_cell(&p, drho, mk[k].r, mk[k].z);
                    double Cm = interp_cell(&p, C, mk[k].r, mk[k].z);
                    if (d < p.d410) {
                        V410_all += v;
                        dT_u410_s += v * (Tm - Taa);
                        dr_u410_s += v * drm;
                        C_u410_s += v * Cm;
                        w_u410 += v;
                    }
                    if (d < 250.0 * KM) {
                        V250_all += v;
                        dT_u250_s += v * (Tm - Taa);
                        dr_u250_s += v * drm;
                        w_u250 += v;
                    }
                }
                if (d < p.d_lab + 30.0 * KM) Vlab_all += v;
            }
            /* Decompression melting check (only when marker rises into [d_melt_stop, 350 km]) */
            if (d < 350.0 * KM && d >= p.d_melt_stop) {
                double fz = mk[k].z / dz - 0.5;
                int j0 = (int)floor(fz); if (j0 < 0) j0 = 0; if (j0 >= nz - 1) j0 = nz - 2;
                double xz = fz - j0; if (xz < 0.0) xz = 0.0; if (xz > 1.0) xz = 1.0;
                double Pgpa = P_tab[j0] * (1.0 - xz) + P_tab[j0 + 1] * xz;
                double Fp = katz2003_F_latent(Pgpa, Tm);
                if (Fp > mk[k].f_peak) mk[k].f_peak = Fp;
                if (p.ecl_frac > 0.0) {
                    double Fe = eclogite_F_latent(Pgpa, Tm);
                    if (Fe > mk[k].f_ecl_pk) mk[k].f_ecl_pk = Fe;
                }
            }
            if (d < mk[k].d_min) { mk[k].d_min = d; mk[k].T_dmin = Tm; }
            Vmelt_all += v * mk[k].f_peak * (1.0 - p.ecl_frac);
            Vmelt_ecl_all += v * mk[k].f_ecl_pk * p.ecl_frac;
        }

        double dT_u410 = (w_u410 > 0.0) ? (dT_u410_s / w_u410) : 0.0;
        double drho_u410 = (w_u410 > 0.0) ? (dr_u410_s / w_u410) : 0.0;
        double C_u410_mean = (w_u410 > 0.0) ? (C_u410_s / w_u410) : 0.0;
        double dT_u250 = (w_u250 > 0.0) ? (dT_u250_s / w_u250) : 0.0;
        double drho_u250 = (w_u250 > 0.0) ? (dr_u250_s / w_u250) : 0.0;
        double Tmean_pond = (Vpond_tot > 0.0) ? (T_pond_sum / Vpond_tot) : 0.0;

        /* Dynamic topography at top boundary: hdyn = (p - 2*eta*duz/dz)/(3300*g) */
        double hdyn_ax = 0.0, hdyn_max = -1e9;
        for (int i = 0; i < nr; i++) {
            double duzdz = (0.0 - uz[i * (nz + 1) + nz - 1]) / dz;
            double sig_zz = -pres[i * nz + nz - 1] + 2.0 * eta_c[i * nz + nz - 1] * duzdz;
            double h = -sig_zz / (3300.0 * G_ACC);
            if (i == 0) hdyn_ax = h;
            if (h > hdyn_max) hdyn_max = h;
        }

        double dt_adv = p.cfl * fmin(dr / ur_max, dz / uz_max);
        double dt = fmin(p.dt_max, dt_adv);
        if (t + dt > p.t_end) dt = p.t_end - t;

        double t_myr = t / SEC_PER_MYR;
        fprintf(fts, "%d,%.6f,%.6f,%.5e,%.2e,%.2e,"
                     "%.3e,%.3e,%.3e,%.3e,%.3e,"
                     "%.4e,%.4e,%.4e,"
                     "%.2f,%.2f,"
                     "%.2f,%.2f,%.2f,%.2f,%.4f,"
                     "%.3e,%.3e,%.2f,%.2f,"
                     "%.3e,%.2f\n",
                step, t_myr, dt / SEC_PER_MYR, umax * SEC_PER_YR, max_div, div00,
                V660_all * 1e-9, V660_ax * 1e-9, V410_all * 1e-9, V250_all * 1e-9, Vlab_all * 1e-9,
                Q660_flux, Q660_ax_flux, Q250_flux,
                d_top_ax / KM, d_top_all / KM,
                dT_u410, drho_u410, dT_u250, drho_u250, C_u410_mean,
                Vmelt_all * 1e-9, Vmelt_ecl_all * 1e-9, hdyn_ax, hdyn_max,
                Vpond_tot * 1e-9, Tmean_pond);

        if (p.dump_snap > 0 && t_myr + 1e-9 >= next_snap_myr) {
            dump_snapshot(&p, step, t_myr, T, Ta, C, drho, eta_c, ur, uz, pres);
            next_snap_myr += p.dump_snap;
        }
        if (step % p.print_every == 0 || t >= p.t_end - 1.0) {
            fprintf(stderr, "  step=%4d t=%6.3f Myr umax=%6.3f m/yr div=%.1e "
                            "dtop=%5.1fkm V660=%.2e V250=%.2e Q660=%.1f dTu250=%.0fK "
                            "dr250=%.1f Vm=%.2e+%.2e hd=%.0fm\n",
                    step, t_myr, umax * SEC_PER_YR, max_div, d_top_all / KM,
                    V660_all * 1e-9, V250_all * 1e-9, Q660_flux, dT_u250, drho_u250,
                    Vmelt_all * 1e-9, Vmelt_ecl_all * 1e-9, hdyn_max);
        }

        if (t >= p.t_end - 1.0 || step == p.max_steps) break;

        /* Strang-split thermal step: (dt/2) diff/src + dt RK2 TVD adv + (dt/2) diff/src */
        step_diff_and_sources(&p, 0.5 * dt, T, Ta, ur, uz, eta_c, T410, T660, rho410, rho660, Tgt, rhogt);

        advect_rhs(&p, T, ur, uz, rhs1);
        for (size_t q = 0; q < nc; q++) Ttmp[q] = T[q] + dt * rhs1[q];
        advect_rhs(&p, Ttmp, ur, uz, rhs2);
        for (size_t q = 0; q < nc; q++) T[q] = T[q] + 0.5 * dt * (rhs1[q] + rhs2[q]);

        step_diff_and_sources(&p, 0.5 * dt, T, Ta, ur, uz, eta_c, T410, T660, rho410, rho660, Tgt, rhogt);

        /* Advect markers with RK2 (midpoint) using bilinear staggered velocities */
        for (int k = 0; k < nmk; k++) {
            double r0 = mk[k].r, z0 = mk[k].z;
            double vr1, vz1, vr2, vz2;
            interp_vel(&p, ur, uz, r0, z0, &vr1, &vz1);
            double rm = r0 + 0.5 * dt * vr1;
            double zm = z0 + 0.5 * dt * vz1;
            if (rm < 0.0) rm = 0.0;
            if (rm > p.rmax) rm = p.rmax;
            if (zm < 0.0) zm = 0.0;
            if (zm > p.zmax) zm = p.zmax;
            interp_vel(&p, ur, uz, rm, zm, &vr2, &vz2);
            double r1 = r0 + dt * vr2;
            double z1 = z0 + dt * vz2;
            if (r1 < 0.0) r1 = -r1;
            if (r1 > p.rmax) r1 = 2.0 * p.rmax - r1;
            if (z1 < 0.0) z1 = -z1;
            if (z1 > p.zmax) z1 = 2.0 * p.zmax - z1;
            if (r1 < 0.0) { r1 = 0.0; }
            if (r1 > p.rmax) { r1 = p.rmax; }
            if (z1 < 0.0) { z1 = 0.0; }
            if (z1 > p.zmax) { z1 = p.zmax; }
            mk[k].r = r1; mk[k].z = z1;
        }
        project_markers_to_C(&p, mk, nmk, C);
        t += dt;
    }

    fclose(fts);
    double elapsed = (double)(clock() - t_wall0) / CLOCKS_PER_SEC;
    fprintf(stderr, "DONE %s in %.2f s\n", p.out_prefix, elapsed);

    free(Ta); free(dT_lith); free(T); free(Ttmp); free(rhs1); free(rhs2); free(C);
    free(eta_c); free(eta_v); free(drho); free(ur); free(uz); free(pres); free(P_tab); free(mk);
    return 0;
}
