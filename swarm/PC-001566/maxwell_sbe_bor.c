/*
 * maxwell_sbe_bor.c
 *
 * Multiscale 3D Axisymmetric (m=1 BOR-FDTD) Bidirectional Vector Maxwell +
 * 2-Band Houston-SU(2) Semiconductor Bloch Equation (SBE) Solver for Bulk
 * Solid-State High-Harmonic Generation (HHG).
 *
 * Discretization and scope
 *   1. Retain a single azimuthal m=1 field on a staggered (r,z) grid.
 *      The fourth-order interior z stencil reverts to second order at
 *      interfaces. Axis conditions couple neighbouring radial samples.
 *   2. Use a quadrature over a finite angular spectrum for the Gaussian
 *      total-field/scattered-field source. Vacuum leakage is measurable.
 *   3. Background dispersion via a semi-implicit pole update.
 *        Model A (primary)   UV pole at 10 eV and two-band response
 *        Model B (lossy)     Lorentz pole at 4.364 eV and two-band response
 *        Model L (linear)    n = 3.453
 *        Model V (vacuum)    n = 1
 *   4. Houston-frame two-band SBE with a midpoint Cayley rotation
 *      between two half dephasing steps. See solution.md for the current.
 *   5. The moving window can miss late returns. An optional reversed
 *      pass follows one echo. Gating, linearization, finite k quadrature
 *      and interpolation of the radial current all introduce errors.
 *
 * Single-threaded double precision. The plain build uses scalar loops.
 * See compare_kernels.py for the optional SIMD build and regression test.
 * Compile: gcc -O3 -march=native -Wall -Wextra -o maxwell_sbe_bor maxwell_sbe_bor.c -lm
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* SI & CODATA atomic-unit constants */
static const double C0    = 2.99792458e8;
static const double EPS0  = 8.8541878128e-12;
static const double MU0   = 1.25663706212e-6;
static const double HBAR  = 1.054571817e-34;
static const double QE    = 1.602176634e-19;
static const double AU_T  = 2.4188843265857e-17;     /* s */
static const double AU_E  = 5.14220674763e11;        /* V/m */
static const double AU_EV = 27.211386245988;         /* eV */
static const double AU_A0 = 5.29177210903e-11;       /* m */
/* 1 a.u. current density = e / (a0^2 * t_au); verify AU_J*AU_T/(EPS0*AU_E) == 4*pi */
static const double AU_J  = 1.602176634e-19 / (5.29177210903e-11 * 5.29177210903e-11 * 2.4188843265857e-17);

/* Silicon Gamma-X 2-band cosine fit (Table 1 of arXiv:2608.20306) */
static const double AC_EV[4] = { 1.85276, 0.97439, 0.22400, -0.01675 };
static const double AV_EV[4] = {-1.92365, 1.36351, 0.22474,  0.06152 };
static const double AT_AU[5] = { 5.19805, 0.41717, 0.03021,  0.04151, 0.07399 };
static const double SI_A0_ANG = 5.431;

typedef struct {
    char model;          /* 'A', 'B', 'L', 'V' */
    int use_sbe;         /* 0 = linear only, 1 = nonlinear SBE */
    int use_mw;          /* 0 = full static grid, 1 = moving window */
    int fp_echo;         /* 1 = reverse window after back facet for FP echo */
    int order4_z;        /* 1 = (2,4) in z, 0 = (2,2) Yee */
    int save_planes;     /* 1 = dump full (r,t) traces at obs_R, obs_T */
    int save_energy;     /* 1 = print Poynting energy balance */
    int save_snap;       /* 1 = save final/mid axial-radial envelope snapshot */

    double L_um;         /* Crystal thickness [um] */
    double Rmax_um;      /* Radial domain size [um] */
    double dr_nm;        /* Radial grid spacing [nm] */
    double dz_nm;        /* Axial grid spacing [nm] */
    double dt_as;        /* Time step [as], 0 => auto CFL */
    double cfl_frac;     /* Courant fraction (default 0.78 for (2,4), 0.90 for (2,2)) */
    double W_mw_um;      /* Moving window width [um] */
    double margin_um;    /* Leading/trailing margin inside moving window [um] */
    double z_pml_um;     /* z-PML thickness [um] */
    double r_pml_um;     /* r-PML thickness [um] */
    double z_src_um;     /* TFSF source plane [um] (negative, in front vacuum) */
    double z_obsR_um;    /* Reflection obs plane [um] (negative, < z_src) */
    double z_obsT_um;    /* Transmission obs offset after L [um] */
    double z_front_buf;  /* Distance from z_left_init to z=0 [um] */
    double z_back_buf;   /* Distance from L to z_right_final [um] */

    /* Incident pulse */
    double lam0_um;      /* Central wavelength [um] */
    double fwhm_fs;      /* Intensity FWHM [fs] */
    double w0_um;        /* Beam waist at z = zf_um [um] */
    double zf_um;        /* Vacuum focus plane [um] (0 = front facet) */
    double E0_Vm;        /* Incident peak E-field in vacuum [V/m] */
    double t0_fs;        /* Pulse peak time at z=0 [fs] */
    double T_extra_fs;   /* Extra tail ringdown time after pulse exits obsT [fs] */
    double T_max_fs;     /* Hard cap (0 = auto) */

    /* SBE & multiscale params */
    int Nk;              /* Houston k-points */
    int M_lin;           /* Linear SBE surrogate Lorentz poles */
    double T2_fs;        /* Dephasing time [fs] */
    double W_fac;        /* BZ weight multiplier in units of 1/a0^3 */
    double eps_act;      /* Cell activation threshold relative to E_ref (0 = all active) */
    double eps_ret;      /* Cell retirement E threshold relative to E_ref (0 = never retire) */
    double eps_ret_p;    /* Cell retirement |u,v| threshold */
    int sr;              /* Radial SBE evaluation stride (1,2,4,8...) */
    int shift_chunk;     /* Shift window by this many z-cells at a time */
    int max_slots;       /* Max SBE pool slots (0 = auto) */
    int record_stride;   /* Time-step stride for saved (r,t) traces (1=every step, 2, etc.) */
    int diag_every;      /* Progress print interval in steps */
    int obs_z_mode;      /* 0 = normal, 1 = record axial slice at z=z_probe for Gaussian test */
    double z_probe1_um, z_probe2_um;

    char out_prefix[256];
} Config;

typedef struct {
    double a, b, c;      /* J_new = a*J - b*P + c*(E_new + E_old) */
    double c_mid;        /* 0.5*c for implicit E update */
    double d_J;          /* 0.5*(1+a) */
    double d_P;          /* 0.5*b */
    double dt_half;      /* 0.5*dt */
} PoleCoeff;

static void init_pole(PoleCoeff *pc, double f_eV2, double w0_eV, double gam_eV, double dt) {
    double eV_to_rad = QE / HBAR;
    double w0 = w0_eV * eV_to_rad;
    double gam = gam_eV * eV_to_rad;
    double f = f_eV2 * eV_to_rad * eV_to_rad;
    double g2 = 0.5 * gam * dt;
    double w2 = 0.25 * w0 * w0 * dt * dt;
    double D = 1.0 + g2 + w2;
    pc->a = (1.0 - g2 - w2) / D;
    pc->b = (w0 * w0 * dt) / D;
    pc->c = (0.5 * EPS0 * f * dt) / D;
    pc->c_mid = 0.5 * pc->c;
    pc->d_J = 0.5 * (1.0 + pc->a);
    pc->d_P = 0.5 * pc->b;
    pc->dt_half = 0.5 * dt;
}

/* Gauss-Legendre quadrature on [a, b] */
static void gauss_legendre(int n, double a, double b, double *x, double *w) {
    int m = (n + 1) / 2;
    double xm = 0.5 * (b + a);
    double xl = 0.5 * (b - a);
    for (int i = 0; i < m; i++) {
        double z = cos(M_PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0, z1;
        do {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; j++) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            z1 = z;
            z = z1 - p1 / pp;
        } while (fabs(z - z1) > 1e-14);
        x[i] = xm - xl * z;
        x[n - 1 - i] = xm + xl * z;
        w[i] = 2.0 * xl / ((1.0 - z * z) * pp * pp);
        w[n - 1 - i] = w[i];
    }
}

/* Simple iterative radix-2 complex FFT (for init TFSF angular spectrum) */
static void fft_c(double *re, double *im, int n, int inv) {
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            double t = re[i]; re[i] = re[j]; re[j] = t;
            t = im[i]; im[i] = im[j]; im[j] = t;
        }
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = (inv ? 2.0 : -2.0) * M_PI / len;
        double wlr = cos(ang), wli = sin(ang);
        for (int i = 0; i < n; i += len) {
            double wr = 1.0, wi = 0.0;
            for (int j = 0; j < len / 2; j++) {
                int u = i + j, v = u + len / 2;
                double tr = re[v] * wr - im[v] * wi;
                double ti = re[v] * wi + im[v] * wr;
                re[v] = re[u] - tr; im[v] = im[u] - ti;
                re[u] += tr; im[u] += ti;
                double nwr = wr * wlr - wi * wli;
                wi = wr * wli + wi * wlr;
                wr = nwr;
            }
        }
    }
    if (inv) {
        double invn = 1.0 / n;
        for (int i = 0; i < n; i++) { re[i] *= invn; im[i] *= invn; }
    }
}

/* Precomputed nonparaxial m=1 incident Gaussian beam at z_src planes */
typedef struct {
    int Nt_fft;
    double dt;
    double t_start;
    int Nr;
    /* Planes relative to z_src:
     *   e_r, e_phi at z_src (0) and z_src - dz (-dz) for 4th-order H update
     *   h_r, h_phi at z_src - dz/2 and z_src - 3dz/2 for 4th-order E update
     *   Wait: for clean TFSF (total field j >= j_src, scattered j < j_src):
     *   - H(j_src - 1) sits at z_src - dz/2 (scattered zone): sees E(j_src) (TF),
     *     so subtract E_inc(z_src) [and for 4th order: E_inc(z_src+dz) too!]
     *   - H(j_src - 2) sits at z_src - 3dz/2: 4th-order stencil touches E(j_src) -> subtract E_inc(z_src)
     *   - E(j_src) sits at z_src (TF zone): sees H(j_src - 1) (SF) [and H(j_src-2) for 4th order],
     *     so add H_inc(z_src - dz/2) [and H_inc(z_src - 3dz/2)]
     *   - E(j_src + 1) sits at z_src + dz (TF zone): 4th-order stencil touches H(j_src - 1) -> add H_inc(z_src - dz/2)
     */
    double *er_z0, *er_z1;      /* [it * Nr + i] at z_src, z_src + dz */
    double *ep_z0, *ep_z1;      /* [it * (Nr+1) + i] at z_src, z_src + dz */
    double *hr_zm1, *hr_zm2;    /* [it * (Nr+1) + i] at z_src - dz/2, z_src - 3dz/2 */
    double *hp_zm1, *hp_zm2;    /* [it * Nr + i] at z_src - dz/2, z_src - 3dz/2 */
} IncBeam;

static void build_inc_beam(IncBeam *ib, const Config *cfg, int Nr, double dr, double dz, double dt) {
    /* Choose power-of-2 Nt covering pulse duration + propagation to z_src + margin */
    double span = (cfg->t0_fs + 10.0 * cfg->fwhm_fs) * 1e-15;
    int nt = 1024;
    while (nt * dt < span) nt <<= 1;
    if (nt < 2048) nt = 2048;
    ib->Nt_fft = nt;
    ib->dt = dt;
    ib->t_start = 0.0;
    ib->Nr = Nr;

    size_t sz_r = (size_t)nt * Nr;
    size_t sz_p = (size_t)nt * (Nr + 1);
    ib->er_z0  = (double*)calloc(sz_r, sizeof(double));
    ib->er_z1  = (double*)calloc(sz_r, sizeof(double));
    ib->ep_z0  = (double*)calloc(sz_p, sizeof(double));
    ib->ep_z1  = (double*)calloc(sz_p, sizeof(double));
    ib->hr_zm1 = (double*)calloc(sz_p, sizeof(double));
    ib->hr_zm2 = (double*)calloc(sz_p, sizeof(double));
    ib->hp_zm1 = (double*)calloc(sz_r, sizeof(double));
    ib->hp_zm2 = (double*)calloc(sz_r, sizeof(double));

    double w0 = cfg->w0_um * 1e-6;
    double lam0 = cfg->lam0_um * 1e-6;
    double omega0 = 2.0 * M_PI * C0 / lam0;
    double sigma_t = (cfg->fwhm_fs * 1e-15) / (2.0 * sqrt(log(2.0)));
    double t0 = cfg->t0_fs * 1e-15;
    double z_src = cfg->z_src_um * 1e-6;
    double zf = cfg->zf_um * 1e-6;

    /* Compute temporal spectrum of E(t) at z = zf */
    double *tre = (double*)calloc(nt, sizeof(double));
    double *tim = (double*)calloc(nt, sizeof(double));
    for (int it = 0; it < nt; it++) {
        double t = it * dt - t0;
        tre[it] = cfg->E0_Vm * exp(-0.5 * (t / sigma_t) * (t / sigma_t)) * cos(omega0 * t);
    }
    fft_c(tre, tim, nt, 0);

    /* Gauss-Legendre k_perp grid covering Gaussian spectrum up to k_max = 6 / w0 */
    int Nk_p = 48;
    double kp_max = 6.0 / w0;
    double *kp = (double*)malloc(Nk_p * sizeof(double));
    double *kw = (double*)malloc(Nk_p * sizeof(double));
    gauss_legendre(Nk_p, 0.0, kp_max, kp, kw);

    /* Precompute J0, J2 at r_{i+1/2} and r_i */
    double *J0_h = (double*)malloc((size_t)Nk_p * Nr * sizeof(double));
    double *J2_h = (double*)malloc((size_t)Nk_p * Nr * sizeof(double));
    double *J0_n = (double*)malloc((size_t)Nk_p * (Nr + 1) * sizeof(double));
    double *J2_n = (double*)malloc((size_t)Nk_p * (Nr + 1) * sizeof(double));
    double *wt_g = (double*)malloc(Nk_p * sizeof(double));

    for (int q = 0; q < Nk_p; q++) {
        double kq = kp[q];
        /* Hankel factor: (w0^2 / 2) * exp(-kq^2 * w0^2 / 4) * kq * dk */
        wt_g[q] = 0.5 * w0 * w0 * exp(-0.25 * kq * kq * w0 * w0) * kq * kw[q];
        for (int i = 0; i < Nr; i++) {
            double r = (i + 0.5) * dr;
            J0_h[q * Nr + i] = j0(kq * r);
            J2_h[q * Nr + i] = jn(2, kq * r);
        }
        for (int i = 0; i <= Nr; i++) {
            double r = i * dr;
            J0_n[q * (Nr + 1) + i] = j0(kq * r);
            J2_n[q * (Nr + 1) + i] = jn(2, kq * r);
        }
    }

    /* Check maximum active frequency index */
    double dw = 2.0 * M_PI / (nt * dt);
    double amp_max = 0.0;
    for (int iw = 1; iw < nt / 2; iw++) {
        double a = hypot(tre[iw], tim[iw]);
        if (a > amp_max) amp_max = a;
    }

    double dz_rel_e[2] = { z_src - zf, z_src + dz - zf };
    double dz_rel_h[2] = { z_src - 0.5 * dz - zf, z_src - 1.5 * dz - zf };
    /* Half-step time offset for H: H is evaluated at t = (it + 0.5)*dt */
    double *buf_re = (double*)calloc((size_t)nt, sizeof(double));
    double *buf_im = (double*)calloc((size_t)nt, sizeof(double));

    /* Find active frequency range once */
    int iw_lo = nt / 2, iw_hi = 0;
    for (int iw = 1; iw < nt / 2; iw++) {
        if (hypot(tre[iw], tim[iw]) > 1e-10 * amp_max) {
            if (iw < iw_lo) iw_lo = iw;
            if (iw > iw_hi) iw_hi = iw;
        }
    }
    int n_act_w = (iw_hi >= iw_lo) ? (iw_hi - iw_lo + 1) : 0;
    /* Precompute mode amplitudes F_E(iw, q) and F_H0(iw, q), F_H2(iw, q) */
    /* Actually evaluate radial mode directly in frequency domain: 6 small arrays [n_act_w * Nr] */
    size_t sw_r = (size_t)n_act_w * Nr;
    size_t sw_p = (size_t)n_act_w * (Nr + 1);
    double *Er0_re = (double*)calloc(sw_r, sizeof(double)), *Er0_im = (double*)calloc(sw_r, sizeof(double));
    double *Er1_re = (double*)calloc(sw_r, sizeof(double)), *Er1_im = (double*)calloc(sw_r, sizeof(double));
    double *Ep0_re = (double*)calloc(sw_p, sizeof(double)), *Ep0_im = (double*)calloc(sw_p, sizeof(double));
    double *Ep1_re = (double*)calloc(sw_p, sizeof(double)), *Ep1_im = (double*)calloc(sw_p, sizeof(double));
    double *Hr1_re = (double*)calloc(sw_p, sizeof(double)), *Hr1_im = (double*)calloc(sw_p, sizeof(double));
    double *Hr2_re = (double*)calloc(sw_p, sizeof(double)), *Hr2_im = (double*)calloc(sw_p, sizeof(double));
    double *Hp1_re = (double*)calloc(sw_r, sizeof(double)), *Hp1_im = (double*)calloc(sw_r, sizeof(double));
    double *Hp2_re = (double*)calloc(sw_r, sizeof(double)), *Hp2_im = (double*)calloc(sw_r, sizeof(double));

    for (int iw = iw_lo; iw <= iw_hi; iw++) {
        int kw_i = iw - iw_lo;
        double om = iw * dw;
        double k0 = om / C0;
        double Sr = tre[iw], Si = tim[iw];
        /* Note: FFT uses exp(-i*om*t), so IFFT uses exp(+i*om*t)!
         * Forward wave exp(i*kz*z - i*om*t) => frequency-domain phase exp(+i*kz*z)
         * Wait: in numpy/standard FFT X[k] = sum x[n] e^{-i 2pi kn/N}; then x[n] = (1/N) sum X[k] e^{+i 2pi kn/N}!
         * So positive frequency iw corresponds to e^{+i om t}!
         * Thus a forward-propagating wave f(t - z/c) has Fourier component X[k] * e^{-i kz z}!
         * Check: e^{+i om t} * e^{-i kz z} = e^{-i(kz z - om t)}. */
        double cth = cos(0.5 * om * dt), sth = sin(0.5 * om * dt); /* e^{+i om dt/2} for H^{n+1/2} */
        double Sr_h = Sr * cth - Si * sth;
        double Si_h = Sr * sth + Si * cth;

        for (int q = 0; q < Nk_p; q++) {
            double kq = kp[q];
            if (kq >= 0.999 * k0) continue;
            double kz = sqrt(k0 * k0 - kq * kq);
            double wg = wt_g[q];
            double c0_h = (kz * kz + 0.5 * kq * kq) / (om * MU0 * kz);
            double c2_h = (0.5 * kq * kq) / (om * MU0 * kz);

            double ph0r = cos(-kz * dz_rel_e[0]), ph0i = sin(-kz * dz_rel_e[0]);
            double ph1r = cos(-kz * dz_rel_e[1]), ph1i = sin(-kz * dz_rel_e[1]);
            double phm1r = cos(-kz * dz_rel_h[0]), phm1i = sin(-kz * dz_rel_h[0]);
            double phm2r = cos(-kz * dz_rel_h[1]), phm2i = sin(-kz * dz_rel_h[1]);

            double e0r = wg * (Sr * ph0r - Si * ph0i), e0i = wg * (Sr * ph0i + Si * ph0r);
            double e1r = wg * (Sr * ph1r - Si * ph1i), e1i = wg * (Sr * ph1i + Si * ph1r);
            double h1r = wg * (Sr_h * phm1r - Si_h * phm1i), h1i = wg * (Sr_h * phm1i + Si_h * phm1r);
            double h2r = wg * (Sr_h * phm2r - Si_h * phm2i), h2i = wg * (Sr_h * phm2i + Si_h * phm2r);

            size_t off_r = (size_t)kw_i * Nr;
            size_t off_p = (size_t)kw_i * (Nr + 1);
            for (int i = 0; i < Nr; i++) {
                double jj0 = J0_h[q * Nr + i];
                double jj2 = J2_h[q * Nr + i];
                double hp_fac = c0_h * jj0 - c2_h * jj2;
                Er0_re[off_r + i] += e0r * jj0; Er0_im[off_r + i] += e0i * jj0;
                Er1_re[off_r + i] += e1r * jj0; Er1_im[off_r + i] += e1i * jj0;
                Hp1_re[off_r + i] += h1r * hp_fac; Hp1_im[off_r + i] += h1i * hp_fac;
                Hp2_re[off_r + i] += h2r * hp_fac; Hp2_im[off_r + i] += h2i * hp_fac;
            }
            for (int i = 0; i <= Nr; i++) {
                double jj0 = J0_n[q * (Nr + 1) + i];
                double jj2 = J2_n[q * (Nr + 1) + i];
                double hr_fac = c0_h * jj0 + c2_h * jj2;
                Ep0_re[off_p + i] -= e0r * jj0; Ep0_im[off_p + i] -= e0i * jj0;
                Ep1_re[off_p + i] -= e1r * jj0; Ep1_im[off_p + i] -= e1i * jj0;
                Hr1_re[off_p + i] += h1r * hr_fac; Hr1_im[off_p + i] += h1i * hr_fac;
                Hr2_re[off_p + i] += h2r * hr_fac; Hr2_im[off_p + i] += h2i * hr_fac;
            }
        }
    }

    /* Inverse FFT each radial index into real-valued time traces (factor 2 for pos freq) */
    for (int i = 0; i < Nr; i++) {
        double *src_re[4] = { Er0_re, Er1_re, Hp1_re, Hp2_re };
        double *src_im[4] = { Er0_im, Er1_im, Hp1_im, Hp2_im };
        double *dst[4]    = { ib->er_z0, ib->er_z1, ib->hp_zm1, ib->hp_zm2 };
        for (int s = 0; s < 4; s++) {
            memset(buf_re, 0, nt * sizeof(double));
            memset(buf_im, 0, nt * sizeof(double));
            for (int iw = iw_lo; iw <= iw_hi; iw++) {
                size_t idx = (size_t)(iw - iw_lo) * Nr + i;
                buf_re[iw] = 2.0 * src_re[s][idx];
                buf_im[iw] = 2.0 * src_im[s][idx];
            }
            fft_c(buf_re, buf_im, nt, 1);
            for (int it = 0; it < nt; it++) dst[s][(size_t)it * Nr + i] = buf_re[it];
        }
    }
    for (int i = 0; i <= Nr; i++) {
        double *src_re[4] = { Ep0_re, Ep1_re, Hr1_re, Hr2_re };
        double *src_im[4] = { Ep0_im, Ep1_im, Hr1_im, Hr2_im };
        double *dst[4]    = { ib->ep_z0, ib->ep_z1, ib->hr_zm1, ib->hr_zm2 };
        for (int s = 0; s < 4; s++) {
            memset(buf_re, 0, nt * sizeof(double));
            memset(buf_im, 0, nt * sizeof(double));
            for (int iw = iw_lo; iw <= iw_hi; iw++) {
                size_t idx = (size_t)(iw - iw_lo) * (Nr + 1) + i;
                buf_re[iw] = 2.0 * src_re[s][idx];
                buf_im[iw] = 2.0 * src_im[s][idx];
            }
            fft_c(buf_re, buf_im, nt, 1);
            for (int it = 0; it < nt; it++) dst[s][(size_t)it * (Nr + 1) + i] = buf_re[it];
        }
    }

    free(tre); free(tim); free(kp); free(kw); free(wt_g);
    free(J0_h); free(J2_h); free(J0_n); free(J2_n);
    free(buf_re); free(buf_im);
    free(Er0_re); free(Er0_im); free(Er1_re); free(Er1_im);
    free(Ep0_re); free(Ep0_im); free(Ep1_re); free(Ep1_im);
    free(Hr1_re); free(Hr1_im); free(Hr2_re); free(Hr2_im);
    free(Hp1_re); free(Hp1_im); free(Hp2_re); free(Hp2_im);
}

static void free_inc_beam(IncBeam *ib) {
    free(ib->er_z0); free(ib->er_z1); free(ib->ep_z0); free(ib->ep_z1);
    free(ib->hr_zm1); free(ib->hr_zm2); free(ib->hp_zm1); free(ib->hp_zm2);
}

/* Precomputed cosine/sine tables for Houston-frame SBE (Nk points on [-pi, pi)) */
typedef struct {
    int Nk;
    int M_lin;
    double kfac;         /* 2*pi / L_BZ in a.u. */
    double W_au;         /* BZ density weight in a.u. */
    double T2_au;
    double dec_half;     /* exp(-0.5 * dt_au / T2_au) */
    double eg_au[4];
    double d_au[5];
    double *cnu;         /* [4 * Nk] cos(n*u0) for n=1..4 */
    double *snu;         /* [4 * Nk] sin(n*u0) for n=1..4 */
    double *cos_um, *sin_um;
    PoleCoeff *lin_p;    /* [M_lin] midpoint u-quadrature linear poles */
} SBETables;

static void init_sbe_tables(SBETables *st, const Config *cfg, double dt) {
    st->Nk = cfg->Nk;
    st->M_lin = cfg->M_lin;
    double a0_bohr = (SI_A0_ANG * 1e-10) / AU_A0;
    double L_BZ = 4.0 * M_PI / a0_bohr;
    st->kfac = 2.0 * M_PI / L_BZ;
    st->W_au = cfg->W_fac / (a0_bohr * a0_bohr * a0_bohr);
    st->T2_au = (cfg->T2_fs * 1e-15) / AU_T;
    double dt_au = dt / AU_T;
    st->dec_half = exp(-0.5 * dt_au / st->T2_au);

    for (int n = 0; n < 4; n++) st->eg_au[n] = (AC_EV[n] - AV_EV[n]) / AU_EV;
    for (int n = 0; n < 5; n++) st->d_au[n] = AT_AU[n];

    st->cnu = (double*)malloc((size_t)4 * st->Nk * sizeof(double));
    st->snu = (double*)malloc((size_t)4 * st->Nk * sizeof(double));
    for (int ik = 0; ik < st->Nk; ik++) {
        double u0 = -M_PI + (2.0 * M_PI * ik) / st->Nk;
        for (int n = 1; n <= 4; n++) {
            st->cnu[(n - 1) * st->Nk + ik] = cos(n * u0);
            st->snu[(n - 1) * st->Nk + ik] = sin(n * u0);
        }
    }

    st->lin_p = (PoleCoeff*)malloc((size_t)(st->M_lin > 0 ? st->M_lin : 1) * sizeof(PoleCoeff));
    if (st->M_lin > 0) {
        double gam_eV = 2.0 * AU_EV / st->T2_au;
        for (int m = 0; m < st->M_lin; m++) {
            double um = (m + 0.5) * M_PI / st->M_lin;
            double eg_eV = 0.0, dm_au = 0.0;
            for (int n = 0; n < 4; n++) eg_eV += (AC_EV[n] - AV_EV[n]) * cos(n * um);
            for (int n = 0; n < 5; n++) dm_au += AT_AU[n] * cos(n * um);
            double eg_a = eg_eV / AU_EV;
            double chi0 = (4.0 * M_PI * st->W_au / st->M_lin) * 2.0 * dm_au * dm_au / eg_a;
            double f_eV2 = chi0 * eg_eV * eg_eV;
            init_pole(&st->lin_p[m], f_eV2, eg_eV, gam_eV, dt);
        }
    }
    st->cos_um = NULL; st->sin_um = NULL;
}

static void free_sbe_tables(SBETables *st) {
    free(st->cnu); free(st->snu); free(st->lin_p);
}

/* Dynamic SBE Pool: contiguous arrays indexed by slot s in [0, max_slots) */
typedef struct {
    int max_slots;
    int Nk;
    int M_lin;
    int used;
    int peak_used;
    int free_top;
    int *free_stack;
    /* State per slot: u[Nk], v[Nk], w[Nk], A, Pl[M_lin], Jl[M_lin] */
    double *u, *v, *w;
    double *A;
    double *Pl, *Jl;     /* Reference linear ADE driven by e_x for J_NL = J_SBE - J_lin */
    double *p_max;       /* Cached max |u,v| for retirement check */
    double *jnl_val;     /* Latest J_NL^{n+1/2} [A/m^2] */
} SBEPool;

static void init_sbe_pool(SBEPool *pool, int max_slots, int Nk, int M_lin) {
    pool->max_slots = max_slots;
    pool->Nk = Nk;
    pool->M_lin = M_lin;
    pool->used = 0;
    pool->peak_used = 0;
    pool->free_top = max_slots;
    pool->free_stack = (int*)malloc((size_t)max_slots * sizeof(int));
    for (int s = 0; s < max_slots; s++) pool->free_stack[s] = max_slots - 1 - s;
    size_t sk = (size_t)max_slots * Nk;
    size_t sm = (size_t)max_slots * (M_lin > 0 ? M_lin : 1);
    pool->u = (double*)calloc(sk, sizeof(double));
    pool->v = (double*)calloc(sk, sizeof(double));
    pool->w = (double*)malloc(sk * sizeof(double));
    for (size_t i = 0; i < sk; i++) pool->w[i] = 1.0;
    pool->A = (double*)calloc((size_t)max_slots, sizeof(double));
    pool->Pl = (double*)calloc(sm, sizeof(double));
    pool->Jl = (double*)calloc(sm, sizeof(double));
    pool->p_max = (double*)calloc((size_t)max_slots, sizeof(double));
    pool->jnl_val = (double*)calloc((size_t)max_slots, sizeof(double));
}

static inline int pool_alloc(SBEPool *pool) {
    if (pool->free_top <= 0) {
        fprintf(stderr, "ERROR: SBE pool exhausted (max_slots=%d)\n", pool->max_slots);
        exit(2);
    }
    int s = pool->free_stack[--pool->free_top];
    pool->used++;
    if (pool->used > pool->peak_used) pool->peak_used = pool->used;
    double *u = pool->u + (size_t)s * pool->Nk;
    double *v = pool->v + (size_t)s * pool->Nk;
    double *w = pool->w + (size_t)s * pool->Nk;
    for (int ik = 0; ik < pool->Nk; ik++) { u[ik] = 0.0; v[ik] = 0.0; w[ik] = 1.0; }
    pool->A[s] = 0.0;
    double *Pl = pool->Pl + (size_t)s * pool->M_lin;
    double *Jl = pool->Jl + (size_t)s * pool->M_lin;
    for (int m = 0; m < pool->M_lin; m++) { Pl[m] = 0.0; Jl[m] = 0.0; }
    pool->p_max[s] = 0.0;
    pool->jnl_val[s] = 0.0;
    return s;
}

static inline void pool_free(SBEPool *pool, int s) {
    pool->free_stack[pool->free_top++] = s;
    pool->used--;
}

static void free_sbe_pool(SBEPool *pool) {
    free(pool->free_stack);
    free(pool->u); free(pool->v); free(pool->w);
    free(pool->A); free(pool->Pl); free(pool->Jl);
    free(pool->p_max); free(pool->jnl_val);
}

/* Advance one Houston-SU(2) SBE cell from t^{n-1/2} to t^{n+1/2} using E^n,
 * returning J_NL^{n+1/2} = J_SBE^{n+1/2} - J_lin_x^{n+1/2} [A/m^2]. */
static inline double sbe_step_slot(SBEPool *pool, const SBETables *st, int s, double ex_Vm, double dt, double damp_fac) {
    const int Nk = st->Nk;
    const int M = st->M_lin;
    const double dt_au = dt / AU_T;
    const double Et = ex_Vm / AU_E;
    const double kfac = st->kfac;
    const double dec = st->dec_half;
    const double invT2 = 1.0 / st->T2_au;

    double *u = pool->u + (size_t)s * Nk;
    double *v = pool->v + (size_t)s * Nk;
    double *w = pool->w + (size_t)s * Nk;

    /* Midpoint vector potential A^n = A^{n-1/2} - 0.5*dt*E^n */
    double Am = pool->A[s] - 0.5 * dt_au * Et;
    double tA = kfac * Am;
    double cAm[4], sAm[4];
    for (int n = 1; n <= 4; n++) {
        cAm[n - 1] = cos(n * tA);
        sAm[n - 1] = sin(n * tA);
    }

    const double *eg = st->eg_au;
    const double *da = st->d_au;
    const double *cnu = st->cnu;
    const double *snu = st->snu;

    /* 1. Strang SU(2) rotation step using (Et, Am) */
    double pmax = 0.0;
#ifdef ROW_KERNEL
    #pragma omp simd reduction(max:pmax)
#endif
    for (int ik = 0; ik < Nk; ik++) {
        double c1 = cnu[ik] * cAm[0] - snu[ik] * sAm[0];
        double c2 = cnu[Nk + ik] * cAm[1] - snu[Nk + ik] * sAm[1];
        double c3 = cnu[2 * Nk + ik] * cAm[2] - snu[2 * Nk + ik] * sAm[2];
        double c4 = cnu[3 * Nk + ik] * cAm[3] - snu[3 * Nk + ik] * sAm[3];

        double Egm = eg[0] + eg[1] * c1 + eg[2] * c2 + eg[3] * c3;
        double dm  = da[0] + da[1] * c1 + da[2] * c2 + da[3] * c3 + da[4] * c4;

        double su = u[ik] * dec;
        double sv = v[ik] * dec;
        double sw = w[ik];

        double Ox = -2.0 * dm * Et;
        double Oz = -Egm;
        /* Cayley rotation, approximating tan(x) by x * (1 + x^2/3), x = |Omega|*dt/2.
         * This rotation preserves length in exact arithmetic. */
        double hx = 0.5 * dt_au * Ox;
        double hz = 0.5 * dt_au * Oz;
        double h2 = hx * hx + hz * hz;
        double pade = 1.0 + (1.0 / 3.0) * h2;
        hx *= pade;
        hz *= pade;
        double fac = 2.0 / (1.0 + hx * hx + hz * hz);
        /* t = h x s */
        double tx = -hz * sv;
        double ty = hz * su - hx * sw;
        double tz = hx * sv;
        /* s' = s + fac * (t + h x t) */
        double su_n = (su + fac * (tx - hz * ty)) * dec;
        double sv_n = (sv + fac * (ty + hz * tx - hx * tz)) * dec;
        double sw_n =  sw + fac * (tz + hx * ty);

        if (damp_fac < 1.0) {
            su_n *= damp_fac;
            sv_n *= damp_fac;
            sw_n = 1.0 + (sw_n - 1.0) * damp_fac;
        }
        u[ik] = su_n;
        v[ik] = sv_n;
        w[ik] = sw_n;
        double pm = fabs(su_n) + fabs(sv_n);
        if (pm > pmax) pmax = pm;
    }
    pool->p_max[s] = pmax;

    /* 2. Vector potential A^{n+1/2} = Am - 0.5*dt*E^n (with sponge damping if inside sponge) */
    double An = Am - 0.5 * dt_au * Et;
    if (damp_fac < 1.0) An *= damp_fac;
    pool->A[s] = An;

    /* 3. Compute J_SBE^{n+1/2} at (u,v,w)^{n+1/2} and A^{n+1/2} */
    double tAn = kfac * An;
    double cAn[4], sAn[4];
    for (int n = 1; n <= 4; n++) {
        cAn[n - 1] = cos(n * tAn);
        sAn[n - 1] = sin(n * tAn);
    }
    double sum_j = 0.0;
#ifdef ROW_KERNEL
    double partial[Nk];
    #pragma omp simd
#endif
    for (int ik = 0; ik < Nk; ik++) {
        double c1 = cnu[ik] * cAn[0] - snu[ik] * sAn[0];
        double s1 = snu[ik] * cAn[0] + cnu[ik] * sAn[0];
        double c2 = cnu[Nk + ik] * cAn[1] - snu[Nk + ik] * sAn[1];
        double s2 = snu[Nk + ik] * cAn[1] + cnu[Nk + ik] * sAn[1];
        double c3 = cnu[2 * Nk + ik] * cAn[2] - snu[2 * Nk + ik] * sAn[2];
        double s3 = snu[2 * Nk + ik] * cAn[2] + cnu[2 * Nk + ik] * sAn[2];
        double c4 = cnu[3 * Nk + ik] * cAn[3] - snu[3 * Nk + ik] * sAn[3];
        double s4 = snu[3 * Nk + ik] * cAn[3] + cnu[3 * Nk + ik] * sAn[3];

        double Egn  = eg[0] + eg[1] * c1 + eg[2] * c2 + eg[3] * c3;
        double dn   = da[0] + da[1] * c1 + da[2] * c2 + da[3] * c3 + da[4] * c4;
        double dEgn = -kfac * (eg[1] * s1 + 2.0 * eg[2] * s2 + 3.0 * eg[3] * s3);
        double ddn  = -kfac * (da[1] * s1 + 2.0 * da[2] * s2 + 3.0 * da[3] * s3 + 4.0 * da[4] * s4);

        double su = u[ik], sv = v[ik], sw = w[ik];
        double term = dn * (Egn * sv - su * invT2) - Et * ddn * su - dEgn * 0.5 * (1.0 - sw);
#ifdef ROW_KERNEL
        partial[ik] = term;
#else
        sum_j += term;
#endif
    }
#ifdef ROW_KERNEL
    for (int ik = 0; ik < Nk; ++ik) sum_j += partial[ik];
#endif
    double J_sbe_SI = (st->W_au / Nk) * sum_j * AU_J;

    /* 4. Matched reference linear SBE surrogate current J_lin_x^{n+1/2} driven by ex_Vm.
     * IMPORTANT: use jnew (evaluated at t^{n+1/2}), matching J_sbe_SI(t^{n+1/2})!
     * (Using jmid at t^n introduces a dt/2 phase lead causing spurious negative Im(chi).) */
    double J_lin_SI = 0.0;
    if (M > 0) {
        double *Pl = pool->Pl + (size_t)s * M;
        double *Jl = pool->Jl + (size_t)s * M;
        double Esum = 2.0 * ex_Vm;
        for (int m = 0; m < M; m++) {
            const PoleCoeff *pc = &st->lin_p[m];
            double jold = Jl[m];
            double pold = Pl[m];
            double jnew = pc->a * jold - pc->b * pold + pc->c * Esum;
            double jmid = 0.5 * (jnew + jold);
            double pnew = pold + dt * jmid;
            if (damp_fac < 1.0) { jnew *= damp_fac; pnew *= damp_fac; }
            Jl[m] = jnew;
            Pl[m] = pnew;
            J_lin_SI += jnew;
        }
    }
    double jnl = J_sbe_SI - J_lin_SI;
    pool->jnl_val[s] = jnl;
    return jnl;
}

/* Compute cubic Lagrange interpolation of evenly spaced radial nodes with
 * even symmetry across r = 0 (nodes live at r_{m*sr + 0.5} = (m*sr + 0.5)*dr). */
static inline double interp_even_radial(const double *f_node, int Nnode, int sr, int i) {
    int k0 = i / sr;
    double xi = (double)(i - k0 * sr) / (double)sr; /* in [0, 1) */
    if (xi == 0.0) return (k0 < Nnode) ? f_node[k0] : 0.0;
    /* The first cell uses a reflected node at -0.5 in radial grid units.
     * Its spacing differs from sr, so use the actual node coordinates. */
    int idx[4] = { k0 - 1, k0, k0 + 1, k0 + 2 };
    double xs[4], ys[4];
    double x = i + 0.5;
    for (int t = 0; t < 4; t++) {
        int m = idx[t];
        if (m < 0) {
            int mr = -m - 1;
            xs[t] = -(mr * sr + 0.5);
            ys[t] = (mr < Nnode) ? f_node[mr] : 0.0;
        } else {
            xs[t] = m * sr + 0.5;
            ys[t] = (m < Nnode) ? f_node[m] : 0.0;
        }
    }
    double val = 0.0;
    for (int a = 0; a < 4; a++) {
        double La = 1.0;
        for (int b = 0; b < 4; b++) {
            if (b != a) La *= (x - xs[b]) / (xs[a] - xs[b]);
        }
        val += La * ys[a];
    }
    return val;
}

static inline double get_z_damp(int j, int Nz, int Npml, double sig_max_norm) {
    if (j < Npml) {
        double s = (double)(Npml - j) / (double)Npml;
        return sig_max_norm * s * s * s;
    }
    if (j >= Nz - Npml) {
        double s = (double)(j - (Nz - 1 - Npml)) / (double)Npml;
        return sig_max_norm * s * s * s;
    }
    return 0.0;
}

static inline double get_r_damp(double r_idx, int Nr, int Npml_r, double sig_max_norm) {
    double start = (double)(Nr - Npml_r);
    if (r_idx > start) {
        double s = (r_idx - start) / (double)Npml_r;
        if (s > 1.0) s = 1.0;
        return sig_max_norm * s * s * s;
    }
    return 0.0;
}

#ifdef ROW_KERNEL
#include "row_kernels.h"
#endif

static void default_config(Config *cfg) {
    memset(cfg, 0, sizeof(*cfg));
    cfg->model = 'A';
    cfg->use_sbe = 1;
    cfg->use_mw = 1;
    cfg->fp_echo = 0;
    cfg->order4_z = 1;
    cfg->save_planes = 1;
    cfg->save_energy = 1;
    cfg->save_snap = 0;

    cfg->L_um = 5.0;
    cfg->Rmax_um = 14.0;
    cfg->dr_nm = 100.0;
    cfg->dz_nm = 10.0;
    cfg->dt_as = 0.0;
    cfg->cfl_frac = 0.78;
    cfg->W_mw_um = 14.0;
    cfg->margin_um = 2.2;
    cfg->z_pml_um = 1.8;
    cfg->r_pml_um = 2.0;
    cfg->z_src_um = -0.40;
    cfg->z_obsR_um = -0.80;
    cfg->z_obsT_um = 0.60;
    cfg->z_front_buf = 2.80;
    cfg->z_back_buf = 2.70;

    cfg->lam0_um = 2.0;
    cfg->fwhm_fs = 24.0;
    cfg->w0_um = 5.0;
    cfg->zf_um = 0.0;
    cfg->E0_Vm = 2.74e9;    /* ~1 TW/cm^2 in vacuum (Table 3 of 2608.20306) */
    cfg->t0_fs = 85.0;      /* 5.9 sigma -> exp(-17.4) ~ 2.8e-8 turn-on (<-150 dB noise floor) */
    cfg->T_extra_fs = 85.0;
    cfg->T_max_fs = 0.0;

    cfg->Nk = 32;
    cfg->M_lin = 16;
    cfg->T2_fs = 8.0;
    cfg->W_fac = 1.0;
    cfg->eps_act = 1e-3;
    cfg->eps_ret = 5e-4;
    cfg->eps_ret_p = 5e-4;
    cfg->sr = 1;
    cfg->shift_chunk = 8;
    cfg->max_slots = 0;
    cfg->record_stride = 1;
    cfg->diag_every = 2000;
    cfg->obs_z_mode = 0;
    cfg->z_probe1_um = 0.0;
    cfg->z_probe2_um = 5.0;
    strcpy(cfg->out_prefix, ".tmp/pc1566/run");
}

static void parse_args(Config *cfg, int argc, char **argv) {
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--model") == 0 && i + 1 < argc) cfg->model = argv[++i][0];
        else if (strcmp(argv[i], "--use-sbe") == 0 && i + 1 < argc) cfg->use_sbe = atoi(argv[++i]);
        else if (strcmp(argv[i], "--use-mw") == 0 && i + 1 < argc) cfg->use_mw = atoi(argv[++i]);
        else if (strcmp(argv[i], "--fp-echo") == 0 && i + 1 < argc) cfg->fp_echo = atoi(argv[++i]);
        else if (strcmp(argv[i], "--order4-z") == 0 && i + 1 < argc) cfg->order4_z = atoi(argv[++i]);
        else if (strcmp(argv[i], "--save-planes") == 0 && i + 1 < argc) cfg->save_planes = atoi(argv[++i]);
        else if (strcmp(argv[i], "--save-snap") == 0 && i + 1 < argc) cfg->save_snap = atoi(argv[++i]);
        else if (strcmp(argv[i], "--L") == 0 && i + 1 < argc) cfg->L_um = atof(argv[++i]);
        else if (strcmp(argv[i], "--Rmax") == 0 && i + 1 < argc) cfg->Rmax_um = atof(argv[++i]);
        else if (strcmp(argv[i], "--dr") == 0 && i + 1 < argc) cfg->dr_nm = atof(argv[++i]);
        else if (strcmp(argv[i], "--dz") == 0 && i + 1 < argc) cfg->dz_nm = atof(argv[++i]);
        else if (strcmp(argv[i], "--dt") == 0 && i + 1 < argc) cfg->dt_as = atof(argv[++i]);
        else if (strcmp(argv[i], "--cfl") == 0 && i + 1 < argc) cfg->cfl_frac = atof(argv[++i]);
        else if (strcmp(argv[i], "--W-mw") == 0 && i + 1 < argc) cfg->W_mw_um = atof(argv[++i]);
        else if (strcmp(argv[i], "--margin") == 0 && i + 1 < argc) cfg->margin_um = atof(argv[++i]);
        else if (strcmp(argv[i], "--z-pml") == 0 && i + 1 < argc) cfg->z_pml_um = atof(argv[++i]);
        else if (strcmp(argv[i], "--r-pml") == 0 && i + 1 < argc) cfg->r_pml_um = atof(argv[++i]);
        else if (strcmp(argv[i], "--lam0") == 0 && i + 1 < argc) cfg->lam0_um = atof(argv[++i]);
        else if (strcmp(argv[i], "--fwhm") == 0 && i + 1 < argc) cfg->fwhm_fs = atof(argv[++i]);
        else if (strcmp(argv[i], "--w0") == 0 && i + 1 < argc) cfg->w0_um = atof(argv[++i]);
        else if (strcmp(argv[i], "--zf") == 0 && i + 1 < argc) cfg->zf_um = atof(argv[++i]);
        else if (strcmp(argv[i], "--E0") == 0 && i + 1 < argc) cfg->E0_Vm = atof(argv[++i]);
        else if (strcmp(argv[i], "--t0") == 0 && i + 1 < argc) cfg->t0_fs = atof(argv[++i]);
        else if (strcmp(argv[i], "--T-extra") == 0 && i + 1 < argc) cfg->T_extra_fs = atof(argv[++i]);
        else if (strcmp(argv[i], "--T-max") == 0 && i + 1 < argc) cfg->T_max_fs = atof(argv[++i]);
        else if (strcmp(argv[i], "--Nk") == 0 && i + 1 < argc) cfg->Nk = atoi(argv[++i]);
        else if (strcmp(argv[i], "--M-lin") == 0 && i + 1 < argc) cfg->M_lin = atoi(argv[++i]);
        else if (strcmp(argv[i], "--T2") == 0 && i + 1 < argc) cfg->T2_fs = atof(argv[++i]);
        else if (strcmp(argv[i], "--W-fac") == 0 && i + 1 < argc) cfg->W_fac = atof(argv[++i]);
        else if (strcmp(argv[i], "--eps-act") == 0 && i + 1 < argc) cfg->eps_act = atof(argv[++i]);
        else if (strcmp(argv[i], "--eps-ret") == 0 && i + 1 < argc) cfg->eps_ret = atof(argv[++i]);
        else if (strcmp(argv[i], "--eps-ret-p") == 0 && i + 1 < argc) cfg->eps_ret_p = atof(argv[++i]);
        else if (strcmp(argv[i], "--sr") == 0 && i + 1 < argc) cfg->sr = atoi(argv[++i]);
        else if (strcmp(argv[i], "--shift-chunk") == 0 && i + 1 < argc) cfg->shift_chunk = atoi(argv[++i]);
        else if (strcmp(argv[i], "--max-slots") == 0 && i + 1 < argc) cfg->max_slots = atoi(argv[++i]);
        else if (strcmp(argv[i], "--rec-stride") == 0 && i + 1 < argc) cfg->record_stride = atoi(argv[++i]);
        else if (strcmp(argv[i], "--diag-every") == 0 && i + 1 < argc) cfg->diag_every = atoi(argv[++i]);
        else if (strcmp(argv[i], "--obs-z-mode") == 0 && i + 1 < argc) cfg->obs_z_mode = atoi(argv[++i]);
        else if (strcmp(argv[i], "--z-probe1") == 0 && i + 1 < argc) cfg->z_probe1_um = atof(argv[++i]);
        else if (strcmp(argv[i], "--z-probe2") == 0 && i + 1 < argc) cfg->z_probe2_um = atof(argv[++i]);
        else if (strcmp(argv[i], "--out") == 0 && i + 1 < argc) strncpy(cfg->out_prefix, argv[++i], 255);
        else { fprintf(stderr, "Unknown arg: %s\n", argv[i]); exit(1); }
    }
}

/* Measure peak RSS in KB from /proc/self/status */
static long get_peak_rss_kb(void) {
    FILE *fp = fopen("/proc/self/status", "r");
    if (!fp) return -1;
    char line[256];
    long vmhwm = -1;
    while (fgets(line, sizeof(line), fp)) {
        if (strncmp(line, "VmHWM:", 6) == 0) {
            sscanf(line + 6, "%ld", &vmhwm);
            break;
        }
    }
    fclose(fp);
    return vmhwm;
}

static double wall_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

int main(int argc, char **argv) {
    Config cfg;
    default_config(&cfg);
    parse_args(&cfg, argc, argv);

    double t_wall0 = wall_sec();
    double dr = cfg.dr_nm * 1e-9;
    double dz = cfg.dz_nm * 1e-9;

    /* CFL time step */
    double cdt_lim = cfg.order4_z ? (1.0 / sqrt(1.3611111111 / (dz * dz) + 4.0 / (dr * dr)))
                                  : (1.0 / sqrt(1.0 / (dz * dz) + 4.0 / (dr * dr)));
    double dt_max = cdt_lim / C0;
    double dt = (cfg.dt_as > 0.0) ? (cfg.dt_as * 1e-18) : (cfg.cfl_frac * dt_max);
    if (dt > 0.96 * dt_max) {
        fprintf(stderr, "WARNING: dt=%.3f as exceeds safe CFL (max=%.3f as); clamping to 0.90*max\n",
                dt * 1e18, dt_max * 1e18);
        dt = 0.90 * dt_max;
    }

    int Nr = (int)llround((cfg.Rmax_um * 1e-6) / dr);
    int Np = Nr + 1;
    int Npml_z = (int)llround((cfg.z_pml_um * 1e-6) / dz);
    int Npml_r = (int)llround((cfg.r_pml_um * 1e-6) / dr);
    int Nslab = (int)llround((cfg.L_um * 1e-6) / dz);
    int j_front_glob = (int)llround((cfg.z_front_buf * 1e-6) / dz);
    int j_back_glob = j_front_glob + Nslab;
    int Nz_glob = j_back_glob + (int)llround((cfg.z_back_buf * 1e-6) / dz);

    int j_src_glob  = j_front_glob + (int)llround((cfg.z_src_um * 1e-6) / dz);
    int j_obsR_glob = j_front_glob + (int)llround((cfg.z_obsR_um * 1e-6) / dz);
    int j_obsT_glob = j_back_glob  + (int)llround((cfg.z_obsT_um * 1e-6) / dz);
    if (cfg.obs_z_mode == 1) {
        j_obsR_glob = j_front_glob + (int)llround((cfg.z_probe1_um * 1e-6) / dz);
        j_obsT_glob = j_front_glob + (int)llround((cfg.z_probe2_um * 1e-6) / dz);
    }

    int Nz_mw_req = (int)llround((cfg.W_mw_um * 1e-6) / dz);
    int mw_active = (cfg.use_mw && Nz_mw_req < Nz_glob);
    int Nz = mw_active ? Nz_mw_req : Nz_glob;
    int margin_cells = (int)llround((cfg.margin_um * 1e-6) / dz);
    if (margin_cells < Npml_z + 10) margin_cells = Npml_z + 10;

    /* Global index of window j=0 */
    int j0 = 0;

    /* Estimate simulation time */
    double n_g = (cfg.model == 'V') ? 1.0 : 3.60;
    double n_eff_mat = (cfg.model == 'V') ? 1.0 : 3.453;
    double T_transit = (cfg.L_um * 1e-6) * n_g / C0;
    double T_front = (cfg.t0_fs + 2.5 * cfg.fwhm_fs) * 1e-15;
    double T_est = T_front + T_transit + cfg.T_extra_fs * 1e-15;
    if (cfg.fp_echo) T_est += T_transit + 80e-15;
    if (cfg.T_max_fs > 0.0) T_est = cfg.T_max_fs * 1e-15;
    int Nt = (int)ceil(T_est / dt);

    /* Material poles */
    double eps_inf = 1.0;
    int N_bg = 0;
    PoleCoeff bg_p[2];
    int use_lin_sbe = 0;
    if (cfg.model == 'V') {
        eps_inf = 1.0; N_bg = 0; use_lin_sbe = 0;
    } else if (cfg.model == 'L') {
        eps_inf = 3.453 * 3.453; N_bg = 0; use_lin_sbe = 0;
    } else if (cfg.model == 'A') {
        eps_inf = 1.0; N_bg = 1;
        /* f_uv matches eps_Si(0.62 eV) = 11.921 with W_fac=1.0; adjust linearly if W_fac != 1.0 */
        double chi_sbe_062 = 4.7373 * cfg.W_fac;
        double w_uv = 10.0;
        double f_uv = (11.921 - 1.0 - chi_sbe_062) * (w_uv * w_uv - 0.62 * 0.62);
        init_pole(&bg_p[0], f_uv, w_uv, 0.0, dt);
        use_lin_sbe = 1;
    } else if (cfg.model == 'B') {
        eps_inf = 2.290; N_bg = 1;
        init_pole(&bg_p[0], 92.055, 4.364, 0.588, dt);
        use_lin_sbe = 1;
    } else {
        fprintf(stderr, "Unknown model '%c'\n", cfg.model);
        return 1;
    }

    SBETables st;
    int M_lin_eff = use_lin_sbe ? cfg.M_lin : 0;
    Config cfg_st = cfg;
    cfg_st.M_lin = M_lin_eff;
    init_sbe_tables(&st, &cfg_st, dt);

    int N_tot_poles = N_bg + M_lin_eff;
    PoleCoeff *all_p = (PoleCoeff*)malloc((size_t)(N_tot_poles > 0 ? N_tot_poles : 1) * sizeof(PoleCoeff));
    for (int m = 0; m < N_bg; m++) all_p[m] = bg_p[m];
    for (int m = 0; m < M_lin_eff; m++) all_p[N_bg + m] = st.lin_p[m];
    double sum_c_mid = 0.0;
    for (int m = 0; m < N_tot_poles; m++) sum_c_mid += all_p[m].c_mid;

    /* Allocate electromagnetic fields on window [Nz, Nr/Np] */
    size_t sz_r = (size_t)Nz * Nr;
    size_t sz_p = (size_t)Nz * Np;
    double *er = (double*)calloc(sz_r, sizeof(double));
    double *ep = (double*)calloc(sz_p, sizeof(double));
    double *ez = (double*)calloc(sz_p, sizeof(double));
    double *hr = (double*)calloc(sz_p, sizeof(double));
    double *hp = (double*)calloc(sz_r, sizeof(double));
    double *hz = (double*)calloc(sz_r, sizeof(double));

    /* ADE polarization/current arrays: [pole * sz + idx] */
    double *Pr = NULL, *Jr = NULL, *Pp = NULL, *Jp = NULL, *Pz = NULL, *Jz = NULL;
    if (N_tot_poles > 0) {
        Pr = (double*)calloc((size_t)N_tot_poles * sz_r, sizeof(double));
        Jr = (double*)calloc((size_t)N_tot_poles * sz_r, sizeof(double));
        Pp = (double*)calloc((size_t)N_tot_poles * sz_p, sizeof(double));
        Jp = (double*)calloc((size_t)N_tot_poles * sz_p, sizeof(double));
        Pz = (double*)calloc((size_t)N_tot_poles * sz_p, sizeof(double));
        Jz = (double*)calloc((size_t)N_tot_poles * sz_p, sizeof(double));
    }

    /* Per-cell SBE state index (only on er grid [Nz, Nr]) */
    int *sbe_slot = (int*)malloc(sz_r * sizeof(int));
    for (size_t idx = 0; idx < sz_r; idx++) sbe_slot[idx] = -1;
    double *jnl_er = (double*)calloc(sz_r, sizeof(double));
    double *jnl_ep = (double*)calloc(sz_p, sizeof(double));

    /* Sparse-in-r SBE node buffer */
    int sr = (cfg.sr >= 1) ? cfg.sr : 1;
    int Nnode = (Nr + sr - 1) / sr;
    double *jnl_node = (double*)calloc((size_t)Nnode, sizeof(double));

    /* SBE pool sizing */
    int max_slots = cfg.max_slots;
    if (cfg.use_sbe && max_slots <= 0) {
        if (cfg.eps_act <= 0.0) {
            max_slots = (int)(((size_t)Nz * Nnode) + 16);
        } else {
            /* Conservative pool sized to pulse active region inside window */
            long est = (long)(Nz * Nnode / 2) + 4096;
            if (est > (long)Nz * Nnode + 16) est = (long)Nz * Nnode + 16;
            if (est > 120000) est = 120000;
            max_slots = (int)est;
        }
    }
    SBEPool pool;
    memset(&pool, 0, sizeof(pool));
    int pool_init = 0;
    if (cfg.use_sbe && (cfg.model == 'A' || cfg.model == 'B')) {
        init_sbe_pool(&pool, max_slots, cfg.Nk, M_lin_eff);
        pool_init = 1;
    }

    /* Reference field inside Si for activation threshold */
    double E_ref_Si = (cfg.model == 'V') ? cfg.E0_Vm : (cfg.E0_Vm * 2.0 / (1.0 + n_eff_mat));
    double E_act = cfg.eps_act * E_ref_Si;
    double E_ret = cfg.eps_ret * E_ref_Si;

    /* Precompute incident Gaussian beam TFSF arrays */
    IncBeam ib;
    build_inc_beam(&ib, &cfg, Nr, dr, dz, dt);

    /* Recording buffers at obsR, obsT (and optional left-window loss flux) */
    int Nrec = (Nt + cfg.record_stride - 1) / cfg.record_stride;
    int Nr_rec = Nr; /* Save all radii. Apply the aperture during analysis. */
    double *recR_er = NULL, *recR_ep = NULL, *recT_er = NULL, *recT_ep = NULL;
    double *recR_hr = NULL, *recR_hp = NULL, *recT_hr = NULL, *recT_hp = NULL;
    double *rec_loss_er = NULL, *rec_loss_ep = NULL;
    int max_loss_rec = mw_active ? Nrec : 1;
    if (cfg.save_planes) {
        recR_er = (double*)calloc((size_t)Nrec * Nr_rec, sizeof(double));
        recR_ep = (double*)calloc((size_t)Nrec * Np, sizeof(double));
        recR_hr = (double*)calloc((size_t)Nrec * Np, sizeof(double));
        recR_hp = (double*)calloc((size_t)Nrec * Nr_rec, sizeof(double));
        recT_er = (double*)calloc((size_t)Nrec * Nr_rec, sizeof(double));
        recT_ep = (double*)calloc((size_t)Nrec * Np, sizeof(double));
        recT_hr = (double*)calloc((size_t)Nrec * Np, sizeof(double));
        recT_hp = (double*)calloc((size_t)Nrec * Nr_rec, sizeof(double));
        if (mw_active) {
            rec_loss_er = (double*)calloc((size_t)max_loss_rec * Nr_rec, sizeof(double));
            rec_loss_ep = (double*)calloc((size_t)max_loss_rec * Np, sizeof(double));
        }
    }

    /* Optional Poynting energy diagnostics */
    double E_in_tot = 0.0, E_R_tot = 0.0, E_T_tot = 0.0, E_rad_tot = 0.0, E_mw_left_loss = 0.0;
    double E_R_fp_echo = 0.0;
    double max_obsR_at_exit = 0.0;
    double obsR_exit_fs = -1.0;
    double max_back_mw_E = 0.0;
    int n_shifts_fwd = 0, n_shifts_bwd = 0;
    int phase = 0; /* 0 = forward/initial, 1 = docked at back facet, 2 = reverse FP echo, 3 = docked front for echo */

    /* Sponge strength: integral of sig*s^3 over [0, L_pml] = sig*L_pml/4.
     * Setting sig = 18 * C0 / L_pml gives round-trip attenuation exp(-9) = 1.2e-4 (-78 dB). */
    double sig_z_max = 18.0 * C0 / (cfg.z_pml_um * 1e-6);
    double sig_r_max = 14.0 * C0 / (cfg.r_pml_um * 1e-6);
    double sig_z_vac_dt = sig_z_max * dt;
    double sig_r_vac_dt = sig_r_max * dt;

    /* Also check if we have a sponge-free interior row (fast path: zero exp() calls!) */
    int ir_no_pml = Nr - Npml_r - 1;
    if (ir_no_pml < 0) ir_no_pml = 0;
    double inv_dr = 1.0 / dr;
    double inv_dz = 1.0 / dz;
    double c1_z = (9.0 / 8.0) * inv_dz;
    double c2_z = -(1.0 / 24.0) * inv_dz;

#ifdef ROW_KERNEL
    Sponge sponge = make_sponge(Nr, Nz, Npml_r, Npml_z, sig_r_vac_dt, sig_z_vac_dt, n_eff_mat);
    double *curl = malloc((size_t)Nr * sizeof(double));
    double *scratch = malloc((size_t)Nr * sizeof(double));
    if (!curl || !scratch) return 1;
    (void)ir_no_pml;
#endif

    /* Precompute radial inverse tables */
    double *inv_rh = (double*)malloc((size_t)Nr * sizeof(double));
    double *inv_ri = (double*)malloc((size_t)Np * sizeof(double));
    double *rh = (double*)malloc((size_t)Nr * sizeof(double));
    double *ri = (double*)malloc((size_t)Np * sizeof(double));
    for (int i = 0; i < Nr; i++) { rh[i] = (i + 0.5) * dr; inv_rh[i] = 1.0 / rh[i]; }
    ri[0] = 0.0; inv_ri[0] = 0.0;
    for (int i = 1; i < Np; i++) { ri[i] = i * dr; inv_ri[i] = 1.0 / ri[i]; }

    /* Track active axial range inside window for exact zero-skipping in ADE */
    int j_ade_hi = 0;
    int j_ade_lo = Nz - 1;
    /* Wait: on initialization all fields are 0 except source at j_src */
    j_ade_lo = j_src_glob - 2;
    j_ade_hi = j_src_glob + 2;
    if (j_ade_lo < 0) j_ade_lo = 0;
    if (j_ade_hi >= Nz) j_ade_hi = Nz - 1;

        /* Check peak er_z0 in ib */
    double *peak_Ex_axis = (double*)calloc((size_t)Nz_glob, sizeof(double));
    double *peak_Ex_r_back = (double*)calloc((size_t)Nr, sizeof(double));
    double *snap_Ex = NULL;
    int snap_saved = 0;
    if (cfg.save_snap) snap_Ex = (double*)calloc((size_t)Nz * Nr, sizeof(double));

    double total_sbe_slot_steps = 0.0;
    double total_cells_steps = 0.0;
    double t_sbe_acc = 0.0;
    int t_obs_mode_active = 0;
    (void)t_obs_mode_active;

    /* Incident plane Poynting energy (integrated across TFSF pulse at z_src) */
    for (int it = 0; it < ib.Nt_fft; it++) {
        double s_sum = 0.0;
        for (int i = 0; i < Nr - Npml_r; i++) {
            double er_v = ib.er_z0[(size_t)it * Nr + i];
            double hp_v = 0.5 * (ib.hp_zm1[(size_t)it * Nr + i] + (it + 1 < ib.Nt_fft ? ib.hp_zm1[(size_t)(it + 1) * Nr + i] : 0.0));
            double ep_v = 0.5 * (ib.ep_z0[(size_t)it * Np + i] + ib.ep_z0[(size_t)it * Np + i + 1]);
            double hr_v = 0.5 * (ib.hr_zm1[(size_t)it * Np + i] + ib.hr_zm1[(size_t)it * Np + i + 1]);
            s_sum += (er_v * hp_v - ep_v * hr_v) * rh[i] * dr;
        }
        E_in_tot += M_PI * s_sum * dt;
    }

    printf("# maxwell_sbe_bor: model=%c use_sbe=%d use_mw=%d fp_echo=%d order4_z=%d\n",
           cfg.model, cfg.use_sbe, mw_active, cfg.fp_echo, cfg.order4_z);
    printf("# L=%.3f um, Rmax=%.2f um, dr=%.1f nm (Nr=%d), dz=%.2f nm (Nz_win=%d, Nz_glob=%d), dt=%.3f as (Nt=%d, T=%.1f fs)\n",
           cfg.L_um, cfg.Rmax_um, cfg.dr_nm, Nr, cfg.dz_nm, Nz, Nz_glob, dt * 1e18, Nt, Nt * dt * 1e15);
    printf("# w0=%.2f um, lam0=%.2f um, fwhm=%.1f fs, E0=%.3e V/m, Nk=%d, M_lin=%d, sr=%d, eps_act=%.2e, eps_ret=%.2e, E_in=%.6e J\n",
           cfg.w0_um, cfg.lam0_um, cfg.fwhm_fs, cfg.E0_Vm, cfg.Nk, M_lin_eff, sr, cfg.eps_act, cfg.eps_ret, E_in_tot);
    fflush(stdout);

    /* Main FDTD + ADE + SBE loop */
    int loss_rec_idx = 0;
    int t_left_obsR = 0;
    int shift_chunk = (cfg.shift_chunk >= 1) ? cfg.shift_chunk : 8;
    int step_check_shift = 0;
    int first_shift_done = 0;
    double front_exit_time_lim = (cfg.t0_fs + 2.5 * cfg.fwhm_fs) * 1e-15; /* 4.2 sigma past peak: <2e-4 at obsR */

    for (int it = 0; it < Nt; it++) {
        double t_now = it * dt;

        /* Precompute local material fraction alpha_e(j) on tangential E planes (z_glob = j0 + j)
         * and alpha_z(j) on e_z planes (z_glob = j0 + j + 0.5).
         * Exact grid-aligned slab: j_glob in (j_front_glob, j_back_glob) => 1.0,
         * at exact boundary j_front_glob or j_back_glob => 0.5, outside => 0.0.
         * e_z at j_glob + 0.5 inside [j_front_glob, j_back_glob - 1] => 1.0, else 0.0. */
        int j_src_loc = j_src_glob - j0;
        int src_active = (j_src_loc >= 2 && j_src_loc < Nz - 2 && it < ib.Nt_fft);

        /* 1. Update H^{n-1/2} -> H^{n+1/2} */
        for (int j = 0; j < Nz - 1; j++) {
            int jg = j0 + j;
            int in_mat_h = (jg >= j_front_glob && jg < j_back_glob);
            double n_loc = (in_mat_h && cfg.model != 'V') ? n_eff_mat : 1.0;
            double sz_d = get_z_damp(j, Nz, Npml_z, sig_z_vac_dt) / n_loc;
            int use4 = cfg.order4_z && (j >= 1 && j < Nz - 2)
                       && (jg != j_front_glob - 1 && jg != j_front_glob && jg != j_back_glob - 1 && jg != j_back_glob)
                       && (jg < j_src_glob - 2 || jg > j_src_glob);

            size_t row_r = (size_t)j * Nr;
            size_t row_p = (size_t)j * Np;
            size_t row_r1 = (size_t)(j + 1) * Nr;
            size_t row_p1 = (size_t)(j + 1) * Np;
            double ch_base = dt / MU0;

#ifdef ROW_KERNEL
            (void)sz_d;
            size_t off = sponge_offset(sponge, j, n_loc != 1.0, 0);
            #pragma omp simd
            for (int i = 1; i < Nr; ++i) {
                double dep_dz = use4
                    ? c1_z * (ep[row_p1+i] - ep[row_p+i]) + c2_z * (ep[row_p1+Np+i] - ep[row_p-Np+i])
                    : (ep[row_p1+i] - ep[row_p+i]) * inv_dz;
                double value = ez[row_p+i] * inv_ri[i] + dep_dz;
                hr[row_p+i] = hr[row_p+i] * sponge.ef[off+i] + ch_base * value * sponge.gain[off+i];
            }
            off = sponge_offset(sponge, j, n_loc != 1.0, 1);
            #pragma omp simd
            for (int i = 0; i < Nr; ++i) {
                double der_dz = use4
                    ? c1_z * (er[row_r1+i] - er[row_r+i]) + c2_z * (er[row_r1+Nr+i] - er[row_r-Nr+i])
                    : (er[row_r1+i] - er[row_r+i]) * inv_dz;
                double value = (ez[row_p+i+1] - ez[row_p+i]) * inv_dr - der_dz;
                hp[row_r+i] = hp[row_r+i] * sponge.ef[off+i] + ch_base * value * sponge.gain[off+i];
            }
#else
            if (sz_d == 0.0) {
                for (int i = 1; i < ir_no_pml; i++) {
                    double dep_dz = use4
                        ? (c1_z * (ep[row_p1 + i] - ep[row_p + i]) + c2_z * (ep[(size_t)(j + 2) * Np + i] - ep[(size_t)(j - 1) * Np + i]))
                        : (ep[row_p1 + i] - ep[row_p + i]) * inv_dz;
                    hr[row_p + i] += ch_base * (ez[row_p + i] * inv_ri[i] + dep_dz);
                }
                for (int i = ir_no_pml; i < Nr; i++) {
                    if (i == 0) continue;
                    double dep_dz = use4
                        ? (c1_z * (ep[row_p1 + i] - ep[row_p + i]) + c2_z * (ep[(size_t)(j + 2) * Np + i] - ep[(size_t)(j - 1) * Np + i]))
                        : (ep[row_p1 + i] - ep[row_p + i]) * inv_dz;
                    double curl_r = ez[row_p + i] * inv_ri[i] + dep_dz;
                    double sd = get_r_damp((double)i, Nr, Npml_r, sig_r_vac_dt) / n_loc;
                    if (sd > 0.0) { double ef = exp(-sd); hr[row_p + i] = hr[row_p + i] * ef + ch_base * curl_r * ((1.0 - ef) / sd); }
                    else hr[row_p + i] += ch_base * curl_r;
                }
                for (int i = 0; i < ir_no_pml; i++) {
                    double der_dz = use4
                        ? (c1_z * (er[row_r1 + i] - er[row_r + i]) + c2_z * (er[(size_t)(j + 2) * Nr + i] - er[(size_t)(j - 1) * Nr + i]))
                        : (er[row_r1 + i] - er[row_r + i]) * inv_dz;
                    hp[row_r + i] += ch_base * ((ez[row_p + i + 1] - ez[row_p + i]) * inv_dr - der_dz);
                }
                for (int i = ir_no_pml; i < Nr; i++) {
                    double der_dz = use4
                        ? (c1_z * (er[row_r1 + i] - er[row_r + i]) + c2_z * (er[(size_t)(j + 2) * Nr + i] - er[(size_t)(j - 1) * Nr + i]))
                        : (er[row_r1 + i] - er[row_r + i]) * inv_dz;
                    double curl_p = (ez[row_p + i + 1] - ez[row_p + i]) * inv_dr - der_dz;
                    double sd = get_r_damp(i + 0.5, Nr, Npml_r, sig_r_vac_dt) / n_loc;
                    if (sd > 0.0) { double ef = exp(-sd); hp[row_r + i] = hp[row_r + i] * ef + ch_base * curl_p * ((1.0 - ef) / sd); }
                    else hp[row_r + i] += ch_base * curl_p;
                }
            } else {
                for (int i = 1; i < Nr; i++) {
                    double dep_dz = use4
                        ? (c1_z * (ep[row_p1 + i] - ep[row_p + i]) + c2_z * (ep[(size_t)(j + 2) * Np + i] - ep[(size_t)(j - 1) * Np + i]))
                        : (ep[row_p1 + i] - ep[row_p + i]) * inv_dz;
                    double curl_r = ez[row_p + i] * inv_ri[i] + dep_dz;
                    double sd = sz_d + get_r_damp((double)i, Nr, Npml_r, sig_r_vac_dt) / n_loc;
                    double ef = exp(-sd);
                    hr[row_p + i] = hr[row_p + i] * ef + ch_base * curl_r * ((1.0 - ef) / sd);
                }
                for (int i = 0; i < Nr; i++) {
                    double der_dz = use4
                        ? (c1_z * (er[row_r1 + i] - er[row_r + i]) + c2_z * (er[(size_t)(j + 2) * Nr + i] - er[(size_t)(j - 1) * Nr + i]))
                        : (er[row_r1 + i] - er[row_r + i]) * inv_dz;
                    double curl_p = (ez[row_p + i + 1] - ez[row_p + i]) * inv_dr - der_dz;
                    double sd = sz_d + get_r_damp(i + 0.5, Nr, Npml_r, sig_r_vac_dt) / n_loc;
                    double ef = exp(-sd);
                    hp[row_r + i] = hp[row_r + i] * ef + ch_base * curl_p * ((1.0 - ef) / sd);
                }
            }
#endif
            /* Discrete m=1 axis constraint: hr[0, j] = hp[0, j] */
            hr[row_p] = hp[row_r];
        }

        /* hz (i = 0..Nr-1, j = 1..Nz-2) */
        for (int j = 1; j < Nz - 1; j++) {
            int jg = j0 + j;
            int in_mat_e = (jg > j_front_glob && jg < j_back_glob);
            double n_loc = (in_mat_e && cfg.model != 'V') ? n_eff_mat : 1.0;
            double sz_d = get_z_damp(j, Nz, Npml_z, sig_z_vac_dt) / n_loc;
            size_t row_r = (size_t)j * Nr;
            size_t row_p = (size_t)j * Np;
            double ch_base = dt / MU0;
#ifdef ROW_KERNEL
            (void)sz_d;
            size_t off = sponge_offset(sponge, j, n_loc != 1.0, 1);
            #pragma omp simd
            for (int i = 0; i < Nr; ++i) {
                double drep = (ri[i+1] * ep[row_p+i+1] - ri[i] * ep[row_p+i]) * inv_rh[i] * inv_dr;
                double value = -(drep + er[row_r+i] * inv_rh[i]);
                hz[row_r+i] = hz[row_r+i] * sponge.ef[off+i] + ch_base * value * sponge.gain[off+i];
            }
#else
            if (sz_d == 0.0) {
                for (int i = 0; i < ir_no_pml; i++) {
                    double drep = (ri[i + 1] * ep[row_p + i + 1] - ri[i] * ep[row_p + i]) * inv_rh[i] * inv_dr;
                    hz[row_r + i] -= ch_base * (drep + er[row_r + i] * inv_rh[i]);
                }
                for (int i = ir_no_pml; i < Nr; i++) {
                    double drep = (ri[i + 1] * ep[row_p + i + 1] - ri[i] * ep[row_p + i]) * inv_rh[i] * inv_dr;
                    double curl_z = -(drep + er[row_r + i] * inv_rh[i]);
                    double sd = get_r_damp(i + 0.5, Nr, Npml_r, sig_r_vac_dt) / n_loc;
                    if (sd > 0.0) { double ef = exp(-sd); hz[row_r + i] = hz[row_r + i] * ef + ch_base * curl_z * ((1.0 - ef) / sd); }
                    else hz[row_r + i] += ch_base * curl_z;
                }
            } else {
                for (int i = 0; i < Nr; i++) {
                    double drep = (ri[i + 1] * ep[row_p + i + 1] - ri[i] * ep[row_p + i]) * inv_rh[i] * inv_dr;
                    double curl_z = -(drep + er[row_r + i] * inv_rh[i]);
                    double sd = sz_d + get_r_damp(i + 0.5, Nr, Npml_r, sig_r_vac_dt) / n_loc;
                    double ef = exp(-sd);
                    hz[row_r + i] = hz[row_r + i] * ef + ch_base * curl_z * ((1.0 - ef) / sd);
                }
            }
#endif
        }

        /* TFSF correction for H at j_src_loc - 1 (uses E_inc at z_src) */
        if (src_active) {
            int jm = j_src_loc - 1;
            double ch_dz = (dt / MU0) * inv_dz;
            const double *er0_t = ib.er_z0 + (size_t)it * Nr;
            const double *ep0_t = ib.ep_z0 + (size_t)it * Np;
            /* At jm = j_src_loc - 1 (SF zone): stencil touched E(j_src_loc) (TF), so subtract E_inc(z_src) */
            for (int i = 1; i < Nr; i++) hr[(size_t)jm * Np + i] -= ch_dz * ep0_t[i];
            for (int i = 0; i < Nr; i++) hp[(size_t)jm * Nr + i] += ch_dz * er0_t[i];
            hr[(size_t)jm * Np] = hp[(size_t)jm * Nr];
        }

        /* 2. Nonlinear SBE step (active cells only, optional sparse-in-r sr) */
        if (pool_init) {
            double t_s0 = wall_sec();
            int j_lo_s = (j_front_glob + 1 > j0 + 1) ? (j_front_glob + 1 - j0) : 1;
            int j_hi_s = (j_back_glob - 1 < j0 + Nz - 2) ? (j_back_glob - 1 - j0) : (Nz - 2);
            /* Give the nonlinear term the same half weight as the linear term on each facet. */
            int j_lo_a = (j_front_glob > j0 + 1) ? (j_front_glob - j0) : 1;
            int j_hi_a = (j_back_glob < j0 + Nz - 2) ? (j_back_glob - j0) : (Nz - 2);
            (void)j_lo_s; (void)j_hi_s;

            int Nr_phys = Nr - Npml_r + 2;
            if (Nr_phys > Nr) Nr_phys = Nr;

            for (int j = j_lo_a; j <= j_hi_a; j++) {
                int jg = j0 + j;
                double mat_w = (jg == j_front_glob || jg == j_back_glob) ? 0.5 : 1.0;
                double sz_d = get_z_damp(j, Nz, Npml_z, sig_z_vac_dt) / n_eff_mat;
                size_t row_r = (size_t)j * Nr;
                size_t row_p = (size_t)j * Np;
                int any_node = 0;

                /* Clear jnl_er on row j when sr > 1 (or overwrite directly) */
                for (int kn = 0; kn < Nnode; kn++) {
                    int i = kn * sr;
                    if (i >= Nr) { jnl_node[kn] = 0.0; continue; }
#ifdef ROW_KERNEL
                    (void)sz_d;
                    double damp_f = sponge.ef[sponge_offset(sponge, j, 1, 1)+i];
#else
                    double sr_d = get_r_damp(i + 0.5, Nr, Npml_r, sig_r_vac_dt) / n_eff_mat;
                    double sd = sz_d + sr_d;
                    double damp_f = (sd > 0.0) ? exp(-sd) : 1.0;
#endif
                    double ex = 0.5 * (er[row_r + i] - 0.5 * (ep[row_p + i] + ep[row_p + i + 1]));
                    int sl = sbe_slot[row_r + i];
                    if (sl < 0) {
                        if (i < Nr_phys && (cfg.eps_act <= 0.0 || fabs(ex) > E_act)) {
                            sl = pool_alloc(&pool);
                            sbe_slot[row_r + i] = sl;
                        } else {
                            jnl_node[kn] = 0.0;
                            continue;
                        }
                    }
                    double jnl = sbe_step_slot(&pool, &st, sl, ex, dt, damp_f) * mat_w;
                    jnl_node[kn] = jnl;
                    any_node = 1;
                    total_sbe_slot_steps += 1.0;

                    if (cfg.eps_ret > 0.0 && fabs(ex) < E_ret && pool.p_max[sl] < cfg.eps_ret_p) {
                        pool_free(&pool, sl);
                        sbe_slot[row_r + i] = -1;
                        jnl_node[kn] = 0.0;
                    }
                }

                if (sr == 1) {
                    memcpy(jnl_er + row_r, jnl_node, (size_t)Nr * sizeof(double));
                } else if (any_node) {
                    for (int i = 0; i < Nr; i++) {
                        jnl_er[row_r + i] = interp_even_radial(jnl_node, Nnode, sr, i);
                    }
                } else {
                    memset(jnl_er + row_r, 0, (size_t)Nr * sizeof(double));
                }
                /* Build jnl_ep at integer r_i = i*dr (averaging adjacent half-integer nodes) */
                jnl_ep[row_p] = -jnl_er[row_r];
                for (int i = 1; i < Nr; i++) {
                    jnl_ep[row_p + i] = -0.5 * (jnl_er[row_r + i - 1] + jnl_er[row_r + i]);
                }
                jnl_ep[row_p + Nr] = 0.0;
            }
            /* Zero jnl outside Si slab */
            for (int j = 0; j < j_lo_a; j++) {
                memset(jnl_er + (size_t)j * Nr, 0, (size_t)Nr * sizeof(double));
                memset(jnl_ep + (size_t)j * Np, 0, (size_t)Np * sizeof(double));
            }
            for (int j = j_hi_a + 1; j < Nz; j++) {
                memset(jnl_er + (size_t)j * Nr, 0, (size_t)Nr * sizeof(double));
                memset(jnl_ep + (size_t)j * Np, 0, (size_t)Np * sizeof(double));
            }
            t_sbe_acc += (wall_sec() - t_s0);
        }

        /* 3. Update E^n -> E^{n+1} with semi-implicit Crank-Nicolson ADE + J_NL */
        int j_new_lo = Nz - 1, j_new_hi = 0;
        for (int j = 1; j < Nz - 1; j++) {
            int jg = j0 + j;
            double alpha = 0.0;
            if (jg > j_front_glob && jg < j_back_glob) alpha = 1.0;
            else if (jg == j_front_glob || jg == j_back_glob) alpha = 0.5;
            double eps_loc = 1.0 + alpha * (eps_inf - 1.0);
            double n_loc = (alpha > 0.0 && cfg.model != 'V') ? n_eff_mat : 1.0;
            double sz_d = get_z_damp(j, Nz, Npml_z, sig_z_vac_dt) / n_loc;
            int use4 = cfg.order4_z && (j >= 2 && j < Nz - 2)
                       && (jg != j_front_glob - 1 && jg != j_front_glob && jg != j_back_glob - 1 && jg != j_back_glob)
                       && (jg < j_src_glob - 1 || jg > j_src_glob + 1);

            int do_ade = (alpha > 0.0 && N_tot_poles > 0 && j >= j_ade_lo - 3 && j <= j_ade_hi + 3);
            double denom_base = EPS0 * eps_loc / dt;
            double coeff_impl = do_ade ? (1.0 / (denom_base + alpha * sum_c_mid)) : (dt / (EPS0 * eps_loc));
            double c_prev = denom_base - alpha * sum_c_mid;

            size_t row_r = (size_t)j * Nr;
            size_t row_p = (size_t)j * Np;
            size_t row_rm1 = (size_t)(j - 1) * Nr;
            size_t row_pm1 = (size_t)(j - 1) * Np;
            double row_max = 0.0;

#ifdef ROW_KERNEL
            (void)sz_d;
            int npoles = do_ade ? N_tot_poles : 0;
            size_t off = sponge_offset(sponge, j, n_loc != 1.0, 1);
            #pragma omp simd
            for (int i = 0; i < Nr; ++i) {
                double dhp_dz = use4
                    ? c1_z * (hp[row_r+i] - hp[row_rm1+i]) + c2_z * (hp[row_r+Nr+i] - hp[row_rm1-Nr+i])
                    : (hp[row_r+i] - hp[row_rm1+i]) * inv_dz;
                curl[i] = hz[row_r+i] * inv_rh[i] - dhp_dz;
            }
            advance_e_row(Nr, 0, sz_r, npoles, all_p, Pr ? Pr+row_r : NULL, Jr ? Jr+row_r : NULL,
                          er+row_r, curl, pool_init ? jnl_er+row_r : NULL, sponge.ef+off,
                          sponge.gain+off, alpha, c_prev, coeff_impl, scratch);
            off = sponge_offset(sponge, j, n_loc != 1.0, 0);
            #pragma omp simd
            for (int i = 1; i < Nr; ++i) {
                double dhr_dz = use4
                    ? c1_z * (hr[row_p+i] - hr[row_pm1+i]) + c2_z * (hr[row_p+Np+i] - hr[row_pm1-Np+i])
                    : (hr[row_p+i] - hr[row_pm1+i]) * inv_dz;
                curl[i] = dhr_dz - (hz[row_r+i] - hz[row_r+i-1]) * inv_dr;
            }
            advance_e_row(Nr, 1, sz_p, npoles, all_p, Pp ? Pp+row_p : NULL, Jp ? Jp+row_p : NULL,
                          ep+row_p, curl, pool_init ? jnl_ep+row_p : NULL, sponge.ef+off,
                          sponge.gain+off, alpha, c_prev, coeff_impl, scratch);
            row_max = fabs(er[row_r]);
            #pragma omp simd reduction(max:row_max)
            for (int i = 1; i < Nr; ++i) {
                if (fabs(er[row_r+i]) > row_max) row_max = fabs(er[row_r+i]);
                if (fabs(ep[row_p+i]) > row_max) row_max = fabs(ep[row_p+i]);
            }
#else
            /* er (i = 0..Nr-1) */
            for (int i = 0; i < Nr; i++) {
                size_t idx = row_r + i;
                double dhp_dz = use4
                    ? (c1_z * (hp[idx] - hp[row_rm1 + i]) + c2_z * (hp[(size_t)(j + 1) * Nr + i] - hp[(size_t)(j - 2) * Nr + i]))
                    : (hp[idx] - hp[row_rm1 + i]) * inv_dz;
                double curl_r = hz[idx] * inv_rh[i] - dhp_dz;

                double eold = er[idx];
                double j_exp = pool_init ? jnl_er[idx] : 0.0;
                double enew;
                double sd = sz_d;
                if (i >= ir_no_pml) sd += get_r_damp(i + 0.5, Nr, Npml_r, sig_r_vac_dt) / n_loc;

                if (do_ade) {
                    double j_hist = 0.0;
                    for (int m = 0; m < N_tot_poles; m++) {
                        size_t pidx = (size_t)m * sz_r + idx;
                        j_hist += all_p[m].d_J * Jr[pidx] - all_p[m].d_P * Pr[pidx];
                    }
                    enew = (c_prev * eold + curl_r - alpha * j_hist - j_exp) * coeff_impl;
                    double esum;
                    if (sd > 0.0) {
                        double df = exp(-sd);
                        enew *= df;
                        esum = enew + eold;
                        for (int m = 0; m < N_tot_poles; m++) {
                            size_t pidx = (size_t)m * sz_r + idx;
                            const PoleCoeff *pc = &all_p[m];
                            double jold = Jr[pidx];
                            double jn = pc->a * jold - pc->b * Pr[pidx] + pc->c * esum;
                            double pn = Pr[pidx] + pc->dt_half * (jn + jold);
                            Jr[pidx] = jn * df;
                            Pr[pidx] = pn * df;
                        }
                    } else {
                        esum = enew + eold;
                        for (int m = 0; m < N_tot_poles; m++) {
                            size_t pidx = (size_t)m * sz_r + idx;
                            const PoleCoeff *pc = &all_p[m];
                            double jold = Jr[pidx];
                            double jn = pc->a * jold - pc->b * Pr[pidx] + pc->c * esum;
                            Pr[pidx] += pc->dt_half * (jn + jold);
                            Jr[pidx] = jn;
                        }
                    }
                } else {
                    if (sd > 0.0) {
                        double df = exp(-sd);
                        enew = eold * df + coeff_impl * (curl_r - j_exp) * ((1.0 - df) / sd);
                    } else {
                        enew = eold + coeff_impl * (curl_r - j_exp);
                    }
                }
                er[idx] = enew;
                double ae = fabs(enew);
                if (ae > row_max) row_max = ae;
            }

            /* ep (i = 1..Nr-1); outer wall ep[Nr] = 0 (inside r-PML) */
            for (int i = 1; i < Nr; i++) {
                size_t idx = row_p + i;
                double dhr_dz = use4
                    ? (c1_z * (hr[idx] - hr[row_pm1 + i]) + c2_z * (hr[(size_t)(j + 1) * Np + i] - hr[(size_t)(j - 2) * Np + i]))
                    : (hr[idx] - hr[row_pm1 + i]) * inv_dz;
                double curl_p = dhr_dz - (hz[row_r + i] - hz[row_r + i - 1]) * inv_dr;

                double eold = ep[idx];
                double j_exp = pool_init ? jnl_ep[idx] : 0.0;
                double enew;
                double sd = sz_d;
                if (i >= ir_no_pml) sd += get_r_damp((double)i, Nr, Npml_r, sig_r_vac_dt) / n_loc;

                if (do_ade) {
                    double j_hist = 0.0;
                    for (int m = 0; m < N_tot_poles; m++) {
                        size_t pidx = (size_t)m * sz_p + idx;
                        j_hist += all_p[m].d_J * Jp[pidx] - all_p[m].d_P * Pp[pidx];
                    }
                    enew = (c_prev * eold + curl_p - alpha * j_hist - j_exp) * coeff_impl;
                    double esum;
                    if (sd > 0.0) {
                        double df = exp(-sd);
                        enew *= df;
                        esum = enew + eold;
                        for (int m = 0; m < N_tot_poles; m++) {
                            size_t pidx = (size_t)m * sz_p + idx;
                            const PoleCoeff *pc = &all_p[m];
                            double jold = Jp[pidx];
                            double jn = pc->a * jold - pc->b * Pp[pidx] + pc->c * esum;
                            double pn = Pp[pidx] + pc->dt_half * (jn + jold);
                            Jp[pidx] = jn * df;
                            Pp[pidx] = pn * df;
                        }
                    } else {
                        esum = enew + eold;
                        for (int m = 0; m < N_tot_poles; m++) {
                            size_t pidx = (size_t)m * sz_p + idx;
                            const PoleCoeff *pc = &all_p[m];
                            double jold = Jp[pidx];
                            double jn = pc->a * jold - pc->b * Pp[pidx] + pc->c * esum;
                            Pp[pidx] += pc->dt_half * (jn + jold);
                            Jp[pidx] = jn;
                        }
                    }
                } else {
                    if (sd > 0.0) {
                        double df = exp(-sd);
                        enew = eold * df + coeff_impl * (curl_p - j_exp) * ((1.0 - df) / sd);
                    } else {
                        enew = eold + coeff_impl * (curl_p - j_exp);
                    }
                }
                ep[idx] = enew;
                double ae = fabs(enew);
                if (ae > row_max) row_max = ae;
            }
#endif
            /* Discrete m=1 axis constraint: ep[0, j] = -er[0, j] */
            ep[row_p] = -er[row_r];

            if (row_max > 1e-18) {
                if (j < j_new_lo) j_new_lo = j;
                if (j > j_new_hi) j_new_hi = j;
            }
            total_cells_steps += (double)Nr;
        }

        /* ez (i = 1..Nr-1, j = 0..Nz-2), ez[0, j] = 0 */
        for (int j = 0; j < Nz - 1; j++) {
            int jg = j0 + j;
            double alpha = (jg >= j_front_glob && jg < j_back_glob) ? 1.0 : 0.0;
            double eps_loc = 1.0 + alpha * (eps_inf - 1.0);
            double n_loc = (alpha > 0.0 && cfg.model != 'V') ? n_eff_mat : 1.0;
            double sz_d = get_z_damp(j, Nz, Npml_z, sig_z_vac_dt) / n_loc;
            int do_ade = (alpha > 0.0 && N_tot_poles > 0 && j >= j_ade_lo - 3 && j <= j_ade_hi + 3);
            double denom_base = EPS0 * eps_loc / dt;
            double coeff_impl = do_ade ? (1.0 / (denom_base + alpha * sum_c_mid)) : (dt / (EPS0 * eps_loc));
            double c_prev = denom_base - alpha * sum_c_mid;
            size_t row_r = (size_t)j * Nr;
            size_t row_p = (size_t)j * Np;

#ifdef ROW_KERNEL
            (void)sz_d;
            size_t off = sponge_offset(sponge, j, n_loc != 1.0, 0);
            #pragma omp simd
            for (int i = 1; i < Nr; ++i) {
                double dhp_r = (rh[i] * hp[row_r+i] - rh[i-1] * hp[row_r+i-1]) * inv_ri[i] * inv_dr;
                curl[i] = dhp_r - hr[row_p+i] * inv_ri[i];
            }
            advance_e_row(Nr, 1, sz_p, do_ade ? N_tot_poles : 0, all_p,
                          Pz ? Pz+row_p : NULL, Jz ? Jz+row_p : NULL, ez+row_p, curl, NULL,
                          sponge.ef+off, sponge.gain+off, alpha, c_prev, coeff_impl, scratch);
#else
            for (int i = 1; i < Nr; i++) {
                size_t idx = row_p + i;
                double dhp_r = (rh[i] * hp[row_r + i] - rh[i - 1] * hp[row_r + i - 1]) * inv_ri[i] * inv_dr;
                double curl_z = dhp_r - hr[idx] * inv_ri[i];
                double eold = ez[idx];
                double enew;
                double sd = sz_d;
                if (i >= ir_no_pml) sd += get_r_damp((double)i, Nr, Npml_r, sig_r_vac_dt) / n_loc;

                if (do_ade) {
                    double j_hist = 0.0;
                    for (int m = 0; m < N_tot_poles; m++) {
                        size_t pidx = (size_t)m * sz_p + idx;
                        j_hist += all_p[m].d_J * Jz[pidx] - all_p[m].d_P * Pz[pidx];
                    }
                    enew = (c_prev * eold + curl_z - alpha * j_hist) * coeff_impl;
                    double esum;
                    if (sd > 0.0) {
                        double df = exp(-sd);
                        enew *= df;
                        esum = enew + eold;
                        for (int m = 0; m < N_tot_poles; m++) {
                            size_t pidx = (size_t)m * sz_p + idx;
                            const PoleCoeff *pc = &all_p[m];
                            double jold = Jz[pidx];
                            double jn = pc->a * jold - pc->b * Pz[pidx] + pc->c * esum;
                            double pn = Pz[pidx] + pc->dt_half * (jn + jold);
                            Jz[pidx] = jn * df;
                            Pz[pidx] = pn * df;
                        }
                    } else {
                        esum = enew + eold;
                        for (int m = 0; m < N_tot_poles; m++) {
                            size_t pidx = (size_t)m * sz_p + idx;
                            const PoleCoeff *pc = &all_p[m];
                            double jold = Jz[pidx];
                            double jn = pc->a * jold - pc->b * Pz[pidx] + pc->c * esum;
                            Pz[pidx] += pc->dt_half * (jn + jold);
                            Jz[pidx] = jn;
                        }
                    }
                } else {
                    if (sd > 0.0) {
                        double df = exp(-sd);
                        enew = eold * df + coeff_impl * curl_z * ((1.0 - df) / sd);
                    } else {
                        enew = eold + coeff_impl * curl_z;
                    }
                }
                ez[idx] = enew;
            }
#endif
        }

        /* TFSF correction for E at j_src_loc (uses H_inc at z_src - dz/2) */
        if (src_active) {
            double ce_dz = (dt / EPS0) * inv_dz;
            const double *hr1_t = ib.hr_zm1 + (size_t)it * Np;
            const double *hp1_t = ib.hp_zm1 + (size_t)it * Nr;
            for (int i = 0; i < Nr; i++) er[(size_t)j_src_loc * Nr + i] += ce_dz * hp1_t[i];
            for (int i = 1; i < Nr; i++) ep[(size_t)j_src_loc * Np + i] -= ce_dz * hr1_t[i];
            ep[(size_t)j_src_loc * Np] = -er[(size_t)j_src_loc * Nr];
            if (j_src_loc < j_new_lo) j_new_lo = j_src_loc;
            if (j_src_loc > j_new_hi) j_new_hi = j_src_loc;
        }
        if (j_new_lo <= j_new_hi) {
            j_ade_lo = j_new_lo;
            j_ade_hi = j_new_hi;
        }

        /* 4. Diagnostics: on-axis peak E_x & back-facet radial peak */
        for (int j = 0; j < Nz; j++) {
            int jg = j0 + j;
            if (jg >= j_front_glob && jg <= j_back_glob) {
                double ex0 = 0.5 * (er[(size_t)j * Nr] - 0.5 * (ep[(size_t)j * Np] + ep[(size_t)j * Np + 1]));
                if (fabs(ex0) > peak_Ex_axis[jg]) peak_Ex_axis[jg] = fabs(ex0);
            }
            if (jg == j_back_glob - 1) {
                for (int i = 0; i < Nr; i++) {
                    double exi = 0.5 * (er[(size_t)j * Nr + i] - 0.5 * (ep[(size_t)j * Np + i] + ep[(size_t)j * Np + i + 1]));
                    if (fabs(exi) > peak_Ex_r_back[i]) peak_Ex_r_back[i] = fabs(exi);
                }
            }
        }
        if (cfg.save_snap && !snap_saved && j0 + Nz >= j_back_glob + 1 && it > Nt / 2) {
            for (int j = 0; j < Nz; j++) {
                for (int i = 0; i < Nr; i++) {
                    snap_Ex[(size_t)j * Nr + i] = 0.5 * (er[(size_t)j * Nr + i] - 0.5 * (ep[(size_t)j * Np + i] + ep[(size_t)j * Np + i + 1]));
                }
            }
            snap_saved = 1;
        }

        /* 5. Record reflected & transmitted planes + Poynting flux */
        int jr_loc = j_obsR_glob - j0;
        int jt_loc = j_obsT_glob - j0;
        int r_in_win = (jr_loc >= 1 && jr_loc < Nz - 1);
        int t_in_win = (jt_loc >= 1 && jt_loc < Nz - 1);

        if (r_in_win) {
            double s_sum = 0.0;
            for (int i = 0; i < Nr - Npml_r; i++) {
                double er_v = er[(size_t)jr_loc * Nr + i];
                double hp_v = 0.5 * (hp[(size_t)jr_loc * Nr + i] + hp[(size_t)(jr_loc - 1) * Nr + i]);
                double ep_v = 0.5 * (ep[(size_t)jr_loc * Np + i] + ep[(size_t)jr_loc * Np + i + 1]);
                double hr_v = 0.25 * (hr[(size_t)jr_loc * Np + i] + hr[(size_t)(jr_loc - 1) * Np + i]
                                    + hr[(size_t)jr_loc * Np + i + 1] + hr[(size_t)(jr_loc - 1) * Np + i + 1]);
                s_sum += (er_v * hp_v - ep_v * hr_v) * rh[i] * dr;
            }
            double dE = -M_PI * s_sum * dt; /* -z is reflected direction */
            E_R_tot += dE;
            if (phase == 3) E_R_fp_echo += dE;
        }
        /* Record outgoing energy at back/front */
        if (t_in_win) {
            double s_sum = 0.0;
            for (int i = 0; i < Nr - Npml_r; i++) {
                double er_v = er[(size_t)jt_loc * Nr + i];
                double hp_v = 0.5 * (hp[(size_t)jt_loc * Nr + i] + hp[(size_t)(jt_loc - 1) * Nr + i]);
                double ep_v = 0.5 * (ep[(size_t)jt_loc * Np + i] + ep[(size_t)jt_loc * Np + i + 1]);
                double hr_v = 0.25 * (hr[(size_t)jt_loc * Np + i] + hr[(size_t)(jt_loc - 1) * Np + i]
                                    + hr[(size_t)jt_loc * Np + i + 1] + hr[(size_t)(jt_loc - 1) * Np + i + 1]);
                s_sum += (er_v * hp_v - ep_v * hr_v) * rh[i] * dr;
            }
            E_T_tot += M_PI * s_sum * dt;
        }
        /* Radial Poynting flux just inside r-PML */
        {
            int ir_p = Nr - Npml_r - 2;
            if (ir_p > 1) {
                double sr_sum = 0.0;
                double r_p = ir_p * dr;
                for (int j = Npml_z; j < Nz - Npml_z; j++) {
                    double ep_v = ep[(size_t)j * Np + ir_p];
                    double hz_v = 0.5 * (hz[(size_t)j * Nr + ir_p] + hz[(size_t)j * Nr + ir_p - 1]);
                    double ez_v = 0.5 * (ez[(size_t)j * Np + ir_p] + ez[(size_t)(j - 1) * Np + ir_p]);
                    double hp_v = 0.25 * (hp[(size_t)j * Nr + ir_p] + hp[(size_t)(j - 1) * Nr + ir_p]
                                        + hp[(size_t)j * Nr + ir_p - 1] + hp[(size_t)(j - 1) * Nr + ir_p - 1]);
                    sr_sum += (ep_v * hz_v - ez_v * hp_v) * dz;
                }
                E_rad_tot += M_PI * r_p * sr_sum * dt;
            }
        }

        if (cfg.save_planes && (it % cfg.record_stride == 0)) {
            int ir = it / cfg.record_stride;
            if (ir < Nrec) {
                if (r_in_win) {
                    memcpy(recR_er + (size_t)ir * Nr_rec, er + (size_t)jr_loc * Nr, (size_t)Nr_rec * sizeof(double));
                    memcpy(recR_ep + (size_t)ir * Np, ep + (size_t)jr_loc * Np, (size_t)Np * sizeof(double));
                    memcpy(recR_hr + (size_t)ir * Np, hr + (size_t)jr_loc * Np, (size_t)Np * sizeof(double));
                    memcpy(recR_hp + (size_t)ir * Nr_rec, hp + (size_t)jr_loc * Nr, (size_t)Nr_rec * sizeof(double));
                }
                /* The output arrays were zero-initialized for times outside the window. */
                if (t_in_win) {
                    memcpy(recT_er + (size_t)ir * Nr_rec, er + (size_t)jt_loc * Nr, (size_t)Nr_rec * sizeof(double));
                    memcpy(recT_ep + (size_t)ir * Np, ep + (size_t)jt_loc * Np, (size_t)Np * sizeof(double));
                    memcpy(recT_hr + (size_t)ir * Np, hr + (size_t)jt_loc * Np, (size_t)Np * sizeof(double));
                    memcpy(recT_hp + (size_t)ir * Nr_rec, hp + (size_t)jt_loc * Nr, (size_t)Nr_rec * sizeof(double));
                }
            }
        }

        /* 6. Dynamic moving-window shifting */
        if (mw_active && (++step_check_shift >= 4)) {
            step_check_shift = 0;
            if (phase == 0) {
                /* Forward transit follows a sampled centroid of the radial E field. */
                if (j0 + Nz < Nz_glob) {
                    double num_j = 0.0, den_e = 0.0;
                    for (int j = Npml_z; j < Nz - Npml_z; j += 2) {
                        const double *err = er + (size_t)j * Nr;
                        double row_e = 0.0;
                        for (int i = 0; i < Nr - Npml_r; i += 2) row_e += err[i] * err[i] * rh[i];
                        num_j += (double)j * row_e;
                        den_e += row_e;
                    }
                    double j_cent = (den_e > 1e-30) ? (num_j / den_e) : 0.0;
                    int can_leave_obsR = (t_now > front_exit_time_lim);
                    int target_c = Nz / 2;
                    if (j_cent >= (double)target_c && (j0 > j_obsR_glob - Npml_z || can_leave_obsR)) {
                        int sz = shift_chunk;
                        if (j0 + Nz + sz > Nz_glob) sz = Nz_glob - (j0 + Nz);
                        if (sz > 0) {
                            if (!first_shift_done && r_in_win) {
                                /* Historical obsR_exit_fs is the time of this first shift.
                                 * The monitor itself may still be sampled afterwards. */
                                double mxR = 0.0;
                                for (int i = 0; i < Nr - Npml_r; i++) {
                                    double a = fabs(er[(size_t)jr_loc * Nr + i]);
                                    if (a > mxR) mxR = a;
                                }
                                max_obsR_at_exit = mxR;
                                obsR_exit_fs = t_now * 1e15;
                                first_shift_done = 1;
                                t_left_obsR = 1;
                            }
                            /* Measure backward flux/field exiting left buffer (before discarding [0..sz)) */
                            int jb = Npml_z + 2;
                            if (t_left_obsR) {
                                double mxB = 0.0;
                                double s_b = 0.0;
                                for (int i = 0; i < Nr - Npml_r; i++) {
                                    double ev = er[(size_t)jb * Nr + i];
                                    double hv = hp[(size_t)jb * Nr + i];
                                    if (fabs(ev) > mxB) mxB = fabs(ev);
                                    s_b += (ev * hv) * rh[i] * dr;
                                }
                                if (mxB > max_back_mw_E) max_back_mw_E = mxB;
                                E_mw_left_loss += (-2.0 * M_PI * s_b) * (4.0 * dt);
                                if (cfg.save_planes && loss_rec_idx < max_loss_rec) {
                                    memcpy(rec_loss_er + (size_t)loss_rec_idx * Nr_rec, er + (size_t)jb * Nr, (size_t)Nr_rec * sizeof(double));
                                    memcpy(rec_loss_ep + (size_t)loss_rec_idx * Np, ep + (size_t)jb * Np, (size_t)Np * sizeof(double));
                                    loss_rec_idx++;
                                }
                            }
                            /* Return discarded SBE slots */
                            if (pool_init) {
                                for (int j = 0; j < sz; j++) {
                                    for (int i = 0; i < Nr; i++) {
                                        int sl = sbe_slot[(size_t)j * Nr + i];
                                        if (sl >= 0) { pool_free(&pool, sl); sbe_slot[(size_t)j * Nr + i] = -1; }
                                    }
                                }
                            }
                            /* Shift arrays left by sz rows */
                            int keep = Nz - sz;
                            memmove(er, er + (size_t)sz * Nr, (size_t)keep * Nr * sizeof(double));
                            memmove(ep, ep + (size_t)sz * Np, (size_t)keep * Np * sizeof(double));
                            memmove(ez, ez + (size_t)sz * Np, (size_t)keep * Np * sizeof(double));
                            memmove(hr, hr + (size_t)sz * Np, (size_t)keep * Np * sizeof(double));
                            memmove(hp, hp + (size_t)sz * Nr, (size_t)keep * Nr * sizeof(double));
                            memmove(hz, hz + (size_t)sz * Nr, (size_t)keep * Nr * sizeof(double));
                            memmove(sbe_slot, sbe_slot + (size_t)sz * Nr, (size_t)keep * Nr * sizeof(int));
                            memmove(jnl_er, jnl_er + (size_t)sz * Nr, (size_t)keep * Nr * sizeof(double));
                            memmove(jnl_ep, jnl_ep + (size_t)sz * Np, (size_t)keep * Np * sizeof(double));
                            memset(er + (size_t)keep * Nr, 0, (size_t)sz * Nr * sizeof(double));
                            memset(ep + (size_t)keep * Np, 0, (size_t)sz * Np * sizeof(double));
                            memset(ez + (size_t)keep * Np, 0, (size_t)sz * Np * sizeof(double));
                            memset(hr + (size_t)keep * Np, 0, (size_t)sz * Np * sizeof(double));
                            memset(hp + (size_t)keep * Nr, 0, (size_t)sz * Nr * sizeof(double));
                            memset(hz + (size_t)keep * Nr, 0, (size_t)sz * Nr * sizeof(double));
                            for (size_t idx = (size_t)keep * Nr; idx < sz_r; idx++) sbe_slot[idx] = -1;
                            memset(jnl_er + (size_t)keep * Nr, 0, (size_t)sz * Nr * sizeof(double));
                            memset(jnl_ep + (size_t)keep * Np, 0, (size_t)sz * Np * sizeof(double));
                            for (int m = 0; m < N_tot_poles; m++) {
                                memmove(Pr + (size_t)m * sz_r, Pr + (size_t)m * sz_r + (size_t)sz * Nr, (size_t)keep * Nr * sizeof(double));
                                memmove(Jr + (size_t)m * sz_r, Jr + (size_t)m * sz_r + (size_t)sz * Nr, (size_t)keep * Nr * sizeof(double));
                                memmove(Pp + (size_t)m * sz_p, Pp + (size_t)m * sz_p + (size_t)sz * Np, (size_t)keep * Np * sizeof(double));
                                memmove(Jp + (size_t)m * sz_p, Jp + (size_t)m * sz_p + (size_t)sz * Np, (size_t)keep * Np * sizeof(double));
                                memmove(Pz + (size_t)m * sz_p, Pz + (size_t)m * sz_p + (size_t)sz * Np, (size_t)keep * Np * sizeof(double));
                                memmove(Jz + (size_t)m * sz_p, Jz + (size_t)m * sz_p + (size_t)sz * Np, (size_t)keep * Np * sizeof(double));
                                memset(Pr + (size_t)m * sz_r + (size_t)keep * Nr, 0, (size_t)sz * Nr * sizeof(double));
                                memset(Jr + (size_t)m * sz_r + (size_t)keep * Nr, 0, (size_t)sz * Nr * sizeof(double));
                                memset(Pp + (size_t)m * sz_p + (size_t)keep * Np, 0, (size_t)sz * Np * sizeof(double));
                                memset(Jp + (size_t)m * sz_p + (size_t)keep * Np, 0, (size_t)sz * Np * sizeof(double));
                                memset(Pz + (size_t)m * sz_p + (size_t)keep * Np, 0, (size_t)sz * Np * sizeof(double));
                                memset(Jz + (size_t)m * sz_p + (size_t)keep * Np, 0, (size_t)sz * Np * sizeof(double));
                            }
                            j0 += sz;
                            j_ade_lo -= sz; if (j_ade_lo < 0) j_ade_lo = 0;
                            j_ade_hi -= sz; if (j_ade_hi < 0) j_ade_hi = 0;
                            n_shifts_fwd++;
                        }
                    }
                } else {
                    phase = 1; /* docked at back facet */
                }
            } else if (phase == 1 && cfg.fp_echo) {
                /* Wait until transmitted pulse exits obsT, then switch to reverse FP echo tracking */
                double t_dock_done = (cfg.t0_fs + 45.0) * 1e-15 + T_transit; /* echo near window center, T >3.1 sigma past obsT */
                if (t_now > t_dock_done && j0 > 0) phase = 2;
            } else if (phase == 2 && j0 > 0) {
                /* Shift leftward tracking energy-weighted pulse centroid of the back-reflected echo */
                double num_j = 0.0, den_e = 0.0;
                for (int j = Npml_z; j < Nz - Npml_z; j += 2) {
                    const double *err = er + (size_t)j * Nr;
                    double row_e = 0.0;
                    for (int i = 0; i < Nr - Npml_r; i += 2) row_e += err[i] * err[i] * rh[i];
                    num_j += (double)j * row_e;
                    den_e += row_e;
                }
                double j_cent = (den_e > 1e-30) ? (num_j / den_e) : (double)(Nz - 1);
                if (j_cent <= (double)(Nz / 2)) {
                    int sz = shift_chunk;
                    if (sz > j0) sz = j0;
                    if (sz > 0) {
                        if (pool_init) {
                            for (int j = Nz - sz; j < Nz; j++) {
                                for (int i = 0; i < Nr; i++) {
                                    int sl = sbe_slot[(size_t)j * Nr + i];
                                    if (sl >= 0) { pool_free(&pool, sl); sbe_slot[(size_t)j * Nr + i] = -1; }
                                }
                            }
                        }
                        int keep = Nz - sz;
                        memmove(er + (size_t)sz * Nr, er, (size_t)keep * Nr * sizeof(double));
                        memmove(ep + (size_t)sz * Np, ep, (size_t)keep * Np * sizeof(double));
                        memmove(ez + (size_t)sz * Np, ez, (size_t)keep * Np * sizeof(double));
                        memmove(hr + (size_t)sz * Np, hr, (size_t)keep * Np * sizeof(double));
                        memmove(hp + (size_t)sz * Nr, hp, (size_t)keep * Nr * sizeof(double));
                        memmove(hz + (size_t)sz * Nr, hz, (size_t)keep * Nr * sizeof(double));
                        memmove(sbe_slot + (size_t)sz * Nr, sbe_slot, (size_t)keep * Nr * sizeof(int));
                        memmove(jnl_er + (size_t)sz * Nr, jnl_er, (size_t)keep * Nr * sizeof(double));
                        memmove(jnl_ep + (size_t)sz * Np, jnl_ep, (size_t)keep * Np * sizeof(double));
                        memset(er, 0, (size_t)sz * Nr * sizeof(double));
                        memset(ep, 0, (size_t)sz * Np * sizeof(double));
                        memset(ez, 0, (size_t)sz * Np * sizeof(double));
                        memset(hr, 0, (size_t)sz * Np * sizeof(double));
                        memset(hp, 0, (size_t)sz * Nr * sizeof(double));
                        memset(hz, 0, (size_t)sz * Nr * sizeof(double));
                        for (size_t idx = 0; idx < (size_t)sz * Nr; idx++) sbe_slot[idx] = -1;
                        memset(jnl_er, 0, (size_t)sz * Nr * sizeof(double));
                        memset(jnl_ep, 0, (size_t)sz * Np * sizeof(double));
                        for (int m = 0; m < N_tot_poles; m++) {
                            memmove(Pr + (size_t)m * sz_r + (size_t)sz * Nr, Pr + (size_t)m * sz_r, (size_t)keep * Nr * sizeof(double));
                            memmove(Jr + (size_t)m * sz_r + (size_t)sz * Nr, Jr + (size_t)m * sz_r, (size_t)keep * Nr * sizeof(double));
                            memmove(Pp + (size_t)m * sz_p + (size_t)sz * Np, Pp + (size_t)m * sz_p, (size_t)keep * Np * sizeof(double));
                            memmove(Jp + (size_t)m * sz_p + (size_t)sz * Np, Jp + (size_t)m * sz_p, (size_t)keep * Np * sizeof(double));
                            memmove(Pz + (size_t)m * sz_p + (size_t)sz * Np, Pz + (size_t)m * sz_p, (size_t)keep * Np * sizeof(double));
                            memmove(Jz + (size_t)m * sz_p + (size_t)sz * Np, Jz + (size_t)m * sz_p, (size_t)keep * Np * sizeof(double));
                            memset(Pr + (size_t)m * sz_r, 0, (size_t)sz * Nr * sizeof(double));
                            memset(Jr + (size_t)m * sz_r, 0, (size_t)sz * Nr * sizeof(double));
                            memset(Pp + (size_t)m * sz_p, 0, (size_t)sz * Np * sizeof(double));
                            memset(Jp + (size_t)m * sz_p, 0, (size_t)sz * Np * sizeof(double));
                            memset(Pz + (size_t)m * sz_p, 0, (size_t)sz * Np * sizeof(double));
                            memset(Jz + (size_t)m * sz_p, 0, (size_t)sz * Np * sizeof(double));
                        }
                        j0 -= sz;
                        j_ade_lo += sz; if (j_ade_lo >= Nz) j_ade_lo = Nz - 1;
                        j_ade_hi += sz; if (j_ade_hi >= Nz) j_ade_hi = Nz - 1;
                        n_shifts_bwd++;
                        if (j0 == 0) phase = 3;
                    }
                }
            }
        }

        if (cfg.diag_every > 0 && ((it + 1) % cfg.diag_every == 0 || it == Nt - 1)) {
            double mx_all = 0.0;
            for (int j = j_ade_lo; j <= j_ade_hi; j += 4) {
                double a = fabs(er[(size_t)j * Nr]);
                if (a > mx_all) mx_all = a;
            }
            printf("# step %d/%d (t=%.1f fs) phase=%d j0=%d shifts=%d/%d active=%d maxE_ax=%.3e wall=%.1fs\n",
                   it + 1, Nt, t_now * 1e15, phase, j0, n_shifts_fwd, n_shifts_bwd,
                   pool_init ? pool.used : 0, mx_all, wall_sec() - t_wall0);
            fflush(stdout);
        }
    }

    double t_wall = wall_sec() - t_wall0;
    long peak_rss_kb = get_peak_rss_kb();

    /* Save binary field traces + metadata JSON for Python post-processing */
    char fname[512];
    if (cfg.save_planes) {
        snprintf(fname, sizeof(fname), "%s_obsR.bin", cfg.out_prefix);
        FILE *fR = fopen(fname, "wb");
        if (fR) {
            fwrite(&Nrec, sizeof(int), 1, fR);
            fwrite(&Nr_rec, sizeof(int), 1, fR);
            fwrite(&Np, sizeof(int), 1, fR);
            double dt_rec = dt * cfg.record_stride;
            fwrite(&dt_rec, sizeof(double), 1, fR);
            fwrite(&dr, sizeof(double), 1, fR);
            fwrite(recR_er, sizeof(double), (size_t)Nrec * Nr_rec, fR);
            fwrite(recR_ep, sizeof(double), (size_t)Nrec * Np, fR);
            fclose(fR);
        }
        snprintf(fname, sizeof(fname), "%s_obsT.bin", cfg.out_prefix);
        FILE *fT = fopen(fname, "wb");
        if (fT) {
            fwrite(&Nrec, sizeof(int), 1, fT);
            fwrite(&Nr_rec, sizeof(int), 1, fT);
            fwrite(&Np, sizeof(int), 1, fT);
            double dt_rec = dt * cfg.record_stride;
            fwrite(&dt_rec, sizeof(double), 1, fT);
            fwrite(&dr, sizeof(double), 1, fT);
            fwrite(recT_er, sizeof(double), (size_t)Nrec * Nr_rec, fT);
            fwrite(recT_ep, sizeof(double), (size_t)Nrec * Np, fT);
            fclose(fT);
        }
    }

    snprintf(fname, sizeof(fname), "%s_axial.bin", cfg.out_prefix);
    FILE *fa = fopen(fname, "wb");
    if (fa) {
        fwrite(&Nz_glob, sizeof(int), 1, fa);
        fwrite(&j_front_glob, sizeof(int), 1, fa);
        fwrite(&j_back_glob, sizeof(int), 1, fa);
        fwrite(&dz, sizeof(double), 1, fa);
        fwrite(peak_Ex_axis, sizeof(double), (size_t)Nz_glob, fa);
        fwrite(&Nr, sizeof(int), 1, fa);
        fwrite(&dr, sizeof(double), 1, fa);
        fwrite(peak_Ex_r_back, sizeof(double), (size_t)Nr, fa);
        fclose(fa);
    }

    double E_loss_total = E_in_tot - E_R_tot - E_T_tot - E_rad_tot;
    double mean_active = pool_init ? (total_sbe_slot_steps / Nt) : 0.0;
    double naive_cells = (double)Nslab * (double)(Nr - Npml_r);
    double sbe_speedup_factor = (mean_active > 0.0) ? (naive_cells / mean_active) : 0.0;

    snprintf(fname, sizeof(fname), "%s_meta.json", cfg.out_prefix);
    FILE *fm = fopen(fname, "w");
    if (fm) {
        fprintf(fm, "{\n");
        fprintf(fm, "  \"model\": \"%c\",\n", cfg.model);
        fprintf(fm, "  \"use_sbe\": %d,\n", cfg.use_sbe);
        fprintf(fm, "  \"use_mw\": %d,\n", mw_active);
        fprintf(fm, "  \"fp_echo\": %d,\n", cfg.fp_echo);
        fprintf(fm, "  \"order4_z\": %d,\n", cfg.order4_z);
        fprintf(fm, "  \"L_um\": %.6f,\n", cfg.L_um);
        fprintf(fm, "  \"Rmax_um\": %.6f,\n", cfg.Rmax_um);
        fprintf(fm, "  \"dr_nm\": %.6f,\n", cfg.dr_nm);
        fprintf(fm, "  \"dz_nm\": %.6f,\n", cfg.dz_nm);
        fprintf(fm, "  \"dt_as\": %.6f,\n", dt * 1e18);
        fprintf(fm, "  \"W_mw_um\": %.6f,\n", Nz * dz * 1e6);
        fprintf(fm, "  \"Nr\": %d,\n", Nr);
        fprintf(fm, "  \"Nz_win\": %d,\n", Nz);
        fprintf(fm, "  \"Nz_glob\": %d,\n", Nz_glob);
        fprintf(fm, "  \"Nslab\": %d,\n", Nslab);
        fprintf(fm, "  \"Nt\": %d,\n", Nt);
        fprintf(fm, "  \"Nrec\": %d,\n", Nrec);
        fprintf(fm, "  \"record_stride\": %d,\n", cfg.record_stride);
        fprintf(fm, "  \"w0_um\": %.6f,\n", cfg.w0_um);
        fprintf(fm, "  \"lam0_um\": %.6f,\n", cfg.lam0_um);
        fprintf(fm, "  \"fwhm_fs\": %.6f,\n", cfg.fwhm_fs);
        fprintf(fm, "  \"t0_fs\": %.6f,\n", cfg.t0_fs);
        fprintf(fm, "  \"T_extra_fs\": %.6f,\n", cfg.T_extra_fs);
        fprintf(fm, "  \"shift_chunk\": %d,\n", shift_chunk);
        fprintf(fm, "  \"eps_ret_p\": %.6e,\n", cfg.eps_ret_p);
        fprintf(fm, "  \"E0_Vm\": %.6e,\n", cfg.E0_Vm);
        fprintf(fm, "  \"Nk\": %d,\n", cfg.Nk);
        fprintf(fm, "  \"M_lin\": %d,\n", M_lin_eff);
        fprintf(fm, "  \"T2_fs\": %.6f,\n", cfg.T2_fs);
        fprintf(fm, "  \"eps_act\": %.6e,\n", cfg.eps_act);
        fprintf(fm, "  \"eps_ret\": %.6e,\n", cfg.eps_ret);
        fprintf(fm, "  \"sr\": %d,\n", sr);
        fprintf(fm, "  \"n_shifts_fwd\": %d,\n", n_shifts_fwd);
        fprintf(fm, "  \"n_shifts_bwd\": %d,\n", n_shifts_bwd);
        fprintf(fm, "  \"obsR_exit_fs\": %.4f,\n", obsR_exit_fs);
        fprintf(fm, "  \"max_obsR_at_exit_rel\": %.6e,\n", max_obsR_at_exit / (cfg.E0_Vm + 1e-30));
        fprintf(fm, "  \"max_back_mw_E_rel\": %.6e,\n", max_back_mw_E / (cfg.E0_Vm + 1e-30));
        fprintf(fm, "  \"E_in_J\": %.12e,\n", E_in_tot);
        fprintf(fm, "  \"E_R_J\": %.12e,\n", E_R_tot);
        fprintf(fm, "  \"E_R_fp_echo_J\": %.12e,\n", E_R_fp_echo);
        fprintf(fm, "  \"E_T_J\": %.12e,\n", E_T_tot);
        fprintf(fm, "  \"E_rad_J\": %.12e,\n", E_rad_tot);
        fprintf(fm, "  \"E_abs_plus_rem_J\": %.12e,\n", E_loss_total);
        fprintf(fm, "  \"E_mw_left_loss_J\": %.12e,\n", E_mw_left_loss);
        fprintf(fm, "  \"R_frac\": %.8f,\n", E_R_tot / (E_in_tot + 1e-30));
        fprintf(fm, "  \"T_frac\": %.8f,\n", E_T_tot / (E_in_tot + 1e-30));
        fprintf(fm, "  \"Rad_frac\": %.8e,\n", E_rad_tot / (E_in_tot + 1e-30));
        fprintf(fm, "  \"AbsRem_frac\": %.8f,\n", E_loss_total / (E_in_tot + 1e-30));
        fprintf(fm, "  \"peak_sbe_slots\": %d,\n", pool_init ? pool.peak_used : 0);
        fprintf(fm, "  \"mean_sbe_slots\": %.2f,\n", mean_active);
        fprintf(fm, "  \"total_sbe_slot_steps\": %.0f,\n", total_sbe_slot_steps);
        fprintf(fm, "  \"naive_sbe_cells\": %.0f,\n", naive_cells);
        fprintf(fm, "  \"sbe_cell_reduction\": %.2f,\n", sbe_speedup_factor);
        fprintf(fm, "  \"sbe_wall_s\": %.4f,\n", t_sbe_acc);
        fprintf(fm, "  \"wall_s\": %.4f,\n", t_wall);
        fprintf(fm, "  \"peak_rss_mb\": %.2f\n", peak_rss_kb / 1024.0);
        fprintf(fm, "}\n");
        fclose(fm);
    }

    printf("# DONE wall=%.2fs (sbe=%.2fs), peak_rss=%.1f MB, R=%.5f, T=%.5f, Rad=%.2e, AbsRem=%.5f, peak_slots=%d, mean_slots=%.1f (%.1fx red)\n",
           t_wall, t_sbe_acc, peak_rss_kb / 1024.0,
           E_R_tot / (E_in_tot + 1e-30), E_T_tot / (E_in_tot + 1e-30),
           E_rad_tot / (E_in_tot + 1e-30), E_loss_total / (E_in_tot + 1e-30),
           pool_init ? pool.peak_used : 0, mean_active, sbe_speedup_factor);

#ifdef ROW_KERNEL
    free(sponge.ef); free(sponge.gain); free(curl); free(scratch);
#endif
    free(er); free(ep); free(ez); free(hr); free(hp); free(hz);
    free(Pr); free(Jr); free(Pp); free(Jp); free(Pz); free(Jz);
    free(sbe_slot); free(jnl_er); free(jnl_ep); free(jnl_node);
    free(all_p); free(inv_rh); free(inv_ri); free(rh); free(ri);
    free(peak_Ex_axis); free(peak_Ex_r_back); free(snap_Ex);
    free(recR_er); free(recR_ep); free(recR_hr); free(recR_hp);
    free(recT_er); free(recT_ep); free(recT_hr); free(recT_hp);
    free(rec_loss_er); free(rec_loss_ep);
    free_inc_beam(&ib);
    free_sbe_tables(&st);
    if (pool_init) free_sbe_pool(&pool);
    return 0;
}
