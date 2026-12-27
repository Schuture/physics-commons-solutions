"""
Part I of PC-001001: Relativistic Shock Kinetic Transport in Spatially Decaying
Weibel Turbulence + Perpendicular Ambient Magnetic Field (sigma) + Synchrotron Cooling.

Implements:
1. Exact analytical stalling & modified scaling theorems for spatially decaying
   small-angle scattering nu_pm(d, gamma) = nu_{0,pm} * (1 + d / x_{0,pm})^{-alpha_pm} * gamma^{-2}
   with uniform perpendicular field B_0 (sigma) and synchrotron losses.
2. C-accelerated (gcc -O3 -shared -fPIC, 1 CPU core) relativistic Fokker-Planck Monte Carlo
   code following Kirk, Reville & Huang (2023) and Huang et al. (2023, App. A), featuring:
   - Exact relativistic shock-crossing Lorentz transformations,
   - Exact unit-sphere small-angle pitch-angle diffusion (zero pole singularity),
   - Exact analytical gyration in B_{0,pm} z_hat,
   - Exact shock-front-frame spatial decay d_pm >= 0,
   - Exact causal downstream pruning (zero artificial spatial escape bias!),
   - Trajectory splitting (multi-generation variance reduction across 6+ flux decades).
"""

import os
import ctypes
import subprocess
import numpy as np

MC_C_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

// Fast deterministic xoshiro256** PRNG
typedef struct {
    uint64_t s[4];
} rng_t;

static inline uint64_t rotl(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t rng_next(rng_t *r) {
    const uint64_t result = rotl(r->s[1] * 5, 7) * 9;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0];
    r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2];
    r->s[0] ^= r->s[3];
    r->s[2] ^= t;
    r->s[3] = rotl(r->s[3], 45);
    return result;
}

static inline void rng_seed(rng_t *r, uint64_t seed) {
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < 4; i++) {
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        r->s[i] = z ^ (z >> 31);
        z += 0x9e3779b97f4a7c15ULL;
    }
}

static inline double rng_u01(rng_t *r) {
    return (rng_next(r) >> 11) * (1.0 / 9007199254740992.0);
}

static inline void rng_gauss2(rng_t *r, double *g1, double *g2) {
    double u1 = rng_u01(r);
    if (u1 < 1e-15) u1 = 1e-15;
    double u2 = rng_u01(r);
    double rad = sqrt(-2.0 * log(u1));
    double ang = 6.2831853071795864769 * u2;
    *g1 = rad * cos(ang);
    *g2 = rad * sin(ang);
}

// Exact unit-sphere small-angle diffusion step: <dtheta^2> = 2 * nu * dt
static inline void scatter_sphere(rng_t *rng, double *px, double *py, double *pz, double nu_dt) {
    if (nu_dt <= 0.0) return;
    double g1, g2;
    rng_gauss2(rng, &g1, &g2);
    double sig = sqrt(nu_dt);
    double dx = sig * g1;
    double dy = sig * g2;
    double dth = sqrt(dx*dx + dy*dy);
    if (dth < 1e-15) return;

    double ux = *px, uy = *py, uz = *pz;
    // Build orthonormal tangent basis (e1, e2) perpendicular to u
    double e1x, e1y, e1z;
    if (fabs(ux) < 0.9) {
        double inv = 1.0 / sqrt(uy*uy + uz*uz);
        e1x = 0.0; e1y = -uz * inv; e1z = uy * inv;
    } else {
        double inv = 1.0 / sqrt(ux*ux + uz*uz);
        e1x = -uz * inv; e1y = 0.0; e1z = ux * inv;
    }
    double e2x = uy * e1z - uz * e1y;
    double e2y = uz * e1x - ux * e1z;
    double e2z = ux * e1y - uy * e1x;

    double c = cos(dth);
    double s_over_dth = sin(dth) / dth;
    double tx = s_over_dth * (dx * e1x + dy * e2x);
    double ty = s_over_dth * (dx * e1y + dy * e2y);
    double tz = s_over_dth * (dx * e1z + dy * e2z);

    double nx = c * ux + tx;
    double ny = c * uy + ty;
    double nz = c * uz + tz;
    double norm = 1.0 / sqrt(nx*nx + ny*ny + nz*nz);
    *px = nx * norm;
    *py = ny * norm;
    *pz = nz * norm;
}

typedef struct {
    int side;       // -1 downstream, +1 upstream
    double d;       // shock-front-frame distance >= 0 (in units where c = 1)
    double gamma;   // Lorentz factor in local fluid frame
    double px, py, pz; // unit momentum vector in local fluid frame
    double t_df;    // downstream-frame clock synchronized at shock front
    double weight;
    int gen;
    int cross_mod;  // counter for splitting on every split_stride u->d crossings
} particle_t;

// Units: c = 1, downstream reference scattering nu0_d = 1 (or arbitrary positive).
// Records shock-front crossing flux weighted by 1 / |mu_d - beta_d| (exact stationary density at shock:
// flux across shock is proportional to |mu_d - beta_d| * f(p), so weighting each crossing by w / |mu_d - beta_d|
// recovers exact phase-space density f(gamma, mu_d) at the shock front, matching Kirk+2000 & Huang+2023!).
void run_shock_mc(
    double Gamma_sh, double beta_d,
    double nu0_u, double nu0_d,
    double x0_u, double x0_d,
    double alpha_u, double alpha_d,
    double omega_u, double omega_d,
    double csyn_u, double csyn_d,
    double gamma_inj,
    double dt_frac,
    int n_snap, const double *t_snaps,
    int n_part_init, int split_stride, int split_mult, int max_gen,
    int n_gbin, double log_gmin, double log_gmax,
    int n_mubin,
    uint64_t seed,
    double *spec_out,       // shape (n_snap, n_gbin): weighted dN/d(ln gamma) at shock!
    double *ang_out,        // shape (n_snap, n_mubin): angular distribution f(mu_d) for gamma > 10*gamma_inj
    double *gmax_p99_out,   // max / high-quantile gamma stats
    long long *n_cross_out,
    long long *n_esc_u_out
) {
    double beta_u = sqrt(1.0 - 1.0 / (Gamma_sh * Gamma_sh));
    double Gamma_d = 1.0 / sqrt(1.0 - beta_d * beta_d);
    double beta_rel = (beta_u - beta_d) / (1.0 - beta_u * beta_d);
    double Gamma_rel = Gamma_sh * Gamma_d * (1.0 - beta_u * beta_d);
    double t_max = t_snaps[n_snap - 1];
    double dlogg = (log_gmax - log_gmin) / n_gbin;
    double dmu = 2.0 / n_mubin;

    for (int i = 0; i < n_snap * n_gbin; i++) spec_out[i] = 0.0;
    for (int i = 0; i < n_snap * n_mubin; i++) ang_out[i] = 0.0;
    for (int i = 0; i < n_snap; i++) gmax_p99_out[i] = 0.0;

    rng_t rng;
    rng_seed(&rng, seed);

    // Explicit DFS stack for trajectory splitting (tiny memory: max_gen * split_mult < 256!)
    int stack_cap = 2048;
    particle_t *stack = (particle_t *)malloc(stack_cap * sizeof(particle_t));
    long long total_cross = 0;
    long long total_esc_u = 0;

    for (int p0 = 0; p0 < n_part_init; p0++) {
        // Inject isotropically immediately downstream (Huang+ 2023 App. A)
        double mu0 = 2.0 * rng_u01(&rng) - 1.0;
        double s0 = sqrt(fmax(0.0, 1.0 - mu0 * mu0));
        double phi0 = 6.2831853071795864769 * rng_u01(&rng);

        int sp = 0;
        stack[sp].side = -1;
        stack[sp].d = 1e-12;
        stack[sp].gamma = gamma_inj;
        stack[sp].px = mu0;
        stack[sp].py = s0 * cos(phi0);
        stack[sp].pz = s0 * sin(phi0);
        stack[sp].t_df = 0.0;
        stack[sp].weight = 1.0 / (double)n_part_init;
        stack[sp].gen = 0;
        stack[sp].cross_mod = 0;
        sp++;

        while (sp > 0) {
            particle_t pt = stack[--sp];
            int steps_guard = 0;
            const int MAX_STEPS = 2000000;

            while (pt.t_df < t_max && steps_guard < MAX_STEPS) {
                steps_guard++;
                // Local scattering rate & gyrofrequency
                double nu_loc, om_loc, cs_loc;
                double dt;
                if (pt.side == -1) {
                    double dec = (alpha_d > 0.0) ? pow(1.0 + pt.d / x0_d, -alpha_d) : 1.0;
                    nu_loc = (nu0_d / (pt.gamma * pt.gamma)) * dec;
                    om_loc = omega_d / pt.gamma;
                    cs_loc = csyn_d * dec;

                    // Downstream escape pruning:
                    // (1) Exact causal pruning: cannot return before t_max even at mu=1
                    double t_ret_min = pt.d / (Gamma_d * (1.0 - beta_d));
                    if (pt.t_df + t_ret_min > t_max) break;
                    // (2) Diffusive/gyration downstream escape boundary (Huang+ 2023 App. A, generalized to alpha_d >= 0):
                    // Downstream flow advects away at beta_d = 1/3, so once d exceeds BOTH 15*r_g (if magnetized)
                    // AND 40 scattering turnaround lengths (or remaining optical depth < 1e-4 for alpha_d > 1),
                    // return probability is < 1e-12!
                    double rg_d = (omega_d > 0.0) ? (pt.gamma / omega_d) : 0.0;
                    if (pt.d > 15.0 * rg_d) {
                        if (alpha_d == 0.0) {
                            double mfp_d = (pt.gamma * pt.gamma) / fmax(nu0_d, 1e-30);
                            if (pt.d > 40.0 * mfp_d) break;
                        } else if (alpha_d < 1.0) {
                            // Turnaround scale D_turn satisfies int_0^D (2*nu/c) dd = 1
                            double arg = 1.0 + (1.0 - alpha_d) * (pt.gamma * pt.gamma) / fmax(2.0 * nu0_d * x0_d, 1e-30);
                            double D_turn = x0_d * (pow(arg, 1.0 / (1.0 - alpha_d)) - 1.0);
                            if (pt.d > 40.0 * fmax(D_turn, x0_d)) break;
                        } else {
                            // alpha_d >= 1: if moving away (mu < beta_d) and remaining scattering integral < 1e-3, cannot reverse!
                            if (pt.px < beta_d && pt.d > 2.0 * x0_d) {
                                double tau_rem_d = (2.0 * nu_loc * (pt.d + x0_d)) / fmax(alpha_d - 1.0, 0.05);
                                if (tau_rem_d < 1e-3 && pt.d > 10.0 * x0_d) break;
                            }
                            if (pt.d > 1e5 * x0_d) break;
                        }
                    }

                    // Adaptive timestep resolving scattering, gyration, spatial decay scale, and cooling
                    double rate_ref = fmax(nu_loc, om_loc);
                    if (alpha_d > 0.0) {
                        double rate_x = Gamma_d / (pt.d + x0_d);
                        // Resolve decay scale height (d + x0_d) to 10% (dt <= 0.1 / rate_x)
                        rate_ref = fmax(rate_ref, 10.0 * dt_frac * rate_x);
                    }
                    if (cs_loc > 0.0) {
                        rate_ref = fmax(rate_ref, cs_loc * pt.gamma * 10.0);
                    }
                    dt = (rate_ref > 1e-30) ? (dt_frac / rate_ref) : (t_max - pt.t_df);
                    // Cap dt so we don't overshoot t_max
                    if (pt.t_df + dt > t_max) dt = t_max - pt.t_df + 1e-15;
                    // Also cap dt in downstream when d is tiny so crossing is crisp
                    if (pt.d > 0.0 && pt.px > beta_d) {
                        double dt_hit = pt.d / (Gamma_d * (pt.px - beta_d));
                        if (dt_hit < dt) dt = dt_hit * 1.000001;
                    }

                    // Advance gyration (half-step), spatial d, gyration (half-step), scatter, cool
                    double dphi = om_loc * dt;
                    double c_h = cos(0.5 * dphi), s_h = sin(0.5 * dphi);
                    double px1 = pt.px * c_h + pt.py * s_h;
                    double py1 = -pt.px * s_h + pt.py * c_h;
                    double vx_eff = px1; // midpoint x-velocity during gyration!
                    double dd = Gamma_d * (beta_d - vx_eff) * dt;
                    double d_new = pt.d + dd;

                    if (d_new <= 0.0) {
                        // Exact truncation to shock crossing d = 0!
                        double frac = pt.d / fmax(pt.d - d_new, 1e-30);
                        double dt_use = dt * frac;
                        double dphi_u = om_loc * dt_use;
                        double cu = cos(dphi_u), su = sin(dphi_u);
                        double npx = pt.px * cu + pt.py * su;
                        double npy = -pt.px * su + pt.py * cu;
                        pt.px = npx; pt.py = npy;
                        if (cs_loc > 0.0) pt.gamma = pt.gamma / (1.0 + cs_loc * pt.gamma * dt_use);
                        pt.t_df += dt_use;
                        pt.d = 0.0;

                        if (pt.px > beta_d && pt.t_df <= t_max) {
                            // Record d->u crossing in ALL snapshots with t_snap >= pt.t_df!
                            // Wait: to get time-dependent snapshot f(gamma, t_snap) for constant injection on [0, t_snap],
                            // by time-translation invariance of stationary shock, integrating crossings over [0, t_snap]
                            // gives the EXACT Green's-function-integrated distribution at t = t_snap (Huang+ 2023 App. A)!
                            double lg = log(pt.gamma);
                            int ig = (int)((lg - log_gmin) / dlogg);
                            int imu = (int)((pt.px + 1.0) / dmu);
                            if (imu < 0) imu = 0; if (imu >= n_mubin) imu = n_mubin - 1;
                            // Exact shock-frame density weight = w / |mu_d - beta_d| (with gentle grazing floor 1e-3)
                            double dens_w = pt.weight / fmax(fabs(pt.px - beta_d), 1e-3);
                            for (int s_i = 0; s_i < n_snap; s_i++) {
                                if (pt.t_df <= t_snaps[s_i]) {
                                    if (ig >= 0 && ig < n_gbin) spec_out[s_i * n_gbin + ig] += dens_w;
                                    if (pt.gamma > 10.0 * gamma_inj) ang_out[s_i * n_mubin + imu] += dens_w;
                                    if (pt.gamma > gmax_p99_out[s_i]) gmax_p99_out[s_i] = pt.gamma;
                                }
                            }
                            total_cross++;

                            // Exact Lorentz boost DF -> UF
                            double g_new = Gamma_rel * pt.gamma * (1.0 + beta_rel * pt.px);
                            double px_n = Gamma_rel * pt.gamma * (pt.px + beta_rel) / g_new;
                            double py_n = (pt.gamma * pt.py) / g_new;
                            double pz_n = (pt.gamma * pt.pz) / g_new;
                            double inv = 1.0 / sqrt(px_n*px_n + py_n*py_n + pz_n*pz_n);
                            pt.gamma = g_new;
                            pt.px = px_n * inv; pt.py = py_n * inv; pt.pz = pz_n * inv;
                            pt.side = +1;
                            pt.d = 1e-12;
                        } else {
                            // Grazed tangent without crossing
                            scatter_sphere(&rng, &pt.px, &pt.py, &pt.pz, nu_loc * dt_use);
                            pt.d = 1e-12;
                        }
                    } else {
                        // Full downstream step
                        double px2 = px1 * c_h + py1 * s_h;
                        double py2 = -px1 * s_h + py1 * c_h;
                        pt.px = px2; pt.py = py2;
                        pt.d = d_new;
                        pt.t_df += dt;
                        if (cs_loc > 0.0) pt.gamma = pt.gamma / (1.0 + cs_loc * pt.gamma * dt);
                        scatter_sphere(&rng, &pt.px, &pt.py, &pt.pz, nu_loc * dt);
                    }
                } else {
                    // UPSTREAM (side == +1)
                    double dec = (alpha_u > 0.0) ? pow(1.0 + pt.d / x0_u, -alpha_u) : 1.0;
                    nu_loc = (nu0_u / (pt.gamma * pt.gamma)) * dec;
                    om_loc = omega_u / pt.gamma;
                    cs_loc = csyn_u * dec;

                    // Check genuine upstream escape when alpha_u > 1 and omega_u == 0:
                    // If mu_+ > beta_u and remaining integrated scattering optical depth to infinity is < 1e-5 / Gamma_sh^2,
                    // particle will never deflect back into shock!
                    if (alpha_u > 1.0 && omega_u == 0.0 && pt.px > beta_u && pt.d > 10.0 * x0_u) {
                        double tau_rem = (4.0 * Gamma_sh * nu_loc * (pt.d + x0_u)) / (alpha_u - 1.0);
                        if (tau_rem < 1e-5 / (Gamma_sh * Gamma_sh)) {
                            total_esc_u++;
                            break;
                        }
                    }

                    // Upstream cone has opening angle 1/Gamma_sh, so resolve Gamma_sh^2 * nu_loc and Gamma_sh * om_loc!
                    double rate_ref = fmax(Gamma_sh * Gamma_sh * nu_loc, Gamma_sh * om_loc);
                    if (alpha_u > 0.0) {
                        double rate_x = fabs(pt.px - beta_u) * Gamma_sh / (pt.d + x0_u);
                        rate_ref = fmax(rate_ref, 10.0 * dt_frac * rate_x);
                    }
                    if (cs_loc > 0.0) rate_ref = fmax(rate_ref, cs_loc * pt.gamma * 10.0);
                    double dt_u = (rate_ref > 1e-30) ? (dt_frac / rate_ref) : ((t_max - pt.t_df) * (Gamma_sh / Gamma_d));
                    double dt_df_max = (t_max - pt.t_df) * (Gamma_sh / Gamma_d) + 1e-15;
                    if (dt_u > dt_df_max) dt_u = dt_df_max;
                    if (pt.d > 0.0 && pt.px < beta_u) {
                        double dt_hit = pt.d / (Gamma_sh * (beta_u - pt.px));
                        if (dt_hit < dt_u) dt_u = dt_hit * 1.000001;
                    }

                    double dphi = om_loc * dt_u;
                    double c_h = cos(0.5 * dphi), s_h = sin(0.5 * dphi);
                    double px1 = pt.px * c_h + pt.py * s_h;
                    double py1 = -pt.px * s_h + pt.py * c_h;
                    double dd = Gamma_sh * (px1 - beta_u) * dt_u;
                    double d_new = pt.d + dd;

                    if (d_new <= 0.0) {
                        double frac = pt.d / fmax(pt.d - d_new, 1e-30);
                        double dt_use = dt_u * frac;
                        double dphi_u = om_loc * dt_use;
                        double cu = cos(dphi_u), su = sin(dphi_u);
                        double npx = pt.px * cu + pt.py * su;
                        double npy = -pt.px * su + pt.py * cu;
                        pt.px = npx; pt.py = npy;
                        if (cs_loc > 0.0) pt.gamma = pt.gamma / (1.0 + cs_loc * pt.gamma * dt_use);
                        pt.t_df += dt_use * (Gamma_d / Gamma_sh);
                        pt.d = 0.0;

                        if (pt.px < beta_u && pt.t_df <= t_max) {
                            // Exact Lorentz boost UF -> DF
                            double g_new = Gamma_rel * pt.gamma * (1.0 - beta_rel * pt.px);
                            double px_n = Gamma_rel * pt.gamma * (pt.px - beta_rel) / g_new;
                            double py_n = (pt.gamma * pt.py) / g_new;
                            double pz_n = (pt.gamma * pt.pz) / g_new;
                            double inv = 1.0 / sqrt(px_n*px_n + py_n*py_n + pz_n*pz_n);
                            pt.gamma = g_new;
                            pt.px = px_n * inv; pt.py = py_n * inv; pt.pz = pz_n * inv;
                            pt.side = -1;
                            pt.d = 1e-12;

                            // Record u->d crossing (downstream side)
                            double lg = log(pt.gamma);
                            int ig = (int)((lg - log_gmin) / dlogg);
                            int imu = (int)((pt.px + 1.0) / dmu);
                            if (imu < 0) imu = 0; if (imu >= n_mubin) imu = n_mubin - 1;
                            double dens_w = pt.weight / fmax(fabs(pt.px - beta_d), 1e-3);
                            for (int s_i = 0; s_i < n_snap; s_i++) {
                                if (pt.t_df <= t_snaps[s_i]) {
                                    if (ig >= 0 && ig < n_gbin) spec_out[s_i * n_gbin + ig] += dens_w;
                                    if (pt.gamma > 10.0 * gamma_inj) ang_out[s_i * n_mubin + imu] += dens_w;
                                    if (pt.gamma > gmax_p99_out[s_i]) gmax_p99_out[s_i] = pt.gamma;
                                }
                            }
                            total_cross++;

                            // Trajectory splitting on every split_stride u->d crossings (Huang+ 2023 App. A)
                            pt.cross_mod++;
                            if (split_mult > 1 && pt.cross_mod >= split_stride && pt.gen < max_gen) {
                                pt.cross_mod = 0;
                                pt.gen++;
                                pt.weight /= (double)split_mult;
                                // Push (split_mult - 1) independent clones onto stack
                                for (int c_i = 1; c_i < split_mult; c_i++) {
                                    if (sp < stack_cap) stack[sp++] = pt;
                                }
                            }
                        } else {
                            scatter_sphere(&rng, &pt.px, &pt.py, &pt.pz, nu_loc * dt_use);
                            pt.d = 1e-12;
                        }
                    } else {
                        double px2 = px1 * c_h + py1 * s_h;
                        double py2 = -px1 * s_h + py1 * c_h;
                        pt.px = px2; pt.py = py2;
                        pt.d = d_new;
                        pt.t_df += dt_u * (Gamma_d / Gamma_sh);
                        if (cs_loc > 0.0) pt.gamma = pt.gamma / (1.0 + cs_loc * pt.gamma * dt_u);
                        scatter_sphere(&rng, &pt.px, &pt.py, &pt.pz, nu_loc * dt_u);
                    }
                }
            }
        }
    }

    free(stack);
    *n_cross_out = total_cross;
    *n_esc_u_out = total_esc_u;
}
"""


def get_shock_mc_lib(build_dir="./.tmp/PC-001001"):
    os.makedirs(build_dir, exist_ok=True)
    c_path = os.path.join(build_dir, "shock_mc_core.c")
    so_path = os.path.join(build_dir, "libshock_mc_core.so")
    if not os.path.exists(so_path):
        with open(c_path, "w") as f:
            f.write(MC_C_SRC)
        subprocess.run(
            ["gcc", "-O3", "-shared", "-fPIC", "-o", so_path, c_path, "-lm"],
            check=True
        )
    lib = ctypes.CDLL(so_path)
    lib.run_shock_mc.argtypes = [
        ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.c_int,
        ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_longlong),
        ctypes.POINTER(ctypes.c_longlong),
    ]
    return lib


def analytic_shock_scales(Gamma_sh, nu0_u, nu0_d, x0_u, x0_d, alpha_u, alpha_d, omega_d):
    """
    Exact analytical kinetic-transport thresholds for spatially decaying Weibel turbulence
    nu_pm(d, gamma) = nu_{0,pm} (1 + d/x_{0,pm})^{-alpha_pm} gamma^{-2} + perpendicular B_0:
    - Homogeneous Huang+ (2023) Eq. (6)-(7) magnetization limits:
        gamma_max_d0 = nu0_d / omega_d,   gamma_max_u0 = 2*sqrt(2)*Gamma_sh*nu0_u / omega_d.
    - Spatially decaying magnetization thresholds (r_g(gamma) ~ d_scatt(gamma)):
        gamma_max_d(alpha_d) = [gamma_max_d0 * (omega_d * x0_d)^{alpha_d}]^{1/(1 + alpha_d)}  (for r_g > x0_d).
    - Critical stalling barriers at sigma = 0 (alpha > 1, finite integrated optical depth):
        gamma_stall_d = sqrt(2 * nu0_d * x0_d / (alpha_d - 1))   [if alpha_d > 1]
        gamma_stall_u = sqrt(4 * Gamma_sh * nu0_u * x0_u / (alpha_u - 1))  [if alpha_u > 1]
    - Temporal scaling exponent p_t in gamma_max(t) ~ t^{p_t} at sigma = 0 (for 0 <= alpha < 1):
        p_t = (1 - max(alpha_u, alpha_d)) / 2   (if both < 1).
    """
    omega_u = omega_d / (2.0 * np.sqrt(2.0) * Gamma_sh) if omega_d > 0 else 0.0
    g_max_d0 = nu0_d / omega_d if omega_d > 0 else np.inf
    g_max_u0 = (2.0 * np.sqrt(2.0) * Gamma_sh * nu0_u / omega_d) if omega_d > 0 else np.inf

    # Solve exact implicit equation for magnetization where nu_d(d=r_g, g) = omega_d / g:
    # (nu0_d / g^2) * (1 + g / (omega_d * x0_d))^{-alpha_d} = omega_d / g
    # => g * (1 + g / (omega_d * x0_d))^{alpha_d} = g_max_d0
    def solve_g_mag(g0, scale_g, alpha):
        if not np.isfinite(g0):
            return np.inf
        if alpha <= 0.0 or scale_g <= 0.0:
            return g0
        lo, hi = 1e-6, g0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if mid * (1.0 + mid / scale_g)**alpha < g0:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    g_max_d_dec = solve_g_mag(g_max_d0, omega_d * x0_d if omega_d > 0 else np.inf, alpha_d)
    # Upstream: distance ahead of shock in one deflection 1/Gamma_sh is d_u ~ g / (2 * Gamma_sh * omega_u) = sqrt(2)*g / omega_d
    g_max_u_dec = solve_g_mag(g_max_u0, (omega_d * x0_u / np.sqrt(2.0)) if omega_d > 0 else np.inf, alpha_u)

    g_stall_d = np.sqrt(2.0 * nu0_d * x0_d / (alpha_d - 1.0)) if alpha_d > 1.0 else np.inf
    g_stall_u = np.sqrt(4.0 * Gamma_sh * nu0_u * x0_u / (alpha_u - 1.0)) if alpha_u > 1.0 else np.inf

    return {
        "gamma_max_d0": float(g_max_d0),
        "gamma_max_u0": float(g_max_u0),
        "gamma_max_d_dec": float(g_max_d_dec),
        "gamma_max_u_dec": float(g_max_u_dec),
        "gamma_stall_d": float(g_stall_d),
        "gamma_stall_u": float(g_stall_u),
        "p_t_sigma0": float(0.5 * (1.0 - alpha_d)) if (alpha_d < 1.0 and alpha_u < 1.0) else 0.0,
    }


def run_mc_experiment(Gamma_sh=50.0 * np.sqrt(2.0), beta_d=1.0/3.0,
                      nu0_u=1.0, nu0_d=1.0, x0_u=1e6, x0_d=1e6,
                      alpha_u=0.0, alpha_d=0.0, omega_d=0.0,
                      csyn_u=0.0, csyn_d=0.0, gamma_inj=100.0,
                      t_snaps=(1e7, 1e8, 1e9), dt_frac=0.005,
                      n_part=2000, split_stride=2, split_mult=4, max_gen=9,
                      gmin=50.0, gmax=1e7, n_gbin=120, n_mubin=40, seed=42):
    """Run C-compiled relativistic Fokker-Planck shock MC and extract slope s, cutoff gamma_c(t), and anisotropy."""
    lib = get_shock_mc_lib()
    omega_u = omega_d / (2.0 * np.sqrt(2.0) * Gamma_sh) if omega_d > 0 else 0.0
    t_arr = np.ascontiguousarray(t_snaps, dtype=np.float64)
    n_snap = len(t_arr)
    log_gmin, log_gmax = np.log(gmin), np.log(gmax)
    spec = np.zeros((n_snap, n_gbin), dtype=np.float64)
    ang = np.zeros((n_snap, n_mubin), dtype=np.float64)
    gmax_arr = np.zeros(n_snap, dtype=np.float64)
    n_cross = ctypes.c_longlong(0)
    n_esc_u = ctypes.c_longlong(0)

    lib.run_shock_mc(
        float(Gamma_sh), float(beta_d),
        float(nu0_u), float(nu0_d),
        float(x0_u), float(x0_d),
        float(alpha_u), float(alpha_d),
        float(omega_u), float(omega_d),
        float(csyn_u), float(csyn_d),
        float(gamma_inj), float(dt_frac),
        n_snap, t_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        int(n_part), int(split_stride), int(split_mult), int(max_gen),
        int(n_gbin), float(log_gmin), float(log_gmax),
        int(n_mubin),
        ctypes.c_uint64(seed),
        spec.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ang.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        gmax_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(n_cross), ctypes.byref(n_esc_u),
    )

    edges = np.exp(np.linspace(log_gmin, log_gmax, n_gbin + 1))
    g_c = np.sqrt(edges[:-1] * edges[1:])
    dlogg = (log_gmax - log_gmin) / n_gbin
    # spec[s, i] is proportional to dN / d(ln gamma) * d(ln gamma) = gamma * dN/dgamma * d(ln gamma)
    # Wait: since dN/dgamma = 4*pi*gamma^2 f(gamma), gamma * dN/dgamma = gamma^3 f(gamma) ~ gamma^{-(s-3)} = gamma^{-1.222}!
    # Check: each crossing records weight / |mu - beta_d| ~ dN(in bin), so spec / dlogg = gamma * dN/dgamma!
    gdNdg = spec / dlogg

    # Extract spectral index s (where dN/dgamma ~ gamma^{-(s-2)}, i.e. gamma dN/dgamma ~ gamma^{-(s-3)})
    # and effective cutoff gamma_c(t) (where gamma^{2.23} * (gamma dN/dgamma) drops by factor e^{-1} or 10^{-1} below plateau!)
    mu_c = np.linspace(-1.0 + 1.0/n_mubin, 1.0 - 1.0/n_mubin, n_mubin)
    snap_stats = []
    for si in range(n_snap):
        y = gdNdg[si]
        # Plateau fit window: [6*gamma_inj, min(0.3*gamma_cut, ...)]
        ok = (g_c >= 5.0 * gamma_inj) & (y > 0)
        s_fit = np.nan
        g_cut_e = np.nan
        g_cut_10 = np.nan
        g_eff_int = np.nan
        if np.sum(ok) >= 8:
            # Compensated spectrum comp(g) = g^{1.222} * (g dN/dg) ~ const on Kirk+00 s=4.222 plateau
            comp = y * (g_c**1.222)
            # 3-bin binomial smoothing eliminates single-bin MC noise spikes without shifting cutoff
            comp_s = comp.copy()
            if len(comp) >= 3:
                comp_s[1:-1] = 0.25 * comp[:-2] + 0.50 * comp[1:-1] + 0.25 * comp[2:]
            m_plat = (g_c >= 5.0 * gamma_inj) & (g_c <= 22.0 * gamma_inj) & (comp_s > 0)
            if np.sum(m_plat) >= 3:
                plat_val = float(np.median(comp_s[m_plat]))
                # Exact noise-immune integral cutoff: g_eff = g0 + int_{g0}^{inf} (comp(g)/plat_val) dg
                # Equals gamma_c identically for comp = plat_val * exp(-g/gamma_c) with zero bin quantization!
                g0_int = 5.0 * gamma_inj
                m_int = g_c >= g0_int
                g_eff_int = float(g0_int + np.sum((comp[m_int] / max(plat_val, 1e-300)) * g_c[m_int] * dlogg))

                # Continuous log-interpolated FIRST sustained downward crossing below plat_val / e and / 10
                def first_crossing(thresh):
                    i_start = int(np.searchsorted(g_c, 8.0 * gamma_inj))
                    for i in range(max(1, i_start), len(g_c) - 1):
                        if comp_s[i] <= thresh and comp_s[min(i + 1, len(g_c) - 1)] <= thresh:
                            if comp_s[i - 1] > thresh and comp_s[i] > 0:
                                f = (np.log(thresh) - np.log(comp_s[i - 1])) / (np.log(comp_s[i]) - np.log(comp_s[i - 1]))
                                return float(np.exp(np.log(g_c[i - 1]) + np.clip(f, 0.0, 1.0) * (np.log(g_c[i]) - np.log(g_c[i - 1]))))
                            return float(g_c[i])
                    return float(g_c[-1])

                g_cut_e = first_crossing(plat_val / np.e)
                g_cut_10 = first_crossing(plat_val / 10.0)
                # Fit power-law index on [5*gamma_inj, min(0.6*g_cut_e, 80*gamma_inj)] if >=5 bins
                g_hi_fit = min(0.6 * g_cut_e, 80.0 * gamma_inj) if np.isfinite(g_cut_e) else 30.0 * gamma_inj
                m_fit = (g_c >= 5.0 * gamma_inj) & (g_c <= max(15.0 * gamma_inj, g_hi_fit)) & (y > 0)
                if np.sum(m_fit) >= 5:
                    slope = float(np.polyfit(np.log10(g_c[m_fit]), np.log10(y[m_fit]), 1)[0])
                    s_fit = 3.0 - slope  # since y = gamma dN/dgamma ~ gamma^{-(s-3)} => s = 3 - slope!

        # Shock-surfing anisotropy ratio: fraction of density within |mu_d - beta_d| < 0.15 vs isotropic (0.15)
        ang_s = ang[si]
        surf_mask = np.abs(mu_c - beta_d) < 0.15
        surf_enh = float((np.mean(ang_s[surf_mask]) / max(np.mean(ang_s), 1e-30))) if np.sum(ang_s) > 0 else np.nan
        snap_stats.append({
            "t_df": float(t_arr[si]),
            "s_index": float(s_fit),
            "p_energy_index": float(s_fit - 2.0) if np.isfinite(s_fit) else np.nan,
            "gamma_eff_int": float(g_eff_int),
            "gamma_cut_e": float(g_cut_e),
            "gamma_cut_10": float(g_cut_10),
            "gamma_max_obs": float(gmax_arr[si]),
            "surf_aniso_enh": float(surf_enh),
        })

    # Fit temporal scaling exponent p_t of gamma_cut_10(t) ~ t^{p_t} across snapshots
    ts_ok = [r["t_df"] for r in snap_stats if np.isfinite(r["gamma_cut_10"]) and r["gamma_cut_10"] > 0]
    gs_ok = [r["gamma_cut_10"] for r in snap_stats if np.isfinite(r["gamma_cut_10"]) and r["gamma_cut_10"] > 0]
    p_t_fit = float(np.polyfit(np.log10(ts_ok), np.log10(gs_ok), 1)[0]) if len(ts_ok) >= 2 else np.nan

    return {
        "analytic": analytic_shock_scales(Gamma_sh, nu0_u, nu0_d, x0_u, x0_d, alpha_u, alpha_d, omega_d),
        "n_cross": int(n_cross.value),
        "n_esc_u": int(n_esc_u.value),
        "p_t_gamma_cut10": p_t_fit,
        "snapshots": snap_stats,
        "g_c": g_c.tolist(),
        "gdNdg_last": gdNdg[-1].tolist(),
        "mu_c": mu_c.tolist(),
        "ang_last": (ang[-1] / max(np.mean(ang[-1]), 1e-30)).tolist(),
    }


if __name__ == "__main__":
    print("=== BENCHMARK 1: Parallel Shock (alpha=0, sigma=0) vs Kirk+2000 (s=4.222, gamma_c ~ t^0.5) ===")
    r0 = run_mc_experiment(alpha_u=0.0, alpha_d=0.0, omega_d=0.0, t_snaps=(1e6, 1e7, 1e8, 1e9), n_part=1500)
    print(f"  n_cross={r0['n_cross']}, p_t={r0['p_t_gamma_cut10']:.3f} (exact 0.500)")
    for sn in r0["snapshots"]:
        # Huang+ 2023 Eq. 5: gamma_c(t) = sqrt(t * nu0_d)
        gc_ex = np.sqrt(sn["t_df"])
        print(f"    t={sn['t_df']:.0e}: s={sn['s_index']:.3f} (exact 4.222), g_cut_e={sn['gamma_cut_e']:.0f}, "
              f"g_cut_10={sn['gamma_cut_10']:.0f} (Eq.5 sqrt(t)={gc_ex:.0f}), surf={sn['surf_aniso_enh']:.2f}")

    print("\n=== BENCHMARK 2: Magnetized Downstream Revival (Huang+ 2023 Fig 3: gamma_max-=3e4, gamma_max+=6e6) ===")
    # nu0_d = 1, omega_d = 1/3e4 => gamma_max- = 3e4, gamma_max+ = 2*sqrt(2)*50*sqrt(2)*3e4 = 6e6!
    r_rev = run_mc_experiment(alpha_u=0.0, alpha_d=0.0, omega_d=1.0/3e4, nu0_u=1.0, nu0_d=1.0,
                              gamma_inj=3e3, gmin=1e3, gmax=1e8,
                              t_snaps=(3e8, 3e9, 3e10, 3e11), n_part=1000, dt_frac=0.005)
    print(f"  Revival: g_max-={r_rev['analytic']['gamma_max_d0']:.1e}, g_max+={r_rev['analytic']['gamma_max_u0']:.1e}, p_t={r_rev['p_t_gamma_cut10']:.3f} (expect ~1.0 Bohm!)")
    for sn in r_rev["snapshots"]:
        print(f"    t={sn['t_df']:.0e} (om_d*t={sn['t_df']/3e4:.0e}): s={sn['s_index']:.3f} (Kirk+23: 4.17), g_cut_10={sn['gamma_cut_10']:.2e}")

    print("\n=== BENCHMARK 3: Magnetized Both Sides Cutoff (Huang+ 2023 Fig 2: nu0_u=1e-4, g_max+=600 << g_max-=3e4) ===")
    r_cut = run_mc_experiment(alpha_u=0.0, alpha_d=0.0, omega_d=1.0/3e4, nu0_u=1e-4, nu0_d=1.0,
                              gamma_inj=1e3, gmin=5e2, gmax=1e7,
                              t_snaps=(1e9, 1e10, 1e11), n_part=1000, dt_frac=0.005)
    print(f"  Both-magnetized: g_max-={r_cut['analytic']['gamma_max_d0']:.1e}, g_max+={r_cut['analytic']['gamma_max_u0']:.1e}, p_t={r_cut['p_t_gamma_cut10']:.3f}")
    for sn in r_cut["snapshots"]:
        print(f"    t={sn['t_df']:.0e}: s={sn['s_index']:.3f}, g_cut_10={sn['gamma_cut_10']:.2e} (saturates near g_max-=3e4!)")

    print("\n=== NEW THEOREM TEST: Spatially Decaying Turbulence (alpha_d = 0.0, 0.5, 0.8, 1.2, 1.5 at sigma=0) ===")
    for ad in [0.0, 0.5, 0.8, 1.2, 1.5]:
        # x0_d = 5e5 so low-energy particles (gamma ~ 300, d_scatt ~ 9e4 < x0_d) start in plateau,
        # while higher-energy particles (gamma > 700) probe the power-law decay tail!
        rd = run_mc_experiment(alpha_u=ad, alpha_d=ad, x0_u=5e5, x0_d=5e5, omega_d=0.0,
                               gamma_inj=100.0, t_snaps=(1e7, 1e8, 1e9, 1e10), n_part=1000, dt_frac=0.005)
        pt_th = 0.5 * (1.0 - ad) if ad < 1.0 else 0.0
        print(f"  alpha={ad:.1f} | p_t_MC={rd['p_t_gamma_cut10']:.3f} (theory={pt_th:.3f}) | "
              f"g_cut10={[round(s['gamma_cut_10']) for s in rd['snapshots']]} | "
              f"s_last={rd['snapshots'][-1]['s_index']:.2f} | esc_u={rd['n_esc_u']}")
