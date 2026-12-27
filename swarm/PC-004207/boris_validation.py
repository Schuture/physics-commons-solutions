"""
3D Synthetic Critically Balanced + Intermittent MHD Turbulence Generator,
Virtual-Spacecraft Single-Track Curvature Bias Validator,
3D Boris vs 1D VFP Cross-Validator, and Convergence Suite for PC-004207.

Uses an inline C shared library (compiled with gcc -O3 -shared -fPIC) on 1 CPU core
for fast trilinear-interpolated 3D Boris pushing.
"""

import os
import ctypes
import subprocess
import numpy as np
from scipy.ndimage import gaussian_filter1d

BORIS_C_SRC = r"""
#include <math.h>
#include <stdlib.h>

static inline void interp_B(
    const double *B, int N, double inv_dx,
    double x, double y, double z,
    double *bx, double *by, double *bz
) {
    double gx = x * inv_dx;
    double gy = y * inv_dx;
    double gz = z * inv_dx;
    gx -= floor(gx / N) * N;
    gy -= floor(gy / N) * N;
    gz -= floor(gz / N) * N;
    int ix = (int)gx; if (ix >= N) ix = 0;
    int iy = (int)gy; if (iy >= N) iy = 0;
    int iz = (int)gz; if (iz >= N) iz = 0;
    int ix1 = (ix + 1) % N;
    int iy1 = (iy + 1) % N;
    int iz1 = (iz + 1) % N;
    double fx = gx - ix;
    double fy = gy - iy;
    double fz = gz - iz;
    double ox = 1.0 - fx, oy = 1.0 - fy, oz = 1.0 - fz;

    double w000 = ox*oy*oz, w001 = ox*oy*fz, w010 = ox*fy*oz, w011 = ox*fy*fz;
    double w100 = fx*oy*oz, w101 = fx*oy*fz, w110 = fx*fy*oz, w111 = fx*fy*fz;

    int N2 = N * N;
    const double *p000 = B + 3 * (ix  * N2 + iy  * N + iz );
    const double *p001 = B + 3 * (ix  * N2 + iy  * N + iz1);
    const double *p010 = B + 3 * (ix  * N2 + iy1 * N + iz );
    const double *p011 = B + 3 * (ix  * N2 + iy1 * N + iz1);
    const double *p100 = B + 3 * (ix1 * N2 + iy  * N + iz );
    const double *p101 = B + 3 * (ix1 * N2 + iy  * N + iz1);
    const double *p110 = B + 3 * (ix1 * N2 + iy1 * N + iz );
    const double *p111 = B + 3 * (ix1 * N2 + iy1 * N + iz1);

    *bx = w000*p000[0] + w001*p001[0] + w010*p010[0] + w011*p011[0]
        + w100*p100[0] + w101*p101[0] + w110*p110[0] + w111*p111[0];
    *by = w000*p000[1] + w001*p001[1] + w010*p010[1] + w011*p011[1]
        + w100*p100[1] + w101*p101[1] + w110*p110[1] + w111*p111[1];
    *bz = w000*p000[2] + w001*p001[2] + w010*p010[2] + w011*p011[2]
        + w100*p100[2] + w101*p101[2] + w110*p110[2] + w111*p111[2];
}

void push_boris_3d(
    const double *B, int N, double Lbox,
    int n_part, int n_steps, int n_diag, int diag_stride,
    double dt, double omega_g,
    const double *x0, const double *v0,
    double *msd_z, double *msd_s, double *msd_perp,
    const double *slope_w, double *slope_s_per_part,
    int *n_rev_mirror, int *n_rev_curv,
    double *rev_times_out, int max_revs, int *n_revs_total
) {
    double inv_dx = (double)N / Lbox;
    int rev_mir = 0;
    int rev_cur = 0;
    int rev_tot = 0;

    for (int d = 0; d < n_diag; d++) {
        msd_z[d] = 0.0;
        msd_s[d] = 0.0;
        msd_perp[d] = 0.0;
    }

    for (int p = 0; p < n_part; p++) {
        double x = x0[3*p + 0], y = x0[3*p + 1], z = x0[3*p + 2];
        double xi = x, yi = y, zi = z;
        double vx = v0[3*p + 0], vy = v0[3*p + 1], vz = v0[3*p + 2];
        double s_par = 0.0;

        double bx, by, bz;
        interp_B(B, N, inv_dx, x, y, z, &bx, &by, &bz);
        double bmag = sqrt(bx*bx + by*by + bz*bz) + 1e-30;
        double vmag = sqrt(vx*vx + vy*vy + vz*vz) + 1e-30;
        double mu_prev = (vx*bx + vy*by + vz*bz) / (vmag * bmag);
        double M_prev = (1.0 - mu_prev*mu_prev) / (2.0 * bmag);
        double t_last_rev = 0.0;
        double M_min_win = M_prev, M_max_win = M_prev;
        int diag_idx = 0;
        double slope_p = 0.0;

        for (int st = 1; st <= n_steps; st++) {
            x += 0.5 * vx * dt;
            y += 0.5 * vy * dt;
            z += 0.5 * vz * dt;

            interp_B(B, N, inv_dx, x, y, z, &bx, &by, &bz);
            double half_w_dt = 0.5 * omega_g * dt;
            double tx = half_w_dt * bx;
            double ty = half_w_dt * by;
            double tz = half_w_dt * bz;
            double t2 = tx*tx + ty*ty + tz*tz;
            double fac = 2.0 / (1.0 + t2);
            double sx = fac * tx, sy = fac * ty, sz = fac * tz;

            double vpx = vx + (vy * tz - vz * ty);
            double vpy = vy + (vz * tx - vx * tz);
            double vpz = vz + (vx * ty - vy * tx);

            vx = vx + (vpy * sz - vpz * sy);
            vy = vy + (vpz * sx - vpx * sz);
            vz = vz + (vpx * sy - vpy * sx);

            x += 0.5 * vx * dt;
            y += 0.5 * vy * dt;
            z += 0.5 * vz * dt;

            bmag = sqrt(bx*bx + by*by + bz*bz) + 1e-30;
            double mu = (vx*bx + vy*by + vz*bz) / (vmag * bmag);
            s_par += vmag * mu * dt;

            double M_cur = (1.0 - mu*mu) / (2.0 * bmag);
            if (M_cur < M_min_win) M_min_win = M_cur;
            if (M_cur > M_max_win) M_max_win = M_cur;

            if ((mu_prev > 0.0 && mu <= 0.0) || (mu_prev < 0.0 && mu >= 0.0)) {
                double t_now = st * dt;
                double tau = t_now - t_last_rev;
                if (t_last_rev > 0.0 && rev_tot < max_revs) {
                    rev_times_out[rev_tot] = tau;
                }
                if (t_last_rev > 0.0) {
                    double rM = M_max_win / (M_min_win + 1e-30);
                    if (rM < 1.5) rev_mir++;
                    else rev_cur++;
                    rev_tot++;
                }
                t_last_rev = t_now;
                M_min_win = M_cur;
                M_max_win = M_cur;
            }
            mu_prev = mu;

            if (st % diag_stride == 0 && diag_idx < n_diag) {
                double dx_ = x - xi, dy_ = y - yi, dz_ = z - zi;
                double s2_ = s_par * s_par;
                msd_z[diag_idx] += dz_ * dz_;
                msd_s[diag_idx] += s2_;
                msd_perp[diag_idx] += dx_*dx_ + dy_*dy_;
                slope_p += slope_w[diag_idx] * s2_;
                diag_idx++;
            }
        }
        slope_s_per_part[p] = slope_p;
    }

    for (int d = 0; d < n_diag; d++) {
        msd_z[d] /= n_part;
        msd_s[d] /= n_part;
        msd_perp[d] /= n_part;
    }
    *n_rev_mirror = rev_mir;
    *n_rev_curv = rev_cur;
    *n_revs_total = rev_tot;
}

void trace_field_lines_rk4(
    const double *B, int N, double Lbox,
    int n_lines, int n_pts, double ds,
    const double *x0,
    double *B_mag_out
) {
    double inv_dx = (double)N / Lbox;
    for (int l = 0; l < n_lines; l++) {
        double x = x0[3*l + 0], y = x0[3*l + 1], z = x0[3*l + 2];
        for (int i = 0; i < n_pts; i++) {
            double bx, by, bz;
            interp_B(B, N, inv_dx, x, y, z, &bx, &by, &bz);
            double bm = sqrt(bx*bx + by*by + bz*bz) + 1e-30;
            B_mag_out[l * n_pts + i] = bm;
            if (i == n_pts - 1) break;
            double k1x = bx / bm, k1y = by / bm, k1z = bz / bm;
            interp_B(B, N, inv_dx, x + 0.5*ds*k1x, y + 0.5*ds*k1y, z + 0.5*ds*k1z, &bx, &by, &bz);
            bm = sqrt(bx*bx + by*by + bz*bz) + 1e-30;
            double k2x = bx / bm, k2y = by / bm, k2z = bz / bm;
            interp_B(B, N, inv_dx, x + 0.5*ds*k2x, y + 0.5*ds*k2y, z + 0.5*ds*k2z, &bx, &by, &bz);
            bm = sqrt(bx*bx + by*by + bz*bz) + 1e-30;
            double k3x = bx / bm, k3y = by / bm, k3z = bz / bm;
            interp_B(B, N, inv_dx, x + ds*k3x, y + ds*k3y, z + ds*k3z, &bx, &by, &bz);
            bm = sqrt(bx*bx + by*by + bz*bz) + 1e-30;
            double k4x = bx / bm, k4y = by / bm, k4z = bz / bm;
            x += (ds / 6.0) * (k1x + 2.0*k2x + 2.0*k3x + k4x);
            y += (ds / 6.0) * (k1y + 2.0*k2y + 2.0*k3y + k4y);
            z += (ds / 6.0) * (k1z + 2.0*k2z + 2.0*k3z + k4z);
        }
    }
}
"""


def get_boris_lib(build_dir="./.tmp/PC-004207"):
    os.makedirs(build_dir, exist_ok=True)
    c_path = os.path.join(build_dir, "boris_core_v3.c")
    so_path = os.path.join(build_dir, "libboris_core_v3.so")
    if not os.path.exists(so_path):
        with open(c_path, "w") as f:
            f.write(BORIS_C_SRC)
        subprocess.run(
            ["gcc", "-O3", "-shared", "-fPIC", "-o", so_path, c_path, "-lm"],
            check=True
        )
    lib = ctypes.CDLL(so_path)
    lib.push_boris_3d.argtypes = [
        ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.c_double,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.POINTER(ctypes.c_int),
    ]
    lib.trace_field_lines_rk4.argtypes = [
        ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.c_double,
        ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    return lib


def generate_gs95_3d_field(N=128, Lbox=2.0 * np.pi, dB_over_B0=0.5, k0_int=2.0,
                           pseudo_frac=0.25, intermittent_bends=0.0, bend_mode="replace",
                           n_bends=48, bend_width_frac=0.020, seed=42):
    """
    Generate an EXACTLY divergence-free (div B = 0 to machine precision) 3D periodic
    magnetic field on an N^3 grid:
        B(x) = B0 z_hat + dB_GS95(x) + dB_bends(x).
    bend_mode:
      - "replace": total rms |dB|/B0 = dB_over_B0, with fraction intermittent_bends in localized curl(A) bends.
      - "additive": ambient GS95 has rms |dB_GS|/B0 = dB_over_B0 (FIXED mirroring background),
                    and localized curl(A) sharp bends of rms |dB_bend|/B0 = intermittent_bends are added on top!
    """
    rng = np.random.default_rng(seed)
    dk = 2.0 * np.pi / Lbox
    kx = np.fft.fftfreq(N, d=Lbox / N) * 2.0 * np.pi
    ky = kx.copy()
    kz = np.fft.rfftfreq(N, d=Lbox / N) * 2.0 * np.pi
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")
    Kperp = np.sqrt(KX**2 + KY**2)
    Kmag = np.sqrt(Kperp**2 + KZ**2)

    k0 = k0_int * dk
    k_nyq = (N // 3) * dk

    k_cb = (np.maximum(Kperp, k0)**(2.0 / 3.0)) * (k0**(1.0 / 3.0))
    mask = (Kperp >= k0) & (Kperp <= k_nyq) & (np.abs(KZ) <= k_cb) & (Kmag > 0)

    amp = np.zeros_like(Kperp)
    amp[mask] = Kperp[mask]**(-5.0 / 3.0)

    kp_safe = np.maximum(Kperp, 1e-30)
    km_safe = np.maximum(Kmag, 1e-30)
    es_x = KY / kp_safe
    es_y = -KX / kp_safe
    es_z = np.zeros_like(KX)

    ep_x = (KX * KZ) / (kp_safe * km_safe)
    ep_y = (KY * KZ) / (kp_safe * km_safe)
    ep_z = -(Kperp**2) / (kp_safe * km_safe)

    phi_s = (rng.standard_normal(KX.shape) + 1j * rng.standard_normal(KX.shape)) * amp * np.sqrt(1.0 - pseudo_frac)
    phi_p = (rng.standard_normal(KX.shape) + 1j * rng.standard_normal(KX.shape)) * amp * np.sqrt(pseudo_frac)

    Bx_k = phi_s * es_x + phi_p * ep_x
    By_k = phi_s * es_y + phi_p * ep_y
    Bz_k = phi_s * es_z + phi_p * ep_z
    Bx_k[0, 0, 0] = 0.0
    By_k[0, 0, 0] = 0.0
    Bz_k[0, 0, 0] = 0.0

    Bx = np.fft.irfftn(Bx_k, s=(N, N, N), axes=(0, 1, 2))
    By = np.fft.irfftn(By_k, s=(N, N, N), axes=(0, 1, 2))
    Bz = np.fft.irfftn(Bz_k, s=(N, N, N), axes=(0, 1, 2))

    rms_gs = np.sqrt(np.mean(Bx**2 + By**2 + Bz**2))
    if bend_mode == "replace":
        target_gs = dB_over_B0 * np.sqrt(max(0.0, 1.0 - intermittent_bends))
        target_b = dB_over_B0 * np.sqrt(max(0.0, intermittent_bends))
    else:
        target_gs = dB_over_B0
        target_b = intermittent_bends

    scale_gs = target_gs / max(rms_gs, 1e-30)
    Bx *= scale_gs
    By *= scale_gs
    Bz *= scale_gs

    if target_b > 0.0:
        coords = np.linspace(0.0, Lbox, N, endpoint=False)
        X, Y, Z = np.meshgrid(coords, coords, coords, indexing="ij")
        Ax = np.zeros((N, N, N))
        Ay = np.zeros((N, N, N))
        Az = np.zeros((N, N, N))
        for _ in range(n_bends):
            xc, yc, zc = rng.uniform(0.0, Lbox, 3)
            dx_ = (X - xc + 0.5 * Lbox) % Lbox - 0.5 * Lbox
            dy_ = (Y - yc + 0.5 * Lbox) % Lbox - 0.5 * Lbox
            dz_ = (Z - zc + 0.5 * Lbox) % Lbox - 0.5 * Lbox
            w_perp = bend_width_frac * Lbox * (0.8 + 1.0 * rng.random())
            w_par = w_perp * (1.2 + 1.2 * rng.random())
            env = np.exp(-0.5 * ((dx_**2 + dy_**2) / (w_perp**2) + (dz_**2) / (w_par**2)))
            sgn = rng.choice([-1.0, 1.0])
            dir_vec = rng.standard_normal(3)
            dir_vec /= np.linalg.norm(dir_vec)
            Ax += sgn * dir_vec[0] * env * w_perp
            Ay += sgn * dir_vec[1] * env * w_perp
            Az += sgn * dir_vec[2] * env * w_perp
        Ax_k = np.fft.rfftn(Ax, axes=(0, 1, 2))
        Ay_k = np.fft.rfftn(Ay, axes=(0, 1, 2))
        Az_k = np.fft.rfftn(Az, axes=(0, 1, 2))
        Bb_x = np.fft.irfftn(1j * (KY * Az_k - KZ * Ay_k), s=(N, N, N), axes=(0, 1, 2))
        Bb_y = np.fft.irfftn(1j * (KZ * Ax_k - KX * Az_k), s=(N, N, N), axes=(0, 1, 2))
        Bb_z = np.fft.irfftn(1j * (KX * Ay_k - KY * Ax_k), s=(N, N, N), axes=(0, 1, 2))
        rms_b = np.sqrt(np.mean(Bb_x**2 + Bb_y**2 + Bb_z**2))
        scale_b = target_b / max(rms_b, 1e-30)
        Bx += Bb_x * scale_b
        By += Bb_y * scale_b
        Bz += Bb_z * scale_b

    Bz += 1.0
    B_grid = np.ascontiguousarray(np.stack([Bx, By, Bz], axis=-1), dtype=np.float64)

    B_k = [np.fft.rfftn(B_grid[:, :, :, i], axes=(0, 1, 2)) for i in range(3)]
    divB = np.fft.irfftn(1j * (KX * B_k[0] + KY * B_k[1] + KZ * B_k[2]), s=(N, N, N), axes=(0, 1, 2))
    div_rms = float(np.sqrt(np.mean(divB**2)))
    L0 = Lbox / (2.0 * np.pi * k0_int)
    return B_grid, Lbox, L0, div_rms


def compute_exact_3d_curvature_stats(B_grid, Lbox, L0, scales_ratio):
    """Exact 3D Gaussian-coarse-grained curvature kappa_hat_l^{3D} * l statistics."""
    N = B_grid.shape[0]
    dx = Lbox / N
    kx = np.fft.fftfreq(N, d=dx) * 2.0 * np.pi
    ky = kx.copy()
    kz = np.fft.rfftfreq(N, d=dx) * 2.0 * np.pi
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")
    K2 = KX**2 + KY**2 + KZ**2

    B_rms = float(np.sqrt(np.mean(np.sum(B_grid**2, axis=-1))))
    B_k = [np.fft.rfftn(B_grid[:, :, :, c], axes=(0, 1, 2)) for c in range(3)]

    out = {}
    for lr in scales_ratio:
        l_cm = lr * L0
        G_k = np.exp(-0.5 * K2 * (l_cm**2))
        Bl = np.stack([np.fft.irfftn(B_k[c] * G_k, s=(N, N, N), axes=(0, 1, 2)) for c in range(3)], axis=-1)
        Bl_mag = np.linalg.norm(Bl, axis=-1)
        b_hat = Bl / np.maximum(Bl_mag[:, :, :, None], 1e-12)
        kappas_3d_vec = np.zeros_like(Bl)
        for c in range(3):
            bc_k = np.fft.rfftn(b_hat[:, :, :, c], axes=(0, 1, 2))
            db_dx = np.fft.irfftn(1j * KX * bc_k, s=(N, N, N), axes=(0, 1, 2))
            db_dy = np.fft.irfftn(1j * KY * bc_k, s=(N, N, N), axes=(0, 1, 2))
            db_dz = np.fft.irfftn(1j * KZ * bc_k, s=(N, N, N), axes=(0, 1, 2))
            kappas_3d_vec[:, :, :, c] = (
                b_hat[:, :, :, 0] * db_dx + b_hat[:, :, :, 1] * db_dy + b_hat[:, :, :, 2] * db_dz
            )
        k_3d = np.linalg.norm(kappas_3d_vec, axis=-1)
        kh_3d_l = (k_3d * (B_rms / np.maximum(Bl_mag, 1e-12)) * l_cm).ravel()
        Bm_k = np.fft.rfftn(Bl_mag, axes=(0, 1, 2))
        m_3d = (
            b_hat[:, :, :, 0] * np.fft.irfftn(1j * KX * Bm_k, s=(N, N, N), axes=(0, 1, 2)) +
            b_hat[:, :, :, 1] * np.fft.irfftn(1j * KY * Bm_k, s=(N, N, N), axes=(0, 1, 2)) +
            b_hat[:, :, :, 2] * np.fft.irfftn(1j * KZ * Bm_k, s=(N, N, N), axes=(0, 1, 2))
        ) / np.maximum(Bl_mag, 1e-12)
        out[lr] = {
            "median": float(np.median(kh_3d_l)),
            "p90": float(np.percentile(kh_3d_l, 90)),
            "Pgt05": float(np.mean(kh_3d_l > 0.5)),
            "Pgt1": float(np.mean(kh_3d_l > 1.0)),
            "Pbirm_b1": float(np.mean(0.5 * np.exp(-2.0 / np.maximum(kh_3d_l, 1e-12)))),
            "Pbirm_b05": float(np.mean(0.5 * np.exp(-1.0 / np.maximum(kh_3d_l, 1e-12)))),
            "m_3d_rms": float(np.sqrt(np.mean((m_3d * l_cm)**2))),
        }
    return out


def validate_single_spacecraft_curvature_bias(N=128, dB_over_B0=0.5, intermittent_bends=0.25,
                                              n_tracks=120, angles_deg=None, seed=42):
    """
    Virtual-spacecraft fly-through validation on a 3D divergence-free GS95 + intermittent-bend field
    using n_tracks independent random tracks across theta_VB in [0, 90] deg.
    """
    B_grid, Lbox, L0, div_rms = generate_gs95_3d_field(
        N=N, dB_over_B0=dB_over_B0, pseudo_frac=0.25,
        intermittent_bends=intermittent_bends, bend_mode="additive",
        n_bends=48, bend_width_frac=0.022, seed=seed
    )
    dx = Lbox / N
    B_rms = float(np.sqrt(np.mean(np.sum(B_grid**2, axis=-1))))

    scales_ratio = [0.12, 0.25, 0.50]
    if angles_deg is None:
        angles_deg = [0.0, 10.0, 15.0, 20.0, 30.0, 45.0, 60.0, 75.0, 90.0]
    stats_3d = compute_exact_3d_curvature_stats(B_grid, Lbox, L0, scales_ratio)

    rng = np.random.default_rng(seed + 100)
    ds = 0.5 * dx
    n_pts = int(round(2.5 * Lbox / ds))
    s_pts = np.arange(n_pts) * ds
    starts = rng.uniform(0.0, Lbox, size=(n_tracks, 3))
    phis = rng.uniform(0.0, 2.0 * np.pi, size=n_tracks)

    def sample_B_track(x, y, z):
        gx = (x / dx) % N
        gy = (y / dx) % N
        gz = (z / dx) % N
        ix = np.floor(gx).astype(int) % N
        iy = np.floor(gy).astype(int) % N
        iz = np.floor(gz).astype(int) % N
        ix1 = (ix + 1) % N
        iy1 = (iy + 1) % N
        iz1 = (iz + 1) % N
        fx = (gx - ix)[:, None]
        fy = (gy - iy)[:, None]
        fz = (gz - iz)[:, None]
        ox, oy, oz = 1.0 - fx, 1.0 - fy, 1.0 - fz
        return (
            ox*oy*oz * B_grid[ix, iy, iz] + ox*oy*fz * B_grid[ix, iy, iz1] +
            ox*fy*oz * B_grid[ix, iy1, iz] + ox*fy*fz * B_grid[ix, iy1, iz1] +
            fx*oy*oz * B_grid[ix1, iy, iz] + fx*oy*fz * B_grid[ix1, iy, iz1] +
            fx*fy*oz * B_grid[ix1, iy1, iz] + fx*fy*fz * B_grid[ix1, iy1, iz1]
        )

    results = {"N": N, "n_tracks": n_tracks, "dB_over_B0": dB_over_B0,
               "intermittent_bends": intermittent_bends, "divB_rms": div_rms, "scales": {}}

    # Pre-allocate per-(scale, angle) accumulators so each track is trilinearly sampled ONCE!
    accum = {
        lr: {
            th_deg: {k: np.zeros(n_tracks) for k in ("med", "p1", "pb1", "pb05", "mrms")}
            for th_deg in angles_deg
        }
        for lr in scales_ratio
    }
    sigma_map = {lr: (lr * L0) / ds for lr in scales_ratio}
    pad_map = {lr: int(min(n_pts // 5, max(5, round(3 * sigma_map[lr])))) for lr in scales_ratio}

    for th_deg in angles_deg:
        th = np.deg2rad(th_deg)
        sin_th, cos_th = np.sin(th), np.cos(th)
        for tr in range(n_tracks):
            vx_t = sin_th * np.cos(phis[tr])
            vy_t = sin_th * np.sin(phis[tr])
            vz_t = cos_th
            Bt = sample_B_track(starts[tr, 0] + vx_t * s_pts,
                                starts[tr, 1] + vy_t * s_pts,
                                starts[tr, 2] + vz_t * s_pts)
            for lr in scales_ratio:
                l_cm = lr * L0
                sig = sigma_map[lr]
                pad = pad_map[lr]
                Bt_l = np.column_stack([gaussian_filter1d(Bt[:, c], sigma=sig, mode="nearest") for c in range(3)])
                Bt_mag = np.linalg.norm(Bt_l, axis=1)
                bt_hat = Bt_l / np.maximum(Bt_mag[:, None], 1e-12)
                db_ds = np.gradient(bt_hat, ds, axis=0)
                k_sc = np.linalg.norm(db_ds, axis=1)
                kh_sc = (k_sc * (B_rms / np.maximum(Bt_mag, 1e-12)) * l_cm)[pad:n_pts - pad]
                m_sc = (np.gradient(Bt_mag, ds) / np.maximum(Bt_mag, 1e-12) * l_cm)[pad:n_pts - pad]
                d_a = accum[lr][th_deg]
                d_a["med"][tr] = np.median(kh_sc)
                d_a["p1"][tr] = np.mean(kh_sc > 1.0)
                d_a["pb1"][tr] = np.mean(0.5 * np.exp(-2.0 / np.maximum(kh_sc, 1e-12)))
                d_a["pb05"][tr] = np.mean(0.5 * np.exp(-1.0 / np.maximum(kh_sc, 1e-12)))
                d_a["mrms"][tr] = np.sqrt(np.mean(m_sc**2))

    for lr in scales_ratio:
        s3 = stats_3d[lr]
        angle_stats = {}
        for th_deg in angles_deg:
            d_a = accum[lr][th_deg]
            angle_stats[f"{int(th_deg)}"] = {
                "med_ratio_sc_over_3d": float(np.mean(d_a["med"]) / max(s3["median"], 1e-30)),
                "Pgt1_ratio": float(np.mean(d_a["p1"]) / max(s3["Pgt1"], 1e-12)),
                "Pgt1_ratio_se": float((np.std(d_a["p1"]) / np.sqrt(n_tracks)) / max(s3["Pgt1"], 1e-12)),
                "Pbirm_b1_ratio": float(np.mean(d_a["pb1"]) / max(s3["Pbirm_b1"], 1e-12)),
                "Pbirm_b1_ratio_se": float((np.std(d_a["pb1"]) / np.sqrt(n_tracks)) / max(s3["Pbirm_b1"], 1e-12)),
                "Pbirm_b05_ratio": float(np.mean(d_a["pb05"]) / max(s3["Pbirm_b05"], 1e-12)),
                "mirror_grad_rms_ratio": float(np.mean(d_a["mrms"]) / max(s3["m_3d_rms"], 1e-30)),
            }

        results["scales"][f"{lr:.2f}"] = {
            "l_over_L0": lr,
            "true_3d": s3,
            "angles": angle_stats,
        }
    return results


def run_boris_experiment(B_grid, Lbox, L0, rg_over_L0, n_part=2000, dt_omega=0.02,
                         n_gyro=800, seed=7):
    """Push n_part isotropic test particles through periodic 3D B_grid using compiled C Boris pusher."""
    lib = get_boris_lib()
    N = B_grid.shape[0]
    B_rms = float(np.sqrt(np.mean(np.sum(B_grid**2, axis=-1))))
    rg = rg_over_L0 * L0
    omega_g = 1.0 / (B_rms * rg)
    T_g = 2.0 * np.pi / (omega_g * B_rms)
    dt = dt_omega / (omega_g * B_rms)
    n_steps = int(round(n_gyro * T_g / dt))
    n_diag = 40
    diag_stride = max(1, n_steps // n_diag)
    n_steps = n_diag * diag_stride

    rng = np.random.default_rng(seed)
    x0 = np.ascontiguousarray(rng.uniform(0.0, Lbox, size=(n_part, 3)), dtype=np.float64)
    mu0 = rng.uniform(-1.0, 1.0, size=n_part)
    phi0 = rng.uniform(0.0, 2.0 * np.pi, size=n_part)
    s0 = np.sqrt(1.0 - mu0**2)
    v0 = np.ascontiguousarray(np.column_stack([s0 * np.cos(phi0), s0 * np.sin(phi0), mu0]), dtype=np.float64)

    t_diag = np.arange(1, n_diag + 1) * diag_stride * dt
    sl = slice(int(0.65 * n_diag), n_diag)
    t_sl = t_diag[sl]
    t_bar = float(np.mean(t_sl))
    slope_w = np.zeros(n_diag, dtype=np.float64)
    slope_w[sl] = (t_sl - t_bar) / float(np.sum((t_sl - t_bar)**2))

    msd_z = np.zeros(n_diag, dtype=np.float64)
    msd_s = np.zeros(n_diag, dtype=np.float64)
    msd_perp = np.zeros(n_diag, dtype=np.float64)
    slope_s_per_part = np.zeros(n_part, dtype=np.float64)
    n_rev_m = ctypes.c_int(0)
    n_rev_c = ctypes.c_int(0)
    n_rev_t = ctypes.c_int(0)
    max_revs = 200000
    rev_times = np.zeros(max_revs, dtype=np.float64)

    lib.push_boris_3d(
        B_grid.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        N, Lbox, n_part, n_steps, n_diag, diag_stride, dt, omega_g,
        x0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        v0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        msd_z.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        msd_s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        msd_perp.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        slope_w.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        slope_s_per_part.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(n_rev_m), ctypes.byref(n_rev_c),
        rev_times.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        max_revs, ctypes.byref(n_rev_t),
    )

    Dz = msd_z / (2.0 * t_diag)
    Dperp = msd_perp / (4.0 * t_diag)
    Dz_slope = 0.5 * float(np.polyfit(t_diag[sl], msd_z[sl], 1)[0])
    Ds_slope = 0.5 * float(np.polyfit(t_diag[sl], msd_s[sl], 1)[0])
    lam_z_over_L0 = 3.0 * Dz_slope / L0
    lam_s_over_L0 = 3.0 * Ds_slope / L0
    # Exact unbiased MC standard error of the fitted linear slope Ds_slope from per-particle OLS slopes
    Ds_slope_se = 0.5 * float(np.std(slope_s_per_part, ddof=1) / np.sqrt(n_part))
    mc_rel_se = float(Ds_slope_se / max(abs(Ds_slope), 1e-30))

    rev_tot = max(1, n_rev_m.value + n_rev_c.value)
    return {
        "rg_over_L0": rg_over_L0,
        "N": N,
        "n_part": n_part,
        "dt_omega": dt_omega,
        "t_end_over_L0": float(t_diag[-1] / L0),
        "lam_z_over_L0": float(lam_z_over_L0),
        "lam_s_over_L0": float(lam_s_over_L0),
        "mc_rel_se": mc_rel_se,
        "Dperp_over_Dz": float(Dperp[-1] / max(Dz[-1], 1e-30)),
        "frac_mirror_rev": float(n_rev_m.value / rev_tot),
        "frac_curv_rev": float(n_rev_c.value / rev_tot),
        "n_revs": int(n_rev_t.value),
    }


def cross_check_vfp_against_boris(B_grid, Lbox, L0, rg_over_L0, seed=123):
    """
    Direct apples-to-apples cross-validation of 1D VFP (mirroring + 3D curvature scattering)
    against full 3D Boris test particles in the EXACT SAME 3D magnetic field B_grid!
    Traces 12 true magnetic field lines via RK4, extracts B(s) along each line (length 12*L0),
    computes exact 3D coarse-grained curvature exceedance P(kappa_hat_l * l) at l = r_g,
    and runs solve_vfp_1d on each field line.
    """
    from vfp_mirror_curv import solve_vfp_1d
    lib = get_boris_lib()
    N = B_grid.shape[0]
    n_lines = 12
    L_line = 20.0 * L0
    n_pts = 257
    ds = L_line / (n_pts - 1)
    rng = np.random.default_rng(seed)
    x0 = np.ascontiguousarray(rng.uniform(0.0, Lbox, size=(n_lines, 3)), dtype=np.float64)
    B_lines = np.zeros((n_lines, n_pts), dtype=np.float64)
    lib.trace_field_lines_rk4(
        B_grid.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        N, Lbox, n_lines, n_pts, ds,
        x0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        B_lines.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    c3 = compute_exact_3d_curvature_stats(B_grid, Lbox, L0, [rg_over_L0])[rg_over_L0]
    rg = rg_over_L0 * L0
    s_edges = np.linspace(0.0, L_line, n_pts)
    v = 1.0

    res_out = {}
    for label, P_eff in [
        ("birm_b1", c3["Pbirm_b1"]),
        ("birm_b05", c3["Pbirm_b05"]),
        ("step_gt1", c3["Pgt1"]),
    ]:
        # Pitch-angle diffusion D_mumu = 0.5 * (v / lam_s) * (1 - mu^2)
        lam_s_curv = rg / max(P_eff, 1e-12)
        nu_curv = v / lam_s_curv
        D_fn = lambda sc, mf, nu=nu_curv: np.broadcast_to((0.5 * nu * (1.0 - mf**2))[None, :], (len(sc), len(mf)))
        lams = []
        for l in range(n_lines):
            sol = solve_vfp_1d(s_edges, B_lines[l], D_fn, v, n_mu=96)
            lams.append(sol["lambda_fluxtube"] / L0)
        res_out[label] = {
            "P_eff_3d": float(P_eff),
            "lam_curv_only_over_L0": float(lam_s_curv / L0),
            "lam_vfp_mean_over_L0": float(np.mean(lams)),
            "lam_vfp_std_over_L0": float(np.std(lams)),
        }
    return res_out


if __name__ == "__main__":
    print("=== 1. Virtual-Spacecraft Curvature Bias Calibration (N=128, n_tracks=160) ===")
    bias = validate_single_spacecraft_curvature_bias(N=128, dB_over_B0=0.5, intermittent_bends=0.25, n_tracks=160)
    print(f"  div(B)_rms = {bias['divB_rms']:.2e}")
    for sk, sv in bias["scales"].items():
        s3 = sv["true_3d"]
        print(f"  Scale l/L0={sk} (3D: P(>1)={s3['Pgt1']:.3e}, Pbirm1={s3['Pbirm_b1']:.3e}, Pbirm05={s3['Pbirm_b05']:.3e}):")
        for ang in ["0", "15", "30", "45", "60", "90"]:
            a = sv["angles"][ang]
            print(f"    th={ang:>2s} deg: med={a['med_ratio_sc_over_3d']:.2f} | P(>1)={a['Pgt1_ratio']:.2f}+-{a['Pgt1_ratio_se']:.2f} | "
                  f"Pbirm1={a['Pbirm_b1_ratio']:.2f}+-{a['Pbirm_b1_ratio_se']:.2f} | m_grad={a['mirror_grad_rms_ratio']:.2f}")

    print("\n=== 2. Controlled Additive Sharp-Bend Test & 3D Boris vs 1D VFP Cross-Check (N=128) ===")
    B_gs, Lbox, L0, _ = generate_gs95_3d_field(N=128, dB_over_B0=0.5, pseudo_frac=0.25, intermittent_bends=0.0, bend_mode="additive", seed=42)
    B_add, _, _, _ = generate_gs95_3d_field(N=128, dB_over_B0=0.5, pseudo_frac=0.25, intermittent_bends=0.30, bend_mode="additive", n_bends=64, bend_width_frac=0.018, seed=42)
    for rg_r in [0.08, 0.15, 0.25]:
        r_gs = run_boris_experiment(B_gs, Lbox, L0, rg_r, n_part=1500, dt_omega=0.02, n_gyro=700)
        r_ad = run_boris_experiment(B_add, Lbox, L0, rg_r, n_part=1500, dt_omega=0.02, n_gyro=700)
        vfp_ad = cross_check_vfp_against_boris(B_add, Lbox, L0, rg_r)
        print(f"  r_g/L0={rg_r:.2f} | Pure GS95: lam_s/L0={r_gs['lam_s_over_L0']:5.2f} (mir={r_gs['frac_mirror_rev']:.2f}) "
              f"| +Bends: lam_s/L0={r_ad['lam_s_over_L0']:5.2f} (+-{r_ad['mc_rel_se']*100:.1f}%, curv={r_ad['frac_curv_rev']:.2f}) "
              f"| VFP[b1,b05,step]=[{vfp_ad['birm_b1']['lam_vfp_mean_over_L0']:.1f}, {vfp_ad['birm_b05']['lam_vfp_mean_over_L0']:.1f}, {vfp_ad['step_gt1']['lam_vfp_mean_over_L0']:.1f}]")
