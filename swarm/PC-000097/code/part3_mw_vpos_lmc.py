"""
Part 3 of PC-000097: Updated LVDB v1.1.3 Full 6D Milky Way VPOS Audit
Conditioned on the 10-Galaxy LMC Group + Analytic Static vs. Coupled Live MW+LMC
Backward Orbit Threshold Sensitivity & Per-Draw Observational Scatter.

Uses LVDB v1.1.3 (55 confirmed 6D MW dwarfs within 350 kpc, classical-11, bright-14,
faint-41, and NonLMC_core N=45 / NonLMC_ext N=41) and a self-contained coupled
live MW+LMC+dynamical-friction RK4 backward integrator.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")

import json
import time
import numpy as np
import pandas as pd
from numba import njit

from plane_metrics import (
    G_10, KMS_TO_KPC_GYR, icrs_to_gc_6d, gc_to_galactic_lb,
    plane_fit_toi, orbital_poles, pole_dispersion,
)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(os.path.dirname(SCRIPT_DIR), "data")
RES_DIR = os.path.join(os.path.dirname(SCRIPT_DIR), "results")
os.makedirs(RES_DIR, exist_ok=True)

CLASSICAL_11 = [
    "carina_1", "draco_1", "fornax_1", "leo_1", "leo_2",
    "lmc", "sculptor_1", "sextans_1", "smc", "ursa_minor_1", "sagittarius_1",
]
# Dynamically confirmed 10-galaxy LMC-core group (consistent across M08_L15..M13_L20 & 2606.13787)
LMC_CORE_10 = [
    "lmc", "smc", "carina_2", "carina_3", "hydrus_1",
    "pictor_2", "phoenix_2", "horologium_1", "reticulum_2", "delve_2",
]
LMC_EXT_14 = LMC_CORE_10 + ["tucana_4", "grus_2", "tucana_5", "reticulum_3"]


# =============================================================================
# COUPLED LIVE MW + LMC + DYNAMICAL FRICTION BACKWARD INTEGRATOR (Inertial Frame)
# =============================================================================

@njit(fastmath=False)
def mw_accel_inertial(dx, dy, dz, M_nfw_10, rs, c_nfw, Md_10, ad, bd, Mb_10, ab, q_halo=1.0):
    R2 = dx * dx + dy * dy
    # Flattened NFW ellipsoidal radius m = sqrt(R^2 + (z/q_halo)^2) -> exact gradient of Phi_NFW(m)!
    inv_q2 = 1.0 / (q_halo * q_halo)
    m2 = R2 + dz * dz * inv_q2
    m = np.sqrt(m2 + 1e-12)
    r2 = R2 + dz * dz
    r = np.sqrt(r2 + 1e-12)
    fc = np.log(1.0 + c_nfw) - c_nfw / (1.0 + c_nfw)
    Ms = M_nfw_10 / fc
    u = m / rs
    m_h = Ms * (np.log(1.0 + u) - u / (1.0 + u))
    fh = -G_10 * m_h / (m2 * m + 1e-12)
    fb = -G_10 * Mb_10 / (r * (r + ab) * (r + ab))
    zb = np.sqrt(dz * dz + bd * bd)
    azb = ad + zb
    fd = -G_10 * Md_10 / (R2 + azb * azb)**1.5
    return (fh + fb + fd) * dx, (fh + fb + fd) * dy, (fh * inv_q2 + fb + fd * (azb / zb)) * dz


@njit(fastmath=False)
def lmc_accel_hernquist(dx, dy, dz, M_lmc_10, a_lmc):
    r = np.sqrt(dx * dx + dy * dy + dz * dz + 1e-12)
    f = -G_10 * M_lmc_10 / (r * (r + a_lmc) * (r + a_lmc))
    return f * dx, f * dy, f * dz


@njit(fastmath=False)
def df_accel_lmc(rx, ry, rz, vx, vy, vz, M_nfw_10, rs, c_nfw, M_lmc_10, a_lmc):
    """Chandrasekhar dynamical friction on LMC in MW NFW halo (Hashimoto+03 lnLambda)."""
    r = np.sqrt(rx * rx + ry * ry + rz * rz + 1e-12)
    v = np.sqrt(vx * vx + vy * vy + vz * vz + 1e-12)
    fc = np.log(1.0 + c_nfw) - c_nfw / (1.0 + c_nfw)
    Ms = M_nfw_10 / fc
    u = r / rs
    rho = (Ms / (4.0 * np.pi * rs**3)) / (u * (1.0 + u)**2)
    # Zentner & Bullock (2003) NFW 1D velocity dispersion approximation
    vmax = np.sqrt(0.216216595 * G_10 * Ms / rs)
    sig = vmax * (1.4393 * u**0.354) / (1.0 + 1.1756 * u**0.725)
    X = v / (np.sqrt(2.0) * max(sig, 1.0))
    # erf approximation accurate to <1e-7
    t_e = 1.0 / (1.0 + 0.3275911 * X)
    erf_X = 1.0 - (((((1.061405429 * t_e - 1.453152027) * t_e + 1.421413741) * t_e
                     - 0.284496736) * t_e + 0.254829592) * t_e) * np.exp(-X * X)
    fac = erf_X - (2.0 * X / np.sqrt(np.pi)) * np.exp(-X * X)
    lnL = np.log(r / (1.6 * a_lmc))
    if lnL <= 0.0:
        return 0.0, 0.0, 0.0
    pref = -4.0 * np.pi * (G_10**2) * M_lmc_10 * rho * lnL * fac / (v**3)
    return pref * vx, pref * vy, pref * vz


@njit(fastmath=False)
def integrate_mw_lmc_backward(pos_sats, vel_sats, pos_lmc0, vel_lmc0,
                              t_eval_lb, dt_gyr,
                              M_nfw_10, rs, c_nfw, Md_10, ad, bd, Mb_10, ab,
                              M_lmc_10, a_lmc, live_lmc, q_halo=1.0, idx_lmc=-1):
    """
    Backward RK4 integration of MW center, LMC (if live_lmc=True), and N test-particle satellites.
    Returns host-centered pos_out (n_eval, N, 3), vel_out (n_eval, N, 3), lmc_dist (n_eval,).
    """
    n_eval = len(t_eval_lb)
    N = pos_sats.shape[0]
    pos_out = np.empty((n_eval, N, 3))
    vel_out = np.empty((n_eval, N, 3))
    lmc_d = np.empty(n_eval)
    conv = KMS_TO_KPC_GYR

    # Inertial state of MW (starts at 0,0) and LMC
    x_mw = 0.0; y_mw = 0.0; z_mw = 0.0
    vx_mw = 0.0; vy_mw = 0.0; vz_mw = 0.0
    x_l = pos_lmc0[0]; y_l = pos_lmc0[1]; z_l = pos_lmc0[2]
    vx_l = vel_lmc0[0]; vy_l = vel_lmc0[1]; vz_l = vel_lmc0[2]

    xs = pos_sats[:, 0].copy(); ys = pos_sats[:, 1].copy(); zs = pos_sats[:, 2].copy()
    vxs = vel_sats[:, 0].copy(); vys = vel_sats[:, 1].copy(); vzs = vel_sats[:, 2].copy()

    pos_out[0] = pos_sats; vel_out[0] = vel_sats
    lmc_d[0] = np.sqrt(x_l * x_l + y_l * y_l + z_l * z_l)

    def host_lmc_deriv(xm, ym, zm, vxm, vym, vzm, xl, yl, zl, vxl, vyl, vzl):
        if not live_lmc or M_lmc_10 <= 0.0:
            return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        # Acceleration of LMC due to MW + DF
        dx = xl - xm; dy = yl - ym; dz = zl - zm
        dvx = vxl - vxm; dvy = vyl - vym; dvz = vzl - vzm
        alx, aly, alz = mw_accel_inertial(dx, dy, dz, M_nfw_10, rs, c_nfw, Md_10, ad, bd, Mb_10, ab, q_halo)
        dfx, dfy, dfz = df_accel_lmc(dx, dy, dz, dvx, dvy, dvz, M_nfw_10, rs, c_nfw, M_lmc_10, a_lmc)
        # Reflex acceleration of MW center due to LMC (Hernquist)
        amx, amy, amz = lmc_accel_hernquist(xm - xl, ym - yl, zm - zl, M_lmc_10, a_lmc)
        return amx, amy, amz, alx + dfx, aly + dfy, alz + dfz

    t_cur = 0.0
    for k in range(1, n_eval):
        rem = t_eval_lb[k] - t_cur
        n_sub = max(1, int(np.ceil(rem / dt_gyr)))
        h = -rem / n_sub
        for _ in range(n_sub):
            # Step MW + LMC with RK4 (saving midpoints for satellites!)
            amx1, amy1, amz1, alx1, aly1, alz1 = host_lmc_deriv(x_mw, y_mw, z_mw, vx_mw, vy_mw, vz_mw, x_l, y_l, z_l, vx_l, vy_l, vz_l)
            xm2 = x_mw + 0.5 * h * conv * vx_mw; ym2 = y_mw + 0.5 * h * conv * vy_mw; zm2 = z_mw + 0.5 * h * conv * vz_mw
            vxm2 = vx_mw + 0.5 * h * conv * amx1; vym2 = vy_mw + 0.5 * h * conv * amy1; vzm2 = vz_mw + 0.5 * h * conv * amz1
            xl2 = x_l + 0.5 * h * conv * vx_l; yl2 = y_l + 0.5 * h * conv * vy_l; zl2 = z_l + 0.5 * h * conv * vz_l
            vxl2 = vx_l + 0.5 * h * conv * alx1; vyl2 = vy_l + 0.5 * h * conv * aly1; vzl2 = vz_l + 0.5 * h * conv * alz1

            amx2, amy2, amz2, alx2, aly2, alz2 = host_lmc_deriv(xm2, ym2, zm2, vxm2, vym2, vzm2, xl2, yl2, zl2, vxl2, vyl2, vzl2)
            xm3 = x_mw + 0.5 * h * conv * vxm2; ym3 = y_mw + 0.5 * h * conv * vym2; zm3 = z_mw + 0.5 * h * conv * vzm2
            vxm3 = vx_mw + 0.5 * h * conv * amx2; vym3 = vy_mw + 0.5 * h * conv * amy2; vzm3 = vz_mw + 0.5 * h * conv * amz2
            xl3 = x_l + 0.5 * h * conv * vxl2; yl3 = y_l + 0.5 * h * conv * vyl2; zl3 = z_l + 0.5 * h * conv * vzl2
            vxl3 = vx_l + 0.5 * h * conv * alx2; vyl3 = vy_l + 0.5 * h * conv * aly2; vzl3 = vz_l + 0.5 * h * conv * alz2

            amx3, amy3, amz3, alx3, aly3, alz3 = host_lmc_deriv(xm3, ym3, zm3, vxm3, vym3, vzm3, xl3, yl3, zl3, vxl3, vyl3, vzl3)
            xm4 = x_mw + h * conv * vxm3; ym4 = y_mw + h * conv * vym3; zm4 = z_mw + h * conv * vzm3
            vxm4 = vx_mw + h * conv * amx3; vym4 = vy_mw + h * conv * amy3; vzm4 = vz_mw + h * conv * amz3
            xl4 = x_l + h * conv * vxl3; yl4 = y_l + h * conv * vyl3; zl4 = z_l + h * conv * vzl3
            vxl4 = vx_l + h * conv * alx3; vyl4 = vy_l + h * conv * aly3; vzl4 = vz_l + h * conv * alz3

            amx4, amy4, amz4, alx4, aly4, alz4 = host_lmc_deriv(xm4, ym4, zm4, vxm4, vym4, vzm4, xl4, yl4, zl4, vxl4, vyl4, vzl4)

            # Step each satellite synchronously in the MW + LMC inertial field
            for i in range(N):
                if live_lmc and M_lmc_10 > 0.0 and i == idx_lmc:
                    continue
                xi = xs[i]; yi = ys[i]; zi = zs[i]
                vxi = vxs[i]; vyi = vys[i]; vzi = vzs[i]

                ax1, ay1, az1 = mw_accel_inertial(xi - x_mw, yi - y_mw, zi - z_mw, M_nfw_10, rs, c_nfw, Md_10, ad, bd, Mb_10, ab, q_halo)
                if live_lmc and M_lmc_10 > 0.0:
                    # Do not apply LMC self-force to LMC itself (dist < 1e-4)
                    if (xi - x_l)**2 + (yi - y_l)**2 + (zi - z_l)**2 > 1e-4:
                        lx1, ly1, lz1 = lmc_accel_hernquist(xi - x_l, yi - y_l, zi - z_l, M_lmc_10, a_lmc)
                        ax1 += lx1; ay1 += ly1; az1 += lz1

                xi2 = xi + 0.5 * h * conv * vxi; yi2 = yi + 0.5 * h * conv * vyi; zi2 = zi + 0.5 * h * conv * vzi
                vxi2 = vxi + 0.5 * h * conv * ax1; vyi2 = vyi + 0.5 * h * conv * ay1; vzi2 = vzi + 0.5 * h * conv * az1
                ax2, ay2, az2 = mw_accel_inertial(xi2 - xm2, yi2 - ym2, zi2 - zm2, M_nfw_10, rs, c_nfw, Md_10, ad, bd, Mb_10, ab, q_halo)
                if live_lmc and M_lmc_10 > 0.0:
                    if (xi2 - xl2)**2 + (yi2 - yl2)**2 + (zi2 - zl2)**2 > 1e-4:
                        lx2, ly2, lz2 = lmc_accel_hernquist(xi2 - xl2, yi2 - yl2, zi2 - zl2, M_lmc_10, a_lmc)
                        ax2 += lx2; ay2 += ly2; az2 += lz2

                xi3 = xi + 0.5 * h * conv * vxi2; yi3 = yi + 0.5 * h * conv * vyi2; zi3 = zi + 0.5 * h * conv * vzi2
                vxi3 = vxi + 0.5 * h * conv * ax2; vyi3 = vyi + 0.5 * h * conv * ay2; vzi3 = vzi + 0.5 * h * conv * az2
                ax3, ay3, az3 = mw_accel_inertial(xi3 - xm3, yi3 - ym3, zi3 - zm3, M_nfw_10, rs, c_nfw, Md_10, ad, bd, Mb_10, ab, q_halo)
                if live_lmc and M_lmc_10 > 0.0:
                    if (xi3 - xl3)**2 + (yi3 - yl3)**2 + (zi3 - zl3)**2 > 1e-4:
                        lx3, ly3, lz3 = lmc_accel_hernquist(xi3 - xl3, yi3 - yl3, zi3 - zl3, M_lmc_10, a_lmc)
                        ax3 += lx3; ay3 += ly3; az3 += lz3

                xi4 = xi + h * conv * vxi3; yi4 = yi + h * conv * vyi3; zi4 = zi + h * conv * vzi3
                vxi4 = vxi + h * conv * ax3; vyi4 = vyi + h * conv * ay3; vzi4 = vzi + h * conv * az3
                ax4, ay4, az4 = mw_accel_inertial(xi4 - xm4, yi4 - ym4, zi4 - zm4, M_nfw_10, rs, c_nfw, Md_10, ad, bd, Mb_10, ab, q_halo)
                if live_lmc and M_lmc_10 > 0.0:
                    if (xi4 - xl4)**2 + (yi4 - yl4)**2 + (zi4 - zl4)**2 > 1e-4:
                        lx4, ly4, lz4 = lmc_accel_hernquist(xi4 - xl4, yi4 - yl4, zi4 - zl4, M_lmc_10, a_lmc)
                        ax4 += lx4; ay4 += ly4; az4 += lz4

                xs[i]  += (h / 6.0) * conv * (vxi + 2.0 * vxi2 + 2.0 * vxi3 + vxi4)
                ys[i]  += (h / 6.0) * conv * (vyi + 2.0 * vyi2 + 2.0 * vyi3 + vyi4)
                zs[i]  += (h / 6.0) * conv * (vzi + 2.0 * vzi2 + 2.0 * vzi3 + vzi4)
                vxs[i] += (h / 6.0) * conv * (ax1 + 2.0 * ax2 + 2.0 * ax3 + ax4)
                vys[i] += (h / 6.0) * conv * (ay1 + 2.0 * ay2 + 2.0 * ay3 + ay4)
                vzs[i] += (h / 6.0) * conv * (az1 + 2.0 * az2 + 2.0 * az3 + az4)

            # Finalize MW & LMC state
            x_mw  += (h / 6.0) * conv * (vx_mw + 2.0 * vxm2 + 2.0 * vxm3 + vxm4)
            y_mw  += (h / 6.0) * conv * (vy_mw + 2.0 * vym2 + 2.0 * vym3 + vym4)
            z_mw  += (h / 6.0) * conv * (vz_mw + 2.0 * vzm2 + 2.0 * vzm3 + vzm4)
            vx_mw += (h / 6.0) * conv * (amx1 + 2.0 * amx2 + 2.0 * amx3 + amx4)
            vy_mw += (h / 6.0) * conv * (amy1 + 2.0 * amy2 + 2.0 * amy3 + amy4)
            vz_mw += (h / 6.0) * conv * (amz1 + 2.0 * amz2 + 2.0 * amz3 + amz4)

            x_l  += (h / 6.0) * conv * (vx_l + 2.0 * vxl2 + 2.0 * vxl3 + vxl4)
            y_l  += (h / 6.0) * conv * (vy_l + 2.0 * vyl2 + 2.0 * vyl3 + vyl4)
            z_l  += (h / 6.0) * conv * (vz_l + 2.0 * vzl2 + 2.0 * vzl3 + vzl4)
            vx_l += (h / 6.0) * conv * (alx1 + 2.0 * alx2 + 2.0 * alx3 + alx4)
            vy_l += (h / 6.0) * conv * (aly1 + 2.0 * aly2 + 2.0 * aly3 + aly4)
            vz_l += (h / 6.0) * conv * (alz1 + 2.0 * alz2 + 2.0 * alz3 + alz4)

        t_cur = t_eval_lb[k]
        for i in range(N):
            if live_lmc and M_lmc_10 > 0.0 and i == idx_lmc:
                pos_out[k, i, 0] = x_l - x_mw
                pos_out[k, i, 1] = y_l - y_mw
                pos_out[k, i, 2] = z_l - z_mw
                vel_out[k, i, 0] = vx_l - vx_mw
                vel_out[k, i, 1] = vy_l - vy_mw
                vel_out[k, i, 2] = vz_l - vz_mw
            else:
                pos_out[k, i, 0] = xs[i] - x_mw
                pos_out[k, i, 1] = ys[i] - y_mw
                pos_out[k, i, 2] = zs[i] - z_mw
                vel_out[k, i, 0] = vxs[i] - vx_mw
                vel_out[k, i, 1] = vys[i] - vy_mw
                vel_out[k, i, 2] = vzs[i] - vz_mw
        lmc_d[k] = np.sqrt((x_l - x_mw)**2 + (y_l - y_mw)**2 + (z_l - z_mw)**2)

    return pos_out, vel_out, lmc_d


def load_mw_6d():
    df = pd.read_csv(os.path.join(DATA_DIR, "dwarf_mw_lvdb_v1.1.3.csv"))
    df = df[df["confirmed_galaxy"] == 1].copy()
    pos, vel = icrs_to_gc_6d(
        df["ra"].values, df["dec"].values, df["distance"].values,
        df["vlos_systemic"].fillna(0.0).values,
        df["pmra"].fillna(0.0).values, df["pmdec"].fillna(0.0).values,
    )
    df["d_gc"] = np.linalg.norm(pos, axis=1)
    df = df[df["d_gc"] <= 350.0].copy()
    has6d = df["vlos_systemic"].notna() & df["pmra"].notna() & df["pmdec"].notna()
    df6 = df[has6d].reset_index(drop=True)
    pos6, vel6 = icrs_to_gc_6d(
        df6["ra"].values, df6["dec"].values, df6["distance"].values,
        df6["vlos_systemic"].values, df6["pmra"].values, df6["pmdec"].values,
    )
    return df6, pos6, vel6


def vpos_metrics_sample(pos, vel, n_vpos_ref, k_tight=None, n_iso=5000, seed=42):
    """Spatial + orbital-pole VPOS metrics + exact isotropic null p-values."""
    fit_u = plane_fit_toi(pos, center_mode="centroid", unweighted=True)
    fit_o = plane_fit_toi(pos, center_mode="origin", unweighted=True)
    fit_r = plane_fit_toi(pos, center_mode="origin", unweighted=False)
    poles = orbital_poles(pos, vel)
    d_all, ax_all, _ = pole_dispersion(poles, k=len(pos))
    k_use = k_tight if k_tight is not None else max(3, int(round(0.64 * len(pos))))
    d_k, ax_k, sel_k = pole_dispersion(poles, k=k_use)

    # Alignment with canonical VPOS co-orbiting pole (oriented along classical-11 tightest pole axis)
    th = np.rad2deg(np.arccos(np.clip(poles @ n_vpos_ref, -1.0, 1.0)))
    n_corot = int(np.sum(th < 36.87))
    n_counter = int(np.sum(th > 143.13))
    frac_inplane = (n_corot + n_counter) / len(pos)

    # Exact isotropic null (random pole directions on S^2) for Delta_sph_k and n_corot
    rng = np.random.default_rng(seed)
    N = len(pos)
    # Analytical binomial p-value for n_corot out of N (each random pole has p0 = (1-cos(36.87))/2 = 0.10!)
    from scipy.stats import binom
    p_corot = float(binom.sf(n_corot - 1, N, 0.10))
    p_inplane = float(binom.sf(n_corot + n_counter - 1, N, 0.20))

    # Isotropic MC for c/a (at exact observed radii) and Delta_sph_k (2000 draws for speed)
    rmag = np.linalg.norm(pos, axis=1)
    ca_null = np.empty(n_iso)
    for m in range(n_iso):
        u = rng.normal(size=(N, 3))
        u /= np.linalg.norm(u, axis=1, keepdims=True)
        ca_null[m] = plane_fit_toi(u * rmag[:, None], center_mode="centroid", unweighted=True)["c_over_a"]
    p_ca = float((1 + np.sum(ca_null <= fit_u["c_over_a"])) / (n_iso + 1))

    n_mc_dk = min(1500, n_iso)
    dk_null = np.empty(n_mc_dk)
    for m in range(n_mc_dk):
        u = rng.normal(size=(N, 3))
        u /= np.linalg.norm(u, axis=1, keepdims=True)
        dk_null[m], _, _ = pole_dispersion(u, k=k_use)
    p_dk = float((1 + np.sum(dk_null <= d_k)) / (n_mc_dk + 1))

    l_ax, b_ax = gc_to_galactic_lb(ax_k)
    return {
        "N": int(N),
        "c_over_a_cent": round(fit_u["c_over_a"], 4),
        "c_over_a_null_med": round(float(np.median(ca_null)), 4),
        "p_c_over_a": round(p_ca, 5),
        "r_perp_cent_kpc": round(fit_u["r_perp_rms"], 2),
        "c_over_a_red": round(fit_r["c_over_a"], 4),
        "Delta_sph_all_deg": round(d_all, 2),
        "k_tight": int(k_use),
        "Delta_sph_k_deg": round(d_k, 2),
        "Delta_sph_k_null_med": round(float(np.median(dk_null)), 2),
        "p_Delta_sph_k": round(p_dk, 5),
        "pole_k_lb_deg": [round(float(l_ax[0]), 1), round(float(b_ax[0]), 1)],
        "n_corot_37deg": n_corot,
        "n_counter_37deg": n_counter,
        "frac_corot_37deg": round(n_corot / N, 4),
        "frac_inplane_37deg": round(frac_inplane, 4),
        "p_corot_binom": float(f"{p_corot:.3e}"),
        "p_inplane_binom": float(f"{p_inplane:.3e}"),
    }


def run_part3():
    t0 = time.time()
    print("=== PART 3: LVDB v1.1.3 6D MW VPOS AUDIT (LMC-CONDITIONED + LIVE MW+LMC LIFETIMES) ===")
    df6, pos6, vel6 = load_mw_6d()
    print(f"Loaded {len(df6)} confirmed 6D MW dwarfs within 350 kpc.")

    # Classical-11 VPOS reference orbital pole axis (k=7 tightest poles)
    m_c11 = df6["key"].isin(CLASSICAL_11).values
    poles_c11 = orbital_poles(pos6[m_c11], vel6[m_c11])
    d7_c11, n_vpos_ref, sel7 = pole_dispersion(poles_c11, k=7)
    l_v, b_v = gc_to_galactic_lb(n_vpos_ref)
    print(f"Classical-11 VPOS k=7 pole axis: (l,b)=({l_v[0]:.1f}, {b_v[0]:.1f}) deg, Delta_sph,7={d7_c11:.2f} deg")

    subsets = [
        ("Classical_11", m_c11, 7),
        ("Classical_9_noLMCSMC", m_c11 & (~df6["key"].isin(["lmc", "smc"]).values), 6),
        ("Bright_14_MVle-8", (df6["M_V"] <= -8.0).values, 9),
        ("Full_55_6D", np.ones(len(df6), dtype=bool), 35),
        ("NonLMC_core_45", (~df6["key"].isin(LMC_CORE_10).values), 29),
        ("NonLMC_ext_41", (~df6["key"].isin(LMC_EXT_14).values), 26),
        ("Faint_41_MVgt-8", (df6["M_V"] > -8.0).values, 26),
        ("Faint_NonLMC_core_33", ((df6["M_V"] > -8.0) & (~df6["key"].isin(LMC_CORE_10))).values, 21),
        ("Faint_NonLMC_ext_29", ((df6["M_V"] > -8.0) & (~df6["key"].isin(LMC_EXT_14))).values, 19),
    ]
    z0_audit = {}
    for sname, mask, kt in subsets:
        res = vpos_metrics_sample(pos6[mask], vel6[mask], n_vpos_ref, k_tight=kt, n_iso=3000, seed=42)
        z0_audit[sname] = res
        print(f"  {sname:22s} (N={res['N']:2d}) | c/a={res['c_over_a_cent']:.3f} (p={res['p_c_over_a']:.4f}) r_p={res['r_perp_cent_kpc']:5.1f} | "
              f"D_k({res['k_tight']})={res['Delta_sph_k_deg']:5.1f} (p={res['p_Delta_sph_k']:.4f}) | "
              f"corot<37={res['n_corot_37deg']:2d}/{res['N']:2d} ({100*res['frac_corot_37deg']:4.1f}%, p={res['p_corot_binom']:.1e}) "
              f"inplane={res['n_corot_37deg']+res['n_counter_37deg']:2d}/{res['N']:2d} (p={res['p_inplane_binom']:.1e})")

    # Backward orbit lifetime comparison for Classical-11:
    #   (1) Static spherical MW (M_vir=1e12, no LMC, no error)
    #   (2) Static axisymmetric MW (bulge+disk+NFW, no LMC, no error)
    #   (3) Coupled live MW+LMC+DF (M_MW=1e12, M_LMC=1.5e11, a_LMC=17.1 kpc, no error)
    #   (4) Coupled live MW+LMC+DF + heavy LMC (M_LMC=2.0e11, a_LMC=21.1 kpc, no error)
    #   (5) Static MW + real Gaia DR3+HST errors (N_MC=200)
    #   (6) Live MW+LMC + real Gaia DR3+HST errors (N_MC=200)
    print("\n=== CLASSICAL-11 BACKWARD VPOS EVOLUTION (0 to -4.0 Gyr): STATIC vs LIVE MW+LMC vs ERRORS ===")
    t_eval = np.linspace(0.0, 4.0, 41)  # every 0.1 Gyr
    df_c11 = df6[m_c11].reset_index(drop=True)
    p_c11 = pos6[m_c11]; v_c11 = vel6[m_c11]
    idx_lmc = int(np.where(df_c11["key"].values == "lmc")[0][0])
    p_lmc0 = p_c11[idx_lmc].copy(); v_lmc0 = v_c11[idx_lmc].copy()

    # MW potential parameters (matching M10_L15 in PC-007107)
    M_nfw_10 = 92.7; rs_mw = 17.0; c_nfw = 15.3
    Md_10 = 6.8; ad = 3.0; bd = 0.28; Mb_10 = 0.5; ab = 0.7

    def eval_curve(po, vo):
        ca_t = np.empty(len(t_eval)); rp_t = np.empty(len(t_eval)); d7_t = np.empty(len(t_eval)); a_t = np.empty(len(t_eval))
        for k in range(len(t_eval)):
            f = plane_fit_toi(po[k], center_mode="centroid", unweighted=True)
            ca_t[k] = f["c_over_a"]; rp_t[k] = f["r_perp_rms"]; a_t[k] = f["a"]
            d7_t[k], _, _ = pole_dispersion(orbital_poles(po[k], vo[k]), k=7)
        # Lifetime: first lookback time where c/a > 0.30 (and 0.35), or r_perp > 40 kpc
        def first_cross(arr, thresh):
            w = np.where(arr > thresh)[0]
            return round(float(t_eval[w[0]]), 2) if len(w) > 0 else float(t_eval[-1])
        def interval_gt(arr, thresh):
            w = np.where(arr > thresh)[0]
            if len(w) == 0:
                return 0.0, None
            dt_step = float(t_eval[1] - t_eval[0])
            return round(float(len(w) * dt_step), 2), [round(float(t_eval[w[0]]), 2), round(float(t_eval[w[-1]]), 2)]
        i_pk_ca = int(np.argmax(ca_t))
        i_pk_rp = int(np.argmax(rp_t))
        i_pk_d7 = int(np.argmax(d7_t))
        dur35, int35 = interval_gt(ca_t, 0.35)
        dur30, int30 = interval_gt(ca_t, 0.30)
        return {
            "t_lb_gyr": [round(float(x), 2) for x in t_eval],
            "c_over_a": [round(float(x), 4) for x in ca_t],
            "r_perp_kpc": [round(float(x), 2) for x in rp_t],
            "Delta_sph_7_deg": [round(float(x), 2) for x in d7_t],
            "peak_ca": round(float(ca_t[i_pk_ca]), 4),
            "t_peak_ca_gyr": round(float(t_eval[i_pk_ca]), 2),
            "duration_ca_gt_0p35_gyr": dur35,
            "interval_ca_gt_0p35_gyr": int35,
            "duration_ca_gt_0p30_gyr": dur30,
            "interval_ca_gt_0p30_gyr": int30,
            "peak_rp_kpc": round(float(rp_t[i_pk_rp]), 2),
            "t_peak_rp_gyr": round(float(t_eval[i_pk_rp]), 2),
            "max_d7_deg": round(float(d7_t[i_pk_d7]), 2),
            "t_max_d7_gyr": round(float(t_eval[i_pk_d7]), 2),
            "tau_ca_0p30_gyr": first_cross(ca_t, 0.30),
            "tau_ca_0p35_gyr": first_cross(ca_t, 0.35),
            "tau_ca_sweep_0p25_to_0p40": {str(th): first_cross(ca_t, th) for th in [0.25, 0.30, 0.32, 0.34, 0.35, 0.38, 0.40]},
            "tau_rp_sweep_30_35_40kpc": {str(int(th)): first_cross(rp_t, th) for th in [30.0, 35.0, 40.0]},
            "tau_d7_35deg_gyr": first_cross(d7_t, 35.0),
            "ca_at_0_1_2_3_4": [round(float(ca_t[i]), 3) for i in [0, 10, 20, 30, 40]],
            "rp_at_0_1_2_3_4": [round(float(rp_t[i]), 1) for i in [0, 10, 20, 30, 40]],
            "major_axis_a_at_0_1_2_3_4": [round(float(a_t[i]), 1) for i in [0, 10, 20, 30, 40]],
            "d7_at_0_1_2_3_4": [round(float(d7_t[i]), 1) for i in [0, 10, 20, 30, 40]],
        }

    orbits_nom = {}
    for label, md, mb, mlmc, almc, live, qh in [
        ("static_spherical_MW",    0.0,   0.0,   0.0,  17.1, False, 1.00),
        ("static_axisym_MW",       Md_10, Mb_10, 0.0,  17.1, False, 1.00),
        ("static_oblate_MW_q08",   Md_10, Mb_10, 0.0,  17.1, False, 0.80),
        ("live_MW_LMC15",          Md_10, Mb_10, 15.0, 17.1, True,  1.00),
        ("live_MW_LMC20",          Md_10, Mb_10, 20.0, 21.1, True,  1.00),
        ("live_oblate_q08_LMC15",  Md_10, Mb_10, 15.0, 17.1, True,  0.80),
    ]:
        # For static spherical MW, absorb disk+bulge mass into NFW so M(<100 kpc) is matched!
        mnfw = (M_nfw_10 + Md_10 + Mb_10) if md == 0.0 else M_nfw_10
        po, vo, ld = integrate_mw_lmc_backward(
            p_c11, v_c11, p_lmc0, v_lmc0, t_eval, 0.002,
            mnfw, rs_mw, c_nfw, md, ad, bd, mb, ab, mlmc, almc, live, qh, idx_lmc
        )
        ec = eval_curve(po, vo)
        ec["lmc_dist_at_0_1_2_3_4"] = [round(float(ld[i]), 1) for i in [0, 10, 20, 30, 40]]
        orbits_nom[label] = ec
        print(f"  {label:22s} | c/a(0,1,2,3,4)={ec['ca_at_0_1_2_3_4']} | rp={ec['rp_at_0_1_2_3_4']} | "
              f"D7={ec['d7_at_0_1_2_3_4']} | tau(c/a>.30)={ec['tau_ca_0p30_gyr']} Gyr")

    # MC observational error propagation on Classical-11 (N_MC = 200) for static_axisym vs live_MW_LMC15
    rng = np.random.default_rng(77)
    n_mc_orb = 200
    d_err = 0.5 * (df_c11["distance_ep"].fillna(0.05 * df_c11["distance"]).values
                   + df_c11["distance_em"].fillna(0.05 * df_c11["distance"]).values)
    vl_err = df_c11["vlos_systemic_em"].fillna(1.5).values
    pma_err = 0.5 * (df_c11["pmra_ep"].fillna(0.02).values + df_c11["pmra_em"].fillna(0.02).values)
    pmd_err = 0.5 * (df_c11["pmdec_ep"].fillna(0.02).values + df_c11["pmdec_em"].fillna(0.02).values)

    mc_orbits = {}
    for label, nom_key, md_m, mb_m, mlmc, live in [
        ("static_axisym_MW_MC",    "static_axisym_MW",    Md_10, Mb_10, 0.0,  False),
        ("live_MW_LMC15_MC",       "live_MW_LMC15",       Md_10, Mb_10, 15.0, True),
        ("static_spherical_MW_MC", "static_spherical_MW", 0.0,   0.0,   0.0,  False),
    ]:
        mnfw_m = (M_nfw_10 + Md_10 + Mb_10) if md_m == 0.0 else M_nfw_10
        ca_nom = np.array(orbits_nom[nom_key]["c_over_a"])
        rp_nom = np.array(orbits_nom[nom_key]["r_perp_kpc"])
        ca_all = np.empty((n_mc_orb, len(t_eval)))
        rp_all = np.empty((n_mc_orb, len(t_eval)))
        d7_all = np.empty((n_mc_orb, len(t_eval)))
        tau30_mc = np.empty(n_mc_orb)
        tau35_mc = np.empty(n_mc_orb)
        pk_ca_mc = np.empty(n_mc_orb)
        for m in range(n_mc_orb):
            ds = df_c11["distance"].values + rng.normal(0.0, d_err)
            vls = df_c11["vlos_systemic"].values + rng.normal(0.0, vl_err)
            pmas = df_c11["pmra"].values + rng.normal(0.0, pma_err)
            pmds = df_c11["pmdec"].values + rng.normal(0.0, pmd_err)
            pm, vm = icrs_to_gc_6d(df_c11["ra"].values, df_c11["dec"].values, ds, vls, pmas, pmds)
            po, vo, _ = integrate_mw_lmc_backward(
                pm, vm, pm[idx_lmc], vm[idx_lmc], t_eval, 0.002,
                mnfw_m, rs_mw, c_nfw, md_m, ad, bd, mb_m, ab, mlmc, 17.1, live, 1.0, idx_lmc
            )
            for k in range(len(t_eval)):
                f = plane_fit_toi(po[k], center_mode="centroid", unweighted=True)
                ca_all[m, k] = f["c_over_a"]; rp_all[m, k] = f["r_perp_rms"]
                if k in (0, 5, 10, 15, 20, 30, 40):
                    d7_all[m, k], _, _ = pole_dispersion(orbital_poles(po[k], vo[k]), k=7)
                else:
                    d7_all[m, k] = np.nan
            w30 = np.where(ca_all[m] > 0.30)[0]; tau30_mc[m] = t_eval[w30[0]] if len(w30) else float(t_eval[-1])
            w35 = np.where(ca_all[m] > 0.35)[0]; tau35_mc[m] = t_eval[w35[0]] if len(w35) else float(t_eval[-1])
            pk_ca_mc[m] = float(np.max(ca_all[m]))
        mc_orbits[label] = {
            "n_mc": n_mc_orb,
            "ca_med_0_1_2_3_4": [round(float(np.median(ca_all[:, i])), 3) for i in [0, 10, 20, 30, 40]],
            "ca_p16_0_1_2_3_4": [round(float(np.percentile(ca_all[:, i], 16)), 3) for i in [0, 10, 20, 30, 40]],
            "ca_p84_0_1_2_3_4": [round(float(np.percentile(ca_all[:, i], 84)), 3) for i in [0, 10, 20, 30, 40]],
            "rp_med_0_1_2_3_4": [round(float(np.median(rp_all[:, i])), 1) for i in [0, 10, 20, 30, 40]],
            "d7_med_0_1_2_3_4": [round(float(np.median(d7_all[:, i])), 1) for i in [0, 10, 20, 30, 40]],
            "per_draw_med_abs_dca_0_1_2_3_4": [round(float(np.median(np.abs(ca_all[:, i] - ca_nom[i]))), 4) for i in [0, 10, 20, 30, 40]],
            "per_draw_med_abs_drp_0_1_2_3_4": [round(float(np.median(np.abs(rp_all[:, i] - rp_nom[i]))), 2) for i in [0, 10, 20, 30, 40]],
            "per_draw_peak_ca_p16_50_84": [round(float(x), 3) for x in np.percentile(pk_ca_mc, [16, 50, 84])],
            "frac_draws_exceed_ca_0p35": round(float(np.mean(pk_ca_mc > 0.35)), 3),
            "frac_draws_exceed_ca_0p30": round(float(np.mean(pk_ca_mc > 0.30)), 3),
            "per_draw_tau30_p16_50_84": [round(float(x), 2) for x in np.percentile(tau30_mc, [16, 50, 84])],
            "per_draw_tau35_p16_50_84": [round(float(x), 2) for x in np.percentile(tau35_mc, [16, 50, 84])],
        }
        print(f"  {label:22s} | med c/a={mc_orbits[label]['ca_med_0_1_2_3_4']} | "
              f"per-draw |dca|={mc_orbits[label]['per_draw_med_abs_dca_0_1_2_3_4']} | "
              f"frac(>0.35)={mc_orbits[label]['frac_draws_exceed_ca_0p35']} | "
              f"tau35 p16/50/84={mc_orbits[label]['per_draw_tau35_p16_50_84']}")

    # Additional robustness checks for backward orbits:
    # (a) Classical_9_noLMCSMC (without LMC/SMC), (b) MW mass scan (0.8, 1.0, 1.3e12),
    # (c) live_MW_LMC15 MC convergence (n_mc=500) + 0.017 mas/yr Gaia DR3 systematic floor
    idx_c9 = np.where(~df_c11["key"].isin(["lmc", "smc"]).values)[0]
    c9_backward = {}
    for label, md_m, mb_m, mlmc, live in [
        ("static_spherical_MW", 0.0, 0.0, 0.0, False),
        ("static_axisym_MW", Md_10, Mb_10, 0.0, False),
        ("live_MW_LMC15", Md_10, Mb_10, 15.0, True),
    ]:
        mnfw_m = (M_nfw_10 + Md_10 + Mb_10) if md_m == 0.0 else M_nfw_10
        po, _, _ = integrate_mw_lmc_backward(
            p_c11, v_c11, p_lmc0, v_lmc0, t_eval, 0.002,
            mnfw_m, rs_mw, c_nfw, md_m, ad, bd, mb_m, ab, mlmc, 17.1, live, 1.0, idx_lmc
        )
        ca9 = np.array([plane_fit_toi(po[k, idx_c9], "centroid")["c_over_a"] for k in range(len(t_eval))])
        rp9 = np.array([plane_fit_toi(po[k, idx_c9], "centroid")["r_perp_rms"] for k in range(len(t_eval))])
        c9_backward[label] = {
            "ca_at_0_1_2_3_4": [round(float(ca9[i]), 3) for i in [0, 10, 20, 30, 40]],
            "peak_ca": round(float(np.max(ca9)), 3),
            "t_peak_ca_gyr": round(float(t_eval[int(np.argmax(ca9))]), 2),
            "rp_at_0_1_2_3_4": [round(float(rp9[i]), 1) for i in [0, 10, 20, 30, 40]],
        }

    mw_mass_sens = {}
    for sc_m, mlbl in [(0.8, "M_MW_0p8e12"), (1.0, "M_MW_1p0e12"), (1.3, "M_MW_1p3e12")]:
        mw_mass_sens[mlbl] = {}
        for mode, mlmc, live in [("static_axisym_MW", 0.0, False), ("live_MW_LMC15", 15.0, True)]:
            po, _, _ = integrate_mw_lmc_backward(
                p_c11, v_c11, p_lmc0, v_lmc0, t_eval, 0.002,
                M_nfw_10 * sc_m, rs_mw, c_nfw, Md_10, ad, bd, Mb_10, ab, mlmc, 17.1, live, 1.0, idx_lmc
            )
            ca_m = np.array([plane_fit_toi(po[k], "centroid")["c_over_a"] for k in range(len(t_eval))])
            w30 = np.where(ca_m > 0.30)[0]; w35 = np.where(ca_m > 0.35)[0]
            mw_mass_sens[mlbl][mode] = {
                "peak_ca": round(float(np.max(ca_m)), 3),
                "t_peak_ca_gyr": round(float(t_eval[int(np.argmax(ca_m))]), 2),
                "tau_ca_0p30_gyr": round(float(t_eval[w30[0]]), 2) if len(w30) else 4.0,
                "tau_ca_0p35_gyr": round(float(t_eval[w35[0]]), 2) if len(w35) else 4.0,
            }

    mc_sensitivity = {}
    ca_nom_live = np.array(orbits_nom["live_MW_LMC15"]["c_over_a"])
    for lbl_s, n_s, pm_sys in [("live_MW_LMC15_MC500_stat", 500, 0.0), ("live_MW_LMC15_MC200_sys17", 200, 0.017)]:
        rng_s = np.random.default_rng(177)
        pma_e = np.hypot(pma_err, pm_sys); pmd_e = np.hypot(pmd_err, pm_sys)
        ca_s = np.empty((n_s, len(t_eval)))
        pk_s = np.empty(n_s); t35_s = np.empty(n_s)
        for m in range(n_s):
            ds = df_c11["distance"].values + rng_s.normal(0.0, d_err)
            vls = df_c11["vlos_systemic"].values + rng_s.normal(0.0, vl_err)
            pmas = df_c11["pmra"].values + rng_s.normal(0.0, pma_e)
            pmds = df_c11["pmdec"].values + rng_s.normal(0.0, pmd_e)
            pm, vm = icrs_to_gc_6d(df_c11["ra"].values, df_c11["dec"].values, ds, vls, pmas, pmds)
            po, _, _ = integrate_mw_lmc_backward(
                pm, vm, pm[idx_lmc], vm[idx_lmc], t_eval, 0.002,
                M_nfw_10, rs_mw, c_nfw, Md_10, ad, bd, Mb_10, ab, 15.0, 17.1, True, 1.0, idx_lmc
            )
            for k in range(len(t_eval)):
                ca_s[m, k] = plane_fit_toi(po[k], "centroid")["c_over_a"]
            pk_s[m] = float(np.max(ca_s[m]))
            w = np.where(ca_s[m] > 0.35)[0]; t35_s[m] = float(t_eval[w[0]]) if len(w) else 4.0
        mc_sensitivity[lbl_s] = {
            "n_mc": n_s, "pm_sys_mas": pm_sys,
            "per_draw_med_abs_dca_1_2_3_4": [round(float(np.median(np.abs(ca_s[:, i] - ca_nom_live[i]))), 4) for i in [10, 20, 30, 40]],
            "per_draw_peak_ca_p16_50_84": [round(float(x), 3) for x in np.percentile(pk_s, [16, 50, 84])],
            "frac_draws_exceed_ca_0p35": round(float(np.mean(pk_s > 0.35)), 3),
            "per_draw_tau35_p16_50_84": [round(float(x), 2) for x in np.percentile(t35_s, [16, 50, 84])],
        }

    # (d) MC observational-error stability of Table 3A z=0 pole clustering (300 Gaia DR3+HST draws)
    from scipy.stats import binom
    rng_z0 = np.random.default_rng(99)
    d_err_all = 0.5 * (df6["distance_ep"].fillna(0.05 * df6["distance"]).values + df6["distance_em"].fillna(0.05 * df6["distance"]).values)
    vl_err_all = df6["vlos_systemic_em"].fillna(1.5).values
    pa_err_all = 0.5 * (df6["pmra_ep"].fillna(0.05).values + df6["pmra_em"].fillna(0.05).values)
    pd_err_all = 0.5 * (df6["pmdec_ep"].fillna(0.05).values + df6["pmdec_em"].fillna(0.05).values)
    z0_mc_stability = {}
    for sname, mask_s, kt_s in [
        ("Classical_9_noLMCSMC", m_c11 & (~df6["key"].isin(["lmc", "smc"]).values), 6),
        ("Faint_NonLMC_core_33", ((df6["M_V"] > -8.0) & (~df6["key"].isin(LMC_CORE_10))).values, 21),
        ("Faint_NonLMC_ext_29",  ((df6["M_V"] > -8.0) & (~df6["key"].isin(LMC_EXT_14))).values, 19),
    ]:
        sub_s = df6[mask_s].reset_index(drop=True)
        n_sub = len(sub_s)
        dks_s, ncos_s, nins_s = [], [], []
        for _ in range(300):
            ds = np.maximum(sub_s["distance"].values + rng_z0.normal(0.0, d_err_all[mask_s]), 1.0)
            vs = sub_s["vlos_systemic"].values + rng_z0.normal(0.0, vl_err_all[mask_s])
            pas = sub_s["pmra"].values + rng_z0.normal(0.0, pa_err_all[mask_s])
            pds = sub_s["pmdec"].values + rng_z0.normal(0.0, pd_err_all[mask_s])
            pm_s, vm_s = icrs_to_gc_6d(sub_s["ra"].values, sub_s["dec"].values, ds, vs, pas, pds)
            poles_s = orbital_poles(pm_s, vm_s)
            dk_s, _, _ = pole_dispersion(poles_s, k=kt_s)
            th_s = np.rad2deg(np.arccos(np.clip(poles_s @ n_vpos_ref, -1.0, 1.0)))
            dks_s.append(dk_s)
            ncos_s.append(int(np.sum(th_s < 36.87)))
            nins_s.append(int(np.sum((th_s < 36.87) | (th_s > 143.13))))
        z0_mc_stability[sname] = {
            "n_mc": 300,
            "Delta_sph_k_p16_50_84_deg": [round(float(x), 1) for x in np.percentile(dks_s, [16, 50, 84])],
            "n_corot_p16_50_84": [int(round(x)) for x in np.percentile(ncos_s, [16, 50, 84])],
            "med_p_corot_binom": round(float(np.median([binom.sf(nc - 1, n_sub, 0.10) for nc in ncos_s])), 4),
            "med_p_inplane_binom": round(float(np.median([binom.sf(ni - 1, n_sub, 0.20) for ni in nins_s])), 4),
        }

    # (e) Leave-one-out Classical-11 backward orbit sensitivity (static_spherical_MW vs live_MW_LMC15)
    po_sp_loo, _, _ = integrate_mw_lmc_backward(
        p_c11, v_c11, p_lmc0, v_lmc0, t_eval, 0.002,
        M_nfw_10 + Md_10 + Mb_10, rs_mw, c_nfw, 0.0, ad, bd, 0.0, ab, 0.0, 17.1, False, 1.0, idx_lmc
    )
    po_lv_loo, _, _ = integrate_mw_lmc_backward(
        p_c11, v_c11, p_lmc0, v_lmc0, t_eval, 0.002,
        M_nfw_10, rs_mw, c_nfw, Md_10, ad, bd, Mb_10, ab, 15.0, 17.1, True, 1.0, idx_lmc
    )
    loo_c11_backward = {}
    for i_drop, k_drop in enumerate(df_c11["key"].values):
        m_keep = np.arange(len(df_c11)) != i_drop
        ca_sp = [plane_fit_toi(po_sp_loo[kk, m_keep], "centroid")["c_over_a"] for kk in range(len(t_eval))]
        ca_lv = [plane_fit_toi(po_lv_loo[kk, m_keep], "centroid")["c_over_a"] for kk in range(len(t_eval))]
        loo_c11_backward[str(k_drop)] = {
            "static_sph_peak_ca": round(float(max(ca_sp)), 3),
            "live_LMC15_peak_ca": round(float(max(ca_lv)), 3),
            "static_sph_ca_4Gyr": round(float(ca_sp[-1]), 3),
            "live_LMC15_ca_4Gyr": round(float(ca_lv[-1]), 3),
        }

    out = {
        "vpos_reference_axis": {"l_deg": round(float(l_v[0]), 2), "b_deg": round(float(b_v[0]), 2),
                                "n_gc": n_vpos_ref.tolist(), "classical11_Delta_sph_7": round(d7_c11, 2)},
        "z0_vpos_audit": z0_audit,
        "z0_mc_error_stability": z0_mc_stability,
        "backward_orbits_nominal": orbits_nom,
        "backward_orbits_mc": mc_orbits,
        "backward_orbits_robustness": {
            "classical9_noLMCSMC": c9_backward,
            "mw_mass_sensitivity": mw_mass_sens,
            "live_mc_convergence_and_sys17": mc_sensitivity,
            "loo_classical11_backward": loo_c11_backward,
        },
        "runtime_s": round(time.time() - t0, 2),
    }
    out_path = os.path.join(RES_DIR, "part3_mw_vpos_lmc.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nPart 3 saved -> {out_path} ({out['runtime_s']}s)")


if __name__ == "__main__":
    run_part3()
