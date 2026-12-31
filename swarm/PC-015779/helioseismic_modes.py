#!/usr/bin/env python3
"""
Exact 4th-Order Linear Adiabatic Non-Radial Pulsation (Dziembowski 1971)
and Direct BiSON Quiet-Sun (Broomhall et al. 2009, Table 3) Comparison
for PC-015779 Method B Calibrated Solar Models.

Solves the exact 2nd-order radial (l=0) and full 4th-order non-radial (l=2,
including gravitational potential perturbation Phi') adiabatic pulsation ODEs
across 2.2-3.6 mHz (11 solar p-mode pairs, n=15..25), using:
  - Exact hydrostatic V = G m rho / (r P), V_g = V / Gamma_1;
  - Separate-domain monotonic PCHIP d(ln rho)/d(ln r) for A* (no derivative
    crossing the q_fit = 0.9999 interior/Saha-envelope stitch boundary);
  - Hybrid geometric + uniform + acoustic-depth shooting grid (M=1200,
    verified to 0.03% against M=2400);
  - Gram-Schmidt orthogonalization of the two central l=2 solutions.

Outputs (outputs/helioseismic_modes_results.json):
  1. Observed BiSON quiet-Sun (Table 3) and intermediate-activity (Table 2)
     r_02, <delta_nu_02>, Delta_nu_0, and Roxburgh-Vorontsov r_02^RV from
     data/bison_broomhall2009_table3.csv (Broomhall et al. 2009, arXiv:0903.5219).
  2. Full 2482-point Christensen-Dalsgaard et al. (1996) Model S benchmark
     (M=1200 and M=2400), reproducing BiSON <dnu_02> to 0.007 uHz and r_02 to 0.00045.
  3. (L_sun, R_sun)-recalibrated constant-G age clock (3.5-9.0 Gyr, n_main_steps=36)
     at Z_0=0.0196 and Z_0=0.0150.
  4. All Method B benchmarks (Z_0=0.0196 and low-Z Z_0=0.0150) plus M=2400
     and N_shells=80,120,240 convergence checks.
  5. Full 13-point Method B scan_dG (-4% to +14% at 130 Myr) so joint_likelihood.py
     evaluates both benchmarks and 2D upper limits on the exact same observable.
  6. Explicit BiSON error budget quantifying statistical, solar-cycle/surface,
     missing-settling frequency-tilt, and solar-metallicity model-data systematics.
"""
import json
import math
import os
import sys
import time
import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import solar_model as sm


def load_bison_observations(csv_path, nu_lo=2200.0, nu_hi=3600.0):
    """Load Broomhall et al. (2009) Table 3 (quiet Sun) and Table 2 (interm. activity)."""
    df = pd.read_csv(csv_path)

    def summarize(col_nu, col_sig):
        tbl = {}
        for _, row in df.iterrows():
            if pd.notna(row[col_nu]) and pd.notna(row[col_sig]):
                tbl[(int(row["n"]), int(row["l"]))] = (float(row[col_nu]), float(row[col_sig]))
        pairs = []
        rv_vals = []
        rv_sigs = []
        rv_by_n = {}
        for n in range(10, 30):
            if (n, 0) in tbl and (n - 1, 2) in tbl:
                f0, s0 = tbl[(n, 0)]
                f2, s2 = tbl[(n - 1, 2)]
                if nu_lo <= f0 <= nu_hi:
                    d02 = f0 - f2
                    sd02 = math.hypot(s0, s2)
                    pairs.append((n, f0, d02, sd02))
                    if (n, 1) in tbl and (n - 1, 1) in tbl:
                        f1h, s1h = tbl[(n, 1)]
                        f1l, s1l = tbl[(n - 1, 1)]
                        dnu1 = f1h - f1l
                        rv = d02 / dnu1
                        srv = math.hypot(sd02 / dnu1, d02 * math.hypot(s1h, s1l) / (dnu1 ** 2))
                        rv_vals.append(rv)
                        rv_sigs.append(srv)
                        rv_by_n[n] = rv
        f0s = np.array([p[1] for p in pairs])
        d02s = np.array([p[2] for p in pairs])
        sd02s = np.array([p[3] for p in pairs])
        Dnu_med = float(np.median(np.diff(f0s)))
        Dnu_lin = float(np.polyfit(np.arange(len(f0s)), f0s, 1)[0])
        d02_mean = float(np.mean(d02s))
        sig_d02_mean = float(np.sqrt(np.sum(sd02s ** 2)) / len(sd02s))
        r02_lin = d02_mean / Dnu_lin
        r02_med = d02_mean / Dnu_med
        sig_r02_lin = sig_d02_mean / Dnu_lin
        sig_r02_med = sig_d02_mean / Dnu_med
        rv_mean = float(np.mean(rv_vals)) if rv_vals else None
        sig_rv_mean = float(np.sqrt(np.sum(np.array(rv_sigs) ** 2)) / len(rv_sigs)) if rv_sigs else None
        rv_low_n = float(np.mean([rv_by_n[k] for k in sorted(rv_by_n) if k <= 19])) if rv_by_n else None
        rv_high_n = float(np.mean([rv_by_n[k] for k in sorted(rv_by_n) if k >= 21])) if rv_by_n else None
        return {
            "n_pairs": len(pairs),
            "n_range_l0": [int(pairs[0][0]), int(pairs[-1][0])],
            "Delta_nu_lin_uHz": Dnu_lin,
            "Delta_nu_med_uHz": Dnu_med,
            "delta_nu_02_uHz": d02_mean,
            "sigma_delta_nu_02_uHz": sig_d02_mean,
            "r_02_lin": r02_lin,
            "sigma_r_02_lin_stat": sig_r02_lin,
            "r_02_med": r02_med,
            "sigma_r_02_med_stat": sig_r02_med,
            "r_02_RV_mean": rv_mean,
            "sigma_r_02_RV_stat": sig_rv_mean,
            "r_02_RV_low_n_15_19": rv_low_n,
            "r_02_RV_high_n_21_25": rv_high_n,
            "pairs": [
                {"n": int(n), "nu0_uHz": round(f0, 3), "d02_uHz": round(d02, 3), "sigma_d02_uHz": round(sd02, 4)}
                for n, f0, d02, sd02 in pairs
            ],
        }

    quiet = summarize("nu_quiet_uHz", "sigma_quiet_uHz")
    interm = summarize("nu_interm_uHz", "sigma_interm_uHz")
    return {
        "source": "Broomhall et al. (2009), MNRAS 396, L100-L104 (arXiv:0903.5219), Tables 3 & 2",
        "quiet_sun_table3": quiet,
        "interm_activity_table2": interm,
        "delta_r_02_activity_lin": float(interm["r_02_lin"] - quiet["r_02_lin"]),
        "delta_r_02_activity_med": float(interm["r_02_med"] - quiet["r_02_med"]),
    }


def integrate_outer_envelope_profile(R_surf, L_surf, X_s, Z_s, G_val, alpha_MLT,
                                     opacity_mode="opal_gs98", f_kappa=1.0, q_fit=0.9999):
    """Integrate Saha + OPAL/Ferguson outer envelope inward from tau=2/3 photosphere to q_fit."""
    L_s = max(L_surf, 1e-4 * sm.L_SUN)
    T_eff = (L_s / (4.0 * math.pi * R_surf * R_surf * sm.SIGMA_SB)) ** 0.25
    g_s = G_val * sm.M_SUN / (R_surf * R_surf)
    P_ph = 1e5
    for _ in range(8):
        rho_ph, _, _ = sm._saha_eos_scalar(P_ph, T_eff, X_s, Z_s)
        kap_ph = sm.opacity_kappa_scalar(rho_ph, T_eff, X_s, Z_s, opacity_mode, f_kappa)
        P_ph = (2.0 / 3.0) * g_s / max(kap_ph, 1e-4)

    m_target = q_fit * sm.M_SUN
    lnP = math.log(max(P_ph, 1.0))
    lnT = math.log(T_eff)
    r = R_surf
    m = sm.M_SUN
    dlnP = 0.12

    def saha_gamma1(Pv, Tv):
        rhov, na, _ = sm._saha_eos_scalar(Pv, Tv, X_s, Z_s)
        eps = 1e-3
        rP, _, _ = sm._saha_eos_scalar(Pv * (1.0 + eps), Tv, X_s, Z_s)
        rT, _, _ = sm._saha_eos_scalar(Pv, Tv * (1.0 + eps), X_s, Z_s)
        dlnr_dlnP = (rP - rhov) / (eps * rhov)
        dlnr_dlnT = (rT - rhov) / (eps * rhov)
        G1 = 1.0 / max(0.3, dlnr_dlnP + na * dlnr_dlnT)
        return rhov, min(1.70, max(1.12, G1))

    def env_deriv(lnP_v, lnT_v, r_v, m_v):
        Pv = math.exp(lnP_v)
        Tv = math.exp(lnT_v)
        rv = max(r_v, 0.5 * R_surf)
        mv = max(m_v, 0.99 * sm.M_SUN)
        rhov, na, cP = sm._saha_eos_scalar(Pv, Tv, X_s, Z_s)
        kapv = sm.opacity_kappa_scalar(rhov, Tv, X_s, Z_s, opacity_mode, f_kappa)
        gv = G_val * mv / (rv * rv)
        nrad = (3.0 / (16.0 * math.pi * sm.A_RAD * sm.C_LIGHT * G_val)) * kapv * Pv * L_s / (mv * Tv**4)
        nab = sm._nabla_mlt(Pv, Tv, rhov, gv, kapv, cP, na, nrad, alpha_MLT)
        return nab, -Pv / (rhov * gv), -4.0 * math.pi * rv * rv * Pv / gv

    pts = []
    rhov, g1v = saha_gamma1(math.exp(lnP), math.exp(lnT))
    pts.append((r, m, math.exp(lnP), rhov, g1v))
    for _ in range(400):
        k1T, k1r, k1m = env_deriv(lnP, lnT, r, m)
        k2T, k2r, k2m = env_deriv(lnP + dlnP, lnT + dlnP * k1T, r + dlnP * k1r, m + dlnP * k1m)
        m_n = m + 0.5 * dlnP * (k1m + k2m)
        if m_n <= m_target:
            frac = (m - m_target) / max(1e-30, m - m_n)
            ds = frac * dlnP
            k2T, k2r, k2m = env_deriv(lnP + ds, lnT + ds * k1T, r + ds * k1r, m + ds * k1m)
            lnP += ds
            lnT += 0.5 * ds * (k1T + k2T)
            r += 0.5 * ds * (k1r + k2r)
            m = m_target
            rhov, g1v = saha_gamma1(math.exp(lnP), math.exp(lnT))
            pts.append((r, m, math.exp(lnP), rhov, g1v))
            break
        lnP += dlnP
        lnT += 0.5 * dlnP * (k1T + k2T)
        r += 0.5 * dlnP * (k1r + k2r)
        m = m_n
        rhov, g1v = saha_gamma1(math.exp(lnP), math.exp(lnT))
        pts.append((r, m, math.exp(lnP), rhov, g1v))
    pts.reverse()
    arr = np.array(pts)
    return arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3], arr[:, 4]


def structure_coeffs_single(r, mass, P, rho, G1, G_val, R_tot, M_tot, x_min=0.002, x_max=1.001):
    """Exact hydrostatic V_g and monotonic PCHIP A* on a single continuous profile."""
    mask = (r > x_min * R_tot) & (r <= x_max * R_tot)
    r = r[mask]; mass = mass[mask]; P = P[mask]; rho = rho[mask]; G1 = G1[mask]
    x = r / R_tot
    q = mass / M_tot
    V = G_val * mass * rho / (r * P)
    V_g = V / G1
    sp_lnrho = PchipInterpolator(x, np.log(rho))
    A_star = -V_g - x * sp_lnrho(x, 1)
    U = 4.0 * math.pi * rho * (r ** 3) / mass
    c1 = (x ** 3) / q
    cs = np.sqrt(G1 * P / rho)
    return x, V_g, A_star, U, c1, cs


def build_stitched_star(m, aux, X, Z0, alpha_MLT):
    """
    Stitch Henyey interior mesh (q<=0.9999) to exact Saha+OPAL outer envelope,
    computing PCHIP A* separately in interior and envelope so NO numerical
    derivative crosses the q_fit EOS stitch boundary.
    """
    r_env, m_env, P_env, rho_env, G1_env = integrate_outer_envelope_profile(
        aux["R_surf"], aux["L"][-1], float(X[-1]), Z0, sm.G0_CGS, alpha_MLT,
        "opal_gs98", 1.0, q_fit=float(m[-1] / sm.M_SUN)
    )
    keep = r_env > aux["r"][-1] * 1.0005
    r_e, m_e, P_e, rho_e, G1_e = r_env[keep], m_env[keep], P_env[keep], rho_env[keep], G1_env[keep]
    R_tot, M_tot = float(r_e[-1]), float(m_e[-1])

    xi, Vgi, Asi, Ui, c1i, csi = structure_coeffs_single(
        aux["r"], m, aux["P"], aux["rho"], aux["Gamma_1"], sm.G0_CGS, R_tot, M_tot, x_min=0.002, x_max=1.001
    )
    xe, Vge, Ase, Ue, c1e, cse = structure_coeffs_single(
        r_e, m_e, P_e, rho_e, G1_e, sm.G0_CGS, R_tot, M_tot, x_min=0.002, x_max=1.001
    )
    x = np.concatenate([xi, xe])
    V_g = np.concatenate([Vgi, Vge])
    A_star = np.concatenate([Asi, Ase])
    U = np.concatenate([Ui, Ue])
    c1 = np.concatenate([c1i, c1e])
    cs = np.concatenate([csi, cse])
    return x, V_g, A_star, U, c1, cs, M_tot, R_tot


def build_hybrid_grid(x_raw, cs_raw, M=1200):
    """Hybrid geometric (core) + uniform + acoustic-depth (surface) shooting grid."""
    tau = np.concatenate([[0.0], np.cumsum(0.5 * (1.0 / cs_raw[:-1] + 1.0 / cs_raw[1:]) * np.diff(x_raw))])
    tau /= tau[-1]
    lnx = np.log(x_raw)
    lnx = (lnx - lnx[0]) / (lnx[-1] - lnx[0])
    s = 0.25 * lnx + 0.25 * (x_raw - x_raw[0]) / (x_raw[-1] - x_raw[0]) + 0.50 * tau
    return np.interp(np.linspace(0.0, 1.0, M), s, x_raw)


def solve_modes_l0_l2(x_raw, Vg_raw, As_raw, U_raw, c1_raw, cs_raw, G_val, M_tot, R_tot,
                      M=1200, nu_lo=2180.0, nu_hi=3650.0, n_scan=110,
                      pair_lo=2200.0, pair_hi=3620.0):
    """
    Exact 2nd-order l=0 and 4th-order l=2 (Dziembowski 1971, with Phi') adiabatic
    p-mode eigenfrequencies on a hybrid geometric+uniform+acoustic-depth grid
    with Gram-Schmidt orthogonalization.
    """
    xg = build_hybrid_grid(x_raw, cs_raw, M=M)
    Vg = np.interp(xg, x_raw, Vg_raw).tolist()
    As = np.interp(xg, x_raw, As_raw).tolist()
    Uv = np.interp(xg, x_raw, U_raw).tolist()
    c1v = np.interp(xg, x_raw, c1_raw).tolist()
    inv_x = (1.0 / xg).tolist()
    dxs = (xg[1:] - xg[:-1]).tolist()
    Mm1 = M - 1
    ixm_l = [0.5 * (inv_x[i] + inv_x[i + 1]) for i in range(Mm1)]
    vgm_l = [0.5 * (Vg[i] + Vg[i + 1]) for i in range(Mm1)]
    asm_l = [0.5 * (As[i] + As[i + 1]) for i in range(Mm1)]
    uvm_l = [0.5 * (Uv[i] + Uv[i + 1]) for i in range(Mm1)]
    c1m_l = [0.5 * (c1v[i] + c1v[i + 1]) for i in range(Mm1)]
    inv_wdyn = 1.0 / math.sqrt(G_val * M_tot / (R_tot ** 3))
    twopi_u = 2.0 * math.pi * 1e-6

    def shoot_l0(nu_uHz):
        s2 = (twopi_u * nu_uHz * inv_wdyn) ** 2
        y1 = 1.0
        y2p = -3.0 / max(Vg[0], 1e-12)
        for i in range(Mm1):
            dx = dxs[i]; hdx = 0.5 * dx; dx6 = dx / 6.0
            ix0 = inv_x[i]; vg0 = Vg[i]; a0 = As[i]; u0 = Uv[i]; c0 = c1v[i] * s2
            ix1 = inv_x[i + 1]; vg1 = Vg[i + 1]; a1 = As[i + 1]; u1 = Uv[i + 1]; c1_ = c1v[i + 1] * s2
            a11 = (vg0 - 3.0) * ix0; a12 = -vg0 * ix0
            a21 = (c0 - a0 + u0) * ix0; a22 = (a0 - u0 + 1.0) * ix0
            b11 = (vg1 - 3.0) * ix1; b12 = -vg1 * ix1
            b21 = (c1_ - a1 + u1) * ix1; b22 = (a1 - u1 + 1.0) * ix1
            m11 = 0.5 * (a11 + b11); m12 = 0.5 * (a12 + b12)
            m21 = 0.5 * (a21 + b21); m22 = 0.5 * (a22 + b22)
            k1_1 = a11 * y1 + a12 * y2p; k1_2 = a21 * y1 + a22 * y2p
            t1 = y1 + hdx * k1_1; t2 = y2p + hdx * k1_2
            k2_1 = m11 * t1 + m12 * t2; k2_2 = m21 * t1 + m22 * t2
            t1 = y1 + hdx * k2_1; t2 = y2p + hdx * k2_2
            k3_1 = m11 * t1 + m12 * t2; k3_2 = m21 * t1 + m22 * t2
            t1 = y1 + dx * k3_1; t2 = y2p + dx * k3_2
            k4_1 = b11 * t1 + b12 * t2; k4_2 = b21 * t1 + b22 * t2
            y1 += dx6 * (k1_1 + 2.0 * (k2_1 + k3_1) + k4_1)
            y2p += dx6 * (k1_2 + 2.0 * (k2_2 + k3_2) + k4_2)
        return (y2p - y1) / max(abs(y1) + abs(y2p), 1e-30)

    def shoot_l2(nu_uHz):
        s2 = (twopi_u * nu_uHz * inv_wdyn) ** 2
        y00 = 1.0; y01 = 0.0
        y10 = 0.5 * c1v[0] * s2; y11 = 0.0
        y20 = 0.0; y21 = 1.0
        y30 = 0.0; y31 = 2.0
        for i in range(Mm1):
            dx = dxs[i]; hdx = 0.5 * dx; dx6 = dx / 6.0
            ix0 = inv_x[i]; vg0 = Vg[i]; a0 = As[i]; u0 = Uv[i]; cs0 = c1v[i] * s2
            ixm = ixm_l[i]; vgm = vgm_l[i]; am = asm_l[i]; um = uvm_l[i]; csm = c1m_l[i] * s2
            ix1 = inv_x[i + 1]; vg1 = Vg[i + 1]; a1 = As[i + 1]; u1 = Uv[i + 1]; cs1 = c1v[i + 1] * s2

            c0_01 = 6.0 / cs0 - vg0; c0_00 = vg0 - 3.0; c0_10 = cs0 - a0
            c0_11 = a0 - u0 + 1.0; c0_22 = 1.0 - u0; c0_32 = 6.0 - u0 * vg0
            k1_00 = (c0_00 * y00 + c0_01 * y10 + vg0 * y20) * ix0
            k1_01 = (c0_00 * y01 + c0_01 * y11 + vg0 * y21) * ix0
            k1_10 = (c0_10 * y00 + c0_11 * y10 - a0 * y20) * ix0
            k1_11 = (c0_10 * y01 + c0_11 * y11 - a0 * y21) * ix0
            k1_20 = (c0_22 * y20 + y30) * ix0
            k1_21 = (c0_22 * y21 + y31) * ix0
            k1_30 = (u0 * a0 * y00 + u0 * vg0 * y10 + c0_32 * y20 - u0 * y30) * ix0
            k1_31 = (u0 * a0 * y01 + u0 * vg0 * y11 + c0_32 * y21 - u0 * y31) * ix0

            z00 = y00 + hdx * k1_00; z01 = y01 + hdx * k1_01
            z10 = y10 + hdx * k1_10; z11 = y11 + hdx * k1_11
            z20 = y20 + hdx * k1_20; z21 = y21 + hdx * k1_21
            z30 = y30 + hdx * k1_30; z31 = y31 + hdx * k1_31
            cm_01 = 6.0 / csm - vgm; cm_00 = vgm - 3.0; cm_10 = csm - am
            cm_11 = am - um + 1.0; cm_22 = 1.0 - um; cm_32 = 6.0 - um * vgm
            k2_00 = (cm_00 * z00 + cm_01 * z10 + vgm * z20) * ixm
            k2_01 = (cm_00 * z01 + cm_01 * z11 + vgm * z21) * ixm
            k2_10 = (cm_10 * z00 + cm_11 * z10 - am * z20) * ixm
            k2_11 = (cm_10 * z01 + cm_11 * z11 - am * z21) * ixm
            k2_20 = (cm_22 * z20 + z30) * ixm
            k2_21 = (cm_22 * z21 + z31) * ixm
            k2_30 = (um * am * z00 + um * vgm * z10 + cm_32 * z20 - um * z30) * ixm
            k2_31 = (um * am * z01 + um * vgm * z11 + cm_32 * z21 - um * z31) * ixm

            z00 = y00 + hdx * k2_00; z01 = y01 + hdx * k2_01
            z10 = y10 + hdx * k2_10; z11 = y11 + hdx * k2_11
            z20 = y20 + hdx * k2_20; z21 = y21 + hdx * k2_21
            z30 = y30 + hdx * k2_30; z31 = y31 + hdx * k2_31
            k3_00 = (cm_00 * z00 + cm_01 * z10 + vgm * z20) * ixm
            k3_01 = (cm_00 * z01 + cm_01 * z11 + vgm * z21) * ixm
            k3_10 = (cm_10 * z00 + cm_11 * z10 - am * z20) * ixm
            k3_11 = (cm_10 * z01 + cm_11 * z11 - am * z21) * ixm
            k3_20 = (cm_22 * z20 + z30) * ixm
            k3_21 = (cm_22 * z21 + z31) * ixm
            k3_30 = (um * am * z00 + um * vgm * z10 + cm_32 * z20 - um * z30) * ixm
            k3_31 = (um * am * z01 + um * vgm * z11 + cm_32 * z21 - um * z31) * ixm

            z00 = y00 + dx * k3_00; z01 = y01 + dx * k3_01
            z10 = y10 + dx * k3_10; z11 = y11 + dx * k3_11
            z20 = y20 + dx * k3_20; z21 = y21 + dx * k3_21
            z30 = y30 + dx * k3_30; z31 = y31 + dx * k3_31
            c1_01 = 6.0 / cs1 - vg1; c1_00 = vg1 - 3.0; c1_10 = cs1 - a1
            c1_11 = a1 - u1 + 1.0; c1_22 = 1.0 - u1; c1_32 = 6.0 - u1 * vg1
            k4_00 = (c1_00 * z00 + c1_01 * z10 + vg1 * z20) * ix1
            k4_01 = (c1_00 * z01 + c1_01 * z11 + vg1 * z21) * ix1
            k4_10 = (c1_10 * z00 + c1_11 * z10 - a1 * z20) * ix1
            k4_11 = (c1_10 * z01 + c1_11 * z11 - a1 * z21) * ix1
            k4_20 = (c1_22 * z20 + z30) * ix1
            k4_21 = (c1_22 * z21 + z31) * ix1
            k4_30 = (u1 * a1 * z00 + u1 * vg1 * z10 + c1_32 * z20 - u1 * z30) * ix1
            k4_31 = (u1 * a1 * z01 + u1 * vg1 * z11 + c1_32 * z21 - u1 * z31) * ix1

            y00 += dx6 * (k1_00 + 2.0 * (k2_00 + k3_00) + k4_00)
            y01 += dx6 * (k1_01 + 2.0 * (k2_01 + k3_01) + k4_01)
            y10 += dx6 * (k1_10 + 2.0 * (k2_10 + k3_10) + k4_10)
            y11 += dx6 * (k1_11 + 2.0 * (k2_11 + k3_11) + k4_11)
            y20 += dx6 * (k1_20 + 2.0 * (k2_20 + k3_20) + k4_20)
            y21 += dx6 * (k1_21 + 2.0 * (k2_21 + k3_21) + k4_21)
            y30 += dx6 * (k1_30 + 2.0 * (k2_30 + k3_30) + k4_30)
            y31 += dx6 * (k1_31 + 2.0 * (k2_31 + k3_31) + k4_31)
            if (i & 15) == 15:
                nm0 = math.sqrt(y00 * y00 + y10 * y10 + y20 * y20 + y30 * y30)
                inv0 = 1.0 / max(nm0, 1e-30)
                y00 *= inv0; y10 *= inv0; y20 *= inv0; y30 *= inv0
                dot = y00 * y01 + y10 * y11 + y20 * y21 + y30 * y31
                y01 -= dot * y00; y11 -= dot * y10; y21 -= dot * y20; y31 -= dot * y30
                nm1 = math.sqrt(y01 * y01 + y11 * y11 + y21 * y21 + y31 * y31)
                inv1 = 1.0 / max(nm1, 1e-30)
                y01 *= inv1; y11 *= inv1; y21 *= inv1; y31 *= inv1
        b00 = y10 - y00 - y20; b01 = y11 - y01 - y21
        b10 = y30 + 3.0 * y20; b11 = y31 + 3.0 * y21
        det = b00 * b11 - b01 * b10
        sc = math.sqrt((b00 * b00 + b10 * b10) * (b01 * b01 + b11 * b11))
        return det / max(sc, 1e-30)

    nus = np.linspace(nu_lo, nu_hi, n_scan)
    v0 = [shoot_l0(float(nu)) for nu in nus]
    nu0 = np.array([
        brentq(shoot_l0, float(nus[k]), float(nus[k + 1]), xtol=1e-4)
        for k in range(len(nus) - 1) if v0[k] * v0[k + 1] < 0
    ])
    v2 = [shoot_l2(float(nu)) for nu in nus]
    nu2 = np.array([
        brentq(shoot_l2, float(nus[k]), float(nus[k + 1]), xtol=1e-4)
        for k in range(len(nus) - 1) if v2[k] * v2[k + 1] < 0
    ])
    pairs = []
    for f0 in nu0:
        if pair_lo <= f0 <= pair_hi:
            c2 = nu2[(nu2 < f0) & (f0 - nu2 < 30.0)]
            if len(c2):
                pairs.append((float(f0), float(f0 - c2[-1])))
    f0s = np.array([p[0] for p in pairs])
    d02s = np.array([p[1] for p in pairs])
    Dnu_med = float(np.median(np.diff(f0s)))
    Dnu_lin = float(np.polyfit(np.arange(len(f0s)), f0s, 1)[0])
    d02 = float(np.mean(d02s))
    return {
        "Delta_nu_lin_uHz": Dnu_lin,
        "Delta_nu_uHz": Dnu_med,
        "delta_nu_02_uHz": d02,
        "r_02_4th_lin": d02 / Dnu_lin,
        "r_02_4th": d02 / Dnu_med,
        "n_pairs": len(pairs),
        "pairs_uHz": [[round(a, 2), round(b, 3)] for a, b in pairs],
    }


def solve_modes_l1_rv(x_raw, Vg_raw, As_raw, U_raw, c1_raw, cs_raw, G_val, M_tot, R_tot,
                      pairs_uHz, M=1200, nu_lo=2100.0, nu_hi=3720.0, n_scan=120):
    """
    Exact 4th-order Dziembowski (1971) l=1 dipole eigenfrequencies (with Phi')
    to form the surface-insensitive Roxburgh & Vorontsov (2003) individual-order
    ratio r_02^RV(n) = (nu_{n,0} - nu_{n-1,2}) / (nu_{n,1} - nu_{n-1,1}), plus
    low-n (first 5 pairs, n=15..19) and high-n (last 5 pairs, n=21..25) sub-bands.
    """
    xg = build_hybrid_grid(x_raw, cs_raw, M=M)
    Vg = np.interp(xg, x_raw, Vg_raw).tolist()
    As = np.interp(xg, x_raw, As_raw).tolist()
    Uv = np.interp(xg, x_raw, U_raw).tolist()
    c1v = np.interp(xg, x_raw, c1_raw).tolist()
    inv_x = (1.0 / xg).tolist()
    dxs = (xg[1:] - xg[:-1]).tolist()
    Mm1 = M - 1
    ixm_l = [0.5 * (inv_x[i] + inv_x[i + 1]) for i in range(Mm1)]
    vgm_l = [0.5 * (Vg[i] + Vg[i + 1]) for i in range(Mm1)]
    asm_l = [0.5 * (As[i] + As[i + 1]) for i in range(Mm1)]
    uvm_l = [0.5 * (Uv[i] + Uv[i + 1]) for i in range(Mm1)]
    c1m_l = [0.5 * (c1v[i] + c1v[i + 1]) for i in range(Mm1)]
    inv_wdyn = 1.0 / math.sqrt(G_val * M_tot / (R_tot ** 3))
    twopi_u = 2.0 * math.pi * 1e-6

    def shoot_l1(nu_uHz):
        s2 = (twopi_u * nu_uHz * inv_wdyn) ** 2
        y00 = 1.0; y01 = 0.0
        y10 = c1v[0] * s2; y11 = 0.0
        y20 = 0.0; y21 = 1.0
        y30 = 0.0; y31 = 1.0
        for i in range(Mm1):
            dx = dxs[i]; hdx = 0.5 * dx; dx6 = dx / 6.0
            ix0 = inv_x[i]; vg0 = Vg[i]; a0 = As[i]; u0 = Uv[i]; cs0 = c1v[i] * s2
            ixm = ixm_l[i]; vgm = vgm_l[i]; am = asm_l[i]; um = uvm_l[i]; csm = c1m_l[i] * s2
            ix1 = inv_x[i + 1]; vg1 = Vg[i + 1]; a1 = As[i + 1]; u1 = Uv[i + 1]; cs1 = c1v[i + 1] * s2

            c0_01 = 2.0 / cs0 - vg0; c0_00 = vg0 - 3.0; c0_10 = cs0 - a0
            c0_11 = a0 - u0 + 1.0; c0_22 = 1.0 - u0; c0_32 = 2.0 - u0 * vg0
            k1_00 = (c0_00 * y00 + c0_01 * y10 + vg0 * y20) * ix0
            k1_01 = (c0_00 * y01 + c0_01 * y11 + vg0 * y21) * ix0
            k1_10 = (c0_10 * y00 + c0_11 * y10 - a0 * y20) * ix0
            k1_11 = (c0_10 * y01 + c0_11 * y11 - a0 * y21) * ix0
            k1_20 = (c0_22 * y20 + y30) * ix0
            k1_21 = (c0_22 * y21 + y31) * ix0
            k1_30 = (u0 * a0 * y00 + u0 * vg0 * y10 + c0_32 * y20 - u0 * y30) * ix0
            k1_31 = (u0 * a0 * y01 + u0 * vg0 * y11 + c0_32 * y21 - u0 * y31) * ix0

            z00 = y00 + hdx * k1_00; z01 = y01 + hdx * k1_01
            z10 = y10 + hdx * k1_10; z11 = y11 + hdx * k1_11
            z20 = y20 + hdx * k1_20; z21 = y21 + hdx * k1_21
            z30 = y30 + hdx * k1_30; z31 = y31 + hdx * k1_31
            cm_01 = 2.0 / csm - vgm; cm_00 = vgm - 3.0; cm_10 = csm - am
            cm_11 = am - um + 1.0; cm_22 = 1.0 - um; cm_32 = 2.0 - um * vgm
            k2_00 = (cm_00 * z00 + cm_01 * z10 + vgm * z20) * ixm
            k2_01 = (cm_00 * z01 + cm_01 * z11 + vgm * z21) * ixm
            k2_10 = (cm_10 * z00 + cm_11 * z10 - am * z20) * ixm
            k2_11 = (cm_10 * z01 + cm_11 * z11 - am * z21) * ixm
            k2_20 = (cm_22 * z20 + z30) * ixm
            k2_21 = (cm_22 * z21 + z31) * ixm
            k2_30 = (um * am * z00 + um * vgm * z10 + cm_32 * z20 - um * z30) * ixm
            k2_31 = (um * am * z01 + um * vgm * z11 + cm_32 * z21 - um * z31) * ixm

            z00 = y00 + hdx * k2_00; z01 = y01 + hdx * k2_01
            z10 = y10 + hdx * k2_10; z11 = y11 + hdx * k2_11
            z20 = y20 + hdx * k2_20; z21 = y21 + hdx * k2_21
            z30 = y30 + hdx * k2_30; z31 = y31 + hdx * k2_31
            k3_00 = (cm_00 * z00 + cm_01 * z10 + vgm * z20) * ixm
            k3_01 = (cm_00 * z01 + cm_01 * z11 + vgm * z21) * ixm
            k3_10 = (cm_10 * z00 + cm_11 * z10 - am * z20) * ixm
            k3_11 = (cm_10 * z01 + cm_11 * z11 - am * z21) * ixm
            k3_20 = (cm_22 * z20 + z30) * ixm
            k3_21 = (cm_22 * z21 + z31) * ixm
            k3_30 = (um * am * z00 + um * vgm * z10 + cm_32 * z20 - um * z30) * ixm
            k3_31 = (um * am * z01 + um * vgm * z11 + cm_32 * z21 - um * z31) * ixm

            z00 = y00 + dx * k3_00; z01 = y01 + dx * k3_01
            z10 = y10 + dx * k3_10; z11 = y11 + dx * k3_11
            z20 = y20 + dx * k3_20; z21 = y21 + dx * k3_21
            z30 = y30 + dx * k3_30; z31 = y31 + dx * k3_31
            c1_01 = 2.0 / cs1 - vg1; c1_00 = vg1 - 3.0; c1_10 = cs1 - a1
            c1_11 = a1 - u1 + 1.0; c1_22 = 1.0 - u1; c1_32 = 2.0 - u1 * vg1
            k4_00 = (c1_00 * z00 + c1_01 * z10 + vg1 * z20) * ix1
            k4_01 = (c1_00 * z01 + c1_01 * z11 + vg1 * z21) * ix1
            k4_10 = (c1_10 * z00 + c1_11 * z10 - a1 * z20) * ix1
            k4_11 = (c1_10 * z01 + c1_11 * z11 - a1 * z21) * ix1
            k4_20 = (c1_22 * z20 + z30) * ix1
            k4_21 = (c1_22 * z21 + z31) * ix1
            k4_30 = (u1 * a1 * z00 + u1 * vg1 * z10 + c1_32 * z20 - u1 * z30) * ix1
            k4_31 = (u1 * a1 * z01 + u1 * vg1 * z11 + c1_32 * z21 - u1 * z31) * ix1

            y00 += dx6 * (k1_00 + 2.0 * (k2_00 + k3_00) + k4_00)
            y01 += dx6 * (k1_01 + 2.0 * (k2_01 + k3_01) + k4_01)
            y10 += dx6 * (k1_10 + 2.0 * (k2_10 + k3_10) + k4_10)
            y11 += dx6 * (k1_11 + 2.0 * (k2_11 + k3_11) + k4_11)
            y20 += dx6 * (k1_20 + 2.0 * (k2_20 + k3_20) + k4_20)
            y21 += dx6 * (k1_21 + 2.0 * (k2_21 + k3_21) + k4_21)
            y30 += dx6 * (k1_30 + 2.0 * (k2_30 + k3_30) + k4_30)
            y31 += dx6 * (k1_31 + 2.0 * (k2_31 + k3_31) + k4_31)
            if (i & 15) == 15:
                nm0 = math.sqrt(y00 * y00 + y10 * y10 + y20 * y20 + y30 * y30)
                inv0 = 1.0 / max(nm0, 1e-30)
                y00 *= inv0; y10 *= inv0; y20 *= inv0; y30 *= inv0
                dot = y00 * y01 + y10 * y11 + y20 * y21 + y30 * y31
                y01 -= dot * y00; y11 -= dot * y10; y21 -= dot * y20; y31 -= dot * y30
                nm1 = math.sqrt(y01 * y01 + y11 * y11 + y21 * y21 + y31 * y31)
                inv1 = 1.0 / max(nm1, 1e-30)
                y01 *= inv1; y11 *= inv1; y21 *= inv1; y31 *= inv1
        b00 = y10 - y00 - y20; b01 = y11 - y01 - y21
        b10 = y30 + 2.0 * y20; b11 = y31 + 2.0 * y21
        det = b00 * b11 - b01 * b10
        sc = math.sqrt((b00 * b00 + b10 * b10) * (b01 * b01 + b11 * b11))
        return det / max(sc, 1e-30)

    nus = np.linspace(nu_lo, nu_hi, n_scan)
    v1 = [shoot_l1(float(nu)) for nu in nus]
    nu1 = np.array([
        brentq(shoot_l1, float(nus[k]), float(nus[k + 1]), xtol=1e-4)
        for k in range(len(nus) - 1) if v1[k] * v1[k + 1] < 0
    ])
    rv_vals = []
    for f0, d02 in pairs_uHz:
        lo = nu1[(nu1 < f0) & (f0 - nu1 < 100.0) & (f0 - nu1 > 30.0)]
        hi = nu1[(nu1 > f0) & (nu1 - f0 < 100.0) & (nu1 - f0 > 30.0)]
        if len(lo) and len(hi):
            rv_vals.append(float(d02 / (hi[0] - lo[-1])))
    return {
        "r_02_RV_mean": float(np.mean(rv_vals)) if rv_vals else None,
        "r_02_RV_low_n_15_19": float(np.mean(rv_vals[:5])) if len(rv_vals) >= 10 else None,
        "r_02_RV_high_n_21_25": float(np.mean(rv_vals[-5:])) if len(rv_vals) >= 10 else None,
        "n_rv_pairs": len(rv_vals),
    }


def pair_rms_vs_bison(model_pairs, bison_pairs):
    """Order-matched RMS residual in dnu_02 (uHz) and r_02 vs BiSON Table 3 (11 pairs)."""
    if len(model_pairs) != len(bison_pairs):
        # Match by nearest nu0 within 40 uHz
        diffs = []
        for bp in bison_pairs:
            best = min(model_pairs, key=lambda mp: abs(mp[0] - bp["nu0_uHz"]))
            if abs(best[0] - bp["nu0_uHz"]) < 45.0:
                diffs.append(best[1] - bp["d02_uHz"])
        diffs = np.array(diffs)
    else:
        diffs = np.array([mp[1] - bp["d02_uHz"] for mp, bp in zip(model_pairs, bison_pairs)])
    return float(np.sqrt(np.mean(diffs ** 2))), [round(float(x), 3) for x in diffs]


def _inv_monotonic(val, x_arr, y_arr):
    if val < y_arr.min():
        sl = (y_arr[-1] - y_arr[-2]) / (x_arr[-1] - x_arr[-2])
        return float(x_arr[-1] + (val - y_arr[-1]) / sl)
    if val > y_arr.max():
        sl = (y_arr[1] - y_arr[0]) / (x_arr[1] - x_arr[0])
        return float(x_arr[0] + (val - y_arr[0]) / sl)
    return float(np.interp(val, y_arr[::-1], x_arr[::-1]))


def run_all():
    t0 = time.time()
    out_dir = os.path.join(here, "outputs")
    sol = json.load(open(os.path.join(out_dir, "solar_results.json")))
    m120 = sm.build_mass_mesh(120)

    # 1. Load observed BiSON quiet-Sun & intermediate-activity frequencies (Broomhall+2009)
    bison = load_bison_observations(os.path.join(here, "data", "bison_broomhall2009_table3.csv"))
    bq = bison["quiet_sun_table3"]
    r02_bison = bq["r_02_lin"]
    r02_bison_med = bq["r_02_med"]
    print(f"[{time.time()-t0:5.1f}s] BiSON Table 3 (quiet Sun, n={bq['n_pairs']}): "
          f"Dnu_lin={bq['Delta_nu_lin_uHz']:.3f}, <d02>={bq['delta_nu_02_uHz']:.4f}+/-{bq['sigma_delta_nu_02_uHz']:.4f} uHz, "
          f"r02_lin={r02_bison:.6f}+/-{bq['sigma_r_02_lin_stat']:.6f}, r02_med={r02_bison_med:.6f}, "
          f"r02_RV={bq['r_02_RV_mean']:.6f} | act shift(T2-T3)={bison['delta_r_02_activity_lin']:+.6f}", flush=True)

    # 2. Full 2482-point Christensen-Dalsgaard Model S benchmark (M=1200 and M=2400)
    arr = np.loadtxt(os.path.join(here, "data", "modelS_cptrho.dat"), comments="#")[::-1]
    r_s = arr[:, 0] * sm.R_SUN_MS
    rho_s = arr[:, 2]; P_s = arr[:, 3]; G1_s = arr[:, 4]
    m_s = np.concatenate([[0.0], np.cumsum(4.0 * math.pi * 0.5 * (r_s[:-1]**2 * rho_s[:-1] + r_s[1:]**2 * rho_s[1:]) * np.diff(r_s))])
    m_s *= sm.M_SUN_MS / m_s[-1]
    x_ms, Vg_ms, As_ms, U_ms, c1_ms, cs_ms = structure_coeffs_single(
        r_s, m_s, P_s, rho_s, G1_s, sm.G0_CGS, sm.R_SUN_MS, sm.M_SUN_MS, x_min=0.002, x_max=1.0008
    )
    ms_1200 = solve_modes_l0_l2(x_ms, Vg_ms, As_ms, U_ms, c1_ms, cs_ms, sm.G0_CGS, sm.M_SUN_MS, sm.R_SUN_MS, M=1200)
    ms_rv = solve_modes_l1_rv(x_ms, Vg_ms, As_ms, U_ms, c1_ms, cs_ms, sm.G0_CGS, sm.M_SUN_MS, sm.R_SUN_MS, ms_1200["pairs_uHz"], M=1200)
    ms_1200.update(ms_rv)
    ms_2400 = solve_modes_l0_l2(x_ms, Vg_ms, As_ms, U_ms, c1_ms, cs_ms, sm.G0_CGS, sm.M_SUN_MS, sm.R_SUN_MS, M=2400)
    ms_rms_uHz, ms_diffs = pair_rms_vs_bison(ms_1200["pairs_uHz"], bq["pairs"])
    ms_1200["pair_rms_d02_vs_BiSON_uHz"] = ms_rms_uHz
    ms_1200["pair_rms_r02_vs_BiSON"] = ms_rms_uHz / ms_1200["Delta_nu_lin_uHz"]
    ms_1200["pair_diffs_vs_BiSON_uHz"] = ms_diffs
    ms_1200["M2400_check"] = {
        "Delta_nu_lin_uHz": ms_2400["Delta_nu_lin_uHz"],
        "delta_nu_02_uHz": ms_2400["delta_nu_02_uHz"],
        "r_02_4th_lin": ms_2400["r_02_4th_lin"],
        "rel_diff_r02_M1200_vs_M2400": abs(ms_1200["r_02_4th_lin"] - ms_2400["r_02_4th_lin"]) / ms_2400["r_02_4th_lin"],
    }
    print(f"[{time.time()-t0:5.1f}s] Model S (2482-pt, M=1200): Dnu_lin={ms_1200['Delta_nu_lin_uHz']:.3f}, "
          f"<d02>={ms_1200['delta_nu_02_uHz']:.4f} uHz, r02_lin={ms_1200['r_02_4th_lin']:.6f} "
          f"(M=2400: {ms_2400['r_02_4th_lin']:.6f}, diff={100*ms_1200['M2400_check']['rel_diff_r02_M1200_vs_M2400']:.3f}%, "
          f"pair RMS vs BiSON={ms_rms_uHz:.3f} uHz)", flush=True)

    # 3. (L_sun, R_sun)-recalibrated constant-G age clock (n_main_steps=36 for exact match with benchmarks)
    clock_rows = []
    for row in sol["age_clock_recalibrated"]:
        tg = row["t_Gyr"]
        if tg in (3.5, 4.0, sm.T_SUN_GYR, 5.5, 6.5, 7.0, 8.0, 9.0):
            d, aux, X, _ = sm.evolve_sun(
                m120, Y0=row["Y_0"], Z0=0.0196, alpha_MLT=row["alpha_MLT"],
                opacity_mode="opal_gs98", f_kappa=1.0, dG_G=0.0, t_end_Gyr=tg,
                n_main_steps=36, resolve_step=False
            )
            x, Vg, As, U, c1, cs, Mt, Rt = build_stitched_star(m120, aux, X, 0.0196, row["alpha_MLT"])
            md = solve_modes_l0_l2(x, Vg, As, U, c1, cs, sm.G0_CGS, Mt, Rt, M=1200)
            clock_rows.append({"t_Gyr": tg, "r_02_cut05_asymp": d["r_02_cut05"], **md})
            print(f"[{time.time()-t0:5.1f}s] Clock Z=0.0196 t={tg:6.4f} Gyr: Dnu_lin={md['Delta_nu_lin_uHz']:.3f}, "
                  f"d02={md['delta_nu_02_uHz']:.4f}, r02_lin={md['r_02_4th_lin']:.6f} (n={md['n_pairs']})", flush=True)

    ct = np.array([r["t_Gyr"] for r in clock_rows])
    cr_lin = np.array([r["r_02_4th_lin"] for r in clock_rows])
    cr_med = np.array([r["r_02_4th"] for r in clock_rows])
    p2_lin = np.polyfit(ct[:6], cr_lin[:6], 2)
    dr02_dt_lin = float(p2_lin[1] + 2.0 * p2_lin[0] * sm.T_SUN_GYR)
    p2_med = np.polyfit(ct[:6], cr_med[:6], 2)
    dr02_dt_med = float(p2_med[1] + 2.0 * p2_med[0] * sm.T_SUN_GYR)
    r02_clock_null_lin = float(cr_lin[list(ct).index(sm.T_SUN_GYR)])
    print(f"Converged 4th-order calibrated slopes: dr02_lin/dt={dr02_dt_lin:.6f} /Gyr, "
          f"dr02_med/dt={dr02_dt_med:.6f} /Gyr", flush=True)

    # 4. Method B benchmarks (Z_0 = 0.0196)
    bm_modes = {}
    null_M2400 = None
    egsm_M2400 = None
    for lbl, v in sol["benchmarks_methodB_recal"].items():
        d, aux, X, _ = sm.evolve_sun(
            m120, Y0=v["Y_0"], Z0=0.0196, alpha_MLT=v["alpha_MLT"],
            opacity_mode="opal_gs98", f_kappa=1.0, dG_G=v["dG_G"], t_step_Myr=v["t_step_Myr"],
            t_end_Gyr=sm.T_SUN_GYR, n_main_steps=36, resolve_step=(v["dG_G"] != 0.0), n_step_sub=12
        )
        x, Vg, As, U, c1, cs, Mt, Rt = build_stitched_star(m120, aux, X, 0.0196, v["alpha_MLT"])
        md = solve_modes_l0_l2(x, Vg, As, U, c1, cs, sm.G0_CGS, Mt, Rt, M=1200)
        md.update(solve_modes_l1_rv(x, Vg, As, U, c1, cs, sm.G0_CGS, Mt, Rt, md["pairs_uHz"], M=1200))
        if lbl == "Null (const G)":
            null_M2400 = solve_modes_l0_l2(x, Vg, As, U, c1, cs, sm.G0_CGS, Mt, Rt, M=2400)
        elif lbl == "EGSM (+4%, 73 Myr)":
            egsm_M2400 = solve_modes_l0_l2(x, Vg, As, U, c1, cs, sm.G0_CGS, Mt, Rt, M=2400)
        rms_uHz, diffs_uHz = pair_rms_vs_bison(md["pairs_uHz"], bq["pairs"])
        md["pair_rms_d02_vs_BiSON_uHz"] = rms_uHz
        md["pair_rms_r02_vs_BiSON"] = rms_uHz / md["Delta_nu_lin_uHz"]
        md["pair_diffs_vs_BiSON_uHz"] = diffs_uHz
        bm_modes[lbl] = md

    r02_null_lin = bm_modes["Null (const G)"]["r_02_4th_lin"]
    r02_null_med = bm_modes["Null (const G)"]["r_02_4th"]
    for lbl, v in sol["benchmarks_methodB_recal"].items():
        md = bm_modes[lbl]
        dt_lin = float((md["r_02_4th_lin"] - r02_null_lin) / dr02_dt_lin) if v["dG_G"] != 0.0 else 0.0
        dt_nl = float(_inv_monotonic(md["r_02_4th_lin"], ct, cr_lin) - _inv_monotonic(r02_null_lin, ct, cr_lin)) if v["dG_G"] != 0.0 else 0.0
        dt_asymp = float(v["dt_seis_r02_cut05_lin_Gyr"]) if v["dG_G"] != 0.0 else 0.0
        md.update({
            "dr_02_vs_null_lin": float(md["r_02_4th_lin"] - r02_null_lin),
            "dr_02_vs_BiSON_lin": float(md["r_02_4th_lin"] - r02_bison),
            "dr_02_vs_BiSON_med": float(md["r_02_4th"] - r02_bison_med),
            "dt_4th_lin_Gyr": dt_lin,
            "dt_4th_nl_Gyr": dt_nl,
            "t_pred_4th_lin_Gyr": float(sm.T_SUN_GYR + dt_lin),
            "t_pred_4th_nl_Gyr": float(sm.T_SUN_GYR + dt_nl),
            "dt_asymp_r02_cut05_lin_Gyr": dt_asymp,
        })
        print(f"[{time.time()-t0:5.1f}s] MethodB {lbl:24s}: r02_lin={md['r_02_4th_lin']:.6f} "
              f"(vs BiSON {md['dr_02_vs_BiSON_lin']:+.6f}), dt_lin={dt_lin:+.3f} Gyr, dt_nl={dt_nl:+.3f} Gyr, "
              f"pair_RMS={md['pair_rms_d02_vs_BiSON_uHz']:.3f} uHz", flush=True)

    # 5. Low-Z (Z_0 = 0.0150) Method B benchmarks
    bm_modes_lowZ = {}
    for lbl, v in sol["benchmarks_methodB_lowZ"].items():
        d, aux, X, _ = sm.evolve_sun(
            m120, Y0=v["Y_0"], Z0=0.015, alpha_MLT=v["alpha_MLT"],
            opacity_mode="opal_gs98", f_kappa=1.0, dG_G=v["dG_G"], t_step_Myr=v["t_step_Myr"],
            t_end_Gyr=sm.T_SUN_GYR, n_main_steps=36, resolve_step=(v["dG_G"] != 0.0), n_step_sub=12
        )
        x, Vg, As, U, c1, cs, Mt, Rt = build_stitched_star(m120, aux, X, 0.015, v["alpha_MLT"])
        md = solve_modes_l0_l2(x, Vg, As, U, c1, cs, sm.G0_CGS, Mt, Rt, M=1200)
        rms_uHz, diffs_uHz = pair_rms_vs_bison(md["pairs_uHz"], bq["pairs"])
        md["pair_rms_d02_vs_BiSON_uHz"] = rms_uHz
        md["pair_rms_r02_vs_BiSON"] = rms_uHz / md["Delta_nu_lin_uHz"]
        md["pair_diffs_vs_BiSON_uHz"] = diffs_uHz
        md["dr_02_vs_BiSON_lin"] = float(md["r_02_4th_lin"] - r02_bison)
        bm_modes_lowZ[lbl] = md
        print(f"[{time.time()-t0:5.1f}s] Low-Z   {lbl:24s}: r02_lin={md['r_02_4th_lin']:.6f} "
              f"(vs BiSON {md['dr_02_vs_BiSON_lin']:+.6f}), pair_RMS={rms_uHz:.3f} uHz", flush=True)

    # 6. Full 13-point Method B scan_dG (-4% to +14% at 130 Myr) for exact 2D upper limits!
    scan_modes = []
    for row in sol["scan_dG"]:
        dg = float(row["dG_G"])
        d, aux, X, _ = sm.evolve_sun(
            m120, Y0=row["B_Y0"], Z0=0.0196, alpha_MLT=row["B_alpha_MLT"],
            opacity_mode="opal_gs98", f_kappa=1.0, dG_G=dg, t_step_Myr=(130.0 if dg != 0.0 else 0.0),
            t_end_Gyr=sm.T_SUN_GYR, n_main_steps=36, resolve_step=(dg != 0.0), n_step_sub=12
        )
        x, Vg, As, U, c1, cs, Mt, Rt = build_stitched_star(m120, aux, X, 0.0196, row["B_alpha_MLT"])
        md = solve_modes_l0_l2(x, Vg, As, U, c1, cs, sm.G0_CGS, Mt, Rt, M=1200)
        dr_null = float(md["r_02_4th_lin"] - r02_null_lin) if dg != 0.0 else 0.0
        dt_lin = float(dr_null / dr02_dt_lin) if dg != 0.0 else 0.0
        dt_nl = float(_inv_monotonic(md["r_02_4th_lin"], ct, cr_lin) - _inv_monotonic(r02_null_lin, ct, cr_lin)) if dg != 0.0 else 0.0
        scan_modes.append({
            "dG_G": dg,
            "Delta_nu_lin_uHz": md["Delta_nu_lin_uHz"],
            "delta_nu_02_uHz": md["delta_nu_02_uHz"],
            "r_02_4th_lin": md["r_02_4th_lin"],
            "r_02_4th": md["r_02_4th"],
            "n_pairs": md["n_pairs"],
            "dr_02_vs_null_lin": dr_null,
            "dr_02_vs_BiSON_lin": float(md["r_02_4th_lin"] - r02_bison),
            "dt_4th_lin_Gyr": dt_lin,
            "dt_4th_nl_Gyr": dt_nl,
        })
        print(f"[{time.time()-t0:5.1f}s] scan dG={dg:+.2f}: r02_lin={md['r_02_4th_lin']:.6f}, "
              f"vs_BiSON={md['r_02_4th_lin']-r02_bison:+.6f}, dt_lin={dt_lin:+.3f}, dt_nl={dt_nl:+.3f} (n={md['n_pairs']})", flush=True)

    # 6b. Stellar mass-mesh convergence of 4th-order r_02 (N_shells = 80, 120, 240)
    conv_mesh_4th = []
    for cm in sol["convergence_mesh_methodB"]:
        nsh = int(cm["N_shells"])
        m_sh = sm.build_mass_mesh(nsh)
        Yn, an, _ = sm.calibrate_solar_params(
            m_sh, Z0=0.0196, opacity_mode="opal_gs98", f_kappa=1.0,
            dG_G=0.0, t_step_Myr=0.0, n_main_steps=24, Y_init=cm["Null_Y0"], a_init=1.79, max_it=4
        )
        Y5, a5, _ = sm.calibrate_solar_params(
            m_sh, Z0=0.0196, opacity_mode="opal_gs98", f_kappa=1.0,
            dG_G=0.05, t_step_Myr=130.0, n_main_steps=24, Y_init=cm["B5_Y0"], a_init=2.09, max_it=4
        )
        row_c = {"N_shells": nsh}
        for tag, Y_, a_, dg_, ts_ in [("Null", Yn, an, 0.0, 0.0), ("B5", Y5, a5, 0.05, 130.0)]:
            d_, aux_, X_, _ = sm.evolve_sun(
                m_sh, Y0=Y_, Z0=0.0196, alpha_MLT=a_, opacity_mode="opal_gs98", f_kappa=1.0,
                dG_G=dg_, t_step_Myr=ts_, t_end_Gyr=sm.T_SUN_GYR, n_main_steps=36,
                resolve_step=(dg_ != 0.0), n_step_sub=12
            )
            x_, Vg_, As_, U_, c1_, cs_, Mt_, Rt_ = build_stitched_star(m_sh, aux_, X_, 0.0196, a_)
            md_ = solve_modes_l0_l2(x_, Vg_, As_, U_, c1_, cs_, sm.G0_CGS, Mt_, Rt_, M=1200)
            row_c[f"{tag}_Dnu_lin"] = md_["Delta_nu_lin_uHz"]
            row_c[f"{tag}_d02"] = md_["delta_nu_02_uHz"]
            row_c[f"{tag}_r02_lin"] = md_["r_02_4th_lin"]
        row_c["dr02_B5_vs_Null"] = float(row_c["B5_r02_lin"] - row_c["Null_r02_lin"])
        conv_mesh_4th.append(row_c)
        print(f"[{time.time()-t0:5.1f}s] Mesh N={nsh:3d}: Null r02={row_c['Null_r02_lin']:.6f}, "
              f"+5% r02={row_c['B5_r02_lin']:.6f}, dr02={row_c['dr02_B5_vs_Null']:+.6f}", flush=True)

    # 7. Explicit BiSON model-data error budget
    sig_stat = bq["sigma_r_02_lin_stat"]
    sig_surf_act = 0.30 * abs(dr02_dt_lin)  # Betrisey+2024 0.30 Gyr mapped onto converged 4th-order slope
    off_gs98_band = abs(r02_null_lin - r02_bison)
    sig_tilt_gs98 = bm_modes["Null (const G)"]["pair_rms_r02_vs_BiSON"]
    off_lowZ_band = abs(bm_modes_lowZ["Null (const G)"]["r_02_4th_lin"] - r02_bison)
    off_Z_spread = abs(bm_modes_lowZ["Null (const G)"]["r_02_4th_lin"] - r02_null_lin)
    sig_mod_combined = math.hypot(sig_tilt_gs98, off_lowZ_band)
    sig_tot_fid = math.sqrt(sig_stat**2 + sig_surf_act**2 + sig_mod_combined**2)
    sig_tot_maxZ = math.sqrt(sig_stat**2 + sig_surf_act**2 + sig_tilt_gs98**2 + off_Z_spread**2)
    sig_tot_tilt_only = math.sqrt(sig_stat**2 + sig_surf_act**2 + sig_tilt_gs98**2)

    error_budget = {
        "r02_obs_BiSON_lin": r02_bison,
        "r02_obs_BiSON_med": r02_bison_med,
        "r02_null_GS98_lin": r02_null_lin,
        "r02_null_lowZ_lin": bm_modes_lowZ["Null (const G)"]["r_02_4th_lin"],
        "r02_ModelS_lin": ms_1200["r_02_4th_lin"],
        "dr02_dt_4th_lin_per_Gyr": dr02_dt_lin,
        "sigma_r02_stat": sig_stat,
        "delta_r02_act_BiSON_T2_T3": abs(bison["delta_r_02_activity_lin"]),
        "sigma_r02_surf_act_Betr30": sig_surf_act,
        "offset_r02_GS98_band_mean": off_gs98_band,
        "offset_t_GS98_band_mean_Gyr": off_gs98_band / abs(dr02_dt_lin),
        "sigma_r02_tilt_GS98_pair_RMS": sig_tilt_gs98,
        "sigma_t_tilt_GS98_Gyr": sig_tilt_gs98 / abs(dr02_dt_lin),
        "offset_r02_lowZ_band_mean": off_lowZ_band,
        "offset_t_lowZ_band_mean_Gyr": off_lowZ_band / abs(dr02_dt_lin),
        "spread_r02_GS98_to_lowZ": off_Z_spread,
        "spread_t_GS98_to_lowZ_Gyr": off_Z_spread / abs(dr02_dt_lin),
        "sigma_r02_mod_combined": sig_mod_combined,
        "sigma_t_mod_combined_Gyr": sig_mod_combined / abs(dr02_dt_lin),
        "sigma_r02_tot_fiducial": sig_tot_fid,
        "sigma_t_tot_fiducial_Gyr": sig_tot_fid / abs(dr02_dt_lin),
        "sigma_r02_tot_tilt_only": sig_tot_tilt_only,
        "sigma_t_tot_tilt_only_Gyr": sig_tot_tilt_only / abs(dr02_dt_lin),
        "sigma_r02_tot_maxZ": sig_tot_maxZ,
        "sigma_t_tot_maxZ_Gyr": sig_tot_maxZ / abs(dr02_dt_lin),
        "M2400_convergence_Null_rel_r02": abs(r02_null_lin - null_M2400["r_02_4th_lin"]) / null_M2400["r_02_4th_lin"],
        "M2400_convergence_EGSM_rel_r02": abs(bm_modes["EGSM (+4%, 73 Myr)"]["r_02_4th_lin"] - egsm_M2400["r_02_4th_lin"]) / egsm_M2400["r_02_4th_lin"],
    }
    print(f"\nBiSON r02 Error Budget: stat={sig_stat:.6f}, Betr30={sig_surf_act:.5f} (0.300 Gyr), "
          f"GS98_tilt={sig_tilt_gs98:.5f} ({sig_tilt_gs98/abs(dr02_dt_lin):.3f} Gyr), "
          f"lowZ_off={off_lowZ_band:.5f} ({off_lowZ_band/abs(dr02_dt_lin):.3f} Gyr) => "
          f"sigma_mod={sig_mod_combined:.5f} ({sig_mod_combined/abs(dr02_dt_lin):.3f} Gyr), "
          f"sigma_tot_fid={sig_tot_fid:.5f} ({sig_tot_fid/abs(dr02_dt_lin):.3f} Gyr)", flush=True)

    out = {
        "bison_observations": bison,
        "modelS_4th_order_benchmark": ms_1200,
        "dr02_dt_4th_order_lin_per_Gyr": dr02_dt_lin,
        "dr02_dt_4th_order_cal_per_Gyr": dr02_dt_med,
        "r02_null_4th_order_lin": r02_null_lin,
        "r02_null_4th_order": r02_null_med,
        "bison_error_budget": error_budget,
        "clock_4th_order": clock_rows,
        "benchmarks_methodB_4th_order": bm_modes,
        "benchmarks_methodB_lowZ_4th_order": bm_modes_lowZ,
        "scan_dG_4th_order": scan_modes,
        "convergence_mesh_4th_order": conv_mesh_4th,
    }
    out_path = os.path.join(out_dir, "helioseismic_modes_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    run_all()
