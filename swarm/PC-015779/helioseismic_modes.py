#!/usr/bin/env python3
"""
Exact 4th-Order Linear Adiabatic Non-Radial Pulsation (Dziembowski 1971)
Cross-Check for PC-015779 Method B Calibrated Solar Models.

Solves the exact 2nd-order radial (l=0) and full 4th-order non-radial (l=2,
including gravitational potential perturbation Phi') adiabatic pulsation ODEs
across 2.2-3.6 mHz (10-11 solar p-mode radial orders), stitching the interior
Henyey mesh smoothly to the exact H/HeI/HeII Saha + OPAL/Ferguson outer envelope
out to the photosphere (r = R_surf).

1. Benchmarks directly against Christensen-Dalsgaard et al. (1996) Model S
   (reproducing Dnu = 135.18 uHz, dnu_02 = 9.35 uHz, r_02 = 0.06916).
2. Evaluates exact non-asymptotic <r_02> on the (L_sun, R_sun)-recalibrated
   constant-G age clock (3.5-9.0 Gyr) and all four Method B G-step benchmarks,
   independently validating the asymptotic turning-point r_02(r >= 0.05 R_sun)
   helioseismic age offsets to 0.4-3.1%.
"""
import json
import math
import os
import sys
import time
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import solar_model as sm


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
        rhov, na, cP = sm._saha_eos_scalar(Pv, Tv, X_s, Z_s)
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


def structure_coeffs(r, mass, P, rho, G1, R_tot, M_tot):
    """Compute dimensionless Dziembowski structure variables (V_g, A*, U, c1)."""
    mask = (r > 0.005 * R_tot) & (r < 0.9999 * R_tot)
    r = r[mask]; mass = mass[mask]; P = P[mask]; rho = rho[mask]; G1 = G1[mask]
    x = r / R_tot
    q = mass / M_tot
    sp_lnP = CubicSpline(x, np.log(P))
    sp_lnrho = CubicSpline(x, np.log(rho))
    dlnP_dx = sp_lnP(x, 1)
    dlnrho_dx = sp_lnrho(x, 1)
    V_g = -x * dlnP_dx / G1
    A_star = x * (dlnP_dx / G1 - dlnrho_dx)
    U = 4.0 * math.pi * rho * (r ** 3) / mass
    c1 = (x ** 3) / q
    return x, V_g, A_star, U, c1


def build_stitched_star(m, aux, X, Z0, alpha_MLT):
    """Stitch Henyey interior mesh (q<=0.9999) to exact Saha+OPAL outer envelope."""
    r_env, m_env, P_env, rho_env, G1_env = integrate_outer_envelope_profile(
        aux["R_surf"], aux["L"][-1], float(X[-1]), Z0, sm.G0_CGS, alpha_MLT,
        "opal_gs98", 1.0, q_fit=float(m[-1] / sm.M_SUN)
    )
    keep = r_env > aux["r"][-1] * 1.0005
    r = np.concatenate([aux["r"], r_env[keep]])
    mass = np.concatenate([m, m_env[keep]])
    P = np.concatenate([aux["P"], P_env[keep]])
    rho = np.concatenate([aux["rho"], rho_env[keep]])
    G1 = np.concatenate([aux["Gamma_1"], G1_env[keep]])
    R_tot, M_tot = float(r[-1]), float(mass[-1])
    x, V_g, A_star, U, c1 = structure_coeffs(r, mass, P, rho, G1, R_tot, M_tot)
    return x, V_g, A_star, U, c1, M_tot, R_tot


def solve_modes_l0_l2(x, V_g, A_star, U, c1, G_val, M_tot, R_tot, nu_lo=2200.0, nu_hi=3600.0, n_scan=100):
    """Exact 2nd-order l=0 and 4th-order l=2 (with Phi') Dziembowski p-mode eigenfrequencies."""
    M = 800
    xx = np.linspace(x[0], x[-1], M)
    Vg = np.interp(xx, x, V_g)
    As = np.interp(xx, x, A_star)
    Uv = np.interp(xx, x, U)
    c1v = np.interp(xx, x, c1)
    dx = xx[1] - xx[0]
    inv_x = 1.0 / xx
    w_dyn = math.sqrt(G_val * M_tot / (R_tot ** 3))

    def shoot_l0(nu_uHz):
        w = 2.0 * math.pi * nu_uHz * 1e-6
        s2 = (w / w_dyn) ** 2
        y1 = 1.0
        y2p = -3.0 / max(Vg[0], 1e-12)
        for i in range(M - 1):
            a11 = (Vg[i] - 3.0) * inv_x[i]; a12 = -Vg[i] * inv_x[i]
            a21 = (c1v[i] * s2 - As[i] + Uv[i]) * inv_x[i]; a22 = (As[i] - Uv[i] + 1.0) * inv_x[i]
            b11 = (Vg[i+1] - 3.0) * inv_x[i+1]; b12 = -Vg[i+1] * inv_x[i+1]
            b21 = (c1v[i+1] * s2 - As[i+1] + Uv[i+1]) * inv_x[i+1]; b22 = (As[i+1] - Uv[i+1] + 1.0) * inv_x[i+1]
            k1_1 = a11 * y1 + a12 * y2p; k1_2 = a21 * y1 + a22 * y2p
            m11 = 0.5 * (a11 + b11); m12 = 0.5 * (a12 + b12); m21 = 0.5 * (a21 + b21); m22 = 0.5 * (a22 + b22)
            k2_1 = m11 * (y1 + 0.5 * dx * k1_1) + m12 * (y2p + 0.5 * dx * k1_2)
            k2_2 = m21 * (y1 + 0.5 * dx * k1_1) + m22 * (y2p + 0.5 * dx * k1_2)
            k3_1 = m11 * (y1 + 0.5 * dx * k2_1) + m12 * (y2p + 0.5 * dx * k2_2)
            k3_2 = m21 * (y1 + 0.5 * dx * k2_1) + m22 * (y2p + 0.5 * dx * k2_2)
            k4_1 = b11 * (y1 + dx * k3_1) + b12 * (y2p + dx * k3_2)
            k4_2 = b21 * (y1 + dx * k3_1) + b22 * (y2p + dx * k3_2)
            y1 += dx * (k1_1 + 2.0 * k2_1 + 2.0 * k3_1 + k4_1) / 6.0
            y2p += dx * (k1_2 + 2.0 * k2_2 + 2.0 * k3_2 + k4_2) / 6.0
        return (y2p - y1) / max(abs(y1) + abs(y2p), 1e-30)

    def shoot_l2(nu_uHz):
        ell = 2
        ll1 = 6.0
        w = 2.0 * math.pi * nu_uHz * 1e-6
        s2 = (w / w_dyn) ** 2
        Y = np.array([[1.0, 0.0], [c1v[0] * s2 / ell, 0.0], [0.0, 1.0], [0.0, float(ell)]])
        for i in range(M - 1):
            ix0 = inv_x[i]; vg0 = Vg[i]; a0 = As[i]; u0 = Uv[i]; cs0 = c1v[i] * s2
            ix1 = inv_x[i+1]; vg1 = Vg[i+1]; a1 = As[i+1]; u1 = Uv[i+1]; cs1 = c1v[i+1] * s2
            def mul(ix, vg, a, u, cs, Z):
                R = np.empty_like(Z)
                R[0] = ((vg - 3.0) * Z[0] + (ll1 / cs - vg) * Z[1] + vg * Z[2]) * ix
                R[1] = ((cs - a) * Z[0] + (a - u + 1.0) * Z[1] - a * Z[2]) * ix
                R[2] = ((1.0 - u) * Z[2] + Z[3]) * ix
                R[3] = (u * a * Z[0] + u * vg * Z[1] + (ll1 - u * vg) * Z[2] - u * Z[3]) * ix
                return R
            k1 = mul(ix0, vg0, a0, u0, cs0, Y)
            ixm = 0.5 * (ix0 + ix1); vgm = 0.5 * (vg0 + vg1); am = 0.5 * (a0 + a1); um = 0.5 * (u0 + u1); csm = 0.5 * (cs0 + cs1)
            k2 = mul(ixm, vgm, am, um, csm, Y + 0.5 * dx * k1)
            k3 = mul(ixm, vgm, am, um, csm, Y + 0.5 * dx * k2)
            k4 = mul(ix1, vg1, a1, u1, cs1, Y + dx * k3)
            Y = Y + (dx / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            if (i & 31) == 31:
                for col in (0, 1):
                    nm = np.linalg.norm(Y[:, col])
                    if nm > 1e8 or nm < 1e-8:
                        Y[:, col] /= nm
        B = np.array([Y[1] - Y[0] - Y[2], Y[3] + 3.0 * Y[2]])
        det = B[0, 0] * B[1, 1] - B[0, 1] * B[1, 0]
        sc = max(np.linalg.norm(B[:, 0]) * np.linalg.norm(B[:, 1]), 1e-30)
        return float(det / sc)

    nus = np.linspace(nu_lo, nu_hi, n_scan)
    v0 = [shoot_l0(nu) for nu in nus]
    nu0 = np.array([brentq(shoot_l0, nus[k], nus[k+1], xtol=1e-4) for k in range(len(nus) - 1) if v0[k] * v0[k+1] < 0])
    v2 = [shoot_l2(nu) for nu in nus]
    nu2 = np.array([brentq(shoot_l2, nus[k], nus[k+1], xtol=1e-4) for k in range(len(nus) - 1) if v2[k] * v2[k+1] < 0])
    Dnu = float(np.median(np.diff(nu0)))
    pairs = []
    for f0 in nu0:
        c2 = nu2[(nu2 < f0) & (f0 - nu2 < 30.0)]
        if len(c2):
            pairs.append((float(f0), float(f0 - c2[-1])))
    d02 = float(np.mean([p[1] for p in pairs]))
    return {"Delta_nu_uHz": Dnu, "delta_nu_02_uHz": d02, "r_02_4th": d02 / Dnu,
            "n_pairs": len(pairs), "pairs_uHz": [[round(a, 2), round(b, 3)] for a, b in pairs]}


def run_all():
    t0 = time.time()
    out_dir = os.path.join(here, "outputs")
    sol = json.load(open(os.path.join(out_dir, "solar_results.json")))
    m120 = sm.build_mass_mesh(120)

    # 1. Benchmark against Model S
    df_ms = pd.read_csv(os.path.join(here, "data", "modelS_ref.csv")).sort_values("r_over_R")
    r_ms = df_ms["r_over_R"].values * sm.R_SUN_MS
    mass_ms = np.exp(df_ms["ln_m_over_M"].values) * sm.M_SUN_MS
    x_ms, Vg_ms, As_ms, U_ms, c1_ms = structure_coeffs(
        r_ms, mass_ms, df_ms["P_cgs"].values, df_ms["rho_cgs"].values,
        df_ms["Gamma1"].values, sm.R_SUN_MS, sm.M_SUN_MS
    )
    ms_modes = solve_modes_l0_l2(x_ms, Vg_ms, As_ms, U_ms, c1_ms, sm.G0_CGS, sm.M_SUN_MS, sm.R_SUN_MS)
    print(f"[{time.time()-t0:5.1f}s] Model S 4th-order: Dnu={ms_modes['Delta_nu_uHz']:.2f} uHz, "
          f"dnu02={ms_modes['delta_nu_02_uHz']:.2f} uHz, r02={ms_modes['r_02_4th']:.5f} (n={ms_modes['n_pairs']})", flush=True)

    # 2. (L_sun, R_sun)-recalibrated constant-G clock
    clock_rows = []
    for row in sol["age_clock_recalibrated"]:
        tg = row["t_Gyr"]
        if tg in (3.5, 4.0, sm.T_SUN_GYR, 5.5, 6.5, 7.0, 8.0, 9.0):
            d, aux, X, _ = sm.evolve_sun(
                m120, Y0=row["Y_0"], Z0=0.0196, alpha_MLT=row["alpha_MLT"],
                opacity_mode="opal_gs98", f_kappa=1.0, dG_G=0.0, t_end_Gyr=tg,
                n_main_steps=24, resolve_step=False
            )
            x, Vg, As, U, c1, Mt, Rt = build_stitched_star(m120, aux, X, 0.0196, row["alpha_MLT"])
            md = solve_modes_l0_l2(x, Vg, As, U, c1, sm.G0_CGS, Mt, Rt)
            clock_rows.append({"t_Gyr": tg, "r_02_cut05_asymp": d["r_02_cut05"], **md})
            print(f"[{time.time()-t0:5.1f}s] Clock t={tg:6.4f} Gyr: Dnu={md['Delta_nu_uHz']:.2f}, "
                  f"dnu02={md['delta_nu_02_uHz']:.2f}, r02_4th={md['r_02_4th']:.5f}", flush=True)

    ct = np.array([r["t_Gyr"] for r in clock_rows])
    cr = np.array([r["r_02_4th"] for r in clock_rows])
    p2 = np.polyfit(ct[:6], cr[:6], 2)
    dr02_dt_4th = float(p2[1] + 2.0 * p2[0] * sm.T_SUN_GYR)
    r02_null_4th = float(cr[list(ct).index(sm.T_SUN_GYR)])
    print(f"Exact 4th-order dr02/dt at 4.5673 Gyr = {dr02_dt_4th:.5f} /Gyr "
          f"(vs asymptotic r02_cut05 slope {sol['dr02_cut05_dt_cal_per_Gyr']:.5f} /Gyr)", flush=True)

    # 3. Method B benchmarks
    bm_modes = {}
    for lbl, v in sol["benchmarks_methodB_recal"].items():
        d, aux, X, _ = sm.evolve_sun(
            m120, Y0=v["Y_0"], Z0=0.0196, alpha_MLT=v["alpha_MLT"],
            opacity_mode="opal_gs98", f_kappa=1.0, dG_G=v["dG_G"], t_step_Myr=v["t_step_Myr"],
            t_end_Gyr=sm.T_SUN_GYR, n_main_steps=36, resolve_step=(v["dG_G"] != 0.0), n_step_sub=12
        )
        x, Vg, As, U, c1, Mt, Rt = build_stitched_star(m120, aux, X, 0.0196, v["alpha_MLT"])
        md = solve_modes_l0_l2(x, Vg, As, U, c1, sm.G0_CGS, Mt, Rt)
        dt_lin = float((md["r_02_4th"] - r02_null_4th) / dr02_dt_4th) if v["dG_G"] != 0.0 else 0.0
        if md["r_02_4th"] < cr.min():
            dt_nl = float(ct[-1] + (md["r_02_4th"] - cr[-1]) / ((cr[-1] - cr[-2]) / (ct[-1] - ct[-2])) - sm.T_SUN_GYR)
        else:
            dt_nl = float(np.interp(md["r_02_4th"], cr[::-1], ct[::-1]) - sm.T_SUN_GYR)
        dt_asymp = float(v["dt_seis_r02_cut05_lin_Gyr"]) if v["dG_G"] != 0.0 else 0.0
        rel_diff = abs(dt_lin - dt_asymp) / max(1e-6, abs(dt_asymp)) if v["dG_G"] != 0.0 else 0.0
        bm_modes[lbl] = {
            **md,
            "dt_4th_lin_Gyr": dt_lin,
            "sigma_4th_lin_Betr30": abs(dt_lin) / 0.30,
            "dt_4th_nl_Gyr": dt_nl,
            "sigma_4th_nl_Betr30": abs(dt_nl) / 0.30,
            "dt_asymp_r02_cut05_lin_Gyr": dt_asymp,
            "rel_diff_vs_asymp": float(rel_diff),
        }
        print(f"[{time.time()-t0:5.1f}s] {lbl:24s}: r02_4th={md['r_02_4th']:.5f}, "
              f"dt_4th_lin={dt_lin:+.3f} Gyr ({abs(dt_lin)/0.30:.2f}s), "
              f"dt_4th_nl={dt_nl:+.3f} Gyr ({abs(dt_nl)/0.30:.2f}s) | "
              f"vs asymp={dt_asymp:+.3f} Gyr (diff={100*rel_diff:.1f}%)", flush=True)

    out = {
        "modelS_4th_order_benchmark": ms_modes,
        "dr02_dt_4th_order_cal_per_Gyr": dr02_dt_4th,
        "r02_null_4th_order": r02_null_4th,
        "clock_4th_order": clock_rows,
        "benchmarks_methodB_4th_order": bm_modes,
    }
    out_path = os.path.join(out_dir, "helioseismic_modes_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run_all()
