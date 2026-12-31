#!/usr/bin/env python3
"""Additional diagnostics: KTH/Torroja tau_max, exact C0'(eps) closure, global ut(x) fit,
Coles delta_99 crossover Re_delta, 2D Musker-Coles PDE checks (tau^+ and attached-eddy TKE
advection), Samie (2018) fit-window sensitivity, and nonlinear channel & non-parallel ZPG
outer-defect BVP verifications of canonical RANS closures."""
import csv
import json
import re
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_bvp
from scipy.linalg import solve_banded
from scipy.optimize import brentq

HERE = Path(__file__).parent
DATA = HERE / "data"
OUT = HERE / "outputs"


def parse_tbl(path: Path, is_kth: bool):
    cols, rows = None, []
    key = "y/\\delta_{99}" if is_kth else "y/d99"
    with open(path) as f:
        for line in f:
            if line.startswith("%") and key in line and "y+" in line:
                cols = line.lstrip("%").split()
            elif not line.startswith("%") and line.strip():
                rows.append([float(x) for x in line.split()])
    a = np.array(rows)
    return {c: a[:, i] for i, c in enumerate(cols)}


def main():
    out = {"tau_near_wall_check": [], "C0p_closure_check": [], "global_ut_fit": []}
    for r in [2540, 3030, 3630, 4060]:
        d = parse_tbl(DATA / f"kth_vel_{r}_dns.prof", True)
        Y = d["y/\\delta_{99}"]
        tau = d["dU+/dy+"] - d["uv+"]
        i = int(np.argmin(np.abs(Y - 0.02)))
        im = int(np.argmax(tau))
        out["tau_near_wall_check"].append(
            dict(source="KTH", Re_theta=r, tau_max=float(tau[im]), Y_at_max=float(Y[im]), tau_at_Y002=float(tau[i]))
        )
    for r in [4000, 4500, 5000, 5500, 6000, 6500]:
        d = parse_tbl(DATA / f"Re_theta.{r}.prof", False)
        Y = d["y/d99"]
        tau = d["dumdy"] - d["uv"]
        i = int(np.argmin(np.abs(Y - 0.02)))
        im = int(np.argmax(tau))
        out["tau_near_wall_check"].append(
            dict(source="Torroja-hi", Re_theta=r, tau_max=float(tau[im]), Y_at_max=float(Y[im]), tau_at_Y002=float(tau[i]))
        )

    xd = np.loadtxt(DATA / "tbl.xdata", comments="%")
    x, ut, Ui, Ret, Retau, Cf, H = [xd[:, j] for j in range(7)]
    nu = 1.0 / 3500.0
    d99 = Retau * nu / ut
    th = Ret * nu / Ui
    ds = H * th
    Uip = Ui / ut
    Ds = ds * Uip
    eps = 1.0 / Uip
    kap = 0.384
    ReDs = Ds * ut / nu
    C0_Ds = Uip - np.log(ReDs) / kap

    s = json.loads((OUT / "summary.json").read_text())
    cn_map = {r["Re_theta"]: r["cn"] for r in s["all_13_profiles"] if r["source"] == "Torroja-hi"}

    for R0 in [4500, 5000, 5500, 6000]:
        i = int(np.argmin(np.abs(Ret - R0)))
        hw = 1600
        i0, i1 = max(0, i - hw), min(len(x) - 1, i + hw)
        c0p = float(np.polyfit(eps[i0:i1], C0_Ds[i0:i1], 1)[0])
        gp = float(np.polyfit(eps[i0:i1], ((1.0 - 1.0 / H) * Uip)[i0:i1], 1)[0])
        utp = float(np.polyfit(x[i0:i1], ut[i0:i1], 1)[0])
        b_xd = float(-d99[i] * (utp / ut[i]) * Uip[i] ** 2)
        G = float((1.0 - 1.0 / H[i]) * Uip[i])
        cn = cn_map[R0]
        I1 = float(Ds[i] / d99[i])
        ep = float(eps[i])
        A_cn = kap - (G + cn) * ep * (kap - ep)
        A_exact = A_cn + c0p * kap * ep**2
        out["C0p_closure_check"].append(
            dict(
                Re_theta=R0,
                hw=hw,
                C0_Delta_s=float(C0_Ds[i]),
                C0p=c0p,
                Gp=gp,
                A_cn=float(A_cn),
                C0p_term=float(c0p * kap * ep**2),
                beta_inf_xdata=b_xd,
                beta_inf_Acn=float(1.0 / (I1 * A_cn)),
                beta_inf_Acn_C0p=float(1.0 / (I1 * A_exact)),
            )
        )

    m = (Ret >= 4200) & (Ret <= 6400)
    p_ut = np.polyfit(np.log(x[m]), np.log(ut[m]), 2)
    dlnut_dx = (2.0 * p_ut[0] * np.log(x[m]) + p_ut[1]) / x[m]
    b_glob = -d99[m] * dlnut_dx * Uip[m] ** 2
    for R0 in [4500, 5000, 5500, 6000]:
        j = int(np.argmin(np.abs(Ret[m] - R0)))
        out["global_ut_fit"].append(dict(Re_theta=R0, beta_inf_global_logpoly2=float(b_glob[j])))

    Pi = 0.55
    Cw = 2.0 * Pi / kap
    C0_c = 4.17 + Cw
    I1_d = (1.0 + Pi) / kap
    Ui_cross = 100.0 * Cw
    lnRe_td_cross = kap * (Ui_cross - C0_c)
    out["coles_delta99_crossover"] = {
        "kappa": kap,
        "Pi": Pi,
        "Cw": float(Cw),
        "I1_delta": float(I1_d),
        "Uinf_plus_cross": float(Ui_cross),
        "log10_Re_tau_delta_cross": float(lnRe_td_cross / np.log(10.0)),
        "log10_Re_Delta_s_cross": float((lnRe_td_cross + np.log(I1_d)) / np.log(10.0)),
        "log10_Re_delta_cross": float((lnRe_td_cross + np.log(Ui_cross)) / np.log(10.0)),
    }

    # Exact 2D full-composite (Musker inner + Coles wake) numerical PDE verification
    yp_cal = np.concatenate([[0.0], np.geomspace(1e-3, 1e5, 20000)])
    def musker_b0_err(s_p):
        dU = (yp_cal**2 / kap + 1.0 / s_p) / (yp_cal**3 + yp_cal**2 / kap + 1.0 / s_p)
        return float(cumulative_trapezoid(dU, yp_cal, initial=0.0)[-1] - np.log(yp_cal[-1]) / kap - 4.17)
    s_opt = float(brentq(musker_b0_err, 1e-5, 0.1))
    z_grid = np.unique(np.concatenate([[0.0], np.geomspace(1e-10, 1.0, 25000), np.linspace(0.0, 1.0, 4001)]))

    def build_comp(R_val):
        yp = z_grid * R_val
        dU_in = (yp**2 / kap + 1.0 / s_opt) / (yp**3 + yp**2 / kap + 1.0 / s_opt)
        U_p = cumulative_trapezoid(dU_in, yp, initial=0.0) + (Pi / kap) * (1.0 - np.cos(np.pi * z_grid))
        dU_dz = R_val * dU_in + (Pi * np.pi / kap) * np.sin(np.pi * z_grid)
        Uip_c = float(U_p[-1])
        ds_d = float(np.trapezoid(1.0 - U_p / Uip_c, z_grid))
        th_d = float(np.trapezoid((U_p / Uip_c) * (1.0 - U_p / Uip_c), z_grid))
        return U_p, dU_dz, Uip_c, 1.0 / Uip_c, ds_d * Uip_c, (1.0 - th_d / ds_d) * Uip_c, th_d

    pde_check = []
    for lR in [3.3, 4.0, 6.0, 8.0]:
        R0 = 10.0**lR
        dR = R0 * 1e-4
        U0p, dU0z, Ui0, ep0, I10, G0, _ = build_comp(R0)
        Ump, _, Uim, epm, I1m, _, thm_d = build_comp(R0 - dR)
        Upp, _, Uip_, epp, I1p, _, thp_d = build_comp(R0 + dR)
        del0, delm, delp = R0 * Ui0, (R0 - dR) * Uim, (R0 + dR) * Uip_
        dx_c = (delp * thp_d - delm * thm_d) / (ep0**2)
        y0 = z_grid * del0
        Um = np.interp(y0, z_grid * delm, Ump * epm, right=1.0)
        Up = np.interp(y0, z_grid * delp, Upp * epp, right=1.0)
        dUdx = (Up - Um) / dx_c
        V0 = -cumulative_trapezoid(dUdx, y0, initial=0.0)
        adv_c = (del0 / ep0**2) * ((U0p * ep0) * dUdx + V0 * (dU0z * ep0 / del0))
        tau_pde = 1.0 + cumulative_trapezoid(adv_c, z_grid, initial=0.0)
        C0p_c = ((Uip_ - np.log((R0 + dR) * I1p) / kap) - (Uim - np.log((R0 - dR) * I1m) / kap)) / (epp - epm)
        A_ex_c = kap * (1.0 - G0 * ep0) + G0 * ep0**2 + C0p_c * kap * ep0**2
        ur_c = U0p / Ui0
        b_int_c = (ur_c**2 - 2.0 * ep0 / kap * ur_c + 2.0 * (ep0 / kap) ** 2) / (I10 * A_ex_c)
        b_loc_c = (ur_c**2) / (I10 * A_ex_c)
        i05 = int(np.argmin(np.abs(z_grid - 0.05)))
        i10 = int(np.argmin(np.abs(z_grid - 0.10)))
        ik = int(np.argmin(np.abs(z_grid - R0 ** (-0.5))))
        pde_check.append(
            dict(
                log10_Re_tau_delta=lR,
                tau_pde_at_z1=float(tau_pde[-1]),
                tau_pde_z005=float(tau_pde[i05]),
                tau_thm1_z005=float(1.0 - b_int_c[i05] * z_grid[i05]),
                tau_pde_z010=float(tau_pde[i10]),
                tau_thm1_z010=float(1.0 - b_int_c[i10] * z_grid[i10]),
                coles_wake_z010=float(-(Pi * np.pi**2 / (3.0 * (1.0 + Pi))) * z_grid[i10] ** 3),
                kaplun_a12_b_loc_pde=float(-adv_c[ik]),
                kaplun_a12_b_loc_thm1=float(b_loc_c[ik]),
                kaplun_a12_b_int_pde=float((1.0 - tau_pde[ik]) / z_grid[ik]),
                kaplun_a12_b_int_thm1=float(b_int_c[ik]),
            )
        )
    out["musker_coles_2d_pde_check"] = pde_check

    # Independent nonlinear outer-channel BVP verification of canonical RANS closures (Check 11)
    s_bvp = np.linspace(np.log(1e-6), 0.0, 800)
    Ym_bvp = np.exp(s_bvp)

    def richardson_s0(Y_arr, Xi_arr, kap_m, lam_m):
        i1 = int(np.argmin(np.abs(Y_arr - 1e-4)))
        i2 = int(np.argmin(np.abs(Y_arr - 1e-3)))
        f1 = (Xi_arr[i1] - 1.0 / kap_m) / Y_arr[i1]
        f2 = (Xi_arr[i2] - 1.0 / kap_m) / Y_arr[i2]
        r_fac = (Y_arr[i2] / Y_arr[i1]) ** (lam_m - 1.0)
        return float(f1), float((r_fac * f1 - f2) / (r_fac - 1.0))

    # (a) Spalart-Allmaras (1994)
    cb1, cb2, sig_sa, kap_sa, cw2, cw3 = 0.1355, 0.622, 2.0 / 3.0, 0.41, 0.3, 2.0
    cw1 = cb1 / kap_sa**2 + (1.0 + cb2) / sig_sa
    def sa_ode(s, y):
        g, q = y[0], y[1]
        Y_v = np.exp(s)
        r_v = np.minimum(np.where(1.0 - Y_v > 1e-12, g**2 / (kap_sa**2 * np.maximum(1.0 - Y_v, 1e-12)), 10.0), 10.0)
        g_w = r_v + cw2 * (r_v**6 - r_v)
        fw = g_w * ((1.0 + cw3**6) / (g_w**6 + cw3**6)) ** (1.0 / 6.0)
        dq = (-sig_sa * (cb1 * (1.0 - Y_v) - cw1 * fw * g**2) - g * q - (1.0 + cb2) * (g + q) ** 2) / g
        return np.vstack([q, dq])
    sol_sa = solve_bvp(sa_ode, lambda ya, yb: np.array([ya[0] - kap_sa, yb[0] + yb[1]]), s_bvp,
                       np.vstack([kap_sa * (1.0 - 0.5 * Ym_bvp), -0.5 * kap_sa * Ym_bvp]), tol=1e-10, max_nodes=20000)
    assert sol_sa.success
    s0_sa_1e4, s0_sa_rich = richardson_s0(np.exp(sol_sa.x), (1.0 - np.exp(sol_sa.x)) / sol_sa.y[0], kap_sa, 1.904)

    # (b) Wilcox k-omega (1988)
    bs, aw_p, bw, sigk_w, sigw_w = 0.09, 5.0 / 9.0, 0.075, 0.5, 0.5
    kap_w = np.sqrt((bw / bs - aw_p) * np.sqrt(bs) / sigw_w)
    k0_w, W0_w = 1.0 / np.sqrt(bs), 1.0 / (np.sqrt(bs) * kap_w)
    def kw_ode(s, y):
        k_v, qk, W_v, qw = y
        tau_v = 1.0 - np.exp(s)
        P_Y = W_v * tau_v**2 / k_v
        dqk = (-(P_Y - bs * k_v * W_v) / sigk_w - (qk / W_v - k_v * qw / W_v**2) * qk) * (W_v / k_v)
        rhs_w = aw_p * (W_v**2 * tau_v**2 / k_v**2) - bw * W_v**2
        dqw = qw + (-rhs_w / sigw_w - (qk / W_v - k_v * qw / W_v**2) * (qw - W_v) + (k_v / W_v) * (qw - W_v)) * (W_v / k_v)
        return np.vstack([qk, dqk, qw, dqw])
    sol_kw = solve_bvp(kw_ode, lambda ya, yb: np.array([ya[0] - k0_w, ya[2] - W0_w, yb[1], yb[3] - yb[2]]), s_bvp,
                       np.vstack([k0_w * (1.0 - 0.6 * Ym_bvp), -0.6 * k0_w * Ym_bvp, W0_w * (1.0 + 0.2 * Ym_bvp), 0.2 * W0_w * Ym_bvp]),
                       tol=1e-10, max_nodes=20000)
    assert sol_kw.success
    s0_kw_1e4, s0_kw_rich = richardson_s0(np.exp(sol_kw.x), (1.0 - np.exp(sol_kw.x)) * sol_kw.y[2] / sol_kw.y[0], kap_w, 2.0)

    # (c) Launder-Spalding k-epsilon (1974)
    Cmu, Ce1, Ce2, sigk_e, sige_e = 0.09, 1.44, 1.92, 1.0, 1.3
    kap_e = np.sqrt(sige_e * np.sqrt(Cmu) * (Ce2 - Ce1))
    k0_e, E0_e = 1.0 / np.sqrt(Cmu), 1.0 / kap_e
    def ke_ode(s, y):
        k_v, qk, E_v, qE = y
        tau_v = 1.0 - np.exp(s)
        D = Cmu * k_v**2 / E_v
        dD = Cmu * (2.0 * k_v * qk / E_v - k_v**2 * qE / E_v**2)
        P_Y = tau_v**2 / D
        dqk = (-sigk_e * (P_Y - E_v) - dD * qk) / D
        rhs_e = Ce1 * (E_v / k_v) * P_Y - Ce2 * E_v**2 / k_v
        dqE = qE + (-sige_e * rhs_e - dD * (qE - E_v) + D * (qE - E_v)) / D
        return np.vstack([qk, dqk, qE, dqE])
    sol_ke = solve_bvp(ke_ode, lambda ya, yb: np.array([ya[0] - k0_e, ya[2] - E0_e, yb[1], yb[3] - yb[2]]), s_bvp,
                       np.vstack([k0_e * (1.0 - 0.6 * Ym_bvp), -0.6 * k0_e * Ym_bvp, E0_e * (1.0 - 0.3 * Ym_bvp), -0.3 * E0_e * Ym_bvp]),
                       tol=1e-10, max_nodes=20000)
    assert sol_ke.success
    s0_ke_1e4, s0_ke_rich = richardson_s0(np.exp(sol_ke.x), (1.0 - np.exp(sol_ke.x)) * sol_ke.y[2] / (Cmu * sol_ke.y[0] ** 2), kap_e, 1.7903)

    out["rans_channel_bvp_check"] = [
        dict(model="Spalart-Allmaras (1994)", S0_bvp_1e4=s0_sa_1e4, S0_bvp_richardson=s0_sa_rich, S0_sympy=-0.22982),
        dict(model="Wilcox k-omega (1988)", S0_bvp_1e4=s0_kw_1e4, S0_bvp_richardson=s0_kw_rich, S0_sympy=+1.18523),
        dict(model="Launder-Spalding k-eps (1974)", S0_bvp_1e4=s0_ke_1e4, S0_bvp_richardson=s0_ke_rich, S0_sympy=+5.87225),
    ]

    # Full nonlinear non-parallel ZPG TBL outer-defect BVP (eps -> 0) for SA (1994),
    # Wilcox k-omega (2006, active cross-diffusion), and Launder-Spalding k-epsilon (1974).
    # Each model satisfies d(tau_0^+)/d(eta) = -Xi = eta F_0'(eta) with full streamwise
    # advection of turbulence variables and its exact sharp free-stream edge eta_e = delta/Delta*.
    zpg_bvp_rows = []
    zpg_curves = {}

    # (1) Spalart-Allmaras (1994) free-boundary ZPG outer-defect BVP
    S0b_sa = -0.22982261693432418
    a1_sa = -(1.0 + kap_sa * S0b_sa)
    lam_sa = 1.904008694352246
    z0_sa, de_sa = 1e-5, 0.001
    z1_sa = 1.0 - de_sa
    s0_sa, s1_sa = np.log(z0_sa), np.log(z1_sa)
    sm_sa = np.linspace(s0_sa, s1_sa, 400)
    zm_sa = np.exp(sm_sa)
    ee_sa_i = 0.346
    ce_sa_i = sig_sa * ee_sa_i / (1.0 + cb2)
    g_sa_i = kap_sa * (1.0 - zm_sa) * (1.0 + (ce_sa_i / kap_sa - 1.0) * zm_sa)
    y_sa_i = np.vstack([g_sa_i, np.gradient(g_sa_i, sm_sa), (1.0 - zm_sa) ** ((1.0 + cb2) / sig_sa)])

    def ode_sa_zpg(s, y, p):
        g, q, tau = y
        eta = p[0] * np.exp(s)
        gs = np.maximum(g, 1e-12)
        ts = np.maximum(tau, 1e-30)
        r_v = np.minimum(gs**2 / (kap_sa**2 * ts), 10.0)
        g_w = r_v + cw2 * (r_v**6 - r_v)
        fw = g_w * ((1.0 + cw3**6) / (g_w**6 + cw3**6)) ** (1.0 / 6.0)
        dq = (-sig_sa * (cb1 * tau - cw1 * fw * gs**2 + eta * q) - gs * q - (1.0 + cb2) * (gs + q) ** 2) / gs
        return np.vstack([q, dq, -eta * tau / gs])

    def bc_sa_zpg(ya, yb, p):
        ee = p[0]
        e0 = ee * z0_sa
        ce = sig_sa * ee / (1.0 + cb2)
        return np.array([
            ya[0] - (kap_sa + a1_sa * e0),
            ya[2] - (1.0 - e0 / kap_sa),
            yb[0] - ce * (1.0 - z1_sa) / z1_sa,
            yb[1] - (-ce),
        ])

    sol_sa_z = solve_bvp(ode_sa_zpg, bc_sa_zpg, sm_sa, y_sa_i, p=np.array([ee_sa_i]), tol=1e-9, max_nodes=8000)
    assert sol_sa_z.success
    ee_sa = float(sol_sa_z.p[0])
    sev_sa = np.linspace(s0_sa, s1_sa, 8000)
    zev_sa = np.exp(sev_sa)
    eev_sa = ee_sa * zev_sa
    gev_sa, _, tev_sa = sol_sa_z.sol(sev_sa)
    Xev_sa = tev_sa / gev_sa
    I_sa = float(np.trapezoid(Xev_sa, eev_sa)) + float(eev_sa[0] / kap_sa)
    F0_sa = -cumulative_trapezoid((Xev_sa / eev_sa)[::-1], eev_sa[::-1], initial=0.0)[::-1]
    G_sa = float(np.trapezoid(F0_sa**2, eev_sa))
    Pi_sa = float(0.5 * kap_sa * (F0_sa[0] + np.log(zev_sa[0]) / kap_sa))
    i1 = int(np.argmin(np.abs(zev_sa - 1e-4)))
    i2 = int(np.argmin(np.abs(zev_sa - 2e-4)))
    y1, y2 = (Xev_sa[i1] - 1.0 / kap_sa) / zev_sa[i1], (Xev_sa[i2] - 1.0 / kap_sa) / zev_sa[i2]
    p_r = lam_sa - 1.0
    S0_d_sa = float((y1 * zev_sa[i2] ** p_r - y2 * zev_sa[i1] ** p_r) / (zev_sa[i2] ** p_r - zev_sa[i1] ** p_r))
    idx_min_sa = int(np.argmin(Xev_sa[:3500]))
    z_min_sa = float(zev_sa[idx_min_sa])
    z_cross_sa = float(zev_sa[np.where((zev_sa > z_min_sa) & (Xev_sa > 1.0 / kap_sa))[0][0]])
    zpg_bvp_rows.append(dict(
        model="Spalart-Allmaras (1994)",
        kappa=kap_sa,
        eta_e=ee_sa,
        I1_delta=1.0 / ee_sa,
        int_Xi_deta=I_sa,
        G=G_sa,
        Pi_Coles=Pi_sa,
        beta_delta=ee_sa / kap_sa,
        S0_over_beta_bvp=S0_d_sa / (ee_sa / kap_sa),
        S0_over_beta_sympy=S0b_sa,
        S0_eta_bvp=S0_d_sa / ee_sa,
        S0_delta_bvp=S0_d_sa,
        z_min_below_1_over_kap=z_min_sa,
        z_cross_above_1_over_kap=z_cross_sa,
    ))
    zpg_curves["SA"] = (eev_sa, tev_sa, Xev_sa, kap_sa, S0b_sa)

    # (2) Wilcox k-omega (2006, active cross-diffusion, no stress limiter)
    al06, bt06, sk06, sw06, sd06 = 13.0 / 25.0, 0.0708, 0.6, 0.5, 0.125
    kap_w06 = float(np.sqrt((bt06 / bs - al06) * np.sqrt(bs) / sw06))
    K0_w06, W0_w06 = 1.0 / np.sqrt(bs), 1.0 / (np.sqrt(bs) * kap_w06)
    dk_w06, dw_w06, S0b_w06 = -2.9761904761904763, +1.3005952380952381, +1.7767857142857142
    z0_w, de_w = 1e-5, 0.05
    z1_w = 1.0 - de_w
    s0_w, s1_w = np.log(z0_w), np.log(z1_w)
    sm_w = np.linspace(s0_w, s1_w, 400)
    zm_w = np.exp(sm_w)
    ee_w_i = 0.74
    Kg_w = K0_w06 * (1.0 - zm_w**3) ** 20
    Wg_w = W0_w06 * (1.0 - zm_w**3) ** 19 * (1.0 + (3.0 * kap_w06 / (ee_w_i / 12.0) - 1.0) * zm_w**3)
    ug_w, vg_w = np.log(Kg_w), np.log(Wg_w)
    y_w_i = np.vstack([ug_w, np.gradient(ug_w, sm_w), vg_w, np.gradient(vg_w, sm_w), (1.0 - zm_w**2) ** 12])

    def ode_w06_zpg(s, y, p):
        u, up, v, vp, tau = y
        eta = p[0] * np.exp(s)
        ev_u = np.exp(np.clip(v - u, -35, 35))
        e2v_u = np.exp(np.clip(2 * v - u, -35, 35))
        e2v_3u = np.exp(np.clip(2 * v - 3 * u, -35, 35))
        t2 = tau * tau
        upp = (bs / sk06) * e2v_u - (eta / sk06) * ev_u * up + up * vp - 2.0 * up**2 - (t2 / sk06) * e2v_3u
        cd = up * (vp - 1.0)
        cdp = 0.5 * (cd + np.sqrt(cd**2 + 1e-12))
        vpp = (-(al06 / sw06) * t2 * e2v_3u + (bt06 / sw06) * e2v_u - (eta / sw06) * ev_u * vp
               - (sd06 / sw06) * cdp - 1.0 + vp + up * (1.0 - vp))
        return np.vstack([up, upp, vp, vpp, -eta * tau * ev_u])

    def bc_w06_zpg(ya, yb, p):
        ee = p[0]
        e0 = ee * z0_w
        return np.array([
            ya[0] - np.log(K0_w06 * (1.0 + dk_w06 * e0)),
            ya[2] - np.log(W0_w06 * (1.0 + dw_w06 * e0)),
            ya[4] - (1.0 - e0 / kap_w06),
            (yb[0] - yb[2]) - np.log((ee / 12.0) * (1.0 - z1_w) / z1_w),
            yb[1] - (-20.0 * z1_w / (1.0 - z1_w)),
            yb[3] - (1.0 - 19.0 * z1_w / (1.0 - z1_w)),
        ])

    sol_w_z = solve_bvp(ode_w06_zpg, bc_w06_zpg, sm_w, y_w_i, p=np.array([ee_w_i]), tol=1e-7, max_nodes=8000)
    assert sol_w_z.success
    ee_w = float(sol_w_z.p[0])
    sev_w = np.linspace(s0_w, s1_w, 8000)
    zev_w = np.exp(sev_w)
    eev_w = ee_w * zev_w
    uev_w, _, vev_w, _, tev_w = sol_w_z.sol(sev_w)
    Xev_w = tev_w / np.exp(uev_w - vev_w)
    I_w = float(np.trapezoid(Xev_w, eev_w)) + float(eev_w[0] / kap_w06)
    F0_w = -cumulative_trapezoid((Xev_w / eev_w)[::-1], eev_w[::-1], initial=0.0)[::-1]
    G_w = float(np.trapezoid(F0_w**2, eev_w))
    i1 = int(np.argmin(np.abs(zev_w - 2e-4)))
    i2 = int(np.argmin(np.abs(zev_w - 4e-4)))
    y1, y2 = (Xev_w[i1] - 1.0 / kap_w06) / zev_w[i1], (Xev_w[i2] - 1.0 / kap_w06) / zev_w[i2]
    S0_d_w = float((y1 * zev_w[i2] - y2 * zev_w[i1]) / (zev_w[i2] - zev_w[i1]))
    zpg_bvp_rows.append(dict(
        model="Wilcox k-omega (2006 CD, no limiter)",
        kappa=kap_w06,
        eta_e=ee_w,
        I1_delta=1.0 / ee_w,
        int_Xi_deta=I_w,
        G=G_w,
        beta_delta=ee_w / kap_w06,
        S0_over_beta_bvp=S0_d_w / (ee_w / kap_w06),
        S0_over_beta_sympy=S0b_w06,
        S0_eta_bvp=S0_d_w / ee_w,
        S0_delta_bvp=S0_d_w,
    ))
    zpg_curves["W06"] = (eev_w, tev_w, Xev_w, kap_w06, S0b_w06)

    # (3) Launder-Spalding k-epsilon (1974) free-boundary ZPG outer-defect BVP
    sk_inv_e, se_inv_e = 1.0 / sigk_e, 1.0 / sige_e
    dk_ke, de_ke, S0b_ke = -3.359375837698574, +1.464687918849287, +5.872190177916164
    lam_ke_ex = 1.7903
    p_ke, q_ke, CN_ke = 10.0 / 7.0, 13.0 / 7.0, 0.7
    z0_k, de_k = 1e-6, 0.005
    z1_k = 1.0 - de_k
    s0_k, s1_k = np.log(z0_k), np.log(z1_k)
    sm_k = np.linspace(s0_k, s1_k, 500)
    zm_k = np.exp(sm_k)
    ee_k_i = 0.3176
    Kg_k = k0_e * (1.0 - zm_k**2) ** p_ke
    Eg_k = E0_e * (1.0 - zm_k**2) ** q_ke * (1.0 + (2.0 * kap_e / (CN_ke * ee_k_i) - 1.0) * zm_k**2)
    ug_k, vg_k = np.log(Kg_k), np.log(Eg_k)
    y_k_i = np.vstack([ug_k, np.gradient(ug_k, sm_k), vg_k, np.gradient(vg_k, sm_k), (1.0 - zm_k**2) ** p_ke])

    def ode_ke_zpg(s, y, p):
        u, up, v, vp, tau = y
        eta = p[0] * np.exp(s)
        ev_2u = np.exp(np.clip(v - 2 * u, -35, 35))
        e2v_3u = np.exp(np.clip(2 * v - 3 * u, -35, 35))
        e2v_5u = np.exp(np.clip(2 * v - 5 * u, -35, 35))
        t2 = tau * tau
        upp = (-3.0 * up**2 + up * vp - (eta / (Cmu * sk_inv_e)) * ev_2u * up
               + (1.0 / (Cmu * sk_inv_e)) * e2v_3u - (t2 / (Cmu**2 * sk_inv_e)) * e2v_5u)
        vpp = (-(Ce1 * t2 / (Cmu**2 * se_inv_e)) * e2v_5u + (Ce2 / (Cmu * se_inv_e)) * e2v_3u
               - 1.0 + 2.0 * up + vp - 2.0 * up * vp - (eta / (Cmu * se_inv_e)) * ev_2u * vp)
        return np.vstack([up, upp, vp, vpp, -(eta / Cmu) * tau * ev_2u])

    def bc_ke_zpg(ya, yb, p):
        ee = p[0]
        e0 = ee * z0_k
        return np.array([
            ya[0] - np.log(k0_e * (1.0 + dk_ke * e0)),
            ya[2] - np.log(E0_e * (1.0 + de_ke * e0)),
            ya[4] - (1.0 - e0 / kap_e),
            (np.log(Cmu) + 2.0 * yb[0] - yb[2]) - np.log(CN_ke * ee * (1.0 - z1_k) / z1_k),
            yb[1] - (-p_ke * z1_k / (1.0 - z1_k)),
            yb[3] - (1.0 - q_ke * z1_k / (1.0 - z1_k)),
        ])

    sol_k_z = solve_bvp(ode_ke_zpg, bc_ke_zpg, sm_k, y_k_i, p=np.array([ee_k_i]), tol=1e-9, max_nodes=8000)
    assert sol_k_z.success
    ee_k = float(sol_k_z.p[0])
    sev_k = np.linspace(s0_k, s1_k, 8000)
    zev_k = np.exp(sev_k)
    eev_k = ee_k * zev_k
    uev_k, _, vev_k, _, tev_k = sol_k_z.sol(sev_k)
    Xev_k = tev_k / (Cmu * np.exp(2.0 * uev_k - vev_k))
    I_k = float(np.trapezoid(Xev_k, eev_k)) + float(eev_k[0] / kap_e)
    F0_k = -cumulative_trapezoid((Xev_k / eev_k)[::-1], eev_k[::-1], initial=0.0)[::-1]
    G_k = float(np.trapezoid(F0_k**2, eev_k))
    Pi_k = float(0.5 * kap_e * (F0_k[0] + np.log(zev_k[0]) / kap_e))
    i1 = int(np.argmin(np.abs(zev_k - 1e-4)))
    i2 = int(np.argmin(np.abs(zev_k - 2e-4)))
    y1, y2 = (Xev_k[i1] - 1.0 / kap_e) / zev_k[i1], (Xev_k[i2] - 1.0 / kap_e) / zev_k[i2]
    p_rk = lam_ke_ex - 1.0
    S0_d_k = float((y1 * zev_k[i2] ** p_rk - y2 * zev_k[i1] ** p_rk) / (zev_k[i2] ** p_rk - zev_k[i1] ** p_rk))
    zpg_bvp_rows.append(dict(
        model="Launder-Spalding k-eps (1974)",
        kappa=float(kap_e),
        eta_e=ee_k,
        I1_delta=1.0 / ee_k,
        int_Xi_deta=I_k,
        G=G_k,
        Pi_Coles=Pi_k,
        beta_delta=ee_k / float(kap_e),
        S0_over_beta_bvp=S0_d_k / (ee_k / float(kap_e)),
        S0_over_beta_sympy=S0b_ke,
        S0_eta_bvp=S0_d_k / ee_k,
        S0_delta_bvp=S0_d_k,
    ))
    zpg_curves["ke"] = (eev_k, tev_k, Xev_k, float(kap_e), S0b_ke)
    out["rans_zpg_outer_bvp_check"] = zpg_bvp_rows

    # Generate diagnostic figure comparing full nonlinear non-parallel ZPG outer-defect BVPs
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.2))
    styles = [
        ("SA", "Spalart-Allmaras (1994)", "#d62728", "-"),
        ("W06", "Wilcox $k$-$\\omega$ (2006 CD)", "#1f77b4", "--"),
        ("ke", "Launder-Spalding $k$-$\\varepsilon$ (1974)", "#2ca02c", "-."),
    ]
    ax0, ax1 = axes
    for key, lbl, col, ls in styles:
        ee_arr, tv_arr, xv_arr, km, s0b_ex = zpg_curves[key]
        m = (ee_arr >= 3e-5) & (ee_arr <= 0.12)
        ax0.semilogx(ee_arr[m], (1.0 - tv_arr[m]) / (ee_arr[m] / km), ls, color=col, lw=1.8, label=lbl)
        ax1.semilogx(ee_arr[m], (xv_arr[m] - 1.0 / km) / (ee_arr[m] / km), ls, color=col, lw=1.8, label=lbl)
        ax1.axhline(s0b_ex, color=col, ls=":", lw=1.1, alpha=0.8)
    ax0.axhline(1.0, color="black", ls=":", lw=1.3, label=r"Universal limit $(1-\tau_0^+)/(\eta/\kappa)\to 1$")
    ax0.set_xlabel(r"Outer coordinate $\eta = y / \Delta^*$")
    ax0.set_ylabel(r"$(1 - \tau_0^+) / (\eta / \kappa)$")
    ax0.set_title(r"(a) Universal total-stress slope in non-parallel ZPG BVPs")
    ax0.set_xlim(3e-5, 0.12)
    ax0.set_ylim(0.85, 1.35)
    ax0.legend(fontsize=7.8, loc="upper left", framealpha=0.92)
    ax0.grid(alpha=0.25)

    ax1.axhline(0.0, color="black", lw=0.9)
    ax1.text(3.6e-5, -0.78, r"SA exact $S_0/\beta = -0.230$", fontsize=7.6, color="#d62728")
    ax1.text(3.6e-5, +2.05, r"Wilcox 2006 exact $S_0/\beta = +1.777$", fontsize=7.6, color="#1f77b4")
    ax1.text(3.6e-5, +6.10, r"$k$-$\varepsilon$ (1974) exact $S_0/\beta = +5.872$", fontsize=7.6, color="#2ca02c")
    ax1.set_xlabel(r"Outer coordinate $\eta = y / \Delta^*$")
    ax1.set_ylabel(r"Normalized overlap slope $(\Xi - \kappa^{-1}) / (\eta / \kappa)$")
    ax1.set_title(r"(b) Closure-dependent $\Xi$ slope in the same ZPG BVPs")
    ax1.set_xlim(3e-5, 0.12)
    ax1.set_ylim(-1.1, 6.8)
    ax1.legend(fontsize=7.8, loc="lower right", framealpha=0.92)
    ax1.grid(alpha=0.25)
    plt.tight_layout()
    fig.savefig(OUT / "zpg_rans_outer_bvp.png", dpi=160)
    plt.close(fig)

    # 2D Musker-Coles PDE numerical verification of SymPy Check 10:
    # attached-eddy TKE advection y^+ C_k^+ for k^+(x,y) = B_k - A_k ln(y/delta)
    Ak_ae, Bk_ae = 1.26, 2.30
    ck_2d_rows = []
    z_safe = np.maximum(z_grid, 1e-12)
    k_ae = Bk_ae - Ak_ae * np.log(z_safe)
    dk_ae_dz = -Ak_ae / z_safe
    for lR in [3.3, 4.0, 6.0, 8.0]:
        R0 = 10.0**lR
        dR = R0 * 1e-4
        U0p, dU0z, Ui0, ep0, I10, _, _ = build_comp(R0)
        Ump, _, Uim, epm, _, _, thm_d = build_comp(R0 - dR)
        Upp, _, Uip_, epp, _, _, thp_d = build_comp(R0 + dR)
        del0, delm, delp = R0 * Ui0, (R0 - dR) * Uim, (R0 + dR) * Uip_
        dx_c = (delp * thp_d - delm * thm_d) / (ep0**2)
        y0 = z_grid * del0
        Um = np.interp(y0, z_grid * delm, Ump * epm, right=1.0)
        Up = np.interp(y0, z_grid * delp, Upp * epp, right=1.0)
        dUdx = (Up - Um) / dx_c
        V0 = -cumulative_trapezoid(dUdx, y0, initial=0.0)
        km_y = np.interp(y0, z_grid * delm, k_ae * epm**2, right=0.0)
        kp_y = np.interp(y0, z_grid * delp, k_ae * epp**2, right=0.0)
        dkdx = (kp_y - km_y) / dx_c
        dkdy = dk_ae_dz * (ep0**2 / del0)
        yp_Ck = (z_grid * del0 / ep0**3) * ((U0p * ep0) * dkdx + V0 * dkdy)
        eta0 = z_grid / I10
        ratio = np.divide(yp_Ck, Ak_ae * eta0, out=np.zeros_like(yp_Ck), where=eta0 > 0)
        ReDs = R0 * I10
        i05 = int(np.argmin(np.abs(z_grid - 0.05)))
        ia7 = int(np.argmin(np.abs(z_grid - (ReDs**0.7) / R0)))
        ia5 = int(np.argmin(np.abs(z_grid - (ReDs**0.5) / R0)))
        ia3 = int(np.argmin(np.abs(z_grid - (ReDs**0.3) / R0)))
        mz = (z_grid >= 1e-4) & (z_grid <= 0.5)
        zg_s, ck_s = z_grid[mz], yp_Ck[mz]
        cr = np.where((ck_s[:-1] <= 0.0) & (ck_s[1:] > 0.0))[0]
        z_flip = float(zg_s[cr[0]]) if len(cr) > 0 else None
        ck_2d_rows.append(dict(
            log10_Re_tau_delta=lR,
            fixed_z005_ratio=float(ratio[i05]),
            kaplun_a07_ratio=float(ratio[ia7]),
            kaplun_a05_ratio=float(ratio[ia5]),
            kaplun_a03_ratio=float(ratio[ia3]),
            sign_flip_z0=z_flip,
            sign_flip_yp=float(z_flip * R0) if z_flip is not None else None,
            sign_flip_yp_over_sqrt_Re=float(z_flip * np.sqrt(R0)) if z_flip is not None else None,
        ))
    out["attached_eddy_Ck_2d_pde_check"] = {
        "sympy_asymptotic_targets": {"fixed_z": +1.0, "kaplun_a07": +0.28, "kaplun_a05": 0.0, "kaplun_a03": -0.12},
        "profiles": ck_2d_rows,
    }

    # Samie et al. (2018) overlap OLS fit-window & kappa sensitivity check
    samie_sens = []
    for tag in ["10k", "14k", "20k"]:
        pts = []
        for line in (DATA / f"samie_Re_{tag}.txt").read_text().splitlines():
            if not line.startswith("%") and line.strip():
                parts = line.split()
                if len(parts) == 4:
                    try:
                        pts.append([float(v) for v in parts])
                    except ValueError:
                        pass
        a = np.array(pts)
        zp, zd, U = a[:, 0], a[:, 1], a[:, 2]
        for yp_min in [200.0, 300.0, 400.0]:
            for z_max in [0.09, 0.11, 0.13, 0.15]:
                mo = (zp >= yp_min) & (zd <= z_max)
                n = int(mo.sum())
                if n < 5:
                    continue
                X3 = np.column_stack([np.log(zp[mo]), np.ones(n), zd[mo]])
                c3 = np.linalg.lstsq(X3, U[mo], rcond=None)[0]
                s2_3 = float(np.sum((U[mo] - X3 @ c3) ** 2) / (n - 3))
                se3 = np.sqrt(np.diag(s2_3 * np.linalg.inv(X3.T @ X3)))
                X2 = np.column_stack([np.ones(n), zd[mo]])
                c2_384 = np.linalg.lstsq(X2, U[mo] - np.log(zp[mo]) / 0.384, rcond=None)[0]
                s2_384 = float(np.sum((U[mo] - np.log(zp[mo]) / 0.384 - X2 @ c2_384) ** 2) / (n - 2))
                se_384 = float(np.sqrt(np.diag(s2_384 * np.linalg.inv(X2.T @ X2)))[1])
                c2_390 = np.linalg.lstsq(X2, U[mo] - np.log(zp[mo]) / 0.390, rcond=None)[0]
                s2_390 = float(np.sum((U[mo] - np.log(zp[mo]) / 0.390 - X2 @ c2_390) ** 2) / (n - 2))
                se_390 = float(np.sqrt(np.diag(s2_390 * np.linalg.inv(X2.T @ X2)))[1])
                samie_sens.append(dict(
                    dataset=f"Samie2018_Re_{tag}",
                    yp_min=yp_min,
                    z_max=z_max,
                    n=n,
                    kap_free=float(1.0 / c3[0]),
                    S0_free=float(c3[2]),
                    S0_free_se=float(se3[2]),
                    S0_k384=float(c2_384[1]),
                    S0_k384_se=se_384,
                    S0_k390=float(c2_390[1]),
                    S0_k390_se=se_390,
                ))
    out["samie_window_sensitivity"] = samie_sens

    # Genuine 2D parabolic finite-Re coupled RANS + Spalart-Allmaras (1994) ZPG TBL PDE
    # marching from Re_x = 2e5 to 3e12 (Re_theta ~ 4e3 to 5e6, Re_tau ~ 2e3 to 2.2e6):
    # tests Theorem 1 without prescribing any velocity profile or wake function.
    cv1_sa = 7.1
    N_m = 300
    xi_m = np.linspace(0.0, 1.0, N_m)
    a_m = 14.5
    eta_m = (np.exp(a_m * xi_m) - 1.0) / (np.exp(a_m) - 1.0)
    eta_m[0] = 0.0
    eta_m[-1] = 1.0
    hm_m = eta_m[1:-1] - eta_m[:-2]
    hp_m = eta_m[2:] - eta_m[1:-1]
    hsum_m = hm_m + hp_m
    hmid_m = 0.5 * hsum_m
    d1m_m = -hp_m / (hm_m * hsum_m)
    d10_m = (hp_m - hm_m) / (hm_m * hp_m)
    d1p_m = hm_m / (hp_m * hsum_m)

    def df_deta_m(f):
        df = np.empty_like(f)
        df[1:-1] = d1m_m * f[:-2] + d10_m * f[1:-1] + d1p_m * f[2:]
        df[0] = (f[1] - f[0]) / (eta_m[1] - eta_m[0])
        df[-1] = (f[-1] - f[-2]) / (eta_m[-1] - eta_m[-2])
        return df

    def tridiag_m(sub_v, diag_v, sup_v, rhs_v):
        ab = np.zeros((3, len(diag_v)))
        ab[0, 1:] = sup_v
        ab[1, :] = diag_v
        ab[2, :-1] = sub_v
        return solve_banded((1, 1), ab, rhs_v)

    def sa_visc_m(nut_v, dUdy_v, y_v):
        chi = np.maximum(nut_v, 0.0)
        chi3 = chi**3
        fv1 = chi3 / (chi3 + cv1_sa**3)
        fv2 = 1.0 - chi / (1.0 + chi * fv1)
        S_v = np.abs(dUdy_v)
        y2_v = np.maximum(y_v * y_v, 1e-30)
        S_bar = nut_v * fv2 / (kap_sa**2 * y2_v)
        S_t = np.where(
            S_bar >= -0.7 * S_v,
            S_v + S_bar,
            S_v + S_v * (0.49 * S_v + 0.9 * S_bar) / (-0.5 * S_v - S_bar),
        )
        S_t = np.maximum(S_t, 1e-30)
        r_v = np.minimum(np.maximum(nut_v / (S_t * kap_sa**2 * y2_v), 0.0), 10.0)
        g_w = r_v + cw2 * (r_v**6 - r_v)
        fw_v = g_w * ((1.0 + cw3**6) / (g_w**6 + cw3**6)) ** (1.0 / 6.0)
        return nut_v * fv1, S_t, fw_v

    s_vals_m = np.arange(np.log(2e5), np.log(3e12) + 1e-9, 0.05)
    x0_m = float(np.exp(s_vals_m[0]))
    L0_m = 0.45 * x0_m / s_vals_m[0]
    y0_m = eta_m * L0_m
    U_prev = np.tanh((y0_m / (0.04 * L0_m)) ** 0.35)
    U_prev[0], U_prev[-1] = 0.0, 1.0
    nut_prev = np.maximum(0.015 * 0.05 * L0_m * np.sin(np.pi * np.minimum(eta_m / 0.4, 1.0)) * (eta_m < 0.4), 1e-4)
    nut_prev[0], nut_prev[-1] = 0.0, 1e-6
    U_pp, nut_pp, L_pp = U_prev.copy(), nut_prev.copy(), L0_m
    L_prev, th_prev, x_prev = L0_m, 0.0, x0_m

    sa_targets = [4000, 10000, 40000, 200000, 1000000, 5000000]
    ti_m = 0
    sa_2d_stations = []
    sa_2d_highre_scan = []

    for step_m in range(1, len(s_vals_m)):
        sm_v = float(s_vals_m[step_m])
        xm = float(np.exp(sm_v))
        Lm = 0.45 * xm / sm_v
        ym = eta_m * Lm
        c0_m, c1_m, c2_m = (1.5 / 0.05, -2.0 / 0.05, 0.5 / 0.05) if step_m >= 5 else (1.0 / 0.05, -1.0 / 0.05, 0.0)
        U_c, nut_c = U_prev.copy(), nut_prev.copy()
        g_old_m, r_old_m = None, None
        for _ in range(35):
            dLU_ds = c0_m * (Lm * U_c) + c1_m * (L_prev * U_prev) + c2_m * (L_pp * U_pp)
            W_eff = -cumulative_trapezoid(dLU_ds / xm, eta_m, initial=0.0)
            nu_t_c, _, _ = sa_visc_m(nut_c, df_deta_m(U_c) / Lm, ym)
            Du = 1.0 + nu_t_c
            dp_u = 0.5 * (Du[1:-1] + Du[2:]) / (Lm * Lm * hp_m * hmid_m)
            dm_u = 0.5 * (Du[1:-1] + Du[:-2]) / (Lm * Lm * hm_m * hmid_m)
            ay = W_eff[1:-1] / Lm
            uc = (np.abs(ay) * 0.5 * hsum_m / (Du[1:-1] / (Lm * Lm))) < 1.5
            am = np.where(uc, ay * d1m_m, np.where(ay >= 0.0, -ay / hm_m, 0.0))
            a0 = np.where(uc, ay * d10_m, np.where(ay >= 0.0, +ay / hm_m, -ay / hp_m))
            ap = np.where(uc, ay * d1p_m, np.where(ay >= 0.0, 0.0, +ay / hp_m))
            Ul = np.maximum(U_c[1:-1], 1e-12)
            sub_u = np.zeros(N_m - 1)
            diag_u = np.ones(N_m)
            sup_u = np.zeros(N_m - 1)
            rhs_u = np.zeros(N_m)
            sub_u[:-1] = am - dm_u
            diag_u[1:-1] = (Ul / xm) * c0_m + a0 + (dm_u + dp_u)
            sup_u[1:] = ap - dp_u
            rhs_u[1:-1] = -(Ul / xm) * (c1_m * U_prev[1:-1] + c2_m * U_pp[1:-1])
            rhs_u[-1] = 1.0
            U_n = tridiag_m(sub_u, diag_u, sup_u, rhs_u)

            _, St_c, fw_c = sa_visc_m(nut_c, df_deta_m(U_n) / Lm, ym)
            dnut_c = df_deta_m(nut_c)
            Dn = (1.0 + nut_c) / sig_sa
            dp_n = 0.5 * (Dn[1:-1] + Dn[2:]) / (Lm * Lm * hp_m * hmid_m)
            dm_n = 0.5 * (Dn[1:-1] + Dn[:-2]) / (Lm * Lm * hm_m * hmid_m)
            uc2 = (np.abs(ay) * 0.5 * hsum_m / (Dn[1:-1] / (Lm * Lm))) < 1.5
            am2 = np.where(uc2, ay * d1m_m, np.where(ay >= 0.0, -ay / hm_m, 0.0))
            a02 = np.where(uc2, ay * d10_m, np.where(ay >= 0.0, +ay / hm_m, -ay / hp_m))
            ap2 = np.where(uc2, ay * d1p_m, np.where(ay >= 0.0, 0.0, +ay / hp_m))
            yin = ym[1:-1]
            np_c = np.maximum(nut_c[1:-1], 0.0)
            sub_n = np.zeros(N_m - 1)
            diag_n = np.ones(N_m)
            sup_n = np.zeros(N_m - 1)
            rhs_n = np.zeros(N_m)
            sub_n[:-1] = am2 - dm_n
            diag_n[1:-1] = (Ul / xm) * c0_m + a02 + (dm_n + dp_n) + 2.0 * cw1 * fw_c[1:-1] * np_c / (yin * yin)
            sup_n[1:] = ap2 - dp_n
            rhs_n[1:-1] = (
                -(Ul / xm) * (c1_m * nut_prev[1:-1] + c2_m * nut_pp[1:-1])
                + cb1 * St_c[1:-1] * np_c
                + cw1 * fw_c[1:-1] * (np_c**2) / (yin * yin)
                + (cb2 / (sig_sa * Lm * Lm)) * (dnut_c[1:-1] ** 2)
            )
            rhs_n[-1] = 1e-6
            nut_n = np.maximum(tridiag_m(sub_n, diag_n, sup_n, rhs_n), 0.0)

            sc_n = max(float(np.max(nut_c)), 1.0)
            r_v = np.concatenate([U_n - U_c, (nut_n - nut_c) / sc_n])
            if float(np.max(np.abs(r_v))) < 1e-9:
                U_c, nut_c = U_n, nut_n
                break
            g_v = np.concatenate([U_n, nut_n / sc_n])
            if r_old_m is not None:
                dr_v = r_v - r_old_m
                den_v = float(np.dot(dr_v, dr_v))
                ba = float(np.clip(np.dot(r_v, dr_v) / den_v, -0.5, 1.2)) if den_v > 1e-30 else 0.0
                xc = np.concatenate([U_c, nut_c / sc_n])
                xo = g_old_m - r_old_m
                xn = (1.0 - ba) * (0.4 * xc + 0.6 * g_v) + ba * (0.4 * xo + 0.6 * g_old_m)
                U_c, nut_c = xn[:N_m], np.maximum(xn[N_m:] * sc_n, 0.0)
                U_c[0], U_c[-1], nut_c[0], nut_c[-1] = 0.0, 1.0, 0.0, 1e-6
            else:
                U_c = 0.5 * U_n + 0.5 * U_c
                nut_c = 0.5 * nut_n + 0.5 * nut_c
            g_old_m, r_old_m = g_v, r_v

        h1_m, h2_m = ym[1], ym[2]
        dUw = (U_c[1] * (h2_m / h1_m) - U_c[2] * (h1_m / h2_m)) / (h2_m - h1_m)
        ut_m = float(np.sqrt(max(dUw, 1e-30)))
        ds_m = float(np.trapezoid(1.0 - U_c, ym))
        th_m = float(np.trapezoid(U_c * (1.0 - U_c), ym))
        if ti_m < len(sa_targets) and th_m >= sa_targets[ti_m]:
            dth_m = (th_m - th_prev) / (xm - x_prev)
            nu_t_c, _, _ = sa_visc_m(nut_c, df_deta_m(U_c) / Lm, ym)
            tf = 0.5 * (2.0 + nu_t_c[:-1] + nu_t_c[1:]) * (np.diff(U_c) / np.diff(ym)) / (ut_m**2)
            tau_m = np.interp(ym, 0.5 * (ym[:-1] + ym[1:]), tf)
            Ds_m = ds_m / ut_m
            ReDs_m = Ds_m * ut_m
            G_m = (1.0 - th_m / ds_m) / ut_m
            A0_m = kap_sa * (1.0 - G_m * ut_m) + G_m * ut_m**2
            # Fixed Clauser coordinate eta_c = y / Delta* = 0.01 (asymptotic limit = 1/kap_sa = 2.43902)
            et_f = 0.01
            ur_f = float(np.interp(et_f * Ds_m, ym, U_c))
            tau_f = float(np.interp(et_f * Ds_m, ym, tau_m))
            b_eta_pde = (1.0 - tau_f) / et_f
            b_eta_thm1 = (ur_f**2 - 2.0 * ut_m / kap_sa * ur_f + 2.0 * (ut_m / kap_sa) ** 2) / A0_m
            # Kaplun alpha = 1/2: y^+ = Re_{Delta*}^{1/2} => eta_k = Re_{Delta*}^{-1/2}
            et_k = ReDs_m ** (-0.5)
            ur_k = float(np.interp(et_k * Ds_m, ym, U_c))
            tau_k = float(np.interp(et_k * Ds_m, ym, tau_m))
            bk_eta_pde = (1.0 - tau_k) / et_k
            bk_eta_thm1 = (ur_k**2 - 2.0 * ut_m / kap_sa * ur_k + 2.0 * (ut_m / kap_sa) ** 2) / A0_m
            # Standard overlap OLS fit U^+ = c0*ln(y^+) + B0 + S0*z on y^+ >= 300, z <= 0.11
            # using exact smooth outer edge delta_e = Delta^* / I1_sa (I1_sa = 2.8877 from ZPG BVP)
            yp_m = ym * ut_m
            zm_sa = ym / (Ds_m / 2.8877)
            mo_sa = (yp_m >= 300.0) & (zm_sa <= 0.11)
            if int(mo_sa.sum()) >= 5:
                X3_s = np.column_stack([np.log(yp_m[mo_sa]), np.ones(int(mo_sa.sum())), zm_sa[mo_sa]])
                c3_s = np.linalg.lstsq(X3_s, U_c[mo_sa] / ut_m, rcond=None)[0]
                X2_s = np.column_stack([np.ones(int(mo_sa.sum())), zm_sa[mo_sa]])
                c2_s = np.linalg.lstsq(X2_s, U_c[mo_sa] / ut_m - np.log(yp_m[mo_sa]) / kap_sa, rcond=None)[0]
                ols_s0_free, ols_s0_fixk = float(c3_s[2]), float(c2_s[1])
            else:
                ols_s0_free, ols_s0_fixk = None, None
            sa_2d_stations.append(dict(
                Re_theta=float(th_m),
                Re_Delta_s=float(ReDs_m),
                Cf=float(2.0 * ut_m**2),
                H=float(ds_m / th_m),
                G=float(G_m),
                von_karman_ratio=float(dth_m / (ut_m**2)),
                tau_at_yp10=float(np.interp(10.0 / ut_m, ym, tau_m)),
                beta_eta_lim=float(1.0 / kap_sa),
                eta001_beta_pde=float(b_eta_pde),
                eta001_beta_thm1=float(b_eta_thm1),
                kaplun_a12_beta_pde=float(bk_eta_pde),
                kaplun_a12_beta_thm1=float(bk_eta_thm1),
                ols_y300_z011_S0_free=ols_s0_free,
                ols_y300_z011_S0_fixkap=ols_s0_fixk,
            ))
            if sa_targets[ti_m] == 5000000:
                for et_q in [2e-4, 4e-4, 8e-4, 1.5e-3, 3e-3, 6e-3, 1e-2]:
                    yq = et_q * Ds_m
                    uq = float(np.interp(yq, ym, U_c))
                    tq = float(np.interp(yq, ym, tau_m))
                    bp = (1.0 - tq) / et_q
                    bt1 = (uq**2 - 2.0 * ut_m / kap_sa * uq + 2.0 * (ut_m / kap_sa) ** 2) / A0_m
                    sa_2d_highre_scan.append(dict(
                        eta=et_q,
                        yp=float(yq * ut_m),
                        beta_eta_pde=float(bp),
                        beta_eta_thm1=float(bt1),
                        rel_err=float((bp - bt1) / bt1),
                    ))
            ti_m += 1

        U_pp, nut_pp, L_pp = U_prev, nut_prev, L_prev
        U_prev, nut_prev, L_prev, th_prev, x_prev = U_c, nut_c, Lm, th_m, xm

    out["sa_2d_parabolic_pde_check"] = {
        "stations": sa_2d_stations,
        "Re_theta_5e6_overlap_scan": sa_2d_highre_scan,
    }

    # Independent second-moment Reynolds shear-stress (<u'v'>) budget decomposition of dXi/dY
    # Exact kappa-free identity: Xi = (tau_R^+/<v'^2>^+) * (y^+ phi_uv^+ / tau_R^+) * (-P_uv^+ / phi_uv^+) * F_np
    cp_uv = np.loadtxt(DATA / "chan_Re2000.prof", comments="%")
    cu_raw = np.loadtxt(DATA / "Re2000.bal.uv", comments="%")
    uv_cases = [
        (
            "Chan_Torroja_Retau2003",
            cu_raw[:, 0],
            cu_raw[:, 1],
            cu_raw[:, 1] * cp_uv[:, 6],
            -cp_uv[:, 10],
            cp_uv[:, 4] ** 2,
            -cu_raw[:, 3],
            cu_raw[:, 4] + cu_raw[:, 5],
            np.zeros_like(cu_raw[:, 0]),
        )
    ]
    for rt_uv, lbl_uv in [(6000, "ZPG_Torroja_Retau1848"), (6500, "ZPG_Torroja_Retau1989")]:
        tp_uv = parse_tbl(DATA / f"Re_theta.{rt_uv}.prof", False)
        tu_raw = np.loadtxt(DATA / f"Re_theta.{rt_uv}.bal.uv", comments="%")
        Yt_u, ypt_u = tu_raw[:, 0], tu_raw[:, 1]
        uv_cases.append((
            lbl_uv,
            Yt_u,
            ypt_u,
            ypt_u * np.interp(Yt_u, tp_uv["y/d99"], tp_uv["dumdy"]),
            np.interp(Yt_u, tp_uv["y/d99"], -tp_uv["uv"]),
            np.interp(Yt_u, tp_uv["y/d99"], tp_uv["vrms"] ** 2),
            -tu_raw[:, 2],
            tu_raw[:, 5],
            tu_raw[:, 3],
        ))
    kp_uv = parse_tbl(DATA / "kth_vel_4060_dns.prof", True)
    ku_rows = []
    for line in (DATA / "bud_4060_dns_uv.prof").read_text().splitlines():
        parts = line.split()
        if len(parts) == 9:
            try:
                ku_rows.append([float(v) for v in parts])
            except ValueError:
                pass
    ku_raw = np.array(ku_rows)
    Yk_u, ypk_u = ku_raw[:, 0], ku_raw[:, 1]
    uv_cases.append((
        "ZPG_KTH_Retau1272",
        Yk_u,
        ypk_u,
        ypk_u * np.interp(Yk_u, kp_uv["y/\\delta_{99}"], kp_uv["dU+/dy+"]),
        np.interp(Yk_u, kp_uv["y/\\delta_{99}"], -kp_uv["uv+"]),
        np.interp(Yk_u, kp_uv["y/\\delta_{99}"], kp_uv["vrms+"] ** 2),
        -ku_raw[:, 3],
        ku_raw[:, 6],
        ku_raw[:, 2],
    ))

    uv_bud_rows = []
    for name_u, Yu, ypu, Xiu, tRu, vvu, Psu, phiu, advu in uv_cases:
        for Y1, Y2 in [(0.05, 0.11), (0.20, 0.40)]:
            m_u = (Yu >= Y1) & (Yu <= Y2)
            Yv, Xiv, tRv, vvv, Pv, phiv, ypv, advv = (
                Yu[m_u], Xiu[m_u], tRu[m_u], vvu[m_u], Psu[m_u], phiu[m_u], ypu[m_u], advu[m_u]
            )
            R_phi = ypv * phiv / tRv
            Psi_uv = Pv / phiv
            F_np = (vvv * Xiv) / (ypv * Pv)
            Xibar = float(np.mean(Xiv))
            s_Xi = float(np.polyfit(Yv, np.log(Xiv), 1)[0]) * Xibar
            s_tR = float(np.polyfit(Yv, np.log(tRv), 1)[0]) * Xibar
            s_vv = -float(np.polyfit(Yv, np.log(vvv), 1)[0]) * Xibar
            s_Rp = float(np.polyfit(Yv, np.log(R_phi), 1)[0]) * Xibar
            s_Ps = float(np.polyfit(Yv, np.log(Psi_uv), 1)[0]) * Xibar
            s_Fn = float(np.polyfit(Yv, np.log(F_np), 1)[0]) * Xibar
            err_u = abs(s_Xi - (s_tR + s_vv + s_Rp + s_Ps + s_Fn))
            assert err_u < 1e-12
            uv_bud_rows.append(dict(
                case=name_u,
                Y_min=Y1,
                Y_max=Y2,
                Xibar_dlnXi_dY=s_Xi,
                term_tauR_drop=s_tR,
                term_neg_vv_slope=s_vv,
                term_pstrain_rate_Rphi=s_Rp,
                term_Psi_uv_imbalance=s_Ps,
                term_F_np=s_Fn,
                log_identity_err=err_u,
                mean_phi_over_Psh=float(np.mean(phiv / Pv)),
                mean_adv_over_Psh=float(np.mean(advv / Pv)),
                mean_tauR_over_vv=float(np.mean(tRv / vvv)),
            ))
    with open(OUT / "uv_budget_decomposition.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(uv_bud_rows[0].keys()))
        w.writeheader()
        w.writerows(uv_bud_rows)
    out["uv_budget_decomposition"] = uv_bud_rows

    # Full-layer (0.02 <= Y <= 1) DNS validation of Check 4c exact finite-eps closed-form tau_out^+(eta; eps)
    # across all 13 ZPG DNS profiles (Torroja low-Re, KTH, Torroja high-Re; Re_tau = 445..1990).
    closed_form_dns = []
    all_13_cf = (
        [(f"Torroja-lo_Re{r}", f"lowre_Re_theta.{r}.prof", False) for r in [1100, 1551, 1968]]
        + [(f"KTH_Re{r}", f"kth_vel_{r}_dns.prof", True) for r in [2540, 3030, 3630, 4060]]
        + [(f"Torroja-hi_Re{r}", f"Re_theta.{r}.prof", False) for r in [4000, 4500, 5000, 5500, 6000, 6500]]
    )
    for lbl_cf, fn_cf, is_kth_cf in all_13_cf:
        d_cf = parse_tbl(DATA / fn_cf, is_kth_cf)
        Y_cf = d_cf["y/\\delta_{99}"] if is_kth_cf else d_cf["y/d99"]
        U_cf = d_cf["U+"] if is_kth_cf else d_cf["umed"]
        yp_cf = d_cf["y+"]
        tau_cf = (d_cf["dU+/dy+"] - d_cf["uv+"]) if is_kth_cf else (d_cf["dumdy"] - d_cf["uv"])
        Ui_cf = float(U_cf[-1])
        ep_cf = 1.0 / Ui_cf
        F_cf = np.maximum(0.0, Ui_cf - U_cf)
        I1_cf = float(np.trapezoid(F_cf, Y_cf))
        eta_cf = Y_cf / I1_cf
        H_cf = cumulative_trapezoid(F_cf, eta_cf, initial=0.0)
        J2_cf = cumulative_trapezoid(F_cf**2, eta_cf, initial=0.0)
        G_cf = float(J2_cf[-1])
        uu_cf = d_cf["urms+"] ** 2 if is_kth_cf else d_cf["urms"] ** 2
        vv_cf = d_cf["vrms+"] ** 2 if is_kth_cf else d_cf["vrms"] ** 2
        cn_cf = float(np.trapezoid(uu_cf - vv_cf, eta_cf))
        A_cf = kap - (G_cf + cn_cf) * ep_cf * (kap - ep_cf)
        tau_out_cf = 1.0 + (
            eta_cf * (kap + ep_cf) * F_cf
            - kap * H_cf
            - ep_cf * kap * F_cf * H_cf
            + ep_cf * (kap - ep_cf) * J2_cf
        ) / A_cf
        m_cf = (Y_cf >= 0.02) & (Y_cf <= 1.0)
        i10_cf = int(np.argmin(np.abs(Y_cf - 0.10)))
        i50_cf = int(np.argmin(np.abs(Y_cf - 0.50)))
        closed_form_dns.append(dict(
            case=lbl_cf,
            Re_tau=float(yp_cf[-1] / Y_cf[-1]),
            rms_err_002_to_100=float(np.sqrt(np.mean((tau_out_cf[m_cf] - tau_cf[m_cf]) ** 2))),
            max_abs_err_002_to_100=float(np.max(np.abs(tau_out_cf[m_cf] - tau_cf[m_cf]))),
            tau_dns_Y010=float(tau_cf[i10_cf]),
            tau_cf_Y010=float(tau_out_cf[i10_cf]),
            tau_dns_Y050=float(tau_cf[i50_cf]),
            tau_cf_Y050=float(tau_out_cf[i50_cf]),
        ))
    out["exact_outer_closed_form_dns_check"] = closed_form_dns

    # Second profile-free 2D parabolic finite-Re coupled RANS PDE: Wilcox k-omega (2006 CD, no limiter)
    # across Re_theta = 4e3 to 5.2e6: confirms turbulence-model independence of Theorem 1 AND directly
    # verifies Check 11f's non-pointwise log-modulation feedback chi_ln = +5.997 in Xi.
    a_w2 = 15.5
    eta_w2 = (np.exp(a_w2 * xi_m) - 1.0) / (np.exp(a_w2) - 1.0)
    eta_w2[0], eta_w2[-1] = 0.0, 1.0
    hm_w2 = eta_w2[1:-1] - eta_w2[:-2]
    hp_w2 = eta_w2[2:] - eta_w2[1:-1]
    hs_w2 = hm_w2 + hp_w2
    hmid_w2 = 0.5 * hs_w2
    d1m_w2 = -hp_w2 / (hm_w2 * hs_w2)
    d10_w2 = (hp_w2 - hm_w2) / (hm_w2 * hp_w2)
    d1p_w2 = hm_w2 / (hp_w2 * hs_w2)

    def df_w2(f):
        df = np.empty_like(f)
        df[1:-1] = d1m_w2 * f[:-2] + d10_w2 * f[1:-1] + d1p_w2 * f[2:]
        df[0] = (f[1] - f[0]) / (eta_w2[1] - eta_w2[0])
        df[-1] = (f[-1] - f[-2]) / (eta_w2[-1] - eta_w2[-2])
        return df

    L0_w2 = 1.25 * x0_m / float(s_vals_m[0])
    y0_w2 = eta_w2 * L0_w2
    U_w_p = np.tanh((y0_w2 / (0.04 * L0_w2)) ** 0.35)
    U_w_p[0], U_w_p[-1] = 0.0, 1.0
    k_w_p = np.maximum((0.04**2 / np.sqrt(bs)) * np.sin(np.pi * np.minimum(eta_w2 / 0.4, 1.0)) * (eta_w2 < 0.4), 1e-15)
    k_w_p[0], k_w_p[-1] = 0.0, 1e-15
    om_inf0_w2 = 1e-5 / L0_w2
    om_w0_w2 = 60.0 / (bt06 * y0_w2[1] ** 2)
    om_w_p = np.maximum(
        np.minimum(om_w0_w2, 6.0 / (bt06 * np.maximum(y0_w2, y0_w2[1]) ** 2) + 0.04 / (np.sqrt(bs) * kap_w06 * np.maximum(y0_w2, y0_w2[1]))),
        om_inf0_w2,
    )
    om_w_p[0], om_w_p[-1] = om_w0_w2, om_inf0_w2
    U_w_pp, k_w_pp, om_w_pp, L_w_pp = U_w_p.copy(), k_w_p.copy(), om_w_p.copy(), L0_w2
    L_w_p, th_w_p, x_w_p = L0_w2, 0.0, x0_m
    ti_w2 = 0
    w06_2d_stations = []
    w06_2d_scan = []

    for step_w in range(1, len(s_vals_m)):
        sw_v = float(s_vals_m[step_w])
        xw = float(np.exp(sw_v))
        Lw = 1.25 * xw / sw_v
        yw = eta_w2 * Lw
        c0_w, c1_w, c2_w = (1.5 / 0.05, -2.0 / 0.05, 0.5 / 0.05) if step_w >= 5 else (1.0 / 0.05, -1.0 / 0.05, 0.0)
        om_wall_w = 60.0 / (bt06 * yw[1] ** 2)
        om_inf_w = 1e-5 / Lw
        Uw, kw_v, omw = U_w_p.copy(), k_w_p.copy(), om_w_p.copy()
        omw[0] = om_wall_w
        g_ow, r_ow = None, None
        for _ in range(45):
            dLU_w = c0_w * (Lw * Uw) + c1_w * (L_w_p * U_w_p) + c2_w * (L_w_pp * U_w_pp)
            We_w = -cumulative_trapezoid(dLU_w / xw, eta_w2, initial=0.0)
            nut_w = np.maximum(kw_v, 0.0) / np.maximum(omw, 1e-25)
            nut_w[0] = 0.0
            ay_w = We_w[1:-1] / Lw
            Ul_w = np.maximum(Uw[1:-1], 1e-12)

            def solve_var(D_v, rhs_add, diag_add, bc0, bc1):
                dp = 0.5 * (D_v[1:-1] + D_v[2:]) / (Lw * Lw * hp_w2 * hmid_w2)
                dm = 0.5 * (D_v[1:-1] + D_v[:-2]) / (Lw * Lw * hm_w2 * hmid_w2)
                uc_v = (np.abs(ay_w) * 0.5 * hs_w2 / (D_v[1:-1] / (Lw * Lw))) < 1.5
                am_v = np.where(uc_v, ay_w * d1m_w2, np.where(ay_w >= 0.0, -ay_w / hm_w2, 0.0))
                a0_v = np.where(uc_v, ay_w * d10_w2, np.where(ay_w >= 0.0, +ay_w / hm_w2, -ay_w / hp_w2))
                ap_v = np.where(uc_v, ay_w * d1p_w2, np.where(ay_w >= 0.0, 0.0, +ay_w / hp_w2))
                sb, dg, sp_v, rh = np.zeros(N_m - 1), np.ones(N_m), np.zeros(N_m - 1), np.zeros(N_m)
                sb[:-1] = am_v - dm
                dg[1:-1] = (Ul_w / xw) * c0_w + a0_v + (dm + dp) + diag_add
                sp_v[1:] = ap_v - dp
                rh[1:-1] = rhs_add
                rh[0], rh[-1] = bc0, bc1
                return tridiag_m(sb, dg, sp_v, rh)

            Uw_n = solve_var(1.0 + nut_w, -(Ul_w / xw) * (c1_w * U_w_p[1:-1] + c2_w * U_w_pp[1:-1]), 0.0, 0.0, 1.0)
            S2_w = (df_w2(Uw_n)[1:-1] / Lw) ** 2
            kw_n = np.maximum(
                solve_var(
                    1.0 + sk06 * nut_w,
                    -(Ul_w / xw) * (c1_w * k_w_p[1:-1] + c2_w * k_w_pp[1:-1]) + nut_w[1:-1] * S2_w,
                    bs * np.maximum(omw[1:-1], 1e-25),
                    0.0,
                    1e-15,
                ),
                1e-18,
            )
            kw_n[0] = 0.0
            dk_w = df_w2(kw_n)[1:-1] / Lw
            dom_w = df_w2(omw)[1:-1] / Lw
            om_pos_w = np.maximum(omw[1:-1], 1e-25)
            cd_w = (sd06 / om_pos_w) * np.maximum(dk_w * dom_w, 0.0)
            omw_n = np.maximum(
                solve_var(
                    1.0 + sw06 * nut_w,
                    -(Ul_w / xw) * (c1_w * om_w_p[1:-1] + c2_w * om_w_pp[1:-1]) + al06 * S2_w + bt06 * om_pos_w**2 + cd_w,
                    2.0 * bt06 * om_pos_w,
                    om_wall_w,
                    om_inf_w,
                ),
                0.1 * om_inf_w,
            )
            omw_n[0] = om_wall_w

            sk_sc = max(float(np.max(kw_v)), 1e-6)
            rv_w = np.concatenate([Uw_n - Uw, (kw_n - kw_v) / sk_sc, (np.log(omw_n) - np.log(omw)) / 10.0])
            if float(np.max(np.abs(rv_w))) < 1e-9:
                Uw, kw_v, omw = Uw_n, kw_n, omw_n
                break
            gv_w = np.concatenate([Uw_n, kw_n / sk_sc, np.log(omw_n) / 10.0])
            if r_ow is not None:
                dr_w = rv_w - r_ow
                dn_w = float(np.dot(dr_w, dr_w))
                ba_w = float(np.clip(np.dot(rv_w, dr_w) / dn_w, -0.5, 1.2)) if dn_w > 1e-30 else 0.0
                xc_w = np.concatenate([Uw, kw_v / sk_sc, np.log(omw) / 10.0])
                xo_w = g_ow - r_ow
                xn_w = (1.0 - ba_w) * (0.4 * xc_w + 0.6 * gv_w) + ba_w * (0.4 * xo_w + 0.6 * g_ow)
                Uw = xn_w[:N_m]
                kw_v = np.maximum(xn_w[N_m : 2 * N_m] * sk_sc, 1e-18)
                omw = np.exp(np.clip(xn_w[2 * N_m :] * 10.0, -45.0, 35.0))
                Uw[0], Uw[-1], kw_v[0], kw_v[-1], omw[0], omw[-1] = 0.0, 1.0, 0.0, 1e-15, om_wall_w, om_inf_w
            else:
                Uw = 0.5 * Uw_n + 0.5 * Uw
                kw_v = 0.5 * kw_n + 0.5 * kw_v
                omw = np.exp(0.5 * np.log(omw_n) + 0.5 * np.log(omw))
            g_ow, r_ow = gv_w, rv_w

        h1_w, h2_w = yw[1], yw[2]
        ut_w = float(np.sqrt(max((Uw[1] * (h2_w / h1_w) - Uw[2] * (h1_w / h2_w)) / (h2_w - h1_w), 1e-30)))
        ds_w = float(np.trapezoid(1.0 - Uw, yw))
        th_w = float(np.trapezoid(Uw * (1.0 - Uw), yw))
        if ti_w2 < len(sa_targets) and th_w >= sa_targets[ti_w2]:
            dth_w = (th_w - th_w_p) / (xw - x_w_p)
            nut_w = np.maximum(kw_v, 0.0) / np.maximum(omw, 1e-25)
            nut_w[0] = 0.0
            tf_w = 0.5 * (2.0 + nut_w[:-1] + nut_w[1:]) * (np.diff(Uw) / np.diff(yw)) / (ut_w**2)
            tau_w = np.interp(yw, 0.5 * (yw[:-1] + yw[1:]), tf_w)
            Xi_w = yw * (df_w2(Uw) / Lw) / ut_w
            Ds_w = ds_w / ut_w
            ReDs_w = Ds_w * ut_w
            G_w2 = (1.0 - th_w / ds_w) / ut_w
            A0_w2 = kap_w06 * (1.0 - G_w2 * ut_w) + G_w2 * ut_w**2
            et_f = 0.01
            urf = float(np.interp(et_f * Ds_w, yw, Uw))
            tauf = float(np.interp(et_f * Ds_w, yw, tau_w))
            xif = float(np.interp(et_f * Ds_w, yw, Xi_w))
            bt1_w = (urf**2 - 2.0 * ut_w / kap_w06 * urf + 2.0 * (ut_w / kap_w06) ** 2) / A0_w2
            et_kw = ReDs_w ** (-0.5)
            urkw = float(np.interp(et_kw * Ds_w, yw, Uw))
            taukw = float(np.interp(et_kw * Ds_w, yw, tau_w))
            bt1_kw = (urkw**2 - 2.0 * ut_w / kap_w06 * urkw + 2.0 * (ut_w / kap_w06) ** 2) / A0_w2
            # Non-pointwise Check 11f prediction at eta=0.01: S0/b * b_int + chi_ln * (2 / ln Re_{Delta*}) / kap_w06
            c1_est = 2.0 / np.log(ReDs_w)
            xi_slope_chi = S0b_w06 * bt1_w + 5.99681 * c1_est / kap_w06
            w06_2d_stations.append(dict(
                Re_theta=float(th_w),
                Re_Delta_s=float(ReDs_w),
                G=float(G_w2),
                von_karman_ratio=float(dth_w / (ut_w**2)),
                tau_at_yp10=float(np.interp(10.0 / ut_w, yw, tau_w)),
                beta_eta_lim=float(1.0 / kap_w06),
                eta001_beta_pde=float((1.0 - tauf) / et_f),
                eta001_beta_thm1=float(bt1_w),
                kaplun_a12_beta_pde=float((1.0 - taukw) / et_kw),
                kaplun_a12_beta_thm1=float(bt1_kw),
                eta001_Xi_slope_pde=float((xif - 1.0 / kap_w06) / et_f),
                eta001_Xi_slope_pointwise=float(S0b_w06 * bt1_w),
                eta001_Xi_slope_chi_ln_pred=float(xi_slope_chi),
            ))
            if sa_targets[ti_w2] == 5000000:
                for eq in [1.5e-3, 3e-3, 6e-3, 1e-2, 2e-2]:
                    yq = eq * Ds_w
                    uq = float(np.interp(yq, yw, Uw))
                    tq = float(np.interp(yq, yw, tau_w))
                    xq = float(np.interp(yq, yw, Xi_w))
                    bp_w = (1.0 - tq) / eq
                    bt_w = (uq**2 - 2.0 * ut_w / kap_w06 * uq + 2.0 * (ut_w / kap_w06) ** 2) / A0_w2
                    w06_2d_scan.append(dict(
                        eta=eq,
                        yp=float(yq * ut_w),
                        beta_eta_pde=float(bp_w),
                        beta_eta_thm1=float(bt_w),
                        rel_err=float((bp_w - bt_w) / bt_w),
                        Xi_slope_pde=float((xq - 1.0 / kap_w06) / eq),
                        Xi_slope_pointwise=float(S0b_w06 * bt_w),
                        Xi_slope_chi_ln_pred=float(S0b_w06 * bt_w + 5.99681 * c1_est / kap_w06),
                    ))
            ti_w2 += 1

        U_w_pp, k_w_pp, om_w_pp, L_w_pp = U_w_p, k_w_p, om_w_p, L_w_p
        U_w_p, k_w_p, om_w_p, L_w_p, th_w_p, x_w_p = Uw, kw_v, omw, Lw, th_w, xw

    out["wilcox06_2d_parabolic_pde_check"] = {
        "stations": w06_2d_stations,
        "Re_theta_5e6_overlap_scan": w06_2d_scan,
    }

    # Direct DNS verification of Check 2 viscous-sublayer cubic law 1 - tau^+ = (1/3)*gamma_0*(y^+)^3
    # vs. parallel-channel linear law 1 - tau^+ = y^+/Re_tau (Luchini 2017 inner-forcing separation).
    sublayer_check = []
    for rt_s in [2540, 3030, 3630, 4060]:
        dk = parse_tbl(DATA / f"kth_vel_{rt_s}_dns.prof", True)
        Yk_s, ypk_s, Uk_s = dk["y/\\delta_{99}"], dk["y+"], dk["U+"]
        tauk_s = dk["dU+/dy+"] - dk["uv+"]
        Ret_s = float(ypk_s[-1] / Yk_s[-1])
        Ui_s = float(Uk_s[-1])
        ep_s = 1.0 / Ui_s
        F_s = np.maximum(0.0, Ui_s - Uk_s)
        I1_s = float(np.trapezoid(F_s, Yk_s))
        G_s = float(np.trapezoid(F_s**2, Yk_s)) / I1_s
        cn_s = float(np.trapezoid(dk["urms+"] ** 2 - dk["vrms+"] ** 2, Yk_s)) / I1_s
        A_s = kap - (G_s + cn_s) * ep_s * (kap - ep_s)
        gam0 = 1.0 / (I1_s * A_s * Ret_s * Ui_s**2)
        wlaw_int = gam0 * cumulative_trapezoid(Uk_s**2, ypk_s, initial=0.0)
        pts_s = []
        for yq in [2.1, 3.3, 4.8, 8.4, 12.0]:
            j = int(np.argmin(np.abs(ypk_s - yq)))
            ch_ref = float(ypk_s[j] / Ret_s)
            pts_s.append(dict(
                yp=float(ypk_s[j]),
                one_minus_tau_dns=float(1.0 - tauk_s[j]),
                check2_cubic=float((1.0 / 3.0) * gam0 * ypk_s[j] ** 3),
                check1_wlaw=float(wlaw_int[j]),
                chan_linear_ref=ch_ref,
                zpg_over_chan_ratio=float((1.0 - tauk_s[j]) / ch_ref),
            ))
        sublayer_check.append(dict(case=f"KTH_Re{rt_s}", Re_tau=Ret_s, gamma0=float(gam0), samples=pts_s))
    out["viscous_sublayer_cubic_dns_check"] = sublayer_check

    # Direct nonlinear SA (1994) BVP check of Check 11f (chi_ln = +2.135 vs S0/b = -0.230):
    # Theorem 1's O(1/ln Re) logarithmic modulation reverses even the SIGN of SA's linear response
    # up to Re ~ 10^11-10^12 (independently of any buffer layer or wake).
    s_sr = np.linspace(np.log(1e-5), 0.0, 600)
    Ym_sr = np.exp(s_sr)
    sa_sign_rev = []
    # Reference wake offset at Y = 1e-3 for Re = inf:
    def run_sa_logmod(lRe_v):
        lnRe_v = lRe_v * np.log(10.0)
        def t_fn(Yv):
            if lRe_v > 1e5:
                return 1.0 - Yv
            ur = 1.0 + np.log(Yv) / lnRe_v
            return np.maximum(1.0 - Yv * (ur**2 - 2.0 * ur / lnRe_v + 2.0 / (lnRe_v**2)), 1e-12)
        def ode_sr(s, y):
            g, q = y[0], y[1]
            Yv = np.exp(s)
            tv = t_fn(Yv)
            rv = np.minimum(g**2 / (kap_sa**2 * np.maximum(tv, 1e-12)), 10.0)
            gw = rv + cw2 * (rv**6 - rv)
            fw = gw * ((1.0 + cw3**6) / (gw**6 + cw3**6)) ** (1.0 / 6.0)
            dq = (-sig_sa * (cb1 * tv - cw1 * fw * g**2) - g * q - (1.0 + cb2) * (g + q) ** 2) / g
            return np.vstack([q, dq])
        sol = solve_bvp(ode_sr, lambda ya, yb: np.array([ya[0] - kap_sa, yb[0] + yb[1]]), s_sr,
                        np.vstack([kap_sa * (1.0 - 0.5 * Ym_sr), -0.5 * kap_sa * Ym_sr]), tol=1e-9, max_nodes=12000)
        assert sol.success
        Yev = np.exp(sol.x)
        j = int(np.argmin(np.abs(Yev - 1e-3)))
        Yj = float(Yev[j])
        slp = float((t_fn(Yj) / sol.y[0, j] - 1.0 / kap_sa) / Yj)
        if lRe_v > 1e5:
            bint, c1_l = 1.0, 0.0
        else:
            urj = 1.0 + np.log(Yj) / lnRe_v
            bint = float(urj**2 - 2.0 * urj / lnRe_v + 2.0 / (lnRe_v**2))
            c1_l = float((2.0 / lnRe_v) * (urj - 1.0 / lnRe_v))
        return slp, bint, c1_l
    slp_inf, _, _ = run_sa_logmod(1e9)
    wake_off_1e3 = slp_inf - (-0.22979)
    for lRe_v in [4.0, 6.0, 8.0, 12.0, 20.0, 40.0, 100.0, 1e9]:
        slp, bint, c1_l = run_sa_logmod(lRe_v)
        sa_sign_rev.append(dict(
            log10_Re="inf" if lRe_v > 1e5 else lRe_v,
            b_int_at_1e3=bint,
            c1_loc_at_1e3=c1_l,
            bvp_slope_at_1e3=slp,
            bvp_minus_wake=float(slp - wake_off_1e3),
            pointwise_pred=float(-0.22979 * bint),
            check11f_chi_ln_pred=float(-0.22979 * bint + 2.13485 * c1_l),
        ))
    out["sa_logmod_sign_reversal_bvp_check"] = sa_sign_rev

    (OUT / "extra_diagnostics.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
