"""Standalone reproducible script for:
  1. Exact JB_EXACT/JF_EXACT high-T convergence check -> data/trackB_highT_exact.csv
  2. Apples-to-apples 1-loop high-T (w/ and w/o c6_SM_1L) -> data/trackB_vs_1L_highT.csv
"""
from __future__ import annotations

import math
import os

import numpy as np
from scipy.optimize import brentq

import run_all
from matching import G_STAR, msbar_4d_params
from potentials_and_bounce import JB_EXACT, JF_EXACT, find_broken_minimum, solve_bounce_O3

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def eval_1L_ht(Lam: float, T: float, with_c6_SM: bool = True):
    p4 = msbar_4d_params(Lam, T, use_1loop_pole=True)
    g2, gp2, yt2, lam, m2, c6 = p4["g2"], p4["gp2"], p4["yt2"], p4["lam"], p4["m2"], p4["c6"]
    Lb = 2.0 * math.log(p4["mu_bar"] / T) - 2.0 * (math.log(4.0 * math.pi) - 0.5772156649015329)
    Lf = Lb + 4.0 * math.log(2.0)
    Pi_SM = (T**2 / 16.0) * (3.0 * g2 + gp2 + 4.0 * yt2 + 8.0 * lam)
    mD2, mDp2 = g2 * T**2 * 11.0 / 6.0, gp2 * T**2 * 11.0 / 6.0
    mD3, mDp3 = mD2**1.5, mDp2**1.5
    z3 = 1.2020569031595942
    Zb3 = z3 / (128.0 * math.pi**4 * T**2)
    Zf3 = 7.0 * Zb3
    c6_ht_add = ((2.0 * g2**3 + (g2 + gp2) ** 3) / 192.0 * Zb3 - 0.25 * yt2**3 * Zf3) if with_c6_SM else 0.0
    ggp = math.sqrt(g2 * gp2)

    def V4(phi: float) -> float:
        ap2 = phi * phi
        ap4 = ap2 * ap2
        mW2, mZ2, mt2 = 0.25 * g2 * ap2, 0.25 * (g2 + gp2) * ap2, 0.5 * yt2 * ap2
        a11, a22, a12 = mD2 + 0.25 * g2 * ap2, mDp2 + 0.25 * gp2 * ap2, -0.25 * ggp * ap2
        tr, df = 0.5 * (a11 + a22), 0.5 * (a11 - a22)
        rad = math.sqrt(df * df + a12 * a12)
        mh2_t = -m2 + 3.0 * lam * ap2 + 3.75 * c6 * ap4 + Pi_SM + 3.0 * c6 * T**2 * ap2
        mG2_t = -m2 + lam * ap2 + 0.75 * c6 * ap4 + Pi_SM + c6 * T**2 * ap2
        m02_t = -m2 + Pi_SM
        p32 = lambda z: z * math.sqrt(z) if z > 0.0 else 0.0
        v_cub = -(T / (12.0 * math.pi)) * (
            4.0 * mW2**1.5 + 2.0 * mZ2**1.5 + 2.0 * p32(a11) + p32(tr + rad) + p32(tr - rad)
            - 3.0 * mD3 - mDp3 + p32(mh2_t) + 3.0 * p32(mG2_t) - 4.0 * p32(m02_t)
        )
        v_log = (1.0 / (64.0 * math.pi**2)) * (
            6.0 * mW2**2 * (-Lb + 2.0 / 3.0) + 3.0 * mZ2**2 * (-Lb + 2.0 / 3.0) - 12.0 * mt2**2 * (-Lf)
            + (mh2_t**2 - m02_t**2) * (-Lb) + 3.0 * (mG2_t**2 - m02_t**2) * (-Lb)
            + (2.0 * (a11**2 - mD2**2) + (tr + rad) ** 2 - mD2**2 + (tr - rad) ** 2 - mDp2**2) * (-Lb)
        )
        return 0.5 * (-m2 + Pi_SM) * ap2 + 0.25 * (lam + c6 * T**2) * ap4 + (0.125 * c6 + c6_ht_add) * ap4 * ap2 + v_cub + v_log

    sT = math.sqrt(T)
    V3 = lambda p3: V4(p3 * sT) / T
    dV3 = lambda p3: (V3(p3 + max(1e-4, 1e-4 * abs(p3))) - V3(p3 - max(1e-4, 1e-4 * abs(p3)))) / (2.0 * max(1e-4, 1e-4 * abs(p3)))
    mF2 = (V3(0.05) + V3(-0.05)) / 0.0025
    if mF2 <= 0.0:
        return None
    pt, vt = find_broken_minimum(V3, 0.5, 70.0, n_scan=260)
    if vt >= 0.0:
        return None
    try:
        b = solve_bounce_O3(V3, dV3, pt, math.sqrt(mF2), rtol=1e-7, atol=1e-9, n_shoot_iter=50)
    except Exception:
        return None
    return dict(B_eff=b["S3"], V4d_min=T * vt, phi_0_4d=b["phi_0"] * sT,
                mt_over_piT=(p4["yt"] * b["phi_0"] * sT / math.sqrt(2.0)) / (math.pi * T))


def main():
    os.makedirs(DATA_DIR, exist_ok=True)
    p4_ref = msbar_4d_params(700.0, 200.0)
    ht_ex = []
    for T_ht in [150.0, 300.0, 600.0, 1200.0]:
        g2, gp2, yt2 = p4_ref["g2"], p4_ref["gp2"], p4_ref["yt2"]
        phi = 40.0
        mW, mZ, mt = 0.5 * math.sqrt(g2) * phi, 0.5 * math.sqrt(g2 + gp2) * phi, math.sqrt(0.5 * yt2) * phi
        pref = T_ht**4 / (2.0 * math.pi**2)
        jb0, jf0 = -math.pi**4 / 45.0, 7.0 * math.pi**4 / 360.0
        v_ex = pref * (4.0 * (JB_EXACT(mW**2 / T_ht**2) - jb0) + 2.0 * (JB_EXACT(mZ**2 / T_ht**2) - jb0) - 12.0 * (JF_EXACT(mt**2 / T_ht**2) - jf0))
        ge = 0.5772156649015329
        v_ht = (
            (T_ht**2 / 24.0) * (4 * mW**2 + 2 * mZ**2 + 6 * mt**2)
            - (T_ht / (12 * math.pi)) * (4 * mW**3 + 2 * mZ**3)
            - (1 / (64 * math.pi**2)) * (
                4 * mW**4 * (math.log(mW**2 / (16 * math.pi**2 * T_ht**2)) - 1.5 + 2 * ge)
                + 2 * mZ**4 * (math.log(mZ**2 / (16 * math.pi**2 * T_ht**2)) - 1.5 + 2 * ge)
                - 12 * mt**4 * (math.log(mt**2 / (math.pi**2 * T_ht**2)) - 1.5 + 2 * ge)
            )
        )
        rel = abs(v_ex - v_ht) / abs(v_ex)
        ht_ex.append(dict(T=T_ht, phi=phi, mt_over_piT=mt / (math.pi * T_ht), V_exact=v_ex, V_highT_O4=v_ht, rel_err=rel))
    run_all.save_csv(os.path.join(DATA_DIR, "trackB_highT_exact.csv"), ht_ex)

    decomp_rows = []
    for Lam, tlo, thi in [(587.22, 35.0, 68.0), (590.0, 38.0, 72.0), (620.0, 58.0, 88.0), (660.0, 75.0, 98.0), (700.0, 86.0, 108.0)]:
        for flag, lbl in [(False, "1L_highT_noC6"), (True, "1L_highT_withC6")]:
            Ts = np.linspace(tlo, thi, 30)
            pts = [(float(tv), eval_1L_ht(Lam, float(tv), flag)) for tv in Ts]
            pts = [(t, r) for t, r in pts if r is not None]
            if not pts:
                continue
            cv = [r["B_eff"] - 140.0 for _, r in pts]
            br = next(((pts[i - 1][0], pts[i][0]) for i in range(len(pts) - 1, 0, -1) if cv[i] >= 0 and cv[i - 1] < 0), None)
            if not br:
                continue
            def _f(x):
                rx = eval_1L_ht(Lam, x, flag)
                return 1e6 if rx is None else (rx["B_eff"] - 140.0)
            if _f(br[0]) * _f(br[1]) > 0:
                continue
            Tn = float(brentq(_f, br[0], br[1], xtol=1e-3))
            dT = 0.05
            r0, rp, rm = eval_1L_ht(Lam, Tn, flag), eval_1L_ht(Lam, Tn + dT, flag), eval_1L_ht(Lam, Tn - dT, flag)
            if not (r0 and rp and rm):
                continue
            bH = Tn * (rp["B_eff"] - rm["B_eff"]) / (2.0 * dT)
            dVdT = (rp["V4d_min"] - rm["V4d_min"]) / (2.0 * dT)
            alp = (-r0["V4d_min"] + 0.25 * Tn * dVdT) / ((math.pi**2 * G_STAR / 30.0) * Tn**4)
            gw = run_all.gw_sound_wave(alp, bH, Tn, v_w=run_all.V_W)
            decomp_rows.append(dict(Lam=Lam, model=lbl, status="ok", T_n=Tn, alpha=alp, beta_H=bH, mt_over_piT=r0["mt_over_piT"], **gw))
    run_all.save_csv(os.path.join(DATA_DIR, "trackB_vs_1L_highT.csv"), decomp_rows)


if __name__ == "__main__":
    main()
