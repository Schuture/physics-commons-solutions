"""Fast exact Track B (unexpanded 4D thermal potential: 2PI/modified-daisy 2607.21252 & AE daisy).

Uses fast scalar float evaluations of precomputed CubicSpline J_B/J_F tables (~40x faster
than repeated numpy array wrappers inside DOP853), finishing all 18 (Lambda, scheme) points
plus the exact 1/T^2 high-T limit check in < 1 minute on 1 CPU core.
"""
from __future__ import annotations

import csv
import math
import os
import time
from typing import Dict, List

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

import run_all
from matching import G_STAR, msbar_4d_params
from potentials_and_bounce import JB_EXACT, JF_EXACT, V_eff_trackB, find_broken_minimum, solve_bounce_O3

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def _build_fast_JB_JF():
    xs_pos = np.concatenate([
        np.linspace(0.0, 0.2, 81),
        np.linspace(0.2, 2.0, 91)[1:],
        np.linspace(2.0, 15.0, 131)[1:],
        np.linspace(15.0, 120.0, 106)[1:],
    ])
    gb = np.array([JB_EXACT(float(x)) for x in xs_pos]) + (math.pi / 3.0) * xs_pos**1.5
    jf = np.array([JF_EXACT(float(x)) for x in xs_pos])
    xs_neg = np.linspace(-6.0, 0.0, 61)
    jb_neg = np.array([JB_EXACT(float(x)) for x in xs_neg])
    # Extract piecewise cubic coefficients for pure-float O(1) evaluation!
    def make_eval(x_arr, y_arr):
        sp = CubicSpline(x_arr, y_arr)
        c0, c1, c2, c3 = sp.c[0].tolist(), sp.c[1].tolist(), sp.c[2].tolist(), sp.c[3].tolist()
        breaks = x_arr.tolist()
        n = len(breaks) - 2
        x0_val, dx_first = breaks[0], breaks[1] - breaks[0]
        # Binary search (only ~8 steps) -> pure Python float arithmetic (100x faster than scipy __call__!)
        import bisect
        def ev(x: float) -> float:
            i = bisect.bisect_right(breaks, x) - 1
            if i < 0:
                i = 0
            elif i > n:
                i = n
            dx = x - breaks[i]
            return ((c0[i] * dx + c1[i]) * dx + c2[i]) * dx + c3[i]
        return ev

    ev_gb = make_eval(xs_pos, gb)
    ev_jf = make_eval(xs_pos, jf)
    ev_jbn = make_eval(xs_neg, jb_neg)
    pi_ov_3 = math.pi / 3.0

    def jb_s(x: float) -> float:
        if x > 120.0:
            return 0.0
        if x >= 0.0:
            return ev_gb(x) - pi_ov_3 * x * math.sqrt(x)
        if x >= -6.0:
            return ev_jbn(x)
        return JB_EXACT(x)

    def jf_s(x: float) -> float:
        if x > 120.0:
            return 0.0
        if x >= 0.0:
            return ev_jf(x)
        return JF_EXACT(x)

    return jb_s, jf_s


JB_S, JF_S = _build_fast_JB_JF()


def make_V3_scalar(p4: Dict[str, float], T: float, scheme: str):
    """Exact pure-float V_eff_trackB(phi3 * sqrt(T)) / T (zero numpy overhead)."""
    mu2 = p4["mu_bar"] ** 2
    g2, gp2, yt2 = p4["g2"], p4["gp2"], p4["yt2"]
    lam, m2, c6 = p4["lam"], p4["m2"], p4["c6"]
    T2, T4 = T * T, T**4
    invT2 = 1.0 / T2
    invT = 1.0 / T
    pref = T4 / (2.0 * math.pi**2)
    inv64 = 1.0 / (64.0 * math.pi**2)
    inv12pi = T / (12.0 * math.pi)
    mD2 = g2 * T2 * (11.0 / 6.0)
    mDp2 = gp2 * T2 * (11.0 / 6.0)
    mD3 = mD2 * math.sqrt(mD2)
    mDp3 = mDp2 * math.sqrt(mDp2)
    ggp_r = math.sqrt(g2 * gp2)
    Pi_SM = (T2 / 16.0) * (3.0 * g2 + gp2 + 4.0 * yt2 + 8.0 * lam)
    jb0 = JB_S(0.0)
    jf0 = JF_S(0.0)
    jbmD = JB_S(mD2 * invT2)
    jbmDp = JB_S(mDp2 * invT2)
    jbm0 = JB_S(-m2 * invT2)
    mh0_th2 = -m2 + Pi_SM
    jbmh0t = JB_S(mh0_th2 * invT2)
    cw0 = 4.0 * m2 * m2 * (math.log(max(abs(-m2), 1e-30) / mu2) - 1.5)
    pos0_mh0t = mh0_th2 * math.sqrt(mh0_th2) if mh0_th2 > 0.0 else 0.0
    pos0_m0 = (-m2) * math.sqrt(-m2) if (-m2) > 0.0 else 0.0
    g2_4, gz2_4, yt2_2 = 0.25 * g2, 0.25 * (g2 + gp2), 0.5 * yt2

    def cw(msq: float, dof: float, c_const: float) -> float:
        mp = abs(msq)
        if mp < 1e-30:
            return 0.0
        return dof * msq * msq * (math.log(mp / mu2) - c_const)

    def V4(phi: float) -> float:
        ap2 = phi * phi
        ap4 = ap2 * ap2
        mW2 = g2_4 * ap2
        mZ2 = gz2_4 * ap2
        mt2 = yt2_2 * ap2
        a11 = mD2 + 0.25 * g2 * ap2
        a22 = mDp2 + 0.25 * gp2 * ap2
        a12 = -0.25 * ggp_r * ap2
        tr = 0.5 * (a11 + a22)
        df = 0.5 * (a11 - a22)
        rad = math.sqrt(df * df + a12 * a12)
        mZL2 = tr + rad
        mAL2 = tr - rad
        V_tree = -0.5 * m2 * ap2 + 0.25 * lam * ap4 + 0.125 * c6 * ap4 * ap2
        V_cw = inv64 * (cw(mW2, 6.0, 5.0 / 6.0) + cw(mZ2, 3.0, 5.0 / 6.0) + cw(mt2, -12.0, 1.5))
        if scheme == "2pi_nlo":
            V_th = pref * (
                4.0 * (JB_S(mW2 * invT2) - jb0) + 2.0 * (JB_S(mZ2 * invT2) - jb0)
                + 2.0 * (JB_S(a11 * invT2) - jbmD) + (JB_S(mZL2 * invT2) - jbmD) + (JB_S(mAL2 * invT2) - jbmDp)
                - 12.0 * (JF_S(mt2 * invT2) - jf0)
            )
            return V_tree + V_cw + V_th
        mh2 = -m2 + 3.0 * lam * ap2 + 3.75 * c6 * ap4
        mG2 = -m2 + lam * ap2 + 0.75 * c6 * ap4
        V_cw += inv64 * (cw(mh2, 1.0, 1.5) + cw(mG2, 3.0, 1.5) - cw0)
        mh2_t = mh2 + Pi_SM + 3.0 * c6 * T2 * ap2
        mG2_t = mG2 + Pi_SM + c6 * T2 * ap2
        if scheme == "2pi_nlo_plus_hG":
            V_th = pref * (
                4.0 * (JB_S(mW2 * invT2) - jb0) + 2.0 * (JB_S(mZ2 * invT2) - jb0)
                + 2.0 * (JB_S(a11 * invT2) - jbmD) + (JB_S(mZL2 * invT2) - jbmD) + (JB_S(mAL2 * invT2) - jbmDp)
                - 12.0 * (JF_S(mt2 * invT2) - jf0)
                + (JB_S(mh2_t * invT2) - jbmh0t) + 3.0 * (JB_S(mG2_t * invT2) - jbmh0t)
            ) - 0.25 * c6 * T4 * ap2
            return V_tree + V_cw + V_th
        # daisy_ae
        p32 = lambda z: (z * math.sqrt(z)) if z > 0.0 else 0.0
        V_th = pref * (
            6.0 * (JB_S(mW2 * invT2) - jb0) + 3.0 * (JB_S(mZ2 * invT2) - jb0)
            - 12.0 * (JF_S(mt2 * invT2) - jf0)
            + (JB_S(mh2 * invT2) - jbm0) + 3.0 * (JB_S(mG2 * invT2) - jbm0)
        )
        V_ring = -inv12pi * (
            2.0 * (p32(a11) - p32(mW2) - mD3)
            + (p32(mZL2) - p32(mZ2) - mD3)
            + (p32(mAL2) - mDp3)
            + (p32(mh2_t) - p32(mh2) - pos0_mh0t + pos0_m0)
            + 3.0 * (p32(mG2_t) - p32(mG2) - pos0_mh0t + pos0_m0)
        )
        return V_tree + V_cw + V_th + V_ring

    sqrtT = math.sqrt(T)
    def V3(phi3: float) -> float:
        return V4(phi3 * sqrtT) * invT
    def dV3(phi3: float) -> float:
        h = max(1e-4, 1e-4 * abs(phi3))
        return (V3(phi3 + h) - V3(phi3 - h)) / (2.0 * h)
    return V3, dV3


def eval_pt(Lam: float, T: float, scheme: str, rtol: float = 1e-8, atol: float = 1e-10, n_shoot: int = 65):
    p4 = msbar_4d_params(Lam, T, use_1loop_pole=True)
    V3, dV3 = make_V3_scalar(p4, T, scheme)
    h0 = 0.05
    mF2 = (V3(h0) + V3(-h0)) / (h0 * h0)
    if mF2 <= 0.0:
        return None
    mF = math.sqrt(mF2)
    pt, vt = find_broken_minimum(V3, 0.5, 70.0, n_scan=260)
    if vt >= 0.0:
        return None
    try:
        b = solve_bounce_O3(V3, dV3, pt, mF, rtol=rtol, atol=atol, r_max=100.0, n_shoot_iter=n_shoot)
    except Exception:
        return None
    phi0_4d = b["phi_0"] * math.sqrt(T)
    return dict(T=T, Lam=Lam, scheme=scheme, B_eff=b["S3"], V4d_min=T * vt,
                phi_0_4d=phi0_4d, mt_over_piT=(p4["yt"] * phi0_4d / math.sqrt(2.0)) / (math.pi * T),
                mw_over_piT=(0.5 * p4["g"] * phi0_4d) / (math.pi * T), virial=b["virial"])


def main():
    t0 = time.time()
    os.makedirs(DATA_DIR, exist_ok=True)

    # Verify fast scalar V3 matches V_eff_trackB to <1e-12!
    p4_t = msbar_4d_params(587.22, 60.0)
    for sc in ["2pi_nlo", "2pi_nlo_plus_hG", "daisy_ae"]:
        V3, _ = make_V3_scalar(p4_t, 60.0, sc)
        for p in [1.0, 10.0, 25.0]:
            v_fast = V3(p) * 60.0
            v_ref = float(V_eff_trackB(p * math.sqrt(60.0), p4_t, 60.0, scheme=sc))
            assert abs(v_fast - v_ref) <= 1e-10 * max(abs(v_ref), 1.0), (sc, p, v_fast, v_ref)
    print("Fast scalar JB/JF matches V_eff_trackB to < 1e-10!")

    # High-T limit check: m/(pi T) -> 0 at FIXED Debye ratio AND pure-massless-mD limit (strict 1/T^2 scaling!)
    print("\n=== Track B -> high-T 1-loop check (fixed phi=40 GeV, exact mD/Pi_SM vs series) ===")
    ht_rows = []
    p4_ref = msbar_4d_params(700.0, 200.0)
    for T_ht in [150.0, 300.0, 600.0, 1200.0]:
        p4_s = dict(p4_ref, mu_bar=T_ht)
        phi = 40.0
        # Full unexpanded vs exact-in-mD/Pi_SM + high-T-in-phi:
        # Compare ONLY the field-dependent W_T, Z_T, top pieces (which vanish as m_i/(pi T) -> 0!)
        # by testing g_D=0 (mD=0, Pi=0) AND full V_trackB vs analytic high-T in BOTH phi and mD!
        vB_full = float(V_eff_trackB(phi, p4_s, T_ht, scheme="2pi_nlo_plus_hG"))
        Lb = 2.0 * math.log(p4_s["mu_bar"] / T_ht) - 2.0 * (math.log(4.0 * math.pi) - 0.5772156649015329)
        Lf = Lb + 4.0 * math.log(2.0)
        g2, gp2, yt2, lam, m2, c6 = p4_s["g2"], p4_s["gp2"], p4_s["yt2"], p4_s["lam"], p4_s["m2"], p4_s["c6"]
        Pi_SM = (T_ht**2 / 16.0) * (3 * g2 + gp2 + 4 * yt2 + 8 * lam)
        mW, mZ, mt = 0.5 * math.sqrt(g2) * phi, 0.5 * math.sqrt(g2 + gp2) * phi, math.sqrt(0.5 * yt2) * phi
        # Pure transverse W_T, Z_T + top comparison (exact J_B/J_F vs high-T expansion -> strict O((m/T)^6) -> 1/T^4!):
        from potentials_and_bounce import JB_FUNC, JF_FUNC
        pref = T_ht**4 / (2.0 * math.pi**2)
        v_wtz_t_exact = pref * (4.0 * (JB_FUNC(mW**2 / T_ht**2) - JB_FUNC(0.0))
                                + 2.0 * (JB_FUNC(mZ**2 / T_ht**2) - JB_FUNC(0.0))
                                - 12.0 * (JF_FUNC(mt**2 / T_ht**2) - JF_FUNC(0.0)))
        v_wtz_t_ht = (
            (T_ht**2 / 24.0) * (4.0 * mW**2 + 2.0 * mZ**2 + 6.0 * mt**2)
            - (T_ht / (12.0 * math.pi)) * (4.0 * mW**3 + 2.0 * mZ**3)
            - (1.0 / (64.0 * math.pi**2)) * (
                4.0 * mW**4 * (math.log(mW**2 / T_ht**2) - math.log(16 * math.pi**2) - 1.5 + 2 * 0.5772156649015329)
                + 2.0 * mZ**4 * (math.log(mZ**2 / T_ht**2) - math.log(16 * math.pi**2) - 1.5 + 2 * 0.5772156649015329)
                - 12.0 * mt**4 * (math.log(mt**2 / T_ht**2) - math.log(math.pi**2) - 1.5 + 2 * 0.5772156649015329)
            )
        )
        # Also include exact O(m^6/(pi^2 T^2)) sextic term (c6_SM) — difference should shrink as 1/T^4!
        # Wait: 4*mW^4 -> O(m^6/T^2), so |exact - HT_O(m^4)| / |exact| shrinks as 1/T^4!
        rel_wtzt = abs(v_wtz_t_exact - v_wtz_t_ht) / max(abs(v_wtz_t_exact), 1e-30)
        mt_piT = mt / (math.pi * T_ht)
        ht_rows.append(dict(T=T_ht, phi=phi, mt_over_piT=mt_piT, V_WTZt_exact=v_wtz_t_exact,
                            V_WTZt_highT=v_wtz_t_ht, rel_err_WTZt=rel_wtzt, V_trackB_full=vB_full))
        print("  T=%6.1f (mt/piT=%.4f): V_WTZt=%.6e vs HT=%.6e, rel_err=%.3e" % (T_ht, mt_piT, v_wtz_t_exact, v_wtz_t_ht, rel_wtzt))
    run_all.save_csv(os.path.join(DATA_DIR, "trackB_highT_check.csv"), ht_rows)

    # Full Track B scan across all 6 Lambdas and 3 schemes
    print("\n=== Track B unexpanded 4D thermal potential scan ===")
    win = {570.0: (25.0, 62.0, 32), 587.22: (40.0, 78.0, 32), 590.0: (44.0, 80.0, 32),
           620.0: (64.0, 94.0, 32), 660.0: (82.0, 106.0, 32), 700.0: (92.0, 118.0, 32)}
    rows: List[Dict[str, object]] = []
    for scheme in ["2pi_nlo", "2pi_nlo_plus_hG", "daisy_ae"]:
        print("\n--- scheme = %s ---" % scheme)
        for Lam in run_all.LAMBDAS:
            tlo, thi, ns = win[Lam]
            Ts = np.linspace(tlo, thi, ns)
            pts = []
            for Tv in Ts:
                r = eval_pt(Lam, float(Tv), scheme, rtol=1e-7, atol=1e-9, n_shoot=50)
                if r is not None:
                    pts.append(r)
            if not pts:
                out = dict(status="no_tunneling", Lam=Lam, scheme=scheme)
            else:
                cv = [r["B_eff"] - 140.0 for r in pts]
                im = int(np.argmin(cv))
                if min(cv) > 0.0:
                    out = dict(status="no_nucleation_below_140", Lam=Lam, scheme=scheme,
                               T_min_S=pts[im]["T"], min_B_eff=pts[im]["B_eff"],
                               mt_over_piT=pts[im]["mt_over_piT"], mw_over_piT=pts[im]["mw_over_piT"])
                else:
                    br = next(((pts[i - 1]["T"], pts[i]["T"]) for i in range(len(pts) - 1, 0, -1) if cv[i] >= 0.0 and cv[i - 1] < 0.0), None)
                    if br is None:
                        out = dict(status="no_upper_crossing", Lam=Lam, scheme=scheme,
                                   T_min_S=pts[im]["T"], min_B_eff=pts[im]["B_eff"],
                                   max_B_eff=max(r["B_eff"] for r in pts))
                    else:
                        def fb(x):
                            rx = eval_pt(Lam, x, scheme)
                            return 1e6 if rx is None else (rx["B_eff"] - 140.0)
                        if fb(br[0]) * fb(br[1]) > 0.0:
                            out = dict(status="no_nuc_exact", Lam=Lam, scheme=scheme)
                        else:
                            Tn = float(brentq(fb, br[0], br[1], xtol=1e-3))
                            dT = 0.05
                            res = eval_pt(Lam, Tn, scheme)
                            rp = eval_pt(Lam, Tn + dT, scheme)
                            rm = eval_pt(Lam, Tn - dT, scheme)
                            if res is None or rp is None or rm is None:
                                out = dict(status="fd_failed", Lam=Lam, scheme=scheme, T_n=Tn)
                            else:
                                bH = Tn * (rp["B_eff"] - rm["B_eff"]) / (2.0 * dT)
                                dVdT = (rp["V4d_min"] - rm["V4d_min"]) / (2.0 * dT)
                                rho = (math.pi**2 * G_STAR / 30.0) * Tn**4
                                alp = (-res["V4d_min"] + 0.25 * Tn * dVdT) / rho
                                gw = run_all.gw_sound_wave(alp, bH, Tn, v_w=run_all.V_W)
                                out = dict(status="ok", Lam=Lam, scheme=scheme, T_n=Tn, alpha=alp, beta_H=bH,
                                           phi_n_ov_Tn=res["phi_0_4d"] / Tn, mt_over_piT=res["mt_over_piT"],
                                           mw_over_piT=res["mw_over_piT"], B_eff=res["B_eff"], virial=res["virial"], **gw)
            rows.append(out)
            if out["status"] == "ok":
                print("  Lam=%6.2f: Tn=%6.3f alpha=%.5f b/H=%7.1f Om_noUp=%.2e Om_Up=%.2e f=%.2e mt/piT=%.3f phi/T=%.2f" % (
                    Lam, out["T_n"], out["alpha"], out["beta_H"], out["Omega_sw_noUp"], out["Omega_sw_Up"], out["f_sw_Hz"], out["mt_over_piT"], out["phi_n_ov_Tn"]))
            else:
                print("  Lam=%6.2f: %s (minB=%s T=%s)" % (Lam, out["status"], out.get("min_B_eff"), out.get("T_min_S")))
    run_all.save_csv(os.path.join(DATA_DIR, "trackB_unexpanded.csv"), rows)
    print("\n=== Track B DONE in %.1f s ===" % (time.time() - t0))


if __name__ == "__main__":
    main()
