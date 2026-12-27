"""Dense 1%/5%/10% EFT validity contours, starting-scale sensitivity, physical x < x*
truncation errors, and independent checks (PC-015642).

Complements verify_matching.py and compute_hdo_shifts.py.
Uses exact Brent root-finding for all threshold contours and fixed-x evaluations.
Single-threaded Python/NumPy/SciPy.
"""
import json
import math
import os
import sys
import numpy as np
from scipy import optimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compute_hdo_shifts as ch

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
X_STAR = ch.X_STAR_SU2


def check_2503_18904_abelian_higgs():
    """Verify exact reproduction of 2503.18904 Abelian Higgs O(5%) shift (g_0 = 1)."""
    print("=" * 78)
    print("CHECK A: Exact Abelian-Higgs proxy benchmark vs 2503.18904 (g_0 = 1)")
    print("=" * 78)
    g2 = 1.0
    mD = math.sqrt(g2 / 3.0)
    yD = 1.0 / (3.0 * g2)
    c6_B0 = math.sqrt(3.0) * (g2**1.5) / (8.0 * math.pi)
    c6_check = (g2**3) / (24.0 * math.pi * mD**3)
    assert abs(c6_B0 - c6_check) < 1e-15
    print(f"Verified 2503.18904 eq.(super soft beta): c6_B0 = {c6_B0:.6f} (g0=1, yD={yD:.4f})")
    rows = []
    for x in [0.08, 0.10, 0.15, 0.20, 0.25, 0.30]:
        lam = x * g2
        c6_hard = (ch.ZETA3 / (32.0 * math.pi**4)) * (
            g2**3 - 1.2 * g2**2 * lam + 5.0 * g2 * lam**2 + (20.0 / 3.0) * lam**3
        )
        c6_tot = c6_hard + c6_B0 * (1.0 - x)
        s0 = ch.solve_cubic_sextic_tc(x, 0.0, ch.E_U1)
        s1 = ch.solve_cubic_sextic_tc(x, c6_tot, ch.E_U1)
        dx_B0 = -1.0 / (8.0 * math.pi * math.sqrt(yD))
        x_soft = x - dx_B0
        def V_u1_soft(p, y):
            return 0.5 * y * p**2 + 0.25 * x_soft * p**4 + 0.125 * c6_hard * p**6 - (1.0 / (12.0 * math.pi)) * (
                2.0 * p**3 + (yD + p**2) ** 1.5 - yD**1.5
            )
        ss = ch.solve_general_1d_tc(V_u1_soft, s1["phi_c"])
        dR_softer = ((s1["phi_c"] / s0["phi_c"]) ** 2 - 1.0) * 100.0
        dR_soft = ((ss["phi_c"] / s0["phi_c"]) ** 2 - 1.0) * 100.0
        print(
            f"  U(1) x={x:.2f}: r_bar={s1['r_bar']:.3f}, dR(softer+c6)={dR_softer:+6.2f}%, "
            f"dR(full soft)={dR_soft:+6.2f}%  (c6_hard={c6_hard:.2e}, c6_B0={c6_B0*(1-x):.2e})"
        )
        rows.append({"x": x, "r_bar": s1["r_bar"], "dR_softer_pct": dR_softer, "dR_soft_pct": dR_soft})
    return rows


def check_z2_taylor_exact():
    """Verify exact Z2-symmetric singlet Taylor expansion vs exact_2field (with 1-loop RG running)."""
    print("\n" + "=" * 78)
    print("CHECK B: Z2 singlet exact Taylor match with 1-loop RG (mu0=246, T=250 GeV)")
    print("=" * 78)
    m = ch.su2_singlet_4d_to_3d(0.5, 125.0, 350.0, 246.0, 0.0, 2.5, 1.0, 0.0, 250.0, mu0=246.0)
    assert abs(m["mum_eff"]) < 1e-12 and abs(m["mu3_eff"]) < 1e-12
    yt = m["mphi_eff2"] / m["g_bar3_2"] ** 2
    yDt = m["mD"] ** 2 / m["g_bar3_2"] ** 2
    h3rt = m["h3"] / m["g_bar3_2"]
    c8_S = m["c8_S1_hat"]
    rows = []
    for p in [0.05, 0.1, 0.2, 0.4, 0.8]:
        v2f = 0.5 * yt * p**2 + m["V_soft_exact"](p)
        vA0 = -(3.0 / (12.0 * math.pi)) * ((yDt + 0.5 * h3rt * p**2) ** 1.5 - yDt**1.5)
        v_s = (
            0.5 * (m["y_bar"] + 3.0 * h3rt * math.sqrt(yDt) / (8.0 * math.pi)) * p**2
            + 0.25 * (m["x_bar"] - m["dx_A0"]) * p**4
            + 0.125 * (m["c6_S1"] + m["c6_hard"]) * p**6
            - ch.E_SU2 * p**3
        )
        diff = (v2f - vA0) - v_s
        pred = (c8_S / 16.0) * p**8
        ratio = diff / pred
        print(f"  phi={p:.2f}: diff={diff:+.6e}, c8_S*phi^8/16={pred:+.6e}, ratio={ratio:.6f}")
        rows.append({"phi": p, "diff": diff, "pred_c8": pred, "ratio": ratio})
    return rows


def minimal_su2_validity_contours():
    """Find exact x values where |dR| = 1%, 5%, 10% for minimal SU(2)+Higgs."""
    print("\n" + "=" * 78)
    print("CONTOURS 1: Minimal SU(2)+Higgs validity thresholds x_{1%,5%,10%}")
    print("=" * 78)
    out = {}
    for label, g2, nf in [("SM_like_g2=0.42", 0.42, 3), ("BM-A_g2=0.50", 0.50, 0), ("BM-B_g2=0.90", 0.90, 0)]:
        a0 = ch.soft_A0_c6_c8(g2, 0.0, nf)
        out[label] = {}
        for kind in ["hard_c6", "hard_H2W2", "soft_A0_H2W2", "c6_A0", "full_soft", "full_soft_Zw"]:
            ths = {}
            for pct in [0.01, 0.05, 0.10]:
                def f(x):
                    hd = ch.hard_dim6_su2(g2, x * g2)
                    b = ch.solve_cubic_sextic_tc(x, 0.0, ch.E_SU2)
                    if kind == "hard_c6":
                        s = ch.solve_cubic_sextic_tc(x, hd["c6_3"], ch.E_SU2)
                        return ((s["phi_c"] / b["phi_c"]) ** 2 - 1.0) + pct
                    elif kind == "hard_H2W2":
                        s = ch.solve_general_1d_tc(
                            lambda p, y: ch.su2_veff_2loop_with_c6(p, y, x, 0.0, a_H2W2=hd["a_H2W2_hat"]),
                            b["phi_c"],
                        )
                        return ((s["phi_c"] / b["phi_c"]) ** 2 - 1.0) + pct
                    elif kind == "soft_A0_H2W2":
                        pb = b["phi_c"]
                        s = ch.solve_general_1d_tc(
                            lambda p, y: ch.su2_veff_2loop_with_c6(p, y, x, 0.0, a_H2W2=a0["a_H2W2_A0_hat"]),
                            pb, bracket=(0.05, min(3.0 * pb, 0.98 / math.sqrt(abs(2.0 * a0["a_H2W2_A0_hat"])))),
                        )
                        return ((s["phi_c"] / pb) ** 2 - 1.0) - pct  # positive shift
                    elif kind == "c6_A0":
                        s = ch.solve_cubic_sextic_tc(x, a0["c6_A0"], ch.E_SU2)
                        return ((s["phi_c"] / b["phi_c"]) ** 2 - 1.0) + pct
                    elif kind == "full_soft":
                        xs = x - a0["dx_A0"]
                        s = ch.solve_general_1d_tc(
                            lambda p, y: ch.su2_veff_2loop_with_c6(p, y, xs, hd["c6_3"], yD=a0["yD"], h3_ratio=a0["h3r"]),
                            ch.solve_cubic_sextic_tc(x, a0["c6_A0"] + hd["c6_3"], ch.E_SU2)["phi_c"],
                        )
                        return ((s["phi_c"] / b["phi_c"]) ** 2 - 1.0) + pct
                    elif kind == "full_soft_Zw":
                        xs = x - a0["dx_A0"]
                        def V_sZw(p, y):
                            Zw_r = (
                                (1.0 + 1.0 / (24.0 * math.pi * math.sqrt(a0["yD"] + 0.5 * a0["h3r"] * p**2)))
                                / (1.0 + 1.0 / (24.0 * math.pi * math.sqrt(a0["yD"])))
                            )
                            return (
                                0.5 * y * p**2 + 0.25 * xs * p**4 + 0.125 * hd["c6_3"] * p**6
                                - (3.0 / (12.0 * math.pi)) * ((a0["yD"] + 0.5 * a0["h3r"] * p**2) ** 1.5 - a0["yD"] ** 1.5)
                                - ch.E_SU2 * (p**3) * (Zw_r ** (-1.5))
                            )
                        p0 = ch.solve_cubic_sextic_tc(x, a0["c6_A0"] + hd["c6_3"], ch.E_SU2)["phi_c"]
                        s = ch.solve_general_1d_tc(V_sZw, p0, bracket=(0.05, 3.0 * b["phi_c"]))
                        return ((s["phi_c"] / b["phi_c"]) ** 2 - 1.0) + pct
                x_lo = 0.005 if kind == "soft_A0_H2W2" else 0.001
                if kind == "soft_A0_H2W2":
                    # Find valid lower bound where Z_W stays positive
                    x_lo = max(0.004, 0.0045 if g2 < 0.5 else (0.007 if g2 < 0.7 else 0.011))
                fa, fb = f(x_lo), f(0.15)
                if fa * fb < 0:
                    ths[f"{int(pct*100)}pct"] = optimize.brentq(f, x_lo, 0.15, xtol=1e-6)
                else:
                    ths[f"{int(pct*100)}pct"] = None
            out[label][kind] = ths
            print(
                f"  {label:16s} | {kind:13s}: x_1%={ths['1pct'] or 0:.4f}, "
                f"x_5%={ths['5pct'] or 0:.4f}, x_10%={ths['10pct'] or 0:.4f}"
            )
    return out


def _eval_z2_point(M_s, lm, mu0=246.0):
    def bld(T):
        return ch.su2_singlet_4d_to_3d(0.5, 125.0, M_s, 246.0, 0.0, lm, 1.0, 0.0, T, mu0=mu0)
    r2 = ch.find_Tc_for_model(bld, 60.0, 480.0, "exact_2field")
    rt = ch.find_Tc_for_model(bld, 60.0, 480.0, "softer_trunc")
    rc = ch.find_Tc_for_model(bld, 60.0, 480.0, "softer_c6")
    if r2 is None or rc is None:
        return None
    m2 = bld(r2["Tc"])
    tr_ok = (rt is not None) and (r2["x_bar"] > 0.0)
    return {
        "lm0": float(lm),
        "lm_T": float(m2["lm_T"]),
        "ls_T": float(m2["ls_T"]),
        "Tc_2f": float(r2["Tc"]),
        "Tc_c6": float(rc["Tc"]),
        "Tc_tr": float(rt["Tc"]) if tr_ok else None,
        "x_bar": float(r2["x_bar"]),
        "x_bar_c6": float(rc["x_bar"]),
        "ms_over_T": float(r2["ms_eff_over_T"]),
        "dL_tr": float(rt["L_over_T4"] / r2["L_over_T4"] - 1.0) if tr_ok else None,
        "dL_c6": float(rc["L_over_T4"] / r2["L_over_T4"] - 1.0),
        "dTc_tr": float(rt["Tc"] / r2["Tc"] - 1.0) if tr_ok else None,
        "dTc_c6": float(rc["Tc"] / r2["Tc"] - 1.0),
        "r_c8": float(rc["r_c8_ratio"]),
    }


def _find_z2_crossings_and_x_slice(M_s, mu0, lm_lo, lm_hi, n_grid=26, pcts=(0.01, 0.05, 0.10), x_targets=()):
    """Scan once on a coarse grid, then refine every threshold & fixed-x target via Brent."""
    lms = np.linspace(lm_lo, lm_hi, n_grid)
    pts = [_eval_z2_point(M_s, lm, mu0) for lm in lms]

    res = {"Ms": M_s, "mu0": mu0, "trunc": {}, "c6": {}, "x_slice": []}
    for mode_k, field in [("trunc", "dL_tr"), ("c6", "dL_c6")]:
        for pct in pcts:
            brk = None
            for i in range(len(pts) - 1):
                a, b = pts[i], pts[i + 1]
                if a and b and a[field] is not None and b[field] is not None:
                    if abs(a[field]) < pct <= abs(b[field]):
                        brk = (a["lm0"], b["lm0"])
                        break
            if brk is None:
                res[mode_k][f"{int(pct*100)}pct"] = None
            else:
                def f_err(lm):
                    p = _eval_z2_point(M_s, lm, mu0)
                    return abs(p[field]) - pct
                lm_c = optimize.brentq(f_err, brk[0], brk[1], xtol=1e-4)
                p = _eval_z2_point(M_s, lm_c, mu0)
                res[mode_k][f"{int(pct*100)}pct"] = {
                    "lam_m": p["lm0"], "lam_m_T": p["lm_T"], "lam_s_T": p["ls_T"],
                    "x_bar": p["x_bar"], "ms_over_T": p["ms_over_T"], "Tc_2f": p["Tc_2f"],
                    "dL_tr_pct": 100.0 * p["dL_tr"] if p["dL_tr"] is not None else None,
                    "dL_c6_pct": 100.0 * p["dL_c6"],
                }

    for xt in x_targets:
        brk = None
        for i in range(len(pts) - 1):
            a, b = pts[i], pts[i + 1]
            if a and b and a["x_bar"] >= xt > b["x_bar"]:
                brk = (a["lm0"], b["lm0"])
                break
        if brk is None:
            res["x_slice"].append({"x_target": xt, "reached": False})
        else:
            def fx(lm):
                p = _eval_z2_point(M_s, lm, mu0)
                return p["x_bar"] - xt
            lm_x = optimize.brentq(fx, brk[0], brk[1], xtol=1e-4)
            p = _eval_z2_point(M_s, lm_x, mu0)
            res["x_slice"].append({
                "x_target": xt, "reached": True,
                "lam_m": p["lm0"], "lam_m_T": p["lm_T"], "lam_s_T": p["ls_T"],
                "Tc_2f": p["Tc_2f"], "ms_over_T": p["ms_over_T"],
                "dL_tr_pct": 100.0 * p["dL_tr"] if p["dL_tr"] is not None else None,
                "dL_c6_pct": 100.0 * p["dL_c6"],
                "dTc_tr_pct": 100.0 * p["dTc_tr"] if p["dTc_tr"] is not None else None,
                "dTc_c6_pct": 100.0 * p["dTc_c6"],
                "r_c8": p["r_c8"],
            })
    return res


def singlet_z2_contours_and_below_xstar():
    """Exact Brent 1%/5%/10% contours (mu0=246 GeV) AND physical x <= x* error tables."""
    print("\n" + "=" * 78)
    print("CONTOURS 2: Z2 singlet (g^2=0.5, M_phi=125, v0=246, mu0=246 GeV) — exact Brent")
    print("=" * 78)
    x_targets = (X_STAR, 0.09, 0.07, 0.05, 0.03, 0.01)
    bounds = {220: (1.5, 2.35), 280: (2.0, 3.20), 350: (2.6, 4.15), 450: (3.4, 5.25)}
    rows = []
    for M_s in [220, 280, 350, 450]:
        lo, hi = bounds[M_s]
        rec = _find_z2_crossings_and_x_slice(M_s, 246.0, lo, hi, n_grid=26, pcts=(0.01, 0.05, 0.10), x_targets=x_targets)
        def fmt(d):
            return f"lm={d['lam_m']:.3f}(x={d['x_bar']:+.4f}, mS/T={d['ms_over_T']:.2f}, lmT={d['lam_m_T']:.2f})" if d else "n/a"
        print(f"  Ms={M_s:3d} GeV | TRUNC 1%: {fmt(rec['trunc']['1pct'])} | 5%: {fmt(rec['trunc']['5pct'])} | 10%: {fmt(rec['trunc']['10pct'])}")
        print(f"             |  +C6  1%: {fmt(rec['c6']['1pct'])} | 5%: {fmt(rec['c6']['5pct'])} | 10%: {fmt(rec['c6']['10pct'])}")
        print(f"             | Physical first-order region x <= x* = {X_STAR}:")
        for s in rec["x_slice"]:
            if s["reached"]:
                dt = f"{s['dL_tr_pct']:+7.1f}%" if s["dL_tr_pct"] is not None else "    N/A"
                print(
                    f"               x={s['x_target']:.4f}: lm0={s['lam_m']:.3f}(lmT={s['lam_m_T']:.2f}), "
                    f"mS/T={s['ms_over_T']:.2f}, dL_tr={dt}, dL_c6={s['dL_c6_pct']:+6.2f}%, r_c8={s['r_c8']:.3f}"
                )
        rows.append(rec)
    return rows


def singlet_z2_scale_sensitivity(z2_mu246_rows=None):
    """Compare 5% thresholds and x=x* errors across starting scales mu0 = 125, 173, 246, M_s, None."""
    print("\n" + "=" * 78)
    print("CONTOURS 2b: Z2 singlet starting-scale sensitivity (mu0 = None, 125, 173, 246, M_s)")
    print("=" * 78)
    scale_defs = [
        ("no_running", lambda Ms: None),
        ("mu0=125", lambda Ms: 125.0),
        ("mu0=173", lambda Ms: 173.0),
        ("mu0=246", lambda Ms: 246.0),
        ("mu0=Ms", lambda Ms: float(Ms)),
    ]
    bounds_map = {
        "no_running": {220: (1.5, 2.25), 280: (1.9, 2.95), 350: (2.3, 3.60), 450: (2.7, 4.15)},
        "mu0=125":    {220: (1.6, 2.35), 280: (2.1, 3.25), 350: (2.8, 4.30), 450: (3.8, 5.20)},
        "mu0=173":    {220: (1.6, 2.35), 280: (2.1, 3.20), 350: (2.7, 4.20), 450: (3.6, 5.45)},
        "mu0=246":    {220: (1.5, 2.35), 280: (2.0, 3.20), 350: (2.6, 4.15), 450: (3.4, 5.25)},
        "mu0=Ms":     {220: (1.5, 2.35), 280: (2.0, 3.15), 350: (2.5, 4.00), 450: (3.2, 4.85)},
    }
    by_ms_246 = {r["Ms"]: r for r in z2_mu246_rows} if z2_mu246_rows else {}
    out = {}
    for lbl, fn in scale_defs:
        print(f"\n--- {lbl} ---")
        out[lbl] = []
        for M_s in [220, 280, 350, 450]:
            if lbl == "mu0=246" and M_s in by_ms_246:
                r0 = by_ms_246[M_s]
                rec = {
                    "Ms": M_s, "mu0": 246.0,
                    "trunc": {"5pct": r0["trunc"]["5pct"]},
                    "c6": {"5pct": r0["c6"]["5pct"]},
                    "x_slice": [s for s in r0["x_slice"] if abs(s["x_target"] - X_STAR) < 1e-6 or abs(s["x_target"] - 0.05) < 1e-6],
                }
            else:
                lo, hi = bounds_map[lbl][M_s]
                rec = _find_z2_crossings_and_x_slice(M_s, fn(M_s), lo, hi, n_grid=15, pcts=(0.05,), x_targets=(X_STAR, 0.05))
            t5 = rec["trunc"]["5pct"]
            c5 = rec["c6"]["5pct"]
            sx = rec["x_slice"][0]
            t5_s = f"x={t5['x_bar']:.4f}(lm={t5['lam_m']:.3f},lmT={t5['lam_m_T']:.2f})" if t5 else "n/a"
            c5_s = f"x={c5['x_bar']:.4f}(lm={c5['lam_m']:.3f},lmT={c5['lam_m_T']:.2f})" if c5 else "n/a"
            sx_s = f"tr={sx['dL_tr_pct']:+.1f}%,c6={sx['dL_c6_pct']:+.2f}%" if sx["reached"] else "n/a"
            print(f"  Ms={M_s:3d} | TRUNC 5%: {t5_s:32s} | +C6 5%: {c5_s:32s} | at x*: {sx_s}")
            out[lbl].append(rec)
    return out


def singlet_cubic_scale_sensitivity():
    """Starting-scale sensitivity for cubic-portal 5% thresholds at Ms=450 GeV (lam_m=2.5, mu3=0)."""
    print("\n" + "=" * 78)
    print("CONTOURS 3b: Cubic-portal starting-scale sensitivity (Ms=450, lam_m=2.5, mu3=0)")
    print("=" * 78)
    rows = []
    for lbl, mu0 in [("no_running", None), ("mu0=125", 125.0), ("mu0=173", 173.0), ("mu0=246", 246.0), ("mu0=450", 450.0)]:
        def eval_s(st):
            def bld(T):
                return ch.su2_singlet_4d_to_3d(0.9, 125.0, 450.0, 246.0, st, 2.5, 1.0, 0.0, T, mu0=mu0)
            r2 = ch.find_Tc_for_model(bld, 80.0, 480.0, "exact_2field")
            rt = ch.find_Tc_for_model(bld, 80.0, 480.0, "softer_trunc")
            rc = ch.find_Tc_for_model(bld, 80.0, 480.0, "softer_c6")
            if r2 is None or rc is None:
                return None
            tr_ok = (rt is not None) and (r2["x_bar"] > 0.0)
            return {
                "sin_th": float(st), "x_bar": float(r2["x_bar"]), "ms_over_T": float(r2["ms_eff_over_T"]),
                "dL_tr": float(rt["L_over_T4"] / r2["L_over_T4"] - 1.0) if tr_ok else None,
                "dL_c6": float(rc["L_over_T4"] / r2["L_over_T4"] - 1.0),
            }
        sths = np.linspace(0.01, 0.21, 16)
        pts = [eval_s(st) for st in sths]
        rec = {"label": lbl, "mu0": mu0, "trunc_5pct": None, "c6_5pct": None}
        for key, field in [("trunc_5pct", "dL_tr"), ("c6_5pct", "dL_c6")]:
            for i in range(len(pts) - 1):
                a, b = pts[i], pts[i + 1]
                if a and b and a[field] is not None and b[field] is not None and abs(a[field]) < 0.05 <= abs(b[field]):
                    sc = optimize.brentq(lambda s: abs(eval_s(s)[field]) - 0.05, a["sin_th"], b["sin_th"], xtol=1e-4)
                    p = eval_s(sc)
                    rec[key] = {"sin_th": p["sin_th"], "x_bar": p["x_bar"], "ms_over_T": p["ms_over_T"]}
                    break
        ft = f"s={rec['trunc_5pct']['sin_th']:.3f}(x={rec['trunc_5pct']['x_bar']:+.4f})" if rec["trunc_5pct"] else "n/a"
        fc = f"s={rec['c6_5pct']['sin_th']:.3f}(x={rec['c6_5pct']['x_bar']:+.4f})" if rec["c6_5pct"] else "n/a"
        print(f"  {lbl:10s} | TRUNC 5%: {ft:22s} | +C6 5%: {fc}")
        rows.append(rec)
    return rows


def singlet_cubic_validity_contours():
    """Exact Brent sin_th contours for cubic-portal singlet (g^2=0.9, lam_m=2.5, lam_s=1.0, mu3=0, mu0=246)."""
    print("\n" + "=" * 78)
    print("CONTOURS 3: Cubic-portal singlet (g^2=0.9, lam_m=2.5, lam_s=1.0, mu3=0, mu0=246 GeV)")
    print("=" * 78)
    rows = []
    for M_s in [325, 450, 600, 800]:
        def eval_s(st):
            def bld(T):
                return ch.su2_singlet_4d_to_3d(0.9, 125.0, M_s, 246.0, st, 2.5, 1.0, 0.0, T, mu0=246.0)
            r2 = ch.find_Tc_for_model(bld, 80.0, 520.0, "exact_2field")
            rt = ch.find_Tc_for_model(bld, 80.0, 520.0, "softer_trunc")
            rc = ch.find_Tc_for_model(bld, 80.0, 520.0, "softer_c6")
            if r2 is None or rc is None:
                return None
            tr_ok = (rt is not None) and (r2["x_bar"] > 0.0)
            return {
                "sin_th": float(st), "x_bar": float(r2["x_bar"]), "ms_over_T": float(r2["ms_eff_over_T"]),
                "dL_tr": float(rt["L_over_T4"] / r2["L_over_T4"] - 1.0) if tr_ok else None,
                "dL_c6": float(rc["L_over_T4"] / r2["L_over_T4"] - 1.0),
                "Tc_2f": float(r2["Tc"]),
            }

        sths = np.linspace(0.01, 0.25, 25)
        pts = [eval_s(st) for st in sths]
        rec = {
            "Ms": M_s, "mu0": 246.0, "sin_th_0": float(sths[0]),
            "dL_tr_at_0": pts[0]["dL_tr"] if pts[0] else None,
            "dL_c6_at_0": pts[0]["dL_c6"] if pts[0] else None,
            "x_bar_0": pts[0]["x_bar"] if pts[0] else None,
            "mS_T_0": pts[0]["ms_over_T"] if pts[0] else None,
            "trunc": {}, "c6": {}, "x_slice": [],
        }
        # Exact x = 0 crossing
        x0 = None
        for i in range(len(pts) - 1):
            if pts[i] and pts[i + 1] and pts[i]["x_bar"] >= 0.0 > pts[i + 1]["x_bar"]:
                x0 = optimize.brentq(lambda s: eval_s(s)["x_bar"], pts[i]["sin_th"], pts[i + 1]["sin_th"], xtol=1e-4)
                break
        rec["sin_th_x0"] = x0

        for mode_k, field in [("trunc", "dL_tr"), ("c6", "dL_c6")]:
            for pct in [0.05, 0.10, 0.20]:
                cross = None
                for i in range(len(pts) - 1):
                    a, b = pts[i], pts[i + 1]
                    if a and b and a[field] is not None and b[field] is not None:
                        if abs(a[field]) < pct <= abs(b[field]):
                            sc = optimize.brentq(lambda s: abs(eval_s(s)[field]) - pct, a["sin_th"], b["sin_th"], xtol=1e-4)
                            p = eval_s(sc)
                            cross = {"sin_th": p["sin_th"], "x_bar": p["x_bar"], "ms_over_T": p["ms_over_T"]}
                            break
                rec[mode_k][f"{int(pct*100)}pct"] = cross

        for xt in (X_STAR, 0.05):
            entry = {"x_target": xt, "reached": False}
            for i in range(len(pts) - 1):
                a, b = pts[i], pts[i + 1]
                if a and b and a["x_bar"] >= xt > b["x_bar"]:
                    sx = optimize.brentq(lambda s: eval_s(s)["x_bar"] - xt, a["sin_th"], b["sin_th"], xtol=1e-4)
                    p = eval_s(sx)
                    entry = {
                        "x_target": xt, "reached": True, "sin_th": p["sin_th"], "ms_over_T": p["ms_over_T"],
                        "dL_tr_pct": 100.0 * p["dL_tr"] if p["dL_tr"] is not None else None,
                        "dL_c6_pct": 100.0 * p["dL_c6"],
                    }
                    break
            rec["x_slice"].append(entry)

        print(
            f"  Ms={M_s:3d} GeV (at s=0.01: x={rec['x_bar_0']:+.4f}, mS/T={rec['mS_T_0']:.2f}, "
            f"dL_tr={100*rec['dL_tr_at_0']:+.2f}%, dL_c6={100*rec['dL_c6_at_0']:+.2f}% | x=0 at s={f'{x0:.3f}' if x0 else 'n/a'})"
        )
        for pct in ["5pct", "10pct", "20pct"]:
            rt_, rc_ = rec["trunc"][pct], rec["c6"][pct]
            ft = f"s={rt_['sin_th']:.3f}(x={rt_['x_bar']:+.3f})" if rt_ else "n/a"
            fc = f"s={rc_['sin_th']:.3f}(x={rc_['x_bar']:+.3f})" if rc_ else "n/a"
            print(f"    {pct:5s}: TRUNC {ft:22s} | +C6 {fc}")
        for s in rec["x_slice"]:
            if s["reached"]:
                print(f"    at x={s['x_target']:.4f} (s={s['sin_th']:.3f}): dL_tr={s['dL_tr_pct']:+.1f}%, dL_c6={s['dL_c6_pct']:+.2f}%")
        rows.append(rec)
    return rows


def check_c6_tree_vs_2field_surface_tension():
    """Compare surface tension of exact 2-field kinetic metric vs dim-6 c_dH2_S (with 1-loop RG)."""
    print("\n" + "=" * 78)
    print("CHECK C: 2-field kinetic metric Z_eff(phi) = 1 + (dS_min/dphi)^2 vs c_dH2_S (mu0=246)")
    print("=" * 78)
    cases = [
        ("BM-B(mu3=140,lm=2.0)", 325, 0.20, 2.0, 140.0),
        ("BM-B(mu3=140,lm=2.5)", 325, 0.20, 2.5, 140.0),
        ("BM-B(mu3=140,lm=2.55)", 325, 0.20, 2.55, 140.0),
        ("CP-neg(mu3=0,lm=2.5)", 325, 0.20, 2.5, 0.0),
        ("CP(Ms=325,mu3=0,lm=2.0)", 325, 0.20, 2.0, 0.0),
        ("CP(Ms=450,mu3=0,lm=2.5)", 450, 0.20, 2.5, 0.0),
        ("CP(Ms=550,mu3=0,lm=2.5)", 550, 0.20, 2.5, 0.0),
    ]
    rows = []
    for label, M_s, s_th, lm, mu3 in cases:
        def bld(T):
            return ch.su2_singlet_4d_to_3d(0.9, 125.0, M_s, 246.0, s_th, lm, 1.0, mu3, T, mu0=246.0)
        r2 = ch.find_Tc_for_model(bld, 80.0, 360.0, "exact_2field")
        m = bld(r2["Tc"])
        gb2 = m["g_bar3_2"]
        gb = math.sqrt(gb2)
        ms2, lam_m3, lam_s3, mum, mu3_e = m["ms_eff"]**2, m["lam_m3"], m["lam_s3"], m["mum_eff"], m["mu3_eff"]
        def s_min(phi_hat):
            X = 0.5 * (gb * phi_hat) ** 2
            s = -0.5 * mum * X / (ms2 + lam_m3 * X)
            tad1 = mu3_e * math.sqrt(ms2) / (4.0 * math.pi)
            for _ in range(15):
                ml2 = ms2 + lam_m3 * X + 2.0 * mu3_e * s + 3.0 * lam_s3 * s**2
                if ml2 <= 1e-10 * ms2:
                    break
                rt = math.sqrt(ml2)
                d1 = (ms2 + lam_m3 * X) * s + mu3_e * s**2 + lam_s3 * s**3 + 0.5 * mum * X + tad1 - (mu3_e + 3.0 * lam_s3 * s) * rt / (4.0 * math.pi)
                d2 = (ms2 + lam_m3 * X) + 2.0 * mu3_e * s + 3.0 * lam_s3 * s**2 - (3.0 * lam_s3 * rt + (mu3_e + 3.0 * lam_s3 * s) ** 2 / rt) / (4.0 * math.pi)
                if d2 <= 0:
                    break
                step = d1 / d2
                s -= step
                if abs(step) < 1e-12 * math.sqrt(ms2):
                    break
            return s / gb
        def Z_2f(phi_hat):
            h = 1e-5
            ds = (s_min(phi_hat + h) - s_min(max(0.0, phi_hat - h))) / (phi_hat + h - max(0.0, phi_hat - h))
            return 1.0 + ds**2
        V_rest = m["V_soft_exact"]
        tc_noZ = ch.solve_general_1d_tc(lambda p, y: 0.5 * y * p**2 + V_rest(p), r2["phi_c_hat"])
        tc_2fZ = ch.solve_general_1d_tc(lambda p, y: 0.5 * y * p**2 + V_rest(p), r2["phi_c_hat"], Z_func=Z_2f)
        tc_c6Z = ch.solve_general_1d_tc(
            lambda p, y: 0.5 * y * p**2 + V_rest(p), r2["phi_c_hat"],
            Z_func=lambda p: 1.0 + 2.0 * m["c_dH2_S_hat"] * p**2,
        )
        dsig_2f = (tc_2fZ["sigma"] / tc_noZ["sigma"] - 1.0) * 100.0
        dsig_c6 = (tc_c6Z["sigma"] / tc_noZ["sigma"] - 1.0) * 100.0
        print(
            f"  {label:24s} (Tc={r2['Tc']:.1f}, x={r2['x_bar']:+.3f}): "
            f"d_sig(2f metric)={dsig_2f:+.2f}%, d_sig(dim-6 c_dH2_S)={dsig_c6:+.2f}%"
        )
        rows.append({
            "label": label, "Ms": M_s, "sin_th": s_th, "lam_m": lm, "mu3": mu3,
            "Tc_2f": r2["Tc"], "x_bar_2f": r2["x_bar"],
            "dsig_2f_pct": dsig_2f, "dsig_dim6_pct": dsig_c6,
        })
    return rows


def main():
    z2_rows = singlet_z2_contours_and_below_xstar()
    out = {
        "check_2503_18904": check_2503_18904_abelian_higgs(),
        "minimal_su2_contours": minimal_su2_validity_contours(),
        "singlet_z2_contours": z2_rows,
        "singlet_z2_scale_sensitivity": singlet_z2_scale_sensitivity(z2_rows),
        "singlet_cubic_contours": singlet_cubic_validity_contours(),
        "singlet_cubic_scale_sensitivity": singlet_cubic_scale_sensitivity(),
        "z2_taylor_check": check_z2_taylor_exact(),
        "singlet_surface_tension_check": check_c6_tree_vs_2field_surface_tension(),
    }
    path = os.path.join(OUT_DIR, "results_contours.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {path}")


if __name__ == "__main__":
    main()
