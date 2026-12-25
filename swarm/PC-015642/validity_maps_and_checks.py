"""Dense 1%/5%/10% EFT validity contours, independent checks, and 2503.18904 benchmark.

Complements verify_matching.py and compute_hdo_shifts.py for PC-015642.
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


def check_2503_18904_abelian_higgs():
    """Verify exact reproduction of 2503.18904 Abelian Higgs O(5%) shift (g_0 = 1)."""
    print("=" * 78)
    print("CHECK A: Exact Abelian-Higgs proxy benchmark vs 2503.18904 (g_0 = 1)")
    print("=" * 78)
    g2 = 1.0
    mD = math.sqrt(g2 / 3.0)  # U(1) scalar QED (Y=1): m_D^2 = g^2 T^2 / 3
    yD = 1.0 / (3.0 * g2)
    c6_B0 = math.sqrt(3.0) * (g2**1.5) / (8.0 * math.pi)  # 2503.18904 eq:super soft beta
    # Verify from -1/(12 pi) (mD^2 + g^2 phi^2)^(3/2) -> +1/12pi * 3/8 * (-1/3)?
    # Check: (1+u)^(3/2) = 1 + 3/2 u + 3/8 u^2 - 1/16 u^3 -> -1/(12 pi) * (-1/16) = +1/(192 pi)
    # u = g^2 phi^2 / mD^2 => +1/(192 pi) * g^6 / mD^3 phi^6 = 1/8 * c6 * phi^6 => c6 = g^6 / (24 pi mD^3)
    c6_check = (g2**3) / (24.0 * math.pi * mD**3)
    assert abs(c6_B0 - c6_check) < 1e-15
    print(f"Verified 2503.18904 eq.(super soft beta): c6_B0 = {c6_B0:.6f} (g0=1, yD={yD:.4f})")
    rows = []
    for x in [0.08, 0.10, 0.15, 0.20, 0.25, 0.30]:
        lam = x * g2
        c6_hard = (ch.ZETA3 / (32.0 * math.pi**4)) * (
            g2**3 - 1.2 * g2**2 * lam + 5.0 * g2 * lam**2 + (20.0 / 3.0) * lam**3
        )
        c6_tot = c6_hard + c6_B0 * (1.0 - x)  # eq:super soft beta leading (1 - x_LO)
        s0 = ch.solve_cubic_sextic_tc(x, 0.0, ch.E_U1)
        s1 = ch.solve_cubic_sextic_tc(x, c6_tot, ch.E_U1)
        # Also full soft U(1): -1/(12 pi) [2 phi^3 + (yD + phi^2)^(3/2)]
        dx_B0 = -1.0 / (8.0 * math.pi * math.sqrt(yD))  # -1/(12pi)*3/8 = -1/(32pi) = 1/4 * dx_B0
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
    """Verify exact Z2-symmetric singlet Taylor expansion vs exact_2field (tad1=0 identically)."""
    print("\n" + "=" * 78)
    print("CHECK B: Z2 singlet exact Taylor match (|v2f - v_c8| / (c8*phi^8/16) -> 1.000)")
    print("=" * 78)
    m = ch.su2_singlet_4d_to_3d(0.5, 125.0, 350.0, 246.0, 0.0, 2.5, 1.0, 0.0, 250.0)
    assert abs(m["mum_eff"]) < 1e-12 and abs(m["mu3_eff"]) < 1e-12
    yt = m["mphi_eff2"] / m["g_bar3_2"] ** 2
    yDt = m["mD"] ** 2 / m["g_bar3_2"] ** 2
    h3rt = m["h3"] / m["g_bar3_2"]
    c8_S = m["c8_S1_hat"]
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
        print(f"  phi={p:.2f}: diff={diff:+.6e}, c8_S*phi^8/16={pred:+.6e}, ratio={diff/pred:.6f}")


def minimal_su2_validity_contours():
    """Find exact x values where |dR| = 1%, 5%, 10% for minimal SU(2)+Higgs."""
    print("\n" + "=" * 78)
    print("CONTOURS 1: Minimal SU(2)+Higgs validity thresholds x_{1%,5%,10%}")
    print("=" * 78)
    out = {}
    for label, g2, nf in [("SM_like_g2=0.42", 0.42, 3), ("BM-A_g2=0.50", 0.50, 0), ("BM-B_g2=0.90", 0.90, 0)]:
        a0 = ch.soft_A0_c6_c8(g2, 0.0, nf)
        out[label] = {}
        for kind in ["hard_c6", "hard_H2W2", "c6_A0", "full_soft"]:
            ths = {}
            for pct in [0.01, 0.05, 0.10]:
                def f(x):
                    hd = ch.hard_dim6_su2(g2, x * g2)
                    b = ch.solve_cubic_sextic_tc(x, 0.0, ch.E_SU2)
                    if kind == "hard_c6":
                        s = ch.solve_cubic_sextic_tc(x, hd["c6_3"], ch.E_SU2)
                    elif kind == "hard_H2W2":
                        s = ch.solve_general_1d_tc(
                            lambda p, y: ch.su2_veff_2loop_with_c6(p, y, x, 0.0, a_H2W2=hd["a_H2W2_hat"]),
                            b["phi_c"],
                        )
                    elif kind == "c6_A0":
                        s = ch.solve_cubic_sextic_tc(x, a0["c6_A0"], ch.E_SU2)
                    elif kind == "full_soft":
                        xs = x - a0["dx_A0"]
                        s = ch.solve_general_1d_tc(
                            lambda p, y: ch.su2_veff_2loop_with_c6(p, y, xs, hd["c6_3"], yD=a0["yD"], h3_ratio=a0["h3r"]),
                            ch.solve_cubic_sextic_tc(x, a0["c6_A0"] + hd["c6_3"], ch.E_SU2)["phi_c"],
                        )
                    return ((s["phi_c"] / b["phi_c"]) ** 2 - 1.0) + pct  # negative shift
                if f(0.001) * f(0.15) < 0:
                    ths[f"{int(pct*100)}pct"] = optimize.brentq(f, 0.001, 0.15, xtol=1e-6)
                else:
                    ths[f"{int(pct*100)}pct"] = None
            out[label][kind] = ths
            print(
                f"  {label:16s} | {kind:10s}: x_1%={ths['1pct'] or 0:.4f}, "
                f"x_5%={ths['5pct'] or 0:.4f}, x_10%={ths['10pct'] or 0:.4f}"
            )
    return out


def singlet_z2_validity_contours():
    """Find exact lam_m (and x_bar, mS/T) for 1%, 5%, 10% |dL/L_2f| in Z2 singlet."""
    print("\n" + "=" * 78)
    print("CONTOURS 2: Z2 singlet (g^2=0.5, M_phi=125, v0=246): |dL / L_2f| = 1%, 5%, 10%")
    print("=" * 78)
    rows = []
    for M_s in [220, 280, 350, 450, 600]:
        def eval_pt(lm, mode):
            def bld(T):
                return ch.su2_singlet_4d_to_3d(0.5, 125.0, M_s, 246.0, 0.0, lm, 1.0, 0.0, T)
            r2 = ch.find_Tc_for_model(bld, 60.0, 320.0, "exact_2field")
            rm = ch.find_Tc_for_model(bld, 60.0, 320.0, mode)
            if r2 is None or rm is None:
                return None, None, None
            return abs(rm["L_over_T4"] / r2["L_over_T4"] - 1.0), r2["x_bar"], r2["ms_eff_over_T"]

        # Coarse scan on lam_m
        lms = np.linspace(1.2, 4.0, 29)
        tr_d, c6_d, xbs, msts = [], [], [], []
        for lm in lms:
            d_tr, xb, mst = eval_pt(lm, "softer_trunc")
            d_c6, _, _ = eval_pt(lm, "softer_c6")
            tr_d.append(d_tr)
            c6_d.append(d_c6)
            xbs.append(xb)
            msts.append(mst)

        rec = {"Ms": M_s, "trunc": {}, "c6": {}}
        for mode_k, arr in [("trunc", tr_d), ("c6", c6_d)]:
            for pct in [0.01, 0.05, 0.10]:
                # Find first crossing where arr >= pct
                cross = None
                for i in range(len(lms) - 1):
                    if arr[i] is not None and arr[i + 1] is not None and arr[i] < pct <= arr[i + 1]:
                        frac = (pct - arr[i]) / (arr[i + 1] - arr[i])
                        lm_c = float(lms[i] + frac * (lms[i + 1] - lms[i]))
                        xb_c = float(xbs[i] + frac * (xbs[i + 1] - xbs[i]))
                        ms_c = float(msts[i] + frac * (msts[i + 1] - msts[i]))
                        cross = {"lam_m": lm_c, "x_bar": xb_c, "ms_over_T": ms_c}
                        break
                rec[mode_k][f"{int(pct*100)}pct"] = cross
        def fmt(d):
            return f"lm={d['lam_m']:.2f} (x={d['x_bar']:+.3f}, mS/T={d['ms_over_T']:.2f})" if d else ">4.00"
        print(f"  Ms={M_s:3d} GeV | TRUNC 1%: {fmt(rec['trunc']['1pct'])} | 5%: {fmt(rec['trunc']['5pct'])} | 10%: {fmt(rec['trunc']['10pct'])}")
        print(f"             |  +C6  1%: {fmt(rec['c6']['1pct'])} | 5%: {fmt(rec['c6']['5pct'])} | 10%: {fmt(rec['c6']['10pct'])}")
        rows.append(rec)
    return rows


def singlet_cubic_validity_contours():
    """Find exact sin_th (and x_bar, mS/T) for 1%, 5%, 10% |dL/L_2f| in cubic-portal singlet."""
    print("\n" + "=" * 78)
    print("CONTOURS 3: Cubic-portal singlet (g^2=0.9, lam_m=2.5, lam_s=1.0, mu3=0): |dL/L_2f|")
    print("=" * 78)
    rows = []
    for M_s in [325, 450, 600, 800]:
        sths = np.linspace(0.01, 0.22, 22)
        tr_d, c6_d, xbs, msts = [], [], [], []
        for st in sths:
            def bld(T, _st=st):
                return ch.su2_singlet_4d_to_3d(0.9, 125.0, M_s, 246.0, _st, 2.5, 1.0, 0.0, T)
            r2 = ch.find_Tc_for_model(bld, 80.0, 420.0, "exact_2field")
            rt = ch.find_Tc_for_model(bld, 80.0, 420.0, "softer_trunc")
            rc = ch.find_Tc_for_model(bld, 80.0, 420.0, "softer_c6")
            tr_d.append(abs(rt["L_over_T4"] / r2["L_over_T4"] - 1.0) if (r2 and rt) else None)
            c6_d.append(abs(rc["L_over_T4"] / r2["L_over_T4"] - 1.0) if (r2 and rc) else None)
            xbs.append(r2["x_bar"] if r2 else None)
            msts.append(r2["ms_eff_over_T"] if r2 else None)
        rec = {"Ms": M_s, "sin_th_0": float(sths[0]), "dL_tr_at_0": tr_d[0], "dL_c6_at_0": c6_d[0], "x_bar_0": xbs[0], "mS_T_0": msts[0], "trunc": {}, "c6": {}}
        # Record where x_bar crosses 0
        x0 = None
        for i in range(len(sths) - 1):
            if xbs[i] is not None and xbs[i + 1] is not None and xbs[i] >= 0 > xbs[i + 1]:
                frac = xbs[i] / (xbs[i] - xbs[i + 1])
                x0 = float(sths[i] + frac * (sths[i + 1] - sths[i]))
                break
        rec["sin_th_x0"] = x0
        for mode_k, arr in [("trunc", tr_d), ("c6", c6_d)]:
            for pct in [0.05, 0.10, 0.20]:
                cross = None
                for i in range(len(sths) - 1):
                    if arr[i] is not None and arr[i + 1] is not None and arr[i] < pct <= arr[i + 1]:
                        frac = (pct - arr[i]) / (arr[i + 1] - arr[i])
                        cross = {
                            "sin_th": float(sths[i] + frac * (sths[i + 1] - sths[i])),
                            "x_bar": float(xbs[i] + frac * (xbs[i + 1] - xbs[i])),
                            "ms_over_T": float(msts[i] + frac * (msts[i + 1] - msts[i])),
                        }
                        break
                rec[mode_k][f"{int(pct*100)}pct"] = cross
        print(
            f"  Ms={M_s:3d} GeV (at s_th=0.01: x={xbs[0]:+.3f}, mS/T={msts[0]:.2f}, dL_tr={100*tr_d[0]:.1f}%, dL_c6={100*c6_d[0]:.1f}% | x=0 at s_th={x0})"
        )
        for pct in ["5pct", "10pct", "20pct"]:
            rt_, rc_ = rec["trunc"][pct], rec["c6"][pct]
            ft = f"s={rt_['sin_th']:.3f}(x={rt_['x_bar']:+.3f})" if rt_ else "n/a"
            fc = f"s={rc_['sin_th']:.3f}(x={rc_['x_bar']:+.3f})" if rc_ else "n/a"
            print(f"    {pct:5s}: TRUNC {ft:22s} | +C6 {fc}")
        rows.append(rec)
    return rows


def check_c6_tree_vs_2field_surface_tension():
    """Compare surface tension of exact 2-field path (geodesic along S_min(phi)) vs
    1-field c6 and 1-field c6 + c_dH2_S derivative operator!
    """
    print("\n" + "=" * 78)
    print("CHECK C: 2-field kinetic metric Z_eff(phi) = 1 + (dS_min/dphi)^2 vs c_dH2_S")
    print("=" * 78)
    for M_s, s_th, lm in [(325, 0.20, 2.5), (325, 0.20, 2.0), (450, 0.20, 2.5), (550, 0.20, 2.5)]:
        def bld(T):
            return ch.su2_singlet_4d_to_3d(0.9, 125.0, M_s, 246.0, s_th, lm, 1.0, 0.0, T)
        r2 = ch.find_Tc_for_model(bld, 80.0, 320.0, "exact_2field")
        m = bld(r2["Tc"])
        gb2 = m["g_bar3_2"]
        gb = math.sqrt(gb2)
        y_soft = m["mphi_eff2"] / gb2**2
        ms2, lam_m3, lam_s3, mum, mu3 = m["ms_eff"]**2, m["lam_m3"], m["lam_s3"], m["mum_eff"], m["mu3_eff"]
        def s_min(phi_hat):
            X = 0.5 * (gb * phi_hat) ** 2
            s = -0.5 * mum * X / (ms2 + lam_m3 * X)
            tad1 = mu3 * math.sqrt(ms2) / (4.0 * math.pi)
            for _ in range(15):
                ml2 = ms2 + lam_m3 * X + 2.0 * mu3 * s + 3.0 * lam_s3 * s**2
                if ml2 <= 1e-10 * ms2:
                    break
                rt = math.sqrt(ml2)
                d1 = (ms2 + lam_m3 * X) * s + mu3 * s**2 + lam_s3 * s**3 + 0.5 * mum * X + tad1 - (mu3 + 3.0 * lam_s3 * s) * rt / (4.0 * math.pi)
                d2 = (ms2 + lam_m3 * X) + 2.0 * mu3 * s + 3.0 * lam_s3 * s**2 - (3.0 * lam_s3 * rt + (mu3 + 3.0 * lam_s3 * s) ** 2 / rt) / (4.0 * math.pi)
                if d2 <= 0:
                    break
                step = d1 / d2
                s -= step
                if abs(step) < 1e-12 * math.sqrt(ms2):
                    break
            return s / gb  # dimensionless s_hat
        def Z_2f(phi_hat):
            h = 1e-5
            ds = (s_min(phi_hat + h) - s_min(max(0.0, phi_hat - h))) / (phi_hat + h - max(0.0, phi_hat - h))
            return 1.0 + ds**2
        V_rest = m["V_soft_exact"]
        tc_noZ = ch.solve_general_1d_tc(lambda p, y: 0.5 * y * p**2 + V_rest(p), r2["phi_c_hat"])
        tc_2fZ = ch.solve_general_1d_tc(lambda p, y: 0.5 * y * p**2 + V_rest(p), r2["phi_c_hat"], Z_func=Z_2f)
        tc_c6Z = ch.solve_general_1d_tc(
            lambda p, y: 0.5 * y * p**2 + V_rest(p), r2["phi_c_hat"],
            Z_func=lambda p: 1.0 + 2.0 * m["c_dH2_S_hat"] * p**2
        )
        print(
            f"  Ms={M_s} s_th={s_th} lm={lm} (Tc={r2['Tc']:.1f}): "
            f"d_sig(2f metric)={(tc_2fZ['sigma']/tc_noZ['sigma']-1)*100:+.2f}%, "
            f"d_sig(dim-6 c_dH2_S)={(tc_c6Z['sigma']/tc_noZ['sigma']-1)*100:+.2f}%"
        )


def main():
    out = {
        "check_2503_18904": check_2503_18904_abelian_higgs(),
        "minimal_su2_contours": minimal_su2_validity_contours(),
        "singlet_z2_contours": singlet_z2_validity_contours(),
        "singlet_cubic_contours": singlet_cubic_validity_contours(),
    }
    check_z2_taylor_exact()
    check_c6_tree_vs_2field_surface_tension()
    path = os.path.join(OUT_DIR, "results_contours.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {path}")


if __name__ == "__main__":
    main()
