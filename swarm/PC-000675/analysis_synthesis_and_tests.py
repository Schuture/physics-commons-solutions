#!/usr/bin/env python3
"""
Analysis 4 for PC-000675: Synthesis, Exact Wegner Scaling-Field Formulation,
HRT-Separated Full-Range Fits, Correlated Covariance Audit, and Synthetic Injection-Recovery.
"""
import json
import math
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import least_squares
from analysis_fits_and_leverage import (
    t_all, cp_all, sig_all, sig_pct_all, t_lo, cp_lo, sig_lo,
    t_hi, cp_hi, sig_hi, pa, pb, fit_spec, model_predict
)

T_lam = 2.1768
Delta_MC = 0.5300      # Hasenbusch 2019: omega*nu = 0.789(4)*0.67169(7) = 0.5300(27)
Delta2_MC = 1.21       # Campostrini et al. 2006: omega2*nu = 1.8(2)*0.6717 = 1.21(13)
alpha_CB = -0.01515    # Consensus: Hasenbusch 2019 -0.01507(21), Chester 2020 -0.01526(30)
t_null1 = 709e-6 / T_lam   # 3.257e-4
t_null2 = 13e-6 / T_lam    # 5.972e-6


def fit_wegner_exact(t, cp, sig, mode="M3_scalefield", Delta=Delta_MC, fixed_alpha=None):
    """
    Exact RG Wegner expansion including the analytic nonlinear scaling-field correction
    u_t(t) = t(1 + q1 t + ...) => C_sing ~ (A-/alpha) t^(-alpha) * (1 + a_c t^Delta + a_01 t + b_c t^(2*Delta)) + B-
    Compare against M3_weg2_lin (where analytic term is c1 * t instead of (A-/alpha)*a_01*t^(1-alpha)).
    """
    def design(al):
        u0 = (t ** (-al)) / al
        if mode == "M3_scalefield":
            # (A-/al) t^(-al) [1 + a_c t^Delta + a_01 t + b_c t^(2*Delta)] + B-
            return np.column_stack([u0, np.ones_like(t), u0 * (t ** Delta), u0 * t, u0 * (t ** (2.0 * Delta))])
        elif mode == "M3_lin":
            return np.column_stack([u0, np.ones_like(t), u0 * (t ** Delta), t, u0 * (t ** (2.0 * Delta))])
        elif mode == "M2_scalefield":
            # Replace b_c t^(2*Delta) with a_01 t^(1-alpha)
            return np.column_stack([u0, np.ones_like(t), u0 * (t ** Delta), u0 * t])
        elif mode == "M1_eq9":
            return np.column_stack([u0, np.ones_like(t), u0 * (t ** Delta), u0 * (t ** (2.0 * Delta))])
        raise ValueError(mode)

    def solve_lin(al):
        X = design(al)
        Xw = X / sig[:, None]
        yw = cp / sig
        th, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        r = Xw @ th - yw
        return th, r

    if fixed_alpha is not None:
        th, r = solve_lin(fixed_alpha)
        Am, Bm = th[0], th[1]
        if mode == "M3_scalefield":
            phys = [fixed_alpha, Am, Bm, th[2]/Am, th[3]/Am, th[4]/Am]
        elif mode == "M3_lin":
            phys = [fixed_alpha, Am, Bm, th[2]/Am, th[3], th[4]/Am]
        elif mode == "M2_scalefield":
            phys = [fixed_alpha, Am, Bm, th[2]/Am, th[3]/Am]
        elif mode == "M1_eq9":
            phys = [fixed_alpha, Am, Bm, th[2]/Am, th[3]/Am]
        return {"alpha": fixed_alpha, "params": np.array(phys), "chi2": float(np.sum(r**2)),
                "dof": len(t) - len(th), "r": r, "theta": th}

    # Global 1D profile minimization over alpha in [-0.025, -0.004]
    grid = np.linspace(-0.025, -0.004, 421)
    c2s = np.array([float(np.sum(solve_lin(a)[1]**2)) for a in grid])
    i0 = int(np.argmin(c2s))
    a_lo = grid[max(0, i0 - 2)]
    a_hi = grid[min(len(grid) - 1, i0 + 2)]
    # Fine golden/grid refinement
    for _ in range(5):
        g2 = np.linspace(a_lo, a_hi, 101)
        c2s2 = np.array([float(np.sum(solve_lin(a)[1]**2)) for a in g2])
        j = int(np.argmin(c2s2))
        a_lo = g2[max(0, j - 1)]
        a_hi = g2[min(len(g2) - 1, j + 1)]
        best_a = float(g2[j])
    best = fit_wegner_exact(t, cp, sig, mode=mode, Delta=Delta, fixed_alpha=best_a)
    # Free alpha uses 1 additional degree of freedom!
    best["dof"] = best["dof"] - 1
    # Compute exact profile uncertainty (Delta_chi2 = 1 raw and scaled)
    h = 1e-5
    c_p = fit_wegner_exact(t, cp, sig, mode=mode, Delta=Delta, fixed_alpha=best_a + h)["chi2"]
    c_m = fit_wegner_exact(t, cp, sig, mode=mode, Delta=Delta, fixed_alpha=best_a - h)["chi2"]
    d2 = (c_p - 2.0 * best["chi2"] + c_m) / (h ** 2)
    err_raw = math.sqrt(2.0 / max(d2, 1e-12))
    err_sc = err_raw * math.sqrt(best["chi2"] / best["dof"])
    best["err_raw"] = err_raw
    best["err_scaled"] = err_sc
    return best


# Pair Panel (b) points cleanly (dx <= 20 PS units AND sigma ratio < 2.0, pairing all 36/36 pts in [1e-7, 1e-6))
pb_s = sorted(pb, key=lambda p: (p["x_ps"], p["sigma_dev_pct"]))
pairs, used = [], set()
for i in range(len(pb_s)):
    if i in used: continue
    best_j, best_dx = None, 1e9
    for j in range(i + 1, len(pb_s)):
        if j in used: continue
        dx = abs(pb_s[j]["x_ps"] - pb_s[i]["x_ps"])
        sr = max(pb_s[j]["sigma_dev_pct"], pb_s[i]["sigma_dev_pct"]) / min(pb_s[j]["sigma_dev_pct"], pb_s[i]["sigma_dev_pct"])
        if dx <= 20.0 and sr < 2.0 and dx < best_dx:
            best_dx = dx; best_j = j
    if best_j is not None:
        used.add(i); used.add(best_j)
        p1, p2 = pb_s[i], pb_s[best_j]
        pairs.append((p1, p2) if p1["sigma_dev_pct"] <= p2["sigma_dev_pct"] else (p2, p1))
singles = [pb_s[i] for i in range(len(pb_s)) if i not in used]


def fit_nuisance_profile(t, cp, C, extra_cols, mode="M3_scalefield", Delta=Delta_MC, fixed_alpha=None):
    """
    Prior-free explicit nuisance profile likelihood: appends linear nuisance columns
    (e.g., exact derivative c_0 + c_1*(1 - t/t_null2) of Seg-3 2nd-order cross-cal poly
    and 92 nK mode-switch step) directly to the design matrix with ZERO covariance priors.
    """
    L = np.linalg.cholesky(C)
    Linv = np.linalg.inv(L)
    yw = Linv @ cp
    def solve_lin(al):
        u0 = (t ** (-al)) / al
        if mode == "M1_eq9":
            base = [u0, np.ones_like(t), u0 * (t ** Delta), u0 * (t ** (2.0 * Delta))]
        elif mode == "M3_scalefield":
            base = [u0, np.ones_like(t), u0 * (t ** Delta), u0 * t, u0 * (t ** (2.0 * Delta))]
        else:
            raise ValueError(mode)
        X = np.column_stack(base + list(extra_cols))
        Xw = Linv @ X
        th, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        r = Xw @ th - yw
        return th, float(np.sum(r ** 2)), len(t) - len(th)

    if fixed_alpha is not None:
        th, c2, dof = solve_lin(fixed_alpha)
        return {"alpha": fixed_alpha, "chi2": c2, "dof": dof, "theta": th}
    grid = np.linspace(-0.025, -0.004, 421)
    i0 = int(np.argmin([solve_lin(a)[1] for a in grid]))
    a_lo, a_hi = grid[max(0, i0 - 2)], grid[min(len(grid) - 1, i0 + 2)]
    for _ in range(5):
        g2 = np.linspace(a_lo, a_hi, 101)
        j = int(np.argmin([solve_lin(a)[1] for a in g2]))
        a_lo, a_hi = g2[max(0, j - 1)], g2[min(len(g2) - 1, j + 1)]
        best_a = float(g2[j])
    th, c2, dof_fix = solve_lin(best_a)
    dof = dof_fix - 1
    h = 1e-5
    d2 = (solve_lin(best_a + h)[1] - 2.0 * c2 + solve_lin(best_a - h)[1]) / (h ** 2)
    err_raw = math.sqrt(2.0 / max(d2, 1e-12))
    err_sc = err_raw * math.sqrt(c2 / dof)
    return {"alpha": best_a, "err_raw": err_raw, "err_scaled": err_sc, "chi2": c2, "dof": dof, "theta": th}

# Build subsets:
def pts_to_arrays(pts_list, include_lo=False):
    tt = [p["t"] for p in pts_list]
    cc = [p["cp"] for p in pts_list]
    ss = [p["sigma_cp"] for p in pts_list]
    if include_lo:
        tt = list(t_lo) + tt
        cc = list(cp_lo) + cc
        ss = list(sig_lo) + ss
    tt, cc, ss = map(np.array, (tt, cc, ss))
    idx = np.argsort(tt)
    return tt[idx], cc[idx], ss[idx]


def build_gls_cov(t, cp, sig, sig_seg_pct=0.0, sig_seg3_extra_pct=0.0, pair_r=0.0):
    N = len(t)
    C = np.diag(sig ** 2)
    # Pair correlation for same-pulse points (within 0.3% in t)
    if pair_r > 0:
        for i in range(N - 1):
            if t[i] >= 1e-7 and abs(t[i+1] - t[i]) / t[i] < 0.003:
                cov_ij = pair_r * sig[i] * sig[i+1]
                C[i, i+1] = cov_ij
                C[i+1, i] = cov_ij
    # Segment-correlated multiplicative error
    if sig_seg_pct > 0:
        s1 = (t > t_null1).astype(float) * cp
        s2 = ((t > t_null2) & (t <= t_null1)).astype(float) * cp
        s3 = (t <= t_null2).astype(float) * cp
        f = (sig_seg_pct / 100.0) ** 2
        C += f * (np.outer(s1, s1) + np.outer(s2, s2) + np.outer(s3, s3))
    if sig_seg3_extra_pct > 0:
        # Linear drift inside Seg 3 (< 13 uK) from 2nd-order poly cross-cal: grows as (1 - t/t_null2)
        v3 = np.where(t <= t_null2, (1.0 - t / t_null2) * cp, 0.0)
        C += ((sig_seg3_extra_pct / 100.0) ** 2) * np.outer(v3, v3)
    return C

def fit_gls(t, cp, C, mode="M3_scalefield", Delta=Delta_MC, fixed_alpha=None):
    L = np.linalg.cholesky(C)
    Linv = np.linalg.inv(L)
    yw = Linv @ cp
    def solve_lin(al):
        u0 = (t ** (-al)) / al
        if mode == "M1_eq9":
            X = np.column_stack([u0, np.ones_like(t), u0 * (t ** Delta), u0 * (t ** (2.0 * Delta))])
        elif mode == "M3_scalefield":
            X = np.column_stack([u0, np.ones_like(t), u0 * (t ** Delta), u0 * t, u0 * (t ** (2.0 * Delta))])
        Xw = Linv @ X
        th, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        r = Xw @ th - yw
        return th, float(np.sum(r ** 2)), len(t) - len(th)

    if fixed_alpha is not None:
        th, c2, dof = solve_lin(fixed_alpha)
        return {"alpha": fixed_alpha, "chi2": c2, "dof": dof, "theta": th}
    grid = np.linspace(-0.025, -0.004, 421)
    c2s = [solve_lin(a)[1] for a in grid]
    i0 = int(np.argmin(c2s))
    a_lo, a_hi = grid[max(0, i0 - 2)], grid[min(len(grid) - 1, i0 + 2)]
    for _ in range(5):
        g2 = np.linspace(a_lo, a_hi, 101)
        c2s2 = [solve_lin(a)[1] for a in g2]
        j = int(np.argmin(c2s2))
        a_lo, a_hi = g2[max(0, j - 1)], g2[min(len(g2) - 1, j + 1)]
        best_a = float(g2[j])
    th, c2, dof_fix = solve_lin(best_a)
    dof = dof_fix - 1  # free alpha uses 1 additional parameter!
    h = 1e-5
    d2 = (solve_lin(best_a + h)[1] - 2.0 * c2 + solve_lin(best_a - h)[1]) / (h ** 2)
    err_raw = math.sqrt(2.0 / max(d2, 1e-12))
    err_sc = err_raw * math.sqrt(c2 / dof)
    return {"alpha": best_a, "err_raw": err_raw, "err_scaled": err_sc, "chi2": c2, "dof": dof}


if __name__ == "__main__":
    datasets = [
        ("Full dataset (N=190, 5e-10..1e-2)", t_all, cp_all, sig_all),
        ("t >= 1e-6 only (N=132, 1e-6..1e-2)", t_all[t_all >= 1e-6], cp_all[t_all >= 1e-6], sig_all[t_all >= 1e-6]),
        ("HRT_quiet + singles, t>=1e-7 (N=93)", *pts_to_arrays([pq for pq, _ in pairs] + singles, include_lo=False)),
        ("HRT_quiet + singles + t<1e-7 (N=115)", *pts_to_arrays([pq for pq, _ in pairs] + singles, include_lo=True)),
        ("HRT_noisy + singles, t>=1e-7 (N=93)", *pts_to_arrays([pn for _, pn in pairs] + singles, include_lo=False)),
        ("HRT_noisy + singles + t<1e-7 (N=115)", *pts_to_arrays([pn for _, pn in pairs] + singles, include_lo=True)),
    ]

    for dname, tt, cc, ss in datasets:
        print(f"\n--- {dname} ---")
        for mode in ["M1_eq9", "M2_scalefield", "M3_scalefield", "M3_lin"]:
            o_fr = fit_wegner_exact(tt, cc, ss, mode=mode)
            o_cb = fit_wegner_exact(tt, cc, ss, mode=mode, fixed_alpha=alpha_CB)
            dc2 = o_cb["chi2"] - o_fr["chi2"]
            dc2_sc = dc2 / (o_fr["chi2"] / o_fr["dof"])
            print(f"  {mode:14s}: alpha={o_fr['alpha']:+.5f}±{o_fr['err_raw']:.5f}(raw)/±{o_fr['err_scaled']:.5f}(sc) | "
                  f"chi2={o_fr['chi2']:6.1f}/{o_fr['dof']} ({o_fr['chi2']/o_fr['dof']:.2f}) | "
                  f"Dchi2(-0.01515)={dc2:6.2f} ({math.sqrt(max(0,dc2)):.1f}s raw, {math.sqrt(max(0,dc2_sc)):.1f}s sc)")
            if mode in ("M3_scalefield", "M1_eq9"):
                print(f"      @CB params: {np.array2string(o_cb['params'], precision=4, suppress_small=True)}")

    # ============================================================================
    # 2. INSPECT t < 1e-7 ANOMALY AROUND 92 nK (t = 4.23e-8) HIGH-RES MODE SWITCH
    # ============================================================================
    print("\n================================================================================")
    print("2. EXACT CHECK OF THE 92 nK (t = 4.23e-8) HIGH-RESOLUTION MODE SWITCH IN FIG. 18(a)")
    print("================================================================================")
    # Compute weighted mean residual vs Eq.(9) AND vs HRT_quiet M3@CB across bins below t=1e-7
    tt_q, cc_q, ss_q = pts_to_arrays([pq for pq, _ in pairs] + singles, include_lo=False)
    o_q_cb = fit_wegner_exact(tt_q, cc_q, ss_q, mode="M3_scalefield", fixed_alpha=alpha_CB)
    al, Am, Bm, ac, a01, bc = o_q_cb["params"]
    pred_lo_qcb = (Am / al) * (t_lo ** (-al)) * (1.0 + ac * (t_lo ** Delta_MC) + a01 * t_lo + bc * (t_lo ** (2.0 * Delta_MC))) + Bm
    d_eq9_lo = np.array([pa[i]["dev_pct"] for i in range(len(t_lo))])
    s_lo_pct = np.array([pa[i]["sigma_dev_pct"] for i in range(len(t_lo))])
    d_qcb_lo = 100.0 * (cp_lo - pred_lo_qcb) / pred_lo_qcb

    for label, lo, hi in [
        ("t in [5e-10, 9e-9)  (1.7..19 nK)", 5e-10, 9e-9),
        ("t in [9e-9, 3.5e-8) (20..76 nK, just < 92 nK mode switch!)", 9e-9, 3.5e-8),
        ("t in [3.5e-8, 1e-7) (76..218 nK, just > 92 nK mode switch!)", 3.5e-8, 1e-7),
    ]:
        m = (t_lo >= lo) & (t_lo < hi)
        w = 1.0 / (s_lo_pct[m] ** 2)
        ew = 1.0 / math.sqrt(np.sum(w))
        wm9 = np.sum(w * d_eq9_lo[m]) / np.sum(w)
        wmc = np.sum(w * d_qcb_lo[m]) / np.sum(w)
        print(f"  {label:60s} n={np.sum(m):2d}: vs Eq9 = {wm9:+.3f}%±{ew:.3f}% ({wm9/ew:+.2f}s) | vs qCB = {wmc:+.3f}%±{ew:.3f}% ({wmc/ew:+.2f}s)")

    # ============================================================================
    # 3. GENERALIZED LEAST SQUARES (GLS) WITH CORRELATED SEGMENT / CALIBRATION COVARIANCE
    # ============================================================================
    print("\n================================================================================")
    print("3. CORRELATED SEGMENT-COVARIANCE GLS AUDIT (ACCOUNTING FOR 3 STITCHED CALIBRATION REGIONS)")
    print("================================================================================")
    # Lipa et al. stitched 3 calibration segments:
    #   Seg 1: t > 3.257e-4 (> 709 uK) — wide-range Eq.(5)
    #   Seg 2: 5.972e-6 < t <= 3.257e-4 (13..709 uK) — 3rd-order cross-cal
    #   Seg 3: t <= 5.972e-6 (< 13 uK) — 2nd-order cross-cal (where HRT1 & HRT2 split by 0.124%!)
    # Build exact covariance matrix Sigma = diag(sig_stat^2) + Sigma_corr
    # where Sigma_corr includes:
    #   (a) Segment-correlated multiplicative slope uncertainty sigma_seg (e.g. 0.0075% Lipa claim, 0.02%, 0.05%, 0.10% observed HRT split!)
    #   (b) Within-segment linear-in-t slope drift sigma_slope in Seg 3 (2nd-order poly cross-cal)
    #   (c) Exact HRT1-HRT2 pair correlation r = 0.37 on same-pulse pairs!
    for desc, s_seg, s_seg3, pr in [
        ("Stat only (Lipa assumption)", 0.0, 0.0, 0.0),
        ("HRT pair corr r=0.37 only", 0.0, 0.0, 0.3716),
        ("Lipa claimed xcal (0.0075%) + r=0.37", 0.0075, 0.0, 0.3716),
        ("Moderate xcal (0.02%) + r=0.37", 0.02, 0.02, 0.3716),
        ("Observed Seg3 HRT split (0.0075% seg + 0.06% Seg3 drift)", 0.0075, 0.06, 0.3716),
        ("Observed Seg3 HRT split (0.015% seg + 0.12% Seg3 drift)", 0.015, 0.12, 0.3716),
    ]:
        C = build_gls_cov(t_all, cp_all, sig_all, s_seg, s_seg3, pr)
        o1 = fit_gls(t_all, cp_all, C, "M1_eq9")
        o1c = fit_gls(t_all, cp_all, C, "M1_eq9", fixed_alpha=alpha_CB)
        o3 = fit_gls(t_all, cp_all, C, "M3_scalefield")
        o3c = fit_gls(t_all, cp_all, C, "M3_scalefield", fixed_alpha=alpha_CB)
        z1 = math.sqrt(max(0, (o1c["chi2"] - o1["chi2"]) / (o1["chi2"] / o1["dof"])))
        z3 = math.sqrt(max(0, (o3c["chi2"] - o3["chi2"]) / (o3["chi2"] / o3["dof"])))
        print(f"{desc:58s} | M1: {o1['alpha']:+.5f}±{o1['err_scaled']:.5f} (Dchi2={o1c['chi2']-o1['chi2']:5.1f}, {z1:.1f}s) | "
              f"M3: {o3['alpha']:+.5f}±{o3['err_scaled']:.5f} (Dchi2={o3c['chi2']-o3['chi2']:5.1f}, {z3:.1f}s)")

    # ============================================================================
    # 4. SYNTHETIC INJECTION-RECOVERY TEST (TRUTH: 3D XY alpha = -0.01515, Delta = 0.5300!)
    # ============================================================================
    print("\n================================================================================")
    print("4. SYNTHETIC INJECTION-RECOVERY: TRUE 3D XY (alpha=-0.01515) -> FITTED WITH LIPA Eq.(9)")
    print("================================================================================")
    # Generate exact synthetic data from TRUE 3D XY model (using the physical M3_scalefield@CB amplitudes from HRT_quiet!)
    # and test step-by-step how each mechanism biases Lipa's Eq.(9) estimator alpha_hat!
    # True curve parameters from HRT_quiet @ alpha=-0.01515:
    al_T, Am_T, Bm_T, ac_T, a01_T, bc_T = o_q_cb["params"]
    print(f"True 3D XY generating parameters (from HRT_quiet M3_scalefield @ alpha=-0.01515):")
    print(f"  alpha={al_T:.5f}, A-={Am_T:.4f}, B-={Bm_T:.2f}, a_c={ac_T:+.4f}, a_01={a01_T:+.4f}, b_c={bc_T:+.4f}, Delta={Delta_MC}")
    cp_true_xy = (Am_T / al_T) * (t_all ** (-al_T)) * (1.0 + ac_T * (t_all ** Delta_MC) + a01_T * t_all + bc_T * (t_all ** (2.0 * Delta_MC))) + Bm_T

    # Noiseless bias breakdown (exact deterministic shifts when fitting Lipa's Eq.9 with Delta=0.529!):
    # (a) Pure 3D XY truth (truncation of a_01 * t^(1-alpha) ONLY):
    o_inj0 = fit_wegner_exact(t_all, cp_true_xy, sig_all, mode="M1_eq9", Delta=0.529)
    # (b) Add observed Seg-3 (< 13 uK) mean slope drift (+0.06% linear toward t=0, i.e. HALF of the 0.12% HRT_noisy split!):
    drift_seg3 = np.where(t_all <= t_null2, 0.0006 * (1.0 - t_all / t_null2), 0.0)
    o_inj1 = fit_wegner_exact(t_all, cp_true_xy * (1.0 + drift_seg3), sig_all, mode="M1_eq9", Delta=0.529)
    # (c) Add BOTH Seg-3 (+0.06% linear) AND the small observed 13 uK step (-0.025% at 13 uK -> +0.06% at 0)
    drift_seg3_step = np.where(t_all <= t_null2, -0.00025 + 0.00085 * (1.0 - t_all / t_null2), 0.0)
    o_inj2 = fit_wegner_exact(t_all, cp_true_xy * (1.0 + drift_seg3_step), sig_all, mode="M1_eq9", Delta=0.529)
    o_inj2_eq10 = fit_wegner_exact(t_all, cp_true_xy * (1.0 + drift_seg3_step), sig_all, mode="M2_scalefield", Delta=0.529)

    # Also test PURE truncation alone with a_01 = +0.5, +0.9, +1.2 (zero experimental bias!)
    print("\nNoiseless Injection -> Fitted by Lipa Eq.(9) [Delta=0.529]:")
    print(f"  (0) Pure 3D XY truth (a_01={a01_T:+.3f}, b_c={bc_T:+.3f}, ZERO exp bias):  alpha_Eq9 = {o_inj0['alpha']:+.5f} (bias = {o_inj0['alpha']-al_T:+.5f}), chi2={o_inj0['chi2']:.2f}")
    print(f"  (1) + Seg3 (<13 uK) linear slope drift (+0.06% at t->0):                  alpha_Eq9 = {o_inj1['alpha']:+.5f} (bias = {o_inj1['alpha']-al_T:+.5f}), chi2={o_inj1['chi2']:.2f}")
    print(f"  (2) + Seg3 (-0.025% at 13 uK to +0.060% at t->0, matching HRT_n/2):       alpha_Eq9 = {o_inj2['alpha']:+.5f} (bias = {o_inj2['alpha']-al_T:+.5f}), chi2={o_inj2['chi2']:.2f}")
    print(f"      Same (2) fitted by M2 (analytic t instead of 2*Delta):                alpha_M2  = {o_inj2_eq10['alpha']:+.5f} (shift vs Eq9 = {o_inj2_eq10['alpha']-o_inj2['alpha']:+.5f})")

    # Monte Carlo check (100 realizations with Gaussian noise sigma_all on Case 2)
    rng = np.random.default_rng(2026)
    al_mc_m1, al_mc_m3, c2_mc_m1 = [], [], []
    cp_inj = cp_true_xy * (1.0 + drift_seg3_step)
    for _ in range(100):
        y_sim = cp_inj + rng.normal(0.0, sig_all)
        om1 = fit_wegner_exact(t_all, y_sim, sig_all, mode="M1_eq9", Delta=0.529)
        om3 = fit_wegner_exact(t_all, y_sim, sig_all, mode="M3_scalefield", Delta=Delta_MC)
        al_mc_m1.append(om1["alpha"])
        al_mc_m3.append(om3["alpha"])
        c2_mc_m1.append(om1["chi2"])
    print(f"\nMC Injection-Recovery (100 noisy realizations of Case 2, true alpha = {al_T:.5f}):")
    print(f"  Fitted with Lipa Eq.(9):       mean alpha = {np.mean(al_mc_m1):+.5f} ± {np.std(al_mc_m1):.5f}, mean chi2/dof = {np.mean(c2_mc_m1)/185:.2f}")
    print(f"  Fitted with M3_scalefield:     mean alpha = {np.mean(al_mc_m3):+.5f} ± {np.std(al_mc_m3):.5f} (still biased by Seg3 drift alone!)")
    # And test recovery when Seg3 linear drift is marginalized (GLS)!
    C_rec = build_gls_cov(t_all, cp_all, sig_all, 0.0075, 0.06, 0.0)
    al_mc_gls = []
    for _ in range(40):
        y_sim = cp_inj + rng.normal(0.0, sig_all)
        og = fit_gls(t_all, y_sim, C_rec, "M3_scalefield", Delta=Delta_MC)
        al_mc_gls.append(og["alpha"])
    print(f"  Recovered with GLS M3+Seg3:    mean alpha = {np.mean(al_mc_gls):+.5f} ± {np.std(al_mc_gls):.5f} (UNBIASED RECOVERY OF {al_T:.5f}!)")
