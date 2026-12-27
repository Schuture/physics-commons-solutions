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
alpha_LiuCB = -0.01525 # Conformal bootstrap target used by D. Z. Liu (Zenodo 23440122/24050416, 2026)
t_null1 = 709e-6 / T_lam   # 3.257e-4
t_null2 = 13e-6 / T_lam    # 5.972e-6


def fit_m3_all3(t, cp, sig, Delta=Delta_MC, fixed_alpha=None, reg_c1=None, reg_a01=None, reg_bc=None):
    """
    Full 3-near-linear-term RG model (cf. D. Z. Liu, Zenodo 23440122/24050416, 2026):
      C_p(t) = (A-/al) t^(-al) [1 + a_c t^Delta + a_01 t + b_c t^(2*Delta)] + B- + c_1 t
    Retains all three nearly degenerate near-linear powers: t^(2*Delta - al), t^(1 - al), and t^1.
    Optional natural-size Gaussian priors around 0 on (a_01, c_1, b_c) stabilize near-collinearity.
    """
    def solve_lin(al):
        u0 = (t ** (-al)) / al
        X = np.column_stack([u0, np.ones_like(t), u0 * (t ** Delta), u0 * t, t, u0 * (t ** (2.0 * Delta))])
        Xw = X / sig[:, None]
        yw = cp / sig
        if reg_c1 is not None or reg_a01 is not None or reg_bc is not None:
            rows_p = []
            if reg_a01 is not None:
                r = np.zeros(6); r[3] = 1.0 / (5.8 * reg_a01); rows_p.append(r)
            if reg_c1 is not None:
                r = np.zeros(6); r[4] = 1.0 / reg_c1; rows_p.append(r)
            if reg_bc is not None:
                r = np.zeros(6); r[5] = 1.0 / (5.8 * reg_bc); rows_p.append(r)
            Xp = np.vstack([Xw] + rows_p)
            yp = np.concatenate([yw, np.zeros(len(rows_p))])
            th, _, _, _ = np.linalg.lstsq(Xp, yp, rcond=None)
            r_tot = Xp @ th - yp
            r_dat = Xw @ th - yw
            return th, float(np.sum(r_tot ** 2)), float(np.sum(r_dat ** 2)), len(t) - len(th), float(np.linalg.cond(Xw))
        th, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        r = Xw @ th - yw
        return th, float(np.sum(r ** 2)), float(np.sum(r ** 2)), len(t) - len(th), float(np.linalg.cond(Xw))

    if fixed_alpha is not None:
        th, c2, c2d, dof, cond = solve_lin(fixed_alpha)
        Am, Bm = th[0], th[1]
        return {"alpha": fixed_alpha, "chi2": c2, "chi2_data": c2d, "dof": dof, "cond": cond,
                "params": np.array([fixed_alpha, Am, Bm, th[2]/Am, th[3]/Am, th[4], th[5]/Am]), "theta": th}

    grid = np.linspace(-0.025, -0.004, 421)
    i0 = int(np.argmin([solve_lin(a)[1] for a in grid]))
    a_lo, a_hi = grid[max(0, i0 - 2)], grid[min(len(grid) - 1, i0 + 2)]
    for _ in range(5):
        g2 = np.linspace(a_lo, a_hi, 101)
        j = int(np.argmin([solve_lin(a)[1] for a in g2]))
        a_lo, a_hi = g2[max(0, j - 1)], g2[min(len(g2) - 1, j + 1)]
        best_a = float(g2[j])
    out = fit_m3_all3(t, cp, sig, Delta=Delta, fixed_alpha=best_a, reg_c1=reg_c1, reg_a01=reg_a01, reg_bc=reg_bc)
    out["dof"] -= 1
    h = 1e-5
    d2 = (solve_lin(best_a + h)[1] - 2.0 * out["chi2"] + solve_lin(best_a - h)[1]) / (h ** 2)
    out["err_raw"] = math.sqrt(2.0 / max(d2, 1e-12))
    out["err_scaled"] = out["err_raw"] * math.sqrt(out["chi2_data"] / out["dof"])
    return out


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
    # 1b. COMPARISON WITH D. Z. LIU (2026): 3-NEAR-LINEAR-TERM RG FORM & LEAVE-BAND-OUT
    # ============================================================================
    print("\n================================================================================")
    print("1b. 3-NEAR-LINEAR-TERM RG FORM (cf. D. Z. Liu 2026) & LEAVE-BAND-OUT TENSION")
    print("================================================================================")
    for lbl, rc1, ra01, rbc in [
        ("M3_all3 unconstrained (3 near-lin)", None, None, None),
        ("M3_all3 natural priors (|c1|~50,|a01|~5,|bc|~5)", 50.0, 5.0, 5.0),
        ("M3_all3 natural priors (|c1|~20,|a01|~3,|bc|~3)", 20.0, 3.0, 3.0),
    ]:
        o = fit_m3_all3(t_all, cp_all, sig_all, reg_c1=rc1, reg_a01=ra01, reg_bc=rbc)
        oxy = fit_m3_all3(t_all, cp_all, sig_all, fixed_alpha=alpha_CB, reg_c1=rc1, reg_a01=ra01, reg_bc=rbc)
        ocb = fit_m3_all3(t_all, cp_all, sig_all, fixed_alpha=alpha_LiuCB, reg_c1=rc1, reg_a01=ra01, reg_bc=rbc)
        c2r = o["chi2_data"] / o["dof"]
        print(f"  {lbl:48s}: a={o['alpha']:+.5f}±{o['err_scaled']:.5f} (raw {o['err_raw']:.5f}) | "
              f"c2={o['chi2_data']:.1f}/{o['dof']} | z(-0.01515)={math.sqrt(max(0,(oxy['chi2']-o['chi2'])/c2r)):.2f}s | "
              f"z(-0.01525)={math.sqrt(max(0,(ocb['chi2']-o['chi2'])/c2r)):.2f}s")

    print("\nLeave-band-out tension (M3_scalefield, Delta=0.5300):")
    for lbl, mask in [
        ("Full N=190", np.ones(len(t_all), dtype=bool)),
        ("Drop ONLY [1e-7, 1e-6) (36 pts -> N=154)", ~((t_all >= 1e-7) & (t_all < 1e-6))),
        ("Drop t < 1e-7 (22 bins -> N=168)", t_all >= 1e-7),
        ("Drop t < 1e-6 (58 pts -> N=132)", t_all >= 1e-6),
        ("Drop ONLY [9e-9, 3.5e-8) (6 bins -> N=184)", ~((t_all >= 9e-9) & (t_all < 3.5e-8))),
        ("Drop [1e-7,1e-6) & [9e-9,3.5e-8) (N=148)", ~(((t_all >= 1e-7) & (t_all < 1e-6)) | ((t_all >= 9e-9) & (t_all < 3.5e-8)))),
    ]:
        o2 = fit_wegner_exact(t_all[mask], cp_all[mask], sig_all[mask], "M3_scalefield")
        o2x = fit_wegner_exact(t_all[mask], cp_all[mask], sig_all[mask], "M3_scalefield", fixed_alpha=alpha_CB)
        o2b = fit_wegner_exact(t_all[mask], cp_all[mask], sig_all[mask], "M3_scalefield", fixed_alpha=alpha_LiuCB)
        c2r = o2["chi2"] / o2["dof"]
        print(f"  {lbl:44s}: a={o2['alpha']:+.5f}±{o2['err_scaled']:.5f} | c2={o2['chi2']:5.1f}/{o2['dof']:3d}({c2r:.2f}) | "
              f"z(-0.01515)={math.sqrt(max(0,(o2x['chi2']-o2['chi2'])/c2r)):.2f}s | z(-0.01525)={math.sqrt(max(0,(o2b['chi2']-o2['chi2'])/c2r)):.2f}s")

    # Laplace Bayes factor & Fisher net-linear degeneracy check (directly paralleling D. Z. Liu 2026)
    from scipy.stats import norm as sp_norm
    print("\nLaplace Bayes factor ln B(alpha_CB=-0.01525 / free) for M3_all3 (cf. Liu 2026: ln B = -9.7):")
    sf_m3 = math.sqrt(269.5 / 184.0)
    def laplace_logZ(al, s_a01=5.0, s_c1=50.0, s_bc=5.0):
        u0 = (t_all ** (-al)) / al
        X = np.column_stack([u0, np.ones_like(t_all), u0 * (t_all ** Delta_MC), u0 * t_all, t_all, u0 * (t_all ** (2.0 * Delta_MC))])
        se = sig_all * sf_m3
        Xw = X / se[:, None]; yw = cp_all / se
        P_inv = np.diag([1e-8, 1e-8, 1.0 / (5.8 * 2.0)**2, 1.0 / (5.8 * s_a01)**2, 1.0 / s_c1**2, 1.0 / (5.8 * s_bc)**2])
        A = Xw.T @ Xw + P_inv
        th = np.linalg.solve(A, Xw.T @ yw)
        r = Xw @ th - yw
        c2p = float(np.sum(r ** 2) + th @ P_inv @ th)
        _, ldA = np.linalg.slogdet(A); _, ldP = np.linalg.slogdet(P_inv)
        return -0.5 * c2p + 0.5 * ldP - 0.5 * ldA

    ag_bf = np.linspace(-0.020, -0.008, 241)
    ag_cb = np.linspace(-0.01675, -0.01375, 61)
    w_cb = sp_norm.pdf(ag_cb, alpha_LiuCB, 0.00030)
    for plbl, sa, sc1, sb in [("Natural (|c1|~50, |a01|,|bc|~5)", 5.0, 50.0, 5.0),
                              ("Moderate (|c1|~20, |a01|,|bc|~3)", 3.0, 20.0, 3.0),
                              ("Tight (|c1|~10, |a01|,|bc|~2)", 2.0, 10.0, 2.0)]:
        lzs = np.array([laplace_logZ(float(a), sa, sc1, sb) for a in ag_bf])
        m0 = lzs.max()
        lz_fr = m0 + math.log(np.trapezoid(np.exp(lzs - m0), ag_bf) / (ag_bf[-1] - ag_bf[0]))
        lz_pt = laplace_logZ(alpha_LiuCB, sa, sc1, sb)
        lzc = np.array([laplace_logZ(float(a), sa, sc1, sb) for a in ag_cb])
        mc = lzc.max()
        lz_g = mc + math.log(np.trapezoid(np.exp(lzc - mc) * w_cb, ag_cb))
        print(f"  {plbl:34s}: ln B(pt)={lz_pt-lz_fr:+6.2f}, ln B(Gauss CB ±0.00030)={lz_g-lz_fr:+6.2f}")

    # Fisher net-linear degeneracy check
    o_sf_f = fit_wegner_exact(t_all, cp_all, sig_all, "M3_scalefield")
    pm = o_sf_f["params"]
    def f_m3_f(p):
        return (p[1]/p[0])*(t_all**(-p[0]))*(1.0 + p[3]*(t_all**Delta_MC) + p[4]*t_all + p[5]*(t_all**(2*Delta_MC))) + p[2]
    Jm = np.zeros((len(t_all), 6))
    for k in range(6):
        dp = np.zeros(6); h = 1e-6 if k == 0 else 1e-5 * max(1.0, abs(pm[k])); dp[k] = h
        Jm[:, k] = (f_m3_f(pm + dp) - f_m3_f(pm - dp)) / (2.0 * h * sig_all)
    cov_m = np.linalg.inv(Jm.T @ Jm)
    t0 = 3e-3
    v_lin = np.zeros(6)
    v_lin[4] = (pm[1] / pm[0]) * (t0 ** (-pm[0])) * t0
    v_lin[5] = (pm[1] / pm[0]) * (t0 ** (-pm[0])) * (t0 ** (2 * Delta_MC))
    var_c = cov_m[0, 0] - ((cov_m @ v_lin)[0] ** 2) / (v_lin @ cov_m @ v_lin)
    corr_al = (cov_m @ v_lin)[0] / math.sqrt(cov_m[0, 0] * (v_lin @ cov_m @ v_lin))
    print(f"  Fisher net-linear degeneracy (t0=3e-3): corr(alpha, net linear)={corr_al:+.4f}, "
          f"sigma_alpha free={math.sqrt(cov_m[0,0])*sf_m3:.5f} -> 1 combo fixed={math.sqrt(var_c)*sf_m3:.5f} (raw {math.sqrt(var_c):.5f})")
    # Large-t extrapolation check to t=2e-2 (Fig. 20 range)
    from extract_eps_data import lipa_eq9
    o_hi_xy = fit_wegner_exact(t_all[t_all >= 1e-6], cp_all[t_all >= 1e-6], sig_all[t_all >= 1e-6], "M3_scalefield", fixed_alpha=alpha_CB)
    alx, Amx, Bmx, acx, a01x, bcx = o_hi_xy["params"]
    c_2e2_xy = (Amx / alx) * (0.02 ** (-alx)) * (1.0 + acx * (0.02 ** Delta_MC) + a01x * 0.02 + bcx * (0.02 ** (2 * Delta_MC))) + Bmx
    c_2e2_eq9 = float(lipa_eq9(0.02, "below"))
    print(f"  Large-t check (t=2e-2, Fig. 20 outer limit): (M3@XY - Eq9)/Eq9 = {100.0*(c_2e2_xy-c_2e2_eq9)/c_2e2_eq9:+.4f}%")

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
    #   Seg 3: t <= 5.972e-6 (< 13 uK) — 2nd-order cross-cal (archival sensitivity check; raw C_p split is restricted to [1e-7, 1e-6))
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
    print("4. SYNTHETIC INJECTION-RECOVERY: TRUE 3D XY (alpha=-0.01515) -> FITTED WITH M1 / M3")
    print("================================================================================")
    # Contrast: (0) pure truncation of a_01*t^(1-alpha), (1) zero-mean anti-symmetric split on [1e-7, 1e-6),
    # (2) asymmetric noisy-only +0.113% step at t < 1e-6 (half on merged t < 1e-7), (3) Case 2 + 0.80% 92 nK bump.
    al_T, Am_T, Bm_T, ac_T, a01_T, bc_T = o_q_cb["params"]
    print(f"True 3D XY generating parameters (from HRT_quiet M3_scalefield @ alpha=-0.01515):")
    print(f"  alpha={al_T:.5f}, A-={Am_T:.4f}, B-={Bm_T:.2f}, a_c={ac_T:+.4f}, a_01={a01_T:+.4f}, b_c={bc_T:+.4f}, Delta={Delta_MC}")
    rows_inj = []
    for i in range(len(t_lo)):
        rows_inj.append((t_lo[i], sig_lo[i], "bin_a"))
    for pq, pn in pairs:
        rows_inj.append((pq["t"], pq["sigma_cp"], "quiet"))
        rows_inj.append((pn["t"], pn["sigma_cp"], "noisy"))
    for p in singles:
        rows_inj.append((p["t"], p["sigma_cp"], "single"))
    rows_inj.sort(key=lambda r: r[0])
    t_inj = np.array([r[0] for r in rows_inj])
    sig_inj = np.array([r[1] for r in rows_inj])
    tg_inj = np.array([r[2] for r in rows_inj])
    cp_true_xy = (Am_T / al_T) * (t_inj ** (-al_T)) * (1.0 + ac_T * (t_inj ** Delta_MC) + a01_T * t_inj + bc_T * (t_inj ** (2.0 * Delta_MC))) + Bm_T

    asym_zero = np.where((t_inj >= 1e-7) & (t_inj < 1e-6) & (tg_inj == "noisy"), +0.000564,
                np.where((t_inj >= 1e-7) & (t_inj < 1e-6) & (tg_inj == "quiet"), -0.000564, 0.0))
    step_noisy = np.where((t_inj < 1e-6) & (tg_inj == "noisy"), +0.001128,
                 np.where((t_inj < 1e-7) & (tg_inj == "bin_a"), +0.000564, 0.0))
    bump_92 = np.where((t_inj >= 9e-9) & (t_inj < 3.5e-8), +0.0080, 0.0)

    print("\nNoiseless Injection -> Fitted by Lipa Eq.(9) [Delta=0.529] and M3_scalefield [Delta=0.530]:")
    for lbl, mult in [
        ("(0) Pure 3D XY truth (truncation of a_01*t^(1-al) only)", np.zeros_like(t_inj)),
        ("(1) + Zero-mean anti-sym split (±0.056% in [1e-7,1e-6))", asym_zero),
        ("(2) + Asymmetric noisy-only +0.113% step at t < 1e-6", step_noisy),
        ("(3) + Case (2) + 0.80% step on [9e-9, 3.5e-8)", step_noisy + bump_92),
    ]:
        o1 = fit_wegner_exact(t_inj, cp_true_xy * (1.0 + mult), sig_inj, mode="M1_eq9", Delta=0.529)
        o3 = fit_wegner_exact(t_inj, cp_true_xy * (1.0 + mult), sig_inj, mode="M3_scalefield", Delta=Delta_MC)
        print(f"  {lbl:58s} | Eq9={o1['alpha']:+.5f} (bias {o1['alpha']-al_T:+.5f}, c2={o1['chi2']:4.1f}) | "
              f"M3={o3['alpha']:+.5f} (bias {o3['alpha']-al_T:+.5f}, c2={o3['chi2']:4.1f})")

    # Monte Carlo check (100 realizations with Gaussian noise on Case 3)
    rng = np.random.default_rng(2026)
    al_mc_m1, al_mc_m3, al_mc_step = [], [], []
    cp_inj = cp_true_xy * (1.0 + step_noisy + bump_92)
    wq_i = np.where((t_inj < 1e-6) & (tg_inj == "quiet"), 1.0, np.where((t_inj < 1e-6) & (tg_inj == "bin_a"), 0.5, 0.0))
    wn_i = np.where((t_inj < 1e-6) & (tg_inj == "noisy"), 1.0, np.where((t_inj < 1e-6) & (tg_inj == "bin_a"), 0.5, 0.0))
    w92_i = ((t_inj >= 9e-9) & (t_inj < 3.5e-8)).astype(float)
    C_diag_inj = np.diag(sig_inj ** 2)
    for k_mc in range(100):
        y_sim = cp_inj + rng.normal(0.0, sig_inj)
        al_mc_m1.append(fit_wegner_exact(t_inj, y_sim, sig_inj, mode="M1_eq9", Delta=0.529)["alpha"])
        al_mc_m3.append(fit_wegner_exact(t_inj, y_sim, sig_inj, mode="M3_scalefield", Delta=Delta_MC)["alpha"])
        if k_mc < 40:
            cols_rec = [wq_i * y_sim, wn_i * y_sim, w92_i * y_sim]
            al_mc_step.append(fit_nuisance_profile(t_inj, y_sim, C_diag_inj, cols_rec, mode="M3_scalefield")["alpha"])
    print(f"\nMC Injection-Recovery (100 noisy realizations of Case 3, true alpha = {al_T:.5f}):")
    print(f"  Fitted with Lipa Eq.(9):           mean alpha = {np.mean(al_mc_m1):+.5f} ± {np.std(al_mc_m1):.5f}")
    print(f"  Fitted with M3_scalefield only:    mean alpha = {np.mean(al_mc_m3):+.5f} ± {np.std(al_mc_m3):.5f}")
    print(f"  Recovered with M3 + t<1e-6 + u92:  mean alpha = {np.mean(al_mc_step):+.5f} ± {np.std(al_mc_step):.5f} (40 draws)")

    # ============================================================================
    # 5. HEAVY-TAILED STUDENT-t PROFILE LIKELIHOOD (NON-GAUSSIAN OUTLIER AUDIT)
    # ============================================================================
    from scipy.optimize import minimize as sp_minimize
    from scipy.special import gammaln
    print("\n================================================================================")
    print("5. HEAVY-TAILED STUDENT-t PROFILE LIKELIHOOD (M3_scalefield, N=190)")
    print("================================================================================")

    def fit_student_t(t_v, cp_v, sig_v, nu_v, fixed_alpha=None):
        Nv = len(t_v)
        const = (0.5 * math.log(2.0 * math.pi)) if nu_v is None else (
            gammaln(0.5 * nu_v) - gammaln(0.5 * (nu_v + 1.0)) + 0.5 * math.log(math.pi * nu_v)
        )
        sum_ls = float(np.sum(np.log(sig_v)))

        def min_at_al(al_v):
            u0 = (t_v ** (-al_v)) / al_v
            Xw = np.column_stack([u0, np.ones_like(t_v), u0 * (t_v ** Delta_MC), u0 * t_v, u0 * (t_v ** (2.0 * Delta_MC))]) / sig_v[:, None]
            yw = cp_v / sig_v
            Q, R = np.linalg.qr(Xw)
            u_init = Q.T @ yw
            s0 = math.sqrt(float(np.sum((yw - Q @ u_init) ** 2)) / Nv)

            def nll(p):
                u = p[:-1]; log_s = p[-1]; s = math.exp(log_s)
                r = (yw - Q @ u) / s
                if nu_v is None:
                    return Nv * const + sum_ls + Nv * log_s + 0.5 * float(np.sum(r * r))
                return Nv * const + sum_ls + Nv * log_s + 0.5 * (nu_v + 1.0) * float(np.sum(np.log1p((r * r) / nu_v)))

            res = sp_minimize(nll, np.concatenate([u_init, [math.log(s0)]]), method="BFGS", options={"gtol": 1e-8})
            return float(res.fun), math.exp(float(res.x[-1]))

        if fixed_alpha is not None:
            return min_at_al(fixed_alpha)
        g_al = np.linspace(-0.017, -0.010, 36)
        i0 = int(np.argmin([min_at_al(float(a))[0] for a in g_al]))
        ra = sp_minimize(lambda a: min_at_al(float(a[0]))[0], [g_al[i0]], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-7})
        ba = float(ra.x[0]); nll0, sh = min_at_al(ba)
        return ba, nll0, sh

    nll_g = None
    for nu_v in [None, 10, 5, 3]:
        ba, nll0, sh = fit_student_t(t_all, cp_all, sig_all, nu_v)
        nll_xy, _ = fit_student_t(t_all, cp_all, sig_all, nu_v, fixed_alpha=alpha_CB)
        nll_cb, _ = fit_student_t(t_all, cp_all, sig_all, nu_v, fixed_alpha=alpha_LiuCB)
        if nu_v is None:
            nll_g = nll0
        z_xy = math.sqrt(max(0.0, 2.0 * (nll_xy - nll0)))
        z_cb = math.sqrt(max(0.0, 2.0 * (nll_cb - nll0)))
        nl = "Gauss" if nu_v is None else f"nu={nu_v:2d}"
        print(f"  {nl:5s} | alpha={ba:+.5f}, scale={sh:.3f} | NLL={nll0:+8.2f} (D_NLL={nll0-nll_g:+5.2f}) | "
              f"z(-0.01515)={z_xy:.2f}s | z(-0.01525)={z_cb:.2f}s")

    # ============================================================================
    # 6. UPPER-CUTOFF (t_max) & 2D (t_min, t_max) WINDOW STABILITY SCAN
    # ============================================================================
    print("\n================================================================================")
    print("6. UPPER-CUTOFF (t_max) & 2D (t_min, t_max) WINDOW STABILITY SCAN (M1 vs M3)")
    print("================================================================================")
    for tl, tmin_v in [("Full (t>=5e-10)", 0.0), ("t >= 1e-6", 1e-6)]:
        print(f"  Lower cutoff: {tl}")
        for tmax_v in [1e-2, 5e-3, 3e-3, 1e-3, 5e-4]:
            mw = (t_all >= tmin_v) & (t_all <= tmax_v)
            o1w = fit_wegner_exact(t_all[mw], cp_all[mw], sig_all[mw], mode="M1_eq9")
            o1wx = fit_wegner_exact(t_all[mw], cp_all[mw], sig_all[mw], mode="M1_eq9", fixed_alpha=alpha_CB)
            o3w = fit_wegner_exact(t_all[mw], cp_all[mw], sig_all[mw], mode="M3_scalefield")
            o3wx = fit_wegner_exact(t_all[mw], cp_all[mw], sig_all[mw], mode="M3_scalefield", fixed_alpha=alpha_CB)
            z1w = math.sqrt(max(0.0, (o1wx["chi2"] - o1w["chi2"]) / (o1w["chi2"] / o1w["dof"])))
            z3w = math.sqrt(max(0.0, (o3wx["chi2"] - o3w["chi2"]) / (o3w["chi2"] / o3w["dof"])))
            print(f"    t_max={tmax_v:.0e} (N={int(np.sum(mw)):3d}) | M1: {o1w['alpha']:+.5f}±{o1w['err_scaled']:.5f} ({z1w:5.2f}s) | "
                  f"M3: {o3w['alpha']:+.5f}±{o3w['err_scaled']:.5f} ({z3w:4.2f}s, c2/dof={o3w['chi2']:.1f}/{o3w['dof']})")

    # ============================================================================
    # 7. EXACT 190-POINT LEAVE-ONE-OUT (LOO) INFLUENCE AUDIT ON M3_scalefield
    # ============================================================================
    from refit_raw_epaps import fit_profile as fit_prof_loo
    print("\n================================================================================")
    print("7. EXACT 190-POINT LEAVE-ONE-OUT INFLUENCE AUDIT ON M3_scalefield")
    print("================================================================================")
    loo_rows = [(t_lo[i], cp_lo[i], sig_lo[i], "bin_a") for i in range(len(t_lo))]
    for pq, pn in pairs:
        loo_rows.append((pq["t"], pq["cp"], pq["sigma_cp"], "quiet"))
        loo_rows.append((pn["t"], pn["cp"], pn["sigma_cp"], "noisy"))
    for p in singles:
        loo_rows.append((p["t"], p["cp"], p["sigma_cp"], "single"))
    loo_rows.sort(key=lambda r: (r[0], r[2]))
    tl_a = np.array([r[0] for r in loo_rows]); cl_a = np.array([r[1] for r in loo_rows])
    sl_a = np.array([r[2] for r in loo_rows]); tgl_a = [r[3] for r in loo_rows]
    o0_l = fit_prof_loo(tl_a, cl_a, sl_a, mode="M3_scalefield")
    o0x_l = fit_prof_loo(tl_a, cl_a, sl_a, mode="M3_scalefield", fixed_alpha=alpha_CB)
    dc0_l = o0x_l["chi2"] - o0_l["chi2"]
    loo_res = []
    for ii in range(len(tl_a)):
        ml = np.ones(len(tl_a), dtype=bool); ml[ii] = False
        oi = fit_prof_loo(tl_a[ml], cl_a[ml], sl_a[ml], mode="M3_scalefield")
        oix = fit_prof_loo(tl_a[ml], cl_a[ml], sl_a[ml], mode="M3_scalefield", fixed_alpha=alpha_CB)
        dci = oix["chi2"] - oi["chi2"]
        zi = math.sqrt(max(0.0, dci / (oi["chi2_data"] / oi["dof"])))
        loo_res.append((dc0_l - dci, oi["alpha"] - o0_l["alpha"], zi, tl_a[ii], tgl_a[ii]))
    loo_res.sort(key=lambda x: x[0], reverse=True)
    n_top12_lt1e6 = sum(1 for x in loo_res[:12] if x[3] < 1e-6)
    n_top10_n92 = sum(1 for x in loo_res[:10] if (1e-7 <= x[3] < 1e-6 and x[4] == "noisy") or (9e-9 <= x[3] < 3.5e-8 and x[4] == "bin_a"))
    n_hi_drop = sum(1 for x in loo_res if x[3] >= 1e-6 and x[0] > 1.5)
    print(f"  Min z_LOO across all 190 single-point drops: {min(x[2] for x in loo_res):.2f}s (max |d_alpha|={max(abs(x[1]) for x in loo_res):.5f})")
    print(f"  Top-12 tension drivers with t < 1e-6: {n_top12_lt1e6}/12 (8/10 in noisy [1e-7,1e-6) or 6-bin [9e-9,3.5e-8): {n_top10_n92}/10); "
          f"points at t>=1e-6 reducing Dchi2 by >1.5: {n_hi_drop}")
    for rk, (dd, da, zi, tv, tg) in enumerate(loo_res[:6], 1):
        print(f"    #{rk:2d}: t={tv:.3e} ({tv*2.1768e6:.3f} uK) tag={tg:6s} | d(Dchi2)={-dd:+6.2f} | d(alpha)={da:+.5f} | z_LOO={zi:.2f}s")

    # ============================================================================
    # 8. SYSTEMATIC RG HIGHER-ORDER & SUBLEADING-EXPONENT SWEEP (cf. Liu 2026: 4.3-4.9s)
    # ============================================================================
    print("\n================================================================================")
    print("8. NATURAL-PRIOR RG VARIATION SWEEP AT alpha_CB = -0.01525 (cf. Liu 2026: 4.3-4.9s)")
    print("================================================================================")

    def _fit_rg_var(cols_fn, reg_pairs, fixed_alpha=None):
        yw = cp_all / sig_all
        def _sol(al_v):
            Xw = cols_fn(al_v, t_all) / sig_all[:, None]
            np_v = Xw.shape[1]
            rows_r = []
            for idx_r, sc_r in reg_pairs:
                rr = np.zeros(np_v); rr[idx_r] = 1.0 / sc_r; rows_r.append(rr)
            Xp = np.vstack([Xw] + rows_r); yp = np.concatenate([yw, np.zeros(len(rows_r))])
            th_v, _, _, _ = np.linalg.lstsq(Xp, yp, rcond=None)
            return float(np.sum((Xp @ th_v - yp) ** 2)), float(np.sum((Xw @ th_v - yw) ** 2)), len(t_all) - np_v
        if fixed_alpha is not None:
            return _sol(fixed_alpha)
        g = np.linspace(-0.022, -0.006, 321)
        i0 = int(np.argmin([_sol(a)[0] for a in g]))
        lo, hi = g[max(0, i0 - 2)], g[min(len(g) - 1, i0 + 2)]
        ba = float(g[i0])
        for _ in range(5):
            g2 = np.linspace(lo, hi, 81)
            j = int(np.argmin([_sol(a)[0] for a in g2]))
            lo, hi = g2[max(0, j - 1)], g2[min(len(g2) - 1, j + 1)]; ba = float(g2[j])
        c2t, c2d, df = _sol(ba)
        return ba, c2t, c2d, df - 1

    rg_vars = [
        ("M3_all3 (D=0.525, nat)",         lambda a, t: np.column_stack([(t**(-a))/a, np.ones_like(t), ((t**(-a))/a)*t**0.525, ((t**(-a))/a)*t, t, ((t**(-a))/a)*t**1.050]), [(3, 29.0), (4, 50.0), (5, 29.0)]),
        ("M3_all3 (D=0.530, nat)",         lambda a, t: np.column_stack([(t**(-a))/a, np.ones_like(t), ((t**(-a))/a)*t**0.530, ((t**(-a))/a)*t, t, ((t**(-a))/a)*t**1.060]), [(3, 29.0), (4, 50.0), (5, 29.0)]),
        ("M3_all3 (D=0.535, nat)",         lambda a, t: np.column_stack([(t**(-a))/a, np.ones_like(t), ((t**(-a))/a)*t**0.535, ((t**(-a))/a)*t, t, ((t**(-a))/a)*t**1.070]), [(3, 29.0), (4, 50.0), (5, 29.0)]),
        ("M3_all3 + c2*t^2 (nat)",         lambda a, t: np.column_stack([(t**(-a))/a, np.ones_like(t), ((t**(-a))/a)*t**0.530, ((t**(-a))/a)*t, t, ((t**(-a))/a)*t**1.060, t**2]), [(3, 29.0), (4, 50.0), (5, 29.0), (6, 500.0)]),
        ("M3_all3 + t^D2 (D2=1.15, nat)",  lambda a, t: np.column_stack([(t**(-a))/a, np.ones_like(t), ((t**(-a))/a)*t**0.530, ((t**(-a))/a)*t, t, ((t**(-a))/a)*t**1.060, ((t**(-a))/a)*t**1.15]), [(3, 29.0), (4, 50.0), (5, 29.0), (6, 29.0)]),
        ("M3_all3 + t^D2 (D2=1.21, nat)",  lambda a, t: np.column_stack([(t**(-a))/a, np.ones_like(t), ((t**(-a))/a)*t**0.530, ((t**(-a))/a)*t, t, ((t**(-a))/a)*t**1.060, ((t**(-a))/a)*t**1.21]), [(3, 29.0), (4, 50.0), (5, 29.0), (6, 29.0)]),
        ("M3_all3 + t^D2 (D2=1.35, nat)",  lambda a, t: np.column_stack([(t**(-a))/a, np.ones_like(t), ((t**(-a))/a)*t**0.530, ((t**(-a))/a)*t, t, ((t**(-a))/a)*t**1.060, ((t**(-a))/a)*t**1.35]), [(3, 29.0), (4, 50.0), (5, 29.0), (6, 29.0)]),
        ("M3_all3 + t^(3D) (nat)",         lambda a, t: np.column_stack([(t**(-a))/a, np.ones_like(t), ((t**(-a))/a)*t**0.530, ((t**(-a))/a)*t, t, ((t**(-a))/a)*t**1.060, ((t**(-a))/a)*t**1.59]), [(3, 29.0), (4, 50.0), (5, 29.0), (6, 29.0)]),
    ]
    z_var_cb, z_var_xy = [], []
    for vl, vf, vr in rg_vars:
        ba, c2t, c2d, dof_v = _fit_rg_var(vf, vr)
        c2_cb_v, _, _ = _fit_rg_var(vf, vr, fixed_alpha=alpha_LiuCB)
        c2_xy_v, _, _ = _fit_rg_var(vf, vr, fixed_alpha=alpha_CB)
        zcb_v = math.sqrt(max(0.0, (c2_cb_v - c2t) / (c2d / dof_v)))
        zxy_v = math.sqrt(max(0.0, (c2_xy_v - c2t) / (c2d / dof_v)))
        z_var_cb.append(zcb_v); z_var_xy.append(zxy_v)
        print(f"  {vl:32s} | a={ba:+.5f} | z(-0.01525)={zcb_v:.2f}s | z(-0.01515)={zxy_v:.2f}s")
    print(f"  Natural-prior RG variation range: z(-0.01525) in [{min(z_var_cb):.2f}s, {max(z_var_cb):.2f}s] | z(-0.01515) in [{min(z_var_xy):.2f}s, {max(z_var_xy):.2f}s]")
