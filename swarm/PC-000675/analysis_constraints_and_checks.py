#!/usr/bin/env python3
"""
Analysis 5 for PC-000675: Deep Physical Constraints & Adversarial Checks
  1. Scan a_c^- in [-0.065, -0.010] at fixed alpha_CB = -0.01515 for M1, M2, M3_scalefield
     (checking exact tradeoff between a_c^-, a_01, b_c^-, and chi^2, both on full dataset and HRT_quiet!).
  2. Check exact T_lambda shift (free delta_T_lam in nK) in M1 and M3_scalefield at alpha_CB = -0.01515!
  3. Check HRT_quiet + t < 1e-7 with and without the 6-bin 92 nK mode-switch anomaly [9e-9, 3.5e-8).
  4. Check GLS covariance sensitivity: step at t < 1e-6 vs archival < 13 uK sensitivity
     (constant step and linear drift covariance checks).
  5. Check exact amplitude of the nonlinear scaling-field correction u_t = t(1 + q1 t + q2 t^2)
     vs regular background c1 t + c2 t^2, and check 20vardev.eps t-range!
  6. Compute exact profile likelihood Delta_chi2(alpha) over alpha in [-0.0170, -0.0105]
     for all main models & subsets, and save structured summary JSON for figures & final report.
"""
import json
import math
import os
import sys
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
import numpy as np
from scipy.optimize import least_squares
from analysis_fits_and_leverage import (
    t_all, cp_all, sig_all, sig_pct_all, t_lo, cp_lo, sig_lo,
    t_hi, cp_hi, sig_hi, pa, pb
)
from analysis_synthesis_and_tests import (
    fit_wegner_exact, fit_gls, pts_to_arrays, pairs, singles,
    T_lam, Delta_MC, alpha_CB, t_null1, t_null2
)

tt_q_no, cc_q_no, ss_q_no = pts_to_arrays([pq for pq, _ in pairs] + singles, include_lo=False)
tt_q_all, cc_q_all, ss_q_all = pts_to_arrays([pq for pq, _ in pairs] + singles, include_lo=True)
tt_n_all, cc_n_all, ss_n_all = pts_to_arrays([pn for _, pn in pairs] + singles, include_lo=True)

# 1. Scan a_c^- at fixed alpha_CB = -0.01515 in M3_scalefield!
print("================================================================================")
print("1. CONSTRAINED a_c^- SCAN AT FIXED alpha_CB = -0.01515 (M3_scalefield)")
print("================================================================================")
# Model: C_p = (A-/al) t^(-al) [1 + ac*t^D + a01*t + bc*t^(2D)] + B-
# If BOTH alpha and a_c^- are fixed, it is STILL STRICTLY LINEAR in (A-, B-, A-*a01, A-*bc)!
def fit_fixed_alpha_ac(t, cp, sig, al, ac_fix, Delta=Delta_MC):
    u0 = (t ** (-al)) / al
    col0 = u0 * (1.0 + ac_fix * (t ** Delta))  # multiplies A-
    X = np.column_stack([col0, np.ones_like(t), u0 * t, u0 * (t ** (2.0 * Delta))])
    Xw = X / sig[:, None]
    yw = cp / sig
    th, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
    r = Xw @ th - yw
    Am, Bm = th[0], th[1]
    a01, bc = th[2] / Am, th[3] / Am
    return float(np.sum(r**2)), Am, Bm, a01, bc

for dlabel, tt, cc, ss, c2_ref in [
    ("Full (N=190)", t_all, cp_all, sig_all, 269.5),
    ("HRT_quiet t>=1e-7 (N=93)", tt_q_no, cc_q_no, ss_q_no, 102.8),
    ("t >= 1e-6 (N=132)", t_all[t_all >= 1e-6], cp_all[t_all >= 1e-6], sig_all[t_all >= 1e-6], 136.8),
]:
    print(f"\n--- {dlabel} (ref free M3 chi2 = {c2_ref:.1f}) ---")
    print(f"  {'a_c^-':>8s} {'implied a_rho (3.4)':>20s} | {'chi2':>7s} {'Dchi2':>7s} | {'A-':>7s} {'B-':>7s} {'a_01':>8s} {'b_c^-':>8s} | {'q1=a01/6':>8s}")
    for ac_v in [-0.015, -0.020, -0.025, -0.030, -0.035, -0.040, -0.045, -0.050, -0.055, -0.060]:
        c2, Am, Bm, a01, bc = fit_fixed_alpha_ac(tt, cc, ss, alpha_CB, ac_v)
        a_rho_imp = ac_v / (3.4 * alpha_CB)
        print(f"  {ac_v:+8.4f} {a_rho_imp:+20.3f} | {c2:7.2f} {c2-c2_ref:+7.2f} | {Am:7.4f} {Bm:7.2f} {a01:+8.3f} {bc:+8.3f} | {a01/6.0:+8.3f}")

# 2. Check free T_lambda shift (delta_T_lam in nK) at fixed alpha_CB = -0.01515!
print("\n================================================================================")
print("2. EFFECT OF A CONSTANT T_lambda SHIFT (delta_T_lam in nK) AT alpha_CB = -0.01515")
print("================================================================================")
for dT_nK in [-5.0, -3.0, -2.0, -1.0, 0.0, +1.0, +2.0, +3.0, +5.0]:
    t_sh = t_all + (dT_nK * 1e-9) / T_lam
    if np.any(t_sh <= 0):
        m = t_sh > 1e-10
    else:
        m = np.ones_like(t_sh, dtype=bool)
    o1 = fit_wegner_exact(t_sh[m], cp_all[m], sig_all[m], mode="M1_eq9")
    o3 = fit_wegner_exact(t_sh[m], cp_all[m], sig_all[m], mode="M3_scalefield")
    o3c = fit_wegner_exact(t_sh[m], cp_all[m], sig_all[m], mode="M3_scalefield", fixed_alpha=alpha_CB)
    print(f"  dT_lam={dT_nK:+4.1f} nK (N={np.sum(m):3d}): M1 alpha={o1['alpha']:+.5f} (chi2={o1['chi2']:6.1f}) | "
          f"M3 alpha={o3['alpha']:+.5f} (chi2={o3['chi2']:6.1f}, @CB chi2={o3c['chi2']:6.1f}, Dchi2={o3c['chi2']-o3['chi2']:5.1f})")

# Profiled delta_T_lam within the physical boundary (not crossing closest EPS bin t_min = 1.73 nK)
from refit_raw_epaps import fit_profile as fit_prof_tlam, ALPHA_CB as ALPHA_LIU
dT_grid = np.linspace(-1.7, 1.5, 65)
print("  Profiled delta_T_lam in [-1.7, +1.5] nK (without crossing closest 1.73 nK EPS bin; cf. Liu 2026: 3.8s):")
for mode_t, kw_t, lbl_t in [
    ("M3_scalefield", {}, "M3_scalefield"),
    ("M3_all3", {"reg_c1": 50.0, "reg_a01": 5.0, "reg_bc": 5.0}, "M3_all3 (nat priors)"),
    ("M3_all3", {}, "M3_all3 (unconst)"),
]:
    bf = (1e9, 0.0, 0.0, 1.0); bcb = (1e9, 0.0); bxy = (1e9, 0.0)
    for dTv in dT_grid:
        ts_v = t_all + (dTv * 1e-9) / T_lam
        of = fit_prof_tlam(ts_v, cp_all, sig_all, mode=mode_t, **kw_t)
        oc = fit_prof_tlam(ts_v, cp_all, sig_all, mode=mode_t, fixed_alpha=ALPHA_LIU, **kw_t)
        ox = fit_prof_tlam(ts_v, cp_all, sig_all, mode=mode_t, fixed_alpha=alpha_CB, **kw_t)
        if of["chi2"] < bf[0]: bf = (of["chi2"], float(dTv), of["alpha"], of["chi2_data"] / (of["dof"] - 1))
        if oc["chi2"] < bcb[0]: bcb = (oc["chi2"], float(dTv))
        if ox["chi2"] < bxy[0]: bxy = (ox["chi2"], float(dTv))
    z_cb_t = math.sqrt((bcb[0] - bf[0]) / bf[3])
    z_xy_t = math.sqrt((bxy[0] - bf[0]) / bf[3])
    print(f"    {lbl_t:22s}: free dT={bf[1]:+.2f} nK (a={bf[2]:+.5f}, c2={bf[0]:.2f}) | "
          f"@-0.01525: dT={bcb[1]:+.2f} nK, z={z_cb_t:.2f}s | @-0.01515: dT={bxy[1]:+.2f} nK, z={z_xy_t:.2f}s")

# 3. Check HRT_quiet + t < 1e-7 with vs without the 6-bin 92 nK mode-switch bump [9e-9, 3.5e-8)!
print("\n================================================================================")
print("3. HRT_quiet FULL 8-DECADE FIT WITH / WITHOUT 92 nK MODE-SWITCH BUMP [9e-9, 3.5e-8)")
print("================================================================================")
m_no92 = ~((tt_q_all >= 9e-9) & (tt_q_all < 3.5e-8))
for name, tt, cc, ss in [
    ("HRT_quiet + all t<1e-7 (N=115)", tt_q_all, cc_q_all, ss_q_all),
    ("HRT_quiet + t<1e-7 excl [9e-9,3.5e-8) (N=109)", tt_q_all[m_no92], cc_q_all[m_no92], ss_q_all[m_no92]),
    ("Full dataset excl [9e-9,3.5e-8) (N=184)", t_all[~((t_all>=9e-9)&(t_all<3.5e-8))],
                                                cp_all[~((t_all>=9e-9)&(t_all<3.5e-8))],
                                                sig_all[~((t_all>=9e-9)&(t_all<3.5e-8))]),
]:
    o1 = fit_wegner_exact(tt, cc, ss, mode="M1_eq9")
    o1c = fit_wegner_exact(tt, cc, ss, mode="M1_eq9", fixed_alpha=alpha_CB)
    o3 = fit_wegner_exact(tt, cc, ss, mode="M3_scalefield")
    o3c = fit_wegner_exact(tt, cc, ss, mode="M3_scalefield", fixed_alpha=alpha_CB)
    z3 = math.sqrt(max(0, (o3c["chi2"] - o3["chi2"]) / (o3["chi2"] / o3["dof"])))
    print(f"  {name:48s}: M1={o1['alpha']:+.5f}±{o1['err_scaled']:.5f} (Dchi2={o1c['chi2']-o1['chi2']:5.1f}) | "
          f"M3={o3['alpha']:+.5f}±{o3['err_scaled']:.5f} (chi2={o3['chi2']:.1f}/{o3['dof']}, Dchi2={o3c['chi2']-o3['chi2']:4.2f}, {z3:.2f}s)")

# 4. GLS SENSITIVITY CHECK: STEP AT t < 1e-6 vs ARCHIVAL SEG-3 (< 13 uK) COVARIANCE
print("\n================================================================================")
print("4. GLS COVARIANCE SENSITIVITY: t < 1e-6 STEP vs ARCHIVAL < 13 uK SENSITIVITY")
print("================================================================================")
def build_full_gls_cov(t, cp, sig, s_seg2_pct, s_seg3_const_pct, s_seg3_lin_pct, pair_r=0.3770, t_cut=None):
    N = len(t)
    C = np.diag(sig ** 2)
    if pair_r > 0:
        for i in range(N - 1):
            if t[i] >= 1e-7 and abs(t[i+1] - t[i]) / t[i] < 0.003:
                cov_ij = pair_r * sig[i] * sig[i+1]
                C[i, i+1] = cov_ij; C[i+1, i] = cov_ij
    if t_cut is None:
        t_cut = t_null2
    v2 = ((t > t_null2) & (t <= t_null1)).astype(float) * cp
    C += ((s_seg2_pct / 100.0) ** 2) * np.outer(v2, v2)
    v30 = (t <= t_cut).astype(float) * cp
    v31 = np.where(t <= t_cut, (1.0 - t / t_cut) * cp, 0.0)
    C += ((s_seg3_const_pct / 100.0) ** 2) * np.outer(v30, v30)
    C += ((s_seg3_lin_pct / 100.0) ** 2) * np.outer(v31, v31)
    return C

for label, s2, s3c, s3l, tc in [
    ("Lipa claimed xcal (0.0075%, 0.0075%, 0%)", 0.0075, 0.0075, 0.0, t_null2),
    ("Step prior t < 1e-6 (0.0075%, 0.06%, 0%)", 0.0075, 0.06, 0.0, 1e-6),
    ("Step prior t < 1e-6 (0.0075%, 0.12%, 0%)", 0.0075, 0.12, 0.0, 1e-6),
    ("Archival <13 uK (0.01%, 0.06%, 0.12%)", 0.01, 0.06, 0.12, t_null2),
]:
    C = build_full_gls_cov(t_all, cp_all, sig_all, s2, s3c, s3l, pair_r=0.3770, t_cut=tc)
    o1 = fit_gls(t_all, cp_all, C, "M1_eq9")
    o1c = fit_gls(t_all, cp_all, C, "M1_eq9", fixed_alpha=alpha_CB)
    o3 = fit_gls(t_all, cp_all, C, "M3_scalefield")
    o3c = fit_gls(t_all, cp_all, C, "M3_scalefield", fixed_alpha=alpha_CB)
    z1 = math.sqrt(max(0, (o1c["chi2"] - o1["chi2"]) / (o1["chi2"] / o1["dof"])))
    z3 = math.sqrt(max(0, (o3c["chi2"] - o3["chi2"]) / (o3["chi2"] / o3["dof"])))
    print(f"  {label:46s} | M1: {o1['alpha']:+.5f}±{o1['err_scaled']:.5f} (D={o1c['chi2']-o1['chi2']:5.1f}, {z1:.1f}s) | "
          f"M3: {o3['alpha']:+.5f}±{o3['err_scaled']:.5f} (D={o3c['chi2']-o3['chi2']:4.1f}, {z3:.1f}s)")

# 5. Compute exact profile likelihood curves Delta_chi2(alpha) for plotting & summary JSON!
print("\n================================================================================")
print("5. COMPUTING EXACT PROFILE LIKELIHOOD CURVES Delta_chi2(alpha) FOR ALL MODELS")
print("================================================================================")
al_grid = np.linspace(-0.0170, -0.0105, 131)
profiles = {"alpha_grid": al_grid.tolist()}

def compute_profile(tt, cc, ss, mode, C=None):
    c2s = []
    for a in al_grid:
        if C is None:
            c2s.append(fit_wegner_exact(tt, cc, ss, mode=mode, fixed_alpha=float(a))["chi2"])
        else:
            c2s.append(fit_gls(tt, cc, C, mode=mode, fixed_alpha=float(a))["chi2"])
    c2s = np.array(c2s)
    return (c2s - c2s.min()).tolist(), float(c2s.min())

profiles["M1_full"], _ = compute_profile(t_all, cp_all, sig_all, "M1_eq9")
profiles["M2_full"], _ = compute_profile(t_all, cp_all, sig_all, "M2_scalefield")
profiles["M3_full"], _ = compute_profile(t_all, cp_all, sig_all, "M3_scalefield")
profiles["M3_t_ge_1e6"], _ = compute_profile(t_all[t_all>=1e-6], cp_all[t_all>=1e-6], sig_all[t_all>=1e-6], "M3_scalefield")
profiles["M3_quiet_ge1e7"], _ = compute_profile(tt_q_no, cc_q_no, ss_q_no, "M3_scalefield")
profiles["M3_quiet_all"], _ = compute_profile(tt_q_all, cc_q_all, ss_q_all, "M3_scalefield")
profiles["M3_noisy_all"], _ = compute_profile(tt_n_all, cc_n_all, ss_n_all, "M3_scalefield")
C_step1e6 = build_full_gls_cov(t_all, cp_all, sig_all, 0.0075, 0.12, 0.0, pair_r=0.3770, t_cut=1e-6)
profiles["M3_GLS_step1e6"], _ = compute_profile(t_all, cp_all, sig_all, "M3_scalefield", C=C_step1e6)

with open(os.path.join(BASE_DIR, "profile_likelihoods.json"), "w") as f:
    json.dump(profiles, f, indent=1)
print("Saved profile_likelihoods.json")

# 6. Direct vector-EPS extraction of Fig. 20 (20vardev.eps) historical ground datasets at t >= 5e-3
eps20_path = os.path.join(BASE_DIR, "raw_eps", "20vardev.eps")
if os.path.exists(eps20_path):
    import re
    print("\n================================================================================")
    print("6. FIG. 20 (20vardev.eps) HISTORICAL GROUND-DATA SPREAD AT t >= 5e-3")
    print("================================================================================")
    txt20 = open(eps20_path, "r", errors="ignore").read()
    pat20 = re.compile(r'(\d+)\s+(\d+)\s+M\s+((?:-?\d+\s+-?\d+\s+R\s+)+)F')
    pts20 = []
    for m20 in pat20.finditer(txt20):
        x0, y0 = int(m20.group(1)), int(m20.group(2))
        st = [int(v) for v in re.findall(r'-?\d+', m20.group(3))]
        xs, ys = [x0], [y0]; cx, cy = x0, y0
        for k in range(0, len(st), 2):
            cx += st[k]; cy += st[k + 1]; xs.append(cx); ys.append(cy)
        pts20.append((0.5 * (min(xs) + max(xs)), 0.5 * (min(ys) + max(ys))))
    for pname, y0, ymid, y1 in [
        ("a: Fairbank 1957", 15736, 17313, 18891),
        ("b: Ahlers 1971", 12369, 13894, 15419),
        ("c: Gasparini & Moldover 1975", 9003, 10528, 12052),
    ]:
        sub20 = [(x, y) for x, y in pts20 if y0 <= y <= y1]
        xs = np.array([p[0] for p in sub20]); ys = np.array([p[1] for p in sub20])
        ts20 = 10.0 ** (-8.0 + (xs - 2664.0) / ((12824.0 - 2664.0) / 6.0))
        dv20 = 10.0 * (ys - ymid) / (y1 - ymid)
        mh = ts20 >= 5e-3
        print(f"  {pname:28s} (t>=5e-3, n={int(np.sum(mh)):2d}, t_max={ts20.max():.3e}): "
              f"mean={dv20[mh].mean():+.2f}%, range=[{dv20[mh].min():+.2f}%, {dv20[mh].max():+.2f}%], std={dv20[mh].std():.2f}%")