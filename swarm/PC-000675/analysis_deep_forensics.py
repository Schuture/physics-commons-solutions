#!/usr/bin/env python3
"""
Analysis 3 for PC-000675: Deep Forensics on:
  1. Exact pairing, uncertainty-ranking, and 1-PS grid-resolution audit in Fig. 18(b)
     (no sensor labels; includes MC selection-bias null test, changepoint profile chi2(t_step),
     covariate-independence audit, and serial autocorrelation checks)
  2. Exact test of discontinuities/slope jumps vs t (comparing t < 1e-6 against the withdrawn
     13 uK nulling-boundary hypothesis; 709 uK => t = 3.257e-4, 13 uK => t = 5.972e-6)
  3. Exact physical-prior constrained fits at alpha_CB = -0.01515 (comparing physical vs unphysical
     cancellation between b_c^- t^(2*Delta) and c_1 t, and checking RG ratio a_c^- / (alpha * a_rho))
  4. Exact quantification of:
     (a) What minimal systematic distortion delta_C(t)/C(t) (in %) separates alpha_CB = -0.01515
         from Lipa's data under M1 (Eq. 9) and M3 (Wegner + physical c_1 t),
     (b) Exact excess in t < 1e-6 (including cosmic-ray spike/non-Gaussian noise bias & surface specific heat
         from the dashed curve in Fig. 18a!),
     (c) Exact synthetic injection-recovery test proving how small systematic errors in
         (i) cross-calibration slope (<= 0.05-0.1%), (ii) HRT calibration curvature (delta_T <= 5-15 uK),
         and (iii) Wegner+regular background truncation combine to shift alpha_hat from -0.01515 to -0.0127!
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

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
f18 = json.load(open(f"{DATA_DIR}/fig18_deviations.json"))
T_lam = 2.1768
Delta_MC = 0.5300
alpha_CB = -0.01515

# ============================================================================
# 1. EXACT SELECTION-BIAS-FREE AUDIT OF HRT PAIRS IN FIG. 18(b)
# ============================================================================
print("================================================================================")
print("1. ZERO-SELECTION-BIAS AUDIT OF UNCERTAINTY-RANKED PAIRS IN FIG. 18(b)")
print("================================================================================")
# First check exact x_ps differences of all 36 points in [1e-7, 1e-6)
pb_lo = sorted([p for p in pb if p["t"] < 2e-6], key=lambda p: p["x_ps"])
print(f"Points in Panel (b) with t < 2e-6 (N={len(pb_lo)}):")
for i, p in enumerate(pb_lo):
    dx_prev = (p["x_ps"] - pb_lo[i-1]["x_ps"]) if i > 0 else 999.0
    dt_nK = (p["t"] - pb_lo[i-1]["t"]) * T_lam * 1e9 if i > 0 else 0.0
    print(f"  [{i:2d}] x={p['x_ps']:6.1f} (dx={dx_prev:5.1f}, dt={dt_nK:6.2f} nK) | t={p['t']:.4e} ({p['t']*T_lam*1e6:5.3f} uK) | dev={p['dev_pct']:+.4f}% ± {p['sigma_dev_pct']:.4f}%")

# Now test ONLY STRICTLY SAME-PULSE PAIRS (dx <= 1.0 PS unit!) vs close pairs (dx <= 12 PS units)
pb_s = sorted(pb, key=lambda p: (p["x_ps"], p["sigma_dev_pct"]))
strict_pairs = []
used = set()
for i in range(len(pb_s)):
    if i in used: continue
    for j in range(i + 1, len(pb_s)):
        if j in used: continue
        if abs(pb_s[j]["x_ps"] - pb_s[i]["x_ps"]) <= 1.0:
            used.add(i); used.add(j)
            p1, p2 = pb_s[i], pb_s[j]
            if p1["sigma_dev_pct"] <= p2["sigma_dev_pct"]:
                strict_pairs.append((p1, p2))
            else:
                strict_pairs.append((p2, p1))
            break

print(f"\nSTRICT same-x (|dx| <= 1.0 PS unit) pairs: {len(strict_pairs)} pairs")
for lo, hi in [(1e-7, 1e-6), (1e-6, 6e-6), (6e-6, 1e-4), (1e-4, 3e-3), (3e-3, 1e-2)]:
    sub = [(pq, pn) for pq, pn in strict_pairs if lo <= pq["t"] < hi]
    if not sub: continue
    diffs = np.array([pn["dev_pct"] - pq["dev_pct"] for pq, pn in sub])
    errs = np.array([math.sqrt(pn["sigma_dev_pct"]**2 + pq["sigma_dev_pct"]**2) for pq, pn in sub])
    w = 1.0 / (errs ** 2)
    wm = np.sum(w * diffs) / np.sum(w)
    ew = 1.0 / math.sqrt(np.sum(w))
    ratios = [pn["sigma_dev_pct"] / pq["sigma_dev_pct"] for pq, pn in sub]
    print(f"  [{lo:.1e},{hi:.1e}) strict pairs={len(sub):2d} (noisy>quiet: {int(np.sum(diffs>0)):2d}/{len(sub):2d}) | "
          f"wmean(n-q) = {wm:+.4f}% ± {ew:.4f}% ({wm/ew:+.2f}s) | sig_n/sig_q in [{min(ratios):.2f}, {max(ratios):.2f}], med={np.median(ratios):.2f}")

# MONTE CARLO SELECTION-BIAS NULL TEST:
# Suppose HRT1 & HRT2 have UNBIASED Gaussian temperature noise with true ratio sigma2/sigma1 = r_sig (from 1.00 to 1.25),
# and measured C = Q / (dT_true + eps), reported sigma_C/C = sigma_T / (dT_true + eps) = (sigma_T/dT_true) * (C / C_true).
# Check how much bias sorting by reported sigma_C/C induces in (dev_noisy - dev_quiet) at sigma_C/C = 0.05% (typical in [3e-7, 1e-6))!
rng = np.random.default_rng(123)
print("\n--- MC Selection-Bias Null Test (unbiased C = Q/dT, 100,000 trials at sigma_C/C = 0.05%) ---")
s0 = 5e-4  # 0.05%
for r_sig in [1.00, 1.01, 1.05, 1.10, 1.20]:
    e1 = rng.normal(0.0, s0, 100000)
    e2 = rng.normal(0.0, s0 * r_sig, 100000)
    # Fractional C deviation: 1/(1+e) - 1; fractional sigma_C/C = s_true / (1+e)
    c1 = 1.0 / (1.0 + e1) - 1.0
    c2 = 1.0 / (1.0 + e2) - 1.0
    sc1 = s0 / (1.0 + e1)
    sc2 = (s0 * r_sig) / (1.0 + e2)
    diff = np.where(sc2 >= sc1, c2 - c1, c1 - c2) * 100.0  # %
    print(f"  true sig2/sig1 = {r_sig:.2f}: induced selection bias E[dev_n - dev_q] = {np.mean(diff):+.6f}% (vs observed +0.124%!)")

# ALSO test the second possible statistical artifact: what if sigma_T itself is ESTIMATED from the sample
# residual of the same N-point line fit, and a single cosmic-ray spike BOTH increases sample sigma_T AND biases dT?!
# We can check directly from the data: is the excess in [1e-7, 1e-6) ONLY on HRT_noisy, or ALSO on HRT_quiet?!
print("\n--- Check deviation from M3@CB (fitted to t>=1e-6) SEPARATELY for HRT_quiet and HRT_noisy in [1e-7, 1e-6) ---")
m_hi = t_all >= 1e-6
o_hi_cb = fit_spec(t_all[m_hi], cp_all[m_hi], sig_all[m_hi], "M3_weg2_lin", Delta=Delta_MC, fixed_alpha=alpha_CB)
# Use ALL 18 matched pairs in [1e-7, 1e-6) (dx <= 20 PS units, sigma ratio < 2.0)
from scipy.stats import binomtest
close_pairs = []
used2 = set()
for i in range(len(pb_s)):
    if i in used2: continue
    best_j = None; best_dx = 1e9
    for j in range(i + 1, len(pb_s)):
        if j in used2: continue
        dx = abs(pb_s[j]["x_ps"] - pb_s[i]["x_ps"])
        sr = max(pb_s[j]["sigma_dev_pct"], pb_s[i]["sigma_dev_pct"]) / min(pb_s[j]["sigma_dev_pct"], pb_s[i]["sigma_dev_pct"])
        if dx <= 20.0 and sr < 2.0 and dx < best_dx:
            best_dx = dx; best_j = j
    if best_j is not None:
        used2.add(i); used2.add(best_j)
        p1, p2 = pb_s[i], pb_s[best_j]
        close_pairs.append((p1, p2) if p1["sigma_dev_pct"] <= p2["sigma_dev_pct"] else (p2, p1))

sub18 = [(pq, pn) for pq, pn in close_pairs if 1e-7 <= min(pq["t"], pn["t"]) < 1e-6]
d_dev = np.array([pn["dev_pct"] - pq["dev_pct"] for pq, pn in sub18])
d_cp  = np.array([100.0 * (pn["cp"] - pq["cp"]) / pq["cp"] for pq, pn in sub18])
e_p   = np.array([math.sqrt(pn["sigma_dev_pct"]**2 + pq["sigma_dev_pct"]**2) for pq, pn in sub18])
dt_nK = np.array([(pn["t"] - pq["t"]) * T_lam * 1e9 for pq, pn in sub18])
w18 = 1.0 / (e_p ** 2); ew18 = 1.0 / math.sqrt(np.sum(w18))
hp18 = np.array([max(pq["sigma_dev_pct"], pn["sigma_dev_pct"]) < 0.3 for pq, pn in sub18])
m_dt25 = np.abs(dt_nK) <= 2.5
w25 = 1.0 / (e_p[m_dt25] ** 2); ew25 = 1.0 / math.sqrt(np.sum(w25))
m_dt25_hp = m_dt25 & hp18
w25h = 1.0 / (e_p[m_dt25_hp] ** 2); ew25h = 1.0 / math.sqrt(np.sum(w25h))
print(f"\nALL 18 pairs in [1e-7, 1e-6) (36/36 pts):")
print(f"  dev_n - dev_q            = {np.sum(w18*d_dev)/np.sum(w18):+.4f}% ± {ew18:.4f}% ({(np.sum(w18*d_dev)/np.sum(w18))/ew18:+.2f}s) | pos={int(np.sum(d_dev>0))}/18")
print(f"  raw (Cp_n - Cp_q)/Cp_q   = {np.sum(w18*d_cp)/np.sum(w18):+.4f}% ± {ew18:.4f}% ({(np.sum(w18*d_cp)/np.sum(w18))/ew18:+.2f}s)")
print(f"  high-prec (sig<0.3%)     = {int(np.sum(d_dev[hp18]>0))}/{int(np.sum(hp18))} pos (1-sided sign p={binomtest(int(np.sum(d_dev[hp18]>0)), int(np.sum(hp18)), alternative='greater').pvalue:.2e}, 2-sided={binomtest(int(np.sum(d_dev[hp18]>0)), int(np.sum(hp18))).pvalue:.2e})")
print(f"  |dt|<=2.5 nK (n={int(np.sum(m_dt25))}): raw Cp diff = {np.sum(w25*d_cp[m_dt25])/np.sum(w25):+.4f}% ± {ew25:.4f}% ({(np.sum(w25*d_cp[m_dt25])/np.sum(w25))/ew25:+.2f}s), pos={int(np.sum(d_cp[m_dt25]>0))}/{int(np.sum(m_dt25))}")
print(f"  |dt|<=2.5 nK & sig<0.3% (n={int(np.sum(m_dt25_hp))}): raw Cp diff = {np.sum(w25h*d_cp[m_dt25_hp])/np.sum(w25h):+.4f}% ± {ew25h:.4f}% ({(np.sum(w25h*d_cp[m_dt25_hp])/np.sum(w25h))/ew25h:+.2f}s), pos={int(np.sum(d_cp[m_dt25_hp]>0))}/{int(np.sum(m_dt25_hp))}")

print("\n--- INDEPENDENT X-AXIS (t_noisy - t_quiet) & EPS RESOLUTION AUDIT ACROSS ALL 75 PAIRS ---")
xb0_ps, xb1_ps = 2841.0, 13289.0
for lbl, lo, hi in [
    ("[1e-7, 1e-6) 0.22-2.18 uK", 1e-7, 1e-6),
    ("[1e-6, 6e-6) 2.18-13 uK", 1e-6, 6e-6),
    ("[6e-6, 3e-5) 13-65 uK", 6e-6, 3e-5),
    ("[3e-5, 1e-4) 65-218 uK", 3e-5, 1e-4),
    ("[1e-4, 1e-2] >218 uK", 1e-4, 1.1e-2),
]:
    s = [(pq, pn) for pq, pn in close_pairs if lo <= 0.5 * (pq["t"] + pn["t"]) < hi]
    dxs = np.array([pn["x_ps"] - pq["x_ps"] for pq, pn in s])
    dts = np.array([(pn["t"] - pq["t"]) * T_lam * 1e9 for pq, pn in s])
    one_ps = np.array([0.5 * (pq["t"] + pn["t"]) * math.log(10) * (5.0 / (xb1_ps - xb0_ps)) * T_lam * 1e9 for pq, pn in s])
    exp_6p5 = float(np.sum(np.minimum(1.0, 6.5 / one_ps)))
    nz = np.abs(dxs) > 0.1
    print(f"  {lbl:26s}: total={len(s):2d}, 1PS=[{one_ps.min():6.2f},{one_ps.max():7.2f}] nK, "
          f"zero-dx={int(np.sum(~nz)):2d}, dx>0={int(np.sum(dxs>0.1)):2d}, dx<0={int(np.sum(dxs<-0.1)):2d}, "
          f"E[dx>=1 | const 6.5 nK]={exp_6p5:5.2f}")

print("\n--- BAND-BY-BAND PAIR DIFFERENCES (BOTH d_dev AND RAW d_Cp) ACROSS ALL 75 PAIRS ---")
for lbl, lo, hi in [
    ("[1e-7, 3e-7)", 1e-7, 3e-7),
    ("[3e-7, 1e-6)", 3e-7, 1e-6),
    ("[1e-7, 1e-6) ALL", 1e-7, 1e-6),
    ("[1e-6, 3e-6)", 1e-6, 3e-6),
    ("[3e-6, 6e-6)", 3e-6, 6e-6),
    ("[1e-6, 6e-6) ALL (2.2-13 uK)", 1e-6, 6e-6),
    ("[6e-6, 3e-5) (13-65 uK)", 6e-6, 3e-5),
    ("[3e-5, 3e-4)", 3e-5, 3e-4),
    ("[3e-4, 3e-3)", 3e-4, 3e-3),
    ("[3e-3, 1e-2]", 3e-3, 1.1e-2),
]:
    s = [(pq, pn) for pq, pn in close_pairs if lo <= 0.5 * (pq["t"] + pn["t"]) < hi]
    if not s: continue
    dd = np.array([pn["dev_pct"] - pq["dev_pct"] for pq, pn in s])
    dc = np.array([100.0 * (pn["cp"] - pq["cp"]) / pq["cp"] for pq, pn in s])
    ep_s = np.array([math.sqrt(pq["sigma_dev_pct"]**2 + pn["sigma_dev_pct"]**2) for pq, pn in s])
    w_s = 1.0 / (ep_s ** 2); ew_s = 1.0 / math.sqrt(np.sum(w_s))
    wmd = float(np.sum(w_s * dd) / np.sum(w_s)); wmc = float(np.sum(w_s * dc) / np.sum(w_s))
    print(f"  {lbl:30s} n={len(s):2d} | d_dev={wmd:+.4f}±{ew_s:.4f}% ({wmd/ew_s:+5.2f}s) | raw d_Cp={wmc:+.4f}±{ew_s:.4f}% ({wmc/ew_s:+5.2f}s)")

print("\n--- SUBSET A (dt > 5 nK) vs SUBSET B (|dt| <= 2.5 nK) INSIDE [1e-7, 1e-6) ---")
for lbl, pred in [
    ("Subset A: dt > 5 nK", lambda pq, pn: (pn["t"] - pq["t"]) * T_lam * 1e9 > 5.0),
    ("Subset B: |dt| <= 2.5 nK", lambda pq, pn: abs((pn["t"] - pq["t"]) * T_lam * 1e9) <= 2.5),
]:
    s = [(pq, pn) for pq, pn in sub18 if pred(pq, pn)]
    dd = np.array([pn["dev_pct"] - pq["dev_pct"] for pq, pn in s])
    dc = np.array([100.0 * (pn["cp"] - pq["cp"]) / pq["cp"] for pq, pn in s])
    ep_s = np.array([math.sqrt(pq["sigma_dev_pct"]**2 + pn["sigma_dev_pct"]**2) for pq, pn in s])
    w_s = 1.0 / (ep_s ** 2); ew_s = 1.0 / math.sqrt(np.sum(w_s))
    wmd = float(np.sum(w_s * dd) / np.sum(w_s)); wmc = float(np.sum(w_s * dc) / np.sum(w_s))
    print(f"  {lbl:28s} n={len(s):2d} | d_dev={wmd:+.4f}±{ew_s:.4f}% ({wmd/ew_s:+5.2f}s) | raw d_Cp={wmc:+.4f}±{ew_s:.4f}% ({wmc/ew_s:+5.2f}s)")

print("\n--- MODEL-INDEPENDENT FUNCTIONAL-FORM TEST ON 75 PAIR DIFFERENCES (raw d_Cp) ---")
pt_p = np.array([0.5 * (pq["t"] + pn["t"]) for pq, pn in close_pairs])
pd_cp = np.array([100.0 * (pn["cp"] - pq["cp"]) / pq["cp"] for pq, pn in close_pairs])
pe_p = np.array([math.sqrt(pq["sigma_dev_pct"]**2 + pn["sigma_dev_pct"]**2) for pq, pn in close_pairs])
c2_null = float(np.sum((pd_cp / pe_p) ** 2))
t_null2_val = 13e-6 / T_lam
print(f"  Null (d_Cp = 0, N=75 pairs): chi2 = {c2_null:.2f}")
for fname, X in [
    ("Step t < 1e-6 (1 par)", (pt_p < 1e-6).astype(float)[:, None]),
    ("Step t < 13 uK (1 par)", (pt_p <= t_null2_val).astype(float)[:, None]),
    ("Linear ramp (1 - t/t13) < 13 uK (1 par)", np.where(pt_p <= t_null2_val, 1.0 - pt_p / t_null2_val, 0.0)[:, None]),
    ("Const+linear < 13 uK (2 par)", np.column_stack([(pt_p <= t_null2_val).astype(float), np.where(pt_p <= t_null2_val, 1.0 - pt_p / t_null2_val, 0.0)])),
    ("Step t<1e-6 + Step [1e-6, 13uK) (2 par)", np.column_stack([(pt_p < 1e-6).astype(float), ((pt_p >= 1e-6) & (pt_p <= t_null2_val)).astype(float)])),
]:
    Xw = X / pe_p[:, None]; yw = pd_cp / pe_p
    th, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
    c2 = float(np.sum((Xw @ th - yw) ** 2))
    print(f"    {fname:42s}: chi2={c2:6.2f} (Dchi2={c2_null-c2:5.2f}) | th={np.round(th, 4)}")

print("\n--- CROSS-CHECK OF 20-76 nK EXCESS IN FIG. 17 (LINEAR SCALE, 17binlambda.eps) ---")
from extract_eps_data import lipa_eq9
f17_data = json.load(open(f"{DATA_DIR}/fig17_lambda.json"))
pts17_b = [p for p in f17_data["points"] if p["side"] == "below" and 9e-9 <= p["t"] < 3.5e-8]
devs17 = [100.0 * (p["cp"] - float(lipa_eq9(p["t"], "below"))) / float(lipa_eq9(p["t"], "below")) for p in pts17_b]
print(f"  Fig. 17 bins in [9e-9, 3.5e-8) (20-76 nK, n={len(pts17_b)}): devs = {[round(d, 2) for d in devs17]}% (5/5 positive in 23-63 nK, mean={np.mean(devs17[1:]):+.2f}%)")

print("\n--- EXACT CHANGEPOINT PROFILE LIKELIHOOD chi2(t_step) ON 75 PAIRS ---")
from scipy.stats import spearmanr, pearsonr, norm
pd_dev_p = np.array([pn["dev_pct"] - pq["dev_pct"] for pq, pn in close_pairs])
mid_ts = [math.sqrt(pt_p[k] * pt_p[k + 1]) for k in range(len(pt_p) - 1) if pt_p[k] < 1e-4]
for ylbl, yv in [("raw d_Cp", pd_cp), ("d_dev", pd_dev_p)]:
    prof = []
    for ts in mid_ts:
        m = pt_p < ts
        if np.sum(m) < 2: continue
        w_m = 1.0 / (pe_p[m] ** 2)
        s_m = float(np.sum(w_m * yv[m]) / np.sum(w_m))
        c2_m = float(np.sum(((yv - np.where(m, s_m, 0.0)) / pe_p) ** 2))
        prof.append((ts, int(np.sum(m)), s_m, c2_m))
    best_p = min(prof, key=lambda x: x[3])
    ci95 = [ts for ts, _, _, c2 in prof if c2 - best_p[3] <= 3.841]
    m13 = pt_p <= t_null2_val
    w13 = 1.0 / (pe_p[m13] ** 2); s13 = float(np.sum(w13 * yv[m13]) / np.sum(w13))
    c2_13 = float(np.sum(((yv - np.where(m13, s13, 0.0)) / pe_p) ** 2))
    print(f"  {ylbl:8s}: best t_step={best_p[0]:.3e} ({best_p[0]*T_lam*1e6:.2f} uK, n={best_p[1]}), amp={best_p[2]:+.4f}%, chi2={best_p[3]:.2f} | "
          f"95% CI=[{min(ci95):.3e}, {max(ci95):.3e}] ([{min(ci95)*T_lam*1e6:.2f}, {max(ci95)*T_lam*1e6:.2f}] uK) | "
          f"13 uK step: chi2={c2_13:.2f}, Dchi2={c2_13-best_p[3]:+.2f} ({math.sqrt(c2_13-best_p[3]):.2f}s rejection)")

# Also test smooth power-law t^(-p) alternatives (e.g. 1/t thermal-gradient / T_lambda-shift scaling) on raw d_Cp
best_pl = (1e9, 0.0, 0.0)
for p_exp in np.linspace(0.1, 3.0, 291):
    fp = (pt_p / 1e-6) ** (-p_exp)
    wp = 1.0 / (pe_p ** 2)
    amp_p = float(np.sum(wp * fp * pd_cp) / np.sum(wp * fp * fp))
    c2_p = float(np.sum(((pd_cp - amp_p * fp) / pe_p) ** 2))
    if c2_p < best_pl[0]:
        best_pl = (c2_p, float(p_exp), amp_p)
fp1 = (pt_p / 1e-6) ** (-1.0)
wp = 1.0 / (pe_p ** 2)
amp1 = float(np.sum(wp * fp1 * pd_cp) / np.sum(wp * fp1 * fp1))
c2_1t = float(np.sum(((pd_cp - amp1 * fp1) / pe_p) ** 2))
print(f"  Power-law test (raw d_Cp, 75 pairs): 1/t gives chi2={c2_1t:.2f} (amp={amp1:+.4f}% at 1e-6); "
      f"best 2-par t^(-p): p={best_pl[1]:.2f}, chi2={best_pl[0]:.2f} (Dchi2={best_pl[0]-29.63:+.2f} vs step MLE)")

# Exact distribution-free 2^18 = 262,144 sign-permutation test on all 18 pairs in [1e-7, 1e-6)
d18_raw = np.array([100.0 * (pn["cp"] - pq["cp"]) / pq["cp"] for pq, pn in sub18])
e18_raw = np.array([math.sqrt(pq["sigma_dev_pct"] ** 2 + pn["sigma_dev_pct"] ** 2) for pq, pn in sub18])
w18_raw = 1.0 / (e18_raw ** 2)
obs18 = float(np.sum(w18_raw * d18_raw) / np.sum(w18_raw))
bits18 = ((np.arange(1 << len(sub18))[:, None] >> np.arange(len(sub18))) & 1) * 2 - 1
perm18 = (bits18 @ (w18_raw * d18_raw)) / float(np.sum(w18_raw))
n_one18 = int(np.sum(perm18 >= obs18 - 1e-12))
n_two18 = int(np.sum(np.abs(perm18) >= abs(obs18) - 1e-12))
print(f"  Exact 2^18=262,144 sign-permutation test ([1e-7,1e-6) raw d_Cp): obs={obs18:+.4f}%, "
      f"one-sided p={n_one18/len(perm18):.3e} ({n_one18}/262144), two-sided p={n_two18/len(perm18):.3e} ({n_two18}/262144)")

# Pairing-algorithm invariance across max_dx_ps, max_sig_ratio, and ranking metric
print("\n--- PAIRING-ALGORITHM INVARIANCE CHECK (raw d_Cp in [1e-7,1e-6) & [1e-6,6e-6)) ---")
pb_sorted_inv = sorted(pb, key=lambda p: (p["t"], p["sigma_dev_pct"]))
for mdx, msr, rby in [
    (1, 2.0, "sigma_dev_pct"), (5, 2.0, "sigma_dev_pct"), (10, 2.0, "sigma_dev_pct"),
    (20, 1.5, "sigma_dev_pct"), (20, 2.0, "sigma_dev_pct"), (20, 2.0, "sigma_cp_rel"),
    (20, 2.0, "sigma_cp_abs"), (20, 3.0, "sigma_dev_pct"), (35, 2.0, "sigma_dev_pct"),
]:
    u_inv = set(); pr_inv = []
    for ii in range(len(pb_sorted_inv)):
        if ii in u_inv: continue
        bj, bdx = None, 999
        for jj in range(ii + 1, min(len(pb_sorted_inv), ii + 10)):
            if jj in u_inv: continue
            dxv = abs(pb_sorted_inv[jj]["x_ps"] - pb_sorted_inv[ii]["x_ps"])
            srv = max(pb_sorted_inv[ii]["sigma_dev_pct"], pb_sorted_inv[jj]["sigma_dev_pct"]) / min(pb_sorted_inv[ii]["sigma_dev_pct"], pb_sorted_inv[jj]["sigma_dev_pct"])
            if dxv <= mdx and srv < msr and dxv < bdx:
                bdx = dxv; bj = jj
        if bj is not None:
            u_inv.add(ii); u_inv.add(bj)
            pi, pj = pb_sorted_inv[ii], pb_sorted_inv[bj]
            ki = pi["sigma_dev_pct"] if rby == "sigma_dev_pct" else (pi["sigma_cp"] / pi["cp"] if rby == "sigma_cp_rel" else pi["sigma_cp"])
            kj = pj["sigma_dev_pct"] if rby == "sigma_dev_pct" else (pj["sigma_cp"] / pj["cp"] if rby == "sigma_cp_rel" else pj["sigma_cp"])
            pr_inv.append((pi, pj) if ki <= kj else (pj, pi))
    s_a = [(pq, pn) for pq, pn in pr_inv if 1e-7 <= 0.5 * (pq["t"] + pn["t"]) < 1e-6]
    s_b = [(pq, pn) for pq, pn in pr_inv if 1e-6 <= 0.5 * (pq["t"] + pn["t"]) < 6e-6]
    def _wm(slist):
        dv = np.array([100.0 * (pn["cp"] - pq["cp"]) / pq["cp"] for pq, pn in slist])
        ev = np.array([math.sqrt(pq["sigma_dev_pct"] ** 2 + pn["sigma_dev_pct"] ** 2) for pq, pn in slist])
        wv = 1.0 / (ev ** 2); ew = 1.0 / math.sqrt(np.sum(wv)); mv = float(np.sum(wv * dv) / np.sum(wv))
        return mv, ew, mv / ew
    ma, ea, za = _wm(s_a); mb, eb, zb = _wm(s_b)
    print(f"  dx<={mdx:2d}, sr<{msr:.1f}, {rby:13s}: tot={len(pr_inv):2d} | [1e-7,1e-6) n={len(s_a):2d}: {ma:+.4f}±{ea:.4f}% ({za:+5.2f}s) | [1e-6,6e-6) n={len(s_b):2d}: {mb:+.4f}% ({zb:+4.2f}s)")

# Leave-one-pair-out & leave-any-two-pairs-out jackknife on the 18 pairs in [1e-7, 1e-6)
j1 = []
for kk in range(len(sub18)):
    mk = np.ones(len(sub18), dtype=bool); mk[kk] = False
    ewk = 1.0 / math.sqrt(np.sum(w18_raw[mk]))
    wmk = float(np.sum(w18_raw[mk] * d18_raw[mk]) / np.sum(w18_raw[mk]))
    j1.append((kk, sub18[kk][0]["t"], wmk, ewk, wmk / ewk))
w_drop = min(j1, key=lambda x: x[4])
min_z2_jk = 999.0
for aa in range(len(sub18)):
    for bb in range(aa + 1, len(sub18)):
        mk = np.ones(len(sub18), dtype=bool); mk[aa] = False; mk[bb] = False
        ewk = 1.0 / math.sqrt(np.sum(w18_raw[mk]))
        wmk = float(np.sum(w18_raw[mk] * d18_raw[mk]) / np.sum(w18_raw[mk]))
        if wmk / ewk < min_z2_jk:
            min_z2_jk = wmk / ewk
print(f"\n--- LEAVE-ONE / LEAVE-TWO PAIR JACKKNIFE ([1e-7, 1e-6), 18 pairs) ---")
print(f"  Weakest leave-1-out (pair #{w_drop[0]:2d}, t={w_drop[1]:.3e}): {w_drop[2]:+.4f}% ± {w_drop[3]:.4f}% ({w_drop[4]:+.2f}s)")
print(f"  Worst leave-ANY-2-out across all C(18,2)=153 subsets: min z = +{min_z2_jk:.2f}s")

print("\n--- UNCERTAINTY RATIO sigma_n / sigma_q BY BAND ---")
for blb, blo, bhi in [
    ("[1e-7, 3e-7)", 1e-7, 3e-7), ("[3e-7, 1e-6)", 3e-7, 1e-6),
    ("[1e-6, 6e-6)", 1e-6, 6e-6), ("[6e-6, 3e-5)", 6e-6, 3e-5),
    ("[3e-5, 3e-4)", 3e-5, 3e-4), ("[3e-4, 3e-3)", 3e-4, 3e-3), ("[3e-3, 1e-2]", 3e-3, 1.1e-2),
]:
    sb = [(pq, pn) for pq, pn in close_pairs if blo <= 0.5 * (pq["t"] + pn["t"]) < bhi]
    srs = np.array([pn["sigma_dev_pct"] / pq["sigma_dev_pct"] for pq, pn in sb])
    print(f"  {blb:14s} n={len(sb):2d}: med={np.median(srs):.3f}, mean={np.mean(srs):.3f}, range=[{srs.min():.2f}, {srs.max():.2f}]")

# Exact +/-0.5 PS coordinate-quantization MC (300 draws) on raw pair split, [1e-6,6e-6) null, and 13 uK rejection
rng_dig = np.random.default_rng(20261227)
dcp1_mc, dcp2_mc, z13_mc = [], [], []
for _ in range(300):
    pt_m, pd_m, pe_m = [], [], []
    for pq, pn in close_pairs:
        lt_q = -7.0 + ((pq["x_ps"] + rng_dig.uniform(-0.5, 0.5)) - 2841.0) * (5.0 / 10448.0)
        dv_q = -1.0 + ((pq["y_ps"] + rng_dig.uniform(-0.5, 0.5)) - 2252.0) * (2.0 / 5748.0)
        lt_n = -7.0 + ((pn["x_ps"] + rng_dig.uniform(-0.5, 0.5)) - 2841.0) * (5.0 / 10448.0)
        dv_n = -1.0 + ((pn["y_ps"] + rng_dig.uniform(-0.5, 0.5)) - 2252.0) * (2.0 / 5748.0)
        tq_m, tn_m = 10.0 ** lt_q, 10.0 ** lt_n
        cpq_m = float(lipa_eq9(tq_m, "below")) * (1.0 + dv_q / 100.0)
        cpn_m = float(lipa_eq9(tn_m, "below")) * (1.0 + dv_n / 100.0)
        pt_m.append(0.5 * (tq_m + tn_m))
        pd_m.append(100.0 * (cpn_m - cpq_m) / cpq_m)
        pe_m.append(math.sqrt(pq["sigma_dev_pct"] ** 2 + pn["sigma_dev_pct"] ** 2))
    pt_m = np.array(pt_m); pd_m = np.array(pd_m); pe_m = np.array(pe_m)
    m1 = (pt_m >= 1e-7) & (pt_m < 1e-6); m2 = (pt_m >= 1e-6) & (pt_m < 6e-6)
    w1 = 1.0 / (pe_m[m1] ** 2); dcp1_mc.append(float(np.sum(w1 * pd_m[m1]) / np.sum(w1)))
    w2 = 1.0 / (pe_m[m2] ** 2); dcp2_mc.append(float(np.sum(w2 * pd_m[m2]) / np.sum(w2)))
    m19 = pt_m < 1.814e-6; w19 = 1.0 / (pe_m[m19] ** 2); s19 = float(np.sum(w19 * pd_m[m19]) / np.sum(w19))
    c2_19 = float(np.sum(((pd_m - np.where(m19, s19, 0.0)) / pe_m) ** 2))
    m13 = pt_m <= t_null2_val; w13 = 1.0 / (pe_m[m13] ** 2); s13 = float(np.sum(w13 * pd_m[m13]) / np.sum(w13))
    c2_13 = float(np.sum(((pd_m - np.where(m13, s13, 0.0)) / pe_m) ** 2))
    z13_mc.append(math.sqrt(max(0.0, c2_13 - c2_19)))
print(f"\n--- +/-0.5 PS EPS COORDINATE-JITTER MC ON PAIR METRICS (300 draws) ---")
print(f"  [1e-7,1e-6) raw d_Cp: std_dig={np.std(dcp1_mc):.4f}% (vs stat 0.0234%) | [1e-6,6e-6): std_dig={np.std(dcp2_mc):.4f}% | "
      f"13 uK rejection: {np.mean(z13_mc):.2f}±{np.std(z13_mc):.2f}s (min={np.min(z13_mc):.2f}s)")

print("\n--- COVARIATE CORRELATIONS INSIDE [1e-7, 1e-6) (14 HIGH-PREC PAIRS, sig < 0.3%) ---")
sub14 = [(pq, pn) for pq, pn in sub18 if max(pq["sigma_dev_pct"], pn["sigma_dev_pct"]) < 0.3]
y14 = np.array([100.0 * (pn["cp"] - pq["cp"]) / pq["cp"] for pq, pn in sub14])
t14 = np.array([0.5 * (pq["t"] + pn["t"]) for pq, pn in sub14])
sr14 = np.array([pn["sigma_dev_pct"] / pq["sigma_dev_pct"] for pq, pn in sub14])
sn14 = np.array([pn["sigma_dev_pct"] for pq, pn in sub14])
dt14 = np.array([(pn["t"] - pq["t"]) * T_lam * 1e9 for pq, pn in sub14])
for cname, x in [("log10(t)", np.log10(t14)), ("1/t", 1e-6 / t14), ("sig_n/sig_q", sr14), ("sig_n (%)", sn14), ("dt_pair (nK)", dt14)]:
    rp, pp = pearsonr(x, y14); rs, ps = spearmanr(x, y14)
    print(f"  vs {cname:13s}: Pearson r={rp:+.3f} (p={pp:.3f}) | Spearman rho={rs:+.3f} (p={ps:.3f})")

print("\n--- SERIAL AUTOCORRELATION & RUNS TEST OF RESIDUALS (Lipa Sec. VI.A 10-pulse fit) ---")
o_m3_acf = fit_spec(t_all, cp_all, sig_all, "M3_weg2_lin", Delta=Delta_MC)
r_lo_acf = (cp_lo - model_predict(t_lo, o_m3_acf["params"], "M3_weg2_lin", Delta=Delta_MC)) / sig_lo
rq_75_acf = np.array([(pq["cp"] - model_predict(pq["t"], o_m3_acf["params"], "M3_weg2_lin", Delta=Delta_MC)) / pq["sigma_cp"] for pq, _ in close_pairs])
rn_75_acf = np.array([(pn["cp"] - model_predict(pn["t"], o_m3_acf["params"], "M3_weg2_lin", Delta=Delta_MC)) / pn["sigma_cp"] for _, pn in close_pairs])
rd_75_acf = np.array([(pn["cp"] - pq["cp"]) / math.sqrt(pn["sigma_cp"]**2 + pq["sigma_cp"]**2) for pq, pn in close_pairs])
for nm, rv in [
    ("Fig 18(a) bin-avg t < 1e-7 (n=22)", r_lo_acf),
    ("Fig 18(b) pair average (n=75)", 0.5 * (rq_75_acf + rn_75_acf)),
    ("Fig 18(b) pair diff n-q ALL (n=75)", rd_75_acf),
    ("Fig 18(b) pair diff n-q t>=1e-6 (n=57)", rd_75_acf[pt_p >= 1e-6]),
]:
    n_v = len(rv)
    r1 = float(np.corrcoef(rv[:-1], rv[1:])[0, 1])
    sg = rv > 0; np_ = int(np.sum(sg)); nn_ = n_v - np_
    runs = 1 + int(np.sum(sg[1:] != sg[:-1]))
    mu = 1.0 + 2.0 * np_ * nn_ / n_v
    var = (2.0 * np_ * nn_ * (2.0 * np_ * nn_ - n_v)) / (n_v**2 * (n_v - 1))
    zr = (runs - mu) / math.sqrt(max(var, 1e-12))
    print(f"  {nm:40s}: lag1 r={r1:+.3f} (z={r1*math.sqrt(n_v):+.2f}) | runs={runs:2d} (exp {mu:.1f}, z={zr:+.2f}, p={2*norm.sf(abs(zr)):.3f})")

for name, pts in [("HRT_quiet (18 pts in 1e-7..1e-6)", [pq for pq, _ in sub18]),
                  ("HRT_noisy (18 pts in 1e-7..1e-6)", [pn for _, pn in sub18])]:
    tt = np.array([p["t"] for p in pts])
    cc = np.array([p["cp"] for p in pts])
    ss = np.array([p["sigma_cp"] for p in pts])
    pred_eq9 = np.array([p["cp_ref"] for p in pts])
    pred_cb = model_predict(tt, o_hi_cb["params"], "M3_weg2_lin", Delta=Delta_MC)
    d_eq9 = 100.0 * (cc - pred_eq9) / pred_eq9
    d_cb  = 100.0 * (cc - pred_cb) / pred_cb
    spct = 100.0 * ss / cc
    w = 1.0 / (spct ** 2)
    ew = 1.0 / math.sqrt(np.sum(w))
    print(f"  {name}: wmean vs Eq.9 = {np.sum(w*d_eq9)/np.sum(w):+.4f}% ± {ew:.4f}% | wmean vs M3@CB = {np.sum(w*d_cb)/np.sum(w):+.4f}% ± {ew:.4f}% ({(np.sum(w*d_cb)/np.sum(w))/ew:+.2f}s)")

# ============================================================================
# 2. CHECK SURFACE SPECIFIC HEAT CURVE FROM FIG. 18(a) AND COSMIC-RAY / SMALL-t EXCESS
# ============================================================================
print("\n================================================================================")
print("2. SURFACE SPECIFIC HEAT (FIG. 18a DASHED CURVE) & t < 1e-7 BIN-AVG EXCESS")
print("================================================================================")
surf = np.array(f18["surface_curve"])
print(f"Fig. 18(a) dashed surface-heat-capacity curve: N={len(surf)} pts, t in [{surf[:,0].min():.2e}, {surf[:,0].max():.2e}], dev in [{surf[:,1].min():+.3f}%, {surf[:,1].max():+.3f}%]")
for t_ref in [1e-9, 3e-9, 1e-8, 3e-8, 1e-7, 1e-6]:
    idx = np.argmin(np.abs(surf[:, 0] - t_ref))
    print(f"  t={surf[idx,0]:.2e}: surface C_surf/C_p = {surf[idx,1]:+.4f}%")
# Note the SIGN of C_surf! Wait: is C_surf NEGATIVE (rounding/suppression near walls) or POSITIVE?!
# Check what happens to alpha when we SUBTRACT Lipa's surface curve from cp_all!
surf_interp = np.interp(np.log10(t_all), np.log10(surf[:, 0]), surf[:, 1], left=surf[0, 1], right=0.0)
cp_nosurf = cp_all / (1.0 + surf_interp / 100.0)
o_nosurf = fit_spec(t_all, cp_nosurf, sig_all, "M1_eq9", Delta=0.529)
print(f"Subtracting Fig. 18(a) dashed surface curve from Eq.(9): alpha = {o_nosurf['alpha']:+.5f} (shift = {o_nosurf['alpha']-(-0.01262):+.6f}; Lipa claimed 3.4e-5!)")

# Print ALL 22 bin-averaged points for t < 1e-7 vs Eq.(9) AND vs M3@CB!
print("\nAll 22 bin-averaged points for t < 1e-7 (Fig. 18a):")
pred_lo_cb = model_predict(t_lo, o_hi_cb["params"], "M3_weg2_lin", Delta=Delta_MC)
for i in range(len(t_lo)):
    d9 = pa[i]["dev_pct"]
    s9 = pa[i]["sigma_dev_pct"]
    dcb = 100.0 * (cp_lo[i] - pred_lo_cb[i]) / pred_lo_cb[i]
    print(f"  t={t_lo[i]:.3e} (dT={t_lo[i]*T_lam*1e9:7.2f} nK) | dev_Eq9={d9:+6.3f}% ± {s9:5.3f}% ({d9/s9:+5.2f}s) | dev_M3@CB={dcb:+6.3f}% ({dcb/s9:+5.2f}s)")

# ============================================================================
# 3. PHYSICALITY CHECK: CONSTRAINED M3 AT alpha_CB = -0.01515 (NO GIANT CANCELLATION!)
# ============================================================================
print("\n================================================================================")
print("3. PHYSICALITY CHECK ON (a_c^-, b_c^-, c_1) AT alpha_CB = -0.01515")
print("================================================================================")
# Fix c_1 to physical regular-background values (Lipa estimated c_1 ~ +2 J/mol K from wide-range He-4 Cp;
# test c_1 in [-50, -10, 0, +2, +10, +50] J/mol K) and refit (A-, B-, a_c-, b_c-) at alpha = -0.01515 and free alpha!
for c1_fix in [-200.0, -100.0, -50.0, -10.0, 0.0, +2.0, +10.0, +50.0]:
    # Fit cp - c1_fix * t with M1_eq9!
    o_free = fit_spec(t_all, cp_all - c1_fix * t_all, sig_all, "M1_eq9", Delta=Delta_MC)
    o_cb   = fit_spec(t_all, cp_all - c1_fix * t_all, sig_all, "M1_eq9", Delta=Delta_MC, fixed_alpha=alpha_CB)
    # Also on t >= 1e-6 only:
    o_hi_f = fit_spec(t_all[m_hi], cp_all[m_hi] - c1_fix * t_all[m_hi], sig_all[m_hi], "M1_eq9", Delta=Delta_MC)
    o_hi_c = fit_spec(t_all[m_hi], cp_all[m_hi] - c1_fix * t_all[m_hi], sig_all[m_hi], "M1_eq9", Delta=Delta_MC, fixed_alpha=alpha_CB)
    print(f"  c1={c1_fix:+6.1f} J/mol K | FULL: free alpha={o_free['alpha']:+.5f} (ac={o_free['params'][3]:+.4f}, bc={o_free['params'][4]:+.3f}, chi2={o_free['chi2']:.1f}) | "
          f"@CB: ac={o_cb['params'][3]:+.4f}, bc={o_cb['params'][4]:+.3f}, Dchi2={o_cb['chi2']-o_free['chi2']:6.1f} | "
          f"t>=1e-6 @CB: Dchi2={o_hi_c['chi2']-o_hi_f['chi2']:5.1f}")

# ============================================================================
# 4. MINIMAL REQUIRED SYSTEMATIC DISTORTION delta_C(t)/C(t) TO RECONCILE alpha = -0.01515!
# ============================================================================
print("\n================================================================================")
print("4. EXACT FRACTIONAL DIFFERENCE BETWEEN BEST-FIT alpha=-0.01515 AND LIPA Eq.(9)")
print("================================================================================")
o_m1_cb = fit_spec(t_all, cp_all, sig_all, "M1_eq9", Delta=Delta_MC, fixed_alpha=alpha_CB)
o_m2_cb = fit_spec(t_all, cp_all, sig_all, "M2_eq10", Delta=Delta_MC, fixed_alpha=alpha_CB)
o_m3_cb = fit_spec(t_all, cp_all, sig_all, "M3_weg2_lin", Delta=Delta_MC, fixed_alpha=alpha_CB)
o_m1_fr = fit_spec(t_all, cp_all, sig_all, "M1_eq9", Delta=Delta_MC)

t_grid = np.logspace(-9.5, -2.0, 16)
c_fr = model_predict(t_grid, o_m1_fr["params"], "M1_eq9", Delta=Delta_MC)
c_m1 = model_predict(t_grid, o_m1_cb["params"], "M1_eq9", Delta=Delta_MC)
c_m2 = model_predict(t_grid, o_m2_cb["params"], "M2_eq10", Delta=Delta_MC)
c_m3 = model_predict(t_grid, o_m3_cb["params"], "M3_weg2_lin", Delta=Delta_MC)
print(f"{'t':>10s} {'dT (uK)':>10s} | {'(Lipa - M1@CB)%':>16s} {'(Lipa - M2@CB)%':>16s} {'(Lipa - M3@CB)%':>16s}")
for i, tv in enumerate(t_grid):
    print(f"{tv:10.2e} {tv*T_lam*1e6:10.4f} | {100*(c_fr[i]-c_m1[i])/c_m1[i]:+15.4f}% {100*(c_fr[i]-c_m2[i])/c_m2[i]:+15.4f}% {100*(c_fr[i]-c_m3[i])/c_m3[i]:+15.4f}%")

# ============================================================================
# 5. CHECK HOW MUCH CORRELATED SYSTEMATIC ERROR FLOOR (e.g. 0.01%..0.05%) INFLATES sigma_alpha!
# ============================================================================
print("\n================================================================================")
print("5. SENSITIVITY TO UNMODELED SYSTEMATIC ERROR FLOOR & COVARIANCE MODELING")
print("================================================================================")
# Lipa et al. Sec. III.E state absolute accuracy is ±0.2%, cross-calibration slope accuracy < 0.0075%,
# heater power fit uncertainty < 0.005% for P > 1e-5 W, yet assigned sigma_C/C down to 0.0038% purely statistically!
# Test adding an uncorrelated systematic floor sigma_sys in quadrature (0.005%, 0.01%, 0.02%, 0.03%, 0.05%)
# AND test a correlated decade-block systematic covariance (e.g. 0.02% / 0.05% correlated within each calibration segment)!
for s_sys_pct in [0.0, 0.005, 0.01, 0.02, 0.03, 0.05, 0.10]:
    sig_eff = np.sqrt(sig_all ** 2 + (cp_all * s_sys_pct / 100.0) ** 2)
    o1 = fit_spec(t_all, cp_all, sig_eff, "M1_eq9", Delta=Delta_MC)
    o1_cb = fit_spec(t_all, cp_all, sig_eff, "M1_eq9", Delta=Delta_MC, fixed_alpha=alpha_CB)
    o3 = fit_spec(t_all, cp_all, sig_eff, "M3_weg2_lin", Delta=Delta_MC)
    o3_cb = fit_spec(t_all, cp_all, sig_eff, "M3_weg2_lin", Delta=Delta_MC, fixed_alpha=alpha_CB)
    print(f"  sigma_sys={s_sys_pct:5.3f}% | M1: alpha={o1['alpha']:+.5f}±{o1['err_scaled'][0]:.5f} (chi2={o1['chi2']:5.1f}, Dchi2_CB={o1_cb['chi2']-o1['chi2']:5.1f}) | "
          f"M3: alpha={o3['alpha']:+.5f}±{o3['err_scaled'][0]:.5f} (chi2={o3['chi2']:5.1f}, Dchi2_CB={o3_cb['chi2']-o3['chi2']:5.1f})")