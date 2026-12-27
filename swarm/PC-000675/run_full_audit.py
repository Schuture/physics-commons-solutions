#!/usr/bin/env python3
"""
Master reproducible audit & figure generator for PC-000675 (Revised):
Specific-heat exponent discrepancy at the helium-4 lambda transition.

Reproduces all EPS-extracted datasets (from arXiv:cond-mat/0310163), exact
correction-to-scaling tables (compared directly to D. Z. Liu 2026, Zenodo
23440122 / 24050416), EPS grid-resolution audit, conditional offset sensitivity
models, subset analyses, and 4 publication-grade diagnostic figures.
"""
import json
import math
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy.stats import chi2 as chi2_dist

from analysis_fits_and_leverage import (
    t_all, cp_all, sig_all, sig_pct_all, t_lo, cp_lo, sig_lo,
    t_hi, cp_hi, sig_hi, pa, pb, f15, f8, fit_spec, model_predict
)
from analysis_synthesis_and_tests import (
    fit_wegner_exact, fit_m3_all3, fit_gls, fit_nuisance_profile,
    pts_to_arrays, pairs, singles,
    T_lam, Delta_MC, alpha_CB, alpha_LiuCB, t_null1, t_null2
)

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)
f49 = json.load(open(os.path.join(BASE_DIR, "data", "fig4_fig9_calibration.json")))

# Build tagged 190-pt dataset (exact pairing: dx <= 20 PS units, sigma_ratio < 2.0 => 75 pairs, 18 singles)
rows = []
for i in range(len(t_lo)):
    rows.append((t_lo[i], cp_lo[i], sig_lo[i], "bin_a", -1))
for pid_i, (pq, pn) in enumerate(pairs):
    rows.append((pq["t"], pq["cp"], pq["sigma_cp"], "quiet", pid_i))
    rows.append((pn["t"], pn["cp"], pn["sigma_cp"], "noisy", pid_i))
for p in singles:
    rows.append((p["t"], p["cp"], p["sigma_cp"], "single", -1))
rows.sort(key=lambda r: r[0])

t_tag = np.array([r[0] for r in rows])
cp_tag = np.array([r[1] for r in rows])
sig_tag = np.array([r[2] for r in rows])
tag_arr = np.array([r[3] for r in rows])
pid_arr = np.array([r[4] for r in rows])
N_tot = len(t_tag)

# Empirical pair residual correlations (all 75 pairs vs agreed [6e-6, 3e-3) pairs)
zq_all = np.array([pq["dev_pct"] / pq["sigma_dev_pct"] for pq, pn in pairs])
zn_all = np.array([pn["dev_pct"] / pn["sigma_dev_pct"] for pq, pn in pairs])
r_pair_all = float(np.corrcoef(zq_all, zn_all)[0, 1])
m_agr = np.array([6e-6 <= 0.5 * (pq["t"] + pn["t"]) < 3e-3 for pq, pn in pairs])
r_pair_agr = float(np.corrcoef(zq_all[m_agr], zn_all[m_agr])[0, 1])


def make_pair_cov(pair_r=0.0):
    C = np.diag(sig_tag ** 2)
    if pair_r > 0:
        by_pid = {}
        for i in range(N_tot):
            if pid_arr[i] >= 0:
                by_pid.setdefault(int(pid_arr[i]), []).append(i)
        for idxs in by_pid.values():
            if len(idxs) == 2:
                i, j = idxs
                C[i, j] = C[j, i] = pair_r * sig_tag[i] * sig_tag[j]
    return C


C_diag = make_pair_cov(0.0)
C_rall = make_pair_cov(r_pair_all)
C_ragr = make_pair_cov(r_pair_agr)

# Indicator columns for conditional offset sensitivity models
wq_1e6 = np.where((t_tag < 1e-6) & (tag_arr == "quiet"), 1.0,
         np.where((t_tag < 1e-6) & (tag_arr == "bin_a"), 0.5, 0.0))
wn_1e6 = np.where((t_tag < 1e-6) & (tag_arr == "noisy"), 1.0,
         np.where((t_tag < 1e-6) & (tag_arr == "bin_a"), 0.5, 0.0))
wq_1e6_ind = ((t_tag < 1e-6) & (t_tag >= 1e-7) & (tag_arr == "quiet")).astype(float)
wn_1e6_ind = ((t_tag < 1e-6) & (t_tag >= 1e-7) & (tag_arr == "noisy")).astype(float)
wq_13 = np.where((t_tag <= t_null2) & (tag_arr == "quiet"), 1.0,
        np.where((t_tag <= t_null2) & (tag_arr == "bin_a"), 0.5, 0.0))
wn_13 = np.where((t_tag <= t_null2) & (tag_arr == "noisy"), 1.0,
        np.where((t_tag <= t_null2) & (tag_arr == "bin_a"), 0.5, 0.0))
lin13 = 1.0 - t_tag / t_null2
w92 = ((t_tag >= 9e-9) & (t_tag < 3.5e-8)).astype(float)

cols_antisym = [(wn_1e6_ind - wq_1e6_ind) * cp_tag, w92 * cp_tag]
cols_step13 = [wq_13 * cp_tag, wn_13 * cp_tag, w92 * cp_tag]
cols_step1e6_no92 = [wq_1e6 * cp_tag, wn_1e6 * cp_tag]
cols_step1e6_u92 = [wq_1e6 * cp_tag, wn_1e6 * cp_tag, w92 * cp_tag]
cols_step1e6_ind_u92 = [wq_1e6_ind * cp_tag, wn_1e6_ind * cp_tag, w92 * cp_tag]
cols_orig5_withdrawn = [wq_13 * cp_tag, wq_13 * lin13 * cp_tag, wn_13 * cp_tag, wn_13 * lin13 * cp_tag, w92 * cp_tag]

# Subsets
tt_q_no, cc_q_no, ss_q_no = pts_to_arrays([pq for pq, _ in pairs] + singles, include_lo=False)
tt_q_all, cc_q_all, ss_q_all = pts_to_arrays([pq for pq, _ in pairs] + singles, include_lo=True)
tt_n_no, cc_n_no, ss_n_no = pts_to_arrays([pn for _, pn in pairs] + singles, include_lo=False)
tt_q_pair, cc_q_pair, ss_q_pair = pts_to_arrays([pq for pq, _ in pairs], include_lo=False)
tt_n_pair, cc_n_pair, ss_n_pair = pts_to_arrays([pn for _, pn in pairs], include_lo=False)
m_no92_q = ~((tt_q_all >= 9e-9) & (tt_q_all < 3.5e-8))
m_drop_36 = ~((t_all >= 1e-7) & (t_all < 1e-6))

master_rows = []
def add_row(label, o_fr, o_xy, o_liu=None):
    c2_dat = o_fr.get("chi2_data", o_fr["chi2"])
    c2_r = c2_dat / o_fr["dof"]
    p_val = float(chi2_dist.sf(c2_dat, o_fr["dof"]))
    dc2 = o_xy["chi2"] - o_fr["chi2"]
    z_raw = math.sqrt(max(0.0, dc2))
    z_sc = math.sqrt(max(0.0, dc2 / c2_r))
    row = {
        "label": label, "alpha": o_fr["alpha"],
        "err_raw": o_fr["err_raw"], "err_scaled": o_fr["err_scaled"],
        "chi2": c2_dat, "dof": o_fr["dof"], "chi2_red": c2_r, "p_val": p_val,
        "chi2_xy": o_xy["chi2"], "dchi2_xy": dc2, "z_raw_xy": z_raw, "z_scaled_xy": z_sc
    }
    liu_str = ""
    if o_liu is not None:
        dc2_l = o_liu["chi2"] - o_fr["chi2"]
        z_l_sc = math.sqrt(max(0.0, dc2_l / c2_r))
        row["dchi2_cb_01525"] = dc2_l
        row["z_scaled_cb_01525"] = z_l_sc
        liu_str = f" | @-0.01525: {z_l_sc:4.2f}s"
    master_rows.append(row)
    print(f"{label:54s} | a={row['alpha']:+.5f}±{row['err_scaled']:.5f} (raw {row['err_raw']:.5f}) | "
          f"chi2/dof={row['chi2']:5.1f}/{row['dof']:3d} ({c2_r:.2f}, p={p_val:.2g}) | "
          f"D(-0.01515)={dc2:6.2f} ({z_sc:4.2f}s sc/{z_raw:4.2f}s raw){liu_str}")

print(f"Pairing: {len(pairs)} pairs, {len(singles)} singles; pair residual corr r_all={r_pair_all:.4f}, r_agreed={r_pair_agr:.4f}")
print("==================== MASTER CORRECTED-DOF SUMMARY TABLE (190-pt EPS) ====================")
# Stage 0: Lipa baseline models
add_row("0a. Lipa Eq.(9) M1, full N=190 (D=0.529)",
        fit_wegner_exact(t_all, cp_all, sig_all, "M1_eq9", Delta=0.529),
        fit_wegner_exact(t_all, cp_all, sig_all, "M1_eq9", Delta=0.529, fixed_alpha=alpha_CB),
        fit_wegner_exact(t_all, cp_all, sig_all, "M1_eq9", Delta=0.529, fixed_alpha=alpha_LiuCB))
add_row("0b. Lipa Eq.(9) M1, full N=190 (D=0.530)",
        fit_wegner_exact(t_all, cp_all, sig_all, "M1_eq9", Delta=Delta_MC),
        fit_wegner_exact(t_all, cp_all, sig_all, "M1_eq9", Delta=Delta_MC, fixed_alpha=alpha_CB),
        fit_wegner_exact(t_all, cp_all, sig_all, "M1_eq9", Delta=Delta_MC, fixed_alpha=alpha_LiuCB))
add_row("0c. Lipa Eq.(10)-like M2_sf, full N=190 (D=0.530)",
        fit_wegner_exact(t_all, cp_all, sig_all, "M2_scalefield", Delta=Delta_MC),
        fit_wegner_exact(t_all, cp_all, sig_all, "M2_scalefield", Delta=Delta_MC, fixed_alpha=alpha_CB),
        fit_wegner_exact(t_all, cp_all, sig_all, "M2_scalefield", Delta=Delta_MC, fixed_alpha=alpha_LiuCB))

# Stage 1: RG near-linear correction models (explicitly compared to D. Z. Liu 2026)
add_row("1a. M3_scalefield (2 near-lin), full N=190",
        fit_wegner_exact(t_all, cp_all, sig_all, "M3_scalefield", Delta=Delta_MC),
        fit_wegner_exact(t_all, cp_all, sig_all, "M3_scalefield", Delta=Delta_MC, fixed_alpha=alpha_CB),
        fit_wegner_exact(t_all, cp_all, sig_all, "M3_scalefield", Delta=Delta_MC, fixed_alpha=alpha_LiuCB))
add_row("1b. M3_all3 (3 near-lin, unconst; cf. Liu 2026)",
        fit_m3_all3(t_all, cp_all, sig_all),
        fit_m3_all3(t_all, cp_all, sig_all, fixed_alpha=alpha_CB),
        fit_m3_all3(t_all, cp_all, sig_all, fixed_alpha=alpha_LiuCB))
add_row("1c. M3_all3 (3 near-lin, natural priors; cf. Liu)",
        fit_m3_all3(t_all, cp_all, sig_all, reg_c1=50.0, reg_a01=5.0, reg_bc=5.0),
        fit_m3_all3(t_all, cp_all, sig_all, fixed_alpha=alpha_CB, reg_c1=50.0, reg_a01=5.0, reg_bc=5.0),
        fit_m3_all3(t_all, cp_all, sig_all, fixed_alpha=alpha_LiuCB, reg_c1=50.0, reg_a01=5.0, reg_bc=5.0))

# Stage 2: Conditional EPS-only offset sensitivity diagnostics (NOT raw-table verified!)
t_shift65 = t_tag.copy()
t_shift65[tag_arr == "noisy"] -= 6.5e-9 / T_lam
add_row("2a. M3 + fixed -6.5 nK shift on noisy channel",
        fit_wegner_exact(t_shift65, cp_tag, sig_tag, "M3_scalefield"),
        fit_wegner_exact(t_shift65, cp_tag, sig_tag, "M3_scalefield", fixed_alpha=alpha_CB),
        fit_wegner_exact(t_shift65, cp_tag, sig_tag, "M3_scalefield", fixed_alpha=alpha_LiuCB))
add_row("2b. M3 + anti-sym diff (sn-sq) [1e-7,1e-6) + u92 r=.38",
        fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_antisym),
        fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_antisym, fixed_alpha=alpha_CB),
        fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_antisym, fixed_alpha=alpha_LiuCB))
add_row("2b'. M3 + anti-sym diff (sn-sq) [1e-7,1e-6) + u92 r=0",
        fit_nuisance_profile(t_tag, cp_tag, C_diag, cols_antisym),
        fit_nuisance_profile(t_tag, cp_tag, C_diag, cols_antisym, fixed_alpha=alpha_CB),
        fit_nuisance_profile(t_tag, cp_tag, C_diag, cols_antisym, fixed_alpha=alpha_LiuCB))
add_row("2c. M3 + const step <13 uK (sq,sn) + u92 r=0.38",
        fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_step13),
        fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_step13, fixed_alpha=alpha_CB))
add_row("2d. M3 + free steps <1e-6 (sq,sn) NO u92, r=0.38",
        fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_step1e6_no92),
        fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_step1e6_no92, fixed_alpha=alpha_CB))
add_row("2d'. M3 + free steps <1e-6 (sq,sn) NO u92, r=0.00",
        fit_nuisance_profile(t_tag, cp_tag, C_diag, cols_step1e6_no92),
        fit_nuisance_profile(t_tag, cp_tag, C_diag, cols_step1e6_no92, fixed_alpha=alpha_CB))
o_2e = fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_step1e6_u92)
add_row("2e. M3 + free steps <1e-6 (sq,sn) + u92, r=0.38",
        o_2e,
        fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_step1e6_u92, fixed_alpha=alpha_CB),
        fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_step1e6_u92, fixed_alpha=alpha_LiuCB))
add_row("2e'. M3 + free steps <1e-6 (sq,sn) + u92, r=0.00",
        fit_nuisance_profile(t_tag, cp_tag, C_diag, cols_step1e6_u92),
        fit_nuisance_profile(t_tag, cp_tag, C_diag, cols_step1e6_u92, fixed_alpha=alpha_CB))
o_2f = fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_step1e6_ind_u92)
add_row("2f. M3 + free steps [1e-7,1e-6) only + u92, r=0.38",
        o_2f,
        fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_step1e6_ind_u92, fixed_alpha=alpha_CB))
add_row("2f'. M3 + free steps [1e-7,1e-6) only + u92, r=0.00",
        fit_nuisance_profile(t_tag, cp_tag, C_diag, cols_step1e6_ind_u92),
        fit_nuisance_profile(t_tag, cp_tag, C_diag, cols_step1e6_ind_u92, fixed_alpha=alpha_CB))
add_row("2g. [WITHDRAWN] Orig 5-nuis <13uK tilt + u92, r=0.38",
        fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_orig5_withdrawn),
        fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_orig5_withdrawn, fixed_alpha=alpha_CB))
print("   -> Stage 2e fitted steps (r=0.38, %): sq={:+.4f}, sn={:+.4f}, u92={:+.4f}".format(*(100.0 * o_2e["theta"][5:])))
print("   -> Stage 2f fitted steps (r=0.38, %): sq_i={:+.4f}, sn_i={:+.4f}, u92={:+.4f}".format(*(100.0 * o_2f["theta"][5:])))

# Robustness check of Stage 2 under 3-near-linear M3_all3 (natural priors vs unconstrained)
from refit_raw_epaps import fit_profile as fit_prof_fast
by_pid_chk = {}
for i in range(N_tot):
    if pid_arr[i] >= 0:
        by_pid_chk.setdefault(int(pid_arr[i]), []).append(i)
corr_pairs_chk = [(idxs[0], idxs[1]) for idxs in by_pid_chk.values() if len(idxs) == 2]
print("   -> M3_all3 (3 near-lin) robustness check on Stage 2 (r=0.38, @-0.01515 / @-0.01525):")
for lbl_chk, cols_chk in [("2b anti-sym+u92", cols_antisym), ("2c step<13uK+u92", cols_step13),
                          ("2d step<1e-6 no u92", cols_step1e6_no92), ("2e step<1e-6+u92", cols_step1e6_u92),
                          ("2f step[1e-7,1e-6)+u92", cols_step1e6_ind_u92)]:
    on = fit_prof_fast(t_tag, cp_tag, sig_tag, corr_pairs_chk, r_pair_all, cols_chk, mode="M3_all3", reg_c1=50.0, reg_a01=5.0, reg_bc=5.0)
    onx = fit_prof_fast(t_tag, cp_tag, sig_tag, corr_pairs_chk, r_pair_all, cols_chk, mode="M3_all3", fixed_alpha=alpha_CB, reg_c1=50.0, reg_a01=5.0, reg_bc=5.0)
    onb = fit_prof_fast(t_tag, cp_tag, sig_tag, corr_pairs_chk, r_pair_all, cols_chk, mode="M3_all3", fixed_alpha=alpha_LiuCB, reg_c1=50.0, reg_a01=5.0, reg_bc=5.0)
    ou = fit_prof_fast(t_tag, cp_tag, sig_tag, corr_pairs_chk, r_pair_all, cols_chk, mode="M3_all3")
    oux = fit_prof_fast(t_tag, cp_tag, sig_tag, corr_pairs_chk, r_pair_all, cols_chk, mode="M3_all3", fixed_alpha=alpha_CB)
    c2rn = on["chi2_data"] / on["dof"]; c2ru = ou["chi2_data"] / ou["dof"]
    print(f"      {lbl_chk:24s}: nat-prior={math.sqrt(max(0,(onx['chi2']-on['chi2'])/c2rn)):4.2f}s / {math.sqrt(max(0,(onb['chi2']-on['chi2'])/c2rn)):4.2f}s | "
          f"unconst={math.sqrt(max(0,(oux['chi2']-ou['chi2'])/c2ru)):4.2f}s")

# Band-by-band empirical pair correlation r(t) & Stage 2 sensitivity
o3_base_r = fit_wegner_exact(t_tag, cp_tag, sig_tag, "M3_scalefield")
th_r = o3_base_r["theta"]; al_r = o3_base_r["alpha"]
u0_r = (t_tag ** (-al_r)) / al_r
pred_r = th_r[0] * u0_r + th_r[1] + th_r[2] * u0_r * (t_tag ** Delta_MC) + th_r[3] * u0_r * t_tag + th_r[4] * u0_r * (t_tag ** (2.0 * Delta_MC))
zres_r = (cp_tag - pred_r) / sig_tag
r_band_vals = {}
for bnm, blo, bhi in [("b1", 1e-7, 1e-6), ("b2", 1e-6, 1e-4), ("b3", 1e-4, 1.1e-2)]:
    zq_b, zn_b = [], []
    for i1, i2 in corr_pairs_chk:
        tm_b = 0.5 * (t_tag[i1] + t_tag[i2])
        if blo <= tm_b < bhi:
            iq_b, in_b = (i1, i2) if tag_arr[i1] == "quiet" else (i2, i1)
            zq_b.append(zres_r[iq_b]); zn_b.append(zres_r[in_b])
    r_band_vals[bnm] = max(0.0, float(np.corrcoef(zq_b, zn_b)[0, 1]))
C_rband = np.diag(sig_tag ** 2)
C_r060 = np.diag(sig_tag ** 2)
for i1, i2 in corr_pairs_chk:
    tm_b = 0.5 * (t_tag[i1] + t_tag[i2])
    rv_b = r_band_vals["b1"] if tm_b < 1e-6 else (r_band_vals["b2"] if tm_b < 1e-4 else r_band_vals["b3"])
    C_rband[i1, i2] = C_rband[i2, i1] = rv_b * sig_tag[i1] * sig_tag[i2]
    C_r060[i1, i2] = C_r060[i2, i1] = 0.60 * sig_tag[i1] * sig_tag[i2]
print(f"   -> Band-specific empirical pair corr r(M3): [1e-7,1e-6)={r_band_vals['b1']:.3f}, [1e-6,1e-4)={r_band_vals['b2']:.3f}, [1e-4,1e-2]={r_band_vals['b3']:.3f}")
for lbl_r, cols_r in [("2b anti-sym+u92", cols_antisym), ("2d step<1e-6 no u92", cols_step1e6_no92), ("2e step<1e-6+u92", cols_step1e6_u92)]:
    ob = fit_nuisance_profile(t_tag, cp_tag, C_rband, cols_r); obx = fit_nuisance_profile(t_tag, cp_tag, C_rband, cols_r, fixed_alpha=alpha_CB)
    o6 = fit_nuisance_profile(t_tag, cp_tag, C_r060, cols_r); o6x = fit_nuisance_profile(t_tag, cp_tag, C_r060, cols_r, fixed_alpha=alpha_CB)
    zb = math.sqrt(max(0.0, (obx["chi2"] - ob["chi2"]) / (ob["chi2"] / ob["dof"])))
    z6 = math.sqrt(max(0.0, (o6x["chi2"] - o6["chi2"]) / (o6["chi2"] / o6["dof"])))
    print(f"      {lbl_r:22s}: r=band -> {zb:.2f}s (c2={ob['chi2']:.1f}) | r=0.60 -> {z6:.2f}s (c2={o6['chi2']:.1f})")

# Continuous 1-parameter channel-asymmetry fraction scan lambda in [0, 1.15]: s_n = +lambda*s0, s_q = -(1-lambda)*s0 at t < 1e-6
print("   -> Channel-asymmetry fraction lambda scan (s_n=+lam*s0, s_q=-(1-lam)*s0 at t<1e-6; @-0.01515):")
for lam_v in [0.0, 0.25, 0.50, 0.75, 0.85, 0.90, 1.00]:
    col_l = (lam_v * wn_1e6 - (1.0 - lam_v) * wq_1e6) * cp_tag
    o_lu = fit_nuisance_profile(t_tag, cp_tag, C_rall, [col_l, w92 * cp_tag])
    o_lux = fit_nuisance_profile(t_tag, cp_tag, C_rall, [col_l, w92 * cp_tag], fixed_alpha=alpha_CB)
    o_ln = fit_nuisance_profile(t_tag, cp_tag, C_rall, [col_l])
    o_lnx = fit_nuisance_profile(t_tag, cp_tag, C_rall, [col_l], fixed_alpha=alpha_CB)
    o_l0 = fit_nuisance_profile(t_tag, cp_tag, C_diag, [col_l, w92 * cp_tag])
    o_l0x = fit_nuisance_profile(t_tag, cp_tag, C_diag, [col_l, w92 * cp_tag], fixed_alpha=alpha_CB)
    z_lu = math.sqrt(max(0.0, (o_lux["chi2"] - o_lu["chi2"]) / (o_lu["chi2"] / o_lu["dof"])))
    z_ln = math.sqrt(max(0.0, (o_lnx["chi2"] - o_ln["chi2"]) / (o_ln["chi2"] / o_ln["dof"])))
    z_l0 = math.sqrt(max(0.0, (o_l0x["chi2"] - o_l0["chi2"]) / (o_l0["chi2"] / o_l0["dof"])))
    print(f"      lam={lam_v:4.2f} (mean={(lam_v-0.5):+.2f}*s0): r=.38+u92={z_lu:.2f}s (c2={o_lu['chi2']:.1f}) | r=.38 no u92={z_ln:.2f}s | r=0+u92={z_l0:.2f}s")

# Stage 3: Leave-band-out & channel-separated subsets
add_row("3a. M3 drop ONLY [1e-7, 1e-6) (36 pts -> N=154)",
        fit_wegner_exact(t_all[m_drop_36], cp_all[m_drop_36], sig_all[m_drop_36], "M3_scalefield"),
        fit_wegner_exact(t_all[m_drop_36], cp_all[m_drop_36], sig_all[m_drop_36], "M3_scalefield", fixed_alpha=alpha_CB),
        fit_wegner_exact(t_all[m_drop_36], cp_all[m_drop_36], sig_all[m_drop_36], "M3_scalefield", fixed_alpha=alpha_LiuCB))
add_row("3b. M3 on BOTH channels, t >= 1e-6 (N=132)",
        fit_wegner_exact(t_all[t_all >= 1e-6], cp_all[t_all >= 1e-6], sig_all[t_all >= 1e-6], "M3_scalefield"),
        fit_wegner_exact(t_all[t_all >= 1e-6], cp_all[t_all >= 1e-6], sig_all[t_all >= 1e-6], "M3_scalefield", fixed_alpha=alpha_CB),
        fit_wegner_exact(t_all[t_all >= 1e-6], cp_all[t_all >= 1e-6], sig_all[t_all >= 1e-6], "M3_scalefield", fixed_alpha=alpha_LiuCB))
add_row("3c. M3 on quieter-quoted + singles, t>=1e-7 (N=93)",
        fit_wegner_exact(tt_q_no, cc_q_no, ss_q_no, "M3_scalefield"),
        fit_wegner_exact(tt_q_no, cc_q_no, ss_q_no, "M3_scalefield", fixed_alpha=alpha_CB))
add_row("3d. M3 on quieter-quoted PAIRS ONLY (N=75)",
        fit_wegner_exact(tt_q_pair, cc_q_pair, ss_q_pair, "M3_scalefield"),
        fit_wegner_exact(tt_q_pair, cc_q_pair, ss_q_pair, "M3_scalefield", fixed_alpha=alpha_CB))
add_row("3e. M3 on quieter + <1e-7 excl 92 nK bins (N=109)",
        fit_wegner_exact(tt_q_all[m_no92_q], cc_q_all[m_no92_q], ss_q_all[m_no92_q], "M3_scalefield"),
        fit_wegner_exact(tt_q_all[m_no92_q], cc_q_all[m_no92_q], ss_q_all[m_no92_q], "M3_scalefield", fixed_alpha=alpha_CB))
add_row("3f. M3 on noisier-quoted + singles, t>=1e-7 (N=93)",
        fit_wegner_exact(tt_n_no, cc_n_no, ss_n_no, "M3_scalefield"),
        fit_wegner_exact(tt_n_no, cc_n_no, ss_n_no, "M3_scalefield", fixed_alpha=alpha_CB))
add_row("3g. M3 on noisier-quoted PAIRS ONLY (N=75)",
        fit_wegner_exact(tt_n_pair, cc_n_pair, ss_n_pair, "M3_scalefield"),
        fit_wegner_exact(tt_n_pair, cc_n_pair, ss_n_pair, "M3_scalefield", fixed_alpha=alpha_CB))

with open(os.path.join(BASE_DIR, "master_summary.json"), "w") as f:
    json.dump(master_rows, f, indent=2)

# ============================================================================
# GENERATE 4 UPDATED DIAGNOSTIC FIGURES (FULLY CONSISTENT WITH REVISED CLAIMS)
# ============================================================================
plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

# --- FIGURE 1: Profile Likelihood Delta_chi2(alpha) ---
al_grid = np.linspace(-0.0170, -0.0105, 131)
def prof_scaled(tt, cc, ss, mode, C=None, extra_cols=None):
    c2s = []
    for a in al_grid:
        if extra_cols is not None:
            c2s.append(fit_nuisance_profile(tt, cc, C, extra_cols, mode=mode, fixed_alpha=float(a))["chi2"])
        elif C is None:
            c2s.append(fit_wegner_exact(tt, cc, ss, mode, fixed_alpha=float(a))["chi2"])
        else:
            c2s.append(fit_gls(tt, cc, C, mode, fixed_alpha=float(a))["chi2"])
    c2s = np.array(c2s)
    n_p = (5 if mode == "M1_eq9" else 6) + (len(extra_cols) if extra_cols is not None else 0)
    dof = len(tt) - n_p
    c2_min = c2s.min()
    return (c2s - c2_min) / (c2_min / dof)

fig, ax = plt.subplots(figsize=(8.6, 5.2), dpi=160)
ax.axvspan(-0.01526 - 0.00030, -0.01526 + 0.00030, color="#1f77b4", alpha=0.14, label="Conformal Bootstrap (Chester et al. 2020)")
ax.axvspan(-0.01507 - 0.00021, -0.01507 + 0.00021, color="#2ca02c", alpha=0.14, label="Lattice MC (Hasenbusch 2019)")
ax.axvspan(-0.015154 - 0.000068, -0.015154 + 0.000068, color="#006400", alpha=0.35, label="Lattice MC (Hasenbusch 2025: -0.01515(7))")
ax.axvline(-0.01264, color="gray", ls=":", lw=1.2, label="Lipa et al. (2003) Table II Eq. (9)")

curves_f1 = [
    ("M1 Eq.(9), full N=190 (stat only)", prof_scaled(t_all, cp_all, sig_all, "M1_eq9"), "#d62728", "-", 2.2),
    ("M3 (+a_01 t^(1-a)), full N=190 (4.6σ; cf. Liu 2026)", prof_scaled(t_all, cp_all, sig_all, "M3_scalefield"), "#ff7f0e", "--", 2.1),
    ("M3 + anti-sym diff (sn-sq) [1e-7,1e-6) + u92 (3.9σ)", prof_scaled(t_tag, cp_tag, sig_tag, "M3_scalefield", C=C_rall, extra_cols=cols_antisym), "#9467bd", "-.", 2.0),
    ("M3 + free t<1e-6 steps (sq,sn) NO u92 (1.7σ, cond.)", prof_scaled(t_tag, cp_tag, sig_tag, "M3_scalefield", C=C_rall, extra_cols=cols_step1e6_no92), "#e377c2", "--", 1.8),
    ("M3 + free t<1e-6 steps (sq,sn) + u92 (0.8σ, cond.)", prof_scaled(t_tag, cp_tag, sig_tag, "M3_scalefield", C=C_rall, extra_cols=cols_step1e6_u92), "#17becf", "-", 2.0),
    ("M3 on quieter-quoted + singles, t >= 1e-7 (N=93)", prof_scaled(tt_q_no, cc_q_no, ss_q_no, "M3_scalefield"), "#1f77b4", "-", 2.0),
    ("M3 on BOTH channels, t >= 1e-6 (N=132)", prof_scaled(t_all[t_all >= 1e-6], cp_all[t_all >= 1e-6], sig_all[t_all >= 1e-6], "M3_scalefield"), "#2ca02c", "-.", 1.9),
    ("M3 on noisier-quoted + singles, t >= 1e-7 (N=93)", prof_scaled(tt_n_no, cc_n_no, ss_n_no, "M3_scalefield"), "#8c564b", ":", 1.8),
]
for lbl, yv, col, ls, lw in curves_f1:
    ax.plot(al_grid, yv, color=col, ls=ls, lw=lw, label=lbl)

for z, ylab in [(1, "1σ"), (4, "2σ"), (9, "3σ"), (16, "4σ"), (25, "5σ")]:
    ax.axhline(z, color="black", ls="--", lw=0.6, alpha=0.35)
    ax.text(-0.01692, z + 0.35, ylab, fontsize=8, color="black", alpha=0.6)
ax.set_xlim(-0.0170, -0.0108)
ax.set_ylim(0, 36)
ax.set_xlabel(r"Specific-heat critical exponent $\alpha$")
ax.set_ylabel(r"Scaled profile $\Delta\chi^2 / (\chi^2_{\min}/\mathrm{dof})$")
ax.set_title(r"Profile Likelihood of $\alpha$ on 190-pt EPS Reconstruction: RG Terms vs. Conditional Small-$t$ Offsets")
ax.legend(loc="upper right", fontsize=7.2, framealpha=0.93)
fig.tight_layout()
fig.savefig(f"{FIG_DIR}/fig1_profile_likelihood.png")
plt.close(fig)

# --- FIGURE 2: Paired Channel Discrepancy (y-axis C_p split at t<1e-6 + x-axis EPS grid resolution) ---
fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(8.5, 8.2), dpi=160, sharex=True, gridspec_kw={"height_ratios": [1.15, 0.95, 1.05]})

pair_t = np.array([0.5 * (pq["t"] + pn["t"]) for pq, pn in pairs])
pair_dcp = np.array([100.0 * (pn["cp"] - pq["cp"]) / pq["cp"] for pq, pn in pairs])
pair_err = np.array([math.sqrt(pn["sigma_dev_pct"]**2 + pq["sigma_dev_pct"]**2) for pq, pn in pairs])
pair_dt_nK = np.array([(pn["t"] - pq["t"]) * T_lam * 1e9 for pq, pn in pairs])

ax1.axhline(0.0, color="k", lw=0.8)
ax1.axvspan(1.218e-6, 2.236e-6, color="#1f77b4", alpha=0.12, label=r"95% CI on $C_p$ step onset ($2.65$–$4.87\,\mu$K)")
ax1.axvline(1e-6, color="#1f77b4", ls="-.", lw=1.4, label=r"$t = 10^{-6}$ ($2.18\,\mu$K)")
ax1.axvline(t_null2, color="#d62728", ls="--", lw=1.2, label=r"2nd HRT nulling ($13\,\mu$K; step rejected at $4.30\sigma$)")
ax1.axvline(t_null1, color="#9467bd", ls="--", lw=1.1, label=r"1st HRT nulling ($709\,\mu$K, $t=3.26\times 10^{-4}$)")
ax1.errorbar(pair_t, pair_dcp, yerr=pair_err, fmt="o", ms=3.8, color="#333333", alpha=0.50, elinewidth=0.9, capsize=2, label=f"Paired readings ({len(pairs)} pairs)")

edges = [1e-7, 3e-7, 1e-6, 3e-6, 6e-6, 3e-5, 3e-4, 3e-3, 1.1e-2]
bx, by, be = [], [], []
for lo, hi in zip(edges[:-1], edges[1:]):
    m = (pair_t >= lo) & (pair_t < hi)
    if not np.any(m): continue
    w = 1.0 / (pair_err[m] ** 2)
    bx.append(math.sqrt(lo * hi))
    by.append(np.sum(w * pair_dcp[m]) / np.sum(w))
    be.append(1.0 / math.sqrt(np.sum(w)))
ax1.errorbar(bx, by, yerr=be, fmt="s-", ms=5.5, color="#d62728", lw=1.6, capsize=3, label="Band weighted means (raw $C_p$)")
ax1.text(1.15e-7, 0.25, r"$[10^{-7},10^{-6})$: $+0.113\%\pm 0.023\%$ ($+4.82\sigma$)" + "\n" +
         r"$[10^{-6},6\times 10^{-6})$ ($2.2$–$13\,\mu$K): $-0.002\%\pm 0.014\%$ ($-0.11\sigma$)",
         fontsize=7.6, bbox=dict(boxstyle="round,pad=0.3", fc="#fff8e7", ec="#1f77b4", alpha=0.93))
ax1.set_ylim(-0.35, 0.44)
ax1.set_ylabel(r"Raw $(C_{p,\mathrm{noisy}} - C_{p,\mathrm{quiet}})/C_p$ (%)")
ax1.set_title("Paired Neighbouring Readings in Fig. 18(b): Heat-Capacity Split vs. EPS Grid Quantization")
ax1.legend(loc="upper right", fontsize=7.4)

# Middle panel: EPS 1-PS grid resolution vs observed pair |dt_nK|
tg_res = np.logspace(-7.05, -2.0, 200)
one_ps_curve = tg_res * math.log(10) * (5.0 / 10448.0) * T_lam * 1e9
ax2.plot(tg_res, one_ps_curve, "k-", lw=1.5, label=r"Fig. 18(b) 1-PS grid step ($1.102\times 10^{-3}\,\Delta T$)")
ax2.plot(tg_res, 0.5 * one_ps_curve, "k:", lw=1.1, label=r"0.5-PS rounding threshold ($7.2\,$nK at $13\,\mu$K)")
ax2.axhline(6.5, color="#2ca02c", ls="--", lw=1.3, label=r"Constant $6.5\,$nK offset (below 0.5 PS for $\Delta T \geq 13\,\mu$K)")
m_nz = np.abs(pair_dt_nK) > 0.01
ax2.plot(pair_t[m_nz], np.abs(pair_dt_nK[m_nz]), "o", ms=4.5, color="#d62728", alpha=0.8, label=r"Observed nonzero $|\Delta T|$ in Fig. 18(b)")
ax2.plot(pair_t[~m_nz], np.full(np.sum(~m_nz), 0.15), "x", ms=4.0, color="#777777", alpha=0.65, label=r"Quantized $\Delta x = 0$ pairs (plotted at $0.15\,$nK)")
ax2.axvline(1e-6, color="#1f77b4", ls="-.", lw=1.2)
ax2.axvline(t_null2, color="#d62728", ls="--", lw=1.2)
ax2.set_yscale("log")
ax2.set_ylim(0.08, 700)
ax2.set_ylabel(r"$|\Delta T_{\mathrm{pair}}|$ & grid step (nK)")
ax2.legend(loc="upper left", fontsize=7.0, ncol=2, framealpha=0.92)

# Bottom panel: Residuals of quieter vs noisier readings relative to M3@XY fitted to t >= 1e-6
o_hi_cb = fit_wegner_exact(t_all[t_all >= 1e-6], cp_all[t_all >= 1e-6], sig_all[t_all >= 1e-6], "M3_scalefield", fixed_alpha=alpha_CB)
al, Am, Bm, ac, a01, bc = o_hi_cb["params"]
def eval_m3cb(tt):
    return (Am / al) * (tt ** (-al)) * (1.0 + ac * (tt ** Delta_MC) + a01 * tt + bc * (tt ** (2.0 * Delta_MC))) + Bm

pq_t = np.array([pq["t"] for pq, _ in pairs]); pq_d = 100.0 * (np.array([pq["cp"] for pq, _ in pairs]) - eval_m3cb(pq_t)) / eval_m3cb(pq_t)
pq_e = np.array([pq["sigma_dev_pct"] for pq, _ in pairs])
pn_t = np.array([pn["t"] for _, pn in pairs]); pn_d = 100.0 * (np.array([pn["cp"] for _, pn in pairs]) - eval_m3cb(pn_t)) / eval_m3cb(pn_t)
pn_e = np.array([pn["sigma_dev_pct"] for _, pn in pairs])

ax3.axhline(0.0, color="k", lw=0.8)
ax3.axvline(1e-6, color="#1f77b4", ls="-.", lw=1.2)
ax3.axvline(t_null2, color="#d62728", ls="--", lw=1.2)
ax3.axvline(t_null1, color="#9467bd", ls="--", lw=1.1)
ax3.errorbar(pq_t, pq_d, yerr=pq_e, fmt="o", ms=3.8, color="#1f77b4", alpha=0.75, elinewidth=0.9, label=r"Quieter-quoted readings vs. 3D XY M3 ($t\geq 10^{-6}$ fit)")
ax3.errorbar(pn_t, pn_d, yerr=pn_e, fmt="^", ms=3.8, color="#d62728", alpha=0.75, elinewidth=0.9, label=r"Noisier-quoted readings vs. 3D XY M3 ($t\geq 10^{-6}$ fit)")
ax3.set_xscale("log")
ax3.set_xlim(8e-8, 1.2e-2)
ax3.set_ylim(-0.30, 0.35)
ax3.set_xlabel(r"Reduced temperature $t = 1 - T/T_\lambda$")
ax3.set_ylabel(r"$(C_p - C_{p,\mathrm{XY}})/C_{p,\mathrm{XY}}$ (%)")
ax3.legend(loc="upper right", fontsize=7.6)
fig.tight_layout()
fig.savefig(f"{FIG_DIR}/fig2_hrt_divergence.png")
plt.close(fig)

# --- FIGURE 3: Full 8-Decade Residual Map & Fisher Leverage ---
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.4, 6.2), dpi=160, sharex=True, gridspec_kw={"height_ratios": [1.3, 1.0]})
d_lo_cb = 100.0 * (cp_lo - eval_m3cb(t_lo)) / eval_m3cb(t_lo)
s_lo_pct = 100.0 * sig_lo / cp_lo
ax1.axhline(0.0, color="k", lw=0.8)
ax1.axvline(92e-9 / T_lam, color="#ff7f0e", ls="-.", lw=1.4, label=r"High-res mode switch ($92\,$nK, $t=4.23\times 10^{-8}$)")
ax1.axvline(1e-6, color="#1f77b4", ls="-.", lw=1.2, label=r"$t = 10^{-6}$ ($2.18\,\mu$K)")
ax1.axvline(t_null2, color="#d62728", ls="--", lw=1.1, label=r"2nd HRT nulling ($13\,\mu$K)")
ax1.axvspan(9e-9, 3.5e-8, color="#ff7f0e", alpha=0.14, label=r"$+0.76\%\pm 0.18\%$ ($+4.3\sigma$) Fig. 18(a) bin excess")

ax1.errorbar(t_lo, d_lo_cb, yerr=s_lo_pct, fmt="D", ms=4.5, color="#2ca02c", elinewidth=0.9, capsize=2, label="Fig. 18(a) bin-avg ($t<10^{-7}$)")
ax1.errorbar(pq_t, pq_d, yerr=pq_e, fmt="o", ms=3.5, color="#1f77b4", alpha=0.75, elinewidth=0.8, label="Fig. 18(b) quieter-quoted")
ax1.errorbar(pn_t, pn_d, yerr=pn_e, fmt="^", ms=3.5, color="#d62728", alpha=0.70, elinewidth=0.8, label="Fig. 18(b) noisier-quoted")
tg = np.logspace(-9.2, -2.0, 200)
o_m1 = fit_wegner_exact(t_all, cp_all, sig_all, "M1_eq9", Delta=0.529)
al1, Am1, Bm1, ac1, bc1 = o_m1["params"]
c_m1 = (Am1 / al1) * (tg ** (-al1)) * (1.0 + ac1 * (tg ** 0.529) + bc1 * (tg ** 1.058)) + Bm1
ax1.plot(tg, 100.0 * (c_m1 - eval_m3cb(tg)) / eval_m3cb(tg), "k-", lw=1.5, label=r"Lipa Eq.(9) minus 3D XY M3")
ax1.set_ylim(-1.2, 2.8)
ax1.set_ylabel(r"Residual vs 3D XY M3 (%)")
ax1.set_title(r"Full 8-Decade Residuals vs 3D XY ($\alpha=-0.01515$) & Decade Leverage")
ax1.legend(loc="upper right", fontsize=7.3, ncol=2)

decs = [10**k for k in range(-10, -1)]
base = fit_spec(t_all, cp_all, sig_all, "M1_eq9", Delta=0.529)
vc = ((base["cov_raw"] @ base["J"].T)[0, :]) ** 2
vc_pct = 100.0 * vc / np.sum(vc)
shares = [np.sum(vc_pct[(t_all >= lo) & (t_all < hi)]) for lo, hi in zip(decs[:-1], decs[1:])]
shares_hp = [np.sum(vc_pct[(t_all >= lo) & (t_all < hi) & (sig_pct_all < 0.010)]) for lo, hi in zip(decs[:-1], decs[1:])]
for lo, hi, sh, shp in zip(decs[:-1], decs[1:], shares, shares_hp):
    ax2.bar(lo, sh, width=(hi - lo), align="edge", color="#1f77b4", alpha=0.45, edgecolor="#1f77b4")
    if shp > 0:
        ax2.bar(lo, shp, width=(hi - lo), align="edge", color="#d62728", alpha=0.65, edgecolor="#d62728")
ax2.set_xscale("log")
ax2.set_xlim(5e-10, 1.2e-2)
ax2.set_ylim(0, 42)
ax2.set_xlabel(r"Reduced temperature $t = 1 - T/T_\lambda$")
ax2.set_ylabel(r"Share of $\mathrm{Var}(\hat{\alpha})$ (%)")
ax2.legend(handles=[
    Patch(facecolor="#1f77b4", alpha=0.45, edgecolor="#1f77b4", label=r"Total $\mathrm{Var}(\hat{\alpha})$ share by decade (Eq. 9)"),
    Patch(facecolor="#d62728", alpha=0.65, edgecolor="#d62728", label=r"High-precision pulses ($\sigma < 0.01\%$)"),
], loc="upper left", fontsize=8.0)
fig.tight_layout()
fig.savefig(f"{FIG_DIR}/fig3_full_residuals_leverage.png")
plt.close(fig)

# --- FIGURE 4: Window Cutoff Scan (t_min) + HRT Calibration Rule-Out ---
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.4), dpi=160)
tmins = [5e-10, 1e-8, 5e-8, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5]
a1_tm, e1_tm, a3_tm, e3_tm = [], [], [], []
for tm in tmins:
    m = t_all >= tm
    o1 = fit_wegner_exact(t_all[m], cp_all[m], sig_all[m], "M1_eq9")
    o3 = fit_wegner_exact(t_all[m], cp_all[m], sig_all[m], "M3_scalefield")
    a1_tm.append(o1["alpha"]); e1_tm.append(o1["err_scaled"])
    a3_tm.append(o3["alpha"]); e3_tm.append(o3["err_scaled"])

ax1.axhspan(-0.01526 - 0.00030, -0.01526 + 0.00030, color="#1f77b4", alpha=0.14, label="CB (Chester 2020)")
ax1.axhspan(-0.01507 - 0.00021, -0.01507 + 0.00021, color="#2ca02c", alpha=0.14, label="MC (Hasenbusch 2019)")
ax1.axhspan(-0.015154 - 0.000068, -0.015154 + 0.000068, color="#006400", alpha=0.35, label="MC (Hasenbusch 2025)")
ax1.errorbar(tmins, a1_tm, yerr=e1_tm, fmt="o-", color="#d62728", capsize=3, label="M1 Eq.(9) [no $a_{0,1} t$]")
ax1.errorbar(tmins, a3_tm, yerr=e3_tm, fmt="s-", color="#1f77b4", capsize=3, label="M3 Wegner + $a_{0,1} t$")
ax1.set_xscale("log")
ax1.set_xlabel(r"Lower cutoff $t_{\min}$ (with $t_{\max} = 10^{-2}$)")
ax1.set_ylabel(r"Fitted exponent $\hat{\alpha}$")
ax1.set_title(r"Stability vs. Lower Cutoff $t_{\min}$")
ax1.set_ylim(-0.0175, -0.0110)
ax1.legend(loc="lower left", fontsize=8.0)

grt9_dT = np.array([p["dT_mK"] for p in f49["fig9_grt"]])
grt9_res = np.array([p["resid_uK"] for p in f49["fig9_grt"]])
ax2.axhline(0.0, color="k", lw=0.8)
ax2.axvspan(-22.0, 0.0, color="#2ca02c", alpha=0.08, label=r"$C_p$ measurement window ($[-22, 0]\,$mK)")
ax2.plot(grt9_dT, grt9_res, "o", ms=3.8, color="#333333", alpha=0.7, label=r"Flight GRT#1 $-$ HRT Eq.(5) (rms $2.79\,\mu$K)")
dT_g = np.linspace(-50.0, 0.0, 200)
ug = (dT_g * 1e-3) / 0.022
dT_m1_req = 42.98*ug + 82.55*ug**2 + 56.96*ug**3 + 12.80*ug**4
dT_m1_req -= np.mean(dT_m1_req)
ax2.plot(dT_g, dT_m1_req, "-", color="#d62728", lw=1.8, label=r"Joint-fit deg-4 distortion for M1@XY ($\Delta\chi^2_{\mathrm{cal}}=+32$, still $\chi^2_{C_p}=330$)")
ax2.set_xlim(-51, 1)
ax2.set_ylim(-11, 11)
ax2.set_xlabel(r"$T - T_\lambda$ (mK)")
ax2.set_ylabel(r"$T_{\mathrm{GRT}} - T_{\mathrm{HRT}}$ ($\mu$K)")
ax2.set_title("Flight HRT Calibration Constraint (Fig. 9, 50 mK)")
ax2.legend(loc="lower left", fontsize=7.4)
fig.tight_layout()
fig.savefig(f"{FIG_DIR}/fig4_window_and_calibration.png")
plt.close(fig)
print(f"\nSaved 4 updated diagnostic figures to {FIG_DIR}/")
