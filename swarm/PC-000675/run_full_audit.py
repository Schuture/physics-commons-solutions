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

# Band-by-band empirical pair correlation r(t) & full r-scan across [0.00, 0.88]
from refit_raw_epaps import scan_r_dependence, decompose_pair_chi2, joint_alpha_r_profile_lr, crv_pair_clustered
print("\n==================== FULL PAIR-CORRELATION r-SCAN, JOINT-(alpha,r) LR & REML AUDIT ====================")
corr_pairs_ord = [(i1, i2) if tag_arr[i1] == "quiet" else (i2, i1) for i1, i2 in corr_pairs_chk]
r_fine = np.round(np.linspace(0.0, 0.88, 45), 4).tolist()
r_report_pts = [0.0, 0.2, 0.3, 0.38, 0.4, 0.5, 0.58, 0.6, 0.7, 0.8, 0.84]
r_audit_models = [
    ("1a_M3_base", "1a. M3_scalefield (no offsets)", []),
    ("2b_antisym", "2b. M3 + anti-sym [1e-7,1e-6) + u92", cols_antisym),
    ("2c_step13", "2c. M3 + const step <13 uK + u92", cols_step13),
    ("2d_step1e6_no92", "2d. M3 + free steps <1e-6 NO u92", cols_step1e6_no92),
    ("2e_step1e6_u92", "2e. M3 + free steps <1e-6 + u92", cols_step1e6_u92),
    ("2f_stepind_u92", "2f. M3 + free steps [1e-7,1e-6) + u92", cols_step1e6_ind_u92),
]
r_audit_out = {"n_pairs": len(corr_pairs_ord), "N": N_tot, "models": {}}
for mkey, mlbl, mcols in r_audit_models:
    srows = scan_r_dependence(t_tag, cp_tag, sig_tag, corr_pairs_ord, mcols, r_fine)
    bf = min(srows, key=lambda x: x["n2ll_fix"])
    bs = min(srows, key=lambda x: x["n2ll_sc"])
    ci_fix = [x["r"] for x in srows if x["n2ll_fix"] - bf["n2ll_fix"] <= 3.841]
    ci_sc = [x["r"] for x in srows if x["n2ll_sc"] - bs["n2ll_sc"] <= 3.841]
    r0_row = srows[0]
    r84_row = [x for x in srows if abs(x["r"] - 0.84) < 1e-6][0]
    mid_rows = [x for x in srows if 0.40 - 1e-6 <= x["r"] <= 0.60 + 1e-6]
    print(f"  {mlbl:40s} | r_MLE(fix)={bf['r']:.2f} [{min(ci_fix):.2f},{max(ci_fix):.2f}] z_sc={bf['z_sc_xy']:.2f}s (c2/dof={bf['chi2_red']:.2f}) | "
          f"r_MLE(sc)={bs['r']:.2f} z_sc={bs['z_sc_xy']:.2f}s | r in [0.4,0.6]: {min(x['z_sc_xy'] for x in mid_rows):.2f}-{max(x['z_sc_xy'] for x in mid_rows):.2f}s | "
          f"r=0..0.84: {r0_row['z_sc_xy']:.2f}->{r84_row['z_sc_xy']:.2f}s (diff chi2 {r0_row['chi2_diff']:.1f}->{r84_row['chi2_diff']:.1f}, NLL pen +{r84_row['n2ll_fix']-bf['n2ll_fix']:.1f})")
    r_audit_out["models"][mkey] = {
        "label": mlbl, "r_mle_fix": bf["r"], "ci95_fix": [min(ci_fix), max(ci_fix)], "at_mle_fix": bf,
        "r_mle_sc": bs["r"], "ci95_sc": [min(ci_sc), max(ci_sc)], "at_mle_sc": bs,
        "at_r0": r0_row, "at_r084": r84_row,
        "z_sc_range_04_06": [min(x["z_sc_xy"] for x in mid_rows), max(x["z_sc_xy"] for x in mid_rows)],
        "joint_alpha_r_lr": joint_alpha_r_profile_lr(t_tag, cp_tag, sig_tag, corr_pairs_ord, mcols, Delta=Delta_MC),
        "crv_sandwich": [crv_pair_clustered(t_tag, cp_tag, sig_tag, corr_pairs_ord, mcols, r_work=rw_c, Delta=Delta_MC)
                         for rw_c in (0.0, 0.38, 0.58, 0.84)],
        "grid": srows
    }
    jl = r_audit_out["models"][mkey]["joint_alpha_r_lr"]
    print(f"    -> Joint-(alpha,r) LR: scale-prof r_H1={jl['r_h1_sc']:.3f}, r_H0={jl['r_h0_sc_xy']:.3f}, "
          f"z_LR={jl['z_lr_sc_xy']:.2f}s (Bartlett dof-corr={jl['z_lr_bartlett_xy']:.2f}s @-0.01515 / {jl['z_lr_bartlett_cb']:.2f}s @-0.01525) | "
          f"REML r_hat={jl['r_reml']:.3f} (z_sc={jl['z_sc_at_reml_xy']:.2f}s)")

# Cochran ANOVA unbinning scaling check (replacing 22 Fig. 18a bins with +1400 unbinned t<1e-7 points)
anova_out = {}
for mkey_a in ("2b_antisym", "2c_step13"):
    md_a = r_audit_out["models"][mkey_a]
    rows_a = []
    for rv_t in (0.0, 0.40, 0.50, 0.60, 0.84):
        g_pt = min(md_a["grid"], key=lambda x: abs(x["r"] - rv_t))
        dc2_a = (g_pt["z_raw_xy"] ** 2)
        c2b_a, dofb_a = g_pt["chi2"], g_pt["dof"]
        rows_a.append({
            "r": rv_t, "z_eps": g_pt["z_sc_xy"],
            "z_unb_s10": math.sqrt(max(0.0, dc2_a / ((c2b_a + 1400.0 * 1.0) / (dofb_a + 1400.0)))),
            "z_unb_s14": math.sqrt(max(0.0, dc2_a / ((c2b_a + 1400.0 * 1.4) / (dofb_a + 1400.0)))),
            "z_unb_s16": math.sqrt(max(0.0, dc2_a / ((c2b_a + 1400.0 * 1.6) / (dofb_a + 1400.0)))),
        })
    anova_out[mkey_a] = rows_a
r_audit_out["cochran_anova_unbinning"] = anova_out

# Diagnostic: sensitivity of naive r_emp(Eq. 9) to Table II parameter rounding
from extract_eps_data import lipa_eq9 as lipa_eq9_eps
rounding_diag = []
for lbl_rd, dB, dal in [("Exact EPS ref", 0.0, 0.0), ("dB=+0.005 J/(mol K)", 0.005, 0.0),
                        ("dB=+0.010 J/(mol K)", 0.010, 0.0), ("dB=+0.020 J/(mol K)", 0.020, 0.0),
                        ("d_alpha=+5e-6", 0.0, 5e-6)]:
    ref_rd = ((5.6537) / (-0.01264 + dal)) * (t_tag ** (0.01264 - dal)) * (1.0 - 0.0157 * (t_tag ** 0.529) + 0.3311 * (t_tag ** 1.058)) + (460.19 + dB)
    z_rd = (cp_tag - ref_rd) / sig_tag
    zq_rd = np.array([z_rd[iq] for iq, _ in corr_pairs_ord])
    zn_rd = np.array([z_rd[ino] for _, ino in corr_pairs_ord])
    r_val_rd = float(np.corrcoef(zq_rd, zn_rd)[0, 1])
    rounding_diag.append({"perturbation": lbl_rd, "r_emp_eq9": r_val_rd})
r_audit_out["table2_rounding_diagnostic"] = rounding_diag

# Also record without-u92 and M3_all3 natural-prior robustness across r
r_audit_out["no_u92_and_m3all3_checks"] = {}
for lbl_nu, cols_nu in [("2b_no_u92", [(wn_1e6_ind - wq_1e6_ind) * cp_tag]), ("2c_no_u92", [wq_13 * cp_tag, wn_13 * cp_tag])]:
    sr_nu = scan_r_dependence(t_tag, cp_tag, sig_tag, corr_pairs_ord, cols_nu, [0.0, 0.38, 0.58, 0.84])
    r_audit_out["no_u92_and_m3all3_checks"][lbl_nu] = [{k: x[k] for k in ("r", "z_sc_xy", "chi2_red")} for x in sr_nu]
for lbl_m3r, cols_m3r in [("2b_m3all3", cols_antisym), ("2c_m3all3", cols_step13)]:
    res_m3r = []
    for rv_m in [0.0, 0.40, 0.58, 0.84]:
        cp_l = corr_pairs_ord if rv_m > 0 else ()
        on = fit_prof_fast(t_tag, cp_tag, sig_tag, cp_l, rv_m, cols_m3r, mode="M3_all3", reg_c1=50.0, reg_a01=5.0, reg_bc=5.0)
        onx = fit_prof_fast(t_tag, cp_tag, sig_tag, cp_l, rv_m, cols_m3r, mode="M3_all3", fixed_alpha=alpha_CB, reg_c1=50.0, reg_a01=5.0, reg_bc=5.0)
        res_m3r.append({"r": rv_m, "z_sc_xy_nat": math.sqrt(max(0.0, (onx["chi2"] - on["chi2"]) / (on["chi2_data"] / on["dof"])))})
    r_audit_out["no_u92_and_m3all3_checks"][lbl_m3r] = res_m3r

# 3-band heteroskedastic r(t) = (r1, r2, r3) joint profile LR (Bartlett dof-corrected)
from scipy.optimize import minimize as _sp_minimize, minimize_scalar as _sp_min_sc
from refit_raw_epaps import whiten_2x2 as _whiten_2x2_fa
band_pairs_3 = [[], [], []]
for iq_3, ino_3 in corr_pairs_ord:
    tm_3 = 0.5 * (t_tag[iq_3] + t_tag[ino_3])
    band_pairs_3[0 if tm_3 < 1e-6 else (1 if tm_3 < 1e-4 else 2)].append((iq_3, ino_3))

def _whiten_3band(arr, r3):
    out = np.asarray(arr, dtype=float) / (sig_tag if arr.ndim == 1 else sig_tag[:, None])
    for b_i, rv_b in enumerate(r3):
        if rv_b <= 0.0: continue
        inv_p = 1.0 / math.sqrt(2.0 * (1.0 + rv_b))
        inv_m = 1.0 / math.sqrt(2.0 * (1.0 - rv_b))
        for iq_3, ino_3 in band_pairs_3[b_i]:
            a_v, b_v = out[iq_3].copy(), out[ino_3].copy()
            out[iq_3] = (a_v + b_v) * inv_p
            out[ino_3] = (b_v - a_v) * inv_m
    return out

def _fit_3band_chi2(mcols, r3, fal=None):
    yw3 = _whiten_3band(cp_tag, r3)
    def _ev(al_v):
        u0 = (t_tag ** (-al_v)) / al_v
        X = np.column_stack([u0, np.ones(N_tot), u0 * (t_tag ** Delta_MC), u0 * t_tag, u0 * (t_tag ** (2.0 * Delta_MC))] + list(mcols))
        Xw = _whiten_3band(X, r3)
        th, _, _, _ = np.linalg.lstsq(Xw, yw3, rcond=None)
        return float(np.sum((Xw @ th - yw3) ** 2))
    if fal is not None: return _ev(fal), fal
    res = _sp_min_sc(_ev, bounds=(-0.025, -0.005), method="bounded", options={"xatol": 5e-6})
    return float(res.fun), float(res.x)

het_r_out = {}
print("   -> 3-Band Heteroskedastic r(t) = (r1[1e-7..1e-6], r2[1e-6..1e-4], r3[1e-4..1e-2]) Joint Profile LR:")
for mkey_3, mcols_3 in [("2b_antisym", cols_antisym), ("2c_step13", cols_step13),
                        ("2d_step1e6_no92", cols_step1e6_no92), ("2e_step1e6_u92", cols_step1e6_u92),
                        ("2f_stepind_u92", cols_step1e6_ind_u92)]:
    dof_3 = N_tot - (6 + len(mcols_3))
    def _obj3(r3, fal=None):
        if any(rv < 0.0 or rv > 0.92 for rv in r3): return 1e9
        c2_3, _ = _fit_3band_chi2(mcols_3, r3, fal=fal)
        ld_3 = sum(len(band_pairs_3[b_i]) * math.log(1.0 - r3[b_i] ** 2) for b_i in range(3))
        return N_tot * math.log(c2_3 / N_tot) + ld_3
    r1_3 = _sp_minimize(lambda r3: _obj3(r3, None), [0.55, 0.65, 0.55], method="Nelder-Mead",
                        options={"xatol": 3e-3, "fatol": 1e-3, "maxiter": 180})
    r0_3 = _sp_minimize(lambda r3: _obj3(r3, alpha_CB), r1_3.x, method="Nelder-Mead",
                        options={"xatol": 3e-3, "fatol": 1e-3, "maxiter": 180})
    dlr_3 = max(0.0, float(r0_3.fun - r1_3.fun))
    z_lr_3 = math.sqrt(dlr_3); z_bart_3 = math.sqrt((dof_3 / N_tot) * dlr_3)
    _, al1_3 = _fit_3band_chi2(mcols_3, r1_3.x, None)
    het_r_out[mkey_3] = {"r_h1": [float(v) for v in r1_3.x], "r_h0": [float(v) for v in r0_3.x],
                         "alpha_h1": al1_3, "z_lr_xy": z_lr_3, "z_bartlett_xy": z_bart_3}
    print(f"      {mkey_3:18s}: r_H1=({r1_3.x[0]:.2f},{r1_3.x[1]:.2f},{r1_3.x[2]:.2f}) -> "
          f"r_H0=({r0_3.x[0]:.2f},{r0_3.x[1]:.2f},{r0_3.x[2]:.2f}) | z_LR={z_lr_3:.2f}s (Bartlett {z_bart_3:.2f}s)")
r_audit_out["heteroskedastic_3band_r_lr"] = het_r_out

# Vectorized 2,000-draw FULL NONLINEAR pair-clustered Rademacher wild bootstrap (verifying CRV SEs!)
_used_wb = set(); _clusters_wb = []
for iq_w, ino_w in corr_pairs_ord:
    _clusters_wb.append([iq_w, ino_w]); _used_wb.add(iq_w); _used_wb.add(ino_w)
for i_w in range(N_tot):
    if i_w not in _used_wb: _clusters_wb.append([i_w])
G_wb = len(_clusters_wb)

def _full_nl_wild_boot(mcols, rw_b, B=2000, seed=2026):
    cp_l = corr_pairs_ord if rw_b > 0 else ()
    o0 = fit_prof_fast(t_tag, cp_tag, sig_tag, cp_l, rw_b, mcols, mode="M3_scalefield", Delta=Delta_MC)
    al0, th0 = o0["alpha"], o0["theta"]
    u0 = (t_tag ** (-al0)) / al0
    X0 = np.column_stack([u0, np.ones(N_tot), u0 * (t_tag ** Delta_MC), u0 * t_tag, u0 * (t_tag ** (2.0 * Delta_MC))] + list(mcols))
    yhat = X0 @ th0; resid = cp_tag - yhat
    rng = np.random.default_rng(seed)
    signs = rng.choice([-1.0, 1.0], size=(G_wb, B))
    mult = np.empty((N_tot, B))
    for g_i, idxs_g in enumerate(_clusters_wb):
        for idx_g in idxs_g: mult[idx_g, :] = signs[g_i, :]
    Yw_b = _whiten_2x2_fa(yhat[:, None] + resid[:, None] * mult, sig_tag, cp_l, rw_b)
    w_ones = _whiten_2x2_fa(np.ones(N_tot), sig_tag, cp_l, rw_b)
    w_cols = [_whiten_2x2_fa(c, sig_tag, cp_l, rw_b) for c in mcols]
    ag = np.linspace(-0.0195, -0.0085, 111)
    C2_g = np.empty((len(ag), B))
    for k_g, av_g in enumerate(ag):
        u_g = (t_tag ** (-av_g)) / av_g
        Xw_g = np.column_stack([_whiten_2x2_fa(u_g, sig_tag, cp_l, rw_b), w_ones,
                                _whiten_2x2_fa(u_g * (t_tag ** Delta_MC), sig_tag, cp_l, rw_b),
                                _whiten_2x2_fa(u_g * t_tag, sig_tag, cp_l, rw_b),
                                _whiten_2x2_fa(u_g * (t_tag ** (2.0 * Delta_MC)), sig_tag, cp_l, rw_b)] + w_cols)
        Q_g, _ = np.linalg.qr(Xw_g, mode="reduced")
        C2_g[k_g, :] = np.sum((Yw_b - Q_g @ (Q_g.T @ Yw_b)) ** 2, axis=0)
    im = np.argmin(C2_g, axis=0)
    als_b = np.empty(B)
    for b_i in range(B):
        idx_m = im[b_i]
        if 0 < idx_m < len(ag) - 1:
            yl, yc, yr = C2_g[idx_m - 1, b_i], C2_g[idx_m, b_i], C2_g[idx_m + 1, b_i]
            den = yl - 2.0 * yc + yr
            als_b[b_i] = ag[idx_m] + (0.5 * (yl - yr) / den) * (ag[1] - ag[0]) if den > 0 else ag[idx_m]
        else:
            als_b[b_i] = ag[idx_m]
    se_b = float(np.std(als_b, ddof=1))
    return {"r_work": rw_b, "B": B, "alpha": al0, "se_nl_wild": se_b, "z_nl_wild_xy": abs(al0 - alpha_CB) / se_b,
            "se_gls_sc": o0["err_scaled"]}

nl_wild_out = {}
print("   -> 2,000-Draw Full Nonlinear Pair-Clustered Rademacher Wild Bootstrap:")
for mkey_w, mcols_w in [("2b_antisym", cols_antisym), ("2c_step13", cols_step13)]:
    nl_wild_out[mkey_w] = [_full_nl_wild_boot(mcols_w, rw_v) for rw_v in (0.0, 0.58, 0.84)]
    s_w = " | ".join([f"r_w={x['r_work']:.2f}: SE={x['se_nl_wild']:.5f} (z={x['z_nl_wild_xy']:.2f}s vs GLS {x['se_gls_sc']:.5f})"
                      for x in nl_wild_out[mkey_w]])
    print(f"      {mkey_w:12s}: {s_w}")
r_audit_out["full_nl_wild_bootstrap"] = nl_wild_out

# 10,000-draw Cameron-Gelbach-Miller (2008) H0-Restricted Pair-Clustered Wild Bootstrap (WCR, finite-sample exact, r-free)
from scipy.stats import norm as _sp_norm
def _wcr_wild_boot(mcols, rw_b, B=10000, seed=2026):
    cp_l = corr_pairs_ord if rw_b > 0 else ()
    o1 = fit_prof_fast(t_tag, cp_tag, sig_tag, cp_l, rw_b, mcols, mode="M3_scalefield", Delta=Delta_MC)
    o0 = fit_prof_fast(t_tag, cp_tag, sig_tag, cp_l, rw_b, mcols, mode="M3_scalefield", Delta=Delta_MC, fixed_alpha=alpha_CB)
    dof_b = o1["dof"]
    F_obs = (o0["chi2"] - o1["chi2"]) / (o1["chi2"] / dof_b)
    u0h = (t_tag ** (-alpha_CB)) / alpha_CB
    Xh = np.column_stack([u0h, np.ones(N_tot), u0h * (t_tag ** Delta_MC), u0h * t_tag, u0h * (t_tag ** (2.0 * Delta_MC))] + list(mcols))
    yhat_h0 = Xh @ o0["theta"]; resid_h0 = cp_tag - yhat_h0
    rng = np.random.default_rng(seed)
    signs = rng.choice([-1.0, 1.0], size=(G_wb, B))
    mult = np.empty((N_tot, B))
    for g_i, idxs_g in enumerate(_clusters_wb):
        for idx_g in idxs_g: mult[idx_g, :] = signs[g_i, :]
    Yw_b = _whiten_2x2_fa(yhat_h0[:, None] + resid_h0[:, None] * mult, sig_tag, cp_l, rw_b)
    w_ones = _whiten_2x2_fa(np.ones(N_tot), sig_tag, cp_l, rw_b)
    w_cols = [_whiten_2x2_fa(c, sig_tag, cp_l, rw_b) for c in mcols]
    Q0, _ = np.linalg.qr(_whiten_2x2_fa(Xh, sig_tag, cp_l, rw_b), mode="reduced")
    c2_h0_b = np.sum((Yw_b - Q0 @ (Q0.T @ Yw_b)) ** 2, axis=0)
    ag = np.linspace(-0.0195, -0.0105, 91)
    c2_h1_b = c2_h0_b.copy()
    for av_g in ag:
        u_g = (t_tag ** (-av_g)) / av_g
        Xw_g = np.column_stack([_whiten_2x2_fa(u_g, sig_tag, cp_l, rw_b), w_ones,
                                _whiten_2x2_fa(u_g * (t_tag ** Delta_MC), sig_tag, cp_l, rw_b),
                                _whiten_2x2_fa(u_g * t_tag, sig_tag, cp_l, rw_b),
                                _whiten_2x2_fa(u_g * (t_tag ** (2.0 * Delta_MC)), sig_tag, cp_l, rw_b)] + w_cols)
        Q_g, _ = np.linalg.qr(Xw_g, mode="reduced")
        np.minimum(c2_h1_b, np.sum((Yw_b - Q_g @ (Q_g.T @ Yw_b)) ** 2, axis=0), out=c2_h1_b)
    F_boot = (c2_h0_b - c2_h1_b) / (c2_h1_b / dof_b)
    exceed = int(np.sum(F_boot >= F_obs))
    p_wcr = (1.0 + exceed) / (B + 1.0)
    return {"r_work": rw_b, "B": B, "F_obs": float(F_obs), "z_gls": math.sqrt(max(0.0, F_obs)),
            "exceed": exceed, "p_wcr": float(p_wcr), "z_wcr_xy": float(_sp_norm.isf(0.5 * p_wcr))}

wcr_out = {}
print("   -> 10,000-Draw H0-Restricted Pair-Clustered Wild Bootstrap (WCR, finite-sample exact, r-free):")
for mkey_c, mcols_c in [("2b_antisym", cols_antisym), ("2c_step13", cols_step13),
                        ("2d_step1e6_no92", cols_step1e6_no92), ("2e_step1e6_u92", cols_step1e6_u92),
                        ("2f_stepind_u92", cols_step1e6_ind_u92)]:
    wcr_out[mkey_c] = [_wcr_wild_boot(mcols_c, rw_v) for rw_v in (0.0, 0.58, 0.84)]
    s_c = " | ".join([f"r_w={x['r_work']:.2f}: z_WCR={x['z_wcr_xy']:.2f}s (p={x['p_wcr']:.4g} vs GLS {x['z_gls']:.2f}s)"
                      for x in wcr_out[mkey_c]])
    print(f"      {mkey_c:16s}: {s_c}")
r_audit_out["wcr_h0_wild_bootstrap_10k"] = wcr_out

# Joint-(alpha, r) Bartlett LR across channel-asymmetry fraction lambda in [0, 1]
lam_jl_out = []
print("   -> Joint-(alpha, r) Bartlett LR vs. Channel-Asymmetry Fraction lambda (t < 1e-6 + u92):")
for lam_j in (0.0, 0.50, 0.75, 0.85, 0.90, 1.00):
    col_lj = (lam_j * wn_1e6 - (1.0 - lam_j) * wq_1e6) * cp_tag
    jlj = joint_alpha_r_profile_lr(t_tag, cp_tag, sig_tag, corr_pairs_ord, [col_lj, w92 * cp_tag], Delta=Delta_MC)
    jlj["lambda"] = lam_j
    lam_jl_out.append(jlj)
    print(f"      lam={lam_j:4.2f}: r_H1={jlj['r_h1_sc']:.3f} -> r_H0={jlj['r_h0_sc_xy']:.3f} | "
          f"Bartlett LR={jlj['z_lr_bartlett_xy']:.2f}s | REML r={jlj['r_reml']:.3f} ({jlj['z_sc_at_reml_xy']:.2f}s)")
r_audit_out["joint_lr_lambda_scan"] = lam_jl_out

# Nonparametric cluster-pairs resampling bootstrap (G=115 clusters with replacement, B=300)
np_cp_out = {}
print("   -> Nonparametric Cluster-Pairs Resampling Bootstrap (G=115 clusters, B=300):")
for mkey_p, mcols_p in [("2b_antisym", cols_antisym), ("2c_step13", cols_step13)]:
    np_cp_out[mkey_p] = []
    for rw_p in (0.0, 0.58, 0.84):
        cp_l = corr_pairs_ord if rw_p > 0 else ()
        o0_p = fit_prof_fast(t_tag, cp_tag, sig_tag, cp_l, rw_p, mcols_p, mode="M3_scalefield", Delta=Delta_MC)
        al0_p = o0_p["alpha"]
        yw0_p = _whiten_2x2_fa(cp_tag, sig_tag, cp_l, rw_p)
        w_ones_p = _whiten_2x2_fa(np.ones(N_tot), sig_tag, cp_l, rw_p)
        w_cols_p = [_whiten_2x2_fa(c, sig_tag, cp_l, rw_p) for c in mcols_p]
        rng_p = np.random.default_rng(2026)
        B_p = 300
        mult_gp = rng_p.multinomial(G_wb, np.full(G_wb, 1.0 / G_wb), size=B_p).T
        sw_p = np.empty((N_tot, B_p))
        for g_i, idxs_g in enumerate(_clusters_wb):
            s_g = np.sqrt(mult_gp[g_i, :])
            for idx_g in idxs_g: sw_p[idx_g, :] = s_g
        ag_p = np.linspace(-0.0195, -0.0095, 101)
        Xg_p = [np.column_stack([_whiten_2x2_fa((t_tag ** (-av)) / av, sig_tag, cp_l, rw_p), w_ones_p,
                                 _whiten_2x2_fa(((t_tag ** (-av)) / av) * (t_tag ** Delta_MC), sig_tag, cp_l, rw_p),
                                 _whiten_2x2_fa(((t_tag ** (-av)) / av) * t_tag, sig_tag, cp_l, rw_p),
                                 _whiten_2x2_fa(((t_tag ** (-av)) / av) * (t_tag ** (2.0 * Delta_MC)), sig_tag, cp_l, rw_p)] + w_cols_p)
                for av in ag_p]
        als_p = np.empty(B_p)
        for b_i in range(B_p):
            wb = sw_p[:, b_i]; nz = wb > 0; y_b = yw0_p[nz] * wb[nz]
            best_c2, best_k = 1e18, 0
            for k in range(0, len(ag_p), 4):
                Xb = Xg_p[k][nz] * wb[nz, None]
                th_b, _, _, _ = np.linalg.lstsq(Xb, y_b, rcond=None)
                c2_b = float(np.sum((Xb @ th_b - y_b) ** 2))
                if c2_b < best_c2: best_c2, best_k = c2_b, k
            lo_k, hi_k = max(0, best_k - 4), min(len(ag_p) - 1, best_k + 4)
            c2_loc = [float(np.sum(((Xg_p[k][nz] * wb[nz, None]) @ np.linalg.lstsq(Xg_p[k][nz] * wb[nz, None], y_b, rcond=None)[0] - y_b) ** 2))
                      for k in range(lo_k, hi_k + 1)]
            im = int(np.argmin(c2_loc)); kb = lo_k + im
            if 0 < im < len(c2_loc) - 1 and (c2_loc[im - 1] - 2.0 * c2_loc[im] + c2_loc[im + 1]) > 0:
                als_p[b_i] = ag_p[kb] + (0.5 * (c2_loc[im - 1] - c2_loc[im + 1]) / (c2_loc[im - 1] - 2.0 * c2_loc[im] + c2_loc[im + 1])) * (ag_p[1] - ag_p[0])
            else:
                als_p[b_i] = ag_p[kb]
        se_p = float(np.std(als_p, ddof=1))
        ci_p = [float(v) for v in np.percentile(als_p, [2.5, 97.5])]
        np_cp_out[mkey_p].append({"r_work": rw_p, "B": B_p, "alpha": al0_p, "se_pairs_boot": se_p,
                                  "z_pairs_xy": abs(al0_p - alpha_CB) / se_p, "ci95": ci_p})
    print(f"      {mkey_p:12s}: " + " | ".join([f"r_w={x['r_work']:.2f}: SE={x['se_pairs_boot']:.5f} (z={x['z_pairs_xy']:.2f}s)" for x in np_cp_out[mkey_p]]))
r_audit_out["nonparam_cluster_pairs_bootstrap"] = np_cp_out

# Finite-sample parametric MC calibration of joint-(alpha, r) scale-profiled Bartlett LR (B=200 under H0)
bart_mc_out = {}
print("   -> Finite-Sample Parametric MC Calibration of Joint-(alpha, r) Bartlett LR (B=200 under H0):")
for mkey_m, mcols_m in [("2b_antisym", cols_antisym), ("2c_step13", cols_step13)]:
    jl_m = r_audit_out["models"][mkey_m]["joint_alpha_r_lr"]
    r_h0_m = jl_m["r_h0_sc_xy"]
    o_h0_m = fit_prof_fast(t_tag, cp_tag, sig_tag, corr_pairs_ord, r_h0_m, mcols_m, mode="M3_scalefield", Delta=Delta_MC, fixed_alpha=alpha_CB)
    s_h0_m = math.sqrt(o_h0_m["chi2_data"] / o_h0_m["dof"])
    u0h_m = (t_tag ** (-alpha_CB)) / alpha_CB
    Xh_m = np.column_stack([u0h_m, np.ones(N_tot), u0h_m * (t_tag ** Delta_MC), u0h_m * t_tag, u0h_m * (t_tag ** (2.0 * Delta_MC))] + list(mcols_m))
    mu_h0_m = Xh_m @ o_h0_m["theta"]; dof_m = o_h0_m["dof"] - 1
    rng_m = np.random.default_rng(77); B_m = 200
    Y_mc = np.broadcast_to(mu_h0_m[:, None], (N_tot, B_m)).copy()
    pset_m = set()
    for iq_m, ino_m in corr_pairs_ord:
        z1 = rng_m.normal(0.0, 1.0, size=B_m)
        z2 = r_h0_m * z1 + math.sqrt(1.0 - r_h0_m ** 2) * rng_m.normal(0.0, 1.0, size=B_m)
        Y_mc[iq_m, :] += s_h0_m * sig_tag[iq_m] * z1
        Y_mc[ino_m, :] += s_h0_m * sig_tag[ino_m] * z2
        pset_m.add(iq_m); pset_m.add(ino_m)
    for i_m in range(N_tot):
        if i_m not in pset_m:
            Y_mc[i_m, :] += s_h0_m * sig_tag[i_m] * rng_m.normal(0.0, 1.0, size=B_m)
    n2_h0_m = np.full(B_m, 1e18); n2_h1_m = np.full(B_m, 1e18)
    for rv_m in np.linspace(0.0, 0.80, 17):
        cp_lm = corr_pairs_ord if rv_m > 0 else ()
        ld_m = len(corr_pairs_ord) * math.log(1.0 - rv_m * rv_m)
        Yw_m = _whiten_2x2_fa(Y_mc, sig_tag, cp_lm, rv_m)
        Q0_m, _ = np.linalg.qr(_whiten_2x2_fa(Xh_m, sig_tag, cp_lm, rv_m), mode="reduced")
        n2_0m = N_tot * np.log(np.sum((Yw_m - Q0_m @ (Q0_m.T @ Yw_m)) ** 2, axis=0) / N_tot) + ld_m
        np.minimum(n2_h0_m, n2_0m, out=n2_h0_m); np.minimum(n2_h1_m, n2_0m, out=n2_h1_m)
        w1_m = _whiten_2x2_fa(np.ones(N_tot), sig_tag, cp_lm, rv_m)
        wc_m = [_whiten_2x2_fa(c, sig_tag, cp_lm, rv_m) for c in mcols_m]
        for av_m in np.linspace(-0.0175, -0.0125, 51):
            u_m = (t_tag ** (-av_m)) / av_m
            Xw_m = np.column_stack([_whiten_2x2_fa(u_m, sig_tag, cp_lm, rv_m), w1_m,
                                    _whiten_2x2_fa(u_m * (t_tag ** Delta_MC), sig_tag, cp_lm, rv_m),
                                    _whiten_2x2_fa(u_m * t_tag, sig_tag, cp_lm, rv_m),
                                    _whiten_2x2_fa(u_m * (t_tag ** (2.0 * Delta_MC)), sig_tag, cp_lm, rv_m)] + wc_m)
            Q_m, _ = np.linalg.qr(Xw_m, mode="reduced")
            n2_1m = N_tot * np.log(np.sum((Yw_m - Q_m @ (Q_m.T @ Yw_m)) ** 2, axis=0) / N_tot) + ld_m
            np.minimum(n2_h1_m, n2_1m, out=n2_h1_m)
    lr_raw_m = np.maximum(0.0, n2_h0_m - n2_h1_m); lr_b_m = (dof_m / N_tot) * lr_raw_m
    z_emp_m = math.sqrt((1.0 / float(np.mean(lr_raw_m))) * (jl_m["z_lr_sc_xy"] ** 2))
    bart_mc_out[mkey_m] = {"B": B_m, "r_h0": r_h0_m, "mean_lr_raw": float(np.mean(lr_raw_m)),
                           "mean_lr_bart": float(np.mean(lr_b_m)), "type1_at_005": float(np.mean(lr_b_m > 3.841)),
                           "z_emp_bart_xy": z_emp_m, "z_analytic_bart_xy": jl_m["z_lr_bartlett_xy"]}
    print(f"      {mkey_m:12s}: E[LR_Bart]={np.mean(lr_b_m):.3f} (ideal 1.000), P(>3.841)={np.mean(lr_b_m>3.841):.3f}, emp z={z_emp_m:.2f}s (analytic {jl_m['z_lr_bartlett_xy']:.2f}s)")
r_audit_out["bartlett_mc_calibration"] = bart_mc_out

with open(os.path.join(BASE_DIR, "r_sensitivity_audit.json"), "w") as f:
    json.dump(r_audit_out, f, indent=2)
print("Saved r_sensitivity_audit.json")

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

C_rmle = make_pair_cov(0.58)
curves_f1 = [
    ("M1 Eq.(9), full N=190 (stat only)", prof_scaled(t_all, cp_all, sig_all, "M1_eq9"), "#d62728", "-", 2.2),
    (r"M3 ($+a_{0,1}t^{1-\alpha}$), full N=190 ($4.6\sigma$; cf. Liu 2026)", prof_scaled(t_all, cp_all, sig_all, "M3_scalefield"), "#ff7f0e", "--", 2.1),
    (r"M3 + anti-sym $[10^{-7},10^{-6}) + u_{92}$ (EPS, $r_{\mathrm{MLE}}=0.58$: $3.5\sigma$)", prof_scaled(t_tag, cp_tag, sig_tag, "M3_scalefield", C=C_rmle, extra_cols=cols_antisym), "#9467bd", "-.", 2.0),
    (r"M3 + free $t<10^{-6}$ steps NO $u_{92}$ (EPS, $r_{\mathrm{MLE}}=0.58$: $1.6\sigma$)", prof_scaled(t_tag, cp_tag, sig_tag, "M3_scalefield", C=C_rmle, extra_cols=cols_step1e6_no92), "#e377c2", "--", 1.8),
    (r"M3 + free $t<10^{-6}$ steps $+ u_{92}$ (EPS, $r_{\mathrm{MLE}}=0.58$: $0.6\sigma$)", prof_scaled(t_tag, cp_tag, sig_tag, "M3_scalefield", C=C_rmle, extra_cols=cols_step1e6_u92), "#17becf", "-", 2.0),
    (r"M3 on quieter-quoted + singles, $t \geq 10^{-7}$ (N=93)", prof_scaled(tt_q_no, cc_q_no, ss_q_no, "M3_scalefield"), "#1f77b4", "-", 2.0),
    (r"M3 on BOTH channels, $t \geq 10^{-6}$ (N=132)", prof_scaled(t_all[t_all >= 1e-6], cp_all[t_all >= 1e-6], sig_all[t_all >= 1e-6], "M3_scalefield"), "#2ca02c", "-.", 1.9),
    (r"M3 on noisier-quoted + singles, $t \geq 10^{-7}$ (N=93)", prof_scaled(tt_n_no, cc_n_no, ss_n_no, "M3_scalefield"), "#8c564b", ":", 1.8),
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

# --- FIGURE 5: Pair-Correlation r Dependence & Linear-Term c1 Assumption Audit ---
ac_json_path = os.path.join(BASE_DIR, "ac_c1_audit.json")
if os.path.exists(ac_json_path):
    ac_dat = json.load(open(ac_json_path))
else:
    ac_dat = None

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.6), dpi=160)

# Left panel: Stage-2 tensions vs pair correlation r (EPS 190-pt + NLL optimal markers)
ax1.axvspan(0.40, 0.60, color="#2ca02c", alpha=0.12, label=r"Likelihood-preferred $r \in [0.4, 0.6]$")
ax1.axvline(0.84, color="#d62728", ls=":", lw=1.2, label=r"Legacy $r_{\mathrm{emp}}=0.84$ (diff-mode $\chi^2$ blowup)")
plot_specs_r = [
    ("2b_antisym", r"2b: Anti-sym $[10^{-7},10^{-6}) + u_{92}$", "#9467bd", "-"),
    ("2c_step13", r"2c: Const step $<13\,\mu$K $+ u_{92}$", "#d62728", "--"),
    ("2d_step1e6_no92", r"2d: Free steps $<10^{-6}$ (no $u_{92}$)", "#ff7f0e", "-."),
    ("2e_step1e6_u92", r"2e: Free steps $<10^{-6} + u_{92}$", "#17becf", "-"),
]
for mk, ml, col, ls in plot_specs_r:
    md = r_audit_out["models"][mk]
    rv = [x["r"] for x in md["grid"] if x["r"] <= 0.85]
    zv = [x["z_sc_xy"] for x in md["grid"] if x["r"] <= 0.85]
    ax1.plot(rv, zv, color=col, ls=ls, lw=2.0, label=ml)
    bm = md["at_mle_fix"]
    ax1.plot(bm["r"], bm["z_sc_xy"], "o", ms=6.5, color=col, mec="black", mew=0.9, zorder=5)
    jl = md["joint_alpha_r_lr"]
    ax1.plot(jl["r_h1_sc"], jl["z_lr_bartlett_xy"], "D", ms=5.8, color=col, mec="black", mew=0.9, zorder=6)

ax1.plot([], [], "o", ms=6.0, color="white", mec="black", mew=0.9, label=r"Fixed-$\sigma$ $r_{\mathrm{MLE}}$ ($z_{\mathrm{sc}}$)")
ax1.plot([], [], "D", ms=5.5, color="white", mec="black", mew=0.9, label=r"Joint-$(\alpha,r)$ scale-prof LR (Bartlett)")
ax1.axhline(2.0, color="gray", ls="--", lw=0.8, alpha=0.6)
ax1.axhline(3.0, color="gray", ls="--", lw=0.8, alpha=0.6)
ax1.set_xlim(0.0, 0.86)
ax1.set_ylim(0.0, 6.6)
ax1.set_xlabel(r"Assumed pair correlation $r$")
ax1.set_ylabel(r"Scaled tension vs. $\alpha_{\mathrm{XY}} = -0.01515$ ($\sigma$)")
ax1.set_title(r"(a) EPS Offset-Model Tension vs. Pair Correlation $r$")
ax1.legend(loc="upper right", fontsize=7.2, framealpha=0.94)

# Right panel: Profile Delta_chi2(a_c^-) on t >= 1e-6 under c1=0, bounded |c1|, and unconstrained c1
if ac_dat is not None:
    ac_g = np.array(ac_dat["profile_curves"]["ac_grid"])
    ax2.plot(ac_g, ac_dat["profile_curves"]["c1_0"], color="#d62728", ls="-", lw=2.2,
             label=r"$c_1 = 0$ omitted (M3_scalefield: $\Delta\chi^2(-0.025)=+140$)")
    ax2.plot(ac_g, ac_dat["profile_curves"]["bound_100"], color="#ff7f0e", ls="--", lw=1.9,
             label=r"Natural $|c_1| \leq 100$ J mol$^{-1}$ K$^{-1}$ ($\Delta\chi^2=+138.5$)")
    ax2.plot(ac_g, ac_dat["profile_curves"]["bound_500"], color="#2ca02c", ls="-.", lw=1.9,
             label=r"Generous $|c_1| \leq 500$ J mol$^{-1}$ K$^{-1}$ ($\Delta\chi^2=+131.7$)")
    ax2.plot(ac_g, ac_dat["profile_curves"]["c1_free"], color="#1f77b4", ls="-", lw=2.2,
             label=r"$c_1$ unconstrained (M3_all3: $\pm 0.016$, $\Delta\chi^2=+3.2$)")
    ax2.axvline(-0.025, color="black", ls=":", lw=1.2, label=r"Reference $a_c^- = -0.025$")
    ax2.axhline(1.0, color="gray", ls="--", lw=0.6, alpha=0.5)
    ax2.axhline(4.0, color="gray", ls="--", lw=0.6, alpha=0.5)
    ax2.axhline(9.0, color="gray", ls="--", lw=0.7, alpha=0.65)
    ax2.text(-0.084, 11.0, r"$\Delta\chi^2=9\;(3\sigma)$", fontsize=7.4, color="gray")
    ax2.annotate(r"$c_1 = +1.58\times 10^4$ J mol$^{-1}$ K$^{-1}$" + "\n" +
                 r"($163\times$ cancellation w/ $a_{0,1}=+54.6$)" + "\n" +
                 r"$>5\sigma$ holds for all $|c_1|\leq 9{,}166$",
                 xy=(-0.025, 3.22), xytext=(-0.059, 34.0),
                 arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.1),
                 fontsize=7.1, bbox=dict(boxstyle="round,pad=0.25", fc="#eef6ff", ec="#1f77b4", alpha=0.92))
    ax2.set_xlim(-0.085, -0.016)
    ax2.set_ylim(0, 155)
    ax2.set_xlabel(r"Confluent correction amplitude $a_c^-$ (at fixed $\alpha = -0.01515$)")
    ax2.set_ylabel(r"Profile $\Delta\chi^2(a_c^-)$ on $t \geq 10^{-6}$ ($N=132$)")
    ax2.set_title(r"(b) Linear-Term ($c_1 t$) Assumption Behind $a_c^-$ Constraint")
    ax2.legend(loc="upper left", fontsize=7.0, framealpha=0.94)

fig.tight_layout()
fig.savefig(f"{FIG_DIR}/fig5_r_and_c1_sensitivity.png")
plt.close(fig)
print(f"\nSaved 5 updated diagnostic figures to {FIG_DIR}/")
