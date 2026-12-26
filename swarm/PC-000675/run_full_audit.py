#!/usr/bin/env python3
"""
Master reproducible audit & figure generator for PC-000675:
Specific-heat exponent discrepancy at the helium-4 lambda transition.

Reproduces all extracted datasets, exact statistical/GLS/calibration tables,
synthetic injection-recovery checks, and 4 publication-grade diagnostic figures.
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
from scipy.optimize import least_squares
from scipy.stats import chi2 as chi2_dist

from analysis_fits_and_leverage import (
    t_all, cp_all, sig_all, sig_pct_all, t_lo, cp_lo, sig_lo,
    t_hi, cp_hi, sig_hi, pa, pb, f15, f8, fit_spec, model_predict
)
from analysis_synthesis_and_tests import (
    fit_wegner_exact, fit_gls, fit_nuisance_profile, pts_to_arrays, pairs, singles,
    T_lam, Delta_MC, alpha_CB, t_null1, t_null2
)

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)
f49 = json.load(open(os.path.join(BASE_DIR, "data", "fig4_fig9_calibration.json")))

# Build tagged 190-pt dataset (exact HRT pairing: dx <= 20 PS units, sigma_ratio < 2.0 => 75 pairs, 18 singles)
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

# Compute empirical pair residual correlations (all 75 pairs vs agreed [6e-6, 3e-3) pairs)
zq_all = np.array([pq["dev_pct"] / pq["sigma_dev_pct"] for pq, pn in pairs])
zn_all = np.array([pn["dev_pct"] / pn["sigma_dev_pct"] for pq, pn in pairs])
r_pair_all = float(np.corrcoef(zq_all, zn_all)[0, 1])
m_agr = np.array([6e-6 <= 0.5 * (pq["t"] + pn["t"]) < 3e-3 for pq, pn in pairs])
r_pair_agr = float(np.corrcoef(zq_all[m_agr], zn_all[m_agr])[0, 1])

wq = np.where((t_tag <= t_null2) & (tag_arr == "quiet"), 1.0,
              np.where((t_tag <= t_null2) & (tag_arr == "bin_a"), 0.5, 0.0))
wn = np.where((t_tag <= t_null2) & (tag_arr == "noisy"), 1.0,
              np.where((t_tag <= t_null2) & (tag_arr == "bin_a"), 0.5, 0.0))
w92 = ((t_tag >= 9e-9) & (t_tag < 3.5e-8)).astype(float)
lin_fac = 1.0 - t_tag / t_null2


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


def build_tagged_cov(s_seg2=0.0075, s_qc=0.06, s_ql=0.12, s_nc=0.06, s_nl=0.12, s_92nK=0.80, pair_r=None):
    """Explicit GLS covariance matrix: Seg-2 step + Seg-3 (constant step c & linear tilt l per HRT) + 92 nK mode step."""
    if pair_r is None:
        pair_r = r_pair_all
    C = make_pair_cov(pair_r)
    if s_seg2 > 0:
        v2 = ((t_tag > t_null2) & (t_tag <= t_null1)).astype(float) * cp_tag
        C += ((s_seg2 / 100.0) ** 2) * np.outer(v2, v2)
    for w_arr, sc, sl in [(wq, s_qc, s_ql), (wn, s_nc, s_nl)]:
        if sc > 0:
            vc = w_arr * cp_tag
            C += ((sc / 100.0) ** 2) * np.outer(vc, vc)
        if sl > 0:
            vl = w_arr * lin_fac * cp_tag
            C += ((sl / 100.0) ** 2) * np.outer(vl, vl)
    if s_92nK > 0:
        v92 = w92 * cp_tag
        C += ((s_92nK / 100.0) ** 2) * np.outer(v92, v92)
    return C


# Compute exact master summary table with corrected dof!
tt_q_no, cc_q_no, ss_q_no = pts_to_arrays([pq for pq, _ in pairs] + singles, include_lo=False)
tt_q_all, cc_q_all, ss_q_all = pts_to_arrays([pq for pq, _ in pairs] + singles, include_lo=True)
tt_n_no, cc_n_no, ss_n_no = pts_to_arrays([pn for _, pn in pairs] + singles, include_lo=False)
tt_q_pair, cc_q_pair, ss_q_pair = pts_to_arrays([pq for pq, _ in pairs], include_lo=False)
tt_n_pair, cc_n_pair, ss_n_pair = pts_to_arrays([pn for _, pn in pairs], include_lo=False)
m_no92_q = ~((tt_q_all >= 9e-9) & (tt_q_all < 3.5e-8))

master_rows = []
def add_row(label, o_fr, o_cb):
    c2_r = o_fr["chi2"] / o_fr["dof"]
    p_val = float(chi2_dist.sf(o_fr["chi2"], o_fr["dof"]))
    dc2 = o_cb["chi2"] - o_fr["chi2"]
    z_raw = math.sqrt(max(0.0, dc2))
    z_sc = math.sqrt(max(0.0, dc2 / c2_r))
    row = {
        "label": label, "alpha": o_fr["alpha"],
        "err_raw": o_fr["err_raw"], "err_scaled": o_fr["err_scaled"],
        "chi2": o_fr["chi2"], "dof": o_fr["dof"], "chi2_red": c2_r, "p_val": p_val,
        "chi2_cb": o_cb["chi2"], "dchi2_cb": dc2, "z_raw": z_raw, "z_scaled": z_sc
    }
    master_rows.append(row)
    print(f"{label:52s} | a={row['alpha']:+.5f}±{row['err_scaled']:.5f} (raw {row['err_raw']:.5f}) | "
          f"chi2/dof={row['chi2']:5.1f}/{row['dof']:3d} ({c2_r:.2f}, p={p_val:.2g}) | "
          f"Dchi2={dc2:6.2f} ({z_sc:4.2f}s sc / {z_raw:4.2f}s raw)")

print(f"Pairing: {len(pairs)} pairs, {len(singles)} singles; pair residual corr r_all={r_pair_all:.4f}, r_agreed={r_pair_agr:.4f}")
print("==================== MASTER CORRECTED-DOF SUMMARY TABLE ====================")
add_row("0. Lipa Eq.(9) M1, full N=190 (D=0.529)",
        fit_wegner_exact(t_all, cp_all, sig_all, "M1_eq9", Delta=0.529),
        fit_wegner_exact(t_all, cp_all, sig_all, "M1_eq9", Delta=0.529, fixed_alpha=alpha_CB))
add_row("0b. Lipa Eq.(9) M1, full N=190 (D=0.530)",
        fit_wegner_exact(t_all, cp_all, sig_all, "M1_eq9", Delta=Delta_MC),
        fit_wegner_exact(t_all, cp_all, sig_all, "M1_eq9", Delta=Delta_MC, fixed_alpha=alpha_CB))
add_row("0c. Lipa Eq.(10) M2_lin, full N=190",
        fit_wegner_exact(t_all, cp_all, sig_all, "M2_scalefield", Delta=Delta_MC),
        fit_wegner_exact(t_all, cp_all, sig_all, "M2_scalefield", Delta=Delta_MC, fixed_alpha=alpha_CB))
add_row("1. Exact Wegner+ScalingField M3, full N=190",
        fit_wegner_exact(t_all, cp_all, sig_all, "M3_scalefield", Delta=Delta_MC),
        fit_wegner_exact(t_all, cp_all, sig_all, "M3_scalefield", Delta=Delta_MC, fixed_alpha=alpha_CB))

# Prior-free explicit nuisance profile likelihoods (ZERO calibration priors!)
cols_5 = [wq * cp_tag, wq * lin_fac * cp_tag, wn * cp_tag, wn * lin_fac * cp_tag, w92 * cp_tag]
cols_3 = [wn * cp_tag, wn * lin_fac * cp_tag, w92 * cp_tag]
C_diag = make_pair_cov(0.0)
C_rall = make_pair_cov(r_pair_all)
C_ragr = make_pair_cov(r_pair_agr)

o_nuis5_rall = fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_5)
o_nuis5_rall_cb = fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_5, fixed_alpha=alpha_CB)
add_row("2a. Prior-free M3+5 nuis (cq,lq,cn,ln,u92) r=0.38",
        o_nuis5_rall, o_nuis5_rall_cb)
add_row("2b. Prior-free M3+5 nuis (cq,lq,cn,ln,u92) r=0.00",
        fit_nuisance_profile(t_tag, cp_tag, C_diag, cols_5),
        fit_nuisance_profile(t_tag, cp_tag, C_diag, cols_5, fixed_alpha=alpha_CB))
add_row("2c. Prior-free M3+5 nuis (cq,lq,cn,ln,u92) r=0.59",
        fit_nuisance_profile(t_tag, cp_tag, C_ragr, cols_5),
        fit_nuisance_profile(t_tag, cp_tag, C_ragr, cols_5, fixed_alpha=alpha_CB))
add_row("2d. Prior-free M3+3 nuis (cn,ln,u92; q=0) r=0.38",
        fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_3),
        fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_3, fixed_alpha=alpha_CB))
print("   -> Fitted 5-nuisance amplitudes (r=0.38, %): cq={:+.4f}, lq={:+.4f}, cn={:+.4f}, ln={:+.4f}, u92={:+.4f}".format(
    *(100.0 * o_nuis5_rall["theta"][5:])))
print("   -> @XY    5-nuisance amplitudes (r=0.38, %): cq={:+.4f}, lq={:+.4f}, cn={:+.4f}, ln={:+.4f}, u92={:+.4f}".format(
    *(100.0 * o_nuis5_rall_cb["theta"][5:])))

# Transparent GLS sensitivity table (explicitly separating step vc & linear tilt vl!)
C_seg3_sym = build_tagged_cov(0.0075, 0.06, 0.12, 0.06, 0.12, 0.0, r_pair_all)
add_row("3a. M3+GLS Seg3 sym(0.06c+0.12l), no 92nK, r=0.38",
        fit_gls(t_tag, cp_tag, C_seg3_sym, "M3_scalefield"),
        fit_gls(t_tag, cp_tag, C_seg3_sym, "M3_scalefield", fixed_alpha=alpha_CB))

C_full = build_tagged_cov(0.0075, 0.06, 0.12, 0.06, 0.12, 0.80, r_pair_all)
add_row("3b. M3+GLS Seg3(0.06c+0.12l)+92nK(0.80), r=0.38",
        fit_gls(t_tag, cp_tag, C_full, "M3_scalefield"),
        fit_gls(t_tag, cp_tag, C_full, "M3_scalefield", fixed_alpha=alpha_CB))

C_full_agr = build_tagged_cov(0.0075, 0.06, 0.12, 0.06, 0.12, 0.80, r_pair_agr)
add_row("3c. M3+GLS Seg3(0.06c+0.12l)+92nK(0.80), r=0.59",
        fit_gls(t_tag, cp_tag, C_full_agr, "M3_scalefield"),
        fit_gls(t_tag, cp_tag, C_full_agr, "M3_scalefield", fixed_alpha=alpha_CB))

C_lin_only = build_tagged_cov(0.0075, 0.00, 0.12, 0.00, 0.12, 0.80, r_pair_all)
add_row("3d. M3+GLS Seg3 lin-only(0c+0.12l)+92nK, r=0.38",
        fit_gls(t_tag, cp_tag, C_lin_only, "M3_scalefield"),
        fit_gls(t_tag, cp_tag, C_lin_only, "M3_scalefield", fixed_alpha=alpha_CB))

C_asym = build_tagged_cov(0.0075, 0.01, 0.02, 0.06, 0.12, 0.80, r_pair_all)
add_row("3e. M3+GLS asym(q=0.01c+0.02l,n=0.06c+0.12l)+92nK",
        fit_gls(t_tag, cp_tag, C_asym, "M3_scalefield"),
        fit_gls(t_tag, cp_tag, C_asym, "M3_scalefield", fixed_alpha=alpha_CB))

# Subset & thermometer-separated fits (pairs20: N_quiet=93, N_pairs=75)
add_row("4a. M3 on HRT_quiet + all t<1e-7 (N=115)",
        fit_wegner_exact(tt_q_all, cc_q_all, ss_q_all, "M3_scalefield"),
        fit_wegner_exact(tt_q_all, cc_q_all, ss_q_all, "M3_scalefield", fixed_alpha=alpha_CB))
add_row("4b. M3 on HRT_quiet excl 92nK bump (N=109)",
        fit_wegner_exact(tt_q_all[m_no92_q], cc_q_all[m_no92_q], ss_q_all[m_no92_q], "M3_scalefield"),
        fit_wegner_exact(tt_q_all[m_no92_q], cc_q_all[m_no92_q], ss_q_all[m_no92_q], "M3_scalefield", fixed_alpha=alpha_CB))
add_row("4c. M3 on HRT_quiet + singles, t>=1e-7 (N=93)",
        fit_wegner_exact(tt_q_no, cc_q_no, ss_q_no, "M3_scalefield"),
        fit_wegner_exact(tt_q_no, cc_q_no, ss_q_no, "M3_scalefield", fixed_alpha=alpha_CB))
add_row("4d. M3 on HRT_quiet PAIRS ONLY (N=75)",
        fit_wegner_exact(tt_q_pair, cc_q_pair, ss_q_pair, "M3_scalefield"),
        fit_wegner_exact(tt_q_pair, cc_q_pair, ss_q_pair, "M3_scalefield", fixed_alpha=alpha_CB))
add_row("4e. M3 on BOTH HRTs t>=1e-6 (N=132)",
        fit_wegner_exact(t_all[t_all>=1e-6], cp_all[t_all>=1e-6], sig_all[t_all>=1e-6], "M3_scalefield"),
        fit_wegner_exact(t_all[t_all>=1e-6], cp_all[t_all>=1e-6], sig_all[t_all>=1e-6], "M3_scalefield", fixed_alpha=alpha_CB))
add_row("4f. M3 on HRT_noisy + singles, t>=1e-7 (N=93)",
        fit_wegner_exact(tt_n_no, cc_n_no, ss_n_no, "M3_scalefield"),
        fit_wegner_exact(tt_n_no, cc_n_no, ss_n_no, "M3_scalefield", fixed_alpha=alpha_CB))
add_row("4g. M3 on HRT_noisy PAIRS ONLY (N=75) [contrast]",
        fit_wegner_exact(tt_n_pair, cc_n_pair, ss_n_pair, "M3_scalefield"),
        fit_wegner_exact(tt_n_pair, cc_n_pair, ss_n_pair, "M3_scalefield", fixed_alpha=alpha_CB))

# Check Chester (-0.01526) and Hasenbusch (-0.01507) endpoints on Prior-free 5-nuisance, GLS, & HRT_quiet!
for al_t, name_t in [(-0.01507, "Hasenbusch 2019 (-0.01507)"), (-0.01526, "Chester 2020 CB (-0.01526)")]:
    on5 = fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_5)
    on5t = fit_nuisance_profile(t_tag, cp_tag, C_rall, cols_5, fixed_alpha=al_t)
    zn5 = math.sqrt(max(0, (on5t["chi2"] - on5["chi2"]) / (on5["chi2"] / on5["dof"])))
    o3 = fit_gls(t_tag, cp_tag, C_full, "M3_scalefield")
    o3t = fit_gls(t_tag, cp_tag, C_full, "M3_scalefield", fixed_alpha=al_t)
    z3 = math.sqrt(max(0, (o3t["chi2"] - o3["chi2"]) / (o3["chi2"] / o3["dof"])))
    oq = fit_wegner_exact(tt_q_all[m_no92_q], cc_q_all[m_no92_q], ss_q_all[m_no92_q], "M3_scalefield")
    oqt = fit_wegner_exact(tt_q_all[m_no92_q], cc_q_all[m_no92_q], ss_q_all[m_no92_q], "M3_scalefield", fixed_alpha=al_t)
    zq = math.sqrt(max(0, (oqt["chi2"] - oq["chi2"]) / (oq["chi2"] / oq["dof"])))
    print(f"  vs {name_t}: Prior-free 5-nuis = {zn5:.2f}s (D={on5t['chi2']-on5['chi2']:.2f}) | "
          f"GLS 3b = {z3:.2f}s (D={o3t['chi2']-o3['chi2']:.2f}) | HRT_quiet 4b = {zq:.2f}s (D={oqt['chi2']-oq['chi2']:.2f})")

with open(os.path.join(BASE_DIR, "master_summary.json"), "w") as f:
    json.dump(master_rows, f, indent=2)

# ============================================================================
# GENERATE 4 PUBLICATION-GRADE DIAGNOSTIC FIGURES
# ============================================================================
plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

# --- FIGURE 1: Profile Likelihood Delta_chi2(alpha) across model hierarchy & subsets ---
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

fig, ax = plt.subplots(figsize=(8.4, 5.1), dpi=160)
ax.axvspan(-0.01526 - 0.00030, -0.01526 + 0.00030, color="#1f77b4", alpha=0.16, label="Conformal Bootstrap (Chester et al. 2020)")
ax.axvspan(-0.01507 - 0.00021, -0.01507 + 0.00021, color="#2ca02c", alpha=0.20, label="Lattice MC (Hasenbusch 2019)")
ax.axvline(-0.01264, color="gray", ls=":", lw=1.2, label="Lipa et al. (2003) Table II Eq. (9)")

curves_f1 = [
    ("M1 Eq.(9), full N=190 (stat only)", prof_scaled(t_all, cp_all, sig_all, "M1_eq9"), "#d62728", "-", 2.2),
    ("M3 Wegner+ScalingField, full N=190 (stat)", prof_scaled(t_all, cp_all, sig_all, "M3_scalefield"), "#ff7f0e", "--", 2.0),
    ("M3 + Prior-free 5-nuisance (Seg3 poly + 92 nK), N=190", prof_scaled(t_tag, cp_tag, sig_tag, "M3_scalefield", C=C_rall, extra_cols=cols_5), "#9467bd", "-", 2.4),
    ("M3 + GLS (0.06c+0.12l + 92 nK), N=190", prof_scaled(t_tag, cp_tag, sig_tag, "M3_scalefield", C=C_full), "#e377c2", "--", 1.8),
    ("M3 on HRT_quiet (excl 92 nK bump, N=109)", prof_scaled(tt_q_all[m_no92_q], cc_q_all[m_no92_q], ss_q_all[m_no92_q], "M3_scalefield"), "#1f77b4", "-", 2.1),
    ("M3 on BOTH HRTs, t >= 1e-6 (N=132)", prof_scaled(t_all[t_all>=1e-6], cp_all[t_all>=1e-6], sig_all[t_all>=1e-6], "M3_scalefield"), "#2ca02c", "-.", 2.0),
    ("M3 on HRT_noisy, t >= 1e-7 (N=93)", prof_scaled(tt_n_no, cc_n_no, ss_n_no, "M3_scalefield"), "#8c564b", ":", 1.8),
]
for lbl, yv, col, ls, lw in curves_f1:
    ax.plot(al_grid, yv, color=col, ls=ls, lw=lw, label=lbl)

for z, ylab in [(1, "1σ"), (4, "2σ"), (9, "3σ"), (25, "5σ")]:
    ax.axhline(z, color="black", ls="--", lw=0.6, alpha=0.35)
    ax.text(-0.0169, z + 0.4, ylab, fontsize=8, color="black", alpha=0.6)
ax.set_xlim(-0.0170, -0.0108)
ax.set_ylim(0, 36)
ax.set_xlabel(r"Specific-heat critical exponent $\alpha$")
ax.set_ylabel(r"Scaled profile $\Delta\chi^2 / (\chi^2_{\min}/\mathrm{dof})$")
ax.set_title("Profile Likelihood of $\\alpha$: From 10.6σ Discrepancy to Consistency with 3D XY Theory")
ax.legend(loc="upper right", fontsize=7.6, framealpha=0.92)
fig.tight_layout()
fig.savefig(f"{FIG_DIR}/fig1_profile_likelihood.png")
plt.close(fig)

# --- FIGURE 2: Inter-Thermometer Discrepancy (HRT_noisy - HRT_quiet) across 5 Decades ---
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.4, 6.2), dpi=160, sharex=True, gridspec_kw={"height_ratios": [1.1, 1.0]})

pair_t = np.array([0.5 * (pq["t"] + pn["t"]) for pq, pn in pairs])
pair_diff = np.array([pn["dev_pct"] - pq["dev_pct"] for pq, pn in pairs])
pair_err = np.array([math.sqrt(pn["sigma_dev_pct"]**2 + pq["sigma_dev_pct"]**2) for pq, pn in pairs])

ax1.axhline(0.0, color="k", lw=0.8)
ax1.axvline(t_null2, color="#d62728", ls="--", lw=1.3, label=r"2nd HRT nulling ($13\,\mu$K, $t=5.97\times 10^{-6}$)")
ax1.axvline(t_null1, color="#9467bd", ls="--", lw=1.3, label=r"1st HRT nulling ($709\,\mu$K, $t=3.26\times 10^{-4}$)")
ax1.errorbar(pair_t, pair_diff, yerr=pair_err, fmt="o", ms=4, color="#333333", alpha=0.55, elinewidth=0.9, capsize=2, label=f"Individual HRT pairs ({len(pairs)} pulses)")
# Decade/band weighted means
edges = [1e-7, 3e-7, 1e-6, 3e-6, 6e-6, 1e-5, 1e-4, 3.3e-4, 1e-3, 3e-3, 1e-2]
bx, by, be = [], [], []
for lo, hi in zip(edges[:-1], edges[1:]):
    m = (pair_t >= lo) & (pair_t < hi)
    if not np.any(m): continue
    w = 1.0 / (pair_err[m] ** 2)
    bx.append(math.sqrt(lo * hi))
    by.append(np.sum(w * pair_diff[m]) / np.sum(w))
    be.append(1.0 / math.sqrt(np.sum(w)))
ax1.errorbar(bx, by, yerr=be, fmt="s-", ms=6, color="#d62728", lw=1.6, capsize=3, label="Band weighted means")
ax1.text(2.3e-7, 0.30, r"$+0.123\%\pm 0.023\%$ ($+5.25\sigma$)" + "\n" + r"$x$-axis: 17/18 nonzero-$\Delta t$ pairs" + "\n" + r"below $13\,\mu$K have $t_{\mathrm{noisy}}>t_{\mathrm{quiet}}$",
         fontsize=7.8, bbox=dict(boxstyle="round,pad=0.3", fc="#fff8e7", ec="#d62728", alpha=0.92))
ax1.set_ylim(-0.35, 0.46)
ax1.set_ylabel(r"$(C_{p,\mathrm{noisy}} - C_{p,\mathrm{quiet}})/C_p$ (%)")
ax1.set_title("Direct Inter-Thermometer Discrepancy on Identical Heat Pulses (Fig. 18b)")
ax1.legend(loc="upper right", fontsize=8.0)

# Bottom panel: Residuals of HRT_quiet vs HRT_noisy relative to M3@CB fitted to t >= 1e-6!
o_hi_cb = fit_wegner_exact(t_all[t_all>=1e-6], cp_all[t_all>=1e-6], sig_all[t_all>=1e-6], "M3_scalefield", fixed_alpha=alpha_CB)
al, Am, Bm, ac, a01, bc = o_hi_cb["params"]
def eval_m3cb(tt):
    return (Am / al) * (tt ** (-al)) * (1.0 + ac * (tt ** Delta_MC) + a01 * tt + bc * (tt ** (2.0 * Delta_MC))) + Bm

pq_t = np.array([pq["t"] for pq, _ in pairs]); pq_d = 100.0 * (np.array([pq["cp"] for pq, _ in pairs]) - eval_m3cb(pq_t)) / eval_m3cb(pq_t)
pq_e = np.array([pq["sigma_dev_pct"] for pq, _ in pairs])
pn_t = np.array([pn["t"] for _, pn in pairs]); pn_d = 100.0 * (np.array([pn["cp"] for _, pn in pairs]) - eval_m3cb(pn_t)) / eval_m3cb(pn_t)
pn_e = np.array([pn["sigma_dev_pct"] for _, pn in pairs])

ax2.axhline(0.0, color="k", lw=0.8)
ax2.axvline(t_null2, color="#d62728", ls="--", lw=1.3)
ax2.axvline(t_null1, color="#9467bd", ls="--", lw=1.3)
ax2.errorbar(pq_t, pq_d, yerr=pq_e, fmt="o", ms=4, color="#1f77b4", alpha=0.75, elinewidth=0.9, label=r"HRT_quiet vs 3D XY ($\alpha=-0.01515$)")
ax2.errorbar(pn_t, pn_d, yerr=pn_e, fmt="^", ms=4, color="#d62728", alpha=0.75, elinewidth=0.9, label=r"HRT_noisy vs 3D XY ($\alpha=-0.01515$)")
ax2.set_xscale("log")
ax2.set_xlim(8e-8, 1.2e-2)
ax2.set_ylim(-0.30, 0.35)
ax2.set_xlabel(r"Reduced temperature $t = 1 - T/T_\lambda$")
ax2.set_ylabel(r"$(C_p - C_{p,\mathrm{XY}})/C_{p,\mathrm{XY}}$ (%)")
ax2.legend(loc="upper right", fontsize=8.0)
fig.tight_layout()
fig.savefig(f"{FIG_DIR}/fig2_hrt_divergence.png")
plt.close(fig)

# --- FIGURE 3: Full 8-Decade Residual Map (Showing 92 nK Mode Switch & Fisher Leverage) ---
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.4, 6.2), dpi=160, sharex=True, gridspec_kw={"height_ratios": [1.3, 1.0]})
d_lo_cb = 100.0 * (cp_lo - eval_m3cb(t_lo)) / eval_m3cb(t_lo)
s_lo_pct = 100.0 * sig_lo / cp_lo
ax1.axhline(0.0, color="k", lw=0.8)
ax1.axvline(92e-9 / T_lam, color="#ff7f0e", ls="-.", lw=1.4, label=r"High-res mode switch ($92\,$nK, $t=4.23\times 10^{-8}$)")
ax1.axvline(t_null2, color="#d62728", ls="--", lw=1.2, label=r"2nd HRT nulling ($13\,\mu$K)")
ax1.axvline(t_null1, color="#9467bd", ls="--", lw=1.2, label=r"1st HRT nulling ($709\,\mu$K)")
ax1.axvspan(9e-9, 3.5e-8, color="#ff7f0e", alpha=0.14, label=r"$+0.76\%\pm 0.18\%$ ($+4.3\sigma$) bump below 92 nK")

ax1.errorbar(t_lo, d_lo_cb, yerr=s_lo_pct, fmt="D", ms=4.5, color="#2ca02c", elinewidth=0.9, capsize=2, label="Fig. 18(a) bin-avg ($t<10^{-7}$)")
ax1.errorbar(pq_t, pq_d, yerr=pq_e, fmt="o", ms=3.5, color="#1f77b4", alpha=0.75, elinewidth=0.8, label="Fig. 18(b) HRT_quiet")
ax1.errorbar(pn_t, pn_d, yerr=pn_e, fmt="^", ms=3.5, color="#d62728", alpha=0.70, elinewidth=0.8, label="Fig. 18(b) HRT_noisy")
# Plot (Lipa Eq.9 - M3@CB) curve
tg = np.logspace(-9.2, -2.0, 200)
o_m1 = fit_wegner_exact(t_all, cp_all, sig_all, "M1_eq9", Delta=0.529)
al1, Am1, Bm1, ac1, bc1 = o_m1["params"]
c_m1 = (Am1 / al1) * (tg ** (-al1)) * (1.0 + ac1 * (tg ** 0.529) + bc1 * (tg ** 1.058)) + Bm1
ax1.plot(tg, 100.0 * (c_m1 - eval_m3cb(tg)) / eval_m3cb(tg), "k-", lw=1.5, label=r"Lipa Eq.(9) minus 3D XY M3@CB")
ax1.set_ylim(-1.2, 2.8)
ax1.set_ylabel(r"Residual vs 3D XY M3@CB (%)")
ax1.set_title(r"Full 8-Decade Residuals vs 3D XY ($\alpha=-0.01515$) & Decade Leverage")
ax1.legend(loc="upper right", fontsize=7.4, ncol=2)

# Bottom panel: Decade Fisher variance share & t_min convergence
decs = [10**k for k in range(-10, -1)]
base = fit_spec(t_all, cp_all, sig_all, "M1_eq9", Delta=0.529)
vc = ((base["cov_raw"] @ base["J"].T)[0, :]) ** 2
vc_pct = 100.0 * vc / np.sum(vc)
centers = [math.sqrt(lo * hi) for lo, hi in zip(decs[:-1], decs[1:])]
shares = [np.sum(vc_pct[(t_all >= lo) & (t_all < hi)]) for lo, hi in zip(decs[:-1], decs[1:])]
shares_hp = [np.sum(vc_pct[(t_all >= lo) & (t_all < hi) & (sig_pct_all < 0.010)]) for lo, hi in zip(decs[:-1], decs[1:])]
widths = [hi - lo for lo, hi in zip(decs[:-1], decs[1:])]
for lo, hi, sh, shp in zip(decs[:-1], decs[1:], shares, shares_hp):
    ax2.bar(lo, sh, width=(hi - lo), align="edge", color="#1f77b4", alpha=0.45, edgecolor="#1f77b4")
    if shp > 0:
        ax2.bar(lo, shp, width=(hi - lo), align="edge", color="#d62728", alpha=0.65, edgecolor="#d62728")
from matplotlib.patches import Patch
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

# --- FIGURE 4: Window Cutoff Scan (t_min & t_max) + HRT Calibration Rule-Out ---
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.4), dpi=160)
tmins = [5e-10, 1e-8, 5e-8, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5]
a1_tm, e1_tm, a3_tm, e3_tm = [], [], [], []
for tm in tmins:
    m = t_all >= tm
    o1 = fit_wegner_exact(t_all[m], cp_all[m], sig_all[m], "M1_eq9")
    o3 = fit_wegner_exact(t_all[m], cp_all[m], sig_all[m], "M3_scalefield")
    a1_tm.append(o1["alpha"]); e1_tm.append(o1["err_scaled"])
    a3_tm.append(o3["alpha"]); e3_tm.append(o3["err_scaled"])

ax1.axhspan(-0.01526 - 0.00030, -0.01526 + 0.00030, color="#1f77b4", alpha=0.16, label="CB (Chester 2020)")
ax1.axhspan(-0.01507 - 0.00021, -0.01507 + 0.00021, color="#2ca02c", alpha=0.20, label="MC (Hasenbusch 2019)")
ax1.errorbar(tmins, a1_tm, yerr=e1_tm, fmt="o-", color="#d62728", capsize=3, label="M1 Eq.(9) [no $a_{0,1} t$]")
ax1.errorbar(tmins, a3_tm, yerr=e3_tm, fmt="s-", color="#1f77b4", capsize=3, label="M3 Wegner + $a_{0,1} t$")
ax1.set_xscale("log")
ax1.set_xlabel(r"Lower cutoff $t_{\min}$ (with $t_{\max} = 10^{-2}$)")
ax1.set_ylabel(r"Fitted exponent $\hat{\alpha}$")
ax1.set_title(r"Stability vs. Lower Cutoff $t_{\min}$")
ax1.set_ylim(-0.0175, -0.0110)
ax1.legend(loc="lower left", fontsize=8.0)

# Right panel: Flight HRT calibration residuals (Fig. 9) proving smooth calibration curvature is ruled out!
grt9_dT = np.array([p["dT_mK"] for p in f49["fig9_grt"]])
grt9_res = np.array([p["resid_uK"] for p in f49["fig9_grt"]])
ax2.axhline(0.0, color="k", lw=0.8)
ax2.axvspan(-22.0, 0.0, color="#2ca02c", alpha=0.08, label=r"$C_p$ measurement window ($[-22, 0]\,$mK)")
ax2.plot(grt9_dT, grt9_res, "o", ms=3.8, color="#333333", alpha=0.7, label=r"Flight GRT#1 $-$ HRT Eq.(5) (rms $2.79\,\mu$K)")
# Overlay required degree-4 polynomial distortion for M1@CB (from Sec A: c=[42.98, 82.55, 56.96, 12.8] uK)
dT_g = np.linspace(-50.0, 0.0, 200)
ug = (dT_g * 1e-3) / 0.022
dT_m1_req = 42.98*ug + 82.55*ug**2 + 56.96*ug**3 + 12.80*ug**4
dT_m1_req -= np.mean(dT_m1_req)
ax2.plot(dT_g, dT_m1_req, "-", color="#d62728", lw=1.8, label=r"Joint-fit deg-4 distortion for M1@CB ($\Delta\chi^2_{\mathrm{cal}}=+32$, still $\chi^2_{C_p}=330$)")
ax2.set_xlim(-51, 1)
ax2.set_ylim(-11, 11)
ax2.set_xlabel(r"$T - T_\lambda$ (mK)")
ax2.set_ylabel(r"$T_{\mathrm{GRT}} - T_{\mathrm{HRT}}$ ($\mu$K)")
ax2.set_title("Flight HRT Calibration Constraint (Fig. 9, 50 mK)")
ax2.legend(loc="lower left", fontsize=7.5)
fig.tight_layout()
fig.savefig(f"{FIG_DIR}/fig4_window_and_calibration.png")
plt.close(fig)
print(f"\nSaved 4 diagnostic figures to {FIG_DIR}/")
