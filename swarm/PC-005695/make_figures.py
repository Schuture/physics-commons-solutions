#!/usr/bin/env python3
"""
Generate 4 publication-grade diagnostic figures for PC-005695 (revised)
from data/summary_all.json and raw CSVs.
"""
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

summary = json.load(open(os.path.join(DATA_DIR, "summary_all.json")))
plt.rcParams.update({"font.size": 9.0, "axes.grid": True, "grid.alpha": 0.25})


def get_fac(tag, dt, cs=0, cd=0, K_use=None):
    d = summary["iso"].get(tag)
    if not d:
        return []
    if K_use is None:
        K_use = d["K_max"]
    rows = [r for r in d["facil"]
            if r["K_used"] == K_use and abs(r["dt"] - dt) < 1e-6 and r["ch_src"] == cs and r["ch_dst"] == cd]
    rows.sort(key=lambda r: r["r_mid"])
    return rows


def get_sh1(tag, shell="r<1.8", dt=20.0, cs=0, cd=0, K_use=None):
    d = summary["iso"].get(tag)
    if not d:
        return None
    if K_use is None:
        K_use = d["K_max"]
    matches = [s for s in d["facil_shell1"]
               if s["shell"] == shell and s["K_used"] == K_use and abs(s["dt"] - dt) < 1e-6
               and s["ch_src"] == cs and s["ch_dst"] == cd]
    return matches[0] if matches else None


# ==================== FIGURE 1: Spontaneous Same-Structure Rotational Facilitation ====================
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.8, 4.35), dpi=160)

# Panel A: Lag dt-dependence & box-size check at T=0.95
colors_dt = {3.0: "#1f77b4", 8.0: "#2ca02c", 20.0: "#d62728"}
for dt_v in [3.0, 8.0, 20.0]:
    rows = get_fac("M500_T095", dt_v)
    if not rows:
        continue
    rs = [r["r_mid"] for r in rows]
    ys = [max(0.25, r["Phi_df"]) for r in rows]
    es = [r["Phi_se"] for r in rows]
    ax1.errorbar(rs, ys, yerr=es, fmt="o-", color=colors_dt[dt_v], ms=4.5, capsize=2.5, lw=1.6,
                 label=rf"$M=500,\; \Delta t={dt_v:.0f}$ (4p)")
rows256 = get_fac("M256_T095", 20.0)
if rows256:
    ax1.errorbar([r["r_mid"] for r in rows256], [max(0.25, r["Phi_df"]) for r in rows256],
                 yerr=[r["Phi_se"] for r in rows256], fmt="s--", mfc="white", color="#333333",
                 ms=4.8, capsize=2.5, lw=1.2, label=r"$M=256,\; \Delta t=20$ (4p)")
ax1.axhline(1.0, color="k", ls=":", lw=1.0)
ax1.axvline(1.80, color="gray", ls="--", lw=0.9, alpha=0.65, label=r"Inner 1st shell ($r=1.8$)")
ax1.set_yscale("log")
ax1.set_ylim(0.35, 12.0)
ax1.set_xlabel(r"Initial CM separation $r$")
ax1.set_ylabel(r"Conditional ratio $\Phi_{\mathrm{d.f.}}^{\mathrm{rot}}(r, \Delta t)$")
ax1.set_title(r"(a) Lag $\Delta t$ & Box-Size Check ($T=0.95$)")
ax1.legend(fontsize=7.3, loc="upper right")

# Panel B: Same-size M=500 radial comparison (T=1.00 vs T=0.95) + M=256 T=1.00 & T=0.88
rad_specs = [
    ("M500_T100", r"$T=1.00$ ($M=500$, 4p)", "#1f77b4", "o-"),
    ("M500_T095", r"$T=0.95$ ($M=500$, 4p)", "#2ca02c", "s-"),
    ("M256_T100", r"$T=1.00$ ($M=256$, 4p)", "#6baed6", "o--"),
    ("M256_T088", r"$T=0.88$ ($M=256$, 4p)", "#8c564b", "v:"),
]
for tag, lbl, col, fmt in rad_specs:
    rows = get_fac(tag, 20.0)
    if not rows:
        continue
    rr = [r for r in rows if r["Phi_df"] > 0.05]
    ax2.errorbar([r["r_mid"] for r in rr], [r["Phi_df"] for r in rr], yerr=[r["Phi_se"] for r in rr],
                 fmt=fmt, color=col, ms=4.5, capsize=2.5, lw=1.5, label=lbl)
ax2.axhline(1.0, color="k", ls=":", lw=1.0)
ax2.axvline(1.80, color="gray", ls="--", lw=0.9, alpha=0.65)
ax2.set_yscale("log")
ax2.set_ylim(0.30, 12.0)
ax2.set_xlabel(r"Initial CM separation $r$")
ax2.set_ylabel(r"Conditional ratio $\Phi_{\mathrm{d.f.}}^{\mathrm{rot}}(r, \Delta t=20)$")
ax2.set_title(r"(b) Spatial Localization Across $T$ ($\Delta t=20$)")
ax2.legend(fontsize=7.3, loc="upper right")

# Panel C: Honest first-shell (r<1.8, dt=20) summary with 95% parent-bootstrap CIs across ALL datasets
ci_specs = [
    ("M256_T100", "T=1.00\nM=256", "#1f77b4"),
    ("M500_T100", "T=1.00\nM=500", "#08519c"),
    ("M256_T095", "T=0.95\nM=256", "#74c476"),
    ("M500_T095", "T=0.95\nM=500", "#238b45"),
    ("M256_T092", "T=0.92\nM=256", "#ff7f0e"),
    ("M256_T088", "T=0.88\nM=256", "#8c564b"),
]
xs, ys, lo_e, hi_e, cols, lbls = [], [], [], [], [], []
for idx_c, (tag, lbl, col) in enumerate(ci_specs):
    s = get_sh1(tag, "r<1.8", 20.0)
    if not s:
        continue
    est = s["Phi_df"]
    lo, hi = s["Phi_ci"]
    xs.append(idx_c)
    ys.append(est)
    lo_e.append(max(0.0, est - lo))
    hi_e.append(max(0.0, hi - est))
    cols.append(col)
    lbls.append(lbl)
for x_i, y_i, le, he, col in zip(xs, ys, lo_e, hi_e, cols):
    ax3.errorbar([x_i], [y_i], yerr=[[le], [he]], fmt="o", color=col, ms=6.2, capsize=3.5, lw=1.8)
ax3.axhline(1.0, color="k", ls=":", lw=1.1, label="Null (pure propensity)")
ax3.set_xticks(xs)
ax3.set_xticklabels(lbls, fontsize=7.4)
ax3.set_ylim(-0.2, 10.5)
ax3.set_ylabel(r"First-shell $\Phi_{\mathrm{d.f.}}^{\mathrm{rot}}$ ($r<1.8,\; \Delta t=20$, 95% CI)")
ax3.set_title(r"(c) All Datasets (95% Parent-Bootstrap CI)")
ax3.annotate(r"T=0.92 CI: $[0, 24.9]$", xy=(4, 9.8), xytext=(2.5, 9.1),
             arrowprops=dict(arrowstyle="->", color="#ff7f0e", lw=1.0), fontsize=7.3, color="#b35806")
ax3.legend(fontsize=7.4, loc="upper left")

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig1_spontaneous_facilitation.png"))
plt.close(fig)


# ==================== FIGURE 2: Entrainment, Thresholds, Cross-Channels & Isotropy ====================
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.8, 4.35), dpi=160)

t100_tag = "M500_T100" if "M500_T100" in summary["iso"] else "M256_T100"
t100_lbl = r"$T=1.00$ ($M=500$)" if t100_tag == "M500_T100" else r"$T=1.00$ ($M=256$)"

for tag, lbl_t, col in [("M500_T095", r"$T=0.95$ ($M=500$)", "#d62728"),
                        (t100_tag, t100_lbl, "#1f77b4")]:
    rows = get_fac(tag, 20.0)
    rr = [r for r in rows if r["rbin"] >= 1]
    rs = [r["r_mid"] for r in rr]
    ax1.errorbar(rs, [r["Pin"] for r in rr], yerr=[r["Pin_se"] for r in rr],
                 fmt="o-", color=col, ms=4.5, capsize=2, lw=1.6, label=rf"$P_{{\mathrm{{in}}}}$ {lbl_t}")
    ax1.errorbar(rs, [r["Pnear"] for r in rr], yerr=[r["Pnear_se"] for r in rr],
                 fmt="s--", mfc="white", color=col, ms=4.5, capsize=2, lw=1.2, label=rf"$P_{{\mathrm{{near}}}}$ {lbl_t}")
ax1.set_xlabel(r"Initial CM separation $r$")
ax1.set_ylabel(r"Conditional jump probability in $I_1$")
ax1.set_title(r"(a) Entrainment ($P_{\mathrm{in}}$) vs Adjacency ($P_{\mathrm{near}}$)")
ax1.legend(fontsize=7.2, loc="upper right")

ch_defs = [
    ((2, 2), "Loose\n" + r"$P_2<0.65$"),
    ((0, 0), "Std Rot\n" + r"$P_2<0.50$"),
    ((1, 1), "Strict\n" + r"$P_2<0.30$"),
    ((3, 3), "SO(3)\n" + r"$\theta>49^\circ$"),
    ((0, 4), r"Rot$\to$Tr"),
    ((4, 0), r"Tr$\to$Rot"),
]
x = np.arange(len(ch_defs))
w = 0.36
y100 = [get_sh1(t100_tag, "r<1.8", 20.0, k[0], k[1])["Phi_df"] for k, _ in ch_defs]
e100 = [min(get_sh1(t100_tag, "r<1.8", 20.0, k[0], k[1])["Phi_se"], 2.5) for k, _ in ch_defs]
y500 = [get_sh1("M500_T095", "r<1.8", 20.0, k[0], k[1])["Phi_df"] for k, _ in ch_defs]
e500 = [min(get_sh1("M500_T095", "r<1.8", 20.0, k[0], k[1])["Phi_se"], 2.5) for k, _ in ch_defs]
ax2.bar(x - w/2, y100, w, yerr=e100, color="#6baed6", alpha=0.88, capsize=2.5, edgecolor="k", lw=0.6, label=t100_lbl)
ax2.bar(x + w/2, y500, w, yerr=e500, color="#fb6a4a", alpha=0.88, capsize=2.5, edgecolor="k", lw=0.6, label=r"$T=0.95$ ($M=500$)")
ax2.axhline(1.0, color="k", ls=":", lw=1.0)
ax2.set_xticks(x)
ax2.set_xticklabels([lbl for _, lbl in ch_defs], fontsize=7.5)
ax2.set_ylim(0.0, 6.5)
ax2.set_ylabel(r"First-shell $\Phi_{\mathrm{d.f.}}$ ($r<1.8,\; \Delta t=20$)")
ax2.set_title(r"(b) Thresholds, SO(3) & Cross-Channels")
ax2.legend(fontsize=7.5, loc="upper right")

for tag, ls, mk_s, lbl_t in [("M500_T095", "-", "o", r"$T=0.95$ ($M=500$)"),
                             (t100_tag, "--", "s", t100_lbl)]:
    d = summary["iso"][tag]
    for ax_t, col, lbl_ax in [("normal", "#d62728", r"plane normal $\mathbf{n}_i$"),
                              ("uB", "#1f77b4", r"body axis $\mathbf{u}_i$")]:
        sub = sorted([r for r in d["directional"] if abs(r["dt"] - 20.0) < 1e-6 and r["axis_type"] == ax_t],
                     key=lambda z: z["cos2_mid"])
        ax3.errorbar([r["cos2_mid"] for r in sub], [r["Phi_df"] for r in sub], yerr=[r["Phi_se"] for r in sub],
                     fmt=mk_s + ls, color=col, ms=4.5, capsize=2.5, lw=1.4, label=f"{lbl_ax}, {lbl_t}")
ax3.axhline(1.0, color="k", ls=":", lw=1.0)
ax3.set_ylim(0.0, 10.5)
ax3.set_xlabel(r"Alignment $\cos^2\psi$ ($r < 1.8,\; \Delta t=20$)")
ax3.set_ylabel(r"Directional $\Phi_{\mathrm{d.f.}}^{\mathrm{rot}}$")
ax3.set_title(r"(c) First-Shell Directional Isotropy")
ax3.legend(fontsize=6.5, loc="upper right")

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig2_mechanism_entrainment_channels.png"))
plt.close(fig)


# ==================== FIGURE 3: Counterfactual Intramolecular-Flip Interventions ====================
dfs_int = []
for T_str in ["095", "092", "088", "085", "082"]:
    df_t = pd.read_csv(os.path.join(DATA_DIR, f"interv_m256_T{T_str}_interv_by_trig.csv"))
    df_t["T"] = float(T_str) / 100.0
    dfs_int.append(df_t)
all_int = pd.concat(dfs_int, ignore_index=True)

fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.8, 4.35), dpi=160)

# Panel A: Spatial decay of continuous response dC2_ex(r, t=8) across all 60 verified A<->B / B<->C flips
for lbl, mask, col, fmt in [
    (r"All flips ($n=60$; 32 A$\leftrightarrow$B, 28 B$\leftrightarrow$C)", all_int["dE_flip"].notna(), "#000000", "o-"),
    (r"Endothermic ($\Delta E>0,\; n=38$)", all_int["dE_flip"] > 0, "#d62728", "s-"),
    (r"Exothermic ($\Delta E\leq 0,\; n=22$)", all_int["dE_flip"] <= 0, "#1f77b4", "^--"),
]:
    sub = all_int[(all_int["t"] == 8.0) & mask]
    rs, ys, es = [], [], []
    for rb, g in sub.groupby("rbin"):
        if rb == 0:
            continue
        vals = (g["dC2_flip"] - g["dC2_ctrl"]).values
        rs.append(0.5 * (g["r_lo"].iloc[0] + g["r_hi"].iloc[0]))
        ys.append(np.mean(vals) * 1e3)
        es.append(np.std(vals, ddof=1) / np.sqrt(len(vals)) * 1e3)
    ax1.errorbar(rs, ys, yerr=es, fmt=fmt, color=col, ms=4.8, capsize=2.5, lw=1.6, label=lbl)
ax1.axhline(0.0, color="k", ls=":", lw=1.0)
ax1.axvline(1.80, color="gray", ls="--", lw=0.9, alpha=0.65)
ax1.set_xlabel(r"CM distance $r$ from flipped molecule")
ax1.set_ylabel(r"Excess relaxation $10^3\,\Delta C_2^{\mathrm{ex}}(r, t=8)$")
ax1.set_title(r"(a) Short-Time Cage Perturbation ($t=8$)")
ax1.legend(fontsize=6.9, loc="upper right")

# Panel B: Decay of first-shell continuous stress response dC2_ex(r<2.3, t) to null by t=20
ts_int = [3.0, 8.0, 20.0, 40.0]
ipool = summary["interv_pooled"]["shell1"]
for lbl, sub_k, col, fmt in [
    (r"All 60 flips ($r<2.3$)", "all", "#000000", "o-"),
    (r"$\Delta E>0$ ($n=38$)", "dE_pos", "#d62728", "s-"),
    (r"$\Delta E\leq 0$ ($n=22$)", "dE_neg", "#1f77b4", "^--"),
]:
    rows_p = sorted([r for r in ipool if r["shell"] == "r<2.3" and r["subset"] == sub_k], key=lambda z: z["t"])
    ax2.errorbar([r["t"] for r in rows_p], [r["dC2_ex"] * 1e3 for r in rows_p],
                 yerr=[r["dC2_ex_se"] * 1e3 for r in rows_p], fmt=fmt, color=col, ms=4.8, capsize=2.5, lw=1.6, label=lbl)
ax2.axhline(0.0, color="k", ls=":", lw=1.0)
ax2.set_xscale("log")
ax2.set_xlabel(r"Time $t$ after instantaneous flip")
ax2.set_ylabel(r"First-shell $10^3\,\Delta C_2^{\mathrm{ex}}(r<2.3, t)$")
ax2.set_title(r"(b) Transient Perturbation Relaxes by $t=20$")
ax2.legend(fontsize=7.4, loc="upper right")

# Panel C: Interventional jump excess G_rot(r<1.8, t) — no invalid spontaneous subtraction!
for lbl, sub_k, col, fmt in [
    (r"All 60 flips ($T=0.82\mathrm{-}0.95$)", "all", "#000000", "o-"),
    (r"Endothermic $\Delta E>0$ ($n=38$)", "dE_pos", "#d62728", "s-"),
    (r"Exothermic $\Delta E\leq 0$ ($n=22$)", "dE_neg", "#1f77b4", "^--"),
]:
    rows_p = sorted([r for r in ipool if r["shell"] == "r<1.8" and r["subset"] == sub_k], key=lambda z: z["t"])
    ax3.errorbar([r["t"] for r in rows_p], [r["G_rot"] * 100 for r in rows_p],
                 yerr=[r["G_rot_se"] * 100 for r in rows_p], fmt=fmt, color=col, ms=4.8, capsize=2.5, lw=1.5, label=lbl)
i95 = sorted([r for r in summary["interv"]["M256_T095"]["shell1"] if r["shell"] == "r<1.8"], key=lambda z: z["t"])
ax3.errorbar([r["t"] for r in i95], [r["G_rot"] * 100 for r in i95],
             yerr=[r["G_rot_se"] * 100 for r in i95], fmt="D:", color="#2ca02c", ms=4.6, capsize=2.5, lw=1.3,
             label=r"$T=0.95$ only ($n=12$; $P_{\mathrm{ctrl}}(20)=0.069\%$)")
ax3.axhline(0.0, color="k", ls=":", lw=1.0)
ax3.set_xscale("log")
ax3.set_xlabel(r"Time $t$ after instantaneous flip")
ax3.set_ylabel(r"First-shell jump excess $G_{\mathrm{rot}}$ (%)")
ax3.set_title(r"(c) Flip Jump Excess (0/60 A$\leftrightarrow$C Swaps)")
ax3.legend(fontsize=6.9, loc="upper left")

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig3_interventional_calibration.png"))
plt.close(fig)


# ==================== FIGURE 4: Coarse Split vs Clean Survival-Hazard Decomposition ====================
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.8, 4.35), dpi=160)

# Panel A: Coarse log-time bin breakdown (any = seq + coj) across datasets
c_specs = [
    ("M256_T100", "T=1.00\nM=256"),
    ("M500_T100", "T=1.00\nM=500"),
    ("M500_T095_3p", "T=0.95\nM=500 (3p)"),
    ("M500_T095", "T=0.95\nM=500 (4p)"),
    ("M256_T095", "T=0.95\nM=256*"),
    ("M256_T092", "T=0.92\nM=256"),
]
c_lbls, v_any, e_any, v_seq, e_seq, v_coj, e_coj = [], [], [], [], [], [], []
for tag, lbl in c_specs:
    d = summary["iso"].get(tag)
    if not d:
        continue
    w = d.get("wing_matched42") if tag == "M256_T095" and "wing_matched42" in d else d.get("wing")
    if not w:
        continue
    ce = w["curves"][-1]
    c_lbls.append(lbl)
    v_any.append(ce["F_causal18"] * 100); e_any.append(ce["F_causal18_se"] * 100)
    v_seq.append(ce["F_seq18"] * 100);    e_seq.append(ce["F_seq18_se"] * 100)
    v_coj.append(ce["F_coj18"] * 100);    e_coj.append(ce["F_coj18_se"] * 100)

xa = np.arange(len(c_lbls))
bw = 0.26
ax1.bar(xa - bw, v_any, bw, yerr=e_any, color="#636363", alpha=0.85, capsize=2, edgecolor="k", lw=0.5, label="Coarse any (seq+coj)")
ax1.bar(xa,      v_coj, bw, yerr=e_coj, color="#fd8d3c", alpha=0.90, capsize=2, edgecolor="k", lw=0.5, label="Same-bin co-jump (coj)")
ax1.bar(xa + bw, v_seq, bw, yerr=e_seq, color="#3182bd", alpha=0.90, capsize=2, edgecolor="k", lw=0.5, label="Strictly earlier (seq)")
ax1.axhline(0.0, color="k", ls=":", lw=1.0)
ax1.set_xticks(xa)
ax1.set_xticklabels(c_lbls, fontsize=7.0)
ax1.set_ylabel(r"Coarse-bin excess jump share at $t\approx 40$ (%)")
ax1.set_title(r"(a) Coarse Log-Bin Split: seq vs coj ($r<1.8$)")
ax1.legend(fontsize=6.9, loc="upper left")

# Panel B: Clean 3-way survival-hazard share F_haz(delta) vs minimum lag buffer delta
deltas_plot = ["0.0", "0.5", "1.0", "2.0", "4.0"]
d_nums = [0.0, 0.5, 1.0, 2.0, 4.0]
haz_specs = [
    ("M500_T095", "pers_cum_r18", r"$T=0.95$ ($M=500$, pers. cum.)", "#2ca02c", "s-"),
    ("M500_T095", "pers_mob_r18", r"$T=0.95$ ($M=500$, pers. inst.)", "#006d2c", "o--"),
    ("M500_T100", "pers_cum_r18", r"$T=1.00$ ($M=500$, pers. cum.)", "#1f77b4", "^-"),
    ("M256_T100", "pers_cum_r18", r"$T=1.00$ ($M=256$, pers. cum.)", "#6baed6", "D:"),
    ("M256_T092", "pers_cum_r18", r"$T=0.92$ ($M=256$, pers. cum.)", "#ff7f0e", "v--"),
]
for tag, mkey, lbl, col, fmt in haz_specs:
    d = summary["iso"].get(tag)
    if not d or mkey not in d.get("ordered_wing", {}):
        continue
    hz = d["ordered_wing"][mkey]["haz"]
    ys = [hz[k]["F_end"] * 100 for k in deltas_plot]
    es = [hz[k]["F_end_se"] * 100 for k in deltas_plot]
    ax2.errorbar(d_nums, ys, yerr=es, fmt=fmt, color=col, ms=4.8, capsize=2.5, lw=1.5, label=lbl)
ax2.axhline(0.0, color="k", ls=":", lw=1.0)
ax2.set_xlabel(r"Minimum prior-neighbor lag buffer $\delta$ (MD units)")
ax2.set_ylabel(r"Strictly-earlier causal share $F_{\mathrm{haz}}(\delta)$ (%)")
ax2.set_title(r"(b) Clean 3-Way Survival-Hazard vs Lag $\delta$")
ax2.legend(fontsize=6.8, loc="upper right")

# Panel C: Exponent shifts Delta_sigma at M500_T095 (4p) & M500_T100 (4p) across estimators
mkey_c = "pers_mob_r18" if "pers_mob_r18" in summary["iso"]["M500_T095"].get("ordered_wing", {}) else "pers_cum_r18"
w500 = summary["iso"]["M500_T095"]["wing"]
ow500_pm = summary["iso"]["M500_T095"]["ordered_wing"].get("pers_mob_r18")
ow500_pc = summary["iso"]["M500_T095"]["ordered_wing"].get("pers_cum_r18")
ow500_rm = summary["iso"]["M500_T095"]["ordered_wing"].get("raw_mob_r18")

est_lbls, est_vals, est_errs, est_cols = [], [], [], []
est_lbls.append("Coarse\nany"); est_vals.append(w500["dsigma18"]); est_errs.append(w500["dsigma18_se"]); est_cols.append("#636363")
est_lbls.append("Coarse\ncoj"); est_vals.append(w500["dsigma_coj18"]); est_errs.append(w500["dsigma_coj18_se"]); est_cols.append("#fd8d3c")
est_lbls.append("Coarse\nseq"); est_vals.append(w500["dsigma_seq18"]); est_errs.append(w500["dsigma_seq18_se"]); est_cols.append("#3182bd")
if ow500_pm:
    for d_s, lbl_s, col_s in [("0.0", "Haz inst\nd=0", "#006d2c"), ("1.0", "Haz inst\nd=1", "#31a354"), ("2.0", "Haz inst\nd=2", "#74c476")]:
        est_lbls.append(lbl_s); est_vals.append(ow500_pm["haz"][d_s]["dsigma"]); est_errs.append(ow500_pm["haz"][d_s]["dsigma_se"]); est_cols.append(col_s)
if ow500_pc:
    for d_s, lbl_s, col_s in [("0.0", "Haz cum\nd=0", "#756bb1"), ("2.0", "Haz cum\nd=2", "#9e9ac8")]:
        est_lbls.append(lbl_s); est_vals.append(ow500_pc["haz"][d_s]["dsigma"]); est_errs.append(ow500_pc["haz"][d_s]["dsigma_se"]); est_cols.append(col_s)

xc = np.arange(len(est_lbls))
ax3.bar(xc, est_vals, yerr=est_errs, color=est_cols, alpha=0.88, capsize=2.5, edgecolor="k", lw=0.6)
ax3.axhline(0.0, color="k", ls=":", lw=1.0)
ax3.set_xticks(xc)
ax3.set_xticklabels(est_lbls, fontsize=6.8)
ax3.set_ylabel(r"Exponent shift $\Delta\sigma = \sigma_{\mathrm{real}} - \sigma_{\mathrm{prim}}$")
ax3.set_title(r"(c) $M=500, T=0.95$ (4p): $\Delta\sigma$ by Estimator")

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig4_wing_causal_decomposition.png"))
plt.close(fig)
print("Saved all 4 revised figures to", FIG_DIR)
