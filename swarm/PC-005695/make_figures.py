#!/usr/bin/env python3
"""Generate 4 publication-grade diagnostic figures for PC-005695 from summary_all.json & CSVs."""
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
plt.rcParams.update({"font.size": 9.2, "axes.grid": True, "grid.alpha": 0.25})


def get_fac(tag, dt, cs=0, cd=0, K_use=None):
    d = summary["iso"].get(tag)
    if not d:
        return []
    if K_use is None:
        K_use = d["K_max"]
    rows = [r for r in d["facil"] if r["K_used"] == K_use and abs(r["dt"] - dt) < 1e-6 and r["ch_src"] == cs and r["ch_dst"] == cd]
    rows.sort(key=lambda r: r["r_mid"])
    return rows


# ==================== FIGURE 1: Spontaneous Causal Rotational Facilitation ====================
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.6, 4.3), dpi=160)

# Panel A: Lag dt-dependence & finite-size convergence at T=0.95 (M=500 primary + M=256 overlay)
colors_dt = {3.0: "#1f77b4", 8.0: "#2ca02c", 20.0: "#d62728"}
for dt_v in [3.0, 8.0, 20.0]:
    rows = get_fac("M500_T095", dt_v)
    if not rows:
        continue
    rs = [r["r_mid"] for r in rows]
    ys = [max(0.25, r["Phi_df"]) for r in rows]
    es = [r["Phi_se"] for r in rows]
    ax1.errorbar(rs, ys, yerr=es, fmt="o-", color=colors_dt[dt_v], ms=4.5, capsize=2.5, lw=1.6,
                 label=rf"$M=500,\; \Delta t={dt_v:.0f}$")
rows256 = get_fac("M256_T095", 20.0)
if rows256:
    ax1.errorbar([r["r_mid"] for r in rows256], [max(0.25, r["Phi_df"]) for r in rows256],
                 yerr=[r["Phi_se"] for r in rows256], fmt="s--", mfc="white", color="#333333",
                 ms=5.0, capsize=2.5, lw=1.2, label=r"$M=256,\; \Delta t=20$")
ax1.axhline(1.0, color="k", ls=":", lw=1.0)
ax1.axvline(1.80, color="gray", ls="--", lw=0.9, alpha=0.65, label=r"1st shell ($r=1.8$)")
ax1.set_yscale("log")
ax1.set_ylim(0.35, 12.0)
ax1.set_xlabel(r"Initial CM separation $r$")
ax1.set_ylabel(r"Causal ratio $\Phi_{\mathrm{d.f.}}^{\mathrm{rot}}(r, \Delta t)$")
ax1.set_title(r"(a) Lag $\Delta t$ & Box-Size Check ($T=0.95$)")
ax1.legend(fontsize=7.5, loc="upper right")

# Panel B: Temperature evolution of Phi_df(r, dt=20)
temp_specs = [
    ("M256_T100", r"$T=1.00$ ($M=256$)", "#1f77b4", "o-"),
    ("M500_T095", r"$T=0.95$ ($M=500$)", "#2ca02c", "s-"),
    ("M256_T092", r"$T=0.92$ ($M=256$)", "#ff7f0e", "^-"),
]
for tag, lbl, col, fmt in temp_specs:
    rows = get_fac(tag, 20.0)
    if not rows:
        continue
    # Only plot bins with finite nonzero Phi
    rr = [r for r in rows if r["Phi_df"] > 0.05]
    ax2.errorbar([r["r_mid"] for r in rr], [r["Phi_df"] for r in rr], yerr=[r["Phi_se"] for r in rr],
                 fmt=fmt, color=col, ms=4.8, capsize=2.5, lw=1.6, label=lbl)
ax2.axhline(1.0, color="k", ls=":", lw=1.0)
ax2.axvline(1.80, color="gray", ls="--", lw=0.9, alpha=0.65)
ax2.set_yscale("log")
ax2.set_ylim(0.35, 35.0)
ax2.set_xlabel(r"Initial CM separation $r$")
ax2.set_ylabel(r"Causal ratio $\Phi_{\mathrm{d.f.}}^{\mathrm{rot}}(r, \Delta t=20)$")
ax2.set_title(r"(b) Strengthening on Cooling ($\Delta t=20$)")
ax2.legend(fontsize=7.8, loc="upper right")

# Panel C: Excess reorientation probability Delta_R(r, dt=20) & K/2 vs K convergence
for tag, lbl, col, fmt in temp_specs:
    rows = get_fac(tag, 20.0)
    if not rows:
        continue
    ax3.errorbar([r["r_mid"] for r in rows], [r["Delta_R"] * 100 for r in rows],
                 yerr=[r["Delta_R_se"] * 100 for r in rows], fmt=fmt, color=col, ms=4.8,
                 capsize=2.5, lw=1.6, label=lbl)
rows_k32 = get_fac("M500_T095", 20.0, K_use=32)
if rows_k32:
    ax3.errorbar([r["r_mid"] for r in rows_k32], [r["Delta_R"] * 100 for r in rows_k32],
                 yerr=[r["Delta_R_se"] * 100 for r in rows_k32], fmt="D:", mfc="white",
                 color="#1b7837", ms=4.5, capsize=2, lw=1.1, label=r"$T=0.95$ ($M=500, K=32$)")
ax3.axhline(0.0, color="k", ls=":", lw=1.0)
ax3.axvline(1.80, color="gray", ls="--", lw=0.9, alpha=0.65)
ax3.set_xlabel(r"Initial CM separation $r$")
ax3.set_ylabel(r"Excess jump prob. $\Delta R_{\mathrm{rot}}$ (%)")
ax3.set_title(r"(c) Excess Rate $\Delta R_{\mathrm{rot}}$ & $K$-Convergence")
ax3.legend(fontsize=7.4, loc="upper right")

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig1_spontaneous_facilitation.png"))
plt.close(fig)


# ==================== FIGURE 2: Entrainment Mechanism, Channels & Directional Isotropy ====================
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.6, 4.3), dpi=160)

# Panel A: Chacko Eqs. (2)-(3) Pin vs Pnear at T=0.95 (M=500) & T=1.00 (M=256)
for tag, lbl_t, col in [("M500_T095", r"$T=0.95$ ($M=500$)", "#d62728"),
                        ("M256_T100", r"$T=1.00$ ($M=256$)", "#1f77b4")]:
    rows = get_fac(tag, 20.0)
    # Exclude bin 0 where Pin_den is sparse; plot r_mid >= 1.5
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

# Panel B: Cross-channel & threshold comparison in pooled first shell r < 1.8 at T=0.95 (M=500) & T=1.00 (M=256)
ch_defs = [
    ((2, 2), "Loose\n" + r"$P_2<0.65$", "#76b7b2"),
    ((0, 0), "Std Rot\n" + r"$P_2<0.50$", "#1f77b4"),
    ((1, 1), "Strict\n" + r"$P_2<0.30$", "#08306b"),
    ((3, 3), "SO(3)\n" + r"$\theta>49^\circ$", "#9467bd"),
    ((0, 4), r"Rot$\to$Tr", "#2ca02c"),
    ((4, 0), r"Tr$\to$Rot", "#ff7f0e"),
]
sh500 = {(s["ch_src"], s["ch_dst"]): s for s in summary["iso"]["M500_T095"]["facil_shell1"]
         if s["shell"] == "r<1.8" and s["K_used"] == 64 and abs(s["dt"] - 20.0) < 1e-6}
sh100 = {(s["ch_src"], s["ch_dst"]): s for s in summary["iso"]["M256_T100"]["facil_shell1"]
         if s["shell"] == "r<1.8" and s["K_used"] == 64 and abs(s["dt"] - 20.0) < 1e-6}
x = np.arange(len(ch_defs))
w = 0.36
y500 = [sh500[k]["Phi_df"] for k, _, _ in ch_defs]
e500 = [min(sh500[k]["Phi_se"], 2.5) for k, _, _ in ch_defs]  # cap huge Tr->Rot visual bar nicely; exact in table
y100 = [sh100[k]["Phi_df"] for k, _, _ in ch_defs]
e100 = [sh100[k]["Phi_se"] for k, _, _ in ch_defs]
ax2.bar(x - w/2, y100, w, yerr=e100, color="#6baed6", alpha=0.88, capsize=2.5, edgecolor="k", lw=0.6, label=r"$T=1.00$ ($M=256$)")
ax2.bar(x + w/2, y500, w, yerr=e500, color="#fb6a4a", alpha=0.88, capsize=2.5, edgecolor="k", lw=0.6, label=r"$T=0.95$ ($M=500$)")
ax2.axhline(1.0, color="k", ls=":", lw=1.0)
ax2.set_xticks(x)
ax2.set_xticklabels([lbl for _, lbl, _ in ch_defs], fontsize=7.5)
ax2.set_ylim(0.0, 6.2)
ax2.set_ylabel(r"First-shell $\Phi_{\mathrm{d.f.}}$ ($r<1.8,\; \Delta t=20$)")
ax2.set_title(r"(b) Thresholds, SO(3) & Cross-Channels")
ax2.legend(fontsize=7.6, loc="upper right")

# Panel C: Directional isotropy inside r < 1.8 at T=0.95 (M=500) & T=1.00 (M=256)
for tag, ls, mk_s, lbl_t in [("M500_T095", "-", "o", r"$T=0.95$ ($M=500$)"),
                             ("M256_T100", "--", "s", r"$T=1.00$ ($M=256$)")]:
    d = summary["iso"][tag]
    for ax_t, col, lbl_ax in [("normal", "#d62728", r"plane normal $\mathbf{n}_i$"),
                              ("uB", "#1f77b4", r"body axis $\mathbf{u}_i$")]:
        sub = sorted([r for r in d["directional"] if abs(r["dt"] - 20.0) < 1e-6 and r["axis_type"] == ax_t],
                     key=lambda z: z["cos2_mid"])
        ax3.errorbar([r["cos2_mid"] for r in sub], [r["Phi_df"] for r in sub], yerr=[r["Phi_se"] for r in sub],
                     fmt=mk_s + ls, color=col, ms=4.5, capsize=2.5, lw=1.4, label=f"{lbl_ax}, {lbl_t}")
ax3.axhline(1.0, color="k", ls=":", lw=1.0)
ax3.set_ylim(0.0, 9.0)
ax3.set_xlabel(r"Alignment $\cos^2\psi$ ($r < 1.8,\; \Delta t=20$)")
ax3.set_ylabel(r"Directional $\Phi_{\mathrm{d.f.}}^{\mathrm{rot}}$")
ax3.set_title(r"(c) First-Shell Directional Isotropy")
ax3.legend(fontsize=6.8, loc="upper left")

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig2_mechanism_entrainment_channels.png"))
plt.close(fig)


# ==================== FIGURE 3: Counterfactual Metropolis-Flip Green's Function & Calibration ====================
# Load all 5 interventional CSVs to compute exact all-T pooled spatial decay & dE split!
dfs_int = []
for T_str in ["095", "092", "088", "085", "082"]:
    df_t = pd.read_csv(os.path.join(DATA_DIR, f"interv_m256_T{T_str}_interv_by_trig.csv"))
    df_t["T"] = float(T_str) / 100.0
    dfs_int.append(df_t)
all_int = pd.concat(dfs_int, ignore_index=True)

fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.6, 4.3), dpi=160)

# Panel A: Spatial decay of continuous response dC2_excess(r, t=8) across all 60 Metropolis flips (dE>0 vs dE<=0)
for lbl, mask, col, fmt in [
    (r"All flips ($n=60$, $T=0.82\mathrm{-}0.95$)", all_int["dE_flip"].notna(), "#000000", "o-"),
    (r"Endothermic ($\Delta E>0,\; n=38$)", all_int["dE_flip"] > 0, "#d62728", "s-"),
    (r"Exothermic ($\Delta E\leq 0,\; n=22$)", all_int["dE_flip"] <= 0, "#1f77b4", "^--"),
]:
    sub = all_int[(all_int["t"] == 8.0) & mask]
    rs, ys, es = [], [], []
    for rb, g in sub.groupby("rbin"):
        if rb == 0:  # sparse r<1.3 bin; plot r>=1.3 where every trigger has neighbors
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
ax1.set_title(r"(a) Basin-to-Basin Elastic Stress ($t=8$)")
ax1.legend(fontsize=7.3, loc="upper right")

# Panel B: First-shell (r<1.8) jump excess G_rot(t) vs lag t: all 60 flips vs dE>0 vs dE<=0 & T=0.95
ts_int = [3.0, 8.0, 20.0, 40.0]
for lbl, mask, col, fmt in [
    (r"All 60 flips ($r<1.8$)", all_int["dE_flip"].notna(), "#000000", "o-"),
    (r"$\Delta E>0$ ($n=38$)", all_int["dE_flip"] > 0, "#d62728", "s-"),
    (r"$\Delta E\leq 0$ ($n=22$)", all_int["dE_flip"] <= 0, "#1f77b4", "^--"),
]:
    ys, es = [], []
    for tv in ts_int:
        sub = all_int[(all_int["t"] == tv) & (all_int["rbin"].isin([0, 1])) & mask]
        gt = sub.groupby(["T", "parent", "trig_idx"]).apply(
            lambda z: np.sum(z["G_rot"] * z["n_mol"]) / max(1, np.sum(z["n_mol"])), include_groups=False).values
        ys.append(np.mean(gt) * 100.0)
        es.append(np.std(gt, ddof=1) / np.sqrt(len(gt)) * 100.0)
    ax2.errorbar(ts_int, ys, yerr=es, fmt=fmt, color=col, ms=4.8, capsize=2.5, lw=1.6, label=lbl)
ax2.axhline(0.0, color="k", ls=":", lw=1.0)
ax2.set_xscale("log")
ax2.set_xlabel(r"Time $t$ after Metropolis flip")
ax2.set_ylabel(r"First-shell jump excess $G_{\mathrm{rot}}$ (%)")
ax2.set_title(r"(b) Interventional $G_{\mathrm{rot}}(r<1.8, t)$ vs $\Delta E_{\mathrm{flip}}$")
ax2.legend(fontsize=7.6, loc="upper left")

# Panel C: Calibration Bar Chart — Spontaneous MD Delta_R vs Metropolis-Flip G_rot (r<1.8, t=20)!
# Direct test of entrainment vs static post-jump stress!
cal_labels = [
    "Spont. MD\n" + r"$T=1.00$",
    "Spont. MD\n" + r"$T=0.95$" + "\n(M=500)",
    "Spont. MD\n" + r"$T=0.95$" + "\n(7-parent)",
    "Flip Interv.\n" + r"$T=0.95$" + "\n(n=12)",
    "Flip Interv.\nAll-T\n(n=60)",
    "Flip Interv.\n" + r"$\Delta E>0$" + "\n(n=38, t=8)",
]
s100 = [s for s in summary["iso"]["M256_T100"]["facil_shell1"] if s["shell"]=="r<1.8" and s["K_used"]==64 and abs(s["dt"]-20)<1e-6 and s["ch_src"]==0 and s["ch_dst"]==0][0]
s500 = [s for s in summary["iso"]["M500_T095"]["facil_shell1"] if s["shell"]=="r<1.8" and s["K_used"]==64 and abs(s["dt"]-20)<1e-6 and s["ch_src"]==0 and s["ch_dst"]==0][0]
sp95 = [s for s in summary["T095_pooled"]["shell1"] if s["shell"]=="r<1.8"][0]
i95  = [s for s in summary["interv"]["M256_T095"]["shell1"] if s["shell"]=="r<1.8" and abs(s["t"]-20)<1e-6][0]
iall = [s for s in summary["interv_pooled"]["shell1"] if s["shell"]=="r<1.8" and s["subset"]=="all" and abs(s["t"]-20)<1e-6][0]
ipos = [s for s in summary["interv_pooled"]["shell1"] if s["shell"]=="r<1.8" and s["subset"]=="dE_pos" and abs(s["t"]-8)<1e-6][0]
cal_vals = [s100["Delta_R"]*100, s500["Delta_R"]*100, sp95["Delta_R"]*100, i95["G_rot"]*100, iall["G_rot"]*100, ipos["G_rot"]*100]
cal_errs = [s100["Delta_R_se"]*100, s500["Delta_R_se"]*100, sp95["Delta_R_se"]*100, i95["G_rot_se"]*100, iall["G_rot_se"]*100, ipos["G_rot_se"]*100]
cal_cols = ["#1f77b4", "#2ca02c", "#66c2a5", "#fc8d62", "#d62728", "#b2182b"]
xc = np.arange(len(cal_labels))
ax3.bar(xc, cal_vals, yerr=cal_errs, color=cal_cols, alpha=0.86, capsize=3, edgecolor="k", lw=0.6)
ax3.axhline(0.0, color="k", ls=":", lw=1.0)
ax3.set_xticks(xc)
ax3.set_xticklabels(cal_labels, fontsize=6.8)
ax3.set_ylabel(r"First-shell excess jump prob. (%)")
ax3.set_title(r"(c) Calibration: Spontaneous vs Flip Bypass")

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig3_interventional_calibration.png"))
plt.close(fig)


# ==================== FIGURE 4: Wing Decomposition f_mob(t), F_causal(t) & chi''(omega) ====================
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.6, 4.3), dpi=160)

# Panel A: Propensity-controlled decomposition of f_mob(t) for M500_T095 (cleanest high-stats supercooled set)
w500 = summary["iso"]["M500_T095"]["wing"]
c = [r for r in w500["curves"] if r["t"] >= 1.5]
ts = np.array([r["t"] for r in c])
ax1.errorbar(ts, [r["fmob"] for r in c], yerr=[r["fmob_se"] for r in c],
             fmt="ko-", ms=4.2, lw=1.8, capsize=2,
             label=rf"Real $f_{{\mathrm{{mob}}}}$ ($\sigma={w500['sigma_real']:.2f}\pm{w500['sigma_real_se']:.2f}$)")
ax1.errorbar(ts, [r["f_prim18"] for r in c], yerr=[r["f_prim18_se"] for r in c],
             fmt="s--", color="#1f77b4", ms=4.0, lw=1.5, capsize=2,
             label=rf"Primary $f_{{\mathrm{{prim}}}}$ ($\sigma={w500['sigma_prim18']:.2f}\pm{w500['sigma_prim18_se']:.2f}$)")
# Only plot positive causal excess points cleanly (t >= 4)
c_pos = [r for r in c if r["df_causal18"] > 0 and r["t"] >= 3.0]
ax1.errorbar([r["t"] for r in c_pos], [r["df_causal18"] for r in c_pos],
             yerr=[r["df_causal18_se"] for r in c_pos],
             fmt="^-", color="#d62728", ms=4.2, lw=1.5, capsize=2,
             label=r"Causal excess $\Delta f_{\mathrm{causal}}$ ($r<1.8$)")
ax1.set_xscale("log"); ax1.set_yscale("log")
ax1.set_xlim(1.3, 50.0)
ax1.set_xlabel(r"Time $t$")
ax1.set_ylabel(r"Mobile molecule fraction")
ax1.set_title(r"(a) Propensity-Controlled $f_{\mathrm{mob}}(t)$ ($T=0.95, M=500$)")
ax1.legend(fontsize=7.2, loc="lower right")

# Panel B: Causal excess fraction F_causal(t) across temperatures (t >= 3)
wing_specs = [
    ("M256_T100", r"$T=1.00$ ($M=256$)", "#1f77b4", "o-"),
    ("M500_T095", r"$T=0.95$ ($M=500$)", "#2ca02c", "s-"),
    ("M256_T095", r"$T=0.95$ ($M=256$)", "#66c2a5", "s--"),
    ("M256_T092", r"$T=0.92$ ($M=256$)", "#ff7f0e", "^-"),
]
for tag, lbl, col, fmt in wing_specs:
    w_d = summary["iso"][tag]["wing"]
    cc = [r for r in w_d["curves"] if r["t"] >= 3.0]
    ax2.errorbar([r["t"] for r in cc], [r["F_causal18"] * 100 for r in cc],
                 yerr=[r["F_causal18_se"] * 100 for r in cc],
                 fmt=fmt, color=col, ms=4.2, capsize=2, lw=1.5, label=lbl)
ax2.axhline(0.0, color="k", ls=":", lw=1.0)
ax2.set_xscale("log")
ax2.set_ylim(-5.0, 42.0)
ax2.set_xlabel(r"Time $t$")
ax2.set_ylabel(r"Causal excess fraction $F_{\mathrm{causal}}(t)$ (%)")
ax2.set_title(r"(b) Growing Causal Share of Early Mobility ($r<1.8$)")
ax2.legend(fontsize=7.4, loc="upper left")

# Panel C: Self-consistent post-caging rotational decorrelation C2(2) - C2(t): Real vs Primary (zero Fourier truncation!)
for tag, lbl, col in [("M256_T100", r"$T=1.00$ ($M=256$)", "#1f77b4"),
                      ("M500_T095", r"$T=0.95$ ($M=500$)", "#2ca02c"),
                      ("M256_T092", r"$T=0.92$ ($M=256$)", "#ff7f0e")]:
    w_d = summary["iso"][tag]["wing"]
    cc = [r for r in w_d["curves"] if r["t"] >= 2.0]
    t_c = np.array([r["t"] for r in cc])
    c2_0 = cc[0]["C2"]
    c2p_0 = cc[0]["C2_prim18"]
    dc2_real = np.array([c2_0 - r["C2"] for r in cc])
    dc2_prim = np.array([c2p_0 - r["C2_prim18"] for r in cc])
    pct = w_d["c2_causal_pct18"]
    ax3.plot(t_c, dc2_real * 1e3, "o-", color=col, ms=3.8, lw=1.8, label=f"{lbl} (causal {pct:.1f}%)")
    ax3.plot(t_c, dc2_prim * 1e3, "s--", mfc="white", color=col, ms=3.4, lw=1.3, alpha=0.9)
ax3.plot([], [], "ko-", ms=3.5, lw=1.6, label="Real (solid)")
ax3.plot([], [], "ks--", mfc="white", ms=3.2, lw=1.3, label="Primary only (dashed)")
ax3.set_xscale("log")
ax3.set_xlabel(r"Time $t$")
ax3.set_ylabel(r"Post-caging decorrelation $10^3\,[C_2(2)-C_2(t)]$")
ax3.set_title(r"(c) $C_2(t)$ Decay: Real vs Primary ($r<1.8$)")
ax3.legend(fontsize=7.0, loc="upper left")

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig4_wing_causal_decomposition.png"))
plt.close(fig)
print("Saved all 4 publication-grade figures to", FIG_DIR)
