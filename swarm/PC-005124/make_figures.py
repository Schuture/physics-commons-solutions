#!/usr/bin/env python3
"""Generate publication-quality diagnostic figures for PC-005124."""
import json, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_pc005124 as A

DATA_DIR = "submission/PC-005124/data"
OUT_DIR = "submission/PC-005124/results"
FIG_DIR = "submission/PC-005124"

R = json.load(open(os.path.join(OUT_DIR, "pc005124_results.json")))
meta_list = json.load(open(os.path.join(DATA_DIR, "metadata.json")))
meta_map = {(r["model"], r["experiment"], r["member"]): r for r in meta_list}
A.DATA_DIR = DATA_DIR

# Fig 1: Gregory plots for long runs (CESM2 999yr, IPSL 900yr, MIROC6 250yr) + MRI-ESM2-0 (151yr)
fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))
for ax, (m, mem) in zip(axes.flat, [("CESM2","r1i1p1f1"), ("IPSL-CM6A-LR","r1i1p1f1"), ("MIROC6","r1i1p1f1"), ("MRI-ESM2-0","r1i1p1f1")]):
    r2 = A.load_run_anomaly(m, "abrupt-2xCO2", mem, meta_map, "full_linear")
    r4 = A.load_run_anomaly(m, "abrupt-4xCO2", mem, meta_map, "full_linear")
    r05 = A.load_run_anomaly(m, "abrupt-0p5xCO2", mem, meta_map, "full_linear")
    ax.scatter(r05["tas"], r05["net_toa"], s=10, alpha=0.45, color="#2b83ba", label="0.5xCO2")
    ax.scatter(r2["tas"], r2["net_toa"], s=12, alpha=0.55, color="#fdae61", label="2xCO2")
    ax.scatter(r4["tas"][:150], r4["net_toa"][:150], s=12, alpha=0.55, color="#d7191c", label="4xCO2 (yr 1-150)")
    if len(r4["tas"]) > 150:
        ax.scatter(r4["tas"][150:], r4["net_toa"][150:], s=8, alpha=0.45, color="#7f0000", marker="^", label=f"4xCO2 (yr 151-{len(r4['tas'])})")
    # overlay K=3 curve for 4x and 2L-e1 for 2x
    e = R["flagship"][m]
    t4 = np.linspace(0.5, len(r4["tas"]), 400)
    E = np.exp(-t4[:, None] / np.array(e["k4_3"]["tau"])[None, :])
    T_k3 = e["k4_3"]["Teq"] - E @ np.array(e["k4_3"]["a"])
    N_k3 = E @ np.array(e["k4_3"]["b"])
    ax.plot(T_k3, N_k3, color="black", lw=1.8, label=f"4x K=3 (Teq={e['k4_3']['Teq']:.1f}K)")
    if e["piclim"]:
        ax.scatter([0], [e["piclim"]["erf4_fsst"]], marker="*", s=160, color="gold", edgecolor="black", zorder=10, label=f"piClim-4x ({e['piclim']['erf4_fsst']:.2f})")
    ax.axhline(0, color="gray", lw=0.8, ls="--")
    ax.axvline(0, color="gray", lw=0.8, ls="--")
    ax.set_title(f"{m} ({mem})", fontsize=11, fontweight="bold")
    ax.set_xlabel(r"$\Delta T$ (K)")
    ax.set_ylabel(r"$\Delta N$ (W m$^{-2}$)")
    ax.legend(fontsize=7.5, loc="upper right", framealpha=0.85)
fig.suptitle("PC-005124: Gregory Diagrams (0.5x, 2x, 4xCO2) and Multi-Exponential Fits", fontsize=13)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig1_gregory_longruns.png"), dpi=160)
plt.close(fig)

# Fig 2: D = dT(2->4) - dT(1->2) across 10 models + Shapley forcing vs feedback decomposition
fg = R["flagship"]
models = list(fg.keys())
x = np.arange(len(models))
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.2), gridspec_kw={"width_ratios": [1.15, 1.0]})

D_g = [fg[m]["decomp"]["greg_150"]["D"] for m in models]
lo_g = [D_g[i] - fg[models[i]]["boot"]["greg_150_B10_N4000"]["D_ci95"][0] for i in range(len(models))]
hi_g = [fg[models[i]]["boot"]["greg_150_B10_N4000"]["D_ci95"][1] - D_g[i] for i in range(len(models))]
D_e1 = [fg[m]["decomp"]["ebm_e1"]["D"] for m in models]
D_ef = [fg[m]["decomp"]["ebm_ef"]["D"] for m in models]

w = 0.27
ax1.bar(x - w, D_g, w, yerr=[lo_g, hi_g], capsize=3, color="#2c7bb6", label="Greg-150 (95% res. boot.)")
ax1.bar(x, D_e1, w, color="#fdae61", label=r"2L-EBM ($\varepsilon=1$)")
ax1.bar(x + w, D_ef, w, color="#d7191c", label=r"2L-EBM ($\varepsilon$ free)*")
ax1.axhline(0, color="black", lw=0.8)
ax1.set_xticks(x)
ax1.set_xticklabels(models, rotation=35, ha="right", fontsize=8.5)
ax1.set_ylabel(r"$\mathcal{D} = \Delta T_{2\to 4} - \Delta T_{1\to 2}$ (K)")
ax1.set_title(r"Second Minus First CO$_2$ Doubling Warming")
ax1.legend(fontsize=8)
ax1.grid(axis="y", alpha=0.25)

# Right panel: forcing-vs-feedback stacked bars under 3 forcing specs (2L-EBM eps=1)
specs = [
    ("Naive Greg-150\n(fit F)", "greg_150"),
    ("2L-EBM (e=1)\n+ Meinshausen 2020\n(rF=1.100)", "ebm_e1__meinshausen2020"),
    ("2L-EBM (e=1)\n+ He 2023 central\n(rF=1.160)", "ebm_e1__he2023_central"),
    ("2L-EBM (e=1)\n+ He 2023 high\n(rF=1.200)", "ebm_e1__he2023_high"),
]
xs = np.arange(len(specs))
DFs = [np.mean([fg[m]["decomp"][k]["D_F"] for m in models]) for _, k in specs]
DAs = [np.mean([fg[m]["decomp"][k]["D_alpha"] for m in models]) for _, k in specs]
Ds = [DFs[i] + DAs[i] for i in range(len(specs))]
ax2.bar(xs - 0.18, DFs, 0.34, color="#1a9641", label=r"Forcing non-log ($\mathcal{D}_F$)")
ax2.bar(xs + 0.18, DAs, 0.34, color="#7b3294", label=r"Feedback state dep. ($\mathcal{D}_\alpha$)")
for i in range(len(specs)):
    ax2.plot([i - 0.36, i + 0.36], [Ds[i], Ds[i]], color="black", lw=2, label="Total mean D" if i == 0 else None)
ax2.axhline(0, color="black", lw=0.8)
ax2.set_xticks(xs)
ax2.set_xticklabels([s[0] for s in specs], fontsize=8)
ax2.set_ylabel("10-model mean contribution (K)")
ax2.set_title("Exact Shapley Decomposition vs Forcing Model")
ax2.legend(fontsize=8)
ax2.grid(axis="y", alpha=0.25)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig2_doubling_diff_decomp.png"), dpi=160)
plt.close(fig)

# Fig 3: Window convergence on CESM2 (999yr) & IPSL (900yr) + 0.5x->1x->2x->4x doubling steps
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.8))
for key, col, lbl in [("CESM2_4x_window", "#d7191c", "CESM2 4x (999 yr)"), ("IPSL-CM6A-LR_4x_window", "#2c7bb6", "IPSL-CM6A-LR 4x (900 yr)"), ("MIROC6_4x_window", "#1a9641", "MIROC6 4x (250 yr)")]:
    wc = R["convergence"][key]
    ws = sorted(int(k) for k in wc.keys())
    ax1.plot(ws, [wc[str(w)]["greg_Teq"] for w in ws], "o-", color=col, label=f"{lbl} Greg")
    ax1.plot(ws, [wc[str(w)]["ebm_ef_Teq"] for w in ws], "s--", color=col, alpha=0.75, label=f"{lbl} 2L-ef")
ax1.set_xscale("log")
ax1.set_xlabel("Fit window length (years)")
ax1.set_ylabel(r"Estimated $\Delta T_{\mathrm{eq}}(4\times\mathrm{CO}_2)$ (K)")
ax1.set_title("Equilibration Convergence with Integration Length")
ax1.legend(fontsize=7.5, ncol=1)
ax1.grid(True, alpha=0.25)

# Right panel: 7 models with 0.5x -> 1x -> 2x -> 4x (Greg-150 step warmings)
hmods = [m for m in models if fg[m]["half"] is not None]
steps = np.array([1, 2, 3])
for m in hmods:
    e = fg[m]
    d05 = e["half"]["dT_05_1_g150"]
    d12 = e["g2_150"]["Teq"]
    d24 = e["g4_150"]["Teq"] - d12
    ax2.plot(steps, [d05, d12, d24], "o-", label=m, lw=1.6)
ax2.set_xticks(steps)
ax2.set_xticklabels([r"$0.5\times\to 1\times$", r"$1\times\to 2\times$", r"$2\times\to 4\times$"])
ax2.set_ylabel("Equilibrated warming per doubling (K, Greg-150)")
ax2.set_title("7-Model Stepwise Warming Progression")
ax2.legend(fontsize=7.5, loc="upper left")
ax2.grid(True, alpha=0.25)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig3_05x_to_4x_and_conv.png"), dpi=160)
plt.close(fig)
print("Generated 3 figures in", FIG_DIR)
