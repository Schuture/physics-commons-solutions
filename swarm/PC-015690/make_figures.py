#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-015690 from data/results.json."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "data" / "results.json").read_text())

plt.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
})

# Figure 1: BC classification (Model B vs C1 vs A vs beta=1) + BPK Fig. 1 ablation
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))

bcs = ["BC3", "BC3_tau", "BC_DW", "BC3_conf", "BC1", "BC2", "BC1_now", "Dir", "Dir_conf"]
labels = ["BC3", "BC3_tau", "BC_DW", "BC3_conf", "BC1", "BC2", "BC1_now", "Dir", "Dir_conf"]
x = np.arange(len(bcs))
w = 0.20

b_ci = [DATA["bc_classification_Wi100_k1_eps1e3"][bc]["ModelB"][1] for bc in bcs]
c1_ci = [DATA["bc_classification_Wi100_k1_eps1e3"][bc]["ModelC1"][1] for bc in bcs]
b1_ci = [DATA["bc_classification_Wi100_k1_eps1e3"][bc]["ModelB_b1"][1] for bc in bcs]
a_ci = [DATA["bc_classification_Wi100_k1_eps1e3"][bc]["ModelA"][1] for bc in bcs]

def symlog_vals(vals):
    return np.array(vals)

ax1.axhline(0.0, color="k", lw=0.8)
ax1.bar(x - 1.5*w, b_ci,  width=w, label=r"Model B ($\gamma_{\mathrm{tf}}=1, \beta=0.9$)", color="#1f77b4")
ax1.bar(x - 0.5*w, c1_ci, width=w, label=r"Model C1 ($\gamma_{\mathrm{tf}}=1, \beta=0.9$)", color="#2ca02c")
ax1.bar(x + 0.5*w, b1_ci, width=w, label=r"Model B ($\gamma_{\mathrm{tf}}=1, \beta=1.0$)", color="#ff7f0e")
ax1.bar(x + 1.5*w, a_ci,  width=w, label=r"Model A ($\gamma_{\mathrm{BPK}}=1, \beta=0.9$)", color="#9467bd")
ax1.set_yscale("symlog", linthresh=1e-3)
ax1.set_xticks(x)
ax1.set_xticklabels(labels, rotation=30, ha="right")
ax1.set_ylabel(r"Leading $\mathrm{Im}(c)$")
ax1.set_title(r"(a) Wall-BC classification ($Wi=100, \varepsilon=10^{-3}, k=1$)")
ax1.legend(loc="upper left", frameon=True)
ax1.grid(axis="y", alpha=0.3)

# Panel (b): Surgical ablation at BPK (2023) Fig. 1 parameters (BC1, Wi=100, beta=0.95, eps=1e-3, k=3)
abl = DATA["ablation"]["BPK_Fig1_BC1"]
abl_keys = [
    ("SF_decoupled", "Single-fluid\n(BPK Fig. 1)"),
    ("Fickian_n_only", "Fickian $n$\nonly"),
    ("Stress_in_n_g0", r"Stress in $n$" "\n" r"($\gamma_{\mathrm{tf}}=0$)"),
    ("B_g1e-4", r"Model B" "\n" r"$\gamma_{\mathrm{tf}}=10^{-4}$"),
    ("B_g1e-2", r"Model B" "\n" r"$\gamma_{\mathrm{tf}}=10^{-2}$"),
    ("B_g1", r"Model B" "\n" r"$\gamma_{\mathrm{tf}}=1$"),
    ("C1_g1", r"Model C1" "\n" r"$\gamma_{\mathrm{tf}}=1$"),
]
xa = np.arange(len(abl_keys))
vals_a = [abl[k][1] for k, _ in abl_keys]
colors_a = ["#7f7f7f", "#bcbd22", "#d62728", "#e377c2", "#ff9896", "#1f77b4", "#2ca02c"]
ax2.bar(xa, vals_a, color=colors_a, width=0.65)
ax2.set_yscale("log")
ax2.set_ylim(2e-5, 8e-2)
ax2.set_xticks(xa)
ax2.set_xticklabels([lbl for _, lbl in abl_keys], fontsize=8)
ax2.set_ylabel(r"Leading $\mathrm{Im}(c)$ (log scale)")
ax2.set_title(r"(b) Ablation at BPK (2023) Fig. 1 ($BC1, Wi=100, \beta=0.95, k=3$)")
ax2.grid(axis="y", alpha=0.3)
for i, v in enumerate(vals_a):
    ax2.text(i, v * 1.18, f"{v:.2e}", ha="center", va="bottom", fontsize=7, rotation=15)

fig.tight_layout()
fig.savefig(HERE / "fig_bc_and_ablation.png", bbox_inches="tight")
plt.close(fig)

# Figure 2: Deep dive into the two new instabilities (B BC3_conf melt + beta=1.0 BC1/Dir)
fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.0))

# (a) B BC3_conf melt vs beta (Wi=8, kbar=0.05)
m = DATA["melt_BC3conf"]
betas = [d["beta"] for d in m["beta_sweep"]]
oms = [d["omega_i"] for d in m["beta_sweep"]]
axes[0, 0].axhline(0.0, color="k", lw=0.8, ls="--")
axes[0, 0].semilogx(betas, oms, "o-", color="#d62728", lw=1.8, ms=5)
axes[0, 0].set_xlabel(r"Viscosity ratio $\beta$")
axes[0, 0].set_ylabel(r"Growth rate $\omega_i = k c_i$")
axes[0, 0].set_title(r"(a) Model B $\mathrm{BC3}_{\mathrm{conf}}$ ($Wi=8, \varepsilon=10^{-3}, \bar{k}=0.05, \gamma_{\mathrm{tf}}=1$)")
axes[0, 0].grid(alpha=0.3)

# (b) B BC3_conf melt vs gamma_tf (beta=0.001, Wi=8, kbar=0.05)
gs = [max(d["gamma_tf"], 1e-4) for d in m["gamma_sweep"]]
oms_g = [d["omega_i"] for d in m["gamma_sweep"]]
axes[0, 1].axhline(0.0, color="k", lw=0.8, ls="--")
axes[0, 1].axvline(1.0, color="#1f77b4", lw=1.0, ls=":", label=r"Physical $\gamma_{\mathrm{tf}}=1$")
axes[0, 1].axvline(8.0, color="#9467bd", lw=1.0, ls="-.", label=r"BPK SM $\gamma_{\mathrm{BPK}}=1$ ($\gamma_{\mathrm{tf}}=Wi=8$)")
axes[0, 1].semilogx(gs, oms_g, "s-", color="#d62728", lw=1.8, ms=5, label=r"Model B ($\beta=10^{-3}$)")
axes[0, 1].set_xlabel(r"Coupling $\gamma_{\mathrm{tf}}$ (0 plotted at $10^{-4}$)")
axes[0, 1].set_ylabel(r"Growth rate $\omega_i$")
axes[0, 1].set_title(r"(b) Continuation of $\mathrm{BC3}_{\mathrm{conf}}$ melt mode to $\gamma_{\mathrm{tf}}=0$")
axes[0, 1].legend(loc="lower left", fontsize=8)
axes[0, 1].grid(alpha=0.3)

# (c) beta=1.0 BC1 (Model B & C1) vs Wi at kbar=0.1
b1 = DATA["bc1_dir_beta1"]
for mod, col, mk in [("B", "#1f77b4", "o"), ("C1", "#2ca02c", "s")]:
    ws = [d["Wi"] for d in b1["Wi_sweep_kb01"][mod]]
    ow = [d["omega_i"] for d in b1["Wi_sweep_kb01"][mod]]
    axes[1, 0].semilogx(ws, ow, f"{mk}-", color=col, lw=1.8, ms=4.5, label=f"Model {mod}")
axes[1, 0].axhline(0.0, color="k", lw=0.8, ls="--")
axes[1, 0].set_xlabel(r"Weissenberg number $Wi$")
axes[1, 0].set_ylabel(r"Rescaled growth rate $\omega_i = \bar{k} c_{1i}$")
axes[1, 0].set_title(r"(c) $\beta=1$ BC1 instability vs $Wi$ ($\varepsilon\to 0, \bar{k}=0.1, \gamma_{\mathrm{tf}}=1$)")
axes[1, 0].legend(loc="upper right")
axes[1, 0].grid(alpha=0.3)

# (d) beta=1.0 BC1 vs kbar (Wi=100, Model B)
kbs = [d["kbar"] for d in b1["kbar_sweep_Wi100_B"]]
okb = [d["omega_i"] for d in b1["kbar_sweep_Wi100_B"]]
axes[1, 1].axhline(0.0, color="k", lw=0.8, ls="--")
axes[1, 1].semilogx(kbs, okb, "o-", color="#ff7f0e", lw=1.8, ms=5, label=r"Model B, $\beta=1, Wi=100$")
kb_ref = np.geomspace(1e-3, 1e-1, 40)
axes[1, 1].semilogx(kb_ref, 8.5e-3 * kb_ref**(1/3), "k--", lw=1.1, label=r"$8.5\times 10^{-3}\,\bar{k}^{1/3}$")
axes[1, 1].set_xlabel(r"Rescaled wavenumber $\bar{k} = \varepsilon^{1/2} k$")
axes[1, 1].set_ylabel(r"Rescaled growth rate $\omega_i = \bar{k} c_{1i}$")
axes[1, 1].set_title(r"(d) $\beta=1$ BC1 instability vs $\bar{k}$ ($\varepsilon\to 0, Wi=100, \gamma_{\mathrm{tf}}=1$)")
axes[1, 1].legend(loc="lower left")
axes[1, 1].grid(alpha=0.3)

fig.tight_layout()
fig.savefig(HERE / "fig_melt_and_bc1.png", bbox_inches="tight")
plt.close(fig)
print("Saved fig_bc_and_ablation.png and fig_melt_and_bc1.png")
