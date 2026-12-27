#!/usr/bin/env python3
"""Generate publication-quality figures for PC-015336 from pc015336_results.json."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, "pc015336_results.json")) as f:
    res = json.load(f)

p = res["scans"]["w1_rho1_dTf4"]
mu = np.array(p["mu"])

plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 150})

# Figure 1: Model Ia (isotropic tau0 scan) + Equilibrium baseline (exact 32c + dH3SUB note)
fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))

ax = axes[0]
ax.axhline(0, color="k", lw=0.8, ls=":")
ax.plot(mu, p["eq_w4"], "k-", lw=2.2, label="Eq (exact Eq. 32c)")
ax.plot(mu, p["eq_w4_dh3sub"], "k--", lw=1.2, alpha=0.65, label=r"Eq (Fig. 8 $\Delta H_3$-sub diag.)")
for k, col in [("tau0_0.05", "#2ca02c"), ("tau0_0.2", "#1f77b4"), ("tau0_0.5", "#d62728"), ("tau0_1.0", "#9467bd"), ("tau0_2.0", "#ff7f0e")]:
    ax.plot(mu, p["model_Ia_iso"][k]["w4"], color=col, lw=1.7, label=rf"Ia $\tau_0={k.split('_')[1]}$ fm")
ax.set_xlabel(r"$\mu_B$ (MeV)")
ax.set_ylabel(r"$\widehat{\Delta}\omega_{4p}$")
ax.set_title(r"Model Ia (2D coupled, $z=3$, HRG isentrope)")
ax.set_ylim(-5, 240)
ax.legend(fontsize=7.5, loc="upper left")

ax = axes[1]
ax.axhline(0, color="k", lw=0.8, ls=":")
ax.plot(mu, p["eq_w4"], "k-", lw=2.2, label="Eq (exact Eq. 32c)")
for k, col in [("tau0_0.05", "#2ca02c"), ("tau0_0.2", "#1f77b4"), ("tau0_0.5", "#d62728"), ("tau0_1.0", "#9467bd"), ("tau0_2.0", "#ff7f0e")]:
    ax.plot(mu, p["model_Ia_iso"][k]["w4"], color=col, lw=1.7, label=rf"Ia $\tau_0={k.split('_')[1]}$ fm")
ax.set_xlim(420, 620)
ax.set_ylim(-3.5, 2.0)
ax.set_xlabel(r"$\mu_B$ (MeV)")
ax.set_ylabel(r"$\widehat{\Delta}\omega_{4p}$")
ax.set_title("Zoom: Negative Dip Survival & Shift")
ax.legend(fontsize=7.5, loc="lower left")

ax = axes[2]
ax.axhline(0, color="k", lw=0.8, ls=":")
ax.plot(mu, p["eq_w4"], "k-", lw=2.2, label="Eq (exact Eq. 32c)")
ax.plot(mu, p["model_Ia_iso"]["tau0_0.5"]["w4"], color="#d62728", lw=1.8, label=r"Ia iso ($\tau_0=0.5, z=3$)")
ax.plot(mu, p["model_Ib_hydro_mp"]["tau0_0.5_tp0.2"]["w4"], color="#1f77b4", lw=1.8, ls="-", label=r"Ib $m/p$ ($\tau_0=0.5, \tau_p=0.2$)")
ax.plot(mu, p["model_Ia_cmu"]["tau0_0.5_z3"]["w4"], color="#ff7f0e", lw=1.7, ls="--", label=r"Ia const-$\mu$ ($\tau_0=0.5, z=3$)")
ax.plot(mu, p["model_Ib_hydro_mp"]["tau0_1.0_tp0.2"]["w4"], color="#9467bd", lw=1.6, ls="-.", label=r"Ib $m/p$ ($\tau_0=1.0, \tau_p=0.2$)")
ax.set_xlim(440, 640)
ax.set_ylim(-15, 240)
ax.set_xlabel(r"$\mu_B$ (MeV)")
ax.set_ylabel(r"$\widehat{\Delta}\omega_{4p}$")
ax.set_title(r"Model Ia vs Ib ($m=s/n, p$) vs const-$\mu$")
ax.legend(fontsize=7.5, loc="upper left")

fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig1_model_I_w4p.png"))
plt.close(fig)

# Figure 2: Model II (1+1D conserved Model H vs Model A)
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
ax = axes[0]
ax.axhline(0, color="k", lw=0.8, ls=":")
ax.plot(mu, p["eq_w4"], "k-", lw=2.2, label="Eq (exact Eq. 32c)")
for k, lbl, col, ls in [
    ("H_D0.5_de1", r"Model H $D_0=0.5$ fm", "#2ca02c", "-"),
    ("H_D1.0_de1", r"Model H $D_0=1.0$ fm", "#1f77b4", "-"),
    ("H_D2.0_de1", r"Model H $D_0=2.0$ fm", "#d62728", "-"),
    ("H_D4.0_de1", r"Model H $D_0=4.0$ fm", "#9467bd", "-"),
    ("A_D1.0_de1", r"Model A $D_0=1.0$ fm (no cons.)", "#ff7f0e", "--"),
]:
    if k in p["model_II_conserved"]:
        ax.plot(mu, p["model_II_conserved"][k]["w4"], color=col, ls=ls, lw=1.8, label=lbl)
ax.set_xlabel(r"$\mu_B$ (MeV)")
ax.set_ylabel(r"$\widehat{\Delta}\omega_{4p}$")
ax.set_title(r"Model II: 1+1D Conserved Model H ($\Delta\eta=1.0$)")
ax.legend(fontsize=8)

ax = axes[1]
ax.axhline(0, color="k", lw=0.8, ls=":")
ax.plot(mu, p["eq_w4"], "k-", lw=2.2, label="Eq (exact Eq. 32c)")
for k, lbl, col, ls in [
    ("H_D1.0_de0.5", r"$\Delta\eta=0.5$ ($D_0=1$)", "#1f77b4", "--"),
    ("H_D1.0_de1", r"$\Delta\eta=1.0$ ($D_0=1$)", "#d62728", "-"),
    ("H_D1.0_de2.0", r"$\Delta\eta=2.0$ ($D_0=1$)", "#2ca02c", "-."),
    ("H_cmu_D1.0_de1", r"const-$\mu$, $\Delta\eta=1.0$", "#9467bd", ":"),
]:
    if k in p["model_II_conserved"]:
        ax.plot(mu, p["model_II_conserved"][k]["w4"], color=col, ls=ls, lw=1.8, label=lbl)
ax.set_xlabel(r"$\mu_B$ (MeV)")
ax.set_ylabel(r"$\widehat{\Delta}\omega_{4p}$")
ax.set_title(r"Acceptance Window $\Delta\eta$ & Trajectory Sensitivity")
ax.legend(fontsize=8)

fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig2_model_II_conserved.png"))
plt.close(fig)

# Figure 3: Mapping sensitivity (w, rho, dTf) incl. dip resurrection at dTf=6 & w=20,rho=2
tags = [("w1_rho0.5_dTf4", r"$w=1,\rho=0.5,\Delta T=4$"),
        ("w5_rho0.5_dTf4", r"$w=5,\rho=0.5,\Delta T=4$"),
        ("w20_rho0.5_dTf4", r"$w=20,\rho=0.5,\Delta T=4$ (full iso)"),
        ("w1_rho1_dTf6", r"$w=1,\rho=1,\Delta T=6$"),
        ("w20_rho2_dTf4", r"$w=20,\rho=2,\Delta T=4$ (no-dip ctrl)"),
        ("w5_rho1_dTf4", r"$w=5,\rho=1,\Delta T=4$")]
fig, axes = plt.subplots(2, 3, figsize=(15, 8.2))
for ax, (tag, ttl) in zip(axes.flat, tags):
    s = res["scans"][tag]
    mt = np.array(s["mu"])
    ax.axhline(0, color="k", lw=0.7, ls=":")
    ax.plot(mt, s["eq_w4"], "k-", lw=2.0, label="Eq (32c)")
    ax.plot(mt, s["Ia_w4"], "#d62728", lw=1.7, label=r"Ia ($\tau_0=0.5$)")
    ax.plot(mt, s["Ib_w4"], "#1f77b4", lw=1.6, ls="--", label=r"Ib ($m/p$)")
    ax.plot(mt, s["II_w4"], "#2ca02c", lw=1.6, ls="-.", label=r"II ($H, D_0=1$)")
    ax.set_title(ttl)
    ax.set_xlabel(r"$\mu_B$ (MeV)")
    ax.set_ylabel(r"$\widehat{\Delta}\omega_{4p}$")
    ax.legend(fontsize=7)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig3_mapping_sensitivity.png"))
plt.close(fig)

# Figure 4: Exact 1D Fokker-Planck PDE vs tree-level ODEs & lower-order w2p, w3p
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
ax = axes[0]
ax.plot(mu, p["eq_w2"], "k-", lw=2.0, label=r"$\widehat{\Delta}\omega_{2p}$ Eq")
ax.plot(mu, p["model_Ia_iso"]["tau0_0.5"]["w2"], "#d62728", lw=1.8, label=r"$\widehat{\Delta}\omega_{2p}$ Ia ($\tau_0=0.5$)")
ax.plot(mu, p["model_II_conserved"]["H_D1.0_de1"]["w2"], "#1f77b4", lw=1.8, ls="--", label=r"$\widehat{\Delta}\omega_{2p}$ II (H, $D_0=1$)")
ax.set_xlabel(r"$\mu_B$ (MeV)"); ax.set_ylabel(r"$\widehat{\Delta}\omega_{2p}$")
ax.set_title(r"2nd Factorial Cumulant ($w=1,\rho=1,\Delta T=4$)")
ax.legend(fontsize=8)

ax = axes[1]
ax.axhline(0, color="k", lw=0.7, ls=":")
ax.plot(mu, p["eq_w3"], "k-", lw=2.0, label=r"$\widehat{\Delta}\omega_{3p}$ Eq")
ax.plot(mu, p["model_Ia_iso"]["tau0_0.5"]["w3"], "#d62728", lw=1.8, label=r"$\widehat{\Delta}\omega_{3p}$ Ia ($\tau_0=0.5$)")
ax.plot(mu, p["model_II_conserved"]["H_D1.0_de1"]["w3"], "#1f77b4", lw=1.8, ls="--", label=r"$\widehat{\Delta}\omega_{3p}$ II (H, $D_0=1$)")
ax.set_xlabel(r"$\mu_B$ (MeV)"); ax.set_ylabel(r"$\widehat{\Delta}\omega_{3p}$")
ax.set_title(r"3rd Factorial Cumulant ($w=1,\rho=1,\Delta T=4$)")
ax.legend(fontsize=8)

fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig4_w2p_w3p.png"))
plt.close(fig)

# Figure 5: Projection & Exact 2D Coupled Conserved Model H Sensitivity Check (Sec. 5.4)
if "extended_diagnostics" in res:
    ext = res["extended_diagnostics"]
    cmp_rows = ext["projection_2d_comparison_D1"]
    mc = np.array([r["mu"] for r in cmp_rows])
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.4))

    ax = axes[0]
    ax.axhline(0, color="k", lw=0.8, ls=":")
    ax.plot(mc, [r["eq"] for r in cmp_rows], "k-", lw=2.2, label="Eq (exact Eq. 32c)")
    ax.plot(mc, [r["v_dual"] for r in cmp_rows], "#1f77b4", lw=1.9, marker="o", ms=3.5, label=r"Model II single-mode $u_{\rm crit}$ ($v_{\rm dual}$)")
    ax.plot(mc, [r["h_proj"] for r in cmp_rows], "#2ca02c", lw=1.9, ls="--", marker="s", ms=3.5, label=r"Model II pure Ising $h$-mode ($h_{\rm proj}$)")
    ax.plot(mc, [r["exact_2d_tot_loc"] for r in cmp_rows], "#d62728", lw=1.9, ls="-.", marker="^", ms=4.0, label=r"Exact 2D iso (HRG+sing)")
    if "model_II_2d_hydromp" in ext:
        m_mp = [r["mu"] for r in ext["model_II_2d_hydromp"]["scan"]]
        w4_mp = [r["w4"] for r in ext["model_II_2d_hydromp"]["scan"]]
        ax.plot(m_mp, w4_mp, "#ff7f0e", lw=1.9, ls="-", marker="v", ms=4.0, label=r"Exact 2D hydro $m/p$ ($\tau_p=0.2$)")
    ax.plot(mc, [r["exact_2d_sing"] for r in cmp_rows], "#9467bd", lw=1.4, ls=":", marker="d", ms=3.2, label=r"Exact 2D iso (sing only)")
    ax.set_xlabel(r"$\mu_B$ (MeV)")
    ax.set_ylabel(r"$\widehat{\Delta}\omega_{4p}$")
    ax.set_title(r"Projection & 2D Conserved Check ($D_0=1$ fm, $\Delta\eta=1$)")
    ax.set_ylim(-5, 30)
    ax.legend(fontsize=7.5, loc="upper left")

    ax = axes[1]
    ax.axhline(0, color="k", lw=0.8, ls=":")
    hp = ext["h_proj_D0_scan"]
    mh = np.array(hp["mu"])
    eq_h = [next(r["eq"] for r in cmp_rows if r["mu"] == m) for m in mh]
    ax.plot(mh, eq_h, "k-", lw=2.2, label="Eq (exact Eq. 32c)")
    for dkey, lbl, col in [
        ("D0_0.5", r"$h_{\rm proj}$, $D_0=0.5$ fm", "#2ca02c"),
        ("D0_1.0", r"$h_{\rm proj}$, $D_0=1.0$ fm", "#1f77b4"),
        ("D0_2.0", r"$h_{\rm proj}$, $D_0=2.0$ fm", "#d62728"),
        ("D0_4.0", r"$h_{\rm proj}$, $D_0=4.0$ fm", "#9467bd"),
    ]:
        ax.plot(mh, hp["by_D0"][dkey], color=col, lw=1.8, marker="o", ms=3.5, label=lbl)
    ax.set_xlabel(r"$\mu_B$ (MeV)")
    ax.set_ylabel(r"$\widehat{\Delta}\omega_{4p}$")
    ax.set_title(r"Pure Ising $h$-Mode Conserved Model H ($D_0$ scan)")
    ax.legend(fontsize=8, loc="upper left")

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig5_projection_2d_check.png"))
    plt.close(fig)
    print("Saved fig1-fig5 PNGs.")
else:
    print("Saved fig1-fig4 PNGs.")
