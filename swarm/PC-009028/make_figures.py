"""
Generate publication-quality summary figures for PC-009028 directly from
the saved JSON outputs in submission/PC-009028/results/.
"""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(BASE_DIR, "results")
DATA_PATH = os.path.join(BASE_DIR, "data", "ixpe_benchmarks.json")

with open(DATA_PATH) as f:
    ixpe = json.load(f)
with open(os.path.join(RES_DIR, "exp0_verification.json")) as f:
    exp0 = json.load(f)
with open(os.path.join(RES_DIR, "exp1_magnetospheric_bounds.json")) as f:
    exp1 = json.load(f)
with open(os.path.join(RES_DIR, "exp2_atmosphere_finetuning.json")) as f:
    exp2 = json.load(f)
with open(os.path.join(RES_DIR, "exp3_coupled_budget.json")) as f:
    exp3 = json.load(f)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
})

# =========================================================================
# FIGURE 1: Geometric Dichotomy of Magnetospheric Birefringence (Stage 2)
# =========================================================================
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))

# Left: PD vs magnetic viewing angle psi across Mdot (from exp1 psi_Mdot_map, E_inf=5.0 keV)
ax = axes[0]
colors = {0.0: "#1f77b4", 1e16: "#2ca02c", 1e17: "#ff7f0e", 3e17: "#d62728"}
labels = {0.0: r"$\dot{M}=0$ (QED QT only)", 1e16: r"$\dot{M}=10^{16}\ {\rm g\,s^{-1}}$",
          1e17: r"$\dot{M}=10^{17}\ {\rm g\,s^{-1}}$", 3e17: r"$\dot{M}=3\times10^{17}\ {\rm g\,s^{-1}}$"}
for md in [0.0, 1e16, 1e17, 3e17]:
    rows = [r for r in exp1["psi_Mdot_map"] if r["Mdot"] == md]
    psi = [r["psi_deg"] for r in rows]
    pd5 = [r["PD_E5.0_pct"] for r in rows]
    ax.plot(psi, pd5, "-o", lw=2.0, ms=4.5, color=colors[md], label=labels[md])

# Shade Her X-1, Cen X-3, and Polar XRP viewing-angle ranges
ax.axvspan(10, 40, color="#9467bd", alpha=0.10, label=r"Polar XRP ($\psi\in[10^\circ,40^\circ]$)")
ax.axvspan(53.2, 87.2, color="#17becf", alpha=0.13, label=r"Cen X-3 ($\psi\in[53^\circ,87^\circ]$)")
ax.axvspan(72.9, 90.0, color="#e377c2", alpha=0.18, label=r"Her X-1 ($\psi\in[73^\circ,97^\circ]$)")
ax.axhspan(5, 15, color="gray", alpha=0.22, label="IXPE observed (5-15%)")
ax.set_xlabel(r"Magnetic viewing angle $\psi$ (deg)")
ax.set_ylabel("Linear PD at $E_\\infty=5$ keV (%)")
ax.set_title("(a) Magnetospheric Depolarization vs. Viewing Angle\n(100% X-mode seed, $B_p=3.5\\times10^{12}$ G, $\\theta_{\\max}=0.1$ rad)")
ax.set_xlim(5, 90)
ax.set_ylim(0, 95)
ax.grid(True, ls=":", alpha=0.5)
ax.legend(loc="upper left", ncol=1, framealpha=0.92, fontsize=7.8)

# Right: Energy dependence across 2.5 - 7.0 keV for Her X-1, Cen X-3, Polar XRP (top-hat vs triangular vs IXPE)
ax = axes[1]
E_b = exp1["E_bands_inf_keV"]
for sname, col, mk in [("Her_X_1", "#d62728", "s"), ("Cen_X_3", "#1f77b4", "o"), ("Polar_XRP", "#9467bd", "^")]:
    d = exp1["sources"][sname]
    y_th = d["footprints_100pct_seed"]["cap_0.10_2poles"]["PD_phase_avg_by_E_pct"]
    y_tr = d["footprints_100pct_seed_triangular"]["cap_0.10_2poles"]["PD_phase_avg_by_E_pct"]
    lbl_base = sname.replace("_", " ")
    ax.plot(E_b, y_th, f"-{mk}", lw=2.0, color=col, label=f"{lbl_base} (top-hat, 100% seed)")
    ax.plot(E_b, y_tr, f"--{mk}", lw=1.6, color=col, alpha=0.75, label=f"{lbl_base} (triangular, 100% seed)")

# Overlay IXPE Cen X-3 energy-resolved data & Her X-1 Main-on band
cen_E = [r["E_mid"] for r in ixpe["Cen_X_3"]["energy_resolved_bright"]]
cen_PD = [r["PD_pct"] for r in ixpe["Cen_X_3"]["energy_resolved_bright"]]
cen_err = [r["PD_err"] for r in ixpe["Cen_X_3"]["energy_resolved_bright"]]
ax.errorbar(cen_E, cen_PD, yerr=cen_err, fmt="D", color="black", ms=5.5, capsize=3, label="IXPE Cen X-3 Bright (2209.02447)")
ax.axhspan(8.0, 10.7, color="#d62728", alpha=0.14, label="IXPE Her X-1 Main-on (8.6-10.1%)")
ax.set_xlabel(r"Observed photon energy $E_\infty$ (keV)")
ax.set_ylabel("Phase-averaged 2-pole Linear PD (%)")
ax.set_title("(b) Magnetospheric-Only PD(E) vs. IXPE Observations\n(Fails by 5x-12x for Equatorial Her X-1 & Cen X-3)")
ax.set_xlim(2.0, 7.6)
ax.set_ylim(0, 96)
ax.grid(True, ls=":", alpha=0.5)
ax.legend(loc="center left", bbox_to_anchor=(0.01, 0.36), fontsize=7.0, framealpha=0.92, ncol=1)

plt.tight_layout()
plt.savefig(os.path.join(RES_DIR, "fig1_mag_dichotomy.png"), bbox_inches="tight")
plt.close()

# =========================================================================
# FIGURE 2: Overheated Atmosphere Vacuum-Resonance Energy Flip (Stage 1)
# =========================================================================
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
E_g = exp2["E_inf_grid_keV"]

# Left: Signed PD(E) across y_tr at T_hot = 15 keV (showing mandatory 90 deg PA flip in 2-8 keV!)
ax = axes[0]
y_pick = [0.5, 1.0, 2.0, 4.5, 12.0]
cols2 = ["#1f77b4", "#2ca02c", "#ff7f0e", "#d62728", "#9467bd"]
for yt, col in zip(y_pick, cols2):
    row = [r for r in exp2["single_zone_scan_HerX1"] if r["T_hot_keV"] == 15.0 and r["y_tr"] == yt][0]
    ax.plot(E_g, row["PD_signed_by_E_pct"], "-o", lw=2.0, ms=4.5, color=col,
            label=rf"$y_{{\rm tr}}={yt:g}\ {{\rm g\,cm^{{-2}}}}$ (avg {row['PD_band_avg_signed_pct']:+.1f}%)")
ax.axhline(0.0, color="black", lw=1.2, ls="--")
ax.axhspan(5, 15, color="gray", alpha=0.18, label="IXPE |PD| band (5-15%, O-mode)")
ax.axhspan(-15, -5, color="gray", alpha=0.10)
ax.text(2.15, 49.5, "O-mode (Q > 0)", fontsize=8.8, fontweight="bold", color="#333333")
ax.text(5.15, -47.0, "X-mode (Q < 0): 90 deg PA flip!", fontsize=8.8, fontweight="bold", color="#8b0000")
ax.set_xlabel(r"Observed photon energy $E_\infty$ (keV)")
ax.set_ylabel("Signed Polar-Cap Linear PD = Q/I (%)")
ax.set_title("(a) Single-Zone Overheated Cap ($B_p=4\\times10^{12}$ G, $T_{\\rm hot}=15$ keV)\n(Mandatory 90 deg PA Flip Whenever Band-Avg |PD| <= 20%)")
ax.set_xlim(1.9, 8.2)
ax.set_ylim(-52, 57)
ax.grid(True, ls=":", alpha=0.5)
ax.legend(loc="lower left", fontsize=7.6, framealpha=0.92)

# Right: Lateral inhomogeneity (sigma_lny = 0..1.5) fails to eliminate the 90 deg flip!
ax = axes[1]
sigs = [0.0, 0.5, 1.0, 1.5]
cols_s = ["#1f77b4", "#2ca02c", "#ff7f0e", "#d62728"]
for sg, col in zip(sigs, cols_s):
    row = [r for r in exp2["inhomogeneous_scan_HerX1"] if r["sigma_lny"] == sg and r["y_tr_med"] == 3.5][0]
    ax.plot(E_g, row["PD_signed_by_E_pct"], "-s", lw=2.0, ms=4.5, color=col,
            label=rf"$\sigma_{{\ln y}}={sg:.1f}$ ($y_{{\rm med}}=3.5$, avg {row['PD_band_avg_signed_pct']:+.1f}%)")
# Also plot low-T_hot = 4.0 keV, y_tr = 7.0 from exp3
row_low = [r for r in exp3["low_Thot_stage1_check"] if r["T_hot_keV"] == 4.0 and r["y_tr"] == 7.0][0]
ax.plot(E_g, row_low["PD_by_E_pct"], "--^", lw=1.8, ms=4.5, color="#8c564b",
        label=rf"Low $T_{{\rm hot}}=4$ keV, $y_{{\rm tr}}=7$ (avg {row_low['PD_avg_pct']:+.1f}%)")
ax.axhline(0.0, color="black", lw=1.2, ls="--")
ax.axhspan(5, 15, color="gray", alpha=0.18)
ax.axhspan(-15, -5, color="gray", alpha=0.10)
ax.set_xlabel(r"Observed photon energy $E_\infty$ (keV)")
ax.set_ylabel("Signed Polar-Cap Linear PD = Q/I (%)")
ax.set_title("(b) Lateral Inhomogeneity & Low-$T_{\\rm hot}$ Check\n(0/69 Hydrostatic Models Pass Her X-1 Flat-PA + Flat-PD Test)")
ax.set_xlim(1.9, 8.2)
ax.set_ylim(-50, 45)
ax.grid(True, ls=":", alpha=0.5)
ax.legend(loc="lower left", fontsize=7.6, framealpha=0.92)

plt.tight_layout()
plt.savefig(os.path.join(RES_DIR, "fig2_atm_finetuning.png"), bbox_inches="tight")
plt.close()

# =========================================================================
# FIGURE 3: Stage-by-Stage Depolarization Budget & IXPE Comparison (Exp 3)
# =========================================================================
fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.6))

# Left: Stage-by-stage broadband 2-8 keV PD ladder for Her X-1, Cen X-3, Polar XRP
ax = axes[0]
stages = ["L0_std_1pole", "L1_overheat_1pole", "L2_plus_2pole", "L3_plus_QED", "L4_plus_stream", "L5_plus_wind"]
stage_lbls = ["L0\nStd Atm", "L1\nOverheat", "L2\n+2nd Pole", "L3\n+QED QT", "L4\n+Stream", "L5\n+Wind"]
x_pos = np.arange(len(stages))
w_bar = 0.25

her_vals = [exp3["Her_X_1_MainOn_overheat"]["ladder"][s]["PD_2_8_pct"] for s in stages]
cen_vals = [exp3["Cen_X_3_Bright_overheat"]["ladder"][s]["PD_2_8_pct"] for s in stages]
pol_vals = [exp3["Polar_Subcritical_XRP"]["ladder"][s]["PD_2_8_pct"] for s in stages]

ax.bar(x_pos - w_bar, her_vals, width=w_bar, color="#d62728", alpha=0.85, label="Her X-1 Main-on (equatorial)")
ax.bar(x_pos,         cen_vals, width=w_bar, color="#1f77b4", alpha=0.85, label="Cen X-3 Bright (equatorial)")
ax.bar(x_pos + w_bar, pol_vals, width=w_bar, color="#9467bd", alpha=0.85, label="Polar XRP ($\\psi\\in[10^\\circ,40^\\circ]$)")
ax.axhspan(5, 15, color="gray", alpha=0.22, label="IXPE 2-8 keV range (5-15%)")
ax.set_xticks(x_pos)
ax.set_xticklabels(stage_lbls, fontsize=8.5)
ax.set_ylabel("Broadband 2-8 keV Linear PD (%)")
ax.set_title("(a) Stage-by-Stage Depolarization Ladder\n(L0 -> L5 Broadband PD; Overheat Fails Energy-Resolved PA)")
ax.set_ylim(0, 65)
ax.grid(True, axis="y", ls=":", alpha=0.5)
ax.legend(loc="upper right", fontsize=8.0, framealpha=0.92)

# Right: Energy-resolved PD(E) comparing coupled Compton-cap+Mag+Wind vs Overheat-cap+Mag+Wind vs IXPE
ax = axes[1]
cen_obs_E = [r["E_mid"] for r in ixpe["Cen_X_3"]["energy_resolved_bright"]]
cen_obs_PD = [r["PD_pct"] for r in ixpe["Cen_X_3"]["energy_resolved_bright"]]
cen_obs_err = [r["PD_err"] for r in ixpe["Cen_X_3"]["energy_resolved_bright"]]

fc = exp3["coupled_moderate_cap_benchmarks"]
ax.errorbar(cen_obs_E, cen_obs_PD, yerr=cen_obs_err, fmt="D", color="black", ms=6, capsize=3, zorder=5,
            label="IXPE Cen X-3 Bright (2209.02447)")
ax.plot(E_b, fc["CenX3_X14_Wind"]["PD_L5_by_E_pct"], "-o", lw=2.2, color="#1f77b4",
        label=f"Cen X-3: Compton cap (-14%) + Mag + Wind ({fc['CenX3_X14_Wind']['PD_L5_with_wind_2_8_pct']:.1f}%)")
ax.plot(E_b, exp3["Cen_X_3_Bright_overheat"]["ladder"]["L5_plus_wind"]["PD_by_E_pct"], "--o", lw=1.6, color="#1f77b4", alpha=0.65,
        label="Cen X-3: Overheat cap + Mag + Wind (flip at 5 keV!)")
ax.plot(E_b, fc["HerX1_MainOn_O12_Wind"]["PD_L5_by_E_pct"], "-s", lw=2.2, color="#d62728",
        label=f"Her X-1 Main-on: Compton cap (+12%) + Mag + Wind ({fc['HerX1_MainOn_O12_Wind']['PD_L5_with_wind_2_8_pct']:.1f}%)")
ax.plot(E_b, fc["HerX1_ShortOn_O12_Wind"]["PD_L5_by_E_pct"], "-.^", lw=1.8, color="#ff7f0e",
        label=f"Her X-1 Short-on ($T_{{\\rm dir}}=0.25$): +Wind ({fc['HerX1_ShortOn_O12_Wind']['PD_L5_with_wind_2_8_pct']:.1f}%)")
ax.axhspan(8.0, 10.7, color="#d62728", alpha=0.12, label="IXPE Her X-1 Main-on (8.6-10.1%)")
ax.set_xlabel(r"Observed photon energy $E_\infty$ (keV)")
ax.set_ylabel("Energy-Resolved Linear PD (%)")
ax.set_title("(b) Energy-Resolved PD(E): Coupled 3-Stage Models vs. IXPE\n(Moderate-PD Cap + Mag + Wind Matches Both Magnitude & Slope)")
ax.set_xlim(2.0, 7.6)
ax.set_ylim(0, 22)
ax.grid(True, ls=":", alpha=0.5)
ax.legend(loc="upper right", fontsize=7.3, framealpha=0.92)

plt.tight_layout()
plt.savefig(os.path.join(RES_DIR, "fig3_coupled_budget.png"), bbox_inches="tight")
plt.close()

print("Saved all 3 figures to", RES_DIR)
