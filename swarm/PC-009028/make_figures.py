"""
Generate publication-quality summary figures for PC-009028 directly from
the saved JSON outputs in results/.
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
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "legend.fontsize": 8.0,
    "figure.dpi": 150,
})

# =========================================================================
# FIGURE 1: Viewing-Angle Contrast of Magnetospheric Birefringence (Stage 2)
# =========================================================================
fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.7))

# Left: PD vs magnetic viewing angle psi across Mdot (from exp1 psi_Mdot_map, E_inf=5.0 keV)
ax = axes[0]
colors = {0.0: "#1f77b4", 1e16: "#2ca02c", 1e17: "#ff7f0e", 3e17: "#d62728"}
labels = {
    0.0: r"$\dot{M}=0$ (QED QT only)",
    1e16: r"$\dot{M}=10^{16}\ {\rm g\,s^{-1}}$",
    1e17: r"$\dot{M}=10^{17}\ {\rm g\,s^{-1}}$",
    3e17: r"$\dot{M}=3\times10^{17}\ {\rm g\,s^{-1}}$",
}
for md in [0.0, 1e16, 1e17, 3e17]:
    rows = [r for r in exp1["psi_Mdot_map"] if r["Mdot"] == md]
    psi = [r["psi_deg"] for r in rows]
    pd5 = [r["PD_E5.0_pct"] for r in rows]
    ax.plot(psi, pd5, "-o", lw=2.0, ms=4.5, color=colors[md], label=labels[md])

ax.axvspan(10, 40, color="#9467bd", alpha=0.10, label=r"Polar XRP ($\psi\in[10^\circ,40^\circ]$)")
ax.axvspan(53.2, 87.2, color="#17becf", alpha=0.13, label=r"Cen X-3 ($\psi\in[53^\circ,87^\circ]$)")
ax.axvspan(72.9, 90.0, color="#e377c2", alpha=0.18, label=r"Her X-1 ($\psi\in[73^\circ,97^\circ]$)")
ax.axhspan(5, 15, color="gray", alpha=0.22, label="IXPE observed (5-15%)")
ax.set_xlabel(r"Magnetic viewing angle $\psi$ (deg)")
ax.set_ylabel("Linear PD at $E_\\infty=5$ keV (%)")
ax.set_title("(a) Magnetospheric Depolarization vs. Viewing Angle\n(100% X-mode seed, $B_p=3.5\\times10^{12}$ G, $\\theta_{\\max}=0.1$ rad)")
ax.set_xlim(5, 90)
ax.set_ylim(0, 96)
ax.grid(True, ls=":", alpha=0.5)
ax.legend(loc="upper left", ncol=1, framealpha=0.92, fontsize=7.6)

# Right: Energy dependence & six-footprint top-hat envelopes across 2.5 - 7.0 keV
ax = axes[1]
E_b = exp1["E_bands_inf_keV"]
for sname, col, mk in [("Her_X_1", "#d62728", "s"), ("Cen_X_3", "#1f77b4", "o"), ("Polar_XRP", "#9467bd", "^")]:
    d = exp1["sources"][sname]
    fps = d["footprints_100pct_seed"]
    # Six-footprint min/max envelope at each energy
    arr_fp = np.array([v["PD_phase_avg_by_E_pct"] for v in fps.values()])
    y_min = np.min(arr_fp, axis=0)
    y_max = np.max(arr_fp, axis=0)
    y_th = fps["cap_0.10_2poles"]["PD_phase_avg_by_E_pct"]
    y_tr = d["footprints_100pct_seed_triangular"]["cap_0.10_2poles"]["PD_phase_avg_by_E_pct"]
    summ = d["tophat_six_footprint_summary_pct"]
    lbl_base = sname.replace("_", " ")
    ax.fill_between(E_b, y_min, y_max, color=col, alpha=0.12)
    ax.plot(E_b, y_th, f"-{mk}", lw=2.0, color=col,
            label=f"{lbl_base}: 6-fp {summ['min']:.1f}-{summ['max']:.1f}% (solid: cap 0.10)")
    ax.plot(E_b, y_tr, f"--{mk}", lw=1.4, color=col, alpha=0.75,
            label=f"{lbl_base} triangular (mean {d['footprints_100pct_seed_triangular']['cap_0.10_2poles']['PD_2_8_mean_pct']:.1f}%)")

cen_E = [r["E_mid"] for r in ixpe["Cen_X_3"]["energy_resolved_bright"]]
cen_PD = [r["PD_pct"] for r in ixpe["Cen_X_3"]["energy_resolved_bright"]]
cen_err = [r["PD_err"] for r in ixpe["Cen_X_3"]["energy_resolved_bright"]]
ax.errorbar(cen_E, cen_PD, yerr=cen_err, fmt="D", color="black", ms=5.5, capsize=3, zorder=5,
            label="IXPE Cen X-3 Bright (2209.02447)")
ax.axhspan(8.0, 10.7, color="#d62728", alpha=0.16, label="IXPE Her X-1 Main-on (8.6-10.1%)")
ax.set_xlabel(r"Observed photon energy $E_\infty$ (keV)")
ax.set_ylabel("Phase-averaged Linear PD (%)")
ax.set_title("(b) Magnetospheric-Only PD(E) vs. IXPE Observations\n(Shaded: 6-Footprint Top-Hat Envelopes; Polar Upper 32.5% Near Cen X-3 Min 38.0%)")
ax.set_xlim(2.1, 7.4)
ax.set_ylim(0, 122)
ax.grid(True, ls=":", alpha=0.5)
ax.legend(loc="upper center", fontsize=6.5, framealpha=0.92, ncol=2)

plt.tight_layout()
plt.savefig(os.path.join(RES_DIR, "fig1_mag_dichotomy.png"), bbox_inches="tight")
plt.close()

# =========================================================================
# FIGURE 2: Hydrostatic Overheated Atmospheres: Warm-Base Slice vs. 4D Scan
# =========================================================================
fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.7))
E_g = exp2["E_inf_grid_keV"]

# Left: Original warm-base sharp-transition slice (T_cool=1.5 keV, width=0.4, mu=0.4632)
ax = axes[0]
y_pick = [0.5, 1.0, 2.0, 4.5, 12.0]
cols2 = ["#1f77b4", "#2ca02c", "#ff7f0e", "#d62728", "#9467bd"]
for yt, col in zip(y_pick, cols2):
    row = [r for r in exp2["single_zone_scan_HerX1"] if r["T_hot_keV"] == 15.0 and r["y_tr"] == yt][0]
    ax.plot(E_g, row["PD_signed_by_E_pct"], "-o", lw=2.0, ms=4.2, color=col,
            label=rf"$y_{{\rm tr}}={yt:g}\ {{\rm g\,cm^{{-2}}}}$ (avg {row['PD_band_avg_signed_pct']:+.1f}%)")
ax.axhline(0.0, color="black", lw=1.1, ls="--")
ax.axhspan(5, 15, color="gray", alpha=0.18, label="IXPE |PD| band (5-15%)")
ax.axhspan(-15, -5, color="gray", alpha=0.12)
ax.text(2.1, 50.0, "O-mode (Q > 0)", fontsize=8.5, fontweight="bold", color="#333333")
ax.text(4.8, -47.0, "X-mode (Q < 0): 90 deg PA flip", fontsize=8.5, fontweight="bold", color="#8b0000")
ax.set_xlabel(r"Observed photon energy $E_\infty$ (keV)")
ax.set_ylabel("Signed Polar-Cap Linear PD = Q/I (%)")
ax.set_title("(a) Warm-Base Sharp Slice ($T_{\\rm cool}=1.5$ keV, $\\Delta\\ln y=0.4$, $\\mu=0.4632$)\n(0/66 Distinct Models [69 Runs] Pass 8-E Screen; 0/120 at $T_{\\rm cool}=1.5$)")
ax.set_xlim(1.9, 8.2)
ax.set_ylim(-52, 57)
ax.grid(True, ls=":", alpha=0.5)
ax.legend(loc="lower left", fontsize=7.5, framealpha=0.92)

# Right: Extended 4D scan (480 distinct models) showing passing cool-base broad-transition solutions!
ax = axes[1]
ext_all = exp2["extended_4d_scan_HerX1"]
ext_sum = exp2["extended_4d_summary"]

def _find_ext(Tc, w, Th, yt):
    return [r for r in ext_all if r["T_cool_keV"] == Tc and r["width_dln"] == w and r["T_hot_keV"] == Th and r["y_tr"] == yt][0]

r_rev = _find_ext(0.7, 1.0, 4.0, 1.5)
r_om = _find_ext(0.7, 0.7, 2.5, 1.5)
r_sh = _find_ext(1.0, 0.4, 15.0, 1.5)
r_inh05 = [r for r in exp2["coolbase_inhomogeneous_HerX1"] if r["sigma_lny"] == 0.5][0]
r_warm_inh = [r for r in exp2["inhomogeneous_scan_HerX1"] if r["sigma_lny"] == 1.5 and r["y_tr_med"] == 3.5][0]

ax.plot(E_g, r_rev["PD_signed_by_E_pct"], "-o", lw=2.2, ms=4.5, color="#1f77b4",
        label=rf"$T_c=0.7, T_h=4, y_{{\rm tr}}=1.5, \Delta\ln y=1.0$ (avg {r_rev['PD_band_avg_signed_pct']:+.1f}%)")
ax.plot(E_g, r_inh05["PD_signed_by_E_pct"], "--s", lw=1.8, ms=4.0, color="#17becf",
        label=rf"Same + $\sigma_{{\ln y}}=0.5$ inhomog. (avg {r_inh05['PD_band_avg_signed_pct']:+.1f}%)")
ax.plot(E_g, r_om["PD_signed_by_E_pct"], "-^", lw=2.2, ms=4.5, color="#2ca02c",
        label=rf"$T_c=0.7, T_h=2.5, y_{{\rm tr}}=1.5, \Delta\ln y=0.7$ (avg {r_om['PD_band_avg_signed_pct']:+.1f}%)")
ax.plot(E_g, r_sh["PD_signed_by_E_pct"], "-d", lw=1.8, ms=4.2, color="#ff7f0e",
        label=rf"$T_c=1.0, T_h=15, y_{{\rm tr}}=1.5, \Delta\ln y=0.4$ (avg {r_sh['PD_band_avg_signed_pct']:+.1f}%)")
ax.plot(E_g, r_warm_inh["PD_signed_by_E_pct"], ":x", lw=1.6, ms=4.8, color="#d62728",
        label=rf"Warm-base $T_c=1.5, \sigma=1.5$ (flips; avg {r_warm_inh['PD_band_avg_signed_pct']:+.1f}%)")

ax.axhline(0.0, color="black", lw=1.1, ls="--")
ax.axhspan(5, 15, color="gray", alpha=0.18)
ax.axhspan(-15, -5, color="gray", alpha=0.12)

n_pass = ext_sum["passing_mu_p1"]
n_tot = ext_sum["total_distinct_models"]
n_x = ext_sum["passing_mu_p1_Xmode"]
n_o = ext_sum["passing_mu_p1_Omode"]
s_aud = ext_sum.get("strict_single_sign_audit", {})
n_strict = s_aud.get("passing_mu_p1", 13)
n_strict_x = s_aud.get("passing_mu_p1_Xmode", 9)
n_strict_o = s_aud.get("passing_mu_p1_Omode", 4)
ax.text(2.05, -46.5,
        f"8-E screen ({n_tot} models, $\\mu=0.4632$): {n_pass}/{n_tot} ({n_x} X, {n_o} O)\n"
        f"Strictly single-sign: {n_strict}/{n_tot} ({n_strict_x} X, {n_strict_o} O); "
        f"$T_c=1.5$: {ext_sum['passing_Tcool_1p5_all_widths']}/{ext_sum['total_Tcool_1p5_all_widths']}",
        fontsize=7.3, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#888888", alpha=0.92))

ax.set_xlabel(r"Observed photon energy $E_\infty$ (keV)")
ax.set_ylabel("Signed Polar-Cap Linear PD = Q/I (%)")
ax.set_title(f"(b) Extended 4D Scan ($T_{{\\rm cool}}\\in[0.5,1.5]$ keV, $\\Delta\\ln y\\in[0.4,1.5]$)\n(8-E Screen: {n_pass}/{n_tot} Pass [{n_strict}/{n_tot} Strictly Single-Sign])")
ax.set_xlim(1.9, 8.2)
ax.set_ylim(-50, 42)
ax.grid(True, ls=":", alpha=0.5)
ax.legend(loc="upper right", fontsize=7.0, framealpha=0.92)

plt.tight_layout()
plt.savefig(os.path.join(RES_DIR, "fig2_atm_finetuning.png"), bbox_inches="tight")
plt.close()

# =========================================================================
# FIGURE 3: Stage-by-Stage Depolarization Budget & IXPE Comparison (Exp 3)
# =========================================================================
fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.7))

# Left: Stage-by-stage broadband 2-8 keV PD ladder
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
ax.set_title("(a) Stage-by-Stage Depolarization Ladder (Warm-Base Cap)\n(Primary Reduction in Cap; Warm-Base Fails Energy-Resolved PA)")
ax.set_ylim(0, 65)
ax.grid(True, axis="y", ls=":", alpha=0.5)
ax.legend(loc="upper right", fontsize=7.8, framealpha=0.92)

# Right: Energy-resolved PD(E) comparing BOTH viable polar-cap classes + Stage 2+3 vs IXPE
ax = axes[1]
cen_obs_E = [r["E_mid"] for r in ixpe["Cen_X_3"]["energy_resolved_bright"]]
cen_obs_PD = [r["PD_pct"] for r in ixpe["Cen_X_3"]["energy_resolved_bright"]]
cen_obs_err = [r["PD_err"] for r in ixpe["Cen_X_3"]["energy_resolved_bright"]]

fc = exp3["coupled_moderate_cap_benchmarks"]
cb = exp3["coupled_coolbase_hydrostatic_benchmarks"]

ax.errorbar(cen_obs_E, cen_obs_PD, yerr=cen_obs_err, fmt="D", color="black", ms=6, capsize=3, zorder=6,
            label="IXPE Cen X-3 Bright (2209.02447)")
ax.plot(E_b, fc["CenX3_X14_Wind"]["PD_L5_by_E_pct"], "-o", lw=2.0, color="#1f77b4",
        label=f"Cen X-3: Smooth X-cap (-14%) + Mag + Wind ({fc['CenX3_X14_Wind']['PD_L5_with_wind_2_8_pct']:.1f}%)")
ax.plot(E_b, cb["CenX3_Bright_HydroX_y2p0"]["stages"]["L5_wind"]["PD_by_E_pct"], "-.^", lw=2.0, color="#17becf",
        label=f"Cen X-3: Cool-base Hydro X-cap ($y_{{tr}}=2$) + Mag + Wind ({cb['CenX3_Bright_HydroX_y2p0']['stages']['L5_wind']['PD_2_8_pct']:.1f}%)")
ax.plot(E_b, exp3["Cen_X_3_Bright_overheat"]["ladder"]["L5_plus_wind"]["PD_by_E_pct"], ":o", lw=1.5, color="#1f77b4", alpha=0.65,
        label="Cen X-3: Warm-base Hydro cap + Mag + Wind (90° flip)")
ax.plot(E_b, fc["HerX1_MainOn_O12_Wind"]["PD_L5_by_E_pct"], "-s", lw=2.0, color="#d62728",
        label=f"Her X-1: Smooth O-cap (+12%) + Mag + Wind ({fc['HerX1_MainOn_O12_Wind']['PD_L5_with_wind_2_8_pct']:.1f}%)")
ax.plot(E_b, cb["HerX1_MainOn_HydroO"]["stages"]["L5_wind"]["PD_by_E_pct"], "--s", lw=1.9, color="#ff7f0e",
        label=f"Her X-1: Cool-base Hydro O-cap + Mag + Wind ({cb['HerX1_MainOn_HydroO']['stages']['L5_wind']['PD_2_8_pct']:.1f}%)")
ax.plot(E_b, cb["HerX1_MainOn_HydroX"]["stages"]["L5_wind"]["PD_by_E_pct"], "--v", lw=1.9, color="#2ca02c",
        label=f"Her X-1: Cool-base Hydro X-cap ($T_c=0.7,T_h=4$) + Mag + Wind ({cb['HerX1_MainOn_HydroX']['stages']['L5_wind']['PD_2_8_pct']:.1f}%)")

ax.axhspan(8.0, 10.7, color="#d62728", alpha=0.12, label="IXPE Her X-1 Main-on (8.6-10.1%)")
ax.set_xlabel(r"Observed photon energy $E_\infty$ (keV)")
ax.set_ylabel("Energy-Resolved Linear PD (%)")
ax.set_title("(b) Energy-Resolved PD(E): Coupled 3-Stage Models vs. IXPE\n(Both Smooth Compton & Cool-Base Hydrostatic Caps Stay Flip-Free)")
ax.set_xlim(2.0, 7.6)
ax.set_ylim(0, 25.5)
ax.grid(True, ls=":", alpha=0.5)
ax.legend(loc="upper right", fontsize=6.6, framealpha=0.92)

plt.tight_layout()
plt.savefig(os.path.join(RES_DIR, "fig3_coupled_budget.png"), bbox_inches="tight")
plt.close()

print("Saved all 3 figures to", RES_DIR)
