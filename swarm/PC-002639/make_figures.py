"""
Generate compact 4-panel summary figure submission/PC-002639/fig_pc002639_summary.png
from the JSON outputs produced by two_hop_dw.py, nucleation_pathways.py,
crossover_phase_diagram.py, and check_kmc_ratio.py.
"""

import json
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

dig = json.load(open("submission/PC-002639/prx15_digitized.json"))
r2h = json.load(open("submission/PC-002639/results_two_hop.json"))
rnuc = json.load(open("submission/PC-002639/results_nucleation.json"))
rcr = json.load(open("submission/PC-002639/results_crossover.json"))
rkmc = json.load(open("submission/PC-002639/results_sos_kmc_ds1p6.json"))

plt.rcParams.update({
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9.5,
    "legend.fontsize": 7.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
})

fig, axes = plt.subplots(2, 2, figsize=(10.4, 8.0), dpi=150)

# ---------- Panel (a): Two-hop pole vs PRX mu=2 & double-hop crossover ----------
ax = axes[0, 0]
red = np.array(dig["dw_lgd_e_red_dots"])
blue = np.array(dig["dw_lgd_e_blue_dots"])
E_r, U_r = 1.0 / red[:, 0], red[:, 1]
E_b, U_b = 1.0 / blue[:, 0], blue[:, 1]
ax.plot(red[:, 0], U_r, "o", color="#d62728", ms=5, label=r"PRX 15 Fig. 6e (with $\Delta U_i'$)")
ax.plot(blue[:, 0], U_b, "s", color="#1f77b4", ms=4.5, label=r"PRX 15 Fig. 6e (no $\Delta U_i'$)")

invE_plot = np.linspace(1.8, 10.5, 400)
E_plot = 1.0 / invE_plot
# Fits from audit
A_b = r2h["audit_prx15"]["fig6e_blue_A_eVMVcm"]
p_mu2 = r2h["audit_prx15"]["fig6e_models"]["A/E^2"]["params"]["A"]
p_pole = r2h["audit_prx15"]["fig6e_models"]["A/(E-Eth)+C"]["params"]
ax.plot(invE_plot, A_b / E_plot, "--", color="#1f77b4", lw=1.2, label=rf"$A/\mathcal{{E}}$ (RMSE 0.5 meV)")
ax.plot(invE_plot, p_mu2 / E_plot**2, ":", color="#ff7f0e", lw=1.6, label=rf"PRX $A/\mathcal{{E}}^2$ (RMSE 54 meV)")
mask_p = E_plot > p_pole["Eth_MVcm"] + 0.018
ax.plot(invE_plot[mask_p], p_pole["A"] / (E_plot[mask_p] - p_pole["Eth_MVcm"]) + p_pole["C"],
        "-", color="#d62728", lw=1.6, label=r"$A/(\mathcal{E}-\mathcal{E}_{\mathrm{th}})+C$ (RMSE 1.3 meV)")
# Double-hop curve (2*A_b / E)
dU_2h = 2.0 * A_b / E_plot
ax.plot(invE_plot, dU_2h, "-.", color="#2ca02c", lw=1.5, label=r"Double-hop $b$: $2A/\mathcal{E}$ ($\mu=1$)")
ax.axvline(1.0 / (2.0 * p_pole["Eth_MVcm"]), color="#2ca02c", lw=0.8, alpha=0.5)
ax.text(1.0 / (2.0 * p_pole["Eth_MVcm"]) - 0.12, 0.14, r"$\mathcal{E}_\times = 2\mathcal{E}_{\mathrm{th}}$", fontsize=7.5, color="#2ca02c", ha="right")
ax.set_xlim(1.8, 10.5)
ax.set_ylim(0.0, 3.2)
ax.set_xlabel(r"$1/\mathcal{E}$ (cm/MV)")
ax.set_ylabel(r"$\Delta U_{\mathrm{nuc}}^*$ (eV)")
ax.set_title("(a) Two-hop pole vs. double-hop crossover (300 K)")
ax.legend(loc="upper left", frameon=True, framealpha=0.9)
ax.grid(alpha=0.25)

# Inset: discrete SOS kMC v/v0 and odd_frac across f/f_th
ins = ax.inset_axes([0.59, 0.08, 0.37, 0.33])
kr = rkmc["rows"]
xf = [r["f_over_fth"] for r in kr]
vv0 = [r["v_over_v0"] for r in kr]
of = [r["odd"] for r in kr]
ins.semilogy(xf, vv0, "o-", color="#9467bd", ms=3, lw=1.2)
ins.axvline(1.0, color="k", ls=":", lw=0.8)
ins.set_xlabel(r"$f / f_{\mathrm{th}}$", fontsize=6.8, labelpad=1)
ins.set_ylabel(r"$v/v_0$", fontsize=6.8, color="#9467bd", labelpad=1)
ins.tick_params(labelsize=6.2)
ins2 = ins.twinx()
ins2.plot(xf, of, "s--", color="#8c564b", ms=2.4, lw=1.0)
ins2.set_ylabel("odd", fontsize=6.5, color="#8c564b", labelpad=1)
ins2.tick_params(labelsize=6.0)
ins.set_title(r"SOS kMC ($\Delta\sigma=1.6\,k_BT$)", fontsize=6.6, pad=2)

# ---------- Panel (b): Thickness scaling E_c^[111](d) ----------
ax = axes[0, 1]
groups = [
    ("sd_lgd_d_HZO_this_work", "*", "k", 6.5, "HZO (PRX 15)"),
    ("sd_lgd_d_La_HfO2_red_sq", "s", "#d62728", 4.5, r"La:HfO$_2$"),
    ("sd_lgd_d_HZO_YSZ_Si_orange", "D", "#ff7f0e", 4.0, "HZO/YSZ/Si"),
    ("sd_lgd_d_La_HZO_STO_green", "v", "#2ca02c", 4.5, "La:HZO/STO"),
    ("superlattice_hfo2_zro2_3uc", "^", "#6a3d9a", 6.5, r"(HfO$_2$)$_3$/(ZrO$_2$)$_3$ SL"),
]
for key, mk, col, ms, lab in groups:
    arr = np.array(dig[key])
    ax.plot(arr[:, 0], arr[:, 1], mk, color=col, ms=ms, label=lab, zorder=4)

ds_plot = np.array([p["d_nm"] for p in rcr["thickness_predictions"]])
kg_dft = np.array([p["KG_UM_DFT18p8_Ec111"] for p in rcr["thickness_predictions"]])
kg_cal = np.array([p["KG_UM_cal_Ec111"] for p in rcr["thickness_predictions"]])
# Also plot PRX d^-1 (best fit c=22.313)
d_dense = np.linspace(4.2, 65.0, 200)
c_prx = rnuc["thickness_scaling"]["full_4p5_to_60nm_incl_SL"]["PRX_d_m1"]["c"]
ax.plot(d_dense, c_prx / d_dense, ":", color="#7f7f7f", lw=1.4, label=r"Fit $d^{-1}$ (RMSE 0.58)")
ax.plot(ds_plot, kg_dft, "-", color="#1f77b4", lw=1.7, label=r"KG-$U_M$ PBE 18.8, $l_s$=0 (0.36)")
ax.plot(ds_plot, kg_cal, "--", color="#d62728", lw=1.5, label=r"KG-$U_M$ cal. 28.9, $l_s$=2 pm (0.28)")
# KAI-DW 90% CI band [111]
u = rcr["uncertainty_60nm_1kHz"]
ax.axhspan(u["p05_111_MVcm"], u["p95_111_MVcm"], color="#2ca02c", alpha=0.14, label=r"KAI-DW 90% CI [111]")
ax.axhline(u["median_111_MVcm"], color="#2ca02c", lw=1.2, ls="-.")
ax.axhline(0.10 / 0.583, color="#17becf", lw=1.1, ls=":", label=r"PRX KAI limit [111] (0.17)")
ax.set_xscale("log")
ax.set_xlim(4.0, 68.0)
ax.set_ylim(0.0, 4.8)
ax.set_xlabel(r"Film thickness $d$ (nm)")
ax.set_ylabel(r"$\mathcal{E}_c^{[111]}$ (MV/cm)")
ax.set_title(r"(b) $\mathcal{E}_c^{[111]}(d)$: 21 expt. pts vs. NLS-KG & KAI-DW")
ax.legend(loc="upper right", fontsize=6.6, frameon=True, framealpha=0.92, ncol=1)
ax.grid(alpha=0.25, which="both")

# ---------- Panel (c): Crossover phase diagram (d, rho_mob) + pulsed shift ----------
ax = axes[1, 0]
pb = rcr["phase_boundary_d_vs_rho"]
d_pb = np.array([r["d_nm"] for r in pb])
for key, col, ls, lab in [
    ("PRX6e_0p14", "#1f77b4", "-", r"1 kHz, $\Delta\sigma$=0.14 (PRX 6e)"),
    ("PRX5b_0p26", "#ff7f0e", "--", r"1 kHz, $\Delta\sigma$=0.26 (PRX 5b)"),
    ("SCAN_0p80", "#2ca02c", "-.", r"1 kHz, $\Delta\sigma$=0.80–3.5 (XC)"),
]:
    ax.loglog(d_pb, [r[key] for r in pb], ls, color=col, lw=1.7, label=lab)
# Overlay pulsed 100 MHz, 1 GHz, 10 GHz horizontal references at d=10 nm
for r in rcr["phase_boundary_pulsed_f"]:
    if r["f_Hz"] in (1e8, 1e9, 1e10):
        ax.plot(10.0, r["rho_c_m1"], "o", color="#d62728", ms=5)
        ax.text(11.3, r["rho_c_m1"] * 0.9, f"{r['f_Hz']/1e9:g} GHz" if r["f_Hz"] >= 1e9 else "100 MHz",
                fontsize=7.2, color="#d62728")
ax.axhspan(1e7, 2e8, color="#9467bd", alpha=0.10, label=r"Typical 1 wall / 5–100 nm")
ax.text(4.8, 3.0, "Fresh nucleation\n(NLS-KG)", fontsize=8.0, color="#333333")
ax.text(18.0, 2e5, "Wall growth\n(KAI-DW, 1 kHz)", fontsize=8.0, color="#1f77b4")
ax.set_xlim(4.5, 110.0)
ax.set_ylim(1.0, 1e9)
ax.set_xlabel(r"Film thickness $d$ (nm)")
ax.set_ylabel(r"Critical mobile wall density $\rho_c$ (m$^{-1}$)")
ax.set_title(r"(c) NLS–KAI phase boundary ($\mathcal{C}=1$, 300 K)")
ax.legend(loc="lower right", fontsize=7.0, frameon=True, framealpha=0.92)
ax.grid(alpha=0.25, which="both")

# ---------- Panel (d): KAI-DW frequency sweep (1 Hz - 10 MHz) ----------
ax = axes[1, 1]
fs = rcr["kai_frequency_sweep"]
fv = np.array([r["f_Hz"] for r in fs])
ax.semilogx(fv, [r["PRX_mu2_001"] for r in fs], ":", color="#17becf", lw=1.8, marker="o", ms=4, label=r"PRX $\mu=2$ fit")
ax.semilogx(fv, [r["PRX6e_001"] for r in fs], "-", color="#1f77b4", lw=1.7, marker="s", ms=4, label=r"2-hop/1-hop ($\Delta\sigma$=0.14)")
ax.semilogx(fv, [r["PRX5b_001"] for r in fs], "--", color="#ff7f0e", lw=1.6, marker="^", ms=4, label=r"2-hop/1-hop ($\Delta\sigma$=0.26)")
ax.semilogx(fv, [r["SCAN_001"] for r in fs], "-.", color="#2ca02c", lw=1.6, marker="D", ms=3.5, label=r"SCAN/PBE ($\Delta\sigma\geq 0.80$)")
ax.axhline(0.591, color="#d62728", ls=":", lw=1.2, label=r"NLS-KG ceiling ($d=60$ nm)")
ax.set_xlim(0.7, 1.5e7)
ax.set_ylim(0.05, 0.72)
ax.set_xlabel("Sweep frequency $f$ (Hz)")
ax.set_ylabel(r"$\mathcal{E}_c^{[001]}$ (MV/cm)")
ax.set_title(r"(d) KAI-DW $\mathcal{E}_c^{[001]}(f)$ at $d=60$ nm, $\rho_{\mathrm{mob}}=10^8$ m$^{-1}$")
ax.legend(loc="upper left", fontsize=7.0, frameon=True, framealpha=0.92)
ax.grid(alpha=0.25, which="both")

plt.tight_layout(pad=1.4)
fig.savefig("submission/PC-002639/fig_pc002639_summary.png", dpi=150)
print("Saved submission/PC-002639/fig_pc002639_summary.png")
