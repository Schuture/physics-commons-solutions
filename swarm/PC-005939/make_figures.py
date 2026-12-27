"""Generate publication-quality summary figures for PC-005939 from the saved JSON outputs."""

import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = "submission/PC-005939"
bud = json.load(open(f"{OUT}/flux_budget_2014.json"))
cal = json.load(open(f"{OUT}/calibration_2014.json"))
sw  = json.load(open(f"{OUT}/euv_threshold_sweep.json"))
reg = json.load(open(f"{OUT}/regional_surge_2014.json"))

crs = [2151, 2152, 2153, 2154, 2155, 2156, 2157, 2158]
x = np.arange(len(crs))

# Figure 1: 2014 Open Flux Timeline + Exact 6-Term Decomposition (CR 2151-2158)
fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=150)

ax = axes[0]
omf = [bud[str(c)]["omni"]["omf_20h_1e14Wb"] for c in crs]
omf_se = [bud[str(c)]["omni"]["omf_20h_se_1e14Wb"] for c in crs]
mast = [bud[str(c)]["mas_phi_outer_20Rs"] for c in crs]
pf25 = [bud[str(c)]["by_rss_nominal"]["2.5"]["phi_pfss_ss"] for c in crs]
pfa6 = [bud[str(c)]["heinemann_avg6_nominal"]["phi_pfss_ss"] for c in crs]
pf16 = [bud[str(c)]["by_rss_nominal"]["1.6"]["phi_pfss_ss"] for c in crs]
pf31 = [bud[str(c)]["by_rss_nominal"]["3.1"]["phi_pfss_ss"] for c in crs]
euv = [bud[str(c)]["by_rss_nominal"]["2.5"]["phi_euv"] for c in crs]

ax.errorbar(x, omf, yerr=omf_se, fmt="o-", color="black", lw=2.0, capsize=3, label="1 AU OMNI2 OMF (20h avg)")
ax.fill_between(x, pf31, pf16, color="#d95f02", alpha=0.16, label=r"PFSS range ($R_{\rm ss}=1.6\text{–}3.1\,R_\odot$)")
ax.plot(x, pfa6, "--s", color="#d95f02", lw=1.6, label=r"PFSS 6-height avg (Heinemann+24)")
ax.plot(x, pf25, "-^", color="#e7298a", lw=1.8, label=r"PFSS ($R_{\rm ss}=2.5\,R_\odot$)")
ax.plot(x, mast, "-D", color="#1b9e77", lw=2.2, label=r"3D Thermodynamic MHD (MAS-T, $20\,R_\odot$)")
ax.plot(x, euv, "-v", color="#386cb0", lw=2.0, label=r"EUV CH estimator $\Phi_{\rm EUV}=\sum_i|\Phi_{{\rm CH},i}|$")
ax.axvline(4.0, color="gray", ls=":", lw=1.2)
ax.text(4.08, 10.6, "AR 12192\nemergence", fontsize=8.5, color="gray", va="top")
ax.set_xticks(x)
ax.set_xticklabels([f"CR{c}" for c in crs], rotation=25)
ax.set_ylabel(r"Open Magnetic Flux [$10^{14}\ \mathrm{Wb}$]")
ax.set_title("(a) 2014 Open-Flux Surge Across Matched Observations & Models")
ax.legend(fontsize=8.0, loc="upper left")
ax.grid(alpha=0.25)

# Panel (b): Exact Additive Budget of PFSS(2.5) - EUV
ax = axes[1]
ar_br = np.array([bud[str(c)]["by_rss_nominal"]["2.5"]["dPhi_missed_AR_bright"] for c in crs])
edge  = np.array([bud[str(c)]["by_rss_nominal"]["2.5"]["dPhi_missed_edge_corridor"] for c in crs])
pol   = np.array([bud[str(c)]["by_rss_nominal"]["2.5"]["dPhi_missed_polar"] for c in crs])
fop   = np.array([bud[str(c)]["by_rss_nominal"]["2.5"]["dPhi_pfss_false_open_out"] for c in crs])
est   = np.array([bud[str(c)]["by_rss_nominal"]["2.5"]["dPhi_est_within_mask"] for c in crs])
gap   = np.array([bud[str(c)]["by_rss_nominal"]["2.5"]["gap_pfss_minus_euv"] for c in crs])

w_bar = 0.62
ax.bar(x, ar_br, w_bar, color="#e41a1c", label="Missed EUV-bright / AR-adj. (MAS-T open)")
ax.bar(x, edge, w_bar, bottom=ar_br, color="#ff7f00", label="Missed CH-halo / small corridors (MAS-T open)")
ax.bar(x, pol, w_bar, bottom=ar_br + edge, color="#984ea3", label=r"Missed polar $|\lambda|>60^\circ$ (MAS-T open)")
ax.bar(x, fop, w_bar, bottom=ar_br + edge + pol, color="#4daf4a", label="PFSS false-open (closed in MAS-T)")
ax.bar(x, est, w_bar, color="#377eb8", label="Within-mask non-local closed-loop bias (<0)")
ax.plot(x, gap, "ko-", lw=1.8, ms=5, label=r"Exact net gap $\Phi_{\rm PFSS}(2.5) - \Phi_{\rm EUV}$")
ax.axhline(0, color="black", lw=0.8)
ax.set_xticks(x)
ax.set_xticklabels([f"CR{c}" for c in crs], rotation=25)
ax.set_ylabel(r"Flux Contribution [$10^{14}\ \mathrm{Wb}$]")
ax.set_title(r"(b) Exact Flux-Conserving Attribution ($R_{\rm ss}=2.5\,R_\odot$)")
ax.legend(fontsize=7.6, loc="upper left")
ax.grid(alpha=0.25)

plt.tight_layout()
plt.savefig(f"{OUT}/fig1_2014_flux_budget.png", dpi=150)
plt.close()

# Figure 2: R_ss Dependence (CR 2156) + Magnetogram Calibration + EUV Percolation Collapse
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6), dpi=150)

# Panel (a): R_ss sweep on CR 2156
ax = axes[0]
rss_vals = [1.6, 1.9, 2.2, 2.5, 2.8, 3.1]
d156 = bud["2156"]["by_rss_nominal"]
ax.plot(rss_vals, [d156[f"{r:.1f}"]["dPhi_missed_AR_bright"] for r in rss_vals], "o-", color="#e41a1c", lw=2, label="Missed EUV-bright/AR")
ax.plot(rss_vals, [d156[f"{r:.1f}"]["dPhi_missed_edge_corridor"] for r in rss_vals], "s-", color="#ff7f00", lw=2, label="Missed halo/corridor")
ax.plot(rss_vals, [d156[f"{r:.1f}"]["dPhi_pfss_false_open_out"] for r in rss_vals], "^-", color="#4daf4a", lw=2, label="PFSS false-open (MAS-T closed)")
ax.plot(rss_vals, [d156[f"{r:.1f}"]["dPhi_pfss_false_closed_all"] for r in rss_vals], "v--", color="#984ea3", lw=2, label="PFSS false-closed (MAS-T open)")
ax.axvline(2.2, color="gray", ls=":", lw=1.2)
ax.text(2.23, 3.4, "Max IoU\n(0.806)", fontsize=8, color="gray")
ax.set_xlabel(r"Source Surface Radius $R_{\rm ss}\ [R_\odot]$")
ax.set_ylabel(r"Flux [$10^{14}\ \mathrm{Wb}$]")
ax.set_title(r"(a) CR 2156 Error Partition vs $R_{\rm ss}$")
ax.legend(fontsize=7.6)
ax.grid(alpha=0.25)

# Panel (b): EUV Brightness Threshold Percolation Collapse (CR 2156)
ax = axes[1]
s156 = [row for row in sw["2156"] if row["I_over_Iqs"] <= 3.0]
thr = [r["I_over_Iqs"] for r in s156]
ax.plot(thr, [100 * r["frac_of_mast_open_captured"] for r in s156], "o-", color="#1b9e77", lw=2, label="MAS-T open flux inside mask (%)")
ax.plot(thr, [100 * r["frac_of_pfss25_open_captured"] for r in s156], "s--", color="#e7298a", lw=1.8, label="PFSS(2.5) open flux inside mask (%)")
ax.plot(thr, [100 * r["ratio_euv_to_pfss25"] for r in s156], "^-", color="#386cb0", lw=2.2, label=r"Estimator $\Phi_{\rm EUV}/\Phi_{\rm PFSS}(2.5)$ (%)")
ax.axvline(0.52, color="gray", ls=":", lw=1.2)
ax.text(0.55, 76, "Nominal\nCH mask", fontsize=8, color="gray")
ax.set_xlabel(r"EUV Brightness Cutoff $I_{193}^{\rm corr} / I_{\rm QS}$")
ax.set_ylabel("Percentage [%]")
ax.set_title("(b) Percolation Collapse of EUV Estimator (CR 2156)")
ax.legend(fontsize=7.6)
ax.grid(alpha=0.25)

# Panel (c): Cross-Magnetogram Calibration (CR 2151-2158)
ax = axes[2]
prods = [
    ("MAS_HMI_polfil", "MAS-HMI (polfil)", "#1b9e77", "o-"),
    ("HMI_LOS_Mr_720s", "HMI LOS Mr", "#386cb0", "s--"),
    ("HMI_Vector_Br", "HMI Vector Br", "#e41a1c", "^-"),
    ("ADAPT_GONG_raw", "ADAPT-GONG (raw/unsc)", "#d95f02", "D:"),
]
for k, lbl, col, fmt in prods:
    vals = [100 * cal[str(c)][k]["ratio_euv_to_pfss25"] for c in crs]
    ax.plot(x, vals, fmt, color=col, lw=1.8, label=lbl)
ax.set_xticks(x)
ax.set_xticklabels([f"{c}" for c in crs], rotation=25)
ax.set_ylabel(r"$\Phi_{\rm EUV} / \Phi_{\rm PFSS}(2.5\,R_\odot)$ [%]")
ax.set_title("(c) Magnetogram Calibration Sensitivity")
ax.legend(fontsize=7.6)
ax.grid(alpha=0.25)

plt.tight_layout()
plt.savefig(f"{OUT}/fig2_rss_percolation_calibration.png", dpi=150)
plt.close()
print("Saved figures successfully.")
