"""Generate publication-quality summary figures for PC-005939 from the saved JSON outputs."""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
bud = json.load(open(f"{OUT}/flux_budget_2014.json"))
cal = json.load(open(f"{OUT}/calibration_2014.json"))
sw = json.load(open(f"{OUT}/euv_threshold_sweep.json"))
sens = json.load(open(f"{OUT}/ar_brightness_sensitivity.json"))

crs = [2151, 2152, 2153, 2154, 2155, 2156, 2157, 2158]
x = np.arange(len(crs))

# Figure 1: 2014 Open Flux Timeline (ICME-removed + unfiltered reference) + Exact Attribution (CR 2151-2158)
fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=150)

ax = axes[0]
omf = [bud[str(c)]["omni"]["omf_20h_1e14Wb"] for c in crs]
omf_se = [bud[str(c)]["omni"]["omf_20h_se_1e14Wb"] for c in crs]
omf_all = [bud[str(c)]["omni"]["omf_20h_with_icme_1e14Wb"] for c in crs]
mast = [bud[str(c)]["mas_phi_outer_20Rs"] for c in crs]
pf25 = [bud[str(c)]["by_rss_nominal"]["2.5"]["phi_pfss_ss"] for c in crs]
pfa6 = [bud[str(c)]["heinemann_avg6_nominal"]["phi_pfss_ss"] for c in crs]
pf16 = [bud[str(c)]["by_rss_nominal"]["1.6"]["phi_pfss_ss"] for c in crs]
pf31 = [bud[str(c)]["by_rss_nominal"]["3.1"]["phi_pfss_ss"] for c in crs]
euv = [bud[str(c)]["by_rss_nominal"]["2.5"]["phi_euv"] for c in crs]

ax.plot(x, omf_all, "o--", color="#7f7f7f", mfc="white", lw=1.3, ms=4.5, alpha=0.85,
        label="1 AU OMNI2 OMF (20h, incl. ICMEs)")
ax.errorbar(x, omf, yerr=omf_se, fmt="o-", color="black", lw=2.0, capsize=3,
            label="1 AU OMNI2 OMF (20h, ICME flux ropes removed)")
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
ax.legend(fontsize=7.5, loc="upper left")
ax.grid(alpha=0.25)

# Panel (b): Exact Additive Physical Budget of PFSS(2.5) - EUV (explicit AR-adjacency + brightness)
ax = axes[1]
ar5   = np.array([bud[str(c)]["by_rss_nominal"]["2.5"]["dPhi_phys_AR_adj_5deg"] for c in crs])
br_na = np.array([bud[str(c)]["by_rss_nominal"]["2.5"]["dPhi_phys_nonAR_bright_1p5"] for c in crs])
qd_na = np.array([
    bud[str(c)]["by_rss_nominal"]["2.5"]["dPhi_phys_nonAR_quiet_1p0_1p5"]
    + bud[str(c)]["by_rss_nominal"]["2.5"]["dPhi_phys_nonAR_dim_le_1p0"]
    for c in crs
])
pol   = np.array([bud[str(c)]["by_rss_nominal"]["2.5"]["dPhi_missed_polar"] for c in crs])
fop   = np.array([bud[str(c)]["by_rss_nominal"]["2.5"]["dPhi_pfss_false_open_out"] for c in crs])
est   = np.array([bud[str(c)]["by_rss_nominal"]["2.5"]["dPhi_est_within_mask"] for c in crs])
gap   = np.array([bud[str(c)]["by_rss_nominal"]["2.5"]["gap_pfss_minus_euv"] for c in crs])

w_bar = 0.62
ax.bar(x, ar5, w_bar, color="#b2182b", label=r"Missed AR/plage & $\leq 5^\circ$ periphery (MAS-T open)")
ax.bar(x, br_na, w_bar, bottom=ar5, color="#ef8a62", label=r"Missed non-AR EUV-bright ($I>1.5\,I_{45}$, MAS-T open)")
ax.bar(x, qd_na, w_bar, bottom=ar5 + br_na, color="#fdae61", label=r"Missed non-AR quiet/dim ($I\leq 1.5\,I_{45}$, MAS-T open)")
ax.bar(x, pol, w_bar, bottom=ar5 + br_na + qd_na, color="#984ea3", label=r"Missed polar $|\lambda|>60^\circ$ (MAS-T open)")
ax.bar(x, fop, w_bar, bottom=ar5 + br_na + qd_na + pol, color="#4daf4a", label="PFSS false-open (closed in MAS-T)")
ax.bar(x, est, w_bar, color="#377eb8", label="Within-mask non-local closed-loop bias (<0)")
ax.plot(x, gap, "ko-", lw=1.8, ms=5, label=r"Exact net gap $\Phi_{\rm PFSS}(2.5) - \Phi_{\rm EUV}$")
ax.axhline(0, color="black", lw=0.8)
ax.set_xticks(x)
ax.set_xticklabels([f"CR{c}" for c in crs], rotation=25)
ax.set_ylabel(r"Flux Contribution [$10^{14}\ \mathrm{Wb}$]")
ax.set_title(r"(b) Exact Flux-Conserving Attribution ($R_{\rm ss}=2.5\,R_\odot$)")
ax.legend(fontsize=7.3, loc="upper left")
ax.grid(alpha=0.25)

plt.tight_layout()
plt.savefig(f"{OUT}/fig1_2014_flux_budget.png", dpi=150)
plt.close()

# Figure 2: R_ss Dependence (CR 2156) + EUV Percolation Collapse + Magnetogram Calibration
fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.7), dpi=150)

# Panel (a): R_ss sweep on CR 2156
ax = axes[0]
rss_vals = [1.6, 1.9, 2.2, 2.5, 2.8, 3.1]
d156 = bud["2156"]["by_rss_nominal"]
ax.plot(rss_vals, [d156[f"{r:.1f}"]["dPhi_missed_above_I45_or_strongB"] for r in rss_vals],
        "o-", color="#e41a1c", lw=2, label=r"Missed $I>I_{45}$ or $|B_r|>25\,\mathrm{G}$")
ax.plot(rss_vals, [d156[f"{r:.1f}"]["dPhi_missed_AR_adj_5deg"] for r in rss_vals],
        "d--", color="#8c001a", lw=1.8, label=r"Missed AR/plage ($d_{\rm AR}\leq 5^\circ$)")
ax.plot(rss_vals, [d156[f"{r:.1f}"]["dPhi_missed_below_I45_halo_corridor"] for r in rss_vals],
        "s-", color="#ff7f00", lw=1.8, label=r"Missed $I\leq I_{45},\,|B_r|\leq 25\,\mathrm{G}$")
ax.plot(rss_vals, [d156[f"{r:.1f}"]["dPhi_pfss_false_open_out"] for r in rss_vals],
        "^-", color="#4daf4a", lw=2, label="PFSS false-open (MAS-T closed)")
ax.plot(rss_vals, [d156[f"{r:.1f}"]["dPhi_pfss_false_closed_all"] for r in rss_vals],
        "v--", color="#984ea3", lw=2, label="PFSS false-closed (MAS-T open)")
ax.axvline(2.2, color="gray", ls=":", lw=1.2)
ax.text(2.23, 3.4, "Max IoU\n(0.806)", fontsize=8, color="gray")
ax.set_xlabel(r"Source Surface Radius $R_{\rm ss}\ [R_\odot]$")
ax.set_ylabel(r"Flux [$10^{14}\ \mathrm{Wb}$]")
ax.set_title(r"(a) CR 2156 Error Partition vs $R_{\rm ss}$")
ax.legend(fontsize=7.3)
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
ax.set_xlabel(r"EUV Brightness Cutoff $I_{193}^{\rm corr} / I_{45}$")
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

# Figure 3: Sensitivity of Confirmed Missed Open-Flux Share to EUV Brightness Cut & Explicit Geodesic AR Adjacency
fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.9), dpi=150)

# Panel (a): Brightness threshold sweep
ax = axes[0]
taus = [1.0, 1.25, 1.5, 2.0, 2.5, 3.0]
tkeys = [f"{t:.2f}" for t in taus]
st = sens["summary_8cr_brightness_cutoffs"]
y_or = [100 * st[k]["share_I_or_B25_mean"] for k in tkeys]
y_or_lo = [100 * st[k]["share_I_or_B25_min"] for k in tkeys]
y_or_hi = [100 * st[k]["share_I_or_B25_max"] for k in tkeys]
y_i = [100 * st[k]["share_I_only_mean"] for k in tkeys]
a_or = [100 * st[k]["area_I_or_B25_mean"] for k in tkeys]

ax.fill_between(taus, y_or_lo, y_or_hi, color="#e41a1c", alpha=0.14)
ax.plot(taus, y_or, "o-", color="#e41a1c", lw=2.2, label=r"Gap share: $I > \tau I_{45}$ or $|B_r|>25\,\mathrm{G}$")
ax.plot(taus, y_i, "s-", color="#377eb8", lw=2.0, label=r"Gap share: $I > \tau I_{45}$ only")
ax.plot(taus, a_or, "^--", color="#636363", lw=1.6, label=r"Area fraction of $|\lambda|\leq 60^\circ$ band")
ax.annotate(f"{y_or[0]:.1f}% ({a_or[0]:.1f}% area)", (1.0, y_or[0]), xytext=(1.12, 91),
            fontsize=8.2, color="#b2182b", arrowprops=dict(arrowstyle="->", color="#b2182b", lw=0.9))
ax.annotate(f"{y_or[2]:.1f}% ({a_or[2]:.1f}% area)", (1.5, y_or[2]), xytext=(1.72, 74),
            fontsize=8.2, color="#b2182b", arrowprops=dict(arrowstyle="->", color="#b2182b", lw=0.9))
ax.set_xlabel(r"EUV Intensity Cutoff $\tau = I_{193}^{\rm corr} / I_{45}$")
ax.set_ylabel("Percentage [%]")
ax.set_ylim(0, 102)
ax.set_title(r"(a) Share of Net Gap vs. EUV Intensity Cutoff ($R_{\rm ss}=2.5\,R_\odot$)")
ax.legend(fontsize=8.0, loc="lower left")
ax.grid(alpha=0.25)

# Panel (b): Geodesic AR-adjacency distance sweep across magnetic AR/plage & official NOAA SRS sunspot definitions
ax = axes[1]
ds = [0, 3, 5, 8, 10, 15]
dkeys = [f"d_{d}" for d in ds]
sa = sens["summary_8cr_ar_adjacency"]
curves = [
    ("MAS_B25_A5", r"MAS $|B_r|>25\,\mathrm{G}$ AR/plage ($A\geq 5\,\mathrm{deg}^2$)", "#b2182b", "o-"),
    ("MAS_B30_A5", r"MAS $|B_r|>30\,\mathrm{G}$ AR/plage ($A\geq 5\,\mathrm{deg}^2$)", "#ff7f00", "s-"),
    ("HMI_sm2deg_B35", r"HMI $\sigma\!=\!2^\circ$ $|B_r|>35\,\mathrm{G}$", "#1b9e77", "^--"),
]
if "NOAA_SRS_all_CMP" in sa:
    curves.append(("NOAA_SRS_all_CMP", r"Official NOAA SRS sunspot ellipses (all CMP)", "#377eb8", "P-"))
if "NOAA_SRS_ge100MSH_CMP" in sa:
    curves.append(("NOAA_SRS_ge100MSH_CMP", r"NOAA SRS major sunspots ($\geq 100\,\mathrm{MSH}$)", "#984ea3", "D--"))
for dname, lbl, col, fmt in curves:
    yv = [100 * sa[dname][k]["share_mean"] for k in dkeys]
    ax.plot(ds, yv, fmt, color=col, lw=2.0, label=lbl)
a_ar = [100 * sa["MAS_B25_A5"][k]["area_mean"] for k in dkeys]
ax.plot(ds, a_ar, "v:", color="#636363", lw=1.5, label=r"Band area (MAS $|B_r|>25\,\mathrm{G}$)")
ax.annotate(f"69.8% (10.6% area)\n6.6x enrichment", (5, 69.8), xytext=(0.4, 83.5),
            fontsize=8.0, color="#b2182b", arrowprops=dict(arrowstyle="->", color="#b2182b", lw=0.9))
ax.set_xlabel(r"Geodesic Distance from AR/Plage or Sunspot Footprint $d_{\rm AR}$ [deg]")
ax.set_ylabel("Percentage [%]")
ax.set_ylim(0, 102)
ax.set_title(r"(b) Share of Net Gap vs. Active-Region Adjacency ($R_{\rm ss}=2.5\,R_\odot$)")
ax.legend(fontsize=7.0, loc="lower right", framealpha=0.94)
ax.grid(alpha=0.25)

plt.tight_layout()
plt.savefig(f"{OUT}/fig3_brightness_ar_sensitivity.png", dpi=150)
plt.close()
print("Saved all 3 figures successfully.")
