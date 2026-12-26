#!/usr/bin/env python3
"""Generate publication-quality diagnostic figures for PC-010528."""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_SUB = _os.path.dirname(_HERE)
_DATA = _os.path.join(_SUB, "data")
_OUT = _os.path.join(_SUB, "outputs")
_FIG = _os.path.join(_SUB, "figures")
_os.makedirs(_OUT, exist_ok=True)
_os.makedirs(_FIG, exist_ok=True)
import os, json
import numpy as np
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SUB = _SUB
TMP = _OUT
MYERS_DIR = _DATA
os.makedirs(f"{SUB}/figures", exist_ok=True)

res = json.load(open(f"{_OUT}/pc010528_results.json"))
ext = json.load(open(f"{_OUT}/pc010528_extra.json"))
myr = json.load(open(f"{TMP}/myers_summary.json"))
mp  = np.load(f"{_OUT}/pc010528_maps.npz")

plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "figure.dpi": 150})

# ---- Fig 1: Global 60S-60N maps of dR_low/dEIS (CERES-FBCT, MODIS, ISCCP-HGM 1983-2017, SW vs LW) ----
def load_myers(p):
    with h5py.File(f"{MYERS_DIR}/Scott_Myers_meteorological_kernels_{p}_ERA5.nc","r") as f:
        a = np.array(f["dRdxi"][1], dtype=float)
        return np.where(np.abs(a)>1e6, np.nan, a)

lat, lon = mp["lat"], mp["lon"]
m_sel = (lat >= -60) & (lat <= 60)
fig, axes = plt.subplots(2, 2, figsize=(11.5, 6.2), constrained_layout=True)
panels = [
    ("Scott/Myers CERES-FBCT (2002–2018, Net)", load_myers("CERES-FBCT")[m_sel]),
    ("Scott/Myers MODIS (2002–2018, Net)", load_myers("MODIS")[m_sel]),
    ("This work: ISCCP-HGM × CRK × NCEP-1 (1983–2017, Net)", mp["b_net_eis"][m_sel]),
    ("This work: ISCCP-HGM LW offset (1983–2017, LW)", mp["b_lw_eis"][m_sel]),
]
for idx, (ax, (title, fld)) in enumerate(zip(axes.ravel(), panels)):
    if idx < 3:
        im = ax.pcolormesh(lon, lat[m_sel], fld, vmin=-7.0, vmax=1.0, cmap="RdBu_r", shading="auto")
        cb = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.02)
        cb.set_label(r"W m$^{-2}$ K$^{-1}$")
    else:
        im = ax.pcolormesh(lon, lat[m_sel], fld, vmin=-0.2, vmax=1.2, cmap="PuOr_r", shading="auto")
        cb = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.02)
        cb.set_label(r"W m$^{-2}$ K$^{-1}$")
    # SEP wide box
    ax.plot([-110,-70,-70,-110,-110], [-30,-30,-10,-10,-30], "k-", lw=1.2)
    ax.set_title(title)
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.set_xlim(-180, 180); ax.set_ylim(-60, 60)
fig.suptitle(r"Low-Cloud Radiative Sensitivity to EIS ($\partial R_{\rm low}/\partial{\rm EIS}$) — Cross-Product & SW/LW Comparison", fontsize=11, fontweight="bold")
fig.savefig(f"{SUB}/figures/fig1_eis_sensitivity_maps.png", dpi=150)
plt.close(fig)

# ---- Fig 2: Cross-product & epoch comparison (bar + error bars) for SEP_core, SEP_wide, 30S-30N, 40S-40N, 60S-60N ----
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), constrained_layout=True)
regs = [
    ("SEP_core_10_30S_70_100W", "SEP core\n70–100°W"),
    ("SEP_wide_10_30S_70_110W", "SEP wide\n70–110°W"),
    ("Tropics_30S_30N", "30°S–30°N\nocean"),
    ("ExtTropics_40S_40N", "40°S–40°N\nocean"),
    ("NearGlobal_60S_60N", "60°S–60°N\nocean"),
]
x = np.arange(len(regs))
w = 0.14
prods = [("CERES-FBCT","#1f77b4"), ("MODIS","#ff7f0e"), ("ISCCP-H","#2ca02c"), ("PATMOS-x","#9467bd")]
ax = axes[0]
for k, (p, col) in enumerate(prods):
    vals = [myr["regions"][rk][p]["total"]["mean"] for rk, _ in regs]
    errs = [myr["regions"][rk][p]["total"]["se_fullcorr"] for rk, _ in regs]
    ax.bar(x + (k - 2.3)*w, vals, width=w, color=col, label=f"Myers {p}", alpha=0.9)
    ax.errorbar(x + (k - 2.3)*w, vals, yerr=errs, fmt="none", ecolor="k", lw=0.6, capsize=1.5)
# Overlay our ISCCP-HGM 1983-2002 and 2002-2017!
v83 = [ext["epochs_amt_tau"]["1983_2002"][s]["net"] for s in ["SEP_core","SEP_wide","Trop30","Ext40","Glob60"]]
v02 = [ext["epochs_amt_tau"]["2002_2017"][s]["net"] for s in ["SEP_core","SEP_wide","Trop30","Ext40","Glob60"]]
ax.bar(x + 1.7*w, v83, width=w, color="#8c564b", label="ISCCP-HGM 83–02 (N1)", hatch="//", edgecolor="k", lw=0.4)
ax.bar(x + 2.7*w, v02, width=w, color="#d62728", label="ISCCP-HGM 02–17 (N1)", edgecolor="k", lw=0.4)
ax.axhline(0, color="k", lw=0.7)
ax.set_xticks(x); ax.set_xticklabels([rl for _, rl in regs], fontsize=8)
ax.set_ylabel(r"$\partial R_{\rm low}/\partial{\rm EIS}$ (W m$^{-2}$ K$^{-1}$)")
ax.set_title("(a) Cloud-product spread vs epoch shift (same ISCCP)")
ax.legend(fontsize=7, ncol=2, loc="lower right")
ax.grid(axis="y", ls=":", alpha=0.5)

# Panel (b): Rolling 10-year sensitivity in SEP vs low-latitude oceans
ax = axes[1]
wins = list(ext["rolling_10yr"].keys())
xm = [0.5*(int(s[:4])+int(s[5:])) for s in wins]
for key, lbl, col, mk in [
    ("SEP_core", "SEP core (10–30°S, 70–100°W)", "#d62728", "o"),
    ("SEP_wide", "SEP wide (10–30°S, 70–110°W)", "#ff7f0e", "s"),
    ("NEP",      "NEP (15–35°N, 120–145°W)",     "#2ca02c", "^"),
    ("Ext40",    "40°S–40°N ocean",              "#1f77b4", "d"),
    ("Glob60",   "60°S–60°N ocean",              "#17becf", "v"),
]:
    yy = [ext["rolling_10yr"][w_][key] for w_ in wins]
    ax.plot(xm, yy, marker=mk, color=col, label=lbl, lw=1.6, ms=5)
ax.axvline(2002.5, color="gray", ls="--", lw=1.0, label="ISCCP/MODIS split (2002)")
ax.set_xlabel("10-year window midpoint (year)")
ax.set_ylabel(r"$\partial R_{\rm low}/\partial{\rm EIS}$ (W m$^{-2}$ K$^{-1}$)")
ax.set_title("(b) Rolling 10-yr decadal stability (ISCCP-HGM × NCEP-1)")
ax.legend(fontsize=7.3, loc="lower left")
ax.grid(ls=":", alpha=0.5)
fig.savefig(f"{SUB}/figures/fig2_product_epoch_stability.png", dpi=150)
plt.close(fig)

# ---- Fig 3: Structural sensitivity, control ablation, EIV/IV & block-bootstrap convergence ----
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), constrained_layout=True)
ax = axes[0]
# Forest plot of key estimators/sensitivities for SEP_wide and Ext40
sm = res["sensitivity_matrix"]
items = [
    ("Base NCEP-1 (1983–2017)", sm["Base_N1_ERSST_1983_2017"]),
    ("Epoch 1983–2002 (N1)", sm["Epoch_1983_2002_N1"]),
    ("Epoch 2002–2017 (N1)", sm["Epoch_2002_2017_N1"]),
    ("NCEP-2 (1983–2017)", sm["Reanal_NCEP2_ERSST_1983_2017"]),
    ("SST: OISSTv2", sm["SST_OISST_N1_1983_2017"]),
    ("SST: COBE2", sm["SST_COBE2_N1_1983_2017"]),
    ("EIS using T1000", sm["EIS_T1000_N1_1983_2017"]),
    ("LTS instead of EIS", sm["LTS_instead_of_EIS_N1"]),
    ("Non-detrended", sm["NonDetrended_N1_1983_2017"]),
    ("Continuous tau kernel", sm["Kernel_continuous_tau"]),
    ("Albedo = 0.00 / 0.10", None),
    ("Raw low (no obsc. corr.)", sm["Obsc_NONE_raw_low"]),
    ("Panel FE + time FE", None),
    ("2SLS IV (N1←N2)", None),
]
# Add AVHRR-AOT if present
if "ablation_aot_1983_2017" in res:
    items.append(("+ ln(AVHRR AOT) ctrl", res["ablation_aot_1983_2017"]["EIS+5meteo+lnAOT"]["beta_eis"]))
if "nd_confounding_2003_2017" in res:
    items.append(("2003–17 + ln(MODIS Nd)", {"SEP_wide_10_30S_70_110W": res["nd_confounding_2003_2017"]["SEP_wide_10_30S_70_110W"]["beta_eis_with_nd"],
                                              "ExtTropics_40S_40N": res["nd_confounding_2003_2017"]["ExtTropics_40S_40N"]["beta_eis_with_nd"]}))
yp = np.arange(len(items))[::-1]
for idx, (lbl, d) in enumerate(items):
    y = yp[idx]
    if lbl == "Albedo = 0.00 / 0.10":
        vs = [sm["Albedo_0.00"]["SEP_wide_10_30S_70_110W"], sm["Albedo_0.10"]["SEP_wide_10_30S_70_110W"]]
        ve = [sm["Albedo_0.00"]["ExtTropics_40S_40N"], sm["Albedo_0.10"]["ExtTropics_40S_40N"]]
        ax.plot(vs, [y, y], "o-", color="#d62728", ms=4, lw=1.2)
        ax.plot(ve, [y, y], "s-", color="#1f77b4", ms=4, lw=1.2)
    elif lbl == "2003–17 + ln(MODIS Nd)":
        e_sw = res["nd_confounding_2003_2017"]["SEP_wide_10_30S_70_110W"]
        e_e4 = res["nd_confounding_2003_2017"]["ExtTropics_40S_40N"]
        ax.plot(e_sw["beta_eis_no_nd"], y, "o", mfc="none", color="#d62728", ms=5.5, mew=1.2)
        ax.plot(e_sw["beta_eis_with_nd"], y, "o", color="#d62728", ms=4.5)
        ax.plot(e_e4["beta_eis_no_nd"], y, "s", mfc="none", color="#1f77b4", ms=5.5, mew=1.2)
        ax.plot(e_e4["beta_eis_with_nd"], y, "s", color="#1f77b4", ms=4.5)
    elif lbl == "Panel FE + time FE":
        vs0 = res["panel_fe"]["SEP_wide_10_30S_70_110W__timeFE=False"]["beta_eis"]
        vs = res["panel_fe"]["SEP_wide_10_30S_70_110W__timeFE=True"]["beta_eis"]
        ve0 = res["panel_fe"]["ExtTropics_40S_40N__timeFE=False"]["beta_eis"]
        ve = res["panel_fe"]["ExtTropics_40S_40N__timeFE=True"]["beta_eis"]
        ax.plot([vs0, vs], [y, y], "-", color="#d62728", lw=1.0, alpha=0.6)
        ax.plot(vs0, y, "o", mfc="none", color="#d62728", ms=5.5, mew=1.2)
        ax.plot(vs, y, "o", color="#d62728", ms=5)
        ax.plot([ve0, ve], [y, y], "-", color="#1f77b4", lw=1.0, alpha=0.6)
        ax.plot(ve0, y, "s", mfc="none", color="#1f77b4", ms=5.5, mew=1.2)
        ax.plot(ve, y, "s", color="#1f77b4", ms=5)
    elif lbl == "2SLS IV (N1←N2)":
        vs0 = res["eiv_2sls"]["SEP_wide_10_30S_70_110W"]["n1_ols_eis"]
        vs = res["eiv_2sls"]["SEP_wide_10_30S_70_110W"]["n1_iv_by_n2_eis"]
        ve0 = res["eiv_2sls"]["ExtTropics_40S_40N"]["n1_ols_eis"]
        ve = res["eiv_2sls"]["ExtTropics_40S_40N"]["n1_iv_by_n2_eis"]
        ax.plot([vs0, vs], [y, y], "-", color="#d62728", lw=1.0, alpha=0.6)
        ax.plot(vs0, y, "o", mfc="none", color="#d62728", ms=5.5, mew=1.2)
        ax.plot(vs, y, "o", color="#d62728", ms=5)
        ax.plot([ve0, ve], [y, y], "-", color="#1f77b4", lw=1.0, alpha=0.6)
        ax.plot(ve0, y, "s", mfc="none", color="#1f77b4", ms=5.5, mew=1.2)
        ax.plot(ve, y, "s", color="#1f77b4", ms=5)
    else:
        ax.plot(d["SEP_wide_10_30S_70_110W"], y, "o", color="#d62728", ms=5, label="SEP wide" if idx==0 else None)
        ax.plot(d["ExtTropics_40S_40N"], y, "s", color="#1f77b4", ms=5, label="40°S–40°N" if idx==0 else None)
ax.axvline(sm["Base_N1_ERSST_1983_2017"]["SEP_wide_10_30S_70_110W"], color="#d62728", ls=":", lw=0.8)
ax.axvline(sm["Base_N1_ERSST_1983_2017"]["ExtTropics_40S_40N"], color="#1f77b4", ls=":", lw=0.8)
ax.set_yticks(yp); ax.set_yticklabels([x[0] for x in items], fontsize=7.5)
ax.set_xlabel(r"$\partial R_{\rm low}/\partial{\rm EIS}$ (W m$^{-2}$ K$^{-1}$)")
ax.set_title("(a) Structural & estimator sensitivity (ISCCP-HGM)")
ax.legend(fontsize=8, loc="center left", bbox_to_anchor=(0.01, 0.34))
ax.grid(axis="x", ls=":", alpha=0.5)

# Panel (b): Moving-block bootstrap SE vs block length & Driscoll-Kraay HAC SE vs lag
ax = axes[1]
bls = [1, 3, 6, 12, 24]
for rn, lbl, col in [("SEP_wide_10_30S_70_110W", "SEP wide", "#d62728"),
                     ("ExtTropics_40S_40N", "40°S–40°N", "#1f77b4"),
                     ("NearGlobal_60S_60N", "60°S–60°N", "#2ca02c")]:
    bb_se = [res["block_bootstrap"][rn][f"bl={b}"]["se"] for b in bls]
    hac_d = res["panel_fe"][f"{rn}__timeFE=False"]["hac_se_eis"]
    hlags = [0, 3, 6, 12, 24]
    hse = [hac_d[str(L)] for L in hlags]
    ax.plot(bls, bb_se, "-o", color=col, lw=1.6, ms=5, label=f"{lbl} block-boot (B=2000)")
    ax.plot(hlags, hse, "--s", color=col, lw=1.1, ms=4, alpha=0.75, label=f"{lbl} Driscoll–Kraay HAC")
ax.set_xlabel("Block length / Newey–West lag (months)")
ax.set_ylabel(r"Standard error of $\partial R_{\rm low}/\partial{\rm EIS}$ (W m$^{-2}$ K$^{-1}$)")
ax.set_title("(b) Autocorrelation & spatial-correlation-robust SEs")
ax.legend(fontsize=7.2, loc="upper left", ncol=1)
ax.set_ylim(0.0, 0.39)
ax.grid(ls=":", alpha=0.5)
fig.savefig(f"{SUB}/figures/fig3_sensitivity_and_hac.png", dpi=150)
plt.close(fig)

print(f"Saved 3 figures to {SUB}/figures/")
