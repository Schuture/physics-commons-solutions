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
sec = json.load(open(f"{_OUT}/pc010528_second_records.json"))
reg = json.load(open(f"{_OUT}/pc010528_regimes_and_eiv.json"))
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
    ax.plot([-110,-70,-70,-110,-110], [-30,-30,-10,-10,-30], "k-", lw=1.2)
    ax.set_title(title)
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.set_xlim(-180, 180); ax.set_ylim(-60, 60)
fig.suptitle(r"Low-Cloud Radiative Sensitivity to EIS ($\partial R_{\rm low}/\partial{\rm EIS}$) — Cross-Product & SW/LW Comparison", fontsize=11, fontweight="bold")
fig.savefig(f"{SUB}/figures/fig1_eis_sensitivity_maps.png", dpi=150)
plt.close(fig)

# ---- Fig 2: Cross-product spread vs epoch differences (ISCCP-HGM & ESA Cloud_cci) ----
fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.6), constrained_layout=True)
regs = [
    ("SEP_core_10_30S_70_100W", "SEP_core", "SEP core\n70–100°W"),
    ("SEP_wide_10_30S_70_110W", "SEP_wide", "SEP wide\n70–110°W"),
    ("Tropics_30S_30N",         "Trop30",   "30°S–30°N\nocean"),
    ("ExtTropics_40S_40N",      "Ext40",    "40°S–40°N\nocean"),
    ("NearGlobal_60S_60N",      "Glob60",   "60°S–60°N\nocean"),
]
x = np.arange(len(regs))
w = 0.105
prods = [("CERES-FBCT","#1f77b4"), ("MODIS","#ff7f0e"), ("ISCCP-H","#2ca02c"), ("PATMOS-x","#9467bd")]
ax = axes[0]
for k, (p, col) in enumerate(prods):
    vals = [myr["regions"][rk][p]["total"]["mean"] for rk, _, _ in regs]
    errs = [myr["regions"][rk][p]["total"]["se_fullcorr"] for rk, _, _ in regs]
    ax.bar(x + (k - 3.5)*w, vals, width=w, color=col, label=f"Myers {p}", alpha=0.9)
    ax.errorbar(x + (k - 3.5)*w, vals, yerr=errs, fmt="none", ecolor="k", lw=0.5, capsize=1.2)
v83 = [ext["epochs_amt_tau"]["1983_2002"][s]["net"] for _, s, _ in regs]
v02 = [ext["epochs_amt_tau"]["2002_2017"][s]["net"] for _, s, _ in regs]
c83 = [sec["esacci_avhrr_pm"]["summary_cellmean"]["CTP680"]["ncep1_e1_1983_2002"][s]["net"] for _, s, _ in regs]
c02 = [sec["esacci_avhrr_pm"]["summary_cellmean"]["CTP680"]["ncep1_e2_2002_2016"][s]["net"] for _, s, _ in regs]
ax.bar(x + 0.5*w, v83, width=w, color="#8c564b", label="ISCCP-HGM 83–02", hatch="//", edgecolor="k", lw=0.4)
ax.bar(x + 1.5*w, v02, width=w, color="#d62728", label="ISCCP-HGM 02–17", edgecolor="k", lw=0.4)
ax.bar(x + 2.5*w, c83, width=w, color="#7f7f7f", label="Cloud_cci 83–02", hatch="//", edgecolor="k", lw=0.4)
ax.bar(x + 3.5*w, c02, width=w, color="#17becf", label="Cloud_cci 02–16", edgecolor="k", lw=0.4)
ax.axhline(0, color="k", lw=0.7)
ax.set_xticks(x); ax.set_xticklabels([rl for _, _, rl in regs], fontsize=8)
ax.set_ylabel(r"$\partial R_{\rm low}/\partial{\rm EIS}$ (W m$^{-2}$ K$^{-1}$)")
ax.set_title("(a) Cross-product spread vs epoch differences")
ax.legend(fontsize=6.5, ncol=2, loc="lower right")
ax.grid(axis="y", ls=":", alpha=0.5)

# Panel (b): Rolling 10-year sensitivity in ISCCP-HGM vs ESA Cloud_cci
ax = axes[1]
wins = list(ext["rolling_10yr"].keys())
xm = [0.5*(int(s[:4])+int(s[5:])) for s in wins]
for key, lbl, col, mk, ls in [
    ("SEP_core", "ISCCP-HGM SEP core (>680)", "#d62728", "o", "-"),
    ("SEP_wide", "ISCCP-HGM SEP wide (>680)", "#ff7f0e", "s", "-"),
    ("Ext40",    "ISCCP-HGM 40°S–40°N",       "#1f77b4", "d", "-"),
]:
    yy = [ext["rolling_10yr"][w_][key] for w_ in wins]
    ax.plot(xm, yy, marker=mk, ls=ls, color=col, label=lbl, lw=1.6, ms=5)
for key, lbl, col, mk, ls in [
    ("SEP_core", "Cloud_cci SEP core (>680)", "#8c1d40", "o", "--"),
    ("SEP_wide", "Cloud_cci SEP wide (>680)", "#17becf", "s", "--"),
    ("Ext40",    "Cloud_cci 40°S–40°N",       "#2ca02c", "d", "--"),
]:
    yy = [sec["esacci_avhrr_pm"]["rolling_10yr"][w_]["CTP680"][key] for w_ in wins]
    ax.plot(xm, yy, marker=mk, ls=ls, color=col, label=lbl, lw=1.5, ms=4.5, alpha=0.9)
ax.axvline(2002.5, color="gray", ls=":", lw=1.1, label="2002 epoch split")
ax.set_xlabel("10-year window midpoint (year)")
ax.set_ylabel(r"$\partial R_{\rm low}/\partial{\rm EIS}$ (W m$^{-2}$ K$^{-1}$)")
ax.set_title("(b) Rolling 10-yr decadal stability (ISCCP-HGM vs Cloud_cci)")
ax.set_ylim(-6.15, -1.60)
ax.legend(fontsize=6.8, loc="lower left", ncol=2)
ax.grid(ls=":", alpha=0.5)
fig.savefig(f"{SUB}/figures/fig2_product_epoch_stability.png", dpi=150)
plt.close(fig)

# ---- Fig 3: Structural sensitivity, control ablation, EIV/IV & block-bootstrap convergence ----
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), constrained_layout=True)
ax = axes[0]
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

# ---- Fig 4: Independent cloud records (ESA Cloud_cci, ICOADS) & ISCCP 680 hPa artifact audit ----
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), constrained_layout=True)

# Panel (a): Cloud-fraction EIS sensitivity (% K^-1) in SEP_core across epochs & records
ax = axes[0]
cf_items = [
    ("ICOADS_ship_cldc_nobs>=5", "ICOADS ship\n(total)"),
    ("ESACCI_total_clt",         "Cloud_cci\n(total)"),
    ("ESACCI_low_unobsc_680",    "Cloud_cci\n(low >680)"),
    ("ISCCP_total_cldamt",       "ISCCP-HGM\n(total)"),
    ("ISCCP_low_unobsc_VISIR",   "ISCCP-HGM\n(low >680)"),
    ("ISCCP_low_IR_only",        "ISCCP-HGM\n(IR low)"),
]
xp = np.arange(len(cf_items))
bw = 0.34
e1_v = [sec["icoads_vs_sat_cf"][k]["SEP_core"]["beta_e1"] for k, _ in cf_items]
e2_v = [sec["icoads_vs_sat_cf"][k]["SEP_core"]["beta_e2"] for k, _ in cf_items]
e1_se = [1.96 * sec["icoads_vs_sat_cf"][k]["SEP_core"]["by_bl"]["bl=12"]["se_e1"] for k, _ in cf_items]
e2_se = [1.96 * sec["icoads_vs_sat_cf"][k]["SEP_core"]["by_bl"]["bl=12"]["se_e2"] for k, _ in cf_items]
ax.bar(xp - bw/2, e1_v, width=bw, color="#5c8ab8", label="1983–2002", yerr=e1_se, capsize=2, error_kw={"lw": 0.8})
ax.bar(xp + bw/2, e2_v, width=bw, color="#d65f5f", label="2002–2016/17", yerr=e2_se, capsize=2, error_kw={"lw": 0.8})
for i, (k, _) in enumerate(cf_items):
    z = sec["icoads_vs_sat_cf"][k]["SEP_core"]["by_bl"]["bl=12"]["z_score"]
    ymax = max(e1_v[i] + e1_se[i], e2_v[i] + e2_se[i]) + 0.10
    ax.text(i, ymax, f"z={z:+.2f}", ha="center", va="bottom", fontsize=6.7,
            fontweight="bold" if abs(z) >= 3.0 else "normal",
            color="#a50f15" if abs(z) >= 3.0 else "0.25")
ax.set_xticks(xp); ax.set_xticklabels([l for _, l in cf_items], fontsize=7.0)
ax.set_ylabel(r"$\partial {\rm CF}/\partial {\rm EIS}$ (% K$^{-1}$)")
ax.set_title("(a) SEP core CF sensitivity (95% boot CI)")
ax.set_ylim(0, 5.4)
ax.legend(fontsize=7.5, loc="upper left")
ax.grid(axis="y", ls=":", alpha=0.5)

# Panel (b): Annual SEP_core ISCCP Low (>680) vs Mid (440-680) boundary swap vs Low+Mid & ICOADS
ax = axes[1]
ann = sec["isccp_artifacts"]["sep_core_annual_levels"]
yrs = np.array([int(y) for y in sorted(ann.keys())])
low_y = [ann[str(y)]["low_gt680"] for y in yrs]
mid_y = [ann[str(y)]["mid_440_680"] for y in yrs]
lm_y  = [ann[str(y)]["low_plus_mid"] for y in yrs]
ico_y = [ann[str(y)]["icoads_cldc"] for y in yrs]
ax.plot(yrs, lm_y,  "-k", lw=1.6, label="ISCCP Low+Mid (>440)")
ax.plot(yrs, ico_y, "--", color="#2ca02c", lw=1.3, label="ICOADS ship total")
ax.plot(yrs, low_y, "-o", color="#d62728", lw=1.4, ms=3, label="ISCCP Low (>680)")
ax.plot(yrs, mid_y, "-s", color="#1f77b4", lw=1.4, ms=3, label="ISCCP Mid (440–680)")
ax.axvspan(1989, 1994.5, color="orange", alpha=0.12, label="GOES-7 solo / Pinatubo")
ax.axvspan(2010, 2015, color="purple", alpha=0.10, label="2010–15 CTP swap")
ax.set_xlabel("Year")
ax.set_ylabel("SEP core mean cloud cover (%)")
ax.set_title("(b) ISCCP 680 hPa CTP-boundary swaps")
ax.legend(fontsize=6.3, loc="lower left", ncol=2, framealpha=0.92)
ax.set_ylim(-6, 84)
ax.grid(ls=":", alpha=0.5)

# Panel (c): GOES-era SEP_core sensitivity vs piecewise control & ESA Cloud_cci
ax = axes[2]
eras = ["1983_1988", "1989_1994", "1995_2002", "2003_2009", "2010_2017"]
elbls = ["83–88\nGOES5/6", "89–94\nGOES7 solo", "95–02\nGOES8–10", "03–09\nGOES10–12", "10–17\nGOES13/15"]
evals = [sec["isccp_artifacts"]["per_goes_era_sep"][e]["SEP_core"] for e in eras]
xe = np.arange(len(eras))
cols_e = ["#5c8ab8", "#e6550d", "#5c8ab8", "#d65f5f", "#d65f5f"]
ax.bar(xe, evals, width=0.55, color=cols_e, edgecolor="k", lw=0.5)
for i, v in enumerate(evals):
    ax.text(i, v + 0.14, f"{v:.2f}", ha="center", va="bottom", fontsize=7.5, color="white", fontweight="bold")
# Overlay Cloud_cci full & Myers 4-prod mean
cci_full = sec["esacci_avhrr_pm"]["summary_cellmean"]["CTP680"]["ncep1_full_1983_2016"]["SEP_core"]["net"]
myr_mean = myr["regions"]["SEP_core_10_30S_70_100W"]["cross_product"]["mean"]
ax.axhline(cci_full, color="#17becf", ls="--", lw=1.4, label=f"Cloud_cci 83–16 ({cci_full:.2f})")
ax.axhline(myr_mean, color="k", ls=":", lw=1.3, label=f"4-product mean ({myr_mean:.2f})")
ax.set_xticks(xe); ax.set_xticklabels(elbls, fontsize=7.0)
ax.set_ylabel(r"$\partial R_{\rm low}/\partial{\rm EIS}$ (W m$^{-2}$ K$^{-1}$)")
ax.set_title("(c) ISCCP-HGM SEP core by GOES era")
ax.set_ylim(-5.1, 0.0)
ax.legend(fontsize=7.3, loc="lower right")
ax.grid(axis="y", ls=":", alpha=0.5)

fig.savefig(f"{SUB}/figures/fig4_second_records_and_artifacts.png", dpi=150)
plt.close(fig)

# ---- Fig 5: Scott et al. (2020) dynamical cloud regimes & multi-reanalysis 2SLS/IV EIV ----
fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.5), constrained_layout=True)

# Panel (a): Dynamical cloud-regime stratification (reconciling Scott et al. 2020)
ax = axes[0]
dregs = [
    ("Subtropical_Sc_Dyn",    "Subtrop. Sc\n(EIS≥3, ω≥0)"),
    ("Subtropical_Sc_5Decks", "5 Sc Decks\n(combined)"),
    ("Trade_Cumulus",         "Trade Cu\n(EIS<3, ω≥0)"),
    ("Tropical_Ascent",       "Trop. Ascent\n(ω<0)"),
    ("Midlatitude_NH",        "Midlat. NH\n(30–60°N)"),
    ("Southern_Ocean",        "S. Ocean\n(30–60°S)"),
]
xr = np.arange(len(dregs))
wr = 0.135
myr_m = [reg["dynamical_regimes"][k]["myers"]["mean"] for k, _ in dregs]
myr_s = [reg["dynamical_regimes"][k]["myers"]["sd"] for k, _ in dregs]
i1_v  = [reg["dynamical_regimes"][k]["isccp_panel_diff"]["e1"] for k, _ in dregs]
i2_v  = [reg["dynamical_regimes"][k]["isccp_panel_diff"]["e2"] for k, _ in dregs]
c1_v  = [reg["dynamical_regimes"][k]["esacci680_panel_diff"]["e1"] for k, _ in dregs]
c2_v  = [reg["dynamical_regimes"][k]["esacci680_panel_diff"]["e2"] for k, _ in dregs]

ax.bar(xr - 2.0*wr, myr_m, width=wr, color="#4d4d4d", yerr=myr_s, capsize=2, error_kw={"lw": 0.7}, label="4-prod Myers (mean±SD)")
ax.bar(xr - 1.0*wr, i1_v,  width=wr, color="#8c564b", hatch="//", edgecolor="k", lw=0.4, label="ISCCP-HGM 83–02")
ax.bar(xr + 0.0*wr, i2_v,  width=wr, color="#d62728", edgecolor="k", lw=0.4, label="ISCCP-HGM 02–17")
ax.bar(xr + 1.0*wr, c1_v,  width=wr, color="#7f7f7f", hatch="//", edgecolor="k", lw=0.4, label="Cloud_cci 83–02")
ax.bar(xr + 2.0*wr, c2_v,  width=wr, color="#17becf", edgecolor="k", lw=0.4, label="Cloud_cci 02–16")
for idx, (k, _) in enumerate(dregs):
    zi = reg["dynamical_regimes"][k]["isccp_panel_diff"]["z12"]
    zc = reg["dynamical_regimes"][k]["esacci680_panel_diff"]["z12"]
    ymin = min(myr_m[idx] - myr_s[idx], i1_v[idx], i2_v[idx], c1_v[idx], c2_v[idx]) - 0.14
    ax.text(idx, ymin, f"z={zi:+.1f}/{zc:+.1f}", ha="center", va="top", fontsize=6.4, color="0.2")
ax.axhline(0, color="k", lw=0.7)
ax.set_xticks(xr); ax.set_xticklabels([l for _, l in dregs], fontsize=7.2)
ax.set_ylabel(r"$\partial R_{\rm low}/\partial{\rm EIS}$ (W m$^{-2}$ K$^{-1}$)")
ax.set_title("(a) Dynamical cloud regimes (ISCCP / Cloud_cci epoch z)")
ax.set_ylim(-4.65, 0.1)
ax.legend(fontsize=6.7, ncol=2, loc="lower right")
ax.grid(axis="y", ls=":", alpha=0.5)

# Panel (b): Multi-reanalysis 2SLS/IV EIV amplification (NCEP-1 <- NCEP-2 vs 20CRv2c) across 2 sensors
ax = axes[1]
iv_regs = [("SEP_core", "SEP core"), ("SEP_wide", "SEP wide"), ("Trop30", "30°S–30°N"), ("Ext40", "40°S–40°N"), ("Glob60", "60°S–60°N")]
xi = np.arange(len(iv_regs))
wi = 0.13
# ISCCP: OLS, N1<-N2, N1<-20CR(EIS)+N2; Cloud_cci: OLS, N1<-N2, N1<-20CR(EIS)+N2
isc_ols = [reg["reanalysis_20crv2c"]["iv_n1_by_20crv2c"]["ISCCP_HGM"][k]["eis_20cr_other_n2"]["ols"] for k, _ in iv_regs]
isc_n2  = [res["eiv_2sls"][{"SEP_core":"SEP_core_10_30S_70_100W","SEP_wide":"SEP_wide_10_30S_70_110W","Trop30":"Tropics_30S_30N","Ext40":"ExtTropics_40S_40N","Glob60":"NearGlobal_60S_60N"}[k]]["n1_iv_by_n2_eis"] for k, _ in iv_regs]
isc_20  = [reg["reanalysis_20crv2c"]["iv_n1_by_20crv2c"]["ISCCP_HGM"][k]["eis_20cr_other_n2"]["iv"] for k, _ in iv_regs]
isc_20e = [1.96*reg["reanalysis_20crv2c"]["iv_n1_by_20crv2c"]["ISCCP_HGM"][k]["eis_20cr_other_n2"]["iv_se_bl12"] for k, _ in iv_regs]
cci_ols = [reg["reanalysis_20crv2c"]["iv_n1_by_20crv2c"]["ESACCI_AVHRR_PM_680"][k]["eis_20cr_other_n2"]["ols"] for k, _ in iv_regs]
cci_n2  = [reg["esacci_aerosol_and_iv"]["iv_n1_by_n2"][k]["ersst"]["iv"] for k, _ in iv_regs]
cci_20  = [reg["reanalysis_20crv2c"]["iv_n1_by_20crv2c"]["ESACCI_AVHRR_PM_680"][k]["eis_20cr_other_n2"]["iv"] for k, _ in iv_regs]
cci_20e = [1.96*reg["reanalysis_20crv2c"]["iv_n1_by_20crv2c"]["ESACCI_AVHRR_PM_680"][k]["eis_20cr_other_n2"]["iv_se_bl12"] for k, _ in iv_regs]

ax.bar(xi - 2.5*wi, isc_ols, width=wi, color="#fcae91", edgecolor="k", lw=0.35, label="ISCCP OLS (NCEP-1)")
ax.bar(xi - 1.5*wi, isc_n2,  width=wi, color="#fb6a4a", edgecolor="k", lw=0.35, label="ISCCP IV (N1←N2)")
ax.bar(xi - 0.5*wi, isc_20,  width=wi, color="#a50f15", edgecolor="k", lw=0.35, yerr=isc_20e, capsize=1.5, error_kw={"lw": 0.6}, label="ISCCP IV (EIS←20CRv2c)")
ax.bar(xi + 0.5*wi, cci_ols, width=wi, color="#bdd7e7", edgecolor="k", lw=0.35, label="Cloud_cci OLS (NCEP-1)")
ax.bar(xi + 1.5*wi, cci_n2,  width=wi, color="#6baed6", edgecolor="k", lw=0.35, label="Cloud_cci IV (N1←N2)")
ax.bar(xi + 2.5*wi, cci_20,  width=wi, color="#08519c", edgecolor="k", lw=0.35, yerr=cci_20e, capsize=1.5, error_kw={"lw": 0.6}, label="Cloud_cci IV (EIS←20CRv2c)")
ax.axhline(0, color="k", lw=0.7)
ax.set_xticks(xi); ax.set_xticklabels([l for _, l in iv_regs], fontsize=7.8)
ax.set_ylabel(r"$\partial R_{\rm low}/\partial{\rm EIS}$ (W m$^{-2}$ K$^{-1}$)")
ax.set_title("(b) Cross-reanalysis 2SLS/IV de-attenuation (2 sensors)")
ax.set_ylim(-7.6, 0.1)
ax.legend(fontsize=6.6, ncol=2, loc="lower right")
ax.grid(axis="y", ls=":", alpha=0.5)

fig.savefig(f"{SUB}/figures/fig5_regimes_and_eiv.png", dpi=150)
plt.close(fig)

print(f"Saved 5 figures to {SUB}/figures/")
