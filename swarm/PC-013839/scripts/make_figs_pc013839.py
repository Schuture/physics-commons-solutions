#!/usr/bin/env python3
"""Generate publication-quality diagnostic figures for PC-013839."""
import os, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_HERE = os.path.dirname(os.path.abspath(__file__))
_SUB = os.path.dirname(_HERE)
_DATA = os.path.join(_SUB, "data")
_OUT = os.path.join(_SUB, "outputs")
_FIG = os.path.join(_SUB, "figures")
os.makedirs(_FIG, exist_ok=True)

res  = json.load(open(os.path.join(_OUT, "pc013839_results.json")))
boot = json.load(open(os.path.join(_OUT, "pc013839_boot.json")))
mp   = np.load(os.path.join(_OUT, "pc013839_maps.npz"))
aot  = np.load(os.path.join(_DATA, "avhrr_aot_5deg.npz"))
nd   = np.load(os.path.join(_DATA, "modis_nd_5deg.npz"))

plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "figure.dpi": 150})
lat, lon = mp["lat"], mp["lon"]
LAT2, LON2 = np.meshgrid(lat, lon, indexing="ij")
W2 = np.cos(np.deg2rad(LAT2))
OCN = mp["ocean_frac"] >= 0.8

def ann_mean(arr, yrs, mask):
    m = mask & OCN
    ys = sorted(set(int(y) for y in yrs))
    out_y, out_v = [], []
    for y in ys:
        sel = yrs == y
        if sel.sum() < 6: continue
        a = np.nanmean(arr[sel], axis=0)
        ok = m & np.isfinite(a)
        if ok.sum() > 20:
            out_y.append(y)
            out_v.append(float((W2[ok]*a[ok]).sum()/W2[ok].sum()))
    return np.array(out_y), np.array(out_v)

# ---- Fig 1: 2003-2020 trend maps of ln(Nd), SST, EIS, and beta_lnNd ----
m60 = (lat >= -60) & (lat <= 60)
fig, axes = plt.subplots(2, 2, figsize=(11.5, 6.2), constrained_layout=True)
panels = [
    (r"MODIS $N_d$ (G18, 3.7 $\mu$m) trend 2003–2020 (%/dec)", mp["tr_nd_g18"][m60]*100, -20, 20, "RdBu_r", "% / decade"),
    (r"ERSSTv5 trend 2003–2020 (K/dec)", mp["t_sst"][m60], -0.6, 0.6, "RdBu_r", "K / decade"),
    (r"NCEP-1 EIS trend 2003–2020 (K/dec)", mp["t_eis"][m60], -1.0, 1.0, "RdBu_r", "K / decade"),
    (r"ISCCP $\partial R_{\rm low,SW}/\partial \ln N_d$ (6 meteo ctrl, 2003–17)", mp["b_nd_lu_sw"][m60], -30, 10, "RdBu_r", r"W m$^{-2}$ / ln $N_d$"),
]
for ax, (title, fld, vmin, vmax, cmap, cbl) in zip(axes.ravel(), panels):
    im = ax.pcolormesh(lon, lat[m60], fld, vmin=vmin, vmax=vmax, cmap=cmap, shading="auto")
    ax.axhline(40, color="k", ls="--", lw=0.8); ax.axhline(-40, color="k", ls="--", lw=0.8)
    cb = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.02); cb.set_label(cbl)
    ax.set_title(title); ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)")
fig.suptitle("Extended-Tropics (40°S–40°N) Trend Confounding & Aerosol-Cloud Sensitivity Maps", fontsize=11, fontweight="bold")
fig.savefig(os.path.join(_FIG, "fig1_trends_and_sensitivity.png"), dpi=150)
plt.close(fig)

# ---- Fig 2: Annual NH vs SH MODIS Nd (2003-2020) and AVHRR AOT artifact vs NH-SH (1983-2022) ----
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3), constrained_layout=True)
ax = axes[0]
for vkey, lbl, col, ls in [
    ("Nd_G18_37_A", "Aqua G18 (NH 0–40°N)", "#d62728", "-"),
    ("Nd_BR17_37_A", "Aqua BR17 (40°S–40°N)", "#1f77b4", "--"),
    ("Nd_G18_37_T", "Terra G18 (NH 0–40°N)", "#ff7f0e", ":"),
]:
    mask = (LAT2>=0)&(LAT2<=40) if "NH" in lbl else np.abs(LAT2)<=40
    yy, vv = ann_mean(nd[vkey], nd["years"], mask)
    ax.plot(yy, vv, color=col, ls=ls, lw=1.7, marker="o", ms=3, label=lbl)
yy, vv = ann_mean(nd["Nd_G18_37_A"], nd["years"], (LAT2>=-40)&(LAT2<=0))
ax.plot(yy, vv, color="#2ca02c", lw=1.7, marker="s", ms=3, label="Aqua G18 (SH 40°S–0°)")
ax.set_xlabel("Year"); ax.set_ylabel(r"$N_d$ (cm$^{-3}$)")
ax.set_title(r"(a) MODIS $N_d$ (Gryspeerdt et al. 2022): NH decline vs SH")
ax.legend(fontsize=7.5); ax.grid(ls=":", alpha=0.5)

ax = axes[1]
y1, anh = ann_mean(aot["aot_mean"], aot["years"], (LAT2>=0)&(LAT2<=40))
y2, ash = ann_mean(aot["aot_mean"], aot["years"], (LAT2>=-40)&(LAT2<=0))
ax.plot(y1, anh, color="#d62728", lw=1.3, alpha=0.8, label="Raw AVHRR AOT NH 0–40°N")
ax.plot(y2, ash, color="#2ca02c", lw=1.3, alpha=0.8, label="Raw AVHRR AOT SH 40°S–0°")
ax.plot(y1, anh - ash, color="k", lw=2.0, label="Drift-canceled NH − SH")
ax.axvspan(1991.4, 1993.9, color="gray", alpha=0.2, label="Pinatubo (masked)")
ax.axvspan(2003, 2022, color="#1f77b4", alpha=0.07)
ax.set_xlabel("Year"); ax.set_ylabel("AOT (0.65 µm)")
ax.set_title("(b) AVHRR-AOT v04r00 sensor drift vs NH−SH difference")
ax.legend(fontsize=7.3, loc="upper right"); ax.grid(ls=":", alpha=0.5)
fig.savefig(os.path.join(_FIG, "fig2_nd_and_avhrr_timeseries.png"), dpi=150)
plt.close(fig)

# ---- Fig 3: Corrected Ma et al. (2026) low-cloud feedback across ALL routes & 90% CI overlap ----
fig, ax = plt.subplots(figsize=(9.8, 5.7), constrained_layout=True)
sc = res["ma2026_benchmark_test"]["scenarios"]
b_ols = boot["ma_bench_boot"]["low"]["OLS"]
b_iv  = boot["ma_bench_boot"]["low"]["Terra_IV"]

rows = [
    ("Park & Soden (2025) regr.",                  sc["ParkSoden2025_regr_via_YuanT1"], False),
    ("Ceppi et al. (2026) aer (0.03, glob)",       sc["Ceppi2026_glob_0.03±0.03"], False),
    ("Ceppi et al. (2026) aer → 40°S–40°N ocn",    sc["Ceppi2026_to_40S40N_ocn"], False),
    ("Route 1: ISCCP × MODIS Nd (panel OLS, Net)", dict(corr_low_mean=b_ols["corr_mean"], corr_low_p05=b_ols["p05"], corr_low_p95=b_ols["p95"], overlaps_ma_hist_90=b_ols["overlaps_90"], z_vs_ma_hist=b_ols["z"]), False),
    ("Route 1: ISCCP × MODIS Nd (Terra-IV, Net)",  dict(corr_low_mean=b_iv["corr_mean"], corr_low_p05=b_iv["p05"], corr_low_p95=b_iv["p95"], overlaps_ma_hist_90=b_iv["overlaps_90"], z_vs_ma_hist=b_iv["z"]), False),
    ("Route 2: AVHRR NH−SH Nd-med (EIV)",          sc["Route2_drift_canc_AVHRR_med_EIV"], False),
    ("Route 3: Twomey only (T_atm=0.65)",          sc["Route3_Twomey_only_40S40N_ocn"], False),
    ("Route 3: Twomey + LWP adj. (−0.15)",         sc["Route3_Twomey_LWP_neg015_40S40N"], False),
    ("Route 3: Twomey + emp. ISCCP LWP/CF",        sc["Route3_Twomey_emp_LWP_CF_eiv"], False),
    ("Hodnebrog RFMIP models (0.15, glob)",        sc["RFMIP_Hodnebrog_glob_0.15"], False),
    ("Yuan et al. (2026) → 40°S–40°N all",         sc["Yuan2026_0.33_scaled_40S40N_all"], False),
    ("Yuan et al. (2026) → 40°S–40°N ocn",         sc["Yuan2026_0.33_scaled_40S40N_ocn"], False),
    ("Ceppi et al. (2026) GHG adj. alone (0.05)",  sc["Ceppi2026_GHG_adj_alone_0.05"], True),
    ("Ceppi et al. (2026) AER + GHG (0.08)",       sc["Ceppi2026_AER+GHG_0.08"], True),
]
ax.axvspan(0.56-0.47, 0.56+0.47, color="#2ca02c", alpha=0.14, label="Ma et al. (2026) hist. constrained 90% CI (0.56 ± 0.47)")
ax.axvline(0.56, color="#2ca02c", lw=1.2, ls="--")
ax.axvspan(0.49-0.10, 0.49+0.10, color="gray", alpha=0.20, label="Ma et al. (2026) uncorrected obs. (0.49 ± 0.10)")
ax.axvline(0.49, color="k", lw=1.0, ls=":")

yp = np.arange(len(rows))[::-1]
for idx, (lbl, e, is_ghg) in enumerate(rows):
    y = yp[idx]
    col = "#9467bd" if is_ghg else ("#1f77b4" if e["overlaps_ma_hist_90"] else "#d62728")
    ax.errorbar(e["corr_low_mean"], y,
                xerr=[[e["corr_low_mean"]-e["corr_low_p05"]], [e["corr_low_p95"]-e["corr_low_mean"]]],
                fmt="o", color=col, ms=5.5, capsize=3, lw=1.5)
    ax.text(e["corr_low_p95"] + 0.08, y, f"{e['corr_low_mean']:+.2f} (z={e['z_vs_ma_hist']:+.1f})", va="center", fontsize=6.9, color=col)

ax.axvline(0, color="k", lw=0.6)
ax.set_yticks(yp); ax.set_yticklabels([x[0] for x in rows], fontsize=8)
ax.set_xlabel(r"Implied warming-driven 40°S–40°N low-cloud feedback (W m$^{-2}$ K$^{-1}$, 90% CI)")
ax.set_title(r"Ma et al. (2026) Low-Cloud Benchmark After Removing Aerosol (or GHG) Adjustments ($\Delta T = 0.136$ K/dec)", fontsize=9.8)
ax.set_xlim(-3.75, 2.15)
ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.48, -0.14), ncol=2, frameon=True)
ax.grid(axis="x", ls=":", alpha=0.5)
fig.savefig(os.path.join(_FIG, "fig3_ma2026_benchmark_test.png"), dpi=150)
plt.close(fig)
print(f"Saved 3 figures to {_FIG}/")
