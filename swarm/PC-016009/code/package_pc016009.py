#!/usr/bin/env python3
"""Extract compact CSV/NPZ time series, summary stats, and 4 publication-grade figures for PC-016009."""
import json, os, shutil, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.abspath(".tmp/cgenie"))
import cgenie_runner as cg

RUNS = os.path.abspath(".tmp/cgenie/runs")
OUT = os.path.abspath("submission/PC-016009")
DATA_OUT = os.path.join(OUT, "data")
FIG_OUT = os.path.join(OUT, "figures")
os.makedirs(DATA_OUT, exist_ok=True)
os.makedirs(FIG_OUT, exist_ok=True)

def load_bundle(name):
    d = os.path.join(RUNS, name)
    if not os.path.isdir(d) or not os.path.exists(os.path.join(d, "goldstein", "rst.opsit")):
        return None
    ops = cg.load_opsit(d)
    air = cg.load_airt(d)
    sic = cg.load_sic(d)
    areas, flx = cg.load_flux(d)
    if len(ops) < 2 or len(air) < 2 or len(sic) < 2 or len(flx) < 2:
        return None
    # Align all diagnostics onto ops[:, 0] (handles spin_pi/spin_off where rst.airt used itstp_yr=50 vs opsit itstp_yr=10)
    t = ops[:, 0]
    def align(arr):
        out = np.empty((len(t), arr.shape[1]))
        out[:, 0] = t
        for c in range(1, arr.shape[1]):
            out[:, c] = np.interp(t, arr[:, 0], arr[:, c])
        return out
    return dict(name=name, ops=ops, air=align(air), sic=align(sic), flx=align(flx), areas=areas)

def concat_bundles(b1, b2, offset_yr=None):
    if b1 is None or b2 is None:
        return b1 or b2
    if offset_yr is None:
        offset_yr = b1["ops"][-1, 0]
    out = {}
    for k in ["ops", "air", "sic", "flx"]:
        a = b1[k].copy()
        b = b2[k].copy()
        b[:, 0] += offset_yr
        out[k] = np.vstack([a, b])
    out["areas"] = b1["areas"]
    out["name"] = b1["name"] + "+" + b2["name"]
    return out

def save_csv(b, fname):
    if b is None:
        return
    # Columns: yr, pac_min, pac_max, atl_min, atl_max, j_max, k_max, T_NH, T_SH, GMST_eq, NH_ice_vol_m3, NH_ice_area_m2, fw_glob_Sv, fw_atl_Sv, fx_glob_PW, fx_atl_PW
    gmst = 0.5 * (b["air"][:, 1] + b["air"][:, 2])
    mat = np.column_stack([
        b["ops"][:, 0], b["ops"][:, 1], b["ops"][:, 2], b["ops"][:, 3], b["ops"][:, 4],
        b["ops"][:, 5], b["ops"][:, 6],
        b["air"][:, 1], b["air"][:, 2], gmst,
        b["sic"][:, 1], b["sic"][:, 3],
        b["flx"][:, 1], b["flx"][:, 2], b["flx"][:, 6], b["flx"][:, 7],
    ])
    hdr = "yr,pac_min_Sv,pac_max_Sv,atl_min_Sv,atl_max_Sv,j_max,k_max,T_NH_C,T_SH_C,GMST_C,NH_ice_vol_m3,NH_ice_area_m2,fw_glob_Sv,fw_atl_Sv,fx_glob_PW,fx_atl_PW"
    np.savetxt(os.path.join(DATA_OUT, fname), mat, delimiter=",", header=hdr, comments="", fmt="%.6g")

# Load runs
raw_names = [
    "spin_pi", "spin_off",
    "co2_8x_fwf1", "co2_16x_fwf1", "co2_4x_fwf1_off",
    "test_4xco2", "test_4xco2_srm",
    "fwf_0p7_on", "fwf_0p7_off", "fwf_0p7_off_ext", "fwf_0p7_4x",
    "fwf_0p65_on", "ctrl_0p65_on_ext", "fwf_0p65_off", "ctrl_0p65_off_ext",
    "fwf_0p65_2x", "ctrl_0p65_2x_ext", "fwf_0p65_3x",
    "fwf_0p65_4x", "ctrl_0p65_4x_ext",
    "fwf_0p4_on", "fwf_0p4_off",
    "srm_0p65_4x_eq", "pc09_0p65_4x_tau0", "pc09_0p65_4x_co2step", "pc09_0p65_4x_tau200",
    "pc09_0p65_4x_tau100", "pc09_0p65_2x_tau0", "conv_0p65_4x_tau0_dt2",
]
R = {k: load_bundle(k) for k in raw_names}

# Build concatenated continuous series
S = {
    "spin_pi": R["spin_pi"],
    "spin_off": R["spin_off"],
    "fwf1_co2_4x": R["test_4xco2"],
    "fwf1_co2_4x_srm": R["test_4xco2_srm"],
    "fwf1_co2_8x": R["co2_8x_fwf1"],
    "fwf1_co2_16x": R["co2_16x_fwf1"],
    "fwf1_co2_4x_hosed": R["co2_4x_fwf1_off"],
    "fwf0p7_on": R["fwf_0p7_on"],
    "fwf0p7_off": concat_bundles(R["fwf_0p7_off"], R["fwf_0p7_off_ext"]),
    "fwf0p7_4x": R["fwf_0p7_4x"],
    "fwf0p65_on": concat_bundles(R["fwf_0p65_on"], R["ctrl_0p65_on_ext"]),
    "fwf0p65_off": concat_bundles(R["fwf_0p65_off"], R["ctrl_0p65_off_ext"]),
    "fwf0p65_2x": concat_bundles(R["fwf_0p65_2x"], R["ctrl_0p65_2x_ext"]),
    "fwf0p65_3x": R["fwf_0p65_3x"],
    "fwf0p65_4x_from_spinpi": concat_bundles(R["fwf_0p65_4x"], R["ctrl_0p65_4x_ext"]),
    "fwf0p4_on": R["fwf_0p4_on"],
    "fwf0p4_off": R["fwf_0p4_off"],
    "srm_0p65_4x_eq": R["srm_0p65_4x_eq"],
    "pc09_0p65_4x_tau0": R["pc09_0p65_4x_tau0"],
    "pc09_0p65_4x_co2step": R["pc09_0p65_4x_co2step"],
    "pc09_0p65_4x_tau200": R["pc09_0p65_4x_tau200"],
    "pc09_0p65_4x_tau100": R["pc09_0p65_4x_tau100"],
    "pc09_0p65_2x_tau0": R["pc09_0p65_2x_tau0"],
    "conv_0p65_4x_tau0_dt2": R["conv_0p65_4x_tau0_dt2"],
}

summary = {}
for k, b in S.items():
    if b is None:
        continue
    save_csv(b, f"{k}.csv")
    yr = b["ops"][:, 0]
    amoc = b["ops"][:, 4]
    amin = b["ops"][:, 3]
    gmst = 0.5 * (b["air"][:, 1] + b["air"][:, 2])
    def cross_yr(thr):
        idx = np.where(amoc <= thr)[0]
        if len(idx) == 0:
            return None
        i = idx[0]
        if i == 0:
            return float(yr[0])
        # linear interpolation
        f = (thr - amoc[i - 1]) / (amoc[i] - amoc[i - 1])
        return float(yr[i - 1] + f * (yr[i] - yr[i - 1]))
    summary[k] = {
        "n_pts": int(len(yr)),
        "yr_start": float(yr[0]),
        "yr_end": float(yr[-1]),
        "amoc_first_Sv": float(amoc[0]),
        "amoc_min_Sv": float(np.min(amoc)),
        "amoc_end_Sv": float(amoc[-1]),
        "atl_min_end_Sv": float(amin[-1]),
        "j_end": int(b["ops"][-1, 5]),
        "k_end": int(b["ops"][-1, 6]),
        "T_NH_end_C": float(b["air"][-1, 1]),
        "T_SH_end_C": float(b["air"][-1, 2]),
        "GMST_end_C": float(gmst[-1]),
        "NH_ice_vol_end_1e12m3": float(b["sic"][-1, 1] / 1e12),
        "NH_ice_area_end_1e12m2": float(b["sic"][-1, 3] / 1e12),
        "fw_atl_end_Sv": float(b["flx"][-1, 2]),
        "fx_atl_end_PW": float(b["flx"][-1, 7]),
        "t_cross_10Sv": cross_yr(10.0),
        "t_cross_8Sv": cross_yr(8.0),
        "t_cross_6Sv": cross_yr(6.0),
        "t_cross_4Sv": cross_yr(4.0),
    }

with open(os.path.join(DATA_OUT, "summary.json"), "w") as f:
    json.dump(summary, f, indent=2)

# Styling
plt.rcParams.update({
    "font.size": 10, "axes.grid": True, "grid.alpha": 0.28,
    "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 160,
})

# FIG 1: scl_fwf regime map & bistability proof at 278 ppm
fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4))
ax = axes[0]
for key, lbl, col, ls in [
    ("spin_pi", "scl_fwf=1.00 ON", "#1f77b4", "-"),
    ("spin_off", "scl_fwf=1.00 hosed→recovers", "#1f77b4", "--"),
    ("fwf0p7_on", "scl_fwf=0.70 ON", "#2ca02c", "-"),
    ("fwf0p7_off", "scl_fwf=0.70 OFF (1,500 yr)", "#2ca02c", "--"),
    ("fwf0p65_on", "scl_fwf=0.65 ON", "#d62728", "-"),
    ("fwf0p65_off", "scl_fwf=0.65 OFF", "#d62728", "--"),
    ("fwf0p4_on", "scl_fwf=0.40 ON (unstable)", "#9467bd", "-"),
    ("fwf0p4_off", "scl_fwf=0.40 OFF", "#9467bd", "--"),
]:
    b = S.get(key)
    if b is not None:
        ax.plot(b["ops"][:, 0], b["ops"][:, 4], color=col, ls=ls, lw=1.9, label=lbl)
ax.set_xlabel("Model year")
ax.set_ylabel("AMOC max [Sv] (Atl_max)")
ax.set_title("A. Pre-industrial (278 ppm) bistability by scl_fwf")
ax.set_ylim(-0.5, 17.5)
ax.legend(fontsize=7.6, loc="center right", framealpha=0.9)

ax = axes[1]
fwf_vals = [0.40, 0.65, 0.70, 1.00]
on_end = [S["fwf0p4_on"]["ops"][-1, 4], S["fwf0p65_on"]["ops"][-1, 4],
          S["fwf0p7_on"]["ops"][-1, 4], S["spin_pi"]["ops"][-1, 4]]
off_end = [S["fwf0p4_off"]["ops"][-1, 4], S["fwf0p65_off"]["ops"][-1, 4],
           S["fwf0p7_off"]["ops"][-1, 4], S["spin_off"]["ops"][-1, 4]]
ax.axvspan(0.60, 0.76, color="#ffebcc", alpha=0.7, label="Confirmed bistable band tested")
ax.plot(fwf_vals, on_end, "o-", color="#1f77b4", lw=2, ms=7, label="Strong (ON) branch end state")
ax.plot(fwf_vals, off_end, "s--", color="#d62728", lw=2, ms=7, label="Post-hosing (OFF) end state")
ax.annotate("unstable ON\n(drifting down)", xy=(0.40, on_end[0]), xytext=(0.43, 8.8),
            arrowprops=dict(arrowstyle="->", lw=1), fontsize=8)
ax.annotate("monostable\n(recovers in ~1,200 yr)", xy=(1.00, off_end[-1]), xytext=(0.76, 12.2),
            arrowprops=dict(arrowstyle="->", lw=1), fontsize=8)
ax.set_xlabel("Freshwater-adjustment scale scl_fwf")
ax.set_ylabel("AMOC max [Sv]")
ax.set_title("B. Bistability window in cGENIE worbe2 (278 ppm)")
ax.set_xlim(0.35, 1.06)
ax.set_ylim(0, 18)
ax.legend(fontsize=8, loc="lower right", framealpha=0.9)
fig.tight_layout()
fig.savefig(os.path.join(FIG_OUT, "fig1_bistability_fwf.png"), bbox_inches="tight")
plt.close(fig)

# FIG 2: CO2 forcing response & SRM calibration at scl_fwf=0.65 and 1.00
fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4))
ax = axes[0]
for key, lbl, col, ls in [
    ("fwf0p65_on", "0.65 | 1×CO2 (278 ppm) ON", "#1f77b4", "-"),
    ("fwf0p65_off", "0.65 | 1×CO2 (278 ppm) OFF", "#1f77b4", ":"),
    ("srm_0p65_4x_eq", "0.65 | 4×CO2 + SRM (S=1322.3)", "#2ca02c", "-"),
    ("fwf0p65_2x", "0.65 | 2×CO2 (556 ppm)", "#ff7f0e", "-"),
    ("fwf0p65_3x", "0.65 | 3×CO2 (834 ppm)", "#d62728", "-"),
    ("fwf0p65_4x_from_spinpi", "0.65 | 4×CO2 (1112 ppm)", "#7f0000", "-"),
    ("fwf1_co2_4x", "1.00 | 4×CO2 (1112 ppm)", "#7f7f7f", "--"),
    ("fwf1_co2_8x", "1.00 | 8×CO2 (2224 ppm)", "#444444", ":"),
]:
    b = S.get(key)
    if b is not None:
        ax.plot(b["ops"][:, 0], b["ops"][:, 4], color=col, ls=ls, lw=1.9, label=lbl)
ax.set_xlabel("Model year")
ax.set_ylabel("AMOC max [Sv]")
ax.set_title("A. CO2-driven collapse (scl_fwf=0.65) vs monostable (1.00)")
ax.set_xlim(0, 1480)
ax.set_ylim(1.5, 16.5)
ax.legend(fontsize=7.3, loc="upper right", framealpha=0.9)

ax = axes[1]
for key, lbl, col, ls in [
    ("fwf0p65_on", "0.65 | 1×CO2 (278 ppm) ON", "#1f77b4", "-"),
    ("srm_0p65_4x_eq", "0.65 | 4×CO2 + SRM (S=1322.3)", "#2ca02c", "-"),
    ("fwf0p65_2x", "0.65 | 2×CO2 (556 ppm)", "#ff7f0e", "-"),
    ("fwf0p65_3x", "0.65 | 3×CO2 (834 ppm)", "#d62728", "-"),
    ("fwf0p65_4x_from_spinpi", "0.65 | 4×CO2 (1112 ppm)", "#7f0000", "-"),
    ("fwf1_co2_4x_srm", "1.00 | 4×CO2 + SRM (S=1322.3)", "#17becf", "--"),
]:
    b = S.get(key)
    if b is not None:
        gmst = 0.5 * (b["air"][:, 1] + b["air"][:, 2])
        ax.plot(b["ops"][:, 0], gmst, color=col, ls=ls, lw=1.9, label=lbl)
ax.set_xlabel("Model year")
ax.set_ylabel("Mean air temperature 0.5*(T_NH + T_SH) [°C]")
ax.set_title("B. Radiative balance & SRM cancellation (ΔF_CO2=8.0 W/m²)")
ax.set_xlim(0, 1480)
ax.legend(fontsize=7.5, loc="center right", framealpha=0.9)
fig.tight_layout()
fig.savefig(os.path.join(FIG_OUT, "fig2_co2_collapse_and_srm_eq.png"), bbox_inches="tight")
plt.close(fig)

# FIG 3: Core PC-016009 — Abrupt SRM termination vs gradual phase-out vs matched CO2 step
fig, axes = plt.subplots(2, 2, figsize=(11.4, 7.6), sharex=True)
curves = [
    ("pc09_0p65_4x_tau0", "Abrupt SRM term. (τ=0 yr, 4×CO2, S:1322.3→1368)", "#d62728", "-"),
    ("conv_0p65_4x_tau0_dt2", "Abrupt SRM term. dt/2 check (nyear=192, 200 yr)", "#000000", "--"),
    ("pc09_0p65_4x_tau200", "Gradual SRM phase-out (τ=200 yr)", "#9467bd", "-"),
    ("pc09_0p65_4x_co2step", "Matched 4×CO2 step (S=1368 const., from 0.65 ON)", "#1f77b4", "--"),
    ("fwf0p65_4x_from_spinpi", "4×CO2 step from spin_pi (1.00→0.65)", "#17becf", ":"),
    ("srm_0p65_4x_eq", "SRM maintained (4×CO2, S=1322.3)", "#2ca02c", "-"),
]
for key, lbl, col, ls in curves:
    b = S.get(key)
    if b is None:
        continue
    yr = b["ops"][:, 0]
    axes[0, 0].plot(yr, b["ops"][:, 4], color=col, ls=ls, lw=2.0, label=lbl)
    axes[0, 1].plot(yr, 0.5 * (b["air"][:, 1] + b["air"][:, 2]), color=col, ls=ls, lw=2.0)
    axes[1, 0].plot(yr, b["sic"][:, 1] / 1e12, color=col, ls=ls, lw=2.0)
    axes[1, 1].plot(yr, b["flx"][:, 7], color=col, ls=ls, lw=2.0, label="fx_atl")
    # Also plot Atl_min faintly? Keep clean — plot Atlantic FW in twin or separate title
axes[0, 0].axhline(3.71, color="#555555", ls=":", lw=1.0, label="278 ppm OFF attractor (3.71 Sv)")
axes[0, 0].set_ylabel("AMOC max [Sv]")
axes[0, 0].set_title("A. Atlantic overturning (AMOC)")
axes[0, 0].set_ylim(1.8, 14.0)
axes[0, 0].legend(fontsize=7.3, loc="upper right", framealpha=0.92)

axes[0, 1].set_ylabel("0.5*(T_NH + T_SH) [°C]")
axes[0, 1].set_title("B. Global-mean surface air temperature")

axes[1, 0].set_xlabel("Years after forcing change")
axes[1, 0].set_ylabel("NH sea-ice volume [10¹² m³]")
axes[1, 0].set_title("C. Northern Hemisphere sea-ice volume")

axes[1, 1].set_xlabel("Years after forcing change")
axes[1, 1].set_ylabel("Atlantic net heat flux [PW] (+ into ocean)")
axes[1, 1].set_title("D. Atlantic surface heat flux (fx_atl)")

fig.suptitle("PC-016009: Abrupt SRM termination vs unmodified 4×CO2 warming (cGENIE worbe2, scl_fwf=0.65)", y=1.01, fontsize=11.5)
fig.tight_layout()
fig.savefig(os.path.join(FIG_OUT, "fig3_termination_vs_co2step.png"), bbox_inches="tight")
plt.close(fig)

# FIG 4: Reversed deep cell (Atl_min) & Atlantic FW flux + NH-SH bipolar contrast
fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3))
for key, lbl, col, ls in curves:
    b = S.get(key)
    if b is None:
        continue
    yr = b["ops"][:, 0]
    axes[0].plot(yr, b["ops"][:, 3], color=col, ls=ls, lw=2.0, label=lbl)
    axes[1].plot(yr, b["air"][:, 1] - b["air"][:, 2], color=col, ls=ls, lw=2.0, label=lbl)
axes[0].set_xlabel("Years after forcing change")
axes[0].set_ylabel("Atl_min [Sv] (deep reversed cell)")
axes[0].set_title("A. Deep Antarctic Bottom Water intrusion into Atlantic")
axes[0].legend(fontsize=7.3, loc="lower left", framealpha=0.92)

axes[1].set_xlabel("Years after forcing change")
axes[1].set_ylabel("T_NH − T_SH [°C]")
axes[1].set_title("B. Interhemispheric temperature contrast (bipolar seesaw)")
fig.tight_layout()
fig.savefig(os.path.join(FIG_OUT, "fig4_deep_reversal_and_seesaw.png"), bbox_inches="tight")
plt.close(fig)

print("Packaged CSVs & figures successfully. Key summary entries:")
for k in ["spin_pi", "spin_off", "fwf0p7_on", "fwf0p7_off", "fwf0p65_on", "fwf0p65_off",
          "fwf0p65_2x", "fwf0p65_3x", "fwf0p65_4x_from_spinpi", "srm_0p65_4x_eq",
          "pc09_0p65_4x_tau0", "pc09_0p65_4x_co2step", "pc09_0p65_4x_tau200"]:
    if k in summary:
        s = summary[k]
        print(f"  {k:24s} yr={s['yr_end']:6.0f} AMOC={s['amoc_first_Sv']:5.2f}->{s['amoc_end_Sv']:5.2f} "
              f"amin={s['atl_min_end_Sv']:6.2f} T={s['T_NH_end_C']:5.2f}/{s['T_SH_end_C']:5.2f} "
              f"t8={s['t_cross_8Sv']} t6={s['t_cross_6Sv']} t4={s['t_cross_4Sv']}")
