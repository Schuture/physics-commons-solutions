#!/usr/bin/env python3
"""Generate publication-quality figures and summary CSVs for PC-010553 submission."""
import os, glob
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(ROOT, "data")
OUT = os.environ.get("FIG_OUT_DIR", os.path.join(ROOT, "figures"))
os.makedirs(OUT, exist_ok=True)
def _find(rel_tmp, fname):
    p_data = os.path.join(DATA_DIR, fname)
    return p_data if os.path.exists(p_data) else rel_tmp
plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8,
    "figure.dpi": 160,
    "savefig.bbox": "tight",
})

# ---------- FIG 1: Triggering threshold & control ----------
if os.path.exists(".tmp/pond/suite1/u_g25_a005_ts.csv"):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))
    amps = [("u_g25_a005", "δh=15 km (5%)", "#4575b4"),
            ("u_g25_a010", "δh=30 km (10%)", "#74add1"),
            ("u_g25_a020", "δh=60 km (20%)", "#abd9e9"),
            ("u_g25_a030", "δh=90 km (30%)", "#fdae61"),
            ("u_g25_a045", "δh=135 km (45%)", "#f46d43"),
            ("u_g25_a060", "δh=180 km (60%)", "#d73027")]
    for name, lab, col in amps:
        p = _find(f".tmp/pond/suite1/{name}_ts.csv", f"{name}_ts.csv")
        if os.path.exists(p):
            df = pd.read_csv(p)
            ax1.plot(df["t_myr"], df["d_top_all_km"], color=col, lw=1.8, label=lab)
    for name, lab, col, ls in [
        ("u_nophase_a005", "δh=15 km, NO 660 phase", "black", "--"),
        ("g1e9_seed000",   "Gaussian pond, δh=0", "#1b7837", "-"),
    ]:
        p = _find(f".tmp/pond/suite1/{name}_ts.csv", f"{name}_ts.csv")
        if os.path.exists(p):
            df = pd.read_csv(p)
            ax1.plot(df["t_myr"], df["d_top_all_km"], color=col, lw=2.1, ls=ls, label=lab)
    ax1.axhline(660, color="gray", ls=":", lw=0.9)
    ax1.axhline(410, color="gray", ls=":", lw=0.9)
    ax1.axhline(120, color="brown", ls="-.", lw=0.9, label="LAB (120 km)")
    ax1.invert_yaxis()
    ax1.set_xlim(0, 6.0)
    ax1.set_ylim(690, 90)
    ax1.set_xlabel("Time (Myr)")
    ax1.set_ylabel("Shallowest pond-marker depth (km)")
    ax1.set_title("(a) Subcritical trapping vs. breakout across 660 km")
    ax1.legend(loc="lower right", frameon=True, ncol=1, fontsize=7.3)
    ax1.grid(alpha=0.25)

    s1 = pd.read_csv(_find(".tmp/pond/suite1_summary.csv", "suite1_summary.csv"))
    ua = s1[s1["name"].str.startswith("u_g25_a")].copy()
    ua["dh_km"] = ua["name"].str[-3:].astype(float) * 3.0 # 0.01 * 300 km = 3 km
    ua = ua.sort_values("dh_km")
    ax2.semilogy(ua["dh_km"], np.maximum(ua["V660_max"].astype(float), 1e4)/1e6, "o-", color="#313695", lw=1.8, label="Max $V_{>660}$ ($10^6$ km$^3$)")
    ax2.semilogy(ua["dh_km"], np.maximum(ua["V250_max"].astype(float), 1e4)/1e6, "s-", color="#d73027", lw=1.8, label="Max $V_{>250}$ ($10^6$ km$^3$)")
    ax2.semilogy(ua["dh_km"], np.maximum(ua["Vmelt_end"].astype(float), 1e1)/1e6, "^-", color="#e6ab02", lw=1.8, label="$V_{\\mathrm{melt}}$ ($10^6$ km$^3$)")
    ax2.axvspan(60, 90, color="#fdae61", alpha=0.22, label="Threshold: 60–90 km")
    ax2.axhline(15.0, color="#d73027", ls=":", lw=1.0, label="Ghosh pulse (15e6 km$^3$)")
    ax2.axhline(0.65, color="#e6ab02", ls="--", lw=1.0, label="Ghosh melt (0.65e6 km$^3$)")
    ax2.axhline(274.0, color="#1b7837", ls="-.", lw=1.0, alpha=0.8)
    ax2.text(20, 310, "Gaussian δh=0: $V_{>660}$=274e6 km$^3$", fontsize=7.5, color="#1b7837")
    ax2.set_ylim(1e-2, 9e2)
    ax2.set_xlim(0, 195)
    ax2.set_xlabel("Initial crest perturbation δh on uniform 300 km pond (km)")
    ax2.set_ylabel("Volume ($10^6$ km$^3$)")
    ax2.set_title("(b) Uniform-pond finite-amplitude nucleation threshold")
    ax2.legend(loc="center left", bbox_to_anchor=(0.01, 0.56), frameon=True, fontsize=7.0)
    ax2.grid(alpha=0.25, which="both")
    fig.savefig(f"{OUT}/fig1_triggering.png")
    plt.close(fig)

# ---------- FIG 2: 2D axisymmetric evolution of g1e9_seed000 ----------
snaps = sorted(glob.glob(".tmp/pond/suite1/g1e9_seed000_snap_*.csv"))
if len(snaps) >= 4:
    fig, axes = plt.subplots(2, 2, figsize=(10.2, 6.8), sharex=True, sharey=True)
    for ax, fn in zip(axes.ravel(), snaps[:4]):
        hdr = open(fn).readline()
        t_val = float(hdr.split("t_myr=")[1].split()[0])
        df = pd.read_csv(fn, comment="#")
        rs = np.sort(df["r_km"].unique())
        ds = np.sort(df["d_km"].unique())
        nr, nz = len(rs), len(ds)
        # Pivot by (d, r)
        pivT = df.pivot(index="d_km", columns="r_km", values="dT_K").loc[ds, rs].values
        pivC = df.pivot(index="d_km", columns="r_km", values="C").loc[ds, rs].values
        pivU = df.pivot(index="d_km", columns="r_km", values="ur_myr").loc[ds, rs].values
        pivW = df.pivot(index="d_km", columns="r_km", values="uz_myr").loc[ds, rs].values
        R, D = np.meshgrid(rs, ds)
        norm = TwoSlopeNorm(vmin=-150, vcenter=0, vmax=420)
        pcm = ax.pcolormesh(R, D, pivT, cmap="RdBu_r", norm=norm, shading="auto")
        ax.contour(R, D, pivC, levels=[0.5], colors="black", linewidths=1.3)
        ax.axhline(660, color="white", ls="--", lw=0.9, alpha=0.85)
        ax.axhline(410, color="white", ls=":", lw=0.9, alpha=0.85)
        ax.axhline(120, color="cyan", ls="-.", lw=0.8, alpha=0.8)
        sk_r = max(1, nr // 14)
        sk_d = max(1, nz // 12)
        speed = np.hypot(pivU, pivW)
        if speed.max() > 0.01:
            ax.quiver(R[::sk_d, ::sk_r], D[::sk_d, ::sk_r],
                      pivU[::sk_d, ::sk_r], -pivW[::sk_d, ::sk_r],
                      color="black", alpha=0.45, scale=speed.max()*14, width=0.0028)
        ax.set_title(f"t = {t_val:.2f} Myr (max |u| = {speed.max():.2f} m/yr)")
        ax.set_xlim(0, 1800)
        ax.set_ylim(1150, 0)
    for ax in axes[1, :]: ax.set_xlabel("Radius r (km)")
    for ax in axes[:, 0]: ax.set_ylabel("Depth d (km)")
    cbar = fig.colorbar(pcm, ax=axes.ravel().tolist(), shrink=0.86, pad=0.02)
    cbar.set_label("Excess temperature ΔT above ambient adiabat (K)")
    fig.suptitle("Spontaneous discharge of a Gaussian-bottom pond ($V_0 = 0.90\\times 10^9$ km$^3$, ΔT=400 K, B=0, $\\eta_{UM}=10^{20}$ Pa s)", y=1.01)
    fig.savefig(f"{OUT}/fig2_plume_evolution.png")
    plt.close(fig)

# ---------- FIG 3: Regime diagram (dT, eta_UM) & P660_eff collapse ----------
s2 = pd.read_csv(_find(".tmp/pond/suite2_summary.csv", "suite2_summary.csv"))
# Replace extended runs so longer t_end values appear cleanly
ext_map = {
    "vh_lm1e22": "ext_lm1e22_t9",
    "vh_dvisc1000": "ext_dvisc1000_t7",
    "vh_lm3e22": "ext_lm3e22_t30",
    "g_dT400_e1e20": "ext_dT400_long",
}
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.3))

de = s2[s2["group"] == "dT_eta"].copy()
for _, row in de.iterrows():
    nm = row["name"]
    vm1 = row["Vmelt_1Myr_max"] / 1e6
    vmt = row["Vmelt_tot_end"] / 1e6
    if nm == "g_dT400_e1e20":
        df_ext = pd.read_csv(_find(".tmp/pond/suite2/ext_dT400_long_ts.csv", "ext_dT400_long_ts.csv"))
        vmt = df_ext["Vmelt_all_km3"].iloc[-1] / 1e6
    x = row["dT_pond"]
    y = np.log10(row["eta_um"])
    if row["dtop_min_km"] > 450:
        mk, col, sz = "x", "#555555", 90
    elif row["V250_max_km3"] <= 0:
        mk, col, sz = "v", "#4575b4", 90
    elif vm1 >= 0.65:
        mk, col, sz = "o", "#1a9850", 150
    elif vmt >= 0.25:
        mk, col, sz = "D", "#fdae61", 110
    else:
        mk, col, sz = "s", "#d73027", 90
    ax1.scatter(x, y, c=col, marker=mk, s=sz, edgecolors="k" if mk != "x" else col, linewidths=0.9, zorder=4)
    lbl = f"{vm1:.2f}" if vm1 >= 0.01 else (f"{vmt*1e3:.0f}k" if vmt > 0.001 else "0")
    ax1.text(x, y + 0.075, lbl, ha="center", va="bottom", fontsize=7.2)

ax1.set_yticks([np.log10(3e19), 20.0, np.log10(3e20), 21.0])
ax1.set_yticklabels(["3e19", "1e20", "3e20", "1e21"])
ax1.set_xlim(170, 535)
ax1.set_ylim(19.25, 21.25)
ax1.set_xlabel("Initial pond excess temperature ΔT₀ (K)")
ax1.set_ylabel("Upper-mantle viscosity $\\eta_{UM}$ (Pa s; $\\eta_{LM}=30\\,\\eta_{UM}$)")
ax1.set_title("(a) Regime map ($\\Delta\\rho_{660}=260$ kg m$^{-3}$, $\\gamma_{660}=-2.5$ MPa K$^{-1}$, $w=15$ km)\n($d_{\\mathrm{LAB}}=120$ km; labels = peak 1-Myr melt, $10^6$ km$^3$)", fontsize=9.0)
from matplotlib.lines import Line2D
handles = [
    Line2D([0],[0], marker="o", color="w", markerfacecolor="#1a9850", markeredgecolor="k", ms=8, label="≥0.65e6 km$^3$/Myr (Ghosh 160 km rate)"),
    Line2D([0],[0], marker="D", color="w", markerfacecolor="#fdae61", markeredgecolor="k", ms=7, label="Sub-rate melt (≥0.25e6 tot)"),
    Line2D([0],[0], marker="s", color="w", markerfacecolor="#d73027", markeredgecolor="k", ms=7, label="Reaches <250 km, low/no melt"),
    Line2D([0],[0], marker="v", color="w", markerfacecolor="#4575b4", markeredgecolor="k", ms=7, label="Slow (>20 Myr to 250 km)"),
]
ax1.legend(handles=handles, loc="upper left", fontsize=7.0, frameon=True)
ax1.grid(alpha=0.25)

# Panel (b): Universal phase-barrier collapse vs P660_eff
sub = s2[s2["group"].isin(["phase", "buoyancy", "geometry"]) & (s2["ecl_mode"] == 0)].copy()
# Add g_dT400_e1e20 and ext_B025_dT400
sub = pd.concat([sub, s2[s2["name"] == "g_dT400_e1e20"]], ignore_index=True)
gcols = {"phase": "#2b83ba", "buoyancy": "#d7191c", "geometry": "#fdae61", "dT_eta": "black"}
gmk   = {"phase": "o", "buoyancy": "s", "geometry": "^", "dT_eta": "*"}
for grp in ["phase", "buoyancy", "geometry", "dT_eta"]:
    ss = sub[sub["group"] == grp]
    ax2.scatter(ss["P660_eff"], ss["V660_max_km3"] / ss["Vpond_0"], c=gcols[grp], marker=gmk[grp],
                s=75 if grp != "dT_eta" else 140, edgecolors="k", linewidths=0.7, label=f"{grp} sweep", zorder=4)
# Add extended drho660 sweep points (72x48, hp=300, dT=400) if available
p_dr = _find(".tmp/pond/drho660_checks_summary.csv", "drho660_checks_summary.csv")
if os.path.exists(p_dr):
    ddr = pd.read_csv(p_dr)
    ddr_sub = ddr[ddr["name"].isin(["ph_dr300_g25", "ph_dr320_g25", "ph_dr340_g25", "ph_dr360_g25", "ph_dr389_g20", "ph_dr389_g15"])]
    ax2.scatter(ddr_sub["P660_eff"], ddr_sub["V660_max_km3"] / 8.946e8, c="#2b83ba", marker="o",
                s=55, edgecolors="k", linewidths=0.6, alpha=0.85, zorder=4)
# Add ext_B025_dT400
p_b25 = _find(".tmp/pond/suite2/ext_B025_dT400_ts.csv", "ext_B025_dT400_ts.csv")
if os.path.exists(p_b25):
    db = pd.read_csv(p_b25)
    ax2.scatter([0.606/0.75], [db["V660_all_km3"].max()/db["Vpond_tot_km3"].iloc[0]],
                c="#d7191c", marker="s", s=75, edgecolors="k", linewidths=0.7, zorder=4)
    ax2.annotate("B=0.25\n(marginal)", (0.808, 0.13), (0.48, 0.04), fontsize=6.8,
                 arrowprops=dict(arrowstyle="->", lw=0.7))
# Mark trapped vs breakout
ax2.axvspan(0.76, 0.91, color="gray", alpha=0.18, label="Breakout band (0.76–0.91)")
# Add HP_200 and drho660=389 annotations
hp2 = sub[sub["name"] == "hp_200"]
if len(hp2):
    ax2.annotate("hp=200\n(breaks out)", (hp2["P660_eff"].iloc[0], hp2["V660_max_km3"].iloc[0]/hp2["Vpond_0"].iloc[0]),
                 (1.06, 0.36), fontsize=6.8, arrowprops=dict(arrowstyle="->", lw=0.7))
dr389 = sub[sub["name"] == "ph_dr389_g25"]
if len(dr389):
    ax2.annotate("$\\Delta\\rho_{660}=389$ kg m$^{-3}$\n(trapped, 0 melt)", (dr389["P660_eff"].iloc[0], dr389["V660_max_km3"].iloc[0]/dr389["Vpond_0"].iloc[0]),
                 (1.08, 0.21), fontsize=6.8, arrowprops=dict(arrowstyle="->", lw=0.7))
ax2.set_xlim(-0.04, 1.58)
ax2.set_ylim(0, 0.92)
ax2.set_xlabel("Effective 660 km phase-buoyancy ratio $P_{660,\\mathrm{eff}}$")
ax2.set_ylabel("Max fraction discharged above 660 km ($V_{>660}/V_0$)")
ax2.set_title("(b) Discharged pond fraction vs. $P_{660,\\mathrm{eff}}$")
ax2.legend(loc="upper right", fontsize=7.2, frameon=True)
ax2.grid(alpha=0.25)
fig.savefig(f"{OUT}/fig3_regime_diagram.png")
plt.close(fig)

# ---------- FIG 4: Time histories & LAB/eclogite melting ----------
if os.path.exists(".tmp/pond/suite2/g_dT500_e3e20_ts.csv"):
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.4, 4.0))
    fig.subplots_adjust(wspace=0.30)
    series = [
        ("ext_dT400_long",  "ΔT=400, η=1e20, LAB=120", "#1b7837", "-"),
        ("g_dT500_e3e20",   "ΔT=500, η=3e20, LAB=120", "#2166ac", "-"),
        ("lab160_dT500",    "ΔT=500, η=1e20, LAB=160", "#b2182b", "-"),
        ("ecl_f10_craton",  "ΔT=500, 10% ecl, LAB=160","#e08214", "--"),
        ("ext_lm1e22_t9",   "ΔT=400, η_LM=1e22",       "#762a83", "-"),
        ("ext_dvisc1000_t7","ΔT=400, d_visc=1000 km",  "#555555", ":"),
    ]
    for name, lab, col, ls in series:
        p = _find(f".tmp/pond/suite2/{name}_ts.csv", f"{name}_ts.csv")
        if not os.path.exists(p): continue
        df = pd.read_csv(p)
        ax1.plot(df["t_myr"], df["Q660_flux_km3yr"], color=col, ls=ls, lw=1.6, label=lab)
        ax2.plot(df["t_myr"], (df["Vmelt_all_km3"]+df["Vmelt_ecl_all_km3"])/1e6, color=col, ls=ls, lw=1.6)
    ax1.axhline(15.0, color="k", ls="--", lw=0.8, alpha=0.6)
    ax1.text(7.2, 19.5, "15 km$^3$/yr", fontsize=7.2)
    ax1.set_xlim(0, 10.0)
    ax1.set_ylim(-5, 160)
    ax1.set_xlabel("Time (Myr)")
    ax1.set_ylabel("$Q_{660}$ volume flux (km$^3$/yr)")
    ax1.set_title("(a) Discharge flux across 660 km")
    ax1.legend(loc="upper right", fontsize=6.5, frameon=True)
    ax1.grid(alpha=0.25)

    ax2.axhline(0.65, color="k", ls="--", lw=0.9, label="Ghosh (0.65e6)")
    ax2.axhline(1.50, color="brown", ls=":", lw=0.9, label="Deccan (1.5e6)")
    ax2.set_xlim(0, 10.0)
    ax2.set_ylim(0, 5.2)
    ax2.set_xlabel("Time (Myr)")
    ax2.set_ylabel("Cumulative melt volume ($10^6$ km$^3$)")
    ax2.set_title("(b) Melt generation vs. benchmarks")
    ax2.legend(loc="upper left", fontsize=7.0, frameon=True)
    ax2.grid(alpha=0.25)

    # Panel (c): LAB thickness x dT grouped bars (peak 1-Myr melt)
    dTs = [350, 400, 500]
    x = np.arange(len(dTs))
    w = 0.25
    for k, (lab, col, prefix) in enumerate([(80, "#f46d43", "lab80"), (120, "#fee090", "g"), (160, "#4575b4", "lab160")]):
        vals = []
        for dT in dTs:
            nm = f"{prefix}_dT{dT}_e1e20" if prefix == "g" else f"{prefix}_dT{dT}"
            r = s2[s2["name"] == nm]
            vals.append(float(r["Vmelt_1Myr_max"].iloc[0])/1e6 if len(r) else 0.0)
        ax3.bar(x + (k-1)*w, vals, width=w, color=col, edgecolor="k", lw=0.6, label=f"$d_{{\\mathrm{{LAB}}}}={lab}$ km")
    ax3.axhline(0.65, color="k", ls="--", lw=0.9, label="Ghosh (0.65/Myr)")
    ax3.axhline(1.0, color="brown", ls=":", lw=0.9, label="Deccan (1.0/Myr)")
    ax3.set_xticks(x)
    ax3.set_xticklabels([f"{d} K" for d in dTs])
    ax3.set_yscale("log")
    ax3.set_ylim(1e-2, 48)
    ax3.text(0.25, 0.013, "~0", ha="center", fontsize=6.8, color="#4575b4")
    ax3.set_xlabel("Initial pond ΔT₀ ($\\eta_{UM}=10^{20}$ Pa s, B=0)")
    ax3.set_ylabel("Peak 1-Myr melt ($10^6$ km$^3$)")
    ax3.set_title("(c) Sensitivity to lithosphere thickness")
    ax3.legend(loc="upper left", fontsize=6.8, frameon=True)
    ax3.grid(alpha=0.25, axis="y", which="both")
    fig.savefig(f"{OUT}/fig4_time_histories_and_sensitivity.png")
    plt.close(fig)

# ---------- FIG 5: Analytical RT convergence + Suite 3 grid convergence ----------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.0))
# Exact Bessel-J0 RT growth rate errors from axisym_pond bench_mode=2
ns = np.array([32, 64, 96, 128])
sig_eq = np.array([1.529282e-13, 1.532198e-13, 1.532739e-13, 1.532929e-13])
ex_eq = 1.533173e-13
err_eq = np.abs(sig_eq - ex_eq) / ex_eq
ns10 = np.array([64, 96, 128])
sig10 = np.array([2.837160e-13, 2.838513e-13, 2.839047e-13])
ex10 = 2.840080e-13
err10 = np.abs(sig10 - ex10) / ex10
ax1.loglog(1000/ns, err_eq, "o-", color="#2166ac", lw=1.8, label="Iso-viscous ($\\eta_1=\\eta_2$)")
ax1.loglog(1000/ns10, err10, "s-", color="#d73027", lw=1.8, label="10× jump ($\\eta_1/\\eta_2=0.1$)")
ax1.loglog(1000/ns, 2.5e-3 * (ns[0]/ns)**2, "k--", lw=1.0, label="Reference $O(\\Delta x^2)$")
ax1.set_xlabel("Grid spacing Δx (km)")
ax1.set_ylabel("Relative error $|\\sigma_{\\mathrm{num}}-\\sigma_{\\mathrm{ex}}|/\\sigma_{\\mathrm{ex}}$")
ax1.set_title("(a) Axisymmetric Bessel-$J_0$ RT benchmark")
ax1.legend(loc="lower right", frameon=True, fontsize=7.6)
ax1.grid(alpha=0.25, which="both")

s3_path = _find(".tmp/pond/suite3_summary.csv", "suite3_summary.csv")
if os.path.exists(s3_path):
    s3 = pd.read_csv(s3_path)
    ag = s3[s3["name"].str.startswith("A_grid_")].sort_values("dz_km", ascending=False)
    ref = ag.iloc[-1] # extra-fine 144x96 grid
    for col, lab, c, mk in [
        ("t250",      "$t_{250}$",                       "#1b7837", "o"),
        ("V660_t",    "$V_{>660}$ (3.45 Myr)",           "#2166ac", "s"),
        ("V250_t",    "$V_{>250}$ (3.45 Myr)",           "#d73027", "^"),
        ("dT_u250_t", "$\\Delta T_{>250}$ (3.45 Myr)",   "#762a83", "D"),
        ("Vmelt_t",   "$V_{\\mathrm{melt}}$ (3.45 Myr)", "#e08214", "v"),
    ]:
        vals = ag[col].astype(float) / float(ref[col])
        ax2.plot(ag["dz_km"], vals, marker=mk, color=c, lw=1.7, label=lab)
    ax2.axhline(1.0, color="k", ls=":", lw=0.9)
    ax2.axhspan(0.95, 1.05, color="gray", alpha=0.12, label="±5% band")
    ax2.invert_xaxis()
    ax2.set_ylim(0.28, 1.13)
    ax2.set_xlabel("Vertical cell size Δz (km; 72×48 → 144×96)")
    ax2.set_ylabel("Ratio to extra-fine 144×96 grid")
    ax2.set_title("(b) Case A spatial convergence (fixed $w_{\\mathrm{phase}}=15$ km)")
    ax2.legend(loc="lower right", frameon=True, fontsize=7.0)
    ax2.grid(alpha=0.25)
fig.savefig(f"{OUT}/fig5_verification_convergence.png")
plt.close(fig)

# ---------- FIG 6: 660 km density jump, two-transition pyrolite, & resolved half-width ----------
p_dr = _find(".tmp/pond/drho660_checks_summary.csv", "drho660_checks_summary.csv")
p_ph = _find(".tmp/pond/phys660_checks_summary.csv", "phys660_checks_summary.csv")
if os.path.exists(p_dr) and os.path.exists(p_ph):
    ddr = pd.read_csv(p_dr)
    dph = pd.read_csv(p_ph)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))
    fig.subplots_adjust(wspace=0.28)

    # Panel (a): Peak 1-Myr melt vs drho660 at gamma=-2.5 (72x48) + fine-grid & two-transition points
    s_ref = s2[s2["name"] == "g_dT400_e1e20"].iloc[0]
    xs_72 = [260]
    ys_72 = [s_ref["Vmelt_1Myr_max"] / 1e6]
    for nm, dr in [("ph_dr300_g25", 300), ("ph_dr320_g25", 320), ("ph_dr340_g25", 340),
                   ("ph_dr360_g25", 360), ("ph_dr389_g25", 389)]:
        r = ddr[ddr["name"] == nm].iloc[0]
        xs_72.append(dr)
        ys_72.append(r["Vmelt_1Myr"] / 1e6)
    ax1.plot(xs_72, ys_72, "o-", color="#2166ac", lw=2.0, ms=6.5, label="Single-phase ($\\gamma_{660}=-2.5$, 72×48)")
    ax1.axvspan(340, 360, color="#fdae61", alpha=0.22, label="Threshold $\\Delta\\rho_{660,\\mathrm{crit}}\\in(340,360)$")

    # Fine-grid 96x64/120x80 single-phase points at gamma=-2.5
    s3_df = pd.read_csv(_find(".tmp/pond/suite3_summary.csv", "suite3_summary.csv"))
    m_120 = s3_df[s3_df["name"] == "A_grid_120x80"]["Vmelt_1Myr"].iloc[0] / 1e6
    m_96  = s3_df[s3_df["name"] == "A_grid_96x64"]["Vmelt_1Myr"].iloc[0] / 1e6
    m_340_96 = ddr[ddr["name"] == "F_dr340_g25_96x64"]["Vmelt_1Myr"].iloc[0] / 1e6
    ax1.scatter([260, 260, 340, 360, 389], [m_120, m_96, m_340_96, 0.0, 0.0],
                c="#053061", marker="s", s=55, zorder=5, label="Single-phase fine (96×64 / 120×80)")
    ax1.annotate("120×80 ref.\n(1.44)", (260, m_120), (269, 1.41), fontsize=7.0, color="#053061")
    ax1.annotate("PREM 389\n(0 melt,\n72–120 grids)", (389, 0.02), (355, 0.25), fontsize=7.0,
                 color="#b2182b", arrowprops=dict(arrowstyle="->", color="#b2182b", lw=0.8))

    # Two-transition pyrolite (260 + 129 = 389 total!) and weaker gamma at 389 (96x64)
    gt96 = dph[dph["name"] == "gt_260_129_g15_96"]["Vmelt_1Myr"].iloc[0] / 1e6
    gt72 = dph[dph["name"] == "gt_260_129_g15_72"]["Vmelt_1Myr"].iloc[0] / 1e6
    g20_96 = ddr[ddr["name"] == "F_dr389_g20_96x64"]["Vmelt_1Myr"].iloc[0] / 1e6
    g15_96 = ddr[ddr["name"] == "F_dr389_g15_96x64"]["Vmelt_1Myr"].iloc[0] / 1e6
    ax1.scatter([389, 389], [gt96, gt72], c="#1a9850", marker="*", s=[155, 95], edgecolors="k", lw=0.7,
                zorder=6, label="Two-phase pyrolite 260+129=389 (96/72)")
    ax1.annotate("96×64 ref. (1.18)", (260, m_96), (269, 1.15), fontsize=6.8, color="#053061")
    ax1.annotate("260+129 garnet\n(96×64: 1.29)", (389, gt96), (322, 1.43), fontsize=6.9,
                 color="#1b7837", arrowprops=dict(arrowstyle="->", color="#1b7837", lw=0.8))
    ax1.scatter([389, 389], [g20_96, g15_96], c="#762a83", marker="^", s=65, edgecolors="k", lw=0.6,
                zorder=5, label="389 + weaker $\\gamma_{660}=-2.0,-1.5$ (96×64)")
    ax1.annotate("$\\gamma=-2.0$\n(0.77)", (389, g20_96), (344, 0.80), fontsize=6.7,
                 color="#762a83", arrowprops=dict(arrowstyle="->", color="#762a83", lw=0.7))
    ax1.annotate("$\\gamma=-1.5$ (1.24)", (389, g15_96), (322, 1.18), fontsize=6.7,
                 color="#762a83", arrowprops=dict(arrowstyle="->", color="#762a83", lw=0.7))

    ax1.axhline(0.65, color="k", ls="--", lw=0.9, label="Ghosh rate (0.65/Myr; 160 km LAB)")
    ax1.set_xlim(248, 402)
    ax1.set_ylim(-0.06, 1.65)
    ax1.set_xlabel("Total 660–750 km phase density jump $\\Delta\\rho$ (kg m$^{-3}$)")
    ax1.set_ylabel("Peak 1-Myr melt volume ($10^6$ km$^3$)")
    ax1.set_title("(a) 660 km density-jump cliff ($d_{\\mathrm{LAB}}=120$ km) vs. two-phase pyrolite")
    ax1.legend(loc="center left", bbox_to_anchor=(0.01, 0.565), fontsize=5.8, frameon=True)
    ax1.grid(alpha=0.25)

    # Panel (b): Crest depth d_top(t) across key 660 km physical tests
    curves = [
        ("A_grid_120x80_ts.csv",     "Ref. 260, $-2.5$, $w=15$ (120×80)",         "#2166ac", "-",  2.0),
        ("gt_260_129_g15_96_ts.csv", "Two-phase 260+129=389 (96×64)",             "#1a9850", "-",  2.0),
        ("dw15_72x96_ts.csv",        "Resolved $w=15$ km (72×96, $\\Delta z=13.8$)", "#762a83", "--", 1.6),
        ("dw08_72x96_ts.csv",        "Resolved $w=8$ km (72×96, $\\Delta z=13.8$)",  "#e08214", "-",  1.8),
        ("F_dr389_g25_120x80_ts.csv","PREM 389, $-2.5$, $w=15$ (120×80: trapped)","#b2182b", "-",  2.0),
        ("dw08_dr389_72x96_ts.csv",  "PREM 389, $-2.5$, $w=8$ (72×96: trapped)",  "#b2182b", ":",  1.6),
    ]
    for fn, lab, col, ls, lw in curves:
        fp = _find(f".tmp/pond/{fn}", fn)
        if os.path.exists(fp):
            d = pd.read_csv(fp)
            ax2.plot(d["t_myr"], d["d_top_all_km"], color=col, ls=ls, lw=lw, label=lab)
    ax2.axhline(660, color="gray", ls=":", lw=0.9)
    ax2.axhline(410, color="gray", ls=":", lw=0.9)
    ax2.axhline(120, color="brown", ls="-.", lw=0.9)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 8.0)
    ax2.set_ylim(685, 85)
    ax2.set_xlabel("Time (Myr)")
    ax2.set_ylabel("Shallowest pond-marker depth (km)")
    ax2.set_title("(b) Breakout vs. trapping across 660 km physics & width")
    ax2.legend(loc="center right", bbox_to_anchor=(0.99, 0.44), fontsize=6.6, frameon=True)
    ax2.grid(alpha=0.25)
    fig.savefig(f"{OUT}/fig6_660km_sensitivity.png")
    plt.close(fig)

# ---------- FIG 7: Cratonic 160 km lithosphere benchmark comparison (Ghosh et al. 2024) ----------
p_l160 = _find(".tmp/lab160/lab160_checks_summary.csv", "lab160_checks_summary.csv")
if os.path.exists(p_l160):
    dl = pd.read_csv(p_l160)
    s3_df = pd.read_csv(_find(".tmp/pond/suite3_summary.csv", "suite3_summary.csv"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.35))
    fig.subplots_adjust(wspace=0.28)

    # Panel (a): Peak 1-Myr melt vs vertical cell size dz (72x48 -> 120x80), 120 km vs 160 km LAB
    ag = s3_df[s3_df["name"].isin(["A_grid_72x48", "A_grid_84x56", "A_grid_96x64", "A_grid_120x80"])].sort_values("dz_km", ascending=False)
    ax1.semilogy(ag["dz_km"], ag["Vmelt_1Myr"]/1e6, "o--", color="#4d9221", lw=1.8, ms=6.5,
                 label="$d_{\\mathrm{LAB}}=120$ km, $\\Delta T=400$ K (ref.)")

    g400 = dl[dl["group"] == "grid_dT400"].sort_values("dz_km", ascending=False)
    ax1.semilogy(g400["dz_km"], g400["Vmelt_1Myr"]/1e6, "s-", color="#2166ac", lw=2.2, ms=7.0,
                 label="$d_{\\mathrm{LAB}}=160$ km, $\\Delta T=400$ K (full peak)")
    ax1.semilogy(g400["dz_km"], g400["Vmelt_1Myr_4p6"]/1e6, "s:", color="#92c5de", lw=1.2, ms=5.0, mfc="white",
                 label="$d_{\\mathrm{LAB}}=160$ km, $\\Delta T=400$ K ($t\\leq 4.6$ Myr)")

    g450 = dl[dl["name"].isin(["lab160_dT450_72x48", "lab160_dT450_96x64", "lab160_dT450_120x80"])].sort_values("dz_km", ascending=False)
    ax1.semilogy(g450["dz_km"], g450["Vmelt_1Myr"]/1e6, "D-", color="#f46d43", lw=1.8, ms=6.5,
                 label="$d_{\\mathrm{LAB}}=160$ km, $\\Delta T=450$ K")

    g500 = dl[dl["name"].isin(["lab160_dT500_72x48", "lab160_dT500_96x64", "lab160_dT500_120x80"])].sort_values("dz_km", ascending=False)
    ax1.semilogy(g500["dz_km"], g500["Vmelt_1Myr"]/1e6, "^-", color="#b2182b", lw=2.0, ms=7.0,
                 label="$d_{\\mathrm{LAB}}=160$ km, $\\Delta T=500$ K")

    ecl72 = float(s2[s2["name"] == "ecl_f10_craton"]["Vmelt_1Myr_max"].iloc[0]) / 1e6
    ecl96 = float(dl[dl["name"] == "lab160_dT500_ecl10_96x64"]["Vmelt_1Myr"].iloc[0]) / 1e6
    ax1.semilogy([27.5, 20.62], [ecl72, ecl96], "P-.", color="#762a83", lw=1.7, ms=7.5,
                 label="$d_{\\mathrm{LAB}}=160$ km, $\\Delta T=500$ K, 10% ecl.")

    ax1.axhline(0.65, color="k", ls="--", lw=1.2, label="Ghosh et al. (2024): 0.65 ($d_{\\mathrm{LAB}}\\approx 160$ km)")
    for dz_v, vm_v, off in [(27.5, 0.052, (2, 7)), (23.57, 0.080, (0, 7)), (20.62, 0.139, (0, 7)), (16.5, 0.227, (-4, 7))]:
        ax1.annotate(f"{vm_v:.2f}" if vm_v >= 0.1 else f"{vm_v:.3f}", (dz_v, vm_v),
                     textcoords="offset points", xytext=off, ha="center", fontsize=6.9, color="#2166ac")
    ax1.annotate("1.44", (16.5, 1.444), textcoords="offset points", xytext=(-6, 6), ha="center", fontsize=6.9, color="#4d9221")
    ax1.annotate("3.55", (16.5, 3.550), textcoords="offset points", xytext=(-6, 6), ha="center", fontsize=6.9, color="#b2182b")
    ax1.annotate("0.90", (20.62, 0.903), textcoords="offset points", xytext=(10, -11), ha="center", fontsize=6.9, color="#f46d43")
    ax1.annotate("1.17", (16.5, 1.174), textcoords="offset points", xytext=(-6, -13), ha="center", fontsize=6.9, color="#f46d43")

    ax1.invert_xaxis()
    ax1.set_xlim(29.2, 15.0)
    ax1.set_ylim(0.028, 55.0)
    ax1.set_xticks([27.5, 23.57, 20.62, 16.5])
    ax1.set_xticklabels(["27.5\n(72×48)", "23.6\n(84×56)", "20.6\n(96×64)", "16.5\n(120×80)"])
    ax1.set_xlabel("Vertical cell size $\\Delta z$ (km)")
    ax1.set_ylabel("Peak 1-Myr melt volume ($10^6$ km$^3$)")
    ax1.set_title("(a) 120 km vs. 160 km lithosphere across grids")
    ax1.legend(loc="upper left", fontsize=6.0, frameon=True)
    ax1.grid(alpha=0.25, which="both")

    # Panel (b): Trailing 1-Myr melt rate vs time at d_LAB=160 km (resolving post-4.6 Myr peak & decay)
    t_series = [
        ("lab160_dT400_72x48_ts.csv",       "$\\Delta T=400$ K (72×48: pk 0.052)",          "#92c5de", "-",  1.6),
        ("lab160_dT400_84x56_ts.csv",       "$\\Delta T=400$ K (84×56: pk 0.080)",          "#4393c3", "-",  1.7),
        ("lab160_dT400_96x64_ts.csv",       "$\\Delta T=400$ K (96×64: pk 0.139)",          "#2166ac", "-",  1.9),
        ("lab160_dT400_120x80_ts.csv",      "$\\Delta T=400$ K (120×80: pk 0.227)",         "#053061", "-",  2.2),
        ("lab160_dT450_96x64_ts.csv",       "$\\Delta T=450$ K (96×64: pk 0.903)",          "#f46d43", "--", 1.8),
        ("lab160_dT500_ecl10_96x64_ts.csv", "$\\Delta T=500$ K, 10% ecl. (96×64: pk 0.93)", "#762a83", "-.", 1.8),
        ("lab160_dT500_72x48_ts.csv",       "$\\Delta T=500$ K (72×48: pk 2.01)",           "#d6604d", ":",  1.8),
        ("lab160_dT500_120x80_ts.csv",      "$\\Delta T=500$ K (120×80: pk 3.55)",          "#b2182b", "-",  2.1),
    ]
    for fn, lab, col, ls, lw in t_series:
        fp = _find(f".tmp/lab160/{fn}", fn)
        if not os.path.exists(fp): continue
        df = pd.read_csv(fp)
        ts = df["t_myr"].values
        vt = df["Vmelt_all_km3"].values + df["Vmelt_ecl_all_km3"].values
        dv1 = np.zeros_like(vt)
        for k in range(len(ts)):
            j0 = np.searchsorted(ts, max(0.0, ts[k] - 1.0))
            dv1[k] = (vt[k] - vt[j0]) / 1e6
        ax2.plot(ts, dv1, color=col, ls=ls, lw=lw, label=lab)
    ax2.axhline(0.65, color="k", ls="--", lw=1.1, label="Ghosh benchmark (0.65/Myr)")
    ax2.axvline(4.6, color="gray", ls=":", lw=1.0)
    ax2.text(4.66, 1.38, "t = 4.6 Myr\n(prior cut)", fontsize=6.8, color="#444444")
    ax2.set_xlim(2.0, 6.8)
    ax2.set_ylim(0.0, 3.85)
    ax2.set_xlabel("Time $t$ (Myr)")
    ax2.set_ylabel("Trailing 1-Myr melt volume ($10^6$ km$^3$)")
    ax2.set_title("(b) 1-Myr melt-rate histories at $d_{\\mathrm{LAB}}=160$ km")
    ax2.legend(loc="upper right", fontsize=6.1, frameon=True)
    ax2.grid(alpha=0.25)
    fig.savefig(f"{OUT}/fig7_lab160_benchmark.png")
    plt.close(fig)

print("Figures generated in", OUT)
