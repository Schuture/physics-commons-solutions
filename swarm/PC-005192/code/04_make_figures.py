#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-005192 (Review Round 2 revision,
with ET double counting removed and CRU TS v4.08 + MODIS VCF bias-corrected northern extension)."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import matplotlib.patches as mpatches

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.2,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.2,
    "legend.fontsize": 7.4,
    "figure.dpi": 150,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def make_fig1():
    d = np.load(os.path.join(DATA_DIR, "amazon_amoc_bundle.npz"))
    p1 = json.load(open(os.path.join(RES_DIR, "part1_moisture_recycling.json")))
    fig = plt.figure(figsize=(15.0, 4.5))
    gs = GridSpec(1, 3, width_ratios=[1.15, 1.15, 1.10], wspace=0.42)

    # (a) CESM1.0.5 dP map + 850 hPa wind shift + 416-cell outline + Region 2 box
    ax = fig.add_subplot(gs[0])
    dp = d["cesm_P_off"] - d["cesm_P_on"]
    cf = ax.pcolormesh(d["c_lon"], d["c_lat"], dp, cmap="RdBu", vmin=-650, vmax=650, shading="auto")
    ax.scatter(d["lon_w"], d["lat_w"], s=4, c="k", alpha=0.35, label="416-cell basin")
    ax.axhline(-5.0, color="#1b9e77", ls="--", lw=1.2, label="5°S (Högner 2025)")
    rect = mpatches.Rectangle((-70, -8), 10, 10, fill=False, ec="#ffd92f", lw=1.6, ls="-", label="CESM Region 2 box")
    ax.add_patch(rect)
    du = d["cesm_U850_off"] - d["cesm_U850_on"]
    dv = d["cesm_V850_off"] - d["cesm_V850_on"]
    LON, LAT = np.meshgrid(d["c_lon"], d["c_lat"])
    ok = np.isfinite(du) & np.isfinite(dv) & (LAT >= -20) & (LAT <= 10) & (LON >= -78) & (LON <= -48)
    s = (slice(None, None, 2), slice(None, None, 2))
    ax.quiver(LON[s][ok[s]], LAT[s][ok[s]], du[s][ok[s]], dv[s][ok[s]], scale=14, width=0.004, color="#222222")
    ax.set_xlim(-82, -45); ax.set_ylim(-23, 13)
    ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)")
    ax.set_title("(a) CESM1.0.5 ΔP & ΔV₈₅₀ (AMOC off − on)")
    cb = fig.colorbar(cf, ax=ax, shrink=0.88, pad=0.03)
    cb.set_label("ΔP (mm yr⁻¹)")
    ax.legend(loc="lower left", fontsize=6.9, framealpha=0.88)

    # (b) Monthly S->N vs N->S moisture export (Wunderling + UTrack) & spectral radius
    ax = fig.add_subplot(gs[1])
    lat = d["lat_w"]; area = np.cos(np.deg2rad(lat))
    M = d["M_2020"].astype(np.float64); E = d["E_2020"].astype(np.float64)
    S = lat < -5.0; N = ~S
    sn_w = [100 * (M[m][np.ix_(N, S)] * area[N, None]).sum() / (E[m, S] * area[S]).sum() for m in range(12)]
    ns_w = [100 * (M[m][np.ix_(S, N)] * area[S, None]).sum() / (E[m, N] * area[N]).sum() for m in range(12)]
    mo = np.arange(1, 13)
    ax.axvspan(5, 9, color="#fee8c8", alpha=0.65, label="S dry season (May–Sep)")
    ax.plot(mo, ns_w, "o-", color="#d95f02", lw=2, label="N → S (% of E_N, W26)")
    ax.plot(mo, sn_w, "s-", color="#1b9e77", lw=2, label="S → N (% of E_S, W26)")
    ut_p = os.path.join(DATA_DIR, "utrack_matched_416.npz")
    if os.path.exists(ut_p):
        R_ut = np.load(ut_p)["R_ut_416"].astype(np.float64)
        M_ut = R_ut * E[:, None, :]
        sn_u = [100 * (M_ut[m][np.ix_(N, S)] * area[N, None]).sum() / (E[m, S] * area[S]).sum() for m in range(12)]
        ns_u = [100 * (M_ut[m][np.ix_(S, N)] * area[S, None]).sum() / (E[m, N] * area[N]).sum() for m in range(12)]
        ax.plot(mo, ns_u, "o--", color="#d95f02", lw=1.2, alpha=0.75, label="N → S (UTrack ERA5)")
        ax.plot(mo, sn_u, "s--", color="#1b9e77", lw=1.2, alpha=0.75, label="S → N (UTrack ERA5)")
    ax.set_xticks(mo); ax.set_xticklabels(["J","F","M","A","M","J","J","A","S","O","N","D"])
    ax.set_ylabel("Cross-latitude export (% of source E)")
    ax.set_title("(b) Monthly S↔N Moisture Recycling (div = 5°S)")
    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.plot(mo, p1["wunderling_416"]["rho_monthly"], "^:", color="#7570b3", lw=1.5, label="ρ(R_m) (right)")
    ax2.set_ylabel("Spectral radius ρ(R_m)", color="#7570b3")
    ax2.tick_params(axis="y", labelcolor="#7570b3")
    ax2.set_ylim(0, 0.72)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper center", fontsize=6.4, ncol=2, framealpha=0.88)

    # (c) Spatially resolved CESM1.0.5 monthly P_off / P_on across Amazon subregions
    ax = fig.add_subplot(gs[2])
    mlat, mlon = d["cesm_mon_lat"], d["cesm_mon_lon"]
    p1m, p2m = d["cesm_mon_P_on_50"], d["cesm_mon_P_off_50"]
    sub_defs = [
        ("Region 2 (−8..2°N, −70..−60°W)", -8, 2, -70, -60, "#d7191c", "o-"),
        ("NW (−5..5°N, −78..−70°W)", -5, 5, -78, -70, "#2b83ba", "s-"),
        ("East (−8..2°N, −60..−50°W)", -8, 2, -60, -50, "#fdae61", "^-"),
        ("South (−18..−8°S, −70..−50°W)", -18, -8, -70, -50, "#1b9e77", "d--"),
        ("Guiana (+5..9°N, −68..−52°W)", 5, 9, -68, -52, "#7570b3", "v:"),
    ]
    ax.axhline(1.0, color="k", ls="--", lw=0.9)
    for lbl, la0, la1, lo0, lo1, col, fmt in sub_defs:
        ml = (mlat >= la0) & (mlat <= la1)
        m_o = (mlon >= lo0) & (mlon <= lo1)
        a = p1m[:, ml, :][:, :, m_o].mean(axis=(1, 2))
        b = p2m[:, ml, :][:, :, m_o].mean(axis=(1, 2))
        ax.semilogy(mo, np.maximum(b / np.maximum(a, 1.0), 0.12), fmt, color=col, lw=1.7, ms=4, label=lbl)
    ax.set_xticks(mo); ax.set_xticklabels(["J","F","M","A","M","J","J","A","S","O","N","D"])
    ax.set_yticks([0.2, 0.5, 1.0, 2.0, 5.0, 10.0]); ax.set_yticklabels(["0.2×", "0.5×", "1×", "2×", "5×", "10×"])
    ax.set_ylabel("Monthly rainfall ratio P_off / P_on (log)")
    ax.set_title("(c) Spatially Resolved CESM1.0.5 Monthly Shift")
    ax.set_ylim(0.13, 36.0)
    ax.legend(loc="upper left", fontsize=6.4, framealpha=0.92, ncol=1)

    fig.subplots_adjust(left=0.05, right=0.98, top=0.90, bottom=0.14)
    fig.savefig(os.path.join(FIG_DIR, "fig1_cesm_and_recycling_asymmetry.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig2():
    p1 = json.load(open(os.path.join(RES_DIR, "part1_moisture_recycling.json")))
    fig = plt.figure(figsize=(15.2, 4.4))
    gs = GridSpec(1, 3, wspace=0.31)

    # (a) Analytical sign-reversal boundary
    ax = fig.add_subplot(gs[0])
    bN = 0.40
    ratio = np.linspace(0.3, 3.0, 200)
    bS = np.clip(bN * ratio, 0.0, 1.0)
    for sname, col, ls in [("ANN", "#1b9e77", "-"), ("MJJAS", "#d95f02", "--"), ("DJF", "#7570b3", ":")]:
        r = p1["directional_wunderling"]["div_-5"][sname]
        req = (1 - r["r_SS"] * bS + r["r_NS"] * bN) / (1 - r["r_NN"] * bN + r["r_SN"] * bS)
        ax.plot(bS / bN, req, color=col, ls=ls, lw=2, label=f"{sname} (e_N={r['e_N']:.2f}, e_S={r['e_S']:.2f})")
    ax.axhline(1.0, color="k", lw=1.0, ls="-.")
    ax.axvline(1.0, color="gray", lw=0.8, ls=":")
    ax.fill_between([0.3, 2.5], 1.0, 1.22, color="#fddbc7", alpha=0.35, label="Recycling worsens basin ΔP")
    # Mark CESM1.0.5 effective beta_S / beta_N = 0.324 / 0.219 = 1.48
    emb = p1["cesm_embedded_recycling_W26"]["direct_CESM_dP_dE"]
    ax.axvline(emb["CESM_eff_beta_S"] / emb["CESM_eff_beta_N"], color="#2b83ba", ls="--", lw=1.2,
               label=f"CESM1.0.5 β_S/β_N={emb['CESM_eff_beta_S']/emb['CESM_eff_beta_N']:.2f}")
    ax.set_xlim(0.3, 2.5); ax.set_ylim(0.86, 1.20)
    ax.set_xlabel("ET elasticity ratio β_S / β_N (fixed β_N = 0.40)")
    ax.set_ylabel("Required δV_S / |δV_N| for basin ΔP = 0")
    ax.set_title("(a) Exact 2-Region Sign-Reversal Criterion")
    ax.legend(loc="upper right", fontsize=6.5, framealpha=0.9)

    # (b) S->N offsets (NO double counting): CESM embedded + Högner 8Sv direct vs exogenous (ANN & MJJAS)
    ax = fig.add_subplot(gs[1])
    h_w = p1["hogner_dipoles_416"]["Hogner_8Sv_vs_CESM_N"]
    h_u = p1["utrack_crossval_416"]["hogner_dipoles"]["Hogner_8Sv_vs_CESM_N"]
    e_w = p1["cesm_embedded_recycling_W26"]["direct_CESM_dP_dE"]["embedded_SN_offset_of_N_ext_pct"]
    e_u = p1["utrack_crossval_416"]["cesm_embedded_recycling_UTrack"]["embedded_SN_offset_of_N_ext_pct"]
    cats = ["CESM emb.\n(ANN)", "Högner 8Sv\nW26 (ANN)", "Högner 8Sv\nW26 (MJJAS)", "Högner 8Sv\nUT (MJJAS)"]
    x = np.arange(len(cats))
    bw = 0.20
    v_dir05 = [e_w, h_w["unif_0.5"]["SN_offset_N_ANN_pct_direct"], h_w["unif_0.5"]["SN_offset_N_MJJAS_pct_direct"], h_u["unif_0.5"]["SN_offset_N_MJJAS_pct_direct"]]
    v_ex05 = [e_u, h_w["unif_0.5"]["SN_offset_N_ANN_pct_exog"], h_w["unif_0.5"]["SN_offset_N_MJJAS_pct_exog"], h_u["unif_0.5"]["SN_offset_N_MJJAS_pct_exog"]]
    v_dir10 = [0.0, h_w["unif_1.0"]["SN_offset_N_ANN_pct_direct"], h_w["unif_1.0"]["SN_offset_N_MJJAS_pct_direct"], h_u["unif_1.0"]["SN_offset_N_MJJAS_pct_direct"]]
    v_ex10 = [0.0, h_w["unif_1.0"]["SN_offset_N_ANN_pct_exog"], h_w["unif_1.0"]["SN_offset_N_MJJAS_pct_exog"], h_u["unif_1.0"]["SN_offset_N_MJJAS_pct_exog"]]
    ax.bar(x[0] - 0.12, e_w, 0.22, color="#1b9e77", label="CESM emb. (W26 / UT)")
    ax.bar(x[0] + 0.12, e_u, 0.22, color="#66c2a5")
    ax.bar(x[1:] - 1.5 * bw, v_dir05[1:], bw, color="#2b83ba", label="Direct total-P (β=0.5)")
    ax.bar(x[1:] - 0.5 * bw, v_ex05[1:], bw, color="#74add1", label="Exog. Neumann (β=0.5)")
    ax.bar(x[1:] + 0.5 * bw, v_dir10[1:], bw, color="#fdae61", label="Direct total-P (β=1.0)")
    ax.bar(x[1:] + 1.5 * bw, v_ex10[1:], bw, color="#d7191c", label="Exog. Neumann (β=1.0)")
    ax.set_xticks(x); ax.set_xticklabels(cats, fontsize=7.3)
    ax.set_ylabel("Northern drying offset by S→N (%)")
    ax.set_title("(b) S→N Offsets (CESM Embedded & Högner 8 Sv)")
    ax.set_ylim(0, 48)
    ax.legend(loc="upper left", fontsize=6.4, framealpha=0.92)

    # (c) CRU-bias-corrected Northern Boundary Cutoff Sweep (+5N..+9N, coupled CESM, NO double counting)
    ax = fig.add_subplot(gs[2])
    ext = p1["utrack_extended_greater_amazon_CRU_BC"]
    sw_l = ext["northern_lat_cutoff_sweep_land"]
    sw_f = ext["northern_lat_cutoff_sweep_forest"]
    lats = [r["max_lat_N"] for r in sw_l]
    ax.plot(lats, [r["CESM_coupled_dP_add_mm"] for r in sw_l], "o-", color="#2b83ba", lw=2, label="All land (n=683→756), add")
    ax.plot(lats, [r["CESM_coupled_dP_hyb_mm"] for r in sw_l], "s--", color="#2b83ba", lw=1.8, label="All land, CRU-hyb")
    ax.plot(lats, [r["CESM_coupled_dP_add_mm"] for r in sw_f], "^-", color="#d7191c", lw=2, label="Forested (MODIS≥0.45), add")
    ax.plot(lats, [r["CESM_coupled_dP_hyb_mm"] for r in sw_f], "D--", color="#d7191c", lw=1.8, label="Forested (MODIS≥0.45), hyb")
    ax.axhline(0, color="k", ls=":", lw=1.0)
    ax.set_xticks(lats); ax.set_xticklabels([f"+{int(l)}°N" for l in lats])
    ax.set_xlabel("Northern domain cutoff (CRU TS 4.08 baseline)")
    ax.set_ylabel("Coupled CESM1.0.5 basin ΔP (mm yr⁻¹)")
    ax.set_title("(c) Northern Boundary Sweep (Bias-Corrected)")
    ax.legend(loc="lower left", fontsize=6.6, framealpha=0.9)

    fig.subplots_adjust(left=0.05, right=0.98, top=0.90, bottom=0.15)
    fig.savefig(os.path.join(FIG_DIR, "fig2_analytical_phase_and_offsets.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig3():
    p2 = json.load(open(os.path.join(RES_DIR, "part2_cusp_network.json")))
    cm = np.load(os.path.join(RES_DIR, "part2_cell_maps.npz"))
    fig = plt.figure(figsize=(15.0, 4.4))
    gs = GridSpec(1, 3, width_ratios=[1.1, 1.25, 1.1], wspace=0.30)

    # (a) Spatial tipping probability map (CESM_full_monthly_add, VegLoss_Rec, NO double counting)
    ax = fig.add_subplot(gs[0])
    sc = ax.scatter(cm["lon"], cm["lat"], c=100 * cm["CESM_full_monthly_add__VegLoss_Rec"],
                    cmap="inferno_r", s=26, vmin=0, vmax=100, marker="s")
    ax.axhline(-5.0, color="#1b9e77", ls="--", lw=1.2, label="5°S")
    rect = mpatches.Rectangle((-70, -8), 10, 10, fill=False, ec="#377eb8", lw=1.4, ls="--", label="CESM Region 2")
    ax.add_patch(rect)
    ax.legend(loc="lower left", fontsize=6.8, framealpha=0.9)
    ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)")
    ax.set_title("(a) Cell Tipping Risk (%, VegLoss_Rec, Monthly Add)")
    cb = fig.colorbar(sc, ax=ax, shrink=0.88)
    cb.set_label("Tipping probability (%)")

    # (b) Tipping area % decomposition (Local_only vs VegLoss_Rec W26 vs UTrack ERA5)
    ax = fig.add_subplot(gs[1])
    scens = ["CESM_full_prop", "CESM_half_monthly_add", "CESM_R2_box_only",
             "CESM_full_monthly_add", "CESM_full_monthly_hyb", "Hogner_8Sv_vs_CESM_N"]
    slabels = ["CESM\nprop", "CESM ½\nmon add", "R2 box\n(90 cells)", "CESM full\nmon add", "CESM full\nmon hyb", "Högner\n8Sv+CN"]
    x = np.arange(len(scens))
    bw = 0.25
    v_off = [p2["core_scenarios"][s]["Local_only"]["basin_tip_area_pct"] for s in scens]
    v_dir = [p2["core_scenarios"][s]["VegLoss_Rec"]["basin_direct_area_pct"] for s in scens]
    v_cas = [p2["core_scenarios"][s]["VegLoss_Rec"]["basin_cascade_area_pct"] for s in scens]
    ut_map = {
        "CESM_full_prop": p2["matrix_sensitivity"]["UTrack_ERA5_prop"]["basin_tip_area_pct"],
        "CESM_R2_box_only": p2["matrix_sensitivity"]["UTrack_ERA5_R2_box_only"]["basin_tip_area_pct"],
        "CESM_full_monthly_add": p2["matrix_sensitivity"]["UTrack_ERA5_monthly_add"]["basin_tip_area_pct"],
        "CESM_full_monthly_hyb": p2["matrix_sensitivity"]["UTrack_ERA5_monthly_hyb"]["basin_tip_area_pct"],
    }
    ax.bar(x - bw, v_off, bw, color="#999999", label="Local only (no forest-loss rec.)")
    ax.bar(x, v_dir, bw, color="#2b83ba", label="VegLoss_Rec W26 (direct)")
    ax.bar(x, v_cas, bw, bottom=v_dir, color="#d7191c", label="VegLoss_Rec W26 (+cascade)")
    ut_x = [i for i, s in enumerate(scens) if s in ut_map]
    ut_v = [ut_map[scens[i]] for i in ut_x]
    ax.bar(np.array(ut_x) + bw, ut_v, bw, color="#1b9e77", label="VegLoss_Rec (UTrack ERA5)")
    ax.set_xticks(x); ax.set_xticklabels(slabels, fontsize=7.1)
    ax.set_ylabel("Basin area tipped (%)")
    ax.set_title("(b) Cusp-Network Tipping (Forest-Loss Cascades Only)")
    ax.legend(loc="upper left", fontsize=6.5, framealpha=0.92)

    # (c) Phase diagram (dPsi x div_lat, VegLoss_Rec)
    ax = fig.add_subplot(gs[2])
    ph = p2["phase_dPsi_divlat"]
    X, Y = np.meshgrid(ph["dPsi_Sv"][1:], ph["div_lat"])
    Z = np.array(ph["basin_tip_VegLoss_Rec"])[:, 1:]
    Zp = np.array(ph["basin_dP_ann_mm"])[:, 1:]
    Zm = np.array(ph["basin_dMCWD_mm"])[:, 1:]
    cf = ax.contourf(X, Y, Z, levels=12, cmap="magma_r")
    c1 = ax.contour(X, Y, Zp, levels=[0.0], colors=["cyan"], linewidths=1.8, linestyles=["-"])
    c2 = ax.contour(X, Y, Zm, levels=[0.0], colors=["lime"], linewidths=1.8, linestyles=["--"])
    ax.clabel(c1, fmt="ΔP=0", fontsize=7.5)
    ax.clabel(c2, fmt="ΔMCWD=0", fontsize=7.5)
    ax.set_xlabel("AMOC weakening ΔΨ (Sv)")
    ax.set_ylabel("Dividing latitude φ_div (°N)")
    ax.set_title("(c) Phase Space: Tipped Area % (VegLoss_Rec)")
    cb = fig.colorbar(cf, ax=ax, shrink=0.88)
    cb.set_label("Tipped area (%)")

    fig.subplots_adjust(left=0.05, right=0.97, top=0.90, bottom=0.15)
    fig.savefig(os.path.join(FIG_DIR, "fig3_cusp_network_results.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig4():
    p1 = json.load(open(os.path.join(RES_DIR, "part1_moisture_recycling.json")))
    p3 = json.load(open(os.path.join(RES_DIR, "part3_fire_treecover.json")))
    bv = p3["baseline_validation"]

    fig = plt.figure(figsize=(15.2, 4.4))
    gs = GridSpec(1, 3, width_ratios=[1.10, 1.25, 1.08], wspace=0.32)

    # (a) Part 3 Observational Baseline Validation
    ax = fig.add_subplot(gs[0])
    cats = ["Obs W26\n2015", "MODIS KDE\nT₀ (det)", "MAP fire\n(σ_JD)", "MCWD fire\n(σ_JD)", "MCWD fire\n(σ_HI)"]
    x = np.arange(len(cats))
    bw = 0.25
    bas_T = [100 * bv["observed_W26_2015"]["basin_mean"],
             100 * bv["model_det_T0"]["basin_mean_T"],
             100 * bv["model_MAP_VegRec_sigJD"]["basin_mean_T"],
             100 * bv["model_MCWD_VegRec_sigJD"]["basin_mean_T"],
             100 * bv["model_MCWD_VegRec_sigHI"]["basin_mean_T"]]
    N_T = [100 * bv["observed_W26_2015"]["N_mean"],
           100 * bv["model_det_T0"]["N_mean_T"],
           100 * bv["model_MAP_VegRec_sigJD"]["N_mean_T"],
           100 * bv["model_MCWD_VegRec_sigJD"]["N_mean_T"],
           100 * bv["model_MCWD_VegRec_sigHI"]["N_mean_T"]]
    S_T = [100 * bv["observed_W26_2015"]["S_mean"],
           100 * bv["model_det_T0"]["S_mean_T"],
           100 * bv["model_MAP_VegRec_sigJD"]["S_mean_T"],
           100 * bv["model_MCWD_VegRec_sigJD"]["S_mean_T"],
           100 * bv["model_MCWD_VegRec_sigHI"]["S_mean_T"]]
    deg_p = [bv["observed_W26_2015"]["area_lt60_pct"],
             bv["model_det_T0"]["area_lt60_pct"],
             bv["model_MAP_VegRec_sigJD"]["deg_pct"],
             bv["model_MCWD_VegRec_sigJD"]["deg_pct"],
             bv["model_MCWD_VegRec_sigHI"]["deg_pct"]]
    ax.bar(x - bw, N_T, bw, color="#1b9e77", label="North mean T (%)")
    ax.bar(x, bas_T, bw, color="#2b83ba", label="Basin mean T (%)")
    ax.bar(x + bw, S_T, bw, color="#fdae61", label="South mean T (%)")
    ax.plot(x, deg_p, "ko--", lw=1.6, ms=5, label="Area <60% / deg (%)")
    ax.set_xticks(x); ax.set_xticklabels(cats, fontsize=6.9)
    ax.set_ylabel("Tree cover / degraded area (%)")
    ax.set_ylim(0, 102)
    ax.set_title("(a) Part 3 Calibrated Baseline Validation (ΔΨ=0)")
    ax.legend(loc="upper right", fontsize=6.4, ncol=2, framealpha=0.9)

    # (b) Calibrated Part 3 paired CRN delta degraded area % (NO double counting: R_OFF vs VegRec) + CRU-BC +9N
    ax = fig.add_subplot(gs[1])
    scens = ["CESM_full_prop", "CESM_full_monthly_add", "CESM_full_monthly_hyb", "CESM_R2_box_only", "Hogner_8Sv_vs_CESM_N"]
    slabels = ["CESM\nprop", "CESM mon\nadd", "CESM mon\nhyb", "R2 box\n(90c)", "Högner\n8Sv", "CRU-BC\n≤9°N (for)"]
    x = np.arange(len(slabels))
    bw = 0.20
    for j, (ck, cl, col) in enumerate([
        ("FIRE_MAP_R_OFF", "MAP, R OFF", "#bdbdbd"),
        ("FIRE_MAP_VegRec", "MAP, VegRec", "#74add1"),
        ("FIRE_MCWD_R_OFF", "MCWD, R OFF", "#fdae61"),
        ("FIRE_MCWD_VegRec", "MCWD, VegRec", "#d7191c"),
    ]):
        vals = [p3["core_scenarios"][s][ck]["delta_final_deg_pct"] for s in scens]
        errs = [1.96 * p3["core_scenarios"][s][ck]["delta_final_deg_SE_pct"] for s in scens]
        ax.bar(x[:-1] + (j - 1.5) * bw, vals, bw, yerr=errs, capsize=2.0, color=col, label=cl)
    # Add CRU-BC forested <=+9N add & hyb VegRec bars in final slot
    ext_f = p3["extended_greater_amazon_CRU_BC"]["domain_sweeps"]["forested_MODIS_ge_0.45"]["max_lat_9N"]
    ax.bar(x[-1] - 0.14, ext_f["stoch_add_VegRec_ddeg_pct"], 0.25,
           yerr=1.96 * ext_f["stoch_add_VegRec_SE_pct"], capsize=2.0, color="#984ea3", label="CRU-BC ≤9°N add")
    ax.bar(x[-1] + 0.14, ext_f["stoch_hyb_VegRec_ddeg_pct"], 0.25,
           yerr=1.96 * ext_f["stoch_hyb_VegRec_SE_pct"], capsize=2.0, color="#e7298a", label="CRU-BC ≤9°N hyb")
    ax.axhline(0, color="k", lw=0.8)
    ax.axvline(4.5, color="gray", ls=":", lw=0.9)
    ax.set_xticks(x); ax.set_xticklabels(slabels, fontsize=6.9)
    ax.set_ylim(-3.75, 3.15)
    ax.set_ylabel("Δ Degraded forest area vs baseline (%)")
    ax.set_title("(b) MODIS-KDE Model (VegRec Only, No Double Count)")
    ax.legend(loc="upper left", fontsize=6.2, ncol=2, framealpha=0.94)

    # (c) Convergence: Part 1 Neumann series + inset Part 3 dt convergence (VegRec)
    ax = fig.add_subplot(gs[2])
    nc5 = p1["neumann_convergence"]["beta_0.5"]
    nc1 = p1["neumann_convergence"]["beta_1.0"]
    ax.semilogy([r["k"] for r in nc5], [max(r["rel_l2_err"], 1e-16) for r in nc5], "o-", color="#2b83ba", lw=2, label="Neumann rel. L₂ err (β=0.5)")
    ax.semilogy([r["k"] for r in nc1], [max(r["rel_l2_err"], 1e-16) for r in nc1], "s--", color="#d7191c", lw=2, label="Neumann rel. L₂ err (β=1.0)")
    ax.set_xlabel("Neumann truncation order k")
    ax.set_ylabel("Relative L₂ error")
    ax.set_title("(c) Numerical Convergence (Neumann & Part 3 Δt)")
    ax.grid(alpha=0.3)
    ax.legend(loc="lower left", fontsize=6.8)
    axin = ax.inset_axes([0.59, 0.58, 0.39, 0.35])
    axin.set_facecolor("white")
    dtc = p3["convergence_dt"]
    vals_dt = [r["delta_deg_pct"] for r in dtc]
    axin.errorbar([r["dt"] for r in dtc], vals_dt,
                  yerr=[1.96 * r["delta_deg_SE_pct"] for r in dtc], fmt="o-", color="#1b9e77", ms=4, lw=1.4)
    axin.set_xlabel("Δt (yr)", fontsize=6.8, labelpad=1)
    axin.set_ylabel("Δdeg (%)", fontsize=6.8, labelpad=1, bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
    axin.set_ylim(min(vals_dt) - 0.55, max(vals_dt) + 0.55)
    axin.tick_params(labelsize=6.3)
    axin.set_title("Part 3 Δt conv.", fontsize=6.9)

    fig.subplots_adjust(left=0.05, right=0.98, top=0.90, bottom=0.15)
    fig.savefig(os.path.join(FIG_DIR, "fig4_fire_treecover_and_convergence.png"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Generated figures in", FIG_DIR)
