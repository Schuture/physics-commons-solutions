#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-005192."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

FIG_DIR = "submission/PC-005192/figures"
os.makedirs(FIG_DIR, exist_ok=True)
plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "figure.dpi": 150,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def make_fig1():
    d = np.load("submission/PC-005192/data/amazon_amoc_bundle.npz")
    p1 = json.load(open("submission/PC-005192/results/part1_moisture_recycling.json"))
    fig = plt.figure(figsize=(14.5, 4.4))
    gs = GridSpec(1, 3, width_ratios=[1.15, 1.15, 1.05], wspace=0.44)

    # (a) CESM1.0.5 dP map + 850 hPa wind shift + 416-cell outline
    ax = fig.add_subplot(gs[0])
    dp = d["cesm_P_off"] - d["cesm_P_on"]
    cf = ax.pcolormesh(d["c_lon"], d["c_lat"], dp, cmap="RdBu", vmin=-650, vmax=650, shading="auto")
    ax.scatter(d["lon_w"], d["lat_w"], s=4, c="k", alpha=0.35, label="416-cell basin")
    ax.axhline(-5.0, color="#1b9e77", ls="--", lw=1.2, label="5°S (Högner 2025)")
    # Wind-shift vectors (subsample every 2nd cell)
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
    ax.legend(loc="lower left", fontsize=7.2, framealpha=0.85)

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
    ut_p = "submission/PC-005192/data/utrack_matched_416.npz"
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
    ax.legend(h1 + h2, l1 + l2, loc="upper center", fontsize=6.6, ncol=2, framealpha=0.88)

    # (c) CESM1.0.5 Region 2 monthly phase reversal
    ax = fig.add_subplot(gs[2])
    p_on = d["cesm_amz_mon_P_on"].mean(1)
    p_off = d["cesm_amz_mon_P_off"].mean(1)
    se_on = d["cesm_amz_mon_P_on"].std(1, ddof=1) / np.sqrt(50)
    se_off = d["cesm_amz_mon_P_off"].std(1, ddof=1) / np.sqrt(50)
    ax.fill_between(mo, p_on - 1.96 * se_on, p_on + 1.96 * se_on, color="#2b83ba", alpha=0.22)
    ax.plot(mo, p_on, "o-", color="#2b83ba", lw=2, label="AMOC ON (2049 mm yr⁻¹, MCWD=95)")
    ax.fill_between(mo, p_off - 1.96 * se_off, p_off + 1.96 * se_off, color="#d7191c", alpha=0.22)
    ax.plot(mo, p_off, "s-", color="#d7191c", lw=2, label="AMOC OFF (1773 mm yr⁻¹, MCWD=198)")
    ax.axhline(100, color="k", ls=":", lw=1.0, label="E = 100 mm mo⁻¹ ref")
    ax.set_xticks(mo); ax.set_xticklabels(["J","F","M","A","M","J","J","A","S","O","N","D"])
    ax.set_ylabel("Precipitation (mm month⁻¹)")
    ax.set_title("(c) CESM1.0.5 Amazon Box (−8..2°N, −70..−60°W)")
    ax.set_ylim(0, 360)
    ax.legend(loc="upper left", fontsize=7.0, framealpha=0.88)

    fig.subplots_adjust(left=0.05, right=0.98, top=0.90, bottom=0.14)
    fig.savefig(os.path.join(FIG_DIR, "fig1_cesm_and_recycling_asymmetry.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig2():
    p1 = json.load(open("submission/PC-005192/results/part1_moisture_recycling.json"))
    fig = plt.figure(figsize=(14.5, 4.3))
    gs = GridSpec(1, 3, wspace=0.30)

    # (a) Analytical sign-reversal boundary: delta_VS / |delta_VN| for basin dP = 0 vs beta_S / beta_N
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
    ax.set_xlim(0.3, 2.5); ax.set_ylim(0.86, 1.20)
    ax.set_xlabel("ET elasticity ratio β_S / β_N (fixed β_N = 0.40)")
    ax.set_ylabel("Required δV_S / |δV_N| for basin ΔP = 0")
    ax.set_title("(a) Exact 2-Region Sign-Reversal Criterion")
    ax.legend(loc="upper right", fontsize=7.0, framealpha=0.9)

    # (b) S->N recycled moisture offset of Northern external drying (%)
    ax = fig.add_subplot(gs[1])
    scens = ["CESM_full_prop", "CESM_full_seas", "Hogner_8Sv_vs_CESM_N", "Hogner_8Sv_eqVol_ANN"]
    labels = ["CESM\nprop", "CESM\nseas", "Högner 8Sv\nvs CESM N", "Högner 8Sv\neq-vol ANN"]
    x = np.arange(len(scens))
    bw = 0.20
    for j, (bk, bl, col) in enumerate([("unif_0.2", "β=0.2", "#74add1"), ("unif_0.5", "β=0.5", "#2b83ba"),
                                        ("budyko", "Budyko", "#1b9e77"), ("unif_1.0", "β=1.0 (max)", "#d7191c")]):
        vals = [p1["scenarios_416"][s][bk]["SN_offset_of_N_ext_pct"] for s in scens]
        ax.bar(x + (j - 1.5) * bw, vals, bw, color=col, label=bl)
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8.0)
    ax.set_ylabel("N external drying offset by S→N (%)")
    ax.set_title("(b) Fraction of N Drying Offset by S Moisture Export")
    ax.set_ylim(-3, 18)
    ax.legend(loc="upper left", fontsize=7.2)

    # (c) Basin dP & dMCWD in CESM_full_seas vs CESM_full_prop vs Hogner_8Sv_eqVol_ANN
    ax = fig.add_subplot(gs[2])
    bkeys = ["off_0.0", "unif_0.2", "budyko", "unif_0.5", "unif_1.0"]
    blabs = ["R OFF", "β=0.2", "Budyko", "β=0.5", "β=1.0"]
    xx = np.arange(len(bkeys))
    for sn, sl, col, mk in [("CESM_full_prop", "CESM prop", "#2b83ba", "o"),
                            ("CESM_full_seas", "CESM seas", "#d7191c", "s"),
                            ("Hogner_8Sv_eqVol_ANN", "Högner eq-vol", "#1b9e77", "^")]:
        ys = [p1["scenarios_416"][sn][bk]["basin_dP_ann"] for bk in bkeys]
        ax.plot(xx, ys, marker=mk, color=col, lw=2, label=sl)
    ax.axhline(0, color="k", ls="--", lw=1.0)
    ax.set_xticks(xx); ax.set_xticklabels(blabs, fontsize=8.0)
    ax.set_ylabel("Basin-mean ΔP (mm yr⁻¹)")
    ax.set_title("(c) Recycling Response of Basin-Mean ΔP")
    ax.legend(loc="lower left", fontsize=7.5)

    fig.subplots_adjust(left=0.05, right=0.98, top=0.90, bottom=0.15)
    fig.savefig(os.path.join(FIG_DIR, "fig2_analytical_phase_and_offsets.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig3():
    p2_path = "submission/PC-005192/results/part2_cusp_network.json"
    if not os.path.exists(p2_path):
        print("Skipping fig3 (part2 not ready)")
        return
    p2 = json.load(open(p2_path))
    cm = np.load("submission/PC-005192/results/part2_cell_maps.npz")
    fig = plt.figure(figsize=(14.8, 4.4))
    gs = GridSpec(1, 3, width_ratios=[1.1, 1.15, 1.1], wspace=0.30)

    # (a) Spatial tipping probability map (CESM_full_seas, FULL_b0.5)
    ax = fig.add_subplot(gs[0])
    key = "CESM_full_seas__FULL_b0.5"
    if key not in cm:
        key = list(k for k in cm.files if k not in ("lat", "lon"))[0]
    sc = ax.scatter(cm["lon"], cm["lat"], c=100 * cm[key], cmap="inferno_r", s=26, vmin=0, vmax=100, marker="s")
    ax.axhline(-5.0, color="#1b9e77", ls="--", lw=1.2)
    ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)")
    ax.set_title("(a) Cell Tipping Risk (%, CESM seas, FULL β=0.5)")
    cb = fig.colorbar(sc, ax=ax, shrink=0.88)
    cb.set_label("Tipping probability (%)")

    # (b) Tipping area % decomposition across scenarios (R_OFF vs FULL_b0.5)
    ax = fig.add_subplot(gs[1])
    scens = ["CESM_quarter_prop", "CESM_half_prop", "CESM_full_prop", "CESM_half_seas", "CESM_full_seas", "Hogner_8Sv_CESM_N"]
    slabels = ["CESM\n¼ prop", "CESM\n½ prop", "CESM\nfull prop", "CESM\n½ seas", "CESM\nfull seas", "Högner\n8Sv+CN"]
    x = np.arange(len(scens))
    bw = 0.25
    v_off = [p2["core_scenarios"][s]["R_OFF"]["basin_tip_area_pct"] for s in scens]
    v_dir = [p2["core_scenarios"][s]["FULL_b0.5"]["basin_direct_area_pct"] for s in scens]
    v_cas = [p2["core_scenarios"][s]["FULL_b0.5"]["basin_cascade_area_pct"] for s in scens]
    ax.bar(x - bw, v_off, bw, color="#999999", label="R OFF (local only)")
    ax.bar(x, v_dir, bw, color="#2b83ba", label="FULL β=0.5 (direct)")
    ax.bar(x, v_cas, bw, bottom=v_dir, color="#d7191c", label="FULL β=0.5 (+cascade)")
    if "FULL_budyko" in p2["core_scenarios"][scens[0]]:
        v_bud = [p2["core_scenarios"][s]["FULL_budyko"]["basin_tip_area_pct"] for s in scens]
        ax.bar(x + bw, v_bud, bw, color="#1b9e77", label="FULL Budyko")
    elif "FULL_b1.0" in p2["core_scenarios"][scens[0]]:
        v_1 = [p2["core_scenarios"][s]["FULL_b1.0"]["basin_tip_area_pct"] for s in scens]
        ax.bar(x + bw, v_1, bw, color="#fdae61", label="FULL β=1.0")
    ax.set_xticks(x); ax.set_xticklabels(slabels, fontsize=7.4)
    ax.set_ylabel("Basin area tipped (%)")
    ax.set_title("(b) Extended Cusp-Network Tipping Risk")
    ax.legend(loc="upper left", fontsize=6.9)

    # (c) Phase diagram (dPsi x div_lat)
    ax = fig.add_subplot(gs[2])
    ph = p2["phase_dPsi_divlat"]
    X, Y = np.meshgrid(ph["dPsi_Sv"][1:], ph["div_lat"])
    Z = np.array(ph["basin_tip_FULL_b0.5"])[:, 1:]
    Zp = np.array(ph["basin_dP_ann_mm"])[:, 1:]
    Zm = np.array(ph["basin_dMCWD_mm"])[:, 1:]
    cf = ax.contourf(X, Y, Z, levels=12, cmap="magma_r")
    c1 = ax.contour(X, Y, Zp, levels=[0.0], colors=["cyan"], linewidths=1.8, linestyles=["-"])
    c2 = ax.contour(X, Y, Zm, levels=[0.0], colors=["lime"], linewidths=1.8, linestyles=["--"])
    ax.clabel(c1, fmt="ΔP=0", fontsize=7.5)
    ax.clabel(c2, fmt="ΔMCWD=0", fontsize=7.5)
    ax.set_xlabel("AMOC weakening ΔΨ (Sv)")
    ax.set_ylabel("Dividing latitude φ_div (°N)")
    ax.set_title("(c) Phase Space: Tipped Area % & Zero Contours")
    cb = fig.colorbar(cf, ax=ax, shrink=0.88)
    cb.set_label("Tipped area (%)")

    fig.subplots_adjust(left=0.05, right=0.97, top=0.90, bottom=0.15)
    fig.savefig(os.path.join(FIG_DIR, "fig3_cusp_network_results.png"), bbox_inches="tight")
    plt.close(fig)


def make_fig4():
    p1 = json.load(open("submission/PC-005192/results/part1_moisture_recycling.json"))
    p2_path = "submission/PC-005192/results/part2_cusp_network.json"
    p3_path = "submission/PC-005192/results/part3_fire_treecover.json"
    if not os.path.exists(p3_path):
        print("Skipping fig4 (part3 not ready)")
        return
    p2 = json.load(open(p2_path)) if os.path.exists(p2_path) else None
    p3 = json.load(open(p3_path))
    cm3 = np.load("submission/PC-005192/results/part3_cell_maps.npz")

    fig = plt.figure(figsize=(14.8, 4.4))
    gs = GridSpec(1, 3, width_ratios=[1.15, 1.05, 1.15], wspace=0.30)

    # (a) Part 3 paired CRN delta degraded area % (N vs S vs Basin)
    ax = fig.add_subplot(gs[0])
    scens = ["CESM_half_prop", "CESM_full_prop", "CESM_full_seas", "Hogner_8Sv_CESM_N"]
    slabels = ["CESM\n½ prop", "CESM\nfull prop", "CESM\nfull seas", "Högner\n8Sv+CN"]
    x = np.arange(len(scens))
    bw = 0.25
    for j, (ck, cl, col) in enumerate([("FIRE_MAP_R_OFF", "MAP fire, R OFF", "#999999"),
                                        ("FIRE_MAP_R_ON_b0.5", "MAP fire, R ON", "#2b83ba"),
                                        ("FIRE_MCWD_R_ON_b0.5", "MAP+MCWD, R ON", "#d7191c")]):
        vals = [p3["core_scenarios"][s][ck]["delta_final_deg_pct"] for s in scens]
        errs = [1.96 * p3["core_scenarios"][s][ck]["delta_final_deg_SE_pct"] for s in scens]
        ax.bar(x + (j - 1) * bw, vals, bw, yerr=errs, capsize=2.5, color=col, label=cl)
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(slabels, fontsize=8.0)
    ax.set_ylabel("Δ Degraded forest area vs baseline (%)")
    ax.set_title("(a) 2D Fire+Tree-Cover Model (200 yr, CRN)")
    ax.legend(loc="upper left", fontsize=7.0)

    # (b) Map of 200-yr dT under CESM_full_seas FIRE_MCWD_R_ON_b0.5
    ax = fig.add_subplot(gs[1])
    k = "CESM_full_seas__FIRE_MCWD_R_ON_b0.5__dT"
    sc = ax.scatter(cm3["lon"], cm3["lat"], c=cm3[k], cmap="BrBG", s=26, vmin=-0.35, vmax=0.35, marker="s")
    ax.axhline(-5.0, color="k", ls="--", lw=1.0)
    ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°N)")
    ax.set_title("(b) ΔT_final (CESM seas, Fire+MCWD+Recycling)")
    cb = fig.colorbar(sc, ax=ax, shrink=0.88)
    cb.set_label("Δ Tree cover (fraction)")

    # (c) Convergence: Neumann series + cpl_limit / dt
    ax = fig.add_subplot(gs[2])
    nc5 = p1["neumann_convergence"]["beta_0.5"]
    nc1 = p1["neumann_convergence"]["beta_1.0"]
    ax.semilogy([r["k"] for r in nc5], [max(r["rel_l2_err"], 1e-16) for r in nc5], "o-", color="#2b83ba", lw=2, label="Neumann rel. L₂ err (β=0.5)")
    ax.semilogy([r["k"] for r in nc1], [max(r["rel_l2_err"], 1e-16) for r in nc1], "s--", color="#d7191c", lw=2, label="Neumann rel. L₂ err (β=1.0)")
    ax.set_xlabel("Neumann truncation order k")
    ax.set_ylabel("Relative L₂ error")
    ax.set_title("(c) Numerical Convergence (Neumann & Inset: Δt / Cutoff)")
    ax.grid(alpha=0.3)
    ax.legend(loc="lower left", fontsize=7.0)
    # Inset showing Part 3 dt convergence
    axin = ax.inset_axes([0.56, 0.56, 0.40, 0.37])
    dtc = p3["convergence_dt"]
    axin.errorbar([r["dt"] for r in dtc], [r["delta_deg_pct"] for r in dtc],
                  yerr=[1.96 * r["delta_deg_SE_pct"] for r in dtc], fmt="o-", color="#1b9e77", ms=4, lw=1.5)
    axin.set_xlabel("Δt (yr)", fontsize=7)
    axin.set_ylabel("Δdeg (%)", fontsize=7)
    axin.tick_params(labelsize=6.5)
    axin.set_title("Part 3 Δt conv.", fontsize=7)

    fig.subplots_adjust(left=0.05, right=0.98, top=0.90, bottom=0.15)
    fig.savefig(os.path.join(FIG_DIR, "fig4_fire_treecover_and_convergence.png"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Generated figures in", FIG_DIR)
