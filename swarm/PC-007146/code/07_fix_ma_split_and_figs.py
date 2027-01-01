#!/usr/bin/env python3
"""
Quick fix for MA_low/high_rel_r (using exact float64 bin-median MA(r) = 0.0368 * (r/Rs)^1.192
instead of float32 polyfit) and upgraded publication figures fig2 and fig3.
"""
import json, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
SUB_DIR = os.path.abspath(os.path.join(CODE_DIR, ".."))
import importlib.util
spec = importlib.util.spec_from_file_location("geom", os.path.join(CODE_DIR, "03_geometry_theory.py"))
geom = importlib.util.module_from_spec(spec); spec.loader.exec_module(geom)

data_dir = os.path.join(SUB_DIR, "data")
fig_dir = os.path.join(SUB_DIR, "figures")

df_l26 = pd.read_csv(os.path.join(data_dir, "events_L26.csv.gz"))
df_sum = pd.read_csv(os.path.join(data_dir, "encounter_summary.csv"))
df_prof_A = pd.read_csv(os.path.join(data_dir, "profile_likelihood_A.csv"))
df_gmc = pd.read_csv(os.path.join(data_dir, "topology_cylinder_ring_converged.csv"))
df_bf = pd.read_csv(os.path.join(data_dir, "bootstrap_M3_full.csv.gz"))
df_bs = pd.read_csv(os.path.join(data_dir, "bootstrap_M1_const.csv.gz"))
with open(os.path.join(data_dir, "bootstrap_ci_summary.json")) as f:
    ci = json.load(f)
ex = dict(np.load(os.path.join(data_dir, "exposure_30s.npz")))

# Exact float64 bin-median MA(r) fit
r_x = ex["r_Rsun"].astype(np.float64)
ma_x = ex["MA"].astype(np.float64)
ok = np.isfinite(r_x) & (r_x > 0) & np.isfinite(ma_x) & (ma_x > 0)
edges = np.linspace(10, 55, 19)
mr, mm = [], []
for i in range(18):
    k = ok & (r_x >= edges[i]) & (r_x < edges[i + 1])
    if np.sum(k) > 50:
        mr.append(0.5 * (edges[i] + edges[i + 1]))
        mm.append(np.median(ma_x[k]))
p = np.polyfit(np.log(mr), np.log(mm), 1)
ma_c, ma_p = float(np.exp(p[1])), float(p[0])
print(f"Exact median-MA(r) = {ma_c:.4f} * (r/Rs)^{ma_p:.3f}")

# Recompute MA_low_rel_r and MA_high_rel_r cleanly
q = df_l26[(df_l26["has_qtn"] == 1) & np.isfinite(df_l26["D_vc1"]) & (df_l26["MA"] > 0) & (df_l26["VR"] > 0)].copy()
q_hi = q["MA"] > (ma_c * q["r_Rsun"] ** ma_p)
x_hi = ma_x > (ma_c * r_x ** ma_p)
rows_mh = []
for tag, ce, cx in [("MA_low_rel_r_fixed", ~q_hi, ~x_hi), ("MA_high_rel_r_fixed", q_hi, x_hi)]:
    se = q[ce]
    ec = geom.compress_exposure(ex["w_s"][cx], ex["th_b0_vc1"][cx], r_x[cx], ma_x[cx], ex["VR"][cx], ex["sp_vc1"][cx], n_bins=(6, 5, 3, 10))
    fj = geom.fit_spheroid_ppp(se["D_vc1"].to_numpy(), se["th_b0_vc1"].to_numpy(), se["r_Rsun"].to_numpy(),
                               se["MA"].to_numpy(), se["VR"].to_numpy(), se["vc1_mag"].to_numpy(),
                               ex["w_s"][cx], ex["th_b0_vc1"][cx], r_x[cx], ma_x[cx], ex["VR"][cx], ex["sp_vc1"][cx],
                               tau_min=2.0, fix_gL=0.0, fix_gA=0.0, ex_comp=ec, n_starts=3)
    fc = geom.fit_spheroid_ppp(se["D_vc1"].to_numpy(), se["th_b0_vc1"].to_numpy(), se["r_Rsun"].to_numpy(),
                               se["MA"].to_numpy(), se["VR"].to_numpy(), se["vc1_mag"].to_numpy(),
                               ex["w_s"][cx], ex["th_b0_vc1"][cx], r_x[cx], ma_x[cx], ex["VR"][cx], ex["sp_vc1"][cx],
                               tau_min=2.0, fix_gL=0.0, fix_gA=0.0, use_rate=False, ex_comp=ec, n_starts=3)
    rows_mh.append({
        "tag": tag, "ma_c": ma_c, "ma_p": ma_p, "n_ev": len(se),
        "r_med": float(se["r_Rsun"].median()), "MA_med": float(se["MA"].median()),
        "D_med_km": float(se["D_vc1"].median()),
        "Wp_joint_Mm": fj["W_perp_med_km"] / 1e3, "A0_joint": fj["A0"],
        "bL_j": fj["b_L"], "bA_j": fj["b_A"], "bpar_j": fj["b_par"], "b_n": fj["b_n"],
        "Wp_chord_Mm": fc["W_perp_med_km"] / 1e3, "A0_chord": fc["A0"], "bpar_c": fc["b_par"],
    })
    print(f"  {tag:20s}: N={len(se):4d} r={se['r_Rsun'].median():.1f} MA={se['MA'].median():.2f} "
          f"D_med={se['D_vc1'].median()/1e3:.1f}Mm | j: Wp={fj['W_perp_med_km']/1e3:.1f} A0={fj['A0']:.2f} bpar={fj['b_par']:.2f} b_n={fj['b_n']:.2f} | "
          f"c: A0={fc['A0']:.2f} bpar={fc['b_par']:.2f}")
pd.DataFrame(rows_mh).to_csv(os.path.join(data_dir, "ma_rel_r_fixed.csv"), index=False)

# Also check L26 event-level median D_SB / r across MA_low vs MA_high!
for label, ce in [("low_MA", ~q_hi), ("high_MA", q_hi)]:
    se = q[ce]
    dr = se["D_vc1"] / (se["r_Rsun"] * 695700.0)
    print(f"  Median D_vc1/r ({label:7s}, N={len(se):4d}): {dr.median():.5f} IQR [{dr.quantile(0.25):.5f}, {dr.quantile(0.75):.5f}]")

# Re-plot fig2 with full ylim so converged cylinder & ring curves are visible too!
plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 150})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.4))
llj_max = df_prof_A["ll_joint"].max()
llc_max = df_prof_A["ll_chord"].max()
ax1.plot(df_prof_A["A"], df_prof_A["ll_joint"] - llj_max, "o-", color="#1b9e77", lw=2, label="Spheroid (joint)")
ax1.plot(df_prof_A["A"], df_prof_A["ll_chord"] - llc_max, "s--", color="#7570b3", lw=1.8, label="Spheroid (chord-only)")
for (gn, rr), col, mk in [(("cylinder", 0.0), "#d95f02", "^"), (("ring", 3.0), "#e7298a", "D"), (("ring", 6.0), "#e6ab02", "v")]:
    sg = df_gmc[(df_gmc["geom"] == gn) & (df_gmc["ring_ratio"] == rr)]
    lbl = f"{gn}" if rr == 0 else f"ring ($R/\\Delta r={rr:.0f}$)"
    ax1.plot(sg["A"], sg["ll_joint"] - llj_max, mk + ":", color=col, ms=5.5, label=f"{lbl} (joint)")
ax1.set_xscale("log"); ax1.set_xlabel(r"Aspect ratio $A = L_\parallel / L_\perp$")
ax1.set_ylabel(r"$\Delta \ln \mathcal{L}$ (vs best constant-$A$ spheroid)")
ax1.set_ylim(-1350, 40)
ax1.axvline(1.0, color="gray", ls=":", lw=1)
ax1.axvline(0.67, color="#e41a1c", ls="--", lw=1, alpha=0.75, label="Li+2026 ($A=0.67$)")
ax1.axvline(6.5, color="#377eb8", ls="--", lw=1, alpha=0.75, label="Wyper/Laker (5–10)")
ax1.set_title("(a) Profile likelihood: spheroid vs cylinder vs ring")
ax1.legend(fontsize=7.0, loc="lower left", ncol=2)

ax2.plot(df_sum["enc"], df_sum["paper_sb_count"], "ko-", ms=4, label=f"Li et al. (2026) Table 1 ({int(df_sum['paper_sb_count'].sum()):,})")
r_corr = float(np.corrcoef(df_sum["paper_sb_count"], df_sum["our_L26_total"])[0, 1])
ax2.plot(df_sum["enc"], df_sum["our_L26_total"], "s--", color="#1b9e77", ms=4, label=f"Our L26 rebuild ({int(df_sum['our_L26_total'].sum()):,}; $r={r_corr:.3f}$)")
ax2.set_xlabel("PSP Encounter"); ax2.set_ylabel("Identified switchbacks")
ax2.set_title("(b) Catalog reproduction across E01–E24")
ax2.legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(fig_dir, "fig2_geometry_profile.png"))
plt.close(fig)

# Re-plot fig3 showing M1_const (best BIC) with 95% encounter-blocked bootstrap bands for W_par and W_perp!
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.4))
rg = np.linspace(10, 55, 80)
# M1_const bootstrap bands for W_par (= A * W_perp) and W_perp at MA=3, VR=350
Wp_boot = df_bs["W_perp_med_km"].to_numpy()[:, None] * (rg[None, :] / 30.0) ** df_bs["b_L"].to_numpy()[:, None]
Wpar_boot = Wp_boot * df_bs["A0"].to_numpy()[:, None]
Wp_med = ci["M1_const"]["W_perp_med_km"]["est"] * (rg / 30.0) ** ci["M1_const"]["b_L"]["est"]
Wpar_med = Wp_med * ci["M1_const"]["A0"]["est"]
Wp_lo, Wp_hi = np.nanquantile(Wp_boot, [0.025, 0.975], axis=0)
Wpar_lo, Wpar_hi = np.nanquantile(Wpar_boot, [0.025, 0.975], axis=0)

bL_m1 = ci["M1_const"]["b_L"]["est"]
d_over_r_med = float(np.median(q["D_vc1"] / (q["r_Rsun"] * 695700.0)))
ax1.fill_between(rg, Wp_lo / 1e3, Wp_hi / 1e3, color="#1b9e77", alpha=0.16, label=r"$W_\perp$ 95% boot (M1_const)")
ax1.plot(rg, Wp_med / 1e3, "-", color="#1b9e77", lw=2, label=rf"$W_\perp$ M1_const ($R^{{{bL_m1:.2f}}}$)")
ax1.fill_between(rg, Wpar_lo / 1e3, Wpar_hi / 1e3, color="#d95f02", alpha=0.22, label=r"$W_\parallel$ 95% boot (M1_const)")
ax1.plot(rg, Wpar_med / 1e3, "--", color="#d95f02", lw=2, label=rf"$W_\parallel$ M1_const ($R^{{{bL_m1:.2f}}}$)")
ax1.plot(rg, d_over_r_med * rg * 695.7, "k:", lw=1.6, label=rf"Median $D_{{SB}} = {d_over_r_med:.4f}\,R$")
ax1.plot(rg, (Wpar_med[np.argmin(np.abs(rg - 30.0))] / 1e3) * (rg / 30.0) ** 2.0, "r-.", lw=1.3, alpha=0.75, label=r"Mozer+2021 $L_\parallel\propto R^2$ slope")
ax1.set_xlabel(r"Heliocentric distance $R$ [$R_\odot$]"); ax1.set_ylabel(r"Characteristic scale [$10^3$ km]")
ax1.set_yscale("log"); ax1.set_ylim(2, 600); ax1.set_title(r"(a) Best-BIC scaling ($M_A=3, V_R=350$ km/s)")
ax1.legend(fontsize=7.1, loc="upper left")

# Panel (b): A0 95% bootstrap CIs (M1_const, M3_full, M5_chord) + theta<=45 + E01-E02 PS vs literature
df_sub = pd.read_csv(os.path.join(data_dir, "subset_angle_and_laker.csv")).set_index("tag")
a_th45 = float(df_sub.loc["th<=45deg", "A0_joint"])
a_e12ps = float(df_sub.loc["E01_E02_ps", "A0_joint"])
labels = ["M1_const\n(joint, best BIC)", "M3_full\n(joint, @30$R_\\odot$)", "M5_chord\n(chord-only)", r"$\theta\leq 45^\circ$" + "\n(joint)", "E01–E02\n(Parker axis)"]
ests = [ci["M1_const"]["A0"]["est"], ci["M3_full"]["A0"]["est"], ci["M5_chord"]["A0"]["est"], a_th45, a_e12ps]
los = [ci["M1_const"]["A0"]["lo95"], ci["M3_full"]["A0"]["lo95"], ci["M5_chord"]["A0"]["lo95"], np.nan, np.nan]
his = [ci["M1_const"]["A0"]["hi95"], ci["M3_full"]["A0"]["hi95"], ci["M5_chord"]["A0"]["hi95"], np.nan, np.nan]
xp = np.arange(len(labels))
for i in range(len(labels)):
    if np.isfinite(los[i]):
        ax2.errorbar(xp[i], ests[i], yerr=[[ests[i]-los[i]], [his[i]-ests[i]]], fmt="o", color="#1b9e77", ms=7, capsize=5, lw=2)
    else:
        ax2.plot(xp[i], ests[i], "s", color="#7570b3", ms=7.5)
ax2.axhline(1.0, color="gray", ls=":", lw=1.1, label="Isotropic ($A=1$)")
ax2.axhline(0.67, color="#e41a1c", ls="--", lw=1.2, label="Li+2026 ($A=0.67$)")
ax2.axhspan(5.0, 8.0, color="#377eb8", alpha=0.14, label="Wyper+2026 ($A\\sim5$–$8$)")
ax2.axhline(10.0, color="k", ls="-.", lw=1.1, label="Laker+2021 ($A\\sim10$)")
ax2.set_xticks(xp); ax2.set_xticklabels(labels, fontsize=7.8)
ax2.set_yscale("log"); ax2.set_ylim(0.04, 20.0)
ax2.set_ylabel(r"Aspect ratio $A_0 = L_\parallel / L_\perp$")
ax2.set_title("(b) Aspect ratio vs angle cut & alignment axis")
ax2.legend(fontsize=7.2, loc="lower right")
fig.tight_layout()
fig.savefig(os.path.join(fig_dir, "fig3_radial_mach_scaling.png"))
plt.close(fig)
# Export encounter-blocked bootstrap ridge correlation diagnostics (M1_const, M3_full, M5_chord)
df_bc = pd.read_csv(os.path.join(data_dir, "bootstrap_M5_chord.csv.gz"))
ridge_rows = []
for mname, dbf in [("M1_const", df_bs), ("M3_full", df_bf), ("M5_chord", df_bc)]:
    c_wa = float(np.corrcoef(np.log(dbf["W_perp_med_km"]), np.log(dbf["A0"]))[0, 1])
    c_b = float(np.corrcoef(dbf["b_L"], dbf["b_A"])[0, 1]) if dbf["b_A"].std() > 0 else np.nan
    c_g = float(np.corrcoef(dbf["g_L"], dbf["g_A"])[0, 1]) if dbf["g_A"].std() > 0 else np.nan
    ridge_rows.append({
        "model": mname, "n_boot": len(dbf),
        "corr_logWp_logA0": c_wa, "corr_bL_bA": c_b, "corr_gL_gA": c_g,
        "std_bL": float(dbf["b_L"].std()), "std_bA": float(dbf["b_A"].std()), "std_bpar": float(dbf["b_par"].std()),
        "std_gL": float(dbf["g_L"].std()), "std_gA": float(dbf["g_A"].std()), "std_gpar": float(dbf["g_par"].std()),
    })
pd.DataFrame(ridge_rows).to_csv(os.path.join(data_dir, "bootstrap_ridge_correlations.csv"), index=False)
print("Saved bootstrap_ridge_correlations.csv and updated fig2/fig3 successfully.")
