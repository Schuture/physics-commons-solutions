#!/usr/bin/env python3
"""Generate 3 compact summary figures for PC-001252 from analysis_outputs.json."""
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parent
D = json.loads((OUT / "analysis_outputs.json").read_text(encoding="utf-8"))
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 150})

# --- Fig 1: AMOC weakening vs ocean carbon sink efficiency ratio (4C/2C) & vertical dissic/o2 ---
fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3))
rows = D["amoc_ocean"]["correlations"]["rows"]
cls_colors = {
    "severe_weakening_or_collapse": "#c0392b",
    "moderate_persistent_weakening": "#e67e22",
    "resilient_or_recovering": "#2980b9",
}
ax = axes[0]
xs, ys = [], []
for r in rows:
    m = r["model"]
    cls = D["amoc_ocean"]["models"][m]["amoc_4C_class"]
    x, y = 100.0 * r["damoc_frac"], r["eta_ratio"]
    xs.append(x); ys.append(y)
    ax.scatter(x, y, color=cls_colors[cls], s=75, zorder=4, edgecolor="k", linewidth=0.6)
    short = m.replace("-ESM-1", "").replace("-ESM1-5", "").replace("-ESM2M", "").replace("-CM6-ESMCO2", "").replace("E2.1-G-CC2", "").replace("-LM", "")
    dx, dy = (4, -10) if short == "IPSL" else ((-48, 5) if short == "NorESM2" else ((4, 5) if short != "GISS" else (6, 4)))
    ax.annotate(short, (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=8)
xg = np.linspace(-76, 10, 100)
c = D["amoc_ocean"]["correlations"]["damoc_end_vs_eta_ratio"]
ax.plot(xg, c["intercept"] + c["slope"] * (xg / 100.0), "k--", lw=1.2, alpha=0.7,
        label=f"OLS (n=8): r={c['pearson_r']:+.3f} (p={c['pearson_p']:.4f})\nLOO r∈[{c['loo_r_min']:+.2f}, {c['loo_r_max']:+.2f}]")
ax.set_xlabel(r"$\Delta$AMOC$_{\rm end}$(4C − 2C) / AMOC$_{\rm piC}$ (%)")
ax.set_ylabel(r"Ocean sink efficiency ratio $\eta_{\rm ocn}$(4C) / $\eta_{\rm ocn}$(2C)")
ax.set_title("A. AMOC weakening vs ocean sink suppression (270 yr)")
from matplotlib.lines import Line2D
handles = [
    Line2D([0], [0], marker="o", color="w", markerfacecolor=cls_colors["severe_weakening_or_collapse"], markeredgecolor="k", label="Collapse/severe (≤−40%)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor=cls_colors["moderate_persistent_weakening"], markeredgecolor="k", label="Moderate (−40 to −15%)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor=cls_colors["resilient_or_recovering"], markeredgecolor="k", label="Resilient/recovering (>−15%)"),
]
c_ng = D["amoc_ocean"]["correlations"]["damoc_end_vs_eta_ratio_no_GISS"]
ax.legend(handles=handles + [Line2D([0], [0], color="k", ls="--", label=f"r={c['pearson_r']:+.3f} (p={c['pearson_p']:.4f}), no-GISS r={c_ng['pearson_r']:+.3f}")],
          fontsize=7.2, loc="lower right")

ax = axes[1]
vp = D["amoc_ocean"]["vertical_profiles"]
layer_labels = ["0–100 m", "100–300 m", "300–1000 m", "1–2 km", ">2 km"]
layer_keys = ["0_100m", "100_300m", "300_1000m", "1000_2000m", "gt2000m"]
y_pos = np.arange(len(layer_keys))
for m, style in [("GISSE2.1-G-CC2", ("#c0392b", "-o")), ("CESM2", ("#e74c3c", "--s")),
                 ("NorESM2-LM", ("#d35400", ":^")), ("EC-Earth3-ESM-1", ("#e67e22", "-.d")),
                 ("IPSL-CM6-ESMCO2", ("#2980b9", "-v")), ("GFDL-ESM2M", ("#1f618d", "--P"))]:
    dc = vp.get(m, {}).get("dissic", {})
    if not dc:
        continue
    s0 = dc["0_100m"]["4C_270_minus_piC"]
    vals = [dc[k]["4C_270_minus_piC"] / s0 if k in dc else np.nan for k in layer_keys]
    ax.plot(vals, y_pos, style[1], color=style[0], lw=1.6, ms=5, label=m.split("-")[0].replace("E2.1", ""))
ax.invert_yaxis()
ax.set_yticks(y_pos)
ax.set_yticklabels(layer_labels)
ax.set_xlabel(r"Normalized $\Delta$DIC(4C$_{270}$ − piC) / $\Delta$DIC$_{\rm 0–100m}$")
ax.set_title("B. Ocean DIC depth penetration profile (yr 240–270)")
ax.legend(fontsize=7.5, loc="lower right")
fig.tight_layout()
fig.savefig(OUT / "fig1_amoc_ocean_efficiency.png", bbox_inches="tight")
plt.close(fig)

# --- Fig 2: Empirical post-cessation land-carbon attribution (4C vs 4>2) & 4->2 hysteresis ---
fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.3))
models_8 = [m for m in D["metadata"]["models"] if m in D["counterfactual_suite"]["empirical_land_attribution"]]
short_m = [m.split("-")[0].replace("E2.1", "") for m in models_8]
x = np.arange(len(models_8))
w = 0.27
la = D["counterfactual_suite"]["empirical_land_attribution"]
v2 = [la[m]["2C"]["dT_from_land_K"] if "2C" in la[m] else 0.0 for m in models_8]
v4 = [la[m]["4C"]["dT_from_land_K"] if "4C" in la[m] else 0.0 for m in models_8]
v42 = [la[m]["4>2"]["dT_from_land_K"] if "4>2" in la[m] else np.nan for m in models_8]
ax = axes[0]
ax.bar(x - w, v2, w, color="#3498db", label="gwl2p0 (2 °C ZE)")
ax.bar(x, v4, w, color="#e74c3c", label="gwl4p0 (4 °C ZE)")
ok42 = [i for i, v in enumerate(v42) if v is not None and not math.isnan(v)]
ax.bar(x[ok42] + w, [v42[i] for i in ok42], w, color="#8e44ad", label="4→2 overshoot ZE")
for i, v in enumerate(v42):
    if v is None or math.isnan(v):
        ax.text(x[i] + w, 0.008, "NA*", ha="center", va="bottom", fontsize=7, color="#8e44ad", fontweight="bold")
ax.axhline(0, color="k", lw=0.8)
ax.set_xticks(x)
ax.set_xticklabels(short_m, rotation=30, ha="right", fontsize=8)
ax.set_ylabel(r"Land-carbon $\Delta T_{\rm CO_2}$ contribution (K, ECS=3 K)")
ax.set_title("A. Post-cessation land-flux warming attribution")
giss_42_fl = D["land_carbon"]["branches"]["GISSE2.1-G-CC2"]["4>2"]["cum_Fland_pgc"]
ax.legend(fontsize=7.3, title=f"*GISS 4→2: no co2mass (nbp={giss_42_fl:+.1f} PgC)", title_fontsize=6.7)

ax = axes[1]
hy = D["land_carbon"]["hysteresis_4to2_vs_2C"]
hm = [m for m in D["metadata"]["models"] if m in hy and hy[m].get("dcLand_4to2_minus_2C_pgc") is not None]
xs = [hy[m]["est_dEcum_4to2_minus_2C_pgc"] for m in hm]
ys = [hy[m]["dcLand_4to2_minus_2C_pgc"] for m in hm]
ax.scatter(xs, ys, s=75, color="#8e44ad", edgecolor="k", zorder=4)
for m, xi, yi in zip(hm, xs, ys):
    off = (-46, -13) if m.startswith("NorESM2") else (5, 4)
    ax.annotate(m.split("-")[0], (xi, yi), xytext=off, textcoords="offset points", fontsize=8)
ax.set_xlim(-410, 560)
ax.axhline(0, color="k", lw=0.8, ls="--")
ax.axvline(0, color="k", lw=0.8, ls="--")
ax.set_xlabel(r"Est. $\Delta E_{\rm cum}$(4→2 − 2C) (PgC)")
ax.set_ylabel(r"$\Delta c_{\rm Land}$(4→2 − 2C) (PgC)")
ax.set_title("B. 4→2 vs 2C land stock vs cumulative-emission offset")
fig.tight_layout()
fig.savefig(OUT / "fig2_land_attribution_hysteresis.png", bbox_inches="tight")
plt.close(fig)

# --- Fig 3: Competing nonlinearity (Revelle AF vs 1/C), ECS=3 trajectory, & compound tipping across ECS=2..5 ---
fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))
ax = axes[0]
rv = D["revelle_carbonate"]["cases"]
iso_pts = [r for r in rv if not r["label"].startswith("IsoT")]
p_vals = [r["pCO2_ppm"] for r in iso_pts]
af_rel = [r["AF_eq_ocean_only_est"] / iso_pts[0]["AF_eq_ocean_only_est"] for r in iso_pts]
inv_c = [280.0 / r["pCO2_ppm"] for r in iso_pts]
psi = [r["Psi_eq_vs_PI"] for r in iso_pts]
ax.plot(p_vals, af_rel, "o-", color="#c0392b", lw=1.8, label=r"AF$_{\rm eq}$ / AF$_0$ (Revelle saturation ↑)")
ax.plot(p_vals, inv_c, "s--", color="#2980b9", lw=1.8, label=r"$C_0 / C_{\rm bg}$ (log forcing dilution ↓)")
ax.plot(p_vals, psi, "^-", color="#111111", lw=2.0, label=r"$\Psi_{\rm eq}$ = product ($\Delta T / \delta C$ rel. PI)")
dn = D["counterfactual_suite"]["dynamic_competing_nonlinearity_ECS3"]
psi_at_2c = float(np.interp(dn["C_bg_2C_ppm"], p_vals, psi))
ax.scatter([dn["C_bg_4C_ppm"]], [dn["dT_ratio_4C_over_2C_t200"] * psi_at_2c], marker="*", s=130, color="#27ae60",
           zorder=5, label=f"Dynamic 4C/2C={dn['dT_ratio_4C_over_2C_t200']:.3f} (t+200)")
ax.axhline(1.0, color="gray", lw=0.8, ls=":")
ax.set_xlabel(r"Background atmospheric CO$_2$ (ppm)")
ax.set_ylabel("Ratio relative to pre-industrial (280 ppm)")
ax.set_title("A. Revelle buffering vs log forcing dilution")
ax.legend(fontsize=6.9, loc="upper left")

ax = axes[1]
traj = D["counterfactual_suite"]["compound_trajectories_ECS3"]
yrs = np.array(traj["years"])
e3_bm = D["counterfactual_suite"]["canonical_benchmarks_millar_ar6"]["ECS_3.0"]
for pw, col, pwl in [("2C", "#2980b9", "2C"), ("4C", "#c0392b", "4C"), ("4>2", "#8e44ad", "4→2")]:
    c_rec = e3_bm[pw]["cases"]["compound_200veg_150ocn"]
    lbl = f"{pwl} (max +{c_rec['dT_max_2000_K']:.3f} K @ yr {c_rec['t_max_2000_yr']})"
    y_v = np.array(traj[f"{pw}_dT_K"])
    ax.plot(yrs, y_v, color=col, lw=1.9, label=lbl)
    im = int(np.argmax(y_v))
    ax.scatter([yrs[im]], [y_v[im]], color=col, edgecolor="k", s=45, zorder=5)
ax.axvline(349, color="gray", ls="--", lw=1.1, label="Year 349 (orig. horizon)")
cx = D["counterfactual_suite"]["compound_crossover_2C_over_4to2"]["ECS_3.0"]["crossover_yr"]
cy = D["counterfactual_suite"]["compound_crossover_2C_over_4to2"]["ECS_3.0"]["dT_at_crossover_K"]
ax.scatter([cx], [cy], marker="D", color="#27ae60", edgecolor="k", s=40, zorder=6,
           label=f"2C overtakes 4→2 (yr {cx})")
ax.set_xlabel("Years after pulse onset")
ax.set_ylabel(r"Additional warming $\Delta T$ (K)")
ax.set_title("B. Compound 350 PgC trajectory (ECS=3 K)")
ax.legend(fontsize=6.7, loc="lower right")

ax = axes[2]
tbl = D["counterfactual_suite"]["feedback_amplification_table"]
for pw, col, mk in [("2C", "#2980b9", "o"), ("4C", "#c0392b", "s"), ("4>2", "#8e44ad", "^")]:
    sub = [r for r in tbl if r["pathway"] == pw]
    ecs_v = [r["ECS"] for r in sub]
    dt_m2k = [r["dT_max_2000_K"] for r in sub]
    dt_349 = [r["dT_349_K"] for r in sub]
    ax.plot(ecs_v, dt_m2k, f"{mk}-", color=col, lw=1.8, ms=6, label=f"{pw} 0–2000 yr max")
    ax.plot(ecs_v, dt_349, f"{mk}--", color=col, lw=1.2, ms=4.5, alpha=0.75, label=f"{pw} yr-349")
    if pw == "4C":
        for r in sub:
            if not r["is_interior_max_2000"] or r["cap_hits_2000"] > 0:
                ax.scatter([r["ECS"]], [r["dT_max_2000_K"]], facecolors="white", edgecolors=col,
                           marker=mk, s=55, linewidths=1.5, zorder=6)
ax.set_xticks([2, 3, 4, 5])
ax.set_xlabel("Equilibrium climate sensitivity ECS (K)")
ax.set_ylabel(r"Additional warming $\Delta T$ (K)")
ax.set_title("C. Year-349 vs 0–2000 yr max (ECS=2–5 K)")
ax.legend(fontsize=6.6, ncol=1, loc="upper left",
          title="Open 4C: cap (ECS 2) / rising (4–5)", title_fontsize=6.4)
fig.tight_layout()
fig.savefig(OUT / "fig3_competing_nonlinearity_ecs.png", bbox_inches="tight")
plt.close(fig)
print("Saved 3 figures to", OUT)
