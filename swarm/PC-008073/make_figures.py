"""
Generate 3 publication-quality figures for PC-008073 directly from saved JSON
outputs in results/ and data/.
"""

import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
if BASE_DIR not in sys.path:
    sys.path.insert(0, BASE_DIR)
import pulsar_physics as pp
import population_likelihood as pl

DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")

with open(os.path.join(DATA_DIR, "atnf_clean.json")) as f:
    atnf = json.load(f)
with open(os.path.join(DATA_DIR, "kinematic_sample.json")) as f:
    kdata = json.load(f)
with open(os.path.join(RES_DIR, "kinematic_bounds.json")) as f:
    kb = json.load(f)
with open(os.path.join(RES_DIR, "population_likelihood.json")) as f:
    pop = json.load(f)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.5,
    "legend.fontsize": 7.4,
    "figure.dpi": 150,
})

# =========================================================================
# FIGURE 1: Selection-Free Conditional Kinematic-Age Constraints (35 Core)
# =========================================================================
fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.7))

# Left: M1 (35 core, w/o J2055+3630, 2% robust), M2b (Hall), M3b (core floor) + Igoshev 2019 bound
ax = axes[0]
m1_tau = [r["tau_O_Myr"] for r in kb["M1_exponential_scan"]]
m1_dll = [r["dlnL_cond"] for r in kb["M1_exponential_scan"]]
m1_rob = [r["dlnL_rob2pct"] for r in kb["M1_exponential_scan"]]

no2055_scan = kb["without_J2055_bounds"]["M1_scan_no_J2055"]
m1_no2055_tau = [r["tau_O_Myr"] for r in no2055_scan]
m1_no2055_dll = [r["dlnL_cond"] for r in no2055_scan]

m2b_tau = [r["tau_H12_Myr"] for r in kb["M2b_Hall_powerlaw_scan"]]
m2b_dll = [r["dlnL_cond"] for r in kb["M2b_Hall_powerlaw_scan"]]

ax.plot(m1_tau, m1_dll, "-o", lw=2.2, ms=4.5, color="#d62728", label=r"M1 Unfloored Ohmic (all 35 core)")
ax.plot(m1_no2055_tau, m1_no2055_dll, "-.o", lw=1.9, ms=4.2, mfc="white", color="#8c1515",
        label=r"M1 Unfloored w/o J2055+3630 (34 stars)")
ax.plot(m1_tau, m1_rob, "--", lw=1.3, color="#d62728", alpha=0.55, label=r"M1 Unfloored (2% outlier-robust)")
ax.plot(m2b_tau, m2b_dll, "-s", lw=1.9, ms=4.2, color="#9467bd", label=r"M2b Field-dep. Hall ($\alpha_B=1$)")

for fc, col, mk in [(0.40, "#ff7f0e", "^"), (0.65, "#2ca02c", "D")]:
    rows = [r for r in kb["M3b_proportional_core_scan"] if abs(r["f_core"] - fc) < 1e-6]
    ax.plot([r["tau_O_Myr"] for r in rows], [r["dlnL_cond"] for r in rows],
            f"-{mk}", lw=1.7, ms=4.2, color=col, label=rf"M3b Crustal + Core Floor ($f_c={fc:.2f}$)")

ax.axvspan(5.3, 12.2, color="#d62728", alpha=0.10, label=r"Shi & Ng (2408.14786): $8.3^{+3.9}_{-3.0}$ Myr")
ax.axvline(8.0, color="#1f77b4", lw=1.2, ls=":", label=r"Igoshev (2019) lower limit (8 Myr)")
ax.axhline(0.0, color="black", lw=0.9, ls=":")
ax.axhline(-1.9207, color="#444444", lw=1.1, ls="--", label=r"Fixed-M0 crossing ($\Delta\ln\mathcal{L}_{\rm vs\,M0}=-1.92$, not CI)")
m1_35_ci = kb["nominal_profile_intervals_vs_peak"]["M1_tauO_Myr"]["ci95_vs_peak"]
m1_no_ci = kb["without_J2055_bounds"]["nominal_profile_intervals_vs_peak"]["M1_tauO_Myr"]["ci95_vs_peak"]
ax.text(19.0, -21.5,
        f"Nominal 95% intervals vs. peak:\n"
        f"M1 (35 core): $[{m1_35_ci[0]:.1f}, \\infty)$ Myr\n"
        f"M1 (w/o J2055): $[{m1_no_ci[0]:.1f}, {m1_no_ci[1]:.0f}]$ Myr",
        bbox=dict(boxstyle="round,pad=0.30", fc="white", ec="#888888", alpha=0.92), fontsize=7.0)
ax.set_xscale("log")
ax.set_xlim(1.8, 220)
ax.set_ylim(-55, 8)
ax.set_xlabel(r"Decay timescale $\tau_O$ or $\tau_{H,12}$ (Myr)")
ax.set_ylabel(r"Conditional $\Delta\ln\mathcal{L}_{\rm kin}^{\rm cond}$ vs. Constant $B$ (M0)")
ax.set_title("(a) Kinematic-Age Constraints & Single-Pulsar Sensitivity\n(35 Core Pulsars, Retaining $f_{\\rm TM98}(P,\\alpha)$ Over $\\sigma_\\alpha=5^\\circ$)")
ax.grid(True, which="both", ls=":", alpha=0.45)
ax.legend(loc="lower right", framealpha=0.94, fontsize=6.6)

# Right: M2a Power-Law beta scan (t_m=1e5, 1e6 yr)
ax = axes[1]
for tm, col, mk, lbl in [(1.0e5, "#1f77b4", "o", r"M2a Power-law ($t_m=10^5$ yr)"),
                         (1.0e6, "#17becf", "s", r"M2a Power-law ($t_m=10^6$ yr)")]:
    rows = [r for r in kb["M2a_time_powerlaw_scan"] if abs(r["t_m_yr"] - tm) < 1.0]
    ax.plot([r["beta"] for r in rows], [r["dlnL_cond"] for r in rows], f"-{mk}", lw=2.1, ms=4.5, color=col, label=lbl)
    ax.plot([r["beta"] for r in rows], [r["dlnL_rob2pct"] for r in rows], f"--{mk}", lw=1.3, ms=3.0, color=col, alpha=0.6,
            label=lbl + " (2% robust)")

ax.axhline(0.0, color="black", lw=0.9, ls=":")
ax.axhline(-1.9207, color="#444444", lw=1.1, ls="--", label=r"Fixed-M0 crossing ($\Delta\ln\mathcal{L}_{\rm vs\,M0}=-1.92$, not CI)")
ax.axvspan(1.19, 1.85, color="#d62728", alpha=0.14, label=r"Graber+24 / Pardo-Araujo+25 ($|a_{\rm late}|=1.80^{+0.61}_{-0.65}$)")
m2a5 = kb["nominal_profile_intervals_vs_peak"]["M2a_tm1e5_beta"]
m2a6 = kb["nominal_profile_intervals_vs_peak"]["M2a_tm1e6_beta"]
m2a5_no = kb["without_J2055_bounds"]["nominal_profile_intervals_vs_peak"]["M2a_tm1e5_beta"]
m2a6_no = kb["without_J2055_bounds"]["nominal_profile_intervals_vs_peak"]["M2a_tm1e6_beta"]
y_m2a6_ci = m2a6["mle_dlnL_vs_M0"] - 1.9207
ax.annotate(
    f"Nominal 95% intervals vs. peak (35 / w/o J2055):\n"
    f"$\\beta\\in[0,{m2a5['ci95_vs_peak'][1]:.3f}]$ / $[{m2a5_no['ci95_vs_peak'][0]:.3f},{m2a5_no['ci95_vs_peak'][1]:.3f}]$ ($10^5$ yr)\n"
    f"$\\beta\\in[0,{m2a6['ci95_vs_peak'][1]:.3f}]$ / $[{m2a6_no['ci95_vs_peak'][0]:.3f},{m2a6_no['ci95_vs_peak'][1]:.3f}]$ ($10^6$ yr)\n"
    f"Fixed-M0 crossings (35): $\\beta={m2a5['fixed_M0_crossing_m1p92']:.3f}$ / ${m2a6['fixed_M0_crossing_m1p92']:.3f}$",
    xy=(m2a6["ci95_vs_peak"][1], y_m2a6_ci), xytext=(0.35, -48),
    arrowprops=dict(arrowstyle="->", color="#333333", lw=1.1),
    bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#888888", alpha=0.94), fontsize=7.2)
ax.set_xlim(0.0, 1.85)
ax.set_ylim(-150, 10)
ax.set_xlabel(r"Power-law decay index $\beta$ in $B(t)=B_0(1+t/t_m)^{-\beta}$")
ax.set_ylabel(r"Conditional $\Delta\ln\mathcal{L}_{\rm kin}^{\rm cond}$ vs. Constant $B$ (M0)")
ax.set_title("(b) Multi-Pulsar Exclusion of Steep Power-Law Decay\n(M2a $\\beta=1.80$ Disfavored at $\\Delta\\ln\\mathcal{L}=-263$ to $-1189$)")
ax.grid(True, ls=":", alpha=0.45)
ax.legend(loc="lower left", framealpha=0.94, fontsize=7.1)

plt.tight_layout()
plt.savefig(os.path.join(RES_DIR, "fig1_kinematic_exclusion.png"), bbox_inches="tight")
plt.close()

# =========================================================================
# FIGURE 2: Degeneracy, Converged Joint Profile Likelihoods & Model BICs
# =========================================================================
has_profiles = "part3C_joint_tauO_profiles" in pop
fig, axes = plt.subplots(1, 3 if has_profiles else 2, figsize=(15.4 if has_profiles else 11.8, 4.7))

# Panel (a): Part 3A Decay-Visibility Degeneracy Profile Across V1, V2, V3
ax = axes[0]
vis_meta = [
    ("V1", "#d62728", "o", "V1: No death line"),
    ("V2", "#1f77b4", "s", "V2: $L(\\dot{E})$ + Death V."),
    ("V3", "#2ca02c", "^", "V3: Emp. $S_{1400}$ + Death V."),
]
for vname, col, mk, lbl in vis_meta:
    rows = [r for r in pop["part3A_degeneracy_profiles"][vname] if r["tau_O_Myr"] != "inf(M0)"]
    ts = [float(r["tau_O_Myr"]) for r in rows]
    da = [r["dlnL_ATNF_vs_M0"] for r in rows]
    dj = [r["dlnL_joint_vs_M0"] for r in rows]
    ax.plot(ts, da, f"--{mk}", lw=1.4, ms=3.5, color=col, alpha=0.60, label=f"{vname} ATNF-only")
    ax.plot(ts, dj, f"-{mk}", lw=2.1, ms=4.5, color=col, label=f"{lbl} (Joint)")

ax.axvspan(5.3, 12.2, color="#d62728", alpha=0.10)
ax.axhline(0.0, color="black", lw=0.9, ls=":")
ax.set_xscale("log")
ax.set_xlim(2.5, 200)
ax.set_xlabel(r"Exponential decay timescale $\tau_O$ (Myr)")
ax.set_ylabel(r"$\Delta\ln\mathcal{L}$ vs. Constant $B$ (M0) of same visibility")
ax.set_title("(a) Decay-Visibility Degeneracy (V1 vs. V2/V3)\n(Omitting Death Valley Inflates Apparent Decay Gain)")
ax.grid(True, which="both", ls=":", alpha=0.45)
ax.legend(loc="center right", framealpha=0.92, fontsize=6.9)

if has_profiles:
    # Panel (b): Converged Joint 1D Profile Likelihoods & 68%/95% CIs on tau_O
    ax = axes[1]
    jprofs = pop["part3C_joint_tauO_profiles"]
    prof_styles = [
        ("V2_M1_A1_Joint", "#1f77b4", "-",  "o", "V2 M1 (A1 iso)"),
        ("V3_M1_A1_Joint", "#2ca02c", "-",  "s", "V3 M1 (A1 iso)"),
        ("V2_M1_A2_Joint", "#1f77b4", "--", "^", "V2 M1 (A2 $\\sin 2\\alpha_0$)"),
        ("V3_M1_A2_Joint", "#2ca02c", "--", "D", "V3 M1 (A2 $\\sin 2\\alpha_0$)"),
    ]
    for pk, col, ls, mk, lbl in prof_styles:
        if pk not in jprofs:
            continue
        pr = jprofs[pk]
        pts = pr["profile_points"]
        ts = [p["tau_O_Myr"] for p in pts]
        dl = [p["dlnL_joint_vs_peak"] for p in pts]
        ci95 = pr["ci95_Myr"]
        ax.plot(ts, dl, ls=ls, marker=mk, lw=1.9, ms=3.8, color=col,
                label=f"{lbl}: {pr['tau_O_MLE_Myr']:.1f} [{ci95[0]:.1f}, {ci95[1]:.1f}]")

    if "part3C_noJ2055_joint_sensitivity" in pop and "V3" in pop["part3C_noJ2055_joint_sensitivity"]:
        no2055_v3 = pop["part3C_noJ2055_joint_sensitivity"]["V3"]["profile"]
        pts_no = no2055_v3["profile_points"]
        ax.plot([p["tau_O_Myr"] for p in pts_no], [p["dlnL_joint_vs_peak"] for p in pts_no],
                ls=":", marker="x", lw=1.5, ms=4.0, color="#555555",
                label=f"V3 M1 w/o J2055: {no2055_v3['tau_O_MLE_Myr']:.1f} [{no2055_v3['ci95_Myr'][0]:.1f}, {no2055_v3['ci95_Myr'][1]:.1f}]")

    ax.axvspan(5.3, 12.2, color="#d62728", alpha=0.10, label="Shi & Ng (5.3–12.2 Myr)")
    ax.axhline(-0.50, color="#666666", lw=1.0, ls=":", label="68% profile CI ($-0.50$)")
    ax.axhline(-1.9207, color="#222222", lw=1.1, ls="--", label="95% profile CI ($-1.92$)")
    ax.set_xscale("log")
    ax.set_xlim(5.0, 230)
    ax.set_ylim(-14.0, 0.8)
    ax.set_xlabel(r"Exponential decay timescale $\tau_O$ (Myr)")
    ax.set_ylabel(r"Joint profile $\Delta\ln\mathcal{L}_{\rm joint}(\tau_O) - \ln\mathcal{L}_{\rm peak}$")
    ax.set_title("(b) Converged Joint 1D Profile Likelihoods\n(Multi-Start MLEs & 95% Profile Intervals, Myr)")
    ax.grid(True, which="both", ls=":", alpha=0.45)
    ax.legend(loc="lower center", framealpha=0.93, fontsize=6.6)

# Last panel: Converged 15-Model Joint BIC Comparison
ax = axes[2 if has_profiles else 1]
j_rows = [r for r in pop["part3B_factorial_grid"] if r["joint"]]
min_bic = min(r["BIC"] for r in j_rows)
dec_order = ["M0", "M1", "M2a", "M2b", "M3b"]
vis_order = ["V1", "V2", "V3"]
v_cols = {"V1": "#d62728", "V2": "#1f77b4", "V3": "#2ca02c"}
y_pos = np.arange(len(dec_order))
bar_h = 0.25

for idx_v, vn in enumerate(vis_order):
    vals = []
    for dn in dec_order:
        rec = [r for r in j_rows if r["vis"] == vn and r["decay"] == dn][0]
        vals.append(min(rec["BIC"] - min_bic, 900.0))
    offset = (idx_v - 1) * bar_h
    ax.barh(y_pos + offset, vals, height=bar_h, color=v_cols[vn], alpha=0.86, label=f"{vn} Joint")
    for b_i, val in enumerate(vals):
        rec = [r for r in j_rows if r["vis"] == vn and r["decay"] == dec_order[b_i]][0]
        true_dbic = rec["BIC"] - min_bic
        txt = f"+{true_dbic:.0f}" if true_dbic > 0.5 else "BEST (0)"
        ax.text(min(val + 14, 730), y_pos[b_i] + offset, txt, va="center", ha="left",
                fontsize=7.0, fontweight="bold" if true_dbic < 1 else "normal")

ax.set_yticks(y_pos)
ax.set_yticklabels(["M0\nConst B", "M1\nExp Ohmic", "M2a\nPower-Law", "M2b\nHall (a=1)", "M3b\nCore Floor"], fontsize=8.4)
ax.set_xlabel(r"Joint $\Delta{\rm BIC} = {\rm BIC} - {\rm BIC}_{\min}$ (A1 isotropic)")
ax.set_title("(c) Converged Joint Model Comparison (15 Fits)\n(V2/V3 + Slow Decay Beat V1 & Constant B)")
ax.set_xlim(0, 960)
ax.grid(True, axis="x", ls=":", alpha=0.45)
ax.legend(loc="lower right", framealpha=0.93, fontsize=7.6)

plt.tight_layout()
plt.savefig(os.path.join(RES_DIR, "fig2_degeneracy_and_joint_profiles.png"), bbox_inches="tight")
plt.close()

# =========================================================================
# FIGURE 3: ATNF v2.9.0 (P, Pdot) + Best Liouville Contours & 3-Way Attribution
# =========================================================================
fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.7))

# Left: ATNF (N=2220) + 35 kinematic pulsars (highlighting J2055+3630) + best Joint V2 M1 contours
ax = axes[0]
P_a = np.array([r["P"] for r in atnf["pulsars"]])
Pd_a = np.array([r["Pdot"] for r in atnf["pulsars"]])
ax.scatter(np.log10(P_a), np.log10(Pd_a), s=5.5, c="#4c78a8", alpha=0.35, edgecolors="none", label=f"ATNF v2.9.0 clean ($N={len(P_a)}$)")

core_k = [p for p in kdata["pulsars"] if not p["flagged_dagger"]]
other_k = [p for p in core_k if p["name"] != "J2055+3630"]
p2055 = [p for p in core_k if p["name"] == "J2055+3630"][0]
ax.scatter([np.log10(p["P"]) for p in other_k], [np.log10(p["Pdot"]) for p in other_k],
           s=34, marker="*", c="#d62728", edgecolors="black", linewidths=0.4, zorder=5, label=f"Kinematic sample (34 others)")
ax.scatter([np.log10(p2055["P"])], [np.log10(p2055["Pdot"])],
           s=58, marker="D", c="#ffbf00", edgecolors="black", linewidths=0.8, zorder=6, label="J2055+3630 (key kin. driver)")

best_v2 = min([r for r in j_rows if r["vis"] == "V2"], key=lambda r: r["BIC"])
bp = best_v2["params"]
dec_map = {"M0": 0, "M1": 1, "M2a": 2, "M2b": 3, "M3b": 5}
mid_b = dec_map[best_v2["decay"]]
p1_b = bp.get("tau_O_Myr", bp.get("beta_tm1e6", 0.0)) * (1e6 if best_v2["decay"] in ("M1", "M3b") else 1.0)
if best_v2["decay"] == "M2b":
    p1_b, p2_b = 1.0, bp["tau_H12_Myr"] * 1e6
elif best_v2["decay"] == "M3b":
    p2_b = bp["f_core"]
elif best_v2["decay"] == "M2a":
    p2_b = 1.0e6
else:
    p2_b = 0.0

lp_g = np.linspace(np.log10(0.03), np.log10(15.0), 42)
lpd_g = np.linspace(-18.0, -11.5, 42)
LP, LPD = np.meshgrid(lp_g, lpd_g, indexing="ij")
q_c = pl.build_quadrature(16, 24, 16, 16)
_, ng_c = pl.eval_atnf_grid_and_data(
    np.array([0.5]), np.array([1e-15]),
    np.ascontiguousarray(10.0 ** LP.ravel()), np.ascontiguousarray(10.0 ** LPD.ravel()),
    np.ones(LP.size), mid_b, p1_b, p2_b,
    bp["mu_logP0"], bp["sig_logP0"], bp["mu_logB0"], bp["sig_logB0"],
    0, 1, 1.0e10, 2, bp["gamma_Edot"], bp["logB_dl"], bp["sig_dl"],
    q_c["al_nodes"], q_c["al_wts"], q_c["gl_x"], q_c["gl_w"]
)
Z_c = ng_c.reshape(LP.shape)
Z_c /= max(np.max(Z_c), 1e-30)
ax.contour(LP, LPD, Z_c, levels=[0.05, 0.20, 0.50, 0.80], colors="#111111", linewidths=[0.9, 1.2, 1.6, 1.9], alpha=0.88)

lp_line = np.linspace(-1.4, 1.2, 50)
lpd_dl = 2.0 * (bp["logB_dl"] - np.log10(pp.B_EFF_COEF)) + 3.0 * lp_line
ax.plot(lp_line, lpd_dl, "--", color="#ff7f0e", lw=2.0, label=rf"Fitted death line ($\log(B/P^2)={bp['logB_dl']:.2f}$)")
lpd_b12 = 2.0 * (12.0 - np.log10(pp.B_EFF_COEF)) - lp_line
ax.plot(lp_line, lpd_b12, ":", color="#666666", lw=1.1, label=r"$B_{\rm eff}=10^{12}$ G")

ax.set_xlim(-1.55, 1.25)
ax.set_ylim(-18.2, -11.3)
ax.set_xlabel(r"$\log_{10}(P / {\rm s})$")
ax.set_ylabel(r"$\log_{10}(\dot{P})$")
ax.set_title(f"(a) ATNF v2.9.0 & Best Joint Liouville Density ({best_v2['vis']} {best_v2['decay']})\n(Contours: 5%, 20%, 50%, 80% of Peak Density)")
ax.grid(True, ls=":", alpha=0.4)
ax.legend(loc="lower right", framealpha=0.92, fontsize=7.2)

# Right: Exact 3-Way Shape Attribution Ladder (Part 3D)
ax = axes[1]
attr = pop["part3D_shape_attribution"]
pick_stages = [
    ("A0_M0_noAlign_bare",   "A0\nBare M0\n(k2=0)"),
    ("A1_M0_noAlign_beam",   "A1\n+TM98\nBeam"),
    ("A2_M0_Align_beam",     "A2\n+Align\n(k2=1)"),
    ("A3_M0_noAlign_V2",     "A3\n+V2 Vis\n(k2=0)"),
    ("A4_M0_Align_V2",       "A4\n+Align\n+V2"),
    ("A6_M1_Align_V2_Joint", "A6\n+Slow M1\n(Joint)"),
    ("A7_M3b_Align_V2_Joint","A7\n+M3b\n(Joint)"),
]
rows_p = []
lbls_p = []
for st_k, lbl in pick_stages:
    m = [r for r in attr if r["stage"] == st_k]
    if m:
        rows_p.append(m[0])
        lbls_p.append(lbl)

ll_base = rows_p[0]["lnL_ATNF"]
dlls = [r["lnL_ATNF"] - ll_base for r in rows_p]
slopes = [r["pred_stats"]["slope_dlogB_dlogTau"] for r in rows_p]
x_p = np.arange(len(rows_p))

ax.bar(x_p, dlls, width=0.58, color=["#999999", "#aec7e8", "#6baed6", "#3182bd", "#08519c", "#2ca02c", "#ff7f0e"][:len(rows_p)], alpha=0.86)
ax.set_xticks(x_p)
ax.set_xticklabels(lbls_p, fontsize=7.8)
ax.set_ylabel(r"Cumulative ATNF $\Delta\ln\mathcal{L}$ vs. Bare M0 ($k_2=0$)", color="#1f4e79")
ax.set_title("(b) Exact 3-Way Attribution of ATNF $(P, \\dot{P})$ Shape\n(Visibility/Death Valley Dominates; Slow Decay Refines Bulk)")
ax.grid(True, axis="y", ls=":", alpha=0.45)

ax2 = ax.twinx()
ax2.plot(x_p, slopes, "-D", color="#d62728", lw=2.0, ms=5.5, label=r"Predicted $d\log B / d\log\tau_{\rm ch}$")
ax2.axhline(-0.4046, color="#d62728", ls="--", lw=1.3, label=r"Observed ATNF slope ($-0.4046$)")
ax2.set_ylabel(r"$d\log_{10} B_{\rm eff} / d\log_{10}\tau_{\rm ch}$", color="#d62728")
ax2.set_ylim(-0.55, 0.10)
ax2.legend(loc="lower right", framealpha=0.92, fontsize=7.6)

plt.tight_layout()
plt.savefig(os.path.join(RES_DIR, "fig3_atnf_ppdot_and_attribution.png"), bbox_inches="tight")
plt.close()

print("Saved all 3 PC-008073 figures to", RES_DIR)
