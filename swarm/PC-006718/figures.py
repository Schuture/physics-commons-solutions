#!/usr/bin/env python3
"""
Generate 6 clean diagnostic figures for submission/figures/.
Runs cleanly with Agg backend (1 CPU core, no GUI).
"""

import json
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))


def main():
    fig_dir = os.path.join(BASE_DIR, "figures")
    data_dir = os.path.join(BASE_DIR, "data")
    os.makedirs(fig_dir, exist_ok=True)
    tomo = json.load(open(os.path.join(data_dir, "tomography_summary.json")))
    ascent = json.load(open(os.path.join(data_dir, "ascent_suite.json")))
    post = json.load(open(os.path.join(data_dir, "joint_posterior.json")))

    # --- Figure 1: Multi-model tomography depth profile + threshold agreement + SH spectrum ---
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.3))
    colors = {"SEMUCB-WM1": "#1b4f72", "SEISGLOB2": "#b03a2e", "S40RTS": "#1e8449"}
    depths = [1000, 1200, 1400, 1500, 1600, 1800, 2000, 2200, 2400, 2500, 2600, 2700, 2800]

    ax = axes[0]
    for m, col in colors.items():
        Imag = [tomo["models"][m]["slices_abs"][str(d)]["-0.5"]["mag_comp"]["I_m2"] / 1e10 for d in depths]
        Iall = [tomo["models"][m]["slices_abs"][str(d)]["-0.5"]["all_comp"]["I_m2"] / 1e10 for d in depths]
        ax.plot(Imag, depths, "-o", color=col, lw=2, ms=3.8, label=f"{m} (mag.)")
        ax.plot(Iall, depths, "--", color=col, lw=1.1, alpha=0.7)
    ax.axhspan(1500, 2200, color="gold", alpha=0.10, label="Mid-LM window")
    ax.axhspan(2650, 2850, color="grey", alpha=0.15, label="D'' / LLSVP merge")
    ax.invert_yaxis()
    ax.set_xlabel(r"Integrated deficit $I = \int (-\delta\ln V_s)\,dA$ ($10^{10}\,\mathrm{m}^2$)")
    ax.set_ylabel("Depth (km)")
    ax.set_title(r"(a) Depth profile at $-0.5\%$ (solid: mag., dashed: all)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.0, loc="center right", framealpha=0.92)

    ax = axes[1]
    thrs = ["-0.3", "-0.5", "-0.7", "-1.0"]
    x = np.arange(len(thrs))
    w = 0.25
    for idx, (m, col) in enumerate(colors.items()):
        vals = [tomo["models"][m]["slices_abs"]["1800"][t]["mag_comp"]["I_m2"] / 1e10 for t in thrs]
        ax.bar(x + (idx - 1) * w, vals, width=w, color=col, alpha=0.88, label=m)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{t}%" for t in thrs])
    ax.set_xlabel(r"Threshold $\delta\ln V_s$")
    ax.set_ylabel(r"$I_{\mathrm{mag}}$ at 1800 km ($10^{10}\,\mathrm{m}^2$)")
    ax.set_title("(b) Cross-model agreement at $z = 1800$ km")
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(fontsize=7.8)

    ax = axes[2]
    for m, col in colors.items():
        sh = tomo["models"][m]["sh_1800"]
        pl = np.array(sh["power_by_degree"])
        tot = max(float(sh["rms_full_pct"] ** 2), 1e-12)
        cum = np.cumsum(pl) / tot
        ls = np.arange(len(pl))
        ax.plot(ls[1:], cum[1:], "-", color=col, lw=2, label=f"{m} ($\\ell\\leq 5$: {sh['band_var_frac']['L1_5']*100:.0f}%)")
    ax.axvline(5, color="grey", ls=":", lw=1.2, label=r"$\ell = 5$ (LLSVP scale)")
    ax.axvline(24, color="#7d6608", ls="--", lw=1.1, alpha=0.8, label=r"$\ell = 24$ (95% SEMUCB)")
    ax.set_xlabel(r"Spherical harmonic degree $\ell$")
    ax.set_ylabel("Cumulative variance fraction at 1800 km")
    ax.set_title("(c) Spectral power at $z = 1800$ km")
    ax.set_xlim(1, 40)
    ax.set_ylim(0, 1.03)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.0, loc="center right", framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig1_tomography_profiles.png"), dpi=160)
    plt.close(fig)

    # --- Figure 2: Von Mises ascent model profiles + retention vs sub-adiabaticity ---
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.1))
    prof = ascent["sensitivity"]["baseline"]["profiles"]
    zk = np.array(prof["z_km"])

    ax = axes[0]
    ax.plot(prof["Q_H_tot_TW"], zk, "-o", ms=2, markevery=15, color="#1b4f72", lw=2, label=r"$Q_H^{\mathrm{tot}}$ (baseline)")
    ax.plot(prof["Q_H_core_TW"], zk, "--", color="#b03a2e", lw=1.6, label=r"$Q_H^{\mathrm{core}}$ ($\Delta T \geq 5\%$ peak)")
    ax.invert_yaxis()
    ax.set_xlabel("Heat flux per conduit (TW)")
    ax.set_ylabel("Depth (km)")
    ax.set_title(r"(a) Single plume ($\Delta T_0$=550 K, $B_r$=0.2)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    ax = axes[1]
    ax.plot(prof["R_eff_km"], zk, "-", color="#1e8449", lw=2, label=r"$R_{\mathrm{eff}}$ ($1/e$ radius, km)")
    ax2 = ax.twiny()
    ax2.plot(prof["dT_max"], zk, "--", color="#884ea0", lw=1.8, label=r"$\Delta T_{\max}$ (K)")
    ax.invert_yaxis()
    ax.set_xlabel("Effective conduit radius (km)", color="#1e8449")
    ax2.set_xlabel(r"Peak excess temperature $\Delta T_{\max}$ (K)", color="#884ea0")
    ax.set_ylabel("Depth (km)")
    ax.set_title("(b) Radius contraction & cooling")
    ax.grid(True, alpha=0.3)

    ax = axes[2]
    cases = ascent["grid_cases"]
    for br, col, mk in [(0.0, "#1b4f72", "o"), (0.25, "#1e8449", "s"), (0.45, "#d68910", "^"), (0.65, "#b03a2e", "d")]:
        sub = [c for c in cases if c["params"]["dT_base"] == 550.0 and c["params"]["R_base_km"] == 250.0 and np.isclose(c["params"]["B_r"], br)]
        sub = sorted(sub, key=lambda c: c["params"]["dT_sub"])
        xs = [c["params"]["dT_sub"] for c in sub]
        ys = [c["L_200_over_2700"] for c in sub]
        ax.plot(xs, ys, f"-{mk}", color=col, lw=1.8, ms=5.5, label=f"$B_r = {br:.2f}$")
    for br, col in [(0.0, "#1b4f72"), (0.45, "#d68910")]:
        sub = [c for c in cases if c["params"]["dT_base"] == 1000.0 and c["params"]["R_base_km"] == 250.0 and np.isclose(c["params"]["B_r"], br)]
        sub = sorted(sub, key=lambda c: c["params"]["dT_sub"])
        ax.plot([c["params"]["dT_sub"] for c in sub], [c["L_200_over_2700"] for c in sub], ":", color=col, lw=1.6)
    ax.set_xlabel(r"Sub-adiabatic ambient offset $\Delta T_{\mathrm{sub}}$ (K)")
    ax.set_ylabel(r"Retention $\mathcal{L}_{200/2700} = Q_H(200)/Q_H(2700)$")
    ax.set_title("(c) Retention (solid 550 K, dot 1000 K)", fontsize=10.5)
    ax.set_ylim(0, 1.0)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig2_ascent_model.png"), dpi=160)
    plt.close(fig)

    # --- Figure 3: Joint posterior heat flux, CMB share, and Q_1000/Q_CMB vs Zhang (2026) ---
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.7))
    labels = []
    q_med, q_lo, q_hi, q_lo95, q_hi95 = [], [], [], [], []
    q_nc_med, q_nc_lo, q_nc_hi = [], [], []
    f_med, f_lo, f_hi, f_lo95, f_hi95 = [], [], [], [], []
    f1_med, f1_lo, f1_hi, f1_lo95, f1_hi95 = [], [], [], [], []
    for mode, mlab in [("thermal", "Thermal"), ("Fe_LLSVP", "Fe-LLSVP"), ("MORB", "MORB")]:
        for scen, slab in [("S1_magmatic", "S1 mag"), ("S3_plateau", "S3 plat"), ("S2_all", "S2 all")]:
            labels.append(f"{mlab}\n({slab})")
            rc = post["posteriors"][mode][scen]["with_cmb_cap"]
            rn = post["posteriors"][mode][scen]["no_cmb_cap"]
            q_med.append(rc["Q_CMB_plume_TW"]["p50"])
            q_lo.append(rc["Q_CMB_plume_TW"]["p16"])
            q_hi.append(rc["Q_CMB_plume_TW"]["p84"])
            q_lo95.append(rc["Q_CMB_plume_TW"]["p025"])
            q_hi95.append(rc["Q_CMB_plume_TW"]["p975"])
            q_nc_med.append(rn["Q_CMB_plume_TW"]["p50"])
            q_nc_lo.append(rn["Q_CMB_plume_TW"]["p16"])
            q_nc_hi.append(rn["Q_CMB_plume_TW"]["p84"])
            f_med.append(rc["f_plume"]["p50"])
            f_lo.append(rc["f_plume"]["p16"])
            f_hi.append(rc["f_plume"]["p84"])
            f_lo95.append(rc["f_plume"]["p025"])
            f_hi95.append(rc["f_plume"]["p975"])
            f1_med.append(rc["f_1000_over_CMB"]["p50"])
            f1_lo.append(rc["f_1000_over_CMB"]["p16"])
            f1_hi.append(rc["f_1000_over_CMB"]["p84"])
            f1_lo95.append(rc["f_1000_over_CMB"]["p025"])
            f1_hi95.append(rc["f_1000_over_CMB"]["p975"])

    y = np.arange(len(labels))
    ax = axes[0]
    ax.axvspan(7, 17, color="#d5f5e3", alpha=0.55, label=r"$Q_{\mathrm{CMB}} = 12 \pm 5$ TW")
    ax.axvline(12, color="#1e8449", ls="--", lw=1.2)
    ax.errorbar(q_nc_med, y + 0.16,
                xerr=[np.array(q_nc_med) - np.array(q_nc_lo), np.array(q_nc_hi) - np.array(q_nc_med)],
                fmt="s", color="#b03a2e", ms=4.5, capsize=3, alpha=0.75, label="No CMB cap (68% CI)")
    ax.errorbar(q_med, y - 0.12,
                xerr=[np.array(q_med) - np.array(q_lo95), np.array(q_hi95) - np.array(q_med)],
                fmt="none", ecolor="#1b4f72", elinewidth=1.0, alpha=0.6)
    ax.errorbar(q_med, y - 0.12,
                xerr=[np.array(q_med) - np.array(q_lo), np.array(q_hi) - np.array(q_med)],
                fmt="o", color="#1b4f72", ms=5.5, elinewidth=2.5, capsize=3, label="With CMB cap (68%/95% CI)")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel(r"Plume heat flux at CMB, $Q_{\mathrm{CMB}}^{\mathrm{plume}}$ (TW)")
    ax.set_title(r"(a) CMB plume heat flux ($\Delta T_{\mathrm{base}} \leq 1280$ K)")
    ax.set_xlim(0, 44)
    ax.grid(True, axis="x", alpha=0.3)
    ax.legend(fontsize=7.2, loc="upper right")

    ax = axes[1]
    ax.errorbar(f_med, y,
                xerr=[np.array(f_med) - np.array(f_lo95), np.array(f_hi95) - np.array(f_med)],
                fmt="none", ecolor="#1b4f72", elinewidth=1.0, alpha=0.6)
    ax.errorbar(f_med, y,
                xerr=[np.array(f_med) - np.array(f_lo), np.array(f_hi) - np.array(f_med)],
                fmt="o", color="#1b4f72", ms=5.5, elinewidth=2.5, capsize=3, label="68% / 95% CI (with CMB cap)")
    ax.axvline(0.5, color="grey", ls=":", lw=1.2, label="50% (plumes = slabs)")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel(r"$f_{\mathrm{plume}} = Q_{\mathrm{CMB}}^{\mathrm{plume}} / Q_{\mathrm{CMB}}$")
    ax.set_title("(b) Plume share of CMB heat loss")
    ax.set_xlim(0, 1.02)
    ax.grid(True, axis="x", alpha=0.3)
    ax.legend(fontsize=7.2, loc="lower left")

    ax = axes[2]
    ax.axvspan(0.35, 0.45, color="#fdebd0", alpha=0.85, label="Zhang et al. (2026):\n35–45% at 1040 km")
    ax.errorbar(f1_med, y,
                xerr=[np.array(f1_med) - np.array(f1_lo95), np.array(f1_hi95) - np.array(f1_med)],
                fmt="none", ecolor="#1b4f72", elinewidth=1.0, alpha=0.6)
    ax.errorbar(f1_med, y,
                xerr=[np.array(f1_med) - np.array(f1_lo), np.array(f1_hi) - np.array(f1_med)],
                fmt="o", color="#1b4f72", ms=5.5, elinewidth=2.5, capsize=3, label="68% / 95% CI (with CMB cap)")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel(r"$Q_{1000} / Q_{\mathrm{CMB}}$")
    ax.set_title("(c) 1000 km flux / CMB vs. Zhang (2026)")
    ax.set_xlim(0, 1.02)
    ax.grid(True, axis="x", alpha=0.3)
    ax.legend(fontsize=7.2, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_posterior_summary.png"), dpi=160)
    plt.close(fig)

    # --- Figure 4: Spearman sensitivity & MC convergence ---
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.2))
    ax = axes[0]
    sq = post["spearman_sensitivity"]["Fe_LLSVP_S3_Q_CMB_plume"]
    sf = post["spearman_sensitivity"]["Fe_LLSVP_S3_f_plume"]
    items = sorted(sq.items(), key=lambda kv: abs(kv[1]))
    names = [k for k, _ in items]
    vq = [sq[k] for k in names]
    vf = [sf[k] for k in names]
    yy = np.arange(len(names))
    ax.barh(yy - 0.18, vq, height=0.34, color="#1b4f72", label=r"$Q_{\mathrm{CMB}}^{\mathrm{plume}}$")
    ax.barh(yy + 0.18, vf, height=0.34, color="#b03a2e", alpha=0.82, label=r"$f_{\mathrm{plume}}$")
    ax.axvline(0, color="k", lw=0.8)
    ax.set_yticks(yy)
    ax.set_yticklabels(names, fontsize=8)
    ax.set_xlabel("Posterior Spearman rank correlation")
    ax.set_title(r"(a) Sensitivity (Fe-LLSVP, S3, $\Delta T_{\mathrm{base}} \leq 1280$ K)")
    ax.grid(True, axis="x", alpha=0.3)
    ax.legend(fontsize=8)

    ax = axes[1]
    mc = post["mc_convergence"]
    Ns = [c["N"] for c in mc]
    ax.semilogx(Ns, [c["Q_CMB_plume_p50"] for c in mc], "-o", color="#1b4f72", lw=2, label=r"$Q_{\mathrm{CMB}}^{\mathrm{plume}}$ median")
    ax.fill_between(Ns, [c["Q_CMB_plume_p16"] for c in mc], [c["Q_CMB_plume_p84"] for c in mc],
                    color="#1b4f72", alpha=0.18, label="68% CI")
    ax.set_xlabel("Prior Monte Carlo draws $N$")
    ax.set_ylabel(r"$Q_{\mathrm{CMB}}^{\mathrm{plume}}$ (TW)")
    ess_min = min(c["ess"] for c in mc)
    ess_max = max(c["ess"] for c in mc)
    ax.set_title(f"(b) Monte Carlo convergence (ESS: {ess_min/1e3:.1f}k–{ess_max/1e3:.1f}k)")
    ax.set_ylim(5.0, 15.0)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig4_sensitivity_convergence.png"), dpi=160)
    plt.close(fig)

    # --- Figure 5: Tomography information-content audit, dT_base cap check, & forward-filtered conduit PPC ---
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 5.1))
    audit = post["tomography_information_audit"]
    tcap = post["dT_base_cap_ablation"]

    # Panel (a): Q_CMB^plume across information subsets & dT_base limits
    ax = axes[0]
    rows = [
        ("Primary ($\\Delta T_b \\leq 1280$ K)", audit["baseline_I_1.0x"]["with_cmb_cap"], "#1b4f72"),
        ("Stricter $\\Delta T_b \\leq 1200$ K", tcap["dT_base_le_1200_dpp_drop"]["with_cmb_cap"], "#2874a6"),
        ("High $T_{\\mathrm{CMB}}$ ($\\Delta T_b \\leq 1400$ K)", tcap["dT_base_le_1400_high_Tcmb"]["with_cmb_cap"], "#2874a6"),
        ("PDE $r_{\\Delta T}, r_R$ ($\\leq 1280$ K)", tcap["pde_consistent_r_dT_r_R_le_1280"]["with_cmb_cap"], "#2874a6"),
        ("Scale $I_{\\mathrm{obs}} \\times 0.5$", audit["scale_I_0.5x"]["with_cmb_cap"], "#d68910"),
        ("Scale $I_{\\mathrm{obs}} \\times 2.0$", audit["scale_I_2.0x"]["with_cmb_cap"], "#d68910"),
        ("Wide $I_{\\mathrm{obs}}$ [0.2x, 5x]", audit["wide_I_0.2x_5.0x"]["with_cmb_cap"], "#d68910"),
        ("Contour $f_{\\mathrm{rec}}$ + broad", audit["contour_frec_broad_endmember"]["with_cmb_cap"], "#1e8449"),
        ("No tomo (Swell+Ascent+CMB)", audit["no_tomo_swell_plus_cmb"]["with_cmb_cap"], "#7d3c98"),
        ("No swell (Tomo+Priors+CMB)", audit["no_swell_tomo_plus_cmb"]["with_cmb_cap"], "#b03a2e"),
    ]
    yy = np.arange(len(rows))
    for i, (lab, r, col) in enumerate(rows):
        q50 = r["Q_CMB_plume_TW"]["p50"]
        q16 = r["Q_CMB_plume_TW"]["p16"]
        q84 = r["Q_CMB_plume_TW"]["p84"]
        ax.errorbar(q50, i, xerr=[[q50 - q16], [q84 - q50]], fmt="o", color=col, ms=5.5, elinewidth=2.2, capsize=3)
        ax.text(q84 + 0.35, i, f"{q50:.1f} ({r['f_plume']['p50']:.2f})", va="center", fontsize=7.3, color=col)
    ax.axvline(rows[0][1]["Q_CMB_plume_TW"]["p50"], color="#1b4f72", ls=":", lw=1.0, alpha=0.6)
    ax.set_yticks(yy)
    ax.set_yticklabels([r[0] for r in rows], fontsize=7.8)
    ax.invert_yaxis()
    ax.set_xlabel(r"$Q_{\mathrm{CMB}}^{\mathrm{plume}}$ (TW)  [label: median ($f_{\mathrm{plume}}$)]")
    ax.set_title("(a) Information-content & $\\Delta T_{\\mathrm{base}}$ cap audit")
    ax.set_xlim(1.5, 18.2)
    ax.grid(True, axis="x", alpha=0.3)

    # Panel (b): What tomography DOES constrain — eta_m and w_1800 shift vs I_obs scaling
    ax = axes[1]
    scales = [0.5, 1.0, 2.0]
    keys_sc = ["scale_I_0.5x", "baseline_I_1.0x", "scale_I_2.0x"]
    eta_med = [audit[k]["with_cmb_cap"]["eta_m"]["p50"] / 1e22 for k in keys_sc]
    eta_lo = [audit[k]["with_cmb_cap"]["eta_m"]["p16"] / 1e22 for k in keys_sc]
    eta_hi = [audit[k]["with_cmb_cap"]["eta_m"]["p84"] / 1e22 for k in keys_sc]
    w_med = [audit[k]["with_cmb_cap"]["w_1800_cmyr"]["p50"] for k in keys_sc]
    w_lo = [audit[k]["with_cmb_cap"]["w_1800_cmyr"]["p16"] for k in keys_sc]
    w_hi = [audit[k]["with_cmb_cap"]["w_1800_cmyr"]["p84"] for k in keys_sc]

    ax.errorbar(scales, eta_med, yerr=[np.array(eta_med) - np.array(eta_lo), np.array(eta_hi) - np.array(eta_med)],
                fmt="-o", color="#1b4f72", lw=2, ms=6, capsize=4, label=r"$\eta_m(1800\ \mathrm{km})$ ($10^{22}$ Pa s)")
    ax.set_xscale("log", base=2)
    ax.set_xticks(scales)
    ax.set_xticklabels(["0.5x", "1.0x\n(baseline)", "2.0x"])
    ax.set_xlabel(r"Scaling applied to tomographic $I_{\mathrm{obs}}$")
    ax.set_ylabel(r"Ambient viscosity $\eta_m$ ($10^{22}$ Pa s)", color="#1b4f72")
    ax.set_ylim(0, 12.5)
    ax.grid(True, alpha=0.3)

    ax_r = ax.twinx()
    ax_r.errorbar(scales, w_med, yerr=[np.array(w_med) - np.array(w_lo), np.array(w_hi) - np.array(w_med)],
                  fmt="--s", color="#b03a2e", lw=2, ms=5.5, capsize=4, label=r"Ascent speed $w_{1800}$ (cm/yr)")
    ax_r.set_ylabel(r"Ascent speed $w_{1800}$ (cm/yr)", color="#b03a2e")
    ax_r.set_ylim(0, 4.2)
    ax.set_title(r"(b) Internal $\eta_m$–$w$ trade-off vs. $I_{\mathrm{obs}}$")
    lines1, labs1 = ax.get_legend_handles_labels()
    lines2, labs2 = ax_r.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labs1 + labs2, fontsize=7.5, loc="upper center")

    # Panel (c): Forward-filtered conduit PPC vs real 1800-km tomography
    ax = axes[2]
    ppc = post["tomo_width_ppc"]
    s18_sem = tomo["models"]["SEMUCB-WM1"]["slices_abs"]["1800"]
    s18_sg2 = tomo["models"]["SEISGLOB2"]["slices_abs"]["1800"]
    s18_s40 = tomo["models"]["S40RTS"]["slices_abs"]["1800"]
    hp_sem = tomo["models"]["SEMUCB-WM1"]["sh_1800"]["Lge6_slice_05"]["mag_comp"]
    hp_sg2 = tomo["models"]["SEISGLOB2"]["sh_1800"]["Lge6_slice_05"]["mag_comp"]
    hp_s40 = tomo["models"]["S40RTS"]["sh_1800"]["Lge6_slice_05"]["mag_comp"]

    metrics = [
        ("Area $-0.5\\%$ (full)", [s18_sem["-0.5"]["mag_comp"]["area_frac"] * 100, s18_sg2["-0.5"]["mag_comp"]["area_frac"] * 100, s18_s40["-0.5"]["mag_comp"]["area_frac"] * 100], "area_05_pct", 1.0),
        ("Area $-0.5\\%$ ($\\ell\\geq 6$)", [hp_sem["area_frac"] * 100, hp_sg2["area_frac"] * 100, hp_s40["area_frac"] * 100], "hp_area_05_pct", 1.0),
        ("$I_{\\mathrm{mag}}(-0.5\\%)$ (full)", [s18_sem["-0.5"]["mag_comp"]["I_m2"] / 1e10, s18_sg2["-0.5"]["mag_comp"]["I_m2"] / 1e10, s18_s40["-0.5"]["mag_comp"]["I_m2"] / 1e10], "I_05_e10", 1.0),
        ("$n_{\\mathrm{comp}}(-0.5\\%)$", [s18_sem["-0.5"]["mag_comp"]["n_comp"], s18_sg2["-0.5"]["mag_comp"]["n_comp"], s18_s40["-0.5"]["mag_comp"]["n_comp"]], "n_comp_05", 1.0),
        ("$R_{\\mathrm{med}}$ ($-0.5\\%$)", [s18_sem["-0.5"]["mag_comp"]["R_eq_median_km"], s18_sg2["-0.5"]["mag_comp"]["R_eq_median_km"], s18_s40["-0.5"]["mag_comp"]["R_eq_median_km"]], "R_med_05_km", 1.0),
        ("$R_{\\max}$ (full)", [s18_sem["-0.5"]["mag_comp"]["R_eq_max_km"], s18_sg2["-0.5"]["mag_comp"]["R_eq_max_km"], s18_s40["-0.5"]["mag_comp"]["R_eq_max_km"]], "R_max_05_km", 1.0),
        ("$R_{\\max}$ ($\\ell\\geq 6$)", [hp_sem["R_eq_max_km"], hp_sg2["R_eq_max_km"], hp_s40["R_eq_max_km"]], "hp_R_max_05_km", 1.0),
        ("$|\\mathrm{mean}\\,\\delta\\ln V_s|$", [abs(s18_sem["-0.5"]["mag_comp"]["mean_dvs_pct"]), abs(s18_sg2["-0.5"]["mag_comp"]["mean_dvs_pct"]), abs(s18_s40["-0.5"]["mag_comp"]["mean_dvs_pct"])], "mean_dvs_05_pct", -1.0),
        ("$|\\min\\,\\delta\\ln V_s|$", [abs(s18_sem["-0.5"]["mag_comp"]["min_dvs_pct"]), abs(s18_sg2["-0.5"]["mag_comp"]["min_dvs_pct"]), abs(s18_s40["-0.5"]["mag_comp"]["min_dvs_pct"])], "min_dvs_05_pct", -1.0),
    ]
    ym = np.arange(len(metrics))
    ax.axvline(1.0, color="k", ls="--", lw=1.1, label="Real tomography mean (= 1.0)")
    for i, (mlab, real_vals, pkey, sgn) in enumerate(metrics):
        rmean = float(np.mean(real_vals))
        rlo, rhi = min(real_vals) / rmean, max(real_vals) / rmean
        ax.plot([rlo, rhi], [i, i], "-", color="grey", lw=5, alpha=0.35, label="3-model range" if i == 0 else None)
        for off, cfg, col, mk, clab in [
            (-0.22, "baseline_QBwt_L24_s3.5", "#1b4f72", "o", "Filtered PPC (L24, 3.5°)"),
            (-0.07, "baseline_QBwt_L32_s3.0", "#d68910", "s", "Filtered PPC (L32, 3.0°)"),
            (0.08,  "contour_frec_broad_QBwt_L32_s3.0", "#1e8449", "^", "Contour $f_{\\mathrm{rec}}$+broad PPC"),
        ]:
            d = ppc[cfg][pkey]
            vals = sorted([sgn * d["p16"] / rmean, sgn * d["p50"] / rmean, sgn * d["p84"] / rmean])
            lo, mid, hi = vals
            ax.errorbar(mid, i + off, xerr=[[mid - lo], [hi - mid]], fmt=mk, color=col, ms=4.2, elinewidth=1.3, capsize=2,
                        label=clab if i == 0 else None)
        # Overlay Real L<=5 alone (3-model range) vs Real L<=5 + Filtered Conduits (L>=6, 3-model range)
        sup_all = ppc["superposition_real_L1_5_plus_conduits_L32"]
        if pkey in sup_all["SEMUCB-WM1"] and pkey in sup_all["SEMUCB-WM1"]["real_L1_5_only"]:
            l15_vals = [sgn * sup_all[m]["real_L1_5_only"][pkey] / rmean for m in ["SEMUCB-WM1", "SEISGLOB2", "S40RTS"]]
            sup_meds = [sgn * sup_all[m][pkey]["p50"] / rmean for m in ["SEMUCB-WM1", "SEISGLOB2", "S40RTS"]]
            l15_lo, l15_mid, l15_hi = min(l15_vals), float(np.median(l15_vals)), max(l15_vals)
            sup_lo, sup_mid, sup_hi = min(sup_meds), float(np.median(sup_meds)), max(sup_meds)
            if l15_lo < 3.45:
                ax.errorbar(min(l15_mid, 3.45), i + 0.19,
                            xerr=[[max(0.0, min(l15_mid, 3.45) - l15_lo)], [max(0.0, min(l15_hi, 3.45) - min(l15_mid, 3.45))]],
                            fmt="D", mfc="white", mec="#7d3c98", ecolor="#7d3c98", ms=4.3, elinewidth=1.2, capsize=2,
                            label=r"Real $\ell\leq 5$ alone (3-model range)" if i == 0 else None)
                if l15_hi > 3.45:
                    ax.text(3.43, i - 0.10, f"max {l15_hi:.1f}" + r"$\rightarrow$", fontsize=5.8, color="#7d3c98",
                            ha="right", va="bottom")
            ax.errorbar(sup_mid, i + 0.32,
                        xerr=[[sup_mid - sup_lo], [sup_hi - sup_mid]],
                        fmt="D", color="#7d3c98", ms=4.2, elinewidth=1.4, capsize=2,
                        label=r"Real $\ell\leq 5$ + conduits (3-model med.)" if i == 0 else None)
    ax.set_yticks(ym)
    ax.set_yticklabels([m[0] for m in metrics], fontsize=7.6)
    ax.set_ylim(12.3, -0.6)
    ax.set_xlabel("Model / Real 3-model mean")
    ax.set_title("(c) Filtered conduit PPC vs. tomography")
    ax.set_xlim(0.0, 3.60)
    ax.grid(True, axis="x", alpha=0.3)
    ax.legend(fontsize=5.6, loc="lower center", ncol=2, columnspacing=0.65, handletextpad=0.35, borderpad=0.3, framealpha=0.95)

    fig.tight_layout(pad=1.2)
    fig.savefig(os.path.join(fig_dir, "fig5_tomography_audit_and_widths.png"), dpi=160)
    plt.close(fig)

    # --- Figure 6: Empirical stacked 1800-km radial plume profiles & bottom-up generative Bayesian check ---
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.5))

    # Panel (a): Stacked empirical FR15 radial plume profiles (L>=6) & filter-radius degeneracy
    ax = axes[0]
    for m, col, mk in [("SEMUCB-WM1", "#1b4f72", "o"), ("SEISGLOB2", "#b03a2e", "s"), ("S40RTS", "#1e8449", "^")]:
        rs = tomo["models"][m]["radial_stack_1800"]
        re = np.array(rs["r_eval_km"])
        nh = np.array(rs["Lge6_stack_norm"])
        ax.plot(re, nh, f"-{mk}", color=col, lw=1.8, ms=4.2,
                label=f"{m} stack ($n={rs['n_fr15_plumes']}$, $R_{{1/e}}={rs['Lge6_stack_R_1e_km']:.0f}$ km)")
    rs_sem = tomo["models"]["SEMUCB-WM1"]["radial_stack_1800"]
    re_s = np.array(rs_sem["r_eval_km"])
    fit24 = rs_sem["gaussian_fits_Lge6"]["L24_s3.5"]
    fit32 = rs_sem["gaussian_fits_Lge6"]["L32_s3.0"]
    fit40 = rs_sem["gaussian_fits_Lge6"]["L40_s2.5"]
    ax.plot(re_s, fit24["pred_norm_profile"], ":", color="#555555", lw=1.8,
            label=f"Filter $L_{{24}}, 3.5^\\circ$: $R_{{\\mathrm{{true}}}}={fit24['best_R_true_km']:.0f}^*$ km (edge)")
    ax.plot(re_s, fit32["pred_norm_profile"], "--", color="#111111", lw=1.9,
            label=f"Filter $L_{{32}}, 3.0^\\circ$ (SEMUCB): {fit32['best_R_true_km']:.0f} km")
    ax.plot(re_s, fit40["pred_norm_profile"], "-.", color="#7d3c98", lw=1.6, alpha=0.85,
            label=f"Filter $L_{{40}}, 2.5^\\circ$ (SEMUCB): {fit40['best_R_true_km']:.0f} km")
    ax.axhline(-1.0 / np.e, color="grey", ls=":", lw=1.0)
    ax.axhline(0.0, color="k", lw=0.7, alpha=0.5)
    # Compact box showing full 3-model x 3-filter spread + sharp-truncation degeneracy (R_true km / RMSE)
    lines_box = ["Deconvolved $R_{\\mathrm{true}}$ km (RMSE):"]
    for fk, fl in [("L24_s3.5", "L24"), ("L32_s3.0", "L32"), ("L40_s2.5", "L40")]:
        parts = []
        for m, ms in [("SEMUCB-WM1", "SE"), ("SEISGLOB2", "SG"), ("S40RTS", "S4")]:
            fv = tomo["models"][m]["radial_stack_1800"]["gaussian_fits_Lge6"][fk]
            st = "*" if fv.get("hit_lower_bound", fv["best_R_true_km"] <= 100.0) else ""
            parts.append(f"{ms}:{fv['best_R_true_km']:.0f}{st}({fv['rmse_norm']:.3f})")
        lines_box.append(f"{fl}: " + " ".join(parts))
    parts_sh = []
    for m, ms in [("SEMUCB-WM1", "SE"), ("SEISGLOB2", "SG"), ("S40RTS", "S4")]:
        fv = tomo["models"][m]["radial_stack_1800"]["gaussian_fits_Lge6_sharp"]["L32_s0.0"]
        parts_sh.append(f"{ms}:{fv['best_R_true_km']:.0f}({fv['rmse_norm']:.3f})")
    lines_box.append("L32(σ=0): " + " ".join(parts_sh))
    lines_box.append("(* = 100 km lower search edge)")
    ax.text(0.98, 0.03, "\n".join(lines_box), transform=ax.transAxes, fontsize=5.5,
            family="monospace", ha="right", va="bottom",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#cccccc", alpha=0.94))
    ax.set_xlabel("Arc distance from plume axis at 1800 km (km)")
    ax.set_ylabel(r"Normalized $\delta\ln V_s$ ($\ell \geq 6$ conduit band)")
    ax.set_title(r"(a) FR15 $\ell \geq 6$ radial stacks & filter–radius degeneracy")
    ax.set_xlim(0, 1050)
    ax.set_ylim(-1.08, 0.34)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=6.3, loc="upper left", framealpha=0.93, borderpad=0.3)

    # Panel (b): Top-down (I_obs sampled) vs Independent Bottom-Up Generative (dT_base ~ U[350,1280] K)
    ax = axes[1]
    bu = post["bottom_up_generative_check"]
    pairs = [
        ("Primary (S3 + Tomo box)", audit["baseline_I_1.0x"]["with_cmb_cap"], bu["tomo_box_S3_cmb"]),
        ("Tight Tomo (16.85±3)", None, bu["tomo_tight_16.85_S3_cmb"]),
        ("Scale $I_{\\mathrm{obs}} \\times 0.5$", audit["scale_I_0.5x"]["with_cmb_cap"], bu["tomo_box_0.5x_S3_cmb"]),
        ("Scale $I_{\\mathrm{obs}} \\times 2.0$", audit["scale_I_2.0x"]["with_cmb_cap"], bu["tomo_box_2.0x_S3_cmb"]),
        ("No tomo (S3 + CMB)", audit["no_tomo_swell_plus_cmb"]["with_cmb_cap"], bu["no_tomo_S3_cmb"]),
        ("No swell (Tomo + CMB)", audit["no_swell_tomo_plus_cmb"]["with_cmb_cap"], bu["no_swell_tomo_box_cmb"]),
        ("Magmatic S1 + Tomo", post["posteriors"]["Fe_LLSVP"]["S1_magmatic"]["with_cmb_cap"], bu["tomo_box_S1_cmb"]),
    ]
    yp = np.arange(len(pairs))
    for i, (lab, r_td, r_bu) in enumerate(pairs):
        if r_td is not None:
            q50, q16, q84 = r_td["Q_CMB_plume_TW"]["p50"], r_td["Q_CMB_plume_TW"]["p16"], r_td["Q_CMB_plume_TW"]["p84"]
            ax.errorbar(q50, i - 0.14, xerr=[[q50 - q16], [q84 - q50]], fmt="o", color="#1b4f72", ms=5.2, elinewidth=2.0, capsize=3,
                        label="Main model (invert $I_{\\mathrm{obs}}$, $\\Delta T_b \\leq 1280$ K)" if i == 0 else None)
        q50b, q16b, q84b = r_bu["Q_CMB_plume_TW"]["p50"], r_bu["Q_CMB_plume_TW"]["p16"], r_bu["Q_CMB_plume_TW"]["p84"]
        ax.errorbar(q50b, i + (0.14 if r_td is not None else 0.0), xerr=[[q50b - q16b], [q84b - q50b]], fmt="s", color="#b03a2e", ms=5.0, elinewidth=2.0, capsize=3,
                    label="Bottom-up generative ($\\Delta T_b \\sim U[350,1280]$ K)" if i == 0 else None)
        ax.text(max(q84b, r_td["Q_CMB_plume_TW"]["p84"] if r_td else q84b) + 0.3, i,
                f"{q50b:.1f} ({r_bu['f_plume']['p50']:.2f})", va="center", fontsize=7.5, color="#b03a2e")
    ax.set_yticks(yp)
    ax.set_yticklabels([p[0] for p in pairs], fontsize=8)
    ax.set_ylim(7.9, -0.6)
    ax.set_xlabel(r"$Q_{\mathrm{CMB}}^{\mathrm{plume}}$ (TW)  [red label: bottom-up median ($f_{\mathrm{plume}}$)]")
    ax.set_title("(b) Main vs. bottom-up generative Bayesian check")
    ax.set_xlim(1.5, 18.0)
    ax.grid(True, axis="x", alpha=0.3)
    ax.legend(fontsize=7.3, loc="lower center", framealpha=0.95)

    fig.tight_layout(pad=1.2)
    fig.savefig(os.path.join(fig_dir, "fig6_radial_profile_and_bottomup.png"), dpi=160)
    plt.close(fig)
    print(f"Saved 6 figures to {fig_dir}/")


if __name__ == "__main__":
    main()
