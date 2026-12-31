#!/usr/bin/env python3
"""Generate publication-quality diagnostic figures for PC-001261."""
import csv
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mantle_thermal_models as mm


def main():
    d = os.path.dirname(os.path.abspath(__file__))
    fig_dir = os.path.join(d, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    with open(os.path.join(d, "results_summary.json")) as f:
        res = json.load(f)
    with open(os.path.join(d, "trajectories_rep.json")) as f:
        traj = json.load(f)

    # -----------------------------------------------------------------------
    # Figure 1: Backward T_p(t) trajectories & local beta_eff(T_p)
    # -----------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.8))
    ax = axes[0]
    ages_env = [1.5, 2.5, 3.5]
    # Primary H10 envelope (Herzberg et al. 2010 ambient mantle)
    ax.fill_between(ages_env, [1698, 1773, 1723], [1878, 1873, 1923],
                    color="#bdbdbd", alpha=0.60, label="H10 ambient (Herzberg+ 2010)")
    # Original wide comparison bracket outline
    ax.plot(ages_env, [1880, 2030, 2150], color="#636363", ls="--", lw=1.1, label="Original wide upper bound")
    ax.plot(ages_env, [1670, 1770, 1750], color="#636363", ls="--", lw=0.8)
    # S25 joint envelope (1.5 Ga flat Proterozoic + author-chosen >=1650 K Archean floors)
    ax.fill_between(ages_env, [1573, 1650, 1650], [1690, 1850, 2050],
                    color="#99d8c9", alpha=0.35, label="S25 joint (1.5 Ga + >=1650 K Archean)")

    specs = [
        ("M1_Ea300",             "M1 Arrhenius (Ea=300, beta_Ra=1/3)",  "#d62728", "-",  2.0),
        ("M0_b0p1",              "M0* Power-law (beta_eff=0.10)",       "#111111", "--", 1.8),
        ("M2_weak_b0p08",        "M2* Weak-beta (assumed beta_Ra=0.08)","#1f77b4", "-",  1.7),
        ("M3_dehyd_chi0p30",     "M3 Dehyd-bend (chi=0.30, H10 pass)",  "#2ca02c", "-",  2.0),
        ("M3_dehyd_chi0p85",     "M3 Dehyd-bend (chi=0.85, over-damped)","#2ca02c",":",  1.6),
        ("M4_gd_m2p4_Eh350",     "M4 FB14 avg T_l (m=2,p=4, Eh=350)",   "#ff7f0e", "--", 1.7),
        ("M4_gd_m3p4_Eh500",     "M4 FB14 avg T_l (m=3,p=4, Eh=500)",   "#ff7f0e", "-",  1.8),
        ("M4_gd_m3p5_fixTl",     "M4* Fixed-T_l variant (m=3,p=5)",     "#e377c2", "-.", 1.7),
        ("M5b_water_var_A15k",   "M5b* Author T-dep regas (A=15kK)",    "#9467bd", "-",  2.0),
        ("M5a_water_const_regas","M5a Water const-regassing",           "#9467bd", ":",  1.8),
        ("M8_stag_to_mob_3Ga",   "M8 Stag->Mob at 3.0 Ga (M1)",         "#8c564b", "-.", 1.5),
    ]
    for k, lab, col, ls, lw in specs:
        tr = traj[k]
        age = 4.5 - np.array(tr["t_gyr"])
        ax.plot(age, tr["T_p"], color=col, ls=ls, lw=lw, label=lab)
    ax.set_xlim(0.0, 4.5)
    ax.set_ylim(1500, 2600)
    ax.set_xlabel("Age (Ga)")
    ax.set_ylabel("Mantle potential temperature T_p (K)")
    ax.set_title("(a) Backward Thermal Histories (Ur_conv=0.30, Q_c=7 TW)")
    ax.legend(fontsize=6.5, loc="upper left", frameon=True)
    ax.grid(alpha=0.25)

    ax2 = axes[1]
    bp = res["beta_profiles"]
    Tp = np.array(bp["T_p"])
    for k, lab, col, ls, lw in [
        ("M1_Ea300",           "M1 Arrhenius (Ea=300, beta_Ra=1/3)", "#d62728", "-",  2.0),
        ("M0_b0p33",           "M0* Power-law (beta_eff=1/3)",       "#555555", ":",  1.6),
        ("M0_b0p1",            "M0* Power-law (beta_eff=0.10)",      "#111111", "--", 1.8),
        ("M2_weak_b0p08",      "M2* Weak-beta (beta_Ra=0.08)",       "#1f77b4", "-",  1.8),
        ("M3_dehyd_chi0p30",   "M3 Dehyd-bend (chi=0.30)",           "#2ca02c", "--", 1.8),
        ("M3_dehyd_chi0p85",   "M3 Dehyd-bend (chi=0.85)",           "#2ca02c", "-",  2.0),
        ("M4_gd_m2p4_Eh350",   "M4 FB14 avg T_l (m=2,p=4, Eh=350)",  "#ff7f0e", "--", 1.7),
        ("M4_gd_m3p4_Eh500",   "M4 FB14 avg T_l (m=3,p=4, Eh=500)",  "#ff7f0e", "-",  2.0),
        ("M4_gd_m3p5_fixTl",   "M4* Fixed-T_l variant (m=3,p=5)",    "#e377c2", "-.", 1.7),
    ]:
        ax2.plot(Tp, bp[k]["beta_eff"], color=col, ls=ls, lw=lw, label=lab)
    m0_q = res["mc_summary"]["M0_powerlaw"]["beta_H10_q16_50_84"]
    ax2.axhline(0.0, color="gray", lw=0.8)
    if m0_q:
        ax2.axhspan(m0_q[0], m0_q[2], color="#2ca02c", alpha=0.10,
                    label=f"M0* H10 q16-q84 [{m0_q[0]:.2f}, {m0_q[2]:.2f}]")
    ax2.set_ylim(-13.5, 9.0)
    ax2.set_xlabel("Mantle potential temperature T_p (K)")
    ax2.set_ylabel("Local exponent beta_eff = d ln Q / d ln (T_p - T_s)")
    ax2.set_title("(b) Temperature Dependence of Effective Exponent")
    ax2.legend(fontsize=6.8, loc="upper right", frameon=True)
    ax2.grid(alpha=0.25)
    plt.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig1_trajectories_and_beta.png"), dpi=160)
    plt.close(fig)

    # -----------------------------------------------------------------------
    # Figure 2: Prior survival across envelopes (grouped) & beta_crit(Ur, Qc)
    # -----------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 5.0))
    mc = res["mc_summary"]
    # Order: 7 explicitly modelled published laws first, then 4 assumed-exponent / author-defined variants
    ordered = [
        ("M7_continents_M1",  "M7 Continents + M1"),
        ("M8_stag_mob_M1",    "M8 Stag->Mob + M1"),
        ("M6_highQc_M1",      "M6 High Q_c + M1"),
        ("M1_arrhenius",      "M1 Arrhenius (b_Ra 0.25-1/3)"),
        ("M4_grain_damage",   "M4 FB14 grain-damage (avg T_l)"),
        ("M5a_water_const",   "M5a Water const-regassing"),
        ("M3_dehyd_bend",     "M3 Dehydration-bending"),
        ("M2_weak_beta",      "M2* Assumed weak b_Ra (0.05-0.20)"),
        ("M4_gd_fixTl",       "M4* Fixed-T_l variant (no healing)"),
        ("M5b_water_var",     "M5b* Author T-dep regassing"),
        ("M0_powerlaw",       "M0* Power-law benchmark"),
    ]
    mechs = [m for m, _ in ordered]
    labels = [l for _, l in ordered]
    y = np.arange(len(mechs))
    h10 = [mc[m]["frac_pass_H10"] for m in mechs]
    h25 = [mc[m]["frac_pass_H10_25cap"] for m in mechs]
    hwd = [mc[m]["frac_pass_H10_wide"] for m in mechs]
    bh = 0.26
    axes[0].barh(y + bh, h10, height=bh, color="#2ca02c", alpha=0.90, label="H10 (Herzberg+10 ambient)")
    axes[0].barh(y,      h25, height=bh, color="#1f77b4", alpha=0.80, label="H10_25cap (2.5 Ga <= 1873 K)")
    axes[0].barh(y - bh, hwd, height=bh, color="#bdbdbd", alpha=0.90, label="H10_wide (original, <= 2030 K)")
    axes[0].axhline(6.5, color="#333333", ls="--", lw=1.0)
    axes[0].text(0.705, 6.64, "Assumed-exponent / author-defined (*)", fontsize=6.5, ha="right", va="bottom",
                 style="italic", bbox=dict(facecolor="white", alpha=0.88, edgecolor="none", pad=1.0))
    axes[0].text(0.705, 6.34, "Explicitly modelled published laws", fontsize=6.5, ha="right", va="top",
                 style="italic", bbox=dict(facecolor="white", alpha=0.88, edgecolor="none", pad=1.0))
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(labels, fontsize=7.6)
    axes[0].set_xlim(0.0, 0.72)
    axes[0].set_xlabel("Prior-survival fraction (N = 2000 each)")
    axes[0].set_title("(a) Mechanism Survival Across Envelopes")
    axes[0].legend(fontsize=7.0, loc="lower right")
    axes[0].grid(alpha=0.25, axis="x")

    bct = res["beta_crit_table"]
    for qc, col in [(0, "#d62728"), (5, "#ff7f0e"), (10, "#1f77b4"), (15, "#2ca02c")]:
        u_s, v_s = zip(*[(r["Ur_conv"], r[f"qc{qc}_T2p5_1873"]) for r in bct if r[f"qc{qc}_T2p5_1873"] is not None])
        u_w, v_w = zip(*[(r["Ur_conv"], r[f"qc{qc}_T2p5_2030"]) for r in bct if r[f"qc{qc}_T2p5_2030"] is not None])
        axes[1].plot(u_s, v_s, "o-", color=col, lw=1.9, ms=4, label=f"Q_c = {qc} TW (H10: <=1873 K)")
        axes[1].plot(u_w, v_w, "--", color=col, lw=1.1, alpha=0.6)
    axes[1].plot([], [], "--", color="#555555", lw=1.1, label="Dashed: wide <=2030 K bound")
    axes[1].axhline(0.0, color="k", lw=0.8)
    axes[1].axhline(1.0 / 3.0, color="gray", ls=":", lw=1.1, label="Classic isoviscous beta = 1/3")
    axes[1].axvspan(0.20, 0.42, color="#aaaaaa", alpha=0.18, label="Modern Ur_conv range")
    axes[1].set_xlim(0.13, 0.67)
    axes[1].set_ylim(-3.8, 10.5)
    axes[1].set_xlabel("Present-day convective Urey ratio Ur_conv")
    axes[1].set_ylabel("Max allowed beta_crit at 2.5 Ga")
    axes[1].set_title("(b) Exact Power-Law Threshold beta_crit(Ur, Q_c)")
    axes[1].legend(fontsize=6.8, loc="upper left", frameon=True)
    axes[1].grid(alpha=0.25)
    plt.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig2_survival_and_betacrit.png"), dpi=160)
    plt.close(fig)

    # -----------------------------------------------------------------------
    # Figure 3: Discriminant observable space (v_rel(3.5 Ga) vs beta_eff) for H10 survivors
    # -----------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(7.6, 5.0))
    with open(os.path.join(d, "survivors_H10.csv")) as f:
        srows = list(csv.DictReader(f))
    palette = {
        "M0_powerlaw": "#888888", "M1_arrhenius": "#d62728", "M2_weak_beta": "#1f77b4",
        "M3_dehyd_bend": "#2ca02c", "M4_grain_damage": "#ff7f0e",
        "M5a_water_const": "#c5b0d5", "M5b_water_var": "#9467bd",
        "M6_highQc_M1": "#17becf", "M7_continents_M1": "#bcbd22", "M8_stag_mob_M1": "#8c564b",
    }
    label_map = {
        "M0_powerlaw": "M0* power-law",
        "M1_arrhenius": "M1 Arrhenius",
        "M2_weak_beta": "M2* weak beta_Ra",
        "M3_dehyd_bend": "M3 dehyd-bending",
        "M4_grain_damage": "M4 FB14 avg T_l (m2p4 only)",
        "M5a_water_const": "M5a water const",
        "M5b_water_var": "M5b* author T-dep regas",
        "M6_highQc_M1": "M6 high Q_c",
        "M8_stag_mob_M1": "M8 stag->mob",
    }
    for m in sorted({r["mech"] for r in srows}):
        if m == "M4_gd_fixTl":
            # Plot m3p5 separately from m2p4/m3p4 to show the strong row disparity
            for sub_label, cond, col, mk in [
                ("M4* fixed-T_l (m3p5)", lambda r: r["mp_case"] == "m3p5", "#e377c2", "o"),
                ("M4* fixed-T_l (m2p4/m3p4)", lambda r: r["mp_case"] in ("m2p4", "m3p4"), "#980043", "^"),
            ]:
                sub = [r for r in srows if r["mech"] == m and cond(r) and r["beta_eff"] not in ("", "nan")]
                if not sub:
                    continue
                xs = np.array([float(r["beta_eff"]) for r in sub])
                ys = np.array([float(r["v_rel_3p5"]) for r in sub])
                ok = np.isfinite(xs) & np.isfinite(ys) & (ys > 0)
                if np.any(ok):
                    ax.scatter(xs[ok], ys[ok], s=13, alpha=0.55, color=col, marker=mk,
                               label=f"{sub_label} (n={int(np.sum(ok))})")
            continue
        sub = [r for r in srows if r["mech"] == m and r["beta_eff"] not in ("", "nan")]
        if not sub:
            continue
        xs = np.array([float(r["beta_eff"]) for r in sub])
        ys = np.array([float(r["v_rel_3p5"]) for r in sub])
        ok = np.isfinite(xs) & np.isfinite(ys) & (ys > 0)
        if np.any(ok):
            ax.scatter(xs[ok], ys[ok], s=11, alpha=0.48, color=palette.get(m, "#333333"),
                       label=f"{label_map.get(m, m)} (n={int(np.sum(ok))})")
    ax.set_yscale("log")
    ax.axhline(1.0, color="k", ls="--", lw=1.0, label="Present speed v(3.5 Ga) = v_0")
    ax.set_xlim(-3.5, 5.2)
    ax.set_ylim(0.08, 30.0)
    ax.set_xlabel("Effective heat-flow exponent beta_eff (at modern T_p0)")
    ax.set_ylabel("Implied Archean plate speed ratio v(3.5 Ga) / v_0")
    ax.set_title("Mechanism Degeneracy & Discriminant Space (H10 Ambient Survivors)")
    ax.legend(fontsize=6.8, loc="upper left", ncol=2, frameon=True)
    ax.grid(alpha=0.25)
    plt.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_discriminant_space.png"), dpi=160)
    plt.close(fig)

    # -----------------------------------------------------------------------
    # Figure 4: Flat-Proterozoic (S25) Archean-floor cliff & integrated 0-1.5 Ga curves
    # -----------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.6))
    ax = axes[0]
    floor_specs = [
        ("M4_grain_damage", "M4 FB14 grain-damage (avg T_l)", "#ff7f0e", "o-", 2.0),
        ("M6_highQc_M1",    "M6 High Q_c + M1",               "#17becf", "s-", 1.9),
        ("M5b_water_var",   "M5b* Author T-dep regassing",    "#9467bd", "^-", 1.9),
        ("M3_dehyd_bend",   "M3 Dehydration-bending",         "#2ca02c", "d-", 2.0),
        ("M0_powerlaw",     "M0* Power-law (beta in [-0.3,3])","#111111","v--",1.8),
        ("M4_gd_fixTl",     "M4* Fixed-T_l variant",          "#e377c2", "x:", 1.6),
    ]
    for m, lab, col, fmt, lw in floor_specs:
        sw = mc[m]["S25_floor_sweep"]
        ax.plot(sw["floors_K"], [100.0 * v for v in sw["frac_abs50K_and_floor"]],
                fmt, color=col, lw=lw, ms=4.5, label=lab)
    ax.axvline(1623.0, color="#444444", ls="--", lw=1.2, label="Modern T_p0 = 1623 K")
    ax.axvline(1650.0, color="#d62728", ls=":", lw=1.3, label="S25 Archean floor = 1650 K")
    ax.set_xlim(1495, 1730)
    ax.set_ylim(-1.5, 46.0)
    ax.set_xlabel("Imposed Archean lower floor T_floor at 2.5 & 3.5 Ga (K)")
    ax.set_ylabel("Survival (%) with |T_p(1.5 Ga) - T_p0| <= 50 K")
    ax.set_title("(a) Flat-Proterozoic Survival vs Archean Lower Floor")
    ax.legend(fontsize=6.8, loc="upper right", frameon=True)
    ax.grid(alpha=0.25)

    ax2 = axes[1]
    # Exact integrated curves passing |dT(1.5 Ga)| <= 50 K showing plunge below 1623/1650 K in Archean
    corner_curves = [
        ("Corner beta=0 (tau_c=5 Gyr, dT1.5=+27.5 K)", 0.42, 12.0e12, 35.0e12, 0.0, 5.0, "#1f77b4", "-", 2.1),
        ("Corner beta=0 (const Q_c, dT1.5=+42.4 K)",   0.42, 12.0e12, 35.0e12, 0.0, 1e9, "#1f77b4", "--", 1.7),
        ("Corner beta=0 (tau_c=3 Gyr, dT1.5=+15.8 K)", 0.42, 12.0e12, 35.0e12, 0.0, 3.0, "#1f77b4", ":", 1.6),
    ]
    for lab, ur_v, qc_v, q0_v, b_v, tc_v, col, ls, lw in corner_curves:
        t_a, T_a, _, _ = mm.backward_integrate_1d(
            lambda t, T, b=b_v, qq=q0_v: mm.Q_M0_powerlaw(T, b, qq),
            ur_v, qc_v, q0_v, dt_myr=5.0, tau_c_gyr=tc_v,
        )
        ax2.plot(4.5 - t_a, T_a, color=col, ls=ls, lw=lw, label=lab)
    # Threshold curves at Q0=38 TW, Qc=7 TW (tau_c=5 Gyr) hitting exactly T(1.5 Ga)=1673 K
    with open(os.path.join(d, "extra_checks.json")) as f:
        ext_d = json.load(f)
    thresh_cols = {-2.0: ("#2ca02c", "--"), 0.0: ("#d62728", "-"), 3.0: ("#9467bd", "-.")}
    for row in ext_d["S25_flat_proterozoic_analysis"]["exact_integrated_Ur_min_Q38_Qc7_tau5"]:
        bv = row["beta"]
        if bv not in thresh_cols:
            continue
        col, ls = thresh_cols[bv]
        t_a, T_a, _, _ = mm.backward_integrate_1d(
            lambda t, T, b=bv: mm.Q_M0_powerlaw(T, b, 38.0e12),
            row["Ur_conv_min"], 7.0e12, 38.0e12, dt_myr=5.0, tau_c_gyr=5.0,
        )
        ax2.plot(4.5 - t_a, T_a, color=col, ls=ls, lw=1.8,
                 label=f"Q0=38, Qc=7, beta={bv:+.0f} (Ur_eff={row['Ur_eff_today_min']:.2f})")
    ax2.axhspan(1573.0, 1673.0, xmin=0.0, xmax=1.5 / 4.0, color="#99d8c9", alpha=0.25, label="0-1.5 Ga |dT| <= 50 K")
    ax2.axhline(1623.0, color="#444444", ls="--", lw=1.0)
    ax2.axhline(1650.0, color="#d62728", ls=":", lw=1.2)
    ax2.text(3.94, 1653.0, "1650 K floor", fontsize=6.8, color="#d62728", ha="right", va="bottom",
             bbox=dict(facecolor="white", alpha=0.82, edgecolor="none", pad=0.6))
    ax2.text(3.94, 1618.0, "Modern 1623 K", fontsize=6.8, color="#444444", ha="right", va="top",
             bbox=dict(facecolor="white", alpha=0.82, edgecolor="none", pad=0.6))
    ax2.set_xlim(0.0, 4.0)
    ax2.set_ylim(1380.0, 1740.0)
    ax2.set_xlabel("Age (Ga)")
    ax2.set_ylabel("Mantle potential temperature T_p (K)")
    ax2.set_title("(b) Why Flat-Proterozoic Curves Fail Archean Floors")
    ax2.legend(fontsize=6.4, loc="lower left", frameon=True)
    ax2.grid(alpha=0.25)
    plt.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig4_flat_proterozoic_s25.png"), dpi=160)
    plt.close(fig)
    print("Saved PC-001261 figures to", fig_dir)


if __name__ == "__main__":
    main()
