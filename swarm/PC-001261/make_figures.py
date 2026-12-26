#!/usr/bin/env python3
"""Generate publication-quality diagnostic figures for PC-001261."""
import csv
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    d = os.path.dirname(os.path.abspath(__file__))
    fig_dir = os.path.join(d, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    with open(os.path.join(d, "results_summary.json")) as f:
        res = json.load(f)
    with open(os.path.join(d, "trajectories_rep.json")) as f:
        traj = json.load(f)

    # Figure 1: Backward T_p(t) trajectories & local beta_eff(T_p)
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.6))
    ax = axes[0]
    # Petrological envelope H10
    ax.fill_between([1.5, 2.5, 3.5], [1670, 1770, 1750], [1880, 2030, 2150],
                    color="#cccccc", alpha=0.55, label="H10 envelope (Herzberg+10 / Frost+22)")
    ax.fill_between([1.5, 2.5, 3.5], [1573, 1650, 1650], [1690, 1850, 2050],
                    color="#99d8c9", alpha=0.35, label="S25 envelope (flat Proterozoic)")

    specs = [
        ("M1_Ea300",             "M1 Arrhenius (Ea=300 kJ/mol)",    "#d62728", "-",  2.0),
        ("M0_b0p1",              "M0 Power-law (beta=0.10)",        "#111111", "--", 1.8),
        ("M2_yield_b0p08",       "M2 Yield/plate (beta_y=0.08)",    "#1f77b4", "-",  1.8),
        ("M3_dehyd_chi0p85",     "M3 Dehydration bending (chi=0.85)", "#2ca02c", "-", 2.0),
        ("M4_gd_m3p4_Eh500",     "M4 Grain-damage avg T_l (m=3,p=4)", "#ff7f0e", "-", 1.9),
        ("M4_gd_m2p4_Eh500",     "M4 Grain-damage avg T_l (m=2,p=4)", "#ff7f0e", "--", 1.6),
        ("M4_gd_m3p5_fixTl",     "M4 Grain-damage fixed T_l (m=3,p=5)", "#e377c2", "-.", 1.7),
        ("M5b_water_var_regas",  "M5b Water var-regassing",          "#9467bd", "-",  2.0),
        ("M5a_water_const_regas","M5a Water const-regassing",        "#9467bd", ":",  1.8),
        ("M8_stag_to_mob_3Ga",   "M8 Stag->Mob at 3.0 Ga (M1)",      "#8c564b", "-.", 1.6),
    ]
    for k, lab, col, ls, lw in specs:
        tr = traj[k]
        age = 4.5 - np.array(tr["t_gyr"])
        ax.plot(age, tr["T_p"], color=col, ls=ls, lw=lw, label=lab)
    ax.set_xlim(0.0, 4.5)
    ax.set_ylim(1500, 2650)
    ax.set_xlabel("Age (Ga)")
    ax.set_ylabel("Mantle potential temperature T_p (K)")
    ax.set_title("(a) Backward Thermal Histories (Ur_conv=0.30, Q_c=7 TW)")
    ax.legend(fontsize=6.8, loc="upper left", frameon=True)
    ax.grid(alpha=0.25)

    ax2 = axes[1]
    bp = res["beta_profiles"]
    Tp = np.array(bp["T_p"])
    for k, lab, col, ls, lw in [
        ("M1_Ea300",           "M1 Arrhenius (Ea=300)",      "#d62728", "-",  2.0),
        ("M0_b0p33",           "M0 Classic (beta=1/3)",      "#555555", ":",  1.6),
        ("M0_b0p1",            "M0 Weak (beta=0.10)",        "#111111", "--", 1.8),
        ("M2_yield_b0p08",     "M2 Yield (beta_y=0.08)",     "#1f77b4", "-",  1.8),
        ("M3_dehyd_chi0p85",   "M3 Dehyd-bend (chi=0.85)",   "#2ca02c", "-",  2.0),
        ("M4_gd_m2p4_Eh500",   "M4 avg T_l (m=2,p=4)",       "#ff7f0e", "--", 1.7),
        ("M4_gd_m3p4_Eh500",   "M4 avg T_l (m=3,p=4)",       "#ff7f0e", "-",  2.0),
        ("M4_gd_m3p5_fixTl",   "M4 fixed T_l (m=3,p=5)",     "#e377c2", "-.", 1.7),
    ]:
        ax2.plot(Tp, bp[k]["beta_eff"], color=col, ls=ls, lw=lw, label=lab)
    ax2.axhline(0.0, color="gray", lw=0.8)
    ax2.axhspan(-0.5, 2.3, color="#2ca02c", alpha=0.08, label="Typical H10-compatible band")
    ax2.set_ylim(-13.5, 9.0)
    ax2.set_xlabel("Mantle potential temperature T_p (K)")
    ax2.set_ylabel("Local exponent beta_eff = d ln Q / d ln (T_p - T_s)")
    ax2.set_title("(b) Temperature Dependence of Effective Exponent")
    ax2.legend(fontsize=7.2, loc="upper right", frameon=True)
    ax2.grid(alpha=0.25)
    plt.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig1_trajectories_and_beta.png"), dpi=160)
    plt.close(fig)

    # Figure 2: Prior survival fractions ("without fine-tuning") and beta_crit(Ur, Qc)
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.5))
    mc = res["mc_summary"]
    mechs = list(mc.keys())
    y = np.arange(len(mechs))
    h10 = [mc[m]["frac_pass_H10"] for m in mechs]
    s25 = [mc[m]["frac_pass_S25"] for m in mechs]
    bh = 0.38
    axes[0].barh(y + bh / 2, h10, height=bh, color="#2ca02c", alpha=0.85, label="Pass H10 (Herzberg+10/Frost+22)")
    axes[0].barh(y - bh / 2, s25, height=bh, color="#1f77b4", alpha=0.85, label="Pass S25 (flat Proterozoic)")
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(mechs, fontsize=8)
    axes[0].set_xlabel("Prior-survival fraction (N = 2000 each)")
    axes[0].set_title("(a) Mechanism Survival Without Fine-Tuning")
    axes[0].legend(fontsize=7.5, loc="lower right")
    axes[0].grid(alpha=0.25, axis="x")

    bct = res["beta_crit_table"]
    urs = [r["Ur_conv"] for r in bct]
    for qc, col in [(0, "#d62728"), (5, "#ff7f0e"), (10, "#1f77b4"), (15, "#2ca02c")]:
        axes[1].plot(urs, [r[f"qc{qc}_T2p5_2030"] for r in bct], "o-", color=col, lw=1.8, ms=4, label=f"Q_c(now) = {qc} TW")
    axes[1].axhline(1.0 / 3.0, color="gray", ls=":", lw=1.1, label="Classic isoviscous beta = 1/3")
    axes[1].axhline(0.10, color="k", ls="--", lw=1.1, label="Christensen (1985) beta = 0.10")
    axes[1].axvspan(0.20, 0.42, color="#aaaaaa", alpha=0.18, label="Modern Ur_conv range")
    axes[1].set_xlabel("Present-day convective Urey ratio Ur_conv")
    axes[1].set_ylabel("Max allowed beta_crit (T_p(2.5 Ga) <= 2030 K)")
    axes[1].set_title("(b) Exact Catastrophe Threshold beta_crit(Ur, Q_c)")
    axes[1].legend(fontsize=7.2, loc="lower right")
    axes[1].grid(alpha=0.25)
    plt.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig2_survival_and_betacrit.png"), dpi=160)
    plt.close(fig)

    # Figure 3: Discriminant observable space (v_rel(3.5 Ga) vs beta_eff) for H10 survivors
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    with open(os.path.join(d, "survivors_H10.csv")) as f:
        srows = list(csv.DictReader(f))
    palette = {
        "M0_powerlaw": "#777777", "M1_arrhenius": "#d62728", "M2_yield": "#1f77b4",
        "M3_dehyd_bend": "#2ca02c", "M4_grain_damage": "#ff7f0e", "M4_gd_fixTl": "#e377c2",
        "M5a_water_const": "#c5b0d5", "M5b_water_var": "#9467bd",
        "M6_highQc_M1": "#17becf", "M7_continents_M1": "#bcbd22", "M8_stag_mob_M1": "#8c564b",
    }
    for m in sorted({r["mech"] for r in srows}):
        sub = [r for r in srows if r["mech"] == m and r["beta_eff"] not in ("", "nan")]
        if not sub:
            continue
        xs = np.array([float(r["beta_eff"]) for r in sub])
        ys = np.array([float(r["v_rel_3p5"]) for r in sub])
        ok = np.isfinite(xs) & np.isfinite(ys) & (ys > 0)
        if np.any(ok):
            ax.scatter(xs[ok], ys[ok], s=10, alpha=0.45, color=palette.get(m, "#333333"), label=f"{m} (n={int(np.sum(ok))})")
    ax.set_yscale("log")
    ax.axhline(1.0, color="k", ls="--", lw=1.0, label="Present plate speed v(3.5 Ga) = v_0")
    ax.set_xlim(-3.5, 5.5)
    ax.set_ylim(0.05, 50.0)
    ax.set_xlabel("Effective heat-flow exponent beta_eff (modern / 0-2.5 Ga)")
    ax.set_ylabel("Implied Archean plate speed ratio v(3.5 Ga) / v_0")
    ax.set_title("Mechanism Degeneracy & Discriminant Space (H10 Survivors)")
    ax.legend(fontsize=7.2, loc="upper left", ncol=2, frameon=True)
    ax.grid(alpha=0.25)
    plt.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_discriminant_space.png"), dpi=160)
    plt.close(fig)
    print("Saved PC-001261 figures to", fig_dir)


if __name__ == "__main__":
    main()
