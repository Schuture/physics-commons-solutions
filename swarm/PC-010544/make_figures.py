#!/usr/bin/env python3
"""Generate clean summary figures for PC-010544."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))


def fig1_oscar_curves():
    with open(os.path.join(HERE, "results_oscar_percx.json")) as f:
        d = json.load(f)
    fig, axes = plt.subplots(2, 4, figsize=(14.5, 6.8), sharex=True)
    mods = ["JSBACH", "JULES_DR", "JULES_SR", "ORCHIDEE"]
    for col, mod in enumerate(mods):
        e = d["baseline_4lsm"][mod]
        cv = e["curves"]
        T = np.array(cv["T"])

        # Top row: normalized C_froz (subtract initial value at T=1, divide by total drop)
        ax = axes[0, col]
        for key, lbl, ls, colr in [
            ("Cfroz_trans", "Transient", "-", "#1f77b4"),
            ("Cfroz_inf", "Eq* (t→∞)", "--", "#d62728"),
        ]:
            y = np.array(cv[key])
            yn = (y - y[0]) / (y[-1] - y[0])
            km = e[key]["k_max"]
            ax.plot(T, yn, ls=ls, color=colr, lw=2, label=f"{lbl} (κ={km:.3f})")
        ax.plot([T[0], T[-1]], [0, 1], ":", color="gray", lw=1, label="Linear")
        ax.set_title(f"{mod} — $C_{{\\rm froz}}(T)$", fontsize=10.5, fontweight="bold")
        if col == 0:
            ax.set_ylabel("Normalized loss\n(0 at 1°C, 1 at 4°C)")
        ax.legend(fontsize=7.5, frameon=True, loc="upper left")
        ax.grid(alpha=0.25)

        # Bottom row: normalized C_pf = C_froz + C_thaw
        ax = axes[1, col]
        for key, lbl, ls, colr in [
            ("Cpf_trans", "Transient", "-", "#1f77b4"),
            ("Cpf_hold1000", "Hold 1000 yr", "-.", "#2ca02c"),
            ("Cpf_inf", "Eq* (t→∞)", "--", "#d62728"),
        ]:
            y = np.array(cv[key])
            yn = (y - y[0]) / (y[-1] - y[0])
            km = e[key]["k_max"]
            ax.plot(T, yn, ls=ls, color=colr, lw=2, label=f"{lbl} (κ={km:.3f})")
        ax.plot([T[0], T[-1]], [0, 1], ":", color="gray", lw=1)
        ax.set_title(f"{mod} — $C_{{\\rm pf}} = C_{{\\rm froz}}+C_{{\\rm thaw}}$", fontsize=10.5, fontweight="bold")
        ax.set_xlabel("Global warming $T$ (°C)")
        if col == 0:
            ax.set_ylabel("Normalized loss\n(0 at 1°C, 1 at 4°C)")
        ax.legend(fontsize=7.5, frameon=True, loc="upper left")
        ax.grid(alpha=0.25)

    fig.suptitle("PC-010544: OSCAR v3.0 (4 Calibrated LSM Emulators) — Transient vs Adjusted Equilibrium Curvature (0.04 K/yr ramp; at t→∞, $C_{\\rm pf}^* \\equiv C_{\\rm froz}^*$)", fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(os.path.join(HERE, "fig1_oscar_curves.png"), dpi=160)
    plt.close(fig)


def fig2_phase_and_co2fert():
    with open(os.path.join(HERE, "results_analytical.json")) as f:
        a = json.load(f)
    with open(os.path.join(HERE, "results_oscar_percx.json")) as f:
        o = json.load(f)
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.2))

    # Panel A: Theorem 2 sigmoid lag phase diagram
    ax = axes[0, 0]
    ew = np.array(a["theorem2"]["eps_over_w_vals"])
    tf = np.array(a["theorem2"]["tc_frac_vals"])
    Z = np.array(a["theorem2"]["phase_dk_w07"])
    vmax = max(abs(Z.min()), abs(Z.max()))
    im = ax.pcolormesh(tf, ew, Z, cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="auto")
    ax.contour(tf, ew, Z, levels=[0.0], colors="k", linewidths=1.8)
    cb = fig.colorbar(im, ax=ax)
    cb.set_label(r"$\kappa_{\max}(C^*) - \kappa_{\max}(C)$")
    ax.set_xlabel(r"Inflection location $(T_c - T_1)/(T_2 - T_1)$")
    ax.set_ylabel(r"Normalized thaw lag $\epsilon / w = r\tau/w$")
    ax.set_title("A. Theorem 2: Lag-filtered sigmoid\n(red: $C^*$ more nonlinear; blue: $C$ more)", fontsize=10.5, fontweight="bold")

    # Panel B: Theorem 3 two-stage thaw-then-decompose
    ax = axes[0, 1]
    alphas = np.array(a["theorem3"]["alpha_vals"])
    for bkey, lbl in [("beta=0.0", "β=0.0 (Q₁₀=1)"), ("beta=0.1", "β=0.1"), ("beta=0.2", "β=0.2"), ("beta=0.5", "β=0.5")]:
        ax.semilogx(alphas, a["theorem3"]["k_tr_vs_alpha"][bkey], lw=2, label=lbl)
    ax.axhline(0.1, color="k", ls=":", lw=1.2, label="Exact β=0 limit (1/10)")
    ax.set_xlabel(r"Decay-to-ramp ratio $\alpha = \lambda_0 / r$ (K$^{-1}$)")
    ax.set_ylabel(r"Transient $\kappa_{\max}(C_{\rm pf})$  ($\kappa_{\max}(C_{\rm pf}^*)=0$)")
    ax.set_title("B. Theorem 3: Idealized linear-thaw → decay\n($\\kappa_{\\max}(C_{\\rm pf}^*)=0 < \\kappa_{\\max}(C_{\\rm pf})$)", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=8.5, frameon=True)
    ax.grid(alpha=0.25, which="both")

    # Panels C & D: OSCAR 500-MC 2x2 factorial (CO2 fert x g_nppT) across ALL 4 LSMs
    cats = [
        "Fixed NPP\n(CO₂ off, $g_{\\rm nppT}$ off)",
        "T-NPP only\n(CO₂ off, $g_{\\rm nppT}$ on)",
        "CO₂ only\n(CO₂ on, $g_{\\rm nppT}$ off)",
        "CO₂ + T-NPP\n(both on)",
    ]
    mode_keys = [
        "ratio=1.0_co2=off_nppT=off",
        "ratio=1.0_co2=off_nppT=on",
        "ratio=1.0_co2=on_nppT=off",
        "ratio=1.0_co2=on_nppT=on",
    ]
    mods_colors = [
        ("JSBACH", "#1f77b4"),
        ("JULES_DR", "#ff7f0e"),
        ("JULES_SR", "#9467bd"),
        ("ORCHIDEE", "#2ca02c"),
    ]
    x = np.arange(len(cats))
    width = 0.19

    for ax, reg_key, title in [
        (axes[1, 0], "Reforming_countries_Forest", "C. OSCAR 500 MC: Reforming-countries Forest ($C_{u,0}/C_{f,0}=1$)\nCO₂ fertilisation drives reversal; $g_{\\rm nppT}$ alone is weak"),
        (axes[1, 1], "Reforming_countries_NonForest", "D. OSCAR 500 MC: Reforming-countries Non-Forest ($C_{u,0}/C_{f,0}=1$)\n$g_{\\rm nppT}$ alone gives 0.148–0.452; both on: 0.304–0.672 (drops in 2 LSMs)"),
    ]:
        for idx_m, (mod, colr) in enumerate(mods_colors):
            vals = [o["coupled_co2_fert_500mc"][reg_key][mk][mod]["frac_i_gt_tr"] for mk in mode_keys]
            ax.bar(x + (idx_m - 1.5) * width, vals, width, label=mod, color=colr, alpha=0.88)
        ax.axhline(0.5, color="k", ls="--", lw=1)
        ax.set_xticks(x)
        ax.set_xticklabels(cats, fontsize=8.8)
        ax.set_ylim(0, 1.02)
        ax.set_ylabel(r"$P(\kappa_{\max}(C_{\rm reg}^*) > \kappa_{\max}(C_{\rm reg}))$ (full eq., $t_{\rm hold}\to\infty$)")
        ax.set_title(title, fontsize=10.2, fontweight="bold")
        ax.legend(fontsize=8.2, frameon=True, loc="upper left")
        ax.grid(alpha=0.25, axis="y")

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_phase_and_co2fert.png"), dpi=160)
    plt.close(fig)


def fig3_pde_bistability_panarctic():
    with open(os.path.join(HERE, "results_1d_pde.json")) as f:
        p = json.load(f)
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.7))

    # Panel A: Hysteresis loop
    ax = axes[0]
    bs = p["bistability"]["bistable"]
    ms = p["bistability"]["monostable"]
    ax.plot(bs["T_eff"], bs["cold_Ctot"], "o-", color="#1f77b4", lw=2, ms=4, label="Bistable cold start (peat)")
    ax.plot(bs["T_eff"], bs["hot_Ctot"], "s--", color="#d62728", lw=2, ms=4, label="Bistable hot start (mineral)")
    ax.plot(ms["T_eff"], ms["cold_Ctot"], ":", color="gray", lw=1.8, label="Monostable (γ=0, anox=1)")
    ax.set_xlabel(r"Effective surface temp $T_{\rm eff}$ (°C)")
    ax.set_ylabel(r"Equilibrium $C_{\rm tot}^*$ (kg C m$^{-2}$)")
    ax.set_title(f"A. 1D PDE hysteresis loop\n(max gap = {bs['max_gap_kgC_m2']:.1f} kg C m⁻², 3.5–4 K wide)", fontsize=10, fontweight="bold")
    ax.legend(fontsize=8, frameon=True)
    ax.grid(alpha=0.25)

    # Panel B: Single bistable site (T_eff0 = 5.0 C, 0.04 K/yr)
    ax = axes[1]
    ss = p["single_site"]["bistable_T5.0_r0.04"]
    Ts = np.array(ss["T_eval"])
    ax.plot(Ts, ss["Ct_tr"], "-", color="#1f77b4", lw=2.2, label=f"Single site trans (κ={ss['metrics']['Ct_tr']['k_max']:.3f})")
    ax.plot(Ts, ss["Ct_eq"], "--", color="#d62728", lw=2.2, label=f"Single site path-eq* (κ={ss['metrics']['Ct_eq']['k_max']:.3f})")
    ax.plot(Ts, ss["hot_Ctot"], ":", color="#9467bd", lw=1.5, label="Hot-start eq*")
    ax.set_xlabel(r"Warming $\Delta T$ (°C)")
    ax.set_ylabel(r"Column SOC $C_{\rm tot}$ (kg C m$^{-2}$)")
    ax.set_title("B. Single bistable site ($T_{{\\rm eff},0}=5$°C, 0.04 K/yr)\nPathway-continuation jump → $C^*$ more nonlinear", fontsize=10, fontweight="bold")
    ax.legend(fontsize=7.8, frameon=True, loc="center left", bbox_to_anchor=(0.02, 0.36))
    ax.grid(alpha=0.25)

    # Panel C: Spatial aggregation crossover sigma_T
    ax = axes[2]
    for key, lbl, colr, ls in [
        ("bistable_nofert", "Bistable $C_{\\rm tot}$ (fixed litter)", "#d62728", "-"),
        ("monostable_nofert", "Monostable $C_{\\rm tot}$ (fixed litter)", "#1f77b4", "--"),
    ]:
        rows = p["panarctic"][key]["gaussian_sigma_sweep"]
        sigs = [r["sigma_T"] for r in rows]
        diffs = [r["Ct_diff"] for r in rows]
        ax.semilogx(sigs, diffs, "o", ls=ls, color=colr, lw=2, ms=5, label=lbl)
    rows_f = p["panarctic"]["bistable_nofert"]["gaussian_sigma_sweep"]
    ax.semilogx([r["sigma_T"] for r in rows_f], [r["Cf_diff"] for r in rows_f], "s-.", color="#2ca02c", lw=1.8, ms=4, label="Bistable $C_{\\rm froz}$ (fixed litter)")
    ax.axhline(0.0, color="k", lw=1.2)
    ax.set_xlabel(r"Spatial temperature spread $\sigma_T$ (°C)")
    ax.set_ylabel(r"$\kappa_{\max}(C^*) - \kappa_{\max}(C)$")
    ax.set_title("C. Pan-Arctic aggregation crossover\n(local bistability washed out for $\\sigma_T \\gtrsim 0.2$°C)", fontsize=10, fontweight="bold")
    ax.legend(fontsize=7.8, frameon=True)
    ax.grid(alpha=0.25, which="both")

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_pde_bistability_panarctic.png"), dpi=160)
    plt.close(fig)


def main():
    fig1_oscar_curves()
    fig2_phase_and_co2fert()
    fig3_pde_bistability_panarctic()
    print("Generated fig1_oscar_curves.png, fig2_phase_and_co2fert.png, fig3_pde_bistability_panarctic.png")


if __name__ == "__main__":
    main()
