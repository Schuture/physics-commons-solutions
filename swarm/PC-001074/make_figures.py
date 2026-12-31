"""Generate publication-quality figures and summary Markdown tables for PC-001074."""
from __future__ import annotations
import json
import math
import pathlib
import numpy as np
from scipy.integrate import quad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DIR = pathlib.Path(__file__).parent
FIG_DIR = DIR / "figures"
FIG_DIR.mkdir(exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
    "axes.grid": True,
    "grid.alpha": 0.25,
})


def fedele_J(tau: float, R: float) -> float:
    """Exact Fedele (2015, JFM 782, Eq. 2.10) dynamic excess kurtosis kernel J(tau; R)."""
    if tau <= 0:
        return 0.0
    def integrand(a: float) -> float:
        z1 = np.sqrt(1.0 - 2.0j * a + 3.0 * a * a)
        z2 = np.sqrt(1.0 + 2.0j * R * a + 3.0 * R * R * a * a)
        return float(np.imag(1.0 / (z1 * z2)))
    val, _ = quad(integrand, 0.0, tau, epsabs=1e-9, epsrel=1e-9, limit=200)
    return 2.0 * val


def load_json(name: str):
    p = DIR / name
    return json.loads(p.read_text()) if p.exists() else None


def fig_obs_spectra():
    """Figure 1: Observed NDBC 46001 polar directional spectra (Obs-S1 & Obs-S5)."""
    from spectra import mem_directional_dist
    data = load_json("obs_spectra_46001_2024.json")
    f = np.array(data["freqs_Hz"])
    th = np.linspace(0, 2 * np.pi, 181)
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4), subplot_kw={"projection": "polar"})
    for ax, nm, title in [
        (axes[0], "Obs-S1", "Obs-S1: 2024-02-01 06:10 UTC\nHs=3.70 m, Tp=7.14 s, Qp=4.80, r1p=0.96"),
        (axes[1], "Obs-S5", "Obs-S5 (Crossing): 2024-01-09 10:10 UTC\nHs=4.88 m, swell 239° + wind-sea 293°"),
    ]:
        ev = data["events"][nm]
        Ef = np.array(ev["E_f"])
        Z = np.zeros((len(f), len(th)))
        for j in range(len(f)):
            D = mem_directional_dist(ev["alpha1_deg"][j], ev["alpha2_deg"][j], ev["r1"][j], ev["r2"][j], th)
            Z[j] = Ef[j] * D
        sel = f <= 0.25
        TH, FF = np.meshgrid(th, f[sel])
        pcm = ax.pcolormesh(TH, FF, Z[sel], shading="auto", cmap="inferno")
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        ax.set_title(title, pad=14)
        ax.set_rlabel_position(135)
        ax.tick_params(axis="y", colors="white", labelsize=8)
        ax.set_yticks([0.05, 0.10, 0.15, 0.20])
        ax.set_ylim(0.0, 0.25)
        plt.colorbar(pcm, ax=ax, shrink=0.75, pad=0.08, label=r"$E(f,\theta)$ [m$^2$ s / rad]")
    fig.suptitle("Observed Deep-Water Directional Spectra (NDBC 46001, 4123 m depth, MEM)", y=1.02)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_obs_polar_spectra.png", bbox_inches="tight")
    plt.close(fig)


def fig_obs_comparison(obs_data):
    """Figure 2: Observed storms Obs-S1..S6 paired comparison (M1, O2, M3)."""
    names = ["Obs-S1_2D", "Obs-S2_2D", "Obs-S3_2D", "Obs-S4_2D", "Obs-S5_2D_crossing", "Obs-S6_2D", "Obs-S1_2p5h_avg"]
    labels = ["S1\n(max Qp·ε)", "S2\n(max BFI₂D)", "S3\n(Hs=6.9m)", "S4\n(Hs=11.3m)", "S5\n(crossing)", "S6\n(Hs=10.2m)", "S1\n(2.5h avg)"]
    cases = {c["name"]: c for c in obs_data["cases"]}
    present = [(n, l) for n, l in zip(names, labels) if n in cases]
    x = np.arange(len(present))
    w = 0.24
    colors = {"M1": "#4c72b0", "O2": "#dd8452", "M3": "#55a868", "M2": "#c44e52"}

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.2))
    # (a) Skewness lam3
    ax = axes[0, 0]
    for k, m in enumerate(["M1", "O2", "M3"]):
        vals, err_lo, err_hi = [], [], []
        for n, _ in present:
            v = cases[n]["models"][m]["lam3"]
            vals.append(v[0]); err_lo.append(v[0] - v[1]); err_hi.append(v[2] - v[0])
        ax.bar(x + (k - 1) * w, vals, w, yerr=[err_lo, err_hi], capsize=2.5, label=m, color=colors[m])
    ax.axhline(0, color="k", lw=0.7)
    ax.set_xticks(x); ax.set_xticklabels([l for _, l in present], fontsize=8)
    ax.set_ylabel(r"Skewness $\lambda_3$")
    ax.set_title("(a) Surface Elevation Skewness")
    ax.legend()

    # (b) Excess kurtosis lam40
    ax = axes[0, 1]
    for k, m in enumerate(["M1", "O2", "M3"]):
        vals, err_lo, err_hi = [], [], []
        for n, _ in present:
            v = cases[n]["models"][m]["lam40"]
            vals.append(v[0]); err_lo.append(v[0] - v[1]); err_hi.append(v[2] - v[0])
        ax.bar(x + (k - 1) * w, vals, w, yerr=[err_lo, err_hi], capsize=2.5, label=m, color=colors[m])
    ax.axhline(0, color="k", lw=0.7)
    ax.set_xticks(x); ax.set_xticklabels([l for _, l in present], fontsize=8)
    ax.set_ylabel(r"Excess kurtosis $\lambda_{40} = \kappa - 3$")
    ax.set_title("(b) Total Excess Kurtosis (Bound + Dynamic)")
    ax.legend()

    # (c) P(H/Hs > 2) spatial zero-downcrossing
    ax = axes[1, 0]
    for k, m in enumerate(["M1", "O2", "M3"]):
        vals, err_lo, err_hi = [], [], []
        for n, _ in present:
            p = cases[n]["models"][m]["spatial_H_exc"]["2.00"]
            vals.append(p["P"] * 1e4)
            err_lo.append((p["P"] - p["ci95_boot"][0]) * 1e4)
            err_hi.append((p["ci95_boot"][1] - p["P"]) * 1e4)
        ax.bar(x + (k - 1) * w, vals, w, yerr=[err_lo, err_hi], capsize=2.5, label=m, color=colors[m])
    ax.set_xticks(x); ax.set_xticklabels([l for _, l in present], fontsize=8)
    ax.set_ylabel(r"$P(H/H_s > 2)$ $[\times 10^{-4}]$")
    ax.set_ylim(0, 1.05)
    ax.text(0.99, 0.94, r"Note: Rayleigh = $3.35\times 10^{-4}$; buoy $M_1/M_3$ = $2.01/1.64\times 10^{-4}$",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.5,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.7", alpha=0.9))
    ax.set_title("(c) Rogue-Wave Height Exceedance (Spatial x-Transects)")
    ax.legend(loc="upper left")

    # (d) P(eta_c / Hs > 1.25) spatial crest exceedance
    ax = axes[1, 1]
    for k, m in enumerate(["M1", "O2", "M3"]):
        vals, err_lo, err_hi = [], [], []
        for n, _ in present:
            p = cases[n]["models"][m]["spatial_C_exc"]["1.25"]
            vals.append(p["P"] * 1e4)
            err_lo.append((p["P"] - p["ci95_boot"][0]) * 1e4)
            err_hi.append((p["ci95_boot"][1] - p["P"]) * 1e4)
        ax.bar(x + (k - 1) * w, vals, w, yerr=[err_lo, err_hi], capsize=2.5, label=m, color=colors[m])
    ax.axhline(math.exp(-0.5 * 5.0 ** 2) * 1e4, color="k", ls="--", lw=1.0, label=r"Gaussian ($3.73\times 10^{-6}$)")
    ax.set_xticks(x); ax.set_xticklabels([l for _, l in present], fontsize=8)
    ax.set_ylabel(r"$P(\eta_c/H_s > 1.25)$ $[\times 10^{-4}]$")
    ax.set_title("(d) Rogue Crest Exceedance (Bound Asymmetry Dominates)")
    ax.legend()

    fig.suptitle("Observed Deep-Water Storms (NDBC 46001): Linear (M1) vs Exact 2nd-Order (O2) vs Cubic HOS (M3)", y=1.01)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_obs_storms_comparison.png", bbox_inches="tight")
    plt.close(fig)


def fig_spread_sweep(obs_data, jon_data):
    """Figure 3: Causal directional-spreading sweep crossing R = 1."""
    obs_c = {c["name"]: c for c in obs_data["cases"]}
    jon_c = {c["name"]: c for c in jon_data["cases"]} if jon_data else {}

    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.6))
    for grp, mapping, marker, color in [
        ("JONSWAP γ=3.3, ε=0.12", [
            (jon_c, "JON3p3_1D_L128"), (jon_c, "JON3p3_cos400"), (jon_c, "JON3p3_cos90"),
            (jon_c, "JON3p3_cos24"), (jon_c, "JON3p3_cos4"),
        ], "o-", "#1f77b4"),
        ("Obs-S1 (1D L=160λp vs 2D obs)", [
            (jon_c, "Obs-S1_1D_L160"), (obs_c, "Obs-S1_2D"),
        ], "s", "#d62728"),
    ]:
        Rs, dls, lo_l, hi_l, prats, plo, phi = [], [], [], [], [], [], []
        for src, nm in mapping:
            if nm not in src:
                continue
            c = src[nm]
            if "M3_minus_O2" not in c["diffs"]:
                continue
            Rs.append(c["spectrum_meta"]["R_fedele"])
            dv = c["diffs"]["M3_minus_O2"]
            dls.append(dv["d_lam40"][0]); lo_l.append(dv["d_lam40"][0] - dv["d_lam40"][1]); hi_l.append(dv["d_lam40"][2] - dv["d_lam40"][0])
            p3 = c["models"]["M3"]["spatial_H_exc"]["2.00"]
            p2 = c["models"]["O2"]["spatial_H_exc"]["2.00"]
            if p2["P"] > 0:
                prats.append(p3["P"] / p2["P"])
                # approx ratio error bar from M3 CI / p2
                plo.append((p3["P"] - p3["ci95_boot"][0]) / p2["P"])
                phi.append((p3["ci95_boot"][1] - p3["P"]) / p2["P"])
            else:
                prats.append(np.nan); plo.append(0); phi.append(0)
        if not Rs:
            continue
        axes[0].errorbar(Rs, dls, yerr=[lo_l, hi_l], fmt=marker, color=color, capsize=3, label=grp)
        axes[1].errorbar(Rs, prats, yerr=[plo, phi], fmt=marker, color=color, capsize=3, label=grp)

    axes[0].axvline(1.0, color="k", ls=":", lw=1.1, label="Fedele R = 1")
    axes[0].axhline(0.0, color="k", lw=0.7)
    axes[0].set_xlabel(r"Short-crestedness $R = \sigma_\theta^2 / (2\nu^2)$")
    axes[0].set_ylabel(r"$\Delta \lambda_{40} = \lambda_{40}(M_3) - \lambda_{40}(\mathrm{O2})$")
    axes[0].set_title("(a) Beyond-2nd-Order Kurtosis vs Directional Spread")
    axes[0].legend()

    axes[1].axvline(1.0, color="k", ls=":", lw=1.1, label="Fedele R = 1")
    axes[1].axhline(1.0, color="k", lw=0.7)
    # Mark JON3p3_1D M3/M1 = 10.6x (since O2 had 0/201,721 counts)
    if "JON3p3_1D_L128" in jon_c:
        j1 = jon_c["JON3p3_1D_L128"]["diffs"]["M3_minus_M1"]["ratio_spatial_P_Hgt2"]
        if j1:
            axes[1].plot([0.0], [j1], "o", mfc="none", mec="#1f77b4", ms=8, mew=1.8, label=f"JON3.3 1D M3/M1 ({j1:.1f}×; O2=0)")
    axes[1].set_xlabel(r"Short-crestedness $R = \sigma_\theta^2 / (2\nu^2)$")
    axes[1].set_ylabel(r"$P_{M3}(H/H_s > 2) \,/\, P_{O2}(H/H_s > 2)$")
    axes[1].set_title("(b) Rogue-Wave Probability Ratio (M3 / Exact 2nd-Order)")
    axes[1].legend(fontsize=7.5)

    fig.suptitle("Suppression of Dynamical Nonlinear Focusing by Directional Spreading", y=1.02)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_directional_spread_collapse.png", bbox_inches="tight")
    plt.close(fig)


def fig_transients_fedele(obs_data, jon_data):
    """Figure 4: Transient excess kurtosis lam40(t) vs Fedele (2015) analytical J(tau; R)."""
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.5))
    jon_c = {c["name"]: c for c in (jon_data["cases"] if jon_data else [])}
    obs_c = {c["name"]: c for c in obs_data["cases"]}

    # Panel (a): Ta = 0 focusing (cos90, R<1) vs defocusing (cos4, R>1) vs Fedele (2015)
    ax = axes[0]
    for nm, lbl, col in [
        ("JON3p3_cos90_Ta0", "JON3.3 cos⁹⁰ (Ta=0, focusing)", "#1f77b4"),
        ("JON3p3_cos4_Ta0", "JON3.3 cos⁴ (Ta=0, defocusing)", "#d62728"),
    ]:
        if nm not in jon_c:
            continue
        c = jon_c[nm]
        m = c["spectrum_meta"]
        t_tp = np.array(c["models"]["M3"]["trans_t_tp"])
        l4_m3 = np.array(c["models"]["M3"]["trans_l40"])
        l4_o2 = np.array(c["models"]["O2"]["trans_l40"]) if "O2" in c["models"] else np.zeros_like(l4_m3)
        se = np.array(c["models"]["M3"]["trans_l40_se"])
        dyn = l4_m3 - l4_o2
        ax.plot(t_tp, dyn, "-", color=col, lw=1.8, label=f"{lbl}, R={m['R_fedele']:.2f}")
        ax.fill_between(t_tp, dyn - 1.96 * se, dyn + 1.96 * se, color=col, alpha=0.18)
        # Fedele (2015): lam40^d = 3 * C4^d = 3 * BFI^2 * J(tau; R), BFI = sqrt(2)*mu/nu
        bfi_f = math.sqrt(2.0) * m["mu_km_sigma"] / m["nu_LH"]
        taus = (m["nu_LH"] ** 2) * (2.0 * math.pi * t_tp)
        J_vals = np.array([fedele_J(float(tau), m["R_fedele"]) for tau in taus])
        ax.plot(t_tp, 3.0 * (bfi_f ** 2) * J_vals, "--", color=col, lw=1.2, alpha=0.85, label=f"Fedele 2015 NB (R={m['R_fedele']:.2f})")
    ax.axhline(0, color="k", lw=0.7)
    ax.set_xlabel(r"$t / T_p$")
    ax.set_ylabel(r"$\Delta \lambda_{40}(t) = \lambda_{40}(M_3) - \lambda_{40}(\mathrm{O2})$")
    ax.set_title("(a) Initially Gaussian (Ta=0): Focusing vs Defocusing")
    ax.legend(fontsize=7.5)

    # Panel (b): Long-time evolution for Ta=4 Tp (1D vs Obs-S1 2D vs Obs-S2 2D)
    ax = axes[1]
    conv_data = load_json("results_conv.json")
    conv_c = {c["name"]: c for c in (conv_data["cases"] if conv_data else [])}
    for src, nm, lbl, col in [
        (jon_c, "Obs-S1_1D_L160", "Obs-S1 collapsed 1D (160λp)", "#9467bd"),
        (jon_c, "JON3p3_1D_L128", "JON3.3 1D (128λp)", "#1f77b4"),
        (obs_c, "Obs-S1_2D", "Obs-S1 2D (observed, 45 Tp)", "#2ca02c"),
        (obs_c, "Obs-S2_2D", "Obs-S2 2D (max BFI₂D, 45 Tp)", "#ff7f0e"),
        (conv_c, "Conv_Tend_80Tp", "Obs-S1 2D (long, 80 Tp)", "#17becf"),
    ]:
        if nm not in src:
            continue
        c = src[nm]
        t_tp = np.array(c["models"]["M3"]["trans_t_tp"])
        l4_m3 = np.array(c["models"]["M3"]["trans_l40"])
        se = np.array(c["models"]["M3"]["trans_l40_se"])
        ax.plot(t_tp, l4_m3, "-", color=col, lw=1.8, label=lbl)
        ax.fill_between(t_tp, l4_m3 - 1.96 * se, l4_m3 + 1.96 * se, color=col, alpha=0.16)
    ax.axhline(0, color="k", lw=0.7)
    ax.set_xlabel(r"$t / T_p$")
    ax.set_ylabel(r"Total excess kurtosis $\lambda_{40}(M3)$")
    ax.set_title("(b) Total Kurtosis Evolution (1D vs Observed 2D)")
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_transient_kurtosis_fedele.png", bbox_inches="tight")
    plt.close(fig)


def fig_convergence(obs_data, conv_data):
    """Figure 5: Tight convergence & sensitivity summary (all executed checks)."""
    if not conv_data:
        return
    obs_c = {c["name"]: c for c in obs_data["cases"]}
    cc = {c["name"]: c for c in conv_data["cases"]}

    def pt(label, tup):
        return (label, tup[0], tup[0] - tup[1], tup[2] - tup[0])

    fig, axes = plt.subplots(2, 2, figsize=(11.8, 7.2))

    # (a) HOS Order M (Obs-S1_2D + M4 from Conv_Order_M134_ObsS1)
    ax = axes[0, 0]
    items = [
        pt("M=1\n(n=72)", obs_c["Obs-S1_2D"]["models"]["M1"]["lam40"]),
        pt("O2\n(n=72)", obs_c["Obs-S1_2D"]["models"]["O2"]["lam40"]),
        pt("M=2\n(n=72)", obs_c["Obs-S1_2D"]["models"]["M2"]["lam40"]),
        pt("M=3\n(n=72)", obs_c["Obs-S1_2D"]["models"]["M3"]["lam40"]),
        pt("M=3\n(n=12)", cc["Conv_Order_M134_ObsS1"]["models"]["M3"]["lam40"]),
        pt("M=4\n(n=12)", cc["Conv_Order_M134_ObsS1"]["models"]["M4"]["lam40"]),
    ]
    xp = np.arange(len(items))
    ax.errorbar(xp, [z[1] for z in items], yerr=[[z[2] for z in items], [z[3] for z in items]],
                fmt="o", color="#2c7fb8", capsize=3.5, ms=6)
    ax.plot([0, 1, 2, 3], [z[1] for z in items[:4]], "-", color="#2c7fb8", alpha=0.5)
    ax.plot([4, 5], [z[1] for z in items[4:]], "-", color="#d62728", alpha=0.8)
    ax.axhline(0, color="k", lw=0.7)
    ax.text(0.98, 0.94, "CRN M4−M3 = +0.0002\n[+0.0001, +0.0003]", transform=ax.transAxes,
            ha="right", va="top", fontsize=7.8, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.7"))
    ax.set_xticks(xp); ax.set_xticklabels([z[0] for z in items], fontsize=8)
    ax.set_ylabel(r"Excess kurtosis $\lambda_{40}$")
    ax.set_title("(a) HOS Order M (Obs-S1_2D)")

    # (b) Grid / kc & time step dt (Obs-S1_2D M3)
    ax = axes[0, 1]
    items = [
        pt("Tp/12\n128×64, kc=2.5\n(n=6)", cc["Conv_dt_Tp12"]["models"]["M3"]["lam40"]),
        pt("Tp/20 (prod)\n128×64, kc=2.5\n(n=72)", obs_c["Obs-S1_2D"]["models"]["M3"]["lam40"]),
        pt("Tp/20\n160×80, kc=3.0\n(n=6)", cc["Conv_Grid_160x80_kc3p0"]["models"]["M3"]["lam40"]),
    ]
    xp = np.arange(len(items))
    ax.errorbar(xp, [z[1] for z in items], yerr=[[z[2] for z in items], [z[3] for z in items]],
                fmt="s-", color="#2ca02c", capsize=3.5, ms=6)
    ax.axhline(0, color="k", lw=0.7)
    ax.text(0.03, 0.94, "Max |ΔH/H|:\nTp/12: 5.6e-3\nTp/20: 5.3e-4\n160×80: 8.2e-4",
            transform=ax.transAxes, ha="left", va="top", fontsize=7.6,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.7"))
    ax.set_xticks(xp); ax.set_xticklabels([z[0] for z in items], fontsize=8)
    ax.set_ylabel(r"Excess kurtosis $\lambda_{40}(M3)$")
    ax.set_title("(b) Time Step & Grid / Cutoff Resolution")

    # (c) Obs-S5 hyper-filter check & O2 mode-retention check (paired diffs)
    ax = axes[1, 0]
    items = [
        pt("Obs-S5 filt\nM3−M1 (n=60)", obs_c["Obs-S5_2D_crossing"]["diffs"]["M3_minus_M1"]["d_lam40"]),
        pt("Obs-S5 no-filt\nM3−M1 (n=6)", cc["Conv_ObsS5_nofilter"]["diffs"]["M3_minus_M1"]["d_lam40"]),
        pt("O2 98% modes\nO2−M1 (n=72)", obs_c["Obs-S1_2D"]["diffs"]["O2_minus_M1"]["d_lam40"]),
        pt("O2 99.5% modes\nO2−M1 (n=6)", cc["Conv_O2_keep0p995"]["diffs"]["O2_minus_M1"]["d_lam40"]),
    ]
    xp = np.arange(len(items))
    ax.errorbar(xp, [z[1] for z in items], yerr=[[z[2] for z in items], [z[3] for z in items]],
                fmt="D", color="#9467bd", capsize=3.5, ms=6)
    ax.axhline(0, color="k", lw=0.7)
    ax.axvline(1.5, color="0.5", ls=":", lw=1.0)
    ax.text(0.24, 0.94, "S5 |ΔH/H|:\nfilt 4.3e-2 →\nno-filt 3.2e-4", transform=ax.transAxes,
            ha="center", va="top", fontsize=7.5, bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="0.7"))
    ax.set_xticks(xp); ax.set_xticklabels([z[0] for z in items], fontsize=7.8)
    ax.set_ylabel(r"Paired $\Delta \lambda_{40}$")
    ax.set_title("(c) Filter Invariance (Obs-S5) & O2 Mode Retention")

    # (d) Obs-S1_2D M3−M1 across independent seeds & T_end=80 Tp
    ax = axes[1, 1]
    items = [
        pt("15–45 Tp\nprod (n=72)", obs_c["Obs-S1_2D"]["diffs"]["M3_minus_M1"]["d_lam40"]),
        pt("15–45 Tp\nOrder134 (n=12)", cc["Conv_Order_M134_ObsS1"]["diffs"]["M3_minus_M1"]["d_lam40"]),
        pt("15–80 Tp\nTend80 (n=12)", cc["Conv_Tend_80Tp"]["diffs"]["M3_minus_M1"]["d_lam40"]),
    ]
    xp = np.arange(len(items))
    ax.errorbar(xp, [z[1] for z in items], yerr=[[z[2] for z in items], [z[3] for z in items]],
                fmt="o-", color="#ff7f0e", capsize=3.5, ms=6)
    ax.axhline(obs_c["Obs-S1_2D"]["diffs"]["O2_minus_M1"]["d_lam40"][0], color="#dd8452", ls="--", lw=1.1,
               label=r"Bound O2−M1 (+0.0315)")
    ax.axhline(0, color="k", lw=0.7)
    ax.text(0.98, 0.14, "80 Tp P(H>2):\nM3/M1 = 0.419", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=7.8, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.7"))
    ax.set_xticks(xp); ax.set_xticklabels([z[0] for z in items], fontsize=8)
    ax.set_ylabel(r"Paired $\lambda_{40}(M3) - \lambda_{40}(M1)$")
    ax.set_title("(d) Obs-S1_2D Independent Seeds & 80 Tp Extension")
    ax.legend(loc="upper left", fontsize=7.8)

    fig.suptitle("Convergence & Sensitivity Checks (95% Realization-Level Cluster Bootstrap CIs)", y=1.01)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig5_convergence_suite.png", bbox_inches="tight")
    plt.close(fig)


def fig_resolution_convergence(rev_data):
    """Figure 6: Resolution & spectral-cutoff convergence ladder on Obs-S1 (true CRN M1, O2, M3)."""
    if not rev_data:
        return
    by_name = {c["name"]: c for c in rev_data["cases"]}
    ladder = [
        ("Rev_ObsS1_128x64_kc2p5", "128×64\nkc=2.5"),
        ("Rev_ObsS1_160x80_kc3p0", "160×80\nkc=3.0"),
        ("Rev_ObsS1_192x96_kc3p0", "192×96\nkc=3.0"),
        ("Rev_ObsS1_256x128_kc3p0", "256×128\nkc=3.0"),
        ("Rev_ObsS1_320x160_kc3p0", "320×160\nkc=3.0"),
    ]
    present = [(n, l) for n, l in ladder if n in by_name]
    if len(present) < 3:
        return

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.0))
    x = np.arange(len(present))
    xlabels = [f"{l}\n(n={by_name[n]['n_real_stable']})" for n, l in present]

    # (a) Paired excess-kurtosis differences: O2-M1, M3-M1, M3-O2
    ax = axes[0, 0]
    for dk, lbl, col, mk, dx in [
        ("O2_minus_M1", r"Bound: $\mathrm{O2} - M_1$", "#dd8452", "^-", -0.08),
        ("M3_minus_M1", r"Total NL: $M_3 - M_1$", "#4c72b0", "o-", 0.0),
        ("M3_minus_O2", r"Beyond 2nd order: $M_3 - \mathrm{O2}$", "#55a868", "s-", 0.08),
    ]:
        ys, lo, hi = [], [], []
        for n, _ in present:
            v = by_name[n]["diffs"][dk]["d_lam40"]
            ys.append(v[0]); lo.append(v[0] - v[1]); hi.append(v[2] - v[0])
        ax.errorbar(x + dx, ys, yerr=[lo, hi], fmt=mk, color=col, capsize=3.5, lw=1.8, ms=6, label=lbl)
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(xlabels, fontsize=8)
    ax.set_ylabel(r"Paired $\Delta \lambda_{40}$ (15–45 $T_p$)")
    ax.set_title("(a) Paired Excess Kurtosis vs Grid Resolution (Obs-S1)")
    ax.legend(fontsize=8)

    # (b) Spatial wave-height exceedance ratios M3/M1 and M3/O2 at H/Hs > 1.4, 1.6, 1.8
    ax = axes[0, 1]
    for thr, lbl, col, mk in [
        ("1.40", r"$H/H_s > 1.4$ ($M_3/M_1$)", "#1f77b4", "o-"),
        ("1.60", r"$H/H_s > 1.6$ ($M_3/M_1$)", "#ff7f0e", "s-"),
        ("1.40", r"$H/H_s > 1.4$ ($M_3/\mathrm{O2}$)", "#1f77b4", "o--"),
        ("1.60", r"$H/H_s > 1.6$ ($M_3/\mathrm{O2}$)", "#ff7f0e", "s--"),
    ]:
        dk = "M3_minus_M1" if "M_1" in lbl else "M3_minus_O2"
        ys = [by_name[n]["diffs"][dk]["ratios_spatial_H"].get(thr, np.nan) for n, _ in present]
        ax.plot(x, ys, mk, color=col, lw=1.7, ms=5.5, label=lbl)
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_xticks(x); ax.set_xticklabels(xlabels, fontsize=8)
    ax.set_ylabel("Spatial Exceedance Probability Ratio")
    ax.set_ylim(0.65, 1.12)
    ax.set_title(r"(b) Spatial $H/H_s$ Tail Ratios vs Grid Resolution (Obs-S1)")
    ax.legend(fontsize=8)

    # (c) Skewness lam3 (O2 vs M3) showing 2k bound-harmonic recovery
    ax = axes[1, 0]
    for mod, lbl, col, mk in [
        ("O2", r"Exact 2nd-order ($\mathrm{O2}$)", "#dd8452", "^-"),
        ("M3", r"HOS $M=3$", "#55a868", "s-"),
    ]:
        ys, lo, hi = [], [], []
        for n, _ in present:
            v = by_name[n]["models"][mod]["lam3"]
            ys.append(v[0]); lo.append(v[0] - v[1]); hi.append(v[2] - v[0])
        ax.errorbar(x, ys, yerr=[lo, hi], fmt=mk, color=col, capsize=3.5, lw=1.8, ms=6, label=lbl)
    ax.set_xticks(x); ax.set_xticklabels(xlabels, fontsize=8)
    ax.set_ylabel(r"Skewness $\lambda_3$")
    ax.set_title(r"(c) Skewness Recovery as $k_{\max}$ Resolves $2\mathbf{k}$ Harmonics")
    ax.legend(fontsize=8)

    # (d) Cutoff & grid separation + additional storms at 192x96 kc=3.0 (if present)
    ax = axes[1, 1]
    extra_keys = [
        ("Rev_ObsS1_192x96_kc2p5", "S1\n192×96\nkc=2.5"),
        ("Rev_ObsS1_256x128_kc2p5", "S1\n256×128\nkc=2.5"),
        ("Rev_ObsS1_256x128_kc3p0", "S1\n256×128\nkc=3.0"),
        ("Rev_ObsS1_256x128_kc3p5", "S1\n256×128\nkc=3.5"),
        ("Rev_ObsS1_320x160_kc3p0", "S1\n320×160\nkc=3.0"),
        ("Rev_ObsS2_256x128_kc3p0", "S2\n256×128\nkc=3.0"),
    ]
    ep = [(n, l) for n, l in extra_keys if n in by_name]
    xe = np.arange(len(ep))
    ys, lo, hi = [], [], []
    for n, _ in ep:
        v = by_name[n]["diffs"]["M3_minus_O2"]["d_lam40"]
        ys.append(v[0]); lo.append(v[0] - v[1]); hi.append(v[2] - v[0])
    ax.errorbar(xe, ys, yerr=[lo, hi], fmt="D", color="#55a868", capsize=3.5, ms=6, label=r"$M_3 - \mathrm{O2}$")
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(xe); ax.set_xticklabels([f"{l}\n(n={by_name[n]['n_real_stable']})" for n, l in ep], fontsize=7.3)
    ax.set_ylabel(r"Paired $\Delta \lambda_{40}(M_3 - \mathrm{O2})$")
    ax.set_title(r"(d) Cutoff Sensitivity ($k_c$) & Resolved-Grid Storms")
    ax.legend(fontsize=8)

    fig.suptitle("Resolution & Spectral-Cutoff Convergence (True CRN-Paired M1, O2, M3)", y=1.01)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig6_resolution_convergence.png", bbox_inches="tight")
    plt.close(fig)


def fig_round2_bound_and_longtime(r2_data):
    """Figure 7: Round-2 matched-IC grid convergence, 100 Tp evolution, and 3D dispersion-shell decomposition."""
    if not r2_data:
        return
    by = {c["name"]: c for c in r2_data["cases"]}
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.2))

    # (a) Long-horizon kurtosis evolution 0 -> 100 Tp on 192x96 and 256x128 (kc=3.0)
    ax = axes[0, 0]
    for nm, lbl, col in [
        ("Matched_ObsS1_192x96_kc3p0_T100", "192×96 kc=3.0 (M3−O2)", "#4c72b0"),
        ("Matched_ObsS1_256x128_kc3p0_T100", "256×128 kc=3.0 (M3−O2)", "#55a868"),
    ]:
        if nm not in by:
            continue
        c = by[nm]
        t = np.array(c["snap_t_tp"])
        y = np.array(c["snap_m3_minus_o2_l40_mean"])
        se = np.array(c["snap_m3_minus_o2_l40_se"])
        ax.plot(t, y, "-", color=col, lw=1.8, label=f"{lbl} (n={c['n_real_stable']})")
        ax.fill_between(t, y - 1.96 * se, y + 1.96 * se, color=col, alpha=0.16)
    if "Matched_ObsS1_256x128_kc3p0_T100" in by:
        c = by["Matched_ObsS1_256x128_kc3p0_T100"]
        t = np.array(c["snap_t_tp"])
        y21 = np.array(c["snap_o2_l40_mean"]) - np.array(c["snap_m1_l40_mean"])
        ax.plot(t, y21, "--", color="#dd8452", lw=1.4, label="256×128 Bound O2−M1")
    ax.axhline(0.0, color="k", lw=0.7)
    ax.axhline(6.0 * (0.072 ** 2), color="#c44e52", ls=":", lw=1.2, label=r"NB 3rd-order bound $6\mu^2 \approx 0.031$")
    ax.set_xlabel(r"$t / T_p$")
    ax.set_ylabel(r"Excess kurtosis difference $\Delta \lambda_{40}(t)$")
    ax.set_title("(a) Long-Horizon Evolution on Obs-S1 (0–100 $T_p$)")
    ax.legend(fontsize=7.6, loc="upper left")

    # (b) 3D dispersion-shell separation across time windows on 256x128 (or 192x96 fallback)
    ax = axes[0, 1]
    ref_nm = "Matched_ObsS1_256x128_kc3p0_T100" if "Matched_ObsS1_256x128_kc3p0_T100" in by else "Matched_ObsS1_192x96_kc3p0_T100"
    if ref_nm in by:
        c = by[ref_nm]
        wins = [w for w in ("15-45", "45-75", "70-100") if w in c["disp_filter"]]
        xw = np.arange(len(wins))
        wbar = 0.20
        for k, (key, lbl, col) in enumerate([
            ("O2_win", r"2nd-order ($\mathrm{O2}-M_1$)", "#dd8452"),
            ("off_tot", r"Total off-shell ($M_3 - M_{3,\mathrm{filt}}$)", "#8c564b"),
            ("off_ex", r"Off-shell beyond $\mathrm{O2}$", "#e377c2"),
            ("on_sh", r"On-shell ($M_{3,\mathrm{filt}} - M_{1,\mathrm{filt}}$)", "#1f77b4"),
        ]):
            ys, lo, hi = [], [], []
            for wl in wins:
                fs = c["disp_filter"][wl]
                if key == "O2_win":
                    v = c["windows"][wl]["diffs"]["O2_minus_M1"]["d_lam40"]
                elif key == "off_tot":
                    v = fs["off_shell_M3_minus_M1"]
                elif key == "off_ex":
                    v = fs["off_shell_M3_minus_win_O2_M1"]
                else:
                    v = fs["on_shell_M3_minus_M1"]
                ys.append(v[0]); lo.append(v[0] - v[1]); hi.append(v[2] - v[0])
            ax.bar(xw + (k - 1.5) * wbar, ys, wbar, yerr=[lo, hi], capsize=2.5, color=col, label=lbl)
        ax.axhline(0.0, color="k", lw=0.7)
        ax.set_ylim(-0.070, 0.155)
        ax.set_xticks(xw)
        ax.set_xticklabels([f"{w} $T_p$" for w in wins], fontsize=8.5)
        ax.set_ylabel(r"Excess kurtosis component $\Delta \lambda_{40}$")
        ax.set_title(f"(b) 3D Dispersion-Shell Separation ({c['config']['Nx']}×{c['config']['Ny']}, n={c['n_real_stable']})")
        ax.legend(fontsize=7.3, loc="upper left")

    # (c) Exact matched-IC cross-grid & cutoff comparison (15-45 Tp)
    ax = axes[1, 0]
    grid_list = [
        ("Matched_ObsS1_192x96_kc3p0_T100", "192×96\nkc=3.0"),
        ("Matched_ObsS1_256x128_kc3p0_T100", "256×128\nkc=3.0"),
        ("Matched_ObsS1_320x160_kc3p0_T45", "320×160\nkc=3.0"),
        ("Matched_ObsS1_256x128_kc3p5_T45", "256×128\nkc=3.5"),
    ]
    gp = [(n, l) for n, l in grid_list if n in by and "15-45" in by[n]["windows"]]
    xg = np.arange(len(gp))
    for k, (src, lbl, col, mk, dx) in enumerate([
        ("M3_O2", r"Total $M_3 - \mathrm{O2}$", "#55a868", "s-", -0.10),
        ("off_ex", r"Off-shell beyond $\mathrm{O2}$", "#e377c2", "^-", 0.0),
        ("on_sh", r"On-shell $M_{3,\mathrm{filt}} - M_{1,\mathrm{filt}}$", "#1f77b4", "o-", 0.10),
    ]):
        ys, lo, hi = [], [], []
        for nm, _ in gp:
            c = by[nm]
            if src == "M3_O2":
                v = c["windows"]["15-45"]["diffs"]["M3_minus_O2"]["d_lam40"]
            elif src == "off_ex":
                v = c["disp_filter"]["15-45"]["off_shell_M3_minus_win_O2_M1"]
            else:
                v = c["disp_filter"]["15-45"]["on_shell_M3_minus_M1"]
            ys.append(v[0]); lo.append(v[0] - v[1]); hi.append(v[2] - v[0])
        ax.errorbar(xg + dx, ys, yerr=[lo, hi], fmt=mk, color=col, capsize=3.5, lw=1.7, ms=6, label=lbl)
    ax.axhline(0.0, color="k", lw=0.7)
    ax.set_xticks(xg)
    ax.set_xticklabels([f"{l}\n(n={by[n]['n_real_stable']})" for n, l in gp], fontsize=8)
    ax.set_ylabel(r"$\Delta \lambda_{40}$ (15–45 $T_p$, matched ICs)")
    ax.set_title("(c) Matched-IC Cross-Grid & Cutoff Stability (15–45 $T_p$)")
    ax.legend(fontsize=7.6)

    # (d) Rogue crest counts C/Hs > 1.25: raw M3 vs O2 vs dispersion-shell-filtered M3
    ax = axes[1, 1]
    if gp:
        xg2 = np.arange(len(gp))
        wb = 0.25
        p_o2, p_m3, p_f3 = [], [], []
        for nm, _ in gp:
            c = by[nm]
            p_o2.append(c["windows"]["15-45"]["models"]["O2"]["spatial_C_exc"]["1.25"]["P"] * 1e5)
            p_m3.append(c["windows"]["15-45"]["models"]["M3"]["spatial_C_exc"]["1.25"]["P"] * 1e5)
            p_f3.append(c["disp_filter"]["15-45"]["M3"]["C125_filt"]["P"] * 1e5)
        ax.bar(xg2 - wb, p_o2, wb, color="#dd8452", label=r"$\mathrm{O2}$ (raw)")
        ax.bar(xg2, p_m3, wb, color="#55a868", label=r"$M_3$ (raw)")
        ax.bar(xg2 + wb, p_f3, wb, color="#1f77b4", label=r"$M_{3,\mathrm{filt}}$ (on-shell)")
        ax.set_xticks(xg2)
        ax.set_xticklabels([f"{l}\n(n={by[n]['n_real_stable']})" for n, l in gp], fontsize=8)
        ax.set_ylabel(r"$P(\eta_c / H_s > 1.25)$ $[\times 10^{-5}]$")
        ax.set_title(r"(d) Rogue Crests (15–45 $T_p$): Bound Steepening vs On-Shell")
        ax.legend(fontsize=8)

    fig.suptitle("Round-2 Checks: Matched-IC Convergence, 100 $T_p$ Horizon & 3D Bound-Wave Separation (Obs-S1)", y=1.01)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig7_round2_bound_and_longtime.png", bbox_inches="tight")
    plt.close(fig)


def main():
    fig_obs_spectra()
    obs_data = load_json("results_obs.json")
    jon_data = load_json("results_jonswap.json")
    conv_data = load_json("results_conv.json")
    rev_data = load_json("results_conv_revised.json")
    r2_data = load_json("results_round2_revision.json")
    if obs_data:
        fig_obs_comparison(obs_data)
        fig_spread_sweep(obs_data, jon_data)
        fig_transients_fedele(obs_data, jon_data)
        fig_convergence(obs_data, conv_data)
    if rev_data:
        fig_resolution_convergence(rev_data)
    if r2_data:
        fig_round2_bound_and_longtime(r2_data)
    print("Generated figures in", FIG_DIR)


if __name__ == "__main__":
    main()
