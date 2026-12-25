"""Generate publication-quality figures for PC-011971 in submission/PC-011971/figures/."""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(BASE, "results")
FIG_DIR = os.path.join(BASE, "figures")


def main():
    os.makedirs(FIG_DIR, exist_ok=True)
    plt.rcParams.update({
        "font.size": 10, "axes.labelsize": 11, "axes.titlesize": 11,
        "legend.fontsize": 8.5, "figure.dpi": 150,
    })
    data = json.load(open(os.path.join(RES_DIR, "sxs_validity_map.json")))
    conv_path = os.path.join(RES_DIR, "convergence_and_dw.json")
    conv = json.load(open(conv_path)) if os.path.exists(conv_path) else None
    val_path = os.path.join(RES_DIR, "validation_mcmc_lsa_colored.json")
    val = json.load(open(val_path)) if os.path.exists(val_path) else None

    nonspin = sorted([r for r in data if abs(r["chi1z"]) < 1e-3 and abs(r["chi2z"]) < 1e-3 and (r["ecc"] or 0) < 1e-2 and r["sid"] != "1132"],
                     key=lambda r: r["q"])
    eqspin = sorted([r for r in data if r["q"] < 1.05 and abs(r["chi1z"] - r["chi2z"]) < 0.02 and (r["ecc"] or 0) < 1e-2 and r["sid"] != "1132"],
                    key=lambda r: r["chi_eff"])
    ecc_runs = [r for r in data if (r["ecc"] or 0) >= 0.05]

    # Figure 1: Nonspinning X(q) for N=2 at rho_peak = 50 and 200 separating GoF, Kerr, Agnostic, A220, A221, A222
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), sharey=True)
    qs = [r["q"] for r in nonspin]
    for ax, rho in zip(axes, ["50", "200"]):
        xt = [r["X_table"]["N2"] for r in nonspin]
        xtm = [r["X_table"]["N2_mix"] for r in nonspin]
        ax.plot(qs, [x["beta_gof"][rho] for x in xt], "o-", label=r"$X_{\mathrm{GoF}}$ ($\rho_{\mathrm{res}}\leq 1$, mismatch)", lw=1.6)
        ax.plot(qs, [x["beta_kerr_max"][rho] for x in xt], "s-", label=r"$X_{M_f,\chi_f}$ (N2, no (3,2,0))", lw=1.6)
        ax.plot(qs, [x["beta_kerr_max"][rho] for x in xtm], "s--", label=r"$X_{M_f,\chi_f}$ (N2+(3,2,0))", lw=1.3, alpha=0.8)
        ax.plot(qs, [x["beta_agn_max"][rho] for x in xt], "^-", label=r"$X_{f_{220},\tau_{220}}$ (N2)", lw=1.4)
        ax.plot(qs, [x["beta_A220_abs"][rho] for x in xt], "d-", label=r"$X_{|A_{220}|}$ (N2)", lw=1.4)
        ax.plot(qs, [x["beta_A222_abs"][rho] for x in xt], "P-", label=r"$X_{|A_{222}|}$ (N2, anti-overfit)", lw=1.8, color="crimson")
        ax.axhline(9.4, color="gray", ls=":", lw=1.2, label=r"Kuntz (2026) $t_S\simeq 9.4M$ ($q\to\infty$)")
        ax.axhline(8.0, color="k", ls="--", lw=0.9, alpha=0.45, label=r"Benchmark $8M_f$")
        ax.set_xlabel(r"Mass ratio $q = m_1 / m_2$")
        ax.set_title(rf"Nonspinning quasicircular, $\rho_{{\mathrm{{peak}}}} = {rho}$")
        ax.grid(True, alpha=0.25)
        ax.set_xlim(0.5, 15.5)
        ax.set_ylim(-2.5, 22)
    axes[0].set_ylabel(r"Earliest valid start time $X = (t_0 - t_{\mathrm{peak}})/M_f$")
    axes[1].legend(loc="upper right", fontsize=7.5, ncol=1, framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_nonspinning_Xq.png"))
    plt.close(fig)

    # Figure 2: Equal-mass aligned-spin X(chi_eff) for N=2 at rho_peak = 50, 200
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), sharey=True)
    cs = [r["chi_eff"] for r in eqspin]
    for ax, rho in zip(axes, ["50", "200"]):
        xt = [r["X_table"]["N2"] for r in eqspin]
        xtm = [r["X_table"]["N2_mix"] for r in eqspin]
        ax.plot(cs, [x["beta_gof"][rho] for x in xt], "o-", label=r"$X_{\mathrm{GoF}}$ (N2)", lw=1.6)
        ax.plot(cs, [x["beta_kerr_max"][rho] for x in xt], "s-", label=r"$X_{M_f,\chi_f}$ (N2)", lw=1.6)
        ax.plot(cs, [x["beta_kerr_max"][rho] for x in xtm], "s--", label=r"$X_{M_f,\chi_f}$ (N2+(3,2,0))", lw=1.4)
        ax.plot(cs, [x["beta_A220_abs"][rho] for x in xt], "d-", label=r"$X_{|A_{220}|}$ (N2)", lw=1.4)
        ax.plot(cs, [x["beta_A221_abs"][rho] for x in xtm], "v--", label=r"$X_{|A_{221}|}$ (N2+(3,2,0))", lw=1.4)
        ax.plot(cs, [x["beta_A222_abs"][rho] for x in xtm], "P-", label=r"$X_{|A_{222}|}$ (N2+(3,2,0))", lw=1.7, color="crimson")
        ax.set_xlabel(r"Effective aligned spin $\chi_{\mathrm{eff}}$ ($q=1$)")
        ax.set_title(rf"Aligned-spin $q=1$, $\rho_{{\mathrm{{peak}}}} = {rho}$")
        ax.grid(True, alpha=0.25)
        ax.set_xlim(-1.05, 1.05)
        ax.set_ylim(-2.5, 34)
    axes[0].set_ylabel(r"Earliest valid start time $X = (t_0 - t_{\mathrm{peak}})/M_f$")
    axes[1].legend(loc="upper left", fontsize=7.5, framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_aligned_spin_Xchi.png"))
    plt.close(fig)

    # Figure 3: SNR scaling X(rho_peak) for N=0, 1, 2, 3 (with (3,2,0)) on SXS:1155 + Pythagorean split
    r1155 = next(r for r in data if r["sid"] == "1155")
    rhos = [10, 20, 30, 50, 100, 200, 500, 1000]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    for sn, lbl, mk in [("N0_mix", "N=0+(3,2,0)", "o"), ("N1_mix", "N=1+(3,2,0)", "s"),
                        ("N2_mix", "N=2+(3,2,0)", "^"), ("N3_mix", "N=3+(3,2,0)", "d")]:
        ys = [r1155["X_table"][sn]["beta_kerr_max"][str(rho)] for rho in rhos]
        ax1.plot(rhos, ys, f"{mk}-", label=lbl, lw=1.6)
    ys_n2_nomix = [r1155["X_table"]["N2"]["beta_kerr_max"][str(rho)] for rho in rhos]
    ax1.plot(rhos, ys_n2_nomix, "^--", color="k", label="N=2 (no (3,2,0))", lw=1.5)
    ax1.set_xscale("log")
    ax1.set_xlabel(r"Peak-to-end ringdown SNR $\rho_{\mathrm{peak}}$")
    ax1.set_ylabel(r"$X_{M_f,\chi_f}$ [$M_f$]")
    ax1.set_title(r"SXS:BBH:1155 ($q=1$, nonspinning): SNR & mode-set map")
    ax1.legend(fontsize=8, loc="upper left")
    ax1.grid(True, which="both", alpha=0.25)

    t0g = np.array(r1155["t0_grid"])
    c2 = r1155["curves"]["N2"]
    ax2.semilogy(t0g, c2["rho_sys_inf_frac"], "k-", lw=2.0, label=r"Total $\rho_{\mathrm{sys},\infty}/\rho_{\mathrm{peak}}$")
    ax2.semilogy(t0g, c2.get("rho_res_fixed_frac", c2["rho_res_frac"]), "C0--", lw=1.7, label=r"Visible fixed-Kerr $\rho_{\mathrm{res,fix}}/\rho_{\mathrm{peak}}$")
    ax2.semilogy(t0g, c2["rho_abs_inf_frac"], "C3-", lw=1.7, label=r"Invisible absorbed $\rho_{\mathrm{abs},\infty}/\rho_{\mathrm{peak}}$")
    ax2.semilogy(t0g, c2["beta_kerr_max"], "C2:", lw=1.8, label=r"$\beta_{M_f,\chi_f}$ (N2)")
    ax2.semilogy(t0g, c2["beta_A222_abs"], "C4-.", lw=1.6, label=r"$\beta_{|A_{222}|}$ (N2)")
    ax2.axhline(1e-2, color="gray", ls="--", lw=0.9, label=r"$\rho_{\mathrm{peak}}=100$ threshold")
    ax2.set_xlabel(r"Start time $t_0 - t_{\mathrm{peak}}$ [$M_f$]")
    ax2.set_ylabel(r"Normalized error / bias ratio $\beta$")
    ax2.set_title(r"Pythagorean split: overfitting vs visible residual (N2, SXS:1155)")
    ax2.set_xlim(-2, 26)
    ax2.set_ylim(1e-5, 3)
    ax2.legend(fontsize=7.3, loc="lower left")
    ax2.grid(True, which="both", alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_snr_pythagorean_1155.png"))
    plt.close(fig)

    # Figure 4: Direct Wave comparison (arXiv:2612.31193) + Overfitting gap (A222 vs Kerr vs GoF)
    if conv is not None and conv.get("direct_wave_comparison"):
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))
        dw_ns = [d for d in conv["direct_wave_comparison"] if d["sid"] in {"1155", "1166", "1179", "1220", "0296", "0185", "2477"}]
        dw_ns.sort(key=lambda d: d["q"])
        qdw = [d["q"] for d in dw_ns]
        map_by_sid = {r["sid"]: r for r in data}
        ax1.plot(qdw, [map_by_sid[d["sid"]]["X_table"]["N2_mix"]["beta_kerr_max"]["100"] for d in dw_ns], "s-", label=r"QNM N2+(3,2,0): $X_{M_f,\chi_f}$")
        ax1.plot(qdw, [map_by_sid[d["sid"]]["X_table"]["N2_mix"]["beta_A220_abs"]["100"] for d in dw_ns], "d--", label=r"QNM N2+(3,2,0): $X_{|A_{220}|}$")
        ax1.plot(qdw, [d["models"]["N1_mix_DW"]["X_kerr_100"] for d in dw_ns], "^-", label=r"N1+(3,2,0)+DW: $X_{M_f,\chi_f}$")
        ax1.plot(qdw, [d["models"]["N1_mix_DW"]["X_A220_100"] for d in dw_ns], "v--", label=r"N1+(3,2,0)+DW: $X_{|A_{220}|}$")
        ax1.plot(qdw, [d["models"]["N1_mix_DW"]["X_gof_100"] for d in dw_ns], "o:", label=r"N1+(3,2,0)+DW: $X_{\mathrm{GoF}}$")
        ax1.set_xlabel(r"Mass ratio $q$")
        ax1.set_ylabel(r"Earliest valid start time $X$ [$M_f$]")
        ax1.set_title(r"QNM-only vs Direct Wave (2612.31193), $\rho_{\mathrm{peak}}=100$")
        ax1.legend(fontsize=7.6)
        ax1.grid(True, alpha=0.25)

        # Panel 2: MCMC vs MLE vs LSA validation
        if val is not None:
            mc = val["mcmc_vs_mle_lsa"]
            idx = np.arange(len(mc))
            lbls = [f"{r['sid']}:{r['model']}\nt={r['t0']:.0f},$\\rho$={r['rho_peak']:.0f}" for r in mc]
            ax2.semilogy(idx, [max(r["b_mcmc_M"], r["b_mcmc_c"]) for r in mc], "ko", label="Bayesian MCMC (max)", ms=6)
            ax2.semilogy(idx, [max(r["b_mle_M"], r["b_mle_c"]) for r in mc], "s", color="C0", label="Exact MLE+Fisher", ms=5, alpha=0.85)
            ax2.semilogy(idx, [max(r["b_lsa_M"], r["b_lsa_c"]) for r in mc], "^", color="C3", label="LSA (Volkel & Dhani)", ms=5, alpha=0.85)
            ax2.axhline(1.0, color="gray", ls="--", lw=1.0)
            ax2.set_xticks(idx)
            ax2.set_xticklabels(lbls, rotation=50, ha="right", fontsize=6.5)
            ax2.set_ylabel(r"$\max(|\Delta M_f|/\sigma_{M_f}, |\Delta\chi_f|/\sigma_{\chi_f})$")
            ax2.set_title("Validation: 4-chain MCMC vs MLE vs LSA")
            ax2.legend(fontsize=7.8)
            ax2.grid(True, which="both", alpha=0.25)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG_DIR, "fig4_dw_and_mcmc_validation.png"))
        plt.close(fig)

    # Figure 5: Extrapolated physical amplitude stability curves on SXS:1155 & SXS:0178 & eccentric 1363
    fig, axes = plt.subplots(1, 3, figsize=(12.8, 3.9))
    for ax, sid, title in [
        (axes[0], "1155", r"SXS:1155 ($q=1, \chi=0, e=0$)"),
        (axes[1], "0178", r"SXS:0178 ($q=1, \chi=+0.994$)"),
        (axes[2], "1363", r"SXS:1363 ($q=1, \chi=0, e=0.35$)"),
    ]:
        r = next(x for x in data if x["sid"] == sid)
        t0g = np.array(r["t0_grid"])
        cm = r["curves"]["N2_mix"]
        ax.semilogy(t0g, cm["A220_hat"], "C0-", lw=1.6, label=r"$|C_{220}^{\mathrm{ref}}(t_0)|$")
        ax.semilogy(t0g, cm["A221_hat"], "C1-", lw=1.6, label=r"$|C_{221}^{\mathrm{ref}}(t_0)|$")
        ax.semilogy(t0g, cm["A222_hat"], "C3-", lw=1.6, label=r"$|C_{222}^{\mathrm{ref}}(t_0)|$")
        for k, col in [("(2,2,0)", "C0"), ("(2,2,1)", "C1"), ("(2,2,2)", "C3")]:
            ax.axhline(r["C_inf"][k][2], color=col, ls="--", lw=0.9, alpha=0.7)
        ax.set_xlabel(r"$t_0 - t_{\mathrm{peak}}$ [$M_f$]")
        ax.set_title(title)
        ax.set_xlim(-2, 26)
        ax.set_ylim(1e-2, 1e2)
        ax.grid(True, which="both", alpha=0.25)
    axes[0].set_ylabel(r"Extrapolated amplitude $|C_{22n}^{\mathrm{ref}}(t_0)|$")
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig5_amplitude_stability.png"))
    plt.close(fig)

    print("Saved figures to", FIG_DIR)


if __name__ == "__main__":
    main()
