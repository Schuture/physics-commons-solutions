"""Generate publication-quality summary figures for PC-011570."""
from __future__ import annotations

import json
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load_if_exists(path):
    return json.load(open(path)) if os.path.exists(path) else None


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(base, "data")
    fig_dir = os.path.join(base, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    # --- Figure 1: Synthetic ground-truth benchmark ---
    sb = load_if_exists(os.path.join(data_dir, "synthetic_benchmark.json"))
    if sb is not None:
        fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
        mc = sb["main_curves"]
        g = np.array(mc["grid"])
        ax = axes[0]
        ax.plot(g, mc["D_tot"], "k-", lw=2.0, label=r"$D(\omega)$ total")
        ax.plot(g, mc["D_true"], "C3-", lw=2.2, label=r"$D_Q^{\mathrm{true}}$")
        ax.plot(g, mc["D_Q_A_d_2"], "C0--", lw=1.8, label=r"$D_Q^{\mathcal{A},d}$ ($\lambda_c=2\lambda_{\rm ph}$)")
        ax.plot(g, mc["D_Q_A_v_2"], "C1:", lw=1.7, label=r"$D_Q^{\mathcal{A},v}$ ($\lambda_c=2\lambda_{\rm ph}$)")
        ax.plot(g, mc["D_Q_phm"], "C2-.", lw=1.5, label=r"$D_Q^{\mathrm{PHM}}$")
        ax.plot(g, mc["D_Q_pr_010"], "C7-", lw=1.5, alpha=0.8, label=r"$D_Q^{\mathrm{PR}<0.10}$ (0%)")
        ax.set_xlim(0.15, 1.35)
        ax.set_ylim(-0.005, max(mc["D_tot"]) * 0.55)
        ax.set_xlabel(r"$\omega$")
        ax.set_ylabel(r"$D(\omega)$ per node")
        ax.set_title(r"2D strong hyb. ($N=1024, \sigma_k=0.35, \gamma_h=1$)")
        ax.legend(fontsize=7.5, frameon=False)

        ax = axes[1]
        gh_cases = [c for c in sb["cases"] if c["label"].startswith("2D_L32_sk035_g")]
        ghs = [c["gamma_h"] for c in gh_cases]
        for key, lbl, fmt in [
            ("A_d_15", r"$\mathcal{A},d$ ($1.5\lambda_{\rm ph}$)", "C0-o"),
            ("A_d_2", r"$\mathcal{A},d$ ($2\lambda_{\rm ph}$)", "C0--s"),
            ("A_v_2", r"$\mathcal{A},v$ ($2\lambda_{\rm ph}$)", "C1-^"),
            ("phm", "PHM subspace", "C2-v"),
            ("pr_010", r"$\mathrm{PR}<0.10$", "C7-x"),
        ]:
            rs = [c["methods"].get(key, {}).get("pearson_r", np.nan) for c in gh_cases]
            ax.plot(ghs, rs, fmt, lw=1.7, ms=6, label=lbl)
        ax.set_xlabel(r"Hybridization strength $\gamma_h$")
        ax.set_ylabel(r"Pearson $r$ vs. $w_\alpha^{Q,\mathrm{true}}$")
        ax.set_ylim(-0.05, 1.05)
        ax.set_title("Per-mode recovery vs. hybridization")
        ax.legend(fontsize=7.5, frameon=False, loc="lower left")

        ax = axes[2]
        a2 = sb["analytical_2x2"]
        xs = [r["V_over_w02"] for r in a2]
        ax.plot(xs, [r["A_d_minus"] for r in a2], "C0-o", lw=1.8, label=r"$w_-^{\mathcal{A},d}$ (dipole)")
        ax.plot(xs, [r["A_v_minus"] for r in a2], "C1-s", lw=1.8, label=r"$w_-^{\mathcal{A},v}$ (SVD $\mathcal{M}^{-1/2}$)")
        ax.plot(xs, [r.get("analytic_v_minus", r.get("analytic_minus")) for r in a2], "k--", lw=1.2, label=r"$\frac{1}{2} + \frac{V}{2\omega_0^2}$")
        ax.axhline(0.5, color="C3", ls=":", lw=1.3, label=r"True $w_\pm^{Q} = 0.5$")
        ax.set_xlabel(r"Resonant coupling $V/\omega_0^2$")
        ax.set_ylabel(r"Weight on lower hybrid $e_-$")
        ax.set_title(r"$2\times 2$ resonant-hybrid theorem ($\Lambda=100$)")
        ax.legend(fontsize=7.5, frameon=False)

        plt.tight_layout()
        plt.savefig(os.path.join(fig_dir, "fig1_synthetic_ground_truth.png"), dpi=160)
        plt.close()

    # --- Figure 2: Dispersion omega_IW(k)/k vs omega_SQ(k)/k ---
    panels = [
        ("glass_2d_N4000_Tp0.70.json", r"2D PIPL $T_p=0.70$ ($N=4000$)"),
        ("glass_2d_N1000_Tp0.70.json", r"2D PIPL $T_p=0.70$ ($N=1000$)"),
        ("glass_2d_N1000_Tp0.40.json", r"2D PIPL $T_p=0.40$ ($N=1000$)"),
        ("glass_3d_N1000_Tp0.70.json", r"3D PIPL $T_p=0.70$ ($N=1000$)"),
    ]
    loaded = [(lbl, load_if_exists(os.path.join(data_dir, fn))) for fn, lbl in panels]
    loaded = [(lbl, d) for lbl, d in loaded if d is not None]
    if loaded:
        fig, axes = plt.subplots(1, len(loaded), figsize=(4.2 * len(loaded), 3.9))
        if len(loaded) == 1:
            axes = [axes]
        for ax, (lbl, d) in zip(axes, loaded):
            q_iw = np.array(d["disp"]["q"])
            ws_iw = np.array(d["disp"]["w_s_iw"])
            q_sq = np.array(d["disp"]["q_sq"])
            ws_sq = np.array(d["disp"]["w_s_sq"])
            ok_s = np.isfinite(ws_sq) & (q_sq > 0)
            ax.plot(q_iw, ws_iw / q_iw, "C3-s", ms=4, lw=1.5, label=r"$\omega_s^{\mathrm{IW}}(k)/k$")
            ax.plot(q_sq[ok_s], ws_sq[ok_s] / q_sq[ok_s], "C0-o", ms=4, lw=1.6, label=r"$\omega_s^{\mathrm{SQ}}(k)/k$")
            ax.axhline(d["elastic"]["cs_el_mean"], color="k", ls="--", lw=1.2, label=r"$c_s^{\mathrm{el}}$")
            ax.set_xlabel(r"$k$")
            ax.set_ylabel(r"Phase velocity $\omega_s(k)/k$")
            ax.set_title(lbl, fontsize=9.5)
            ax.set_xlim(0, min(1.4, float(np.nanmax(q_iw)) + 0.05))
            ax.legend(fontsize=7.5, frameon=False)
        plt.tight_layout()
        plt.savefig(os.path.join(fig_dir, "fig2_dispersion_iw_vs_sq.png"), dpi=160)
        plt.close()

    # --- Figure 3: Real glass decompositions + fixed-omega slice correlations ---
    d2_1k = load_if_exists(os.path.join(data_dir, "glass_2d_N1000_Tp0.70.json"))
    d3_1k = load_if_exists(os.path.join(data_dir, "glass_3d_N1000_Tp0.70.json"))
    if d2_1k is not None:
        n_pan = 3 if d3_1k is not None else 2
        fig, axes = plt.subplots(1, n_pan, figsize=(4.8 * n_pan, 4.2))
        def plot_spec(ax, d, title):
            sp = d["spectra"]
            g = np.array(sp["grid"])
            ax.plot(g, sp["D_tot"], "k-", lw=2.0, label=r"$D(\omega)$")
            if "D_ph_deb_el" in sp:
                ax.plot(g, sp["D_ph_deb_el"], "k--", lw=1.3, label=r"$D_{\rm D}^{\rm el}(\omega)$")
            for k, lbl, sty in [
                ("D_Q_A_d_2", r"$D_Q^{\mathcal{A},d}$ ($2\lambda_{\rm ph}$)", "C0-"),
                ("D_Q_cr_nl", r"$D_Q^{\mathrm{CR,NL}}$", "C2--"),
                ("D_Q_sq_adapt", r"$D_Q^{\mathrm{SQ,adapt}}$", "C4-."),
                ("D_Q_phm", r"$D_Q^{\mathrm{PHM}}$", "C1:"),
                ("D_Q_pr_010", r"$D_Q^{\mathrm{PR}<0.10}$", "C7-"),
            ]:
                if k in sp:
                    ax.plot(g, sp[k], sty, lw=1.7, label=lbl)
            ax.set_xlabel(r"$\omega$")
            ax.set_ylabel(r"$D(\omega)$ per particle")
            ax.set_title(title, fontsize=9.5)
            ax.legend(fontsize=7.2, frameon=False)
        plot_spec(axes[0], d2_1k, r"2D PIPL $T_p=0.70, N=1000$")
        if d3_1k is not None:
            plot_spec(axes[1], d3_1k, r"3D PIPL $T_p=0.70, N=1000$")
        ax = axes[-1]
        sc = d2_1k.get("slice_corr", {})
        if sc:
            lbls = list(sc.keys())
            x = np.arange(len(lbls))
            for key, nm, fmt in [
                ("A_d_2_vs_cr", r"$r(\mathcal{A},d;\,\mathrm{CR})$", "C0-o"),
                ("A_d_2_vs_A_v_2", r"$r(\mathcal{A},d;\,\mathcal{A},v)$", "C1--s"),
                ("A_d_2_vs_negPR", r"$r(\mathcal{A},d;\,-\mathrm{PR})$", "C7-^"),
            ]:
                vals = [sc[s].get(key, np.nan) for s in lbls]
                ax.plot(x, vals, fmt, lw=1.8, ms=6, label=nm)
            ax.set_xticks(x)
            ax.set_xticklabels(lbls, rotation=15, fontsize=8)
            ax.set_ylabel("Fixed-$\\omega$ Pearson $r$")
            ax.set_ylim(-0.1, 1.05)
            ax.set_title(r"2D $T_p=0.70$ mode-wise agreement ($18$ cfgs)")
            ax.legend(fontsize=8, frameon=False, loc="lower left")
        plt.tight_layout()
        plt.savefig(os.path.join(fig_dir, "fig3_real_glass_decomposition.png"), dpi=160)
        plt.close()
    print("Figures saved to", fig_dir)


if __name__ == "__main__":
    main()
