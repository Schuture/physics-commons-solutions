"""Generate publication-quality summary figures for PC-008508 from results_pc008508.json."""

from __future__ import annotations

import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    with open(os.path.join(_HERE, "results_pc008508.json")) as f:
        res = json.load(f)
    bench_path = os.path.join(_HERE, "bench_2204.json")
    bench = json.load(open(bench_path)) if os.path.exists(bench_path) else None

    plt.rcParams.update({
        "font.size": 10, "axes.labelsize": 11, "axes.titlesize": 11,
        "legend.fontsize": 8.0, "figure.dpi": 150, "axes.grid": True, "grid.alpha": 0.25,
    })

    # Fig 1: Full coupled W_nn(Q), ratio R_full(Q), and real-space critical correlator r^2 Wt(r)
    fig, axes = plt.subplots(2, 3, figsize=(13.8, 7.6))
    for row, key, title_tag in [(0, "CEP_C_116_500", "CEP-C (116, 500) MeV"), (1, "CEP_B_107_635", "CEP-B (107, 635) MeV [fRG]")]:
        c = res["canonical"][key]
        sp = c["spectra"]
        Q = np.array(sp["Q"])
        ax = axes[row, 0]
        ax.plot(Q, sp["W_nn_eq_full"], "k--", lw=1.8, label="Equilibrium ($T_f, \\mu_f$)")
        ax.plot(Q, sp["W_nn_full_H"], "C0-", lw=2.0, label="Model H ($D_0=0.5$ fm)")
        ax.plot(Q, sp["W_nn_full_A1"], "C3-", lw=1.8, label="Model A ($\\Gamma_0=1$ fm$^{-1}$)")
        ax.plot(Q, sp["W_nn_full_A8"], "C1-.", lw=1.5, label="Model A ($\\Gamma_0=8$ fm$^{-1}$)")
        ax.set_xlim(0, 3.0)
        ax.set_xlabel(r"$Q$ [fm$^{-1}$]")
        ax.set_ylabel(r"$W_{nn}(\tau_f, Q)$ [fm$^{-3}$]")
        ax.set_title(f"{title_tag}: Equal-time $W_{{nn}}(Q)$")
        if row == 0:
            ax.legend(frameon=True)

        ax = axes[row, 1]
        eq = np.array(sp["W_nn_eq_full"])
        ax.plot(Q, np.array(sp["W_nn_full_H"]) / eq, "C0-", lw=2.0, label="Model H ($D_0=0.5$ fm)")
        ax.plot(Q, np.array(sp["W_nn_full_A1"]) / eq, "C3-", lw=1.8, label="Model A ($\\Gamma_0=1$ fm$^{-1}$)")
        ax.plot(Q, np.array(sp["W_nn_full_A8"]) / eq, "C1-.", lw=1.5, label="Model A ($\\Gamma_0=8$ fm$^{-1}$)")
        ax.axhline(1.0, color="k", ls="--", lw=1.0)
        ax.set_xlim(0, 3.0)
        ax.set_ylim(0, 1.15)
        ax.set_xlabel(r"$Q$ [fm$^{-1}$]")
        ax.set_ylabel(r"$W_{nn}(\tau_f, Q) / W_{nn}^{\rm eq}(T_f, \mu_f, Q)$")
        ax.set_title(f"{title_tag}: Ratio to Freeze-Out Eq.")
        if row == 0:
            ax.legend(frameon=True)

        ax = axes[row, 2]
        sr = c["spatial"]
        r = np.array(sr["r_fm"])
        ax.plot(r, sr["r2_Wt_Heq"], "k--", lw=1.6, label="Eq. critical mode")
        ax.plot(r, sr["r2_Wt_H"], "C0-", lw=2.0, label="Model H (negative tail)")
        ax.plot(r, sr["r2_Wt_A1"], "C3-", lw=1.8, label="Model A ($\\Gamma_0=1$)")
        ax.axhline(0.0, color="gray", lw=0.9)
        ax.set_xlim(0, 12.0)
        ax.set_xlabel(r"$\Delta x$ [fm]")
        ax.set_ylabel(r"$\Delta x^2\,\tilde{W}_{nn}^{\rm crit}(\tau_f, \Delta x)$ [fm$^{-1}$]")
        ax.set_title(f"{title_tag}: Real-Space $r^2\\tilde{{W}}$")
        if row == 0:
            ax.legend(frameon=True)

    fig.tight_layout()
    fig.savefig(os.path.join(_HERE, "fig1_spectra_and_spatial.png"))
    plt.close(fig)

    # Fig 2: Unequal-time correlators & real-space spreading from tau_peak
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.2))
    for ax_i, key, ttag in [(0, "CEP_C_116_500", "CEP-C (116, 500)"), (1, "CEP_B_107_635", "CEP-B (107, 635)")]:
        ax = axes[ax_i]
        up = res["canonical"][key]["unequal_profile_from_peak"]
        tau = np.array(up["tau"])
        ts = up["tau_src"]
        m = tau >= ts - 1e-6
        for qk, col, lbl in [("crit_Q0.25_H", "C0", "H crit: $Q=0.25$"), ("crit_Q0.5_H", "C2", "H crit: $Q=0.50$"), ("crit_Q1.0_H", "C4", "H crit: $Q=1.00$")]:
            v = np.array(up[qk])[m]
            if abs(v[0]) > 1e-30:
                ax.plot(tau[m] - ts, v / v[0], color=col, ls="-", lw=2.0, label=lbl)
        for qk, col, lbl in [("crit_Q0.25_A", "C3", "A($\\Gamma_0=1$): $Q=0.25$"), ("crit_Q0.5_A", "C1", "A($\\Gamma_0=1$): $Q=0.50$")]:
            v = np.array(up[qk])[m]
            if abs(v[0]) > 1e-30:
                ax.plot(tau[m] - ts, v / v[0], color=col, ls="--", lw=1.7, label=lbl)
        ax.set_xlabel(r"$\tau - \tau_{\rm peak}$ [fm]")
        ax.set_ylabel(r"$W_{nn}^{\rm crit}(\tau, \tau_{\rm peak}; Q) / W_{nn}^{\rm crit}(\tau_{\rm peak}, \tau_{\rm peak}; Q)$")
        ax.set_title(f"{ttag}: Unequal-Time Decay")
        ax.legend(frameon=True, fontsize=7.8)

    ax = axes[2]
    sn = res["canonical"]["CEP_C_116_500"]["spatial_unequal_from_peak"]
    for lbl_k, col, nm in [("dt_0", "k", "Equal-time ($\\tau=\\tau_{\\rm peak}$)"),
                           ("dt_mid", "C0", "Mid ($\\tau_f+\\tau_{\\rm peak})/2$"),
                           ("dt_fo", "C2", "Freeze-out ($\\tau=\\tau_f$)")]:
        d = sn[lbl_k]
        ax.plot(d["r_fm"], d["r2_Wt"], color=col, lw=2.0, label=f"{nm} ($\\Delta\\tau={d['dtau']:.1f}$ fm)")
    ax.axhline(0.0, color="gray", lw=0.9)
    ax.set_xlim(0, 12.0)
    ax.set_xlabel(r"$\Delta x$ [fm]")
    ax.set_ylabel(r"$\Delta x^2\,\tilde{W}_{nn}^{\rm crit}(\tau, \tau_{\rm peak}; \Delta x)$ [fm$^{-1}$]")
    ax.set_title("CEP-C: Unequal-Time Spatial Spreading")
    ax.legend(frameon=True, fontsize=7.8)
    fig.tight_layout()
    fig.savefig(os.path.join(_HERE, "fig2_unequal_time_and_memory.png"))
    plt.close(fig)

    # Fig 3: Chemical freeze-out scan (Model H vs Model A) + 2204.00639 Fig. 7 benchmark
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.2))
    for ax_i, key, ttag in [(0, "CEP_C_116_500", "CEP-C (116, 500)"), (1, "CEP_B_107_635", "CEP-B (107, 635) fRG")]:
        ax = axes[ax_i]
        rows = res["freezeout_scan"][key]
        muf = [r["mu_f"] for r in rows]
        ax.plot(muf, [r["H_R_full_eq"] for r in rows], "C0o-", lw=2.0, label="Model H $y_{\\max}=1$ ($D_0=0.5$)")
        ax.plot(muf, [r["H_R_full_Q0"] for r in rows], "C0s--", lw=1.4, label="Model H $Q=0$")
        ax.plot(muf, [r["A1_R_full_eq"] for r in rows], "C3^-", lw=1.8, label="Model A $y_{\\max}=1$ ($\\Gamma_0=1$)")
        ax.plot(muf, [r["A8_R_full_eq"] for r in rows], "C1v-.", lw=1.5, label="Model A $y_{\\max}=1$ ($\\Gamma_0=8$)")
        ax.axhline(1.0, color="k", ls=":", lw=1.0)
        ax.set_ylim(0, 1.15)
        ax.set_xlabel(r"$\mu_{B,f}$ [MeV]")
        ax.set_ylabel(r"$R_{\rm full/eq}$")
        ax.set_title(f"{ttag}: Freeze-Out vs $\\mu_{{B,f}}$")
        ax.legend(frameon=True, fontsize=7.5)

    ax = axes[2]
    if bench is not None:
        xm = bench["fig7"]["xi_max"]
        ax.plot(xm, bench["fig7"]["Eq"]["Tf_140"], "k--", lw=1.6, label="Eq ($T_f=140$)")
        ax.plot(xm, bench["fig7"]["Eq"]["Tf_156"], "k:", lw=1.8, label="Eq ($T_f=156$)")
        ax.plot(xm, bench["fig7"]["ModelH"]["Tf_140_D0_0.25"], "C0v-", lw=1.6, label="H $D_0=0.25$ (140)")
        ax.plot(xm, bench["fig7"]["ModelH"]["Tf_140_D0_1.0"], "C0o-", lw=2.0, label="H $D_0=1.0$ (140)")
        ax.plot(xm, bench["fig7"]["ModelH_redshift"]["Tf_140_D0_1.0"], "C2s--", lw=1.6, label="H $D_0=1.0$+redshift")
        ax.plot(xm, bench["fig7"]["ModelA"]["Tf_140_G0_1.0"], "C3^-", lw=1.6, label="A $\\Gamma_0=1$ (140)")
        ax.set_xlabel(r"$\xi_{\max}$ [fm]")
        ax.set_ylabel(r"$\tilde{\omega}_p = \omega_p / \omega_p^{\rm nc}$")
        ax.set_title("Benchmark: 2204.00639 Fig. 7")
        ax.legend(frameon=True, fontsize=7.5)
    fig.tight_layout()
    fig.savefig(os.path.join(_HERE, "fig3_freezeout_modelH_vs_modelA.png"))
    plt.close(fig)

    # Fig 4: Transport scan + 1+1D radial flow
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.4))
    ax = axes[0]
    ts_rows = res["transport_scan"]["CEP_C_116_500"]
    lbls = [r["label"] for r in ts_rows]
    vals = [r["R_full_eq_y1"] for r in ts_rows]
    cols = ["C0" if r["mode"] == "H" else "C3" for r in ts_rows]
    y = np.arange(len(lbls))
    ax.barh(y, vals, color=cols, alpha=0.85)
    ax.axvline(1.0, color="k", ls="--", lw=1.0)
    ax.set_yticks(y)
    ax.set_yticklabels(lbls, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel(r"$R_{\rm full/eq}(y_{\max}=1)$")
    ax.set_title("CEP-C: Transport & Orientation Sensitivity")

    ax = axes[1]
    rr = res["radial_flow_CEP_C"]
    keys_s = sorted(rr.keys())
    ris = [rr[k]["r_i"] for k in keys_s]
    ax.plot(ris, [rr[k]["H_acc_y1"]["R_full_eq"] for k in keys_s], "C0o-", lw=2.0, label="1+1D Model H ($D_0=0.5$)")
    ax.plot(ris, [rr[k]["A1_acc_y1"]["R_full_eq"] for k in keys_s], "C3s-", lw=2.0, label="1+1D Model A ($\\Gamma_0=1$)")
    bj_H = res["canonical"]["CEP_C_116_500"]["H_acc_y1"]["R_full_eq"]
    bj_A = res["canonical"]["CEP_C_116_500"]["A1_acc_y1"]["R_full_eq"]
    ax.axhline(bj_H, color="C0", ls="--", lw=1.2, label=f"Bjorken 0+1D H ({bj_H:.2f})")
    ax.axhline(bj_A, color="C3", ls="--", lw=1.2, label=f"Bjorken 0+1D A ({bj_A:.2f})")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_ylim(0, 1.15)
    ax.set_xlabel(r"Initial streamline radius $r_i$ [fm]")
    ax.set_ylabel(r"$R_{\rm full/eq}(y_{\max}=1)$")
    ax.set_title("CEP-C: 1+1D Radial Flow vs Bjorken 0+1D")
    ax.legend(frameon=True, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(_HERE, "fig4_radial_and_sensitivity.png"))
    plt.close(fig)
    print("Generated 4 figures in", _HERE)


if __name__ == "__main__":
    main()
