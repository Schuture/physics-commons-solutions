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
        "font.size": 9.5, "axes.labelsize": 10.5, "axes.titlesize": 10.5,
        "legend.fontsize": 7.6, "figure.dpi": 150, "axes.grid": True, "grid.alpha": 0.25,
    })

    # ------------------------------------------------------------------
    # Fig 1: Full vs Non-Critical Ratios, Coupled Critical W_nn^crit(Q),
    #        and Coupled Real-Space Critical Correlator Delta x^2 W_tilde(Delta x)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(2, 3, figsize=(14.0, 7.6))
    for row, key, title_tag in [
        (0, "CEP_C_116_500", "CEP-C (116, 500) MeV"),
        (1, "CEP_B_107_635", "CEP-B (107, 635) MeV [fRG]"),
    ]:
        c = res["canonical"][key]
        sp = c["spectra"]
        Q = np.array(sp["Q"])
        eq_f = np.array(sp["W_nn_eq_full"])
        eq_nc = np.array(sp["W_nn_eq_nc"])

        # Col 0: Full/eq vs Non-critical/eq_nc
        ax = axes[row, 0]
        ax.plot(Q, np.array(sp["W_nn_full_H"]) / eq_f, "C0-", lw=2.0, label="Model H full / eq")
        ax.plot(Q, np.array(sp["W_nn_nc_H"]) / eq_nc, "C0--", lw=1.5, label="Model H non-crit / eq_nc")
        ax.plot(Q, np.array(sp["W_nn_full_A1"]) / eq_f, "C3-", lw=1.8, label="Model A ($\\Gamma_0=1$) full / eq")
        ax.plot(Q, np.array(sp["W_nn_nc_A1"]) / eq_nc, "C3--", lw=1.4, label="Model A ($\\Gamma_0=1$) non-crit / eq_nc")
        ax.plot(Q, np.array(sp["W_nn_full_A8"]) / eq_f, "C1-.", lw=1.5, label="Model A ($\\Gamma_0=8$) full / eq")
        ax.axhline(1.0, color="k", ls=":", lw=1.0)
        ax.set_xlim(0, 3.0)
        ax.set_ylim(0, 1.15)
        ax.set_xlabel(r"$Q$ [fm$^{-1}$]")
        ax.set_ylabel(r"$W_{nn}(\tau_f, Q) / W_{nn}^{\rm eq}(T_f, \mu_f, Q)$")
        ax.set_title(f"{title_tag}: Total vs Non-Critical Ratio")
        if row == 0:
            ax.legend(frameon=True, loc="lower right")

        # Col 1: Separated coupled critical spectrum W_nn^crit = W_full - W_nc (Model H vs D_crit=D0 control vs Eq)
        ax = axes[row, 1]
        ax.plot(Q, sp["W_nn_crit_H"], "C0-", lw=2.0, label="Model H coupled $W_{nn}^{\\rm crit}$")
        if "W_nn_crit_H_ctrl" in sp:
            ax.plot(Q, sp["W_nn_crit_H_ctrl"], "C1-.", lw=1.7, label="Control $D_{\\rm crit}=D_0$ (no CSD)")
        ax.plot(Q, sp["W_nn_eq_crit"], "k--", lw=1.5, label="Eq. singular $W_{nn}^{\\rm eq,crit}(T_f,\\mu_f)$")
        ax.plot(Q, sp["W_nn_iso_crit_pos_H"], "C2:", lw=1.5, label="Isolated $c_p^{\\rm sing,+}$ mode (H)")
        ax.axhline(0.0, color="gray", lw=0.9)
        ax.set_xlim(0, 3.0)
        ax.set_xlabel(r"$Q$ [fm$^{-1}$]")
        ax.set_ylabel(r"$W_{nn}^{\rm crit}(\tau_f, Q)$ [fm$^{-3}$]")
        ax.set_title(f"{title_tag}: Coupled Critical Spectrum")
        ax.legend(frameon=True, loc="best")

        # Col 2: Coupled real-space critical correlator Delta x^2 W_tilde(Delta x)
        ax = axes[row, 2]
        sr = c["spatial_coupled"]
        r = np.array(sr["r_fm"])
        ax.plot(r, sr["r2_Wt_H"], "C0-", lw=2.0, label="Model H coupled $W_{nn}^{\\rm crit}$")
        ax.plot(r, sr["r2_Wt_Heq"], "k--", lw=1.5, label="Eq. $W_{nn}^{\\rm eq,crit}$ (non-contact)")
        ax.axhline(0.0, color="gray", lw=0.9)
        ax.set_xlim(0, 16.0)
        ax.set_xlabel(r"$\Delta x$ [fm]")
        ax.set_ylabel(r"$\Delta x^2\,\tilde{W}_{nn}^{\rm crit}(\tau_f, \Delta x)$ [fm$^{-1}$]")
        ax.set_title(f"{title_tag}: Coupled Real-Space $\\Delta x^2\\tilde{{W}}$")
        ax.legend(frameon=True, loc="best")

    fig.tight_layout()
    fig.savefig(os.path.join(_HERE, "fig1_spectra_and_spatial.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 2: Coupled Unequal-Time Critical Correlator Decay & Real-Space Spreading
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.3))
    for ax_i, key, ttag in [
        (0, "CEP_C_116_500", "CEP-C (116, 500)"),
        (1, "CEP_B_107_635", "CEP-B (107, 635)"),
    ]:
        ax = axes[ax_i]
        up = res["canonical"][key]["unequal_profile_from_peak"]
        tau = np.array(up["tau"])
        ts = up["tau_src"]
        m = tau >= ts - 1e-6
        dt = tau[m] - ts
        # Exact Q=0 conservation curve sqrt(tau_pk / tau)
        ax.plot(dt, np.sqrt(ts / tau[m]), "k:", lw=1.5, label=r"$Q=0$ exact $\sqrt{\tau_{\rm pk}/\tau}$")
        for qk, col, lbl in [
            ("coupled_crit_Q0.25_H", "C0", "H coupled crit: $Q=0.25$"),
            ("coupled_crit_Q0.5_H",  "C2", "H coupled crit: $Q=0.50$"),
            ("coupled_crit_Q1.0_H",  "C4", "H coupled crit: $Q=1.00$"),
        ]:
            v = np.array(up[qk])[m]
            if abs(v[0]) > 1e-30:
                ax.plot(dt, v / v[0], color=col, ls="-", lw=2.0, label=lbl)
        # Compare constant-D0 control, secondary isolated single-mode Q=0.25, and full Model A Q=0.25
        if "coupled_crit_Q0.25_H_ctrl" in up:
            v_ctrl = np.array(up["coupled_crit_Q0.25_H_ctrl"])[m]
            if abs(v_ctrl[0]) > 1e-30:
                ax.plot(dt, v_ctrl / v_ctrl[0], "C1--", lw=1.5, label="Control $D_{\\rm crit}=D_0$: $Q=0.25$")
        v_iso = np.array(up["iso_crit_Q0.25_H"])[m]
        if abs(v_iso[0]) > 1e-30:
            ax.plot(dt, v_iso / v_iso[0], "C0:", lw=1.3, alpha=0.85, label="H single-mode: $Q=0.25$")
        v_af = np.array(up["full_Q0.25_A"])[m]
        if abs(v_af[0]) > 1e-30:
            ax.plot(dt, v_af / v_af[0], "C3-.", lw=1.5, label="A($\\Gamma_0=1$) full: $Q=0.25$")
        ax.axhline(0.0, color="gray", lw=0.8)
        ax.set_ylim(-0.05, 1.06)
        ax.set_xlabel(r"$\tau - \tau_{\rm peak}$ [fm]")
        ax.set_ylabel(r"$W_{nn}(\tau, \tau_{\rm pk}; Q) / W_{nn}(\tau_{\rm pk}, \tau_{\rm pk}; Q)$")
        ax.set_title(f"{ttag}: Coupled Unequal-Time ($\\sqrt{{\\tau\\tau'}}$ norm.)")
        ax.legend(frameon=True, fontsize=6.4 if ax_i == 0 else 5.8,
                  ncol=1 if ax_i == 0 else 2, loc="lower left" if ax_i == 0 else "lower right")

    ax = axes[2]
    sn = res["canonical"]["CEP_C_116_500"]["spatial_unequal_coupled_from_peak"]
    for lbl_k, col, nm in [
        ("dt_0",   "k",  "Equal-time ($\\tau=\\tau_{\\rm pk}$)"),
        ("dt_mid", "C0", "Mid ($\\tau_f+\\tau_{\\rm pk})/2$"),
        ("dt_fo",  "C2", "Freeze-out ($\\tau=\\tau_f$)"),
    ]:
        d = sn[lbl_k]
        ax.plot(d["r_fm"], d["r2_Wt"], color=col, lw=2.0, label=f"{nm} ($\\Delta\\tau={d['dtau']:.1f}$ fm)")
    ax.axhline(0.0, color="gray", lw=0.9)
    ax.set_xlim(0, 16.0)
    ax.set_xlabel(r"$\Delta x$ [fm]")
    ax.set_ylabel(r"$\Delta x^2\,\tilde{W}_{nn}^{\rm crit}(\tau, \tau_{\rm pk}; \Delta x)$ [fm$^{-1}$]")
    ax.set_title("CEP-C: Coupled Unequal-Time Spreading")
    ax.legend(frameon=True, fontsize=7.6)
    fig.tight_layout()
    fig.savefig(os.path.join(_HERE, "fig2_unequal_time_and_memory.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 3: Freeze-Out Scans (Consistent CEP-B & CEP-C, Full vs NC,
    #        Separated Critical Ratio, and 2204.00639 Fig. 7 Benchmark)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.2))

    # Top-left: CEP-C freeze-out scan (fixed T_i=160 MeV)
    ax = axes[0, 0]
    rows_C = res["freezeout_scan"]["CEP_C_116_500"]["rows"]
    muf_C = [r["mu_f"] for r in rows_C]
    ax.plot(muf_C, [r["H_R_full_eq"] for r in rows_C], "C0o-", lw=2.0, label="Model H full / eq")
    ax.plot(muf_C, [r["H_R_nc_eq_nc"] for r in rows_C], "C0s--", lw=1.4, label="Model H non-crit / eq_nc")
    ax.plot(muf_C, [r["A1_R_full_eq"] for r in rows_C], "C3^-", lw=1.8, label="Model A ($\\Gamma_0=1$) full")
    ax.plot(muf_C, [r["A1_R_nc_eq_nc"] for r in rows_C], "C3^--", lw=1.2, alpha=0.8, label="Model A ($\\Gamma_0=1$) non-crit")
    ax.plot(muf_C, [r["A8_R_full_eq"] for r in rows_C], "C1v-.", lw=1.5, label="Model A ($\\Gamma_0=8$) full")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_ylim(0, 1.05)
    ax.set_xlabel(r"$\mu_{B,f}$ [MeV]")
    ax.set_ylabel(r"Acceptance-integrated ratio ($y_{\max}=1$)")
    ax.set_title(r"CEP-C Freeze-Out Scan (fixed $T_i=160$ MeV)")
    ax.legend(frameon=True, fontsize=7.5, loc="best")

    # Top-right: CEP-B consistent freeze-out scan (fixed T_i - T_co(mu_i) = 20 MeV)
    ax = axes[0, 1]
    rows_B = res["freezeout_scan"]["CEP_B_107_635"]["rows"]
    muf_B = [r["mu_f"] for r in rows_B]
    ax.plot(muf_B, [r["H_R_full_eq"] for r in rows_B], "C0o-", lw=2.0, label="Model H full / eq")
    ax.plot(muf_B, [r["H_R_nc_eq_nc"] for r in rows_B], "C0s--", lw=1.4, label="Model H non-crit / eq_nc")
    ax.plot(muf_B, [r["A1_R_full_eq"] for r in rows_B], "C3^-", lw=1.8, label="Model A ($\\Gamma_0=1$) full")
    ax.plot(muf_B, [r["A1_R_nc_eq_nc"] for r in rows_B], "C3^--", lw=1.2, alpha=0.8, label="Model A ($\\Gamma_0=1$) non-crit")
    ax.plot(muf_B, [r["A8_R_full_eq"] for r in rows_B], "C1v-.", lw=1.5, label="Model A ($\\Gamma_0=8$) full")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_ylim(0, 1.05)
    ax.set_xlabel(r"$\mu_{B,f}$ [MeV]")
    ax.set_ylabel(r"Acceptance-integrated ratio ($y_{\max}=1$)")
    ax.set_title(r"CEP-B Freeze-Out Scan (fixed $T_i - T_{\rm co}(\mu_i)=20$ MeV)")
    ax.legend(frameon=True, fontsize=7.5, loc="lower left")

    # Bottom-left: Separated critical contribution along CEP-B (Model H vs constant-D0 no-CSD control)
    ax = axes[1, 0]
    rows_B15 = res["freezeout_scan"]["CEP_B_107_635_dTi15"]["rows"]
    muf_B15 = [r["mu_f"] for r in rows_B15]
    ax.plot(muf_B, [r["H_R_crit_eq_crit"] for r in rows_B], "C0o-", lw=2.0,
            label=r"H ($\Delta T_i=20$ MeV)")
    if "H_ctrl_R_crit_eq_crit" in rows_B[0]:
        ax.plot(muf_B, [r["H_ctrl_R_crit_eq_crit"] for r in rows_B], "C0o--", lw=1.4, alpha=0.85,
                label=r"Control $D_{\rm crit}=D_0$ ($\Delta T_i=20$)")
    ax.plot(muf_B15, [r["H_R_crit_eq_crit"] for r in rows_B15], "C2s-", lw=1.8,
            label=r"H ($\Delta T_i=15$ MeV)")
    if "H_ctrl_R_crit_eq_crit" in rows_B15[0]:
        ax.plot(muf_B15, [r["H_ctrl_R_crit_eq_crit"] for r in rows_B15], "C2s--", lw=1.3, alpha=0.85,
                label=r"Control $D_{\rm crit}=D_0$ ($\Delta T_i=15$)")
    if "CEP_B_107_635_tauf2" in res["freezeout_scan"]:
        rows_Bt2 = res["freezeout_scan"]["CEP_B_107_635_tauf2"]["rows"]
        muf_Bt2 = [r["mu_f"] for r in rows_Bt2]
        ax.plot(muf_Bt2, [r["H_R_crit_eq_crit"] for r in rows_Bt2], "C4^-", lw=1.7,
                label=r"H (fixed $\tau_f/\tau_i=2$)")
        if "H_ctrl_R_crit_eq_crit" in rows_Bt2[0]:
            ax.plot(muf_Bt2, [r["H_ctrl_R_crit_eq_crit"] for r in rows_Bt2], "C4^--", lw=1.3, alpha=0.85,
                    label=r"Control $D_{\rm crit}=D_0$ ($\tau_f/\tau_i=2$)")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_ylim(0.30, 1.64)
    ax.set_xlabel(r"$\mu_{B,f}$ [MeV]")
    ax.set_ylabel(r"$I_{\rm crit} / I_{\rm eq,crit}$ ($y_{\max}=1$)")
    ax.set_title(r"CEP-B: Model H vs Constant-$D_0$ Control")
    ax.legend(frameon=True, fontsize=6.6, ncol=2, loc="lower left")

    # Bottom-right: Benchmark against 2204.00639 Fig. 7
    ax = axes[1, 1]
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
        ax.legend(frameon=True, fontsize=7.4)

    fig.tight_layout()
    fig.savefig(os.path.join(_HERE, "fig3_freezeout_modelH_vs_modelA.png"))
    plt.close(fig)

    # ------------------------------------------------------------------
    # Fig 4: Initial-Condition T_i Scan, Transport Sensitivity, and 1+1D Radial Flow
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.5))

    # Col 0: Initial-condition T_i sensitivity (all 3 CEPs, Model H full vs nc)
    ax = axes[0]
    for key, col, mk, lbl in [
        ("CEP_A_90_600",  "C0", "o", "CEP-A"),
        ("CEP_B_107_635", "C2", "s", "CEP-B"),
        ("CEP_C_116_500", "C4", "^", "CEP-C"),
    ]:
        rows = res["initial_condition_scan"][key]["T_i_scan"]
        Tis = [r["T_i"] for r in rows]
        ax.plot(Tis, [r["H_R_full_eq"] for r in rows], color=col, marker=mk, ls="-", lw=2.0, label=f"{lbl} H full/eq")
        ax.plot(Tis, [r["H_R_nc_eq_nc"] for r in rows], color=col, marker=mk, ls="--", lw=1.3, alpha=0.8, label=f"{lbl} H nc/eq_nc")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_ylim(0, 1.05)
    ax.set_xlabel(r"Initial temperature $T_i$ [MeV] at $\tau_i=1$ fm")
    ax.set_ylabel(r"Acceptance-integrated ratio ($y_{\max}=1$)")
    ax.set_title("Initial-Condition $T_i$ Sensitivity (Model H)")
    ax.legend(frameon=True, fontsize=7.0, ncol=2, loc="lower left")

    # Col 1: Transport & orientation sensitivity on CEP-C (full and nc)
    ax = axes[1]
    ts_rows = res["transport_scan"]["CEP_C_116_500"]
    lbls = [r["label"] for r in ts_rows]
    vals_f = [r["R_full_eq_y1"] for r in ts_rows]
    vals_nc = [r["R_nc_eq_nc_y1"] for r in ts_rows]
    cols = ["C0" if r["mode"] == "H" else "C3" for r in ts_rows]
    y = np.arange(len(lbls))
    ax.barh(y - 0.17, vals_f, height=0.34, color=cols, alpha=0.88, label="Full / eq")
    ax.barh(y + 0.17, vals_nc, height=0.34, color="gray", alpha=0.50, label="Non-crit / eq_nc")
    ax.axvline(1.0, color="k", ls="--", lw=1.0)
    ax.set_yticks(y)
    ax.set_yticklabels(lbls, fontsize=7.4)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.08)
    ax.set_xlabel(r"Ratio ($y_{\max}=1$)")
    ax.set_title("CEP-C: Transport Sensitivity (Full vs NC)")
    ax.legend(frameon=True, fontsize=7.5, loc="upper right")

    # Col 2: 1+1D radial flow vs Bjorken 0+1D (full vs nc)
    ax = axes[2]
    rr = res["radial_flow_CEP_C"]
    keys_s = sorted(rr.keys())
    ris = [rr[k]["r_i"] for k in keys_s]
    ax.plot(ris, [rr[k]["H_acc_y1"]["R_full_eq"] for k in keys_s], "C0o-", lw=2.0, label="1+1D H full/eq")
    ax.plot(ris, [rr[k]["H_acc_y1"]["R_nc_eq_nc"] for k in keys_s], "C0o--", lw=1.3, alpha=0.85, label="1+1D H nc/eq_nc")
    ax.plot(ris, [rr[k]["A1_acc_y1"]["R_full_eq"] for k in keys_s], "C3s-", lw=1.9, label="1+1D A1 full/eq")
    ax.plot(ris, [rr[k]["A1_acc_y1"]["R_nc_eq_nc"] for k in keys_s], "C3s--", lw=1.3, alpha=0.85, label="1+1D A1 nc/eq_nc")
    bj_H = res["canonical"]["CEP_C_116_500"]["H_acc_y1"]["R_full_eq"]
    bj_A = res["canonical"]["CEP_C_116_500"]["A1_acc_y1"]["R_full_eq"]
    ax.axhline(bj_H, color="C0", ls=":", lw=1.2, label=f"Bjorken 0+1D H ({bj_H:.3f})")
    ax.axhline(bj_A, color="C3", ls=":", lw=1.2, label=f"Bjorken 0+1D A1 ({bj_A:.3f})")
    ax.set_ylim(0, 1.05)
    ax.set_xlabel(r"Initial streamline radius $r_i$ [fm]")
    ax.set_ylabel(r"Ratio ($y_{\max}=1$)")
    ax.set_title("CEP-C: 1+1D Radial Flow (Full vs NC)")
    ax.legend(frameon=True, fontsize=7.2, loc="best")

    fig.tight_layout()
    fig.savefig(os.path.join(_HERE, "fig4_radial_and_sensitivity.png"))
    plt.close(fig)
    print("Generated 4 revised figures in", _HERE)


if __name__ == "__main__":
    main()
