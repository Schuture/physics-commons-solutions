#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-015700 from JSON data files."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    with open(os.path.join(HERE, "data_analytical_checks.json")) as f:
        d0 = json.load(f)
    with open(os.path.join(HERE, "data_ql_lyapunov.json")) as f:
        d1 = json.load(f)
    with open(os.path.join(HERE, "data_dns_budgets.json")) as f:
        d2 = json.load(f)

    # Figure 1: Exact analytical & QL Lyapunov tests (4 panels)
    fig, axs = plt.subplots(2, 2, figsize=(11, 8.2))

    # (a) Uniform-shear exact Legendre branch conversion |Pm_irrev|/P0 = csch^2(pi*mu)
    ax = axs[0, 0]
    us = d0["uniform_shear_scattering"]
    Ris = np.array([r["Ri"] for r in us])
    pm_irr = np.array([r["abs_Pm_irrev_out"] for r in us])
    csch2 = np.array([r["exact_csch2_pi_mu"] for r in us])
    pm_dr = np.array([r["abs_Pm_end_restframe"] for r in us])
    dr_pr = np.array([r["pred_dressing_1_over_16Ri"] for r in us])
    ax.semilogy(Ris, pm_irr, "o", ms=6, label=r"ODE: $|P_-(+\infty)|/P_+(-\infty)$ (irrev.)")
    ax.semilogy(Ris, csch2, "-", lw=1.5, label=r"Exact: $\mathrm{csch}^2(\pi\sqrt{\mathrm{Ri}-1/4})$")
    ax.semilogy(Ris, pm_dr, "s", ms=5, label=r"ODE: rest-frame $|P_-|/P_+$ (dressing)")
    ax.semilogy(Ris, dr_pr, "--", lw=1.2, label=r"WKB: $(16\,\mathrm{Ri})^{-1}$")
    ax.set_xlabel(r"Richardson number $\mathrm{Ri} = N^2/S^2$")
    ax.set_ylabel(r"$|P_-|/P_+$")
    ax.set_title(r"(a) Uniform shear: exact branch conversion vs dressing")
    ax.legend(fontsize=7.5)
    ax.grid(True, alpha=0.3)

    # (b) QL Lyapunov |Pm|/Pp vs Up_rms/N and scale separation kf/ms
    ax = axs[0, 1]
    sN = d1["sweep_N"]
    upN = np.array([r["Up_rms"] / r["N"] for r in sN])
    pm_sN = np.array([r["abs_Pm_over_Pp"] for r in sN])
    ref_line = 0.5 / 8.0 * upN**2  # sin^2(45 deg) / (8 * Ri_rms)
    ax.loglog(upN, pm_sN, "o-", label=r"QL sweep in $N$ ($k_f/m_s=8.5$, $U/c_x$ varies)")
    ax.loglog(upN, ref_line, "--", color="k", label=r"$\sin^2\theta_f / (8\,\mathrm{Ri}_{\mathrm{rms}})$")
    sB = d1["sweep_dN2"]
    dB = np.array([r["delta_B"] for r in sB if r["delta_B"] > 0])
    pm_dB = np.array([r["abs_Pm_over_Pp"] for r in sB if r["delta_B"] > 0])
    ax.loglog(dB, pm_dB, "s-", label=r"QL sweep in $\delta N^2/N^2$ (at $U'_{\mathrm{rms}}/N=0.0177$)")
    ax.set_xlabel(r"Small parameter ($U'_{\mathrm{rms}}/N$ or $\delta N^2/N^2$)")
    ax.set_ylabel(r"$|P_-|/P_+$")
    ax.set_title(r"(b) Sign-separation breaking in exact QL steady state")
    ax.legend(fontsize=7.5)
    ax.grid(True, alpha=0.3)

    # (c) Exact pseudomomentum-energy efficiency T_{w->U}/eps vs 1 - kf/<k>_D
    ax = axs[1, 0]
    for label, arr, mk in [
        (r"Sweep $N$", d1["sweep_N"], "o"),
        (r"Sweep $k_f/m_s$", d1["sweep_scale_sep"], "s"),
        (r"Sweep $r$ (low drag)", d1["sweep_efficiency"], "^"),
        (r"Critical layer $U_0/c_x$", d1["sweep_critical_layer"], "D"),
        (r"Non-harmonic $U(z)$", d1["sweep_nonharmonic"], "v"),
    ]:
        t_m = [r["T_w2U_over_eps"] for r in arr]
        t_p = [r["pred_T_from_P_cons"] for r in arr]
        ax.plot(t_p, t_m, mk, ms=5.5, alpha=0.85, label=label)
    xx = np.linspace(0, 0.6, 50)
    ax.plot(xx, xx, "k--", lw=1.2, label=r"$T_{w\to U}/\epsilon = 1 - k_f/\langle k\rangle_D$")
    ax.set_xlabel(r"Predicted $1 - k_f/\langle k\rangle_D$")
    ax.set_ylabel(r"Measured $T_{w\to U}/\epsilon$")
    ax.set_title(r"(c) Energy transfer efficiency from $P_+$ conservation")
    ax.legend(fontsize=7.5)
    ax.grid(True, alpha=0.3)

    # (d) Critical-layer sweep & fixed-Ri scale-separation sweep
    ax = axs[1, 1]
    scl = d1["sweep_critical_layer"]
    u_cx = [r["U0_over_cx"] for r in scl]
    tw = [r["T_w2U_over_eps"] for r in scl]
    pm_cl = [r["abs_Pm_over_Pp"] * 1e4 for r in scl]
    ax.plot(u_cx, tw, "o-", color="C0", label=r"$T_{w\to U}/\epsilon$ (left axis)")
    ax.axvline(1.0, color="gray", ls=":", label=r"$U_0 = c_x$ critical-layer onset")
    ax.set_xlabel(r"$U_0 / c_x$ at fixed $U'_{\mathrm{rms}}/N = 0.05$")
    ax.set_ylabel(r"$T_{w\to U}/\epsilon$", color="C0")
    ax2 = ax.twinx()
    ax2.plot(u_cx, pm_cl, "s--", color="C3", label=r"$10^4 |P_-|/P_+$ (right axis)")
    ax2.set_ylabel(r"$10^4 |P_-|/P_+$", color="C3")
    ax2.set_ylim(0, 2.0)
    ax.set_title(r"(d) Critical-layer onset at fixed $\mathrm{Ri}_{\mathrm{rms}}=400$")
    ax.legend(loc="upper left", fontsize=7.5)
    ax.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig_ql_theory.png"), dpi=160)
    plt.close(fig)

    # Figure 2: Full NL vs QL 2D Boussinesq DNS budgets & scaling
    fig, axs = plt.subplots(2, 2, figsize=(11, 8.2))

    # (a) Suite B1: |Pm|/Pp vs Up_rms/N (NL vs QL)
    ax = axs[0, 0]
    b1_nl = [r for r in d2["suite_B1_sweep_N"] if r["params"]["mode"] == "NL"]
    b1_ql = [r for r in d2["suite_B1_sweep_N"] if r["params"]["mode"] == "QL"]
    ax.loglog([r["avg"]["Up_rms_over_N"] for r in b1_nl],
              [r["summary"]["abs_Pm_over_Pp"] for r in b1_nl], "o-", label="NL DNS (with W-W-W)")
    ax.loglog([r["avg"]["Up_rms_over_N"] for r in b1_ql],
              [r["summary"]["abs_Pm_over_Pp"] for r in b1_ql], "s--", label="QL DNS (W-W-S only)")
    x_ref = np.array([min(r["avg"]["Up_rms_over_N"] for r in b1_ql), max(r["avg"]["Up_rms_over_N"] for r in b1_ql)])
    ax.loglog(x_ref, 0.25 * x_ref**2, ":", color="k", label=r"$\propto (U'_{\mathrm{rms}}/N)^2$")
    ax.set_xlabel(r"$U'_{\mathrm{rms}} / N$")
    ax.set_ylabel(r"$|P_-| / P_+$")
    ax.set_title(r"(a) Suite B1 ($k_f=8, m_U=1, \epsilon=1$): NL vs QL")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    # (b) Suite B2: |Pm|/Pp vs Fr_wave (NL vs QL)
    ax = axs[0, 1]
    b2_nl = [r for r in d2["suite_B2_sweep_eps"] if r["params"]["mode"] == "NL"]
    b2_ql = [r for r in d2["suite_B2_sweep_eps"] if r["params"]["mode"] == "QL"]
    ax.loglog([r["avg"]["Fr_wave"] for r in b2_nl],
              [r["summary"]["abs_Pm_over_Pp"] for r in b2_nl], "o-", label="NL DNS (with W-W-W)")
    ax.loglog([r["avg"]["Fr_wave"] for r in b2_ql],
              [r["summary"]["abs_Pm_over_Pp"] for r in b2_ql], "s--", label="QL DNS (W-W-S only)")
    ax.set_xlabel(r"Wave Froude number $\mathrm{Fr}_w = u_w k_w / N$")
    ax.set_ylabel(r"$|P_-| / P_+$")
    ax.set_title(r"(b) Suite B2 ($N=40, k_f=8, m_U=1$): vs $\mathrm{Fr}_w$")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    # (c) Exact P_+ breaking flux magnitudes across key cases (bar chart)
    ax = axs[1, 0]
    pick_names = ["A4_sin_NL", "A5_sin_QL", "B1_N40_NL", "B1_N40_QL", "B2_eps6.0_NL", "B5_spont_noB_NL"]
    all_runs = {r["name"]: r for grp in d2.values() for r in grp}
    picked = [all_runs[n] for n in pick_names if n in all_runs]
    x = np.arange(len(picked))
    w = 0.2
    ax.bar(x - 1.5 * w, [abs(r["summary"]["dPp_WWS_opp_U_norm"]) for r in picked], w, label=r"$|\dot{P}_+^{\mathrm{opp},U}|$")
    ax.bar(x - 0.5 * w, [abs(r["summary"]["dPp_WWS_opp_B_norm"]) for r in picked], w, label=r"$|\dot{P}_+^{\mathrm{opp},B}|$")
    ax.bar(x + 0.5 * w, [abs(r["summary"]["dPp_WWW_mixed_norm"]) for r in picked], w, label=r"$|\dot{P}_+^{\mathrm{WWW,mix}}|$")
    ax.bar(x + 1.5 * w, [abs(r["summary"]["dPp_WWS_same_U_norm"]) for r in picked], w, label=r"$|\dot{P}_+^{\mathrm{same},U}|$ ($P_m$ leak)")
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels([r["name"] for r in picked], rotation=25, ha="right", fontsize=7.5)
    ax.set_ylabel(r"Normalized flux / $(k_f \epsilon / N)$")
    ax.set_ylim(1e-6, 0.8)
    ax.set_title(r"(c) Exact $P_+$ non-conservation flux decomposition")
    ax.legend(fontsize=7, ncol=2, loc="upper right")
    ax.grid(True, alpha=0.3, axis="y")

    # (d) Energy transfer to shear T_{w->U}/eps across NL and QL runs
    ax = axs[1, 1]
    sp_runs = d2["suite_A_spontaneous"] + [all_runs[n] for n in ["B1_N40_NL", "B1_N40_QL", "B7_critlayer_NL", "B7_critlayer_QL"] if n in all_runs]
    x = np.arange(len(sp_runs))
    ax.bar(x - 0.18, [r["summary"]["T_w2U_same_over_eps"] for r in sp_runs], 0.35, label=r"$T_{w\to U}^{\mathrm{same}}/\epsilon$")
    ax.bar(x + 0.18, [r["summary"]["T_w2U_opp_over_eps"] for r in sp_runs], 0.35, label=r"$T_{w\to U}^{\mathrm{opp}}/\epsilon$")
    ax.axhline(0.0, color="k", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([r["name"] for r in sp_runs], rotation=30, ha="right", fontsize=7.5)
    ax.set_ylabel(r"Energy transfer to shear / $\epsilon$")
    ax.set_title(r"(d) Same-sign vs opposite-sign energy transfer to shear")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3, axis="y")

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig_dns_budgets.png"), dpi=160)
    plt.close(fig)

    # Figure 3: Convergence tables (C0 deterministic, C1 B7 critical layer, C2 A4 spontaneous, + QL M)
    with open(os.path.join(HERE, "data_convergence.json")) as f:
        d3 = json.load(f)
    fig, axs = plt.subplots(2, 2, figsize=(10.5, 7.6))

    # (a) C0 deterministic spatial convergence
    ax = axs[0, 0]
    det = [r for r in d3["deterministic"] if r["dt"] == 0.0025]
    ns = [r["Nx"] for r in det]
    pm_ref = det[-1]["abs_Pm_over_Pp"]
    eu_ref = det[-1]["E_U"]
    ax.semilogy(ns[:-1], [abs(r["E_U"] - eu_ref) / eu_ref for r in det[:-1]], "o-", label=r"$|\Delta E_U|/E_U^{\mathrm{192}}$")
    ax.semilogy(ns[:-1], [abs(r["abs_Pm_over_Pp"] - pm_ref) / pm_ref for r in det[:-1]], "s-", label=r"$|\Delta(|P_-|/P_+)|/(|P_-|/P_+)^{\mathrm{192}}$")
    ax.set_xlabel(r"Grid size $N_x = N_z$")
    ax.set_ylabel(r"Relative difference vs $192^2$")
    ax.set_title(r"(a) C0 deterministic spatial convergence ($\Delta t=0.0025$)")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    # (b) C0 deterministic temporal convergence
    ax = axs[0, 1]
    det_t = sorted([r for r in d3["deterministic"] if r["Nx"] == 96], key=lambda x: x["dt"])
    dts = np.array([r["dt"] for r in det_t[1:]])
    eu_tref = det_t[0]["E_U"]
    errs = np.array([abs(r["E_U"] - eu_tref) / eu_tref for r in det_t[1:]])
    ax.loglog(dts, errs, "o-", label=r"$|\Delta E_U|/E_U^{\mathrm{min}\,\Delta t}$")
    ax.loglog(dts, errs[0] * (dts / dts[0])**4, "--", color="k", label=r"$\propto \Delta t^4$")
    ax.set_xlabel(r"Time step $\Delta t$")
    ax.set_ylabel(r"Relative difference vs $\Delta t=0.00125$")
    ax.set_title(r"(b) C0 deterministic temporal convergence ($96^2$)")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    # (c) C1 scale-separated critical-layer VSHF (B7)
    ax = axs[1, 0]
    c1 = [r for r in d3["B7_critlayer"] if r["params"]["dt"] == 0.0025]
    n1 = [r["params"]["Nx"] for r in c1]
    ax.plot(n1, [r["summary"]["T_w2U_over_eps"] for r in c1], "o-", label=r"$T_U/\epsilon$ (left)")
    ax.set_xlabel(r"Grid size $N_x = N_z$")
    ax.set_ylabel(r"$T_U/\epsilon$", color="C0")
    ax2 = ax.twinx()
    ax2.plot(n1, [r["summary"]["abs_Pm_over_Pp"] * 1e3 for r in c1], "s--", color="C3", label=r"$10^3|P_-|/P_+$ (right)")
    ax2.set_ylabel(r"$10^3 |P_-|/P_+$", color="C3")
    ax2.set_ylim(0, 6)
    ax.set_title(r"(c) C1 critical-layer NL DNS (B7, $\Delta t=0.0025$)")
    ax.grid(True, alpha=0.3)

    # (d) C2 spontaneous VSHF (A4)
    ax = axs[1, 1]
    c2 = [r for r in d3["A4_spontaneous"] if r["params"]["dt"] == 0.0025]
    n2 = [r["params"]["Nx"] for r in c2]
    ax.plot(n2, [r["summary"]["T_w2U_over_eps"] for r in c2], "o-", label=r"$T_U/\epsilon$ (left)")
    ax.set_xlabel(r"Grid size $N_x = N_z$")
    ax.set_ylabel(r"$T_U/\epsilon$", color="C0")
    ax2 = ax.twinx()
    ax2.plot(n2, [r["summary"]["abs_Pm_over_Pp"] for r in c2], "s--", color="C3", label=r"$|P_-|/P_+$ (right)")
    ax2.set_ylabel(r"$|P_-|/P_+$", color="C3")
    ax2.set_ylim(0, 0.2)
    ax.set_title(r"(d) C2 spontaneous NL DNS (A4, $\Delta t=0.0025$)")
    ax.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig_convergence.png"), dpi=160)
    plt.close(fig)
    print("Saved fig_ql_theory.png, fig_dns_budgets.png, fig_convergence.png")


if __name__ == "__main__":
    main()
