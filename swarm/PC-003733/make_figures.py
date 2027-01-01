"""Generate compact summary figures for PC-003733 from ft_qhc21t_eos.h5, cold_eos_comparison.csv, and full_results.json."""
import json, os
import numpy as np
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

WORKDIR = os.path.dirname(os.path.abspath(__file__))
N0 = 0.16


def main():
    with open(os.path.join(WORKDIR, "full_results.json")) as f:
        res = json.load(f)
    cold = np.genfromtxt(os.path.join(WORKDIR, "cold_eos_comparison.csv"), delimiter=",", names=True)

    # --- Figure 1 (2x2): Cold recovery, LSE quark weight w_Q, Gamma_th cross vs pure-Q, and gap melting ---
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6), dpi=140)

    ax = axes[0, 0]
    ax.plot(cold["nB_n0"], cold["P_ref_QHC21TB"], "k-", lw=2.2, label="CompOSE QHC21T_B")
    ax.plot(cold["nB_n0"], cold["P_quintic_rec"], "r--", lw=1.4, label="Quintic T=0 rec. (1.5,3.5)$n_0$")
    ax.plot(cold["nB_n0"], cold["P_FT_QHC21TB_LSE"], "b-.", lw=1.5, label="FT-QHC21T-B (LSE)")
    ax.plot(cold["nB_n0"], cold["P_FT_QHC21TRG_LSE"], "g:", lw=1.8, label="FT-QHC21T-RG (LSE)")
    ax.axvspan(1.5, 3.5, color="0.91", zorder=0, label="QHC21 [1.5,3.5]$n_0$")
    ax.set_xlabel(r"$n_B / n_0$")
    ax.set_ylabel(r"$P$ [MeV fm$^{-3}$]")
    ax.set_yscale("log")
    ax.set_xlim(0.4, 7.5)
    ax.set_ylim(0.3, 1200)
    ax.set_title(r"(a) Cold $\beta$-eq recovery & LSE EOS")
    ax.legend(fontsize=7.6, loc="lower right")
    ax.grid(alpha=0.3)

    with h5py.File(os.path.join(WORKDIR, "ft_qhc21t_eos.h5"), "r") as hf:
        nB = hf["nB"][:]
        T = hf["T"][:]
        Ye = hf["Ye"][:]
        iT50 = int(np.argmin(np.abs(T - 50.0)))
        iY10 = int(np.argmin(np.abs(Ye - 0.10)))
        iY35 = int(np.argmin(np.abs(Ye - 0.35)))

        ax = axes[0, 1]
        for grp, lbl, col in [
            ("FT_QHC21T_B",   "FT-QHC21T-B (sharp)", "#1f77b4"),
            ("FT_QHC21T_RG",  "FT-QHC21T-RG (rg_min)", "#d62728"),
            ("FT_QHC21T_RG0", "FT-QHC21T-RG0 (H=0)", "#2ca02c"),
        ]:
            wQ = hf[grp]["w_Q"][:]
            ax.plot(nB / N0, wQ[0, :, iY10], "-", color=col, lw=1.9, label=f"{lbl}, $T=0$")
            ax.plot(nB / N0, wQ[iT50, :, iY10], "--", color=col, lw=1.3, alpha=0.85, label=f"{lbl}, $T=50$")
        ax.axhline(0.5, color="0.45", ls=":", lw=0.9)
        ax.axvspan(1.5, 3.5, color="0.91", zorder=0)
        ax.set_xlabel(r"$n_B / n_0$")
        ax.set_ylabel(r"LSE quark weight $w_Q$")
        ax.set_xlim(0.5, 7.5)
        ax.set_ylim(-0.03, 1.05)
        ax.set_title(r"(b) LSE quark weight $w_Q(n_B)$ at $Y_e=0.10$")
        ax.legend(fontsize=7.0, loc="best", ncol=2)
        ax.grid(alpha=0.3)

        ax = axes[1, 0]
        for grp, lbl, ls, col in [
            ("FT_QHC21T_B",   "B (sharp)", "-",  "#1f77b4"),
            ("FT_QHC21T_RG",  "RG (CFL/2SC)", "-", "#d62728"),
            ("FT_QHC21T_RG0", "RG0 (H=0)", "--", "#2ca02c"),
        ]:
            P = hf[grp]["P"][:]; e = hf[grp]["eps"][:]
            g10 = 1.0 + (P[iT50, :, iY10] - P[0, :, iY10]) / np.maximum(e[iT50, :, iY10] - e[0, :, iY10], 1e-6)
            ax.plot(nB / N0, g10, ls=ls, color=col, lw=1.8, label=f"{lbl}, $Y_e=0.10$")
            if grp == "FT_QHC21T_RG":
                g35 = 1.0 + (P[iT50, :, iY35] - P[0, :, iY35]) / np.maximum(e[iT50, :, iY35] - e[0, :, iY35], 1e-6)
                ax.plot(nB / N0, g35, ls=":", color=col, lw=1.8, label=r"RG, $Y_e=0.35$")
        # Overlay pure-P_Q(RG) and pure-P_Q(RG0) markers from decomposition
        if "decomposition_wQ_purePQ" in res:
            ns_d = [1.5, 2.5, 3.5, 5.0, 6.74]
            for mkey, col, mk, ml in [("FT-QHC21T-RG", "#d62728", "o", "Pure $P_Q$ (RG)"),
                                      ("FT-QHC21T-RG0", "#2ca02c", "s", "Pure $P_Q$ (RG0)")]:
                ys = [res["decomposition_wQ_purePQ"][mkey]["Ye0.10"][f"{nm:.2f}n0"]["T50"]["Gth_pureQ_sm"] for nm in ns_d]
                ax.plot(ns_d, ys, mk, color=col, ms=5.5, mfc="none", mew=1.5, label=ml)
        for gc in [1.5, 1.75, 2.0]:
            ax.axhline(gc, color="0.55", ls="-.", lw=0.8)
        ax.axvspan(1.5, 3.5, color="0.91", zorder=0)
        ax.set_xlabel(r"$n_B / n_0$")
        ax.set_ylabel(r"$\Gamma_{\rm th} = 1 + P_{\rm th}/\varepsilon_{\rm th}$")
        ax.set_xlim(0.5, 7.5)
        ax.set_ylim(0.0, 2.5)
        ax.set_title(r"(c) $\Gamma_{\rm th}(n_B)$ at $T=50$ MeV: $P_{\rm cross}$ vs pure $P_Q$")
        ax.legend(fontsize=6.9, loc="best", ncol=2)
        ax.grid(alpha=0.3)

    ax = axes[1, 1]
    m5 = res["micro_gap_melting"]["5.0n0"]
    for yk, col, lbl in [("YQ0.02", "#1f77b4", "$Y_Q=0.02$"), ("YQ0.40", "#d62728", "$Y_Q=0.40$")]:
        Ts = [r["T"] for r in m5[yk]]
        D1 = [r["D"][0] for r in m5[yk]]
        D3 = [r["D"][2] for r in m5[yk]]
        ax.plot(Ts, D3, "-", color=col, lw=1.8, label=rf"$\Delta_3$ ({lbl})")
        ax.plot(Ts, D1, "--", color=col, lw=1.4, label=rf"$\Delta_1$ ({lbl})")
    ax.set_xlabel(r"$T$ [MeV]")
    ax.set_ylabel(r"Diquark gap $\Delta_i$ [MeV]")
    ax.set_title(r"(d) Gap melting at $5.0\,n_0$ (RG)")
    ax.legend(fontsize=7.6, loc="best")
    ax.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(WORKDIR, "fig1_eos_gamma_th.png"), dpi=140)
    plt.close(fig)

    # --- Figure 2 (2x2): Hot/isentropic TOV Mmax, Mbmax, R1.6, and exact GR Delta Mmax/Mbmax vs const Gamma_th ---
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.4), dpi=140)
    rg_i = res["isentropic_TOV"]["FT-QHC21T-RG"]
    svals = [0, 1, 2, 3, 4]
    M_gen = [rg_i["beta_eq"][f"s{s}"]["Mmax"] for s in svals]
    Mb_gen = [rg_i["beta_eq"][f"s{s}"]["Mbmax"] for s in svals]
    R_gen = [rg_i["beta_eq"][f"s{s}"]["R16"] for s in svals]
    s_tr = [0, 2, 4]
    M_y35 = [rg_i["YL_0.35"][f"s{s}"]["Mmax"] for s in s_tr]
    M_y40 = [rg_i["YL_0.40"][f"s{s}"]["Mmax"] for s in s_tr]
    Mb_y35 = [rg_i["YL_0.35"][f"s{s}"]["Mbmax"] for s in s_tr]
    Mb_y40 = [rg_i["YL_0.40"][f"s{s}"]["Mbmax"] for s in s_tr]
    R_y35 = [rg_i["YL_0.35"][f"s{s}"]["R16"] for s in s_tr]
    R_y40 = [rg_i["YL_0.40"][f"s{s}"]["R16"] for s in s_tr]

    ax = axes[0, 0]
    ax.plot(svals, M_gen, "ko-", lw=2.0, label=r"Genuine $\beta$-eq")
    ax.plot(s_tr, M_y35, "s--", color="#9467bd", lw=1.4, label=r"Trapped $Y_L=0.35$")
    ax.plot(s_tr, M_y40, "^--", color="#8c564b", lw=1.4, label=r"Trapped $Y_L=0.40$")
    for gk, col in [("G1.50", "#1f77b4"), ("G1.75", "#2ca02c"), ("G2.00", "#d62728")]:
        sc = [2, 3, 4]
        Mc = [rg_i["const_Gamma_th_cmp"][f"s{s}"][gk]["Mmax"] for s in sc]
        ax.plot(sc, Mc, "o:", color=col, lw=1.5, label=rf"Cold+$\Gamma_{{\rm th}}={gk[1:]}$ (@1.5$n_0$)")
    ax.set_xlabel(r"$s/n_B$ [$k_B$]")
    ax.set_ylabel(r"$M_{\max}$ [$M_\odot$]")
    ax.set_title(r"(a) Gravitational $M_{\max}(s/n_B)$ (FT-QHC21T-RG)")
    ax.legend(fontsize=7.2, loc="best")
    ax.grid(alpha=0.3)

    ax = axes[0, 1]
    ax.plot(svals, Mb_gen, "ko-", lw=2.0, label=r"Genuine $\beta$-eq")
    ax.plot(s_tr, Mb_y35, "s--", color="#9467bd", lw=1.4, label=r"Trapped $Y_L=0.35$")
    ax.plot(s_tr, Mb_y40, "^--", color="#8c564b", lw=1.4, label=r"Trapped $Y_L=0.40$")
    for gk, col in [("G1.50", "#1f77b4"), ("G1.75", "#2ca02c"), ("G2.00", "#d62728")]:
        sc = [2, 3, 4]
        Mbc = [rg_i["const_Gamma_th_cmp"][f"s{s}"][gk]["Mbmax"] for s in sc]
        ax.plot(sc, Mbc, "o:", color=col, lw=1.5, label=rf"Cold+$\Gamma_{{\rm th}}={gk[1:]}$ (@1.5$n_0$)")
    ax.axhline(Mb_gen[0], color="0.5", ls="-.", lw=0.9, label=r"Cold $M_{b,\max}(s=0)$")
    ax.set_xlabel(r"$s/n_B$ [$k_B$]")
    ax.set_ylabel(r"$M_{b,\max}$ [$M_\odot$]")
    ax.set_title(r"(b) Baryonic $M_{b,\max}(s/n_B)$ (FT-QHC21T-RG)")
    ax.legend(fontsize=7.0, loc="best")
    ax.grid(alpha=0.3)

    ax = axes[1, 0]
    ax.plot(svals, R_gen, "ko-", lw=2.0, label=r"Genuine $\beta$-eq")
    ax.plot(s_tr, R_y35, "s--", color="#9467bd", lw=1.4, label=r"Trapped $Y_L=0.35$")
    ax.plot(s_tr, R_y40, "^--", color="#8c564b", lw=1.4, label=r"Trapped $Y_L=0.40$")
    for gk, col in [("G1.50", "#1f77b4"), ("G1.75", "#2ca02c"), ("G2.00", "#d62728")]:
        sc = [2, 3]
        Rc = [rg_i["const_Gamma_th_cmp"][f"s{s}"][gk]["R16"] for s in sc]
        ax.plot(sc, Rc, "o:", color=col, lw=1.5, label=rf"Cold+$\Gamma_{{\rm th}}={gk[1:]}$ (@1.5$n_0$)")
    ax.set_xlabel(r"$s/n_B$ [$k_B$]")
    ax.set_ylabel(r"$R_{1.6}$ [km]")
    ax.set_title(r"(c) Thermal envelope expansion $R_{1.6}(s/n_B)$ (FT-QHC21T-RG)")
    ax.legend(fontsize=7.2, loc="best")
    ax.grid(alpha=0.3)

    ax = axes[1, 1]
    gkeys = ["G1.50", "G1.75", "G1.80", "G2.00"]
    gvals = [float(g[1:]) for g in gkeys]
    for s, col, mk in [(2, "#1f77b4", "o"), (3, "#d62728", "s")]:
        dM_15 = [rg_i["const_Gamma_th_cmp"][f"s{s}"][g]["dMmax"] for g in gkeys]
        dMb_15 = [rg_i["const_Gamma_th_cmp"][f"s{s}"][g]["dMbmax"] for g in gkeys]
        ax.plot(gvals, dM_15, f"{mk}-", color=col, lw=1.8, label=rf"$\Delta M_{{\max}}$, $s={s}$ (@1.5$n_0$)")
        ax.plot(gvals, dMb_15, f"{mk}--", color=col, lw=1.3, alpha=0.85, label=rf"$\Delta M_{{b,\max}}$, $s={s}$ (@1.5$n_0$)")
        if "const_Gamma_th_cmp_n3" in rg_i:
            dM_30 = [rg_i["const_Gamma_th_cmp_n3"][f"s{s}"][g]["dMmax"] for g in gkeys]
            ax.plot(gvals, dM_30, f"{mk}:", color=col, lw=1.4, alpha=0.9, label=rf"$\Delta M_{{\max}}$, $s={s}$ (@3.0$n_0$)")
    ax.axhline(0.0, color="k", lw=0.8)
    ax.set_xlabel(r"Constant $\Gamma_{\rm th}$")
    ax.set_ylabel(r"$\Delta M$ [$M_\odot$] (genuine $-$ const $\Gamma_{\rm th}$)")
    ax.set_title(r"(d) Exact hot-TOV mass shifts vs constant $\Gamma_{\rm th}$")
    ax.legend(fontsize=6.9, loc="lower left", ncol=1)
    ax.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(WORKDIR, "fig2_hot_tov_merger.png"), dpi=140)
    plt.close(fig)
    print("Wrote fig1_eos_gamma_th.png and fig2_hot_tov_merger.png")


if __name__ == "__main__":
    main()
