#!/usr/bin/env python3
"""Generate 4 publication-quality figures for PC-013896."""
import json
import math
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
import running_and_matching as rm
import match_and_analyze as ma


def main():
    out_dir = Path(__file__).resolve().parent
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(exist_ok=True)
    root = out_dir.parents[1]

    summary = json.loads((out_dir / "matching_summary.json").read_text())
    G0 = summary["universal_fits"]["pade_p2_fixed_MT"]["G0"]
    lat_runs = summary["lattice_runs"]
    comb_pts = summary["combined_curve_points"]

    T_log, v_log, e_log = ma.load_anc(root / ".tmp/triage/anc/sphaleron_rate_2p1QCD_vs_T_ans_log.dat")
    T_pow, v_pow, e_pow = ma.load_anc(root / ".tmp/triage/anc/sphaleron_rate_2p1QCD_vs_T_ans_pow.dat")

    Ts = np.geomspace(0.45, 100.0, 90)
    def eval_curves(model, mu_mult):
        eft, mt = [], []
        for T in Ts:
            r = rm.compute_row(float(T), mu_mult, model, "NLL_sc", 1)
            eft.append((r["alpha_s"] ** 4) * float(ma.f_pade_p2(r["sigma_over_Ncg2T"], G0)))
            mt.append(r["Gamma_sph_MT_over_T4"])
        return np.array(eft), np.array(mt)

    e0_c, m0_c = eval_curves("Nf0", 2.0)
    e0_lo, _ = eval_curves("Nf0", 4.0)
    e0_hi, _ = eval_curves("Nf0", 1.0)
    e3_c, m3_c = eval_curves("Nf2p1", 2.0)
    e3_lo, _ = eval_curves("Nf2p1", 4.0)
    e3_hi, _ = eval_curves("Nf2p1", 1.0)
    es_c, ms_c = eval_curves("SM", 2.0)
    es_lo, _ = eval_curves("SM", 4.0)
    es_hi, _ = eval_curves("SM", 1.0)

    plt.rcParams.update({"font.size": 10.2, "axes.linewidth": 1.0})

    # ---------------- Figure 1: Main Matching Plot ----------------
    fig, ax = plt.subplots(figsize=(7.9, 5.4))
    m_anc = T_log >= 0.20
    ax.fill_between(T_log[m_anc], np.maximum(1e-6, v_log[m_anc] - e_log[m_anc]), v_log[m_anc] + e_log[m_anc],
                    color="#1f77b4", alpha=0.16, label=r"2308.01287 ans_log ($C=5$)")
    ax.plot(T_log[m_anc], v_log[m_anc], color="#1f77b4", lw=1.3, ls="--")
    ax.fill_between(T_pow[m_anc], np.maximum(1e-6, v_pow[m_anc] - e_pow[m_anc]), v_pow[m_anc] + e_pow[m_anc],
                    color="#9467bd", alpha=0.16, label=r"2308.01287 ans_pow ($b=2.19$)")
    ax.plot(T_pow[m_anc], v_pow[m_anc], color="#9467bd", lw=1.3, ls=":")

    # Bridge EFT bands [4piT, piT]
    ax.fill_between(Ts, e0_lo, e0_hi, color="#7f7f7f", alpha=0.16, label=r"Bödeker EFT $N_f=0$ ($\mu\in[\pi T,4\pi T]$)")
    ax.plot(Ts, e0_c, color="#555555", lw=1.7)
    ax.fill_between(Ts, e3_lo, e3_hi, color="#d62728", alpha=0.15, label=r"Bödeker EFT $N_f=2+1$ ($\mu\in[\pi T,4\pi T]$)")
    ax.plot(Ts, e3_c, color="#d62728", lw=2.0)
    ax.fill_between(Ts, es_lo, es_hi, color="#2ca02c", alpha=0.13, label=r"Bödeker EFT SM $2+1+1(+b+t)$")
    ax.plot(Ts, es_c, color="#2ca02c", lw=1.9, ls="-.")

    # Overdamped MT-NLL asymptote for Nf=2+1 (showing huge inertial overestimate at GeV!)
    ax.plot(Ts, m3_c, color="#d62728", lw=1.2, ls="--", alpha=0.75, label=r"Overdamped MT-NLL $N_f=2+1$ ($\mu=2\pi T$)")
    ax.plot(Ts, m0_c, color="#555555", lw=1.1, ls="--", alpha=0.65, label=r"Overdamped MT-NLL $N_f=0$ ($\mu=2\pi T$)")

    t23, v23, e23 = zip(*ma.DATA_2308)
    ax.errorbar(t23, v23, yerr=e23, fmt="D", color="#0d3b66", ms=6, capsize=3, zorder=6,
                label=r"4D lattice $N_f=2+1$ (2308.01287)")
    t22, v22, e22 = zip(*ma.DATA_2210)
    ax.errorbar(t22, v22, yerr=e22, fmt="^", color="#222222", ms=5.5, capsize=3, zorder=5,
                label=r"4D lattice $N_f=0$ (2210.05507)")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.20, 100.0)
    ax.set_ylim(3e-5, 2.0)
    ax.set_xlabel(r"Temperature $T$ [GeV]")
    ax.set_ylabel(r"$\Gamma_S(T) / T^4$")
    ax.set_title(r"Strong sphaleron rate: 4D lattice QCD vs. $N_f$-corrected Bödeker EFT")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(fontsize=7.3, loc="upper right", ncol=1, framealpha=0.92)
    fig.tight_layout()
    fig.savefig(fig_dir / "fig1_rate_matching.png", dpi=180)
    plt.close(fig)

    # ---------------- Figure 2: Exact N_f Correction Factor & m_D(T) ----------------
    Ts2 = np.geomspace(0.5, 1e12, 160)
    r21_eft, rsm_eft, r21_mt, rsm_mt, rfg_sm, rfg_21 = [], [], [], [], [], []
    rsm_eft_lo, rsm_eft_hi = [], []
    mD_lo_sm, mD_nlo_sm, mD_lo_0, nf_eff_sm, sig_0, sig_3, sig_s = [], [], [], [], [], [], []
    for T in Ts2:
        T = float(T)
        r0 = rm.compute_row(T, 2.0, "Nf0", "NLL_sc", 1)
        r0_1, r0_4 = rm.compute_row(T, 1.0, "Nf0", "NLL_sc", 1), rm.compute_row(T, 4.0, "Nf0", "NLL_sc", 1)
        r3 = rm.compute_row(T, 2.0, "Nf2p1", "NLL_sc", 1)
        rs = rm.compute_row(T, 2.0, "SM", "NLL_sc", 1)
        rs_1, rs_4 = rm.compute_row(T, 1.0, "SM", "NLL_sc", 1), rm.compute_row(T, 4.0, "SM", "NLL_sc", 1)
        g0 = r0["alpha_s"] ** 4 * float(ma.f_pade_p2(r0["sigma_over_Ncg2T"], G0))
        g0_1 = r0_1["alpha_s"] ** 4 * float(ma.f_pade_p2(r0_1["sigma_over_Ncg2T"], G0))
        g0_4 = r0_4["alpha_s"] ** 4 * float(ma.f_pade_p2(r0_4["sigma_over_Ncg2T"], G0))
        g3 = r3["alpha_s"] ** 4 * float(ma.f_pade_p2(r3["sigma_over_Ncg2T"], G0))
        gs = rs["alpha_s"] ** 4 * float(ma.f_pade_p2(rs["sigma_over_Ncg2T"], G0))
        gs_1 = rs_1["alpha_s"] ** 4 * float(ma.f_pade_p2(rs_1["sigma_over_Ncg2T"], G0))
        gs_4 = rs_4["alpha_s"] ** 4 * float(ma.f_pade_p2(rs_4["sigma_over_Ncg2T"], G0))
        r21_eft.append(g3 / g0)
        rsm_eft.append(gs / g0)
        rsm_eft_lo.append(min(gs_1 / g0_1, gs_4 / g0_4))
        rsm_eft_hi.append(max(gs_1 / g0_1, gs_4 / g0_4))
        r21_mt.append(r3["Gamma_sph_MT_over_T4"] / r0["Gamma_sph_MT_over_T4"])
        rsm_mt.append(rs["Gamma_sph_MT_over_T4"] / r0["Gamma_sph_MT_over_T4"])

        g2s = rs["g2"]
        m0s = math.sqrt(g2s)
        _, _, _, el0 = rm.solve_gamma_and_sigma(T, g2s, m0s, "NLL_sc")
        rfg_sm.append((m0s**2 / rs["mD_LO_over_T"]**2) * (rs["eff_log"] / el0))
        g23 = r3["g2"]
        m03 = math.sqrt(g23)
        _, _, _, el03 = rm.solve_gamma_and_sigma(T, g23, m03, "NLL_sc")
        rfg_21.append((m03**2 / r3["mD_LO_over_T"]**2) * (r3["eff_log"] / el03))

        mD_lo_sm.append(rs["mD_LO_over_T"])
        mD_nlo_sm.append(rs["mD_NLO_over_T"])
        mD_lo_0.append(r0["mD_LO_over_T"])
        nf_eff_sm.append(rs["nf_eff_LO"])
        sig_0.append(r0["sigma_over_Ncg2T"])
        sig_3.append(r3["sigma_over_Ncg2T"])
        sig_s.append(rs["sigma_over_Ncg2T"])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4))
    ax1.fill_between(Ts2, rsm_eft_lo, rsm_eft_hi, color="#2ca02c", alpha=0.14)
    ax1.plot(Ts2, rsm_eft, color="#2ca02c", lw=2.1, label=r"EFT bridge SM / $N_f=0$ (phys. $T$)")
    ax1.plot(Ts2, r21_eft, color="#d62728", lw=2.0, label=r"EFT bridge $N_f=2+1$ / $N_f=0$ (phys. $T$)")
    ax1.plot(Ts2, rsm_mt, color="#2ca02c", lw=1.3, ls=":", label=r"MT-NLL SM / $N_f=0$")
    ax1.plot(Ts2, r21_mt, color="#d62728", lw=1.3, ls=":", label=r"MT-NLL $N_f=2+1$ / $N_f=0$")
    ax1.plot(Ts2, rfg_21, color="#d62728", lw=1.5, ls="--", label=r"Fixed $g$: $N_f=2+1 / 0$ ($m_D^2+\log$)")
    ax1.plot(Ts2, rfg_sm, color="#2ca02c", lw=1.5, ls="--", label=r"Fixed $g$: SM / $0$ ($m_D^2+\log$)")
    ax1.axhline(1.0, color="k", lw=0.8, ls=":")
    ax1.set_xscale("log")
    ax1.set_xlabel(r"Temperature $T$ [GeV]")
    ax1.set_ylabel(r"$\Gamma_S^{(N_f)} / \Gamma_S^{(0)}$")
    ax1.set_title(r"Physical $N_f$ correction factor vs. $N_f=0$ (2604.07256)")
    ax1.set_ylim(0.3, 6.2)
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(fontsize=7.3, loc="center right")

    ax2.plot(Ts2, mD_lo_sm, color="#2ca02c", lw=2.0, label=r"$m_D^{\rm LO}/T$ (SM, massive $s,c,b,t$)")
    ax2.plot(Ts2, mD_nlo_sm, color="#2ca02c", ls="--", lw=1.6, label=r"$m_E^{\rm 2\text{-}loop}/T$ (SM, 1911.09123)")
    ax2.plot(Ts2, mD_lo_0, color="#555555", lw=1.8, ls=":", label=r"$m_D^{\rm LO}/T$ ($N_f=0$)")
    ax2.set_xscale("log")
    ax2.set_xlabel(r"Temperature $T$ [GeV]")
    ax2.set_ylabel(r"$m_D / T$")
    ax2.set_title(r"Debye mass & smooth quark thresholds ($\mu=2\pi T$)")
    ax2.grid(True, which="both", alpha=0.25)
    ax2_r = ax2.twinx()
    ax2_r.plot(Ts2, nf_eff_sm, color="#1f77b4", lw=1.5, ls="-.", label=r"$N_f^{\rm eff}(T)$ (right)")
    ax2_r.set_ylabel(r"$N_f^{\rm eff}(T)$", color="#1f77b4")
    ax2.set_ylim(0.35, 2.65)
    ax2_r.set_ylim(2.5, 6.9)
    l1, lb1 = ax2.get_legend_handles_labels()
    l2, lb2 = ax2_r.get_legend_handles_labels()
    ax2.legend(l1 + l2, lb1 + lb2, fontsize=7.2, loc="lower left", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(fig_dir / "fig2_nf_correction_and_mD.png", dpi=180)
    plt.close(fig)

    # ---------------- Figure 3: Universal Bodeker-EFT Curve & sigma_tilde(T) ----------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5))
    st_grid = np.geomspace(0.025, 10.0, 200)
    ax1.plot(st_grid, ma.KAPPA_OVD_MT / st_grid, color="k", ls="--", lw=1.5,
             label=r"Overdamped MT: $4.889/\tilde{\sigma}$")
    ax1.plot(st_grid, ma.f_pade_p2(st_grid, G0), color="#d62728", lw=2.1,
             label=rf"Fit ($p=2$): $(G_0^{{-2}}+(\tilde\sigma/4.889)^2)^{{-1/2}}$, $G_0={G0:.2f}$")

    # Scatter by lattice spacing aN to visually display exact O(a) collapse!
    for aN_tgt, col, mk, lbl in [(1.0, "#1f77b4", "s", r"$a N_c g^2 T = 1.00$ ($N_s=18$)"),
                                  (1.5, "#d62728", "o", r"$a N_c g^2 T = 1.50$ ($N_s=12,16$)"),
                                  (2.0, "#2ca02c", "^", r"$a N_c g^2 T = 2.00$ ($N_s=9$)")]:
        pts = [r for r in lat_runs if r["mode"] == "bodeker" and abs(r["a_Ncg2T"] - aN_tgt) < 0.08
               and r["L_Ncg2T"] >= 15.9 and not r["file"].startswith("conv_")]
        if pts:
            ax1.errorbar([r["sigma_tilde"] for r in pts], [r["gamma_oa"] for r in pts],
                         yerr=[r["gamma_oa_err"] for r in pts], fmt=mk, color=col, ms=5.5,
                         capsize=2.5, alpha=0.9, label=lbl)
    # Also mark sigma_tilde=0 Hamiltonian point
    ham10 = [r for r in lat_runs if r["file"] == "mt_ham_a1.0_N18.log"]
    if ham10:
        ax1.errorbar([0.032], [ham10[0]["gamma_oa"]], yerr=[ham10[0]["gamma_oa_err"]],
                     fmt="D", color="#ff7f0e", ms=6, capsize=3, label=r"Ham. $\tilde\sigma=0$ ($aN=1.0$)")
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(0.025, 8.0)
    ax1.set_ylim(0.5, 45.0)
    ax1.set_xlabel(r"$\tilde{\sigma} = \sigma_c / (N_c g^2 T)$")
    ax1.set_ylabel(r"$F(\tilde{\sigma}) = \Gamma_S / (\alpha_s^4 T^4)$ [$\mathcal{O}(a)$-corr.]")
    ax1.set_title(r"Universal 3D+t SU(3) Bödeker-EFT curve")
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(fontsize=7.4, loc="upper right")

    ax2.plot(Ts2, sig_0, color="#555555", lw=1.8, ls=":", label=r"$N_f=0$")
    ax2.plot(Ts2, sig_3, color="#d62728", lw=1.8, label=r"$N_f=2+1$")
    ax2.plot(Ts2, sig_s, color="#2ca02c", lw=2.0, label=r"SM ($2+1+1+b+t$)")
    sig_star = summary["universal_fits"]["pade_p2_fixed_MT"]["sigma_star"]
    ax2.axhline(sig_star, color="#d62728", ls="--", lw=1.2,
                label=rf"Turnover $\tilde\sigma_* = 4.889/G_0 = {sig_star:.2f}$")
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlabel(r"Temperature $T$ [GeV]")
    ax2.set_ylabel(r"$\tilde{\sigma} = \sigma_c / (N_c g^2 T)$")
    ax2.set_title(r"Overdamping parameter $\tilde{\sigma}(T)$ ($\mu=2\pi T$)")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(fontsize=8.0, loc="lower right")
    fig.tight_layout()
    fig.savefig(fig_dir / "fig3_universal_bodeker_curve.png", dpi=180)
    plt.close(fig)

    # ---------------- Figure 4: Continuum / Volume / dt Convergence Checks ----------------
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(12.2, 3.8))
    # Panel 1: a-continuum at sigma_tilde=0.30 (bare vs O(a)-corrected!)
    a_pts = []
    for fn, aN_val in [("bod_a2.0_N9_sa0.60.log", 2.0), ("bod_a1.5_N12_sa0.45.log", 1.5), ("bod_a1.0_N18_sa0.30.log", 1.0)]:
        m = [r for r in lat_runs if r["file"] == fn]
        if m:
            a_pts.append((aN_val, m[0]["gamma_bare"], m[0]["gamma_bare_err"], m[0]["gamma_oa"], m[0]["gamma_oa_err"]))
    if a_pts:
        a_x = [p[0] for p in a_pts]
        ax1.errorbar(a_x, [p[1] for p in a_pts], yerr=[p[2] for p in a_pts], fmt="o--", color="#7f7f7f", capsize=3, label="Bare $a$")
        ax1.errorbar(a_x, [p[3] for p in a_pts], yerr=[p[4] for p in a_pts], fmt="s-", color="#d62728", capsize=3, label=r"$\mathcal{O}(a)$-corr.")
        ax1.set_xlim(0.7, 2.3)
        ax1.set_ylim(0, 25)
        ax1.set_xlabel(r"$a N_c g^2 T$")
        ax1.set_ylabel(r"$\Gamma_S / (\alpha_s^4 T^4)$")
        ax1.set_title(r"$a$-scaling ($\tilde\sigma=0.30$)")
        ax1.grid(True, alpha=0.25)
        ax1.legend(fontsize=8)

    # Panel 2: Volume L*Nc*g^2*T at aN=1.5, sigma_tilde=0.30
    v_pts = []
    for fn, Lval in [("conv_vol_N8_a1.5_sa0.45.log", 12), ("bod_a1.5_N12_sa0.45.log", 18), ("conv_vol_N16_a1.5_sa0.45.log", 24)]:
        m = [r for r in lat_runs if r["file"] == fn]
        if m:
            v_pts.append((Lval, m[0]["gamma_oa"], m[0]["gamma_oa_err"]))
    if v_pts:
        ax2.errorbar([p[0] for p in v_pts], [p[1] for p in v_pts], yerr=[p[2] for p in v_pts], fmt="s-", color="#1f77b4", capsize=3)
        ax2.set_xlim(9, 27)
        ax2.set_ylim(0, 12)
        ax2.set_xlabel(r"$L N_c g^2 T$")
        ax2.set_title(r"Volume check ($aN=1.5, \tilde\sigma=0.30$)")
        ax2.grid(True, alpha=0.25)

    # Panel 3: Time-step dt/a at aN=1.5, Ns=12, sigma_tilde=0.30
    dt_pts = []
    for fn, dtv in [("conv_dt0.02_a1.5_sa0.45.log", 0.02), ("bod_a1.5_N12_sa0.45.log", 0.05), ("conv_dt0.08_a1.5_sa0.45.log", 0.08)]:
        m = [r for r in lat_runs if r["file"] == fn]
        if m:
            dt_pts.append((dtv, m[0]["gamma_oa"], m[0]["gamma_oa_err"]))
    if dt_pts:
        ax3.errorbar([p[0] for p in dt_pts], [p[1] for p in dt_pts], yerr=[p[2] for p in dt_pts], fmt="^-", color="#2ca02c", capsize=3)
        ax3.set_xlim(0.0, 0.10)
        ax3.set_ylim(0, 12)
        ax3.set_xlabel(r"$\delta t / a$")
        ax3.set_title(r"Step-size check ($aN=1.5, \tilde\sigma=0.30$)")
        ax3.grid(True, alpha=0.25)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig4_convergence_checks.png", dpi=180)
    plt.close(fig)

    print(f"Saved 4 figures in {fig_dir}")


if __name__ == "__main__":
    main()
