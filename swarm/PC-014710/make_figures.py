#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-014710 from data/*.json."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
FIGS = os.path.join(HERE, "figures")
os.makedirs(FIGS, exist_ok=True)

plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})


def fig1_mirror_and_mc():
    e2 = json.load(open(os.path.join(DATA, "exp2_mirror.json")))
    e6 = json.load(open(os.path.join(DATA, "exp6_mc_verify.json")))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))
    for shape, ls, lab in [("secular_trough", "-", r"$\sin^4$ (secular-like)"),
                           ("sin2", "--", r"$\sin^2$ (saturated-like)"),
                           ("saturated_wall", ":", r"$|\sin|$ (sharp wall)"),
                           ("multimode", "-.", "multimode")]:
        rows = [r for r in e2["sweep"] if r["shape"] == shape]
        R = [r["R"] for r in rows]
        ax1.plot(R, [r["S_kappa_full_Cee"] for r in rows], ls=ls, marker="o", ms=3.5, label=f"Exact $C_{{ei}}+C_{{ee}}$: {lab}")
        if shape == "secular_trough":
            ax1.plot(R, [r["Komarov16_eq19_ratio061"] for r in rows], color="k", alpha=0.55, lw=1.2, ls="--",
                     label=r"Komarov (2016) Eq. (19), $\nu_\varepsilon/\nu_\perp=0.61$")
    ax1.axhline(0.2, color="tab:blue", alpha=0.25, lw=1)
    ax1.axhline(0.3, color="tab:orange", alpha=0.25, lw=1)
    ax1.set_xlabel(r"Mirror ratio $R = B_{\max}/B_{\min}$")
    ax1.set_ylabel(r"$S_\kappa = \kappa_\parallel / \kappa_{\rm SH}(Z=1)$")
    ax1.set_title(r"Mirror-only suppression: Exact $C_{ei}+C_{ee}$ vs Komarov (2016)")
    ax1.legend(fontsize=7.3)
    ax1.set_ylim(0, 1.05)

    for case, color, lab in [("secular_sin4_R2.87", "tab:blue", r"Secular $\sin^4$ ($R=2.87$)"),
                             ("saturated_sin2_R2.57", "tab:orange", r"Saturated $\sin^2$ ($R=2.57$)")]:
        rows = [r for r in e6["mono_finite_lam"] if r["case"] == case]
        lam = [r["lam_over_lB"] for r in rows]
        sd = [r["S_D_mc"] for r in rows]
        err = [r["S_D_err"] for r in rows]
        ax2.errorbar(lam, sd, yerr=err, fmt="o-", color=color, ms=4, capsize=2.5, label=f"MC {lab}")
        ax2.axhline(rows[0]["S_D_asymp"], color=color, ls="--", alpha=0.7, label=f"Exact asymp. $S_D$={rows[0]['S_D_asymp']:.3f}")
    ax2.set_xscale("log")
    ax2.set_xlabel(r"$\lambda / l_B$")
    ax2.set_ylabel(r"Diffusion suppression $S_D = D / D_0$")
    ax2.set_title(r"Bounce-averaging convergence ($\nu=\nu_0/b^2$, $\lambda_0/l_B \to \infty$)")
    ax2.legend(fontsize=8)
    ax2.set_ylim(0, 1.05)

    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig1_mirror_mc.png"), dpi=150)
    plt.close(fig)


def fig2_hwi_gap_and_cb26():
    e3 = json.load(open(os.path.join(DATA, "exp3_hwi.json")))
    e4 = json.load(open(os.path.join(DATA, "exp4_firehose_cb26.json")))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))
    for beta in [10.0, 40.0, 100.0, 200.0]:
        rows = [r for r in e3["phase_diagram"] if r["beta_e"] == beta]
        ax1.loglog([r["beta_Lambda_c"] for r in rows], [r["gap_leakage_QL_over_SE"] for r in rows],
                   marker="o", ms=3.5, label=rf"$\beta_e = {int(beta)}$")
    ax1.axhline(1.5, color="k", ls="--", lw=1, label=r"$q_{\rm QL}/q_{\rm SE} = 1.5$")
    ax1.set_xlabel(r"$\beta_e \Lambda_c = \beta_e \lambda_{{\rm mfp},e}/L_T$")
    ax1.set_ylabel(r"Gap leakage $q_{\rm QL} / q_{\rm SE}$")
    ax1.set_title(r"Coulomb regularization of Yerger (2025) 90° gap (uniform $B$)")
    ax1.legend(fontsize=8)

    for hm, col in [("QL", "tab:red"), ("QL_broad", "tab:green"), ("SE", "tab:blue")]:
        rows = [r for r in e4["rows"] if r["beta_e"] == 20.0 and r["fh_mode"] == "isotropic" and r["hwi_mode"] == hm and r["Q"] > 0]
        ax2.loglog([r["Q"] for r in rows], [r["bq_joint"] for r in rows], marker="o", color=col, ms=4, label=f"HWI ({hm}) + FH (iso)")
    Qs = np.logspace(-2, 0.75, 50)
    ax2.loglog(Qs, 1.0 / Qs, "k--", lw=1.2, label=r"CB26 Eq. (64): $q_\parallel = q_{\rm fs}/(\mathcal{Q}\beta_e)$")
    ax2.set_xlabel(r"Forcing ratio $\mathcal{Q} = L_T / (v_{{\rm th}e}\tau_{\rm comp})$")
    ax2.set_ylabel(r"$\beta_e q_\parallel / q_{\rm fs}$")
    ax2.set_title(r"HWI + electron firehose ($\beta_e=20,\ \Lambda_c=10$)")
    ax2.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig2_hwi_cb26.png"), dpi=150)
    plt.close(fig)


def fig3_nonsep_and_gk():
    e5 = json.load(open(os.path.join(DATA, "exp5_joint_nonsep.json")))
    e5b = json.load(open(os.path.join(DATA, "exp5b_mirror_gap.json")))
    e6 = json.load(open(os.path.join(DATA, "exp6_mc_verify.json")))
    from ce_operator_solver import mirror_geometry_stats
    SD_sec = mirror_geometry_stats(2.87, "secular_trough")["S_D"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))
    for hm, col in [("QL", "tab:red"), ("SE", "tab:blue")]:
        rows = [r for r in e5["rows"] if r["mirror"] == "secular" and r["hwi_mode"] == hm and r["Q"] == 0.9 and r["alpha_LR"] == 0.5]
        bL = [r["beta_Lambda_c"] for r in rows]
        ax1.semilogx(bL, [r["ratio_joint_to_mult"] for r in rows], color=col, marker="o", ls="-", ms=4, label=f"{hm}: joint / mult")
        ax1.semilogx(bL, [r["ratio_joint_to_matt"] for r in rows], color=col, marker="s", ls="--", ms=4, label=f"{hm}: joint / Matthiessen")
        imp = []
        for x in rows:
            ww = (1.0 / x["S_HWI"] - 1.0) + (1.0 / x["S_FH"] - 1.0) + (1.0 / x["S_LR_rel"] - 1.0)
            s_imp = ((x["S_mir"] + ww * SD_sec) / (1.0 + ww)) / (1.0 + ww)
            imp.append(x["S_joint"] / s_imp)
        ax1.semilogx(bL, imp, color=col, marker="^", ls=":", ms=4.5, label=f"{hm}: joint / improved")
    ax1.set_yscale("log")
    ax1.axhline(1.0, color="k", lw=1, alpha=0.6)
    ax1.set_xlabel(r"$\beta_e \Lambda_c$ ($\beta_e=100$, secular mirror, $\mathcal{Q}=0.9$, $\alpha_{\rm LR}=0.5$)")
    ax1.set_ylabel("Exact joint / closure ratio")
    ax1.set_title("Non-separability vs multiplicative, Matthiessen & improved closures")
    ax1.legend(fontsize=6.8, ncol=2)

    gk = e6["green_kubo_checks"]
    pde = np.array([r["PDE_L_QQ_net"] for r in gk])
    mc = np.array([r["MC_L_QQ_net"] for r in gk])
    se = np.array([r["MC_se_L_QQ_net"] for r in gk])
    ax2.errorbar(pde, mc, yerr=se, fmt="o", color="tab:purple", capsize=3, ms=5, label="Green-Kubo MC vs 2D PDE")
    lims = [0.7 * min(pde.min(), mc.min()), 1.25 * max(pde.max(), mc.max())]
    ax2.plot(lims, lims, "k--", lw=1, label="1:1 exact match")
    ax2.set_xscale("log"); ax2.set_yscale("log")
    ax2.set_xlim(lims); ax2.set_ylim(lims)
    ax2.set_xlabel(r"2D bounce-averaged PDE $L_{QQ}^{\rm net}$")
    ax2.set_ylabel(r"Independent SDE Green-Kubo $L_{QQ}^{\rm net}$")
    ax2.set_title("Zero-parameter PDE vs Monte Carlo verification")
    ax2.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig3_nonsep_gk.png"), dpi=150)
    plt.close(fig)


def fig4_mirror_gap_and_eta():
    e5 = json.load(open(os.path.join(DATA, "exp5_joint_nonsep.json")))
    e5b = json.load(open(os.path.join(DATA, "exp5b_mirror_gap.json")))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))
    for lc, col, lab in [(1.0, "tab:blue", r"$\Lambda_c = 1$ (with Coulomb)"),
                         (10.0, "tab:orange", r"$\Lambda_c = 10$ (with Coulomb)"),
                         (100.0, "tab:red", r"$\Lambda_c = 100$ (collisionless)")]:
        rows = [r for r in e5b["mirror_gap_closure"] if r["shape"] == "sin2" and r["Lambda_c"] == lc]
        ax1.semilogy([r["R"] for r in rows], [r["bq_QL"] for r in rows], "o-", color=col, ms=4, label=f"QL: {lab}")
        ax1.semilogy([r["R"] for r in rows], [r["bq_SE"] for r in rows], "s--", color=col, ms=3.5, alpha=0.65, label=f"SE: {lab}")
    ax1.set_xlabel(r"Mirror ratio $R = B_{\max}/B_{\min}$ ($\sin^2$ profile)")
    ax1.set_ylabel(r"$\beta_e q_\parallel / q_{\rm fs}$")
    ax1.set_title(r"Ion-scale mirror trapping closes Yerger (2025) 90° gap")
    ax1.legend(fontsize=7.2, ncol=2)

    eta = e5["eta_audit_gfloor_1e6"]
    ev = [r["eta_HWI"] for r in eta]
    ax2.loglog(ev, [r["bq_no_C"] for r in eta], "o-", color="tab:red", label=r"Dupree QL$_b$, no Coulomb ($\Gamma_{\min}=10^{-6}$)")
    ax2.loglog(ev, [r["bq_with_C"] for r in eta], "s--", color="tab:blue", label=r"Dupree QL$_b$ + Coulomb ($\beta_e\Lambda_c=30$)")
    ev_ref = np.logspace(-4, -0.3, 40)
    ax2.loglog(ev_ref, 0.55 * ev_ref**(-0.27), "k:", lw=1.2, label=r"$\propto \eta_{\rm HWI}^{-0.27}$ guide")
    ax2.axhline(1.935, color="tab:green", ls="-.", lw=1, label=r"SE floor ($\beta_e\Lambda_c=30$)")
    ax2.set_xlabel(r"$\eta_{\rm HWI} = \beta_e \rho_e / L_T$")
    ax2.set_ylabel(r"$\beta_e q_\parallel / q_{\rm fs}$")
    ax2.set_title(r"Dupree broadening fails as $\eta_{\rm HWI} \to 0$ (ICM $\sim 10^{-13}$)")
    ax2.legend(fontsize=7.5)

    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig4_mirror_gap_and_eta.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    fig1_mirror_and_mc()
    fig2_hwi_gap_and_cb26()
    fig3_nonsep_and_gk()
    fig4_mirror_gap_and_eta()
    print("Saved 4 figures to", FIGS)
