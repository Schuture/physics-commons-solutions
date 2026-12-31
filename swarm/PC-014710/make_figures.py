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
            ww = (1.0 / x["S_HWI"] - 1.0) + (1.0 / x["S_FH"] - 1.0) + (1.0 / x["S_LR_rel"] - 1.0) * (SD_sec / x["S_mir"])
            s_imp = ((x["S_mir"] + ww * SD_sec) / (1.0 + ww)) / (1.0 + ww)
            imp.append(x["S_joint"] / s_imp)
        ax1.semilogx(bL, imp, color=col, marker="^", ls=":", ms=4.5, label=f"{hm}: joint / $S_{{\\rm imp}}$")
    ax1.set_yscale("log")
    ax1.axhline(1.0, color="k", lw=1, alpha=0.6)
    ax1.set_xlabel(r"$\beta_e \Lambda_c$ ($\beta_e=100$, secular mirror, $\mathcal{Q}=0.9$, $\alpha_{\rm LR}=0.5$)")
    ax1.set_ylabel("Exact joint / closure ratio")
    ax1.set_title(r"Imposed-amplitude ($c_B=1$) non-separability vs closures")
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

    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.4))
    ax1, ax2, ax3, ax4 = axes.ravel()

    # Panel (a): Spectral-cutoff k_max*rho_e audit (Point 2)
    ka = e5b["kmax_cutoff_audit"]
    for cname, col, mk, ls, lab in [
        ("uniform_C_L100", "tab:red", "o", "-", r"Uniform $R=1$, C ($\Lambda_c=100$)"),
        ("uniform_C_L1", "tab:orange", "s", "--", r"Uniform $R=1$, C ($\Lambda_c=1$)"),
        ("sin2_R2.57_noC", "tab:blue", "^", "-", r"Mirror $\sin^2$ $R=2.57$ (no C)"),
        ("sin4_R2.87_noC", "tab:green", "v", "--", r"Mirror $\sin^4$ $R=2.87$ (no C)"),
        ("sin2_R2.57_C_L100", "tab:cyan", "d", ":", r"Mirror $\sin^2$ $R=2.57$, C ($\Lambda_c=100$)"),
    ]:
        rows = [r for r in ka if r["case"] == cname and r["finite_QL"] and r["kmax_hwi"] is not None]
        xs = [r["kmax_hwi"] for r in rows]
        ys = [r["QL_over_SE"] for r in rows]
        ax1.semilogy(xs, ys, marker=mk, color=col, ls=ls, ms=4.5, label=lab)
        # Plot unbounded-tail (inf) point at x=70
        r_inf = [r for r in ka if r["case"] == cname and r["kmax_hwi"] is None][0]
        if r_inf["finite_QL"]:
            ax1.semilogy([68.0], [r_inf["QL_over_SE"]], marker=mk, color=col, ms=5.5, mfc="none", mew=1.5)
    ax1.axvspan(10.0, 72.0, color="gray", alpha=0.14, label=r"$k_\parallel\rho_e > \sqrt{\beta_e}=10$ (invalid disp.)")
    ax1.axvline(41.7, color="k", ls=":", lw=1.0, alpha=0.7)
    ax1.text(11.5, 4.1, "Uniform $R=1$ (no C):\nno finite QL solution\nfor $k_{\\max}\\rho_e < 41.7$",
             fontsize=7.8, color="darkred", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="darkred", alpha=0.9))
    ax1.set_xticks([5, 10, 15, 20, 30, 40, 50, 60, 68])
    ax1.set_xticklabels(["5", "10", "15", "20", "30", "40", "50", "60", r"$\infty$"])
    ax1.set_xlim(3, 72)
    ax1.set_ylim(1.2, 4800)
    ax1.set_xlabel(r"Spectral cutoff $k_{\max}\rho_e$ ($\beta_e=100$, imposed $c_B=1$)")
    ax1.set_ylabel(r"Ratio $q_{\rm QL} / q_{\rm SE}$")
    ax1.set_title(r"(a) Cutoff invariance in mirrors vs uniform-$B$ tail artifact")
    ax1.legend(fontsize=6.8, loc="upper right", framealpha=0.92)

    # Panel (b): Self-consistent HWI wave amplitude c_B^sat(R) (headline: local-trough flux threshold)
    scm = e5b["self_consistent_mirror_sweep"]
    sc_sin2_tr = [r for r in scm if r["threshold_mode"] == "trough" and r["shape"] == "sin2"]
    ax2.plot([r["R"] for r in sc_sin2_tr], [r["cB_sat_SE"] for r in sc_sin2_tr], "o-", color="tab:blue", ms=4.5,
             label=r"SE (local-trough $\beta_{e,\min}q_{\parallel,\min}/q_{\rm fs}=2.12$)")
    sc_ql_tr = [r for r in sc_sin2_tr if r["cB_sat_QL_kmax15"] is not None]
    ax2.plot([r["R"] for r in sc_ql_tr], [r["cB_sat_QL_kmax15"] for r in sc_ql_tr], "s-", color="tab:red", ms=4.5,
             label=r"QL, $k_{\max}\rho_e=15$ (trough, no C, $R\geq 2$)")
    sc_qltc_tr = [r for r in sc_sin2_tr if r["cB_sat_QL_kmax15_traceC"] is not None and r["R"] >= 1.2]
    ax2.plot([r["R"] for r in sc_qltc_tr], [r["cB_sat_QL_kmax15_traceC"] for r in sc_qltc_tr], "^--", color="tab:orange", ms=4,
             label=r"QL, $k_{\max}\rho_e=15$, trace C (trough)")
    sc_sin2_fa = [r for r in scm if r["threshold_mode"] == "flux_avg" and r["shape"] == "sin2"]
    ax2.plot([r["R"] for r in sc_sin2_fa], [r["cB_sat_SE"] for r in sc_sin2_fa], "d:", color="tab:purple", ms=3.8, alpha=0.85,
             label=r"SE (flux-avg $\beta_e\langle q_\parallel\rangle_V/q_{\rm fs}=2.12$)")
    # Mark secular sin4 R=2.87 (local-trough headline)
    sc_sec_tr = [r for r in scm if r["threshold_mode"] == "trough" and r["shape"] == "secular_trough"][0]
    ax2.plot([2.87], [sc_sec_tr["cB_sat_SE"]], "*", color="tab:blue", ms=10,
             label=rf"$\sin^4$ $R=2.87$ SE trough ($c_B={sc_sec_tr['cB_sat_SE']:.3f}$)")
    ax2.plot([2.87], [sc_sec_tr["cB_sat_QL_kmax15"]], "*", color="tab:red", ms=10,
             label=rf"$\sin^4$ $R=2.87$ QL trough ($c_B={sc_sec_tr['cB_sat_QL_kmax15']:.3f}$)")
    ax2.set_yscale("log")
    ax2.set_xlim(0.95, 3.65)
    ax2.set_ylim(0.06, 2.5)
    ax2.set_xlabel(r"Mirror ratio $R = B_{\max}/B_{\min}$")
    ax2.set_ylabel(r"Self-consistent HWI amplitude $c_B^{\rm sat}$")
    ax2.set_title(r"(b) Self-consistent HWI amplitude (local-trough headline)")
    ax2.legend(fontsize=6.5, loc="upper right")

    # Panel (c): Imposed-amplitude (c_B=1) fluxes vs R (NO unphysical collisionless R=1 point!)
    mgc = e5b["mirror_gap_closure"]
    for lc, col, lab in [(1.0, "tab:blue", r"$\Lambda_c = 1$ (with C)"),
                         (10.0, "tab:orange", r"$\Lambda_c = 10$ (with C)")]:
        rows = [r for r in mgc if r["shape"] == "sin2" and r["Lambda_c"] == lc]
        ax3.semilogy([r["R"] for r in rows], [r["bq_QL_kmax15"] for r in rows], "o-", color=col, ms=4, label=f"QL ($k_{{\\max}}=15$): {lab}")
        ax3.semilogy([r["R"] for r in rows], [r["bq_SE"] for r in rows], "s--", color=col, ms=3.5, alpha=0.65, label=f"SE: {lab}")
    # Collisionless (Lambda_c=100, no C): SE for R>=1, QL (kmax=15) for R>=2.0 only (omit unphysical R=1 tail!)
    rows_nc = [r for r in mgc if r["shape"] == "sin2" and r["Lambda_c"] == 100.0]
    ax3.semilogy([r["R"] for r in rows_nc], [r["bq_SE"] for r in rows_nc], "s--", color="tab:red", ms=3.8, alpha=0.75, label="SE: collisionless (imposed $c_B=1$)")
    rows_nc_q = [r for r in rows_nc if r["bq_QL_kmax15"] is not None]
    ax3.semilogy([r["R"] for r in rows_nc_q], [r["bq_QL_kmax15"] for r in rows_nc_q], "o-", color="tab:red", ms=4.5, label=r"QL ($k_{\max}=15$): collisionless ($R\geq 2$)")
    ax3.axhline(2.1215, color="k", ls=":", lw=1.1, label=r"Uniform HWI threshold $q_{\rm crit}^*=2.12$")
    ax3.set_xlabel(r"Mirror ratio $R = B_{\max}/B_{\min}$ ($\sin^2$ profile)")
    ax3.set_ylabel(r"Imposed-amplitude $\beta_e q_\parallel / q_{\rm fs}$ ($c_B=1$)")
    ax3.set_title(r"(c) Imposed-amplitude ($c_B=1$) flux (not saturated flux)")
    ax3.legend(fontsize=6.7, ncol=1, loc="upper right")

    # Panel (d): Dupree broadening failure as eta_HWI -> 0
    eta = e5["eta_audit_gfloor_1e6"]
    ev = [r["eta_HWI"] for r in eta]
    ax4.loglog(ev, [r["bq_no_C"] for r in eta], "o-", color="tab:red", label=r"Dupree QL$_b$, no Coulomb ($\Gamma_{\min}=10^{-6}$)")
    ax4.loglog(ev, [r["bq_with_C"] for r in eta], "s--", color="tab:blue", label=r"Dupree QL$_b$ + Coulomb ($\beta_e\Lambda_c=30$)")
    ev_ref = np.logspace(-4, -0.3, 40)
    ax4.loglog(ev_ref, 0.55 * ev_ref**(-0.27), "k:", lw=1.2, label=r"$\propto \eta_{\rm HWI}^{-0.27}$ guide")
    ax4.axhline(1.935, color="tab:green", ls="-.", lw=1, label=r"SE floor ($\beta_e\Lambda_c=30$)")
    ax4.set_xlabel(r"$\eta_{\rm HWI} = \beta_e \rho_e / L_T$")
    ax4.set_ylabel(r"$\beta_e q_\parallel / q_{\rm fs}$")
    ax4.set_title(r"(d) Dupree broadening fails as $\eta_{\rm HWI} \to 0$ (ICM $\sim 10^{-13}$)")
    ax4.legend(fontsize=7.3)

    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig4_mirror_gap_and_eta.png"), dpi=150)
    plt.close(fig)


def fig5_linear_hwi_mirror():
    e5b = json.load(open(os.path.join(DATA, "exp5b_mirror_gap.json")))
    e5c = json.load(open(os.path.join(DATA, "exp5c_linear_hwi.json")))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4))

    # Panel (a): Spatial profile of exact full-3x3 oblique (theta = 45 deg, kpar = 0.45) linear growth rate along b(s)
    sp = e5c["spatial_profile"]
    for mlab, col, lab in [("sin2_R2.57", "tab:blue", r"$\sin^2$ ($R=2.57$)"),
                           ("sin4_R2.87", "tab:red", r"$\sin^4$ ($R=2.87$)")]:
        rows = [r for r in sp if r["mirror"] == mlab]
        bs = [r["b_loc"] for r in rows]
        ax1.plot(bs, [1e3 * r["trough_crit_full3x3_th45"] for r in rows], "o-", color=col, ms=4.5,
                 label=f"{lab}: trough crit. ($\\beta_{{e,\\min}}q_{{\\parallel,\\min}}/q_{{\\rm fs}}=2.12$)")
        ax1.plot(bs, [1e3 * r["fluxavg_crit_full3x3_th45"] for r in rows], "s--", color=col, ms=4, alpha=0.75,
                 label=f"{lab}: flux-avg crit. ($\\beta_e\\langle q_\\parallel\\rangle_V/q_{{\\rm fs}}=2.12$)")
    ax1.axhline(0.0, color="k", lw=1.0, ls=":")
    ax1.axhspan(-6.2, 0.0, color="gray", alpha=0.10)
    ax1.set_xlabel(r"Local mirror field ratio $b(s) = B(s)/B_{\min}$")
    ax1.set_ylabel(r"Full $3\times 3$ oblique ($\theta=45^\circ$) growth rate $10^3\,\gamma/\Omega_{e,\rm loc}$")
    ax1.set_title(r"(a) Exact full-$3\times 3$ oblique HWI drive peaks in mirror troughs")
    ax1.legend(fontsize=7.1, loc="lower left")
    ax1.set_ylim(-6.15, 0.75)

    # Panel (b): Comparison of self-consistent c_B^sat across all 3 criteria (using exact full 3x3 marginality!)
    scm = e5b["self_consistent_mirror_sweep"]
    f3 = e5c["collisionless_full3x3_marginality"]
    labels = [r"$\sin^2$ $R=2.57$" + "\nSE", r"$\sin^2$ $R=2.57$" + "\nQL ($k_{\\max}=15$)",
              r"$\sin^4$ $R=2.87$" + "\nSE", r"$\sin^4$ $R=2.87$" + "\nQL ($k_{\\max}=15$)"]
    specs = [("sin2", 2.57, "SE", "sin2_R2.57_SE"),
             ("sin2", 2.57, "QL", "sin2_R2.57_QL"),
             ("secular_trough", 2.87, "SE", "sin4_R2.87_SE"),
             ("secular_trough", 2.87, "QL", "sin4_R2.87_QL")]
    x = np.arange(len(specs))
    c_tr, c_fa, c_lin_lo, c_lin_hi, c_lin_mid = [], [], [], [], []
    for sh, R, hm, cname in specs:
        r_tr = [r for r in scm if r["threshold_mode"] == "trough" and r["shape"] == sh and r["R"] == R][0]
        r_fa = [r for r in scm if r["threshold_mode"] == "flux_avg" and r["shape"] == sh and r["R"] == R][0]
        key = "cB_sat_SE" if hm == "SE" else "cB_sat_QL_kmax15"
        c_tr.append(r_tr[key])
        c_fa.append(r_fa[key])
        frows = [r for r in f3 if r["case"] == cname and r["theta_deg"] in (40.0, 45.0)]
        c40 = [r["cB_full3x3"] for r in frows if r["theta_deg"] == 40.0][0]
        c45 = [r["cB_full3x3"] for r in frows if r["theta_deg"] == 45.0][0]
        c_lin_lo.append(min(c40, c45))
        c_lin_hi.append(max(c40, c45))
        c_lin_mid.append(0.5 * (c40 + c45))

    w = 0.24
    ax2.bar(x - w, c_tr, width=w, color="tab:blue", label="Local-trough flux (headline)")
    ax2.bar(x, c_fa, width=w, color="tab:purple", alpha=0.85, label="Flux-tube-averaged")
    ax2.bar(x + w, c_lin_mid, width=w, color="tab:green", alpha=0.85, label=r"Full $3\times 3$ linear ($\theta=40^\circ$–$45^\circ$)")
    yerr = [np.array(c_lin_mid) - np.array(c_lin_lo), np.array(c_lin_hi) - np.array(c_lin_mid)]
    ax2.errorbar(x + w, c_lin_mid, yerr=yerr, fmt="none", ecolor="k", elinewidth=1.3, capsize=3.5)
    ax2.axhline(1.0, color="k", ls="--", lw=1.0, alpha=0.6, label=r"Uniform-$B$ SE ($c_B = 1$)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=8.5)
    ax2.set_ylabel(r"Self-consistent collisionless $c_B^{\rm sat}$")
    ax2.set_title(r"(b) Self-consistent $c_B^{\rm sat}$ across threshold criteria ($\beta_e=100$)")
    ax2.set_ylim(0, 1.08)
    ax2.legend(fontsize=7.1, loc="upper right")

    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig5_linear_hwi_mirror.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    fig1_mirror_and_mc()
    fig2_hwi_gap_and_cb26()
    fig3_nonsep_and_gk()
    fig4_mirror_gap_and_eta()
    fig5_linear_hwi_mirror()
    print("Saved 5 figures to", FIGS)
