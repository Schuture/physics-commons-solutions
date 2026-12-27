"""
make_figures.py — Publication-quality figures for PC-002027 (229Th:CaF2 monopole
isomer-shift vs quadrupole EFG correlation & ~5 kHz residual width analysis).

Reads results_pc002027.json and dft_results/*.json; writes PNGs to OUT_DIR.
"""
import os, sys, json, glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
    "legend.fontsize": 8.5, "xtick.labelsize": 9, "ytick.labelsize": 9,
    "figure.dpi": 160, "savefig.bbox": "tight",
})

BASE = os.path.dirname(os.path.abspath(__file__))
RESULTS_JSON = os.path.join(BASE, "results_pc002027.json")
OUT_DIR = sys.argv[1] if len(sys.argv) > 1 else os.path.join(BASE, "figures")
os.makedirs(OUT_DIR, exist_ok=True)


def fig1_higgins_and_relativity(res):
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0))
    hv = res["higgins_validation"]
    exp = hv["experiment"]
    dft = hv["dft"]
    order = [t for t in ["Oh", "F90", "F90_sad", "F180", "D211"] if t in dft]
    x = np.arange(len(order))

    # Panel (a): du/dEpsV (MHz) vs Higgins 2025 thermal expansion (true dV/V vs 2610 text)
    ax = axes[0]
    du_vals = [dft[t]["du_dEpsV_MHz"] for t in order]
    dL_vals = [dft[t]["dL_dEpsV_MHz"] for t in order]
    dS_vals = [dft[t]["dS_dEpsV_MHz"] for t in order]
    w = 0.27
    ax.bar(x - w, dL_vals, width=w, color="#4C72B0", label=r"$\Delta L$ (large comp.)")
    ax.bar(x,     dS_vals, width=w, color="#DD8452", label=r"$\Delta S$ (small comp.)")
    ax.bar(x + w, du_vals, width=w, color="#2C3E50", label=r"$\Delta u = \Delta L + \Delta S$")
    ax.axhspan(exp["du_dEpsV_exp_dVV_00605"], exp["du_dEpsV_exp_dVV_00674"],
               color="#55A868", alpha=0.28, label=r"Higgins $\Delta V/V = 0.0061$–$0.0067$")
    ax.axhline(exp["du_dEpsV_exp_dVV_0025_2610text"], color="#C44E52", ls="--", lw=1.3,
               label=r"2610.04205 $\Delta V/V = 0.0025$")
    ax.set_xticks(x); ax.set_xticklabels(order)
    ax.set_ylabel(r"$\partial u / \partial \varepsilon_V$ (MHz, $\Delta\langle r^2\rangle = 0.0097\,\mathrm{fm}^2$)")
    ax.set_title("(a) Monopole volume-strain response")
    ax.set_ylim(-395, 10)
    ax.grid(axis="y", alpha=0.3)
    ax.legend(loc="lower center", ncol=2, frameon=True, fontsize=7.0)

    # Panel (b): du/d|Vzz| and dVyy/dVzz vs Higgins 2025 (Site 2)
    ax = axes[1]
    e_tags = [t for t in order if dft[t]["du_over_dabsVzz"] is not None]
    xe = np.arange(len(e_tags))
    du_dvz = [dft[t]["du_over_dabsVzz"] for t in e_tags]
    ax.bar(xe, du_dvz, width=0.55, color="#34495E", label=r"DFT $\partial u / \partial |V_{zz}|$ (iso strain)")
    ax.axhline(abs(exp["150->293K"]["du_over_dVzz"]), color="#55A868", lw=2.0,
               label=r"Higgins 2025: $+0.615\ \mathrm{MHz/(V/\AA^2)}$")
    ax.axhline(0.0, color="k", lw=0.8)
    ax.set_xticks(xe); ax.set_xticklabels(e_tags)
    ax.set_ylabel(r"$\partial u / \partial |V_{zz}|$ [MHz / (V/$\mathrm{\AA}^2$)]")
    ax.set_title(r"(b) Isomer-shift / EFG ratio (isotropic strain)")
    ax.grid(axis="y", alpha=0.3)
    ax.legend(loc="best", frameon=True, fontsize=7.8)

    # Panel (c): ThF4 2C-SO-X2C vs sf-X2C vs NR benchmark
    ax = axes[2]
    labels = ["2C-SO-X2C\n(L+S)", "2C-SO-X2C\n(dh_X2C)", "sf-X2C\n(dh_sf)", "sf-X2C\n(naive dL)", "NR\n(dL)"]
    vals = [-2.8290, -2.6724, -2.4680, -7.9468, -0.3391]
    cols = ["#2C3E50", "#4C72B0", "#55A868", "#C44E52", "#8172B3"]
    xc = np.arange(len(labels))
    ax.bar(xc, vals, color=cols, width=0.6)
    for i, v in enumerate(vals):
        ax.text(i, v - 0.25 if v < 0 else v + 0.2, f"{v:.2f}", ha="center", va="top", fontsize=8)
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(xc); ax.set_xticklabels(labels, fontsize=7.8)
    ax.set_ylabel(r"$\Delta u(C_{3v} - T_d)$ (MHz)")
    ax.set_title(r"(c) $\mathrm{ThF}_4$ relativistic benchmark (+0.1 $\mathrm{\AA}$ stretch)")
    ax.set_ylim(-9.4, 0.6)
    ax.grid(axis="y", alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig1_higgins_and_relativity.png"))
    plt.close(fig)


def fig2_table1_fits_and_g0(res):
    fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.1))
    rw = res["residual_width_analysis"]
    n_arr = np.array([0.3, 0.8, 4.0])
    Y = np.array([[109.0, 28.6, 44.0, 63.0],
                  [123.0, 37.3, 58.0, 69.0],
                  [286.0, 94.8, 179.0, 176.0]])
    S = np.array([[15.0, 1.1, 4.0, 7.0],
                  [15.0, 1.0, 3.0, 7.0],
                  [12.0, 0.9, 6.0, 9.0]])
    names = [r"$a\ (3/2\to1/2)$", r"$b\ (5/2\to3/2)$", r"$c\ (1/2\to1/2)$", r"$d\ (3/2\to3/2)$"]
    cols = ["#C44E52", "#4C72B0", "#55A868", "#8172B3"]

    # Panel (a): Joint 2D Cauchy fit + common crossing extrapolation
    ax = axes[0]
    j2 = rw["joint_2d_cauchy_linear_g0"]
    gz4 = np.array([148.3, -895.1, -66.1, 1774.2])
    gy4 = np.array([1342.4, -144.2, -799.0, 543.9])
    q = np.sqrt((gz4*j2["Gz_VA2_per_1e18"])**2 + (gy4*j2["Gy_VA2_per_1e18"])**2
                + 2*j2["rho_zy"]*gz4*gy4*j2["Gz_VA2_per_1e18"]*j2["Gy_VA2_per_1e18"])
    n_plot = np.linspace(-j2["n_host_1e18"], 4.4, 200)
    for k in range(4):
        ax.errorbar(n_arr, Y[:, k], yerr=S[:, k], fmt="o", color=cols[k], capsize=3, label=names[k])
        ax.plot(n_plot, j2["g0_kHz"] + (n_plot + j2["n_host_1e18"]) * q[k], "-", color=cols[k], lw=1.4)
    ax.axvline(0.0, color="gray", ls=":", lw=0.9)
    ax.axvline(-j2["n_host_1e18"], color="k", ls="--", lw=0.9, label=rf"$n_c = -{j2['n_host_1e18']:.2f}\times10^{{18}}$")
    ax.set_xlabel(r"$^{229}\mathrm{Th}$ concentration ($10^{18}\ \mathrm{cm}^{-3}$)")
    ax.set_ylabel("FWHM (kHz)")
    ax.set_title(rf"(a) Joint fit: $g_0 = {j2['g0_kHz']:.1f}$ kHz, $\chi^2/\mathrm{{dof}} = {j2['chi2']:.1f}/7$")
    ax.set_ylim(-5, 315)
    ax.grid(alpha=0.3)
    ax.legend(loc="upper left", fontsize=7.5)

    # Panel (b): Profile likelihood across addition rules (linear, Holtsmark, Voigt, quadrature) + dispersion rescaling
    ax = axes[1]
    gp = rw["g0_profile"]
    g_x = np.array(gp["g0_kHz"])
    hl = rw["holtsmark_alpha15_monopole_hom1kHz"]
    qi = rw["elliptical_indep_u_quadrature"]
    qh1 = rw["linear_hom1kHz_quadrature_u"]
    vg = rw["voigt_gauss_monopole_hom1kHz"]
    dc_j = np.array(gp["chi2_j2d"]) - j2["chi2"]
    dc_hl = np.array(gp["chi2_holtsmark"]) - hl["chi2"]
    dc_vg = np.array(gp["chi2_voigt"]) - vg["chi2"]
    dc_qh1 = np.array(gp["chi2_quad_hom1"]) - qh1["chi2"]
    dc_qi = np.array(gp["chi2_quad_pure"]) - qi["chi2"]
    ax.plot(g_x, dc_j, "-", color="#C44E52", lw=1.8,
            label=rf"Linear $g_0$ ($\chi^2={j2['chi2']:.1f}/7$)")
    ax.plot(g_x, dc_hl, "-", color="#8172B3", lw=1.5, alpha=0.9,
            label=rf"Holtsmark $\alpha=3/2$ ($\chi^2={hl['chi2']:.1f}/7$)")
    ax.plot(g_x, dc_vg, "--", color="#55A868", lw=1.7,
            label=rf"Voigt $\Gamma_u^{{\rm G}}$ ($\chi^2={vg['chi2']:.1f}/7$)")
    ax.plot(g_x, dc_qh1, "-.", color="#DD8452", lw=1.6,
            label=rf"Hom+quad $\Gamma_u^{{\rm ind}}$ ($\chi^2={qh1['chi2']:.1f}/7$)")
    ax.plot(g_x, dc_qi, ":", color="#2C3E50", lw=2.0,
            label=rf"Pure quad $\Gamma_0$ ($\chi^2={qi['chi2']:.1f}/7$)")
    ax.axhline(1.0, color="gray", ls=":", lw=1.0, label=r"$\Delta\chi^2 = 1.0$ (nom. 68%)")
    ax.axhline(3.8415, color="gray", ls="-.", lw=1.1, label=r"$\Delta\chi^2 = 3.84$ (nom. 95%)")
    ax.axhspan(3.8415 * qi["chi2_per_dof"], 3.8415 * j2["chi2_per_dof"],
               color="#8172B3", alpha=0.18, label=r"Birge-rescaled 95% ($\Delta\chi^2\!\approx\!8.8$–$9.5$)")
    ax.set_xlabel(r"Independent crossing / monopole FWHM (kHz)")
    ax.set_ylabel(r"$\Delta\chi^2 = \chi^2 - \chi^2_{\min}$")
    ax.set_title(r"(b) Profile likelihood across addition rules")
    ax.set_xlim(0, 26); ax.set_ylim(0, 11.8)
    ax.grid(alpha=0.3)
    ax.legend(loc="upper left", fontsize=6.2, framealpha=0.92)

    # Panel (c): alpha_z = du/dv_z scan ruling out naive Higgins +0.615 ratio!
    ax = axes[2]
    az = rw["alpha_z_scan"]
    az_x = np.array(az["alpha_z_MHz_per_VA2"])
    az_c = np.array(az["chi2"])
    ax.plot(az_x, az_c, "o-", color="#4C72B0", lw=1.6, ms=4)
    ax.axvline(0.615, color="#C44E52", ls="--", lw=1.8, label=r"Higgins iso ratio $+0.615$ ($\chi^2=" + f"{rw['naive_higgins_alpha_z_0615']['chi2']:.0f}$)")
    ax.axhline(j2["chi2"], color="#55A868", ls=":", lw=1.4, label=rf"$u=0$ baseline ($\chi^2={j2['chi2']:.1f}$)")
    ax.set_yscale("log")
    ax.set_xlabel(r"Effective monopole/EFG coupling $\alpha_z = u / v_z$ [MHz/(V/$\mathrm{\AA}^2$)]")
    ax.set_ylabel(r"Total $\chi^2$ (12 pts, dof = 7, log scale)")
    ax.set_title(r"(c) Test of $u = \alpha_z v_z$ against Table 1")
    ax.grid(alpha=0.3, which="both")
    ax.legend(loc="upper left", fontsize=7.5)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_table1_fits_and_g0.png"))
    plt.close(fig)


def fig3_bath_correlations_and_models(res):
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.2))
    pairs = res["primary_pairs"]
    keys = [k for k in ["D211__F90__rawP", "D211_K026__F90__rawP", "D211_K026__vCa__rawP",
                        "D211_K051__F90__rawP", "F90__F90__rawP", "F90_sad__F90__rawP"]
            if k in pairs]
    short = {
        "D211__F90__rawP": "D211\n(clamped)\n←F90",
        "D211_K026__F90__rawP": "D211\n(1×Buck)\n←F90",
        "D211_K026__vCa__rawP": "D211\n(1×Buck)\n←vCa",
        "D211_K051__F90__rawP": "D211\n(2×Buck)\n←F90",
        "F90__F90__rawP": "F90\n(clamped)\n←F90",
        "F90_sad__F90__rawP": "F90_sad\n(clamped)\n←F90",
    }
    labels = [short.get(k, k) for k in keys]
    modes = [("elastic", "#4C72B0", "Elastic"), ("electric", "#DD8452", "Electric"), ("combined", "#2C3E50", "Combined")]
    x = np.arange(len(keys))
    w = 0.26

    # Panel (a): Gu / FWHM(b) ratio at 1e18 cm^-3
    ax = axes[0]
    for j, (md, col, lbl) in enumerate(modes):
        vals = [pairs[k]["modes"][md]["Gu_over_fwhm_b"] if md in pairs[k]["modes"] else 0.0 for k in keys]
        ax.bar(x + (j - 1) * w, vals, width=w, color=col, label=lbl)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylabel(r"$\Gamma_u / \mathrm{FWHM}_b$ (correlated $1/r^3$)")
    ax.set_title(r"(a) Relative monopole width $\Gamma_u/\mathrm{FWHM}_b$")
    ax.grid(axis="y", alpha=0.3); ax.legend(fontsize=7.8)

    # Panel (b): Correlations rho_uz(|Vzz|), rho_uy(|Vzz|), rho_zy (combined mode, else elastic)
    ax = axes[1]
    r_uz, r_uy, r_zy = [], [], []
    for k in keys:
        m = pairs[k]["modes"].get("combined", pairs[k]["modes"]["elastic"])
        r_uz.append(m["rho_uz_absVzz"]); r_uy.append(m["rho_uy_absVzz"]); r_zy.append(m["rho_zy"])
    ax.bar(x - w, r_uz, width=w, color="#C44E52", label=r"$\rho(u, |v_z|)$")
    ax.bar(x,     r_uy, width=w, color="#55A868", label=r"$\rho(u, v_y^{\rm al})$")
    ax.bar(x + w, r_zy, width=w, color="#4C72B0", label=r"$\rho(v_z, v_y)$")
    ax.axhline(-0.60, color="#4C72B0", ls="--", lw=1.1, label=r"Exp X2 $\rho_{zy} = -0.60$")
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylim(-1.08, 1.08)
    ax.set_ylabel("3D elliptical Cauchy correlation")
    ax.set_title(r"(b) Predicted correlations (combined bath)")
    ax.grid(axis="y", alpha=0.3); ax.legend(fontsize=7.1, loc="lower left")

    # Panel (c): Constrained Table 1 chi^2 (dof=9) with u=0 vs exact 3D 1-stable
    ax = axes[2]
    c_2d, c_3d = [], []
    for k in keys:
        m = pairs[k]["modes"].get("combined", pairs[k]["modes"]["elastic"])
        c_2d.append(m["table1_fit"]["exact_2D_1stable_no_u"]["chi2"])
        c_3d.append(m["table1_fit"]["exact_3D_1stable"]["chi2"])
    ax.bar(x - 0.18, c_2d, width=0.34, color="#8C8C8C", label=r"2D 1-stable ($u=0$, dof=9)")
    ax.bar(x + 0.18, c_3d, width=0.34, color="#2C3E50", label=r"3D 1-stable (with $u$, dof=9)")
    ax.axhline(res["residual_width_analysis"]["joint_2d_cauchy_linear_g0"]["chi2"],
               color="#55A868", ls="--", lw=1.4, label=r"Free 2D Cauchy (dof=7)")
    ax.set_yscale("log")
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylabel(r"Constrained $\chi^2$ on Table 1 (12 pts, log)")
    ax.set_title(r"(c) Ab initio constrained fits to Table 1")
    ax.grid(axis="y", alpha=0.3, which="both"); ax.legend(fontsize=7.5)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig3_bath_correlations_and_models.png"))
    plt.close(fig)


def fig4_mc_and_budget(res):
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0))
    # Panel (a): Direct MC IQR vs exact 3D 1-stable zonoid norm across lines a..d and u
    ax = axes[0]
    mcs = res["direct_mc_checks"]
    if mcs:
        mc = mcs[0]
        cats = ["$u$", "$a$", "$b$", "$c$", "$d$"]
        mc_v = [mc["MC_IQR_Gu_kHz"]] + mc["MC_IQR_lines_kHz"]
        th_v = [mc["TH_Gu_kHz"]] + mc["TH_lines_kHz"]
        xc = np.arange(len(cats))
        ax.bar(xc - 0.18, th_v, width=0.34, color="#4C72B0", label="Exact 1-stable zonoid norm")
        ax.bar(xc + 0.18, mc_v, width=0.34, color="#DD8452", label=f"Direct Poisson MC ($N={mc['n_real']//1000}k$)")
        ax.set_xticks(xc); ax.set_xticklabels(cats)
        ax.set_ylabel("FWHM / IQR (kHz)")
        ax.set_ylim(0, 585)
        ax.set_title(rf"(a) MC vs theory: {mc['target']}$\leftarrow${mc['source']} ($n={mc['n_cm3']/1e18:.1f}\times10^{{18}}$)")
        ax.text(0.97, 0.96,
                rf"$\alpha_{{\rm tail}}(u) = {mc['tail_CCDF_alpha_u']:.3f}$ (Cauchy: 1.000)" + "\n"
                + rf"$\max|\Delta \mathrm{{CDF}}_b| = {mc['line_b_max_CDF_err_vs_CauchyShifted']:.4f}$ (shifted)",
                transform=ax.transAxes, ha="right", va="top", fontsize=7.8,
                bbox=dict(boxstyle="round", facecolor="white", alpha=0.9))
        ax.grid(axis="y", alpha=0.3); ax.legend(loc="upper left", fontsize=7.8)

    # Panel (b): Independent monopole residual-width bounds across addition rules (nominal + Birge-rescaled 95% CI)
    ax = axes[1]
    rw = res["residual_width_analysis"]
    j2 = rw["joint_2d_cauchy_linear_g0"]
    hl = rw["holtsmark_alpha15_monopole_hom1kHz"]
    vg = rw["voigt_gauss_monopole_hom1kHz"]
    qh1 = rw["linear_hom1kHz_quadrature_u"]
    qi = rw["elliptical_indep_u_quadrature"]
    rows = [
        ("Homogeneous\n(assumed $\\Gamma_{\\rm hom}$)", 1.0, None, None, "#55A868"),
        ("Linear total $g_0$\n($\\chi^2=17.4/7$)", j2["g0_kHz"], j2["g0_95_CI"], j2["g0_95_CI_birge"], "#4C72B0"),
        ("Linear $\\Gamma_u^{\\rm ind}$ ($\\alpha=1$)\n($g_0 - \\Gamma_{\\rm hom}$)", j2["g_u_ind_linear_best_kHz"], j2["g_u_ind_linear_95_CI"], j2["g_u_ind_linear_95_CI_birge"], "#C44E52"),
        ("Holtsmark $\\Gamma_u^{\\rm H}$ ($\\alpha=3/2$)\n($\\chi^2=16.7/7$)", hl["Gu_holtsmark_kHz"], hl["Gu_holtsmark_95_CI"], hl["Gu_holtsmark_95_CI_birge"], "#937860"),
        ("Voigt $\\Gamma_u^{\\rm G}$ ($\\alpha=2$)\n($\\chi^2=16.3/7$)", vg["Gu_gauss_kHz"], vg["Gu_gauss_95_CI"], vg["Gu_gauss_95_CI_birge"], "#8172B3"),
        ("Hom+quad $\\Gamma_u^{\\rm ind}$\n($\\chi^2=16.3/7$)", qh1["Gu_ind_kHz"], qh1["Gu_ind_95_CI"], qh1["Gu_ind_95_CI_birge"], "#DD8452"),
        ("Pure quad $\\Gamma_u^{\\rm ind}$\n($\\chi^2=16.1/7$)", qi["Gu_ind_kHz"], qi["Gu_ind_95_CI"], qi["Gu_ind_95_CI_birge"], "#2C3E50"),
    ]
    yp = np.arange(len(rows))
    for i, (lbl, val, ci_nom, ci_birge, col) in enumerate(rows):
        ax.barh(i, val, color=col, height=0.52, alpha=0.86)
        if ci_birge is not None:
            ax.plot([ci_birge[0], ci_birge[1]], [i, i], color="#666666", lw=2.2, alpha=0.65,
                    solid_capstyle="butt", label="Birge-rescaled 95% CI" if i == 1 else None)
            ax.plot([ci_birge[1], ci_birge[1]], [i - 0.16, i + 0.16], color="#666666", lw=1.6, alpha=0.8)
        if ci_nom is not None:
            ax.errorbar(val, i, xerr=[[val - ci_nom[0]], [ci_nom[1] - val]],
                        fmt="none", ecolor="k", capsize=4, lw=1.5,
                        label="Nominal 95% CI" if i == 1 else None)
    ax.set_yticks(yp); ax.set_yticklabels([r[0] for r in rows], fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlabel("FWHM (kHz)")
    ax.set_title(r"(b) Independent monopole width bounds ($\Gamma_{\rm hom}=1$ kHz)")
    ax.set_xlim(0, 26.5)
    ax.grid(axis="x", alpha=0.3)
    ax.legend(loc="upper right", fontsize=7.4, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig4_mc_and_budget.png"))
    plt.close(fig)


def fig5_kleinman_and_basis(res):
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    sys_d = res.get("systematics_checks", {})
    pairs = res["primary_pairs"]

    # Panel (a): Oh shear EFG cancellation curve vs internal F-sublattice shift (-4*c_gamma)
    ax = axes[0]
    if "check_kleinman_Oh_curve" in sys_d:
        cv = sys_d["check_kleinman_Oh_curve"]["curve"]
        zs = [p["zeta_abs"] for p in cv]
        vy = [p["dV_xy_xy"] for p in cv]
        ax.plot(zs, vy, "o-", color="#2C3E50", lw=1.8, ms=6, label=r"$\mathrm{O}_h$: $\partial V_{xy}/\partial\gamma_{xy}$")
        ax.axhline(0, color="k", lw=0.8)
        ax.axvline(0.2562, color="#55A868", ls="--", lw=1.4, label=r"Exact Buckingham ($\zeta_\gamma=0.256$)")
        ax.axvline(0.4000, color="#C44E52", ls=":", lw=1.2, label=r"Point-charge zero ($\zeta_\gamma=0.400$)")
        ax.set_xlabel(r"Internal F-shift parameter $\zeta_\gamma = 4|du_z/a|/d\gamma_{xy}$")
        ax.set_ylabel(r"$\partial V_{xy}/\partial\gamma_{xy}$ ($\mathrm{V/\AA^2}$)")
        ax.set_title(r"(a) Internal F-sublattice shear cancellation ($\mathrm{O}_h$)")
        ax.grid(alpha=0.3); ax.legend(fontsize=7.3)

    # Panel (b): D211 <- F90 (combined) observables across zeta_gamma = 0, 0.256 (1x Buck), 0.512 (2x Buck)
    ax = axes[1]
    z_pts, R_pts, rz_pts, ru_pts, gb_pts = [], [], [], [], []
    for zval, tag in [(0.0, "D211__F90__rawP"), (0.256, "D211_K026__F90__rawP"), (0.5124, "D211_K051__F90__rawP")]:
        if tag in pairs:
            m = pairs[tag]["modes"]["combined"]
            z_pts.append(zval); R_pts.append(m["R_yz_marg"])
            rz_pts.append(m["rho_zy"]); ru_pts.append(m["rho_uz_absVzz"]); gb_pts.append(m["Gu_over_fwhm_b"])
    if z_pts:
        ax.plot(z_pts, R_pts, "s-", color="#2C3E50", lw=1.8, label=r"$R_{yz} = \Gamma_y/\Gamma_z$")
        ax.plot(z_pts, rz_pts, "o-", color="#4C72B0", lw=1.8, label=r"$\rho(v_z, v_y)$")
        ax.plot(z_pts, ru_pts, "^-", color="#C44E52", lw=1.8, label=r"$\rho(u, v_z)$")
        ax.plot(z_pts, [10*g for g in gb_pts], "d--", color="#DD8452", lw=1.5, label=r"$10\times(\Gamma_u/\mathrm{FWHM}_b)$")
        ax.axvline(0.2562, color="#55A868", ls="--", lw=1.2)
        ax.axhspan(1.80, 1.91, color="#2C3E50", alpha=0.12)
        ax.axhspan(-0.60, -0.465, color="#4C72B0", alpha=0.12)
        ax.axhline(0, color="k", lw=0.8)
        ax.set_xlabel(r"Internal F-shift $\zeta_\gamma$ on $\mathrm{D}_{211}$ (0.256 = 1×Buck)")
        ax.set_ylabel("Ratio / correlation")
        ax.set_title(r"(b) $\mathrm{D}_{211}\leftarrow\mathrm{F}_{90}$ vs internal shear $\zeta_\gamma$")
        ax.grid(alpha=0.3); ax.legend(fontsize=7.1, loc="best")

    # Panel (c): Basis-set convergence (v2z -> v3z -> v4z + F:tz) for du/dEpsV
    ax = axes[2]
    hv = res["higgins_validation"]["dft"]
    conv = res["convergence_checks"]
    def get_du(tag):
        if tag in hv: return hv[tag]["du_dEpsV_MHz"]
        if tag in conv and conv[tag]["iso"] is not None: return conv[tag]["iso"]["du_dEpsV_MHz"]
        return None
    x_labels = ["v2z/dz", "v2z/tz", "v3z/dz", "v3z/tz", "v4z/dz", "PBE0"]
    oh_pts = [(0, "Oh"), (1, "Oh_Ftz"), (2, "Oh_v3z"), (4, "Oh_v4z"), (5, "Oh_PBE0")]
    d_pts = [(0, "D211"), (1, "D211_Ftz"), (2, "D211_v3z"), (3, "D211_v3zFtz")]
    ax.plot([i for i, _ in oh_pts], [get_du(t) for _, t in oh_pts], "o-", color="#4C72B0", lw=1.8, ms=6, label=r"$\mathrm{O}_h$ ($\mathrm{ThF}_8$)")
    ax.plot([i for i, _ in d_pts], [get_du(t) for _, t in d_pts], "s--", color="#C44E52", lw=1.8, ms=6, label=r"$\mathrm{D}_{211}$ ($\mathrm{ThF}_{10}$)")
    ax.set_xticks(range(len(x_labels))); ax.set_xticklabels(x_labels, fontsize=7.6)
    ax.set_ylabel(r"$\partial u / \partial \varepsilon_V$ (MHz, $\Delta\langle r^2\rangle=0.0097\,\mathrm{fm}^2$)")
    ax.set_title(r"(c) Basis-set & XC convergence of $\partial u/\partial\varepsilon_V$")
    ax.grid(alpha=0.3); ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig5_kleinman_and_basis.png"))
    plt.close(fig)


def main():
    with open(RESULTS_JSON) as f:
        res = json.load(f)
    fig1_higgins_and_relativity(res)
    fig2_table1_fits_and_g0(res)
    fig3_bath_correlations_and_models(res)
    fig4_mc_and_budget(res)
    fig5_kleinman_and_basis(res)
    print(f"Wrote 5 figures to {OUT_DIR}")


if __name__ == "__main__":
    main()
