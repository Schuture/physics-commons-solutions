#!/usr/bin/env python3
"""
Generate publication-quality figures and exact analytic Corollary 1.1/1.2 +
weak-rate-kernel sensitivity checks for PC-000065.
Reads:  results/stage_{A,B,C,D}_*.json
Writes: figures/fig{1..5}_*.png
        results/analytic_corollaries.json
"""

import json
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
RES = ROOT / "results"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT))
import bounds_and_closures as bc

plt.rcParams.update({
    "font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
    "legend.fontsize": 8, "figure.dpi": 150,
})


def fig1_bounds_and_closures(stageA):
    """Compare QKE and all published closures against exact passive/unitary/multi-E bounds."""
    rows = [r for r in stageA if r["name"] != "NS_HC_pure"]
    names = [r["name"] for r in rows]
    x = np.arange(len(names))

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11.5, 7.8), sharex=True)
    # Shaded exact bounds
    p_lo = [r["bounds_2f_pass"]["dQ_rel_min"] for r in rows]
    p_hi = [r["bounds_2f_pass"]["dQ_rel_max"] for r in rows]
    u_lo = [r["bounds_2f_unit"]["dQ_rel_min"] for r in rows]
    u_hi = [r["bounds_2f_unit"]["dQ_rel_max"] for r in rows]
    m_lo = [r["bounds_2f_unit"]["dQ_rel_multiE_min"] for r in rows]
    m_hi = [r["bounds_2f_unit"]["dQ_rel_multiE_max"] for r in rows]

    ax1.fill_between(x, m_lo, m_hi, color="#e8eef7", label=r"2f multi-$E$ unitary bound ($\omega\neq 0$)")
    ax1.fill_between(x, u_lo, u_hi, color="#b8cde8", label=r"2f pure-FFC unitary bound ($\omega=0, P\in[0,1]$)")
    ax1.fill_between(x, p_lo, p_hi, color="#7ea8d8", alpha=0.75, label=r"2f passive bound ($\omega=0, P\in[1/2,1]$)")

    styles = [
        ("QKE",            "o", "k",         7.0, 6, "QKE (WENO5, $\\omega=0$)"),
        ("XW_pow12",       "s", "#1f77b4",   5.5, 5, "XW26 power-1/2 ($v,E$)"),
        ("Pow12_angle_avg","^", "#17becf",   5.5, 4, "Angle-avg power-1/2"),
        ("Akaho26",        "D", "#2ca02c",   5.0, 4, "Akaho26 Eq.(5) (3f sym)"),
        ("GT26_fast_sym",  "v", "#ff7f0e",   5.5, 4, "GT26 fast (sym. extrap.)"),
        ("Qiu25_MX_trig",  "X", "#d62728",   7.0, 6, "Qiu25 MX (Eq. 18 trig.)"),
        ("Qiu25_MX_untrig","x", "#e377c2",   6.5, 5, "Qiu25 MX (untriggered)"),
        ("Qiu25_MB",       "P", "#9467bd",   5.2, 4, "Qiu25 MB (many-body/BSM)"),
    ]
    for key, mk, col, ms, zo, lab in styles:
        y = [r["closures"][key]["dQ_rel"] for r in rows]
        ax1.plot(x, y, mk, color=col, markersize=ms, zorder=zo, label=lab, linestyle="none")
    ax1.axhline(0.0, color="gray", lw=0.8, ls="--")
    ax1.set_ylabel(r"$\Delta \dot{Q} / \dot{Q}_0$ (fixed $Y_{e,\mathrm{ref}}$)")
    ax1.set_title("Exact SU(2) Conservation Bounds vs. QKE and Subgrid Closures (Pure FFC, 11 Ensembles)")
    ax1.legend(ncol=3, loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6)
    ax1.grid(axis="y", alpha=0.25)

    # Bottom panel: Delta Ye_eq
    yp_lo = [r["bounds_2f_pass"]["Ye_eq_min"] - r["Ye_eq0"] for r in rows]
    yp_hi = [r["bounds_2f_pass"]["Ye_eq_max"] - r["Ye_eq0"] for r in rows]
    yu_lo = [r["bounds_2f_unit"]["Ye_eq_min"] - r["Ye_eq0"] for r in rows]
    yu_hi = [r["bounds_2f_unit"]["Ye_eq_max"] - r["Ye_eq0"] for r in rows]
    ym_lo = [r["bounds_2f_unit"]["Ye_eq_multiE_min"] - r["Ye_eq0"] for r in rows]
    ym_hi = [r["bounds_2f_unit"]["Ye_eq_multiE_max"] - r["Ye_eq0"] for r in rows]
    ax2.fill_between(x, ym_lo, ym_hi, color="#e8eef7")
    ax2.fill_between(x, yu_lo, yu_hi, color="#b8cde8")
    ax2.fill_between(x, yp_lo, yp_hi, color="#7ea8d8", alpha=0.75)
    for key, mk, col, ms, zo, lab in styles:
        y = [r["closures"][key]["Ye_eq"] - r["Ye_eq0"] for r in rows]
        ax2.plot(x, y, mk, color=col, markersize=ms, zorder=zo, linestyle="none")
    ax2.axhline(0.0, color="gray", lw=0.8, ls="--")
    ax2.set_ylabel(r"$\Delta Y_e^{\mathrm{eq}}$")
    ax2.set_xticks(x)
    ax2.set_xticklabels(names, rotation=28, ha="right")
    ax2.grid(axis="y", alpha=0.25)
    plt.tight_layout()
    plt.savefig(FIG / "fig1_bounds_vs_closures.png", dpi=160)
    plt.close(fig)


def fig2_nonsep_and_profiles(stageA):
    """Effective P_eff(E) variation for non-separable ICs at omega=0 + P(v) overshoot profiles."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))
    pick_E = [("V_DC_pure", "--", "#7f7f7f"), ("NS_DC_b1", "-", "#1f77b4"),
              ("NS_DC_b2", "-", "#2ca02c"), ("NS_DC_asym", "-", "#d62728"),
              ("BNS_disk_1_ns", "-.", "#9467bd"), ("BNS_disk_inv_ns", "-.", "#ff7f0e")]
    by_name = {r["name"]: r for r in stageA}
    for nm, ls, col in pick_E:
        r = by_name[nm]
        if "Peff_E_values" in r:
            E = r["Peff_E_values"]["E"]
            ax1.plot(E, r["Peff_E_values"]["P_nue"], ls=ls, color=col, lw=1.8, label=nm)
    ax1.axhline(0.5, color="gray", lw=0.8, ls=":")
    ax1.set_xscale("log")
    ax1.set_xlim(0.2, 100)
    ax1.set_xlabel("Neutrino energy $E$ [MeV]")
    ax1.set_ylabel(r"Effective $\bar{P}^{\mathrm{eff}}_{\nu_e}(E)$ (at $\omega=0$)")
    ax1.set_title(r"Non-separable $\sigma_\alpha(E)$ Induces Strong $E$-Dependence at $\omega=0$")
    ax1.legend(frameon=True, fontsize=8)
    ax1.grid(alpha=0.25)

    for nm, col in [("V_DC_pure", "#1f77b4"), ("BNS_disk_2", "#d62728"), ("BNS_disk_inv", "#2ca02c")]:
        r = by_name[nm]
        pv = r["Pv_profile"]
        ax2.plot(pv["v"], pv["P_qke"], color=col, lw=2.0, label=f"{nm} QKE")
        ax2.plot(pv["v"], pv["P_pow12"], color=col, lw=1.2, ls="--", label=f"{nm} power-1/2")
    ax2.axhline(0.5, color="gray", lw=0.8, ls=":")
    ax2.set_xlabel(r"Velocity $v = \cos\theta_\nu$")
    ax2.set_ylabel(r"Survival probability $\bar{P}(v)$")
    ax2.set_title("QKE Overshoot Below $1/2$ vs. Crossing-Elimination Closure")
    ax2.legend(ncol=2, fontsize=7.2, frameon=True)
    ax2.grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(FIG / "fig2_nonsep_Peff_and_Pv.png", dpi=160)
    plt.close(fig)


def fig3_3flavor(stageB):
    """3-flavor heating errors and nonlinear excitation in 3F_BNS_demuon."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.5))
    names = [r["name"] for r in stageB]
    x = np.arange(len(names))
    u_lo = [r["bounds_3f_unit"]["dQ_rel_min"] for r in stageB]
    u_hi = [r["bounds_3f_unit"]["dQ_rel_max"] for r in stageB]
    ax1.fill_between(x, u_lo, u_hi, color="#e1ecf7", label=r"$\mathcal{B}_3$ unitary bound")
    for key, mk, col, lab in [
        ("QKE_3f",        "o", "k",       "QKE 3f (WENO5)"),
        ("LNZJY25_pow12", "s", "#1f77b4", "LNZJY25 + power-1/2"),
        ("LNZJY25_box",   "^", "#ff7f0e", "LNZJY25 box"),
        ("Akaho26_2fAvg", "D", "#d62728", "Akaho26 (2f avg.)"),
    ]:
        ax1.plot(x, [r["closures"][key]["dQ_rel"] for r in stageB], mk, color=col, markersize=6, linestyle="none", label=lab)
    ax1.set_xticks(x); ax1.set_xticklabels(names, rotation=28, ha="right")
    ax1.set_ylabel(r"$\Delta \dot{Q} / \dot{Q}_0$")
    ax1.set_title(r"3-Flavor Pure FFC vs. Birkhoff $\mathcal{B}_3$ Bounds & Closures")
    ax1.legend(fontsize=7.8, frameon=True)
    ax1.grid(axis="y", alpha=0.25)

    # Right: P_e,alpha(v) in 3F_BNS_demuon showing strong excitation of mu sector
    by_name = {r["name"]: r for r in stageB}
    dm = by_name["3F_BNS_demuon"]["Pv3_avg_emu"]
    v = dm["v"]
    ax2.plot(v, dm["Pee"], lw=2.0, color="k", label=r"$P_{ee}(v)$")
    ax2.plot(v, dm["Pem"], lw=2.0, color="#d62728", label=r"$P_{e\mu}(v)$ ($d_v^{e\mu}=0.035$)")
    ax2.plot(v, dm["Pet"], lw=2.0, color="#1f77b4", label=r"$P_{e\tau}(v)$ ($d_v^{e\tau}=0.471$)")
    ax2.plot(v, dm["Pmm"], lw=1.4, ls="--", color="#2ca02c", label=r"$P_{\mu\mu}(v)$ ($d_v^{\mu\tau}=0$)")
    ax2.axhline(1/3, color="gray", ls=":", lw=0.9, label="3f equip. (1/3)")
    ax2.axhline(0.5, color="silver", ls="--", lw=0.8, label="2f equip. (1/2)")
    ax2.set_xlabel(r"Velocity $v = \cos\theta_\nu$")
    ax2.set_ylabel(r"Transition probability $\bar{P}_{\alpha\beta}(v)$")
    ax2.set_title(r"3F_BNS_demuon: Cross-Sector Excitation & $P_{ee}<1/3$ Overshoot")
    ax2.legend(fontsize=7.5, frameon=True, ncol=2)
    ax2.grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(FIG / "fig3_3flavor_demuon.png", dpi=160)
    plt.close(fig)


def fig4_multiE_full(stageC):
    """Full omega != 0 multi-energy results: NC/HC hidden-crossing spectra & NO vs IO."""
    by_name = {r["name"]: r for r in stageC}
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.2))
    # Panel 1: Hidden crossing NS_HC_NO vs IO spectra
    if "NS_HC_NO" in by_name:
        rN = by_name["NS_HC_NO"]
        sp = rN["spectra"]; E = sp["E"]
        axes[0].plot(E, sp["S_e0"], "k--", lw=1.4, label=r"$\nu_e$ initial")
        axes[0].plot(E, sp["S_x0"], "k:", lw=1.2, label=r"$\nu_x$ initial")
        axes[0].plot(E, sp["S_e"], "#1f77b4", lw=2.0, label=r"$\nu_e$ NO")
        if "NS_HC_IO" in by_name:
            axes[0].plot(E, by_name["NS_HC_IO"]["spectra"]["S_e"], "#d62728", lw=1.6, ls="-.", label=r"$\nu_e$ IO")
        axes[0].set_xlim(0, 55)
        axes[0].set_xlabel("$E$ [MeV]"); axes[0].set_ylabel(r"$\int dv\,f(v,E)$")
        axes[0].set_title(r"Hidden Crossing (NS_HC, $d_v^{\rm int}=0$)")
        axes[0].legend(fontsize=7.5); axes[0].grid(alpha=0.25)

    # Panel 2: V_NC_NO vs IO spectra (2608.06464 validation)
    if "V_NC_NO" in by_name:
        rN = by_name["V_NC_NO"]; sp = rN["spectra"]; E = sp["E"]
        axes[1].plot(E, sp["S_e0"], "k--", lw=1.4, label=r"$\nu_e$ initial")
        axes[1].plot(E, sp["S_x0"], "k:", lw=1.2, label=r"$\nu_x$ initial")
        axes[1].plot(E, sp["S_e"], "#1f77b4", lw=2.0, label=r"$\nu_e$ NO")
        if "V_NC_IO" in by_name:
            axes[1].plot(E, by_name["V_NC_IO"]["spectra"]["S_e"], "#d62728", lw=1.6, ls="-.", label=r"$\nu_e$ IO")
        axes[1].set_xlim(0, 55)
        axes[1].set_xlabel("$E$ [MeV]")
        axes[1].set_title(r"Slow Benchmark (V_NC, 2608.06464)")
        axes[1].legend(fontsize=7.5); axes[1].grid(alpha=0.25)

    # Panel 3: Summary bar chart of dQ/Q0 QKE (omega != 0) vs XW_pow12 vs Qiu25_MX (trig. & untrig.)
    names = [r["name"] for r in stageC]
    x = np.arange(len(names)); w = 0.21
    axes[2].bar(x - 1.5*w, [r["closures"]["QKE"]["dQ_rel"] for r in stageC], width=w, color="k", label=r"QKE ($\omega\neq 0$)")
    axes[2].bar(x - 0.5*w, [r["closures"]["XW_pow12"]["dQ_rel"] for r in stageC], width=w, color="#1f77b4", label="XW power-1/2")
    axes[2].bar(x + 0.5*w, [r["closures"]["Qiu25_MX_trig"]["dQ_rel"] for r in stageC], width=w, color="#d62728", label="Qiu25 MX (Eq. 18 trig.)")
    axes[2].bar(x + 1.5*w, [r["closures"]["Qiu25_MX_untrig"]["dQ_rel"] for r in stageC], width=w, color="#f4a582", edgecolor="#d62728", hatch="///", lw=0.6, label="Qiu25 MX (untriggered)")
    axes[2].axhline(0, color="gray", lw=0.7)
    axes[2].set_ylim(-0.27, 0.98)
    axes[2].set_xticks(x); axes[2].set_xticklabels(names, rotation=40, ha="right", fontsize=7.5)
    axes[2].set_ylabel(r"$\Delta \dot{Q} / \dot{Q}_0$")
    axes[2].set_title(r"Full $\omega\neq 0$ QKE vs. Pure-FFC Closures")
    axes[2].legend(fontsize=6.8, loc="upper left", frameon=True, framealpha=0.92)
    axes[2].grid(axis="y", alpha=0.25)
    plt.tight_layout()
    plt.savefig(FIG / "fig4_full_multiE_NO_IO.png", dpi=160)
    plt.close(fig)


def verify_corollaries_and_kernels():
    """
    Numerically verify Corollary 1.1 (exact sign-flip bifurcation C = 0) and
    Corollary 1.2 (Ye_eq threshold) for separable Phi_x = Phi_eb, map the 2D
    bifurcation boundary in (n_x/n_e, T_x/T_e), and check weak-kernel sensitivity
    (with/without kinematic sqrt and weak magnetism/recoil).
    """
    v, dv, E, dE = bc.build_grids(150, 30)
    ln_k, lp_k, qn_k, qp_k = bc.cc_kernels(E, use_kin=True, use_wm=True)
    # 1. Exact Corollary 1.1 & 1.2 verification across random (ne, neb, nx, Te, Teb, Tx)
    rng = np.random.default_rng(7)
    max_err_C = 0.0
    max_err_Ye = 0.0
    Ye_ref = 0.5
    for _ in range(30):
        ne = float(rng.uniform(0.3, 0.8))
        neb = float(rng.uniform(0.25, 0.8))
        nx = float(rng.uniform(0.15, 0.7))
        Te = float(rng.uniform(4.0, 9.0))
        Teb = float(rng.uniform(Te, 10.5))
        Tx = float(rng.uniform(4.5, 11.5))
        s2e = float(rng.uniform(0.35, 0.7))
        s2x = float(rng.uniform(0.15, 0.30))
        ic = bc.make_2f_ic(v, dv, E, dE, n=(ne, neb, nx), T=(Te, Teb, Tx), sig2=(s2e, s2x, s2x))
        _, Ip, In, G = bc.crossing_depth(ic["fe"], ic["feb"], ic["fx"], ic["fxb"], dv, dE)
        if Ip == 0 or In == 0:
            continue
        # Unit-normalized species integrals
        Phix = np.sum(ic["fx"] * dE[None, :], axis=1) / nx
        Qen = float(np.sum(ic["fe"] * qn_k[None, :] * dv * dE[None, :]))
        Qxn = float(np.sum(ic["fx"] * qn_k[None, :] * dv * dE[None, :]))
        Qebp = float(np.sum(ic["feb"] * qp_k[None, :] * dv * dE[None, :]))
        Qxp = float(np.sum(ic["fx"] * qp_k[None, :] * dv * dE[None, :]))
        C_val = ne * ((1 - Ye_ref) * Qxn + Ye_ref * (Qxp - Qebp)) - neb * (1 - Ye_ref) * Qen

        Len = float(np.sum(ic["fe"] * ln_k[None, :] * dv * dE[None, :]))
        Lxn = float(np.sum(ic["fx"] * ln_k[None, :] * dv * dE[None, :]))
        Lebp = float(np.sum(ic["feb"] * lp_k[None, :] * dv * dE[None, :]))
        Lxp = float(np.sum(ic["fx"] * lp_k[None, :] * dv * dE[None, :]))
        S_ye = (1.0 - neb / ne) + (Lxn / Len - Lxp / Lebp)

        # Pick an arbitrary random feasible s(v) satisfying sum s*G*dv = 0
        Pp = bc.survival_pow12_2f(G, v, dv)
        s = 1.0 - Pp
        M_s = float(np.sum(s * Phix * dv))
        dQ_exact = (C_val / ne) * M_s
        fe, feb, _, _ = bc.apply_2f_Pv(ic, Pp)
        o0 = bc.observables(ic["fe"], ic["feb"], v, dv, E, dE, Ye_ref=Ye_ref)
        o1 = bc.observables(fe, feb, v, dv, E, dE, Ye_ref=Ye_ref)
        max_err_C = max(max_err_C, abs((o1["Qdot"] - o0["Qdot"]) - dQ_exact) / max(1e-12, o0["Qdot"]))
        if M_s > 1e-6:
            ye_sign_ok = ((o1["Ye_eq"] - o0["Ye_eq"]) * S_ye >= -1e-14)
            assert ye_sign_ok
            ln_pred = Len + ((ne * Lxn - neb * Len) / ne) * M_s
            lp_pred = Lebp + (Lxp - Lebp) * M_s
            ye_pred = ln_pred / (ln_pred + lp_pred)
            max_err_Ye = max(max_err_Ye, abs(o1["Ye_eq"] - ye_pred))

    # 2. Weak-rate kernel sensitivity on V_DC_pure (XW_pow12 and exact bounds)
    ic_dc = bc.make_2f_ic(v, dv, E, dE, n=(0.60, 0.46, 0.40), T=(6.0, 7.5, 9.0), sig2=(0.55, 0.20, 0.20))
    _, _, _, G_dc = bc.crossing_depth(ic_dc["fe"], ic_dc["feb"], ic_dc["fx"], ic_dc["fxb"], dv, dE)
    P_dc = bc.survival_pow12_2f(G_dc, v, dv)
    fe_dc, feb_dc, _, _ = bc.apply_2f_Pv(ic_dc, P_dc)
    kernel_sens = []
    for label, uk, uw in [("kin+wm (fiducial)", True, True), ("no_kin+wm", False, True), ("kin+no_wm", True, False), ("bare_E2 (no_kin,no_wm)", False, False)]:
        o0 = bc.observables(ic_dc["fe"], ic_dc["feb"], v, dv, E, dE, 0.5, use_kin=uk, use_wm=uw)
        o1 = bc.observables(fe_dc, feb_dc, v, dv, E, dE, 0.5, use_kin=uk, use_wm=uw)
        bu = bc.compute_2f_bounds(ic_dc, 0.5, s_max=1.0, use_kin=uk, use_wm=uw)
        kernel_sens.append(dict(kernel=label, dQ_pow12=(o1["Qdot"]-o0["Qdot"])/o0["Qdot"],
                                Ye_eq0=o0["Ye_eq"], Ye_eq_pow12=o1["Ye_eq"],
                                unit_dQ_max=bu["dQ_rel_max"], unit_Ye_max=bu["Ye_eq_max"]))

    # 3. 2D Bifurcation map (C = 0 and S_ye = 0) in (L_x/L_e, T_x/T_e) for CCSN-like n_eb/n_e=0.80, T_eb/T_e=1.20
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    Tx_ratios = np.linspace(0.95, 1.80, 70)
    Lx_ratios = np.linspace(0.30, 1.50, 70)
    Te = 5.5; Teb = 1.20 * Te; ne = 1.0; neb = 0.80; Ye_r = 0.5
    C_grid = np.zeros((len(Lx_ratios), len(Tx_ratios)))
    S_grid = np.zeros_like(C_grid)
    def unit_moments(T):
        sp = bc.fd_spec(E, T); nrm = np.sum(sp * dE)
        sp /= nrm
        return (float(np.sum(sp * E * dE)), float(np.sum(sp * qn_k * dE)), float(np.sum(sp * qp_k * dE)),
                float(np.sum(sp * ln_k * dE)), float(np.sum(sp * lp_k * dE)))
    _, qen, _, len_, _ = unit_moments(Te)
    _, _, qebp, _, lebp = unit_moments(Teb)
    Qen = ne * qen; Qebp = neb * qebp; Len = ne * len_; Lebp = neb * lebp
    Ee_avg = unit_moments(Te)[0]
    for j, tr in enumerate(Tx_ratios):
        Tx = tr * Te
        Ex_avg, qxn, qxp, lxn, lxp = unit_moments(Tx)
        for i, lr in enumerate(Lx_ratios):
            # L_x / L_e = (n_x Ex_avg) / (n_e Ee_avg)
            nx = ne * lr * (Ee_avg / Ex_avg)
            Qxn = nx * qxn; Qxp = nx * qxp; Lxn = nx * lxn; Lxp = nx * lxp
            C_grid[i, j] = (ne * ((1 - Ye_r) * Qxn + Ye_r * (Qxp - Qebp)) - neb * (1 - Ye_r) * Qen) / Qen
            S_grid[i, j] = (1.0 - neb / ne) + (Lxn / Len - Lxp / Lebp)
    TT, LL = np.meshgrid(Tx_ratios, Lx_ratios)
    cf = ax.contourf(TT, LL, np.clip(C_grid, -0.8, 1.8), levels=21, cmap="RdBu")
    plt.colorbar(cf, ax=ax, label=r"Normalized $\mathcal{C} / Q_e^n$ ($\mathrm{sgn}\,\Delta\dot{Q} = \mathrm{sgn}\,\mathcal{C}$)")
    cs1 = ax.contour(TT, LL, C_grid, levels=[0.0], colors=["k"], linewidths=2.2)
    cs2 = ax.contour(TT, LL, S_grid, levels=[0.0], colors=["yellow"], linewidths=2.0, linestyles="--")
    ax.clabel(cs1, fmt=r"$\Delta\dot{Q}=0$", fontsize=9)
    ax.clabel(cs2, fmt=r"$\Delta Y_e^{\rm eq}=0$", fontsize=9)
    # Mark Akaho26 qualitative regions: high-accretion (Lx/Le~0.6, Tx/Te~1.05) vs low-accretion (Lx/Le~1.1, Tx/Te~1.35)
    ax.plot([1.05], [0.60], "rv", markersize=9, mec="k", label=r"High-$\dot{M}$ CCSN (qual. Akaho26)")
    ax.plot([1.35], [1.10], "g^", markersize=9, mec="k", label=r"Low-$\dot{M}$ CCSN (qual. Akaho26)")
    ax.set_xlabel(r"$T_{\nu_x} / T_{\nu_e}$")
    ax.set_ylabel(r"$L_{\nu_x} / L_{\nu_e}$ (single heavy flavor)")
    ax.set_title(r"Exact Analytic FFC Sign-Flip Bifurcation ($\Phi_x=\Phi_{\bar e}$, $n_{\bar e}/n_e=0.8$, $T_{\bar e}/T_e=1.2$)")
    ax.legend(fontsize=8, loc="upper right", frameon=True)
    plt.tight_layout()
    plt.savefig(FIG / "fig5_bifurcation_corollary.png", dpi=160)
    plt.close(fig)

    out = dict(max_err_C_identity=max_err_C, max_err_Ye_mobius=max_err_Ye,
               kernel_sensitivity_V_DC_pure=kernel_sens)
    (RES / "analytic_corollaries.json").write_text(json.dumps(out, indent=2))
    print(f"Corollaries verified: max_err_C={max_err_C:.2e}, max_err_Ye={max_err_Ye:.2e}")
    for k in kernel_sens:
        print(f"  kernel {k['kernel']:24s}: dQ_pow12={k['dQ_pow12']:+.4f} Ye0={k['Ye_eq0']:.4f} Ye_pow12={k['Ye_eq_pow12']:.4f} unit_dQ_max={k['unit_dQ_max']:+.4f}")


def main():
    stageA = json.loads((RES / "stage_A_2f_pure.json").read_text())
    fig1_bounds_and_closures(stageA)
    fig2_nonsep_and_profiles(stageA)
    if (RES / "stage_B_3f_pure.json").exists():
        fig3_3flavor(json.loads((RES / "stage_B_3f_pure.json").read_text()))
    if (RES / "stage_C_2f_full.json").exists():
        fig4_multiE_full(json.loads((RES / "stage_C_2f_full.json").read_text()))
    verify_corollaries_and_kernels()
    print(f"Figures saved to {FIG}/")


if __name__ == "__main__":
    main()
