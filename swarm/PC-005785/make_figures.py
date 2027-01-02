"""
Publication figures for PC-005785 (reads partA_results.json and partB_results.json):
  - fig1_heating_partition.png (Howes10 recovery + Gorbunov25 theta_e & beta_i bridge)
  - fig2_riaf_2d_map.png (2D (beta_i, sigma_i) heating partition + superluminal boundary)
  - fig3_collisionless_equilibration.png (Anisotropy transfer vs Sgr A*/M87* Coulomb & Omega_in)
  - fig4_slow_mode_damping.png (Corrected aperiodic compressive slow mode TTD share & FLR scan)
"""
import os, json, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from run_partA_heating import (
    SCRIPT_DIR, OUT_JSON as PARTA_JSON, MU_PE, howes2010, analytic_slow_mode_ttd_fe
)

PARTB_JSON = os.path.join(SCRIPT_DIR, "partB_results.json")


def make_all_figures(dataA, dataB):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})

    # --- Figure 1: Gorbunov+25 bridge (theta_e sweep + beta_i sweep vs Howes10 & Kawazura20) ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    sw_th = dataA["gorbunov2025_bridge"]["theta_e_sweep_beta10"]
    ths = [r["theta_e"] for r in sw_th]
    qs = [r["Qi_over_Qe"] for r in sw_th]
    qg = [r["Gorbunov2025_Eq8"] for r in sw_th]
    ax1.loglog(ths, qs, "o-", lw=2.2, color="#1f77b4", label="Exact Rel. Vlasov-Maxwell Cascade")
    ax1.loglog(ths, qg, "s--", lw=1.8, color="#d62728", label=r"Gorbunov+25 Eq. (8) (modeled $\rho_i/\rho_e$)")
    ax1.axhline(howes2010(10.0, 1.0), color="k", ls=":", lw=1.5, label="Howes (2010) nonrel (8.63)")
    ax1.axvline(19.1266, color="gray", ls="-.", alpha=0.7)
    ax1.text(16.5, 5.8, r"Ref. $\theta_e=19.1$" + "\n" + r"($\theta_i=1/96$)", ha="right", fontsize=8.3, color="0.3")
    ax1.set_xlabel(r"Electron temperature $\theta_e = T_e/(m_e c^2)$")
    ax1.set_ylabel(r"Heating ratio $Q_i / Q_e$")
    ax1.set_title(r"(a) Relativistic Electron Drop at $\beta_i=10,\, T_i/T_e=1$")
    ax1.legend(fontsize=8.2, loc="lower left")

    sw_b = dataA["gorbunov2025_bridge"]["beta_sweep_theta_e19"]
    bs = [r["beta_i"] for r in sw_b]
    ax2.loglog(bs, [r["Qi_over_Qe"] for r in sw_b], "o-", lw=2.2, color="#1f77b4", label=r"Rel. Vlasov-Maxwell ($\theta_e=19.1$)")
    nr1 = [r for r in dataA["benchmarks"]["nonrel_howes_comparison"] if abs(r["TiTe"] - 1.0) < 0.01]
    ax2.loglog([r["beta_i"] for r in nr1], [max(r["Qi_over_Qe"], 1e-5) for r in nr1], "^--", lw=1.6, color="#2ca02c", label=r"Nonrel Limit ($\theta_e\ll 1$, our solver)")
    b_fine = np.geomspace(0.1, 30.0, 100)
    ax2.loglog(b_fine, [max(howes2010(b, 1.0), 1e-5) for b in b_fine], "k:", lw=1.5, label="Howes (2010) Eq. (3)")
    ax2.loglog(bs, [r["Gorbunov2025_Eq8"] for r in sw_b], "s--", lw=1.8, color="#d62728", label=r"Gorbunov+25 Eq. (8) (modeled $\rho_i/\rho_e$)")
    ax2.set_ylim(1e-4, 60)
    ax2.set_xlabel(r"Ion plasma beta $\beta_i$")
    ax2.set_ylabel(r"Heating ratio $Q_i / Q_e$")
    ax2.set_title(r"(b) $\beta_i$ Scaling: Nonrelativistic vs Semirelativistic ($T_i=T_e$)")
    ax2.legend(fontsize=8.0, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(SCRIPT_DIR, "fig1_heating_partition.png"), dpi=160)
    plt.close(fig)

    # --- Figure 2: Opposite-sign sigma_i dependence across (beta_i, sigma_i) + light-cone transition ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    grid = dataA["riaf_2d3d_grid"]
    colors = {0.1: "#1f77b4", 0.3: "#ff7f0e", 1.0: "#2ca02c", 3.0: "#d62728", 10.0: "#9467bd"}
    for bi in [0.1, 0.3, 1.0, 3.0, 10.0]:
        pts = sorted([r for r in grid if abs(r["TiTe"] - 1.0) < 0.01 and abs(r["beta_i"] - bi) < 1e-3], key=lambda x: x["sigma_i"])
        sigs = [r["sigma_i"] for r in pts]
        fes = [r["f_e"] for r in pts]
        ax1.semilogx(sigs, fes, "o-", lw=2.0, color=colors[bi], label=rf"$\beta_i={bi}$")
        # Mark superluminal points with star
        sup = [r for r in pts if r["hit_superluminal"]]
        if sup:
            ax1.semilogx([r["sigma_i"] for r in sup], [r["f_e"] for r in sup], "*", ms=9, color=colors[bi], mec="k", mew=0.6)
    ax1.set_xlabel(r"Ion magnetization $\sigma_i = B_0^2/(4\pi n m_i c^2)$")
    ax1.set_ylabel(r"Electron heating fraction $f_e = Q_e / (Q_i + Q_e)$")
    ax1.set_title(r"(a) Opposite-Sign $\sigma_i$ Dependence ($T_i/T_e=1$; $\star$=superluminal KAW)")
    ax1.set_ylim(-0.02, 1.05)
    ax1.legend(fontsize=8.5, loc="center left")

    for bi in [0.1, 0.3, 1.0, 3.0, 10.0]:
        pts = sorted([r for r in grid if abs(r["TiTe"] - 10.0) < 0.01 and abs(r["beta_i"] - bi) < 1e-3], key=lambda x: x["sigma_i"])
        sigs = [r["sigma_i"] for r in pts]
        fes = [r["f_e"] for r in pts]
        ax2.semilogx(sigs, fes, "o-", lw=2.0, color=colors[bi], label=rf"$\beta_i={bi}$")
        sup = [r for r in pts if r["hit_superluminal"]]
        if sup:
            ax2.semilogx([r["sigma_i"] for r in sup], [r["f_e"] for r in sup], "*", ms=9, color=colors[bi], mec="k", mew=0.6)
    ax2.set_xlabel(r"Ion magnetization $\sigma_i = B_0^2/(4\pi n m_i c^2)$")
    ax2.set_ylabel(r"Electron heating fraction $f_e = Q_e / (Q_i + Q_e)$")
    ax2.set_title(r"(b) Two-Temperature RIAF ($T_i/T_e=10$; $\star$=superluminal KAW)")
    ax2.set_ylim(-0.02, 1.05)
    ax2.legend(fontsize=8.5, loc="center left")
    fig.tight_layout()
    fig.savefig(os.path.join(SCRIPT_DIR, "fig2_riaf_2d_map.png"), dpi=160)
    plt.close(fig)

    # --- Figure 3: Collective collisionless equilibration nu_aniso vs Sgr A* & M87* Coulomb & Omega_in ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.2))
    gB = dataB["instability_equilibration_grid"]
    sig_cols = {1e-4: "#1f77b4", 1e-2: "#ff7f0e", 0.1: "#d62728"}
    for sig in [1e-4, 1e-2, 0.1]:
        pts = sorted([r for r in gB if abs(r["TiTe"] - 10.0) < 0.01 and abs(r["sigma_i"] - sig) < 1e-6], key=lambda x: x["beta_i"])
        bs = [r["beta_i"] for r in pts]
        # Lower-threshold branch conditional work (open circles, solid) & resonant (filled circles for nonzero Mirror)
        ax1.loglog(bs, [max(r["nu_aniso_low_work_over_Omin"], 1e-8) for r in pts],
                   "o-", lw=1.7, ms=5.2, mfc="white", mew=1.3, color=sig_cols[sig])
        res_pts = [r for r in pts if r["nu_aniso_low_res_over_Omin"] > 0]
        if res_pts:
            ax1.loglog([r["beta_i"] for r in res_pts], [r["nu_aniso_low_res_over_Omin"] for r in res_pts],
                       "o", ms=5.2, color=sig_cols[sig])
        # Oblique 30 deg EMIC: resonant (filled squares, dashed) and conditional work (open squares, thin dashed)
        obl_pts = [r for r in pts if r["nu_aniso_obl30_work_over_Omin"] > 0]
        if obl_pts:
            ax1.loglog([r["beta_i"] for r in obl_pts], [r["nu_aniso_obl30_work_over_Omin"] for r in obl_pts],
                       "s--", lw=1.0, ms=4.5, mfc="white", mew=1.1, alpha=0.75, color=sig_cols[sig])
            ax1.loglog([r["beta_i"] for r in obl_pts], [r["nu_aniso_obl30_res_over_Omin"] for r in obl_pts],
                       "s--", lw=1.5, ms=4.6, alpha=0.92, color=sig_cols[sig])
        ax1.loglog(bs, [r["nu_Coul_M87_over_Omin"] for r in pts], "-.", lw=1.15, alpha=0.82, color=sig_cols[sig])
        ax1.loglog(bs, [r["nu_Coul_SgrA_over_Omin"] for r in pts], ":", lw=1.15, alpha=0.82, color=sig_cols[sig])
    ax1.axhline(1.0, color="k", ls="--", lw=1.5)
    legend_handles = [
        Line2D([0], [0], color="#1f77b4", lw=2.0, label=r"$\sigma_i = 10^{-4}$"),
        Line2D([0], [0], color="#ff7f0e", lw=2.0, label=r"$\sigma_i = 10^{-2}$"),
        Line2D([0], [0], color="#d62728", lw=2.0, label=r"$\sigma_i = 10^{-1}$"),
        Line2D([0], [0], color="0.25", marker="o", mfc="white", ls="-", lw=1.5, ms=4.8, label="Lower-thresh. work (EMIC/Mir)"),
        Line2D([0], [0], color="0.25", marker="o", ls="none", ms=4.8, label=r"Lower-thresh. resonant (Mir; EMIC$_\parallel$=0)"),
        Line2D([0], [0], color="0.25", marker="s", mfc="white", ls="--", lw=1.0, ms=4.4, label=r"Oblique EMIC $30^\circ$ work"),
        Line2D([0], [0], color="0.25", marker="s", ls="--", lw=1.5, ms=4.4, label=r"Oblique EMIC $30^\circ$ resonant"),
        Line2D([0], [0], color="0.25", ls="-.", lw=1.2, label=r"Coulomb M87* ($\dot{m}=10^{-6}$)"),
        Line2D([0], [0], color="0.25", ls=":", lw=1.2, label=r"Coulomb Sgr A* ($\dot{m}=10^{-8}$)"),
        Line2D([0], [0], color="k", ls="--", lw=1.5, label=r"Inflow ($\nu/\Omega_{\rm in}=1$)"),
    ]
    ax1.set_xlabel(r"Ion plasma beta $\beta_i$")
    ax1.set_ylabel(r"Rate / Inflow ($\nu_{i\to e}/\Omega_{\rm in}$, rel. $u_i^{\rm rel}$)")
    ax1.set_title(r"(a) Growing-Wave Work vs Resonant Heating ($T_i/T_e=10$)", fontsize=10.1)
    ax1.set_ylim(2e-9, 25)
    ax1.legend(handles=legend_handles, fontsize=6.6, loc="lower left", ncol=2, framealpha=0.94)

    # Panel (b): Oblique-EMIC (30 deg) & Mirror: total work eta_e (open) vs resonant eta_{e,res} (filled)
    for tau, col in [(1.0, "#d62728"), (3.0, "#ff7f0e"), (10.0, "#2ca02c"), (30.0, "#1f77b4")]:
        pts15 = sorted([r for r in gB if abs(r["beta_i"] - 1.5) < 0.01 and abs(r["TiTe"] - tau) < 0.01 and r["emic_obl30"]], key=lambda x: x["sigma_i"])
        if len(pts15) >= 2:
            ax2.loglog([r["sigma_i"] for r in pts15], [max(r["emic_obl30"]["eta_e"], 1e-4) for r in pts15],
                       "o-", lw=1.2, ms=4.8, mfc="white", mew=1.2, alpha=0.8, color=col)
            ax2.loglog([r["sigma_i"] for r in pts15], [max(r["emic_obl30"]["eta_e_res"], 1e-4) for r in pts15],
                       "o-", lw=1.9, ms=5.0, color=col, label=rf"EMIC $30^\circ$, $T_i/T_e={int(tau)}$ ($\beta_i=1.5$)")
        pts5 = sorted([r for r in gB if abs(r["beta_i"] - 5.0) < 0.01 and abs(r["TiTe"] - tau) < 0.01 and r["mirror"]], key=lambda x: x["sigma_i"])
        if len(pts5) >= 2:
            ax2.loglog([r["sigma_i"] for r in pts5], [max(r["mirror"]["eta_e"], 1e-4) for r in pts5],
                       "s--", lw=1.0, ms=4.3, mfc="white", mew=1.1, alpha=0.7, color=col)
            ax2.loglog([r["sigma_i"] for r in pts5], [max(r["mirror"]["eta_e_res"], 1e-4) for r in pts5],
                       "s--", lw=1.5, ms=4.5, alpha=0.9, color=col)
    ax2.set_xlabel(r"Ion magnetization $\sigma_i$")
    ax2.set_ylabel(r"Transfer fraction: total work $\eta_e$ (open) vs resonant $\eta_{e,\rm res}$ (filled)")
    ax2.set_title(r"(b) Work vs Resonant Transfer: EMIC $30^\circ$ (solid) & Mirror (dashed)", fontsize=10.1)
    ax2.set_ylim(1e-4, 1.0)
    ax2.legend(fontsize=7.6, loc="upper left")
    fig.tight_layout(w_pad=2.4)
    fig.savefig(os.path.join(SCRIPT_DIR, "fig3_collisionless_equilibration.png"), dpi=160)
    plt.close(fig)

    # --- Figure 4: Corrected Aperiodic Compressive Slow Mode (TTD electron share & FLR scan) ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6))
    sm = dataA["slow_mode_partition"]
    th_grid = np.geomspace(1e-3, 45.0, 200)
    tau_styles = [(1.0, "#1f77b4", "o"), (3.0, "#ff7f0e", "s"), (10.0, "#2ca02c", "^")]
    for tau, col, mk in tau_styles:
        ana_curve = [analytic_slow_mode_ttd_fe(th * tau / MU_PE, th, tau)[0] for th in th_grid]
        ax1.semilogx(th_grid, ana_curve, "-", lw=1.8, color=col, alpha=0.85)
        pts = sorted([r for r in sm if abs(r["TiTe"] - tau) < 0.01 and abs(r["beta_i"] - 10.0) < 0.01], key=lambda x: x["theta_e"])
        ax1.semilogx([r["theta_e"] for r in pts], [r["f_e_slow_ttd"] for r in pts], mk, ms=6.2, color=col,
                     label=rf"$T_i/T_e={int(tau)}$ ($\omega_r\to 0^+$ & analytic)")
        if abs(tau - 1.0) < 0.01 and all("f_e_slow_ttd_wA" in r for r in pts):
            ax1.semilogx([r["theta_e"] for r in pts], [r["f_e_slow_ttd_wA"] for r in pts], "x", ms=6.5, mew=1.6,
                         color="#d62728", label=r"$T_i/T_e=1$ at $\omega_r = k_\parallel v_A$")
    ax1.axhline(0.5, color="0.4", ls="--", lw=1.2, label="Equal heating ($f_{e,S}=0.5$)")
    ax1.axvline(19.1266, color="gray", ls="-.", alpha=0.7)
    ax1.text(15.5, 0.41, r"Ref. $\theta_e=19.1$" + "\n" + r"($\theta_i=1/96$)", ha="right", fontsize=8.2, color="0.3")
    ax1.set_xlabel(r"Electron temperature $\theta_e = T_e/(m_e c^2)$")
    ax1.set_ylabel(r"Linear slow-mode electron TTD share $f_{e,S}^{\rm TTD}$")
    ax1.set_title(r"(a) Aperiodic Slow Mode Remains Ion-Dominated ($\beta_i=10$)", fontsize=10.2)
    ax1.set_ylim(-0.01, 0.56)
    ax1.legend(fontsize=7.8, loc="upper left", framealpha=0.92)

    kp_scan = dataA.get("slow_mode_kperp_scan", [])
    for th_val, col, lbl in [(1e-3, "#2ca02c", r"$\theta_e=10^{-3}$ (nonrel)"), (19.1266, "#1f77b4", r"$\theta_e=19.13$ (ref.)")]:
        pts = sorted([r for r in kp_scan if abs(r["theta_e"] - th_val) < 1e-3 and r["kperp_rhoi"] <= 1.05], key=lambda x: x["kperp_rhoi"])
        kps = [r["kperp_rhoi"] for r in pts]
        ax2.semilogx(kps, [r["f_e_slow_ttd"] for r in pts], "o-", lw=2.0, color=col, label=lbl + r" ($f_{e,S}^{\rm TTD}$)")
        ax2.semilogx(kps, [abs(r["w_over_kpar_vti"][1]) for r in pts], "s--", lw=1.4, ms=4.5, alpha=0.8, color=col,
                     label=lbl + r" ($|\gamma|/(k_\parallel v_{ti})$)")
    ax2.axhline(0.5, color="0.4", ls="--", lw=1.2)
    ax2.set_xlabel(r"Perpendicular wavenumber $k_\perp \rho_i$")
    ax2.set_ylabel(r"$f_{e,S}^{\rm TTD}$ (solid) and $|\gamma|/(k_\parallel v_{ti})$ (dashed)")
    ax2.set_title(r"(b) Ion-FLR Scan of Aperiodic Slow Mode ($\beta_i=10, T_i=T_e$)", fontsize=10.2)
    ax2.set_ylim(-0.01, 0.56)
    ax2.legend(fontsize=7.5, loc="upper left", framealpha=0.92)
    fig.tight_layout(w_pad=2.2)
    fig.savefig(os.path.join(SCRIPT_DIR, "fig4_slow_mode_damping.png"), dpi=160)
    plt.close(fig)
    print("Saved 4 figures in", SCRIPT_DIR)


if __name__ == "__main__":
    dataA = json.load(open(PARTA_JSON))
    dataB = json.load(open(PARTB_JSON))

    print("=== Checking EMIC Parallel vs Oblique30 & Resonant Transfer at beta_i=1.5 ===")
    for r in dataB["instability_equilibration_grid"]:
        if abs(r["beta_i"] - 1.5) < 0.01 and r["TiTe"] in [1.0, 10.0, 30.0]:
            ep = r["emic_par"]; eo = r["emic_obl30"]
            print(f"  Ti/Te={r['TiTe']:4.1f} sig={r['sigma_i']:.0e} th_e={r['theta_e']:6.2f} | par: eta={ep['eta_e']:.4f} (res={ep['eta_e_res']:.4f}, p={ep['poynt']:.1e}) | obl30: eta={eo['eta_e']:.4f} (res={eo['eta_e_res']:.4f}, p={eo['poynt']:.1e})" if (ep and eo) else f"  Ti/Te={r['TiTe']} sig={r['sigma_i']}: None")

    make_all_figures(dataA, dataB)
