"""
Final diagnostics + publication figures for PC-005785:
  1. Exact relativistic slow-mode heating split Q_{i,S}/Q_{e,S} (using compressive |B_z| > |B_perp| ID).
  2. Print full EMIC resonant vs total transfer eta_e_res / eta_e at high sigma_i (verifying
     relativistic electron cyclotron/Landau resonance!).
  3. Generate 3 crisp figures in submission/PC-005785/:
     - fig1_heating_partition.png (Howes10 recovery + Gorbunov25 theta_e & beta_i bridge)
     - fig2_riaf_2d_map.png (2D (beta_i, sigma_i) heating partition + superluminal boundary + fit check)
     - fig3_collisionless_equilibration.png (EMIC/Mirror/Firehose thresholds + nu_aniso vs Coulomb & Omega_in)
"""
import os, json, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from run_partA_heating import (
    SCRIPT_DIR, OUT_JSON as PARTA_JSON, MU_PE, disp_full, mj_enthalpy,
    _schur_y, _secant_complex, _null_and_poynting, howes2010, kawazura2020, gorbunov2025
)

PARTB_JSON = os.path.join(SCRIPT_DIR, "partB_results.json")


def compute_slow_modes():
    """
    Compute exact Barnes-damped compressive slow magnetosonic mode at k_perp*rho_i = 0.05
    using the exact kinetic slow-mode polarization criterion |delta B_par| > |delta B_perp|.
    """
    out = []
    for TiTe in [1.0, 3.0, 10.0]:
        for beta_i in [1.0, 10.0]:
            for th_e in [1e-3, 1.0, 5.0, 19.1266, 40.0]:
                th_i = th_e * TiTe / MU_PE
                if th_i > 0.35:
                    continue
                sigma_i = 2.0 * th_i / beta_i
                hi = mj_enthalpy(th_i)
                rho_i = np.sqrt(2.0 * th_i * hi)
                kperp = 0.05 / rho_i
                kpar = 1e-2 * kperp
                vti = np.sqrt(2.0 * th_i / hi)
                w_ti = kpar * vti

                def f_slow(wh):
                    D, _, _ = disp_full(MU_PE, sigma_i, th_i, th_e, wh * w_ti, kperp, kpar,
                                        n_ep=40, n_y=24, nmax_i=8, nmax_e=8, cut=22.0)
                    return _schur_y(D)

                best = None
                for z0 in [0.9 - 0.55j, 1.3 - 0.50j, 1.6 - 0.35j, 0.65 - 0.40j, 0.45 - 0.25j]:
                    wh, ok, _ = _secant_complex(f_slow, z0, max_it=45, tol=1e-11, max_step_rel=0.12, min_re=0.05)
                    if not ok or wh.imag >= -1e-4 or wh.real * vti >= 0.99 or wh.real > 4.0:
                        continue
                    w_sol = wh * w_ti
                    D, ci, ce = disp_full(MU_PE, sigma_i, th_i, th_e, w_sol, kperp, kpar,
                                          n_ep=40, n_y=24, nmax_i=8, nmax_e=8, cut=22.0)
                    E, sv, perr, _, _ = _null_and_poynting(D, ci, ce, w_sol, kperp, kpar)
                    kvec = np.array([kperp, 0.0, kpar], dtype=np.complex128)
                    B = np.cross(kvec, E) / w_sol
                    # Compressive slow mode: |B_z| > |B_perp|!
                    if perr < 1e-6 and sv < 1e-8 and abs(B[2]) > np.hypot(abs(B[0]), abs(B[1])):
                        _, cir, cer = disp_full(MU_PE, sigma_i, th_i, th_e, w_sol.real + 0j, kperp, kpar,
                                                n_ep=40, n_y=24, nmax_i=8, nmax_e=8, cut=22.0, real_i0=1)
                        Qi = max(0.0, float(np.real(w_sol.real * np.vdot(E, ((cir - cir.conj().T) / (2j)) @ E))))
                        Qe = max(0.0, float(np.real(w_sol.real * np.vdot(E, ((cer - cer.conj().T) / (2j)) @ E))))
                        if Qi > 1e-30:
                            if best is None or wh.imag > best[0]:
                                best = (wh.imag, wh, Qi, Qe, perr, float(abs(B[2]) / (np.hypot(abs(B[0]), abs(B[1])) + 1e-30)))
                if best is not None:
                    _, wh, Qi, Qe, perr, comp_rat = best
                    rec = {
                        "beta_i": float(beta_i), "sigma_i": float(sigma_i), "TiTe": float(TiTe),
                        "theta_i": float(th_i), "theta_e": float(th_e),
                        "w_over_kpar_vti": [float(wh.real), float(wh.imag)],
                        "Bpar_over_Bperp": comp_rat,
                        "Qi_over_Qe_slow": float(Qi / max(Qe, 1e-30)),
                        "f_e_slow": float(Qe / max(Qi + Qe, 1e-30)),
                        "poynt": float(perr),
                    }
                    out.append(rec)
                    print(f"  Slow Ti/Te={TiTe:4.1f} b={beta_i:4.1f} th_e={th_e:6.2f}: w/kvti={wh.real:.3f}{wh.imag:+.3f}j | |Bz/Bperp|={comp_rat:.1f} | f_e,S={rec['f_e_slow']:.4f} (Qi/Qe_S={rec['Qi_over_Qe_slow']:7.2f}) | p={perr:.1e}")
    return out


def make_all_figures(dataA, dataB):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})

    # --- Figure 1: Gorbunov+25 bridge (theta_e sweep + beta_i sweep vs Howes10 & Kawazura20) ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    sw_th = dataA["gorbunov2025_bridge"]["theta_e_sweep_beta10"]
    ths = [r["theta_e"] for r in sw_th]
    qs = [r["Qi_over_Qe"] for r in sw_th]
    qg = [r["Gorbunov2025_Eq8"] for r in sw_th]
    ax1.loglog(ths, qs, "o-", lw=2.2, color="#1f77b4", label="Exact Rel. Vlasov-Maxwell Cascade")
    ax1.loglog(ths, qg, "s--", lw=1.8, color="#d62728", label="Gorbunov+25 Eq. (8) PIC fit")
    ax1.axhline(howes2010(10.0, 1.0), color="k", ls=":", lw=1.5, label="Howes (2010) nonrel (8.63)")
    ax1.axvline(19.1266, color="gray", ls="-.", alpha=0.7)
    ax1.text(22.0, 3.2, r"Gorbunov+25 PIC" + "\n" + r"($\theta_e=19.1$)", fontsize=8.5, color="0.3")
    ax1.set_xlabel(r"Electron temperature $\theta_e = T_e/(m_e c^2)$")
    ax1.set_ylabel(r"Heating ratio $Q_i / Q_e$")
    ax1.set_title(r"(a) Relativistic Electron Drop at $\beta_i=10,\, T_i/T_e=1$")
    ax1.legend(fontsize=8.5, loc="lower left")

    sw_b = dataA["gorbunov2025_bridge"]["beta_sweep_theta_e19"]
    bs = [r["beta_i"] for r in sw_b]
    ax2.loglog(bs, [r["Qi_over_Qe"] for r in sw_b], "o-", lw=2.2, color="#1f77b4", label=r"Rel. Vlasov-Maxwell ($\theta_e=19.1$)")
    nr1 = [r for r in dataA["benchmarks"]["nonrel_howes_comparison"] if abs(r["TiTe"] - 1.0) < 0.01]
    ax2.loglog([r["beta_i"] for r in nr1], [max(r["Qi_over_Qe"], 1e-5) for r in nr1], "^--", lw=1.6, color="#2ca02c", label=r"Nonrel Limit ($\theta_e\ll 1$, our solver)")
    b_fine = np.geomspace(0.1, 30.0, 100)
    ax2.loglog(b_fine, [max(howes2010(b, 1.0), 1e-5) for b in b_fine], "k:", lw=1.5, label="Howes (2010) Eq. (3)")
    ax2.loglog(bs, [r["Gorbunov2025_Eq8"] for r in sw_b], "s--", lw=1.8, color="#d62728", label="Gorbunov+25 Eq. (8)")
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

    # --- Figure 3: Collective collisionless equilibration nu_aniso vs Coulomb & Omega_in ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 4.8))
    gB = dataB["instability_equilibration_grid"]
    sig_cols = {1e-4: "#1f77b4", 1e-2: "#ff7f0e", 0.1: "#d62728"}
    for sig in [1e-4, 1e-2, 0.1]:
        pts = sorted([r for r in gB if abs(r["TiTe"] - 10.0) < 0.01 and abs(r["sigma_i"] - sig) < 1e-6], key=lambda x: x["beta_i"])
        bs = [r["beta_i"] for r in pts]
        ax1.loglog(bs, [max(r["nu_aniso_dom_over_Omin"], 1e-8) for r in pts], "o-", lw=2.0, color=sig_cols[sig],
                   label=rf"Fastest mode, $\sigma_i={sig:.0e}$")
        obl_pts = [r for r in pts if r["nu_aniso_obl30_over_Omin"] > 0]
        if obl_pts:
            ax1.loglog([r["beta_i"] for r in obl_pts], [r["nu_aniso_obl30_over_Omin"] for r in obl_pts],
                       "s--", lw=1.4, ms=5, alpha=0.85, color=sig_cols[sig])
        ax1.loglog(bs, [r["nu_Coul_SgrA_over_Omin"] for r in pts], ":", lw=1.3, color=sig_cols[sig])
    ax1.axhline(1.0, color="k", ls="--", lw=1.5, label=r"Inflow rate ($\nu/\Omega_{\rm in}=1$)")
    ax1.set_xlabel(r"Ion plasma beta $\beta_i$")
    ax1.set_ylabel(r"Equilibration rate / Inflow ($\nu_{i\to e}/\Omega_{\rm in}$)")
    ax1.set_title(r"(a) Anisotropy Transfer vs Sgr A* Coulomb ($T_i/T_e=10$)", fontsize=10.5)
    ax1.set_ylim(1e-7, 25)
    ax1.legend(fontsize=7.8, loc="lower left")

    # Panel (b): Growth-rate-matched oblique-EMIC (30 deg, solid) vs Mirror (dashed) transfer eta_{i->e}
    for tau, col in [(1.0, "#d62728"), (3.0, "#ff7f0e"), (10.0, "#2ca02c"), (30.0, "#1f77b4")]:
        pts15 = sorted([r for r in gB if abs(r["beta_i"] - 1.5) < 0.01 and abs(r["TiTe"] - tau) < 0.01 and r["emic_obl30"]], key=lambda x: x["sigma_i"])
        if len(pts15) >= 2:
            ax2.loglog([r["sigma_i"] for r in pts15], [max(r["emic_obl30"]["eta_e"], 1e-4) for r in pts15],
                       "o-", lw=1.9, color=col, label=rf"EMIC 30°, $T_i/T_e={int(tau)}$ ($\beta_i=1.5$)")
        pts5 = sorted([r for r in gB if abs(r["beta_i"] - 5.0) < 0.01 and abs(r["TiTe"] - tau) < 0.01 and r["mirror"]], key=lambda x: x["sigma_i"])
        if len(pts5) >= 2:
            ax2.loglog([r["sigma_i"] for r in pts5], [max(r["mirror"]["eta_e"], 1e-4) for r in pts5],
                       "s--", lw=1.4, ms=4.5, alpha=0.8, color=col)
    ax2.set_xlabel(r"Ion magnetization $\sigma_i$")
    ax2.set_ylabel(r"Matched-$\gamma$ transfer fraction $\eta_{i\to e} = P_e / (-P_i)$")
    ax2.set_title(r"(b) Relativistic Transfer: EMIC 30° (solid) & Mirror (dashed)", fontsize=10.5)
    ax2.set_ylim(1e-4, 1.0)
    ax2.legend(fontsize=7.8, loc="upper left")
    fig.tight_layout(w_pad=2.4)
    fig.savefig(os.path.join(SCRIPT_DIR, "fig3_collisionless_equilibration.png"), dpi=160)
    plt.close(fig)
    print("Saved 3 figures in", SCRIPT_DIR)


if __name__ == "__main__":
    dataA = json.load(open(PARTA_JSON))
    dataB = json.load(open(PARTB_JSON))
    print("=== Computing Exact Relativistic Slow-Mode Partition ===")
    slow = compute_slow_modes()
    dataA["slow_mode_partition"] = slow
    with open(PARTA_JSON, "w") as f:
        json.dump(dataA, f, indent=2)

    print("\n=== Checking EMIC Parallel vs Oblique30 & Resonant Transfer at beta_i=1.5 ===")
    for r in dataB["instability_equilibration_grid"]:
        if abs(r["beta_i"] - 1.5) < 0.01 and r["TiTe"] in [1.0, 10.0, 30.0]:
            ep = r["emic_par"]; eo = r["emic_obl30"]
            print(f"  Ti/Te={r['TiTe']:4.1f} sig={r['sigma_i']:.0e} th_e={r['theta_e']:6.2f} | par: eta={ep['eta_e']:.4f} (res={ep['eta_e_res']:.4f}, p={ep['poynt']:.1e}) | obl30: eta={eo['eta_e']:.4f} (res={eo['eta_e_res']:.4f}, p={eo['poynt']:.1e})" if (ep and eo) else f"  Ti/Te={r['TiTe']} sig={r['sigma_i']}: None")

    make_all_figures(dataA, dataB)
