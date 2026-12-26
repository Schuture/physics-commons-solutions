"""Generate publication-quality diagnostic figures for PC-006999 from saved JSON data."""
from __future__ import annotations

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")
FIG_DIR = os.path.join(SCRIPT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
    "lines.linewidth": 1.8,
})


def load_json(name):
    return json.load(open(os.path.join(DATA_DIR, name)))


def make_fig1():
    p = load_json("production_benchmarks.json")
    u = np.array(p["u_mid"])
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2), sharex=True)
    for col, dv_key in enumerate(["dv=-0.5", "dv=-0.7"]):
        rec = p["ablation_z0"][dv_key]
        # Top row: Lagrangian EST voids (PM_adv vs T0, T2, T4, T7, T7+d2)
        ax = axes[0, col]
        pm_a = np.array(rec["pm_adv"]); sem_a = np.array(rec["pm_adv_sem"])
        pm_f = np.array(rec["pm_fix"]); sem_f = np.array(rec["pm_fix_sem"])
        ax.errorbar(u, pm_a, yerr=sem_a, fmt="ko", ms=4.5, capsize=2, label=f"PM advected (N={rec['lag_n_voids']})")
        ax.errorbar(u, pm_f, yerr=sem_f, fmt="s", color="0.5", ms=3.5, capsize=2, label="PM fixed center")
        ax.plot(u, rec["T0_lin"], ":", color="C7", lw=1.2, label="T0: Linear")
        ax.plot(u, rec["T2_ss"], "--", color="C4", lw=1.3, label="T2: EST single-stream")
        ax.plot(u, rec["T4_cgmse_sph"], "-.", color="C1", label="T4: CGMSE (sph)")
        ax.plot(u, rec["T7_ecgmse_lag"], "-", color="C0", label="T7: E-CGMSE (ell)")
        ax.plot(u, rec["T7_ecgmse_lag_d2"], "-", color="C3", lw=2.2, label=r"T7+$\delta_2$ (ell+motion)")
        ax.axhline(0, color="k", lw=0.6, alpha=0.4)
        ax.set_ylim(-1.05, 0.35 if dv_key == "dv=-0.5" else 0.15)
        ax.set_title(rf"Lagrangian EST voids, $\delta_v={rec['dv']}$, $\langle R_v\rangle={rec['lag_mean_Rv']}\,h^{{-1}}\mathrm{{Mpc}}$")
        ax.set_ylabel(r"$\delta_m(r)$")
        if col == 0:
            ax.legend(loc="lower right", ncol=2, frameon=True, framealpha=0.9)
        else:
            ax.text(0.97, 0.06, f"RMSE(T7 vs fix) = {rec['rmse_lag_fix']['T7']:.3f}\nRMSE(T7+$\\delta_2$ vs adv) = {rec['rmse_lag_adv']['T7_d2']:.3f}",
                    transform=ax.transAxes, ha="right", va="bottom", fontsize=8.5,
                    bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.9))

        # Bottom row: Eulerian BD16 / Pylians3 SU voids
        ax = axes[1, col]
        bd = np.array(rec["eul_bd16"]); sem_b = np.array(rec["eul_bd16_sem"])
        ax.errorbar(u, bd, yerr=sem_b, fmt="ko", ms=4.5, capsize=2, label=f"PM BD16/Pylians3 (N={rec['eul_n_voids']})")
        ax.plot(u, rec["eul_T7"], "-.", color="C0", label="T7: E-CGMSE (Lag)")
        ax.plot(u, rec["eul_T7_d2"], ":", color="C1", label=r"T7+$\delta_2$")
        if "eul_T8_mc_err" in rec:
            ax.errorbar(u, rec["eul_T8"], yerr=rec["eul_T8_mc_err"], fmt="-", color="C2", lw=2.2, capsize=1.5, elinewidth=0.9, label="T8: E-CGMSE (Eul sel.)")
        else:
            ax.plot(u, rec["eul_T8"], "-", color="C2", lw=2.2, label="T8: E-CGMSE (Eul sel.)")
        ax.plot(u, rec["eul_T8_d2"], "--", color="C3", label=r"T8+$\delta_2$")
        ax.axhline(0, color="k", lw=0.6, alpha=0.4)
        ax.set_ylim(-1.05, 0.30 if dv_key == "dv=-0.5" else 0.12)
        ax.set_title(rf"Eulerian BD16 SU voids, $\delta_v={rec['dv']}$, $\langle R_v\rangle={rec['eul_mean_Rv']}\,h^{{-1}}\mathrm{{Mpc}}$")
        ax.set_xlabel(r"$r / R_v$")
        ax.set_ylabel(r"$\delta_m(r)$")
        ax.text(0.97, 0.06, f"RMSE(T8) = {rec['rmse_eul_bd16']['T8']:.3f}\nRMSE(T8+$\\delta_2$) = {rec['rmse_eul_bd16']['T8_d2']:.3f}",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=8.5,
                bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.9))
        if col == 0:
            ax.legend(loc="upper left", frameon=True, framealpha=0.9)

    fig.suptitle(r"PC-006999: Zero-free-parameter E-CGMSE vs 4$\times$128$^3$ 3D PM simulations ($z=0$, Planck 2018)", y=0.99, fontsize=12.5)
    fig.tight_layout(rect=[0, 0, 1, 0.965])
    fig.savefig(os.path.join(FIG_DIR, "fig1_ablation_ladder.png"))
    plt.close(fig)


def make_fig2():
    p = load_json("production_benchmarks.json")
    u = np.array(p["u_mid"])
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3), sharey=True)

    # Panel (a): threshold sweep
    ax = axes[0]
    for i, (k, rec) in enumerate(p["threshold_sweep_z0"].items()):
        c = f"C{i}"
        ax.errorbar(u, rec["bd16"], yerr=rec["bd16_sem"], fmt="o", color=c, ms=3.5, capsize=1.5, label=rf"$\delta_v={rec['dv']}$ (RMSE={rec['rmse_T8']:.3f})")
        ax.plot(u, rec["T8"], "-", color=c, alpha=0.9)
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.set_title(r"Threshold sweep ($z=0$, BD16 vs T8)")
    ax.set_xlabel(r"$r / R_v$"); ax.set_ylabel(r"$\delta_m(r)$")
    ax.legend(loc="lower right", fontsize=8)

    # Panel (b): redshift sweep (Lagrangian advected vs T7+d2)
    ax = axes[1]
    for i, (k, rec) in enumerate(p["redshift_sweep"].items()):
        c = f"C{i}"
        ax.errorbar(u, rec["pm_adv"], yerr=rec["pm_adv_sem"], fmt="o", color=c, ms=3.5, capsize=1.5, label=rf"$z={rec['z']:.1f},\ \delta_v={rec['dv']}$ ({rec['rmse_lag_adv']:.3f})")
        ax.plot(u, rec["T7_lag_d2"], "-", color=c, alpha=0.9)
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.set_title(r"Redshift sweep (Lag adv vs T7+$\delta_2$)")
    ax.set_xlabel(r"$r / R_v$")
    ax.legend(loc="lower right", fontsize=8)

    # Panel (c): radius-bin sweep
    ax = axes[2]
    for i, (k, rec) in enumerate(p["radius_sweep_z0_dv05"].items()):
        c = f"C{i}"
        ax.errorbar(u, rec["bd16"], yerr=rec["bd16_sem"], fmt="o", color=c, ms=3.5, capsize=1.5, label=rf"$R_v\in[{int(rec['r_lo'])},{int(rec['r_hi'])}]$ (T8={rec['rmse_T8']:.3f})")
        ax.plot(u, rec["T8_d2"], "--", color=c, alpha=0.9)
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.set_title(r"Radius bins ($z=0, \delta_v=-0.5$, T8+$\delta_2$)")
    ax.set_xlabel(r"$r / R_v$")
    ax.legend(loc="lower right", fontsize=8)

    ax.set_ylim(-1.02, 0.35)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_sweeps.png"))
    plt.close(fig)


def make_fig3():
    ct = load_json("convergence_theory.json")
    cp = load_json("convergence_pm.json")
    p = load_json("production_benchmarks.json")
    u = np.array(p["u_mid"])
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 8.0))

    # (a) Theory convergence (T7 & T8)
    ax = axes[0, 0]
    for nm, lab in [("n_shells", r"T7 $N_{\rm shells}$"), ("n_dirs", r"T7 $N_{\rm dirs}$"), ("n_mc", r"T7 $N_{\rm MC}$"), ("n_steps", r"T7 $N_{\rm steps}$")]:
        rows = ct["sweeps"][nm]
        xs = np.linspace(0.0, 1.0, len(rows))
        ys = [max(r["rmse_vs_finest_in_sweep"], 1e-5) for r in rows]
        ax.plot(xs, ys, "o--", alpha=0.85, label=lab)
    for nm, lab in [("n_mc", r"T8 $N_{\rm MC}$"), ("n_shells", r"T8 $N_{\rm shells}$"), ("nr_f", r"T8 $N_{r,f}$"), ("n_steps", r"T8 $N_{\rm steps}$")]:
        if nm in ct.get("t8_sweeps", {}):
            rows = ct["t8_sweeps"][nm]
            xs = np.linspace(0.0, 1.0, len(rows))
            ys = [max(r["rmse_vs_finest"], 1e-5) for r in rows]
            ax.plot(xs, ys, "s-", label=lab)
    ax.set_yscale("log")
    ax.set_xticks([0.0, 0.5, 1.0])
    ax.set_xticklabels(["coarsest", "mid", "finest"])
    ax.set_ylabel(r"RMSE vs finest setting (floor $10^{-5}$)")
    ax.set_title("E-CGMSE T7 & T8 numerical convergence")
    ax.grid(True, alpha=0.3); ax.legend(ncol=2, fontsize=7.0)

    # (b) 3D PM resolution & box-size convergence
    ax = axes[0, 1]
    for r in cp["resolution_L500"]:
        ax.plot(u, r["dm"], "o-", ms=3.5, label=rf"$L=500, N={r['ng']}^3$ (RMSE={r['rmse_vs_192']:.3f})")
    for r in cp["boxsize_matched_dx"]:
        if r["box"] != 500.0:
            ax.plot(u, r["dm"], "--", alpha=0.8, label=rf"$L={int(r['box'])}, N={r['ng']}^3$")
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.set_title(r"3D PM resolution & box-size convergence (BD16 $\delta_v=-0.5$)")
    ax.set_xlabel(r"$r / R_v$"); ax.set_ylabel(r"$\delta_m(r)$")
    ax.legend(fontsize=7.8)

    # (c) Velocity profile
    ax = axes[1, 0]
    for i, (k, rec) in enumerate(p.get("velocity_profiles_z0", {}).items()):
        c = f"C{i}"
        ax.plot(u, rec["vr_pm"], "o", color=c, ms=4.5, label=rf"PM $v_r$ ($\delta_v={rec['dv']}$)")
        ax.plot(u, rec["vr_cgmse"], "-", color=c, label=rf"CGMSE $N_s$-shell ({rec['rmse_cgmse']:.3f})")
        if "vr_lin_from_bd16" in rec:
            ax.plot(u, rec["vr_lin_from_bd16"], "--", color=c, alpha=0.8, label=rf"Lin(BD16) ({rec['rmse_lin_from_bd16']:.3f})")
        ax.plot(u, rec["vr_lin_cont"], ":", color=c, label=rf"Lin(th) ({rec['rmse_lin']:.3f})")
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.set_title(r"Radial outflow velocity profile ($z=0$)")
    ax.set_xlabel(r"$r / R_v$"); ax.set_ylabel(r"$v_r / (a H R_v)$")
    ax.legend(fontsize=7.8)

    # (d) Tracer-selected voids (zero tuning)
    ax = axes[1, 1]
    tr = p.get("tracer_voids_alpha1p5")
    if tr:
        ax.errorbar(u, tr["dm_matter_pm"], yerr=tr["dm_matter_sem"], fmt="ko", ms=4.5, capsize=2, label=r"Matter $\delta_m$ in tracer voids")
        ax.plot(u, tr["dm_tracer_pm"], "s:", color="C7", ms=3.5, label=rf"Tracer $\delta_t$ ($\alpha={tr['alpha']}$, $\delta_t^v={tr['dv_tracer']}$)")
        ax.plot(u, tr["T7_matter"], "-.", color="C0", label=rf"T7 ($\delta_v^m={tr['dv_matter_analytic']:.3f}$, RMSE={tr['rmse_T7_vs_matter']:.3f})")
        ax.plot(u, tr["T8_matter"], "-", color="C2", lw=2.2, label=rf"T8 (RMSE={tr['rmse_T8_vs_matter']:.3f})")
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.set_title(r"Biased Poisson tracer-selected voids (zero tuning)")
    ax.set_xlabel(r"$r / R_v$"); ax.set_ylabel(r"$\delta(r)$")
    ax.legend(fontsize=7.8)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_convergence.png"))
    plt.close(fig)


def make_fig4():
    mg = load_json("magneticum_comparison.json")
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))

    # (a) Test A: Box4 fixed-void evolution z=2.79 -> 0.07
    ax = axes[0]
    ta = mg.get("test_a_box4_evolution", {})
    for i, br in enumerate(["[0.25, 0.5]", "[0.75, 1.0]"]):
        if br not in ta:
            continue
        r = ta[br]
        c = f"C{i}"
        ax.errorbar(r["u"], r["d_z_end_mag"], yerr=r["err_z_end"], fmt="o", color=c, ms=3.5, capsize=1.5, label=rf"Mag Box4 $z=0.07$, $Q={br}$")
        ax.plot(r["u"], r["d_pred_nshell"], "-", color=c, label=rf"$N_s$-shell (RMSE={r['rmse_nshell_02_25']:.3f})")
        ax.plot(r["u"], r["d_pred_linear"], "--", color=c, alpha=0.75, label=rf"Linear (RMSE={r['rmse_linear_02_25']:.3f})")
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.set_xlim(0, 2.6); ax.set_ylim(-1.05, 0.9)
    ax.set_xlabel(r"$r / R_{\rm eff}$"); ax.set_ylabel(r"$\delta_m(r)$")
    ax.set_title(r"Magneticum Box4 evolution $z=2.79\to 0.07$ (arXiv:2509.07092)")
    ax.legend(fontsize=7.5)

    # (b) Test B: Box0 watershed CDM voids vs core-matched E-CGMSE
    ax = axes[1]
    tb = mg.get("test_b_box0_watershed", {})
    for i, k in enumerate(["z=0.00_R=[15.0, 20.0]", "z=0.00_R=[25.0, 30.0]", "z=1.98_R=[20.0, 25.0]"]):
        if k not in tb:
            continue
        r = tb[k]
        c = f"C{i}"
        ax.plot(r["u"], r["d_mag"], "o", color=c, ms=3.8, label=rf"Mag Box0 {k.replace('_R=',' ')}")
        ax.plot(r["u"], r["T8_ecgmse"], "-", color=c, alpha=0.9, label=rf"E-CGMSE T8 ({r['rmse_T8']:.3f})")
        ax.plot(r["u"], r["T7_d2_ecgmse"], "--", color=c, alpha=0.65, label=rf"T7+$\delta_2$ ({r['rmse_T7_d2']:.3f})")
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.set_xlim(0.0, 3.2); ax.set_ylim(-0.95, 0.38)
    ax.set_xlabel(r"$r / R_{\rm eff}$"); ax.set_ylabel(r"$\delta_m(r)$")
    ax.set_title("Magneticum Box0 watershed vs core-matched E-CGMSE")
    ax.legend(fontsize=7.5)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_magneticum.png"))
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Saved 4 figures to", FIG_DIR)
