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
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.4), sharex=True)
    for col, dv_key in enumerate(["dv=-0.5", "dv=-0.7"]):
        rec = p["ablation_z0"][dv_key]
        # Top row: Lagrangian EST voids (PM_adv vs T0, T2, T2+d2m, T7, T7+d2 mult & add)
        ax = axes[0, col]
        pm_a = np.array(rec["pm_adv"]); sem_a = np.array(rec["pm_adv_sem"])
        pm_f = np.array(rec["pm_fix"]); sem_f = np.array(rec["pm_fix_sem"])
        ax.errorbar(u, pm_a, yerr=sem_a, fmt="ko", ms=4.5, capsize=2, label=f"PM advected (N={rec['lag_n_voids']})")
        ax.errorbar(u, pm_f, yerr=sem_f, fmt="s", color="0.55", ms=3.5, capsize=2, label="PM fixed center")
        ax.plot(u, rec["T0_lin"], ":", color="C7", lw=1.2, label="T0: Linear")
        ax.plot(u, rec["T2_ss"], "--", color="C4", lw=1.3, label="T2: EST single-stream")
        ax.plot(u, rec["T2_ss_d2"], "-.", color="C4", lw=1.6, label=r"T2+$\delta_2$ (mult)")
        ax.plot(u, rec["T7_ecgmse_lag"], "-", color="C0", lw=1.6, label="T7: E-CGMSE (ell)")
        ax.plot(u, rec["T7_ecgmse_lag_d2"], "-", color="C3", lw=2.2, label=r"T7+$\delta_2$ (mult)")
        ax.plot(u, rec["T7_ecgmse_lag_d2_add"], ":", color="C1", lw=2.0, label=r"T7+$\delta_2$ (add, MS18)")
        ax.axhline(0, color="k", lw=0.6, alpha=0.4)
        ax.set_ylim(-1.05, 0.35 if dv_key == "dv=-0.5" else 0.15)
        ax.set_title(rf"Lagrangian EST voids, $\delta_v={rec['dv']}$, $\langle R_v\rangle={rec['lag_mean_Rv']}\,h^{{-1}}\mathrm{{Mpc}}$")
        ax.set_ylabel(r"$\delta_m(r)$")
        if col == 0:
            ax.legend(loc="lower right", ncol=2, fontsize=7.6, frameon=True, framealpha=0.92)
        else:
            ra = rec["rmse_lag_adv"]
            ax.text(
                0.97, 0.05,
                f"vs adv: T2+$\\delta_2$(m/a)={ra['T2_d2']:.3f}/{ra['T2_d2_add']:.3f}\n"
                f"T7={ra['T7']:.3f}, T7+$\\delta_2$(m/a)={ra['T7_d2']:.3f}/{ra['T7_d2_add']:.3f}",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=8.0,
                bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.92),
            )

        # Bottom row: Eulerian BD16 / Pylians3 SU voids
        ax = axes[1, col]
        bd = np.array(rec["eul_bd16"]); sem_b = np.array(rec["eul_bd16_sem"])
        ax.errorbar(u, bd, yerr=sem_b, fmt="ko", ms=4.5, capsize=2, label=f"PM BD16/Pylians3 (N={rec['eul_n_voids']})")
        ax.plot(u, rec["eul_T2"], "--", color="C4", lw=1.6, label="T2: EST single-stream")
        res_path = os.path.join(DATA_DIR, "resolution_convergence.json")
        t6_prof = None
        if os.path.exists(res_path):
            rc_tmp = json.load(open(res_path))
            t6_prof = rc_tmp.get("theory_t6_128", {}).get(dv_key, {}).get("T6")
        if t6_prof is not None:
            ax.plot(u, t6_prof, "-", color="C9", lw=1.9, label="T6: CGMSE sph (Eul sel.)")
        ax.plot(u, rec["eul_T7"], "-.", color="C0", lw=1.5, label="T7: E-CGMSE (Lag)")
        if "eul_T8_mc_err" in rec:
            ax.errorbar(u, rec["eul_T8"], yerr=rec["eul_T8_mc_err"], fmt="-", color="C2", lw=2.2, capsize=1.5, elinewidth=0.9, label="T8: E-CGMSE (Eul sel.)")
        else:
            ax.plot(u, rec["eul_T8"], "-", color="C2", lw=2.2, label="T8: E-CGMSE (Eul sel.)")
        ax.plot(u, rec["eul_T8_d2"], "--", color="C3", lw=1.5, label=r"T8+$\delta_2$ (mult)")
        ax.plot(u, rec["eul_T8_d2_add"], ":", color="C1", lw=1.8, label=r"T8+$\delta_2$ (add)")
        ax.axhline(0, color="k", lw=0.6, alpha=0.4)
        ax.set_ylim(-1.05, 0.30 if dv_key == "dv=-0.5" else 0.12)
        ax.set_title(rf"Eulerian BD16 SU voids, $\delta_v={rec['dv']}$, $\langle R_v\rangle={rec['eul_mean_Rv']}\,h^{{-1}}\mathrm{{Mpc}}$")
        ax.set_xlabel(r"$r / R_v$")
        ax.set_ylabel(r"$\delta_m(r)$")
        re = rec["rmse_eul_bd16"]
        t6_str = f", T6={np.sqrt(np.mean((np.array(t6_prof) - bd) ** 2)):.3f}" if t6_prof is not None else ""
        ax.text(
            0.97, 0.05,
            f"RMSE: T2={re['T2']:.3f}{t6_str}, T8={re['T8']:.3f}\n"
            f"T7={re['T7']:.3f}, T8+$\\delta_2$(m/a)={re['T8_d2']:.3f}/{re['T8_d2_add']:.3f}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=7.8,
            bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.92),
        )
        if col == 0:
            ax.legend(loc="upper left", fontsize=7.4, frameon=True, framealpha=0.92)

    fig.suptitle(r"PC-006999: E-CGMSE & spherical T2 baseline vs 4$\times$128$^3$ 3D PM ($z=0$, Planck 2018)", y=0.99, fontsize=12.2)
    fig.tight_layout(rect=[0, 0, 1, 0.965])
    fig.savefig(os.path.join(FIG_DIR, "fig1_ablation_ladder.png"))
    plt.close(fig)


def make_fig2():
    p = load_json("production_benchmarks.json")
    u = np.array(p["u_mid"])
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.5), sharey=True)

    # Panel (a): threshold sweep (BD16 vs T8 solid, T2 dashed)
    ax = axes[0]
    for i, (k, rec) in enumerate(p["threshold_sweep_z0"].items()):
        c = f"C{i}"
        ax.errorbar(u, rec["bd16"], yerr=rec["bd16_sem"], fmt="o", color=c, ms=3.5, capsize=1.5,
                    label=rf"$\delta_v={rec['dv']}$ (T8={rec['rmse_T8']:.3f}, T2={rec['rmse_T2']:.3f})")
        ax.plot(u, rec["T8"], "-", color=c, alpha=0.95, lw=1.8)
        ax.plot(u, rec["T2"], "--", color=c, alpha=0.75, lw=1.2)
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.set_title(r"Threshold ($z=0$, BD16; solid T8, dashed T2)")
    ax.set_xlabel(r"$r / R_v$"); ax.set_ylabel(r"$\delta_m(r)$")
    ax.legend(loc="lower right", fontsize=7.3)

    # Panel (b): redshift sweep (Lagrangian advected vs T7+d2 mult solid, T2+d2 mult dashed)
    ax = axes[1]
    for i, (k, rec) in enumerate(p["redshift_sweep"].items()):
        c = f"C{i}"
        ax.errorbar(u, rec["pm_adv"], yerr=rec["pm_adv_sem"], fmt="o", color=c, ms=3.5, capsize=1.5,
                    label=rf"$z={rec['z']:.1f},\ \delta_v={rec['dv']}$ (T7={rec['rmse_lag_adv']:.3f}, T2={rec['rmse_lag_T2_d2']:.3f})")
        ax.plot(u, rec["T7_lag_d2"], "-", color=c, alpha=0.95, lw=1.8)
        ax.plot(u, rec["T2_lag_d2"], "--", color=c, alpha=0.75, lw=1.2)
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.set_title(r"Redshift (Lag adv; solid T7+$\delta_2$, dashed T2+$\delta_2$)")
    ax.set_xlabel(r"$r / R_v$")
    ax.legend(loc="lower right", fontsize=7.3)

    # Panel (c): radius-bin sweep (BD16 vs T8 solid, T2 dashed — matching legend!)
    ax = axes[2]
    for i, (k, rec) in enumerate(p["radius_sweep_z0_dv05"].items()):
        c = f"C{i}"
        ax.errorbar(u, rec["bd16"], yerr=rec["bd16_sem"], fmt="o", color=c, ms=3.5, capsize=1.5,
                    label=rf"$R_v\in[{int(rec['r_lo'])},{int(rec['r_hi'])}]$ (T8={rec['rmse_T8']:.3f}, T2={rec['rmse_T2']:.3f})")
        ax.plot(u, rec["T8"], "-", color=c, alpha=0.95, lw=1.8)
        ax.plot(u, rec["T2"], "--", color=c, alpha=0.75, lw=1.2)
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.set_title(r"Radius bins ($z=0, \delta_v=-0.5$; solid T8, dashed T2)")
    ax.set_xlabel(r"$r / R_v$")
    ax.legend(loc="lower right", fontsize=7.3)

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
        if "vr_t2" in rec:
            ax.plot(u, rec["vr_t2"], "-.", color=c, lw=1.7, label=rf"T2 sph ({rec['rmse_t2']:.3f})")
        ax.plot(u, rec["vr_cgmse"], "-", color=c, label=rf"CGMSE $N_s$-shell ({rec['rmse_cgmse']:.3f})")
        if "vr_lin_from_bd16" in rec:
            ax.plot(u, rec["vr_lin_from_bd16"], "--", color=c, alpha=0.8, label=rf"Lin(BD16) ({rec['rmse_lin_from_bd16']:.3f})")
        ax.plot(u, rec["vr_lin_cont"], ":", color=c, label=rf"Lin(th) ({rec['rmse_lin']:.3f})")
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.set_ylim(-0.015, 0.205)
    ax.set_title(r"Radial outflow velocity profile ($z=0$)")
    ax.set_xlabel(r"$r / R_v$"); ax.set_ylabel(r"$v_r / (a H R_v)$")
    ax.legend(loc="upper right", fontsize=6.9, ncol=2)

    # (d) Tracer-selected voids (zero tuning)
    ax = axes[1, 1]
    tr = p.get("tracer_voids_alpha1p5")
    if tr:
        ax.errorbar(u, tr["dm_matter_pm"], yerr=tr["dm_matter_sem"], fmt="ko", ms=4.5, capsize=2, label=r"Matter $\delta_m$ in tracer voids")
        ax.plot(u, tr["dm_tracer_pm"], "s:", color="C7", ms=3.5, label=rf"Tracer $\delta_t$ ($\alpha={tr['alpha']}$, $\delta_t^v={tr['dv_tracer']}$)")
        if "T2_matter" in tr:
            ax.plot(u, tr["T2_matter"], "--", color="C4", lw=1.6, label=rf"T2 (RMSE={tr['rmse_T2_vs_matter']:.3f})")
        ax.plot(u, tr["T7_matter"], "-.", color="C0", label=rf"T7 ($\delta_v^m={tr['dv_matter_analytic']:.3f}$, RMSE={tr['rmse_T7_vs_matter']:.3f})")
        ax.plot(u, tr["T8_matter"], "-", color="C2", lw=2.2, label=rf"T8 (RMSE={tr['rmse_T8_vs_matter']:.3f})")
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.set_title(r"Biased Poisson tracer-selected voids (zero tuning)")
    ax.set_xlabel(r"$r / R_v$"); ax.set_ylabel(r"$\delta(r)$")
    ax.legend(fontsize=7.6)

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
        ax.plot(r["u"], r["T7_d2_ecgmse"], "--", color=c, alpha=0.65, label=rf"T7+$\delta_2$(m) ({r['rmse_T7_d2']:.3f})")
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.set_xlim(0.0, 3.2); ax.set_ylim(-0.95, 0.38)
    ax.set_xlabel(r"$r / R_{\rm eff}$"); ax.set_ylabel(r"$\delta_m(r)$")
    ax.set_title("Magneticum Box0 watershed vs core-matched E-CGMSE")
    ax.legend(fontsize=7.5)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_magneticum.png"))
    plt.close(fig)


def make_fig5():
    diag_path = os.path.join(DATA_DIR, "diagnostics.json")
    if not os.path.exists(diag_path):
        return
    d = load_json("diagnostics.json")
    u = np.array(d["u_mid"])
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6))

    # (a) Direct 3D PM moving-center shift (PM_adv - PM_fix) vs coupling models
    ax = axes[0]
    for idx, (k, col, mk) in enumerate([("dv=-0.5", "C0", "o"), ("dv=-0.7", "C3", "s")]):
        r = d["moving_center_coupling_diagnostic"][k]
        sr = r["shift_rmse_vs_pm"]
        ax.plot(u, r["pm_adv_minus_fix"], mk, color=col, ms=4.8, label=rf"PM$_{{\rm adv}}-$PM$_{{\rm fix}}$ ($\delta_v={k[3:]}$)")
        ax.plot(u, r["d2_mult_from_pmfix"], "-", color=col, lw=2.0, label=rf"Mult $(1+\delta_{{\rm fix}})\delta_2$ ({sr['mult']['all']:.3f})")
        ax.plot(u, r["d2_add"], "--", color=col, lw=1.6, alpha=0.85, label=rf"Add $\delta_2$ Eq.13 ({sr['add_Eq13']['all']:.3f})")
        ax.plot(u, r["d2_eq19"], ":", color=col, lw=1.4, alpha=0.75, label=rf"Bern Eq.19 ({sr['bern_Eq19']['all']:.3f})")
    ax.axhline(0, color="k", lw=0.6, alpha=0.45)
    ax.axvline(1.0, color="0.5", lw=0.8, ls="--", alpha=0.5)
    ax.set_xlabel(r"$r / R_v$")
    ax.set_ylabel(r"Moving-center shift $\Delta\delta_m(r)$")
    ax.set_title(r"Direct 3D PM test of $\delta_2$ coupling ($z=0$)")
    ax.set_ylim(-0.09, 0.245)
    ax.legend(loc="upper right", fontsize=6.9, ncol=2, framealpha=0.92)

    # (b) High-N_MC separation & T2 vs T2_exactbin vs full model on tie/loss bins
    ax = axes[1]
    t8h = d["t8_high_nmc_48k_diagnostic"]
    t7h = d["t7_redshift_high_nmc_8k_diagnostic"]
    p = load_json("production_benchmarks.json")
    labels = [
        r"$\delta_v=-0.6$" + "\n(BD16)",
        r"$R\in[15,19]$" + "\n(BD16)",
        r"$R\in[24,32]$" + "\n(BD16)",
        r"$z=2.0$" + "\n(BD16)",
        r"$z=0.5$" + "\n(adv)",
        r"$z=1.0$" + "\n(adv)",
        r"$z=2.0$" + "\n(adv)",
    ]
    t2_vals = [
        t8h["dv=-0.6"]["rmse_T2"], t8h["R=15-19"]["rmse_T2"], t8h["R=24-32"]["rmse_T2"], t8h["z=2.0"]["rmse_T2"],
        t7h["z=0.5"]["rmse_T2_d2"], t7h["z=1.0"]["rmse_T2_d2"], t7h["z=2.0"]["rmse_T2_d2"],
    ]
    t2bin_vals = [
        p["threshold_sweep_z0"]["dv=-0.6"]["rmse_T2_exactbin"],
        p["radius_sweep_z0_dv05"]["R=15-19"]["rmse_T2_exactbin"],
        p["radius_sweep_z0_dv05"]["R=24-32"]["rmse_T2_exactbin"],
        p["redshift_sweep"]["z=2.0"]["rmse_eul_T2_exactbin"],
        p["redshift_sweep"]["z=0.5"]["rmse_lag_T2_exactbin_d2"],
        p["redshift_sweep"]["z=1.0"]["rmse_lag_T2_exactbin_d2"],
        p["redshift_sweep"]["z=2.0"]["rmse_lag_T2_exactbin_d2"],
    ]
    prod_vals = [
        t8h["dv=-0.6"]["rmse_T8_prod"], t8h["R=15-19"]["rmse_T8_prod"], t8h["R=24-32"]["rmse_T8_prod"], t8h["z=2.0"]["rmse_T8_prod"],
        t7h["z=0.5"]["rmse_T7_2k_d2"], t7h["z=1.0"]["rmse_T7_2k_d2"], t7h["z=2.0"]["rmse_T7_2k_d2"],
    ]
    hi_vals = [
        t8h["dv=-0.6"]["rmse_T8_48k"], t8h["R=15-19"]["rmse_T8_48k"], t8h["R=24-32"]["rmse_T8_48k"], t8h["z=2.0"]["rmse_T8_48k"],
        t7h["z=0.5"]["rmse_T7_8k_d2"], t7h["z=1.0"]["rmse_T7_8k_d2"], t7h["z=2.0"]["rmse_T7_8k_d2"],
    ]
    x = np.arange(len(labels))
    w = 0.20
    ax.bar(x - 1.5 * w, t2_vals, w, color="C4", alpha=0.9, label="T2 (code)")
    ax.bar(x - 0.5 * w, t2bin_vals, w, color="C4", alpha=0.45, hatch="//", edgecolor="C4", label=r"T2$_{\rm exactbin}$")
    ax.bar(x + 0.5 * w, prod_vals, w, color="C0", alpha=0.75, label="T8/T7 (prod MC)")
    ax.bar(x + 1.5 * w, hi_vals, w, color="C2", alpha=0.95, label=r"T8/T7 ($4\times$ MC)")
    ax.axvline(3.5, color="0.5", lw=0.8, ls="--", alpha=0.5)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.8)
    ax.set_ylabel("Profile RMSE over $r/R_v \\in [0,3]$")
    ax.set_title(r"MC-noise & binning separation on T2 tie/loss bins")
    ax.set_ylim(0.0, 0.074)
    ax.legend(loc="upper right", fontsize=7.6, frameon=True, framealpha=0.92)
    ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig5_diagnostics.png"))
    plt.close(fig)


def make_fig6():
    res_path = os.path.join(DATA_DIR, "resolution_convergence.json")
    if not os.path.exists(res_path):
        return
    rc = load_json("resolution_convergence.json")
    p = load_json("production_benchmarks.json")
    u = np.array(rc["u_mid"])
    bins = ["dv=-0.4", "dv=-0.5", "dv=-0.6", "dv=-0.7", "dv=-0.8", "R=12-15", "R=15-19", "R=19-24", "R=24-32"]
    short_lbls = [r"$\delta_v$=-.4", r"-.5", r"-.6", r"-.7", r"-.8", "12-15", "15-19", "19-24", "24-32"]

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.7))

    # (a) Wall sharpening across 128^3 -> 192^3 -> 256^3 at dv=-0.5 vs T2, T6, T8
    ax = axes[0]
    ab5 = p["threshold_sweep_z0"]["dv=-0.5"]
    dm128 = np.array(ab5["bd16"])
    dm192 = np.array(rc["pm192_agg_4seed"]["bd16_z0"]["dv=-0.5"]["dm"])
    dm256 = np.array(rc["pm256_agg"]["bd16_z0"]["dv=-0.5"]["dm"])
    t2 = np.array(ab5["T2"])
    t6 = np.array(rc["theory_t6_128"]["dv=-0.5"]["T6"])
    t8 = np.array(ab5["T8"])
    ax.plot(u, dm128, "o:", color="0.45", ms=4.2, lw=1.4, label=r"PM $128^3$ (4 seeds)")
    ax.plot(u, dm192, "s-", color="k", ms=4.4, lw=1.7, label=r"PM $192^3$ (4 seeds)")
    ax.plot(u, dm256, "^-", color="C3", ms=4.6, lw=1.5, alpha=0.85, label=r"PM $256^3$ (seed 42)")
    ax.plot(u, t2, "--", color="C4", lw=1.8, label="T2 (sph EST)")
    ax.plot(u, t6, "-", color="C9", lw=2.0, label="T6 (sph Eul)")
    ax.plot(u, t8, "-.", color="C2", lw=2.0, label="T8 (ell Eul)")
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.set_xlim(0.45, 2.35)
    ax.set_ylim(-0.68, 0.22)
    ax.set_xlabel(r"$r / R_v$")
    ax.set_ylabel(r"$\delta_m(r)$")
    ax.set_title(r"Wall sharpening ($\delta_v=-0.5$, fixed $R_g=1.95$)")
    ax.legend(loc="lower right", fontsize=7.4, frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    # (b) 9-bin mean RMSE trajectory across N = 128, 192, 256
    ax = axes[1]
    s = rc["summary"]
    xs_s42 = [128, 192, 256]
    xs_4s = [128, 192]
    for m, col, mk, lab in [
        ("T2", "C4", "s", "T2 (sph EST)"),
        ("T6", "C9", "o", "T6 (sph Eul)"),
        ("T8", "C2", "^", "T8 (ell Eul)"),
        ("T7", "C0", "d", "T7 (ell Lag)"),
    ]:
        y_s42 = [
            s["N128_seed42_vs_stored"]["mean_9bins"][m],
            s["N192_seed42_vs_stored"]["mean_9bins"][m],
            s["N256_vs_stored"]["mean_9bins"][m],
        ]
        y_4s = [
            s["N128_4seed_vs_stored"]["mean_9bins"][m],
            s["N192_4seed_vs_stored"]["mean_9bins"][m],
        ]
        ax.plot(xs_4s, y_4s, f"{mk}-", color=col, ms=6.2, lw=2.2, label=f"{lab} (4 seeds)")
        ax.plot(xs_s42, y_s42, f"{mk}:", color=col, ms=4.8, lw=1.3, alpha=0.8)
    ax.plot([], [], ":", color="0.3", lw=1.3, label="dotted: seed 42 ($128^3\\to256^3$)")
    ax.set_xticks([128, 192, 256])
    ax.set_xticklabels([r"$128^3$" + "\n(3.91)", r"$192^3$" + "\n(2.60)", r"$256^3$" + "\n(1.95)"])
    ax.set_xlabel(r"PM mesh $N^3$ ($\Delta x$ [$h^{-1}\mathrm{Mpc}$])")
    ax.set_ylabel("9-bin mean RMSE over $r/R_v \\in [0,3]$")
    ax.set_title("T2 vs T6 vs T8 reversal with mesh refinement")
    ax.set_ylim(0.039, 0.058)
    ax.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.92)
    ax.grid(alpha=0.25)

    # (c) Per-bin RMSE at 192^3 (4 seeds) for T2, T6, T8 (with 128^3 T8 markers)
    ax = axes[2]
    pb192 = s["N192_4seed_vs_stored"]["per_bin"]
    pb128 = s["N128_4seed_vs_stored"]["per_bin"]
    x = np.arange(len(bins))
    w = 0.26
    ax.bar(x - w, [pb192[b]["rmse_T2"] for b in bins], w, color="C4", alpha=0.9, label=r"T2 ($192^3$)")
    ax.bar(x, [pb192[b]["rmse_T6"] for b in bins], w, color="C9", alpha=0.95, label=r"T6 ($192^3$)")
    ax.bar(x + w, [pb192[b]["rmse_T8"] for b in bins], w, color="C2", alpha=0.9, label=r"T8 ($192^3$)")
    ax.plot(x + w, [pb128[b]["rmse_T8"] for b in bins], "kv", ms=4.2, ls="none", label=r"T8 ($128^3$)")
    ax.axvline(4.5, color="0.5", lw=0.8, ls="--", alpha=0.5)
    ax.set_xticks(x)
    ax.set_xticklabels(short_lbls, fontsize=7.6, rotation=22)
    ax.set_ylabel("Profile RMSE")
    ax.set_title(r"All 9 $z=0$ BD16 bins at $192^3$ (4 seeds)")
    ax.set_ylim(0.0, 0.082)
    ax.legend(loc="upper right", fontsize=7.3, frameon=True, framealpha=0.92, ncol=2)
    ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig6_resolution_and_t6.png"))
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    print("Saved 6 figures to", FIG_DIR)
