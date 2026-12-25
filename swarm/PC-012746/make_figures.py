"""Generate publication-quality diagnostic figures from saved JSON data files.
Outputs PNGs into submission/PC-012746/figs/.
"""

from __future__ import annotations
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
FIG_DIR = os.path.join(HERE, "figs")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 9,
    "axes.grid": True,
    "grid.alpha": 0.3,
    "lines.linewidth": 1.8,
})


def load_json(name):
    with open(os.path.join(DATA_DIR, name)) as f:
        return json.load(f)


def fig1_steady():
    val = load_json("validation_steady.json")
    fig, axs = plt.subplots(2, 2, figsize=(10.5, 7.6))

    # (a) Polarization curves
    ax = axs[0, 0]
    styles = [
        ("hydrated_50um", "Hydrated (α, ξ), 50 μm", "C0", "-"),
        ("exp_A201_50um", "Exp. A201 (Table 2), 50 μm", "C2", "--"),
        ("balanced_50um", "Balanced (0.01α, ξ), 50 μm", "C1", "-."),
        ("dehydrated_50um", "Dehydrated (0.01α, 4ξ), 50 μm", "C3", ":"),
        ("hydrated_20um", "Hydrated, 20 μm", "C4", "-"),
        ("hydrated_80um", "Hydrated, 80 μm", "C5", "--"),
    ]
    for key, lab, col, ls in styles:
        rows = [r for r in val[key]["rows"] if r.get("ok")]
        ax.plot([r["i_mA_cm2"] for r in rows], [r["V_cell"] for r in rows], color=col, ls=ls, marker="o", ms=3, label=lab)
    ax.set_xlabel(r"Current density $i$ (mA cm$^{-2}$)")
    ax.set_ylabel(r"Cell voltage $V_{\mathrm{cell}}$ (V)")
    ax.set_title("(a) Polarization curves")
    ax.legend(fontsize=7, loc="lower right")

    # (b) Anode water flux F_w,an (re-entrant steric sign reversal!)
    ax = axs[0, 1]
    for key, lab, col, ls in [
        ("hydrated_50um", "Hydrated 50 μm", "C0", "-"),
        ("hydrated_20um", "Hydrated 20 μm", "C4", "-"),
        ("hydrated_80um", "Hydrated 80 μm", "C5", "--"),
        ("balanced_50um", "Balanced 50 μm", "C1", "-."),
        ("dehydrated_50um", "Dehydrated 50 μm", "C3", ":"),
    ]:
        rows = [r for r in val[key]["rows"] if r.get("ok")]
        ax.plot([r["i_mA_cm2"] for r in rows], [r["F_w_an_mmol"] for r in rows], color=col, ls=ls, marker="s", ms=3, label=lab)
    ax.axhline(0.0, color="k", lw=0.8)
    ax.set_xlabel(r"Current density $i$ (mA cm$^{-2}$)")
    ax.set_ylabel(r"Anode water flux $F_{w,\mathrm{an}}$ (mmol m$^{-2}$ s$^{-1}$)")
    ax.set_title(r"(b) Anode water flux (+ into cell, − to anode)")
    ax.legend(fontsize=7)

    # (c) Net water consumption / stoichiometric demand
    ax = axs[1, 0]
    for key, lab, col, ls in [
        ("hydrated_50um", "Hydrated 50 μm", "C0", "-"),
        ("hydrated_20um", "Hydrated 20 μm", "C4", "-"),
        ("hydrated_80um", "Hydrated 80 μm", "C5", "--"),
        ("hydrated_CO2lim", "CO$_2$-limited (0.05×), 50 μm", "C6", ":"),
    ]:
        rows = [r for r in val[key]["rows"] if r.get("ok")]
        ax.plot([r["i_mA_cm2"] for r in rows], [r["net_cons_over_stoich"] for r in rows], color=col, ls=ls, marker="^", ms=3, label=lab)
    ax.axhline(0.0, color="k", lw=0.8)
    ax.set_xlabel(r"Current density $i$ (mA cm$^{-2}$)")
    ax.set_ylabel(r"$(F_{w,\mathrm{an}}-F_{w,\mathrm{CH}})/F_{w,\mathrm{stoich}}$")
    ax.set_title("(c) Normalized net water consumption (− = net production)")
    ax.legend(fontsize=7)

    # (d) Membrane minimum water content lambda_min
    ax = axs[1, 1]
    for key, lab, col, ls in styles[:4]:
        rows = [r for r in val[key]["rows"] if r.get("ok")]
        ax.plot([r["i_mA_cm2"] for r in rows], [r["lam_min"] for r in rows], color=col, ls=ls, marker="o", ms=3, label=lab)
    ax.axhline(10.0, color="r", lw=0.9, ls="--", label="Dry-out threshold λ=10")
    ax.set_xlabel(r"Current density $i$ (mA cm$^{-2}$)")
    ax.set_ylabel(r"Minimum membrane water content $\lambda_{\min}$")
    ax.set_title("(d) Membrane hydration window")
    ax.legend(fontsize=7)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_steady_validation.png"), dpi=180)
    plt.close(fig)


def fig2_transients_steps():
    tr_all = load_json("transients_protocols.json")
    p1b = tr_all["P1_current_steps"]["sharp_steps_0_200_0"]
    fig, axs = plt.subplots(2, 2, figsize=(10.5, 7.4))

    # (a) Term-by-term transient water budget on hydrated_50um step 0->200 mA/cm2
    tr = p1b["hydrated_50um"]["trajectory"]
    t = np.array(tr["t_s"])
    m = (t > 0.0) & (t <= 300.0)
    ax = axs[0, 0]
    ax.semilogx(t[m], np.array(tr["F_w_an_mmol"])[m], label=r"$F_{w,\mathrm{an}}$ (net)")
    ax.semilogx(t[m], np.array(tr["F_w_an_diff_mmol"])[m], "--", label=r"$F_{w,\mathrm{an}}^{\mathrm{diff}}$")
    ax.semilogx(t[m], np.array(tr["F_w_an_eod_mmol"])[m], ":", label=r"$F_{w,\mathrm{an}}^{\mathrm{EOD}}$")
    ax.semilogx(t[m], np.array(tr["src_B_R5_mmol"])[m], label=r"$R_{B,\mathrm{R5}}$ (+H$_2$O)")
    ax.semilogx(t[m], np.array(tr["src_CT_w_mmol"])[m], label=r"$R_{\mathrm{CT},\mathrm{H_2O}}$")
    ax.semilogx(t[m], np.array(tr["F_w_CH_tot_mmol"])[m], label=r"$F_{w,\mathrm{CH}}$")
    ax.axhline(0.0, color="k", lw=0.7)
    ax.set_xlabel("Time after step (s)")
    ax.set_ylabel(r"Water flux / source (mmol m$^{-2}$ s$^{-1}$)")
    ax.set_title("(a) Hydrated 50 μm: term-by-term water budget (0→200 mA cm⁻²)")
    ax.legend(fontsize=6.5, ncol=2)

    # (b) CL saturation response across L_M = 20, 50, 80 um + balanced
    ax = axs[0, 1]
    for key, lab, ls in [
        ("hydrated_20um", "Hydrated 20 μm", "-"),
        ("hydrated_50um", "Hydrated 50 μm", "--"),
        ("hydrated_80um", "Hydrated 80 μm", "-."),
        ("exp_A201_50um", "Exp. A201 50 μm", ":"),
        ("balanced_50um", "Balanced 50 μm", "-"),
    ]:
        if not p1b[key].get("trajectory"):
            continue
        tk = np.array(p1b[key]["trajectory"]["t_s"])
        mk = (tk > 0.0) & (tk <= 300.0)
        ax.semilogx(tk[mk], np.array(p1b[key]["trajectory"]["s_CL_avg"])[mk], ls=ls, label=lab)
    ax.set_xlabel("Time after step (s)")
    ax.set_ylabel(r"Average CL liquid saturation $s_{\mathrm{CL}}$")
    ax.set_title("(b) CL capillary drainage timescale (0→200 mA cm⁻²)")
    ax.legend(fontsize=7)

    # (c) Spatial snapshots of lambda(x,t) in balanced_50um
    ax = axs[1, 0]
    snaps = p1b["balanced_50um"]["snapshots"]
    for label, sn in snaps.items():
        ax.plot(sn["x_ion_um"], sn["lam"], label=f"t = {label}")
    ax.axvline(50.0, color="k", lw=0.8, ls="--")
    ax.set_xlabel(r"Position $x$ (μm)  [AEM: 0–50, CL: 50–55]")
    ax.set_ylabel(r"Water content $\lambda(x,t)$")
    ax.set_title("(c) Balanced 50 μm: Schroeder-transition front")
    ax.legend(fontsize=6.5, ncol=2)

    # (d) Spatial snapshots of T(x,t) in hydrated_50um
    ax = axs[1, 1]
    snaps_h = p1b["hydrated_50um"]["snapshots"]
    for label, sn in snaps_h.items():
        ax.plot(sn["x_tot_um"], sn["T_C"], label=f"t = {label}")
    ax.axvline(50.0, color="k", lw=0.7, ls="--")
    ax.axvline(55.0, color="k", lw=0.7, ls=":")
    ax.set_xlabel(r"Position $x$ (μm)  [AEM | CL | DM]")
    ax.set_ylabel(r"Temperature $T(x,t)$ (°C)")
    ax.set_title("(d) Hydrated 50 μm: thermal wave propagation")
    ax.legend(fontsize=6.5, ncol=2)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_transients_steps_timescales.png"), dpi=180)
    plt.close(fig)


def fig3_operando():
    tr_all = load_json("transients_protocols.json")
    fig, axs = plt.subplots(1, 3, figsize=(13.2, 4.1))

    # (a) Disch 2022 15-min steps
    ax = axs[0]
    p1a = tr_all["P1_current_steps"]
    for key, lab in [
        ("disch2022_sustainion_74um", "Sustainion 74 μm (0.1 M KOH)"),
        ("hydrated_A201_50um", "Hydrated A201 50 μm"),
        ("exp_A201_50um", "Exp. A201 50 μm"),
    ]:
        if p1a[key].get("ok"):
            rows = p1a[key]["step_summary"]
            ax.plot([r["i_mA_cm2"] for r in rows], [r["dV_cath_uL_cm2"] for r in rows], marker="o", label=lab)
    ax.axhline(0.0, color="k", lw=0.8)
    ax.set_xlabel(r"Current density $i$ (mA cm$^{-2}$)")
    ax.set_ylabel(r"$\Delta V_{w,\mathrm{cath}}$ vs OCV (μL cm$^{-2}$)")
    ax.set_title("(a) Disch (2022) 15-min step protocol")
    ax.legend(fontsize=7)

    # (b) Bohn 2025 pulse-rest 400 -> 0 mA/cm2
    ax = axs[1]
    p2 = tr_all["P2_bohn2025"]
    for key, lab in [
        ("bohn2025_piperion_40um_KHCO3", "PiperION 40 μm (KHCO$_3$)"),
        ("bohn2025_piperion_40um_xi4", "PiperION 40 μm (2×ξ)"),
        ("bohn2025_piperion_40um_0.1MKOH", "PiperION 40 μm (0.1 M KOH)"),
    ]:
        if p2[key].get("ok"):
            tr = p2[key]["trajectory"]
            t = np.array(tr["t_s"])
            m = t >= 600.0
            inv = np.array(tr["inv_L_CL_uL_cm2"]) + np.array(tr["inv_L_DM_uL_cm2"]) + np.array(tr["inv_I_CL_uL_cm2"])
            ax.plot(t[m] - 600.0, inv[m] - inv[m][0], label=lab)
    ax.axhline(2.2, color="r", ls="--", lw=1.1, label="Bohn (2025) operando: 2.2 μL cm⁻²")
    ax.set_xlabel("Time after current interruption (s)")
    ax.set_ylabel(r"$\Delta V_{w,\mathrm{CL+DM}}$ (μL cm$^{-2}$)")
    ax.set_title("(b) Bohn (2025) rest-period refill")
    ax.legend(fontsize=6.8)

    # (c) Marufu 2026 45/15 min pulsing (4 h)
    ax = axs[2]
    p3 = tr_all["P3_marufu2026"]
    for key, lab in [
        ("const_200", "Const 200 mA cm⁻²"),
        ("pulse_200_100", "Pulse 200/100"),
        ("pulse_200_50", "Pulse 200/50"),
        ("pulse_200_20", "Pulse 200/20"),
    ]:
        if p3[key].get("ok"):
            tr = p3[key]["trajectory"]
            ax.plot(np.array(tr["t_s"]) / 3600.0, tr["s_CL_avg"], label=lab, lw=1.3)
    ax.axhline(0.30, color="k", ls=":", lw=0.9, label=r"$p_{\mathrm{cap}}=0$ ($s_0=0.30$)")
    ax.set_xlabel("Time (h)")
    ax.set_ylabel(r"Average CL saturation $s_{\mathrm{CL}}$")
    ax.set_title("(c) Marufu (2026) 45/15 min pulsing (40 °C)")
    ax.legend(fontsize=6.8, loc="lower right")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_operando_comparisons.png"), dpi=180)
    plt.close(fig)


def fig4_rh_diurnal():
    tr_all = load_json("transients_protocols.json")
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.1))

    # (a) Feed-RH hysteresis
    ax = axs[0]
    p4 = tr_all["P4_RH_steps"]
    for key, lab in [
        ("hydrated_200mA", "Hydrated 200 mA cm⁻²"),
        ("exp_A201_200mA", "Exp. A201 200 mA cm⁻²"),
        ("balanced_200mA", "Balanced 200 mA cm⁻²"),
    ]:
        if p4[key].get("ok"):
            tr = p4[key]["trajectory"]
            ax.plot(np.array(tr["t_s"]) / 60.0, tr["lam_min"], label=lab)
    ax.set_xlabel("Time (min)  [RH: 100→50→0→50→100%]")
    ax.set_ylabel(r"Minimum membrane water content $\lambda_{\min}$")
    ax.set_title("(a) Feed-RH step response & hysteresis")
    ax.legend(fontsize=7)

    # (b) Diurnal solar ramp
    ax = axs[1]
    p5 = tr_all["P5_diurnal_solar"]
    for key, lab in [
        ("hydrated_peak300_intrinsic", "Hydrated 300 peak (intrinsic)"),
        ("hydrated_peak600_intrinsic", "Hydrated 600 peak (intrinsic)"),
        ("hydrated_peak600_TiMass", "Hydrated 600 peak (Ti mass)"),
        ("exp_A201_peak500_TiMass", "Exp. A201 500 peak (Ti mass)"),
    ]:
        if p5[key].get("ok"):
            tr = p5[key]["trajectory"]
            ax.plot(np.array(tr["t_s"]) / 3600.0, tr["F_w_CH_tot_mmol"], label=lab)
    ax.set_xlabel("Solar hour (h)")
    ax.set_ylabel(r"Channel water flux $F_{w,\mathrm{CH}}$ (mmol m$^{-2}$ s$^{-1}$)")
    ax.set_title("(b) 24 h diurnal solar ramp water efflux")
    ax.legend(fontsize=7)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_rh_hysteresis_and_diurnal.png"), dpi=180)
    plt.close(fig)


def fig5_onset_conv():
    os_d = load_json("onset_and_sensitivity.json")
    conv = load_json("convergence.json")
    fig, axs = plt.subplots(1, 3, figsize=(13.2, 4.1))

    # (a) Onset map (lambda_min steady vs alpha_scale & i_target)
    ax = axs[0]
    rows = [r for r in os_d["onset_map"] if r.get("ok")]
    alphas = sorted({r["alpha_scale"] for r in rows})
    is_ = sorted({r["i_target_mA_cm2"] for r in rows})
    mat = np.full((len(alphas), len(is_)), np.nan)
    for r in rows:
        mat[alphas.index(r["alpha_scale"]), is_.index(r["i_target_mA_cm2"])] = r["lam_min_transient"]
    im = ax.imshow(mat, aspect="auto", origin="lower", cmap="viridis", vmin=6, vmax=17)
    ax.set_xticks(range(len(is_))); ax.set_xticklabels([f"{x:.0f}" for x in is_])
    ax.set_yticks(range(len(alphas))); ax.set_yticklabels([f"{a:g}" for a in alphas])
    ax.set_xlabel(r"Step target $i$ (mA cm$^{-2}$)")
    ax.set_ylabel(r"Membrane $\alpha$ scale factor")
    ax.set_title(r"(a) Dynamic $\lambda_{\min}$ after 10→$i$ step")
    for ia in range(len(alphas)):
        for ii in range(len(is_)):
            if not np.isnan(mat[ia, ii]):
                ax.text(ii, ia, f"{mat[ia,ii]:.1f}", ha="center", va="center", color="w" if mat[ia, ii] < 12 else "k", fontsize=7.5)
    fig.colorbar(im, ax=ax, shrink=0.85)

    # (b) Spatial mesh convergence
    ax = axs[1]
    sp = conv["spatial"]
    ns = [r["n_tot"] for r in sp[:-1]]
    ev = [max(r["rel_err_vs_finest_300s"]["V_cell"], 1e-12) for r in sp[:-1]]
    ea = [max(r["rel_err_vs_finest_300s"].get("F_w_an_mmol", 1e-12), 1e-12) for r in sp[:-1]]
    ech = [max(r["rel_err_vs_finest_300s"]["F_w_CH_mmol"], 1e-12) for r in sp[:-1]]
    es = [max(r["rel_err_vs_finest_300s"]["s_CL_avg"], 1e-12) for r in sp[:-1]]
    ax.loglog(ns, ev, "o-", label=r"$V_{\mathrm{cell}}$ (300 s)")
    ax.loglog(ns, ea, "d-", label=r"$F_{w,\mathrm{an}}$ (300 s)")
    ax.loglog(ns, ech, "s-", label=r"$F_{w,\mathrm{CH}}$ (300 s)")
    ax.loglog(ns, es, "^-", label=r"$s_{\mathrm{CL}}$ (300 s)")
    ax.set_xlabel(r"Total graded FV cells $N_{\mathrm{tot}}$ (ref: 100)")
    ax.set_ylabel("Relative error vs finest mesh")
    ax.set_title("(b) Graded-mesh spatial convergence")
    ax.legend(fontsize=7)

    # (c) Independent Radau IIA temporal convergence vs BDF (1e-7) ref
    ax = axs[2]
    rad = [r for r in conv["temporal_radau_crosscheck"]["radau_runs"] if r.get("ok", True)]
    rts = [r["rtol"] for r in rad]
    ax.loglog(rts, [max(r["err_V_300s"], 1e-12) for r in rad], "o-", label=r"$|\Delta V_{\mathrm{cell}}|$ (V)")
    ax.loglog(rts, [max(r["err_sCL_300s"], 1e-12) for r in rad], "s-", label=r"$|\Delta s_{\mathrm{CL}}|$")
    ax.loglog(rts, [max(r["err_FwAn_300s_mmol"], 1e-12) for r in rad], "^-", label=r"$|\Delta F_{w,\mathrm{an}}|$ (mmol/m²/s)")
    ax.loglog(rts, [max(r["err_FwCH_300s_mmol"], 1e-12) for r in rad], "d--", label=r"$|\Delta F_{w,\mathrm{CH}}|$ (mmol/m²/s)")
    ax.set_xlabel(r"Radau IIA tolerance $\mathrm{rtol}$ ($\mathrm{atol}=10^{-2}\mathrm{rtol}$)")
    ax.set_ylabel("Absolute error at t=300 s vs BDF (1e-7)")
    ax.set_title("(c) Independent Radau IIA vs BDF convergence")
    ax.legend(fontsize=7)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig5_onset_sensitivity_convergence.png"), dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    fig1_steady()
    fig2_transients_steps()
    fig3_operando()
    fig4_rh_diurnal()
    fig5_onset_conv()
    print(f"Saved 5 figures to {FIG_DIR}")
