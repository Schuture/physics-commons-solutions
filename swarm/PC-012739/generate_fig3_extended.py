#!/usr/bin/env python3
"""Regenerate the 4-regime intact-film operating map and check it against 1D PDE cases.

The classifier and front ODE are in regime_model.py. The earlier buried-junction
pinhole-shunt regime has been withdrawn because an oxide-only pore terminates on
the p+ emitter in parallel with the oxide rather than the buried n-p+ junction.
Panels (b, c) read the 1D intact-film sweeps produced by run_all.py.
Run --reuse-spots to redraw from the stored 1D comparison runs.
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
import numpy as np

from model1d_transient import run_transient_1d
from params import NM, HR, MA_CM2
from regime_model import (
    T_STAR, REGIME_KEY, critical_D, critical_D_moving_target, front_parameters,
    map_params, map_metadata, reduced_map,
)

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
FIGS = HERE / "figs"
OUTPUT = DATA / "regime_map_5regime.json"


def one_spot(p, name, L_nm, D, n=241, dt_h=5.0):
    case = p.with_updates(L_0=L_nm * NM, D_ion=D)
    r = run_transient_1d(T_STAR, 50.0, case, N_ox=n, dt_max=dt_h * HR,
                         growth_factor=1.06, screening_mode="miec")
    out = {
        "case": name, "L_nm": L_nm, "D_ion_m2s": D,
        "v_diss_nm_h": case.v_diss0 * HR / NM,
        "N_ox": n, "dt_max_h": dt_h, "steps": r["steps"],
        "J0_mA_cm2": r["J"][0] / MA_CM2,
        "Jmin_mA_cm2": float(np.min(r["J"]) / MA_CM2),
        "Jend_mA_cm2": r["J"][-1] / MA_CM2,
        "L_end_nm": r["L"][-1] / NM,
        "t_pass_50_h": r["t_pass_50"] / HR if r["t_pass_50"] is not None else None,
        "t_diss_fail_h": r["t_diss_fail"] / HR if r["t_diss_fail"] is not None else None,
    }
    print("  1D comparison", out, flush=True)
    return out


def transient_checks(p):
    # Intact-film 1D MIEC checks spanning all four regimes, including below and
    # above the full-passivation half-current thickness L_pass_min = 10.675 nm.
    cases = [
        ("thin_below_lpassmin", 5.0, 1e-21),
        ("thin_passivation_before_diss", 20.0, 1e-21),
        ("dissolution_dom", 40.0, 1e-25),
        ("stable_window", 100.0, 1e-25),
        ("sacrificial_renewal", 150.0, 3e-24),
        ("passivation_dom", 150.0, 1e-23),
        ("ohmic_limited", 1500.0, 1e-25),
    ]
    spots = [one_spot(p, *row) for row in cases]
    fine = one_spot(p, "passivation_finer", 150.0, 1e-23, n=481, dt_h=2.5)
    thin_fine = [
        one_spot(p, "thin_5nm_finer", 5.0, 1e-21, n=481, dt_h=2.5),
        one_spot(p, "thin_20nm_finer", 20.0, 1e-21, n=481, dt_h=2.5),
        one_spot(p, "renewal_150nm_finer", 150.0, 3e-24, n=481, dt_h=2.5),
    ]
    control = one_spot(p.with_updates(v_diss0=0.0), "renewal_no_stripping", 150.0, 3e-24)

    pt = p.with_updates(L_0=100 * NM, D_ion=1e-21)
    rdt = run_transient_1d(60 * HR, 20.0, pt, N_ox=121, dt_max=0.25 * HR,
                           growth_factor=1.04, screening_mode="miec")
    dt_check = {"steps": rdt["steps"],
                "J_25h_mA_cm2": float(np.interp(25 * HR, rdt["t"], rdt["J"]) / MA_CM2)}
    # Set E_s to zero in the ion equations only. In the charged case,
    # the flag also changes the Poisson Neumann boundary in the Newton step.
    miec = run_transient_1d(1200 * HR, 10.0, pt, N_ox=61, dt_max=8 * HR,
                            screening_mode="miec", screen_background=True)
    mpnp = run_transient_1d(500 * HR, 20.0, pt, N_ox=61, dt_max=5 * HR,
                            screening_mode="mpnp", gamma_cat=0.0, screen_background=True)
    screened = {
        "psi_bg_zero_miec_t_bt_h": miec["t_bt"] / HR if miec["t_bt"] else None,
        "psi_bg_zero_miec_J_min_mA_cm2": float(np.min(miec["J"]) / MA_CM2),
        "psi_bg_zero_miec_J_end_mA_cm2": float(miec["J"][-1] / MA_CM2),
        "psi_bg_zero_mpnp_g0_pass_500h": float(mpnp["pass_frac"][-1]),
        "psi_bg_zero_mpnp_g0_J_500h_mA_cm2": float(mpnp["J"][-1] / MA_CM2),
        "psi_bg_zero_mpnp_g0_dpsi_ox_500h_V": float(mpnp["dpsi_ox"][-1]),
    }
    return {"pde_spot_checks": spots, "passivation_refinement": fine,
            "additional_refinements": thin_fine,
            "thin_boundary_pde_brackets": thin_boundary_pde_checks(p),
            "no_stripping_control": control, "dt_max_0p25h_check": dt_check,
            "buried_junction_screened_Es0_sensitivity": screened}


def thin_boundary_pde_checks(p):
    """Bracket N_ox=241 1D MIEC PDE half-current D_crit near L_pass_min (12, 15, 20 nm)."""
    front = front_parameters(p, mobility="vacancy")
    J_half = 0.5 * p.J_L
    rows = []
    for L_nm in (12.0, 15.0, 20.0):
        t_lim = min(T_STAR, L_nm * NM / p.v_diss0)
        D_fix = critical_D(L_nm, p, front, p.v_diss0, t_lim)
        D_mov = critical_D_moving_target(L_nm, p, front, p.v_diss0, T_STAR)
        lo, hi = 0.65 * D_mov, 1.15 * D_mov

        def hits(D):
            case = p.with_updates(L_0=L_nm * NM, D_ion=D)
            r = run_transient_1d(T_STAR, 50.0, case, N_ox=241, dt_max=2.5 * HR,
                                 growth_factor=1.06, screening_mode="miec")
            return float(np.min(r["J"])) <= J_half

        while hits(lo):
            lo *= 0.7
        while not hits(hi):
            hi *= 1.4
        for _ in range(6):
            mid = float(np.sqrt(lo * hi))
            if hits(mid):
                hi = mid
            else:
                lo = mid
        D_mid = float(np.sqrt(lo * hi))
        row = {
            "L_nm": L_nm, "N_ox": 241, "dt_max_h": 2.5,
            "D_fixed_m2s": D_fix, "D_moving_m2s": D_mov,
            "D_pde_lo_m2s": lo, "D_pde_hi_m2s": hi, "D_pde_mid_m2s": D_mid,
            "ratio_pde_over_moving": D_mid / D_mov,
        }
        print("  thin boundary PDE bracket", row, flush=True)
        rows.append(row)
    return rows


def plot_map(p, front, L, D, reg, spots, rm):
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8), layout="constrained")
    ax = axes[0, 0]
    colors = ["#359865", "#8a6fb0", "#ef9b37", "#c64c48"]
    names = ["Stable at 1000 h", "Ohmic limit", "Self-passivation",
             "Uniform dissolution"]
    cmap = ListedColormap(colors)
    norm = BoundaryNorm(np.arange(5) - 0.5, cmap.N)
    ax.pcolormesh(L, D, reg, cmap=cmap, norm=norm, shading="nearest")
    l_pmin = front["L_pass_min_nm"]
    for x in (l_pmin, front["L_diss_nm"], front["L_ohm_nm"]):
        ax.axvline(x, color="white", ls="--", lw=1.0)
    # Draw the passivation boundary for L_pass_min < L_0 < L_ohm.
    # Below L_diss, the earlier of dissolution and horizon sets the time limit.
    x = np.geomspace(l_pmin * 1.001, front["L_ohm_nm"] * 0.999, 260)
    coupled = [critical_D(y, p, front, p.v_diss0, min(T_STAR, y * NM / p.v_diss0)) for y in x]
    zero = [critical_D(y, p, front, 0.0) for y in x]
    ax.plot(x, coupled, "k-", lw=1.9, label=r"Coupled ($v_{\rm diss}=0.05$ nm/h)")
    ax.plot(x, zero, "k:", lw=1.7, label=r"No stripping ($v_{\rm diss}=0$)")
    for sc in spots:
        ax.plot(sc["L_nm"], sc["D_ion_m2s"], "o", mfc="white", mec="black", ms=6, mew=1.1)
    ax.set(xscale="log", yscale="log", xlim=(L[0], L[-1]), ylim=(D[0], D[-1]))
    ax.set_xlabel(r"Initial thickness $L_0$ (nm)")
    ax.set_ylabel(r"$D_{\rm ion}$ (m$^2$ s$^{-1}$)")
    ax.set_title("(a) Intact-film 1000 h map (buried $n$-$p^+$-Si, no pinholes)\n"
                 r"$\lambda_{\rm vac}(\nu=0.1)$, $v_{\rm diss}=0.05$ nm/h, $\sigma_{e,0}=3\times10^{-4}$ S/m")
    ax.legend(handles=[Patch(facecolor=c, label=n) for c, n in zip(colors, names)],
              fontsize=8, loc="lower left", framealpha=0.94)

    ax = axes[0, 1]
    Lg = np.array(rm["L_grid_nm"])
    Dg = np.array(rm["D_grid_m2s"])
    Qm = np.array(rm["Q_fuel_C_cm2"])
    mesh = ax.pcolormesh(Lg, Dg, np.log10(np.maximum(Qm, 1e-1)),
                         shading="nearest", cmap="viridis")
    fig.colorbar(mesh, ax=ax, label=r"$\log_{10}[Q/({\rm C\,cm}^{-2})]$")
    ax.set(xscale="log", yscale="log", xlim=(Lg[0], Lg[-1]), ylim=(Dg[0], Dg[-1]))
    ax.set_xlabel(r"Initial thickness $L_0$ (nm)")
    ax.set_ylabel(r"$D_{\rm ion}$ (m$^2$ s$^{-1}$)")
    ax.set_title("(b) Delivered charge without pinholes\n1D simulation to 1000 h or film stop")

    ax = axes[1, 0]
    for alpha, col, ls in [(0, "#128055", "-"), (1, "#c56310", "--"), (2, "#744897", ":")]:
        row = rm["defect_coupled_pareto"][f"alpha_{alpha:.1f}"]
        ax.semilogx(row["nd_factor"], row["Q_fuel_C_cm2"], color=col, ls=ls,
                    lw=2.2, marker="o", ms=3.5, label=rf"$\alpha={alpha}$")
    ax.set_xlabel(r"Defect density relative to baseline, $h$")
    ax.set_ylabel(r"Maximum $Q$ over five $L_0$ (C cm$^{-2}$)")
    ax.set_title("(c) Defect sweep without pinholes, 2000 h\n"
                 r"$D_{\rm ion}\propto h^\alpha,\quad \sigma_{e,0}\propto h$")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=9)

    ax = axes[1, 1]
    x_s = np.geomspace(l_pmin * 1.002, front["L_ohm_nm"] * 0.998, 220)
    f_const = front_parameters(p, mobility="constant")
    p_nu1 = p.with_updates(N_d0=1.0 * p.c_max)
    f_nu1_vac = front_parameters(p_nu1, mobility="vacancy")
    p_fast = p.with_updates(v_diss0=0.20 * NM / HR)
    f_fast = front_parameters(p_fast, mobility="vacancy")

    curves = [
        (r"Baseline: $\lambda_{\rm vac}$, $\nu=0.1$, $v_{\rm diss}=0.05$ nm/h",
         [critical_D(y, p, front, p.v_diss0, min(T_STAR, y * NM / p.v_diss0)) for y in x_s],
         "#14598a", "-", 2.3),
        (r"Constant mobility: $\lambda_{\rm const}$, $\nu=0.1$, $0.05$ nm/h",
         [critical_D(y, p, f_const, p.v_diss0, min(T_STAR, y * NM / p.v_diss0)) for y in x_s],
         "#128055", "--", 1.9),
        (r"Higher traps: $\lambda_{\rm vac}$, $\nu=1$, $0.05$ nm/h",
         [critical_D(y, p_nu1, f_nu1_vac, p.v_diss0, min(T_STAR, y * NM / p.v_diss0)) for y in x_s],
         "#744897", "-.", 1.9),
        (r"Faster stripping: $\lambda_{\rm vac}$, $\nu=0.1$, $0.20$ nm/h",
         [critical_D(y, p_fast, f_fast, p_fast.v_diss0, min(T_STAR, y * NM / p_fast.v_diss0)) for y in x_s],
         "#c56310", "-", 1.7),
        (r"No stripping: $\lambda_{\rm vac}$, $\nu=0.1$, $v_{\rm diss}=0$",
         [critical_D(y, p, front, 0.0, T_STAR) for y in x_s],
         "#444444", ":", 1.8),
    ]
    for lbl, ys, col, ls, lw in curves:
        ax.loglog(x_s, ys, color=col, ls=ls, lw=lw, label=lbl)
    ax.axvline(front["L_diss_nm"], color="#aa3131", ls=":", lw=1.1)
    ax.text(front["L_diss_nm"] * 1.08, 6.2e-23, r"$L_{\rm diss}=50$ nm", color="#922421", fontsize=8.2)
    ax.set(xlim=(10.0, 1200.0), ylim=(1e-26, 1e-22))
    ax.set_xlabel(r"Initial thickness $L_0$ (nm)")
    ax.set_ylabel(r"Critical diffusivity $D_{\rm crit}$ (m$^2$ s$^{-1}$)")
    ax.set_title("(d) Sensitivity of intact-film passivation boundary\n"
                 r"Mobility law ($\lambda_{\rm vac}$ vs $\lambda_{\rm const}$), $\nu$, and stripping rate")
    ax.grid(alpha=0.22, which="both")
    ax.legend(fontsize=7.3, loc="lower left", framealpha=0.94)
    FIGS.mkdir(exist_ok=True)
    fig.savefig(FIGS / "fig3_regime_map_pareto.png", dpi=165)
    plt.close(fig)


def main(reuse_spots=False):
    rm = json.loads((DATA / "regime_map.json").read_text())
    p = map_params()
    front = front_parameters(p, mobility="vacancy")
    front_const = front_parameters(p, mobility="constant")
    L = np.geomspace(1.0, 2500.0, 180)
    D = np.geomspace(1e-26, 1e-18, 160)
    reg, counts = reduced_map(L, D, p, mobility="vacancy")
    meta = map_metadata(p)
    print(f"Intact-film cutoffs (nm): L_pass_min={front['L_pass_min_nm']:.4f}, "
          f"L_diss={front['L_diss_nm']:.2f}, L_ohm={front['L_ohm_nm']:.4f}")
    print("Map counts (4 intact-film regimes)", counts, flush=True)
    if reuse_spots:
        stored = json.loads(OUTPUT.read_text())
        checks = {key: stored[key] for key in (
            "pde_spot_checks", "passivation_refinement", "additional_refinements",
            "thin_boundary_pde_brackets", "no_stripping_control", "dt_max_0p25h_check",
            "buried_junction_screened_Es0_sensitivity")}
    else:
        checks = transient_checks(p)
    payload = {
        "schema_note": (
            "Historical filename retained. Regime 4 (pinhole_shunt) was withdrawn "
            "for the buried n-p+ junction; four intact-film regimes remain."
        ),
        **meta, **front,
        "L_grid_nm": L.tolist(), "D_grid_m2s": D.tolist(),
        "D_pass_20nm_coupled_m2s": critical_D(20, p, front, p.v_diss0, min(T_STAR, 20 * NM / p.v_diss0)),
        "D_pass_50nm_coupled_m2s": critical_D(50, p, front, p.v_diss0),
        "D_pass_150nm_coupled_m2s": critical_D(150, p, front, p.v_diss0),
        "D_pass_150nm_coupled_const_m2s": critical_D(150, p, front_const, p.v_diss0),
        "D_pass_150nm_nodiss_m2s": critical_D(150, p, front, 0.0),
        "regime_key": REGIME_KEY, "regime_counts_180x160": counts,
        "test_order": [
            "initial ohmic",
            "passivation by earlier of dissolution and horizon (requires L_0 >= L_pass_min)",
            "uniform dissolution",
            "stable within horizon (intact-film 1D tests only)",
        ],
        "spot_scope": "1D intact-film MIEC comparisons only. Film stop at 0.5 nm. t_pass_50 uses half initial current.",
        **checks,
    }
    OUTPUT.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")
    plot_map(p, front, L, D, reg, checks["pde_spot_checks"], rm)
    print("Wrote regime_map_5regime.json and Fig. 3")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse-spots", action="store_true",
                        help="Read stored 1D comparisons and recompute the reduced map")
    main(parser.parse_args().reuse_spots)
