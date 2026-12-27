#!/usr/bin/env python3
"""Regenerate the reduced regime map and check it against unshunted 1D cases.

The classifier, initial pinhole screen and front ODE are in regime_model.py.
Panels (b,c) read the separate unshunted sweeps produced by run_all.py.
Run --reuse-spots to redraw from the stored comparison runs.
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
    T_STAR, VOC_THRESHOLD, REGIME_KEY, critical_D, front_parameters,
    map_params, map_metadata, pinhole_crossing_nm, reduced_map,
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
        "J0_mA_cm2": r["J"][0] / MA_CM2, "Jend_mA_cm2": r["J"][-1] / MA_CM2,
        "L_end_nm": r["L"][-1] / NM,
        "t_pass_50_h": r["t_pass_50"] / HR if r["t_pass_50"] is not None else None,
        "t_diss_fail_h": r["t_diss_fail"] / HR if r["t_diss_fail"] is not None else None,
    }
    print("  1D comparison", out, flush=True)
    return out


def transient_checks(p):
    # No shunt in any 1D run. Two points are in the stable class.
    cases = [
        ("stable_window", 100.0, 1e-25),
        ("sacrificial_renewal", 150.0, 3e-24),
        ("dissolution_dom", 40.0, 1e-25),
        ("passivation_dom", 150.0, 1e-23),
        ("ohmic_limited", 1500.0, 1e-25),
    ]
    spots = [one_spot(p, *row) for row in cases]
    fine = one_spot(p, "passivation_finer", 150.0, 1e-23, n=481, dt_h=2.5)
    control = one_spot(p.with_updates(v_diss0=0.0), "renewal_no_stripping", 150.0, 3e-24)

    pt = p.with_updates(L_0=100 * NM, D_ion=1e-21)
    rdt = run_transient_1d(60 * HR, 20.0, pt, N_ox=121, dt_max=0.25 * HR,
                           growth_factor=1.04, screening_mode="miec")
    dt_check = {"steps": rdt["steps"],
                "J_25h_mA_cm2": np.interp(25 * HR, rdt["t"], rdt["J"]) / MA_CM2}
    # Set E_s to zero in the ion equations only. In the charged case,
    # the flag also changes the Poisson Neumann boundary in the Newton step.
    miec = run_transient_1d(1200 * HR, 10.0, pt, N_ox=61, dt_max=8 * HR,
                            screening_mode="miec", screen_background=True)
    mpnp = run_transient_1d(500 * HR, 20.0, pt, N_ox=61, dt_max=5 * HR,
                            screening_mode="mpnp", gamma_cat=0.0, screen_background=True)
    screened = {
        "psi_bg_zero_miec_t_bt_h": miec["t_bt"] / HR if miec["t_bt"] else None,
        "psi_bg_zero_miec_J_min_mA_cm2": np.min(miec["J"]) / MA_CM2,
        "psi_bg_zero_miec_J_end_mA_cm2": miec["J"][-1] / MA_CM2,
        "psi_bg_zero_mpnp_g0_pass_500h": mpnp["pass_frac"][-1],
        "psi_bg_zero_mpnp_g0_J_500h_mA_cm2": mpnp["J"][-1] / MA_CM2,
        "psi_bg_zero_mpnp_g0_dpsi_ox_500h_V": mpnp["dpsi_ox"][-1],
    }
    return {"pde_spot_checks": spots, "passivation_refinement": fine,
            "no_stripping_control": control, "dt_max_0p25h_check": dt_check,
            "buried_junction_screened_Es0_sensitivity": screened}


def plot_map(p, front, L, D, reg, spots, rm):
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 8.7), layout="constrained")
    ax = axes[0, 0]
    colors = ["#359865", "#8a6fb0", "#ef9b37", "#c64c48", "#347bb0"]
    names = ["Stable at 1000 h", "Ohmic limit", "Self-passivation",
             "Dissolution", "Pinhole shunt"]
    cmap = ListedColormap(colors)
    norm = BoundaryNorm(np.arange(6) - 0.5, cmap.N)
    ax.pcolormesh(L, D, reg, cmap=cmap, norm=norm, shading="nearest")
    lpin = pinhole_crossing_nm(p)
    for x in (lpin, front["L_diss_nm"], front["L_ohm_nm"]):
        ax.axvline(x, color="white", ls="--", lw=1.0)
    # Draw the passivation boundary only where the initial screens allow it.
    # Below the dissolution thickness, the first event wins.
    x = np.geomspace(lpin, front["L_ohm_nm"] * 0.999, 240)
    coupled = [critical_D(y, p, front, p.v_diss0, min(T_STAR, y * NM / p.v_diss0)) for y in x]
    zero = [critical_D(y, p, front, 0.0) for y in x]
    ax.plot(x, coupled, "k-", lw=1.8)
    ax.plot(x, zero, "k:", lw=1.7)
    for sc in spots:
        ax.plot(sc["L_nm"], sc["D_ion_m2s"], "o", mfc="white", mec="black", ms=6, mew=1.1)
    ax.set(xscale="log", yscale="log", xlim=(L[0], L[-1]), ylim=(D[0], D[-1]))
    ax.set_xlabel(r"Initial thickness $L_0$ (nm)")
    ax.set_ylabel(r"$D_{\rm ion}$ (m$^2$ s$^{-1}$)")
    ax.set_title("(a) Reduced 1000 h map, 50 nm radius\n"
                 r"$\rho_{\rm pin}=10^5 e^{-L_0/(25\,{\rm nm})}$ cm$^{-2}$, shunt if $V_{\rm oc}<0.75 V_0$")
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
    ds = np.linspace(15, 60, 91)
    for q, col, ls in [(0.90, "#744897", "-."), (0.80, "#c56310", "--"),
                       (0.75, "#14598a", "-"), (0.70, "#128055", ":"), (0.50, "#666666", "--")]:
        points = [pinhole_crossing_nm(p.with_updates(L_pin_char=d * NM), q) for d in ds]
        ax.plot(ds, points, color=col, ls=ls, lw=2.4 if q == VOC_THRESHOLD else 1.7,
                label=f"{100*q:.0f}%")
    ax.axhline(front["L_diss_nm"], color="#aa3131", ls=":", lw=1.3)
    ax.text(16, 51.3, "50 nm dissolution limit", color="#922421", fontsize=8.5)
    ax.scatter([p.L_pin_char / NM], [lpin], color="#14598a", edgecolor="white", s=45, zorder=8)
    ax.annotate(f"Baseline {lpin:.2f} nm", xy=(25.0, lpin), xytext=(34.0, 15.0),
                arrowprops={"arrowstyle": "->", "color": "#14598a"},
                fontsize=8.5, color="#14598a")
    ax.set(xlim=(15, 60), ylim=(8, 95))
    ax.set_xlabel(r"Assumed density decay length $d$ (nm)")
    ax.set_ylabel(r"Shunt crossing $L_{\rm pin}$ (nm)")
    ax.set_title("(d) Sensitivity to the pinhole screen\n"
                 r"$\rho_{\rm pin}=10^5 e^{-L_0/d}$ cm$^{-2}$, required fraction $V_{\rm oc}/V_0$")
    ax.grid(alpha=0.20)
    ax.legend(fontsize=8, loc="upper left", ncol=2)
    FIGS.mkdir(exist_ok=True)
    fig.savefig(FIGS / "fig3_regime_map_pareto.png", dpi=165)
    plt.close(fig)


def main(reuse_spots=False):
    rm = json.loads((DATA / "regime_map.json").read_text())
    p = map_params()
    front = front_parameters(p)
    L = np.geomspace(1.0, 2500.0, 180)
    D = np.geomspace(1e-26, 1e-18, 160)
    reg, counts, ratios = reduced_map(L, D, p)
    k = int(np.flatnonzero(ratios >= VOC_THRESHOLD)[0])
    meta = map_metadata(p)
    print(f"Pinholes: root {meta['L_pin_crossing_nm']:.6f} nm, first grid pass {L[k]:.6f} nm")
    print("Map counts", counts, flush=True)
    if reuse_spots:
        stored = json.loads(OUTPUT.read_text())
        checks = {key: stored[key] for key in (
            "pde_spot_checks", "passivation_refinement", "no_stripping_control",
            "dt_max_0p25h_check", "buried_junction_screened_Es0_sensitivity")}
    else:
        checks = transient_checks(p)
    payload = {
        **meta, **front,
        "L_pin_cut_nm": L[k],
        "L_pin_cut_definition": "Legacy first passing grid point. Use L_pin_crossing_nm for the continuous crossing.",
        "L_pin_last_failing_grid_nm": L[k - 1],
        "L_pin_first_passing_grid_nm": L[k],
        "V_oc_ratio_at_bracket": [ratios[k - 1], ratios[k]],
        "L_grid_nm": L.tolist(), "V_oc_ratio": ratios.tolist(), "D_grid_m2s": D.tolist(),
        "D_pass_50nm_coupled_m2s": critical_D(50, p, front, p.v_diss0),
        "D_pass_150nm_coupled_m2s": critical_D(150, p, front, p.v_diss0),
        "D_pass_150nm_nodiss_m2s": critical_D(150, p, front, 0.0),
        "regime_key": REGIME_KEY, "regime_counts_180x160": counts,
        "test_order": ["initial ohmic", "initial shunt", "passivation by earlier of dissolution and horizon", "dissolution", "stable within horizon"],
        "spot_scope": "1D unshunted MIEC comparisons only. Film stop at 0.5 nm. t_pass_50 uses half initial current.",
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
