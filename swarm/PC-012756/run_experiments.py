"""Reproducible computational suite for PC-012756.

Generates all verification tables, convergence studies, analytical limit checks,
nonlinear k(T) checks, HTM 316L ensemble parameter-space maps, ~2.5x inversion tables,
SLR->DLR bias maps, isolated-grad-T vs combined-gradient comparisons, and figures
in results/ next to this script.

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_experiments.py
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

THIS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(THIS_DIR))

from inversion import (
    THICKNESS_M, THERMAL_MODEL, PAIRS_C, PRESSURES_PA, Q_LO, Q_HI, TARGET,
    find_heat, make_cases, make_inversions, summarize_inversions,
)
from soret_robin_solver import (
    R_GAS,
    K316L_A,
    K316L_B,
    BulkParams,
    SurfaceParams,
    asymptotic_dlr_log_enh,
    bulk_resistance,
    bulk_resistance_exact_ei,
    get_htm_bulk_ensemble,
    get_htm_surface_ensemble,
    solve_dlr_profile,
    solve_slr_exact,
    solve_steady_state,
    solve_transient_fvm,
    temp_profile,
)

OUT = THIS_DIR / "results"
OUT.mkdir(parents=True, exist_ok=True)


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def write_inversions() -> tuple[dict, list[dict]]:
    """Write the steady inversion tables without running the transient study."""
    inv_rows, audit_rows = make_inversions()
    write_csv(OUT / "qstar_2p5x_inversion.csv", inv_rows)
    write_csv(OUT / "inversion_checks.csv", audit_rows)
    return summarize_inversions(inv_rows, audit_rows), inv_rows


def check_forcey_fluxes(inversions: list[dict]) -> dict:
    """Reinsert the three negative heats into the original differential law.

    Use the same Q for four fluxes at each pressure. The fitted target is only
    HC divided by the cold isothermal flux. CH and equal pressure are forward
    predictions, with no additional parameter adjustment.
    """
    rows = []
    d = THICKNESS_M
    cold, hot = 270 + 273.15, 330 + 273.15
    for case in make_cases():
        if case.bulk_id != "forcey_1988" or case.tag != "Ox":
            continue
        b, s, p = case.bulk, case.surface, case.p
        entry = next(r for r in inversions if r["Tc_C"] == 270 and r["model"] == case.label)
        q = float(entry["Q25_HC_Tc_kJ"]) * 1000
        cancel = np.exp(2*(b.ES + q)*(1/cold - 1/hot)/R_GAS)
        zero = solve_steady_state(d, hot, cold, p, p*cancel, b, q, s, s, THERMAL_MODEL)
        for n in (200, 400):
            row = {"Tc_C": 270, "Th_C": 330, "p1_Pa": p, "N": n,
                   "Q25_HC_Tc_kJmol": entry["Q25_HC_Tc_kJ"],
                   "zero_flux_pc_over_ph": f"{cancel:.10f}"}
            fv, steady, errors, spreads = {}, {}, [], []
            for label, a, z, pd in (("iso_c", cold, cold, 0.), ("HC", hot, cold, 0.),
                                    ("CH", cold, hot, 0.), ("equal_p_HC", hot, cold, p)):
                tm = (a + z)/2
                tau = d*d / b.D(tm)
                W = b.P(tm)/(d * s.kd(tm) * np.sqrt(p))
                # Long numerical horizon, not an estimate of experimental dwell time.
                end = 40*(1 + W)*tau
                steady[label] = solve_steady_state(d, a, z, p, pd, b, q, s, s, THERMAL_MODEL)["J"]
                res = solve_transient_fvm(d, a, z, p, pd, b, q, s, s, n, end,
                                          THERMAL_MODEL, "centered", rtol=1e-9, atol_scale=1e-11)
                fv[label] = res["J_R"]
                errors.append(abs(fv[label]/steady[label] - 1))
                spreads.append(res["J_spread_rel"])
                row[f"J_{label}_mol_m2_s"] = f"{steady[label]:.12e}"
                row[f"J_{label}_FVM_mol_m2_s"] = f"{fv[label]:.12e}"
            ratio = fv["HC"]/fv["iso_c"]
            if max(errors) > 2e-6 or max(spreads) > 1e-8 or abs(ratio-TARGET) > 3e-6:
                raise ArithmeticError(f"Forcey transient check failed at {p} Pa, N={n}")
            if abs(zero["J"]/steady["equal_p_HC"]) > 1e-10:
                raise ArithmeticError(f"Flux did not cancel at pressure ratio {cancel}")
            row.update({
                "E_HC_Tc_FVM": f"{ratio:.11f}",
                "abs_ratio_error": f"{abs(ratio-TARGET):.6e}",
                "max_rel_flux_error": f"{max(errors):.6e}",
                "max_rel_flux_spread": f"{max(spreads):.6e}",
            })
            rows.append(row)
    write_csv(OUT / "forcey_flux_check.csv", rows)
    return {f"N{n}": {field: max(float(r[field]) for r in rows if r["N"] == n)
                       for field in ("abs_ratio_error", "max_rel_flux_error", "max_rel_flux_spread")}
            for n in (200, 400)}


def plot_cold_reference(rows: list[dict]) -> None:
    """Show how both changes in the review can change the sign of the root."""
    names = list(get_htm_bulk_ensemble())
    roots = {(r["bulk"], int(r["Tc_C"]), r["regime_tag"], int(float(r["p1_Pa"]))):
             float(r["Q25_HC_Tc_kJ"]) for r in rows if r["regime_tag"] in ("Ox", "DLR")}
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.8))
    y = np.arange(len(names))[::-1]
    panels = [
        ("(a) Surface exchange at 270/330 °C", (-10, 21), 5, [
            ("Ox, 10² Pa", 270, "Ox", 100, "o", "#175F96"),
            ("Ox, 10⁴ Pa", 270, "Ox", 10000, "s", "#008677"),
            ("Ox, 10⁵ Pa", 270, "Ox", 100000, "^", "#B95800"),
            ("DLR", 270, "DLR", 10000, "D", "#393152")]),
        ("(b) Face temperatures in the diffusion limit", (-15, 45), 10, [
            ("210/270 °C", 210, "DLR", 10000, "o", "#175F96"),
            ("270/330 °C", 270, "DLR", 10000, "D", "#393152"),
            ("340/400 °C", 340, "DLR", 10000, "^", "#B95800")]),
    ]
    for ax, (title, bounds, step, series) in zip(axes, panels):
        ax.set_title(title, fontsize=11, loc="left", pad=28)
        ax.grid(False)
        ax.axvspan(bounds[0], 0, color="#eef3f9")
        ax.axvline(0, color="#243B51", lw=1.2)
        for j in range(len(names)-1):
            ax.axhline(j+.5, color="#d2d9df", lw=.7)
        for offset, (label, tc, regime, p, marker, color) in zip(
                np.linspace(.26, -.26, len(series)), series):
            q = [roots[(name, tc, regime, p)] for name in names]
            ax.scatter(q, y + offset, s=42, marker=marker, label=label,
                       color=color, edgecolors="white", linewidths=.55, zorder=3)
        ax.set_xlim(*bounds)
        ax.set_xticks(np.arange(np.ceil(bounds[0]/step)*step, bounds[1]+1, step))
        ax.xaxis.grid(True, alpha=.18)
        ax.set_yticks(y, [name.split("_")[0].title() for name in names])
        ax.set_ylim(-.5, len(names)-.5)
        ax.tick_params(axis="y", length=0, pad=6)
        ax.set_xlabel(r"Required $Q^*$ [kJ/mol]")
        ax.spines[["left", "right", "top"]].set_visible(False)
        ax.legend(loc="lower left", bbox_to_anchor=(0., 1.01, 1., .1), mode="expand",
                  fontsize=8.6, ncol=len(series), frameon=False, borderaxespad=0,
                  handletextpad=.3, handlelength=1)
    fig.suptitle("Hot loading at 2.5 times the cold isothermal flux", fontsize=14, y=.98)
    fig.tight_layout(rect=(0, 0, 1, .95), w_pad=2.5)
    fig.savefig(OUT / "cold_reference_sign.png", dpi=180)
    plt.close(fig)


def run_all() -> None:
    t_start = time.time()
    summary: dict = {"parameters": {}, "checks": {}, "key_results": {}}

    d = THICKNESS_M
    summary["parameters"] = {
        "wall_thickness_m": d,
        "inversions": {
            "target_ratio": TARGET, "p2_Pa": 0, "thermal_model": THERMAL_MODEL,
            "Q_search_kJmol": [Q_LO, Q_HI], "Tc_Th_pairs_C": PAIRS_C,
            "range_heated_side_C": [270, 400],
            "outside_heated_side_range_C": [[400, 460]],
            "references": ["cold", "arithmetic mean", "hot"],
            "p1_oxidised_grid_Pa": PRESSURES_PA,
            "matching": "keep D-scaled k_r, set k_d = k_r S_bulk^2 on each face",
            "range_convention": "min and max over discrete cases with roots in search interval",
        },
    }
    bulks_raw = get_htm_bulk_ensemble()
    surfs_raw = get_htm_surface_ensemble()

    # Classical D-scaled ensemble (plus unscaled sensitivity for H/T sources)
    bulks_D = {k: v.scaled_to_D("classical") for k, v in bulks_raw.items()}
    surfs_D = {k: v.scaled_to_D("classical") for k, v in surfs_raw.items()}

    # Matched surface sets for houben_2019 (D) keeping k_r(T) from perujo_low_1996 (D-scaled)
    # and also keeping raw perujo T rates (sensitivity check)
    h_bulk = bulks_D["houben_2019"]
    surf_clean_h = surfs_D["perujo_clean"].matched_to_bulk(h_bulk, keep="kr")
    surf_ox_h = surfs_D["perujo_oxidised"].matched_to_bulk(h_bulk, keep="kr")
    variants = {c.tag: c.surface for c in make_cases() if c.bulk_id == "houben_2019"}
    surf_ox_2x = variants["Ox_2x"]
    surf_ox_unsc = variants["Ox_unsc"]

    # Also log thermodynamic consistency checks of HTM datasets
    param_rows = []
    for name, b in bulks_raw.items():
        ratio = (b.P0 / b.P0_reported) if b.P0_reported else None
        dE = (b.EP - b.EP_reported) / 1e3 if b.EP_reported else None
        param_rows.append({
            "dataset": name,
            "kind": "bulk",
            "isotope_src": b.isotope_source,
            "D0_m2s": f"{b.D0:.3e}",
            "ED_kJmol": f"{b.ED/1e3:.2f}",
            "S0_molm3Pa05": f"{b.S0:.4f}",
            "ES_kJmol": f"{b.ES/1e3:.2f}",
            "P0_DS_ratio_to_rep": f"{ratio:.3f}" if ratio is not None else "n/a",
            "EP_minus_rep_kJmol": f"{dE:.2f}" if dE is not None else "n/a",
            "T_range_K": f"{b.T_range_K[0]:.2f}-{b.T_range_K[1]:.2f}",
            "note": b.note,
        })
    for name, s in surfs_raw.items():
        param_rows.append({
            "dataset": name,
            "kind": "surface",
            "isotope_src": s.isotope_source,
            "D0_m2s": f"kd0={s.kd0:.2e}",
            "ED_kJmol": f"Ekd={s.Ekd/1e3:.2f}",
            "S0_molm3Pa05": f"kr0={s.kr0:.2e} (S0={s.S0_eff:.4f})",
            "ES_kJmol": f"Ekr={s.Ekr/1e3:.2f} (ES={s.ES_eff/1e3:.2f})",
            "P0_DS_ratio_to_rep": "consistent",
            "EP_minus_rep_kJmol": "0.00",
            "T_range_K": f"{s.T_range_K[0]:.1f}-{s.T_range_K[1]:.1f}",
            "note": s.note,
        })
    write_csv(OUT / "htm_parameters.csv", param_rows)

    # ------------------------------------------------------------------
    # 1. Exact analytical checks & Ei vs Gauss-Legendre verification
    # ------------------------------------------------------------------
    Tc0, Th0 = 270.0 + 273.15, 330.0 + 273.15
    Tbar0 = 0.5 * (Tc0 + Th0)

    ei_errs = []
    for Qk in [-60.0, -30.0, 0.0, 20.0, 51.0, 80.0, 150.0]:
        Q = Qk * 1e3
        r_gl, _, _ = bulk_resistance(d, Th0, Tc0, h_bulk, Q, "linear", n_quad=64)
        r_ei = bulk_resistance_exact_ei(d, Th0, Tc0, h_bulk, Q)
        ei_errs.append(abs(r_gl - r_ei) / r_ei)
    # Note: at Q=51 kJ/mol, A=0 exact case handled

    # Verify exact analytical theorems numerically to machine precision:
    # (a) Isothermal limit (T0 == Td)
    p1_test, p2_test = 1.0e4, 0.0
    iso_dlr = solve_steady_state(d, Tbar0, Tbar0, p1_test, p2_test, h_bulk, 30e3)
    iso_dlr_exact = h_bulk.P(Tbar0) * np.sqrt(p1_test) / d
    err_iso_dlr = abs(iso_dlr["J"] - iso_dlr_exact) / iso_dlr_exact

    # (b) Isothermal SLR limit (D0 -> huge)
    huge_bulk = BulkParams("huge", "D", 1.0e6, 51e3, h_bulk.S0, h_bulk.ES, (300, 1000))
    iso_slr = solve_steady_state(d, Tbar0, Tbar0, 1.0, 0.0, huge_bulk, 30e3, surf_ox_h, surf_ox_h)
    iso_slr_exact = 0.5 * surf_ox_h.kd(Tbar0) * 1.0
    err_iso_slr = abs(iso_slr["J"] - iso_slr_exact) / iso_slr_exact

    # (c) Non-isothermal SLR exact closed form
    noniso_slr_errs = []
    for Qk in [-40.0, -7.0, 0.0, 20.0, 60.0]:
        for (Ta, Tb, pa, pb) in [(Th0, Tc0, 1.0, 0.0), (Tc0, Th0, 1.0, 0.0), (Th0, Tc0, 1.0, 1.0)]:
            num = solve_steady_state(d, Ta, Tb, pa, pb, huge_bulk, Qk * 1e3, surf_ox_h, surf_ox_h)["J"]
            ex = solve_slr_exact(Ta, Tb, pa, pb, Qk * 1e3, surf_ox_h, surf_ox_h)
            err = abs(num - ex) / max(abs(ex), surf_ox_h.kd(Th0) * max(pa, pb))
            noniso_slr_errs.append(err)

    # (d) Exact hot/cold asymmetry identities (DLR and SLR, p2=0)
    asym_dlr_errs, asym_slr_errs = [], []
    for Qk in [-40.0, -7.0, 0.0, 20.0, 80.0]:
        Q = Qk * 1e3
        beta = np.exp((h_bulk.ES + Q) / R_GAS * (1.0 / Tc0 - 1.0 / Th0))
        Jhc_d = solve_steady_state(d, Th0, Tc0, 1.0e4, 0.0, h_bulk, Q)["J"]
        Jch_d = solve_steady_state(d, Tc0, Th0, 1.0e4, 0.0, h_bulk, Q)["J"]
        asym_dlr_errs.append(abs(Jhc_d / Jch_d - beta) / beta)
        # Also verify with nonlinear k(T)!
        Jhc_dn = solve_steady_state(d, Th0, Tc0, 1.0e4, 0.0, h_bulk, Q, thermal_model="anl75_55")["J"]
        Jch_dn = solve_steady_state(d, Tc0, Th0, 1.0e4, 0.0, h_bulk, Q, thermal_model="anl75_55")["J"]
        asym_dlr_errs.append(abs(Jhc_dn / Jch_dn - beta) / beta)

        Jhc_s = solve_slr_exact(Th0, Tc0, 1.0, 0.0, Q, surf_ox_h, surf_ox_h)
        Jch_s = solve_slr_exact(Tc0, Th0, 1.0, 0.0, Q, surf_ox_h, surf_ox_h)
        asym_slr_errs.append(abs(Jhc_s / Jch_s - beta**2) / beta**2)

    # (e) Test equal-pressure crossover for fast, finite and asymmetric faces.
    cross_res = []
    for label, s0, sd in [
        ("DLR", None, None),
        ("Clean", surf_clean_h, surf_clean_h),
        ("Oxidised", surf_ox_h, surf_ox_h),
        ("Asym_clean_ox", surf_clean_h, surf_ox_h),
    ]:
        for p in [1.0, 1.0e3, 1.0e5]:
            sol_c = solve_steady_state(d, Th0, Tc0, p, p, h_bulk, -h_bulk.ES, s0, sd)
            sol_plus = solve_steady_state(d, Th0, Tc0, p, p, h_bulk, -h_bulk.ES + 100.0, s0, sd)
            sol_minus = solve_steady_state(d, Th0, Tc0, p, p, h_bulk, -h_bulk.ES - 100.0, s0, sd)
            J_scale = abs(sol_plus["J"])
            assert sol_plus["J"] > 0 and sol_minus["J"] < 0
            cross_res.append(abs(sol_c["J"]) / max(J_scale, 1e-300))

    # (f) Exact DLR ceiling check: J_HC / J_iso(Th) == 1 at Q* == ED
    J_hc_at_ED = solve_steady_state(d, Th0, Tc0, 1.0e4, 0.0, h_bulk, h_bulk.ED)["J"]
    J_iso_Th = solve_steady_state(d, Th0, Th0, 1.0e4, 0.0, h_bulk, h_bulk.ED)["J"]
    err_ceiling = abs(J_hc_at_ED / J_iso_Th - 1.0)

    # (g) Check J_HC < J_CH at Q* = -ES for finite rates with kd(Th) > kd(Tc).
    mid_dip = []
    for p in [1.0e2, 1.0e4, 1.0e5, 1.0e6]:
        jhc = solve_steady_state(d, Th0, Tc0, p, 0.0, h_bulk, -h_bulk.ES, surf_ox_h, surf_ox_h)
        jch = solve_steady_state(d, Tc0, Th0, p, 0.0, h_bulk, -h_bulk.ES, surf_ox_h, surf_ox_h)
        assert jhc["J"] < jch["J"]
        mid_dip.append({"p_Pa": p, "W0_HC": jhc["W0"], "J_HC_over_J_CH": jhc["J"] / jch["J"]})

    # Collect the checks before the independent time integration.
    summary["checks"] = {
        "max_rel_err_GL64_vs_exact_Ei": float(max(ei_errs)),
        "rel_err_iso_DLR": float(err_iso_dlr),
        "rel_err_iso_SLR": float(err_iso_slr),
        "max_rel_err_noniso_SLR": float(max(noniso_slr_errs)),
        "max_rel_err_DLR_asymmetry_linear_and_ANL": float(max(asym_dlr_errs)),
        "max_rel_err_SLR_asymmetry": float(max(asym_slr_errs)),
        "max_rel_crossover_residual_at_minus_ES": float(max(cross_res)),
        "rel_err_DLR_ceiling_at_Qstar_eq_ED": float(err_ceiling),
        "strict_dip_at_Qstar_eq_minus_ES_oxidised": mid_dip,
    }

    # ------------------------------------------------------------------
    # 2. Independent 1D transient PDE (centered FVM + BDF) convergence table
    # ------------------------------------------------------------------
    # Test 3 regimes: (1) DLR linear T, Q*=+30 kJ/mol; (2) Intermediate oxidised (p=1e4 Pa),
    # linear T, Q*=+30 kJ/mol; (3) Intermediate oxidised (p=1e4 Pa), ANL-75-55 k(T), Q*=-20 kJ/mol.
    # Also test (4) isothermal time-lag benchmark t_lag = d^2 / (6 D).
    D_mean = h_bulk.D(Tbar0)
    tau_D = d**2 / D_mean

    conv_cases = [
        ("DLR_HC_Q+30_linear", Th0, Tc0, 1.0e4, 0.0, 30.0e3, None, None, "linear", 3.0 * tau_D),
        ("Ox_HC_Q+30_p1e4_linear", Th0, Tc0, 1.0e4, 0.0, 30.0e3, surf_ox_h, surf_ox_h, "linear", 120.0 * tau_D),
        ("Ox_CH_Q-20_p1e4_anl", Tc0, Th0, 1.0e4, 0.0, -20.0e3, surf_ox_h, surf_ox_h, "anl75_55", 120.0 * tau_D),
        ("Iso_grad_Ox_Q+20_p1e4", Th0, Tc0, 1.0e4, 1.0e4, 20.0e3, surf_ox_h, surf_ox_h, "anl75_55", 120.0 * tau_D),
    ]
    conv_rows = []
    grids = [25, 50, 100, 200, 400, 800]  # 800 is one refinement beyond 400 relied upon
    for cname, Ta, Tb, pa, pb, Qv, s0, sd, tmod, t_end_case in conv_cases:
        exact = solve_steady_state(d, Ta, Tb, pa, pb, h_bulk, Qv, s0, sd, thermal_model=tmod)
        prev_err = None
        for N in grids:
            res = solve_transient_fvm(
                d, Ta, Tb, pa, pb, h_bulk, Qv, s0, sd,
                N=N, t_end=t_end_case, thermal_model=tmod, scheme="centered",
                rtol=1e-10, atol_scale=1e-12,
            )
            err_R = abs(res["J_R"] - exact["J"]) / abs(exact["J"])
            err_L = abs(res["J_L"] - exact["J"]) / abs(exact["J"])
            # Also check profile error vs exact integrating-factor profile
            C_ex = solve_dlr_profile(res["x_c"], d, Ta, Tb, exact["C0"], exact["J"], h_bulk, Qv, tmod)
            err_C_l2 = float(np.linalg.norm(res["C_final"] - C_ex) / max(np.linalg.norm(C_ex), 1e-300))
            order = (np.log2(prev_err / err_R) if (prev_err is not None and err_R > 0) else np.nan)
            conv_rows.append({
                "case": cname,
                "scheme": "centered_FVM",
                "N": N,
                "dx_um": f"{d/N*1e6:.2f}",
                "J_exact": f"{exact['J']:.8e}",
                "J_R_fvm": f"{res['J_R']:.8e}",
                "rel_err_J_R": f"{err_R:.3e}",
                "rel_err_J_L": f"{err_L:.3e}",
                "obs_order_J": f"{order:.2f}" if np.isfinite(order) else "-",
                "rel_L2_err_C": f"{err_C_l2:.3e}",
                "J_spread_rel": f"{res['J_spread_rel']:.2e}",
                "nfev": res["nfev"],
            })
            prev_err = err_R

        # Also cross-check Scharfetter-Gummel at N=100 (exact steady state up to local T linearization)
        res_sg = solve_transient_fvm(
            d, Ta, Tb, pa, pb, h_bulk, Qv, s0, sd,
            N=100, t_end=t_end_case, thermal_model=tmod, scheme="sg",
            rtol=1e-11, atol_scale=1e-13,
        )
        C_ex_sg = solve_dlr_profile(res_sg["x_c"], d, Ta, Tb, exact["C0"], exact["J"], h_bulk, Qv, tmod)
        conv_rows.append({
            "case": cname,
            "scheme": "SG_FVM",
            "N": 100,
            "dx_um": f"{d/100*1e6:.2f}",
            "J_exact": f"{exact['J']:.8e}",
            "J_R_fvm": f"{res_sg['J_R']:.8e}",
            "rel_err_J_R": f"{abs(res_sg['J_R'] - exact['J'])/abs(exact['J']):.3e}",
            "rel_err_J_L": f"{abs(res_sg['J_L'] - exact['J'])/abs(exact['J']):.3e}",
            "obs_order_J": "SG",
            "rel_L2_err_C": f"{np.linalg.norm(res_sg['C_final'] - C_ex_sg)/max(np.linalg.norm(C_ex_sg), 1e-300):.3e}",
            "J_spread_rel": f"{res_sg['J_spread_rel']:.2e}",
            "nfev": res_sg["nfev"],
        })
    write_csv(OUT / "pde_convergence.csv", conv_rows)

    # Time-tolerance convergence check (BDF rtol & t_end) at N=400 on Ox_HC_Q+30_p1e4_linear
    tconv_rows = []
    ex_tc = solve_steady_state(d, Th0, Tc0, 1.0e4, 0.0, h_bulk, 30.0e3, surf_ox_h, surf_ox_h)
    for rtol_v in [1e-4, 1e-6, 1e-8, 1e-10, 1e-12]:
        res = solve_transient_fvm(
            d, Th0, Tc0, 1.0e4, 0.0, h_bulk, 30.0e3, surf_ox_h, surf_ox_h,
            N=400, t_end=120.0 * tau_D, scheme="centered", rtol=rtol_v, atol_scale=rtol_v * 1e-2,
        )
        tconv_rows.append({
            "rtol": f"{rtol_v:.0e}",
            "t_end_over_tauD": "120.0",
            "rel_err_J_R": f"{abs(res['J_R'] - ex_tc['J'])/abs(ex_tc['J']):.3e}",
            "J_spread_rel": f"{res['J_spread_rel']:.3e}",
            "nfev": res["nfev"],
        })
    # Also check t_end/tau_D convergence
    for mult in [3.0, 10.0, 20.0, 40.0, 80.0, 120.0]:
        res = solve_transient_fvm(
            d, Th0, Tc0, 1.0e4, 0.0, h_bulk, 30.0e3, surf_ox_h, surf_ox_h,
            N=200, t_end=mult * tau_D, scheme="sg", rtol=1e-11, atol_scale=1e-13,
        )
        tconv_rows.append({
            "rtol": "1e-11 (SG)",
            "t_end_over_tauD": f"{mult:.1f}",
            "rel_err_J_R": f"{abs(res['J_R'] - ex_tc['J'])/abs(ex_tc['J']):.3e}",
            "J_spread_rel": f"{res['J_spread_rel']:.3e}",
            "nfev": res["nfev"],
        })
    write_csv(OUT / "pde_time_convergence.csv", tconv_rows)

    # Isothermal time-lag benchmark: t_lag = d^2 / (6 D)
    res_tl = solve_transient_fvm(
        d, Tbar0, Tbar0, 1.0e4, 0.0, h_bulk, 0.0, None, None,
        N=200, t_end=2.5 * tau_D, scheme="centered", rtol=1e-10, atol_scale=1e-12,
    )
    # Cumulative permeate Phi(t) = trapz(J_R(t))
    cum_phi = np.concatenate([[0.0], np.cumsum(0.5 * (res_tl["J_R_t"][:-1] + res_tl["J_R_t"][1:]) * np.diff(res_tl["t"]))])
    J_ss_iso = h_bulk.P(Tbar0) * np.sqrt(1.0e4) / d
    # Intercept of linear tail: t_lag = t_end - Phi(t_end) / J_ss
    t_lag_num = res_tl["t"][-1] - cum_phi[-1] / J_ss_iso
    t_lag_exact = tau_D / 6.0
    summary["checks"]["isothermal_time_lag_s_exact"] = float(t_lag_exact)
    summary["checks"]["isothermal_time_lag_s_num"] = float(t_lag_num)
    summary["checks"]["isothermal_time_lag_rel_err"] = float(abs(t_lag_num - t_lag_exact) / t_lag_exact)

    # Save transient breakthrough plot (Fig 1: Verification & breakthrough + profiles)
    res_hc_tr = solve_transient_fvm(
        d, Th0, Tc0, 1.0e4, 0.0, h_bulk, 30.0e3, surf_ox_h, surf_ox_h,
        N=200, t_end=35.0 * tau_D, scheme="centered", rtol=1e-9, atol_scale=1e-11,
    )
    res_ch_tr = solve_transient_fvm(
        d, Tc0, Th0, 1.0e4, 0.0, h_bulk, 30.0e3, surf_ox_h, surf_ox_h,
        N=200, t_end=35.0 * tau_D, scheme="centered", rtol=1e-9, atol_scale=1e-11,
    )

    # ------------------------------------------------------------------
    # 3. Linear T(x) vs nonlinear ANL-75-55 k(T) comparison
    # ------------------------------------------------------------------
    kt_rows = []
    for Tc_C in [270.0, 340.0, 400.0]:
        for dT in [60.0, 120.0, 200.0]:
            Tc, Th = Tc_C + 273.15, Tc_C + dT + 273.15
            T_mid_anl = float(temp_profile(np.array([0.5]), Th, Tc, "anl75_55")[0])
            dT_mid = T_mid_anl - 0.5 * (Tc + Th)
            for Qk in [-30.0, 0.0, 30.0, 60.0]:
                for reg, s0, sd in [("DLR", None, None), ("Ox_10kPa", surf_ox_h, surf_ox_h)]:
                    jl = solve_steady_state(d, Th, Tc, 1.0e4, 0.0, h_bulk, Qk * 1e3, s0, sd, "linear")["J"]
                    jn = solve_steady_state(d, Th, Tc, 1.0e4, 0.0, h_bulk, Qk * 1e3, s0, sd, "anl75_55")["J"]
                    kt_rows.append({
                        "Tc_C": Tc_C,
                        "dT_C": dT,
                        "Tmid_shift_K": f"{dT_mid:.3f}",
                        "Qstar_kJmol": Qk,
                        "regime": reg,
                        "J_linear": f"{jl:.6e}",
                        "J_ANL75_55": f"{jn:.6e}",
                        "rel_diff_pct": f"{100*(jn/jl - 1.0):+.3f}",
                    })
    write_csv(OUT / "nonlinear_kT_comparison.csv", kt_rows)

    # ------------------------------------------------------------------
    # 4. Asymptotic O(eps^2) vs exact DLR check
    # ------------------------------------------------------------------
    asymp_rows = []
    for Tc_C, dT in [(270.0, 60.0), (400.0, 60.0), (270.0, 120.0)]:
        Tc, Th = Tc_C + 273.15, Tc_C + dT + 273.15
        Tbar = 0.5 * (Tc + Th)
        for Qk in [-40.0, 0.0, 20.0, 60.0, 120.0]:
            for loading, Ta, Tb in [("HC", Th, Tc), ("CH", Tc, Th)]:
                J_ni = solve_steady_state(d, Ta, Tb, 1.0e4, 0.0, h_bulk, Qk * 1e3, thermal_model="anl75_55")["J"]
                for ref, Tr in [("Th", Th), ("Tmean", Tbar), ("Tc", Tc)]:
                    J_iso = solve_steady_state(d, Tr, Tr, 1.0e4, 0.0, h_bulk, Qk * 1e3)["J"]
                    ex_r = J_ni / J_iso
                    as_r = float(np.exp(asymptotic_dlr_log_enh(Tc, Th, h_bulk, Qk * 1e3, loading, ref, "anl75_55")))
                    asymp_rows.append({
                        "Tc_C": Tc_C, "dT_C": dT, "eps": f"{dT/Tbar:.4f}",
                        "Qstar_kJmol": Qk, "loading": loading, "ref": ref,
                        "exact_ratio": f"{ex_r:.4f}", "asymp_O2_ratio": f"{as_r:.4f}",
                        "rel_err_pct": f"{100*(as_r/ex_r - 1.0):+.2f}",
                    })
    write_csv(OUT / "asymptotic_verification.csv", asymp_rows)

    # ------------------------------------------------------------------
    # 5. HTM 316L Ensemble: Q* needed to reproduce 2.5x enhancement
    #    under T_c, T_mean, and T_h references, and W=0 (DLR) / clean / oxidised
    # ------------------------------------------------------------------
    inv_summary, inv_rows = write_inversions()
    summary["key_results"].update(inv_summary)
    summary["checks"]["forcey_cold_reference_inversion"] = check_forcey_fluxes(inv_rows)

    # Check the sign of equal-pressure flux including each exact crossover.
    # Use zero when Q* = -E_S, after checking the raw numerical residual.
    iso_sign_rows = []
    for bname, b_obj in bulks_D.items():
        values = {-33.0, -30.0, -23.0, -18.51, -18.5, -13.1, -12.47, -7.0, -5.0, -1.0, 0.0, 10.0, 20.0}
        for Qk in sorted(values):
            # At Tc=270, Th=330, p1=p2=1e4 Pa
            j_dlr = solve_steady_state(d, Th0, Tc0, 1e4, 1e4, b_obj, Qk * 1e3, thermal_model="anl75_55")["J"]
            j_ox = solve_steady_state(
                d, Th0, Tc0, 1e4, 1e4, b_obj, Qk * 1e3,
                surfs_D["perujo_oxidised"].matched_to_bulk(b_obj, "kr"),
                surfs_D["perujo_oxidised"].matched_to_bulk(b_obj, "kr"),
                thermal_model="anl75_55",
            )["J"]
            if abs(Qk * 1e3 + b_obj.ES) < 1e-8:
                assert max(abs(j_dlr), abs(j_ox)) < 1e-18
                j_dlr = j_ox = 0.0
            else:
                assert j_dlr * (Qk + b_obj.ES/1e3) > 0 and j_dlr * j_ox > 0
            iso_sign_rows.append({
                "bulk": bname,
                "ES_kJmol": f"{b_obj.ES/1e3:.2f}",
                "Qstar_kJmol": Qk,
                "Q_plus_ES_kJmol": f"{Qk + b_obj.ES/1e3:+.2f}",
                "J_iso_grad_DLR_molm2s": f"{j_dlr:+.4e}",
                "J_iso_grad_Ox_molm2s": f"{j_ox:+.4e}",
                "direction": "H->C" if j_dlr > 0 else ("C->H" if j_dlr < 0 else "ZERO"),
                "ox_over_dlr": f"{j_ox/j_dlr:.4f}" if abs(j_dlr) > 1e-30 else "n/a",
            })
    write_csv(OUT / "isolated_gradT_flux.csv", iso_sign_rows)

    # ------------------------------------------------------------------
    # 6. Apparent-Q* bias when SLR / intermediate W is misanalyzed as DLR
    # ------------------------------------------------------------------
    # Method A: Hot/cold asymmetry ratio J_HC / J_CH (p2=0)
    # Method B: Signed equal-pressure flux and zero-flux pressure ratio
    # Method C: Single-direction enhancement ratio J_HC / J_iso(T_ref) (p2=0)
    bias_rows = []
    W_grid = np.logspace(-3, 3, 61)
    Q_true_list = [-30.0, -15.0, -7.0, 0.0, 10.0, 20.0, 40.0, 80.0]
    inv_dT = 1.0 / Tc0 - 1.0 / Th0
    max_asym_bias_map = {}
    bias_by_heat = {}

    for Qk in Q_true_list:
        Q = Qk * 1e3
        biases_A = []
        biases_C_mean = []
        for W_tgt in W_grid:
            # Construct symmetric surface params yielding W_iso(Tbar) = W_tgt at p1=1e4 Pa
            p_ref = 1.0e4
            kd_ref = h_bulk.P(Tbar0) / (d * W_tgt * np.sqrt(p_ref))
            kd0 = kd_ref * np.exp((surf_ox_h.Ekr + 2.0 * h_bulk.ES) / (R_GAS * Tbar0))
            s_tmp = SurfaceParams("tmp", "D", kd0, surf_ox_h.Ekr + 2.0 * h_bulk.ES, kd0 / h_bulk.S0**2, surf_ox_h.Ekr, (400, 1000))
            jhc = solve_steady_state(d, Th0, Tc0, p_ref, 0.0, h_bulk, Q, s_tmp, s_tmp)["J"]
            jch = solve_steady_state(d, Tc0, Th0, p_ref, 0.0, h_bulk, Q, s_tmp, s_tmp)["J"]
            # Method A: DLR asymmetry formula => Q*_app = ln(Jhc/Jch) * R / (1/Tc - 1/Th) - E_S
            Q_app_A = np.log(jhc / jch) * R_GAS / inv_dT - h_bulk.ES
            bias_A = (Q_app_A - Q) / 1e3
            biases_A.append(bias_A)

            # Method C: Enhancement vs T_mean inverted via DLR formula
            j_iso_m = solve_steady_state(d, Tbar0, Tbar0, p_ref, 0.0, h_bulk, Q, s_tmp, s_tmp)["J"]
            ratio_m = jhc / j_iso_m
            def dlr_ratio(q_kJ):
                return solve_steady_state(d, Th0, Tc0, p_ref, 0.0, h_bulk,
                                          q_kJ * 1e3, thermal_model="linear")["J"] / J_ss_iso
            Q_app_C = find_heat(dlr_ratio, ratio_m)  # kJ/mol
            bias_C = Q_app_C - Qk if Q_app_C is not None else np.nan
            biases_C_mean.append(bias_C)

            # Method B: Isolated-grad-T zero-flux pressure ratio (always exact -> 0 bias!)
            # and flux-magnitude suppression factor J_iso_grad(W) / J_iso_grad(DLR)
            if abs(np.log10(W_tgt) - round(np.log10(W_tgt))) < 1e-6:
                j_ig_w = solve_steady_state(d, Th0, Tc0, p_ref, p_ref, h_bulk, Q, s_tmp, s_tmp)["J"]
                j_ig_d = solve_steady_state(d, Th0, Tc0, p_ref, p_ref, h_bulk, Q, None, None)["J"]
                # Naive DLR inversion from flux magnitude J_ig_w (since J_ig_d ~ monotonic in Q*)
                if abs(Q + h_bulk.ES) > 100.0:
                    f_ig = lambda Qv: solve_steady_state(d, Th0, Tc0, p_ref, p_ref, h_bulk, Qv, None, None)["J"] - j_ig_w
                    Q_app_B = brentq(f_ig, -150e3, 150e3, xtol=1e-6)
                    bias_B = (Q_app_B - Q) / 1e3
                else:
                    bias_B = 0.0
                bias_rows.append({
                    "Q_true_kJmol": Qk,
                    "W_iso_Tmean": f"{W_tgt:.3e}",
                    "Q_app_asym_kJmol": f"{Q_app_A/1e3:.2f}",
                    "bias_asym_kJmol": f"{bias_A:+.2f}",
                    "bias_asym_SLR_exact": f"{(Q + h_bulk.ES)/1e3:+.2f}",
                    "Q_app_enh_Tmean_kJmol": f"{Q_app_C:.2f}" if Q_app_C is not None else "n/a",
                    "bias_enh_Tmean_kJmol": f"{bias_C:+.2f}" if np.isfinite(bias_C) else "n/a",
                    "bias_isograd_mag_kJmol": f"{bias_B:+.2f}",
                    "isograd_suppression": f"{j_ig_w/j_ig_d:.4f}" if Q != -h_bulk.ES else "n/a",
                })
        bias_by_heat[Qk] = biases_A
        max_asym_bias_map[f"Q_{Qk:+.0f}"] = {
            "min_bias_kJmol": float(np.min(biases_A)),
            "W_at_sampled_min": float(W_grid[np.argmin(biases_A)]),
            "max_bias_kJmol": float(np.max(biases_A)),
            "SLR_exact_bias_kJmol": float((Q + h_bulk.ES) / 1e3),
        }
    write_csv(OUT / "slr_dlr_qstar_bias.csv", bias_rows)
    summary["key_results"]["sampled_asymmetry_bias_houben_Tc270_linear"] = max_asym_bias_map

    # Also test finite downstream back-pressure p2/p1 in {0, 0.01, 0.1, 0.5, 1.0}
    p2_rows = []
    for p2_frac in [0.0, 0.01, 0.1, 0.5, 1.0]:
        p1 = 1.0e4
        p2 = p1 * p2_frac
        for Qk in [-30.0, -7.0, 0.0, 20.0, 60.0]:
            for tag, s0, sd in [("DLR", None, None), ("Ox_10kPa", surf_ox_h, surf_ox_h)]:
                jhc = solve_steady_state(d, Th0, Tc0, p1, p2, h_bulk, Qk * 1e3, s0, sd, "anl75_55")["J"]
                jch = solve_steady_state(d, Tc0, Th0, p1, p2, h_bulk, Qk * 1e3, s0, sd, "anl75_55")["J"]
                j_m = solve_steady_state(d, Tbar0, Tbar0, p1, p2, h_bulk, Qk * 1e3, s0, sd)["J"]
                j_c = solve_steady_state(d, Tc0, Tc0, p1, p2, h_bulk, Qk * 1e3, s0, sd)["J"]
                j_h = solve_steady_state(d, Th0, Th0, p1, p2, h_bulk, Qk * 1e3, s0, sd)["J"]
                if p2 == p1:
                    # Isothermal equal-pressure denominators vanish identically.
                    assert max(abs(j_c), abs(j_m), abs(j_h)) < 1e-18
                    j_c = j_m = j_h = 0.0
                    if Qk * 1e3 == -h_bulk.ES:
                        assert max(abs(jhc), abs(jch)) < 1e-18
                        jhc = jch = 0.0
                p2_rows.append({
                    "p2_over_p1": p2_frac,
                    "Qstar_kJmol": Qk,
                    "regime": tag,
                    "J_HC_mol_m2_s": f"{jhc:.8e}",
                    "J_CH_mol_m2_s": f"{jch:.8e}",
                    "J_HC_over_J_CH": f"{jhc/jch:.4f}" if abs(jch) > 1e-30 else "n/a",
                    "HC_vs_Tc": f"{jhc/j_c:.4f}" if abs(j_c) > 1e-30 else "n/a",
                    "HC_vs_Tmean": f"{jhc/j_m:.4f}" if abs(j_m) > 1e-30 else "n/a",
                    "HC_vs_Th": f"{jhc/j_h:.4f}" if abs(j_h) > 1e-30 else "n/a",
                    "CH_vs_Tc": f"{jch/j_c:.4f}" if abs(j_c) > 1e-30 else "n/a",
                    "CH_vs_Tmean": f"{jch/j_m:.4f}" if abs(j_m) > 1e-30 else "n/a",
                    "CH_vs_Th": f"{jch/j_h:.4f}" if abs(j_h) > 1e-30 else "n/a",
                })
    write_csv(OUT / "finite_downstream_pressure.csv", p2_rows)

    # Transition pressures p* (W_iso = 1) at the face and mean temperatures
    pstar_rows = []
    for T_C in sorted({t for a, b in PAIRS_C for t in (a, (a+b)/2, b)}):
        T = T_C + 273.15
        for bname in ["houben_2019", "reiter_1996", "forcey_1988", "xiukui_1989"]:
            bo = bulks_D[bname]
            sc = surfs_D["perujo_clean"].matched_to_bulk(bo, "kr")
            so = surfs_D["perujo_oxidised"].matched_to_bulk(bo, "kr")
            pstar_c = (bo.P(T) / (d * sc.kd(T))) ** 2
            pstar_o = (bo.P(T) / (d * so.kd(T))) ** 2
            # Also molecular-factor sensitivity (2x on kd, kr -> 0.25x on p*)
            pstar_rows.append({
                "T_C": T_C,
                "bulk": bname,
                "pstar_clean_Pa": f"{pstar_c:.3e}",
                "pstar_ox_Pa": f"{pstar_o:.3e}",
                "pstar_ox_2xrate_Pa": f"{0.25*pstar_o:.3e}",
            })
    write_csv(OUT / "transition_pressures.csv", pstar_rows)

    # ------------------------------------------------------------------
    # 7. Figures from the inversion table and forward calculations
    # ------------------------------------------------------------------
    plt.rcParams.update({
        "font.size": 10,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.alpha": 0.28,
        "lines.linewidth": 1.8,
    })

    plot_cold_reference(inv_rows)

    # Fig 1: PDE verification — grid convergence + transient breakthrough
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4))
    ax = axes[0]
    for cname, label, marker in [
        ("DLR_HC_Q+30_linear", "DLR, H→C, Q*=+30, linear T", "o"),
        ("Ox_HC_Q+30_p1e4_linear", "Ox (10 kPa), H→C, Q*=+30, linear T", "s"),
        ("Ox_CH_Q-20_p1e4_anl", "Ox (10 kPa), C→H, Q*=-20, ANL k(T)", "^"),
        ("Iso_grad_Ox_Q+20_p1e4", "Equal p, Ox (10 kPa), Q*=+20, ANL k(T)", "d"),
    ]:
        sub = [r for r in conv_rows if r["case"] == cname and r["scheme"] == "centered_FVM"]
        Ns = np.array([int(r["N"]) for r in sub], dtype=float)
        errs = np.array([float(r["rel_err_J_R"]) for r in sub])
        ax.loglog(Ns, errs, marker=marker, label=label)
    Nref = np.array([25.0, 800.0])
    ax.loglog(Nref, 3.0e-3 * (25.0 / Nref) ** 2, "k--", lw=1.2, label=r"$O(N^{-2})$ slope")
    ax.set_xlabel("Grid cells $N$ ($d = 1$ mm)")
    ax.set_ylabel("Relative flux error $|J_{\\rm FVM} - J_{\\rm exact}| / |J_{\\rm exact}|$")
    ax.set_title("(a) Centered FVM Steady-State Convergence")
    ax.set_ylim(7e-11, 1e-2)
    ax.legend(fontsize=7.8, loc="lower left")

    ax = axes[1]
    ex_hc = solve_steady_state(d, Th0, Tc0, 1e4, 0.0, h_bulk, 30e3, surf_ox_h, surf_ox_h)["J"]
    ex_ch = solve_steady_state(d, Tc0, Th0, 1e4, 0.0, h_bulk, 30e3, surf_ox_h, surf_ox_h)["J"]
    j_iso_m_ox = solve_steady_state(d, Tbar0, Tbar0, 1e4, 0.0, h_bulk, 0.0, surf_ox_h, surf_ox_h)["J"]
    ax.plot(res_hc_tr["t"] / tau_D, res_hc_tr["J_R_t"] / j_iso_m_ox, label="H→C transient ($Q^*=+30$)")
    ax.axhline(ex_hc / j_iso_m_ox, ls="--", lw=1.1, color="C0", label="H→C steady")
    ax.plot(res_ch_tr["t"] / tau_D, res_ch_tr["J_R_t"] / j_iso_m_ox, label="C→H transient ($Q^*=+30$)")
    ax.axhline(ex_ch / j_iso_m_ox, ls="--", lw=1.1, color="C1", label="C→H steady")
    ax.set_xlabel(r"Dimensionless time $t / \tau_D$ ($\tau_D = d^2 / D(\bar{T})$)")
    ax.set_ylabel(r"Normalized exit flux $J(d,t) / J_{\rm iso}(\bar{T})$")
    ax.set_title("(b) Transient Breakthrough (Ox 316L, $p_1=10$ kPa)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "fig1_verification_convergence.png", dpi=180)
    plt.close(fig)

    # Fig 2: Reference-temperature degeneracy — Enhancement vs Q* for Tc, Tmean, Th (H->C & C->H)
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.5), sharey=True)
    ref_colors = {"Tc": "C3", "Tmean": "C0", "Th": "C2"}
    for ax, loading, title in [
        (axes[0], "HC", r"(a) Hot-face loaded (H$\to$C), DLR, 270/330 $^\circ$C"),
        (axes[1], "CH", r"(b) Cold-face loaded (C$\to$H), DLR, 270/330 $^\circ$C"),
    ]:
        Ta, Tb = (Th0, Tc0) if loading == "HC" else (Tc0, Th0)
        Qs = np.linspace(-60, 200, 131) if loading == "HC" else np.linspace(-220, 40, 131)
        for ref, rlab in [("Tc", r"$T_{\rm ref} = T_c$"), ("Tmean", r"$T_{\rm ref} = T_{\rm mean}$"), ("Th", r"$T_{\rm ref} = T_h$")]:
            Tr = {"Tc": Tc0, "Tmean": Tbar0, "Th": Th0}[ref]
            arrs = []
            for bname in ["houben_2019", "reiter_1996", "forcey_1988", "xiukui_1989"]:
                bo = bulks_D[bname]
                j_iso = solve_steady_state(d, Tr, Tr, 1e4, 0.0, bo, 0.0)["J"]
                vals = np.array([solve_steady_state(d, Ta, Tb, 1e4, 0.0, bo, q * 1e3, thermal_model="anl75_55")["J"] / j_iso for q in Qs])
                arrs.append(vals)
                if bname == "houben_2019":
                    ax.plot(Qs, vals, color=ref_colors[ref], label=f"{rlab} (houben_2019)")
            arrs = np.array(arrs)
            ax.fill_between(Qs, arrs.min(axis=0), arrs.max(axis=0), color=ref_colors[ref], alpha=0.18)
        ax.axhline(2.5, color="k", ls="--", lw=1.1, label="Target 2.5×")
        ax.axhline(1.0, color="gray", ls=":", lw=1.0)
        ax.axvline(0, color="0.5", ls=":", lw=0.9)
        ax.set_xlabel(r"Heat of transport $Q^*$ [kJ/mol] ($Q^*>0$: H$\to$C)")
        ax.set_title(title)
        ax.set_yscale("log")
        ax.set_ylim(0.19, 20)
        ax.set_yticks([0.25, 0.5, 1, 2.5, 5, 10, 20], ["0.25", "0.5", "1", "2.5", "5", "10", "20"])
        ax.set_xlim(Qs[0], Qs[-1])
    axes[0].set_ylabel(r"Enhancement ratio $J_{\rm non\text{-}iso} / J_{\rm iso}(T_{\rm ref})$")
    axes[0].legend(fontsize=7.2, loc="upper left")
    fig.tight_layout()
    fig.savefig(OUT / "fig2_enhancement_vs_qstar_refs.png", dpi=180)
    plt.close(fig)

    # Fig 3: Kim profile for HC contours, linear profile for the bias sweep
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.6))
    logW_g = np.linspace(-3, 3, 61)
    Q_g = np.linspace(-50.0, 120.0, 69)
    Z_tc = np.zeros((len(Q_g), len(logW_g)))
    Z_tm = np.zeros((len(Q_g), len(logW_g)))
    p_ref = 1.0e4
    for j, lW in enumerate(logW_g):
        Wt = 10.0 ** lW
        kd_ref = h_bulk.P(Tbar0) / (d * Wt * np.sqrt(p_ref))
        kd0 = kd_ref * np.exp((surf_ox_h.Ekr + 2.0 * h_bulk.ES) / (R_GAS * Tbar0))
        st = SurfaceParams("t", "D", kd0, surf_ox_h.Ekr + 2.0 * h_bulk.ES, kd0 / h_bulk.S0**2, surf_ox_h.Ekr, (400, 1000))
        jc = solve_steady_state(d, Tc0, Tc0, p_ref, 0.0, h_bulk, 0.0, st, st)["J"]
        jm = solve_steady_state(d, Tbar0, Tbar0, p_ref, 0.0, h_bulk, 0.0, st, st)["J"]
        for i, qk in enumerate(Q_g):
            jhc = solve_steady_state(d, Th0, Tc0, p_ref, 0.0, h_bulk, qk * 1e3, st, st, "anl75_55")["J"]
            Z_tc[i, j] = jhc / jc
            Z_tm[i, j] = jhc / jm


    ax = axes[0]
    im = ax.pcolormesh(logW_g, Q_g, np.log10(Z_tm), shading="auto", cmap="RdBu_r", vmin=-0.8, vmax=0.8)
    cs1 = ax.contour(logW_g, Q_g, Z_tc, levels=[2.5], colors=["C3"], linewidths=2.2)
    cs2 = ax.contour(logW_g, Q_g, Z_tm, levels=[2.5], colors=["k"], linewidths=2.2)
    ax.clabel(cs1, fmt="2.5× (vs Tc)", fontsize=8)
    ax.clabel(cs2, fmt="2.5× (vs Tmean)", fontsize=8)
    ax.set_xlabel(r"$\log_{10} W_{\rm iso}(\bar{T})$  [DLR $\leftarrow$ | $\to$ SLR]")
    ax.set_ylabel(r"$Q^*$ [kJ/mol]")
    ax.set_title(r"(a) Hot loading, Kim $k(T)$, 270/330 °C")
    fig.colorbar(im, ax=ax, label=r"$\log_{10}(J_{\rm H\to C} / J_{\rm iso}(\bar{T}))$")

    ax = axes[1]
    for qk, col in [(-30, "C4"), (-15, "C5"), (-7, "k"), (0, "C0"), (20, "C2"), (40, "C3"), (80, "C1")]:
        ax.plot(np.log10(W_grid), bias_by_heat[qk], color=col, label=f"$Q^*={qk:+.0f}$ kJ/mol")
    ax.axhline(0.0, color="gray", ls=":", lw=1.0)
    ax.set_xlabel(r"$\log_{10} W_{\rm iso}(\bar{T})$  [DLR $\leftarrow$ | $\to$ SLR]")
    ax.set_ylabel(r"Asymmetry bias $Q^*_{\rm app,DLR} - Q^*$ [kJ/mol]")
    ax.set_title(r"(b) Bias from the flux ratio, linear $T(x)$")
    ax.legend(fontsize=7.5, loc="upper left", ncol=1)
    fig.tight_layout()
    fig.savefig(OUT / "fig3_qstar_W_map_and_bias.png", dpi=180)
    plt.close(fig)

    # Fig 4: Isolated-grad-T flux & sign crossover theorem Q* = -ES + concentration profiles
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4))
    ax = axes[0]
    Q_iso = np.linspace(-40.0, 40.0, 161)
    for bname, col in [("houben_2019", "C0"), ("reiter_1996", "C1"), ("forcey_1988", "C2"), ("xiukui_1989", "C3")]:
        bo = bulks_D[bname]
        jvals = np.array([solve_steady_state(d, Th0, Tc0, 1e4, 1e4, bo, q * 1e3, thermal_model="anl75_55")["J"] for q in Q_iso])
        ax.plot(Q_iso, jvals * 1e9, color=col, label=f"{bname} ($E_S={bo.ES/1e3:.1f}$)")
        ax.axvline(-bo.ES / 1e3, color=col, ls=":", lw=1.0, alpha=0.8)
    ax.axhline(0.0, color="k", lw=1.0)
    ax.axvline(0, color="0.4", lw=0.8)
    ax.set_xlabel(r"$Q^*$ [kJ/mol]")
    ax.set_ylabel(r"Isolated-$\nabla T$ flux $J$ [nmol m$^{-2}$ s$^{-1}$]")
    ax.set_title(r"(a) Exact Crossover $Q^* = -E_S$ ($p_1=p_2=10$ kPa, DLR)")
    ax.legend(fontsize=7.3, loc="upper left")

    ax = axes[1]
    xs_p = np.linspace(0.0, d, 201)
    for qk, col in [(-30.0, "C4"), (0.0, "C0"), (30.0, "C2"), (60.0, "C3")]:
        s_d = solve_steady_state(d, Th0, Tc0, 1e4, 0.0, h_bulk, qk * 1e3, None, None, "anl75_55")
        c_d = solve_dlr_profile(xs_p, d, Th0, Tc0, s_d["C0"], s_d["J"], h_bulk, qk * 1e3, "anl75_55")
        ax.plot(xs_p * 1e3, c_d, color=col, label=f"DLR $Q^*={qk:+.0f}$")
        s_o = solve_steady_state(d, Th0, Tc0, 1e4, 0.0, h_bulk, qk * 1e3, surf_ox_h, surf_ox_h, "anl75_55")
        c_o = solve_dlr_profile(xs_p, d, Th0, Tc0, s_o["C0"], s_o["J"], h_bulk, qk * 1e3, "anl75_55")
        ax.plot(xs_p * 1e3, c_o, color=col, ls="--", label=f"Ox $Q^*={qk:+.0f}$")
    ax.set_xlabel("Position $x$ [mm] ($x=0$: 330 °C, $x=1$: 270 °C)")
    ax.set_ylabel(r"Concentration $C(x)$ [mol m$^{-3}$]")
    ax.set_title(r"(b) Houben profiles, DLR and Ox at 10 kPa")
    ax.set_ylim(-0.1, 4.25)
    ax.legend(fontsize=7.0, ncol=2, loc="upper right")
    fig.tight_layout()
    fig.savefig(OUT / "fig4_crossover_and_profiles.png", dpi=180)
    plt.close(fig)

    # Fig 5: Operating pressure sweep (clean vs oxidised) across 1 Pa to 10 MPa at 270/330 C
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4))
    ps = np.logspace(0, 7, 71)
    ax = axes[0]
    for label, s0, sd, col, ls in [
        ("Clean (matched D-scaled)", surf_clean_h, surf_clean_h, "C2", "-"),
        ("Oxidised (matched D-scaled)", surf_ox_h, surf_ox_h, "C0", "-"),
        ("Oxidised (2× rates)", surf_ox_2x, surf_ox_2x, "C1", "--"),
        ("Oxidised (unscaled T rates)", surf_ox_unsc, surf_ox_unsc, "C3", ":"),
    ]:
        # Plot effective W_iso(Tmean)
        Ws = [h_bulk.P(Tbar0) / (d * s0.kd(Tbar0) * np.sqrt(p)) for p in ps]
        ax.loglog(ps, Ws, color=col, ls=ls, label=label)
    ax.axhline(1.0, color="k", ls="--", lw=1.0, label="Transition $W=1$")
    ax.axvspan(1e2, 1e5, color="gray", alpha=0.12, label="Ox pressure span")
    ax.set_xlabel("Upstream pressure $p_1$ [Pa]")
    ax.set_ylabel(r"Permeation number $W_{\rm iso}(\bar{T})$")
    ax.set_title(r"(a) Surface Regime vs Pressure ($d=1$ mm, 300 $^\circ$C)")
    ax.legend(fontsize=7.5)

    ax = axes[1]
    for qk, col in [(-30.0, "C4"), (0.0, "C0"), (20.0, "C2"), (60.0, "C3")]:
        enh_tm = []
        enh_tc = []
        for p in ps:
            jh = solve_steady_state(d, Th0, Tc0, p, 0.0, h_bulk, qk * 1e3, surf_ox_h, surf_ox_h, "anl75_55")["J"]
            jm = solve_steady_state(d, Tbar0, Tbar0, p, 0.0, h_bulk, qk * 1e3, surf_ox_h, surf_ox_h)["J"]
            jc = solve_steady_state(d, Tc0, Tc0, p, 0.0, h_bulk, qk * 1e3, surf_ox_h, surf_ox_h)["J"]
            enh_tm.append(jh / jm)
            enh_tc.append(jh / jc)
        ax.semilogx(ps, enh_tm, color=col, ls="-", label=f"vs $T_{{\\rm mean}}$, $Q^*={qk:+.0f}$")
        ax.semilogx(ps, enh_tc, color=col, ls="--", label=f"vs $T_c$, $Q^*={qk:+.0f}$")
    ax.axhline(2.5, color="k", ls=":", lw=1.1)
    ax.axvspan(1e2, 1e5, color="gray", alpha=0.12)
    ax.set_xlabel("Upstream pressure $p_1$ [Pa]")
    ax.set_ylabel(r"Enhancement $J_{\rm H\to C} / J_{\rm iso}(T_{\rm ref})$")
    ax.set_title(r"(b) Oxidised 316L Enhancement vs Pressure (270/330 $^\circ$C)")
    ax.set_ylim(0.0, 8.0)
    ax.legend(fontsize=6.8, ncol=2, loc="upper left", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(OUT / "fig5_pressure_regime_sweep.png", dpi=180)
    plt.close(fig)

    summary["files_written"] = sorted({"summary.json"} | {p.name for p in OUT.iterdir() if p.suffix in (".csv", ".png")})
    with (OUT / "summary.json").open("w") as f:
        json.dump(summary, f, indent=2, allow_nan=False)
        f.write("\n")

    print(f"Completed in {time.time() - t_start:.2f} s")
    print(json.dumps(summary["checks"], indent=2))
    print(json.dumps(summary["key_results"]["inversion_checks"], indent=2))
    print("DLR ensemble 2.5x summary (Tc=270 C):")
    print(json.dumps(summary["key_results"]["dlr_ensemble_2p5x"]["Tc_270C"], indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inversions-only", action="store_true",
                        help="regenerate only the two main inversion CSVs and print the ranges")
    args = parser.parse_args()
    if args.inversions_only:
        print(json.dumps(write_inversions()[0], indent=2, allow_nan=False))
    else:
        run_all()
