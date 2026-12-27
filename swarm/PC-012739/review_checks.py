#!/usr/bin/env python3
"""Recompute the sensitivity tables and analytic checks in sections 3 and 5.3.

Run with python3 review_checks.py. No stored results or long transient runs
are needed. See CHECKS.md for the circuit identities and bounds.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from model1d_transient import vacancy_mobility_lambda, constant_mobility_lambda
from model2d_pinhole import solve_pinhole_voc_via_jv
from params import NM
from regime_model import (
    VOC_THRESHOLD, front_parameters, intact_voc, map_metadata, map_params,
    pinhole_crossing_nm, pinhole_inputs, reduced_map, voc_fraction,
)

HERE = Path(__file__).resolve().parent
DECAYS_NM = (15, 25, 40, 60)
THRESHOLDS = (0.50, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90)
GRID_L = np.geomspace(1.0, 2500.0, 180)
GRID_D = np.geomspace(1e-26, 1e-18, 160)


def series_area(L_nm, p):
    """R_s = (1-f)*R_pin/rho in ohm m^2, derived directly from geometry."""
    L = L_nm * NM
    f0 = p.rho_pin0 * math.pi * p.a_pin0**2
    b = math.pi * p.a_pin0 / 4.0
    return (L + b) * (math.exp(L / p.L_pin_char) - f0) / (p.kappa_el * f0)


def original_ratio(L_nm, p):
    return solve_pinhole_voc_via_jv(*pinhole_inputs(L_nm * NM, p)) / intact_voc(p)


def current_residual(L_nm, p, ratio):
    """Independent calculation at fixed test voltage, per intact area."""
    v = ratio * intact_voc(p)
    i = v / series_area(L_nm, p)
    vd = v + i * L_nm * NM / p.sigma_e0
    return p.J_L - i - p.J_0_buried * math.expm1(vd / (p.n_id_buried * p.v_th))


def constant_control(p):
    """Analytic maximum for the map's ohmic circuit with constant density."""
    p = p.with_updates(L_pin_char=math.inf)
    u = p.n_id_buried * p.v_th
    b = math.pi * p.a_pin0 / 4.0
    f0 = p.rho_pin0 * math.pi * p.a_pin0**2
    c = p.kappa_el * f0 / (1.0 - f0)
    diode_at_max = p.sigma_e0 * u / b
    i = p.J_L + p.J_0_buried - diode_at_max
    vd = u * math.log(diode_at_max / p.J_0_buried)
    lmax = (vd / i - b / c) / (1.0 / c + 1.0 / p.sigma_e0)
    vmax = i * (lmax + b) / c
    rmax = vmax / intact_voc(p)
    assert 2.0 <= lmax / NM <= 2000.0
    assert abs(rmax - voc_fraction(lmax / NM, p)) < 1e-11
    assert rmax < VOC_THRESHOLD
    # All 1-nm increments over the review range, plus the analytic maximizer.
    dense = np.arange(2.0, 2001.0)
    ratios = np.array([voc_fraction(x, p) for x in dense])
    assert np.all(ratios <= rmax + 1e-12)
    peaks = int(np.argmax(ratios))
    samples = []
    for x in (2, 10, 25, 29, 50, 100, 150, 200, 300, lmax / NM, 500, 1000, 2000):
        exact = voc_fraction(x, p)
        original = original_ratio(x, p)
        assert abs(exact - original) < 2e-4
        samples.append({"L_nm": x, "V_oc_ratio": exact, "original_JV_ratio": original})
    return {
        "density_cm2": p.rho_pin0 / 1e4, "a_nm": p.a_pin0 / NM,
        "R_series_b_m": b, "area_fraction": f0, "C_S_m": c,
        "intact_current_at_max_A_m2": i, "diode_voltage_at_max_V": vd,
        "peak_L_nm": lmax / NM, "max_V_oc_V": vmax, "max_V_oc_ratio": rmax,
        "grid_2_to_2000_nm_step_1": {
            "n": len(dense), "peak_L_nm": float(dense[peaks]),
            "max_ratio": float(ratios[peaks]),
            "passing_count_75pct": int(np.count_nonzero(ratios >= VOC_THRESHOLD)),
        },
        "samples": samples,
    }


def baseline_grid_check(p):
    """Direct comparison to the posted nested routine on the original grid."""
    old = np.array([original_ratio(x, p) for x in GRID_L])
    new = np.array([voc_fraction(x, p) for x in GRID_L])
    fail_old, fail_new = old < VOC_THRESHOLD, new < VOC_THRESHOLD
    assert np.array_equal(fail_old, fail_new)
    assert np.all(np.isfinite(old))
    first = int(np.flatnonzero(~fail_old)[0])
    return {
        "n_thicknesses": len(GRID_L),
        "n_classification_differences": int(np.count_nonzero(fail_old != fail_new)),
        "max_abs_fraction_difference": float(np.max(abs(old - new))),
        "last_failing_nm": float(GRID_L[first - 1]),
        "first_passing_nm": float(GRID_L[first]),
        "original_ratios_at_bracket": old[first-1:first+1].tolist(),
        "direct_ratios_at_bracket": new[first-1:first+1].tolist(),
    }


def cutoff_sweep(p):
    """Cross-check each thickness root by current balance and the posted J-V."""
    rows = []
    limit_nm = front_parameters(p)["L_diss_nm"]
    for d in DECAYS_NM:
        pd = p.with_updates(L_pin_char=d * NM)
        for q in THRESHOLDS:
            root = pinhole_crossing_nm(pd, q)
            assert root is not None
            # Re-solve a current residual at fixed test voltage instead of V_oc(L).
            direct = brentq(current_residual, 1.0, 2500.0, args=(pd, q), xtol=1e-11)
            assert abs(root - direct) < 1e-8
            assert abs(voc_fraction(root, pd) - q) < 1e-10
            # The previous solver has nested current/voltage tolerances. Test
            # both sides at the precision used to state the boundary in nm.
            left = original_ratio(root - 0.1, pd)
            right = original_ratio(root + 0.1, pd)
            assert left < q < right
            reg, counts, ratios = reduced_map(GRID_L, GRID_D, pd, q)
            first = int(np.flatnonzero(ratios >= q)[0])
            assert GRID_L[first - 1] < root <= GRID_L[first]
            assert np.all(np.diff(ratios) >= -1e-11)
            assert np.all(reg[:, :first] == 4)
            width = max(0.0, limit_nm - root)
            if width == 0.0:
                assert counts[3] == 0
            rows.append({
                "decay_nm": d, "V_oc_threshold_fraction": q,
                "crossing_nm": root, "fixed_voltage_crossing_nm": direct,
                "original_JV_ratios_at_root_minus_plus_0p1nm": [left, right],
                "last_failing_grid_nm": float(GRID_L[first - 1]),
                "first_passing_grid_nm": float(GRID_L[first]),
                "max_dissolution_interval_width_nm": width,
                "n_dissolution_grid_points": counts[3],
                "n_shunt_grid_points": counts[4],
            })
    return rows


def bounds(p):
    """Values used in the monotonicity and 60 nm exclusion checks."""
    b = math.pi * p.a_pin0 / 4.0
    c0 = p.kappa_el * p.rho_pin0 * math.pi * p.a_pin0**2
    dmax = max(DECAYS_NM) * NM
    u = p.n_id_buried * p.v_th
    cutoff = 0.5 * (math.sqrt(b * b + 4 * b * dmax) - b)
    vd_star = u * math.log(p.sigma_e0 * u / (b * p.J_0_buried))
    vd_bound = p.J_L * ((33 * NM + b) * math.e / c0 + 33 * NM / p.sigma_e0)
    assert cutoff < 33 * NM and vd_bound < vd_star
    pd = p.with_updates(L_pin_char=60 * NM)
    upper = p.J_L * series_area(50.0, pd)
    assert upper < VOC_THRESHOLD * intact_voc(p)
    return {
        "monotonicity_cutoff_nm": cutoff / NM,
        "diode_voltage_bound_V": vd_bound,
        "diode_derivative_threshold_V": vd_star,
        "60nm_decay_ratio_at_50nm": voc_fraction(50.0, pd),
        "60nm_decay_upper_bound_V_up_to_50nm": upper,
        "60nm_decay_upper_bound_ratio_up_to_50nm": upper / intact_voc(p),
    }


def mobility_checks():
    rows = []
    for nu in (0.05, 0.1, 0.25, 0.5, 1, 2, 10, 100, 1000):
        lv = vacancy_mobility_lambda(nu)
        lc = constant_mobility_lambda(nu)
        uf = 0.5 * (1.0 - lv)
        balance = lv * (nu + uf) - uf * (1.0 - uf)
        mass = lv * (0.5 - lv / 4.0 + nu) - 0.25
        assert max(abs(balance), abs(mass), abs(lc * (1.0 + nu) - 1.0)) < 1e-12
        assert math.isclose(lc / lv, (1.0 + math.sqrt(nu / (1 + nu)))**2)
        rows.append({
            "nu": nu, "lambda_vacancy": lv, "lambda_constant": lc,
            "front_balance_residual": balance, "mass_residual": mass,
            "time_vacancy_over_constant_at_fixed_depth": lc / lv,
            "time_10nu_over_nu_vacancy": lv / vacancy_mobility_lambda(10 * nu),
            "time_10nu_over_nu_constant": lc / constant_mobility_lambda(10 * nu),
        })
    return rows


def main():
    p = map_params()
    control = constant_control(p)
    print(f"Constant-density maximum {control['max_V_oc_ratio']:.8f} "
          f"at {control['peak_L_nm']:.4f} nm")
    grid_check = baseline_grid_check(p)
    print("Baseline grid comparison", grid_check)
    rows = cutoff_sweep(p)
    for row in rows:
        if row["V_oc_threshold_fraction"] == VOC_THRESHOLD:
            print(f"d = {row['decay_nm']:2d} nm, q = {VOC_THRESHOLD:.2f}, "
                  f"crossing = {row['crossing_nm']:.6f} nm, "
                  f"first grid pass = {row['first_passing_grid_nm']:.6f} nm")
    output = {
        "baseline": map_metadata(p), "constant_control": control,
        "original_solver_baseline_grid": grid_check,
        "sensitivity": rows, "bounds": bounds(p),
        "front_comparison": mobility_checks(),
        "grid": "180 geomspace(1,2500) nm x 160 geomspace(1e-26,1e-18) m^2/s",
        "definition": "The pinhole screen is applied to L0. The width below 50 nm is available for dissolution only if passivation does not occur first.",
    }
    path = HERE / "data" / "review_checks.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    print("Circuit, grid, front balance and scaling checks passed.")


if __name__ == "__main__":
    main()
