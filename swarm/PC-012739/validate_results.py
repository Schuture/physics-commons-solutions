#!/usr/bin/env python3
"""Check saved review outputs without recomputing the full simulation suite.

Use --charges for an additional small set of unshunted 1D replays.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from model1d_transient import run_transient_1d
from params import NM, HR
from regime_model import (T_STAR, VOC_THRESHOLD, critical_D, front_parameters,
                          map_metadata, map_params, reduced_map)

HERE = Path(__file__).resolve().parent


def read(stem):
    return json.loads((HERE / "data" / (stem + ".json")).read_text())


def compare(actual, expected, rtol=2e-10, atol=0):
    np.testing.assert_allclose(actual, expected, rtol=rtol, atol=atol)


def check_grid(data, fine, p):
    """Check the ordered times against a separately inverted boundary."""
    metadata = data if fine else data["scenario"]
    for k, v in map_metadata(p).items():
        if isinstance(v, str):
            assert metadata[k] == v, k
        else:
            compare(metadata[k], v)
    L, D = np.array(data["L_grid_nm"]), np.array(data["D_grid_m2s"])
    labels, counts, ratios = reduced_map(L, D, p)
    compare(ratios, data["V_oc_ratio"])
    stored = data["regime_counts_180x160" if fine else "regime_counts"]
    assert {str(k): v for k, v in counts.items()} == stored
    f = front_parameters(p)
    if fine:
        i = np.flatnonzero(ratios >= VOC_THRESHOLD)[0]
        compare(data["L_pin_last_failing_grid_nm"], L[i-1])
        compare(data["L_pin_first_passing_grid_nm"], L[i])
        assert L[i-1] < data["L_pin_crossing_nm"] <= L[i]
        for nm in (50, 150):
            compare(data[f"D_pass_{nm}nm_coupled_m2s"], critical_D(nm, p, f, p.v_diss0))
        compare(data["D_pass_150nm_nodiss_m2s"], critical_D(150, p, f, 0))
    else:
        np.testing.assert_array_equal(labels, data["regime_matrix"])
        for x, saved in zip(L, data["D_pass_bound_m2s"], strict=True):
            boundary = critical_D(x, p, f, p.v_diss0)
            if math.isfinite(boundary):
                compare(saved, boundary)
            else:
                assert saved is None
    check = np.zeros_like(labels)
    for j, x in enumerate(L):
        lifetime = x * NM / p.v_diss0
        boundary = critical_D(x, p, f, p.v_diss0, min(lifetime, T_STAR))
        if lifetime <= T_STAR:
            check[:, j] = 3
        check[D >= boundary, j] = 2
        if ratios[j] < VOC_THRESHOLD:
            check[:, j] = 4
        if x >= f["L_ohm_nm"]:
            check[:, j] = 1
    np.testing.assert_array_equal(labels, check)
    print("Grid", labels.shape, "counts", counts)


def check_results():
    p = map_params()
    review = read("review_checks")
    summary = json.loads((HERE / "result.json").read_text())
    result = summary["map"]
    control = review["constant_control"]
    compare(result["constant_density_max_V_oc_fraction"], control["max_V_oc_ratio"], 0, 5e-8)
    compare(result["constant_density_peak_L_nm"], control["peak_L_nm"], 0, 0.0005)
    compare(result["ratio_at_50nm_for_d60"], review["bounds"]["60nm_decay_ratio_at_50nm"], 0, 5e-7)
    factors = {row["nu"]: row for row in review["front_comparison"]}
    for mobility in ["vacancy", "constant"]:
        compare(summary["front"]["lambda_" + mobility + "_at_nu_0p1"],
                factors[0.1]["lambda_" + mobility])
        compare(summary["front"]["fixed_depth_time_1000_over_100_" + mobility],
                factors[100]["time_10nu_over_nu_" + mobility])
    compare(summary["front"]["time_ratio_vacancy_over_constant_at_nu_0p1"],
            factors[0.1]["time_vacancy_over_constant_at_fixed_depth"])
    assert review["original_solver_baseline_grid"]["n_classification_differences"] == 0
    assert review["constant_control"]["max_V_oc_ratio"] < VOC_THRESHOLD
    assert len(review["sensitivity"]) == 32
    for row in review["sensitivity"]:
        left, right = row["original_JV_ratios_at_root_minus_plus_0p1nm"]
        assert left < row["V_oc_threshold_fraction"] < right
        compare(row["crossing_nm"], row["fixed_voltage_crossing_nm"], 0, 1e-8)
    for key in ["rho_pin0_cm2", "L_pin_char_nm", "V_oc_threshold_fraction"]:
        result_key = "V_oc_min_fraction" if key == "V_oc_threshold_fraction" else key
        compare(result[result_key], review["baseline"][key])
    compare(result["L_pin_crossing_nm"], review["baseline"]["L_pin_crossing_nm"], 0, 5e-6)
    sweep = {(r["decay_nm"], r["V_oc_threshold_fraction"]): r["crossing_nm"]
             for r in review["sensitivity"]}
    compare(result["crossings_75pct_nm"], [sweep[(d, VOC_THRESHOLD)]
            for d in result["decay_lengths_nm"]], 0, 0.005)
    compare(result["crossings_at_25nm_decay_nm"], [sweep[(25, q)]
            for q in result["thresholds_at_25nm_decay"]], 0, 0.005)
    assert sweep[(60, VOC_THRESHOLD)] > front_parameters(p)["L_diss_nm"]
    check_grid(read("regime_map_5regime"), True, p)
    check_grid(read("regime_map"), False, p)

    front = read("front_checks")
    assert len(front["drift_only"]) == 36
    for row in front["drift_only"]:
        nu = row["nu"]
        predicted = ((math.sqrt(1+nu) - math.sqrt(nu))**2
                     if row["mobility"] == "vacancy" else 1/(1+nu))
        compare(row["lambda_drift"], predicted)
        compare(row["relative_difference"], abs(row["lambda_fv"]/predicted - 1), atol=1e-13)
        assert row["mass_residual"] < 1e-12
    original = read("transient_mechanisms")["vacancy_lambda_comparison"]
    assert len(original) == 6 and len(front["finite_field"]) == 7
    for row in original + front["finite_field"]:
        nu = row.get("nu", row.get("nu_Nd_over_cmax"))
        estimated = (row["skin_depth_nm"]*NM)**2 / (2 * row["t_sample_h"]*HR * 1e-21 * row["Pe_ox"])
        compare(row["lambda_pde"], estimated)
        compare(row["lambda_vacancy_drift"], (math.sqrt(1+nu)-math.sqrt(nu))**2)
    print("Saved voltage fractions, thresholds, drift factors and finite-field samples are internally consistent.")


def charge_replays():
    """Check the reported peak sample and three selected defect-sweep rows."""
    p = map_params()
    data = read("regime_map")
    grid = np.array(data["Q_fuel_C_cm2"])
    i = 0
    j = int(grid[i].argmax())
    case = p.with_updates(L_0=data["L_grid_nm"][j] * NM, D_ion=data["D_grid_m2s"][i])
    r = run_transient_1d(T_STAR, T_STAR * 1e-4, case, N_ox=35, dt_max=T_STAR/40,
                         growth_factor=1.08, screening_mode="miec")
    q = np.trapezoid(r["J"], r["t"]) * 1e-4
    compare(q, grid[i, j], 1e-7)
    print("Unshunted charge grid, L (nm), D (m2/s), Q (C/cm2)", case.L_0 / NM, case.D_ion, q)
    for alpha in (0, 1, 2):
        table = data["defect_coupled_pareto"][f"alpha_{alpha:.1f}"]
        idx = 11
        h = table["nd_factor"][idx]
        case = p.with_updates(L_0=table["L_opt_nm"][idx] * NM, N_d0=p.N_d0*h,
                              D_ion=1e-22*h**alpha, sigma_e0=p.sigma_e0*h)
        r = run_transient_1d(2000*HR, 50.0, case, N_ox=35, dt_max=50*HR,
                             growth_factor=1.08, screening_mode="miec")
        q = np.trapezoid(r["J"], r["t"]) * 1e-4
        compare(q, table["Q_fuel_C_cm2"][idx], 1e-7)
        print("Unshunted defect sweep, alpha, h, L (nm), Q (C/cm2)", alpha, h, case.L_0 / NM, q)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--charges", action="store_true", help="Replay four 1D charge samples.")
    args = parser.parse_args()
    check_results()
    if args.charges:
        charge_replays()
