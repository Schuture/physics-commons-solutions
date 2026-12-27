#!/usr/bin/env python3
"""Check saved outputs without recomputing the full simulation suite.

Use --charges for an additional small set of intact-film 1D replays.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from model1d_transient import run_transient_1d
from params import NM, HR
from regime_model import (
    T_STAR, critical_D, front_parameters, map_metadata, map_params, reduced_map,
)

HERE = Path(__file__).resolve().parent


def read(stem):
    return json.loads((HERE / "data" / (stem + ".json")).read_text())


def compare(actual, expected, rtol=2e-10, atol=0):
    np.testing.assert_allclose(actual, expected, rtol=rtol, atol=atol)


def check_grid(data, fine, p):
    """Check the ordered intact-film times against a separately inverted boundary."""
    metadata = data if fine else data["scenario"]
    for k, v in map_metadata(p).items():
        if isinstance(v, str):
            assert metadata[k] == v, k
        else:
            compare(metadata[k], v)
    L, D = np.array(data["L_grid_nm"]), np.array(data["D_grid_m2s"])
    labels, counts = reduced_map(L, D, p)
    stored = data["regime_counts_180x160" if fine else "regime_counts"]
    assert {str(k): v for k, v in counts.items()} == stored
    f = front_parameters(p)
    f_const = front_parameters(p, mobility="constant")
    if fine:
        compare(data["L_pass_min_nm"], f["L_pass_min_nm"])
        compare(data["D_pass_20nm_coupled_m2s"], critical_D(20, p, f, p.v_diss0, min(T_STAR, 20 * NM / p.v_diss0)))
        for nm in (50, 150):
            compare(data[f"D_pass_{nm}nm_coupled_m2s"], critical_D(nm, p, f, p.v_diss0))
        compare(data["D_pass_150nm_coupled_const_m2s"], critical_D(150, p, f_const, p.v_diss0))
        compare(data["D_pass_150nm_nodiss_m2s"], critical_D(150, p, f, 0))
        assert len(data["additional_refinements"]) == 3
        assert len(data["thin_boundary_pde_brackets"]) == 3
        for row in data["thin_boundary_pde_brackets"]:
            assert row["D_pde_lo_m2s"] < row["D_pde_mid_m2s"] < row["D_pde_hi_m2s"]
            assert 0.80 <= row["ratio_pde_over_moving"] <= 1.00
    else:
        np.testing.assert_array_equal(labels, data["regime_matrix"])
        compare(data["L_pass_min_bound_nm"], f["L_pass_min_nm"])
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
        if math.isfinite(boundary):
            check[D >= boundary, j] = 2
        if x >= f["L_ohm_nm"]:
            check[:, j] = 1
    np.testing.assert_array_equal(labels, check)
    print("Intact-film grid", labels.shape, "counts", counts)


def check_results():
    p = map_params()
    review = read("review_checks")
    summary = json.loads((HERE / "result.json").read_text())
    result = summary["map"]
    imap = review["intact_film_map"]
    topo = review["buried_oxide_pore_topology"]
    assert topo["max_abs_Voc_minus_V0_V"] < 1e-11
    galv = topo["galvanic_mixed_potential_L50nm_rho1e5cm2"]
    assert len(galv) == 3 and all(abs(g["V_d_minus_V_0_V"]) < 1e-13 and g["dphi_ES_V"] < 0.0 for g in galv)
    assert topo["lateral_emitter_drop_bound_Rsh100_100mA_cm2_V"] < 1e-9
    par2d = topo["parallel_oxide_pore_2d_pde_rho1e5cm2"]
    assert len(par2d) == 3 and all(1.0 <= r["ratio_2d_over_1d_series"] <= 1.025 for r in par2d)
    oh_chk = review["local_oh_depletion_L100nm_100mA_cm2"]
    assert len(oh_chk["L100nm_rows"]) == 4 and oh_chk["flush_disk_benchmark"]["cons_err"] < 1e-10
    assert len(oh_chk["flush_disk_convergence"]) == 4 and abs(oh_chk["flush_disk_convergence"][-1]["rel_err_avg"]) < 1e-3
    compare(result["L_pass_min_nm"], imap["L_pass_min_nm"], 0, 5e-4)
    compare(result["L_diss_nm"], imap["L_diss_nm"], 0, 5e-4)
    compare(result["L_ohm_nm"], imap["L_ohm_nm"], 0, 0.05)
    compare(result["V_oc_intact_V"], topo["V_0_V"], 0, 5e-6)
    compare(result["D_pass_150nm_coupled_m2s"],
            next(r["D_crit_vac_coupled_m2s"] for r in imap["boundary_samples"] if r["L_nm"] == 150.0),
            1e-3, 0)
    compare(result["D_pass_150nm_nodiss_m2s"],
            next(r["D_crit_vac_nodiss_m2s"] for r in imap["boundary_samples"] if r["L_nm"] == 150.0),
            1e-3, 0)
    assert result["regime_counts_180x160"] == imap["counts_180x160_vacancy"]
    assert imap["dop853_ode_max_fixed_rel_err"] < 1e-11 and imap["dop853_ode_max_moving_gap_nm"] < 1e-6
    for row in imap["boundary_samples"]:
        if row["D_crit_vac_coupled_m2s"] is not None:
            assert row["D_crit_vac_moving_target_m2s"] > row["D_crit_vac_coupled_m2s"]

    factors = {row["nu"]: row for row in review["front_comparison"]}
    for mobility in ["vacancy", "constant"]:
        compare(summary["front"]["lambda_" + mobility + "_at_nu_0p1"],
                factors[0.1]["lambda_" + mobility])
        compare(summary["front"]["fixed_depth_time_1000_over_100_" + mobility],
                factors[100]["time_10nu_over_nu_" + mobility])
    compare(summary["front"]["time_ratio_vacancy_over_constant_at_nu_0p1"],
            factors[0.1]["time_vacancy_over_constant_at_fixed_depth"])
    compare(imap["D_crit_vac_over_const_at_nu_0p1"],
            factors[0.1]["time_vacancy_over_constant_at_fixed_depth"])

    check_grid(read("regime_map_5regime"), True, p)
    check_grid(read("regime_map"), False, p)

    pin = read("pinhole_2d")
    assert all(abs(r["V_oc_over_V_0"] - 1.0) < 1e-11 for r in pin["buried_oxide_pore_topology_checks"])
    assert len(pin["crowding_vs_aspect"]) == 7 and len(pin["oh_depletion_2d_neumann_L100nm"]) == 4

    front = read("front_checks")
    assert len(front["drift_only"]) == 36
    for row in front["drift_only"]:
        nu = row["nu"]
        predicted = ((math.sqrt(1 + nu) - math.sqrt(nu))**2
                     if row["mobility"] == "vacancy" else 1 / (1 + nu))
        compare(row["lambda_drift"], predicted)
        compare(row["relative_difference"], abs(row["lambda_fv"] / predicted - 1), atol=1e-13)
        assert row["mass_residual"] < 1e-12
    original = read("transient_mechanisms")["vacancy_lambda_comparison"]
    assert len(original) == 6 and len(front["finite_field"]) == 7
    for row in original + front["finite_field"]:
        nu = row.get("nu", row.get("nu_Nd_over_cmax"))
        estimated = (row["skin_depth_nm"] * NM)**2 / (2 * row["t_sample_h"] * HR * 1e-21 * row["Pe_ox"])
        compare(row["lambda_pde"], estimated)
        compare(row["lambda_vacancy_drift"], (math.sqrt(1 + nu) - math.sqrt(nu))**2)
    print("Saved topology, intact-film map, drift factors and finite-field samples are internally consistent.")


def charge_replays():
    """Check the reported peak sample and three selected defect-sweep rows."""
    p = map_params()
    data = read("regime_map")
    grid = np.array(data["Q_fuel_C_cm2"])
    i = 0
    j = int(grid[i].argmax())
    case = p.with_updates(L_0=data["L_grid_nm"][j] * NM, D_ion=data["D_grid_m2s"][i])
    r = run_transient_1d(T_STAR, T_STAR * 1e-4, case, N_ox=35, dt_max=T_STAR / 40,
                         growth_factor=1.08, screening_mode="miec")
    q = np.trapezoid(r["J"], r["t"]) * 1e-4
    compare(q, grid[i, j], 1e-7)
    print("Intact-film charge grid, L (nm), D (m2/s), Q (C/cm2)", case.L_0 / NM, case.D_ion, q)
    for alpha in (0, 1, 2):
        table = data["defect_coupled_pareto"][f"alpha_{alpha:.1f}"]
        idx = 11
        h = table["nd_factor"][idx]
        case = p.with_updates(L_0=table["L_opt_nm"][idx] * NM, N_d0=p.N_d0 * h,
                              D_ion=1e-22 * h**alpha, sigma_e0=p.sigma_e0 * h)
        r = run_transient_1d(2000 * HR, 50.0, case, N_ox=35, dt_max=50 * HR,
                             growth_factor=1.08, screening_mode="miec")
        q = np.trapezoid(r["J"], r["t"]) * 1e-4
        compare(q, table["Q_fuel_C_cm2"][idx], 1e-7)
        print("Intact-film defect sweep, alpha, h, L (nm), Q (C/cm2)", alpha, h, case.L_0 / NM, q)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--charges", action="store_true", help="Replay four 1D charge samples.")
    args = parser.parse_args()
    check_results()
    if args.charges:
        charge_replays()
