#!/usr/bin/env python3
"""Recompute the circuit-topology, intact-film map and drift-law checks in §§3, 5.3 and 5.4.

Run with python3 review_checks.py. No stored results or long transient runs
are needed. See CHECKS.md for the derivations and identities.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from model1d_transient import constant_mobility_lambda, vacancy_mobility_lambda
from model2d_pinhole import (
    buried_oxide_pore_galvanic_check,
    buried_oxide_pore_open_circuit,
    pinhole_local_oh_concentration,
    solve_buried_oxide_pore_jv,
    solve_pinhole_oh_depletion_2d,
    solve_pinhole_resistance_2d,
)
from params import HR, NM
from regime_model import (
    T_STAR, coupled_t_p50, critical_D, critical_D_moving_target, front_parameters,
    intact_voc, map_metadata, map_params, reduced_map, target_depth,
)

HERE = Path(__file__).resolve().parent
GRID_L = np.geomspace(1.0, 2500.0, 180)
GRID_D = np.geomspace(1e-26, 1e-18, 160)


def buried_topology_checks(p):
    """Verify that an oxide-only pore on buried n-p+-Si leaves V_oc = V_0 at J = 0."""
    rows = []
    a = p.a_pin0
    for L_nm in (1.0, 10.0, 28.2, 50.0, 100.0, 500.0, 2500.0):
        L = L_nm * NM
        R_pin = (L / (math.pi * a * a) + 1.0 / (4.0 * a)) / p.kappa_el
        for rho_cm2 in (0.0, 1e4, 1e5, 1e8):
            out = buried_oxide_pore_open_circuit(a, L, rho_cm2 * 1e4, L / p.sigma_e0, R_pin, p)
            assert abs(out["I_junc_A_m2"]) < 1e-9
            assert math.isclose(out["V_oc_V"], out["V_0_V"], rel_tol=0.0, abs_tol=1e-11)
            assert math.isclose(out["V_oc_over_V_0"], 1.0, rel_tol=0.0, abs_tol=1e-11)
            assert out["R_eff_ES_ohm_m2"] <= out["R_ox_intact_ohm_m2"] / (1.0 - out["f_pin"]) + 1e-15
            rows.append({"L_nm": L_nm, "rho_cm2": rho_cm2, **out})
    # Under anodic load at an ohmic-limited thickness (L_0 = 1500 nm, V_app = 0.30 V),
    # an idealized ohmic oxide-only pore acts in parallel with R_ox (increasing J rather
    # than shunting the buried junction).
    L_load = 1500.0 * NM
    R_pin_load = (L_load / (math.pi * a * a) + 1.0 / (4.0 * a)) / p.kappa_el
    j_intact = solve_buried_oxide_pore_jv(p.V_app, a, L_load, 0.0, L_load / p.sigma_e0, R_pin_load, p)
    j_pore = solve_buried_oxide_pore_jv(p.V_app, a, L_load, 1e9, L_load / p.sigma_e0, R_pin_load, p)
    assert j_pore["J_A_m2"] > j_intact["J_A_m2"]
    # Galvanic mixed-potential check: even with nonzero anodic p+-Si corrosion at the
    # oxide-only pore (1-100 mA/cm^2, rho=1e5 cm^-2, L=50 nm), V_d = V_0 identically
    # while dphi_ES shifts negatively (cathodic balance on NiFe, not a junction shunt).
    galv_rows = []
    for J_corr_mA in (1.0, 10.0, 100.0):
        g = buried_oxide_pore_galvanic_check(a, 50.0 * NM, 1e9, 50.0 * NM / p.sigma_e0, J_corr_mA * 10.0, p)
        assert abs(g["V_d_minus_V_0_V"]) < 1e-13 and g["dphi_ES_V"] < 0.0
        galv_rows.append(g)
    # Lateral p+ emitter sheet-resistance bound around an oxide-only pore:
    # For R_sh = 100 ohm/sq, a = 50 nm, rho = 1e5 cm^-2 (R_cell = 17.84 um),
    # and local anodic corrosion J_corr = 100 mA/cm^2 (I_pore = 7.85e-12 A),
    # the axisymmetric spreading drop (R_sh * I_pore / (2*pi)) * ln(R_cell / a) < 1 nV,
    # validating the lumped node-E approximation.
    R_sh = 100.0
    R_cell_1e5 = 1.0 / math.sqrt(math.pi * 1e9)
    I_pore_100mA = math.pi * a * a * 1000.0
    dphi_lat_V = (R_sh * I_pore_100mA / (2.0 * math.pi)) * math.log(R_cell_1e5 / a)
    assert dphi_lat_V < 1e-9
    # Direct 2D continuum PDE verification of parallel conducting-oxide + pore resistance
    # on an equipotential p+ emitter base (z=0, rho=1e5 cm^-2, sigma_coat=sigma_e0).
    A_cell = math.pi * R_cell_1e5 * R_cell_1e5
    f_1e5 = 1e9 * math.pi * a * a
    par_2d_rows = []
    for L_nm in (25.0, 100.0, 500.0):
        L = L_nm * NM
        r_par = solve_pinhole_resistance_2d(
            a, L, R_cell_1e5, R_cell_1e5, p.kappa_el, sigma_coat=p.sigma_e0,
            nr=72, nz=72, stretch_r=4.0, stretch_z=4.0,
        )
        R_ox = L / p.sigma_e0
        R_pin_ser = (L / (math.pi * a * a) + 1.0 / (4.0 * a)) / p.kappa_el
        R_eff_1d = 1.0 / ((1.0 - f_1e5) / R_ox + 1e9 / R_pin_ser)
        R_eff_2d = r_par["R_total"] * A_cell
        ratio = R_eff_2d / R_eff_1d
        assert 1.0 <= ratio <= 1.025 and R_eff_2d < R_ox and r_par["cons_err"] < 1e-9
        par_2d_rows.append({
            "L_nm": L_nm, "R_ox_ohm_m2": R_ox,
            "R_eff_1d_series_ohm_m2": R_eff_1d, "R_eff_2d_ohm_m2": R_eff_2d,
            "ratio_2d_over_1d_series": ratio, "cons_err": r_par["cons_err"],
        })
    return {
        "n_cases": len(rows),
        "V_0_V": intact_voc(p),
        "max_abs_Voc_minus_V0_V": max(abs(r["V_oc_V"] - r["V_0_V"]) for r in rows),
        "load_check_L1500nm_Vapp0p30V": {
            "J_intact_mA_cm2": j_intact["J_A_m2"] / 10.0,
            "J_with_ohmic_oxide_pore_1e5cm2_mA_cm2": j_pore["J_A_m2"] / 10.0,
        },
        "galvanic_mixed_potential_L50nm_rho1e5cm2": galv_rows,
        "lateral_emitter_drop_bound_Rsh100_100mA_cm2_V": dphi_lat_V,
        "parallel_oxide_pore_2d_pde_rho1e5cm2": par_2d_rows,
        "samples": [r for r in rows if r["rho_cm2"] == 1e5],
    }


def intact_map_checks(p):
    """Check the four-regime intact-film boundaries and sensitivity ratios."""
    f_vac = front_parameters(p, mobility="vacancy")
    f_const = front_parameters(p, mobility="constant")
    assert math.isclose(f_vac["L_pass_min_nm"], p.sigma_p_ratio * f_vac["L_ohm_nm"], rel_tol=1e-12)
    assert math.isclose(f_vac["L_diss_nm"], 50.0, rel_tol=1e-12)
    reg_vac, counts_vac = reduced_map(GRID_L, GRID_D, p, mobility="vacancy")
    reg_const, counts_const = reduced_map(GRID_L, GRID_D, p, mobility="constant")
    # Below L_pass_min, no finite D triggers self-passivation in the reduced model.
    below = GRID_L < f_vac["L_pass_min_nm"]
    assert np.all(reg_vac[:, below] == 3)
    assert np.all(reg_const[:, below] == 3)
    # Above L_ohm, every point is initially ohmic-limited.
    above = GRID_L >= f_vac["L_ohm_nm"]
    assert np.all(reg_vac[:, above] == 1)
    assert np.all(reg_const[:, above] == 1)

    boundary_rows = []
    for L_nm in (5.0, 10.0, 12.0, 15.0, 20.0, 40.0, 50.0, 100.0, 150.0, 500.0, 1000.0):
        L = L_nm * NM
        t_lim = min(T_STAR, L / p.v_diss0)
        lp = target_depth(L, p, f_vac)
        D_vac = critical_D(L_nm, p, f_vac, p.v_diss0, t_lim)
        D_mov = critical_D_moving_target(L_nm, p, f_vac, p.v_diss0, T_STAR)
        D_const = critical_D(L_nm, p, f_const, p.v_diss0, t_lim)
        D_nodiss = critical_D(L_nm, p, f_vac, 0.0, T_STAR)
        if math.isfinite(D_vac):
            # Independent forward time check (near L_ohm, 1 - x = exp(-1 - rhs)
            # underflows double precision, so K_crit equals v_diss * lp_50 to ~1e-13).
            K_vac = f_vac["K_per_D"] * D_vac
            if p.v_diss0 * t_lim / lp < 25.0:
                t_chk = coupled_t_p50(K_vac, lp, p.v_diss0)
                assert math.isclose(t_chk, t_lim, rel_tol=1e-10)
            else:
                assert math.isclose(K_vac, p.v_diss0 * lp, rel_tol=1e-12)
                assert coupled_t_p50(K_vac * (1.0 + 1e-11), lp, p.v_diss0) < t_lim
                assert math.isinf(coupled_t_p50(K_vac * (1.0 - 1e-11), lp, p.v_diss0))
            assert math.isclose(D_vac / D_const, f_const["lambda_nu"] / f_vac["lambda_nu"], rel_tol=1e-12)
            assert D_mov > D_vac
        else:
            assert L_nm < f_vac["L_pass_min_nm"]
        boundary_rows.append({
            "L_nm": L_nm,
            "lp_50_nm": lp / NM,
            "time_limit_h": t_lim / HR,
            "D_crit_vac_coupled_m2s": D_vac if math.isfinite(D_vac) else None,
            "D_crit_vac_moving_target_m2s": D_mov if math.isfinite(D_mov) else None,
            "moving_over_fixed_ratio": (D_mov / D_vac) if (math.isfinite(D_mov) and math.isfinite(D_vac)) else None,
            "D_crit_const_coupled_m2s": D_const if math.isfinite(D_const) else None,
            "D_crit_vac_nodiss_m2s": D_nodiss if math.isfinite(D_nodiss) else None,
            "stripping_factor_vac": (D_vac / D_nodiss) if (math.isfinite(D_vac) and math.isfinite(D_nodiss)) else None,
        })

    # Fast-dissolution sensitivity at 150 nm (v_diss = 0.20 nm/h)
    p_fast = p.with_updates(v_diss0=0.20 * NM / HR)
    f_fast = front_parameters(p_fast, mobility="vacancy")
    D_150_fast = critical_D(150.0, p_fast, f_fast, p_fast.v_diss0, min(T_STAR, 150 * NM / p_fast.v_diss0))

    # Independent DOP853 time-stepping check of d(lp^2)/dt = 2K - 2*v_diss*sqrt(lp^2)
    # against both closed-form critical_D and critical_D_moving_target.
    v_nm_h = p.v_diss0 * HR / NM
    alpha_s = p.sigma_p_ratio / (1.0 - p.sigma_p_ratio)
    L_pmin = f_vac["L_pass_min_nm"] * NM
    ode_max_fixed_rel_err = 0.0
    ode_max_moving_gap_nm = 0.0
    for L_nm in (12.0, 15.0, 20.0, 50.0, 150.0, 500.0):
        t_lim_h = min(T_STAR, L_nm * NM / p.v_diss0) / HR
        lp_nm = target_depth(L_nm * NM, p, f_vac) / NM
        K_fix_nm2_h = f_vac["K_per_D"] * critical_D(L_nm, p, f_vac, p.v_diss0, t_lim_h * HR) * HR / (NM * NM)
        sol_f = solve_ivp(
            lambda t, y: [2.0 * K_fix_nm2_h - 2.0 * v_nm_h * math.sqrt(max(y[0], 0.0))],
            (0.0, t_lim_h), [0.0], method="DOP853", rtol=1e-11, atol=1e-15,
        )
        assert sol_f.success
        ode_max_fixed_rel_err = max(ode_max_fixed_rel_err, abs(math.sqrt(max(sol_f.y[0, -1], 0.0)) - lp_nm) / lp_nm)

        t_max_h = min(T_STAR, (L_nm * NM - L_pmin) / p.v_diss0) / HR
        K_mov_nm2_h = f_vac["K_per_D"] * critical_D_moving_target(L_nm, p, f_vac, p.v_diss0, T_STAR) * HR / (NM * NM)
        sol_m = solve_ivp(
            lambda t, y: [2.0 * K_mov_nm2_h - 2.0 * v_nm_h * math.sqrt(max(y[0], 0.0))],
            (0.0, t_max_h), [0.0], method="DOP853", rtol=1e-11, atol=1e-15, dense_output=True,
        )
        assert sol_m.success
        ts = np.linspace(0.0, t_max_h, 4001)
        gap = float(np.max(np.sqrt(np.maximum(sol_m.sol(ts)[0], 0.0)) - (lp_nm + alpha_s * v_nm_h * ts)))
        ode_max_moving_gap_nm = max(ode_max_moving_gap_nm, abs(gap))
    assert ode_max_fixed_rel_err < 1e-11 and ode_max_moving_gap_nm < 1e-6

    return {
        "L_pass_min_nm": f_vac["L_pass_min_nm"],
        "L_diss_nm": f_vac["L_diss_nm"],
        "L_ohm_nm": f_vac["L_ohm_nm"],
        "counts_180x160_vacancy": counts_vac,
        "counts_180x160_constant": counts_const,
        "D_crit_vac_over_const_at_nu_0p1": f_const["lambda_nu"] / f_vac["lambda_nu"],
        "D_crit_150nm_vdiss_0p20_m2s": D_150_fast,
        "dop853_ode_max_fixed_rel_err": ode_max_fixed_rel_err,
        "dop853_ode_max_moving_gap_nm": ode_max_moving_gap_nm,
        "boundary_samples": boundary_rows,
    }


def local_oh_check(p):
    exact_avg = 8.0 / (3.0 * math.pi)
    conv = []
    for n in (24, 48, 72, 96):
        r = solve_pinhole_oh_depletion_2d(
            50 * NM, 0.0, 5000 * NM, 5000 * NM, 1000.0, p, nr=n, nz=n, stretch_r=4.0, stretch_z=4.0
        )
        conv.append({
            "nr_nz": n,
            "L_eff_avg_over_a": r["L_eff_avg_over_a"],
            "rel_err_avg": (r["L_eff_avg_over_a"] - exact_avg) / exact_avg,
            "L_eff_center_over_a": r["L_eff_center_over_a"],
            "err_center": r["L_eff_center_over_a"] - 1.0,
            "cons_err": r["cons_err"],
        })
    assert abs(conv[-1]["rel_err_avg"]) < 1e-3 and abs(conv[-1]["err_center"]) < 5e-4
    assert all(abs(conv[i + 1]["rel_err_avg"]) < abs(conv[i]["rel_err_avg"]) for i in range(len(conv) - 1))
    flush = conv[2]  # n = 72 benchmark
    assert abs(flush["rel_err_avg"]) < 5e-3 and abs(flush["err_center"]) < 5e-3 and flush["cons_err"] < 1e-10
    rows = []
    for a_nm in (10, 50, 100, 500):
        a_m = a_nm * NM
        R_dom = max(5000 * NM, 100.0 * a_m)
        info = pinhole_local_oh_concentration(a_m, 100 * NM, R_dom, R_dom, 1000.0, p)
        r2d = solve_pinhole_oh_depletion_2d(a_m, 100 * NM, R_dom, R_dom, 1000.0, p,
                                            nr=72, nz=72, stretch_r=3.5, stretch_z=3.5)
        ratio = r2d["depletion_frac_avg"] / info["depletion_frac"]
        assert 1.0 <= ratio <= 1.06 and r2d["cons_err"] < 1e-10
        rows.append({
            "a_nm": a_nm, **info,
            "depletion_frac_2d_avg": r2d["depletion_frac_avg"],
            "depletion_frac_2d_center": r2d["depletion_frac_center"],
            "ratio_2d_avg_over_series": ratio,
            "cons_err_2d": r2d["cons_err"],
        })
    return {"flush_disk_benchmark": flush, "flush_disk_convergence": conv, "L100nm_rows": rows}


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
    topo = buried_topology_checks(p)
    imap = intact_map_checks(p)
    oh = local_oh_check(p)
    mob = mobility_checks()
    print(f"Buried oxide-only pore topology: {topo['n_cases']} cases, "
          f"max |V_oc - V_0| = {topo['max_abs_Voc_minus_V0_V']:.1e} V")
    print(f"Intact-film cutoffs (nm): L_pass_min={imap['L_pass_min_nm']:.4f}, "
          f"L_diss={imap['L_diss_nm']:.2f}, L_ohm={imap['L_ohm_nm']:.4f}")
    print("Intact-film 180x160 counts (vacancy):", imap["counts_180x160_vacancy"])
    print("Intact-film 180x160 counts (constant):", imap["counts_180x160_constant"])
    output = {
        "baseline": map_metadata(p),
        "buried_oxide_pore_topology": topo,
        "intact_film_map": imap,
        "local_oh_depletion_L100nm_100mA_cm2": oh,
        "front_comparison": mob,
        "grid": "180 geomspace(1,2500) nm x 160 geomspace(1e-26,1e-18) m^2/s",
        "definition": (
            "Four-regime intact-film (1D) reduced map for buried n-p+-Si. "
            "The earlier pinhole-shunt regime was withdrawn because an oxide-only pore "
            "terminates on the p+ emitter in parallel with the oxide rather than the junction."
        ),
    }
    path = HERE / "data" / "review_checks.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    print("Topology, intact-film map, local OH- and drift-scaling checks passed.")


if __name__ == "__main__":
    main()
