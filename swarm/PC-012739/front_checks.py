#!/usr/bin/env python3
"""Drift-only conservation test and finite-field sample refinement for §3.

This does not implement a finite-field constant-mobility solver. That
comparator is used only in the saturated drift limit. All finite-field
runs here use the vacancy-dependent mobility of the one-ion MIEC model.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from model1d_transient import (
    constant_mobility_lambda, run_transient_1d, vacancy_mobility_lambda,
)
from params import HR, NM, default_params

NU = (0.05, 0.1, 0.25, 0.5, 1.0, 2.0)
DATA = Path(__file__).resolve().parent / "data"


def drift_test(nu, cells, vacancy):
    """Finite volumes for total stored ion density w (free plus trapped).

    In time tau = integral K_drift / ell dt (unit length), the flux is
    F(max(w - nu, 0)). At a saturated reservoir, the concave flux
    u(1-u) supplies its maximum 1/4. The interior stays on its increasing
    branch. For constant mobility the inflow is 1. The interior Godunov
    flux in both cases is therefore the flux of the left state. A partly
    filled cell counts toward the front by its reacted-site fraction.
    """
    w = np.zeros(cells)
    flux = np.empty(cells + 1)
    flux[0] = 0.25 if vacancy else 1.0
    cfl = 0.8
    tau = 0.8
    dx = 1.0 / cells
    steps = round(tau / (cfl * dx))
    assert abs(steps * cfl * dx - tau) < 1e-14
    for _ in range(steps):
        u = np.maximum(w - nu, 0)
        flux[1:] = u * (1 - u) if vacancy else u
        w += cfl * (flux[:-1] - flux[1:])
    assert w.min() >= -1e-13 and w[-1] < 1e-13
    assert w.max() <= nu + (0.5 if vacancy else 1.0) + 1e-12
    mass_residual = abs(dx * float(w.sum()) - tau * flux[0])
    assert mass_residual < 1e-12
    coeff = dx * float(np.minimum(w / nu, 1).sum()) / tau
    formula = (vacancy_mobility_lambda if vacancy else constant_mobility_lambda)(nu)
    return dict(nu=nu, cells=cells, mobility="vacancy" if vacancy else "constant",
                tau=tau, cfl=cfl, inlet_flux=float(flux[0]), lambda_fv=coeff,
                lambda_drift=formula, relative_difference=abs(coeff / formula - 1),
                mass_residual=float(mass_residual))


def finite_field_sample(nu, nodes):
    """Extend nu=0.25 from 20 to 30 hours and refine all six tests."""
    p = default_params(
        L_0=100 * NM, V_app=0.50, D_ion=1e-21, k_pass=5e-26,
        v_diss0=0.0, k_si_corr=0.0, sigma_p_ratio=1e-2,
        buried_junction=True, N_d0=nu * 1e26,
    )
    assert abs(p.N_d0 / p.c_max - nu) < 1e-12
    base_h = 20 if nu <= 0.25 else 80 * min(nu, 2.0)
    end_h = 30 if nu == 0.25 else base_h
    factor = (nodes - 1) / 120
    cap_h = base_h / (80 * factor)
    r = run_transient_1d(end_h * HR, 5.0 / factor, p, N_ox=nodes,
                         dt_max=cap_h * HR, growth_factor=1.04,
                         screening_mode="miec")
    i = int(np.argmin(abs(r["pass_frac"] - 0.5)))
    assert r["pass_frac"][-1] > 0.5 and abs(r["pass_frac"][i] - 0.5) < 0.01
    pe = float(r["dpsi_ox"][i] / p.v_th)
    measured = float(r["l_p_eff"][i]**2 / (2 * r["t"][i] * p.D_ion * pe))
    vac = vacancy_mobility_lambda(nu)
    return dict(nu=nu, N_ox=nodes, t_end_h=end_h, dt_init_s=5.0/factor,
                dt_max_h=cap_h, steps=len(r["t"]) - 1,
                t_sample_h=float(r["t"][i]/HR),
                pass_fraction=float(r["pass_frac"][i]), Pe_ox=pe,
                edge_occupancy=float(r["c_m_1"][i] / p.c_max),
                skin_depth_nm=float(r["l_p_eff"][i] / NM),
                lambda_pde=measured, lambda_vacancy_drift=vac,
                relative_difference=abs(measured/vac - 1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--drift-only", action="store_true",
                        help="Run the quick conservation tests and print the results without writing.")
    args = parser.parse_args()
    rows = []
    for cells in [400, 800, 1600]:
        for vacancy in [True, False]:
            group = [drift_test(nu, cells, vacancy) for nu in NU]
            rows.extend(group)
            err = max(row["relative_difference"] for row in group)
            print(cells, group[0]["mobility"], "max relative difference", err)
    if args.drift_only:
        return
    refined = []
    for nu, nodes in [(0.25, 121)] + [(n, 241) for n in NU]:
        row = finite_field_sample(nu, nodes)
        refined.append(row)
        print("MIEC", nodes, nu, row["t_sample_h"], row["lambda_pde"],
              row["relative_difference"], flush=True)
    data = {
        "description": "Independent drift-only finite volumes for both mobilities and finite-Pe sensitivity for b/b0=1-u only.",
        "drift_only": rows, "finite_field": refined,
    }
    DATA.mkdir(exist_ok=True)
    (DATA / "front_checks.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
