"""Step-size controls for the M1 spline example. Run with python3 spline_check.py."""
import os
for env_name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[env_name] = "1"

import json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline

from coupled_det import solve_bounce_bvp
from path_deform_analysis import arclength_reference, run_arclength_cosmo_test
from potentials import get_primary_models
from run_all import init_guess


def frozen_check(dx, speed_sq, alpha):
    """Check the natural spline symbol and the first frozen curvature step.

    Restrict to interior scalar displacements with fixed endpoint values.
    The weighted and symmetric versions have the same nonzero eigenvalues.
    This diagnostic omits background variation, forces, and redistribution.
    """
    v = np.sqrt(np.asarray(speed_sq)[1:-1])
    n = len(v) + 2
    knots = np.arange(n) * dx
    minus_d2 = -CubicSpline(knots, np.eye(n), bc_type="natural")(knots, 2)[1:-1, 1:-1]
    theta = np.pi * np.arange(1, n - 1) / (n - 1)
    symbol = 6 * (1 - np.cos(theta)) / (2 + np.cos(theta))
    assert np.allclose(minus_d2, minus_d2.T, atol=1e-9)
    assert np.allclose(dx**2 * np.linalg.eigvalsh(minus_d2), symbol, atol=1e-11)
    top = float(np.linalg.eigvalsh(v[:, None] * minus_d2 * v[None, :])[-1])
    return {
        "dx2_times_unweighted_max_eigenvalue": float(symbol[-1]),
        "weighted_max_eigenvalue": top,
        "alpha_over_frozen_limit": alpha * top / 2,
        "top_mode_multiplier": 1 - alpha * top,
    }


def run_case(pot, sol, nx, reference, original):
    """Keep f fixed throughout each run. Only the step changes within a grid."""
    f = 0.004 if original else 0.75 * reference["alpha_x_est"] / reference["alpha_per_f"]
    trace = []
    run = run_arclength_cosmo_test(
        pot, sol, rmax=14.0, n_r=120, n_x=nx, f_step=f,
        n_iter=80 if original else 801, pert_amp=0.15, trace=trace,
    )
    if len(trace) != run["iters"]:
        raise RuntimeError("Profile left the range of this diagnostic")
    frozen = frozen_check(trace[0]["dx"], trace[0]["speed_sq_knots"], run["alpha_eq368"])
    errors = np.array([row["error"] for row in trace])
    ratios = np.array([row["alpha_over_current_est"] for row in trace])
    at_end = [row["updates"] for row in trace if row["all_at_end"]]
    if not original:
        assert np.isclose(run["alpha_over_est"], 0.75)
        assert max(ratios) < 1 and not at_end
    keys = (0, 1, 2, 3, 4, 9, 16, 17, 19, 39, 79, 80, 97, 200, 400, 600, 800)
    out = {
        "f_step": f, "alpha": run["alpha_eq368"], "alpha_over_est": run["alpha_over_est"],
        "first_frozen_check": frozen, "profiles": len(trace),
        "first_all_at_end_after_updates": at_end[0] if at_end else None,
        "strict_decreases": int(np.count_nonzero(np.diff(errors) < 0)),
        "max_error_increment": float(np.max(np.diff(errors))),
        "max_alpha_over_current_est": float(np.max(ratios)),
        "inner_tolerance_met_count": sum(row["inner_tolerance_met"] for row in trace),
        "selected_profiles": [trace[k] for k in keys if k < len(trace)],
        "error_by_updates": errors.tolist(),
        "current_ratio_by_updates": ratios.tolist(),
    }
    print(f"Nx={nx} f={f:.9g} alpha/est={run['alpha_over_est']:.6f} "
          f"max current={max(ratios):.6f} top multiplier={frozen['top_mode_multiplier']:.5f} "
          f"E0={errors[0]:.9g} E{len(trace)-1}={errors[-1]:.9g} "
          f"decreases={out['strict_decreases']}", flush=True)
    return out


def main():
    pot = get_primary_models()["M1_curved"]
    b = solve_bounce_bvp(pot, lambda r: init_guess(r, [1.7, 0.75]), rmax=22.0, tol=1e-11)
    out = {"model": "M1_curved", "rmax": 14.0, "n_r": 120, "pert_amp": 0.15,
           "reference_samples": 400, "reference_bvp_radius": 22.0, "grids": []}
    for nx in (70, 25):
        reference, _ = arclength_reference(pot, b["sol"], 14.0, nx)
        out["grids"].append({
            "n_x": nx, "reference": reference,
            "original_f": run_case(pot, b["sol"], nx, reference, True),
            "fraction_0.75": run_case(pot, b["sol"], nx, reference, False),
        })
    path = Path(__file__).with_name("results_spline.json")
    path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
