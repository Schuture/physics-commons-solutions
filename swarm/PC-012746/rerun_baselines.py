"""Recompute just the original hydrated 50 µm cases in review items 1 and 2.

Read the supplied data for comparison, without overwriting them. This uses
the original output times, stepping and tolerances. The distinct 900 s
pre-hold experiment and the per-layer diagnostic are in step_budget.py.
"""

from __future__ import annotations

from run_transients import COMMON, integrate_piecewise, summarize_traj
from run_validation import run_sweep
from transient_mea_solver import TransientMEASolver, _DONNAN_CACHE
from verify_results import AN, NET, close, load, require
from model_params import make_case


def startup():
    _DONNAN_CACHE.clear()
    p = make_case("hydrated", L_M=50e-6, **COMMON)
    solver = TransientMEASolver(p, 16, 10, 12, graded=True, stretch=5.0)
    segments = [(0.0, 300.0, 2000.0, 1.0, 60), (300.0, 600.0, 0.1, 1.0, 50)]
    t, y, i, rh, _ = integrate_piecewise(
        solver, solver.initial_equilibrium_state(), segments, max_wall_s=180.0
    )
    fresh = summarize_traj(solver, t, y, i, rh)
    old = load("transients_protocols")["P1_current_steps"]["sharp_steps_0_200_0"]["hydrated_50um"][
        "trajectory"
    ]
    require(len(fresh["t_s"]) == len(old["t_s"]), "startup sample count")
    for a, b in zip(fresh["t_s"], old["t_s"]):
        close(a, b)
    j = old["t_s"].index(0.001)
    for field in (
        "F_w_an_eod_mmol",
        "F_w_an_diff_mmol",
        AN,
        "F_w_CH_tot_mmol",
        "src_B_R5_mmol",
        "src_B_w_mmol",
        "src_CT_w_mmol",
    ):
        value = fresh[field][j]
        print(f"1 ms {field:<20} {value:+.8f}   change from archive {value - old[field][j]:+.2g}")
        close(value, old[field][j], 0.002)
    reaction = fresh["src_B_w_mmol"][j] + fresh["src_CT_w_mmol"][j]
    storage = fresh[AN][j] - fresh["F_w_CH_tot_mmol"][j] + reaction
    print(f"1 ms all reactions {reaction:+.8f}, MEA rate {storage:+.8f}")


def sweep():
    _DONNAN_CACHE.clear()
    currents = [10.0, 25.0, 50.0, 100.0, 130.0]
    rows = run_sweep("hydrated", currents, grid=(24, 14, 16), t_end=300.0, max_wall_s=180.0)["rows"]
    saved = load("validation_steady")["hydrated_50um"]["rows"]
    for i, row, ref in zip(currents, rows, saved):
        require(row["ok"] and ref["ok"] and i == row["i_mA_cm2"] == ref["i_mA_cm2"], f"hold at {i}")
        print(
            f"{i:g} mA/cm²  F_an {row[AN]:+.8f}   change from archive {row[AN] - ref[AN]:+.2g}"
            f"   Net/St {row[NET]:+.9f}"
        )
        for field in (AN, "F_w_CH_tot_mmol", NET):
            close(row[field], ref[field], 0.0001 if field == NET else 0.001)
    require(len(rows) == len(currents), "missing hold")
    require(rows[2][AN] < 0.0 < rows[3][AN], "anode sign change")
    require(abs(rows[4][NET]) < 0.001, "130 balance")


if __name__ == "__main__":
    startup()
    sweep()
    print("Original controls reproduced within the comparison tolerances.")
