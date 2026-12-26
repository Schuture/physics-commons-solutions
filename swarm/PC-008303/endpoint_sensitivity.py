"""Reproduce the cycling comparisons in Sec. 5.2 with one CPU thread.

Run this file on its own to regenerate both endpoint and timing tables. The
input parameters below are fixed across the grid, except for b. Peak and total
are calculated from the 250 unrounded increments for each prescribed history.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

from aging_and_cycling import (
    ANGLE_END,
    A0_CYCLE,
    N_CYCLES,
    N_SUB_SEG,
    RADIUS_END,
    coupled_geometry,
    simulate_thermal_cycling,
)

RADII = (0.10, RADIUS_END, 0.25, 0.50)               # a_250 / a0
ANGLES = (0.0, 0.50, 0.80, 0.90, ANGLE_END, 0.995)  # phi_250 / pi
SPACINGS = (100, 12)                               # b in micrometres
REFINE = ((RADIUS_END, ANGLE_END), (0.50, ANGLE_END), (RADIUS_END, 0.50), (0.50, 0.50))


def run_case(b_um, r, p, power=1.0, n_sub_seg=N_SUB_SEG):
    """Forward simulation, with r and p the two dimensionless endpoints."""
    return simulate_thermal_cycling(
        n_cycles=N_CYCLES,
        geometry_fn=coupled_geometry(r, p, power),
        b=b_um / 1e6, d_f=2e-6, ell_mode="fixed_df", conductance_model="laplace",
        substrate="Si", T_min=233.15, T_max=358.15, t_ramp=900, t_dwell=900,
        Q_gb=40e3, d_eff_scale=1.0, sigma_Y=12e6, sigma_fric=1e6,
        t_ox_tau_ox=2.0, friction_on_full_area=False, oxide_on_full_perimeter=True,
        n_sub_seg=n_sub_seg,
    )


def summarize(run):
    rows = run["rows"]
    peak = max(rows, key=lambda row: row["dL_nm"])  # earliest maximum
    total = math.fsum(row["dL_nm"] for row in rows) / 1000.0
    if not math.isclose(total, rows[-1]["L_um"], rel_tol=1e-12):
        raise ValueError("Cumulative length and summed increments disagree")
    stop = next((row["n"] for row in rows if row["dL_nm"] == 0), ">250")
    return {
        "dL_1_nm": rows[0]["dL_nm"],
        "dL_peak_nm": peak["dL_nm"], "n_peak": peak["n"],
        "L_250_um": total, "dL_250_nm": rows[-1]["dL_nm"],
        "n_arrest": stop, "sigma_crit_250_MPa": rows[-1]["sigma_crit_MPa"],
    }


def comparison(b_um, r, p, power, run, nominal):
    summary = summarize(run)
    return {
        "b_um": b_um, "a_end_over_a0": r, "phi_end_over_pi": p,
        "power": power, "n_sub_seg": run["params"]["n_sub_seg"],
        "sigma_fric_MPa": run["params"]["sigma_fric_MPa"],
        "t_ox_tau_ox_Pa_m": run["params"]["t_ox_tau_ox_Pa_m"],
        **summary,
        "peak_change_pct": 100 * (summary["dL_peak_nm"] / nominal["dL_peak_nm"] - 1),
        "L_250_change_pct": 100 * (summary["L_250_um"] / nominal["L_250_um"] - 1),
    }


def per_cycle(b_um, r, p, run):
    """Check each cycle against the input history and the yield cutoff."""
    for row in run["rows"]:
        x = (row["n"] - 1) / (N_CYCLES - 1)
        a_frac = 1 - (1 - r) * x
        # Here ell = a0, sigma_fric = 1 MPa and 2*Gamma/a0 = 2 MPa.
        crit_MPa = (4 - 2 * p * x) / a_frac
        for key, expected in (("a_um", A0_CYCLE * 1e6 * a_frac),
                              ("phi_over_pi", p*x), ("sigma_crit_MPa", crit_MPa)):
            if not math.isclose(row[key], expected, rel_tol=1e-12, abs_tol=1e-12):
                raise ValueError(f"Unexpected {key} at cycle {row['n']}")
        # This swing reaches compressive yield in every grid case. Compare
        # the yield criterion after clearing the positive denominator.
        off = (12 * (1 - r) - 2 * p) * x >= 8 - 1e-12
        if (row["dL_nm"] == 0) != off or row["dL_nm"] < 0:
            raise ValueError(f"Unexpected growth or arrest at {(b_um, r, p, row['n'])}")
        yield {
            "b_um": b_um, "a_end_over_a0": r, "phi_end_over_pi": p,
            **{key: row[key] for key in (
                "n", "a_um", "phi_over_pi", "G", "sigma_crit_MPa", "dL_nm", "L_um"
            )},
        }


def write_rows(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run_sweep(out_dir):
    out_dir.mkdir(parents=True, exist_ok=True)
    grid, cycles, paths, refinement = [], [], [], []
    for b in SPACINGS:
        base = run_case(b, RADIUS_END, ANGLE_END)
        nominal = summarize(base)
        for power in (0.5, 1.0, 2.0):
            run = base if power == 1 else run_case(b, RADIUS_END, ANGLE_END, power)
            paths.append(comparison(b, RADIUS_END, ANGLE_END, power, run, nominal))
        for r in RADII:
            for p in ANGLES:
                run = base if (r, p) == (RADIUS_END, ANGLE_END) else run_case(b, r, p)
                grid.append(comparison(b, r, p, 1.0, run, nominal))
                cycles.extend(per_cycle(b, r, p, run))
                if (r, p) in REFINE:
                    fine = [grid[-1]]
                    for k in (2 * N_SUB_SEG, 4 * N_SUB_SEG):
                        sim = run_case(b, r, p, n_sub_seg=k)
                        fine.append(comparison(b, r, p, 1.0, sim, nominal))
                    ref = fine[-1]
                    for row in fine:
                        refinement.append({
                            **{key: row[key] for key in (
                                "b_um", "a_end_over_a0", "phi_end_over_pi", "n_sub_seg",
                                "dL_peak_nm", "n_peak", "L_250_um", "n_arrest"
                            )},
                            "ref_sub_seg": ref["n_sub_seg"],
                            "peak_rel_diff": abs(row["dL_peak_nm"] / ref["dL_peak_nm"] - 1),
                            "L_250_rel_diff": abs(row["L_250_um"] / ref["L_250_um"] - 1),
                        })
                    print(f"b={b:3d} um  r={r:.2f}  p={p:.2f}  "
                          f"{fine[0]['dL_peak_nm']:7.3f} nm at {fine[0]['n_peak']}  "
                          f"{fine[0]['L_250_um']:.4f} um")
    write_rows(out_dir / "endpoint_sensitivity.csv", grid)
    write_rows(out_dir / "endpoint_cycles.csv", cycles)
    write_rows(out_dir / "path_sensitivity.csv", paths)
    write_rows(out_dir / "endpoint_refinement.csv", refinement)
    print(f"Checked {len(cycles)} cycles across {len(grid)} linear histories.")
    print("Maximum relative differences from refined steps in the selected cases")
    for key in ("peak_rel_diff", "L_250_rel_diff"):
        print(f"{key} = {max(row[key] for row in refinement):.6g}")


if __name__ == "__main__":
    run_sweep(Path(__file__).resolve().parent / "data")
