"""Separate the effects of circular mode cutoff and radial interpolation.

Rebuild both spins with --rebuild. The default recomputes the response
from the stored per-l fluxes. No eccentric or second-order modes are
involved. The ten-point grid and one-year endpoints match section 3.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from circular_targets import circular_window
from kerr_geodesics import kerr_isco
from kerr_sn_solver import kerr_circular_flux_modes

BASE = Path(__file__).resolve().parent
OUTPUT = BASE / "data/circular_convergence.json"
SPINS = (-0.9, 0.9)
SETTINGS = dict(l_max=10, n_asym=6, rtol=1.e-9, atol=1.e-11)


def build(grid, checkpoint=None):
    """Solve once at the highest cutoff and store infinity/horizon by l."""
    points = {}
    if checkpoint and checkpoint.exists():
        old = json.loads(checkpoint.read_text())
        if old["settings"] != SETTINGS:
            raise ValueError("The checkpoint uses different solver settings.")
        points = old["points"]
    for a in SPINS:
        key = str(a)
        dp = [r["dp"] for r in grid[key]]
        offsets = sorted(dp + [float(np.sqrt(x*y)) for x, y in zip(dp, dp[1:])])
        rows = points.setdefault(key, [])
        for j, offset in enumerate(offsets):
            p = kerr_isco(a) + offset
            if j < len(rows):
                if rows[j]["p"] != p:
                    raise ValueError("The checkpoint and flux grid disagree.")
                continue
            print(f"a={a:+.1f}, p={p:.7f}, site {j+1}/{len(offsets)}", flush=True)
            modes = kerr_circular_flux_modes(a, p, **SETTINGS)["by_l"]
            rows.append(dict(p=p, dE_inf_hor_by_l_from_2=list(modes.values())))
            if checkpoint:
                temp = checkpoint.with_suffix(".new")
                temp.write_text(json.dumps(dict(settings=SETTINGS, points=points)))
                temp.replace(checkpoint)
    return points


def truncate(rows, lm):
    return [dict(p=row["p"],
                 dE_tot0=float(np.sum(row["dE_inf_hor_by_l_from_2"][:lm-1])))
            for row in rows]


def compare(points, grid):
    result = {}
    for a in SPINS:
        key = str(a)
        rows = points[key]
        original = grid[key]
        match = truncate(rows[::2], 5)
        if len(match) != len(original) or any(r["p"] != p["p"] for r, p in zip(original, match)):
            raise ValueError("The coarse radial grids differ.")
        leading_error = max(abs(r["dE_tot0"]/p["dE_tot0"] - 1) for r, p in zip(original, match))
        tests = []
        for step, log_flux in [(2, False), (1, False), (1, True)]:
            for lm in (5, 7, 8, 9, 10):
                sample = truncate(rows[::step], lm)
                res = circular_window(a, sample, compare_snap=False, finite_difference=False,
                                      log_flux=log_flux)["one_year"]
                pct = 100 * res["abs_delta_F1_over_F0"]
                print(f"a={a:+.1f} n={len(sample):2d} log_flux={log_flux!s:5s} "
                      f"l_max={lm:2d} allowed_percent={pct:.8f}")
                tests.append(dict(n=len(sample), l_max=lm, log_flux=log_flux,
                                  p_i=res["p_i"], S_fixed_time=res["S_fixed_time"],
                                  allowed_percent=pct))
        result[key] = dict(max_relative_difference_original_grid=leading_error, tests=tests)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true", help="Regenerate radial modes.")
    parser.add_argument("--checkpoint", type=Path, help="Optional restart file for --rebuild.")
    args = parser.parse_args()
    grid = json.loads((BASE / "data/kerr_sn_flux_grid.json").read_text())["grid"]
    if args.rebuild or not OUTPUT.exists():
        points = build(grid, args.checkpoint)
        data = dict(settings=SETTINGS, points=points, comparison=compare(points, grid))
        OUTPUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        data = json.loads(OUTPUT.read_text())
        compare(data["points"], grid)
