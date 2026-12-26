"""Focused controls for the three finite-time comparisons in §5.

Compare the equilibrium reference with finite-time charging at the same
position. Repeat with a denser spatial and temporal mesh. For the reversal
use exactly the same rates, energies, times and observation point for both
directions. The broader kinetic and placement surveys are separate.
"""

import argparse
import json
from math import exp
from pathlib import Path

import numpy as np

from compare_eq49 import C_ENV, DL, L, NL, NT, RT, T
from mf_solver import Eb_buf_exact, solve_mf, stefan_front_exact

OUT = Path(__file__).resolve().parent / "data" / "slab_checks.json"
TAU = L**2 / DL
BUFFER = float(Eb_buf_exact(T, NL, C_ENV) / 1000)
KAPPA0, ET0 = 1e12, 4500.0
KAPPA = KAPPA0 * exp(-ET0 / (1000 * RT))
TIMES = np.array([10.0, 18.5, 18.95, 19.0, 19.1, 19.2, 19.3, 19.4, 19.5, 20.5])
# Original Exp. 2 grid, with extra energies near the measured minima.
ENERGIES = np.unique(np.r_[0:31:2, 31:65, 66:101:2, 37.5:52:1, 42.25, 42.75, BUFFER])
CONTROL = np.array([0.0, BUFFER, 40.0, 43.0, 46.0, 100.0])
WEIGHTS = np.r_[0.0, np.geomspace(1e-5, 0.5, 400)]


def trajectory(energy, n, dt, degas=False):
    # Early geometric steps. All reported times are actual step endpoints.
    scale = int(round(0.05 / dt))
    early = np.geomspace(1e-5, 0.5, 64 * scale)
    tail = np.linspace(0.5, TIMES[-1], 400 * scale + 1)[1:].round(10)
    times = np.r_[0.0, early, tail]
    indices = np.searchsorted(times, TIMES)
    assert np.array_equal(times[indices], TIMES)
    tr = {"NT": NT, "Eb_J": energy * 1000, "kappa0": KAPPA0, "Et_J": ET0}
    if degas:
        k = exp(energy / RT)
        tr["theta0"] = k * C_ENV / (NL + (k - 1) * C_ENV)
    r = solve_mf(
        L=L,
        N=n,
        DL=DL,
        NL=NL,
        traps=[tr],
        T=T,
        C_env=C_ENV,
        init_cL=C_ENV if degas else 0.0,
        cL_bc0_mult=0.0 if degas else 1.0,
        t_grid=times * TAU,
        scheme="trbdf2",
    )
    assert n % 2 == 0
    center = slice(n // 2 - 1, n // 2 + 1)
    cl = r["cL"][indices, center].mean(axis=1) / C_ENV
    theta = r["theta"][0][indices, center].mean(axis=1)
    assert np.all((cl >= -1e-10) & (cl <= 1 + 1e-10))
    assert np.all((theta >= -1e-10) & (theta <= 1 + 1e-10))
    row = {"Eb_kJ_mol": float(energy), "cL_mid": cl.tolist(), "theta_T_mid": theta.tolist()}
    if energy == 100.0 and not degas:
        last = r["theta"][0][:, -1]
        m = int(np.flatnonzero(last >= 0.5)[0])
        row["back_cell_x_over_L"] = float(r["x"][-1] / L)
        row["back_cell_half_filled_bracket"] = times[m - 1 : m + 1].tolist()
    return row


def summarize(rows):
    e = np.array([row["Eb_kJ_mol"] for row in rows])
    c = np.array([row["cL_mid"] for row in rows])
    th = np.array([row["theta_T_mid"] for row in rows])
    assert e[0] == 0.0 and e[-1] == 100.0
    results = []
    for idx, t in enumerate(TIMES):
        y = c[:, idx]
        j = int(y.argmin())
        results.append(
            {
                "t_over_tauD": float(t),
                "best_Eb_kJ_mol": float(e[j]),
                "best": float(y[j]),
                "at_0": float(y[0]),
                "at_100": float(y[-1]),
                "gain_over_100": float(y[-1] - y[j]),
            }
        )

    # Same definition as Exp. 2, with the actual sampled weights, no
    # interpolation or inference that all real weights in a band work.
    assert TIMES[0] == 10.0

    def dmg(w):
        return c[:, 0] + w * (NT / C_ENV) * th[:, 0]

    grid = dmg(WEIGHTS[:, None])
    margin = np.minimum(grid[:, 0], grid[:, -1]) - grid.min(axis=1)
    windows = []
    for tol in [1e-4, 1e-3]:
        passing = np.flatnonzero(margin > tol)
        assert len(passing) and np.all(np.diff(passing) == 1)
        a, b = passing[0], passing[-1]
        windows.append(
            {
                "margin": tol,
                "count": len(passing),
                "first": float(WEIGHTS[a]),
                "last": float(WEIGHTS[b]),
                "Eb_at_first": float(e[grid[a].argmin()]),
                "Eb_at_last": float(e[grid[b].argmin()]),
            }
        )
    examples = []
    for w in [0.0, 0.004, 0.01, 0.02, 0.025]:
        d = dmg(w)
        examples.append(
            {
                "wT": w,
                "best_Eb_kJ_mol": float(e[d.argmin()]),
                "best": float(d.min()),
                "at_0": float(d[0]),
                "at_100": float(d[-1]),
            }
        )
    return {"benign": results, "windows_at_10": windows, "examples_at_10": examples}


def refine_wall():
    """Distinguish the short-lived deep-end dip at s=19 from the later minimum.

    Hold the spatial grid and energies fixed. Reduce the time step twice
    from the 400-cell sweep, including a finer geometric starting grid.
    """
    runs = []
    for dt in (0.0125, 0.00625):
        rows = []
        for energy in (47.0, 70.0, 100.0):
            row = trajectory(energy, 400, dt)
            rows.append(row)
            print(
                f"Wall check: step {dt}, Eb {energy:g}, "
                f"s=19: {row['cL_mid'][3]:.8f}, s=19.4: {row['cL_mid'][7]:.8f}",
                flush=True,
            )
        runs.append({"cells": 400, "late_step_over_tauD": dt, "ingress": rows})
    return runs


def full_sweeps():
    xi = float(stefan_front_exact(C_ENV, NT))
    out = {
        "T_K": T,
        "L_m": L,
        "D_L": DL,
        "N_L": NL,
        "N_T": NT,
        "C_env": C_ENV,
        "tau_D_s": TAU,
        "kappa_per_s": KAPPA,
        "Eb_buf_kJ_mol": BUFFER,
        "xi_Stefan": xi,
        "mid_over_tauD": 0.25 / (4 * xi**2),
        "wall_over_tauD": 1 / (4 * xi**2),
        "large_capacity_wall_over_tauD": NT / (2 * C_ENV),
        "times_over_tauD": TIMES.tolist(),
        "runs": [],
    }
    for n, dt, sweep in [(200, 0.05, True), (200, 0.025, False), (400, 0.025, True)]:
        energies = ENERGIES if sweep else CONTROL
        print(
            f"N={n}, dt/tau_D={dt}: {len(energies)} ingress and {len(CONTROL)} degas runs",
            flush=True,
        )
        entry = {"cells": n, "late_step_over_tauD": dt}
        entry["degas"] = [trajectory(e, n, dt, degas=True) for e in CONTROL]
        entry["ingress"] = []
        for i, energy in enumerate(energies, start=1):
            entry["ingress"].append(trajectory(energy, n, dt))
            if i % 10 == 0:
                print(f"  {i} energies done", flush=True)
        if sweep:
            entry.update(summarize(entry["ingress"]))
            print(entry["benign"][-1], entry["windows_at_10"], flush=True)
        out["runs"].append(entry)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--wall-only",
        action="store_true",
        help="Update only the wall time-step checks in an existing table.",
    )
    args = parser.parse_args()
    out = json.loads(OUT.read_text()) if args.wall_only else full_sweeps()
    out["wall_refinement"] = refine_wall()
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
