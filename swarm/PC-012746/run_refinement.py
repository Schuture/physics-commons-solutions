"""Mesh checks for the hydrated MEA at fixed current.

Each mesh is relaxed with the same finite-volume equations. A previous
solution supplies an initial guess, never a flux for the new grid.
"""

from __future__ import annotations
import argparse
import json
from pathlib import Path
import numpy as np

from model_params import make_case
from run_validation import COMMON
from transient_mea_solver import TransientMEASolver, _DONNAN_CACHE

DATA = Path(__file__).resolve().parent / "data"
GRIDS = [
    (16, 10, 12),
    (24, 14, 16),
    (32, 20, 20),
    (48, 28, 24),
    (96, 56, 48),
    (192, 112, 96),
    (384, 224, 192),
    (768, 448, 384),
]


def transfer(old, state, new):
    """Piecewise-linear starting guess, interpolating separately in each material."""

    def layers(s):
        g = s.g
        return g.x[: g.n_M], g.x[g.n_M : g.n_ion], g.x[g.n_ion :]

    old_x, new_x = layers(old), layers(new)

    def interp(v, which, left=None):
        offset = 0
        pieces = []
        for layer in which:
            x = old_x[layer]
            data = v[offset : offset + len(x)]
            offset += len(x)
            if layer == 0 and left is not None:
                x, data = np.r_[0.0, x], np.r_[left, data]
            pieces.append(np.interp(new_x[layer], x, data))
        assert offset == len(v)
        return np.concatenate(pieces)

    mu, c, phi, sat, gas, T, ch, ml = old.unpack(state)
    _, d = old.evaluate_all(0.0, state, 1.0e4)
    ion = [0, 1]
    por = [1, 2]
    return new.pack(
        interp(mu, ion, 0.0),
        np.array([interp(v, ion, bc) for v, bc in zip(c, d["c_bc"])]),
        interp(phi, ion),
        interp(sat, por),
        np.array([interp(v, por) for v in gas]),
        interp(T, [0, 1, 2]),
        ch,
        ml,
    )


def snapshot(s, state, current):
    """External flux difference, independent reaction sum and residual storage."""
    dy, d = s.evaluate_all(0.0, state, current)
    an = d["F_w_an"] * 1e3
    ch = d["F_w_DM_CH_tot"] * 1e3
    st = d["stoich_w"] * 1e3
    react = (d["src_CT_w"] + d["src_B_w"]) * 1e3
    return {
        k: float(v)
        for k, v in {
            "F_w_an_mmol": an,
            "F_w_CH_mmol": ch,
            "F_w_an_diff_mmol": 1e3 * d["F_w_an_diff"],
            "F_w_an_eod_mmol": 1e3 * d["F_w_an_eod"],
            "net_mmol": an - ch,
            "stoich_w_mmol": st,
            "net_cons_over_stoich": (an - ch) / st,
            "consumption_from_reactions_mmol": -react,
            "MEA_rate_mmol": an - ch + react,
            "V_cell": d["V_cell"],
            "T_CL_max_C": d["T_CL_max"] - 273.15,
            "FE_CO": d["FE_CO"],
            "s_CL_avg": d["s_CL_avg"],
            "lam_min": d["lam_min"],
            "max_abs_dsdt": np.max(np.abs(dy[s.sl_s])),
            "max_abs_dmudt": np.max(np.abs(dy[s.sl_mu])),
            "min_c_ion_mol_m3": np.min(state[s.sl_c]),
            "min_gas_mol_m3": np.min(state[s.sl_nG]),
            "min_s": np.min(state[s.sl_s]),
            "max_s": np.max(state[s.sl_s]),
            "K_max_M": np.max(d["cK"]) / 1e3,
            "ions_max_M": np.max(d["c_ion"][1:].sum(axis=0) + d["cK"]) / 1e3,
            "N_K_an_mmol": 1e3 * d["N_K"][0],
            "i_err_A_m2": d["I_tot_check"] - current,
            "CH_film_rate_mmol": 1e3 * dy[s.idx_ML],
        }.items()
    }


def relax(s, state, i_mA, ts, rtol=1e-5):
    current = i_mA * 10.0
    result = s.solve_transient(
        state, (0.0, ts[-1]), lambda t: current, t_eval=ts, rtol=rtol, atol=rtol * 1e-2, max_wall_s=600.0
    )
    return result.y[:, -1], {f"{t:g}s": snapshot(s, y, current) for t, y in zip(ts, result.y.T)}


def describe(tag, grid, row):
    print(
        tag,
        grid,
        "an={F_w_an_mmol:+.6f} ch={F_w_CH_mmol:+.6f} "
        "net/st={net_cons_over_stoich:+.7f} MEA={MEA_rate_mmol:+.2e} "
        "minC={min_c_ion_mol_m3:.1e} totM={ions_max_M:.3f}".format(**row),
        flush=True,
    )


def high_case(thickness=50, mode="steric", cmax=8, grids=GRIDS):
    p = make_case("hydrated", **dict(COMMON, L_M=thickness * 1e-6, ion_mode=mode, c_ion_max=cmax * 1e3))
    old = None
    rows = []
    for grid in grids:
        _DONNAN_CACHE.clear()
        s = TransientMEASolver(p, *grid, graded=True, stretch=5.0)
        if old is None:
            y = s.initial_equilibrium_state()
            for i in [100, 400]:
                y, _ = relax(s, y, i, [200.0])
        else:
            y = transfer(old, y, s)
        y, at = relax(s, y, 1000, [150.0, 300.0, 600.0])
        row = {
            "grid": list(grid),
            "dx_an_um": 1e6 * s.g.dx[0],
            "dx_CL_min_um": 1e6 * s.g.dx[s.g.n_M],
            "at": at,
        }
        rows.append(row)
        label = f"{thickness} um {mode}" + (f" {cmax} M" if mode == "steric" else "")
        describe(label, grid, at["600s"])
        old = s
    # Test both the grading choice and solver tolerance. The 3.0 stretch
    # shifts resolution toward the anode relative to the 5.0 stretch.
    _DONNAN_CACHE.clear()
    check = TransientMEASolver(p, *grids[-1], graded=True, stretch=3.0)
    z = transfer(old, y, check)
    z, at = relax(check, z, 1000, [150.0, 300.0, 600.0], rtol=1e-6)
    extra = {
        "grid": list(grids[-1]),
        "stretch": 3.0,
        "rtol": 1e-6,
        "dx_an_um": 1e6 * check.g.dx[0],
        "dx_CL_min_um": 1e6 * check.g.dx[check.g.n_M],
        "at": at,
    }
    describe("stretch=3", grids[-1], at["600s"])
    return {
        "L_M_um": thickness,
        "ion_mode": mode,
        "c_max_M": cmax if mode == "steric" else None,
        "rows": rows,
        "alternate_grading": extra,
    }


def history_check(name="50um_8M"):
    """Independent initialization on 200 cells, bypassing four coarser grids.

    On the 1600-cell stretch-5 mesh use a tenfold tighter time tolerance.
    The 200-cell comparison isolates the starting history. The 1600-cell
    comparison also tests time tolerance without changing the grading.
    """
    thickness, mode, cmax = CASES[name]
    # Use the original default L_M exactly for the 50 um, 8 M control.
    params = (
        COMMON
        if name == "50um_8M"
        else dict(COMMON, L_M=thickness * 1.0e-6, ion_mode=mode, c_ion_max=1.0e3 * cmax)
    )
    p = make_case("hydrated", **params)
    label = f"hydrated {thickness} um, " + (f"{cmax} M steric scale" if mode == "steric" else "ideal")
    _DONNAN_CACHE.clear()
    first, last = GRIDS[4], GRIDS[-1]
    s = TransientMEASolver(p, *first, graded=True, stretch=5.0)
    y = s.initial_equilibrium_state()
    for current in (100, 400):
        y, _ = relax(s, y, current, [200.0])
    times = [150.0, 300.0, 600.0]
    y, coarse = relax(s, y, 1000, times)
    describe("Fresh 100 to 400 to 1000", first, coarse["600s"])
    _DONNAN_CACHE.clear()
    fine = TransientMEASolver(p, *last, graded=True, stretch=5.0)
    z = transfer(s, y, fine)
    _, tight = relax(fine, z, 1000, times, rtol=1.0e-6)
    describe("Direct transfer and tighter tolerance", last, tight["600s"])
    return {
        "case": label,
        "stretch": 5.0,
        "i_mA_cm2": 1000.0,
        "method": "BDF",
        "flux_units": "mmol m^-2 s^-1",
        "initialization": "100 and 400 mA/cm^2 for 200 s each on the first listed mesh. Then 1000 for 600 s on each grid.",
        "runs": [
            {"grid": list(first), "rtol": 1.0e-5, "at": coarse},
            {"grid": list(last), "rtol": 1.0e-6, "at": tight},
        ],
    }


def crossing_check():
    """Ascending current holds, one independent start per mesh.

    The additional current points narrow the sign brackets. These longer
    holds are distinct from the original 300 s sweeps in run_validation.py.
    """
    result = {
        "case": "hydrated 50 um, 8 M steric scale",
        "stretch": 5.0,
        "current_units": "mA cm^-2",
        "flux_units": "mmol m^-2 s^-1",
        "rtol": 1e-6,
        "atol_input": 1e-8,
        "method": "BDF",
        "sequence": [50, 60, 70, 100, 120, 130, 140],
        "elapsed_per_hold_s": [300.0, 1200.0, 2400.0],
        "runs": [],
    }
    for grid in [(24, 14, 16), (48, 28, 24), (96, 56, 48)]:
        _DONNAN_CACHE.clear()
        s = TransientMEASolver(make_case("hydrated", **COMMON), *grid, graded=True, stretch=5.0)
        y = s.initial_equilibrium_state()
        run = {"grid": list(grid), "holds": []}
        for current in result["sequence"]:
            y, at = relax(s, y, current, result["elapsed_per_hold_s"], rtol=result["rtol"])
            run["holds"].append({"i_mA_cm2": current, "at": at})
            describe(current, grid, at["2400s"])
        result["runs"].append(run)
    return result


def save(path, data):
    text = json.dumps(data, indent=2, allow_nan=False) + "\n"
    path.write_text(text, encoding="utf-8")


CASES = {
    "50um_8M": (50, "steric", 8),
    "20um_8M": (20, "steric", 8),
    "80um_8M": (80, "steric", 8),
    "50um_ideal": (50, "ideal", 8),
    "50um_15M": (50, "steric", 15),
    "50um_5M": (50, "steric", 5),
}


# Cases with independent initialization on (96,56,48) and direct transfer to (768,448,384).
HISTORY_CASES = ("20um_8M", "50um_8M", "80um_8M", "50um_ideal", "50um_15M", "50um_5M")


def high_study(only=None):
    """Write one JSON per variant so that each comparison can be rerun alone."""
    for name, params in CASES.items():
        if only and name != only:
            continue
        print(f"1000 mA/cm^2, {name}", flush=True)
        result = {
            "i_mA_cm2": 1000.0,
            "flux_units": "mmol m^-2 s^-1",
            "mesh_order": ["AEM", "CL", "DM"],
            "stretch": 5.0,
            "method": "BDF",
            "rtol": 1e-5,
            "atol_input": 1e-7,
            "initial_guess": "First mesh: 100 then 400 mA/cm^2, 200 s each. Subsequent meshes: interpolated preceding endpoint.",
            "relaxation_per_grid_s": 600.0,
            **high_case(*params),
        }
        save(DATA / f"high_current_{name}.json", result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--crossings", action="store_true", help="only the 50–140 mA/cm^2 runs")
    group.add_argument("--high", action="store_true", help="only the 1000 mA/cm^2 runs")
    group.add_argument("--history", action="store_true", help="independent start at 1000 mA/cm^2")
    group.add_argument("--case", choices=list(CASES), help="a single 1000 mA/cm^2 run")
    args = parser.parse_args()
    if not (args.high or args.case or args.history):
        save(DATA / "crossing_check.json", crossing_check())
    if not (args.crossings or args.history):
        high_study(args.case)
    if not (args.crossings or args.case):
        save(DATA / "history_check.json", {name: history_check(name) for name in HISTORY_CASES})


if __name__ == "__main__":
    main()
