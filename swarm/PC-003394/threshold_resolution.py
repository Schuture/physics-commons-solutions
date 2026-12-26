"""Repeat the example thresholds with independent temperature quadrature,
finer profile meshes, tighter bubble tolerance, and a larger radial domain.
Report the temperature-only discrepancies separately at fixed endpoints.
"""

from dataclasses import replace
import json
import washout as w
from run_revision import F2, F1, OFF, DATA, write
from dr_xsm import XSM4D
import numpy as np
from sphaleron_3d import solve_sphaleron_cheb, EFTParams, _solve_N_rot

COORDS = ("M_S", "T_c", "T_n", "vc_over_Tc", "vn_over_Tn")


def cases(thresholds, variations):
    for name, m in [("F2", F2), ("F1", F1), ("control_F2", OFF), ("other_tolerances_F2", F2)]:
        for row in thresholds[name]:
            yield name, m, row
    for case in variations["variations"]:
        yield case["name"], XSM4D(**case["model"]), case["crossing"]
    for name, m in [("F2", F2), ("control_F2", OFF)]:
        yield (
            name + "_mu_double_Z1",
            replace(m, mu_4d_factor=2 * np.pi),
            variations["Z1_at_mu_double"][name],
        )


def refined(name, m, row, table):
    key, target = row["key"], row["target"]
    orig = replace(m, M_S=row["M_S"])
    tn = row["T_n"]
    solver = dict(grid="GL", tol_b=1.0e-8, extra=22.0, table=table, diagnostics=False)
    r = w.crossing(m, key, target, (orig.M_S, tn), **solver)
    r["W_GL"] = w.gauss(replace(m, M_S=r["M_S"]), r["T_n"], table=table)[key]
    spatial = w.gauss(orig, tn, table=table)[key] / row["W_GL"][key] - 1.0
    temperature = row["W_GL"][key] / row["W_by_intervals"]["512"][key] - 1.0
    delta = {k: r[k] - row[k] for k in COORDS}
    if (
        abs(r["W_GL"] / target - 1) > 1.0e-7
        or abs(spatial) > 1.0e-6
        or abs(temperature) > 1.0e-7
        or max(abs(d) for d in delta.values()) > 1.0e-5
    ):
        raise RuntimeError(f"threshold stability {name} {key} {target} {delta}")
    print(name, key, target, *delta.values(), flush=True)
    return dict(
        name=name,
        key=key,
        target=target,
        GL_minus_512_relative=temperature,
        refined_profiles_at_fixed_GL_relative=spatial,
        refined={k: r[k] for k in COORDS + ("W_GL", "B", "bounce_virial", "bounce_residual")},
        change=delta,
    )


def normalization(x):
    rows = []
    for N, R in [(60, 30.0), (72, 30.0), (96, 30.0), (96, 36.0), (120, 36.0)]:
        s = solve_sphaleron_cheb(EFTParams(x=x, y=-x), N=N, R_max=R, tol=1.0e-10)

        def rot(regular, posted=False):
            return _solve_N_rot(
                s.xi, s.f, s.h, N, R, regular_origin=regular,
                posted_integrand=posted, return_parts=True
            )

        projection = rot(True)
        if abs(projection["source"] / projection["quadratic"] - 1.0) > 1.0e-7:
            raise ValueError("rotational projection failed integration by parts")
        rows.append(
            dict(
                N=N,
                R=R,
                E=s.E_tot,
                Nrot_zero=rot(False)["norm"],
                Nrot_regular=projection["norm"],
                projection=projection,
                posted_integrand_regular=rot(True, True),
                Z=w.example_Z(s, N, R),
                Z_posted=w.example_Z(s, N, R, False),
            )
        )
    return dict(x=x, rows=rows)


def main():
    th = json.loads((DATA / "thresholds.json").read_text())
    var = json.loads((DATA / "variations.json").read_text())
    table = w.profile_table(96, 36.0, 65)
    results = [refined(name, m, row, table) for name, m, row in cases(th, var)]
    max_abs_change = {k: max(abs(d["change"][k]) for d in results) for k in COORDS}
    tmax = max(abs(d["GL_minus_512_relative"]) for d in results)
    smax = max(abs(d["refined_profiles_at_fixed_GL_relative"]) for d in results)
    write(
        "threshold_resolution",
        dict(
            N=96,
            R=36.0,
            nodes=65,
            bubble_tol=1.0e-8,
            extra=22.0,
            max_abs_change=max_abs_change,
            max_abs_temperature_relative=tmax,
            max_abs_spatial_relative=smax,
            thresholds=results,
            normalization=normalization(th["F2"][0]["x_Tn"]),
        ),
    )


if __name__ == "__main__":
    main()
