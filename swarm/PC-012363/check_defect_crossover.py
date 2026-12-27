#!/usr/bin/env python3
"""
Standalone reproducible script for:
1. Small-cell baseline for classical vacancy and interstitial energies
   (M = 6, 8, 10). The common background correction does not eliminate
   elastic size dependence. See defect_scaling.py for the extrapolation.
2. Exact c_RPA = -0.5675142209 verification against large-lambda asymptotics.
3. Yang et al. (2024, arXiv:2410.07445) p=0 fluid vs harmonic WC crossings
   for d = 60, 100, 200, inf (r_s <= 30).
"""

import importlib.util
import json
import math
import os
import numpy as np
from scipy import integrate, optimize

_here = os.path.dirname(os.path.abspath(__file__))


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, os.path.join(_here, fname))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    pbd = _load("pbd", "phase_boundary_defects.py")
    rbd = _load("rbd", "refine_boundary_and_defects.py")
    me = _load("me", "microemulsion_exact.py")

    n_unit = 2.0 / math.sqrt(3.0)
    def_rows = []
    for da in [0.15, 0.20, 0.22, 0.24, 0.25, 0.26, 0.27, 0.30, 0.50, 0.80, 1.0, 2.0, 5.0]:
        shift8 = math.pi * n_unit * da / (8 ** 2)
        shift10 = math.pi * n_unit * da / (10 ** 2)
        v8 = rbd.relaxed_defect_ewald(da, "vacancy", M=8, force_ewald=(da > 0.35))
        i8 = rbd.relaxed_defect_ewald(da, "interstitial_tri", M=8, force_ewald=(da > 0.35))
        ev8, ei8 = v8["E_relaxed"] + shift8, i8["E_relaxed"] + shift8
        if da <= 0.35 or da in [0.50, 1.0]:
            v10 = rbd.relaxed_defect_ewald(da, "vacancy", M=10, force_ewald=(da > 0.35))
            i10 = rbd.relaxed_defect_ewald(da, "interstitial_tri", M=10, force_ewald=(da > 0.35))
            ev10, ei10 = v10["E_relaxed"] + shift10, i10["E_relaxed"] + shift10
        else:
            ev10 = ei10 = None
        def_rows.append({
            "d_over_a": da, "vac_M8": ev8, "int_M8": ei8,
            "vac_M10": ev10, "int_M10": ei10,
            "v_minus_i_M8": ev8 - ei8,
            "v_minus_i_M10": None if ev10 is None else ev10 - ei10,
        })

    # Compare two initial conditions at this one distance and size.
    sh8_015 = math.pi * n_unit * 0.15 / (8 ** 2)
    i8_cen_015 = rbd.relaxed_defect_ewald(0.15, "interstitial_cen", M=8, force_ewald=False)
    i8_tri_015 = rbd.relaxed_defect_ewald(0.15, "interstitial_tri", M=8, force_ewald=False)
    basin_check = {
        "d_over_a": 0.15, "M": 8,
        "int_tri": i8_tri_015["E_relaxed"] + sh8_015,
        "int_cen": i8_cen_015["E_relaxed"] + sh8_015,
        "diff": i8_cen_015["E_relaxed"] - i8_tri_015["E_relaxed"],
    }

    fs_rows = []
    for da in [0.20, 0.30]:
        for M in [6, 8, 10]:
            sh = math.pi * n_unit * da / (M ** 2)
            v = rbd.relaxed_defect_ewald(da, "vacancy", M=M, force_ewald=False)
            i = rbd.relaxed_defect_ewald(da, "interstitial_tri", M=M, force_ewald=False)
            fs_rows.append({"d_over_a": da, "M": M, "vac": v["E_relaxed"] + sh, "int": i["E_relaxed"] + sh, "v_minus_i": v["E_relaxed"] - i["E_relaxed"]})

    def cr(u):
        if u < 1e-4:
            return 1.0 / 3.0 - u ** 2 / 45.0
        th = math.tanh(u) if u < 40.0 else 1.0
        return (u - th) / (u ** 2 * th) if u < 1.0 else (u - th - u * th) / (u ** 2 * th)

    c_rpa = float(integrate.quad(cr, 0.0, np.inf, epsabs=1e-13, epsrel=1e-13)[0])
    c_rpa_table = [
        {"lam": lam, "val": float(me.sigma_c_rpa_symmetric(lam) * (lam ** 2) - math.log(lam))}
        for lam in [1e2, 1e3, 1e4, 1e5, 1e6]
    ]

    yy_cross = []
    for d in [60.0, 100.0, 200.0, float("inf")]:
        def d_wc_yy(rs):
            ew = pbd.wc_phonons_and_lindemann(rs, d, N_bz=16)["e_wc"]
            ey = pbd.yy_eps_tot_p0(rs, d)
            return ew - ey
        v20, v30 = d_wc_yy(20.0), d_wc_yy(30.0)
        if v20 * v30 < 0:
            rsc = float(optimize.brentq(d_wc_yy, 20.0, 30.0, xtol=1e-3))
            yy_cross.append({"d": None if np.isinf(d) else d, "rs_cross": rsc})
        else:
            yy_cross.append({"d": None if np.isinf(d) else d, "rs_cross": None, "v20": v20, "v30": v30})

    out_path = os.path.join(_here, "data", "defect_crossover_and_c_rpa.json")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump({
            "defect_crossover": def_rows,
            "interstitial_basin_check_015": basin_check,
            "cap_free_finite_size": fs_rows,
            "c_rpa_exact": c_rpa,
            "c_rpa_table": c_rpa_table,
            "yy_wc_crossings": yy_cross,
        }, f, indent=2, allow_nan=False)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
