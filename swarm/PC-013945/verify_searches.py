"""Optional check of all recorded phonon Tc searches at the eleven static maxima.

Use after run_phonon_checks.py. This repeats the original searches directly,
including the endpoint stopping rules. The independent interior samples for
n=11,20 are in phonon_checks.json.
"""
from __future__ import annotations

import math
import os

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[var] = "1"

from audit import CHANNELS, coord, maxima, read, require, tc_status
from direct_2d_lge import hartree_qm_sc
from gap_solver import extract_pair_fs_c6, solve_dynamic_c3_Tc
from run_exp2_dynamic_and_ablation import select_key_points
from run_phonon_checks import CONTOUR, HARTREE, dynamic


def main():
    rows = read("exp1_hartree_map.json")
    results = read("exp2_dynamic_results.json")
    keys = select_key_points(rows)
    require(keys == [(r["label"], *coord(r)) for r in results], "experiment 2 selections")
    print("Selection and labels agree for all", len(keys), "points.")
    saved = {coord(r): r for r in results}
    fresh = {coord(r): r for r in read("phonon_checks.json")["static_maxima"]}
    count = 0
    for row in maxima(rows):
        n, d, ne = coord(row)
        h = hartree_qm_sc(n, ne, d, **HARTREE)
        require(h["converged"] and not h["semimetal"] and not h["c2_occupied"],
                f"Hartree check at {coord(row)}")
        mesh = fresh[coord(row)]["n_wedge"]
        pfs = extract_pair_fs_c6(n, h["u"], h["mu"], n_wedge=mesh, **CONTOUR)
        nom = 40 if pfs["M_sec"] <= 36 else 32
        for with_z, tag in ((False, "tc_g0_noZ"), (True, "tc_g0_Z")):
            old = saved[coord(row)][tag]
            if old is None:
                continue
            new = solve_dynamic_c3_Tc(pfs, include_Z=with_z, n_omega_max=nom)
            for m in CHANNELS:
                for unit in ("over_O0", "k"):
                    key = f"Tc_m{m}_{unit}"
                    require(math.isclose(old[key], new[key], abs_tol=1e-9), f"n={n} {tag} {key}")
            status = tc_status(new)
            if new["Tc_m1_over_O0"] == 0.25:
                hi = dynamic(pfs, nom, 0.25, with_z=with_z, search=True)
                require(hi["m1"] >= 1., f"upper endpoint at n={n}")
                status += f' (eigenvalue {hi["m1"]:.6f} at ceiling)'
            print(n, tag, status, flush=True)
            count += 1
    require(count == 19, "number of searches")
    print("All 19 searches agree in all three channels.")


if __name__ == "__main__":
    main()
