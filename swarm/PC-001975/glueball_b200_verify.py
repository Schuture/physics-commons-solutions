#!/usr/bin/env python3
"""
Fixed-impact-parameter extension (b <= 200) verifying stability of the
n_max=12 glueball bounds from glueball_dual_lp.py.

Importantly, extending b from 28 to 200 eliminates the finite-b cutoff artifact
on the spin-2 (J=2 <= alpha=2) problem [4A1] (where g~_2++^2 stays near the
crossed-pole scale K_{2.1}/Delta_a2(2.1) = 0.1614 up to Lambda^2 = 15), while
leaving the spin-4 (J=4 > alpha=2) spin-resolved m_{6++}^2 bounds [4B1]-[4B2]
and Fig. 10 benchmarks unchanged to ~1e-5 - 1e-4.

Run:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 -u submission/PC-001975/glueball_b200_verify.py
"""
import json
import math
import sys
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import glueball_dual_lp as gd

mp.mp.dps = 45
OUT_PATH = HERE / "glueball_b200_check.json"


def main():
    master = gd.build_master_pts()
    seen = set((round(z, 8), J) for z, J in master)
    for z_f in [1e6, 1e8, 1e10]:
        for b in [35.0, 50.0, 80.0, 120.0, 200.0]:
            J = max(2, 2 * int(round(b * math.sqrt(z_f) / 4.0)))
            k = (round(float(z_f), 8), int(J))
            if k not in seen:
                seen.add(k)
                master.append((float(z_f), int(J)))

    p12 = gd.CachedGlueballProblem(12, t_star=2.1, Lambda_ref=6.3, master_pts=master)
    out = {}
    cases = [
        ("full_8.66", (5.45, 4), [(2.241, 2), (4.591, 2)], {"default": 8.66}),
        ("no2star_8.66", (5.45, 4), [(2.241, 2)], {"default": 8.66}),
        ("no2star_10.0", (5.45, 4), [(2.241, 2)], {"default": 10.0}),
        ("A1_g2_4.0", (2.241, 2), [], {"default": 4.0}),
        ("A1_g2_6.0", (2.241, 2), [], {"default": 6.0}),
        ("A1_g2_8.0", (2.241, 2), [], {"default": 8.0}),
        ("A1_g2_10.0", (2.241, 2), [], {"default": 10.0}),
        ("A1_g2_15.0", (2.241, 2), [], {"default": 15.0}),
        ("A1_g2_20.0", (2.241, 2), [], {"default": 20.0}),
        ("A2_g2_Lam4_8.0", (2.241, 2), [], {"default": 8.0, "overrides": {2: 4.0}}),
        ("A2_g2_Lam4_12.0", (2.241, 2), [], {"default": 12.0, "overrides": {2: 4.0}}),
        ("A2_g2_Lam4_20.0", (2.241, 2), [], {"default": 20.0, "overrides": {2: 4.0}}),
        ("B1_g4_Lam6_5.45", (5.45, 4), [(2.241, 2)], {"default": 5.45, "overrides": {2: 4.0, 4: 4.0}}),
        ("B1_g4_Lam6_6.31", (5.45, 4), [(2.241, 2)], {"default": 6.31, "overrides": {2: 4.0, 4: 4.0}}),
        ("B1_g4_Lam6_7.50", (5.45, 4), [(2.241, 2)], {"default": 7.50, "overrides": {2: 4.0, 4: 4.0}}),
        ("B1_g4_Lam6_8.66", (5.45, 4), [(2.241, 2)], {"default": 8.66, "overrides": {2: 4.0, 4: 4.0}}),
        ("B1_g4_Lam6_10.0", (5.45, 4), [(2.241, 2)], {"default": 10.0, "overrides": {2: 4.0, 4: 4.0}}),
        ("B1_g4_Lam6_12.0", (5.45, 4), [(2.241, 2)], {"default": 12.0, "overrides": {2: 4.0, 4: 4.0}}),
        ("B1_g4_Lam6_15.0", (5.45, 4), [(2.241, 2)], {"default": 15.0, "overrides": {2: 4.0, 4: 4.0}}),
        ("B1_g4_Lam6_20.0", (5.45, 4), [(2.241, 2)], {"default": 20.0, "overrides": {2: 4.0, 4: 4.0}}),
        ("B2_g4_Lam6_10.0", (5.45, 4), [(2.241, 2)], {"default": 10.0, "overrides": {2: 5.45, 4: 5.45}}),
        ("B2_g4_Lam6_12.0", (5.45, 4), [(2.241, 2)], {"default": 12.0, "overrides": {2: 5.45, 4: 5.45}}),
        ("B2_g4_Lam6_15.0", (5.45, 4), [(2.241, 2)], {"default": 15.0, "overrides": {2: 5.45, 4: 5.45}}),
        ("B2_g4_Lam6_20.0", (5.45, 4), [(2.241, 2)], {"default": 20.0, "overrides": {2: 5.45, 4: 5.45}}),
    ]
    print("=== Re-verifying with b <= 200 (n_max=12) ===")
    for name, target, specs, cuts in cases:
        r = p12.solve(target, specs, cuts, max_iters=25, verify_oos=True)
        o = r["oos"]
        print(
            f"  {name:18s}: bound={r['bound']:.6f}, res={r['primal_max_res_raw']:.1e}, "
            f"oos={o['worst_overall']:.1e} (cert={o['certified_1e_5']})"
        )
        out[name] = r
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"Wrote {OUT_PATH}")


if __name__ == "__main__":
    main()
