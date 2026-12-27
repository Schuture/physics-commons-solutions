#!/usr/bin/env python3
"""Dynamical scan on the saved, gapped, nonempty static rows of PC-013944.

Use the original static Hartree *and* pair meshes (including 24/8/6 for n=16).
n=20 always uses the damped data. Test the equilibrium static eigenvalue at
every coordinate before using that contour. Keep the single-particle label
from the selection run for the restricted comparison. No continuous optimum
or stability filter is inferred.
"""
import argparse
import math

from review_points import HERE, G0_PH, candidates, contour, field, load, mesh, save
from reduced_kernel import Kernel

LAYERS = (4, 5, 6, 7, 8, 9, 10, 12, 16, 20)


def path(n):
    return f"grid/n_{n}.json"


def recompute(row):
    n, d, ne = row["n"], row["D0"], row["ne"]
    grid = (24, 8, 6) if n == 16 else (28, 10, 8)
    # Reflection is an integration symmetry for the layer densities.
    # Fall back to the unreduced quadrature if numerically distinguishable.
    for fold in (True, False):
        h = field(n, d, ne, grid=grid, fold_angles=fold)
        if min(h["gap_meV"], h["ef_vb_meV"]) <= 2:
            continue
        fs = contour(h, **mesh(n))
        k = Kernel(fs)
        lam = max(k.static(m) for m in (1, 0, -1))
        if fs["topology"] == row["topo"] and math.isclose(
                row["lam0"], lam, rel_tol=1e-6, abs_tol=1e-8):
            break
    else:
        raise ValueError(f"Static data not reproduced at {n}, {d}, {ne}")
    z = {str(m): k.solve(m=m) for m in (1, 0, -1)}
    scaled = k.solve(g=G0_PH * (4. / n))
    uncapped = k.solve(cap=None)
    max_res = max(p["residual"] for p in [*z.values(), scaled, uncapped])
    m = max(z, key=lambda t: z[t]["mu_Z"])
    return dict(**row, hartree=h, n_pts=fs["n_pts"], lam0_rerun=lam,
                g0_by_m={t: v["mu_Z"] for t, v in z.items()},
                mu_Z=z[m]["mu_Z"], best_m=int(m), Nh=z[m]["Nh"],
                highest_over_O0=z[m]["Lambda_actual_over_O0"],
                scaled_m1=scaled["mu_Z"], target_m1=uncapped["mu_Z"],
                Nh_target=uncapped["Nh"], max_residual=max_res)


def best(rows, key):
    r = max(rows, key=lambda a: a[key])
    return dict(n=r["n"], D0=r["D0"], ne=r["ne"], sp_topo=r["sp_topo"],
                value=r[key], m=r["best_m"] if key == "mu_Z" else 1)


def summarize(rows):
    single = [r for r in rows if r["sp_topo"] == "single"]
    out = dict(count=len(rows), count_single=len(single),
               max_abs_static_error=max(abs(r["lam0"]-r["lam0_rerun"]) for r in rows),
               max_residual=max(r["max_residual"] for r in rows))
    for key in ("mu_Z", "target_m1", "scaled_m1"):
        out[key] = dict(gapped=best(rows, key), single=best(single, key))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--layers", nargs="+", type=int, choices=LAYERS, default=LAYERS)
    args = p.parse_args()
    (HERE / "grid").mkdir(exist_ok=True)
    groups = candidates()
    for n in args.layers:
        rows = []
        for i, src in enumerate(groups[n], 1):
            rows.append(recompute(src))
            if i % 10 == 0:
                print(n, i, "of", len(groups[n]), "high", max(r["mu_Z"] for r in rows),
                      flush=True)
        summary = summarize(rows)
        save(path(n), dict(n=n, T_K=.1, g0=G0_PH, cap=180, target_O0=5.5,
                           ne_units="1e12 cm^-2", D0_units="V/nm", pair_grid=mesh(n),
                           summary=summary, rows=rows))
        print(n, summary, flush=True)
    if all((HERE / path(n)).exists() for n in LAYERS):
        print("Across layers", summarize([r for n in LAYERS for r in load(path(n))["rows"]]))


if __name__ == "__main__":
    main()
