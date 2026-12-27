#!/usr/bin/env python3
"""Local checks motivated by the sharp changes on the extended density cuts.

Add intermediate densities on both sides of each cap-180 peak of the
0.05-spaced cut. Also test the selected coordinates with a finer contour
alone and with a finer Hartree calculation. The coordinates are fixed
during mesh changes, avoiding a second optimization on the finer mesh.
"""
import argparse

from density_scan import LAYERS, run_one, stats
from review_points import compute, contour, field, load, save
from reduced_kernel import Kernel
from sensitivity import temperature_check


def score(r):
    return r["g0"]["1"]["mu_Z"]


def refine(n):
    base = load(f"density_{n}.json")
    center = round(100 * base["sampled_highs_m1"]["g0"]["ne"])
    extra = []
    for i in range(center - 4, center + 5):
        if i == center:
            continue
        r = run_one(n, i / 100, {})
        extra.append(r)
        print("local", n, i / 100, "cap, target", score(r), r["g0_full_target"]["mu_Z"],
              flush=True)
    best = max((r for r in base["rows"] + extra if r["eligible"]), key=score)
    out = dict(n=n, D0=1., step=.01, center=center / 100, extra=extra,
               high=dict(ne=best["ne"], mu_Z=score(best)))
    save(f"local_{n}.json", out)


def more(h, cfg, tag, temperatures):
    fs = contour(h, **cfg)
    k = Kernel(fs)
    r = dict(n=h["n"], D0=h["D0"], ne=h["ne"], hartree=h, pair_grid=cfg,
             tag=tag, **stats(fs, k))
    r["cap180"] = k.solve()
    r["target"] = k.solve(cap=None)
    r["temperature_check"] = None
    # Compute uncapped temperature brackets only when indicated at 0.1 K.
    if temperatures and r["target"]["mu_Z"] >= 1.:
        t = temperature_check(k, 5.5, (.1, .2, .5, 1., 2., 4.))
        # Check the other angular sectors right at the m=+1 bracket.
        if t["crossing"]:
            t["other_sectors"] = [
                k.solve(T=t["crossing"][side], m=m, cap=None)
                for side in ("lo_K", "hi_K") for m in (0, -1)]
        r["temperature_check"] = t
    print(tag, r["n"], r["ne"], r["n_pts"], r["cap180"]["mu_Z"],
          r["target"]["mu_Z"], (r["temperature_check"] or {}).get("crossing"),
          flush=True)
    return r


def mesh_checks():
    raw = load("results_review.json")
    targets = [r for r in raw["table"] if r["n"] in (8, 9)]
    for n in LAYERS:
        base = load(f"density_{n}.json")
        sub = load(f"local_{n}.json")
        # Include both the wide-cut leader and the refined leader if different.
        for r in base["rows"] + sub["extra"]:
            if r["ne"] in (sub["center"], sub["high"]["ne"]):
                targets.append(r)
    out = []
    for row in targets:
        n, d, ne = row["n"], row["D0"], row["ne"]
        cfg = row["pair_grid"]
        h = row["hartree"]
        dense = dict(cfg, n_th=cfg["n_th"] * 2, n_r=2 * cfg["n_r"] - 1)
        # Keep the original mesh for the first run and refine one component
        # at a time. Compare the actual chemical potentials in the output.
        out.append(more(h, cfg, "as_sampled", True))
        out.append(more(h, dense, "denser_contour", False))
        fine = field(n, d, ne, grid=(44, 16, 12), tol=1.e-7, fold_angles=True)
        out.append(more(fine, dense, "both_denser", True))
    save("results_local_mesh.json", out)
    # The static n=16 scan used a coarser Hartree grid than Table 3.2.
    # Transfer the dynamical grid winner to the direct comparison's grid.
    lead = load("grid/n_16.json")["summary"]["mu_Z"]["gapped"]
    test = compute(16, lead["D0"], lead["ne"], "grid_leader")
    print("n=16 on table mesh", lead["value"], test["g0"]["1"]["mu_Z"], flush=True)
    save("results_16_check.json", test)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--part", choices=("all", "density", "mesh"), default="all")
    p.add_argument("--layers", nargs="+", type=int, choices=LAYERS, default=LAYERS,
                   help="restrict generation of local density data")
    args = p.parse_args()
    if args.part != "mesh":
        for n in args.layers:
            refine(n)
    if args.part != "density":
        mesh_checks()


if __name__ == "__main__":
    main()
