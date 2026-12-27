#!/usr/bin/env python3
"""Check what the radial labels mean for the *single-particle* occupied set.

Test connected components and holes on two nested polar meshes, both
choices of diagonal connectivity. These tests concern the imposed Hartree
field only. They cannot establish thermodynamic flavor polarization.
"""
import argparse

from review_points import load, save
from coarse_grid import LAYERS, path
from swmc_hartree import build_H_batch

import numpy as np
from scipy.ndimage import generate_binary_structure, label


def components(mask, diagonal):
    """Connected regions, identifying the two sides of the angular seam."""
    labels, n = label(mask, structure=generate_binary_structure(2, 1 + int(diagonal)))
    parent = list(range(n + 1))

    def root(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def join(x, y):
        for a, b in zip(x, y):
            if a and b:
                parent[root(a)] = root(b)

    join(labels[:, 0], labels[:, -1])
    if diagonal:
        join(labels[1:, 0], labels[:-1, -1])
        join(labels[:-1, 0], labels[1:, -1])
    return len({root(i) for i in range(1, n + 1)})


def topology(occupied):
    """Count filled regions and holes (dual connectivity for empty pixels)."""
    if occupied[-1].any():
        raise ValueError("Occupied set reaches outer mesh boundary")
    jumps = np.count_nonzero(occupied[1:] != occupied[:-1], axis=0)
    values, counts = np.unique(jumps, return_counts=True)
    counts_by_ray = {str(x): int(c) for x, c in zip(values, counts)}
    tests = []
    for diagonal in (False, True):
        regions = components(occupied, diagonal)
        holes = components(~occupied, not diagonal) - 1  # exclude exterior
        tests.append(dict(connectivity=8 if diagonal else 4,
                          filled_regions=regions, holes=holes))
    return dict(radial_samples=occupied.shape[0], rays=occupied.shape[1],
                radial_crossing_histogram=counts_by_ray, tests=tests)


def energy_grid(h, intervals=720, sector=72, radius=.9):
    """Uniform polar field. Compute only 0..pi/3 by reflection and C3."""
    n = h["n"]
    rr = np.linspace(0., radius, intervals + 1)
    angles = np.linspace(0., np.pi / 3, sector + 1)
    k = rr[:, None] * np.exp(1j * angles)
    u = np.asarray(h["u_eV"])
    bands = []
    for sub in np.array_split(k.ravel(), int(np.ceil(k.size / 1200))):
        e = np.linalg.eigvalsh(build_H_batch(sub.real, sub.imag, n, u))
        bands.append(e[:, n-1:n+2].copy())
    valence, first, second = np.concatenate(bands).T - h["mu_qm_eV"]
    a = first.reshape(k.shape)
    full = np.tile(np.concatenate([a, a[:, -2:0:-1]], axis=1), (1, 3))
    theta = np.arange(6 * sector) * (np.pi / (3 * sector))
    return rr, theta, full, float(second.min()*1.e3), float(-valence.max()*1.e3)


def check_one(r):
    h = r["hartree"]
    rr, _, energy, c2, v = energy_grid(h)
    raw = [topology(energy[::stride, ::stride] < 0) for stride in (2, 1)]
    pairs = {(t["filled_regions"], t["holes"]) for z in raw for t in z["tests"]}
    desc = "mesh-sensitive" if len(pairs) != 1 else f"{min(pairs)[0]} filled, {min(pairs)[1]} holes"
    print(h["n"], h["D0"], h["ne"], desc, "second band minus mu (meV)",
          round(c2, 4), flush=True)
    return dict(n=h["n"], D0=h["D0"], ne=h["ne"], radius_nm_inv=float(rr[-1]),
                c2_minus_mu_meV=c2, mu_minus_v_meV=v, agreement=len(pairs) == 1,
                meshes=raw)


def unit_tests():
    # Empty exterior, occupied disk, annulus and one island crossing the seam.
    mask = np.zeros((20, 24), dtype=bool)
    mask[:5] = True
    mask[8:11] = True
    mask[14:17, [0, 1, -1]] = True
    for t in topology(mask)["tests"]:
        if (t["filled_regions"], t["holes"]) != (3, 1):
            raise AssertionError("polar component test")
    if components(np.eye(3, dtype=bool), True) != 1:
        raise AssertionError("diagonal connectivity")


def passes_disk(test):
    """Numerical proxy for one boundary in the first conduction band."""
    return (test["mu_minus_v_meV"] > 0 and test["c2_minus_mu_meV"] > 0
            and all(t["filled_regions"] == 1 and t["holes"] == 0
                    for grid in test["meshes"] for t in grid["tests"]))


def ranked():
    """Test a decreasing prefix of the recorded grid scores at each n.

    Once a point passes, later scores cannot improve it. Use the exact
    saved grid fields here, including the coarser n=16 Hartree grid.
    """
    out = []
    for n in LAYERS:
        rows = sorted(load(path(n))["rows"], key=lambda r: -r["mu_Z"])
        tests = []
        for r in rows:
            probe = check_one(r)
            tests.append(dict(**probe, mu_Z=r["mu_Z"], passes=passes_disk(probe)))
            if tests[-1]["passes"]:
                break
        out.append(dict(n=n, tested=tests, grid_count=len(rows)))
    save("results_ranked_pockets.json", out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nine", action="store_true", help="just print the primary n=9 result")
    parser.add_argument("--rank", action="store_true",
                        help="screen grid points in decreasing order of mu_Z")
    args = parser.parse_args()
    unit_tests()
    if args.rank:
        return ranked()
    ds = load("results_review.json")
    if args.nine:
        print(check_one(next(r for r in ds["table"] if r["n"] == 9)))
        return
    out = {"table": [], "restricted": [], "density": [], "audit": []}
    for r in ds["table"]:
        out["table"].append(check_one(r))
    out["audit"].append(check_one(ds["audit"]))
    for n in (12, 16, 20):
        d = load(f"density_{n}.json")
        peak = d["sampled_highs_m1"]["g0"]["ne"]
        probe = next(r["ne"] for r in ds["density"] if r["n"] == n)
        refined = load(f"local_{n}.json")
        for r in d["rows"] + refined["extra"]:
            if r["ne"] in (peak, probe, refined["high"]["ne"]):
                out["density"].append(check_one(r))
    for n in LAYERS:
        rows = load(path(n))["rows"]
        best = max((r for r in rows if r["sp_topo"] == "single"), key=lambda r: r["mu_Z"])
        out["restricted"].append(check_one(best))
    save("results_pockets.json", out)


if __name__ == "__main__":
    main()
