"""Independent cell-centred finite volumes in physical polar coordinates.

Integrate the flux around each sector in the half-annulus. Symmetry faces,
the blocked arc and (for Poisson) the outside have zero flux. All remaining
boundary fluxes use the wall value at the actual face. The spectral solver is used
only to generate comparison values, after discretizing the fluxes.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve


GRADE = 2.5


def angular_faces(phi, nt):
    """Split exactly at the mixed boundary and grade toward that junction."""
    if phi == 0:
        return np.linspace(0, np.pi, nt + 1)
    u, v = phi ** (1/GRADE), (np.pi - phi) ** (1/GRADE)
    left = min(nt - 4, max(4, round(nt * u / (u + v))))
    a = phi - phi * np.linspace(1, 0, left + 1) ** GRADE
    b = phi + (np.pi - phi) * np.linspace(0, 1, nt - left + 1) ** GRADE
    return np.r_[a, b[1:]]


def conductances(rho, phi, nr=80, nt=160):
    """Return G_L, G_P^(avg) and relative differences in global flux balance."""
    if not (0 < rho < 1 and 0 <= phi < np.pi):
        raise ValueError("Expected a nondegenerate annulus with some intact contact")
    rf = rho ** (1 - np.linspace(0, 1, nr + 1) ** GRADE)
    tf = angular_faces(phi, nt)
    dr, dt = np.diff(rf), np.diff(tf)
    r = np.sqrt(rf[:-1] * rf[1:])  # equal radial resistance on both sides
    t = tf[:-1] + dt/2
    area = np.outer((rf[:-1] + dr/2) * dr, dt).ravel()

    # The radial resistance for unit angle between two neighbours is the
    # integral of dr/r from centre to centre. Angular fluxes have the
    # same integral across a cell, divided by angular separation. Assemble
    # opposite contributions for the two cells sharing each internal face.
    wr = np.outer(1 / np.log1p(np.diff(r) / r[:-1]), dt)
    wt = np.outer(np.log1p(dr / rf[:-1]), 1 / np.diff(t))
    node = np.arange(nr * nt).reshape(nr, nt)
    a = np.r_[node[:-1].ravel(), node[:, :-1].ravel()]
    b = np.r_[node[1:].ravel(), node[:, 1:].ravel()]
    w = np.r_[wr.ravel(), wt.ravel()]
    matrix = sparse.coo_matrix((np.r_[w, w, -w, -w],
                                (np.r_[a, b, a, b], np.r_[a, b, b, a])),
                               shape=(nr * nt, nr * nt)).tocsc()
    root = np.zeros(nr * nt)
    rim = np.zeros(nr * nt)
    root[:nt] = dt * (t >= phi) / math.log1p((r[0] - rho) / rho)
    rim[-nt:] = dt / -math.log(r[-1])

    # Unit potential at the rim, zero on the intact arc.
    laplace = spsolve(matrix + sparse.diags(root + rim), rim)
    flux_L = root @ laplace
    balance_L = abs(flux_L - rim @ (1 - laplace)) / flux_L
    # Unit volumetric source, zero exterior flux.
    poisson = spsolve(matrix + sparse.diags(root), area)
    flux_P = root @ poisson
    balance_P = abs(flux_P - area.sum()) / area.sum()
    mean = (area @ poisson) / area.sum()
    return flux_L / np.pi, flux_P / (np.pi * mean), balance_L, balance_P


def test_cases():
    for rho, p in [(0.02, 0.0), (0.02, 0.5), (0.02, 0.9), (0.2, 0.7),
                   (0.5, 0.7), (0.5, 0.75), (0.7, 0.8), (0.7, 0.9), (0.95, 0.5)]:
        yield "benchmark", rho, p
    # Use actual peak and end geometries recorded in the endpoint study.
    data = Path(__file__).resolve().parent / "data"
    with (data / "endpoint_sensitivity.csv").open() as f:
        for row in csv.DictReader(f):
            b = float(row["b_um"])
            r = float(row["a_end_over_a0"])
            p = float(row["phi_end_over_pi"])
            if (r, p) in ((0.15, 0.98), (0.50, 0.98)):
                x = (int(row["n_peak"]) - 1) / 249
                yield f"peak_b{b:g}_r{r:g}", 2 * (1 - (1-r)*x) / b, p*x
            if b == 100 and (r, p) in ((0.15, 0.98), (0.10, 0.995)):
                yield f"end_b100_r{r:g}", 2 * r / b, p


def main():
    from mixed_bvp_solver import solve_laplace_galerkin, solve_poisson_galerkin

    rows = []
    for label, rho, p in test_cases():
        phi = p * math.pi
        gl = solve_laplace_galerkin(rho, phi, N=48)["G"]
        gp = solve_poisson_galerkin(rho, phi, N=48)["G_avg"]
        # One extra refinement for the smallest root and shortest intact arc.
        for nr in ((80, 160, 320) if p == 0.995 else (80, 160)):
            lfv, pfv, err_l, err_p = conductances(rho, phi, nr, 2*nr)
            row = {
                "case": label, "rho": rho, "phi_over_pi": p, "nr": nr, "nt": 2*nr,
                "G_L": gl, "G_L_fvm": lfv, "G_L_rel_diff": abs(lfv / gl - 1),
                "G_P_avg": gp, "G_P_avg_fvm": pfv, "G_P_rel_diff": abs(pfv / gp - 1),
                "rel_balance_L": err_l, "rel_balance_P": err_p,
            }
            rows.append(row)
            print(f"{label:17} rho={rho:.5f} phi/pi={p:.5f} nr={nr} "
                  f"L={row['G_L_rel_diff']:.3g} P={row['G_P_rel_diff']:.3g} "
                  f"balance={max(err_l, err_p):.2g}")
    dest = Path(__file__).resolve().parent / "data" / "polar_fvm.csv"
    with dest.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
