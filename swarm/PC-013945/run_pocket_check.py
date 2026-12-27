"""Distinguish the normal Fermi contour from the pair contour at the two n=12 points.

Use the same active conduction band, valley and Hartree solutions as in the
frequency-dependent calculations. Trace all closed level curves without a
minimum-length cut. Compare nested square grids at fixed chemical potential.
"""
from __future__ import annotations

import json
import os

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[var] = "1"

import contourpy
import numpy as np

from audit import BASE, read
from direct_2d_lge import hartree_qm_sc
from run_phonon_checks import HARTREE
from swmc_model import build_hamiltonian_batch


def trace(k, energy):
    boundary = np.r_[energy[0], energy[-1], energy[:, 0], energy[:, -1]]
    if np.min(boundary) <= 0:
        raise ValueError("occupied region touches the boundary")
    loops = contourpy.contour_generator(x=k, y=k, z=energy, name="serial").lines(0.)
    if not loops or any(np.linalg.norm(path[0] - path[-1]) > 1e-10 for path in loops):
        raise ValueError("empty or open contour")
    return {"loops": len(loops), "vertices": sorted(len(path)-1 for path in loops),
            "min_edge_eV": float(np.min(boundary))}


def measure(label, ne, u, mu):
    n = 12
    k = np.linspace(-0.72, 0.72, 321)
    xi = np.empty((len(k), len(k)))
    for start in range(0, len(k), 8):
        x, y = np.meshgrid(k, k[start:start+8])
        h = build_hamiltonian_batch(n, x, y, u, tau=-1)
        xi[start:start+8] = np.linalg.eigvalsh(h)[..., n] - mu
    rows = []
    for stride in (2, 1):
        normal = xi[::stride, ::stride]
        pair = (normal + normal[::-1, ::-1]) / 2
        grid = k[::stride]
        rows.append({"nk": len(grid), "normal": trace(grid, normal), "pair": trace(grid, pair)})
        print(label, rows[-1], flush=True)
    return {"setup": label, "ne_1e12_cm2": ne, "u_eV": u.tolist(), "mu_eV": mu, "grids": rows}


def main():
    h = hartree_qm_sc(12, 1.3, 0.8, **HARTREE)
    if not h["converged"] or h["semimetal"] or h["c2_occupied"]:
        raise ValueError("phonon Hartree check failed")
    cases = [measure("phonon", 1.3, h["u"], h["mu"])]
    for label, r in read("coulomb_grid.json")["hartree"].items():
        cases.append(measure(label, 1.7, np.array(r["u_eV"]), r["mu_eV"]))
    data = {"n": 12, "D_V_nm": 0.8, "tau": -1, "kmax_nm_inv": 0.72, "cases": cases}
    (BASE / "pocket_check.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n",
                                           encoding="utf-8")


if __name__ == "__main__":
    main()
