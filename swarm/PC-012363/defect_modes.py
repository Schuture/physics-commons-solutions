#!/usr/bin/env python3
"""Local stability diagnostics for the configurations compared in Table 4.

Run after defect_scaling.py.  Recompute selected stationary configurations,
using the lowest interstitial starts recorded in the ratio study.
Curvatures are eigenvalues of the Hessian divided by V(a)/a^2.
"""
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

from defect_scaling import Cell, save


def spectrum(M, t, charge, matched, label):
    cell = Cell(M, t, charge, matched, start_kind=label)
    disp, run = cell.relax()
    H = cell.hessian(disp)
    # Drop the two dummy coordinates of the vacant site. The other two
    # zero modes are translations. Add 1000 times the orthogonal
    # projector on translations, leaving the relative spectrum unchanged.
    offset = 2 if charge == -1 else 0
    count = H.shape[0]-offset

    def apply(flat):
        x = flat.reshape(-1, 2)
        y = (H @ np.r_[np.zeros(offset), flat])[offset:].reshape(-1, 2)
        return (y + 1000*x.mean(axis=0)).ravel()

    matrix = LinearOperator((count,count), matvec=apply, dtype=float)
    v0 = np.random.default_rng(5).normal(size=count)
    values, vectors = eigsh(matrix, k=1, which='SA', tol=1e-7, v0=v0)
    residual = np.linalg.norm(matrix @ vectors[:,0] - values[0]*vectors[:,0])
    print(f"M={M}, t={t}, charge={charge:+d}, matched={matched}, "
          f"start={label if charge>0 else 'vacancy'}, "
          f"lowest={values[0]:.8g}, residual={residual:.2g}", flush=True)
    return dict(M=M, t=t, charge=charge, matched=matched,
                start=label if charge > 0 else 'vacancy',
                relaxed=run, lowest=float(values[0]),
                residual_lowest=float(residual))


def main():
    data = Path(__file__).resolve().parent / "data" / "defect_ratios.json"
    ratios = json.loads(data.read_text())
    rows = []
    for M in (16, 48):
        for matched in (False, True):
            for q in (-1, 1):
                rows.append(spectrum(M, .227, q, matched, 'triangle'))
        for r in ratios:
            if r['M'] == M:
                rows.append(spectrum(M, r['t'], -1, True, 'triangle'))
                rows.append(spectrum(M, r['t'], 1, True, r['lowest_start']))
    save("defect_modes", rows)


if __name__ == '__main__':
    main()
