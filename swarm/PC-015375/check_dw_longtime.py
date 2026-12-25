#!/usr/bin/env python3
"""Exact long-time relaxation check for NNN-XXZ(0.8, 0.5) DW initial state at N=16, 18
against the exact symmetry value p_diag = p_eq = 0.5 (since R swaps Pi_0 <-> Pi_1
and m_L - m_R is always odd for (N=4k, Sz=1) and (N=4k+2, Sz=0)).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import sys
import numpy as np
from scipy.sparse.linalg import eigsh

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simulate as S


def main():
    out = {}
    for N, Sz2 in [(16, 2), (18, 0)]:
        H, basis, imbal, _ = S.build_xxz_sparse(N, Sz2, 0.8, 0.5)
        mask0 = imbal > 0
        assert int(np.sum(imbal == 0)) == 0
        assert int(mask0.sum()) * 2 == len(basis)
        emin = float(eigsh(H, k=1, which="SA", return_eigenvectors=False)[0])
        emax = float(eigsh(H, k=1, which="LA", return_eigenvectors=False)[0])
        ap, _, K = S.make_cheb_propagator(H, 1.0, bounds=(emin, emax))
        psi = np.zeros(len(basis), dtype=np.complex128)
        psi[int(np.argmax(imbal))] = 1.0
        tmax = 200
        pt = np.zeros(tmax + 1, dtype=np.float64)
        for t in range(tmax + 1):
            pt[t] = float(np.sum(np.abs(psi[mask0]) ** 2))
            if t < tmax:
                psi = ap(psi)
        ii_e = np.where(np.abs(pt - 0.5) <= np.exp(-1.0) * 0.5)[0]
        ii_1 = np.where(np.abs(pt - 0.5) <= 0.1 * 0.5)[0]
        out[str(N)] = {
            "D": int(len(basis)),
            "cheb_K": K,
            "p_50": float(pt[50]),
            "p_100": float(pt[100]),
            "p_150": float(pt[150]),
            "p_200": float(pt[200]),
            "mean_100_200": float(pt[100:].mean()),
            "t_1e_vs_05": float(ii_e[0]) if len(ii_e) else None,
            "t_01_vs_05": float(ii_1[0]) if len(ii_1) else None,
        }
        print(f"N={N}: p(50)={pt[50]:.4f} p(100)={pt[100]:.4f} p(150)={pt[150]:.4f} "
              f"p(200)={pt[200]:.4f} mean[100:200]={pt[100:].mean():.4f} "
              f"t_1/e={out[str(N)]['t_1e_vs_05']} t_0.1={out[str(N)]['t_01_vs_05']}", flush=True)
    S.save_json("dw_longtime_16_18.json", out)


if __name__ == "__main__":
    main()
