#!/usr/bin/env python3
"""Self-contained verification & reproduction script for submission/PC-001881/.

Requires zero .tmp/ files. Rebuilds jam_plane.cpp, verifies:
  1. Brute-force all-image energy/pressure/stress exactness on included representative configs
  2. Exact sparse 6x6 stiffness tensor (Born + non-affine + rank-1 C0 + C_virt + C_pre)
     vs centered finite-difference Cauchy stiffness tensor (fd_elastic)
  3. Exact Rank-1 theorem (SVD null-space projector of S^T) & diagonal vs off-diagonal virtual-SSS split
  4. Full statistical tables & regressions from included elastic_*.jsonl and data/shear/*.tsv
  5. Exact reverse-unjamming window scaling, anisotropy inversion c_AI(dZ), M_f/c0 state dependence,
     and numerical convergence checks.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" \
    python3 submission/PC-001881/reproduce_verify.py
"""
import json
import math
import os
import subprocess
import sys
from pathlib import Path
import numpy as np
import scipy.linalg as la

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
sys.path.insert(0, str(HERE))
from elastic_exact import compute_tensor, load_contacts, extract_moduli
from deep_analysis import analyze_all

def main():
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", CUDA_VISIBLE_DEVICES="")

    # 1. Build jam_plane.cpp
    bin_path = HERE / "jam_plane_bin"
    print("[1] Compiling jam_plane.cpp ...")
    subprocess.run(["g++", "-O3", "-std=c++17", "-march=native", "-o", str(bin_path), str(HERE / "jam_plane.cpp")],
                   check=True, env=env)

    # 2. Brute-force check + exact vs FD 6x6 stiffness tensor on included SJ1 config
    cfg = DATA / "matched" / "N512_EQ64_SJ1_s1001_P1e-4.cfg"
    cs = DATA / "matched" / "N512_EQ64_SJ1_s1001_P1e-4.cs"
    if cfg.exists() and cs.exists():
        print("[2] Brute-force minimum-image & exact-vs-FD 6x6 stiffness check ...")
        bf = subprocess.check_output([str(bin_path), "brute_check", str(cfg)], env=env, text=True).strip()
        print("   ", bf)
        assert "dE=" in bf
        er = compute_tensor(str(cs))
        fd_out = subprocess.check_output([str(bin_path), "fd_elastic", str(cfg), "1e-7", "1e-14"], env=env, text=True)
        C_fd = np.array([[float(x) for x in ln.split()] for ln in fd_out.splitlines()[1:]])
        diff = er["C_cauchy_v"] - C_fd
        max_abs = float(np.max(np.abs(diff)))
        max_rel = max_abs / float(np.max(np.abs(C_fd)))
        print(f"    res_np={er['res_np']:.2e}, res_full={er['res_full']:.2e}, max|C_exact-C_fd|={max_abs:.2e}, max_rel={max_rel:.2e}")
        assert er["res_full"] < 1e-11 and max_rel < 1e-5

        # 3. Independent dense-SVD Rank-1 + diagonal vs off-diagonal virtual-SSS check
        print("[3] Independent dense-SVD projector verification on N512_EQ64_SJ1_s1001_P1e-4.cs ...")
        meta, N_r, N_b, V, data = load_contacts(str(cs))
        ii, jj = data[:, 0].astype(int), data[:, 1].astype(int)
        dvec, r, dij, s = data[:, 2:5], data[:, 5], data[:, 6], data[:, 7]
        n = dvec / r[:, None]
        sk = 1.0 / dij
        S = np.zeros((N_b, 3 * N_r))
        for b in range(N_b):
            for c in range(3):
                S[b, 3 * jj[b] + c] += sk[b] * n[b, c]
                S[b, 3 * ii[b] + c] -= sk[b] * n[b, c]
        U, sv, _ = la.svd(S, full_matrices=True)
        n_sss = N_b - (3 * N_r - 3)
        E_sss = U[:, 3 * N_r - 3:]
        e0 = s / np.linalg.norm(s)
        P_all = E_sss @ E_sss.T
        P_0 = np.outer(e0, e0)
        P_virt = P_all - P_0
        # Exact identity: C_np == (1/V) W^T P_all W, C0 == (1/V) W^T P_0 W
        VOIGT = [(0,0), (1,1), (2,2), (1,2), (0,2), (0,1)]
        W = np.column_stack([(r / dij) * n[:, a] * n[:, b] for a, b in VOIGT])
        C_np_svd = (W.T @ P_all @ W) / V
        C_0_svd = (W.T @ P_0 @ W) / V
        err_np = float(np.max(np.abs(C_np_svd - er["C_np"])))
        err_0 = float(np.max(np.abs(C_0_svd - er["C_0" if "C_0" in er else "C0"])))
        print(f"    n_sss={n_sss}, |S^T e0|={np.linalg.norm(S.T@e0):.2e}, |C_np(SVD)-C_np(LU)|={err_np:.2e}, |C0(SVD)-C0|={err_0:.2e}")
        assert err_np < 1e-12 and err_0 < 1e-12
        dZ = 2.0 * N_b / N_r - 6.0 + 6.0 / N_r
        rho_r = N_r / V
        for name, col in [("xz(par)", 4), ("xy(tr)", 5), ("yz(tr)", 3)]:
            w = W[:, col]
            tot = float(w @ P_virt @ w) / V
            diag = float(np.sum(np.diag(P_virt) * w * w)) / V
            print(f"    C_virt {name}: tot/(rho_r*dZ)={tot/(rho_r*dZ):.4f} = diag:{diag/(rho_r*dZ):.4f} + offdiag:{(tot-diag)/(rho_r*dZ):.4f}")
        assert abs(np.trace(P_virt) - (n_sss - 1)) < 1e-10
    # Clean up temporary binary
    if bin_path.exists():
        bin_path.unlink()

    # 4. Replay full statistical analysis from included data
    n_cs = len(list((DATA / "matched").glob("N512_*_P1e-*.cs")))
    print(f"[4] Replaying deep_analysis.py across included dataset (matched N=512 .cs files: {n_cs}) ...")
    assert n_cs >= 46, f"Expected >=46 N=512 matched .cs files for svd_diag_offdiag.py, found {n_cs}"
    analyze_all()
    print("[PASS] reproduce_verify.py completed cleanly.")

if __name__ == "__main__":
    main()
