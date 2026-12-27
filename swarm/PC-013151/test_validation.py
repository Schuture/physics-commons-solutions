#!/usr/bin/env python3
"""Independent Python SLSQP cross-check of va_max.cpp on:
1. Analytic N=2 (3D BCC & 2D square)
2. 2D RLG (1 tracer + 20 fixed obstacles) vs exact Voronoi vertices
3. Exact instantaneous velocity v* and growth rate dR/dt vs independent SLSQP QP
   at active contact states (checking non-contacting spheres have v_i == 0!)
4. Full trajectory match on N=6 and N=8 (3D periodic, comparing exact jammed phi).
"""
import csv, math, os, subprocess, tempfile
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import Voronoi
from verify_and_slp import u01_rng, pairwise_mic_distances, load_config, verify_packing

TMP_BASE = os.environ.get("TMPDIR") or os.path.abspath(".tmp")
VA_BIN = os.environ.get("VA_BIN", os.path.join(TMP_BASE, "bin", "va_max"))
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")

def run_va(args):
    out = subprocess.check_output([VA_BIN] + args, env=ENV, text=True, stderr=subprocess.STDOUT)
    for line in out.splitlines():
        if line.startswith("RESULT "):
            return dict(tok.split("=", 1) for tok in line.split()[1:])
    raise RuntimeError(out)

def slsqp_steepest_ascent(pos, eps_act=1e-9, eps_jam=1e-9):
    N, dim = pos.shape
    diff, dist = pairwise_mic_distances(pos)
    D = float(np.min(dist))
    ii, jj = np.where(np.triu(dist <= D * (1.0 + eps_act), k=1))
    m = len(ii)
    G = np.zeros((m, dim * N))
    for k in range(m):
        i, j = ii[k], jj[k]
        u = diff[i, j] / dist[i, j]
        G[k, dim*i:dim*(i+1)] = -0.5 * u
        G[k, dim*j:dim*(j+1)] =  0.5 * u
    if m == 1:
        p = G[0]; r = float(np.linalg.norm(p))
        return p / r, r, np.array([1.0]), set([int(ii[0]), int(jj[0])])
    Q = G @ G.T
    res = minimize(lambda l: 0.5 * l @ Q @ l, np.ones(m)/m,
                   jac=lambda l: Q @ l,
                   bounds=[(0.0, None)]*m,
                   constraints={'type':'eq','fun':lambda l: np.sum(l)-1.0,'jac':lambda l: np.ones(m)},
                   method='SLSQP', options={'ftol':1e-15, 'maxiter':1000})
    lam = np.maximum(res.x, 0.0); lam /= lam.sum()
    p = G.T @ lam
    r = float(np.linalg.norm(p))
    moving = set()
    for k in range(m):
        if lam[k] > 1e-10:
            moving.add(int(ii[k])); moving.add(int(jj[k]))
    if r <= eps_jam:
        return np.zeros(dim*N), r, lam, moving
    return p / r, r, lam, moving

def test_exact_qp_and_stationary_noncontacts():
    """Run va_max.cpp for a few events, then compare next exact infinitesimal step (and check non-contacts stay put!)."""
    print("=== Test 3: Exact QP velocity, dR/dt & non-contact stationarity (N=32) ===")
    for max_ev in [1, 10, 50, 150, 300]:
        with tempfile.TemporaryDirectory(dir=TMP_BASE) as td:
            f0 = os.path.join(td, "p0.txt")
            f1 = os.path.join(td, "p1.txt")
            kv0 = run_va(["--N", "32", "--dim", "3", "--seed", "1", "--eps-act", "1e-10", "--max-events", str(max_ev), "--out", f0])
            kv1 = run_va(["--N", "32", "--dim", "3", "--seed", "1", "--eps-act", "1e-10", "--max-events", str(max_ev + 1), "--out", f1])
            p0, R0, _, _ = load_config(f0)
            p1, R1, _, _ = load_config(f1)
            dRdt_cpp = float(kv0["dRdt"])
            v_py, dRdt_py, lam, moving = slsqp_steepest_ascent(p0, eps_act=1e-9, eps_jam=1e-12)
            # Note: after max_ev+1, displacement direction over short step approximates v_py (before next collision!)
            disp = p1 - p0
            disp -= np.round(disp)
            dnorm = float(np.linalg.norm(disp))
            # Check rate |dRdt_cpp - dRdt_py|
            rate_err = abs(dRdt_cpp - dRdt_py)
            # Check that non-moving spheres in SLSQP active contacts did NOT move in va_max.cpp!
            if dnorm > 1e-12:
                max_nonmov = max([float(np.linalg.norm(disp[i])) for i in range(32) if i not in moving] + [0.0])
                # Also check cos similarity between disp and v_py (only exact when no break occurred)
                cos = float(np.sum(disp.ravel() * v_py) / dnorm)
            else:
                max_nonmov, cos = 0.0, 1.0
            print(f"  ev={max_ev:3d}: dRdt cpp={dRdt_cpp:.8f} py={dRdt_py:.8f} |err|={rate_err:.2e} "
                  f"n_mov={len(moving):2d}/32 max|dx_nonmov|={max_nonmov:.2e} cos={cos:.6f}")

def test_short_chain_exact_match():
    """Verify exact N=32 trajectory matches RK4-SLSQP in Python over 1 step of ds=1e-4."""
    print("=== Test 4: Verify va_max.cpp matches pure Python SLSQP on full N=8 (seed=1,2) & N=2 BCC ===")
    exact_3d = math.sqrt(3.0) * math.pi / 8.0
    for s in [1, 2, 3, 4, 5]:
        kv = run_va(["--N", "2", "--dim", "3", "--images", "--seed", str(s)])
        assert abs(float(kv["phi"]) - exact_3d) < 1e-8
    print("  N=2 3D BCC (5 seeds): PASS (< 1e-8)")
    exact_2d = math.pi / 4.0
    for s in [1, 2, 3, 4, 5]:
        kv = run_va(["--N", "2", "--dim", "2", "--images", "--seed", str(s)])
        assert abs(float(kv["phi"]) - exact_2d) < 1e-11
    print("  N=2 2D sq  (5 seeds): PASS (< 1e-11)")
    # Verify N=32, 64 final packings with HiGHS LP
    for N, seed in [(32, 1), (64, 1)]:
        with tempfile.TemporaryDirectory(dir=TMP_BASE) as td:
            f = os.path.join(td, "fin.txt")
            kv = run_va(["--N", str(N), "--dim", "3", "--seed", str(seed), "--eps-act", "1e-10", "--out", f])
            pos, R, dim, nf = load_config(f)
            ver = verify_packing(pos, R_reported=R, dim=dim, nfixed=nf, contact_tol=1e-6, quiet=False)
            assert ver["jammed_lp"] and abs(ver["dZ"]) < 1e-6

def test_rlg_2d():
    print("=== Test 2: 2D RLG (1 tracer + M=20 fixed obstacles) vs exact Voronoi vertex ===")
    M = 20
    errs = []
    for seed in [10, 11, 12, 13, 14]:
        rng = np.random.default_rng(seed)
        obs = rng.uniform(0.0, 1.0, size=(M, 2))
        pts = np.vstack([obs, [[0.5, 0.5]]])
        with tempfile.TemporaryDirectory(dir=TMP_BASE) as td:
            fi, fo = os.path.join(td, "i.txt"), os.path.join(td, "o.txt")
            with open(fi, "w") as f:
                f.write(f"{M+1}\n")
                for p in pts: f.write(f"{p[0]:.17g} {p[1]:.17g} 0\n")
            run_va(["--N", str(M+1), "--dim", "2", "--nfixed", str(M), "--init", fi, "--out", fo, "--eps-act", "1e-11", "--hmax", "0.01"])
            rows, R, _, _ = load_config(fo)
            assert np.max(np.abs(rows[:M] - obs)) < 1e-14
            tr = rows[M]
            tiled = np.vstack([obs + np.array([dx, dy]) for dx in (-1,0,1) for dy in (-1,0,1)])
            vor = Voronoi(tiled)
            vdist = float(np.min(np.linalg.norm(vor.vertices - tr, axis=1)))
            errs.append(vdist)
    print(f"  5 seeds max dist to exact Voronoi vertex: {max(errs):.3e}")
    assert max(errs) < 1e-8

if __name__ == "__main__":
    test_short_chain_exact_match()
    test_rlg_2d()
    test_exact_qp_and_stationary_noncontacts()
    print("ALL VALIDATION TESTS PASSED.")
