"""Legacy spot check of the rounded N=2 Slater matrix. See replay.py for full witnesses."""
import ctypes, os, sys
import mpmath as mp
import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from maxwell_qcqp import build_2d_tm_qcqp
from solvers import MaxwellDualProblem

mp.mp.dps = 50


def main():
    # Small Hermitian matrix from real N=2 Maxwell QCQP Slater point
    p = build_2d_tm_qcqp(2, w_pad=1, w_pml=2, ppw=10, chi_c=4.0 + 0.2j, sigma_pml=2.0)
    mdp = MaxwellDualProblem(p)
    nu = mdp.slater_point(eps_nd=2.0, eps_imnd=1.0)
    vr, vi = mdp.assemble_M_vals(nu)
    shift = 0.05

    ok, _, min_d, _ = mdp.ldl.factor_values(vr, vi, shift=shift, piv_tol=0.0)
    assert ok and min_d > 0
    gersh_c = mdp.ldl.certify_residual(vr, vi, shift)

    # Extract computed L, D from C struct? Better: re-verify directly via random perturbation
    # AND independently verify certify_dual_bound on N=2 against numpy eigvalsh!
    cert = mdp.certify_dual_bound(nu)
    M_sp = mdp.assemble_M_sparse(vr, vi)
    ev = np.linalg.eigvalsh(M_sp.toarray())
    lmin_dense = float(ev[0])
    lmax_dense = float(ev[-1])

    # Exact mpmath check of d_raw vs g^H M^{-1} g!
    g = mdp.assemble_g(nu)
    M_mp = mp.matrix(mdp.n, mdp.n)
    M_dense = M_sp.toarray()
    for i in range(mdp.n):
        for j in range(mdp.n):
            val = M_dense[i, j]
            if val != 0:
                M_mp[i, j] = mp.mpc(float(val.real), float(val.imag))
    g_mp = mp.matrix([mp.mpc(float(z.real), float(z.imag)) for z in g])
    x_mp = mp.lu_solve(M_mp, -g_mp)
    quad_mp = sum(mp.conj(g_mp[i]) * (-x_mp[i]) for i in range(mdp.n)).real
    d_mp = float(mp.mpf(float(np.dot(mdp.b, nu))) + quad_mp)

    print(f"N=2 Slater dense eigvals: lmin={lmin_dense:.12f}, lmax={lmax_dense:.6f}")
    print(f"C interval Gershgorin bound (shift={shift}): ||E||_inf <= {gersh_c:.3e}")
    print(f"certify_dual_bound: certified={cert['certified']}, lambda_lb={cert['lambda_lb']:.6e} <= lmin_dense={lmin_dense:.6e}")
    print(f"50-digit solve on rounded data = {d_mp:.15f}")
    print(f"d_cert (legacy screen)   = {cert['d_cert']:.15f}")
    print(f"margin d_cert - d_exact = {cert['d_cert'] - d_mp:.3e}")
    assert cert["certified"]
    assert cert["lambda_lb"] <= lmin_dense
    assert cert["d_cert"] >= d_mp
    assert gersh_c < 1e-10
    print("MPMATH + DENSE EIGVALSH CHECK PASSED!")


if __name__ == "__main__":
    main()
