#!/usr/bin/env python3
"""Symbolic and numerical verification for PC-007284.

Checks:
0. Exact review cases for Type-1 record dependence and trace-inclusive homodyne feedback.
1. Exact SymPy identities for Wiseman-Milburn homodyne feedback (FME dual == SLH),
   examples of single-qubit QND/BAE creation with H_c = 0, normal-L full IO-DFS,
   and the finite-dimensional double-commutator trace identity.
2. Noise-algebra Artin-Wedderburn structural table for d=2, d=3, d=4 (two qubits),
   including contrast with Ticozzi-Viola (2008) Example 4 Schrödinger-picture DFS
   and d=3, d=4 examples of plants with trivial open-loop commutant obtaining strict quantum
   IO-DFS under WM feedback with NO H_c.
3. Type-1 CF feedback reduction (including S_12 != 0), Type-1 CF
   QND construction (d_K = d + 1, |Phi^+>) and Type-1 CF strict quantum
   IO-DFS construction (d_K = d^2, 3-copy S_3 standard irrep (2,1)) verified for
   d = 2, 3 for DFS and d = 2, 3, 4 for QND, with master-equation tests at d = 2.
4. Type-1 CF partial trace, diagnostic commutator objective, and Kerr cavity
   truncation convergence N=12..24. The optimization alone gives no BAE criterion.
5. Type-2 CF constructions (both scattering signs checked) and BAE obstruction
   (L1 = sm, L2 = 2 sm). Direct-detection feedback examples on vacuum input.
6. Discrete-time SME trajectory test of single-qubit WM homodyne feedback (H_c = 0)
   under a coherent pulse in W_{theta+pi/2}: open-loop vs tau = 0 (several dt)
   vs finite bandwidth tau > 0, plus an RK4 master-equation check.
7. Type-2 MF cancellation check on L1 = 2 sp, L2 = sx, H = sz and
   S_12 != 0 feedback-reduction check.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 -B verify_pc007284.py
"""
import json
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
import sympy as sp
from scipy.linalg import expm
from scipy.optimize import minimize

# ---------- Basic matrices & helpers ----------
I2 = np.eye(2, dtype=complex)
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
sm = np.array([[0, 0], [1, 0]], dtype=complex)  # |1><0| = (sx - i sy)/2
sp_op = sm.conj().T


def kron(*mats):
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


def comm(A, B):
    return A @ B - B @ A


def im_hermitian(M):
    """Imaginary part (M-M^dagger)/(2i) in the SLH series rule."""
    return (M - M.conj().T) / (2j)


def cascade(after, before):
    """SLH series product on one common space, with the rightmost port first."""
    S2, L2, H2 = after
    S1, L1, H1 = before
    return (S2 @ S1, L2 + S2 @ L1, H1 + H2 + im_hermitian(L2.conj().T @ S2 @ L1))


def lind_heis(L, O):
    return 0.5 * (L.conj().T @ comm(O, L) + comm(L.conj().T, O) @ L)


def drift_heis(H, Ls, O):
    out = 1j * comm(H, O)
    for L in Ls:
        out += lind_heis(L, O)
    return out


def me_step_rk4(rho, H, Ls, dt):
    def rhs(r):
        out = -1j * comm(H, r)
        for L in Ls:
            out += L @ r @ L.conj().T - 0.5 * (L.conj().T @ L @ r + r @ L.conj().T @ L)
        return out

    k1 = rhs(rho)
    k2 = rhs(rho + 0.5 * dt * k1)
    k3 = rhs(rho + 0.5 * dt * k2)
    k4 = rhs(rho + dt * k3)
    return rho + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)


def orth_basis(mats, tol=1e-9):
    d = mats[0].shape[0]
    vecs = np.array([M.reshape(-1) for M in mats], dtype=complex)
    _, s, vt = np.linalg.svd(vecs, full_matrices=False)
    scale = max(s[0], 1.0) if len(s) else 1.0
    keep = s > tol * scale
    return [v.reshape(d, d) for v in vt[keep]]


def noise_algebra_info(H, Ls, tol=1e-9):
    """Numerical Artin-Wedderburn summary of A_noise = alg^*(I, {ad_H^k(L_j), ad_H^k(L_j^+)})."""
    d = H.shape[0]
    Id = np.eye(d, dtype=complex)
    seed_gens = []
    for L in Ls:
        if np.linalg.norm(L) > tol:
            seed_gens.append(L)
            seed_gens.append(L.conj().T)
    if not seed_gens:
        return dict(
            dim_A=1, dim_comm=d * d, dim_center=1,
            strict_dfs_dim=d * d - 1, lin_dfs_dim=d * d - 1,
            non_abelian=(d >= 2), qnd_strict_exists=False,
        )
    ad_basis = orth_basis(seed_gens, tol)
    while True:
        nb = orth_basis(list(ad_basis) + [comm(H, B) for B in ad_basis], tol)
        if len(nb) == len(ad_basis):
            break
        ad_basis = nb
    basis = orth_basis([Id] + ad_basis, tol)
    gens = list(ad_basis) + [B.conj().T for B in ad_basis]
    while True:
        nb = orth_basis(list(basis) + [A @ G for A in basis for G in gens], tol)
        if len(nb) == len(basis):
            break
        basis = nb
    eqs = [kron(B, Id) - kron(Id, B.T) for B in basis]
    M = np.vstack(eqs)
    _, s, vt = np.linalg.svd(M, full_matrices=False)
    rank = int(np.sum(s > tol * max(s[0], 1.0)))
    # Rows of V^H are conjugate transposes of the right null vectors.
    comm_basis = [v.conj().reshape(d, d) for v in vt[rank:]]
    assert all(np.linalg.norm(M @ v.ravel()) < 10 * tol * max(s[0], 1.0)
               for v in comm_basis)
    c_dim = len(comm_basis)
    non_ab = max((np.linalg.norm(comm(A, B)) for A in comm_basis for B in comm_basis), default=0.0)
    if c_dim <= 1:
        z_dim = c_dim
    else:
        C_stack = np.column_stack([Y.reshape(-1) for Y in comm_basis])
        ZM = np.vstack([(kron(Y, Id) - kron(Id, Y.T)) @ C_stack for Y in comm_basis])
        _, zs, _ = np.linalg.svd(ZM, full_matrices=False)
        z_scale = max(zs[0], 1.0) if len(zs) else 1.0
        z_dim = int(c_dim - np.sum(zs > tol * z_scale))
    C_stack = np.column_stack([Y.reshape(-1) for Y in comm_basis])
    O_mat = np.vstack([Mat.conj().reshape(-1) for Mat in ([Id] + seed_gens)]) @ C_stack
    _, os_, _ = np.linalg.svd(O_mat, full_matrices=False)
    o_scale = max(os_[0], 1.0) if len(os_) else 1.0
    lin_dfs_dim = int(c_dim - np.sum(os_ > tol * o_scale))
    return dict(
        dim_A=len(basis), dim_comm=c_dim, dim_center=z_dim,
        strict_dfs_dim=c_dim - z_dim, lin_dfs_dim=lin_dfs_dim,
        non_abelian=bool(non_ab > 1e-6), qnd_strict_exists=bool(z_dim >= 2),
    )


def check_reducing_block(H, L, F):
    """Exact check of the d=3,4 decimal examples in Theorem 3(6), theta=0."""
    def exact(A):
        # The data for these two examples have at most one decimal place.
        def entry(z):
            a, b = round(10 * z.real), round(10 * z.imag)
            assert abs(z - (a + 1j * b) / 10) < 1e-14
            return (sp.Integer(a) + sp.I * b) / 10
        return sp.Matrix([[entry(z) for z in row] for row in A])

    H, L, F = map(exact, (H, L, F))
    d = H.rows
    assert H == H.H and F == F.H
    # Each block of equations tests [G,O]=0 on row-major vectorizations.
    # Stop as soon as the identity spans the kernel.
    equations = sp.zeros(0, d * d)
    G = L
    for k in range(d * d):
        for B in (G, G.H):
            equations = equations.col_join(sp.kronecker_product(B, sp.eye(d)) -
                                           sp.kronecker_product(sp.eye(d), B.T))
        rank = equations.rank()
        if rank == d * d - 1:
            break
        G = H * G - G * H
    assert rank == d * d - 1
    Lcl = (L - sp.I * F).applyfunc(sp.expand)
    Hcl = (H + (F * L + L.H * F) / 2).applyfunc(sp.expand)
    for B in (Lcl, Hcl):
        assert B[:2, 2:] == sp.zeros(2, d - 2)
        assert B[2:, :2] == sp.zeros(d - 2, 2)
    assert Lcl[:2, :2] == sp.eye(2)
    return {"open_commutator_rank": int(rank), "max_ad_H_order_used": k,
            "closed_reducing_block_dimension": 2}


def simp(M):
    return sp.simplify(M.applyfunc(lambda e: sp.expand_complex(e.rewrite(sp.exp))))


def main():
    from review_checks import run_checks

    print("=== 0. Exact record and trace checks ===")
    summary = {"review_checks": run_checks()}
    print(json.dumps(summary["review_checks"], indent=2))

    # =========================================================
    # 1. SymPy symbolic proofs & identities
    # =========================================================
    print("=== 1. SymPy Symbolic Verification ===")
    sx_s = sp.Matrix([[0, 1], [1, 0]])
    sy_s = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz_s = sp.Matrix([[1, 0], [0, -1]])
    sm_s = sp.Matrix([[0, 0], [1, 0]])  # |1><0| = (sx - i sy)/2

    def scomm(A, B):
        return A * B - B * A

    def sdrift(H, L, O):
        return sp.I * scomm(H, O) + sp.Rational(1, 2) * (L.H * scomm(O, L) + scomm(L.H, O) * L)

    ax, ay, az = sp.symbols("ax ay az", real=True)
    c1x, c1y, c1z = sp.symbols("c1x c1y c1z", real=True)
    c2x, c2y, c2z = sp.symbols("c2x c2y c2z", real=True)
    fx, fy, fz = sp.symbols("fx fy fz", real=True)
    u0, v0, f0 = sp.symbols("u0 v0 f0", real=True)
    Hs = (ax * sx_s + ay * sy_s + az * sz_s) / 2
    Ls = (c1x * sx_s + c1y * sy_s + c1z * sz_s + sp.I * (c2x * sx_s + c2y * sy_s + c2z * sz_s)) / 2
    Ls += (u0 + sp.I * v0) * sp.eye(2)
    Fs = f0 * sp.eye(2) + fx * sx_s + fy * sy_s + fz * sz_s
    Lcl_s = Ls - sp.I * Fs
    Hcl_s = Hs + sp.Rational(1, 2) * (Fs * Ls + Ls.H * Fs)

    for name, O in [("sx", sx_s), ("sy", sy_s), ("sz", sz_s)]:
        wm_rhs = (sdrift(Hs, Ls, O)
                  + sp.I * scomm(Fs, O) * Ls + Ls.H * sp.I * scomm(Fs, O)
                  - sp.Rational(1, 2) * scomm(Fs, scomm(Fs, O)))
        assert sp.simplify(wm_rhs - sdrift(Hcl_s, Lcl_s, O)) == sp.zeros(2, 2), f"WM!=SLH on {name}"
    assert sp.simplify((Lcl_s + Lcl_s.H) - (Ls + Ls.H)) == sp.zeros(2, 2)
    # Also verify exact algebraic rewrite of H_cl = H_0 - (1/2){K, M_H} + (i/2)[M_A, K]
    MH_s = (Ls + Ls.H) / 2
    MA_s = (Ls - Ls.H) / (2 * sp.I)
    Ks = MA_s - Fs
    H0_s = Hs + sp.Rational(1, 2) * (MA_s * MH_s + MH_s * MA_s)
    Hcl_alt = H0_s - sp.Rational(1, 2) * (Ks * MH_s + MH_s * Ks) + sp.I * sp.Rational(1, 2) * scomm(MA_s, Ks)
    assert sp.simplify(Hcl_s - Hcl_alt) == sp.zeros(2, 2)
    # Removing the scalar part of a coupling needs a Hamiltonian correction.
    ell = u0 + sp.I * v0
    Ns = Ls - ell * sp.eye(2)
    Hshift = (ell * Ns.H - sp.conjugate(ell) * Ns) / (2 * sp.I)
    for O in (sx_s, sy_s, sz_s):
        residual = sdrift(Hs, Ls, O) - sdrift(Hs + Hshift, Ns, O)
        assert residual.applyfunc(sp.expand) == sp.zeros(2, 2)
    print("PASS 1a: WM FME dual == SLH (I, L-iF, H + (FL+L^+F)/2), Lcl+Lcl^+ == L+L^+, Hcl rewrite exact.")

    # Single-qubit arbitrary H, L=sqrt(gam)*sm -> QND+BAE with NO H_c
    gam, Delta, wpar = sp.symbols("gam Delta wpar", positive=True)
    th = sp.Symbol("th", real=True)
    sig_th_s = sp.cos(th) * sx_s - sp.sin(th) * sy_s
    H_q = (wpar * sig_th_s + Delta * sz_s) / 2
    L_q = sp.sqrt(gam) * sm_s
    M_q = simp((sp.cos(th) - sp.I * sp.sin(th)) * L_q)
    MH_q = simp((M_q + M_q.H) / 2)
    MA_q = simp((M_q - M_q.H) / (2 * sp.I))
    assert simp(MH_q - sp.sqrt(gam) / 2 * sig_th_s) == sp.zeros(2, 2)
    k_s = Delta / sp.sqrt(gam)
    F_q = MA_q - k_s * sig_th_s
    Lcl_q = simp((sp.cos(th) + sp.I * sp.sin(th)) * (MH_q + sp.I * k_s * sig_th_s))
    Hcl_q = simp(H_q + sp.Rational(1, 2) * (F_q * M_q + M_q.H * F_q))
    assert simp(scomm(Hcl_q, sig_th_s)) == sp.zeros(2, 2)
    assert simp(scomm(Lcl_q, sig_th_s)) == sp.zeros(2, 2)
    assert simp(scomm(Lcl_q.H, sig_th_s)) == sp.zeros(2, 2)
    print("PASS 1b: Arbitrary qubit H=(wpar*sig_th + Delta*sz)/2, L=sqrt(gam)*sm -> QND+BAE with H_c=0.")

    # Normal single qubit L=sz, H=ax*sx/2 -> full 2D IO-DFS at theta=pi/2, F=-sz, H_c=0
    M_z = -sp.I * sz_s
    F_z = -sz_s
    assert sp.simplify(sp.I * (M_z - sp.I * F_z)) == sp.zeros(2, 2)
    assert sp.simplify(ax * sx_s / 2 + sp.Rational(1, 2) * (F_z * M_z + M_z.H * F_z) - ax * sx_s / 2) == sp.zeros(2, 2)
    print("PASS 1c: Single qubit L=sz, H=ax*sx/2, theta=pi/2, F=-sz -> Lcl=0, Hcl=H (full 2D IO-DFS, H_c=0).")

    # Symbolic check of double-commutator trace identity for arbitrary 2x2 Hermitian A, B
    a1, a2, a3, b1, b2, b3 = sp.symbols("a1 a2 a3 b1 b2 b3", real=True)
    As = a1 * sx_s + a2 * sy_s + a3 * sz_s
    Bs = b1 * sx_s + b2 * sy_s + b3 * sz_s
    C_ab = scomm(As, Bs)
    lhs = sp.simplify(sp.trace(C_ab.H * C_ab))
    rhs = sp.simplify(sp.trace(Bs * scomm(As, scomm(As, Bs))))
    assert sp.simplify(lhs - rhs) == 0
    print("PASS 1d: double-commutator trace identity Tr([A,B]^+[A,B]) == Tr(B[A,[A,B]]) verified.")
    summary["sympy_checks"] = "ALL_PASS"

    # =========================================================
    # 2. Noise-Algebra Structural Table (d=2, 3, 4)
    # =========================================================
    print("\n=== 2. Noise-Algebra Structural Table ===")
    Jx = 0.5 * (kron(sx, I2) + kron(I2, sx))
    Jy = 0.5 * (kron(sy, I2) + kron(I2, sy))
    Jz = 0.5 * (kron(sz, I2) + kron(I2, sz))
    Jm = kron(sm, I2) + kron(I2, sm)

    # d=3 no-H_c quantum IO-DFS
    L3 = np.diag([1.0, 1.0, -2.0]).astype(complex) + 1j * np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex)
    H3 = (1j * np.array([[0, 0, 0], [0, 0, 1], [0, -1, 0]], dtype=complex)
          + 0.5 * np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex)
          + 0.7 * np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], dtype=complex))
    MH3, MA3 = 0.5 * (L3 + L3.conj().T), (L3 - L3.conj().T) / (2j)
    F3 = MA3 - np.diag([0.0, 0.0, -2.0]).astype(complex)
    Lcl3, Hcl3 = L3 - 1j * F3, H3 + 0.5 * (F3 @ L3 + L3.conj().T @ F3)

    # d=4 (2Q) no-H_c quantum IO-DFS with trivial open-loop commutant
    L4 = np.diag([1.0, 1.0, -1.0, -1.0]).astype(complex) + 1j * np.array([
        [0, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 1], [0, 0, 1, 0]], dtype=complex)
    MH4, MA4 = 0.5 * (L4 + L4.conj().T), (L4 - L4.conj().T) / (2j)
    H4 = (-0.5 * (MA4 @ MH4 + MH4 @ MA4)
          + 0.7 * np.array([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]], dtype=complex)
          + 1j * np.array([[0, 0, 0, 0], [0, 0, 1, 0], [0, -1, 0, 0], [0, 0, 0, 0]], dtype=complex)
          + 0.9 * np.array([[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], dtype=complex))
    F4 = MA4 - np.diag([0.0, 0.0, -2.0, -2.0]).astype(complex)
    Lcl4, Hcl4 = L4 - 1j * F4, H4 + 0.5 * (F4 @ L4 + L4.conj().T @ F4)

    # d=4 Ticozzi-Viola Ex. 4 (Schrödinger DFS, NOT Heisenberg IO-DFS)
    M_tv, F_tv = kron(sx, sx), -kron(sy, sx)
    H_tv = np.diag([0.1, 0.4, 0.9, 1.7]).astype(complex)
    Lcl_tv = M_tv - 1j * F_tv
    Hcl_tv = H_tv + 0.5 * (F_tv @ M_tv + M_tv.conj().T @ F_tv)
    P_dfs_tv = kron(np.diag([1, 0]), I2)
    bar_sz_tv = kron(np.diag([1, 0]), sz)
    assert np.linalg.norm(Lcl_tv - 2 * kron(sp_op, sx)) < 1e-12
    assert np.linalg.norm(Lcl_tv @ P_dfs_tv) < 1e-12
    assert np.linalg.norm(comm(Hcl_tv, P_dfs_tv)) < 1e-12
    tv_heis_norm = float(np.linalg.norm(comm(bar_sz_tv, Lcl_tv)))

    # d=4 collective decay with asymmetric XX+Z (WM+CHC)
    H2a = 0.7 * kron(sz, I2) + 1.3 * kron(I2, sz) + 0.5 * (kron(sx, sx) + kron(sy, sy))
    # d=4 local decay with XX+YY (WM+CHC)
    H2c = 0.5 * (kron(sx, sx) + kron(sy, sy))
    L2c = kron(sm, I2)
    assert np.allclose(np.linalg.eigvalsh((Jm + Jm.conj().T) / 2), [-1, 0, 0, 1])
    assert np.allclose(np.linalg.eigvalsh((L2c + L2c.conj().T) / 2), [-.5, -.5, .5, .5])
    # d=4 collective dephasing with X1 + XX (WM no H_c)
    H2d = 0.5 * kron(sx, I2) + 0.7 * kron(sx, sx)

    # d=2 generic H, L=sm
    H1 = (0.3 * sx + 0.4 * sy + 0.5 * sz) / 2
    L1 = sm
    th1 = np.arctan2(-0.4, 0.3)
    M1 = np.exp(-1j * th1) * L1
    MA1 = (M1 - M1.conj().T) / (2j)
    sig_th1 = np.cos(th1) * sx - np.sin(th1) * sy
    F1 = MA1 - 0.5 * sig_th1
    Lcl1 = np.exp(1j * th1) * (M1 - 1j * F1)
    Hcl1 = H1 + 0.5 * (F1 @ M1 + M1.conj().T @ F1)

    # Check single-qubit non-normal L cannot have degenerate M_H(theta)
    th_grid = np.linspace(0, np.pi, 1000)
    min_gap_sm = min(np.min(np.diff(np.linalg.eigvalsh(np.cos(t) * 0.5 * sx - np.sin(t) * 0.5 * sy))) for t in th_grid)
    LH3 = np.diag([1.0, 0.0, -1.0])
    LA3 = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=float)
    min_gap_d3 = min(np.min(np.diff(np.linalg.eigvalsh(np.cos(t) * LH3 + np.sin(t) * LA3))) for t in th_grid)

    cases = [
        ("d2_sm_open", H1, [L1]),
        ("d2_sm_wm_noHc", Hcl1, [Lcl1]),
        ("d2_sz_open", 0.5 * sx, [sz]),
        ("d2_sz_wm_noHc", 0.5 * sx, [np.zeros((2, 2))]),
        ("d3_lin_vs_strict_open", np.zeros((3, 3)), [np.diag([1.0, -1.0, 0.0])]),
        ("d3_noHc_open", H3, [L3]),
        ("d3_noHc_wm", Hcl3, [Lcl3]),
        ("d4_noHc_open", H4, [L4]),
        ("d4_noHc_wm", Hcl4, [Lcl4]),
        ("d4_Jm_asymm_open", H2a, [Jm]),
        ("d4_Jm_asymm_wm_chc", np.zeros((4, 4)), [Jx]),
        ("d4_sm1_XXYY_open", H2c, [L2c]),
        ("d4_sm1_XXYY_wm_chc", np.zeros((4, 4)), [0.5 * kron(sx, I2)]),
        ("d4_Jz_open", H2d, [Jz]),
        ("d4_Jz_wm_noHc", H2d, [np.zeros((4, 4))]),
        ("d4_TV_ex4_closed", Hcl_tv, [Lcl_tv]),
        ("d2_type2_cf_open", 0.5 * sx, [sm, sp_op]),
        ("d2_type2_cf_closed", 0.5 * sx, [sx]),
    ]
    table = {}
    for name, Hc, Lcs in cases:
        info = noise_algebra_info(Hc, Lcs)
        table[name] = info
        print(f"  {name:24s}: {info}")
    print(f"  TV Ex.4 ||[bar_sz, Lcl]||_F = {tv_heis_norm:.6f} (Schrödinger DFS, NOT IO-DFS)")
    print(f"  min eigenvalue gap: d=2 (sm) = {min_gap_sm:.6f}, generic d=3 = {min_gap_d3:.6f}")
    assert not table["d2_sm_open"]["non_abelian"] and not table["d2_sm_wm_noHc"]["non_abelian"]
    assert not table["d2_sm_open"]["qnd_strict_exists"] and table["d2_sm_wm_noHc"]["qnd_strict_exists"]
    assert np.linalg.norm(comm(Hcl1, sig_th1)) < 1e-12
    assert np.linalg.norm(comm(Lcl1, sig_th1)) < 1e-12
    assert table["d2_sz_wm_noHc"]["strict_dfs_dim"] == 3
    assert table["d3_lin_vs_strict_open"]["strict_dfs_dim"] == 0 and table["d3_lin_vs_strict_open"]["lin_dfs_dim"] == 1
    assert table["d3_noHc_open"]["dim_comm"] == 1 and table["d3_noHc_wm"]["non_abelian"]
    assert table["d4_noHc_open"]["dim_comm"] == 1 and table["d4_noHc_wm"]["strict_dfs_dim"] == 6
    assert table["d4_Jm_asymm_open"]["dim_comm"] == 1 and table["d4_Jm_asymm_wm_chc"]["strict_dfs_dim"] == 3
    assert table["d4_sm1_XXYY_open"]["dim_comm"] == 1 and table["d4_sm1_XXYY_wm_chc"]["strict_dfs_dim"] == 6
    assert table["d4_Jz_open"]["dim_comm"] == 1 and table["d4_Jz_wm_noHc"]["strict_dfs_dim"] == 15
    assert not table["d4_TV_ex4_closed"]["non_abelian"] and tv_heis_norm > 2.0
    assert not table["d2_type2_cf_open"]["qnd_strict_exists"] and table["d2_type2_cf_closed"]["qnd_strict_exists"]
    summary["noise_algebra_table"] = table
    summary["exact_noHc_blocks"] = {
        "d3_noHc": check_reducing_block(H3, L3, F3),
        "d4_noHc": check_reducing_block(H4, L4, F4),
    }
    summary["tv_ex4_heis_norm"] = tv_heis_norm
    summary["min_eig_gaps"] = {"d2_sm": float(min_gap_sm), "d3_generic": float(min_gap_d3)}

    # =========================================================
    # 3. Universal Type-1 CF QND (d_K=d+1) & Strict IO-DFS (d_K=d^2)
    # =========================================================
    print("\n=== 3. Universal Type-1 CF Constructions ===")
    rng = np.random.default_rng(7)
    cf_qnd_res = {}
    for d in [2, 3, 4]:
        HP = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        HP = 0.5 * (HP + HP.conj().T)
        LP = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        c = 1.5 + 0.3j
        while abs(np.real(d * c - np.trace(LP))) < 0.3:
            c += 1.0
        HK = np.zeros((d + 1, d + 1), dtype=complex)
        HK[:d, :d] = -HP.T
        LK = np.zeros((d + 1, d + 1), dtype=complex)
        LK[:d, :d] = c * np.eye(d) - LP.T
        LK1 = LK2 = 0.5 * LK
        Id, IK = np.eye(d), np.eye(d + 1)
        Lcl = kron(LP, IK) + kron(Id, LK1 + LK2)
        Hcl = kron(HP, IK) + kron(Id, HK)
        phi = np.zeros(d * (d + 1), dtype=complex)
        for j in range(d):
            phi[j * (d + 1) + j] = 1.0 / np.sqrt(d)
        O = np.outer(phi, phi.conj()) - np.eye(d * (d + 1)) / (d * (d + 1))
        err = float(max(np.linalg.norm(comm(O, Lcl)), np.linalg.norm(comm(O, Lcl.conj().T)), np.linalg.norm(comm(O, Hcl))))
        vis1 = float(abs(np.trace(O @ (Lcl + Lcl.conj().T))))
        vis_exp = float(abs(2 * np.real((d * c - np.trace(LP)) / (d * (d + 1)))))
        assert err < 1e-12 and abs(vis1 - vis_exp) < 1e-12
        cf_qnd_res[f"d={d}"] = {"d_K": d + 1, "comm_err": err, "vis_L1": vis1, "vis_expected": vis_exp}
        print(f"  CF QND d={d}, d_K={d+1}: comm_err={err:.2e}, |Tr(O Lcl,1)|={vis1:.6f}")

    # Master-equation check of d=2, d_K=3 CF QND on generic qubit H1, L1
    c_q = 1.5
    HK3 = np.zeros((3, 3), dtype=complex); HK3[:2, :2] = -H1.T
    LK3 = np.zeros((3, 3), dtype=complex); LK3[:2, :2] = c_q * I2 - L1.T
    Lcl_qnd = kron(L1, np.eye(3)) + kron(I2, LK3)
    Hcl_qnd = kron(H1, np.eye(3)) + kron(I2, HK3)
    phi2 = np.zeros(6, dtype=complex); phi2[0] = phi2[4] = 1.0 / np.sqrt(2)
    Oq = np.outer(phi2, phi2.conj()) - np.eye(6) / 6.0
    ra = np.outer(phi2, phi2.conj())
    psi_b = np.zeros(6, dtype=complex); psi_b[1] = 1.0
    rb = np.outer(psi_b, psi_b.conj())
    oa0, ob0 = float(np.real(np.trace(Oq @ ra))), float(np.real(np.trace(Oq @ rb)))
    ya = yb = 0.0
    dt = 1e-3
    for _ in range(500):
        ya += float(np.real(np.trace((Lcl_qnd + Lcl_qnd.conj().T) @ ra))) * dt
        yb += float(np.real(np.trace((Lcl_qnd + Lcl_qnd.conj().T) @ rb))) * dt
        ra = me_step_rk4(ra, Hcl_qnd, [Lcl_qnd], dt)
        rb = me_step_rk4(rb, Hcl_qnd, [Lcl_qnd], dt)
    oaT, obT = float(np.real(np.trace(Oq @ ra))), float(np.real(np.trace(Oq @ rb)))
    print(f"  CF QND ME (d=2,d_K=3): Oa drift={abs(oaT-oa0):.2e}, Ob drift={abs(obT-ob0):.2e}, E[Ya]={ya:.6f}, E[Yb]={yb:.6f}")
    assert abs(oaT - oa0) < 1e-13 and abs(obT - ob0) < 1e-13 and abs(ya - yb) > 0.1
    cf_qnd_res["me_d2"] = {"oa_drift": abs(oaT - oa0), "ob_drift": abs(obT - ob0), "EYa": ya, "EYb": yb}

    # Universal 3-copy S_3 strict quantum IO-DFS (d_K = d^2)
    cf_dfs_res = {}
    for d in [2, 3]:
        HP = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        HP = 0.5 * (HP + HP.conj().T)
        LP1 = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        LP2 = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        Id = np.eye(d, dtype=complex)

        def coll(A):
            return kron(A, Id, Id) + kron(Id, A, Id) + kron(Id, Id, A)

        Hcl, Lcl1, Lcl2 = coll(HP), coll(LP1), coll(LP2)

        def perm_op(perm):
            P = np.zeros((d**3, d**3), dtype=complex)
            for i in range(d):
                for j in range(d):
                    for k in range(d):
                        tup = [i, j, k]
                        nt = [tup[perm[0]], tup[perm[1]], tup[perm[2]]]
                        P[(nt[0] * d + nt[1]) * d + nt[2], (i * d + j) * d + k] = 1.0
            return P

        t12, t23, t13 = perm_op((1, 0, 2)), perm_op((0, 2, 1)), perm_op((2, 1, 0))
        c123, c132 = t12 @ t23, t23 @ t12
        P21 = (2.0 / 6.0) * (2.0 * np.eye(d**3) - c123 - c132)
        exp_rank = 2 * d * (d * d - 1) // 3
        assert np.linalg.norm(P21 @ P21 - P21) < 1e-12
        assert abs(np.trace(P21) - exp_rank) < 1e-10
        szL = t12 @ P21
        sxL = ((t23 - t13) / np.sqrt(3.0)) @ P21
        syL = (-1j * (c123 - c132) / np.sqrt(3.0)) @ P21
        assert np.linalg.norm(comm(sxL, syL) - 2j * szL) < 1e-12
        assert np.linalg.norm(comm(syL, szL) - 2j * sxL) < 1e-12
        assert np.linalg.norm(comm(szL, sxL) - 2j * syL) < 1e-12
        assert np.linalg.norm(sxL @ sxL - P21) < 1e-12
        ops = [Hcl, Lcl1, Lcl2, Lcl1.conj().T, Lcl2.conj().T]
        max_comm = float(max(np.linalg.norm(comm(sig, op)) for sig in [sxL, syL, szL] for op in ops))
        words = [np.eye(d**3)] + ops + [a @ b for a in ops for b in ops] + [a @ b @ c for a in ops for b in ops for c in ops]
        max_tr = float(max(abs(np.trace(sig @ w)) for sig in [sxL, syL, szL] for w in words))
        assert max_comm < 1e-12 and max_tr < 1e-11
        entry = {"d_K": d * d, "rank_P21": exp_rank, "max_comm": max_comm, "max_tr_words3": max_tr}
        if d == 2:
            entry["aw_2port"] = noise_algebra_info(Hcl, [Lcl1, Lcl2])
            # Also verify ME invariance of TRUE S_3-permutation logical Paulis on generic qubit H1, L1!
            Hcl_d = coll(H1); Lcl_d = coll(L1)
            v0L = np.zeros(8, dtype=complex); v0L[0b010] = 1 / np.sqrt(2); v0L[0b100] = -1 / np.sqrt(2)
            v1L = np.zeros(8, dtype=complex); v1L[0b010] = 1 / np.sqrt(6); v1L[0b100] = 1 / np.sqrt(6); v1L[0b001] = -2 / np.sqrt(6)
            vpL = (v0L + 1j * v1L) / np.sqrt(2)
            rhos = [np.outer(v, v.conj()) for v in [v0L, v1L, vpL]]
            L1d, L2d, Nd = Lcl_d + Lcl_d.conj().T, -1j * (Lcl_d - Lcl_d.conj().T), Lcl_d.conj().T @ Lcl_d
            oy1, oy2, on = [0.0] * 3, [0.0] * 3, [0.0] * 3
            b0 = [[float(np.real(np.trace(s @ r))) for s in [sxL, syL, szL]] for r in rhos]
            for _ in range(500):
                for i in range(3):
                    oy1[i] += float(np.real(np.trace(L1d @ rhos[i]))) * dt
                    oy2[i] += float(np.real(np.trace(L2d @ rhos[i]))) * dt
                    on[i] += float(np.real(np.trace(Nd @ rhos[i]))) * dt
                    rhos[i] = me_step_rk4(rhos[i], Hcl_d, [Lcl_d], dt)
            bT = [[float(np.real(np.trace(s @ r))) for s in [sxL, syL, szL]] for r in rhos]
            b_drift = float(max(abs(bT[i][j] - b0[i][j]) for i in range(3) for j in range(3)))
            o_diff = float(max(np.ptp(oy1), np.ptp(oy2), np.ptp(on)))
            assert b_drift < 1e-13 and o_diff < 1e-13
            entry["me_logical_bloch_drift"] = b_drift
            entry["me_max_output_diff"] = o_diff
            print(f"  CF IO-DFS ME (d=2,d_K=4): S_3 Bloch drift={b_drift:.2e}, output diff={o_diff:.2e}")
        cf_dfs_res[f"d={d}"] = entry
        print(f"  CF IO-DFS d={d}, d_K={d*d}: rank(P21)={exp_rank}, max_comm={max_comm:.2e}, max_tr={max_tr:.2e}")
    summary["cf_qnd"] = cf_qnd_res
    summary["cf_dfs"] = cf_dfs_res

    # =========================================================
    # 4. Type-1 CF BAE No-Go & Kerr Cavity Cutoffs N=12..24
    # =========================================================
    print("\n=== 4. Type-1 CF BAE No-Go & Kerr Cavity ===")
    # Check partial-trace identity Tr_K([Lcl, Lcl^+]) == ||Q_K||_F^2 [L_P, L_P^+]
    for dP, dK in [(2, 2), (2, 3), (3, 2)]:
        LP = rng.normal(size=(dP, dP)) + 1j * rng.normal(size=(dP, dP))
        QK = rng.normal(size=(dK, dK)) + 1j * rng.normal(size=(dK, dK))
        MK = rng.normal(size=(dK, dK)) + 1j * rng.normal(size=(dK, dK))
        Lcl = kron(LP, QK) + kron(np.eye(dP), MK)
        C_cl = comm(Lcl, Lcl.conj().T).reshape(dP, dK, dP, dK)
        ptrK = np.einsum("ikjk->ij", C_cl)
        expected = np.sum(np.abs(QK) ** 2) * comm(LP, LP.conj().T)
        assert np.linalg.norm(ptrK - expected) < 1e-11
    print("PASS 4a: Partial-trace identity Tr_K([Lcl, Lcl^+]) == ||Q_K||_F^2 [L_P, L_P^+] within tolerance.")

    # Quick optimization check for Type-1 CF with S_K = I on qubit (L=sm, H=sx/2)
    def opt_type1_bae(HP, LP, dK, use_S22=False, seed=0):
        rl = np.random.default_rng(seed)
        dP = HP.shape[0]
        IP, IK = np.eye(dP), np.eye(dK)

        def unpack(x):
            idx = 0
            def gm():
                nonlocal idx
                m = x[idx:idx + dK * dK].reshape(dK, dK) + 1j * x[idx + dK * dK:idx + 2 * dK * dK].reshape(dK, dK)
                idx += 2 * dK * dK
                return m
            LK1, LK2 = gm(), gm()
            HKm = gm(); HK = 0.5 * (HKm + HKm.conj().T)
            theta = x[idx]; idx += 1
            UK = expm(0.5 * ((u := gm()) - u.conj().T)) if use_S22 else IK
            return LK1, LK2, HK, theta, UK

        def obj(x):
            LK1, LK2, HK, theta, UK = unpack(x)
            Lp, Lk1, Lk2, Uk = kron(LP, IK), kron(IP, LK1), kron(IP, LK2), kron(IP, UK)
            Ltot = Uk @ (Lp + Lk1) + Lk2
            Hcl = (kron(HP, IK) + kron(IP, HK)
                   + im_hermitian(Lp.conj().T @ Lk1 + Lk2.conj().T @ Uk @ (Lp + Lk1)))
            Lr = np.exp(-1j * theta) * Ltot
            La, Lb = Lr + Lr.conj().T, -1j * (Lr - Lr.conj().T)
            trp = sum(La[i * dK:(i + 1) * dK, i * dK:(i + 1) * dK] for i in range(dP)) / dP
            vis = np.linalg.norm(La - kron(IP, trp))
            if vis < 1e-3:
                return 1e3 + (1e-3 - vis) * 1e6
            t1 = comm(La, comm(La, Lb))
            t2 = comm(La, drift_heis(Hcl, [Ltot], La))
            return float((np.sum(np.abs(t1) ** 2) + np.sum(np.abs(t2) ** 2)) / (vis**2 + 1e-12))

        n = (4 if use_S22 else 3) * 2 * dK * dK + 1
        best = np.inf
        for _ in range(3):
            res = minimize(obj, rl.normal(scale=0.5, size=n), method="BFGS", options={"maxiter": 200})
            best = min(best, float(res.fun))
        return best

    b_sm_I = opt_type1_bae(0.5 * sx, sm, 2, use_S22=False, seed=1)
    b_sm_U = opt_type1_bae(0.5 * sx, sm, 2, use_S22=True, seed=2)
    print(f"  Type-1 CF BAE opt (L=sm, H=sx/2, d_K=2): S22=I -> {b_sm_I:.4f}, S22=U -> {b_sm_U:.4f} (diagnostic only)")

    # Kerr cavity truncation convergence N = 12, 16, 20, 24
    chi, kap = 0.3, 1.0
    kerr_res = {}
    for N in [12, 16, 20, 24]:
        a = np.diag(np.sqrt(np.arange(1, N)), 1).astype(complex)
        ad = a.conj().T
        n_op = ad @ a
        Hk = 0.5 * chi * (n_op @ n_op)
        Lk = np.sqrt(kap) * a
        L1k, L2k = Lk + Lk.conj().T, -1j * (Lk - Lk.conj().T)
        sl = slice(0, N - 4)
        e12 = float(np.linalg.norm((comm(L1k, L2k) - 2j * kap * np.eye(N))[sl, sl]))
        e112 = float(np.linalg.norm(comm(L1k, comm(L1k, L2k))[sl, sl]))
        ana = chi * kap * (-a @ a - ad @ ad + 4 * n_op + np.eye(N))
        eH = float(np.linalg.norm((comm(L1k, comm(Hk, L1k)) - ana)[sl, sl]))
        nH_fixed = float(np.linalg.norm(comm(L1k, comm(Hk, L1k))[:8, :8]))
        assert e12 < 1e-12 and e112 < 1e-12 and eH < 1e-11
        kerr_res[f"N={N}"] = {"err_L1L2": e12, "err_L1L1L2": e112, "err_ana_L1HL1": eH, "norm_L1HL1_first8": nH_fixed}
        print(f"  Kerr N={N}: err_12={e12:.2e}, err_112={e112:.2e}, err_ana={eH:.2e}, ||[L1,[H,L1]]||_0:8={nH_fixed:.6f}")
    # Compare the first 8 levels at the two endpoint cutoffs
    assert abs(kerr_res["N=12"]["norm_L1HL1_first8"] - kerr_res["N=24"]["norm_L1HL1_first8"]) < 1e-12
    summary["type1_cf_bae"] = {"opt_sm_S22_I": b_sm_I, "opt_sm_S22_U": b_sm_U}
    summary["kerr"] = kerr_res

    # =========================================================
    # 5. Type-2 CF & Jump Feedback Checks
    # =========================================================
    print("\n=== 5. Type-2 CF & Jump Feedback Checks ===")
    # Verify the series order G2 after a scalar scatterer after G1.
    # The first interaction contains the full bare Hamiltonian.
    def two_pass(H, L1, L2, S):
        zero = np.zeros_like(H)
        return cascade((I2, L2, zero), cascade((S * I2, zero, zero), (I2, L1, H)))

    _, Lcl_t2, Hcl_t2 = two_pass(0.5 * sx, sm, sp_op, 1)
    assert np.linalg.norm(Lcl_t2 - sx) < 1e-12 and np.linalg.norm(Hcl_t2 - 0.5 * sx) < 1e-12
    # Open-loop path from P1 to Q2 via the Q1 noise coefficient.
    first = -0.5j * comm(-1j * (sm - sm.conj().T), sp_op + sp_op.conj().T)
    path = 0.5j * comm(sm + sm.conj().T, first)
    assert np.linalg.norm(path - sy) < 1e-12
    # Second plant in Theorem 5. Compare S=+1 and S=-1 for H=sy.
    _, Lcl_t2b, Hcl_t2b = two_pass(sy, sz, sx, 1)
    _, Lminus, Hminus = two_pass(sy, sz, sx, -1)
    assert np.linalg.norm(Lcl_t2b - (sx + sz)) < 1e-12
    assert np.linalg.norm(Hcl_t2b) < 1e-12
    assert np.linalg.norm(Lminus - (sx - sz)) < 1e-12
    assert np.linalg.norm(Hminus - 2 * sy) < 1e-12
    assert np.linalg.norm(comm(Hminus, Lminus)) > 0
    summary["type2_cf_series"] = {
        "open_path_norm": float(np.linalg.norm(path)),
        "H_norm_plus": float(np.linalg.norm(Hcl_t2b)),
        "H_norm_minus": float(np.linalg.norm(Hminus)),
    }
    print("PASS 5a: G2 after S after G1, both phases checked on the second example.")

    # Type-2 CF BAE obstruction: L1=sm, L2=2 sm, d_K=2, S=e^{i phi} I_K
    min_t2_norm = np.inf
    for _ in range(200):
        phi = rng.uniform(0, 2 * np.pi)
        LK = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        Lcl_o = (2.0 + np.exp(1j * phi)) * kron(sm, I2) + kron(I2, LK)
        min_t2_norm = min(min_t2_norm, float(np.linalg.norm(comm(Lcl_o, Lcl_o.conj().T))))
    assert min_t2_norm >= 2.0 - 1e-9  # Cauchy-Schwarz lower bound = sqrt(d_K)*1*sqrt(2) = 2.0
    print(f"PASS 5a: Type-2 CF constructions verified; obstruction (L1=sm, L2=2 sm) min ||[Lcl,Lcl^+]||_F = {min_t2_norm:.4f} >= 2.0")

    # Jump feedback SLH = (V, V L, H)
    def jump_norms(O, V, L):
        """Norms of the dissipator and the three field coefficients, excluding i[H,O]."""
        dAp = V.conj().T @ O @ V @ L - L @ O
        dA = L.conj().T @ V.conj().T @ O @ V - O @ L.conj().T
        dLam = V.conj().T @ O @ V - O
        Dcl = L.conj().T @ V.conj().T @ O @ V @ L - 0.5 * (L.conj().T @ L @ O + O @ L.conj().T @ L)
        return tuple(float(np.linalg.norm(x)) for x in (Dcl, dA, dAp, dLam))

    j_qnd = jump_norms(sz, -1j * sx, sm)
    assert j_qnd[0] == 0 and j_qnd[1] == 0 and j_qnd[2] == 0 and j_qnd[3] > 2.0
    j_dfs = max(max(jump_norms(p, sx, sx)[:3]) for p in [sx, sy, sz])
    assert j_dfs == 0
    P0, P1 = np.diag([1.0, 0.0]), np.diag([0.0, 1.0])
    H_j2, L_j2, V_j2 = kron(P0, sz), kron(sm, I2), kron(sx, I2)
    j2_open = noise_algebra_info(H_j2, [L_j2])
    j2_max = max(max(jump_norms(kron(P1, p), V_j2, L_j2)[:3]) for p in [sx, sy, sz])
    assert not j2_open["non_abelian"] and j2_max == 0
    assert np.allclose(sm.conj().T @ sm, P0)
    assert np.linalg.norm((V_j2 @ L_j2) @ kron(P1, I2)) == 0
    assert max(np.linalg.norm(comm(H_j2, kron(P1, p))) for p in [sx, sy, sz]) == 0
    summary["jump_checks"] = {"qnd_gauge_norm": j_qnd[3], "vac_1q": j_dfs, "vac_2q": j2_max}
    print(f"PASS 5b: Vacuum jump feedback QND (dLam={j_qnd[3]:.4f}), 1Q vac-DFS (err={j_dfs}), 2Q vac-DFS r=2 (err={j2_max}).")
    summary["type2_cf_obstruction_min_norm"] = min_t2_norm
    summary["jump_2q_open"] = j2_open

    # =========================================================
    # 6. Discrete-time SME Trajectory & Finite-Bandwidth Check
    # =========================================================
    print("\n=== 6. Discrete-Time SME & Finite-Bandwidth Check (Qubit WM, H_c=0) ===")
    wx, wy, Delta, gam = 0.3, 0.4, 0.5, 1.0
    H_q = (wx * sx + wy * sy + Delta * sz) / 2
    L_q = np.sqrt(gam) * sm
    th_q = np.arctan2(-wy, wx)
    M_q = np.exp(-1j * th_q) * L_q
    MH_q = 0.5 * (M_q + M_q.conj().T)
    MA_q = (M_q - M_q.conj().T) / (2j)
    sig_th = np.cos(th_q) * sx - np.sin(th_q) * sy
    F_q = MA_q - (Delta / np.sqrt(gam)) * sig_th
    Lcl_q = M_q - 1j * F_q
    Hcl_q = H_q + 0.5 * (F_q @ M_q + M_q.conj().T @ F_q)
    rho0 = np.array([[0.7, 0.3 - 0.2j], [0.3 + 0.2j, 0.3]], dtype=complex)

    def sim_sme(tau, eps=2.0, T=1.0, dt=1e-4, seed=42):
        rs = np.random.default_rng(seed)
        steps = int(round(T / dt))
        dWs = rs.normal(scale=np.sqrt(dt), size=steps)

        def run(e):
            rho = rho0.copy()
            xK = 0.0
            Y = 0.0
            svs = []
            for s in range(steps):
                t = s * dt
                hp = e * MH_q if (0.1 <= t < 0.3) else np.zeros((2, 2))
                dY = float(np.real(np.trace((M_q + M_q.conj().T) @ rho))) * dt + dWs[s]
                if tau < 0:
                    UH = expm(-1j * (H_q + hp) * dt)
                    rh = UH @ rho @ UH.conj().T
                    Km = np.eye(2) - 0.5 * M_q.conj().T @ M_q * dt + dY * M_q + 0.5 * (M_q @ M_q) * (dY * dY - dt)
                    r1 = Km @ rh @ Km.conj().T
                    rho = r1 / np.trace(r1)
                elif tau == 0.0:
                    UH = expm(-1j * (H_q + hp) * dt)
                    rh = UH @ rho @ UH.conj().T
                    Km = np.eye(2) - 0.5 * M_q.conj().T @ M_q * dt + dY * M_q + 0.5 * (M_q @ M_q) * (dY * dY - dt)
                    r1 = Km @ rh @ Km.conj().T
                    r1 /= np.trace(r1)
                    Ufb = expm(-1j * F_q * dY)
                    rho = Ufb @ r1 @ Ufb.conj().T
                else:
                    UH = expm(-1j * (H_q + hp + F_q * xK) * dt)
                    rh = UH @ rho @ UH.conj().T
                    Km = np.eye(2) - 0.5 * M_q.conj().T @ M_q * dt + dY * M_q + 0.5 * (M_q @ M_q) * (dY * dY - dt)
                    r1 = Km @ rh @ Km.conj().T
                    rho = r1 / np.trace(r1)
                    xK = (1.0 - dt / tau) * xK + dY / tau
                Y += dY
                if s % max(1, steps // 100) == 0:
                    svs.append(float(np.real(np.trace(sig_th @ rho))))
            return Y, np.array(svs)

        y0, s0 = run(0.0)
        y1, s1 = run(eps)
        return float(abs(y1 - y0)), float(np.max(np.abs(s1 - s0)))

    bw_table = []
    for label, tau, dt_s in [
        ("open_loop", -1.0, 1e-4),
        ("tau=0.000", 0.0, 5e-5),
        ("tau=0.002", 0.002, 5e-5),
        ("tau=0.005", 0.005, 5e-5),
        ("tau=0.010", 0.010, 1e-4),
        ("tau=0.020", 0.020, 1e-4),
        ("tau=0.050", 0.050, 1e-4),
        ("tau=0.100", 0.100, 1e-4),
    ]:
        dy, dsv = sim_sme(tau, eps=2.0, T=1.0, dt=dt_s, seed=42)
        bw_table.append({"case": label, "tau": tau, "dt": dt_s, "dY": dy, "max_dSig": dsv})
        print(f"  {label:10s} (dt={dt_s:.0e}): |Delta Y_th|={dy:.3e}, sampled max|Delta <sig_th>|={dsv:.3e}")

    dt_conv = []
    for dt_s in [1e-3, 2e-4, 5e-5, 1e-5]:
        dy, dsv = sim_sme(0.0, eps=2.0, T=0.5, dt=dt_s, seed=7)
        dt_conv.append({"dt": dt_s, "dY": dy, "max_dSig": dsv})
        print(f"  tau=0 step check dt={dt_s:.0e}: |Delta Y_th|={dy:.3e}, sampled max|Delta <sig_th>|={dsv:.3e}")

    # RK4 ME comparison
    r0a, r0b, rfa, rfb = rho0.copy(), rho0.copy(), rho0.copy(), rho0.copy()
    me_ol = me_fb = 0.0
    for s in range(1000):
        hp = 2.0 * MH_q if (100 <= s < 300) else np.zeros((2, 2))
        r0a = me_step_rk4(r0a, H_q, [M_q], 1e-3)
        r0b = me_step_rk4(r0b, H_q + hp, [M_q], 1e-3)
        rfa = me_step_rk4(rfa, Hcl_q, [Lcl_q], 1e-3)
        rfb = me_step_rk4(rfb, Hcl_q + hp, [Lcl_q], 1e-3)
        me_ol = max(me_ol, float(abs(np.real(np.trace(sig_th @ (r0b - r0a))))))
        me_fb = max(me_fb, float(abs(np.real(np.trace(sig_th @ (rfb - rfa))))))
    assert me_fb < 1e-13 and me_ol > 1e-3
    print(f"  RK4 ME max|Delta <sig_th>|: open-loop={me_ol:.6e}, WM(tau=0,no H_c)={me_fb:.6e}")
    summary["sme_bandwidth"] = bw_table
    summary["sme_tau0_dt_conv"] = dt_conv
    summary["me_pulse_check"] = {"open_loop": me_ol, "wm_tau0_noHc": me_fb}

    # =========================================================
    # 7. Type-2 MF Example Check & Exact S_12 != 0 Feedback Reduction
    # =========================================================
    print("\n=== 7. Type-2 MF Cancellation Check & S_12 != 0 Feedback Reduction ===")
    paulis = [sx, sy, sz]
    def vec(O):
        return np.array([0.5 * np.real(np.trace(O @ p)) for p in paulis])
    A0_t = np.zeros(3); A_t = np.zeros((3, 3))
    for j, pj in enumerate(paulis):
        dO = drift_heis(sz, [2 * sp_op, sx], pj)
        A0_t[j] = 0.5 * np.real(np.trace(dO))
        A_t[j, :] = vec(dO)
    def Bmats(L):
        La, Lb = L + L.conj().T, -1j * (L - L.conj().T)
        B1 = np.array([vec(-0.5j * comm(Lb, pj)) for pj in paulis])
        B2 = np.array([vec(0.5j * comm(La, pj)) for pj in paulis])
        return B1, B2, vec(La), vec(Lb)
    B11, B12, C11, C12 = Bmats(2 * sp_op)
    B21, B22, C21, C22 = Bmats(sx)
    C21 = C21.reshape(1, 3)
    # Check: C21 B12 == 0, C21 B11 B12 != 0, C21 A B12 != 0, C21 B11 A0 != 0
    assert np.linalg.norm(C21 @ B12) < 1e-12
    assert np.linalg.norm(C21 @ B11 @ B12) > 1.0
    assert np.linalg.norm(C21 @ A_t @ B12) > 1.0
    assert abs(float((C21 @ B11 @ A0_t)[0])) > 1.0
    print(f"PASS 7a: Type-2 MF (L1=2 sp, L2=sx, H=sz): ||C21 B12||=0, ||C21 B11 B12||={np.linalg.norm(C21@B11@B12):.1f}, ||C21 A B12||={np.linalg.norm(C21@A_t@B12):.1f}, |C21 B11 A0|={abs(float((C21@B11@A0_t)[0])):.1f}")

    row_check = {
        "C_B12": (C21 @ B12).ravel().tolist(),
        "C_A_B12": (C21 @ A_t @ B12).ravel().tolist(),
        "C_B11": (C21 @ B11).ravel().tolist(),
        "C_B11_B12": (C21 @ B11 @ B12).ravel().tolist(),
        "C_B11_A0": float((C21 @ B11 @ A0_t)[0]),
    }
    assert np.allclose(C21 @ (A_t @ B12 + 2 * B11), 0)
    summary["type2_mf_rows"] = row_check

    # Verify Gough-James feedback reduction for Type-1 CF with S_12 != 0 (direct linear elimination)
    # Plant (I, LP, HP), Controller ([[S11, S12], [S21, S22]], [LK1, LK2], HK), d_P=2, d_K=2
    # Connection: W1_out -> W_P, W_P_out -> W2
    def rand_u(n):
        q, r = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
        return q @ np.diag(np.exp(-1j * np.angle(np.diag(r))))
    dP, dK = 2, 2
    SK = rand_u(2 * dK)
    S11, S12 = SK[:dK, :dK], SK[:dK, dK:]
    S21, S22 = SK[dK:, :dK], SK[dK:, dK:]
    # Ensure well-posed (I - S12) invertible
    inv_term = np.linalg.inv(np.eye(dK) - S12)
    S_red = S21 + S22 @ inv_term @ S11
    assert np.linalg.norm(S_red.conj().T @ S_red - np.eye(dK)) < 1e-12
    # Also check Q_K = S22 (I - S12)^{-1} preserves partial-trace identity for non-normal LP
    QK = S22 @ inv_term
    LP_r = sm; MK_r = rng.normal(size=(dK, dK)) + 1j * rng.normal(size=(dK, dK))
    L_red = kron(LP_r, QK) + kron(np.eye(dP), MK_r)
    ptr = np.einsum("ikjk->ij", comm(L_red, L_red.conj().T).reshape(dP, dK, dP, dK))
    assert np.linalg.norm(ptr - np.sum(np.abs(QK) ** 2) * comm(LP_r, LP_r.conj().T)) < 1e-11
    # Check Hilbert-Schmidt orthogonality of [HP, LP] to LP^2 when LP = LP^+ (d=3)
    HP3 = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); HP3 = 0.5 * (HP3 + HP3.conj().T)
    LP3 = np.diag([1.0, 2.0, -3.0]).astype(complex)
    assert abs(np.trace(comm(HP3, LP3).conj().T @ (LP3 @ LP3))) < 1e-12
    # Check the reduced (0,0) model-matrix entry, including the Hamiltonian sign.
    # First pass the controller output 1 through P, then feed that port into input 2.
    # All quantities in the following block act on the joint plant-controller space.
    def sysop():
        return rng.normal(size=(dK, dK)) + 1j * rng.normal(size=(dK, dK))

    J1 = kron(np.eye(dP), sysop())
    J2 = kron(np.eye(dP), sysop())
    Lp = kron(LP_r, np.eye(dK))
    Hseed = sysop()
    base_H = kron(sx, np.eye(dK)) + kron(np.eye(dP), (Hseed + Hseed.conj().T) / 2)
    A1 = Lp + J1
    A2 = J2
    Hstep = base_H + im_hermitian(Lp.conj().T @ J1)
    S12big = kron(np.eye(dP), S12)
    S22big = kron(np.eye(dP), S22)
    invbig = kron(np.eye(dP), inv_term)
    V00 = -1j * Hstep - 0.5 * (A1.conj().T @ A1 + A2.conj().T @ A2)
    V02 = -(A1.conj().T @ S12big + A2.conj().T @ S22big)
    reduced_00 = V00 + V02 @ invbig @ A1
    closed_L = A2 + S22big @ invbig @ A1
    closed_H = Hstep + im_hermitian(
        (A1.conj().T @ S12big + A2.conj().T @ S22big) @ invbig @ A1)
    err_H = np.linalg.norm(reduced_00 + 1j * closed_H + 0.5 * closed_L.conj().T @ closed_L)
    assert err_H < 1e-10
    summary["type1_reduction"] = {
        "S_unitarity_error": float(np.linalg.norm(S_red.conj().T @ S_red - np.eye(dK))),
        "model_matrix_00_error": float(err_H),
    }
    print("PASS 7b: S_12 != 0 feedback-reduced S_red unitary, partial trace and Tr([H,L]^+ L^2)=0 within tolerance.")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_summary.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, allow_nan=False)
        f.write("\n")
    print("\nALL CHECKS PASSED. Summary saved to results_summary.json")


if __name__ == "__main__":
    main()
