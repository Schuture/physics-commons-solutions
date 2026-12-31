"""Independent Fock-space verification of every algebraic formula in qpalg.py and models.py.

Tests on M=6 (full 2^6=64 Fock space) with random complex (U, V, h, v, t1, t2, l1, l2)
AND odd-A blocked / empty / full Bogoliubov vacua AND complex rotation angles.
"""
from __future__ import annotations

import sys
import numpy as np
from scipy.linalg import expm
from scipy.sparse import csc_matrix, eye as speye
from scipy.sparse.linalg import expm_multiply

from models import make_model, shells_m12
from fock_exact import FockBasis, fock_bogoliubov_vacuum, fock_build_qp_ops
from qpalg import (
    normal_order_1b, normal_order_2b, bccsd_residuals, bivariational_expectation,
    bogoliubov_overlap_pfaffian, bogoliubov_rotation_disentangle, apply_D_to_T,
    generator_G02_Z, disentangled_ode_rhs, integrate_disentangled_ode,
    asym2, asym4,
)


def random_bogoliubov(M: int, rng: np.random.Generator):
    """Generate a random unitary Bogoliubov transformation (U, V)."""
    X = rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M))
    Y = rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M))
    A_k = X - X.conj().T
    B_k = Y - Y.T
    K = np.block([[A_k, B_k], [B_k.conj(), A_k.conj()]])
    W = expm(0.4 * K)
    U = W[:M, :M]
    V = W[M:, :M]
    W_std = np.block([[U.conj().T, V.conj().T], [V.T, U.T]])
    assert np.allclose(W_std @ W_std.conj().T, np.eye(2 * M), atol=1e-13)
    return U, V


def random_skew2(M: int, rng: np.random.Generator, scale: float = 0.2) -> np.ndarray:
    A = rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M))
    return scale * (A - A.T)


def random_skew4(M: int, rng: np.random.Generator, scale: float = 0.05) -> np.ndarray:
    A = rng.normal(size=(M, M, M, M)) + 1j * rng.normal(size=(M, M, M, M))
    return scale * asym4(A) / 24.0


def build_qp_matrix(op, bds, betas):
    M = op.M
    dim = bds[0].shape[0]
    mat = op.h00 * speye(dim, format="csc", dtype=np.complex128)
    for a in range(M):
        for b in range(M):
            if abs(op.h11[a, b]) > 1e-15:
                mat = mat + op.h11[a, b] * (bds[a] @ betas[b])
            if abs(op.h20[a, b]) > 1e-15:
                mat = mat + 0.5 * op.h20[a, b] * (bds[a] @ bds[b])
            if abs(op.h02[a, b]) > 1e-15:
                mat = mat + 0.5 * op.h02[a, b] * (betas[b] @ betas[a])
    if not op.is_one_body:
        for a in range(M):
            for b in range(M):
                for c in range(M):
                    for d in range(M):
                        if abs(op.h40[a, b, c, d]) > 1e-15:
                            mat = mat + (1.0 / 24.0) * op.h40[a, b, c, d] * (bds[a] @ bds[b] @ bds[c] @ bds[d])
                        if abs(op.h31[a, b, c, d]) > 1e-15:
                            mat = mat + (1.0 / 6.0) * op.h31[a, b, c, d] * (bds[a] @ bds[b] @ bds[c] @ betas[d])
                        if abs(op.h22[a, b, c, d]) > 1e-15:
                            mat = mat + 0.25 * op.h22[a, b, c, d] * (bds[a] @ bds[b] @ betas[d] @ betas[c])
                        if abs(op.h13[a, b, c, d]) > 1e-15:
                            mat = mat + (1.0 / 6.0) * op.h13[a, b, c, d] * (bds[a] @ betas[d] @ betas[c] @ betas[b])
                        if abs(op.h04[a, b, c, d]) > 1e-15:
                            mat = mat + (1.0 / 24.0) * op.h04[a, b, c, d] * (betas[d] @ betas[c] @ betas[b] @ betas[a])
    return mat


def build_T_matrix(t1, t2, bds):
    M = t1.shape[0]
    dim = bds[0].shape[0]
    T = csc_matrix((dim, dim), dtype=np.complex128)
    for a in range(M):
        for b in range(M):
            if abs(t1[a, b]) > 1e-15:
                T = T + 0.5 * t1[a, b] * (bds[a] @ bds[b])
    if t2 is not None:
        for a in range(M):
            for b in range(M):
                for c in range(M):
                    for d in range(M):
                        if abs(t2[a, b, c, d]) > 1e-15:
                            T = T + (1.0 / 24.0) * t2[a, b, c, d] * (bds[a] @ bds[b] @ bds[c] @ bds[d])
    return T


def build_L_matrix(l1, l2, betas):
    M = l1.shape[0]
    dim = betas[0].shape[0]
    L = csc_matrix((dim, dim), dtype=np.complex128)
    for a in range(M):
        for b in range(M):
            if abs(l1[a, b]) > 1e-15:
                L = L + 0.5 * l1[a, b] * (betas[b] @ betas[a])
    if l2 is not None:
        for a in range(M):
            for b in range(M):
                for c in range(M):
                    for d in range(M):
                        if abs(l2[a, b, c, d]) > 1e-15:
                            L = L + (1.0 / 24.0) * l2[a, b, c, d] * (betas[d] @ betas[c] @ betas[b] @ betas[a])
    return L


def main():
    rng = np.random.default_rng(12345)

    # 1. Verify M=12 model time-reversal & symmetries
    m = make_model(shells_m12(), G=0.5, chi2=0.10, chi3=0.04)
    UT = m.UT
    for name, O, sgn in [
        ("Q10", m.Q1[0], +1), ("Q20", m.Q2[0], +1), ("Q30", m.Q3[0], +1),
        ("S0", m.S_vec[0], +1), ("V_PT", m.V_PT, -1), ("h", m.h, +1),
    ]:
        err = np.max(np.abs(UT @ O.conj() @ UT.conj().T - sgn * O))
        print(f"[model] T-{'even' if sgn>0 else 'odd '} {name:5s}: {err:.2e}")
        assert err < 1e-14
    # Also verify pairing force is J-invariant!
    def comm_v_1b(v, A):
        return (np.einsum("pa,aqrs->pqrs", A, v) + np.einsum("qa,pars->pqrs", A, v)
                - np.einsum("ar,pqas->pqrs", A, v) - np.einsum("as,pqra->pqrs", A, v))
    for name, A in [("Jx", m.Jx), ("Jy", m.Jy), ("Jz", m.Jz)]:
        err = np.max(np.abs(comm_v_1b(m.v, A)))
        print(f"[model] 2b inv {name}: {err:.2e}")
        assert err < 1e-14

    # 2. Verify qpalg on M=6 full Fock space!
    M = 6
    U, V = random_bogoliubov(M, rng)
    fb = FockBasis(M)
    betas, bds = fock_build_qp_ops(U, V)
    phi = fock_bogoliubov_vacuum(U, V)
    # Check beta_k |phi> = 0
    max_bk = max(np.linalg.norm(b @ phi) for b in betas)
    print(f"[fock]  max ||beta_k |Phi>|| = {max_bk:.2e}")
    assert max_bk < 1e-12

    # 2a. Normal ordering (1-body and 2-body) with random complex NON-Hermitian operators!
    o1 = rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M))
    O1_fock = fb.one_body_matrix(o1, sparse=True).tocsc()
    op1 = normal_order_1b(o1, U, V)
    O1_qp = build_qp_matrix(op1, bds, betas)
    err = np.max(np.abs((O1_fock - O1_qp).toarray()))
    print(f"[1b NO] max |O1_fock - O1_qp| = {err:.2e}")
    assert err < 1e-12

    h = rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M))
    v_raw = rng.normal(size=(M, M, M, M)) + 1j * rng.normal(size=(M, M, M, M))
    v = 0.25 * (v_raw - v_raw.transpose(1, 0, 2, 3) - v_raw.transpose(0, 1, 3, 2) + v_raw.transpose(1, 0, 3, 2))
    H_fock = fb.hamiltonian(h, v, sparse=True).tocsc()
    op2 = normal_order_2b(h, v, U, V)
    H_qp = build_qp_matrix(op2, bds, betas)
    err = np.max(np.abs((H_fock - H_qp).toarray()))
    print(f"[2b NO] max |H_fock - H_qp|   = {err:.2e}")
    assert err < 1e-12

    # 2b. Verify BCCSD residuals (r0, r1, r2) for random complex (h, v, t1, t2)!
    t1 = random_skew2(M, rng, scale=0.18)
    t2 = random_skew4(M, rng, scale=0.06)
    T_mat = build_T_matrix(t1, t2, bds).toarray()
    H_sim = expm(-T_mat) @ H_fock.toarray() @ expm(T_mat)
    # Test 1-body too!
    r0_1, r1_1, r2_1 = bccsd_residuals(op1, t1, t2)
    O1_sim = expm(-T_mat) @ O1_fock.toarray() @ expm(T_mat)
    v_sim_1 = O1_sim @ phi
    e0_1 = abs(np.vdot(phi, v_sim_1) - r0_1)
    e1_1 = max(abs(np.vdot(bds[a] @ bds[b] @ phi, v_sim_1) - r1_1[a, b]) for a in range(M) for b in range(M))
    e2_1 = max(abs(np.vdot(bds[a] @ bds[b] @ bds[c] @ bds[d] @ phi, v_sim_1) - r2_1[a, b, c, d])
               for a in range(M) for b in range(M) for c in range(M) for d in range(M))
    print(f"[BCCSD 1b] err r0={e0_1:.2e} r1={e1_1:.2e} r2={e2_1:.2e}")
    assert max(e0_1, e1_1, e2_1) < 1e-12

    r0, r1, r2 = bccsd_residuals(op2, t1, t2)
    v_sim = H_sim @ phi
    e0 = abs(np.vdot(phi, v_sim) - r0)
    e1 = max(abs(np.vdot(bds[a] @ bds[b] @ phi, v_sim) - r1[a, b]) for a in range(M) for b in range(M))
    e2 = max(abs(np.vdot(bds[a] @ bds[b] @ bds[c] @ bds[d] @ phi, v_sim) - r2[a, b, c, d])
               for a in range(M) for b in range(M) for c in range(M) for d in range(M))
    print(f"[BCCSD 2b] err r0={e0:.2e} r1={e1:.2e} r2={e2:.2e}")
    assert max(e0, e1, e2) < 1e-12

    # 2c. Verify bivariational_expectation with random complex l1, l2, t_ket, delta_t!
    l1 = random_skew2(M, rng, scale=0.15)
    l2 = random_skew4(M, rng, scale=0.05)
    tk1 = random_skew2(M, rng, scale=0.15)
    tk2 = random_skew4(M, rng, scale=0.05)
    dt1, dt2 = tk1 - t1, tk2 - t2
    L_mat = build_L_matrix(l1, l2, betas).toarray()
    bra_L = (np.eye(1 << M) + L_mat).conj().T @ phi  # <phi|(1+L) as ket for vdot
    ket_R = expm(-T_mat) @ H_fock.toarray() @ expm(build_T_matrix(tk1, tk2, bds).toarray()) @ phi
    exact_bi = np.vdot(bra_L, ket_R)
    alg_bi = bivariational_expectation(op2, (tk1, tk2), (l1, l2), (dt1, dt2))
    print(f"[bivar 2b] err = {abs(exact_bi - alg_bi):.2e}")
    assert abs(exact_bi - alg_bi) < 1e-12

    # 2d. Verify Robledo Pfaffian overlap on: (i) random even HFB, (ii) odd-A blocked HFB,
    #     (iii) empty+full+paired mixed state, AND (iv) COMPLEX rotation angle!
    G_gen = rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M))
    r_mat = expm(0.35 * G_gen)
    R_fock = expm(fb.one_body_matrix(0.35 * G_gen, sparse=False))
    cases = [("random_even", U, V, phi)]
    # Odd-A blocked: swap column 0 of (U, V) -> (V^*, U^*)
    Ub, Vb = U.copy(), V.copy()
    Ub[:, 0], Vb[:, 0] = V[:, 0].conj(), U[:, 0].conj()
    phib = bds[0] @ phi
    phib /= np.linalg.norm(phib)
    cases.append(("random_odd_blocked", Ub, Vb, phib))
    # Mixed empty/full/paired BCS state: mode 0 empty (u=1,v=0), mode 1 full (u=0,v=1), (2,3) & (4,5) paired
    Um = np.eye(M, dtype=np.complex128)
    Vm = np.zeros((M, M), dtype=np.complex128)
    Um[1, 1] = 0.0; Vm[1, 1] = 1.0
    for (p, q, th) in [(2, 3, 0.7), (4, 5, 1.1)]:
        cu, cv = np.cos(th), np.sin(th)
        Um[p, p] = cu; Um[q, q] = cu
        Vm[p, q] = cv; Vm[q, p] = -cv
    # Rotate by random unitary to make it non-diagonal
    Q0 = expm(0.3 * (rng.normal(size=(M, M)) - rng.normal(size=(M, M))))
    Q0 = np.linalg.qr(rng.normal(size=(M, M)) + 1j * rng.normal(size=(M, M)))[0]
    Um, Vm = Q0 @ Um, Q0.conj() @ Vm
    phim = fock_bogoliubov_vacuum(Um, Vm)
    cases.append(("mixed_emp_full_pair", Um, Vm, phim))

    for cname, Uc, Vc, phic in cases:
        ov_exact = np.vdot(phic, R_fock @ phic)
        ov_pf = bogoliubov_overlap_pfaffian(Uc, Vc, r_mat)
        print(f"[Pfaffian {cname:20s}] exact={ov_exact:.6f}, pf={ov_pf:.6f}, err={abs(ov_exact - ov_pf):.2e}")
        assert abs(ov_exact - ov_pf) < 1e-11

    # 2e. Verify Balian-Brezin disentanglement R = e^X e^Y e^Z AND complex ODE against EXACT Fock action!
    dis = bogoliubov_rotation_disentangle(U, V, r_mat)
    G_qp = normal_order_1b(G_gen, U, V)
    # Check exact Fock identity: e^Z e^T |Phi> == e^{W0 + W1 + W2 + ...} |Phi>
    s_eval = np.array([0.0, 0.15, 0.35], dtype=np.complex128)
    Z_arr, W0_arr, W1_arr, W2_arr, _ = integrate_disentangled_ode(
        U, V, G_qp, np.zeros((M, M)), 0.0, t1, t2, s_eval, n_substeps=128
    )
    # Verify Z_arr[-1] matches dis["Z02"]!
    err_Z = np.max(np.abs(Z_arr[-1] - dis["Z02"]))
    print(f"[Riccati Z] err = {err_Z:.2e}")
    assert err_Z < 1e-10

    # Verify exact R e^T |Phi> == e^{Y0} e^X e^Y e^Z e^T |Phi> using exact W<=3 (for M=6, W<=3 IS 100% EXACT!)
    W3_zero = np.zeros((M, M, M, M, M, M), dtype=np.complex128)
    Z_a3, W0_a3, W1_a3, W2_a3, W3_a3 = integrate_disentangled_ode(
        U, V, G_qp, np.zeros((M, M)), 0.0, t1, t2, s_eval, W3_init=W3_zero, n_substeps=64
    )
    # Build e^{W0 + W1 + W2 + W3} |Phi> in Fock space
    W_tot = W0_a3[-1] * np.eye(1 << M) + build_T_matrix(W1_a3[-1], W2_a3[-1], bds).toarray()
    # Add W3
    W3_f = W3_a3[-1]
    from itertools import combinations
    for comb in combinations(range(M), 6):
        val = W3_f[comb]
        if abs(val) > 1e-15:
            # 6! perms sum to 720 -> coeff 1.0 for strictly increasing comb!
            op6 = bds[comb[0]] @ bds[comb[1]] @ bds[comb[2]] @ bds[comb[3]] @ bds[comb[4]] @ bds[comb[5]]
            W_tot = W_tot + val * op6.toarray()
    # Exact R e^T |Phi>
    psi_exact = R_fock @ (expm(T_mat) @ phi)
    # Check Z-only: e^Z e^T |Phi>
    Z_fock = np.zeros((1 << M, 1 << M), dtype=np.complex128)
    for a in range(M):
        for b in range(M):
            if abs(Z_a3[-1, a, b]) > 1e-15:
                Z_fock += 0.5 * Z_a3[-1, a, b] * (betas[a] @ betas[b]).toarray()
    psi_Z_exact = expm(Z_fock) @ (expm(T_mat) @ phi)
    psi_Z_ode = expm(W_tot) @ phi
    err_W = np.linalg.norm(psi_Z_exact - psi_Z_ode)
    print(f"[ODE W<=3 exact M=6] ||e^Z e^T |Phi> - e^W |Phi>|| = {err_W:.2e}")
    assert err_W < 1e-8

    # Check full R e^T |Phi> == e^{Y0 + W0} e^{T_hat} |Phi> with T_hat = X + D(T_W)!
    t1_hat, t2_hat = apply_D_to_T(dis["D_mat"], W1_a3[-1], W2_a3[-1])
    t1_hat = t1_hat + dis["X20"]
    # Also D on W3
    D = dis["D_mat"]
    W3_hat = np.einsum("pa,abcdef->pbcdef", D, W3_a3[-1], optimize=True)
    W3_hat = np.einsum("qb,pbcdef->pqcdef", D, W3_hat, optimize=True)
    W3_hat = np.einsum("rc,pqcdef->pqrdef", D, W3_hat, optimize=True)
    W3_hat = np.einsum("sd,pqrdef->pqrsef", D, W3_hat, optimize=True)
    W3_hat = np.einsum("te,pqrsef->pqrstf", D, W3_hat, optimize=True)
    W3_hat = np.einsum("uf,pqrstf->pqrstu", D, W3_hat, optimize=True)
    That_fock = build_T_matrix(t1_hat, t2_hat, bds).toarray()
    for comb in combinations(range(M), 6):
        val = W3_hat[comb]
        if abs(val) > 1e-15:
            op6 = bds[comb[0]] @ bds[comb[1]] @ bds[comb[2]] @ bds[comb[3]] @ bds[comb[4]] @ bds[comb[5]]
            That_fock = That_fock + val * op6.toarray()
    psi_hat = dis["overlap"] * np.exp(W0_a3[-1]) * (expm(That_fock) @ phi)
    err_R = np.linalg.norm(psi_exact - psi_hat)
    print(f"[Full R=e^Xe^Ye^Z]   ||R e^T |Phi> - n e^{{W0}} e^{{T_hat}} |Phi>|| = {err_R:.2e}")
    assert err_R < 1e-8

    # Check exact bivariational kernel: <Phi|(1+L) e^{-T} R H e^T |Phi> == n e^{W0} bivar(H_g, T_hat, L, T_hat - T)
    # where H_g = R H R^{-1}!
    H_g_fock = R_fock @ H_fock.toarray() @ np.linalg.inv(R_fock)
    # Compute H_g using 1b matrix transformation r_mat
    r_inv = np.linalg.inv(r_mat)
    h_g = r_mat @ h @ r_inv
    v_g = np.einsum("pa,qb,abcd,cr,ds->pqrs", r_mat, r_mat, v, r_inv, r_inv, optimize=True)
    op_g = normal_order_2b(h_g, v_g, U, V)
    err_Hg = np.max(np.abs(H_g_fock - build_qp_matrix(op_g, bds, betas).toarray()))
    print(f"[H_g = R H R^-1]     max err = {err_Hg:.2e}")
    assert err_Hg < 1e-11
    lhs_RH = R_fock @ H_fock.toarray() @ expm(T_mat) @ phi
    rhs_RH = dis["overlap"] * np.exp(W0_a3[-1]) * (H_g_fock @ expm(That_fock) @ phi)
    err_RH = np.linalg.norm(lhs_RH - rhs_RH)
    print(f"[R H e^T = Hg R e^T] err = {err_RH:.2e}")
    assert err_RH < 1e-8

    # 8. Cross-check polynomial-scaling PHFB kernel engine vs exact_w_doublet_m1 on odd-A K=1/2!
    #    Use explicit q1_target=-0.50 (intentional parity-mixing dipole constraint) so both
    #    positive- and negative-parity norms are large (~0.25) and every constraint is solved cleanly.
    from hfb import solve_hfb, solve_hfb_direct
    from pbcc_kernels import compute_fast_kernels_m1, extract_doublet_from_kernels, exact_w_doublet_m1
    eps_deg = {(0, 0, 1): 0.0, (0, 1, 1): 0.05, (0, 1, 3): 1.0, (0, 2, 3): 1.05}
    m5 = make_model(shells_m12(), eps_shells=eps_deg, G=0.25, chi2=0.15, chi3=0.25, normal_ordered_only=True)
    hf5 = solve_hfb(m5, N_target=5.0, q3_target=2.0, q1_target=-0.50, seed_q3=1.2, seed_q2=0.3,
                    seed_q1=-0.2, seed_delta=0.4, block_two_m=1, pairing=True, tol=1e-10, mix=0.25, max_iter=500)
    assert hf5.converged and hf5.constraint_err < 1e-8 and abs(hf5.Q10 - (-0.50)) < 1e-8 and abs(hf5.Q30 - 2.0) < 1e-8
    k5 = compute_fast_kernels_m1(m5, hf5.U, hf5.V, None, n_phi=8, n_beta=16, zero_T=True, two_K=1)
    d5_k = extract_doublet_from_kernels(k5, 5, 1, 1, ul=0)
    d5_e = exact_w_doublet_m1(m5, hf5.U, hf5.V, None, 5, 1, 1, n_beta=16)["L0"]
    err_j2 = max(abs(d5_k["plus"]["J2_avg"] - 0.75), abs(d5_k["minus"]["J2_avg"] - 0.75))
    err_phfb = max(
        abs(d5_k["plus"]["norm"] - d5_e["norm_p"]),
        abs(d5_k["minus"]["norm"] - d5_e["norm_m"]),
        abs(d5_k["plus"]["E"] - d5_e["E_p"]),
        abs(d5_k["minus"]["E"] - d5_e["E_m"]),
        abs(abs(d5_k["Sz_pm"]) - abs(d5_e["Sz_pm"])),
        abs(abs(d5_k["Q1z_pm"]) - abs(d5_e["Q1z_pm"])),
        abs(abs(d5_k["Vpt_mp"]) - abs(d5_e["Vpt_mp"])),
    )
    print(f"[PHFB odd K=1/2 kernel vs exact_w_doublet_m1] err={err_phfb:.2e}, |<J^2>-3/4|={err_j2:.2e}")
    assert err_phfb < 1e-12 and err_j2 < 1e-11

    # 9. Verify fixed HFB/HF center-of-mass dipole constraint (<Q10>=0) and residual-aware convergence
    m6 = make_model(shells_m12(), G=0.35, chi2=0.10, chi3=0.20, normal_ordered_only=True)
    hf_even = solve_hfb(m6, N_target=6.0, q3_target=1.8, seed_q3=0.8, seed_q2=0.4, seed_delta=0.5,
                        pairing=True, tol=1e-10, mix=0.3, fix_com=True)
    assert hf_even.converged and hf_even.constraint_err < 1e-9 and abs(hf_even.Q10) < 1e-9
    hf_fixedn = solve_hfb(m6, N_target=6.0, q3_target=1.8, seed_q3=0.8, seed_q2=0.4,
                          pairing=False, tol=1e-10, mix=0.3, fix_com=True)
    assert hf_fixedn.converged and hf_fixedn.constraint_err < 1e-9 and abs(hf_fixedn.Q10) < 1e-9 and abs(hf_fixedn.Q30 - 1.8) < 1e-9
    m5_35 = make_model(shells_m12(), eps_shells=eps_deg, G=0.25, chi2=0.15, chi3=0.35, normal_ordered_only=True)
    hf_35 = solve_hfb(m5_35, N_target=5.0, q3_target=None, seed_q3=1.5, seed_q2=0.3, seed_delta=0.4,
                      block_two_m=1, pairing=True, tol=1e-10, mix=0.25, max_iter=500, fix_com=True)
    assert hf_35.converged and hf_35.constraint_err < 1e-9 and abs(hf_35.Q10) < 1e-9
    hf_odd_scf = solve_hfb(m5, N_target=5.0, q3_target=2.0, seed_q3=1.2, seed_q2=0.3, seed_delta=0.4,
                           block_two_m=1, pairing=True, tol=1e-10, mix=0.25, max_iter=60, fix_com=True,
                           fallback_direct=False)
    assert (not hf_odd_scf.converged) or (hf_odd_scf.constraint_err <= 1e-8)
    hf_odd_auto = solve_hfb(m5, N_target=5.0, q3_target=2.0, seed_q3=1.2, seed_q2=0.3, seed_delta=0.4,
                            block_two_m=1, pairing=True, tol=1e-10, mix=0.25, max_iter=60, fix_com=True)
    assert hf_odd_auto.converged and hf_odd_auto.constraint_err < 1e-8 and abs(hf_odd_auto.Q10) < 1e-8 and abs(hf_odd_auto.Q30 - 2.0) < 1e-8
    assert abs(hf_odd_auto.energy - 0.457819) < 1e-5
    print(f"[HFB/HF COM dipole constraints] even={hf_even.constraint_err:.2e}, HF={hf_fixedn.constraint_err:.2e}, odd_free={hf_35.constraint_err:.2e}, odd_auto={hf_odd_auto.constraint_err:.2e} (E={hf_odd_auto.energy:.6f})")

    # 10. Verify Model 2 pbcc_kernels vanishing-norm masking (zero RuntimeWarning) and signed dE_m_minus_p / gs_par
    import warnings
    from models import make_pairing_octupole_model
    from hfb import solve_hfb_pairing_octupole
    from pbcc_kernels import run_pbcc_m2, exact_w_m2
    pm0 = make_pairing_octupole_model(n_pairs=6, delta_eps=1.0, delta_pi=0.25, G=0.65, chi3=0.0, chi2=0.05)
    hf_m2_0 = solve_hfb_pairing_octupole(pm0, N_target=6.0, mu_init=0.8, seed_q3=0.7, seed_delta=0.8, pairing=True, tol=1e-10, mix=0.2, max_iter=800)
    assert hf_m2_0.converged and abs(hf_m2_0.Q30) < 1e-10
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        r_m2_0 = run_pbcc_m2(pm0, hf_m2_0.U, hf_m2_0.V, None, 6, n_phi=6, zero_T=True)
        ew_m2_0 = exact_w_m2(pm0, hf_m2_0.U, hf_m2_0.V, None, 6)
    assert np.isnan(r_m2_0["E_m"].real) and r_m2_0["gs_par"] == 1
    assert np.isnan(ew_m2_0["L0"]["E_m"].real) and ew_m2_0["L0"]["gs_par"] == 1
    pm45 = make_pairing_octupole_model(n_pairs=6, delta_eps=1.0, delta_pi=0.25, G=0.65, chi3=0.45, chi2=0.05)
    hf_m2_45 = solve_hfb_pairing_octupole(pm45, N_target=6.0, mu_init=0.8, seed_q3=0.7, seed_delta=0.8, pairing=True, tol=1e-10, mix=0.2, max_iter=800)
    r_m2_45 = run_pbcc_m2(pm45, hf_m2_45.U, hf_m2_45.V, None, 6, n_phi=8, zero_T=True)
    ew_m2_45 = exact_w_m2(pm45, hf_m2_45.U, hf_m2_45.V, None, 6)
    assert r_m2_45["gs_par"] == 1 and abs(r_m2_45["dE_m_minus_p"].real - (r_m2_45["E_m"].real - r_m2_45["E_p"].real)) < 1e-14
    assert abs(r_m2_45["E_p"].real - ew_m2_45["L0"]["E_p"].real) < 1e-11 and abs(r_m2_45["E_m"].real - ew_m2_45["L0"]["E_m"].real) < 1e-11
    print(f"[Model 2 norm-masking & signed dE] Q3=0 masked ok, chi3=0.45 PHFB vs exactW err={max(abs(r_m2_45['E_p']-ew_m2_45['L0']['E_p']), abs(r_m2_45['E_m']-ew_m2_45['L0']['E_m'])):.2e}")
    print("\nALL ALGEBRAIC & FOCK-SPACE VERIFICATION TESTS PASSED!")


if __name__ == "__main__":
    main()
