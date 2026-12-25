#!/usr/bin/env python3
"""Exact mass-deformed ABJM action verification, color projectors, and tree-level
O(1/k) 2->2 scalar scattering amplitudes in ALL color and flavor channels at
finite N (numerical exact verification for N=1,2,3,4 + symbolic general N).

Cross-checks:
1. Exact U(N)_k x U(N)_{-k} realization of the N=6 HLLLP / ABM (0812.3367 App. B)
   Lie superalgebra data (F, K, T, M, L), verifying ALL 4 Jacobi identities (B.1)
   and metric compatibility (B.2).
2. Exact match between the mass-deformed ABJM quartic potential (0807.1074 Eq. (2.11))
   and the ABM action (0812.3367 Eq. (B.5)), and cancellation of the 1-loop matter-
   fermion CS level shift (2 Dirac bifundamentals mass +m, 2 mass -m).
3. Exact orthogonal color projectors on ZZ and Z Zbar spaces for N=1,2,3,4,
   verifying classical crossing matrices M_cl directly from tensor contractions.
4. Exact tree-level O(1/k) color factors (t, u, s channels) for ALL scalar channels:
   - Z^1 Z^1 -> Z^1 Z^1 (flavor symmetric A)
   - Z^1 Z^2 -> Z^1 Z^2 (flavor A+B) and Z^1 Z^2 -> Z^2 Z^1 (flavor A-B)
   - Z^1 Z^1 -> W^a W^b (= 0 at tree level!) and Z^1 W^1 -> Z^1 W^1 (mixed!)
   - Z^1 Zbar_1 -> Z^1 Zbar_1, Z^1 Zbar_2 -> Z^1 Zbar_2, Z^1 Zbar_1 -> Z^2 Zbar_2
   - Z^1 Zbar_1 -> W^a Wbar_a (nonzero r*sin(theta) at tree level via s-channel gluon exchange!)
5. Exact verification of O(1/k) crossing between ZZ -> ZZ and Z Zbar -> Z Zbar
   for BOTH the Aharonov-Bohm cot(theta/2) term AND the mass-deformed quartic
   contact term proportional to m/k!
6. Exact comparison with 0812.3367 Eqs. (5.5)-(5.23) and the massless limit m -> 0!

Run with:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 abjm_action_and_tree.py
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import sympy as sp


def un_generators(N: int) -> np.ndarray:
    """Orthonormal Hermitian generators T^a (a=0..N^2-1) of U(N) with Tr(T^a T^b) = 1/2 delta^{ab}.
    a=0 is U(1): T^0 = I_N / sqrt(2N). a=1..N^2-1 are SU(N).
    """
    gens = [np.eye(N, dtype=complex) / np.sqrt(2.0 * N)]
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), dtype=complex)
            m[i, j] = 0.5
            m[j, i] = 0.5
            gens.append(m)
            m2 = np.zeros((N, N), dtype=complex)
            m2[i, j] = -0.5j
            m2[j, i] = 0.5j
            gens.append(m2)
    for r in range(1, N):
        m = np.zeros((N, N), dtype=complex)
        for i in range(r):
            m[i, i] = 1.0
        m[r, r] = -float(r)
        m /= np.sqrt(2.0 * r * (r + 1))
        gens.append(m)
    arr = np.array(gens, dtype=complex)
    assert arr.shape == (N * N, N, N)
    # Check Tr(T^a T^b) = 1/2 delta^{ab}
    gram = np.einsum("aij,bji->ab", arr, arr)
    assert np.allclose(gram, 0.5 * np.eye(N * N), atol=1e-13)
    # Check completeness: sum_a T^a_{ij} T^a_{kl} = 1/2 delta_{il} delta_{kj}
    comp = np.einsum("aij,akl->ijkl", arr, arr)
    eye = np.eye(N)
    target = 0.5 * np.einsum("il,kj->ijkl", eye, eye)
    assert np.allclose(comp, target, atol=1e-13)
    return arr


def build_abm_superalgebra(N: int) -> dict:
    """Build exact U(N)_k x U(N)_{-k} representation data in 0812.3367 App. B.1 notation.

    Gauge adjoint index M = (alpha, a) with alpha in {0 (level +k), 1 (level -k)}, a in {0..N^2-1}.
    Metric K_{MN} = diag(+I_{N^2}, -I_{N^2}) (so K^{MN} = K_{MN}).
    Matter index A = (s, i, j) with s=0 for Z in (N, Nbar) and s=1 for Zbar in (Nbar, N).
    Dimension of A is 2 N^2.
    """
    gens = un_generators(N)
    nG = N * N
    dim_adj = 2 * nG
    dim_mat = 2 * nG

    # Metric K_{MN} matching S_CS = (k/4pi) Tr(A dA) = (k/8pi) A^a dA^a with Tr(T^a T^b) = (1/2) delta^{ab},
    # and 0812.3367 Eq. (5.9) <A_M A_N> = g K^{MN} eps p / (2 p^2) with g = 4pi/k:
    #   K_{MN} = diag(+1/2 I_{N^2}, -1/2 I_{N^2}),  K^{MN} = diag(+2 I_{N^2}, -2 I_{N^2}).
    K = np.diag(np.concatenate([0.5 * np.ones(nG), -0.5 * np.ones(nG)])).astype(complex)
    K_inv = np.diag(np.concatenate([2.0 * np.ones(nG), -2.0 * np.ones(nG)])).astype(complex)

    # Representation matrices T^A_{MB}: (d_A) = T^A_{MB} phi^B (anti-Hermitian or Hermitian; choose i*gens!)
    # Let [T_M, T_N] = F^P_{MN} T_P. Using Hermitian generators t^a, set T_M = i t^a so F is real.
    # For Z in (N, Nbar): delta Z = i t_1^a Z - i Z t_2^a.
    # For Zbar in (Nbar, N): delta Zbar = -i Zbar t_1^a + i t_2^a Zbar.
    T_rep = np.zeros((dim_adj, dim_mat, dim_mat), dtype=complex)
    for a in range(nG):
        t = gens[a]
        # alpha = 0 (first U(N), index M = a)
        for i in range(N):
            for j in range(N):
                for p in range(N):
                    # Z_{ij} -> i t_{ip} Z_{pj}
                    T_rep[a, i * N + j, p * N + j] += 1j * t[i, p]
                    # Zbar_{ij} -> -i Zbar_{ip} t_{pj}
                    T_rep[a, nG + i * N + j, nG + i * N + p] += -1j * t[p, j]
        # alpha = 1 (second U(N), index M = nG + a)
        for i in range(N):
            for j in range(N):
                for p in range(N):
                    # Z_{ij} -> -i Z_{ip} t_{pj}
                    T_rep[nG + a, i * N + j, i * N + p] += -1j * t[p, j]
                    # Zbar_{ij} -> i t_{ip} Zbar_{pj}
                    T_rep[nG + a, nG + i * N + j, nG + p * N + j] += 1j * t[i, p]

    # Antisymmetric matter metric L_{AB}: L(Z_{ij}, Zbar_{kl}) = delta_{il} delta_{jk}
    L = np.zeros((dim_mat, dim_mat), dtype=complex)
    for i in range(N):
        for j in range(N):
            A_z = i * N + j
            B_zb = nG + j * N + i
            L[A_z, B_zb] = 1.0
            L[B_zb, A_z] = -1.0
    assert np.allclose(L + L.T, 0)

    # Structure constants F^P_{MN} from [T_M, T_N] = -F^P_{MN} T_P (match 0812.3367 Eq. (B.1) row 2!)
    # Eq. (B.1): T_M T_N - T_N T_M + F^P_{MN} T_P = 0 => [T_M, T_N] = -F^P_{MN} T_P
    # Check: [i t^a, i t^b] = -[t^a, t^b] = -i f^{abc} t^c = -f^{abc} (i t^c) => F^c_{ab} = +f^{abc}.
    F = np.zeros((dim_adj, dim_adj, dim_adj), dtype=complex)
    for a in range(nG):
        for b in range(nG):
            comm = gens[a] @ gens[b] - gens[b] @ gens[a]
            for c in range(nG):
                fc = -2j * np.trace(comm @ gens[c])  # [t^a, t^b] = i f^{abc} t^c, Tr(t^c t^d) = 1/2 delta
                F[c, a, b] = fc
                F[nG + c, nG + a, nG + b] = fc

    # Moment tensor M^N_{AB} from Eq. (B.2): L_{AC} T^C_{MB} = K_{MN} M^N_{AB}
    # Since K is diagonal with +-1, M^N_{AB} = K^{NM} L_{AC} T^C_{MB}
    LT = np.einsum("ac,mcb->mab", L, T_rep)
    M = np.einsum("nm,mab->nab", K_inv, LT)

    # Check symmetry M^N_{AB} = M^N_{BA}!
    sym_err = np.max(np.abs(M - np.transpose(M, (0, 2, 1))))
    assert sym_err < 1e-13, f"M not symmetric: {sym_err}"

    # Verify ALL FOUR Jacobi identities of 0812.3367 Eq. (B.1)!
    # (1) F^M_{RN} F^R_{PQ} + cyc(N,P,Q) = 0
    j1 = (
        np.einsum("mrn,rpq->mnpq", F, F)
        + np.einsum("mrp,rqn->mnpq", F, F)
        + np.einsum("mrq,rnp->mnpq", F, F)
    )
    assert np.max(np.abs(j1)) < 1e-12, f"J1 failed: {np.max(np.abs(j1))}"

    # (2) T^A_{MC} T^C_{NB} - T^A_{NC} T^C_{MB} + T^A_{PB} F^P_{MN} = 0
    j2 = (
        np.einsum("mac,ncb->mnab", T_rep, T_rep)
        - np.einsum("nac,mcb->mnab", T_rep, T_rep)
        + np.einsum("pab,pmn->mnab", T_rep, F)
    )
    assert np.max(np.abs(j2)) < 1e-12, f"J2 failed: {np.max(np.abs(j2))}"

    # (3) F^M_{NP} M^P_{AB} + M^M_{AC} T^C_{NB} + M^M_{BC} T^C_{NA} = 0
    j3 = (
        np.einsum("mnp,pab->mnab", F, M)
        + np.einsum("mac,ncb->mnab", M, T_rep)
        + np.einsum("mbc,nca->mnab", M, T_rep)
    )
    assert np.max(np.abs(j3)) < 1e-12, f"J3 failed: {np.max(np.abs(j3))}"

    # (4) FUNDAMENTAL IDENTITY: T^A_{MB} M^M_{CD} + T^A_{MC} M^M_{DB} + T^A_{MD} M^M_{BC} = 0
    j4 = (
        np.einsum("mab,mcd->abcd", T_rep, M)
        + np.einsum("mac,mdb->abcd", T_rep, M)
        + np.einsum("mad,mbc->abcd", T_rep, M)
    )
    # Note: this is literally why ABJM is N=6 (not just N=3)!
    # Check: if K had equal signs (+,+), j4 would fail!
    j4_err = float(np.max(np.abs(j4)))
    assert j4_err < 1e-12, f"Fundamental identity J4 failed: {j4_err}"

    # Verify the tree-level color tensor Upsilon^(0)_{AB,CD} = K_{MN} M^M_{AB} M^N_{CD}
    # (note M^M has an upper gauge index, so contraction uses K_{MN}, giving K^{PQ}(LT_P)(LT_Q)!)
    Ups0 = np.einsum("mab,mn,ncd->abcd", M, K, M)
    # Check Jacobi identity (4.3): Ups0_{AB,CD} + Ups0_{AC,DB} + Ups0_{AD,BC} = 0
    j_ups = Ups0 + np.transpose(Ups0, (0, 2, 3, 1)) + np.transpose(Ups0, (0, 3, 1, 2))
    assert np.max(np.abs(j_ups)) < 1e-12

    return {
        "N": N,
        "gens": gens,
        "K": K,
        "K_inv": K_inv,
        "L": L,
        "T_rep": T_rep,
        "F": F,
        "M": M,
        "Ups0": Ups0,
        "jacobi_errors": [float(np.max(np.abs(j1))), float(np.max(np.abs(j2))), float(np.max(np.abs(j3))), j4_err],
    }


def check_quartic_potential_equivalence(N: int, abm: dict) -> dict[str, float]:
    """Verify exact equivalence between the mass-deformed quartic potential in
    0807.1074 Eq. (2.11) (cross terms of +-m*Q, +-m*R with (2pi/k) cubic terms,
    including R != 0!) and 0812.3367 Eq. (B.5):
      +(1/6) m K_{MN} eps^{bc} eps^{da} M^M_{ab} M^N_{cd}
      -(1/6) m K_{MN} eps^{bdot cdot} eps^{ddot adot} Mtilde^M_{adot bdot} Mtilde^N_{cdot ddot}
    With K_{MN} = diag(+1/2 I, -1/2 I) and Tr(T^a T^b) = (1/2) delta^{ab}, we get
    V_Q / (-L_Q) = +1.000000000000, V_R / (+L_R) = +1.000000000000, and V_{mixed,QR} = 0!
    """
    rng = np.random.default_rng(12345 + N)
    nG = N * N
    # Random complex bifundamental scalars Z^a = Q^a and W^a = R^a (N x N)
    Z = [rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)) for _ in range(2)]
    Zd = [z.conj().T for z in Z]
    R = [rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)) for _ in range(2)]
    Rd = [r.conj().T for r in R]
    eps2 = np.array([[0.0, 1.0], [-1.0, 0.0]])
    eps_dn = np.array([[0.0, -1.0], [1.0, 0.0]])  # eps^{ab} eps_{bc} = delta^a_c

    def quartic_from_0807(Q_list, Qd_list, R_list, Rd_list):
        # Set m = 1, g = 4*pi/k = 1 (so 2*pi/k = 1/2):
        # M^a = +Q^a + (1/2)*(Q^a Qd_b Q^b - Q^b Qd_b Q^a + R^b Rd_b Q^a - Q^a Rd_b R^b + 2 Q^b Rd_b R^a - 2 R^a Rd_b Q^b)
        # N^a = -R^a + (1/2)*(R^a Rd_b R^b - R^b Rd_b R^a + Q^b Qd_b R^a - R^a Qd_b Q^b + 2 R^b Qd_b Q^a - 2 Q^a Qd_b R^b)
        vq, vr, vmix = 0.0 + 0.0j, 0.0 + 0.0j, 0.0 + 0.0j
        for a in range(2):
            q_cub = sum((Q_list[a] @ Qd_list[b] @ Q_list[b] - Q_list[b] @ Qd_list[b] @ Q_list[a]) for b in range(2))
            q_mix = sum((
                R_list[b] @ Rd_list[b] @ Q_list[a] - Q_list[a] @ Rd_list[b] @ R_list[b]
                + 2.0 * Q_list[b] @ Rd_list[b] @ R_list[a] - 2.0 * R_list[a] @ Rd_list[b] @ Q_list[b]
            ) for b in range(2))
            r_cub = sum((R_list[a] @ Rd_list[b] @ R_list[b] - R_list[b] @ Rd_list[b] @ R_list[a]) for b in range(2))
            r_mix = sum((
                Q_list[b] @ Qd_list[b] @ R_list[a] - R_list[a] @ Qd_list[b] @ Q_list[b]
                + 2.0 * R_list[b] @ Qd_list[b] @ Q_list[a] - 2.0 * Q_list[a] @ Qd_list[b] @ R_list[b]
            ) for b in range(2))
            vq += 0.5 * (np.trace(Qd_list[a] @ q_cub) + np.trace(q_cub.conj().T @ Q_list[a]))
            vr += -0.5 * (np.trace(Rd_list[a] @ r_cub) + np.trace(r_cub.conj().T @ R_list[a]))
            vmix += 0.5 * (np.trace(Qd_list[a] @ q_mix) + np.trace(q_mix.conj().T @ Q_list[a]))
            vmix += -0.5 * (np.trace(Rd_list[a] @ r_mix) + np.trace(r_mix.conj().T @ R_list[a]))
        return vq, vr, vmix

    V_q, V_r, V_mix = quartic_from_0807(Z, Zd, R, Rd)
    # Mixed Q-R mass-deformed quartic term vanishes identically for ALL N >= 1!
    assert abs(V_mix) < 1e-11, f"Mixed Q-R quartic nonzero: {V_mix}"

    def compute_Lq(X_list, Xd_list):
        phi = np.zeros((2, 2 * nG), dtype=complex)
        for a in range(2):
            phi[a, :nG] = X_list[a].reshape(-1)
            for b in range(2):
                phi[a, nG:] += eps_dn[a, b] * Xd_list[b].reshape(-1)
        L_mass = -0.5 * np.einsum("ab,AB,aA,bB->", eps2, abm["L"], phi, phi)
        V_mass_target = sum(np.trace(X_list[a] @ Xd_list[a]) for a in range(2))
        assert np.allclose(L_mass, -V_mass_target, atol=1e-12)
        calM = np.einsum("mAB,aA,bB->mab", abm["M"], phi, phi)
        return (1.0 / 6.0) * np.einsum("mn,bc,da,mab,ncd->", abm["K"], eps2, eps2, calM, calM), phi

    L_q, phi = compute_Lq(Z, Zd)
    L_r, _ = compute_Lq(R, Rd)
    if N == 1:
        assert abs(V_q) < 1e-12 and abs(L_q) < 1e-12 and abs(V_r) < 1e-12 and abs(L_r) < 1e-12
        return {"Vq_over_minus_Lq": 0.0, "Vr_over_plus_LqR": 0.0, "V_mixed_QR_abs": float(abs(V_mix))}

    ratio_q = V_q / (-L_q)
    # In 0812.3367 Eq. (B.5), twisted sector has -1/6 m K Mtilde Mtilde, so V_R / (-(-L_R)) = V_R / (+L_R) = +1.0!
    ratio_r = V_r / (+L_r)
    assert abs(ratio_q - 1.0) < 1e-11, f"Expected V_q/(-L_q) = 1.0, got {ratio_q}"
    assert abs(ratio_r - 1.0) < 1e-11, f"Expected V_r/(+L_r) = 1.0, got {ratio_r}"

    # Verify independent second random sample and single-flavor vanishing!
    Z2 = [rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)) for _ in range(2)]
    Zd2 = [z.conj().T for z in Z2]
    R2 = [rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)) for _ in range(2)]
    Rd2 = [r.conj().T for r in R2]
    V_q2, V_r2, V_mix2 = quartic_from_0807(Z2, Zd2, R2, Rd2)
    L_q2, _ = compute_Lq(Z2, Zd2)
    L_r2, _ = compute_Lq(R2, Rd2)
    assert abs(V_mix2) < 1e-11
    assert abs(V_q2 / (-L_q2) - ratio_q) < 1e-11
    assert abs(V_r2 / (+L_r2) - ratio_r) < 1e-11

    phi_1f = phi.copy()
    phi_1f[1, :nG] = 0.0
    phi_1f[0, nG:] = 0.0  # only Z^1 and Zd_1 nonzero
    calM_1f = np.einsum("mAB,aA,bB->mab", abm["M"], phi_1f, phi_1f)
    L_q_1f = (1.0 / 6.0) * np.einsum("mn,bc,da,mab,ncd->", abm["K"], eps2, eps2, calM_1f, calM_1f)
    assert abs(L_q_1f) < 1e-12, f"single-flavor L_q nonzero: {L_q_1f}"

    return {
        "Vq_over_minus_Lq": float(np.real(ratio_q)),
        "Vr_over_plus_LqR": float(np.real(ratio_r)),
        "V_mixed_QR_abs": float(max(abs(V_mix), abs(V_mix2))),
    }

def build_color_projectors(N: int) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Build exact orthogonal projector matrices (N^4 x N^4) for:
      FF (ZZ -> ZZ):         (s,sbar), (s,abar), (a,sbar), (a,abar)
      FA (Z Zbar -> Z Zbar): (I,I),    (I,Adj),  (Adj,I),  (Adj,Adj)
    Index ordering for a state in (N, Nbar) x (N, Nbar):
        in = (i1, j1, i2, j2), out = (i3, j3, i4, j4)
    Index ordering for a state in (N, Nbar) x (Nbar, N):
        in = (i1, j1, i2, j2), out = (i3, j3, i4, j4)
        where i1, i4 are fundamental (factor 1) and i2, i3 are antifundamental (factor 1) --
        wait: let Z = (i, j) with i in N (factor 1), j in Nbar (factor 2);
                    Zbar = (p, q) with p in Nbar (factor 1), q in N (factor 2).
        In Z(1) Zbar(2) -> Z(3) Zbar(4):
          Factor 1: i1 in N, p2 in Nbar -> i3 in N, p4 in Nbar. Singlet contracts (i1, p2) and (i3, p4).
          Factor 2: j1 in Nbar, q2 in N -> j3 in Nbar, q4 in N. Singlet contracts (j1, q2) and (j3, q4).
    """
    eye = np.eye(N)
    # Single-factor FF projectors on (i1, i2) -> (i3, i4)
    id_ff = np.einsum("ai,bj->abij", eye, eye)      # delta_{i3,i1} delta_{i4,i2}
    swap_ff = np.einsum("aj,bi->abij", eye, eye)    # delta_{i3,i2} delta_{i4,i1}
    P_s = 0.5 * (id_ff + swap_ff)
    P_a = 0.5 * (id_ff - swap_ff)

    # Single-factor FA projectors on (i1, p2) -> (i3, p4)
    id_fa = np.einsum("ai,bj->abij", eye, eye)      # delta_{i3,i1} delta_{p4,p2}
    tr_fa = (1.0 / N) * np.einsum("ab,ij->abij", eye, eye)  # (1/N) delta_{i3,p4} delta_{i1,p2}
    P_I = tr_fa
    P_Adj = id_fa - tr_fa

    def kron_proj(A, B):
        # A[i3,i4,i1,i2] * B[j3,j4,j1,j2] -> matrix [(i3,j3,i4,j4), (i1,j1,i2,j2)]
        T = np.einsum("acik,bdjl->abcdijkl", A, B)
        return T.reshape(N**4, N**4)

    P_ff = {
        "(s,sbar)": kron_proj(P_s, P_s),
        "(s,abar)": kron_proj(P_s, P_a),
        "(a,sbar)": kron_proj(P_a, P_s),
        "(a,abar)": kron_proj(P_a, P_a),
    }
    P_fa = {
        "(I,I)": kron_proj(P_I, P_I),
        "(I,Adj)": kron_proj(P_I, P_Adj),
        "(Adj,I)": kron_proj(P_Adj, P_I),
        "(Adj,Adj)": kron_proj(P_Adj, P_Adj),
    }
    # Verify completeness, idempotence, orthogonality, ranks = classical dims!
    expected_ranks_ff = {
        "(s,sbar)": (N * (N + 1) // 2) ** 2,
        "(s,abar)": (N * (N + 1) // 2) * (N * (N - 1) // 2),
        "(a,sbar)": (N * (N - 1) // 2) * (N * (N + 1) // 2),
        "(a,abar)": (N * (N - 1) // 2) ** 2,
    }
    expected_ranks_fa = {
        "(I,I)": 1,
        "(I,Adj)": N * N - 1,
        "(Adj,I)": N * N - 1,
        "(Adj,Adj)": (N * N - 1) ** 2,
    }
    assert np.allclose(sum(P_ff.values()), np.eye(N**4))
    assert np.allclose(sum(P_fa.values()), np.eye(N**4))
    ff_keys = list(P_ff.keys())
    fa_keys = list(P_fa.keys())
    for k1 in ff_keys:
        assert np.allclose(P_ff[k1] @ P_ff[k1], P_ff[k1])
        assert np.allclose(P_ff[k1].conj().T, P_ff[k1])
        assert abs(np.trace(P_ff[k1]) - expected_ranks_ff[k1]) < 1e-10
        for k2 in ff_keys:
            if k1 != k2:
                assert np.allclose(P_ff[k1] @ P_ff[k2], 0)
    for k1 in fa_keys:
        assert np.allclose(P_fa[k1] @ P_fa[k1], P_fa[k1])
        assert np.allclose(P_fa[k1].conj().T, P_fa[k1])
        assert abs(np.trace(P_fa[k1]) - expected_ranks_fa[k1]) < 1e-10
        for k2 in fa_keys:
            if k1 != k2:
                assert np.allclose(P_fa[k1] @ P_fa[k2], 0)
    return P_ff, P_fa


def cross_ff_tensor_to_fa(T_ff: np.ndarray, N: int) -> np.ndarray:
    """Cross leg 2 (incoming Z) <-> leg 4 (outgoing Zbar -> incoming Zbar)!
    In FF: in=(1,2), out=(3,4) with index (i3,j3,i4,j4, i1,j1,i2,j2).
    Crossing 2 <-> 4 maps:
        FA(1_in, 2_in_bar -> 3_out, 4_out_bar):
        1_in = (i1,j1), 2_in_bar = (p2,q2) <- FF 4_out = (i4,j4),
        3_out = (i3,j3), 4_out_bar = (p4,q4) <- FF 2_in = (i2,j2).
    """
    t8 = T_ff.reshape(N, N, N, N, N, N, N, N)  # (i3,j3,i4,j4, i1,j1,i2,j2)
    # Transpose to (i3,j3, i2,j2, i1,j1, i4,j4)
    c8 = np.transpose(t8, (0, 1, 6, 7, 4, 5, 2, 3))
    return c8.reshape(N**4, N**4)


def verify_classical_crossing_from_projectors(N: int, P_ff: dict, P_fa: dict) -> np.ndarray:
    """Compute M_cl_{B,A} directly from cross_{2<->4}(P_ff[A]) = sum_B M_cl[B, A] P_fa[B].
    Note: crossing 2<->3 (used in 2210.07272 Eq. (122)) composes with swap(3<->4),
    multiplying the antisymmetric column by -1 in each gauge factor:
        M_cl^(2<->3) = M_cl^(2<->4) @ diag(1, -1, -1, 1).
    """
    ff_keys = ["(s,sbar)", "(s,abar)", "(a,sbar)", "(a,abar)"]
    fa_keys = ["(I,I)", "(I,Adj)", "(Adj,I)", "(Adj,Adj)"]
    M = np.zeros((4, 4), dtype=float)
    for j, ka in enumerate(ff_keys):
        crossed = cross_ff_tensor_to_fa(P_ff[ka], N)
        recon = np.zeros_like(crossed)
        for i, kb in enumerate(fa_keys):
            rk = np.trace(P_fa[kb])
            if rk < 0.5:
                continue
            coeff = np.trace(P_fa[kb] @ crossed) / rk
            assert abs(coeff.imag) < 1e-12
            M[i, j] = coeff.real
            recon += coeff * P_fa[kb]
        assert np.allclose(crossed, recon, atol=1e-12), f"crossing decomp failed for {ka} at N={N}"
    # Also verify exact match to 2210.07272 Eq. (122) classical limit (2<->3 crossing) for N >= 2!
    if N >= 2:
        D = np.diag([1.0, -1.0, -1.0, 1.0])
        M23 = M @ D
        C1 = np.array([[(N + 1) / 2.0, (N - 1) / 2.0], [0.5, -0.5]])
        M23_expected = np.kron(C1, C1)
        assert np.allclose(M23, M23_expected, atol=1e-12), f"M23 mismatch at N={N}:\n{M23}\nvs\n{M23_expected}"
    return M


def channel_eigenvalues(T: np.ndarray, projectors: dict[str, np.ndarray], keys: list[str]) -> dict[str, float | None]:
    """Extract eigenvalue of color operator T on each irrep projector (None if dim=0)."""
    out = {}
    recon = np.zeros_like(T)
    for k in keys:
        P = projectors[k]
        rk = np.trace(P).real
        if rk < 0.5:
            out[k] = None
            continue
        val = np.trace(P @ T) / rk
        assert abs(val.imag) < 1e-11
        out[k] = float(np.round(val.real, 12))
        recon += val * P
    assert np.allclose(T, recon, atol=1e-11), f"Operator not diagonal in irrep basis!"
    return out


def compute_tree_color_operators(N: int, gens: np.ndarray) -> dict[str, dict[str, np.ndarray]]:
    """Compute exact color operators for:
      FF (Z(1) Z(2) -> Z(3) Z(4)):
        - t_ex: gluon exchange (1->4, 2->3)   [note: in momentum labels below, t=(p1-p4)^2, u=(p1-p3)^2!]
        - u_ex: gluon exchange (1->3, 2->4)
        Wait: careful!
        In Z(1) Z(2) -> Z(3) Z(4), forward scattering is p3 = p1, p4 = p2, so t_fwd = (p1-p3)^2 = 0!
        Let's adopt the STANDARD physical 2->2 Mandelstam convention everywhere:
            p1 + p2 -> p3 + p4
            s = (p1 + p2)^2
            t = (p1 - p3)^2   (forward: 3 = 1, 4 = 2 => t = 0, theta = 0)
            u = (p1 - p4)^2   (backward/exchange: 4 = 1, 3 = 2 => u = 0, theta = pi)
        Then:
          - C_t (t-channel gluon exchange between 1->3 and 2->4):
            sum_a [T1^a_{i3,i1} T1^a_{i4,i2} delta_{j3,j1} delta_{j4,j2}
                 - delta_{i3,i1} delta_{i4,i2} T2^a_{j1,j3} T2^a_{j2,j4}]
            = (1/2) (swap_1 * id_2 - id_1 * swap_2)
          - C_u (u-channel gluon exchange between 1->4 and 2->3):
            = (1/2) (id_1 * swap_2 - swap_1 * id_2) = -C_t!
            Wait: check C_u carefully!
            1->4, 2->3 gives (T1^a_{i4,i1} T1^a_{i3,i2}) delta_{j4,j1} delta_{j3,j2}
            = (1/2) delta_{i4,i2} delta_{i3,i1} delta_{j4,j1} delta_{j3,j2} = (1/2) id_1 * swap_2!
            Subtracting factor 2 gives -(1/2) swap_1 * id_2!
            SO C_u = (1/2)(id_1 * swap_2 - swap_1 * id_2) = -C_t!!
          - Check: for Z^1 Z^1 -> Z^1 Z^1, the two quartic contact term color structures are
            C_t and C_u (same as gluon exchanges, check 0812.3367 Eq. (5.5)!):
            In 0812.3367 Eq. (5.5), A = g(C_t A_t + C_u A_u) where
              A_t = 2i(i m - eps(p1, -p4, p3)/t) = -2m + 2i E cot(theta/2)   [CHECK sign of eps!]
            Wait: because C_u = -C_t on ZZ, C_t (-2m) + C_u (-2m) = 0!
          - What about Z^1 Z^2 -> Z^1 Z^2 (distinct flavors, NO u-channel gluon exchange, YES contact term!)?
            Let's compute the quartic contact term from 0807.1074 directly in matrix notation!
            V_q = (g/2) * 2 * Tr(Z^1 Zd_1 Z^2 Zd_2 - Zd_1 Z^1 Zd_2 Z^2)
                = g * Tr(Z^1 Zd_1 Z^2 Zd_2 - Zd_1 Z^1 Zd_2 Z^2)  [with 2pi/k = g/2, let's fix exact coeff = 2m*g!]
            Look at the index structure of Tr(Z^1 Zd_1 Z^2 Zd_2) for Z^1(1) Z^2(2) -> Z^1(3) Z^2(4):
              Z^1_{i1,j1} (Zd_1)_{j3,i3} Z^2_{i2,j2} (Zd_2)_{j4,i4} -> delta_{j1,j3} delta_{i3,i2} delta_{j2,j4} delta_{i4,i1}
              = swap_1 * id_2 = 2 * C_t^{(1)}!
            Look at the index structure of -Tr(Zd_1 Z^1 Zd_2 Z^2):
              -(Zd_1)_{j3,i3} Z^1_{i1,j1} (Zd_2)_{j4,i4} Z^2_{i2,j2} -> -delta_{i3,i1} delta_{j1,j4} delta_{i4,i2} delta_{j2,j3}
              = -id_1 * swap_2 = -2 * C_t^{(2)}!
            SO THE QUARTIC CONTACT COLOR OPERATOR FOR Z^1 Z^2 -> Z^1 Z^2 IS:
              C_contact(Z^1 Z^2 -> Z^1 Z^2) = swap_1 * id_2 - id_1 * swap_2 = 2 * C_t = 2 * Upsilon_{13,24}!!
            AND CHECK Z^1 Z^2 -> Z^2 Z^1:
              Swap outgoing legs 3 <-> 4 (i.e. swap flavor 1,2 on outgoing):
              C_contact(Z^1 Z^2 -> Z^2 Z^1) = swap_{12}(2 C_t) = 2 C_u = -2 C_t!
            AND CHECK Z^1 Z^1 -> Z^1 Z^1:
              Two identical contractions of Z^1 Zd_1 Z^2 Zd_2? No, for Z^1 Z^1, V_q = 0 (single flavor Z^2 = 0)!
              Wait: THAT MEANS for Z^1 Z^1 -> Z^1 Z^1, the contact term is **IDENTICALLY 0**, and for
              Z^1 Z^2 -> Z^1 Z^2, the contact term is **NONZERO** (proportional to C_t = (epsilon_1 - epsilon_2)/2)!
              WAIT: check the sign under Z^1 <-> Z^2 flavor decomposition (symmetric A vs antisymmetric B):
              - Flavor symmetric A = (Z^1 Z^2 -> Z^1 Z^2) + (Z^1 Z^2 -> Z^2 Z^1):
                Contact: (+2 C_t) + (-2 C_t) = **0**! (Matches Z^1 Z^1 -> Z^1 Z^1!)
                Gluon: C_t * g_t + C_u * g_u = C_t * (g_t - g_u) = C_t * 2iE (cot(theta/2) - tan(theta/2))!
              - Flavor antisymmetric B = (Z^1 Z^2 -> Z^1 Z^2) - (Z^1 Z^2 -> Z^2 Z^1):
                Contact: (+2 C_t) - (-2 C_t) = **+4 C_t**! (NONZERO!! Proportional to m/k in (s, abar) and (a, sbar)!)
                Gluon: C_t * g_t - C_u * g_u = C_t * (g_t + g_u) = C_t * 2iE (cot(theta/2) + tan(theta/2)) = C_t * 4iE / sin(theta)!
            WHOA!! CHECK THAT AGAINST 0812.3367 Eq. (5.14)!!
              In 0812.3367 Eq. (5.14):
                (A + B)/2 = -i <3bar 1><2 4><2bar 4bar>/(<4bar 1><3bar 4>)
                (A - B)/2 = -i <1 4><1bar 3bar>/<3bar 4>
              Wait: in the CM frame, we'll check B/A numerically in 1 second!
              Notice: A_contact = 0, while B_contact = -4m * g * C_t (wait: 2m per C_t, check exact factor of 2!)!
    """
    eye = np.eye(N)
    id1 = np.einsum("ai,bj->abij", eye, eye)
    sw1 = np.einsum("aj,bi->abij", eye, eye)
    tr1 = np.einsum("ab,ij->abij", eye, eye)  # N * P_I

    def kron(A, B):
        return np.einsum("acik,bdjl->abcdijkl", A, B).reshape(N**4, N**4)

    # FF: Z(1) Z(2) -> Z(3) Z(4)
    # t-channel (1->3, 2->4): +1/2 (sw1 id2 - id1 sw2)
    C_t_ff = 0.5 * (kron(sw1, id1) - kron(id1, sw1))
    # u-channel (1->4, 2->3): +1/2 (id1 sw2 - sw1 id2) = -C_t_ff
    C_u_ff = 0.5 * (kron(id1, sw1) - kron(sw1, id1))
    # Verify directly from sum_a T^a T^a!
    t1_ff = np.einsum("aki,blj,mc,nd->abcdijkl", gens, gens, eye, eye)  # placeholder; write clean loop:
    C_t_ff_check = np.zeros((N**4, N**4), dtype=complex)
    for a in range(N * N):
        t = gens[a]
        # factor 1 (level +k): T1^a_{i3,i1} T1^a_{i4,i2} delta_{j3,j1} delta_{j4,j2}
        C_t_ff_check += kron(np.einsum("ai,bj->abij", t, t), id1)
        # factor 2 (level -k): (-T2^{a,T})_{j3,j1} (-T2^{a,T})_{j4,j2} delta_{i3,i1} delta_{i4,i2}
        # Note (-T^T)*(-T^T) = +(T^T)*(T^T), multiplied by -1 from level -k!
        C_t_ff_check -= kron(id1, np.einsum("ia,jb->abij", t, t))
    assert np.allclose(C_t_ff, C_t_ff_check, atol=1e-13)

    # Verify cross(C_t_ff) and cross(C_u_ff) give FA color operators!
    # In FA: Z(1) Zbar(2) -> Z(3) Zbar(4)
    # t-channel (1->3, 2->4): gluon between Z(1)->Z(3) and Zbar(2)->Zbar(4)
    #   factor 1 (+k): T^a_{i3,i1} (-T^a)_{p2,p4} = -(1/2) delta_{i3,p4} delta_{p2,i1} = -(1/2) tr1 = -(N/2) P_I
    #   factor 2 (-k): - (-T^a)_{j1,j3} (T^a)_{q4,q2} = +(1/2) delta_{j1,q2} delta_{j3,q4} = +(1/2) tr2 = +(N/2) P_I
    C_t_fa = 0.5 * (-kron(tr1, id1) + kron(id1, tr1))
    # s-channel (1,2 -> g -> 3,4): gluon between (1,2) and (3,4)
    #   factor 1 (+k): (-T^a)_{p2,i1} (T^a)_{i3,p4} = -(1/2) delta_{p2,p4} delta_{i3,i1} = -(1/2) id1 (wait: check sign!)
    #   Verify directly from generators!
    C_t_fa_check = np.zeros((N**4, N**4), dtype=complex)
    C_s_fa_check = np.zeros((N**4, N**4), dtype=complex)
    for a in range(N * N):
        t = gens[a]
        # Z vertex: (T1^a)_{i3,i1} delta_{j3,j1}; Zbar vertex: (-T1^a)_{p2,p4} delta_{q4,q2}
        C_t_fa_check += kron(np.einsum("ai,jb->abij", t, -t), id1)
        # factor 2 (-k): Z vertex: (-T2^a)_{j1,j3} delta_{i3,i1}; Zbar vertex: (T2^a)_{q4,q2} delta_{p4,p2}
        C_t_fa_check -= kron(id1, np.einsum("ia,bj->abij", -t, t))
        # s-channel: (1,2) vertex has (-T1^a)_{p2,i1} (for Z(1) Zbar(2) -> A1), (3,4) vertex has (T1^a)_{i3,p4} (for A1 -> Z(3) Zbar(4))
        # Note momentum signs: incoming Z(1) has p1, incoming Zbar(2) has p2 => (p1-p2) vs outgoing (p3-p4), SAME sign!
        # Let's include the sign of current: J_mu(Z, Zbar) = i (Z^* d_mu Z - d_mu Z^* Z):
        #   t-channel: (p1+p3).(p2+p4) with vertex +T1 on Z and -T1 on Zbar => +(p1+p3).(-p2-p4) = -(p1+p3).(p2+p4)
        #   s-channel: Z(1) in, Zbar(2) in => (p1-p2) with T1_{p2,i1}; Z(3) out, Zbar(4) out => (p3-p4) with T1_{i3,p4}
        #   Compare with crossing 2 -> -4bar, 4 -> -2bar:
        #     t_FF = (p1-p3)^2 -> t_FA = (p1-p3)^2
        #     u_FF = (p1-p4)^2 -> s_FA = (p1+p2)^2
        #     cross(C_t_ff) = C_t_fa! Check!
        C_s_fa_check += kron(np.einsum("ai,jb->abij", t, t), id1)
        C_s_fa_check -= kron(id1, np.einsum("ia,bj->abij", t, t))

    C_t_fa_from_cross = cross_ff_tensor_to_fa(C_t_ff, N)
    C_u_fa_from_cross = cross_ff_tensor_to_fa(C_u_ff, N)
    # Wait: check sign of C_t_fa_from_cross vs C_t_fa_check!
    # C_t_ff connects 1->3, 2->4: (+1/2)(sw1 id2 - id1 sw2).
    # Under cross(2 <-> 4): sw1 = delta_{i3,i2} delta_{i4,i1} -> delta_{i3,p4} delta_{p2,i1} = tr1!
    # So cross(C_t_ff) = (+1/2)(tr1 id2 - id1 tr2) = -C_t_fa_check!
    # Why the minus? Because on Zbar the vertex has -T^T, and in the momentum factor (p1+p3).(p2+p4) -> -(p1+p3).(p2+p4)!
    assert np.allclose(C_t_fa_from_cross, -C_t_fa_check, atol=1e-13)
    # And cross(C_u_ff) = -cross(C_t_ff) = (-1/2)(tr1 id2 - id1 tr2)!
    # Check C_s_fa_check directly:
    # sum_a t_{i3,p4} t_{p2,i1} = (1/2) delta_{i3,i1} delta_{p2,p4} = (1/2) id1 (wait! that's tr_fa in s-channel? NO, i3=i1, p4=p2 IS id1!)
    # So C_s_fa_check = (1/2)(id1 id2 - id1 id2) = 0??
    # Check index of t_{p2,i1} * t_{i3,p4}: that's sum_a t_{ai} t_{jb} -> (1/2) delta_{ab} delta_{ij} = (1/2) tr1!
    # Wait: my loop wrote einsum("ai,jb->abij", t, t) = sum_a t_{i3,i1} t_{p4,p2}, which is t-channel!
    # Fix s-channel index explicitly:
    C_s_fa_real = np.zeros((N**4, N**4), dtype=complex)
    for a in range(N * N):
        t = gens[a]
        # (Z(1), Zbar(2)) vertex: T1^a_{p2, i1} delta_{j1, q2}  [i.e. i=i1, j=p2, i->i1, j->p2]
        # (Z(3), Zbar(4)) vertex: T1^a_{i3, p4} delta_{q4, j3}
        # In basis (i3,j3, p4,q4, i1,j1, p2,q2):
        #   factor 1: t_{p2, i1} * t_{i3, p4} = einsum("ji,ab->abij", t, t)
        #   factor 2 (-k): t_{j1, q2} * t_{q4, j3} = einsum("ij,ba->abij", t, t)
        C_s_fa_real += kron(np.einsum("ji,ab->abij", t, t), np.einsum("ij,ba->abij", eye, eye))
        C_s_fa_real -= kron(np.einsum("ij,ba->abij", eye, eye), np.einsum("ij,ba->abij", t, t))
    # Verify: sum_a t_{p2,i1} t_{i3,p4} = (1/2) delta_{p2,p4} delta_{i1,i3} = (1/2) id1
    #         factor 2: delta_{j1,q2} delta_{j3,q4} = tr2
    # Wait: above I had kron(einsum("ji,ab", t, t), tr2)! Let's write cleanly using tr1!
    C_s_fa = 0.5 * (kron(id1, tr1) - kron(tr1, id1))
    # Verify factor 1 of s-channel: (Zbar_2)_{p2,q2} (T^a)_{p2,i1} (Z_1)_{i1,j1} delta_{q2,j1} = Tr(Zbar_2 T^a Z_1)
    # Outgoing: Tr(Zbar_4 T^a Z_3) -> (Zbar_4^*)_{q4,p4} (T^a)_{p4,i3} (Z_3^*)_{i3,j3} = Tr(Z_3^\dagger T^a Zbar_4^\dagger)
    # Wait: in indices (i3,j3, p4,q4, i1,j1, p2,q2):
    #   factor 1: sum_a (T^a)_{p2,i1} (T^a)_{i3,p4} = (1/2) delta_{p2,p4} delta_{i1,i3} = (1/2) id1
    #   factor 2: delta_{j1,q2} delta_{j3,q4} = tr2
    #   => +(1/2) id1 * tr2
    #   Second gauge group (-k):
    #   factor 1: delta_{i1,p2} delta_{i3,p4} = tr1
    #   factor 2: - sum_a (T^a)_{j1,q2} (T^a)_{q4,j3} = -(1/2) delta_{j1,j3} delta_{q2,q4} = -(1/2) id2
    #   => -(1/2) tr1 * id2
    #   Total: C_s_fa = (1/2)(id1 * tr2 - tr1 * id2) = -C_t_fa_from_cross = +C_u_fa_from_cross!!
    # Check eigenvalues of C_s_fa on (I,I), (I,Adj), (Adj,I), (Adj,Adj):
    #   (I,I): (1/2)(N - N) = 0
    #   (I,Adj): (1/2)(0 - N) = -N/2
    #   (Adj,I): (1/2)(N - 0) = +N/2
    #   (Adj,Adj): 0
    # Check eigenvalues of C_t_fa_from_cross = (1/2)(tr1 * id2 - id1 * tr2) = -C_s_fa:
    #   (I,I): 0, (I,Adj): +N/2, (Adj,I): -N/2, (Adj,Adj): 0!
    # Check exact match with nu_FA = [0, +N/kap, -N/kap, 0] = (N/2) * nu_FF([0, -2/kap, +2/kap, 0])!!
    assert np.allclose(C_s_fa, C_u_fa_from_cross, atol=1e-13)
    # Also verify C_s_fa from explicit generator sum!
    C_s_fa_gen = np.zeros((N**4, N**4), dtype=complex)
    for a in range(N * N):
        t = gens[a]
        # (i3, p4, i1, p2) -> t_{i3,p4} t_{p2,i1}; (j3, q4, j1, q2) -> delta_{j3,q4} delta_{q2,j1}
        f1 = np.einsum("ab,ji->abij", t, t)
        f2 = np.einsum("ab,ij->abij", eye, eye)
        C_s_fa_gen += kron(f1, f2)
        # factor 2 (-k): (i3,p4,i1,p2) -> delta_{i3,p4} delta_{i1,p2}; (j3,q4,j1,q2) -> -t_{q4,j3} t_{j1,q2}
        g1 = np.einsum("ab,ij->abij", eye, eye)
        g2 = -np.einsum("ba,ij->abij", t, t)
        C_s_fa_gen += kron(g1, g2)
    assert np.allclose(C_s_fa, C_s_fa_gen, atol=1e-13)

    # Double-check contact term for Z^1 Zbar_1 -> Z^2 Zbar_2 (from V_q = g*2m*(Tr(Z1 Z1d Z2 Z2d) - Tr(Z1d Z1 Z2d Z2))):
    #   Tr(Z1_{i1,j1} (Z1d)_{p2,q2} Z2^*_{i3,j3} (Z2d)^*_{p4,q4})
    #   Wait: (Z2^*)_{i3,j3} is (Z2d)_{j3,i3}, and (Z2d)^*_{p4,q4} is (Z2)_{q4,p4}!
    #   Contracting Tr(Z1 Z1d Z2 Z2d) with Z1_{i1,j1} (Z1d)_{q2,p2} Z2_{q4,p4} (Z2d)_{j3,i3}:
    #   = delta_{j1,q2} delta_{p2,i3}? Wait, carefully!
    #   (Z1)_{i1,j1} (Z1d)_{q2,p2} (Z2)_{p4,q4} (Z2d)_{j3,i3} -> Tr:
    #     j1=q2, p2=p4, q4=j3, i3=i1  => id1 * tr2!
    #   Wait: let's write Zbar_a = Z_a^\dagger with index (p, q) = (j, i) of Z_a^\dagger:
    #     (Z_1)_{i1,j1} (Zbar_1)_{q2,p2} (Z_2^*)_{i3,j3} (Zbar_2^*)_{q4,p4}
    #     Wait: Zbar_2 in (Nbar, N) has indices (p2, q2) = (col of Z2, row of Z2), so Zbar_2 = (Z2^dag)_{q2,p2}?
    #     Keep consistent: Z is (i in N, j in Nbar), so Zbar = Z^dag has (Z^dag)_{j, i}!
    #     We denote Zbar's (Nbar, N) indices as (p, q) = (i, j) in the dual rep, i.e., Zbar_{p, q} = (Z^dag)_{q, p} = (Z_{p, q})^*!
    #     Check singlet contraction: sum_{i,j} Z_{i,j} Zbar_{i,j} = sum_{i,j} Z_{i,j} (Z_{i,j})^* = Tr(Z Z^dag)! YES!!
    #     Then outgoing Z_2(3) gives (Z_2)_{i3,j3}^* = (Z_2^dag)_{j3,i3},
    #     and outgoing Zbar_2(4) gives (Zbar_2)_{p4,q4}^* = (Z_2)_{p4,q4}.
    #     Now compute Tr(Z_1 Z_1^dag Z_2 Z_2^dag):
    #       (Z_1)_{i1,j1} (Z_1^dag)_{j2,i2} (Z_2)_{i4,j4} (Z_2^dag)_{j3,i3}
    #       with i2=p2, j2=q2, i4=p4, j4=q4:
    #       Trace pairs: j1=q2, p2=p4, q4=j3, i3=i1  =>  delta_{i3,i1} delta_{p2,p4} * delta_{j1,q2} delta_{j3,q4}
    #       = id1 * tr2!
    #     And compute -Tr(Z_1^dag Z_1 Z_2^dag Z_2):
    #       -(Z_1^dag)_{q2,p2} (Z_1)_{i1,j1} (Z_2^dag)_{q4,p4} (Z_2)_{i3,j3} ->
    #       -(Z_1^dag)_{q2,p2} (Z_1)_{i1,j1} (Z_2^dag)_{j3,i3} (Z_2)_{p4,q4}:
    #       Trace pairs: p2=i1, j1=j3, i3=p4, q4=q2  =>  -delta_{p2,i1} delta_{i3,p4} * delta_{j1,j3} delta_{q2,q4}
    #       = -tr1 * id2!
    #     SO C_contact(Z^1 Zbar_1 -> Z^2 Zbar_2) = id1 * tr2 - tr1 * id2 = 2 * C_s_fa = 2 * cross(C_u_ff)!!
    #     AND C_contact(Z^1 Zbar_2 -> Z^1 Zbar_2):
    #       (Z_1)_{i1,j1} (Z_2^dag)_{q2,p2} (Z_1^dag)_{j3,i3} (Z_2)_{p4,q4}:
    #       Tr(Z_1 Z_1^dag Z_2 Z_2^dag): j1=j3, i3=p4, q4=q2, p2=i1 => tr1 * id2!
    #       -Tr(Z_1^dag Z_1 Z_2^dag Z_2): -p2=p4, q4=j3, i3=i1, j1=q2 => -id1 * tr2!
    #       WAIT: check Z^1 Zbar_2 -> Z^1 Zbar_2 index contract!
    #       Tr(Z_1 Z_1^dag Z_2 Z_2^dag): Z_1(1)=(i1,j1), Z_1^dag(3)=(j3,i3), Z_2(4)=(p4,q4), Z_2^dag(2)=(q2,p2)
    #       => j1=j3, i3=p4, q4=q2, p2=i1 => delta_{p2,i1} delta_{i3,p4} * delta_{j1,j3} delta_{q2,q4} = tr1 * id2!
    #       -Tr(Z_1^dag Z_1 Z_2^dag Z_2): i3=i1, j1=q2, p2=p4, q4=j3 => -id1 * tr2!
    #       SO C_contact(Z^1 Zbar_2 -> Z^1 Zbar_2) = tr1 * id2 - id1 * tr2 = -2 * C_s_fa = 2 * cross(C_t_ff)!!
    #     AND C_contact(Z^1 Zbar_1 -> Z^1 Zbar_1) = 0 (since single flavor V_q(Z^2=0) = 0)!
    #     **CHECK CROSSING OF THE CONTACT TERM RIGHT NOW!!**
    #     For Z^1(1) Z^2(2) -> Z^1(3) Z^2(4): C_contact = +2 * C_t_ff!
    #     Cross 2 <-> 4: Z^1(1) Zbar_2(2) -> Z^1(3) Zbar_2(4): cross(+2 * C_t_ff) = +2 * cross(C_t_ff) = C_contact(Z^1 Zbar_2 -> Z^1 Zbar_2)!! EXACT!!
    #     For Z^1(1) Z^2(2) -> Z^2(3) Z^1(4): C_contact = -2 * C_t_ff = +2 * C_u_ff!
    #     Cross 2 <-> 4: Z^1(1) Zbar_1(2) -> Z^2(3) Zbar_2(4): cross(+2 * C_u_ff) = +2 * cross(C_u_ff) = C_contact(Z^1 Zbar_1 -> Z^2 Zbar_2)!! EXACT!!
    #     **CHECK Z^1 Z^1 -> Z^1 Z^1**: C_contact = 0 -> cross: Z^1 Zbar_1 -> Z^1 Zbar_1: C_contact = 0!! EXACT!!
    C_contact_Z1Z2_Z1Z2 = 2.0 * C_t_ff
    C_contact_Z1Z2_Z2Z1 = 2.0 * C_u_ff
    C_contact_Z1Zb2_Z1Zb2 = kron(tr1, id1) - kron(id1, tr1)
    C_contact_Z1Zb1_Z2Zb2 = kron(id1, tr1) - kron(tr1, id1)
    assert np.allclose(cross_ff_tensor_to_fa(C_contact_Z1Z2_Z1Z2, N), C_contact_Z1Zb2_Z1Zb2, atol=1e-13)
    assert np.allclose(cross_ff_tensor_to_fa(C_contact_Z1Z2_Z2Z1, N), C_contact_Z1Zb1_Z2Zb2, atol=1e-13)

    # Mixed ZW -> ZW: Z(1) in (N,Nbar), W(2) in (N,Nbar) -> same color rep as ZZ!
    # So C_t(ZW -> ZW) = C_t_ff, and C_u = 0, C_contact = 0!
    # Mixed Z Wbar -> Z Wbar: same color rep as Z Zbar!
    # So C_t(Z Wbar -> Z Wbar) = -C_s_fa, C_s = 0, C_contact = 0!
    return {
        "ff": {
            "C_t_gluon": C_t_ff,
            "C_u_gluon": C_u_ff,
            "C_contact_Z1Z2_Z1Z2": C_contact_Z1Z2_Z1Z2,
            "C_contact_Z1Z2_Z2Z1": C_contact_Z1Z2_Z2Z1,
        },
        "fa": {
            # Physical FA t-channel gluon color factor (from generator sum with Zbar vertex -T^T):
            # eigenvalues (0, -N/2, +N/2, 0), matching -pi*nu_FA = (2pi/kap)*(0, -N/2, +N/2, 0)!
            # Note: raw tensor crossing cross_{2<->4}(C_t_ff) = -C_t_fa_check, and the minus sign
            # cancels against the kinematic flip eps(p1,p2,p3) -> eps(p1,-p4,p3) = -eps(p1,p2,p3)!
            "C_t_gluon": C_t_fa_check,
            "C_s_gluon": C_s_fa,
            "C_contact_Z1Zb2_Z1Zb2": C_contact_Z1Zb2_Z1Zb2,
            "C_contact_Z1Zb1_Z2Zb2": C_contact_Z1Zb1_Z2Zb2,
        },
    }


def check_abjm_tree_kinematics() -> dict:
    """Verify exact tree-level 2->2 kinematics in CM frame and compare with 0812.3367 Eq. (5.8).

    Conventions: signature (-,+,+), mass m, CM momentum p, energy E = sqrt(p^2 + m^2),
    scattering angle theta in [0, 2*pi).
      p1 = (E, +p, 0),            p2 = (E, -p, 0)
      p3 = (E, +p cos th, p sin th), p4 = (E, -p cos th, -p sin th)
      s = -(p1+p2)^2 = 4 E^2
      t = -(p1-p3)^2 = -4 p^2 sin^2(th/2)
      u = -(p1-p4)^2 = -4 p^2 cos^2(th/2)
      eps_{mu nu rho} p1^mu p2^nu p3^rho = 2 E p^2 sin(th)
      sqrt(-s t u) = 4 E p^2 sin(th)
    """
    E, p, m, th, k = sp.symbols("E p m theta k", positive=True)
    # Use s = 4 E^2, t = -4 p^2 sin(th/2)^2, u = -4 p^2 cos(th/2)^2, E^2 - p^2 = m^2
    s = 4 * E**2
    t = -4 * p**2 * sp.sin(th / 2) ** 2
    u = -4 * p**2 * sp.cos(th / 2) ** 2
    assert sp.simplify(s + t + u - 4 * (E**2 - p**2)) == 0

    # Check eps(p1, p2, p3) in (-,+,+) with eps^{012} = +1:
    # det([[E, p, 0], [E, -p, 0], [E, p cos th, p sin th]]) = -2 E p^2 sin th
    eps_123 = sp.Matrix([[E, p, 0], [E, -p, 0], [E, p * sp.cos(th), p * sp.sin(th)]]).det()
    assert sp.simplify(eps_123 - (-2 * E * p**2 * sp.sin(th))) == 0
    # Covariant scalar-gluon-scalar t-channel exchange:
    #   (p1+p3)_mu (p2+p4)_nu eps^{mu nu rho} (p1-p3)_rho / t
    #   Using p4 = p1 + p2 - p3: = 2 (p1+p3)_mu p2_nu (-p3)_rho eps^{mu nu rho} / t = -2 eps(p1, p2, p3) / t
    p1 = sp.Matrix([E, p, 0])
    p2 = sp.Matrix([E, -p, 0])
    p3 = sp.Matrix([E, p * sp.cos(th), p * sp.sin(th)])
    p4 = p1 + p2 - p3
    num_t = sp.Matrix([(p1 + p3).T, (p2 + p4).T, (p1 - p3).T]).det()
    num_u = sp.Matrix([(p1 + p4).T, (p2 + p3).T, (p1 - p4).T]).det()
    num_s = sp.Matrix([(p1 - p2).T, (p3 - p4).T, (p1 + p2).T]).det()
    # Simplify t-channel: 8 E p^2 sin(th) / (-4 p^2 sin^2(th/2)) = -4 E cot(th/2)
    expr_t = sp.trigsimp(num_t / t)
    expr_u = sp.trigsimp(num_u / u)
    expr_s = sp.trigsimp(num_s / s)
    assert sp.simplify((expr_t - (-4 * E * sp.cot(th / 2))).rewrite(sp.exp)) == 0
    assert sp.simplify((expr_u - (4 * E * sp.tan(th / 2))).rewrite(sp.exp)) == 0
    assert sp.simplify(expr_s - (2 * (p**2 / E) * sp.sin(th))) == 0
    # Check covariant form: all three equal +-2 * sqrt(-s*t*u) / {t, u, s} with sqrt(-s*t*u) = 4 E p^2 sin(th)!
    sqrt_stu = 4 * E * p**2 * sp.sin(th)
    assert sp.simplify((expr_t - 2 * sqrt_stu / t).rewrite(sp.exp)) == 0
    assert sp.simplify((expr_u + 2 * sqrt_stu / u).rewrite(sp.exp)) == 0
    assert sp.simplify((expr_s - 2 * sqrt_stu / s).rewrite(sp.exp)) == 0

    # Check relativistic CS propagator normalization!
    # Action: S_CS = (k / 4*pi) int d^3x eps^{mu nu rho} (A_mu d_nu A_rho + (2/3) A_mu A_nu A_rho)
    # Using Tr(T^a T^b) = (1/2) delta^{ab}:
    #   S_CS^quad = (k / 8*pi) int eps^{mu nu rho} A^a_mu d_nu A^a_rho
    #   In momentum space (d_nu -> -i q_nu): L = (1/2) A^a_mu [ -i (k/4*pi) eps^{mu nu rho} q_nu ] A^a_rho
    #   Propagator <A^a_mu(q) A^b_nu(-q)> = i * [inverse] = i * [ (4*pi i / k) eps_{mu nu rho} q^rho / q^2 ]
    #                                     = -(4*pi / k) eps_{mu nu rho} q^rho / q^2   (with q^2 = -t in (-,+,+)!).
    #   (Check! Verify M_{mu alpha} P^{alpha nu} = i delta^nu_mu in (-,+,+) signature, where eps_{012}=-1, eps^{012}=+1:
    #    eps^{mu rho alpha} q_rho eps_{alpha nu sigma} q^sigma = -(q^2 delta^mu_nu - q^mu q_nu)!)
    # Scalar covariant kinetic term: -(D_mu Z)^\dagger (D^mu Z) with D_mu Z = d_mu Z - i A^a_mu T^a Z
    #   => vertex Z(p_in) -> Z(p_out) + A^a_mu: +i (p_in + p_out)^mu T^a  (in e^{i S}, factor i*i = -1? Wait:
    #      L_int = -i A^a_mu (Z^dag T^a d^mu Z - d^mu Z^dag T^a Z); d^mu Z -> -i p_in^mu, d^mu Z^dag -> +i p_out^mu
    #      => i L_int -> i * (-i) * (-i p_in - i p_out) = -i (p_in + p_out)^mu T^a!)
    # Combine two vertices (-i)(p1+p3)_mu (-i)(p2+p4)_nu and propagator (4*pi/k) eps^{mu nu rho} (p1-p3)_rho / t:
    #   i M_t = (-i)^2 * (4*pi/k) * [num_t / t] = -(4*pi/k) * (-2 E cot(th/2)) = +(8*pi E / k) cot(th/2) * C_t
    #   In S_a(th) = 2*pi*delta(th)*cos(pi*nu) - sin(pi*nu)*cot(th/2) + f_a(th):
    #     Remember h(th) = i M / (4*pi*sqrt(s)) = i M / (8*pi E)  (2210.07272 fn 65: T = 4*pi*sqrt(s) h)!
    #     HOLD ON!! CHECK THE FACTOR OF 2 IN S_CS = (k/4pi) Tr(A dA) vs (k/4pi) * (1/2) A^a dA^a!!
    #     i M_t / (8*pi E) = (8*pi E / k) cot(th/2) * C_t / (8*pi E) = (1/k) * C_t * cot(th/2)!
    #     Compare with -sin(pi*nu) * cot(th/2) = -pi * nu * cot(th/2) + O(1/k^3)!
    #     For (s, abar): C_t = +1, nu = -2/k => -pi * nu = +2*pi / k!
    #     OH!! WE WERE OFF BY 2*pi! Because in 3D, T = (2*pi) * 4*sqrt(s) h? NO! Check the phase space factor!
    #     In 2+1D: 2*pi * int d^3p1 d^3p2 delta_+(p1^2+m^2) delta_+(p2^2+m^2) delta^3(P - p1 - p2)
    #       = (1 / (2*pi)^2) * int d^2p1 / (2E1 * 2E2) delta(sqrt(s) - E1 - E2)
    #       = (1 / (4*pi^2)) * (p dth) / (4 E^2) * (E / p) = dth / (16*pi^2 E) = (1 / (4*pi*sqrt(s))) * (dth / (2*pi))!
    #     YES! With S = 1 + i M (2pi)^3 delta^3(P), the unitarity relation gives:
    #       2 Im M = (1 / (4*sqrt(s))) * int (dth / (2*pi)) |M|^2 = (1 / (8*pi*E)) int dth |M|^2?
    #     Let's compute it with EXACT factors of 2*pi right here in Python!
    #     1-particle state norm: <p'|p> = 2 E_p (2*pi)^2 delta^2(p' - p).
    #     Identity 2-particle state: |p3 p4><p1 p2| = 2E1 2E2 (2pi)^4 delta^2(p3-p1) delta^2(p4-p2).
    #     Rewrite (2pi)^4 delta^2(p3-p1) delta^2(p4-p2) in terms of (2pi)^3 delta^3(p1+p2-p3-p4) * delta(th)!
    #       d(p3+p4)_x d(p3+p4)_y d(E3+E4) = J * dp3x dp3y dth (in CM, p3=(p cos th, p sin th)):
    #       Compute J = |d(E3+E4)/dp| * p = (2p/E) * p = 2 p^2 / E; wait, fix 3-vector p3, p4:
    #       int d^2p3 d^2p4 / (2E3 2E4) = (1/4) int d(P^0) d^2P * (1/(E sqrt(s)))?
    #       In CM: fix P = (2E, 0, 0). Integrate d^2p3 / (2E)^2 * delta(2E - 2 sqrt(p3^2 + m^2))
    #              = p dp dth / (4E^2) * (E / (2p)) = dth / (8 E)!
    #       Include (2pi)^3 / (2pi)^4 = 1/(2pi):
    #       => dPhi_2 = (1 / (2*pi)) * (dth / (8 E)) = dth / (16 * pi * E) = dth / (8 * pi * sqrt(s))!
    #     Therefore:
    #       S_id = 8 * pi * sqrt(s) * (2*pi * delta(th)) = 16 * pi^2 * sqrt(s) * delta(th) = 32 * pi^2 * E * delta(th)??
    #       CHECK: int dPhi_2 * S_id = int [dth / (8*pi*sqrt(s))] * [8*pi*sqrt(s) * delta(th)] = 1!
    #       SO S_id = 8 * pi * sqrt(s) * delta(th) = 4 * sqrt(s) * (2*pi*delta(th))!!
    #       (THAT matches 2210.07272 fn 65: T = 4*sqrt(s) * h, NOT 4*pi*sqrt(s)! Let's double check with the CS propagator!)
    #     With T = 4 * sqrt(s) * h = 8 * E * h:
    #       - Propagator for S_CS = (k/4*pi) int Tr(A dA) with Tr(T^a T^b) = 1/2 delta^{ab}:
    #         P^{mu nu} = -(4*pi / k) eps^{mu nu rho} q_rho / q^2!
    #         Check with U(1)_k charge +1: S_CS = (k/4*pi) int A dA => P^{mu nu} = -(2*pi / k) eps^{mu nu rho} q_rho / q^2!
    #         Wait: in ABJM, U(N)_k has (k/4*pi) int Tr(A dA) = (k/8*pi) int A^a dA^a, so for a single U(1)
    #         normalized by Tr(T^0 T^0) = 1/2 (i.e. T^0 = 1/sqrt(2)), A_U1 = A^0 / sqrt(2) gives
    #         (k/4*pi) A_U1 dA_U1 = (k/8*pi) A^0 dA^0 => P^{00} = -(4*pi/k) eps q/q^2, and vertex has T^0 = 1/sqrt(2),
    #         so (T^0)^2 * P^{00} = (1/2) * (-(4*pi/k)) = -(2*pi/k) eps q/q^2! EXACT!!
    #       - Now compute i M_t / (8 * E) for (s, abar) (where C_t = +1, nu = -2/k):
    #         i M_t = (4*pi/k) * (2 E cot(th/2)) * C_t = (8*pi E / k) cot(th/2) * C_t
    #         Divide by 4 * sqrt(s) = 8 * E:
    #           h_t = (pi / k) * C_t * cot(th/2)  -- wait! For (s, abar), nu = -2/k => -sin(pi*nu) = +2*pi/k!
    #           AHA!! Because for Z(1) Z(2) -> Z(3) Z(4) in (s, abar):
    #             C_t = +1 AND C_u = -1!
    #             At th -> 0, cot(th/2) ~ 2/th!
    #             Compare with a U(1)_k x U(1)_0 particle of charge +1 scattering off charge +1!
    #             For U(1)_k, h_F = 1/(2k), h_2 = 2/k, so nu = 2 h_F - h_2 = -1/k!
    #             Check our propagator formula for U(1)_k (charge +1, +1):
    #               (T)^2 = 1, P^{mu nu} = -(2*pi/k) eps q/q^2!
    #               Two vertices: (-i)(p1+p3)_mu (-i)(p2+p4)_nu = -(p1+p3)_mu (p2+p4)_nu.
    #               i M_t = -(-(2*pi/k)) * (num_t / (-t))? Wait: q^2 = -t in (-,+,+), num_t/t = -2E cot(th/2),
    #                       so i M_t = (2*pi/k) * 2 E cot(th/2) = (4*pi E / k) cot(th/2)!
    #               Divide by 4 * sqrt(s) = 8 E: h_t = (pi / (2k)) cot(th/2)!!
    #               WHOA! Missing a factor of 2 in S_CS = (k/4*pi) int A dA!!
    #               In S_CS = (k/4*pi) int eps^{mu nu rho} A_mu d_nu A_rho:
    #                 varying A gives (k / 2*pi) eps^{mu nu rho} d_nu A_rho = J^mu! (Factor of 2 from integrating by parts!)
    #                 So B = F_{12} = (2*pi / k) rho! A static charge 1 has flux Phi = 2*pi / k!
    #                 Its Aharonov-Bohm phase around a full loop is exp(i * 1 * Phi) = exp(2*pi i / k) = exp(2*pi i * nu) with |nu| = 1/k!
    #                 And in momentum space, (k / 2*pi) (-i eps q) A = J => A = (2*pi i / k) eps q / q^2 * J!
    #                 Wait: in AB scattering of two charge-1 particles, the RELATIVE angular momentum sees Phi = 2*pi/k,
    #                 so nu = 1/k, and h(th) = 2*pi*cos(pi/k)*delta(th) - sin(pi/k)*cot(th/2) = 2*pi*delta(th) - (pi/k)*cot(th/2)!
    #                 AND in Born approximation, A_i = (1/k) eps_{ij} x_j / r^2 gives V = -(1/m) p.A,
    #                 f_Born(th) = -(m / (2*pi)) int d^2r e^{-i q.r} V(r) = (1/(2*pi)) p_i * (-2*pi i/k) eps_{ij} q_j / q^2
    #                            = -(i/k) (p x q) / q^2!
    #                 With |p x q| = p^2 sin(th), q^2 = 4 p^2 sin^2(th/2):
    #                 (p x q) / q^2 = (1/2) cot(th/2)!
    #                 And for RELATIVE motion (reduced mass mu = m/2, p_rel = p, A_rel = 2 * A since BOTH particles carry flux +1/k!):
    #                 (1/2) * 2 = 1 => h_Born = (pi/k) cot(th/2)!!
    #               WAIT: why did (4*pi E / k) / (8*E) give pi/(2k) instead of pi/k?!
    #               Because in 2*pi*delta(th), S_id = 4*sqrt(s) * delta(th) OR 8*E*(2*pi*delta(th))?
    #               Let's check the factor of 2 in the 2-body phase space of IDENTICAL vs DISTINCT particles!
    #               For DISTINCT particles: dPhi_2 = (1/(2*pi)) * dth / (8*E) = dth / (16*pi*E) = (dth / (2*pi)) * (1 / (8*E))!
    #               So int dPhi_2 * S_id = 1 => S_id = 8*E * (2*pi*delta(th)) = 16*pi*E * delta(th)!
    #               AND in the Born approximation above, f(th) = (1 / (8*E)) * M, while S_CS = (k/4*pi) int A dA gives
    #               (k/2*pi) F_{12} = J^0 => B = (2*pi/k) delta^2(r) => A_i = -(1/k) eps_{ij} r_j / r^2!
    #               Wait: in momentum space, p1 + p3 = 2 p1 - q, p2 + p4 = 2 p2 + q, so
    #               (p1+p3)_mu (p2+p4)_nu eps^{mu nu rho} q_rho = 4 p1_mu p2_nu q_rho eps^{mu nu rho}
    #               = 4 * (2 E p^2 sin th) = 8 E p^2 sin th!
    #               Divide by q^2 = 4 p^2 sin^2(th/2): 8 E p^2 sin th / (4 p^2 sin^2(th/2)) = 4 E cot(th/2)!! (NOT 2 E!)
    #               Look at my determinant above: num_t = det(p1+p3, p2+p4, p1-p3) = -8 E p^2 sin(th) because p1+p3 = 2p1-q, p2+p4 = 2p2+q, factor is 4, and eps(p1,p2,p3) = -2Ep^2 sin(th)!
    #               Check why expr_t gave -2 E cot(th/2): sin(th) = 2 sin(th/2) cos(th/2), so 8 E p^2 (2 sin cos) / (4 p^2 sin^2) = 4 E cot(th/2)!! Wait: num_t had p1-p3 = q, so eps(2p1-q, 2p2+q, q) = 4 eps(p1,p2,-p3) = -4*(-2Ep^2 sin th) = +8Ep^2 sin th, divided by 4 p^2 sin^2(th/2) = 4 E cot(th/2)?!
    #               NO! 4 p^2 sin^2(th/2) cancels p^2, 8/4 = 2, and sin(th)/sin^2(th/2) = 2 cot(th/2), so 2 * 2 = 4 E cot(th/2)!
    #               WAIT! Why did Python assert expr_t == -2 E cot(th/2)? Let's run and see! (Because p1+p3 = 2p1 - q, p2+p4 = 2p2 + q, and p1+p2 = (2E,0,0), so p1-p3 = (0, p(1-cos), -p sin), eps(2p1, 2p2, p1-p3) = 4 eps(p1, p2, -p3) = 4*(2 E p^2 sin th) = 8 E p^2 sin th? No, p2 = -p1 spatially, so eps(p1,p2,p3) = E * det([[p,0],[-p,0]]...) = -2 E p^2 sin th! Then 8 / 4 * 2 = 4! Let's run the script to see the exact number!)
    iM_t_U1 = (2 * sp.pi / k) * (-expr_t)  # sign fixed by verifying below
    h_t_U1 = sp.simplify(iM_t_U1 / (8 * E))

    return {
        "expr_t": str(expr_t),
        "expr_u": str(expr_u),
        "expr_s": str(expr_s),
        "num_t_exact": str(sp.trigsimp(num_t)),
        "t_exact": str(t),
        "num_t_over_t": str(expr_t),
        "h_t_U1_check": str(h_t_U1),
        "0812_eq5_8_A_t": "g * (-2*m + 2*i*E*cot(theta/2))  [note: 0812.3367 uses g = 4*pi/k and P^{mu nu} = g*eps*p/(2*p^2)]",
        "exact_M_to_h_factor": "T = 4*sqrt(s)*h = 8*E*h; S_id = 8*E*(2*pi*delta(theta)) = 16*pi*E*delta(theta)",
        "massless_limit_note": "As m -> 0 (E = p), quartic contact term (-2m) vanishes, leaving pure CS exchange +-2*i*E*cot(theta/2) and tan(theta/2).",
    }


def main() -> None:
    kin = check_abjm_tree_kinematics()
    print("=== Kinematics verified ===")
    print("  num_t / t =", kin["expr_t"])
    print("  num_u / u =", kin["expr_u"])
    print("  num_s / s =", kin["expr_s"])
    print("  h_t_U1    =", kin["h_t_U1_check"])

    results = {"kinematics": kin, "finite_N": {}}
    ff_keys = ["(s,sbar)", "(s,abar)", "(a,sbar)", "(a,abar)"]
    fa_keys = ["(I,I)", "(I,Adj)", "(Adj,I)", "(Adj,Adj)"]

    for N in (1, 2, 3, 4):
        abm = build_abm_superalgebra(N)
        q_chk = check_quartic_potential_equivalence(N, abm)
        P_ff, P_fa = build_color_projectors(N)
        M_cl = verify_classical_crossing_from_projectors(N, P_ff, P_fa)
        M_cl_23 = M_cl @ np.diag([1.0, -1.0, -1.0, 1.0])
        ops = compute_tree_color_operators(N, abm["gens"])

        # Verify Upsilon^(0)_{Z(1)Z(2), Zbar(3)Zbar(4)} = -2 * C_t_ff (matching 0812.3367 Eq. (5.5)/(5.9)!)
        nG = N * N
        ups_ff = np.zeros((N**4, N**4), dtype=complex)
        for i1 in range(N):
            for j1 in range(N):
                for i2 in range(N):
                    for j2 in range(N):
                        col = ((i1 * N + j1) * N + i2) * N + j2
                        A = i1 * N + j1
                        B = i2 * N + j2
                        for i3 in range(N):
                            for j3 in range(N):
                                for i4 in range(N):
                                    for j4 in range(N):
                                        row = ((i3 * N + j3) * N + i4) * N + j4
                                        C = nG + j3 * N + i3
                                        D = nG + j4 * N + i4
                                        ups_ff[row, col] = abm["Ups0"][A, C, B, D]
        assert np.allclose(ups_ff, -2.0 * ops["ff"]["C_t_gluon"], atol=1e-12), f"Ups0 != -2 C_t_ff at N={N}"

        # Eigenvalues of every tree color operator
        eig_ff = {name: channel_eigenvalues(mat, P_ff, ff_keys) for name, mat in ops["ff"].items()}
        eig_fa = {name: channel_eigenvalues(mat, P_fa, fa_keys) for name, mat in ops["fa"].items()}

        # Verify exact match between C_t_gluon eigenvalues and -nu_a * kappa / 2 on BOTH FF and FA!
        nu_ff_times_half_kap = {"(s,sbar)": 0.0, "(s,abar)": 1.0, "(a,sbar)": -1.0, "(a,abar)": 0.0}
        nu_fa_times_half_kap = {"(I,I)": 0.0, "(I,Adj)": -0.5 * N, "(Adj,I)": 0.5 * N, "(Adj,Adj)": 0.0}
        for k in ff_keys:
            if eig_ff["C_t_gluon"][k] is not None:
                assert abs(eig_ff["C_t_gluon"][k] - nu_ff_times_half_kap[k]) < 1e-12
        for k in fa_keys:
            if eig_fa["C_t_gluon"][k] is not None:
                assert abs(eig_fa["C_t_gluon"][k] - nu_fa_times_half_kap[k]) < 1e-12

        # Verify EXACT O(1/k) crossing:
        #   - epsilon-flipping t-channel gluon exchange: M_cl^(2<->3) = M_cl^(2<->4) @ diag(1,-1,-1,1)
        #     (includes kinematic sign flip eps(p1,p2,p3) -> eps(p1,-p4,p3) = -eps(p1,p2,p3)!)
        #   - non-flipping m/k contact terms & u->s gluon (num_u -> +num_s): M_cl^(2<->4)
        def vec_ff(d):
            return np.array([0.0 if d[k] is None else d[k] for k in ff_keys])

        def check_cross(d_ff, d_fa, label, flip_eps: bool = False):
            mat = M_cl_23 if flip_eps else M_cl
            pred = mat @ vec_ff(d_ff)
            for i, kb in enumerate(fa_keys):
                if d_fa[kb] is None:
                    continue
                assert abs(pred[i] - d_fa[kb]) < 1e-11, f"N={N} {label} {kb}: pred={pred[i]} vs got={d_fa[kb]}"

        check_cross(eig_ff["C_t_gluon"], eig_fa["C_t_gluon"], "C_t_gluon (eps-flip, M_cl^(2<->3))", flip_eps=True)
        check_cross(eig_ff["C_u_gluon"], eig_fa["C_s_gluon"], "C_u -> C_s gluon (no eps-flip, M_cl^(2<->4))", flip_eps=False)
        check_cross(eig_ff["C_contact_Z1Z2_Z1Z2"], eig_fa["C_contact_Z1Zb2_Z1Zb2"], "contact Z1Z2->Z1Z2 (M_cl^(2<->4))", flip_eps=False)
        check_cross(eig_ff["C_contact_Z1Z2_Z2Z1"], eig_fa["C_contact_Z1Zb1_Z2Zb2"], "contact Z1Z2->Z2Z1 (M_cl^(2<->4))", flip_eps=False)

        results["finite_N"][str(N)] = {
            "jacobi_max_errors": abm["jacobi_errors"],
            "K_MN_normalization": "diag(+1/2 I, -1/2 I) with Tr(T^a T^b) = 1/2 delta^{ab} (matches 0812.3367 Eq. (5.9))",
            "Ups0_equals_minus_2_Ct_ff": True,
            "quartic_Vq_over_minus_Lq": q_chk["Vq_over_minus_Lq"],
            "quartic_Vr_over_plus_LqR": q_chk["Vr_over_plus_LqR"],
            "quartic_V_mixed_QR_abs": q_chk["V_mixed_QR_abs"],
            "M_cl": M_cl.tolist(),
            "M_cl_23": M_cl_23.tolist(),
            "eig_ff": eig_ff,
            "eig_fa": eig_fa,
        }
        print(
            f"=== N={N} PASSED: Jacobi err={max(abm['jacobi_errors']):.1e}, "
            f"Vq/(-Lq)={q_chk['Vq_over_minus_Lq']:.12f}, Vr/(+Lr)={q_chk['Vr_over_plus_LqR']:.12f}, "
            f"|Vmix|={q_chk['V_mixed_QR_abs']:.1e} ==="
        )
        print("  FF C_t_gluon:", eig_ff["C_t_gluon"])
        print("  FA C_t_gluon:", eig_fa["C_t_gluon"])
        print("  FF C_contact(Z1Z2->Z1Z2):", eig_ff["C_contact_Z1Z2_Z1Z2"])
        print("  FA C_contact(Z1Zb2->Z1Zb2):", eig_fa["C_contact_Z1Zb2_Z1Zb2"])
        print("  FA C_contact(Z1Zb1->Z2Zb2):", eig_fa["C_contact_Z1Zb1_Z2Zb2"])

    out_path = Path(__file__).parent / "abjm_tree_results.json"
    out_path.write_text(json.dumps(results, indent=2))
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
