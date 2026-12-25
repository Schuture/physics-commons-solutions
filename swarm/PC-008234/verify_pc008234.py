#!/usr/bin/env python3
"""
Self-contained verification script for PC-008234:
Late-time signals and linear operator entanglement in a semi-ergodic
tri-unitary qubit circuit (explicit Gaussian-rational non-Clifford family).

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-008234/verify_pc008234.py
"""
import itertools
import json
import math
import os
import time
import numpy as np
import scipy.linalg

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
PAULIS = [I2, X, Y, Z]
SWAP = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=complex)
iSWAP = np.array([[1, 0, 0, 0], [0, 0, -1j, 0], [0, -1j, 0, 0], [0, 0, 0, 1]], dtype=complex)
H2 = np.array([[1.0, 1.0], [1.0, -1.0]]) / np.sqrt(2.0)

# Exact Gaussian-rational SU(2) matrix: v_- = exp(-i psi Z / 2) exp(-i theta Y / 2)
# with cos(theta) = cos(psi) = 3/5, sin(theta) = sin(psi) = 4/5.
V_MINUS = (np.array([[2 - 1j, 0], [0, 2 + 1j]], dtype=complex)
           @ np.array([[2, -1], [1, 2]], dtype=complex)) / 5.0
R_EXACT = np.array([[12, -9, -20], [15, 20, 0], [16, -12, 15]], dtype=float) / 25.0
DZ = np.diag([-1.0, -1.0, 1.0])
PZ = np.diag([0.0, 0.0, 1.0])
PXY = np.diag([1.0, 1.0, 0.0])


def make_du(J, u1, u2, v1, v2):
    V = scipy.linalg.expm(-1j * (np.pi / 4) * (np.kron(X, X) + np.kron(Y, Y)) - 1j * J * np.kron(Z, Z))
    return np.kron(u1, u2) @ V @ np.kron(v1, v2)


def make_M0_gate(U0, U1):
    T = np.zeros((2, 2, 2, 2, 2, 2), dtype=complex)
    T[:, 0, :, :, 0, :] = U0.reshape(2, 2, 2, 2)
    T[:, 1, :, :, 1, :] = U1.reshape(2, 2, 2, 2)
    return T.reshape(8, 8)


def make_Mp_gate(D0, D1):
    T = np.zeros((2, 2, 2, 2, 2, 2), dtype=complex)
    for s, Ds in [(0, D0), (1, D1)]:
        Us = Ds @ SWAP
        T[s, :, :, :, :, s] = Us.reshape(2, 2, 2, 2).transpose(1, 0, 2, 3)
    return T.reshape(8, 8)


def triunitarity_errors(U):
    """Return max |V V^dag - I| for V in {U, U_tilde, U_breve} (2106.07686 Eq. (5))."""
    T = U.reshape(2, 2, 2, 2, 2, 2)  # (o1, o2, o3, i1, i2, i3)
    Id = np.eye(8)
    errs = {}
    for name, mat in [
        ("U", T.reshape(8, 8)),
        ("U_tilde", T.transpose(1, 2, 5, 0, 3, 4).reshape(8, 8)),
        ("U_breve", T.transpose(2, 5, 4, 1, 0, 3).reshape(8, 8)),
    ]:
        errs[name] = float(np.max(np.abs(mat @ mat.conj().T - Id)))
    return errs


def channels_pauli(U):
    """Traceless 3x3 Pauli transfer matrices in {X, Y, Z} basis for M_-, M_0, M_+."""
    Ud = U.conj().T
    mats = {}
    for name, idx_in, idx_out in [("M-", 2, 0), ("M0", 1, 1), ("M+", 0, 2)]:
        M = np.zeros((3, 3), dtype=complex)
        for j, a in enumerate(PAULIS[1:]):
            oi = [I2, I2, I2]
            oi[idx_in] = a
            ev = Ud @ np.kron(np.kron(oi[0], oi[1]), oi[2]) @ U
            for i, b in enumerate(PAULIS[1:]):
                oo = [I2, I2, I2]
                oo[idx_out] = b
                M[i, j] = np.trace(np.kron(np.kron(oo[0], oo[1]), oo[2]) @ ev) / 8.0
        mats[name] = M
    return mats


def scattering_A(U_du):
    """6x6 scattering matrix A[a', b', a, b] for a',a in {X,Y,Z}, b',b in {I,Z}."""
    Ud = U_du.conj().T
    A = np.zeros((3, 2, 3, 2), dtype=float)
    b_list = [0, 3]
    a_list = [1, 2, 3]
    for jb, b in enumerate(b_list):
        for ja, a in enumerate(a_list):
            ev = Ud @ np.kron(PAULIS[b], PAULIS[a]) @ U_du
            for ib, bb in enumerate(b_list):
                for ia, aa in enumerate(a_list):
                    A[ia, ib, ja, jb] = np.trace(np.kron(PAULIS[aa], PAULIS[bb]) @ ev).real / 4.0
    return A


def build_layer_unitary(U, L, offset):
    res = np.eye(1 << L, dtype=complex).reshape([2] * L + [1 << L])
    for x in range(offset, L, 4):
        idx = [x % L, (x + 1) % L, (x + 2) % L]
        others = [k for k in range(L) if k not in idx]
        perm = idx + others + [L]
        res_p = U @ res.transpose(perm).reshape(8, -1)
        res = res_p.reshape([2, 2, 2] + [2] * len(others) + [1 << L]).transpose(np.argsort(perm))
    return res.reshape(1 << L, 1 << L)


def embed_single(op, site, L):
    mats = [I2] * L
    mats[site] = op
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


def op_entanglement_full(O, L, LA):
    """Normalized von Neumann operator entanglement (nats) across [0..LA-1] | [LA..L-1]."""
    dA = 1 << LA
    dB = 1 << (L - LA)
    T = O.reshape([2] * L + [2] * L)
    perm = list(range(LA)) + list(range(L, L + LA)) + list(range(LA, L)) + list(range(L + LA, 2 * L))
    sv = np.linalg.svd(T.transpose(perm).reshape(dA * dA, dB * dB), compute_uv=False)
    p = sv ** 2
    p = p / p.sum()
    p = p[p > 1e-15]
    return float(-np.sum(p * np.log(p)))


def evolve_exact_subspace(A0, A1, L, tmax, sop_times, start_qpos=1, LAs=None):
    """
    Exact Heisenberg evolution of X_{2*start_qpos} under U_1=U_e, U_2=U_o, ...
    (equivalently, X_{2*(start_qpos-1)} under U_F=U_o U_e when start_qpos=1).
    Returns C_XX(t), full S_op(t), fixed-s mean S_fix(t), and Araki-Lieb diagnostics.
    """
    n = L // 2
    msol = n // 2
    num_s = 1 << n
    states = np.zeros([num_s] + [2] * msol + [3], dtype=float)
    states[(slice(None),) + (0,) * msol + (0,)] = 1.0
    pos = [(start_qpos - 1 - 2 * j) % n for j in range(msol)][::-1]
    qpos = start_qpos
    s_arr = np.arange(num_s)
    cxx = np.zeros(tmax + 1)
    cxx[0] = 1.0
    sops = {}
    sops_fix = {}
    al_diag = {}
    sops_la = {}
    for t in range(1, tmax + 1):
        for j in range(msol - 1):
            mask = ((s_arr >> pos[j]) & 1).astype(bool)
            if np.any(mask):
                sl = [mask] + [slice(None)] * (msol + 1)
                sl[j + 1] = 1
                states[tuple(sl)] *= -1.0
        sb = (s_arr >> pos[msol - 1]) & 1
        for val, Amat in [(0, A0), (1, A1)]:
            mask = sb == val
            if not np.any(mask):
                continue
            st_v = states[mask].reshape(int(mask.sum()), 1 << (msol - 1), 2, 3)
            states[mask] = np.einsum("skba,xyab->sykx", st_v, Amat).reshape([int(mask.sum())] + [2] * msol + [3])
        qpos = (qpos - 1) % n
        pos = [(p + 1) % n for p in pos]
        pos = [pos[-1]] + pos[:-1]
        if qpos == start_qpos:
            cxx[t] = float(np.mean(states[(slice(None),) + (0,) * msol + (0,)]))
        if t in sop_times:
            def calc_for_LA(LA):
                nA = LA // 2
                axes_A = [j for j in range(msol) if pos[j] < nA]
                axes_B = [j for j in range(msol) if pos[j] >= nA]
                q_in_A = qpos < nA
                (axes_A if q_in_A else axes_B).append(msol)
                dAe = (1 << sum(1 for a in axes_A if a < msol)) * (3 if q_in_A else 1)
                dBe = (1 << sum(1 for a in axes_B if a < msol)) * (1 if q_in_A else 3)
                num_sA = 1 << nA
                num_sB = 1 << (n - nA)
                st_p = states.reshape([num_sB, num_sA] + [2] * msol + [3])
                perm = [0, 1] + [2 + a for a in axes_A] + [2 + a for a in axes_B]
                tp = st_p.transpose(perm)
                M = tp.reshape(num_sB, num_sA * dAe, dBe)
                rhoA = np.einsum("bik,bjk->ij", M, M) / num_s
                ev = np.linalg.eigvalsh(rhoA)
                ev = ev[ev > 1e-15]
                SA = float(-np.sum(ev * np.log(ev)))
                Mf = tp.reshape(num_s, dAe, dBe)
                sv = np.linalg.svd(Mf, compute_uv=False)
                p = sv ** 2
                p_pos = np.where(p > 1e-15, p, 1.0)
                Sfix = float(np.mean(-np.sum(np.where(p > 1e-15, p * np.log(p_pos), 0.0), axis=1)))
                Mr = tp.reshape(num_sB, num_sA, dAe * dBe)
                rhosA = np.einsum("bik,bjk->ij", Mr, Mr) / num_s
                evs = np.linalg.eigvalsh(rhosA)
                evs = evs[evs > 1e-15]
                SsA = float(-np.sum(evs * np.log(evs)))
                S2sA = float(-np.log(np.sum(rhosA ** 2)))
                M4 = tp.reshape(num_sB, num_sA, dAe, dBe)
                rhoeA = np.einsum("bsik,bsjk->ij", M4, M4) / num_s
                eve = np.linalg.eigvalsh(rhoeA)
                eve = eve[eve > 1e-15]
                SeA = float(-np.sum(eve * np.log(eve)))
                return SA, Sfix, SsA, S2sA, SeA, dAe

            SA, Sfix, SsA, S2sA, SeA, dAe = calc_for_LA(n)
            sops[t] = SA
            sops_fix[t] = Sfix
            al_diag[t] = {
                "S_sA": SsA,
                "S2_sA": S2sA,
                "S_eA": SeA,
                "AL_lb": SsA - SeA,
                "S2_lb": S2sA - math.log(dAe),
            }
            if LAs is not None:
                sops_la[t] = {LA: calc_for_LA(LA)[0] for LA in LAs}
    return cxx, sops, sops_fix, al_diag, sops_la


def wigner_d_from_su2(u, ell):
    a, b, c, d = u[0, 0], u[0, 1], u[1, 0], u[1, 1]
    dim = 2 * ell + 1
    M = np.zeros((dim, dim), dtype=complex)
    for ip, mp in enumerate(range(-ell, ell + 1)):
        for i, m in enumerate(range(-ell, ell + 1)):
            pf = math.sqrt(
                math.factorial(ell + mp) * math.factorial(ell - mp)
                * math.factorial(ell + m) * math.factorial(ell - m)
            )
            val = 0j
            for k in range(max(0, m - mp), min(ell + m, ell - mp) + 1):
                denom = (
                    math.factorial(ell + m - k) * math.factorial(k)
                    * math.factorial(ell - mp - k) * math.factorial(k + mp - m)
                )
                val += (a ** (ell + m - k)) * (b ** k) * (c ** (k + mp - m)) * (d ** (ell - mp - k)) / denom
            M[ip, i] = pf * val
    return M


def exact_so3_cxx(R1, R2, n, m_max):
    """
    Exact (zero-MC-noise) C_XX(m * n) for P(s)=0 (via E[M^{\otimes m}])
    and P(s)=1 (via E[M1^{\otimes a} \otimes M2^{\otimes b}]) for m <= 4,
    plus exact pair-walk T_{(l1,l2)} verification.
    """
    # P(s)=0: E[M^{\otimes k}] = T_k^n applied to tensor contractions for e_1^T M^k e_1
    def avg_p0(k):
        if k == 1:
            T1 = 0.5 * (R1 + R2)
            return float(np.linalg.matrix_power(T1, n)[0, 0])
        m1, m2 = R1, R2
        for _ in range(k - 1):
            m1 = np.kron(m1, R1)
            m2 = np.kron(m2, R2)
        Tten = np.linalg.matrix_power(0.5 * (m1 + m2), n).reshape([3] * (2 * k))
        # Fix first factor's row = 0 and last factor's col = 0; contract chain c_1..c_{k-1}
        sl = [slice(None)] * (2 * k)
        sl[0] = 0
        sl[2 * k - 1] = 0
        Tsl = Tten[tuple(sl)]  # shape (3,)*(2k-2): row_1..row_{k-1}, col_0..col_{k-2}
        row_idx = list(range(k - 1))
        col_idx = list(range(k - 1))
        return float(np.einsum(Tsl, row_idx + col_idx, []))

    def avg_p1(m):
        if m == 1:
            T1 = 0.5 * (R1 + R2)
            return float(np.linalg.matrix_power(T1, n)[0, 0])
        # Even m=2k: e_1^T (M2 M1)^k e_1; odd m=2k+1: e_1^T (M2 M1)^k M1 e_1
        a = (m + 1) // 2  # count of M1
        b = m // 2        # count of M2
        m1, m2 = R1, R2
        for _ in range(a - 1):
            m1 = np.kron(m1, R1)
            m2 = np.kron(m2, R2)
        for _ in range(b):
            m1 = np.kron(m1, R2)
            m2 = np.kron(m2, R1)
        Tten = np.linalg.matrix_power(0.5 * (m1 + m2), n).reshape([3] * (2 * m))
        # Reading left-to-right: seq[idx]=0 means M1, seq[idx]=1 means M2.
        # In Tten, first `a` factors are M1, next `b` factors are M2.
        seq = ([1 if i % 2 == 0 else 0 for i in range(m)] if m % 2 == 0
               else [0 if i % 2 == 0 else 1 for i in range(m)])
        pos_m1, pos_m2 = 0, a
        sl = [slice(None)] * (2 * m)
        labels = [None] * (2 * m)
        for idx, which in enumerate(seq):
            fac = pos_m1 if which == 0 else pos_m2
            if which == 0:
                pos_m1 += 1
            else:
                pos_m2 += 1
            if idx == 0:
                sl[fac] = 0
            else:
                labels[fac] = idx - 1
            if idx == m - 1:
                sl[m + fac] = 0
            else:
                labels[m + fac] = idx
        Tsl = Tten[tuple(sl)]
        sub = [lbl for lbl in labels if lbl is not None]
        return float(np.einsum(Tsl, sub, []))

    out = {}
    for m in range(1, m_max + 1):
        p0 = avg_p0(m)
        p1 = avg_p1(m)
        out[m] = {"P0": p0, "P1": p1, "C_XX": 0.5 * (p0 + p1)}
    return out


def shannon_solitons(A0, m_max):
    phi = np.zeros((2, 3), dtype=float)
    phi[0, 0] = 1.0
    out = {}
    for m in range(1, m_max + 1):
        if m == 1:
            phi = np.einsum("a,xya->yx", phi[0], A0[:, :, :, 0])
        else:
            phi = np.einsum("...a,xya->...yx", phi, A0[:, :, :, 0])
        p = np.sum(phi ** 2, axis=-1).ravel()
        p = p[p > 1e-15]
        out[m] = float(-np.sum(p * np.log(p)))
    return out


def main():
    t0 = time.time()
    summary = {}
    print("=" * 72)
    print("PC-008234 VERIFICATION: Semi-Ergodic Tri-Unitary Qubit Circuit Family")
    print("=" * 72)

    # 1. Explicit gate, tri-unitarity, channel spectra, non-Cliffordness
    th = np.arccos(3 / 5)
    psi = np.arccos(3 / 5)
    v_trig = scipy.linalg.expm(-1j * (psi / 2) * Z) @ scipy.linalg.expm(-1j * (th / 2) * Y)
    assert np.max(np.abs(v_trig - V_MINUS)) < 1e-15
    V0 = scipy.linalg.expm(-1j * (np.pi / 4) * (np.kron(X, X) + np.kron(Y, Y)))
    assert np.max(np.abs(V0 - iSWAP)) < 1e-15
    D0 = iSWAP @ np.kron(V_MINUS, I2)
    D1 = iSWAP @ np.kron(V_MINUS, X)
    G = make_M0_gate(D0, D1)

    tu_errs = triunitarity_errors(G)
    assert max(tu_errs.values()) < 1e-14
    ms = channels_pauli(G)
    ev_X3 = G.conj().T @ np.kron(np.kron(I2, I2), X) @ G
    pauli_coeffs = [
        abs(np.trace(np.kron(np.kron(p1, p2), p3) @ ev_X3)) / 8.0
        for p1 in PAULIS for p2 in PAULIS for p3 in PAULIS
    ]
    nz_terms = sum(c > 1e-12 for c in pauli_coeffs)
    max_coeff = max(pauli_coeffs)
    print("\n[1] Gate & Ergodic Hierarchy")
    print(f"  Tri-unitarity max |V V^dag - I|: {tu_errs}")
    for k in ["M-", "M0", "M+"]:
        eigs = np.linalg.eigvals(ms[k])
        print(f"  {k}: matrix=\n{np.round(ms[k].real, 6)}\n       eigs={np.round(eigs, 6)}")
    print(f"  Non-Clifford check: G^dag X_3 G has {nz_terms} nonzero Pauli terms, max|c|={max_coeff:.6f}")
    assert np.max(np.abs(ms["M0"] - np.diag([0, 0, 1]))) < 1e-14
    assert np.max(np.abs(ms["M+"])) < 1e-14
    assert np.max(np.abs(np.sort(np.abs(np.linalg.eigvals(ms["M-"]))) - [0.0, 0.0, 0.6])) < 1e-14
    assert nz_terms == 3 and abs(max_coeff - 0.64) < 1e-12
    summary["check1"] = {
        "triunitarity_errors": tu_errs,
        "M0_eigs": sorted(np.abs(np.linalg.eigvals(ms["M0"])).tolist(), reverse=True),
        "Mp_eigs": sorted(np.abs(np.linalg.eigvals(ms["M+"])).tolist(), reverse=True),
        "Mm_eigs": sorted(np.abs(np.linalg.eigvals(ms["M-"])).tolist(), reverse=True),
        "non_clifford_X3_terms": nz_terms,
        "non_clifford_X3_max_coeff": max_coeff,
    }

    # 2. Exact SO(3) scattering blocks & density checks
    A0 = scattering_A(D0)
    A1 = scattering_A(D1)
    Ah0 = np.einsum("pb,abdc,cq->apdq", H2, A0, H2)
    Ah1 = np.einsum("pb,abdc,cq->apdq", H2, A1, H2)
    assert np.max(np.abs(Ah0[:, 0, :, 0] - R_EXACT)) < 1e-14
    assert np.max(np.abs(Ah0[:, 1, :, 1] - R_EXACT @ DZ)) < 1e-14
    assert np.max(np.abs(Ah1[:, 1, :, 0] - R_EXACT)) < 1e-14
    assert np.max(np.abs(Ah1[:, 0, :, 1] - R_EXACT @ DZ)) < 1e-14
    assert np.max(np.abs(A0[:, 0, :, 0] - R_EXACT @ PZ)) < 1e-14
    assert np.max(np.abs(A0[:, 1, :, 0] - R_EXACT @ PXY)) < 1e-14
    u_R = scipy.linalg.expm(1j * (np.pi / 4) * Z) @ V_MINUS
    u_RDz = (-1j * Z) @ u_R
    R_chk = np.array([[np.trace(b @ u_R.conj().T @ a @ u_R).real / 2 for a in PAULIS[1:]] for b in PAULIS[1:]])
    R2_chk = np.array([[np.trace(b @ u_RDz.conj().T @ a @ u_RDz).real / 2 for a in PAULIS[1:]] for b in PAULIS[1:]])
    assert np.max(np.abs(R_chk - R_EXACT)) < 1e-14
    assert np.max(np.abs(R2_chk - R_EXACT @ DZ)) < 1e-14
    print("\n[2] Exact SO(3) Blocks & Group-Generation Checks")
    print(f"  25*R =\n{(25 * R_EXACT).astype(int)}")
    print(f"  Tr(R)={np.trace(R_EXACT):.6f} (47/25), cos(alpha)={(np.trace(R_EXACT)-1)/2:.6f} (11/25)")
    print(f"  Tr(R Dz)={np.trace(R_EXACT @ DZ):.6f} (-17/25), cos(beta)={(np.trace(R_EXACT @ DZ)-1)/2:.6f} (-21/25)")
    spec_T = {}
    for ell in [1, 2, 3, 4, 5, 6, 8, 10]:
        T_e = 0.5 * (wigner_d_from_su2(u_R, ell) + wigner_d_from_su2(u_RDz, ell))
        rho = float(np.max(np.abs(np.linalg.eigvals(T_e))))
        n20 = float(np.linalg.svd(np.linalg.matrix_power(T_e, 20), compute_uv=False)[0])
        spec_T[f"l={ell}"] = {"rho": rho, "norm_pow20": n20}
    spec_pair = {}
    for l1, l2 in [(1, 0), (0, 1), (1, 1), (2, 0), (0, 2), (2, 1), (1, 2), (2, 2)]:
        T_p = 0.5 * (
            np.kron(wigner_d_from_su2(u_R, l1), wigner_d_from_su2(u_RDz, l2))
            + np.kron(wigner_d_from_su2(u_RDz, l1), wigner_d_from_su2(u_R, l2))
        )
        rho = float(np.max(np.abs(np.linalg.eigvals(T_p))))
        n20 = float(np.linalg.svd(np.linalg.matrix_power(T_p, 20), compute_uv=False)[0])
        n40 = float(np.linalg.svd(np.linalg.matrix_power(T_p, 40), compute_uv=False)[0])
        spec_pair[f"({l1},{l2})"] = {"rho": rho, "norm_pow20": n20, "norm_pow40": n40}
    print(f"  max rho(T_ell) (ell=1..10): {max(v['rho'] for v in spec_T.values()):.6f}")
    print(f"  rho(T_(2,2)) = {spec_pair['(2,2)']['rho']:.6f}, ||T^20||={spec_pair['(2,2)']['norm_pow20']:.5f}, ||T^40||={spec_pair['(2,2)']['norm_pow40']:.5f}")
    summary["check2_spectral_gaps"] = {"single": spec_T, "pair": spec_pair}

    # 3. Cross-check subspace solver vs full 2^L x 2^L evolution (L=4, 8) and UF=Uo*Ue equivalence
    print("\n[3] Subspace Solver vs Full 2^L x 2^L Evolution (L=4, 8)")
    max_c_err, max_s_err = 0.0, 0.0
    for L in [4, 8]:
        Ue = build_layer_unitary(G, L, 0)
        Uo = build_layer_unitary(G, L, 2)
        UF = Uo @ Ue
        X0 = embed_single(X, 0, L)
        X2 = embed_single(X, 2, L)
        Ot = X2.copy()
        Ot_uf = X0.copy()
        cxx_sub, sops_sub, _, _, _ = evolve_exact_subspace(A0, A1, L, 8, set(range(1, 9)), start_qpos=1)
        for t in range(1, 9):
            Ut = Ue if t % 2 == 1 else Uo
            Ot = Ut.conj().T @ Ot @ Ut
            cf = float(np.trace(Ot @ X2).real / (1 << L))
            sf = op_entanglement_full(Ot, L, L // 2)
            max_c_err = max(max_c_err, abs(cf - cxx_sub[t]))
            max_s_err = max(max_s_err, abs(sf - sops_sub[t]))
            if t % 2 == 0:
                Ot_uf = UF.conj().T @ Ot_uf @ UF
                c_uf = float(np.trace(Ot_uf @ X0).real / (1 << L))
                max_c_err = max(max_c_err, abs(c_uf - cf))
    print(f"  max |C_sub - C_full| (incl. UF=Uo*Ue on X_0) = {max_c_err:.2e}")
    print(f"  max |S_sub - S_full|                         = {max_s_err:.2e}")
    assert max_c_err < 1e-13 and max_s_err < 1e-13
    summary["check3_full_vs_subspace"] = {"max_c_err": max_c_err, "max_s_err": max_s_err}

    # 4. Exact F_2 independence & exact zero-noise SO(3) C_XX(m*n) vs finite-L evolution
    print("\n[4] Exact F_2 Independence & C_XX(m * L/2) Scaling")
    for m in range(2, 13):
        n = 2 * m
        Pmat = np.zeros((m + 1, n), dtype=np.int8)
        for k in range(m):
            t1 = (-k) % m or m
            for d in range(m):
                Pmat[k, (1 - t1 + d) % n] = 1
        Pmat[m, :] = 1
        M = Pmat.copy()
        rk = 0
        for col in range(n):
            piv = next((r for r in range(rk, m + 1) if M[r, col]), None)
            if piv is None:
                continue
            M[[rk, piv]] = M[[piv, rk]]
            for r in range(m + 1):
                if r != rk and M[r, col]:
                    M[r] ^= M[rk]
            rk += 1
        assert rk == m + 1
    print("  Verified rank_F2(P_1..P_m, P_tot) = m + 1 for all m = 2..12.")

    # Exact verification of finite-L subspace vs exact_so3_cxx for L=8, 12, 16, 20!
    cxx_table = {}
    max_so3_err = 0.0
    for L in [8, 12, 16, 20]:
        n = L // 2
        tmax = 6 * n if L <= 16 else 4 * n
        m_max = min(4, tmax // n)
        exact_pred = exact_so3_cxx(R_EXACT, R_EXACT @ DZ, n, m_max=m_max)
        cxx_sub, sops, sops_fix, al_diag, sops_la = evolve_exact_subspace(
            A0, A1, L, tmax,
            set(range(1, min(tmax, 2 * n) + 1)) | {3 * n, 4 * n} | ({5 * n, 6 * n} if tmax >= 6 * n else set()),
            start_qpos=1,
            LAs=list(range(2, n + 1, 2)) if L in (16, 20) else None,
        )
        for m in range(1, m_max + 1):
            err = abs(cxx_sub[m * n] - exact_pred[m]["C_XX"])
            max_so3_err = max(max_so3_err, err)
        cxx_table[L] = {
            "exact_subspace_mults": [float(cxx_sub[m * n]) for m in range(1, tmax // n + 1)],
            "exact_so3_m1_to_mmax": {str(m): exact_pred[m] for m in range(1, m_max + 1)},
            "S_op": {str(k): v for k, v in sorted(sops.items())},
            "S_fix": {str(k): v for k, v in sorted(sops_fix.items())},
            "AL_diag": {str(k): v for k, v in sorted(al_diag.items())},
            "S_op_vs_LA": {str(k): v for k, v in sorted(sops_la.items())},
        }
        print(f"  L={L:2d}: C_XX(m*n) = {[round(float(cxx_sub[m*n]), 5) for m in range(1, tmax//n+1)]}")
    print(f"  max |C_XX(m*n) subspace - exact_so3_cxx| = {max_so3_err:.2e}")
    assert max_so3_err < 1e-13

    # Exact zero-noise SO(3) tensor prediction for L = 40, 80, 160 (m = 1..4)!
    so3_large = {}
    for L in [20, 40, 80, 160]:
        ex = exact_so3_cxx(R_EXACT, R_EXACT @ DZ, L // 2, m_max=4)
        so3_large[L] = ex
        print(f"  EXACT SO(3) L={L:3d}: m=1..4  P0={[round(ex[m]['P0'],5) for m in range(1,5)]}  "
              f"P1={[round(ex[m]['P1'],5) for m in range(1,5)]}  C={[round(ex[m]['C_XX'],5) for m in range(1,5)]}")

    # Cesaro long-time average E[n_1^2] and m=1..8 MC check at L=40, 80
    rng = np.random.default_rng(20261225)
    cesaro = {}
    for L in [8, 12, 16, 20, 40, 80]:
        n = L // 2
        ns = 6000
        n1sq_sum = 0.0
        m_vals = np.zeros(8)
        for _ in range(ns):
            bits = rng.integers(0, 2, size=n)
            ptot = int(np.sum(bits) % 2)
            # Use exact i.i.d. law proved above!
            M1 = np.eye(3)
            M2 = np.eye(3)
            for b in bits:
                M1 = (R_EXACT if b == 0 else R_EXACT @ DZ) @ M1
                M2 = (R_EXACT @ DZ if b == 0 else R_EXACT) @ M2
            M_period = M1 if ptot == 0 else (M2 @ M1)
            ax = np.array([
                M_period[2, 1] - M_period[1, 2],
                M_period[0, 2] - M_period[2, 0],
                M_period[1, 0] - M_period[0, 1],
            ])
            nrm = float(np.dot(ax, ax))
            n1sq_sum += (ax[0] ** 2 / nrm) if nrm > 1e-18 else 1.0 / 3
            # Track m=1..8 multiples of n
            cur = np.eye(3)
            for m in range(1, 9):
                cur = (M1 if (ptot == 0 or m % 2 == 1) else M2) @ cur
                m_vals[m - 1] += cur[0, 0]
        cesaro[L] = {
            "E_n1_sq": float(n1sq_sum / ns),
            "MC_m1_to_m8": [float(x / ns) for x in m_vals],
        }
        print(f"  MC (6k) L={L:2d}: E[n1^2]={cesaro[L]['E_n1_sq']:.4f}  m=1..8={[round(float(x/ns), 4) for x in m_vals]}")

    # 5. By-hand bound on H(b1,b2,b3|u) + exact H(b1..bm) + finite-L exact match for t <= L_A/2
    print("\n[5] Property (ii): Analytic Linear Growth & Saturation vs L_A")
    e_perp = np.array([3, 4, 0], dtype=float) / 5.0
    e_para = np.array([4, -3, 0], dtype=float) / 5.0
    assert np.max(np.abs(R_EXACT @ e_perp - np.array([0, 1, 0]))) < 1e-15
    assert np.max(np.abs(R_EXACT @ e_para - np.array([0.6, 0, 0.8]))) < 1e-15
    assert abs((R_EXACT @ PXY @ R_EXACT @ e_perp)[2] - (-12 / 25)) < 1e-15
    assert abs((R_EXACT @ PXY @ R_EXACT @ e_para)[2] - (48 / 125)) < 1e-15
    h2 = lambda p: -p * math.log(p) - (1 - p) * math.log(1 - p)
    se_max = 5 * math.sqrt(0.1) / 4
    ce_min = math.sqrt(1 - se_max ** 2)
    lo = (12 / 25) * ce_min - (48 / 125) * se_max
    hi_sq = ((12 / 25) ** 2 + (48 / 125) ** 2) / 0.9
    hand_lb = min(h2(0.1), 0.9 * h2(9 / 25), 0.9 * h2(0.1), 0.81 * min(h2(lo ** 2), h2(hi_sq)))
    # Fibonacci sphere check on 50,000 points
    M0_sh = R_EXACT @ PZ
    M1_sh = R_EXACT @ PXY
    Npts = 50000
    idx = np.arange(Npts) + 0.5
    phi_g = np.arccos(1 - 2 * idx / Npts)
    th_g = np.pi * (1 + 5 ** 0.5) * idx
    us = np.column_stack([np.sin(phi_g) * np.cos(th_g), np.sin(phi_g) * np.sin(th_g), np.cos(phi_g)])
    g_min = float("inf")
    for u in us:
        probs = []
        for A_ in (M0_sh, M1_sh):
            u1 = A_ @ u
            for B_ in (M0_sh, M1_sh):
                u2 = B_ @ u1
                for C_ in (M0_sh, M1_sh):
                    u3 = C_ @ u2
                    p = float(np.dot(u3, u3))
                    if p > 1e-30:
                        probs.append(p)
        val = -sum(p * math.log(p) for p in probs)
        if val < g_min:
            g_min = val
    print(f"  By-hand min_{{u in S^2}} H(b1,b2,b3|u) >= {hand_lb:.6f} (> 0.22); 50k-pt sphere min = {g_min:.6f}")
    sh = shannon_solitons(A0, 12)
    print("  Exact L=inf S_op(2m) = H(b_1..b_m):")
    for m in range(1, 13):
        print(f"    m={m:2d} (t={2*m:2d}): H={sh[m]:.6f}  H/t={sh[m]/(2*m):.5f}  lb={hand_lb/3*(m-3):.4f}")
    # Verify periodic chain matches H(b_1..b_m) for 1 <= t <= L / 4 (= L_A / 2 for LA = L/2)!
    # Start X at site L_A (qpos = L_A // 2 = n // 2 for LA = L/2), cut [0..L_A-1] | [L_A..L-1].
    # At step t=L/4=5 (L=20), qutrit reaches e_0 (left boundary of A) and b_1 reaches e_9 (right boundary of B).
    _, sops_lc20, _, _, _ = evolve_exact_subspace(A0, A1, 20, 5, set(range(1, 6)), start_qpos=5)
    lc_err20 = max(abs(sops_lc20[t] - sh[(t + 1) // 2]) for t in range(1, 6))
    _, sops_lc16, _, _, _ = evolve_exact_subspace(A0, A1, 16, 4, set(range(1, 5)), start_qpos=4)
    lc_err16 = max(abs(sops_lc16[t] - sh[(t + 1) // 2]) for t in range(1, 5))
    lc_err = max(lc_err16, lc_err20)
    print(f"  Periodic L=16 (t=1..4) & L=20 (t=1..5) lightcone match: max |S_op(t) - H(b_1..b_m)| = {lc_err:.2e}")
    assert lc_err < 1e-13
    # Print actual S_op(t) trajectory for L=20 at t=1..20, 30, 40
    print("  L=20 half-chain S_op(t) trajectory (X at site 2):")
    for t in [1, 2, 4, 6, 8, 10, 12, 16, 20, 30, 40]:
        print(f"    t={t:2d}: S_op={cxx_table[20]['S_op'][str(t)]:.4f}  S_fix={cxx_table[20]['S_fix'][str(t)]:.4f}")
    print("  Saturation S_op(t) vs L_A at L=20:")
    for t in [20, 30, 40]:
        d = cxx_table[20]["S_op_vs_LA"][str(t)]
        print(f"    t={t:2d}: " + "  ".join(f"LA={la}:{d[la]:.4f}" for la in sorted(d)))
    print("  Saturation S_op(t) at half-chain (LA=L/2) across L=8,12,16,20:")
    for L in [8, 12, 16, 20]:
        t_eval = 2 * L
        sa = cxx_table[L]["S_op"][str(t_eval)]
        al = cxx_table[L]["AL_diag"][str(t_eval)]
        print(f"    L={L:2d}, LA={L//2:2d}, t=2L={t_eval:2d}: S_op={sa:.4f} ({sa/(L/2):.3f}*LA), "
              f"S_fix={cxx_table[L]['S_fix'][str(t_eval)]:.4f}, S(sA)={al['S_sA']:.4f}, AL_lb={al['AL_lb']:.4f}")
    summary["check5_sop"] = {
        "hand_lb_3step": hand_lb,
        "sphere_min_3step": g_min,
        "H_shannon_m1_12": sh,
        "periodic_L20_lightcone_err": lc_err,
    }

    # 6. Non-zero J family members (J = pi/10, pi/6) + M_+ non-ergodic dual G_+
    print("\n[6] General J Family & M_+ Non-Ergodic Dual G_+")
    genJ = {}
    for label, J in [("pi/10", np.pi / 10), ("pi/6", np.pi / 6)]:
        Dj0 = make_du(J, I2, I2, V_MINUS, I2)
        Dj1 = Dj0 @ np.kron(I2, X)
        Gj = make_M0_gate(Dj0, Dj1)
        assert max(triunitarity_errors(Gj).values()) < 1e-14
        msj = channels_pauli(Gj)
        genJ[label] = {
            k: sorted(np.abs(np.linalg.eigvals(msj[k])).tolist(), reverse=True)
            for k in ["M-", "M0", "M+"]
        }
        print(f"  J={label}: M-={np.round(genJ[label]['M-'],4)} M0={np.round(genJ[label]['M0'],4)} M+={np.round(genJ[label]['M+'],4)}")
    Dp0 = iSWAP @ np.kron(I2, V_MINUS)
    Dp1 = Dp0 @ np.kron(X, I2)
    Gp = make_Mp_gate(Dp0, Dp1)
    assert max(triunitarity_errors(Gp).values()) < 1e-14
    msp = channels_pauli(Gp)
    Z1_3q = np.kron(np.kron(I2, Z), I2)
    Z1Z2_3q = np.kron(np.kron(I2, Z), Z)
    assert np.max(np.abs(Gp.conj().T @ Z1_3q @ Gp - Z1Z2_3q)) < 1e-14
    # Exact full L=8 comparison Gp(X_2) under U_1=Ue, U_2=Uo (equivalently X_0 under U_F=Uo*Ue) vs G(X_2)
    Ue_p, Uo_p = build_layer_unitary(Gp, 8, 0), build_layer_unitary(Gp, 8, 2)
    X0_8 = embed_single(X, 0, 8)
    Ot_p = X0_8.copy()
    gp_l8 = []
    for t in range(1, 25):
        Ut = Uo_p if t % 2 == 1 else Ue_p
        Ot_p = Ut.conj().T @ Ot_p @ Ut
        if t % 4 == 0:
            gp_l8.append((t, float(np.trace(Ot_p @ X0_8).real / 256), op_entanglement_full(Ot_p, 8, 4)))
    max_gp_diff = max(abs(gp_l8[i][1] - cxx_table[8]["exact_subspace_mults"][i]) for i in range(6))
    print(f"  G_+ tri-unitary, M-={np.round(np.sort(np.abs(np.linalg.eigvals(msp['M-'])))[::-1],4)}, "
          f"M0={np.round(np.sort(np.abs(np.linalg.eigvals(msp['M0'])))[::-1],4)}, "
          f"M+={np.round(np.sort(np.abs(np.linalg.eigvals(msp['M+'])))[::-1],4)}")
    print(f"  G_+^dag Z_2 G_+ = Z_2 Z_3 (no static Z_odd conservation); L=8 max |C_Gp(X0) - C_G(X2)| = {max_gp_diff:.2e}")
    print(f"  G_+ L=8 X_0 (t, C, S_op): {[(t, round(c,4), round(s,3)) for t,c,s in gp_l8]}")
    assert max_gp_diff < 1e-13
    summary["check6_general_and_Gp"] = {
        "general_J": genJ,
        "Gp_L8_max_C_diff_vs_G": max_gp_diff,
        "Gp_L8_X0": gp_l8,
    }

    # 7. Exhaustive check of 776 tri-unitary permutation gates (counts matching 2612.34202)
    print("\n[7] Tri-Unitary Permutation Classification Check (2612.34202)")
    n_tri = 0
    pat_counts = {}
    for p in itertools.permutations(range(8)):
        T = np.zeros((2, 2, 2, 2, 2, 2), dtype=np.int8)
        for col, row in enumerate(p):
            T[(row >> 2) & 1, (row >> 1) & 1, row & 1, (col >> 2) & 1, (col >> 1) & 1, col & 1] = 1
        u2 = T.transpose(1, 2, 5, 0, 3, 4).reshape(8, 8)
        if not (np.all(u2.sum(1) == 1) and np.all(u2.sum(0) == 1)):
            continue
        u3 = T.transpose(2, 5, 4, 1, 0, 3).reshape(8, 8)
        if not (np.all(u3.sum(1) == 1) and np.all(u3.sum(0) == 1)):
            continue
        n_tri += 1
        U = np.zeros((8, 8), dtype=complex)
        for col, row in enumerate(p):
            U[row, col] = 1.0
        mp = channels_pauli(U)
        cls = []
        for k in ["M-", "M0", "M+"]:
            e = np.linalg.eigvals(mp[k])
            if np.all(np.abs(e - 1) < 1e-9):
                cls.append("nonint")
            elif np.any(np.abs(e - 1) < 1e-9):
                cls.append("nonerg")
            elif np.any(np.abs(np.abs(e) - 1) < 1e-9):
                cls.append("erg_nonmix")
            elif np.all(np.abs(e) < 1e-9):
                cls.append("bernoulli")
            else:
                cls.append("mixing")
        key = tuple(cls)
        pat_counts[key] = pat_counts.get(key, 0) + 1
    assert n_tri == 776
    n_1ne_2erg = sum(v for k, v in pat_counts.items() if sum(c in ("nonint", "nonerg") for c in k) == 1)
    n_1ne_2mix = sum(v for k, v in pat_counts.items() if sum(c in ("nonint", "nonerg") for c in k) == 1 and sum(c in ("mixing", "bernoulli") for c in k) == 2)
    print(f"  Total tri-unitary perms: {n_tri}; (1 nonerg, 2 erg): {n_1ne_2erg}; (1 nonerg, 2 mixing): {n_1ne_2mix}")
    summary["check7_perms"] = {"total": n_tri, "one_nonerg_two_erg": n_1ne_2erg, "one_nonerg_two_mix": n_1ne_2mix}

    summary["so3_large_exact"] = {str(L): {str(m): v for m, v in d.items()} for L, d in so3_large.items()}
    summary["cesaro_mc"] = {str(L): v for L, v in cesaro.items()}
    summary["finite_L_data"] = {str(L): v for L, v in cxx_table.items()}
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    print(f"\nALL CHECKS PASSED in {time.time() - t0:.2f}s. Saved {out_path}")


if __name__ == "__main__":
    main()
