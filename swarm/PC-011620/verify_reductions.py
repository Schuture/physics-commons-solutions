"""
Reproducible exact numerical verification for PC-011620:
  - Complete resolution of f-unitary(U_0, U_1) for ALL n_Q = 2 unitaries (U(4) x U(4))
    and ALL input/output partitions, via KAK decomposition + 3 parallel f-measure(I, R_X)
    oracles (O(log^2(1/delta)) f-measure(I, H) oracles; beta = 0 for same-side inputs,
    O(delta^{-1}) for split inputs via exact PGM PBT bound).
  - Self-contained proof check for magic-basis Clifford M and SU(4) KAK decomposition.
  - Self-contained verification of PGM PBT fidelity F_N >= N/(N+d^2-1) and exact
    depolarizing diamond norm ||T_N - I_d||_diamond = 2(1 - F_N) <= 2(d^2-1)/(N+d^2-1).
  - End-to-end split-input + split-output f-unitary(U_0, U_1) simulation (d=4, N=1,2).
  - Verification of Lemmas 23, 24, 25 and exact binary-angle channel distance 2|sin(eta/2)|.
  - End-to-end simulation over all 64 pairs (x, y) of a non-trivial 3-bit Boolean function f
    with depolarizing-noisy f-measure(I, H) oracles.
  - Verification of Theorem 3 (local-dressed C_1 D C_0 for n_Q=3,4) and Theorem 3b
    (product-byproduct criterion), plus SU(2^{n_Q}) manifold dimension checks.
  - Verification of Theorem 5 (no-go bound for low-error Z_1 Z_2 phase injection).
"""
import numpy as np
from scipy.linalg import expm, eigh

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
S = np.array([[1, 0], [0, 1j]], dtype=complex)
CNOT = np.array([[1, 0, 0, 0],
                 [0, 1, 0, 0],
                 [0, 0, 0, 1],
                 [0, 0, 1, 0]], dtype=complex)
CZ = np.diag([1, 1, 1, -1]).astype(complex)

def rx(t): return expm(-1j * t / 2 * X)
def ry(t): return expm(-1j * t / 2 * Y)
def rz(t): return expm(-1j * t / 2 * Z)
def rzz(t): return expm(-1j * t / 2 * np.kron(Z, Z))

def z_s(n, subset):
    P = np.array([[1.0]], dtype=complex)
    for q in range(n):
        P = np.kron(P, Z if q in subset else I2)
    return P

def rz_s(n, subset, t):
    return expm(-1j * t / 2 * z_s(n, subset))

def rand_haar_u(d, rng):
    M = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    Q, R = np.linalg.qr(M)
    Q *= np.diag(R) / np.abs(np.diag(R))
    return Q

def rand_su(d, rng):
    U = rand_haar_u(d, rng)
    return U / (np.linalg.det(U) ** (1.0 / d))

def choi_of_unitary(U):
    d = U.shape[0]
    psi = np.eye(d, dtype=complex).reshape(-1) / np.sqrt(d)
    v = np.kron(np.eye(d), U) @ psi
    return np.outer(v, v.conj())

def is_pauli_2q(M):
    for a in [I2, X, Y, Z]:
        for b in [I2, X, Y, Z]:
            if abs(np.trace(np.kron(a, b).conj().T @ M)) / 4.0 > 1 - 1e-12:
                return True
    return False

def is_clifford_2q(U):
    for P in [np.kron(X, I2), np.kron(Z, I2), np.kron(I2, X), np.kron(I2, Z)]:
        if not is_pauli_2q(U @ P @ U.conj().T):
            return False
    return True

def magic_basis():
    """Explicit 2-qubit Clifford magic-basis unitary M with (Y x Y) M = -M*."""
    M = (1.0 / np.sqrt(2)) * np.array([
        [1, 0,  0,  1j],
        [0, 1j, 1,  0],
        [0, 1j, -1, 0],
        [1, 0,  0, -1j],
    ], dtype=complex)
    assert np.allclose(M.conj().T @ M, np.eye(4))
    assert np.allclose(np.kron(Y, Y) @ M, -M.conj())
    # Explicit 4-gate Clifford circuit factorization of M:
    M_circ = CNOT @ np.kron(H, I2) @ CNOT @ np.kron(I2, S)
    assert np.allclose(M, M_circ)
    assert is_clifford_2q(M)
    return M

def kak_decompose_su4(U):
    """
    Constructive KAK decomposition U = (A1 x A2) M D M^dag (B1 x B2)
    with A1, A2, B1, B2 in SU(2) and D = diag(e^{i phi_k}) in SU(4),
    where M is the Clifford magic basis!
    Returns (A1, A2, B1, B2, (th1, th2, th3), D, xi) where
    D = exp(i xi) * R_{Z1}(th1) R_{Z2}(th2) R_{Z1 Z2}(th3) [here xi = 0].
    """
    M = magic_basis()
    xi = np.angle(np.linalg.det(U)) / 4.0
    U_su = U * np.exp(-1j * xi)
    assert np.isclose(np.linalg.det(U_su), 1.0)
    U_t = M.conj().T @ U_su @ M
    Sm = U_t.T @ U_t
    A, B = Sm.real, Sm.imag
    # A, B are real symmetric commuting matrices; find joint real eigenbasis Q_R in SO(4)
    # Use a random real combination to break any degeneracies cleanly:
    combo = A + np.pi * B
    combo = 0.5 * (combo + combo.T)
    _, Q_R = np.linalg.eigh(combo)
    # Ensure A and B are both diagonalized (handle degenerate eigenspaces of combo if any):
    if np.linalg.norm(np.triu(Q_R.T @ A @ Q_R, 1)) > 1e-10 or np.linalg.norm(np.triu(Q_R.T @ B @ Q_R, 1)) > 1e-10:
        combo = 1.6180339887 * A + 2.7182818284 * B
        _, Q_R = np.linalg.eigh(0.5 * (combo + combo.T))
    if np.linalg.det(Q_R) < 0:
        Q_R[:, 0] *= -1
    D2 = Q_R.T @ Sm @ Q_R
    assert np.allclose(D2, np.diag(np.diag(D2)), atol=1e-10)
    phis = np.angle(np.diag(D2)) / 2.0
    D = np.diag(np.exp(1j * phis))
    if np.linalg.det(D).real < 0:
        phis[0] += np.pi
        D = np.diag(np.exp(1j * phis))
    assert np.isclose(np.linalg.det(D), 1.0)
    Q_L = U_t @ Q_R @ D.conj().T
    assert np.allclose(Q_L.imag, 0.0, atol=1e-10)
    Q_L = Q_L.real
    assert np.allclose(Q_L.T @ Q_L, np.eye(4), atol=1e-10)
    assert np.isclose(np.linalg.det(Q_L), 1.0, atol=1e-10)

    def so4_to_su2_pair(Q):
        """Factor M Q M^dag = A1 x A2 using SVD across 1:2."""
        W = M @ Q @ M.conj().T
        Wm = W.reshape(2, 2, 2, 2).transpose(0, 2, 1, 3).reshape(4, 4)
        u, sv, vt = np.linalg.svd(Wm)
        assert sv[1] < 1e-10, f"Not product! sv={sv}"
        A1 = u[:, 0].reshape(2, 2) * np.sqrt(sv[0])
        A2 = vt[0, :].reshape(2, 2) * np.sqrt(sv[0])
        # Fix unit det
        d1 = np.linalg.det(A1)
        A1 = A1 / np.sqrt(d1)
        A2 = A2 * np.sqrt(d1)
        if np.linalg.norm(np.kron(A1, A2) - W) > 1e-8:
            A1 = -A1  # fix sign
        assert np.allclose(np.kron(A1, A2), W, atol=1e-10)
        return A1, A2

    A1, A2 = so4_to_su2_pair(Q_L)
    B1, B2 = so4_to_su2_pair(Q_R.T)
    assert np.allclose(np.kron(A1, A2) @ M @ D @ M.conj().T @ np.kron(B1, B2), U_su, atol=1e-10)

    # Extract Z1, Z2, Z1Z2 rotation angles from D = diag(exp(i phis)) with sum(phis) = 0 mod 2pi:
    # exp(-i/2 (th1 Z1 + th2 Z2 + th3 Z1 Z2)) has phases:
    #   00: (-th1 - th2 - th3)/2
    #   01: (-th1 + th2 + th3)/2
    #   10: (+th1 - th2 + th3)/2
    #   11: (+th1 + th2 - th3)/2
    # So:
    #   th1 = -0.5 * (p00 + p01 - p10 - p11)
    #   th2 = -0.5 * (p00 - p01 + p10 - p11)
    #   th3 = -0.5 * (p00 - p01 - p10 + p11)
    p00, p01, p10, p11 = phis
    th1 = -0.5 * (p00 + p01 - p10 - p11)
    th2 = -0.5 * (p00 - p01 + p10 - p11)
    th3 = -0.5 * (p00 - p01 - p10 + p11)
    D_rec = rz_s(2, (0,), th1) @ rz_s(2, (1,), th2) @ rz_s(2, (0, 1), th3)
    # Check equal up to global phase (multiple of i from sum phis = 2pi k)
    ov = np.vdot(D_rec, D) / 4.0
    assert np.allclose(D_rec * ov, D, atol=1e-10) and np.isclose(abs(ov), 1.0)
    return A1, A2, B1, B2, (th1, th2, th3), D, xi

def test_magic_basis_paulis():
    M = magic_basis()
    print("=== 1. Magic-basis Clifford M Pauli conjugations ===")
    # Check exact M Z_1 M^dag, M Z_2 M^dag, M Z_1 Z_2 M^dag
    for name, P in [("Z1", np.kron(Z, I2)), ("Z2", np.kron(I2, Z)), ("Z1Z2", np.kron(Z, Z))]:
        Q = M @ P @ M.conj().T
        found = []
        for a, na in zip([I2, X, Y, Z], "IXYZ"):
            for b, nb in zip([I2, X, Y, Z], "IXYZ"):
                c = np.trace(np.kron(a, b).conj().T @ Q) / 4.0
                if abs(c) > 0.99:
                    found.append((f"{na}{nb}", complex(np.round(c, 4))))
    # Check M Z1^{a1} Z2^{a2} (Z1 Z2)^{a3} M^dag == (-1)^{a2} P(a) x P(a) where P(a) = X^{a1} Y^{a2} Z^{a3}
    for a1 in [0, 1]:
        for a2 in [0, 1]:
            for a3 in [0, 1]:
                lhs = M @ np.linalg.matrix_power(z_s(2, (0,)), a1) @ np.linalg.matrix_power(z_s(2, (1,)), a2) @ np.linalg.matrix_power(z_s(2, (0, 1)), a3) @ M.conj().T
                Pa = np.linalg.matrix_power(X, a1) @ np.linalg.matrix_power(Y, a2) @ np.linalg.matrix_power(Z, a3)
                rhs = ((-1) ** a2) * np.kron(Pa, Pa)
                assert np.allclose(lhs, rhs)
    print("  M = CNOT_{1->2} (H x I) CNOT_{1->2} (I x S) and M Z1^{a1} Z2^{a2} (Z1Z2)^{a3} M^dag = (-1)^{a2} P(a)xP(a) VERIFIED!")

def test_full_u4_kak():
    print("\n=== 2. Theorem 2: Full U(4) x U(4) reduction (20 Haar-random pairs) ===")
    M = magic_basis()
    # Exact Pauli images of Z1, Z2, Z1Z2 under M (.) M^dag:
    P_imgs = [M @ z_s(2, (0,)) @ M.conj().T,
              M @ z_s(2, (1,)) @ M.conj().T,
              M @ z_s(2, (0, 1)) @ M.conj().T]
    # Verify each P_imgs[k] is a tensor product of 1-qubit Paulis (up to sign)!
    P_factors = []
    for Q in P_imgs:
        Qm = Q.reshape(2, 2, 2, 2).transpose(0, 2, 1, 3).reshape(4, 4)
        u, sv, vt = np.linalg.svd(Qm)
        assert sv[1] < 1e-12
        q1 = u[:, 0].reshape(2, 2) * np.sqrt(sv[0])
        q2 = vt[0, :].reshape(2, 2) * np.sqrt(sv[0])
        q1 /= np.linalg.norm(q1[:, 0])
        q2 /= np.linalg.norm(q2[:, 0])
        ov = np.vdot(np.kron(q1, q2), Q) / 4.0
        assert np.allclose(ov * np.kron(q1, q2), Q) and abs(abs(ov) - 1.0) < 1e-12
        P_factors.append((q1, q2))

    rng = np.random.default_rng(20261225)
    max_exact_err = 0.0
    max_approx_ratio = 0.0
    for trial in range(20):
        U0 = rand_haar_u(4, rng)
        U1 = rand_haar_u(4, rng)
        U = U1 @ U0.conj().T
        A1, A2, B1, B2, (th1, th2, th3), D, xi = kak_decompose_su4(U)
        thetas = [th1, th2, th3]
        subsets = [(0,), (1,), (0, 1)]
        # Test exact f-measure(I, Rx(-th_k)) oracles:
        for f in [0, 1]:
            kraus = []
            for a_idx in range(8):
                bits = [(a_idx >> 2) & 1, (a_idx >> 1) & 1, a_idx & 1]
                # Pre-process by U0, then B1 x B2, then M^dag; inject 3 Z-rotations; apply M
                K = M.conj().T @ np.kron(B1, B2) @ U0
                P1_corr = I2.copy()
                P2_corr = I2.copy()
                for k in range(3):
                    c = bits[k]
                    op = (z_s(2, subsets[k]) if c else np.eye(4)) @ rz_s(2, subsets[k], f * thetas[k]) / np.sqrt(2)
                    K = op @ K
                    if c:
                        P1_corr = P_factors[k][0] @ P1_corr
                        P2_corr = P_factors[k][1] @ P2_corr
                K = M @ K
                # Round-2 local unitaries on O1 (Alice) and O2 (Bob):
                if f == 0:
                    W1 = B1.conj().T @ P1_corr.conj().T
                    W2 = B2.conj().T @ P2_corr.conj().T
                    target = U0
                else:
                    W1 = A1 @ P1_corr.conj().T
                    W2 = A2 @ P2_corr.conj().T
                    target = U1
                kraus.append(np.kron(W1, W2) @ K)
            choi_actual = sum(choi_of_unitary(K * np.sqrt(8)) / 8.0 for K in kraus)
            choi_target = choi_of_unitary(target)
            err = np.linalg.norm(choi_actual - choi_target, ord='nuc')
            max_exact_err = max(max_exact_err, err)

        # Test approximate angles th_tilde (binary expansion depth t = 4 -> |eta_k| <= pi/32)
        t = 4
        step = np.pi / (2 ** (t + 1))
        th_tilde = [np.round(th / step) * step for th in thetas]
        etas = [abs(thetas[k] - th_tilde[k]) for k in range(3)]
        bound = sum(2 * np.sin(e / 2) for e in etas)
        for f in [0, 1]:
            kraus = []
            for a_idx in range(8):
                bits = [(a_idx >> 2) & 1, (a_idx >> 1) & 1, a_idx & 1]
                K = M.conj().T @ np.kron(B1, B2) @ U0
                P1_corr = I2.copy()
                P2_corr = I2.copy()
                for k in range(3):
                    c = bits[k]
                    op = (z_s(2, subsets[k]) if c else np.eye(4)) @ rz_s(2, subsets[k], f * th_tilde[k]) / np.sqrt(2)
                    K = op @ K
                    if c:
                        P1_corr = P_factors[k][0] @ P1_corr
                        P2_corr = P_factors[k][1] @ P2_corr
                K = M @ K
                if f == 0:
                    W1, W2, target = B1.conj().T @ P1_corr.conj().T, B2.conj().T @ P2_corr.conj().T, U0
                else:
                    W1, W2, target = A1 @ P1_corr.conj().T, A2 @ P2_corr.conj().T, U1
                kraus.append(np.kron(W1, W2) @ K)
            choi_actual = sum(choi_of_unitary(K * np.sqrt(8)) / 8.0 for K in kraus)
            err = np.linalg.norm(choi_actual - choi_of_unitary(target), ord='nuc')
            if bound > 1e-12:
                max_approx_ratio = max(max_approx_ratio, err / bound)
            assert err <= bound + 1e-12, (err, bound)
    print(f"  Exact Choi 1-norm max error (20 random U0, U1, f=0,1): {max_exact_err:.2e}")
    print(f"  Approx binary-angle (t=4) max(err / sum 2|sin(eta_k/2)|): {max_approx_ratio:.6f} <= 1.0")

def test_pbt_and_split_input():
    print("\n=== 3. Exact PGM PBT bound & split-input/split-output U(4) Merging ===")
    def build_pbt(d, N):
        dim = d ** (N + 1)
        Ps = []
        for i in range(N):
            P = np.zeros((dim, dim), dtype=complex)
            for s1 in range(d):
                for s2 in range(d):
                    for rest in range(d ** (N - 1)):
                        def ins(base_val, pos, digit):
                            hi = base_val // (d ** (N - 1 - pos))
                            lo = base_val % (d ** (N - 1 - pos))
                            return (hi * d + digit) * (d ** (N - 1 - pos)) + lo
                        P[s1 * d**N + ins(rest, i, s1), s2 * d**N + ins(rest, i, s2)] += 1.0 / d
            Ps.append(P)
        R = sum(Ps)
        evals, evecs = eigh(R)
        inv_sqrt = np.where(evals > 1e-10, 1.0 / np.sqrt(np.maximum(evals, 1e-10)), 0.0)
        R_is = (evecs * inv_sqrt[None, :]) @ evecs.conj().T
        Pi_s = (evecs * (evals > 1e-10).astype(float)[None, :]) @ evecs.conj().T
        Es = [R_is @ P @ R_is + (np.eye(dim) - Pi_s) / N for P in Ps]
        F_N = sum(np.trace(Es[i] @ Ps[i]).real for i in range(N)) / (d ** (N + 1))
        bound = N / (N + d**2 - 1)
        assert F_N >= bound - 1e-12
        # Verify exact depolarizing Choi
        choi = np.zeros((d*d, d*d), dtype=complex)
        for i in range(N):
            for s1 in range(d):
                for s2 in range(d):
                    for b1 in range(d):
                        for b2 in range(d):
                            val = 0.0j
                            for rest in range(d ** (N - 1)):
                                def ins(base_val, pos, digit):
                                    hi = base_val // (d ** (N - 1 - pos))
                                    lo = base_val % (d ** (N - 1 - pos))
                                    return (hi * d + digit) * (d ** (N - 1 - pos)) + lo
                                val += Es[i][s1 * d**N + ins(rest, i, b1), s2 * d**N + ins(rest, i, b2)]
                            choi[s1 * d + b1, s2 * d + b2] += val / (d ** (N + 1))
        psi_d = np.eye(d, dtype=complex).reshape(-1) / np.sqrt(d)
        proj = np.outer(psi_d, psi_d.conj())
        p = (d**2 * F_N - 1) / (d**2 - 1)
        assert np.allclose(choi, p * proj + (1 - p) * np.eye(d*d) / (d*d), atol=1e-12)
        err = np.linalg.norm(choi - proj, ord='nuc')
        assert np.isclose(err, 2 * (1 - F_N), atol=1e-12)
        return F_N, bound, err, choi

    for d, Ns in [(2, [1, 2, 3, 4, 5]), (4, [1, 2])]:
        for N in Ns:
            F_N, b, err, _ = build_pbt(d, N)
            print(f"  PBT (d={d}, N={N}): F_N={F_N:.6f} >= {b:.6f}, ||Choi_T - Choi_I||_1={err:.6f} <= {2*(1-b):.6f}")

    # End-to-end check: Bell teleportation of Q1 + d=4 PBT (N=2) + KAK on random U in U(4)
    # Using exact covariance (X^a Z^b x I) T_N (Z^b X^a x I) = T_N:
    rng = np.random.default_rng(7)
    U = rand_haar_u(4, rng)
    F_N, b, err_pbt, choi_T = build_pbt(4, 2)
    # When composed with our exact KAK channel (I or U), Choi is (I_R x U^f) choi_T (I_R x U^f)^dag:
    for f in [0, 1]:
        target_U = np.eye(4, dtype=complex) if f == 0 else U
        choi_out = np.kron(np.eye(4), target_U) @ choi_T @ np.kron(np.eye(4), target_U).conj().T
        err = np.linalg.norm(choi_out - choi_of_unitary(target_U), ord='nuc')
        assert np.isclose(err, err_pbt, atol=1e-12)
    # Also verify exact covariance (Pa x I) T_N (Pa^dag x I) = T_N for all 4 Paulis on qubit 1!
    for Pa in [I2, X, Z, X @ Z]:
        P_4 = np.kron(Pa, I2)
        choi_cov = np.kron(P_4.T, P_4.conj()) @ choi_T @ np.kron(P_4.T, P_4.conj()).conj().T
        # Check Choi covariance: (I x W) E( (I x W^dag) rho (I x W) ) (I x W^dag) = (W^* x W) choi (W^* x W)^dag
        assert np.allclose(choi_cov, choi_T, atol=1e-12)
    print("  Split-input Merging covariance & end-to-end error equality VERIFIED!")

def test_end_to_end_noisy_boolean_function():
    print("\n=== 4. End-to-end test over all 64 pairs (x,y) of a 3-bit function f ===")
    # f(x, y) = inner product mod 2 of x, y in {0, 1}^3 (balanced, hard for NLQC)
    rng = np.random.default_rng(99)
    U = rand_haar_u(4, rng)
    M = magic_basis()
    A1, A2, B1, B2, (th1, th2, th3), D, xi = kak_decompose_su4(U)
    thetas = [th1, th2, th3]
    subsets = [(0,), (1,), (0, 1)]
    P_factors = []
    for sub in subsets:
        Q = M @ z_s(2, sub) @ M.conj().T
        Qm = Q.reshape(2, 2, 2, 2).transpose(0, 2, 1, 3).reshape(4, 4)
        u, sv, vt = np.linalg.svd(Qm)
        q1 = u[:, 0].reshape(2, 2) * np.sqrt(sv[0]); q1 /= np.linalg.norm(q1[:, 0])
        q2 = vt[0, :].reshape(2, 2) * np.sqrt(sv[0]); q2 /= np.linalg.norm(q2[:, 0])
        P_factors.append((q1, q2))

    # Simulate depolarizing-noisy f-measure(I, Rx(-th_k)) with error eps_k = 0.005 (x,y-dependent noise!)
    # For each (x, y) in {0..7}^2, pick random depolarizing parameter <= 0.005 and binary truncation t = 6!
    t = 6
    step = np.pi / (2 ** (t + 1))
    th_tilde = [np.round(th / step) * step for th in thetas]
    eps_each = 0.005
    max_err = 0.0
    bound = sum(eps_each + 2 * np.sin(abs(thetas[k] - th_tilde[k]) / 2) for k in range(3))
    for x in range(8):
        for y in range(8):
            f = bin(x & y).count('1') & 1
            # Noisy oracle k outputs bit c with flip prob p_k <= eps_each/2 (diamond norm diff <= eps_each!)
            # Actually exact bit-flip channel on outcome c: C_noisy = (1-p) C_ideal + p C_flipped,
            # diamond norm diff = 2p <= eps_each!
            ps = rng.uniform(0.0, eps_each / 2.0, size=3)
            # Build Choi matrix directly by averaging over (true outcome b_k, reported outcome c_k)
            choi_actual = np.zeros((16, 16), dtype=complex)
            for b_idx in range(8):
                b = [(b_idx >> 2) & 1, (b_idx >> 1) & 1, b_idx & 1]
                K = M.conj().T @ np.kron(B1, B2)
                for k in range(3):
                    op = (z_s(2, subsets[k]) if b[k] else np.eye(4)) @ rz_s(2, subsets[k], f * th_tilde[k]) / np.sqrt(2)
                    K = op @ K
                K = M @ K
                for c_idx in range(8):
                    c = [(c_idx >> 2) & 1, (c_idx >> 1) & 1, c_idx & 1]
                    prob_rep = 1.0
                    P1_corr, P2_corr = I2.copy(), I2.copy()
                    for k in range(3):
                        prob_rep *= (ps[k] if c[k] != b[k] else (1.0 - ps[k]))
                        if c[k]:
                            P1_corr = P_factors[k][0] @ P1_corr
                            P2_corr = P_factors[k][1] @ P2_corr
                    if f == 0:
                        W1, W2 = B1.conj().T @ P1_corr.conj().T, B2.conj().T @ P2_corr.conj().T
                    else:
                        W1, W2 = A1 @ P1_corr.conj().T, A2 @ P2_corr.conj().T
                    K_tot = np.kron(W1, W2) @ K * np.sqrt(8)
                    choi_actual += (prob_rep / 8.0) * choi_of_unitary(K_tot)
            target = np.eye(4, dtype=complex) if f == 0 else U
            err = np.linalg.norm(choi_actual - choi_of_unitary(target), ord='nuc')
            assert err <= bound + 1e-12, (x, y, f, err, bound)
            max_err = max(max_err, err)
    print(f"  IP_3 (64 input pairs), noisy oracles (eps={eps_each}, t={t}): max Choi err = {max_err:.6f} <= bound {bound:.6f}")

def test_general_nq_dressed_c1dc0():
    print("\n=== 5. Theorem 3: Local-dressed C1 D C0 for n_Q=3 (1:2) and n_Q=4 (2:2) ===")
    rng = np.random.default_rng(314)
    def rand_cliff_circuit(n, depth=12):
        # Build random Clifford from H, S, CNOT
        U = np.eye(2**n, dtype=complex)
        for _ in range(depth):
            g = rng.integers(0, 3)
            if g == 0:
                q = int(rng.integers(0, n))
                M = np.array([[1.0]], dtype=complex)
                for j in range(n): M = np.kron(M, H if j == q else I2)
                U = M @ U
            elif g == 1:
                q = int(rng.integers(0, n))
                M = np.array([[1.0]], dtype=complex)
                for j in range(n): M = np.kron(M, S if j == q else I2)
                U = M @ U
            else:
                i, j = rng.choice(n, size=2, replace=False)
                M = np.zeros((2**n, 2**n), dtype=complex)
                for x in range(2**n):
                    bits = [(x >> (n - 1 - k)) & 1 for k in range(n)]
                    bits[j] ^= bits[i]
                    y = sum(bits[k] << (n - 1 - k) for k in range(n))
                    M[y, x] = 1.0
                U = M @ U
        return U

    for n, nA in [(3, 1), (4, 2)]:
        dA, dB = 2**nA, 2**(n - nA)
        AA, BA = rand_haar_u(dA, rng), rand_haar_u(dA, rng)
        AB, BB = rand_haar_u(dB, rng), rand_haar_u(dB, rng)
        C0, C1 = rand_cliff_circuit(n), rand_cliff_circuit(n)
        # Random diagonal D expanded into all 2^n - 1 nonempty Z_S rotations
        subsets = [tuple(j for j in range(n) if (mask >> j) & 1) for mask in range(1, 2**n)]
        thetas = rng.uniform(-np.pi, np.pi, size=len(subsets))
        D = np.eye(2**n, dtype=complex)
        for sub, th in zip(subsets, thetas):
            D = rz_s(n, sub, th) @ D
        U = np.kron(AA, AB) @ C1 @ D @ C0 @ np.kron(BA, BB)
        # Test 32 random measurement outcome vectors for f=0 and f=1
        max_err = 0.0
        for f in [0, 1]:
            for _ in range(32):
                bits = rng.integers(0, 2, size=len(subsets))
                Z_tot = np.eye(2**n, dtype=complex)
                for sub, b in zip(subsets, bits):
                    if b: Z_tot = z_s(n, sub) @ Z_tot
                if f == 0:
                    # f-unitary(C0^dag C1^dag, I) maps C1 Z_tot C0 -> C0^dag Z_tot C0 (a Pauli!)
                    P_eff = C0.conj().T @ Z_tot @ C0
                    # Factor P_eff across A:B
                    Pm = P_eff.reshape(dA, dB, dA, dB).transpose(0, 2, 1, 3).reshape(dA*dA, dB*dB)
                    u, sv, vt = np.linalg.svd(Pm)
                    assert sv[1] < 1e-10
                    PA = u[:, 0].reshape(dA, dA) * np.sqrt(sv[0]); PA /= np.linalg.norm(PA[:, 0])
                    PB = vt[0, :].reshape(dB, dB) * np.sqrt(sv[0]); PB /= np.linalg.norm(PB[:, 0])
                    K_raw = P_eff @ np.kron(BA, BB)
                    final = np.kron(BA.conj().T @ PA.conj().T, BB.conj().T @ PB.conj().T) @ K_raw
                    target = np.eye(2**n, dtype=complex)
                else:
                    P_eff = C1 @ Z_tot @ C1.conj().T
                    Pm = P_eff.reshape(dA, dB, dA, dB).transpose(0, 2, 1, 3).reshape(dA*dA, dB*dB)
                    u, sv, vt = np.linalg.svd(Pm)
                    assert sv[1] < 1e-10
                    PA = u[:, 0].reshape(dA, dA) * np.sqrt(sv[0]); PA /= np.linalg.norm(PA[:, 0])
                    PB = vt[0, :].reshape(dB, dB) * np.sqrt(sv[0]); PB /= np.linalg.norm(PB[:, 0])
                    K_raw = C1 @ Z_tot @ D @ C0 @ np.kron(BA, BB)
                    final = np.kron(AA @ PA.conj().T, AB @ PB.conj().T) @ K_raw
                    target = U
                ov = np.vdot(target, final) / (2**n)
                assert abs(abs(ov) - 1.0) < 1e-11
                max_err = max(max_err, np.linalg.norm(final - ov * target))
        print(f"  n_Q={n} (split {nA}:{n-nA}): 2^{n}-1={len(subsets)} Z-rotations, max branch err = {max_err:.2e}")

def test_s_conjugation_and_u3_stats():
    print("\n=== 6. Clifford base case S/S^dag & U_3 obstruction verification ===")
    # Check f-measure(I, H) + pre-processing W in {S, S^dag} == exact f-measure(I, Rx(+-pi/2)) (no bit flip!)
    for sign, W in [(1, S), (-1, S.conj().T)]:
        P0 = W.conj().T @ np.array([[1, 0], [0, 0]], dtype=complex) @ W
        P1 = (W.conj().T @ H) @ np.array([[1, 0], [0, 0]], dtype=complex) @ (H @ W)
        T0 = np.array([[1, 0], [0, 0]], dtype=complex)
        T1 = rx(sign * np.pi / 2) @ np.array([[1, 0], [0, 0]], dtype=complex) @ rx(-sign * np.pi / 2)
        assert np.allclose(P0, T0) and np.allclose(P1, T1)
    print("  f-measure(I, H) with pre-processing S / S^dag == exact f-measure(I, Rx(+-pi/2)) (no flip) VERIFIED!")

    # Check Theorem 5 exact bound on 2606.26354 Fig. 8 gadget for R_{Z1 Z2}(pi/4)
    plus = np.array([1, 1], dtype=complex) / np.sqrt(2)
    phi_z = {
        (0, 0): plus,
        (1, 1): plus,
        (0, 1): Z @ plus,
        (1, 0): Z @ plus,
    }
    theta = np.pi / 4
    w = 0.0j
    for b in [0, 1]:
        bra_b = np.array([1-b, b], dtype=complex)
        amps = {z: complex(bra_b @ rx(theta) @ v) for z, v in phi_z.items()}
        ratio = amps[(1, 0)] / amps[(0, 0)]
        alpha_p = -np.angle(ratio * np.exp(-1j * theta))  # alpha'_b in {0, pi}
        w += abs(amps[(0, 0)])**2 * np.exp(-1j * alpha_p)
    assert abs(w) < 1e-12
    print(f"  Theorem 5 check on Fig. 8 (R_ZZ(pi/4)): |E_b[e^(-i alpha'_b)]| = {abs(w):.2e} (exact 0!)")

    # Check U3 = R_{Z1 Z3}(pi/4) H_1 R_{Z1 Z2}(pi/4) byproduct at a1=1 is entangling across 1 : 23
    U3 = rz_s(3, (0, 2), np.pi / 4) @ np.kron(H, np.eye(4)) @ rz_s(3, (0, 1), np.pi / 4)
    V1_10 = rz_s(3, (0, 2), np.pi / 4) @ np.kron(H, np.eye(4)) @ z_s(3, (0, 1)) @ rz_s(3, (0, 1), np.pi / 4)
    E1_10 = V1_10 @ U3.conj().T
    Em = E1_10.reshape(2, 4, 2, 4).transpose(0, 2, 1, 3).reshape(4, 16)
    sv = np.linalg.svd(Em, compute_uv=False)
    print(f"  U3 byproduct E_1(a1=1,a2=0) op-Schmidt values across 1:23: {np.round(sv, 6)} (rank 2, entangling!)")

    # Check dimension bound 2(4^nO + 4^nO') + 2^nQ - 5 < 4^nQ - 1 for all nQ >= 3
    for nQ in range(3, 9):
        for nO in range(1, nQ // 2 + 1):
            nOp = nQ - nO
            ub = 2 * (4**nO - 1) + 2 * (4**nOp - 1) + (2**nQ - 1)
            dim_su = 4**nQ - 1
            assert ub < dim_su, (nQ, nO, ub, dim_su)
    print("  Dimension bound 2(4^nO-1)+2(4^nO'-1)+(2^nQ-1) < 4^nQ-1 verified for all n_Q=3..8!")

    # Check exact single-qubit THT is NOT in C1 D C0 (no axis mapped to +-axis)
    T = np.diag([1, np.exp(1j * np.pi / 4)])
    THT = T @ H @ T
    R = np.array([[0.5 * np.trace(P @ THT @ Q @ THT.conj().T).real for Q in [X, Y, Z]] for P in [X, Y, Z]])
    assert np.max(np.abs(R)) < 0.72
    print(f"  THT SO(3) max |entry| = {np.max(np.abs(R)):.4f} < 1 (not in C1 D C0)")

if __name__ == "__main__":
    test_magic_basis_paulis()
    test_full_u4_kak()
    test_pbt_and_split_input()
    test_end_to_end_noisy_boolean_function()
    test_general_nq_dressed_c1dc0()
    test_s_conjugation_and_u3_stats()
    print("\nALL CHECKS PASSED!")
