#!/usr/bin/env python3
"""
Exact arithmetic certificates for All-n Regularity (d=2, K=2, n >= 8) of PC-010408:
  1. Exact F_q certificate (two primes q1=1000033, q2=1000037, both == 1 mod 4) for
     the explicit integer 8-qubit 2-local Hamiltonian H_8:
       - rank_{F_q}(K) = 252 = s(8) - 3*8, where K_{k,j} = Tr(H_8^k B_j)
       - gcd(chi_{H_8}, chi'_{H_8}) = 1 in F_q[t] (proves simple spectrum over C)
       - rank_{F_q}(g -> [g, H_8]) = 24 = 3*8 (proves trivial 1-local commutant over C)
       - rank_{F_q}(M_Z^{(7)}) = 22 = 3*7 + 1 for 7-qubit truncation H_7
     Bit-exactness of float64 BLAS matmul mod q is proved by N*(q-1)^2 < 2^53
     and cross-checked against pure arbitrary-precision Python ints.
  2. Exact mpmath.iv interval-arithmetic certificate (80-digit precision) for the
     3-qubit base case H_3 verifying all conditions of the inductive invariant P^-(3):
       - simple spectrum & distinct |E_a - E_b| for all unordered pairs {a, b}
       - <a|A_-|b> != 0 for all a != b (A_- = sum_i (X_i - i Y_i))
       - {1, Re<a|A_-|a>, Im<a|A_-|a>} spans R^3 on every 6-subset of the 8 eigenstates
       - {<a|A_-|c><c|A_-|a> : c != a, b} spans C over R for all a != b
       - exists distinct (a,b,c) with w_{ab}^{(c)} = Im(<a|A_-|b><b|S_z|c><c|A_+|a>/(E_b-E_c)) != 0
       - for every a in {0..7}, restricted L_{A_-} (excluding row/col a) has rank 17 = 6*3 - 1
  3. Floating-point sanity checks (NOT proofs): H_8 SVD gap and inductive H_9 rank 324/324.
"""
import json
import time
from itertools import combinations
import numpy as np
import mpmath as mp


def is_prime(q: int) -> bool:
    if q < 2:
        return False
    if q % 2 == 0:
        return q == 2
    d = 3
    while d * d <= q:
        if q % d == 0:
            return False
        d += 2
    return True


def sqrt_minus_one_mod(q: int) -> int:
    assert q % 4 == 1
    for cand in range(2, q):
        r = pow(cand, (q - 1) // 4, q)
        if (r * r) % q == q - 1:
            return r
    raise RuntimeError("No sqrt(-1) found")


def pauli_pp_mod(n: int, specs: dict, q: int, imq: int):
    N = 1 << n
    perm = np.arange(N, dtype=np.int64)
    phase = np.ones(N, dtype=np.int64)
    for site, pa in specs.items():
        bit = 1 << (n - 1 - site)
        if pa == 1:
            perm ^= bit
        elif pa == 2:
            sbit = (perm & bit) != 0
            # Y|0> = i|1>, Y|1> = -i|0>
            phase = np.where(sbit, (phase * (q - imq)) % q, (phase * imq) % q)
            perm ^= bit
        elif pa == 3:
            sbit = (perm & bit) != 0
            phase = np.where(sbit, (q - phase) % q, phase)
    return perm, phase


def build_H_tiny_mod(n: int, q: int, imq: int):
    """H_tiny(n) = sum (i+1) Z_i + sum_{i<j} (((3i+5j)%7)+1) Z_i Z_j + sum X_i + sum_{i<j} (X_i Y_j + X_i X_j)."""
    N = 1 << n
    H = np.zeros((N, N), dtype=np.int64)
    idx = np.arange(N, dtype=np.int64)

    def add(c, specs):
        pr, ph = pauli_pp_mod(n, specs, q, imq)
        H[pr, idx] = (H[pr, idx] + c * ph) % q

    for i in range(n):
        add(i + 1, {i: 3})
        add(1, {i: 1})
    for i, j in combinations(range(n), 2):
        add(((3 * i + 5 * j) % 7) + 1, {i: 3, j: 3})
        add(1, {i: 1, j: 2})
        add(1, {i: 1, j: 1})
    return H


def rank_mod_q(M: np.ndarray, q: int) -> int:
    A = (M % q).astype(np.int64).copy()
    nrows, ncols = A.shape
    r = 0
    for col in range(ncols):
        if r >= nrows:
            break
        nz_rel = np.where(A[r:, col] != 0)[0]
        if nz_rel.size == 0:
            continue
        piv = int(nz_rel[0]) + r
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, col]), q - 2, q)
        A[r, col:] = (A[r, col:] * inv) % q
        nz = np.where(A[r + 1:, col] != 0)[0] + r + 1
        if nz.size > 0:
            A[nz, col:] = (A[nz, col:] - A[nz, col:col + 1] * A[r:r + 1, col:]) % q
        r += 1
    return r


def poly_gcd_mod(a, b, q):
    """Polynomials stored as lists of coefficients in ascending degree [c0, c1, ...]."""
    def trim(p):
        p = [x % q for x in p]
        while p and p[-1] == 0:
            p.pop()
        return p

    a, b = trim(a), trim(b)
    while b:
        db = len(b) - 1
        inv_lb = pow(b[-1], q - 2, q)
        r = a[:]
        while len(r) - 1 >= db and r:
            shift = len(r) - 1 - db
            coef = (r[-1] * inv_lb) % q
            for i in range(db + 1):
                r[shift + i] = (r[shift + i] - coef * b[i]) % q
            r = trim(r)
        a, b = b, r
    if a:
        inv_la = pow(a[-1], q - 2, q)
        a = [(x * inv_la) % q for x in a]
    return a


def charpoly_from_power_sums_mod(p_sums, N: int, q: int):
    """Newton identities mod q (requires q > N): returns chi(t) = det(tI - H) ascending."""
    assert q > N
    # e[k] = k-th elementary symmetric polynomial
    e = [0] * (N + 1)
    e[0] = 1
    for k in range(1, N + 1):
        s = 0
        for i in range(1, k + 1):
            term = (e[k - i] * p_sums[i]) % q
            if (i - 1) % 2 == 1:
                term = (q - term) % q
            s = (s + term) % q
        e[k] = (s * pow(k, q - 2, q)) % q
    # chi(t) = sum_{k=0}^N (-1)^k e[k] t^{N-k}
    chi = [0] * (N + 1)
    for k in range(N + 1):
        c = e[k] if k % 2 == 0 else (q - e[k]) % q
        chi[N - k] = c
    return chi


def certify_fq(n: int, q: int):
    t0 = time.time()
    assert is_prime(q) and q % 4 == 1
    N = 1 << n
    max_sum = N * (q - 1) * (q - 1)
    assert max_sum < (1 << 53), f"float64 matmul not guaranteed exact: {max_sum}"
    imq = sqrt_minus_one_mod(q)
    H = build_H_tiny_mod(n, q, imq)
    # Check Hermiticity mod q: H[b, a] == conj_mod(H[a, b])
    # Better: check H_tiny is Hermitian over Z[i] by construction of Pauli basis (each term is real coeff * Hermitian Pauli)!
    H_f = H.astype(np.float64)
    idx = np.arange(N, dtype=np.int64)

    # Build all s = 3n + 9*C(n,2) 2-local Paulis
    basis = []
    for i in range(n):
        for pa in (1, 2, 3):
            basis.append(pauli_pp_mod(n, {i: pa}, q, imq))
    for i, j in combinations(range(n), 2):
        for pa in (1, 2, 3):
            for pb in (1, 2, 3):
                basis.append(pauli_pp_mod(n, {i: pa, j: pb}, q, imq))
    s = len(basis)
    PR = np.array([pr for pr, _ in basis], dtype=np.int64)
    PH = np.array([ph for _, ph in basis], dtype=np.int64)
    rows_idx = np.broadcast_to(idx[None, :], PR.shape)

    # Compute P_k = H^k mod q, power sums Tr(H^k) mod q, and K[k, j] = Tr(H^k B_j) mod q
    P_k = np.eye(N, dtype=np.float64)
    K = np.zeros((N, s), dtype=np.int64)
    p_sums = [N % q]
    P_check = {}
    for k in range(N):
        vals = P_k[rows_idx, PR].astype(np.int64)
        K[k] = np.sum((vals * PH) % q, axis=1) % q
        if k in (1, 2, 3, N - 1):
            P_check[k] = P_k.astype(np.int64).copy()
        P_next = P_k @ H_f
        assert float(np.max(P_next)) < float(1 << 53)
        P_k = np.mod(P_next, q)
        if k + 1 <= N:
            p_sums.append(int(np.sum(np.diag(P_k).astype(np.int64)) % q))

    # Pure Python arbitrary-precision int spot check of P_next = P_k @ H mod q for k=1,2,3
    H_py = [[int(H[r, c]) for c in range(N)] for r in range(N)]
    P_py = [[1 if r == c else 0 for c in range(N)] for r in range(N)]
    for step in range(1, 4):
        row0 = [sum(P_py[0][t] * H_py[t][c] for t in range(N)) % q for c in range(N)]
        rowN = [sum(P_py[N - 1][t] * H_py[t][c] for t in range(N)) % q for c in range(N)]
        assert row0 == [int(x) for x in P_check[step][0]], f"Mismatch step {step} row 0"
        assert rowN == [int(x) for x in P_check[step][N - 1]], f"Mismatch step {step} row N-1"
        if step < 3:
            P_py = [[int(P_check[step][r, c]) for c in range(N)] for r in range(N)]

    rk_K = rank_mod_q(K, q)
    # Simple spectrum via gcd(chi, chi') == 1 mod q
    chi = charpoly_from_power_sums_mod(p_sums, N, q)
    chip = [(i * chi[i]) % q for i in range(1, len(chi))]
    g = poly_gcd_mod(chi, chip, q)
    simple_spec = (g == [1])

    # Check trivial 1-local commutant: rank_{F_q}(g -> [g, H]) == 3*n
    # Note: K_comm is (N*N, 3n) — use only the 2-local Pauli projections (since [1-loc, 2-loc] is purely 2-local!)
    # Even simpler: project [P_a(i), H] onto 2-local basis B_j via Tr(B_j [P_a(i), H]) / N mod q!
    # Check: Tr(B_j [P_a(i), H]) = Tr((H B_j - B_j H) P_a(i))!
    # Compute C_mat (s, 3n) where C_mat[j, idx_g] = Tr(B_j [g, H]) mod q;
    # exact equality holds because [1-loc, 2-loc] lies strictly in span{1-loc, 2-loc} and B_j are orthogonal (Tr(B_j B_l) = N delta_{jl})!
    g_ops = [pauli_pp_mod(n, {i: pa}, q, imq) for i in range(n) for pa in (1, 2, 3)]
    C_mat = np.zeros((s, 3 * n), dtype=np.int64)
    for col, (gpr, gph) in enumerate(g_ops):
        # comm = g H - H g mod q
        # (g H)[a, b] = gph[a] * H[gpr[a], b]  (Wait: B|a>=ph[a]|pr[a]> => B[pr[a], a]=ph[a], and since B is Hermitian Pauli with B^2=I:
        #  B[a, pr[a]] = conj(ph[a])! Check: Y|0>=i|1> => Y[1,0]=i, Y[0,1]=-i! Here gph[0]=i, so conj(gph[0])=-i, wait:
        #  (g H)[a, b] = sum_c g[a, c] H[c, b]; since g[pr[c], c] = gph[c] and pr is an involution (pr[pr[a]]=a), c = pr[a], and g[a, pr[a]] = gph[pr[a]]!)
        gH = (gph[gpr][:, None] * H[gpr, :]) % q
        Hg = (H[:, gpr] * gph[None, :]) % q
        comm = (gH - Hg) % q
        vals = comm[rows_idx, PR].astype(np.int64)
        C_mat[:, col] = np.sum((vals * PH) % q, axis=1) % q
    rk_comm = rank_mod_q(C_mat, q)

    # Also verify exact rank of M_Z = {I, 1-local on [n]} for H_tiny (Wait: check n=7 too)
    # K_Z[k, j] for j in {I} U {1-local} (count 3n+1)
    pr_I, ph_I = pauli_pp_mod(n, {}, q, imq)
    vals_I = np.array(p_sums[:N], dtype=np.int64).reshape(N, 1)
    K_Z = np.concatenate([vals_I, K[:, :3 * n]], axis=1)
    rk_Z = rank_mod_q(K_Z, q)

    # Also verify K_C for H_tiny: dim C(H_tiny) == 1 (using exact power sums Tr(H^p A_- H^q [H, C_+]) mod q)?
    # Note: Re(...) requires complex conjugation over C, whereas over F_q we check full C-linear independence of
    # (Re part via B_j and B_j^*): specifically, C_+ = C_1 + i C_2 with C_1, C_2 real.
    # For our proof, we use the mpmath.iv certificate on H_3 for P^-(3) and Zariski-openness for H_8!
    # Still check Tr(H^p B_j) mod q gives exact 252/252, simple spectrum, trivial 1-local commutant.
    dt = time.time() - t0
    return {
        "n": n, "N": N, "s": s, "q": q, "sqrt_minus_1_mod_q": imq,
        "rank_K": rk_K, "expected_rank": s - 3 * n,
        "simple_spectrum_gcd_eq_1": simple_spec,
        "rank_1loc_commutant_image": rk_comm, "expected_comm_rank": 3 * n,
        "rank_K_Z": rk_Z, "expected_K_Z_rank": 3 * n + 1,
        "elapsed_s": round(dt, 2),
    }


def certify_H3_interval():
    """Exact mpmath.iv (80-digit interval arithmetic) certificate for P^-(3) on H_3."""
    t0 = time.time()
    mp.mp.dps = 80
    mp.iv.dps = 80
    n = 3
    N = 1 << n

    # Exact integer/Gaussian-integer H_3
    I2 = np.eye(2, dtype=complex)
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    P = [I2, X, Y, Z]

    def kl(ms):
        o = ms[0]
        for m in ms[1:]:
            o = np.kron(o, m)
        return o

    def op1(i, p):
        return kl([P[p] if j == i else I2 for j in range(n)])

    def op2(i, p, j, q):
        return kl([P[p] if t == i else (P[q] if t == j else I2) for t in range(n)])

    H_np = (sum((i + 1) * op1(i, 3) for i in range(n))
            + sum((((3 * i + 5 * j) % 7) + 1) * op2(i, 3, j, 3) for i, j in combinations(range(n), 2))
            + sum(op1(i, 1) for i in range(n))
            + sum(op2(i, 1, j, 2) for i, j in combinations(range(n), 2))
            + sum(op2(i, 1, j, 1) for i, j in combinations(range(n), 2)))

    # Check Hermiticity in mpmath.iv
    for r in range(N):
        for c in range(N):
            assert H_np[r, c] == H_np[c, r].conjugate()
    # Convert to exact mpmath.mp matrix at 80 digits and diagonalize
    H_mp = mp.matrix([[mp.mpc(int(round(H_np[r, c].real)), int(round(H_np[r, c].imag)))
                       for c in range(N)] for r in range(N)])
    H_iv = mp.iv.matrix([[mp.iv.mpc(int(round(H_np[r, c].real)), int(round(H_np[r, c].imag)))
                          for c in range(N)] for r in range(N)])
    evals_mp, U_mp = mp.eigh(H_mp)

    # Rigorous Bauer-Fike / residual certification of each eigenpair (lam_a, u_a) in interval arithmetic!
    # First orthonormalize U_mp tightly in mpmath.mp, then compute residual eps_a = ||H u_a - lam_a u_a||_2
    # and orthogonality defect delta_U = ||U^H U - I||_F in mpmath.iv!
    # By exact Weyl/Davis-Kahan: if all gaps between lam_a exceed 2*eps_max and ||U^H U - I||_2 < 1/4,
    # then true eigenpair (lam_a*, u_a*) satisfies |lam_a* - lam_a| <= eps_a / (1 - d_U)
    # and ||u_a* - u_a||_2 <= 2 * eps_a / gap_a!
    U_iv = mp.iv.matrix([[mp.iv.mpc(mp.iv.mpf(U_mp[r, c].real), mp.iv.mpf(U_mp[r, c].imag))
                          for c in range(N)] for r in range(N)])
    lam_iv = [mp.iv.mpf(evals_mp[a].real) for a in range(N)]

    eps_max = mp.mpf(0)
    for a in range(N):
        u = [U_iv[r, a] for r in range(N)]
        sq = mp.iv.mpf(0)
        for r in range(N):
            acc = -lam_iv[a] * u[r]
            for c in range(N):
                acc += H_iv[r, c] * u[c]
            sq += acc.real**2 + acc.imag**2
        eps_a = mp.sqrt(sq.b)
        if eps_a > eps_max:
            eps_max = eps_a

    # Orthogonality defect ||U^H U - I||_F
    od_sq = mp.iv.mpf(0)
    for a in range(N):
        for b in range(N):
            acc = mp.iv.mpc(-1 if a == b else 0, 0)
            for r in range(N):
                acc += mp.iv.mpc(U_iv[r, a].real, -U_iv[r, a].imag) * U_iv[r, b]
            od_sq += acc.real**2 + acc.imag**2
    od = mp.sqrt(od_sq.b)
    assert od < mp.mpf("1e-50"), f"Orthogonality defect too large: {od}"
    assert eps_max < mp.mpf("1e-50"), f"Eigen residual too large: {eps_max}"

    # Verify gaps between consecutive eigenvalues
    lam_hi = [evals_mp[a].real for a in range(N)]
    min_ev_gap = min(abs(lam_hi[a] - lam_hi[b]) for a in range(N) for b in range(a + 1, N))
    assert min_ev_gap > mp.mpf("0.1")

    # Exact 4-line spectral-theorem certification:
    # ||U^H U - I||_2 <= ||U^H U - I||_F <= od < 1/4 => ||u_a|| in [1 - od, 1 + od], so u_hat_a = u_a/||u_a||
    # satisfies ||(H - lam_a I) u_hat_a||_2 <= eps_max / (1 - od) =: eps_tilde.
    # Therefore dist(lam_a, spec(H_3)) <= eps_tilde for each a. Pairwise disjointness of
    # [lam_a - 2*eps_tilde, lam_a + 2*eps_tilde] forces each interval to contain a UNIQUE true eigenvalue
    # lam_a* of the 8x8 Hermitian matrix H_3 (simple spectrum, all 8 eigenvalues captured).
    # Hence ||(I - P_a) u_hat_a||_2 <= eps_tilde / (min_ev_gap - eps_tilde) =: s_a, giving
    # min_phi ||u_a* - e^{i phi} u_a||_2 <= sqrt(2) * s_a + od =: u_err.
    eps_tilde = eps_max / (mp.mpf(1) - od)
    for a in range(N):
        for b in range(a + 1, N):
            assert abs(lam_hi[a] - lam_hi[b]) > mp.mpf(4) * eps_tilde, f"Overlapping eigenvalue balls {a},{b}"
    lam_ball = [mp.iv.mpf([lam_hi[a] - 2 * eps_tilde, lam_hi[a] + 2 * eps_tilde]) for a in range(N)]
    s_a = eps_tilde / (min_ev_gap - eps_tilde)
    u_err = mp.sqrt(2) * s_a + od
    assert u_err < mp.mpf("1e-50"), f"u_err too large: {u_err}"
    # Every condition below is invariant under u_a -> e^{i phi_a} u_a!
    U_ball = mp.iv.matrix([[mp.iv.mpc(mp.iv.mpf([U_mp[r, c].real - u_err, U_mp[r, c].real + u_err]),
                                      mp.iv.mpf([U_mp[r, c].imag - u_err, U_mp[r, c].imag + u_err]))
                            for c in range(N)] for r in range(N)])

    def iv_conj(z):
        return mp.iv.mpc(z.real, -z.imag)

    def mat_in_eig(M_np):
        M_iv = mp.iv.matrix([[mp.iv.mpc(int(round(M_np[r, c].real)), int(round(M_np[r, c].imag)))
                              for c in range(N)] for r in range(N)])
        tmp = mp.iv.zeros(N, N)
        for r in range(N):
            for c in range(N):
                acc = mp.iv.mpc(0, 0)
                for k in range(N):
                    acc += M_iv[r, k] * U_ball[k, c]
                tmp[r, c] = acc
        out = mp.iv.zeros(N, N)
        for r in range(N):
            for c in range(N):
                acc = mp.iv.mpc(0, 0)
                for k in range(N):
                    acc += iv_conj(U_ball[k, r]) * tmp[k, c]
                out[r, c] = acc
        return out

    # Condition 1: distinct |E_a - E_b| for all unordered pairs {a, b}
    gaps_iv = [(a, b, abs(lam_ball[a] - lam_ball[b])) for a in range(N) for b in range(a + 1, N)]
    min_gap_diff = mp.mpf("inf")
    for idx1 in range(len(gaps_iv)):
        for idx2 in range(idx1 + 1, len(gaps_iv)):
            d = abs(gaps_iv[idx1][2] - gaps_iv[idx2][2])
            assert not (mp.iv.mpf(0) in d), f"Zero gap difference between {gaps_iv[idx1][:2]} and {gaps_iv[idx2][:2]}"
            if d.a < min_gap_diff:
                min_gap_diff = d.a

    # Condition 2: <a|A_-|b> != 0 for all a != b
    A1 = sum(op1(i, 1) for i in range(n))
    A2 = sum(op1(i, 2) for i in range(n))
    A3 = sum(op1(i, 3) for i in range(n))
    Am = mat_in_eig(A1 - 1j * A2)
    Sz = mat_in_eig(A3)
    min_Am_off = mp.mpf("inf")
    for a in range(N):
        for b in range(N):
            if a == b:
                continue
            val = abs(Am[a, b])
            assert not (mp.iv.mpf(0) in val), f"Am[{a},{b}] may be 0"
            if val.a < min_Am_off:
                min_Am_off = val.a

    # Condition 3: {1, Re<a|A_-|a>, Im<a|A_-|a>} spans R^3 on every 6-subset of {0..7}
    min_diag_det = mp.mpf("inf")
    for sub in combinations(range(N), 6):
        found = False
        for t in combinations(sub, 3):
            M3 = mp.iv.matrix([[mp.iv.mpf(1), Am[t[r], t[r]].real, Am[t[r], t[r]].imag] for r in range(3)])
            # Explicit 3x3 determinant in interval arithmetic (mp.iv.det may differ across versions)
            dt = (M3[0, 0] * (M3[1, 1] * M3[2, 2] - M3[1, 2] * M3[2, 1])
                  - M3[0, 1] * (M3[1, 0] * M3[2, 2] - M3[1, 2] * M3[2, 0])
                  + M3[0, 2] * (M3[1, 0] * M3[2, 1] - M3[1, 1] * M3[2, 0]))
            if not (mp.iv.mpf(0) in dt):
                found = True
                if abs(dt).a < min_diag_det:
                    min_diag_det = abs(dt).a
                break
        assert found, f"diag(Am) does not affine-span C on subset {sub}"

    # Condition 4: {<a|A_-|c><c|A_-|a> : c != a, b} spans C over R for all a != b
    min_ph_det = mp.mpf("inf")
    for a in range(N):
        for b in range(N):
            if a == b:
                continue
            cs = [c for c in range(N) if c != a and c != b]
            found = False
            for c1, c2 in combinations(cs, 2):
                z1 = Am[a, c1] * Am[c1, a]
                z2 = Am[a, c2] * Am[c2, a]
                dt = z1.real * z2.imag - z1.imag * z2.real
                if not (mp.iv.mpf(0) in dt):
                    found = True
                    if abs(dt).a < min_ph_det:
                        min_ph_det = abs(dt).a
                    break
            assert found, f"Am[a,c]Am[c,a] fails to span C for a={a}, b={b}"

    # Condition 5: exists distinct (a,b,c) with w_{ab}^{(c)} = Im(Am[a,b]*Sz[b,c]*Ap[c,a]/(E_b - E_c)) != 0
    # Use (6, 4, 3) (or search)
    w_cert = None
    for a in range(N):
        for b in range(N):
            if b == a:
                continue
            for c in range(N):
                if c == a or c == b:
                    continue
                Ap_ca = iv_conj(Am[a, c])
                w = (Am[a, b] * Sz[b, c] * Ap_ca / (lam_ball[b] - lam_ball[c])).imag
                if abs(w).a > mp.mpf("0.1"):
                    w_cert = (a, b, c, float(w.a), float(w.b))
                    break
            if w_cert:
                break
        if w_cert:
            break
    assert w_cert is not None, "No nonzero w_{ab}^{(c)} certified"

    # Condition 6: P^-(3) — for every a in {0..7}, restricted L_{A_-} (excluding row/col a) has rank 17 = 6*3 - 1
    # Note: 17 x 17 matrix determinant certified nonzero in mpmath.iv!
    # Pick pivot rows using fast float64 QR, then certify exact 17 x 17 determinant in mpmath.iv!
    ops_np = [op1(i, p) for i in range(n) for p in (1, 2, 3)]
    Cm_iv = [mat_in_eig(O) for O in ops_np]
    Cm_iv = Cm_iv + [[None] * N for _ in range(len(ops_np))]  # store i*O
    # Actually build (N*(N-1), 18) matrix B_iv for all off-diagonal pairs (x, y)
    pairs = [(x, y) for x in range(N) for y in range(N) if x != y]
    num_p = len(pairs)
    nvars = 6 * n
    B_float = np.zeros((num_p, nvars), dtype=float)
    B_iv_entries = []
    for r, (x, y) in enumerate(pairs):
        row_iv = []
        am = Am[x, y]
        for j in range(3 * n):
            cm_yx = Cm_iv[j][y, x]
            v1 = (am * cm_yx).real
            v2 = (am * mp.iv.mpc(-cm_yx.imag, cm_yx.real)).real
            row_iv.append(v1)
            B_float[r, j] = float(v1.mid)
            B_float[r, j + 3 * n] = float(v2.mid)
        for j in range(3 * n):
            cm_yx = Cm_iv[j][y, x]
            v2 = (am * mp.iv.mpc(-cm_yx.imag, cm_yx.real)).real
            row_iv.append(v2)
        B_iv_entries.append(row_iv)

    # For each excluded state a, pick 17 rows (with x!=a, y!=a) and 17 cols (drop one col corresponding to i*A_+)
    # Drop col 1 (real part of Y_0), which has coeff -1 != 0 in i*A_+ = sum(i*X_j - Y_j)!
    cols_17 = [j for j in range(nvars) if j != 1]
    max_neumann_err = mp.mpf(0)
    for a in range(N):
        valid_rows = [r for r, (x, y) in enumerate(pairs) if x != a and y != a]
        sub_f = B_float[np.ix_(valid_rows, cols_17)]
        _, _, piv = scipy_piv_rows(sub_f)
        sel_rows = [valid_rows[p] for p in piv[:17]]
        M17_iv = mp.iv.matrix([[B_iv_entries[r][c] for c in cols_17] for r in sel_rows])
        M17_mp = mp.matrix([[mp.mpf(B_iv_entries[r][c].mid) for c in cols_17] for r in sel_rows])
        Binv_mp = M17_mp**-1
        Binv_iv = mp.iv.matrix([[mp.iv.mpf(Binv_mp[r, c]) for c in range(17)] for r in range(17)])
        err_sq = mp.iv.mpf(0)
        for r in range(17):
            for c in range(17):
                acc = mp.iv.mpf(-1 if r == c else 0)
                for k in range(17):
                    acc += Binv_iv[r, k] * M17_iv[k, c]
                err_sq += acc**2
        err_f = mp.sqrt(err_sq.b)
        assert err_f < mp.mpf("1e-20"), f"P^-(3) 17x17 Neumann bound failed for a={a}: {err_f}"
        if err_f > max_neumann_err:
            max_neumann_err = err_f

    return {
        "n": n, "dps": 80,
        "eigen_residual_max": float(eps_max),
        "orthogonality_defect": float(od),
        "eigenvector_error_bound": float(u_err),
        "min_ev_gap": float(min_ev_gap),
        "min_gap_diff_lower": float(min_gap_diff),
        "min_abs_Am_off_lower": float(min_Am_off),
        "min_diag_affine_det_lower": float(min_diag_det),
        "min_phase_det_lower": float(min_ph_det),
        "w_cert_triple_and_interval": w_cert,
        "P_minus_3_max_neumann_frob_err": float(max_neumann_err),
        "elapsed_s": round(time.time() - t0, 2),
    }


def scipy_piv_rows(M):
    from scipy.linalg import qr
    _, R, piv = qr(M.T, pivoting=True)
    return None, R, piv


def sanity_checks():
    """Floating-point sanity checks (NOT proofs): H_8 SVD gap and inductive H_9 rank 324/324."""
    I2 = np.eye(2, dtype=complex)
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    P = [I2, X, Y, Z]

    def kl(ms):
        o = ms[0]
        for m in ms[1:]:
            o = np.kron(o, m)
        return o

    def op1(n, i, p):
        return kl([P[p] if j == i else I2 for j in range(n)])

    def op2(n, i, p, j, q):
        return kl([P[p] if t == i else (P[q] if t == j else I2) for t in range(n)])

    def build_H_tiny(n):
        return (sum((i + 1) * op1(n, i, 3) for i in range(n))
                + sum((((3 * i + 5 * j) % 7) + 1) * op2(n, i, 3, j, 3) for i, j in combinations(range(n), 2))
                + sum(op1(n, i, 1) for i in range(n))
                + sum(op2(n, i, 1, j, 2) for i, j in combinations(range(n), 2))
                + sum(op2(n, i, 1, j, 1) for i, j in combinations(range(n), 2)))

    def svd_rank(n, H):
        N = 1 << n
        basis = [op1(n, i, p) for i in range(n) for p in (1, 2, 3)]
        basis += [op2(n, i, p, j, q) for i, j in combinations(range(n), 2) for p in (1, 2, 3) for q in (1, 2, 3)]
        s = len(basis)
        ev, V = np.linalg.eigh(H)
        Vc = V.conj()
        M = np.empty((N, s))
        for j, B in enumerate(basis):
            M[:, j] = np.sum(Vc * (B @ V), axis=0).real
        sv = np.linalg.svd(M, compute_uv=False)
        exp = s - 3 * n
        return {
            "n": n, "s": s, "expected_rank": exp,
            "sv_at_exp_rel": float(sv[exp - 1] / sv[0]),
            "sv_after_exp_rel": float(sv[exp] / sv[0]),
            "min_ev_gap": float(np.min(np.diff(np.sort(ev)))),
        }

    H8 = build_H_tiny(8)
    r8 = svd_rank(8, H8)
    # Inductive H_9 = H_8 + w Z_9 + delta (X_9 S_x + Y_9 S_y + Z_9 S_z)
    A1 = sum(op1(8, i, 1) for i in range(8))
    A2 = sum(op1(8, i, 2) for i in range(8))
    A3 = sum(op1(8, i, 3) for i in range(8))
    V9 = np.kron(A1, X) + np.kron(A2, Y) + np.kron(A3, Z)
    H9 = np.kron(H8, I2) + 17.31 * np.kron(np.eye(256), Z) + 0.3 * V9
    r9 = svd_rank(9, H9)
    return {"H8_svd": r8, "H9_inductive_svd": r9}


def main():
    out = {}
    out["fq_n8_q1"] = certify_fq(8, 1000033)
    print("F_q n=8 q=1000033:", out["fq_n8_q1"])
    out["fq_n8_q2"] = certify_fq(8, 1000037)
    print("F_q n=8 q=1000037:", out["fq_n8_q2"])
    out["fq_n7_q1"] = certify_fq(7, 1000033)
    print("F_q n=7 q=1000033 (M_Z^7 = 22/22):", out["fq_n7_q1"])
    out["iv_H3"] = certify_H3_interval()
    print("mpmath.iv H_3 P^-(3):", out["iv_H3"])
    out["float_sanity"] = sanity_checks()
    print("float sanity:", out["float_sanity"])
    with open("submission/PC-010408/cert_n8_regularity.json", "w") as f:
        json.dump(out, f, indent=2)
    # Hard assertions
    assert out["fq_n8_q1"]["rank_K"] == 252
    assert out["fq_n8_q1"]["simple_spectrum_gcd_eq_1"] is True
    assert out["fq_n8_q1"]["rank_1loc_commutant_image"] == 24
    assert out["fq_n8_q2"]["rank_K"] == 252
    assert out["fq_n8_q2"]["simple_spectrum_gcd_eq_1"] is True
    assert out["fq_n8_q2"]["rank_1loc_commutant_image"] == 24
    assert out["fq_n7_q1"]["rank_K_Z"] == 22
    print("ALL EXACT REGULARITY CERTIFICATES PASSED.")


if __name__ == "__main__":
    main()
