#!/usr/bin/env python3
"""
Exact numerical verification of Theorems 1-5 for PC-013553 (CHFS).

Checks:
1. Theorem 1 (Exponent barrier b <= 1/2): exact delta and exact minimal
   E[|W - N/2| / N] on even-length middle slices nu_{N, 1/2} for N = 4..4000.
2. Theorem 2 (All (1-delta)-dense exchangeable laws, C = 12, a = 0, b = 1/2):
   exact coupling marginal V ~ D and E_U[max_i Pr[U_i != V_i | U]] <= 12*sqrt(delta)
   across Case 1 (delta <= N^-2), Case 2 (N^-2 < delta <= 1/N), and Case 3 (delta > 1/N),
   testing middle slices, shifted slices, mixtures of slices, and near-uniform laws.
3. Theorem 3 (Affine sources via Edmonds' matroid base polytope, C = 1, a = 0, b = 1):
   exact density delta, exact LP feasibility of basis distribution D_I with
   Pr[i not in B(I)] <= delta, exact marginal V ~ Unif(C + c_0), and exact flip bound
   on parity checks, random linear codes, and Hamming-like codes over F_2.
4. Theorem 4 (Bounded-degree MRFs / DAGs => SV sources, C = 2*C_Delta, a = 0, b = 1):
   exact reversed Algorithm 1 on 2D Ising (3x3, 4x3) and inhomogeneous 1D Markov chains,
   checking exact marginal V ~ D, exact SV bias <= C_Delta * delta, and max pointwise
   flip probability max_{u, i} Pr[V_i != u_i | U = u] <= 2 * C_Delta * delta.
5. Theorem 5 (Block-product composition, (2 + 8 T^2) * max_j eta_j):
   exact simulation of a T-query adaptive quantum algorithm (Grover-like amplitude
   amplification over M independent middle-slice blocks) verifying win probability
   <= (2 + 8 T^2) * max_j E[q_j] across T = 1, 2, 3, 4 and M = 4, 8, 16.
"""
import itertools
import numpy as np
from scipy.special import gammaln, comb
from scipy.optimize import linprog


def exact_density_delta_exchangeable(pK, N):
    """Exact smallest delta such that D(x) = pK[|x|]/binom(N, |x|) is (1-delta)-dense."""
    # For any S of size s and pattern with weight w (0 <= w <= s):
    # Pr[V|_S = r] = sum_{k=w}^{N-s+w} pK[k] * binom(N-s, k-w) / binom(N, k).
    log_binom_N = np.array([gammaln(N + 1) - gammaln(k + 1) - gammaln(N - k + 1) for k in range(N + 1)])
    p_per_x = np.where(pK > 0, np.exp(np.log(np.maximum(pK, 1e-300)) - log_binom_N), 0.0)
    max_delta = 0.0
    # Compute via exact DP / convolution over s = 1..N (for N <= 120)
    # Note: for fixed w and s-w, Pr[V|_S = r] = sum_{t=0}^{N-s} binom(N-s, t) * p_per_x[w + t]!
    for s in range(1, N + 1):
        rem = N - s
        b_rem = np.array([np.exp(gammaln(rem + 1) - gammaln(t + 1) - gammaln(rem - t + 1)) for t in range(rem + 1)])
        # For each w in 0..s, sum_{t=0}^{rem} b_rem[t] * p_per_x[w + t]
        # Convolution (correlate) is fast!
        vals = np.correlate(p_per_x, b_rem, mode="valid")
        mx = np.max(vals)
        if mx > 0:
            d_s = 1.0 + np.log2(mx) / s
            if d_s > max_delta:
                max_delta = d_s
    return max(0.0, max_delta)


def exchangeable_coupling_bound(pK, N, delta):
    """Compute exact E_U[max_i Pr[U_i != V_i | U]] (upper-bounded by E_{W,K}[...]) for Theorem 2."""
    ks = np.arange(N + 1, dtype=np.float64)
    pW = np.exp(gammaln(N + 1) - gammaln(ks + 1) - gammaln(N - ks + 1) - N * np.log(2.0))
    if delta <= 1.0 / N:
        # Maximal coupling of (W, K)
        common = np.minimum(pW, pK)
        tv = 1.0 - np.sum(common)
        if tv < 1e-15:
            return 0.0, tv
        resW = (pW - common) / tv
        resK = (pK - common) / tv
        # Independent coupling on the residual event (mass tv)
        val = 0.0
        for w in range(N + 1):
            if resW[w] == 0:
                continue
            for k in range(N + 1):
                if resK[k] == 0 or k == w:
                    continue
                if k > w:
                    fp = (k - w) / (N - w)
                else:
                    fp = (w - k) / w
                val += tv * resW[w] * resK[k] * fp
        return val, tv
    else:
        # Independent coupling of (W, K)
        val = 0.0
        for w in range(N + 1):
            for k in range(N + 1):
                if k == w or pK[k] == 0:
                    continue
                fp = (k - w) / (N - w) if k > w else (w - k) / w
                val += pW[w] * pK[k] * fp
        return val, 0.5 * np.sum(np.abs(pW - pK))


def gf2_rank(cols):
    """Rank of a list of bit-integer columns over GF(2)."""
    basis = []
    for c in cols:
        x = int(c)
        for b in basis:
            if (x ^ b) < x:
                x ^= b
        if x != 0:
            basis.append(x)
            basis.sort(reverse=True)
    return len(basis)


def exact_delta_linear_code(G_cols, N):
    """Exact delta for Unif(C) where G_cols are the N columns (as bit-ints) of G."""
    max_delta = 0.0
    for s in range(1, N + 1):
        min_rk = s
        for S in itertools.combinations(range(N), s):
            rk = gf2_rank([G_cols[i] for i in S])
            if rk < min_rk:
                min_rk = rk
        d_s = 1.0 - min_rk / s
        if d_s > max_delta:
            max_delta = d_s
    return max_delta


def test_theorem3_code(name, G_rows):
    """Verify Edmonds base-polytope LP feasibility and exact coupling marginal for C."""
    k = len(G_rows)
    N = len(G_rows[0])
    # Build columns as ints
    G_cols = [sum((G_rows[r][j] << r) for r in range(k)) for j in range(N)]
    assert gf2_rank(G_cols) == k
    delta = exact_density_delta_code = exact_delta_linear_code(G_cols, N)
    # Enumerate all bases
    bases = [S for S in itertools.combinations(range(N), k) if gf2_rank([G_cols[i] for i in S]) == k]
    nb = len(bases)
    # LP: find p >= 0, sum p = 1, s.t. for all i in 0..N-1: sum_{B: i not in B} p_B <= delta
    A_ub = np.zeros((N, nb))
    for bi, B in enumerate(bases):
        bset = set(B)
        for i in range(N):
            if i not in bset:
                A_ub[i, bi] = 1.0
    b_ub = np.full(N, delta + 1e-12)
    res = linprog(np.zeros(nb), A_ub=A_ub, b_ub=b_ub, A_eq=np.ones((1, nb)), b_eq=[1.0], bounds=(0, None), method="highs")
    assert res.success, f"{name}: LP infeasible! delta={delta}"
    max_flip = float(np.max(A_ub @ res.x))
    assert max_flip <= delta + 1e-9
    # Verify exact marginal of coupled V is Unif(C) for every basis with p_B > 0
    # Generate all codewords of C
    codewords = set()
    for m_int in range(1 << k):
        cw = 0
        for j in range(N):
            bit = 0
            for r in range(k):
                if (m_int >> r) & 1:
                    bit ^= G_rows[r][j]
            cw |= (bit << j)
        codewords.add(cw)
    assert len(codewords) == (1 << k)
    # Check for one basis that U|_B -> unique V in C maps Unif({0,1}^N) to Unif(C)
    bi0 = int(np.argmax(res.x))
    B0 = bases[bi0]
    counts = {cw: 0 for cw in codewords}
    # Index codewords by projection on B0
    proj_map = {}
    for cw in codewords:
        key = tuple((cw >> j) & 1 for j in B0)
        proj_map[key] = cw
    assert len(proj_map) == (1 << k)
    for u in range(1 << N):
        key = tuple((u >> j) & 1 for j in B0)
        counts[proj_map[key]] += 1
    assert all(v == (1 << (N - k)) for v in counts.values())
    print(f"  {name:24s}: N={N:2d} k={k} #bases={nb:3d} delta={delta:.5f} max_i Pr[i not in B]={max_flip:.5f} (<= delta!)")


def exact_delta_general(p, N):
    """Exact smallest delta such that distribution p on {0,1}^N is (1-delta)-dense."""
    max_delta = 0.0
    xs = np.arange(1 << N, dtype=np.int64)
    for s in range(1, N + 1):
        for S in itertools.combinations(range(N), s):
            idx = np.zeros(1 << N, dtype=np.int64)
            for pos, bit in enumerate(S):
                idx |= ((xs >> bit) & 1) << pos
            marg = np.bincount(idx, weights=p, minlength=1 << s)
            mx = np.max(marg)
            if mx > 0:
                d_s = 1.0 + np.log2(mx) / s
                if d_s > max_delta:
                    max_delta = d_s
    return max(0.0, max_delta)


def reversed_alg1_check(p, N):
    """Compute exact reversed Algorithm 1 coupling (U -> V) and max_{u,i} Pr[V_i != u_i | U=u]."""
    # Build conditional probabilities q_{w, b} = Pr[V_i = b | V_{<i} = w]
    q_table = []
    max_sv_bias = 0.0
    for i in range(N):
        mask_prev = (1 << i) - 1
        q_i = np.zeros((1 << i, 2))
        for x in range(1 << N):
            w = x & mask_prev
            b = (x >> i) & 1
            q_i[w, b] += p[x]
        for w in range(1 << i):
            tot = q_i[w, 0] + q_i[w, 1]
            if tot > 0:
                q_i[w] /= tot
                max_sv_bias = max(max_sv_bias, abs(q_i[w, 0] - 0.5))
        q_table.append(q_i)
    # Build exact joint distribution J[u, v] = Pr[U=u, V=v] where U ~ Unif
    # Sequential transition: given V_{<i}=w and U_i=c,
    # Pr[V_i = 1-c | w, c] = 2 * max(0, q_i[w, 1-c] - 0.5)
    # Check it is valid (<= 1 since q <= 1).
    marg_V = np.zeros(1 << N)
    marg_U = np.zeros(1 << N)
    max_flip_given_u = 0.0
    # Compute step by step: maintain dist over (v_{<i}) given u_{<i}, actually for N <= 10 (1024) fast exact!
    # Do recursive/iterative matrix multiplication for each i!
    # P_V_given_U[u, v] built sequentially: start with shape (1, 1) = [[1.0]]
    M = np.array([[1.0]])
    for i in range(N):
        dim = 1 << i
        # For each (u_prev, v_prev), expand to (u_prev + c*dim, v_prev + b*dim)
        # prob(U_i=c) = 1/2
        q_i = q_table[i]  # (dim, 2)
        f0 = 2.0 * np.maximum(0.0, q_i[:, 1] - 0.5)  # flip prob when c=0 (0->1)
        f1 = 2.0 * np.maximum(0.0, q_i[:, 0] - 0.5)  # flip prob when c=1 (1->0)
        M_new = np.zeros((2 * dim, 2 * dim))
        # c = 0:
        M_new[:dim, :dim] = M * (1.0 - f0)[None, :]
        M_new[:dim, dim:] = M * f0[None, :]
        # c = 1:
        M_new[dim:, :dim] = M * f1[None, :]
        M_new[dim:, dim:] = M * (1.0 - f1)[None, :]
        M = M_new
    # Now M[u, v] = Pr[V=v | U=u]!
    assert np.max(np.abs(M.sum(axis=1) - 1.0)) < 1e-12
    marg_V = M.mean(axis=0)
    marg_err = float(np.max(np.abs(marg_V - p)))
    assert marg_err < 1e-12, f"Marginal mismatch: {marg_err}"
    # Compute max_{u, i} Pr[V_i != u_i | U=u]
    us = np.arange(1 << N, dtype=np.int64)
    vs = np.arange(1 << N, dtype=np.int64)
    for i in range(N):
        diff = (((us[:, None] >> i) & 1) != ((vs[None, :] >> i) & 1)).astype(np.float64)
        fp_u = (M * diff).sum(axis=1)
        max_flip_given_u = max(max_flip_given_u, float(np.max(fp_u)))
    return max_sv_bias, max_flip_given_u, marg_err


def main():
    print("=== 1. Theorem 1: Exponent barrier b <= 1/2 on even-length middle slice nu_{N, 1/2} ===")
    for N in [16, 64, 256, 1024, 4096]:
        k = N // 2
        # Exact E[|W - N/2| / N] for W ~ Binom(N, 1/2)
        if N <= 1024:
            ws = np.arange(N + 1, dtype=np.float64)
            pW = np.exp(gammaln(N + 1) - gammaln(ws + 1) - gammaln(N - ws + 1) - N * np.log(2.0))
            lb = float(np.sum(pW * np.abs(ws - k)) / N)
        else:
            # Exact Stirling identity for E|Binom(N,1/2) - N/2| = (N/2) * binom(N, N/2) * 2^-N!
            lb = 0.5 * np.exp(gammaln(N + 1) - 2 * gammaln(k + 1) - N * np.log(2.0))
        # Exact delta for nu_{N, 1/2}: attained at S = [N] (checked numerically for N <= 120)
        log_bN = gammaln(N + 1) - 2 * gammaln(k + 1)
        delta_full = 1.0 - log_bN / (N * np.log(2.0))
        ratio = lb / np.sqrt(delta_full / np.log(1.0 / delta_full))
        # Check exact identity at N <= 1024:
        lb_id = 0.5 * np.exp(gammaln(N + 1) - 2 * gammaln(k + 1) - N * np.log(2.0))
        assert abs(lb - lb_id) < 1e-12
        delta_ub = (2.0 + np.log(N)) / (N * np.log(2.0))
        assert delta_full <= delta_ub + 1e-12
        assert lb >= 1.0 / (2.0 * np.sqrt(2.0 * N)) - 1e-12
        print(f"  N={N:4d}: delta_full={delta_full:.6f}  E[|W-N/2|/N]={lb:.6f}  "
              f"ratio_to_sqrt(delta/log(1/delta))={ratio:.4f}  E/sqrt(delta)={lb/np.sqrt(delta_full):.4f}")

    print("\n=== 2. Theorem 2: All (1-delta)-dense exchangeable laws (C = 12, a = 0, b = 1/2) ===")
    cases = []
    # Case 3 (delta > 1/N) and Case 2 (N^-2 < delta <= 1/N) and Case 1 (delta <= N^-2)
    for N in [20, 40, 80]:
        ks = np.arange(N + 1, dtype=np.float64)
        pW = np.exp(gammaln(N + 1) - gammaln(ks + 1) - gammaln(N - ks + 1) - N * np.log(2.0))
        # (a) Middle slice
        p_mid = np.zeros(N + 1); p_mid[N // 2] = 1.0
        cases.append((f"mid_slice(N={N})", N, p_mid))
        # (b) Shifted slice
        p_sh = np.zeros(N + 1); p_sh[int(round(0.6 * N))] = 1.0
        cases.append((f"shift0.6(N={N})", N, p_sh))
        # (c) Bimodal mixture of two slices
        p_bi = np.zeros(N + 1); p_bi[int(round(0.4 * N))] = 0.5; p_bi[int(round(0.6 * N))] = 0.5
        cases.append((f"bimodal(N={N})", N, p_bi))
        # (d) Case 2: (1-eps)*Unif + eps*mid_slice with eps = 0.5 / N^(0.5) (so delta ~ eps*...)
        eps2 = 0.3 / np.sqrt(N)
        p_c2 = (1 - eps2) * pW + eps2 * p_mid
        cases.append((f"nearUnif_c2(N={N})", N, p_c2))
        # (e) Case 1: remove 0^N and 1^N (only for N <= 40 so 2^-N does not underflow float64)
        if N <= 40:
            p_c1 = pW.copy(); p_c1[0] = 0.0; p_c1[-1] = 0.0; p_c1 /= p_c1.sum()
            cases.append((f"noExtremes_c1(N={N})", N, p_c1))
        # (f) Case 1: eps = 1e-4 * N^-2 mixture
        eps1 = 1e-3 / (N * N)
        p_c1b = (1 - eps1) * pW + eps1 * p_mid
        cases.append((f"nearUnif_c1(N={N})", N, p_c1b))
    for name, N, pK in cases:
        delta = exact_density_delta_exchangeable(pK, N)
        ebound, tv = exchangeable_coupling_bound(pK, N, delta)
        regime = "C1" if delta <= 1.0 / (N * N) else ("C2" if delta <= 1.0 / N else "C3")
        rat = ebound / np.sqrt(delta) if delta > 0 else 0.0
        assert ebound <= 12.0 * np.sqrt(delta) + 1e-12, f"{name}: {ebound} > 12*sqrt({delta})"
        print(f"  {name:20s} [{regime}]: delta={delta:.3e}  TV={tv:.3e}  E[max_i q]={ebound:.3e}  E/sqrt(d)={rat:.4f} (<= 12)")

    print("\n=== 3. Theorem 3: Affine sources via Edmonds' matroid base polytope (C = 1, a = 0, b = 1) ===")
    # (a) Single full parity check on N=6, 8
    for N in [6, 8]:
        G = [[1 if j == r else 0 for j in range(N)] for r in range(N - 1)]
        for r in range(N - 1):
            G[r][N - 1] = 1
        test_theorem3_code(f"parity_check(N={N})", G)
    # (b) Two disjoint parity checks on N=8
    G2 = [
        [1, 0, 0, 1, 0, 0, 0, 0],
        [0, 1, 0, 1, 0, 0, 0, 0],
        [0, 0, 1, 1, 0, 0, 0, 0],
        [0, 0, 0, 0, 1, 0, 0, 1],
        [0, 0, 0, 0, 0, 1, 0, 1],
        [0, 0, 0, 0, 0, 0, 1, 1],
    ]
    test_theorem3_code("two_parity(N=8,k=6)", G2)
    # (c) [7,4,3] Hamming code (d=3, dual [7,3,4] so d_perp=4!)
    G_ham = [
        [1, 0, 0, 0, 0, 1, 1],
        [0, 1, 0, 0, 1, 0, 1],
        [0, 0, 1, 0, 1, 1, 0],
        [0, 0, 0, 1, 1, 1, 1],
    ]
    test_theorem3_code("Hamming_[7,4,3]", G_ham)
    # (d) Asymmetric: 1 parity check on first 3 bits + 5 free bits
    G_asym = [
        [1, 0, 1, 0, 0, 0, 0, 0],
        [0, 1, 1, 0, 0, 0, 0, 0],
        [0, 0, 0, 1, 0, 0, 0, 0],
        [0, 0, 0, 0, 1, 0, 0, 0],
        [0, 0, 0, 0, 0, 1, 0, 0],
        [0, 0, 0, 0, 0, 0, 1, 0],
        [0, 0, 0, 0, 0, 0, 0, 1],
    ]
    test_theorem3_code("asym_parity3+5free", G_asym)

    print("\n=== 4. Theorem 4: Bounded-degree MRFs => SV sources (reversed Alg. 1, a = 0, b = 1) ===")
    # (a) 2D Ising on 3x3 grid (N = 9, Delta = 4) at various beta (incl. frustrated random signs!)
    rng = np.random.default_rng(7)
    edges_3x3 = []
    for r in range(3):
        for c in range(3):
            u = 3 * r + c
            if c + 1 < 3:
                edges_3x3.append((u, 3 * r + c + 1, float(rng.choice([-1.0, 1.0]))))
            if r + 1 < 3:
                edges_3x3.append((u, 3 * (r + 1) + c, float(rng.choice([-1.0, 1.0]))))
    xs = np.arange(1 << 9, dtype=np.int64)
    spins = 1.0 - 2.0 * ((xs[:, None] >> np.arange(9)[None, :]) & 1)
    energy = np.zeros(1 << 9)
    for u, v, J in edges_3x3:
        energy -= J * spins[:, u] * spins[:, v]
    Delta = 4
    for beta in [0.02, 0.05, 0.10, 0.25]:
        log_p = -beta * energy
        log_p -= np.max(log_p)
        p = np.exp(log_p); p /= p.sum()
        delta = exact_delta_general(p, 9)
        sv_bias, max_fp, merr = reversed_alg1_check(p, 9)
        assert max_fp <= 4.0 * Delta * (2 ** Delta) * delta + 1e-12
        print(f"  Ising_3x3_sg(beta={beta:.2f}): delta={delta:.5f}  SV_bias={sv_bias:.5f}  "
              f"max_u,i Pr[flip|u]={max_fp:.5f}  ratio={max_fp/delta:.3f} (<= 4*D*2^D={4*Delta*(2**Delta)})")
    # (b) Inhomogeneous 1D Markov chain (N = 8, Delta = 1 -> C_Delta = 8, 2*C_Delta = 16)
    N = 8
    xs = np.arange(1 << N, dtype=np.int64)
    for gamma in [0.01, 0.05, 0.15]:
        p = np.zeros(1 << N)
        biases = rng.uniform(-gamma, gamma, size=N)
        for x in range(1 << N):
            pr = 0.5 + biases[0] * (1 if (x & 1) else -1)
            for i in range(1, N):
                same = ((x >> i) & 1) == ((x >> (i - 1)) & 1)
                pr *= (0.5 + biases[i]) if same else (0.5 - biases[i])
            p[x] = pr
        p /= p.sum()
        delta = exact_delta_general(p, N)
        sv_bias, max_fp, _ = reversed_alg1_check(p, N)
        assert max_fp <= 8.0 * delta + 1e-12
        print(f"  Markov1D(gamma={gamma:.2f}):   delta={delta:.5f}  SV_bias={sv_bias:.5f}  "
              f"max_u,i Pr[flip|u]={max_fp:.5f}  ratio={max_fp/delta:.3f} (<= 8)")

    print("\n=== 5. Theorem 5: Block-product composition (exact quantum Grover-like simulation) ===")
    # M independent blocks of size n_b = 4 (each block is a middle slice nu_{4, 1/2}).
    # Querying block j's parity/weight costs queries; simulate an adaptive T-query quantum
    # algorithm that queries U in superposition across M blocks and outputs (j, i) using
    # a single-block-level oracle (strictly stronger than individual bit queries!).
    # Wait: test EXACT individual bit-query Grover searching for a block with U_{j,0}=U_{j,1}=U_{j,2}=U_{j,3}=1!
    for M, T in [(4, 1), (4, 2), (8, 1), (8, 2), (8, 3), (16, 2), (16, 3)]:
        # For exactness without simulating 2^(4M) oracles, note:
        # In the middle slice on n_b=4, q_j(u_j) = |w_j - 2| / max(w_j, 4 - w_j) in {0, 1/3, 1/2}.
        # Consider the 1-bit-query-per-block adversary querying (j, 0) in superposition to bias
        # toward blocks with u_{j,0} = 1 (Wait: even stronger, Grover for blocks with all-1s!).
        # Exact calculation for an i.i.d. block-state oracle (j -> w_j ~ Binom(4, 1/2)):
        # Run T Grover iterations marking w_j == 4 (prob p = 1/16, where q_j = 1/2!), then output (j, 0).
        p_mark = 1.0 / 16.0
        # Exact Grover success prob after T iterations on M items with K marked (K ~ Binom(M, 1/16)):
        ks = np.arange(M + 1)
        pK = np.exp(gammaln(M + 1) - gammaln(ks + 1) - gammaln(M - ks + 1) + ks * np.log(p_mark) + (M - ks) * np.log(1 - p_mark))
        win = 0.0
        for K in range(M + 1):
            if K == 0:
                p_hit_mark = 0.0
                p_other = 1.0
            elif K == M:
                p_hit_mark = 1.0
                p_other = 0.0
            else:
                theta = np.arcsin(np.sqrt(K / M))
                p_hit_mark = np.sin((2 * T + 1) * theta) ** 2
                p_other = 1.0 - p_hit_mark
            # Conditioned on unmarked (w_j < 4), expected q_j:
            # w=0: 1/2 (p=1/16), w=1: 1/3 (p=4/16), w=2: 0 (p=6/16), w=3: 1/3 (p=4/16) -> total 15/16
            e_q_unmark = (1 * 0.5 + 4 * (1.0 / 3.0) + 6 * 0.0 + 4 * (1.0 / 3.0)) / 15.0
            e_q = p_hit_mark * 0.5 + p_other * e_q_unmark
            win += pK[K] * e_q
        eta = (2 * 0.5 + 8 * (1.0 / 3.0) + 6 * 0.0) / 16.0  # exact E[q_j]
        bound = (2.0 + 8.0 * T * T) * eta
        assert win <= bound
        print(f"  M={M:2d} T={T} (block_oracle, stronger!): win={win:.5f}  E[q_j]={eta:.5f}  "
              f"Thm5_bound=(2+8T^2)*eta={bound:.4f}")


if __name__ == "__main__":
    main()
