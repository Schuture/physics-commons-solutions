#!/usr/bin/env python3
"""Checks accompanying PC-009329.

The local cylinder certificate uses integer identities. Spectra and quantum
state calculations are numerical examples. Theorem 2(c) is conditional on
Xin's kernel-transfer hypotheses. Run verify_scope.py separately for an
integer counterexample to omitting them.
"""
import math
import numpy as np
from scipy.linalg import svd, eigh
from scipy.special import erf
from scipy.sparse import csr_matrix
from numpy.polynomial import chebyshev as C

if __package__:
    from .verify_scope import boundary_rank
else:
    from verify_scope import boundary_rank


def build_clique_complex(n_verts, edges, max_dim=None):
    adj = [set() for _ in range(n_verts)]
    for u, v in edges:
        if u != v:
            adj[u].add(v)
            adj[v].add(u)
    simplices = {0: [(v,) for v in range(n_verts)]}
    k = 0
    while max_dim is None or k < max_dim:
        nxt = []
        for s in simplices[k]:
            last = s[-1]
            cand = set.intersection(*(adj[v] for v in s))
            for w in sorted(cand):
                if w > last:
                    nxt.append(s + (w,))
        if not nxt:
            break
        simplices[k + 1] = nxt
        k += 1
    return simplices


def boundary_matrix(simplices, k, weights=None, *, sparse=False):
    """Oriented boundary. A simplex contributes only k+1 nonzero entries."""
    sk = simplices.get(k, [])
    skm1 = simplices.get(k - 1, [])
    idx = {s: i for i, s in enumerate(skm1)}
    rows, cols, values = [], [], []
    if skm1:
        for j, s in enumerate(sk):
            for r, v in enumerate(s):
                rows.append(idx[s[:r] + s[r+1:]])
                cols.append(j)
                weight = 1.0 if weights is None else weights[v]
                values.append((-1)**r * weight)
    B = csr_matrix((values, (rows, cols)), shape=(len(skm1), len(sk)), dtype=np.float64)
    return B if sparse else B.toarray()


def hayakawa_blowup(n_verts, edges, copy_counts):
    """Hayakawa common-copy blowup: vertex v -> clique of f_v copies, edge uv -> K_{f_u, f_v}."""
    blocks = []
    cur = 0
    for f in copy_counts:
        blocks.append(list(range(cur, cur + f)))
        cur += f
    new_edges = []
    for v in range(n_verts):
        bl = blocks[v]
        for i in range(len(bl)):
            for j in range(i + 1, len(bl)):
                new_edges.append((bl[i], bl[j]))
    for u, v in edges:
        for a in blocks[u]:
            for b in blocks[v]:
                new_edges.append((a, b))
    return cur, new_edges, blocks


def lift_isometry(simplices_base, simplices_up, k, blocks):
    """Symmetric lift isometry U_k: C_k(base) -> C_k(blowup) mapping sigma -> avg of 1-copy-per-block lifts."""
    sb = simplices_base.get(k, [])
    su = simplices_up.get(k, [])
    idx_u = {s: i for i, s in enumerate(su)}
    U = np.zeros((len(su), len(sb)), dtype=np.float64)
    for j, s in enumerate(sb):
        # Since blocks are strictly increasing contiguous intervals, tuple concatenation is already sorted!
        lifts = []
        def rec(pos, acc):
            if pos == len(s):
                lifts.append(tuple(acc))
                return
            for c in blocks[s[pos]]:
                acc.append(c)
                rec(pos + 1, acc)
                acc.pop()
        rec(0, [])
        amp = 1.0 / math.sqrt(len(lifts))
        for lf in lifts:
            U[idx_u[lf], j] = amp
    return U


def positive_modes(values, *, relative=True):
    """Check that the zero classification is insensitive to a cutoff sweep."""
    scale = max(1.0, float(np.max(np.abs(values)))) if relative else 1.0
    positive = values > 1e-10 * scale
    # These are finite-example checks. A poorly resolved mode should fail,
    # rather than be counted on the basis of the chosen middle threshold.
    assert np.all(np.abs(values[~positive]) < 1e-12 * scale)
    assert np.all(values[positive] > 1e-8 * scale)
    return positive


def analyze_filtration(S1, S2, d, N_verts, w=None, K1_basis=None, K2_basis=None):
    """Numerically evaluate Betti numbers, gaps, Lambda_d, a_min, Lambda_PiPi, and eta_eff."""
    s1, s2 = S1[d], S2[d]
    idx2 = {s: i for i, s in enumerate(s2)}
    # Inclusion isometry J: C_d(S1) -> C_d(S2)
    J = np.zeros((len(s2), len(s1)), dtype=np.float64)
    for j, sig in enumerate(s1):
        J[idx2[sig], j] = 1.0

    d1_k = boundary_matrix(S1, d, w)
    d1_k1 = boundary_matrix(S1, d + 1, w, sparse=True)
    d2_k = boundary_matrix(S2, d, w)
    d2_k1 = boundary_matrix(S2, d + 1, w, sparse=True)

    # The wide triangle boundary itself need never be dense.
    up2 = (d2_k1 @ d2_k1.T).toarray()
    L1 = d1_k.T @ d1_k + (d1_k1 @ d1_k1.T).toarray()
    L2 = d2_k.T @ d2_k + up2
    ev1, ec1 = eigh(L1)
    ev2, ec2 = eigh(L2)
    pos1, pos2 = positive_modes(ev1), positive_modes(ev2)
    H1 = J @ ec1[:, ~pos1]  # embedded in C_d(S2)
    H2 = ec2[:, ~pos2]
    gap1 = float(ev1[pos1][0])
    gap2 = float(ev2[pos2][0])
    norm1 = float(ev1[-1])
    norm2 = float(ev2[-1])

    # Independent boundary spaces for the projector-product check. The
    # positive eigenspace of the upper Laplacian is the late boundary image,
    # and its eigenvalues are the squared positive singular values.
    _, sv1, vt1 = svd(d1_k, full_matrices=True)
    rank1 = int(np.count_nonzero(positive_modes(sv1)))
    smin_d1 = float(sv1[rank1 - 1])
    Z1 = J @ vt1[rank1:].T
    upper_values, upper_vectors = eigh(up2)
    positive = positive_modes(upper_values)
    smin_d2 = math.sqrt(float(upper_values[positive][0]))
    B2 = upper_vectors[:, positive]

    # Evaluate a_min = gamma_+(Pi_{H1} Pi_{H2} Pi_{H1})
    G_H = H1.T @ (H2 @ (H2.T @ H1))
    mu = np.linalg.eigvalsh(G_H)
    mu_pos = mu[positive_modes(mu, relative=False)]
    a_min = float(mu_pos[0]) if len(mu_pos) else math.inf
    pers_rank = int(len(mu_pos))

    # Evaluate Lambda_{PiPi} = 1 - sigma_{max,<1}(Pi_{Z1} Pi_{B2})
    # Z1.T @ B2 has the same nonzero singular values as the projector product.
    sv_pp = svd(Z1.T @ B2, compute_uv=False)
    lt1 = sv_pp[positive_modes(1.0 - sv_pp, relative=False)]
    sig_max_lt1 = float(lt1[0]) if len(lt1) else 0.0
    lam_pp = 1.0 - sig_max_lt1

    # Check exact relation: lam_pp == 1 - sqrt(1 - a_min)
    assert abs(lam_pp - (1.0 - math.sqrt(max(0.0, 1.0 - a_min)))) < 1e-10, (lam_pp, a_min)

    eta_eff = None
    if K1_basis is not None and K2_basis is not None:
        # K1_basis, K2_basis are orthonormal bases embedded in C_d(S2)
        e1_leak = 1.0 - np.min(svd(K1_basis.T @ H1, compute_uv=False)) ** 2
        e2_leak = 1.0 - np.min(svd(K2_basis.T @ H2, compute_uv=False)) ** 2
        eta_eff = math.sqrt(max(0.0, e1_leak, e2_leak))

    return {
        "m1": len(s1), "b1": H1.shape[1], "b2": H2.shape[1], "R": pers_rank,
        "gap1": gap1, "gap2": gap2, "norm1": norm1, "norm2": norm2,
        "lam_d1": smin_d1 / math.sqrt(N_verts), "lam_d2": smin_d2 / math.sqrt(N_verts),
        "a_min": a_min, "lam_pp": lam_pp, "eta_eff": eta_eff,
        "H1": H1, "H2": H2, "J": J, "mu": mu,
    }


def flower3_filtration_edges():
    """3-petal flower F_3 (10 vertices, d=1, beta_1=3) + two exact 3-vertex cylinder gadgets:
      X_1 fills |0>-|1> (beta_1=2: span{|0>+|1>, |2>}),
      X_2 adds filling of |1>-|2> (beta_1=1: span{|0>+|1>+|2>}, non-trivial rotation!).
    """
    # Center 0; petal 0=(0,1,2,3), petal 1=(0,4,5,6), petal 2=(0,7,8,9)
    base = [
        (0,1),(1,2),(2,3),(0,3),
        (0,4),(4,5),(5,6),(0,6),
        (0,7),(7,8),(8,9),(0,9),
    ]
    # Cylinder 1 (verts 10,11,12) between petal 0 and petal 1
    cyl1 = [
        (10,11),(11,12),
        (10,0),(10,1),(11,1),(11,2),(12,2),(12,3),(12,0),
        (10,4),(11,4),(11,5),(12,5),(12,6),
    ]
    # Cylinder 2 (verts 13,14,15) between petal 1 and petal 2
    cyl2 = [
        (13,14),(14,15),
        (13,0),(13,4),(14,4),(14,5),(15,5),(15,6),(15,0),
        (13,7),(14,7),(14,8),(15,8),(15,9),
    ]
    return base, base + cyl1, base + cyl1 + cyl2


def flower3_kernel_bases(S2):
    """Exact orthonormal bases of K_1 = span{|0>+|1>, |2>} and K_2 = span{|0>+|1>+|2>} in C_1(S2)."""
    s2 = S2[1]
    idx = {e: i for i, e in enumerate(s2)}
    def petal_vec(a, b, c):
        v = np.zeros(len(s2))
        # oriented cycle (0,a) + (a,b) + (b,c) - (0,c)
        for u, w, sgn in [(0, a, 1.0), (a, b, 1.0), (b, c, 1.0), (0, c, -1.0)]:
            e = (min(u, w), max(u, w))
            v[idx[e]] = sgn * (1.0 if u < w else -1.0) * 0.5
        return v
    p0 = petal_vec(1, 2, 3)
    p1 = petal_vec(4, 5, 6)
    p2 = petal_vec(7, 8, 9)
    K1 = np.column_stack([(p0 + p1) / math.sqrt(2.0), p2])
    K2 = np.column_stack([(p0 + p1 + p2) / math.sqrt(3.0)])
    assert np.allclose(K1.T @ K1, np.eye(2), atol=1e-14)
    assert np.allclose(K2.T @ K2, np.eye(1), atol=1e-14)
    return K1, K2


def integer_rank(matrix):
    """Fraction-free elimination for the small integer certificate matrices."""
    assert np.issubdtype(matrix.dtype, np.integer)
    pivots = {}
    for row in matrix.tolist():  # unbounded Python integers
        for j in range(len(row)):
            if not row[j]:
                continue
            if j not in pivots:
                pivots[j] = row
                break
            other = pivots[j]
            a, b = row[j], other[j]
            row = [b * x - a * y for x, y in zip(row, other)]
    return len(pivots)


def verify_cylinder_certificate():
    """Check all four local conditions in Xin's Assumption 3.1 for one gadget."""
    print("=== 1. Integer certificate for the two-petal cylinder ===")
    bow = [(0,1),(1,2),(2,3),(0,3),(0,4),(4,5),(5,6),(0,6)]
    cyl = bow + [
        (7,8),(8,9),
        (7,0),(7,1),(8,1),(8,2),(9,2),(9,3),(9,0),
        (7,4),(8,4),(8,5),(9,5),(9,6),
    ]
    S = build_clique_complex(10, cyl, 3)
    assert [len(S[k]) for k in range(3)] == [10, 22, 12]
    edge = {e: j for j, e in enumerate(S[1])}
    private = [i for i, e in enumerate(S[1]) if e[1] >= 7]

    def pair(private_weight):
        weights = [1] * 7 + [private_weight] * 3
        lower = boundary_matrix(S, 1, weights)
        upper = boundary_matrix(S, 2, weights)
        pair_matrix = np.vstack([lower, upper.T])
        assert np.all(np.isin(pair_matrix, (-1, 0, 1)))
        return pair_matrix.astype(np.int64)

    D0 = pair(0)
    D1 = pair(1) - D0
    full = (D0 + D1)[10:].T  # unweighted triangle boundary
    assert S[2] == sorted(S[2])
    # Two unnormalized register cycles and one private vector.
    V = np.zeros((len(S[1]), 2), dtype=np.int64)
    for k, (a, b, c) in enumerate(((1, 2, 3), (4, 5, 6))):
        V[[edge[0, a], edge[a, b], edge[b, c], edge[0, c]], k] = [1, 1, 1, -1]
    q = np.zeros(len(S[1]), dtype=np.int64)
    q[[edge[i, 8] for i in (1, 2, 4, 5)]] = [-1, -1, 1, 1]

    # (i) The register-supported boundary space has dimension 12-11 = 1.
    # Diagonal weight conjugation fixes the register, extending this to all lambda > 0.
    ranks = integer_rank(full), integer_rank(full[private, :])
    y = np.array([1,-1,-1,1,1,-1,1,-1,-1,1,-1,1], dtype=np.int64)
    assert ranks == (12, 11)
    assert np.array_equal(full @ y, V[:, 0] - V[:, 1])

    # (ii) These three orthogonal vectors exhaust the kernel of D0.
    U = np.column_stack([V, q])
    rank0 = integer_rank(D0)
    assert rank0 == 19
    assert np.array_equal(U.T @ U, 4 * np.eye(3, dtype=np.int64))
    assert not np.any(D0 @ U)

    # (iii)-(iv) Output projector P P^T / 2 has support on private triangles.
    P = np.zeros((D0.shape[0], 2), dtype=np.int64)
    for j, (a, b, u, v) in enumerate(((1, 4, 7, 8), (2, 5, 8, 9))):
        P[10 + S[2].index((a, u, v)), j] = -1
        P[10 + S[2].index((b, u, v)), j] = 1
    assert np.array_equal(P.T @ P, 2 * np.eye(2, dtype=np.int64))
    assert not np.any(P.T @ D0)
    assert not np.any(P.T @ D1 @ V)
    projected = P.T @ D1 @ q
    assert np.array_equal(projected, [-2, 2])
    assert projected @ projected == 2 * (q @ q)  # ||P P^T D1 q / 2|| = ||q||

    # The floor is a numerical diagnostic, separate from the integer certificate.
    floor = svd(D0, compute_uv=False)[rank0 - 1]
    print(f"  counts=(10,22,12), boundary ranks (full, private)={ranks}, rank D0={rank0}")
    print(f"  dim V=2, dim Q=1, P^T D1 q={projected.tolist()}, b=1, sigma_min+(D0)~{floor:.4f}")


def overlap_bounds(eta):
    """The lower bounds of Theorem 1(b), evaluated at the given leakage."""
    assert 0 <= eta < 1 / math.sqrt(2)
    c = math.sqrt(1 - eta**2)
    return (c - eta)**2, 1 - math.sqrt(2 * eta * c)


def certify_odd_fit(coeffs):
    """Bound the actual binary64 Chebyshev fit by exact rational arithmetic.

    On [0,1] every Bernstein polynomial lies in the convex hull of its
    coefficients. Repeated subdivision sharpens this bound. Oddness gives
    the corresponding absolute bound on [-1,0].
    """
    from fractions import Fraction

    assert not np.any(coeffs[::2])
    n = len(coeffs) - 1
    # Convert the fitted coefficients, interpreted as dyadic rationals,
    # to the power basis via T_(j+1) = 2*x*T_j - T_(j-1).
    powers = [Fraction(0)] * (n + 1)
    prev = [0, 1] + [0] * (n - 1)  # T_(-1) = T_1
    cur = [1] + [0] * n
    for c in coeffs:
        c = Fraction(float(c))
        powers = [p + c * v for p, v in zip(powers, cur)]
        times_2x = [0] + [2 * x for x in cur[:-1]]
        prev, cur = cur, [x - y for x, y in zip(times_2x, prev)]
    # Bernstein coefficients of x^k in degree n are C(j,k)/C(n,k).
    bern = [sum(powers[k] * math.comb(j, k) / math.comb(n, k)
                for k in range(j + 1)) for j in range(n + 1)]

    def split(b, t):
        left, right = [b[0]], [b[-1]]
        while len(b) > 1:
            b = [x + t * (y - x) for x, y in zip(b, b[1:])]
            left.append(b[0])
            right.append(b[-1])
        return left, right[::-1]

    def bound(b, lower, upper, depth=0):
        if min(b) >= lower and max(b) <= upper:
            return
        if depth >= 24:
            raise AssertionError("polynomial interval bound failed")
        for half in split(b, Fraction(1, 2)):
            bound(half, lower, upper, depth + 1)

    bound(bern, -1, 1)
    _, high = split(bern, Fraction(9, 10))
    bound(high, 1 - Fraction(3257, 10**9), 1)


def verify_flower3_and_blowup():
    print("\n=== 2. Weighted F_3 filtration (beta_1: 2 -> 1, rotating H_1/H_2) + Theorem 1 bounds ===")
    _, e1, e2 = flower3_filtration_edges()
    S1 = build_clique_complex(16, e1, 3)
    S2 = build_clique_complex(16, e2, 3)
    K1, K2 = flower3_kernel_bases(S2)
    print(f"  Weighted base graph: N=16, m1=|X1_1|={len(S1[1])}, |X2_1|={len(S2[1])}, |X2_2|={len(S2[2])}")
    # Positive weights with the same values on shared simplices yield a
    # diagonal chain isomorphism, so confirm the ranks exactly at unit weight.
    assert persistent_rank(S1, S1, 1) == 2
    assert persistent_rank(S2, S2, 1) == persistent_rank(S1, S2, 1) == 1
    for lam in [1.0, 0.5, 0.25, 0.1, 0.05]:
        w = [1.0]*10 + [lam]*6
        res = analyze_filtration(S1, S2, 1, 16, w=w, K1_basis=K1, K2_basis=K2)
        eta = res["eta_eff"]
        a_lb, lpp_lb = overlap_bounds(eta)
        assert res["b1"] == 2 and res["b2"] == 1 and res["R"] == 1
        assert res["a_min"] >= a_lb - 1e-12 and res["lam_pp"] >= lpp_lb - 1e-12
        assert res["lam_d1"] >= math.sqrt(res["gap1"] / 16.0) - 1e-12
        assert res["lam_d2"] >= math.sqrt(res["gap2"] / 16.0) - 1e-12
        assert res["norm1"] <= 16.0 + 1e-10 and res["norm2"] <= 16.0 + 1e-10
        fmt = ".3e" if lam == 1.0 else ".5f"
        print(f"  lam={lam:4.2f}: eta={eta:.5f} a_min={res['a_min']:.6f} ({a_lb:{fmt}}) "
              f"L_PP={res['lam_pp']:.6f} ({lpp_lb:{fmt}}) L_d1={res['lam_d1']:.5f} L_d2={res['lam_d2']:.5f} "
              f"gap1={res['gap1']:.3e} gap2={res['gap2']:.3e} "
              f"b1/m1={res['b1']/res['m1']:.5f} R/m1={res['R']/res['m1']:.5f}")

    print("\n=== 3. Unweighted Hayakawa common-copy blowup (F = lam^-2 = 4 and 9) ===")
    for F in [4, 9]:
        lam = 1.0 / math.sqrt(F)
        cc = [F]*10 + [1]*6
        N_up, e1_up, blocks = hayakawa_blowup(16, e1, cc)
        _, e2_up, _ = hayakawa_blowup(16, e2, cc)
        S1_up = build_clique_complex(N_up, e1_up, 2)
        S2_up = build_clique_complex(N_up, e2_up, 2)
        res_w = analyze_filtration(S1, S2, 1, 16, w=[1.0]*10 + [lam]*6, K1_basis=K1, K2_basis=K2)
        res_u = analyze_filtration(S1_up, S2_up, 1, N_up, w=None)
        # Verify commuting inclusion J_hat @ U1 = U2 @ J and exact unitary equivalence of (H1, H2)
        U1 = lift_isometry(S1, S1_up, 1, blocks)
        U2 = lift_isometry(S2, S2_up, 1, blocks)
        comm_err = float(np.max(np.abs(res_u["J"] @ U1 - U2 @ res_w["J"])))
        assert comm_err < 1e-14
        # 12 register edges, 10 copied cliques, 12 mixed edges and two private edges.
        assert res_u["m1"] == 12 * F**2 + 10 * math.comb(F, 2) + 12 * F + 2
        assert res_u["m1"] >= 12 * F**2
        for label in ("H1", "H2"):
            lifted = U2 @ res_w[label]
            actual = res_u[label]
            assert np.linalg.norm(lifted - actual @ (actual.T @ lifted)) < 1e-10
        assert res_u["b1"] == res_w["b1"] == 2 and res_u["b2"] == res_w["b2"] == 1 and res_u["R"] == 1
        assert abs(res_u["a_min"] - res_w["a_min"]) < 1e-11
        assert abs(res_u["lam_pp"] - res_w["lam_pp"]) < 1e-11
        assert res_u["gap1"] >= min(F * res_w["gap1"], 1.0) - 1e-11
        assert res_u["gap2"] >= min(F * res_w["gap2"], 1.0) - 1e-11
        assert res_u["norm1"] <= N_up + 1e-9 and res_u["norm2"] <= N_up + 1e-9
        print(f"  F={F} (lam=1/{int(round(math.sqrt(F)))}, N={N_up:3d}, m1_hat={res_u['m1']:4d}): "
              f"comm_err={comm_err:.1e} a_min={res_u['a_min']:.6f} (w={res_w['a_min']:.6f}) "
              f"L_PP={res_u['lam_pp']:.6f} (w={res_w['lam_pp']:.6f}) "
              f"gap1={res_u['gap1']:.5f}>={min(F*res_w['gap1'],1):.5f} "
              f"L_d1={res_u['lam_d1']:.5f} L_d2={res_u['lam_d2']:.5f} "
              f"b1/m1_hat={res_u['b1']/res_u['m1']:.3e} R/m1_hat={res_u['R']/res_u['m1']:.3e} "
              f"(norm1={res_u['norm1']:.1f}<={N_up})")

    # Simulate the singular-value transformation of the matrix on the toy filtration.
    print("\n=== 4. Explicit odd QSVT polar-rectification polynomial on F_3 (lam=0.25) ===")
    w = [1.0]*10 + [0.25]*6
    res = analyze_filtration(S1, S2, 1, 16, w=w, K1_basis=K1, K2_basis=K2)
    A = res["H1"] @ (res["H1"].T @ K1) @ K1.T  # Pi_{H1} Pi_{K1}
    # Build an odd Chebyshev fit. Leave a small margin, then certify it on the full interval.
    deg = 31
    k_erf = 5.0
    xs_c = np.cos(np.pi * (np.arange(2001) + 0.5) / 2001)
    coeffs = C.chebfit(xs_c, erf(k_erf * xs_c), deg)
    # Enforce exact oddness (zero even terms -> P(0) = 0 identically)
    coeffs[0::2] = 0.0
    grid = np.linspace(-1.0, 1.0, 10001)
    vals = C.chebval(grid, coeffs)
    coeffs /= np.max(np.abs(vals)) * (1.0 + 1e-10)
    certify_odd_fit(coeffs)
    print("  Certified |P|<=1 on [-1,1] and |P-1|<=3.257e-6 on [0.9,1].")
    # Also report a comparison on the original grid.
    err_hi = float(np.max(np.abs(C.chebval(np.linspace(0.9, 1.0, 1001), coeffs) - 1.0)))
    assert abs(C.chebval(0.0, coeffs)) < 1e-16
    assert float(np.max(np.abs(C.chebval(grid, coeffs)))) <= 1.0 + 1e-15
    # Apply P(A) via SVD
    u, sv, vt = svd(A, full_matrices=False)
    assert np.count_nonzero(sv > 1e-12) == K1.shape[1]
    assert min(sv[sv > 1e-12]) > 0.9
    P_sv = np.where(sv > 1e-12, C.chebval(sv, coeffs), 0.0)
    P_A = (u * P_sv) @ vt
    rho_K1 = (K1 @ K1.T) / K1.shape[1]
    rho_H1 = (res["H1"] @ res["H1"].T) / res["H1"].shape[1]
    sig_out = P_A @ rho_K1 @ P_A.T
    p_succ = float(np.trace(sig_out))
    rho_out = sig_out / p_succ
    td = 0.5 * float(np.sum(np.abs(np.linalg.eigvalsh(rho_out - rho_H1))))
    assert 0.99999 < p_succ <= 1 + 1e-13 and td < 1e-7
    print(f"  odd deg={deg}, k_erf={k_erf}: sampled max|P(x)-1| on [0.9,1]={err_hi:.3e}, "
          f"p_succ={p_succ:.8f}, trace_dist(rho_out, rho_H1)={td:.3e}")


def test_random_subspaces():
    """Sample nested spaces with Z_i = H_i orthogonal-sum B_i, as in Theorem 1(b)."""
    print("\n=== 5. Nested subspaces for Theorem 1(b) (500 trials, seed 42) ===")
    rng = np.random.default_rng(42)
    min_slack_a = math.inf
    min_slack_l = math.inf
    max_residual = 0.0

    def basis(*blocks):
        return np.linalg.qr(np.column_stack(blocks), mode="reduced")[0]

    def residual(Y, X):
        # Norm of the part of X outside the column span of orthonormal Y.
        return np.linalg.norm(X - Y @ (Y.T @ X), 2)

    for _ in range(500):
        ambient = int(rng.integers(12, 22))
        v = int(rng.integers(4, 7))
        k1 = int(rng.integers(2, v))
        k2 = int(rng.integers(1, k1))
        a, b = rng.integers(1, 3, size=2)
        Q = basis(rng.standard_normal((ambient, ambient)))
        K1, K2 = Q[:, :k1], Q[:, :k2]
        W1, W2 = Q[:, k1:v], Q[:, k2:v]
        E1, E2 = Q[:, v:v+a], Q[:, v+a:v+a+b]
        Z1, Z2 = Q[:, :v+a], Q[:, :v+a+b]

        # Tilt the boundary directions outside V. Take the corresponding
        # orthogonal complements inside Z1 and Z2. B2 contains all of B1.
        eta = float(rng.uniform(0.001, 0.70))
        T1 = rng.standard_normal((a, k1))
        T2 = rng.standard_normal((b, k2))
        scale = math.tan(math.asin(eta)) / math.sqrt(2)
        T1 *= scale / np.linalg.norm(T1, 2)
        T2 *= scale / np.linalg.norm(T2, 2)
        B1 = basis(W1, E1 + K1 @ T1.T)
        B2 = basis(B1, K1[:, k2:], E2 + K2 @ T2.T)
        H1 = basis(K1 - E1 @ T1)
        H2 = basis(K2 - E1 @ T1[:, :k2] - E2 @ T2)
        assert residual(Z2, Z1) < 1e-12 and residual(B2, B1) < 1e-12
        for Z, B, H, W in ((Z1, B1, H1, W1), (Z2, B2, H2, W2)):
            assert Z.shape[1] == H.shape[1] + B.shape[1]
            assert np.linalg.norm(B.T @ H, 2) < 1e-12
            assert residual(B, W) < 1e-12 and residual(Z, np.hstack([B, H])) < 1e-12

        eta_eff = max(residual(K1, H1), residual(K2, H2))
        assert eta_eff <= eta + 1e-12
        mu = np.linalg.eigvalsh(H1.T @ (H2 @ (H2.T @ H1)))
        positive = mu[positive_modes(mu, relative=False)]
        assert len(positive) == k2
        a_min = float(positive[0])
        sv_pp = svd(Z1.T @ B2, compute_uv=False)
        lt1 = sv_pp[positive_modes(1.0 - sv_pp, relative=False)]
        sigma = float(lt1[0]) if len(lt1) else 0.0
        lam_pp = 1.0 - sigma
        # Compare the two independent spectra before square-root rounding.
        err = abs(sigma**2 - (1.0 - a_min))
        assert err < 1e-11
        max_residual = max(max_residual, err)
        a_lb, l_lb = overlap_bounds(eta_eff)
        assert a_min >= a_lb - 1e-11 and lam_pp >= l_lb - 1e-11
        min_slack_a = min(min_slack_a, a_min - a_lb)
        min_slack_l = min(min_slack_l, lam_pp - l_lb)
    print(f"  500/500 passed, min(a_min - bound)={min_slack_a:.3e}, "
          f"min(L_PP - bound)={min_slack_l:.3e}, max spectrum residual={max_residual:.3e}")

    # Numerical values for the parameter used in the fixed-eight reduction.
    a0, l0 = overlap_bounds(0.1)
    angle = math.acos(math.sqrt(a0))
    assert a0 > 0.801002 and l0 > 0.553908 and angle < 0.462394
    print(f"  eta_0=0.1: overlap bound {a0:.10f}, projector-gap bound {l0:.10f}, "
          f"angle bound {angle:.10f} rad ({math.degrees(angle):.2f} deg)")


def persistent_rank(early, late, degree):
    """Exact image rank from the early boundary and late boundary restricted by rows.

    Among late boundaries, those supported entirely on early simplices are
    automatically early cycles. Their dimension is the drop in boundary rank
    upon restricting to rows outside the early complex.
    """
    faces = set(early[degree])
    assert faces.issubset(late[degree])
    cycles = len(faces) - (boundary_rank(early[degree]) if degree else 0)
    higher = late.get(degree + 1, [])
    killed = boundary_rank(higher) - boundary_rank(higher, omit=faces)
    return cycles - killed


def verify_padding():
    # Compare two actual filtrations with the very same early complex. In the
    # second, vertex 0 is adjacent to every other vertex in the late graph.
    _, e1, e2 = flower3_filtration_edges()
    graphs = (e1, e2, e2 + [(0, i) for i in range(1, 16)])
    early, late, cone = [build_clique_complex(16, e, 3) for e in graphs]
    ranks = [(persistent_rank(early, late, k), persistent_rank(early, cone, k))
             for k in (0, 1, 2)]
    assert ranks == [(1, 1), (1, 0), (0, 0)] and 3 not in early
    m = len(early[1])
    delta = abs(ranks[1][0] - ranks[1][1])
    print(f"  Original rank pairs in degrees 0,1,2: {ranks}. Degree-1 gap {delta}/{m}.")

    pieces = [("C4", 4, [(0, 1), (1, 2), (2, 3), (0, 3)]),
              ("K3,3", 6, [(i, j) for i in range(3) for j in range(3, 6)])]
    for name, nv, edges in pieces:
        piece = build_clique_complex(nv, edges, 2)
        beta = persistent_rank(piece, piece, 1)
        for join in (False, True):
            fixed = [(16 + u, 16 + v) for u, v in edges]
            if join:
                fixed += [(u, 16 + v) for u in range(16) for v in range(nv)]
            k = 3 if join else 1
            S, T, U = [build_clique_complex(16 + nv, e + fixed, k + 1) for e in graphs]
            r, s = persistent_rank(S, T, k), persistent_rank(S, U, k)
            count = len(S[k])
            if join:
                assert count == m * len(edges) + len(early[2]) * nv
                assert abs(r - s) == delta * beta
            else:
                assert count == m + len(edges)
                assert abs(r - s) == delta
            assert abs(r - s) * m <= delta * count
            operation = "join" if join else "union"
            print(f"  {operation:5s} with {name}: ranks {r},{s}, gap "
                  f"{abs(r-s)}/{count} = {abs(r-s)/count:.5f}")


def verify_norm_bound_and_barriers():
    print("\n=== 6. Norms, simplex counts and common-denominator comparisons ===")
    rng = np.random.default_rng(7)
    for N in [8, 10, 12]:
        edges = [(i, j) for i in range(N) for j in range(i + 1, N) if rng.random() < 0.6]
        S = build_clique_complex(N, edges, 3)
        for k in [0, 1, 2]:
            dk = boundary_matrix(S, k)
            dk1 = boundary_matrix(S, k + 1)
            L = dk.T @ dk + dk1 @ dk1.T
            if L.size:
                assert float(np.linalg.eigvalsh(L)[-1]) <= N + 1e-10
    print("  Norm bound checked on random clique complexes (seed 7, N=8,10,12, k=0,1,2).")

    # Illustrative copy counts, independent of the palette constants in Xin.
    # Use integer bit lengths to round exponents toward weaker upper bounds.
    print("  Bounds on 5/m for equal counts, using illustrative F=t_max^2:")
    for n, t_max in [(20, 50), (50, 200), (100, 500)]:
        F = t_max**2
        before, after = 8**n, (8 * F**2)**n
        b_w, b_u = before.bit_length() - 1, after.bit_length() - 1
        assert 2**b_u <= after < 2**(b_u + 1) and b_w == 3 * n
        print(f"    n={n:3d} t_max={t_max:3d} F={F:6d}: weighted <= 5*2^(-{b_w}), "
              f"unweighted <= 5*2^(-{b_u}), log2((8 F^2)^n)~{math.log2(after):.2f}")
    verify_padding()


if __name__ == "__main__":
    verify_cylinder_certificate()
    verify_flower3_and_blowup()
    test_random_subspaces()
    verify_norm_bound_and_barriers()
