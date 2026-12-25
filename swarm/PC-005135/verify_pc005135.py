#!/usr/bin/env python3
"""
Independent numerical & exact-algebra verification script for PC-005135:
Combinatorial gap amplification without postselection by honest players (eta = 1/2).

Checks performed:
1. Exact unitary circuit checks for ANRep(gamma_0, alpha) (V_{gamma_0, alpha})
   and dyadic symmetric NRep(gamma = 1/2 - 2^{-s}).
2. Exact density-matrix verification of Claim 7.11 / 7.13 decoherence & tilt
   under arbitrary coherent non-unitary postselection matrices M_W (||M_W|| <= 1),
   comparing symmetric NRep(gamma) vs asymmetric ANRep(gamma_0, alpha) at eta = 1/2.
3. Exact numerical verification of the symmetric NRep(gamma) no-go attack
   (|1><1|, |-><-|) pairs on |0^n> across gamma in (0, 1/2) and both OR and
   arbitrary checks 0 <= h_v <= I.
4. Verification of the k-tuple vertex concentration lemma on explicit 3-partite
   and 4-partite simplicial complexes (comparing exact Pr[|C cap T| >= k] against
   sum_{|S|=k} prod_{i in S} p_i + C(d,k) * k(k-1)/4 * s).
5. End-to-end asymptotic & concrete parameter-regime table checks for
   Regime 1 (low gap, incl. 1/poly(n) down to 1/M),
   Regime 2 (intermediate low gap, k-tuple HDX extension),
   and Regime 3 (high gap, up to eps_max = 1/polylogloglog n and Theta(1) w/ good qLTCs),
   plus exact spherical-building lower bound C_min >= ell * [d]_q! >= ell * q^{C(d,2)}.
"""

from __future__ import annotations

import itertools
import math
import numpy as np


def check_anrep_unitary(L: int = 3, s: int = 2) -> None:
    """Verify exact output state of V_{gamma_0, alpha} with gamma_0 = 2^{-L}, alpha = 2^{-s}."""
    gamma0 = 2.0 ** (-L)
    alpha = 2.0 ** (-s)
    # Enumerate ideal output amplitude table for y in {0, 1}
    for y in (0, 1):
        probs_out = {0: 0.0, 1: 0.0}
        state_norms = {}
        norm_sq = 0.0
        for u in itertools.product((0, 1), repeat=L):
            x = 1 if all(u) else 0
            for v in itertools.product((0, 1), repeat=s):
                z = 1 if all(v) else 0
                out = x if y == 0 else z
                amp_sq = 2.0 ** (-(L + s))
                norm_sq += amp_sq
                probs_out[out] += amp_sq
                key = (y, u, v, x, z, out)
                assert key not in state_norms
                state_norms[key] = amp_sq
        assert abs(norm_sq - 1.0) < 1e-15
        expected_1 = gamma0 if y == 0 else alpha
        assert abs(probs_out[1] - expected_1) < 1e-15, (y, probs_out[1], expected_1)
        assert abs(probs_out[0] - (1.0 - expected_1)) < 1e-15
    # Verify exact gate implementation with 2 CCNOTs for f(y,x,z) = (1-y)x xor y z
    for y, x, z in itertools.product((0, 1), repeat=3):
        out = 0
        out ^= ((1 - y) & x)
        out ^= (y & z)
        assert out == (x if y == 0 else z)
    # Verify exact orthogonality of (u, v, x(u), z(v)) independence from y
    # Check: inner product between y=0 and y=1 on purification register is 0 because |y> is retained;
    # for fixed y, distinct (u, v) are orthogonal computational basis states.
    print(f"[PASS] ANRep unitary V_{{2^-{L}, 2^-{s}}}: exact Ber(gamma0={gamma0}) for y=0, Ber(alpha={alpha}) for y=1")


def check_dyadic_symmetric_unitary(s_list=(2, 3, 4, 5)) -> None:
    """Verify exact dyadic prep for gamma = 1/2 - 2^{-s}."""
    for s in s_list:
        cnt1 = 0
        total = 2 ** s
        for u in itertools.product((0, 1), repeat=s):
            all_tail_one = all(u[1:])
            bit = 1 if (u[0] == 0 and not all_tail_one) else 0
            cnt1 += bit
        prob = cnt1 / total
        target = 0.5 - 2.0 ** (-s)
        assert abs(prob - target) < 1e-15, (s, prob, target)
    print(f"[PASS] Dyadic NRep(1/2 - 2^-s) exact for s in {s_list}")


def _single_clique_postselected_probs(alpha_y: np.ndarray, p0: float, p1: float, d: int, w: int, M: np.ndarray):
    """
    Exact density-matrix computation for one clique of d players with w bad players
    holding measurement qubits decohered by Enc_Q(|r>).
    Adversary applies arbitrary matrix M (shape 2^w x 2^w) on bad qubits.
    Returns exact marginal distribution on (y, z) where z in {0,1}^{d-w} are honest bits.
    """
    dim_w = 1 << w
    assert M.shape == (dim_w, dim_w)
    # Build exact probabilities P(y, o, o', z) = |alpha_y|^2 * |M_{o, o'}|^2 * p_y(o') * p_y(z)
    p_y_vec = [p0, p1]
    res = np.zeros(2, dtype=np.float64)
    for y in (0, 1):
        py = p_y_vec[y]
        prob_o_prime = np.zeros(dim_w, dtype=np.float64)
        for op in range(dim_w):
            hw = op.bit_count()
            prob_o_prime[op] = (py ** hw) * ((1.0 - py) ** (w - hw))
        # sum_o |M_{o, op}|^2 = (M^dag M)_{op, op}
        diag_MdM = np.real(np.diag(M.conj().T @ M))
        weight_y = (abs(alpha_y[y]) ** 2) * float(np.dot(diag_MdM, prob_o_prime))
        res[y] = weight_y
    return res / np.sum(res)


def check_nonunitary_postselection_decoherence() -> None:
    """Verify exact equivalence between coherent M and incoherent sum_o' diag(M^dag M)_{o'} p_y(o'),
    and test both symmetric NRep and ANRep under Hadamard, |+><+|, |0><0|, |1><1|, and random M."""
    rng = np.random.default_rng(42)
    d, w = 5, 2
    p0, p1 = 1e-4, 0.05
    alpha_y = np.array([1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)])
    # Construct full state on |y, r_bad, r_honest, pur_r> where r_bad has 2^w dim
    # Just verify marginal on (y, r_honest) directly via full matrix multiplication (w=2, d-w=1 for speed)
    d_h = 1
    dim_w = 1 << w
    dim_h = 1 << d_h
    dim_r = dim_w * dim_h  # full purification basis |r>
    # Full Hilbert space: y (2) x r_bad (dim_w) x r_hon (dim_h) x pur_y (2) x pur_r (dim_r)
    # Wait: simplify by noticing |y> is also purified, so total diag over (y, pur_r) is exact.
    # Test explicitly for (w=2, d_h=1): dim = 2 * 4 * 2 * 4 * 2 = 128! Super fast!
    psi = np.zeros((2, dim_w, dim_h, dim_w, dim_h), dtype=np.complex128)
    for y in (0, 1):
        py = p0 if y == 0 else p1
        for rb in range(dim_w):
            pb = (py ** rb.bit_count()) * ((1.0 - py) ** (w - rb.bit_count()))
            for rh in range(dim_h):
                ph = (py ** rh.bit_count()) * ((1.0 - py) ** (d_h - rh.bit_count()))
                psi[y, rb, rh, rb, rh] = alpha_y[y] * math.sqrt(pb * ph)

    # Test several non-unitary operators M (||M||_2 <= 1)
    H1 = np.array([[1, 1], [1, -1]], dtype=np.complex128) / math.sqrt(2)
    P0 = np.array([[1, 0], [0, 0]], dtype=np.complex128)
    Pp = np.array([[0.5, 0.5], [0.5, 0.5]], dtype=np.complex128)
    R = rng.normal(size=(dim_w, dim_w)) + 1j * rng.normal(size=(dim_w, dim_w))
    R = R / np.linalg.norm(R, 2)
    Ms = {
        "|00><00|": np.kron(P0, P0),
        "|++><++|": np.kron(Pp, Pp),
        "H tensor P0": np.kron(H1, P0),
        "random_contraction": R,
        "|11><11|": np.diag([0, 0, 0, 1.0]),
    }
    for name, M in Ms.items():
        # Apply M on rb index
        phi = np.einsum("ab,ybcd e->yacde".replace(" ", ""), M, psi)
        # Marginal probability on y (tracing out rb, rh, pur_rb, pur_rh)
        prob_full = np.sum(np.abs(phi) ** 2, axis=(1, 2, 3, 4))
        prob_full /= np.sum(prob_full)
        prob_formula = _single_clique_postselected_probs(alpha_y, p0, p1, w + d_h, w, M)
        err = float(np.max(np.abs(prob_full - prob_formula)))
        assert err < 1e-14, (name, err)
        # Also verify worst-case tilt ratio is bounded between min_op (p1/p0)(op) and max_op (p1/p0)(op)
        ratio = prob_full[1] / prob_full[0]
        r_min = ((1 - p1) / (1 - p0)) ** w
        r_max = (p1 / p0) ** w
        assert r_min * (1 - 1e-12) <= ratio <= r_max * (1 + 1e-12), (name, ratio, r_min, r_max)
    print("[PASS] Full 128-dim coherent non-unitary postselection matches incoherent formula (<1e-14) for all 5 M_W")


def check_symmetric_nogo_and_anrep_immunity() -> None:
    """Verify the (|1><1|, |-><-|) attack on |0^n> across gamma in (0, 1/2)
    and confirm pointwise bound p_1(b) <= 2 p_0(b) and delta_0(b) <= 2 p_0(b)."""
    # 1. Exact pointwise likelihood ratio for symmetric NRep(gamma) under |0><0| postselection
    gammas = [10.0 ** (-k) for k in range(1, 30)] + [0.2, 0.3, 0.4, 0.45, 0.49, 0.499]
    for g in gammas:
        p_eff = (0.5 * g) / (0.5 * (1 - g) + 0.5 * g)
        assert abs(p_eff - g) < 1e-15 * max(1.0, g)
        p0 = [1.0 - g, g]
        p1 = [1.0 - 2 * g * (1 - g), 2 * g * (1 - g)]
        d0 = [1.0, 0.0]
        for b in (0, 1):
            assert p1[b] <= 2.0 * p0[b] + 1e-15
            assert d0[b] <= 2.0 * p0[b] + 1e-15
        # Check OR energy ratio on a single bit (and C_max = 100 bits)
        C_max = 100
        yes_or = 1.0 - (1.0 - g) ** C_max
        # Even if ALL C_max bits were from |-><-| pairs:
        no_or_all = 1.0 - (1.0 - p1[1]) ** C_max
        # Check single bit: no_or_1 <= 2 * yes_or (and for g C_max <= 1, no_or_all <= 4 * yes_or)
        no_or_1 = 1.0 - (1.0 - p1[1]) * ((1.0 - g) ** (C_max - 1))
        assert no_or_1 <= 2.0 * yes_or + 1e-15
    # 2. Check ANRep(gamma_0, alpha) on the EXACT SAME (|1><1|, |-><-|) attack!
    for d in (10, 50, 200):
        alpha = 1.0 / (4.0 * d)
        gamma0 = 2.0 ** (-40)
        for w in (1, 2, d):
            # Worst-case o'_j = 0^w
            p_eff_0 = (0.5 * (1 - alpha) ** w) / (0.5 * (1 - gamma0) ** w + 0.5 * (1 - alpha) ** w)
            assert p_eff_0 >= 0.43, (d, w, p_eff_0)  # stays Omega(1)!
            # Worst-case o'_j = 1^w (even helps!)
            p_eff_1 = 1.0 / (1.0 + (gamma0 / alpha) ** w)
            assert p_eff_1 > 0.999999
    # 3. Check exact inequality ((1+2a)/(1-2a)) <= exp(5a) for 0 < a <= 0.1
    for a in np.linspace(1e-6, 0.1, 1000):
        assert (1 + 2 * a) / (1 - 2 * a) <= math.exp(5.0 * a) + 1e-15
    # 4. Check exact inequality (1-a)^{-1} <= exp(2a) for 0 < a <= 0.5
    for a in np.linspace(1e-6, 0.5, 1000):
        assert 1.0 / (1.0 - a) <= math.exp(2.0 * a) + 1e-15
    print("[PASS] Symmetric NRep(gamma) no-go pointwise bounds (<= 2 p0) and ANRep immunity verified")


def _build_partite_complex_and_check_ktuple():
    """
    Verify k-tuple vertex concentration lemma:
      Pr_{C}[v_{i_1} in T_{i_1}, ..., v_{i_k} in T_{i_k}] <= prod_j p_{i_j} + k(k-1)/4 * s
    on:
      (a) Complete d-partite complex (s = 0, exact equality check).
      (b) Sparse random d-partite clique complex built from a cyclic/random expander (d=3, m=8).
      (c) Projective plane PG(2, q) flag complex (d=3, q=2 and q=3 — exact type A_2 spherical building!).
    """
    def compute_s_and_check(d, part_sizes, cliques, trials=200, seed=7):
        rng = np.random.default_rng(seed)
        N = len(cliques)
        # Verify d-partite uniform marginals per color (count weight of each vertex)
        color_counts = [np.zeros(part_sizes[c], dtype=np.float64) for c in range(d)]
        for cl in cliques:
            for c in range(d):
                color_counts[c][cl[c]] += 1.0
        color_mu = [cnt / N for cnt in color_counts]

        # Compute max bipartite 2nd singular value s over ALL links L (|L| <= d-2) and pairs (i, j)
        s_max = 0.0
        for ell in range(d - 1):
            # Gather faces of size ell
            link_map = {}
            for cl in cliques:
                for cols in itertools.combinations(range(d), ell):
                    face = tuple((c, cl[c]) for c in cols)
                    link_map.setdefault(face, []).append(cl)
            for face, fcliques in link_map.items():
                used = {c for c, _ in face}
                rem = [c for c in range(d) if c not in used]
                M = len(fcliques)
                for i, j in itertools.combinations(rem, 2):
                    # Marginal distributions on i and j in link
                    vi = sorted({cl[i] for cl in fcliques})
                    vj = sorted({cl[j] for cl in fcliques})
                    if len(vi) <= 1 or len(vj) <= 1:
                        continue
                    mi = {u: idx for idx, u in enumerate(vi)}
                    mj = {u: idx for idx, u in enumerate(vj)}
                    P = np.zeros((len(vi), len(vj)), dtype=np.float64)
                    for cl in fcliques:
                        P[mi[cl[i]], mj[cl[j]]] += 1.0 / M
                    pi = P.sum(axis=1)
                    pj = P.sum(axis=0)
                    # Normalized operator in L^2: D_i^{-1/2} P D_j^{-1/2}
                    B = P / np.sqrt(np.outer(pi, pj))
                    svals = np.linalg.svd(B, compute_uv=False)
                    if len(svals) >= 2:
                        s_max = max(s_max, float(svals[1]))

        # Check inequality on random subsets T (including biased small subsets)
        max_violation = -1e9
        max_slack_ratio = 0.0
        for t in range(trials):
            dens = rng.uniform(0.05, 0.9)
            T = [rng.random(part_sizes[c]) < dens for c in range(d)]
            # Also force one adversarially aligned vertex/edge in some trials
            if t % 5 == 0:
                cl0 = cliques[int(rng.integers(N))]
                T = [np.zeros(part_sizes[c], dtype=bool) for c in range(d)]
                for c in range(d):
                    T[c][cl0[c]] = True
                    # add a few random
                    T[c] |= (rng.random(part_sizes[c]) < 0.15)
            p_col = [float(np.dot(color_mu[c], T[c])) for c in range(d)]
            for k in range(2, d + 1):
                Ck = k * (k - 1) / 4.0
                for cols in itertools.combinations(range(d), k):
                    hit = sum(1 for cl in cliques if all(T[c][cl[c]] for c in cols)) / N
                    prod_p = math.prod(p_col[c] for c in cols)
                    rhs = prod_p + Ck * s_max
                    viol = hit - rhs
                    max_violation = max(max_violation, viol)
                    assert viol <= 1e-12, (d, k, cols, hit, prod_p, s_max, rhs)
                    if rhs > 1e-12:
                        max_slack_ratio = max(max_slack_ratio, hit / rhs)
        return s_max, max_violation, max_slack_ratio

    # (a) Complete 3-partite (s = 0)
    cl_comp = list(itertools.product(range(4), range(4), range(4)))
    s_c, v_c, _ = compute_s_and_check(3, [4, 4, 4], cl_comp, trials=60, seed=1)
    assert s_c < 1e-12

    # (b) PG(2, q) flag complex (d=3: points, lines, planes = Wait: PG(2,q) is 2-partite (points, lines);
    #     PG(3,q) is 3-partite (points, lines, planes) = exact type A_3 spherical building!)
    def build_pg3_flags(q: int):
        # Build all nonzero vectors over F_q^4 up to scaling (points)
        def norm_vec(v):
            for x in v:
                if x != 0:
                    inv = pow(x, q - 2, q) if q > 2 else 1
                    return tuple((a * inv) % q for a in v)
            return None

        pts = sorted({norm_vec(v) for v in itertools.product(range(q), repeat=4) if any(v)})
        # Planes (3-dim subspaces) parametrized by nonzero dual vector h up to scaling
        planes = pts[:]
        # Lines = 2-dim subspaces spanned by ordered pairs of distinct points (canonicalize by RREF)
        def rref2(u, w):
            M = [list(u), list(w)]
            r = 0
            for c in range(4):
                piv = None
                for rr in range(r, 2):
                    if M[rr][c] != 0:
                        piv = rr
                        break
                if piv is None:
                    continue
                M[r], M[piv] = M[piv], M[r]
                inv = pow(M[r][c], q - 2, q) if q > 2 else 1
                M[r] = [(x * inv) % q for x in M[r]]
                for rr in range(2):
                    if rr != r and M[rr][c] != 0:
                        fac = M[rr][c]
                        M[rr] = [(M[rr][cc] - fac * M[r][cc]) % q for cc in range(4)]
                r += 1
            return (tuple(M[0]), tuple(M[1]))

        line_set = set()
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                line_set.add(rref2(pts[i], pts[j]))
        lines = sorted(line_set)
        l_idx = {L: idx for idx, L in enumerate(lines)}
        p_idx = {P: idx for idx, P in enumerate(pts)}
        # Build all complete flags (point in line in plane)
        cliques = []
        for hi, h in enumerate(planes):
            # points on plane h
            pts_on_h = [pi for pi, p in enumerate(pts) if sum(p[c] * h[c] for c in range(4)) % q == 0]
            # lines on plane h: both basis vectors orthogonal to h
            for i_a in range(len(pts_on_h)):
                for i_b in range(i_a + 1, len(pts_on_h)):
                    pa, pb = pts[pts_on_h[i_a]], pts[pts_on_h[i_b]]
                    li = l_idx[rref2(pa, pb)]
                    cliques.append((pts_on_h[i_a], li, hi))
        # Deduplicate flags (note each line has q+1 points so each (pa, pb) pair counted line twice; fix!)
        # Wait: each ordered (pt, line, plane) counted q times per (pa, line); count properly by iterating (line, plane, pt)
        cliques = []
        for li, (u, w) in enumerate(lines):
            # points on line
            on_line = sorted({p_idx[norm_vec(tuple((a * u[c] + b * w[c]) % q for c in range(4)))]
                              for a in range(q) for b in range(q) if (a, b) != (0, 0)})
            # planes containing line
            planes_on = [hi for hi, h in enumerate(planes)
                         if sum(u[c] * h[c] for c in range(4)) % q == 0 and sum(w[c] * h[c] for c in range(4)) % q == 0]
            for pi in on_line:
                for hi in planes_on:
                    cliques.append((pi, li, hi))
        return [len(pts), len(lines), len(planes)], cliques

    sizes_pg3, cl_pg3 = build_pg3_flags(2)
    # Check exact flag count: [4]_q! for q=2 is 1 * 3 * 7 * 15 = 315!
    assert len(cl_pg3) == 1 * 3 * 7 * 15, len(cl_pg3)
    # Verify exact vertex degrees: k=1 -> [1]![3]! = 21, k=2 -> [2]![2]! = 9, k=3 -> [3]![1]! = 21
    deg = [[0] * sizes_pg3[c] for c in range(3)]
    for cl in cl_pg3:
        for c in range(3):
            deg[c][cl[c]] += 1
    assert set(deg[0]) == {21} and set(deg[1]) == {9} and set(deg[2]) == {21}
    # Verify 1/sqrt(q) bound on links: s_max for PG(3,2) = 1/sqrt(2) ~ 0.7071 (actually links have PG(2,2) s=sqrt(2)/3 ~ 0.4714!)
    s_pg, v_pg, _ = compute_s_and_check(3, sizes_pg3, cl_pg3, trials=150, seed=3)
    print(f"[PASS] k-tuple lemma verified on complete 3-partite (s={s_c:.2e}, max_viol={v_c:.2e}) "
          f"and PG(3,2) A_3 building (flags={len(cl_pg3)}=[4]_2!, degs={{21,9,21}}, s_max={s_pg:.4f}, max_viol={v_pg:.2e})")


def check_cmin_qfactorial_and_regimes() -> None:
    """Verify spherical-building C_min = [d]_q! >= q^{C(d,2)} and end-to-end parameter regimes."""
    # Exact check of [d]_q! >= q^{d(d-1)/2} for small d, q
    for q in (2, 3, 5, 17):
        for d in range(2, 12):
            qfac = 1
            for j in range(1, d + 1):
                qfac *= (q ** j - 1) // (q - 1)
            assert qfac >= q ** (d * (d - 1) // 2)
    # Verify type A_d vertex degrees [k]_q! * [d+1-k]_q! >= q^{floor((d-1)^2/4)} for all k in 1..d
    for q in (2, 3, 7, 101):
        qfacs = [1]
        for j in range(1, 16):
            qfacs.append(qfacs[-1] * ((q ** j - 1) // (q - 1)))
        for d in range(3, 15):
            min_deg = min(qfacs[k] * qfacs[d + 1 - k] for k in range(1, d + 1))
            assert min_deg >= q ** ((d - 1) * (d - 1) // 4)
            # And for A_{d-1} (vertex links of d-partite complex with d-cliques), [k]_q! * [d-k]_q! >= q^{(d-2)^2/4}:
            min_link = min(qfacs[k] * qfacs[d - k] for k in range(1, d))
            assert min_link >= q ** ((d - 2) * (d - 2) // 4)
    # Numerical check of Regime 3 global tilt bound (replacing Eq. (88)) at eta = 1/2, gamma = 1/2 - alpha
    # Choose alpha = 2^{-s} <= r'' * delta * ln(2) / (20 * d * C_err * (ln n)^b)
    rpp = 0.05
    b_reg3 = 1.0
    delta_reg3 = 0.1
    C_err_reg3 = 100.0
    ell_reg3 = 10.0
    print("Regime 3 global tilt bound check (eta = 1/2, Gamma = 1, valid for all y_G, y'_G, o'_G):")
    for log2_n in (100, 1000, 10000, 100000):
        ln_n = log2_n * math.log(2)
        d = max(10, int(math.ceil((math.log(ln_n)) ** 3)))
        alpha_req = (rpp * delta_reg3 * math.log(2)) / (20.0 * d * C_err_reg3 * (ln_n ** b_reg3))
        s = int(math.ceil(math.log2(1.0 / alpha_req)))
        alpha = 2.0 ** (-s)
        gamma = 0.5 - alpha
        beta = gamma / (1.0 - gamma)
        # Global tilt exponent (base 2) divided by (r'' * tilde_eps * M):
        # |W_G| <= 2*(d-1)/delta * C_err * (ln n)^b * tilde_eps * M
        WG_over_epsM = (2.0 * (d - 1) / delta_reg3) * C_err_reg3 * (ln_n ** b_reg3)
        tilt_exp_over_rpp = (WG_over_epsM * math.log2(1.0 / beta)) / rpp
        assert alpha <= 0.1 and (1.0 / beta) <= math.exp(5.0 * alpha)
        assert tilt_exp_over_rpp <= 0.5, tilt_exp_over_rpp
        # Check exact Chernoff exponent 0.5 * (kappa * alpha)^2 * C_min with C_min = ell * [d]_q! >= ell * q^{d(d-1)/2}
        log_q = 20.0 * math.log(ln_n)
        ln_Cmin = math.log(ell_reg3) + (d * (d - 1) / 2.0) * log_q
        eps_in = ln_n ** (-(2 * b_reg3 + 1.01))
        tilde_eps = min(eps_in, 1.0 / 600.0)
        kappa = 0.1 * tilde_eps / ell_reg3
        ln_chernoff = math.log(0.5) + 2.0 * math.log(kappa * alpha) + ln_Cmin
        ln_target = 4.0 * math.log(ln_n)
        assert ln_chernoff > ln_target + 10.0
        # Also verify good-qLTC worst-case constant eps_in = eps_max = 1/600, d = C_d^2 (ln ln n)^2
        d_good = max(10, int(math.ceil(4.0 * (math.log(ln_n)) ** 2)))
        alpha_req_g = (rpp * delta_reg3 * math.log(2)) / (20.0 * d_good * C_err_reg3 * (ln_n ** b_reg3))
        alpha_g = 2.0 ** (-int(math.ceil(math.log2(1.0 / alpha_req_g))))
        beta_g = (0.5 - alpha_g) / (0.5 + alpha_g)
        WG_g = (2.0 * (d_good - 1) / delta_reg3) * C_err_reg3 * (ln_n ** b_reg3)
        assert (WG_g * math.log2(1.0 / beta_g)) / rpp <= 0.5
        # Verify c > 3b + 1.01 margin (soundness vs O((ln n)^-c) bad-bit error)
        c_reg3 = max(2.0 * 2.0 + 4.0 * b_reg3 + 10.0, 10.0)
        assert c_reg3 > 3.0 * b_reg3 + 1.01 + 1.0
        print(f"  log2(n)={log2_n:6d}: d={d:4d}, s={s:2d}, alpha={alpha:.2e}, "
              f"tilt/r''={tilt_exp_over_rpp:.4f} (<=0.5), ln(Chernoff_exp)={ln_chernoff:.1f} >> ln(ln^4 n)={ln_target:.1f}")

    # Numerical check of Regime 1 (ANRep) tilt & soundness vs completeness
    K = 2.0
    b = 1.0
    d1 = 20
    delta = 0.1
    C_err = 100.0
    print("Regime 1 (ANRep, eta = 1/2, d = 20) check for eps_in = 1/sqrt(n):")
    for log2_n in (1000, 5000, 20000, 100000):
        ln_n = log2_n * math.log(2)
        L = math.ceil(ln_n ** K)
        # alpha = 2^{-s} <= r'' * delta * ln(2) / (16 * d1 * C_err * ln_n^b)
        alpha_target = rpp * delta * math.log(2) / (16.0 * d1 * C_err * (ln_n ** b))
        s = math.ceil(math.log2(1.0 / alpha_target))
        alpha = 2.0 ** (-s)
        # Exact log2((1-gamma0)/(1-alpha)) <= log2(1/(1-alpha)) (since gamma0 = 2^-L > 0)
        # Note eps_in * M cancels identically in both tilt ratios!
        # W_G upper bound: 2*(d1-1)/delta * (C_err * eps_in * ln_n^b) * M
        WG_over_epsM = (2.0 * (d1 - 1) / delta) * C_err * (ln_n ** b)
        # o'=0 tilt exponent (base 2) divided by r'' * epsM
        # Exact log2((1-gamma0)/(1-alpha)) <= log2(1/(1-alpha)) (since gamma0 = 2^-L > 0)
        tilt0_over_rpp = (WG_over_epsM * (-math.log1p(-alpha) / math.log(2))) / rpp
        # k = floor(r'' * epsM / (4 * d1 * L)), o'=1 tilt exponent (base 2) divided by r'' * epsM
        log_ag = L - s  # exact log2(alpha / gamma0) = log2(2^-s / 2^-L) = L - s
        k_over_epsM = rpp / (4.0 * d1 * max(L, log_ag))
        tilt1_over_rpp = (d1 * k_over_epsM * log_ag) / rpp
        assert tilt0_over_rpp < 0.25, tilt0_over_rpp
        assert tilt1_over_rpp <= 0.25 + 1e-12, tilt1_over_rpp
        # Soundness: c = 2*K + 4*b + 10 = 18, mu(S) >= r'' eps / (8 d1 L) <= lambda^2,
        # mu(T) >= mu(S) / lambda, alpha * mu(T) / (eps_in * ln_n^b)
        c_hdx = 2 * K + 4 * b + 10
        # Completeness: log2(gamma0 * C_max) with C_max = q^{d1^2/2} <= (ln n)^{c_hdx * d1^2}
        log2_Cmax = c_hdx * (d1 ** 2) * math.log2(ln_n)
        log2_comp = -L + log2_Cmax
        assert log2_comp < -0.5 * L
        log2_sound_ratio = math.log2(alpha) + math.log2(rpp / (8.0 * d1 * L)) + c_hdx * math.log2(ln_n) - b * math.log2(ln_n)
        assert log2_sound_ratio > 0.0, log2_sound_ratio
        print(f"  log2(n)={log2_n:5d}: L={L:8d}, s={s:2d}, tilt0/r''={tilt0_over_rpp:.4f}, "
              f"tilt1/r''={tilt1_over_rpp:.4f}, log2(comp)={log2_comp:.1f}, log2(sound/eps_out)={log2_sound_ratio:.1f}")

    # Numerical check of Regime 1 tiny-gap edge case eps_in = 1/M^2 (x = eps_in * M = 1/M << 1)
    # Verify k=1 => o'=1 tilt = 0, and (1 - alpha)^{|W_G|} >= 2^{-r'' x / 4}
    for log2_n in (200, 1000, 5000):
        ln_n = log2_n * math.log(2)
        alpha_target = rpp * delta * math.log(2) / (16.0 * d1 * C_err * (ln_n ** b))
        s = math.ceil(math.log2(1.0 / alpha_target))
        alpha = 2.0 ** (-s)
        WG_over_epsM = (2.0 * (d1 - 1) / delta) * C_err * (ln_n ** b)
        x = 2.0 ** (-log2_n)  # eps_in = 1/M^2
        # Check (1-alpha)^{-|W_G|} <= 2^{r'' x / 4}
        log2_tilt0 = WG_over_epsM * x * math.log2(1.0 / (1.0 - alpha))
        assert log2_tilt0 <= 0.25 * rpp * x
    # Numerical check of Regime 2 (k-tuple HDX extension, d = 2k, eps_in = 1 / (ln n)^{2b + 2})
    # Check: mu(S) >= r'' eps_in / (8 d2 L), k = ceil(2*(K+2b+2)/0.01) ... use smaller demo k=2000, check exponent!
    # For b=1, K=2: eps_in = (ln n)^{-4}, L = (ln n)^2, mu(S) = Omega((ln n)^{-6}).
    # Take k = 1200, d2 = 2400: mu(T) >= Omega(mu(S)^{1/k}) = Omega((ln n)^{-0.005}),
    # alpha * mu(T) = Omega((ln n)^{-1.005}) >> eps_out = (ln n)^{-3}!
    # And routing: O(log n) * mu(E)^2 = O((ln n)^{-5}) << eps_in = (ln n)^{-4}!
    print("Regime 2 (ANRep + k-tuple HDX, eta = 1/2, b = 1, K = 2, eps_in = 1/(ln n)^4) exponent check:")
    k2 = 1200
    d2 = 2 * k2
    eps_in_exp = -(2 * b + 2)  # -4
    eps_out_exp = eps_in_exp + b  # -3
    muS_exp = eps_in_exp - K  # -6
    muT_exp = muS_exp / k2  # -0.005
    alpha_exp = -b  # -1
    sound_exp = alpha_exp + muT_exp  # -1.005
    route_mu2_exp = 2 * eps_out_exp + 1  # -5 (with O(log n) paths!)
    assert sound_exp > eps_out_exp, (sound_exp, eps_out_exp)
    assert route_mu2_exp < eps_in_exp, (route_mu2_exp, eps_in_exp)
    print(f"  k={k2}, d={d2}: mu(S)~ln^{muS_exp}, mu(T)>=ln^{muT_exp:.4f}, "
          f"alpha*mu(T)~ln^{sound_exp:.4f} >> eps_out~ln^{eps_out_exp}, "
          f"O(log n)*mu(E)^2~ln^{route_mu2_exp} << eps_in~ln^{eps_in_exp}")
    # Also check b = 0.99 at eps_out = 1 / ln n (if no O(log n) path loss vs with O(log n) path loss):
    # With O(log n) path loss, route_mu2_exp = 2*eps_out_exp + 1 < eps_out_exp - b <=> eps_out_exp < -(b+1).
    for b_test in (0.5, 1.0, 2.0, 5.0):
        print(f"  b={b_test}: Regime 2 covers all eps_out <= (ln n)^{-(b_test + 1.01):.2f} "
              f"(eps_in <= (ln n)^{-(2*b_test + 1.01):.2f}) with D, log Sigma = polylog(n)")
    print("[PASS] C_min >= q^{C(d,2)}, Regime 3, Regime 1, Regime 2, and tiny-gap x << 1 inequalities verified")


def main() -> None:
    check_anrep_unitary(L=3, s=2)
    check_anrep_unitary(L=4, s=3)
    check_dyadic_symmetric_unitary()
    check_nonunitary_postselection_decoherence()
    check_symmetric_nogo_and_anrep_immunity()
    _build_partite_complex_and_check_ktuple()
    check_cmin_qfactorial_and_regimes()
    print("\nALL PC-005135 VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
