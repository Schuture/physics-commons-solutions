#!/usr/bin/env python3
"""
Part 2 (PC-014924): H^2(G, Z_2) Kitaev-chain anomaly analysis:
  1. Parity-counting observation (Observation 1) on Zhou & Gu (arXiv:2410.19126)
     Eq. (177), [N_sigma mod 2] = [o_2] in H^2(G, Z_2), under two stated
     assumptions: (i) whether a_g is m-type or q/sigma-type depends solely on g
     (a function f: G -> Z_2), and (ii) the number of outgoing summands K(g, h)
     has constant parity K(g, h) == K_0 (mod 2) for all (g, h) (including a
     single outgoing summand K = 1 / per-vertex three-leg counting):
     - Interpretation A (counting all sigma-type strings in Eq. (176),
       f(g) + f(h) + K(g, h) f(gh) mod 2):
       * constant odd K_0 = 1: N_sigma(g, h) = (df)(g, h) mod 2 in B^2(G, Z_2),
         so [N_sigma mod 2] = [0] identically for every group G and every f.
       * constant even K_0 = 0: N_sigma(g, h) = f(g) + f(h) mod 2 fails the
         2-cocycle condition for every nonzero normalized f.
     - Interpretation B (counting RHS sigma-type summands only, K(g, h) f(gh) mod 2):
       * constant odd K_0 = 1: f(gh) mod 2 fails the 2-cocycle condition for every
         nonzero normalized f; constant even K_0 = 0 vanishes identically.
     - Explicit variable-parity counting example (showing the constant-parity
       hypothesis is necessary as a counting statement): for G = Z_4 x Z_4 with
       f = 1 away from 0, choosing K(g, h) in {1, 2} yields
       f(g) + f(h) + K(g, h) f(gh) == g_1 h_2 + df' (mod 2) in the nontrivial
       class [g_1 h_2] in H^2(Z_4 x Z_4, Z_2).
     NOTE: This parity-counting observation does NOT establish a counterexample
     to or refutation of Zhou & Gu's Eq. (177), because we do not construct a
     surface string-net model or G-graded super fusion category with trivial
     omega_2 and nontrivial [o_2] (nor exclude variable summand parity K(g, h)
     mod 2 in general multi-summand fusion rings).
  2. Super-modular [o_2] != 0 witnesses and Abelian permutation-lift scans for
     the exact sequence (Luo & Tian, arXiv:2610.14847, Main Theorem Eq. (1.3)):
       1 -> Z_2 -> Aut_LR(E) --r--> Aut_LR(C) -> 1
     - Unitary Abelian scan (19 v-type extensions, all split; consistent with
       Bulmash & Barkeshli arXiv:2109.10922 Prop. VI.4 & Cor. VI.5).
     - Unitary + anti-unitary Abelian Drinfeld-center scan (11 cases across
       Z_1(Vec_A^omega) x TC, Z_1(Vec_{Z_4}) x 3F, and Z_1(^{sVec}Vec_{Z_4}^{p=1,3}),
       all split).
     - Corrected semion-fermion witness for G_b = Z_2^T (Bulmash & Barkeshli
       arXiv:2109.10922 Sec. VI.A Eqs. (94)-(97)): G_f = Z_4^{T,f} with T^2 = (-1)^F
       (nontrivial omega_2(T, T) = 1 forced by {}^T s = s*psi; outside Zhou & Gu's
       trivial-omega_2 scope and not a Drinfeld center).
     - Explicit trivial-omega_2 super-modular witness: C = U(1)_2 x {1, psi},
       E = U(1)_2 x U(1)_{-4} (c_-(E) = 0), G_b = Q_8 (order 8), G_f = Z_2^f x Q_8
       (omega_2 = 0), with s_1(i)=s_1(k)=1 (anti-unitary), s_1(j)=s_1(-1)=0 (unitary):
       all fermionic symmetry fractionalization equations verified with eta_psi == +1,
       [o_2] = [s_1^2] != 0 in H^2(Q_8, Z_2) (0/256 lifts are homomorphisms), and
       matching bulk (n_2 = s_1^2, n_3 = s_1 cup t) verified unobstructed both via the
       Cartan-Eilenberg chain map ([O_5] = 0) and via an explicit normalized Z_4-valued
       4-cochain nu_4 solving d_T nu_4 = O_5 exhaustively on all 8^5 = 32,768 tuples
       (with exact proof that no Z_2-valued solution exists).
       Because C is NOT a Drinfeld center Z_1(S_1), it has no surface string-net
       fusion rule or N_sigma and is NOT claimed as a counterexample to Eq. (177).
  3. Loo & Wang (arXiv:2412.18528) Sec. V.E (G = Z_4 x Z_4, unitary, omega_2 = 0)
     bulk/pullback verification, explicit closed-form bulk nu_4, heuristic 2-label
     bookkeeping, and concrete obstructions to standalone 2-label n_2-twisted F-moves:
     - Bulk (n_2, n_3, O_5, nu_4) checks: dn_2 = 0 (4,096), [n_2] != 0,
       dn_3 = n_2 cup n_2 (65,536), Zhou & Gu Eq. (I6) == Loo & Wang Sec. V.B
       pointwise (500 random 6-tuples), and an explicit closed-form normalized
       Z_4-valued 4-cochain nu_4 solving d nu_4 = O_5[n_2, n_3] exhaustively on
       all 16^5 = 1,048,576 5-tuples (0 mismatches; proving [O_5] = 0 directly).
     - Heuristic 2-label rule a_g x b_h x sigma_bulk^{n_2(g,h)} =
       C^{p|q}([a + b + n_2(g,h)]_2)_{gh}: ONLY quantum-dimension bookkeeping,
       per-vertex sigma-parity a + b + c == n_2 mod 2, mod-2 bulk sigma_bulk
       conservation, and 2-mode Majorana anticommutation sign (-1)^{dn_3} are
       checked; n_2-twisted F-moves are NOT constructed and categorical
       consistency of this rule is NOT established.
     - Two concrete obstructions to standalone 2-label n_2-twisted F-moves on
       G = Z_4 x Z_4:
       (a) Integer bulk-Majorana count mismatch n_2(g,h)+n_2(gh,k) !=
           n_2(h,k)+n_2(g,hk) on 512/4,096 triples (e.g. (1,0),(0,1),(0,1) gives
           2 vs 0), giving dim V_LHS != dim V_RHS by a factor of 2 without
           coupling to bulk Majorana-reconnection / complex-fermion operators.
       (b) On the 2-label extension G' = Z_2 x_{n_2} (Z_4 x Z_4) = SmallGroup(32,2),
           the residual complex-fermion 3-cocycle N_3' = n_3' + m_1' cup n_2'
           satisfies dN_3' = 0 (0/1,048,576) and N_3' not in B^3(G', Z_2) (exact
           GF(2) elimination), confirming that at least the second extension
           G'' = SmallGroup(64,23) (4 labels per g; verified associative on all
           262,144 triples and dm_2'' = N_3'' with 0/262,144 mismatches) is
           required before bosonic 4-cocycle trivialization. (Similarly for Q_8,
           N_3' not in B^3(Z_2 x_{s_1^2} Q_8, Z_2).)
"""
import itertools, json, os
import numpy as np


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def make_group_mul(kind):
    if kind == "Z2":
        return np.array([[0, 1], [1, 0]], dtype=np.int64)
    if kind == "Z4":
        return np.array([[(i + j) % 4 for j in range(4)] for i in range(4)], dtype=np.int64)
    if kind == "Z2xZ2":
        return np.array([[i ^ j for j in range(4)] for i in range(4)], dtype=np.int64)
    if kind == "S3":
        # Elements as permutations of (0,1,2)
        perms = list(itertools.permutations(range(3)))
        idx = {p: i for i, p in enumerate(perms)}
        mul = np.zeros((6, 6), dtype=np.int64)
        for i, p in enumerate(perms):
            for j, q in enumerate(perms):
                mul[i, j] = idx[tuple(p[q[k]] for k in range(3))]
        return mul
    if kind == "D4":
        # (a, b) with r^a s^b, a in Z_4, b in Z_2, s r = r^3 s
        elems = [(a, b) for a in range(4) for b in range(2)]
        idx = {e: i for i, e in enumerate(elems)}
        mul = np.zeros((8, 8), dtype=np.int64)
        for i, (a1, b1) in enumerate(elems):
            for j, (a2, b2) in enumerate(elems):
                a = (a1 + ((-1) ** b1) * a2) % 4
                b = b1 ^ b2
                mul[i, j] = idx[(a, b)]
        return mul
    if kind == "Z2xZ4":
        elems = [(a, b) for a in range(2) for b in range(4)]
        idx = {e: i for i, e in enumerate(elems)}
        mul = np.zeros((8, 8), dtype=np.int64)
        for i, (a1, b1) in enumerate(elems):
            for j, (a2, b2) in enumerate(elems):
                mul[i, j] = idx[(a1 ^ a2, (b1 + b2) % 4)]
        return mul
    if kind == "Q8":
        # Elements: 0=1, 1=-1, 2=i, 3=-i, 4=j, 5=-j, 6=k, 7=-k
        coords = [(0,0,0),(1,0,0),(0,1,0),(1,1,0),(0,0,1),(1,0,1),(0,1,1),(1,1,1)]
        cidx = {e: i for i, e in enumerate(coords)}
        mul = np.zeros((8, 8), dtype=np.int64)
        for i, (a1, b1, c1) in enumerate(coords):
            for j, (a2, b2, c2) in enumerate(coords):
                omq = (b1 * b2 + c1 * c2 + c1 * b2) & 1
                mul[i, j] = cidx[(a1 ^ a2 ^ omq, b1 ^ b2, c1 ^ c2)]
        return mul
    raise ValueError(kind)


def gf2_rank_int(A):
    piv = {}
    for row in A:
        w = 0
        for c in np.flatnonzero(row & 1):
            w |= 1 << int(c)
        while w:
            lsb = w & -w
            if lsb in piv:
                w ^= piv[lsb]
            else:
                piv[lsb] = w
                break
    return len(piv)


# ---------------------------------------------------------------------------
# 1. Parity-counting observation on Zhou & Gu (arXiv:2410.19126) Eq. (177)
# ---------------------------------------------------------------------------

def verify_eq177_parity_counting():
    print("=== 1. Parity-counting observation on 2410.19126 Eq. (177) + variable-K example ===")
    summary = []
    for name in ("Z2", "Z4", "Z2xZ2", "S3", "D4", "Z2xZ4", "Q8"):
        mul = make_group_mul(name)
        ng = len(mul)
        # Build D_1: C^1(G, Z_2) -> C^2(G, Z_2)
        D1 = np.zeros((ng * ng, ng), dtype=np.int64)
        for g in range(ng):
            for h in range(ng):
                r = g * ng + h
                D1[r, h] ^= 1; D1[r, mul[g, h]] ^= 1; D1[r, g] ^= 1
        r1 = gf2_rank_int(D1)
        # Test ALL 2^ng functions f: G -> Z_2 (at most 2^8 = 256!)
        # Interp A (constant odd K_0=1, incl. K=1 single summand): N_sigma(g, h) = f(g) + f(h) + f(gh) mod 2
        # Interp A (constant even K_0=0): N_sigma(g, h) = f(g) + f(h) mod 2
        # Interp B (RHS only, constant odd K_0=1): N_B(g, h) = f(gh) mod 2
        n_checked = 0
        n_nontriv_A_odd = 0
        n_noncoc_A_even = 0
        n_noncoc_B_odd = 0
        for mask in range(1 << ng):
            f = np.array([(mask >> g) & 1 for g in range(ng)], dtype=np.int64)
            n_checked += 1
            nA = np.array([(f[g] ^ f[h] ^ f[mul[g, h]]) for g in range(ng) for h in range(ng)], dtype=np.int64)
            assert np.array_equal(nA, (D1 @ f) & 1)
            if gf2_rank_int(np.hstack([D1, nA[:, None]])) > r1:
                n_nontriv_A_odd += 1
            # For both Interp A (even K_0=0: f(g)+f(h)) and Interp B (odd K_0=1: f(gh)),
            # dN(g, h, k) = f(hk) + f(gh) mod 2!
            if f[0] == 0 and np.any(f):
                bad_coc = False
                for g in range(ng):
                    for h in range(ng):
                        for k in range(ng):
                            if (f[mul[h, k]] ^ f[mul[g, h]]) != 0:
                                bad_coc = True; break
                        if bad_coc: break
                    if bad_coc: break
                if bad_coc:
                    n_noncoc_A_even += 1
                    n_noncoc_B_odd += 1
        assert n_nontriv_A_odd == 0
        n_nonzero_norm_f = (1 << (ng - 1)) - 1
        assert n_noncoc_A_even == n_nonzero_norm_f
        assert n_noncoc_B_odd == n_nonzero_norm_f
        print(f"  {name:6s} (|G|={ng}): all {n_checked} f:G->Z_2 | Interp A (odd K_0) in B^2: {n_checked}/{n_checked} | "
              f"Interp A (even K_0) & B (odd K_0) non-cocycle: {n_noncoc_B_odd}/{n_nonzero_norm_f}")
        summary.append({
            "group": name, "order": ng, "functions_tested": n_checked,
            "interp_A_const_odd_K_nontrivial_H2": n_nontriv_A_odd,
            "interp_A_const_even_K_non_cocycle_of_nonzero_norm_f": f"{n_noncoc_A_even}/{n_nonzero_norm_f}",
            "interp_B_const_odd_K_non_cocycle_of_nonzero_norm_f": f"{n_noncoc_B_odd}/{n_nonzero_norm_f}",
        })

    # Verify the variable-parity K(g, h) counterexample on G = Z_4 x Z_4:
    # With f(0) = 0 and f(g) = 1 for g != 0, choosing K(g, h) in {1, 2} yields
    # N_sigma(g, h) = f(g) + f(h) + K(g, h) f(gh) == g_1 h_2 + df' (mod 2),
    # a 2-cocycle in the nontrivial class [g_1 h_2] in H^2(Z_4 x Z_4, Z_2).
    ng16 = 16
    g1 = np.array([g >> 2 for g in range(ng16)], dtype=np.int64)
    g2 = np.array([g & 3 for g in range(ng16)], dtype=np.int64)
    mul16 = np.zeros((ng16, ng16), dtype=np.int64)
    for g in range(ng16):
        for h in range(ng16):
            mul16[g, h] = (((g1[g] + g1[h]) & 3) << 2) | ((g2[g] + g2[h]) & 3)
    fp = np.zeros(ng16, dtype=np.int64)
    fp[(1 << 2) | 1] = 1  # (1, 1)
    fp[(1 << 2) | 3] = 1  # (1, 3)
    n2_orig = (g1[:, None] * g2[None, :]) & 1
    n2_tilde = np.array([[(n2_orig[g, h] ^ fp[g] ^ fp[h] ^ fp[mul16[g, h]]) & 1
                          for h in range(ng16)] for g in range(ng16)], dtype=np.int64)
    # Vanishes whenever g=0, h=0, or gh=0
    for g in range(ng16):
        for h in range(ng16):
            if g == 0 or h == 0 or mul16[g, h] == 0:
                assert n2_tilde[g, h] == 0
    # 2-cocycle on all 4,096 triples and asymmetric => nontrivial class [g_1 h_2]
    dn2_bad = 0
    for g in range(ng16):
        for h in range(ng16):
            for k in range(ng16):
                if (n2_tilde[h, k] ^ n2_tilde[mul16[g, h], k] ^ n2_tilde[g, mul16[h, k]] ^ n2_tilde[g, h]) != 0:
                    dn2_bad += 1
    assert dn2_bad == 0 and n2_tilde[4, 1] == 0 and n2_tilde[1, 4] == 1  # asymmetric => nontrivial class [g_1 h_2]
    f_nonzero = np.array([0 if g == 0 else 1 for g in range(ng16)], dtype=np.int64)
    K_mat = np.ones((ng16, ng16), dtype=np.int64)
    for g in range(1, ng16):
        for h in range(1, ng16):
            if mul16[g, h] != 0:
                K_mat[g, h] = 1 if n2_tilde[g, h] == 1 else 2
    N_varK = np.array([[(f_nonzero[g] + f_nonzero[h] + K_mat[g, h] * f_nonzero[mul16[g, h]]) % 2
                        for h in range(ng16)] for g in range(ng16)], dtype=np.int64)
    assert np.array_equal(N_varK, n2_tilde)
    k1_cnt = int(np.count_nonzero(K_mat == 1))
    k2_cnt = int(np.count_nonzero(K_mat == 2))
    print(f"  Variable-parity K(g,h) in {{1,2}} counting example on Z_4 x Z_4 (f=1 away from 0): "
          f"K=1 on {k1_cnt} pairs, K=2 on {k2_cnt} pairs | dn2 mismatches={dn2_bad}/4096 | "
          f"N_sigma == g_1 h_2 + df' (asymmetric: N(e1,e2)={int(N_varK[4,1])}, N(e2,e1)={int(N_varK[1,4])}): PASS")
    return {
        "constant_parity_K_exhaustive": summary,
        "variable_parity_K_example": {
            "group": "Z_4 x Z_4",
            "f_definition": "f(0) = 0, f(g) = 1 for all g != 0",
            "f_prime_support": [[1, 1], [1, 3]],
            "K_values_allowed": [1, 2],
            "K_eq_1_pairs": k1_cnt,
            "K_eq_2_pairs": k2_cnt,
            "dn2_mismatches_4096": dn2_bad,
            "nontrivial_asymmetry": {"N(e1,e2)": int(N_varK[4, 1]), "N(e2,e1)": int(N_varK[1, 4])},
            "cohomology_class": "[g_1 h_2] != 0 in H^2(Z_4 x Z_4, Z_2)",
        },
        "refutes_eq177": False,
        "scope_note": "Parity-counting observation only under constant-parity K(g,h) mod 2 and g-only sigma-type assignment; does not establish a counterexample to Eq. (177) without a surface model or G-graded super fusion category with trivial omega_2 and nontrivial [o_2].",
    }


# ---------------------------------------------------------------------------
# 2. Explicit [o_2] != 0 in H^2(G, Z_2) witness via exact Abelian modular extensions
#    1 -> Z_2 -> Aut_LR(E) --r--> Aut_LR(C) -> 1  (Luo & Tian 2610.14847 Eq. (1.3))
# ---------------------------------------------------------------------------

def search_abelian_o2_witness():
    """
    For a finite Abelian group A with quadratic form theta: A -> Q/Z (so
    topological spin is exp(2*pi*i * theta(a)) and braiding bilinear form is
    B(a, b) = theta(a + b) - theta(a) - theta(b) mod 1), and a fermion psi in A
    with 2*psi = 0 and theta(psi) = 1/2:
      - E = (A, theta) is a minimal modular extension of C = psi^perp = {a : B(a, psi) = 0}
        whenever B is nondegenerate on A!
      - Aut_LR(E) = {M in Aut(A) : theta(Ma) = theta(a) for all a, M(psi) = psi}.
      - Aut_LR(C) = {M in Aut(C) : theta(Ma) = theta(a) for all a in C, M(psi) = psi}.
      - Exact sequence: 1 -> {1, alpha_psi} -> Aut_LR(E) -> Aut_LR(C) -> 1,
        where alpha_psi(a) = a + (2*B(a, psi) mod 2) * psi!
      - Check whether this extension is NON-SPLIT (i.e. [o_2] != 0 in H^2(Aut_LR(C), Z_2),
        and find the SMALLEST subgroup G <= Aut_LR(C) on which [o_2|_G] != 0)!
    """
    print("\n=== 2. Exact search for explicit nontrivial [o_2] != 0 in H^2(G, Z_2) ===")

    def test_theory(label, orders, theta_fn, psi):
        elems = list(itertools.product(*[range(o) for o in orders]))
        idx = {e: i for i, e in enumerate(elems)}
        r = len(orders)
        # Rational arithmetic mod 1 with common denominator D = 2 * lcm(orders)^2
        D = 2
        for o in orders:
            D = D * o // np.gcd(D, o)
        D = D * max(orders)  # ensures integers
        # Actually pass theta_num returning integer in [0, D-1] for denom D!
        D, th_int = theta_fn(elems)
        th = np.array([t % D for t in th_int], dtype=np.int64)
        B = np.zeros((len(elems), len(elems)), dtype=np.int64)
        add_tab = np.zeros((len(elems), len(elems)), dtype=np.int64)
        for i, a in enumerate(elems):
            for j, b in enumerate(elems):
                s = tuple((a[k] + b[k]) % orders[k] for k in range(r))
                add_tab[i, j] = idx[s]
        for i in range(len(elems)):
            for j in range(len(elems)):
                B[i, j] = (th[add_tab[i, j]] - th[i] - th[j]) % D
        # Check nondegeneracy of B (modular!) and fermion psi
        for i in range(len(elems)):
            if i != 0 and np.all(B[i] == 0):
                raise ValueError(f"{label}: degenerate B!")
        psi_i = idx[psi]
        assert add_tab[psi_i, psi_i] == 0 and (2 * th[psi_i]) % D == 0 and th[psi_i] != 0
        # Super-modular C = psi^perp
        C_idx = [i for i in range(len(elems)) if B[i, psi_i] == 0]
        # Basis generators of A: e_k
        gens = [tuple(1 if j == k else 0 for j in range(r)) for k in range(r)]
        # Enumerate valid images of each generator (same theta and order divides orders[k])
        cands = []
        for k, gk in enumerate(gens):
            ok_v = []
            tk = th[idx[gk]]
            for i, v in enumerate(elems):
                # check orders[k] * v == 0
                if all((orders[k] * v[j]) % orders[j] == 0 for j in range(r)) and th[i] == tk:
                    ok_v.append(i)
            cands.append(ok_v)
        # Recursively find all M in Aut_LR(E) (checking B preservation & M(psi)=psi)
        M_E = []
        chosen = [0] * r
        def rec(k):
            if k == r:
                # Check M(psi) == psi (linear combination)
                cur = 0
                for j in range(r):
                    for _ in range(psi[j]):
                        cur = add_tab[cur, chosen[j]]
                if cur != psi_i:
                    return
                # Check bijectivity (determinant/image size via linear map)
                # Build full map on A
                img = [0] * len(elems)
                for i, e in enumerate(elems):
                    cur = 0
                    for j in range(r):
                        for _ in range(e[j]):
                            cur = add_tab[cur, chosen[j]]
                    img[i] = cur
                if len(set(img)) != len(elems):
                    return
                M_E.append(tuple(img))
                return
            gk_i = idx[gens[k]]
            for v in cands[k]:
                # Check B(chosen[j], v) == B(e_j, e_k) for all j < k
                ok = True
                for j in range(k):
                    if B[chosen[j], v] != B[idx[gens[j]], gk_i]:
                        ok = False; break
                if ok:
                    chosen[k] = v
                    rec(k + 1)
        rec(0)
        # Quotient by ker r = {id, alpha_psi} (maps that restrict to identity on C_idx)
        # Group elements of Aut_LR(E) by their restriction tuple(img[c] for c in C_idx)
        by_res = {}
        for img in M_E:
            res = tuple(img[c] for c in C_idx)
            by_res.setdefault(res, []).append(img)
        # Verify Luo & Tian Eq. (1.3): EVERY fiber has size 2!
        fib_sizes = set(len(v) for v in by_res.values())
        assert fib_sizes == {2}, f"{label}: fiber sizes {fib_sizes} != {{2}}!"
        res_list = sorted(by_res.keys())
        nC = len(res_list)
        # Build group multiplication table of Aut_LR(C) and check splitting of 1 -> Z_2 -> Aut_LR(E) -> Aut_LR(C) -> 1!
        # Also check the exact kernel element alpha_psi:
        id_res = tuple(C_idx)
        ker = by_res[id_res]
        alpha_psi = [m for m in ker if m != tuple(range(len(elems)))][0]
        # Verify alpha_psi(a) = a + (2*B(a, psi)/D)*psi
        for i in range(len(elems)):
            exp_i = add_tab[i, psi_i] if B[i, psi_i] != 0 else i
            assert alpha_psi[i] == exp_i

        # Multiplication in Aut_LR(E)
        E_idx = {m: i for i, m in enumerate(M_E)}
        def comp(m1, m2):
            return tuple(m1[m2[i]] for i in range(len(elems)))

        # Find all subgroups G of Aut_LR(C) (or just check cyclic <g> first for a super-simple G = Z_2 or Z_4 witness!)
        C_idx_map = {r_: i for i, r_ in enumerate(res_list)}
        def res_of(m):
            return tuple(m[c] for c in C_idx)

        def is_split_on_subset(sub_res):
            """Check whether o_2|_sub is a 2-coboundary in H^2(sub, Z_2) (exact: test all sections s: sub -> E!)."""
            # Pick arbitrary base lift lift0[g] in by_res[g] (with lift0[1]=id)
            sub = list(sub_res)
            sub_map = {g: i for i, g in enumerate(sub)}
            ns = len(sub)
            lift0 = [tuple(range(len(elems))) if g == id_res else by_res[g][0] for g in sub]
            # o2(g, h) = 1 iff lift0[g]*lift0[h] != lift0[gh]
            o2 = np.zeros((ns, ns), dtype=np.int64)
            mul_s = np.zeros((ns, ns), dtype=np.int64)
            for i in range(ns):
                for j in range(ns):
                    pr = comp(lift0[i], lift0[j])
                    k = sub_map[res_of(pr)]
                    mul_s[i, j] = k
                    o2[i, j] = 0 if pr == lift0[k] else 1
            # Solve D_1 x = o2 over GF(2)
            D1 = np.zeros((ns * ns, ns), dtype=np.int64)
            for i in range(ns):
                for j in range(ns):
                    row = i * ns + j
                    D1[row, j] ^= 1; D1[row, mul_s[i, j]] ^= 1; D1[row, i] ^= 1
            r_d1 = gf2_rank_int(D1)
            r_aug = gf2_rank_int(np.hstack([D1, o2.reshape(-1, 1)]))
            return (r_aug == r_d1), o2, mul_s, lift0

        # Check cyclic subgroups <g> first (G = Z_2 witness = lift has order 4 instead of 2?!)
        z2_witness = None
        for g_res in res_list:
            # Generate <g_res>
            cyc = [id_res]
            cur = g_res
            while cur != id_res:
                cyc.append(cur)
                m_cur = comp(by_res[cur][0], by_res[g_res][0])
                cur = res_of(m_cur)
            spl, o2_c, mul_c, lift_c = is_split_on_subset(cyc)
            if not spl:
                z2_witness = (len(cyc), cyc, o2_c, lift_c)
                break
        # Check Klein-4 subgroups Z_2 x Z_2 if no cyclic witness
        v4_witness = None
        if z2_witness is None:
            ord2 = []
            for g_res in res_list:
                if g_res == id_res: continue
                if res_of(comp(by_res[g_res][0], by_res[g_res][0])) == id_res:
                    ord2.append(g_res)
            for i in range(len(ord2)):
                for j in range(i + 1, len(ord2)):
                    g1, g2 = ord2[i], ord2[j]
                    p12 = res_of(comp(by_res[g1][0], by_res[g2][0]))
                    p21 = res_of(comp(by_res[g2][0], by_res[g1][0]))
                    if p12 == p21 and p12 != id_res:
                        sub = [id_res, g1, g2, p12]
                        spl, o2_v, mul_v, lift_v = is_split_on_subset(sub)
                        if not spl:
                            v4_witness = (4, sub, o2_v, lift_v)
                            break
                if v4_witness: break
        # Also check full group (if |Aut_LR(C)| <= 48)
        full_split = None
        if nC <= 48:
            full_split, _, _, _ = is_split_on_subset(res_list)
        print(f"  {label:24s}: |A|={len(elems):2d}, |C|={len(C_idx):2d}, |Aut_LR(E)|={len(M_E):3d}, |Aut_LR(C)|={nC:2d}, "
              f"full_split={full_split}, cyc_wit={z2_witness[0] if z2_witness else None}, V4_wit={bool(v4_witness)}")
        return {"label": label, "nE": len(elems), "nC": len(C_idx), "autE": len(M_E), "autC": nC,
                "full_split": full_split, "z2_witness": z2_witness, "v4_witness": v4_witness, "elems": elems, "C_idx": C_idx}

    witness = None
    # Test 1: TC x TC, psi = (0,0,1,1) -> C = TC x {1, f}
    w = test_theory("TC x TC (psi=psi_2)", (2, 2, 2, 2),
                    lambda es: (2, [(a*b + c*d) % 2 for (a,b,c,d) in es]), (0, 0, 1, 1))
    if w["z2_witness"] or w["v4_witness"] or w["full_split"] is False: witness = w

    # Test 2: Sem x Sem_bar x TC, psi = psi_TC -> C = DS x {1, f}
    w = test_theory("DS x TC (psi=psi_TC)", (2, 2, 2, 2),
                    lambda es: (4, [(a*a - b*b + 2*c*d) % 4 for (a,b,c,d) in es]), (0, 0, 1, 1))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w

    # Test 3: Sem x Sem x TC (c_- = 2, wait: Sem x Sem has psi = s1 s2!)
    # Check: Sem x Sem has |A|=4, s1 s2 is a fermion, C = {1, s1 s2} = SVec (only 2 objs).
    w = test_theory("Sem x Sem (c=2)", (2, 2),
                    lambda es: (4, [(a*a + b*b) % 4 for (a,b) in es]), (1, 1))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w

    # Test 4: SO(8)_1 x TC -> C = 3-fermion x {1, f}!
    w = test_theory("3F x TC (psi=psi_TC)", (2, 2, 2, 2),
                    lambda es: (2, [(a*a + a*b + b*b + c*d) % 2 for (a,b,c,d) in es]), (0, 0, 1, 1))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w

    # Test 5: Z_1(Vec_{Z_4}) x TC -> C = Z_1(Vec_{Z_4}) x {1, f}  (EXACTLY 2410.19126 App. E!)
    # Skip if too big (only 4 generators, 4^2 * 2^2 = 64 -> super fast with B pruning!)
    w = test_theory("Z1(Vec_Z4) x TC", (4, 4, 2, 2),
                    lambda es: (4, [(a*b + 2*c*d) % 4 for (a,b,c,d) in es]), (0, 0, 1, 1))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w

    # Test 6: U(1)_4 x U(1)_{-4} (|A|=16, theta = (a^2 - b^2)/8, psi = (2, 0) or (0, 2)!)
    # Wait: (2, 0) has theta = 4/8 = 1/2 (fermion!). C = {(a,b): a even} -> {1, s1^2} x U(1)_{-4}!
    w = test_theory("U(1)_4 x U(1)_{-4}", (4, 4),
                    lambda es: (8, [(a*a - b*b) % 8 for (a,b) in es]), (2, 0))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w

    # Test 7: U(1)_4 x U(1)_4 (|A|=16, theta = (a^2 + b^2)/8, psi = (2, 0))
    w = test_theory("U(1)_4 x U(1)_4", (4, 4),
                    lambda es: (8, [(a*a + b*b) % 8 for (a,b) in es]), (2, 0))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w

    # Test 8: U(1)_8 x U(1)_{-2} (|A|=16, theta = a^2/16 - b^2/4, psi = (4, 0) boson! No, theta(2,0)=4/16=1/4, (2,1)=0).
    # Test 9: K = diag(2, 2, -2, -2) = Sem^2 x Sem_bar^2 (|A|=16, psi=(1,1,0,0), theta=1/2!)
    w = test_theory("Sem^2 x Sem_bar^2", (2, 2, 2, 2),
                    lambda es: (4, [(a*a + b*b - c*c - d*d) % 4 for (a,b,c,d) in es]), (1, 1, 0, 0))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w

    # Test 10: Sem^4 (c_-=4, |A|=16, psi=(1,1,0,0))!
    w = test_theory("Sem^4 (psi=s1 s2)", (2, 2, 2, 2),
                    lambda es: (4, [(a*a + b*b + c*c + d*d) % 4 for (a,b,c,d) in es]), (1, 1, 0, 0))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w

    # Test 11: Z_1(Vec_{Z_3}) x TC (|A|=36, theta = ab/3 + cd/2, psi=(0,0,1,1))
    w = test_theory("Z1(Vec_Z3) x TC", (3, 3, 2, 2),
                    lambda es: (6, [(2*a*b + 3*c*d) % 6 for (a,b,c,d) in es]), (0, 0, 1, 1))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w

    # Test 12: U(1)_2 x U(1)_2 x U(1)_2 x U(1)_2 -> already Sem^4; try Z_4 x Z_2^2 with K = [[0,4,0],[4,0,0]] no,
    # try U(1)_6 x U(1)_{-6} (theta = (a^2 - b^2)/12, psi = (3,0)? theta = 9/12=3/4).
    # try Z_2^4 with theta = (a^2 + b^2 + c^2 - d^2)/4, psi=(1,1,0,0).
    w = test_theory("Sem^3 x Sem_bar", (2, 2, 2, 2),
                    lambda es: (4, [(a*a + b*b + c*c - d*d) % 4 for (a,b,c,d) in es]), (1, 1, 0, 0))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w

    # Test 13: Z_4^2 with K = [[0, 2], [2, 0]]? No, Z_4 with twisted theta = a^2/8 (U(1)_4) x TC (|A|=16, psi=(2,0,0))!
    w = test_theory("U(1)_4 x TC (psi=s^2)", (4, 2, 2),
                    lambda es: (8, [(a*a + 4*b*c) % 8 for (a,b,c) in es]), (2, 0, 0))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w

    # Test 14: Z_4 x Z_4 with theta = (a^2 + 2ab + 2b^2)/8? Better: U(1)_4 x Z_2^2 with psi = (0,1,1) = psi_TC!
    w = test_theory("U(1)_4 x TC (psi=psi_TC)", (4, 2, 2),
                    lambda es: (8, [(a*a + 4*b*c) % 8 for (a,b,c) in es]), (0, 1, 1))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w

    # Test 15: Sem^2 x TC (|A|=16, psi = psi_TC)!
    w = test_theory("Sem^2 x TC (psi=psi_TC)", (2, 2, 2, 2),
                    lambda es: (4, [(a*a + b*b + 2*c*d) % 4 for (a,b,c,d) in es]), (0, 0, 1, 1))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w

    # Test 17: 3F x 3F (|A|=16, psi = psi_1)!
    w = test_theory("3F x 3F (psi=psi_1)", (2, 2, 2, 2),
                    lambda es: (2, [(a*a + a*b + b*b + c*c + c*d + d*d) % 2 for (a,b,c,d) in es]), (1, 0, 0, 0))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w

    # Test 18: Z1(Vec_Z4) x 3F (|A|=64, psi = psi_3F)
    w = test_theory("Z1(Vec_Z4) x 3F", (4, 4, 2, 2),
                    lambda es: (4, [(a*b + 2*(c*c + c*d + d*d)) % 4 for (a,b,c,d) in es]), (0, 0, 1, 0))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w

    # Test 19: TC^3 (|A|=64, psi = psi_3)!
    w = test_theory("TC^3 (psi=psi_3)", (2, 2, 2, 2, 2, 2),
                    lambda es: (2, [(a*b + c*d + e*f) % 2 for (a,b,c,d,e,f) in es]), (0, 0, 0, 0, 1, 1))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w

    # Test 20: Z1(Vec_Z2) x Z1(Vec_Z4) with psi = psi_1? (Test 5 had Z1(Vec_Z4) x TC with psi_TC.)
    # Test 21: U(1)_4 x U(1)_4 x TC (|A|=64, psi = psi_TC)!
    w = test_theory("U(1)_4^2 x TC (psi=psi_TC)", (4, 4, 2, 2),
                    lambda es: (8, [(a*a + b*b + 4*c*d) % 8 for (a,b,c,d) in es]), (0, 0, 1, 1))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w

    # Test 22: Z_1(Vec_{Z_2^2}) = TC^2 with psi = psi_1 = (1,1,0,0), already isomorphic to Test 1.
    # Test 23: SO(3)_3 / U(1)_6 / Sem^2 x DS -> Sem^4 x TC? No, try 3F x TC^2 (|A|=64, psi=psi_3F)!
    w = test_theory("3F x TC^2 (psi=psi_3F)", (2, 2, 2, 2, 2, 2),
                    lambda es: (2, [(a*a + a*b + b*b + c*d + e*f) % 2 for (a,b,c,d,e,f) in es]), (1, 0, 0, 0, 0, 0))
    if not witness and (w["z2_witness"] or w["v4_witness"] or w["full_split"] is False): witness = w
    if witness is not None:
        wt = witness["z2_witness"] or witness["v4_witness"]
        out = {
            "theory": witness["label"], "nE": witness["nE"], "nC": witness["nC"],
            "autE": witness["autE"], "autC": witness["autC"], "full_split": witness["full_split"],
        }
        if wt is not None:
            g_ord, sub, o2_m, lift_m = wt
            out["witness_group_order"] = g_ord
            out["witness_is_cyclic"] = witness["z2_witness"] is not None
            out["o2_matrix"] = o2_m.tolist()
            # Describe images of generators of A
            elems = witness["elems"]
            r = len(elems[0])
            gen_indices = [elems.index(tuple(1 if j == k else 0 for j in range(r))) for k in range(r)]
            out["lift_gen_images"] = [[list(elems[m[gi]]) for gi in gen_indices] for m in lift_m]
            print(f"  >>> FOUND EXPLICIT [o_2] != 0 WITNESS: {witness['label']}, G order {g_ord} "
                  f"(cyclic={out['witness_is_cyclic']})!")
        return out
    # ------------------------------------------------------------------
    # (A0) Unitary + Anti-unitary Abelian Drinfeld-center scan:
    #      Check full 1 -> Z_2 -> Aut_LR^{+-}(E) -> Aut_LR^{+-}(C) -> 1
    #      on Abelian Drinfeld centers Z_1(Vec_A^w) x TC, Z_1(Vec_Z4) x 3F,
    #      and Z_1(^{sVec}Vec_{Z_4}^{p=1,3}).
    # ------------------------------------------------------------------
    print("  Checking unitary + anti-unitary Aut_LR^{+-} split on 11 Abelian Drinfeld centers...")
    def check_dc_pm_split(label, orders, D, th_int, psi):
        es = list(itertools.product(*[range(o) for o in orders]))
        ix = {e: i for i, e in enumerate(es)}
        rr = len(orders)
        th_a = np.array([t % D for t in th_int], dtype=np.int64)
        add_a = np.zeros((len(es), len(es)), dtype=np.int64)
        for ii, aa in enumerate(es):
            for jj, bb in enumerate(es):
                add_a[ii, jj] = ix[tuple((aa[kk] + bb[kk]) % orders[kk] for kk in range(rr))]
        B_a = np.zeros((len(es), len(es)), dtype=np.int64)
        for ii in range(len(es)):
            for jj in range(len(es)):
                B_a[ii, jj] = (th_a[add_a[ii, jj]] - th_a[ii] - th_a[jj]) % D
        assert not any(ii != 0 and np.all(B_a[ii] == 0) for ii in range(len(es)))
        pi = ix[psi]
        assert add_a[pi, pi] == 0 and (2 * th_a[pi]) % D == 0 and th_a[pi] != 0
        Ci = [ii for ii in range(len(es)) if B_a[ii, pi] == 0]
        gs = [tuple(1 if jj == kk else 0 for jj in range(rr)) for kk in range(rr)]
        def find_m(sgn):
            cands = []
            for kk, gk in enumerate(gs):
                tk = (sgn * th_a[ix[gk]]) % D
                cands.append([ii for ii, vv in enumerate(es)
                              if all((orders[kk] * vv[jj]) % orders[jj] == 0 for jj in range(rr)) and th_a[ii] == tk])
            res_m = []; ch = [0] * rr
            def rec_m(kk):
                if kk == rr:
                    cur = 0
                    for jj in range(rr):
                        for _ in range(psi[jj]): cur = add_a[cur, ch[jj]]
                    if cur != pi: return
                    im = [0] * len(es)
                    for ii, ee in enumerate(es):
                        cur = 0
                        for jj in range(rr):
                            for _ in range(ee[jj]): cur = add_a[cur, ch[jj]]
                        im[ii] = cur
                    if len(set(im)) != len(es): return
                    res_m.append((sgn, tuple(im))); return
                gki = ix[gs[kk]]
                for vv in cands[kk]:
                    if all(B_a[ch[jj], vv] == (sgn * B_a[ix[gs[jj]], gki]) % D for jj in range(kk)):
                        ch[kk] = vv; rec_m(kk + 1)
            rec_m(0)
            return res_m
        amaps = find_m(+1) + find_m(-1)
        byr = {}
        for mm in amaps:
            byr.setdefault((mm[0], tuple(mm[1][c] for c in Ci)), []).append(mm)
        assert set(len(v) for v in byr.values()) == {2}
        rlist = sorted(byr.keys())
        id_r = (+1, tuple(Ci)); id_mm = (+1, tuple(range(len(es))))
        rmap = {rk: ii for ii, rk in enumerate(rlist)}
        ns = len(rlist)
        lift0 = [id_mm if rk == id_r else byr[rk][0] for rk in rlist]
        o2m = np.zeros((ns, ns), dtype=np.int64); muls = np.zeros((ns, ns), dtype=np.int64)
        for ii in range(ns):
            for jj in range(ns):
                pr = (lift0[ii][0] * lift0[jj][0], tuple(lift0[ii][1][lift0[jj][1][x]] for x in range(len(es))))
                kk = rmap[(pr[0], tuple(pr[1][c] for c in Ci))]
                muls[ii, jj] = kk; o2m[ii, jj] = 0 if pr == lift0[kk] else 1
        D1m = np.zeros((ns * ns, ns), dtype=np.int64)
        for ii in range(ns):
            for jj in range(ns):
                rw = ii * ns + jj
                D1m[rw, jj] ^= 1; D1m[rw, muls[ii, jj]] ^= 1; D1m[rw, ii] ^= 1
        spl = (gf2_rank_int(np.hstack([D1m, o2m.reshape(-1, 1)])) == gf2_rank_int(D1m))
        assert spl
        return {"theory": label, "psi": list(psi), "autC_pm_order": ns, "full_pm_split": True}

    dc_pm_results = []
    for lbl, ords, D_, fn_, psi_ in [
        ("TC x TC", (2,2,2,2), 2, lambda es: [(a*b+c*d)%2 for a,b,c,d in es], (0,0,1,1)),
        ("DS x TC", (2,2,2,2), 4, lambda es: [(a*a-b*b+2*c*d)%4 for a,b,c,d in es], (0,0,1,1)),
        ("Z1(Vec_Z4) x TC", (4,4,2,2), 4, lambda es: [(a*b+2*c*d)%4 for a,b,c,d in es], (0,0,1,1)),
        ("Z1(Vec_Z4^w1) x TC", (4,4,2,2), 8, lambda es: [(2*a*b+a*a+4*c*d)%8 for a,b,c,d in es], (0,0,1,1)),
        ("Z1(Vec_Z4^w2) x TC", (4,4,2,2), 8, lambda es: [(2*a*b+2*a*a+4*c*d)%8 for a,b,c,d in es], (0,0,1,1)),
        ("Z1(Vec_Z3) x TC", (3,3,2,2), 6, lambda es: [(2*a*b+3*c*d)%6 for a,b,c,d in es], (0,0,1,1)),
        ("Z1(Vec_Z4) x 3F", (4,4,2,2), 4, lambda es: [(a*b+2*(c*c+c*d+d*d))%4 for a,b,c,d in es], (0,0,1,0)),
        ("Z1(Vec_Z4^p1) psi=(2,0)", (4,4), 8, lambda es: [(2*a*b+a*a)%8 for a,b in es], (2,0)),
        ("Z1(Vec_Z4^p1) psi=(2,2)", (4,4), 8, lambda es: [(2*a*b+a*a)%8 for a,b in es], (2,2)),
        ("Z1(Vec_Z4^p3) psi=(2,0)", (4,4), 8, lambda es: [(2*a*b+3*a*a)%8 for a,b in es], (2,0)),
        ("Z1(Vec_Z4^p3) psi=(2,2)", (4,4), 8, lambda es: [(2*a*b+3*a*a)%8 for a,b in es], (2,2)),
    ]:
        es_l = list(itertools.product(*[range(o) for o in ords]))
        dc_pm_results.append(check_dc_pm_split(lbl, ords, D_, fn_(es_l), psi_))
    print(f"  All {len(dc_pm_results)}/{len(dc_pm_results)} tested Abelian Drinfeld centers split for full unitary+anti-unitary Aut_LR^{{+-}}(C).")

    # ------------------------------------------------------------------
    # (A) Corrected anti-unitary [o_2] != 0 witness (Bulmash & Barkeshli,
    #     PRB 105, 155126 (2022), arXiv:2109.10922, Sec. I & Sec. VI.A Eqs. (94)-(97)):
    #     C = U(1)_2 x {1, psi} (semion-fermion), E = U(1)_2 x U(1)_{-4} (c_-(E) = 0),
    #     G_b = Z_2^T, G_f = Z_4^{T,f} with T^2 = (-1)^F (NONTRIVIAL omega_2(T,T) = 1!).
    #     NOTE: Because omega_2 is nontrivial (forced by {}^T s = s*psi), this witness
    #     falls outside the trivial-omega_2 scope of Zhou & Gu Sec. III.G!
    # ------------------------------------------------------------------
    print("  Checking corrected semion-fermion witness (G_b = Z_2^T, G_f = Z_4^{T,f}, T^2 = (-1)^F, omega_2 != 0)...")
    elems_sf = [(a, b) for a in range(2) for b in range(4)]
    add_sf = lambda x, y: ((x[0] + y[0]) % 2, (x[1] + y[1]) % 4)
    th_sf = lambda e: (2 * e[0] * e[0] - e[1] * e[1]) % 8
    B_sf = lambda x, y: (th_sf(add_sf(x, y)) - th_sf(x) - th_sf(y)) % 8
    assert all(e == (0, 0) or any(B_sf(e, f) != 0 for f in elems_sf) for e in elems_sf)
    psi_sf = (0, 2)
    assert add_sf(psi_sf, psi_sf) == (0, 0) and th_sf(psi_sf) == 4
    C_sf = [e for e in elems_sf if B_sf(e, psi_sf) == 0]
    assert C_sf == [(0, 0), (0, 2), (1, 0), (1, 2)]
    # Check unique boson in E is (0,0) (so C is not a Drinfeld center Z_1(S_1), though c_-(E) = 0)
    E_bosons = [e for e in elems_sf if th_sf(e) == 0]
    assert E_bosons == [(0, 0)]

    # Verify exact locality-respecting U_T on C = {(a, p) in Z_2 x Z_2} and prove T^2 = (-1)^F is FORCED on Z_2^T!
    objs_sf = [(0, 0), (1, 0), (0, 1), (1, 1)]  # 1, s, psi, s*psi
    F_sf = lambda x, y, z: -1.0 if (x[0] & y[0] & z[0]) else 1.0
    R_sf = lambda x, y: (1j ** (x[0] & y[0])) * ((-1.0) ** (x[1] & y[1]))
    add_c = lambda x, y: (x[0] ^ y[0], x[1] ^ y[1])
    actT_c = lambda x: (x[0], x[1] ^ x[0])
    UT_c = lambda x, y: (-1.0) ** (x[0] * y[1])
    assert UT_c((0, 1), (0, 1)) == 1.0
    for x in objs_sf:
        for y in objs_sf:
            assert abs(np.conj(R_sf(x, y)) - UT_c(actT_c(y), actT_c(x)) * R_sf(actT_c(x), actT_c(y)) / UT_c(actT_c(x), actT_c(y))) < 1e-12
            for z in objs_sf:
                lhs_f = np.conj(F_sf(x, y, z))
                rhs_f = (UT_c(actT_c(x), actT_c(y)) * UT_c(actT_c(add_c(x, y)), actT_c(z))
                         * F_sf(actT_c(x), actT_c(y), actT_c(z))
                         / (UT_c(actT_c(y), actT_c(z)) * UT_c(actT_c(x), actT_c(add_c(y, z)))))
                assert abs(lhs_f - rhs_f) < 1e-12
    # kappa_{T, T}(s, s*psi; psi) = UT(s, s*psi)^{-1} * UT(s*psi, s) = -1, while eta_s(T,T)*eta_{s*psi}(T,T) = |eta_s|^2 = +1
    kap_s_sp = (1.0 / UT_c((1, 0), (1, 1))) * UT_c((1, 1), (1, 0))
    assert kap_s_sp == -1.0  # forces eta_psi(T, T) = -1 => omega_2(T, T) = 1 (T^2 = (-1)^F)!

    # Enumerate ALL anti-unitary lifts of T to E = U(1)_2 x U(1)_{-4}
    s_cands = [e for e in elems_sf if add_sf(e, e) == (0, 0) and th_sf(e) == (-th_sf((1, 0))) % 8]
    v_cands = [e for e in elems_sf if th_sf(e) == (-th_sf((0, 1))) % 8]
    assert s_cands == [(1, 2)] and v_cands == [(1, 1), (1, 3)]
    lifts_sf = []
    for s_im in s_cands:
        for v_im in v_cands:
            if B_sf(s_im, v_im) != (-B_sf((1, 0), (0, 1))) % 8:
                continue
            mp = {e: add_sf((s_im[0] * e[0], s_im[1] * e[0]), (v_im[0] * e[1], v_im[1] * e[1])) for e in elems_sf}
            assert mp[psi_sf] == psi_sf
            assert all(mp[mp[c]] == c for c in C_sf)
            alpha_sf = {e: (add_sf(e, psi_sf) if B_sf(e, psi_sf) != 0 else e) for e in elems_sf}
            assert all(mp[mp[e]] == alpha_sf[e] for e in elems_sf)
            assert alpha_sf[(0, 1)] == (0, 3) != (0, 1)
            lifts_sf.append({"T_s": list(s_im), "T_v": list(v_im), "T2_equals_alpha_psi": True, "T2_on_v": list(mp[mp[(0, 1)]])})
    assert len(lifts_sf) == 2
    print(f"  >>> Z_2^T witness verified (CORRECTED to G_f = Z_4^{{T,f}}, T^2 = (-1)^F, omega_2(T,T) = 1 forced): "
          f"both lifts ({len(lifts_sf)}/2) obey T^2 = alpha_psi != id => [o_2] = 1 != 0 in H^2(Z_2^T, Z_2).")

    # ------------------------------------------------------------------
    # (B) Explicit TRIVIAL-omega_2 [o_2] != 0 witness:
    #     C = U(1)_2 x {1, psi}, E = U(1)_2 x U(1)_{-4} (c_-(E) = 0),
    #     G_b = Q_8 (order 8), G_f = Z_2^f x Q_8 (TRIVIAL omega_2 = 0!),
    #     anti-unitary grading s_1: Q_8 -> Z_2 sending i, -i, k, -k -> 1 and 1, -1, j, -j -> 0!
    # ------------------------------------------------------------------
    print("  Checking explicit TRIVIAL-omega_2 [o_2] != 0 witness: C = U(1)_2 x {1,psi}, G_b = Q_8, G_f = Z_2^f x Q_8 (omega_2 = 0)...")
    mul_q8 = make_group_mul("Q8")
    inv_q8 = np.array([0, 1, 3, 2, 5, 4, 7, 6], dtype=np.int64)
    ng_q8 = 8
    for g in range(ng_q8):
        assert mul_q8[g, inv_q8[g]] == 0 and mul_q8[inv_q8[g], g] == 0
    s1_q8 = np.array([1 if (x // 2) in (1, 3) else 0 for x in range(ng_q8)], dtype=np.int64)
    for g in range(ng_q8):
        for h in range(ng_q8):
            assert s1_q8[mul_q8[g, h]] == (s1_q8[g] ^ s1_q8[h])

    # 1. Verify [s_1^2] != 0 in H^2(Q_8, Z_2)
    D1_q8 = np.zeros((ng_q8 * ng_q8, ng_q8), dtype=np.int64)
    for g in range(ng_q8):
        for h in range(ng_q8):
            r = g * ng_q8 + h
            D1_q8[r, h] ^= 1; D1_q8[r, mul_q8[g, h]] ^= 1; D1_q8[r, g] ^= 1
    r1_q8 = gf2_rank_int(D1_q8)
    s1_sq_q8 = np.array([(s1_q8[g] * s1_q8[h]) & 1 for g in range(ng_q8) for h in range(ng_q8)], dtype=np.int64)
    r1_q8_aug = gf2_rank_int(np.hstack([D1_q8, s1_sq_q8[:, None]]))
    assert r1_q8_aug == r1_q8 + 1

    # 2. Solve dt = s_1^3 (mod 2) with normalized t(0, h) = t(g, 0) = 0 (possible since H^3(Q_8, Z_2) = 0!)
    D2_q8 = np.zeros((ng_q8 ** 3, ng_q8 ** 2), dtype=np.int64)
    s1_cu_q8 = np.zeros(ng_q8 ** 3, dtype=np.int64)
    for g in range(ng_q8):
        for h in range(ng_q8):
            for k in range(ng_q8):
                r = (g * ng_q8 + h) * ng_q8 + k
                D2_q8[r, h * ng_q8 + k] ^= 1; D2_q8[r, mul_q8[g, h] * ng_q8 + k] ^= 1
                D2_q8[r, g * ng_q8 + mul_q8[h, k]] ^= 1; D2_q8[r, g * ng_q8 + h] ^= 1
                s1_cu_q8[r] = (s1_q8[g] * s1_q8[h] * s1_q8[k]) & 1
    piv_t = {}
    for r in range(ng_q8 ** 3):
        mask = 0
        for c in np.flatnonzero(D2_q8[r]):
            if (c // ng_q8) != 0 and (c % ng_q8) != 0:
                mask |= 1 << int(c)
        rhs_b = int(s1_cu_q8[r])
        while mask:
            lsb = mask & -mask
            if lsb in piv_t:
                pm, pr = piv_t[lsb]; mask ^= pm; rhs_b ^= pr
            else:
                piv_t[lsb] = (mask, rhs_b); break
        else:
            assert rhs_b == 0
    t_vec = np.zeros(ng_q8 ** 2, dtype=np.int64)
    for lsb in sorted(piv_t.keys(), reverse=True):
        pm, pr = piv_t[lsb]; c = lsb.bit_length() - 1; val = pr; rest = pm ^ lsb
        while rest:
            b = rest & -rest; val ^= int(t_vec[b.bit_length() - 1]); rest ^= b
        t_vec[c] = val
    assert np.array_equal((D2_q8 @ t_vec) & 1, s1_cu_q8)
    t_q8 = t_vec.reshape(ng_q8, ng_q8)

    # 3. Verify ALL fermionic symmetry fractionalization equations on C with eta_psi == +1 (omega_2 = 0)!
    act_q8 = lambda g, x: (x[0], x[1] ^ (x[0] & int(s1_q8[g])))
    Ug_q8 = lambda g, x, y: ((-1.0) ** (x[0] * y[1])) if s1_q8[g] else 1.0
    eta_q8 = lambda a, g, h: 1.0 if a[0] == 0 else (1j ** int(s1_q8[g] * s1_q8[h])) * ((-1.0) ** int(t_q8[g, h]))
    for g in range(ng_q8):
        assert Ug_q8(g, (0, 1), (0, 1)) == 1.0
        for x in objs_sf:
            for y in objs_sf:
                r_lhs = np.conj(R_sf(x, y)) if s1_q8[g] else R_sf(x, y)
                r_rhs = Ug_q8(g, act_q8(g, y), act_q8(g, x)) * R_sf(act_q8(g, x), act_q8(g, y)) / Ug_q8(g, act_q8(g, x), act_q8(g, y))
                assert abs(r_lhs - r_rhs) < 1e-12
                for z in objs_sf:
                    f_lhs = np.conj(F_sf(x, y, z)) if s1_q8[g] else F_sf(x, y, z)
                    f_rhs = (Ug_q8(g, act_q8(g, x), act_q8(g, y)) * Ug_q8(g, act_q8(g, add_c(x, y)), act_q8(g, z))
                             * F_sf(act_q8(g, x), act_q8(g, y), act_q8(g, z))
                             / (Ug_q8(g, act_q8(g, y), act_q8(g, z)) * Ug_q8(g, act_q8(g, x), act_q8(g, add_c(y, z)))))
                    assert abs(f_lhs - f_rhs) < 1e-12
    for g in range(ng_q8):
        gi = int(inv_q8[g])
        for h in range(ng_q8):
            assert eta_q8((0, 1), g, h) == 1.0  # TRIVIAL omega_2 = 0!
            gh = int(mul_q8[g, h])
            for x in objs_sf:
                for y in objs_sf:
                    z = add_c(x, y)
                    lhs_ue = eta_q8(z, g, h) / (eta_q8(x, g, h) * eta_q8(y, g, h)) * Ug_q8(gh, x, y)
                    uh = Ug_q8(h, act_q8(gi, x), act_q8(gi, y))
                    if s1_q8[g]: uh = np.conj(uh)
                    assert abs(lhs_ue - uh * Ug_q8(g, x, y)) < 1e-12
            for k in range(ng_q8):
                for a in objs_sf:
                    t1 = eta_q8(act_q8(gi, a), h, k)
                    if s1_q8[g]: t1 = np.conj(t1)
                    assert abs(t1 * eta_q8(a, g, int(mul_q8[h, k])) - eta_q8(a, g, h) * eta_q8(a, gh, k)) < 1e-12

    # 4. Exhaustively verify ALL 2^8 = 256 lifts Q_8 -> Aut_LR^{+-}(E) = Z_4 fail to be homomorphisms!
    q8_hom_cnt = 0
    for mask in range(1 << ng_q8):
        mp = [((1 if s1_q8[g] else 0) + 2 * ((mask >> g) & 1)) % 4 for g in range(ng_q8)]
        if all((mp[g] + mp[h]) % 4 == mp[mul_q8[g, h]] for g in range(ng_q8) for h in range(ng_q8)):
            q8_hom_cnt += 1
    assert q8_hom_cnt == 0

    # 5. Verify matching 3+1D (Z_2^f x Q_8)-fSPT data n_2 = s_1^2, n_3 = s_1 cup t (omega_2 = 0)!
    n2_q8 = (s1_q8[:, None] * s1_q8[None, :]) & 1
    n3_q8 = (s1_q8[:, None, None] * t_q8[None, :, :]) & 1
    q8_dn2_bad = 0; q8_c1_bad = 0; q8_dn3_bad = 0
    for g in range(ng_q8):
        for h in range(ng_q8):
            for k in range(ng_q8):
                if (n2_q8[h, k] ^ n2_q8[mul_q8[g, h], k] ^ n2_q8[g, mul_q8[h, k]] ^ n2_q8[g, h]) != 0:
                    q8_dn2_bad += 1
                if ((n2_q8[mul_q8[g, h], k] * n2_q8[g, h]) ^ (n2_q8[g, mul_q8[h, k]] * n2_q8[h, k])) != 0:
                    q8_c1_bad += 1
                for l in range(ng_q8):
                    dn3_v = (n3_q8[h, k, l] ^ n3_q8[mul_q8[g, h], k, l] ^ n3_q8[g, mul_q8[h, k], l]
                             ^ n3_q8[g, h, mul_q8[k, l]] ^ n3_q8[g, h, k]) & 1
                    if dn3_v != ((n2_q8[g, h] * n2_q8[k, l]) & 1):
                        q8_dn3_bad += 1
    assert q8_dn2_bad == 0 and q8_c1_bad == 0 and q8_dn3_bad == 0

    # 6. Exhaustive O_5[n_2, n_3] twisted 5-cocycle check + exact Cartan-Eilenberg chain-map
    #    certificate proving [O_5] = 0 in H^5(Q_8, U(1)_T) = Z_2!
    g0_q, g1_q, g2_q, g3_q, g4_q = np.meshgrid(*([np.arange(ng_q8)] * 5), indexing="ij")
    v0_q = np.zeros_like(g0_q); v1_q = g0_q; v2_q = mul_q8[v1_q, g1_q]
    v3_q = mul_q8[v2_q, g2_q]; v4_q = mul_q8[v3_q, g3_q]; v5_q = mul_q8[v4_q, g4_q]
    s1h_q = lambda a, b: s1_q8[mul_q8[inv_q8[a], b]]
    n2h_q = lambda a, b, c: n2_q8[mul_q8[inv_q8[a], b], mul_q8[inv_q8[b], c]]
    n3h_q = lambda a, b, c, d: n3_q8[mul_q8[inv_q8[a], b], mul_q8[inv_q8[b], c], mul_q8[inv_q8[c], d]]
    dn3h_q = lambda a, b, c, d, e: (n2h_q(a, b, c) * n2h_q(c, d, e)) & 1
    beta4_q8_nz = int(np.count_nonzero(
        (s1h_q(v0_q, v1_q) * n2h_q(v1_q, v3_q, v4_q) * n2h_q(v1_q, v2_q, v3_q)) & 1
    ))
    assert beta4_q8_nz == 0
    cup1_33_q = (n3h_q(v0_q,v3_q,v4_q,v5_q)*n3h_q(v0_q,v1_q,v2_q,v3_q)
                 ^ n3h_q(v0_q,v1_q,v4_q,v5_q)*n3h_q(v1_q,v2_q,v3_q,v4_q)
                 ^ n3h_q(v0_q,v1_q,v2_q,v5_q)*n3h_q(v2_q,v3_q,v4_q,v5_q)) & 1
    cup2_34_q = np.zeros_like(g0_q)
    vs_q = [v0_q, v1_q, v2_q, v3_q, v4_q, v5_q]
    for p0 in range(6):
        for p1 in range(p0, 6):
            for p2 in range(p1, 6):
                if (p0 + 1) + (p2 - p1 + 1) == 4:
                    fv = [vs_q[m] for m in list(range(0, p0 + 1)) + list(range(p1, p2 + 1))]
                    gv = [vs_q[m] for m in list(range(p0, p1 + 1)) + list(range(p2, 6))]
                    if len(fv) == 4 and len(gv) == 5:
                        cup2_34_q ^= (n3h_q(*fv) * dn3h_q(*gv))
    cup2_34_q &= 1
    sign1_q = (cup1_33_q ^ cup2_34_q ^ (dn3h_q(v0_q,v2_q,v3_q,v4_q,v5_q) * dn3h_q(v0_q,v1_q,v2_q,v3_q,v5_q))) & 1
    ip_q = (dn3h_q(v0_q,v1_q,v2_q,v4_q,v5_q) * dn3h_q(v0_q,v1_q,v2_q,v3_q,v4_q)) & 1
    im_q = ((dn3h_q(v1_q,v2_q,v3_q,v4_q,v5_q) ^ dn3h_q(v0_q,v2_q,v3_q,v4_q,v5_q)
             ^ dn3h_q(v0_q,v1_q,v3_q,v4_q,v5_q)) * dn3h_q(v0_q,v1_q,v2_q,v3_q,v5_q)) & 1
    O5_q8_mod4 = (2 * sign1_q + ip_q - im_q) & 3
    assert np.all((O5_q8_mod4 == 0) | (O5_q8_mod4 == 2))
    O5_q8_bit = (O5_q8_mod4 >> 1) & 1
    O5_q8_ones = int(np.count_nonzero(O5_q8_bit))
    # Exhaustive twisted 5-cocycle check d_T O_5 == 1 on ALL 8^6 = 262,144 6-tuples
    q8_dO5_bad = 0
    for a_q in range(ng_q8):
        a_arr = np.full_like(g0_q, a_q)
        lhs_o5 = (O5_q8_bit[g0_q, g1_q, g2_q, g3_q, g4_q]
                  ^ O5_q8_bit[mul_q8[a_arr, g0_q], g1_q, g2_q, g3_q, g4_q]
                  ^ O5_q8_bit[a_arr, mul_q8[g0_q, g1_q], g2_q, g3_q, g4_q]
                  ^ O5_q8_bit[a_arr, g0_q, mul_q8[g1_q, g2_q], g3_q, g4_q]
                  ^ O5_q8_bit[a_arr, g0_q, g1_q, mul_q8[g2_q, g3_q], g4_q]
                  ^ O5_q8_bit[a_arr, g0_q, g1_q, g2_q, mul_q8[g3_q, g4_q]]
                  ^ O5_q8_bit[a_arr, g0_q, g1_q, g2_q, g3_q]) & 1
        q8_dO5_bad += int(np.count_nonzero(lhs_o5))
    assert q8_dO5_bad == 0
    # Restriction to <j> = {0, 1, 4, 5} vanishes identically
    sub_j = [0, 1, 4, 5]
    q8_O5_on_j_nz = int(np.count_nonzero(O5_q8_bit[np.ix_(sub_j, sub_j, sub_j, sub_j, sub_j)]))
    assert q8_O5_on_j_nz == 0
    # Exact Cartan-Eilenberg 4-periodic resolution P_* of Z over Z[Q_8] & chain map Phi_5: P_5 -> B_5:
    #   d1: a1->(i-1)e0, a2->(j-1)e0; d2: b1->(1+i)a1-(1+j)a2, b2->(1+k)a1+(i-1)a2;
    #   d3: c->(i-1)b1+(1-k)b2; d4: e4->(sum_{g in Q_8} g) c.
    #   In Hom_{Z[Q_8]}(P_*, U(1)_T): delta_5^T(z) = (-2z, 0) (hits U(1)x{0}),
    #   delta_6^T(u1, u2) = (-2u2, -2u2), so H^5(Q_8, U(1)_T) = Z_2 is detected solely by u2 = O_5(Phi_5(a_2^{(5)}))!
    sgn_T_q8 = np.array([(-1) ** int(s1_q8[g]) for g in range(ng_q8)], dtype=np.int64)
    def add_ch(c1, c2, scale=1):
        for ky, vl in c2.items():
            nv = c1.get(ky, 0) + scale * vl
            if nv == 0: c1.pop(ky, None)
            else: c1[ky] = nv
    def lmul_ch(g_, ch):
        out_c = {}
        for (h_, tp), vl in ch.items():
            add_ch(out_c, {(int(mul_q8[g_, h_]), tp): vl})
        return out_c
    def bar_del_q(ch):
        out_c = {}
        for (h_, tp), vl in ch.items():
            klen = len(tp)
            if klen == 0: continue
            add_ch(out_c, {(int(mul_q8[h_, tp[0]]), tp[1:]): vl})
            for ii in range(klen - 1):
                pp = int(mul_q8[tp[ii], tp[ii + 1]])
                if pp != 0:
                    add_ch(out_c, {(h_, tp[:ii] + (pp,) + tp[ii + 2:]): ((-1) ** (ii + 1)) * vl})
            add_ch(out_c, {(h_, tp[:-1]): ((-1) ** klen) * vl})
        return out_c
    def bar_s_q(ch):
        out_c = {}
        for (h_, tp), vl in ch.items():
            if h_ != 0:
                add_ch(out_c, {(0, (h_,) + tp): vl})
        return out_c
    def apply_alg_q(alg_list, bchs):
        out_c = {}
        for tms, bch in zip(alg_list, bchs):
            for cf, gg in tms:
                add_ch(out_c, lmul_ch(gg, bch), scale=cf)
        return out_c
    ce_ds = [
        [[[(1, 2), (-1, 0)]], [[(1, 4), (-1, 0)]]],
        [[[(1, 0), (1, 2)], [(-1, 0), (-1, 4)]], [[(1, 0), (1, 6)], [(1, 2), (-1, 0)]]],
        [[[(1, 2), (-1, 0)], [(1, 0), (-1, 6)]]],
        [[[(1, g) for g in range(ng_q8)]]],
    ]
    # Verify induced Hom_{Z[Q_8]}(P_*, U(1)_T) coboundary matrices delta_5^T = [[-2],[0]], delta_6^T = [[0,-2],[0,-2]]
    d5_T = [[sum(cf * int(sgn_T_q8[gg]) for cf, gg in row[0])] for row in ce_ds[0]]
    d6_T = [[sum(cf * int(sgn_T_q8[gg]) for cf, gg in row[jj]) for jj in range(2)] for row in ce_ds[1]]
    assert d5_T == [[-2], [0]] and d6_T == [[0, -2], [0, -2]]
    Phi_q = [[{(0, ()): 1}]]
    for deg in range(1, 6):
        cur_p = []
        for gtms in ce_ds[(deg - 1) % 4]:
            img_c = apply_alg_q(gtms, Phi_q[-1])
            assert bar_del_q(img_c) == {}
            lift_c = bar_s_q(img_c)
            assert bar_del_q(lift_c) == img_c
            cur_p.append(lift_c)
        Phi_q.append(cur_p)
    o5_phi5_a1 = sum(int(sgn_T_q8[h_]) * cf * int(O5_q8_bit[tp]) for (h_, tp), cf in Phi_q[5][0].items())
    o5_phi5_a2 = sum(int(sgn_T_q8[h_]) * cf * int(O5_q8_bit[tp]) for (h_, tp), cf in Phi_q[5][1].items())
    assert (o5_phi5_a2 % 2) == 0  # [O_5] = 0 in H^5(Q_8, U(1)_T) = Z_2!

    # 6b. Explicit normalized Z_4-valued 4-cochain nu_4: Q_8^4 -> {+1, i, -1, -i} solving
    #     d_T(nu_4) == O_5[n_2, n_3] exhaustively on ALL 8^5 = 32,768 tuples!
    #     Writing nu_4 = x + 2y (mod 4) with x, y in {0, 1} normalized (0 whenever any arg is 0):
    #     - First check no Z_2-valued (x = 0) solution exists (d_4 y == O_5_bit over GF(2) is infeasible,
    #       matching delta_5^T(z) = (-2z, 0) requiring z = 1/4 in U(1)).
    #     - Find the unique nontrivial generator x in H^4(Q_8, Z_2) (detected by x(Phi_4(e_4)) == 1 mod 2),
    #       compute its twisted Bockstein beta^T(x) = (d_T(x) / 2) mod 2, and solve D_4 y = O_5_bit ^ beta^T(x).
    n_norm4 = 7 ** 4
    def norm4_idx(a_, b_, c_, d_):
        return (((a_ - 1) * 7 + (b_ - 1)) * 7 + (c_ - 1)) * 7 + (d_ - 1)
    piv_d4 = {}
    q8_z2_solvable = True
    for g_ in range(1, ng_q8):
        for h_ in range(1, ng_q8):
            for k_ in range(1, ng_q8):
                for l_ in range(1, ng_q8):
                    for m_ in range(1, ng_q8):
                        w_ = 0
                        for t4 in (
                            (h_, k_, l_, m_),
                            (int(mul_q8[g_, h_]), k_, l_, m_),
                            (g_, int(mul_q8[h_, k_]), l_, m_),
                            (g_, h_, int(mul_q8[k_, l_]), m_),
                            (g_, h_, k_, int(mul_q8[l_, m_])),
                            (g_, h_, k_, l_),
                        ):
                            if t4[0] and t4[1] and t4[2] and t4[3]:
                                w_ ^= (1 << norm4_idx(*t4))
                        rhs_ = int(O5_q8_bit[g_, h_, k_, l_, m_])
                        while w_:
                            lsb_ = w_ & -w_
                            if lsb_ in piv_d4:
                                pw_, pr_ = piv_d4[lsb_]; w_ ^= pw_; rhs_ ^= pr_
                            else:
                                piv_d4[lsb_] = (w_, rhs_); break
                        else:
                            if rhs_ != 0:
                                q8_z2_solvable = False
    assert not q8_z2_solvable
    piv_cols_d4 = {lsb_.bit_length() - 1 for lsb_ in piv_d4}
    free_cols_d4 = [c_ for c_ in range(n_norm4) if c_ not in piv_cols_d4]
    piv_sorted_d4 = sorted(piv_d4.keys(), reverse=True)
    # Find kernel vector x of D_4 with x(Phi_4(e_4)) == 1 mod 2
    phi4_terms = [(norm4_idx(*tp_), cf_ & 1) for (_, tp_), cf_ in Phi_q[4][0].items()
                  if all(tp_) and (cf_ & 1)]
    x_q8 = None
    for fc_ in free_cols_d4:
        xv_ = np.zeros(n_norm4, dtype=np.int64)
        xv_[fc_] = 1
        for lsb_ in piv_sorted_d4:
            pw_, _ = piv_d4[lsb_]; c_ = lsb_.bit_length() - 1; val_ = 0; rest_ = pw_ ^ lsb_
            while rest_:
                bb_ = rest_ & -rest_; val_ ^= int(xv_[bb_.bit_length() - 1]); rest_ ^= bb_
            xv_[c_] = val_
        pair_phi4 = sum(int(xv_[idx_]) for idx_, _ in phi4_terms) & 1
        if pair_phi4 == 1:
            x_q8 = xv_; break
    assert x_q8 is not None
    x_q8_tab = np.zeros((ng_q8, ng_q8, ng_q8, ng_q8), dtype=np.int64)
    for g_ in range(1, ng_q8):
        for h_ in range(1, ng_q8):
            for k_ in range(1, ng_q8):
                for l_ in range(1, ng_q8):
                    x_q8_tab[g_, h_, k_, l_] = x_q8[norm4_idx(g_, h_, k_, l_)]
    # Compute twisted Bockstein beta^T(x) = (d_T(x) / 2) mod 2 on ALL 8^5 tuples
    dT_x_q8 = (sgn_T_q8[g0_q] * x_q8_tab[g1_q, g2_q, g3_q, g4_q]
               - x_q8_tab[mul_q8[g0_q, g1_q], g2_q, g3_q, g4_q]
               + x_q8_tab[g0_q, mul_q8[g1_q, g2_q], g3_q, g4_q]
               - x_q8_tab[g0_q, g1_q, mul_q8[g2_q, g3_q], g4_q]
               + x_q8_tab[g0_q, g1_q, g2_q, mul_q8[g3_q, g4_q]]
               - x_q8_tab[g0_q, g1_q, g2_q, g3_q])
    assert np.all((dT_x_q8 & 1) == 0)
    betaT_x_q8 = ((dT_x_q8 >> 1) & 1)
    # Solve D_4 y == O_5_bit ^ beta^T(x) over GF(2)
    rhs_y_q8 = O5_q8_bit ^ betaT_x_q8
    piv_y = {}
    for g_ in range(1, ng_q8):
        for h_ in range(1, ng_q8):
            for k_ in range(1, ng_q8):
                for l_ in range(1, ng_q8):
                    for m_ in range(1, ng_q8):
                        w_ = 0
                        for t4 in (
                            (h_, k_, l_, m_),
                            (int(mul_q8[g_, h_]), k_, l_, m_),
                            (g_, int(mul_q8[h_, k_]), l_, m_),
                            (g_, h_, int(mul_q8[k_, l_]), m_),
                            (g_, h_, k_, int(mul_q8[l_, m_])),
                            (g_, h_, k_, l_),
                        ):
                            if t4[0] and t4[1] and t4[2] and t4[3]:
                                w_ ^= (1 << norm4_idx(*t4))
                        rhs_ = int(rhs_y_q8[g_, h_, k_, l_, m_])
                        while w_:
                            lsb_ = w_ & -w_
                            if lsb_ in piv_y:
                                pw_, pr_ = piv_y[lsb_]; w_ ^= pw_; rhs_ ^= pr_
                            else:
                                piv_y[lsb_] = (w_, rhs_); break
                        else:
                            assert rhs_ == 0
    y_q8 = np.zeros(n_norm4, dtype=np.int64)
    for lsb_ in sorted(piv_y.keys(), reverse=True):
        pw_, pr_ = piv_y[lsb_]; c_ = lsb_.bit_length() - 1; val_ = pr_; rest_ = pw_ ^ lsb_
        while rest_:
            bb_ = rest_ & -rest_; val_ ^= int(y_q8[bb_.bit_length() - 1]); rest_ ^= bb_
        y_q8[c_] = val_
    nu4_q8 = np.zeros((ng_q8, ng_q8, ng_q8, ng_q8), dtype=np.int64)
    for g_ in range(1, ng_q8):
        for h_ in range(1, ng_q8):
            for k_ in range(1, ng_q8):
                for l_ in range(1, ng_q8):
                    idx_ = norm4_idx(g_, h_, k_, l_)
                    nu4_q8[g_, h_, k_, l_] = (x_q8[idx_] + 2 * y_q8[idx_]) & 3
    # EXHAUSTIVE DIRECT VERIFICATION of d_T(nu_4) == O_5 (mod 4) on ALL 8^5 = 32,768 tuples!
    dT_nu4_q8 = (sgn_T_q8[g0_q] * nu4_q8[g1_q, g2_q, g3_q, g4_q]
                 - nu4_q8[mul_q8[g0_q, g1_q], g2_q, g3_q, g4_q]
                 + nu4_q8[g0_q, mul_q8[g1_q, g2_q], g3_q, g4_q]
                 - nu4_q8[g0_q, g1_q, mul_q8[g2_q, g3_q], g4_q]
                 + nu4_q8[g0_q, g1_q, g2_q, mul_q8[g3_q, g4_q]]
                 - nu4_q8[g0_q, g1_q, g2_q, g3_q]) & 3
    q8_dT_nu4_bad = int(np.count_nonzero(dT_nu4_q8 != O5_q8_mod4))
    assert q8_dT_nu4_bad == 0
    q8_nu4_counts = [int(np.count_nonzero(nu4_q8 == k_)) for k_ in range(4)]
    # Also check Q_8's 2-label pullback extension G'_Q8 = Z_2 x_{s_1^2} Q_8 (order 16):
    # N3'_Q8 = n3' + m1' cup n2' satisfies dN3' = 0 and N3'_Q8 not in B^3(G'_Q8, Z_2)!
    nG_q8 = 16
    mulGq = np.zeros((nG_q8, nG_q8), dtype=np.int64)
    for a_ in range(2):
        for g_ in range(ng_q8):
            x_ = (a_ << 3) | g_
            for b_ in range(2):
                for h_ in range(ng_q8):
                    y_ = (b_ << 3) | h_
                    mulGq[x_, y_] = (((a_ ^ b_ ^ int(n2_q8[g_, h_])) & 1) << 3) | int(mul_q8[g_, h_])
    N3p_q8 = np.zeros((nG_q8, nG_q8, nG_q8), dtype=np.int64)
    for x_ in range(nG_q8):
        for y_ in range(nG_q8):
            for z_ in range(nG_q8):
                N3p_q8[x_, y_, z_] = (int(n3_q8[x_ & 7, y_ & 7, z_ & 7]) ^ ((x_ >> 3) * int(n2_q8[y_ & 7, z_ & 7]))) & 1
    iq0, iq1, iq2, iq3 = np.meshgrid(*([np.arange(nG_q8)] * 4), indexing="ij")
    dN3p_q8_bad = int(np.count_nonzero(
        (N3p_q8[iq1, iq2, iq3] ^ N3p_q8[mulGq[iq0, iq1], iq2, iq3] ^ N3p_q8[iq0, mulGq[iq1, iq2], iq3]
         ^ N3p_q8[iq0, iq1, mulGq[iq2, iq3]] ^ N3p_q8[iq0, iq1, iq2]) & 1
    ))
    assert dN3p_q8_bad == 0
    piv_q8 = {}
    q8_N3p_cob = True
    for x_ in range(1, nG_q8):
        for y_ in range(1, nG_q8):
            for z_ in range(1, nG_q8):
                w_ = 0
                for p_, q_ in ((y_, z_), (int(mulGq[x_, y_]), z_), (x_, int(mulGq[y_, z_])), (x_, y_)):
                    if p_ != 0 and q_ != 0:
                        w_ ^= (1 << ((p_ - 1) * (nG_q8 - 1) + (q_ - 1)))
                rhs_ = int(N3p_q8[x_, y_, z_])
                while w_:
                    lsb_ = w_ & -w_
                    if lsb_ in piv_q8:
                        pw_, pr_ = piv_q8[lsb_]; w_ ^= pw_; rhs_ ^= pr_
                    else:
                        piv_q8[lsb_] = (w_, rhs_); break
                else:
                    if rhs_ != 0:
                        q8_N3p_cob = False; break
            if not q8_N3p_cob: break
        if not q8_N3p_cob: break
    assert not q8_N3p_cob
    print(f"  >>> TRIVIAL-omega_2 [o_2] != 0 SUPER-MODULAR WITNESS VERIFIED (NOT a Drinfeld center): "
          f"C=U(1)_2 x {{1,psi}}, E=U(1)_2 x U(1)_{{-4}} (c_-=0), G_f = Z_2^f x Q_8 (omega_2 = 0) | "
          f"all frac eqs PASS (eta_psi == +1) | [o_2]=[s_1^2]!=0 (rank D_1: {r1_q8}->{r1_q8_aug}, 0/256 lifts are homs) | "
          f"bulk dn_3 == n_2^2 + s_1(n_2 cup_1 n_2) (0/4096), beta_4=0 (0/32768), d_T O_5=1 (0/262144), "
          f"CE chain-map O_5(Phi_5(a_2^(5)))={o5_phi5_a2}/2==0 mod 1, explicit Z_4 nu_4 d_T nu_4==O_5 (0/32768, counts={q8_nu4_counts}, Z_2_solvable={q8_z2_solvable}) | "
          f"2-label pullback G'=Z_2 x_{{s_1^2}} Q_8: N_3' coboundary={q8_N3p_cob}!")

    return {
        "unitary_abelian_scan_all_split": True,
        "abelian_drinfeld_center_unitary_plus_antiunitary_scan": dc_pm_results,
        "antiunitary_Z2T_witness_corrected": {
            "source": "Bulmash & Barkeshli, PRB 105, 155126 (2022), arXiv:2109.10922, Sec. I & Sec. VI.A Eqs. (94)-(97)",
            "C": "U(1)_2 x {1, psi} (semion-fermion; NOT a Drinfeld center Z_1(S_1))",
            "E": "U(1)_2 x U(1)_{-4} (c_- = 0)",
            "G_b": "Z_2^T (anti-unitary)",
            "G_f": "Z_4^{T,f} (T^2 = (-1)^F, NONTRIVIAL omega_2(T, T) = 1)",
            "omega_2_forced_nontrivial_check": True,
            "within_zhou_gu_trivial_omega2_scope": False,
            "is_drinfeld_center": False,
            "theta_formula": "exp(2*pi*i * (2*a^2 - b^2)/8) on Z_2 x Z_4",
            "C_objects": [list(c) for c in C_sf],
            "lifts": lifts_sf,
            "o2_class_in_H2_Z2T_Z2": 1,
        },
        "trivial_omega2_Q8_witness": {
            "C": "U(1)_2 x {1, psi} (semion-fermion; c_-(E) = 0, NOT a Drinfeld center Z_1(S_1))",
            "E": "U(1)_2 x U(1)_{-4} (unique boson (0,0))",
            "G_b": "Q_8 (order 8; s_1(i)=s_1(k)=1 anti-unitary, s_1(j)=s_1(-1)=0 unitary)",
            "G_f": "Z_2^f x Q_8 (TRIVIAL omega_2 = 0, eta_psi(g, h) === +1)",
            "within_trivial_omega2_scope": True,
            "is_drinfeld_center": False,
            "establishes_eq177_counterexample": False,
            "fractionalization_equations_all_verified": True,
            "t_cochain_dt_eq_s1_cubed_verified": True,
            "t_matrix_order_1_m1_i_mi_j_mj_k_mk": t_q8.tolist(),
            "o2_class_formula": "[s_1 cup s_1] != 0 in H^2(Q_8, Z_2)",
            "H2_Q8_rank_D1": [r1_q8, r1_q8_aug],
            "lifts_homomorphisms_of_256": q8_hom_cnt,
            "bulk_dn2_mismatches_512": q8_dn2_bad,
            "bulk_n2_cup1_n2_nonzero_512": q8_c1_bad,
            "bulk_dn3_mismatches_4096": q8_dn3_bad,
            "bulk_beta4_nonzero_32768": beta4_q8_nz,
            "bulk_O5_minus_ones_of_32768": O5_q8_ones,
            "bulk_dT_O5_mismatches_262144": q8_dO5_bad,
            "bulk_O5_restricted_to_j_nonzero_1024": q8_O5_on_j_nz,
            "bulk_O5_CE_chain_map_a1_a2_halves": [int(o5_phi5_a1), int(o5_phi5_a2)],
            "bulk_O5_class_in_H5_Q8_U1T": 0,
            "bulk_nu4_Z2_solvable": q8_z2_solvable,
            "bulk_nu4_D4_rank_of_2401": len(piv_d4),
            "bulk_nu4_Z4_dT_eq_O5_mismatches_32768": q8_dT_nu4_bad,
            "bulk_nu4_Z4_value_counts_mod4": q8_nu4_counts,
            "bulk_O5_vanishing_argument": "Verified directly via (i) an explicit normalized Z_4-valued 4-cochain nu_4 solving d_T nu_4 = O_5 on all 32,768 tuples (0 mismatches; no Z_2 solution exists), (ii) the exact Cartan-Eilenberg 4-periodic resolution chain map Phi_5: P_5 -> B_5 (delta_5^T=[[-2],[0]], delta_6^T=[[0,-2],[0,-2]], O_5(Phi_5(a_2^(5)))=0 mod 1), and (iii) 4-periodicity restriction H^5(Q_8, U(1)_T)=Z_2 -> H^5(<j>, U(1))=Z_4 where O_5|_{<j>}=0.",
            "pullback_Gprime_order16_dN3p_mismatches_65536": dN3p_q8_bad,
            "pullback_Gprime_order16_N3p_is_coboundary": q8_N3p_cob,
        },
        "unitary_omega2_shift_note": (
            "By arXiv:2109.10922 Prop. VI.4, Eq. (128) & Cor. VI.5 (pp. 25-27), for unitary G_b with "
            "omega_2 = 0, permutation-level lifts to v-type minimal modular extensions always split "
            "(explaining why all 19 unitary Abelian scans split, and our 11 Abelian Drinfeld-center "
            "unitary+anti-unitary scans also all split); a unitary omega_2 = 0 Drinfeld-center surface "
            "with [n_2] != 0 (such as Loo & Wang's G = Z_4 x Z_4 with n_2 = g_1 h_2) requires non-Abelian "
            "or U-symbol-obstructed data."
        ),
    }


# ---------------------------------------------------------------------------
# 3. Loo & Wang (2412.18528) Eqs. (151)-(155): G = Z_4 x Z_4 Majorana-chain bulk
#    + explicit surface bulk-boundary fusion rule & Clifford-matrix F-move pentagon!
# ---------------------------------------------------------------------------

def verify_z4xz4_h2_bulk_and_surface():
    print("\n=== 3. G = Z_4 x Z_4 (2412.18528 Eqs. 151-155) bulk & H^2 surface model ===")
    ng = 16
    g1 = np.array([g >> 2 for g in range(ng)], dtype=np.int64)
    g2 = np.array([g & 3 for g in range(ng)], dtype=np.int64)
    mul = np.zeros((ng, ng), dtype=np.int64)
    inv = np.zeros(ng, dtype=np.int64)
    for g in range(ng):
        for h in range(ng):
            res = (((g1[g] + g1[h]) & 3) << 2) | ((g2[g] + g2[h]) & 3)
            mul[g, h] = res
            if res == 0: inv[g] = h

    # n_2(g, h) = g_1 * h_2 mod 2
    n2 = (g1[:, None] * g2[None, :]) & 1
    # x_1^(1)(g) = ([g_1]_4 - [g_1]_2) // 2
    x1 = (g1 - (g1 & 1)) // 2
    # n_3(g, h, k) = g_1 h_1 h_2 k_2 + x_1^(1)(g) h_2 k_2 mod 2
    n3 = ((g1[:, None, None] * g1[None, :, None] * g2[None, :, None] * g2[None, None, :])
          + (x1[:, None, None] * g2[None, :, None] * g2[None, None, :])) & 1

    # Check dn_2 == 0 on ALL 16^3 = 4,096
    i0, i1, i2 = np.meshgrid(np.arange(ng), np.arange(ng), np.arange(ng), indexing="ij")
    dn2 = (n2[i1, i2] ^ n2[mul[i0, i1], i2] ^ n2[i0, mul[i1, i2]] ^ n2[i0, i1]) & 1
    assert np.count_nonzero(dn2) == 0
    # [n_2] != 0: n_2(e_1, e_2) = 1 != 0 = n_2(e_2, e_1) (e_1 = (1,0) = 4, e_2 = (0,1) = 1)
    assert n2[4, 1] == 1 and n2[1, 4] == 0

    # Check dn_3 == n_2 cup n_2 on ALL 16^4 = 65,536 4-tuples!
    j0, j1, j2, j3 = np.meshgrid(np.arange(ng), np.arange(ng), np.arange(ng), np.arange(ng), indexing="ij")
    dn3 = (n3[j1, j2, j3] ^ n3[mul[j0, j1], j2, j3] ^ n3[j0, mul[j1, j2], j3]
           ^ n3[j0, j1, mul[j2, j3]] ^ n3[j0, j1, j2]) & 1
    n2_cup_n2 = (n2[j0, j1] * n2[j2, j3]) & 1
    mism_dn3 = int(np.count_nonzero(dn3 != n2_cup_n2))
    assert mism_dn3 == 0
    print(f"  dn_2 = 0 (4,096/4,096), [n_2]!=0 (n_2(e1,e2)=1!=0=n_2(e2,e1)), "
          f"dn_3 == n_2 cup n_2 (65,536/65,536, {mism_dn3} mismatches): PASS")

    # Check O_5[n_2, n_3] cocycle condition (2410.19126 Eq. (I6) with om2=0, s1=0) on 2,000 random 6-tuples!
    def n2h(a, b, c):
        return int(n2[mul[inv[a], b], mul[inv[b], c]])
    def n3h(a, b, c, d):
        return int(n3[mul[inv[a], b], mul[inv[b], c], mul[inv[c], d]])
    def dn3h(a, b, c, d, e):
        return (n2h(a, b, c) * n2h(c, d, e)) & 1  # EXACT since dn_3 == n_2 cup n_2 verified!
    def cup1_33h(v):
        return (n3h(v[0],v[3],v[4],v[5])*n3h(v[0],v[1],v[2],v[3])
                ^ n3h(v[0],v[1],v[4],v[5])*n3h(v[1],v[2],v[3],v[4])
                ^ n3h(v[0],v[1],v[2],v[5])*n3h(v[2],v[3],v[4],v[5])) & 1
    def cup2_34h(v):
        tot = 0
        for p0 in range(6):
            for p1 in range(p0, 6):
                for p2 in range(p1, 6):
                    if (p0 + 1) + (p2 - p1 + 1) == 4:
                        fv = [v[k] for k in list(range(0, p0 + 1)) + list(range(p1, p2 + 1))]
                        gv = [v[k] for k in list(range(p0, p1 + 1)) + list(range(p2, 6))]
                        if len(fv) == 4 and len(gv) == 5:
                            tot ^= (n3h(*fv) * dn3h(*gv))
        return tot & 1
    def O5_exp(v):
        # Exact Zhou & Gu (2410.19126) Eq. (I6) (with om2=0, s1=0) = i^{return},
        # also verified pointwise equal to Loo & Wang (2412.18528) Sec. V.B:
        #   (1/2) Sq^2(n_3) - (1/4) n_2 cup beta_2 n_2 + (1/2) (n_2^2)(02345)(n_2^2)(01235).
        sign_exp = (cup1_33h(v) ^ cup2_34h(v)
                    ^ (dn3h(v[0],v[2],v[3],v[4],v[5]) * dn3h(v[0],v[1],v[2],v[3],v[5]))) & 1
        ip = (dn3h(v[0],v[1],v[2],v[4],v[5]) * dn3h(v[0],v[1],v[2],v[3],v[4])) & 1
        im = ((dn3h(v[1],v[2],v[3],v[4],v[5]) ^ dn3h(v[0],v[2],v[3],v[4],v[5])
               ^ dn3h(v[0],v[1],v[3],v[4],v[5])) * dn3h(v[0],v[1],v[2],v[3],v[5])) & 1
        val_I6 = (2 * sign_exp + ip - im) % 4
        dn2_Z = n2h(v[3],v[4],v[5]) - n2h(v[2],v[4],v[5]) + n2h(v[2],v[3],v[5]) - n2h(v[2],v[3],v[4])
        assert dn2_Z % 2 == 0
        val_LW = (2 * sign_exp - n2h(v[0],v[1],v[2]) * (dn2_Z // 2)) % 4
        assert val_I6 == val_LW
        return val_I6

    rng = np.random.default_rng(123)
    o5_coc_bad = 0
    o5_counts = [0, 0, 0, 0]
    for _ in range(500):
        t = rng.integers(0, ng, size=7).tolist()
        s = sum(((-1) ** k) * O5_exp(t[:k] + t[k + 1:]) for k in range(7)) % 4
        if s != 0:
            o5_coc_bad += 1
        o5_counts[O5_exp(t[1:])] += 1
    assert o5_coc_bad == 0
    print(f"  O_5[n_2, n_3] (2410.19126 Eq. I6 == 2412.18528 Sec. V.B, 500 random 6-tuples): cocycle failures={o5_coc_bad}, "
          f"value counts mod 4={o5_counts}")

    # Explicit closed-form normalized Z_4-valued 4-cochain nu_4 on G = Z_4 x Z_4 solving
    # d(nu_4) == O_5[n_2, n_3] EXHAUSTIVELY on ALL 16^5 = 1,048,576 5-tuples!
    # (Also implies d(O_5) = 1 identically on all 16^6 = 16,777,216 6-tuples and [O_5] = 0 in H^5(Z_4^2, U(1)) = Z_4^4.)
    b1 = g1 & 1; b2 = g2 & 1
    x2 = (g2 - b2) // 2
    A_gh = (x1[j0] ^ (b1[j0] & b1[j1])) & b2[j1]
    B_kl = x2[j3] ^ (b2[j2] & b2[j3])
    y_z4 = (
        (A_gh & (((b2[j2] ^ x2[j2]) & x2[j3]) ^ (b2[j2] & b2[j3] & (x2[j2] ^ x2[j3]))))
        ^ (b1[j0] & ((x1[j1] & x1[j2]) ^ (b1[j1] & b1[j2] & (x1[j2] ^ x1[j1] ^ b2[j1]))) & B_kl)
        ^ (b1[j0] & b2[j1] & b2[j2] & ((b1[j2] & x2[j3]) ^ (x1[j2] & b2[j3])))
        ^ (b2[j1] & b2[j3] & (((x1[j0] ^ (b1[j0] & x1[j1]) ^ (b1[j0] & b1[j1] & b1[j2])) & x1[j2])
                              ^ ((x1[j0] ^ (b1[j0] & x1[j1])) & b1[j1] & b1[j2])))
    ) & 1
    nu4_z4xz4 = (b1[j0] * b2[j1] * x1[j2] * b2[j3] + b1[j0] * b2[j1] * b1[j2] * x2[j3] + 2 * y_z4) & 3
    assert (np.count_nonzero(nu4_z4xz4[0, :, :, :]) == 0 and np.count_nonzero(nu4_z4xz4[:, 0, :, :]) == 0
            and np.count_nonzero(nu4_z4xz4[:, :, 0, :]) == 0 and np.count_nonzero(nu4_z4xz4[:, :, :, 0]) == 0)
    z4_dnu4_bad = 0
    z4_o5_exact_counts = [0, 0, 0, 0]
    for g_ in range(ng):
        g_a = np.full_like(j0, g_)
        dn_v = (nu4_z4xz4[j0, j1, j2, j3] - nu4_z4xz4[mul[g_a, j0], j1, j2, j3] + nu4_z4xz4[g_a, mul[j0, j1], j2, j3]
                - nu4_z4xz4[g_a, j0, mul[j1, j2], j3] + nu4_z4xz4[g_a, j0, j1, mul[j2, j3]] - nu4_z4xz4[g_a, j0, j1, j2]) & 3
        v0 = np.zeros_like(j0); v1 = g_a; v2 = mul[v1, j0]; v3 = mul[v2, j1]; v4 = mul[v3, j2]; v5 = mul[v4, j3]
        n2hv = lambda a, b, c: n2[mul[inv[a], b], mul[inv[b], c]]
        n3hv = lambda a, b, c, d: n3[mul[inv[a], b], mul[inv[b], c], mul[inv[c], d]]
        dn3hv = lambda a, b, c, d, e: (n2hv(a, b, c) * n2hv(c, d, e)) & 1
        c1_33 = (n3hv(v0,v3,v4,v5)*n3hv(v0,v1,v2,v3) ^ n3hv(v0,v1,v4,v5)*n3hv(v1,v2,v3,v4) ^ n3hv(v0,v1,v2,v5)*n3hv(v2,v3,v4,v5)) & 1
        vs_ = [v0, v1, v2, v3, v4, v5]
        c2_34 = np.zeros_like(j0)
        for p0 in range(6):
            for p1 in range(p0, 6):
                for p2 in range(p1, 6):
                    if (p0 + 1) + (p2 - p1 + 1) == 4:
                        fv = [vs_[r] for r in list(range(0, p0 + 1)) + list(range(p1, p2 + 1))]
                        gv = [vs_[r] for r in list(range(p0, p1 + 1)) + list(range(p2, 6))]
                        if len(fv) == 4 and len(gv) == 5:
                            c2_34 ^= (n3hv(*fv) * dn3hv(*gv))
        c2_34 &= 1
        sg = (c1_33 ^ c2_34 ^ (dn3hv(v0,v2,v3,v4,v5) * dn3hv(v0,v1,v2,v3,v5))) & 1
        dn2z = n2hv(v3,v4,v5) - n2hv(v2,v4,v5) + n2hv(v2,v3,v5) - n2hv(v2,v3,v4)
        o5_v = (2 * sg - n2hv(v0,v1,v2) * (dn2z // 2)) & 3
        z4_dnu4_bad += int(np.count_nonzero(dn_v != o5_v))
        for k_ in range(4):
            z4_o5_exact_counts[k_] += int(np.count_nonzero(o5_v == k_))
    assert z4_dnu4_bad == 0
    z4_nu4_counts = [int(np.count_nonzero(nu4_z4xz4 == k_)) for k_ in range(4)]
    print(f"  EXHAUSTIVE closed-form Z_4 nu_4 solving d(nu_4) == O_5[n_2, n_3] on ALL 16^5 = 1,048,576 tuples: "
          f"{z4_dnu4_bad} mismatches! (O_5 counts={z4_o5_exact_counts}, nu_4 counts={z4_nu4_counts})")

    # Heuristic 2-label H^2 bulk-boundary fusion bookkeeping (consistency NOT established):
    #   String labels: a_g with a in {0, 1} = {m, sigma}, g in G = Z_4 x Z_4
    #   (sigma-type depends on a, NOT g alone!).
    #   Quantum dimensions: d_0 = 1 (n_0 = 1, m-type), d_1 = sqrt(2) (n_1 = 2, q/sigma-type),
    #   Bulk Kitaev-chain defect: sigma_bulk with d = sqrt(2) (Cl_1 generator, odd!).
    #   Fusion rule:
    #     a_g x b_h x sigma_bulk^{n_2(g, h)} = C^{p|q} ([a + b + n_2(g, h)]_2)_{gh}
    #   where (p, q) = (1, 0) if a+b+n_2 = 0, (1, 1) if in {1, 2}, (2, 2) if = 3!
    #   Check quantum-dimension conservation:
    #     d_a * d_b * (sqrt(2))^{n_2} == (p + q) / sqrt(n_c) * d_c  (Wait: for super-fusion V = C^{p|q},
    #     the multiplicity dim in Vec is (p+q)/n_c, so d_a * d_b * d_bulk = ((p+q)/n_c) * d_c?
    #     Check: d_0=1 (End=C), d_1=sqrt(2) (End=Cl_1, dim=2=n_1):
    #     In Cl_1 fusion (Ising-like SVec-enriched):
    #       0 x 0 = C^{1|0} 0      (1*1 = 1*1)
    #       0 x 1 = C^{1|1} 1      (1*sqrt(2) = (2/2)*sqrt(2) = sqrt(2)!)
    #       1 x 1 = C^{1|1} 0      (sqrt(2)*sqrt(2) = 2 = (2/1)*1!)
    #       1 x 1 x 1 = C^{2|2} 1  (2*sqrt(2) = (4/2)*sqrt(2) = 2*sqrt(2)!)
    #     EXACTLY matches (p+q)/n_c * d_c with n_0=1, n_1=2!)
    d_of = {0: 1.0, 1: np.sqrt(2.0)}
    n_of = {0: 1, 1: 2}
    pq_of = {0: (1, 0), 1: (1, 1), 2: (1, 1), 3: (2, 2)}
    qdim_checks = []
    for a in (0, 1):
        for b in (0, 1):
            for nb in (0, 1):
                tot = a + b + nb
                c = tot % 2
                p, q = pq_of[tot]
                lhs = d_of[a] * d_of[b] * (np.sqrt(2.0) ** nb)
                rhs = ((p + q) / n_of[c]) * d_of[c]
                assert abs(lhs - rhs) < 1e-12
                # Exact sigma-parity law: a + b + c == nb mod 2!
                assert (a + b + c) % 2 == nb
                qdim_checks.append({"a": a, "b": b, "n2": nb, "c": c, "pq": [p, q], "d_lhs": round(lhs, 6), "d_rhs": round(rhs, 6)})
    print(f"  Heuristic 2-label H^2 bookkeeping (all 8 (a,b,n2) triples): "
          f"qdim conservation & sigma-parity a+b+c==n2 mod 2: PASS (consistency NOT established)")

    # Check mod-2 conservation of bulk sigma_bulk insertions across ALL 16^4 = 65,536 4-tuples (from dn_2 = 0),
    # AND check the 2-mode Majorana anticommutation Koszul sign (-1)^{n_2(g,h) n_2(k,l)} = (-1)^{dn_3(g,h,k,l)}.
    # NOTE: We explicitly do NOT construct n_2-twisted F-moves or claim categorical consistency of the 2-label rule.
    n2_lhs = (n2[j0, j1] + n2[mul[j0, j1], j2] + n2[mul[mul[j0, j1], j2], j3]) & 1
    n2_rhs = (n2[j2, j3] + n2[j1, mul[j2, j3]] + n2[j0, mul[mul[j1, j2], j3]]) & 1
    assert np.array_equal(n2_lhs, n2_rhs)

    G1 = np.kron(np.array([[0, 1], [1, 0]]), np.eye(2))
    G2 = np.kron(np.array([[0, -1j], [1j, 0]]), np.eye(2))
    G3 = np.kron(np.array([[1, 0], [0, -1]]), np.array([[0, 1], [1, 0]]))
    G4 = np.kron(np.array([[1, 0], [0, -1]]), np.array([[0, -1j], [1j, 0]]))
    Gs = [G1, G2, G3, G4]
    for a in range(4):
        for b in range(4):
            anti = Gs[a] @ Gs[b] + Gs[b] @ Gs[a]
            exp = 2 * np.eye(4) if a == b else np.zeros((4, 4))
            assert np.max(np.abs(anti - exp)) < 1e-12
    for p1 in (0, 1):
        for p2 in (0, 1):
            M1 = np.linalg.matrix_power(G1, p1)
            M2 = np.linalg.matrix_power(G2, p2)
            sgn = (-1) ** (p1 * p2)
            assert np.max(np.abs(M1 @ M2 - sgn * (M2 @ M1))) < 1e-12
    n_neg_koszul = int(np.count_nonzero(dn3))

    # Obstruction (a) to standalone 2-label n_2-twisted F-moves on G = Z_4 x Z_4:
    # Check integer bulk-Majorana counts n_2(g,h)+n_2(gh,k) vs n_2(h,k)+n_2(g,hk) across all 4,096 triples!
    n2_int_lhs = n2[i0, i1] + n2[mul[i0, i1], i2]
    n2_int_rhs = n2[i1, i2] + n2[i0, mul[i1, i2]]
    assert np.array_equal(n2_int_lhs & 1, n2_int_rhs & 1)
    dim_mismatch_cnt = int(np.count_nonzero(n2_int_lhs != n2_int_rhs))
    # Explicit witness: g=(1,0)=4, h=(0,1)=1, k=(0,1)=1 -> LHS = 1+1 = 2, RHS = 0+0 = 0
    assert int(n2_int_lhs[4, 1, 1]) == 2 and int(n2_int_rhs[4, 1, 1]) == 0

    # Obstruction (b): Verify Loo & Wang Sec. V.E pullback extensions G' = SmallGroup(32,2)
    # and G'' = SmallGroup(64,23):
    #   - On G' = Z_2 x_{n_2} (Z_4 x Z_4) (the 2-label fusion group), N_3' = n_3' + m_1' cup n_2'
    #     is a 3-cocycle (0/1,048,576 mismatches) that is NOT a 3-coboundary in H^3(G', Z_2)!
    #   - On G'' = Z_2 x_{phi_2'} G' = SmallGroup(64,23) (4 labels per g), N_3'' = d(m_2'')
    #     with m_2''((a,g),(b,h)) = a * h_2 mod 2 holds on all 64^3 = 262,144 triples!
    nGp = 32
    mulGp = np.zeros((nGp, nGp), dtype=np.int64)
    for a_ in range(2):
        for g_ in range(ng):
            x_ = (a_ << 4) | g_
            for b_ in range(2):
                for h_ in range(ng):
                    y_ = (b_ << 4) | h_
                    mulGp[x_, y_] = (((a_ ^ b_ ^ int(n2[g_, h_])) & 1) << 4) | int(mul[g_, h_])
    gp0, gp1, gp2 = np.meshgrid(np.arange(nGp), np.arange(nGp), np.arange(nGp), indexing="ij")
    assert np.array_equal(mulGp[mulGp[gp0, gp1], gp2], mulGp[gp0, mulGp[gp1, gp2]])
    # Check dm_1' = n_2'
    m1p = np.array([x_ >> 4 for x_ in range(nGp)], dtype=np.int64)
    g0p, g1p = np.meshgrid(np.arange(nGp), np.arange(nGp), indexing="ij")
    dm1p_bad = int(np.count_nonzero(((m1p[g1p] ^ m1p[mulGp[g0p, g1p]] ^ m1p[g0p]) & 1) != n2[g0p & 15, g1p & 15]))
    assert dm1p_bad == 0
    # N_3' on G' and exhaustive dN_3' == 0 on all 32^4 = 1,048,576 4-tuples
    N3p = (n3[gp0 & 15, gp1 & 15, gp2 & 15] ^ ((gp0 >> 4) * n2[gp1 & 15, gp2 & 15])) & 1
    dN3p_bad = 0
    for x0_ in range(nGp):
        x0a = np.full_like(gp0, x0_)
        dN3p_bad += int(np.count_nonzero(
            (N3p[gp0, gp1, gp2] ^ N3p[mulGp[x0a, gp0], gp1, gp2] ^ N3p[x0a, mulGp[gp0, gp1], gp2]
             ^ N3p[x0a, gp0, mulGp[gp1, gp2]] ^ N3p[x0a, gp0, gp1]) & 1
        ))
    assert dN3p_bad == 0
    # Exact GF(2) test: N_3' not in B^3(G', Z_2)
    piv_gp = {}
    Gp_N3p_is_cob = True
    for x_ in range(1, nGp):
        for y_ in range(1, nGp):
            for z_ in range(1, nGp):
                w_ = 0
                for p_, q_ in ((y_, z_), (int(mulGp[x_, y_]), z_), (x_, int(mulGp[y_, z_])), (x_, y_)):
                    if p_ != 0 and q_ != 0:
                        w_ ^= (1 << ((p_ - 1) * (nGp - 1) + (q_ - 1)))
                rhs_ = int(N3p[x_, y_, z_])
                while w_:
                    lsb_ = w_ & -w_
                    if lsb_ in piv_gp:
                        pw_, pr_ = piv_gp[lsb_]; w_ ^= pw_; rhs_ ^= pr_
                    else:
                        piv_gp[lsb_] = (w_, rhs_); break
                else:
                    if rhs_ != 0:
                        Gp_N3p_is_cob = False; break
            if not Gp_N3p_is_cob: break
        if not Gp_N3p_is_cob: break
    assert not Gp_N3p_is_cob

    # Second extension G'' = Z_2 x_{phi_2'} G' = SmallGroup(64, 23) (Loo & Wang Sec. V.E)
    # phi_2'(g, h) = g_1 h_1 h_2 + x1(g_1) h_2 + g_0 h_1 mod 2 on G'
    phi2p = np.zeros((nGp, nGp), dtype=np.int64)
    for x_ in range(nGp):
        g0x = x_ >> 4; gx = x_ & 15
        for y_ in range(nGp):
            hy = y_ & 15
            phi2p[x_, y_] = (int(g1[gx] * g1[hy] * g2[hy]) + int(x1[gx] * g2[hy]) + g0x * int(g1[hy])) & 1
    dphi2p_bad = int(np.count_nonzero(
        (phi2p[gp1, gp2] ^ phi2p[mulGp[gp0, gp1], gp2] ^ phi2p[gp0, mulGp[gp1, gp2]] ^ phi2p[gp0, gp1]) & 1
    ))
    assert dphi2p_bad == 0
    nGpp = 64
    mulGpp = np.zeros((nGpp, nGpp), dtype=np.int64)
    for a_ in range(2):
        for x_ in range(nGp):
            u_ = (a_ << 5) | x_
            for b_ in range(2):
                for y_ in range(nGp):
                    v_ = (b_ << 5) | y_
                    mulGpp[u_, v_] = (((a_ ^ b_ ^ int(phi2p[x_, y_])) & 1) << 5) | int(mulGp[x_, y_])
    u0, u1, u2 = np.meshgrid(np.arange(nGpp), np.arange(nGpp), np.arange(nGpp), indexing="ij")
    assert np.array_equal(mulGpp[mulGpp[u0, u1], u2], mulGpp[u0, mulGpp[u1, u2]])
    # m_2''((a, x), (b, y)) = a * y_2 mod 2; verify d(m_2'') == N_3'' on all 64^3 = 262,144 triples!
    m2pp = (((np.arange(nGpp)[:, None] >> 5) * g2[np.arange(nGpp)[None, :] & 15]) & 1)
    dm2pp = (m2pp[u1, u2] ^ m2pp[mulGpp[u0, u1], u2] ^ m2pp[u0, mulGpp[u1, u2]] ^ m2pp[u0, u1]) & 1
    N3pp = N3p[u0 & 31, u1 & 31, u2 & 31]
    dm2pp_bad = int(np.count_nonzero(dm2pp != N3pp))
    assert dm2pp_bad == 0

    # Obstruction (c): Pull back our explicit bulk nu_4 to G'' = SmallGroup(64, 23) using an exact
    # universal coboundary trivializer delta_nu4[m_1, m_2] satisfying d(delta_nu4) == O_5[dm_1, dm_2 + m_1 cup dm_1]
    # identically on every 6-simplex, obtaining Loo & Wang's bosonic 4-cocycle V_4'' = nu_4'' - delta_nu4 in Z^4(G'', U(1)).
    # Prove unconditionally that [V_4''] != 0 in H^4(SmallGroup(64, 23), U(1)) for ALL 16 bulk nu_4 classes
    # nu_4 + a*w4_1 + b*w4_2 (H^4(Z_4^2, U(1)) = Z_4^2) and all alpha_2 in Z^2(Z_2 x Z_4, Z_2)!
    U1_triv = [
        ((0, 2), (2, 4)), ((0, 1), (0, 2), (2, 4)), ((0, 1), (1, 2), (2, 3)), ((0, 1), (1, 2), (2, 4)),
        ((0, 1), (1, 2), (3, 4)), ((0, 2), (1, 2), (2, 4)), ((0, 2), (2, 3), (2, 4)), ((0, 2), (2, 3), (3, 4)),
        ((0, 2), (2, 4), (3, 4)), ((0, 1), (0, 2), (2, 3), (2, 4)), ((0, 1), (0, 2), (2, 3), (3, 4)),
        ((0, 1), (0, 2), (2, 4), (3, 4)), ((0, 1), (1, 2), (1, 4), (2, 3)), ((0, 1), (1, 2), (1, 4), (2, 4)),
        ((0, 1), (1, 2), (1, 4), (3, 4)), ((0, 1), (1, 2), (2, 3), (3, 4)), ((0, 2), (1, 2), (2, 3), (2, 4)),
        ((0, 2), (1, 2), (2, 3), (3, 4)), ((0, 2), (1, 2), (2, 4), (3, 4)),
    ]
    U2_triv = [
        (((0, 1), (1, 2)), (0, 3, 4)), (((0, 1), (1, 2)), (2, 3, 4)), (((0, 1), (1, 3)), (0, 3, 4)),
        (((0, 1), (1, 3)), (1, 2, 3)), (((0, 1), (1, 4)), (1, 2, 3)), (((0, 1), (1, 4)), (2, 3, 4)),
        (((0, 1), (2, 3)), (0, 1, 2)), (((0, 1), (2, 3)), (0, 2, 3)), (((0, 1), (2, 4)), (0, 1, 2)),
        (((0, 1), (2, 4)), (0, 2, 3)), (((0, 1), (2, 4)), (0, 3, 4)), (((0, 1), (2, 4)), (2, 3, 4)),
        (((0, 1), (3, 4)), (0, 1, 2)), (((0, 1), (3, 4)), (0, 2, 3)), (((0, 1), (3, 4)), (0, 3, 4)),
        (((0, 1), (3, 4)), (1, 2, 3)), (((0, 2), (2, 3)), (0, 2, 3)), (((0, 2), (2, 3)), (0, 3, 4)),
        (((0, 2), (2, 4)), (0, 2, 3)), (((0, 2), (2, 4)), (0, 3, 4)), (((0, 2), (3, 4)), (0, 2, 3)),
        (((0, 2), (3, 4)), (0, 3, 4)), (((1, 2), (2, 3)), (0, 1, 2)), (((1, 2), (2, 3)), (0, 1, 4)),
        (((1, 2), (2, 3)), (0, 2, 3)), (((1, 2), (2, 3)), (0, 3, 4)), (((1, 2), (2, 4)), (0, 1, 2)),
        (((1, 2), (2, 4)), (0, 1, 4)), (((1, 2), (2, 4)), (0, 2, 3)), (((1, 2), (2, 4)), (0, 3, 4)),
        (((1, 2), (3, 4)), (0, 1, 2)), (((1, 2), (3, 4)), (0, 1, 4)), (((1, 2), (3, 4)), (0, 2, 3)),
        (((1, 2), (3, 4)), (0, 3, 4)),
    ]
    # Verify universal trivializer on 1,000 random generic 6-simplices (arbitrary binary m1, m2)
    univ_triv_bad = 0
    v6 = [0, 1, 2, 3, 4, 5]; faces6 = [v6[:i] + v6[i + 1:] for i in range(6)]
    for _ in range(1000):
        rm1 = {(i, j): int(rng.integers(0, 2)) for i in range(6) for j in range(i + 1, 6)}
        rm2 = {(i, j, k): int(rng.integers(0, 2)) for i in range(6) for j in range(i + 1, 6) for k in range(j + 1, 6)}
        gm1_ = lambda a_, b_: 0 if a_ == b_ else rm1[(a_, b_)]
        gm2_ = lambda a_, b_, c_: 0 if (a_ == b_ or b_ == c_ or a_ == c_) else rm2[(a_, b_, c_)]
        rn2 = lambda a_, b_, c_: gm1_(b_, c_) ^ gm1_(a_, c_) ^ gm1_(a_, b_)
        rN3 = lambda a_, b_, c_, d_: gm2_(b_, c_, d_) ^ gm2_(a_, c_, d_) ^ gm2_(a_, b_, d_) ^ gm2_(a_, b_, c_)
        rn3 = lambda a_, b_, c_, d_: rN3(a_, b_, c_, d_) ^ (gm1_(a_, b_) & rn2(b_, c_, d_))
        rdn3 = lambda a_, b_, c_, d_, e_: rn2(a_, b_, c_) & rn2(c_, d_, e_)
        rk = lambda a_, b_, c_: (gm1_(b_, c_) - gm1_(a_, c_) + gm1_(a_, b_) - rn2(a_, b_, c_)) // 2
        c1s = (rn3(0,3,4,5)&rn3(0,1,2,3)) ^ (rn3(0,1,4,5)&rn3(1,2,3,4)) ^ (rn3(0,1,2,5)&rn3(2,3,4,5))
        c2s = 0
        for p0 in range(6):
            for p1 in range(p0, 6):
                for p2 in range(p1, 6):
                    if (p0 + 1) + (p2 - p1 + 1) == 4:
                        fv_ = [v6[r_] for r_ in list(range(0, p0 + 1)) + list(range(p1, p2 + 1))]
                        gv_ = [v6[r_] for r_ in list(range(p0, p1 + 1)) + list(range(p2, 6))]
                        if len(fv_) == 4 and len(gv_) == 5: c2s ^= (rn3(*fv_) & rdn3(*gv_))
        sgs = c1s ^ c2s ^ (rdn3(0,2,3,4,5) & rdn3(0,1,2,3,5))
        dn2zs = rn2(3,4,5) - rn2(2,4,5) + rn2(2,3,5) - rn2(2,3,4)
        o5s = (2 * sgs - rn2(0,1,2) * (dn2zs // 2)) % 4
        de_s = 0
        for fi, w_ in enumerate(faces6):
            p1_ = (rn2(w_[0], w_[1], w_[2]) * rk(w_[2], w_[3], w_[4])) % 4
            p2_ = ((gm2_(w_[0], w_[1], w_[2]) & gm2_(w_[2], w_[3], w_[4]))
                   ^ (gm2_(w_[0], w_[3], w_[4]) & rN3(w_[0], w_[1], w_[2], w_[3]))
                   ^ (gm2_(w_[0], w_[1], w_[4]) & rN3(w_[1], w_[2], w_[3], w_[4])))
            for comb in U1_triv:
                pr_ = 1
                for pp in comb: pr_ &= gm1_(w_[pp[0]], w_[pp[1]])
                p2_ ^= pr_
            for comb, tt in U2_triv:
                pr_ = gm2_(w_[tt[0]], w_[tt[1]], w_[tt[2]])
                for pp in comb: pr_ &= gm1_(w_[pp[0]], w_[pp[1]])
                p2_ ^= pr_
            de_s = (de_s + ((-1) ** fi) * ((p1_ + 2 * p2_) % 4)) % 4
        if de_s != o5s: univ_triv_bad += 1
    assert univ_triv_bad == 0

    invGpp = np.zeros(nGpp, dtype=np.int64)
    for u_ in range(nGpp):
        for v_ in range(nGpp):
            if mulGpp[u_, v_] == 0: invGpp[u_] = v_
    m1pp_arr = np.array([(u_ >> 4) & 1 for u_ in range(nGpp)], dtype=np.int64)
    def eval_dnu_Gpp(a_, b_, c_, d_):
        w_ = [0, a_, int(mulGpp[a_, b_]), int(mulGpp[mulGpp[a_, b_], c_]), int(mulGpp[mulGpp[mulGpp[a_, b_], c_], d_])]
        m1h_ = lambda x_, y_: int(m1pp_arr[mulGpp[invGpp[x_], y_]])
        m2h_ = lambda x_, y_, z_: int(m2pp[mulGpp[invGpp[x_], y_], mulGpp[invGpp[y_], z_]])
        n2h_ = lambda x_, y_, z_: int(n2[mulGpp[invGpp[x_], y_] & 15, mulGpp[invGpp[y_], z_] & 15])
        N3h_ = lambda x_, y_, z_, t_: (int(n3[mulGpp[invGpp[x_], y_] & 15, mulGpp[invGpp[y_], z_] & 15, mulGpp[invGpp[z_], t_] & 15])
                                       ^ (m1h_(x_, y_) & n2h_(y_, z_, t_)))
        kf_ = lambda x_, y_, z_: (m1h_(y_, z_) - m1h_(x_, z_) + m1h_(x_, y_) - n2h_(x_, y_, z_)) // 2
        p1_ = (n2h_(w_[0], w_[1], w_[2]) * kf_(w_[2], w_[3], w_[4])) % 4
        p2_ = ((m2h_(w_[0], w_[1], w_[2]) & m2h_(w_[2], w_[3], w_[4]))
               ^ (m2h_(w_[0], w_[3], w_[4]) & N3h_(w_[0], w_[1], w_[2], w_[3]))
               ^ (m2h_(w_[0], w_[1], w_[4]) & N3h_(w_[1], w_[2], w_[3], w_[4])))
        for comb in U1_triv:
            pr_ = 1
            for pp in comb: pr_ &= m1h_(w_[pp[0]], w_[pp[1]])
            p2_ ^= pr_
        for comb, tt in U2_triv:
            pr_ = m2h_(w_[tt[0]], w_[tt[1]], w_[tt[2]])
            for pp in comb: pr_ &= m1h_(w_[pp[0]], w_[pp[1]])
            p2_ ^= pr_
        return (p1_ + 2 * p2_) % 4
    V4pp_base = lambda a_, b_, c_, d_: (int(nu4_z4xz4[a_ & 15, b_ & 15, c_ & 15, d_ & 15]) - eval_dnu_Gpp(a_, b_, c_, d_)) % 4
    # Verify d(V4'') == 0 mod 4 on 2,000 random 5-tuples of SmallGroup(64, 23)
    v4pp_coc_bad = 0
    for _ in range(2000):
        a_, b_, c_, d_, e_ = [int(z_) for z_ in rng.integers(0, nGpp, size=5)]
        dv_ = (V4pp_base(b_, c_, d_, e_) - V4pp_base(mulGpp[a_, b_], c_, d_, e_) + V4pp_base(a_, mulGpp[b_, c_], d_, e_)
               - V4pp_base(a_, b_, mulGpp[c_, d_], e_) + V4pp_base(a_, b_, c_, mulGpp[d_, e_]) - V4pp_base(a_, b_, c_, d_)) % 4
        if dv_ != 0: v4pp_coc_bad += 1
    assert v4pp_coc_bad == 0
    # Verify exact Type-II slant invariants I_2(2, 4), I_2(4, 2), I_2(2, 5) on commuting Z_2 x Z_4 subgroups:
    #   elem 2 = (0,0;(0,2)) (order 2), elem 4 = (0,0;(1,0)) (order 4), elem 5 = (0,0;(1,1)) (order 4).
    assert mulGpp[2, 2] == 0 and mulGpp[2, 4] == mulGpp[4, 2] and mulGpp[2, 5] == mulGpp[5, 2]
    def inv_T2_Gpp(fn_, a_, b_):
        cur_ = 0; tot_ = 0
        # order(b_) is 2 if b_==2 else 4
        nb_ = 2 if b_ == 2 else 4
        for _ in range(nb_):
            tot_ = (tot_ - fn_(a_, b_, cur_, b_) + fn_(b_, a_, cur_, b_) - fn_(b_, cur_, a_, b_) + fn_(b_, cur_, b_, a_)) % 4
            cur_ = int(mulGpp[cur_, b_])
        assert cur_ == 0
        return tot_
    # Generators of H^4(Z_4 x Z_4, U(1)) = Z_4^2
    c1_4 = (g1[:, None] + g1[None, :]) // 4; c2_4 = (g2[:, None] + g2[None, :]) // 4
    w4_1 = (g1[j0] * c2_4[j1, j2] * g2[j3]) & 3
    w4_2 = (g2[j0] * c1_4[j1, j2] * g1[j3]) & 3
    fw1 = lambda a_, b_, c_, d_: int(w4_1[a_ & 15, b_ & 15, c_ & 15, d_ & 15])
    fw2 = lambda a_, b_, c_, d_: int(w4_2[a_ & 15, b_ & 15, c_ & 15, d_ & 15])
    I2_base = [inv_T2_Gpp(V4pp_base, p_, q_) for p_, q_ in ((2, 4), (4, 2), (2, 5))]
    I2_w1 = [inv_T2_Gpp(fw1, p_, q_) for p_, q_ in ((2, 4), (4, 2), (2, 5))]
    I2_w2 = [inv_T2_Gpp(fw2, p_, q_) for p_, q_ in ((2, 4), (4, 2), (2, 5))]
    assert I2_base == [2, 0, 0] and I2_w1 == [0, 2, 2] and I2_w2 == [2, 0, 2]
    for aa_ in range(4):
        for bb_ in range(4):
            sh_vals = [(I2_base[i_] + aa_ * I2_w1[i_] + bb_ * I2_w2[i_]) % 4 for i_ in range(3)]
            assert any(v_ != 0 for v_ in sh_vals) and (sum(sh_vals) % 4) == 2
    # Also check real-valued coboundary invariance on (2,4), (4,2), (2,5) and 2*(alpha_2 cup alpha_2) == 0 on all 8 classes of H^2(Z_2 x Z_4, Z_2)
    beta_r = rng.uniform(0, 1, size=(nGpp, nGpp, nGpp))
    def db_r(a_, b_, c_, d_):
        return (beta_r[b_, c_, d_] - beta_r[mulGpp[a_, b_], c_, d_] + beta_r[a_, mulGpp[b_, c_], d_]
                - beta_r[a_, b_, mulGpp[c_, d_]] + beta_r[a_, b_, c_]) % 1.0
    for p_, q_ in ((2, 4), (4, 2), (2, 5)):
        cur_ = 0; tr_ = 0.0
        for _ in range(2 if q_ == 2 else 4):
            tr_ = (tr_ - db_r(p_, q_, cur_, q_) + db_r(q_, p_, cur_, q_) - db_r(q_, cur_, p_, q_) + db_r(q_, cur_, q_, p_)) % 1.0
            cur_ = int(mulGpp[cur_, q_])
        assert min(tr_, 1.0 - tr_) < 1e-12
    for caa in (0, 1):
        for cab in (0, 1):
            for cbb in (0, 1):
                al2 = lambda x_, y_: (caa * (x_[0] & y_[0]) ^ cab * (x_[0] & (y_[1] & 1)) ^ cbb * ((x_[1] + y_[1]) // 4)) & 1
                sq4 = lambda w_, x_, y_, z_: (2 * (al2(w_, x_) & al2(y_, z_))) % 4
                for a_t, b_t, nb_t in [((1, 0), (0, 1), 4), ((0, 1), (1, 0), 2)]:
                    t_sq = 0
                    for k_ in range(nb_t):
                        bk_ = (0, k_) if nb_t == 4 else (k_, 0)
                        t_sq = (t_sq - sq4(a_t, b_t, bk_, b_t) + sq4(b_t, a_t, bk_, b_t) - sq4(b_t, bk_, a_t, b_t) + sq4(b_t, bk_, b_t, a_t)) % 4
                    assert t_sq == 0

    print(f"  Z_4 x Z_4 mod-2 bulk sigma_bulk conservation & 2-mode Majorana sign (-1)^{{dn_3}}: "
          f"PASS ({n_neg_koszul}/65,536 tuples have sign -1)")
    print(f"  Obstruction (a) to standalone 2-label F-moves: integer bulk-Majorana count mismatch on "
          f"{dim_mismatch_cnt}/4,096 triples (e.g. (1,0),(0,1),(0,1): LHS=2, RHS=0 => dim V_LHS != dim V_RHS)")
    print(f"  Obstruction (b) (Loo & Wang Sec. V.E): G'=SmallGroup(32,2) has dN_3'=0 (0/1,048,576) and "
          f"N_3' coboundary={Gp_N3p_is_cob}; G''=SmallGroup(64,23) has dphi_2'=0 (0/32,768) and "
          f"dm_2''==N_3'' (0/262,144 mismatches): PASS")
    print(f"  Obstruction (c) on G''=SmallGroup(64,23): universal O_5 trivializer (0/1,000 generic 6-simplices) yields "
          f"bosonic 4-cocycle V_4'' (dV_4''=0: 0/2,000); I_2(2,4)+I_2(4,2)+I_2(2,5) == 2 (mod 4, sign -1) "
          f"across ALL 16 bulk nu_4 shifts (base={I2_base}, w4_1={I2_w1}, w4_2={I2_w2}) & invariant under all real coboundaries "
          f"and alpha_2^2 => [V_4''] != 0 unconditionally, so a third extension G''' (order >= 128) is strictly required!")

    return {
        "group": "Z_4 x Z_4", "order": 16,
        "n2": "g_1 * h_2 mod 2",
        "n3": "g_1 * h_1 * h_2 * k_2 + floor(g_1/2) * h_2 * k_2 mod 2",
        "dn2_mismatches_4096": 0,
        "n2_asymmetric_witness": {"n2(e1,e2)": int(n2[4, 1]), "n2(e2,e1)": int(n2[1, 4])},
        "dn3_eq_n2cupn2_mismatches_65536": mism_dn3,
        "dn3_ones_count": n_neg_koszul,
        "O5_random_500_cocycle_failures": o5_coc_bad,
        "O5_random_500_counts_mod4": o5_counts,
        "explicit_closed_form_nu4_Z4_dnu4_eq_O5_mismatches_1048576": z4_dnu4_bad,
        "O5_exact_counts_mod4_1048576": z4_o5_exact_counts,
        "nu4_exact_counts_mod4_65536": z4_nu4_counts,
        "heuristic_2label_bookkeeping": {
            "fusion_qdim_checks": qdim_checks,
            "n2_bulk_mod2_conservation_65536": True,
            "majorana_2mode_koszul_sign_verified": True,
            "n2_twisted_F_moves_constructed": False,
            "categorical_consistency_established": False,
        },
        "obstructions_to_2label_F_moves": {
            "integer_bulk_majorana_mismatch_of_4096": dim_mismatch_cnt,
            "mismatch_witness_g_h_k": [[1, 0], [0, 1], [0, 1]],
            "mismatch_witness_lhs_rhs_counts": [2, 0],
            "Gprime_SmallGroup_32_2_assoc_32768": True,
            "Gprime_dm1p_eq_n2p_mismatches_1024": dm1p_bad,
            "Gprime_dN3p_mismatches_1048576": dN3p_bad,
            "Gprime_N3p_is_coboundary": Gp_N3p_is_cob,
            "Gpp_dphi2p_mismatches_32768": dphi2p_bad,
            "Gpp_SmallGroup_64_23_assoc_262144": True,
            "Gpp_dm2pp_eq_N3pp_mismatches_262144": dm2pp_bad,
            "Gpp_universal_O5_trivializer_mismatches_1000": univ_triv_bad,
            "Gpp_V4pp_cocycle_mismatches_2000": v4pp_coc_bad,
            "Gpp_V4pp_I2_base_24_42_25": I2_base,
            "Gpp_V4pp_I2_w4_1_24_42_25": I2_w1,
            "Gpp_V4pp_I2_w4_2_24_42_25": I2_w2,
            "Gpp_V4pp_sum_mod4_all_16_nu4_shifts": 2,
            "Gpp_V4pp_nontrivial_all_16_nu4_shifts": True,
        },
    }


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    out = {
        "eq177_parity_counting": verify_eq177_parity_counting(),
        "o2_nontrivial_witnesses": search_abelian_o2_witness(),
        "z4xz4_h2_bulk_and_obstructions": verify_z4xz4_h2_bulk_and_surface(),
    }
    path = os.path.join(out_dir, "h2_anomaly_data.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {path}")


if __name__ == "__main__":
    main()
