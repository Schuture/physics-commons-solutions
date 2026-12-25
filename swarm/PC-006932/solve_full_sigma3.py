"""SOLVE FOR THE FULL BV_infty^□ ISOMORPHISM SHIFT sigma_3 ON Omega^bullet(R^{D|1})!
Includes BOTH:
  - M^0 terms (2 C-contractions): S_tri (2,1,1), S_dbl (2,2,0)
  - M^1 terms (3 C-contractions): S_M1 (2,2,2), S_M2 (3,2,1), S_M3 (3,3,0)
Tests BOTH:
  - Case A: original f_2 of arXiv:2601.02478 Eq. (21)
  - Case B: minimal f_2 = min_12_22
"""
import sympy as sp
from superform_engine import (
    make_input, Form, Q_op, b_op, box_op,
    mu_op, beta2_op, theta2_2601, f2_2601, m2_2601, b2_2601,
    partial_bilin, partial_trilin, comm_b, comm_b_trilin,
    box_comm_trilin, mul_c_left, mul_M_left,
    d_dC_contract_bilin, d_dC2_contract_bilin, dot_expr, wedge,
)

def pform(f, kv): return Form(f.terms, kv)

def sym_proj(map3, f1, f2, f3):
    g1, g2, g3 = f1.ghost_deg(), f2.ghost_deg(), f3.ghost_deg()
    s_a = -1 if (g1 * (g2 + g3)) % 2 else 1
    s_b = -1 if (g3 * (g1 + g2)) % 2 else 1
    t1 = map3(f1, f2, f3)
    kv = t1.k_vecs
    return (t1 + pform(map3(f2, f3, f1), kv).scale(s_a) + pform(map3(f3, f1, f2), kv).scale(s_b)).scale(sp.Rational(1, 3))

def hook_proj(map3, f1, f2, f3):
    return map3(f1, f2, f3) - sym_proj(map3, f1, f2, f3)

# --- Generic index-contraction builder for arbitrary graph (e12, e23, e13) of C-contractions! ---
def contract_graph(f1: Form, f2: Form, f3: Form, e12: int, e23: int, e13: int) -> Form:
    """Apply exactly e12 contractions between (1,2), e23 between (2,3), e13 between (1,3),
    using left derivatives in canonical order, with Koszul sign of moving derivative operators
    to act directly on f1, f2, f3.
    For degree-fixing: we multiply by (-1)^{g1 * ...} so the result is totally graded-symmetric
    after summing over S_3!
    To guarantee graded symmetry automatically, we just take the S_3 graded symmetrization of
    a fixed ordered contraction!
    """
    from itertools import permutations
    kv = f1.k_vecs + f2.k_vecs + f3.k_vecs
    raw = {}
    need1, need2, need3 = e12 + e13, e12 + e23, e13 + e23
    for (p1, m1, c1), a1 in f1.terms.items():
        if len(c1) < need1: continue
        for (p2, m2, c2), a2 in f2.terms.items():
            if len(c2) < need2 or p1 + p2 >= 2: continue
            for (p3, m3, c3), a3 in f3.terms.items():
                if len(c3) < need3 or p1 + p2 + p3 >= 2: continue
                # Choose ordered tuples of positions to remove from c1, c2, c3
                # Contract: first e12 of rem1 with first e12 of rem2; next e13 of rem1 with first e13 of rem3;
                # next e23 of rem2 with next e23 of rem3.
                # Recursive stripping from left of each tuple gives exact sign!
                def choose_ordered(n, k):
                    if k == 0:
                        yield (), 1
                        return
                    for i in range(n):
                        sgn_i = -1 if i % 2 else 1
                        for rest, s_r in choose_ordered(n - 1, k - 1):
                            # map rest back to original indices
                            mapped = tuple(r if r < i else r + 1 for r in rest)
                            yield (i,) + mapped, sgn_i * s_r
                # Wait: to avoid overcounting identical pairings, pick ORDERED choices for slot 1 and
                # let slot 2/3 match in order (or sum over all ordered and divide by e12! e23! e13!).
                # Using `combinations` + `permutations` is cleaner and avoids dividing by factorials.
                from itertools import combinations
                def split_subsets(n, k1, k2):
                    """Yield (idx_set1, idx_set2, rem, sign) for pulling k1 then k2 distinct elements
                    in increasing order from left to right (sign = Koszul sign of moving them to front in order)."""
                    for s1 in combinations(range(n), k1):
                        rem1 = [i for i in range(n) if i not in s1]
                        for s2_pos in combinations(range(len(rem1)), k2):
                            s2 = tuple(rem1[j] for j in s2_pos)
                            rem = tuple(rem1[j] for j in range(len(rem1)) if j not in s2_pos)
                            # Sign of permutation s1 + s2 + rem relative to 0..n-1
                            perm = s1 + s2 + rem
                            inv = sum(1 for x in range(n) for y in range(x+1, n) if perm[x] > perm[y])
                            yield s1, s2, rem, (-1 if inv % 2 else 1)

                for i12, i13, r1, s1 in split_subsets(len(c1), e12, e13):
                    for j12, j23, r2, s2 in split_subsets(len(c2), e12, e23):
                        for k13, k23, r3, s3 in split_subsets(len(c3), e13, e23):
                            # Now contract (i12 with all perms of j12), (i13 with perms of k13), (j23 with perms of k23)
                            # Wait: moving extracted c's across c^{p} gives:
                            # We compute (D_{I1} f1)(D_{I2} f2)(D_{I3} f3) with D_{I1} = d_{i12} d_{i13} etc.
                            # Sign of moving D_{I1} (len need1) past c1^{p1}: (-1)^{need1 * p1}, etc.
                            sp1 = -1 if (need1 * p1) % 2 else 1
                            sp2 = -1 if (need2 * p2) % 2 else 1
                            sp3 = -1 if (need3 * p3) % 2 else 1
                            nc1 = tuple(c1[i] for i in r1)
                            nc2 = tuple(c2[i] for i in r2)
                            nc3 = tuple(c3[i] for i in r3)
                            # Merge (c1^p1 nc1)(c2^p2 nc2)(c3^p3 nc3)
                            sm = (-1 if (len(nc1) * p2) % 2 else 1) * (-1 if ((len(nc1) + len(nc2)) * p3) % 2 else 1)
                            # Wait: also sign from reordering the pulled variables to pair (12, 23, 13) canonically!
                            # Pulled order in (1)(2)(3) is: (i12)(i13) | (j12)(j23) | (k13)(k23)
                            # We pair i12[a] with j12[a], i13[b] with k13[b], j23[c] with k23[c] in reverse-matching order!
                            # Exact check: just keep it fixed and symmetrize over S_3 with Koszul signs of (f1, f2, f3)!
                            for pj12 in permutations(range(e12)):
                                inv12 = sum(1 for x in range(e12) for y in range(x+1, e12) if pj12[x] > pj12[y])
                                d12 = sp.Integer(1)
                                for a in range(e12):
                                    d12 *= dot_expr(c1[i12[a]], c2[j12[pj12[a]]])
                                for pk13 in permutations(range(e13)):
                                    inv13 = sum(1 for x in range(e13) for y in range(x+1, e13) if pk13[x] > pk13[y])
                                    d13 = sp.Integer(1)
                                    for a in range(e13):
                                        d13 *= dot_expr(c1[i13[a]], c3[k13[pk13[a]]])
                                    for pk23 in permutations(range(e23)):
                                        inv23 = sum(1 for x in range(e23) for y in range(x+1, e23) if pk23[x] > pk23[y])
                                        d23 = sp.Integer(1)
                                        for a in range(e23):
                                            d23 *= dot_expr(c2[j23[a]], c3[k23[pk23[a]]])
                                        sgn = s1 * s2 * s3 * sp1 * sp2 * sp3 * sm * (-1 if (inv12 + inv13 + inv23) % 2 else 1)
                                        key = (p1 + p2 + p3, m1 + m2 + m3, nc1 + nc2 + nc3)
                                        raw[key] = raw.get(key, sp.Integer(0)) + sgn * a1 * a2 * a3 * d12 * d13 * d23
    return Form.from_terms(raw, kv)

def sym_S3(fn, f1: Form, f2: Form, f3: Form) -> Form:
    """Full graded S_3 symmetrization: sum_{pi in S_3} koszul_sign(pi; g1, g2, g3) fn(pi(f1,f2,f3))."""
    gs = (f1.ghost_deg(), f2.ghost_deg(), f3.ghost_deg())
    fs = (f1, f2, f3)
    kv = f1.k_vecs + f2.k_vecs + f3.k_vecs
    perms = [
        ((0,1,2), 1),
        ((1,0,2), -1 if (gs[0]*gs[1])%2 else 1),
        ((0,2,1), -1 if (gs[1]*gs[2])%2 else 1),
        ((1,2,0), -1 if (gs[0]*(gs[1]+gs[2]))%2 else 1),
        ((2,0,1), -1 if (gs[2]*(gs[0]+gs[1]))%2 else 1),
        ((2,1,0), -1 if (gs[0]*gs[1]+gs[0]*gs[2]+gs[1]*gs[2])%2 else 1),
    ]
    res = Form.zero(kv)
    for (i, j, k), sgn in perms:
        res = res + pform(fn(fs[i], fs[j], fs[k]), kv).scale(sgn)
    return res

# Wait: contract_graph with (e12, e23, e13) uses left-derivatives pulled to front of each f_a.
# For exact Koszul sign matching (d_mu f1)(d_nu f2)(d_rho f3), moving odd d_nu past f1 gives (-1)^{g1}
# and moving odd d_rho past f1,f2 gives (-1)^{g1+g2}!
# Include that factor (-1)^{need2 * g1 + need3 * (g1 + g2)} so that swap symmetry works cleanly!
def make_graph_op(e12, e23, e13, m_out_extra=0):
    need2, need3 = e12 + e23, e13 + e23
    def raw_op(f1, f2, f3):
        g1, g2 = f1.ghost_deg(), f2.ghost_deg()
        sgn = -1 if (need2 * g1 + need3 * (g1 + g2)) % 2 else 1
        r = contract_graph(f1, f2, f3, e12, e23, e13).scale(sgn)
        for _ in range(m_out_extra):
            r = mul_M_left(r)
        return r
    def sym_op(f1, f2, f3):
        return sym_S3(raw_op, f1, f2, f3)
    return sym_op

# Verify our 5 basis graph operators are NONZERO and totally graded symmetric!
print("=== 0. Verify all 5 graph operators (M^0: tri, dbl; M^1: M1, M2, M3) ===")
G_ops = {
    'tri': (make_graph_op(1, 0, 1, 0), ((0,2,0),(0,1,0),(0,1,0))),
    'dbl': (make_graph_op(2, 0, 0, 0), ((0,2,0),(0,2,0),(0,0,0))),
    'M1':  (make_graph_op(1, 1, 1, 1), ((0,2,0),(0,2,0),(0,2,0))),
    'M2':  (make_graph_op(2, 0, 1, 1), ((0,3,0),(0,2,0),(0,1,0))),
    'M3':  (make_graph_op(3, 0, 0, 1), ((0,3,0),(0,3,0),(0,0,0))),
}
for name, (op, t) in G_ops.items():
    f1, f2, f3 = make_input(1,*t[0]), make_input(2,*t[1]), make_input(3,*t[2])
    r = op(f1, f2, f3)
    if r.is_zero():
        print(f"  {name}: identically 0 after S_3 graded symmetrization (antisym graph!)")
        continue
    g1, g2, g3 = f1.ghost_deg(), f2.ghost_deg(), f3.ghost_deg()
    r213 = pform(op(f2, f1, f3), r.k_vecs).scale(-1 if (g1*g2)%2 else 1)
    r132 = pform(op(f1, f3, f2), r.k_vecs).scale(-1 if (g2*g3)%2 else 1)
    assert (r - r213).is_zero() and (r - r132).is_zero(), f"{name} not sym!"
    print(f"  {name}: PASS (non-zero, sym), example degs={r.degrees()}, G_in={g1+g2+g3}")

# Build sector-masked basis for BOTH M^0 (N_sum in {4,5}) and M^1 (N_sum in {6} and M_sum==0)!
# Wait: check N_out for M^1: (e12+e23+e13)=3 contractions lowers #C by 6, adds 1 M => dN = -5, dG = -4.
# Multiplying by c => dG = -3, dN = -5. So N_out in {0, 1} <=> N_sum in {5, 6}!
# Wait: N_sum = 6 (with m_sum = 0) gives c * M (N_out = 1, in K!)!
# (And if N_sum = 5 with 3 contractions, r_sum = 5, not 6 -> impossible since 6 C's are contracted!)
# So M^1 ONLY acts on r_sum = 6, m_sum = 0 (Wait: or r_sum = 7, m_sum = 0 -> c M C, N_out = 2 in I!).
# Let's include r_sum = 6, m_sum = 0 for M1, M2, M3!
def rm_mask(fn, allowed_sorted_rm):
    def w(f1, f2, f3):
        res = Form.zero(f1.k_vecs + f2.k_vecs + f3.k_vecs)
        for k1, v1 in f1.terms.items():
            rm1 = (len(k1[2]), k1[1])
            for k2, v2 in f2.terms.items():
                rm2 = (len(k2[2]), k2[1])
                for k3, v3 in f3.terms.items():
                    rm3 = (len(k3[2]), k3[1])
                    if tuple(sorted((rm1, rm2, rm3))) in allowed_sorted_rm:
                        res = res + fn(Form({k1:v1}, f1.k_vecs), Form({k2:v2}, f2.k_vecs), Form({k3:v3}, f3.k_vecs))
        return res
    return w

basis = {}
# M^0 sectors: (r_sum in {4,5}, m_sum <= 1, r_sum+m_sum in {4,5})
all_rm = [(r, m) for r in range(5) for m in (0, 1) if r + m <= 4]
for i, a in enumerate(all_rm):
    for j, b in enumerate(all_rm[i:], i):
        for c in all_rm[j:]:
            rs, ms = a[0]+b[0]+c[0], a[1]+b[1]+c[1]
            if max(a[0]+a[1], b[0]+b[1], c[0]+c[1]) < 2: continue
            if ms <= 1 and rs >= 4 and rs + ms in (4, 5):
                if c[0] >= 2 and b[0] >= 1 and a[0] >= 1:
                    basis[f'tri_{a[0]}{a[1]}_{b[0]}{b[1]}_{c[0]}{c[1]}'] = \
                        lambda x,y,z,_s=(a,b,c): mul_c_left(rm_mask(G_ops['tri'][0], {_s})(x,y,z))
                if c[0] >= 2 and b[0] >= 2:
                    basis[f'dbl_{a[0]}{a[1]}_{b[0]}{b[1]}_{c[0]}{c[1]}'] = \
                        lambda x,y,z,_s=(a,b,c): mul_c_left(rm_mask(G_ops['dbl'][0], {_s})(x,y,z))
            # M^1 sectors: r_sum == 6, m_sum == 0 (outputs c*M, N=1!)
            if ms == 0 and rs == 6:
                if a[0] >= 2 and b[0] >= 2 and c[0] >= 2:
                    basis[f'M1_{a[0]}{b[0]}{c[0]}'] = \
                        lambda x,y,z,_s=(a,b,c): mul_c_left(rm_mask(G_ops['M1'][0], {_s})(x,y,z))
                if a[0] >= 1 and b[0] >= 2 and c[0] >= 3:
                    basis[f'M2_{a[0]}{b[0]}{c[0]}'] = \
                        lambda x,y,z,_s=(a,b,c): mul_c_left(rm_mask(G_ops['M2'][0], {_s})(x,y,z))
                if b[0] >= 3 and c[0] >= 3:
                    basis[f'M3_{a[0]}{b[0]}{c[0]}'] = \
                        lambda x,y,z,_s=(a,b,c): mul_c_left(rm_mask(G_ops['M3'][0], {_s})(x,y,z))

bnames = list(basis.keys())
ps = sp.symbols(bnames)
print(f"\nTotal basis size: {len(bnames)}")
print("  ", bnames)

def solve_for_f2(name, theta2_fn):
    print(f"\n================ {name} ================")
    f2_fn = lambda a, b: mul_c_left(theta2_fn(a, b))
    m2_fn = lambda a, b: mu_op(a, b) + partial_bilin(f2_fn, -1, a, b)
    b2_fn = lambda a, b: comm_b(m2_fn, a, b)
    M3_fn = lambda a, b, c: m2_fn(f2_fn(a, b), c) + f2_fn(mu_op(a, b), c)
    def th3_ind(a, b, c):
        t1 = -comm_b_trilin(M3_fn, -1, a, b, c)
        t2 = sym_proj(lambda x,y,z: f2_fn(beta2_op(x,y),z) - m2_fn(theta2_fn(x,y),z), a, b, c).scale(-3)
        return t1 + t2
    def b3_fn(a, b, c):
        return -comm_b_trilin(lambda x,y,z: sym_proj(th3_ind, x, y, z), -2, a, b, c)

    # All cp=0 triples with N_sum <= 6, m_sum <= 1, max N >= 2, N_i <= 3!
    specs = [(0, r, 0) for r in range(4)] + [(0, r, 1) for r in range(3)]
    triples = []
    for i, s1 in enumerate(specs):
        for j, s2 in enumerate(specs[i:], i):
            for s3 in specs[j:]:
                N1, N2, N3 = s1[1]+s1[2], s2[1]+s2[2], s3[1]+s3[2]
                if max(N1, N2, N3) < 2: continue
                if s1[2] + s2[2] + s3[2] > 1: continue
                if N1 + N2 + N3 > 6: continue
                if N1 + N2 + N3 < 4: continue
                triples.append((s1, s2, s3))
    print(f"Testing {len(triples)} cp=0 triples (N<=3, N_sum in [4,6], m_sum<=1)...")
    eqs_t, eqs_b = [], []
    for t in triples:
        f1, f2, f3 = make_input(1,*t[0]), make_input(2,*t[1]), make_input(3,*t[2])
        t3s = sym_proj(th3_ind, f1, f2, f3).mod_ideal()
        b3 = b3_fn(f1, f2, f3).mod_ideal()
        ds = [partial_trilin(basis[bn], -3, f1, f2, f3).mod_ideal() for bn in bnames]
        bs = []
        for bn in bnames:
            sfn = basis[bn]
            tfn = lambda a, b, c, _s=sfn: comm_b_trilin(_s, -3, a, b, c)
            bs.append((-box_comm_trilin(sfn, f1, f2, f3) + partial_trilin(tfn, -4, f1, f2, f3)).mod_ideal())
        for tgt, sh, el in [(t3s, ds, eqs_t), (b3, bs, eqs_b)]:
            keys = set(tgt.terms.keys()).union(*(d.terms.keys() for d in sh))
            for key in keys:
                pe = sp.expand(tgt.terms.get(key, 0) + sum(p * d.terms.get(key, 0) for p, d in zip(ps, sh)))
                if pe == 0: continue
                syms = sorted(pe.free_symbols - set(ps), key=str)
                el.extend([pe] if not syms else sp.Poly(pe, *syms).coeffs())
    print(f"  eqs_t={len(eqs_t)}, eqs_b={len(eqs_b)}")
    sol_t = sp.solve(eqs_t, ps, dict=True)
    sol_both = sp.solve(eqs_t + eqs_b, ps, dict=True)
    print("  SOL (t3s mod I = 0):", sol_t)
    print("  SOL (t3s AND b3 mod I = 0):", sol_both)

# Case A: 2601.02478 Eq. (21)
solve_for_f2("CASE A: arXiv:2601.02478 Eq. (21)", theta2_2601)
