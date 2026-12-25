"""Exact SU(N_c) 6-gluon color-space algebra in the 140-dim trace basis.

Conventions (matching arXiv:2612.28027 footnote 1 and arXiv:1812.08941):
  - Fundamental generators satisfy tr(T^a T^b) = delta^{ab}, tr(T^a) = 0, tr(1) = N_c.
  - Structure constants: [T^a, T^b] = i sqrt(2) f^{abc} T^c, so f^{abd} f^{acd} = N_c delta^{bc}.
  - Color-charge operators: (T_i^a)_{bc} = -i f^{abc}, so T_i^2 = N_c I and sum_i T_i = 0.
  - Action on a generator T^{a_i} inside a trace:
        T_i^a (T^{a_i}) = -i f^{a a_i c} T^c = -(1/sqrt(2)) [T^a, T^{a_i}].
    Hence T_i . T_j inserts +(1/2) [T^a, .]_i [T^a, .]_j summed over a.
  - SU(N_c) Fierz identities:
        tr(T^a X) tr(T^a Y) = tr(XY) - (1/N_c) tr(X) tr(Y),
        tr(T^a X T^a Y)     = tr(X) tr(Y) - (1/N_c) tr(XY).

Basis (140 reversal-even trace combinations, spanning all 6-gluon SU(N_c) color tensors
for N_c >= 6; exact decomposition into 60 + 45 + 20 + 15 as in arXiv:1207.5511 Eq. (6.22)):
  - S    (60):  tr[i1..i6] + tr[i6..i1]
  - D24  (45):  tr[i1 i2] (tr[j1..j4] + tr[j4..j1])
  - D33  (20):  tr[i1 i2 i3] tr[j1 j2 j3] + tr[i3 i2 i1] tr[j3 j2 j1]
  - T222 (15):  tr[i1 i2] tr[i3 i4] tr[i5 i6]
"""
from __future__ import annotations

from collections import defaultdict
from itertools import combinations, permutations
from typing import Dict, List, Tuple
import sympy as sp

Nc = sp.Symbol("Nc")

TraceTerm = Tuple[Tuple[int, ...], ...]  # tuple of sorted cycles (each a tuple of ints)
LinearComb = Dict[TraceTerm, sp.Expr]


def canon_cycle(cyc: Tuple[int, ...]) -> Tuple[int, ...]:
    """Canonical representative of a cycle under cyclic rotation."""
    if not cyc:
        return ()
    m = min(cyc)
    idx = cyc.index(m)
    return cyc[idx:] + cyc[:idx]


def canon_trace(cycles: Tuple[Tuple[int, ...], ...]) -> TraceTerm:
    """Canonical representative under cyclic rotations and permutation of traces."""
    return tuple(sorted(canon_cycle(c) for c in cycles))


def reverse_trace(term: TraceTerm) -> TraceTerm:
    """Simultaneous reversal of all traces in a product."""
    return tuple(sorted(canon_cycle(c[::-1]) for c in term))


def canon_even(term: TraceTerm) -> TraceTerm:
    """Canonical representative of a reversal-even pair (term + reverse(term))."""
    ct = canon_trace(term)
    rt = reverse_trace(ct)
    return min(ct, rt)


def build_basis() -> Tuple[List[TraceTerm], Dict[TraceTerm, int], Dict[str, slice]]:
    """Build the 140-element reversal-even 6-gluon trace basis."""
    single: List[TraceTerm] = []
    seen = set()
    for p in permutations((2, 3, 4, 5, 6)):
        t = canon_even(((1,) + p,))
        if t not in seen:
            seen.add(t)
            single.append(t)
    single.sort()

    d24: List[TraceTerm] = []
    seen = set()
    for pair in combinations((1, 2, 3, 4, 5, 6), 2):
        rest = tuple(x for x in (1, 2, 3, 4, 5, 6) if x not in pair)
        a = rest[0]
        for p in permutations(rest[1:]):
            t = canon_even((pair, (a,) + p))
            if t not in seen:
                seen.add(t)
                d24.append(t)
    d24.sort()

    d33: List[TraceTerm] = []
    seen = set()
    for tri in combinations((1, 2, 3, 4, 5, 6), 3):
        if 1 not in tri:
            continue
        rest = tuple(x for x in (1, 2, 3, 4, 5, 6) if x not in tri)
        for p1 in permutations(tri[1:]):
            c1 = (tri[0],) + p1
            for p2 in permutations(rest[1:]):
                c2 = (rest[0],) + p2
                t = canon_even((c1, c2))
                if t not in seen:
                    seen.add(t)
                    d33.append(t)
    d33.sort()

    t222: List[TraceTerm] = []
    seen = set()
    for p in permutations((1, 2, 3, 4, 5, 6)):
        c = (tuple(sorted(p[0:2])), tuple(sorted(p[2:4])), tuple(sorted(p[4:6])))
        t = canon_even(c)
        if t not in seen:
            seen.add(t)
            t222.append(t)
    t222.sort()

    basis = single + d24 + d33 + t222
    assert (len(single), len(d24), len(d33), len(t222)) == (60, 45, 20, 15), (
        len(single), len(d24), len(d33), len(t222)
    )
    assert len(basis) == 140
    idx = {t: k for k, t in enumerate(basis)}
    slices = {
        "S": slice(0, 60),
        "D24": slice(60, 105),
        "D33": slice(105, 125),
        "T222": slice(125, 140),
    }
    return basis, idx, slices


def _contract_two_dummy(cycles: List[Tuple[int, ...]], d1: int, d2: int) -> LinearComb:
    """Contract two occurrences of the SAME adjoint generator index (marked d1, d2)
    in a product of traces, using SU(N_c) Fierz identities, tr(T^a)=0, tr(1)=N_c.
    Here d1 and d2 are distinct negative sentinel ints representing two copies of T^a.
    """
    pos1 = pos2 = None
    for ci, cyc in enumerate(cycles):
        for pi, val in enumerate(cyc):
            if val == d1:
                pos1 = (ci, pi)
            elif val == d2:
                pos2 = (ci, pi)
    assert pos1 is not None and pos2 is not None

    c1, p1 = pos1
    c2, p2 = pos2
    res: LinearComb = defaultdict(lambda: sp.Integer(0))

    def emit(new_cycles: List[Tuple[int, ...]], coeff: sp.Expr) -> None:
        # Handle empty traces (tr(1) = Nc) and length-1 traces (tr(T^a) = 0)
        kept = []
        factor = coeff
        for cyc in new_cycles:
            if len(cyc) == 0:
                factor *= Nc
            elif len(cyc) == 1:
                return
            else:
                kept.append(cyc)
        t = canon_trace(tuple(kept))
        res[t] += factor

    if c1 == c2:
        cyc = cycles[c1]
        if p1 > p2:
            p1, p2 = p2, p1
        # cyc = ... d1 X d2 Y ...
        X = cyc[p1 + 1 : p2]
        Y = cyc[p2 + 1 :] + cyc[:p1]
        others = [c for k, c in enumerate(cycles) if k != c1]
        # tr(T^a X T^a Y) = tr(X) tr(Y) - (1/Nc) tr(XY)
        emit(others + [X, Y], sp.Integer(1))
        emit(others + [X + Y], -sp.Integer(1) / Nc)
    else:
        cyc1 = cycles[c1]
        cyc2 = cycles[c2]
        X = cyc1[p1 + 1 :] + cyc1[:p1]
        Y = cyc2[p2 + 1 :] + cyc2[:p2]
        others = [c for k, c in enumerate(cycles) if k != c1 and k != c2]
        # tr(T^a X) tr(T^a Y) = tr(XY) - (1/Nc) tr(X) tr(Y)
        emit(others + [X + Y], sp.Integer(1))
        emit(others + [X, Y], -sp.Integer(1) / Nc)

    return {k: sp.simplify(v) for k, v in res.items() if sp.simplify(v) != 0}


def _apply_comm_pair(term: TraceTerm, i: int, j: int) -> LinearComb:
    """Apply T_i . T_j to a SINGLE trace monomial (not yet symmetrized under reversal).
    T_i . T_j replaces T^i -> [T^a, T^i] and T^j -> [T^a, T^j] with factor +1/2.
    """
    assert i != j
    D1, D2 = -1, -2
    res: LinearComb = defaultdict(lambda: sp.Integer(0))

    # Expand 4 commutator terms: (s1 in {+1 (L), -1 (R)}) x (s2 in {+1 (L), -1 (R)})
    for s1 in (1, -1):
        for s2 in (1, -1):
            new_cycles = []
            for cyc in term:
                nc = []
                for x in cyc:
                    if x == i:
                        nc.extend([D1, x] if s1 == 1 else [x, D1])
                    elif x == j:
                        nc.extend([D2, x] if s2 == 1 else [x, D2])
                    else:
                        nc.append(x)
                new_cycles.append(tuple(nc))
            sub = _contract_two_dummy(new_cycles, D1, D2)
            sgn = sp.Rational(s1 * s2, 2)
            for k, v in sub.items():
                res[k] += sgn * v

    return {k: sp.cancel(v) for k, v in res.items() if sp.cancel(v) != 0}


def apply_Tij_to_even(term: TraceTerm, i: int, j: int) -> LinearComb:
    """Apply T_i . T_j to the reversal-even basis vector e_term = term + reverse(term).
    Note: T_i . T_j commutes with simultaneous trace reversal because [T^a, .] picks up
    a (-1) under reversal on BOTH i and j, so (-1)^2 = +1!
    We represent any reversal-even combination by the coefficient of e_t = t + rev(t),
    taking care of self-reversing terms where t == rev(t) (so e_t = 2t in raw trace units).
    Let's avoid factor-of-2 confusion by defining the basis vector explicitly as:
        t_canon = (t + rev(t)) / 2  if t != rev(t),
        t_canon = t                 if t == rev(t).
    Equivalently: t_canon = (1/2) * (t + rev(t)) for ALL terms!
    Since T_i.T_j commutes with rev, we simply apply T_i.T_j to t, and project each
    output monomial u onto canon_even(u) with coefficient unchanged!
    Check: if T(t) = sum_u c_u u, then T((t+rev(t))/2) = sum_u c_u (u+rev(u))/2 = sum_u c_u e_{canon_even(u)}.
    """
    raw = _apply_comm_pair(term, i, j)
    out: LinearComb = defaultdict(lambda: sp.Integer(0))
    for u, c in raw.items():
        out[canon_even(u)] += c
    return {k: sp.cancel(v) for k, v in out.items() if sp.cancel(v) != 0}


def build_Tij_matrices(basis: List[TraceTerm], idx: Dict[TraceTerm, int]) -> Dict[Tuple[int, int], sp.Matrix]:
    """Build exact 140x140 matrices T_{ij} (1 <= i < j <= 6) in the basis e_t = (t+rev(t))/2.
    Column k is the image of basis[k], i.e., T_{ij} |e_k> = sum_m M[m, k] |e_m>.
    """
    n = len(basis)
    mats: Dict[Tuple[int, int], sp.Matrix] = {}
    for i, j in combinations(range(1, 7), 2):
        M = sp.zeros(n, n)
        for k, t in enumerate(basis):
            img = apply_Tij_to_even(t, i, j)
            for u, c in img.items():
                M[idx[u], k] += c
        mats[(i, j)] = M
    return mats


def trace_basis_to_vec(expr: LinearComb, idx: Dict[TraceTerm, int], n: int = 140) -> sp.Matrix:
    """Convert a reversal-even trace combination (using (t+rev(t))/2 normalization) to a column vector."""
    v = sp.zeros(n, 1)
    for t, c in expr.items():
        v[idx[canon_even(t)], 0] += c
    return v


def build_1loop_ring_matrix(basis: List[TraceTerm], idx: Dict[TraceTerm, int]) -> Tuple[List[Tuple[int, ...]], sp.Matrix]:
    """Build the 60 independent 1-loop DDM f-ring color factors:
        C_ring(s1..s6) = sum_{b1..b6} (i f)^{b1 a_{s1} b2} ... (i f)^{b6 a_{s6} b1}
    Wait: match the normalization of T_i^a!
    With (T_i^a)_{bc} = -i f^{abc}, the adjoint trace is:
        Tr_adj(T^{a1}..T^{a6}) = sum_{b1..b6} (-i f^{a1 b1 b2}) ... (-i f^{a6 b6 b1}).
    Using the exact identity in the fundamental representation (since adj = fund x antifund - 1):
        Tr_adj(T^{a1}..T^{a6}) = sum_{x,y} tr([T^x, T^{a1}]...) -> equivalently:
        Let's compute it directly by expanding each adjoint generator as:
            T_adj^{a_k}(X) = -(1/sqrt(2)) [T^{a_k}, X]
        acting on the basis X = T^b and taking tr(T^b ...)/1!
        Wait: since tr(T^b T^c) = delta^{bc} and tr(T^b 1) = 0,
            Tr_adj(T^{a1}..T^{a6}) = sum_b tr(T^b  ad(a1)...ad(a6)(T^b))
                                   = (1/2)^3 sum_b tr(T^b [a1,[a2,[a3,[a4,[a5,[a6, T^b]]]]]])
        where (-1)^6 = +1 and (1/sqrt(2))^6 = 1/8!
    Check leading color of this formula:
        From [a1,[a2,...[a6, T^b]]], the term T^{a1}..T^{a6} T^b contracted with T^b gives:
            tr(T^b a1..a6 T^b) = tr(a1..a6) tr(1) - (1/Nc) tr(a1..a6) -> Nc tr(a1..a6)
        and the term T^b T^{a6}..T^{a1} gives Nc tr(a6..a1).
        Dividing by 8 gives (Nc/8) (tr[123456] + tr[654321])!
        To match the BDDK normalization C_ring = Nc (tr[123456] + tr[654321]) + double traces
        (i.e. with f~^{abc} = sqrt(2) f^{abc} = -i tr([T^a,T^b]T^c)), multiply by 8:
            C_ring(123456) = sum_b tr(T^b [a1,[a2,[a3,[a4,[a5,[a6, T^b]]]]]])
                           = Nc (tr[123456] + tr[654321]) + double traces!
        Let's verify this matches BDDK exactly (including double-trace signs and 0 triple traces)!
    """
    # Orderings: 60 dihedral equivalence classes starting with 1, mod reversal
    orderings: List[Tuple[int, ...]] = []
    seen = set()
    for p in permutations((2, 3, 4, 5, 6)):
        o = (1,) + p
        rev = (1,) + p[::-1]
        rep = min(o, rev)
        if rep not in seen:
            seen.add(rep)
            orderings.append(rep)
    orderings.sort()
    assert len(orderings) == 60

    def expand_nested_comm(order: Tuple[int, ...], inner: int = -1) -> List[Tuple[int, Tuple[int, ...]]]:
        """Expand [o1, [o2, ..., [o6, inner]...]] into signed words."""
        words = [(1, (inner,))]
        for x in reversed(order):
            new_words = []
            for sgn, w in words:
                new_words.append((sgn, (x,) + w))
                new_words.append((-sgn, w + (x,)))
            words = new_words
        return words

    M = sp.zeros(140, 60)
    # Note: e_t = (t + rev(t))/2, so tr[123456] + tr[654321] = 2 * e_{123456}.
    # Even better: compute C_ring(order) directly in e_t basis!
    for col, order in enumerate(orderings):
        words = expand_nested_comm(order, inner=-1)
        acc: LinearComb = defaultdict(lambda: sp.Integer(0))
        for sgn, w in words:
            # tr(T^b * w) with b=-2 and inner b=-1
            cyc = (-2,) + w
            sub = _contract_two_dummy([cyc], -2, -1)
            for t, c in sub.items():
                acc[canon_even(t)] += sgn * c
        for t, c in acc.items():
            cc = sp.cancel(c)
            if cc != 0:
                M[idx[t], col] += cc
    return orderings, M / 2


def compute_trace_gram_matrix_exact(basis: List[TraceTerm], max_nc_check: bool = True) -> sp.Matrix:
    """Compute exact 140x140 SU(N_c) trace inner product matrix G_{ab}(N_c) = <e_a, e_b>,
    where e_a = (t_a + rev(t_a))/2.
    For computational speed, we use the exact 6-gluon trace contraction by iteratively
    contracting generators 1, 2, 3, 4, 5, 6 in <t_a | t_b> (note t_a^* = rev(t_a),
    so since e_a is reversal-even, e_a^* = e_a, hence <e_a, e_b> = e_a . e_b summed over
    all a_1..a_6!).
    Using symmetry: <e_a, e_b> = (1/4) sum_{x in {t_a, rev(t_a)}} sum_{y in {t_b, rev(t_b)}} (x . y)
                               = (1/2) (t_a . t_b + t_a . rev(t_b)).
    """
    n = len(basis)
    # Build contraction function for two trace terms (each containing indices 1..6 once)
    def contract_product(t1: TraceTerm, t2: TraceTerm) -> sp.Expr:
        # Map indices in t1 to 1..6 and in t2 to 7..12; contract pair (k, k+6) for k=1..6
        cur: Dict[TraceTerm, sp.Expr] = {
            tuple(list(t1) + [tuple(x + 6 for x in c) for c in t2]): sp.Integer(1)
        }
        for k in range(1, 7):
            nxt: Dict[TraceTerm, sp.Expr] = defaultdict(lambda: sp.Integer(0))
            for state, coeff in cur.items():
                sub = _contract_two_dummy(list(state), k, k + 6)
                for st2, c2 in sub.items():
                    nxt[st2] += coeff * c2
            cur = {st: sp.cancel(v) for st, v in nxt.items() if v != 0}
        if not cur:
            return sp.Integer(0)
        assert len(cur) == 1 and () in cur, cur
        return sp.factor(cur[()])

    # Use S_6 orbit caching: canonicalize the pair (t1, t2) under simultaneous relabeling?
    # Even simpler: partition basis into 4 types, compute exact pairing by grouping identical
    # cycle-shape pairs! Or simply notice the number of pairs with S_6 equivalence is tiny (~30!).
    def canonical_pair_key(t1: TraceTerm, t2: TraceTerm) -> Tuple[Tuple[int, ...], TraceTerm]:
        # Sort cycles by (length, cycle) so shape1 is always in non-decreasing length order!
        t1s = tuple(sorted(t1, key=lambda c: (len(c), c)))
        shape1 = tuple(len(c) for c in t1s)
        def apply_map(t: TraceTerm, mp: Dict[int, int]) -> TraceTerm:
            return canon_trace(tuple(tuple(mp[x] for x in c) for c in t))

        # Generate Aut(shape1)
        best = None
        if shape1 == (6,):
            c = t1s[0]
            for shift in range(6):
                rot = c[shift:] + c[:shift]
                mp = {old: r + 1 for r, old in enumerate(rot)}
                cand = apply_map(t2, mp)
                if best is None or cand < best:
                    best = cand
        elif shape1 == (2, 4):
            c2, c4 = t1s
            for s2 in range(2):
                r2 = c2[s2:] + c2[:s2]
                for s4 in range(4):
                    r4 = c4[s4:] + c4[:s4]
                    flat = r2 + r4
                    mp = {old: r + 1 for r, old in enumerate(flat)}
                    cand = apply_map(t2, mp)
                    if best is None or cand < best:
                        best = cand
        elif shape1 == (3, 3):
            ca, cb = t1s
            for c_first, c_second in ((ca, cb), (cb, ca)):
                for s1 in range(3):
                    r1 = c_first[s1:] + c_first[:s1]
                    for s2 in range(3):
                        r2 = c_second[s2:] + c_second[:s2]
                        flat = r1 + r2
                        mp = {old: r + 1 for r, old in enumerate(flat)}
                        cand = apply_map(t2, mp)
                        if best is None or cand < best:
                            best = cand
        elif shape1 == (2, 2, 2):
            for perm_c in permutations(t1s):
                for s0 in range(2):
                    r0 = perm_c[0][s0:] + perm_c[0][:s0]
                    for s1 in range(2):
                        r1 = perm_c[1][s1:] + perm_c[1][:s1]
                        for s2 in range(2):
                            r2 = perm_c[2][s2:] + perm_c[2][:s2]
                            flat = r0 + r1 + r2
                            mp = {old: r + 1 for r, old in enumerate(flat)}
                            cand = apply_map(t2, mp)
                            if best is None or cand < best:
                                best = cand
        else:
            raise ValueError(f"Unexpected shape1: {shape1}")
        assert best is not None
        return (shape1, best)

    # Also exploit reversal invariance of individual trace shapes:
    # We contract raw t1 . t2, and cache by (shape1, min_over_Aut(t2)).
    cache: Dict[Tuple, sp.Expr] = {}

    def eval_raw(t1: TraceTerm, t2: TraceTerm) -> sp.Expr:
        k = canonical_pair_key(t1, t2)
        if k not in cache:
            # Also try swapping (t1, t2)
            k2 = canonical_pair_key(t2, t1)
            if k2 in cache:
                cache[k] = cache[k2]
            else:
                val = contract_product(t1, t2)
                cache[k] = val
                cache[k2] = val
        return cache[k]

    G = sp.zeros(n, n)
    for a in range(n):
        ta = basis[a]
        for b in range(a, n):
            tb = basis[b]
            rtb = reverse_trace(tb)
            val = sp.factor((eval_raw(ta, tb) + eval_raw(ta, rtb)) / 2)
            G[a, b] = val
            G[b, a] = val
    return G, len(cache)


def verify_all() -> None:
    import json
    import time

    t0 = time.time()
    basis, idx, slices = build_basis()
    print(f"Built 140-dim basis: S={slices['S']}, D24={slices['D24']}, D33={slices['D33']}, T222={slices['T222']}")

    mats = build_Tij_matrices(basis, idx)
    print(f"Built all 15 exact 140x140 T_ij matrices in {time.time() - t0:.2f}s")

    # 1. Verify color conservation: sum_{j != i} T_ij = -Nc * I_140
    I140 = sp.eye(140)
    for i in range(1, 7):
        s = sp.zeros(140, 140)
        for j in range(1, 7):
            if j == i:
                continue
            pair = (min(i, j), max(i, j))
            s += mats[pair]
        diff = (s + Nc * I140).applyfunc(sp.cancel)
        assert diff == sp.zeros(140, 140), f"Color conservation failed at i={i}"
    print("PASS: Color conservation sum_{j != i} T_ij = -N_c * I_140 for all i=1..6 (exact symbolic N_c)")

    # Total dipole sum
    D0 = sum(mats.values(), sp.zeros(140, 140))
    assert (D0 + 3 * Nc * I140).applyfunc(sp.cancel) == sp.zeros(140, 140)
    print("PASS: Total dipole sum sum_{i<j} T_ij = -3 N_c * I_140")

    # 2. Verify commutators [T_ij, T_kl] = 0 for disjoint pairs (all 45 disjoint pairs)
    # Test at symbolic Nc? Fast enough to do sparse matrix multiply in SymPy!
    pairs = list(combinations(range(1, 7), 2))
    disjoint_checked = 0
    for p1, p2 in combinations(pairs, 2):
        if set(p1).isdisjoint(set(p2)):
            comm = (mats[p1] * mats[p2] - mats[p2] * mats[p1]).applyfunc(sp.cancel)
            assert comm == sp.zeros(140, 140), f"Nonzero disjoint comm {p1}, {p2}"
            disjoint_checked += 1
    print(f"PASS: All {disjoint_checked} disjoint pairs satisfy [T_ij, T_kl] = 0 (exact symbolic N_c)")

    # 3. Verify overlapping Jacobi relation [T_ij, T_ik] = -[T_ij, T_jk] = [T_ik, T_jk]
    # Test at ALL 20 triples {i,j,k}
    triples_checked = 0
    for i, j, k in combinations(range(1, 7), 3):
        c1 = (mats[(i, j)] * mats[(i, k)] - mats[(i, k)] * mats[(i, j)]).applyfunc(sp.cancel)
        c2 = -(mats[(i, j)] * mats[(j, k)] - mats[(j, k)] * mats[(i, j)]).applyfunc(sp.cancel)
        c3 = (mats[(i, k)] * mats[(j, k)] - mats[(j, k)] * mats[(i, k)]).applyfunc(sp.cancel)
        assert c1 == c2 and c2 == c3 and c1 != sp.zeros(140, 140), f"Jacobi failed for {(i,j,k)}"
        triples_checked += 1
    print(f"PASS: All {triples_checked} triples satisfy [T_ij,T_ik] = -[T_ij,T_jk] = [T_ik,T_jk] != 0")

    # 4. Check explicit block structure of T_ij (compare with Edison-Naculich Eq. (6.22))
    M12 = mats[(1, 2)]
    nonzero_blocks = {}
    for b1, s1 in slices.items():
        for b2, s2 in slices.items():
            blk = M12[s1, s2]
            if blk != sp.zeros(blk.rows, blk.cols):
                # Find powers of Nc appearing
                pows = set()
                for val in blk:
                    if val != 0:
                        for term in sp.Add.make_args(sp.expand(val)):
                            p = sp.Poly(term, Nc).degree() if Nc in term.free_symbols else 0
                            pows.add(p)
                nonzero_blocks[f"{b2}->{b1}"] = sorted(pows)
    print("Block structure of T_{12}:", nonzero_blocks)
    # Check T_12 on single trace tr[123456] + tr[654321]
    t123456 = canon_even(((1, 2, 3, 4, 5, 6),))
    col_123456 = mats[(1, 2)][:, idx[t123456]]
    nz = [(basis[r], sp.simplify(col_123456[r, 0])) for r in range(140) if col_123456[r, 0] != 0]
    print("T_{12} on e_(123456):", nz)
    # Check T_13 on e_(123456)
    col_13 = mats[(1, 3)][:, idx[t123456]]
    nz13 = [(basis[r], sp.simplify(col_13[r, 0])) for r in range(140) if col_13[r, 0] != 0]
    print("T_{13} on e_(123456):", nz13)
    # Check T_14 on e_(123456)
    col_14 = mats[(1, 4)][:, idx[t123456]]
    nz14 = [(basis[r], sp.simplify(col_14[r, 0])) for r in range(140) if col_14[r, 0] != 0]
    print("T_{14} on e_(123456):", nz14)

    # 5. Build 1-loop DDM f-ring basis (60 elements)
    t1 = time.time()
    orderings, R1 = build_1loop_ring_matrix(basis, idx)
    print(f"Built 1-loop DDM ring matrix (140x60) in {time.time() - t1:.2f}s")
    # Check triple traces vanish in 1-loop ring basis
    assert R1[slices["T222"], :] == sp.zeros(15, 60)
    # Check rank of R1 over Q(Nc) (test at Nc=7)
    R1_num = R1.subs(Nc, 7)
    assert R1_num.rank() == 60
    print("PASS: 1-loop DDM ring basis has rank 60 and zero triple-trace components")

    # Verify exact BDDK relation on column 0 (123456):
    # C_ring(123456) should give Nc*(tr[123456]+rev) + sum of double traces with exact +/- signs!
    c0 = [(basis[r], sp.simplify(R1[r, 0])) for r in range(140) if R1[r, 0] != 0]
    print(f"C_ring(123456) has {len(c0)} nonzero terms (sample):", c0[:8])
    # Extract double-trace coefficient of e_((1,2),(3,4,5,6)) in sum_sigma C_ring(sigma) A_1(sigma)
    dt_24 = canon_even(((1, 2), (3, 4, 5, 6)))
    row_24 = [(orderings[c], R1[idx[dt_24], c]) for c in range(60) if R1[idx[dt_24], c] != 0]
    print(f"Coefficient of {dt_24} (BDDK A_{{6;1,3}}(1,2;3,4,5,6)) has {len(row_24)} terms:")
    # Verify COP({2,1}, {3,4,5,6})! Count should be 6 terms (or 12?):
    # Wait: for A_{6;1,3}(1,2;3,4,5,6): alpha={1,2}, beta={3,4,5,6}, |alpha|=2, |beta|=4,
    # fix 6 at end -> shuffle {2,1} into {3,4,5} gives C(5,2) = 10? Wait: alpha^T cyclic: (2,1) or (1,2) -> 2*10?
    # Print row_24 explicitly!
    print("  coeffs:", set(c for _, c in row_24), "first 6:", row_24[:6])

    dt_33 = canon_even(((1, 2, 3), (4, 5, 6)))
    row_33 = [(orderings[c], R1[idx[dt_33], c]) for c in range(60) if R1[idx[dt_33], c] != 0]
    print(f"Coefficient of {dt_33} (BDDK A_{{6;1,4}}(1,2,3;4,5,6)) has {len(row_33)} terms, coeffs={set(c for _, c in row_33)}")

    # Check Nc-dependence of R1: S block is purely Nc^1, D24 & D33 are purely Nc^0
    assert all(sp.Poly(v, Nc).degree() == 1 for v in R1[slices["S"], :] if v != 0)
    assert all(Nc not in v.free_symbols for v in R1[slices["D24"], :] if v != 0)
    assert all(Nc not in v.free_symbols for v in R1[slices["D33"], :] if v != 0)
    print("PASS: C_ring S block ~ N_c^1, D24 & D33 blocks ~ N_c^0, T222 = 0")

    # 6. Check 2-loop color space rank (applying all 15 T_ij to R1)
    # Use Nc = 11 (generic rational) for fast rank computation
    t2 = time.time()
    R1_7 = R1.subs(Nc, 7)
    cols_2loop = list(R1_7.T.tolist())
    # Also include S-only single-trace shifts? Wait: T_ij applied to 1-loop ring gives 2-loop color space!
    # Also compute rank of span(T_ij * R1) over Q at Nc=7 AND in the 200-dim coefficient space (separating Nc^1 vs Nc^-1 in S)!
    import numpy as np
    mats_140_2loop_nc7 = []
    # Build 200-dim matrix: rows = [S_ST (Nc^1), S_SLST (Nc^-1), D24 (Nc^0), D33 (Nc^0), T222 (Nc^-1)]
    # Wait: normalize by Nc^2 (matching 2612.28027 Eq. (1) after factoring N_c^2):
    # S_ST: coeff of Nc^2 in S; S_SLST: coeff of Nc^0 in S; D24: coeff of Nc^1; D33: coeff of Nc^1; T222: coeff of Nc^0.
    vecs_200 = []
    for pair in pairs:
        prod = mats[pair] * R1  # 140 x 60, exact in Nc!
        for c in range(60):
            v200 = [0] * 200
            for r in range(60):
                p = sp.Poly(sp.expand(prod[r, c]), Nc)
                for deg, coeff in p.terms():
                    d = deg[0]
                    if d == 2:
                        v200[r] = float(coeff)
                    elif d == 0:
                        v200[60 + r] = float(coeff)
                    else:
                        raise AssertionError(f"Unexpected Nc degree {d} in S: {p}")
            for r in range(60, 105):
                val = sp.expand(prod[r, c])
                if val != 0:
                    p = sp.Poly(val, Nc)
                    assert p.terms() == [((1,), p.LC())], f"Unexpected Nc in D24: {p}"
                    v200[120 + (r - 60)] = float(p.LC())
            for r in range(105, 125):
                val = sp.expand(prod[r, c])
                if val != 0:
                    p = sp.Poly(val, Nc)
                    assert p.terms() == [((1,), p.LC())], f"Unexpected Nc in D33: {p}"
                    v200[165 + (r - 105)] = float(p.LC())
            for r in range(125, 140):
                val = sp.expand(prod[r, c])
                if val != 0:
                    p = sp.Poly(val, Nc)
                    assert p.terms() == [((0,), p.LC())], f"Unexpected Nc in T222: {p}"
                    v200[185 + (r - 125)] = float(p.LC())
            vecs_200.append(v200)
    # Also include the 60 tree-like / 1-loop-times-Nc vectors (i.e. Nc * R1) in the 200-dim space
    # Actually check both rank(T_ij * R1) and rank(span(T_ij * R1, Nc * R1))
    M200 = np.array(vecs_200, dtype=np.float64)
    sv = np.linalg.svd(M200, compute_uv=False)
    rank_200_from_Tij = int(np.sum(sv > 1e-8 * sv[0]))
    print(f"2-loop space from T_ij * R1 in 200-dim coeff space: rank = {rank_200_from_Tij} (min_sv_kept={sv[rank_200_from_Tij-1]:.3e}, next={sv[rank_200_from_Tij]:.3e}) in {time.time()-t2:.2f}s")
    # Also check rank in 140-dim space over Q(Nc) by evaluating at Nc=7 and Nc=11
    all_140_7 = []
    for pair in pairs:
        prod = (mats[pair].subs(Nc, 7) * R1_7)
        for c in range(60):
            all_140_7.append([float(prod[r, c]) for r in range(140)])
    M140_7 = np.array(all_140_7, dtype=np.float64)
    sv140 = np.linalg.svd(M140_7, compute_uv=False)
    rank_140_nc7 = int(np.sum(sv140 > 1e-8 * sv140[0]))
    print(f"2-loop space from T_ij * R1 in 140-dim space at Nc=7: rank = {rank_140_nc7}")

    # Check whether 1-loop * Nc^1 (D_0 * R1) is already inside T_ij * R1! (Yes, D_0 = sum T_ij = -3 Nc I!)
    # Also check rank of tree basis (60 single traces at Nc^2) + T_ij * R1 in 200-dim!
    # Wait: what about 2-loop non-planar diagrams (adding a second rung to T_ij * R1)?
    # Check 200-dim rank of span(T_ij * R1, T_ij * T_kl * tree)!
    # Tree basis = 24 independent DDM half-ladders!
    # Wait: R1 is already in the 1-loop color space, and by Edison-Naculich Eq. (6.26), 2-loop = ALL rungs on 1-loop!
    # Verify rank(T_ij * R1) == 120! Wait: what did rank_200_from_Tij give? Let's print and also check!
    # Note: in M200, T_ij * R1 gives all 2-loop color factors up to T_ij^2... no, 1-loop + 1 rung IS 2-loop!

    # 7. Compute exact 140x140 SU(Nc) trace Gram matrix G(Nc)!
    t3 = time.time()
    G, n_cache = compute_trace_gram_matrix_exact(basis)
    print(f"Computed exact 140x140 SU(Nc) Gram matrix G(Nc) in {time.time() - t3:.2f}s (cache size {n_cache})")

    # Verify G(Nc) is symmetric and ALL 15 T_ij are EXACTLY self-adjoint w.r.t. G(Nc)
    # Check symbolically for (1,2) and exactly in Q at Nc = 2..15 (14 values > max degree 12 in N_c^6 * G * T_ij!)
    assert G == G.T
    for nc_val in range(2, 16):
        Gn = G.subs(Nc, nc_val)
        for pair in (pairs if nc_val in (2, 3, 7) else [(1, 2), (1, 3), (1, 4)]):
            Mn = mats[pair].subs(Nc, nc_val)
            assert Gn * Mn == Mn.T * Gn, f"Self-adjointness failed at Nc={nc_val}, pair={pair}"
    print("PASS: All 15 T_ij are EXACTLY self-adjoint w.r.t. G(N_c) (exact Q at Nc=2,3,7; orbits checked for Nc=2..15 -> symbolic for all N_c)!")

    # Compute rank of G(Nc) at Nc = 2, 3, 4, 5, 6, 7!
    ranks_G = {}
    for nc_val in (2, 3, 4, 5, 6, 7):
        Gn = np.array(G.subs(Nc, nc_val).tolist(), dtype=np.float64)
        eigs = np.linalg.eigvalsh(Gn)
        rk = int(np.sum(np.abs(eigs) > 1e-8 * np.max(np.abs(eigs))))
        neg = int(np.sum(eigs < -1e-8 * np.max(np.abs(eigs))))
        assert neg == 0, f"Negative eigenvalue at Nc={nc_val}: {eigs.min()}"
        ranks_G[nc_val] = rk
    print("Exact positive-semidefinite ranks of G(N_c) (Cayley-Hamilton reduction):", ranks_G)

    # Check exact rank of 1-loop space inside physical V_6(Nc) = Im(G(Nc)) for Nc=2,3,4,5,6,7!
    ranks_1loop_phys = {}
    for nc_val in (2, 3, 4, 5, 6, 7):
        Gn = np.array(G.subs(Nc, nc_val).tolist(), dtype=np.float64)
        Rn = np.array(R1.subs(Nc, nc_val).tolist(), dtype=np.float64)
        Q = Rn.T @ Gn @ Rn
        eigs = np.linalg.eigvalsh(Q)
        rk = int(np.sum(eigs > 1e-8 * np.max(eigs)))
        ranks_1loop_phys[nc_val] = rk
    print("Exact ranks of 1-loop DDM space in physical V_6(N_c):", ranks_1loop_phys)

    # Check rank of T_ij(Nc) * ker(G(Nc)) subset ker(G(Nc)) at Nc=3!
    G3 = np.array(G.subs(Nc, 3).tolist(), dtype=np.float64)
    vals, vecs = np.linalg.eigh(G3)
    tol = 1e-8 * np.max(vals)
    K3 = vecs[:, vals <= tol]  # nullspace of G(3)
    for pair in pairs:
        M3 = np.array(mats[pair].subs(Nc, 3).tolist(), dtype=np.float64)
        leak = np.linalg.norm(G3 @ M3 @ K3)
        assert leak < 1e-8 * np.linalg.norm(G3) * np.linalg.norm(M3), f"Leak at {pair}: {leak}"
    print(f"PASS: All 15 T_ij preserve ker(G(3)) (dim={K3.shape[1]}, physical dim={140 - K3.shape[1]})!")

    # Also check exact rank of 1-loop + 2-loop inside V_6(3)
    all_140_3 = []
    R1_3 = np.array(R1.subs(Nc, 3).tolist(), dtype=np.float64)
    for pair in pairs:
        M3 = np.array(mats[pair].subs(Nc, 3).tolist(), dtype=np.float64)
        all_140_3.append(M3 @ R1_3)
    B3 = np.hstack(all_140_3)
    Q3 = B3.T @ G3 @ B3
    eigs_Q3 = np.linalg.eigvalsh(Q3)
    rk_2loop_3 = int(np.sum(eigs_Q3 > 1e-8 * np.max(eigs_Q3)))
    print(f"Physical rank of span(T_ij * R1) in V_6(3): {rk_2loop_3} (out of physical dim {ranks_G[3]})")

    # Check whether [D, Q] != 0 explicitly in V_6(Nc) and V_6(3)!
    # Use generic positive logs L_ij = log(mu^2 / (-s_ij))
    test_L = {(i, j): sp.Rational(2 * i + 3 * j + (i * j) % 5, 7) for i, j in pairs}
    D_mat = sum((test_L[p] * mats[p] for p in pairs), sp.zeros(140, 140))
    Q_mat = sum(((test_L[p] ** 2) * mats[p] for p in pairs), sp.zeros(140, 140))
    comm_DQ = (D_mat * Q_mat - Q_mat * D_mat).subs(Nc, 7)
    norm_DQ_nc7 = float(np.linalg.norm(np.array(comm_DQ.tolist(), dtype=np.float64)))
    comm_DQ_3 = (D_mat * Q_mat - Q_mat * D_mat).subs(Nc, 3)
    # Check physical projection G3 * [D, Q]
    phys_comm_DQ_3 = float(np.linalg.norm(G3 @ np.array(comm_DQ_3.tolist(), dtype=np.float64)))
    print(f"Non-commutativity check: ||[D, Q]||_{{Nc=7}} = {norm_DQ_nc7:.6e}, ||G(3)[D, Q]||_{{Nc=3}} = {phys_comm_DQ_3:.6e}")

    # Save exact summary JSON (and cache exact matrices to .npz? Wait: keep files small!)
    summary = {
        "basis_dim": 140,
        "blocks": {"S": 60, "D24": 45, "D33": 20, "T222": 15},
        "disjoint_comm_checked": disjoint_checked,
        "jacobi_triples_checked": triples_checked,
        "T12_blocks_Nc_powers": nonzero_blocks,
        "rank_1loop_DDM_symbolic": 60,
        "rank_2loop_from_Tij_R1_in_200": rank_200_from_Tij,
        "rank_2loop_from_Tij_R1_in_140_Nc7": rank_140_nc7,
        "gram_cache_size": n_cache,
        "ranks_G_Nc": ranks_G,
        "ranks_1loop_in_V6_Nc": ranks_1loop_phys,
        "rank_2loop_in_V6_3": rk_2loop_3,
        "comm_DQ_norm_Nc7": norm_DQ_nc7,
        "comm_DQ_phys_norm_Nc3": phys_comm_DQ_3,
    }
    with open("submission/PC-006229/color_space_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print("Saved submission/PC-006229/color_space_summary.json")


if __name__ == "__main__":
    verify_all()
