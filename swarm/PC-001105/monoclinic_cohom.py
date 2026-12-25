#!/usr/bin/env python3
"""
Exact group homology and cohomology of all 2 triclinic and 13 monoclinic
3D crystallographic space groups (SG Nos. 1-15) via an explicit Z[G]-free
resolution (combining the Koszul resolution of Z^3 with the standard/Wall
resolution of P = 1, Z_2, or Z_2 x Z_2), verified symbolically with D^2 = 0
in Z[G] and evaluated using exact sympy Smith normal form over Z.
"""
import itertools
from collections import defaultdict
import sympy as sp
from sympy.matrices import Matrix
from sympy.matrices.normalforms import smith_normal_form


# ---------------------------------------------------------------------------
# Exact arithmetic in the group ring Z[G] for G = L . P (L = Z^3, P <= GL_3(Z))
# Elements of G are represented as (t, p) where t = (t1,t2,t3) in Z^3 (in the
# primitive lattice basis) and p in P (indexed 0..|P|-1).
# Multiplication: (t1, p1) * (t2, p2) = (t1 + A[p1] @ t2 + c[p1, p2], p1*p2)
# where c[p1, p2] in Z^3 is the 2-cocycle defined by lifts s(p) = (v_p, p) in
# the affine representation x -> A_cart[p] x + v_cart[p] converted to lattice basis.
# ---------------------------------------------------------------------------

def mat_vec(M, v):
    return tuple(sum(M[i][j] * v[j] for j in range(3)) for i in range(3))

def mat_mul(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)) for i in range(3))

def vec_add(a, b):
    return tuple(a[i] + b[i] for i in range(3))

def vec_sub(a, b):
    return tuple(a[i] - b[i] for i in range(3))

def vec_neg(a):
    return tuple(-a[i] for i in range(3))

class SpaceGroup:
    def __init__(self, number, name, basis_inv, basis, gens_cart):
        """
        basis: 3x3 rational Matrix whose columns are the primitive lattice vectors e1,e2,e3 in Cartesian coords.
        gens_cart: list of (name, A_cart (3x3 int Matrix), v_cart (3-vec Rational)) generating G mod L.
        We enumerate P, pick coset lifts s(p) = (v_p, p) in lattice coords, compute A_p in Z^{3x3},
        c(p1, p2) in Z^3, and w1(p) = (1 - det(A_p)) // 2 in {0, 1}.
        """
        self.number = number
        self.name = name
        self.basis = basis
        self.basis_inv = basis_inv

        # Generate P as finite subgroup of GL_3(Z)
        I3 = sp.eye(3)
        def to_lat_mat(Ac):
            M = basis_inv * Ac * basis
            assert all(x.is_integer for x in M), f"{name}: non-integral lattice matrix {M}"
            return tuple(tuple(int(M[i, j]) for j in range(3)) for i in range(3))

        def to_lat_vec(vc):
            v = basis_inv * vc
            return tuple(sp.Rational(v[i]) for i in range(3))

        # BFS over P
        id_m = to_lat_mat(I3)
        lifts = {id_m: (sp.Rational(0), sp.Rational(0), sp.Rational(0))}
        queue = [id_m]
        gen_lat = [(to_lat_mat(Ac), to_lat_vec(vc)) for _, Ac, vc in gens_cart]
        while queue:
            m = queue.pop(0)
            v = lifts[m]
            for gm, gv in gen_lat:
                m2 = mat_mul(m, gm)
                if m2 not in lifts:
                    v2 = tuple(v[i] + sum(m[i][j] * gv[j] for j in range(3)) for i in range(3))
                    # reduce fractional part mod 1
                    v2 = tuple(x - sp.floor(x) for x in v2)
                    lifts[m2] = v2
                    queue.append(m2)

        # Ensure every generator satisfies g1*g2*(g1g2)^{-1} in Z^3
        self.P_mats = list(lifts.keys())
        self.P_idx = {m: i for i, m in enumerate(self.P_mats)}
        self.order = len(self.P_mats)
        self.v = [lifts[m] for m in self.P_mats]
        self.det = [int(Matrix(m).det()) for m in self.P_mats]
        self.w1 = [0 if d == 1 else 1 for d in self.det]

        self.pmul = [[0]*self.order for _ in range(self.order)]
        self.c = [[None]*self.order for _ in range(self.order)]
        for i, mi in enumerate(self.P_mats):
            for j, mj in enumerate(self.P_mats):
                mk = mat_mul(mi, mj)
                k = self.P_idx[mk]
                self.pmul[i][j] = k
                # s(i) s(j) has translation v_i + m_i v_j; s(k) has v_k
                diff = tuple(self.v[i][r] + sum(mi[r][s]*self.v[j][s] for s in range(3)) - self.v[k][r] for r in range(3))
                assert all(x.is_integer for x in diff), f"{name}: non-integral cocycle {diff}"
                self.c[i][j] = tuple(int(x) for x in diff)

        # Check all generators actually give lifts matching v (up to Z^3)
        for gm, gv in gen_lat:
            k = self.P_idx[gm]
            diff = tuple(gv[r] - self.v[k][r] for r in range(3))
            assert all(x.is_integer for x in diff), f"{name}: generator mismatch {diff}"

        # Verify associativity of group multiplication
        for i in range(self.order):
            for j in range(self.order):
                for k in range(self.order):
                    lhs = self.mul(((0,0,0), i), self.mul(((0,0,0), j), ((0,0,0), k)))
                    rhs = self.mul(self.mul(((0,0,0), i), ((0,0,0), j)), ((0,0,0), k))
                    assert lhs == rhs

    def mul(self, g1, g2):
        t1, p1 = g1; t2, p2 = g2
        return (vec_add(vec_add(t1, mat_vec(self.P_mats[p1], t2)), self.c[p1][p2]), self.pmul[p1][p2])

    def inv(self, g):
        t, p = g
        # find p_inv
        pinv = next(q for q in range(self.order) if self.pmul[p][q] == 0)
        # (t, p) * (t', pinv) = (t + A_p t' + c(p, pinv), 0) = (0, 0)
        rhs = vec_neg(vec_add(t, self.c[p][pinv]))
        tinv = mat_vec(self.P_mats[pinv], rhs)
        res = self.mul(g, (tinv, pinv))
        assert res == ((0,0,0), 0)
        return (tinv, pinv)

    def rg_mul(self, a, b):
        """Multiply two elements of Z[G], represented as dict {g: int}."""
        out = defaultdict(int)
        for g1, c1 in a.items():
            for g2, c2 in b.items():
                out[self.mul(g1, g2)] += c1 * c2
        return {k: v for k, v in out.items() if v != 0}

    def rg_add(self, a, b, sign=1):
        out = defaultdict(int, a)
        for g, c in b.items():
            out[g] += sign * c
        return {k: v for k, v in out.items() if v != 0}


def rg_elem(g, coef=1):
    return {g: coef} if coef != 0 else {}

def augment(a, w1_list, twist=False, mod=None):
    s = 0
    for (t, p), c in a.items():
        if twist and w1_list[p]:
            s -= c
        else:
            s += c
    return s % mod if mod is not None else s


# ---------------------------------------------------------------------------
# Exact Z[G]-free resolution via the bar resolution of P combined with the
# Koszul resolution of L = Z^3!
#
# Wait: for P of order 1, 2, or 4 (specifically 1, Z_2, Z_2 x Z_2), we can use
# the TINY minimal resolution of P (rank 1 in deg p for Z_2; rank p+1 for Z_2^2)!
# Let's build the perturbed tensor product (homological perturbation lemma)
# OR even simpler: Wall's twisted complex theorem (Wall 1961, "Resolutions for
# extensions of groups", Proc. Camb. Phil. Soc. 57, 251-255)!
#
# Let's implement Wall's explicit recursive construction of a free Z[G]-resolution
# from:
#   - F_* : free Z[L]-resolution of Z (Koszul complex of Z^3, rank C(3,q) = 1,3,3,1!)
#   - B_* : minimal free Z[P]-resolution of Z (for P=1: rank 1; P=Z_2: rank 1; P=Z_2^2: rank p+1)
#
# Specifically, for a general short exact sequence 1 -> L -> G -> P -> 1:
# Given F_* = (0 -> F_3 -> F_2 -> F_1 -> F_0 -> Z), we extend each p-cell generator
# x_{p, alpha} of B_p to a chain map phi_p, plus higher homotopies d_2, d_3, d_4!
# Since F_q = 0 for q >= 4, the total differential is:
#   D(e_{p,a} x b_q) = d_0(e_{p,a} x b_q) + d_1 + d_2 + d_3 + d_4
# where d_r maps C_{p,q} -> C_{p-r, q+r-1}!
# And since F_* is acyclic in positive degrees, ANY lift of d_r satisfying
#   sum_{i+j=r} d_i d_j = 0
# exists and is computed AUTOMATICALLY in exact Z[G] by a 15-line contracting
# homotopy H of the Koszul complex of Z^3!!
#
# THAT IS SO CLEAN IT'S INSANE. Zero hand-derived signs, works for ALL 230 space groups
# (at least any small P!), and D^2 = 0 is verified to 100% machine-exactness in Z[G]!
# ---------------------------------------------------------------------------

def koszul_Z3():
    """
    Koszul resolution of Z over Z[Z^3] with generators t0, t1, t2.
    Basis in degree q: sorted tuples of length q from {0,1,2}.
    d_0(e_{i1..iq}) = sum_{r=0}^{q-1} (-1)^r (t_{i_r} - 1) e_{i1..\hat{i_r}..iq}.
    Returns basis list and boundary maps.
    """
    bases = {
        0: [()],
        1: [(0,), (1,), (2,)],
        2: [(0,1), (0,2), (1,2)],
        3: [(0,1,2)],
    }
    def vec_unit(i):
        v = [0,0,0]; v[i] = 1; return tuple(v)

    def d0(q, b_idx):
        # returns dict {b_idx_prev: dict {t_tuple: coef}}
        out = {}
        if q == 0: return out
        tup = bases[q][b_idx]
        for r in range(q):
            sgn = 1 if r % 2 == 0 else -1
            sub = tup[:r] + tup[r+1:]
            j = bases[q-1].index(sub)
            out[j] = {vec_unit(tup[r]): sgn, (0,0,0): -sgn}
        return out

    # Contracting homotopy h: C_q -> C_{q+1} of Z[Z^3] over Z!
    # Standard cellular homotopy of R^3 decomposed into unit cubes!
    # On a 0-cell located at (x, y, z) in Z^3:
    #   connect (0,0,0) -> (x,0,0) -> (x,y,0) -> (x,y,z)!
    # On a 1-cell e_i at (x, y, z):
    #   if i == 0: stays on x-axis -> sweep along z? No! sweep along x from 0:
    #   Use standard order: first move z->0 (at fixed x,y), then y->0 (at fixed x,0), then x->0!
    # Check: define h_k (for k=0,1,2) moving coord k from t[k] to 0 while coords > k are already 0:
    #   Actually simpler: let pi_k(t) set coords < k to 0.
    #   For a single axis k, homotopy H_k(t * e_S):
    #     - if k in S: 0
    #     - if k not in S: (sign) * (path from 0 to t_k in coord k) * (t with coord k replaced by path base) * e_{S U {k}}
    #   Wait: standard tensor product of 1D homotopies h_0, h_1, h_2!
    #   For 1D Z = <t>: C_0 = Z[t^{+-1}], C_1 = Z[t^{+-1}] e. d(t^n e) = (t^{n+1} - t^n).
    #   Augmentation eps(t^n) = 1. Section eta(1) = t^0.
    #   1D homotopy s(t^n) = sum_{m=0}^{n-1} t^m e (if n>0), -sum_{m=n}^{-1} t^m e (if n<0), 0 (if n=0).
    #   Check: d s(t^n) = t^n - 1! s d(t^n e) = s(t^{n+1}-t^n) = t^n e!
    #   Tensor product of (C^(0), d^(0), s^(0), p^(0)) x (C^(1), ...) x (C^(2), ...),
    #   where p^(k)(t^n) = 1 (deg 0), 0 (deg 1):
    #     H(a x b x c) = s0(a) x b x c + p0(a) x s1(b) x c + p0(a) x p1(b) x s2(c)!
    #   CHECK: d H + H d = (d0 s0 + s0 d0) x 1 x 1 + p0 x (d1 s1 + s1 d1) x 1 + p0 x p1 x (d2 s2 + s2 d2)
    #                    = (1 - p0) x 1 x 1 + p0 x (1 - p1) x 1 + p0 x p1 x (1 - p2)
    #                    = 1 - p0 x p1 x p2!!
    #   That is exact for ALL (t0, t1, t2) in Z^3, including negative coordinates!
    def one_d_s(n):
        if n > 0: return [(m, 1) for m in range(n)]
        if n < 0: return [(m, -1) for m in range(n, 0)]
        return []

    def homotopy(q, chain):
        """
        chain: dict {b_idx: dict {t_tuple: coef}} in C_q(Z^3) (must be a cycle for q>0, or augmentation 0 for q=0).
        Returns dict {b_idx_next: dict {t_tuple: coef}} in C_{q+1}(Z^3) satisfying d0(H(x)) = x.
        """
        out = defaultdict(lambda: defaultdict(int))
        for b_idx, poly in chain.items():
            S = bases[q][b_idx]
            for (t0, t1, t2), coef in poly.items():
                if coef == 0: continue
                # Term 0: s0(t0) x (t1,t2) x e_{S}
                if 0 not in S:
                    newS = (0,) + S
                    nb = bases[q+1].index(newS)
                    for m, c in one_d_s(t0):
                        out[nb][(m, t1, t2)] += coef * c
                # Term 1: p0(t0) [only if 0 not in S!] x s1(t1) x t2 x e_S
                if (0 not in S) and (1 not in S):
                    newS = (1,) + S # sign: p0 is deg 0, so s1 passes 0 edges -> sign +1!
                    nb = bases[q+1].index(newS)
                    for m, c in one_d_s(t1):
                        out[nb][(0, m, t2)] += coef * c
                # Term 2: p0(t0) p1(t1) s2(t2)
                if (0 not in S) and (1 not in S) and (2 not in S):
                    newS = (2,)
                    nb = bases[q+1].index(newS)
                    for m, c in one_d_s(t2):
                        out[nb][(0, 0, m)] += coef * c
        return {k: {t: c for t, c in v.items() if c != 0} for k, v in out.items() if any(c != 0 for c in v.values())}

    def apply_d0(q, chain):
        out = defaultdict(lambda: defaultdict(int))
        for b_idx, poly in chain.items():
            db = d0(q, b_idx)
            for j, dpoly in db.items():
                for t1, c1 in poly.items():
                    for t2, c2 in dpoly.items():
                        out[j][vec_add(t1, t2)] += c1 * c2
        return {k: {t: c for t, c in v.items() if c != 0} for k, v in out.items() if any(c != 0 for c in v.values())}

    # Quick sanity check of Koszul homotopy
    for q in range(3):
        for bi in range(len(bases[q])):
            if q > 0:
                cyc = apply_d0(q, {bi: {(2, -1, 3): 1}})
                hc = homotopy(q-1, cyc)
                assert apply_d0(q, hc) == cyc, f"Homotopy failed at q={q}, bi={bi}"
    return bases, d0, homotopy, apply_d0


def minimal_P_resolution(P_type, P_mats, max_p=7):
    """
    Build minimal free Z[P]-resolution B_* of Z for:
      - '1'   : trivial group (rank 1 in p=0, 0 for p>0)
      - 'Z2'  : order 2 generated by g1 (index of non-id element)
      - 'Z2xZ2': order 4 generated by a, b (with a^2=b^2=1, ab=ba)
    Returns (ranks, dh) where dh[p][i] is dict {j: dict {p_idx: coef}}.
    """
    if P_type == '1':
        return [1] + [0]*max_p, {}
    elif P_type == 'Z2':
        assert len(P_mats) == 2
        ranks = [1]*(max_p + 1)
        dh = {}
        for p in range(1, max_p + 1):
            if p % 2 == 1:
                dh[p] = {0: {0: {1: 1, 0: -1}}}
            else:
                dh[p] = {0: {0: {1: 1, 0: 1}}}
        return ranks, dh
    elif P_type == 'Z2xZ2':
        # Find two distinct non-id elements a, b (a*b = c)
        assert len(P_mats) == 4
        # identify multiplication table of P_mats
        id_i = 0
        nonid = [1, 2, 3]
        a, b = nonid[0], nonid[1]
        c = nonid[2]
        assert mat_mul(P_mats[a], P_mats[b]) == P_mats[c]
        # Tensor product of Z2(a) resolution and Z2(b) resolution!
        # Basis in deg p: (i, j) with i+j = p, ordered i=0..p (index i).
        ranks = [p + 1 for p in range(max_p + 1)]
        dh = {}
        for p in range(1, max_p + 1):
            dh[p] = {}
            for i in range(p + 1):
                j = p - i
                cell = {}
                if i > 0:
                    da = {a: 1, 0: -1} if (i % 2 == 1) else {a: 1, 0: 1}
                    cell[i - 1] = da
                if j > 0:
                    sgn = 1 if (i % 2 == 0) else -1
                    db = {b: sgn, 0: -sgn} if (j % 2 == 1) else {b: sgn, 0: sgn}
                    cell[i] = db
                dh[p][i] = cell
        return ranks, dh
    else:
        raise ValueError(P_type)


def build_wall_resolution(sg, P_type, max_deg=7):
    """
    Construct exact free Z[G]-resolution W_* = sum_{p+q=n} W_{p,q}
    where W_{p,q} has rank ranks_P[p] * C(3, q), using Wall's perturbation lemma!

    Total differential on generator (p, a; q, b) is:
      D = sum_{r=0}^{p} d_r,   where d_r: W_{p,q} -> W_{p-r, q+r-1}.
    Note: d_0 is the Koszul differential (acting inside Z^3 <= Z[G], left Z[G]-linear).
    We define d_r recursively for r = 1, 2, ..., min(p, 4-q) on each basis element (p, a; q, b):
      - For r = 1, q = 0: d_1(p, a; 0, 0) = sum_{a', p_idx} coef * s(p_idx) * (p-1, a'; 0, 0)
        (exact lift of B_* differential dh!).
      - For r >= 1 and (r, q) != (1, 0):
        We need d_0 d_r + (sum_{i=1}^{r-1} d_i d_{r-i} + d_r d_0) = 0, i.e.,
          d_0(d_r(x)) = - sum_{i=1}^{r} d_i(d_{r-i}(x))  (with i=r term being d_r d_0).
        Wait: careful with sign! Write D = d_0 + d_1 + ... + d_r.
        The component of D^2(x) in W_{p-r, q+r-2} is:
          d_0 d_r(x) + [ sum_{i=1}^{r-1} d_i d_{r-i}(x) + d_r d_0(x) ] = 0!
        Wait: check d_r(x) for x in W_{p, q} has target W_{p-r, q+r-1}.
        Then d_0(d_r(x)) lands in W_{p-r, q+r-2}.
        And for each target (p-r, a'), the coefficient of (p-r, a') is an element of
        Z[G] x F_{q+r-2}. Because every element of Z[G] is uniquely a sum of elements
        t * s(p') (LEFT Z[L]-module? Wait: right Z[L]-module! No, LEFT Z[G]-module:
        d_0 is defined by left Z[G]-linearity: d_0(g * e_S) = g * d_0(e_S)!!).
        YES!! So writing coefficients in the form g = s(p') * t (unique! since
        G = U_p s(p) * L!), the contracting homotopy h acts on the RIGHT Z[L]-factor:
          h(s(p') * t * e_S) = s(p') * h(t * e_S)!!
        AND because d_0(s(p') * t * e_S) = s(p') * d_0(t * e_S), this satisfies
        d_0(h(y)) = y identically in Z[G]!!
    OH, THAT'S A 30-LINE MASTERPIECE. Let's check sign of d_1 on q=0:
      For p=1, q=0: d_0(d_1(x)) = 0 (since q+r-2 = -1), ok.
      For p=2, q=0: d_1 d_1(x) lies in W_{0, 0}, and we need d_0 d_2(x) = -d_1 d_1(x)!
      Since dh^2 = 0 in Z[P], the augmentation of d_1 d_1(x) over L (for each s(p')) is 0!
      So h(-d_1 d_1(x)) exists and satisfies d_0 d_2(x) = -d_1 d_1(x) in Z[G]!
    """
    bases_q, d0_kosz, hom_kosz, apply_d0_kosz = koszul_Z3()
    ranks_P, dh = minimal_P_resolution(P_type, sg.P_mats, max_p=max_deg)

    # Convert g = (t, p) <-> (p, t_local) where g = s(p) * (t_local, 0) = (v_p + A_p t_local, p)
    # Wait: g = (0, p) * (t_local, 0) = (A_p t_local + c(p,0), p). Since c(p,0) = 0, t_local = A_p^{-1} t!
    P_inv_idx = [next(q for q in range(sg.order) if sg.pmul[p][q] == 0) for p in range(sg.order)]
    def g_to_pt(g):
        t, p = g
        return p, mat_vec(sg.P_mats[P_inv_idx[p]], t)
    def pt_to_g(p, t_loc):
        return (mat_vec(sg.P_mats[p], t_loc), p)

    # Precompute d_0 on (q, b) -> dict {(q-1, b'): {g: coef}}
    d_maps = {} # d_maps[(p, a, q, b)] = dict {(p', a', q', b'): {g: coef}}

    def apply_dr_to_chain(r, chain):
        """chain: dict {(p,a,q,b): {g: coef}} -> apply d_r (left Z[G]-linear)."""
        out = defaultdict(lambda: defaultdict(int))
        for key, gdict in chain.items():
            p, a, q, b = key
            p_t = p - r
            q_t = q + r - 1
            if p_t < 0 or q_t < 0 or q_t > 3:
                continue
            if r == 0:
                db = d0_kosz(q, b)
                for b2, tpoly in db.items():
                    tk = (p, a, q - 1, b2)
                    for g1, c1 in gdict.items():
                        for t2, c2 in tpoly.items():
                            out[tk][sg.mul(g1, (t2, 0))] += c1 * c2
            else:
                img = d_r_cache[(r, p, a, q, b)]
                for tk, g2dict in img.items():
                    for g1, c1 in gdict.items():
                        for g2, c2 in g2dict.items():
                            out[tk][sg.mul(g1, g2)] += c1 * c2
        return {k: {g: c for g, c in v.items() if c != 0} for k, v in out.items() if any(c != 0 for c in v.values())}

    def lift_via_homotopy(p_t, a_t, q_target, rhs_chain):
        """
        rhs_chain lives in W_{p_t, q_target - 1} (where q_target >= 1).
        Group by (p_t, a_t) and by left coset s(p'), apply koszul homotopy to Z[L] part.
        Verify d_0(ans) == rhs_chain!
        """
        res = defaultdict(lambda: defaultdict(int))
        # Group by a_t and p'
        by_ap = defaultdict(lambda: defaultdict(lambda: defaultdict(int)))
        for (pp, aa, qq, bb), gdict in rhs_chain.items():
            assert pp == p_t and qq == q_target - 1
            for g, c in gdict.items():
                p_idx, t_loc = g_to_pt(g)
                by_ap[(aa, p_idx)][bb][t_loc] += c

        for (aa, p_idx), subchain in by_ap.items():
            # Clean zeros
            subchain = {bb: {t: c for t, c in d.items() if c != 0} for bb, d in subchain.items()}
            subchain = {bb: d for bb, d in subchain.items() if d}
            if not subchain: continue
            if q_target - 1 == 0:
                # Check augmentation = 0
                for bb, d in subchain.items():
                    assert sum(d.values()) == 0, f"Nonzero augmentation at p_t={p_t}, a_t={aa}, p_idx={p_idx}: {d}"
            lifted = hom_kosz(q_target - 1, subchain)
            # Verify d0(lifted) == subchain
            chk = apply_d0_kosz(q_target, lifted)
            assert chk == subchain, f"Homotopy check failed! p_t={p_t}, a_t={aa}, q_t={q_target}: {chk} != {subchain}"
            for bb, tdict in lifted.items():
                tk = (p_t, aa, q_target, bb)
                for t_loc, c in tdict.items():
                    res[tk][pt_to_g(p_idx, t_loc)] += c
        return {k: {g: c for g, c in v.items() if c != 0} for k, v in res.items() if any(c != 0 for c in v.values())}

    d_r_cache = {}
    # Order: increasing r = 1, 2, 3, 4; within r, increasing p, then q!
    # Wait: computing d_r(p, a, q, b) requires:
    #   - d_i for i < r (already done!)
    #   - d_r on (p, a, q-1, b') (smaller q, same p!)
    # So iterating r = 1..4, p = r..max_deg, q = 0..min(3, 4-r) computes everything cleanly!
    for r in range(1, 5):
        for p in range(r, max_deg + 1):
            if ranks_P[p] == 0: continue
            for a in range(ranks_P[p]):
                for q in range(0, min(3, 4 - r) + 1):
                    if p + q > max_deg: continue
                    for b in range(len(bases_q[q])):
                        if r == 1 and q == 0:
                            # Lift dh[p][a] directly!
                            img = defaultdict(lambda: defaultdict(int))
                            for a2, pdict in dh[p][a].items():
                                tk = (p - 1, a2, 0, 0)
                                for p_idx, coef in pdict.items():
                                    # sign convention: d_1 passes 0 edges of F_0, sign +1
                                    img[tk][((0,0,0), p_idx)] += coef
                            d_r_cache[(1, p, a, 0, 0)] = {k: dict(v) for k, v in img.items()}
                        else:
                            # Compute rhs = - sum_{i=1}^{r} d_i(d_{r-i}(x))
                            rhs = defaultdict(lambda: defaultdict(int))
                            x = {(p, a, q, b): {((0,0,0), 0): 1}}
                            for i in range(1, r + 1):
                                y = apply_dr_to_chain(r - i, x)
                                if not y: continue
                                z = apply_dr_to_chain(i, y)
                                for tk, gd in z.items():
                                    for g, c in gd.items():
                                        rhs[tk][g] -= c
                            rhs = {k: {g: c for g, c in v.items() if c != 0} for k, v in rhs.items() if any(c != 0 for c in v.values())}
                            # Lift per target a_t
                            q_target = q + r - 1
                            p_t = p - r
                            # Group rhs by a_t (sanity: all have p_t, q_target-1)
                            sol = lift_via_homotopy(p_t, None, q_target, rhs)
                            d_r_cache[(r, p, a, q, b)] = sol

    # Build total basis per degree n = 0..max_deg
    tot_basis = {}
    tot_idx = {}
    for n in range(max_deg + 1):
        blist = []
        for p in range(n + 1):
            q = n - p
            if q > 3: continue
            for a in range(ranks_P[p]):
                for b in range(len(bases_q[q])):
                    blist.append((p, a, q, b))
        tot_basis[n] = blist
        tot_idx[n] = {k: i for i, k in enumerate(blist)}

    # Build total differential D_n: W_n -> W_{n-1} as sparse dict (col -> row -> {g: c})
    D = {}
    for n in range(1, max_deg + 1):
        Dn = []
        for key in tot_basis[n]:
            p, a, q, b = key
            col = defaultdict(lambda: defaultdict(int))
            x = {key: {((0,0,0), 0): 1}}
            for r in range(0, min(p, 4) + 1):
                if r >= 1 and q + r - 1 > 3: continue
                y = apply_dr_to_chain(r, x)
                for tk, gd in y.items():
                    row = tot_idx[n - 1][tk]
                    for g, c in gd.items():
                        col[row][g] += c
            Dn.append({row: {g: c for g, c in gd.items() if c != 0} for row, gd in col.items() if any(c != 0 for c in gd.values())})
        D[n] = Dn

    # VERIFY D_{n-1} * D_n == 0 EXACTLY in Z[G] for ALL n = 2..max_deg!!
    for n in range(2, max_deg + 1):
        for j, col in enumerate(D[n]):
            prod = defaultdict(lambda: defaultdict(int))
            for k, g1dict in col.items():
                for i, g2dict in D[n - 1][k].items():
                    for g1, c1 in g1dict.items():
                        for g2, c2 in g2dict.items():
                            prod[i][sg.mul(g1, g2)] += c1 * c2
            for i, gd in prod.items():
                for g, c in gd.items():
                    assert c == 0, f"D_{n-1}*D_{n} != 0 for {sg.name} at ({i},{j}), g={g}: {c}"

    return tot_basis, D


def abelian_from_snf(inv_list, free_dim):
    out = []
    if free_dim > 0:
        out.extend(['Z'] * free_dim)
    for x in inv_list:
        if x > 1:
            out.append(f'Z{x}')
    return out


def compute_homology_cohomology(sg, tot_basis, D, max_deg=6, twist=False):
    """
    Compute exact H_n(G, M) and H^n(G, M) for M = Z (twist=False) or Z^T (twist=True),
    plus H^n(G, Z_2) (mod 2, untwisted) for n = 0..max_deg.
    Returns dict with lists of invariants.
    """
    # Build integer boundary matrices d_n: C_n -> C_{n-1} (rows = dim C_{n-1}, cols = dim C_n)
    # Note: for Hom_{Z[G]}(W_*, M), the coboundary d^n = (d_{n+1})^T!
    # Check twist sign: left Z[G]-linear map f: W_n -> M satisfies f(g x) = g.f(x).
    # (d^n f)(x) = f(d_{n+1} x) = sum_k f(g_k y_k) = sum_k (g_k . f(y_k)).
    # For M = Z^T, g_k acts as (-1)^{w1(g_k)}.
    # For homology W_* \otimes_{Z[G]} M, (g x) \otimes m = x \otimes (g^{-1} m) = (-1)^{w1(g)} x \otimes m (since (-1)^{w1} = +-1!).
    # So BOTH homology and cohomology use the exact same integer matrix (and its transpose)!
    mats = {}
    for n in range(1, max_deg + 2):
        nrows = len(tot_basis[n - 1])
        ncols = len(tot_basis[n])
        M = sp.zeros(nrows, ncols)
        for j, col in enumerate(D[n]):
            for i, gd in col.items():
                val = augment(gd, sg.w1, twist=twist)
                if val != 0:
                    M[i, j] = val
        mats[n] = M

    # Verify integer matrices satisfy d_n * d_{n+1} = 0
    for n in range(1, max_deg + 1):
        assert (mats[n] * mats[n + 1]).is_zero_matrix

    # Precompute SNF invariant factors of each mats[n]
    invs = {}
    ranks = {}
    for n in range(1, max_deg + 2):
        S = smith_normal_form(mats[n])
        iv = [abs(int(S[i, i])) for i in range(min(S.rows, S.cols)) if S[i, i] != 0]
        invs[n] = iv
        ranks[n] = len(iv)

    H_hom = {}
    H_coh = {}
    for n in range(0, max_deg + 1):
        dim_n = len(tot_basis[n])
        rk_in = ranks[n] if n >= 1 else 0
        rk_out = ranks[n + 1]
        free_h = dim_n - rk_in - rk_out
        H_hom[n] = abelian_from_snf(invs[n + 1], free_h)
        # Cohomology: H^n = ker(d_{n+1}^T) / im(d_n^T)
        # Free part = free_h; torsion part = Tors(coker d_n^T) = Tors(coker d_n) = invs[n]!
        H_coh[n] = abelian_from_snf(invs[n] if n >= 1 else [], free_h)

    return H_hom, H_coh, mats


def rank_mod2(M):
    """Exact rank of integer matrix M over F_2."""
    nr, nc = M.rows, M.cols
    rows = []
    for i in range(nr):
        mask = 0
        for j in range(nc):
            if int(M[i, j]) & 1:
                mask |= (1 << j)
        rows.append(mask)
    r = 0
    for j in range(nc):
        piv = None
        for i in range(r, nr):
            if (rows[i] >> j) & 1:
                piv = i; break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(nr):
            if i != r and ((rows[i] >> j) & 1):
                rows[i] ^= rows[r]
        r += 1
    return r


def compute_H_mod2(tot_basis, mats_Z, max_deg=5):
    res = {}
    rks = {n: rank_mod2(mats_Z[n]) for n in range(1, max_deg + 2)}
    for n in range(0, max_deg + 1):
        dim_n = len(tot_basis[n])
        rk_in = rks[n] if n >= 1 else 0
        rk_out = rks[n + 1]
        res[n] = dim_n - rk_in - rk_out
    return res


def define_triclinic_monoclinic():
    I = sp.eye(3)
    Inv = -sp.eye(3)
    C2z = Matrix([[-1,0,0],[0,-1,0],[0,0,1]])
    Mz = Matrix([[1,0,0],[0,1,0],[0,0,-1]])
    z0 = Matrix([0,0,0])
    h = sp.Rational(1, 2)

    # Primitive basis
    B_P = sp.eye(3)
    B_P_inv = sp.eye(3)
    # Side-centered C (unique axis c: centering (1/2, 0, 1/2), i.e., B-centering in c-unique = C-centering in b-unique)
    B_C = Matrix([[h, 0, 0], [0, 1, 0], [h, 0, 1]])
    B_C_inv = B_C.inv()

    groups = [
        (1,  "P1",     B_P, B_P_inv, '1',     []),
        (2,  "P-1",    B_P, B_P_inv, 'Z2',    [('I', Inv, z0)]),
        (3,  "P2",     B_P, B_P_inv, 'Z2',    [('C2', C2z, z0)]),
        (4,  "P2_1",   B_P, B_P_inv, 'Z2',    [('s2', C2z, Matrix([0,0,h]))]),
        (5,  "C2",     B_C, B_C_inv, 'Z2',    [('C2', C2z, z0)]),
        (6,  "Pm",     B_P, B_P_inv, 'Z2',    [('M', Mz, z0)]),
        (7,  "Pc",     B_P, B_P_inv, 'Z2',    [('g', Mz, Matrix([h,0,0]))]),
        (8,  "Cm",     B_C, B_C_inv, 'Z2',    [('M', Mz, z0)]),
        (9,  "Cc",     B_C, B_C_inv, 'Z2',    [('g', Mz, Matrix([0,h,0]))]),
        (10, "P2/m",   B_P, B_P_inv, 'Z2xZ2', [('C2', C2z, z0), ('M', Mz, z0)]),
        (11, "P2_1/m", B_P, B_P_inv, 'Z2xZ2', [('s2', C2z, Matrix([0,0,h])), ('M', Mz, z0)]),
        (12, "C2/m",   B_C, B_C_inv, 'Z2xZ2', [('C2', C2z, z0), ('M', Mz, z0)]),
        (13, "P2/c",   B_P, B_P_inv, 'Z2xZ2', [('C2', C2z, z0), ('g', Mz, Matrix([h,0,0]))]),
        (14, "P2_1/c", B_P, B_P_inv, 'Z2xZ2', [('s2', C2z, Matrix([0,0,h])), ('g', Mz, Matrix([h,0,0]))]),
        (15, "C2/c",   B_C, B_C_inv, 'Z2xZ2', [('C2', C2z, z0), ('g', Mz, Matrix([0,h,0]))]),
    ]
    return groups


def fmt_ab(lst):
    if not lst:
        return "0"
    from collections import Counter
    c = Counter(lst)
    parts = []
    if 'Z' in c:
        k = c.pop('Z')
        parts.append('Z' if k == 1 else f'Z^{k}')
    for key in sorted(c.keys(), key=lambda s: int(s[1:])):
        k = c[key]
        parts.append(key if k == 1 else f'{key}^{k}')
    return " + ".join(parts)


def main():
    groups = define_triclinic_monoclinic()
    # Cross-check H^4(G, U(1)^T) = H^5(G, Z^T) against Ning et al. (2512.25069) Table I Eb!
    ning_Eb = {
        1: "0", 2: "Z2", 3: "Z2^4", 4: "0", 5: "Z2^2",
        6: "Z2^2", 7: "0", 8: "Z2", 9: "0",
        10: "Z2^6", 11: "Z2", 12: "Z2^3", 13: "Z2^2", 14: "Z2", 15: "Z2",
    }
    print(f"{'No':>2} {'Name':<7} | {'H0(ZT)':<6} {'H1(ZT)':<9} {'H2(ZT)':<14} {'H3(ZT)':<14} {'H4(ZT)':<14} | {'H5(ZT)=Eb':<11} | {'Ning Eb':<7} | {'H^k(Z2) k=1..4'}")
    print("-" * 125)
    for num, name, B, Binv, ptype, gens in groups:
        sg = SpaceGroup(num, name, Binv, B, gens)
        tot_basis, D = build_wall_resolution(sg, ptype, max_deg=7)
        H_hom_Z,  H_coh_Z,  mats_Z  = compute_homology_cohomology(sg, tot_basis, D, max_deg=6, twist=False)
        H_hom_ZT, H_coh_ZT, mats_ZT = compute_homology_cohomology(sg, tot_basis, D, max_deg=6, twist=True)
        H_z2 = compute_H_mod2(tot_basis, mats_Z, max_deg=5)
        eb = fmt_ab(H_coh_ZT[5])
        h_z2_str = ",".join(str(H_z2[k]) for k in range(1, 5))
        print(f"{num:2d} {name:<7} | {fmt_ab(H_hom_ZT[0]):<6} {fmt_ab(H_hom_ZT[1]):<9} {fmt_ab(H_hom_ZT[2]):<14} {fmt_ab(H_hom_ZT[3]):<14} {fmt_ab(H_hom_ZT[4]):<14} | {eb:<11} | {ning_Eb[num]:<7} | {h_z2_str}")
        # Also print untwisted H^*(G, Z) for Sohncke groups (w1=0)
        if all(w == 0 for w in sg.w1):
            print(f"   [Sohncke] H^1(Z)={fmt_ab(H_coh_Z[1])}, H^2(Z)={fmt_ab(H_coh_Z[2])}, H^3(Z)={fmt_ab(H_coh_Z[3])}, H^4(Z)={fmt_ab(H_coh_Z[4])}, H^5(Z)={fmt_ab(H_coh_Z[5])}, H^6(Z)={fmt_ab(H_coh_Z[6])}")
        else:
            print(f"   [Non-or]  H^1(ZT)={fmt_ab(H_coh_ZT[1])}, H^2(ZT)={fmt_ab(H_coh_ZT[2])}, H^3(ZT)={fmt_ab(H_coh_ZT[3])}, H^4(ZT)={fmt_ab(H_coh_ZT[4])}, H^5(ZT)={fmt_ab(H_coh_ZT[5])}, H^6(ZT)={fmt_ab(H_coh_ZT[6])}")

if __name__ == "__main__":
    main()
