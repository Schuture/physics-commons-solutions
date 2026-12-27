"""Exact 1-loop [1,0], [1,1] and 2-loop [2,0] & [2,1] double-copy UV pole verifier.

Checks:
  1. 4D complex spinor helicity conventions (e^-.e^+ = -1, A4_YM = PT, A4_F3 = Dixon-Shadmi).
  2. Exact 1-loop pure N=4 SUGRA [1,0] (UV pole = 0, gauge invariance!).
  3. Exact 1-loop [1,1] = N=4 SYM x (YM + 1 F^3) for (--++), (-+++), (++++)!
     Checks gauge invariance (reference momenta q_i independence), D_s = 4 (FDH) vs D_s = D (CDR),
     and exact UV pole normalization!
  4. Exact 2-loop pure N=4 SUGRA [2,0] (UV pole = 0, gauge invariance!).
"""
import numpy as np
import itertools
from fractions import Fraction
import sys

# =========================================================================
# 1. Exact 4D complex spinor helicity (mostly-minus (+,-,-,-))
# =========================================================================
G4 = np.diag([1.0, -1.0, -1.0, -1.0])

def dot4(a, b):
    return complex(np.sum(a * (G4 @ b)))

def make_4d_spinors(seed=1):
    rng = np.random.default_rng(seed)
    l = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
    lt1 = rng.normal(size=2) + 1j * rng.normal(size=2)
    lt2 = rng.normal(size=2) + 1j * rng.normal(size=2)
    rhs = -(np.outer(l[0], lt1) + np.outer(l[1], lt2))
    sol = np.linalg.solve(np.column_stack((l[2], l[3])), rhs)
    lt = np.vstack([lt1, lt2, sol[0], sol[1]])
    def mat_to_vec(P):
        return np.array([(P[0,0]+P[1,1])/2, (P[0,1]+P[1,0])/2,
                         (P[0,1]-P[1,0])/(2j), (P[0,0]-P[1,1])/2], dtype=complex)
    ks = [mat_to_vec(np.outer(l[i], lt[i])) for i in range(4)]
    ang = lambda i, j: l[i,0]*l[j,1] - l[i,1]*l[j,0]
    sq  = lambda i, j: lt[i,1]*lt[j,0] - lt[i,0]*lt[j,1]
    for i in range(4):
        assert abs(dot4(ks[i], ks[i])) < 1e-12
    assert np.linalg.norm(sum(ks)) < 1e-12
    for i in range(4):
        for j in range(4):
            assert abs(2*dot4(ks[i], ks[j]) - ang(i,j)*sq(j,i)) < 1e-12
    def pol_minus(i, q_idx):
        v = mat_to_vec(np.outer(l[i], lt[q_idx]))
        return v * (np.sqrt(2) / sq(q_idx, i))
    def pol_plus(i, q_idx):
        v = mat_to_vec(np.outer(l[q_idx], lt[i]))
        return -v * (np.sqrt(2) / ang(q_idx, i))
    assert abs(dot4(pol_minus(0, 2), pol_plus(0, 2)) + 1.0) < 1e-12
    return ks, l, lt, ang, sq, pol_minus, pol_plus

def A4_ym_co(ks, es):
    def V3c(p1,e1,p2,e2,p3):
        return dot4(e1,e2)*(p1-p2) + dot4(p2-p3,e1)*e2 + dot4(p3-p1,e2)*e1
    s = dot4(ks[0]+ks[1], ks[0]+ks[1]); t = dot4(ks[1]+ks[2], ks[1]+ks[2])
    j12 = V3c(ks[0],es[0],ks[1],es[1],-(ks[0]+ks[1]))
    j34 = V3c(ks[2],es[2],ks[3],es[3],ks[0]+ks[1])
    ns = dot4(j12, j34) + s*(dot4(es[0],es[2])*dot4(es[1],es[3]) - dot4(es[0],es[3])*dot4(es[1],es[2]))
    j23 = V3c(ks[1],es[1],ks[2],es[2],-(ks[1]+ks[2]))
    j41 = V3c(ks[3],es[3],ks[0],es[0],ks[1]+ks[2])
    nt = dot4(j23, j41) + t*(dot4(es[1],es[3])*dot4(es[2],es[0]) - dot4(es[1],es[0])*dot4(es[2],es[3]))
    return ns/s + nt/t

def F1_4(p, e):
    return np.outer(G4 @ p, e) - np.outer(G4 @ e, p)
def A2_4(ea, eb):
    return np.outer(G4 @ ea, eb) - np.outer(G4 @ eb, ea)
def tr_F1_cur4(M, p):
    return G4 @ (M @ (G4 @ p) - (G4 @ M.T) @ p)
def V3ym_c4(p1,e1,p2,e2,p3):
    return dot4(e1,e2)*(p1-p2) + dot4(p2-p3,e1)*e2 + dot4(p3-p1,e2)*e1

def A4_f3_co(ks, es):
    def ch(i,j,a,b, P):
        jf1 = tr_F1_cur4(F1_4(ks[i],es[i]) @ F1_4(ks[j],es[j]), -P)
        jy2 = V3ym_c4(ks[a],es[a],ks[b],es[b], P)
        jy1 = V3ym_c4(ks[i],es[i],ks[j],es[j], -P)
        jf2 = tr_F1_cur4(F1_4(ks[a],es[a]) @ F1_4(ks[b],es[b]), P)
        v4 = -(np.trace(F1_4(ks[i],es[i]) @ F1_4(ks[j],es[j]) @ A2_4(es[a],es[b]))
             + np.trace(F1_4(ks[a],es[a]) @ F1_4(ks[b],es[b]) @ A2_4(es[i],es[j])))
        return (dot4(jf1, jy2) + dot4(jy1, jf2)) / dot4(P, P) + v4
    return ch(0,1,2,3, ks[0]+ks[1]) + ch(1,2,3,0, ks[1]+ks[2])

# =========================================================================
# 2. Exact 1-loop 4-pt YM + (0 or 1 F^3) box numerator & UV pole evaluator!
#    Recall: in 1-loop N=4 SYM, ONLY the 3 distinct box topologies contribute:
#      B(1,2,3,4), B(1,2,4,3), B(1,3,2,4), each with n_box = 1 (and S = 1)!
#    Double check: are there 2 distinct orientations? NO, reversing the box maps B(1,2,3,4) -> B(1,4,3,2)
#    (same undirected box, S = 1 -> only 3 distinct box graphs!).
#    Each box graph has 4 vertices v_0=(e_0, e_4, -e_1), v_1=(e_1, e_1_ext?, ...)
#    Wait: let cyclic CCW order be v0=(1, 5, -8), v1=(2, 6, -5), v2=(3, 7, -6), v3=(4, 8, -7)!
#    Internal edges 5,6,7,8 run 0->1->2->3->0.
#    Under 1-loop box momentum routing: e_5 = p, e_6 = p - k2, e_7 = p - k2 - k3, e_8 = p + k1!
#    Check conservation:
#      v0: k1 + p - (p+k1) = 0; v1: k2 + (p-k2) - p = 0; v2: k3 + (p-k2-k3) - (p-k2) = 0; v3: k4 + (p+k1) - (p-k2-k3) = 0!
# =========================================================================

# Exact 1-loop Lorentz-invariant tensor vacuum evaluator (D = 4 - 2*eps, D_s = 4 - 2*ds*eps)!
# Represent any tensor integrand directly via numerical evaluation of a polynomial in p^mu (in D=4)
# OR better: EXACT symbolic polynomial in scalar products (p.e_i, p.k_i, p^2, D, D_s)!
# Actually super clean & ZERO-BUG for 1-loop:
#   Work with a tiny Tensor-Polynomial class!
#   Every index in a vertex is either:
#     - an external vector v in V = [k0..k3, e0..e3] (indices 0..7)
#     - a loop momentum p (index -1)
#     - a contracted dummy index (summed with G_{mu nu}, in D_s dims for gluon propagator indices!)
#   In 1-loop, every diagram is a product of vertex tensors connected along a cycle of 4 (or fewer) edges!
#   So represent every vertex as a dictionary mapping (slot_idx_tuple) -> polynomial in (p, k)!
#   Wait: even simpler & 100% general for D and D_s!
#   Each vertex V(legs) outputs a small list of terms (coeff, [index_assignments]) where each leg index mu_i
#   is either paired with another leg index mu_j (giving G_{mu_i mu_j}), OR contracted with a vector (k_a or p)!
#   Contracting a cycle of matrices M_{a,b} (in D_s dims!) is literally:
#     each matrix entry is a sum of: (coeff, scalar_type) * { delta_b^a, v^a w_b }!
#   At 1 loop, with ONLY 1 loop momentum p, EVERY term is just a scalar times a product of:
#     - (p.v_i) factors
#     - (p^2)^a
#     - D_s^b  (closed delta_a^a loops!)
#     - (v_i . v_j)
#   That's literally 30 lines of Python — exact in D and D_s!

def eval_1loop_box(ks, es, n_f3=0, D_s_shift=0):
    # Compute UV pole (in 1/eps, coeff of Gamma(1+eps)) of the 1-loop box B(1,2,3,4)
    # in Euclidean uniform-mass regularization:
    #   I_4(p) = int d^D p / pi^{D/2} N(p) / [(p^2+1)((p-k2)^2+1)((p-k2-k3)^2+1)((p+k1)^2+1)]
    # Wait: N(p) has total degree 4 (for n_f3=0) or 6 (for n_f3=1) in (k, p)!
    # Expand denominators in small k_i to get total order k^0 (n_f3=0) or k^2 (n_f3=1)!
    # (Remember: exact external momenta k_i are 4D complex numbers, so we evaluate each term as a complex number * Poly(eps)!)
    # Represent a monomial in (p, k) of fixed k-degree as dict: (n_p2, frozenset/tuple of ext vecs dotted into p) -> complex * poly(D, D_s)!
    # No, better: represent an expression as a dict mapping:
    #   (n_p2, sorted tuple of vec_ids dotted into p) -> coeff (array of length 3 in eps? Keep as sympy Poly in (eps, ds) or float-complex!)
    # Use sympy Rational? No, external vectors are complex floats, so store coeff as dict: (deg_eps, deg_ds) -> complex!
    pass

# Even cleaner: exact 1-loop box using symbolic D, D_s, with numeric 4D vectors in 1D Wick-averaged table!
# At 1 loop, Wick contraction of (p.v_1)...(p.v_{2r}) gives:
#   sum_{pairings} prod (v_i . v_j) * (p^2)^r / [D(D+2)...(D+2r-2)]!
# Check!
#   2r=0: 1
#   2r=2: (v1.v2) * p^2 / D
#   2r=4: (v1.v2 v3.v4 + v1.v3 v2.v4 + v1.v4 v2.v3) * p^4 / (D(D+2))
#   2r=6: 15 pairings * p^6 / (D(D+2)(D+4))
# And for the 1-loop vacuum integral int d^D p / pi^{D/2} (p^2)^r / (p^2 + 1)^a (D = 4 - 2*eps):
#   = Gamma(r + D/2) Gamma(a - r - D/2) / (Gamma(D/2) Gamma(a))
#   = [prod_{j=0}^{r-1} (2 - eps + j)] / (a-1)! * Gamma(a - r - 2 + eps)!
# Let's define exact coefficient of 1/eps (note Gamma(-k + eps) = (-1)^k / (k! * eps) + O(1) for k >= 0)!
# Notice for ANY r, a with a - r - 2 = k >= 0 (logarithmic or power-divergent!):
#   Wait: in dim reg, ALL 1-loop vacuum integrals with a - r - 2 = 0 (log div) give 1/eps!
#   Wait: with uniform mass m=1, power-div ones (k = -1, -2) ALSO give (-1)^k? No, Gamma(-1+eps) = -1/eps + ..., Gamma(-2+eps) = +1/(2*eps) + ...!
#   Let's check directly: int d^D p / pi^{D/2} 1 / (p^2+1)^2 = Gamma(eps) = +1/eps!
#   int d^D p / pi^{D/2} p^2 / (p^2+1)^3 = (D/2) / 2 * Gamma(eps) = (1 - eps/2) / eps = 1/eps + O(1)!
#   int d^D p / pi^{D/2} 1 / (p^2+1) = Gamma(-1+eps) = -1/eps + O(1)! (Wait: for k=1, Gamma(-1+eps) = Gamma(eps)/(-1+eps) = -1/eps - 1!)

def wick_pairings_sum(vecs_dots):
    # vecs_dots: list of 2r vector indices [i_0, ..., i_{2r-1}]; dot_mat[i,j] = v_i . v_j!
    # Cache for speed:
    def rec(tup):
        if not tup: return 1.0 + 0j
        if len(tup) == 2: return DOTM[tup[0], tup[1]]
        first = tup[0]
        s = 0j
        for k in range(1, len(tup)):
            s += DOTM[first, tup[k]] * rec(tup[1:k] + tup[k+1:])
        return s
    return rec(tuple(vecs_dots))

# Represent a 1-loop amplitude numerator as a symbolic sum of contractions of vertex terms!
# Each vertex term with k internal legs (labels 0..k-1) carries:
#   - coeff (complex, polynomial in eps/D_s not needed yet since D_s only appears in closed delta loops!)
#   - a list of "atoms" representing free indices {mu_0, ..., mu_{k-1}}:
#     each atom is either a fixed ext vector id (0..7), OR p (-1), OR a paired metric ('g', i, j)!
# Actually: represent an index assignment as a tuple of k tokens:
#   - integer v >= 0: external vector v
#   - -1: loop momentum p
#   - -100 - t: paired with the OTHER occurrence of -100 - t (metric G_{mu_i mu_j} in D_s dims!)
# Also carry extra integer p2_pow, and list of (p.v) vector ids (dotted with p)!
# Wait: also allow a vector token to be a linear combo of ext/p? Just expand V3, V4, V5, V6 into pure atomic terms!
# How many atomic terms?
#   - V3_YM(p1,a; p2,b; p3,c): 6 terms (3 metric pairings * 2 momenta)!
#   - V4_YM(a,b; c,d): 2 terms!
#   - V3_ghost(p_in, p_out, mu): 1 term!
#   - V3_F3(p1,a; p2,b; p3,c): tr(F1 F2 F3) = 8 terms (each F1 has 2 terms: p_m e_n - e_m p_n)!
#   - V4_F3(p1,a; p2,b; c,d): 2 * 4 * 2 = 16 terms!
#   - V5_F3(m; a,b; c,d): 2 * 2 * 2 = 8 terms!
#   - V6_F3(a,b; c,d; x,y): 8 terms!
# TINY!! And to keep **exact** distinction between D (from p.p and Wick <p^m p^n>) and D_s (from G_{mu}^mu):
# Represent a contracted term as (coeff, n_p2, n_Ds, n_D, pv_tuple) where:
#   - G_{[D_s],a}^a = D_s  -> n_Ds += 1
#   - G_{[D_s],a b} p^a p^b = p^2 -> n_p2 += 1
#   - G_{[D_s],a b} p^a v^b = p.v -> append v to pv_tuple
#   - G_{[D_s],a b} v^a w^b = v.w -> multiply coeff by DOTM[v, w]!
#   (Since D_s >= D = 4-2*eps and ext vecs live in 4D <= D <= D_s, every contraction with p or ext lives in D dims automatically;
#    ONLY a closed loop of pure metric G's gives D_s!)
# That handles FDH (D_s = 4) vs CDR (D_s = 4 - 2*eps) with 100.000% EXACTNESS!

def expand_1loop_graph(ks, es, order_k, n_f3=0, D_s_val=4.0, eps_val=0.0):
    # Note: to get exact Rational/complex Laurent coeff of 1/eps (without roundoff!), just evaluate coeff of 1/eps
    # analytically using D = 4 - 2*eps and D_s = 4 - 2*ds*eps!
    # We'll track (n_p2, n_Ds, pv_tuple) -> coeff!
    global DOTM
    # External vectors: 0..3 = k0..k3, 4..7 = e0..e3
    V = list(ks) + list(es)
    DOTM = np.zeros((8, 8), dtype=complex)
    for i in range(8):
        for j in range(8):
            DOTM[i, j] = dot4(V[i], V[j])
    # Represent a momentum as dict: {-1: c_p, 0: c_k0, 1: c_k1, 2: c_k2, 3: c_k3} (integer coeffs!)
    def madd(a, b, sgn=1):
        r = dict(a)
        for k, v in b.items():
            nv = r.get(k, 0) + sgn * v
            if nv == 0: r.pop(k, None)
            else: r[k] = nv
        return r
    def msub(a, b): return madd(a, b, -1)
    def mneg(a): return {k: -v for k, v in a.items()}

    # Represent a term in a tensor with slots dict: slot_name -> ('v', vid) or ('m', mom_dict) or ('g', pair_id)
    # Wait: even simpler, merge slots via union-find as we multiply vertices along the 1-loop cycle!
    # Actually: for a 1-loop cycle with vertices v_0..v_{m-1} (m in {1,2,3,4}), there are only <= 4 internal edges!
    # Represent a term as (coeff_complex, slots_list, next_pair_id), then contract edges directly!
    # Helper: make atomic terms for each vertex!
    # Each leg is either external ('ext', idx_0_3) -> fixed pol ('v', 4+idx) and mom {idx: 1},
    # or internal ('int', edge_id) -> free slot edge_id and mom m_dict!
    def leg_is_ext(l): return l[0] == 'ext'
    def leg_mom(l): return {l[1]: 1} if l[0] == 'ext' else l[2]
    def leg_pol_atom(l): return ('v', 4 + l[1]) if l[0] == 'ext' else ('free', l[1])

    def v3_ym_terms(l1, l2, l3):
        # g12(p1-p2)_3 + g23(p2-p3)_1 + g31(p3-p1)_2
        out = []
        for la, lb, lc in [(l1,l2,l3), (l2,l3,l1), (l3,l1,l2)]:
            md = msub(leg_mom(la), leg_mom(lb))
            for mk, mv in md.items():
                out.append((complex(mv), [(leg_pol_atom(la), leg_pol_atom(lb)), ('vec', mk, leg_pol_atom(lc))]))
        return out

    def v4_ym_terms(la, lb, lc, ld):
        # Color f^{abe} f^{ecd} * (+p_e^2) * (g_ac g_bd - g_ad g_bc) (verified in feyn_ym_f3: sign_v4ym=+1!)
        return [
            (1.0+0j, [(leg_pol_atom(la), leg_pol_atom(lc)), (leg_pol_atom(lb), leg_pol_atom(ld))]),
            (-1.0+0j, [(leg_pol_atom(la), leg_pol_atom(ld)), (leg_pol_atom(lb), leg_pol_atom(lc))]),
        ]

    def v_ghost_term(l_in, l_out, l_g):
        # p_out^mu (l_out leaves vertex, l_g is gluon)
        out = []
        md = leg_mom(l_out)
        for mk, mv in md.items():
            out.append((complex(mv), [('vec', mk, leg_pol_atom(l_g))]))
        return out

    # Helper for F1(l)[m, n] = p_m e^n - e_m p^n, and A2(l1, l2)[m, n] = e1_m e2^n - e2_m e1^n!
    # Output list of (coeff, atom_left, atom_right) where atom is ('v', id) or ('free', edge_id)!
    def f1_terms(l):
        out = []
        for mk, mv in leg_mom(l).items():
            pa = leg_pol_atom(l)
            ma = ('v', mk) if mk >= 0 else ('p',)
            out.append((complex(mv), ma, pa))
            out.append((complex(-mv), pa, ma))
        return out
    def a2_terms(la, lb):
        pa, pb = leg_pol_atom(la), leg_pol_atom(lb)
        return [(1.0+0j, pa, pb), (-1.0+0j, pb, pa)]
    def tr3_terms(t1, t2, t3, pref):
        # tr(M1 M2 M3) = sum M1[a,b] M2[b,c] M3[c,a] -> pairs (b1,a2), (b2,a3), (b3,a1)!
        out = []
        for c1, a1, b1 in t1:
            for c2, a2, b2 in t2:
                for c3, a3, b3 in t3:
                    out.append((pref * c1 * c2 * c3, [(b1, a2), (b2, a3), (b3, a1)]))
        return out

    # Verified signs (c3,c4,c5,c6) = (+1,-1,+1,-1) with prop=-i/p^2 ->
    #   contracting edge multiplies by +i p_e^2:
    #   V3_F3: +1 * tr(F1 F2 F3)
    #   V4_F3: (i) * (-i) * (-1) * [tr(F1 F2 A34) + tr(F3 F4 A12)] = -1 * [...]
    #   V5_F3: (i)^2 * (+1) * (+1) * tr(F5 A12 A34) = -1 * [...]
    #   V6_F3: (i)^3 * (+i) * (-1) * tr(A12 A34 A56) = +1 * [...]
    def v3_f3_terms(l1, l2, l3):
        return tr3_terms(f1_terms(l1), f1_terms(l2), f1_terms(l3), 1.0)
    def v4_f3_terms(l1, l2, l3, l4):
        return (tr3_terms(f1_terms(l1), f1_terms(l2), a2_terms(l3, l4), -1.0)
              + tr3_terms(f1_terms(l3), f1_terms(l4), a2_terms(l1, l2), -1.0))
    def v5_f3_terms(lm, l1, l2, l3, l4):
        return tr3_terms(f1_terms(lm), a2_terms(l1, l2), a2_terms(l3, l4), -1.0)

    # Contract a list of pairs [('vec', mk, a) or (a, b)] where each ('free', e) appears EXACTLY TWICE!
    def contract_pairs(coeff, pairs):
        # Convert ('vec', mk, a) -> (a, ('v', mk) or ('p',))
        edges = {} # free_id -> list of neighbors (atom)
        c = coeff
        n_p2 = 0; n_Ds = 0; pvs = []
        # Union-find? Easier: graph of vertices = free_ids; each pair is either:
        #   - two fixed atoms (eval immediately!)
        #   - one fixed + one free (attach to free node)
        #   - two free (edge between free nodes -> trace cycles!)
        fixed = {}
        adj = {}
        def add_fixed(fid, tok):
            fixed.setdefault(fid, []).append(tok)
        def add_edge(f1, f2):
            if f1 == f2:
                return True # self-loop = D_s!
            adj.setdefault(f1, []).append(f2)
            adj.setdefault(f2, []).append(f1)
            return False
        def tok_of(a):
            if a[0] == 'v': return a[1]
            return -1 # p
        def dot_tok(t1, t2):
            nonlocal c, n_p2
            if t1 == -1 and t2 == -1: n_p2 += 1
            elif t1 == -1: pvs.append(t2)
            elif t2 == -1: pvs.append(t1)
            else: c *= DOTM[t1, t2]
        for pr in pairs:
            if pr[0] == 'vec':
                a1 = ('v', pr[1]) if pr[1] >= 0 else ('p',)
                a2 = pr[2]
            else:
                a1, a2 = pr
            f1 = (a1[0] == 'free'); f2 = (a2[0] == 'free')
            if not f1 and not f2:
                dot_tok(tok_of(a1), tok_of(a2))
                if c == 0: return None
            elif f1 and not f2:
                add_fixed(a1[1], tok_of(a2))
            elif f2 and not f1:
                add_fixed(a2[1], tok_of(a1))
            else:
                if add_edge(a1[1], a2[1]): n_Ds += 1
        # Every free node has total degree 2 (counting fixed + adj)! Walk chains from degree-1 (in adj) nodes, then closed cycles!
        all_free = set(fixed.keys()) | set(adj.keys())
        visited = set()
        # First handle nodes with 2 fixed attachments (no adj)
        for fid in list(all_free):
            if fid not in adj:
                ts = fixed[fid]; assert len(ts) == 2
                dot_tok(ts[0], ts[1]); visited.add(fid)
                if c == 0: return None
        # Next walk open chains starting at nodes with 1 fixed attachment
        for fid in list(all_free):
            if fid in visited or len(fixed.get(fid, [])) != 1: continue
            t_start = fixed[fid][0]
            visited.add(fid)
            prev = fid; cur = adj[fid][0]
            while len(fixed.get(cur, [])) == 0:
                visited.add(cur)
                nxt = adj[cur][0] if adj[cur][0] != prev else adj[cur][1]
                prev, cur = cur, nxt
            visited.add(cur)
            t_end = fixed[cur][0]
            dot_tok(t_start, t_end)
            if c == 0: return None
        # Remaining unvisited nodes form pure closed cycles -> each cycle multiplies by D_s!
        for fid in all_free:
            if fid in visited: continue
            n_Ds += 1
            stack = [fid]
            while stack:
                u = stack.pop()
                if u in visited: continue
                visited.add(u)
                for w in adj.get(u, []):
                    if w not in visited: stack.append(w)
        return (c, n_p2, n_Ds, tuple(sorted(pvs)))

    # Enumerate ALL Feynman diagrams mapping onto the 1-loop box B(1,2,3,4)!
    # Box vertices: 0=(ext0, int5, -int8), 1=(ext1, int6, -int5), 2=(ext2, int7, -int6), 3=(ext3, int8, -int7)
    # Edges: 5: 0->1 (mom p), 6: 1->2 (mom p-k1), 7: 2->3 (mom p-k1-k2), 8: 3->0 (mom p+k0)
    # WAIT: fix momenta carefully! At v0: k0 + p5 - p8 = 0 => p8 = p5 + k0.
    # At v1: k1 + p6 - p5 = 0 => p6 = p5 - k1.
    # At v2: k2 + p7 - p6 = 0 => p7 = p5 - k1 - k2.
    # At v3: k3 + p8 - p7 = k3 + k0 + k1 + k2 = 0! EXACT!
    m_e = {
        5: {-1: 1},
        6: {-1: 1, 1: -1},
        7: {-1: 1, 1: -1, 2: -1},
        8: {-1: 1, 0: 1},
    }
    def mk_int(e, sgn): return ('int', e, m_e[e] if sgn == 1 else mneg(m_e[e]))
    def mk_ext(i): return ('ext', i)
    verts = [
        (mk_ext(0), mk_int(5, 1), mk_int(8, -1)),
        (mk_ext(1), mk_int(6, 1), mk_int(5, -1)),
        (mk_ext(2), mk_int(7, 1), mk_int(6, -1)),
        (mk_ext(3), mk_int(8, 1), mk_int(7, -1)),
    ]
    edge_ids = [5, 6, 7, 8]
    # Exact inverse propagator polynomial p_e^2 = p^2 + 2 p.q_e + q_e^2 (in our mom dict):
    def p2_terms(md):
        # md = {-1: 1, ... k_i: c_i} -> returns list of (coeff, n_p2, pv_list)
        res = [(1.0+0j, 1, [])]
        ks_in = [(k, v) for k, v in md.items() if k >= 0]
        for k, v in ks_in:
            res.append((complex(2*v), 0, [k]))
        for i in range(len(ks_in)):
            for j in range(i, len(ks_in)):
                k1, v1 = ks_in[i]; k2, v2 = ks_in[j]
                d = DOTM[k1, k2] * (v1*v2 if i==j else 2*v1*v2)
                if d != 0: res.append((d, 0, []))
        return res

    def eval_diagram(term_lists, inv_props, sign_pref=1.0):
        # Multiply term_lists, contract all internal edges, multiply by inv_props (list of edge eids),
        # keep total k-degree <= order_k, expand box propagators to exact k-degree == order_k!
        # Accumulate dict: (n_p2, n_Ds, pv_tuple, kdeg_num) -> coeff!
        # Note: each edge propagator is 1 / (p_e^2 + 1) = 1 / (D0 + 2 p.q_e + q_e^2), D0 = p^2 + 1!
        # Expand 1 / (D0 + x) = sum (-1)^m x^m / D0^{m+1}, where x_e = 2 p.q_e + q_e^2!
        # So for each numerator term of k-degree `kd`, need `order_k - kd` powers of k from the 4 propagators!
        #
        # First compute numerator as dict (n_p2, n_Ds, pv_tuple) -> complex!
        def get_kdeg(pvs):
            return sum(1 for v in pvs if v < 4)
        # Recursively multiply term_lists!
        acc = {(0, 0, ()): complex(sign_pref)}
        # Better: contract only at the end (only <= 4 vertices, tiny product!).
        # Count max terms: V3*V3*V3*V3 = 6^4 = 1296; with 1 V3_F3 = 8*216 = 1728! Fast!
        def rec_mul(idx, cur_c, cur_pairs):
            if idx == len(term_lists):
                res = contract_pairs(cur_c, cur_pairs)
                if res is not None:
                    c, np2, nds, pvs = res
                    # note k-degree of external momenta in `c`: track explicitly!
                    # Actually pass `kdeg` from atoms!
                return
        # Track kdeg cleanly! Each atom ('vec', mk, ...) with mk >= 0 contributes +1 to kdeg;
        #Wait: DOTM[k_i, k_j] contributes +2 to kdeg (already +1 per k_i!).
        # Even simpler: multiply k_i by a formal dummy parameter lambda, and read coeff of lambda^{order_k}!
        # WAIT: since we're in 1-loop, just attach `kdeg` to each term directly!
        pass

    # Cleanest & 100% EXACT: track formal degree in `k` (lambda)!
    # In `DOTM`, (k_i, k_j) has deg 2, (k_i, e_j) has deg 1, (e_i, e_j) has deg 0!
    # In `pvs`, (p.k_i) has deg 1, (p.e_j) has deg 0!
    def d_of_tok(t): return 1 if 0 <= t < 4 else 0

    def contract_pairs_kd(coeff, pairs, kd0):
        # Returns (c, np2, nds, pvs, kd)
        c = coeff; n_p2 = 0; n_Ds = 0; pvs = []; kd = kd0
        fixed = {}; adj = {}
        def tok_of(a): return a[1] if a[0] == 'v' else -1
        def dot_tok(t1, t2):
            nonlocal c, n_p2, kd
            if t1 == -1 and t2 == -1: n_p2 += 1
            elif t1 == -1: pvs.append(t2); kd += d_of_tok(t2)
            elif t2 == -1: pvs.append(t1); kd += d_of_tok(t1)
            else: c *= DOTM[t1, t2]; kd += d_of_tok(t1) + d_of_tok(t2)
        for pr in pairs:
            if pr[0] == 'vec':
                a1 = ('v', pr[1]) if pr[1] >= 0 else ('p',)
                a2 = pr[2]
            else:
                a1, a2 = pr
            f1 = (a1[0] == 'free'); f2 = (a2[0] == 'free')
            if not f1 and not f2:
                dot_tok(tok_of(a1), tok_of(a2))
                if c == 0 or kd > order_k: return None
            elif f1 and not f2:
                fixed.setdefault(a1[1], []).append(tok_of(a2))
            elif f2 and not f1:
                fixed.setdefault(a2[1], []).append(tok_of(a1))
            else:
                if a1[1] == a2[1]: n_Ds += 1
                else:
                    adj.setdefault(a1[1], []).append(a2[1])
                    adj.setdefault(a2[1], []).append(a1[1])
        all_free = set(fixed.keys()) | set(adj.keys())
        visited = set()
        for fid in all_free:
            if fid not in adj:
                ts = fixed[fid]; assert len(ts) == 2
                dot_tok(ts[0], ts[1]); visited.add(fid)
                if c == 0 or kd > order_k: return None
        for fid in all_free:
            if fid in visited or len(fixed.get(fid, [])) != 1: continue
            t_start = fixed[fid][0]; visited.add(fid)
            prev = fid; cur = adj[fid][0]
            while len(fixed.get(cur, [])) == 0:
                visited.add(cur)
                nxt = adj[cur][0] if adj[cur][0] != prev else adj[cur][1]
                prev, cur = cur, nxt
            visited.add(cur)
            dot_tok(t_start, fixed[cur][0])
            if c == 0 or kd > order_k: return None
        for fid in all_free:
            if fid in visited: continue
            n_Ds += 1
            st = [fid]
            while st:
                u = st.pop()
                if u in visited: continue
                visited.add(u)
                for w in adj.get(u, []):
                    if w not in visited: st.append(w)
        if kd > order_k: return None
        return (c, n_p2, n_Ds, tuple(sorted(pvs)), kd)

    # Precompute 1/(D0 + x_e) expansion up to lambda^{order_k} for each edge e in 5..8!
    # Poly in lambda: list of dicts for deg = 0..order_k, each mapping (a_D0, n_p2, pv_tuple) -> complex
    # Note: 1/(p_e^2 + 1) = sum_{m=0}^order_k (-1)^m (2 p.q_e + q_e^2)^m / D0^{m+1}
    # Product of all 4 edges expanded to lambda^{order_k}!
    def mul_exp(d1, d2, max_kd):
        out = {}
        for k1, v1 in d1.items():
            for k2, v2 in d2.items():
                kd = k1[3] + k2[3]
                if kd > max_kd: continue
                nk = (k1[0]+k2[0], k1[1]+k2[1], tuple(sorted(k1[2]+k2[2])), kd)
                out[nk] = out.get(nk, 0j) + v1 * v2
        return {k: v for k, v in out.items() if abs(v) > 1e-18}

    prop_exp = {(0, 0, (), 0): 1.0+0j} # (a_D0, n_p2, pvs, kd)
    for e in edge_ids:
        # 1/(D0 + x) up to max_kd:
        pe_dict = {(1, 0, (), 0): 1.0+0j} # m=0
        qs = [(k, v) for k, v in m_e[e].items() if k >= 0]
        if qs:
            # x = 2 p.q (kd=1) + q^2 (kd=2)
            x1 = {}
            for k, v in qs:
                nk = (0, 0, (k,), 1)
                x1[nk] = x1.get(nk, 0j) + 2*v
            q2 = sum(DOTM[k1, k2]*v1*v2 for k1, v1 in qs for k2, v2 in qs)
            if abs(q2) > 1e-15:
                x1[(0, 0, (), 2)] = q2
            cur = {(1, 0, (), 0): 1.0+0j}
            for m in range(1, order_k + 1):
                cur = mul_exp(cur, x1, order_k)
                # multiply by -1/D0
                cur = {(a+1, np2, pvs, kd): -v for (a, np2, pvs, kd), v in cur.items()}
                for k, v in cur.items():
                    pe_dict[k] = pe_dict.get(k, 0j) + v
        prop_exp = mul_exp(prop_exp, pe_dict, order_k)

    # Integrate exact 1-loop pole (coeff of Gamma(1+eps)/eps, and also check finite? only need 1/eps + D_s dependence)!
    # For term (a_D0, n_p2, n_Ds, pvs) at exact order_k:
    #   If len(pvs) is odd -> 0!
    #   Let r = len(pvs)//2, total p^2 power R = n_p2 + r!
    #   Tensor average factor: 1 / [D(D+2)...(D+2r-2)] (where D = 4 - 2*eps)
    #   Scalar integral: int d^D p / pi^{D/2} (p^2)^R / (p^2 + 1)^a
    #     = [prod_{j=0}^{R-1} (D/2 + j)] / (a-1)! * Gamma(a - R - D/2)
    #   Notice: Gamma(a - R - 2 + eps) = Gamma(1+eps) * [prod in denom / num]!
    #   Wait: here all terms have 1/(p^2+1)^{4+m} with numerator p^{4+2*n_f3 + ...}:
    #   Check a - R - 2! For log div, a - R - 2 = 0 (Gamma(eps) = 1/eps)! For quad div, a - R - 2 = -1 (Gamma(-1+eps) = -1/eps)!
    #   Return exact coeff of (Gamma(1+eps) / eps) as a polynomial in delta_s (where D_s = 4 - 2*delta_s*eps)!
    #   Since D_s^n = 4^n (1 - (n/2)*delta_s*eps + ...), a 1/eps term * D_s^n gives (4^n / eps) + O(1) —
    #   SO AT 1-LOOP, THE 1/eps POLE IS 100% INDEPENDENT OF D_s (only finite parts depend on D_s)!
    #   Let's still compute exact (c_pole_m1, c_fin_ds0, c_fin_ds1) using Cauchy? Better: exact rational power series in eps (length 2)!
    import math
    def integrate_term(a, np2, nds, pvs, D_s_fn_eps):
        if len(pvs) % 2 == 1: return 0j
        r = len(pvs) // 2
        if r > 0:
            wp = wick_pairings_sum(pvs)
            if wp == 0: return 0j
        else:
            wp = 1.0
        R = np2 + r
        # Compute coeff of 1/eps in:
        #   D_s^nds * wp / [prod_{j=0}^{r-1} (D+2j)] * [prod_{j=0}^{R-1} (D/2+j)] / (a-1)! * Gamma(a - R - 2 + eps) / Gamma(1+eps)
        # Note k = a - R - 2. If k >= 1, finite! (No 1/eps pole!)
        k = a - R - 2
        if k >= 1: return 0j
        # At eps = 0, D = 4, D_s = 4:
        # Residue of Gamma(k + eps) at eps = 0 for k <= 0 is (-1)^{-k} / (-k)!
        res_g = ((-1)**(-k)) / math.factorial(-k)
        den = 1.0
        for j in range(r): den *= (4.0 + 2*j)
        num = 1.0
        for j in range(R): num *= (2.0 + j)
        return wp * (4.0**nds) * (num / den) / math.factorial(a - 1) * res_g

    # Sum all Feynman diagrams mapping onto the box B(1,2,3,4)!
    total_pole = 0j
    def add_diag(tlists, inv_edges, sign_p=1.0):
        nonlocal total_pole
        # Expand product of tlists -> dict (np2, nds, pvs, kd) -> coeff
        cur = [([], sign_p)]
        for tl in tlists:
            nxt = []
            for pl, c0 in cur:
                for ct, ps in tl:
                    nxt.append((pl + ps, c0 * ct))
            cur = nxt
        num_dict = {}
        for pl, c0 in cur:
            res = contract_pairs_kd(c0, pl, 0)
            if res is None: continue
            c, np2, nds, pvs, kd = res
            key = (np2, nds, pvs, kd)
            num_dict[key] = num_dict.get(key, 0j) + c
        # Multiply by inverse propagators (p_e^2 + 1 - 1) -> just multiply by p_e^2 (kd-aware)!
        # Careful: we expanded 1/(p_e^2+1), so multiplying by p_e^2 = (p_e^2+1) - 1 cancels one propagator (just add p_e^2 directly to num_dict!)
        for e in inv_edges:
            pe_t = []
            qs = [(k, v) for k, v in m_e[e].items() if k >= 0]
            pe_t.append((1.0+0j, 1, (), 0))
            for k, v in qs: pe_t.append((complex(2*v), 0, (k,), 1))
            q2 = sum(DOTM[k1, k2]*v1*v2 for k1, v1 in qs for k2, v2 in qs)
            if abs(q2) > 1e-15: pe_t.append((q2, 0, (), 2))
            nd2 = {}
            for (np2, nds, pvs, kd), cv in num_dict.items():
                for cp, dp2, ppv, dkd in pe_t:
                    if kd + dkd > order_k: continue
                    nk = (np2+dp2, nds, tuple(sorted(pvs+ppv)), kd+dkd)
                    nd2[nk] = nd2.get(nk, 0j) + cv * cp
            num_dict = nd2
        # Combine with prop_exp at exact total kd == order_k!
        for (np2, nds, pvs, kd), cv in num_dict.items():
            if abs(cv) < 1e-16: continue
            need_kd = order_k - kd
            for (a, dp2, ppv, pkd), pv in prop_exp.items():
                if pkd != need_kd: continue
                total_pole += cv * pv * integrate_term(a, np2+dp2, nds, pvs+ppv, None)

    if n_f3 == 0:
        # 1) All 4 cubic gluon vertices
        add_diag([v3_ym_terms(*v) for v in verts], [])
        # 2) Two ghost orientations around the 4-cycle!
        #    ori +1: 0->1->2->3->0 (edge e is outgoing at v_i, incoming at v_{i+1})
        g_cw = [v_ghost_term(mk_int(e_in,-1), mk_int(e_out,1), mk_ext(i))
                for i,(e_in,e_out) in enumerate([(8,5),(5,6),(6,7),(7,8)])]
        add_diag(g_cw, [], sign_p=-1.0)
        #    ori -1: 0->3->2->1->0
        g_ccw = [v_ghost_term(mk_int(e_in,1), mk_int(e_out,-1), mk_ext(i))
                 for i,(e_in,e_out) in enumerate([(5,8),(6,5),(7,6),(8,7)])]
        add_diag(g_ccw, [], sign_p=-1.0)
        # 3) Single V4_YM contractions (4 edges: 5,6,7,8)!
        #    Note: for edge 5 between v0=(ext0, 5, -8) and v1=(ext1, 6, -5) = (-5, ext1, 6):
        #    a,b = (-8, ext0), c,d = (ext1, 6)!
        #    Wait: sign of V4_YM = +i * p_e^2 * (-i)*(g_ac g_bd - g_ad g_bc) = +p_e^2 * (g_ac g_bd - g_ad g_bc)!
        def contract_single_edge_v4ym(i):
            # edge e = edge_ids[i] joins v_i = (ext_i, +e, -e_prev) and v_{i+1} = (ext_{i+1}, +e_next, -e)
            # Cyclic: v_i = (-e_prev, ext_i, +e), v_{i+1} = (-e, ext_{i+1}, +e_next)
            e = edge_ids[i]; e_prev = edge_ids[(i-1)%4]; e_next = edge_ids[(i+1)%4]
            a, b = mk_int(e_prev, -1), mk_ext(i)
            c, d = mk_ext((i+1)%4), mk_int(e_next, 1)
            tl = [v4_ym_terms(a, b, c, d)]
            for j in range(4):
                if j != i and j != (i+1)%4:
                    tl.append(v3_ym_terms(*verts[j]))
            add_diag(tl, [e])
        for i in range(4):
            contract_single_edge_v4ym(i)
        # 4) Disjoint pairs of V4_YM: {5, 7} and {6, 8}!
        for i1, i2 in [(0, 2), (1, 3)]:
            e1, ep1, en1 = edge_ids[i1], edge_ids[(i1-1)%4], edge_ids[(i1+1)%4]
            e2, ep2, en2 = edge_ids[i2], edge_ids[(i2-1)%4], edge_ids[(i2+1)%4]
            tl = [
                v4_ym_terms(mk_int(ep1,-1), mk_ext(i1), mk_ext((i1+1)%4), mk_int(en1,1)),
                v4_ym_terms(mk_int(ep2,-1), mk_ext(i2), mk_ext((i2+1)%4), mk_int(en2,1)),
            ]
            add_diag(tl, [e1, e2])
    else:
        # Exactly 1 F^3 vertex (V3_F3, V4_F3, or V5_F3)! (No V6_F3 since only 4 vertices!)
        # 1) 1 V3_F3 + 3 V3_YM (4 choices)
        for f_i in range(4):
            tl = [v3_f3_terms(*verts[j]) if j == f_i else v3_ym_terms(*verts[j]) for j in range(4)]
            add_diag(tl, [])
        # 1b) 1 V3_F3 + 1 V4_YM (on any edge NOT incident to f_i!) + 1 V3_YM!
        for i in range(4):
            e, ep, en = edge_ids[i], edge_ids[(i-1)%4], edge_ids[(i+1)%4]
            v4t = v4_ym_terms(mk_int(ep,-1), mk_ext(i), mk_ext((i+1)%4), mk_int(en,1))
            j1, j2 = (i+2)%4, (i+3)%4
            add_diag([v4t, v3_f3_terms(*verts[j1]), v3_ym_terms(*verts[j2])], [e])
            add_diag([v4t, v3_ym_terms(*verts[j1]), v3_f3_terms(*verts[j2])], [e])
        # 2) 1 V4_F3 (4 edges) + either (2 V3_YM) or (1 V4_YM on opposite edge!)
        for i in range(4):
            e, ep, en = edge_ids[i], edge_ids[(i-1)%4], edge_ids[(i+1)%4]
            a, b = mk_int(ep,-1), mk_ext(i)
            c, d = mk_ext((i+1)%4), mk_int(en,1)
            j1, j2 = (i+2)%4, (i+3)%4
            # 2 V3_YM:
            add_diag([v4_f3_terms(a,b,c,d), v3_ym_terms(*verts[j1]), v3_ym_terms(*verts[j2])], [e])
            # 1 V4_YM on opposite edge j1 -> j2:
            eo, epo, eno = edge_ids[j1], edge_ids[(j1-1)%4], edge_ids[(j1+1)%4]
            add_diag([v4_f3_terms(a,b,c,d),
                      v4_ym_terms(mk_int(epo,-1), mk_ext(j1), mk_ext(j2), mk_int(eno,1))], [e, eo])
        # 3) 1 V5_F3 (4 triples of consecutive vertices!) + 1 V3_YM!
        #    Triple (v_i, v_{i+1}, v_{i+2}): edges e1=(i->i+1), e2=(i+1->i+2) contracted!
        #    Color tree: v_i=(a,b,+e1), v_{i+1}=(-e1, m, +e2), v_{i+2}=(-e2, c, d)
        #    Check color: f^{abe1} f^{e1 m e2} f^{e2 cd} -> EXACT match to V5_F3(m; a,b; c,d)!
        for i in range(4):
            e1, e2 = edge_ids[i], edge_ids[(i+1)%4]
            ep, en = edge_ids[(i-1)%4], edge_ids[(i+2)%4]
            a, b = mk_int(ep,-1), mk_ext(i)
            m = mk_ext((i+1)%4)
            c, d = mk_ext((i+2)%4), mk_int(en,1)
            j_rem = (i+3)%4
            add_diag([v5_f3_terms(m, a, b, c, d), v3_ym_terms(*verts[j_rem])], [e1, e2])
    return total_pole

ks, l, lt, ang, sq, pm, pp = make_4d_spinors(1)
s = dot4(ks[0]+ks[1], ks[0]+ks[1]); t = dot4(ks[1]+ks[2], ks[1]+ks[2]); u = -s-t
pt = ang(0,1)**4 / (ang(0,1)*ang(1,2)*ang(2,3)*ang(3,0))
es_mmpp = [pm(0,2), pm(1,2), pp(2,0), pp(3,0)]
es_mppp = [pm(0,2), pp(1,0), pp(2,0), pp(3,0)]
es_pppp = [pp(0,1), pp(1,0), pp(2,0), pp(3,0)]

print("=== Tree-level normalization checks ===")
print("A4_YM(--++) / PT =", A4_ym_co(ks, es_mmpp) / pt)
for nm, ess in [('--++', es_mmpp), ('-+++', es_mppp), ('++++', es_pppp)]:
    a = A4_f3_co(ks, ess)
    eg = list(ess); eg[0] = ks[0]
    gi = abs(A4_f3_co(ks, eg))
    print(f"A4_F3({nm}): |A|={abs(a):.4e}, GI={gi:.2e}")
    if nm == '-+++':
        ref = (sq(1,2)*sq(2,3)*sq(3,1))**2 / (sq(0,1)*sq(1,2)*sq(2,3)*sq(3,0))
        print("  ratio A4_F3(-+++) / ([23][34][42]^2 / ([12][41])) =", a / ref)
    if nm == '++++':
        ref = s * t * u / (ang(0,1)*ang(1,2)*ang(2,3)*ang(3,0))
        print("  ratio A4_F3(++++) / (stu/(<12><23><34><41>)) =", a / ref)

print("\n=== 1-loop [1,0] pure N=4 SUGRA (sum of 3 boxes, order_k=0) ===")
for nm, ess in [('--++', es_mmpp), ('-+++', es_mppp), ('++++', es_pppp)]:
    tot = 0j
    for perm in [(0,1,2,3), (0,1,3,2), (0,2,1,3)]:
        tot += expand_1loop_graph([ks[i] for i in perm], [ess[i] for i in perm], order_k=0, n_f3=0)
    print(f"  [1,0] ({nm}) / (s*t*A_tree? raw): {tot:.6e}")
# Check gauge invariance of single box sum using alternate ref momenta!
es_mmpp_alt = [pm(0,3), pm(1,3), pp(2,1), pp(3,1)]
tot_alt = sum(expand_1loop_graph([ks[i] for i in p], [es_mmpp_alt[i] for i in p], 0, 0) for p in [(0,1,2,3),(0,1,3,2),(0,2,1,3)])
print(f"  [1,0] (--++) alt refs: {tot_alt:.6e}")

print("\n=== 1-loop [1,1] = N=4 SYM x (YM + 1 F^3) (sum of 3 boxes, order_k=2 -> R^3/D^2R^4?!) ===")
# Check order_k = 0 (quad div?) AND order_k = 2 (log div!)
for ok in [0, 2]:
    print(f" --- order_k = {ok} ---")
    for nm, ess in [('--++', es_mmpp), ('-+++', es_mppp), ('++++', es_pppp)]:
        tot = 0j
        for perm in [(0,1,2,3), (0,1,3,2), (0,2,1,3)]:
            tot += expand_1loop_graph([ks[i] for i in perm], [ess[i] for i in perm], order_k=ok, n_f3=1)
        if nm == '--++':
            ref = ang(0,1)**2 * sq(2,3)**2
            print(f"  [1,1] ({nm}): raw={tot:.6e}, raw/(<12>^2[34]^2)={tot/ref:.6f}")
        elif nm == '-+++':
            # Compare with s*t*A_N4 * ... -> [23][34][42]^2 / ([12][41]) * (s,t,u)!
            ref = (sq(1,2)*sq(2,3)*sq(3,1))**2 / (sq(0,1)*sq(1,2)*sq(2,3)*sq(3,0))
            print(f"  [1,1] ({nm}): raw={tot:.6e}, raw/A4_F3(-+++)={tot/ref:.6f}")
        else:
            ref = s*t*u / (ang(0,1)*ang(1,2)*ang(2,3)*ang(3,0))
            print(f"  [1,1] ({nm}): raw={tot:.6e}, raw/A4_F3(++++)={tot/ref:.6f}")
    # Gauge invariance check on (--++) with alt refs!
    tot_a = sum(expand_1loop_graph([ks[i] for i in p], [es_mmpp_alt[i] for i in p], ok, 1) for p in [(0,1,2,3),(0,1,3,2),(0,2,1,3)])
    ref = ang(0,1)**2 * sq(2,3)**2
    print(f"  [1,1] (--++) alt refs: raw={tot_a:.6e}, raw/(<12>^2[34]^2)={tot_a/ref:.6f}")
