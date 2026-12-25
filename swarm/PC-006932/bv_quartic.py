"""Clean library implementing the exact quartic-order BV_infty^□ isomorphism on Omega^bullet(R^{D|1}).

No top-level side effects on import. Builds on superform_engine.py.

Algebraic data on Omega^bullet(R^{D|1}):
  1. Strict BV^□ algebra (Omega^bullet, Q, b, mu, beta_2):
       Q = d + Delta,  d = C^mu d_mu + M d/dc,  Delta = c box - M d^dagger
       b = d/dc,       [Q, b] = box
       mu = e^h o wedge o (e^{-h} x e^{-h}),  h = c d^dagger
       beta_2 = [b, mu]
     (arXiv:2601.02478 Eqs. (3)-(12))

  2. C_infty shift f_2 = c * theta_2 (arXiv:2601.02478 Eq. (21)):
       theta_2(F, chi) = (-1)^{|F|} (d_C^mu F)(d_{C,mu} chi)   for F in K, chi in I
       theta_2(chi, F) = (-1)^{|F||chi|} theta_2(F, chi)
       theta_2(chi_1, chi_2) = -(1/2) M (d_C^mu d_C^nu chi_1)(d_{C,mu} d_{C,nu} chi_2)
       theta_2(F_1, F_2) = 0
     yielding:
       m_2 = mu + partial(f_2)
       b_2 = [b, m_2] = beta_2 - partial(theta_2) + [box, f_2]
       M_3 = m_2 o_1 f_2 + f_2 o_1 mu,   m_{3h} = M_3 (1 - pi)
       m_3(1,2,3) = m_{3h}(1,2|3) - (-1)^{|1|(|2|+|3|)} m_{3h}(2,3|1)  (matches Eq. (24))

  3. Induced weight-2 BV_infty^□ maps on Omega^bullet:
       theta_3^ind = -[b, M_3] - 3 pi(f_2 o_1 beta_2 - m_2 o_1 theta_2)
       b_3^ind     = -[b, theta_{3s}^ind] = +3 pi(theta_2 o_1 beta_2 - b_2 o_1 theta_2)
     Note: theta_{3h}^ind = -[b, m_{3h}] ALREADY preserves I; theta_{3s}^ind and b_3^ind
     do NOT preserve I.

  4. Exact totally graded-symmetric, degree -3, purely algebraic (0-derivative)
     BV_infty^□ isomorphism shift sigma_3 = c * tau_3 on Omega^bullet:
       sigma_3 = c * (  +(1/2) G_tri |_{srm in {(10,10,20),(10,11,20),(10,20,20)}}
                        -(1/2) G_tri |_{srm in {(10,10,21),(10,10,30)}}
                        -      G_M2  |_{srm = (10,20,30)} )
     where srm = sorted(((r_1,m_1),(r_2,m_2),(r_3,m_3))) (c-powers p_a in {0,1} pass through,
     with c^2 = 0 annihilating sum p_a >= 2), and G_tri, G_M2 are the S_3-graded-symmetrized
     graph contractions (e12,e23,e13) = (1,0,1) [M^0] and (2,0,1) [M^1].

  5. Transformed BV_infty^□ maps (linearized curved-MC gauge shift at arity 3 with
     Lambda_3 = sigma_3 + [b, h(sigma_3)], equivalently the weight-2 cBV_infty
     infty-isotopy shift (f^0_{1,2}, f^0_{1,1,1}, g^0_{1,1,1}) = (sigma_3, tau_3, -[box, sigma_3])
     in arXiv:2512.12948 Thm. 33 / Def. 43):
       theta_3^new  = theta_3^ind + partial(sigma_3)
       theta_3s^new = theta_3s^ind + partial(sigma_3)
       theta_3h^new = theta_3h^ind = -[b, m_{3h}]
       b_3^new      = -[b, theta_3s^new]
                    = b_3^ind - [box, sigma_3] + partial([b, sigma_3])

     Every map (Q, b, box, m_2, b_2, m_3, m_{3h}, theta_3^new, theta_3s^new,
     theta_3h^new, b_3^new) preserves the ideal I = Omega^{>=2} for ALL superform
     degrees N_a >= 0 (including arbitrary powers of M and c), ALL ghost numbers,
     and ALL spacetime dimensions D!
"""

from itertools import combinations, permutations
import sympy as sp
from superform_engine import (
    make_input, Form, d_op, d_dag_op, Delta_op, Q_op, b_op, h_op, box_op,
    mu_op, beta2_op, theta2_2601, f2_2601, m2_2601, b2_2601, m3_2601,
    partial_bilin, partial_trilin, comm_b, comm_b_trilin,
    box_comm_bilin, box_comm_trilin, mul_c_left, mul_M_left, dot_expr,
)


def pform(f: Form, kv) -> Form:
    return Form(f.terms, kv)


def sym_proj(map3, f1: Form, f2: Form, f3: Form) -> Form:
    """Cyclic graded-symmetric projector pi for maps graded-symmetric in (1,2)."""
    g1, g2, g3 = f1.ghost_deg(), f2.ghost_deg(), f3.ghost_deg()
    s_a = -1 if (g1 * (g2 + g3)) % 2 else 1
    s_b = -1 if (g3 * (g1 + g2)) % 2 else 1
    t1 = map3(f1, f2, f3)
    kv = t1.k_vecs
    return (t1 + pform(map3(f2, f3, f1), kv).scale(s_a)
               + pform(map3(f3, f1, f2), kv).scale(s_b)).scale(sp.Rational(1, 3))


def hook_proj(map3, f1: Form, f2: Form, f3: Form) -> Form:
    return map3(f1, f2, f3) - sym_proj(map3, f1, f2, f3)


def d_s_general(map3, f1: Form, f2: Form, f3: Form) -> Form:
    s = sum(dot_expr(k1, k2) for k1 in f1.k_vecs for k2 in f2.k_vecs)
    return map3(f1, f2, f3).scale(2 * s)


def d_s_pi(map3, f1: Form, f2: Form, f3: Form) -> Form:
    return sym_proj(lambda a, b, c: d_s_general(map3, a, b, c), f1, f2, f3)


def contract_graph(f1: Form, f2: Form, f3: Form, e12: int, e23: int, e13: int) -> Form:
    kv = f1.k_vecs + f2.k_vecs + f3.k_vecs
    raw = {}
    need1, need2, need3 = e12 + e13, e12 + e23, e13 + e23

    def split_subsets(n, k1, k2):
        for s1 in combinations(range(n), k1):
            rem1 = [i for i in range(n) if i not in s1]
            for s2_pos in combinations(range(len(rem1)), k2):
                s2 = tuple(rem1[j] for j in s2_pos)
                rem = tuple(rem1[j] for j in range(len(rem1)) if j not in s2_pos)
                perm = s1 + s2 + rem
                inv = sum(1 for x in range(n) for y in range(x + 1, n) if perm[x] > perm[y])
                yield s1, s2, rem, (-1 if inv % 2 else 1)

    for (p1, m1, c1), a1 in f1.terms.items():
        if len(c1) < need1:
            continue
        for (p2, m2, c2), a2 in f2.terms.items():
            if len(c2) < need2 or p1 + p2 >= 2:
                continue
            for (p3, m3, c3), a3 in f3.terms.items():
                if len(c3) < need3 or p1 + p2 + p3 >= 2:
                    continue
                sp1 = -1 if (need1 * p1) % 2 else 1
                sp2 = -1 if (need2 * p2) % 2 else 1
                sp3 = -1 if (need3 * p3) % 2 else 1
                for i12, i13, r1, s1 in split_subsets(len(c1), e12, e13):
                    for j12, j23, r2, s2 in split_subsets(len(c2), e12, e23):
                        for k13, k23, r3, s3 in split_subsets(len(c3), e13, e23):
                            nc1 = tuple(c1[i] for i in r1)
                            nc2 = tuple(c2[i] for i in r2)
                            nc3 = tuple(c3[i] for i in r3)
                            sm = (-1 if (len(nc1) * p2) % 2 else 1) * (-1 if ((len(nc1) + len(nc2)) * p3) % 2 else 1)
                            for pj12 in permutations(range(e12)):
                                inv12 = sum(1 for x in range(e12) for y in range(x + 1, e12) if pj12[x] > pj12[y])
                                d12 = sp.Integer(1)
                                for a in range(e12):
                                    d12 *= dot_expr(c1[i12[a]], c2[j12[pj12[a]]])
                                for pk13 in permutations(range(e13)):
                                    inv13 = sum(1 for x in range(e13) for y in range(x + 1, e13) if pk13[x] > pk13[y])
                                    d13 = sp.Integer(1)
                                    for a in range(e13):
                                        d13 *= dot_expr(c1[i13[a]], c3[k13[pk13[a]]])
                                    for pk23 in permutations(range(e23)):
                                        inv23 = sum(1 for x in range(e23) for y in range(x + 1, e23) if pk23[x] > pk23[y])
                                        d23 = sp.Integer(1)
                                        for a in range(e23):
                                            d23 *= dot_expr(c2[j23[a]], c3[k23[pk23[a]]])
                                        sgn = s1 * s2 * s3 * sp1 * sp2 * sp3 * sm * (-1 if (inv12 + inv13 + inv23) % 2 else 1)
                                        key = (p1 + p2 + p3, m1 + m2 + m3, nc1 + nc2 + nc3)
                                        raw[key] = raw.get(key, sp.Integer(0)) + sgn * a1 * a2 * a3 * d12 * d13 * d23
    return Form.from_terms(raw, kv)


def sym_S3(fn, f1: Form, f2: Form, f3: Form) -> Form:
    gs = (f1.ghost_deg(), f2.ghost_deg(), f3.ghost_deg())
    fs = (f1, f2, f3)
    kv = f1.k_vecs + f2.k_vecs + f3.k_vecs
    res = Form.zero(kv)
    perms = [
        ((0, 1, 2), 1),
        ((1, 0, 2), -1 if (gs[0] * gs[1]) % 2 else 1),
        ((0, 2, 1), -1 if (gs[1] * gs[2]) % 2 else 1),
        ((1, 2, 0), -1 if (gs[0] * (gs[1] + gs[2])) % 2 else 1),
        ((2, 0, 1), -1 if (gs[2] * (gs[0] + gs[1])) % 2 else 1),
        ((2, 1, 0), -1 if (gs[0] * gs[1] + gs[0] * gs[2] + gs[1] * gs[2]) % 2 else 1),
    ]
    for (i, j, k), sgn in perms:
        res = res + pform(fn(fs[i], fs[j], fs[k]), kv).scale(sgn)
    return res


def make_graph_op(e12: int, e23: int, e13: int, m_out_extra: int = 0):
    need2, need3 = e12 + e23, e13 + e23

    def raw(f1: Form, f2: Form, f3: Form) -> Form:
        g1, g2 = f1.ghost_deg(), f2.ghost_deg()
        r = contract_graph(f1, f2, f3, e12, e23, e13).scale(-1 if (need2 * g1 + need3 * (g1 + g2)) % 2 else 1)
        for _ in range(m_out_extra):
            r = mul_M_left(r)
        return r

    return lambda a, b, c: sym_S3(raw, a, b, c)


G_tri = make_graph_op(1, 0, 1, 0)
G_M2 = make_graph_op(2, 0, 1, 1)


def sigma3_exact(f1: Form, f2: Form, f3: Form) -> Form:
    """Exact degree -3 totally graded-symmetric algebraic shift sigma_3 = c * tau_3."""
    res = Form.zero(f1.k_vecs + f2.k_vecs + f3.k_vecs)
    for k1, v1 in f1.terms.items():
        rm1 = (len(k1[2]), k1[1])
        for k2, v2 in f2.terms.items():
            rm2 = (len(k2[2]), k2[1])
            for k3, v3 in f3.terms.items():
                rm3 = (len(k3[2]), k3[1])
                srm = tuple(sorted((rm1, rm2, rm3)))
                if srm in {((1, 0), (1, 0), (2, 0)), ((1, 0), (1, 1), (2, 0)), ((1, 0), (2, 0), (2, 0))}:
                    res = res + mul_c_left(G_tri(Form({k1: v1}, f1.k_vecs),
                                                 Form({k2: v2}, f2.k_vecs),
                                                 Form({k3: v3}, f3.k_vecs))).scale(sp.Rational(1, 2))
                elif srm in {((1, 0), (1, 0), (2, 1)), ((1, 0), (1, 0), (3, 0))}:
                    res = res + mul_c_left(G_tri(Form({k1: v1}, f1.k_vecs),
                                                 Form({k2: v2}, f2.k_vecs),
                                                 Form({k3: v3}, f3.k_vecs))).scale(-sp.Rational(1, 2))
                elif srm == ((1, 0), (2, 0), (3, 0)):
                    res = res - mul_c_left(G_M2(Form({k1: v1}, f1.k_vecs),
                                                Form({k2: v2}, f2.k_vecs),
                                                Form({k3: v3}, f3.k_vecs)))
    return res


def tau3_exact(f1: Form, f2: Form, f3: Form) -> Form:
    """tau_3 = [b, sigma_3] (degree -4, totally graded-symmetric, algebraic)."""
    return comm_b_trilin(sigma3_exact, -3, f1, f2, f3)


def M3_op(a: Form, b: Form, c: Form) -> Form:
    return m2_2601(f2_2601(a, b), c) + f2_2601(mu_op(a, b), c)


def m3h_op(a: Form, b: Form, c: Form) -> Form:
    return hook_proj(M3_op, a, b, c)


def theta3_ind(a: Form, b: Form, c: Form) -> Form:
    t1 = -comm_b_trilin(M3_op, -1, a, b, c)
    t2 = sym_proj(lambda x, y, z: f2_2601(beta2_op(x, y), z) - m2_2601(theta2_2601(x, y), z), a, b, c).scale(-3)
    return t1 + t2


def b3_ind(a: Form, b: Form, c: Form) -> Form:
    return sym_proj(lambda x, y, z: -(theta2_2601(beta2_op(x, y), z) - b2_2601(theta2_2601(x, y), z)), a, b, c).scale(-3)


def theta3_new(a: Form, b: Form, c: Form) -> Form:
    return theta3_ind(a, b, c) + partial_trilin(sigma3_exact, -3, a, b, c)


def theta3s_new(a: Form, b: Form, c: Form) -> Form:
    return sym_proj(theta3_ind, a, b, c) + partial_trilin(sigma3_exact, -3, a, b, c)


def theta3h_new(a: Form, b: Form, c: Form) -> Form:
    return hook_proj(theta3_ind, a, b, c)


def b3_new(a: Form, b: Form, c: Form) -> Form:
    return b3_ind(a, b, c) - box_comm_trilin(sigma3_exact, a, b, c) + partial_trilin(tau3_exact, -4, a, b, c)


def k3_op(f1: Form, f2: Form, f3: Form) -> Form:
    g1, g2, g3 = f1.ghost_deg(), f2.ghost_deg(), f3.ghost_deg()
    s_a = -1 if (g1 * (g2 + g3)) % 2 else 1
    s_b = -1 if (g3 * (g1 + g2)) % 2 else 1
    t1 = b2_2601(m2_2601(f1, f2), f3)
    kv = t1.k_vecs
    return t1 - pform(m2_2601(b2_2601(f2, f3), f1), kv).scale(s_a) - pform(m2_2601(b2_2601(f3, f1), f2), kv).scale(s_b)


def jac_b2_op(f1: Form, f2: Form, f3: Form) -> Form:
    g1, g2, g3 = f1.ghost_deg(), f2.ghost_deg(), f3.ghost_deg()
    s_a = -1 if (g1 * (g2 + g3)) % 2 else 1
    s_b = -1 if (g3 * (g1 + g2)) % 2 else 1
    t1 = b2_2601(b2_2601(f1, f2), f3)
    kv = t1.k_vecs
    return t1 + pform(b2_2601(b2_2601(f2, f3), f1), kv).scale(s_a) + pform(b2_2601(b2_2601(f3, f1), f2), kv).scale(s_b)
