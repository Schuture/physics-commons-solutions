#!/usr/bin/env python3
"""Three rational checks of the planar pentabox eight cut.

Use the one-variable reduction of Frellesvig et al., arXiv:1901.11510,
Sec. 15.1 and App. B.2. At each point, recompute the fiber in linear
coordinates, evaluate the GHLP 59-61 forms, their intersection duals,
the insertion coefficients, the homogeneous DE and the untwisted 4D
zeros. See 08 for the symbolic convention check and 09 for reduced paths.
"""
import json
from pathlib import Path
import re
import sympy as sp
from baikov_intersection import intersection_matrix_1d

HERE = Path(__file__).resolve().parent


# --- 1. Exact 5-pt rational spinor-helicity kinematic generator ---
def _sh_mom(lam, til):
    return sp.Matrix([[lam[0] * til[0], lam[0] * til[1]], [lam[1] * til[0], lam[1] * til[1]]])


def _sh_dot(A, B):
    return sp.Rational(1, 2) * (A[0, 0] * B[1, 1] + A[1, 1] * B[0, 0] - A[0, 1] * B[1, 0] - A[1, 0] * B[0, 1])


def make_5pt_point(seed=1):
    """Return (vs_list, Delta_5, tr5) with exact rational momenta and rational tr5."""
    if seed == 0:
        lams = [(1, 0), (0, 1), (1, 1), (1, 2), (2, 1)]
        tils_123 = [(1, 0), (0, 1), (1, 3)]
    elif seed == 1:
        # Strict Euclidean region: all v_i < 0, Delta_5 > 0!
        lams = [(1, 0), (0, 1), (1, 2), (2, 3), (3, 1)]
        tils_123 = [(1, 1), (2, -1), (1, 4)]
    elif seed == 2:
        lams = [(1, 0), (0, 1), (2, 1), (1, -1), (3, 2)]
        tils_123 = [(2, 1), (1, -2), (3, 1)]
    elif seed == 3:
        lams = [(1, 0), (0, 1), (1, 3), (3, 2), (2, 5)]
        tils_123 = [(1, 2), (3, -1), (2, 1)]
    else:
        raise ValueError(seed)
    t4x, t4y, t5x, t5y = sp.symbols("t4x t4y t5x t5y")
    tils = list(tils_123) + [(t4x, t4y), (t5x, t5y)]
    Psum = sum((_sh_mom(lams[i], tils[i]) for i in range(5)), sp.zeros(2, 2))
    sol = sp.solve([Psum[0, 0], Psum[0, 1], Psum[1, 0], Psum[1, 1]], [t4x, t4y, t5x, t5y])
    tils = list(tils_123) + [(sol[t4x], sol[t4y]), (sol[t5x], sol[t5y])]
    Ms = [_sh_mom(lams[i], tils[i]) for i in range(5)]
    vs = [sp.Rational(2) * _sh_dot(Ms[i], Ms[(i + 1) % 5]) for i in range(5)]
    v1, v2, v3, v4, v5 = vs
    Delta = (
        v1**2 * (v2 - v5)**2
        + (v2 * v3 + v4 * (-v3 + v5))**2
        + 2 * v1 * (-(v2**2 * v3) + v4 * (v3 - v5) * v5 + v2 * (v4 * v5 + v3 * (v4 + v5)))
    )
    ang = lambda i, j: lams[i][0] * lams[j][1] - lams[i][1] * lams[j][0]
    sqb = lambda i, j: tils[i][1] * tils[j][0] - tils[i][0] * tils[j][1]
    tr5 = sqb(0, 1) * ang(1, 2) * sqb(2, 3) * ang(3, 0) - ang(0, 1) * sqb(1, 2) * ang(2, 3) * sqb(3, 0)
    assert tr5**2 == Delta
    return vs, Delta, tr5


def build_pentabox_1d_model(vs_vals, tr5_val, eps_sym=None):
    """
    Given numeric/rational 5-pt invariants vs_vals = [v1,v2,v3,v4,v5] and tr5_val (sqrt(Delta_5)),
    derive the EXACT Baikov quantities on the 8-cut and the EXACT 1D effective twist
    u_eff(z9) (including the kinematic prefactor K(v)^(-eps) and the signed Jacobian).
    """
    eps = eps_sym if eps_sym is not None else sp.Symbol("eps")
    v1, v2, v3, v4, v5 = vs_vals
    z1, z2, z3, z4, z5, z6, z7, z8, z9, z10, z11 = sp.symbols("z1:12")
    s12, s23, s34, s45, s51 = v1, v2, v3, v4, v5
    s13 = v4 - v1 - v2
    s24 = v5 - v2 - v3
    s14 = v2 - v4 - v5
    s123 = v4

    k1sq = -z1
    k1p1 = (-z2 + z1) / 2
    k1p12 = (-z3 + z1 - s12) / 2
    k1p123 = (-z4 + z1 - s123) / 2
    k1p1234 = (-z9 + z1) / 2
    k1p2 = k1p12 - k1p1
    k1p3 = k1p123 - k1p12
    k1p4 = k1p1234 - k1p123

    k2sq = -z5
    k2p1 = (-z10 + z5) / 2
    k2p12 = (-z11 + z5 - s12) / 2
    k2p123 = (-z6 + z5 - s123) / 2
    k2p1234 = (-z7 + z5) / 2
    k2p2 = k2p12 - k2p1
    k2p3 = k2p123 - k2p12
    k2p4 = k2p1234 - k2p123
    k1k2 = (z8 - z1 - z5) / 2

    sub0 = {z1: 0, z2: 0, z3: 0, z4: 0, z5: 0, z6: 0, z7: 0, z8: 0}
    Gp = sp.Matrix([
        [0, s12 / 2, s13 / 2, s14 / 2],
        [s12 / 2, 0, s23 / 2, s24 / 2],
        [s13 / 2, s23 / 2, 0, s34 / 2],
        [s14 / 2, s24 / 2, s34 / 2, 0],
    ])
    Gp_inv = Gp.inv()
    Delta = sp.Integer(16) * Gp.det()
    assert Delta == tr5_val**2

    u1 = sp.Matrix([k1p1, k1p2, k1p3, k1p4]).subs(sub0)
    u2 = sp.Matrix([k2p1, k2p2, k2p3, k2p4]).subs(sub0)
    mu11 = sp.factor((u1.T * Gp_inv * u1)[0, 0])
    mu22 = sp.factor((u2.T * Gp_inv * u2)[0, 0])
    mu12 = sp.factor((u1.T * Gp_inv * u2)[0, 0])

    # Factor mu22(z10, z11) into two linear factors over Q!
    p22 = sp.Poly(mu22, z10, z11)
    # Solve mu22 = 0 for z11 as function of z10 (quadratic with perfect-square discriminant!)
    sol_z11 = sp.solve(mu22, z11)
    assert len(sol_z11) == 2
    # Form linear factors L1 = z11 - r1(z10), L2 = z11 - r2(z10), clearing denominators
    L1 = sp.numer(sp.cancel(z11 - sol_z11[0]))
    L2 = sp.numer(sp.cancel(z11 - sol_z11[1]))
    x1, x2 = sp.symbols("x1 x2")
    sol_xy = sp.solve([L1 - x1, L2 - x2], [z10, z11])
    J_xy = abs(sp.Matrix([sol_xy[z10], sol_xy[z11]]).jacobian([x1, x2]).det())

    mu22_xy = sp.factor(mu22.subs(sol_xy))
    b_coeff = sp.simplify(mu22_xy / (x1 * x2))
    assert x1 not in b_coeff.free_symbols and x2 not in b_coeff.free_symbols
    mu12_xy = sp.expand(mu12.subs(sol_xy))
    alpha = sp.cancel(mu12_xy.coeff(x1, 1))
    beta = sp.cancel(mu12_xy.coeff(x2, 1))
    gamma_lin = sp.cancel(mu12_xy.subs({x1: 0, x2: 0}))
    assert sp.simplify(gamma_lin - z9 / 2) == 0, f"gamma_lin={gamma_lin}"

    # 2D quadratic matrix A_in in (x1, x2): det_mu = Delta_in + (x - x*)^T A_in (x - x*)
    A_in = sp.Matrix([[-alpha**2, b_coeff * mu11 / 2 - alpha * beta],
                      [b_coeff * mu11 / 2 - alpha * beta, -beta**2]])
    g_vec = sp.Matrix([-alpha * gamma_lin, -beta * gamma_lin])
    x_star = (-A_in.inv() * g_vec).applyfunc(sp.cancel)
    A_in_inv = A_in.inv().applyfunc(sp.cancel)
    Delta_in = sp.factor(mu11 * b_coeff * x_star[0] * x_star[1] - (alpha * x_star[0] + beta * x_star[1] + gamma_lin)**2)
    det_A = sp.factor(A_in.det())

    # Algebraic root order. The signed spinor trace can have either sign.
    A_q = v1+v2-v4
    B_q = -v1*v2+v1*v5+v2*v3-v3*v4-v4*v5
    C_q = -v3*v4*v5
    SQ = abs(tr5_val)
    r_p, r_m = (-B_q+SQ)/(2*A_q), (-B_q-SQ)/(2*A_q)
    assert sp.cancel(mu11 + v1*v2*(A_q*z9**2+B_q*z9+C_q)/Delta) == 0
    assert sp.cancel(mu11 + v1*v2*A_q*(z9-r_p)*(z9-r_m)/Delta) == 0

    # Exact Schur-complement factor:
    # Full Baikov integral on 8-cut (up to pure eps-dependent & pi constants):
    #   I_pb[N] = |Gp|^(1/2+eps) * int dz9 dz10 dz11 (|Gp| * det_mu)^(-3/2-eps) * N
    #           = |Gp|^(-1) * J_xy * int dz9 [ (-det_A)^(-1/2) * Delta_in^(-1/2-eps) ] * R_N(z9)
    # Check Delta_in and (-det_A):
    #   mu11 = -(v1*v2*(v1+v2-v4)/Delta) * (z9 - r_+)(z9 - r_-)
    #   D_q = b*mu11 - 4*alpha*beta  -> proportional to z9*(z9 - v4)!!
    D_q = sp.factor(b_coeff * mu11 - 4 * alpha * beta)
    assert sp.simplify(D_q.subs(z9, 0)) == 0 and sp.simplify(D_q.subs(z9, v4)) == 0, f"D_q={D_q}"
    # Verify exact overall kinematic prefactor (including ALL powers of v_i and Delta!):
    #   (-det_A) = (1/4) * b * mu11 * D_q
    #   Delta_in = -gamma_lin^2 * b * mu11 / D_q = -(1/4) * z9^2 * b * mu11 / D_q
    assert sp.simplify(det_A + b_coeff * mu11 * D_q / 4) == 0
    assert sp.simplify(Delta_in + z9**2 * b_coeff * mu11 / (4 * D_q)) == 0

    # Substitute back:
    #   |Gp|^(-1) * J_xy * (-det_A)^(-1/2) * Delta_in^(-1/2-eps)
    #   = const * |Gp|^(-1) * J_xy * (b * mu11)^(-1-eps) * z9^(-1-2eps) * D_q^(+eps)
    # Check b * mu11 = c_bm * (z9-r_+)*(z9-r_-), D_q = c_dq * z9*(z9-v4)!
    c_bm = sp.cancel(b_coeff * mu11 / ((z9 - r_p) * (z9 - r_m)))
    c_dq = sp.cancel(D_q / (z9 * (z9 - v4)))
    assert z9 not in c_bm.free_symbols and z9 not in c_dq.free_symbols

    # Work with the chamber sign fixed by S>0 and the h(z) of Sec. 5.1.
    Gp_val = Gp.det()
    assert sp.cancel(Delta_in - v4*z9*mu11/(4*(z9-v4))) == 0

    # Reduction map: any polynomial P(z9, z10, z11) -> 1D numerator R_P(z9) multiplying u_eff(z9) dz9!
    def reduce_num_to_1d(P_z):
        P_xy = sp.expand(P_z.subs(sol_xy))
        # Expand in dx1 = x1 - x1*, dx2 = x2 - x2*
        dx1, dx2 = sp.symbols("dx1 dx2")
        P_shift = sp.Poly(sp.expand(P_xy.subs({x1: x_star[0] + dx1, x2: x_star[1] + dx2})), dx1, dx2)
        tw = sp.Rational(-3, 2) - eps
        # Exact moments in 2D quadratic fiber Q = Delta_in + dx^T A_in dx with twist Q^tw:
        #   <1> = 1, <dx_i> = 0, <dx_i dx_j> = -Delta_in / (2*(tw + 2)) * (A_in^{-1})_{ij}
        #   (verify: tw + 2 = 1/2 - eps => -1/(2*(tw+2)) = 1/(2*eps - 1)!)
        out = P_shift.coeff_monomial(1)
        for (i, j, val) in [(0, 0, dx1**2), (0, 1, dx1 * dx2), (1, 1, dx2**2)]:
            c = P_shift.coeff_monomial(val)
            if c != 0:
                out += c * (-Delta_in / (2 * (tw + 2))) * A_in_inv[i, j]
        # Degree 3 vanishes by oddness; degree 4 (for det_mu^2 etc.) not needed here
        assert P_shift.total_degree() <= 2, f"Degree {P_shift.total_degree()} > 2 in (x1,x2)"
        return sp.cancel(out)

    # Check reduced form of 1, z9, z10, z9*z10, mu11, mu22, mu12, det_mu!
    R_1 = reduce_num_to_1d(sp.Integer(1))
    R_z9 = reduce_num_to_1d(z9)
    R_z10 = reduce_num_to_1d(z10)
    R_z9z10 = reduce_num_to_1d(z9 * z10)
    R_mu11 = reduce_num_to_1d(mu11)
    R_mu22 = reduce_num_to_1d(mu22)
    R_mu12 = reduce_num_to_1d(mu12)
    det_mu_z = sp.expand(mu11 * mu22 - mu12**2)
    R_det_mu = reduce_num_to_1d(det_mu_z)
    # Verify exact identity R_det_mu == (2*eps+1)/(2*eps-1) * Delta_in!
    assert sp.simplify(R_det_mu - (2 * eps + 1) / (2 * eps - 1) * Delta_in) == 0

    # Effective 1D twist omega_eff(z9) = d_z9 log[ (z9*(z9-r_+)*(z9-r_-))^(-1-eps) * (z9-v4)^(+eps) ]
    omega_eff = sp.cancel(
        (-1 - eps) * (1 / z9 + 1 / (z9 - r_p) + 1 / (z9 - r_m)) + eps / (z9 - v4)
    )
    # Cross-check: also equals d_z9 log[ (-det_A)^(-1/2) * Delta_in^(-1/2-eps) ]!
    omega_check = sp.cancel(sp.diff(-sp.Rational(1, 2) * sp.log(-det_A) + (-sp.Rational(1, 2) - eps) * sp.log(Delta_in), z9))
    assert sp.simplify(omega_eff - omega_check) == 0

    # Exact 1D factor multiplying 1/(z9*(z9-r_+)*(z9-r_-)) * u_eps(z9) dz9, where
    #   u_eps(z9) = [z9*(z9-r_+)*(z9-r_-)/(z9-v4)]^(-eps) !
    # So each numerator N maps to the 1-form:
    #   phi_1D(N) = K_0 * R_N(z9) / (z9 * (z9 - r_+) * (z9 - r_-))
    # with omega_1D = -eps * d_z9 log[ z9*(z9-r_+)*(z9-r_-)/(z9-v4) ]
    # Shifting into omega_1D makes pure integrands MANIFESTLY dlog 1-forms!
    denom_3 = z9 * (z9 - r_p) * (z9 - r_m)
    omega_1D = sp.cancel(-eps * (1 / z9 + 1 / (z9 - r_p) + 1 / (z9 - r_m) - 1 / (z9 - v4)))
    K_0 = sp.cancel(1 / (abs(Gp_val) * abs(c_bm)) * J_xy)
    K_0_signed = sp.cancel(-16*SQ/(v1*v2*v4*A_q))
    assert sp.cancel(K_0_signed**2 - K_0**2) == 0
    assert sp.cancel(K_0_signed/denom_3 - 16/(v4*SQ*z9*mu11)) == 0
    assert sp.cancel(R_mu12 + v4*mu11/(2*(z9-v4))) == 0
    return {
        "vs": vs_vals,
        "tr5": tr5_val,
        "Delta": Delta,
        "z9": z9, "z10": z10, "z11": z11, "x1": x1, "x2": x2, "eps": eps,
        "r_p": r_p, "r_m": r_m, "v4": v4,
        "mu11": mu11, "mu22": mu22, "mu12": mu12, "det_mu_z": det_mu_z,
        "b_coeff": b_coeff, "c_bm": c_bm, "c_dq": c_dq, "J_xy": J_xy, "Gp_val": Gp_val,
        "K_0": K_0, "K_0_signed": K_0_signed,
        "K": sp.cancel(-c_bm/(4*c_dq)),
        "denom_3": denom_3, "omega_eff": omega_eff, "omega_1D": omega_1D,
        "Delta_in": Delta_in, "det_A": det_A, "A_in_inv": A_in_inv, "x_star": x_star,
        "sol_xy": sol_xy,
        "R": {"1": R_1, "z9": R_z9, "z10": R_z10, "z9z10": R_z9z10,
              "mu11": R_mu11, "mu22": R_mu22, "mu12": R_mu12, "det_mu": R_det_mu},
    }


def eval_ghlp_block_3x3(vs_vals, tr5_val):
    """
    Evaluate the EXACT Gehrmann-Henn-Lo Presti (1807.09812) 3x3 pentabox DE block
    from ref_data/ghlp_pentabox_top.json along all 5 directions v_1..v_5
    (i.e. d Atilde / d v_i) at a rational 5-pt point (vs_vals, tr5_val)!
    """
    data = json.load(open(HERE / "ref_data/ghlp_pentabox_top.json"))
    block = data["block_3x3"]
    v1, v2, v3, v4, v5 = sp.symbols("v1 v2 v3 v4 v5")
    vs_sym = [v1, v2, v3, v4, v5]
    Delta_sym = (
        v1**2 * (v2 - v5)**2
        + (v2 * v3 + v4 * (-v3 + v5))**2
        + 2 * v1 * (-(v2**2 * v3) + v4 * (v3 - v5) * v5 + v2 * (v4 * v5 + v3 * (v4 + v5)))
    )
    sq_sym = sp.sqrt(Delta_sym)
    # Build planar alphabet W_1..W_31 (subset appearing in rows 59-61: 1..5, 16..20, 26..31)
    def cyc(expr, k):
        sub = {vs_sym[i]: vs_sym[(i + k) % 5] for i in range(5)}
        return expr.subs(sub, simultaneous=True)
    W = {}
    for k in range(5):
        W[1 + k] = cyc(v1, k)
        W[16 + k] = cyc(v4 - v1 - v2, k)
        num26 = cyc(v1 * v2 - v2 * v3 + v3 * v4 - v1 * v5 - v4 * v5, k) - sq_sym
        den26 = cyc(v1 * v2 - v2 * v3 + v3 * v4 - v1 * v5 - v4 * v5, k) + sq_sym
        W[26 + k] = num26 / den26
    W[31] = sq_sym

    # Compute d(Log[W_j]) / d(v_m) evaluated at (vs_vals, tr5_val) (replacing sqrt(Delta) -> tr5_val!)
    # CAREFUL: d(sqrt(Delta))/dv_m = (dDelta/dv_m) / (2 * tr5_val)!
    sub_v = dict(zip(vs_sym, vs_vals))
    dDelta_val = [sp.diff(Delta_sym, vs_sym[m]).subs(sub_v) for m in range(5)]
    dLogW = {}
    for idx, wexpr in W.items():
        dLogW[idx] = []
        for m in range(5):
            if idx == 31:
                val = sp.cancel(dDelta_val[m] / (2 * tr5_val**2))
            else:
                dw = sp.diff(wexpr, vs_sym[m])
                dlog = dw / wexpr
                # Substitute sq_sym -> tr5_val (and its derivative implicitly via chain rule on sq_sym!)
                s_dummy = sp.Symbol("SQ_D")
                w_d = wexpr.subs(sq_sym, s_dummy)
                dlog_d = (sp.diff(w_d, vs_sym[m]) + sp.diff(w_d, s_dummy) * dDelta_val[m] / (2 * s_dummy)) / w_d
                val = sp.cancel(dlog_d.subs(sub_v).subs(s_dummy, tr5_val))
            dLogW[idx].append(val)

    # Parse each entry of block_3x3 as linear comb of Log[W[k]]
    dA_list = [sp.zeros(3, 3) for _ in range(5)]
    for i in range(3):
        for j in range(3):
            expr_str = re.sub(r"Log\[W\[(\d+)\]\]", r"LW\1", block[i][j])
            sym_map = {f"LW{k}": sp.Symbol(f"LW{k}") for k in W}
            lin = eval(expr_str, {"__builtins__": {}}, sym_map)
            for k in W:
                ck = sp.expand(lin).coeff(sym_map[f"LW{k}"])
                if ck != 0:
                    for m in range(5):
                        dA_list[m][i, j] += ck * dLogW[k][m]
    return [M.applyfunc(sp.cancel) for M in dA_list]


def compute_symbolic_1d_de(vs_vals, tr5_val, sign_tr5=1, eps_sym=None):
    """
    Use the EXACT symbolic 1D reduction parameterized by (v1..v5) to compute the
    exact derivative dI_J / dv_m at a rational kinematic point (vs_vals, tr5_val)!
    How? Compute the exact 1D model as a rational function of a SINGLE perturbation
    parameter t along direction v_i(t) = v_i^0 + t * delta_i (for each m=1..5)!
    That avoids massive 5-variable expressions AND gives 100% EXACT rational derivatives
    for ALL eps simultaneously!
    """
    eps = eps_sym if eps_sym is not None else sp.Symbol("eps")
    m_base = build_pentabox_1d_model(vs_vals, tr5_val, eps_sym=eps)
    z9 = m_base["z9"]
    denom_3 = m_base["denom_3"]
    omega_1D = m_base["omega_1D"]

    # Build GHLP I_59, I_60, I_61 exact top-sector coefficients at vs_vals, SQ = sign_tr5 * tr5_val
    data = json.load(open(HERE / "ref_data/ghlp_pentabox_top.json"))
    tc = data["top_coeffs"]
    v1, v2, v3, v4, v5 = sp.symbols("v1 v2 v3 v4 v5")
    SQ = sp.Symbol("SQ")
    sub_v = dict(zip([v1, v2, v3, v4, v5], vs_vals))
    sub_v[SQ] = sign_tr5 * tr5_val
    sub_v[eps] = eps

    def ghlp_forms_from_model(mod, vs_expr, sq_expr):
        sv = {v1: vs_expr[0], v2: vs_expr[1], v3: vs_expr[2], v4: vs_expr[3], v5: vs_expr[4], SQ: sq_expr}
        z9v, R = mod["z9"], mod["R"]
        # Map G_..._a9_a10_0 -> R[num]
        nmap = {
            "G_1_1_1_1_1_1_1_1_m1_m1_0": R["z9z10"],
            "G_1_1_1_1_1_1_1_1_m1_0_0": R["z9"],
            "G_1_1_1_1_1_1_1_1_0_m1_0": R["z10"],
            "G_1_1_1_1_1_1_1_1_0_0_0": R["1"],
        }
        forms = []
        for nm in ("I_59", "I_60", "I_61"):
            tot = sp.Integer(0)
            for gk, cstr in tc[nm].items():
                ce = sp.sympify(cstr, locals={"v1": v1, "v2": v2, "v3": v3, "v4": v4, "v5": v5, "eps": eps, "SQ": SQ})
                ce_v = sp.cancel(ce.subs(sv))
                tot += ce_v * nmap[gk]
            # Multiply by exact Baikov prefactor K_0_signed / denom_3 (note: overall eps^4 cancels in DE!)
            forms.append(sp.cancel(mod["K_0_signed"] * tot / mod["denom_3"]))
        return forms

    # First check K_0_signed structure and verify I_60 = v1*v2*v4*z9 has CONSTANT residue at r_+, r_-!
    forms0 = ghlp_forms_from_model(m_base, vs_vals, sign_tr5 * tr5_val)
    # Remove common eps^4 factor for intersection calculations
    psi_ghlp = [sp.cancel(f / eps**4) for f in forms0]

    # Compute exact 3x3 intersection matrix C_ghlp = <psi_J | psi_K>_{omega_1D}!
    C_ghlp = intersection_matrix_1d(omega_1D, psi_ghlp, psi_ghlp, z9)
    print("=== EXACT 3x3 intersection matrix C_ghlp = <I_J | I_K>_{omega_1D} (eps^-4 stripped) ===")
    for i in range(3):
        print(f"  row {i+1}: {[sp.factor(C_ghlp[i, j]) for j in range(3)]}")

    # Check invertibility and construct explicit dual D-dim cocycles Omega_J (so <psi_K | Omega_J> = delta_KJ)
    C_inv = C_ghlp.inv().applyfunc(sp.cancel)
    Omega_ghlp = [sp.cancel(sum(C_inv[l, j] * psi_ghlp[l] for l in range(3))) for j in range(3)]
    diag = intersection_matrix_1d(omega_1D, psi_ghlp, Omega_ghlp, z9)
    assert diag == sp.eye(3), f"Dual pairing failed: {diag}"
    print("Verified <I_K | Omega_J>_{omega_1D} == I_3 EXACTLY in eps!")

    # Compute exact 1D residue of psi_60, psi_59, psi_61 at z9 = {0, r_+, r_-, v4, oo}!
    poles_1d = [sp.Integer(0), m_base["r_p"], m_base["r_m"], m_base["v4"], sp.oo]
    print("=== Residues of [I_59, I_60, I_61] (eps^4 stripped) on CP^1 \\ {0, r_+, r_-, v4, oo} ===")
    res_table = {}
    for pk, plab in zip(poles_1d, ["0", "r_+", "r_-", "v4", "oo"]):
        rv = []
        for f in psi_ghlp:
            if pk is sp.oo:
                w = sp.Dummy("w")
                rv.append(sp.cancel(sp.residue(sp.cancel(f.subs(z9, 1 / w) * (-1 / w**2)), w, 0)))
            else:
                rv.append(sp.cancel(sp.residue(f, z9, pk)))
        print(f"  Res_{plab} (val={pk}): {rv}")
        res_table[plab] = [str(x) for x in rv]

    # Also compute exact decomposition of genuine extra-dim mu-insertions!
    R = m_base["R"]
    mu_dict = {
        "I_pb[mu11]": sp.cancel(m_base["K_0_signed"] * R["mu11"] / denom_3),
        "I_pb[mu22]": sp.cancel(m_base["K_0_signed"] * R["mu22"] / denom_3),
        "I_pb[mu12]": sp.cancel(m_base["K_0_signed"] * R["mu12"] / denom_3),
        "tr5*I_pb[det_mu]": sp.cancel(m_base["K_0_signed"] * (sign_tr5 * tr5_val) * R["det_mu"] / denom_3),
        "I_pb[1]": sp.cancel(m_base["K_0_signed"] * R["1"] / denom_3),
        "I_pb[z10]": sp.cancel(m_base["K_0_signed"] * R["z10"] / denom_3),
        "I_pb[z9*z10]": sp.cancel(m_base["K_0_signed"] * R["z9z10"] / denom_3),
    }
    print("=== Exact decomposition into [I_59, I_60, I_61] (times eps^-4) ===")
    mu_decomp = {}
    for label, pf in mu_dict.items():
        co = intersection_matrix_1d(omega_1D, [pf], Omega_ghlp, z9)
        vals = [sp.factor(co[0, j]) for j in range(3)]
        print(f"  {label} = {vals[0]} * (I59/e^4) + {vals[1]} * (I60/e^4) + {vals[2]} * (I61/e^4)")
        mu_decomp[label] = [str(x) for x in vals]

    # These are independent of the order returned by a polynomial root solver.
    assert res_table == {"0":["0","0","-8"], "r_+":["4","-16","4"],
                         "r_-":["4","16","4"], "v4":["-8","0","0"], "oo":["0","0","0"]}
    expected = {
        "I_pb[mu11]": [-1,0,-1],
        "I_pb[mu12]": [1,0,-1],
        "tr5*I_pb[det_mu]": [-3,0,1],
    }
    for name, terms in expected.items():
        factor = ((2*eps+1)/(4*(2*eps-1)) if name.startswith("tr5")
                  else 1/(vs_vals[3]*abs(tr5_val)))
        for value, term in zip(mu_decomp[name],terms):
            assert sp.cancel(sp.sympify(value) - factor*term) == 0
    # Differentiate the unshifted measure and GHLP polynomials at the point.
    dA_baikov = compute_de_via_dual_numbers(vs_vals, tr5_val, sign_tr5, eps, Omega_ghlp, m_base, tc)
    return {
        "C_ghlp": [[str(sp.factor(C_ghlp[i, j])) for j in range(3)] for i in range(3)],
        "Omega_ghlp": [str(sp.factor(o)) for o in Omega_ghlp],
        "res_table": res_table,
        "mu_decomp": mu_decomp,
        "dA_baikov": dA_baikov,
        "m_base": m_base,
    }


def compute_de_via_dual_numbers(vs_vals, tr5_val, sign_tr5, eps, Omega_ghlp, m_base, tc):
    """
    For each direction m = 0..4, compute d(psi_ghlp)/dv_m + (d log u_eff / dv_m) * psi_ghlp
    EXACTLY at vs_vals by linearizing ALL 8-cut quantities to O(h^1) around v_m!
    """
    h = sp.Symbol("h_dual")
    z1, z2, z3, z4, z5, z6, z7, z8, z9, z10, z11 = sp.symbols("z1:12")
    v1s, v2s, v3s, v4s, v5s = sp.symbols("v1 v2 v3 v4 v5")
    SQ = sp.Symbol("SQ")
    # Build symbolic GHLP coefficient evaluators
    tc_parsed = {
        nm: {gk: sp.sympify(cs, locals={"v1": v1s, "v2": v2s, "v3": v3s, "v4": v4s, "v5": v5s, "eps": eps, "SQ": SQ})
             for gk, cs in tc[nm].items()}
        for nm in ("I_59", "I_60", "I_61")
    }

    def jet1(expr):
        """Return (f(0), f'(0)) for a rational expression in h (or sqrt-free expression)."""
        s = sp.series(expr, h, 0, 2).removeO()
        return sp.cancel(s.subs(h, 0)), sp.cancel(sp.diff(s, h).subs(h, 0))

    dA_list = []
    for m in range(5):
        vs_h = [vs_vals[i] + (h if i == m else 0) for i in range(5)]
        v1, v2, v3, v4, v5 = vs_h
        s12, s23, s34, s45, s51 = v1, v2, v3, v4, v5
        s13 = v4 - v1 - v2; s24 = v5 - v2 - v3; s14 = v2 - v4 - v5; s123 = v4
        Delta_h = (
            v1**2 * (v2 - v5)**2 + (v2 * v3 + v4 * (-v3 + v5))**2
            + 2 * v1 * (-(v2**2 * v3) + v4 * (v3 - v5) * v5 + v2 * (v4 * v5 + v3 * (v4 + v5)))
        )
        D0, D1 = jet1(Delta_h)
        tr5_h = tr5_val + (D1 / (2 * tr5_val)) * h  # exact to O(h^1)!

        # Compute Gp, Gp_inv, mu11, mu22, mu12 to O(h^1) cleanly using exact matrix jet:
        # Gp(h) = G0 + h*G1 => Gp(h)^{-1} = G0^{-1} - h * G0^{-1} G1 G0^{-1} + O(h^2)!
        Gp_h = sp.Matrix([
            [0, s12 / 2, s13 / 2, s14 / 2],
            [s12 / 2, 0, s23 / 2, s24 / 2],
            [s13 / 2, s23 / 2, 0, s34 / 2],
            [s14 / 2, s24 / 2, s34 / 2, 0],
        ])
        G0 = Gp_h.subs(h, 0)
        G1 = Gp_h.diff(h)
        G0_inv = G0.inv()
        Gp_inv_h = G0_inv - h * G0_inv * G1 * G0_inv
        detG_h = G0.det() * (1 + h * (G0_inv * G1).trace())

        u1 = sp.Matrix([-z2/2, (-z3+z2-s12)/2, (-z4+z3+s12-s123)/2, (-z9+z4+s123)/2]).subs({z2:0, z3:0, z4:0})
        u2 = sp.Matrix([-z10/2, (-z11+z10-s12)/2, (-z6+z11+s12-s123)/2, (-z7+z6+s123)/2]).subs({z6:0, z7:0})

        def trunc1(expr):
            e = sp.expand(expr)
            return e.subs(h, 0) + h * sp.expand(e).coeff(h, 1)

        mu11_h = trunc1((u1.T * Gp_inv_h * u1)[0, 0])
        mu22_h = trunc1((u2.T * Gp_inv_h * u2)[0, 0])
        mu12_h = trunc1((u1.T * Gp_inv_h * u2)[0, 0])

        # Differentiate in the original coordinates to avoid moving linear factors.
        det_mu_h = trunc1(mu11_h * mu22_h - mu12_h**2)
        # Extract 2x2 quadratic matrix A(z9; h), linear vector g(z9; h), constant c(z9; h) in (z10, z11):
        p_in = sp.Poly(sp.expand(det_mu_h), z10, z11)
        A00 = trunc1(p_in.coeff_monomial(z10**2))
        A11 = trunc1(p_in.coeff_monomial(z11**2))
        A01 = trunc1(p_in.coeff_monomial(z10 * z11) / 2)
        g0 = trunc1(p_in.coeff_monomial(z10) / 2)
        g1 = trunc1(p_in.coeff_monomial(z11) / 2)
        c0 = trunc1(p_in.coeff_monomial(1))

        # Matrix jet A_h = A0 + h*A1, g_h = g0v + h*g1v
        A_h = sp.Matrix([[A00, A01], [A01, A11]])
        A0 = A_h.subs(h, 0)
        A1 = A_h.diff(h)
        A0_inv = A0.inv().applyfunc(sp.cancel)
        A_inv_h = (A0_inv - h * A0_inv * A1 * A0_inv).applyfunc(sp.cancel)
        g_h = sp.Matrix([g0, g1])
        gv0 = g_h.subs(h, 0)
        gv1 = g_h.diff(h)

        # x* = -A^{-1} g to O(h^1)
        xs0 = (-A0_inv * gv0).applyfunc(sp.cancel)
        xs1 = (-A0_inv * gv1 + A0_inv * A1 * A0_inv * gv0).applyfunc(sp.cancel)
        # Delta_in = c0 + g^T x* (since A x* + g = 0 => c + 2 g^T x* + x*^T A x* = c + g^T x*!)
        Del0 = sp.cancel(c0.subs(h, 0) + (gv0.T * xs0)[0, 0])
        Del1 = sp.cancel(c0.diff(h) + (gv1.T * xs0 + gv0.T * xs1)[0, 0])
        # d/dh log(-det A_h) = tr(A0^{-1} A1) !
        dlog_detA = sp.cancel((A0_inv * A1).trace())
        dlog_Del = sp.cancel(Del1 / Del0)
        # d/dh log(detG_h) = tr(G0^{-1} G1) !
        dlog_detG = sp.cancel((G0_inv * G1).trace())

        # Exact d/dh log of full 1D effective measure:
        #   |detG|^(-1) * (-det A)^(-1/2) * Delta_in^(-1/2 - eps)
        dlog_u_eff = sp.cancel(
            -dlog_detG - sp.Rational(1, 2) * dlog_detA + (sp.Rational(-1, 2) - eps) * dlog_Del
        )
        # Check: at h=0, R_N(z9; h) = N(z9, x*(h)) (for linear numerators in z10!)
        # For z9*z10, z10, z9, 1 (all degree <= 1 in z10, z11!), exact fiber reduction is JUST
        # substituting z10 -> xs[0](h), z11 -> xs[1](h)!!
        # Multiply by the exact h-independent base measure factor (so we compute d/dh[ M(h) * N(h) ] / M(0)!):
        #   d/dh [ M(h) * N(h) ] / M(0) = d/dh N(h) + (dlog_u_eff) * N(0) !
        # Where N(h) is the GHLP top-sector polynomial evaluated at z10 = xs0[0] + h*xs1[0]!
        sv0 = {v1s: vs_vals[0], v2s: vs_vals[1], v3s: vs_vals[2], v4s: vs_vals[3], v5s: vs_vals[4], SQ: sign_tr5 * tr5_val}
        sv1 = {v1s: (1 if m == 0 else 0), v2s: (1 if m == 1 else 0), v3s: (1 if m == 2 else 0),
               v4s: (1 if m == 3 else 0), v5s: (1 if m == 4 else 0), SQ: sign_tr5 * D1 / (2 * tr5_val)}
        # Build exact polynomial N_J(z9, z10; h) / eps^4 -> (N0, N1) at z10 = xs0[0] + h*xs1[0]
        def eval_N_jet(nm):
            val0, val1 = sp.Integer(0), sp.Integer(0)
            for gk, ce in tc_parsed[nm].items():
                ce_e4 = ce / eps**4
                c_0 = sp.cancel(ce_e4.subs(sv0))
                # derivative wrt h using chain rule
                c_1 = sp.cancel(
                    sum(sp.diff(ce_e4, sym).subs(sv0) * sv1[sym] for sym in (v1s, v2s, v3s, v4s, v5s, SQ))
                )
                if gk == "G_1_1_1_1_1_1_1_1_m1_m1_0":
                    p0, p1 = z9 * xs0[0], z9 * xs1[0]
                elif gk == "G_1_1_1_1_1_1_1_1_m1_0_0":
                    p0, p1 = z9, sp.Integer(0)
                elif gk == "G_1_1_1_1_1_1_1_1_0_m1_0":
                    p0, p1 = xs0[0], xs1[0]
                else:
                    raise ValueError(gk)
                val0 += c_0 * p0
                val1 += c_1 * p0 + c_0 * p1
            return sp.cancel(val0), sp.cancel(val1)

        # NOTE: In psi_ghlp = K_0_signed * N_J(z9) / denom_3, recall
        #   K_0_signed / denom_3 = |detG|^(-1) * (-det A)^(-1/2) * Delta_in^(-1/2)  (at eps=0!)
        # up to pure numerical constant! Let's verify ratio M_base(z9) = K_0_signed / denom_3!
        # Since M_base * u_1D = (pure const) * |detG|^(-1) * (-det A)^(-1/2) * Delta_in^(-1/2 - eps),
        # we simply form the covariant derivative on the 1D fiber with omega_1D:
        #   nabla_m psi_J = (K_0_signed / denom_3) * [ N_J_1 + dlog_u_eff * N_J_0 ] !
        M_pref = sp.cancel(m_base["K_0_signed"] / m_base["denom_3"])
        nab_forms = []
        for nm in ("I_59", "I_60", "I_61"):
            N0, N1 = eval_N_jet(nm)
            nab_forms.append(sp.cancel(M_pref * (N1 + dlog_u_eff * N0)))

        # Project nab_forms onto [psi_59, psi_60, psi_61] via <nab_forms | Omega_ghlp>_{omega_1D}!
        row_mat = intersection_matrix_1d(m_base["omega_1D"], nab_forms, Omega_ghlp, z9)
        dA_list.append(row_mat.applyfunc(sp.cancel))
    return dA_list


def test_obstruction_and_4d_limit(m_base, sign_tr5=1):
    """
    Find the transverse zeros and simple-pole evaluations after stripping
    the twist. Record smooth meridian and reduced puncture monodromies
    separately. The chain-boundary arguments are in Secs. 5.2 and 7.
    """
    z9, z10, z11, eps = m_base["z9"], m_base["z10"], m_base["z11"], m_base["eps"]
    mu11, mu22, mu12, det_mu = m_base["mu11"], m_base["mu22"], m_base["mu12"], m_base["det_mu_z"]

    # (A) Solve mu11 = mu22 = mu12 = 0
    sols_4d = sp.solve([mu11, mu22, mu12], [z9, z10, z11], dict=True)
    assert len(sols_4d) == 4
    # Jacobian det d(mu11, mu22, mu12)/d(z9, z10, z11) at each 4D cut solution!
    J_mu = sp.Matrix([mu11, mu22, mu12]).jacobian([z9, z10, z11]).det()

    # Load GHLP top-sector expressions
    data = json.load(open(HERE / "ref_data/ghlp_pentabox_top.json"))
    tc = data["top_coeffs"]
    v1s, v2s, v3s, v4s, v5s, SQ = sp.symbols("v1 v2 v3 v4 v5 SQ")
    sv = dict(zip([v1s, v2s, v3s, v4s, v5s], m_base["vs"]))
    sv[SQ] = sign_tr5 * m_base["tr5"]

    cut_evals = []
    for k, sol in enumerate(sols_4d, 1):
        jv = sp.cancel(J_mu.subs(sol))
        assert jv != 0, f"Singular Jacobian at 4D sol {k}"
        # Evaluate mu11, mu22, mu12, det_mu -> all identically 0!
        assert sp.simplify(mu11.subs(sol)) == 0
        assert sp.simplify(mu22.subs(sol)) == 0
        assert sp.simplify(mu12.subs(sol)) == 0
        assert sp.simplify(det_mu.subs(sol)) == 0
        # Evaluate GHLP [I_59, I_60, I_61] (eps^4 stripped) on this 4D maximal cut (divided by Jacobian!)
        vals_ghlp = []
        for nm in ("I_59", "I_60", "I_61"):
            tot = sp.Integer(0)
            for gk, cs in tc[nm].items():
                ce = sp.sympify(cs, locals={"v1": v1s, "v2": v2s, "v3": v3s, "v4": v4s, "v5": v5s, "eps": eps, "SQ": SQ})
                c_v = sp.cancel((ce / eps**4).subs(sv))
                if gk == "G_1_1_1_1_1_1_1_1_m1_m1_0":
                    num_v = sol[z9] * sol[z10]
                elif gk == "G_1_1_1_1_1_1_1_1_m1_0_0":
                    num_v = sol[z9]
                elif gk == "G_1_1_1_1_1_1_1_1_0_m1_0":
                    num_v = sol[z10]
                else:
                    raise ValueError(gk)
                tot += c_v * num_v
            vals_ghlp.append(sp.cancel(tot / jv))
        cut_evals.append({
            "sol": {str(a): str(b) for a, b in sol.items()},
            "J_mu": str(jv),
            "I59_I60_I61_over_J": [str(x) for x in vals_ghlp],
        })

    # Rank of the 4x3 matrix of 4D cut evaluations of [I_59, I_60, I_61] (with 1/J_mu)!
    # ALSO check 1D residue limit as eps -> 0!
    M_4x3 = sp.Matrix([[sp.sympify(x) for x in row["I59_I60_I61_over_J"]] for row in cut_evals])
    rank_4x3 = M_4x3.rank()
    assert rank_4x3 == 3
    assert sorted(sol[z9] for sol in sols_4d) == sorted([m_base["r_p"],m_base["r_m"]]*2)
    print(f"=== 4D maximal-cut evaluation matrix (4 solutions x 3 GHLP masters), rank = {rank_4x3} ===")
    for k, row in enumerate(cut_evals, 1):
        print(f"  sol {k} {row['sol']} | J_mu={row['J_mu']} | [I59,I60,I61]/J = {row['I59_I60_I61_over_J']}")
    # The reduced determinant representative has only one finite pole.
    # The 4D solutions project to r_+ and r_- only.
    R_det_mu_form = sp.cancel(m_base["K_0_signed"] * m_base["R"]["det_mu"] / m_base["denom_3"])
    res_det_at_4d = {
        lab: str(sp.cancel(sp.residue(R_det_mu_form, z9, pt)))
        for lab, pt in [("0", 0), ("r_+", m_base["r_p"]), ("r_-", m_base["r_m"]), ("v4", m_base["v4"])]
    }
    print("  1D effective residues of I_pb[det_mu] at {0, r_+, r_-, v4}:", res_det_at_4d)
    assert res_det_at_4d["0"] == "0" and res_det_at_4d["r_+"] == "0" and res_det_at_4d["r_-"] == "0"

    # (B) Check exact monodromy factors of u = det(mu)^(-3/2 - eps) and u_eff(z9)!
    # Around det(mu) = 0: exp(2*pi*i*(-3/2 - eps)) = -exp(-2*pi*i*eps).
    # Around z9 = {0, r_+, r_-}: exp(2*pi*i*(-1 - eps)) = exp(-2*pi*i*eps).
    # Around z9 = v4: exp(2*pi*i*(+eps)) = exp(+2*pi*i*eps).
    # Around z9 = oo: exp(2*pi*i*(+1 + 2*eps)) = exp(+4*pi*i*eps) (since 1D 1-form dz9 = -dw/w^2, u_eff ~ z9^(-3-2eps) = w^(3+2eps), * w^(-2) = w^(1+2eps)!).
    # Check: product of all monodromies on CP^1 = exp(-6*pi*i*eps + 2*pi*i*eps + 4*pi*i*eps) = 1!
    return {
        "n_4d_cut_sols": len(sols_4d),
        "rank_4x3_I59_60_61": int(rank_4x3),
        "cut_evals": cut_evals,
        "res_det_mu_at_1d_poles": res_det_at_4d,
        "monodromy_det_mu_zero": "-exp(-2*pi*i*eps) (also -1 at eps=0!)",
        "monodromy_1d_poles": {
            "0": "exp(-2*pi*i*eps)",
            "r_+": "exp(-2*pi*i*eps)",
            "r_-": "exp(-2*pi*i*eps)",
            "v4": "exp(+2*pi*i*eps)",
            "oo": "exp(+4*pi*i*eps)",
        },
    }


def main():
    # Run primary check on Seed 1 (strict Euclidean, all v_i < 0, Delta > 0, rational tr5 = -162/7)!
    all_out = {}
    for seed in [1, 0, 2]:
        vs, Delta, tr5 = make_5pt_point(seed)
        print(f"\n================ 5-PT PENTABOX SEED {seed}: v={vs}, tr5={tr5} ================")
        # The GHLP square root is positive at the real seeds.
        sq_pos = abs(tr5)
        res = compute_symbolic_1d_de(vs, tr5, sign_tr5=1 if tr5 > 0 else -1)
        dA_ghlp = eval_ghlp_block_3x3(vs, sq_pos)
        dA_baikov = res["dA_baikov"]
        eps = res["m_base"]["eps"]

        print("=== COMPARISON: Baikov twisted-cohomology DE vs GHLP Atilde_W.txt (rows 59-61) ===")
        max_mismatch = 0
        de_checks = []
        for m in range(5):
            diff = (dA_baikov[m] - eps * dA_ghlp[m]).applyfunc(sp.cancel)
            ok = (diff == sp.zeros(3, 3))
            if not ok:
                # The branch convention is fixed independently of the DE.
                print(f"  v_{m+1}: DIFF = {diff.tolist()}")
                print(f"    Baikov/eps = {dA_baikov[m].applyfunc(lambda e: sp.cancel(e/eps)).tolist()}")
                print(f"    GHLP       = {dA_ghlp[m].tolist()}")
                max_mismatch += 1
            else:
                print(f"  v_{m+1}: EXACT ZERO DIFF across all 9 entries AND symbolic eps (3x3 canonical eps-form)")
            de_checks.append({
                "var": f"v{m+1}",
                "exact_match": ok,
                "dA_baikov_over_eps": [[str(sp.cancel(dA_baikov[m][i, j] / eps)) for j in range(3)] for i in range(3)],
                "dA_ghlp": [[str(dA_ghlp[m][i, j]) for j in range(3)] for i in range(3)],
            })

        assert max_mismatch == 0
        obs = test_obstruction_and_4d_limit(res["m_base"], sign_tr5=1 if tr5 > 0 else -1)
        all_out[f"seed_{seed}"] = {
            "v": [str(x) for x in vs],
            "Delta": str(Delta),
            "tr5_pos": str(sq_pos),
            "r_plus": str(res["m_base"]["r_p"]),
            "r_minus": str(res["m_base"]["r_m"]),
            "K0_signed": str(res["m_base"]["K_0_signed"]),
            "C_ghlp": res["C_ghlp"],
            "Omega_ghlp": res["Omega_ghlp"],
            "res_table": res["res_table"],
            "mu_decomp": res["mu_decomp"],
            "de_exact_matches": sum(1 for c in de_checks if c["exact_match"]),
            "de_checks": de_checks,
            "obstruction_and_4d_limit": obs,
        }

    with open(HERE / "out_03_5pt_pentabox.json", "w") as f:
        json.dump(all_out, f, indent=2)
    print("\nSaved out_03_5pt_pentabox.json")


if __name__ == "__main__":
    main()
