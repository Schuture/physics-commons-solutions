"""Color and integral checks for the restricted dual argument in Section 4.

The SO(N) and E8 color computations use exact rationals. The Green-Bessel
and Laplace-Bessel identities are sampled at 40 digits. The proofs for all
impact parameters are in solution.md. Separate checks treat the two specified
X_0 shifts (Section 4.2), the uniform bound |c_mix| <= C c_G for explicit
mixed kernels and its collective consequence (Section 4.3), the non-pointwise
spinning-X_0 extension and exact A >= 1/2 threshold (Section 4.3), and the
scale-mismatched and degenerate kappa_Phi=0 counterexamples showing why the
hypotheses of Theorem 4 are sharp. The basic corollary without X_0 requires
c_EFT/g_YM^2 independent of x and excludes double-trace data fixed relative
to 8*pi*G.
"""

import json
from pathlib import Path
import sympy as sp
from mpmath import mp

mp.dps = 40

HERE = Path(__file__).resolve().parent


def verify_singlet_identity(nv, vectors):
    """Return the contraction with (nV/2, 0, ..., 0, 1, 1).

    The last two entries label the odd gluon representations. The first
    three columns must cancel and the coefficient of h_D must be one.
    """
    nv = sp.sympify(nv)
    weights = [nv/2] + [0]*(len(vectors[0])-3) + [1, 1]
    products = [sp.factor(sum(w*u for w, u in zip(weights, col))) for col in vectors]
    assert products == [0, 0, 0, 1]
    return {"weights": list(map(str, weights)), "contractions": list(map(str, products))}


def verify_shifted_diagonal():
    """Section 4.2, with exactly the specified shifts and a pole-free X_0.

    These identities do not derive a physical crossing kernel.
    """
    n, omega, a = sp.symbols("n_V omega alpha", positive=True)
    W1, Wa, Wb, K, C, X = sp.symbols("W1 Wadj Wother h_K h_C h_X", real=True)
    # h_D is reconstructed by the color identity checked above.
    D = n*W1/2 + Wa + Wb
    S = sp.Matrix([[W1, -a*X], [-a*X, 2*C]])
    T = sp.Matrix([[n/2, 1/(4*a)], [1/(4*a), omega/2]])
    gh = 2*K + X
    residual = sp.simplify(Wa + Wb + gh/2 + sp.trace(T*S) - (D + K + omega*C))
    assert residual == 0
    determinant = sp.factor(T.det())
    assert sp.simplify(determinant - (n*omega/4 - 1/(16*a**2))) == 0
    # For alpha=1, put n_V=1+t, omega=1+w, t,w>=0.
    t, w = sp.symbols("t w", nonnegative=True)
    unit_det = sp.expand(determinant.subs({n: 1+t, omega: 1+w, a: 1}))
    assert sp.expand(unit_det - (sp.Rational(3, 16) + (t+w+t*w)/4)) == 0
    paired_det = sp.factor(determinant.subs(a, 1/(2*sp.sqrt(n))))
    assert sp.simplify(paired_det - n*(omega-1)/4) == 0
    return {
        "scope": "X_0 adds no pole and only shifts W_gh^o and S_12 as specified in Section 4.2",
        "trace_identity_residual": str(residual),
        "det_T": str(determinant),
        "det_T_alpha_1_n_1_plus_t_omega_1_plus_w": str(unit_det),
        "det_T_alpha_1_over_2sqrt_n": str(paired_det),
        "det_T_SO32_alpha_1": {str(g): str(determinant.subs({a: 1, n: 496, omega: g}))
                              for g in [1, 2]},
    }


def verify_so_n_theorems():
    N = sp.Symbol("N", positive=True)
    a1, a2, a3, a4, a5, a6 = sp.symbols("a1:7")
    m1st, m1su, m1tu, m2st, m2su, m2tu = sp.symbols("m1st m1su m1tu m2st m2su m2tu")
    nV = N * (N - 1) / 2
    eqs = [
        (N - 1) / 2 * (m1st + m1su) + sp.Rational(1, 2) * m1tu + nV * m2tu + m2st + m2su - a1,
        (N - 2) / 4 * (m1st + m1su) + sp.Rational(1, 2) * m1tu + m2st + m2su - a2,
        sp.Rational(1, 2) * m1tu + m2st + m2su - a3,
        -m1tu + m2st + m2su - a4,
        (N - 2) / 4 * (m1su - m1st) + m2st - m2su - a5,
        m2st - m2su - a6,
    ]
    sol = sp.solve(eqs, [m1st, m1su, m1tu, m2st, m2su, m2tu])
    As = [a1, a2, a3, a4, a5, a6]
    par = [1, 1, 1, 1, -1, -1]

    u_m1 = [sp.factor(sp.expand(sol[m1su] - par[i] * sol[m1tu]).coeff(As[i])) for i in range(6)]
    v_u10 = [sp.factor(sp.expand(sol[m1su] + par[i] * sol[m1tu]).coeff(As[i])) for i in range(6)]
    v_v10 = [sp.factor(sp.expand(2 * sol[m1st]).coeff(As[i])) for i in range(6)]
    v_u20 = [sp.factor(sp.expand(sol[m2su] + par[i] * sol[m2tu]).coeff(As[i])) for i in range(6)]
    v_2m2st = [sp.factor(sp.expand(2 * sol[m2st]).coeff(As[i])) for i in range(6)]

    # Theorem 1: u_2 = 2/(N-2) > 0 and u_6 = -2/(N-2) < 0 for N >= 4 in this color basis
    assert sp.simplify(u_m1[1] - 2 / (N - 2)) == 0
    assert sp.simplify(u_m1[5] + 2 / (N - 2)) == 0
    assert sp.simplify(u_m1[0]) == 0
    assert sp.simplify(v_2m2st[0]) == 0 and sp.simplify(v_2m2st[4]) == 0

    # Theorem 2: explicit nonnegative weight vectors lambda >= 0 with lambda_1 = 0
    l = sp.symbols("l1:7")

    # Branch A: N >= 7, lambda_1 = lambda_5 = 0 (does NOT touch singlet R=1 OR adjoint R=5!)
    sl_ge7 = sp.solve([
        sum(l[i] * v_u10[i] for i in range(6)),
        sum(l[i] * v_v10[i] for i in range(6)),
        sum(l[i] * v_u20[i] for i in range(6)),
        l[0], l[4], sum(l) - 1,
    ], l)
    lam_ge7 = [sp.factor(l[i].subs(sl_ge7)) for i in range(6)]
    cd_ge7 = sp.factor(sum(lam_ge7[i] * v_2m2st[i] for i in range(6)))

    # Algebraic proof of positivity for ALL real N >= 7:
    #   denom = 3*(N-2)*(N^2-N-8) > 0 for N >= 7 (at N=7: 3*5*34 = 510 > 0, and N^2-N-8 = (N-7)(N+6)+34)
    #   l2 num = 2*N*(N-3) > 0
    #   l3 num = (N-1)*(N^2-8) > 0
    #   l4 num = (N+2)*(N^2-9*N+16) = (N+2)*((N-7)*(N-2)+2) > 0
    #   l6 num = (N-2)*(N^2-N-4) > 0
    #   cd     = 2*(N-3)*(N+2) / (3*(N^2-N-8)) > 0
    assert sp.expand((N - 7) * (N + 6) + 34 - (N**2 - N - 8)) == 0
    assert sp.expand((N - 7) * (N - 2) + 2 - (N**2 - 9 * N + 16)) == 0
    # Check the symbolic identity for the whole branch, not a grid of N.
    expected = [0, 2*N*(N-3), (N-1)*(N**2-8),
                (N+2)*(N**2-9*N+16), 0, (N-2)*(N**2-N-4)]
    denom = 3*(N-2)*(N**2-N-8)
    assert all(sp.cancel(x*denom-t) == 0 for x, t in zip(lam_ge7, expected))
    assert sp.cancel(sum(lam_ge7)-1) == 0
    assert sp.cancel(cd_ge7-2*(N-3)*(N+2)/(3*(N**2-N-8))) == 0
    for vec in [v_u10, v_v10, v_u20]:
        assert sp.cancel(sum(x*v for x, v in zip(lam_ge7, vec))) == 0

    # Branch B: N in {4, 5, 6}, lambda_1 = lambda_4 = 0
    sl_456 = sp.solve([
        sum(l[i] * v_u10[i] for i in range(6)),
        sum(l[i] * v_v10[i] for i in range(6)),
        sum(l[i] * v_u20[i] for i in range(6)),
        l[0], l[3], sum(l) - 1,
    ], l)
    lam_456 = [sp.factor(l[i].subs(sl_456)) for i in range(6)]
    cd_456 = sp.factor(sum(lam_456[i] * v_2m2st[i] for i in range(6)))
    for Nv in [4, 5, 6]:
        vals = [sp.simplify(x.subs(N, Nv)) for x in lam_456]
        assert all(v >= 0 for v in vals) and sum(vals) == 1
        assert sp.simplify(cd_456.subs(N, Nv)) > 0
        for vec in [v_u10, v_v10, v_u20]:
            assert sp.simplify(sum(vals[i] * vec[i].subs(N, Nv) for i in range(6))) == 0

    lam_32 = [str(sp.simplify(x.subs(N, 32))) for x in lam_ge7]
    cd_32 = str(sp.simplify(cd_ge7.subs(N, 32)))

    return {
        "singlet_plus_odd": verify_singlet_identity(nV, [v_u10, v_v10, v_u20, v_2m2st]),
        "u_m1_formula": [str(x) for x in u_m1],
        "v_u10_formula": [str(x) for x in v_u10],
        "v_v10_formula": [str(x) for x in v_v10],
        "v_u20_formula": [str(x) for x in v_u20],
        "v_2m2st_formula": [str(x) for x in v_2m2st],
        "lambda_N_ge_7": [str(x) for x in lam_ge7],
        "cd_N_ge_7": str(cd_ge7),
        "lambda_N_4_5_6": [str(x) for x in lam_456],
        "cd_N_4_5_6": str(cd_456),
        "lambda_N_4_5_6_exact": {str(Nv): [str(sp.simplify(x.subs(N, Nv))) for x in lam_456] for Nv in [4, 5, 6]},
        "cd_N_4_5_6_exact": {str(Nv): str(sp.simplify(cd_456.subs(N, Nv))) for Nv in [4, 5, 6]},
        "lambda_SO32": lam_32,
        "cd_SO32": cd_32,
    }


def verify_e8_theorems():
    # E_8: dim = 248, 248 x 248 = (1 + 3875 + 27000)_S + (248 + 30380)_A
    # Normalized eigenvalues of T1.T2 / C2(adj): [-1, -1/5, +1/30, -1/2, 0]
    dims = [1, 3875, 27000, 248, 30380]
    lams = [sp.Integer(-1), sp.Rational(-1, 5), sp.Rational(1, 30), sp.Rational(-1, 2), sp.Integer(0)]
    par = [1, 1, 1, -1, -1]
    assert sum(dims[i] for i in range(3)) == 248 * 249 // 2
    assert sum(dims[i] for i in range(3, 5)) == 248 * 247 // 2
    assert sum(dims[i] * lams[i] for i in range(5)) == 0
    assert sum(dims[i] * lams[i] ** 2 for i in range(5)) == 248

    Xt = lams
    Xu = [-lams[i] if par[i] == 1 else lams[i] for i in range(5)]
    Xs = [sp.Integer(0) if par[i] == 1 else 2 * lams[i] for i in range(5)]
    assert all(Xs[i] == Xt[i] + Xu[i] for i in range(5))

    M_e8 = sp.Matrix([
        [Xu[i] + Xs[i], -Xt[i] - Xs[i], 1, par[i], 248 if i == 0 else 0]
        for i in range(5)
    ])
    inv_e8 = M_e8.inv()
    v_m1a = [inv_e8[0, i] for i in range(5)]
    v_m1b = [inv_e8[1, i] for i in range(5)]
    v_2m2st = [2 * inv_e8[2, i] for i in range(5)]
    v_m2su = [inv_e8[3, i] + par[i] * inv_e8[4, i] for i in range(5)]

    # Theorem 1 for E_8: pure scalar irreps [3875, 27000] give [+15/7, -15/7]!
    assert v_m1b[1] == sp.Rational(15, 7) and v_m1b[2] == sp.Rational(-15, 7)
    assert v_m1b[0] == 0

    # Theorem 2 for E_8: lambda_E8 = [0, 62/247, 62/247, 123/494, 123/494] (cd = 1/2 > 0)
    lam_e8 = [sp.Integer(0), sp.Rational(62, 247), sp.Rational(62, 247),
              sp.Rational(123, 494), sp.Rational(123, 494)]
    assert sum(lam_e8) == 1 and all(x >= 0 for x in lam_e8)
    assert sum(lam_e8[i] * v_m1a[i] for i in range(5)) == 0
    assert sum(lam_e8[i] * v_m1b[i] for i in range(5)) == 0
    assert sum(lam_e8[i] * v_m2su[i] for i in range(5)) == 0
    cd_e8 = sum(lam_e8[i] * v_2m2st[i] for i in range(5))
    assert cd_e8 == sp.Rational(1, 2)

    return {
        "irreps": ["1", "3875", "27000", "248", "30380"],
        "singlet_plus_odd": verify_singlet_identity(248, [v_m1a, v_m1b, v_m2su, v_2m2st]),
        "v_m1a": [str(x) for x in v_m1a],
        "v_m1_su_minus_tu": [str(x) for x in v_m1b],
        "v_2m2st": [str(x) for x in v_2m2st],
        "v_m2su_plus_par_m2tu": [str(x) for x in v_m2su],
        "lambda_E8": [str(x) for x in lam_e8],
        "cd_E8": str(cd_e8),
        "E8xE8_scope": "factorwise color rows only",
    }


def verify_e8xe8_full():
    """Full 8-channel Z_2-symmetric E_8 x E_8 color system (n_V = 496) with mixed-factor rows.

    Channels (order): 1_+, 1_-, (3875,1), (27000,1), (248,248)_S, (248,1), (30380,1), (248,248)_A
    Parities:         + ,  + ,     +   ,     +    ,      +     ,    -   ,     -    ,      -
    Columns (8 trace structures): m1a, m1b, m2_st_intra, m2_su_intra, m2_tu_intra,
                                  m2_tu_mix, m2_st_mix, m2_su_mix.
    """
    assert 1 + 1 + 2 * 3875 + 2 * 27000 + 248 * 248 == 496 * 497 // 2
    assert 2 * 248 + 2 * 30380 + 248 * 248 == 496 * 495 // 2

    def st_cols(tR, par):
        xu = -tR if par == 1 else tR
        xs = sp.Integer(0) if par == 1 else 2 * tR
        return [xu + xs, -tR - xs]

    P8 = sp.Matrix([
        st_cols(sp.Integer(-1), 1)       + [1,  1, 248,  248, 0,  0],
        st_cols(sp.Integer(-1), 1)       + [1,  1, 248, -248, 0,  0],
        st_cols(sp.Rational(-1, 5), 1)   + [1,  1,   0,    0, 0,  0],
        st_cols(sp.Rational(1, 30), 1)   + [1,  1,   0,    0, 0,  0],
        [0, 0]                           + [0,  0,   0,    0, 1,  1],
        st_cols(sp.Rational(-1, 2), -1)  + [1, -1,   0,    0, 0,  0],
        st_cols(sp.Integer(0), -1)       + [1, -1,   0,    0, 0,  0],
        [0, 0]                           + [0,  0,   0,    0, 1, -1],
    ])
    inv8 = P8.inv()
    par8 = [1, 1, 1, 1, 1, -1, -1, -1]
    v_m1a = [inv8[0, i] for i in range(8)]
    v_m1b = [inv8[1, i] for i in range(8)]
    v_d_intra = [2 * inv8[2, i] for i in range(8)]
    v_u2_intra = [inv8[3, i] + par8[i] * inv8[4, i] for i in range(8)]
    v_u2_mix = [inv8[7, i] + par8[i] * inv8[5, i] for i in range(8)]
    v_d_mix = [2 * inv8[6, i] for i in range(8)]

    # Theorem 1: opposite signs on (3875,1) and (27000,1)
    assert v_m1b[0] == 0 and v_m1b[1] == 0 and v_m1b[2] == sp.Rational(15, 7) and v_m1b[3] == sp.Rational(-15, 7)

    # Exact graviton-coupled singlet+odd identity with n_V/2 = 248 (uses ONLY 1_+, zero 1_-!)
    w_tot = [sp.Integer(248), sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(0),
             sp.Integer(1), sp.Integer(1), sp.Integer(1)]
    contr_tot = [sum(w_tot[i] * vec[i] for i in range(8))
                 for vec in (v_m1a, v_m1b, v_u2_intra, v_u2_mix, v_d_intra, v_d_mix)]
    assert contr_tot == [0, 0, 0, 0, 1, 1]

    # Singlet-free separate positivity of h_{D,intra} and h_{D,mix}
    w_intra = [sp.Integer(0), sp.Integer(0), sp.Rational(62, 247), sp.Rational(62, 247),
               sp.Integer(0), sp.Rational(123, 494), sp.Rational(123, 494), sp.Integer(0)]
    w_mix = [sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(0),
             sp.Rational(1, 2), sp.Integer(0), sp.Integer(0), sp.Rational(1, 2)]
    contr_intra = [sum(w_intra[i] * vec[i] for i in range(8))
                   for vec in (v_m1a, v_m1b, v_u2_intra, v_u2_mix, v_d_intra, v_d_mix)]
    contr_mix = [sum(w_mix[i] * vec[i] for i in range(8))
                 for vec in (v_m1a, v_m1b, v_u2_intra, v_u2_mix, v_d_intra, v_d_mix)]
    assert contr_intra == [0, 0, 0, 0, sp.Rational(1, 2), 0]
    assert contr_mix == [0, 0, 0, 0, 0, 1]

    # Asymmetric (no-Z_2) general product group G_1 x G_2 (dimensions n_1, n_2; n_V = n_1 + n_2)
    n1, n2 = sp.symbols("n_1 n_2", positive=True)
    F21, F22, F2m, hD1, hD2, hDm = sp.symbols("F21 F22 F2m hD1 hD2 hDm", real=True)
    W_sing2 = sp.Matrix([[F21 / n1, F2m / (2 * sp.sqrt(n1 * n2))],
                         [F2m / (2 * sp.sqrt(n1 * n2)), F22 / n2]])
    vp_gen = sp.Matrix([sp.sqrt(n1), sp.sqrt(n2)]) / sp.sqrt(n1 + n2)
    W1_plus_gen = (vp_gen.T * W_sing2 * vp_gen)[0, 0]
    odd_gen = (hD1 - F21 / 2) + (hD2 - F22 / 2) + (hDm - F2m / 2)
    asym_res = sp.simplify(((n1 + n2) / 2) * W1_plus_gen + odd_gen - (hD1 + hD2 + hDm))
    assert asym_res == 0

    return {
        "irreps": ["1_+", "1_-", "(3875,1)", "(27000,1)", "(248,248)_S", "(248,1)", "(30380,1)", "(248,248)_A"],
        "n_V": 496,
        "v_m1_su_minus_tu": [str(x) for x in v_m1b],
        "singlet_plus_odd_weights": [str(x) for x in w_tot],
        "singlet_plus_odd_contractions_m1a_m1b_u2intra_u2mix_dintra_dmix": [str(x) for x in contr_tot],
        "singlet_free_intra_weights": [str(x) for x in w_intra],
        "singlet_free_intra_contractions": [str(x) for x in contr_intra],
        "singlet_free_mix_weights": [str(x) for x in w_mix],
        "singlet_free_mix_contractions": [str(x) for x in contr_mix],
        "asymmetric_G1xG2_no_Z2_identity_residual": str(asym_res),
    }


def verify_green_bessel_identity():
    # Exact identity for ALL real D >= 4 (nu = (D-4)/2 >= 0), ALL B > 0, ALL p > 0:
    #   int_0^B K_{D, B}(b) g_nu(bp) db = (1 - g_nu(Bp)) / p^2
    # where K_{4, B}(b) = b * ln(B/b) >= 0, K_{D, B}(b) = [b/(D-4)]*(1 - (b/B)^{D-4}) >= 0 (D > 4).
    # Notice: 0 <= K_{D, B}(b), |g_nu(x)| <= 1, and g_nu(Bp) -> 0 as B -> inf for every p > 0!
    results = {}
    for D in [4, 5, 6, 7, 8, 9, 10]:
        nu = mp.mpf(D - 4) / 2
        max_diff = mp.mpf(0)
        for p_s, B_s in [("0.43", "30.0"), ("0.07", "100.0"), ("0.95", "15.0")]:
            p_t = mp.mpf(p_s); B = mp.mpf(B_s)
            def g(x):
                if abs(x) < mp.mpf("1e-25"):
                    return mp.mpf(1)
                return mp.gamma(nu + 1) * mp.besselj(nu, x) / (x / 2) ** nu
            if D == 4:
                lhs = mp.quad(lambda b: b * mp.log(B / b) * g(b * p_t), [0, B])
            else:
                lhs = mp.quad(lambda b: b * (1 - (b / B) ** (D - 4)) * g(b * p_t), [0, B]) / (D - 4)
            rhs = (1 - g(B * p_t)) / (p_t ** 2)
            max_diff = max(max_diff, abs(lhs - rhs))
        assert max_diff < mp.mpf("1e-32"), (D, max_diff)
        results[str(D)] = float(max_diff)

    # Integrated identity for f(p) = p^(3/2). No test of global sign is implied.
    p_power_check = {}
    for D in [4, 10]:
        nu = mp.mpf(D - 4) / 2
        def h_f1(b):
            n = mp.mpf("1.5")
            return mp.hyper([(n + 1) / 2], [mp.mpf(D - 2) / 2, (n + 3) / 2], -(b * b) / 4) / (n + 1)
        B = mp.mpf("80.0")
        def g(x):
            if abs(x) < mp.mpf("1e-25"):
                return mp.mpf(1)
            return mp.gamma(nu + 1) * mp.besselj(nu, x) / (x / 2) ** nu
        if D == 4:
            lhs = mp.quad(lambda b: b * mp.log(B / b) * h_f1(b), [0, B])
        else:
            lhs = mp.quad(lambda b: b * (1 - (b / B) ** (D - 4)) * h_f1(b), [0, B]) / (D - 4)
        rhs = mp.quad(lambda p: p ** mp.mpf("-0.5") * (1 - g(B * p)), [0, 1])
        assert abs(lhs - rhs) < mp.mpf("1e-20"), (D, abs(lhs - rhs))
        p_power_check[str(D)] = {"B80_integral": float(lhs), "exact_lim_int_f_over_p2": 2.0, "diff_lhs_rhs": float(abs(lhs - rhs))}

    return {"max_identity_err_D4_to_D10": results, "f1_p32_convergence": p_power_check}


def verify_uniform_mixed_bound():
    """Symbolic and 40-digit checks for Theorem 4 and Corollary 2 (Section 4.3).

    Checks the AM-GM off-diagonal bound, the collective ray identity, the
    exact C_{D,q} table for scale-matched O(1) mixed kernels, the k=-1 gggh
    pole-contour kinematics, and the Laplace-Bessel hypergeometric identity.
    """
    Wa, Wgh, cG, cmix, a0, x, xs = sp.symbols("Wa Wgh cG cmix a0 x xs", real=True)
    amgm_diff = sp.expand((Wa + Wgh / 2) ** 2 / 2 - Wa * Wgh - (Wa - Wgh / 2) ** 2 / 2)
    assert amgm_diff == 0

    ray_diff = sp.expand(
        (cG * x**2 + cmix * x + a0)
        - (cG * xs**2 + cmix * xs + a0)
        - (x - xs) * (cG * (x + xs) + cmix)
    )
    assert ray_diff == 0

    # Exact closed-form constants C_{D,q} / (|alpha_mix| / |w_0|)
    # C_{D,q} = nu * Gamma(nu + q/2) / (sqrt(2) * 2^q * Gamma(nu + q + 1) * Gamma(q/2 + 1))
    constants_exact = {}
    constants_float = {}
    for D_int in [5, 6, 8, 10]:
        nu = sp.Rational(D_int - 4, 2)
        constants_exact[str(D_int)] = {}
        constants_float[str(D_int)] = {}
        for q_int in [0, 1, 2, 3]:
            C_expr = sp.simplify(
                nu * sp.gamma(nu + sp.Rational(q_int, 2))
                / (sp.sqrt(2) * (2 ** q_int) * sp.gamma(nu + q_int + 1) * sp.gamma(sp.Rational(q_int, 2) + 1))
            )
            if q_int == 0:
                assert sp.simplify(C_expr - sp.sqrt(2) / 2) == 0
            constants_exact[str(D_int)][str(q_int)] = str(C_expr)
            constants_float[str(D_int)][str(q_int)] = float(C_expr)

    assert sp.simplify(sp.sympify(constants_exact["10"]["0"]) - sp.sqrt(2) / 2) == 0
    assert sp.simplify(sp.sympify(constants_exact["10"]["1"]) - 15 * sp.sqrt(2) / 128) == 0
    assert sp.simplify(sp.sympify(constants_exact["10"]["2"]) - 3 * sp.sqrt(2) / 160) == 0
    assert sp.simplify(sp.sympify(constants_exact["10"]["3"]) - 7 * sp.sqrt(2) / 3072) == 0

    # Check gggh massless-pole residue theorem:
    # For f_pole(s) = 1/(s*t*u) = -1/(t*s*(s+t)), Res_{s=0} + Res_{s=-t} of s^m f_pole(s)
    # vanishes for every integer m <= 0 and equals -1/t = 1/p^2 for m = 1 (s * f_pole).
    sv, tv = sp.symbols("s t")
    f_pole = -1 / (tv * sv * (sv + tv))
    pole_res_m = {}
    for m_int in [1, 0, -1, -2, -3]:
        integrand = sv ** m_int * f_pole
        tot = sp.simplify(sp.residue(integrand, sv, 0) + sp.residue(integrand, sv, -tv))
        if m_int == 1:
            assert sp.simplify(tot - (-1 / tv)) == 0
        else:
            assert tot == 0
        pole_res_m[str(m_int)] = str(tot)

    # Check general-D gauge invariance and CM magnitude of K_R^EYM = (e4.k2)*s - (e4.k3)*t
    mv, th = sp.symbols("m th", positive=True)
    eta = sp.diag(-1, 1, 1, 1)
    k1 = sp.Matrix([mv / 2, 0, 0, mv / 2])
    k2 = sp.Matrix([mv / 2, 0, 0, -mv / 2])
    k3 = sp.Matrix([-mv / 2, -mv / 2 * sp.sin(th), 0, -mv / 2 * sp.cos(th)])
    k4 = sp.Matrix([-mv / 2, mv / 2 * sp.sin(th), 0, mv / 2 * sp.cos(th)])
    e4 = sp.Matrix([0, sp.cos(th), 0, -sp.sin(th)])
    dot = lambda a, b: (a.T * eta * b)[0, 0]
    s_cm = sp.trigsimp(-dot(k1 + k2, k1 + k2))
    t_cm = sp.trigsimp(-dot(k1 + k3, k1 + k3))
    u_cm = sp.trigsimp(-dot(k1 + k4, k1 + k4))
    assert sp.trigsimp(s_cm + t_cm + u_cm) == 0
    assert sp.trigsimp(dot(e4, k4)) == 0 and sp.trigsimp(dot(e4, e4) - 1) == 0
    ward_kr = sp.trigsimp(dot(k4, k2) * s_cm - dot(k4, k3) * t_cm)
    assert ward_kr == 0
    kr_cm = sp.trigsimp(dot(e4, k2) * s_cm - dot(e4, k3) * t_cm)
    assert sp.trigsimp(kr_cm - mv**3 * sp.sin(th) / 2) == 0
    assert sp.trigsimp(kr_cm**2 - s_cm * (-t_cm) * (-u_cm)) == 0

    # Check exact L^2 norm ratio J*(J+D-3) for sin(th)*P_J^{(D)'}(cos th) in D=4,10
    # and impact-parameter convergence hat_d_{01} -> (b*p)/(2*(nu+1)) * g_{nu+1}(b*p).
    xv = sp.Symbol("x")
    d01_checks = {}
    for D_int in [4, 10]:
        nu_int = (D_int - 4) // 2
        lam_r = sp.Rational(D_int - 3, 2)
        polys = [sp.Integer(1), xv]
        for k_i in range(1, 5):
            polys.append(sp.expand((2 * (k_i + lam_r) * xv * polys[-1] - k_i * polys[-2]) / (k_i + 2 * lam_r)))
        for J_i in [1, 3, 5]:
            dp = sp.diff(polys[J_i], xv)
            num = sp.integrate((1 - xv**2) ** (nu_int + 1) * dp**2, (xv, -1, 1))
            den = sp.integrate((1 - xv**2) ** nu_int * polys[J_i] ** 2, (xv, -1, 1))
            assert sp.simplify(num / den - J_i * (J_i + D_int - 3)) == 0
        # Impact-parameter convergence at b = 2.5, p = 0.6, m = 320
        b_t, p_t = mp.mpf("2.5"), mp.mpf("0.6")
        J_t = 401
        x0 = 1 - 2 * p_t**2 / mp.mpf(320) ** 2
        lam_m = mp.mpf(D_int - 3) / 2
        p_a, p_b = mp.mpf(1), x0
        dp_a, dp_b = mp.mpf(0), mp.mpf(1)
        for k_i in range(1, J_t):
            c1 = 2 * (k_i + lam_m)
            dn = k_i + 2 * lam_m
            p_c = (c1 * x0 * p_b - k_i * p_a) / dn
            dp_c = (c1 * (p_b + x0 * dp_b) - k_i * dp_a) / dn
            p_a, p_b = p_b, p_c
            dp_a, dp_b = dp_b, dp_c
        d01_val = mp.sqrt(1 - x0**2) * dp_b / mp.sqrt(J_t * (J_t + D_int - 3))
        nu_m = mp.mpf(D_int - 4) / 2
        lim_val = (b_t * p_t) / (2 * (nu_m + 1)) * mp.gamma(nu_m + 2) * mp.besselj(nu_m + 1, b_t * p_t) / (b_t * p_t / 2) ** (nu_m + 1)
        assert abs(d01_val - lim_val) < mp.mpf("2e-3")
        d01_checks[str(D_int)] = {
            "exact_L2_ratios_J1_3_5": [j * (j + D_int - 3) for j in [1, 3, 5]],
            "hat_d01_m320_J401": float(d01_val),
            "bessel_limit": float(lim_val),
            "diff": float(abs(d01_val - lim_val)),
        }

    # 40-digit verification of the exact Laplace-Bessel hypergeometric identity:
    # int_0^inf b * exp(-eps*b) * (b*p)^q * g_{nu+q}(b*p) db
    #   = (1/p^2) * Gamma(q+2)/(1+a^2)^((q+2)/2) * 2F1((q+2)/2, (2*nu+q-1)/2; nu+q+1; 1/(1+a^2))
    # where a = eps / p > 0, covering both B < 0 (D=4.5, q=0) and B >= 0.
    def g_mp(nu_, x_):
        if abs(x_) < mp.mpf("1e-25"):
            return mp.mpf(1)
        return mp.gamma(nu_ + 1) * mp.besselj(nu_, x_) / (x_ / 2) ** nu_

    laplace_max_err = {}
    p_test = mp.mpf("0.63")
    eps_quad = mp.mpf("0.5")
    for D_s in ["4.5", "5", "6", "10"]:
        D_mp = mp.mpf(D_s)
        nu_mp = (D_mp - 4) / 2
        d_max = mp.mpf(0)
        for q_int in [0, 1, 2, 3]:
            q_mp = mp.mpf(q_int)
            B_param = (2 * nu_mp + q_mp - 1) / 2
            kappa = (
                (2 ** (q_mp + 1))
                * mp.gamma(nu_mp + q_mp + 1)
                * mp.gamma(q_mp / 2 + 1)
                / mp.gamma(nu_mp + q_mp / 2)
            )
            bound_val = kappa if B_param >= 0 else mp.gamma(q_mp + 2)
            a_q = eps_quad / p_test
            lhs = mp.quad(
                lambda b: b * mp.exp(-eps_quad * b) * (b * p_test) ** q_mp * g_mp(nu_mp + q_mp, b * p_test),
                [0, mp.inf],
            )
            rhs = (
                mp.gamma(q_mp + 2)
                / ((1 + a_q**2) ** ((q_mp + 2) / 2))
                * mp.hyp2f1((q_mp + 2) / 2, B_param, nu_mp + q_mp + 1, 1 / (1 + a_q**2))
                / (p_test**2)
            )
            d_max = max(d_max, abs(lhs - rhs))
            # Check uniform positivity and upper bound across several a = eps/p
            for a_s in ["0.001", "0.1", "1.0", "5.0"]:
                a_v = mp.mpf(a_s)
                val = (
                    mp.gamma(q_mp + 2)
                    / ((1 + a_v**2) ** ((q_mp + 2) / 2))
                    * mp.hyp2f1((q_mp + 2) / 2, B_param, nu_mp + q_mp + 1, 1 / (1 + a_v**2))
                    / (p_test**2)
                )
                assert 0 < val <= bound_val / (p_test**2) * (1 + mp.mpf("1e-30"))
            # Check limit as a -> 0+
            a_tiny = mp.mpf("1e-6")
            val_tiny = (
                mp.gamma(q_mp + 2)
                / ((1 + a_tiny**2) ** ((q_mp + 2) / 2))
                * mp.hyp2f1((q_mp + 2) / 2, B_param, nu_mp + q_mp + 1, 1 / (1 + a_tiny**2))
                / (p_test**2)
            )
            assert abs(val_tiny - kappa / (p_test**2)) / (kappa / (p_test**2)) < mp.mpf("1e-5")
        assert d_max < mp.mpf("1e-32"), (D_s, d_max)
        laplace_max_err[D_s] = float(d_max)

    # Check multi-harmonic scale-matched linear combinations Phi(z) = sum w_j z^{q_j} g_{3+q_j}(z) in D=10
    # with exact kappa_10(q) = [6, 128/5, 160, 9216/7] and C_Phi = 6 / (sqrt(2) * |kappa_Phi|).
    k10 = [sp.Integer(6), sp.Rational(128, 5), sp.Integer(160), sp.Rational(9216, 7)]
    for q_i, kv in enumerate(k10):
        kv_sym = sp.simplify(2 ** (q_i + 1) * sp.gamma(4 + q_i) * sp.gamma(sp.Rational(q_i, 2) + 1) / sp.gamma(3 + sp.Rational(q_i, 2)))
        assert sp.simplify(kv_sym - kv) == 0
    multi_harmonic = {}
    for label, weights_q in [
        ("g3_plus_2_bp_g4", [(0, sp.Integer(1)), (1, sp.Integer(2))]),
        ("g3_minus_1over8_bp_g4", [(0, sp.Integer(1)), (1, sp.Rational(-1, 8))]),
        ("g3_minus_half_bp_g4_plus_1over20_bp2_g5", [(0, sp.Integer(1)), (1, sp.Rational(-1, 2)), (2, sp.Rational(1, 20))]),
    ]:
        k_phi = sp.simplify(sum(w * k10[q_i] for q_i, w in weights_q))
        assert k_phi != 0
        C_phi = sp.simplify(6 / (sp.sqrt(2) * sp.Abs(k_phi)))
        a_q = eps_quad / p_test
        lhs_m = mp.quad(
            lambda b: b * mp.exp(-eps_quad * b) * sum(
                mp.mpf(w.p) / mp.mpf(w.q) * (b * p_test) ** q_i * g_mp(3 + q_i, b * p_test)
                for q_i, w in weights_q
            ),
            [0, mp.inf],
        )
        rhs_m = sum(
            mp.mpf(w.p) / mp.mpf(w.q)
            * mp.gamma(q_i + 2)
            / ((1 + a_q**2) ** ((q_i + 2) / 2))
            * mp.hyp2f1((q_i + 2) / 2, (5 + q_i) / mp.mpf(2), 4 + q_i, 1 / (1 + a_q**2))
            / (p_test**2)
            for q_i, w in weights_q
        )
        err_m = abs(lhs_m - rhs_m)
        assert err_m < mp.mpf("1e-32"), (label, err_m)
        multi_harmonic[label] = {
            "kappa_Phi_exact": str(k_phi),
            "C_Phi_exact": str(C_phi),
            "C_Phi_float": float(C_phi),
            "laplace_quad_err": float(err_m),
        }

    # Exact sharp W_1-free SO(N) (N>=4) identity:
    #   W_5 + [N(N-2)/(N^2-8)] W_2 + [6N/(N^2-8)] W_4 + [2(N-4)/(N^2-8)] W_6 = [4(N-2)/(N^2-8)] h_D
    # and its blending with the singlet+odd identity in Section 4.2's two-shift system.
    Ns = sp.Symbol("N", positive=True)
    v_u10_s = [0, 2 / (Ns - 2), 2 * (Ns - 5) / (3 * (Ns - 2)), -sp.Rational(2, 3), 2 / (Ns - 2), -2 / (Ns - 2)]
    v_v10_s = [0, 4 / (Ns - 2), -4 / (Ns - 2), 0, -4 / (Ns - 2), 4 / (Ns - 2)]
    v_u20_s = [2 / (Ns * (Ns - 1)), -4 / (Ns * (Ns - 2)), (Ns**2 - 3 * Ns + 8) / (3 * (Ns - 2) * (Ns - 1)), sp.Rational(1, 6), 0, -sp.Rational(1, 2)]
    v_d_s = [0, 0, sp.Rational(2, 3), sp.Rational(1, 3), 0, 1]
    w_sharp = [0, Ns * (Ns - 2) / (Ns**2 - 8), 0, 6 * Ns / (Ns**2 - 8), 1, 2 * (Ns - 4) / (Ns**2 - 8)]
    gamma_N = 4 * (Ns - 2) / (Ns**2 - 8)
    for vec in (v_u10_s, v_v10_s, v_u20_s):
        assert sp.simplify(sum(w_sharp[i] * vec[i] for i in range(6))) == 0
    assert sp.simplify(sum(w_sharp[i] * v_d_s[i] for i in range(6)) - gamma_N) == 0
    gamma_32 = sp.simplify(gamma_N.subs(Ns, 32))
    assert gamma_32 == sp.Rational(15, 127)
    lam_32_shift = sp.Rational(1, 4 * 496)
    inv_ca_32_shift = sp.simplify(gamma_32 / (1 - lam_32_shift * (1 - gamma_32)))
    assert inv_ca_32_shift == sp.Rational(620, 5247)
    sharp_so_n = {
        "W1_free_weights_W1_to_W6": [str(x) for x in w_sharp],
        "gamma_N": str(gamma_N),
        "gamma_SO32": str(gamma_32),
        "sqrt_gamma_SO32_float": float(sp.sqrt(gamma_32)),
        "two_shift_SO32_alpha1_omega1_factor_sq": str(inv_ca_32_shift),
        "two_shift_SO32_alpha1_omega1_factor_float": float(sp.sqrt(inv_ca_32_shift)),
        "C_10_0_SO32_base_float": float(sp.sqrt(gamma_32 / 2)),
        "C_10_1_SO32_base_float": float(sp.Rational(15, 64) * sp.sqrt(gamma_32 / 2)),
    }

    return {
        "amgm_identity_residual": str(amgm_diff),
        "collective_ray_identity_residual": str(ray_diff),
        "C_D_q_over_alpha_over_w0_exact": constants_exact,
        "C_D_q_over_alpha_over_w0_float": constants_float,
        "kappa_10_q0_to_q3": [str(x) for x in k10],
        "multi_harmonic_D10_checks": multi_harmonic,
        "sharp_SO_N_factor": sharp_so_n,
        "gggh_pole_residue_by_power_m": pole_res_m,
        "gggh_KR_EYM_ward_residual": str(ward_kr),
        "gggh_KR_EYM_cm": str(kr_cm),
        "d01_impact_parameter_checks": d01_checks,
        "laplace_bessel_max_err_q0_to_q3": laplace_max_err,
    }


def verify_scale_mismatched_counterexample():
    """Sharpness check for Section 4.3: unbounded |c_mix|/c_G without scale matching.

    In D=10, SO(N) (N >= 4), with W_mix(b) = int g_3(b*p) * p * d mu_mix(p)
    and c_mix = int p^{-2} d mu_mix(p), the rescaled radial autocorrelation
    measure of the radius-1/2 ball in R^8 satisfies all six-channel and 2x2
    PSD inequalities at every b >= 0 while |c_mix|/c_G grows as 1/p_0.
    """
    N = sp.Symbol("N", positive=True)
    # Evaluate leading SO(N) gluon diagonals at F1 = h_D/2, F2 = F3 = 0
    v_u10 = [0, 2 / (N - 2), 2 * (N - 5) / (3 * (N - 2)), -sp.Rational(2, 3), 2 / (N - 2), -2 / (N - 2)]
    v_2m2st = [0, 0, sp.Rational(2, 3), sp.Rational(1, 3), 0, 1]
    W_over_hD = [sp.factor(v_u10[i] / 2 + v_2m2st[i]) for i in range(6)]
    expected_W = [0, 1 / (N - 2), (N - 3) / (N - 2), 0, 1 / (N - 2), (N - 3) / (N - 2)]
    assert all(sp.simplify(a - b) == 0 for a, b in zip(W_over_hD, expected_W))

    # Closed-form V_8(u) = int_u^1 (1 - s^2)^(7/2) ds and exact moments of d mu_0(u) = u^7 V_8(u) du / m7
    u, s = sp.symbols("u s", positive=True)
    V8_expr = sp.simplify(sp.integrate((1 - s**2) ** sp.Rational(7, 2), (s, u, 1)))
    assert sp.simplify(sp.diff(V8_expr, u) + (1 - u**2) ** sp.Rational(7, 2)) == 0
    assert sp.simplify(V8_expr.subs(u, 1)) == 0

    def exact_mom(k):
        return sp.simplify(
            sp.gamma(sp.Rational(k, 2) + 1)
            * sp.gamma(sp.Rational(9, 2))
            / (2 * (k + 1) * sp.gamma(sp.Rational(k, 2) + sp.Rational(11, 2)))
        )

    m7 = exact_mom(7)
    m5 = exact_mom(5)
    m4 = exact_mom(4)
    inv2_exact = sp.simplify(m5 / m7)
    inv3_exact = sp.simplify(m4 / m7)
    ratio_exact = sp.simplify(m4 / m5)
    assert m7 == 35 * sp.pi / 524288
    assert inv2_exact == sp.Rational(64, 21)
    assert inv3_exact == sp.Rational(4194304, 225225) / sp.pi
    assert ratio_exact == sp.Rational(65536, 10725) / sp.pi
    so32_prefactor = sp.simplify(ratio_exact / sp.sqrt(2 * (32 - 2)))
    assert sp.simplify(so32_prefactor - sp.Rational(32768, 10725) / (sp.sqrt(15) * sp.pi)) == 0

    # 40-digit verification that int_0^1 g_3(b*u) d mu_0(u) == [g_4(b/2)]^2 >= 0
    def V8_mp(uv):
        sq = mp.sqrt(1 - uv * uv)
        return (
            uv**7 * sq / 8
            - 25 * uv**5 * sq / 48
            + 163 * uv**3 * sq / 192
            - 93 * uv * sq / 128
            - 35 * mp.asin(uv) / 128
            + 35 * mp.pi / 256
        )

    m7_mp = 35 * mp.pi / 524288
    def g_mp(nu_, x_):
        if abs(x_) < mp.mpf("1e-25"):
            return mp.mpf(1)
        return mp.gamma(nu_ + 1) * mp.besselj(nu_, x_) / (x_ / 2) ** nu_

    max_h0_err = mp.mpf(0)
    for b_s in ["0.0", "1.5", "5.0", "12.0"]:
        b_v = mp.mpf(b_s)
        h_num = mp.quad(lambda uv: g_mp(3, b_v * uv) * (uv**7) * V8_mp(uv), [0, 1]) / m7_mp
        h_ex = g_mp(4, b_v / 2) ** 2
        max_h0_err = max(max_h0_err, abs(h_num - h_ex))
    assert max_h0_err < mp.mpf("1e-35"), max_h0_err

    # Check moments by direct 40-digit quadrature and scaling of |c_mix|/c_G at p0 = 1, 0.1, 0.01
    inv2_num = mp.quad(lambda uv: (uv**5) * V8_mp(uv), [0, 1]) / m7_mp
    inv3_num = mp.quad(lambda uv: (uv**4) * V8_mp(uv), [0, 1]) / m7_mp
    assert abs(inv2_num - mp.mpf(64) / 21) < mp.mpf("1e-35")
    assert abs(inv3_num - mp.mpf(4194304) / (225225 * mp.pi)) < mp.mpf("1e-35")

    pref_mp = mp.mpf(32768) / (10725 * mp.sqrt(15) * mp.pi)
    samples = {}
    for p0_s in ["1", "0.1", "0.01"]:
        p0 = mp.mpf(p0_s)
        cG_val = 2 * inv2_num / p0
        cmix_val = -mp.sqrt(mp.mpf(2) / 30) * inv3_num / (p0**2)
        rat = abs(cmix_val) / cG_val
        assert abs(rat - pref_mp / p0) < mp.mpf("1e-33")
        samples[p0_s] = {
            "c_G": float(cG_val),
            "c_mix": float(cmix_val),
            "abs_c_mix_over_c_G": float(rat),
        }

    # Check E_8 sharp point W = (0, 1/7, 6/7, 1, 0)*h_D at F1 = -3/2 h_D, F2 = 3/2 h_D, F3 = 0
    v1_e8 = [0, sp.Rational(15, 7), sp.Rational(-15, 7), sp.Rational(-1, 3), sp.Rational(1, 3)]
    v2_e8 = [0, sp.Rational(15, 7), sp.Rational(-15, 7), sp.Rational(1, 3), sp.Rational(-1, 3)]
    vd_e8 = [0, sp.Rational(1, 7), sp.Rational(6, 7), 0, 1]
    W_e8_ce = [sp.Rational(-3, 2) * v1_e8[i] + sp.Rational(3, 2) * v2_e8[i] + vd_e8[i] for i in range(5)]
    assert W_e8_ce == [0, sp.Rational(1, 7), sp.Rational(6, 7), 1, 0]

    return {
        "scope": "D=10, SO(N) (N>=4) and E_8 with W_mix(b)=int g_3(b*p)*p*d mu_mix(p) and c_mix=int p^{-2} d mu_mix(p)",
        "W_over_hD_at_F1_half": [str(x) for x in W_over_hD],
        "E8_W_over_hD_at_F1_m3half_F2_3half": [str(x) for x in W_e8_ce],
        "m7_exact": str(m7),
        "int_u_minus2_dmu0": str(inv2_exact),
        "int_u_minus3_dmu0": str(inv3_exact),
        "moment_ratio": str(ratio_exact),
        "SO32_p0_times_abs_cmix_over_cG": str(so32_prefactor),
        "SO32_p0_times_abs_cmix_over_cG_float": float(so32_prefactor),
        "h0_equals_g4_sq_max_err": float(max_h0_err),
        "SO32_samples": samples,
    }


def verify_degenerate_kappa_zero_counterexample():
    """Sharpness check for Theorem 4 Case 3: necessity of kappa_Phi != 0 in D=10.

    For Phi_deg(z) = g_3(z) - (3/80)*z^2*g_5(z), kappa_Phi = 6 - (3/80)*160 = 0.
    The exact antiderivative F(z) = int_0^z t*Phi_deg(t) dt satisfies
      F(z) = (-48*J_2(z) + 144*J_4(z))/z^2 + 288*J_3(z)/z^3
    with F(0) = 0 and psi(z) = F(z)/z^2 = O(z^{-9/2}).
    With d mu_mix(p) = p * 1_{[p_0, 1]}(p) dp, W_mix(b) = psi(b) - p_0^2*psi(b*p_0)
    is dominated by 22*(h_dom(b) + p_0^2*h_dom(b*p_0)) at every b >= 0 with
    p_0-independent c_G, while c_mix = ln(1/p_0) -> infinity.
    """
    z = sp.Symbol("z", positive=True)
    # Exact check of kappa_Phi = 0
    k0, k2 = sp.Integer(6), sp.Integer(160)
    assert k0 - sp.Rational(3, 80) * k2 == 0

    # Exact antiderivative identity dF/dz = z * Phi_deg(z) = (48*J_3(z) - 144*J_5(z)) / z^2
    F_expr = (-48 * sp.besselj(2, z) + 144 * sp.besselj(4, z)) / z**2 + 288 * sp.besselj(3, z) / z**3
    rhs_expr = (48 * sp.besselj(3, z) - 144 * sp.besselj(5, z)) / z**2
    # Verify exact identity using Bessel recurrence derivatives:
    # d/dz(J_n/z^n) = -J_{n+1}/z^n, d/dz(J_4/z^2) = -J_5/z^2 + 2*J_4/z^3
    diff_series = sp.series(sp.diff(F_expr, z) - rhs_expr, z, 0, 14).removeO()
    assert diff_series == 0
    assert sp.limit(F_expr, z, 0) == 0
    assert sp.limit(F_expr / z**2, z, 0) == sp.Rational(1, 2)

    # Exact rational constants for h_+(z) = [g_4(z/2)]^2 + [g_5(z/2)]^2
    # From Weber-Schafheitlin: int_0^inf b [g_m(b/2)]^2 db = 8*m^2 / (2*m - 1)
    # => c_{G,+} = (1/6)*(128/7 + 200/9) = 64/21 + 100/27 = 1276/189
    c_g_plus = sp.Rational(64, 21) + sp.Rational(100, 27)
    assert c_g_plus == sp.Rational(1276, 189)
    # Lower bound on h_+(z) for z in [0, 2]: (19/20)^2 + (23/24)^2 = 26221/14400 > 3/2
    h_plus_lb = sp.Rational(19, 20) ** 2 + sp.Rational(23, 24) ** 2
    assert h_plus_lb == sp.Rational(26221, 14400) and h_plus_lb > sp.Rational(3, 2)
    c_g_dom = sp.simplify(c_g_plus / (1 - 1 / sp.sqrt(2)))
    assert sp.simplify(c_g_dom - sp.Rational(1276, 189) * (2 + sp.sqrt(2))) == 0

    # 40-digit numerical check of F(z) = int_0^z t*Phi_deg(t) dt and int_0^inf b*[g_5(b/2)]^2 db = 200/9
    def g_mp(nu_, x_):
        if abs(x_) < mp.mpf("1e-25"):
            return mp.mpf(1)
        return mp.gamma(nu_ + 1) * mp.besselj(nu_, x_) / (x_ / 2) ** nu_

    max_F_err = mp.mpf(0)
    for zv_s in ["0.7", "3.2", "11.5"]:
        zv = mp.mpf(zv_s)
        lhs = mp.quad(lambda t: t * (g_mp(3, t) - mp.mpf(3) / 80 * (t**2) * g_mp(5, t)), [0, zv])
        rhs = (-48 * mp.besselj(2, zv) + 144 * mp.besselj(4, zv)) / (zv**2) + 288 * mp.besselj(3, zv) / (zv**3)
        max_F_err = max(max_F_err, abs(lhs - rhs))
    assert max_F_err < mp.mpf("1e-35"), max_F_err

    # Verify W_mix(b) = psi(b) - p_0^2*psi(b*p_0) against direct integration at p_0 = 0.2, b = 4.5
    p0_t, b_t = mp.mpf("0.2"), mp.mpf("4.5")
    def psi_mp(zv):
        return ((-48 * mp.besselj(2, zv) + 144 * mp.besselj(4, zv)) / (zv**4)
                + 288 * mp.besselj(3, zv) / (zv**5))
    w_direct = mp.quad(lambda p: (g_mp(3, b_t * p) - mp.mpf(3) / 80 * ((b_t * p) ** 2) * g_mp(5, b_t * p)) * p, [p0_t, 1])
    w_exact = psi_mp(b_t) - (p0_t**2) * psi_mp(b_t * p0_t)
    w_err = abs(w_direct - w_exact)
    assert w_err < mp.mpf("1e-35"), w_err

    # Verify M_0 = 22 analytic domination on sample points z in [0.1, 200]
    def h_dom_mp(zv):
        return sum((mp.mpf(2) ** (-mp.mpf("2.5") * n)) * (g_mp(4, zv / (2 ** (n + 1))) ** 2 + g_mp(5, zv / (2 ** (n + 1))) ** 2)
                   for n in range(18))
    max_ratio = mp.mpf(0)
    for zv_s in ["0.1", "1.5", "3.0", "5.0", "20.0", "100.0"]:
        zv = mp.mpf(zv_s)
        r = abs(psi_mp(zv)) / h_dom_mp(zv)
        assert r < 22
        max_ratio = max(max_ratio, r)

    return {
        "scope": "D=10, SO(N) (N>=4) with scale-matched degenerate Phi_deg(z) = g_3(z) - (3/80)*z^2*g_5(z), kappa_Phi = 0",
        "c_G_plus_exact": str(c_g_plus),
        "c_G_dom_exact": str(c_g_dom),
        "h_plus_lower_bound_0_to_2": str(h_plus_lb),
        "analytic_M0": 22,
        "F_antiderivative_max_err": float(max_F_err),
        "W_mix_identity_err": float(w_err),
        "max_sampled_psi_over_h_dom": float(max_ratio),
        "asymptotic_growth": "c_mix / c_G = ln(1/p_0) / (88 * sqrt((N-2)/2) * c_G_dom) -> infinity as p_0 -> 0+",
    }


def verify_spinning_x0_extension():
    """Section 4.3 non-pointwise spinning-X_0 extension and exact A >= 1/2 sharpness.

    When X_0 adds no pole, leaves gg and hh diagonals unchanged, shifts
    W_gh^o = 2 h_K + h_X >= 0, and enters S_12 = -alpha * tilde_h_X with a
    different scale-matched spinning kernel Psi_X (kappa_{Psi_X} != 0),
    splitting H_P = H_S + H_A proves A*|c_X| <= M_S with
      A = |alpha| * sqrt(n_V * omega) * |kappa_{Psi_X}| / (D - 4).
    For every A >= 1/2: c_G >= M_A >= 0 and |c_mix| <= C_Phi * c_G with zero
    loss in C_Phi. For every 0 < A < 1/2 in D=10 with Psi_X(z) = (1/8) z^2 g_5(z),
    an explicit closed-form Sonine-Laplacian / R^12 ball construction in full
    6-channel SO(N) (N>=4) and 5-channel E_8 attains c_G = 8*(A - 1/2) < 0.
    """
    n, omega, a = sp.symbols("n_V omega alpha", positive=True)
    W1, Wa, Wb, K, C, X = sp.symbols("W1 Wadj Wother h_K h_C h_X", real=True)
    D_h = n * W1 / 2 + Wa + Wb
    gh = 2 * K + X
    H_S = n * W1 / 2 + omega * C
    H_A = Wa + Wb + gh / 2
    split_res = sp.simplify(H_S + H_A - (D_h + K + omega * C + X / 2))
    assert split_res == 0

    # Singlet AM-GM: H_S^2 - n_V*omega*(2*W1*h_C) = (n_V*W1/2 - omega*h_C)^2 >= 0
    singlet_amgm_res = sp.simplify(H_S**2 - n * omega * (2 * W1 * C) - (n * W1 / 2 - omega * C) ** 2)
    assert singlet_amgm_res == 0

    # Moment identity: if M_S + M_A = c_G + c_X/2, then
    #   c_G = M_A + (1 - 1/(2*A))*M_S + (M_S/(2*A) - c_X/2)
    MS, MA, cG, cX, A_sym = sp.symbols("M_S M_A c_G c_X A", real=True)
    mom_res = sp.simplify((MS + MA - cX / 2) - (MA + (1 - 1 / (2 * A_sym)) * MS + (MS / (2 * A_sym) - cX / 2)))
    assert mom_res == 0

    # Check kappa_{D,q} for q=0 (recovers Section 4.2 det T >= 0) and Psi_X = (1/8) z^2 g_{nu+2}(z)
    nu = sp.Symbol("nu", positive=True)
    k_D0 = sp.simplify(2 * sp.gamma(nu + 1) * sp.gamma(1) / sp.gamma(nu))
    assert sp.simplify(k_D0 - 2 * nu) == 0
    k_psi2 = sp.simplify(sp.Rational(1, 8) * 2**3 * sp.gamma(nu + 3) * sp.gamma(2) / sp.gamma(nu + 1))
    assert sp.simplify(k_psi2 - (nu + 1) * (nu + 2)) == 0
    assert sp.simplify(k_psi2.subs(nu, 3) - 20) == 0

    # Sharp SO(N) lambda = 1/(4*A^2) blend for A >= 1/2
    gamma32 = sp.Rational(15, 127)
    A_paired_10 = sp.Rational(5, 3)  # alpha = 1/(2*sqrt(n_V)), omega = 1, kappa_{Psi_X} = 20, D-4 = 6
    lam_paired = sp.simplify(1 / (4 * A_paired_10**2))
    fac_sq_paired = sp.simplify(gamma32 / (1 - lam_paired * (1 - gamma32)))
    assert lam_paired == sp.Rational(9, 100) and fac_sq_paired == sp.Rational(375, 2923)
    A_unit_10 = sp.Rational(10, 3) * sp.sqrt(496)  # SO(32), alpha = 1, omega = 1
    lam_unit = sp.simplify(1 / (4 * A_unit_10**2))
    fac_sq_unit = sp.simplify(gamma32 / (1 - lam_unit * (1 - gamma32)))
    assert lam_unit == sp.Rational(9, 198400) and fac_sq_unit == sp.Rational(186000, 1574737)

    # Pure-singlet gluon configurations (W_a = W_a' = 0, W_1 = (2/n_V) h_D, all W_R >= 0)
    N = sp.Symbol("N", positive=True)
    v_u10 = [0, 2 / (N - 2), 2 * (N - 5) / (3 * (N - 2)), -sp.Rational(2, 3), 2 / (N - 2), -2 / (N - 2)]
    v_v10 = [0, 4 / (N - 2), -4 / (N - 2), 0, -4 / (N - 2), 4 / (N - 2)]
    v_u20 = [2 / (N * (N - 1)), -4 / (N * (N - 2)), (N**2 - 3 * N + 8) / (3 * (N - 2) * (N - 1)), sp.Rational(1, 6), 0, -sp.Rational(1, 2)]
    v_d = [0, 0, sp.Rational(2, 3), sp.Rational(1, 3), 0, 1]
    W_son_singlet = [sp.factor((2 / N) * v_u10[i] + (1 / N) * v_v10[i] + 2 * v_u20[i] + v_d[i]) for i in range(6)]
    exp_son = [4 / (N * (N - 1)), 0, 4 * (N - 2) * (N + 2) / (3 * N * (N - 1)), 2 * (N - 2) / (3 * N), 0, 0]
    assert all(sp.simplify(x - y) == 0 for x, y in zip(W_son_singlet, exp_son))

    # E_8 pure-singlet point computed directly from M_e8^{-1}: F1 = F2 = 0, F3 = 2 h_D
    lams_e8 = [sp.Integer(-1), sp.Rational(-1, 5), sp.Rational(1, 30), sp.Rational(-1, 2), sp.Integer(0)]
    par_e8 = [1, 1, 1, -1, -1]
    Xt_e8 = lams_e8
    Xu_e8 = [-lams_e8[i] if par_e8[i] == 1 else lams_e8[i] for i in range(5)]
    Xs_e8 = [sp.Integer(0) if par_e8[i] == 1 else 2 * lams_e8[i] for i in range(5)]
    M_e8 = sp.Matrix([[Xu_e8[i] + Xs_e8[i], -Xt_e8[i] - Xs_e8[i], 1, par_e8[i], 248 if i == 0 else 0] for i in range(5)])
    inv_e8 = M_e8.inv()
    v3_e8 = [inv_e8[3, i] + par_e8[i] * inv_e8[4, i] for i in range(5)]
    vd_e8 = [2 * inv_e8[2, i] for i in range(5)]
    W_e8_singlet = [2 * v3_e8[i] + vd_e8[i] for i in range(5)]
    assert W_e8_singlet == [sp.Rational(1, 124), sp.Rational(1, 4), sp.Rational(54, 31), 0, 0]

    # Exact closed-form Sonine-Laplacian counterexample for 0 < A < 1/2 in D=10 with Psi_X = (1/8) z^2 g_5(z)
    p = sp.Symbol("p", positive=True)
    V = {0: sp.pi / 2 - sp.asin(p)}
    for m in range(1, 8):
        V[2 * m] = sp.simplify(((2 * m - 1) * V[2 * m - 2] - p * (1 - p**2) ** sp.Rational(2 * m - 1, 2)) / (2 * m))
        assert sp.simplify(sp.diff(V[2 * m], p) + (1 - p**2) ** sp.Rational(2 * m - 1, 2)) == 0
        assert sp.simplify(V[2 * m].subs(p, 1)) == 0
    V12, V14 = V[12], V[14]
    I_tail = (1 - p**2) / 2 * V12 - sp.Rational(1, 2) * V14
    assert sp.simplify(sp.diff(I_tail, p) + p * V12) == 0
    assert sp.simplify(I_tail.subs(p, 1)) == 0

    def mom_V(m, k):
        return sp.simplify(
            sp.gamma(sp.Rational(k, 2) + 1)
            * sp.gamma(m + sp.Rational(1, 2))
            / (2 * (k + 1) * sp.gamma(sp.Rational(k, 2) + m + sp.Rational(3, 2)))
        )

    m11 = mom_V(6, 11)
    assert m11 == 77 * sp.pi / 33554432
    c_X_val = sp.simplify(mom_V(6, 7) / m11)
    c_weq_val = sp.simplify((40 * mom_V(6, 5) - 50 * mom_V(6, 7) - 40 * mom_V(7, 5)) / m11)
    assert c_X_val == 8 and c_weq_val == sp.Rational(80, 3)

    # 40-digit verification that int_0^1 g_3(b*p) w_eq(p) dp == (b^2/8) [g_6(b/2)]^2 >= 0
    def g_mp(nu_, x_):
        if abs(x_) < mp.mpf("1e-25"):
            return mp.mpf(1)
        return mp.gamma(nu_ + 1) * mp.besselj(nu_, x_) / (x_ / 2) ** nu_

    def V_mp(m_target, u_val):
        val = mp.pi / 2 - mp.asin(u_val)
        one_m_u2 = 1 - u_val * u_val
        pow_term = mp.sqrt(one_m_u2)
        for m in range(1, m_target + 1):
            val = ((2 * m - 1) * val - u_val * pow_term) / (2 * m)
            pow_term *= one_m_u2
        return val

    m11_mp = 77 * mp.pi / 33554432

    def w_eq_mp(u_val):
        return (10 * (u_val**7) * (4 - 5 * u_val * u_val) * V_mp(6, u_val) - 40 * (u_val**7) * V_mp(7, u_val)) / m11_mp

    max_weq_err = mp.mpf(0)
    for bv in ["0.0", "1.5", "5.0", "12.0"]:
        b_v = mp.mpf(bv)
        lhs = mp.quad(lambda pv: g_mp(3, b_v * pv) * w_eq_mp(pv), [0, 1])
        rhs = (b_v**2 / 8) * (g_mp(6, b_v / 2) ** 2)
        max_weq_err = max(max_weq_err, abs(lhs - rhs))
    assert max_weq_err < mp.mpf("1e-35"), max_weq_err

    # Multi-polarization block-matrix checks: rank-1 Frobenius-PSD saturation,
    # D=10 Euclidean multi-channel constants (3x3 and 4x4), and multi-singlet A_multi = sqrt(A1^2 + A2^2)
    u1, u2, v1, v2 = sp.symbols("u1 u2 v1 v2", real=True)
    A_r1 = sp.Matrix([[u1**2, u1 * u2], [u1 * u2, u2**2]])
    B_r1 = sp.Matrix([[v1**2, v1 * v2], [v1 * v2, v2**2]])
    W_r1 = sp.Matrix([[v1 * u1, v1 * u2], [v2 * u1, v2 * u2]])
    frob_sat_res = sp.simplify(sum(x**2 for x in W_r1) - A_r1.trace() * B_r1.trace())
    assert frob_sat_res == 0
    C0_10, C1_10, C2_10 = sp.sqrt(2) / 2, 15 * sp.sqrt(2) / 128, 3 * sp.sqrt(2) / 160
    C_3x3 = sp.simplify(sp.sqrt(C0_10**2 + C1_10**2))
    C_4x4 = sp.simplify(sp.sqrt(C0_10**2 + 2 * C1_10**2 + C2_10**2))
    assert sp.simplify(C_3x3 - sp.sqrt(8642) / 128) == 0
    assert sp.simplify(C_4x4 - sp.sqrt(56897) / 320) == 0
    A_multi_ex = sp.sqrt(sp.Rational(3, 10) ** 2 + sp.Rational(4, 10) ** 2)
    assert A_multi_ex == sp.Rational(1, 2)

    # Exact analytic attainment of sharp SO(N) Theorem 4 & Proposition 1 constants at W2=W4=W6=0
    # and sharpness of Corollary 2 collective ray threshold max(x_*, C - x_*)
    F1_sh = (N**2 - 2 * N - 4) / (N**2 - 8)
    F2_sh = -(N**2 - 6 * N + 12) / (2 * (N**2 - 8))
    F3_sh = 2 * N * (N - 4) / (N**2 - 8)
    W_son_sharp = [sp.factor(F1_sh * v_u10[i] + F2_sh * v_v10[i] + F3_sh * v_u20[i] + v_d[i]) for i in range(6)]
    gamma_N = 4 * (N - 2) / (N**2 - 8)
    exp_sharp = [4 * (N - 4) / ((N - 1) * (N**2 - 8)), 0, 2 * (N - 3) * (N - 2) * (N + 2) / ((N - 1) * (N**2 - 8)), 0, gamma_N, 0]
    assert all(sp.simplify(x - y) == 0 for x, y in zip(W_son_sharp, exp_sharp))
    assert sp.simplify((N * (N - 1) / 4) * W_son_sharp[0] - (1 - gamma_N)) == 0
    d_s, A_s, D0_s, am_s, w0_s, b_s = sp.symbols("d A D0 alpha_mix w0 beta", positive=True)
    gN_s = 1 - d_s
    lam_s = 1 / (4 * A_s**2)
    cG_att = sp.simplify(D0_s + ((1 - lam_s * d_s) * D0_s - 2 * lam_s * d_s * D0_s) + lam_s * d_s * D0_s)
    assert sp.simplify(cG_att - 2 * (1 - lam_s * d_s) * D0_s) == 0
    cmix_q0_att = am_s * sp.sqrt(2 * gN_s * (1 - lam_s * d_s)) * D0_s / w0_s
    assert sp.simplify((cmix_q0_att / cG_att) ** 2 - (gN_s / (1 - lam_s * d_s)) * (sp.sqrt(2) / 2 * am_s / w0_s) ** 2) == 0
    cG_q2_att = 2 * (1 - lam_s * d_s) * (sp.Rational(80, 3) / b_s)
    cmix_q2_att = am_s * sp.sqrt(2 * gN_s * (1 - lam_s * d_s)) / (w0_s * b_s)
    assert sp.simplify((cmix_q2_att / cG_q2_att) ** 2 - (gN_s / (1 - lam_s * d_s)) * (3 * sp.sqrt(2) / 160 * am_s / w0_s) ** 2) == 0
    x_s, xs_s, C_s = sp.symbols("x x_star C", real=True)
    cor2_sharp_res = sp.simplify(sp.expand((x_s - xs_s) * (x_s - (C_s - xs_s))) - (x_s**2 - C_s * x_s + xs_s * (C_s - xs_s)))
    assert cor2_sharp_res == 0

    return {
        "scope": "Non-pointwise spinning X_0 shift (pole-free X_0, unchanged gg/hh diagonals, W_gh^o = 2h_K + h_X, S_12 = -alpha*tilde_h_X) and multi-polarization Frobenius-PSD block extension",
        "split_identity_residual": str(split_res),
        "singlet_amgm_residual": str(singlet_amgm_res),
        "moment_identity_residual": str(mom_res),
        "kappa_PsiX_q2_exact": str(k_psi2),
        "kappa_PsiX_q2_D10": 20,
        "exact_threshold": "A = |alpha|*sqrt(n_V*omega)*|kappa_{Psi_X}|/(D-4) >= 1/2",
        "SO32_spinning_q2_paired_A": str(A_paired_10),
        "SO32_spinning_q2_paired_factor_sq": str(fac_sq_paired),
        "SO32_spinning_q2_paired_factor_float": float(sp.sqrt(fac_sq_paired)),
        "SO32_spinning_q2_unit_factor_sq": str(fac_sq_unit),
        "SO32_spinning_q2_unit_factor_float": float(sp.sqrt(fac_sq_unit)),
        "SO_N_pure_singlet_W_over_hD": [str(x) for x in W_son_singlet],
        "SO_N_sharp_attainment_W_over_hD": [str(x) for x in W_son_sharp],
        "E8_pure_singlet_W_over_hD": [str(x) for x in W_e8_singlet],
        "A_lt_half_counterexample_c_X": int(c_X_val),
        "A_lt_half_counterexample_c_weq": str(c_weq_val),
        "A_lt_half_counterexample_c_G_formula": "8*(A - 1/2)",
        "A_lt_half_w_eq_transform_max_err": float(max_weq_err),
        "multi_block_frobenius_rank1_residual": str(frob_sat_res),
        "multi_block_D10_3x3_q01_exact": str(C_3x3),
        "multi_block_D10_3x3_q01_float": float(C_3x3),
        "multi_block_D10_4x4_q0112_exact": str(C_4x4),
        "multi_block_D10_4x4_q0112_float": float(C_4x4),
        "multi_singlet_3_4_10_A_multi": str(A_multi_ex),
        "corollary2_sharp_ray_residual": str(cor2_sharp_res),
    }


def main():
    out = {
        "SO_N": verify_so_n_theorems(),
        "E8": verify_e8_theorems(),
        "E8xE8_full": verify_e8xe8_full(),
        "two_shift_check": verify_shifted_diagonal(),
        "green_bessel_identity": verify_green_bessel_identity(),
        "uniform_mixed_bound": verify_uniform_mixed_bound(),
        "scale_mismatched_counterexample": verify_scale_mismatched_counterexample(),
        "degenerate_kappa_zero_counterexample": verify_degenerate_kappa_zero_counterexample(),
        "spinning_x0_extension": verify_spinning_x0_extension(),
    }
    with open(HERE / "nogo_certificates.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Wrote nogo_certificates.json")
    print("  SO(32) lambda (l1=l5=0):", out["SO_N"]["lambda_SO32"], "cd =", out["SO_N"]["cd_SO32"])
    print("  SO(4,5,6) cd:", out["SO_N"]["cd_N_4_5_6_exact"])
    print("  E_8 lambda:", out["E8"]["lambda_E8"], "cd =", out["E8"]["cd_E8"])
    print("  Two-shift trace identity residual:", out["two_shift_check"]["trace_identity_residual"])
    print("  Green-Bessel max err (D=4..10):", out["green_bessel_identity"]["max_identity_err_D4_to_D10"])
    print("  Uniform bound C_{10,q} (q=0..3):", out["uniform_mixed_bound"]["C_D_q_over_alpha_over_w0_exact"]["10"])
    print("  Laplace-Bessel max err (D=4.5,5,6,10):", out["uniform_mixed_bound"]["laplace_bessel_max_err_q0_to_q3"])
    print("  Counterexample SO(32) p0*|c_mix|/c_G:", out["scale_mismatched_counterexample"]["SO32_p0_times_abs_cmix_over_cG"],
          "h0 err:", out["scale_mismatched_counterexample"]["h0_equals_g4_sq_max_err"])
    print("  Degenerate kappa_Phi=0 F err:", out["degenerate_kappa_zero_counterexample"]["F_antiderivative_max_err"],
          "max |psi|/h_dom:", out["degenerate_kappa_zero_counterexample"]["max_sampled_psi_over_h_dom"])
    print("  Spinning X_0 (A>=1/2): w_eq max err:", out["spinning_x0_extension"]["A_lt_half_w_eq_transform_max_err"],
          "SO(32) paired factor:", out["spinning_x0_extension"]["SO32_spinning_q2_paired_factor_sq"])


if __name__ == "__main__":
    main()
