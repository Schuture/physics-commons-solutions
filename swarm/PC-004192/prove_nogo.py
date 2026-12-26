"""Color and integral checks for the restricted dual argument in Section 4.

The SO(N) and E8 color computations use exact rationals. The Green-Bessel
identity is sampled at 40 digits. The proof for all impact parameters is in
solution.md. A separate check treats the two specified X_0 shifts only.
The basic corollary without X_0 requires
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


def main():
    out = {
        "SO_N": verify_so_n_theorems(),
        "E8": verify_e8_theorems(),
        "two_shift_check": verify_shifted_diagonal(),
        "green_bessel_identity": verify_green_bessel_identity(),
    }
    with open(HERE / "nogo_certificates.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Wrote nogo_certificates.json")
    print("  SO(32) lambda (l1=l5=0):", out["SO_N"]["lambda_SO32"], "cd =", out["SO_N"]["cd_SO32"])
    print("  SO(4,5,6) cd:", out["SO_N"]["cd_N_4_5_6_exact"])
    print("  E_8 lambda:", out["E8"]["lambda_E8"], "cd =", out["E8"]["cd_E8"])
    print("  Two-shift trace identity residual:", out["two_shift_check"]["trace_identity_residual"])
    print("  Green-Bessel max err (D=4..10):", out["green_bessel_identity"]["max_identity_err_D4_to_D10"])


if __name__ == "__main__":
    main()
