#!/usr/bin/env python3
"""Symbolic verification (SymPy) of analytical identities used in PC-003789."""
import json
import os
import sympy as sp

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def verify_1d_gw_metric():
    x = sp.Symbol("x", real=True)
    f = sp.Function("f")(x)
    W = sp.Function("W")(x)
    g = sp.diag(1, sp.exp(f), sp.exp(-f))
    ginv = g.inv()
    coords = [x, sp.Symbol("y", real=True), sp.Symbol("z", real=True)]
    det_g = sp.simplify(g.det())
    assert det_g == 1

    # Christoffel symbols Gamma^k_{ij}
    Gamma = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for k in range(3):
        for i in range(3):
            for j in range(3):
                s = 0
                for l in range(3):
                    s += sp.Rational(1, 2) * ginv[k, l] * (
                        sp.diff(g[l, i], coords[j])
                        + sp.diff(g[l, j], coords[i])
                        - sp.diff(g[i, j], coords[l])
                    )
                Gamma[k][i][j] = sp.simplify(s)

    # Ricci tensor and scalar
    Ric = sp.zeros(3, 3)
    for i in range(3):
        for j in range(3):
            s = 0
            for k in range(3):
                s += sp.diff(Gamma[k][i][j], coords[k]) - sp.diff(Gamma[k][i][k], coords[j])
                for l in range(3):
                    s += Gamma[k][k][l] * Gamma[l][i][j] - Gamma[k][j][l] * Gamma[l][i][k]
            Ric[i, j] = sp.simplify(s)
    R = sp.simplify(sum(ginv[i, j] * Ric[i, j] for i in range(3) for j in range(3)))
    R_expected = -sp.Rational(1, 2) * sp.diff(f, x) ** 2
    assert sp.simplify(R - R_expected) == 0

    # Conformal Killing operator (L W)^{ij} for W = (W(x), 0, 0)
    Wv = [W, sp.Integer(0), sp.Integer(0)]
    DW = [[sp.simplify(sp.diff(Wv[j], coords[i]) + sum(Gamma[j][i][k] * Wv[k] for k in range(3)))
           for j in range(3)] for i in range(3)]
    divW = sp.simplify(sum(DW[k][k] for k in range(3)))
    assert sp.simplify(divW - sp.diff(W, x)) == 0
    LW = [[sp.simplify(sum(ginv[i, m] * DW[m][j] + ginv[j, m] * DW[m][i] for m in range(3))
                       - sp.Rational(2, 3) * ginv[i, j] * divW)
           for j in range(3)] for i in range(3)]
    # Trace check
    tr_LW = sp.simplify(sum(g[i, j] * LW[i][j] for i in range(3) for j in range(3)))
    assert tr_LW == 0

    # Divergence D_j (LW)^{ij}
    divLW = []
    for i in range(3):
        s = 0
        for j in range(3):
            s += sp.diff(LW[i][j], coords[j])
            for k in range(3):
                s += Gamma[i][j][k] * LW[k][j] + Gamma[j][j][k] * LW[i][k]
        divLW.append(sp.simplify(s))
    assert sp.simplify(divLW[0] - (sp.Rational(4, 3) * sp.diff(W, x, 2) - sp.diff(f, x) ** 2 * W)) == 0
    assert divLW[1] == 0 and divLW[2] == 0

    # Also verify quadratic norm LW_{ij} LW^{ij}
    LW_sq = sp.simplify(sum(g[i, a] * g[j, b] * LW[i][j] * LW[a][b]
                            for i in range(3) for j in range(3) for a in range(3) for b in range(3)))
    LW_sq_expected = sp.Rational(8, 3) * sp.diff(W, x) ** 2 + 2 * sp.diff(f, x) ** 2 * W ** 2
    assert sp.simplify(LW_sq - LW_sq_expected) == 0

    # The fold adds a constant yz component in contravariant indices.
    c = sp.Symbol("c", real=True)
    tt = sp.Matrix([[0, 0, 0], [0, 0, c], [0, c, 0]])
    assert (g * tt).trace() == 0
    for i in range(3):
        divergence = sum(sp.diff(tt[i, j], coords[j]) for j in range(3))
        divergence += sum(Gamma[i][j][k]*tt[k, j] + Gamma[j][j][k]*tt[i, k]
                          for j in range(3) for k in range(3))
        assert sp.simplify(divergence) == 0
    total = tt + sp.Matrix(LW)
    A2 = sp.simplify((g * total * g * total).trace())
    assert sp.simplify(A2 - LW_sq_expected - 2*c**2) == 0

    # Non-flatness alone does not imply non-conformal flatness. Check
    # C_yyx = D_x Q_yy - D_y Q_yx, Q = Ric - R g/4, in this example.
    Q = Ric - R*g/4

    def DQ(k, i, j):
        return sp.diff(Q[i, j], coords[k]) - sum(
            Gamma[m][k][i]*Q[m, j] + Gamma[m][k][j]*Q[i, m] for m in range(3))

    cotton = sp.simplify(DQ(0, 1, 1) - DQ(1, 1, 0))
    expected_C = sp.exp(f)*(sp.diff(f, x)**3/4 - sp.diff(f, x, 3)/2)
    assert sp.simplify(cotton - expected_C) == 0
    C0 = cotton.subs(f, sp.Rational(2, 5)*sp.sin(x)).doit().subs(x, 0)
    assert C0 == sp.Rational(27, 125)

    return {
        "det_g": str(det_g),
        "R_bar": str(R),
        "div_LW_x": str(divLW[0]),
        "div_LW_y": str(divLW[1]),
        "div_LW_z": str(divLW[2]),
        "LW_sq": str(LW_sq),
        "fold_TT_trace_and_divergence_zero": True,
        "fold_total_A_sq": str(A2),
        "cotton_yyx": str(cotton),
        "fold_cotton_yyx_at_x0": str(C0),
        "passed": True,
    }


def verify_3d_tt_and_ift_symbol():
    x, y, z = sp.symbols("x y z", real=True)
    fx = sp.Function("fx")(x)
    fy = sp.Function("fy")(y)
    fz = sp.Function("fz")(z)
    A = sp.Matrix([[0, fz, fy], [fz, 0, fx], [fy, fx, 0]])
    assert A == A.T
    assert sp.simplify(A.trace()) == 0
    coords = [x, y, z]
    divA = [sp.simplify(sum(sp.diff(A[i, j], coords[j]) for j in range(3))) for i in range(3)]
    assert divA == [0, 0, 0]
    A_sq = sp.simplify(sum(A[i, j] ** 2 for i in range(3) for j in range(3)))
    assert sp.simplify(A_sq - 2 * (fx ** 2 + fy ** 2 + fz ** 2)) == 0

    # Fourier symbol M(q) of J_0(W) = Delta_L W - (2/3) grad (delta K)
    # where K = -sqrt((3/2) |A_0 + L W|^2), A_0 = s * [[0,1,1],[1,0,1],[1,1,0]]
    qx, qy, qz = sp.symbols("qx qy qz", real=True)
    wx, wy, wz = sp.symbols("wx wy wz", complex=True)
    s = sp.Symbol("s", real=True)  # s = +1 or -1
    q = [qx, qy, qz]
    w = [wx, wy, wz]
    q2 = qx ** 2 + qy ** 2 + qz ** 2
    I = sp.I
    # (L W)^{ij} for W = w * exp(i q.x)
    LW = [[I * (q[i] * w[j] + q[j] * w[i]) - sp.Rational(2, 3) * (1 if i == j else 0) * I * sum(q[k] * w[k] for k in range(3))
           for j in range(3)] for i in range(3)]
    A0 = [[0, s, s], [s, 0, s], [s, s, 0]]
    A0_dot_LW = sp.simplify(sum(A0[i][j] * LW[i][j] for i in range(3) for j in range(3)))
    # |A0|^2 = 6 => (3/2)|A0 + LW|^2 = 9 + 3 A0:LW + O(|W|^2)
    # sqrt(9 + 3 A0:LW) = 3 + (1/2) A0:LW + O(|W|^2)
    # K = -sqrt(...) => delta K = -(1/2) A0:LW
    dK = -sp.Rational(1, 2) * A0_dot_LW
    # J_0(W)_i = i q_j LW_{ij} - (2/3) i q_i dK
    J0 = [sp.expand(sum(I * q[j] * LW[i][j] for j in range(3)) - sp.Rational(2, 3) * I * q[i] * dK)
          for i in range(3)]
    M = sp.Matrix([[sp.simplify(sp.diff(J0[i], w[j])) for j in range(3)] for i in range(3)])
    detM_s_plus = sp.factor(M.subs(s, 1).det())
    detM_s_minus = sp.factor(M.subs(s, -1).det())
    expected_plus = -sp.Rational(4, 3) * q2 ** 2 * (qx ** 2 + qy ** 2 + qz ** 2 + qx * qy + qy * qz + qz * qx)
    expected_minus = -sp.Rational(4, 3) * q2 ** 2 * (qx ** 2 + qy ** 2 + qz ** 2 - qx * qy - qy * qz - qz * qx)
    assert sp.simplify(detM_s_plus - expected_plus) == 0
    assert sp.simplify(detM_s_minus - expected_minus) == 0
    # Lower bound proof identity for s = +1:
    # q^2 + qx qy + qy qz + qz qx = (1/2) q^2 + (1/2)(qx + qy + qz)^2 >= (1/2) q^2!
    lb_id = sp.expand((qx ** 2 + qy ** 2 + qz ** 2 + qx * qy + qy * qz + qz * qx)
                      - (sp.Rational(1, 2) * q2 + sp.Rational(1, 2) * (qx + qy + qz) ** 2))
    assert lb_id == 0
    # Therefore for s = +1: det M(q) = -(2/3) q^6 - (2/3) q^4 (qx+qy+qz)^2 <= -(2/3) q^6 < 0!
    # Whereas for s = -1: vanishes along qx = qy = qz!
    assert sp.simplify(detM_s_minus.subs({qy: qx, qz: qx})) == 0

    return {
        "A_TT_sq": str(A_sq),
        "det_M_s_plus": str(expected_plus),
        "det_M_s_minus": str(expected_minus),
        "s_plus_bound": "det M(q) = -(2/3) q^6 - (2/3) q^4 (qx+qy+qz)^2 <= -(2/3) q^6",
        "s_minus_null_ray": "qx = qy = qz",
        "passed": True,
    }


def verify_bcg_zero_mode():
    r, a = sp.symbols("r a", positive=True)
    u = sp.sqrt(a / (r ** 2 + a ** 2))
    # Verify flat radial Laplacian u'' + (2/r) u' + 3 u^5 = 0
    lap_u = sp.simplify(sp.diff(u, r, 2) + 2 / r * sp.diff(u, r))
    assert sp.simplify(lap_u + 3 * u ** 5) == 0

    # Linearized operator: -v'' - 15 u^4 v = 0, with v = -2 sqrt(a) r du/da.
    v = r * (a ** 2 - r ** 2) / (r ** 2 + a ** 2) ** sp.Rational(3, 2)
    ode = sp.simplify(sp.diff(v, r, 2) + 15 * u ** 4 * v)
    assert ode == 0
    v_prime_1 = sp.factor(sp.diff(v, r).subs(r, 1))
    expected_vp1 = a ** 2 * (a ** 2 - 5) / (1 + a ** 2) ** sp.Rational(5, 2)
    assert sp.simplify(v_prime_1 - expected_vp1) == 0
    # Verify f(a) = a^5 / (1 + a^2)^3 peaks at a = sqrt(5)
    f_a = a ** 5 / (1 + a ** 2) ** 3
    df_da = sp.factor(sp.diff(f_a, a))
    assert sp.simplify(df_da.subs(a, sp.sqrt(5))) == 0
    f_max = sp.simplify(f_a.subs(a, sp.sqrt(5)))
    return {
        "u_eq_verified": True,
        "v_ode_verified": True,
        "v_prime_at_1": str(v_prime_1),
        "f_max_at_sqrt5": str(f_max),
        "passed": True,
    }


def verify_hamiltonian_hessian_and_conformal_identities():
    psi, c1, c5, A2, lap = sp.symbols("psi c1 c5 A2 lap", real=True)
    # c1 = R_bar - 8*pi*|dphi|_bar^2, c5 = (2/3)*K^2 - 16*pi*rho0
    H = 8 * lap - psi * c1 - psi ** 5 * c5 + psi ** (-7) * A2
    e = sp.Rational(1, 2) * c1 * psi ** 2 + sp.Rational(1, 6) * c5 * psi ** 6 + sp.Rational(1, 6) * A2 * psi ** (-6)
    assert sp.simplify(sp.diff(e, psi) - (-H + 8 * lap)) == 0
    q_raw = sp.simplify(sp.diff(e, psi, 2))
    c5_sol = sp.solve(H, c5)[0]
    q_onshell = sp.simplify(q_raw.subs(c5, c5_sol))
    q_expected = 40 * lap / psi - 4 * c1 + 12 * A2 * psi ** (-8)
    assert sp.simplify(q_onshell - q_expected) == 0

    return {
        "dE_dpsi_matches_minus_H": True,
        "q_raw": str(q_raw),
        "q_onshell": str(q_onshell),
        "passed": True,
    }


def verify_flat_cmc_balance():
    """Check (1)/psi = RHS(6) - LHS(6) + 8 div(grad psi / psi) pointwise."""
    xyz = sp.symbols("x y z", real=True)
    p = sp.Function("psi", positive=True)(*xyz)
    phi = sp.Function("phi")(*xyz)
    Pi, V, K, A2 = sp.symbols("Pi V K_0 A2", real=True)
    rho0 = Pi**2 / 2 + V
    lap = sum(sp.diff(p, a, 2) for a in xyz)
    grad_p2 = sum(sp.diff(p, a)**2 for a in xyz)
    grad_phi2 = sum(sp.diff(phi, a)**2 for a in xyz)
    div = sum(sp.diff(sp.diff(p, a)/p, a) for a in xyz)
    # Use the original conformal equation with R_bar=0.
    H = (8*lap + 8*sp.pi*p*grad_phi2
         - p**5*(sp.Rational(2, 3)*K**2 - 16*sp.pi*rho0) + p**(-7)*A2)
    lhs = sp.Rational(2, 3)*K**2*p**4
    rhs = 16*sp.pi*p**4*rho0 + 8*sp.pi*grad_phi2 + A2/p**8 + 8*grad_p2/p**2
    ibp_error = sp.expand(lap/p - div - grad_p2/p**2)
    balance_error = sp.expand(H/p - (rhs - lhs) - 8*div)
    assert ibp_error == 0 and balance_error == 0
    return {
        "divergence_identity_error": str(ibp_error),
        "H_over_psi_minus_rhs_plus_lhs_minus_divergence": str(balance_error),
        "periodic_divergence_term": "8 div(grad psi / psi)",
        "passed": True,
    }


def main():
    results = {
        "gw_1d_metric": verify_1d_gw_metric(),
        "tt_and_ift_symbol_3d": verify_3d_tt_and_ift_symbol(),
        "bcg_zero_mode": verify_bcg_zero_mode(),
        "hamiltonian_hessian": verify_hamiltonian_hessian_and_conformal_identities(),
        "flat_cmc_balance": verify_flat_cmc_balance(),
    }
    out_path = os.path.join(OUT_DIR, "symbolic_checks.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
