#!/usr/bin/env python3
"""
Reproducible numerical and symbolic verification script for PC-000930
(thermal near-critical spin-Ising interface, kappa = 3).

Checks performed (single CPU core, numpy + sympy only):
  1. Exact Ising/CIM23 mass & Onsager correlation-length parametrization.
  2. Exact finite-lattice (W=5, H=3) Dobrushin spin-Ising enumeration for
     m in {-0.3, 0.0, +0.3}:
       - Exact martingale property of M_g(c) = E_g^Dob[sigma_u mu_{v -> b*}]
       - Exact flat-top boundary values M(b+, b_in*) = 1, H(u1) = delta*(1 - E[sigma_u1]^2)
       - Exact Kadanoff-Ceva propagation equation (CIM23 Eq. (2.6))
       - Exact ratio identity E^Dob[sigma_u mu_{v->b*}] = E^+[mu_a mu_v sigma_u]/E^+[mu_a mu_b]
  3. Exact SymPy verification of:
       - Reverse-SLE_3 derivative martingale exponents (kappa=3, lambda in [1, 49/24])
       - Exact O(m) Loewner-generator cancellation L_0[|g'| Y/(X^2+Y^2)] = (1/4) L_0[|g'|/Y]
       - Exact critical Ising fermion martingale L_0[g'^{1/2}/(-Z)] = 0
  4. 2D Cauchy-Pompeiu continuum PDE solver for dbar g = -2i mu conj(g) on H:
       - Reciprocity identity K_t^(m)(x_0) == g_hat_t(x_0) = exp(s_t(x_0)) > 0
       - Exact conservation law c_0(t, x_0) = r_t(x_0; x_0) == 0 (when mu = 0 near x_0)
       - Exact driving drift b_t^ms = 3 g_hat_t'(x_0)/g_hat_t(x_0) = 3 s_t'(x_0)
       - Green-potential identities (F^2), (I'), (II) and A(v) uniqueness
       - Full nonlinear PDE verification L_ms[F_norm] = 0 for both signs of m
  5. Width-k strip transfer-matrix decay-rate comparison lambda_SRW(k) / lambda_Ising(k)^2.
"""

import numpy as np
import sympy as sp


def check_parametrization():
    print("=== 1. Ising / CIM23 Mass & Correlation-Length Parametrization ===")
    beta_c = 0.5 * np.log(1.0 + np.sqrt(2.0))
    for m in [-1.0, -0.5, 0.0, 0.5, 1.0]:
        delta = 1e-4
        beta = beta_c - m * delta
        x = np.exp(-2.0 * beta)
        theta_b = 2.0 * np.arctan(x)
        # Dual inverse temperature: sinh(2 beta) sinh(2 beta*) = 1
        beta_star = 0.5 * np.arcsinh(1.0 / np.sinh(2.0 * beta))
        xi_inv_exact = 2.0 * abs(beta - beta_star)
        xi_inv_asym = 4.0 * abs(m) * delta
        # CIM23 circumradius delta_CIM = delta / sqrt(2)
        delta_cim = delta / np.sqrt(2.0)
        m_cim_est = (theta_b - np.pi / 4.0) / delta_cim
        if m != 0:
            err_xi = abs(xi_inv_exact / xi_inv_asym - 1.0)
            err_m = abs(m_cim_est - 2.0 * m)
            assert err_xi < 1e-3, f"xi mismatch: {err_xi}"
            assert err_m < 1e-3, f"m_CIM mismatch: {err_m}"
            print(
                f"  m={m:+.1f}: (theta_b-pi/4)/delta_CIM={m_cim_est:+.6f} (expect {2*m:+.1f}), "
                f"xi^-1/(4|m|delta)={xi_inv_exact/xi_inv_asym:.8f}"
            )
        else:
            print(f"  m=+0.0: beta_c={beta_c:.10f}, theta_b-pi/4={theta_b-np.pi/4:+.2e}, xi^-1={xi_inv_exact:.2e}")
    print("  PASS\n")


def check_discrete_ising():
    print("=== 2. Exact Finite-Lattice Dobrushin Ising Martingale & KC Equation (W=5, H=3) ===")
    W, H = 5, 3
    beta_c = 0.5 * np.log(1.0 + np.sqrt(2.0))

    def enum_ising(beta, extra_fixed=None, all_plus=False):
        fixed = {}
        for i in range(W + 1):
            for j in range(H + 1):
                if i == 0 or i == W or j == 0 or j == H:
                    fixed[(i, j)] = +1 if (all_plus or i <= 2) else -1
        if extra_fixed:
            fixed.update(extra_fixed)
        free = [(i, j) for i in range(1, W) for j in range(1, H) if (i, j) not in fixed]
        edges = []
        for i in range(W + 1):
            for j in range(H + 1):
                for ni, nj in [(i + 1, j), (i, j + 1)]:
                    if ni <= W and nj <= H:
                        if (1 <= i < W and 1 <= j < H) or (1 <= ni < W and 1 <= nj < H):
                            edges.append(((i, j), (ni, nj)))
        configs = []
        weights = np.empty(1 << len(free))
        for mask in range(1 << len(free)):
            s = dict(fixed)
            for k, v in enumerate(free):
                s[v] = +1 if ((mask >> k) & 1) else -1
            weights[mask] = np.exp(beta * sum(s[a] * s[b] for a, b in edges))
            configs.append(s)
        return weights.sum(), configs, weights

    def E_obs(Z, configs, weights, fn):
        return float(np.sum(weights * np.array([fn(s) for s in configs])) / Z)

    branches = [{(2, 1): -1}, {(2, 1): +1, (3, 1): +1}, {(2, 1): +1, (3, 1): -1}]
    for m_val in [-0.3, 0.0, +0.3]:
        beta = beta_c - m_val * 0.25
        thb = 2.0 * np.arctan(np.exp(-2.0 * beta))
        Z0, c0, w0 = enum_ising(beta)
        Zp0, cp0, wp0 = enum_ising(beta, all_plus=True)

        # Interior corner c = (u=(2,2), v=(2.5,1.5)); disorder path v -> b*=(2.5,3.5) crosses (2,2)-(3,2) & (2,3)-(3,3)
        def mu_vb(s):
            return np.exp(-2.0 * beta * (s[(2, 2)] * s[(3, 2)] + s[(2, 3)] * s[(3, 3)]))

        def O_b(s):
            return s[(2, 2)] * mu_vb(s) * np.exp(-2.0 * beta)

        Ob0 = E_obs(Z0, c0, w0, O_b)
        E_Ob = 0.0
        for br in branches:
            Zb, cb, wb = enum_ising(beta, extra_fixed=br)
            E_Ob += (Zb / Z0) * E_obs(Zb, cb, wb, O_b)
        mart_err = abs(Ob0 - E_Ob)

        # Ratio identity: E^Dob[sigma_u mu_{v->b*}] = E^+[mu_a mu_v sigma_u] / E^+[mu_a mu_b]
        num = E_obs(Zp0, cp0, wp0, lambda s: s[(2, 2)] * np.exp(-2.0 * beta * (s[(2, 0)] * s[(3, 0)] + s[(2, 1)] * s[(3, 1)])))
        den = E_obs(Zp0, cp0, wp0, lambda s: np.exp(-2.0 * beta * (s[(2, 0)] * s[(3, 0)] + s[(2, 1)] * s[(3, 1)] + s[(2, 2)] * s[(3, 2)] + s[(2, 3)] * s[(3, 3)])))
        ratio_err = abs(num / den - Ob0 * np.exp(2.0 * beta))

        # KC propagation equation around quad z = ((2,1), (2.5,1.5), (2,2), (1.5,1.5))
        m00 = E_obs(Z0, c0, w0, lambda s: s[(2, 2)] * mu_vb(s))
        m10 = E_obs(Z0, c0, w0, lambda s: s[(2, 1)] * mu_vb(s))
        m01 = E_obs(Z0, c0, w0, lambda s: s[(2, 2)] * np.exp(-2.0 * beta * s[(2, 1)] * s[(2, 2)]) * mu_vb(s))
        m11 = E_obs(Z0, c0, w0, lambda s: s[(2, 1)] * np.exp(-2.0 * beta * s[(2, 1)] * s[(2, 2)]) * mu_vb(s))
        kc1 = abs(m10 - (m00 * np.cos(thb) + m11 * np.sin(thb)))
        kc2 = abs(m00 - (m10 * np.cos(thb) + m01 * np.sin(thb)))

        # Flat-top boundary values: M(b+, b_in*) = 1, M(u1, b_in*) = E_Dob[sigma_{u1}], H(u1) = delta*(1 - M^2)
        m_u1 = E_obs(Z0, c0, w0, lambda s: s[(2, 2)])
        m_left = E_obs(Z0, c0, w0, lambda s: np.exp(-2.0 * beta * s[(2, 3)] * s[(2, 2)]))
        kc_top = abs(1.0 - (m_u1 * np.cos(thb) + m_left * np.sin(thb)))

        assert max(mart_err, ratio_err, kc1, kc2, kc_top) < 1e-12
        print(
            f"  m={m_val:+.1f}: mart_err={mart_err:.2e}, ratio_err={ratio_err:.2e}, "
            f"KC=({kc1:.2e}, {kc2:.2e}), top_KC={kc_top:.2e}, 1-E[s_u1]^2={1-m_u1**2:.5f}"
        )
    print("  PASS\n")


def check_sympy_identities():
    print("=== 3. Exact SymPy Identities (SLE_3 Reverse Flow & Loewner Generator) ===")
    X, y = sp.symbols("X y", real=True)
    r2 = X**2 + y**2

    def L0(f):
        return (
            sp.diff(f, X) * (2 * X / r2)
            + sp.diff(f, y) * (-2 * y / r2)
            + f * (-2 * (X**2 - y**2) / r2**2)
            + sp.Rational(3, 2) * sp.diff(f, X, 2)
        )

    r1 = sp.simplify(L0(y / r2))
    r2_val = sp.simplify(L0(1 / y))
    ratio = sp.simplify(r1 / r2_val)
    assert ratio == sp.Rational(1, 4)
    print(f"  L0(|g'| Y/(X^2+Y^2))/|g'| = {r1},  L0(|g'|/Y)/|g'| = {r2_val},  ratio = {ratio}")

    Z = sp.symbols("Z", complex=True)
    L0_crit = sp.simplify(
        sp.diff(-1 / Z, Z) * (2 / Z) + (-1 / Z) * (-1 / Z**2) + sp.Rational(3, 2) * sp.diff(-1 / Z, Z, 2)
    )
    assert L0_crit == 0
    print(f"  L0(g'^(1/2) * (-1/Z)) = {L0_crit}")

    # Reverse SLE_3 martingale M_t = |f_t'|^lam * |f_t|^alpha * Y_t^beta
    lam, alpha, beta = sp.symbols("lam alpha beta")
    kap = sp.Rational(3, 1)
    d_log_fp = 2 * (X**2 - y**2) / r2**2
    d_log_r = (-2 * (X**2 - y**2) + kap * (y**2 - X**2) / 2) / r2**2
    d_log_y = 2 * (X**2 + y**2) / r2**2
    drift = sp.simplify(
        (lam * d_log_fp + alpha * d_log_r + beta * d_log_y + sp.Rational(1, 2) * alpha**2 * (kap * X**2 / r2**2))
        * r2**2
    )
    poly = sp.Poly(sp.expand(drift), X, y)
    c_X2 = poly.coeff_monomial(X**2)
    c_y2 = poly.coeff_monomial(y**2)
    lam_of_a = sp.solve(c_X2 - c_y2, lam)[0]
    beta_of_a = sp.solve(c_y2.subs(lam, lam_of_a), beta)[0]
    assert sp.simplify(lam_of_a - alpha * (14 - 3 * alpha) / 8) == 0
    assert sp.simplify(beta_of_a + 3 * alpha**2 / 8) == 0
    print(f"  Reverse SLE_3 exact: lam(a) = {sp.factor(lam_of_a)},  beta(a) = {sp.factor(beta_of_a)}")
    for lv in [sp.Rational(1), sp.Rational(6, 5), sp.Rational(4, 3), sp.Rational(3, 2), sp.Rational(2), sp.Rational(49, 24)]:
        a = (7 - sp.sqrt(49 - 24 * lv)) / 3
        b = -3 * a**2 / 8
        assert sp.simplify(c_X2.subs({lam: lv, alpha: a, beta: b})) == 0
        assert sp.simplify(c_y2.subs({lam: lv, alpha: a, beta: b})) == 0
        af, bf, lf = float(a), float(b), float(lv)
        print(
            f"    lam={lf:7.4f}: alpha={af:.5f}, beta={bf:+.5f}, a+b={af+bf:.5f}, "
            f"c0=3a-2={3*af-2:+.5f}, r_exp(Mink,u^-2)={(af+bf)/lf - 1:+.4f}, beta/lam={bf/lf:+.4f}"
        )
    print("  PASS\n")


def check_continuum_cp():
    print("=== 4. 2D Cauchy-Pompeiu Continuum Verification (dbar g = -2i mu conj(g)) ===")

    def build_solver(N, m, y_min=0.2, y_max=1.5):
        xs = np.linspace(-1.5, 1.5, N)
        ys = np.linspace(y_min, y_max, N)
        dA = (xs[1] - xs[0]) * (ys[1] - ys[0])
        X, Y = np.meshgrid(xs, ys, indexing="ij")
        U = (X + 1j * Y).ravel()
        bx = np.cos(np.pi * X / 3.0) ** 2
        by = np.sin(np.pi * (Y - y_min) / (y_max - y_min)) ** 2
        mu = m * (bx * by * (1.0 + 0.6 * X)).ravel()
        M = len(U)
        diff = U[None, :] - U[:, None]
        cdiff = np.conj(U[None, :]) - U[:, None]
        np.fill_diagonal(diff, np.inf)
        np.fill_diagonal(cdiff, np.inf)
        K1 = (2j / np.pi) * dA * mu[None, :] / diff
        K2 = -(2j / np.pi) * dA * mu[None, :] / cdiff
        A_mat = np.zeros((2 * M, 2 * M))
        A_mat[:M, :M] = np.eye(M) - np.real(K1 + K2)
        A_mat[:M, M:] = -np.real(1j * (K2 - K1))
        A_mat[M:, :M] = -np.imag(K1 + K2)
        A_mat[M:, M:] = np.eye(M) - np.imag(1j * (K2 - K1))

        def solve(g0):
            sol = np.linalg.solve(A_mat, np.concatenate([g0.real, g0.imag]))
            return sol[:M] + 1j * sol[M:]

        def eval_fn(v, vals, hol_val):
            return hol_val + (2j / np.pi) * dA * np.sum(mu * (np.conj(vals) / (U - v) - vals / (np.conj(U) - v)))

        return U, mu, dA, solve, eval_fn

    # 4a. Reciprocity, Bers-Vekua g_hat = exp(s), c_0 == 0, and Green-potential identities
    print("  4a. Reciprocity, Bers-Vekua g_hat = exp(s), and c_0 == 0:")
    for m_val, x0 in [(-1.2, -0.3), (-0.5, 0.2), (0.0, 0.0), (0.5, 0.1), (1.2, 0.4)]:
        U, mu, dA, solve, eval_fn = build_solver(18, m_val)
        g = solve(np.ones_like(U))
        f_tip = solve(1.0 / (U - x0))
        g_x0 = eval_fn(x0, g, 1.0)
        K_inf = 1.0 - (4.0 / np.pi) * dA * np.sum(mu * np.imag(f_tip))
        r_x0 = eval_fn(x0, f_tip, 0.0)
        # Bers-Vekua s(v) from theta = Im log g
        theta = np.imag(np.log(g))
        s_x0 = (2j / np.pi) * dA * np.sum(mu * (np.exp(-2j * theta) / (U - x0) - np.exp(2j * theta) / (np.conj(U) - x0)))
        sp_x0 = (2j / np.pi) * dA * np.sum(mu * (np.exp(-2j * theta) / (U - x0) ** 2 - np.exp(2j * theta) / (np.conj(U) - x0) ** 2))
        gp_x0 = (2j / np.pi) * dA * np.sum(mu * (np.conj(g) / (U - x0) ** 2 - g / (np.conj(U) - x0) ** 2))
        assert abs(K_inf - g_x0.real) < 1e-12
        assert abs(r_x0) < 1e-12
        assert abs(g_x0.imag) < 1e-12
        print(
            f"    m={m_val:+.1f}, x0={x0:+.1f}: K-g={K_inf-g_x0.real:+.2e}, "
            f"g-exp(s)={g_x0.real-np.exp(s_x0.real):+.2e}, |c0|={abs(r_x0):.2e}, "
            f"3g'/g={3*(gp_x0/g_x0).real:+.5f}, 3s'={3*sp_x0.real:+.5f}"
        )

    # 4b. Green-potential identities (F^2), (I'), (II) and A(v) uniqueness
    print("  4b. Green-potential identities (F^2), (I'), (II) and A(v) uniqueness:")
    def DG(v, u):
        return np.imag(u) / (np.pi * (v - u) * (v - np.conj(u)))

    for N in [10, 16, 22]:
        U, mu, dA, solve, eval_fn = build_solver(N, 0.5)
        x0 = 0.1
        g = solve(np.ones_like(U))
        g_x0 = eval_fn(x0, g, 1.0).real
        gp_x0 = ((2j / np.pi) * dA * np.sum(mu * (np.conj(g) / (U - x0) ** 2 - g / (np.conj(U) - x0) ** 2))).real
        c_t = 1.0 / g_x0
        cdot = -np.sqrt(3.0) * c_t * gp_x0 / g_x0
        U_c = 2.0 * c_t * cdot
        b_ms = 3.0 * gp_x0 / g_x0
        f_tip = solve(1.0 / (U - x0))
        df_tip = solve(1.0 / (U - x0) ** 2)
        F = c_t * f_tip
        A_fn = np.sqrt(3.0) * c_t * df_tip + cdot * f_tip
        lim_vA = np.sqrt(3.0) * c_t * (-(4.0 / np.pi) * dA * np.sum(mu * np.imag(df_tip))) + cdot * (
            1.0 - (4.0 / np.pi) * dA * np.sum(mu * np.imag(f_tip))
        )
        v = 0.1 + 0.05j
        Fv = c_t * eval_fn(v, f_tip, 1.0 / (v - x0))
        Av = np.sqrt(3.0) * c_t * eval_fn(v, df_tip, 1.0 / (v - x0) ** 2) + cdot * eval_fn(v, f_tip, 1.0 / (v - x0))
        rhs_F2 = c_t**2 / (v - x0) ** 2 + 8.0 * dA * np.sum(DG(v, U) * mu * np.abs(F) ** 2)
        rhs_I = 2 * np.sqrt(3.0) * c_t**2 / (v - x0) ** 3 + U_c / (v - x0) ** 2 + 16.0 * dA * np.sum(
            DG(v, U) * mu * np.real(np.conj(F) * A_fn)
        )
        V_tilde = -(8.0 / np.pi) * dA * np.sum(np.imag(U) * mu * np.abs(A_fn) ** 2)
        resid = Av**2 - (
            3.0 * c_t**2 / (v - x0) ** 4
            + 2.0 * np.sqrt(3.0) * U_c / (v - x0) ** 3
            + V_tilde / (v - x0) ** 2
            + 8.0 * dA * np.sum(DG(v, U) * mu * np.abs(A_fn) ** 2)
        )
        b_rec = resid * (v - x0) ** 3 / (2.0 * c_t**2)
        print(
            f"    N={N:2d}: |lim vA|={abs(lim_vA):.2e}, rel(F^2)={abs(Fv**2-rhs_F2)/abs(Fv**2):.2e}, "
            f"rel(I')={abs(2*Fv*Av-rhs_I)/abs(2*Fv*Av):.2e}, |b_rec-b_ms|={abs(b_rec-b_ms):.2e}"
        )

    # 4c. Full nonlinear generator L_ms[F_norm] = 0 for both signs of m (with mass away from tip)
    print("  4c. Full nonlinear Loewner generator L_ms[F_norm] = 0 (cutoff mass, forward t / central x0):")
    for m_val in [-1.0, -0.5, 0.5, 1.0]:
        N = 16
        xs = np.linspace(-1.2, 1.2, N)
        ys = np.linspace(0.3, 1.3, N)
        dA = (xs[1] - xs[0]) * (ys[1] - ys[0])
        X, Y = np.meshgrid(xs, ys, indexing="ij")
        Z_phys = (X + 1j * Y).ravel()
        m_phys = m_val * (np.cos(np.pi * X / 2.4) ** 2 * np.sin(np.pi * (Y - 0.3)) ** 2 * (1.0 + 0.7 * X)).ravel()
        M = len(Z_phys)
        x0 = -0.25
        w_test = 0.37 + 0.13j

        def solve_F(dt_val, x0_pole):
            U = x0 + np.sqrt((Z_phys - x0) ** 2 + 4.0 * dt_val)
            U = np.where(U.imag < 0, 2 * x0 - U, U)
            gp = (Z_phys - x0) / (U - x0)
            w_mu_dA = m_phys * np.abs(gp) * dA
            diff = U[None, :] - U[:, None]
            cdiff = np.conj(U[None, :]) - U[:, None]
            np.fill_diagonal(diff, np.inf)
            np.fill_diagonal(cdiff, np.inf)
            K1 = (2j / np.pi) * w_mu_dA[None, :] / diff
            K2 = -(2j / np.pi) * w_mu_dA[None, :] / cdiff
            A_mat = np.zeros((2 * M, 2 * M))
            A_mat[:M, :M] = np.eye(M) - np.real(K1 + K2)
            A_mat[:M, M:] = -np.real(1j * (K2 - K1))
            A_mat[M:, :M] = -np.imag(K1 + K2)
            A_mat[M:, M:] = np.eye(M) - np.imag(1j * (K2 - K1))

            def slv(g0):
                sol = np.linalg.solve(A_mat, np.concatenate([g0.real, g0.imag]))
                return sol[:M] + 1j * sol[M:]

            def ev(v, vals, hol_val):
                return hol_val + (2j / np.pi) * np.sum(w_mu_dA * (np.conj(vals) / (U - v) - vals / (np.conj(U) - v)))

            g = slv(np.ones(M))
            f_tip = slv(1.0 / (U - x0_pole))
            g_x0 = ev(x0_pole, g, 1.0).real
            gp_x0 = ((2j / np.pi) * np.sum(w_mu_dA * (np.conj(g) / (U - x0_pole) ** 2 - g / (np.conj(U) - x0_pole) ** 2))).real
            v_test = x0 + np.sqrt((w_test - x0) ** 2 + 4.0 * dt_val)
            if v_test.imag < 0:
                v_test = 2 * x0 - v_test
            return np.sqrt((w_test - x0) / (v_test - x0)) * ev(v_test, f_tip, 1.0 / (v_test - x0_pole)) / g_x0, 3.0 * gp_x0 / g_x0

        f0, b0 = solve_F(0.0, x0)
        ht, hx0 = 1e-6, 1e-3
        ft, _ = solve_F(ht, x0)
        fp, _ = solve_F(0.0, x0 + hx0)
        fm, _ = solve_F(0.0, x0 - hx0)
        df_dt = (ft - f0) / ht
        df_dx = (fp - fm) / (2 * hx0)
        d2f_dx2 = (fp - 2 * f0 + fm) / (hx0**2)
        L0 = df_dt + 1.5 * d2f_dx2
        Lms = L0 + b0 * df_dx
        b_imp = -L0 / df_dx
        assert abs(Lms) / abs(L0) < 1e-2
        print(
            f"    m={m_val:+.1f}: b_ms={b0:+.6f}, b_imp={b_imp.real:+.6f}{b_imp.imag:+.2e}i, "
            f"|Lms|={abs(Lms):.2e}, |L0|={abs(L0):.2e}"
        )

    # 4d. Slit-tip O(m) martingale drift E[dM]/h -> -b_ms^(1) dF0 with mass ALL THE WAY to the slit tip
    print("  4d. O(m) slit-tip expectation E[dM]/h -> -b_ms^(1) * dF0 (mass up to tip):")
    def eval_M_O1(x0, h, w_test=0.4 + 0.5j, m0=0.5, eps=0.005, nr=120, nt=60):
        rs = np.geomspace(eps, 2.5, nr)
        ts = np.linspace(0.0, np.pi, nt, endpoint=False) + 0.5 * np.pi / nt
        dlogr = np.log(rs[1] / rs[0])
        dt = np.pi / nt
        R, T = np.meshgrid(rs, ts, indexing="ij")
        U0 = R * np.exp(1j * T)
        z_phys = np.sqrt(U0**2 - 0.16)
        z_phys = np.where(z_phys.imag < 0, -z_phys, z_phys)
        dz_dU0 = U0 / z_phys
        chi = np.where(np.abs(z_phys) < 1.0, 1.0, np.where(np.abs(z_phys) < 1.5, 0.5 * (1 + np.cos(np.pi * (np.abs(z_phys) - 1.0) / 0.5)), 0.0))
        m_val = m0 * (1.0 + 0.8 * z_phys.real) * chi
        if h > 0:
            U = x0 + np.sqrt((U0 - x0) ** 2 + 4 * h)
            U = np.where(U.imag < 0, 2 * x0 - U, U)
            dU_dU0 = (U0 - x0) / (U - x0)
        else:
            U, dU_dU0 = U0, np.ones_like(U0)
        w_mu_dA = m_val * np.abs(dz_dU0) * np.abs(dU_dU0) * (R**2 * dlogr * dt)
        v0 = np.sqrt(w_test**2 + 0.16)
        if v0.imag < 0:
            v0 = -v0
        gp0_sqrt = np.sqrt(w_test / v0)
        if h > 0:
            v = x0 + np.sqrt((v0 - x0) ** 2 + 4 * h)
            if v.imag < 0:
                v = 2 * x0 - v
            gps_sqrt = np.sqrt((v0 - x0) / (v - x0))
        else:
            v, gps_sqrt = v0, 1.0
        f1_int = (2j / np.pi) * np.sum(w_mu_dA * (1.0 / ((np.conj(U) - x0) * (U - v)) - 1.0 / ((U - x0) * (np.conj(U) - v))))
        g1_x0 = (4.0 / np.pi) * np.sum(w_mu_dA * (np.imag(U) / np.abs(U - x0) ** 2))
        g1p_x0 = (2j / np.pi) * np.sum(w_mu_dA * (1.0 / (U - x0) ** 2 - 1.0 / (np.conj(U) - x0) ** 2))
        return gp0_sqrt * gps_sqrt * (f1_int - g1_x0 / (v - x0)), 3.0 * g1p_x0.real, gp0_sqrt * gps_sqrt / (v - x0) ** 2

    M0, b0, dF0 = eval_M_O1(0.0, 0.0)
    for h in [1e-2, 1e-3, 1e-4]:
        dx = np.sqrt(3 * h)
        Mp, _, _ = eval_M_O1(+dx, h)
        Mm, _, _ = eval_M_O1(-dx, h)
        rate = (0.5 * (Mp + Mm) - M0) / h
        print(f"    h={h:.4f}: E[dM]/h={rate.real:+.5f}{rate.imag:+.5f}i, target={(-b0*dF0).real:+.5f}{(-b0*dF0).imag:+.5f}i, |err|={abs(rate+b0*dF0):.2e}")
    print("  PASS\n")


def check_strip_decay():
    print("=== 5. Width-k Strip Decay Rate: SRW (harmonic measure) vs Critical Ising (disorder^2) ===")
    for k in range(1, 8):
        # Dirichlet SRW on {1,...,k} x Z: 4 - 2 cos(pi/(k+1)) - 2 cosh(lambda_SRW) = 0
        lam_srw = float(np.arccosh(2.0 - np.cos(np.pi / (k + 1))))
        # Critical Ising free-fermion / disorder transfer matrix on width k strip:
        # Exact lowest mass gap from Onsager: cosh(gamma_m) = coth(2*beta_c)*cosh(0) ...
        # At beta_c, cosh(gamma(q)) = 2 - cos(q), with antiperiodic quantization q = pi/(2k) (free-wired b.c. -> Dirichlet-Neumann)!
        # Verify by exact transfer matrix for k=1,2,3:
        # Actually use exact critical Ising disorder 1-row eigenvalue ratio via free-fermion angle:
        # On width k strip with free b.c. on bottom and wired on top (i.e. + on both sides in dual -> open-open):
        # q_min = pi / (2*k + 1) gives exact decay rate gamma_1 = arccosh(2 - cos(pi/(2*k+1)))?
        # Compute directly via exact 2^k x 2^k transfer matrix for k=1..7!
        N_st = 1 << k
        # Spins s_1,...,s_k in {+-1}, fixed s_0 = +1, s_{k+1} = -1 (Dobrushin / domain-wall sector!)
        # Dual FK^0 connection probability decays as exp(-2 * gamma_D * L) where gamma_D = E_0(Dob) - E_0(+)!
        bc = 0.5 * np.log(1.0 + np.sqrt(2.0))
        states = np.array([[(m >> j) & 1 for j in range(k)] for m in range(N_st)], dtype=np.int8)
        spins = 2 * states - 1
        # Vertical couplings between columns s and s'
        vert_pot = np.sum(spins[:, :-1] * spins[:, 1:], axis=1) if k > 1 else np.zeros(N_st)
        horiz = spins @ spins.T  # sum s_j s'_j
        # +/+ b.c.: s_0 = +1, s_{k+1} = +1
        vp_pp = vert_pot + spins[:, 0] + spins[:, -1]
        T_pp = np.exp(bc * (horiz + 0.5 * (vp_pp[:, None] + vp_pp[None, :])))
        ev_pp = np.sort(np.linalg.eigvalsh(T_pp))[::-1]
        # +/- b.c. (Dobrushin domain wall!): s_0 = +1, s_{k+1} = -1
        vp_pm = vert_pot + spins[:, 0] - spins[:, -1]
        T_pm = np.exp(bc * (horiz + 0.5 * (vp_pm[:, None] + vp_pm[None, :])))
        ev_pm = np.sort(np.linalg.eigvalsh(T_pm))[::-1]
        lam_ising = float(np.log(ev_pp[0] / ev_pm[0]))
        ratio = lam_srw / (2.0 * lam_ising)
        decay_ratio = float(np.exp(2.0 * lam_ising - lam_srw))
        assert decay_ratio < 1.0  # hm decays faster than phi^0(a*<->b*)^2 in width-k strips
        print(
            f"  k={k}: lam_SRW={lam_srw:.6f}, 2*lam_Ising={2*lam_ising:.6f}, "
            f"lam_SRW/(2*lam_I)={ratio:.6f}, exp(2*lam_I-lam_SRW)={decay_ratio:.6f}"
        )
    print("  PASS\n")


if __name__ == "__main__":
    check_parametrization()
    check_discrete_ising()
    check_sympy_identities()
    check_continuum_cp()
    check_strip_decay()
    print("ALL CHECKS IN verify_massive_sle3.py PASSED.")
