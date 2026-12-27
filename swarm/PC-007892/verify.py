#!/usr/bin/env python3
"""
Independent zero-import verification suite for PC-007892.
Checks all analytical limits, exact ODE residuals, 2nd-order Crank-Nicolson
O(N_E^{-2}) convergence in xi = ln(W), gain-partition scaling, firehose/budget
thresholds, single-kappa identities, and data/results.json conservation & claims
without importing fp_model.py.
"""
from __future__ import annotations

import json
import os
import sys
import numpy as np
from scipy import integrate, linalg, sparse, special
from scipy.sparse.linalg import spsolve

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_PATH = os.path.join(HERE, "data", "results.json")
BENCH_PATH = os.path.join(HERE, "data", "digitized_benchmarks.json")


def check_pure_fermi_exact_and_ode():
    """Verify exact pure-Fermi F(W) recovering Arnold+21 Eq. (3) via quad & ODE residual."""
    T = 0.09583
    for lam in (0.15, 0.25, 0.40, 1.0 / 2.2):
        p = 1.0 + 1.0 / lam
        a = p + 0.5

        def F_exact(w):
            x = w / T
            P = special.gammainc(a, x)
            if P > 1e-280:
                lf = np.log(2.0 / np.sqrt(np.pi)) - np.log(lam * T) + special.gammaln(a) - p * np.log(x) + np.log(P)
            else:
                s = sum(x**k / np.prod([a + j for j in range(1, k + 1)]) for k in range(1, 20))
                lf = np.log(2.0 / np.sqrt(np.pi)) - np.log(lam * T) + 0.5 * np.log(x) - x - np.log(a) + np.log(1.0 + s)
            return float(np.exp(lf))

        norm, _ = integrate.quad(F_exact, 0.0, np.inf, limit=200, epsrel=1e-11)
        mean_w, _ = integrate.quad(lambda w: w * F_exact(w), 0.0, np.inf, limit=200, epsrel=1e-10)
        assert abs(norm - 1.0) < 1e-10, f"Norm err at lam={lam}: {norm}"
        w_ex = 1.5 * T / (1.0 - lam)
        assert abs(mean_w - w_ex) / w_ex < 1e-9, f"Mean err at lam={lam}: {mean_w} vs {w_ex}"

        # Direct ODE residual: d/dW(lam * W * F) + F - F_M(W) == 0
        for w in (0.05, 0.2, 1.0, 5.0):
            h = 1e-6 * w
            deriv = (lam * (w + h) * F_exact(w + h) - lam * (w - h) * F_exact(w - h)) / (2.0 * h)
            fm = (2.0 / np.sqrt(np.pi)) * np.sqrt(w / T) * np.exp(-w / T) / T
            res = abs(deriv + F_exact(w) - fm)
            assert res < 1e-8 * max(1.0, fm), f"ODE residual too large at lam={lam}, w={w}: {res}"

        # Asymptotic tail slope recovers Arnold+21 Eq. (3): p = 1 + 1/lam
        w1, w2 = 500.0 * T, 2000.0 * T
        p_asym = -np.log(F_exact(w2) / F_exact(w1)) / np.log(w2 / w1)
        assert abs(p_asym - p) < 1e-6, f"Asymptotic slope mismatch: {p_asym} vs {p}"


def check_second_order_crank_nicolson():
    """Independent 2nd-order Crank-Nicolson solver in xi = ln(W) confirming O(N_E^{-2}) convergence."""
    lam = 1.0 / (2.2 * (1.0 + 2.0 * 0.10**2))
    T = 0.0625
    p = 1.0 + 1.0 / lam
    a = p + 0.5
    l1_errs = []
    for ne in (200, 400, 800, 1600):
        edges = np.geomspace(1e-5, 800.0, ne + 1)
        dW = np.diff(edges)
        W = np.sqrt(edges[:-1] * edges[1:])
        xi = np.log(W)
        dxi = xi[1] - xi[0]
        x = W / T
        fm = (2.0 / np.sqrt(np.pi)) * np.sqrt(x) * np.exp(-np.minimum(x, 700.0)) / T
        G_inj = W * fm
        # Exact F_ex on grid
        P = special.gammainc(a, x)
        F_ex = np.zeros_like(W)
        good = P > 1e-280
        lp = np.log(2.0 / np.sqrt(np.pi)) - np.log(lam * T)
        F_ex[good] = np.exp(lp + special.gammaln(a) - p * np.log(x[good]) + np.log(P[good]))
        if np.any(~good):
            xs = x[~good]
            s = np.ones_like(xs)
            term = np.ones_like(xs)
            for k in range(1, 25):
                term = term * xs / (a + k)
                s += term
            F_ex[~good] = np.exp(lp + 0.5 * np.log(xs) - xs - np.log(a) + np.log(s))

        G = np.empty(ne)
        G[0] = W[0] * F_ex[0]
        c = 0.5 * dxi / lam
        for i in range(ne - 1):
            G[i + 1] = ((1.0 - c) * G[i] + c * (G_inj[i] + G_inj[i + 1])) / (1.0 + c)
        F_cn = G / W
        l1_errs.append(float(np.sum(np.abs(F_cn - F_ex) * dW)))

    # Verify strict 4x error reduction per doubling (O(N_E^{-2}))
    for i in range(len(l1_errs) - 1):
        ratio = l1_errs[i] / l1_errs[i + 1]
        assert 3.95 < ratio < 4.05, f"Expected O(N_E^-2) 4x ratio, got {ratio}"
    assert l1_errs[-1] < 1e-5, f"CN L1 at N=1600 too large: {l1_errs[-1]}"
    return l1_errs


def check_fermi_epar_and_pure_epar_ode():
    """Verify combined Fermi + E_par and pure-E_par strong-Bg Green's functions via direct ODE residuals."""
    T = 0.0625
    nodes, weights = np.polynomial.legendre.leggauss(128)
    u = 0.5 * (nodes + 1.0)
    wu = 0.5 * weights

    def F_fe(w, lam, wpar):
        w_top = min(w, 30.0 * T)
        wp = w_top * u * u
        jac = 2.0 * w_top * u
        fm = (2.0 / np.sqrt(np.pi)) * np.sqrt(wp / T) * np.exp(-wp / T) / T
        if lam > 0.0:
            ws = wpar / lam
            kern = np.exp(np.clip((1.0 / lam) * (np.log(wp + ws) - np.log(w + ws)), -700.0, 0.0))
            return float(np.sum(wu * jac * kern * fm) / (lam * (w + ws)))
        kern = np.exp(-np.minimum((w - wp) / wpar, 700.0))
        return float(np.sum(wu * jac * kern * fm) / wpar)

    for lam, wpar in ((0.35, 0.05), (0.0, 0.10)):
        mean_w, _ = integrate.quad(lambda w: w * F_fe(w, lam, wpar), 0.0, np.inf, limit=200, epsrel=1e-10)
        w_ex = (1.5 * T + wpar) / (1.0 - lam)
        assert abs(mean_w - w_ex) / w_ex < 1e-9, f"F+Epar mean mismatch: {mean_w} vs {w_ex}"
        for w in (0.08, 0.3, 1.2):
            h = 1e-6 * w
            flux_p = (lam * (w + h) + wpar) * F_fe(w + h, lam, wpar)
            flux_m = (lam * (w - h) + wpar) * F_fe(w - h, lam, wpar)
            fm = (2.0 / np.sqrt(np.pi)) * np.sqrt(w / T) * np.exp(-w / T) / T
            res = abs((flux_p - flux_m) / (2.0 * h) + F_fe(w, lam, wpar) - fm)
            assert res < 1e-7 * max(1.0, fm), f"F+Epar ODE residual too large: {res}"


def check_2d_zero_scatter_and_closed_box_and_coulomb():
    """Verify exact 2D nu_sc=0 Fermi index & mean energy, homogeneous closed-box theorem, and Coulomb zero-flux."""
    T = 0.0625
    lam = 0.20
    alpha = 1.0 / (3.0 * lam)
    mu_n, mu_w = np.polynomial.legendre.leggauss(96)
    mu0 = 0.5 * (mu_n + 1.0); wmu = 0.5 * mu_w
    t_n, t_w = np.polynomial.legendre.leggauss(96)
    u = 0.5 * (t_n + 1.0); wu = 0.5 * t_w

    def F_aniso(w):
        w_top = min(w, 30.0 * T)
        w0 = w_top * u * u
        jac = 2.0 * w_top * u * wu
        fm = (2.0 / np.sqrt(np.pi)) * np.sqrt(w0 / T) * np.exp(-w0 / T) / T
        denom = w - w0[:, None] * (1.0 - mu0[None, :] ** 2)
        num = w0[:, None] * (mu0[None, :] ** 2)
        kern = np.exp(np.clip(alpha * (np.log(np.maximum(num, 1e-300)) - np.log(np.maximum(denom, 1e-300))), -700.0, 0.0)) / np.maximum(denom, 1e-300)
        return float(np.sum((jac * fm)[:, None] * kern * wmu[None, :]) * alpha)

    p_aniso = -np.log(F_aniso(2000.0 * T) / F_aniso(500.0 * T)) / np.log(4.0)
    assert abs(p_aniso - (1.0 + alpha)) < 5e-3, f"2D aniso slope mismatch: {p_aniso} vs {1+alpha}"
    w_mean_ex = 1.5 * T * (2.0 / 3.0 + (1.0 / 3.0) / (1.0 - 3.0 * lam))
    assert abs(w_mean_ex - 0.140625) < 1e-15

    # Closed-box homogeneous Fermi theorem: dF/dt + d/dW(alpha(t) W F) == 0 for F_M(W; T(t)), T(t)=T0*exp(int alpha dt)
    T0 = 0.03125
    t_test = 2.5
    alpha_t = 0.12
    Tt = T0 * np.exp(alpha_t * t_test)
    w = 0.2
    dt_h, dw_h = 1e-7, 1e-7
    def fm_t(wv, tv):
        tv_T = T0 * np.exp(alpha_t * tv)
        return (2.0 / np.sqrt(np.pi)) * np.sqrt(wv / tv_T) * np.exp(-wv / tv_T) / tv_T
    dFdt = (fm_t(w, t_test + dt_h) - fm_t(w, t_test - dt_h)) / (2.0 * dt_h)
    dfluxdW = (alpha_t * (w + dw_h) * fm_t(w + dw_h, t_test) - alpha_t * (w - dw_h) * fm_t(w - dw_h, t_test)) / (2.0 * dw_h)
    assert abs(dFdt + dfluxdW) < 1e-9, f"Closed-box PDE residual: {dFdt + dfluxdW}"

    # Chandrasekhar-Spitzer zero-flux Maxwellian equilibrium: dF_M/dW + (1/T - 1/(2W)) F_M == 0
    for wv in (0.01, 0.0625, 0.5, 2.0):
        dFm = (fm_t(wv + dw_h, 0.0) - fm_t(wv - dw_h, 0.0)) / (2.0 * dw_h)
        flux_inner = dFm + (1.0 / T0 - 1.0 / (2.0 * wv)) * fm_t(wv, 0.0)
        assert abs(flux_inner) < 1e-7 * max(1.0, fm_t(wv, 0.0)), f"Coulomb zero-flux err: {flux_inner}"


def check_gain_scaling_and_thresholds():
    """Verify exact gain-partition scaling identity, positive slope, and firehose threshold."""
    lam = 1.0 / 2.2
    f_E, f_n = 0.4854, 0.1490
    dW_dir = 0.05
    prev = -1.0
    for be in (0.005, 0.02, 0.05, 0.125, 0.30):
        W0 = 0.75 * be
        W_inj = W0 + dW_dir
        W_tot = W_inj / (1.0 - lam)
        g_direct = (f_E * W_tot - f_n * W0) / (W_tot - W0)
        rho = W0 / dW_dir
        g_formula = (f_E + (f_E - (1.0 - lam) * f_n) * rho) / (1.0 + lam * rho)
        assert abs(g_direct - g_formula) < 1e-15, f"Gain formula mismatch: {g_direct} vs {g_formula}"
        assert g_formula > prev, "Gain fraction must increase strictly with beta_e below cap"
        prev = g_formula

    # Exact firehose activation threshold at bg=0: beta_e_crit(0) = 1/3
    be_crit_0 = (4.0 / 3.0) * (0.25 * (2.2 - 1.0) - 0.05)
    assert abs(be_crit_0 - 1.0 / 3.0) < 1e-15
    # Exact threshold where uncapped dW_e = B_x^2/(8 pi n) = 0.50 at bg=0: beta_e = 0.653333...
    W0_budget = (0.50 - 0.05 / (1.0 - lam)) * (1.0 - lam) / lam
    be_budget = (4.0 / 3.0) * W0_budget
    assert abs(be_budget - 0.6533333333333333) < 1e-12


def check_closed_form_tail_and_excess_theorems():
    """Verify exact closed-form cumulative tail f_n(x_c), f_E(x_c), >M(T_inj) excess, and Lam->0 70.0% theorem."""
    for lam in (0.10, 0.25, 1.0 / 2.2, 0.60):
        p = 1.0 + 1.0 / lam
        a = p + 0.5

        def F_ex(x):
            P = special.gammainc(a, x)
            if P > 1e-280:
                return float(np.exp(np.log(2.0 / np.sqrt(np.pi)) - np.log(lam) + special.gammaln(a) - p * np.log(x) + np.log(P)))
            return 0.0

        def F_M(x):
            return float((2.0 / np.sqrt(np.pi)) * np.sqrt(x) * np.exp(-x))

        # Exact closed-form integrals above x_c = 4.5 (Da+26 threshold)
        xc = 4.5
        fn_q, _ = integrate.quad(F_ex, xc, np.inf, limit=200, epsrel=1e-11)
        fE_q, _ = integrate.quad(lambda x: x * F_ex(x), xc, np.inf, limit=200, epsrel=1e-11)
        fE_q /= (1.5 / (1.0 - lam))
        gam_c = float(np.exp(special.gammaln(a) + np.log(special.gammainc(a, xc)) - (1.0 / lam) * np.log(xc)))
        fn_cf = float(special.gammaincc(1.5, xc) + (2.0 / np.sqrt(np.pi)) * gam_c)
        fE_cf = float(special.gammaincc(2.5, xc) + (4.0 / (3.0 * np.sqrt(np.pi))) * xc * gam_c)
        assert abs(fn_q - fn_cf) < 1e-11 and abs(fE_q - fE_cf) < 1e-11

        # Exact crossing point x_* where F_ex(x_*) == F_M(x_*) and closed-form >M(T_inj) excess
        lo, hi = 1.0, 4.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if F_ex(mid) - F_M(mid) < 0.0:
                lo = mid
            else:
                hi = mid
        xs = 0.5 * (lo + hi)
        gam_s = float(np.exp(special.gammaln(a) + np.log(special.gammainc(a, xs)) - (1.0 / lam) * np.log(xs)))
        fn_exc = (2.0 / np.sqrt(np.pi)) * gam_s
        fE_exc = lam * float(special.gammaincc(2.5, xs)) + (4.0 / (3.0 * np.sqrt(np.pi))) * xs * gam_s
        fn_exc_q, _ = integrate.quad(lambda x: max(0.0, F_ex(x) - F_M(x)), 0.0, np.inf, limit=200, epsrel=1e-10)
        fE_exc_q, _ = integrate.quad(lambda x: x * max(0.0, F_ex(x) - F_M(x)), 0.0, np.inf, limit=200, epsrel=1e-10)
        fE_exc_q /= (1.5 / (1.0 - lam))
        assert abs(fn_exc - fn_exc_q) < 1e-9 and abs(fE_exc - fE_exc_q) < 1e-9

    # Exact weak-heating >M(T_inj) artifact theorem: (2/3) int_{3/2}^inf (x-3/2)^2 F_M dx = 0.699986 (70.0%)
    cf_net = float(2.5 * special.gammaincc(3.5, 1.5) - 3.0 * special.gammaincc(2.5, 1.5) + 1.5 * special.gammaincc(1.5, 1.5))
    q_net, _ = integrate.quad(lambda x: (2.0 / 3.0) * ((x - 1.5) ** 2) * (2.0 / np.sqrt(np.pi)) * np.sqrt(x) * np.exp(-x), 1.5, np.inf, epsrel=1e-12)
    assert abs(cf_net - q_net) < 1e-12 and abs(cf_net - 0.699986) < 1e-5

    # Fit-free closed-form exc(>4.5 T_inj) gain partition across bg=0 firehose-capped phase map
    fn_M0, fE_M0 = float(special.gammaincc(1.5, 4.5)), float(special.gammaincc(2.5, 4.5))
    g_vals = []
    for be in (0.005, 0.30, 1.0, 3.0):
        lam = min(1.0 / 2.2, 0.25 / (0.75 * be + 0.05 + 0.25))
        a = 1.5 + 1.0 / lam
        P = special.gammainc(a, 4.5)
        if P > 1e-280:
            gt = float(np.exp(special.gammaln(a) + np.log(P) - (1.0 / lam) * np.log(4.5)))
        else:
            s, term = 1.0, 1.0
            for k in range(1, 30):
                term *= 4.5 / (a + k)
                s += term
            gt = float(np.exp(1.5 * np.log(4.5) - 4.5 - np.log(a) + np.log(s)))
        fn_e = (2.0 / np.sqrt(np.pi)) * gt
        fE_e = lam * fE_M0 + (4.0 / (3.0 * np.sqrt(np.pi))) * 4.5 * gt
        rho = 0.75 * be / 0.05
        g_vals.append(100.0 * (fE_e + (fE_e - (1.0 - lam) * fn_e) * rho) / (1.0 + lam * rho))
    assert abs(g_vals[0] - 42.9) < 0.1 and abs(g_vals[1] - 65.5) < 0.1
    assert abs(g_vals[2] - 49.8) < 0.1 and abs(g_vals[3] - 37.1) < 0.1


def check_2d_sturm_liouville_index():
    """Verify exact continuum 2D power-law index p_2D(Lambda, nu_sc) & large-nu_sc expansion."""
    def solve_p2d(lam, nu_sc, n_modes=40, lam_bet=0.0):
        ells = 2 * np.arange(n_modes)
        mu, w = np.polynomial.legendre.leggauss(4 * n_modes + 8)
        P = np.zeros((n_modes, len(mu)))
        dP = np.zeros((n_modes, len(mu)))
        for k, ell in enumerate(ells):
            c = np.zeros(ell + 1); c[ell] = 1.0
            norm = np.sqrt((2 * ell + 1) / 2.0)
            P[k] = norm * np.polynomial.legendre.legval(mu, c)
            dP[k] = norm * np.polynomial.legendre.legval(mu, np.polynomial.legendre.legder(c))
        om2 = 1.0 - mu * mu
        mudot = (1.5 * lam - 0.75 * lam_bet) * mu * om2
        wdot = 3.0 * lam * mu * mu + 1.5 * lam_bet * om2
        A = np.diag(1.0 + 0.5 * nu_sc * ells * (ells + 1.0)) - (dP * (w * mudot)[None, :]) @ P.T
        B = (P * (w * wdot)[None, :]) @ P.T
        evs, vecs = linalg.eig(A, B)
        cand = np.where((np.abs(evs.imag) < 1e-10) & (evs.real > 0))[0]
        for idx in cand[np.argsort(evs[cand].real)]:
            phi = vecs[:, idx].real @ P
            if np.min(phi) * np.max(phi) >= -1e-8 * np.max(np.abs(phi)):
                return 1.0 + float(evs[idx].real)
        raise RuntimeError("No positive eigenmode found")

    # Mode convergence & exact values for bridge_2d_aniso_to_iso (Lambda=0.20)
    p40 = solve_p2d(0.20, 1.0, n_modes=40)
    p60 = solve_p2d(0.20, 1.0, n_modes=60)
    assert abs(p40 - p60) < 1e-10 and abs(p60 - 4.79792290) < 1e-6
    # Large-nu_sc Chapman-Enskog expansion: p_2D = 1 + 1/lam - 2*(2 + 3*lam)/(15*lam*nu_sc)
    for lam in (0.10, 0.20, 0.40):
        c1_num = 1000.0 * ((1.0 + 1.0 / lam) - solve_p2d(lam, 1000.0, n_modes=30))
        c1_ex = (2.0 / 15.0) * (2.0 + 3.0 * lam) / lam
        assert abs(c1_num - c1_ex) / c1_ex < 1e-3
    # Exact continuum p_2D for §6.5 steady_2d_grid (bg=0.25, Lb=-0.05, nu=5.0)
    lam25 = 1.0 / (2.2 * (1.0 + 2.0 * 0.25 ** 2))
    assert abs(solve_p2d(lam25, 5.0, n_modes=40, lam_bet=-0.05) - 3.528024) < 1e-5


def check_single_kappa_identities():
    """Verify single-kappa nonthermal energy fractions at Luo+26 kappa = 5.14."""
    k = 5.14
    f_renorm = 1.5 / k
    r_h23 = np.exp(special.gammaln(k + 1.0) - special.gammaln(k - 0.5) - 1.5 * np.log(k))
    f_h23 = 1.0 - ((k - 1.5) / k) * r_h23
    r_oka = np.exp(1.0 + special.gammaln(k + 1.0) - special.gammaln(k - 0.5) - 1.5 * np.log(k) - (k + 1.0) * np.log1p(1.0 / k))
    f_oka = 1.0 - ((k - 1.5) / k) * r_oka
    assert abs(100.0 * f_renorm - 29.1829) < 1e-3
    assert abs(100.0 * f_h23 - 34.497) < 1e-2
    assert abs(100.0 * f_oka - 40.233) < 1e-2


def check_monte_carlo_lagrangian():
    """Independent Lagrangian Monte Carlo trajectory checks (1D, 2D nu_sc=0, & 2D finite-nu_sc Itô Milstein SDE)."""
    rng = np.random.default_rng(7892)
    N = 500_000
    T_inj = 0.0625 + 0.03333
    lam = 1.0 / 2.2
    W_1d = rng.gamma(1.5, T_inj, size=N) * np.exp(lam * rng.exponential(1.0, size=N))
    W_1d_ex = 1.5 * T_inj / (1.0 - lam)
    assert abs(np.mean(W_1d) - W_1d_ex) / W_1d_ex < 5e-3

    lam2 = 0.20
    W0_2 = rng.gamma(1.5, 0.0625, size=N)
    mu0 = rng.uniform(-1.0, 1.0, size=N)
    t2 = rng.exponential(1.0, size=N)
    Wpar = W0_2 * (mu0 ** 2) * np.exp(3.0 * lam2 * t2)
    Wperp = W0_2 * (1.0 - mu0 ** 2)
    W_2d_ex = 1.5 * 0.0625 * (2.0 / 3.0 + (1.0 / 3.0) / (1.0 - 3.0 * lam2))
    assert abs(np.mean(Wpar + Wperp) - W_2d_ex) / W_2d_ex < 1e-2
    assert abs(2.0 * np.mean(Wpar) / np.mean(Wperp) - 1.0 / (1.0 - 3.0 * lam2)) < 0.03

    # Independent 2D finite-scattering Itô Milstein SDE check at Lambda=0.20, nu_sc=1.0
    # dmu = [1.5*lam*mu*(1-mu^2) - nu_sc*mu]*dt + sqrt(nu_sc*(1-mu^2))*dW - 0.5*nu_sc*mu*(dW^2 - dt)
    rng_s = np.random.default_rng(7892)
    N_s = 200_000
    nu_sc = 1.0
    t_esc = rng_s.exponential(1.0, size=N_s)
    W_s = rng_s.gamma(1.5, 0.0625, size=N_s)
    mu_s = rng_s.uniform(-1.0, 1.0, size=N_s)
    dt = 0.01
    t_cur = 0.0
    W_fin = np.empty(N_s)
    mu_fin = np.empty(N_s)
    active = np.arange(N_s)
    while len(active) > 0:
        rem = t_esc[active] - t_cur
        done = rem <= dt
        step = np.where(done, rem, dt)
        m = mu_s[active]
        Z = rng_s.standard_normal(len(active))
        om2 = np.maximum(1.0 - m * m, 0.0)
        m_new = (
            m + (1.5 * lam2 * m * om2 - nu_sc * m) * step
            + np.sqrt(nu_sc * om2 * step) * Z
            - 0.5 * nu_sc * m * (Z * Z - 1.0) * step
        )
        m_new = np.where(m_new > 1.0, 2.0 - m_new, m_new)
        m_new = np.where(m_new < -1.0, -2.0 - m_new, m_new)
        m_new = np.clip(m_new, -1.0, 1.0)
        W_s[active] *= np.exp(1.5 * lam2 * (m * m + m_new * m_new) * step)
        mu_s[active] = m_new
        if np.any(done):
            idx_d = active[done]
            W_fin[idx_d] = W_s[idx_d]
            mu_fin[idx_d] = mu_s[idx_d]
            active = active[~done]
        t_cur += dt
    W_sde = float(np.mean(W_fin))
    Wp_sde = float(np.mean(W_fin * mu_fin * mu_fin))
    Tp_Tpr_sde = 2.0 * Wp_sde / (W_sde - Wp_sde)
    return W_sde, Tp_Tpr_sde


def check_digitized_benchmarks_and_cgs(d: dict):
    """Independently verify digitized benchmark internal consistency and CGS Spitzer mapping."""
    with open(BENCH_PATH) as _f:
        b = json.load(_f)
    for r in b["arnold2021_fig3_4"]:
        fn = r["n_nt_pct"] / 100.0
        chk_pct = 100.0 * (r["W_tot"] - (1.0 - fn) * r["W_th"]) / r["W_tot"]
        assert abs(chk_pct - r["E_nt_pct"]) < 1.2, f"A21 benchmark consistency failed at bg={r['Bg_B0']}"
    # Da+26 initial Maxwellian tail above 3 * (3/2) T_late = 4.5 T_late (T_late = 0.0568)
    T0, T_late = 0.03125, 0.0568
    f_tail_3W = float(special.gammaincc(1.5, 4.5 * T_late / T0))
    f_tail_3T = float(special.gammaincc(1.5, 3.0 * T_late / T0))
    assert abs(f_tail_3W - d["benchmarks"]["da2026_comparison"]["maxwellian_init_frac_gt_3Wlate"]) < 1e-6
    assert abs(f_tail_3T - d["benchmarks"]["da2026_comparison"]["maxwellian_init_frac_gt_3Tlate"]) < 1e-6
    # Independent CGS Alfvén energy & Spitzer collision frequency check
    m_p, m_e, e_c, keV_erg, kB_keV_MK = 1.67262192e-24, 9.10938370e-28, 4.8032047e-10, 1.60217663e-9, 0.08617333
    for row in d["phase_maps"]["coronal_dimensional_mapping"]:
        CA0 = row["B0_G"] / np.sqrt(4.0 * np.pi * row["n_e_cm3"] * m_p)
        E_A = (m_p * CA0 * CA0) / keV_erg
        assert abs(E_A - row["m_i_CA02_keV"]) / E_A < 1e-12
        Tinj_keV = row["T_e0_MK"] * kB_keV_MK + 0.03333 * E_A
        v_th = np.sqrt(2.0 * Tinj_keV * keV_erg / m_e)
        nu_c = 4.0 * np.pi * row["n_e_cm3"] * (e_c ** 4) * 20.0 / (m_e ** 2 * v_th ** 3)
        assert abs(nu_c - row["nu_c_s_inv"]) / nu_c < 1e-12


def check_second_order_coupled_full_pde(d: dict):
    """Independent 2nd-order centered-in-xi solver for the FULL coupled Fermi+E_par+Coulomb §6.1 PDE."""
    Te0, dT_dir, W_par, nu_c = 0.0625, 0.03333, 0.02, 0.1
    T_inj = Te0 + dT_dir
    lam = 1.0 / (2.2 * (1.0 + 2.0 * 0.25 ** 2))
    W_vals = []
    for ne in (200, 400, 800, 1600):
        xi_e = np.linspace(np.log(1e-5), np.log(200.0), ne + 1)
        dxi = xi_e[1] - xi_e[0]
        xi = 0.5 * (xi_e[:-1] + xi_e[1:])
        W = np.exp(xi)
        Wf = np.exp(xi_e[1:-1])
        x = W / T_inj
        G_inj = (2.0 / np.sqrt(np.pi)) * (x ** 1.5) * np.exp(-np.minimum(x, 700.0))
        G_inj /= np.sum(G_inj * dxi)
        D_f = 2.0 * nu_c * (T_inj ** 2.5) * (Wf ** -0.5) * (0.5 * special.gammainc(1.5, Wf / T_inj))
        A_f = D_f / (Wf * Wf)
        g_eq_xi = 1.5 - (W[1:] - W[:-1]) / (T_inj * dxi)
        B_f = (lam + W_par / Wf) + A_f * g_eq_xi
        cL = 0.5 * B_f + A_f / dxi
        cR = 0.5 * B_f - A_f / dxi
        diag = np.ones(ne)
        diag[:-1] += cL / dxi
        diag[1:] -= cR / dxi
        M = sparse.diags([-cL / dxi, diag, cR / dxi], [-1, 0, 1], format="csc")
        G = spsolve(M, G_inj)
        W_m = float(np.sum(W * G * dxi))
        J = cL * G[:-1] + cR * G[1:]
        e_err = abs(float(np.sum(W * G_inj * dxi)) + float(np.sum((W[1:] - W[:-1]) * J)) - W_m) / W_m
        assert abs(float(np.sum(G * dxi)) - 1.0) < 1e-13 and e_err < 1e-14
        W_vals.append(W_m)
    # Confirm strict 4x O(N_E^-2) convergence on the full coupled PDE
    r1 = (W_vals[0] - W_vals[1]) / (W_vals[1] - W_vals[2])
    r2 = (W_vals[1] - W_vals[2]) / (W_vals[2] - W_vals[3])
    assert 3.98 < r1 < 4.03 and 3.98 < r2 < 4.03, f"Expected 4x O(N_E^-2) ratio, got {r1}, {r2}"
    # Confirm §6.1 Chang-Cooper steady_1d_NE converges monotonically toward W_ref = 0.271864
    W_ref = W_vals[-1] - (W_vals[-2] - W_vals[-1]) / 3.0
    errs = [r["W_tot"] - W_ref for r in d["convergence"]["steady_1d_NE"]]
    assert all(errs[i] > errs[i + 1] > 0.0 for i in range(len(errs) - 1)) and errs[-1] < 1.5e-3
    return W_ref


def check_results_json_invariants(W_sde: float, Tp_Tpr_sde: float):
    """Audit conservation, positivity, energetic budgets, and convergence in data/results.json."""
    with open(DATA_PATH) as _f:
        d = json.load(_f)

    # 1. Exact analytical checks conservation
    for r in d["analytical_checks"]["pure_fermi"]:
        assert r["particle_err"] < 1e-13 and r["energy_err"] < 1e-14
    for r in d["analytical_checks"]["fermi_epar_and_strong_Bg"]:
        assert r["particle_err"] < 1e-13 and r["energy_err"] < 1e-14
    assert d["analytical_checks"]["coulomb_equilibrium"]["L1_err_vs_Maxwellian"] < 1e-13
    assert d["analytical_checks"]["coulomb_relaxation_conservation"]["energy_err"] < 1e-13

    # 2. Exact 4-digit scale-invariance of f_nt,E on fixed W/T_inj grids
    gs = d["analytical_checks"]["gain_partition_scaling"]
    fE_pins = [round(r["f_nt_E_pinned_pct"], 2) for r in gs]
    fE_frees = [round(r["f_nt_E_free_pct"], 2) for r in gs]
    assert len(set(fE_pins)) == 1 and fE_pins[0] == 48.54, f"Pinned not scale-invariant: {fE_pins}"
    assert len(set(fE_frees)) == 1 and fE_frees[0] == 30.35, f"Free not scale-invariant: {fE_frees}"
    for r in gs:
        assert abs(r["f_nt_gain_free_fit_pct"] - r["f_nt_gain_free_analytic_pct"]) < 0.12

    # 3. Firehose-capped energetic budget compliance (all 49 points < 0.50 m_i C_A0^2)
    fh = d["phase_maps"]["beta_bg_firehose_steady"]
    assert len(fh) == 49
    assert max(r["dW_tot"] for r in fh) < 0.50
    assert max(r["energy_err"] for r in fh) < 1e-13

    # 4. Uncapped violation check at bg=0, beta_e=1, 3
    lut_un = {(r["beta_e"], r["Bg_B0"]): r for r in d["phase_maps"]["beta_bg_uncapped"]}
    assert lut_un[(1.0, 0.0)]["dW_tot"] > 0.74
    assert lut_un[(3.0, 0.0)]["dW_tot"] > 2.04

    # 5. Exact continuum error separation O(N_E^{-1}) halving
    for r in d["convergence"]["exact_continuum_error_separation"]:
        assert r["inflow800_energy_err"] < 1e-14
        ratio = r["upwind_err_NE800_pp"] / r["upwind_err_NE1600_pp"]
        assert 1.85 < ratio < 2.20, f"Expected ~2x upwind error halving, got {ratio} at {r}"

    # 6. Post-release thermalization conservation + isolated self-thermalization strict monotonicity
    assert d["phase_maps"]["post_release_thermalization"]["energy_err"] < 1e-13
    for blk in d["phase_maps"]["post_release_thermalization_multi"].values():
        assert blk["energy_err"] < 1e-12
    iso = d["phase_maps"]["isolated_self_thermalization"]
    assert iso["max_energy_err"] < 1e-12 and iso["particle_err"] < 1e-12
    iso_g = [r["f_nt_gain_net_pct"] for r in iso["snapshots"]]
    assert all(iso_g[i] > iso_g[i + 1] for i in range(len(iso_g) - 1)), f"Isolated trap not strictly monotonic: {iso_g}"
    # 7. Finite W_cut fit-additive monotonicity, CGS mapping, 2D exact energy conservation, SDE cross-check, Da+26 2-zone
    wc_fit = [r["f_nt_gain_pinned_fit_pct"] for r in d["phase_maps"]["finite_Wcut_sensitivity"]]
    assert all(wc_fit[i] <= wc_fit[i + 1] + 1e-3 for i in range(len(wc_fit) - 1))
    typ = [r for r in d["phase_maps"]["coronal_dimensional_mapping"] if r["regime"] == "Typical impulsive"][0]
    assert abs(typ["m_i_CA02_keV"] - 49.7) < 0.2 and typ["E_gt_128keV_pct"] < 3.0
    for key in ("bridge_2d_aniso_to_iso",):
        assert max(r["energy_err"] for r in d["analytical_checks"][key]) < 1e-12
    for key in ("sensitivity_2d", "firehose_2d_beta_scan"):
        assert max(r["energy_err"] for r in d["phase_maps"][key]) < 1e-12
    for key in ("steady_2d_grid", "steady_2d_Wmax"):
        assert max(r["energy_err"] for r in d["convergence"][key]) < 1e-12
    br1 = [r for r in d["analytical_checks"]["bridge_2d_aniso_to_iso"] if r["nu_sc"] == 1.0][0]
    assert abs(W_sde - br1["W_tot"]) / br1["W_tot"] < 0.025, f"2D SDE W mismatch: {W_sde} vs {br1['W_tot']}"
    assert abs(Tp_Tpr_sde - br1["Tpar_over_Tperp"]) / br1["Tpar_over_Tperp"] < 0.01, f"2D SDE Tp/Tpr mismatch"
    da2 = d["benchmarks"]["da2026_comparison"]["runs"]["two_zone_pure_fermi"]
    assert abs(da2["N_sep_end"] - 1.0) < 1e-11
    da_sn = {s["t"]: s for s in da2["snapshots"]}
    assert 37.0 < da_sn[13.5]["f_nt_gain_pinned_pct"] < 37.3 and 57.1 < da_sn[17.0]["f_nt_gain_pinned_pct"] < 57.5
    # Independent 14-digit continuum 2-ODE check for Da+26 2-zone Te(t)
    W0_da, r_esc_da = 1.5 * 0.03125, 0.35
    for run_lbl, trap_f in (("two_zone_pure_fermi", 0.0), ("two_zone_ambipolar_trap", 0.25)):
        def _rhs_da(t, y, tf=trap_f):
            bg_d = 0.70 - 0.5 * (0.70 - 0.16) * (1.0 + np.tanh((t - 14.5) / 0.5))
            a_d = 0.26 / (1.0 + 2.0 * bg_d * bg_d)
            lw = 0.5 * (1.0 + np.tanh((t - 14.2) / 0.6))
            a_e = a_d * (1.0 - tf * (0.15 + 0.85 * lw))
            return [(a_e - r_esc_da) * y[0] + r_esc_da * W0_da, r_esc_da * y[0]]
        sol_da = integrate.solve_ivp(_rhs_da, (4.5, 17.0), [W0_da, 0.0], t_eval=[13.5, 17.0], rtol=1e-12, atol=1e-14)
        te_ex_13 = (2.0 / 3.0) * (sol_da.y[0, 0] + sol_da.y[1, 0]) / (1.0 + r_esc_da * 9.0)
        te_ex_17 = (2.0 / 3.0) * (sol_da.y[0, 1] + sol_da.y[1, 1]) / (1.0 + r_esc_da * 12.5)
        sn_r = {s["t"]: s for s in d["benchmarks"]["da2026_comparison"]["runs"][run_lbl]["snapshots"]}
        assert abs(sn_r[13.5]["Te"] - te_ex_13) / te_ex_13 < 0.012
        assert abs(sn_r[17.0]["Te"] - te_ex_17) / te_ex_17 < 0.012
    # 8. tau_r/tau_esc0 high-beta_e universal firehose collapse & ambient-loop T_bg=T_e0 thermalization
    tfs = d["phase_maps"]["taur_firehose_beta_sensitivity"]
    assert len(tfs) == 3
    for be_chk in (1.0, 3.0):
        vals = [next(p["f_nt_gain_pinned_pct"] for p in b["points"] if p["beta_e"] == be_chk) for b in tfs]
        assert max(vals) - min(vals) < 1e-12, f"Firehose high-beta collapse failed at be={be_chk}: {vals}"
    amb = d["phase_maps"]["post_release_ambient_Te0"]
    assert amb["energy_err"] < 1e-11
    amb_sn = {s["nu_c_t_prop"]: s for s in amb["snapshots"]}
    assert amb_sn[50.0]["coll_heat_share_of_src_gain_pct"] > 80.0 and amb_sn[10.0]["remaining_f_nt_gain_net_pct"] > 85.0
    # 9. Exact closed-form 2D Fermi+Betatron+Scattering moment solution (all nu_sc) & 1st-order Coulomb perturbation theory
    for row in d["analytical_checks"]["bridge_2d_aniso_to_iso"]:
        nu = row["nu_sc"]
        r_ex = (1.0 + 3.0 * nu) / (1.0 + 3.0 * nu - 3.0 * 0.20)
        assert abs(row["Tpar_over_Tperp"] - r_ex) / r_ex < 0.02, f"2D exact r mismatch at nu={nu}"
    # Verify exact 2D nu_sc=1.0 closed-form mean energy & anisotropy against SDE MC
    W_ex_nu1 = 1.5 * 0.0625 * (1.0 + 3.0 - 0.4) / ((1.0 + 3.0) * 0.8 - 0.4)
    r_ex_nu1 = 4.0 / 3.4
    assert abs(W_sde - W_ex_nu1) / W_ex_nu1 < 0.005 and abs(Tp_Tpr_sde - r_ex_nu1) / r_ex_nu1 < 0.005
    # Verify exact 2D Fermi+betatron anisotropy across sensitivity_2d (nu_sc >= 5) and steady_2d_grid
    lam25 = 1.0 / (2.2 * (1.0 + 2.0 * 0.25 ** 2))
    for row in d["phase_maps"]["sensitivity_2d"]:
        if row["escape_mode"] == "constant":
            nu, Lb = row["nu_sc"], row["Lambda_bet"]
            m2W = (lam25 - 0.5 * Lb) / (1.0 + 3.0 * nu - 2.0 * lam25 - 0.5 * Lb)
            r_ex_b = (1.0 + 2.0 * m2W) / (1.0 - m2W)
            assert abs(row["Tpar_over_Tperp"] - r_ex_b) / r_ex_b < 0.015
    for row in d["phase_maps"]["firehose_2d_beta_scan"]:
        r_a = row["Tpar_over_Tperp"]
        fe_id = (2.0 * (r_a - 1.0) / (2.0 + r_a)) * (row["W_tot"] / (1.0 + row["Bg_B0"] ** 2))
        assert abs(fe_id - row["F_firehose_e"]) < 1e-14, f"2D firehose identity mismatch: {fe_id} vs {row['F_firehose_e']}"
    # Exact 2D pure-electron firehose threshold nu_sc,FH at bg=0.10, beta_e=1.0
    lam01 = 1.0 / (2.2 * (1.0 + 2.0 * 0.10 ** 2))
    nu_div_01 = (3.0 * lam01 - 1.0) / (3.0 * (1.0 - lam01))
    nu_fh_10 = nu_div_01 + (2.0 * lam01 / (3.0 * (1.0 - lam01))) * (0.80 / (1.0 + 0.10 ** 2))
    assert abs(nu_div_01 - 0.2026) < 1e-3 and abs(nu_fh_10 - 0.6271) < 1e-3
    # First-order Coulomb perturbation check at bg=0.10, nu_c*tau_esc0=0.1
    a01 = 1.5 + 1.0 / lam01
    def _coul_integrand(x):
        if x <= 0.0:
            return 0.0
        P = special.gammainc(a01, x)
        if P > 1e-280:
            F0 = np.exp(np.log(2.0 / np.sqrt(np.pi)) - np.log(lam01) + special.gammaln(a01) - (1.0 + 1.0 / lam01) * np.log(x) + np.log(P))
        else:
            s, term = 1.0, 1.0
            for k in range(1, 25):
                term *= x / (a01 + k)
                s += term
            F0 = np.exp(np.log(2.0 / np.sqrt(np.pi)) - np.log(lam01) + 0.5 * np.log(x) - x - np.log(a01) + np.log(s))
        FM = (2.0 / np.sqrt(np.pi)) * np.sqrt(x) * np.exp(-x)
        psi = 0.5 * special.gammainc(1.5, x)
        return float((x ** -0.5) * psi * ((FM - (1.0 + 1.5 * lam01) * F0) / (lam01 * x) + F0))
    I01, _ = integrate.quad(_coul_integrand, 0.0, np.inf, limit=300, epsrel=1e-10)
    Pc_pert = 2.0 * 0.1 * (0.0625 + 0.03333) * I01
    c01 = [r for r in d["phase_maps"]["coulomb_at_source"] if r["Bg_B0"] == 0.1 and r["nu_c_tau_esc"] == 0.1][0]
    assert abs(Pc_pert - c01["P_coll_to_bath"]) / Pc_pert < 0.01, f"Coulomb 1st-order pert mismatch: {Pc_pert} vs {c01['P_coll_to_bath']}"
    # 10. Cold-target Spitzer asymptotic law E_nt(t) ~ (nu_c t)^(-(2/3)(p-2)) & post-release dt/N_E/CN convergence
    pr_sn = {s["nu_c_t_prop"]: s for s in d["phase_maps"]["post_release_thermalization"]["snapshots"]}
    exp_ct = (2.0 / 3.0) * (1.0 / lam01 - 1.0)
    r_pde_50_100 = pr_sn[100.0]["E_nt_over_Tinj_frac_of_init_pct"] / pr_sn[50.0]["E_nt_over_Tinj_frac_of_init_pct"]
    assert abs(r_pde_50_100 - 2.0 ** (-exp_ct)) / (2.0 ** (-exp_ct)) < 0.02
    prc = d["convergence"]["post_release_thermalization_conv"]
    assert len(prc) == 6 and max(r["energy_err"] for r in prc) < 1e-11
    be05 = [r for r in prc if r["scheme"] == "BE" and r["N_E"] == 800 and r["dt"] == 0.05][0]
    cn05 = [r for r in prc if r["scheme"] == "CN"][0]
    assert abs(be05["coll_t50_pct"] - cn05["coll_t50_pct"]) < 0.02 and abs(be05["tail_t50_pct"] - cn05["tail_t50_pct"]) < 0.05
    check_digitized_benchmarks_and_cgs(d)
    W_ref_coupled = check_second_order_coupled_full_pde(d)
    return W_ref_coupled


def main():
    check_pure_fermi_exact_and_ode()
    check_fermi_epar_and_pure_epar_ode()
    check_2d_zero_scatter_and_closed_box_and_coulomb()
    l1_cn = check_second_order_crank_nicolson()
    check_gain_scaling_and_thresholds()
    check_closed_form_tail_and_excess_theorems()
    check_2d_sturm_liouville_index()
    check_single_kappa_identities()
    W_sde, Tp_Tpr_sde = check_monte_carlo_lagrangian()
    W_ref_coupled = check_results_json_invariants(W_sde, Tp_Tpr_sde)
    print("Independent verification PASSED:")
    print("  - Exact pure-Fermi F(W), Arnold+21 Eq. (3) slope & ODE residuals verified")
    print("  - Exact closed-form cumulative tail, >M(T_inj) excess & weak-heating 70.0% theorem verified")
    print("  - Exact Fermi+E_par, pure-E_par, 2D nu_sc=0, closed-box Fermi & Coulomb zero-flux verified")
    print(f"  - Independent 2nd-order CN O(N_E^-2) L1 errors (200->1600): {[f'{x:.2e}' for x in l1_cn]}")
    print(f"  - Independent 2nd-order centered-in-xi FULL coupled PDE O(N_E^-2) (4.00x) W_ref={W_ref_coupled:.6f} verified")
    print(f"  - Lagrangian MC (1D, 2D nu_sc=0, & 2D finite nu_sc=1.0 SDE: W={W_sde:.4f}, Tp/Tpr={Tp_Tpr_sde:.3f}) verified")
    print("  - Exact gain-partition scaling, firehose/B_x^2 thresholds, 2D moment/Sturm-Liouville p_2D & 1st-order Coulomb pert., CGS & digitized benchmarks verified")
    print("  - All data/results.json 1D/2D conservation, scale-invariance, budget & convergence invariants verified")


if __name__ == "__main__":
    main()
