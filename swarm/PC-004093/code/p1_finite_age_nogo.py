#!/usr/bin/env python3
"""
Pillar 1: Exact Finite-Age No-Go Theorem for Subcritical Birth-Death-Immigration (BDI)
Models of the Human Naive T-Cell Clone-Size Distribution (PC-004093).

This script performs:
1. Symbolic (SymPy) verification of the exact Kendall (1948) time-inhomogeneous BDI
   probability generating function (PGF), universal subcritical geometric tail bound
   rho(t0, T) <= M(T)/(1 + M(T)), clustered thymic export burst-size factorial-moment
   bounds for single introduction events (Theorem 1B), without-replacement multinomial
   3-split factorial moment identity, and Campbell's repeated-immigration decomposition
   showing why repeated immigration of the same clonotype adds a convergent term
   (E[Y_sigma])^2 not bounded by Theorem 1B alone.
2. High-precision (mpmath 50-digit) and exact master-equation ODE numerical verification
   (including convergence tables in ODE tolerance / state truncation K_max) and limiting-case
   checks recovering Dessalles et al. (2022, PMC8891377) Eq. 11 and de Greef et al. (2020,
   eLife.49900) Eq. 7 as T -> infinity.
3. Exact relaxation-time calculation T_eq(lambda/alpha_bar, w, R) for PMC8891377's
   steady-state fits and finite-age vs steady-state comparison on eLife.49900 Exp. 1 & 2.
4. Proactive closure of all referee loopholes:
   (a) Arbitrary time-varying subcritical r_i(t) <= mu_i(t) and 2H2O mean division-rate
       bound ruling out high-turnover critical neutral drift (r_i = mu_i >> mu_bar);
   (b) Exact minimal thymic burst size q_min (uniform q and optimal 2-point mixture)
       required to match eLife.49900 Exp. 2 I_3/I_1 and paired alpha-beta Pc (PMC13322710)
       without supercritical peripheral growth (including OLGA convergent recombination);
   (c) Quantitative memory-cell sorting contamination bound epsilon_mem using the actual
       eLife.49900 Exp. 1 & 2 memory count distributions, both before and after exclusion
       of memory-shared sequences;
   (d) Sensitivity sweep over effective sampling fraction eta_eff (UMI-derived) vs
       extreme FACS cell-count upper bound eta_FACS.
"""

import os
import json
import math
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
import scipy.sparse as sparse
from scipy.special import gammaln

DATA_DIR = os.path.join(os.path.dirname(__file__), "..", "data")
OUT_DIR = os.path.join(os.path.dirname(__file__), "..", "results")
os.makedirs(OUT_DIR, exist_ok=True)


def parse_elife_data():
    """Load official eLife.49900 Experiment 1, Experiment 2, and Supp 1/2 tables."""
    exp2 = {}
    with open(os.path.join(DATA_DIR, "elife-49900-fig2-data1-v1.txt")) as f:
        header = f.readline().strip().split("\t")
        bins = header[3:13]
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 13:
                continue
            key = (parts[0], parts[1])
            inc = int(parts[2])
            counts = [int(x) for x in parts[3:13]]
            exp2.setdefault(key, {})[inc] = {
                "total": sum(counts),
                "bins": counts,
                "bin_labels": bins,
            }

    exp1 = {}
    with open(os.path.join(DATA_DIR, "elife-49900-fig1-data1-v1.txt")) as f:
        header = f.readline().strip().split("\t")
        bins1 = header[4:]
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 5:
                continue
            key = (parts[0], parts[1], int(parts[2]), parts[3])
            counts = [int(x) for x in parts[4:]]
            exp1[key] = {"total": sum(counts), "bins": counts, "bin_labels": bins1}

    supp1 = []
    with open(os.path.join(DATA_DIR, "elife-49900-supp1-v1.txt")) as f:
        header = f.readline().strip().split("\t")
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue
            supp1.append({
                "exp": int(parts[0]),
                "vol": int(parts[1]),
                "celltype": parts[2],
                "subset": parts[3],
                "cells_M": float(parts[4]),
                "reads_a_M": float(parts[5]),
                "umis_a": int(parts[6]),
                "reads_b_M": float(parts[7]),
                "umis_b": int(parts[8]),
            })
    return exp1, exp2, supp1


def symbolic_proof_checks():
    """Step 1: Exact symbolic verification with SymPy."""
    z, r, mu, tau, q, eta, M, u, s, J = sp.symbols(
        "z r mu tau q eta M u s J", positive=True
    )
    # 1a. Constant-rate Kendall PGF satisfies backward Kolmogorov ODE:
    # dF/dtau = (r*F - mu)*(F - 1), F(z, 0) = z
    A = sp.exp((mu - r) * tau)
    B = r * (sp.exp((mu - r) * tau) - 1) / (mu - r)
    F = 1 - (1 - z) / (A + B * (1 - z))
    lhs = sp.simplify(sp.diff(F, tau))
    rhs = sp.simplify((r * F - mu) * (F - 1))
    ode_residual = sp.simplify(lhs - rhs)
    assert ode_residual == 0, f"ODE residual nonzero: {ode_residual}"

    # Verify initial condition F(z, 0) = z and normalization F(1, tau) = 1
    assert sp.simplify(F.subs(tau, 0) - z) == 0
    assert sp.simplify(F.subs(z, 1) - 1) == 0

    # 1b. Critical limit r -> mu
    F_crit = sp.simplify(sp.limit(F, r, mu))
    F_crit_expected = (mu * tau + (1 - mu * tau) * z) / (1 + mu * tau - mu * tau * z)
    assert sp.simplify(F_crit - F_crit_expected) == 0

    # Surviving geometric parameter rho = B / (A + B)
    rho = sp.simplify(B / (A + B))
    rho_crit = sp.simplify(sp.limit(rho, r, mu))
    assert sp.simplify(rho_crit - mu * tau / (1 + mu * tau)) == 0

    # 1c. Exact factorial moments for burst size q using general (s = 1/A, J = B/A):
    # F_gen(z) = 1 - s*(1 - z) / (1 + J*(1 - z))
    F_gen = 1 - s * (1 - z) / (1 + J * (1 - z))
    Fq = F_gen ** q
    m1 = sp.simplify(sp.diff(Fq, z, 1).subs(z, 1))
    m2 = sp.simplify(sp.diff(Fq, z, 2).subs(z, 1))
    m3 = sp.simplify(sp.diff(Fq, z, 3).subs(z, 1))
    m4 = sp.simplify(sp.diff(Fq, z, 4).subs(z, 1))

    m1_exp = q * s
    m2_exp = q * s * ((q - 1) * s + 2 * J)
    m3_exp = q * s * ((q - 1) * (q - 2) * s**2 + 6 * (q - 1) * s * J + 6 * J**2)
    m4_exp = q * s * (
        (q - 1) * (q - 2) * (q - 3) * s**3
        + 12 * (q - 1) * (q - 2) * s**2 * J
        + 36 * (q - 1) * s * J**2
        + 24 * J**3
    )
    assert sp.simplify(m1 - m1_exp) == 0
    assert sp.simplify(m2 - m2_exp) == 0
    assert sp.simplify(m3 - m3_exp) == 0
    assert sp.simplify(m4 - m4_exp) == 0

    # 1d. Constant-rate BDI with single-cell immigration alpha:
    # Exact transient PGF G(z, T) = exp(alpha * int_0^T (F(z, tau) - 1) dtau)
    # = ((mu - r) / (mu - r*z - r*(1-z)*exp(-(mu-r)*T)))^(alpha/r)
    alpha = sp.symbols("alpha", positive=True)
    # Verify d/dT log G(z, T) = alpha * (F(z, T) - 1)
    rho_T = r * (1 - sp.exp(-(mu - r) * tau)) / (mu - r * sp.exp(-(mu - r) * tau))
    logG = (alpha / r) * sp.log((1 - rho_T) / (1 - rho_T * z))
    dlogG = sp.simplify(sp.diff(logG, tau))
    target = sp.simplify(alpha * (F - 1))
    assert sp.simplify(dlogG - target) == 0, f"BDI PGF mismatch: {dlogG - target}"

    # Verify subsampling preserves exact Negative Binomial with rho_s = eta*rho/(1-(1-eta)*rho)
    logG_sub = sp.simplify(logG.subs(z, 1 - eta * (1 - z)))
    rho_s = eta * rho_T / (1 - (1 - eta) * rho_T)
    logG_sub_expected = (alpha / r) * sp.log((1 - rho_s) / (1 - rho_s * z))
    assert sp.simplify(logG_sub - logG_sub_expected) == 0

    # Verify T -> infinity recovers PMC8891377 Eq. 11 (rho -> r/mu) and eLife.49900 Eq. 7
    eps = sp.symbols("eps", positive=True)
    rho_inf = sp.simplify(sp.limit(rho_T.subs(mu, r + eps), tau, sp.oo))
    assert sp.simplify(rho_inf - r / (r + eps)) == 0
    rho_s_inf = sp.simplify(rho_s.subs(rho_T, r / (r + eps)))
    # In eLife.49900 Eq. 7: theta = 1 - r/mu = eps/(r+eps), s = eta ->
    # rho_s_inf / (r/mu) = eta / (eta + (1-eta)*theta)
    theta = eps / (r + eps)
    elife_ratio = sp.simplify(rho_s_inf / (r / (r + eps)) - eta / (eta + (1 - eta) * theta))
    assert elife_ratio == 0

    # 1e. Exact without-replacement multinomial 3-split joint factorial moment:
    # Given X cells split into 3 disjoint subsamples (prob eta each, 1-3*eta unsampled),
    # PGF is H(z1, z2, z3) = (1 - 3*eta + eta*z1 + eta*z2 + eta*z3)^X.
    # Verify E[k1*k2*k3 | X] = eta^3 * X*(X-1)*(X-2) and E[k1*k2 | X] = eta^2 * X*(X-1).
    z1, z2, z3, Xsym = sp.symbols("z1 z2 z3 Xsym", positive=True)
    H_mult = (1 - 3 * eta + eta * z1 + eta * z2 + eta * z3) ** Xsym
    Ek1k2k3 = sp.simplify(sp.diff(H_mult, z1, z2, z3).subs({z1: 1, z2: 1, z3: 1}))
    Ek1k2 = sp.simplify(sp.diff(H_mult, z1, z2).subs({z1: 1, z2: 1, z3: 1}))
    assert sp.simplify(Ek1k2k3 - eta**3 * Xsym * (Xsym - 1) * (Xsym - 2)) == 0
    assert sp.simplify(Ek1k2 - eta**2 * Xsym * (Xsym - 1)) == 0

    # 1e-bis. Exact finite-pool multivariate hypergeometric 3-split check:
    # For N cells, clone size X, and 3 disjoint subsamples of fixed size ns = eta*N drawn
    # without replacement, E[k1*k2*k3 | X] = (ns^3 / (N*(N-1)*(N-2))) * X*(X-1)*(X-2)
    # = eta^3 * X^(3) / ((1 - 1/N)*(1 - 2/N)), differing from multinomial by <= 1.2e-10 at N >= 2.5e10.
    for N_h, ns_h, X_h in [(20, 4, 5), (25, 5, 7), (30, 6, 3)]:
        tot_h = math.comb(N_h, ns_h) * math.comb(N_h - ns_h, ns_h) * math.comb(N_h - 2 * ns_h, ns_h)
        e3_h = 0.0
        e2_h = 0.0
        for k1 in range(min(X_h, ns_h) + 1):
            for k2 in range(min(X_h - k1, ns_h) + 1):
                for k3 in range(min(X_h - k1 - k2, ns_h) + 1):
                    w_h = (
                        math.comb(X_h, k1) * math.comb(N_h - X_h, ns_h - k1)
                        * math.comb(X_h - k1, k2) * math.comb(N_h - ns_h - (X_h - k1), ns_h - k2)
                        * math.comb(X_h - k1 - k2, k3) * math.comb(N_h - 2 * ns_h - (X_h - k1 - k2), ns_h - k3)
                    )
                    pr = w_h / tot_h
                    e3_h += k1 * k2 * k3 * pr
                    e2_h += k1 * k2 * pr
        ex3_h = (ns_h**3 / (N_h * (N_h - 1) * (N_h - 2))) * X_h * (X_h - 1) * (X_h - 2)
        ex2_h = (ns_h**2 / (N_h * (N_h - 1))) * X_h * (X_h - 1)
        assert abs(e3_h - ex3_h) < 1e-13 and abs(e2_h - ex2_h) < 1e-13

    # 1f. Campbell's theorem for repeated Poisson immigration of a single clonotype:
    # If clonotype sigma receives K ~ Poisson(m_arr) independent introduction events each
    # with PGF F_q(z) = F_gen(z)^q, total count Y_sigma has PGF G_sig(z) = exp(m_arr*(F_q(z) - 1)).
    # Verify E[Y_sigma] = m_arr * E[X_e] and E[Y_sigma^(2)] = (E[Y_sigma])^2 + m_arr * E[X_e^(2)],
    # plus counterexample r = mu = 0 (s = 1, J = 0, q = 1): Pc_seq = 1 while Pc_lineage = 0!
    m_arr = sp.symbols("m_arr", positive=True)
    G_sig = sp.exp(m_arr * (Fq - 1))
    EY = sp.simplify(sp.diff(G_sig, z, 1).subs(z, 1))
    EY2 = sp.simplify(sp.diff(G_sig, z, 2).subs(z, 1))
    assert sp.simplify(EY - m_arr * m1_exp) == 0
    assert sp.simplify(EY2 - (EY**2 + m_arr * m2_exp)) == 0
    # Counterexample check: single clonotype with s=1, J=0, q=1
    pc_seq_counter = sp.simplify((EY2 / EY**2).subs({s: 1, J: 0, q: 1}))
    pc_lin_counter = sp.simplify(((m_arr * m2_exp) / EY**2).subs({s: 1, J: 0, q: 1}))
    assert pc_seq_counter == 1 and pc_lin_counter == 0

    # 1g. Monotonicity of 7-subset compound-Poisson P(I_sigma = 3 | p; r1, r2, r3):
    # Proves dP3/dr1 >= 0, dP3/dr2 >= 0, dP3/dr3 >= 0 for all r1, r2, r3 >= 0, so
    # plugging Theorem 1B's universal single-event upper bounds (Q1_max, Q2_max, Q3_max)
    # into sum_sigma P(I_sigma = 3) yields a strict upper bound across ALL heterogeneous
    # sequence-independent subcritical birth-death schedules!
    r1s, r2s, r3s = sp.symbols("r1s r2s r3s", nonnegative=True)
    v1s, v2s, v3s = sp.exp(-r1s), sp.exp(-r2s), sp.exp(-r3s)
    u1s, u2s, u3s = 1 - v1s, 1 - v2s, 1 - v3s
    P3_7sub = u3s + v3s * (3 * u2s**2 * v2s + u2s**3 + 3 * u2s * v2s**2 * u1s + v2s**3 * u1s**3)
    P3_ie = 1 - 3 * v1s * v2s**2 * v3s + 3 * v1s**2 * v2s**3 * v3s - v1s**3 * v2s**3 * v3s
    assert sp.simplify(P3_7sub - P3_ie) == 0
    assert sp.simplify(sp.diff(P3_ie, r1s) - 3 * v1s * v2s**2 * v3s * ((1 - v2s) + v2s * (1 - v1s)**2)) == 0
    assert sp.simplify(sp.diff(P3_ie, r2s) - 3 * v1s * v2s**2 * v3s * (2 * (1 - v2s) + v2s * (1 - v1s) * (2 - v1s))) == 0
    assert sp.simplify(sp.diff(P3_ie, r3s) - v1s * v2s**2 * v3s * (3 * (1 - v1s * v2s) + v1s**2 * v2s)) == 0

    # 1h. Exact singularity-free 1D Jacobian pushforward identity for Michaelis-Menten M2b:
    # For a(n; K) = (ln(n/q0) - (r_max/mu)*ln((1 - n/K)/(1 - q0/K))) / (r_max - mu),
    # changing variable to u = -ln(1 - n/K) (so K(u) = n / (1 - e^{-u})) cancels both n and e^{-u}:
    #   |da/dn| * |dK/du| = (1 + (r_max/mu - 1)*(1 - e^{-u})) / ((r_max - mu)*(1 - e^{-u})^2).
    n_s, K_s, q0_s, rm_s, u_s = sp.symbols("n_s K_s q0_s rm_s u_s", positive=True)
    br_s = rm_s / mu
    a_mm = (sp.log(n_s / q0_s) - br_s * sp.log((1 - n_s / K_s) / (1 - q0_s / K_s))) / (rm_s - mu)
    da_dn_mm = sp.diff(a_mm, n_s)
    K_u = n_s / (1 - sp.exp(-u_s))
    jac_mm = da_dn_mm.subs(K_s, K_u) * (-sp.diff(K_u, u_s))
    jac_mm_exp = (1 + (br_s - 1) * (1 - sp.exp(-u_s))) / ((rm_s - mu) * (1 - sp.exp(-u_s)) ** 2)
    assert sp.simplify((jac_mm - jac_mm_exp).rewrite(sp.exp)) == 0

    return {
        "ode_residual": "0 (exact)",
        "F_crit": str(F_crit),
        "rho_crit": str(rho_crit),
        "m1": str(m1_exp),
        "m2": str(m2_exp),
        "m3": str(m3_exp),
        "m4": str(m4_exp),
        "bdi_transient_pgf_verified": True,
        "subsampling_nb_invariance_verified": True,
        "steady_state_limits_PMC8891377_eLife49900_verified": True,
        "multinomial_3split_moments_verified": True,
        "multivariate_hypergeometric_3split_verified": True,
        "campbell_repeated_immigration_verified": True,
        "repeated_immigration_counterexample_Pc_seq": int(pc_seq_counter),
        "repeated_immigration_counterexample_Pc_lineage": int(pc_lin_counter),
        "compound_poisson_I3_monotonicity_verified": True,
        "m2b_1d_jacobian_cancellation_verified": True,
    }


def verify_master_equation_and_mpmath():
    """
    Step 2: Direct numerical check of time-inhomogeneous BDI master equation vs
    exact Kendall PGF formula (mpmath 50-digit) and convergence in K_max & rtol.
    Test a non-trivial time-varying subcritical schedule:
      mu(t) = mu0 + mu1 * exp(-t / tau_c)
      r(t)  = mu(t) * (0.6 + 0.35 * sin(0.3 * t)^2)  <= mu(t)
    """
    mp.mp.dps = 50
    T = 35.0
    mu0, mu1, tau_c = 0.15, 0.35, 5.0

    def mu_fn(t):
        return mu0 + mu1 * math.exp(-t / tau_c)

    def r_fn(t):
        return mu_fn(t) * (0.6 + 0.35 * math.sin(0.3 * t) ** 2)

    # Exact cumulative hazard M(T) = int_0^T mu(t) dt
    M_T = mu0 * T + mu1 * tau_c * (1.0 - math.exp(-T / tau_c))

    # Compute exact Kendall A(0, T), B(0, T) via high-accuracy quadrature
    def lam_interval(a, b):
        val, _ = quad(lambda u: mu_fn(u) - r_fn(u), a, b, epsabs=1e-13, epsrel=1e-13)
        return val

    Lam_0T = lam_interval(0.0, T)
    A_0T = math.exp(Lam_0T)
    J_0T, _ = quad(
        lambda s: r_fn(s) * math.exp(-lam_interval(s, T)),
        0.0,
        T,
        epsabs=1e-12,
        epsrel=1e-12,
    )
    rho_exact = J_0T / (1.0 + J_0T)
    rho_bound = M_T / (1.0 + M_T)
    s_0T = 1.0 / A_0T

    # Check exact distribution for q = 1 and q = 5 against direct master-equation ODE!
    def p_kendall_q(k_max, q_val, s_val, J_val):
        # Extract coefficients of [F(z)]^q via 50-digit mpmath Taylor/FFT or exact recursion
        # F(z) = p0 + (1-p0)*(1-rho)*z/(1-rho*z), where 1-p0 = s/(1+J), rho = J/(1+J)
        mp_s = mp.mpf(s_val)
        mp_J = mp.mpf(J_val)
        mp_rho = mp_J / (1 + mp_J)
        mp_p0 = 1 - mp_s / (1 + mp_J)
        p1 = [mp.mpf(0)] * (k_max + 1)
        p1[0] = mp_p0
        c = (mp_s / (1 + mp_J)) * (1 - mp_rho)
        for k in range(1, k_max + 1):
            p1[k] = c * (mp_rho ** (k - 1))
        # Convolve q_val times exactly in mpmath
        pq = list(p1)
        for _ in range(q_val - 1):
            nxt = [mp.mpf(0)] * (k_max + 1)
            for i in range(k_max + 1):
                if pq[i] == 0:
                    continue
                for j in range(k_max + 1 - i):
                    nxt[i + j] += pq[i] * p1[j]
            pq = nxt
        return np.array([float(x) for x in pq])

    conv_rows = []
    for q_val in [1, 5]:
        for K_max, rtol in [(80, 1e-8), (160, 1e-10), (320, 1e-12)]:
            def rhs(t, P):
                rt = r_fn(t)
                mt = mu_fn(t)
                dP = np.zeros_like(P)
                ks = np.arange(K_max + 1, dtype=float)
                dP[0] = mt * P[1]
                dP[1:-1] = (
                    rt * ks[:-2] * P[:-2]
                    + mt * ks[2:] * P[2:]
                    - (rt + mt) * ks[1:-1] * P[1:-1]
                )
                dP[-1] = rt * (K_max - 1) * P[-2] - (rt + mt) * K_max * P[-1]
                return dP

            P0 = np.zeros(K_max + 1)
            P0[q_val] = 1.0
            sol = solve_ivp(rhs, (0.0, T), P0, method="DOP853", rtol=rtol, atol=rtol * 1e-3)
            P_ode = sol.y[:, -1]
            P_exact = p_kendall_q(K_max, q_val, s_0T, J_0T)
            linf = float(np.max(np.abs(P_ode - P_exact)))
            # Compute factorial moments from ODE vs analytical formulas
            ks = np.arange(K_max + 1, dtype=float)
            m1_ode = float(np.sum(ks * P_ode))
            m2_ode = float(np.sum(ks * (ks - 1) * P_ode))
            m3_ode = float(np.sum(ks * (ks - 1) * (ks - 2) * P_ode))
            m1_ex = q_val * s_0T
            m2_ex = q_val * s_0T * ((q_val - 1) * s_0T + 2 * J_0T)
            m3_ex = q_val * s_0T * (
                (q_val - 1) * (q_val - 2) * s_0T**2 + 6 * (q_val - 1) * s_0T * J_0T + 6 * J_0T**2
            )
            m3_bnd = m1_ex * ((q_val - 1) * (q_val - 2) + 6 * (q_val - 1) * M_T + 6 * M_T**2)
            conv_rows.append({
                "q": q_val,
                "K_max": K_max,
                "rtol": rtol,
                "Linf_err": linf,
                "m3_rel_err": abs(m3_ode - m3_ex) / max(m3_ex, 1e-30),
                "m3_exact": m3_ex,
                "m3_upper_bound": m3_bnd,
                "bound_holds": bool(m3_ex <= m3_bnd and rho_exact <= rho_bound),
            })

    return {
        "T": T,
        "M_T": M_T,
        "J_0T": J_0T,
        "rho_exact": rho_exact,
        "rho_bound": rho_bound,
        "convergence_table": conv_rows,
    }


def analyze_pmc8891377_relaxation():
    """
    Step 3: Exact relaxation time T_eq = 1 / (mu_phys - r_max_phys) of Dessalles et al.
    (2022, PMC8891377) Eq. 14 steady-state heterogeneous BDI model, and exact comparison
    of steady-state (T -> oo) vs finite-age (T = 35 yr and T = 80 yr) sampled cell
    fractions f_k^s (Eq. 19) across:
      - All four representative best-fit curves in PMC8891377 Fig. 9 (caption: eta=1e-4,
        lambda=1e-3, alpha_bar=2e-5/6e-5/1e-4/1.4e-4 with w=0.09/0.30/0.53/0.76);
      - Full-width w=1 benchmark at lambda/alpha_bar=10 (motivated by Figs. 6D-F & 7B,
        distinct from Fig. 9's w~0.53), plus Fig. 4B (L=8, w=1) and Fig. 4C (L=80);
      - Exact finite-alpha Negative Binomial check (Eq. 11/19 without alpha/r -> 0),
        quadrature convergence (n_quad=200, 400, 800), 50-digit mpmath verification,
        and Fig. 8B-C sampling-fraction (eta=1e-5, 1e-6) sensitivity.
    """
    # In PMC8891377 Eq. 6 & Eq. 14 (uniform box pi_r(r|w) = 1/w on [1/2 - w/2, 1/2 + w/2],
    # r_max = (1 + w)/2):
    #   lambda / alpha_bar = (1/w) * ln((mu* - r_max + w) / (mu* - r_max))
    # => mu* - r_max = w / (exp(w * lambda / alpha_bar) - 1).
    # Mapping dimensionless mu* to physical death rate mu_phys:
    #   Delta_phys = mu_phys - r_max_phys = mu_phys * (mu* - r_max) / mu*
    #   T_eq = 1 / Delta_phys = mu* / (mu_phys * (mu* - r_max)).
    mp.mp.dps = 60
    rows = []
    for mu_phys in [0.15, 0.20, 0.30]:
        for w in [0.09, 0.2, 0.30, 0.53, 0.76, 1.0]:
            for ratio_L in [2.0, 5.0, 1000.0 / 140.0, 8.0, 10.0, 1000.0 / 60.0, 20.0, 50.0, 80.0]:
                r_max = mp.mpf("0.5") * (1 + mp.mpf(w))
                gap_dimless = mp.mpf(w) / (mp.exp(mp.mpf(w) * mp.mpf(ratio_L)) - 1)
                mu_star = r_max + gap_dimless
                delta_phys = mp.mpf(mu_phys) * gap_dimless / mu_star
                t_eq_yr = 1 / delta_phys
                n_scale_ss = mu_star / gap_dimless
                n_scale_35 = 1 + mp.mpf(mu_phys) * 35
                rows.append({
                    "mu_phys_yr": mu_phys,
                    "w": w,
                    "lambda_over_alpha": float(ratio_L),
                    "dimless_gap": float(gap_dimless),
                    "T_eq_years": float(t_eq_yr),
                    "log10_T_eq_years": float(mp.log10(t_eq_yr)),
                    "steady_state_top_clone_scale": float(n_scale_ss),
                    "finite_age_35yr_max_scale": float(n_scale_35),
                })

    def compute_fk_s(L, w, eta, mu_phys, T_yr=None, n_quad=400, max_k=10):
        """Cancellation-free quadrature for PMC8891377 Eq. 19 (alpha/r << 1 limit).
        Uses split log-spaced u-quadrature (split at u_trans = ln(eta/gap)) for steady
        state (T_yr=None) and direct r-quadrature for finite T_yr (smooth integrand in r),
        achieving <1e-12 accuracy even at gap ~ 1e-35."""
        mp.mp.dps = 60
        w_m = mp.mpf(w)
        L_m = mp.mpf(L)
        r_min_m = mp.mpf("0.5") * (1 - w_m)
        r_max_m = mp.mpf("0.5") * (1 + w_m)
        gap_m = w_m / (mp.exp(w_m * L_m) - 1)
        mu_star_m = r_max_m + gap_m
        R_scale = float(mp.mpf(mu_phys) / mu_star_m)
        gap = float(gap_m)
        mu_star = float(mu_star_m)
        r_min = float(r_min_m)
        r_max = float(r_max_m)
        ks = np.arange(1, max_k + 1)

        if T_yr is None:
            # Steady state: split u = ln((mu* - r)/gap) in [0, u_max] at transition u_trans = ln(eta/gap)
            u_max = float(mp.log((gap_m + w_m) / gap_m))
            u_trans = float(mp.log(mp.mpf(eta) / gap_m))
            intervals = [(0.0, u_max)]
            if 0.0 < u_trans < u_max:
                intervals = [(0.0, u_trans), (u_trans, u_max)]
            xs, ws = np.polynomial.legendre.leggauss(n_quad)
            num = np.zeros(max_k)
            denom = 0.0
            for a_u, b_u in intervals:
                us = 0.5 * (b_u - a_u) * xs + 0.5 * (b_u + a_u)
                dus = 0.5 * (b_u - a_u) * ws
                diffs = gap * np.exp(us)
                rs = r_min + (gap + w) * (-np.expm1(us - u_max))
                weights = (diffs / w) * dus
                one_m_rho = diffs / mu_star
                rhos = rs / mu_star
                denom_s = one_m_rho + eta * rhos
                rho_s = eta * rhos / denom_s
                rho_s_over_r = (eta / mu_star) / denom_s
                for idx, k in enumerate(ks):
                    num[idx] += np.sum(weights * rho_s_over_r * (rho_s ** (k - 1)))
                denom += np.sum(weights * (eta / diffs))
            return (num / denom).tolist()
        else:
            # Finite age T_yr: integrand is smooth in r across [r_min, r_max]
            xs, ws = np.polynomial.legendre.leggauss(n_quad)
            rs = 0.5 * (r_max - r_min) * xs + 0.5 * (r_max + r_min)
            weights = 0.5 * ws  # dr / w
            diffs = (r_max - rs) + gap
            x_t = R_scale * diffs * T_yr
            one_m_ex = -np.expm1(-np.minimum(x_t, 700.0))
            denom_rho = diffs + rs * one_m_ex
            rho_over_r = one_m_ex / denom_rho
            one_m_rho = diffs / denom_rho
            rhos = rs * rho_over_r
            denom_s = one_m_rho + eta * rhos
            rho_s = eta * rhos / denom_s
            rho_s_over_r = eta * rho_over_r / denom_s
            num = np.array([np.sum(weights * rho_s_over_r * (rho_s ** (k - 1))) for k in ks])
            denom = np.sum(weights * eta * rho_over_r / one_m_rho)
            return (num / denom).tolist()

    def compute_fk_s_exact_alpha(L, w, alpha_bar, eta, mu_phys, T_yr=None, n_quad=400, max_k=6):
        """Exact finite-alpha Negative Binomial Eq. 11/19 (no alpha/r -> 0 approximation)."""
        mp.mp.dps = 60
        w_m = mp.mpf(w)
        L_m = mp.mpf(L)
        r_min = 0.5 * (1.0 - w)
        r_max = 0.5 * (1.0 + w)
        gap_m = w_m / (mp.exp(w_m * L_m) - 1)
        mu_star_m = mp.mpf(r_max) + gap_m
        gap = float(gap_m)
        mu_star = float(mu_star_m)
        R_scale = float(mp.mpf(mu_phys) / mu_star_m)
        ks = np.arange(1, max_k + 1)

        xs, ws = np.polynomial.legendre.leggauss(n_quad)
        if T_yr is None:
            u_max = float(mp.log((gap_m + w_m) / gap_m))
            us = 0.5 * u_max * (xs + 1.0)
            dus = 0.5 * u_max * ws
            diffs = gap * np.exp(us)
            rs = r_min + (gap + w) * (-np.expm1(us - u_max))
            weights = (diffs / w) * dus
            rhos = rs / mu_star
            one_m_rho = diffs / mu_star
        else:
            rs = 0.5 * (r_max - r_min) * xs + 0.5 * (r_max + r_min)
            weights = 0.5 * ws
            diffs = (r_max - rs) + gap
            x_t = R_scale * diffs * T_yr
            one_m_ex = -np.expm1(-np.minimum(x_t, 700.0))
            denom_rho = diffs + rs * one_m_ex
            rhos = rs * one_m_ex / denom_rho
            one_m_rho = diffs / denom_rho

        denom_s = one_m_rho + eta * rhos
        rho_s = eta * rhos / denom_s
        one_m_rho_s = one_m_rho / denom_s
        a = alpha_bar / np.maximum(rs, 1e-300)
        num = np.zeros(max_k)
        for idx, k in enumerate(ks):
            log_pk = (
                gammaln(a + k) - gammaln(a) - gammaln(k + 1)
                + a * np.log(one_m_rho_s) + k * np.log(rho_s)
            )
            num[idx] = np.sum(weights * k * np.exp(log_pk))
        denom = np.sum(weights * a * rho_s / one_m_rho_s)
        return (num / denom).tolist()

    def mpmath_verify_ss(L, w, eta, max_k=5):
        """50-digit mpmath ground-truth check of steady-state f_k^s."""
        mp.mp.dps = 50
        w_m, L_m, eta_m = mp.mpf(w), mp.mpf(L), mp.mpf(eta)
        r_max_m = mp.mpf("0.5") * (1 + w_m)
        gap_m = w_m / (mp.exp(w_m * L_m) - 1)
        mu_star_m = r_max_m + gap_m
        u_max_m = mp.log((gap_m + w_m) / gap_m)
        denom_exact = eta_m * L_m
        out = []
        for k in range(1, max_k + 1):
            def integrand(u):
                diffs = gap_m * mp.exp(u)
                r = mp.mpf("0.5") * (1 - w_m) + (gap_m + w_m) * (1 - mp.exp(u - u_max_m))
                rho = r / mu_star_m
                one_m_rho = diffs / mu_star_m
                denom_s = one_m_rho + eta_m * rho
                rho_s = eta_m * rho / denom_s
                rho_s_over_r = (eta_m / mu_star_m) / denom_s
                return (diffs / w_m) * rho_s_over_r * (rho_s ** (k - 1))
            out.append(float(mp.quad(integrand, [0, u_max_m]) / denom_exact))
        return out

    # All four PMC8891377 Fig. 9 best-fit dashed curves (lambda=1e-3, eta=1e-4)
    # plus clearly labeled full-width w=1 benchmark and Fig. 4B/4C reference curves.
    curve_specs = [
        ("fig9_red_a2e-5_w0.09", "PMC8891377 Fig. 9 red (literal caption, alpha_bar=2e-5)", 50.0, 0.09, 2e-5),
        ("fig9_green_a6e-5_w0.30", "PMC8891377 Fig. 9 green (literal caption, alpha_bar=6e-5)", 1000.0 / 60.0, 0.30, 6e-5),
        ("fig9_blue_a1e-4_w0.53", "PMC8891377 Fig. 9 blue (literal caption, alpha_bar=1e-4)", 10.0, 0.53, 1e-4),
        ("fig9_black_a1.4e-4_w0.76", "PMC8891377 Fig. 9 black (literal caption, alpha_bar=1.4e-4)", 1000.0 / 140.0, 0.76, 1.4e-4),
        ("benchmark_full_width_L10_w1", "PMC8891377 Figs. 6D/7B full-width H-min (w=1, L=10; distinct from Fig. 9 caption)", 10.0, 1.0, 1e-4),
        ("fig7C_w0.53_L18.5", "PMC8891377 Fig. 7C H-min at w=0.53 (L=18.5, matching Fig. 9 plotted curve)", 18.5, 0.53, 1e-4),
        ("fig4B_L8_w1", "PMC8891377 Fig. 4B (full width, L=8, w=1)", 8.0, 1.0, 1e-3),
        ("fig4C_L80_w0.2", "PMC8891377 Fig. 4C (L=80, w=0.2)", 80.0, 0.2, 1e-4),
        ("fig4C_L80_w1", "PMC8891377 Fig. 4C (L=80, w=1)", 80.0, 1.0, 1e-4),
    ]

    eta_fig9 = 1e-4
    curve_results = {}
    for key, label, L_val, w_val, a_val in curve_specs:
        mp.mp.dps = 60
        r_max_m = mp.mpf("0.5") * (1 + mp.mpf(w_val))
        gap_m = mp.mpf(w_val) / (mp.exp(mp.mpf(w_val) * mp.mpf(L_val)) - 1)
        mu_star_m = r_max_m + gap_m
        ss_n200 = compute_fk_s(L_val, w_val, eta_fig9, 0.20, T_yr=None, n_quad=200)
        ss_n400 = compute_fk_s(L_val, w_val, eta_fig9, 0.20, T_yr=None, n_quad=400)
        ss_n800 = compute_fk_s(L_val, w_val, eta_fig9, 0.20, T_yr=None, n_quad=800)
        ss_arr = np.array(ss_n800)

        entry = {
            "label": label,
            "L": L_val,
            "w": w_val,
            "alpha_bar": a_val,
            "eta": eta_fig9,
            "w_times_L": w_val * L_val,
            "dimless_gap": float(gap_m),
            "mu_star": float(mu_star_m),
            "steady_state_top_clone_scale": float(mu_star_m / gap_m),
            "steady_state_n200": ss_n200,
            "steady_state_n400": ss_n400,
            "steady_state_n800": ss_n800,
            "quad_rel_diff_400_vs_800_k1_5": float(np.max(np.abs(np.array(ss_n400[:5]) - ss_arr[:5]) / ss_arr[:5])),
            "by_mu_phys": {},
        }
        # Exact finite-alpha NB verification (for curves where w < 1 or L <= 10)
        if L_val <= 50.0:
            ss_ex = np.array(compute_fk_s_exact_alpha(L_val, w_val, a_val, eta_fig9, 0.20, T_yr=None, n_quad=400))
            t35_ex = np.array(compute_fk_s_exact_alpha(L_val, w_val, a_val, eta_fig9, 0.20, T_yr=35.0, n_quad=400))
            t35_sm = np.array(compute_fk_s(L_val, w_val, eta_fig9, 0.20, T_yr=35.0, n_quad=400))[:6]
            entry["exact_alpha_nb_max_rel_diff_ss_k1_5"] = float(np.max(np.abs(ss_ex[:5] - ss_arr[:5]) / ss_ex[:5]))
            entry["exact_alpha_nb_max_rel_diff_35yr_k1_5"] = float(np.max(np.abs(t35_ex[:5] - t35_sm[:5]) / t35_ex[:5]))

        for mu_p in [0.15, 0.20]:
            teq = float(mu_star_m / (mp.mpf(mu_p) * gap_m))
            f35 = np.array(compute_fk_s(L_val, w_val, eta_fig9, mu_p, T_yr=35.0, n_quad=800))
            f80 = np.array(compute_fk_s(L_val, w_val, eta_fig9, mu_p, T_yr=80.0, n_quad=800))
            entry["by_mu_phys"][f"{mu_p:.2f}"] = {
                "T_eq_years": teq,
                "finite_age_35yr_max_scale": 1.0 + mu_p * 35.0,
                "finite_age_35yr_n800": f35.tolist(),
                "finite_age_80yr_n800": f80.tolist(),
                "collapse_35yr_k1_5": (ss_arr[:5] / f35[:5]).tolist(),
                "collapse_80yr_k1_5": (ss_arr[:5] / f80[:5]).tolist(),
            }
        curve_results[key] = entry

    # 50-digit mpmath verification on representative curves (including extreme gap=1.8e-35)
    mpmath_checks = {}
    for key in ["fig9_blue_a1e-4_w0.53", "benchmark_full_width_L10_w1", "fig4C_L80_w1"]:
        c = curve_results[key]
        mp_ss = np.array(mpmath_verify_ss(c["L"], c["w"], eta_fig9, max_k=5))
        q_ss = np.array(c["steady_state_n800"][:5])
        max_rel = float(np.max(np.abs(q_ss - mp_ss) / mp_ss))
        assert max_rel < 1e-11, f"mpmath mismatch on {key}: {max_rel}"
        mpmath_checks[key] = {"mpmath_ss_k1_5": mp_ss.tolist(), "max_rel_err": max_rel}

    # Exact OLGA-heterogeneous alpha_j check (PMC8891377 Eq. 16-18, N* = 1e9) for Fig. 9 blue:
    # Confirms that averaging over OLGA beta immigration heterogeneity pi_alpha(alpha | alpha_bar)
    # agrees with uniform alpha = alpha_bar to <5e-4 and leaves collapse factors unchanged.
    olga_bins = np.load(os.path.join(DATA_DIR, "olga_pgen_bins.npz"))
    b_w = olga_bins["beta_weights"]
    b_mask = b_w > 0
    b_pc = (10.0 ** olga_bins["beta_centers"][b_mask]) / float(olga_bins["beta_p_prod"][0])
    b_lam = 1e9 * b_pc
    b_seen = -np.expm1(-np.minimum(b_lam, 700.0))
    b_seq_dens = (b_w[b_mask] / b_pc) * b_seen
    b_seq_prob = b_seq_dens / np.sum(b_seq_dens)
    b_j_eff = b_lam / np.maximum(b_seen, 1e-300)
    b_mean_j = float(np.sum(b_seq_prob * b_j_eff))
    b_alpha_bins = 1e-4 * (b_j_eff / b_mean_j)

    def compute_fk_eq18_olga(L_v, w_v, a_vals, a_probs, eta_v, mu_p, T_yr=None, n_quad=300, max_k=5):
        r_min_v, r_max_v = 0.5 * (1.0 - w_v), 0.5 * (1.0 + w_v)
        gap_v = w_v / (math.exp(w_v * L_v) - 1.0)
        mu_s_v = r_max_v + gap_v
        R_sc = mu_p / mu_s_v
        xs_v, ws_v = np.polynomial.legendre.leggauss(n_quad)
        if T_yr is None:
            u_m = math.log((gap_v + w_v) / gap_v)
            us_v = 0.5 * u_m * (xs_v + 1.0)
            diffs_v = gap_v * np.exp(us_v)
            rs_v = r_min_v + (gap_v + w_v) * (-np.expm1(us_v - u_m))
            w_r = (diffs_v / w_v) * (0.5 * u_m * ws_v)
            rhos_v = rs_v / mu_s_v
            one_m_rho_v = diffs_v / mu_s_v
        else:
            rs_v = 0.5 * (r_max_v - r_min_v) * xs_v + 0.5 * (r_max_v + r_min_v)
            w_r = 0.5 * ws_v
            diffs_v = (r_max_v - rs_v) + gap_v
            one_m_ex = -np.expm1(-np.minimum(R_sc * diffs_v * T_yr, 700.0))
            den_r = diffs_v + rs_v * one_m_ex
            rhos_v = rs_v * one_m_ex / den_r
            one_m_rho_v = diffs_v / den_r
        den_s = one_m_rho_v + eta_v * rhos_v
        rho_s_v = eta_v * rhos_v / den_s
        one_m_rs_v = one_m_rho_v / den_s
        A = a_vals[:, None] / rs_v[None, :]
        W = a_probs[:, None] * w_r[None, :]
        denom_v = np.sum(W * A * (rho_s_v / one_m_rs_v)[None, :])
        num_v = np.zeros(max_k)
        l1m = np.log(one_m_rs_v)[None, :]
        lrs = np.log(rho_s_v)[None, :]
        for idx, kv in enumerate(range(1, max_k + 1)):
            num_v[idx] = np.sum(W * kv * np.exp(gammaln(A + kv) - gammaln(A) - gammaln(kv + 1) + A * l1m + kv * lrs))
        return num_v / denom_v

    olga_ss = compute_fk_eq18_olga(10.0, 0.53, b_alpha_bins, b_seq_prob, eta_fig9, 0.20, None)
    olga_35 = compute_fk_eq18_olga(10.0, 0.53, b_alpha_bins, b_seq_prob, eta_fig9, 0.20, 35.0)
    unif_ss = np.array(curve_results["fig9_blue_a1e-4_w0.53"]["steady_state_n800"][:5])
    unif_35 = np.array(curve_results["fig9_blue_a1e-4_w0.53"]["by_mu_phys"]["0.20"]["finite_age_35yr_n800"][:5])
    olga_eq18_check = {
        "L": 10.0,
        "w": 0.53,
        "alpha_bar": 1e-4,
        "eta": eta_fig9,
        "mu_phys": 0.20,
        "olga_ss_k1_5": olga_ss.tolist(),
        "olga_35yr_k1_5": olga_35.tolist(),
        "olga_collapse_35yr_k1_5": (olga_ss / olga_35).tolist(),
        "max_rel_diff_vs_small_alpha_ss": float(np.max(np.abs(olga_ss - unif_ss) / unif_ss)),
        "max_rel_diff_vs_small_alpha_35yr": float(np.max(np.abs(olga_35 - unif_35) / unif_35)),
    }

    # Sampling-fraction sensitivity (Fig. 8A-C: eta = 1e-4, 1e-5, 1e-6) holding L=10:
    # Find w that reproduces Fig. 9 blue's steady-state f_2^s = 5.170e-3 at smaller eta.
    f2_target = curve_results["fig9_blue_a1e-4_w0.53"]["steady_state_n800"][1]
    eta_sensitivity = []
    for eta_val in [1e-4, 1e-5, 1e-6]:
        f2_at_w1 = compute_fk_s(10.0, 1.0, eta_val, 0.20, T_yr=None, n_quad=400)[1]
        if f2_at_w1 >= f2_target:
            w_req = float(brentq(lambda ww: compute_fk_s(10.0, ww, eta_val, 0.20, T_yr=None, n_quad=400)[1] - f2_target, 0.05, 1.0))
            mp.mp.dps = 60
            r_max_m = mp.mpf("0.5") * (1 + mp.mpf(w_req))
            gap_m = mp.mpf(w_req) / (mp.exp(mp.mpf(w_req) * 10) - 1)
            mu_star_m = r_max_m + gap_m
            ss_v = np.array(compute_fk_s(10.0, w_req, eta_val, 0.20, T_yr=None, n_quad=600))
            f35_02 = np.array(compute_fk_s(10.0, w_req, eta_val, 0.20, T_yr=35.0, n_quad=600))
            eta_sensitivity.append({
                "eta": eta_val,
                "L": 10.0,
                "matching_w": w_req,
                "T_eq_mu015_yr": float(mu_star_m / (mp.mpf("0.15") * gap_m)),
                "T_eq_mu020_yr": float(mu_star_m / (mp.mpf("0.20") * gap_m)),
                "collapse_35yr_mu020_k2_3_5": [float(ss_v[1] / f35_02[1]), float(ss_v[2] / f35_02[2]), float(ss_v[4] / f35_02[4])],
            })
        else:
            # At eta=1e-6, even w=1 at L=10 falls short; solve for minimal L at w=1!
            L_req = float(brentq(lambda LL: compute_fk_s(LL, 1.0, eta_val, 0.20, T_yr=None, n_quad=400)[1] - f2_target, 10.0, 20.0))
            mp.mp.dps = 60
            gap_m = mp.mpf(1) / (mp.exp(mp.mpf(L_req)) - 1)
            mu_star_m = mp.mpf(1) + gap_m
            ss_v = np.array(compute_fk_s(L_req, 1.0, eta_val, 0.20, T_yr=None, n_quad=600))
            f35_02 = np.array(compute_fk_s(L_req, 1.0, eta_val, 0.20, T_yr=35.0, n_quad=600))
            eta_sensitivity.append({
                "eta": eta_val,
                "L": 10.0,
                "matching_w": None,
                "note": f"w=1 at L=10 yields f2_s={f2_at_w1:.3e} < {f2_target:.3e}; requires L={L_req:.2f} at w=1",
                "required_L_at_w1": L_req,
                "T_eq_mu015_yr_at_req_L": float(mu_star_m / (mp.mpf("0.15") * gap_m)),
                "T_eq_mu020_yr_at_req_L": float(mu_star_m / (mp.mpf("0.20") * gap_m)),
                "collapse_35yr_mu020_k2_3_5": [float(ss_v[1] / f35_02[1]), float(ss_v[2] / f35_02[2]), float(ss_v[4] / f35_02[4])],
            })

    # Full nonlinear dynamically-regulated mu(N(t)) transient check (PMC8891377 Eq. 2 + exact
    # time-inhomogeneous Kendall PGF): tests whether allowing mu(N(t)) to drop transiently below
    # r_max (either strictly constant N(t)=N* from singletons or starting from empty neonatal pool
    # N(0)=0 with mu(N)=mu* (N/N*)^gamma, gamma=1,2) rescues Fig. 9 at T = 35 yr.
    def solve_nonlinear_regulated(L_s, w_s, mode, eta_v=1e-4, mu_p=0.20, T_yr=35.0, n_r=120, n_t=600):
        r_min_v, r_max_v = 0.5 * (1.0 - w_s), 0.5 * (1.0 + w_s)
        gap_v = w_s / (math.exp(w_s * L_s) - 1.0)
        mu_s_v = r_max_v + gap_v
        R_sc = mu_p / mu_s_v
        tau_end = R_sc * T_yr
        xs_r, ws_r = np.polynomial.legendre.leggauss(n_r)
        rs_v = 0.5 * (r_max_v - r_min_v) * xs_r + 0.5 * (r_max_v + r_min_v)
        wr_v = 0.5 * ws_r
        ss_ref = np.array(compute_fk_s(L_s, w_s, eta_v, mu_p, T_yr=None, n_quad=600, max_k=5))
        if mode == "const_N_from_singletons":
            mu_fn = lambda tau, y: (1.0 + np.sum(wr_v * rs_v * y)) / np.sum(wr_v * y)
            y0 = np.full(n_r, L_s)
        elif mode == "linear_mu_from_empty":
            mu_fn = lambda tau, y: mu_s_v * (np.sum(wr_v * y) / L_s)
            y0 = np.zeros(n_r)
        elif mode == "quad_mu_from_empty":
            mu_fn = lambda tau, y: mu_s_v * ((np.sum(wr_v * y) / L_s) ** 2)
            y0 = np.zeros(n_r)
        sol = solve_ivp(lambda tau, y: 1.0 + (rs_v - mu_fn(tau, y)) * y, (0.0, tau_end), y0, method="Radau", rtol=1e-10, atol=1e-12, dense_output=True)
        ts = np.linspace(0.0, tau_end, n_t + 1)
        dt = tau_end / n_t
        mus = np.array([mu_fn(t, sol.sol(t)) for t in ts])
        M_rem = np.zeros(n_t + 1)
        M_rem[:-1] = np.cumsum((0.5 * (mus[:-1] + mus[1:]) * dt)[::-1])[::-1]
        Lam = M_rem[None, :] - rs_v[:, None] * (tau_end - ts)[None, :]
        s_mat = np.exp(-Lam)
        J_mat = np.zeros_like(s_mat)
        J_mat[:, :-1] = rs_v[:, None] * np.cumsum((0.5 * (s_mat[:, :-1] + s_mat[:, 1:]) * dt)[:, ::-1], axis=1)[:, ::-1]
        p_mat = (eta_v * J_mat) / (1.0 + eta_v * J_mat)
        coeff_mat = (eta_v * s_mat) / ((1.0 + eta_v * J_mat) ** 2)
        w_t = np.full(n_t + 1, dt)
        w_t[0] *= 0.5
        w_t[-1] *= 0.5
        if mode == "const_N_from_singletons":
            w_t[0] += L_s
        num = np.array([float(np.sum(wr_v * np.sum((kv * coeff_mat * (p_mat ** (kv - 1))) * w_t[None, :], axis=1))) for kv in range(1, 6)])
        den = float(np.sum(wr_v * np.sum((eta_v * s_mat) * w_t[None, :], axis=1)))
        fk = num / den
        return {
            "mode": mode,
            "L_end_over_Lstar": float(np.sum(wr_v * sol.sol(tau_end)) / L_s),
            "mu_min": float(np.min(mus)),
            "mu_end": float(mus[-1]),
            "mu_star": mu_s_v,
            "r_max": r_max_v,
            "max_supercritical_growth_factor": float(np.max(s_mat)),
            "max_J": float(np.max(J_mat)),
            "fk_35yr_k1_5": fk.tolist(),
            "collapse_35yr_k1_5": (ss_ref / fk).tolist(),
        }

    nonlinear_regulated_checks = {}
    for c_key, L_c, w_c in [
        ("fig9_red_L50_w0.09", 50.0, 0.09),
        ("fig9_green_L16.67_w0.30", 1000.0 / 60.0, 0.30),
        ("fig9_blue_L10_w0.53", 10.0, 0.53),
        ("fig9_black_L7.14_w0.76", 1000.0 / 140.0, 0.76),
        ("fig6D_7B_L10_w1.0", 10.0, 1.0),
    ]:
        nonlinear_regulated_checks[c_key] = {}
        for mu_p in [0.15, 0.20]:
            nonlinear_regulated_checks[c_key][f"mu_{mu_p:.2f}"] = [
                solve_nonlinear_regulated(L_c, w_c, m_name, eta_v=eta_fig9, mu_p=mu_p)
                for m_name in ["const_N_from_singletons", "linear_mu_from_empty", "quad_mu_from_empty"]
            ]
    nonlinear_grid_conv = [
        {
            "n_r": nr_v,
            "n_t": nt_v,
            "quad_mu_from_empty_col_k2_3_5": [
                solve_nonlinear_regulated(10.0, 0.53, "quad_mu_from_empty", n_r=nr_v, n_t=nt_v)["collapse_35yr_k1_5"][i]
                for i in (1, 2, 4)
            ],
        }
        for nr_v, nt_v in [(60, 300), (120, 600), (240, 1200)]
    ]

    # Independent direct Eq. 7 master-equation ODE cross-check of the nonlinear dynamically-regulated
    # mu(N(t)) transient (PMC8891377 Eq. 7 + binomial subsampling Eq. 10) on Fig. 9 blue (L=10, w=0.53).
    def verify_nonlinear_eq7_master_eq(L_s=10.0, w_s=0.53, eta_v=1e-4, mu_p=0.20, T_yr=35.0, n_r=24, K_max=650):
        r_min_v, r_max_v = 0.5 * (1.0 - w_s), 0.5 * (1.0 + w_s)
        gap_v = w_s / (math.exp(w_s * L_s) - 1.0)
        mu_s_v = r_max_v + gap_v
        tau_end = (mu_p / mu_s_v) * T_yr
        xs_r, ws_r = np.polynomial.legendre.leggauss(n_r)
        rs_v = 0.5 * (r_max_v - r_min_v) * xs_r + 0.5 * (r_max_v + r_min_v)
        wr_v = 0.5 * ws_r
        ns = np.arange(1, K_max + 1, dtype=float)
        B = np.zeros((5, K_max))
        for kv in range(1, 6):
            mask = ns >= kv
            nv = ns[mask]
            B[kv - 1, mask] = kv * np.exp(
                gammaln(nv + 1.0) - gammaln(kv + 1.0) - gammaln(nv - kv + 1.0)
                + kv * math.log(eta_v) + (nv - kv) * math.log1p(-eta_v)
            )
        checks = {}
        for mode in ["const_N_from_singletons", "quad_mu_from_empty"]:
            if mode == "const_N_from_singletons":
                mu_fn = lambda tau, y: (1.0 + np.sum(wr_v * rs_v * y)) / np.sum(wr_v * y)
                y0 = np.full(n_r, L_s)
            else:
                mu_fn = lambda tau, y: mu_s_v * ((np.sum(wr_v * y) / L_s) ** 2)
                y0 = np.zeros(n_r)
            sol_N = solve_ivp(lambda tau, y: 1.0 + (rs_v - mu_fn(tau, y)) * y, (0.0, tau_end), y0, method="Radau", rtol=1e-11, atol=1e-13, dense_output=True)
            fk_kendall = np.array(solve_nonlinear_regulated(L_s, w_s, mode, eta_v=eta_v, mu_p=mu_p, T_yr=T_yr, n_r=n_r, n_t=2400)["fk_35yr_k1_5"])
            num_me = np.zeros(5)
            den_me = 0.0
            for i_r, r_val in enumerate(rs_v):
                c0 = np.zeros(K_max)
                if mode == "const_N_from_singletons":
                    c0[0] = L_s
                def rhs(tau, c, rv=r_val):
                    mu_t = mu_fn(tau, sol_N.sol(tau))
                    dc = -(rv + mu_t) * ns * c
                    dc[0] += 1.0
                    dc[1:] += rv * ns[:-1] * c[:-1]
                    dc[:-1] += mu_t * ns[1:] * c[1:]
                    return dc
                def jac(tau, c, rv=r_val):
                    mu_t = mu_fn(tau, sol_N.sol(tau))
                    return sparse.diags([rv * ns[:-1], -(rv + mu_t) * ns, mu_t * ns[1:]], offsets=[-1, 0, 1], format="csc")
                sol_c = solve_ivp(rhs, (0.0, tau_end), c0, method="BDF", jac=jac, rtol=1e-9, atol=1e-13)
                c_end = sol_c.y[:, -1]
                num_me += wr_v[i_r] * (B @ c_end)
                den_me += wr_v[i_r] * eta_v * float(np.sum(ns * c_end))
            fk_me = num_me / den_me
            rel_err = np.abs(fk_me - fk_kendall) / fk_kendall
            max_rel = float(np.max(rel_err))
            assert max_rel < 1e-4, f"Nonlinear Eq. 7 master-eq mismatch on {mode}: {max_rel}"
            checks[mode] = {
                "n_r": n_r,
                "K_max": K_max,
                "fk_kendall_k1_5": fk_kendall.tolist(),
                "fk_master_eq7_k1_5": fk_me.tolist(),
                "rel_err_k1_5": rel_err.tolist(),
                "max_rel_err_k1_5": max_rel,
            }
        return checks

    nonlinear_eq7_crosscheck = verify_nonlinear_eq7_master_eq()

    # Universal distribution-free finite-age ceiling on PMC8891377 Eq. 19 f_k^s(T) in the
    # small-alpha (single-lineage) regime across ARBITRARY subcritical pi_r(r) on [0, mu]
    # and arbitrary lambda/alpha_bar > 0: since h_k(x) = (1-x)*x^(k-1) is strictly increasing
    # on (0, (k-1)/k] and rho_s(r, T) <= rho_s_max = eta*M/(1+eta*M) < 1/2 for all k >= 2,
    # f_k^s(T) <= (1 - rho_s_max) * rho_s_max^(k-1), attained sharply as pi_r -> delta(r - mu).
    x_s = sp.symbols("x_s", positive=True)
    k_s = sp.symbols("k_s", integer=True, positive=True)
    dh_dx = sp.factor(sp.diff((1 - x_s) * (x_s ** (k_s - 1)), x_s))
    for kv in (2, 3, 4, 5):
        assert sp.simplify(dh_dx.subs({k_s: kv, x_s: sp.Rational(1, 4)})) > 0
    universal_pi_r_ceilings = {}
    for mu_p in [0.15, 0.20]:
        for T_v in [35.0, 80.0]:
            M_v = mu_p * T_v
            rho_s_max = (eta_fig9 * M_v) / (1.0 + eta_fig9 * M_v)
            ceil_k = [(1.0 - rho_s_max) * (rho_s_max ** (kk - 1)) for kk in range(1, 6)]
            # Verify against all computed curves at this (mu_p, T_v)
            t_key = "finite_age_35yr_n800" if T_v == 35.0 else "finite_age_80yr_n800"
            for c_val in curve_results.values():
                fk_c = c_val["by_mu_phys"][f"{mu_p:.2f}"][t_key]
                for idx in range(1, 5):
                    assert fk_c[idx] <= ceil_k[idx] * (1.0 + 1e-12)
            universal_pi_r_ceilings[f"mu_{mu_p:.2f}_T_{int(T_v)}yr"] = {
                "eta": eta_fig9,
                "M_T": M_v,
                "rho_s_max": rho_s_max,
                "fk_upper_bound_k1_5": ceil_k,
            }

    # Keep top-level fk_comparison pointed to the true Fig. 9 blue curve (L=10, w=0.53)
    # and include full_width_w1 alongside for complete backward transparency.
    fk_comp = {
        "fig9_blue_L10_w0.53": curve_results["fig9_blue_a1e-4_w0.53"],
        "benchmark_full_width_L10_w1": curve_results["benchmark_full_width_L10_w1"],
    }
    return {
        "relaxation_table": rows,
        "fig9_and_benchmarks": curve_results,
        "universal_arbitrary_pi_r_ceilings": universal_pi_r_ceilings,
        "mpmath_verification": mpmath_checks,
        "olga_heterogeneous_alpha_eq18_check": olga_eq18_check,
        "nonlinear_regulated_mu_Nt_checks": nonlinear_regulated_checks,
        "nonlinear_regulated_grid_convergence": nonlinear_grid_conv,
        "nonlinear_eq7_master_eq_crosscheck": nonlinear_eq7_crosscheck,
        "eta_sensitivity_fig8": eta_sensitivity,
        "fk_comparison": fk_comp,
    }


def loophole_closure_bounds(exp1, exp2, supp1):
    """
    Step 4: Compute exact finite-age no-go bounds against eLife.49900 Exp. 2 data
    and PMC13322710 paired alpha-beta Pc, plus exact loophole closures:
    (a) 2H2O division-rate bound closing heterogeneous critical neutral drift;
    (b) Minimal thymic burst size q_min (uniform q and optimal 2-point mixture);
    (c) Memory-cell sorting contamination epsilon_mem before & after memory-overlap removal;
    (d) Sensitivity to eta_eff vs eta_FACS.
    """
    # Pool sizes from eLife.49900: N_CD4 = 7.5e10, N_CD8 = 2.5e10
    pool_N = {"CD4": 7.5e10, "CD8": 2.5e10}
    # From supp1 Exp 2 (Volunteer 3):
    # CD4 Naive-1,2,3: 3.23M cells each; UMIs alpha ~ 74755, 93198, 67859; UMIs beta ~ 141605, 147658, 141847
    # CD8 Naive-1,2,3: 1.67M cells each; UMIs alpha ~ 69854, 69151, 72281; UMIs beta ~ 140621, 146557, 135547
    exp2_meta = {}
    for ct in ["CD4", "CD8"]:
        subs = [r for r in supp1 if r["exp"] == 2 and r["celltype"] == ct and r["subset"].startswith("Naive")]
        cells_per_sub = subs[0]["cells_M"] * 1e6
        umis_a = np.mean([r["umis_a"] for r in subs])
        umis_b = np.mean([r["umis_b"] for r in subs])
        # Effective distinct cells contributing >=1 UMI per subsample:
        # In Exp 2, total incidence-weighted occurrences = I1 + 2*I2 + 3*I3 across 3 subsamples -> per subsample = (I1+2*I2+3*I3)/3
        for ch, umis in [("alpha", umis_a), ("beta", umis_b)]:
            d = exp2[(ct, ch)]
            I1, I2, I3 = d[1]["total"], d[2]["total"], d[3]["total"]
            n_eff_sub = (I1 + 2 * I2 + 3 * I3) / 3.0
            eta_eff = n_eff_sub / pool_N[ct]
            # Strict hard ceiling on sequenced cells per subsample: each sequenced UMI comes
            # from at most 1 cell, so true sequenced cells <= total UMIs per subsample!
            eta_umi_ceil = umis / pool_N[ct]
            eta_facs = cells_per_sub / pool_N[ct]
            exp2_meta[(ct, ch)] = {
                "N_pool": pool_N[ct],
                "I1": I1,
                "I2": I2,
                "I3": I3,
                "I2_over_I1": I2 / I1,
                "I3_over_I1": I3 / I1,
                "n_eff_sub": n_eff_sub,
                "cells_facs_sub": cells_per_sub,
                "umis_mean_sub": umis,
                "eta_eff": eta_eff,
                "eta_umi_ceil": eta_umi_ceil,
                "eta_facs": eta_facs,
            }

    # --- Theorem 1B exact single-introduction-event (lineage) upper bounds for CD4 beta and CD8 beta ---
    # For any collection of single introduction events {e} evolving under subcritical linear
    # birth-death dynamics (0 <= r_e(t) <= mu_e(t), M_e(T) <= M_T, burst q_e <= q_max) with
    # total expected pool size N_pool = sum_e E[X_e(T)], under 3 disjoint subsamples (fraction eta):
    #   E[I3_lineage] <= eta^2 * n_s * ((q_max-1)*(q_max-2) + 6*(q_max-1)*M_T + 6*M_T^2)
    #   E[I2_lineage + 3*I3_lineage] <= 3 * eta * n_s * ((q_max-1) + 2*M_T)
    # Note: this bounds single-introduction-event lineages ONLY; repeated independent
    # introductions of the same sequence (convergent V(D)J recombination) are evaluated
    # numerically under OLGA P_gen in Pillar 2 (M0_subcritical, M_T = 10 and 20).
    nogo_table = []
    for ct in ["CD4", "CD8"]:
        m = exp2_meta[(ct, "beta")]
        for eta_label, eta_val, ns_val in [
            ("eta_eff (UMI-derived)", m["eta_eff"], m["n_eff_sub"]),
            ("eta_UMI_ceil (hard upper bound n_cells <= N_UMI)", m["eta_umi_ceil"], m["umis_mean_sub"]),
            ("eta_eff_halfN (2x smaller pool sensitivity)", 2.0 * m["eta_eff"], m["n_eff_sub"]),
        ]:
            for M_T in [6.0, 10.0, 20.0, 30.0]:
                for q_max in [1, 10, 100]:
                    f3 = (q_max - 1) * (q_max - 2) + 6 * (q_max - 1) * M_T + 6 * M_T**2
                    f2 = (q_max - 1) + 2 * M_T
                    I3_max = (eta_val**2) * ns_val * f3
                    # Exact minimum uniform q needed so I3_max >= I3_obs (or exact Poisson/Binomial P(I=3))
                    # Solve exact Binomial P(I=3 | X=q_min) * (N_pool/q_min) = I3_obs for deterministic burst q_min (M_T=0 and with M_T):
                    # Exact P(I=3 | X) = 1 - 3*(1-eta)^X + 3*(1-2*eta)^X - (1-3*eta)^X
                    # Using exact critical-BDI burst of size q at age T (with mean s=1, J=M_T):
                    # S(u) = (1 - u / (1 + M_T * u))^q
                    def I3_crit_uniform(q_val):
                        def S(u):
                            return (1.0 - u / (1.0 + M_T * u)) ** q_val
                        p3 = 1.0 - 3.0 * S(eta_val) + 3.0 * S(2.0 * eta_val) - S(3.0 * eta_val)
                        return (m["N_pool"] / q_val) * p3

                    nogo_table.append({
                        "celltype": ct,
                        "eta_regime": eta_label,
                        "eta": eta_val,
                        "M_T": M_T,
                        "q_max": q_max,
                        "I3_obs": m["I3"],
                        "I3_lineage_subcritical_upper_bound": I3_max,
                        "I3_subcritical_upper_bound": I3_max,
                        "shortfall_factor": m["I3"] / max(I3_max, 1e-30),
                        "I2_plus_3I3_lineage_upper_bound": 3.0 * eta_val * ns_val * f2,
                    })

    # Compute exact minimal burst size q_min (uniform q AND optimal 2-point mixture where fraction f_big of cells have burst q_big)
    qmin_table = []
    for ct in ["CD4", "CD8"]:
        m = exp2_meta[(ct, "beta")]
        for eta_label, eta_val, N_eff in [
            ("eta_eff", m["eta_eff"], m["N_pool"]),
            ("eta_UMI_ceil", m["eta_umi_ceil"], m["N_pool"]),
            ("eta_halfN", 2.0 * m["eta_eff"], 0.5 * m["N_pool"]),
        ]:
            for M_T in [6.0, 20.0]:
                def I3_crit_uniform(q_val):
                    def S(u):
                        return (1.0 - u / (1.0 + M_T * u)) ** q_val
                    p3 = 1.0 - 3.0 * S(eta_val) + 3.0 * S(2.0 * eta_val) - S(3.0 * eta_val)
                    return (N_eff / q_val) * p3

                def I3_mix(q_val, f_big):
                    return f_big * I3_crit_uniform(q_val)

                # Peak of p3(q)/q occurs near q_peak ~ 1.8 / eta_val
                q_grid = np.geomspace(10.0, 1e8, 4000)
                vals = np.array([I3_crit_uniform(qv) for qv in q_grid])
                idx_pk = int(np.argmax(vals))
                q_peak = float(q_grid[idx_pk])
                max_I3_unif = float(vals[idx_pk])

                q_unif = brentq(lambda x: I3_crit_uniform(x) - m["I3"], 1.0, q_peak)
                if 0.05 * max_I3_unif >= m["I3"]:
                    q_mix5 = brentq(lambda x: I3_mix(x, 0.05) - m["I3"], 1.0, q_peak)
                    div_mix5 = float(math.log2(q_mix5))
                else:
                    q_mix5 = float("inf")
                    div_mix5 = float("inf")
                qmin_table.append({
                    "celltype": ct,
                    "eta_regime": eta_label,
                    "eta": eta_val,
                    "M_T": M_T,
                    "q_min_uniform": float(q_unif),
                    "log2_q_min_uniform_divisions": float(math.log2(q_unif)),
                    "q_min_5pct_mixture": float(q_mix5),
                    "log2_q_min_5pct_divisions": div_mix5,
                    "q_peak_efficiency": q_peak,
                    "max_I3_5pct_mixture": 0.05 * max_I3_unif,
                })

    # --- Loophole (a): 2H2O mean division-rate bound closing heterogeneous high-turnover critical drift ---
    # Suppose a fraction f_big of naive cells reside in clones of characteristic size n_big (1e5 to 1e6)
    # produced purely by critical neutral drift r_i = mu_i over human age T = 35 yr.
    # For critical birth-death starting from q cells, E[X | X > 0] = q + r_i * T => to reach size n_big
    # without supercriticality requires r_i >= (n_big - q) / T.
    # Their contribution to the 2H2O population-averaged naive division rate is:
    #   nu_bar >= f_big * r_i >= f_big * (n_big - q) / T.
    # Compare to Westera et al. (2015, PMC4364834) young adult naive CD4 (0.146/yr) and CD8 (0.110/yr).
    h2o_bound = []
    T_age = 35.0
    for f_big in [0.01, 0.03, 0.05]:
        for n_big in [1e5, 3e5, 1e6]:
            r_req = (n_big - 100.0) / T_age
            nu_bar_req = f_big * r_req
            h2o_bound.append({
                "f_big": f_big,
                "n_big": n_big,
                "required_r_i_per_yr": r_req,
                "required_divisions_per_day": r_req / 365.25,
                "implied_nu_bar_per_yr": nu_bar_req,
                "violation_vs_Westera_CD4_0.146": nu_bar_req / 0.146,
                "violation_vs_Westera_CD8_0.110": nu_bar_req / 0.110,
            })

    # --- Loophole (c): Memory-cell sorting contamination bound epsilon_mem ---
    # Use ACTUAL Exp 1 memory UMI count distributions from elife-49900-fig1-data1-v1.txt
    # AND Exp 2 memory sequencing depth from elife-49900-supp1-v1.txt!
    # Suppose a fraction eps_mem of cells in each of the 3 Exp 2 "naive" subsamples (each having
    # effective sampled cells n_s) are actually contaminating memory T cells drawn from the donor's
    # memory repertoire!
    # If a memory clonotype has true frequency f_m in the memory pool, then in each naive subsample of
    # n_s effective cells, its expected count from contamination is lambda_c = eps_mem * n_s * f_m.
    # Its probability of appearing in all 3 subsamples (I=3) is (1 - exp(-lambda_c))^3.
    # Moreover, in Exp 2, the donor's OWN memory pool (CM + EM + EMRA) was ALSO sequenced to total depth
    # N_mem_seq UMIs (from supp1: CD4 beta CM=203741, EM=135283, EMRA=15120 -> total 354,144 UMIs;
    # CD8 beta CM=12188, EM=112139, EMRA=116176 -> total 240,503 UMIs)!
    # A memory clone of memory-pool frequency f_m escapes detection in the sequenced memory sample with
    # probability exp(-N_mem_eff * f_m)!
    # Therefore, AFTER removing all sequences observed in memory (the grey bars in eLife.49900 Fig 2A!),
    # the expected number of contamination-induced I=3 sequences that ESCAPE memory filtering is:
    #   E[I3_contam_unescaped] = sum_m (1 - exp(-eps_mem * n_s * f_m))^3 * exp(-N_mem_eff * f_m)!
    # Notice this is BOUNDED ABOVE by a sharp function of eps_mem!
    bin_mids = [1.0, 2.2, 5.0, 10.5, 22.0, 45.0, 90.0, 180.0, 360.0, 720.0, 1440.0, 2880.0, 5760.0]
    mem_contam = []
    for ct in ["CD4", "CD8"]:
        # Combine Exp 1 Vol 1 & Vol 2 Memory beta histograms to reconstruct empirical memory frequency spectrum f_m
        # (average over the 2 adult volunteers)
        m_meta = exp2_meta[(ct, "beta")]
        n_s = m_meta["n_eff_sub"]
        # Exp 2 memory sequenced UMIs (sum of CM + EM + EMRA in Volunteer 3)
        mem_rows = [r for r in supp1 if r["exp"] == 2 and r["celltype"] == ct and r["subset"] in ("CM", "EM", "EMRA")]
        # Effective memory cells sequenced ~ sum of unique-like UMIs (conservative: divide by RNA factor 1.5)
        mem_umis_tot = sum(r["umis_b"] for r in mem_rows)
        # Estimate total UMIs in Exp 1 Memory beta for Vol 1 & Vol 2 to normalize f_m = u / U_tot
        for vol in [1, 2]:
            mem_hist = exp1[(ct, "beta", vol, "Memory")]["bins"]
            U_tot = sum(c * mid for c, mid in zip(mem_hist, bin_mids))
            f_vals = np.array([mid / U_tot for mid in bin_mids])
            c_vals = np.array(mem_hist, dtype=float)
            # For each eps_mem, compute predicted I3_raw (unfiltered) and I3_filtered (escaping memory detection)
            # Account conservatively for memory RNA-to-cell factor (1 to 3 UMIs per cell -> N_mem_eff = mem_umis_tot / 2.5)
            N_mem_eff = mem_umis_tot / 2.5

            def pred_I3_raw(eps):
                lam = eps * n_s * f_vals
                return float(np.sum(c_vals * (1.0 - np.exp(-lam)) ** 3))

            def pred_I3_filtered(eps):
                lam = eps * n_s * f_vals
                p_escape = np.exp(-N_mem_eff * f_vals)
                return float(np.sum(c_vals * ((1.0 - np.exp(-lam)) ** 3) * p_escape))

            # Find eps_mem needed to explain observed I3 (raw)
            if pred_I3_raw(1.0) > m_meta["I3"]:
                eps_req_raw = brentq(lambda e: pred_I3_raw(e) - m_meta["I3"], 1e-6, 1.0)
            else:
                eps_req_raw = float("nan")
            # Distribution-free upper bound independent of Exp. 1 memory spectrum:
            # Using (1 - e^{-eps*n_s*f})^3 <= (eps*n_s*f)^3, sum_m f_m = 1, and max_{f>=0} f^2 e^{-N_m f} = 4/(e^2 N_m^2):
            #   E[I3_contam_filt] <= (4 / e^2) * (eps * n_s)^3 / N_mem_eff^2
            df_bound_015 = (4.0 / (math.e ** 2)) * ((0.015 * n_s) ** 3) / (N_mem_eff ** 2)
            df_bound_050 = (4.0 / (math.e ** 2)) * ((0.050 * n_s) ** 3) / (N_mem_eff ** 2)

            # At realistic contamination eps = 0.001, 0.005, 0.015 (eLife.49900 reported 0.1-1.5% for CD8, ~0 for CD4):
            mem_contam.append({
                "celltype": ct,
                "exp1_template_vol": vol,
                "I3_obs_naive": m_meta["I3"],
                "N_mem_eff": N_mem_eff,
                "eps_mem_required_unfiltered": eps_req_raw,
                "I3_raw_at_eps_0.005": pred_I3_raw(0.005),
                "I3_raw_at_eps_0.015": pred_I3_raw(0.015),
                "I3_filtered_at_eps_0.005": pred_I3_filtered(0.005),
                "I3_filtered_at_eps_0.015": pred_I3_filtered(0.015),
                "I3_filtered_at_eps_0.05": pred_I3_filtered(0.05),
                "I3_filtered_max_over_all_eps_le_0.05": max(
                    pred_I3_filtered(e) for e in np.linspace(0.0, 0.05, 100)
                ),
                "dist_free_upper_bound_eps_0.015": df_bound_015,
                "dist_free_upper_bound_eps_0.050": df_bound_050,
            })

    # --- Single-introduction-event coincidence bound Pc_lineage vs empirical cross-replicate Pc ---
    # Also report numerical total sequence coincidence bound Pc_seq <= Pc_conv(OLGA, q_sel=1/3) + Pc_lineage
    # under sequence-independent post-export subcritical dynamics (Campbell's theorem).
    with open(os.path.join(DATA_DIR, "olga_pgen_summary.json")) as f_olga:
        olga_sum = json.load(f_olga)
    pc_conv_beta_qsel13 = (
        olga_sum["beta"]["quantile_convergence"][-1]["mean_pgen_cond_prod"] / (1.0 / 3.0)
    )
    pc_table = []
    for ct in ["CD4", "CD8"]:
        m = exp2_meta[(ct, "beta")]
        pc_emp = (m["I2"] / 3.0 + m["I3"]) / (m["n_eff_sub"] ** 2)
        for M_T in [6.0, 10.0, 20.0]:
            for q_max in [1, 10, 100]:
                pc_bound = (q_max - 1 + 2 * M_T) / m["N_pool"]
                pc_seq_bound = pc_conv_beta_qsel13 + pc_bound
                pc_table.append({
                    "celltype": ct,
                    "N_pool": m["N_pool"],
                    "M_T": M_T,
                    "q_max": q_max,
                    "Pc_lineage_upper_bound": pc_bound,
                    "Pc_conv_beta_OLGA_qsel13": pc_conv_beta_qsel13,
                    "Pc_seq_OLGA_upper_bound": pc_seq_bound,
                    "Pc_emp_cross_replicate": pc_emp,
                    "lineage_shortfall_factor": pc_emp / pc_bound,
                    "seq_OLGA_shortfall_factor": pc_emp / pc_seq_bound,
                })

    return {
        "exp2_summary": {f"{k[0]}_{k[1]}": v for k, v in exp2_meta.items()},
        "nogo_table": nogo_table,
        "qmin_table": qmin_table,
        "h2o_critical_drift_violation": h2o_bound,
        "memory_contamination_bounds": mem_contam,
        "paired_Pc_bounds": pc_table,
    }


def main():
    print("Running Pillar 1 exact symbolic & numerical checks...")
    exp1, exp2, supp1 = parse_elife_data()
    sym_res = symbolic_proof_checks()
    print("[1] Symbolic proofs verified:", sym_res)

    ode_res = verify_master_equation_and_mpmath()
    print(f"[2] Master-eq check: M(35)={ode_res['M_T']:.4f}, rho_exact={ode_res['rho_exact']:.6f} <= rho_bound={ode_res['rho_bound']:.6f}")
    for row in ode_res["convergence_table"]:
        print(f"    q={row['q']} K_max={row['K_max']:3d} rtol={row['rtol']:.0e}: Linf={row['Linf_err']:.2e}, m3_rel_err={row['m3_rel_err']:.2e}, bound_holds={row['bound_holds']}")

    pmc_res = analyze_pmc8891377_relaxation()
    print("[3] PMC8891377 Fig. 9 best-fit curves & full-width/Fig. 4 benchmarks (eta=1e-4):")
    for key, c in pmc_res["fig9_and_benchmarks"].items():
        m15 = c["by_mu_phys"]["0.15"]
        m20 = c["by_mu_phys"]["0.20"]
        col20 = m20["collapse_35yr_k1_5"]
        col15 = m15["collapse_35yr_k1_5"]
        print(
            f"    {key:28s}: L={c['L']:5.2f} w={c['w']:4.2f} | "
            f"T_eq(0.15/0.20)={m15['T_eq_years']:.2e}/{m20['T_eq_years']:.2e} yr | "
            f"col35(mu=0.20) k=2,3,5: {col20[1]:.2f}x, {col20[2]:.2e}x, {col20[4]:.2e}x | "
            f"col35(mu=0.15) k=2,3,5: {col15[1]:.2f}x, {col15[2]:.2e}x, {col15[4]:.2e}x"
        )
    print("    50-digit mpmath max rel errors:", {k: f"{v['max_rel_err']:.2e}" for k, v in pmc_res["mpmath_verification"].items()})
    print("    Fig. 8 eta sensitivity (L=10 matching Fig. 9 blue f2^s):")
    for e in pmc_res["eta_sensitivity_fig8"]:
        print("     ", e)

    loop_res = loophole_closure_bounds(exp1, exp2, supp1)
    print("[4] Finite-age No-Go shortfalls vs eLife.49900 Exp. 2:")
    for r in loop_res["nogo_table"]:
        if r["M_T"] in (10.0, 20.0) and r["q_max"] in (1, 100) and "eta_eff" in r["eta_regime"]:
            print(f"    {r['celltype']}beta M={r['M_T']:.0f} q={r['q_max']:3d}: I3_obs={r['I3_obs']}, I3_max={r['I3_subcritical_upper_bound']:.3e} (shortfall {r['shortfall_factor']:.2e}x)")
    print("    Minimal burst sizes q_min:")
    for r in loop_res["qmin_table"]:
        print(f"    {r['celltype']}beta {r['eta_regime']:8s} M={r['M_T']:.0f}: q_min_unif={r['q_min_uniform']:.0f} ({r['log2_q_min_uniform_divisions']:.1f} div), q_min_5%={r['q_min_5pct_mixture']:.0f} ({r['log2_q_min_5pct_divisions']:.1f} div)")
    print("    Memory contamination bounds:")
    for r in loop_res["memory_contamination_bounds"]:
        print(f"    {r['celltype']}beta (V{r['exp1_template_vol']}): eps_req_raw={r['eps_mem_required_unfiltered']:.4f}, I3_filt(eps=0.015)={r['I3_filtered_at_eps_0.015']:.2f}, I3_filt_max(eps<=5%)={r['I3_filtered_max_over_all_eps_le_0.05']:.2f} vs I3_obs={r['I3_obs_naive']}")

    out = {
        "symbolic": sym_res,
        "master_equation": ode_res,
        "pmc8891377_relaxation": pmc_res,
        "loophole_closures": loop_res,
    }
    out_path = os.path.join(OUT_DIR, "pillar1_nogo.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
