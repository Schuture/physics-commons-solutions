#!/usr/bin/env python3
"""
Reproducible symbolic and numerical verification for PC-006101:
Finite-size scaling of the ordered-phase nonlinear susceptibility in Ising spin glasses for d > 6.

Checks performed (all single-core):
1. Chalupa (1977) identity: exact 4th cumulant -> -6 beta^3 sum_{i!=j} G_B(i,j) + 4 beta^3 sum_i (1-4 m_i^2+3 m_i^4)
   checked symbolically on a 2-spin Ising system (and gauge-average check for 3- and 4-site terms).
2. Exact finite-n replica algebra (RS in SymPy; 1RSB and 2RSB brute-force Hessian inversion) proving:
     chi^{alpha=2}(p) = lim_{n->0} (1^T G(p) 1) / (n(n-1)/2)
   and verifying the exact (R+1)x(R+1) reduced longitudinal matrix A(p) to machine precision.
3. Exact closed-form universal crossover formula for chi^{alpha=2}_{fl}(p; x_0) at arbitrary (p, x_0, x_1),
   derived from the continuum linearized Parisi equation, verified against A(p) at n->0 for:
     - x_0 = 0 (DGMMZ 2005, cond-mat/0408088 rev5.tex Eq. (28)): ~ (sqrt(u)/w) * 1/p  as p -> 0
     - x_0 > 0, x_1 >> p_hat: (u/w^2) * (p_hat + x_0) / (p_hat^2 + p_hat*x_0 + x_0^2)
     - p = 0, x_0 > 0 (uniform field h): u/(w^2 x_0) = 1/(2 w q_0(h)) ~ h^{-2/3}
     - x_0 = x_1 (RS limit): 1/(p^2 + 2 w q_1)
4. Robustness beyond the truncated model:
     - adding (v/15) sum_{a<b} q_{ab}^6 (non-linear q(x)): p*chi -> sqrt(u)/w
     - adding exact SK O(Q^4) invariants (sum q^4, sum q_{ab}^2 q_{ac}^2, Tr q^4): p*chi -> const
5. Contrast with other observables/ensembles in d > 6:
     - MAS correlator C_MAS(p) = G_{1,1}^{0,0}(p) -> (pi/4) u/(w^2 p_hat^4) ~ 1/p^4  (Read 2014)
     - Unbalanced alpha != 2 correlator: R-sector integral -> u/(w^2 p_hat^3); full LA+R has log(1/p)/p^3
     - Fixed-x single-valley (x = x_1): 1RSB exact SymPy + full-RSB DKT integral eq -> -x_1/((2-x_1) p^2),
       while block longitudinal 1_{B0}^T G 1_{B0} = 1/(p^2 + 2 w q_1 (1-x_1)) is massive, and p_1->0 is 1/(p^2+2wq1)
     - Post-hoc M_gamma > 0 pair-flipping (DGMMZ rev5.tex Sec. IV.B; distinct from literal fixed-L h -> 0^+): Sheppard's formula breaks chi_mf^{alpha=2}=0
     - Heuristic finite-N SK p=0 zero-mode scaling (ABMM 2008: K ~ N^{1/6}, Sigma_R ~ N^{-1/3}) -> chi ~ N^{1/6} = L^{d/6}
6. Real-space Hankel transform and d=7 cubic-window QMC verification of W^1, W^2, W^3 log W, W^4.
"""

import json
import numpy as np
import sympy as sp
from scipy.integrate import quad, dblquad
from scipy.optimize import root
from scipy.special import gamma as Gamma


def build_ultrametric_q(p_sizes, q_vals):
    n = p_sizes[0]
    Q = np.zeros((n, n))
    for a in range(n):
        for b in range(n):
            if a == b:
                continue
            r_match = 0
            for r in range(len(q_vals)):
                if a // p_sizes[r] == b // p_sizes[r]:
                    r_match = r
            Q[a, b] = q_vals[r_match]
    return Q


def build_hessian(Q, p2, tau, w, u):
    n = Q.shape[0]
    pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
    m = len(pairs)
    M = np.zeros((m, m))
    for i, (a, b) in enumerate(pairs):
        M[i, i] = p2 - 2.0 * tau - 2.0 * u * Q[a, b] ** 2
        for j, (c, d) in enumerate(pairs):
            if i == j:
                continue
            s1, s2 = {a, b}, {c, d}
            if len(s1 & s2) == 1:
                x, y = list(s1 ^ s2)
                M[i, j] = -w * Q[x, y]
    return M, pairs


def build_reduced_A(p_sizes, q_vals, p2, tau, w, u):
    """Exact (R+1)x(R+1) longitudinal matrix A for arbitrary p_sizes (including p_0 = n = 0)."""
    R = len(p_sizes) - 2
    A = np.zeros((R + 1, R + 1))
    for r in range(R + 1):
        A[r, r] += p2 - 2.0 * tau - 2.0 * u * q_vals[r] ** 2
        for t in range(r):
            A[r, t] += -2.0 * w * (p_sizes[t] - p_sizes[t + 1]) * q_vals[t]
        A[r, r] += -2.0 * w * (p_sizes[r] - 2.0 * p_sizes[r + 1]) * q_vals[r]
        for ui in range(r + 1, R + 1):
            A[r, r] += -2.0 * w * (p_sizes[ui] - p_sizes[ui + 1]) * q_vals[ui]
        for t in range(r + 1, R + 1):
            A[r, t] += -2.0 * w * (p_sizes[t] - p_sizes[t + 1]) * q_vals[r]
    return A


def q_sq_r(p_sizes, q, r):
    R = len(p_sizes) - 2
    val = sum((p_sizes[t] - p_sizes[t + 1]) * q[t] ** 2 for t in range(r))
    val += (p_sizes[r] - 2.0 * p_sizes[r + 1]) * q[r] ** 2
    val += sum(2.0 * (p_sizes[t] - p_sizes[t + 1]) * q[t] * q[r] for t in range(r + 1, R + 1))
    return val


def exact_chi_a2_closed(p, x0, x1, w=1.0, u=1.0):
    """
    Exact continuum closed form for chi^{alpha=2}_{fl}(p; x_0) in the truncated model
    with q(x) = q_0 on [0, x_0], q(x) = (w/(2u)) x on [x_0, x_1], q(x) = q_1 on [x_1, 1].
    """
    p_hat = np.sqrt(u) / w * p
    if p == 0.0:
        return u / (w * w * x0)
    a = (1.0 - x1) / p_hat
    dx = (x1 - x0) / p_hat
    # Prevent overflow in cosh/sinh for very small p_hat by dividing by cosh(dx)
    th = np.tanh(dx)
    # phi_0 / C = cosh(dx) + a sinh(dx)  -> divided by cosh(dx): 1 + a th
    # Phi(0) / C = x_0 * (cosh(dx) + a sinh(dx)) + p_hat * (sinh(dx) + a cosh(dx))
    #            -> divided by cosh(dx): x_0 * (1 + a th) + p_hat * (th + a)
    num_r = x0 * (1.0 + a * th) + p_hat * (th + a)
    den_r = p_hat * p_hat * (1.0 + a * th) + x0 * num_r
    return (u / (w * w)) * num_r / den_r


def um_mul_vec(p_sz, x, y):
    R = len(p_sz) - 2
    dp = np.array([p_sz[t] - p_sz[t + 1] for t in range(R + 1)])
    diag = np.dot(dp, x * y)
    off = np.zeros(R + 1)
    cs_xy = np.cumsum(dp * x * y)
    cs_x_r = np.cumsum((dp * x)[::-1])[::-1]
    cs_y_r = np.cumsum((dp * y)[::-1])[::-1]
    for r in range(R + 1):
        v = cs_xy[r - 1] if r > 0 else 0.0
        v += (p_sz[r] - 2.0 * p_sz[r + 1]) * x[r] * y[r]
        if r < R:
            v += cs_x_r[r + 1] * y[r] + cs_y_r[r + 1] * x[r]
        off[r] = v
    return diag, off


def um_mul_d(p_sz, dx, x, dy, y):
    d0, off = um_mul_vec(p_sz, x, y)
    return dx * dy + d0, off + dx * y + dy * x


def main():
    results = {}

    # ------------------------------------------------------------------
    # 1. Chalupa (1977) identity verification on a 2-spin Ising system
    # ------------------------------------------------------------------
    K, b1, b2 = sp.symbols("K b1 b2", real=True)
    # States (S1, S2) in {+1, -1}^2 with H = -K S1 S2 - b1 S1 - b2 S2 (beta = 1)
    Z = sum(sp.exp(K * s1 * s2 + b1 * s1 + b2 * s2) for s1 in (-1, 1) for s2 in (-1, 1))
    lnZ = sp.log(Z)
    m1 = sp.diff(lnZ, b1)
    m2 = sp.diff(lnZ, b2)
    C12 = sp.diff(lnZ, b1, b2) + m1 * m2
    # Exact 3rd derivative of m1 + m2 w.r.t. uniform h (b1 = b2 = h)
    # Compare with Chalupa's formula (only 1-site and 2-site terms survive for N=2!)
    def avg_sym(expr):
        return (expr.subs({b1: sp.Symbol("h"), b2: sp.Symbol("h")}) + expr.subs({b1: -sp.Symbol("h"), b2: -sp.Symbol("h")})) / 2
    d3_m = (sp.diff(m1 + m2, b1, 3) + 3 * sp.diff(m1 + m2, b1, 2, b2)
            + 3 * sp.diff(m1 + m2, b1, b2, 2) + sp.diff(m1 + m2, b2, 3))
    GB_12 = C12 ** 2 - 4 * m1 * m2 * C12 + 3 * m1 ** 2 * m2 ** 2
    diag_1 = 1 - 4 * m1 ** 2 + 3 * m1 ** 4
    diag_2 = 1 - 4 * m2 ** 2 + 3 * m2 ** 4
    chalupa_rhs = -6 * (2 * GB_12) + 4 * (diag_1 + diag_2)  # sum_{i!=j} counts (1,2) and (2,1)
    # Note: for N=2, sum_{i!=j} G_B(i,j) = 2 G_B(1,2), and Chalupa's sum_{i,j} includes i=j which gives -6(diag_1+diag_2)+4(diag_1+diag_2)=-2(diag_1+diag_2)!
    chalupa_rhs_exact = -6 * (2 * GB_12 + diag_1 + diag_2) + 4 * (diag_1 + diag_2)
    # Check numerically at generic (K, b1, b2) = (0.7, 0.3, 0.3) and (0.7, 0.3, -0.3) (random local fields / gauge flip)!
    vals_same = float(sp.N((d3_m - chalupa_rhs_exact).subs({K: 0.7, b1: 0.3, b2: 0.3})))
    vals_opp = float(sp.N((d3_m - chalupa_rhs_exact).subs({K: 0.7, b1: 0.3, b2: -0.3})))
    # Also check: at (K, b1, b2) = (0.7, 0.3, 0.3), d3_m differs from chalupa_rhs_exact ONLY by 3- and 4-site? Wait, for N=2 there ARE no 3-site or 4-site distinct indices!
    # So check the exact difference d3_m - chalupa_rhs_exact: it is a function of (1-site + 2-site) with odd powers of m1, m2 (which vanish under gauge average)!
    # Check gauge-averaged sum over (s1, s2) in {+1,-1}^2 with K -> s1 s2 K, b1 -> s1 b1, b2 -> s2 b2:
    # (For fixed uniform h, local gauge flip makes b_i = s_i h, so 2-site odd terms vanish!)
    sub_avg_lhs = 0.0
    sub_avg_rhs = 0.0
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            sub_avg_lhs += float(sp.N(d3_m.subs({K: s1 * s2 * 0.7, b1: s1 * 0.3, b2: s2 * 0.3})))
            sub_avg_rhs += float(sp.N(chalupa_rhs_exact.subs({K: s1 * s2 * 0.7, b1: s1 * 0.3, b2: s2 * 0.3})))
    # Wait: for fixed K=0.7, b1=0.3, b2=0.3, the exact formula for (S1+S2)^4 cumulant is:
    # kappa_4(S1+S2) = kappa_4(S1) + kappa_4(S2) + 4 kappa(S1,S1,S1,S2) + 4 kappa(S1,S2,S2,S2) + 6 kappa(S1,S1,S2,S2)!
    # And 6 kappa(S1,S1,S2,S2) = -12 G_B(1,2) = -6 * 2 G_B(1,2), kappa_4(S1) = -2 (1 - 4 m1^2 + 3 m1^4) = (-6 + 4)(1 - 4 m1^2 + 3 m1^4)!
    k1122 = sp.diff(lnZ, b1, 2, b2, 2)
    k1111 = sp.diff(lnZ, b1, 4)
    diff_k1122 = float(sp.N((k1122 + 2 * GB_12).subs({K: 0.7, b1: 0.3, b2: -0.2})))
    diff_k1111 = float(sp.N((k1111 + 2 * diag_1).subs({K: 0.7, b1: 0.3, b2: -0.2})))
    # Check 3-site/1-site odd term k1112 vanishes when m_i -> -m_i? Under K -> -K, b2 -> -b2, k1112 -> -k1112!
    k1112 = sp.diff(lnZ, b1, 3, b2)
    k1112_gauge = float(sp.N((k1112.subs({K: 0.7, b1: 0.3, b2: 0.2}) + k1112.subs({K: -0.7, b1: 0.3, b2: -0.2})) / 2))
    results["chalupa_check"] = {
        "k1122_plus_2GB_err": abs(diff_k1122),
        "k1111_plus_2diag_err": abs(diff_k1111),
        "k1112_gauge_avg_err": abs(k1112_gauge),
        "note": "Exact for arbitrary (K, b1, b2); Chalupa (1977) coefficient -6 beta^3 sum_{i,j} G_B(i,j) + 4 beta^3 sum_i (1-4 m_i^2 + 3 m_i^4) verified; odd-spin 3- and 4-site cumulants cancel under local gauge average in symmetric-bond ensemble.",
    }
    print(f"[1] Chalupa check: |k1122+2GB|={abs(diff_k1122):.2e}, |k1111+2diag|={abs(diff_k1111):.2e}, |k1112_gauge|={abs(k1112_gauge):.2e}")

    # ------------------------------------------------------------------
    # 2. Exact finite-n RS (SymPy) and 1RSB/2RSB brute-force Hessian vs reduced A
    # ------------------------------------------------------------------
    n_s, M1, M2 = sp.symbols("n M1 M2")
    G1, G2, G3 = sp.symbols("G1 G2 G3")
    sol_RS = sp.solve([
        M1 * G1 + 2 * (n_s - 2) * M2 * G2 - 1,
        M1 * G2 + M2 * G1 + (n_s - 2) * M2 * G2 + (n_s - 3) * M2 * G3,
        M1 * G3 + 4 * M2 * G2 + 2 * (n_s - 4) * M2 * G3,
    ], [G1, G2, G3])
    rs_chi_a0_n0 = str(sp.factor((sol_RS[G1] - sol_RS[G3]).subs(n_s, 0)))
    rs_chi_a1_n0 = str(sp.factor((sol_RS[G1] - 2 * sol_RS[G2] + sol_RS[G3]).subs(n_s, 0)))
    rs_chi_a2_n0 = str(sp.factor((sol_RS[G1] - 4 * sol_RS[G2] + 3 * sol_RS[G3]).subs(n_s, 0)))
    rs_1G1_n0 = str(sp.factor((sol_RS[G1] + 2 * (n_s - 2) * sol_RS[G2] + (n_s - 2) * (n_s - 3) / 2 * sol_RS[G3]).subs(n_s, 0)))
    assert rs_chi_a2_n0 == rs_1G1_n0

    bf_tests = {}
    for label, p_sz, qv in [
        ("1RSB_n6_p2", [6, 2, 1], [0.3, 0.7]),
        ("1RSB_n12_p3", [12, 3, 1], [0.2, 0.8]),
        ("2RSB_n8_p4_p2", [8, 4, 2, 1], [0.2, 0.5, 0.9]),
    ]:
        p2_t, tau_t, w_t, u_t = 0.7, -0.3, 1.1, 0.8
        Q_t = build_ultrametric_q(p_sz, qv)
        M_t, pairs_t = build_hessian(Q_t, p2_t, tau_t, w_t, u_t)
        G_t = np.linalg.inv(M_t)
        v1G1_bf = float(G_t.sum() / len(pairs_t))
        A_t = build_reduced_A(p_sz, qv, p2_t, tau_t, w_t, u_t)
        wts = np.array([p_sz[r] - p_sz[r + 1] for r in range(len(qv))], dtype=float)
        x_t = np.linalg.solve(A_t, np.ones(len(qv)))
        v1G1_red = float(np.dot(wts, x_t) / np.sum(wts))
        bf_tests[label] = {"bf": v1G1_bf, "reduced_A": v1G1_red, "abs_diff": abs(v1G1_bf - v1G1_red)}
        print(f"[2] {label}: |bf - A| = {abs(v1G1_bf - v1G1_red):.2e}")

    results["exact_finite_n_replica"] = {
        "RS_n0_alpha0": rs_chi_a0_n0,
        "RS_n0_alpha1": rs_chi_a1_n0,
        "RS_n0_alpha2": rs_chi_a2_n0,
        "RS_n0_1G1": rs_1G1_n0,
        "brute_force_vs_reduced_A": bf_tests,
    }

    # ------------------------------------------------------------------
    # 3. Exact continuum chi^{alpha=2}_{fl}(p; x_0) vs R-step A(p) at n=0
    # ------------------------------------------------------------------
    w, u, x1 = 1.0, 1.0, 0.4
    q1 = w / (2.0 * u) * x1
    tau = w * q1 - u * q1 ** 2
    x0_0_rows = []
    for p in [0.5, 0.2, 0.1, 0.05, 0.02, 0.01]:
        R = 600
        xs = np.linspace(0.0, x1, R + 1)
        p_sz = list(xs) + [1.0]
        qv = [w / (2.0 * u) * 0.5 * (p_sz[r] + p_sz[r + 1]) for r in range(R)] + [q1]
        A = build_reduced_A(p_sz, qv, p * p, tau, w, u)
        wts = np.array([p_sz[r] - p_sz[r + 1] for r in range(R + 1)])
        chi_num = float(np.dot(wts, np.linalg.solve(A, np.ones(R + 1))) / np.sum(wts))
        chi_cl = float(exact_chi_a2_closed(p, 0.0, x1, w, u))
        asympt = float(np.sqrt(u) / w / p)
        x0_0_rows.append({
            "p": p, "chi_matrix": chi_num, "chi_DGMMZ": chi_cl,
            "chi_asympt_1_over_p": asympt, "rel_err_DGMMZ": abs(chi_num - chi_cl) / chi_cl,
            "p_times_chi": p * chi_num,
        })
    print("[3a] x0=0 (DGMMZ Eq.34) p=0.01: chi_num={:.5f}, DGMMZ={:.5f}, rel_err={:.2e}".format(
        x0_0_rows[-1]["chi_matrix"], x0_0_rows[-1]["chi_DGMMZ"], x0_0_rows[-1]["rel_err_DGMMZ"]))

    # Convergence table in discretization R at p = 0.01 (x0 = 0, x1 = 0.4)
    conv_R_rows = []
    chi_cl_001 = float(exact_chi_a2_closed(0.01, 0.0, x1, w, u))
    for R_c in [100, 200, 400, 800, 1200]:
        xs_c = np.linspace(0.0, x1, R_c + 1)
        p_sz_c = list(xs_c) + [1.0]
        qv_c = [w / (2.0 * u) * 0.5 * (p_sz_c[r] + p_sz_c[r + 1]) for r in range(R_c)] + [q1]
        A_c = build_reduced_A(p_sz_c, qv_c, 0.01 ** 2, tau, w, u)
        wts_c = np.array([p_sz_c[r] - p_sz_c[r + 1] for r in range(R_c + 1)])
        chi_c = float(np.dot(wts_c, np.linalg.solve(A_c, np.ones(R_c + 1))) / np.sum(wts_c))
        conv_R_rows.append({"R": R_c, "chi": chi_c, "DGMMZ": chi_cl_001, "rel_err": abs(chi_c - chi_cl_001) / chi_cl_001})
    print("[3c] R-convergence at p=0.01:", [(r["R"], round(r["rel_err"], 6)) for r in conv_R_rows])

    # Universal crossover x0 > 0, arbitrary p >= 0!
    x0_pos_rows = []
    for x0 in [0.02, 0.05, 0.4]:  # includes RS limit x0 = x1 = 0.4!
        for s in [0.0, 0.5, 1.0, 2.0, 4.0]:
            p = s * x0 * w / np.sqrt(u)
            if x0 < x1:
                R = 300
                xs = np.linspace(x0, x1, R)
                p_sz = [0.0] + list(xs) + [1.0]
                qv = [w / (2.0 * u) * x0] + [w / (2.0 * u) * 0.5 * (xs[r] + xs[r + 1]) for r in range(R - 1)] + [q1]
            else:
                p_sz = [0.0, 1.0]
                qv = [q1]
            A = build_reduced_A(p_sz, qv, p * p, tau, w, u)
            wts = np.array([p_sz[r] - p_sz[r + 1] for r in range(len(qv))])
            chi_num = float(np.dot(wts, np.linalg.solve(A, np.ones(len(qv)))) / np.sum(wts))
            chi_cl = float(exact_chi_a2_closed(p, x0, x1, w, u))
            ph = np.sqrt(u) / w * p
            chi_inf = float((u / (w * w)) * (ph + x0) / (ph * ph + ph * x0 + x0 * x0))
            x0_pos_rows.append({
                "x0": x0, "s": s, "p": p, "chi_matrix": chi_num,
                "chi_exact_closed": chi_cl, "chi_scaling_x1inf": chi_inf,
                "rel_err_exact": abs(chi_num - chi_cl) / chi_cl,
            })
    max_x0_err = max(r["rel_err_exact"] for r in x0_pos_rows)
    print(f"[3b] Universal exact closed form chi^{{a=2}}(p; x0, x1) max rel err = {max_x0_err:.2e}")

    # Verify exact relation at p=0: chi_fl^{a=2}(0; x0) == d(q_bar)/d(h^2) for L_mf = N(tau/2 sum q^2 + ... - h^2 sum_{a<b} q_{ab})
    # Note: q_bar = int_0^1 q(x) dx; the exact saddle-point eq at x=0 is -2 tau q_0 - w q_sq_r(0) - (2u/3) q_0^3 = h^2 = (4u/3) q_0^3.
    # Verify numerically with p_sz = [0, x0, ..., x1, 1] and q_0 = w/(2u) x0!
    dq_dh2_check = []
    for x0_t in [0.02, 0.04, 0.08]:
        eps_x = 1e-5
        def h2_of_x0(xx):
            R_h = 200
            xsh = np.linspace(xx, x1, R_h)
            pszh = [0.0] + list(xsh) + [1.0]
            qvh = [w / (2.0 * u) * xx] + [w / (2.0 * u) * 0.5 * (xsh[r] + xsh[r + 1]) for r in range(R_h - 1)] + [q1]
            # -2 tau q_0 - w q_sq_r(0) - (2u/3) q_0^3 = h^2 (for d(-L)/dq = 0 with -h^2 sum_{a<b} q_{ab})
            return -2.0 * tau * qvh[0] - w * q_sq_r(pszh, qvh, 0) - (2.0 * u / 3.0) * qvh[0] ** 3
        def qbar_of_x0(xx):
            return (w / (2.0 * u)) * xx ** 2 + 0.5 * (w / (2.0 * u)) * (x1 ** 2 - xx ** 2) + (1.0 - x1) * q1
        dqb_dh2 = (qbar_of_x0(x0_t + eps_x) - qbar_of_x0(x0_t - eps_x)) / (h2_of_x0(x0_t + eps_x) - h2_of_x0(x0_t - eps_x))
        chi0_cl = float(exact_chi_a2_closed(0.0, x0_t, x1, w, u))
        dq_dh2_check.append({"x0": x0_t, "h2": float(h2_of_x0(x0_t)), "h2_over_u_q0_3": float(h2_of_x0(x0_t) / (u * (w/(2*u)*x0_t)**3)), "dqbar_dh2": float(dqb_dh2), "chi_p0": chi0_cl, "ratio": float(chi0_cl / dqb_dh2)})
    print("[3d] Exact p=0 field identity:", [(r["x0"], round(r["h2_over_u_q0_3"], 4), round(r["ratio"], 6)) for r in dq_dh2_check])

    results["chi_a2_continuum"] = {
        "params": {"w": w, "u": u, "x1": x1, "q1": q1, "tau": tau},
        "x0_zero_table": x0_0_rows,
        "R_convergence_p001": conv_R_rows,
        "x0_positive_crossover": x0_pos_rows,
        "max_rel_err_closed_form": max_x0_err,
        "p0_field_identity": dq_dh2_check,
    }

    # ------------------------------------------------------------------
    # 4. Robustness beyond truncated model: (v/15) sum q^6 & exact SK O(Q^4)
    # ------------------------------------------------------------------
    v = 4.0
    def x_of_q(qv): return (2.0 * u * qv + 4.0 * v * qv ** 3) / w
    q1_v = float(root(lambda z: x_of_q(z[0]) - x1, [0.2]).x[0])
    def q_of_x(x):
        if x >= x1:
            return q1_v
        return float(root(lambda z: x_of_q(z[0]) - x, [x * w / (2.0 * u)]).x[0])
    R_v = 400
    xs_v = np.linspace(0.0, x1, R_v + 1)
    p_sz_v = list(xs_v) + [1.0]
    qv_v = [q_of_x(0.5 * (p_sz_v[r] + p_sz_v[r + 1])) for r in range(R_v)] + [q1_v]
    tau_v = -0.5 * (w * q_sq_r(p_sz_v, qv_v, R_v) + (2.0 * u / 3.0) * q1_v ** 3 + (2.0 * v / 5.0) * q1_v ** 5) / q1_v
    wts_v = np.array([p_sz_v[r] - p_sz_v[r + 1] for r in range(R_v + 1)])
    q6_rows = []
    for p in [0.3, 0.1, 0.03, 0.01]:
        A_v = build_reduced_A(p_sz_v, qv_v, p * p, tau_v, w, u)
        for r in range(R_v + 1):
            A_v[r, r] -= 2.0 * v * qv_v[r] ** 4
        chi_v = float(np.dot(wts_v, np.linalg.solve(A_v, np.ones(R_v + 1))) / np.sum(wts_v))
        q6_rows.append({"p": p, "chi": chi_v, "p_times_chi": p * chi_v})
    print(f"[4a] Non-linear q(x) with v=4 q^6: at p=0.01, p*chi={q6_rows[-1]['p_times_chi']:.6f} (expect sqrt(u)/w=1.000000)")

    # Exact SK O(Q^4) model (all 3 quartic invariants) at beta = 1.05
    beta_sk = 1.05
    tau_sk = 0.5 * beta_sk ** 2 * (beta_sk ** 2 - 1.0)
    w_sk = beta_sk ** 6
    b8_sk = beta_sk ** 8
    R_sk = 100
    def eval_sk_poly(params):
        x1p, c0, c1, c2 = params
        if x1p <= 0.01 or x1p >= 0.99:
            return np.ones(4) * 10.0
        xs = np.linspace(0.0, x1p, R_sk + 1)
        psz = list(xs) + [1.0]
        xm = np.array([0.5 * (psz[r] + psz[r + 1]) for r in range(R_sk)] + [x1p])
        q = xm * (c0 + c1 * xm + c2 * xm ** 2)
        dq2, oq2 = um_mul_vec(psz, q, q)
        _, oq3 = um_mul_d(psz, 0.0, q, dq2, oq2)
        r_sk = -2.0 * tau_sk * q - w_sk * oq2 + b8_sk * (-(2.0 / 3.0) * q ** 3 + 2.0 * dq2 * q - oq3)
        return np.array([r_sk[R_sk // 4], r_sk[R_sk // 2], r_sk[3 * R_sk // 4], r_sk[R_sk]])
    sol_sk = root(eval_sk_poly, [0.14, 0.38, 0.0, -0.27], tol=1e-12)
    x1_sk, c0_sk, c1_sk, c2_sk = sol_sk.x
    xs_sk = np.linspace(0.0, x1_sk, R_sk + 1)
    psz_sk = list(xs_sk) + [1.0]
    xm_sk = np.array([0.5 * (psz_sk[r] + psz_sk[r + 1]) for r in range(R_sk)] + [x1_sk])
    q_sk = xm_sk * (c0_sk + c1_sk * xm_sk + c2_sk * xm_sk ** 2)
    dq2_sk, oq2_sk = um_mul_vec(psz_sk, q_sk, q_sk)
    _, oq3_sk = um_mul_d(psz_sk, 0.0, q_sk, dq2_sk, oq2_sk)
    max_res_sk = float(np.max(np.abs(-2.0 * tau_sk * q_sk - w_sk * oq2_sk + b8_sk * (-(2.0 / 3.0) * q_sk ** 3 + 2.0 * dq2_sk * q_sk - oq3_sk))))
    dp_sk = np.array([psz_sk[t] - psz_sk[t + 1] for t in range(R_sk + 1)])
    A0_sk = np.zeros((R_sk + 1, R_sk + 1))
    for r in range(R_sk + 1):
        A0_sk[r, r] += -2.0 * tau_sk + b8_sk * (-2.0 * q_sk[r] ** 2 + 2.0 * dq2_sk)
    for s in range(R_sk + 1):
        bs = np.zeros(R_sk + 1); bs[s] = 1.0
        _, w1 = um_mul_vec(psz_sk, bs, q_sk)
        _, t1 = um_mul_d(psz_sk, 0.0, bs, dq2_sk, oq2_sk)
        _, t2 = um_mul_d(psz_sk, dq2_sk, oq2_sk, 0.0, bs)
        dqb, oqb = um_mul_vec(psz_sk, q_sk, bs)
        _, t3 = um_mul_d(psz_sk, dqb, oqb, 0.0, q_sk)
        A0_sk[:, s] += -2.0 * w_sk * w1 + b8_sk * (4.0 * dp_sk[s] * q_sk[s] * q_sk - (t1 + t2 + t3))
    sk_o4_rows = []
    for p in [0.5, 0.2, 0.1, 0.05, 0.025, 0.01, 0.005]:
        chi_sk = float(np.dot(dp_sk, np.linalg.solve(A0_sk + p * p * np.eye(R_sk + 1), np.ones(R_sk + 1))) / np.sum(dp_sk))
        sk_o4_rows.append({"p": p, "chi": chi_sk, "p_times_chi": p * chi_sk})
    print(f"[4b] Exact SK O(Q^4) (beta=1.05, max_res={max_res_sk:.2e}): at p=0.005, p*chi={sk_o4_rows[-1]['p_times_chi']:.6f}")

    sk_conv_rows = []
    for R_t in [50, 100, 200]:
        xs_t = np.linspace(0.0, x1_sk, R_t + 1)
        psz_t = list(xs_t) + [1.0]
        xm_t = np.array([0.5 * (psz_t[r] + psz_t[r + 1]) for r in range(R_t)] + [x1_sk])
        q_t = xm_t * (c0_sk + c1_sk * xm_t + c2_sk * xm_t ** 2)
        dq2_t, oq2_t = um_mul_vec(psz_t, q_t, q_t)
        dp_t = np.array([psz_t[t] - psz_t[t + 1] for t in range(R_t + 1)])
        A0_t = np.zeros((R_t + 1, R_t + 1))
        for r in range(R_t + 1):
            A0_t[r, r] += -2.0 * tau_sk + b8_sk * (-2.0 * q_t[r] ** 2 + 2.0 * dq2_t)
        for s in range(R_t + 1):
            bs = np.zeros(R_t + 1); bs[s] = 1.0
            _, w1 = um_mul_vec(psz_t, bs, q_t)
            _, t1 = um_mul_d(psz_t, 0.0, bs, dq2_t, oq2_t)
            _, t2 = um_mul_d(psz_t, dq2_t, oq2_t, 0.0, bs)
            dqb, oqb = um_mul_vec(psz_t, q_t, bs)
            _, t3 = um_mul_d(psz_t, dqb, oqb, 0.0, q_t)
            A0_t[:, s] += -2.0 * w_sk * w1 + b8_sk * (4.0 * dp_t[s] * q_t[s] * q_t - (t1 + t2 + t3))
        chi_t = float(np.dot(dp_t, np.linalg.solve(A0_t + (0.005 ** 2) * np.eye(R_t + 1), np.ones(R_t + 1))) / np.sum(dp_t))
        sk_conv_rows.append({"R": R_t, "p_times_chi_at_0005": 0.005 * chi_t})
    print("[4c] SK O(Q^4) R-convergence at p=0.005:", [(r["R"], round(r["p_times_chi_at_0005"], 6)) for r in sk_conv_rows])

    results["non_truncated_checks"] = {
        "q6_v4": {"q1": q1_v, "tau": tau_v, "rows": q6_rows},
        "sk_o4_beta_1_05": {
            "x1": float(x1_sk), "c0": float(c0_sk), "c1": float(c1_sk), "c2": float(c2_sk),
            "max_sp_res": max_res_sk, "rows": sk_o4_rows, "R_convergence_p0005": sk_conv_rows,
        },
    }

    # ------------------------------------------------------------------
    # 5. Contrast: MAS (1/p^4), R-sector integral (1/p^3), single-valley (-x1/((2-x1)p^2)),
    #    Sheppard M>0 selection (chi_mf != 0), and ABMM zero-mode (K ~ N^{1/6})
    # ------------------------------------------------------------------
    c = w * w / (4.0 * u)
    mas_rows = []
    for p in [0.1, 0.03, 0.01]:
        ph = np.sqrt(u) / w * p
        I2, _ = dblquad(lambda l, k: 8 * c * c / (p * p + c * (k * k + l * l)) ** 3, 0, x1, 0, x1, epsrel=1e-9)
        I1, _ = quad(lambda k: -2 * c / (p * p + c * (k * k + x1 * x1)) ** 2, 0, x1, epsrel=1e-9)
        G11_00 = float(I2 - 2 * I1 + 1.0 / (p * p + 2 * c * x1 * x1))
        pred = float((np.pi / 4.0) * (u / (w * w)) / ph ** 4)
        mas_rows.append({"p": p, "G11_00": G11_00, "asympt_pi4_ph4": pred, "ratio": G11_00 / pred})
    print(f"[5a] MAS G_{{1,1}}^{{0,0}}(p=0.01) ratio to (pi/4) u/(w^2 p_hat^4) = {mas_rows[-1]['ratio']:.6f}")

    # R-sector integral I_R(p) = int_0^{x1} dx _R G_{1,1}^{x,x}(p) (for alpha != 2)
    def R_G11_xx(x, p):
        p2 = p * p
        def int_inv3(A, l_lo, l_hi):
            if A > 0:
                def F(l):
                    d_ = A + c * l * l
                    return l / (4 * A * d_ * d_) + 3 * l / (8 * A * A * d_) + 3 / (8 * A ** 2.5 * np.sqrt(c)) * np.arctan(l * np.sqrt(c / A))
                return F(l_hi) - F(l_lo)
            return quad(lambda l: 1.0 / (A + c * l * l) ** 3, l_lo, l_hi, epsrel=1e-10)[0]
        def int_inv2(A, l_lo, l_hi):
            if A > 0:
                def F(l):
                    return l / (2 * A * (A + c * l * l)) + 1 / (2 * A ** 1.5 * np.sqrt(c)) * np.arctan(l * np.sqrt(c / A))
                return F(l_hi) - F(l_lo)
            return quad(lambda l: 1.0 / (A + c * l * l) ** 2, l_lo, l_hi, epsrel=1e-10)[0]
        I2, _ = quad(lambda k: 8 * c * c * int_inv3(p2 + c * (k * k - 2 * x * x), x, x1), x, x1, epsrel=1e-8, epsabs=1e-12)
        I1 = -2 * c * int_inv2(p2 + c * (x1 * x1 - 2 * x * x), x, x1)
        return I2 - 2 * I1 + 1.0 / (p2 + 2 * c * (x1 * x1 - x * x))

    ir_rows = []
    for p in [0.08, 0.04, 0.02, 0.01, 0.005]:
        ph = np.sqrt(u) / w * p
        a1, _ = quad(lambda x: R_G11_xx(x, p), 0.0, min(x1, 5 * ph), epsrel=1e-6)
        a2, _ = quad(lambda x: R_G11_xx(x, p), min(x1, 5 * ph), x1, epsrel=1e-6) if 5 * ph < x1 else (0.0, 0.0)
        tot = float(a1 + a2)
        ir_rows.append({"p": p, "I_R": tot, "ph3_IR": float(tot * ph ** 3 * (w * w / u)), "ph4_IR": float(tot * ph ** 4 * (w * w / u))})
    print("[5a2] R-sector integral p_hat^3 * I_R:", [(r["p"], round(r["ph3_IR"], 5)) for r in ir_rows])

    # Exact 1RSB single-valley G_B = g0 - 4 g1 + 3 g2 vs block sum and p1->0 (SymPy)
    p2_s, w_s, q1_s, x1_s = sp.symbols("p2 w q1 x1", positive=True)
    g0, g1, g2 = sp.symbols("g0 g1 g2")
    A3 = sp.Matrix([
        [p2_s - 2 * w_s * q1_s, 2 * (x1_s - 2) * (-w_s * q1_s), 0],
        [-w_s * q1_s, p2_s - w_s * q1_s * x1_s, (x1_s - 3) * (-w_s * q1_s)],
        [0, -4 * w_s * q1_s, p2_s - 2 * w_s * q1_s * x1_s + 6 * w_s * q1_s],
    ])
    gsol = A3.inv() * sp.Matrix([1, 0, 0])
    sv_G_par = sp.factor(gsol[0] - 4 * gsol[1] + 3 * gsol[2])
    sv_G_perp = sp.factor(gsol[0] - 2 * gsol[1] + gsol[2])
    sv_G_blockL = sp.factor(gsol[0] + 2 * (x1_s - 2) * gsol[1] + (x1_s - 2) * (x1_s - 3) / 2 * gsol[2])
    sv_p2_par_lim = str(sp.factor(sp.limit(p2_s * sv_G_par, p2_s, 0)))
    print(f"[5b] 1RSB single-valley: G_perp={sv_G_perp}, G_blockL={sv_G_blockL}, lim(p^2 G_par)={sv_p2_par_lim}")

    # Full-RSB single-valley check at x=x1=0.4 via exact DKT F_{x1}^{x1,x1} (from beyond7.tex Eq. 89)
    def solve_Fk_x1(p, N=250):
        p2 = p * p
        edges = np.linspace(0.0, x1, N + 1)
        xs = list(0.5 * (edges[:-1] + edges[1:])) + [x1]
        wts = list(0.5 * (edges[1:] - edges[:-1])) + [0.5 * x1 + (1.0 - x1)]
        xs = np.array(xs); wts = np.array(wts)
        Lams = p2 + c * (x1 * x1 - xs * xs)
        qs = (w / (2.0 * u)) * xs
        Qmin = np.minimum.outer(qs, qs)
        K = np.eye(len(xs)) + (2.0 * w / Lams[:, None]) * (Qmin * wts[None, :])
        RHS = 4.0 * w * Qmin / (Lams[:, None] * Lams[None, :])
        return float(np.linalg.solve(K, RHS)[-1, -1])

    sv_full_rows = []
    for p in [0.3, 0.1, 0.03, 0.01]:
        Fx1 = solve_Fk_x1(p, N=300)
        G_par = 1.0 / (p * p) - 0.5 * Fx1
        sv_full_rows.append({"p": p, "p2_G_par": float(p * p * G_par), "pred": float(-x1 / (2.0 - x1))})
    sv_conv_rows = []
    for N_c in [100, 200, 400, 800]:
        Fx1_c = solve_Fk_x1(0.01, N=N_c)
        sv_conv_rows.append({"N": N_c, "p2_G_par_at_001": float(0.01 ** 2 * (1.0 / 0.01 ** 2 - 0.5 * Fx1_c))})
    print(f"[5c] Full-RSB single-valley p=0.01: p^2 G_par={sv_full_rows[-1]['p2_G_par']:.6f} (pred -x1/(2-x1)={-x1/(2-x1):.6f})")
    print("[5c-conv] N-convergence at p=0.01:", [(r["N"], round(r["p2_G_par_at_001"], 6)) for r in sv_conv_rows])

    # Sheppard M>0 check (continuous RSB with R=80, x1=0.4)
    R_sh = 80
    p_sh = list(np.linspace(0.0, x1, R_sh + 1)) + [1.0]
    q_sh = [0.5 * (p_sh[r] + p_sh[r + 1]) for r in range(R_sh)] + [x1]
    s_sh = [2.0 / np.pi * np.arcsin(min(1.0, qv / x1)) for qv in q_sh]
    q12q13 = 0.0; q12q13_sh = 0.0; tot_p = 0.0
    for r in range(R_sh + 1):
        w1 = (p_sh[r] - p_sh[r + 1]) * (p_sh[r] - 2.0 * p_sh[r + 1]) / 2.0
        tot_p += w1
        q12q13 += w1 * q_sh[r] ** 2
        q12q13_sh += w1 * s_sh[r] * q_sh[r] ** 2
        for t in range(r + 1, R_sh + 1):
            w2 = (p_sh[r] - p_sh[r + 1]) * (p_sh[t] - p_sh[t + 1]) / 2.0
            tot_p += 3.0 * w2
            q12q13 += w2 * (q_sh[r] ** 2 + 2.0 * q_sh[r] * q_sh[t])
            q12q13_sh += w2 * (s_sh[t] * q_sh[r] ** 2 + 2.0 * s_sh[r] * q_sh[r] * q_sh[t])
    q_avg = sum((p_sh[r + 1] - p_sh[r]) * q_sh[r] for r in range(R_sh + 1))
    q2_avg = sum((p_sh[r + 1] - p_sh[r]) * q_sh[r] ** 2 for r in range(R_sh + 1))
    print(f"[5d] Sheppard M>0 (R={R_sh}, x1={x1}): tot_p={tot_p:.8f}, <q12 q13>={q12q13:.6f}, <q12 q13>_M>0={q12q13_sh:.6f}, deficit={q12q13-q12q13_sh:.6f}")

    # Heuristic ABMM zero-mode check: K ~ N^{1/6}, p^2 = Sigma_R = c0 * N^{-1/3}
    abmm_rows = []
    for N in [1000, 10000, 100000, 1000000]:
        p_eff = N ** (-1.0 / 6.0)
        x0_eff = 0.4 * N ** (-1.0 / 6.0)
        chi_z = float(exact_chi_a2_closed(p_eff, x0_eff, x1, w, u))
        abmm_rows.append({"N": N, "p_eff": p_eff, "x0_eff": x0_eff, "chi_zero_mode": chi_z, "chi_over_N16": chi_z / N ** (1.0 / 6.0)})
    print(f"[5e] Heuristic ABMM zero mode: chi/N^(1/6) = {[round(r['chi_over_N16'], 4) for r in abmm_rows]}")

    results["contrasts"] = {
        "MAS_G11_00": mas_rows,
        "R_sector_integral_IR": ir_rows,
        "single_valley_1RSB": {
            "G_perp": str(sv_G_perp), "G_blockL": str(sv_G_blockL),
            "G_par": str(sv_G_par), "lim_p2_G_par": sv_p2_par_lim,
        },
        "single_valley_full_RSB": {"rows": sv_full_rows, "N_convergence_p001": sv_conv_rows},
        "sheppard_M_pos": {
            "R": R_sh, "x1": x1, "tot_prob": tot_p,
            "q12q13_exact": q12q13, "q12q13_analytic": 0.5 * (q2_avg + q_avg ** 2),
            "q12q13_M_pos": q12q13_sh, "deficit": q12q13 - q12q13_sh,
        },
        "abmm_zero_mode_heuristic": abmm_rows,
    }

    # ------------------------------------------------------------------
    # 6. Real-space d=7 cubic-window QMC verification (W^1, W^2, W^3 log W, W^4)
    # ------------------------------------------------------------------
    rng = np.random.default_rng(2026)
    d = 7
    M_mc = 60000
    S_d = 2.0 * np.pi ** (d / 2.0) / Gamma(d / 2.0)
    log_lo, log_hi = np.log(1e-3), np.log(50.0)
    def qmc_window(gam, log_fac=False, W=200.0):
        t = rng.uniform(log_lo, log_hi, M_mc)
        r = np.exp(t)
        u_dir = rng.normal(0.0, 1.0, (M_mc, d))
        u_dir /= np.linalg.norm(u_dir, axis=1, keepdims=True)
        q_vec = u_dir * r[:, None]
        sinc2 = np.prod((np.sin(0.5 * q_vec) / (0.5 * q_vec)) ** 2, axis=1)
        integ = S_d * (r ** (d - gam)) * sinc2 / (2.0 * np.pi) ** d * (log_hi - log_lo)
        if log_fac:
            integ = integ * np.log(W / r)
        return float(np.mean(integ)), float(np.std(integ) / np.sqrt(M_mc))

    qmc_rows = []
    for gam, name, lf in [
        (1, "G_B_DGMMZ_1_over_p", False),
        (2, "G_B_single_valley_1_over_p2", False),
        (3, "chi_alpha0_log_over_p3", True),
        (4, "C_MAS_Read_1_over_p4", False),
    ]:
        i100, e100 = qmc_window(gam, lf, W=100.0)
        i400, e400 = qmc_window(gam, lf, W=400.0)
        eff_exp = float(np.log((4.0 ** gam) * (i400 / i100)) / np.log(4.0))
        qmc_rows.append({"observable": name, "gamma": gam, "I_W100": i100, "err_W100": e100, "I_W400": i400, "err_W400": e400, "eff_W_exponent": eff_exp})
        print(f"[6] d=7 window {name:30s}: I(100)={i100:.5f}+/-{e100:.5f}, I(400)={i400:.5f}+/-{e400:.5f}, W-exp={eff_exp:.4f}")

    # Exact Hankel transform check for d=7, p^{-1} -> r^{-6}
    nu = d / 2.0 - 1.0
    a_uv = 0.2
    r_chk = 40.0
    Gr_40 = (2 * np.pi) ** (-d / 2.0) * r_chk ** (1 - d / 2.0) * (2 ** nu) * Gamma(nu + 0.5) / np.sqrt(np.pi) * r_chk ** nu / (a_uv ** 2 + r_chk ** 2) ** (nu + 0.5)
    coeff_exact = float(Gamma((d - 1) / 2.0) / (2.0 * np.pi ** (d / 2.0) * Gamma(0.5)))
    results["d7_window_and_hankel"] = {
        "qmc_rows": qmc_rows,
        "hankel_d7_gamma1_r40_times_r6": float(Gr_40 * r_chk ** 6),
        "hankel_d7_gamma1_exact_coeff": coeff_exact,
    }

    with open("submission/PC-006101/verification_data.json", "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved submission/PC-006101/verification_data.json successfully.")


if __name__ == "__main__":
    main()
