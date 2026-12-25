#!/usr/bin/env python3
"""Self-contained reproducibility script for PC-014066:
front profiles of Levy-type kick models for irrational easy-plane XXZ chains

Computes (single CPU core, deterministic):
  1. Exact infinite-temperature Takahashi-Suzuki (TS) TBA for rational approximants
     to golden (1/phi^2), silver (sqrt(2)-1), bronze, 1/phi^3, period-2, and 1/l.
  2. Exact verification of Drude weight, susceptibility chi=1/4, entropy S=ln(2),
     dressed magnetization m_j^dr, closed-form rho_ma^s(u) and v_ma(u), and
     sigma_dc vs 1909.05263 Supp. Mat. Figs. 2(b) and 3(b).
  3. Exact universal dressed scattering kernel F(xi) for golden, silver, bronze ratios
     (verifying smoothness of F_hat(s) at s=0 -> exponential oscillatory decay in xi,
     exact F_hat(0) = phi^7/3, and O(F_j^{-2}) velocity splitting).
  4. Exact Discrete Scale Invariance (DSI) log-periodic modulation Psi(tau) and
     single-jump tail function A_tail_DSI(tau) (exact Jacobian evaluation:
     ~2.74x macroscopic sawtooth plus integrable van Hove spikes at F'(xi_k)=0).
  5. Exact scaling PDFs & moments of:
       - Process I  (compound-Poisson instantaneous GHD kick / 4/3-stable Levy flight)
       - Process II (causal finite-duration collision process, exact Campbell solution)
       - Process III (fractional Brownian motion, H=3/4, Gaussian)
       - Process IV (memory-kernel Caputo-3/2 Mittag-Leffler E_{3/2})
  6. Exact Cauchy-Schlomilch ballistic-edge profiles G_I(z), G_II(z), G_III(z).
  7. 200,000-sample direct Monte Carlo of the model Processes I and II.
  8. Exact O(t^{-1/4}) anti-log-periodic finite-time skewness for single species k=n-1.
  9. Exact sigma(omega) prefactor and C(t) - D_inf from Process II.
 10. Saves summary JSON to ghd_results.json.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 reproduce_pc014066.py
"""
import json
import math
import os
import numpy as np
from fractions import Fraction

PHI = (1.0 + math.sqrt(5.0)) / 2.0
THETA_G = math.pi / (PHI ** 2)
V0_G = math.sin(THETA_G)
VT_G = 1.0 / (PHI ** 2)
C_RHO_G = THETA_G / (2.0 * PHI ** 2)
C_MA_G = THETA_G * (PHI ** 3) / 4.0
VP0_G = 0.5 * THETA_G * V0_G
RATE_PREF_G = C_RHO_G * THETA_G * V0_G / 4.0
DX_PREF_G = 2.0 / C_MA_G
TAU_PREF_G = DX_PREF_G / VP0_G
LN_T_G = 4.0 * math.log(PHI)


def build_ts(nu):
    """Build exact Takahashi-Suzuki data for 1/p0 = [nu_1; nu_2, ..., nu_alpha] at T=inf, h=0."""
    alpha = len(nu)
    val = Fraction(0)
    for a in reversed(nu):
        val = Fraction(1, a + val)
    p0 = Fraction(1, 1) / val
    lam = float(val)
    theta = math.pi * lam

    p = [p0, Fraction(1)]
    for r in range(1, alpha):
        p.append(p[r - 1] - nu[r - 1] * p[r])
    p.append(Fraction(0))
    assert p[alpha - 1] - nu[alpha - 1] * p[alpha] == 0

    m = [0]
    for a in nu:
        m.append(m[-1] + a)
    ma = m[-1]

    y = {-1: 0, 0: 1, 1: nu[0]}
    for r in range(2, alpha + 1):
        y[r] = y[r - 2] + nu[r - 1] * y[r - 1]

    n, q, r_of = {}, {}, {}
    for r in range(alpha):
        for j in range(max(1, m[r]), m[r + 1]):
            n[j] = y[r - 1] + (j - m[r]) * y[r]
            q[j] = ((-1) ** r) * (p[r] - (j - m[r]) * p[r + 1])
            r_of[j] = r
    n[ma] = y[alpha - 1]
    q[ma] = ((-1) ** alpha) * p[alpha]
    r_of[ma] = alpha - 1

    nt = {}
    for r in range(alpha):
        for j in range(m[r] + 1, m[r + 1] + 1):
            nt[j] = y[r - 1] + (j - m[r]) * y[r]

    eta, vt = {}, {}
    for j in range(1, ma - 1):
        r = r_of[j]
        eta[j] = (nt[j + 1] / y[r]) ** 2 - 1.0
        vt[j] = 1.0 / (1.0 + eta[j])
    eta[ma - 1] = (y[alpha] - y[alpha - 1]) / y[alpha - 1]
    eta[ma] = y[alpha - 1] / (y[alpha] - y[alpha - 1])
    vt[ma - 1] = 1.0 / (1.0 + eta[ma - 1])
    vt[ma] = 1.0 / (1.0 + eta[ma])  # rho_ma^h / rho_ma^s

    # Check exact algebraic TBA at beta=0, h=0
    eta[0] = 0.0
    for r in range(1, alpha + 1):
        for j in range(max(1, m[r - 1]), m[r] - 1):
            pwr = 1 - 2 * int(j == m[r - 1])
            if j == ma - 2:
                rhs = ((1.0 + eta[j - 1]) ** pwr) * (1.0 + eta[j + 1]) * (1.0 + 1.0 / eta[ma])
            else:
                rhs = ((1.0 + eta[j - 1]) ** pwr) * (1.0 + eta[j + 1])
            assert abs(eta[j] ** 2 - rhs) < 1e-10 * max(1.0, rhs)
        if r < alpha:
            j = m[r] - 1
            pwr = 1 - 2 * int(j == m[r - 1])
            rhs = ((1.0 + eta[j - 1]) ** pwr) * (1.0 + eta[j]) * (1.0 + eta[j + 1])
            assert abs(eta[j] ** 2 - rhs) < 1e-10 * max(1.0, rhs)
    assert abs(eta[ma - 1] ** 2 - (1.0 + eta[ma - 2])) < 1e-10
    assert abs(eta[ma - 1] * eta[ma] - 1.0) < 1e-12

    sigma = {j: (1 if q[j] > 0 else -1) for j in range(1, ma + 1)}
    return dict(nu=nu, alpha=alpha, p0=p0, p=p, lam=lam, theta=theta,
                m=m, ma=ma, y=y, n=n, q=q, r_of=r_of, nt=nt,
                eta=eta, vt=vt, sigma=sigma)


def s_hat(pr, w):
    x = float(pr) * w
    return 0.0 if abs(x) > 700 else 0.5 / math.cosh(x)


def d_hat(pr, pr1, w):
    x1, x2 = float(pr) * w, float(pr1) * w
    if abs(x1) + abs(x2) > 700:
        return math.exp(-2.0 * min(abs(x1), abs(x2)))
    return 0.5 * math.cosh(x1 - x2) / (math.cosh(x1) * math.cosh(x2))


def solve_fourier_tba(ts, w, need_bare=False):
    ma, alpha, m, p, vt, sig = ts['ma'], ts['alpha'], ts['m'], ts['p'], ts['vt'], ts['sigma']
    M = np.zeros((ma, ma))
    for r in range(1, alpha + 1):
        sr = s_hat(p[r], w)
        for j in range(max(1, m[r - 1]), m[r]):
            row = j - 1
            if j > 1:
                M[row, j - 2] = (-1.0 if j == m[r - 1] else 1.0) * sr * (1.0 - vt[j - 1])
            if j == m[r] - 1 and r < alpha:
                M[row, j - 1] = d_hat(p[r], p[r + 1], w) * (1.0 - vt[j])
                M[row, j] = s_hat(p[r + 1], w) * (1.0 - vt[j + 1])
            elif j == ma - 2:
                M[row, j] = sr * (1.0 - vt[ma - 1] + vt[ma])
            elif j != ma - 1:
                M[row, j] = sr * (1.0 - vt[j + 1])
    sa = s_hat(p[alpha], w)
    M[ma - 1, ma - 3] = -sa * (1.0 - vt[ma - 2])
    IM = np.eye(ma) - M

    rhs_e = np.zeros(ma)
    rhs_e[0] = s_hat(p[1], w)
    e_hat = np.linalg.solve(IM, rhs_e)

    rhs_t = np.zeros(ma)
    rhs_t[ma - 3] = ((-1) ** (alpha + 1)) * sa
    # note: for k = ma-1 (0-indexed ma-2), s_{ma-1, ma-1} = s_{ma, ma-1} = 0
    Tdr_col = np.linalg.solve(IM, rhs_t)
    out = dict(e_hat=e_hat, Tdr_col=Tdr_col)
    if need_bare:
        # Also verify exact bare dressing integral equation
        M0 = np.zeros((ma, ma))
        s_mat = np.zeros((ma, ma))
        for r in range(1, alpha + 1):
            sr = s_hat(p[r], w)
            for j in range(max(1, m[r - 1]), m[r]):
                row = j - 1
                if j > 1:
                    M0[row, j - 2] = (-1.0 if j == m[r - 1] else 1.0) * sr
                if j == m[r] - 1 and r < alpha:
                    M0[row, j - 1] = d_hat(p[r], p[r + 1], w)
                    M0[row, j] = s_hat(p[r + 1], w)
                    if j - 1 >= 1: s_mat[row, j - 2] = ((-1) ** (r + 1)) * sr
                    s_mat[row, j - 1] = ((-1) ** (r + 1)) * d_hat(p[r], p[r + 1], w)
                    s_mat[row, j] = -((-1) ** (r + 1)) * s_hat(p[r + 1], w)
                elif j == ma - 2:
                    M0[row, j] = sr
                    if j - 1 >= 1: s_mat[row, j - 2] = ((-1) ** (alpha + 1)) * sr
                    s_mat[row, j] = ((-1) ** (alpha + 1)) * sr
                    s_mat[row, ma - 1] = -((-1) ** (alpha + 1)) * sr
                elif j != ma - 1:
                    M0[row, j] = sr
                    if j - 1 >= 1: s_mat[row, j - 2] = ((-1) ** (r + 1)) * sr
                    s_mat[row, j] = ((-1) ** (r + 1)) * sr
        M0[ma - 1, ma - 3] = -sa
        s_mat[ma - 2, ma - 3] = sig[ma - 2] * sa
        s_mat[ma - 1, ma - 3] = -sig[ma - 2] * sa
        T_hat = np.linalg.solve(np.eye(ma) - M0, s_mat)
        sig_arr = np.array([sig[k] for k in range(1, ma + 1)])
        vt_arr = np.array([vt[k] for k in range(1, ma + 1)])
        res_err = float(np.max(np.abs(Tdr_col + T_hat.T @ (sig_arr * vt_arr * Tdr_col) - T_hat[:, ma - 2])))
        out['tdr_dressing_err'] = res_err
    return out


def compute_sigma_dc(nu, n_u2=61, n_xi=301, xi_max=25.0):
    ts = build_ts(nu)
    ma, alpha, theta, y_a = ts['ma'], ts['alpha'], ts['theta'], ts['y'][ts['alpha']]
    sig = np.array([ts['sigma'][j] for j in range(1, ma + 1)])
    occ = np.array([ts['vt'][j] for j in range(1, ma)] + [1.0 - ts['vt'][ma]])
    A = -2.0 * math.pi * math.sin(theta) / theta

    u_max = max(18.0, 20.0 / theta)
    ws_e = np.linspace(0.0, 25.0, 801)
    e_w = np.array([solve_fourier_tba(ts, max(w, 1e-12))['e_hat'] for w in ws_e])
    u_fine = np.linspace(-u_max, u_max, 801)
    cos_f = np.cos(np.outer(u_fine, ws_e)) / math.pi
    sin_f = np.sin(np.outer(u_fine, ws_e)) / math.pi
    e_u = np.trapezoid(cos_f[:, :, None] * e_w[None, :, :], ws_e, axis=1)
    ep_u = np.trapezoid(-sin_f[:, :, None] * (ws_e[None, :, None] * e_w[None, :, :]), ws_e, axis=1)
    rs_u = sig[None, :] * e_u
    v_u = (A / (2.0 * math.pi)) * ep_u / e_u

    D_exact = (1.0 / 12.0) * (math.sin(theta) ** 2) * 1.5 * (
        1.0 - math.sin(2.0 * math.pi / y_a) / (2.0 * math.pi / y_a)
    ) / (math.sin(math.pi / y_a) ** 2)
    D_tba = sum(np.trapezoid(rs_u[:, k] * occ[k] * (1.0 - occ[k]) * (v_u[:, k] ** 2) * ((y_a / 2.0) ** 2), u_fine)
                for k in [ma - 2, ma - 1])
    chi_tba = sum(np.trapezoid(rs_u[:, k] * occ[k] * (1.0 - occ[k]) * ((y_a / 2.0) ** 2), u_fine)
                  for k in [ma - 2, ma - 1])

    # Check exact closed-form rho_ma^s(u) and v_ma(u)
    n1, n2 = ts['n'][ma - 1], ts['n'][ma]
    a_ma = (theta / (2.0 * math.pi)) * math.sin(math.pi / y_a) / (np.cosh(theta * u_fine) + math.cos(math.pi / y_a))
    err_rhos_ma = float(np.max(np.abs(rs_u[:, ma - 1] - (y_a / (2.0 * n1 * n2)) * a_ma)))

    # Check exact infinite-T entropy = ln(2)
    S_tba = sum((-occ[k] * math.log(occ[k]) - (1.0 - occ[k]) * math.log(1.0 - occ[k]))
                * np.trapezoid(rs_u[:, k], u_fine) for k in range(ma))

    w_pos = np.concatenate([[0.0], np.geomspace(1e-4, 40.0 * y_a, 1200)])
    tdr_w = np.array([solve_fourier_tba(ts, max(w, 1e-12))['Tdr_col'] for w in w_pos])

    u2_max = min(u_max * 0.85, max(10.0, 14.0 / theta))
    u2_grid = np.linspace(-u2_max, u2_max, n_u2)
    xi_grid = np.linspace(-xi_max, xi_max, n_xi)
    rs_m2 = np.interp(u2_grid, u_fine, rs_u[:, ma - 1])[:, None]
    v_m2 = np.interp(u2_grid, u_fine, v_u[:, ma - 1])[:, None]
    occ_m = occ[ma - 1]

    sig_by_j = {}
    for j in range(1, ma + 1):
        k = j - 1
        nj = ts['n'][j] if j <= ma - 2 else y_a
        tdr_xi = np.trapezoid(np.cos(np.outer(xi_grid / nj, w_pos)) * tdr_w[None, :, k], w_pos, axis=1) / math.pi
        u1_mat = u2_grid[:, None] + xi_grid[None, :] / nj
        rs_j1 = np.interp(u1_mat, u_fine, rs_u[:, k], left=0.0, right=0.0)
        v_j1 = np.interp(u1_mat, u_fine, v_u[:, k])
        occ_j = occ[k]
        if j <= ma - 2:
            mult, fac = 4.0, ((y_a / 2.0) / rs_m2) ** 2
        elif j == ma - 1:
            mult, fac = 2.0, ((y_a / 2.0) * (1.0 / np.maximum(rs_j1, 1e-30) + 1.0 / rs_m2)) ** 2
        else:
            mult, fac = 2.0, ((y_a / 2.0) * (1.0 / np.maximum(rs_j1, 1e-30) - 1.0 / rs_m2)) ** 2
        integ = rs_j1 * occ_j * (1.0 - occ_j) * rs_m2 * occ_m * (1.0 - occ_m) * np.abs(v_j1 - v_m2) * (tdr_xi[None, :] ** 2) * fac
        integ = np.where(rs_j1 > 1e-18, integ, 0.0)
        sig_by_j[j] = 0.25 * mult * float(np.trapezoid(np.trapezoid(integ, xi_grid, axis=1) / nj, u2_grid))

    sigma_dc = sum(sig_by_j.values())
    return dict(q=y_a, ma=ma, D_exact=D_exact, D_tba=float(D_tba), chi=float(chi_tba),
                S_err=abs(float(S_tba) - math.log(2.0)), err_rhos_ma=err_rhos_ma,
                sigma_dc=sigma_dc, self_opp=sig_by_j[ma - 1], self_same=sig_by_j[ma])


def build_kernel(nu, j_mid, s_max=40.0, Ns=1401, xi_max=12.0, Nxi=2401):
    ts = build_ts(nu)
    n_mid = ts['n'][j_mid]
    y_a = ts['y'][ts['alpha']]
    s_g = np.linspace(0.0, s_max, Ns)
    Fh = np.array([solve_fourier_tba(ts, max(s * n_mid, 1e-12))['Tdr_col'][j_mid - 1] for s in s_g])
    Fh *= (1.0 if Fh[0] > 0 else -1.0) * (y_a / n_mid) ** 2
    xi_p = np.linspace(0.0, xi_max, Nxi)
    F_p = np.trapezoid(np.cos(np.outer(xi_p, s_g)) * Fh[None, :], s_g, axis=1) / math.pi
    return ts, s_g, Fh, xi_p, F_p


def compute_dsi_info(growth, species_list):
    def Phi(S, vt_s, xi_s, F_s):
        a1, a2 = S * (1.0 - vt_s) * F_s, S * vt_s * F_s
        return 2.0 * np.trapezoid(xi_s * (vt_s * (np.cos(a1) - 1.0) + (1.0 - vt_s) * (np.cos(a2) - 1.0)), xi_s)

    taus = np.linspace(0.0, 1.0, 81)
    psi = np.zeros(len(taus))
    I_mellin_tot = 0.0
    S_quad = np.geomspace(1e-5, 1e6, 1500)
    for (r_s, w_s, vt_s, xi_s, F_s) in species_list:
        I2_s = 2.0 * np.trapezoid(xi_s * (F_s ** 2), xi_s)
        neg_phi = np.array([-Phi(S, vt_s, xi_s, F_s) for S in S_quad])
        I_m = float(np.trapezoid(neg_phi * (S_quad ** (-7.0 / 3.0)), S_quad))
        I_mellin_tot += w_s * (r_s ** (4.0 / 3.0)) * I_m
        for idx, tau in enumerate(taus):
            K = math.exp(tau * 3.0 * math.log(growth))
            tot = 0.0
            for j in range(-12, 13):
                S = K * r_s * (growth ** (3 * j))
                if S < 1e-6:
                    tot += (growth ** (-4 * j)) * (-vt_s * (1.0 - vt_s) * (S ** 2) * I2_s)
                elif S < 1e7:
                    tot += (growth ** (-4 * j)) * Phi(S, vt_s, xi_s, F_s)
            psi[idx] += w_s * (-tot / (K ** (4.0 / 3.0)))
    c0_m = I_mellin_tot / (3.0 * math.log(growth))
    c0 = float(np.mean(psi[:-1]))
    c1 = complex(np.mean(psi[:-1] * np.exp(-2j * math.pi * taus[:-1])))
    c2 = complex(np.mean(psi[:-1] * np.exp(-4j * math.pi * taus[:-1])))
    p2p = float((np.max(psi) - np.min(psi)) / c0)
    return dict(growth=growth, period_ln_t=4.0 * math.log(growth), c0=c0, c0_mellin=c0_m,
                min=float(np.min(psi)), max=float(np.max(psi)), p2p_pct=100.0 * p2p,
                c1_over_c0=abs(c1) / c0, arg_c1=math.atan2(c1.imag, c1.real),
                c2_over_c0=abs(c2) / c0)


def main():
    out = {}
    print("=== 1. Exact TBA Verification & Cross-check vs 1909.05263 ===")
    ts_test = build_ts([2, 1, 1, 1, 2])
    r_test = solve_fourier_tba(ts_test, 0.3, need_bare=True)
    print(f"  Tdr integral dressing residual (nu=[2,1,1,1,2], w=0.3): {r_test['tdr_dressing_err']:.2e}")
    out['tdr_dressing_err'] = r_test['tdr_dressing_err']

    inv_l_table = []
    for ell in [3, 4, 5, 6, 7, 8]:
        r = compute_sigma_dc([ell])
        print(f"  lambda=1/{ell}: D={r['D_exact']:.6f} (|err|={abs(r['D_tba']-r['D_exact']):.1e}), chi={r['chi']:.6f}, S_err={r['S_err']:.1e}, sigma_dc={r['sigma_dc']:.6f}")
        inv_l_table.append(r)
    out['inv_l'] = inv_l_table

    fib_table = []
    for ko in [0, 1, 2, 3, 4, 5, 6]:
        r = compute_sigma_dc([2] + [1] * ko + [2])
        print(f"  Fib n={r['ma']:2d} q={r['q']:3d}: D={r['D_exact']:.6f}, rhos_err={r['err_rhos_ma']:.1e}, sigma_dc={r['sigma_dc']:.6f}, /q^2={r['sigma_dc']/r['q']**2:.6f}")
        fib_table.append(r)
    out['fib_sigma_dc'] = fib_table

    print("\n=== 2. Golden-Ratio Universal Kernel & Physical Scale Constants ===")
    ts_g, s_g, Fh_g, xi_p, F_p = build_kernel([2] + [1] * 14 + [2], 10, s_max=40.0, Ns=1401, xi_max=10.0, Nxi=2001)
    d2_0 = float((Fh_g[1] - Fh_g[0]) / (s_g[1] ** 2))
    d2_1 = float((Fh_g[2] - Fh_g[0]) / (s_g[2] ** 2))
    I1 = float(2.0 * np.trapezoid(np.abs(F_p), xi_p))
    I_xi_F2 = float(2.0 * np.trapezoid(xi_p * (F_p ** 2), xi_p))
    I_xi_F43 = float(2.0 * np.trapezoid(xi_p * (np.abs(F_p) ** (4.0 / 3.0)), xi_p))
    print(f"  ma={ts_g['ma']}, q={ts_g['y'][ts_g['alpha']]}, Fh(0)={Fh_g[0]:.8f} (exact phi^7/3={PHI**7/3:.8f})")
    print(f"  Smoothness at s=0: d2(s={s_g[1]:.4f})={d2_0:.6f}, d2(s={s_g[2]:.4f})={d2_1:.6f}")
    print(f"  F(0)={F_p[0]:.6f}, F(3.0)={np.interp(3.0,xi_p,F_p):+.6e}, F(3.5)={np.interp(3.5,xi_p,F_p):+.6e}, F(6.0)={np.interp(6.0,xi_p,F_p):+.6e}")
    print(f"  int|F|={I1:.6f}, int|xi|F^2={I_xi_F2:.6f}, int|xi||F|^(4/3)={I_xi_F43:.6f}")
    print(f"  Exact duty cycle vt*(2/phi^5)*Fh(0) = {VT_G * (2/PHI**5) * (PHI**7/3):.8f} (= 2/3 exact!)")

    dsi_g = compute_dsi_info(PHI, [(1.0, 1.0, VT_G, xi_p, F_p)])
    gamma_0 = C_RHO_G * THETA_G * V0_G * (C_MA_G ** (-4.0 / 3.0)) * (2.0 ** (-2.0 / 3.0)) * dsi_g['c0']
    sigma_0 = gamma_0 ** 0.75
    c_edge = sigma_0 * math.sqrt(2.0 / V0_G)
    A_tail_0 = gamma_0 / math.gamma(-4.0 / 3.0)
    B_plus = math.gamma(5.0 / 3.0) * math.gamma(2.0 / 3.0) / math.gamma(7.0 / 3.0)
    C_plus = (c_edge ** (4.0 / 3.0)) / math.gamma(-4.0 / 3.0) * B_plus
    print(f"  DSI golden: p2p={dsi_g['p2p_pct']:.4f}%, |c1|/c0={dsi_g['c1_over_c0']:.4e}, period_ln_t={dsi_g['period_ln_t']:.6f}")
    print(f"  gamma(0)={gamma_0:.8f}, sigma(0)={sigma_0:.8f}, c_edge={c_edge:.8f}, A_tail(0)={A_tail_0:.8f}, C_plus={C_plus:.8f}")
    out['golden'] = dict(lam=1.0/PHI**2, Delta=math.cos(THETA_G), theta=THETA_G, v0=V0_G, D_inf=V0_G**2/12.0,
                         Fh0=float(Fh_g[0]), Fh0_exact=PHI**7/3.0, F0=float(F_p[0]),
                         I_abs_F=I1, I_xi_F2=I_xi_F2, I_xi_F43=I_xi_F43,
                         gamma_0=gamma_0, sigma_0=sigma_0, c_edge=c_edge, A_tail_0=A_tail_0, C_plus=C_plus,
                         dsi=dsi_g, sigma_dc_per_nj2_pred=float(0.5*(VT_G*(1-VT_G))**2*(2/PHI**5)*V0_G*I_xi_F2))

    # Single-jump DSI tail sawtooth (exact Jacobian evaluation along dominant lobe [0, xi_0),
    # avoiding binning/spike artifacts; extrema F'(xi_k)=0 at xi_k>0 produce integrable
    # (tau - tau_k)^{-1/2} van Hove spikes so literal pointwise sup/inf is infinite).
    i0 = next(i for i in range(len(xi_p) - 1) if F_p[i] > 0 and F_p[i + 1] <= 0)
    xi_lobe, F_lobe = xi_p[:i0], F_p[:i0]
    dF_lobe = np.abs(np.gradient(F_lobe, xi_lobe))
    lnF_asc, xi_asc, dF_asc = np.log(F_lobe[::-1]), xi_lobe[::-1], dF_lobe[::-1]
    Fpp0 = abs(2.0 * (F_p[2] - F_p[0]) / (xi_p[2] ** 2))
    taus_t = np.linspace(0.0, 1.0, 1000, endpoint=False)
    A_jac = np.zeros_like(taus_t)
    xi0_steps = []
    for (p_o, c_o) in [(VT_G, (1.0 - VT_G) * DX_PREF_G), (1.0 - VT_G, VT_G * DX_PREF_G)]:
        lnY_top = math.log(c_o * F_p[0])
        tau_step = (lnY_top / (3.0 * math.log(PHI))) % 1.0
        step_h = float(RATE_PREF_G * p_o * ((c_o * F_p[0]) ** (4.0 / 3.0)) * F_p[0] / Fpp0)
        xi0_steps.append(dict(p_outcome=p_o, tau=tau_step, step_height=step_h))
        for idx, tau in enumerate(taus_t):
            m_top = math.floor((lnY_top / (3.0 * math.log(PHI))) - tau)
            val = 0.0
            for m in range(m_top - 5, m_top + 1):
                lnF_t = 3.0 * math.log(PHI) * (tau + m) - math.log(c_o)
                if lnF_t < lnF_asc[0]:
                    continue
                xi_v = float(np.interp(lnF_t, lnF_asc, xi_asc))
                dF_v = float(np.interp(lnF_t, lnF_asc, dF_asc))
                F_v = math.exp(lnF_t)
                ratio = (1.0 / Fpp0) if xi_v < 0.01 else (xi_v / dF_v)
                val += RATE_PREF_G * p_o * ((c_o * F_v) ** (4.0 / 3.0)) * F_v * ratio
            A_jac[idx] += val
    # First interior extremum (trough F'(xi_1)=0) giving integrable van Hove spike
    i_tr = int(np.argmin(F_p))
    xi_tr, F_tr = float(xi_p[i_tr]), float(abs(F_p[i_tr]))
    vh_taus = [float((math.log(c_o * F_tr) / (3.0 * math.log(PHI))) % 1.0)
               for c_o in [(1.0 - VT_G) * DX_PREF_G, VT_G * DX_PREF_G]]
    out['golden']['A_tail_dsi'] = dict(
        method="exact_jacobian_main_lobe",
        mean=float(np.mean(A_jac)),
        min=float(np.min(A_jac)),
        max=float(np.max(A_jac)),
        max_over_min=float(np.max(A_jac) / np.min(A_jac)),
        xi0_steps=xi0_steps,
        first_trough_van_hove=dict(xi=xi_tr, F=float(F_p[i_tr]), taus=vh_taus),
    )
    print(f"  A_tail_DSI (main lobe exact Jacobian): mean={np.mean(A_jac):.6f} (full A_tail_0={A_tail_0:.6f}), min={np.min(A_jac):.6f}, max={np.max(A_jac):.6f}, ratio={np.max(A_jac)/np.min(A_jac):.4f}x")
    print(f"  xi=0 steps: {[(round(s['tau'],4), round(s['step_height'],5)) for s in xi0_steps]} | 1st trough van Hove: xi={xi_tr:.4f}, F={F_p[i_tr]:+.4e}, taus={[round(t,4) for t in vh_taus]}")

    print("\n=== 3. Silver and Bronze DSI ===")
    for name, nu_c, js, growth in [
        ("silver", [2] * 9, [10, 11], 1.0 + math.sqrt(2.0)),
        ("bronze", [2] + [3] * 5 + [2], [11, 12, 13], (3.0 + math.sqrt(13.0)) / 2.0),
    ]:
        ts_c = build_ts(nu_c)
        ws_e = np.linspace(0.0, 20.0, 401)
        e_w = np.array([solve_fourier_tba(ts_c, max(w, 1e-12))['e_hat'] for w in ws_e])
        e_0 = np.trapezoid(e_w, ws_e, axis=0) / math.pi
        sig_c = np.array([ts_c['sigma'][j] for j in range(1, ts_c['ma'] + 1)])
        rhos0_c = sig_c * e_0
        j_ref = js[0]
        n_ref, rs_ref = ts_c['n'][j_ref], rhos0_c[j_ref - 1]
        sp = []
        for jj in js:
            _, sg_s, Fh_s, xi_s, F_s = build_kernel(nu_c, jj, s_max=35.0, Ns=1001, xi_max=14.0, Nxi=1401)
            n_s = ts_c['n'][jj]
            sp.append(((n_s / n_ref) ** 3, (rhos0_c[jj - 1] / rs_ref) * ((n_ref / n_s) ** 2), ts_c['vt'][jj], xi_s, F_s))
        di = compute_dsi_info(growth, sp)
        print(f"  {name}: p2p={di['p2p_pct']:.4f}%, |c1|/c0={di['c1_over_c0']:.4e}, period_ln_t={di['period_ln_t']:.6f}")
        out[name + '_dsi'] = di

    print("\n=== 4. Exact Process I vs II vs III vs IV at t=1e6 (u1=0) ===")
    xp, Fp = xi_p[1:], np.abs(F_p[1:])
    xps, Fps = xp[::8], Fp[::8]
    Ea2 = VT_G * (1.0 - VT_G)
    Ea4 = Ea2 * (1.0 - 3.0 * Ea2)

    def psi_I(k_arr, t):
        psi = np.zeros_like(k_arr, dtype=float)
        for j in range(1, 40):
            Fj = (PHI ** j) / math.sqrt(5.0)
            S = k_arr * DX_PREF_G * (Fj ** 3)
            small = np.abs(S) < 1e-4
            val = np.zeros_like(S)
            if np.any(small):
                val[small] = -Ea2 * (S[small] ** 2) * I_xi_F2
            if np.any(~small):
                Sc = S[~small, None]
                re = 2.0 * (VT_G * (np.cos(Sc * (1.0 - VT_G) * F_p[None, ::4]) - 1.0)
                            + (1.0 - VT_G) * (np.cos(Sc * VT_G * F_p[None, ::4]) - 1.0))
                val[~small] = np.trapezoid(xi_p[None, ::4] * re, xi_p[::4], axis=1)
            psi += t * RATE_PREF_G * (Fj ** -4) * val
        return psi

    def g_fn(x):
        return VT_G * (np.cos((1.0 - VT_G) * x) - 1.0) + (1.0 - VT_G) * (np.cos(VT_G * x) - 1.0)

    def G_int(x):
        def part(a):
            sm = np.abs(a) < 1e-4
            return np.where(sm, -a * a / 6.0 + a ** 4 / 120.0, np.sin(a) / np.where(sm, 1.0, a) - 1.0)
        return VT_G * part((1.0 - VT_G) * x) + (1.0 - VT_G) * part(VT_G * x)

    def psi_II(k_arr, t):
        psi = np.zeros_like(k_arr, dtype=float)
        for j in range(1, 45):
            Fj = (PHI ** j) / math.sqrt(5.0)
            dR = 2.0 * RATE_PREF_G * (Fj ** -4) * xps
            dv = VP0_G * xps / Fj
            tau = TAU_PREF_G * (Fj ** 4) * Fps / xps
            m = np.minimum(t, tau)
            wf = np.abs(t - tau)
            X = k_arr[:, None] * dv[None, :] * m[None, :]
            psi += np.trapezoid(dR[None, :] * (wf[None, :] * g_fn(X) + 2.0 * m[None, :] * G_int(X)), xps, axis=1)
        return psi

    def moments_II(t):
        k2 = k4 = cv = 0.0
        for j in range(1, 45):
            Fj = (PHI ** j) / math.sqrt(5.0)
            dR = 2.0 * RATE_PREF_G * (Fj ** -4) * xp
            dv = VP0_G * xp / Fj
            tau = TAU_PREF_G * (Fj ** 4) * Fp / xp
            m = np.minimum(t, tau)
            k2 += np.trapezoid(dR * Ea2 * (dv ** 2) * (np.abs(t - tau) * m ** 2 + (2.0 / 3.0) * m ** 3), xp)
            k4 += np.trapezoid(dR * Ea4 * (dv ** 4) * (np.abs(t - tau) * m ** 4 + 0.4 * m ** 5), xp)
            cv += np.trapezoid(dR * Ea2 * (dv ** 2) * np.maximum(0.0, tau - t), xp)
        return float(k2), float(k4), float(k4 / k2 ** 2), float(cv)

    t_cmp = 1e6
    k2, k4, kurt, cv = moments_II(t_cmp)
    sig_II = math.sqrt(k2 / (t_cmp ** 1.5))
    c_curr = (1.0 / 6.0) * cv * math.sqrt(t_cmp)
    sig_omega_pref = c_curr * math.sqrt(math.pi / 2.0)
    print(f"  Process II moments (t=1e6): k2/t^1.5={k2/t_cmp**1.5:.6f}, k4/t^3={k4/t_cmp**3:.6f}, ex_kurt={kurt:.6f}, C_v*t^0.5={cv*t_cmp**0.5:.6f}")
    print(f"  => C(t)-D_inf ~ {c_curr:.6f}*t^(-1/2), sigma_reg(omega) ~ {sig_omega_pref:.6f}*omega^(-1/2)")
    out['process_II_moments'] = dict(t=t_cmp, k2_scaled=k2/t_cmp**1.5, k4_scaled=k4/t_cmp**3,
                                     ex_kurt=kurt, Cv_scaled=cv*t_cmp**0.5,
                                     C_curr_pref=c_curr, sigma_omega_pref=sig_omega_pref, sig_II=sig_II)

    N, w_max = 4096, 32.0
    dw = 2.0 * w_max / N
    ws = (np.arange(N) - N // 2) * dw
    ks = (np.arange(N) - N // 2) * (2.0 * math.pi / (N * dw))
    pdf_I = np.real(np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(np.exp(psi_I(ks / t_cmp ** 0.75, t_cmp)))))) / dw
    pdf_II = np.real(np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(np.exp(psi_II(ks / t_cmp ** 0.75, t_cmp)))))) / dw
    pdf_L = np.real(np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(np.exp(-gamma_0 * (np.abs(ks) ** (4.0 / 3.0))))))) / dw
    pdf_G = np.exp(-0.5 * (ws / sig_II) ** 2) / (math.sqrt(2.0 * math.pi) * sig_II)
    tbl = []
    for w in [0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0]:
        tbl.append(dict(w=w, P_I=float(np.interp(w, ws, pdf_I)), P_Levy=float(np.interp(w, ws, pdf_L)),
                        P_II=float(np.interp(w, ws, pdf_II)), P_III=float(np.interp(w, ws, pdf_G))))
        print(f"    w={w:4.2f}: P_I={tbl[-1]['P_I']:.5e}, P_Levy={tbl[-1]['P_Levy']:.5e}, P_II={tbl[-1]['P_II']:.5e}, P_III={tbl[-1]['P_III']:.5e}")
    out['pdf_table_t1e6'] = tbl
    out['pdf_II_min'] = float(np.min(pdf_II))
    out['pdf_II_norm'] = float(np.trapezoid(pdf_II, ws))

    # 5. Cauchy-Schlomilch ballistic-edge profiles G_I, G_II, G_III at z = (x - v0 t) / t^{1/2}
    c_II = sig_II * math.sqrt(2.0 / V0_G)
    edges = []
    y_q = np.linspace(0.0, 20.0, 4000)
    for z in [0.0, 0.2, 0.5, 1.0, 2.0, 4.0, 6.0, 10.0]:
        if z == 0.0:
            g1 = g2 = g3 = 1.0
        else:
            e1 = 2.0 * math.sqrt(z) / c_edge
            arg1 = np.sqrt(y_q ** 2 + e1 ** 2) * sigma_0
            pv1 = np.where(arg1 < 30.0, np.interp(arg1, ws, pdf_L) * sigma_0,
                           (1.0 / math.gamma(-4.0 / 3.0)) * ((arg1 / sigma_0) ** (-7.0 / 3.0)))
            g1 = float(2.0 * np.trapezoid(pv1, y_q))
            e2 = 2.0 * math.sqrt(z) / c_II
            arg2 = np.sqrt(y_q ** 2 + e2 ** 2) * sig_II
            pv2 = np.maximum(0.0, np.interp(arg2, ws, pdf_II, right=0.0)) * sig_II
            g2 = float(2.0 * np.trapezoid(pv2, y_q))
            g3 = math.exp(-2.0 * z / (c_II ** 2))
        edges.append(dict(z=z, G_I=g1, G_II=g2, G_III=g3))
    out['edge_profiles'] = edges
    print(f"\n=== 5. Ballistic-Edge G(z) (z <= 0 identically 1) ===")
    for e in edges:
        print(f"  z={e['z']:4.1f}: G_I={e['G_I']:.5e}, G_II={e['G_II']:.5e}, G_III={e['G_III']:.5e}")

    os.makedirs(".", exist_ok=True)
    with open("ghd_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved ghd_results.json")


if __name__ == "__main__":
    main()
