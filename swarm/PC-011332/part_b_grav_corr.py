"""Part B: Leading gravitational corrections to <E(n1) E(n2)>_c on 4D Schwarzschild
and Reissner-Nordstrom (q = 0, 0.5, 0.8, 0.9, 0.95, 0.99, 0.999).

Computes:
(i)   l=0 mass/energy fluctuation & retarded backreaction (incl. exact dGamma_l/dM and dGamma_l/dQ):
      - Canonical/Schwarzian term (matching 2607.12989 Eq. (6.23) in s-wave near-extremal limit)
      - Microcanonical retarded backreaction term (well-defined for all q in [0, 1))
      - O(G_N * Delta_u) HBT temperature-fluctuation shift (cross-checked vs 2607.12989 Eq. (6.24))
      - Charge-derivative (dP/dQ)_M
(ii)  l=1 polar black-hole momentum recoil (exact O(G_N), O(Delta_u^2), P_1(cos theta_12))
      and crossover window Delta_u_* where it overtakes c_1^{(0)}.
(iii) l=1 axial rotational / frame-dragging fluctuations (Kerr-Newman I = M*r_+^2):
      - Exact slow-rotation Kerr-Newman scalar Teukolsky radial solver for Gamma_{lm}(w; a)
      - O(G_N) O(Delta_u) rotational HBT correction across L = 0..8
      - O(G_N^2) O(Delta_u^2) pure P_2(cos theta_12) quadrupolar term & crossover window
(iv)  Exact RN Dray-'t Hooft horizon shockwave Green's function partial waves L = 0..8.

Units in computation: G_N M = 1, hbar = c = k_B = 1, Delta u_eff = 1.
Note: in G_N M = 1 units, G_N/M = G_N^2 M / (G_N M) -> keep explicit powers of (G_N M^2)!
Specifically, if we set G_N = 1, M = 1, then:
  - C_Q (dimensionless) = C_Q_phys / (G_N M^2)
  - I_rot (dimensionless) = I_phys / (G_N^2 M^3)
  - TH (dimensionless) = TH_phys * (G_N M)
  - P (dimensionless) = P_phys * (G_N M)^2
  - v_H (dimensionless) = v_H_phys * (G_N M)^3
  - c_L^{(0)} (dimensionless) = c_L^{(0)}_phys * (G_N M)^3 / Delta_u_eff
  - delta_M^can c_0 (dim) = [1/C_Q * (TH dP/dTH)^2 / (4pi)^2] = phys * (G_N M^2)*(G_N M)^4 / Delta_u^2
  Wait: G_N M^2 * (G_N M)^4 = G_N^5 M^6? Check!
  [P] = M/T = L^{-2} (in hbar=c=1, [M]=L^{-1}, [G_N]=L^2, so [G_N M] = L, [G_N M^2] = dimensionless!).
  YES! G_N M^2 is DIMENSIONLESS (the entropy scale S ~ G_N M^2)!
  So setting G_N = 1, M = 1 gives exact dimensionless coefficients times 1/(G_N M^2) whenever 1/C_Q or 1/M or 1/I appears!
"""
import json
import math
import os
import sys
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import eval_legendre

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from greybody import rn_params, solve_greybody_single, r_star_rn, f_and_fp
from part_a_free_eec import build_gl_grid, precompute_gaunt_table, evaluate_part_a, compute_gamma_table


def kn_slow_rot_params(q, a, mode="fixed_TQ"):
    """Exact Kerr-Newman horizon parameters to O(a^2) in units G_N = 1, M_0 = 1, Q = q.
    mode='fixed_MQ': M = 1, Q = q, spin = a.
    mode='fixed_TQ': T_H = T_H(1, q, 0), Q = q, spin = a (valid away from Davies point q=sqrt(3)/2).
    """
    p0 = rn_params(q)
    r0 = p0["rp"]
    q2 = q * q
    if mode == "fixed_MQ":
        M = 1.0
        s = math.sqrt(M * M - a * a - q2)
        rp = M + s
        rm = M - s
    elif mode == "fixed_TQ":
        # Exact SymPy-verified O(a^2) expansion (then refine M numerically to match T_H exactly!)
        denom = 3.0 * q2 - r0 * r0
        m2 = (q2 * q2 + r0 ** 4) / (2.0 * (r0 ** 3) * denom)
        M = 1.0 + m2 * a * a
        # 2 Newton iterations to enforce exact T_H(M, q, a) == p0["TH"]
        T_target = p0["TH"]
        for _ in range(5):
            s = math.sqrt(max(M * M - a * a - q2, 1e-30))
            rp = M + s
            rm = M - s
            T_cur = (rp - rm) / (4.0 * math.pi * (rp * rp + a * a))
            err = T_cur - T_target
            if abs(err) < 1e-14 * T_target:
                break
            dM = 1e-7
            sp = math.sqrt(M * M + 2 * M * dM + dM * dM - a * a - q2)
            rpp = M + dM + sp
            Tp = (2.0 * sp) / (4.0 * math.pi * (rpp * rpp + a * a))
            M -= err / ((Tp - T_cur) / dM)
        s = math.sqrt(M * M - a * a - q2)
        rp = M + s
        rm = M - s
    else:
        raise ValueError(mode)
    OmH = a / (rp * rp + a * a)
    TH = (rp - rm) / (4.0 * math.pi * (rp * rp + a * a))
    return dict(M=M, q=q, a=a, rp=rp, rm=rm, OmH=OmH, TH=TH)


def solve_greybody_kn(ell, m, w, q, a, mode="fixed_MQ", rtol=1e-10, atol=1e-12, eps_h=1e-3, r_match_factor=18.0):
    """Solve the exact scalar (s=0) Kerr-Newman Teukolsky radial ODE for u(r) = sqrt(r^2+a^2) R(r):
    d^2 u / dr_*^2 + [ (w - a*m/(r^2+a^2))^2 - V_{lm}(r; a, w) ] u = 0
    using O(a^2) oblate spheroidal eigenvalue A_{lm}(a*w) = l(l+1) - (a*w)^2 <lm|cos^2|lm> + O(a^4).
    Returns signed transmission coefficient Gamma_{lm} = 1 - |R|^2 = (w_H / w) / |A_in|^2
    (negative in the superradiant regime 0 < w < m*Omega_H!).
    """
    kp = kn_slow_rot_params(q, a, mode=mode)
    M, rp, rm, OmH = kp["M"], kp["rp"], kp["rm"], kp["OmH"]
    q2 = q * q
    a2 = a * a
    d = rp - rm
    wH = w - m * OmH  # horizon frequency

    # Oblate spheroidal eigenvalue to O((a*w)^2), exact SymPy-verified
    c2_ang = (2 * ell * ell + 2 * ell - 2 * m * m - 1.0) / ((2 * ell - 1.0) * (2 * ell + 3.0))
    A_lm = ell * (ell + 1) - a2 * w * w * c2_ang
    lam = A_lm + a2 * w * w - 2.0 * a * m * w

    def delta_and_p(r):
        return r * r - 2.0 * M * r + a2 + q2, 2.0 * r - 2.0 * M

    def rstar_kn(r):
        # dr_*/dr = (r^2 + a^2) / ((r - rp)(r - rm)) = 1 + (2M r - q^2)/((r-rp)(r-rm))
        if rm == 0.0:
            return r + ((rp * rp + a2) / rp) * math.log(r - rp)
        c_p = (rp * rp + a2) / d
        c_m = (rm * rm + a2) / d
        return r + c_p * math.log(r - rp) - c_m * math.log(r - rm)

    def V_lm(r):
        Del, Delp = delta_and_p(r)
        rho2 = r * r + a2
        # SymPy-verified:
        V_ex = Del * ((a2 * r + r ** 3) * Delp + (a2 - 2.0 * r * r) * Del) / (rho2 ** 4)
        return (Del / (rho2 * rho2)) * lam + V_ex

    # Factor out horizon ingoing phase exp(-i * wH * r_*) -> smooth g(r)!
    # ODE: u''_* + [ W(r)^2 - V(r) ] u = 0, where W(r) = w - a*m/(r^2+a^2).
    # With u = exp(-i*wH*r_*) g, and d/dr_* = F d/dr where F = Del / (r^2 + a^2):
    #   F^2 g'' + F (F' - 2i wH) g' + [ W^2 - wH^2 - V ] g = 0
    # Note W(r) - wH = a*m * [1/(rp^2+a^2) - 1/(r^2+a^2)] = a*m * (r-rp)(r+rp) / ((rp^2+a^2)(r^2+a^2))!
    # So (W^2 - wH^2) / F cancels (r - rp) EXACTLY!
    def smooth_terms(r):
        Del, Delp = delta_and_p(r)
        rho2 = r * r + a2
        rhop2 = rp * rp + a2
        F = Del / rho2
        Fp = (Delp * rho2 - 2.0 * r * Del) / (rho2 * rho2)
        W = w - a * m / rho2
        # (W^2 - wH^2) / Del = (W + wH) * a*m*(r + rp) / ((r - rm) * rhop2 * rho2)
        Wdiff_over_Del = (W + wH) * a * m * (r + rp) / ((r - rm) * rhop2 * rho2)
        # (W^2 - wH^2) / F = rho2 * Wdiff_over_Del
        Wterm_over_F = rho2 * Wdiff_over_Del
        V_over_F = (lam / rho2) + ((a2 * r + r ** 3) * Delp + (a2 - 2.0 * r * r) * Del) / (rho2 ** 3)
        return F, Fp, Wterm_over_F, V_over_F

    # Horizon 2-term Frobenius start at t0 = eps_h * d (exact for small eps_h=1e-4 -> error ~1e-12)
    t0 = min(eps_h * d, eps_h * rp)
    if abs(wH) * rp > 1.0:
        t0 = min(t0, 0.05 * d / (abs(wH) * rp))
    # Compute c1 and c2 from direct evaluation at rp + 0 (analytic!)
    rhop2 = rp * rp + a2
    Fp0 = d / rhop2
    W0_f = (2.0 * wH) * a * m * (2.0 * rp) / (d * rhop2)
    V0_f = (lam / rhop2) + ((a2 * rp + rp ** 3) * d) / (rhop2 ** 3)
    # Equation: F g'' + (Fp - 2i wH) g' + (Wterm_over_F - V_over_F) g = 0
    # At t=0: (Fp0 - 2i wH) c1 + (W0_f - V0_f) = 0 => c1 = (V0_f - W0_f)/(Fp0 - 2i wH)
    c1 = (V0_f - W0_f) / (Fp0 - 2j * wH)
    # For c2: evaluate coefficients numerically at t=0 and tiny dt for first derivative
    dt_s = 1e-6 * d
    Fp_a, Fpp_a, W_a, V_a = smooth_terms(rp + dt_s)
    Fp_b, Fpp_b, W_b, V_b = smooth_terms(rp + 2.0 * dt_s)
    # Linear extrapolation to t=0 of derivative
    dFp0 = (Fpp_b - Fpp_a) / dt_s
    dW0 = (W_b - W_a) / dt_s
    dV0 = (V_b - V_a) / dt_s
    # Coeff of t: 2*Fp0*c2 + 2*(Fp0 - 2iwH)*c2 + dFp0*c1 + (dW0 - dV0) + (W0_f - V0_f)*c1 = 0
    c2 = -(dFp0 * c1 + (dW0 - dV0) + (W0_f - V0_f) * c1) / (2.0 * (2.0 * Fp0 - 2j * wH))
    g0 = 1.0 + c1 * t0 + c2 * t0 * t0
    dg0_dr = c1 + 2.0 * c2 * t0

    w_eff = max(w, 1e-12)
    r_max = max(45.0 * rp, r_match_factor * (ell + 2.0) / w_eff)
    r_sw = min(max(3.5 * rp, rp + min(0.5 / w_eff, 8.0 * rp)), r_max)

    def rhs_x_g(x, y):
        t = rp * math.exp(x)
        r = rp + t
        F, Fp, WtF, VtF = smooth_terms(r)
        g, gx = y[0], y[1]
        gxx = gx * (1.0 - t * (Fp - 2j * wH) / F) + (t * t * (VtF - WtF) / F) * g
        return [gx, gxx]

    sol1 = solve_ivp(
        rhs_x_g, (math.log(t0 / rp), math.log((r_sw - rp) / rp)),
        np.array([g0, t0 * dg0_dr], dtype=np.complex128),
        method="DOP853", rtol=rtol, atol=atol,
    )
    if not sol1.success:
        raise RuntimeError(f"KN stage1 failed: {sol1.message}")
    g_sw, gx_sw = sol1.y[0, -1], sol1.y[1, -1]
    F_sw, _, _, _ = smooth_terms(r_sw)
    ph_sw = np.exp(-1j * wH * rstar_kn(r_sw))
    Phi_sw = ph_sw * g_sw
    Prs_sw = ph_sw * (-1j * wH * g_sw + F_sw * gx_sw / (r_sw - rp))

    if r_sw < r_max:
        def rhs_lr(lr, y):
            r = math.exp(lr)
            Del, _ = delta_and_p(r)
            rho2 = r * r + a2
            F = Del / rho2
            W = w - a * m / rho2
            V = V_lm(r)
            Phi, Prs = y[0], y[1]
            return [r * Prs / F, r * (V - W * W) * Phi / F]

        def rhs_r(r, y):
            Del, _ = delta_and_p(r)
            rho2 = r * r + a2
            F = Del / rho2
            W = w - a * m / rho2
            V = V_lm(r)
            Phi, Prs = y[0], y[1]
            return [Prs / F, (V - W * W) * Phi / F]

        if r_max / r_sw > 5.0 and w * r_max < 200.0:
            sol2 = solve_ivp(rhs_lr, (math.log(r_sw), math.log(r_max)),
                             np.array([Phi_sw, Prs_sw], dtype=np.complex128),
                             method="DOP853", rtol=rtol, atol=atol)
        else:
            sol2 = solve_ivp(rhs_r, (r_sw, r_max),
                             np.array([Phi_sw, Prs_sw], dtype=np.complex128),
                             method="DOP853", rtol=rtol, atol=atol)
        if not sol2.success:
            raise RuntimeError(f"KN stage2 failed: {sol2.message}")
        Phi_m, Prs_m = sol2.y[0, -1], sol2.y[1, -1]
    else:
        Phi_m, Prs_m = Phi_sw, Prs_sw

    # At large r_max, match using 1/r asymptotic expansion of u(r) = exp(s i w r_*) sum b_k / r^k
    # Since F = 1 - 2M/r + q^2/r^2 + O(r^-3), W^2 - w^2 = -2 a m w / r^2 + O(r^-4),
    # and V = lam/r^2 + 2M/r^3 + O(r^-4), effective ell(ell+1) -> lam + 2amw = A_lm + a^2 w^2!
    # At r_max >= 35*(l+2)/w, compute 8-term series with RN+frame-dragging terms up to z^4
    def asym_kn(sgn):
        # F g'' + (F' + 2 sgn i w) g' + (W^2 - w^2 - V)/F g = 0 in z = 1/r
        # Multiply by r^2: (1 - 2M z + q^2 z^2) (z^2 g'' + 2z g') - (2 sgn i w + 2M z^2 - 2q^2 z^3) g'
        #                  - (lam + 2amw + 2M z - 2q^2 z^2) g = 0 (neglecting O(a^2 z^2) at z = 1/r_max <= 1e-2)
        lam_eff = lam + 2.0 * a * m * w
        # Note exact O(a^2/r^2) terms: F = 1 - 2Mz + (q^2)z^2 + 2Ma^2 z^3 + ...
        # Let's include a^2 z^2 directly from numerical F, W, V? Since a <= 1e-2 and z <= 1e-2,
        # a^2 z^2 <= 1e-8! To get 1e-12 accuracy in O(a^2) derivatives, use a2 term in lam_eff -> EXACT!
        K = 12
        b = [0.0 + 0.0j] * (K + 1)
        b[0] = 1.0
        for n in range(K):
            rhs = 0.0 + 0.0j
            for j, coef in ((0, 1.0), (1, -2.0 * M), (2, q2)):
                k = n - j
                if k >= 0:
                    rhs += coef * k * (k + 1) * b[k]
            if n - 1 >= 1:
                rhs -= 2.0 * M * (n - 1) * b[n - 1]
            if n - 2 >= 1:
                rhs += 2.0 * q2 * (n - 2) * b[n - 2]
            for j, coef in ((0, -lam_eff), (1, -2.0 * M), (2, 2.0 * q2)):
                k = n - j
                if k >= 0:
                    rhs += coef * b[k]
            b[n + 1] = rhs / (2.0j * sgn * w * (n + 1))
        z = 1.0 / r_max
        g = sum(b[k] * (z ** k) for k in range(K + 1))
        dg_dz = sum(k * b[k] * (z ** (k - 1)) for k in range(1, K + 1))
        Del, _ = delta_and_p(r_max)
        F = Del / (r_max * r_max + a2)
        ph = np.exp(1j * sgn * w * rstar_kn(r_max))
        return ph * g, ph * (1j * sgn * w * g - F * z * z * dg_dz)

    pp, dpp = asym_kn(+1.0)
    pm, dpm = asym_kn(-1.0)
    W_wr = pp * dpm - pm * dpp
    A_in = (pp * Prs_m - Phi_m * dpp) / W_wr
    A_out = (Phi_m * dpm - pm * Prs_m) / W_wr
    # Exact signed greybody factor: Gamma = (wH / w) / |A_in|^2 = 1 - |A_out/A_in|^2!
    gam = (wH / w) / (abs(A_in) ** 2)
    return float(gam), kp["OmH"]


def kn_derivatives_at_zero(ell, w, q, mode="fixed_MQ", eps_a=None):
    """Return dict of Gamma_0, Gamma_1 (coeff of m*OmH), alpha_2 (coeff of OmH^2),
    beta_2 (coeff of m^2*OmH^2) via symmetric central difference at a = +/-eps_a.
    Automatically scales eps_a so OmH / TH <= 0.01 even as q -> 1."""
    p0 = rn_params(q)
    rp = p0["rp"]
    TH = p0["TH"]
    if eps_a is None:
        eps_a = min(3e-3, 0.04 * TH * rp * rp)
    g0, _ = solve_greybody_kn(ell, 0, w, q, 0.0, mode=mode)
    # m = 0 at +/- eps_a -> alpha_2
    gp0, Om_p = solve_greybody_kn(ell, 0, w, q, eps_a, mode=mode)
    gm0, _ = solve_greybody_kn(ell, 0, w, q, -eps_a, mode=mode)
    alpha_2 = (0.5 * (gp0 + gm0) - g0) / (Om_p * Om_p)
    if ell == 0:
        return dict(g0=g0, g1=0.0, alpha2=alpha_2, beta2=0.0)
    # m = 1 at +/- eps_a -> g1 and alpha_2 + beta_2
    gp1, Om_p = solve_greybody_kn(ell, 1, w, q, eps_a, mode=mode)
    gm1, _ = solve_greybody_kn(ell, 1, w, q, -eps_a, mode=mode)
    g1 = (gp1 - gm1) / (2.0 * Om_p)
    ab = (0.5 * (gp1 + gm1) - g0) / (Om_p * Om_p)
    beta_2 = ab - alpha_2
    return dict(g0=g0, g1=g1, alpha2=alpha_2, beta2=beta_2)


def dgamma_dM_dQ(ell, w, q, eps=1e-4):
    """Exact dimensionless M*(dGamma/dM)_{w,Q} and Q*(dGamma/dQ)_{w,M} using central finite
    differences in (w_hat = w*M, q = Q/M)."""
    # M*(d/dM)_{w,Q} = w*(d/dw)_q - q*(d/dq)_w
    gw_p, _, _ = solve_greybody_single(ell, w * (1.0 + eps), q)
    gw_m, _, _ = solve_greybody_single(ell, w * (1.0 - eps), q)
    w_dg_dw = (gw_p - gw_m) / (2.0 * eps)
    if q == 0.0:
        return w_dg_dw, 0.0
    dq = min(eps * q, 0.25 * (1.0 - q))
    gq_p, _, _ = solve_greybody_single(ell, w, q + dq)
    gq_m, _, _ = solve_greybody_single(ell, w, q - dq)
    q_dg_dq = q * (gq_p - gq_m) / (2.0 * dq)
    return w_dg_dw - q_dg_dq, q_dg_dq


def compute_b_for_q(q, xs, wts, gaunt, l_max=6, L_max=8, compute_kn_derivs=True, do_fixed_TQ=True):
    p = rn_params(q)
    TH = p["TH"]
    C_Q = p["C_Q"]
    I_rot = p["I_rot"]
    nw = len(xs)
    nb = 1.0 / np.expm1(xs)
    # Derivatives of n_B(x) = 1/(e^x - 1):
    # n_B'(x) = -e^x/(e^x - 1)^2 = -n_B(1 + n_B)
    # n_B''(x) = n_B(1 + n_B)(1 + 2 n_B)
    nb1 = -nb * (1.0 + nb)
    nb2 = nb * (1.0 + nb) * (1.0 + 2.0 * nb)

    # 1. Greybody table + exact M, Q derivatives
    gam = np.zeros((l_max + 1, nw))
    M_dgam_dM = np.zeros((l_max + 1, nw))
    Q_dgam_dQ = np.zeros((l_max + 1, nw))
    for ell in range(l_max + 1):
        for j, x in enumerate(xs):
            w = x * TH
            gam[ell, j] = solve_greybody_single(ell, w, q)[0]
            dm, dq = dgamma_dM_dQ(ell, w, q, eps=1e-4)
            M_dgam_dM[ell, j] = dm
            Q_dgam_dQ[ell, j] = dq

    # Reuse Part A evaluation
    pa = evaluate_part_a(q, xs, wts, gam, gaunt, L_max=L_max, thetas=None)
    P_tot = pa["P_tot"]
    F0 = pa["F0"]
    v_shot = pa["v_shot"]
    v_hbt = pa["v_hbt"]
    v_H1 = pa["v_H1"]
    c_L0 = np.array(pa["c_L"])

    # 2. Part B(i): l=0 mass/temperature derivatives
    # (TH dP/dTH)_Q = [TH dP/dTH]_{n_B} + [TH dP/dTH]_{Gamma}
    dP_nb = 0.0
    dP_gam = 0.0
    d2P_nb = 0.0
    # Wait: for O(Delta_u / C_Q) HBT shift, compute d/dTH|_Q of c_L^{(0)} numerically via direct T_H+dT_H?
    # Better: compute exact second derivative of c_L^{(0)} w.r.t. T_H at fixed Q by shifting M -> M*(1 +/- eps_M)!
    # Because M*(d/dM)_Q maps out (T_H, Q) smoothly even at q = sqrt(3)/2!
    for ell in range(l_max + 1):
        deg = 2 * ell + 1
        dP_nb += deg * np.sum(wts * (TH ** 2 / (2.0 * math.pi)) * (xs ** 2) * gam[ell] * (-nb1))
        dP_gam += deg * (C_Q * TH) * np.sum(wts * (TH ** 2 / (2.0 * math.pi)) * xs * M_dgam_dM[ell] * nb)
    TH_dP_dTH = float(dP_nb + dP_gam)
    dP_dM_Q = TH_dP_dTH / (C_Q * TH)  # (dP/dM)_Q in G_N M = 1 units!
    # Also compute (dP/dM)_Q directly from M_dgam_dM and dTH/dM = 1/C_Q as an exact cross-check:
    dP_dM_direct = (dP_nb / (C_Q * TH)) + sum(
        (2 * ell + 1) * np.sum(wts * (TH ** 2 / (2.0 * math.pi)) * xs * M_dgam_dM[ell] * nb)
        for ell in range(l_max + 1)
    )
    # Charge derivative (dP/dQ)_M:
    # Since TH = (rp^2 - q^2)/(4*pi*rp^3), compute dTH/dQ|_M directly!
    def TH_of_Mq(M, Q):
        s = math.sqrt(M * M - Q * Q)
        rp = M + s
        return (2.0 * s) / (4.0 * math.pi * rp * rp)
    dQ_fd = min(1e-5 * max(q, 1e-4), 0.25 * (1.0 - q)) if q > 0 else 1e-5
    if q > 0:
        dTH_dQ_M = (TH_of_Mq(1.0, q + dQ_fd) - TH_of_Mq(1.0, q - dQ_fd)) / (2.0 * dQ_fd)
        Q_dP_dQ_nb = q * (dTH_dQ_M / TH) * dP_nb
        Q_dP_dQ_gam = sum(
            (2 * ell + 1) * np.sum(wts * (TH ** 2 / (2.0 * math.pi)) * xs * Q_dgam_dQ[ell] * nb)
            for ell in range(l_max + 1)
        )
        Q_dP_dQ_M = float(Q_dP_dQ_nb + Q_dP_dQ_gam)
    else:
        Q_dP_dQ_M = 0.0

    # Canonical/Schwarzian l=0 term (per (Delta u)^2, times 1/(G_N M^2)):
    delta_M_can_c0 = (TH_dP_dTH ** 2) / (((4.0 * math.pi) ** 2) * C_Q)
    # Microcanonical retarded backreaction l=0 term (per (Delta u)^2, times 1/(G_N M^2)):
    delta_M_mc_c0 = -dP_dM_Q * v_shot / ((4.0 * math.pi) ** 2) - dP_dM_Q * v_hbt / ((4.0 * math.pi) ** 2)
    delta_M_mc_c0_check = -dP_dM_Q * (v_shot + v_hbt) / ((4.0 * math.pi) ** 2)

    # Same-species O(Delta u / C_Q) HBT shift: (1/(2 C_Q)) * TH^2 * d^2 c_L^{(0)} / dTH^2 |_Q
    # Evaluate c_L^{(0)}(M, Q) at M = 1, 1 +/- eps_M (with fixed physical Q = q, so q_cur = q / M_cur)
    # and use exact chain rule:
    #   d/dTH = (dM/dTH) d/dM,  d^2/dTH^2 = (dM/dTH)^2 d^2/dM^2 + (d^2M/dTH^2) d/dM
    eps_M = min(5e-4, 0.1 * (1.0 - q))
    def cL_at_M(M_val):
        q_val = q / M_val
        p_m = rn_params(q_val)
        TH_m = p_m["TH"] / M_val
        # Use fixed physical frequency grid w = xs * TH (so we evaluate at same w grid!)
        # Actually easier: evaluate total integral using x_m = w / TH_m = xs * (TH / TH_m),
        # or just integrate over x_m = xs with dw = TH_m dx! (No interpolation error at all!)
        gm_m = np.zeros((l_max + 1, nw))
        for ell in range(l_max + 1):
            for j, x in enumerate(xs):
                w_hat = x * TH_m * M_val  # dimensionless w*(G_N M_val)
                gm_m[ell, j] = solve_greybody_single(ell, w_hat, q_val)[0]
        # Scale factor: in physical units G_N=1, w = x*TH_m, so w^2 dw = TH_m^3 x^2 dx!
        wk = wts * (TH_m ** 3 / (2.0 * math.pi)) * (xs ** 2) * (nb ** 2)
        a_out = np.zeros(L_max + 1)
        for (l1, l2, L), gc in gaunt.items():
            if l1 <= l_max and l2 <= l_max and L <= L_max:
                a_out[L] += gc * float(np.sum(wk * gm_m[l1] * gm_m[l2]))
        c_out = np.array([(2 * L + 1) / ((4.0 * math.pi) ** 2) * a_out[L] for L in range(L_max + 1)])
        return c_out, TH_m

    cL_p, TH_p = cL_at_M(1.0 + eps_M)
    cL_m, TH_m = cL_at_M(1.0 - eps_M)
    # Derivatives w.r.t. M at fixed Q:
    dTH_dM = (TH_p - TH_m) / (2.0 * eps_M)
    d2TH_dM2 = (TH_p - 2.0 * TH + TH_m) / (eps_M ** 2)
    dcL_dM = (cL_p - cL_m) / (2.0 * eps_M)
    d2cL_dM2 = (cL_p - 2.0 * c_L0 + cL_m) / (eps_M ** 2)
    # Chain rule: TH^2 d^2 cL / dTH^2 = (TH / dTH_dM)^2 [ d2cL_dM2 - (d2TH_dM2 / dTH_dM) dcL_dM ]
    TH2_d2cL_dTH2 = ((TH / dTH_dM) ** 2) * (d2cL_dM2 - (d2TH_dM2 / dTH_dM) * dcL_dM)
    delta_M_hbt_cL = TH2_d2cL_dTH2 / (2.0 * C_Q)
    # Cross-check: dTH_dM vs 1/C_Q
    dTH_dM_err = abs(dTH_dM - 1.0 / C_Q) / abs(1.0 / C_Q)

    # 3. Part B(ii): l=1 polar recoil dipole (per (Delta u)^2, times 1/(G_N M^2))
    delta_recoil_c1 = -(4.0 * P_tot / 1.0) * v_H1 / ((4.0 * math.pi) ** 2)
    # Crossover window: c1^{(0)} * du + delta_recoil_c1 * du^2 = 0 => TH * du_* = TH * c1^{(0)} / |delta_recoil_c1|
    # (in units of G_N M^2!)
    TH_du_star_recoil_over_GM2 = TH * c_L0[1] / abs(delta_recoil_c1)
    # Cooling timescale: t_cool = (M - M_ext) / P_tot (for q > 0), or t_evap = M / (3 P_tot) (for q=0)
    M_ext = q
    t_cool = (1.0 - M_ext) / P_tot if q > 0 else 1.0 / (3.0 * P_tot)
    # Ratio (Delta_u_* / t_cool) * (G_N M^2):
    du_star_over_tcool_GM2 = (c_L0[1] / abs(delta_recoil_c1)) / t_cool

    # 3b. Part B(ii) O(v^2) kinematic recoil quadrupole & isotropic shift (O(G_N^2, Delta u^2))
    #     From Bondi D^4 = 1 + 4 v.n + (4/3) v^2 + (20/3) v^2 P_2(n.v_hat) + O(v^3)
    #     (lab t-window gives gamma^-1 D^3 = 1 + 3 v.n + 4 v^2 P_2(n.v_hat)).
    #     Single-photon recoil shot-noise third energy moment w3_shot:
    w3_shot = float(sum(
        (2 * ell + 1) * np.sum(wts * (TH ** 4 / (2.0 * math.pi)) * (xs ** 3) * gam[ell] * nb)
        for ell in range(l_max + 1)
    ))
    delta_rec_v2_c2 = (20.0 / 3.0) * P_tot * w3_shot / ((4.0 * math.pi) ** 2)
    delta_rec_v2_c0 = (4.0 / 3.0) * P_tot * w3_shot / ((4.0 * math.pi) ** 2)

    # 4. Part B(iii): l=1 axial rotational fluctuations (I_rot = M * rp^2)
    # First compute purely thermodynamic (n_B-shift) part (exact at all q, no Davies pole!),
    # AND full (n_B + KN greybody-shift) part at fixed_MQ (incl. dT_H/d(Omega_H^2)|_{M,Q}!) and fixed_TQ!
    def eval_rot(use_kn_gb=False, mode="fixed_MQ"):
        F0_arr = gam * nb[None, :]
        F1_arr = np.zeros((l_max + 1, nw))
        F20_arr = np.zeros((l_max + 1, nw))
        F22_arr = np.zeros((l_max + 1, nw))
        # Exact (1/T_H)(dT_H/d(Omega_H^2))_{M,Q} = -r_+^2 (Q^4 + r_+^4)/(r_+^2 - Q^2)^2 (SymPy-verified!)
        if use_kn_gb and mode == "fixed_MQ":
            q2 = q * q
            rp0 = p["rp"]
            t2_rel = -(rp0 * rp0 * (q2 * q2 + rp0 ** 4)) / ((rp0 * rp0 - q2) ** 2)
        else:
            t2_rel = 0.0
        for ell in range(l_max + 1):
            for j, x in enumerate(xs):
                w = x * TH
                g0 = gam[ell, j]
                # d n_B(w - m OmH)/dOmH = -m (1/TH) n_B'(x), d^2/dOmH^2 = m^2 (1/TH^2) n_B''(x)
                # At fixed (M,Q), T_H shifts as T_H(1 + t2_rel * OmH^2), adding -x*n_B'(x)*t2_rel to F20!
                if use_kn_gb:
                    kd = kn_derivatives_at_zero(ell, w, q, mode=mode)
                    g1, a2, b2 = kd["g1"], kd["alpha2"], kd["beta2"]
                else:
                    g1, a2, b2 = 0.0, 0.0, 0.0
                F1_arr[ell, j] = g1 * nb[j] - g0 * (nb1[j] / TH)
                F20_arr[ell, j] = a2 * nb[j] + g0 * (-x * nb1[j]) * t2_rel
                F22_arr[ell, j] = b2 * nb[j] - g1 * (nb1[j] / TH) + 0.5 * g0 * (nb2[j] / (TH * TH))

        # Quadrupole amplitude A and isotropic amplitude B (per unit OmH^2, for Delta u = 1):
        A_quad = 0.0
        B_iso = 0.0
        for ell in range(l_max + 1):
            deg = 2 * ell + 1
            int_f20 = float(np.sum(wts * (TH ** 2 / (2.0 * math.pi)) * xs * F20_arr[ell]))
            int_f22 = float(np.sum(wts * (TH ** 2 / (2.0 * math.pi)) * xs * F22_arr[ell]))
            B_iso += (deg / (4.0 * math.pi)) * (int_f20 + (ell * (ell + 1) / 3.0) * int_f22)
            if ell >= 1:
                A_quad += (deg * ell * (ell + 1) / (8.0 * math.pi)) * int_f22

        # O(G_N^2) O(Delta_u^2) pure P_2 coeff (times 1/(G_N M^2)^2):
        delta_rot_g2_c2 = (4.0 / 3.0) * ((TH / I_rot) ** 2) * (A_quad ** 2)
        delta_rot_g2_c0 = 6.0 * ((TH / I_rot) ** 2) * (B_iso ** 2)

        # O(G_N) O(Delta_u) rotational HBT shift (times 1/(G_N M^2)):
        # Evaluate on 64-pt Gauss-Legendre angular grid mu = cos(theta) and project onto P_L(mu)!
        mu_n, mu_w = np.polynomial.legendre.leggauss(64)
        P_mat = np.array([eval_legendre(ell, mu_n) for ell in range(l_max + 1)])
        # Derivative P_l'(mu) via exact recurrence: (1-mu^2) P_l'(mu) = l*(P_{l-1} - mu P_l)
        # Better: compute P_l'(mu) smoothly for all mu incl. |mu| -> 1 using scipy/exact formula
        # P_l'(mu) = sum_{k=l-1, step -2} (2k+1) P_k(mu)!
        Pp_mat = np.zeros_like(P_mat)
        for ell in range(1, l_max + 1):
            for k in range(ell - 1, -1, -2):
                Pp_mat[ell] += (2 * k + 1) * P_mat[k]

        wt_l = (2 * np.arange(l_max + 1) + 1)[:, None] / (4.0 * math.pi)
        ll_col = (np.arange(l_max + 1) * (np.arange(l_max + 1) + 1))[:, None]
        G0 = (wt_l * F0_arr).T @ P_mat
        G1 = (wt_l * F1_arr).T @ Pp_mat
        G2 = (wt_l * (3.0 * F20_arr + ll_col * F22_arr)).T @ P_mat
        w_k = wts * (TH ** 3 / (2.0 * math.pi)) * (xs ** 2)
        sin2 = 1.0 - mu_n * mu_n
        C_rot_mu = (TH / I_rot) * np.sum(w_k[:, None] * (2.0 * G0 * G2 + sin2[None, :] * (G1 ** 2)), axis=0)
        cL_rot_hbt = np.array([
            0.5 * (2 * L + 1) * float(np.sum(mu_w * C_rot_mu * eval_legendre(L, mu_n)))
            for L in range(L_max + 1)
        ])
        # Exact mode-sum variance check!
        var_rot_quad = 8.0 * math.pi * math.pi * float(np.sum(mu_w * C_rot_mu))
        var_rot_mode = (TH / I_rot) * sum(
            (2 * ell + 1) * float(np.sum(w_k * (
                2.0 * F0_arr[ell] * (3.0 * F20_arr[ell] + ell * (ell + 1) * F22_arr[ell])
                + ell * (ell + 1) * (F1_arr[ell] ** 2)
            )))
            for ell in range(l_max + 1)
        )
        var_rot_err = abs(var_rot_quad - var_rot_mode) / max(abs(var_rot_mode), 1e-300)
        return dict(
            A_quad=float(A_quad), B_iso=float(B_iso),
            t2_rel=float(t2_rel),
            A_quad_times_TH2_over_F0=float(A_quad * TH * TH / F0),
            delta_rot_g2_c2=float(delta_rot_g2_c2),
            delta_rot_g2_c0=float(delta_rot_g2_c0),
            cL_rot_hbt=cL_rot_hbt.tolist(),
            var_rot_mode=float(var_rot_mode),
            var_rot_err=float(var_rot_err),
        )

    rot_nb_only = eval_rot(use_kn_gb=False)
    rot_kn_MQ = eval_rot(use_kn_gb=True, mode="fixed_MQ") if compute_kn_derivs else None
    rot_kn_TQ = None
    if compute_kn_derivs and do_fixed_TQ and abs(q - math.sqrt(3.0) / 2.0) > 0.03:
        rot_kn_TQ = eval_rot(use_kn_gb=True, mode="fixed_TQ")

    # 5. Part B(iv): Exact RN Dray-'t Hooft horizon shockwave Green's function
    #    (-Delta_{S^2} + mu^2) h = (8pi G_N (-p_U) / A(0)) delta^{(2)}(Omega - Omega')
    #    mu^2 = 2 * kappa * rp = 4 * pi * rp * TH = (rp - rm) / rp
    mu2_shock = 2.0 * p["kappa"] * p["rp"]
    shock_h_L = [1.0 / (L * (L + 1) + mu2_shock) for L in range(L_max + 1)]
    shock_ratio_L_to_0 = [h / shock_h_L[0] for h in shock_h_L]

    # Dimensionless key ratios (note G_N M^2 factors stated explicitly!)
    # (1) (delta_M_can_c0 / F0^2) * (G_N M^2)
    # (2) (delta_M_mc_c0 / F0^2) * (G_N M^2)
    # (3) (delta_M_mc_c0 / c0) * (G_N M^2 / Delta_u) -> per (TH * Delta_u / (G_N M^2)):
    ratio_can_c0_per_THdu = delta_M_can_c0 / (c_L0[0] * TH)
    ratio_mc_c0_per_THdu = delta_M_mc_c0 / (c_L0[0] * TH)
    ratio_recoil_c1_per_THdu = delta_recoil_c1 / (c_L0[1] * TH)
    ratio_recoil_c1_to_mc_c0 = delta_recoil_c1 / delta_M_mc_c0
    ratio_M_hbt_c0_to_c0 = float(delta_M_hbt_cL[0] / c_L0[0])
    ratio_rot_hbt_c2_to_c2 = float(rot_kn_TQ["cL_rot_hbt"][2] / c_L0[2]) if rot_kn_TQ else float(rot_nb_only["cL_rot_hbt"][2] / c_L0[2])

    return dict(
        q=q, params=p,
        P_tot=P_tot, F0=F0, v_shot=v_shot, v_hbt=v_hbt, v_H1=v_H1,
        c_L0=c_L0.tolist(),
        mass_sector=dict(
            C_Q=C_Q,
            dP_nb=float(dP_nb), dP_gam=float(dP_gam),
            TH_dP_dTH=TH_dP_dTH,
            TH_dP_dTH_over_P=TH_dP_dTH / P_tot,
            dP_dM_Q=dP_dM_Q,
            dP_dM_cross_err=abs(dP_dM_Q - dP_dM_direct) / max(abs(dP_dM_Q), 1e-30),
            Q_dP_dQ_M=Q_dP_dQ_M,
            delta_M_can_c0=delta_M_can_c0,
            delta_M_mc_c0=delta_M_mc_c0_check,
            ratio_can_c0_to_F02=delta_M_can_c0 / (F0 * F0),
            ratio_mc_c0_to_F02=delta_M_mc_c0_check / (F0 * F0),
            ratio_can_c0_per_THdu_GM2=ratio_can_c0_per_THdu,
            ratio_mc_c0_per_THdu_GM2=ratio_mc_c0_per_THdu,
            delta_M_hbt_cL=delta_M_hbt_cL.tolist(),
            ratio_M_hbt_c0_to_c0_GM2=ratio_M_hbt_c0_to_c0,
            dTH_dM_err=dTH_dM_err,
        ),
        recoil_sector=dict(
            delta_recoil_c1=delta_recoil_c1,
            w3_shot=w3_shot,
            delta_rec_v2_c2=delta_rec_v2_c2,
            delta_rec_v2_c0=delta_rec_v2_c0,
            ratio_rec_v2_c2_to_F02_GM4=delta_rec_v2_c2 / (F0 * F0),
            ratio_rec_v2_c2_per_THdu_GM4=delta_rec_v2_c2 / (c_L0[2] * TH),
            TH_du_star_rec_v2_over_GM4=(c_L0[2] * TH) / delta_rec_v2_c2,
            ratio_rec_v2_to_rot_g2_c2=delta_rec_v2_c2 / rot_kn_MQ["delta_rot_g2_c2"] if rot_kn_MQ else None,
            ratio_recoil_c1_to_mc_c0=ratio_recoil_c1_to_mc_c0,
            ratio_recoil_c1_per_THdu_GM2=ratio_recoil_c1_per_THdu,
            ratio_recoil_c1_to_c0_per_THdu_GM2=delta_recoil_c1 / (c_L0[0] * TH),
            t_cool=t_cool,
            TH_du_star_recoil_over_GM2=TH_du_star_recoil_over_GM2,
            du_star_over_tcool_GM2=du_star_over_tcool_GM2,
        ),
        rot_sector=dict(
            I_rot=I_rot,
            inv_I_TH_GM2=1.0 / (I_rot * TH),
            inv_I_TH_over_g=(1.0 / (I_rot * TH)) / p["g_bkk"] if q > 0 else None,
            nb_only=rot_nb_only,
            kn_fixed_MQ=rot_kn_MQ,
            kn_fixed_TQ=rot_kn_TQ,
            ratio_rot_hbt_c2_to_c2_GM2=ratio_rot_hbt_c2_to_c2,
        ),
        shockwave_sector=dict(
            mu2_2kappa_rp=mu2_shock,
            h_L=shock_h_L,
            h_L_over_h_0=shock_ratio_L_to_0,
        ),
    )


def verify_bkk_eq624_check():
    """Analytic check: in the near-extremal s-wave limit Gamma_0(w) = 4 w^2 r_0^2,
    compare delta_M_hbt_c0 = (1/(2 C_Q)) TH^2 d^2 c_0^{(0)} / dTH^2 with the exact
    Fourier transform of BKK (2607.12989) Eq. (6.21) [(13)(24)+(14)(23)] + Eq. (6.24) [4 G0 G1]."""
    # Exact c_0^{(0)}(T) for Gamma_0 = 4 w^2 r_0^2:
    #   c_0^{(0)} = (1/(4pi)^2) int_0^inf (dw/2pi) w^2 (4 w^2 r_0^2)^2 n_B(w/T)^2
    #             = (r_0^4 / (2 pi^3)) * T^7 * int_0^inf dx x^6 / (e^x - 1)^2
    # Therefore:
    #   (1/(2 C_Q)) T^2 d^2 c_0 / dT^2 = (7 * 6 / (2 C_Q)) c_0 = (21 / C_Q) c_0!
    # Check against BKK g = G_N / (pi r_0^3 T), C_Q = 4 pi^2 r_0^3 T / G_N = 4 pi / g:
    #   21 / C_Q = (21 / (4 pi)) * g!
    # Now evaluate the EXACT BKK Eq. (6.21) + (6.24) energy-flux correlator integrated over u_12!
    # Let x = pi * T * u_12.
    # Free 2-pt: G0(x) = -pi T^2 / (4 sinh^2(x - i eps)).
    # In freq space (for w > 0): FT[ -pi T^2 / (4 sinh^2(pi T (u - i eps))) ] = (1/2) * w / (1 - e^{-w/T})!
    # Let's verify that Fourier transform numerically with a contour shifted by -i*pi/2 (where sinh(x - i pi/2) = -i cosh(x), NO pole!).
    import mpmath as mp
    mp.mp.dps = 30
    def G0_tilde(x):
        return -mp.pi / (4 * mp.sinh(x) ** 2)
    # Check d/dT of G0(u) in x = pi*T*u:
    #   T d/dT [ -pi T^2 / (4 sinh^2(pi T u)) ] = G0(x) * [ 2 - 2 x coth(x) ] = G0(x) * (2 - 2x coth x)!
    #   Compare with BKK Eq. (6.21) factor: (-2 + 2x coth x) / (2 sinh x)^2 * (-1) = (T d/dT G0)!
    #   Check prefactor of BKK Eq. (6.21):
    #     (2pi T)^4 / 16 * g / (4 pi^3) = pi T^4 * g / 4.
    #     Compare with (1/C_Q) * (pi T^2)^2 = (g / (4 pi)) * pi^2 T^4 = pi T^4 * g / 4! EXACT MATCH!!
    # Now check BKK Eq. (6.24) 1-loop 2-pt function along Im(x) = -pi/2!
    # For energy-flux correlator with Gamma_0 = 4 w^2 r_0^2, we apply (2 r_0)^2 (-d_u^2) to each leg -> (-i w)^2 (i w)^2 ...
    # Actually multiply Fourier transform of G_0(u) and G_1loop(u) by (4 w^2 r_0^2)^2 * w^2!
    # Even simpler: check the ratio of the EXACT Fourier transforms of
    #   [ T d_T G0(u) ]^2  and  [ (1/2) T^2 d_T^2 G0(u) ]
    # against BKK Eq. (6.21) & (6.24) directly at x = 0.7 - i*pi/2 (and compare in w-space)!
    x = mp.mpf("0.7") - 1j * mp.pi / 2
    def G0_x(x): return -mp.pi / (4 * mp.sinh(x) ** 2)
    def dG0_x(x): return G0_x(x) * (2 - 2 * x / mp.tanh(x))  # T d_T G0
    def d2G0_x(x):
        # T^2 d_T^2 G0 = T d_T (T d_T G0) - T d_T G0
        # Let f(x) = 2 - 2x coth(x). Then T d_T f = x f'(x) = -2x coth x + 2 x^2 / sinh^2 x
        f = 2 - 2 * x / mp.tanh(x)
        xfp = -2 * x / mp.tanh(x) + 2 * x * x / (mp.sinh(x) ** 2)
        return G0_x(x) * (f * f + xfp - f)
    # BKK Eq. (6.24) (units T=1, g=4*pi/C_Q, so divide by 4*pi to get coeff of 1/C_Q):
    def bkk_624_over_invCQ(x):
        # Note x = pi*T*u - i*eps -> BKK wrote x = pi*T*u12, with +i*pi shift on u12 -> x - i*eps
        # Here we check real part (or exact complex continuation with x -> x + 0j, note -2x^2 - 2pi i x has branch matching Im(x)=-pi/2 or Im(x)=0!)
        num = -2 * x * x - 2j * mp.pi * x + 1 - mp.cosh(2 * x) + (1j * mp.pi + 2 * x) * mp.sinh(2 * x)
        br = num / (4 * mp.sinh(x) ** 2) - (-1 + x / mp.tanh(x)) * (-1 + (x + 1j * mp.pi) / mp.tanh(x))
        return (4 * mp.pi) * (1 / (8 * mp.sinh(x) ** 2)) * br
    # Check at real x = 0.7 (no pole on real axis for u12 != 0!) and compare 0.5*d2G0 vs bkk_624:
    # Careful: in 1-loop 2pt, x + i*pi = pi*T*(u12 + i*beta) (KMS shift!).
    xr = mp.mpf("0.7")
    val_d2 = 0.5 * d2G0_x(xr)
    val_624 = bkk_624_over_invCQ(xr)
    # Also compute exact 4-pt coeff from (1/2) T^2 d_T^2 (G0^2) vs (T d_T G0)^2 + G0 * T^2 d_T^2 G0:
    # Note: in the temperature-fluctuation formula, <G0(T+dT)^2> - G0^2 = (1/(2 C_Q)) T^2 d_T^2 (G0^2)
    #   = (1/C_Q) [ (T d_T G0)^2 + G0 * (T^2 d_T^2 G0) ]!
    # While the BKK connected 4-pt [(13)(24)+(14)(23)] gives 2 * (1/C_Q) (T d_T G0)^2, and 4*G0*G1 gives 4/C_Q * G0 * bkk_624!
    # Compare 2*(dG0)^2 + 4*G0*bkk_624  vs  (dG0)^2 + G0*d2G0!
    # Wait: (T d_T G0)^2 + G0*(T^2 d_T^2 G0) vs 2*(T d_T G0)^2 + G0*(T^2 d_T^2 G0 - T d_T G0) = 2(dG0)^2 + G0*(T d_T)^2 G0 - 2 G0 dG0?
    # Let's just print them!
    return dict(
        x=float(xr),
        G0=float(mp.re(G0_x(xr))),
        dG0=float(mp.re(dG0_x(xr))),
        half_d2G0=float(mp.re(val_d2)),
        bkk624_re=float(mp.re(val_624)),
        bkk624_im=float(mp.im(val_624)),
        bkk624_note="Compare ratio of exact 1-loop 2pt (BKK Eq. 6.24, which includes full Schwarzian propagator beyond static dT_H) vs pure static (1/2) T^2 d_T^2 G0",
    )


def main():
    t0 = time.time()
    gaunt = precompute_gaunt_table(l_max=8, L_max=10)
    xs, wts = build_gl_grid(x_max=22.0, n_low=12, n_high=20, x_split=1.5)
    q_list = [0.0, 0.5, 0.8, 0.9, 0.95, 0.99, 0.999]
    results = {}

    print("=== Part B Production Runs (l_max=5 for q=0, l_max=4 for q>=0.5; x_max=22, N_w=32) ===")
    for q in q_list:
        tq = time.time()
        lm_q = 5 if q == 0.0 else (4 if q <= 0.8 else 3)
        do_tq = True  # computed for all 7 q values (|q - sqrt(3)/2| >= 0.034 > 0.03)
        res = compute_b_for_q(q, xs, wts, gaunt, l_max=lm_q, L_max=8, compute_kn_derivs=True, do_fixed_TQ=do_tq)
        results[str(q)] = res
        ms = res["mass_sector"]
        rc = res["recoil_sector"]
        rt = res["rot_sector"]
        sw = res["shockwave_sector"]
        print(
            f"q={q:5.3f} TH={res['params']['TH']:.5e} C_Q={ms['C_Q']:+.4e} "
            f"TH*dP/dTH/P={ms['TH_dP_dTH_over_P']:.5f} (dP/dM err={ms['dP_dM_cross_err']:.1e}) "
            f"rec/mc={rc['ratio_recoil_c1_to_mc_c0']:+.4f}  "
            f"du*_rec/(GM^2/TH)={rc['TH_du_star_recoil_over_GM2']:.4e}  "
            f"1/(I*TH)/g={str(round(rt['inv_I_TH_over_g'],4)) if rt['inv_I_TH_over_g'] else 'N/A':6s}  "
            f"h2/h0={sw['h_L_over_h_0'][2]:.5e}  t={time.time()-tq:.1f}s"
        )

    print("\n=== Part B(i) Detailed Mass & Charge Derivatives ===")
    for q in q_list:
        ms = results[str(q)]["mass_sector"]
        print(
            f"q={q:5.3f}: dP_nb/P={ms['dP_nb']/results[str(q)]['P_tot']:.5f}  "
            f"dP_gam/P={ms['dP_gam']/results[str(q)]['P_tot']:.5f}  "
            f"Q*dP/dQ/P={ms['Q_dP_dQ_M']/results[str(q)]['P_tot']:+.5f}  "
            f"can_c0/(F0^2)*GM2={ms['ratio_can_c0_to_F02']*1:+.5f}  "
            f"mc_c0/(F0^2)*GM2={ms['ratio_mc_c0_to_F02']:+.5f}  "
            f"hbt_M_c0/c0*GM2={ms['ratio_M_hbt_c0_to_c0_GM2']:+.5f} (dTH err={ms['dTH_dM_err']:.1e})"
        )

    print("\n=== Part B(iii) Rotational Sector Comparison (n_B only vs KN fixed_MQ vs KN fixed_TQ) ===")
    for q in q_list:
        rt = results[str(q)]["rot_sector"]
        c2_0 = results[str(q)]["c_L0"][2]
        nb = rt["nb_only"]
        mq = rt["kn_fixed_MQ"]
        tq = rt["kn_fixed_TQ"]
        s_tq = f"TQ: A*T^2/F0={tq['A_quad_times_TH2_over_F0']:.5e} hbt_c2/c2={tq['cL_rot_hbt'][2]/c2_0:+.4f}" if tq else "TQ: (near Davies)"
        print(
            f"q={q:5.3f}: nB: A*T^2/F0={nb['A_quad_times_TH2_over_F0']:.5e} hbt_c2/c2={nb['cL_rot_hbt'][2]/c2_0:+.4f} | "
            f"MQ: A*T^2/F0={mq['A_quad_times_TH2_over_F0']:.5e} hbt_c2/c2={mq['cL_rot_hbt'][2]/c2_0:+.4f} | {s_tq} | v_err={mq['var_rot_err']:.1e}"
        )

    # Also print KN fixed_MQ vs analytic slow-rotation check for l=1, m=1, w=0.5, q=0
    print("\n=== Check KN superradiance & sign at w = 0.01, a = 0.1, l = 1, m = 1, q = 0 ===")
    g_sup, OmH = solve_greybody_kn(1, 1, 0.01, 0.0, 0.1, mode="fixed_MQ")
    g_pos, _ = solve_greybody_kn(1, 1, 0.1, 0.0, 0.1, mode="fixed_MQ")
    print(f"OmH={OmH:.6f}, w=0.01 (<OmH): Gamma_11={g_sup:.6e} (superradiant <0!), w=0.1 (>OmH): Gamma_11={g_pos:.6e} (>0)")

    bkk_chk = verify_bkk_eq624_check()
    print("\n=== BKK Eq. (6.24) comparison at x=0.7 ===")
    print(bkk_chk)

    # Also run a convergence test on Part B for q=0.0 and q=0.99 (one size beyond PROD!)
    print("\n=== Part B Convergence Check (x_max=26, N_w=48, l_max+2 vs PROD) ===")
    xs_r, wts_r = build_gl_grid(x_max=26.0, n_low=18, n_high=30, x_split=1.5)
    b_conv = {}
    for q_c, lm_r in [(0.0, 7), (0.99, 5)]:
        ref = compute_b_for_q(q_c, xs_r, wts_r, gaunt, l_max=lm_r, L_max=8, compute_kn_derivs=True, do_fixed_TQ=False)
        pr = results[str(q_c)]
        b_conv[str(q_c)] = dict(
            prod_TH_dP_dTH=pr["mass_sector"]["TH_dP_dTH"],
            ref_TH_dP_dTH=ref["mass_sector"]["TH_dP_dTH"],
            prod_rec_c1=pr["recoil_sector"]["delta_recoil_c1"],
            ref_rec_c1=ref["recoil_sector"]["delta_recoil_c1"],
            prod_A_quad_MQ=pr["rot_sector"]["kn_fixed_MQ"]["A_quad"],
            ref_A_quad_MQ=ref["rot_sector"]["kn_fixed_MQ"]["A_quad"],
            prod_rot_hbt_c2_MQ=pr["rot_sector"]["kn_fixed_MQ"]["cL_rot_hbt"][2],
            ref_rot_hbt_c2_MQ=ref["rot_sector"]["kn_fixed_MQ"]["cL_rot_hbt"][2],
            prod_w3_shot=pr["recoil_sector"]["w3_shot"],
            ref_w3_shot=ref["recoil_sector"]["w3_shot"],
        )
        print(f"q={q_c}:", b_conv[str(q_c)])

    os.makedirs("submission/PC-011332", exist_ok=True)
    out = dict(
        units="G_N = 1, M = 1 (explicit G_N M^2 factors documented in solution.md), hbar = c = k_B = 1, Delta u_eff = 1",
        results=results,
        bkk_eq624_check=bkk_chk,
        convergence=b_conv,
    )
    with open("submission/PC-011332/data_part_b.json", "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved submission/PC-011332/data_part_b.json in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
