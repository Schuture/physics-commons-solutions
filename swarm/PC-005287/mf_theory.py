#!/usr/bin/env python3
"""
Exact analytical / semi-analytical mean-field solvers for sheared active tissues:
  1. HL-ind   : Matoz-Fernandez et al. PRL 118, 158105 (Eqs. S9-S15), exact bisection.
  2. HL-reset : Exact extension with Poisson local shear-stress resetting rate phi*k
                at arbitrary (gammadot, k, D0) via exact piecewise-exponential solution.
  3. MF-Levy  : 1D mean-field master equation with heavy-tailed 2D Eshelby kicks
                w(xi) ~ A * |xi|^{-2} (truncated at |xi| <= xi_max), with and without resetting.

All units: G0 = 1, sigma_c = 1, tau = 1 (general parameters supported).
"""
import numpy as np
from scipy.optimize import brentq


# ---------------------------------------------------------------------------
# 1. Exact HL-ind (Matoz-Fernandez et al. PRL 118, 158105, Eqs. S9-S15)
# ---------------------------------------------------------------------------
def hl_ind_fixed_D(D, gammadot, G0=1.0, sigma_c=1.0, tau=1.0):
    """Exact steady-state Gamma and mean stress sigma_M at fixed D (solve ODE directly to be 100% safe)."""
    return hl_reset_fixed_D(D, gammadot, r_reset=0.0, G0=G0, sigma_c=sigma_c, tau=tau)


def hl_ind_solve(gammadot, D0, alpha, G0=1.0, sigma_c=1.0, tau=1.0):
    """Self-consistent solution of D = alpha * Gamma(D, gammadot) + D0."""
    return hl_reset_solve(gammadot, D0, r_reset=0.0, alpha=alpha, G0=G0, sigma_c=sigma_c, tau=tau)


# ---------------------------------------------------------------------------
# 2. Exact HL-reset:
#    D P'' - v P' - (r + Theta(|s|-sc)/tau) P + (Gamma + r) delta(s) = 0
#    where v = G0*gammadot, r = phi*k >= 0, Gamma = (1/tau) int_{|s|>sc} P ds.
# ---------------------------------------------------------------------------
def _hl_reset_coeffs(D, v, r, sigma_c=1.0, tau=1.0):
    """
    Exact solution of D P'' - v P' - (r + Theta(|s|-sc)/tau) P + delta(s) = 0
    (unit flux source at s=0; rescale by Q = Gamma + r to normalize int P = 1).
    Returns (P_int_total, P_int_over, mean_s_unnorm, Gamma_unnorm, eval_fn).
    """
    D = max(D, 1e-18)
    inv_tau = 1.0 / tau
    sc = sigma_c

    # Outer roots: D lam^2 - v lam - (r + inv_tau) = 0
    disc_o = np.sqrt(v * v + 4.0 * D * (r + inv_tau))
    lam_p = (v + disc_o) / (2.0 * D)   # > 0, used on s < -sc
    lam_m = (v - disc_o) / (2.0 * D)   # < 0, used on s > +sc

    # Inner roots: D mu^2 - v mu - r = 0
    if r == 0.0 and abs(v) < 1e-15:
        # Pure diffusion on [-sc, sc]: linear pieces
        # P(s) = A_L + B_L (s + sc) on [-sc, 0], A_R + B_R (s - sc) on [0, sc]
        # Decay: P(s) = C_L e^{lam_p(s+sc)} for s<-sc, C_R e^{lam_m(s-sc)} for s>sc
        # Match at +-sc: A_L = C_L, D B_L = D lam_p C_L => B_L = lam_p C_L
        #                A_R = C_R, D B_R = D lam_m C_R => B_R = lam_m C_R
        # At 0: C_L (1 + lam_p sc) = C_R (1 - lam_m sc)
        # Flux jump: D(B_L - B_R) = 1  (since -D(P'(0+)-P'(0-)) = 1)
        fL = 1.0 + lam_p * sc
        fR = 1.0 - lam_m * sc
        # C_L fL = C_R fR = P0
        C_L = 1.0 / (D * (lam_p - lam_m * fL / fR))
        C_R = C_L * fL / fR
        int_over_L = C_L / lam_p
        int_over_R = C_R / (-lam_m)
        int_in_L = C_L * (sc + 0.5 * lam_p * sc * sc)
        int_in_R = C_R * (sc - 0.5 * lam_m * sc * sc)
        I_tot = int_over_L + int_over_R + int_in_L + int_in_R
        I_over = int_over_L + int_over_R
        # mean s = 0 by symmetry
        def eval_p(s):
            s = np.asarray(s, dtype=float)
            out = np.zeros_like(s)
            m1 = s <= -sc
            m2 = (s > -sc) & (s <= 0)
            m3 = (s > 0) & (s < sc)
            m4 = s >= sc
            out[m1] = C_L * np.exp(lam_p * (s[m1] + sc))
            out[m2] = C_L * (1.0 + lam_p * (s[m2] + sc))
            out[m3] = C_R * (1.0 + lam_m * (s[m3] - sc))
            out[m4] = C_R * np.exp(lam_m * (s[m4] - sc))
            return out / I_tot
        return I_tot, I_over, 0.0, inv_tau * I_over, eval_p

    if r == 0.0:
        # Inner roots are 0 and k = v/D (> 0 for v > 0)
        k = v / D
        # Parameterize using C_L = P(-sc), C_R = P(+sc) so all exponentials decay (<= 0 exponent)!
        # For s in [-sc, 0]: P(s) = A_L + B_L e^{k s}
        # Better: P(s) = C_L * g1_L(s) + (C_L * lam_p / k) * (e^{k(s+sc)} - 1)
        # Wait: check P(-sc)=C_L, P'(-sc)=lam_p C_L => with P(s) = C_L + c_L (e^{k(s+sc)} - 1), P'(-sc) = c_L k = lam_p C_L!
        # For s in [0, sc]: P(s) = C_R + (lam_m C_R / k) * (e^{k(s-sc)} - 1)
        # Wait: if k*sc is large, e^{k sc} overflows! Use exp(-k sc) instead:
        # On [-sc, 0]: P(s) = a_L + b_L e^{k s} (here k s <= 0, safe!)
        #   At -sc: a_L + b_L e^{-k sc} = C_L,  k b_L e^{-k sc} = lam_p C_L  =>  b_L = (lam_p/k) e^{k sc} C_L -> write w_L = b_L e^{-k sc} = (lam_p/k) C_L
        #   So P(s) = C_L [1 - (lam_p/k) + (lam_p/k) e^{k(s+sc)}], wait still overflows for s=0!
        # Instead divide by e^{k sc}: let alpha_L = C_L e^{k sc}, then on [-sc, 0]:
        #   P(s) = alpha_L [ (1 - lam_p/k) e^{-k sc} + (lam_p/k) e^{k s} ]  (BOTH exponents <= 0!!)
        # On [0, sc]: P(s) = C_R [ (1 - lam_m/k) + (lam_m/k) e^{k(s-sc)} ]  (exponent <= 0!!)
        ek = np.exp(-k * sc) if k * sc < 700 else 0.0
        rl = lam_p / k
        rm = lam_m / k
        # Values at s = 0:
        #   P(0-) = alpha_L * [(1 - rl)*ek + rl]
        #   P'(0-) = alpha_L * k * rl = alpha_L * lam_p
        #   P(0+) = C_R * [(1 - rm) + rm*ek]
        #   P'(0+) = C_R * lam_m * ek
        # Continuity: alpha_L * uL = C_R * uR
        # Flux jump: D*(P'(0-) - P'(0+)) = 1  =>  alpha_L * D*lam_p - C_R * D*lam_m*ek = 1
        uL = (1.0 - rl) * ek + rl
        uR = (1.0 - rm) + rm * ek
        # Substitute alpha_L = C_R * uR / uL (note uL > 0, uR > 0? Check: rl > 1 => 1-rl < 0; ek < 1 => uL > 0! And rm < 0 => 1-rm > 1, ek*rm small => uR > 0!)
        denom = D * (lam_p * uR - lam_m * ek * uL)
        C_R = uL / denom
        alpha_L = uR / denom
        C_L = alpha_L * ek
        # Integrals:
        # Over (-inf, -sc): int = C_L / lam_p ; int s P = C_L * (-sc/lam_p - 1/lam_p^2)
        I_oL = C_L / lam_p
        S_oL = C_L * (-sc / lam_p - 1.0 / (lam_p * lam_p))
        # Over (sc, +inf): int = C_R / (-lam_m) ; int s P = C_R * (sc/(-lam_m) + 1/lam_m^2)
        I_oR = C_R / (-lam_m)
        S_oR = C_R * (sc / (-lam_m) + 1.0 / (lam_m * lam_m))
        # Inner [-sc, 0]: P(s) = alpha_L [ c0 + rl e^{k s} ], c0 = (1-rl)*ek
        c0L = (1.0 - rl) * ek
        I_iL = alpha_L * (c0L * sc + rl * (1.0 - ek) / k)
        # int_{-sc}^0 s e^{k s} ds = (0 - (-sc) ek)/k - (1 - ek)/k^2
        s_exp_L = (sc * ek) / k - (1.0 - ek) / (k * k)
        S_iL = alpha_L * (-0.5 * c0L * sc * sc + rl * s_exp_L)
        # Inner [0, sc]: P(s) = C_R [ c0R + rm e^{k(s-sc)} ], c0R = 1 - rm
        c0R = 1.0 - rm
        I_iR = C_R * (c0R * sc + rm * (1.0 - ek) / k)
        # int_0^sc s e^{k(s-sc)} ds = (sc - 0)/k - (1 - ek)/k^2
        s_exp_R = sc / k - (1.0 - ek) / (k * k)
        S_iR = C_R * (0.5 * c0R * sc * sc + rm * s_exp_R)
        I_tot = I_oL + I_oR + I_iL + I_iR
        I_over = I_oL + I_oR
        S_tot = S_oL + S_oR + S_iL + S_iR
        def eval_p(s):
            s = np.asarray(s, dtype=float)
            out = np.zeros_like(s)
            m1 = s <= -sc
            m2 = (s > -sc) & (s <= 0)
            m3 = (s > 0) & (s < sc)
            m4 = s >= sc
            out[m1] = C_L * np.exp(lam_p * (s[m1] + sc))
            out[m2] = alpha_L * (c0L + rl * np.exp(k * s[m2]))
            out[m3] = C_R * (c0R + rm * np.exp(k * (s[m3] - sc)))
            out[m4] = C_R * np.exp(lam_m * (s[m4] - sc))
            return out / I_tot
        return I_tot, I_over, S_tot, inv_tau * I_over, eval_p

    # General r > 0: inner roots mu_p > 0, mu_m < 0
    disc_i = np.sqrt(v * v + 4.0 * D * r)
    mu_p = (v + disc_i) / (2.0 * D)
    mu_m = (v - disc_i) / (2.0 * D)
    dm = mu_p - mu_m
    ep = np.exp(-mu_p * sc) if mu_p * sc < 700 else 0.0
    em = np.exp(mu_m * sc) if -mu_m * sc < 700 else 0.0  # mu_m < 0, so em <= 1

    # Left inner [-sc, 0]: write in terms of a_L = C_L * e^{mu_p * sc} (safe, bounded!):
    #   Match P(-sc) = C_L, P'(-sc) = lam_p C_L:
    #   P(s) = C_L [ p1 e^{mu_p(s+sc)} + p2 e^{mu_m(s+sc)} ]
    #   with p1 = (lam_p - mu_m)/dm, p2 = (mu_p - lam_p)/dm
    #   Multiply/divide by e^{mu_p sc}: let A_L = C_L * e^{mu_p sc}
    #   P(s) = A_L [ p1 e^{mu_p s} + p2 ep e^{mu_m(s+sc)} ]  (both exponents <= 0!)
    p1L = (lam_p - mu_m) / dm
    p2L = (mu_p - lam_p) / dm
    # Right inner [0, sc]: match P(sc) = C_R, P'(sc) = lam_m C_R:
    #   P(s) = C_R [ p1R e^{mu_p(s-sc)} + p2R e^{mu_m(s-sc)} ]
    #   Let A_R = C_R * e^{-mu_m sc} (note mu_m < 0 so e^{mu_m sc} = em <= 1)
    #   P(s) = A_R [ p1R em e^{mu_p(s-sc)} + p2R e^{mu_m s} ]  (both exponents <= 0!)
    p1R = (lam_m - mu_m) / dm
    p2R = (mu_p - lam_m) / dm

    # Values and derivatives at s = 0:
    uL = p1L + p2L * ep * em
    duL = p1L * mu_p + p2L * mu_m * ep * em
    uR = p1R * ep * em + p2R
    duR = p1R * mu_p * ep * em + p2R * mu_m
    # Continuity: A_L uL = A_R uR
    # Flux jump: D (duL * A_L - duR * A_R) = 1
    # Note uL > 0, uR > 0 strictly? Check using sign or just 2x2 solve!
    det = D * (duL * uR - duR * uL)
    A_L = uR / det
    A_R = uL / det
    C_L = A_L * ep
    C_R = A_R * em

    # Exact integrals
    def _int_exp(a, b, r0):
        """int_a^b e^{r0 (s - shift)} is evaluated directly below."""
        pass
    # Over (-inf, -sc):
    I_oL = C_L / lam_p
    S_oL = C_L * (-sc / lam_p - 1.0 / (lam_p * lam_p))
    # Over (sc, +inf):
    I_oR = C_R / (-lam_m)
    S_oR = C_R * (sc / (-lam_m) + 1.0 / (lam_m * lam_m))
    # Left [-sc, 0]: A_L [ p1L e^{mu_p s} + p2L ep e^{mu_m(s+sc)} ]
    # int_{-sc}^0 e^{mu_p s} ds = (1 - ep)/mu_p
    # int_{-sc}^0 e^{mu_m(s+sc)} ds = (em - 1)/mu_m = (1 - em)/(-mu_m)
    I_iL = A_L * (p1L * (1.0 - ep) / mu_p + p2L * ep * (em - 1.0) / mu_m)
    s_pL = (sc * ep) / mu_p - (1.0 - ep) / (mu_p * mu_p)
    s_mL = (sc) / mu_m - (em - 1.0) / (mu_m * mu_m)
    # double check s_mL = int_{-sc}^0 s e^{mu_m(s+sc)} ds:
    #   [s e^{mu_m(s+sc)}/mu_m - e^{mu_m(s+sc)}/mu_m^2]_{-sc}^0 = -em/mu_m^2 - (-sc/mu_m - 1/mu_m^2) = sc/mu_m + (1 - em)/mu_m^2
    s_mL = sc / mu_m + (1.0 - em) / (mu_m * mu_m)
    S_iL = A_L * (p1L * s_pL + p2L * ep * s_mL)

    # Right [0, sc]: A_R [ p1R em e^{mu_p(s-sc)} + p2R e^{mu_m s} ]
    I_iR = A_R * (p1R * em * (1.0 - ep) / mu_p + p2R * (em - 1.0) / mu_m)
    # int_0^sc s e^{mu_p(s-sc)} ds = sc/mu_p - (1-ep)/mu_p^2
    s_pR = sc / mu_p - (1.0 - ep) / (mu_p * mu_p)
    # int_0^sc s e^{mu_m s} ds = [s e^{mu_m s}/mu_m - e^{mu_m s}/mu_m^2]_0^sc = sc em/mu_m - (em - 1)/mu_m^2
    s_mR = sc * em / mu_m - (em - 1.0) / (mu_m * mu_m)
    S_iR = A_R * (p1R * em * s_pR + p2R * s_mR)

    I_tot = I_oL + I_oR + I_iL + I_iR
    I_over = I_oL + I_oR
    S_tot = S_oL + S_oR + S_iL + S_iR

    def eval_p(s):
        s = np.asarray(s, dtype=float)
        out = np.zeros_like(s)
        m1 = s <= -sc
        m2 = (s > -sc) & (s <= 0)
        m3 = (s > 0) & (s < sc)
        m4 = s >= sc
        out[m1] = C_L * np.exp(lam_p * (s[m1] + sc))
        out[m2] = A_L * (p1L * np.exp(mu_p * s[m2]) + p2L * ep * np.exp(mu_m * (s[m2] + sc)))
        out[m3] = A_R * (p1R * em * np.exp(mu_p * (s[m3] - sc)) + p2R * np.exp(mu_m * s[m3]))
        out[m4] = C_R * np.exp(lam_m * (s[m4] - sc))
        return out / I_tot

    return I_tot, I_over, S_tot, inv_tau * I_over, eval_p


def hl_reset_fixed_D(D, gammadot, r_reset=0.0, G0=1.0, sigma_c=1.0, tau=1.0):
    v = G0 * gammadot
    I_tot, I_over, S_tot, G_un, eval_p = _hl_reset_coeffs(D, v, r_reset, sigma_c, tau)
    Gamma = G_un / I_tot
    sigma = S_tot / I_tot
    return Gamma, sigma, eval_p


def hl_reset_solve(gammadot, D0, r_reset, alpha, G0=1.0, sigma_c=1.0, tau=1.0):
    """Self-consistent root finding: D - D0 - alpha * Gamma(D) = 0."""
    def res(logD):
        D = np.exp(logD)
        Gamma, _, _ = hl_reset_fixed_D(D, gammadot, r_reset, G0, sigma_c, tau)
        return D - D0 - alpha * Gamma

    # Bracket in logD
    lo = np.log(max(D0, 1e-16))
    if res(lo) >= 0.0:
        D = np.exp(lo)
    else:
        hi = max(lo + 2.0, np.log(alpha / tau + D0 + abs(G0 * gammadot) + 1.0))
        while res(hi) < 0.0:
            hi += 2.0
        D = np.exp(brentq(res, lo, hi, xtol=1e-13, rtol=1e-13))
    Gamma, sigma, eval_p = hl_reset_fixed_D(D, gammadot, r_reset, G0, sigma_c, tau)
    return dict(D=D, Gamma=Gamma, sigma=sigma, eval_p=eval_p)


# ---------------------------------------------------------------------------
# 3. 1D Mean-Field Levy-kick Master Equation (2D Eshelby w(xi) = A / |xi|^2)
#    0 = -v P' + A_tot int (P(s-xi)-P(s)) w_hat(xi) dxi - (r + Theta(|s|-sc)/tau) P + (Gamma+r) delta(s)
#    with w_hat(xi) = 1/|xi|^2 for xi_min < |xi| < xi_max, normalized so total jump rate ~ A_tot.
# ---------------------------------------------------------------------------
def mf_levy_solve(gammadot, A_to, r_reset, A_pl, xi_max=1.0, M=201, smax=2.2, G0=1.0, sigma_c=1.0, tau=1.0):
    """
    Finite-volume / conservative discretization of the 1D Levy master equation on [-smax, smax].
    Kernel between distinct bins i != j: K_ij = (1/d_ij^2) * ds (truncated at |s_i - s_j| <= xi_max).
    Notice: total variance per unit A_tot is 2 * int_{ds}^{xi_max} xi^2 / xi^2 dxi = 2*(xi_max - ds) ~ 2*xi_max.
    To match a prescribed turnover noise diffusion D_to, set A_to = D_to / (xi_max) (or pass A_to directly).
    """
    assert M % 2 == 1
    s = np.linspace(-smax, smax, M)
    ds = s[1] - s[0]
    mid = M // 2
    v = G0 * gammadot

    # Build jump matrix J (unit A=1), conserving probability
    diff = np.abs(s[:, None] - s[None, :])
    J = np.zeros((M, M))
    mask = (diff > 0.5 * ds) & (diff <= xi_max + 0.5 * ds)
    J[mask] = ds / (diff[mask] ** 2)
    # Remove diagonal and make column-sum = 0 (outflow includes jumps outside [-smax, smax])
    # Wait: for s near +-smax, add tail outflow analytically so we don't artificially reflect at +-smax
    out = np.zeros(M)
    for i in range(M):
        # sum over j inside grid + analytic tail beyond smax (up to xi_max)
        s_i = s[i]
        out[i] = J[:, i].sum()
        if s_i + xi_max > smax:
            a = max(ds * 0.5, smax - s_i)
            out[i] += max(0.0, 1.0 / a - 1.0 / xi_max)
        if s_i - xi_max < -smax:
            a = max(ds * 0.5, s_i + smax)
            out[i] += max(0.0, 1.0 / a - 1.0 / xi_max)
    np.fill_diagonal(J, -out)

    # Upwind drift matrix for -v dP/ds
    L_adv = np.zeros((M, M))
    if v >= 0:
        for i in range(M):
            L_adv[i, i] -= v / ds
            if i > 0:
                L_adv[i, i - 1] += v / ds
    else:
        for i in range(M):
            L_adv[i, i] += v / ds
            if i < M - 1:
                L_adv[i, i + 1] -= v / ds

    over = (np.abs(s) >= sigma_c).astype(float) / tau
    e0 = np.zeros(M)
    e0[mid] = 1.0 / ds

    def eval_at_A(A_tot):
        Mat = L_adv + A_tot * J - np.diag(r_reset + over)
        p = np.linalg.solve(Mat, -e0)
        p = np.maximum(p, 0.0)
        norm = p.sum() * ds
        p /= norm
        Gamma = (over * p).sum() * ds
        sigma = (s * p).sum() * ds
        return Gamma, sigma, p

    # Self-consistent: A_tot = A_to + A_pl * Gamma(A_tot)
    def res(logA):
        A = np.exp(logA)
        G, _, _ = eval_at_A(A)
        return A - A_to - A_pl * G

    if A_pl == 0.0:
        A_tot = A_to
    else:
        lo = np.log(max(A_to, 1e-12))
        if res(lo) >= 0.0:
            A_tot = np.exp(lo)
        else:
            hi = max(lo + 2.0, np.log(A_to + A_pl / tau + 1.0))
            while res(hi) < 0.0:
                hi += 2.0
            A_tot = np.exp(brentq(res, lo, hi, xtol=1e-10, rtol=1e-10))
    Gamma, sigma, p = eval_at_A(A_tot)
    # Effective diffusion coefficient of the Levy jump matrix: D_eff = 0.5 * A_tot * int xi^2 / xi^2 dxi ~ A_tot * (xi_max - ds)
    d_unit = np.sum((diff[:, mid] ** 2) * J[:, mid]) * 0.5
    return dict(A_tot=A_tot, D_to_equiv=A_to * d_unit, Gamma=Gamma, sigma=sigma, s=s, P=p, d_unit=d_unit)


if __name__ == "__main__":
    # Verify limiting cases of hl_reset_solve!
    print("=== Verification of HL analytical solvers ===")
    # 1. Verify HL-reset ODE solution by numerical quadrature normalization & residual
    for (gd, D0, r, alpha) in [(0.0, 1e-3, 0.0, 0.25), (1e-4, 1e-3, 0.0, 0.25),
                                (1e-4, 1e-4, 1e-2, 0.25), (0.05, 1e-3, 1e-2, 0.25),
                                (1e-5, 1e-6, 1e-3, 0.25)]:
        sol = hl_reset_solve(gd, D0, r, alpha)
        s = np.linspace(-3.0, 3.0, 60001)
        p = sol["eval_p"](s)
        ds = s[1] - s[0]
        norm = np.trapezoid(p, s)
        sig_num = np.trapezoid(s * p, s)
        gam_num = np.trapezoid(p * (np.abs(s) >= 1.0), s)
        # Check Maxwell limit when r > 0 and D0 << 1: eta = 1/r
        print(f"gd={gd:7.1e} D0={D0:7.1e} r={r:7.1e}: sig={sol['sigma']:.6e} (num_err={abs(sig_num-sol['sigma']):.1e}) "
              f"Gam={sol['Gamma']:.6e} (num_err={abs(gam_num-sol['Gamma']):.1e}) norm_err={abs(norm-1):.1e}")
    # 2. Check small-D0 viscosity of HL-ind vs PRL 118 Eq. S24 (1/(12 D0) vs (1-2a)/(12 D0))
    alpha = 0.25
    print("\n=== Check HL-ind Newtonian viscosity vs PRL 118 Eq. S24 ===")
    for D0 in [1e-2, 1e-3, 1e-4, 1e-5]:
        sol = hl_reset_solve(1e-7, D0, 0.0, alpha)
        eta = sol["sigma"] / 1e-7
        eta_naive = 1.0 / (12.0 * D0)
        eta_exact_asym = (1.0 - 2.0 * alpha) / (12.0 * D0)
        print(f"D0={D0:.0e}: eta={eta:.4e} | eta*12*D0={eta*12*D0:.5f} | 1-2*alpha={1-2*alpha:.5f} | naive=1.00000")
    # 3. Check HL-reset exact Maxwell limit as D0 -> 0 at fixed r
    print("\n=== Check HL-reset Maxwell limit vs HL-ind ===")
    r = 1e-2
    for D0 in [1e-2, 1e-3, 1e-4, 1e-5]:
        s_sr = hl_reset_solve(1e-7, D0, r, alpha)
        s_in = hl_reset_solve(1e-7, D0, 0.0, alpha)
        print(f"D0={D0:.0e} r={r:.0e}: eta_reset={s_sr['sigma']/1e-7:.4e} (1/r={1/r:.2e}) | eta_ind={s_in['sigma']/1e-7:.4e} | ratio={s_sr['sigma']/s_in['sigma']:.4f}")
    # 4. Check Tahaei 2605.12109 Eq. C7 at gd=0, r=k, D0=cD*k
    k = 1e-4
    cD = 1.0 / 12.0
    s_t = hl_reset_solve(0.0, cD * k, k, alpha)
    Dm = alpha * (s_t["Gamma"] / k) + cD
    A_tahaei = (s_t["Gamma"] / k + 1.0) / (np.sqrt(Dm) * np.sinh(1.0 / np.sqrt(Dm)))
    x = 1e-3
    p_x = s_t["eval_p"](1.0 - x)
    print(f"\n=== Check Tahaei 2605.12109 Eq. C7 (gd=0, cD=1/12) ===")
    print(f"Dm={Dm:.6f} P(1-1e-3)/1e-3 = {p_x/x:.6f} vs Eq. C7 A_SRD = {A_tahaei:.6f}")
    # 5. Check MF-Levy
    print("\n=== Check MF-Levy quick run ===")
    ml = mf_levy_solve(1e-4, A_to=1e-3, r_reset=0.0, A_pl=0.25, xi_max=1.0, M=201)
    print(f"MF-Levy: sigma={ml['sigma']:.6f} Gamma={ml['Gamma']:.6e} D_to_equiv={ml['D_to_equiv']:.6e}")
