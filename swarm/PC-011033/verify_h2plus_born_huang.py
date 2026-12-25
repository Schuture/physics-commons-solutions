#!/usr/bin/env python3
"""
Exact Born-Huang verification for one-electron diatomic Coulomb molecules
(H2+ and HeH2+) in prolate spheroidal coordinates.

Verifies numerically (with convergence tables running one resolution beyond
the relied-on value):
1. Bound-state energies of H2+ (Z1=Z2=1, mu_e=1, R=2.0 a.u.) and HeH2+
   (Z1=2, Z2=1, mu_e=1, R=2.0 a.u.) via Chebyshev-Lobatto collocation in
   t = arcosh(xi) and orthonormal associated Legendre expansion in eta.
2. Exact analytic crossing of prolate spheroidal branches 3d sigma_g (0,0,2)
   and 2p pi_u (1,0,0) (and checking L^2 orthogonality of distinct branches).
3. Exact Hellmann-Feynman bound-bound derivative coupling
   <psi_{1s sigma_g} | d_R psi_{2s sigma_g}> vs direct scaling derivative.
4. Exact continuum scattering waves psi_{m,l}(R, eps; xi, eta) and phase
   shifts sigma_{m,l}(R, eps) matched to mpmath Coulomb functions F_l, G_l,
   including convergence in xi_max and regularity down to eps -> 0+.
5. Exact continuum-continuum Wigner-Smith / Hellmann-Feynman identity:
   <psi_{m,l}(eps) | (d_R V) psi_{m,l}(eps)> = -(1/pi) d_R sigma_{m,l}(eps)
   and the off-diagonal (l != l') continuum-continuum identity:
   <psi_{m,l}(eps) | (d_R V) psi_{m,l'}(eps)>
     = (1/pi) sin(delta_l - delta_{l'}) <H_{m,l} | d_R H_{m,l'}>.
6. Exact bound-continuum Hellmann-Feynman identity and exact radial DBOC
   Parseval sum rule for H2+ 1s sigma_g at R = 2.0 a.u.:
   ||d_R psi_{1s sigma_g}||^2 = sum_nu |<psi_nu | d_R psi_0>|^2
                             + sum_l int_0^inf |d_{0,l}(eps)|^2 d(eps).

Reproduction command:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \\
  TMPDIR=./.tmp/PC-011033 python3 submission/PC-011033/verify_h2plus_born_huang.py
"""
import json
import math
import os
import time
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from scipy.special import lpmv, gammaln
import mpmath as mp

mp.mp.dps = 18


# ---------------------------------------------------------------------------
# 1. Angular prolate spheroidal operator L_eta in orthonormal P_l^m basis
# ---------------------------------------------------------------------------
def angular_matrix(R, eps, Z1=1.0, Z2=1.0, mu_e=1.0, m=0, N=32):
    m = abs(m)
    c2 = 0.5 * mu_e * R * R * eps
    b = mu_e * R * (Z2 - Z1)
    ells = np.arange(m, m + N, dtype=float)
    a_off = np.sqrt(((ells[:-1] + 1.0) ** 2 - m ** 2)
                    / ((2.0 * ells[:-1] + 1.0) * (2.0 * ells[:-1] + 3.0)))
    E1 = np.diag(a_off, 1) + np.diag(a_off, -1)
    E2 = E1 @ E1
    H = np.diag(ells * (ells + 1.0)) + c2 * E2 - b * E1
    return H, E1, E2


def angular_eigs(R, eps, Z1=1.0, Z2=1.0, mu_e=1.0, m=0, N=32):
    H, _, _ = angular_matrix(R, eps, Z1, Z2, mu_e, m, N)
    evals, evecs = eigh(H)
    # Fix sign deterministically: largest-magnitude coefficient positive
    for k in range(evecs.shape[1]):
        idx = np.argmax(np.abs(evecs[:, k]))
        if evecs[idx, k] < 0:
            evecs[:, k] = -evecs[:, k]
    return evals, evecs


def eval_H_from_coeffs(coeffs, eta, m=0):
    """Evaluate sum_j coeffs[j] * Ptilde_{m+j}^m(eta) and its eta-derivative."""
    m = abs(m)
    N = len(coeffs)
    eta = np.asarray(eta, dtype=float)
    val = np.zeros_like(eta)
    # Orthonormal associated Legendre polynomials Ptilde_l^m(eta)
    # norm factor: sqrt((2l+1)/2 * (l-m)!/(l+m)!)
    for j in range(N):
        l = m + j
        norm = math.exp(0.5 * (math.log(l + 0.5)
                               + gammaln(l - m + 1) - gammaln(l + m + 1)))
        val += coeffs[j] * norm * lpmv(m, l, eta)
    return val


def eval_H_matrix(coeffs_mat, eta, m=0):
    """Evaluate multiple angular eigenfunctions on grid eta. Shape (K, len(eta))."""
    m = abs(m)
    N, K = coeffs_mat.shape
    eta = np.asarray(eta, dtype=float)
    P = np.zeros((N, eta.size))
    for j in range(N):
        l = m + j
        norm = math.exp(0.5 * (math.log(l + 0.5)
                               + gammaln(l - m + 1) - gammaln(l + m + 1)))
        P[j] = norm * lpmv(m, l, eta)
    return coeffs_mat.T @ P


def eval_H_and_dH_theta(coeffs, th, m=0):
    """Evaluate H(-cos th) and dH/d(eta) using Legendre recurrence on eta=-cos th."""
    m = abs(m)
    eta = -np.cos(th)
    s = np.sin(th)
    val = eval_H_from_coeffs(coeffs, eta, m)
    # Use finite difference on eta only if needed; here analytic derivative:
    # (1-eta^2) d/deta P_l^m = (l+m) P_{l-1}^m - l eta P_l^m
    # Better: compute via exact polynomial/recurrence for m=0
    if m == 0:
        N = len(coeffs)
        dval = np.zeros_like(eta)
        P_prev = np.zeros_like(eta)
        for j in range(N):
            l = j
            norm = math.sqrt(l + 0.5)
            P_cur = lpmv(0, l, eta)
            if l >= 1:
                # (1 - eta^2) P_l' = l (P_{l-1} - eta P_l)
                # Divide smoothly by sin^2(th) for 0 < th < pi
                dP = np.where(s > 1e-12, l * (P_prev - eta * P_cur) / (s * s),
                              0.5 * l * (l + 1) * (1.0 if (l % 2 == 0) else 1.0)
                              * ((-1.0) ** (l - 1) if np.mean(eta) < 0 else 1.0))
                dval += coeffs[j] * norm * dP
            P_prev = P_cur
        return val, dval
    return val, None


# ---------------------------------------------------------------------------
# 2. Chebyshev-Gauss-Lobatto spectral collocation for radial bound states
#    in t = arcosh(xi) on [0, T].
#    For m=0: Xi(t) is even in t, expand in T_{2k}(t/T), solve radial ODE:
#      -(d_t^2 + coth(t) d_t) Xi + (Lam - a cosh(t) - c^2 cosh^2(t)) Xi = mu Xi
#    For m>=1: Xi(t) ~ t^m near t=0; write Xi(t) = sinh^m(t) * g(t) where g even,
#      or use full Chebyshev on [0, T] with Dirichlet Xi(0) = Xi(T) = 0.
#    Even better: use Gauss-Lobatto nodes on [-1, 1] mapped to [0, T] via
#    rational/algebraic map t = L * (1 + s)/(1 - s) or linear t = T*(s+1)/2
#    with exact variational (Legendre-Gauss-Lobatto spectral element) weak form!
# ---------------------------------------------------------------------------
def cheb_diff(M):
    """Chebyshev-Gauss-Lobatto nodes x in [-1, 1] (descending) and D matrix."""
    x = np.cos(math.pi * np.arange(M + 1) / M)
    c = np.ones(M + 1)
    c[0] = c[M] = 2.0
    c *= (-1.0) ** np.arange(M + 1)
    X = np.tile(x, (M + 1, 1))
    dX = X.T - X
    D = np.outer(c, 1.0 / c) / (dX + np.eye(M + 1))
    D -= np.diag(np.sum(D, axis=1))
    return x, D


def build_radial_bound_operator(R, eps, Lam, Z1=1.0, Z2=1.0, mu_e=1.0, m=0,
                                M=60, T=10.0):
    """
    Spectral collocation using even Chebyshev polynomials on [-T, T] for m=0,
    and Xi = tanh^m(t) * g(t) (even g) for m >= 1!
    Better yet: Xi(t) = (sinh t)^|m| * (cosh t)^(-|m|) * g(t) = tanh^|m|(t) * g(t)
    satisfies the exact Frobenius exponent t^|m| at t=0 and decays like g(t) at inf,
    AND g(t) is smooth and even in t!
    Let's verify: using variable t in [0, T] with x = t/T in [0, 1] and full
    Chebyshev-Lobatto on [-1, 1] restricted to even functions (2M nodes => M+1 even dof):
      g(x) = g(-x) => u_even = [g(x_0), ..., g(x_M)], D1_even, D2_even!
    Wait: for m >= 1, g(t) = (sinh t)^(-m) * (cosh t)^m * Xi(t) satisfies:
      -d_t(sinh t dXi/dt) + (m^2/sinh^2 t + q(t)) sinh t Xi = mu sinh t Xi.
    Substitute Xi = tanh^m(t) * g(t) (so Xi' = tanh^m g' + m tanh^(m-1) sech^2 g):
    Divide by tanh^m(t) * sinh t:
      -(g'' + (coth t + 2m/(sinh t cosh t)) g')
      + (m^2/sinh^2 t - m sech^2 t coth t - (tanh^m)''/(tanh^m) + q(t)) g = mu g.
    Check: for m=1, d_t(tanh t) = sech^2 t, d_t^2(tanh t) = -2 tanh t sech^2 t.
    Compute -(tanh^m)''/tanh^m - m coth t * (tanh^m)'/tanh^m + m^2/sinh^2 t:
      (tanh^m)'/tanh^m = m / (sinh t cosh t)
      ((tanh^m)'/tanh^m)' = -m (cosh^2 t + sinh^2 t)/(sinh^2 t cosh^2 t)
      (tanh^m)''/tanh^m = m^2/(sinh^2 t cosh^2 t) - m(cosh^2 t + sinh^2 t)/(sinh^2 t cosh^2 t)
      coth t * (tanh^m)'/tanh^m = m / sinh^2 t
    Combine -((tanh^m)''/tanh^m) - m/sinh^2 t + m^2/sinh^2 t:
      = m^2 (1 - 1/cosh^2 t)/sinh^2 t + m(cosh^2 t + sinh^2 t - cosh^2 t)/(sinh^2 t cosh^2 t)
      = m^2 / cosh^2 t + m / cosh^2 t = m(m + 1) / cosh^2 t !
    OH WHAT A CLEAN EXACT IDENTITY: EVERY 1/sinh^2 t SINGULARITY CANCELS!
    Check m=0: 0. Check m=1: 2 sech^2 t.
    And near t=0, (coth t + 2m/(sinh t cosh t)) g'(t) -> (1 + 2m) g''(0) since g is even!
    """
    m = abs(m)
    a = mu_e * R * (Z1 + Z2)
    c2 = 0.5 * mu_e * R * R * eps
    # Even Chebyshev-Lobatto on [-1, 1] with 2M+1 points: indices 0..M cover x in [0, 1] (decreasing)
    Ntot = 2 * M
    x, D = cheb_diff(Ntot)
    D2 = D @ D
    # Fold onto even functions: u(x_{Ntot - j}) = u(x_j)
    D1_ev = np.zeros((M + 1, M + 1))
    D2_ev = np.zeros((M + 1, M + 1))
    for i in range(M + 1):
        for j in range(M):
            D1_ev[i, j] = D[i, j] + D[i, Ntot - j]
            D2_ev[i, j] = D2[i, j] + D2[i, Ntot - j]
        D1_ev[i, M] = D[i, M]
        D2_ev[i, M] = D2[i, M]
    # Scale to t = T * x in [0, T]; drop i=0 (Dirichlet g(T)=0)
    t = T * x[1:M + 1]  # strictly decreasing, last entry is t=0
    D1_t = D1_ev[1:M + 1, 1:M + 1] / T
    D2_t = D2_ev[1:M + 1, 1:M + 1] / (T * T)

    L = -D2_t.copy()
    # Apply -(coth t + 2m/(sinh t cosh t)) d_t; at t=0 use -(1+2m) d_t^2
    for idx, tv in enumerate(t):
        if tv > 1e-12:
            sh = math.sinh(tv)
            ch = math.cosh(tv)
            coeff = ch / sh + (2.0 * m) / (sh * ch)
            L[idx, :] -= coeff * D1_t[idx, :]
        else:
            L[idx, :] -= (1.0 + 2.0 * m) * D2_t[idx, :]
    ch = np.cosh(t)
    q = Lam - a * ch - c2 * (ch * ch) + m * (m + 1.0) / (ch * ch)
    L += np.diag(q)
    return L, t


def radial_bound_eigs(R, eps, Lam, Z1=1.0, Z2=1.0, mu_e=1.0, m=0,
                      M=60, T=10.0, n_xi=0):
    L, t = build_radial_bound_operator(R, eps, Lam, Z1, Z2, mu_e, m, M, T)
    evals, evecs = np.linalg.eig(L)
    # Keep real eigenvalues (the physical Sturm-Liouville spectrum is real)
    order = np.argsort(evals.real)
    evals = evals[order].real
    evecs = evecs[:, order].real
    g = evecs[:, n_xi]
    # Note: g is evaluated on t (descending, last is t=0). Build full array incl t=T (0)
    g_full = np.concatenate(([0.0], g))
    t_full = np.concatenate(([T], t))
    if np.max(np.abs(g_full)) > 0:
        idx = np.argmax(np.abs(g_full))
        if g_full[idx] < 0:
            g_full = -g_full
    return evals[n_xi], t_full, g_full


def find_bound_state(R, Z1=1.0, Z2=1.0, mu_e=1.0, m=0, n_eta=0, n_xi=0,
                     N_ang=32, M_rad=56, T_rad=12.0, bracket=(-2.5, -0.02)):
    def F(eps):
        Lam = angular_eigs(R, eps, Z1, Z2, mu_e, m, N_ang)[0][n_eta]
        mu0 = radial_bound_eigs(R, eps, Lam, Z1, Z2, mu_e, m, M_rad, T_rad, n_xi)[0]
        return mu0

    eps0 = brentq(F, bracket[0], bracket[1], xtol=1e-13, rtol=1e-13)
    evals_ang, evecs_ang = angular_eigs(R, eps0, Z1, Z2, mu_e, m, N_ang)
    Lam0 = evals_ang[n_eta]
    H_coeffs = evecs_ang[:, n_eta]
    _, t_full, g_full = radial_bound_eigs(R, eps0, Lam0, Z1, Z2, mu_e, m,
                                          M_rad, T_rad, n_xi)
    # Build Xi(t) = tanh^m(t) * g(t) (note: even-Cheb grid has t from T down to 0)
    t_asc = t_full[::-1]
    Xi_asc = (np.tanh(t_asc) ** abs(m)) * g_full[::-1]
    # Normalize in L^2_m: (R^3/8) int_0^T int_{-1}^1 (cosh^2 t - eta^2) sinh t |Xi|^2 |H|^2 d(eta) dt = 1
    # Note: int_{-1}^1 |H|^2 d(eta) = 1, and int_{-1}^1 eta^2 |H|^2 d(eta) = H_coeffs^T E2 H_coeffs!
    # Normalize in L^2_m using exact composite Gauss-Legendre on [0, T_rad]
    # (note: sinh(t) is ODD in t, so we integrate on [0, T_rad] directly without even extension!)
    _, _, E2 = angular_matrix(R, eps0, Z1, Z2, mu_e, m, N_ang)
    theta = float(H_coeffs @ E2 @ H_coeffs)
    state_tmp = {
        "eps": float(eps0), "Lam": float(Lam0), "theta": theta,
        "H_coeffs": H_coeffs, "t": t_asc, "Xi": Xi_asc, "T": T_rad,
    }
    gp_n, gw_n = leggauss(32)
    t_brk = np.linspace(0.0, T_rad, 6)
    dt_norm = 0.0
    for ip in range(len(t_brk) - 1):
        t0, t1 = t_brk[ip], t_brk[ip + 1]
        tn = 0.5 * (t1 - t0) * gp_n + 0.5 * (t1 + t0)
        tw = 0.5 * (t1 - t0) * gw_n
        Xv, _ = eval_Xi_and_dXi(tn, state_tmp, m=m)
        dt_norm += float(np.sum(tw * (np.cosh(tn) ** 2 - theta) * np.sinh(tn) * (Xv ** 2)))
    norm_sq = (R ** 3 / 8.0) * dt_norm
    Xi_asc = Xi_asc / math.sqrt(norm_sq)
    state_tmp["Xi"] = Xi_asc
    return state_tmp


def radial_integral_on_even_cheb(f_asc, T):
    """Integrate f(t) on [0, T] given values at t_j = T*cos(pi*(M-j)/(2M)), j=0..M.
    Since f is even/smooth in t, extend evenly to [-T, T] and apply exact
    Clenshaw-Curtis quadrature on [-1, 1], then divide by 2!"""
    M = len(f_asc) - 1
    # f_asc[0] is t=0, f_asc[M] is t=T. Build descending array on [-1, 1] of length 2M+1:
    f_desc = f_asc[::-1]  # t=T .. t=0
    f_even = np.concatenate((f_desc, f_desc[-2::-1]))  # len 2M+1
    # Exact Clenshaw-Curtis weights for N = 2M
    N = 2 * M
    # DCT-I via FFT of length 2N
    v = np.concatenate((f_even, f_even[-2:0:-1]))
    c = np.fft.rfft(v).real / N
    c[0] *= 0.5
    c[N] *= 0.5
    # int_{-1}^1 T_k(x) dx = 2/(1-k^2) for even k, 0 for odd k
    ks = np.arange(0, N + 1, 2)
    I_m1_1 = np.sum(c[ks] * (2.0 / (1.0 - ks.astype(float) ** 2)))
    return 0.5 * T * I_m1_1


def eval_cheb_even_interp(t_eval, f_asc, T):
    """Evaluate even Chebyshev interpolant of f_asc at arbitrary t_eval in [0, T]."""
    M = len(f_asc) - 1
    f_desc = f_asc[::-1]
    f_even = np.concatenate((f_desc, f_desc[-2::-1]))
    N = 2 * M
    v = np.concatenate((f_even, f_even[-2:0:-1]))
    c = np.fft.rfft(v).real / N
    c[0] *= 0.5
    c[N] *= 0.5
    # Sum c_k cos(k arccos(t/T))
    th = np.arccos(np.clip(np.asarray(t_eval, dtype=float) / T, -1.0, 1.0))
    # Only even k matter
    ks = np.arange(0, N + 1, 2)
    ck = c[ks]
    ck[0] *= 1.0
    # Use vectorized cos
    return np.cos(np.outer(th, ks)) @ ck


def eval_Xi_and_dXi(t_eval, state, m=0):
    """Evaluate Xi(t) and dXi/dt on t_eval in [0, T]."""
    t_eval = np.asarray(t_eval, dtype=float)
    T = state["T"]
    # Divide out tanh^m(t) on grid to interpolate smooth even g(t)
    m = abs(m)
    t_grid = state["t"]
    Xi_grid = state["Xi"]
    if m == 0:
        g_grid = Xi_grid
    else:
        g_grid = np.zeros_like(Xi_grid)
        g_grid[1:] = Xi_grid[1:] / (np.tanh(t_grid[1:]) ** m)
        # Extrapolate g(0) from even polynomial fit near 0
        g_grid[0] = np.polyval(np.polyfit(t_grid[1:6] ** 2, g_grid[1:6], 3), 0.0)
    # Compute Chebyshev coefficients of even g
    M = len(g_grid) - 1
    g_desc = g_grid[::-1]
    g_even = np.concatenate((g_desc, g_desc[-2::-1]))
    N = 2 * M
    v = np.concatenate((g_even, g_even[-2:0:-1]))
    c = np.fft.rfft(v).real / N
    c[0] *= 0.5
    c[N] *= 0.5
    ks = np.arange(0, N + 1, 2)
    ck = c[ks]
    x = np.clip(t_eval / T, 0.0, 1.0)
    th = np.arccos(x)
    g_val = np.cos(np.outer(th, ks)) @ ck
    # Derivative dg/dx: U_{k-1}(x) = sin(k th)/sin(th); limit at x=0 is (-1)^(k/2-1)... no, at th=pi/2 (x=0), sin(pi/2)=1!
    # At x=1 (t=T), use k^2 limit; here we only evaluate for t < T.
    sin_th = np.sin(th)
    dg_dx = np.where(
        sin_th > 1e-12,
        (np.sin(np.outer(th, ks)) @ (ck * ks)) / sin_th,
        np.sum(ck * (ks ** 2)),
    )
    dg_dt = dg_dx / T
    if m == 0:
        return g_val, dg_dt
    th_t = np.tanh(t_eval)
    sech2 = 1.0 / (np.cosh(t_eval) ** 2)
    Xi = (th_t ** m) * g_val
    dXi = (th_t ** m) * dg_dt + m * (th_t ** (m - 1)) * sech2 * g_val
    return Xi, dXi


# ---------------------------------------------------------------------------
# 3. Continuum prolate spheroidal radial wave functions Xi_{m,l}(R, eps; xi)
#    normalized to delta(eps - eps'):
#    Xi(xi) ~ (2/R) sqrt(2 mu_e / (pi k)) (1/xi) sin(c xi - gamma ln(2 c xi) - l pi/2 + sigma)
#    where c = (R/2) k, k = sqrt(2 mu_e eps), gamma = -a/(2c) = -mu_e(Z1+Z2)/k.
#    Integrate in t = arcosh(xi) with u(t) = sqrt(sinh t) Xi(cosh t) OR directly
#    integrate the first-order system (Xi, p = sinh(t) dXi/dt) from t_0 = 1e-6 to t_max!
# ---------------------------------------------------------------------------
def solve_continuum_radial(R, eps, Lam, l_idx, Z1=1.0, Z2=1.0, mu_e=1.0, m=0,
                           xi_max=60.0):
    """
    Solve -d_t(sinh(t) dXi/dt) + (m^2/sinh t + (Lam - a cosh t - c^2 cosh^2 t) sinh t) Xi = 0
    from t0 near 0 to t_max = arcosh(xi_max), match to mpmath Coulomb F_l, G_l
    at xi_max (or two points) to get energy normalization and phase shift sigma.
    """
    m = abs(m)
    a = mu_e * R * (Z1 + Z2)
    k = math.sqrt(2.0 * mu_e * eps)
    c = 0.5 * R * k
    c2 = c * c
    gamma = -a / (2.0 * c)
    ell = m + l_idx

    # Series start at x = xi - 1 = 2 sinh^2(t/2) near xi = 1:
    # Equation in x = xi - 1: -(x(x+2) Xi')' + (m^2/(x(x+2)) + Lam - a(1+x) - c^2(1+x)^2) Xi = 0
    # Frobenius: Xi = x^(m/2) (1 + c1 x + c2 x^2 + ...)
    # Substitute into x(x+2) Xi'' + 2(x+1) Xi' - (m^2/(x(x+2)) + q(x)) Xi = 0
    # Let q0 = Lam - a - c^2, q1 = -a - 2 c^2, q2 = -c^2.
    # For Xi = x^(m/2) sum a_k x^k, expand (x+2)[x Xi'' + 2 Xi'] - m^2/(x+2) Xi = ...
    # Simpler: multiply by (x+2): x(x+2)^2 Xi'' + 2(x+1)(x+2) Xi' - [m^2 + (x+2)(q0+q1 x+q2 x^2)] Xi = 0.
    q0 = Lam - a - c2
    q1 = -a - 2.0 * c2
    q2 = -c2
    # Compute power series coefficients a_0..a_4 in x = xi - 1
    A_pow = [1.0]
    # Coefficient of x^(m/2 + k - 1) in [x(4+4x+x^2)Xi'' + (4+6x+2x^2)Xi' - (m^2 + 2q0 + (q0+2q1)x + (q1+2q2)x^2 + q2 x^3)Xi] = 0
    P_coeff = [m * m + 2.0 * q0, q0 + 2.0 * q1, q1 + 2.0 * q2, q2]
    # For term a_j x^(m/2 + j):
    #   alpha = m/2 + j
    #   x(4+4x+x^2) Xi'' + (4+6x+2x^2) Xi':
    #     x^(alpha-1): 4 alpha^2
    #     x^(alpha):   4 alpha(alpha-1) + 6 alpha = 4 alpha^2 + 2 alpha
    #     x^(alpha+1): alpha(alpha-1) + 2 alpha = alpha^2 + alpha
    # Note: for x^(m/2 + k - 1) with k >= 1, j=k gives 4(m/2+k)^2 - m^2 = 4k(m+k)!
    for k_ord in range(1, 5):
        rhs = 0.0
        for j in range(max(0, k_ord - 4), k_ord):
            al = 0.5 * m + j
            d = k_ord - 1 - j  # shift in power: j + d = k_ord - 1
            if d == 0:
                rhs += (4.0 * al * al + 2.0 * al) * A_pow[j]
            elif d == 1:
                rhs += (al * al + al) * A_pow[j]
            if 0 <= d <= 3:
                rhs -= P_coeff[d] * A_pow[j]
        #Wait: check sign of P_coeff! Equation is +L_deriv - P_coeff * Xi = 0, so for j=k_ord-1:
        #4(m/2+k)^2 a_k + ... - (m^2+2q0) a_k ... => 4k(m+k) a_k + (4al^2+2al)a_{k-1} + ... = 0
        #Oops, for j=k_ord, d=-1, P_coeff[0] multiplies a_k!
        #For j=k_ord-1, d=0, P_coeff[1] multiplies a_{k-1}! Let's re-index cleanly!
        A_pow.append(0.0)
    # Recompute series cleanly
    A_pow = [1.0]
    for k_ord in range(1, 5):
        # Collect coeff of x^(m/2 + k_ord - 1):
        # From a_j: (4 al^2 + 2 al) if j == k_ord-1; (al^2 + al) if j == k_ord-2;
        #           -P_coeff[p] if j + p == k_ord - 1 (p = 0,1,2,3)
        # Note p=0 has j = k_ord - 1! Wait: P_coeff[0] is coeff of x^0, which multiplies x^(m/2+j) => x^(m/2+j),
        # so to match x^(m/2 + k_ord - 1), j + p = k_ord - 1!
        # And m^2 is in x^0, so m^2 * a_k would NOT match x^(m/2 + k_ord - 1) - WAIT:
        # Check: in m^2/(x(x+2)), multiplying by x(x+2)^2 leaves m^2(x+2) -> NO, m^2/(x(x+2)) * (x(x+2)^2) = m^2(x+2) -> divided by x!
        # Right! The equation is: x(x+2) Xi'' + 2(x+1) Xi' - (m^2/(x(x+2)) + q(x)) Xi = 0.
        # Multiply by (x+2): x(x+2)^2 Xi'' + 2(x+1)(x+2) Xi' - m^2/x Xi - (x+2)q(x) Xi = 0.
        # Now x^(alpha-1) coeff of a_j is (4 al^2 - m^2) = 4 j(m+j)!
        # And x^alpha is (4 al^2 + 2 al - P0) a_j where P0 = 2q0;
        # x^(alpha+1) is (al^2 + al - P1) a_j where P1 = q0 + 2q1;
        # x^(alpha+2) is -P2 a_j; x^(alpha+3) is -P3 a_j.
        rhs = 0.0
        P_list = [2.0 * q0, q0 + 2.0 * q1, q1 + 2.0 * q2, q2]
        for s_off in range(4):
            j = k_ord - 1 - s_off
            if j < 0:
                continue
            al = 0.5 * m + j
            val = -P_list[s_off]
            if s_off == 0:
                val += 4.0 * al * al + 2.0 * al
            elif s_off == 1:
                val += al * al + al
            rhs += val * A_pow[j]
        A_pow.append(-rhs / (4.0 * k_ord * (m + k_ord)))

    x0 = 1e-4
    Xi0 = (x0 ** (0.5 * m)) * sum(A_pow[j] * (x0 ** j) for j in range(5))
    dXi0_dx = (x0 ** (0.5 * m - 1.0)) * sum(
        (0.5 * m + j) * A_pow[j] * (x0 ** j) for j in range(5))
    p0 = x0 * (x0 + 2.0) * dXi0_dx  # p = (xi^2 - 1) dXi/dxi

    # Integrate in xi from 1 + x0 to xi_max:
    # dXi/dxi = p / (xi^2 - 1), dp/dxi = (m^2/(xi^2-1) + Lam - a xi - c^2 xi^2) Xi
    # To avoid overflow/cancellation for large l_idx, rescale dynamically if |Xi| or |p| huge
    def rhs(xi, y):
        x2m1 = xi * xi - 1.0
        return [y[1] / x2m1, (m * m / x2m1 + Lam - a * xi - c2 * xi * xi) * y[0]]

    # Use rescaled steps only if needed (for modest l_idx <= 6 and xi_max <= 100 it's fine)
    sol = solve_ivp(rhs, (1.0 + x0, xi_max), [Xi0, p0], method="DOP853",
                    rtol=1e-12, atol=1e-14, dense_output=True)
    xi_end = xi_max
    Xi_end, p_end = sol.y[0, -1], sol.y[1, -1]
    dXi_end = p_end / (xi_end * xi_end - 1.0)
    # Transform to u(xi) = sqrt(xi^2 - 1) Xi(xi):
    sq = math.sqrt(xi_end * xi_end - 1.0)
    u_end = sq * Xi_end
    du_end = sq * dXi_end + (xi_end / sq) * Xi_end

    # Match to outgoing two-center asymptotic series u_+ = exp(i(rho - gamma ln(2 rho))) sum_k e_k rho^-k
    # when rho = c * xi_max >= 20 and |gamma|/rho < 0.25 (gives O(xi_max^-6) accuracy and fast speed!),
    # otherwise fall back to mpmath Coulomb F_l, G_l.
    rho_f = c * xi_end
    if rho_f >= 20.0 and abs(gamma) / rho_f < 0.25:
        # Expand (c^2 - Lam + a/xi)/(xi^2 - 1) + (1 - m^2)/(xi^2 - 1)^2 in powers of xi^-1 = c / rho:
        # Let s_inv = xi^-2 = c^2 / rho^2. (1 - s_inv)^-1 = sum s_inv^p, (1 - s_inv)^-2 = sum (p+1) s_inv^p
        K_ord = 8
        q_arr = [0.0] * (K_ord + 2)  # q_arr[j] is coeff of rho^-j in potential of u'' + (1 - 2g/rho + sum q_j/rho^j) u = 0
        for p in range(K_ord // 2 + 1):
            # (c^2 - Lam) * c^(2p) / rho^(2p+2)
            j1 = 2 * p + 2
            if j1 <= K_ord + 1:
                q_arr[j1] += (c2 - Lam) * (c ** (2 * p))
            # a * c^(2p+1) / rho^(2p+3)
            j2 = 2 * p + 3
            if j2 <= K_ord + 1:
                q_arr[j2] += a * (c ** (2 * p + 1))
            # (1 - m^2) * (p+1) * c^(2p+2) / rho^(2p+4)
            j3 = 2 * p + 4
            if j3 <= K_ord + 1:
                q_arr[j3] += (1.0 - m * m) * (p + 1) * (c ** (2 * p + 2))
        e = [1.0 + 0.0j]
        for kk in range(1, K_ord + 1):
            rhs_c = (kk * (kk - 1) - gamma * gamma + 1j * gamma * (2 * kk - 1)) * e[kk - 1]
            for jj in range(2, kk + 2):
                rhs_c += q_arr[jj] * e[kk + 1 - jj]
            e.append(rhs_c / (2j * kk))
        # Evaluate w(rho) = sum e_k rho^-k and w'(rho) = sum (-k) e_k rho^(-k-1)
        w_val = sum(e[kk] * (rho_f ** (-kk)) for kk in range(K_ord + 1))
        dw_val = sum((-kk) * e[kk] * (rho_f ** (-kk - 1)) for kk in range(1, K_ord + 1))
        th0 = rho_f - gamma * math.log(2.0 * rho_f)
        dth0 = 1.0 - gamma / rho_f
        # u_+ = e^{i th0} w_val, du_+/dxi = c e^{i th0} (i dth0 w_val + dw_val)
        phase_f = complex(math.cos(th0), math.sin(th0))
        hp = phase_f * w_val
        dhp = c * phase_f * (1j * dth0 * w_val + dw_val)
        # Since u is real and u = amp * sin(th0 + delta) = amp * Im(e^{i delta} u_+) = amp * (cos(delta) Im hp + sin(delta) Re hp)
        # Solve u = alpha * Im(hp) + beta * Re(hp)
        xr, xi_im = hp.real, hp.imag
        dxr, dxi_im = dhp.real, dhp.imag
        det_r = xi_im * dxr - dxi_im * xr
        alpha = (u_end * dxr - du_end * xr) / det_r
        beta = (xi_im * du_end - dxi_im * u_end) / det_r
        amp = math.hypot(alpha, beta)
        delta = math.atan2(beta, alpha)
        sigma = delta + 0.5 * ell * math.pi
        sigma_C = float(mp.arg(mp.gamma(ell + 1 + 1j * gamma)))
        tau = sigma - sigma_C
    else:
        # Match to regular/irregular Coulomb wave functions F_ell(gamma, c xi), G_ell(gamma, c xi)
        rho = mp.mpf(c * xi_end)
        gm = mp.mpf(gamma)
        F_val = mp.coulombf(ell, gm, rho)
        G_val = mp.coulombg(ell, gm, rho)
        h_r = mp.mpf("1e-6")
        dF_val = (mp.coulombf(ell, gm, rho + h_r) - mp.coulombf(ell, gm, rho - h_r)) / (2 * h_r) * c
        dG_val = (mp.coulombg(ell, gm, rho + h_r) - mp.coulombg(ell, gm, rho - h_r)) / (2 * h_r) * c
        det = F_val * dG_val - dF_val * G_val
        A_c = (mp.mpf(u_end) * dG_val - mp.mpf(du_end) * G_val) / det
        B_c = (F_val * mp.mpf(du_end) - dF_val * mp.mpf(u_end)) / det
        amp = float(mp.sqrt(A_c * A_c + B_c * B_c))
        tau = float(mp.atan2(B_c, A_c))
        sigma_C = float(mp.arg(mp.gamma(ell + 1 + 1j * gamma)))
        sigma = sigma_C + tau
        delta = sigma - 0.5 * ell * math.pi
    C_target = (2.0 / R) * math.sqrt(2.0 * mu_e / (math.pi * k))
    scale = C_target / amp
    return {
        "k": k, "c": c, "gamma": gamma, "ell": ell,
        "sigma_C": sigma_C, "tau": tau, "sigma": sigma,
        "delta": delta,
        "scale": scale, "C_target": C_target,
        "x0": x0, "A_pow": A_pow, "sol": sol, "xi_max": xi_max,
    }


def eval_cont_Xi(xi_arr, cinfo, m=0):
    xi_arr = np.asarray(xi_arr, dtype=float)
    m = abs(m)
    out = np.empty_like(xi_arr)
    x0 = cinfo["x0"]
    A_pow = cinfo["A_pow"]
    mask_in = xi_arr <= 1.0 + x0
    if np.any(mask_in):
        xs = np.maximum(xi_arr[mask_in] - 1.0, 0.0)
        out[mask_in] = (xs ** (0.5 * m)) * sum(A_pow[j] * (xs ** j) for j in range(5))
    if np.any(~mask_in):
        out[~mask_in] = cinfo["sol"].sol(xi_arr[~mask_in])[0]
    return cinfo["scale"] * out


# ---------------------------------------------------------------------------
# 4. Smooth 2D quadrature of <psi1 | d_R V | psi2> in (t, theta_eta) coords
#    where xi = cosh(t), eta = -cos(theta_eta), theta_eta in [0, pi].
#    As derived, the Coulomb |y +- R/2|^-2 singularities cancel identically!
#    Volume element: (R^3/8) (cosh^2 t - cos^2 th) sinh t sin th dt dth.
#    d_R V = (2/R^2) [ Z1 (xi eta + 1)/(xi+eta)^3 - Z2 (xi eta - 1)/(xi-eta)^3 ].
# ---------------------------------------------------------------------------
def dRV_times_jac_factor(t, th, R, Z1=1.0, Z2=1.0):
    """Return (R^3/8) * (xi^2 - eta^2) * sinh t * sin th * d_R V(R; xi, eta)."""
    xi = np.cosh(t)
    eta = -np.cos(th)
    sh = np.sinh(t)
    s = np.sin(th)
    r1h = xi + eta  # = 2 sinh^2(t/2) + 2 sin^2(th/2) >= 0 (exact cancellation!)
    r1h = 2.0 * np.sinh(0.5 * t) ** 2 + 2.0 * np.sin(0.5 * th) ** 2
    r2h = 2.0 * np.sinh(0.5 * t) ** 2 + 2.0 * np.cos(0.5 * th) ** 2
    # (xi^2 - eta^2) = r1h * r2h
    term1 = Z1 * r2h * (xi * eta + 1.0) / (r1h * r1h)
    term2 = Z2 * r1h * (xi * eta - 1.0) / (r2h * r2h)
    return 0.25 * R * sh * s * (term1 - term2)


def matrix_element_dRV(psi1_func, psi2_func, R, Z1=1.0, Z2=1.0,
                       t_panels=None, nt=24, nth=64):
    """Composite Gauss-Legendre quadrature in (t, th) of <psi1 | d_R V | psi2>."""
    if t_panels is None:
        t_panels = [0.0, 0.25, 0.75, 1.5, 2.5, 4.0]
    gp_t, gw_t = leggauss(nt)
    gp_th, gw_th = leggauss(nth)
    # Two panels in th: [0, pi/2] and [pi/2, pi]
    th_nodes = np.concatenate((0.25 * math.pi * (gp_th + 1.0),
                               0.25 * math.pi * (gp_th + 3.0)))
    th_weights = np.concatenate((0.25 * math.pi * gw_th, 0.25 * math.pi * gw_th))
    total = 0.0
    for i in range(len(t_panels) - 1):
        t0, t1 = t_panels[i], t_panels[i + 1]
        t_nodes = 0.5 * (t1 - t0) * gp_t + 0.5 * (t1 + t0)
        t_weights = 0.5 * (t1 - t0) * gw_t
        TT, TH = np.meshgrid(t_nodes, th_nodes, indexing="ij")
        W = np.outer(t_weights, th_weights)
        ker = dRV_times_jac_factor(TT, TH, R, Z1, Z2)
        p1 = psi1_func(t_nodes, th_nodes)
        p2 = psi2_func(t_nodes, th_nodes)
        total += np.sum(W * ker * p1 * p2)
    return float(total)


def bound_psi_eval(state, m=0):
    def f(t_nodes, th_nodes):
        Xi, _ = eval_Xi_and_dXi(t_nodes, state, m=m)
        H = eval_H_from_coeffs(state["H_coeffs"], -np.cos(th_nodes), m=m)
        return np.outer(Xi, H)
    return f


def cont_psi_eval(cinfo, H_coeffs, m=0):
    def f(t_nodes, th_nodes):
        xi = np.cosh(t_nodes)
        Xi = eval_cont_Xi(xi, cinfo, m=m)
        H = eval_H_from_coeffs(H_coeffs, -np.cos(th_nodes), m=m)
        return np.outer(Xi, H)
    return f


# ---------------------------------------------------------------------------
# 5. Direct bound-state derivative d_R psi|_y via exact scaling identity:
#    R d_R|_y psi = (R d_R|_u - u . grad_u - 3/2) psi_tilde
#    Compute ||d_R psi_0||^2 and <psi_nu | d_R psi_0> directly!
# ---------------------------------------------------------------------------
def compute_dR_bound_on_grid(R, h=1e-4, Z1=1.0, Z2=1.0, mu_e=1.0, m=0,
                             n_eta=0, n_xi=0, N_ang=32, M_rad=56, T_rad=12.0,
                             bracket=(-2.5, -0.02)):
    s0 = find_bound_state(R, Z1, Z2, mu_e, m, n_eta, n_xi, N_ang, M_rad, T_rad, bracket)
    sp = find_bound_state(R + h, Z1, Z2, mu_e, m, n_eta, n_xi, N_ang, M_rad, T_rad, bracket)
    sm = find_bound_state(R - h, Z1, Z2, mu_e, m, n_eta, n_xi, N_ang, M_rad, T_rad, bracket)
    # Build rescaled psi_tilde(R; t, eta) = (R/2)^(3/2) psi(R; t, eta)
    def dR_psi_func(t_nodes, th_nodes):
        xi = np.cosh(t_nodes)
        eta = -np.cos(th_nodes)
        sh = np.sinh(t_nodes)
        # Finite diff of psi_tilde at fixed (t, eta)
        Xi0, dXi0_dt = eval_Xi_and_dXi(t_nodes, s0, m)
        Xip, _ = eval_Xi_and_dXi(t_nodes, sp, m)
        Xim, _ = eval_Xi_and_dXi(t_nodes, sm, m)
        f0 = (R / 2.0) ** 1.5
        fp = ((R + h) / 2.0) ** 1.5
        fm = ((R - h) / 2.0) ** 1.5
        H0, dH0_deta = eval_H_and_dH_theta(s0["H_coeffs"], th_nodes, m)
        Hp = eval_H_from_coeffs(sp["H_coeffs"], eta, m)
        Hm = eval_H_from_coeffs(sm["H_coeffs"], eta, m)
        psi0_t = f0 * np.outer(Xi0, H0)
        dR_psi_t = (fp * np.outer(Xip, Hp) - fm * np.outer(Xim, Hm)) / (2.0 * h)
        # u . grad_u = (cosh t sinh t / (xi^2 - eta^2)) d_t + (eta (1 - eta^2) / (xi^2 - eta^2)) d_eta
        denom = xi[:, None] ** 2 - eta[None, :] ** 2
        # Avoid exact 0/0 at (t=0, th=0 or pi)
        num_t = (xi * sh)[:, None] * np.outer(dXi0_dt, H0)
        num_e = (eta * (1.0 - eta * eta))[None, :] * np.outer(Xi0, dH0_deta)
        ug = (num_t + num_e) / denom
        # Divide back by (R/2)^(3/2) * R
        return (R * dR_psi_t - ug - 1.5 * psi0_t) / (R * f0)

    return s0, dR_psi_func


def main():
    t_start = time.time()
    results = {}

    print("=" * 72)
    print("1. H2+ and HeH2+ bound-state convergence table (mu_e = 1, R = 2.0 a.u.)")
    print("=" * 72)
    conv_bound = []
    for (N_ang, M_rad, T_rad) in [(12, 24, 5.0), (16, 36, 5.5), (24, 48, 6.0), (32, 64, 6.5)]:
        s_1s = find_bound_state(2.0, 1.0, 1.0, 1.0, 0, 0, 0, N_ang, M_rad, T_rad, (-1.5, -0.5))
        s_2p = find_bound_state(2.0, 1.0, 1.0, 1.0, 0, 1, 0, N_ang, M_rad, T_rad, (-1.0, -0.2))
        s_2s = find_bound_state(2.0, 1.0, 1.0, 1.0, 0, 0, 1, N_ang, M_rad, T_rad, (-0.5, -0.1))
        s_3d = find_bound_state(2.0, 1.0, 1.0, 1.0, 0, 2, 0, N_ang, M_rad, T_rad, (-0.4, -0.05))
        s_pi = find_bound_state(2.0, 1.0, 1.0, 1.0, 1, 0, 0, N_ang, M_rad, T_rad, (-0.7, -0.1))
        s_heh = find_bound_state(2.0, 2.0, 1.0, 1.0, 0, 0, 0, N_ang, M_rad, T_rad, (-3.0, -1.5))
        row = {
            "N_ang": N_ang, "M_rad": M_rad, "T_rad": T_rad,
            "H2+_1s_sigma_g": s_1s["eps"],
            "H2+_2p_sigma_u": s_2p["eps"],
            "H2+_2s_sigma_g": s_2s["eps"],
            "H2+_3d_sigma_g": s_3d["eps"],
            "H2+_2p_pi_u": s_pi["eps"],
            "HeH2+_1sigma": s_heh["eps"],
        }
        conv_bound.append(row)
        print(f"({N_ang:2d},{M_rad:2d},{T_rad:4.1f})  1s={s_1s['eps']:.12f}  2p={s_2p['eps']:.12f}  "
              f"2s={s_2s['eps']:.12f}  3d={s_3d['eps']:.12f}  2p_pi={s_pi['eps']:.12f}  HeH2+={s_heh['eps']:.12f}")
    results["bound_convergence"] = conv_bound

    # 2. Test exact Hellmann-Feynman bound-bound identity & crossing
    print("\n" + "=" * 72)
    print("2. Exact Hellmann-Feynman bound-bound coupling (1s sigma_g <-> 2s sigma_g, R=2.0)")
    print("=" * 72)
    R = 2.0
    s_1s, dR_1s = compute_dR_bound_on_grid(R, h=1e-4, m=0, n_eta=0, n_xi=0,
                                           N_ang=24, M_rad=48, T_rad=5.5, bracket=(-1.5, -0.5))
    s_2s = find_bound_state(R, 1.0, 1.0, 1.0, 0, 0, 1, 24, 48, 5.5, (-0.5, -0.1))
    s_3d = find_bound_state(R, 1.0, 1.0, 1.0, 0, 2, 0, 24, 48, 5.5, (-0.4, -0.05))
    # Direct <psi_2s | d_R psi_1s>
    gp_t, gw_t = leggauss(28)
    gp_th, gw_th = leggauss(64)
    th_nodes = np.concatenate((0.25 * math.pi * (gp_th + 1.0), 0.25 * math.pi * (gp_th + 3.0)))
    th_weights = np.concatenate((0.25 * math.pi * gw_th, 0.25 * math.pi * gw_th))
    # Note: cosh(3.6) = 18.31, exp(-1.485*18.31) = 1.6e-12; xi_max >= 30 safely covers t_max = 3.6!
    t_panels = [0.0, 0.25, 0.65, 1.2, 2.0, 2.8, 3.6]

    def ip_with_dR1s(psi_fn):
        tot = 0.0
        for i in range(len(t_panels) - 1):
            t0, t1 = t_panels[i], t_panels[i + 1]
            tn = 0.5 * (t1 - t0) * gp_t + 0.5 * (t1 + t0)
            tw = 0.5 * (t1 - t0) * gw_t
            TT, TH = np.meshgrid(tn, th_nodes, indexing="ij")
            jac = (R ** 3 / 8.0) * (np.cosh(TT) ** 2 - np.cos(TH) ** 2) * np.sinh(TT) * np.sin(TH)
            tot += np.sum(np.outer(tw, th_weights) * jac * psi_fn(tn, th_nodes) * dR_1s(tn, th_nodes))
        return float(tot)

    norm_dR1s_sq = 0.0
    norm_1s_sq = 0.0
    p1s_fn = bound_psi_eval(s_1s, m=0)
    for i in range(len(t_panels) - 1):
        t0, t1 = t_panels[i], t_panels[i + 1]
        tn = 0.5 * (t1 - t0) * gp_t + 0.5 * (t1 + t0)
        tw = 0.5 * (t1 - t0) * gw_t
        TT, TH = np.meshgrid(tn, th_nodes, indexing="ij")
        jac = (R ** 3 / 8.0) * (np.cosh(TT) ** 2 - np.cos(TH) ** 2) * np.sinh(TT) * np.sin(TH)
        dval = dR_1s(tn, th_nodes)
        p0val = p1s_fn(tn, th_nodes)
        norm_dR1s_sq += np.sum(np.outer(tw, th_weights) * jac * dval ** 2)
        norm_1s_sq += np.sum(np.outer(tw, th_weights) * jac * p0val ** 2)
    norm_dR1s_sq = float(norm_dR1s_sq)
    # Check orthogonality <psi_1s | d_R psi_1s> (must be 0 for real state!)
    ortho_1s = ip_with_dR1s(p1s_fn)
    bb_2s_dir = ip_with_dR1s(bound_psi_eval(s_2s, m=0))
    bb_2s_hf = -matrix_element_dRV(bound_psi_eval(s_2s), bound_psi_eval(s_1s), R,
                                   t_panels=t_panels, nt=28, nth=64) / (s_2s["eps"] - s_1s["eps"])
    bb_3d_dir = ip_with_dR1s(bound_psi_eval(s_3d, m=0))
    bb_3d_hf = -matrix_element_dRV(bound_psi_eval(s_3d), bound_psi_eval(s_1s), R,
                                   t_panels=t_panels, nt=28, nth=64) / (s_3d["eps"] - s_1s["eps"])
    print(f"||psi_1s||^2 = {norm_1s_sq:.12f},  <psi_1s|d_R psi_1s> = {ortho_1s:.3e}")
    print(f"||d_R psi_1s||^2 = {norm_dR1s_sq:.10f}  (radial DBOC = {norm_dR1s_sq/2:.10f} / mu)")
    print(f"<2s|d_R 1s>: direct = {bb_2s_dir:.10f},  HF = {bb_2s_hf:.10f},  diff = {abs(bb_2s_dir - bb_2s_hf):.3e}")
    print(f"<3d|d_R 1s>: direct = {bb_3d_dir:.10f},  HF = {bb_3d_hf:.10f},  diff = {abs(bb_3d_dir - bb_3d_hf):.3e}")
    results["bound_bound_hf"] = {
        "R": R,
        "norm_1s_sq": float(norm_1s_sq),
        "ortho_1s_dR1s": ortho_1s,
        "norm_dR1s_sq": norm_dR1s_sq,
        "bb_2s_direct": bb_2s_dir, "bb_2s_hf": bb_2s_hf, "bb_2s_diff": abs(bb_2s_dir - bb_2s_hf),
        "bb_3d_direct": bb_3d_dir, "bb_3d_hf": bb_3d_hf, "bb_3d_diff": abs(bb_3d_dir - bb_3d_hf),
    }

    # Check exact crossing of 3d sigma_g (m=0, ne=2, nx=0) and 2p pi_u (m=1, ne=0, nx=0)
    # and check orthogonality of same-m crossing 3s sigma_g (0,0,2) vs 3d sigma_g (0,2,0) (actually find crossing of 2s (0,0,1) and 3d (0,2,0)?)
    # Check H2+ exact crossing between 2s sigma_g (0,0,1) and 3d sigma_g (0,2,0) at R ~ 4-8 a.u.:
    print("\n" + "=" * 72)
    print("2b. Real-analytic bound branches through exact energy crossing (2s sigma_g vs 3d sigma_g)")
    print("=" * 72)
    cross_rows = []
    for R_c in [2.0, 4.0, 5.0, 6.0, 7.0, 8.0]:
        s_a = find_bound_state(R_c, 1.0, 1.0, 1.0, 0, 0, 1, 24, 48, 6.0, (-0.5, -0.05))
        s_b = find_bound_state(R_c, 1.0, 1.0, 1.0, 0, 2, 0, 24, 48, 6.0, (-0.5, -0.05))
        cross_rows.append({"R": R_c, "eps_2s_001": s_a["eps"], "eps_3d_020": s_b["eps"],
                           "gap": s_a["eps"] - s_b["eps"]})
        print(f"R={R_c:3.1f}: 2s(0,0,1)={s_a['eps']:.8f}  3d(0,2,0)={s_b['eps']:.8f}  diff={s_a['eps']-s_b['eps']:+.8f}")
    # Also compute exact crossing R* and verify L^2 orthogonality right at R*!
    R_star = brentq(
        lambda rr: find_bound_state(rr, 1.0, 1.0, 1.0, 0, 0, 1, 24, 48, 6.0, (-0.4, -0.08))["eps"]
        - find_bound_state(rr, 1.0, 1.0, 1.0, 0, 2, 0, 24, 48, 6.0, (-0.4, -0.08))["eps"],
        4.0, 5.0, xtol=1e-10)
    sa_s = find_bound_state(R_star, 1.0, 1.0, 1.0, 0, 0, 1, 24, 48, 6.0, (-0.4, -0.08))
    sb_s = find_bound_state(R_star, 1.0, 1.0, 1.0, 0, 2, 0, 24, 48, 6.0, (-0.4, -0.08))
    ov_star = 0.0
    tp_star = [0.0, 0.3, 0.8, 1.5, 2.5, 3.8, 5.5]
    for i in range(len(tp_star) - 1):
        t0, t1 = tp_star[i], tp_star[i + 1]
        tn = 0.5 * (t1 - t0) * gp_t + 0.5 * (t1 + t0)
        tw = 0.5 * (t1 - t0) * gw_t
        TT, TH = np.meshgrid(tn, th_nodes, indexing="ij")
        jac = (R_star ** 3 / 8.0) * (np.cosh(TT) ** 2 - np.cos(TH) ** 2) * np.sinh(TT) * np.sin(TH)
        ov_star += np.sum(np.outer(tw, th_weights) * jac * bound_psi_eval(sa_s)(tn, th_nodes) * bound_psi_eval(sb_s)(tn, th_nodes))
    print(f"Exact same-(m=0, g) crossing R* = {R_star:.10f}, eps* = {sa_s['eps']:.10f}, "
          f"Lambda_a = {sa_s['Lam']:.6f}, Lambda_b = {sb_s['Lam']:.6f}, <psi_a|psi_b> = {ov_star:.3e}")
    results["crossing_check"] = {
        "rows": cross_rows, "R_star": R_star, "eps_star": sa_s["eps"],
        "Lam_a": sa_s["Lam"], "Lam_b": sb_s["Lam"], "overlap_at_R_star": float(ov_star),
    }

    # 3. Continuum convergence in xi_max and Wigner-Smith / HF phase-shift derivative
    print("\n" + "=" * 72)
    print("3. Continuum phase-shift convergence & exact Wigner-Smith / HF identities (R=2.0)")
    print("=" * 72)
    eps_test = 0.5
    cont_conv = []
    for xi_max in [30.0, 50.0, 80.0, 120.0]:
        ev_a, ec_a = angular_eigs(R, eps_test, 1.0, 1.0, 1.0, m=0, N=32)
        c0 = solve_continuum_radial(R, eps_test, ev_a[0], 0, 1.0, 1.0, 1.0, m=0, xi_max=xi_max)
        c2 = solve_continuum_radial(R, eps_test, ev_a[2], 2, 1.0, 1.0, 1.0, m=0, xi_max=xi_max)
        cont_conv.append({"xi_max": xi_max, "sigma_00": c0["sigma"], "sigma_02": c2["sigma"]})
        print(f"xi_max={xi_max:5.1f}: sigma_00 = {c0['sigma']:.12f},  sigma_02 = {c2['sigma']:.12f}")
    results["continuum_xi_convergence"] = cont_conv

    # Cross-check H+ asymptotic matcher vs mpmath coulombf/g at R=2.0, eps=0.5, xi_max=50.0
    ev_chk, _ = angular_eigs(R, 0.5, 1.0, 1.0, 1.0, m=0, N=36)
    c_asy = solve_continuum_radial(R, 0.5, ev_chk[0], 0, 1.0, 1.0, 1.0, m=0, xi_max=50.0)
    # Force mpmath branch by setting xi_max=19.9? Better: test directly with rho=50:
    rho_c = mp.mpf(c_asy["c"] * 50.0); gm_c = mp.mpf(c_asy["gamma"])
    Xi_e, p_e = c_asy["sol"].sol(50.0)
    sq_c = math.sqrt(50.0**2 - 1.0)
    u_c = sq_c * Xi_e; du_c = sq_c * p_e / (50.0**2 - 1.0) + (50.0 / sq_c) * Xi_e
    F_c = mp.coulombf(0, gm_c, rho_c); G_c = mp.coulombg(0, gm_c, rho_c)
    hr_c = mp.mpf("1e-6")
    dF_c = (mp.coulombf(0, gm_c, rho_c + hr_c) - mp.coulombf(0, gm_c, rho_c - hr_c)) / (2 * hr_c) * c_asy["c"]
    dG_c = (mp.coulombg(0, gm_c, rho_c + hr_c) - mp.coulombg(0, gm_c, rho_c - hr_c)) / (2 * hr_c) * c_asy["c"]
    det_c = F_c * dG_c - dF_c * G_c
    tau_mp = float(mp.atan2((F_c * mp.mpf(du_c) - dF_c * mp.mpf(u_c)) / det_c,
                            (mp.mpf(u_c) * dG_c - mp.mpf(du_c) * G_c) / det_c))
    sig_mp = c_asy["sigma_C"] + tau_mp
    diff_mp = (c_asy["sigma"] - sig_mp) - math.pi * round((c_asy["sigma"] - sig_mp) / math.pi)
    print(f"H+ vs mpmath Coulomb (xi_max=50, eps=0.5, l=0): diff={diff_mp:+.3e} (expected O(1/xi_max)={0.34/50:.3e})")
    results["asymptotic_vs_mpmath"] = {"xi_max": 50.0, "sigma_asy": c_asy["sigma"], "sigma_mp_coulomb": sig_mp, "diff_mod_pi": diff_mp}

    # Check exact Wigner-Smith identity <psi_l | d_R V | psi_l> = -(1/pi) d_R sigma_l
    # AND off-diagonal <psi_0 | d_R V | psi_2> = (1/pi) sin(delta_0 - delta_2) <H_0 | d_R H_2>
    hR = 1e-4
    ws_rows = []
    for eps_ws in [0.05, 0.25, 0.5, 1.5, 4.0]:
        ev0, ec0 = angular_eigs(R, eps_ws, 1.0, 1.0, 1.0, m=0, N=36)
        evp, ecp = angular_eigs(R + hR, eps_ws, 1.0, 1.0, 1.0, m=0, N=36)
        evm, ecm = angular_eigs(R - hR, eps_ws, 1.0, 1.0, 1.0, m=0, N=36)
        xi_m = 120.0 if eps_ws < 0.1 else 80.0
        t_max_ws = math.acosh(xi_m)
        tp_ws = [0.0, 0.3, 0.8, 1.6, 2.6, 3.6, t_max_ws]
        c_l0 = solve_continuum_radial(R, eps_ws, ev0[0], 0, 1.0, 1.0, 1.0, m=0, xi_max=xi_m)
        c_l0p = solve_continuum_radial(R + hR, eps_ws, evp[0], 0, 1.0, 1.0, 1.0, m=0, xi_max=xi_m)
        c_l0m = solve_continuum_radial(R - hR, eps_ws, evm[0], 0, 1.0, 1.0, 1.0, m=0, xi_max=xi_m)
        # Unwrap phase difference modulo pi (since tan(tau) has period pi if branch flips)
        dsig = c_l0p["sigma"] - c_l0m["sigma"]
        dsig -= math.pi * round(dsig / math.pi)
        dR_sig0 = dsig / (2.0 * hR)
        # Note: <psi | d_R V | psi> converges like O(1/xi_max^2) for H2+ (since d_R V = O(xi^-3))!
        lhs_00 = matrix_element_dRV(cont_psi_eval(c_l0, ec0[:, 0]),
                                    cont_psi_eval(c_l0, ec0[:, 0]),
                                    R, t_panels=tp_ws, nt=64, nth=48)
        rhs_00 = -dR_sig0 / math.pi

        c_l2 = solve_continuum_radial(R, eps_ws, ev0[2], 2, 1.0, 1.0, 1.0, m=0, xi_max=xi_m)
        # Sign-aligned d_R H_2:
        dR_H2_coeff = (ecp[:, 2] - ecm[:, 2]) / (2.0 * hR)
        ov_02 = float(ec0[:, 0] @ dR_H2_coeff)
        lhs_02 = matrix_element_dRV(cont_psi_eval(c_l0, ec0[:, 0]),
                                    cont_psi_eval(c_l2, ec0[:, 2]),
                                    R, t_panels=tp_ws, nt=64, nth=48)
        rhs_02 = (1.0 / math.pi) * math.sin(c_l0["delta"] - c_l2["delta"]) * ov_02
        ws_rows.append({
            "eps": eps_ws,
            "diag_lhs": lhs_00, "diag_rhs": rhs_00, "diag_diff": abs(lhs_00 - rhs_00),
            "off_lhs": lhs_02, "off_rhs": rhs_02, "off_diff": abs(lhs_02 - rhs_02),
            "dR_sigma_00": dR_sig0, "ov_H0_dRH2": ov_02,
        })
        print(f"eps={eps_ws:4.2f}: diag <d_R V>={lhs_00:+.8f} vs -sig'/pi={rhs_00:+.8f} (err={abs(lhs_00-rhs_00):.2e}) | "
              f"off={lhs_02:+.8f} vs sin(dd)/pi*<H0|dH2>={rhs_02:+.8f} (err={abs(lhs_02-rhs_02):.2e})")
    results["wigner_smith_cc"] = ws_rows

    # Heteronuclear HeH2+ check of Wigner-Smith identity with xi_max convergence (dipole tail O(1/xi_max))
    print("\n--- Heteronuclear HeH2+ (Z1=2, Z2=1, R=2.0, eps=0.5) Wigner-Smith check ---")
    Z1h, Z2h = 2.0, 1.0
    ev0h, ec0h = angular_eigs(R, 0.5, Z1h, Z2h, 1.0, m=0, N=36)
    evph, ecph = angular_eigs(R + hR, 0.5, Z1h, Z2h, 1.0, m=0, N=36)
    evmh, ecmh = angular_eigs(R - hR, 0.5, Z1h, Z2h, 1.0, m=0, N=36)
    heh_conv = []
    for xi_mh in [60.0, 120.0, 240.0]:
        tp_h = [0.0, 0.3, 0.8, 1.6, 2.6, 3.6, 4.6, math.acosh(xi_mh)]
        ch0 = solve_continuum_radial(R, 0.5, ev0h[0], 0, Z1h, Z2h, 1.0, m=0, xi_max=xi_mh)
        ch0p = solve_continuum_radial(R + hR, 0.5, evph[0], 0, Z1h, Z2h, 1.0, m=0, xi_max=xi_mh)
        ch0m = solve_continuum_radial(R - hR, 0.5, evmh[0], 0, Z1h, Z2h, 1.0, m=0, xi_max=xi_mh)
        lhs_h = matrix_element_dRV(cont_psi_eval(ch0, ec0h[:, 0]), cont_psi_eval(ch0, ec0h[:, 0]),
                                   R, Z1h, Z2h, t_panels=tp_h, nt=80, nth=48)
        dsigh = ch0p["sigma"] - ch0m["sigma"]
        dsigh -= math.pi * round(dsigh / math.pi)
        rhs_h = -dsigh / (2.0 * hR * math.pi)
        heh_conv.append({"xi_max": xi_mh, "lhs": lhs_h, "rhs": rhs_h, "diff": abs(lhs_h - rhs_h)})
        print(f"HeH2+ xi_max={xi_mh:5.1f}: <d_R V>={lhs_h:+.8f} vs -sig'/pi={rhs_h:+.8f} (err={abs(lhs_h-rhs_h):.2e})")
    results["heh2plus_ws"] = heh_conv

    # 4. Exact bound-continuum Hellmann-Feynman check & DBOC Parseval sum rule for H2+ 1s sigma_g
    print("\n" + "=" * 72)
    print("4. Bound-continuum HF check & DBOC Parseval sum rule (H2+ 1s sigma_g, R=2.0)")
    print("=" * 72)
    # Check <psi_{0,l}(eps) | d_R psi_1s> direct vs HF for l=0, 2 at eps=0.5
    bc_checks = []
    for l_idx in [0, 2]:
        ev_c, ec_c = angular_eigs(R, 0.5, 1.0, 1.0, 1.0, m=0, N=36)
        ci = solve_continuum_radial(R, 0.5, ev_c[l_idx], l_idx, 1.0, 1.0, 1.0, m=0, xi_max=60.0)
        pfn = cont_psi_eval(ci, ec_c[:, l_idx])
        d_dir = ip_with_dR1s(pfn)
        d_hf = -matrix_element_dRV(pfn, bound_psi_eval(s_1s), R,
                                   t_panels=t_panels, nt=36, nth=64) / (0.5 - s_1s["eps"])
        bc_checks.append({"l": l_idx, "eps": 0.5, "direct": d_dir, "hf": d_hf, "diff": abs(d_dir - d_hf)})
        print(f"<eps=0.5, l={l_idx} | d_R 1s>: direct={d_dir:+.10f},  HF={d_hf:+.10f},  diff={abs(d_dir-d_hf):.3e}")
    results["bound_cont_hf"] = bc_checks

    # Check threshold regularity eps -> 0+:
    print("\n--- Threshold limit eps -> 0+ of |d_{0,0}(R=2; eps)| ---")
    thresh_rows = []
    for eps_t in [0.1, 0.03, 0.01, 0.003, 0.001]:
        ev_t, ec_t = angular_eigs(R, eps_t, 1.0, 1.0, 1.0, m=0, N=36)
        ci = solve_continuum_radial(R, eps_t, ev_t[0], 0, 1.0, 1.0, 1.0, m=0, xi_max=40.0)
        d_hf = -matrix_element_dRV(cont_psi_eval(ci, ec_t[:, 0]), bound_psi_eval(s_1s), R,
                                   t_panels=t_panels, nt=32, nth=64) / (eps_t - s_1s["eps"])
        thresh_rows.append({"eps": eps_t, "d_00": d_hf, "sigma_00": ci["sigma"]})
        print(f"eps={eps_t:6.4f}: d_00(eps)={d_hf:+.10f},  sigma_00={ci['sigma']:+.8f}")
    results["threshold_limit"] = thresh_rows

    # DBOC Parseval sum rule:
    # By g-parity symmetry, 1s sigma_g couples ONLY to even n_eta (0, 2, 4, ...) and even l (0, 2, 4, ...)!
    print("\n--- DBOC Parseval sum rule: ||d_R 1s||^2 = bound sum + continuum integral ---")
    # Compute all bound states (ne in {0, 2, 4}, nx = 0..8) robustly by finding
    # root of mu_{n_xi}(eps) = 0 with a smart T_rad = min(7.0, 4.0 + 0.35*n_est)
    # Bound contribution convergence: compare (ne in {0,2}, nx<=8) vs (ne in {0,2,4}, nx<=10)
    bound_sum = 0.0
    bound_terms = []
    bound_sub = {}
    for n_eta in [0, 2, 4]:
        for n_xi in range(0, 11):
            if n_eta == 0 and n_xi == 0:
                continue
            n_est = n_eta + n_xi + 1
            T_loc = min(8.0, 4.0 + 0.38 * n_est)
            M_loc = min(92, 48 + 4 * n_est)
            lo = -2.2 / (max(1.0, n_est - 0.5) ** 2)
            hi = -0.5 / ((n_est + 1.5) ** 2)
            try:
                def F_(e):
                    Lm = angular_eigs(R, e, 1.0, 1.0, 1.0, m=0, N=28)[0][n_eta]
                    return radial_bound_eigs(R, e, Lm, 1.0, 1.0, 1.0, m=0,
                                             M=M_loc, T=T_loc, n_xi=n_xi)[0]
                if F_(lo) * F_(hi) > 0:
                    lo = -2.6 / (max(1.0, n_est - 0.8) ** 2)
                    hi = -0.005
                if F_(lo) * F_(hi) > 0:
                    continue
                s_nu = find_bound_state(R, 1.0, 1.0, 1.0, 0, n_eta, n_xi,
                                        N_ang=28, M_rad=M_loc, T_rad=T_loc,
                                        bracket=(lo, hi))
                d_nu = -matrix_element_dRV(bound_psi_eval(s_nu), bound_psi_eval(s_1s), R,
                                           t_panels=t_panels, nt=32, nth=64) / (s_nu["eps"] - s_1s["eps"])
                bound_sum += d_nu * d_nu
                bound_terms.append({"n_eta": n_eta, "n_xi": n_xi, "eps": s_nu["eps"], "d_sq": d_nu * d_nu})
                if d_nu * d_nu > 1e-6:
                    print(f"  bound (ne={n_eta}, nx={n_xi}): eps={s_nu['eps']:+.7f}, |d|^2={d_nu*d_nu:.8e}")
            except Exception as ex:
                print(f"  skip (ne={n_eta}, nx={n_xi}): {ex}")
    bound_sub["nx_le_6"] = sum(t["d_sq"] for t in bound_terms if t["n_xi"] <= 6)
    bound_sub["nx_le_8"] = sum(t["d_sq"] for t in bound_terms if t["n_xi"] <= 8)
    bound_sub["nx_le_10"] = bound_sum
    print(f"Bound partial sums: nx<=6: {bound_sub['nx_le_6']:.8f}, nx<=8: {bound_sub['nx_le_8']:.8f}, nx<=10: {bound_sum:.8f}")

    # Continuum integral up to eps_max = 160 and l_idx in {0, 2, 4, 6, 8}
    eps_panels = [0.0, 0.05, 0.2, 0.6, 1.5, 3.0, 6.0, 12.0, 25.0, 50.0, 100.0, 160.0]
    gp_e, gw_e = leggauss(6)
    cont_sum_by_l = {}
    cont_cum = []
    for l_idx in [0, 2, 4, 6, 8]:
        tot_l = 0.0
        for p in range(len(eps_panels) - 1):
            e0, e1 = eps_panels[p], eps_panels[p + 1]
            en = 0.5 * (e1 - e0) * gp_e + 0.5 * (e1 + e0)
            ew = 0.5 * (e1 - e0) * gw_e
            panel_val = 0.0
            for ee, ww in zip(en, ew):
                ev_e, ec_e = angular_eigs(R, ee, 1.0, 1.0, 1.0, m=0, N=56)
                ci = solve_continuum_radial(R, ee, ev_e[l_idx], l_idx, 1.0, 1.0, 1.0, m=0, xi_max=30.0)
                d_e = -matrix_element_dRV(cont_psi_eval(ci, ec_e[:, l_idx]), bound_psi_eval(s_1s), R,
                                          t_panels=t_panels, nt=36, nth=64) / (ee - s_1s["eps"])
                panel_val += ww * (d_e * d_e)
            tot_l += panel_val
            if l_idx == 0:
                cont_cum.append({"eps_max": e1, "l0_cum": tot_l})
        cont_sum_by_l[str(l_idx)] = tot_l
        print(f"  continuum l={l_idx} integral [0, 160]: {tot_l:.10f}")

    total_cont = sum(cont_sum_by_l.values())
    total_rhs = bound_sum + total_cont
    print(f"Sum bound + cont (l=0..8 even; eps<=160): {total_rhs:.10f}")
    print(f"Direct ||d_R 1s||^2:                      {norm_dR1s_sq:.10f}")
    print(f"Residual (direct - RHS):                  {norm_dR1s_sq - total_rhs:.6e}  "
          f"(continuum fraction = {total_cont / norm_dR1s_sq:.4f})")

    # Analytic Rydberg tail estimate (for ne=0,2: |d|^2 ~ C_ne / n*^3, sum_{n>n_max} ~ C_ne/(2*(n_max+0.5)^2))
    ryd_tail = 0.0
    bound_by_ne = {}
    for ne_k in [0, 2, 4]:
        ts = [t for t in bound_terms if t["n_eta"] == ne_k]
        bound_by_ne[str(ne_k)] = sum(t["d_sq"] for t in ts)
        if ts:
            last = max(ts, key=lambda z: z["n_xi"])
            n_star = math.sqrt(2.0 / (-last["eps"]))
            C_est = last["d_sq"] * (n_star ** 3)
            ryd_tail += C_est / (2.0 * (n_star + 0.5) ** 2)
    print(f"Bound by n_eta: {bound_by_ne}, analytic Rydberg tail (nx>=11): {ryd_tail:.6e}")
    print(f"Bound + Rydberg tail + cont (l=0..8; eps<=160): {total_rhs + ryd_tail:.10f}  (residual = {norm_dR1s_sq - total_rhs - ryd_tail:+.3e})")

    results["dboc_parseval"] = {
        "direct_norm_dR1s_sq": norm_dR1s_sq,
        "bound_sum": bound_sum,
        "bound_by_ne": bound_by_ne,
        "rydberg_tail_est": ryd_tail,
        "bound_partial_sums": bound_sub,
        "bound_terms": bound_terms,
        "continuum_by_l": cont_sum_by_l,
        "continuum_l0_cumulative": cont_cum,
        "total_continuum": total_cont,
        "total_rhs": total_rhs,
        "total_rhs_with_rydberg_tail": total_rhs + ryd_tail,
        "residual": norm_dR1s_sq - total_rhs,
        "residual_with_rydberg_tail": norm_dR1s_sq - total_rhs - ryd_tail,
        "continuum_fraction": total_cont / norm_dR1s_sq,
    }
    results["runtime_sec"] = time.time() - t_start

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "h2plus_data.json")
    with open(out_path, "w") as fp:
        json.dump(results, fp, indent=2)
    print(f"\nSaved {out_path} in {results['runtime_sec']:.2f}s")


if __name__ == "__main__":
    main()
