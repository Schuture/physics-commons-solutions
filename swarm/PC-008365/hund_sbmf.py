"""
Competing single-orbital bilayer t-J_perp slave-boson mean-field (SBMF) baseline.

Follows Lu, Pan, Yang & Wu, PRL 132, 146002 (2024) [arXiv:2307.14965v3, App. C]
and Chen, Ji, Liu, Zhang & Yang, arXiv:2603.14519v5 (July 2026), Sec. III.2, Eqs. (4)-(6):
  - Single d_{x^2-y^2} orbital with filling n_x in [0, 1] per site (per-spin n = n_x/2,
    hole density delta_h = 1 - n_x = 1 - 2n).
  - J_parallel = 0, t_perp = 0 (exact setup of arXiv:2603.14519v5 Sec. III.2).
  - Supports both pure SBMF (g_t = delta_h, g_J = 1) and Gutzwiller-renormalized SBMF
    (g_t = 2*delta_h/(1+delta_h), g_J = 4/(1+delta_h)^2) as a sensitivity check.
  - Also evaluates the KT phase-coherence temperature T_BEC = (pi/2) * rho_tilde
    per Eq. (6) of arXiv:2603.14519v5.
"""
from __future__ import annotations
import numpy as np
from scipy.optimize import brentq


def _fermi_vec(x: np.ndarray, beta: float) -> np.ndarray:
    return 1.0 / (np.exp(np.clip(beta * x, -500.0, 500.0)) + 1.0)


def _tanh_over_E(E: np.ndarray, beta: float) -> np.ndarray:
    # numerically stable tanh(beta*E/2) / E
    arg = 0.5 * beta * E
    out = np.empty_like(E, dtype=np.float64)
    small = np.abs(arg) < 1e-6
    out[small] = 0.5 * beta * (1.0 - (arg[small] ** 2) / 3.0)
    out[~small] = np.tanh(np.clip(arg[~small], -500.0, 500.0)) / E[~small]
    return out


def make_disp_bilayer_x(nk: int, t: float = 1.0, t2: float = 0.0, t3: float = 0.0) -> np.ndarray:
    """Bare 2D d_{x^2-y^2} dispersion on quarter BZ (C4v)."""
    k = (np.arange(nk) + 0.5) * np.pi / nk
    kx, ky = np.meshgrid(k, k, indexing='ij')
    cx, cy = np.cos(kx), np.cos(ky)
    c2x, c2y = np.cos(2.0 * kx), np.cos(2.0 * ky)
    return (-2.0 * t * (cx + cy) - 4.0 * t2 * cx * cy - 2.0 * t3 * (c2x + c2y)).ravel()


def _solve_normal_state(
    T: float, J_perp: float, n_x: float, eps0: np.ndarray,
    t2: float = 0.0, t3: float = 0.0, t: float = 1.0,
    gutzwiller: bool = False,
) -> tuple[float, float, float, float]:
    """Solve normal-state (Delta=0) lambda, chi_perp, and compute chi_parallel, linearized pair kernel."""
    beta = 1.0 / T
    delta_h = 1.0 - n_x
    g_t = (2.0 * delta_h / (1.0 + delta_h)) if gutzwiller else delta_h
    g_J = (4.0 / ((1.0 + delta_h) ** 2)) if gutzwiller else 1.0
    g = 0.375 * g_J * J_perp  # 3 J_perp / 8 (times g_J if Gutzwiller)
    eps_eff = g_t * eps0

    # Self-consistent loop for chi_perp in [0, 1] (typically positive, bonding favored)
    chi_p = 0.1 * n_x
    lam = 0.0
    for _ in range(120):
        shift = g * chi_p
        e_p = eps_eff - shift
        e_m = eps_eff + shift

        def dens_res(l_):
            return 0.5 * float(np.mean(_fermi_vec(e_p + l_, beta) + _fermi_vec(e_m + l_, beta))) - 0.5 * n_x

        lo = -float(np.max(e_m)) - 10.0 * T - 2.0
        hi = -float(np.min(e_p)) + 10.0 * T + 2.0
        lam = brentq(dens_res, lo, hi, xtol=1e-11)
        f_p = _fermi_vec(e_p + lam, beta)
        f_m = _fermi_vec(e_m + lam, beta)
        # chi_perp = <f_{2u}^dag f_{1u} + f_{2d}^dag f_{1d}> = <n_+ - n_-> (summed over spin = 2 * mean)
        chi_new = float(np.mean(f_p - f_m))
        if abs(chi_new - chi_p) < 1e-10:
            chi_p = chi_new
            break
        chi_p = 0.5 * chi_p + 0.5 * chi_new

    xi_p = eps_eff + lam - g * chi_p
    xi_m = eps_eff + lam + g * chi_p
    # Linearized gap equation kernel: 1 = (g/2) * mean_k [ tanh(b xi_p/2)/xi_p + tanh(b xi_m/2)/xi_m ]
    kernel = 0.5 * g * float(np.mean(_tanh_over_E(xi_p, beta) + _tanh_over_E(xi_m, beta)))
    # Intralayer NN bond expectation chi_parallel = <f_{i,u}^dag f_{j,u} + f_{i,d}^dag f_{j,d}>
    # For isotropic square lattice: (1/4) sum_delta cos(k.delta) = (cos kx + cos ky)/2 = -eps0 / (4t) when t2=t3=0
    # Pass exact cos_sum via eps0 only when t2=t3=0; handled by caller for general t2,t3
    return lam, chi_p, kernel, g


def solve_hund_sbmf(
    J_perp: float,
    n_x: float,
    t: float = 1.0,
    t2: float = 0.0,
    t3: float = 0.0,
    nk: int = 64,
    gutzwiller: bool = False,
    T_min: float = 1e-5,
    T_max: float = 1.0,
) -> dict:
    """Compute exact T_pair, T=0 gap Delta_MF, chi_perp, chi_parallel, and T_BEC (Eq. 6 of [Ch26b])."""
    k = (np.arange(nk) + 0.5) * np.pi / nk
    kx, ky = np.meshgrid(k, k, indexing='ij')
    cx, cy = np.cos(kx), np.cos(ky)
    c2x, c2y = np.cos(2.0 * kx), np.cos(2.0 * ky)
    eps0 = (-2.0 * t * (cx + cy) - 4.0 * t2 * cx * cy - 2.0 * t3 * (c2x + c2y)).ravel()
    cos_nn = (0.5 * (cx + cy)).ravel()
    delta_h = 1.0 - n_x
    g_t = (2.0 * delta_h / (1.0 + delta_h)) if gutzwiller else delta_h
    g_J = (4.0 / ((1.0 + delta_h) ** 2)) if gutzwiller else 1.0
    g = 0.375 * g_J * J_perp

    if J_perp <= 0.0 or n_x <= 0.0 or n_x >= 1.0:
        return {'T_pair': 0.0, 'T_BEC': 0.0, 'T_c': 0.0, 'Delta_MF0': 0.0, 'chi_perp': 0.0, 'chi_par': 0.0}

    def f_k(T_val: float) -> float:
        _, _, kern, _ = _solve_normal_state(T_val, J_perp, n_x, eps0, t2, t3, t, gutzwiller)
        return kern - 1.0

    # Check upper/lower bracket for T_pair
    hi = T_max
    while f_k(hi) > 0.0:
        hi *= 2.0
    if f_k(T_min) <= 0.0:
        T_pair = 0.0
    else:
        # Use log-spaced bracketing to avoid crossing oddities
        T_pair = float(brentq(lambda lT: f_k(float(np.exp(lT))), np.log(T_min), np.log(hi), xtol=1e-6))
        T_pair = float(np.exp(T_pair))

    # Solve low-T (T = max(0.01*T_pair, T_min)) gap Delta_MF, chi_perp, and chi_parallel
    T_low = max(1e-4 * max(t, J_perp), min(T_pair * 0.05 if T_pair > 0 else 1e-4 * t, 1e-3 * t))
    beta_l = 1.0 / T_low
    eps_eff = g_t * eps0
    chi_p = 0.1 * n_x
    Delta_p = 0.2 * n_x if T_pair > 0 else 0.0
    lam = 0.0
    for _ in range(250):
        xi_p_0 = eps_eff - g * chi_p
        xi_m_0 = eps_eff + g * chi_p
        D_mf = g * Delta_p

        def d_res(l_):
            ep = np.sqrt((xi_p_0 + l_) ** 2 + D_mf ** 2)
            em = np.sqrt((xi_m_0 + l_) ** 2 + D_mf ** 2)
            tp = (xi_p_0 + l_) * _tanh_over_E(ep, beta_l)
            tm = (xi_m_0 + l_) * _tanh_over_E(em, beta_l)
            return 0.5 * float(np.mean((1.0 - tp) + (1.0 - tm))) - n_x

        lo = -float(np.max(eps_eff)) - g * chi_p - 2.0 * abs(D_mf) - 1.0
        hi_l = -float(np.min(eps_eff)) + g * chi_p + 2.0 * abs(D_mf) + 1.0
        lam = brentq(d_res, lo, hi_l, xtol=1e-11)
        xp = xi_p_0 + lam
        xm = xi_m_0 + lam
        ep = np.sqrt(xp * xp + D_mf * D_mf)
        em = np.sqrt(xm * xm + D_mf * D_mf)
        tp_s = _tanh_over_E(ep, beta_l)
        tm_s = _tanh_over_E(em, beta_l)
        np_k = 0.5 * (1.0 - xp * tp_s)
        nm_k = 0.5 * (1.0 - xm * tm_s)
        chi_new = float(np.mean(np_k - nm_k))
        if T_pair > 0 and D_mf > 1e-12:
            D_new = 0.5 * D_mf * float(np.mean(tp_s + tm_s))
        elif T_pair > 0:
            D_new = 0.5 * 0.1 * g * float(np.mean(tp_s + tm_s))
        else:
            D_new = 0.0
        err = max(abs(chi_new - chi_p), abs(D_new - Delta_p))
        chi_p = 0.6 * chi_p + 0.4 * chi_new
        Delta_p = 0.6 * Delta_p + 0.4 * D_new
        if err < 1e-9:
            break

    # Compute chi_parallel = <f_{i,u}^dag f_{j,u} + f_{i,d}^dag f_{j,d}> = mean_k (cos kx + cos ky)/2 * (2*(np_k + nm_k)/2)
    xp = eps_eff + lam - g * chi_p
    xm = eps_eff + lam + g * chi_p
    D_mf = g * Delta_p
    ep = np.sqrt(xp * xp + D_mf * D_mf)
    em = np.sqrt(xm * xm + D_mf * D_mf)
    np_k = 0.5 * (1.0 - xp * _tanh_over_E(ep, beta_l))
    nm_k = 0.5 * (1.0 - xm * _tanh_over_E(em, beta_l))
    chi_par = float(np.mean(cos_nn * (np_k + nm_k)))
    # Per Eq. (6) of arXiv:2603.14519v5:
    rho_tilde = (t + 2.0 * t2 + 4.0 * t3) * chi_par * delta_h
    T_BEC = float(0.5 * np.pi * max(rho_tilde, 0.0))

    # Also compute bare d_{x^2-y^2} DOS at E_F (per spin, per site)
    _, _, _, _ = _solve_normal_state(max(T_pair, 1e-3 * t), J_perp, n_x, eps0, t2, t3, t, gutzwiller)
    # Use Gaussian broadening on eps0 to get bare DOS(mu)
    mu0 = brentq(lambda m: float(np.mean(_fermi_vec(eps0 - m, 1.0 / (0.005 * t)))) - 0.5 * n_x,
                 float(eps0.min()) - 1.0, float(eps0.max()) + 1.0)
    sig = 0.05 * t
    dos_ef = float(np.mean(np.exp(-0.5 * ((eps0 - mu0) / sig) ** 2)) / (np.sqrt(2.0 * np.pi) * sig))

    return {
        'T_pair': T_pair,
        'T_BEC': T_BEC,
        'T_c': min(T_pair, T_BEC),
        'Delta_MF0': float(D_mf),
        'Delta_p': float(Delta_p),
        'chi_perp': float(chi_p),
        'chi_par': float(chi_par),
        'dos_ef': dos_ef,
        'lam': float(lam),
    }
