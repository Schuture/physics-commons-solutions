"""Exact relativistic Fermi-Dirac leptons (e+-, mu+-, nu_e/nubar_e) and photons.
Units: T, mu, m in MeV; n in fm^-3; P, eps in MeV/fm^3; s in fm^-3 (k_B=1).
"""
import numpy as np
from scipy.optimize import brentq

HBARC = 197.3269804
ME = 0.51099895
MMU = 105.6583755

# Precompute piecewise Gauss-Legendre nodes on [0, 1] and Laguerre tail
_GX24, _GW24 = np.polynomial.legendre.leggauss(32)
_LAG_X, _LAG_W = np.polynomial.laguerre.laggauss(32)

def _pgrid_lep(T, mu_abs, m):
    if T < 1e-6:
        return None, None
    # Integrate in p from 0 to mu_abs + 28*T
    p_hi = mu_abs + max(30.0 * T, 10.0)
    breaks = sorted(set([0.0, p_hi] + [x for x in [max(0.0, np.sqrt(max(mu_abs**2 - m**2, 0.0)) - 6*T),
                                                    np.sqrt(max(mu_abs**2 - m**2, 0.0)),
                                                    np.sqrt(max(mu_abs**2 - m**2, 0.0)) + 6*T,
                                                    10.0*T] if 0.0 < x < p_hi]))
    ps, ws = [], []
    for a, b in zip(breaks[:-1], breaks[1:]):
        if b - a < 1e-9:
            continue
        ps.append(0.5 * (b - a) * _GX24 + 0.5 * (a + b))
        ws.append(0.5 * (b - a) * _GW24)
    return np.concatenate(ps), np.concatenate(ws)

def fermion_thermo(T, mu, m, g=2.0):
    """Exact grand-canonical thermodynamics of a free relativistic fermion species + antiparticle.
    Returns (P, n, s, eps) in (MeV/fm^3, fm^-3, fm^-3, MeV/fm^3).
    """
    conv = 1.0 / HBARC**3
    if T <= 1e-5:
        mu_a = abs(mu)
        sgn = 1.0 if mu >= 0.0 else -1.0
        if mu_a <= m:
            return 0.0, 0.0, 0.0, 0.0
        if m <= 0.0:
            n = sgn * (g / (6.0 * np.pi**2)) * mu_a**3 * conv
            P = (g / (24.0 * np.pi**2)) * mu_a**4 * conv
            eps = 3.0 * P
            return float(P), float(n), 0.0, float(eps)
        pF = np.sqrt(mu_a**2 - m**2)
        n = sgn * (g / (6.0 * np.pi**2)) * pF**3 * conv
        P = (g / (48.0 * np.pi**2)) * (pF * mu_a * (2.0 * pF**2 - 3.0 * m**2) + 3.0 * m**4 * np.arcsinh(pF / m)) * conv
        eps = mu * n - P
        return float(P), float(n), 0.0, float(eps)

    if m == 0.0:
        # Exact closed-form for massless Dirac (g=2) or Weyl (g=1) fermion + antiparticle!
        eta = mu / T
        # P = (g / 2) * [ 7 pi^2 / 180 T^4 + 1/6 mu^2 T^2 + 1/(12 pi^2) mu^4 ]
        h = 0.5 * g
        P = h * ((7.0 * np.pi**2 / 180.0) * T**4 + (1.0 / 6.0) * mu**2 * T**2 + (1.0 / (12.0 * np.pi**2)) * mu**4) * conv
        n = h * ((1.0 / 3.0) * mu * T**2 + (1.0 / (3.0 * np.pi**2)) * mu**3) * conv
        s = h * ((7.0 * np.pi**2 / 45.0) * T**3 + (1.0 / 3.0) * mu**2 * T) * conv
        eps = 3.0 * P
        return float(P), float(n), float(s), float(eps)

    p, w = _pgrid_lep(T, abs(mu), m)
    E = np.sqrt(p**2 + m**2)
    xp = (E - mu) / T
    xa = (E + mu) / T
    def lp(x):
        return np.where(x > -30.0, np.log1p(np.exp(-np.clip(x, -30.0, 500.0))), -x + np.log1p(np.exp(np.clip(x, -500.0, -30.0))))
    def fd(x):
        return np.where(x > 40.0, np.exp(-np.clip(x, 40.0, 500.0)),
               np.where(x < -40.0, 1.0 - np.exp(np.clip(x, -500.0, -40.0)), 1.0 / (1.0 + np.exp(np.clip(x, -40.0, 40.0)))))
    pref = (g / (2.0 * np.pi**2)) * conv
    P = pref * T * np.sum(w * p**2 * (lp(xp) + lp(xa)))
    fp = fd(xp); fa = fd(xa)
    n = pref * np.sum(w * p**2 * (fp - fa))
    eps = pref * np.sum(w * p**2 * E * (fp + fa))
    s = (eps + P - mu * n) / T
    return float(P), float(n), float(s), float(eps)

def solve_mu_for_n(T, n_target, m, g=2.0):
    """Invert n(T, mu, m) = n_target for mu (MeV)."""
    if abs(n_target) < 1e-18:
        return 0.0
    if T <= 1e-5:
        sgn = 1.0 if n_target >= 0.0 else -1.0
        pF = (6.0 * np.pi**2 * abs(n_target) * HBARC**3 / g)**(1.0 / 3.0)
        return sgn * np.sqrt(pF**2 + m**2)
    sgn = 1.0 if n_target >= 0.0 else -1.0
    nt = abs(n_target)
    pF_est = (6.0 * np.pi**2 * nt * HBARC**3 / g)**(1.0 / 3.0)
    mu_hi = max(np.sqrt(pF_est**2 + m**2) * 1.5 + 5.0 * T, m + 50.0)
    while fermion_thermo(T, mu_hi, m, g)[1] < nt:
        mu_hi *= 1.8
    mu_sol = brentq(lambda mu: fermion_thermo(T, mu, m, g)[1] - nt, 0.0, mu_hi, xtol=1e-11, rtol=1e-12)
    return sgn * mu_sol

def photon_thermo(T):
    """Exact blackbody photon gas (g=2). Returns (P, s, eps) in (MeV/fm^3, fm^-3, MeV/fm^3)."""
    conv = 1.0 / HBARC**3
    P = (np.pi**2 / 45.0) * T**4 * conv
    s = (4.0 * np.pi**2 / 45.0) * T**3 * conv
    eps = 3.0 * P
    return float(P), float(s), float(eps)

def helmholtz_electron_photon(n_e, T):
    """Exact Helmholtz free energy F_eg = eps - T s, P, s, eps, mu_e for e+- + photons at fixed (n_e, T)."""
    mu_e = solve_mu_for_n(T, n_e, ME, g=2.0)
    Pe, ne, se, ee = fermion_thermo(T, mu_e, ME, g=2.0)
    Pg, sg, eg = photon_thermo(T)
    P = Pe + Pg; s = se + sg; eps = ee + eg
    F = eps - T * s
    return dict(F=F, P=P, s=s, eps=eps, mu_e=mu_e, n_e=ne)

def neutrino_thermo(T, mu_nu):
    """Single flavor electron neutrino + antineutrino (Weyl, g=1)."""
    return fermion_thermo(T, mu_nu, 0.0, g=1.0)
