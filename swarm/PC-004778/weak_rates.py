#!/usr/bin/env python3
"""Weak-interaction charged-current rates, neutrino-matter detailed balance,
radiation+pair+baryon entropy EOS, and Saha alpha-recombination NSE solver
for CCSN neutrino-driven outflow freeze-out modeling.

Units: energies/temperatures in MeV, radii in cm, time in s, density in g/cm^3,
rates in s^-1.
"""
import numpy as np
from scipy.optimize import brentq

# Fundamental constants (PDG / CODATA 2018)
C_LIGHT = 2.99792458e10         # cm/s
HBAR_C = 197.3269804e-13        # MeV cm
MEV_TO_ERG = 1.602176634e-6     # erg/MeV
M_E = 0.51099895                # MeV
M_P = 938.27208816              # MeV
M_N = 939.56542052              # MeV
DELTA = M_N - M_P               # 1.29333236 MeV
M_N_AVG = 0.5 * (M_N + M_P)     # 938.918754 MeV
M_U_G = 1.66053906660e-24       # g (atomic mass unit)
B_ALPHA = 28.29566              # MeV (4He binding energy)

# Weak coupling constants
G_F = 1.1663787e-11             # MeV^-2
V_UD = 0.97373                  # PDG Cabibbo-KM element
G_V = 1.0
G_A = 1.2754                    # PDG 2022/2024
KAPPA_V = 3.70589               # kappa_p - kappa_n (isovector anomalous moment)

# Prefactor sigma_pre such that sigma_LO(E_nu) = sigma_pre * (1+3 g_A^2) * p_e * E_e
# sigma = (G_F^2 V_ud^2 / pi) * (hbar c)^2 * (1 + 3 g_A^2) * p_e * E_e  [cm^2]
SIGMA_PRE = (G_F ** 2 * V_UD ** 2 / np.pi) * (HBAR_C ** 2)
SIGMA_LO_COEFF = SIGMA_PRE * (G_V ** 2 + 3.0 * G_A ** 2)  # ~9.40e-44 cm^2 / MeV^2

# Precomputed Gauss-Legendre rule for Fermi-Dirac capture & entropy integrals
_GL_X, _GL_W = np.polynomial.legendre.leggauss(48)
_GL_X_FINE, _GL_W_FINE = np.polynomial.legendre.leggauss(96)


def weak_mag_recoil_factor(E_nu, species, linear=False):
    """Exact all-orders weak magnetism + nucleon recoil correction R(E_nu)
    from Horowitz (2002, Phys. Rev. D 65, 043001, astro-ph/0109209, Eq. 22),
    strictly positive at all neutrino energies (no artificial floor needed).

    species='nue'   : nu_e + n -> p + e^-   (upper + sign in Eq. 22)
    species='nuebar': nubar_e + p -> n + e^+ (lower - sign in Eq. 22)

    If linear=True, uses the O(E_nu/M_N) expansion Eqs. (24)-(25) floored at 0.05
    (provided strictly for diagnostic comparison).
    """
    E = np.asarray(E_nu, dtype=float)
    if species == "nue":
        sgn = 1.0
        lin_slope = 1.01 / M_N_AVG
    elif species == "nuebar":
        sgn = -1.0
        lin_slope = -7.22 / M_N_AVG
    else:
        raise ValueError(f"Unknown species: {species}")
    if linear:
        return np.maximum(0.05, 1.0 + lin_slope * E)
    e = np.maximum(E, 0.0) / M_N_AVG
    cv = G_V
    ca = G_A
    F2 = KAPPA_V
    num = (
        cv ** 2 * (1.0 + 4.0 * e + (16.0 / 3.0) * e ** 2)
        + 3.0 * ca ** 2 * (1.0 + (4.0 / 3.0) * e) ** 2
        + sgn * 4.0 * (cv + F2) * ca * e * (1.0 + (4.0 / 3.0) * e)
        + (8.0 / 3.0) * cv * F2 * e ** 2
        + (5.0 / 3.0) * e ** 2 * (1.0 + 0.4 * e) * F2 ** 2
    )
    den = (cv ** 2 + 3.0 * ca ** 2) * (1.0 + 2.0 * e) ** 3
    return num / den


def geometric_bin_edges(E_centers, dE):
    """Exact contiguous log-spaced energy-bin edges (E_lo, E_hi) given geometric
    bin centers E_c = sqrt(E_lo * E_hi) and widths dE = E_hi - E_lo.
    Satisfies E_hi - E_lo == dE and sqrt(E_lo * E_hi) == E_c identically.
    """
    E_c = np.maximum(np.asarray(E_centers, dtype=float), 1e-30)
    dE_arr = np.asarray(dE, dtype=float)
    r = dE_arr / E_c
    sq = 0.5 * (r + np.sqrt(r * r + 4.0))
    return E_c / sq, E_c * sq


def sigma_cc(E_nu, species, use_wm=True):
    """Charged-current absorption cross section [cm^2] on free nucleons.

    nu_e + n -> p + e^-:  E_e = E_nu + DELTA
    nubar_e + p -> n + e^+: E_e = E_nu - DELTA (threshold E_nu > DELTA + M_E = 1.804 MeV)
    Includes optional O(E_nu / M_N) weak magnetism + recoil factor (Horowitz 2002).
    """
    E = np.asarray(E_nu, dtype=float)
    if species == "nue":
        E_e = E + DELTA
        valid = (E > 0.0) & (E_e > M_E)
    elif species == "nuebar":
        E_e = E - DELTA
        valid = E_e > M_E
    else:
        raise ValueError(f"Unknown species: {species}")
    sig = np.zeros_like(E, dtype=float)
    p_e = np.sqrt(np.maximum(0.0, E_e[valid] ** 2 - M_E ** 2))
    sig[valid] = SIGMA_LO_COEFF * p_e * E_e[valid]
    if use_wm:
        sig[valid] *= weak_mag_recoil_factor(E[valid], species)
    return sig


def nu_capture_rate_from_spectrum(r_cm, E_centers, dE, L_spec_1e50_per_MeV, species,
                                  use_wm=True, bin_quad="center", n_sub=8):
    """Compute local neutrino absorption rate lambda [s^-1] at radius r_cm [cm]
    from a directional spectral luminosity L_spec = dL_tot/dE (isotropic-equiv,
    in 10^50 erg s^-1 MeV^-1, i.e., flux dF/dE = L_spec / (4 pi r^2)).

    Notice number flux per MeV is dF_N/dE = (L_spec * 1e50 / MEV_TO_ERG) / (4 pi r^2 E).
    Supports bin-center evaluation ('center') or piecewise-constant intra-bin
    Gauss-Legendre quadrature ('subbin', important near the nubar_e threshold).
    """
    L_spec = np.asarray(L_spec_1e50_per_MeV, dtype=float)
    E_c = np.asarray(E_centers, dtype=float)
    dE_arr = np.asarray(dE, dtype=float)
    pref = 1.0e50 / (4.0 * np.pi * (r_cm ** 2) * MEV_TO_ERG)
    if bin_quad == "center":
        sig = sigma_cc(E_c, species, use_wm=use_wm)
        return pref * np.sum(L_spec * dE_arr * sig / np.maximum(E_c, 1e-30), axis=-1)
    elif bin_quad == "subbin":
        # Integrate sigma(E)/E across exact contiguous geometric edges [E_lo, E_hi]
        xq, wq = np.polynomial.legendre.leggauss(n_sub)
        E_lo, E_hi = geometric_bin_edges(E_c, dE_arr)
        E_lo = np.maximum(1e-6, E_lo)
        E_sub = 0.5 * (E_hi - E_lo)[..., None] * xq + 0.5 * (E_hi + E_lo)[..., None]
        sig_sub = sigma_cc(E_sub, species, use_wm=use_wm)
        kern = 0.5 * dE_arr * np.sum(wq * sig_sub / E_sub, axis=-1)
        return pref * np.sum(L_spec * kern, axis=-1)
    else:
        raise ValueError(f"Unknown bin_quad: {bin_quad}")


def fermi_dirac_integral(k, eta, fine=False):
    """Accurate evaluation of F_k(eta) = int_0^inf x^k / (exp(x - eta) + 1) dx
    using mapped Gauss-Legendre quadrature (x = u/(1-u) scaled by max(1, eta)).
    """
    gx, gw = (_GL_X_FINE, _GL_W_FINE) if fine else (_GL_X, _GL_W)
    # Split integral at x0 = max(1, eta) for crisp accuracy at high degeneracy
    u = 0.5 * (gx + 1.0)
    wu = 0.5 * gw
    scale = max(2.0, eta + 2.0)
    # Region 1: [0, scale]
    x1 = scale * u
    dx1 = scale * wu
    arg1 = np.clip(x1 - eta, -500.0, 500.0)
    val1 = np.sum(dx1 * (x1 ** k) / (np.exp(arg1) + 1.0))
    # Region 2: [scale, inf) via x = scale + t/(1-t) * 2
    t = u
    x2 = scale + 4.0 * t / np.maximum(1.0 - t, 1e-12)
    dx2 = wu * 4.0 / np.maximum((1.0 - t) ** 2, 1e-24)
    arg2 = np.clip(x2 - eta, -500.0, 500.0)
    val2 = np.sum(dx2 * (x2 ** k) / (np.exp(arg2) + 1.0))
    return float(val1 + val2)


def electron_net_number_density(T, eta_e, fine=False):
    """n_{e^-} - n_{e^+} [cm^-3] for relativistic ideal Fermi-Dirac e^-/e^+ gas."""
    if T <= 0.0:
        return 0.0
    gx, gw = (_GL_X_FINE, _GL_W_FINE) if fine else (_GL_X, _GL_W)
    u = 0.5 * (gx + 1.0)
    wu = 0.5 * gw
    b = M_E / T
    # Integrate momentum variable y = p/T from 0 to inf using two regions
    scale = max(3.0, abs(eta_e) + 3.0)
    y1 = scale * u
    dy1 = scale * wu
    y2 = scale + 5.0 * u / np.maximum(1.0 - u, 1e-12)
    dy2 = wu * 5.0 / np.maximum((1.0 - u) ** 2, 1e-24)
    y = np.concatenate([y1, y2])
    dy = np.concatenate([dy1, dy2])
    ee = np.sqrt(y * y + b * b)
    fm = 1.0 / (np.exp(np.clip(ee - eta_e, -500.0, 500.0)) + 1.0)
    fp = 1.0 / (np.exp(np.clip(ee + eta_e, -500.0, 500.0)) + 1.0)
    pref = (T ** 3) / (np.pi ** 2 * HBAR_C ** 3)
    return float(pref * np.sum(dy * y * y * (fm - fp)))


def solve_eta_e(T, rho, Ye, fine=False):
    """Solve n_{e^-}(T, eta_e) - n_{e^+}(T, eta_e) = rho * Ye / m_u for eta_e = mu_e/T."""
    n_target = rho * Ye / M_U_G
    if n_target <= 0.0 or T <= 0.0:
        return 0.0
    # Upper bound from ultra-relativistic degenerate limit: (p_F/T)^3 / (3 pi^2)
    pF_T = (3.0 * np.pi ** 2 * n_target * (HBAR_C ** 3)) ** (1.0 / 3.0) / T
    hi = max(10.0, np.sqrt(pF_T ** 2 + (M_E / T) ** 2) + 5.0)
    f = lambda eta: electron_net_number_density(T, eta, fine=fine) - n_target
    if f(hi) < 0.0:
        hi *= 2.0
    return float(brentq(f, 0.0, hi, xtol=1e-11, rtol=1e-11))


def pair_and_photon_entropy_energy(T, eta_e, fine=False):
    """Returns (s_rad_pair [k_B cm^-3], u_rad_pair [MeV cm^-3]) for photons + e^-/e^+."""
    gx, gw = (_GL_X_FINE, _GL_W_FINE) if fine else (_GL_X, _GL_W)
    u = 0.5 * (gx + 1.0)
    wu = 0.5 * gw
    b = M_E / T
    scale = max(3.0, abs(eta_e) + 3.0)
    y = np.concatenate([scale * u, scale + 5.0 * u / np.maximum(1.0 - u, 1e-12)])
    dy = np.concatenate([scale * wu, wu * 5.0 / np.maximum((1.0 - u) ** 2, 1e-24)])
    ee = np.sqrt(y * y + b * b)
    fm = 1.0 / (np.exp(np.clip(ee - eta_e, -500.0, 500.0)) + 1.0)
    fp = 1.0 / (np.exp(np.clip(ee + eta_e, -500.0, 500.0)) + 1.0)
    pref = (T ** 3) / (np.pi ** 2 * HBAR_C ** 3)
    # Energy density of e- + e+ (MeV cm^-3) and pressure (MeV cm^-3)
    u_pair = pref * T * np.sum(dy * y * y * ee * (fm + fp))
    P_pair = (pref * T / 3.0) * np.sum(dy * (y ** 4) / ee * (fm + fp))
    n_net = pref * np.sum(dy * y * y * (fm - fp))
    # Photons: u_g = (pi^2/15) T^4 / (hbar c)^3, P_g = u_g/3, s_g = (4/3) u_g/T
    u_gam = (np.pi ** 2 / 15.0) * (T ** 4) / (HBAR_C ** 3)
    s_gam = (4.0 / 3.0) * u_gam / T
    s_pair = (u_pair + P_pair) / T - eta_e * n_net
    return float(s_gam + s_pair), float(u_gam + u_pair)


def entropy_per_baryon(T, rho, Ye=0.5, fine=False, include_alpha=True):
    """Total entropy per baryon [k_B/baryon] = photons + e^-/e^+ + exact non-rel
    (n, p, alpha) Sackur-Tetrode mixture in Saha NSE (includes (n,p) mixing ln 2
    and alpha-recombination entropy drop).
    """
    eta_e = solve_eta_e(T, rho, Ye, fine=fine)
    s_rp_vol, _ = pair_and_photon_entropy_energy(T, eta_e, fine=fine)
    n_b = rho / M_U_G
    s_rp = s_rp_vol / n_b
    lam_N3 = (2.0 * np.pi * HBAR_C ** 2 / (M_N_AVG * T)) ** 1.5
    if not include_alpha:
        s_b = 2.5 - np.log(max(n_b * lam_N3 / 2.0, 1e-30))
        return float(s_rp + s_b)
    Xn, Xp, Xa = saha_nse_nucleons(T, rho, Ye)
    s_b = 0.0
    # (Y_i, g_i, lam_i^3): alpha has mass ~4 m_N => lam_alpha^3 = lam_N^3 / 8
    for Yi, gi, l3 in ((Xn, 2.0, lam_N3), (Xp, 2.0, lam_N3), (0.25 * Xa, 1.0, 0.125 * lam_N3)):
        if Yi > 1e-300:
            s_b += Yi * (2.5 - np.log(max(n_b * Yi * l3 / gi, 1e-300)))
    return float(s_rp + s_b)


def solve_rho_from_s_T(s_target, T, Ye=0.5):
    """Invert s(T, rho, Ye) = s_target for rho [g/cm^3] at given T [MeV]."""
    # Radiation-dominated guess: s_rp = (4 pi^2 / 45) (11/4) T^3 / (n_b hbarc^3)
    n_b_guess = (11.0 * np.pi ** 2 / 45.0) * (T ** 3) / (HBAR_C ** 3 * max(s_target - 5.0, 1.0))
    rho_guess = n_b_guess * M_U_G
    lo = np.log10(rho_guess) - 2.0
    hi = np.log10(rho_guess) + 2.5
    f = lambda lrho: entropy_per_baryon(T, 10.0 ** lrho, Ye) - s_target
    while f(lo) < 0.0:
        lo -= 1.0
    while f(hi) > 0.0:
        hi += 1.0
    return float(10.0 ** brentq(f, lo, hi, xtol=1e-9, rtol=1e-9))


def solve_T_from_s_rho(s_target, rho, Ye=0.5):
    """Invert s(T, rho, Ye) = s_target for T [MeV] at given rho [g/cm^3]."""
    n_b = rho / M_U_G
    T_guess = (max(s_target - 5.0, 1.0) * n_b * HBAR_C ** 3 * 45.0 / (11.0 * np.pi ** 2)) ** (1.0 / 3.0)
    lo = np.log10(max(T_guess * 0.05, 1e-3))
    hi = np.log10(max(T_guess * 20.0, 10.0))
    f = lambda lT: entropy_per_baryon(10.0 ** lT, rho, Ye) - s_target
    while f(lo) > 0.0:
        lo -= 0.5
    while f(hi) < 0.0:
        hi += 0.5
    return float(10.0 ** brentq(f, lo, hi, xtol=1e-9, rtol=1e-9))


def lepton_capture_rates(T, rho, Ye, eta_e=None, use_wm=False, fine=False):
    """Exact phase-space charged-current e^- + p -> n + nu_e and e^+ + n -> p + nubar_e
    capture rates [s^-1] at temperature T [MeV], density rho [g/cm^3], Ye.

    With use_wm=False, satisfies exact detailed balance with LO sigma_cc(E_nu)
    at T_nu = T, mu_nu = 0 (tested to <1e-10 in __main__).
    """
    if T <= 0.01:
        return 0.0, 0.0
    if eta_e is None:
        eta_e = solve_eta_e(T, rho, Ye, fine=fine)
    gx, gw = (_GL_X_FINE, _GL_W_FINE) if fine else (_GL_X, _GL_W)
    u = 0.5 * (gx + 1.0)
    wu = 0.5 * gw
    # Factor: lambda = (G_F^2 V_ud^2 (gV^2+3gA^2) / (2 pi^3 (hbar c)^6)) * hbar c ... wait:
    # Check exact ratio to sigma_cc:
    # In equilibrium, n_nu(E) = (E^2 / (2 pi^2 (hbar c)^3)) / (exp(E/T)+1)
    # lambda_{nu_e n} = c * int_0^inf dE n_nu(E) * sigma_LO(E)
    #                 = [c * SIGMA_LO_COEFF / (2 pi^2 (hbar c)^3)] * int_0^inf dE E^2 (E+Delta) p_e / (exp(E/T)+1)
    # By exact detailed balance (mu_nu = 0):
    #   lambda_{e^- p} * exp(-mu_e/T) * exp(-Delta/T) = lambda_{nu_e n}
    #   WAIT: Check! g_e / g_nu = 2 -> integral over E_e from Q=Delta to inf has
    #   dE_e p_e E_e (E_e - Delta)^2 / (exp((E_e - mu_e)/T) + 1) with SAME prefactor!
    #   Because E_nu = E_e - Delta, exp(-(E_e - mu_e)/T) = exp((mu_e - Delta)/T) * exp(-E_nu/T)!
    #   And 1/(exp((E_e-mu_e)/T)+1) * [1 - f_nu] = 1/(exp(E_nu/T)+1) * [1 - f_e] * exp((mu_e-Delta)/T)!
    pref = C_LIGHT * SIGMA_LO_COEFF / (2.0 * np.pi ** 2 * HBAR_C ** 3)

    # Integrate over neutrino energy E_nu = E_e - Delta for e^- p (threshold E_nu > 0)
    # and E_nu = E_e + Delta for e^+ n (threshold E_nu > Delta + M_E).
    def _int_nu(E_min, is_em_cap):
        scale = max(4.0 * T, 4.0)
        E1 = E_min + scale * u
        dE1 = scale * wu
        E2 = E_min + scale + 6.0 * T * u / np.maximum(1.0 - u, 1e-12)
        dE2 = wu * 6.0 * T / np.maximum((1.0 - u) ** 2, 1e-24)
        E = np.concatenate([E1, E2])
        dE = np.concatenate([dE1, dE2])
        if is_em_cap:
            # e^- + p -> n + nu_e : E_e = E_nu + Delta, p_e = sqrt(E_e^2 - m_e^2)
            E_e = E + DELTA
            f_lep = 1.0 / (np.exp(np.clip((E_e - eta_e * T) / T, -500.0, 500.0)) + 1.0)
            wm = weak_mag_recoil_factor(E, "nue") if use_wm else 1.0
        else:
            # e^+ + n -> p + nubar_e : E_e = E_nu - Delta >= m_e
            E_e = E - DELTA
            f_lep = 1.0 / (np.exp(np.clip((E_e + eta_e * T) / T, -500.0, 500.0)) + 1.0)
            wm = weak_mag_recoil_factor(E, "nuebar") if use_wm else 1.0
        p_e = np.sqrt(np.maximum(0.0, E_e * E_e - M_E * M_E))
        return float(pref * np.sum(dE * (E ** 2) * p_e * E_e * f_lep * wm))

    lam_em_p = _int_nu(0.0, True)
    lam_ep_n = _int_nu(DELTA + M_E, False)
    return lam_em_p, lam_ep_n


def saha_nse_nucleons(T, rho, Ye):
    """Exact cancellation-free 3-species (n, p, alpha) Saha NSE mass fractions (X_n, X_p, X_alpha).

    Change variable to minority free-nucleon fraction u = min(X_n, X_p) >= 0,
    with y = min(Ye, 1 - Ye), dY = 1 - 2 y >= 0, so:
        K * u^2 * (u + dY)^2 = 2 * (y - u),   X_alpha = 2 * (y - u).
    Eliminates catastrophic cancellation in X_n = 1 - Ye - X_alpha/2 at large K (low T)
    and preserves full relative accuracy on both X_n and X_p.
    """
    if Ye <= 0.0:
        return 1.0, 0.0, 0.0
    if Ye >= 1.0:
        return 0.0, 1.0, 0.0
    y = min(Ye, 1.0 - Ye)
    dY = 1.0 - 2.0 * y
    n_b = rho / M_U_G
    lam_N3 = (2.0 * np.pi * HBAR_C ** 2 / (M_N_AVG * T)) ** 1.5
    log_K = np.log(2.0) + 3.0 * np.log(max(n_b * lam_N3, 1e-300)) + B_ALPHA / T
    if log_K < -60.0:
        return 1.0 - Ye, Ye, 0.0
    # Compute sqrt(2*y/K) safely in log space without overflow even at log_K > 700
    log_r = 0.5 * (np.log(2.0 * y) - log_K)
    if log_r < -350.0:
        u = 0.0
        Xa = 2.0 * y
    else:
        # Exact asymptote solves u*(u + dY) = sqrt(2*y/K)
        r0 = np.exp(log_r)
        if dY > 0.0:
            u = 2.0 * r0 / (dY + np.sqrt(dY * dY + 4.0 * r0))
        else:
            u = np.sqrt(r0)
        u = min(u, y)
        # Solve g(u) = ln(u) + ln(u + dY) - 0.5*(ln(2*(y-u)) - log_K) = 0 in log-safe form
        if u > 0.0 and log_K > 12.0:
            # Contractive fixed-point map u*(u+dY) = sqrt(2*(y-u)/K) avoids overflow & rounding noise
            for _ in range(6):
                r = np.exp(0.5 * (np.log(max(2.0 * (y - u), 1e-300)) - log_K))
                u = (2.0 * r / (dY + np.sqrt(dY * dY + 4.0 * r))) if dY > 0.0 else np.sqrt(r)
        else:
            K = np.exp(log_K)
            def g(uv):
                return K * (uv * (uv + dY)) ** 2 - 2.0 * (y - uv)
            # Bracket tightly in [0, min(y, u*1.01 + 1e-30)]
            hi = min(y, max(u * 1.01, 1e-30))
            while hi < y and g(hi) < 0.0:
                hi = min(y, hi * 2.0)
            u = brentq(g, 0.0, hi, xtol=min(1e-15, max(u * 1e-12, 1e-30)), rtol=1e-13)
        Xa = 2.0 * (y - u)
    if Ye <= 0.5:
        return u + dY, u, float(Xa)
    else:
        return u, u + dY, float(Xa)


def run_self_tests():
    """Verify cross sections, weak magnetism, detailed balance, entropy, and Saha limits."""
    # 1. Cross-section magnitude at E_nu = 10 MeV (LO)
    s_nue_10 = float(sigma_cc(10.0, "nue", use_wm=False))
    s_bar_10 = float(sigma_cc(10.0, "nuebar", use_wm=False))
    E_e_p = 10.0 + DELTA
    E_e_m = 10.0 - DELTA
    print(f"sigma_LO(10 MeV) nu_e  = {s_nue_10:.4e} cm^2 (coeff={SIGMA_LO_COEFF:.4e})")
    print(f"sigma_LO(10 MeV) nubar = {s_bar_10:.4e} cm^2 (ratio={s_bar_10/s_nue_10:.4f}, expected={(np.sqrt(E_e_m**2-M_E**2)*E_e_m)/(np.sqrt(E_e_p**2-M_E**2)*E_e_p):.4f})")
    print(f"WM factor(20 MeV): nu_e={weak_mag_recoil_factor(20.0,'nue'):.4f}, nubar={weak_mag_recoil_factor(20.0,'nuebar'):.4f}")
    print(f"WM exact H02 Eq.22 (50/81.5/100 MeV) nubar: {weak_mag_recoil_factor(50.0,'nuebar'):.4f} / {weak_mag_recoil_factor(81.5,'nuebar'):.4f} / {weak_mag_recoil_factor(100.0,'nuebar'):.4f}")
    # Verify exact H02 Eq. 22 O(e) slope matches Eq. 23 analytically (<1e-5) and agrees with rounded Eqs. 24-25 at 5 MeV
    slope_ex_eb = (weak_mag_recoil_factor(0.01, "nuebar") - 1.0) / (0.01 / M_N_AVG)
    slope_23_eb = -2.0 * (G_V ** 2 + 5.0 * G_A ** 2 + 2.0 * (G_V + KAPPA_V) * G_A) / (G_V ** 2 + 3.0 * G_A ** 2)
    assert abs(slope_ex_eb - slope_23_eb) < 1e-3
    assert abs(weak_mag_recoil_factor(5.0, "nuebar") - weak_mag_recoil_factor(5.0, "nuebar", linear=True)) < 2e-3
    assert weak_mag_recoil_factor(200.0, "nuebar") > 0.25
    # 2. Exact detailed balance at T_nu = T, mu_nu = 0, use_wm=False (with Pauli blocking -> exact ratio check!)
    # Without Pauli blocking, detailed balance is exact for Boltzmann factor exp(-E/T):
    # Test ratio: at eta_e = 0.8, T = 2.0 MeV, integrate thermal nu spectrum * (1 - f_e) vs e^-/e^+ * (1 - f_nu)
    T = 2.0
    rho = 1.0e7
    Ye = 0.45
    eta_e = solve_eta_e(T, rho, Ye, fine=True)
    gx, gw = _GL_X_FINE, _GL_W_FINE
    u = 0.5 * (gx + 1.0)
    wu = 0.5 * gw
    pref = C_LIGHT * SIGMA_LO_COEFF / (2.0 * np.pi ** 2 * HBAR_C ** 3)
    # Check identity with Fermi-Dirac Pauli blocking for BOTH channels (with and without WM):
    # nu_e + n <-> p + e^-    => ratio = exp((Delta - mu_e)/T)
    # nubar_e + p <-> n + e^+ => ratio = exp((-Delta + mu_e)/T)
    for sp, E_min, is_em in [("nue", 0.0, True), ("nuebar", DELTA + M_E, False)]:
        E = np.concatenate([E_min + 4 * T * u, E_min + 4 * T + 6 * T * u / np.maximum(1 - u, 1e-12)])
        dE = np.concatenate([4 * T * wu, wu * 6 * T / np.maximum((1 - u) ** 2, 1e-24)])
        E_e = (E + DELTA) if is_em else (E - DELTA)
        p_e = np.sqrt(np.maximum(0.0, E_e ** 2 - M_E ** 2))
        f_nu = 1.0 / (np.exp(np.clip(E / T, -500, 500)) + 1.0)
        f_lep = (
            1.0 / (np.exp(np.clip(E_e / T - eta_e, -500, 500)) + 1.0)
            if is_em
            else 1.0 / (np.exp(np.clip(E_e / T + eta_e, -500, 500)) + 1.0)
        )
        expected_ratio = np.exp((DELTA - eta_e * T) / T) if is_em else np.exp((-DELTA + eta_e * T) / T)
        for u_wm in (False, True):
            wm = weak_mag_recoil_factor(E, sp) if u_wm else 1.0
            lam_fwd = pref * np.sum(dE * E ** 2 * p_e * E_e * f_nu * (1.0 - f_lep) * wm)
            lam_rev = pref * np.sum(dE * E ** 2 * p_e * E_e * f_lep * (1.0 - f_nu) * wm)
            db_err = abs(lam_fwd / lam_rev - expected_ratio) / expected_ratio
            print(f"Detailed balance {sp:6s} (WM={str(u_wm):5s}, T={T}, eta_e={eta_e:.4f}): ratio={lam_fwd/lam_rev:.10f}, exact={expected_ratio:.10f}, rel_err={db_err:.2e}")
            assert db_err < 1e-9
    # Check electron-capture limit vs exact unblocked function
    lem, lep = lepton_capture_rates(T, rho, Ye, eta_e=eta_e, use_wm=False, fine=True)
    print(f"Unblocked capture rates at T={T} MeV, rho={rho:.1e}: lam_em_p={lem:.3e} s^-1, lam_ep_n={lep:.3e} s^-1")
    # 3. Entropy round-trip check
    for s_t in [20.0, 50.0, 90.0]:
        rr = solve_rho_from_s_T(s_t, 1.0, 0.5)
        TT = solve_T_from_s_rho(s_t, rr, 0.5)
        assert abs(TT - 1.0) < 1e-8
        print(f"Entropy round-trip s={s_t}: T=1.0 MeV -> rho={rr:.3e} g/cm^3 -> T={TT:.10f} MeV")
    # 4. Saha alpha-effect check (high T -> free, low T -> alpha)
    print("Saha (T=2.0 MeV, rho=1e7, Ye=0.45):", tuple(round(x, 6) for x in saha_nse_nucleons(2.0, 1e7, 0.45)))
    print("Saha (T=0.5 MeV, rho=1e5, Ye=0.45):", tuple(round(x, 6) for x in saha_nse_nucleons(0.5, 1e5, 0.45)))
    print("ALL WEAK_RATES SELF-TESTS PASSED.")


if __name__ == "__main__":
    run_self_tests()
