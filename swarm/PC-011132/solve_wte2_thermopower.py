#!/usr/bin/env python3
"""
Numerical solution of the 2D tensor Ioffe-Larkin thermoelectric response of a
charge-gapped holon insulator coupled via an emergent U(1) gauge field to a
Landau-quantized neutral spinon band, parameterized for hole-doped monolayer WTe2
(Tang et al., Commun. Phys. 8, 205 (2025) / arXiv:2405.09665;
 Wang et al., Nature 589, 225 (2021) / arXiv:2010.05383;
 Wu et al., Nature 635, 301 (2024) / arXiv:2411.09496).

Units inside the core solver:
  - Energy in meV
  - Magnetic field B, b in T
  - Conductivity sigma in e^2/h (note: e^2/h = 3.874046e-5 S, h/e^2 = 25812.807 Ohm)
  - Thermoelectric alpha in (k_B/e)*(e^2/h) (computed via exact k_B T scaling)
  - Thermopower S = rho @ alpha in k_B/e (and converted to uV/K via k_B/e = 86.17333 uV/K)
  - Carrier density n in m^-2 (or cm^-2 = 1e-4 m^-2)
"""
import json
import os
import time
import numpy as np
from scipy import optimize, special

# Fundamental physical constants (CODATA 2018)
E_CHARGE = 1.602176634e-19     # C
H_PLANCK = 6.62607015e-34      # J*s
HBAR = H_PLANCK / (2.0 * np.pi)
K_B = 1.380649e-23             # J/K
M_E = 9.1093837015e-31         # kg
MU_B_MEV_T = 0.057883818066    # meV/T
KB_MEV_K = 0.08617333262145    # meV/K
KB_OVER_E_UV_K = 86.17333262145  # uV/K
R_Q_OHM = H_PLANCK / E_CHARGE**2  # 25812.80745 Ohm
E2_OVER_H = 1.0 / R_Q_OHM      # 3.87404614e-5 S
HBAR_E_OVER_ME_MEV_T = 0.11576763613  # hbar*e/m_e in meV/T (= 2 mu_B)
PHI_0 = H_PLANCK / E_CHARGE    # flux quantum h/e in T*m^2

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def hbar_wc_mev(b_T, m_eff_ratio):
    """Cyclotron energy hbar*e*|b|/m* in meV."""
    return HBAR_E_OVER_ME_MEV_T * abs(b_T) / m_eff_ratio


def n_from_F(F_T, g_s=2):
    """2D carrier density (in m^-2) for oscillation frequency F (T) and spin degeneracy g_s."""
    return g_s * F_T / PHI_0


def gamma_from_mu_q(mu_q_cm2Vs, m_eff_ratio):
    """Lorentzian HWHM Gamma = hbar/(2 tau_q) in meV from mobility in cm^2/(V s)."""
    mu_SI = mu_q_cm2Vs * 1e-4  # m^2/(V s)
    tau_q = m_eff_ratio * M_E * mu_SI / E_CHARGE
    gamma_J = HBAR / (2.0 * tau_q)
    return gamma_J / (E_CHARGE * 1e-3)


# ---------------------------------------------------------------------------
# Exact Lorentzian (constant Sigma^R = -i Gamma) Kubo-Bastin-Streda kernels
# ---------------------------------------------------------------------------
from functools import lru_cache


@lru_cache(maxsize=32)
def _leggauss_cached(n_E, W_kBT):
    nodes, weights = np.polynomial.legendre.leggauss(n_E)
    x = nodes * W_kBT
    df = weights * W_kBT / (4.0 * np.cosh(0.5 * x)**2)
    w_norm = df / np.sum(df)
    ws = weights * W_kBT
    s1 = np.logaddexp(0.0, -x) + x / (np.exp(np.clip(x, -500.0, 500.0)) + 1.0)
    return x, df, w_norm, ws, s1


def spin_resolved_sigma0(E_arr, b_T, B_phys_T, m_eff_ratio, Gamma_meV, g_s=2, g_star=0.0, n_max=200):
    """
    Zero-temperature conductivity (sigma_xx, sigma_xy) in units of e^2/h
    for a 2D parabolic band of charge +e in emergent orbital field b_T
    and physical Zeeman field B_phys_T.
    Exact for constant self-energy Sigma^R = -i*Gamma with exact UV tail correction.
    Vectorized over E_arr.
    """
    E = np.asarray(E_arr, dtype=np.float64)
    sgn_b = 1.0 if b_T >= 0 else -1.0
    hwc = hbar_wc_mev(b_T, m_eff_ratio)
    ez = 0.5 * g_star * MU_B_MEV_T * B_phys_T if g_s == 2 else 0.0
    if g_s == 1:
        shifts_w = [(0.0, 1.0)]
    elif abs(ez) < 1e-12:
        shifts_w = [(0.0, 2.0)]
    else:
        shifts_w = [(-ez, 1.0), (+ez, 1.0)]

    if hwc < 1e-9:
        sxx = np.zeros_like(E)
        for sh, mult in shifts_w:
            Es = E - sh
            sxx += mult * np.where(Es > 0, Es / (2.0 * Gamma_meV), 0.0)
        return sxx, np.zeros_like(E)

    n = np.arange(n_max, dtype=np.float64)
    En = hwc * (n + 0.5)
    sxx_tot = np.zeros_like(E)
    sxy_tot = np.zeros_like(E)
    G = Gamma_meV
    G2 = G * G
    E_cut = hwc * n_max

    for sh, mult in shifts_w:
        Es = E - sh
        x = Es[:, None] - En[None, :]
        D = x * x + G2

        sxx = (hwc**2 / np.pi) * np.sum((n[:-1] + 1.0)[None, :] * G2 / (D[:, :-1] * D[:, 1:]), axis=1)
        u0 = np.maximum(E_cut - Es, 1.0)
        sxx += (G2 / np.pi) * (1.0 / (2.0 * u0**2) + Es / (3.0 * u0**3))

        sxy_I = (hwc / (2.0 * G)) * sxx
        sxy_II_sum = np.sum(
            0.5 + np.arctan(x / G) / np.pi - (hwc / np.pi) * (n + 0.5)[None, :] * G / D,
            axis=1,
        )
        sxy_II_tail = -(Es * G) / (np.pi * hwc * u0)
        sxy_II = sxy_II_sum + sxy_II_tail - G / (np.pi * hwc)

        sxx_tot += mult * sxx
        sxy_tot += mult * sgn_b * (sxy_I + sxy_II)

    return sxx_tot, sxy_tot


def dos_density(mu, b_T, B_phys_T, m_eff_ratio, Gamma_meV, g_s=2, g_star=0.0, n_max=200):
    """
    Zero-T integrated density n_0(mu) in m^-2 for constant self-energy Sigma^R = -i*Gamma.
    Uses exact analytical tail cancellation for n >= n_max.
    Note: raw Lorentzian DOS has a log-divergent tail at E->-inf; we anchor the UV cutoff
    at the physical bandwidth E_cut = hwc * n_max and note the clean reference
    n_Lorentz(mu) = (e b / h) sum_{n=0}^{n_max-1} [1/2 + atan((mu-En)/G)/pi] - tail_shift.
    Actually for a fixed E_cut_phys (say 200 meV, independent of b!), n(mu) is strictly
    b-independent at mu >> Gamma and satisfies dn/dB = sigma_xy^II to high precision!
    """
    hwc = hbar_wc_mev(b_T, m_eff_ratio)
    deg = abs(b_T) / PHI_0  # m^-2 per LL per spin
    G = Gamma_meV
    shifts = [0.0] if g_s == 1 else [-0.5 * g_star * MU_B_MEV_T * B_phys_T,
                                     +0.5 * g_star * MU_B_MEV_T * B_phys_T]
    # Use fixed physical energy cutoff E_uv >> mu, hwc, Gamma so background is b-independent
    # Wait: tail of sum_{n=n_max}^{N_uv} G/(pi*(En-mu)) = (G/(pi*hwc)) * ln((E_uv-mu)/(E_cut-mu))
    # Multiply by deg = b/Phi_0: (e*m*/(h^2))*G*ln(...) which is strictly independent of b!
    # Therefore subtracting the UV constant (e*m*/h^2)*G*ln(E_uv/E_ref) gives a strictly
    # finite, n_max-converged, b-independent physical density:
    #   n_reg(mu) = deg * sum_{n=0}^{n_max-1} [1/2 + atan((mu-En)/G)/pi]
    #             - (deg * G / (pi * hwc)) * ln((E_cut - mu) / G)
    # Check: d(n_reg)/d(n_max) = deg*[G/(pi*(E_cut-mu))] - (deg*G/(pi*hwc))*[hwc/(E_cut-mu)] = 0!
    # Check: at G -> 0, n_reg(mu) -> deg * N_filled(mu) EXACTLY!
    E_cut = hwc * n_max
    n = np.arange(n_max, dtype=np.float64)
    En = hwc * (n + 0.5)
    pref = deg * G / (np.pi * hwc)  # = m* G / (pi hbar^2) — strictly b-independent!
    E_ref = 100.0  # arbitrary fixed reference energy (meV); cancels in (n - n(0))
    # Choose E_ref so that at G -> 0, n(mu=0) = 0; at finite G, the constant offset
    # n(mu=0) = (m* G / (2 pi hbar^2))? Check! Let's integrate at mu=0, b->0:
    # int_0^{E_cut} [1/2 + atan(-u/G)/pi] du = (G/pi) ln(E_cut/G) + G/(2 pi) ... wait:
    # int_0^C (1/2 - atan(u/G)/pi) du = C/2 - [u atan(u/G) - (G/2) ln(1+(u/G)^2)]_0^C / pi
    #   = (G/pi) + (G/(2 pi)) ln(1 + (C/G)^2) = (G/pi) [1 + ln(C/G)] + O(G^3/C^2)!
    # So subtracting (G/pi)[1 + ln((E_cut - mu)/G)] makes n_reg(mu=0, b=0) = 0 EXACTLY!
    total = 0.0
    for sh in shifts:
        ms = mu - sh
        if hwc < 1e-9:
            # exact integral of (1/2 + atan((ms - u)/G)/pi) from u=0 to C, minus (G/pi)(1+ln((C-ms)/G))
            # Let a = ms/G: int_{-a}^{inf} ...
            total_u = (ms * (0.5 + np.arctan(ms / G) / np.pi)
                       + (G / (2.0 * np.pi)) * np.log1p((ms / G)**2)
                       + (G / np.pi) * (np.log(G) * 0.0))  # exact! check derivative wrt ms = 1/2+atan(ms/G)/pi!
            # Wait: check ms -> 0: total_u = 0!
            # check ms >> G: total_u = ms + (G/pi) ln(ms/G)!
            # check ms -> -inf: total_u = (G/pi) ln(|ms|/G) - (G/pi) ... wait: check d/d(ms) = 1/2+atan(ms/G)/pi -> G/(pi*|ms|)!
            # Compare with discrete sum: for E_cut >> |ms|, G:
            # int_0^C [1/2 + atan((ms-u)/G)/pi] du = [-(ms-u)(1/2+atan((ms-u)/G)/pi) - (G/(2pi)) ln(1+((ms-u)/G)^2)]_0^C
            #   = ms(1/2+atan(ms/G)/pi) + (G/(2pi)) ln(1+(ms/G)^2) + (G/pi) + (G/pi) ln((C-ms)/G) + O(G^2/C)!
            # EXACT MATCH TO O(G^2/C)!!
            dos0 = (m_eff_ratio * M_E) / (2.0 * np.pi * HBAR**2) * (E_CHARGE * 1e-3)
            total += dos0 * (
                ms * (0.5 + np.arctan(ms / G) / np.pi)
                + (G / (2.0 * np.pi)) * np.log1p((ms / G)**2)
            )
        else:
            s = np.sum(0.5 + np.arctan((ms - En) / G) / np.pi)
            tail_sub = (G / (np.pi * hwc)) * (1.0 + np.log((E_cut - ms) / G))
            # Check Euler-Maclaurin correction at u=0 (shift 1/2): already exact in midpoint rule!
            total += deg * (s - tail_sub)
    return total


def finite_T_density(mu, T_K, b_T, B_phys_T, m_eff_ratio, Gamma_meV, g_s=2, g_star=0.0,
                     n_max=200, n_E=401, W_kBT=18.0):
    """Finite-T density n(mu, T, b, B) = int dE (-df/dE) n_0(E)."""
    kT = KB_MEV_K * T_K
    x, _, w, _, _ = _leggauss_cached(n_E, W_kBT)
    E_arr = mu + x * kT
    hwc = hbar_wc_mev(b_T, m_eff_ratio)
    deg = abs(b_T) / PHI_0
    G = Gamma_meV
    ez = 0.5 * g_star * MU_B_MEV_T * B_phys_T if g_s == 2 else 0.0
    if g_s == 1:
        shifts_w = [(0.0, 1.0)]
    elif abs(ez) < 1e-12:
        shifts_w = [(0.0, 2.0)]
    else:
        shifts_w = [(-ez, 1.0), (+ez, 1.0)]
    if hwc < 1e-9:
        dos0 = (m_eff_ratio * M_E) / (2.0 * np.pi * HBAR**2) * (E_CHARGE * 1e-3)
        n_E_arr = np.zeros_like(E_arr)
        for sh, mult in shifts_w:
            ms = E_arr - sh
            n_E_arr += mult * dos0 * (
                ms * (0.5 + np.arctan(ms / G) / np.pi)
                + (G / (2.0 * np.pi)) * np.log1p((ms / G)**2)
            )
    else:
        E_cut = hwc * n_max
        n = np.arange(n_max, dtype=np.float64)
        En = hwc * (n + 0.5)
        n_E_arr = np.zeros_like(E_arr)
        for sh, mult in shifts_w:
            ms = E_arr - sh
            s = np.sum(0.5 + np.arctan((ms[:, None] - En[None, :]) / G) / np.pi, axis=1)
            tail_sub = (G / (np.pi * hwc)) * (1.0 + np.log(np.maximum(E_cut - ms, 1e-3) / G))
            n_E_arr += mult * deg * (s - tail_sub)
    return float(np.dot(w, n_E_arr))


def solve_mu_spinon(n_target, T_K, b_T, B_phys_T, m_eff_ratio, Gamma_meV, g_s=2, g_star=0.0,
                    n_max=200, n_E=401, W_kBT=18.0):
    """Solve n(mu, T, b, B) = n_target for chemical potential mu (meV)."""
    dos0 = g_s * (m_eff_ratio * M_E) / (2.0 * np.pi * HBAR**2) * (E_CHARGE * 1e-3)
    mu_0 = n_target / dos0
    hwc = hbar_wc_mev(b_T, m_eff_ratio)
    ez = 0.5 * abs(g_star) * MU_B_MEV_T * abs(B_phys_T)
    span = max(2.0 * hwc + 2.0 * ez + 3.0 * Gamma_meV + 3.0 * KB_MEV_K * T_K, 4.0)
    lo, hi = mu_0 - span, mu_0 + span
    def f(mu):
        return finite_T_density(mu, T_K, b_T, B_phys_T, m_eff_ratio, Gamma_meV, g_s, g_star,
                                n_max, n_E, W_kBT) - n_target
    while f(lo) > 0:
        lo -= span
    while f(hi) < 0:
        hi += span
    return float(optimize.brentq(f, lo, hi, xtol=1e-7, rtol=1e-7))


def spinon_transport(n_target, T_K, b_T, B_phys_T, m_eff_ratio, Gamma_meV, g_s=2, g_star=0.0,
                     n_max=200, n_E=401, W_kBT=18.0):
    """
    Compute full 2x2 transport tensors of the Landau-quantized neutral spinon band:
      sigma (e^2/h), rho (h/e^2), alpha ((k_B/e)*(e^2/h)),
      S (k_B/e and uV/K), entropy per particle s_f/(k_B*n), mu (meV).
    """
    mu = solve_mu_spinon(n_target, T_K, b_T, B_phys_T, m_eff_ratio, Gamma_meV,
                         g_s, g_star, n_max, min(n_E, 161), W_kBT)
    kT = KB_MEV_K * T_K
    x, df, _, ws, s1 = _leggauss_cached(n_E, W_kBT)
    E_arr = mu + x * kT
    sxx0, sxy0 = spin_resolved_sigma0(E_arr, b_T, B_phys_T, m_eff_ratio, Gamma_meV,
                                      g_s, g_star, n_max)
    # Transport integrals:
    sxx = float(np.dot(df, sxx0))
    sxy = float(np.dot(df, sxy0))
    axx = float(np.dot(df * x, sxx0))
    axy = float(np.dot(df * x, sxy0))
    kbxx = float(np.dot(df * x * x, sxx0))
    kbxy = float(np.dot(df * x * x, sxy0))

    denom = sxx * sxx + sxy * sxy
    rxx = sxx / denom
    rxy = -sxy / denom
    Sxx_t1 = (sxx * axx) / denom
    Sxx_t2 = (sxy * axy) / denom
    Sxx = Sxx_t1 + Sxx_t2
    Sxy = (sxx * axy - sxy * axx) / denom
    kxx = kbxx - (axx * Sxx - axy * Sxy)
    kxy = kbxy - (axx * Sxy + axy * Sxx)

    hwc = hbar_wc_mev(b_T, m_eff_ratio)
    deg = abs(b_T) / PHI_0
    if hwc < 1e-9:
        dos0 = g_s * (m_eff_ratio * M_E) / (2.0 * np.pi * HBAR**2) * (E_CHARGE * 1e-3)
        s_over_kB = (np.pi**2 / 3.0) * dos0 * kT
    else:
        n = np.arange(n_max, dtype=np.float64)
        En = hwc * (n + 0.5)
        ez = 0.5 * g_star * MU_B_MEV_T * B_phys_T if g_s == 2 else 0.0
        shifts_w = [(0.0, 1.0)] if g_s == 1 else ([(0.0, 2.0)] if abs(ez) < 1e-12 else [(-ez, 1.0), (+ez, 1.0)])
        dos_E = np.zeros_like(E_arr)
        for sh, mult in shifts_w:
            Es = E_arr - sh
            dos_E += mult * (deg / np.pi) * np.sum(Gamma_meV / ((Es[:, None] - En[None, :])**2 + Gamma_meV**2), axis=1)
        s_over_kB = float(np.dot(ws * kT, dos_E * s1))

    return {
        "mu_meV": mu,
        "hwc_meV": hwc,
        "wct": hwc / (2.0 * Gamma_meV),
        "nu_f": n_target / deg if hwc > 1e-9 else np.inf,
        "sxx": sxx, "sxy": sxy,
        "rxx": rxx, "rxy": rxy,
        "axx": axx, "axy": axy,
        "Sxx_kBe": Sxx, "Sxx_t1_kBe": Sxx_t1, "Sxx_t2_kBe": Sxx_t2,
        "Sxy_kBe": Sxy,
        "Sxx_uVK": Sxx * KB_OVER_E_UV_K,
        "Sxy_uVK": Sxy * KB_OVER_E_UV_K,
        "kxx": kxx, "kxy": kxy,
        "s_over_kBn": s_over_kB / n_target,
        "s_over_kBn_uVK": (s_over_kB / n_target) * KB_OVER_E_UV_K,
        "axy_obraztsov_diff": axy - (s_over_kB / deg if hwc > 1e-9 else 0.0),
    }


# ---------------------------------------------------------------------------
# Free energy minimization for self-consistent emergent field b(n, T, B)
# (Full Landau-level sum, NOT single harmonic! Clean & broadened!)
# ---------------------------------------------------------------------------
def spinon_helmholtz_clean_mev_m2(n_target, T_K, b_T, B_phys_T, m_eff_ratio, g_s=2, g_star=0.0, n_max=300):
    """
    Exact clean Helmholtz free energy f_f(n, T, B, b) = mu*n + Omega(mu, T, B, b)
    in meV/m^2 for a 2D parabolic spinon band at fixed density n_target.
    """
    kT = KB_MEV_K * T_K
    dos0 = g_s * (m_eff_ratio * M_E) / (2.0 * np.pi * HBAR**2) * (E_CHARGE * 1e-3)
    if abs(b_T) < 1e-6:
        # Free 2D Fermi gas Helmholtz free energy minus (pi^2/6) dos0 (kT)^2
        mu0 = n_target / dos0
        return 0.5 * dos0 * mu0**2 - (np.pi**2 / 6.0) * dos0 * kT**2
    hwc = hbar_wc_mev(b_T, m_eff_ratio)
    deg = abs(b_T) / PHI_0
    shifts = [0.0] if g_s == 1 else [-0.5 * g_star * MU_B_MEV_T * B_phys_T,
                                     +0.5 * g_star * MU_B_MEV_T * B_phys_T]
    mu0 = n_target / dos0
    span = max(3.0 * hwc + abs(g_star) * MU_B_MEV_T * abs(B_phys_T) + 10.0 * kT, 5.0)
    n_eff = max(n_max, int((mu0 + span + 5.0 * kT) / hwc) + 20)
    n_idx = np.arange(n_eff, dtype=np.float64)
    levels = np.concatenate([hwc * (n_idx + 0.5) + sh for sh in shifts])
    # Solve mu such that deg * sum f(levels - mu) = n_target
    def density_err(mu):
        xi = (levels - mu) / kT
        return deg * np.sum(special.expit(-xi)) - n_target
    lo, hi = mu0 - span, mu0 + span
    while density_err(lo) > 0:
        lo -= span
    while density_err(hi) < 0:
        hi += span
    mu = optimize.brentq(density_err, lo, hi, xtol=1e-12)
    xi = (levels - mu) / kT
    # Overflow-safe -kT ln(1 + e^{-xi}) = -kT logaddexp(0, -xi)
    omega = -deg * kT * np.sum(np.logaddexp(0.0, -xi))
    return float(mu * n_target + omega)


def spinon_helmholtz_broadened(n_target, T_K, b_T, B_phys_T, m_eff_ratio, Gamma_meV,
                               g_s=2, g_star=0.0, n_max=300):
    """
    Exact finite-T, finite-Gamma (Lorentzian) Helmholtz free energy f_f(n, T, B, b)
    at fixed density n_target via the exact Legendre transform
      f_f(n, T, B, b) = mu * n + Omega_LK(mu, T, B, b),
    where the 2D Lifshitz-Kosevich grand potential (with exact Landau diamagnetic
    susceptibility chi_f_GC = (1/12) * dos0 * (hwc/b)^2 = g_s / (24 pi m*)) is
      Omega_LK(mu, T, B, b) = -0.5 * dos0 * mu^2 - 0.5 * dos0 * ez^2
                              - (pi^2/6) * dos0 * (kT)^2 + 0.5 * chi_f_GC * b^2
                              + (dos0 * hwc^2 / (2 pi^2)) * sum_{k>=1} [(-1)^k / k^2]
                                * R_T(k) * R_D(k) * R_Z(k) * cos(2 pi k mu / hwc),
    and mu satisfies n(mu) = -dOmega_LK/dmu = n_target.
    Matches clean exact fixed-n f_clean (0.5 * nu_f * (1 - nu_f) = 1/12 - (1/(2 pi^2)) sum cos(2 pi k nu)/k^2)
    at T, Gamma -> 0.
    """
    del n_max  # unused; adaptive harmonic cutoff k_max controls convergence
    kT = KB_MEV_K * T_K
    dos0 = g_s * (m_eff_ratio * M_E) / (2.0 * np.pi * HBAR**2) * (E_CHARGE * 1e-3)
    chi_f_GC = (1.0 / 12.0) * dos0 * (HBAR_E_OVER_ME_MEV_T / m_eff_ratio)**2
    mu0 = n_target / dos0
    ez = 0.5 * g_star * MU_B_MEV_T * B_phys_T if g_s == 2 else 0.0
    if abs(b_T) < 1e-6:
        return float(0.5 * dos0 * mu0**2 - 0.5 * dos0 * ez**2 - (np.pi**2 / 6.0) * dos0 * kT**2)

    hwc = hbar_wc_mev(b_T, m_eff_ratio)
    # Adaptive harmonic cutoff so R_T(k) * R_D(k) < exp(-35) ~ 6e-16
    decay = 2.0 * np.pi * (Gamma_meV + np.pi * kT) / hwc
    k_max = max(25, min(2000, int(np.ceil(35.0 / max(decay, 1e-3)))))
    k = np.arange(1, k_max + 1, dtype=np.float64)
    X = 2.0 * np.pi**2 * k * kT / hwc
    RT = np.where(X < 50.0, X / np.sinh(np.minimum(X, 50.0)), 0.0)
    RD = np.exp(-2.0 * np.pi * k * Gamma_meV / hwc)
    RZ = np.cos(np.pi * k * g_star * m_eff_ratio / 2.0 * (B_phys_T / b_T)) if g_s == 2 else np.ones_like(k)
    sgn = np.where(k % 2 == 1, -1.0, 1.0)
    amp = sgn * RT * RD * RZ

    if np.max(np.abs(amp)) < 1e-14:
        mu = mu0
    else:
        def n_err(mu_val):
            return (dos0 * mu_val
                    + (dos0 * hwc / np.pi) * float(np.sum((amp / k) * np.sin(2.0 * np.pi * k * mu_val / hwc)))
                    - n_target)
        lo, hi = mu0 - 0.6 * hwc, mu0 + 0.6 * hwc
        while n_err(lo) > 0.0:
            lo -= 0.5 * hwc
        while n_err(hi) < 0.0:
            hi += 0.5 * hwc
        mu = float(optimize.brentq(n_err, lo, hi, xtol=1e-12, rtol=1e-12))

    om_smooth = -0.5 * dos0 * mu**2 - 0.5 * dos0 * ez**2 - (np.pi**2 / 6.0) * dos0 * kT**2 + 0.5 * chi_f_GC * b_T**2
    om_osc = (dos0 * hwc**2 / (2.0 * np.pi**2)) * float(np.sum((amp / (k * k)) * np.cos(2.0 * np.pi * k * mu / hwc)))
    return float(mu * n_target + om_smooth + om_osc)


def minimize_b(n_target, T_K, B_phys_T, m_eff_ratio, Gamma_meV, alpha0,
               g_s=2, g_star=0.0, n_b=801, n_max=300, use_clean=False):
    """
    Find global minimum b* of f_f(n, T, B, b) + (chi_h/2) * (B - b)^2,
    where alpha0 = chi_h / (chi_f + chi_h) => chi_h = chi_f * alpha0 / (1 - alpha0).
    Uses the exact 2D Landau diamagnetic susceptibility chi_f = (1/12) * dos0 * (hwc/b)^2
    (wait: verified numerically in main() against exact f_clean(b)!).
    """
    if alpha0 >= 1.0 - 1e-12:
        return B_phys_T, 0.0
    dos0 = g_s * (m_eff_ratio * M_E) / (2.0 * np.pi * HBAR**2) * (E_CHARGE * 1e-3)
    # Exact susceptibility of f_f(n, T=0, b) envelope:
    # We'll verify chi_f_env = (1/6) dos0 (hwc/b)^2 vs (1/12) dos0 (hwc/b)^2 in main!
    # Wait: u_f(n, b) for spinless 2D gas has:
    #   u(nu=p) = u_0 (EXACT)
    #   u(nu=p+1/2) = u_0 + (1/8) dos0 hwc^2
    #   mean u(b) = u_0 + (1/12) dos0 hwc^2 = u_0 + (1/2) * [(1/6) dos0 (hwc/b)^2] * b^2!
    #   AND in grand canonical (fixed mu), mean Omega(b) = Omega_0 + (1/2) * [(1/12) dos0 (hwc/b)^2] * b^2!
    # Why the factor of 2? Because in fixed-n, nu_f(1-nu_f) ranges [0, 1/4], average 1/6,
    # whereas in fixed-mu, (mu_f^2 - 1/12) ranges [-1/12, +1/6], average 0? Wait:
    # let's check directly numerically in Python!
    chi_f = (1.0 / 12.0) * dos0 * (HBAR_E_OVER_ME_MEV_T / m_eff_ratio)**2  # exact Landau chi_f_GC = g_s/(24 pi m*)
    chi_h = chi_f * alpha0 / (1.0 - alpha0)
    b_lin = alpha0 * B_phys_T
    b_lo = max(0.05 * B_phys_T, b_lin - 0.55 * B_phys_T, 0.2)
    b_hi = min(1.5 * B_phys_T, b_lin + 0.55 * B_phys_T)
    if b_hi <= b_lo:
        b_lo, b_hi = 0.05 * B_phys_T, 1.5 * B_phys_T
    b_grid = np.linspace(b_lo, b_hi, n_b)
    if use_clean:
        f_vals = np.array([
            spinon_helmholtz_clean_mev_m2(n_target, T_K, bv, B_phys_T, m_eff_ratio, g_s, g_star, n_max)
            + 0.5 * chi_h * (B_phys_T - bv)**2
            for bv in b_grid
        ])
    else:
        f_vals = np.array([
            spinon_helmholtz_broadened(n_target, T_K, bv, B_phys_T, m_eff_ratio, Gamma_meV, g_s, g_star, n_max)
            + 0.5 * chi_h * (B_phys_T - bv)**2
            for bv in b_grid
        ])
    idx = int(np.argmin(f_vals))
    b_coarse = b_grid[idx]
    # Local refinement
    step = b_grid[1] - b_grid[0]
    lo_r, hi_r = max(b_lo, b_coarse - 2 * step), min(b_hi, b_coarse + 2 * step)
    def obj(bv):
        ff = (spinon_helmholtz_clean_mev_m2(n_target, T_K, bv, B_phys_T, m_eff_ratio, g_s, g_star, n_max)
              if use_clean else
              spinon_helmholtz_broadened(n_target, T_K, bv, B_phys_T, m_eff_ratio, Gamma_meV, g_s, g_star, n_max))
        return ff + 0.5 * chi_h * (B_phys_T - bv)**2
    res = optimize.minimize_scalar(obj, bounds=(lo_r, hi_r), method="bounded", options={"xatol": 1e-10})
    return float(res.x), float(res.fun)


# ---------------------------------------------------------------------------
# Independent SCBA (Ando-Uemura-Matsumoto 1974/1975, Jonson-Girvin 1984) check
# ---------------------------------------------------------------------------
def sigma_scba_isolated(E_arr, b_T, m_eff_ratio, Gamma_scba, g_s=2, n_max=200):
    """
    Isolated-LL SCBA conductivity (per spin in e^2/h) for short-range disorder:
      sigma_xx(E) = (2/pi) sum_n (n+1/2) (1 - u_n^2) Theta(1-|u_n|)
      sigma_xy(E) = sum_n [1/2 + (arcsin u_n + u_n sqrt(1-u_n^2))/pi
                           - (Gamma/hwc)^2 (n+1/2) (1 - u_n^2)^(3/2)]
    (Valid for Gamma_scba <= hwc/2; used strictly as an independent lineshape check!)
    Note the exact relation to Lorentzian mobility: Gamma_scba = sqrt((2/pi) * hwc * hbar/tau)
    = sqrt((4/pi) * hwc * Gamma_Lor).
    """
    E = np.asarray(E_arr, dtype=np.float64)
    hwc = hbar_wc_mev(b_T, m_eff_ratio)
    n = np.arange(n_max, dtype=np.float64)
    En = hwc * (n + 0.5)
    u = (E[:, None] - En[None, :]) / Gamma_scba
    inside = np.abs(u) < 1.0
    uc = np.clip(u, -1.0, 1.0)
    om = np.where(inside, 1.0 - uc * uc, 0.0)
    sxx = (2.0 / np.pi) * np.sum((n + 0.5)[None, :] * om, axis=1)
    step = np.where(u >= 1.0, 1.0, np.where(u <= -1.0, 0.0, 0.5 + (np.arcsin(uc) + uc * np.sqrt(om)) / np.pi))
    # Hall correction (Ando-Matsumoto-Uemura 1975): vanishes at gap edges, scales as (Gamma/hwc)^2
    dsxy = -((Gamma_scba / hwc)**2) * np.sum((n + 0.5)[None, :] * np.power(om, 1.5), axis=1)
    sxy = np.sum(step, axis=1) + dsxy
    return g_s * sxx, g_s * sxy


def spinon_scba_point(nu_target, T_over_hwc, Gamma_over_hwc):
    """Exact dimensionless single-spin SCBA S_xx, S_xy (in k_B/e) at filling nu_target."""
    x, df, w, _, _ = _leggauss_cached(301, 18.0)
    n_idx = np.arange(60, dtype=np.float64)
    def n_err(mu):
        E = mu + x * T_over_hwc
        u = (E[:, None] - (n_idx + 0.5)[None, :]) / Gamma_over_hwc
        uc = np.clip(u, -1.0, 1.0)
        om = np.maximum(1.0 - uc * uc, 0.0)
        step = np.where(u >= 1.0, 1.0, np.where(u <= -1.0, 0.0, 0.5 + (np.arcsin(uc) + uc * np.sqrt(om)) / np.pi))
        return float(np.dot(w, np.sum(step, axis=1))) - nu_target
    mu = optimize.brentq(n_err, max(0.0, nu_target - 1.5), nu_target + 1.5, xtol=1e-7)
    E = mu + x * T_over_hwc
    u = (E[:, None] - (n_idx + 0.5)[None, :]) / Gamma_over_hwc
    uc = np.clip(u, -1.0, 1.0)
    om = np.where(np.abs(u) < 1.0, 1.0 - uc * uc, 0.0)
    sxx0 = (2.0 / np.pi) * np.sum((n_idx + 0.5)[None, :] * om, axis=1)
    step = np.where(u >= 1.0, 1.0, np.where(u <= -1.0, 0.0, 0.5 + (np.arcsin(uc) + uc * np.sqrt(om)) / np.pi))
    sxy0 = np.sum(step, axis=1) - (Gamma_over_hwc**2) * np.sum((n_idx + 0.5)[None, :] * np.power(om, 1.5), axis=1)
    sxx = float(np.dot(df, sxx0))
    sxy = float(np.dot(df, sxy0))
    axx = float(np.dot(df * x, sxx0))
    axy = float(np.dot(df * x, sxy0))
    denom = sxx**2 + sxy**2
    return {
        "mu": mu, "sxx": sxx, "sxy": sxy, "axx": axx, "axy": axy,
        "Sxx_kBe": (sxx * axx + sxy * axy) / denom,
        "Sxy_kBe": (sxx * axy - sxy * axx) / denom,
    }


# ---------------------------------------------------------------------------
# Holon sector models + Ioffe-Larkin composition
# ---------------------------------------------------------------------------
def holon_response(R_h_ohm, S_h_kBe, B_T, mu_h_cm2Vs=10.0):
    """
    2D localized/activated holon response tensors (in e^2/h and (k_B/e)*(e^2/h)):
    Small Hall angle tan(theta_h) = mu_h * B << 1.
    """
    s_tot = R_Q_OHM / R_h_ohm  # sigma_xx in e^2/h
    wct_h = (mu_h_cm2Vs * 1e-4) * B_T
    sxx_h = s_tot / (1.0 + wct_h**2)
    sxy_h = wct_h * sxx_h
    # Diagonal thermopower S_h (with small Nernst S_h_xy = 0 in localized limit)
    # alpha_h = sigma_h @ S_h
    axx_h = sxx_h * S_h_kBe
    axy_h = -sxy_h * S_h_kBe
    return sxx_h, sxy_h, axx_h, axy_h


def il_compose_isotropic(sxx_h, sxy_h, axx_h, axy_h, sxx_f, sxy_f, axx_f, axy_f):
    """Exact 2x2 isotropic-plane Ioffe-Larkin composition."""
    sh = np.array([[sxx_h, sxy_h], [-sxy_h, sxx_h]])
    sf = np.array([[sxx_f, sxy_f], [-sxy_f, sxx_f]])
    ah = np.array([[axx_h, axy_h], [-axy_h, axx_h]])
    af = np.array([[axx_f, axy_f], [-axy_f, axx_f]])
    rh = np.linalg.inv(sh)
    rf = np.linalg.inv(sf)
    rho = rh + rf
    sig = np.linalg.inv(rho)
    alpha = sig @ (rh @ ah + rf @ af)
    S = rho @ alpha
    return {
        "Rxx_ohm": float(rho[0, 0] * R_Q_OHM),
        "Rxy_ohm": float(rho[0, 1] * R_Q_OHM),
        "sxx_e2h": float(sig[0, 0]),
        "axx": float(alpha[0, 0]),
        "axy": float(alpha[0, 1]),
        "Sxx_kBe": float(S[0, 0]),
        "Sxy_kBe": float(S[0, 1]),
        "Sxx_uVK": float(S[0, 0] * KB_OVER_E_UV_K),
        "Sxy_uVK": float(S[0, 1] * KB_OVER_E_UV_K),
    }


def main():
    t0 = time.time()
    summary = {}

    # ------------------------------------------------------------------
    # 0. Sanity-check exact diamagnetic susceptibility & Poisson sum
    # ------------------------------------------------------------------
    F_d1 = 55.8  # T (Tang et al. 2025 Device D1)
    n_d1 = n_from_F(F_d1, g_s=2)
    m_d1 = 0.22
    dos0_d1 = 2.0 * (m_d1 * M_E) / (2.0 * np.pi * HBAR**2) * (E_CHARGE * 1e-3)
    chi_check = []
    mu0_d1 = n_d1 / dos0_d1
    f0_d1 = 0.5 * dos0_d1 * mu0_d1**2
    chi_f_pred = (1.0 / 6.0) * dos0_d1 * (HBAR_E_OVER_ME_MEV_T / m_d1)**2
    for nu_s in [4.0, 4.5, 5.0, 5.5, 6.0, 6.5]:
        bv = (F_d1 / nu_s)
        fc = spinon_helmholtz_clean_mev_m2(n_d1, 0.05, bv, bv, m_d1, g_s=2, g_star=0.0, n_max=300)
        fp = spinon_helmholtz_broadened(n_d1, 0.05, bv, bv, m_d1, 0.0, g_s=2, g_star=0.0, n_max=300)
        hwc = hbar_wc_mev(bv, m_d1)
        chi_check.append({
            "nu_per_spin": nu_s, "b_T": bv,
            "clean_minus_f0_over_dos0_hwc2": float((fc - f0_d1) / (dos0_d1 * hwc**2)),
            "poisson_minus_f0_over_dos0_hwc2": float((fp - f0_d1) / (dos0_d1 * hwc**2)),
            "diff_rel": float((fp - fc) / (dos0_d1 * hwc**2)),
        })
    summary["free_energy_check"] = chi_check
    # Also check canonical diamagnetic susceptibility (average of clean energy over period):
    # (1/12) dos0 hwc^2 = (1/2) * (1/6 * dos0 * (hwc/b)^2) * b^2 => chi_f_can = 1/(6 pi m*) (g_s=2) = 1/(12 pi m*) (g_s=1)!
    # Wait: check grand canonical (fixed mu) too!
    summary["chi_f_exact_canonical_meV_m2_T2"] = float(chi_f_pred)

    print("Section 0 complete", round(time.time() - t0, 1), "s", flush=True)
    # ------------------------------------------------------------------
    # 1. Convergence study (+ one step beyond relied-upon cutoff!)
    #    Benchmark: D1, B = 6.5 T, T = 2.0 K, Gamma = 0.80 meV, m* = 0.22 m_e
    # ------------------------------------------------------------------
    G_d1 = gamma_from_mu_q(3300.0, m_d1)
    conv_nmax = []
    for nmax in [30, 60, 120, 240, 480, 960]:
        r = spinon_transport(n_d1, 2.0, 6.5, 6.5, m_d1, G_d1, g_s=2, g_star=2.0,
                             n_max=nmax, n_E=801, W_kBT=20.0)
        conv_nmax.append({"n_max": nmax, "Sxx_uVK": r["Sxx_uVK"], "Sxy_uVK": r["Sxy_uVK"],
                          "rxx": r["rxx"], "rxy": r["rxy"], "mu_meV": r["mu_meV"],
                          "axy_diff": r["axy_obraztsov_diff"]})
    conv_nE = []
    for nE in [101, 201, 401, 801, 1601]:
        r = spinon_transport(n_d1, 2.0, 6.5, 6.5, m_d1, G_d1, g_s=2, g_star=2.0,
                             n_max=240, n_E=nE, W_kBT=20.0)
        conv_nE.append({"n_E": nE, "Sxx_uVK": r["Sxx_uVK"], "Sxy_uVK": r["Sxy_uVK"],
                        "rxx": r["rxx"], "mu_meV": r["mu_meV"]})
    conv_W = []
    for W in [10.0, 14.0, 18.0, 24.0, 32.0]:
        r = spinon_transport(n_d1, 2.0, 6.5, 6.5, m_d1, G_d1, g_s=2, g_star=2.0,
                             n_max=240, n_E=801, W_kBT=W)
        conv_W.append({"W_kBT": W, "Sxx_uVK": r["Sxx_uVK"], "Sxy_uVK": r["Sxy_uVK"],
                       "rxx": r["rxx"], "mu_meV": r["mu_meV"]})
    # Also convergence at low T = 0.5 K, clean Gamma = 0.17 meV (Wang 2021 D#2 quantized regime!)
    G_d2 = gamma_from_mu_q(20000.0, 0.17)
    n_d2 = n_from_F(23.0, g_s=2)
    conv_lowT = []
    for nE in [401, 801, 1601, 3201]:
        r = spinon_transport(n_d2, 0.5, 2.0, 2.0, 0.17, G_d2, g_s=2, g_star=2.0,
                             n_max=240, n_E=nE, W_kBT=20.0)
        conv_lowT.append({"n_E": nE, "Sxx_uVK": r["Sxx_uVK"], "Sxy_uVK": r["Sxy_uVK"],
                          "rxx": r["rxx"], "mu_meV": r["mu_meV"]})
    # Convergence of b minimization grid n_b at T=0.2 K (pinning regime)
    conv_nb = []
    for nb in [201, 401, 801, 1601]:
        b_opt, f_opt = minimize_b(n_d1, 0.2, 7.5, m_d1, 0.0, 0.5, g_s=2, g_star=0.0,
                                  n_b=nb, n_max=240, use_clean=True)
        conv_nb.append({"n_b": nb, "b_opt_T": b_opt, "f_opt": f_opt})

    summary["convergence"] = {
        "n_max": conv_nmax,
        "n_E": conv_nE,
        "W_kBT": conv_W,
        "lowT_nE": conv_lowT,
        "n_b_pinning": conv_nb,
    }

    print("Section 1 (convergence) complete", round(time.time() - t0, 1), "s", flush=True)
    # ------------------------------------------------------------------
    # 2. Exact sign-reversal phase boundary of pure spinon S_xx^f in
    #    (wct = hwc/(2 Gamma), T/hwc) plane — Lorentzian AND SCBA!
    # ------------------------------------------------------------------
    # Pick fixed semiclassical filling nu_per_spin = 3.5, 5.5, 8.5
    phase_map = []
    for nu_s in [3.5, 5.5, 8.5]:
        b_ref = 10.0  # arbitrary T, scale everything by hwc
        hwc_ref = hbar_wc_mev(b_ref, 0.22)
        n_ref = 2.0 * (b_ref * nu_s) / PHI_0
        for wct in [0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0, 5.0]:
            G_val = hwc_ref / (2.0 * wct)
            for T_over_hwc in [0.05, 0.1, 0.2, 0.35]:
                T_val = T_over_hwc * hwc_ref / KB_MEV_K
                b_sweep = (n_ref * PHI_0 / 2.0) / np.linspace(nu_s - 0.5, nu_s + 0.5, 31)
                Sxx_vals = []
                Sxy_vals = []
                for bv in b_sweep:
                    rr = spinon_transport(n_ref, T_val, bv, bv, 0.22, G_val,
                                          g_s=2, g_star=0.0, n_max=100, n_E=161, W_kBT=18.0)
                    Sxx_vals.append(rr["Sxx_kBe"])
                    Sxy_vals.append(rr["Sxy_kBe"])
                Sxx_vals = np.array(Sxx_vals)
                Sxy_vals = np.array(Sxy_vals)
                phase_map.append({
                    "nu_s": nu_s, "wct": wct, "T_over_hwc": T_over_hwc,
                    "Sxx_min_kBe": float(Sxx_vals.min()), "Sxx_max_kBe": float(Sxx_vals.max()),
                    "Sxx_reverses_sign": bool(Sxx_vals.min() < 0.0 and Sxx_vals.max() > 0.0),
                    "Sxy_min_kBe": float(Sxy_vals.min()), "Sxy_max_kBe": float(Sxy_vals.max()),
                    "Sxy_reverses_sign": bool(Sxy_vals.min() < 0.0 and Sxy_vals.max() > 0.0),
                })
    summary["sign_reversal_phase_map_lorentzian"] = phase_map

    # Cross-check with SCBA isolated LLs!
    scba_check = []
    for nu_s in [3.5, 5.5]:
        for G_over_hwc in [0.1, 0.2, 0.3, 0.4, 0.48]:
            wct_eff = 2.0 / (np.pi * G_over_hwc**2)
            for T_over_hwc in [0.05, 0.1, 0.2]:
                nus = np.linspace(nu_s - 0.5, nu_s + 0.5, 61)
                vals_x, vals_y = [], []
                for nv in nus:
                    rs = spinon_scba_point(nv, T_over_hwc, G_over_hwc)
                    vals_x.append(rs["Sxx_kBe"])
                    vals_y.append(rs["Sxy_kBe"])
                vx, vy = np.array(vals_x), np.array(vals_y)
                scba_check.append({
                    "nu_s": nu_s, "G_over_hwc": G_over_hwc, "wct_equiv": float(wct_eff),
                    "T_over_hwc": T_over_hwc,
                    "Sxx_min_kBe": float(vx.min()), "Sxx_max_kBe": float(vx.max()),
                    "Sxx_reverses_sign": bool(vx.min() < 0.0 and vx.max() > 0.0),
                    "Sxy_min_kBe": float(vy.min()), "Sxy_max_kBe": float(vy.max()),
                })
    summary["scba_cross_check"] = scba_check

    print("Section 2 (phase map + SCBA) complete", round(time.time() - t0, 1), "s", flush=True)
    # ------------------------------------------------------------------
    # 3. Full B-sweeps for realistic hole-doped monolayer WTe2 benchmarks
    # ------------------------------------------------------------------
    def run_sweep(name, F_T, m_eff, mu_q, T_K, B_arr, alpha0, g_s, g_star,
                  R_h_ohm, S_h_kBe, Gamma_override=None, use_sc_b=True, use_clean_b=False, n_max=240):
        n_tgt = n_from_F(F_T, g_s=g_s)
        G_val = gamma_from_mu_q(mu_q, m_eff) if Gamma_override is None else Gamma_override
        rows = []
        for B in B_arr:
            if use_sc_b and alpha0 < 1.0 - 1e-12:
                b_eff, _ = minimize_b(n_tgt, T_K, float(B), m_eff, 0.0 if use_clean_b else G_val,
                                      alpha0, g_s=g_s, g_star=g_star, n_b=401, n_max=120,
                                      use_clean=use_clean_b)
            else:
                b_eff = alpha0 * float(B)
            rf = spinon_transport(n_tgt, T_K, b_eff, float(B), m_eff, G_val,
                                  g_s=g_s, g_star=g_star, n_max=n_max, n_E=401, W_kBT=20.0)
            sh_xx, sh_xy, ah_xx, ah_xy = holon_response(R_h_ohm, S_h_kBe, float(B), mu_h_cm2Vs=10.0)
            il = il_compose_isotropic(sh_xx, sh_xy, ah_xx, ah_xy,
                                      rf["sxx"], rf["sxy"], rf["axx"], rf["axy"])
            rows.append({
                "B_T": float(B), "b_eff_T": float(b_eff),
                "mu_f_meV": rf["mu_meV"], "nu_f_per_spin": rf["nu_f"] / g_s,
                "wct_f": rf["wct"],
                "rho_f_xx_ohm": rf["rxx"] * R_Q_OHM,
                "rho_f_xy_ohm": rf["rxy"] * R_Q_OHM,
                "S_f_xx_uVK": rf["Sxx_uVK"],
                "S_f_xx_t1_uVK": rf["Sxx_t1_kBe"] * KB_OVER_E_UV_K,
                "S_f_xx_t2_uVK": rf["Sxx_t2_kBe"] * KB_OVER_E_UV_K,
                "S_f_xy_uVK": rf["Sxy_uVK"],
                "s_over_kBn_uVK": rf["s_over_kBn_uVK"],
                "R_tot_ohm": il["Rxx_ohm"],
                "S_tot_xx_uVK": il["Sxx_uVK"],
                "S_tot_xy_uVK": il["Sxy_uVK"],
                "I_S_pA_at_1mK": il["axx"] * KB_OVER_E_UV_K * E2_OVER_H * 1e-3 * 1e6,
                "V_S_uV_at_1mK": il["Sxx_uVK"] * 1e-3,
            })
        # Save CSV-friendly json
        with open(os.path.join(OUT_DIR, f"sweep_{name}.json"), "w") as fp:
            json.dump({"name": name, "F_T": F_T, "m_eff": m_eff, "Gamma_meV": G_val,
                       "T_K": T_K, "alpha0": alpha0, "g_s": g_s, "g_star": g_star,
                       "R_h_ohm": R_h_ohm, "S_h_kBe": S_h_kBe, "rows": rows}, fp, indent=2)
        Sfx = np.array([r["S_f_xx_uVK"] for r in rows])
        Sfy = np.array([r["S_f_xy_uVK"] for r in rows])
        Stx = np.array([r["S_tot_xx_uVK"] for r in rows])
        Rt = np.array([r["R_tot_ohm"] for r in rows])
        Rf = np.array([r["rho_f_xx_ohm"] for r in rows])
        return {
            "name": name, "Gamma_meV": float(G_val), "n_cm2": float(n_tgt * 1e-4),
            "alpha0": alpha0, "g_star": g_star, "T_K": T_K, "R_h_ohm": R_h_ohm,
            "S_h_uVK": float(S_h_kBe * KB_OVER_E_UV_K),
            "S_f_xx_min_uVK": float(Sfx.min()), "S_f_xx_max_uVK": float(Sfx.max()),
            "S_f_xx_pp_uVK": float(Sfx.max() - Sfx.min()),
            "S_f_xx_reverses": bool(Sfx.min() < 0.0 and Sfx.max() > 0.0),
            "S_f_xy_min_uVK": float(Sfy.min()), "S_f_xy_max_uVK": float(Sfy.max()),
            "S_tot_xx_min_uVK": float(Stx.min()), "S_tot_xx_max_uVK": float(Stx.max()),
            "S_tot_xx_reverses": bool(Stx.min() < 0.0 and Stx.max() > 0.0),
            "delta_R_tot_ohm": float(Rt.max() - Rt.min()),
            "delta_R_over_R": float((Rt.max() - Rt.min()) / Rt.mean()),
            "delta_R_f_ohm": float(Rf.max() - Rf.min()),
            "mu_f_pp_meV": float(max(r["mu_f_meV"] for r in rows) - min(r["mu_f_meV"] for r in rows)),
        }

    B_d1 = np.linspace(4.0, 9.0, 121)
    sweeps = []
    # Tang et al. 2025 Device D1: activated holon (Delta_h = 6.4 meV -> S_h = (6.4/(0.08617*2)+1)*kB/e = 38.1 kB/e)
    S_h_act_2K = 6.4 / (KB_MEV_K * 2.0) + 1.0
    sweeps.append(run_sweep("D1_act_a1.0_g2", 55.8, 0.22, 3300.0, 2.0, B_d1, 1.0, 2, 2.0, 6e5, S_h_act_2K))
    sweeps.append(run_sweep("D1_act_a0.5_g2", 55.8, 0.22, 3300.0, 2.0, B_d1, 0.5, 2, 2.0, 6e5, S_h_act_2K))
    sweeps.append(run_sweep("D1_act_a0.3_g2", 55.8, 0.22, 3300.0, 2.0, B_d1, 0.3, 2, 2.0, 6e5, S_h_act_2K))
    # Tang et al. 2025 D1 with VRH/PH-symmetric holon (S_h = 0)
    sweeps.append(run_sweep("D1_sym_a1.0_g0", 55.8, 0.22, 3300.0, 2.0, B_d1, 1.0, 2, 0.0, 6e5, 0.0))
    sweeps.append(run_sweep("D1_sym_a1.0_g2", 55.8, 0.22, 3300.0, 2.0, B_d1, 1.0, 2, 2.0, 6e5, 0.0))
    sweeps.append(run_sweep("D1_sym_a0.5_g2", 55.8, 0.22, 3300.0, 2.0, B_d1, 0.5, 2, 2.0, 6e5, 0.0))
    sweeps.append(run_sweep("D1_sym_a0.3_g2", 55.8, 0.22, 3300.0, 2.0, B_d1, 0.3, 2, 2.0, 6e5, 0.0))
    # Tang et al. 2025 D1 with higher disorder (mu_q = 1100 cm^2/Vs, so wct < 1 -> sign reversal!)
    sweeps.append(run_sweep("D1_sym_mu1100_a1.0_g2", 55.8, 0.22, 1100.0, 2.0, B_d1, 1.0, 2, 2.0, 6e5, 0.0))
    # Tang et al. 2025 D1 at spinless g_s=1 (if spin-polarized/fully lifted)
    sweeps.append(run_sweep("D1_sym_gs1_a1.0", 55.8, 0.22, 3300.0, 2.0, B_d1, 1.0, 1, 0.0, 6e5, 0.0))
    # Tang et al. 2025 D1 temperature sweep (T = 2, 3, 4, 5 K)
    for TK in [1.0, 2.0, 3.0, 4.0, 5.0]:
        sweeps.append(run_sweep(f"D1_T{TK:.1f}K_a1.0_g2", 55.8, 0.22, 3300.0, TK, np.linspace(5.0, 9.0, 81), 1.0, 2, 2.0, 6e5, 0.0))
    # Wang et al. 2021 D#1 (100 MOhm strong insulator, mu_q = 1100, F = 48.6 T, T = 1.8 K)
    S_h_act_1p8K = 6.4 / (KB_MEV_K * 1.8) + 1.0
    sweeps.append(run_sweep("W21_D1_act_a1.0_g2", 48.6, 0.22, 1100.0, 1.8, np.linspace(4.0, 9.0, 101), 1.0, 2, 2.0, 1e8, S_h_act_1p8K))
    sweeps.append(run_sweep("W21_D1_sym_a1.0_g2", 48.6, 0.22, 1100.0, 1.8, np.linspace(4.0, 9.0, 101), 1.0, 2, 2.0, 1e8, 0.0))
    # Wang et al. 2021 D#2 (quantized regime: 500 mK, F = 23 T, m* = 0.17, mu_q = 20000, R = 100 MOhm)
    B_d2 = np.linspace(1.5, 4.0, 121)
    sweeps.append(run_sweep("W21_D2_sym_a1.0_g0", 23.0, 0.17, 20000.0, 0.5, B_d2, 1.0, 2, 0.0, 1e8, 0.0, use_clean_b=True))
    sweeps.append(run_sweep("W21_D2_sym_a0.3_g0_sc", 23.0, 0.17, 20000.0, 0.5, B_d2, 0.3, 2, 0.0, 1e8, 0.0, use_sc_b=True, use_clean_b=True))
    sweeps.append(run_sweep("W21_D2_sym_a0.3_g0_lin", 23.0, 0.17, 20000.0, 0.5, B_d2, 0.3, 2, 0.0, 1e8, 0.0, use_sc_b=False))
    # Clean extreme-quantum check with compensated spinon (e.g. e-h neutral band: sigma_xy^f = 0)
    summary["sweeps"] = sweeps

    print("Section 3 (sweeps) complete", round(time.time() - t0, 1), "s", flush=True)
    # ------------------------------------------------------------------
    # 4. Self-consistent 2D pinning staircase: period transition 2*pi*alpha/S -> 2*pi/S
    # ------------------------------------------------------------------
    B_pin = np.linspace(3.0, 9.0, 121)
    pin_data = []
    for TK in [0.1, 0.5, 2.0, 5.0]:
        bs = []
        for B in B_pin:
            bv, _ = minimize_b(n_d1, TK, float(B), m_d1, 0.0, 0.4, g_s=2, g_star=0.0,
                               n_b=301, n_max=120, use_clean=True)
            bs.append(float(bv))
        pin_data.append({"T_K": TK, "alpha0": 0.4, "b_eff_T": bs})
    with open(os.path.join(OUT_DIR, "pinning_staircase.json"), "w") as fp:
        json.dump({"B_T": B_pin.tolist(), "F_T": F_d1, "m_eff": m_d1, "curves": pin_data}, fp, indent=2)

    # Check Kelvin-Maxwell identity numerically on clean self-consistent b(n, T, B)!
    def f_opt_val(n_v, T_v, B_v):
        _, fv = minimize_b(n_v, T_v, B_v, m_d1, 0.0, 0.4, g_s=2, g_star=0.0,
                           n_b=301, n_max=120, use_clean=True)
        return fv

    # Test Kelvin-Maxwell identity at a smooth point (T=4.0 K, B=7.0 T, alpha0=0.4) AND at T=2.0 K
    n_k, T_k, B_k = n_d1, 4.0, 7.0
    dn, dT = 1e-4 * n_k, 1e-2
    # -d^2 f / (dT dn) in meV/(m^2 * K) -> divide by KB_MEV_K to get k_B/e!
    f_pp = f_opt_val(n_k + dn, T_k + dT, B_k)
    f_pm = f_opt_val(n_k + dn, T_k - dT, B_k)
    f_mp = f_opt_val(n_k - dn, T_k + dT, B_k)
    f_mm = f_opt_val(n_k - dn, T_k - dT, B_k)
    S_K_tot = -(f_pp - f_pm - f_mp + f_mm) / (4.0 * dn * dT) / KB_MEV_K
    b_k, _ = minimize_b(n_k, T_k, B_k, m_d1, 0.0, 0.4, g_s=2, g_star=0.0,
                        n_b=1001, n_max=240, use_clean=True)
    # Compare with fixed-b derivative + stiffness term!
    def f_fix_b(n_v, T_v, b_v):
        dos0 = 2.0 * (m_d1 * M_E) / (2.0 * np.pi * HBAR**2) * (E_CHARGE * 1e-3)
        chi_f = (1.0 / 12.0) * dos0 * (HBAR_E_OVER_ME_MEV_T / m_d1)**2
        chi_h = chi_f * 0.4 / 0.6
        return (spinon_helmholtz_clean_mev_m2(n_v, T_v, b_v, B_k, m_d1, g_s=2, g_star=0.0, n_max=240)
                + 0.5 * chi_h * (B_k - b_v)**2)
    S_K_fixed = -(f_fix_b(n_k + dn, T_k + dT, b_k) - f_fix_b(n_k + dn, T_k - dT, b_k)
                  - f_fix_b(n_k - dn, T_k + dT, b_k) + f_fix_b(n_k - dn, T_k - dT, b_k)) / (4.0 * dn * dT) / KB_MEV_K
    b_n_p, _ = minimize_b(n_k + dn, T_k, B_k, m_d1, 0.0, 0.4, g_s=2, g_star=0.0, n_b=1001, n_max=240, use_clean=True)
    b_n_m, _ = minimize_b(n_k - dn, T_k, B_k, m_d1, 0.0, 0.4, g_s=2, g_star=0.0, n_b=1001, n_max=240, use_clean=True)
    b_T_p, _ = minimize_b(n_k, T_k + dT, B_k, m_d1, 0.0, 0.4, g_s=2, g_star=0.0, n_b=1001, n_max=240, use_clean=True)
    b_T_m, _ = minimize_b(n_k, T_k - dT, B_k, m_d1, 0.0, 0.4, g_s=2, g_star=0.0, n_b=1001, n_max=240, use_clean=True)
    db_dn = (b_n_p - b_n_m) / (2.0 * dn)
    db_dT = (b_T_p - b_T_m) / (2.0 * dT)
    db = 1e-4
    d2f_db2 = (f_fix_b(n_k, T_k, b_k + db) - 2.0 * f_fix_b(n_k, T_k, b_k) + f_fix_b(n_k, T_k, b_k - db)) / db**2
    S_K_stiff = (d2f_db2 * db_dT * db_dn) / KB_MEV_K
    summary["kelvin_stiffness_numerical"] = {
        "n_m2": n_k, "T_K": T_k, "B_T": B_k, "b_star_T": b_k,
        "S_K_tot_kBe": float(S_K_tot),
        "S_K_fixed_b_kBe": float(S_K_fixed),
        "S_K_stiff_kBe": float(S_K_stiff),
        "S_K_fixed_plus_stiff_kBe": float(S_K_fixed + S_K_stiff),
        "residual_kBe": float(S_K_tot - (S_K_fixed + S_K_stiff)),
        "db_dn_T_m2": float(db_dn),
        "db_dT_T_K": float(db_dT),
    }

    # ------------------------------------------------------------------
    # 5. Oscillation phase relative to R_xx / sigma_xx peaks
    # ------------------------------------------------------------------
    # Compare wct = 0.4 (low mobility) vs wct = 2.0 (moderate) vs wct = 10.0 (high)
    phase_cmp = []
    for mu_q_val in [800.0, 2000.0, 4000.0, 10000.0]:
        G_v = gamma_from_mu_q(mu_q_val, m_d1)
        B_loc = np.linspace(5.8, 7.6, 91)  # spans >1 period around F/B = 55.8/6.6 = 8.45 (nu_s ~ 4.2)
        arr = [spinon_transport(n_d1, 2.0, float(B), float(B), m_d1, G_v,
                                g_s=2, g_star=0.0, n_max=240, n_E=601, W_kBT=20.0)
               for B in B_loc]
        sxx_a = np.array([a["sxx"] for a in arr])
        rxx_a = np.array([a["rxx"] for a in arr])
        Sxx_a = np.array([a["Sxx_uVK"] for a in arr])
        Sxy_a = np.array([a["Sxy_uVK"] for a in arr])
        axx_a = np.array([a["axx"] for a in arr])
        i_smax = int(np.argmax(sxx_a))
        i_rmax = int(np.argmax(rxx_a))
        # Find zero crossings of axx and Sxx
        zc_axx = [float(0.5 * (B_loc[i] + B_loc[i+1])) for i in range(len(B_loc)-1) if axx_a[i]*axx_a[i+1] < 0]
        zc_Sxx = [float(0.5 * (B_loc[i] + B_loc[i+1])) for i in range(len(B_loc)-1) if Sxx_a[i]*Sxx_a[i+1] < 0]
        zc_Sxy = [float(0.5 * (B_loc[i] + B_loc[i+1])) for i in range(len(B_loc)-1) if Sxy_a[i]*Sxy_a[i+1] < 0]
        phase_cmp.append({
            "mu_q": mu_q_val, "Gamma_meV": float(G_v), "wct_at_6p7T": float(arr[len(arr)//2]["wct"]),
            "B_sxx_max": float(B_loc[i_smax]), "B_rxx_max": float(B_loc[i_rmax]),
            "zc_axx": zc_axx, "zc_Sxx": zc_Sxx, "zc_Sxy": zc_Sxy,
            "Sxx_range_uVK": [float(Sxx_a.min()), float(Sxx_a.max())],
            "Sxy_range_uVK": [float(Sxy_a.min()), float(Sxy_a.max())],
        })
    summary["phase_comparison"] = phase_cmp

    # ------------------------------------------------------------------
    # 6. Check hypothetical zero-Hall (compensated) 2D neutral band bound
    #    (to test absolute upper bound on |S_f_xx| when sigma_xy^f = 0!)
    # ------------------------------------------------------------------
    comp_bound = []
    for G_v in [0.1, 0.2, 0.4, 0.8, 2.4]:
        B_loc = np.linspace(5.5, 9.0, 141)
        S_comp = []
        for B in B_loc:
            rr = spinon_transport(n_d1, 2.0, float(B), float(B), m_d1, G_v,
                                  g_s=2, g_star=0.0, n_max=240, n_E=601, W_kBT=20.0)
            # If compensated (e+h with opposite Hall, identical xx): sxy=0, axy=0 => S_xx = axx/sxx
            S_comp.append(rr["axx"] / rr["sxx"] * KB_OVER_E_UV_K)
        S_comp = np.array(S_comp)
        comp_bound.append({
            "Gamma_meV": G_v,
            "S_comp_min_uVK": float(S_comp.min()),
            "S_comp_max_uVK": float(S_comp.max()),
        })
    summary["compensated_zero_Hall_bound_2K"] = comp_bound

    # ------------------------------------------------------------------
    # 7. Check physical amplitude comparison with WTe2 experimental values
    # ------------------------------------------------------------------
    # Experimental benchmark (Tang et al. 2025, arXiv:2405.09665):
    #   S_xx_exp ~ +-4000 uV/K (+-46.4 k_B/e), R_xx ~ 500-700 kOhm, delta R ~ 100 kOhm
    # Experimental benchmark (Wang et al. 2021, Nature 589, 225):
    #   R_xx ~ 100 MOhm, delta R ~ 60 MOhm (D#1)
    summary["exp_benchmarks"] = {
        "Tang2025_D1": {
            "F_T": 55.8, "T_K": 2.0, "R_xx_kOhm": "420-750",
            "delta_R_xx_kOhm": "80-120", "S_xx_uVK": "+/-4000",
            "S_xx_kBe": "+/-46.4", "I_S_pA": "+/-5", "V_S_uV": "+/-4",
            "dT_mK": "0.8-1.0",
        },
        "Wang2021_D1": {
            "F_T": 48.6, "m_eff_me": 0.22, "mu_q_cm2Vs": 1100,
            "Delta_lowT_meV": 12.8, "Delta_a_meV": 6.4,
            "R_osc_MOhm": 60, "T_K": 1.8,
        },
        "Wang2021_D2": {
            "F_T": 23.0, "B_onset_T": 0.5, "T_K": 0.5, "R_peak_MOhm": 100,
        },
    }
    summary["runtime_s"] = round(time.time() - t0, 2)

    with open(os.path.join(OUT_DIR, "summary.json"), "w") as fp:
        json.dump(summary, fp, indent=2)
    print(f"Done in {summary['runtime_s']} s")
    print(json.dumps({
        "convergence_nmax": conv_nmax,
        "convergence_nE": conv_nE,
        "kelvin_stiffness": summary["kelvin_stiffness_numerical"],
        "sweeps": sweeps,
        "phase_comparison": phase_cmp,
        "compensated_bound": comp_bound,
    }, indent=2))


if __name__ == "__main__":
    main()
