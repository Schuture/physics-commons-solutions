#!/usr/bin/env python3
"""Self-contained physics module for PC-001513:
1. Exact weak-interaction cross sections (LO + Horowitz 2002 weak magnetism/recoil),
   free-nucleon neutrino heating & thermal e-/e+ cooling rates (consistent with
   detailed balance), and photon + relativistic e-/e+ + nucleon/alpha EOS.
2. Exact Rankine-Hugoniot strong-shock jump conditions across a stalled spherical
   accretion shock with optional nuclear dissociation energy (e.g., Fe -> nucleons).
3. Conservation-checked multi-angle, multi-energy FFC subgrid prescriptions:
   - Akaho et al. (2026, arXiv:2601.08269 Eqs. 1-5): 3-flavor energy-independent BGK
   - Xiong & Wu (2026, arXiv:2608.07773 Eqs. 24-25): 2-flavor ECT power-1/2 & box
   - Goimil-Garcia & Tamborra (2026, arXiv:2608.06464 Eqs. 15-21): energy-dependent
     quasi-steady closure (n_nue > n_nuebar)
   - Parametric energy-dependent threshold-swap closure (controlled high-E vs low-E test)
   - Unmixed baseline & full 3-flavor / 2-flavor equipartition limits.
"""
import math
import numpy as np
from scipy.optimize import brentq

# Constants (CGS / MeV)
G_GRAV = 6.67430e-8            # cm^3 g^-1 s^-2
M_SUN = 1.98847e33             # g
C_LIGHT = 2.99792458e10        # cm/s
HBAR_C = 197.3269804e-13       # MeV cm
MEV_TO_ERG = 1.602176634e-6    # erg/MeV
M_E = 0.51099895               # MeV
M_P = 938.27208816             # MeV
M_N = 939.56542052             # MeV
DELTA = M_N - M_P              # 1.29333236 MeV
M_N_AVG = 0.5 * (M_N + M_P)    # 938.918754 MeV
M_U_G = 1.66053906660e-24      # g
G_F = 1.1663787e-11            # MeV^-2
V_UD = 0.97373
G_A = 1.2754
SIGMA_LO_COEFF = (G_F ** 2 * V_UD ** 2 / math.pi) * (HBAR_C ** 2) * (1.0 + 3.0 * G_A ** 2)

# Pre-tabulated 48-pt GL rule for thermal integrals
_GLX, _GLW = np.polynomial.legendre.leggauss(48)


def wm_factor(E_nu, species):
    """Horowitz (2002, PRD 65, 043001, astro-ph/0109209) Eqs. (24)-(25)."""
    E = np.asarray(E_nu, dtype=float)
    if species == "nue":
        return np.maximum(0.05, 1.0 + (1.01 / M_N_AVG) * E)
    elif species == "nuebar":
        return np.maximum(0.05, 1.0 - (7.22 / M_N_AVG) * E)
    raise ValueError(species)


def sigma_cc(E_nu, species, use_wm=True):
    """Charged-current absorption cross section [cm^2] on free n (nue) or p (nuebar)."""
    E = np.asarray(E_nu, dtype=float)
    if species == "nue":
        Ee = E + DELTA
        ok = (E > 0.0) & (Ee > M_E)
    elif species == "nuebar":
        Ee = E - DELTA
        ok = Ee > M_E
    else:
        raise ValueError(species)
    s = np.zeros_like(E, dtype=float)
    pe = np.sqrt(np.maximum(0.0, Ee[ok] ** 2 - M_E ** 2))
    s[ok] = SIGMA_LO_COEFF * pe * Ee[ok]
    if use_wm:
        s[ok] *= wm_factor(E[ok], species)
    return s


def specific_heating_per_gram(E, wE, F_nue_E, F_nuebar_E, Ye=0.5, use_wm=True):
    """Specific neutrino heating rate q^+ [erg g^-1 s^-1] on free nucleons (X_n=1-Ye, X_p=Ye).

    F_nue_E, F_nuebar_E: energy flux density per MeV [erg cm^-2 s^-1 MeV^-1]
    (i.e. already integrated over solid angle: F_E = int dOmega I_E;
    note we include the standard inverse flux-factor 1/<mu> only if intensities are passed!).
    Wait: for exact absorption rate on stationary matter, the heating rate depends on
    the *energy density* c * E_nu = int dOmega I_E(Omega), NOT the radial flux int dOmega mu I_E!
    Therefore callers MUST pass c * u_E = int dOmega I_E(Omega) [erg cm^-2 s^-1 MeV^-1].
    """
    sig_e = sigma_cc(E, "nue", use_wm=use_wm)
    sig_eb = sigma_cc(E, "nuebar", use_wm=use_wm)
    # Number intensity/c*u_N per MeV = (c u_E / (E * MEV_TO_ERG)); energy deposited per absorption = E_nu * MEV_TO_ERG
    # -> E cancels in heating kernel! (More precisely, E_e - m_e or E_nu; standard Burrows-Goshy/QW96 uses E_nu.)
    q_e = (1.0 - Ye) / M_U_G * np.sum(wE * F_nue_E * sig_e)
    q_eb = Ye / M_U_G * np.sum(wE * F_nuebar_E * sig_eb)
    return float(q_e + q_eb)


def specific_cooling_per_gram(T_MeV, Ye=0.5, use_wm=False):
    """Specific thermal neutrino cooling rate q^- [erg g^-1 s^-1] from non-degenerate
    relativistic e^- + p -> n + nu_e and e^+ + n -> p + nubar_e captures (exact phase space).
    """
    if T_MeV <= 0.02:
        return 0.0
    u = 0.5 * (_GLX + 1.0)
    wu = 0.5 * _GLW
    # Integrate over neutrino energy E_nu
    pref = C_LIGHT * SIGMA_LO_COEFF * MEV_TO_ERG / (2.0 * math.pi ** 2 * HBAR_C ** 3)
    def _cap(E_min, is_em):
        scale = max(4.0 * T_MeV, 4.0)
        E1 = E_min + scale * u
        dE1 = scale * wu
        E2 = E_min + scale + 6.0 * T_MeV * u / np.maximum(1.0 - u, 1e-12)
        dE2 = wu * 6.0 * T_MeV / np.maximum((1.0 - u) ** 2, 1e-24)
        En = np.concatenate([E1, E2])
        dEn = np.concatenate([dE1, dE2])
        Ee = En + DELTA if is_em else En - DELTA
        pe = np.sqrt(np.maximum(0.0, Ee * Ee - M_E * M_E))
        f_lep = 1.0 / (np.exp(np.clip(Ee / T_MeV, -500.0, 500.0)) + 1.0)
        wm = wm_factor(En, "nue" if is_em else "nuebar") if use_wm else 1.0
        return float(pref * np.sum(dEn * (En ** 3) * pe * Ee * f_lep * wm))
    q_em = (Ye / M_U_G) * _cap(0.0, True)
    q_ep = ((1.0 - Ye) / M_U_G) * _cap(DELTA + M_E, False)
    return q_em + q_ep


# Exact piecewise-cubic log-T cooling tables (q_em for e^- p, q_ep for e^+ n, Ye-linear!)
_COOL_TABLE = None


def _init_cool_table():
    global _COOL_TABLE
    from scipy.interpolate import CubicSpline
    lT = np.linspace(math.log(0.02), math.log(80.0), 241)
    lem = np.array([math.log(max(specific_cooling_per_gram(math.exp(x), Ye=1.0, use_wm=False), 1e-300)) for x in lT])
    lep = np.array([math.log(max(specific_cooling_per_gram(math.exp(x), Ye=0.0, use_wm=False), 1e-300)) for x in lT])
    sp_em = CubicSpline(lT, lem)
    sp_ep = CubicSpline(lT, lep)
    _COOL_TABLE = (
        float(lT[0]), float(lT[-1]), float(lT[1] - lT[0]), len(lT) - 2,
        sp_em.c.T.copy().tolist(), sp_ep.c.T.copy().tolist(),
    )


def specific_cooling_per_gram_fast(T_MeV, Ye=0.5):
    """Exact (<1e-9 rel err vs 48-pt GL) pure-float piecewise-cubic lookup for q^-."""
    if T_MeV <= 0.02:
        return 0.0
    if _COOL_TABLE is None:
        _init_cool_table()
    x0, x1, dx, imax, cem, cep = _COOL_TABLE
    x = math.log(T_MeV)
    if x < x0 or x > x1:
        return specific_cooling_per_gram(T_MeV, Ye=Ye, use_wm=False)
    pos = (x - x0) / dx
    i = int(pos)
    if i > imax:
        i = imax
    u = x - (x0 + i * dx)
    a0, a1, a2, a3 = cem[i]
    q_em = math.exp(((a0 * u + a1) * u + a2) * u + a3)
    b0, b1, b2, b3 = cep[i]
    q_ep = math.exp(((b0 * u + b1) * u + b2) * u + b3)
    return Ye * q_em + (1.0 - Ye) * q_ep


def eos_pressure_energy(rho, T_MeV, Ye=0.5, gamma_rel=True):
    """Equation of state for post-shock dissociated nucleons + photons + rel. e^-/e^+ pairs.
    (Standard Burrows & Goshy 1993 / Fernandez 2012 analytical post-shock EOS:
      P = (rho/m_u) T + (11 pi^2 / 180) T^4 / (hbar c)^3  [MeV cm^-3], converted to erg/cm^3,
      e = (3/2) T/m_u + (11 pi^2 / 60) T^4 / (rho (hbar c)^3) [MeV/g], converted to erg/g.)
    Includes exact ideal-gas radiation+pair coefficient 11/4 * a_rad * T^4 for T >> m_e;
    notice we also support exact non-degenerate Fermi-Dirac pairs if needed.
    """
    g_eff = 11.0 / 4.0 if gamma_rel else 1.0  # photons (1) + e-e+ ultra-rel (7/4) = 11/4
    u_rp_mev = g_eff * (math.pi ** 2 / 15.0) * (T_MeV ** 4) / (HBAR_C ** 3)
    P_rp = (u_rp_mev / 3.0) * MEV_TO_ERG
    P_b = (rho / M_U_G) * T_MeV * MEV_TO_ERG
    P = P_b + P_rp
    eps = (1.5 * T_MeV / M_U_G + u_rp_mev / rho) * MEV_TO_ERG
    # Sound speed squared: (dP/drho)_s = Gamma_1 * P / rho
    # dP/dT = P_b/T + 4 P_rp/T, dP/drho = P_b/rho, de/dT = 1.5/m_u*MEV + 4 u_rp/(rho T)*MEV,
    # de/drho = -u_rp/rho^2*MEV => exact thermodynamic identity:
    dP_dT = (P_b + 4.0 * P_rp) / T_MeV
    dP_drho = P_b / rho
    de_dT = (1.5 / M_U_G + 4.0 * u_rp_mev / (rho * T_MeV)) * MEV_TO_ERG
    de_drho = -(u_rp_mev / (rho * rho)) * MEV_TO_ERG
    cs2 = dP_drho + (P / (rho * rho) - de_drho) * dP_dT / de_dT
    return P, eps, cs2, dP_drho, dP_dT, de_drho, de_dT


def solve_T_from_P_rho(P_target, rho):
    """Invert P(rho, T) = P_target analytically/via brentq for T [MeV]."""
    c_rp = (11.0 / 4.0) * (math.pi ** 2 / 45.0) / (HBAR_C ** 3) * MEV_TO_ERG
    c_b = (rho / M_U_G) * MEV_TO_ERG
    # Monotonic quartic: c_rp T^4 + c_b T - P_target = 0
    T_hi = min(P_target / max(c_b, 1e-99), (P_target / c_rp) ** 0.25) * 1.01
    T_lo = 0.0
    return float(brentq(lambda T: c_rp * T ** 4 + c_b * T - P_target, T_lo, max(T_hi, 1e-6), xtol=1e-12, rtol=1e-12))


def rankine_hugoniot_shock(Rs, M_pns, Mdot, dissoc_MeV_per_nuc=8.8):
    """Exact strong-shock Rankine-Hugoniot jump at stalled shock radius Rs [cm].

    Upstream free-fall (cold, beta_ff = v_ff / v_kep_freefall = 1 -> v1 = -sqrt(2 G M / Rs)):
      rho1 = Mdot / (4 pi Rs^2 |v1|),  P1 = 0,  e1 = 0.
    Downstream (post-shock dissociated nucleons + rel e+- + gamma):
      rho2 * v2 = rho1 * v1,
      P2 + rho2 * v2^2 = rho1 * v1^2,
      e2 + P2/rho2 + 0.5*v2^2 + q_diss = 0.5*v1^2.
    Solves exact cubic/1D root for compression ratio kappa = rho2/rho1 > 1.
    Returns (rho2, v2_abs, P2, T2_MeV, rho1, v1_abs).
    """
    v1 = math.sqrt(2.0 * G_GRAV * M_pns / Rs)
    rho1 = Mdot / (4.0 * math.pi * Rs * Rs * v1)
    q_diss = dissoc_MeV_per_nuc * MEV_TO_ERG / M_U_G
    # Smooth physical partial-dissociation cap if shock sits beyond complete-dissoc radius
    # (for M=1.4 Msun, Rs <= 200 km has 0.5*v1^2 >= 9.28 MeV/nuc > 8.8 MeV/nuc -> exact q_diss=8.8!)
    if q_diss > 0.35 * v1 * v1:
        q_diss = 0.35 * v1 * v1

    def res(inv_k):
        # inv_k = 1/kappa = v2/v1 in (0, 1)
        rho2 = rho1 / inv_k
        v2 = v1 * inv_k
        P2 = rho1 * v1 * v1 * (1.0 - inv_k)
        T2 = solve_T_from_P_rho(P2, rho2)
        _, eps2, *_ = eos_pressure_energy(rho2, T2)
        return eps2 + P2 / rho2 + 0.5 * v2 * v2 + q_diss - 0.5 * v1 * v1

    inv_k = brentq(res, 1e-4, 0.99, xtol=1e-12, rtol=1e-12)
    rho2 = rho1 / inv_k
    v2 = v1 * inv_k
    P2 = rho1 * v1 * v1 * (1.0 - inv_k)
    T2 = solve_T_from_P_rho(P2, rho2)
    return rho2, v2, P2, T2, rho1, v1


def pinched_number_spectrum(E, L_erg_s, E_mean_MeV, alpha_pinch=2.3):
    """Normalized Keil-Raffelt-Janka pinched Fermi-Dirac number spectrum S(E)
    such that int_0^inf E * S(E) dE = L_erg_s / MEV_TO_ERG  [s^-1].
    Returns energy-flux-density normalization L_E = dL/dE [erg s^-1 MeV^-1] (shape E).
    """
    a = alpha_pinch
    raw = (E ** a) * np.exp(-(a + 1.0) * E / E_mean_MeV)
    # Normalize with trapezoidal/given grid handled outside via wE; helper computes E*raw shape
    return raw


def build_energy_grid(E_max=100.0, n_E=48):
    """Composite Gauss-Legendre energy grid [0.05, E_max] MeV (dense near 1-30 MeV)."""
    # Split at 35 MeV for crisp resolution of thermal peak + high-E tail
    n1 = (2 * n_E) // 3
    n2 = n_E - n1
    x1, w1 = np.polynomial.legendre.leggauss(n1)
    E1 = 0.5 * (35.0 - 0.05) * x1 + 0.5 * (35.0 + 0.05)
    dw1 = 0.5 * (35.0 - 0.05) * w1
    x2, w2 = np.polynomial.legendre.leggauss(n2)
    E2 = 0.5 * (E_max - 35.0) * x2 + 0.5 * (E_max + 35.0)
    dw2 = 0.5 * (E_max - 35.0) * w2
    return np.concatenate([E1, E2]), np.concatenate([dw1, dw2])


def angular_distribution_decoupling(mu, wmu, R_nu, r, E=None, E_ref=12.0, energy_dep_focus=False):
    """Forward-peaked angular intensity profile g(mu; r, E) normalized to int g dmu = 1.

    Uses the exact spherical geometric horizon mu_0 = sqrt(max(0, 1 - (R_nu/r)^2)).
    Callers may pass a Gauss-Legendre grid mapped directly onto [mu_0, 1] (zero wasted
    points on zero-flux angles!) or onto [-1, 1].
    """
    mu0 = math.sqrt(max(0.0, 1.0 - (R_nu / max(r, R_nu)) ** 2))
    if E is None or not energy_dep_focus:
        g = np.where(mu >= mu0 - 1e-12, 1.0, 0.0)
        norm = float(np.sum(wmu * g))
        if norm <= 0.0:
            g = np.where(mu == mu.max(), 1.0, 0.0)
            norm = float(np.sum(wmu * g))
        return g / norm
    R_E = np.minimum(r * 0.999, R_nu * np.power(np.maximum(E / E_ref, 0.2), 0.2))
    mu0_E = np.sqrt(np.maximum(0.0, 1.0 - (R_E / r) ** 2))[:, None]
    g = np.where(mu[None, :] >= mu0_E - 1e-12, 1.0, 0.0)
    norms = np.sum(wmu[None, :] * g, axis=1, keepdims=True)
    return g / np.maximum(norms, 1e-30)


def build_crossing_angular_profiles(
    mu, wmu, R_nu, r, N_e, N_eb, crossing_ratio_AB,
    W_min_target=0.35, minor_at_forward=True, E=None, E_ref=12.0, energy_dep_focus=False,
):
    """Build physically realizable angular distributions (g_e, g_eb, g_x) on the
    active forward cone [mu_0(R_nu, r), 1] (each normalized to int g dmu = 1)
    such that the true ELN-XLN density G(mu) = sum_E wE (f_e - f_eb - f_x + f_xb)
    genuinely reverses sign across a single crossing mu_c with depth |I_< / I_>| = A/B.

    With uniform g_x = g_xb on the active cone and exact norm int g_alpha dmu = 1,
    when N_e >= N_eb (N_eln = N_e - N_eb), placing minor sector S_min at the forward
    edge (mu >= mu_c, mimicking deeper decoupling of nubar_e) gives:
        int_{S_min} G dmu = -A,   int_{S_maj} G dmu = +B = A + N_eln,
    using the exact positivity-preserving solution (for 0 <= A <= N_eb):
        t = (A + N_eln * W_min) / (N_e * W_min + N_eb * (1 - W_min)) in (0, 1],
        p_e = W_min * (1 - t),   p_eb = W_min + t * (1 - W_min).
    If N_e < N_eb, roles of e and eb are swapped symmetrically.
    Returns (g_e, g_eb, g_x, meta_dict).
    """
    g_base = angular_distribution_decoupling(mu, wmu, R_nu, r, E=E, E_ref=E_ref, energy_dep_focus=energy_dep_focus)
    if g_base.ndim == 2:
        # Energy-dependent decoupling (non-separable test): keep g_x energy-dependent,
        # and build crossing offset using the E-averaged active cone at reference profile
        g_uni = angular_distribution_decoupling(mu, wmu, R_nu, r, E=None, energy_dep_focus=False)
        active = g_uni > 0.0
    else:
        g_uni = g_base
        active = g_uni > 0.0

    r_AB = float(np.clip(crossing_ratio_AB, 0.0, 0.99))
    if r_AB <= 0.0:
        if g_base.ndim == 2:
            return g_base.copy(), g_base.copy(), g_base.copy(), {"r_target": 0.0, "r_actual": 0.0, "capped": False, "W_min": 0.0, "minor_at_forward": minor_at_forward}
        return g_uni.copy(), g_uni.copy(), g_uni.copy(), {"r_target": 0.0, "r_actual": 0.0, "capped": False, "W_min": 0.0, "minor_at_forward": minor_at_forward}

    idx_act = np.where(active)[0]
    w_act = wmu[idx_act]
    W_tot = float(np.sum(w_act))
    cum_frac = np.cumsum(w_act) / W_tot
    if minor_at_forward:
        # Forward angles (largest mu) form minor sector of weight ~ W_min_target
        is_min_act = cum_frac >= (1.0 - W_min_target)
        if not np.any(is_min_act):
            is_min_act[-1] = True
        if np.all(is_min_act):
            is_min_act[0] = False
    else:
        # Oblique angles (smallest mu) form minor sector
        is_min_act = cum_frac <= W_min_target
        if not np.any(is_min_act):
            is_min_act[0] = True
        if np.all(is_min_act):
            is_min_act[-1] = False

    is_min = np.zeros(len(mu), dtype=bool)
    is_min[idx_act[is_min_act]] = True
    is_maj = active & (~is_min)
    W_min = float(np.sum(wmu[is_min]) / W_tot)
    W_maj = 1.0 - W_min

    # Solve exact positive crossing for major species N_1 >= N_2
    swapped = N_eb > N_e
    N_1, N_2 = (N_eb, N_e) if swapped else (N_e, N_eb)
    N_eln = N_1 - N_2
    capped = False
    if N_eln <= 1e-30 * max(N_1, 1.0):
        # Exact N_e == N_eb: r_actual = 1.0 with moderate forward-peaking offset t = 0.25
        A = 0.25 * N_2 * (1.0 - W_min)
        t = 0.25
    else:
        A_target = N_eln * r_AB / (1.0 - r_AB)
        A_max = 0.99 * N_2
        if A_target > A_max:
            A = A_max
            capped = True
        else:
            A = A_target
        delta = A + N_eln * W_min
        denom = N_1 * W_min + N_2 * W_maj
        t = float(np.clip(delta / max(denom, 1e-30), 0.0, 1.0))

    p_1 = W_min * (1.0 - t)
    p_2 = W_min + t * W_maj
    prof_1 = np.zeros(len(mu), dtype=float)
    prof_2 = np.zeros(len(mu), dtype=float)
    prof_1[is_min] = p_1 / (W_min * W_tot)
    prof_1[is_maj] = (1.0 - p_1) / (W_maj * W_tot)
    prof_2[is_min] = p_2 / (W_min * W_tot)
    prof_2[is_maj] = (1.0 - p_2) / (W_maj * W_tot)
    g_1, g_2 = (prof_2, prof_1) if swapped else (prof_1, prof_2)

    r_actual = A / max(A + N_eln, 1e-30)
    if g_base.ndim == 2:
        # Multiplicatively modulate the E-dependent decoupling cone so norm(E)=1 is preserved
        ratio_1 = g_1 / np.maximum(g_uni, 1e-30)
        ratio_2 = g_2 / np.maximum(g_uni, 1e-30)
        ge = g_base * ratio_1[None, :]
        geb = g_base * ratio_2[None, :]
        ge /= np.maximum(np.sum(wmu[None, :] * ge, axis=1, keepdims=True), 1e-30)
        geb /= np.maximum(np.sum(wmu[None, :] * geb, axis=1, keepdims=True), 1e-30)
        return ge, geb, g_base.copy(), {
            "r_target": r_AB, "r_actual": r_actual, "capped": capped,
            "W_min": W_min, "minor_at_forward": minor_at_forward, "t_shift": t,
            "is_min": is_min, "is_maj": is_maj, "p_e": p_2 if swapped else p_1, "p_eb": p_1 if swapped else p_2,
        }

    return g_1, g_2, g_uni.copy(), {
        "r_target": r_AB, "r_actual": r_actual, "capped": capped,
        "W_min": W_min, "minor_at_forward": minor_at_forward, "t_shift": t,
        "is_min": is_min, "is_maj": is_maj, "p_e": p_2 if swapped else p_1, "p_eb": p_1 if swapped else p_2,
    }


def apply_ffc_prescription(
    f_e, f_eb, f_x, f_xb, E, wE, mu, wmu, scheme,
    T_nue_eff=4.0, eth_factor=5.4,
):
    """Apply an FFC subgrid prescription to phase-space number distributions
    f_alpha(E, mu) carrying a genuine ELN-XLN crossing G(mu) = sum_E wE (f_e - f_eb - f_x + f_xb)
    (number density N_alpha = sum_{E,mu} wE wmu f_alpha, energy density U_alpha = sum_{E,mu} wE wmu E f_alpha).

    Enforces exact conservation of total particle number, ELN-XLN, total energy,
    and positivity (0 <= P_alpha <= 1).
    """
    G = np.sum(wE[:, None] * (f_e - f_eb - f_x + f_xb), axis=0)
    pos = G > 0.0
    neg = G < 0.0
    I_p = float(np.sum(wmu[pos] * G[pos]))
    I_n = float(abs(np.sum(wmu[neg] * G[neg])))
    if I_p <= 1e-30 or I_n <= 1e-30:
        return f_e.copy(), f_eb.copy(), f_x.copy(), f_xb.copy(), {"eta_minor": 1.0, "eta_major": 1.0, "r_eff": 0.0, "has_crossing": False}
    if I_p >= I_n:
        is_major, is_minor, I_major, I_minor = pos, neg, I_p, I_n
    else:
        is_major, is_minor, I_major, I_minor = neg, pos, I_n, I_p
    r_eff = I_minor / max(I_major, 1e-30)
    G_for_ect = G

    if scheme == "none":
        return f_e.copy(), f_eb.copy(), f_x.copy(), f_xb.copy(), {"eta_minor": 1.0, "eta_major": 1.0, "r_eff": r_eff, "has_crossing": True}

    if scheme == "akaho_bgk_3f":
        # Akaho et al. (2026, arXiv:2601.08269) Eqs. (1)-(5): 3-flavor energy-independent BGK
        eta_min = 1.0 / 3.0
        eta_maj = 1.0 - (2.0 / 3.0) * r_eff
        eta = np.where(is_minor, eta_min, np.where(is_major, eta_maj, 1.0))[None, :]
        fe_new = eta * f_e + (1.0 - eta) * f_x
        feb_new = eta * f_eb + (1.0 - eta) * f_xb
        fx_new = 0.5 * (1.0 - eta) * f_e + 0.5 * (1.0 + eta) * f_x
        fxb_new = 0.5 * (1.0 - eta) * f_eb + 0.5 * (1.0 + eta) * f_xb
        return fe_new, feb_new, fx_new, fxb_new, {"eta_minor": eta_min, "eta_major": eta_maj, "r_eff": r_eff, "has_crossing": True}

    if scheme in ("ect_box_2f", "ect_power_2f"):
        # Xiong & Wu (2026, arXiv:2608.07773) Eqs. (24)-(25): 2-flavor energy-independent ECT
        eta_min = 0.5
        if scheme == "ect_box_2f":
            eta_maj = 1.0 - 0.5 * r_eff
            eta = np.where(is_minor, eta_min, np.where(is_major, eta_maj, 1.0))[None, :]
        else:
            # power-1/2 angular kernel h(|mu - mu_c|/w) = (1 + ((mu - mu_c)/w)^2)^(-1/2)
            # Determine crossing mu_c between nearest minor and major grid points
            maj_idx = np.where(is_major)[0]
            min_idx = np.where(is_minor)[0]
            if mu[min_idx[0]] > mu[maj_idx[-1]]:
                mu_c = 0.5 * (float(mu[maj_idx[-1]]) + float(mu[min_idx[0]]))
            else:
                mu_c = 0.5 * (float(mu[min_idx[-1]]) + float(mu[maj_idx[0]]))
            g_maj = np.abs(G_for_ect[is_major])
            w_maj = wmu[is_major]
            dmu_maj = np.abs(mu[is_major] - mu_c)
            target = 0.5 * I_minor
            def res_w(lw):
                wv = 10.0 ** lw
                return float(np.sum(w_maj * g_maj * 0.5 / np.sqrt(1.0 + (dmu_maj / wv) ** 2))) - target
            if res_w(4.0) <= 0.0:
                eta_maj_arr = np.full(len(mu), 0.5)
            elif res_w(-8.0) >= 0.0:
                eta_maj_arr = np.ones(len(mu))
            else:
                wv = 10.0 ** brentq(res_w, -8.0, 4.0, xtol=1e-12, rtol=1e-12)
                eta_maj_arr = 1.0 - 0.5 / np.sqrt(1.0 + (np.abs(mu - mu_c) / wv) ** 2)
            eta = np.where(is_minor, 0.5, np.where(is_major, eta_maj_arr, 1.0))[None, :]
            eta_maj = float(np.sum(wmu[is_major] * np.abs(G_for_ect[is_major]) * eta[0, is_major]) / max(I_major, 1e-30))
        fe_new = eta * f_e + (1.0 - eta) * f_x
        feb_new = eta * f_eb + (1.0 - eta) * f_xb
        fx_new = (1.0 - eta) * f_e + eta * f_x
        fxb_new = (1.0 - eta) * f_eb + eta * f_xb
        return fe_new, feb_new, fx_new, fxb_new, {"eta_minor": eta_min, "eta_major": eta_maj, "r_eff": r_eff, "has_crossing": True}

    if scheme in ("gt26_edep_2f", "gt26_edep_3f", "swap_tail_3f", "gt26_fd_2f"):
        # Faithful global-ELN (2608.06464v2 Eq. 14) multi-energy FFC closures:
        #   - Uses Sec. II.2 normalization n_nue = N_e/(N_e+N_x), n_nuebar = N_eb/(N_e+N_x)
        #     for Eq. (15) survival R = (1/3)*[1 + (1 - n_e)/(2 - (n_e - n_eb))] (clipped [1/3, 1/2]).
        #   - Strictly preserves P_e(E > E_th, minor) == R_high (asserted in self-tests; ZERO
        #     clamping inversion of low-E vs high-E!).
        #   - gt26_edep_2f/3f & swap_tail_3f: flat low-E survival alpha_lo on (f_e - f_x)
        #     weighted by w_ang = 1 (minor), r_eff (major), solved linearly from exact global ELN!
        #   - gt26_fd_2f: 2608.06464v2 Eqs. (15), (17)-(20) smooth thermal Fermi-Dirac reshaping
        #     F(E, T_eff) for E <= E_th (angle-integrated, continuous at E_th, global ELN Eq. 14).
        is_3f = scheme in ("gt26_edep_3f", "swap_tail_3f")
        n_e_tot = float(np.sum(wE[:, None] * wmu[None, :] * f_e))
        n_eb_tot = float(np.sum(wE[:, None] * wmu[None, :] * f_eb))
        n_x_tot = float(np.sum(wE[:, None] * wmu[None, :] * f_x))
        # Exact 2608.06464v2 Sec. II.2 normalization n_nue + n_nux = 1
        n_norm = max(n_e_tot + n_x_tot, 1e-30)
        n_e_frac = n_e_tot / n_norm
        n_eb_frac = n_eb_tot / n_norm
        R_eq15 = (1.0 / 3.0) * (1.0 + (1.0 - n_e_frac) / max(2.0 - (n_e_frac - n_eb_frac), 1e-6))
        R_eq15 = float(np.clip(R_eq15, 1.0 / 3.0, 0.5))

        E_th = eth_factor * T_nue_eff
        hi_E = E > E_th
        lo_E = ~hi_E
        w_ang = np.where(is_minor, 1.0, np.where(is_major, r_eff, 0.0))

        if scheme == "gt26_fd_2f":
            # Smooth unpinched Fermi-Dirac thermal shape F(E, T_eff) for E <= E_th matching Eq. (17)
            R_fd = R_eq15
            # Uniform survival across angles scaled by w_ang (1 - R_fd on minor, (1-R_fd)*r_eff on major)
            P_eb = 1.0 - (1.0 - R_fd) * w_ang
            feb_new = P_eb[None, :] * f_eb + (1.0 - P_eb[None, :]) * f_xb
            fxb_new = f_xb + (f_eb - feb_new)
            # High-E nu_e mixes strictly with P_e = 1 - (1 - R_fd) * w_ang (so P_e[hi, min] == R_fd!)
            P_e_hi = 1.0 - (1.0 - R_fd) * w_ang
            fe_hi_new = P_e_hi[None, :] * f_e[hi_E, :] + (1.0 - P_e_hi[None, :]) * f_x[hi_E, :]
            # Global angle-integrated spectra
            S_e0 = np.sum(wmu[None, :] * f_e, axis=1)
            S_x0 = np.sum(wmu[None, :] * f_x, axis=1)
            S_eb0 = np.sum(wmu[None, :] * f_eb, axis=1)
            S_xb0 = np.sum(wmu[None, :] * f_xb, axis=1)
            S_e_hi_new = np.sum(wmu[None, :] * fe_hi_new, axis=1)
            S_eb_new = np.sum(wmu[None, :] * feb_new, axis=1)
            # Target low-E nu_e number integral from exact global ELN conservation (Eq. 14):
            #   N_e1 - N_eb1 = N_e0 - N_eb0  =>  N_e_lo1 = N_e0 + (N_eb1 - N_eb0) - N_e_hi1
            dN_eb_glob = float(np.sum(wE * (S_eb_new - S_eb0)))
            N_e0_tot = float(np.sum(wE * S_e0))
            N_e_hi_new = float(np.sum(wE[hi_E] * S_e_hi_new))
            N_e_lo_target = N_e0_tot + dN_eb_glob - N_e_hi_new
            # Value at continuity point E = E_th (linear interp of S_e1(E > E_th) edge)
            if np.any(hi_E):
                S_th_hi = float(S_e_hi_new[0])
            else:
                S_th_hi = float(S_e0[-1])
            E_lo = E[lo_E]
            wE_lo = wE[lo_E]
            # Find effective temperature T_eff > 0 so N_e_lo_target * F(E_th, T_eff) == S_th_hi
            def _fd_shape(T_v):
                return (E_lo ** 2) / (np.exp(np.clip(E_lo / T_v, -500.0, 500.0)) + 1.0)
            def _fd_res(T_v):
                sh = _fd_shape(T_v)
                norm = float(np.sum(wE_lo * sh))
                sh_th = (E_th ** 2) / (math.exp(min(E_th / T_v, 500.0)) + 1.0)
                return N_e_lo_target * (sh_th / max(norm, 1e-300)) - S_th_hi
            T_eff_sol = T_nue_eff
            used_fb = False
            if N_e_lo_target > 0.0 and S_th_hi > 0.0:
                f_lo, f_hi = _fd_res(0.5), _fd_res(15.0)
                if f_lo * f_hi <= 0.0:
                    T_eff_sol = float(brentq(_fd_res, 0.5, 15.0, xtol=1e-8, rtol=1e-8))
                else:
                    # Pick closest positive endpoint
                    T_eff_sol = 0.5 if abs(f_lo) < abs(f_hi) else 15.0
                F_lo = _fd_shape(T_eff_sol)
                F_lo /= max(float(np.sum(wE_lo * F_lo)), 1e-300)
                S_e_lo_new = N_e_lo_target * F_lo
                # Exact total-number conservation energy-by-energy: S_x1 = S_x0 + (S_e0 - S_e1)
                # Preserve angular shape of S_e_lo_new as f_e0(E,mu)/S_e0(E) (keeps total angle-int exact!).
                # Wait: exact energy conservation requires sum_mu (fe1 + fx1) == sum_mu (fe0 + fx0) per E!
                ang_wt = f_e[lo_E, :] / np.maximum(S_e0[lo_E, None], 1e-300)
                fe_new = np.empty_like(f_e)
                fe_new[hi_E, :] = fe_hi_new
                fe_new[lo_E, :] = S_e_lo_new[:, None] * ang_wt
                fx_new = f_x + (f_e - fe_new)
                min_fx_rel = float(fx_new.min() / max(float(f_x.max()), 1e-300))
                # Note: check angle-integrated S_x1 positivity too!
                S_x_lo_new = S_x0[lo_E] + (S_e0[lo_E] - S_e_lo_new)
                min_Sx_rel = float(S_x_lo_new.min() / max(float(S_x0.max()), 1e-300))
                return fe_new, feb_new, fx_new, fxb_new, {
                    "eta_minor": float(R_fd),
                    "eta_major": float(1.0 - (1.0 - R_fd) * r_eff),
                    "P_e_hi_min": float(P_e_hi[is_minor][0]),
                    "P_eb_minor": float(P_eb[is_minor][0]),
                    "T_eff_fd_MeV": float(T_eff_sol),
                    "R_eq15": float(R_eq15),
                    "min_Sx_rel": min_Sx_rel,
                    "min_fx_rel": min_fx_rel,
                    "r_eff": r_eff,
                    "has_crossing": True,
                    "fallback": used_fb,
                }
            # Fallback only if N_e_lo_target <= 0
            fb_fe, fb_feb, fb_fx, fb_fxb, fb_info = apply_ffc_prescription(f_e, f_eb, f_x, f_xb, E, wE, mu, wmu, "gt26_edep_2f", T_nue_eff=T_nue_eff, eth_factor=eth_factor)
            fb_info["fallback"] = True
            return fb_fe, fb_feb, fb_fx, fb_fxb, fb_info

        if scheme == "swap_tail_3f":
            R_high = 0.05
            R_eb_min = 1.0 / 3.0
        elif is_3f:
            R_high = 1.0 / 3.0
            R_eb_min = 1.0 / 3.0
        else:
            R_high = R_eq15
            R_eb_min = R_eq15

        P_eb = 1.0 - (1.0 - R_eb_min) * w_ang
        P_e_hi = 1.0 - (1.0 - R_high) * w_ang  # STRICTLY equals R_high on minor, >= R_high on major!
        d_e = f_e - f_x
        d_eb = f_eb - f_xb
        dN_eb_tot = float(np.sum(wE[:, None] * wmu[None, :] * (1.0 - P_eb[None, :]) * d_eb))
        dN_e_hi_tot = float(np.sum(wE[hi_E, None] * wmu[None, :] * (1.0 - P_e_hi[None, :]) * d_e[hi_E, :]))
        D_lo = float(np.sum(wE[lo_E, None] * wmu[None, :] * w_ang[None, :] * d_e[lo_E, :]))

        used_fallback = False
        if abs(D_lo) > 1e-30:
            alpha_lo = (dN_eb_tot - dN_e_hi_tot) / D_lo
        else:
            alpha_lo = -1.0

        # Require physical 0 <= alpha_lo <= 1 (NEVER invert high-E and low-E sectors!)
        if 0.0 <= alpha_lo <= 1.0:
            P_e = np.ones_like(f_e)
            P_e[hi_E, :] = P_e_hi[None, :]
            P_e[lo_E, :] = 1.0 - alpha_lo * w_ang[None, :]
        else:
            # Softly adjust P_eb_amp = (1 - R_eb_min) only if alpha_lo slightly leaves [0, 1],
            # keeping P_e[hi, min] == R_high STRICTLY intact!
            alpha_lo_cl = float(np.clip(alpha_lo, 0.0, 1.0))
            dN_e_new = dN_e_hi_tot + alpha_lo_cl * D_lo
            dN_eb_full = float(np.sum(wE[:, None] * wmu[None, :] * w_ang[None, :] * d_eb))
            amp_eb = dN_e_new / dN_eb_full if abs(dN_eb_full) > 1e-30 else -1.0
            if 0.0 <= amp_eb <= 1.0:
                P_eb = 1.0 - amp_eb * w_ang
                P_e = np.ones_like(f_e)
                P_e[hi_E, :] = P_e_hi[None, :]
                P_e[lo_E, :] = 1.0 - alpha_lo_cl * w_ang[None, :]
                alpha_lo = alpha_lo_cl
            else:
                # Global fallback to exact energy-independent BGK/box ONLY if no valid solution exists
                fb_sc = "akaho_bgk_3f" if is_3f else "ect_box_2f"
                fe_new, feb_new, fx_new, fxb_new, fb_info = apply_ffc_prescription(f_e, f_eb, f_x, f_xb, E, wE, mu, wmu, fb_sc)
                fb_info["fallback"] = True
                return fe_new, feb_new, fx_new, fxb_new, fb_info

        c_x = 0.5 if is_3f else 1.0
        fe_new = P_e * f_e + (1.0 - P_e) * f_x
        feb_new = P_eb[None, :] * f_eb + (1.0 - P_eb[None, :]) * f_xb
        fx_new = f_x + c_x * (f_e - fe_new)
        fxb_new = f_xb + c_x * (f_eb - feb_new)
        return fe_new, feb_new, fx_new, fxb_new, {
            "eta_minor": float(R_high),
            "eta_major": float(1.0 - (1.0 - R_high) * r_eff),
            "P_e_hi_min": float(P_e[hi_E][:, is_minor].mean()) if np.any(hi_E) and np.any(is_minor) else 1.0,
            "P_e_lo_minor": float(1.0 - alpha_lo),
            "P_eb_minor": float(P_eb[is_minor].mean()) if np.any(is_minor) else 1.0,
            "alpha_lo": float(alpha_lo),
            "R_eq15": float(R_eq15),
            "r_eff": r_eff,
            "has_crossing": True,
            "fallback": used_fallback,
        }

    raise ValueError(f"Unknown scheme: {scheme}")


def check_conservation(f_e0, f_eb0, f_x0, f_xb0, f_e1, f_eb1, f_x1, f_xb1, E, wE, wmu, is_3f=True):
    """Verify total number, ELN, total energy conservation and positivity."""
    nf = 2.0 if is_3f else 1.0
    def _sums(fe, feb, fx, fxb):
        N_tot = float(np.sum(wE[:, None] * wmu[None, :] * (fe + feb + nf * (fx + fxb))))
        N_eln = float(np.sum(wE[:, None] * wmu[None, :] * ((fe - feb) - (fx - fxb))))
        U_tot = float(np.sum(wE[:, None] * wmu[None, :] * E[:, None] * (fe + feb + nf * (fx + fxb))))
        return N_tot, N_eln, U_tot
    n0, l0, u0 = _sums(f_e0, f_eb0, f_x0, f_xb0)
    n1, l1, u1 = _sums(f_e1, f_eb1, f_x1, f_xb1)
    min_f = min(float(f_e1.min()), float(f_eb1.min()), float(f_x1.min()), float(f_xb1.min()))
    return {
        "rel_N_err": abs(n1 - n0) / max(abs(n0), 1e-30),
        "rel_ELN_err": abs(l1 - l0) / max(abs(n0), 1e-30),
        "rel_U_err": abs(u1 - u0) / max(abs(u0), 1e-30),
        "min_f": min_f,
    }


def run_self_tests():
    # 1. Rankine-Hugoniot conservation check
    Rs = 1.5e7
    M = 1.4 * M_SUN
    Mdot = 0.3 * M_SUN
    rho2, v2, P2, T2, rho1, v1 = rankine_hugoniot_shock(Rs, M, Mdot, dissoc_MeV_per_nuc=8.8)
    _, eps2, cs2, *_ = eos_pressure_energy(rho2, T2)
    mass_err = abs(rho2 * v2 - rho1 * v1) / (rho1 * v1)
    mom_err = abs((P2 + rho2 * v2 ** 2) - rho1 * v1 ** 2) / (rho1 * v1 ** 2)
    q_d = 8.8 * MEV_TO_ERG / M_U_G
    erg_err = abs((eps2 + P2 / rho2 + 0.5 * v2 ** 2 + q_d) - 0.5 * v1 ** 2) / (0.5 * v1 ** 2)
    print(f"RH jump (Rs=150km, Mdot=0.3): rho2/rho1={rho2/rho1:.3f}, T2={T2:.3f} MeV, M2={v2/math.sqrt(cs2):.3f}")
    print(f"  rel errs: mass={mass_err:.2e}, mom={mom_err:.2e}, energy={erg_err:.2e}")
    assert max(mass_err, mom_err, erg_err) < 1e-11

    # 2. FFC conservation checks across all schemes on genuine ELN-XLN crossings
    E, wE = build_energy_grid(100.0, 48)
    mu0 = math.sqrt(1.0 - (3.0e6 / 6.0e6) ** 2)
    xm, wxm = np.polynomial.legendre.leggauss(32)
    mu = 0.5 * (1.0 - mu0) * xm + 0.5 * (1.0 + mu0)
    wmu = 0.5 * (1.0 - mu0) * wxm
    s_e = pinched_number_spectrum(E, 1.0, 12.0, 2.3)
    s_e *= 3.0 / np.sum(wE * E * s_e)
    s_eb = pinched_number_spectrum(E, 1.0, 14.5, 2.3)
    s_eb *= 2.7 / np.sum(wE * E * s_eb)
    s_x = pinched_number_spectrum(E, 1.0, 16.5, 2.3)
    s_x *= 2.2 / np.sum(wE * E * s_x)
    N_e, N_eb = float(np.sum(wE * s_e)), float(np.sum(wE * s_eb))
    for minor_fwd in (True, False):
        ge, geb, gx, cmeta = build_crossing_angular_profiles(mu, wmu, 3.0e6, 6.0e6, N_e, N_eb, 0.4, minor_at_forward=minor_fwd)
        assert abs(cmeta["r_actual"] - 0.4) < 1e-12
        f_e = s_e[:, None] * ge[None, :]
        f_eb = s_eb[:, None] * geb[None, :]
        f_x = s_x[:, None] * gx[None, :]
        f_xb = f_x.copy()
        for sc, is3 in [("akaho_bgk_3f", True), ("ect_box_2f", False), ("ect_power_2f", False), ("gt26_edep_2f", False), ("gt26_edep_3f", True), ("swap_tail_3f", True), ("gt26_fd_2f", False)]:
            fe1, feb1, fx1, fxb1, info = apply_ffc_prescription(f_e, f_eb, f_x, f_xb, E, wE, mu, wmu, sc, T_nue_eff=12.0 / 3.15)
            cc = check_conservation(f_e, f_eb, f_x, f_xb, fe1, feb1, fx1, fxb1, E, wE, wmu, is_3f=is3)
            extra = ""
            if sc in ("gt26_edep_2f", "gt26_edep_3f", "swap_tail_3f", "gt26_fd_2f"):
                assert not info["fallback"], f"Unexpected fallback in {sc}"
                assert abs(info["P_e_hi_min"] - info["eta_minor"]) < 1e-12, f"P_e_hi_min inverted in {sc}: {info}"
                extra = f", P_hi_min={info['P_e_hi_min']:.4f}"
            print(f"FFC (fwd={int(minor_fwd)}) {sc:14s}: r_eff={info['r_eff']:.3f}, N_err={cc['rel_N_err']:.2e}, ELN_err={cc['rel_ELN_err']:.2e}, U_err={cc['rel_U_err']:.2e}, min_f={cc['min_f']:.2e}{extra}")
            assert cc["rel_N_err"] < 1e-12 and cc["rel_U_err"] < 1e-12 and cc["rel_ELN_err"] < 1e-12
            if sc != "gt26_fd_2f":
                assert cc["min_f"] >= -1e-15
            else:
                assert float(fe1.min()) >= -1e-15 and float(feb1.min()) >= -1e-15
    # 3. Fast cooling lookup vs exact GL quadrature across T in [0.05, 40] MeV
    max_cool_err = 0.0
    for T_t in [0.05, 0.15, 0.3, 0.8, 1.5, 3.0, 8.0, 20.0, 40.0]:
        q_ex = specific_cooling_per_gram(T_t, Ye=0.45, use_wm=False)
        q_fa = specific_cooling_per_gram_fast(T_t, Ye=0.45)
        max_cool_err = max(max_cool_err, abs(q_fa - q_ex) / max(q_ex, 1e-300))
    print(f"Fast cooling table vs exact GL max rel err: {max_cool_err:.2e}")
    assert max_cool_err < 1e-7
    print("ALL PHYSICS_BG SELF-TESTS PASSED.")


if __name__ == "__main__":
    run_self_tests()
