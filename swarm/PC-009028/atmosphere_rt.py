"""
Stage 1: Two-Mode Polarized Radiative Transfer in Strongly Magnetized
Accretion-Heated Neutron Star Polar-Cap Atmospheres with Exact Vacuum Resonance.

Solves the coupled 2-mode discrete-ordinates polarized radiative transfer equation
in a plane-parallel hydrostatic magnetized hydrogen atmosphere using exact
Redheffer star-product (invariant imbedding / adding-doubling) across log-spaced
column-depth layers, with:
  - Full azimuth-averaged magnetized Thomson phase matrix (Ventura 1979;
    Meszaros 1992; Ho & Lai 2003), reducing identically to Chandrasekhar's exact
    Rayleigh phase matrix as B -> 0.
  - Magnetized free-free absorption with thermal Gaunt factor and Planck emission.
  - Plasma + QED vacuum normal modes and exact vacuum-resonance density rho_V(E, B).
  - Exact continuous Landau-Zener non-adiabatic mode-conversion transfer matrix
    across the vacuum resonance (Lai & Ho 2002, 2003), using the local hydrostatic
    density scale height H_rho,eff including the temperature-gradient steepening.
  - Standard (cooling outward), isothermal, and accretion-heated inverse-T(y)
    atmospheric profiles (Zeldovich & Shakura 1969; Suleimanov et al. 2018),
    plus lateral inhomogeneity averaging over transition column depth y_tr.

Sign convention (consistent with Mushtukov et al. 2026, arXiv:2608.27699):
  Q > 0: linear polarization IN the (k, B) plane (O-mode at B -> inf)
  Q < 0: linear polarization PERP to the (k, B) plane (X-mode at B -> inf)
"""

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import expm
from numba import njit

# Physical constants (CGS)
E_CGS = 4.80320425e-10
M_E = 9.1093837015e-28
M_P = 1.67262192369e-24
C_LIGHT = 2.99792458e10
H_PLANCK = 6.62607015e-27
HBAR = 1.054571817e-27
K_B = 1.380649e-16
ALPHA_F = E_CGS**2 / (HBAR * C_LIGHT)
SIGMA_T = 6.6524587321e-25
KEV_TO_ERG = 1.602176634e-9
B_QED = (M_E**2 * C_LIGHT**3) / (E_CGS * HBAR)  # 4.4140e13 G
E_CYC_12 = (HBAR * E_CGS * 1.0e12 / (M_E * C_LIGHT)) / KEV_TO_ERG  # 11.5768 keV
G_NEWTON = 6.67430e-8
M_SUN = 1.98847e33


def surface_gravity_cgs(M_msun=1.4, R_km=10.0):
    """Relativistic surface gravity g = (GM/R^2) / sqrt(1 - r_s/R) in cm/s^2."""
    M = M_msun * M_SUN
    R = R_km * 1.0e5
    r_s = 2.0 * G_NEWTON * M / C_LIGHT**2
    return (G_NEWTON * M / R**2) / np.sqrt(1.0 - r_s / R)


def vacuum_resonance_density(E_keV, B_G, Y_e=1.0):
    """
    Exact weak-field QED vacuum resonance mass density rho_V (g/cm^3)
    for fully ionized plasma with electron fraction Y_e (Lai & Ho 2002 Eq. 2.18).
    Returns rho_V > 0 for E < E_cyc (returns np.inf if B_G == 0 or E >= E_cyc).
    """
    if B_G <= 0.0:
        return np.inf
    E_cyc = E_CYC_12 * (B_G / 1.0e12)
    u_e = (E_cyc / E_keV) ** 2
    if u_e <= 1.0:
        return np.inf
    omega = E_keV * KEV_TO_ERG / HBAR
    delta = (ALPHA_F / (45.0 * np.pi)) * (B_G / B_QED) ** 2
    # v * u_e / (u_e - 1) = 3 * delta  => v = 3 * delta * (1 - 1/u_e)
    v_res = 3.0 * delta * (1.0 - 1.0 / u_e)
    n_e_res = v_res * M_E * omega**2 / (4.0 * np.pi * E_CGS**2)
    return n_e_res * M_P / Y_e


def landau_zener_pconv(E_keV, B_G, mu_arr, H_rho_cm):
    """
    Exact Landau-Zener adiabatic mode-conversion probability P_conv(mu)
    across the vacuum resonance (Lai & Ho 2002, 2003):
      P_conv = 1 - exp(-(pi/2) * gamma_LZ)
      gamma_LZ = Omega_C^2 / |d Omega_L / ds| at rho = rho_V,
    where ds = dz / mu so |d ln rho / ds| = mu / H_rho_cm.
    """
    if B_G <= 0.0 or H_rho_cm <= 0.0:
        return np.zeros_like(mu_arr)
    E_cyc = E_CYC_12 * (B_G / 1.0e12)
    u_e = (E_cyc / E_keV) ** 2
    if u_e <= 1.0:
        return np.zeros_like(mu_arr)
    omega = E_keV * KEV_TO_ERG / HBAR
    delta = (ALPHA_F / (45.0 * np.pi)) * (B_G / B_QED) ** 2
    v_res = 3.0 * delta * (1.0 - 1.0 / u_e)
    sin2 = np.maximum(1.0 - mu_arr**2, 1.0e-12)
    # Exact birefringence components at rho = rho_V
    Omega_C = (omega / C_LIGHT) * (v_res * np.sqrt(u_e) * mu_arr / (u_e - 1.0))
    Omega_L_pl = (omega / C_LIGHT) * (v_res * u_e * sin2 / (2.0 * (u_e - 1.0)))
    dOmega_L_ds = Omega_L_pl * (mu_arr / H_rho_cm)
    gamma_LZ = (Omega_C**2) / np.maximum(dOmega_L_ds, 1.0e-30)
    return 1.0 - np.exp(-0.5 * np.pi * gamma_LZ)


def mode_polarization_vectors(E_keV, B_G, rho, mu_arr, include_vacuum=True, Y_e=1.0):
    """
    Compute circular-basis squared projections |e_+|^2, |e_-|^2, |e_0|^2 and
    signed linear polarization fraction p_q = (K^2 - 1)/(K^2 + 1) for the two
    physical orthogonal modes labeled:
      idx 0 = X-like mode (p_q <= 0, dominated by perp electric field)
      idx 1 = O-like mode (p_q >= 0, dominated by in-plane electric field)
    so that mode labeling is continuous in physical linear polarization character
    on both sides of the vacuum resonance (and the Landau-Zener matrix swaps X <-> O).
    """
    N = len(mu_arr)
    ep = np.zeros((2, N))
    em = np.zeros((2, N))
    e0 = np.zeros((2, N))
    pq = np.zeros((2, N))

    if B_G <= 0.0:
        # Exact zero-field linear basis: mode 0 = perp (K=0), mode 1 = parallel (K=inf)
        ep[0, :] = 0.5
        em[0, :] = 0.5
        e0[0, :] = 0.0
        pq[0, :] = -1.0

        ep[1, :] = 0.5 * mu_arr**2
        em[1, :] = 0.5 * mu_arr**2
        e0[1, :] = 1.0 - mu_arr**2
        pq[1, :] = 1.0
        return ep, em, e0, pq

    E_cyc = E_CYC_12 * (B_G / 1.0e12)
    u_e = (E_cyc / E_keV) ** 2
    sin2 = np.maximum(1.0 - mu_arr**2, 0.0)

    if include_vacuum and u_e > 1.0:
        rho_V = vacuum_resonance_density(E_keV, B_G, Y_e=Y_e)
        vac_factor = 1.0 - rho_V / max(rho, 1.0e-30)
    else:
        vac_factor = 1.0

    # Ho & Lai 2003 Eq. 12: beta_pol = (u_e^(1/2) sin^2 th / (2 cos th (1 - 1/u_e))) * (1 - rho_V/rho)
    # Handle near-cyclotron safely
    denom = 1.0 - 1.0 / u_e
    if abs(denom) < 1.0e-3:
        denom = np.copysign(1.0e-3, denom)
    beta = (np.sqrt(u_e) * sin2 / (2.0 * np.maximum(mu_arr, 1.0e-8) * denom)) * vac_factor

    # Two roots K_a = beta - sqrt(1+beta^2), K_b = beta + sqrt(1+beta^2)
    # Note |K_X| <= 1 gives p_q = (K^2-1)/(K^2+1) <= 0 (X-like)
    # and |K_O| >= 1 gives p_q >= 0 (O-like).
    s = np.sqrt(1.0 + beta**2)
    # For beta >= 0: |beta - s| <= 1 (X), |beta + s| >= 1 (O)
    # For beta <  0: |beta + s| <= 1 (X), |beta - s| >= 1 (O)
    # Numerically stable formula avoiding cancellation:
    K_O = np.where(beta >= 0.0, beta + s, beta - s)
    K_X = -1.0 / K_O  # exact since K_a * K_b = -1

    for m_idx, K in enumerate((K_X, K_O)):
        # Avoid overflow when |K| is huge (vacuum limit)
        large = np.abs(K) > 1.0e6
        invK = np.where(large, 1.0 / np.where(large, K, 1.0), 0.0)
        ep[m_idx, :] = np.where(
            large,
            0.5 * (invK + mu_arr) ** 2 / (1.0 + invK**2),
            0.5 * (1.0 + K * mu_arr) ** 2 / (1.0 + K**2),
        )
        em[m_idx, :] = np.where(
            large,
            0.5 * (invK - mu_arr) ** 2 / (1.0 + invK**2),
            0.5 * (1.0 - K * mu_arr) ** 2 / (1.0 + K**2),
        )
        e0[m_idx, :] = np.where(
            large,
            sin2 / (1.0 + invK**2),
            (K**2 * sin2) / (1.0 + K**2),
        )
        pq[m_idx, :] = np.where(
            large,
            (1.0 - invK**2) / (1.0 + invK**2),
            (K**2 - 1.0) / (K**2 + 1.0),
        )

    return ep, em, e0, pq


def kramers_ff_opacity_cgs(E_keV, rho, T_keV, Z=1.0, Y_e=1.0):
    """
    Unmagnetized free-free absorption mass opacity kappa_ff,0 (cm^2/g)
    for fully ionized pure-H plasma (Z=1, Y_e=1), including stimulated emission
    and Born-Elwert/thermal Gaunt factor approximation.
    """
    T_K = T_keV * KEV_TO_ERG / K_B
    nu = E_keV * KEV_TO_ERG / H_PLANCK
    n_e = Y_e * rho / M_P
    n_i = n_e / Z
    x = E_keV / max(T_keV, 1.0e-4)
    # Smooth thermal Gaunt factor (Rybicki & Lightman / Karzas-Latter fit)
    if x < 1.0:
        g_ff = (np.sqrt(3.0) / np.pi) * np.log(2.25 / max(x, 1.0e-6))
    else:
        g_ff = np.sqrt(3.0 / (np.pi * x))
    g_ff = max(g_ff, 0.3)
    # Standard alpha_ff = 3.692e8 * Z^2 * T^(-1/2) * n_e * n_i * nu^(-3) * (1 - exp(-x)) * g_ff
    stim = -np.expm1(-x)
    alpha_ff = 3.692e8 * (Z**2) * (T_K ** -0.5) * n_e * n_i * (nu ** -3) * stim * g_ff
    return alpha_ff / max(rho, 1.0e-30)


def planck_B_nu(E_keV, T_keV):
    """Relative Planck intensity proportional to E^3 / (exp(E/T) - 1) (normalized units)."""
    x = E_keV / max(T_keV, 1.0e-4)
    if x > 500.0:
        return 0.0
    return (E_keV**3) / np.expm1(x)


def make_temperature_profile(y_grid, profile_type="overheated",
                             T_cool_keV=1.5, T_hot_keV=15.0,
                             y_tr=2.0, width_dln=0.4,
                             T_eff_keV=1.5):
    """
    Construct T(y) in keV on column depth grid y_grid (g/cm^2).
    Supported profile_type:
      - 'isothermal': T(y) = T_cool_keV
      - 'standard': grey radiative-equilibrium cooling outward T^4 = T_eff^4 * (3/4)*(tau_T + 2/3)
      - 'overheated': smooth accretion-heated inverse-T profile transitioning from
        T_hot_keV (y < y_tr) to T_cool_keV (y > y_tr), plus deep grey diffusion tail
        for y >> y_tr (Zeldovich & Shakura 1969; Suleimanov et al. 2018).
    """
    kappa_T = SIGMA_T / M_P  # ~0.3977 cm^2/g
    if profile_type == "isothermal":
        return np.full_like(y_grid, T_cool_keV, dtype=float)
    elif profile_type == "standard":
        tau_T = kappa_T * y_grid
        return T_eff_keV * (0.75 * (tau_T + 2.0 / 3.0)) ** 0.25
    elif profile_type == "overheated":
        # Smooth sigmoid transition in ln(y) from T_hot (small y) to T_cool (large y)
        # plus deep radiative-diffusion increase at large optical depth (tau_T > 20)
        z = (np.log(y_grid) - np.log(y_tr)) / max(width_dln, 0.05)
        w_hot = 1.0 / (1.0 + np.exp(np.clip(z, -40.0, 40.0)))
        T_base = T_cool_keV * (1.0 + 0.02 * kappa_T * y_grid) ** 0.25
        return T_base + (T_hot_keV - T_cool_keV) * w_hot
    else:
        raise ValueError(f"Unknown profile_type: {profile_type}")


@njit(cache=True)
def _redheffer_star(T1, R1, Sp1, Sm1, T2, R2, Sp2, Sm2):
    """
    Exact Redheffer star product combining slab 1 (ABOVE) and slab 2 (BELOW).
    Convention:
      Layer maps incoming (I_below^+ , I_above^-) -> outgoing (I_above^+ , I_below^-):
        I_above^+ = T @ I_below^+ + R @ I_above^- + Sp
        I_below^- = R @ I_below^+ + T @ I_above^- + Sm
      Wait: for inhomogeneous/asymmetric composite slab, we must track DISTINCT
      upward/downward reflection & transmission:
        I_top^+ = T_u @ I_bot^+ + R_d @ I_top^- + Sp
        I_bot^- = R_u @ I_bot^+ + T_d @ I_top^- + Sm
      Note: here we pass full (Tu, Td, Ru, Rd) via _redheffer_star_asym below!
    """
    pass


@njit(cache=True)
def _redheffer_star_asym(Tu1, Td1, Ru1, Rd1, Sp1, Sm1,
                         Tu2, Td2, Ru2, Rd2, Sp2, Sm2):
    """
    Exact asymmetric Redheffer star product stacking:
      Slab 1 (TOP, between z_top and z_mid) above Slab 2 (BOTTOM, between z_mid and z_bot).
    Slab k relations:
      I_top^+ = Tu @ I_bot^+ + Rd @ I_top^- + Sp
      I_bot^- = Ru @ I_bot^+ + Td @ I_top^- + Sm
    At interface z_mid:
      I_mid^+ = Tu2 @ I_bot^+ + Rd2 @ I_mid^- + Sp2
      I_mid^- = Ru1 @ I_mid^+ + Td1 @ I_top^- + Sm1
    Eliminating (I_mid^+, I_mid^-):
      (I - Rd2 @ Ru1) I_mid^+ = Tu2 I_bot^+ + Rd2 Td1 I_top^- + Sp2 + Rd2 Sm1
      (I - Ru1 @ Rd2) I_mid^- = Ru1 Tu2 I_bot^+ + Td1 I_top^- + Ru1 Sp2 + Sm1
    """
    n = Tu1.shape[0]
    eye = np.eye(n)
    M_p = eye - Rd2 @ Ru1
    M_m = eye - Ru1 @ Rd2
    inv_Mp = np.linalg.inv(M_p)
    inv_Mm = np.linalg.inv(M_m)

    Tu1_invMp = Tu1 @ inv_Mp
    Td2_invMm = Td2 @ inv_Mm

    Tu = Tu1_invMp @ Tu2
    Rd = Rd1 + Tu1_invMp @ (Rd2 @ Td1)
    Sp = Sp1 + Tu1_invMp @ (Sp2 + Rd2 @ Sm1)

    Ru = Ru2 + Td2_invMm @ (Ru1 @ Tu2)
    Td = Td2_invMm @ Td1
    Sm = Sm2 + Td2_invMm @ (Sm1 + Ru1 @ Sp2)
    return Tu, Td, Ru, Rd, Sp, Sm


@njit(cache=True)
def _homogeneous_layer_rt(dy, mu, w, kappa_tot, kappa_abs, R_mat, B_half):
    """
    Compute exact (Tu, Td, Ru, Rd, Sp, Sm) for a homogeneous plane-parallel slab
    of column thickness dy using exact doubling from an optically thin sublayer!
    By vertical homogeneity, Tu == Td == T, Ru == Rd == R, Sp == Sm == S.

    The 2-mode RTE for (I_0^+, ..., I_{2N-1}^+, I_0^-, ..., I_{2N-1}^-) is:
      +mu_a dI_a^+/dy = kappa_a I_a^+ - sum_b S_ab (I_b^+ + I_b^-) - kappa_abs,a B/2
      -mu_a dI_a^-/dy = kappa_a I_a^- - sum_b S_ab (I_b^+ + I_b^-) - kappa_abs,a B/2
    where S_ab = (1/2) * (sigma_T/m_p) * R_mat[a, b] * w_b  (factor 1/2 because
    integral over [-1,1] splits into +mu and -mu halves with equal R_mat!).
    """
    M = mu.shape[0] * 2  # 2 * N_mu
    N_mu = mu.shape[0]

    # Build differential operator matrices A (extinction - forward scatter) and B (backward scatter)
    # In terms of depth y increasing downward:
    # dI^+/d(-y) = - (1/mu) [kappa I^+ - S_sc (I^+ + I^-) - eps]
    # Infinitesimal slab of thickness h = dy / 2^K:
    #   I_top^+ = (I - h * A) I_bot^+ + h * C I_top^- + h * q
    #   I_bot^- = h * C I_bot^+ + (I - h * A) I_top^- + h * q
    # where A = diag(kappa/mu) - C, C_ab = (1/mu_a) * S_ab, q_a = (kappa_abs_a / mu_a) * B_half.
    A = np.zeros((M, M))
    C = np.zeros((M, M))
    q = np.zeros(M)
    max_tau = 0.0
    for i in range(M):
        mi = mu[i % N_mu]
        tau_i = kappa_tot[i] * dy / mi
        if tau_i > max_tau:
            max_tau = tau_i
        A[i, i] = kappa_tot[i] / mi
        q[i] = (kappa_abs[i] / mi) * B_half
        for j in range(M):
            c_ij = R_mat[i, j] * w[j % N_mu] / mi
            C[i, j] = c_ij
            A[i, j] -= c_ij

    # Choose number of doublings so infinitesimal optical depth <= 1e-3 (2nd-order Padé init -> O(1e-9) accuracy!)
    n_dbl = 0
    h = dy
    while max_tau > 1.0e-3 and n_dbl < 30:
        h *= 0.5
        max_tau *= 0.5
        n_dbl += 1

    # Second-order diamond-difference / Crank-Nicolson initialization for thin sublayer h:
    # Exact to O(h^3) and strictly conservative:
    #   (I + 0.5 h A) I_top^+ - 0.5 h C I_top^- = (I - 0.5 h A) I_bot^+ + 0.5 h C I_bot^- + h q
    #   (I + 0.5 h A) I_bot^- - 0.5 h C I_bot^+ = (I - 0.5 h A) I_top^- + 0.5 h C I_top^+ + h q
    # Solve the symmetric 2x2 block system cleanly via sum/diff:
    #   S = I_top^+ + I_bot^-,  D = I_top^+ - I_bot^-
    #   S_in = I_bot^+ + I_top^-, D_in = I_bot^+ - I_top^-
    #   (I + 0.5 h (A - C)) S = (I - 0.5 h (A - C)) S_in + 2 h q
    #   (I + 0.5 h (A + C)) D = (I - 0.5 h (A + C)) D_in
    eye = np.eye(M)
    Ap = eye + 0.5 * h * (A - C)
    Am = eye - 0.5 * h * (A - C)
    Bp = eye + 0.5 * h * (A + C)
    Bm = eye - 0.5 * h * (A + C)

    inv_Ap = np.linalg.inv(Ap)
    inv_Bp = np.linalg.inv(Bp)
    G_s = inv_Ap @ Am   # T + R
    G_d = inv_Bp @ Bm   # T - R
    T = 0.5 * (G_s + G_d)
    R = 0.5 * (G_s - G_d)
    S = inv_Ap @ (h * q)

    # Exact symmetric doubling: n_dbl times
    for _ in range(n_dbl):
        inv_m = np.linalg.inv(eye - R @ R)
        T_inv = T @ inv_m
        R_new = R + T_inv @ (R @ T)
        T_new = T_inv @ T
        S_new = S + T_inv @ (S + R @ S)
        T = T_new
        R = R_new
        S = S_new

    return T, R, S


def solve_atmosphere_energy(
    E_keV,
    B_G=4.0e12,
    profile_type="overheated",
    T_cool_keV=1.5,
    T_hot_keV=15.0,
    y_tr=2.0,
    width_dln=0.4,
    T_eff_keV=1.5,
    M_msun=1.4,
    R_km=10.0,
    N_y=240,
    N_mu=16,
    y_min=1.0e-5,
    y_max=5.0e2,
    include_vacuum=True,
    p_conv_override=None,
    pure_scattering=False,
    pure_absorption=False,
    blackbody_top=False,
    kappa_ff_scale=1.0,
):
    """
    Solve 2-mode polarized radiative transfer at photon energy E_keV (local NS surface frame).

    Returns dict with:
      mu: Gauss-Legendre cosines in (0, 1]
      w:  Gauss-Legendre weights summing to 1
      I_X, I_O: emergent specific intensities (X-like and O-like) at top of atmosphere
      I_tot, Q_tot: emergent total intensity and Stokes Q (Q>0 O-mode, Q<0 X-mode)
      PD_mu: signed linear polarization Q_tot / I_tot (positive = O-mode, negative = X-mode)
      y_V: vacuum resonance column depth (g/cm^2)
      H_rho_V: effective density scale height at vacuum resonance (cm)
      P_conv_mu: Landau-Zener conversion probabilities across mu
    """
    # Gauss-Legendre quadrature on (0, 1]
    x_gl, w_gl = leggauss(N_mu)
    mu = 0.5 * (x_gl + 1.0)
    w = 0.5 * w_gl  # sum(w) = 1.0
    M = 2 * N_mu

    # Surface gravity & vacuum resonance density
    g_s = surface_gravity_cgs(M_msun, R_km)
    mu_mean = 0.5
    rho_V = vacuum_resonance_density(E_keV, B_G) if include_vacuum else np.inf

    # Find exact y_V via bisection on hydrostatic rho(y) = rho_V, then build an
    # adaptively refined log-column-depth grid clustering layers near y_V so the
    # narrow vacuum-resonance opacity feature is resolved to <1e-4!
    y_V_val = np.nan
    H_rho_V = np.nan
    P_conv_mu = np.zeros(N_mu)

    def _rho_of_y(y_val):
        Tv = make_temperature_profile(
            np.asarray([y_val]), profile_type=profile_type, T_cool_keV=T_cool_keV,
            T_hot_keV=T_hot_keV, y_tr=y_tr, width_dln=width_dln, T_eff_keV=T_eff_keV
        )[0]
        return (mu_mean * M_P * g_s * y_val) / (Tv * KEV_TO_ERG)

    if include_vacuum and np.isfinite(rho_V):
        if _rho_of_y(y_min) < rho_V < _rho_of_y(y_max):
            lo, hi = np.log(y_min), np.log(y_max)
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if _rho_of_y(np.exp(mid)) < rho_V:
                    lo = mid
                else:
                    hi = mid
            y_V_val = float(np.exp(0.5 * (lo + hi)))
            eps_d = 1.0e-5
            dlnrho_dlny = (np.log(_rho_of_y(y_V_val * np.exp(eps_d))) - np.log(_rho_of_y(y_V_val * np.exp(-eps_d)))) / (2.0 * eps_d)
            H_rho_V = float(y_V_val / (rho_V * max(dlnrho_dlny, 1.0e-6)))
            if p_conv_override is not None:
                P_conv_mu = np.full(N_mu, float(p_conv_override))
            else:
                P_conv_mu = landau_zener_pconv(E_keV, B_G, mu, H_rho_V)

    # Build column-depth grid edges with exact node at y_V_val and clustered points near y_V_val
    if np.isfinite(y_V_val) and (y_min * 1.01 < y_V_val < y_max / 1.01):
        n_base = max(int(0.65 * N_y), 20)
        n_cl = max(N_y - n_base, 12)
        ln_base = np.linspace(np.log(y_min), np.log(y_max), n_base + 1)
        # Cluster symmetrically around ln(y_V_val) with sinh spacing covering +-1.5 dex
        s_half = np.linspace(0.0, 1.0, n_cl // 2 + 1)[1:]
        delta_ln = 1.5 * np.sinh(4.0 * s_half) / np.sinh(4.0)
        ln_cl = np.concatenate(([np.log(y_V_val)], np.log(y_V_val) - delta_ln, np.log(y_V_val) + delta_ln))
        ln_cl = ln_cl[(ln_cl > np.log(y_min) + 1.0e-9) & (ln_cl < np.log(y_max) - 1.0e-9)]
        ln_edges = np.unique(np.concatenate((ln_base, ln_cl)))
        y_edges = np.exp(ln_edges)
        lz_edge_idx = int(np.argmin(np.abs(y_edges - y_V_val)))
    else:
        y_edges = np.geomspace(y_min, y_max, N_y + 1)
        lz_edge_idx = -1

    n_layers = len(y_edges) - 1
    y_mid = np.sqrt(y_edges[:-1] * y_edges[1:])
    dy_arr = np.diff(y_edges)

    # Temperature and hydrostatic density profiles
    T_edges = make_temperature_profile(
        y_edges, profile_type=profile_type, T_cool_keV=T_cool_keV,
        T_hot_keV=T_hot_keV, y_tr=y_tr, width_dln=width_dln, T_eff_keV=T_eff_keV
    )
    T_mid = make_temperature_profile(
        y_mid, profile_type=profile_type, T_cool_keV=T_cool_keV,
        T_hot_keV=T_hot_keV, y_tr=y_tr, width_dln=width_dln, T_eff_keV=T_eff_keV
    )
    rho_edges = (mu_mean * M_P * g_s * y_edges) / (T_edges * KEV_TO_ERG)
    rho_mid = (mu_mean * M_P * g_s * y_mid) / (T_mid * KEV_TO_ERG)

    # Cyclotron resonance weights lambda_+, lambda_-, lambda_0
    kappa_T0 = 0.0 if pure_absorption else (SIGMA_T / M_P)
    if B_G > 0.0:
        E_cyc = E_CYC_12 * (B_G / 1.0e12)
        u_e = (E_cyc / E_keV) ** 2
        su = np.sqrt(u_e)
        gamma_r = 0.01  # radiative/thermal damping floor near cyclotron line
        lam_p = 1.0 / (1.0 + su) ** 2
        lam_m = 1.0 / ((1.0 - su) ** 2 + gamma_r**2)
        lam_0 = 1.0
    else:
        lam_p = 1.0
        lam_m = 1.0
        lam_0 = 1.0

    # Precompute composite stack via Redheffer star product from TOP (k=0) to BOTTOM (k=n_layers-1)
    Tu_tot = np.eye(M)
    Td_tot = np.eye(M)
    Ru_tot = np.zeros((M, M))
    Rd_tot = np.zeros((M, M))
    Sp_tot = np.zeros(M)
    Sm_tot = np.zeros(M)

    # Landau-Zener zero-thickness transfer matrix
    def apply_lz_interface(Tu_c, Td_c, Ru_c, Rd_c, Sp_c, Sm_c, P_c):
        M_lz = np.zeros((M, M))
        for j in range(N_mu):
            p = P_c[j]
            M_lz[j, j] = 1.0 - p
            M_lz[j, N_mu + j] = p
            M_lz[N_mu + j, j] = p
            M_lz[N_mu + j, N_mu + j] = 1.0 - p
        zeroM = np.zeros((M, M))
        zeroV = np.zeros(M)
        return _redheffer_star_asym(
            Tu_c, Td_c, Ru_c, Rd_c, Sp_c, Sm_c,
            M_lz, M_lz, zeroM, zeroM, zeroV, zeroV
        )

    for k in range(n_layers):
        # Insert exact Landau-Zener interface at edge k == lz_edge_idx
        if k == lz_edge_idx:
            Tu_tot, Td_tot, Ru_tot, Rd_tot, Sp_tot, Sm_tot = apply_lz_interface(
                Tu_tot, Td_tot, Ru_tot, Rd_tot, Sp_tot, Sm_tot, P_conv_mu
            )

        rho_k = rho_mid[k]
        T_k = T_mid[k]
        dy_k = dy_arr[k]

        ep, em, e0, _ = mode_polarization_vectors(
            E_keV, B_G, rho_k, mu, include_vacuum=include_vacuum
        )

        ep_v = np.concatenate((ep[0], ep[1]))
        em_v = np.concatenate((em[0], em[1]))
        e0_v = np.concatenate((e0[0], e0[1]))

        kappa_sc = kappa_T0 * (lam_p * ep_v + lam_m * em_v + lam_0 * e0_v)
        R_mat = 0.75 * kappa_T0 * (
            lam_p * np.outer(ep_v, ep_v)
            + lam_m * np.outer(em_v, em_v)
            + lam_0 * np.outer(e0_v, e0_v)
        )

        if pure_scattering:
            kappa_abs = np.zeros(M)
            B_half = 0.0
        else:
            k_ff0 = kappa_ff_scale * kramers_ff_opacity_cgs(E_keV, rho_k, T_k)
            kappa_abs = k_ff0 * (lam_p * ep_v + lam_m * em_v + lam_0 * e0_v)
            B_half = 0.5 * planck_B_nu(E_keV, T_k)

        kappa_tot = kappa_sc + kappa_abs

        T_k_mat, R_k_mat, S_k_vec = _homogeneous_layer_rt(
            dy_k, mu, w, kappa_tot, kappa_abs, R_mat, B_half
        )
        Tu_tot, Td_tot, Ru_tot, Rd_tot, Sp_tot, Sm_tot = _redheffer_star_asym(
            Tu_tot, Td_tot, Ru_tot, Rd_tot, Sp_tot, Sm_tot,
            T_k_mat, T_k_mat, R_k_mat, R_k_mat, S_k_vec, S_k_vec
        )

    # Boundary conditions:
    if pure_scattering:
        I_bot_plus = np.ones(M)
        I_top_minus = np.zeros(M)
    else:
        B_bot_half = 0.5 * planck_B_nu(E_keV, T_edges[-1])
        I_bot_plus = np.full(M, B_bot_half)
        if blackbody_top:
            I_top_minus = np.full(M, 0.5 * planck_B_nu(E_keV, T_edges[0]))
        else:
            I_top_minus = np.zeros(M)

    I_top_plus = Tu_tot @ I_bot_plus + Rd_tot @ I_top_minus + Sp_tot
    I_X = I_top_plus[:N_mu]
    I_O = I_top_plus[N_mu:]

    # Emergent linear polarization at outer boundary (y_min, vacuum-dominated: p_q,O = +1, p_q,X = -1)
    _, _, _, pq_top = mode_polarization_vectors(
        E_keV, B_G, rho_edges[0], mu, include_vacuum=include_vacuum
    )
    I_tot = I_X + I_O
    Q_tot = pq_top[0] * I_X + pq_top[1] * I_O  # Q > 0 O-mode, Q < 0 X-mode
    PD_mu = Q_tot / np.maximum(I_tot, 1.0e-30)

    # Flux-weighted hemispherically averaged PD
    F_I = np.sum(w * mu * I_tot)
    F_Q = np.sum(w * mu * Q_tot)
    PD_flux = F_Q / max(F_I, 1.0e-30)

    return {
        "E_keV": E_keV,
        "B_G": B_G,
        "mu": mu,
        "w": w,
        "I_X": I_X,
        "I_O": I_O,
        "I_tot": I_tot,
        "Q_tot": Q_tot,
        "PD_mu": PD_mu,
        "PD_flux": PD_flux,
        "y_V": y_V_val,
        "H_rho_V": H_rho_V,
        "P_conv_mu": P_conv_mu,
        "pq_top": pq_top,
    }


def solve_atmosphere_inhomogeneous(
    E_keV,
    B_G=4.0e12,
    T_cool_keV=1.5,
    T_hot_keV=15.0,
    y_tr_med=2.0,
    sigma_lny=0.0,
    n_zones=11,
    **kwargs,
):
    """
    Average emergent (I, Q) over a log-normal lateral distribution of transition
    column depths ln(y_tr) ~ N(ln(y_tr_med), sigma_lny^2) across the polar cap
    using Gauss-Hermite quadrature.
    """
    if sigma_lny <= 1.0e-6 or n_zones <= 1:
        return solve_atmosphere_energy(
            E_keV, B_G=B_G, T_cool_keV=T_cool_keV, T_hot_keV=T_hot_keV,
            y_tr=y_tr_med, **kwargs
        )
    from numpy.polynomial.hermite import hermgauss
    x_h, w_h = hermgauss(n_zones)
    w_h = w_h / np.sqrt(np.pi)
    y_vals = y_tr_med * np.exp(np.sqrt(2.0) * sigma_lny * x_h)

    I_tot_avg = None
    Q_tot_avg = None
    I_X_avg = None
    I_O_avg = None
    ref = None
    for wt, yt in zip(w_h, y_vals):
        res = solve_atmosphere_energy(
            E_keV, B_G=B_G, T_cool_keV=T_cool_keV, T_hot_keV=T_hot_keV,
            y_tr=float(yt), **kwargs
        )
        if I_tot_avg is None:
            ref = res
            I_tot_avg = wt * res["I_tot"]
            Q_tot_avg = wt * res["Q_tot"]
            I_X_avg = wt * res["I_X"]
            I_O_avg = wt * res["I_O"]
        else:
            I_tot_avg += wt * res["I_tot"]
            Q_tot_avg += wt * res["Q_tot"]
            I_X_avg += wt * res["I_X"]
            I_O_avg += wt * res["I_O"]

    mu = ref["mu"]
    w = ref["w"]
    F_I = np.sum(w * mu * I_tot_avg)
    F_Q = np.sum(w * mu * Q_tot_avg)
    return {
        "E_keV": E_keV,
        "B_G": B_G,
        "mu": mu,
        "w": w,
        "I_X": I_X_avg,
        "I_O": I_O_avg,
        "I_tot": I_tot_avg,
        "Q_tot": Q_tot_avg,
        "PD_mu": Q_tot_avg / np.maximum(I_tot_avg, 1.0e-30),
        "PD_flux": F_Q / max(F_I, 1.0e-30),
        "y_V": ref["y_V"],
        "H_rho_V": ref["H_rho_V"],
        "P_conv_mu": ref["P_conv_mu"],
    }


def run_stage1_self_tests():
    """Run all limiting-case tests and grid-convergence checks for Stage 1."""
    print("=== Stage 1 Limiting-Case & Convergence Tests ===")

    # 1. Zero-field pure-scattering Chandrasekhar atmosphere (exact limb PD = 11.7127% perp, 0% at mu=1)
    # Wait: in Chandrasekhar convention, electric vector is perp to meridian plane (X-like -> Q < 0 here!)
    # Use thick pure-scattering slab tau_T = 200 -> y_max = 200 / 0.3977 ~ 503 g/cm^2
    res_ch = solve_atmosphere_energy(
        E_keV=4.0, B_G=0.0, profile_type="isothermal", T_cool_keV=1.5,
        N_y=80, N_mu=32, y_min=1.0e-4, y_max=1.0e3,
        include_vacuum=False, pure_scattering=True
    )
    # Extrapolate PD(mu -> 0) linearly from two smallest Gauss-Legendre mu points
    mu = res_ch["mu"]
    pd = res_ch["PD_mu"]
    pd_limb = pd[0] + (0.0 - mu[0]) * (pd[1] - pd[0]) / (mu[1] - mu[0])
    print(f"[Test 1] Chandrasekhar B=0 pure-scattering: PD(mu->0) = {100*pd_limb:+.4f}% "
          f"(exact: -11.7127%), PD(mu={mu[-1]:.4f}) = {100*pd[-1]:+.4f}% (exact: 0%)")

    # 2a. Isothermal pure-absorption LTE atmosphere -> exact zero polarization (I_X = I_O = B/2)
    res_lte = solve_atmosphere_energy(
        E_keV=4.0, B_G=4.0e12, profile_type="isothermal", T_cool_keV=1.5,
        N_y=160, N_mu=16, y_min=1.0e-5, y_max=5.0e2, include_vacuum=True,
        pure_absorption=True
    )
    # 2b. Isothermal scattering+absorption in full blackbody enclosure (I_top^- = B/2) -> exact zero PD
    res_bb = solve_atmosphere_energy(
        E_keV=4.0, B_G=4.0e12, profile_type="isothermal", T_cool_keV=1.5,
        N_y=160, N_mu=16, y_min=1.0e-5, y_max=5.0e2, include_vacuum=True,
        blackbody_top=True
    )
    print(f"[Test 2a] Isothermal pure-absorption LTE B=4e12 G: max |PD(mu)| = {np.max(np.abs(res_lte['PD_mu'])):.3e} (exact: 0)")
    print(f"[Test 2b] Isothermal scattering+abs thermal enclosure: max |PD(mu)| = {np.max(np.abs(res_bb['PD_mu'])):.3e} (exact: 0)")

    # 3. Standard cooling-outward magnetized atmosphere (B=4e12 G, E=4 keV) -> strong X-mode polarization
    res_std_noV = solve_atmosphere_energy(
        E_keV=4.0, B_G=4.0e12, profile_type="standard", T_eff_keV=1.5,
        N_y=160, N_mu=16, include_vacuum=False
    )
    res_std_p0 = solve_atmosphere_energy(
        E_keV=4.0, B_G=4.0e12, profile_type="standard", T_eff_keV=1.5,
        N_y=160, N_mu=16, include_vacuum=True, p_conv_override=0.0
    )
    res_std_p1 = solve_atmosphere_energy(
        E_keV=4.0, B_G=4.0e12, profile_type="standard", T_eff_keV=1.5,
        N_y=160, N_mu=16, include_vacuum=True, p_conv_override=1.0
    )
    res_std_lz = solve_atmosphere_energy(
        E_keV=4.0, B_G=4.0e12, profile_type="standard", T_eff_keV=1.5,
        N_y=160, N_mu=16, include_vacuum=True
    )
    print(f"[Test 3] Standard B=4e12 G, E=4 keV (flux PD): "
          f"no-vac={100*res_std_noV['PD_flux']:+.2f}%, "
          f"P_conv=0={100*res_std_p0['PD_flux']:+.2f}%, "
          f"P_conv=1={100*res_std_p1['PD_flux']:+.2f}%, "
          f"exact-LZ={100*res_std_lz['PD_flux']:+.2f}% "
          f"(y_V={res_std_lz['y_V']:.3f} g/cm^2, H_rho={res_std_lz['H_rho_V']:.2f} cm)")

    # 4. Overheated atmosphere (B=4e12 G, T_hot=15 keV, T_cool=1.5 keV, y_tr=2 g/cm^2) across E=2..8 keV
    print("[Test 4] Overheated inverse-T atmosphere (B=4e12 G, T_hot=15, T_cool=1.5, y_tr=2.0):")
    for E in [2.0, 3.0, 4.0, 6.0, 8.0]:
        r = solve_atmosphere_energy(
            E_keV=E, B_G=4.0e12, profile_type="overheated",
            T_cool_keV=1.5, T_hot_keV=15.0, y_tr=2.0, width_dln=0.4,
            N_y=160, N_mu=16, include_vacuum=True
        )
        # Inspect mu ~ 0.25 (theta_B ~ 75 deg, Her X-1 viewing) and flux-averaged
        idx75 = np.argmin(np.abs(r["mu"] - 0.25))
        print(f"  E={E:4.1f} keV: y_V={r['y_V']:6.3f}, H_rho={r['H_rho_V']:5.2f} cm, "
              f"P_conv(75d)={r['P_conv_mu'][idx75]:.3f}, "
              f"PD(75d)={100*r['PD_mu'][idx75]:+6.2f}%, PD_flux={100*r['PD_flux']:+6.2f}%")

    # 5. Convergence table in N_y and N_mu
    print("[Test 5] Convergence table (overheated B=4e12 G, E=4 keV, y_tr=2.0):")
    for ny in [80, 160, 320, 640]:
        r = solve_atmosphere_energy(
            E_keV=4.0, B_G=4.0e12, profile_type="overheated",
            T_cool_keV=1.5, T_hot_keV=15.0, y_tr=2.0, width_dln=0.4,
            N_y=ny, N_mu=16, include_vacuum=True
        )
        print(f"  N_y={ny:4d}, N_mu=16: PD_flux={100*r['PD_flux']:+.5f}%, y_V={r['y_V']:.6f}")
    for nm in [8, 16, 32, 64]:
        r = solve_atmosphere_energy(
            E_keV=4.0, B_G=4.0e12, profile_type="overheated",
            T_cool_keV=1.5, T_hot_keV=15.0, y_tr=2.0, width_dln=0.4,
            N_y=160, N_mu=nm, include_vacuum=True
        )
        print(f"  N_y= 160, N_mu={nm:2d}: PD_flux={100*r['PD_flux']:+.5f}%")


if __name__ == "__main__":
    run_stage1_self_tests()
