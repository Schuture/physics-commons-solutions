"""
Dual independent warm-rain cloud microphysics solvers for PC-005904:
  - Solver A: Deterministic High-Resolution Bin-SCE (Bott 1998 Linear Flux Method +
              Jacobson 1997 zero-diffusion Moving-Center Kohler condensational growth).
  - Solver B: Lagrangian Super-Droplet Method (Shima et al. 2009), supporting both
              0D well-mixed parcel (for direct cross-check with Solver A) and
              1D 400 m kinematic stratocumulus column with sedimentation (extending
              Mifsud, Barr, Wood et al. ACP 2026).

All compute-intensive loops are Numba-JIT compiled for speed and reproducibility.
"""

import math
import numpy as np
import numba as nb
from scipy.optimize import brentq
from scipy.stats import lognorm

from kernels import (
    RHO_W, RHO_A, NU_A, GRAV,
    HALL_TAB, PINSKY_GRAV_TAB, PINSKY_SC_TAB, PINSKY_CB_TAB,
    v_terminal, collection_kernel, build_kernel_matrix,
    build_kernel_lut, lookup_kernel_lut,
)

# Thermodynamics constants (SI, matching Mifsud et al. ACP 2026 / Barr SDM_GCCN)
R_UNIV = 8.314462618
MA = 2.89647e-2
MW = 1.801528e-2
LV = 2.501e6
SIGMA_W = 0.072
D_V = 2.5e-5
K_TH = 0.025
C_P = 1005.0
T0_K = 273.15
KAPPA_AERO = 0.7

T_ENV = 300.0
P0_ENV = 1.0e5
ES0 = 610.94 * math.exp(17.625 * (T_ENV - T0_K) / (T_ENV - 30.11))
Q1_THERMO = GRAV * MW * LV / (C_P * R_UNIV * T_ENV**2) - GRAV * MA / (R_UNIV * T_ENV)
Q2_THERMO = P0_ENV * MA / (ES0 * MW) + MW * LV**2 / (C_P * R_UNIV * T_ENV**2)
G_THERMO = 1.0 / (
    RHO_W * R_UNIV * T_ENV / (ES0 * D_V * MW)
    + (LV * RHO_W / (K_TH * T_ENV)) * (LV * MW / (R_UNIV * T_ENV) - 1.0)
)
A_KEL = 2.0 * SIGMA_W * MW / (R_UNIV * T_ENV * RHO_W)
RHO_SALT = 2200.0


def r_kohler_eq(rd, S_ratio=0.99, kappa=KAPPA_AERO):
    """Exact Kohler equilibrium wet radius (m) at sub-saturated RH = S_ratio < 1."""
    def f(r):
        return S_ratio - 1.0 - A_KEL / r + kappa * (rd**3) / (r**3)
    return brentq(f, rd * 1.0001, rd * 200.0, xtol=1e-13, rtol=1e-11)


def _gccn_I3(D_m, De_m):
    """Exact integral int_{D_m}^{inf} D^3 exp(-D / De_m) dD."""
    return De_m * math.exp(-D_m / De_m) * (
        D_m**3 + 3.0 * D_m**2 * De_m + 6.0 * D_m * De_m**2 + 6.0 * De_m**3
    )


def gccn_retained_mass_fraction(De_dry_um, D_min_um=2.0, D_max_um=40.0):
    """
    Fraction of untruncated Eq. (9) GCCN dry mass on [D_min_um, inf) retained
    below the upper dry-diameter grid cutoff D_max_um (default 40 um, r_d_max = 20 um).
    """
    De = De_dry_um * 1e-6
    Dm = D_min_um * 1e-6
    Dx = D_max_um * 1e-6
    if Dx <= Dm:
        return 0.0
    I_tot = _gccn_I3(Dm, De)
    I_tail = _gccn_I3(Dx, De)
    return max(0.0, (I_tot - I_tail) / I_tot)


def gccn_N0_from_mass(M_ug_m3, De_dry_um, D_min_um=2.0, D_max_um=None):
    """
    Invert Mifsud et al. (ACP 2026) Eq. (9):
      M_dry = (pi/6) * rho_s * N0_dry * int_{D_min}^{D_max} D^3 exp(-D/De) dD
    With D_max_um=None (default, matching Eq. 9 nominal input), integrates to inf.
    With finite D_max_um (e.g. 40 um), normalizes the represented mass on [D_min, D_max].
    Returns (N0_dry [m^-4], Nd_gt2 [m^-3] over [D_min, D_max]).
    """
    if M_ug_m3 <= 0.0:
        return 0.0, 0.0
    M_kg_m3 = M_ug_m3 * 1e-9
    De = De_dry_um * 1e-6
    Dm = D_min_um * 1e-6
    I3 = _gccn_I3(Dm, De)
    if D_max_um is not None:
        Dx = D_max_um * 1e-6
        I3 = I3 - _gccn_I3(Dx, De)
        N0_dry = M_kg_m3 / ((math.pi / 6.0) * RHO_SALT * I3)
        Nd_gt2 = N0_dry * De * (math.exp(-Dm / De) - math.exp(-Dx / De))
    else:
        N0_dry = M_kg_m3 / ((math.pi / 6.0) * RHO_SALT * I3)
        Nd_gt2 = N0_dry * De * math.exp(-Dm / De)
    return N0_dry, Nd_gt2


def aerosol_number_density_dr(r_d, Na_cm3, M_gccn_ug_m3=0.0, De_dry_um=4.0,
                              r_med_um=0.1, sigma_g=1.835, r_min_um=0.1,
                              D_max_norm_um=None):
    """
    Dry aerosol number distribution dn/dr_d [m^-4] for r_d >= r_min_um:
      - Submicron accumulation mode: lognormal truncated to r_d >= r_min_um, normalized to Na [m^-3].
      - Coarse / GCCN mode (r_d >= 1 um, i.e. D_d >= 2 um): exponential in dry diameter.
      - If D_max_norm_um is None (default), N0_dry matches untruncated nominal M_gccn on [2 um, inf).
        If D_max_norm_um is finite, N0_dry normalizes represented mass on [2 um, D_max_norm_um].
    """
    r_d = np.asarray(r_d, dtype=np.float64)
    Na_m3 = Na_cm3 * 1e6
    s_ln = math.log(sigma_g)
    scale = r_med_um * 1e-6
    r_min = r_min_um * 1e-6
    tail_prob = 1.0 - lognorm.cdf(r_min, s=s_ln, scale=scale)
    pdf_acc = np.where(r_d >= r_min, lognorm.pdf(r_d, s=s_ln, scale=scale) / tail_prob, 0.0)
    dn_dr = Na_m3 * pdf_acc

    if M_gccn_ug_m3 > 0.0:
        N0_dry, _ = gccn_N0_from_mass(M_gccn_ug_m3, De_dry_um, D_min_um=2.0, D_max_um=D_max_norm_um)
        De = De_dry_um * 1e-6
        dn_dr = dn_dr + np.where(r_d >= 1.0e-6, 2.0 * N0_dry * np.exp(-2.0 * r_d / De), 0.0)
    return dn_dr


# =============================================================================
# SOLVER A: DETERMINISTIC BIN MICROPHYSICS (BOTT 1998 LFM + MOVING-CENTER KOHLER)
# =============================================================================

def make_mass_grid(n_bins, r_min_um=0.2, r_max_um=1000.0):
    """Logarithmic mass grid m_k = m_0 * alpha^k with exact bin edges & centers."""
    m_min = (4.0 / 3.0) * math.pi * RHO_W * (r_min_um * 1e-6)**3
    m_max = (4.0 / 3.0) * math.pi * RHO_W * (r_max_um * 1e-6)**3
    ln_m = np.linspace(math.log(m_min), math.log(m_max), n_bins)
    dln_m = ln_m[1] - ln_m[0]
    m_c = np.exp(ln_m)
    r_c = (3.0 * m_c / (4.0 * math.pi * RHO_W))**(1.0 / 3.0)
    k_idx = np.zeros((n_bins, n_bins), dtype=np.int32)
    c_frac = np.zeros((n_bins, n_bins), dtype=np.float64)
    _precompute_bott_tables(m_c, ln_m[0], dln_m, k_idx, c_frac)
    return m_c, r_c, dln_m, k_idx, c_frac


@nb.njit(cache=True)
def _precompute_bott_tables(m_c, ln_m0, dln_m, k_idx, c_frac):
    n = len(m_c)
    for i in range(n):
        for j in range(i, n):
            mp = m_c[i] + m_c[j]
            pos = (math.log(mp) - ln_m0) / dln_m
            k = int(math.floor(pos))
            if k >= n - 1:
                k = n - 1
                c = 0.0
            else:
                c = pos - k
            k_idx[i, j] = k
            k_idx[j, i] = k
            c_frac[i, j] = c
            c_frac[j, i] = c


@nb.njit(cache=True)
def bott_lfm_step(M_bin, m_c, K_mat, k_idx, c_frac, dt):
    """
    Bott (1998) Linear Flux Method (LFM) for the Stochastic Collection Equation,
    with exact exponential continuous-accretion handling whenever K_ij * N_i * dt > 0.2
    (eliminates collector-clamp distortion when large drizzle/GCCN drops sweep many
    cloud droplets per timestep). Guarantees exact mass conservation and strict positivity.
    """
    n = len(M_bin)
    ln_m0 = math.log(m_c[0])
    dln_m = math.log(m_c[1] / m_c[0])
    for i in range(n):
        if M_bin[i] <= 1e-30:
            continue
        for j in range(i, n):
            if M_bin[j] <= 1e-30:
                continue
            Kij = K_mat[i, j]
            if Kij <= 0.0:
                continue
            Ni = M_bin[i] / m_c[i]
            Nj = M_bin[j] / m_c[j]
            if i == j:
                dM = M_bin[i] * (1.0 - math.exp(-Kij * Ni * dt))
                M_bin[i] -= dM
                g_prime = dM
                k = k_idx[i, j]
                c = c_frac[i, j]
            else:
                if Kij * Ni * dt > 0.2 and Ni > Nj:
                    dMi = M_bin[i] * (1.0 - math.exp(-Kij * Nj * dt))
                    dMj = M_bin[j]
                    M_bin[i] -= dMi
                    M_bin[j] = 0.0
                    g_prime = dMi + dMj
                    mp = m_c[j] + dMi / Nj
                    pos = (math.log(mp) - ln_m0) / dln_m
                    k = int(math.floor(pos))
                    if k >= n - 1:
                        k = n - 1
                        c = 0.0
                    else:
                        c = pos - k
                elif Kij * Nj * dt > 0.2 and Nj > Ni:
                    dMj = M_bin[j] * (1.0 - math.exp(-Kij * Ni * dt))
                    dMi = M_bin[i]
                    M_bin[j] -= dMj
                    M_bin[i] = 0.0
                    g_prime = dMi + dMj
                    mp = m_c[i] + dMj / Ni
                    pos = (math.log(mp) - ln_m0) / dln_m
                    k = int(math.floor(pos))
                    if k >= n - 1:
                        k = n - 1
                        c = 0.0
                    else:
                        c = pos - k
                else:
                    dN = Kij * Ni * Nj * dt
                    if dN > Ni:
                        dN = Ni
                    if dN > Nj:
                        dN = Nj
                    dMi = dN * m_c[i]
                    dMj = dN * m_c[j]
                    M_bin[i] -= dMi
                    M_bin[j] -= dMj
                    g_prime = dMi + dMj
                    k = k_idx[i, j]
                    c = c_frac[i, j]

            if g_prime <= 0.0:
                continue

            if k >= n - 1:
                M_bin[n - 1] += g_prime
                continue

            gk_new = M_bin[k] + g_prime
            gk_m1 = M_bin[k - 1] if k > 0 else 0.0
            gk_p1 = M_bin[k + 1]
            slope = 0.5 * (gk_p1 - gk_m1)
            flux_raw = (g_prime / gk_new) * (c * gk_new + 0.5 * c * (1.0 - c) * slope)
            if flux_raw < 0.0:
                flux = 0.0
            elif flux_raw > g_prime:
                flux = g_prime
            else:
                flux = flux_raw

            M_bin[k] = gk_new - flux
            M_bin[k + 1] += flux


@nb.njit(cache=True)
def bott_lfm_step_two_moment(N_bin, M_bin, Vd_bin, m_c, K_mat, k_idx, c_frac, dt):
    """
    Bott (1998) LFM coupled with moving-center (N_bin, M_bin, Vd_bin) tracking
    and continuous-accretion handling for large collectors.
    """
    n = len(M_bin)
    ln_m0 = math.log(m_c[0])
    dln_m = math.log(m_c[1] / m_c[0])
    for i in range(n):
        if M_bin[i] <= 1e-30 or N_bin[i] <= 1e-30:
            continue
        for j in range(i, n):
            if M_bin[j] <= 1e-30 or N_bin[j] <= 1e-30:
                continue
            Kij = K_mat[i, j]
            if Kij <= 0.0:
                continue
            Ni = N_bin[i]
            Nj = N_bin[j]
            mi = M_bin[i] / Ni
            mj = M_bin[j] / Nj
            if i == j:
                frac_i = 1.0 - math.exp(-Kij * Ni * dt)
                dM = M_bin[i] * frac_i
                dVd = Vd_bin[i] * frac_i
                N_bin[i] *= (1.0 - frac_i)
                M_bin[i] -= dM
                Vd_bin[i] -= dVd
                g_prime = dM
                vd_prime = dVd
                k = k_idx[i, j]
                c = c_frac[i, j]
            else:
                if Kij * Ni * dt > 0.2 and Ni > Nj:
                    frac_i = 1.0 - math.exp(-Kij * Nj * dt)
                    dMi = M_bin[i] * frac_i
                    dVdi = Vd_bin[i] * frac_i
                    N_bin[i] *= (1.0 - frac_i)
                    M_bin[i] -= dMi
                    Vd_bin[i] -= dVdi
                    dMj = M_bin[j]
                    dVdj = Vd_bin[j]
                    N_bin[j] = 0.0
                    M_bin[j] = 0.0
                    Vd_bin[j] = 0.0
                    g_prime = dMi + dMj
                    vd_prime = dVdi + dVdj
                    mp = mj + dMi / Nj
                    pos = (math.log(mp) - ln_m0) / dln_m
                    k = int(math.floor(pos))
                    if k >= n - 1:
                        k = n - 1
                        c = 0.0
                    else:
                        c = pos - k
                elif Kij * Nj * dt > 0.2 and Nj > Ni:
                    frac_j = 1.0 - math.exp(-Kij * Ni * dt)
                    dMj = M_bin[j] * frac_j
                    dVdj = Vd_bin[j] * frac_j
                    N_bin[j] *= (1.0 - frac_j)
                    M_bin[j] -= dMj
                    Vd_bin[j] -= dVdj
                    dMi = M_bin[i]
                    dVdi = Vd_bin[i]
                    N_bin[i] = 0.0
                    M_bin[i] = 0.0
                    Vd_bin[i] = 0.0
                    g_prime = dMi + dMj
                    vd_prime = dVdi + dVdj
                    mp = mi + dMj / Ni
                    pos = (math.log(mp) - ln_m0) / dln_m
                    k = int(math.floor(pos))
                    if k >= n - 1:
                        k = n - 1
                        c = 0.0
                    else:
                        c = pos - k
                else:
                    dN_coll = Kij * Ni * Nj * dt
                    if dN_coll > Ni:
                        dN_coll = Ni
                    if dN_coll > Nj:
                        dN_coll = Nj
                    dMi = dN_coll * mi
                    dMj = dN_coll * mj
                    dVdi = (dN_coll / Ni) * Vd_bin[i]
                    dVdj = (dN_coll / Nj) * Vd_bin[j]
                    N_bin[i] -= dN_coll
                    N_bin[j] -= dN_coll
                    M_bin[i] -= dMi
                    M_bin[j] -= dMj
                    Vd_bin[i] -= dVdi
                    Vd_bin[j] -= dVdj
                    g_prime = dMi + dMj
                    vd_prime = dVdi + dVdj
                    k = k_idx[i, j]
                    c = c_frac[i, j]

            if g_prime <= 0.0:
                continue

            if k >= n - 1:
                M_bin[n - 1] += g_prime
                N_bin[n - 1] += g_prime / m_c[n - 1]
                Vd_bin[n - 1] += vd_prime
                continue

            gk_new = M_bin[k] + g_prime
            gk_m1 = M_bin[k - 1] if k > 0 else 0.0
            gk_p1 = M_bin[k + 1]
            slope = 0.5 * (gk_p1 - gk_m1)
            flux_raw = (g_prime / gk_new) * (c * gk_new + 0.5 * c * (1.0 - c) * slope)
            if flux_raw < 0.0:
                flux = 0.0
            elif flux_raw > g_prime:
                flux = g_prime
            else:
                flux = flux_raw

            f_tr = flux / g_prime
            dMk = g_prime - flux
            dMk1 = flux
            M_bin[k] += dMk
            M_bin[k + 1] += dMk1
            N_bin[k] += dMk / m_c[k]
            N_bin[k + 1] += dMk1 / m_c[k + 1]
            Vd_bin[k] += vd_prime * (1.0 - f_tr)
            Vd_bin[k + 1] += vd_prime * f_tr


@nb.njit(cache=True)
def _updraft_w(t, w0, t_lift):
    if t < t_lift:
        return w0 * (1.0 - t / t_lift)
    return 0.0


@nb.njit(cache=True)
def _bin_moving_center_condensation(N_bin, M_bin, Vd_bin, S_ref, ln_m0, dln_m, t_sim, dt, w0, t_lift):
    """
    Jacobson (1997) Moving-Center Kohler condensation:
    Each occupied bin k evolves its ACTUAL droplet volume v_k = (M_bin[k]/N_bin[k])/rho_w
    continuously via adaptive Heun integration. At the end of dt, each bin moves intact
    to the single bin idx containing its new mass (ZERO two-bin diffusive splitting!).
    Conserves total number N, total liquid mass M, and total solute Vd to machine epsilon.
    """
    n = len(M_bin)
    v_cur = np.zeros(n)
    vd_cur = np.zeros(n)
    active = np.zeros(n, dtype=np.int8)
    for k in range(n):
        if N_bin[k] > 1e-30 and M_bin[k] > 1e-30:
            active[k] = 1
            v_cur[k] = (M_bin[k] / N_bin[k]) / RHO_W
            vd_cur[k] = Vd_bin[k] / N_bin[k]

    t = t_sim
    t_end = t_sim + dt
    dt_sub = min(0.05, dt)
    S = S_ref[0]

    dv1 = np.zeros(n)
    dv2 = np.zeros(n)
    v_tmp = np.zeros(n)

    while t < t_end - 1e-12:
        if t + dt_sub > t_end:
            dt_sub = t_end - t
        sum1 = 0.0
        for k in range(n):
            if active[k]:
                rk = (3.0 * v_cur[k] / (4.0 * math.pi))**(1.0 / 3.0)
                dv = 4.0 * math.pi * rk * G_THERMO * (S - 1.0 - A_KEL / rk + KAPPA_AERO * vd_cur[k] / v_cur[k])
                dv1[k] = dv
                sum1 += N_bin[k] * dv
        dS1 = Q1_THERMO * _updraft_w(t, w0, t_lift) - RHO_W * Q2_THERMO * sum1

        S_eu = S + dS1 * dt_sub
        valid = True
        for k in range(n):
            if active[k]:
                vt = v_cur[k] + dv1[k] * dt_sub
                if vt <= 0.1 * vd_cur[k] or vt <= 1e-24:
                    valid = False
                    break
                v_tmp[k] = vt
        if not valid:
            dt_sub = max(1e-4, dt_sub * 0.5)
            continue

        sum2 = 0.0
        for k in range(n):
            if active[k]:
                rk = (3.0 * v_tmp[k] / (4.0 * math.pi))**(1.0 / 3.0)
                dv = 4.0 * math.pi * rk * G_THERMO * (S_eu - 1.0 - A_KEL / rk + KAPPA_AERO * vd_cur[k] / v_tmp[k])
                dv2[k] = dv
                sum2 += N_bin[k] * dv
        dS2 = Q1_THERMO * _updraft_w(t + dt_sub, w0, t_lift) - RHO_W * Q2_THERMO * sum2

        S_h = S + 0.5 * (dS1 + dS2) * dt_sub
        err = abs(S_h - S_eu) / (1e-7 + 1e-4 * abs(S_h))
        for k in range(n):
            if active[k]:
                vh = v_cur[k] + 0.5 * (dv1[k] + dv2[k]) * dt_sub
                ev = abs(vh - v_tmp[k]) / (1e-21 + 1e-4 * abs(vh))
                if ev > err:
                    err = ev
        if err <= 1.0 or dt_sub <= 1e-4:
            t += dt_sub
            S = S_h
            for k in range(n):
                if active[k]:
                    vh = v_cur[k] + 0.5 * (dv1[k] + dv2[k]) * dt_sub
                    v_cur[k] = max(vh, 1e-24)
        fac = 0.9 * (err + 1e-12)**(-0.5)
        if fac < 0.2:
            fac = 0.2
        elif fac > 2.0:
            fac = 2.0
        dt_sub = min(max(dt_sub * fac, 1e-4), dt)

    S_ref[0] = S

    # Moving-center reassignment: each bin k moves intact to single nearest log-mass bin idx
    N_new = np.zeros(n)
    M_new = np.zeros(n)
    Vd_new = np.zeros(n)
    for k in range(n):
        if not active[k]:
            continue
        m_p = RHO_W * v_cur[k]
        idx = int(math.floor((math.log(m_p) - ln_m0) / dln_m + 0.5))
        if idx < 0:
            idx = 0
        elif idx >= n:
            idx = n - 1
        N_new[idx] += N_bin[k]
        M_new[idx] += N_bin[k] * m_p
        Vd_new[idx] += Vd_bin[k]

    for k in range(n):
        N_bin[k] = N_new[k]
        M_bin[k] = M_new[k]
        Vd_bin[k] = Vd_new[k]


def initialize_bin_aerosol_equilibrium(n_bins, Na_cm3, M_gccn_ug_m3, De_dry_um,
                                       r_min_um=0.2, r_max_um=1000.0, S0=0.99,
                                       sigma_g=1.835, r_d_max_um=20.0, n_quad=4000,
                                       normalize_gccn_cutoff=False):
    """Initialize deterministic Bin-SCE at RH = S0 (99%) by exact Kohler equilibrium."""
    m_c, r_c, dln_m, k_idx, c_frac = make_mass_grid(n_bins, r_min_um, r_max_um)
    ln_m0 = math.log(m_c[0])
    ln_rd = np.linspace(math.log(0.1e-6), math.log(r_d_max_um * 1e-6), n_quad)
    dln_rd = ln_rd[1] - ln_rd[0]
    rd_q = np.exp(ln_rd)
    D_max_norm = (2.0 * r_d_max_um) if normalize_gccn_cutoff else None
    dn_dr = aerosol_number_density_dr(
        rd_q, Na_cm3, M_gccn_ug_m3, De_dry_um, sigma_g=sigma_g, D_max_norm_um=D_max_norm
    )
    dN_q = dn_dr * rd_q * dln_rd

    # Vectorized Kohler equilibrium LUT
    rd_lut = np.geomspace(0.099e-6, r_d_max_um * 1.01e-6, 400)
    rw_lut = np.array([r_kohler_eq(x, S_ratio=S0) for x in rd_lut])
    rw_q = np.interp(np.log(rd_q), np.log(rd_lut), rw_lut)

    N_bin = np.zeros(n_bins, dtype=np.float64)
    M_bin = np.zeros(n_bins, dtype=np.float64)
    Vd_bin = np.zeros(n_bins, dtype=np.float64)
    for q in range(n_quad):
        if dN_q[q] <= 0.0:
            continue
        mp = (4.0 / 3.0) * math.pi * RHO_W * rw_q[q]**3
        vd = (4.0 / 3.0) * math.pi * rd_q[q]**3
        idx = int(math.floor((math.log(mp) - ln_m0) / dln_m + 0.5))
        if idx < 0:
            idx = 0
        elif idx >= n_bins:
            idx = n_bins - 1
        N_bin[idx] += dN_q[q]
        M_bin[idx] += dN_q[q] * mp
        Vd_bin[idx] += dN_q[q] * vd
    return m_c, r_c, dln_m, k_idx, c_frac, N_bin, M_bin, Vd_bin


def run_bin_parcel(Na_cm3, M_gccn_ug_m3, De_dry_um, kernel_mode, eps, R_l=75.0,
                   w0=1.0, t_lift=800.0, duration=3600.0, dt=1.0, n_bins=240,
                   sigma_g=1.835, out_every=10, r_d_max_um=20.0, normalize_gccn_cutoff=False):
    """
    Run deterministic 0D parcel Bin-SCE:
    Jacobson (1997) zero-diffusion Moving-Center Kohler condensation during lifting +
    Bott (1998) Linear Flux Method collision-coalescence throughout [0, duration].
    """
    m_c, r_c, dln_m, k_idx, c_frac, N_bin, M_bin, Vd_bin = initialize_bin_aerosol_equilibrium(
        n_bins, Na_cm3, M_gccn_ug_m3, De_dry_um, sigma_g=sigma_g, r_d_max_um=r_d_max_um,
        normalize_gccn_cutoff=normalize_gccn_cutoff
    )
    K_mat = build_kernel_matrix(r_c, kernel_mode, eps, R_l)
    ln_m0 = math.log(m_c[0])
    S_ref = np.array([1.0], dtype=np.float64)

    n_steps = int(round(duration / dt))
    n_out = n_steps // out_every + 1
    times = np.zeros(n_out)
    lwc_tot = np.zeros(n_out)
    lwc_drz = np.zeros(n_out)
    lwc_big = np.zeros(n_out)
    N_gt20 = np.zeros(n_out)
    N_gt25 = np.zeros(n_out)
    N_gt30 = np.zeros(n_out)
    Z_tot_dBZ = np.zeros(n_out)
    Z_drz_dBZ = np.zeros(n_out)

    def record(oi, t_now, use_moving=True):
        times[oi] = t_now
        lwc_tot[oi] = np.sum(M_bin)
        if use_moving:
            occ = (N_bin > 1e-30) & (M_bin > 1e-30)
            m_act = np.where(occ, M_bin / np.where(occ, N_bin, 1.0), m_c)
            r_act = (3.0 * m_act / (4.0 * math.pi * RHO_W))**(1.0 / 3.0)
            N_cur = np.where(occ, N_bin, 0.0)
        else:
            r_act = r_c
            N_cur = M_bin / m_c
        m20 = r_act > 20e-6
        m25 = r_act > 25e-6
        m30 = r_act > 30e-6
        m40 = r_act > 40e-6
        lwc_drz[oi] = np.sum(M_bin[m25])
        lwc_big[oi] = np.sum(M_bin[m40])
        N_gt20[oi] = np.sum(N_cur[m20])
        N_gt25[oi] = np.sum(N_cur[m25])
        N_gt30[oi] = np.sum(N_cur[m30])
        D_mm6 = (2.0 * r_act * 1e3)**6
        Z_tot_dBZ[oi] = 10.0 * math.log10(max(np.sum(N_cur * D_mm6), 1e-12))
        Z_drz_dBZ[oi] = 10.0 * math.log10(max(np.sum(N_cur[m25] * D_mm6[m25]), 1e-12))

    oi = 0
    record(oi, 0.0, use_moving=True)
    cond_done = False
    for step in range(1, n_steps + 1):
        t_sim = (step - 1) * dt
        if t_sim < t_lift + 50.0:
            _bin_moving_center_condensation(N_bin, M_bin, Vd_bin, S_ref, ln_m0, dln_m, t_sim, dt, w0, t_lift)
            bott_lfm_step_two_moment(N_bin, M_bin, Vd_bin, m_c, K_mat, k_idx, c_frac, dt)
        else:
            if not cond_done:
                # Re-project moving-center bins cleanly once onto fixed grid centers (exact mass conserving)
                M_proj = np.zeros(n_bins)
                for k in range(n_bins):
                    if N_bin[k] > 1e-30 and M_bin[k] > 1e-30:
                        mp = M_bin[k] / N_bin[k]
                        pos = (math.log(mp) - ln_m0) / dln_m
                        idx = int(math.floor(pos))
                        if idx < 0:
                            M_proj[0] += M_bin[k]
                        elif idx >= n_bins - 1:
                            M_proj[n_bins - 1] += M_bin[k]
                        else:
                            wh = max(0.0, min(1.0, (mp - m_c[idx]) / (m_c[idx + 1] - m_c[idx])))
                            wl = 1.0 - wh
                            M_proj[idx] += N_bin[k] * wl * m_c[idx]
                            M_proj[idx + 1] += N_bin[k] * wh * m_c[idx + 1]
                M_bin[:] = M_proj
                cond_done = True
            bott_lfm_step(M_bin, m_c, K_mat, k_idx, c_frac, dt)
        if step % out_every == 0:
            oi += 1
            record(oi, step * dt, use_moving=(not cond_done))

    return _summarize_timeseries(
        times, lwc_tot, lwc_drz, lwc_big, N_gt20, N_gt25, N_gt30,
        Z_tot_dBZ, Z_drz_dBZ, rain_acc_mm=np.zeros(n_out), M_final=M_bin, r_c=r_c
    )


# =============================================================================
# SOLVER B: LAGRANGIAN SUPER-DROPLET METHOD (SHIMA ET AL. 2009) - 0D & 1D COLUMN
# =============================================================================

@nb.njit(cache=True)
def _sdm_cell_coalesce(idxs, xi, v, v_d, dt, dv, use_lut, lut, ln_r0, inv_dln,
                       mode, eps, R_l, hall_tab, pg_tab, psc_tab, pcb_tab, rand_perm, rand_phi):
    n_s = len(idxs)
    if n_s < 2:
        return
    n_pair = n_s // 2
    p_ratio = n_s * (n_s - 1.0) / (2.0 * n_pair)

    for alpha in range(n_pair):
        j = idxs[rand_perm[2 * alpha]]
        k = idxs[rand_perm[2 * alpha + 1]]
        if xi[j] <= 0.0 or xi[k] <= 0.0:
            continue
        r1 = (3.0 * v[j] / (4.0 * math.pi))**(1.0 / 3.0)
        r2 = (3.0 * v[k] / (4.0 * math.pi))**(1.0 / 3.0)
        if use_lut:
            K_jk = lookup_kernel_lut(r1, r2, lut, ln_r0, inv_dln)
        else:
            K_jk = collection_kernel(r1, r2, mode, eps, R_l, hall_tab, pg_tab, psc_tab, pcb_tab)
        if K_jk <= 0.0:
            continue
        if xi[j] < xi[k]:
            tmp = j
            j = k
            k = tmp
        p_alpha = xi[j] * p_ratio * (K_jk * dt / dv)
        gamma = math.floor(p_alpha)
        if (p_alpha - gamma) > rand_phi[alpha]:
            gamma += 1.0
        if gamma > 0.0:
            max_gamma = math.floor(xi[j] / xi[k])
            if gamma > max_gamma:
                gamma = max_gamma
            if gamma <= 0.0:
                continue
            rem = xi[j] - gamma * xi[k]
            if rem > 0.0:
                xi[j] = rem
                v[k] += gamma * v[j]
                v_d[k] += gamma * v_d[j]
            else:
                half_k = math.floor(xi[k] * 0.5)
                if half_k >= 1.0:
                    xi[j] = half_k
                    xi[k] -= half_k
                    v[k] += gamma * v[j]
                    v[j] = v[k]
                    v_d[k] += gamma * v_d[j]
                    v_d[j] = v_d[k]
                else:
                    xi[j] = 0.0
                    v[k] += gamma * v[j]
                    v_d[k] += gamma * v_d[j]


@nb.njit(cache=True)
def _sdm_cond_step(t_sim, dt_step, S, xi, v, v_d, z, dz, n_cells, z_max, dv_cell, w0, t_lift,
                   dvdt1, dvdt2, v_eu, sum1, sum2, dS1, dS2, S_eu, dt_sub_in):
    t = t_sim
    t_end = t_sim + dt_step
    dt_sub = dt_sub_in if dt_sub_in <= dt_step else dt_step
    n_total = len(v)
    c_r = (3.0 / (4.0 * math.pi))**(1.0 / 3.0)
    c_4piG = 4.0 * math.pi * G_THERMO

    while t < t_end - 1e-12:
        if t + dt_sub > t_end:
            dt_sub = t_end - t
        for c in range(n_cells):
            sum1[c] = 0.0
        for i in range(n_total):
            if xi[i] > 0.0 and 0.0 <= z[i] < z_max:
                c = int(z[i] / dz)
                if c >= n_cells:
                    c = n_cells - 1
                r = c_r * (v[i]**(1.0 / 3.0))
                dv = c_4piG * r * (S[c] - 1.0 - A_KEL / r + KAPPA_AERO * v_d[i] / v[i])
                dvdt1[i] = dv
                sum1[c] += xi[i] * dv
            else:
                dvdt1[i] = 0.0
        w_now = _updraft_w(t, w0, t_lift)
        for c in range(n_cells):
            dS1[c] = Q1_THERMO * w_now - RHO_W * Q2_THERMO * (sum1[c] / dv_cell)
            S_eu[c] = S[c] + dS1[c] * dt_sub

        valid = True
        for i in range(n_total):
            if xi[i] > 0.0 and 0.0 <= z[i] < z_max:
                vt = v[i] + dvdt1[i] * dt_sub
                if vt <= 0.1 * v_d[i] or vt <= 1e-24:
                    valid = False
                    break
                v_eu[i] = vt
            else:
                v_eu[i] = v[i]
        if not valid:
            dt_sub = max(1e-3, dt_sub * 0.5)
            continue

        for c in range(n_cells):
            sum2[c] = 0.0
        for i in range(n_total):
            if xi[i] > 0.0 and 0.0 <= z[i] < z_max:
                c = int(z[i] / dz)
                if c >= n_cells:
                    c = n_cells - 1
                r = c_r * (v_eu[i]**(1.0 / 3.0))
                dv = c_4piG * r * (S_eu[c] - 1.0 - A_KEL / r + KAPPA_AERO * v_d[i] / v_eu[i])
                dvdt2[i] = dv
                sum2[c] += xi[i] * dv
            else:
                dvdt2[i] = 0.0
        w_next = _updraft_w(t + dt_sub, w0, t_lift)
        err = 0.0
        for c in range(n_cells):
            dS2[c] = Q1_THERMO * w_next - RHO_W * Q2_THERMO * (sum2[c] / dv_cell)
            Sh = S[c] + 0.5 * (dS1[c] + dS2[c]) * dt_sub
            eS = abs(Sh - S_eu[c]) / (1e-7 + 1e-4 * abs(Sh))
            if eS > err:
                err = eS
        for i in range(n_total):
            if xi[i] > 0.0 and 0.0 <= z[i] < z_max:
                vh = v[i] + 0.5 * (dvdt1[i] + dvdt2[i]) * dt_sub
                ev = abs(vh - v_eu[i]) / (1e-18 + 1e-3 * abs(vh))
                if ev > err:
                    err = ev
        if err <= 1.0 or dt_sub <= 1e-3:
            t += dt_sub
            for c in range(n_cells):
                S[c] = S[c] + 0.5 * (dS1[c] + dS2[c]) * dt_sub
            for i in range(n_total):
                if xi[i] > 0.0 and 0.0 <= z[i] < z_max:
                    vh = v[i] + 0.5 * (dvdt1[i] + dvdt2[i]) * dt_sub
                    v[i] = max(vh, 1e-24)
        fac = 0.9 * (err + 1e-12)**(-0.5)
        if fac < 0.2:
            fac = 0.2
        elif fac > 2.0:
            fac = 2.0
        dt_sub = min(max(dt_sub * fac, 1e-3), dt_step)
    return dt_sub


@nb.njit(cache=True)
def _sdm_run_loop(z, xi, v, v_d, S, Lz, n_cells, dt, n_steps, out_every,
                  w0, t_lift, do_sediment, use_lut, lut, ln_r0, inv_dln,
                  mode, eps, R_l, seed, hall_tab, pg_tab, psc_tab, pcb_tab):
    np.random.seed(seed)
    n_total = len(z)
    dz = Lz / n_cells
    dv_cell = 1.0 * dz
    col_vol = 1.0 * Lz

    n_out = n_steps // out_every + 1
    times = np.zeros(n_out)
    lwc_tot = np.zeros(n_out)
    lwc_drz = np.zeros(n_out)
    lwc_big = np.zeros(n_out)
    N_gt20 = np.zeros(n_out)
    N_gt25 = np.zeros(n_out)
    N_gt30 = np.zeros(n_out)
    Z_tot_dBZ = np.zeros(n_out)
    Z_drz_dBZ = np.zeros(n_out)
    rain_acc_mm = np.zeros(n_out)
    rain_drz25_mm = np.zeros(n_out)

    head = np.empty(n_cells, dtype=np.int32)
    next_idx = np.empty(n_total, dtype=np.int32)
    idxs_buf = np.empty(n_total, dtype=np.int32)
    dvdt1 = np.zeros(n_total)
    dvdt2 = np.zeros(n_total)
    v_eu = np.zeros(n_total)
    sum1 = np.zeros(n_cells)
    sum2 = np.zeros(n_cells)
    dS1 = np.zeros(n_cells)
    dS2 = np.zeros(n_cells)
    S_eu = np.zeros(n_cells)
    dt_sub_cur = min(0.05, dt)

    R_acc = 0.0
    R_drz25 = 0.0
    R_big40 = 0.0
    C_acc = 0.0

    oi = 0
    for step in range(0, n_steps + 1):
        if step > 0:
            t_sim = (step - 1) * dt
            if t_sim < t_lift + 50.0:
                dt_sub_cur = _sdm_cond_step(
                    t_sim, dt, S, xi, v, v_d, z, dz, n_cells, Lz, dv_cell, w0, t_lift,
                    dvdt1, dvdt2, v_eu, sum1, sum2, dS1, dS2, S_eu, dt_sub_cur
                )

            for c in range(n_cells):
                head[c] = -1
            for i in range(n_total):
                if xi[i] > 0.0 and 0.0 <= z[i] < Lz:
                    c = int(z[i] / dz)
                    if c >= n_cells:
                        c = n_cells - 1
                    next_idx[i] = head[c]
                    head[c] = i
            for c in range(n_cells):
                curr = head[c]
                cnt = 0
                while curr != -1:
                    idxs_buf[cnt] = curr
                    cnt += 1
                    curr = next_idx[curr]
                if cnt >= 2:
                    idxs_c = idxs_buf[:cnt]
                    perm = np.arange(cnt, dtype=np.int32)
                    n_pair = cnt // 2
                    for a in range(2 * n_pair):
                        sw = a + int(np.random.random() * (cnt - a))
                        if sw >= cnt:
                            sw = cnt - 1
                        tmp = perm[a]
                        perm[a] = perm[sw]
                        perm[sw] = tmp
                    phi = np.random.random(n_pair)
                    _sdm_cell_coalesce(idxs_c, xi, v, v_d, dt, dv_cell, use_lut, lut, ln_r0, inv_dln,
                                       mode, eps, R_l, hall_tab, pg_tab, psc_tab, pcb_tab, perm, phi)

            if do_sediment:
                for i in range(n_total):
                    if xi[i] > 0.0:
                        rad = (3.0 * v[i] / (4.0 * math.pi))**(1.0 / 3.0)
                        z[i] -= v_terminal(rad) * dt
                        if z[i] < 0.0:
                            mass_kg = xi[i] * v[i] * RHO_W
                            if rad > 30e-6:
                                R_acc += mass_kg
                            else:
                                C_acc += mass_kg
                            if rad > 25e-6:
                                R_drz25 += mass_kg
                            if rad > 40e-6:
                                R_big40 += mass_kg
                            xi[i] = 0.0

        if step % out_every == 0:
            m_tot = 0.0
            m_drz = 0.0
            m_big = 0.0
            n20 = 0.0
            n25 = 0.0
            n30 = 0.0
            z_tot_lin = 0.0
            z_drz_lin = 0.0
            for i in range(n_total):
                if xi[i] > 0.0:
                    rad = (3.0 * v[i] / (4.0 * math.pi))**(1.0 / 3.0)
                    mi = xi[i] * v[i] * RHO_W
                    m_tot += mi
                    D_mm6 = (2.0 * rad * 1e3)**6
                    z_tot_lin += xi[i] * D_mm6
                    if rad > 20e-6:
                        n20 += xi[i]
                    if rad > 25e-6:
                        m_drz += mi
                        n25 += xi[i]
                        z_drz_lin += xi[i] * D_mm6
                    if rad > 30e-6:
                        n30 += xi[i]
                    if rad > 40e-6:
                        m_big += mi
            times[oi] = step * dt
            lwc_tot[oi] = (m_tot + R_acc + C_acc) / col_vol
            lwc_drz[oi] = (m_drz + R_drz25) / col_vol
            lwc_big[oi] = (m_big + R_big40) / col_vol
            N_gt20[oi] = n20 / col_vol
            N_gt25[oi] = n25 / col_vol
            N_gt30[oi] = n30 / col_vol
            Z_tot_dBZ[oi] = 10.0 * math.log10(max(z_tot_lin / col_vol, 1e-12))
            Z_drz_dBZ[oi] = 10.0 * math.log10(max(z_drz_lin / col_vol, 1e-12))
            rain_acc_mm[oi] = R_acc
            rain_drz25_mm[oi] = R_drz25
            oi += 1

    return times, lwc_tot, lwc_drz, lwc_big, N_gt20, N_gt25, N_gt30, Z_tot_dBZ, Z_drz_dBZ, rain_acc_mm, rain_drz25_mm


# Cache kernel LUTs by (mode, eps, R_l, n_lut) to avoid rebuilding across ensemble seeds
_LUT_CACHE = {}


def get_kernel_lut(mode, eps, R_l=75.0, n_lut=256):
    key = (int(mode), float(eps), float(R_l), int(n_lut))
    if key not in _LUT_CACHE:
        _LUT_CACHE[key] = build_kernel_lut(mode, eps, R_l, n_lut=n_lut)
    return _LUT_CACHE[key]


def run_sdm_simulation(Na_cm3, M_gccn_ug_m3, De_dry_um, kernel_mode, eps, R_l=75.0,
                       w0=1.0, t_lift=800.0, duration=3600.0, dt=1.0,
                       Lz=400.0, n_cells=16, N_sd=20000, do_sediment=True,
                       sigma_g=1.835, r_d_max_um=20.0, seed=0, out_every=10,
                       use_lut=True, n_lut=256, normalize_gccn_cutoff=False):
    """Run one realization of Lagrangian SDM (0D if n_cells=1 & do_sediment=False, else 1D column)."""
    rng = np.random.default_rng(seed)
    col_vol = 1.0 * Lz

    ln_lo = math.log(0.1e-6)
    ln_hi = math.log(r_d_max_um * 1e-6)
    dln = (ln_hi - ln_lo) / N_sd
    u_strat = (np.arange(N_sd) + rng.random(N_sd)) / N_sd
    r_d = np.exp(ln_lo + u_strat * (ln_hi - ln_lo))

    D_max_norm_um = 2.0 * r_d_max_um if normalize_gccn_cutoff else None
    dn_dr = aerosol_number_density_dr(r_d, Na_cm3, M_gccn_ug_m3, De_dry_um, sigma_g=sigma_g,
                                      D_max_norm_um=D_max_norm_um)
    xi_mean = dn_dr * r_d * dln * col_vol
    xi = np.floor(xi_mean) + (rng.random(N_sd) < (xi_mean - np.floor(xi_mean))).astype(np.float64)

    rd_lut = np.geomspace(0.099e-6, r_d_max_um * 1.01e-6, 400)
    rw_lut = np.array([r_kohler_eq(x, S_ratio=0.99) for x in rd_lut])
    r0 = np.interp(np.log(r_d), np.log(rd_lut), rw_lut)

    v_d = (4.0 / 3.0) * math.pi * r_d**3
    v = (4.0 / 3.0) * math.pi * r0**3
    z = rng.uniform(0.0, Lz, N_sd)
    S = np.ones(n_cells, dtype=np.float64)
    n_steps = int(round(duration / dt))

    if use_lut:
        lut, ln_r0, inv_dln = get_kernel_lut(kernel_mode, eps, R_l, n_lut=n_lut)
    else:
        lut = np.zeros((2, 2), dtype=np.float64)
        ln_r0, inv_dln = 0.0, 1.0

    times, lwc_tot, lwc_drz, lwc_big, N_gt20, N_gt25, N_gt30, Z_tot_dBZ, Z_drz_dBZ, rain_acc_mm, rain_drz25_mm = _sdm_run_loop(
        z, xi, v, v_d, S, Lz, n_cells, dt, n_steps, out_every,
        w0, t_lift, do_sediment, use_lut, lut, ln_r0, inv_dln,
        kernel_mode, eps, R_l, int(seed + 10007),
        HALL_TAB, PINSKY_GRAV_TAB, PINSKY_SC_TAB, PINSKY_CB_TAB
    )
    return _summarize_timeseries(
        times, lwc_tot, lwc_drz, lwc_big, N_gt20, N_gt25, N_gt30,
        Z_tot_dBZ, Z_drz_dBZ, rain_acc_mm=rain_acc_mm, rain_drz25_mm=rain_drz25_mm
    )


def _first_crossing_time(times, vals, threshold, t_min=60.0):
    """Linearly interpolated first-crossing time (s) for t >= t_min, or NaN if not reached."""
    for i in range(len(vals)):
        if times[i] < t_min:
            continue
        if vals[i] >= threshold:
            if i == 0 or times[i - 1] < t_min:
                return float(times[i])
            v0, v1 = vals[i - 1], vals[i]
            if v1 <= v0:
                return float(times[i])
            return float(times[i - 1] + (times[i] - times[i - 1]) * (threshold - v0) / (v1 - v0))
    return float("nan")


def _summarize_timeseries(times, lwc_tot, lwc_drz, lwc_big, N_gt20, N_gt25, N_gt30,
                          Z_tot_dBZ, Z_drz_dBZ, rain_acc_mm, rain_drz25_mm=None, M_final=None, r_c=None):
    # Normalize drizzle mass fraction by PEAK adiabatic cloud water (eliminates t=0 haze division!)
    q_peak = max(float(np.max(lwc_tot)), 1e-9)
    q_frac = lwc_drz / q_peak
    q40_frac = lwc_big / q_peak

    # Multiple consistent drizzle-onset times (t >= 60 s after cloud initiation):
    #   t_q1   : drizzle water (r>25um) / peak LWC >= 1%
    #   t_q5   : drizzle water (r>25um) / peak LWC >= 5%
    #   t_q40  : large drizzle water (r>40um) / peak LWC >= 1% (purely coalescence-grown)
    #   t_Zdrz : drizzle-drop (r>25um) radar reflectivity Z_drz >= -15 dBZ
    #   t_N25  : abundance of first collecting drops N(r>25um) >= 10 L^-1
    t_q1 = _first_crossing_time(times, q_frac, 0.01, t_min=60.0)
    t_q5 = _first_crossing_time(times, q_frac, 0.05, t_min=60.0)
    t_q40 = _first_crossing_time(times, q40_frac, 0.01, t_min=60.0)
    t_Zdrz = _first_crossing_time(times, Z_drz_dBZ, -15.0, t_min=60.0)
    t_N25 = _first_crossing_time(times, N_gt25, 1e4, t_min=60.0)

    def at_t(arr, t_target):
        return float(np.interp(t_target, times, arr))

    res = {
        "times": times,
        "lwc_tot": lwc_tot,
        "lwc_drz": lwc_drz,
        "q_frac": q_frac,
        "q40_frac": q40_frac,
        "N_gt20_L": N_gt20 * 1e-3,
        "N_gt25_L": N_gt25 * 1e-3,
        "N_gt30_L": N_gt30 * 1e-3,
        "Z_tot_dBZ": Z_tot_dBZ,
        "Z_drz_dBZ": Z_drz_dBZ,
        "rain_acc_mm": rain_acc_mm,
        "t_q1": t_q1,
        "t_q5": t_q5,
        "t_q40": t_q40,
        "t_Zdrz": t_Zdrz,
        "t_N25": t_N25,
        "N20_at_900s_L": at_t(N_gt20, 900.0) * 1e-3,
        "N25_at_900s_L": at_t(N_gt25, 900.0) * 1e-3,
        "N20_at_1200s_L": at_t(N_gt20, 1200.0) * 1e-3,
        "N25_at_1200s_L": at_t(N_gt25, 1200.0) * 1e-3,
        "N20_at_1800s_L": at_t(N_gt20, 1800.0) * 1e-3,
        "N25_at_1800s_L": at_t(N_gt25, 1800.0) * 1e-3,
        "N25_peak_L": float(np.max(N_gt25) * 1e-3),
        "N20_peak_L": float(np.max(N_gt20) * 1e-3),
        "q_frac_final": float(q_frac[-1]),
        "q40_frac_final": float(q40_frac[-1]),
        "lwc_peak_gm3": float(q_peak * 1e3),
        "rain_final_mm": float(rain_acc_mm[-1]),
    }
    if rain_drz25_mm is not None:
        res["rain_drz25_final_mm"] = float(rain_drz25_mm[-1])
    if M_final is not None:
        res["M_final"] = M_final
        res["r_c"] = r_c
    return res
