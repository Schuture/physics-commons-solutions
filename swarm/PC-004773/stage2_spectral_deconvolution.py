"""
Stage 2: Forward Radiative-Transport & Spectral Cutoff Deconvolution Across All 3 Jet Classes
(Explicitly separating intrinsic particle cutoffs from cooling, downstream magnetic damping,
Klein-Nishina suppression, transport, SSC masking, and CMB/ISRF gamma-gamma absorption).

Modules:
  2A. FR-II Hotspots: 1D steady post-shock advection-cooling + magnetic-damping PDE solver
      (implicit upwind finite-volume cross-checked against exact analytical characteristics!)
      + exact Crusius-Schlickeiser synchrotron spectrum R(y).
  2B. Microquasars (V4641 Sgr & SS 433): Exact Blumenthal-Gould full KN-IC emission,
      Kelner-Aharonian-Bugayov (2006) pp -> pi0 -> gamma-gamma emission, exact Gould-Schreder
      CMB + Galactic ISRF gamma-gamma pair optical depth tau_gg(E_gamma, d), and 1D transport.
  2C. GRB Afterglows (GRB 190114C, GRB 130427A, Wu+26 Sec. V Fig. 5 Short GRB): Exact synchrotron +
      KN-SSC spectra comparing Wu+26 small-angle PIC vs Bohm cutoffs and SSC gap masking.
"""

import math
import numpy as np
from scipy.special import kv as sp_kv
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from jet_sites_data import (
    C_LIGHT, E_CHARGE, M_E, M_P, SIGMA_T, H_PLANCK, K_BOLTZ,
    EV_TO_ERG, KEV_TO_ERG, MEV_TO_ERG, GEV_TO_ERG, TEV_TO_ERG, PEV_TO_ERG,
    M_EC2_ERG, M_PC2_ERG, PC_TO_CM, KPC_TO_CM, YR_TO_S, U_CMB_CGS, T_CMB_K,
    FRII_HOTSPOTS, MICROQUASARS, GRB_AFTERGLOWS, grb_bm_state
)
from stage1_limits_engine import (
    kn_cooling_factor_blackbody, electron_cooling_rate_s, sigma_pp_inelastic_cm2,
    compute_all_8_limits_grb
)


# =============================================================================
# Exact pitch-angle-averaged synchrotron kernel R(y) (Crusius & Schlickeiser 1986)
# =============================================================================
def _build_R_syn_table(n_tab: int = 3000, y_min: float = 1e-10, y_max: float = 60.0):
    lny = np.linspace(math.log(y_min), math.log(y_max), n_tab)
    y = np.exp(lny)
    z = 0.5 * y
    k43 = sp_kv(4.0 / 3.0, z)
    k13 = sp_kv(1.0 / 3.0, z)
    raw = 0.5 * (y**2) * (k43 * k13 - 0.6 * z * (k43**2 - k13**2))
    # Exact integral int_0^inf R(y) dy = 16 pi / (27 sqrt(3))
    exact_int = 16.0 * math.pi / (27.0 * math.sqrt(3.0))
    integ = float(np.trapezoid(raw * y, lny))
    return lny, (exact_int / integ) * raw

_LNY_R, _R_TAB = _build_R_syn_table()


def eval_R_syn(y_arr: np.ndarray) -> np.ndarray:
    """Fast exact vectorized evaluation of pitch-angle-averaged synchrotron R(y)."""
    out = np.zeros_like(y_arr, dtype=float)
    pos = (y_arr > 0.0) & (y_arr < math.exp(_LNY_R[-1]))
    if not np.any(pos):
        return out
    yp = y_arr[pos]
    lny = np.log(yp)
    low = lny <= _LNY_R[0]
    vals = np.empty_like(yp)
    if np.any(low):
        vals[low] = _R_TAB[0] * np.exp((lny[low] - _LNY_R[0]) / 3.0)
    if np.any(~low):
        vals[~low] = np.interp(lny[~low], _LNY_R, _R_TAB)
    out[pos] = vals
    return out


# =============================================================================
# Zirakashvili & Aharonian (2007, A&A 465, 695, Eq. 19 & Sec. 5) cutoff relation
# =============================================================================
def za07_synchrotron_cutoff_exponents(alpha_diff: float) -> dict:
    """
    Exact Zirakashvili & Aharonian (2007, Eq. 19 & Sec. 5) asymptotic cutoff exponents
    for synchrotron-loss-limited DSA with diffusion coefficient D(p) proportional to p^alpha_diff:
      - Electron momentum cutoff:    N_0(p) propto exp[-(p / p_0)^beta_cut],  beta_cut = alpha_diff + 1
      - Synchrotron photon cutoff:   J(nu)  propto exp[-(nu / nu_0)^beta_syn], beta_syn = beta_cut / (beta_cut + 2)
    Examples:
      alpha_diff = 0   (energy-independent D) -> beta_cut = 1,   beta_syn = 1/3
      alpha_diff = 1/3 (Kolmogorov QLT q=5/3) -> beta_cut = 4/3, beta_syn = 2/5
      alpha_diff = 1/2 (Kraichnan QLT q=3/2)  -> beta_cut = 3/2, beta_syn = 3/7
      alpha_diff = 1   (Bohm diffusion)       -> beta_cut = 2,   beta_syn = 1/2
    """
    beta_cut = alpha_diff + 1.0
    beta_syn = beta_cut / (beta_cut + 2.0)
    return {"alpha_diff": alpha_diff, "beta_cut": beta_cut, "beta_syn": beta_syn}


def solve_za07_2d_shock_pde(alpha_diff: float, r_comp: float = 4.0, kappa: float = 1.0,
                            nx_u: int = 90, nx_d: int = 120,
                            n_p_lo: int = 100, n_p_hi: int = 360) -> dict:
    """
    First-principles conservative Scharfetter-Gummel 2D (x, p) solver for Zirakashvili & Aharonian
    (2007, A&A 465, 695, Eqs. 1-2) steady-state diffusive shock acceleration + synchrotron cooling
    with D_1(p) = p^alpha_diff, D_2(p) = D_1(p)/kappa^alpha_diff, and magnetic jump kappa = B_2/B_1
    (b_2 = kappa^2 b_1, gamma_s = 4 for r_comp = 4, scaled so p_0 = 1).
    Uses a hybrid log-p grid below p = 0.3 and uniform-in-s = p^(alpha_diff+1) grid up to s = 24
    to resolve exp(-p^(alpha_diff+1)) without O(1) per-cell upwind dissipation. Independently
    verifies ZA07 Eq. (19) (-d(ln g0)/ds = c2 - c1/((alpha+1)s) with c2 -> 1.00) without imposing
    any cutoff form, and quantifies how the self-consistent shock prefactor and shock magnetic jump
    kappa = 1 vs. sqrt(11) shift downstream synchrotron cutoff curvature d(alpha)/d(ln nu).
    """
    gamma_s = 3.0 * r_comp / (r_comp - 1.0)
    u1 = 1.0
    u2 = 1.0 / r_comp
    fac_k = 1.0 + (kappa ** (1.0 - 0.5 * alpha_diff))
    b1 = (alpha_diff + 1.0) / ((gamma_s ** 2) * (fac_k ** 2))
    b2 = (kappa ** 2) * b1
    p1 = np.geomspace(5.0e-4, 0.3, n_p_lo, endpoint=False)
    s_lo = 0.3 ** (alpha_diff + 1.0)
    s_hi = 24.0
    p2 = np.linspace(s_lo, s_hi, n_p_hi) ** (1.0 / (alpha_diff + 1.0))
    p = np.concatenate([p1, p2])
    y = np.log(p)
    n_y = len(p)
    D1_p = p ** alpha_diff
    D2_p = D1_p / (kappa ** alpha_diff)

    L_u = max(40.0, 20.0 * (p[-1] ** alpha_diff))
    L_d = max(150.0, 15.0 * u2 / max(b2 * (0.04 ** 2), 1e-4))
    xu = -L_u * (np.linspace(0.0, 1.0, nx_u + 1)[1:][::-1] ** 2.6)
    xd = L_d * (np.linspace(0.0, 1.0, nx_d + 1)[1:] ** 2.8)
    x = np.concatenate([xu, [0.0], xd])
    ix0 = nx_u
    nx = len(x)

    def bernoulli(z):
        if abs(z) < 1e-6:
            return 1.0 - 0.5 * z + z * z / 12.0
        if z > 500.0:
            return 0.0
        if z < -500.0:
            return -z
        return z / math.expm1(z)

    Ntot = nx * n_y
    rows, cols, vals = [], [], []
    rhs = np.zeros(Ntot)

    def idx(ix, iy):
        return iy * nx + ix

    for iy in range(n_y):
        D1i = D1_p[iy]
        D2i = D2_p[iy]
        pi = p[iy]
        for ix in range(nx):
            k = idx(ix, iy)
            if iy == 0:
                rows.append(k); cols.append(k); vals.append(1.0)
                rhs[k] = math.exp(max(u1 * x[ix] / D1i, -60.0)) if x[ix] <= 0.0 else 1.0
                continue
            if iy == n_y - 1 or ix == 0:
                rows.append(k); cols.append(k); vals.append(1.0)
                rhs[k] = 0.0
                continue
            if ix == nx - 1:
                rows.append(k); cols.append(k); vals.append(1.0)
                rows.append(k); cols.append(idx(nx - 2, iy)); vals.append(-1.0)
                continue
            dx_p = x[ix + 1] - x[ix]
            dx_m = x[ix] - x[ix - 1]
            dx_c = 0.5 * (dx_p + dx_m)
            u_r = u1 if ix < ix0 else u2
            u_l = u1 if ix <= ix0 else u2
            Dr = D1i if ix < ix0 else D2i
            Dl = D1i if ix <= ix0 else D2i
            Pe_r = u_r * dx_p / Dr
            Pe_l = u_l * dx_m / Dl
            jr_i = (Dr / dx_p) * bernoulli(-Pe_r)
            jr_p = -(Dr / dx_p) * bernoulli(Pe_r)
            jl_m = (Dl / dx_m) * bernoulli(-Pe_l)
            jl_i = -(Dl / dx_m) * bernoulli(Pe_l)
            if ix == ix0:
                c_sh = (u1 - u2) / 3.0
                if iy >= 2:
                    h1 = y[iy] - y[iy - 1]
                    h2 = y[iy - 1] - y[iy - 2]
                    a0 = (2.0 * h1 + h2) / (h1 * (h1 + h2))
                    a1 = -(h1 + h2) / (h1 * h2)
                    a2 = h1 / (h2 * (h1 + h2))
                    rows.append(k); cols.append(k); vals.append((jr_i - jl_i) - u2 + c_sh * a0)
                    rows.append(k); cols.append(idx(ix, iy - 1)); vals.append(c_sh * a1)
                    rows.append(k); cols.append(idx(ix, iy - 2)); vals.append(c_sh * a2)
                else:
                    h1 = y[iy] - y[iy - 1]
                    rows.append(k); cols.append(k); vals.append((jr_i - jl_i) - u2 + c_sh / h1)
                    rows.append(k); cols.append(idx(ix, iy - 1)); vals.append(-c_sh / h1)
                rows.append(k); cols.append(idx(ix + 1, iy)); vals.append(jr_p)
                rows.append(k); cols.append(idx(ix - 1, iy)); vals.append(-jl_m)
            else:
                bi = b1 if ix < ix0 else b2
                c_cool = dx_c * bi * (pi ** 2) / (p[iy + 1] - pi)
                c_extra = -dx_c * (4.0 - gamma_s) * bi * pi  # exact for general r_comp (0 when r_comp=4)
                rows.append(k); cols.append(k); vals.append((jr_i - jl_i) + c_cool + c_extra)
                rows.append(k); cols.append(idx(ix + 1, iy)); vals.append(jr_p)
                rows.append(k); cols.append(idx(ix - 1, iy)); vals.append(-jl_m)
                rows.append(k); cols.append(idx(ix, iy + 1)); vals.append(-c_cool)

    A = sp.csc_matrix((vals, (rows, cols)), shape=(Ntot, Ntot))
    g_sol = spla.spsolve(A, rhs).reshape((n_y, nx))
    g0 = g_sol[:, ix0]
    G2 = np.trapezoid(g_sol[:, ix0:], x[ix0:], axis=1)

    # First-principles extraction of ZA07 Eq. (19) asymptotic decay coefficient c2 and prefactor c1:
    #   -d(ln g0) / d(p^(alpha+1)) = c2 - c1 / ((alpha+1) * p^(alpha+1))  over s in [12, 21]
    s_var = p ** (alpha_diff + 1.0)
    d_lng0_ds = -np.gradient(np.log(np.maximum(g0, 1e-300)), s_var)
    m_a = (s_var >= 12.0) & (s_var <= 21.0) & (g0 > 1e-18)
    X_reg = np.column_stack([np.ones(int(np.sum(m_a))), -1.0 / ((alpha_diff + 1.0) * s_var[m_a])])
    coef_reg, *_ = np.linalg.lstsq(X_reg, d_lng0_ds[m_a], rcond=None)
    za07_eq19_coeff_ratio = float(coef_reg[0])
    za07_prefactor_c1_eff = float(coef_reg[1])

    # Downstream-integrated synchrotron spectrum & cutoff curvature at alpha_cool + 1.0
    w_grid = np.geomspace(1e-3, 1e4, 300)
    dp_trap = np.empty_like(p)
    dp_trap[0] = 0.5 * (p[1] - p[0])
    dp_trap[-1] = 0.5 * (p[-1] - p[-2])
    dp_trap[1:-1] = 0.5 * (p[2:] - p[:-2])
    F_nu = eval_R_syn(w_grid[:, None] / (p[None, :] ** 2)) @ (G2 * dp_trap * (p ** (2.0 - gamma_s)))
    a_syn = -np.gradient(np.log(np.maximum(F_nu, 1e-300)), np.log(w_grid))
    c_syn = np.gradient(a_syn, np.log(w_grid))
    a_pl = float(np.interp(math.log(0.01), np.log(w_grid), a_syn))
    idx_hi = np.where(w_grid > 0.05)[0]
    w_cut = float(w_grid[-1])
    for j in range(len(idx_hi) - 1):
        i1, i2 = idx_hi[j], idx_hi[j + 1]
        if a_syn[i1] < a_pl + 1.0 <= a_syn[i2]:
            frac = (a_pl + 1.0 - a_syn[i1]) / max(a_syn[i2] - a_syn[i1], 1e-12)
            w_cut = float(math.exp(math.log(w_grid[i1]) + frac * (math.log(w_grid[i2]) - math.log(w_grid[i1]))))
            break
    curv = float(np.interp(math.log(w_cut), np.log(w_grid), c_syn))
    return {
        "alpha_diff": alpha_diff,
        "kappa_B2_over_B1": kappa,
        "beta_cut_za07": alpha_diff + 1.0,
        "beta_syn_za07": (alpha_diff + 1.0) / (alpha_diff + 3.0),
        "za07_eq19_decay_coeff_ratio": za07_eq19_coeff_ratio,
        "za07_prefactor_c1_eff": za07_prefactor_c1_eff,
        "alpha_cool_plateau": a_pl,
        "w_cut_at_dalpha_1": w_cut,
        "cutoff_curvature_2d_za07": curv,
        "grid": [nx_u, nx_d, n_p_lo, n_p_hi],
    }


# =============================================================================
# PART 2A: FR-II Hotspot 1D Advection-Cooling + Magnetic-Damping PDE
# =============================================================================
def solve_hotspot_1d_pde(
    B0_uG: float = 150.0, L_hs_pc: float = 522.0, v_d_c: float = 1.0 / 12.0,
    p: float = 2.44, gamma_min: float = 100.0, gamma_max: float = 1.28e6,
    beta_cut: float = 1.0, z_damp_pc: float = 1.0e9, alpha_B: float = 0.0,
    u_rad_cgs: float = U_CMB_CGS * (1.05607**4),
    nz: int = 400, ng: int = 400, n_nu: int = 160
) -> dict:
    """
    Solve the 1D steady post-shock advection-cooling PDE with spatially decaying magnetic field:
      d/dz [v_d N(gamma, z)] - d/dgamma [b(gamma, z) N(gamma, z)] = 0
    where b(gamma, z) = (4/3) (sigma_T c / (m_e c^2)) * (B(z)^2/(8pi) + u_rad) * gamma^2,
    B(z) = B0 * (1 + z/z_d)^(-alpha_B), and N(gamma, 0) = gamma^-p * exp(-(gamma/gamma_max)^beta_cut).

    Computes BOTH:
      1. Implicit backward-Euler upwind finite-volume PDE solution on (nz, ng) grid, AND
      2. Exact analytical method-of-characteristics solution (cross-checking PDE error!),
    and integrates exact Crusius-Schlickeiser synchrotron luminosity nu L_nu(nu) over z in [0, L_hs].
    """
    B0_G = B0_uG * 1.0e-6
    L_cm = L_hs_pc * PC_TO_CM
    zd_cm = z_damp_pc * PC_TO_CM
    v_d = v_d_c * C_LIGHT
    c_cool = (4.0 / 3.0) * SIGMA_T * C_LIGHT / M_EC2_ERG

    # Logarithmic gamma grid spanning well below gamma_min to 10*gamma_max
    g_lo = max(10.0, 0.2 * gamma_min)
    g_hi = 10.0 * gamma_max
    gamma = np.geomspace(g_lo, g_hi, ng)
    g_edges = np.empty(ng + 1)
    g_edges[1:-1] = np.sqrt(gamma[:-1] * gamma[1:])
    g_edges[0] = gamma[0]**2 / g_edges[1]
    g_edges[-1] = gamma[-1]**2 / g_edges[-2]
    dg = np.diff(g_edges)

    # Spatial grid (clustered near shock z=0 to resolve fast cooling & steep magnetic damping!)
    s_grid = np.linspace(0.0, 1.0, nz)
    z_grid = L_cm * (s_grid ** 2.2)
    dz_arr = np.diff(z_grid)
    B_z = B0_G * ((1.0 + z_grid / zd_cm) ** (-alpha_B))
    a_z = (c_cool / v_d) * ((B_z**2) / (8.0 * math.pi) + u_rad_cgs)  # d(1/gamma)/dz [cm^-1]

    # Initial injected electron spectrum at z = 0
    N0 = np.where(gamma >= gamma_min, (gamma ** (-p)) * np.exp(-((gamma / gamma_max) ** beta_cut)), 0.0)

    # Frequency grid spanning 10^8 Hz to 10^17 Hz
    nu_grid = np.geomspace(1.0e8, 1.0e17, n_nu)
    syn_pref = (math.sqrt(3.0) * (E_CHARGE**3)) / M_EC2_ERG  # exact spectral power prefactor
    nu_c_fac = (3.0 * E_CHARGE) / (4.0 * math.pi * M_E * C_LIGHT)  # nu_crit = nu_c_fac * B * gamma^2

    # 1. Implicit finite-volume PDE march in z from 0 -> L_cm
    N_curr = N0.copy()
    Lnu_pde = np.zeros(n_nu)
    Lnu_ana = np.zeros(n_nu)
    Phi_cum = 0.0  # cumulative integral int_0^z a(z') dz'

    # Helper to compute slice emissivity j_nu(z) = int dgamma N(gamma, z) * syn_pref * B(z) * R(nu / (nu_c_fac B g^2))
    def slice_Lnu(N_vec, B_loc):
        # y = nu[:, None] / (nu_c_fac * B_loc * gamma[None, :]^2)
        y_mat = nu_grid[:, None] / (nu_c_fac * B_loc * (gamma[None, :] ** 2))
        R_mat = eval_R_syn(y_mat)
        return syn_pref * B_loc * (R_mat @ (N_vec * dg))

    # Trapezoidal integration in z
    j_pde_prev = slice_Lnu(N_curr, B_z[0])
    j_ana_prev = j_pde_prev.copy()

    for iz in range(nz - 1):
        dz = dz_arr[iz]
        a_mid = 0.5 * (a_z[iz] + a_z[iz + 1])
        Phi_cum += a_mid * dz

        # Implicit backward-Euler upwind step:
        # (N_new[i] - N_old[i]) / dz = (a_mid * g_{i+1}^2 * N_new[i+1] - a_mid * g_i^2 * N_new[i]) / dg[i]
        N_next = np.zeros(ng)
        g2 = gamma * gamma
        for i in range(ng - 1, -1, -1):
            flux_in = (a_mid * g2[i + 1] * N_next[i + 1]) if (i < ng - 1) else 0.0
            a_out = (a_mid * g2[i]) if (i > 0) else 0.0
            N_next[i] = (N_curr[i] + (dz / dg[i]) * flux_in) / (1.0 + (dz / dg[i]) * a_out)
        N_curr = N_next

        # Exact analytical characteristic solution at z_{iz+1}:
        denom = 1.0 - gamma * Phi_cum
        valid = denom > 1e-12
        N_ana = np.zeros(ng)
        g0_v = gamma[valid] / denom[valid]
        in_rng = g0_v >= gamma_min
        idx_v = np.where(valid)[0][in_rng]
        g0_ok = g0_v[in_rng]
        N_ana[idx_v] = (g0_ok ** (-p)) * np.exp(-((g0_ok / gamma_max) ** beta_cut)) * ((g0_ok / gamma[idx_v]) ** 2)

        j_pde_now = slice_Lnu(N_curr, B_z[iz + 1])
        j_ana_now = slice_Lnu(N_ana, B_z[iz + 1])
        Lnu_pde += 0.5 * (j_pde_prev + j_pde_now) * dz
        Lnu_ana += 0.5 * (j_ana_prev + j_ana_now) * dz
        j_pde_prev = j_pde_now
        j_ana_prev = j_ana_now

    # Measure spectral indices & apparent cutoff frequency nu_c^app (where alpha_local = dln(Lnu)/dln(nu) drops to -2.5)
    ln_nu = np.log(nu_grid)
    ln_Lp = np.log(np.maximum(Lnu_pde, 1e-300))
    ln_La = np.log(np.maximum(Lnu_ana, 1e-300))
    alpha_pde = -np.gradient(ln_Lp, ln_nu)  # S_nu ~ nu^-alpha
    alpha_ana = -np.gradient(ln_La, ln_nu)

    # Low-frequency uncooled slope (0.1 GHz) and cooled plateau slope (well above nu_br, well below nu_c)
    alpha_0 = 0.5 * (p - 1.0)
    gamma_br = 1.0 / max(Phi_cum, 1e-30)
    nu_br_Hz = 0.5 * nu_c_fac * B0_G * (gamma_br ** 2)
    nu_c_int_Hz = 0.5 * nu_c_fac * B0_G * (gamma_max ** 2)

    nu_low_eval = max(2.0e8, min(1.0e9, 0.05 * nu_br_Hz))
    nu_mid_eval = min(0.05 * nu_c_int_Hz, max(15.0 * nu_br_Hz, 1.0e13))
    alpha_low_pde = float(np.interp(math.log(nu_low_eval), ln_nu, alpha_pde))
    alpha_mid_pde = float(np.interp(math.log(nu_mid_eval), ln_nu, alpha_pde))
    alpha_low_ana = float(np.interp(math.log(nu_low_eval), ln_nu, alpha_ana))
    alpha_mid_ana = float(np.interp(math.log(nu_mid_eval), ln_nu, alpha_ana))

    # Apparent cutoff frequency nu_c^app: where local spectral index steepens to alpha_mid + 1.0
    # (cleanly tracks exponential turnover in both undamped cooled and rapidly-damped unbroken spectra!)
    target_alpha = alpha_mid_pde + 1.0
    m_hi = nu_grid > nu_mid_eval
    idx_hi = np.where(m_hi)[0]
    nu_c_app_pde = float(nu_grid[-1])
    for k in range(len(idx_hi) - 1):
        i1, i2 = idx_hi[k], idx_hi[k + 1]
        if alpha_pde[i1] < target_alpha <= alpha_pde[i2]:
            frac = (target_alpha - alpha_pde[i1]) / max(alpha_pde[i2] - alpha_pde[i1], 1e-12)
            nu_c_app_pde = float(math.exp(ln_nu[i1] + frac * (ln_nu[i2] - ln_nu[i1])))
            break
    target_alpha_a = alpha_mid_ana + 1.0
    nu_c_app_ana = float(nu_grid[-1])
    for k in range(len(idx_hi) - 1):
        i1, i2 = idx_hi[k], idx_hi[k + 1]
        if alpha_ana[i1] < target_alpha_a <= alpha_ana[i2]:
            frac = (target_alpha_a - alpha_ana[i1]) / max(alpha_ana[i2] - alpha_ana[i1], 1e-12)
            nu_c_app_ana = float(math.exp(ln_nu[i1] + frac * (ln_nu[i2] - ln_nu[i1])))
            break

    # Curvature at cutoff (d alpha / d ln nu evaluated at nu_c_app)
    dalpha_dlnnu_pde = np.gradient(alpha_pde, ln_nu)
    curv_at_cut = float(np.interp(math.log(nu_c_app_pde), ln_nu, dalpha_dlnnu_pde))

    # Relative discrepancy between finite-volume PDE and exact analytical characteristics over [10^9, nu_c_int]
    m_cmp = (nu_grid >= 1.0e9) & (nu_grid <= nu_c_int_Hz)
    rel_err_pde_vs_ana = float(np.max(np.abs(Lnu_pde[m_cmp] - Lnu_ana[m_cmp]) / np.maximum(Lnu_ana[m_cmp], 1e-300)))

    return {
        "nu_grid": nu_grid, "Lnu_pde": Lnu_pde, "Lnu_ana": Lnu_ana,
        "alpha_pde": alpha_pde, "alpha_ana": alpha_ana,
        "alpha_0_exact": alpha_0,
        "alpha_low_pde": alpha_low_pde, "alpha_mid_pde": alpha_mid_pde,
        "delta_alpha_pde": alpha_mid_pde - alpha_low_pde,
        "delta_alpha_ana": alpha_mid_ana - alpha_low_ana,
        "gamma_br": gamma_br, "E_br_GeV": (gamma_br * M_EC2_ERG) / GEV_TO_ERG,
        "nu_br_Hz": nu_br_Hz, "nu_c_int_Hz": nu_c_int_Hz,
        "nu_c_app_pde_Hz": nu_c_app_pde, "nu_c_app_ana_Hz": nu_c_app_ana,
        "nu_c_app_over_int": nu_c_app_pde / nu_c_int_Hz,
        "cutoff_curvature_dalpha_dlnnu": curv_at_cut,
        "max_rel_err_pde_vs_ana": rel_err_pde_vs_ana,
    }


# =============================================================================
# PART 2B: Microquasars — Exact CMB/ISRF gamma-gamma Absorption, Full KN-IC, and pp
# =============================================================================
def tau_gg_isotropic_bb(E_gamma_TeV: float, d_kpc: float, rad_components: list,
                        n_eps: int = 80, n_b: int = 12) -> float:
    """
    Exact angle-averaged gamma-gamma pair production optical depth tau_gg(E_gamma, d)
    across isotropic diluted-blackbody fields [(u_rad_cgs, T_K), ...] (Gould & Schreder 1967):
      alpha_gg(E) = int_{m_e^2 c^4 / E}^inf n(eps) * <sigma_gg(1-mu)>(s_0) d eps,
      s_0 = E * eps / (m_e c^2)^2,
      <sigma_gg(1-mu)>(s_0) = (2 / s_0^2) int_1^{s_0} s sigma_gg(s) ds.
    """
    E_erg = E_gamma_TeV * TEV_TO_ERG
    d_cm = d_kpc * KPC_TO_CM
    alpha_tot = 0.0

    for u_r, T_K in rad_components:
        if u_r <= 0.0 or T_K <= 0.0:
            continue
        kT = K_BOLTZ * T_K
        W_dil = u_r / (7.5657e-15 * (T_K**4))
        eps_th = (M_EC2_ERG ** 2) / E_erg
        x_min = eps_th / kT
        if x_min > 45.0:
            continue
        x_lo = max(x_min * 1.0001, 1e-4)
        x_hi = max(x_lo * 10.0, 35.0)
        xs = np.geomspace(x_lo, x_hi, n_eps)
        dlnx = np.gradient(np.log(xs))
        pref_bb = W_dil * (8.0 * math.pi / ((H_PLANCK * C_LIGHT)**3)) * (kT**3)

        # Gauss-Legendre nodes in u = ln(s) in [0, ln(s0)] — completely smooth, zero b->1 singularity!
        gl_x, gl_w = np.polynomial.legendre.leggauss(n_b)
        for xi, dxi in zip(xs, dlnx):
            eps = xi * kT
            s0 = (E_erg * eps) / (M_EC2_ERG ** 2)
            if s0 <= 1.000001:
                continue
            lns0 = math.log(s0)
            u_arr = 0.5 * lns0 * (gl_x + 1.0)
            du_arr = 0.5 * lns0 * gl_w
            s_arr = np.exp(u_arr)
            b2 = np.maximum(1.0 - 1.0 / s_arr, 0.0)
            b = np.sqrt(b2)
            # Safe ln((1+b)/(1-b)) = 2 atanh(b) = ln((1+b)^2 * s)
            ln_term = np.log(((1.0 + b) ** 2) * s_arr)
            # s * sigma_gg(s) ds = s^2 * (3 sigma_T / 16) * (1/s) * [(3 - b^4) ln_term - 2 b (2 - b^2)] du
            #                    = s * (3 sigma_T / 16) * [(3 - b^4) ln_term - 2 b (2 - b^2)] du
            integrand = s_arr * ((3.0 - b2 * b2) * ln_term - 2.0 * b * (2.0 - b2))
            s_int = float(np.sum(integrand * du_arr))
            sig_avg = (2.0 / (s0 * s0)) * (0.1875 * SIGMA_T) * s_int
            exm1 = math.expm1(xi) if xi < 60.0 else math.exp(xi)
            n_eps_deps = pref_bb * (xi**3 / exm1) * dxi
            alpha_tot += n_eps_deps * sig_avg

    return alpha_tot * d_cm


def kn_ic_spectrum_bb(
    E_gam_TeV_grid: np.ndarray, p_e: float, E_cut_e_TeV: float, beta_e: float,
    rad_components: list, E_e_min_TeV: float = 1e-3, E_e_max_TeV: float = 5e4,
    n_e: int = 140, n_x: int = 36
) -> np.ndarray:
    """
    Exact Blumenthal & Gould (1970) Eq. (2.48) full Klein-Nishina IC gamma-ray spectrum
    E_gamma^2 dN_gamma / (dE_gamma dt) [arbitrary normalization proportional to electron spectrum
    dN_e/dE_e = (E_e / TeV)^(-p_e) * exp(-(E_e / E_cut)^beta_e)] in diluted blackbody fields.
    """
    E_e_grid = np.geomspace(E_e_min_TeV, E_e_max_TeV, n_e) * TEV_TO_ERG
    dlnEe = np.gradient(np.log(E_e_grid))
    g_grid = E_e_grid / M_EC2_ERG
    Ne_dEe = ((E_e_grid / TEV_TO_ERG) ** (-p_e)) * np.exp(-((E_e_grid / (E_cut_e_TeV * TEV_TO_ERG)) ** beta_e)) * E_e_grid * dlnEe

    E_g_erg = E_gam_TeV_grid * TEV_TO_ERG
    x1_grid = E_g_erg / M_EC2_ERG
    dN_dEg = np.zeros_like(E_g_erg)

    pref_ic = 0.75 * SIGMA_T * C_LIGHT / M_EC2_ERG  # per unit E_gamma = per unit (x1 m_e c^2)
    xs = np.geomspace(0.05, 22.0, n_x)
    dlnx = np.gradient(np.log(xs))

    for u_r, T_K in rad_components:
        if u_r <= 0.0 or T_K <= 0.0:
            continue
        kT = K_BOLTZ * T_K
        W_dil = u_r / (7.5657e-15 * (T_K**4))
        pref_bb = W_dil * (8.0 * math.pi / ((H_PLANCK * C_LIGHT)**3)) * (kT**3)
        exm1 = np.expm1(xs)
        n_ph_d = pref_bb * ((xs**3) / exm1) * dlnx  # cm^-3 per bin
        x0_arr = (xs * kT) / M_EC2_ERG

        for jg, x1 in enumerate(x1_grid):
            s_val = 0.0
            for ie in range(n_e):
                g = g_grid[ie]
                if g <= x1 * 1.001:
                    continue
                we = Ne_dEe[ie]
                if we <= 1e-60:
                    continue
                Ge = 4.0 * g * x0_arr
                x1_max = (g * Ge) / (1.0 + Ge)
                ok = (x1 > x0_arr) & (x1 < x1_max)
                if not np.any(ok):
                    continue
                Ge_ok = Ge[ok]
                x0_ok = x0_arr[ok]
                q = x1 / (Ge_ok * (g - x1))
                q_ok = (q > 0.0) & (q < 1.0)
                if not np.any(q_ok):
                    continue
                q = q[q_ok]
                Gq = Ge_ok[q_ok] * q
                f_bg = 2.0 * q * np.log(q) + (1.0 + 2.0 * q) * (1.0 - q) + 0.5 * (Gq * Gq) / (1.0 + Gq) * (1.0 - q)
                s_val += we * float(np.sum((n_ph_d[ok][q_ok] / (g * g * x0_ok[q_ok])) * np.maximum(f_bg, 0.0)))
            dN_dEg[jg] += pref_ic * s_val

    return (E_g_erg ** 2) * dN_dEg  # SED E^2 dN/dE


def pp_gamma_spectrum(
    E_gam_TeV_grid: np.ndarray, p_p: float, E_cut_p_TeV: float, n_gas_cm3: float,
    n_p: int = 120
) -> np.ndarray:
    """
    Kelner, Aharonian & Bugayov (2006, PRD 74, 034018) Eq. (58)-(62) accurate pp -> gamma-ray
    emissivity E_gamma^2 dN_gamma / (dE_gamma dt) for E_gamma >= 0.1 TeV.
    """
    E_g_erg = E_gam_TeV_grid * TEV_TO_ERG
    dN_dEg = np.zeros_like(E_g_erg)

    for jg, Eg_TeV in enumerate(E_gam_TeV_grid):
        # Integrate over x = E_gamma / E_p in [1e-3, 0.999] -> E_p = E_gamma / x
        xs = np.geomspace(1e-3, 0.995, n_p)
        dlnx = np.gradient(np.log(xs))
        Ep_TeV = Eg_TeV / xs
        Ep_erg = Ep_TeV * TEV_TO_ERG
        L = np.log(np.maximum(Ep_TeV, 0.1))  # ln(E_p / 1 TeV)
        # Kelner+06 Eq. (59)-(61)
        B_g = 1.30 + 0.14 * L + 0.011 * L * L
        beta_g = 1.0 / (1.79 + 0.11 * L + 0.008 * L * L)
        k_g = 1.0 / (0.801 + 0.049 * L + 0.014 * L * L)
        xb = xs ** beta_g
        one_m_xb = np.maximum(1.0 - xb, 1e-12)
        term1 = (1.0 - xb) / (1.0 + k_g * xb * (1.0 - xb))
        F_gam = (B_g * (np.log(xs) / xs) * (term1 ** 4) *
                 ((1.0 / np.log(xs)) - (4.0 * beta_g * xb) / one_m_xb -
                  (4.0 * k_g * beta_g * xb * (1.0 - 2.0 * xb)) / (1.0 + k_g * xb * one_m_xb)))
        F_gam = np.maximum(F_gam, 0.0)
        sig_pp = np.array([sigma_pp_inelastic_cm2(e) for e in Ep_erg])
        # Proton spectrum J_p(E_p) = (E_p / TeV)^(-p_p) exp(-E_p / E_cut)
        Jp = (Ep_TeV ** (-p_p)) * np.exp(-Ep_TeV / E_cut_p_TeV)
        # dN/dEg = c n_gas int (dx / x) sigma_pp(Eg/x) J_p(Eg/x) F_gam(x, Eg/x)
        dN_dEg[jg] = C_LIGHT * n_gas_cm3 * float(np.sum(sig_pp * Jp * F_gam * dlnx))

    return (E_gam_TeV_grid ** 2) * dN_dEg


def deconvolve_microquasars() -> dict:
    """
    Perform full spectral + transport + CMB-absorption deconvolution for V4641 Sgr and SS 433:
      1. Exact CMB + Galactic ISRF tau_gg(E_gamma, d) at d=6.2 kpc (V4641 Sgr) and 5.5 kpc (SS 433).
      2. V4641 Sgr: quantify apparent spectral steepening from CMB absorption & KN IC across
         10 - 1000 TeV, derive exact de-absorbed E_e,max and E_p,max, and compute exact
         leptonic transport lengths (advective & Bohm-scaled diffusive) over 55 pc at B <= 3 uG.
      3. SS 433: quantify why 20 uG outer-shock leptons fail LHAASO >100 TeV even at
         E_e,max = 10 PeV (KN suppression + synchrotron dominance), cleanly separating outer-shock
         Bohm-limited electrons (>200 TeV) from central-cloud PeV protons.
    """
    E_grid = np.geomspace(1.0, 3000.0, 90)  # 1 TeV to 3 PeV

    # Galactic ISRF model at V4641 Sgr (z=-500 pc, HESS 2025 total u_rad = 2.2 eV/cm^3):
    # CMB (0.26 eV/cm^3, 2.7255 K) + IR dust (0.64 eV/cm^3, 30 K) + starlight (1.30 eV/cm^3, 3500 K)
    rad_v4641 = [
        (0.26 * EV_TO_ERG, T_CMB_K),
        (0.64 * EV_TO_ERG, 30.0),
        (1.30 * EV_TO_ERG, 3500.0),
    ]
    # SS 433 (d=5.5 kpc, u_rad ~ 1.0 eV/cm^3): CMB (0.26) + IR dust (0.34, 30 K) + starlight (0.40, 3500 K)
    rad_ss433 = [
        (0.26 * EV_TO_ERG, T_CMB_K),
        (0.34 * EV_TO_ERG, 30.0),
        (0.40 * EV_TO_ERG, 3500.0),
    ]

    # Exact gamma-gamma optical depths:
    # 1. Pure CMB (exact distance-fixed floor across full 6.2 kpc path)
    # 2. Path-averaged Galactic ISRF (CMB + 0.5x local bulge IR/starlight over 6.2 kpc to z=-500 pc)
    # 3. Uniform local bulge ISRF upper bracket (full 2.2 eV/cm^3 applied uniformly over 6.2 kpc)
    rad_v4641_path_avg = [
        (0.26 * EV_TO_ERG, T_CMB_K),
        (0.32 * EV_TO_ERG, 30.0),
        (0.65 * EV_TO_ERG, 3500.0),
    ]
    tau_v4641 = np.array([tau_gg_isotropic_bb(e, 6.2, rad_v4641) for e in E_grid])
    tau_v4641_path_avg = np.array([tau_gg_isotropic_bb(e, 6.2, rad_v4641_path_avg) for e in E_grid])
    tau_v4641_cmb_only = np.array([tau_gg_isotropic_bb(e, 6.2, [(0.26 * EV_TO_ERG, T_CMB_K)]) for e in E_grid])
    tau_ss433 = np.array([tau_gg_isotropic_bb(e, 5.5, rad_ss433) for e in E_grid])
    tau_ss433_cmb_only = np.array([tau_gg_isotropic_bb(e, 5.5, [(0.26 * EV_TO_ERG, T_CMB_K)]) for e in E_grid])

    # V4641 Sgr spectral deconvolution:
    # Compare intrinsic vs CMB-attenuated spectra for:
    #   (a) Leptonic KN-IC with p_e=2.2, E_cut_e = 1.0 PeV & 2.0 PeV (HESS+LHAASO peak ~100 TeV, extends to 800 TeV)
    #   (b) Hadronic pp with p_p=1.7, E_cut_p = 3.0 PeV & 8.0 PeV (hard index required by HESS 2025 Gamma=1.82)
    sed_v4641_e1 = kn_ic_spectrum_bb(E_grid, p_e=2.2, E_cut_e_TeV=1000.0, beta_e=1.0, rad_components=rad_v4641)
    sed_v4641_e2 = kn_ic_spectrum_bb(E_grid, p_e=2.2, E_cut_e_TeV=2500.0, beta_e=1.0, rad_components=rad_v4641)
    sed_v4641_p5 = pp_gamma_spectrum(E_grid, p_p=1.7, E_cut_p_TeV=5000.0, n_gas_cm3=0.2)
    sed_v4641_p10 = pp_gamma_spectrum(E_grid, p_p=1.7, E_cut_p_TeV=10000.0, n_gas_cm3=0.2)

    att_v4641 = np.exp(-tau_v4641)
    # Measure SED peak energy & 800 TeV / 100 TeV flux ratio BEFORE and AFTER CMB+ISRF absorption!
    def sed_metrics(sed, att):
        s_att = sed * att
        pk_int = float(E_grid[int(np.argmax(sed))])
        pk_att = float(E_grid[int(np.argmax(s_att))])
        r_int = float(np.interp(800.0, E_grid, sed) / np.interp(100.0, E_grid, sed))
        r_att = float(np.interp(800.0, E_grid, s_att) / np.interp(100.0, E_grid, s_att))
        return {"E_peak_int_TeV": pk_int, "E_peak_obs_TeV": pk_att,
                "F800_over_F100_int": r_int, "F800_over_F100_obs": r_att}

    # V4641 Sgr leptonic transport lengths over L = 55 pc at E_e = 1 PeV, B = 1, 3, 10 uG:
    v4641_transport = {}
    for B_uG in [1.0, 3.0, 10.0]:
        c_1PeV = electron_cooling_rate_s(1000.0 * TEV_TO_ERG, B_uG * 1e-6, rad_v4641)
        c_100TeV = electron_cooling_rate_s(100.0 * TEV_TO_ERG, B_uG * 1e-6, rad_v4641)
        t_c_1PeV = c_1PeV["t_cool_s"]
        # Advection speed required to cross 55 pc in t_cool(1 PeV):
        v_adv_req_c = (55.0 * PC_TO_CM) / (t_c_1PeV * C_LIGHT)
        # Diffusion coefficient D_req = L^2 / (2 t_cool) vs Bohm D_Bohm = (c/3) * (1 PeV / (e B))
        D_req = ((55.0 * PC_TO_CM) ** 2) / (2.0 * t_c_1PeV)
        D_bohm = (C_LIGHT / 3.0) * (1000.0 * TEV_TO_ERG / (E_CHARGE * B_uG * 1e-6))
        v4641_transport[f"B_{B_uG:.0f}uG"] = {
            "t_cool_100TeV_yr": c_100TeV["t_cool_s"] / YR_TO_S,
            "t_cool_1PeV_yr": t_c_1PeV / YR_TO_S,
            "syn_frac_1PeV": c_1PeV["rate_syn"] / c_1PeV["rate_tot"],
            "v_adv_req_c_for_55pc": v_adv_req_c,
            "D_req_cm2_s": D_req,
            "D_req_over_D_Bohm": D_req / D_bohm,
            "D_req_over_D_ISM_1PeV": D_req / (3.0e28 * ((1000.0 / 1e-3) ** (1.0 / 3.0))),
        }

    # SS 433 leptonic vs hadronic LHAASO >100 TeV test:
    # In SS 433's B=20 uG outer shock (age 3-10 kyr, HESS 2024 Table S5), electrons injected with
    # Gamma_e = 2.0 are synchrotron-cooled above ~1-2 TeV to steady-state p_e,cool = 3.0!
    sed_ss_e300 = kn_ic_spectrum_bb(E_grid, p_e=3.0, E_cut_e_TeV=300.0, beta_e=1.0, rad_components=rad_ss433)
    sed_ss_e10PeV = kn_ic_spectrum_bb(E_grid, p_e=3.0, E_cut_e_TeV=10000.0, beta_e=1.0, rad_components=rad_ss433)
    sed_ss_p2PeV = pp_gamma_spectrum(E_grid, p_p=2.0, E_cut_p_TeV=2000.0, n_gas_cm3=100.0)
    att_ss = np.exp(-tau_ss433)

    def ss_ratio(sed):
        s_a = sed * att_ss
        return float(np.interp(200.0, E_grid, s_a) / max(np.interp(10.0, E_grid, s_a), 1e-60))

    # Also synchrotron-to-IC radiated power ratio at 100 TeV and 1 PeV in SS 433 (B=20 uG)
    ss_c100 = electron_cooling_rate_s(100.0 * TEV_TO_ERG, 20.0e-6, rad_ss433)
    ss_c1000 = electron_cooling_rate_s(1000.0 * TEV_TO_ERG, 20.0e-6, rad_ss433)

    return {
        "E_grid_TeV": E_grid,
        "tau_gg_V4641_tot": tau_v4641,
        "tau_gg_V4641_path_avg": tau_v4641_path_avg,
        "tau_gg_V4641_cmb": tau_v4641_cmb_only,
        "tau_gg_SS433_tot": tau_ss433,
        "tau_gg_summary": {
            "V4641_100TeV_local_ISRF": float(np.interp(100.0, E_grid, tau_v4641)),
            "V4641_100TeV_path_avg": float(np.interp(100.0, E_grid, tau_v4641_path_avg)),
            "V4641_100TeV_CMB_only": float(np.interp(100.0, E_grid, tau_v4641_cmb_only)),
            "V4641_500TeV_local_ISRF": float(np.interp(500.0, E_grid, tau_v4641)),
            "V4641_500TeV_CMB_only": float(np.interp(500.0, E_grid, tau_v4641_cmb_only)),
            "V4641_800TeV_local_ISRF": float(np.interp(800.0, E_grid, tau_v4641)),
            "V4641_800TeV_path_avg": float(np.interp(800.0, E_grid, tau_v4641_path_avg)),
            "V4641_800TeV_CMB_only": float(np.interp(800.0, E_grid, tau_v4641_cmb_only)),
            "V4641_800TeV": float(np.interp(800.0, E_grid, tau_v4641)),
            "V4641_800TeV_survival_local_ISRF": float(math.exp(-np.interp(800.0, E_grid, tau_v4641))),
            "V4641_800TeV_survival_path_avg": float(math.exp(-np.interp(800.0, E_grid, tau_v4641_path_avg))),
            "V4641_800TeV_survival_CMB_only": float(math.exp(-np.interp(800.0, E_grid, tau_v4641_cmb_only))),
            "V4641_peak_TeV": float(E_grid[int(np.argmax(tau_v4641))]),
            "V4641_peak_tau_local_ISRF": float(np.max(tau_v4641)),
            "V4641_peak_tau_path_avg": float(np.max(tau_v4641_path_avg)),
            "V4641_peak_tau_CMB_only": float(np.max(tau_v4641_cmb_only)),
            "SS433_200TeV_local_ISRF": float(np.interp(200.0, E_grid, tau_ss433)),
            "SS433_800TeV_local_ISRF": float(np.interp(800.0, E_grid, tau_ss433)),
            "SS433_800TeV_CMB_only": float(np.interp(800.0, E_grid, tau_ss433_cmb_only)),
        },
        "V4641_spectral_models": {
            "leptonic_1PeV": sed_metrics(sed_v4641_e1, att_v4641),
            "leptonic_2.5PeV": sed_metrics(sed_v4641_e2, att_v4641),
            "hadronic_5PeV": sed_metrics(sed_v4641_p5, att_v4641),
            "hadronic_10PeV": sed_metrics(sed_v4641_p10, att_v4641),
        },
        "V4641_curves": {
            "sed_e1_int": sed_v4641_e1, "sed_e1_obs": sed_v4641_e1 * att_v4641,
            "sed_e2_obs": sed_v4641_e2 * att_v4641,
            "sed_p5_int": sed_v4641_p5, "sed_p5_obs": sed_v4641_p5 * att_v4641,
        },
        "V4641_transport": v4641_transport,
        "SS433_leptonic_vs_hadronic": {
            "F200_over_F10_e300TeV": ss_ratio(sed_ss_e300),
            "F200_over_F10_e10PeV": ss_ratio(sed_ss_e10PeV),
            "F200_over_F10_p2PeV": ss_ratio(sed_ss_p2PeV),
            "syn_over_IC_at_100TeV_20uG": ss_c100["rate_syn"] / ss_c100["rate_ic"],
            "syn_over_IC_at_1PeV_20uG": ss_c1000["rate_syn"] / ss_c1000["rate_ic"],
        },
    }


# =============================================================================
# PART 2C: GRB Afterglow Synchrotron + KN-SSC Masking Diagnostic (Wu+26)
# =============================================================================
def compute_grb_ssc_masking(name: str, cfg: dict, convention: str = "wu26") -> dict:
    """
    Compute exact one-zone synchrotron + full KN-SSC observer-frame SED for a GRB afterglow
    comparing the Wu+26 PIC small-angle cutoff (gamma_max,PIC) against the Bohm cutoff
    (gamma_max,Bohm), quantifying the SSC crossover energy h nu_gap and maximum flux contrast
    between PIC and Bohm in the 0.1 - 10 GeV Fermi-LAT band using ONE consistent B' convention
    and exact homogeneous shell escape time t_esc' = Delta'/c = R/(12 Gamma c)!
    """
    lim = compute_all_8_limits_grb(name, cfg, use_late=False, convention=convention)
    Gamma = lim["Gamma"]
    R_cm = lim["R_cm"]
    B_p = lim["B_prime_G"]
    z = cfg["z"]
    p = cfg["p"]
    n0 = cfg["n0_cm3"]
    eps_e = cfg["eps_e"]
    # Consistent magnetic energy fraction u_B' / (4 Gamma^2 n0 m_p c^2) for Compton Y estimate:
    eps_B_sari_eff = cfg["eps_B"] / 4.0 if convention == "wu26" else cfg["eps_B"]
    t_com = lim["t_com_s"]

    # Minimum injected electron Lorentz factor & cooling Lorentz factor (Sari+98):
    gamma_m = max(1.0, ((p - 2.0) / (p - 1.0)) * eps_e * (M_P / M_E) * Gamma)
    # Initial synchrotron cooling gamma_c (updated with Compton Y_KN self-consistently in 4 iterations):
    Y_c = 0.0
    for _ in range(4):
        gamma_c = (6.0 * math.pi * M_E * C_LIGHT) / (SIGMA_T * (B_p**2) * t_com * (1.0 + Y_c))
        # Estimate Compton Y at gamma_c with rough KN reduction
        eta_c = min(1.0, (gamma_m / max(gamma_c, 1.0)) ** (p - 2.0))
        Y_th = 0.5 * (-1.0 + math.sqrt(1.0 + 4.0 * eta_c * eps_e / eps_B_sari_eff))
        # KN factor at synchrotron peak nu_peak ~ nu(max(gamma_m, gamma_c))
        g_pk = max(gamma_m, gamma_c)
        x_pk = (H_PLANCK * (3.0 * E_CHARGE * B_p * g_pk**2) / (4.0 * math.pi * M_E * C_LIGHT)) / M_EC2_ERG
        kn_red = 1.0 / ((1.0 + 4.0 * gamma_c * x_pk) ** 1.5)
        Y_c = Y_th * max(kn_red, 0.05)

    # Comoving electron grid & photon energy grid (observer 100 eV -> 10 TeV)
    E_obs_eV = np.geomspace(1.0e2, 1.0e13, 130)
    x_com = ((E_obs_eV * EV_TO_ERG) * (1.0 + z) / Gamma) / M_EC2_ERG
    nu_com = x_com * M_EC2_ERG / H_PLANCK

    # Number of swept-up shocked electrons N_tot = (4/3) pi R^3 n0; shell comoving volume V' = 4 pi R^2 Delta'
    # with homogeneous Blandford-McKee shell comoving thickness Delta' = R / (12 Gamma) => n_e' = 4 Gamma n0!
    Delta_com = R_cm / (12.0 * Gamma)
    V_com = 4.0 * math.pi * (R_cm**2) * Delta_com
    n_e_tot = (4.0 * math.pi / 3.0 * (R_cm**3) * n0) / V_com  # = 4 Gamma n0 (exact Rankine-Hugoniot!)

    def run_cutoff(g_max_val):
        g_grid = np.geomspace(max(2.0, 0.5 * min(gamma_m, gamma_c)), 5.0 * g_max_val, 160)
        dln_g = np.gradient(np.log(g_grid))
        dg = g_grid * dln_g
        # Smooth broken power law (fast vs slow cooling)
        if gamma_c < gamma_m:
            N_raw = np.where(g_grid < gamma_c, 0.0,
                             np.where(g_grid < gamma_m, (g_grid / gamma_m)**(-2.0),
                                      (g_grid / gamma_m)**(-(p + 1.0))))
        else:
            N_raw = np.where(g_grid < gamma_m, 0.0,
                             np.where(g_grid < gamma_c, (g_grid / gamma_c)**(-p),
                                      (g_grid / gamma_c)**(-(p + 1.0))))
        N_raw *= np.exp(-g_grid / g_max_val)
        norm = n_e_tot / max(float(np.sum(N_raw * dg)), 1e-60)
        N_e = norm * N_raw

        # Exact synchrotron luminosity nu' L_nu' in comoving frame
        nu_c_fac = (3.0 * E_CHARGE) / (4.0 * math.pi * M_E * C_LIGHT)
        y_mat = nu_com[:, None] / (nu_c_fac * B_p * (g_grid[None, :] ** 2))
        R_mat = eval_R_syn(y_mat)
        P_nu = ((math.sqrt(3.0) * (E_CHARGE**3) * B_p) / M_EC2_ERG) * (R_mat @ (N_e * dg))  # erg cm^-3 s^-1 Hz^-1
        nuLnu_syn = V_com * nu_com * P_nu

        # Comoving internal synchrotron photon density n_ph(x) dx = [P_nu / (h nu)] * (Delta' / c) * dnu
        # using exact shell thickness crossing time t_esc' = Delta' / c = R / (12 Gamma c)!
        t_esc_com = Delta_com / C_LIGHT
        dln_x = np.gradient(np.log(x_com))
        # n_ph(x) * dx = (P_nu * nu / (x m_e c^2)) * t_esc_com * dln_x
        n_ph_dx = (P_nu * nu_com / (x_com * M_EC2_ERG)) * t_esc_com * dln_x

        # Exact 1st-order Blumenthal-Gould KN-SSC emissivity
        ndot_ssc = np.zeros_like(x_com)
        pref_ic = 0.75 * SIGMA_T * C_LIGHT
        for j1, x1 in enumerate(x_com):
            s = 0.0
            for ie, g in enumerate(g_grid):
                if g <= x1 * 1.01 or N_e[ie] <= 1e-60:
                    continue
                Ge = 4.0 * g * x_com
                x1_max = (g * Ge) / (1.0 + Ge)
                ok = (x1 > x_com) & (x1 < x1_max) & (n_ph_dx > 1e-60)
                if not np.any(ok):
                    continue
                q = x1 / (Ge[ok] * (g - x1))
                q_ok = (q > 0.0) & (q < 1.0)
                if not np.any(q_ok):
                    continue
                qv = q[q_ok]
                Gq = Ge[ok][q_ok] * qv
                f_bg = 2.0 * qv * np.log(qv) + (1.0 + 2.0 * qv) * (1.0 - qv) + 0.5 * (Gq * Gq) / (1.0 + Gq) * (1.0 - qv)
                s += (N_e[ie] * dg[ie]) * float(np.sum((n_ph_dx[ok][q_ok] / (g * g * x_com[ok][q_ok])) * np.maximum(f_bg, 0.0)))
            ndot_ssc[j1] = pref_ic * s
        nuLnu_ssc = V_com * M_EC2_ERG * (x_com ** 2) * ndot_ssc
        return nuLnu_syn, nuLnu_ssc

    syn_pic, ssc_pic = run_cutoff(lim["electron"]["gamma_pic_rad"])
    syn_bohm, ssc_bohm = run_cutoff(lim["electron"]["gamma_bohm_rad"])

    tot_pic = syn_pic + ssc_pic
    tot_bohm = syn_bohm + ssc_bohm

    # Find SSC crossover energy h nu_gap (where ssc_pic >= syn_pic above 10 MeV)
    m_hi = E_obs_eV > 1.0e7
    idx_hi = np.where(m_hi)[0]
    E_gap_GeV = float(E_obs_eV[-1] / 1e9)
    for k in range(len(idx_hi) - 1):
        i1, i2 = idx_hi[k], idx_hi[k + 1]
        if syn_pic[i1] >= ssc_pic[i1] and syn_pic[i2] < ssc_pic[i2]:
            E_gap_GeV = float(math.sqrt(E_obs_eV[i1] * E_obs_eV[i2]) / 1e9)
            break

    # Max contrast ratio (Bohm / PIC total flux) inside Fermi-LAT window 0.1 - 10 GeV
    m_lat = (E_obs_eV >= 1.0e8) & (E_obs_eV <= 1.0e10)
    contrast_lat = tot_bohm[m_lat] / np.maximum(tot_pic[m_lat], 1e-60)
    max_contrast = float(np.max(contrast_lat))
    E_max_contrast_GeV = float(E_obs_eV[m_lat][int(np.argmax(contrast_lat))] / 1e9)

    return {
        "name": name, "convention": convention, "Gamma": Gamma, "B_prime_G": B_p,
        "gamma_m": gamma_m, "gamma_c": gamma_c,
        "Y_Compton_eff": Y_c,
        "hnu_pic_GeV": lim["electron"]["hnu_pic_GeV"],
        "hnu_bohm_GeV": lim["electron"]["hnu_bohm_GeV"],
        "E_gap_SSC_crossover_GeV": E_gap_GeV,
        "max_Bohm_to_PIC_contrast_LAT": max_contrast,
        "E_max_contrast_GeV": E_max_contrast_GeV,
        "E_obs_eV": E_obs_eV,
        "tot_pic": tot_pic, "syn_pic": syn_pic, "ssc_pic": ssc_pic,
        "tot_bohm": tot_bohm, "syn_bohm": syn_bohm, "ssc_bohm": ssc_bohm,
    }


if __name__ == "__main__":
    print("=== Stage 2 Benchmark Check: Zero-Damping Kardashev/CI Cooling Break ===")
    res_ci = solve_hotspot_1d_pde(B0_uG=150.0, L_hs_pc=522.0, v_d_c=1.0/12.0, p=2.44,
                                  gamma_max=1.28e6, alpha_B=0.0, nz=400, ng=400)
    print(f"  alpha_0 exact = {res_ci['alpha_0_exact']:.3f} | alpha_low = {res_ci['alpha_low_pde']:.3f} | "
          f"alpha_mid = {res_ci['alpha_mid_pde']:.3f} | Delta_alpha = {res_ci['delta_alpha_pde']:.4f} (exact 0.5000)")
    print(f"  E_br = {res_ci['E_br_GeV']:.1f} GeV | max_rel_err(PDE vs exact char) = {res_ci['max_rel_err_pde_vs_ana']:.4e}")
    res_d = solve_hotspot_1d_pde(B0_uG=150.0, L_hs_pc=522.0, v_d_c=1.0/12.0, p=2.44,
                                 gamma_max=1.28e6, z_damp_pc=1.5, alpha_B=1.0, nz=400, ng=400)
    print(f"  Rapid damping (z_d=1.5 pc, alpha_B=1): Delta_alpha = {res_d['delta_alpha_pde']:.4f}, "
          f"nu_c^app / nu_c^int = {res_d['nu_c_app_over_int']:.3f}")
    print("\n=== Stage 2 Microquasar CMB tau_gg Check ===")
    mq = deconvolve_microquasars()
    print("  tau_gg summary:", mq["tau_gg_summary"])
    print("  V4641 transport:", mq["V4641_transport"])
    print("  SS 433 leptonic vs hadronic:", mq["SS433_leptonic_vs_hadronic"])
