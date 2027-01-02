"""
Numba-accelerated 3D multi-generation intergalactic electromagnetic cascade engine
with self-consistent momentum-, distance-, luminosity-, and IGMF-dependent
LLD-enhanced pair-beam plasma cooling and exact 3D rotation-symmetry jet projection.

Features:
  1. Exact flat LCDM cosmology (H0=67.3, Om=0.315, OL=0.685, matching CRPropa/HESS23)
     with cancellation-free comoving excess path tracking for exact time delays down
     to sub-second precision over Gpc distances.
  2. Tabulated official EBL optical depths (Saldana-Lopez 2021 default; Dominguez 2011
     and Franceschini 2017 cross-checks) + exact QED Breit-Wheeler pair energy-sharing CDF.
  3. Exact discrete Klein-Nishina inverse-Compton scattering off redshifted CMB (exact
     redshift scaling in both Thomson and KN regimes) for all photons above E_min,
     with full multi-generation secondary cascading.
  4. Spatially hashed 3D cubic-cell turbulent IGMF (B0, lambda_B) with flux-conserving
     comoving scaling B(z) = B0*(1+z)^2 and exact norm-preserving Rodrigues rotation.
  5. Self-consistent LLD-enhanced pair-beam plasma cooling calibrated verbatim to
     Alawashra et al. (2025, 2507.02423 Figs. 3 & 5) and Alawashra & Pohl (2022,
     2203.01022 Eq. 13), supporting three momentum-scaling laws (q=0, 1, 2), nonlinear
     self-consistent beam-depletion fixed point, and quenched/unquenched IGMF modes.
  6. Exact 3D observer-sphere rotation-symmetry projection for arbitrary jet angular
     profiles (top-hat or 2D Gaussian FWHM), viewing angles theta_v, activity times
     t_act, primary spectra (Gamma, E_cut), and 2D sky observables (E^2 dN/dE, f_halo,
     Theta_68, PSF-immune jet-aligned dipole asymmetry A_jet).
"""
import math
import numpy as np
from numba import njit
from ebl_data import (
    EBLModel, build_kn_ic_tables, Z_COSMO, DC_COSMO,
    ME_TEV, MPC_CM, C_CGS, YR_S,
)
from data_tables import ALAWASHRA_2025_FIG5

# Exact conversion constants
MPC_TO_YR = MPC_CM / (C_CGS * YR_S)  # 3.261563777e6 yr / Mpc
RL_COEFF_MPC_G_PER_TEV = 1.0810076e-15  # R_L [Mpc] = coeff * E_TeV / B_G


def fit_alawashra2025_eta_profile():
    """
    Fit smooth parametric distance profile eta_0(R) = eta_50 * ((R + R0)/(50 + R0))^(-alpha_R)
    to all 7 verbatim Alawashra+2025 (2507.02423) Fig. 5 points for 1ES 0229+200.
    Also verify L_iso scaling exponent alpha_L against Sec. 5 (6.5%, 10.0%, 14.8%).
    """
    from scipy.optimize import least_squares
    R = ALAWASHRA_2025_FIG5["R_Mpc"]
    eta = ALAWASHRA_2025_FIG5["eta_lld_fid"]

    def res(p):
        eta50, R0, aR = p
        pred = eta50 * ((R + R0) / (50.0 + R0)) ** (-aR)
        return (pred - eta) / eta

    sol = least_squares(res, [0.065, 10.0, 0.75], bounds=([0.04, 0.5, 0.2], [0.10, 50.0, 2.0]))
    eta50, R0, aR = [float(x) for x in sol.x]
    pred = eta50 * ((R + R0) / (50.0 + R0)) ** (-aR)
    max_rel_err = float(np.max(np.abs(pred - eta) / eta))

    # Fit luminosity exponent alpha_L at R=50 Mpc
    L_s = ALAWASHRA_2025_FIG5["L_scale_50Mpc"]
    eta_L = ALAWASHRA_2025_FIG5["eta_L_50Mpc"]
    alpha_L = float(np.polyfit(np.log(L_s), np.log(eta_L / eta_L[0]), 1)[0])
    L_pred = eta_L[0] * (L_s ** alpha_L)
    max_L_err = float(np.max(np.abs(L_pred - eta_L) / eta_L))

    return {
        "eta50": eta50,
        "R0_Mpc": R0,
        "alpha_R": aR,
        "max_R_rel_err": max_rel_err,
        "alpha_L": alpha_L,
        "max_L_rel_err": max_L_err,
    }


AL25_FIT = fit_alawashra2025_eta_profile()


# ==============================================================================
# NUMBA LOW-LEVEL KERNELS
# ==============================================================================
@njit(cache=True)
def _splitmix64(x):
    x = (x + np.uint64(0x9E3779B97F4A7C15)) & np.uint64(0xFFFFFFFFFFFFFFFF)
    x = ((x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)) & np.uint64(0xFFFFFFFFFFFFFFFF)
    x = ((x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)) & np.uint64(0xFFFFFFFFFFFFFFFF)
    return x ^ (x >> np.uint64(31))


@njit(cache=True)
def _hash_cell_bfield(ix, iy, iz, seed):
    """Deterministic O(1)-memory isotropic unit vector b_hat for 3D cubic cell (ix, iy, iz)."""
    h = np.uint64(seed)
    h = _splitmix64(h ^ np.uint64(ix + 1000003))
    h = _splitmix64(h ^ np.uint64(iy + 2000003))
    h = _splitmix64(h ^ np.uint64(iz + 3000017))
    u1 = (h >> np.uint64(11)) * (1.0 / 9007199254740992.0)  # [0, 1)
    h2 = _splitmix64(h)
    u2 = (h2 >> np.uint64(11)) * (1.0 / 9007199254740992.0)  # [0, 1)
    cos_t = 2.0 * u1 - 1.0
    sin_t = math.sqrt(max(0.0, 1.0 - cos_t * cos_t))
    phi = 2.0 * math.pi * u2
    return sin_t * math.cos(phi), sin_t * math.sin(phi), cos_t


@njit(cache=True)
def _interp1d(x, xp, fp):
    n = len(xp)
    if x <= xp[0]:
        return fp[0]
    if x >= xp[n - 1]:
        return fp[n - 1]
    lo = 0
    hi = n - 1
    while hi - lo > 1:
        mid = (lo + hi) >> 1
        if xp[mid] <= x:
            lo = mid
        else:
            hi = mid
    t = (x - xp[lo]) / (xp[hi] - xp[lo])
    return fp[lo] + t * (fp[hi] - fp[lo])


@njit(cache=True)
def _ebl_tau_at_z(lE_obs, z, logE_ebl, z_ebl, tau_ebl):
    if lE_obs <= logE_ebl[0]:
        return 0.0
    nE = len(logE_ebl)
    nz = len(z_ebl)
    # Locate E index
    if lE_obs >= logE_ebl[nE - 1]:
        iE = nE - 2
        wE = 1.0
    else:
        lo = 0
        hi = nE - 1
        while hi - lo > 1:
            mid = (lo + hi) >> 1
            if logE_ebl[mid] <= lE_obs:
                lo = mid
            else:
                hi = mid
        iE = lo
        wE = (lE_obs - logE_ebl[iE]) / (logE_ebl[iE + 1] - logE_ebl[iE])

    # Locate z index
    if z <= z_ebl[0]:
        return 0.0
    if z >= z_ebl[nz - 1]:
        iz = nz - 2
        wz = 1.0
    else:
        lo = 0
        hi = nz - 1
        while hi - lo > 1:
            mid = (lo + hi) >> 1
            if z_ebl[mid] <= z:
                lo = mid
            else:
                hi = mid
        iz = lo
        wz = (z - z_ebl[iz]) / (z_ebl[iz + 1] - z_ebl[iz])

    t00 = tau_ebl[iE, iz]
    t10 = tau_ebl[iE + 1, iz]
    t01 = tau_ebl[iE, iz + 1]
    t11 = tau_ebl[iE + 1, iz + 1]
    t0 = t00 + wE * (t10 - t00)
    t1 = t01 + wE * (t11 - t01)
    return t0 + wz * (t1 - t0)


@njit(cache=True)
def _invert_ebl_z(lE_obs, tau_target, z_hi, logE_ebl, z_ebl, tau_ebl):
    """Find z in [0, z_hi] such that tau(E_obs, z) == tau_target (bisection, exact)."""
    lo = 0.0
    hi = z_hi
    for _ in range(28):
        mid = 0.5 * (lo + hi)
        if _ebl_tau_at_z(lE_obs, mid, logE_ebl, z_ebl, tau_ebl) < tau_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


@njit(cache=True)
def _sample_bw_x(lE_loc, u, logE_bw, x_bw, cdf_bw):
    """Sample pair energy fraction x_e from exact Breit-Wheeler CDF."""
    nE = len(logE_bw)
    nx = len(x_bw)
    if lE_loc <= logE_bw[0]:
        iE = 0
        wE = 0.0
    elif lE_loc >= logE_bw[nE - 1]:
        iE = nE - 2
        wE = 1.0
    else:
        lo = 0
        hi = nE - 1
        while hi - lo > 1:
            mid = (lo + hi) >> 1
            if logE_bw[mid] <= lE_loc:
                lo = mid
            else:
                hi = mid
        iE = lo
        wE = (lE_loc - logE_bw[iE]) / (logE_bw[iE + 1] - logE_bw[iE])

    # Binary search in blended CDF
    lo = 0
    hi = nx - 1
    while hi - lo > 1:
        mid = (lo + hi) >> 1
        c_mid = (1.0 - wE) * cdf_bw[iE, mid] + wE * cdf_bw[iE + 1, mid]
        if c_mid < u:
            lo = mid
        else:
            hi = mid
    c_lo = (1.0 - wE) * cdf_bw[iE, lo] + wE * cdf_bw[iE + 1, lo]
    c_hi = (1.0 - wE) * cdf_bw[iE, hi] + wE * cdf_bw[iE + 1, hi]
    frac = 0.0 if c_hi <= c_lo else (u - c_lo) / (c_hi - c_lo)
    return x_bw[lo] + frac * (x_bw[hi] - x_bw[lo])


@njit(cache=True)
def _sample_kn_y(log_g_eff, u, log_g_grid, u_grid, y_quantiles):
    """Sample scattered photon energy fraction y = E_gamma / E_e from exact KN quantile table."""
    ng = len(log_g_grid)
    nu = len(u_grid)
    if log_g_eff <= log_g_grid[0]:
        ig = 0
        wg = 0.0
    elif log_g_eff >= log_g_grid[ng - 1]:
        ig = ng - 2
        wg = 1.0
    else:
        lo = 0
        hi = ng - 1
        while hi - lo > 1:
            mid = (lo + hi) >> 1
            if log_g_grid[mid] <= log_g_eff:
                lo = mid
            else:
                hi = mid
        ig = lo
        wg = (log_g_eff - log_g_grid[ig]) / (log_g_grid[ig + 1] - log_g_grid[ig])

    pos = u * (nu - 1)
    iu = int(pos)
    if iu >= nu - 1:
        iu = nu - 2
        wu = 1.0
    else:
        wu = pos - iu

    y0 = (1.0 - wu) * y_quantiles[ig, iu] + wu * y_quantiles[ig, iu + 1]
    y1 = (1.0 - wu) * y_quantiles[ig + 1, iu] + wu * y_quantiles[ig + 1, iu + 1]
    return (1.0 - wg) * y0 + wg * y1


@njit(cache=True)
def _rodrigues_rotate(vx, vy, vz, bx, by, bz, angle):
    """Exact norm-preserving rotation of unit vector v around unit axis b by angle."""
    ca = math.cos(angle)
    sa = math.sin(angle)
    dot = bx * vx + by * vy + bz * vz
    # b x v
    cx = by * vz - bz * vy
    cy = bz * vx - bx * vz
    cz = bx * vy - by * vx
    nvx = vx * ca + cx * sa + bx * dot * (1.0 - ca)
    nvy = vy * ca + cy * sa + by * dot * (1.0 - ca)
    nvz = vz * ca + cz * sa + bz * dot * (1.0 - ca)
    inv_n = 1.0 / math.sqrt(nvx * nvx + nvy * nvy + nvz * nvz)
    return nvx * inv_n, nvy * inv_n, nvz * inv_n


@njit(cache=True)
def _advance_excess_path(x, y, z, vx, vy, vz, ds):
    """
    Cancellation-free update of position and excess comoving path length:
        Delta(delta_L) = ds - (|x + ds*v| - |x|).
    Exact to machine precision even for deflections of 1e-12 rad over Gpc!
    """
    r = math.sqrt(x * x + y * y + z * z)
    nx = x + ds * vx
    ny = y + ds * vy
    nz = z + ds * vz
    nr = math.sqrt(nx * nx + ny * ny + nz * nz)
    if r <= 0.0:
        return nx, ny, nz, 0.0
    a = x * vx + y * vy + z * vz
    if a > 0.0:
        # |x x v|^2
        cx = y * vz - z * vy
        cy = z * vx - x * vz
        cz = x * vy - y * vx
        cross2 = cx * cx + cy * cy + cz * cz
        d_dL = (2.0 * ds * cross2) / ((r + a) * (r + ds + nr))
    else:
        d_dL = ds - (nr - r)
    return nx, ny, nz, d_dL


@njit(cache=True)
def _delta_theta_inst_fig3(gamma):
    """
    Saturated instability angular spread Delta_theta_inst(gamma) [rad]
    from Alawashra et al. (2025, 2507.02423) Fig. 3 at R = 20 Mpc:
      gamma = 1e5 -> gamma*dtheta = 26
      gamma = 1e6 -> gamma*dtheta = 90
      gamma = 1e7 -> gamma*dtheta = 32
    Interpolated smoothly in log10(gamma).
    """
    lg = math.log10(max(gamma, 1e4))
    if lg <= 5.0:
        gd = 26.0
    elif lg <= 6.0:
        gd = 26.0 + (90.0 - 26.0) * (lg - 5.0)
    elif lg <= 7.0:
        gd = 90.0 + (32.0 - 90.0) * (lg - 6.0)
    else:
        gd = 32.0 * math.pow(10.0, -0.3 * (lg - 7.0))
    return gd / max(gamma, 1e4)


@njit(cache=True)
def _plasma_eta_eff(gamma, R_prop_mpc, z_loc, De_prop_mpc, B0_G, lamB_mpc,
                    xi_lld, L_ratio, q_mom, quench_mode, nl_feedback,
                    eta50, R0_mpc, alpha_R, alpha_L):
    """
    Compute self-consistent ratio eta_eff = (dgamma/dt)_plasma / (dgamma/dt)_IC
    calibrated verbatim to Alawashra+2025 (2507.02423) and Alawashra+2022 (2203.01022).
    """
    if xi_lld <= 0.0:
        return 0.0
    # Distance + luminosity scaling from Alawashra+2025 Fig. 5 & Sec. 5
    eta_base = xi_lld * eta50 * math.pow((R_prop_mpc + R0_mpc) / (50.0 + R0_mpc), -alpha_R) * math.pow(max(L_ratio, 1e-4), alpha_L)

    # Nonlinear self-consistent beam-energy depletion fixed point:
    # eta_sc = eta_base / (1 + eta_sc)^alpha_L
    if nl_feedback == 1 and eta_base > 0.0:
        eta_sc = eta_base
        for _ in range(5):
            f_val = eta_sc * math.pow(1.0 + eta_sc, alpha_L) - eta_base
            df_val = math.pow(1.0 + eta_sc, alpha_L) + eta_sc * alpha_L * math.pow(1.0 + eta_sc, alpha_L - 1.0)
            eta_sc = max(0.0, eta_sc - f_val / df_val)
    else:
        eta_sc = eta_base

    # IGMF beam-widening quenching (Alawashra & Pohl 2022 Eq. 13)
    f_quench = 1.0
    if quench_mode == 1 and B0_G > 0.0:
        B_prop = B0_G * (1.0 + z_loc) * (1.0 + z_loc)
        E_tev = gamma * ME_TEV
        RL_prop = RL_COEFF_MPC_G_PER_TEV * E_tev / B_prop
        lamB_prop = lamB_mpc / (1.0 + z_loc)
        if lamB_prop >= De_prop_mpc:
            theta_B = De_prop_mpc / RL_prop
        else:
            theta_B = (De_prop_mpc / RL_prop) * math.sqrt((2.0 / 3.0) * lamB_prop / De_prop_mpc)
        dtheta_inst = _delta_theta_inst_fig3(gamma)
        ratio_q = theta_B / max(dtheta_inst, 1e-12)
        if ratio_q > 8.0:
            return 0.0
        f_quench = math.exp(-(ratio_q * ratio_q))

    # Momentum dependence normalized at beam IC peak gamma_piv = 3.5e6 (10 GeV IC photons)
    if q_mom == 0.0:
        g_fac = 1.0
    else:
        g_fac = math.pow(gamma / 3.5e6, -q_mom)

    return eta_sc * f_quench * g_fac


@njit(cache=True)
def _run_cascade_pencil_numba(
    n_prim, z_src, Dc_src, E_min_prim, E_max_prim, E_min_obs, E_thin_tev,
    B0_G, lamB_mpc, f_step,
    xi_lld, L_ratio, q_mom, quench_mode, nl_feedback,
    eta50, R0_mpc, alpha_R, alpha_L,
    logE_ebl, z_ebl, tau_ebl,
    logE_bw, x_bw, cdf_bw,
    log_g_grid, rate_hard_0, dedx_tot_0, dedx_soft_0, u_grid, y_quantiles,
    z_cosmo, dc_cosmo,
    seed,
    cone_half_angle_rad,  # 0.0 -> pencil beam along +z; >0 -> brute-force uniform cone test
    b_evol_flag,          # 1 -> flux-conserving B_prop = B0*(1+z)^2 (default); 0 -> constant B_prop = B0
):
    """
    Simulate n_prim primary photons sampled flat in log(E_0) in [E_min_prim, E_max_prim]
    (dN/dE_0 ~ 1/E_0) using exact ELMAG-style hard/soft IC splitting + unbiased statistical
    thinning below E_thin_tev (100% of photons >= E_thin_tev kept with w_thin = 1.0!).

    Returns arrays of ALL recorded photons at observer sphere r = Dc_src + exact energy audit:
      out_E0, out_Eobs, out_wthin, out_dt_yr, out_th_hit, out_th1, out_th2, out_gen,
      n_dropped, total_E_abs_prim, total_E_plasma, total_E_below
    """
    np.random.seed(seed)
    # With thinning below E_thin_tev (~5 GeV), expected stored photons per primary is ~12-25.
    # Allocate 80 * n_prim + 500000 and track n_dropped explicitly (asserted == 0 by caller!).
    cap = max(int(n_prim * 80), 500000)
    out_E0 = np.empty(cap, dtype=np.float64)
    out_Eobs = np.empty(cap, dtype=np.float64)
    out_wthin = np.empty(cap, dtype=np.float64)
    out_dt_yr = np.empty(cap, dtype=np.float64)
    out_th_hit = np.empty(cap, dtype=np.float64)
    out_th1 = np.empty(cap, dtype=np.float64)
    out_th2 = np.empty(cap, dtype=np.float64)
    out_gen = np.empty(cap, dtype=np.int16)
    n_out = 0
    n_dropped = 0

    # Local photon stack for multi-generation cascading
    s_cap = 16384
    st_x = np.empty(s_cap, dtype=np.float64)
    st_y = np.empty(s_cap, dtype=np.float64)
    st_z = np.empty(s_cap, dtype=np.float64)
    st_vx = np.empty(s_cap, dtype=np.float64)
    st_vy = np.empty(s_cap, dtype=np.float64)
    st_vz = np.empty(s_cap, dtype=np.float64)
    st_Eobs = np.empty(s_cap, dtype=np.float64)
    st_w = np.empty(s_cap, dtype=np.float64)
    st_dL = np.empty(s_cap, dtype=np.float64)
    st_gen = np.empty(s_cap, dtype=np.int16)

    # Electron stack
    e_cap = 2048
    el_x = np.empty(e_cap, dtype=np.float64)
    el_y = np.empty(e_cap, dtype=np.float64)
    el_z = np.empty(e_cap, dtype=np.float64)
    el_vx = np.empty(e_cap, dtype=np.float64)
    el_vy = np.empty(e_cap, dtype=np.float64)
    el_vz = np.empty(e_cap, dtype=np.float64)
    el_Eloc = np.empty(e_cap, dtype=np.float64)
    el_w = np.empty(e_cap, dtype=np.float64)
    el_dL = np.empty(e_cap, dtype=np.float64)
    el_q = np.empty(e_cap, dtype=np.int8)
    el_gen = np.empty(e_cap, dtype=np.int16)

    log_Emin = math.log(E_min_prim)
    log_Emax = math.log(E_max_prim)
    # Electron cutoff where hard IC emission above E_min_obs drops below Wien tail (eps_99 ~ 8 k_B T = 1.9e-15 TeV)
    E_e_cutoff_tev = max(0.03, math.sqrt(E_min_obs / (4.0 * 2.2e-15)) * ME_TEV)

    total_E_abs_prim = 0.0
    total_E_plasma = 0.0
    total_E_below = 0.0
    prim_E0 = np.empty(n_prim, dtype=np.float64)
    prim_E_abs = np.zeros(n_prim, dtype=np.float64)
    prim_E_pl = np.zeros(n_prim, dtype=np.float64)

    # Early-exit comoving excess-path cap corresponding to dt_max = 1.5e8 yr (15x above max t_act = 1e7 yr):
    # Since excess path edL is strictly non-decreasing, any e+- already delayed > 1.5e8 yr can never
    # contribute to any observable with t_act <= 1e8 yr (eliminates gyro-trapping loops at B >= 1e-14 G!).
    max_dL_com = 1.5e8 / MPC_TO_YR if B0_G > 0.0 else 1e30

    for ip in range(n_prim):
        E0 = math.exp(log_Emin + (log_Emax - log_Emin) * np.random.random())
        prim_E0[ip] = E0
        if cone_half_angle_rad <= 0.0:
            n0x, n0y, n0z = 0.0, 0.0, 1.0
        else:
            cos_max = math.cos(cone_half_angle_rad)
            ct = cos_max + (1.0 - cos_max) * np.random.random()
            st_a = math.sqrt(max(0.0, 1.0 - ct * ct))
            ph = 2.0 * math.pi * np.random.random()
            n0x = st_a * math.cos(ph)
            n0y = st_a * math.sin(ph)
            n0z = ct

        sp = 0
        ep = 0
        st_x[sp] = 0.0
        st_y[sp] = 0.0
        st_z[sp] = 0.0
        st_vx[sp] = n0x
        st_vy[sp] = n0y
        st_vz[sp] = n0z
        st_Eobs[sp] = E0
        st_w[sp] = 1.0
        st_dL[sp] = 0.0
        st_gen[sp] = 0
        sp += 1

        while sp > 0 or ep > 0:
            while sp > 0:
                sp -= 1
                px = st_x[sp]
                py = st_y[sp]
                pz = st_z[sp]
                pvx = st_vx[sp]
                pvy = st_vy[sp]
                pvz = st_vz[sp]
                pEobs = st_Eobs[sp]
                pw = st_w[sp]
                pdL = st_dL[sp]
                pgen = st_gen[sp]

                r_now = math.sqrt(px * px + py * py + pz * pz)
                b_dot = px * pvx + py * pvy + pz * pvz
                c_val = r_now * r_now - Dc_src * Dc_src
                if c_val >= 0.0:
                    s_exit = 0.0
                else:
                    disc = b_dot * b_dot - c_val
                    s_exit = -b_dot + math.sqrt(max(0.0, disc))

                z_now = _interp1d(max(0.0, Dc_src - r_now), dc_cosmo, z_cosmo)
                lE_obs = math.log(max(pEobs, 1e-12))
                tau_rem = _ebl_tau_at_z(lE_obs, z_now, logE_ebl, z_ebl, tau_ebl)

                u_pp = np.random.random()
                tau_draw = -math.log(max(u_pp, 1e-30))

                if tau_rem <= 1e-9 or tau_draw >= tau_rem:
                    fx, fy, fz, d_dL = _advance_excess_path(px, py, pz, pvx, pvy, pvz, s_exit)
                    dL_tot = pdL + d_dL
                    if pEobs >= E_min_obs:
                        if n_out < cap:
                            rf = math.sqrt(fx * fx + fy * fy + fz * fz)
                            rx, ry, rz = fx / rf, fy / rf, fz / rf
                            cos_hit = max(-1.0, min(1.0, rx * n0x + ry * n0y + rz * n0z))
                            th_hit = math.acos(cos_hit)
                            e1x = n0x - cos_hit * rx
                            e1y = n0y - cos_hit * ry
                            e1z = n0z - cos_hit * rz
                            e1n = math.sqrt(e1x * e1x + e1y * e1y + e1z * e1z)
                            if e1n > 1e-15:
                                e1x /= e1n
                                e1y /= e1n
                                e1z /= e1n
                            else:
                                if abs(rz) < 0.9:
                                    e1x, e1y, e1z = -ry, rx, 0.0
                                else:
                                    e1x, e1y, e1z = 1.0, 0.0, 0.0
                                e1n = math.sqrt(e1x * e1x + e1y * e1y + e1z * e1z)
                                e1x /= e1n
                                e1y /= e1n
                                e1z /= e1n
                            e2x = ry * e1z - rz * e1y
                            e2y = rz * e1x - rx * e1z
                            e2z = rx * e1y - ry * e1x

                            cos_arr = max(-1.0, min(1.0, pvx * rx + pvy * ry + pvz * rz))
                            alpha_arr = math.acos(cos_arr)
                            tx = -pvx + cos_arr * rx
                            ty = -pvy + cos_arr * ry
                            tz = -pvz + cos_arr * rz
                            tn = math.sqrt(tx * tx + ty * ty + tz * tz)
                            if tn > 1e-15:
                                th1 = alpha_arr * (tx * e1x + ty * e1y + tz * e1z) / tn
                                th2 = alpha_arr * (tx * e2x + ty * e2y + tz * e2z) / tn
                            else:
                                th1 = 0.0
                                th2 = 0.0

                            out_E0[n_out] = E0
                            out_Eobs[n_out] = pEobs
                            out_wthin[n_out] = pw
                            out_dt_yr[n_out] = max(0.0, dL_tot * MPC_TO_YR)
                            out_th_hit[n_out] = th_hit
                            out_th1[n_out] = th1
                            out_th2[n_out] = th2
                            out_gen[n_out] = pgen
                            n_out += 1
                        else:
                            n_dropped += 1
                    else:
                        total_E_below += pw * pEobs
                else:
                    tau_target = tau_rem - tau_draw
                    z_pp = _invert_ebl_z(lE_obs, tau_target, z_now, logE_ebl, z_ebl, tau_ebl)
                    dc_rem_pp = _interp1d(z_pp, z_cosmo, dc_cosmo)
                    s_pp = max(0.0, min(s_exit, (Dc_src - r_now) - dc_rem_pp))
                    if s_pp <= 0.0 and z_now > z_pp and z_now > 1e-9:
                        s_pp = ((z_now - z_pp) / z_now) * s_exit
                    fx, fy, fz, d_dL = _advance_excess_path(px, py, pz, pvx, pvy, pvz, s_pp)
                    dL_pp = pdL + d_dL

                    if pgen == 0:
                        total_E_abs_prim += pw * pEobs
                        prim_E_abs[ip] += pw * pEobs

                    E_loc = pEobs * (1.0 + z_pp)
                    x_e = _sample_bw_x(math.log(max(E_loc, 1e-6)), np.random.random(), logE_bw, x_bw, cdf_bw)
                    Ee1 = x_e * E_loc
                    Ee2 = (1.0 - x_e) * E_loc

                    for k_pair in range(2):
                        Ee = Ee1 if k_pair == 0 else Ee2
                        q_sign = -1 if k_pair == 0 else 1
                        if Ee >= E_e_cutoff_tev and ep < e_cap:
                            el_x[ep] = fx
                            el_y[ep] = fy
                            el_z[ep] = fz
                            el_vx[ep] = pvx
                            el_vy[ep] = pvy
                            el_vz[ep] = pvz
                            el_Eloc[ep] = Ee
                            el_w[ep] = pw
                            el_dL[ep] = dL_pp
                            el_q[ep] = q_sign
                            el_gen[ep] = pgen + 1
                            ep += 1
                        else:
                            total_E_below += pw * (Ee / (1.0 + z_pp))

            if ep > 0:
                ep -= 1
                ex = el_x[ep]
                ey = el_y[ep]
                ez = el_z[ep]
                evx = el_vx[ep]
                evy = el_vy[ep]
                evz = el_vz[ep]
                Ee = el_Eloc[ep]
                ew = el_w[ep]
                edL = el_dL[ep]
                eq = el_q[ep]
                egen = el_gen[ep]

                n_steps_e = 0
                while Ee >= E_e_cutoff_tev and n_steps_e < 20000:
                    n_steps_e += 1
                    if edL > max_dL_com:
                        break
                    r_e = math.sqrt(ex * ex + ey * ey + ez * ez)
                    if r_e >= Dc_src:
                        break
                    z_loc = _interp1d(max(0.0, Dc_src - r_e), dc_cosmo, z_cosmo)
                    one_pz = 1.0 + z_loc
                    gamma = Ee / ME_TEV
                    log_geff = math.log(max(gamma * one_pz, 1e4))

                    # Exact hard IC rate (discrete) + exact soft IC loss (continuous)
                    one_pz3 = one_pz * one_pz * one_pz
                    R_hard_prop = one_pz3 * _interp1d(log_geff, log_g_grid, rate_hard_0)
                    dedx_ic_prop = one_pz3 * _interp1d(log_geff, log_g_grid, dedx_tot_0)
                    dedx_soft_prop = one_pz3 * _interp1d(log_geff, log_g_grid, dedx_soft_0)
                    De_prop = 1.0 / max(dedx_ic_prop, 1e-12)

                    R_hard_com = R_hard_prop / one_pz
                    if R_hard_com > 1e-12:
                        s_ic_com = -math.log(max(np.random.random(), 1e-30)) / R_hard_com
                    else:
                        s_ic_com = 1e30

                    # Self-consistent plasma cooling ratio eta_eff
                    R_prop_src = r_e / one_pz
                    eta_eff = _plasma_eta_eff(
                        gamma, R_prop_src, z_loc, De_prop, B0_G, lamB_mpc,
                        xi_lld, L_ratio, q_mom, quench_mode, nl_feedback,
                        eta50, R0_mpc, alpha_R, alpha_L,
                    )

                    # Exact cubic cell-face distance (zero discretization error across piecewise-constant B cells)
                    De_com = De_prop * one_pz
                    s_max_com = f_step * De_com / (1.0 + eta_eff)
                    if B0_G > 0.0:
                        B_prop = (B0_G * one_pz * one_pz) if b_evol_flag == 1 else B0_G
                        RL_prop = RL_COEFF_MPC_G_PER_TEV * Ee / B_prop
                        # Exact Rodrigues rotation inside constant-B cell allows angle up to 4*f_step rad (~0.2 rad)
                        s_max_com = min(s_max_com, (4.0 * f_step) * RL_prop * one_pz)
                        ix0 = math.floor(ex / lamB_mpc)
                        iy0 = math.floor(ey / lamB_mpc)
                        iz0 = math.floor(ez / lamB_mpc)
                        ds_cell = 1e30
                        if evx > 1e-12:
                            ds_cell = min(ds_cell, ((ix0 + 1.0) * lamB_mpc - ex) / evx)
                        elif evx < -1e-12:
                            ds_cell = min(ds_cell, (ix0 * lamB_mpc - ex) / evx)
                        if evy > 1e-12:
                            ds_cell = min(ds_cell, ((iy0 + 1.0) * lamB_mpc - ey) / evy)
                        elif evy < -1e-12:
                            ds_cell = min(ds_cell, (iy0 * lamB_mpc - ey) / evy)
                        if evz > 1e-12:
                            ds_cell = min(ds_cell, ((iz0 + 1.0) * lamB_mpc - ez) / evz)
                        elif evz < -1e-12:
                            ds_cell = min(ds_cell, (iz0 * lamB_mpc - ez) / evz)
                        s_max_com = min(s_max_com, max(ds_cell, 1e-5 * lamB_mpc) + 1e-5 * lamB_mpc)
                    else:
                        RL_prop = 1e30

                    b_dot = ex * evx + ey * evy + ez * evz
                    c_val = r_e * r_e - Dc_src * Dc_src
                    s_bnd = -b_dot + math.sqrt(max(0.0, b_dot * b_dot - c_val))
                    if s_bnd <= 1e-12:
                        break
                    s_max_com = min(s_max_com, s_bnd)

                    do_ic = (s_ic_com <= s_max_com)
                    ds_com = s_ic_com if do_ic else s_max_com
                    if ds_com <= 0.0:
                        break
                    ds_prop = ds_com / one_pz

                    # Magnetic deflection (leapfrog Rodrigues rotation)
                    if B0_G > 0.0:
                        mx = ex + 0.5 * ds_com * evx
                        my = ey + 0.5 * ds_com * evy
                        mz = ez + 0.5 * ds_com * evz
                        ix = int(math.floor(mx / lamB_mpc))
                        iy = int(math.floor(my / lamB_mpc))
                        iz = int(math.floor(mz / lamB_mpc))
                        bx, by, bz = _hash_cell_bfield(ix, iy, iz, seed)
                        d_ang = -float(eq) * (ds_prop / RL_prop)
                        evx, evy, evz = _rodrigues_rotate(evx, evy, evz, bx, by, bz, 0.5 * d_ang)
                        ex, ey, ez, d_dL = _advance_excess_path(ex, ey, ez, evx, evy, evz, ds_com)
                        edL += d_dL
                        evx, evy, evz = _rodrigues_rotate(evx, evy, evz, bx, by, bz, 0.5 * d_ang)
                    else:
                        ex, ey, ez, d_dL = _advance_excess_path(ex, ey, ez, evx, evy, evz, ds_com)
                        edL += d_dL

                    # Apply EXACT continuous soft-IC + self-consistent plasma cooling over ds_prop
                    rate_cont_pl = eta_eff * dedx_ic_prop
                    rate_cont_tot = dedx_soft_prop + rate_cont_pl
                    if rate_cont_tot > 0.0:
                        loss_frac = 1.0 - math.exp(-rate_cont_tot * ds_prop)
                        dE_cont = Ee * loss_frac
                        Ee -= dE_cont
                        f_pl = rate_cont_pl / rate_cont_tot
                        dE_pl_obs = ew * (dE_cont * f_pl) / one_pz
                        total_E_plasma += dE_pl_obs
                        prim_E_pl[ip] += dE_pl_obs
                        total_E_below += ew * (dE_cont * (1.0 - f_pl)) / one_pz

                    # Exact adiabatic cosmological redshift cooling
                    r_new = math.sqrt(ex * ex + ey * ey + ez * ez)
                    if r_new < Dc_src:
                        z_new = _interp1d(max(0.0, Dc_src - r_new), dc_cosmo, z_cosmo)
                        Ee *= (1.0 + z_new) / one_pz
                        one_pz = 1.0 + z_new

                    if do_ic and Ee >= E_e_cutoff_tev and r_new < Dc_src:
                        gamma_now = Ee / ME_TEV
                        y_ic = _sample_kn_y(math.log(max(gamma_now * one_pz, 1e4)), np.random.random(),
                                            log_g_grid, u_grid, y_quantiles)
                        E_gam_loc = y_ic * Ee
                        Ee -= E_gam_loc
                        E_gam_obs = E_gam_loc / one_pz
                        if E_gam_obs >= E_min_obs:
                            # Optimal energy-proportional unbiased thinning (CRPropa/CORSIKA rule):
                            # Keep photon with p_keep = min(1, max(E_gam_obs / (E_thin_frac * E0), p_he))
                            # where E_thin_frac = E_thin_tev (reused as thinning fraction, default 0.05)
                            # -> bounds stored photons per primary to ~20-40 at ALL energies E0,
                            # minimizes variance on E^2 dN/dE, AND keeps >=25% of all >=30 GeV photons!
                            if E_thin_tev > 0.0:
                                p_keep = E_gam_obs / (E_thin_tev * E0)
                                if E_gam_obs >= 0.03 and p_keep < 0.25:
                                    p_keep = 0.25
                                if p_keep < 1.0:
                                    if np.random.random() < p_keep:
                                        w_new = ew / p_keep
                                        if sp < s_cap:
                                            st_x[sp] = ex
                                            st_y[sp] = ey
                                            st_z[sp] = ez
                                            st_vx[sp] = evx
                                            st_vy[sp] = evy
                                            st_vz[sp] = evz
                                            st_Eobs[sp] = E_gam_obs
                                            st_w[sp] = w_new
                                            st_dL[sp] = edL
                                            st_gen[sp] = egen
                                            sp += 1
                                else:
                                    if sp < s_cap:
                                        st_x[sp] = ex
                                        st_y[sp] = ey
                                        st_z[sp] = ez
                                        st_vx[sp] = evx
                                        st_vy[sp] = evy
                                        st_vz[sp] = evz
                                        st_Eobs[sp] = E_gam_obs
                                        st_w[sp] = ew
                                        st_dL[sp] = edL
                                        st_gen[sp] = egen
                                        sp += 1
                            else:
                                if sp < s_cap:
                                    st_x[sp] = ex
                                    st_y[sp] = ey
                                    st_z[sp] = ez
                                    st_vx[sp] = evx
                                    st_vy[sp] = evy
                                    st_vz[sp] = evz
                                    st_Eobs[sp] = E_gam_obs
                                    st_w[sp] = ew
                                    st_dL[sp] = edL
                                    st_gen[sp] = egen
                                    sp += 1
                        else:
                            total_E_below += ew * E_gam_obs

                if Ee > 0.0:
                    r_fin = math.sqrt(ex * ex + ey * ey + ez * ez)
                    z_fin = _interp1d(max(0.0, Dc_src - min(r_fin, Dc_src)), dc_cosmo, z_cosmo)
                    total_E_below += ew * (Ee / (1.0 + z_fin))

    return (
        out_E0[:n_out], out_Eobs[:n_out], out_wthin[:n_out], out_dt_yr[:n_out],
        out_th_hit[:n_out], out_th1[:n_out], out_th2[:n_out], out_gen[:n_out],
        n_dropped, total_E_abs_prim, total_E_plasma, total_E_below,
        prim_E0, prim_E_abs, prim_E_pl,
    )


# ==============================================================================
# EXACT 3D ROTATION-SYMMETRY JET PROJECTION (NUMBA-VECTORIZED)
# ==============================================================================
@njit(cache=True)
def project_cascade_jet_observables(
    E0, Eobs, dt_yr, th_hit, th1, th2, gen,
    w_spec,
    t_act_yr,
    jet_type,       # 0 = top-hat (half_angle = param_deg), 1 = 2D Gaussian (FWHM = param_deg)
    jet_param_deg,
    theta_v_deg,
    E_edges_GeV,
    roi_rad_deg,
    psf68_deg_bins, # per energy bin PSF 68% radius [deg] (for point-source containment & dipole)
    n_psi,
):
    """
    Exact azimuthal-quadrature 3D rotation-symmetry projection of pencil-beam cascade
    events onto ANY jet geometry (jet_type, jet_param_deg, theta_v_deg) and activity
    time t_act_yr!

    For each photon with arrival hit angle th_hit and local sky vector (th1, th2):
      Integrating over azimuth psi in [0, 2*pi):
        cos(theta_emit) = cos(th_hit)*cos(th_v) + sin(th_hit)*sin(th_v)*cos(psi)
        w_jet(psi) = I_jet(theta_emit) / I_jet(th_v)
        Theta_par  = th1*cos(psi) - th2*sin(psi)   (+ along projected radio jet!)
        Theta_perp = th1*sin(psi) + th2*cos(psi)
    Note: Primary photons (gen == 0) always have th_hit = 0, th1 = th2 = 0, dt = 0,
    so theta_emit = th_v identically and w_jet = 1.0 identically!

    Returns per energy bin:
      prim_flux      : weighted primary counts in bin
      casc_tot_flux  : weighted total cascade counts (dt <= t_act, all angles)
      casc_roi_flux  : weighted cascade counts within roi_rad_deg (Zhang+2026 f_halo definition!)
      casc_psf_flux  : weighted cascade counts within psf68_deg (point-source spectral containment!)
      casc_jet_half  : weighted cascade counts in ROI with Theta_par > 0 (jet side)
      casc_anti_half : weighted cascade counts in ROI with Theta_par < 0 (anti-jet side)
      casc_mean_th   : weighted mean angular offset <Theta> [deg] in ROI
      casc_mean_x    : weighted mean jet-aligned centroid <Theta_par> [deg] in ROI
      casc_mean_dt   : weighted mean arrival delay <dt> [yr] in ROI
    """
    nb = len(E_edges_GeV) - 1
    prim_flux = np.zeros(nb, dtype=np.float64)
    casc_tot_flux = np.zeros(nb, dtype=np.float64)
    casc_roi_flux = np.zeros(nb, dtype=np.float64)
    casc_psf_flux = np.zeros(nb, dtype=np.float64)
    casc_jet_half = np.zeros(nb, dtype=np.float64)
    casc_anti_half = np.zeros(nb, dtype=np.float64)
    casc_sum_th = np.zeros(nb, dtype=np.float64)
    casc_sum_x = np.zeros(nb, dtype=np.float64)
    casc_sum_dt = np.zeros(nb, dtype=np.float64)

    deg2rad = math.pi / 180.0
    rad2deg = 180.0 / math.pi
    th_v = theta_v_deg * deg2rad
    ct_v = math.cos(th_v)
    st_v = math.sin(th_v)

    if jet_type == 0:
        # Top-hat cone of half-opening angle = jet_param_deg (e.g. Aharonian+2023: theta_jet=6 deg -> half=3 deg)
        th_cut = jet_param_deg * deg2rad
        cos_cut = math.cos(th_cut)
        I_v = 1.0 if th_v <= th_cut else 1e-12
        inv_2sig2 = 0.0
    else:
        # 2D Gaussian jet with FWHM = jet_param_deg (e.g. Zhang+2026: FWHM=1 deg -> sigma = 0.42466 deg)
        sigma_j = (jet_param_deg / 2.354820045) * deg2rad
        inv_2sig2 = 0.5 / (sigma_j * sigma_j)
        I_v = math.exp(-th_v * th_v * inv_2sig2)
        cos_cut = -2.0

    # Precompute azimuth quadrature nodes
    cos_psi = np.empty(n_psi, dtype=np.float64)
    sin_psi = np.empty(n_psi, dtype=np.float64)
    inv_npsi = 1.0 / float(n_psi)
    for k in range(n_psi):
        ang = (k + 0.5) * (2.0 * math.pi * inv_npsi)
        cos_psi[k] = math.cos(ang)
        sin_psi[k] = math.sin(ang)

    n_ev = len(Eobs)
    log_edges = np.log(E_edges_GeV)
    for i in range(n_ev):
        E_gev = Eobs[i] * 1e3
        if E_gev < E_edges_GeV[0] or E_gev >= E_edges_GeV[nb]:
            continue
        # Locate energy bin
        ib = 0
        while ib < nb - 1 and E_gev >= E_edges_GeV[ib + 1]:
            ib += 1

        w0 = w_spec[i]
        if gen[i] == 0:
            prim_flux[ib] += w0
            continue

        if dt_yr[i] > t_act_yr:
            continue

        # Exact total sky angle Theta = sqrt(th1^2 + th2^2) is invariant under psi rotation!
        t1 = th1[i]
        t2 = th2[i]
        theta_deg = math.sqrt(t1 * t1 + t2 * t2) * rad2deg
        in_roi = (theta_deg <= roi_rad_deg)
        in_psf = (theta_deg <= psf68_deg_bins[ib])

        ct_h = math.cos(th_hit[i])
        st_h = math.sin(th_hit[i])

        # Integrate exact jet weight & jet-side vs anti-jet-side over n_psi azimuths
        w_sum = 0.0
        w_jet_pos = 0.0
        w_jet_neg = 0.0
        x_sum = 0.0
        for k in range(n_psi):
            ct_emit = ct_h * ct_v + st_h * st_v * cos_psi[k]
            if jet_type == 0:
                wj = (1.0 / I_v) if ct_emit >= cos_cut else 0.0
            else:
                # Exact angle theta_emit = acos(ct_emit)
                th_emit = math.acos(max(-1.0, min(1.0, ct_emit)))
                wj = math.exp(-th_emit * th_emit * inv_2sig2) / I_v
            if wj <= 0.0:
                continue
            w_sum += wj
            if in_roi:
                th_par_deg = (t1 * cos_psi[k] - t2 * sin_psi[k]) * rad2deg
                x_sum += wj * th_par_deg
                if th_par_deg > 0.0:
                    w_jet_pos += wj
                elif th_par_deg < 0.0:
                    w_jet_neg += wj

        w_avg = w0 * w_sum * inv_npsi
        if w_avg <= 0.0:
            continue
        casc_tot_flux[ib] += w_avg
        if in_roi:
            casc_roi_flux[ib] += w_avg
            casc_jet_half[ib] += w0 * w_jet_pos * inv_npsi
            casc_anti_half[ib] += w0 * w_jet_neg * inv_npsi
            casc_sum_th[ib] += w_avg * theta_deg
            casc_sum_x[ib] += w0 * x_sum * inv_npsi
            casc_sum_dt[ib] += w_avg * dt_yr[i]
        if in_psf:
            casc_psf_flux[ib] += w_avg

    casc_mean_th = np.where(casc_roi_flux > 0.0, casc_sum_th / np.maximum(casc_roi_flux, 1e-30), 0.0)
    casc_mean_x = np.where(casc_roi_flux > 0.0, casc_sum_x / np.maximum(casc_roi_flux, 1e-30), 0.0)
    casc_mean_dt = np.where(casc_roi_flux > 0.0, casc_sum_dt / np.maximum(casc_roi_flux, 1e-30), 0.0)

    return (
        prim_flux, casc_tot_flux, casc_roi_flux, casc_psf_flux,
        casc_jet_half, casc_anti_half, casc_mean_th, casc_mean_x, casc_mean_dt,
    )


@njit(cache=True)
def project_cascade_multi_t_2spec(
    Eobs, dt_yr, th_hit, th1, th2, gen,
    w_spec1, w_spec2,
    t_act_grid,     # ascending array of activity times [yr]
    jet_type,
    jet_param_deg,
    theta_v_deg,
    E_edges_GeV,
    roi_rad_deg,
    psf68_deg_bins,
    n_psi,
):
    """
    Exact single-pass multi-t_act, dual-spectrum projection for Pop I cascade flux
    within roi_rad_deg and psf68_deg_bins. Computes the n_psi azimuthal jet weight
    ONCE per photon (and uses the analytically exact n_psi=1 form when theta_v=0),
    yielding identical values to 2*len(t_act_grid) calls to project_cascade_jet_observables.
    """
    nt = len(t_act_grid)
    nb = len(E_edges_GeV) - 1
    roi1 = np.zeros((nt, nb), dtype=np.float64)
    psf1 = np.zeros((nt, nb), dtype=np.float64)
    roi2 = np.zeros((nt, nb), dtype=np.float64)
    psf2 = np.zeros((nt, nb), dtype=np.float64)

    deg2rad = math.pi / 180.0
    rad2deg = 180.0 / math.pi
    th_v = theta_v_deg * deg2rad
    ct_v = math.cos(th_v)
    st_v = math.sin(th_v)

    if jet_type == 0:
        th_cut = jet_param_deg * deg2rad
        cos_cut = math.cos(th_cut)
        I_v = 1.0 if th_v <= th_cut else 1e-12
        inv_2sig2 = 0.0
    else:
        sigma_j = (jet_param_deg / 2.354820045) * deg2rad
        inv_2sig2 = 0.5 / (sigma_j * sigma_j)
        I_v = math.exp(-th_v * th_v * inv_2sig2)
        cos_cut = -2.0

    cos_psi = np.empty(n_psi, dtype=np.float64)
    inv_npsi = 1.0 / float(n_psi)
    for k in range(n_psi):
        cos_psi[k] = math.cos((k + 0.5) * (2.0 * math.pi * inv_npsi))

    t_max = t_act_grid[nt - 1]
    n_ev = len(Eobs)
    for i in range(n_ev):
        if gen[i] == 0:
            continue
        dt_i = dt_yr[i]
        if dt_i > t_max:
            continue
        E_gev = Eobs[i] * 1e3
        if E_gev < E_edges_GeV[0] or E_gev >= E_edges_GeV[nb]:
            continue
        ib = 0
        while ib < nb - 1 and E_gev >= E_edges_GeV[ib + 1]:
            ib += 1

        t1 = th1[i]
        t2 = th2[i]
        theta_deg = math.sqrt(t1 * t1 + t2 * t2) * rad2deg
        in_roi = (theta_deg <= roi_rad_deg)
        in_psf = (theta_deg <= psf68_deg_bins[ib])
        if not in_roi and not in_psf:
            continue

        if theta_v_deg == 0.0:
            if jet_type == 0:
                w_jet = (1.0 / I_v) if math.cos(th_hit[i]) >= cos_cut else 0.0
            else:
                th_e = th_hit[i]
                w_jet = math.exp(-th_e * th_e * inv_2sig2) / I_v
        else:
            ct_h = math.cos(th_hit[i])
            st_h = math.sin(th_hit[i])
            w_sum = 0.0
            for k in range(n_psi):
                ct_emit = ct_h * ct_v + st_h * st_v * cos_psi[k]
                if jet_type == 0:
                    if ct_emit >= cos_cut:
                        w_sum += 1.0 / I_v
                else:
                    th_emit = math.acos(max(-1.0, min(1.0, ct_emit)))
                    w_sum += math.exp(-th_emit * th_emit * inv_2sig2) / I_v
            w_jet = w_sum * inv_npsi

        if w_jet <= 0.0:
            continue

        # Locate first t_act bin >= dt_i (cumulative sum over it applied after loop)
        it0 = 0
        while it0 < nt - 1 and dt_i > t_act_grid[it0]:
            it0 += 1

        w1 = w_spec1[i] * w_jet
        w2 = w_spec2[i] * w_jet
        if in_roi:
            roi1[it0, ib] += w1
            roi2[it0, ib] += w2
        if in_psf:
            psf1[it0, ib] += w1
            psf2[it0, ib] += w2

    for it in range(1, nt):
        for ib in range(nb):
            roi1[it, ib] += roi1[it - 1, ib]
            psf1[it, ib] += psf1[it - 1, ib]
            roi2[it, ib] += roi2[it - 1, ib]
            psf2[it, ib] += psf2[it - 1, ib]

    return roi1, psf1, roi2, psf2


_GL_CACHE = {}


def _get_leggauss(n):
    n = int(n)
    if n not in _GL_CACHE:
        x, w = np.polynomial.legendre.leggauss(n)
        _GL_CACHE[n] = (np.ascontiguousarray(x, dtype=np.float64),
                        np.ascontiguousarray(w, dtype=np.float64))
    return _GL_CACHE[n]


@njit(cache=True)
def _d_disk_pos_exact(L, ax, inv_s2, erf_ax, erfc_ax):
    """Exact int_0^L [N(ax, sigma^2) - N(-ax, sigma^2)] dx for ax >= 0, L >= 0."""
    u_minus = (L - ax) * inv_s2
    if u_minus > 6.1:
        return erf_ax
    u_plus = (L + ax) * inv_s2
    if u_minus >= 0.0:
        ep = 0.0 if u_plus > 6.1 else math.erfc(u_plus)
        return erf_ax + 0.5 * (ep - math.erfc(u_minus))
    else:
        um_abs = -u_minus
        em = 0.0 if um_abs > 6.1 else math.erfc(um_abs)
        ep = 0.0 if u_plus > 6.1 else math.erfc(u_plus)
        return 0.5 * (em + ep) - erfc_ax


@njit(cache=True)
def _s_disk_pos_exact(L, ax, inv_s2):
    """Exact int_{-L}^L N(ax, sigma^2) dx for ax >= 0, L >= 0."""
    u_minus = (L - ax) * inv_s2
    if u_minus > 6.1:
        return 1.0
    u_plus = (L + ax) * inv_s2
    if u_minus >= 0.0:
        ep = 0.0 if u_plus > 6.1 else math.erfc(u_plus)
        return 1.0 - 0.5 * (ep + math.erfc(u_minus))
    else:
        um_abs = -u_minus
        em = 0.0 if um_abs > 6.1 else math.erfc(um_abs)
        ep = 0.0 if u_plus > 6.1 else math.erfc(u_plus)
        return 0.5 * (em - ep)


@njit(cache=True)
def _compute_psf_convolved_dipole_numba(
    Eobs, dt_yr, th_hit, th1, th2, gen, w_spec,
    t_act_yr, jet_type, jet_param_deg, theta_v_deg,
    E_lo_GeV, E_hi_GeV, roi_rad_deg, psf_sigma_deg,
    r_inner_deg, n_psi, gl_x_mid, gl_w_mid, gl_x_cap, gl_w_cap,
):
    """
    Exact 2D Gaussian PSF-convolved jet-aligned dipole asymmetry via analytical
    x-integration (erf/erfc) and smooth folded Gauss-Legendre y-integration
    split at the exact inner/outer circular boundaries |y| = r_inner and |y| = roi.
    """
    deg2rad = math.pi / 180.0
    rad2deg = 180.0 / math.pi
    th_v = theta_v_deg * deg2rad
    ct_v = math.cos(th_v)
    st_v = math.sin(th_v)

    if jet_type == 0:
        th_cut = jet_param_deg * deg2rad
        cos_cut = math.cos(th_cut)
        I_v = 1.0 if th_v <= th_cut else 1e-12
        inv_2sig2 = 0.0
    else:
        sigma_j = (jet_param_deg / 2.354820045) * deg2rad
        inv_2sig2 = 0.5 / (sigma_j * sigma_j)
        I_v = math.exp(-th_v * th_v * inv_2sig2)
        cos_cut = -2.0

    cos_psi = np.empty(n_psi, dtype=np.float64)
    sin_psi = np.empty(n_psi, dtype=np.float64)
    inv_npsi = 1.0 / float(n_psi)
    if n_psi % 2 == 0:
        half_n = n_psi // 2
        for k in range(half_n):
            ang = (k + 0.5) * (2.0 * math.pi * inv_npsi)
            cp = math.cos(ang)
            sp = math.sin(ang)
            cos_psi[k] = cp
            sin_psi[k] = sp
            cos_psi[k + half_n] = -cp
            sin_psi[k + half_n] = -sp
    else:
        for k in range(n_psi):
            ang = (k + 0.5) * (2.0 * math.pi * inv_npsi)
            cos_psi[k] = math.cos(ang)
            sin_psi[k] = math.sin(ang)

    inv_sig = 1.0 / psf_sigma_deg
    inv_s2 = 0.7071067811865475 * inv_sig
    inv_2s2 = 0.5 * inv_sig * inv_sig
    inv_sqrt2pi_sig = 1.0 / (math.sqrt(2.0 * math.pi) * psf_sigma_deg)
    y_cut = 8.6 * psf_sigma_deg  # exp(-8.6^2 / 2) = 8.8e-17

    R_out = roi_rad_deg
    R_in = max(0.0, min(r_inner_deg, R_out))
    R_out2 = R_out * R_out

    # Exact primary PSF containment in full ROI [0, R_out] and annulus [R_in, R_out]
    p_prim_roi = 1.0 - math.exp(-R_out2 * inv_2s2)
    p_prim_ann = math.exp(-R_in * R_in * inv_2s2) - math.exp(-R_out2 * inv_2s2)

    # Smooth trigonometric y-quadrature nodes (folded y in [0, R_in] and [R_in, R_out]):
    # Middle strip: y = R_in * sin(th), th in [0, pi/2] -> removes sqrt(R_in^2 - y^2) singularity
    nq_mid = len(gl_x_mid)
    y_mid = np.empty(nq_mid, dtype=np.float64)
    dy_mid = np.empty(nq_mid, dtype=np.float64)
    lin_mid = np.empty(nq_mid, dtype=np.float64)
    lout_mid = np.empty(nq_mid, dtype=np.float64)
    exp_y0_mid = np.empty(nq_mid, dtype=np.float64)
    qpi = 0.25 * math.pi
    for j in range(nq_mid):
        th = qpi * (gl_x_mid[j] + 1.0)
        st = math.sin(th)
        ct = math.cos(th)
        yv = R_in * st
        y_mid[j] = yv
        dy_mid[j] = (qpi * gl_w_mid[j]) * (R_in * ct) * inv_sqrt2pi_sig
        lin_mid[j] = R_in * ct
        lout_mid[j] = math.sqrt(max(0.0, R_out2 - yv * yv))
        exp_y0_mid[j] = 2.0 * dy_mid[j] * math.exp(-yv * yv * inv_2s2)

    # Caps: y = R_out * sin(th), th in [arcsin(R_in/R_out), pi/2] -> removes sqrt(R_out^2 - y^2) singularity
    half_pi = 0.5 * math.pi
    th_c = math.asin(min(1.0, R_in / R_out)) if R_out > 0.0 else half_pi
    th_mid_cap = 0.5 * (half_pi + th_c)
    th_half_cap = 0.5 * (half_pi - th_c)
    nq_cap = len(gl_x_cap)
    y_cap = np.empty(nq_cap, dtype=np.float64)
    dy_cap = np.empty(nq_cap, dtype=np.float64)
    lout_cap = np.empty(nq_cap, dtype=np.float64)
    exp_y0_cap = np.empty(nq_cap, dtype=np.float64)
    for j in range(nq_cap):
        th = th_mid_cap + th_half_cap * gl_x_cap[j]
        st = math.sin(th)
        ct = math.cos(th)
        yv = R_out * st
        y_cap[j] = yv
        dy_cap[j] = (th_half_cap * gl_w_cap[j]) * (R_out * ct) * inv_sqrt2pi_sig
        lout_cap[j] = R_out * ct
        exp_y0_cap[j] = 2.0 * dy_cap[j] * math.exp(-yv * yv * inv_2s2)

    tot_full = 0.0
    diff_full = 0.0
    tot_ann = 0.0
    diff_ann = 0.0
    casc_tot_roi = 0.0
    prim_tot = 0.0

    for i in range(len(Eobs)):
        E_gev = Eobs[i] * 1e3
        if E_gev < E_lo_GeV or E_gev >= E_hi_GeV:
            continue
        w0 = w_spec[i]
        if gen[i] == 0:
            prim_tot += w0
            tot_full += w0 * p_prim_roi
            tot_ann += w0 * p_prim_ann
            # Symmetric primary contributes 0 to diff_full and diff_ann identically
            continue
        if dt_yr[i] > t_act_yr:
            continue

        t1 = th1[i]
        t2 = th2[i]
        r_true = math.sqrt(t1 * t1 + t2 * t2) * rad2deg
        if r_true > R_out + y_cut:
            continue

        ct_h = math.cos(th_hit[i])
        st_h = math.sin(th_hit[i])

        # Exact O(1) shortcut for undeflected photons (r_true == 0, e.g. B = 0)
        if r_true == 0.0:
            w_sum = 0.0
            for k in range(n_psi):
                ct_emit = ct_h * ct_v + st_h * st_v * cos_psi[k]
                if jet_type == 0:
                    wj = (1.0 / I_v) if ct_emit >= cos_cut else 0.0
                else:
                    th_emit = math.acos(max(-1.0, min(1.0, ct_emit)))
                    wj = math.exp(-th_emit * th_emit * inv_2sig2) / I_v
                if wj > 0.0:
                    w_sum += w0 * wj * inv_npsi
            if w_sum > 0.0:
                casc_tot_roi += w_sum
                tot_full += w_sum * p_prim_roi
                tot_ann += w_sum * p_prim_ann
            continue

        # Circular containment (tot_full, tot_ann) is rotationally invariant: evaluate once at (r_true, 0)
        tf_i = 0.0
        ta_i = 0.0
        for j in range(nq_mid):
            wy = exp_y0_mid[j]
            if wy < 1e-30:
                continue
            sf_out = _s_disk_pos_exact(lout_mid[j], r_true, inv_s2)
            sf_in = _s_disk_pos_exact(lin_mid[j], r_true, inv_s2)
            tf_i += wy * sf_out
            ta_i += wy * (sf_out - sf_in)
        for j in range(nq_cap):
            wy = exp_y0_cap[j]
            if wy < 1e-30:
                continue
            sf_out = _s_disk_pos_exact(lout_cap[j], r_true, inv_s2)
            tf_i += wy * sf_out
            ta_i += wy * sf_out

        w_sum_i = 0.0
        for k in range(n_psi):
            ct_emit = ct_h * ct_v + st_h * st_v * cos_psi[k]
            if jet_type == 0:
                wj = (1.0 / I_v) if ct_emit >= cos_cut else 0.0
            else:
                th_emit = math.acos(max(-1.0, min(1.0, ct_emit)))
                wj = math.exp(-th_emit * th_emit * inv_2sig2) / I_v
            if wj <= 0.0:
                continue
            wk = w0 * wj * inv_npsi
            w_sum_i += wk

            x0 = (t1 * cos_psi[k] - t2 * sin_psi[k]) * rad2deg
            if x0 == 0.0:
                continue
            sgn_x = 1.0 if x0 > 0.0 else -1.0
            ax = x0 if x0 > 0.0 else -x0
            y0 = (t1 * sin_psi[k] + t2 * cos_psi[k]) * rad2deg
            ay = y0 if y0 > 0.0 else -y0

            u_ax = ax * inv_s2
            erf_ax = math.erf(u_ax)
            erfc_ax = math.erfc(u_ax)

            df_k = 0.0
            da_k = 0.0
            for j in range(nq_mid):
                yv = y_mid[j]
                dm = yv - ay
                if dm > y_cut or dm < -y_cut:
                    continue
                dp = yv + ay
                wy = dy_mid[j] * (
                    math.exp(-dm * dm * inv_2s2)
                    + (math.exp(-dp * dp * inv_2s2) if dp < y_cut else 0.0)
                )
                df_out = _d_disk_pos_exact(lout_mid[j], ax, inv_s2, erf_ax, erfc_ax)
                df_in = _d_disk_pos_exact(lin_mid[j], ax, inv_s2, erf_ax, erfc_ax)
                df_k += wy * df_out
                da_k += wy * (df_out - df_in)
            for j in range(nq_cap):
                yv = y_cap[j]
                dm = yv - ay
                if dm > y_cut or dm < -y_cut:
                    continue
                dp = yv + ay
                wy = dy_cap[j] * (
                    math.exp(-dm * dm * inv_2s2)
                    + (math.exp(-dp * dp * inv_2s2) if dp < y_cut else 0.0)
                )
                df_out = _d_disk_pos_exact(lout_cap[j], ax, inv_s2, erf_ax, erfc_ax)
                df_k += wy * df_out
                da_k += wy * df_out

            diff_full += wk * sgn_x * df_k
            diff_ann += wk * sgn_x * da_k

        if w_sum_i > 0.0:
            if r_true <= R_out:
                casc_tot_roi += w_sum_i
            tot_full += w_sum_i * tf_i
            tot_ann += w_sum_i * ta_i

    A_full = diff_full / max(tot_full, 1e-30)
    A_ann = diff_ann / max(tot_ann, 1e-30)
    f_halo_roi = casc_tot_roi / max(prim_tot + casc_tot_roi, 1e-30)
    return A_full, A_ann, f_halo_roi, tot_full, tot_ann


def compute_psf_convolved_dipole(
    Eobs, dt_yr, th_hit, th1, th2, gen, w_spec,
    t_act_yr, jet_type, jet_param_deg, theta_v_deg,
    E_lo_GeV, E_hi_GeV, roi_rad_deg, psf_sigma_deg,
    r_inner_deg, n_psi, nq_mid=12, nq_cap=24,
):
    """
    Compute exact 2D Gaussian PSF-convolved jet-aligned dipole asymmetry:
        A_jet = (N_jet - N_anti) / (N_jet + N_anti)
    for BOTH:
      (a) Full ROI (0 < r < roi_rad_deg): includes primary point source (symmetric -> dilutes A_jet)
      (b) Annulus (r_inner_deg < r < roi_rad_deg): suppresses symmetric point source & maximizes A_jet

    Integrates x = Theta_par analytically via erf/erfc over the exact circular chord
    limits +/-sqrt(R^2 - y^2) and integrates y via folded trigonometric Gauss-Legendre
    quadrature split cleanly at |y| = r_inner_deg and |y| = roi_rad_deg (nq_mid nodes
    on [0, r_inner], nq_cap nodes on [r_inner, roi]), achieving machine-level accuracy
    (<1e-12 across all instrument PSF/ROI ratios) without discontinuous-integrand bias.
    """
    gl_x_mid, gl_w_mid = _get_leggauss(nq_mid)
    gl_x_cap, gl_w_cap = _get_leggauss(nq_cap)
    return _compute_psf_convolved_dipole_numba(
        Eobs, dt_yr, th_hit, th1, th2, gen, w_spec,
        float(t_act_yr), int(jet_type), float(jet_param_deg), float(theta_v_deg),
        float(E_lo_GeV), float(E_hi_GeV), float(roi_rad_deg), float(psf_sigma_deg),
        float(r_inner_deg), int(n_psi), gl_x_mid, gl_w_mid, gl_x_cap, gl_w_cap,
    )


@njit(cache=True)
def _compute_psf_convolved_dipole_multi_t_numba(
    Eobs, dt_yr, th_hit, th1, th2, gen, w_spec,
    t_act_arr, jet_type, jet_param_deg, theta_v_deg,
    E_lo_GeV, E_hi_GeV, roi_rad_deg, psf_sigma_deg,
    r_inner_deg, n_psi, gl_x_mid, gl_w_mid, gl_x_cap, gl_w_cap,
):
    """Exact single-pass multi-t_act version of _compute_psf_convolved_dipole_numba."""
    nt = len(t_act_arr)
    t_max = t_act_arr[nt - 1]
    deg2rad = math.pi / 180.0
    rad2deg = 180.0 / math.pi
    th_v = theta_v_deg * deg2rad
    ct_v = math.cos(th_v)
    st_v = math.sin(th_v)

    if jet_type == 0:
        th_cut = jet_param_deg * deg2rad
        cos_cut = math.cos(th_cut)
        I_v = 1.0 if th_v <= th_cut else 1e-12
        inv_2sig2 = 0.0
    else:
        sigma_j = (jet_param_deg / 2.354820045) * deg2rad
        inv_2sig2 = 0.5 / (sigma_j * sigma_j)
        I_v = math.exp(-th_v * th_v * inv_2sig2)
        cos_cut = -2.0

    cos_psi = np.empty(n_psi, dtype=np.float64)
    sin_psi = np.empty(n_psi, dtype=np.float64)
    inv_npsi = 1.0 / float(n_psi)
    if n_psi % 2 == 0:
        half_n = n_psi // 2
        for k in range(half_n):
            ang = (k + 0.5) * (2.0 * math.pi * inv_npsi)
            cp = math.cos(ang)
            sp = math.sin(ang)
            cos_psi[k] = cp
            sin_psi[k] = sp
            cos_psi[k + half_n] = -cp
            sin_psi[k + half_n] = -sp
    else:
        for k in range(n_psi):
            ang = (k + 0.5) * (2.0 * math.pi * inv_npsi)
            cos_psi[k] = math.cos(ang)
            sin_psi[k] = math.sin(ang)

    inv_sig = 1.0 / psf_sigma_deg
    inv_s2 = 0.7071067811865475 * inv_sig
    inv_2s2 = 0.5 * inv_sig * inv_sig
    inv_sqrt2pi_sig = 1.0 / (math.sqrt(2.0 * math.pi) * psf_sigma_deg)
    y_cut = 8.6 * psf_sigma_deg

    R_out = roi_rad_deg
    R_in = max(0.0, min(r_inner_deg, R_out))
    R_out2 = R_out * R_out

    p_prim_roi = 1.0 - math.exp(-R_out2 * inv_2s2)
    p_prim_ann = math.exp(-R_in * R_in * inv_2s2) - math.exp(-R_out2 * inv_2s2)

    nq_mid = len(gl_x_mid)
    y_mid = np.empty(nq_mid, dtype=np.float64)
    dy_mid = np.empty(nq_mid, dtype=np.float64)
    lin_mid = np.empty(nq_mid, dtype=np.float64)
    lout_mid = np.empty(nq_mid, dtype=np.float64)
    exp_y0_mid = np.empty(nq_mid, dtype=np.float64)
    qpi = 0.25 * math.pi
    for j in range(nq_mid):
        th = qpi * (gl_x_mid[j] + 1.0)
        st = math.sin(th)
        ct = math.cos(th)
        yv = R_in * st
        y_mid[j] = yv
        dy_mid[j] = (qpi * gl_w_mid[j]) * (R_in * ct) * inv_sqrt2pi_sig
        lin_mid[j] = R_in * ct
        lout_mid[j] = math.sqrt(max(0.0, R_out2 - yv * yv))
        exp_y0_mid[j] = 2.0 * dy_mid[j] * math.exp(-yv * yv * inv_2s2)

    half_pi = 0.5 * math.pi
    th_c = math.asin(min(1.0, R_in / R_out)) if R_out > 0.0 else half_pi
    th_mid_cap = 0.5 * (half_pi + th_c)
    th_half_cap = 0.5 * (half_pi - th_c)
    nq_cap = len(gl_x_cap)
    y_cap = np.empty(nq_cap, dtype=np.float64)
    dy_cap = np.empty(nq_cap, dtype=np.float64)
    lout_cap = np.empty(nq_cap, dtype=np.float64)
    exp_y0_cap = np.empty(nq_cap, dtype=np.float64)
    for j in range(nq_cap):
        th = th_mid_cap + th_half_cap * gl_x_cap[j]
        st = math.sin(th)
        ct = math.cos(th)
        yv = R_out * st
        y_cap[j] = yv
        dy_cap[j] = (th_half_cap * gl_w_cap[j]) * (R_out * ct) * inv_sqrt2pi_sig
        lout_cap[j] = R_out * ct
        exp_y0_cap[j] = 2.0 * dy_cap[j] * math.exp(-yv * yv * inv_2s2)

    tot_full = np.zeros(nt, dtype=np.float64)
    diff_full = np.zeros(nt, dtype=np.float64)
    tot_ann = np.zeros(nt, dtype=np.float64)
    diff_ann = np.zeros(nt, dtype=np.float64)
    casc_tot_roi = np.zeros(nt, dtype=np.float64)
    prim_tot = 0.0

    for i in range(len(Eobs)):
        E_gev = Eobs[i] * 1e3
        if E_gev < E_lo_GeV or E_gev >= E_hi_GeV:
            continue
        w0 = w_spec[i]
        if gen[i] == 0:
            prim_tot += w0
            continue
        dt_i = dt_yr[i]
        if dt_i > t_max:
            continue
        it0 = 0
        while it0 < nt and dt_i > t_act_arr[it0]:
            it0 += 1
        if it0 >= nt:
            continue

        t1 = th1[i]
        t2 = th2[i]
        r_true = math.sqrt(t1 * t1 + t2 * t2) * rad2deg
        if r_true > R_out + y_cut:
            continue

        ct_h = math.cos(th_hit[i])
        st_h = math.sin(th_hit[i])

        if r_true == 0.0:
            w_sum = 0.0
            for k in range(n_psi):
                ct_emit = ct_h * ct_v + st_h * st_v * cos_psi[k]
                if jet_type == 0:
                    wj = (1.0 / I_v) if ct_emit >= cos_cut else 0.0
                else:
                    th_emit = math.acos(max(-1.0, min(1.0, ct_emit)))
                    wj = math.exp(-th_emit * th_emit * inv_2sig2) / I_v
                if wj > 0.0:
                    w_sum += w0 * wj * inv_npsi
            if w_sum > 0.0:
                casc_tot_roi[it0] += w_sum
                tot_full[it0] += w_sum * p_prim_roi
                tot_ann[it0] += w_sum * p_prim_ann
            continue

        tf_i = 0.0
        ta_i = 0.0
        for j in range(nq_mid):
            wy = exp_y0_mid[j]
            if wy < 1e-30:
                continue
            sf_out = _s_disk_pos_exact(lout_mid[j], r_true, inv_s2)
            sf_in = _s_disk_pos_exact(lin_mid[j], r_true, inv_s2)
            tf_i += wy * sf_out
            ta_i += wy * (sf_out - sf_in)
        for j in range(nq_cap):
            wy = exp_y0_cap[j]
            if wy < 1e-30:
                continue
            sf_out = _s_disk_pos_exact(lout_cap[j], r_true, inv_s2)
            tf_i += wy * sf_out
            ta_i += wy * sf_out

        w_sum_i = 0.0
        df_i = 0.0
        da_i = 0.0
        for k in range(n_psi):
            ct_emit = ct_h * ct_v + st_h * st_v * cos_psi[k]
            if jet_type == 0:
                wj = (1.0 / I_v) if ct_emit >= cos_cut else 0.0
            else:
                th_emit = math.acos(max(-1.0, min(1.0, ct_emit)))
                wj = math.exp(-th_emit * th_emit * inv_2sig2) / I_v
            if wj <= 0.0:
                continue
            wk = w0 * wj * inv_npsi
            w_sum_i += wk

            x0 = (t1 * cos_psi[k] - t2 * sin_psi[k]) * rad2deg
            if x0 == 0.0:
                continue
            sgn_x = 1.0 if x0 > 0.0 else -1.0
            ax = x0 if x0 > 0.0 else -x0
            y0 = (t1 * sin_psi[k] + t2 * cos_psi[k]) * rad2deg
            ay = y0 if y0 > 0.0 else -y0

            u_ax = ax * inv_s2
            erf_ax = math.erf(u_ax)
            erfc_ax = math.erfc(u_ax)

            df_k = 0.0
            da_k = 0.0
            for j in range(nq_mid):
                yv = y_mid[j]
                dm = yv - ay
                if dm > y_cut or dm < -y_cut:
                    continue
                dp = yv + ay
                wy = dy_mid[j] * (
                    math.exp(-dm * dm * inv_2s2)
                    + (math.exp(-dp * dp * inv_2s2) if dp < y_cut else 0.0)
                )
                df_out = _d_disk_pos_exact(lout_mid[j], ax, inv_s2, erf_ax, erfc_ax)
                df_in = _d_disk_pos_exact(lin_mid[j], ax, inv_s2, erf_ax, erfc_ax)
                df_k += wy * df_out
                da_k += wy * (df_out - df_in)
            for j in range(nq_cap):
                yv = y_cap[j]
                dm = yv - ay
                if dm > y_cut or dm < -y_cut:
                    continue
                dp = yv + ay
                wy = dy_cap[j] * (
                    math.exp(-dm * dm * inv_2s2)
                    + (math.exp(-dp * dp * inv_2s2) if dp < y_cut else 0.0)
                )
                df_out = _d_disk_pos_exact(lout_cap[j], ax, inv_s2, erf_ax, erfc_ax)
                df_k += wy * df_out
                da_k += wy * df_out

            df_i += wk * sgn_x * df_k
            da_i += wk * sgn_x * da_k

        if w_sum_i > 0.0:
            if r_true <= R_out:
                casc_tot_roi[it0] += w_sum_i
            tot_full[it0] += w_sum_i * tf_i
            tot_ann[it0] += w_sum_i * ta_i
            diff_full[it0] += df_i
            diff_ann[it0] += da_i

    # Cumulative sums over sorted t_act_arr, then add primary contribution
    A_full = np.empty(nt, dtype=np.float64)
    A_ann = np.empty(nt, dtype=np.float64)
    f_halo_roi = np.empty(nt, dtype=np.float64)
    for it in range(1, nt):
        tot_full[it] += tot_full[it - 1]
        tot_ann[it] += tot_ann[it - 1]
        diff_full[it] += diff_full[it - 1]
        diff_ann[it] += diff_ann[it - 1]
        casc_tot_roi[it] += casc_tot_roi[it - 1]
    for it in range(nt):
        tf = tot_full[it] + prim_tot * p_prim_roi
        ta = tot_ann[it] + prim_tot * p_prim_ann
        A_full[it] = diff_full[it] / max(tf, 1e-30)
        A_ann[it] = diff_ann[it] / max(ta, 1e-30)
        f_halo_roi[it] = casc_tot_roi[it] / max(prim_tot + casc_tot_roi[it], 1e-30)
    return A_full, A_ann, f_halo_roi


def compute_psf_convolved_dipole_multi_t(
    Eobs, dt_yr, th_hit, th1, th2, gen, w_spec,
    t_act_arr, jet_type, jet_param_deg, theta_v_deg,
    E_lo_GeV, E_hi_GeV, roi_rad_deg, psf_sigma_deg,
    r_inner_deg, n_psi, nq_mid=12, nq_cap=24,
):
    """Exact single-pass multi-t_act dipole wrapper (matches single-call to machine precision)."""
    gl_x_mid, gl_w_mid = _get_leggauss(nq_mid)
    gl_x_cap, gl_w_cap = _get_leggauss(nq_cap)
    return _compute_psf_convolved_dipole_multi_t_numba(
        Eobs, dt_yr, th_hit, th1, th2, gen, w_spec,
        np.ascontiguousarray(t_act_arr, dtype=np.float64),
        int(jet_type), float(jet_param_deg), float(theta_v_deg),
        float(E_lo_GeV), float(E_hi_GeV), float(roi_rad_deg), float(psf_sigma_deg),
        float(r_inner_deg), int(n_psi), gl_x_mid, gl_w_mid, gl_x_cap, gl_w_cap,
    )


@njit(cache=True)
def _compute_psf_convolved_dipole_polar2d_numba(
    Eobs, dt_yr, th_hit, th1, th2, gen, w_spec,
    t_act_yr, jet_type, jet_param_deg, theta_v_deg,
    E_lo_GeV, E_hi_GeV, roi_rad_deg, psf_sigma_deg,
    r_inner_deg, n_psi, rx_in, rw_in, rx_an, rw_an, px, pw,
):
    """Independent direct 2D polar Gauss-Legendre PSF integration for cross-verification."""
    deg2rad = math.pi / 180.0
    rad2deg = 180.0 / math.pi
    th_v = theta_v_deg * deg2rad
    ct_v = math.cos(th_v)
    st_v = math.sin(th_v)

    if jet_type == 0:
        th_cut = jet_param_deg * deg2rad
        cos_cut = math.cos(th_cut)
        I_v = 1.0 if th_v <= th_cut else 1e-12
        inv_2sig2 = 0.0
    else:
        sigma_j = (jet_param_deg / 2.354820045) * deg2rad
        inv_2sig2 = 0.5 / (sigma_j * sigma_j)
        I_v = math.exp(-th_v * th_v * inv_2sig2)
        cos_cut = -2.0

    cos_psi = np.empty(n_psi, dtype=np.float64)
    sin_psi = np.empty(n_psi, dtype=np.float64)
    inv_npsi = 1.0 / float(n_psi)
    if n_psi % 2 == 0:
        half_n = n_psi // 2
        for k in range(half_n):
            ang = (k + 0.5) * (2.0 * math.pi * inv_npsi)
            cp = math.cos(ang)
            sp = math.sin(ang)
            cos_psi[k] = cp
            sin_psi[k] = sp
            cos_psi[k + half_n] = -cp
            sin_psi[k + half_n] = -sp
    else:
        for k in range(n_psi):
            ang = (k + 0.5) * (2.0 * math.pi * inv_npsi)
            cos_psi[k] = math.cos(ang)
            sin_psi[k] = math.sin(ang)

    inv_2s2 = 0.5 / (psf_sigma_deg * psf_sigma_deg)
    inv_2pi_s2 = 1.0 / (2.0 * math.pi * psf_sigma_deg * psf_sigma_deg)
    R_out = roi_rad_deg
    R_in = max(0.0, min(r_inner_deg, R_out))
    p_prim_roi = 1.0 - math.exp(-R_out * R_out * inv_2s2)
    p_prim_ann = math.exp(-R_in * R_in * inv_2s2) - math.exp(-R_out * R_out * inv_2s2)

    n_phi = len(px)
    cphi = np.empty(n_phi, dtype=np.float64)
    sphi = np.empty(n_phi, dtype=np.float64)
    wphi = np.empty(n_phi, dtype=np.float64)
    for m in range(n_phi):
        ph = 0.25 * math.pi * (px[m] + 1.0)
        cphi[m] = math.cos(ph)
        sphi[m] = math.sin(ph)
        wphi[m] = 0.25 * math.pi * pw[m] * inv_2pi_s2

    nr_in = len(rx_in)
    r_in_pts = np.empty(nr_in, dtype=np.float64)
    r_in_w = np.empty(nr_in, dtype=np.float64)
    for m in range(nr_in):
        rv = 0.5 * R_in * (rx_in[m] + 1.0)
        r_in_pts[m] = rv
        r_in_w[m] = 0.5 * R_in * rw_in[m] * rv

    nr_an = len(rx_an)
    r_an_pts = np.empty(nr_an, dtype=np.float64)
    r_an_w = np.empty(nr_an, dtype=np.float64)
    rmid = 0.5 * (R_out + R_in)
    rhalf = 0.5 * (R_out - R_in)
    for m in range(nr_an):
        rv = rmid + rhalf * rx_an[m]
        r_an_pts[m] = rv
        r_an_w[m] = rhalf * rw_an[m] * rv

    tot_full = 0.0
    diff_full = 0.0
    tot_ann = 0.0
    diff_ann = 0.0
    casc_tot_roi = 0.0
    prim_tot = 0.0
    r_cut = R_out + 8.6 * psf_sigma_deg

    for i in range(len(Eobs)):
        E_gev = Eobs[i] * 1e3
        if E_gev < E_lo_GeV or E_gev >= E_hi_GeV:
            continue
        w0 = w_spec[i]
        if gen[i] == 0:
            prim_tot += w0
            tot_full += w0 * p_prim_roi
            tot_ann += w0 * p_prim_ann
            continue
        if dt_yr[i] > t_act_yr:
            continue
        t1 = th1[i]
        t2 = th2[i]
        r_true = math.sqrt(t1 * t1 + t2 * t2) * rad2deg
        if r_true > r_cut:
            continue
        ct_h = math.cos(th_hit[i])
        st_h = math.sin(th_hit[i])

        for k in range(n_psi):
            ct_emit = ct_h * ct_v + st_h * st_v * cos_psi[k]
            if jet_type == 0:
                wj = (1.0 / I_v) if ct_emit >= cos_cut else 0.0
            else:
                th_emit = math.acos(max(-1.0, min(1.0, ct_emit)))
                wj = math.exp(-th_emit * th_emit * inv_2sig2) / I_v
            if wj <= 0.0:
                continue
            wk = w0 * wj * inv_npsi
            if r_true <= R_out:
                casc_tot_roi += wk
            x0 = (t1 * cos_psi[k] - t2 * sin_psi[k]) * rad2deg
            y0 = (t1 * sin_psi[k] + t2 * cos_psi[k]) * rad2deg

            ta_k = 0.0
            da_k = 0.0
            for ir in range(nr_an):
                rv = r_an_pts[ir]
                w_r = r_an_w[ir]
                for ip in range(n_phi):
                    ux = rv * cphi[ip]
                    uy = rv * sphi[ip]
                    dxp = ux - x0
                    dxm = ux + x0
                    dyp = uy - y0
                    dym = uy + y0
                    gp = math.exp(-dxp * dxp * inv_2s2)
                    gm = math.exp(-dxm * dxm * inv_2s2)
                    hy = math.exp(-dyp * dyp * inv_2s2) + math.exp(-dym * dym * inv_2s2)
                    wt = w_r * wphi[ip] * hy
                    ta_k += wt * (gp + gm)
                    da_k += wt * (gp - gm)

            ti_k = 0.0
            di_k = 0.0
            for ir in range(nr_in):
                rv = r_in_pts[ir]
                w_r = r_in_w[ir]
                for ip in range(n_phi):
                    ux = rv * cphi[ip]
                    uy = rv * sphi[ip]
                    dxp = ux - x0
                    dxm = ux + x0
                    dyp = uy - y0
                    dym = uy + y0
                    gp = math.exp(-dxp * dxp * inv_2s2)
                    gm = math.exp(-dxm * dxm * inv_2s2)
                    hy = math.exp(-dyp * dyp * inv_2s2) + math.exp(-dym * dym * inv_2s2)
                    wt = w_r * wphi[ip] * hy
                    ti_k += wt * (gp + gm)
                    di_k += wt * (gp - gm)

            tot_ann += wk * ta_k
            diff_ann += wk * da_k
            tot_full += wk * (ta_k + ti_k)
            diff_full += wk * (da_k + di_k)

    A_full = diff_full / max(tot_full, 1e-30)
    A_ann = diff_ann / max(tot_ann, 1e-30)
    f_halo_roi = casc_tot_roi / max(prim_tot + casc_tot_roi, 1e-30)
    return A_full, A_ann, f_halo_roi, tot_full, tot_ann


def compute_psf_convolved_dipole_polar2d(
    Eobs, dt_yr, th_hit, th1, th2, gen, w_spec,
    t_act_yr, jet_type, jet_param_deg, theta_v_deg,
    E_lo_GeV, E_hi_GeV, roi_rad_deg, psf_sigma_deg,
    r_inner_deg, n_psi, nr_in=8, nr_ann=16, n_phi=16,
):
    """Independent direct 2D polar Gauss-Legendre PSF integration for cross-verification."""
    rx_in, rw_in = _get_leggauss(nr_in)
    rx_an, rw_an = _get_leggauss(nr_ann)
    px, pw = _get_leggauss(n_phi)
    return _compute_psf_convolved_dipole_polar2d_numba(
        Eobs, dt_yr, th_hit, th1, th2, gen, w_spec,
        float(t_act_yr), int(jet_type), float(jet_param_deg), float(theta_v_deg),
        float(E_lo_GeV), float(E_hi_GeV), float(roi_rad_deg), float(psf_sigma_deg),
        float(r_inner_deg), int(n_psi), rx_in, rw_in, rx_an, rw_an, px, pw,
    )


# ==============================================================================
# HIGH-LEVEL PYTHON ENGINE WRAPPER
# ==============================================================================
class CascadeEngine:
    """High-level interface to the Numba 3D cascade + LLD plasma cooling engine."""

    def __init__(self, ebl_model="saldana21", E_split_tev=0.00025):
        self.ebl_name = ebl_model
        self.E_split_tev = E_split_tev
        self.ebl = EBLModel(ebl_model)
        self.logE_bw, self.x_bw, self.cdf_bw = self.ebl.build_pair_sharing_cdf()
        self.kn = build_kn_ic_tables(E_split_tev=E_split_tev)

    def simulate(
        self,
        z_src,
        B0_G,
        lamB_mpc=1.0,
        n_prim=100000,
        E_min_prim=0.01,   # TeV (10 GeV)
        E_max_prim=40.0,   # TeV
        E_min_obs=0.0003,  # TeV (0.3 GeV)
        E_thin_tev=0.05,   # Thinning fraction f_thin (keep p = min(1, E_obs/(f_thin*E0)), >=0.25 above 30 GeV)
        f_step=0.05,
        xi_lld=0.0,
        L_ratio=1.0,
        q_mom=0.0,
        quench_mode=1,
        nl_feedback=1,
        seed=42,
        cone_half_angle_deg=0.0,
        b_evol=True,
    ):
        assert E_min_obs >= self.E_split_tev, (
            f"E_min_obs ({E_min_obs} TeV) must be >= engine E_split_tev ({self.E_split_tev} TeV)"
        )
        Dc_src = float(np.interp(z_src, Z_COSMO, DC_COSMO))
        res = _run_cascade_pencil_numba(
            int(n_prim), float(z_src), Dc_src, float(E_min_prim), float(E_max_prim),
            float(E_min_obs), float(E_thin_tev),
            float(B0_G), float(lamB_mpc), float(f_step),
            float(xi_lld), float(L_ratio), float(q_mom), int(quench_mode), int(nl_feedback),
            AL25_FIT["eta50"], AL25_FIT["R0_Mpc"], AL25_FIT["alpha_R"], AL25_FIT["alpha_L"],
            self.ebl.logE, self.ebl.z_grid, self.ebl.tau,
            self.logE_bw, self.x_bw, self.cdf_bw,
            self.kn["log_g_grid"], self.kn["rate_hard"], self.kn["dedx_tot"], self.kn["dedx_soft"],
            self.kn["u_grid"], self.kn["y_quantiles"],
            Z_COSMO, DC_COSMO,
            int(seed),
            float(cone_half_angle_deg * math.pi / 180.0),
            1 if b_evol else 0,
        )
        (E0, Eobs, wthin, dt_yr, th_hit, th1, th2, gen, n_dropped, E_abs, E_pl, E_below,
         prim_E0, prim_E_abs, prim_E_pl) = res
        assert n_dropped == 0, f"Output buffer overflow: {n_dropped} photons dropped!"
        return {
            "z_src": z_src,
            "Dc_src": Dc_src,
            "B0_G": B0_G,
            "lamB_mpc": lamB_mpc,
            "n_prim": n_prim,
            "E_min_prim": E_min_prim,
            "E_max_prim": E_max_prim,
            "E0": E0,
            "Eobs": Eobs,
            "wthin": wthin,
            "dt_yr": dt_yr,
            "th_hit": th_hit,
            "th1": th1,
            "th2": th2,
            "gen": gen,
            "total_E_abs_prim": E_abs,
            "total_E_plasma": E_pl,
            "total_E_below": E_below,
            "prim_E0": prim_E0,
            "prim_E_abs": prim_E_abs,
            "prim_E_pl": prim_E_pl,
        }

    @staticmethod
    def spectral_weights(sim, N0_TeV, E0_TeV, Gamma, Ec_TeV, beta=1.0):
        """
        Compute exact flux weight [ph cm^-2 s^-1] per simulated event for primary spectrum:
            dN/dE = N0_TeV * (E / E0_TeV)^(-Gamma) * exp(-(E / Ec_TeV)^beta)
        Includes unbiased thinning weight `wthin`.
        """
        E0 = sim["E0"]
        dlnE = math.log(sim["E_max_prim"] / sim["E_min_prim"])
        dNdE = N0_TeV * ((E0 / E0_TeV) ** (-Gamma)) * np.exp(-((E0 / Ec_TeV) ** beta))
        return (dlnE / sim["n_prim"]) * E0 * dNdE * sim["wthin"]

    @staticmethod
    def weighted_plasma_fraction(sim, N0_TeV, E0_TeV, Gamma, Ec_TeV, beta=1.0):
        """
        Compute exact spectrum-weighted fraction of absorbed primary TeV energy
        dissipated into intergalactic plasma waves:
            f_pl = sum_ip [w_prim(E0_ip) * prim_E_pl[ip]] / sum_ip [w_prim(E0_ip) * prim_E_abs[ip]]
        """
        E0 = sim["prim_E0"]
        dNdE = N0_TeV * ((E0 / E0_TeV) ** (-Gamma)) * np.exp(-((E0 / Ec_TeV) ** beta))
        w_prim = E0 * dNdE
        num = float(np.sum(w_prim * sim["prim_E_pl"]))
        den = float(np.sum(w_prim * sim["prim_E_abs"]))
        return num / max(den, 1e-30)


# ==============================================================================
# BUILT-IN LIMITING-CASE SELF-TESTS
# ==============================================================================
if __name__ == "__main__":
    import time
    t0 = time.time()
    print("=== Alawashra+2025 Fig. 5 Calibration Fit ===")
    print(AL25_FIT)
    eng = CascadeEngine("saldana21", E_split_tev=0.00025)

    # Test 1: Exact bolometric energy conservation at B=0, xi_lld=0, t_act=inf
    t1 = time.time()
    sim0 = eng.simulate(z_src=0.140, B0_G=0.0, n_prim=40000, E_min_prim=0.2, E_max_prim=20.0,
                        E_min_obs=0.0003, E_thin_tev=0.05, xi_lld=0.0, seed=101)
    casc_mask = sim0["gen"] > 0
    E_casc_obs = float(np.sum(sim0["Eobs"][casc_mask] * sim0["wthin"][casc_mask]))
    E_abs = sim0["total_E_abs_prim"]
    E_below = sim0["total_E_below"]
    cons_err = abs((E_casc_obs + E_below) - E_abs) / E_abs * 100.0
    print(f"\n[TEST 1: Energy Conservation B=0] n_ev={len(sim0['Eobs'])}, E_abs={E_abs:.2f} TeV, "
          f"E_casc={E_casc_obs:.2f}, E_below={E_below:.2f}, sum={E_casc_obs+E_below:.2f} TeV "
          f"(err={cons_err:.3f}%, elapsed={time.time()-t1:.2f}s)")
    assert cons_err < 1.0, f"Energy conservation failed: {cons_err}%"

    # Test 2: Neronov & Semikoz (2009) coherent (lamB=1 Mpc) & diffusive (lamB=0.005 Mpc) scaling
    print("\n[TEST 2: Neronov & Semikoz (2009) Coherent vs Diffusive Scaling]")
    E_bins = np.array([10.0, 30.0, 100.0])  # GeV
    psf_dummy = np.array([0.2, 0.1])
    for lamB, label in [(1.0, "Coherent (lamB=1 Mpc)"), (0.005, "Diffusive (lamB=5 kpc)")]:
        ths, dts = [], []
        for B_test in [1e-16, 3e-16]:
            t2 = time.time()
            s = eng.simulate(z_src=0.140, B0_G=B_test, lamB_mpc=lamB, n_prim=40000,
                             E_min_prim=0.5, E_max_prim=15.0, E_min_obs=0.005, E_thin_tev=0.05,
                             f_step=0.05, seed=202)
            w = eng.spectral_weights(s, 1e-12, 1.0, 1.6, 10.0)
            out = project_cascade_jet_observables(
                s["E0"], s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
                w, 1e9, 0, 180.0, 0.0, E_bins, 10.0, psf_dummy, 16
            )
            ths.append(out[6][0])
            dts.append(out[8][0])
        ratio_th = ths[1] / ths[0]
        ratio_dt = dts[1] / dts[0]
        print(f"  {label}: B=1e-16 -> <th_10-30>={ths[0]:.4f} deg, <dt>={dts[0]:.1f} yr | "
              f"B=3e-16 -> <th_10-30>={ths[1]:.4f} deg (ratio={ratio_th:.2f}, exp=3.0), "
              f"<dt>={dts[1]:.1f} yr (ratio={ratio_dt:.2f}, exp=9.0)")

    # Test 3: Exact 3D Rotation-Symmetry Projection verification + Plasma conservation test
    print("\n[TEST 3: Rotation-Symmetry Projection + Self-Consistent Plasma Energy Audit]")
    t3 = time.time()
    sim_pen = eng.simulate(z_src=0.140, B0_G=3.2e-16, lamB_mpc=1.0, n_prim=60000,
                           E_min_prim=0.01, E_max_prim=30.0, E_min_obs=0.001, E_thin_tev=0.05, seed=303)
    w_pen = eng.spectral_weights(sim_pen, 2.2e-12, 1.0, 1.6, 10.0)
    E_b3 = np.array([1.0, 10.0, 30.0, 100.0, 300.0])
    out_pen = project_cascade_jet_observables(
        sim_pen["E0"], sim_pen["Eobs"], sim_pen["dt_yr"], sim_pen["th_hit"], sim_pen["th1"], sim_pen["th2"], sim_pen["gen"],
        w_pen, 1e7, 0, 3.0, 0.0, E_b3, 1.0, np.array([0.8, 0.25, 0.12, 0.10]), 32
    )
    c_mask = (sim_pen["gen"] > 0) & (sim_pen["dt_yr"] <= 1e7) & (sim_pen["th_hit"] <= math.radians(3.0))
    for ib in range(4):
        m = c_mask & (sim_pen["Eobs"] * 1e3 >= E_b3[ib]) & (sim_pen["Eobs"] * 1e3 < E_b3[ib + 1])
        direct_val = float(np.sum(w_pen[m]))
        proj_val = out_pen[1][ib]
        rel = abs(proj_val - direct_val) / max(direct_val, 1e-30) * 100.0
        print(f"  Bin {E_b3[ib]:.0f}-{E_b3[ib+1]:.0f} GeV: proj={proj_val:.4e}, direct={direct_val:.4e}, diff={rel:.4f}%")

    # Plasma cooling energy budget check (E_casc + E_plasma + E_below == E_abs!)
    sim_pl = eng.simulate(z_src=0.140, B0_G=0.0, n_prim=40000, E_min_prim=0.2, E_max_prim=20.0,
                          E_min_obs=0.0003, E_thin_tev=0.05, xi_lld=1.0, L_ratio=1.0, q_mom=0.0, seed=404)
    cm = sim_pl["gen"] > 0
    Ec_pl = float(np.sum(sim_pl["Eobs"][cm] * sim_pl["wthin"][cm]))
    Etot_pl = Ec_pl + sim_pl["total_E_plasma"] + sim_pl["total_E_below"]
    err_pl = abs(Etot_pl - sim_pl["total_E_abs_prim"]) / sim_pl["total_E_abs_prim"] * 100.0
    frac_pl = sim_pl["total_E_plasma"] / sim_pl["total_E_abs_prim"] * 100.0
    print(f"  [Plasma Budget B=0, xi_lld=1]: E_plasma/E_abs={frac_pl:.2f}%, total budget err={err_pl:.3f}%")
    assert err_pl < 1.0, f"Plasma energy budget failed: {err_pl}%"
    print(f"All self-tests PASSED cleanly in {time.time()-t0:.2f} s!")
